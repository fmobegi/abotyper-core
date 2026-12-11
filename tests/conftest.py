"""Shared fixtures for the bin/ script tests.

The golden tests run every typing step, with the command lines nf-core/abotyper uses, on the 14 fixture samples
(tests/fixtures/<sample>/) and compare every output with tests/golden/. Ten come from reference cell lines; the four
A2 samples (barcode11-14) are simulated reads from nf-core/test-datasets (branch abotyper). When Clair3 wrote no gVCF
and no phased VCF (two of the A2 samples), the steps use its VCF and skip the haplotypes, as the pipeline does.
Set UPDATE_GOLDEN=1 to rewrite the golden files after an intended change.
"""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from abotyper_core.panel import default_panel_path

DATA = Path(__file__).resolve().parent / "fixtures"
GOLDEN = Path(__file__).resolve().parent / "golden"
PANEL = default_panel_path()
SAMPLES = sorted(p.name for p in DATA.iterdir() if p.is_dir())
UPDATE = os.environ.get("UPDATE_GOLDEN") == "1"
STATE = {}   # paths produced by the session's chain run, for tests that rerun one step with other settings

# the commands nf-core/abotyper calls -> package modules
MODULE = {"abotyper-panel-to-bed": "panel_to_bed", "abotyper-clair2metrics": "clair2metrics",
          "abotyper-clair2haplotypes": "clair2haplotypes", "abotyper-pileup2metrics": "pileup2metrics",
          "abotyper-predict-phenotype": "predict_phenotype", "abotyper-aggregate": "aggregate"}


def run(script, *args, cwd):
    """Run a typing step (as `python -m abotyper_core.<module>`) like a pipeline task; fail with its output on error."""
    r = subprocess.run([sys.executable, "-m", f"abotyper_core.{MODULE[script]}", *map(str, args)], cwd=cwd,
                       capture_output=True, text=True,
                       env={**os.environ, "PYTHONHASHSEED": "0"})
    if r.returncode != 0:
        raise AssertionError(f"{script} exited {r.returncode}\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}")
    return r


def dump_xlsx(path):
    """Every cell of every sheet, as tab-separated text (one block per sheet)."""
    import openpyxl
    wb = openpyxl.load_workbook(path, data_only=True)
    out = []
    for ws in wb.worksheets:
        out.append(f"## sheet {ws.title}")
        for row in ws.iter_rows(values_only=True):
            out.append("\t".join("" if v is None else str(v) for v in row).rstrip("\t"))
    return "\n".join(out) + "\n"


def normalise(text, tmp):
    """Mask what legitimately differs between runs: temporary paths, run dates and script versions."""
    text = text.replace(str(tmp), "<TMP>")
    text = re.sub(r"\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}(:\d{2}(\.\d+)?)?", "<DATETIME>", text)
    text = re.sub(r"(\.py\W{0,3}(v|version)?\s*)\d+\.\d+\.\d+", r"\1<VERSION>", text)
    text = re.sub(r"(abotyper-core\W{0,3}(v|version:?)?\s*)\d+\.\d+\.\d+\S*", r"\1<VERSION>", text)
    return text


@pytest.fixture(scope="session")
def chain(tmp_path_factory):
    """Run every Python step of the pipeline on the fixture samples; return {relative name: text}."""
    tmp = tmp_path_factory.mktemp("chain")
    out = {}
    run("abotyper-panel-to-bed", "--panel", PANEL, "--output", "abo_variant_panel.bed", cwd=tmp)
    out["abo_variant_panel.bed"] = (tmp / "abo_variant_panel.bed").read_text(encoding="utf-8")
    agg = tmp / "aggregate"
    for s in SAMPLES:
        d = DATA / s
        w = tmp / s
        w.mkdir()
        # the gVCF, or else the VCF, as the pipeline passes to ABOTYPERCORE_CLAIR2METRICS
        calls = d / f"{s}_clair3.merge_output.gvcf.gz"
        if not calls.exists():
            calls = d / f"{s}_clair3.merge_output.vcf.gz"
        run("abotyper-clair2metrics", "-i", calls, "-o", f"{s}.clair.AlignmentStatistics.tsv", "--panel", PANEL, cwd=w)
        phased = d / f"{s}_clair3.phased_merge_output.vcf.gz"
        if phased.exists():
            run("abotyper-clair2haplotypes", "-i", phased, "-o", f"{s}.Haplotypes.tsv", "--panel", PANEL, cwd=w)
        run("abotyper-pileup2metrics", "--pileup", d / f"{s}.pileup.txt", "--clair-metrics", f"{s}.clair.AlignmentStatistics.tsv",
            "--panel", PANEL, "--sample", s, "--merged-out", f"{s}.AlignmentStatistics.tsv",
            "--pileup-out", f"{s}.pileup_metrics.tsv", "--concordance-out", f"{s}.concordance.tsv",
            "--status-out", f"{s}.evidence_status.tsv", cwd=w)
        run("abotyper-predict-phenotype", "-i", f"{s}.AlignmentStatistics.tsv", "-o", f"{s}.ABOPhenotype.txt",
            "-c", d / f"{s}.coverage.txt", "--panel", PANEL, cwd=w)
        for f in ("clair.AlignmentStatistics.tsv", "Haplotypes.tsv", "AlignmentStatistics.tsv", "pileup_metrics.tsv",
                  "concordance.tsv", "evidence_status.tsv", "ABOPhenotype.txt"):
            if (w / f"{s}.{f}").exists():
                out[f"{s}/{s}.{f}"] = (w / f"{s}.{f}").read_text(encoding="utf-8")
        # the per_sample_processing/<id>/combined layout ABO_SNPS2PHENO builds in its task
        c = agg / "per_sample_processing" / s / "combined"
        c.mkdir(parents=True)
        for f in ("ABOPhenotype.txt", "Haplotypes.tsv", "evidence_status.tsv", "concordance.tsv"):
            if (w / f"{s}.{f}").exists():
                shutil.copy(w / f"{s}.{f}", c)
        for f in ("coverage.txt", "stats", "flagstat"):
            shutil.copy(d / f"{s}.{f}", c)
    run("abotyper-aggregate", "per_sample_processing", "--panel", PANEL, "--threads", "1", cwd=agg)
    STATE["aggregate_dir"] = agg
    for f in ("ABO_result.txt", "final_export.csv", "ABO_run_qc.txt", "ABO_evidence_summary_mqc.tsv"):
        out[f"aggregate/{f}"] = (agg / f).read_text(encoding="utf-8")
    out["aggregate/ABO_result.xlsx.tsv"] = dump_xlsx(agg / "ABO_result.xlsx")
    return {k: normalise(v, tmp) for k, v in out.items()}
