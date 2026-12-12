"""Re-run the per-position chain (pileup2metrics -> predict-phenotype -> aggregate, no read typing) on prepared inputs.

usage: harness.py <inputs_dir> <out_dir>   (run with the venv of the abotyper-core version to test)
writes <out_dir>/calls.tsv: sample, per-position call, A2 trace, QC status
"""
import csv
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
from abotyper_core.panel import default_panel_path

inp, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
panel = str(default_panel_path())
agg = out / "agg"


def one(d):
    s = d.name
    w = out / s
    w.mkdir(parents=True, exist_ok=True)
    clair = d / f"{s}.clair.AlignmentStatistics.tsv"
    cmd = ["abotyper-pileup2metrics", "--pileup", str(d / f"{s}.pileup.gz"), "--panel", panel, "--sample", s,
           "--merged-out", f"{s}.AlignmentStatistics.tsv", "--pileup-out", f"{s}.pileup_metrics.tsv",
           "--concordance-out", f"{s}.concordance.tsv", "--status-out", f"{s}.evidence_status.tsv"]
    if clair.exists():
        cmd[3:3] = ["--clair-metrics", str(clair)]
    subprocess.run(cmd, cwd=w, check=True, stdout=subprocess.DEVNULL)
    subprocess.run(["abotyper-predict-phenotype", "-i", f"{s}.AlignmentStatistics.tsv", "-o", f"{s}.ABOPhenotype.txt",
                    "-c", str(d / f"{s}.coverage.txt"), "--panel", panel], cwd=w, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    c = agg / "per_sample_processing" / s / "combined"
    c.mkdir(parents=True, exist_ok=True)
    for f in ("ABOPhenotype.txt", "evidence_status.tsv", "concordance.tsv"):
        shutil.copy(w / f"{s}.{f}", c)
    for f in ("Haplotypes.tsv", "coverage.txt", "stats", "flagstat"):
        if (d / f"{s}.{f}").exists():
            shutil.copy(d / f"{s}.{f}", c)


samples = sorted(p for p in inp.iterdir() if (p / f"{p.name}.pileup.gz").exists())
with ThreadPoolExecutor(8) as ex:
    list(ex.map(one, samples))
subprocess.run(["abotyper-aggregate", "per_sample_processing", "--panel", panel, "--threads", "4"], cwd=agg, check=True,
               stdout=subprocess.DEVNULL)
df = pd.read_csv(agg / "ABO_result.txt", sep="\t", header=[0, 1])
with open(out / "calls.tsv", "w", newline="") as fh:
    wr = csv.writer(fh, delimiter="\t", lineterminator="\n")
    wr.writerow(["sample", "call", "a2trace", "qc_status"])
    for _, r in df.iterrows():
        wr.writerow([r.iloc[1], r[("Result", "ExtendedGenotype")], r[("Notes", "A2Trace")], r[("Notes", "QCStatus")]])
print(f"{len(samples)} samples -> {out / 'calls.tsv'}")
