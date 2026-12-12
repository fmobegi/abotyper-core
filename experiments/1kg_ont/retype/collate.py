"""Collate re-typed per-position outputs together with the pipeline's read-level files, as the pipeline does.

usage: collate.py <results_dir> <inputs_dir> <retype_out_dir>   (run with the abotyper-core venv to test)
writes <retype_out_dir>/collated/ (ABO_result.txt, final_export.csv, ...)
"""
import shutil
import subprocess
import sys
from pathlib import Path

from abotyper_core.panel import default_panel_path

res, inp, out = (Path(a).resolve() for a in sys.argv[1:4])
col = out / (sys.argv[4] if len(sys.argv) > 4 else "collated")
sf = col / "sample_files"
sf.mkdir(parents=True, exist_ok=True)
cols = ["coverage", "phenotype", "haplotypes", "evidence_status", "concordance", "stats", "flagstat",
        "readtyping", "readtyping_haplotypes"]
rows = ["\t".join(["id", "control", "sample", "barcode", "expected"] + cols)]
for d in sorted(p for p in inp.iterdir() if p.is_dir()):
    s = d.name
    rt = res / "per_sample_processing" / s / "read_typing"
    src = {"coverage": d / f"{s}.coverage.txt", "phenotype": out / s / f"{s}.ABOPhenotype.txt",
           "haplotypes": d / f"{s}.Haplotypes.tsv", "evidence_status": out / s / f"{s}.evidence_status.tsv",
           "concordance": out / s / f"{s}.concordance.tsv", "stats": d / f"{s}.stats", "flagstat": d / f"{s}.flagstat",
           "readtyping": rt / f"{s}.ReadTyping.tsv", "readtyping_haplotypes": rt / f"{s}.ReadTypingHaplotypes.tsv"}
    cells = []
    for c in cols:
        f = src[c]
        if f.exists():
            shutil.copy(f, sf / f.name)
            cells.append(f"sample_files/{f.name}")
        else:
            cells.append("")
    rows.append("\t".join([s, "", "", "", ""] + cells))
(col / "samples.tsv").write_text("\n".join(rows) + "\n")
subprocess.run(["abotyper-aggregate", "--samples", "samples.tsv", "--panel", str(default_panel_path()), "--threads", "4"],
               cwd=col, check=True, stdout=subprocess.DEVNULL)
print(f"{len(rows) - 1} samples collated in {col}")
