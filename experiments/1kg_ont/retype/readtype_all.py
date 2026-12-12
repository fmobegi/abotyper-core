"""Re-run abotyper-readtyper on every sample's BAM; writes <out>/<sample>/read_typing/<sample>.ReadTyping*.tsv.

usage: readtype_all.py <results_dir> <out_dir> <ref.fasta> [threads]
"""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

res, out, ref = Path(sys.argv[1]), Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
threads = int(sys.argv[4]) if len(sys.argv) > 4 else 6
ps = res / "per_sample_processing"


def run(s):
    d = out / "per_sample_processing" / s / "read_typing"
    d.mkdir(parents=True, exist_ok=True)
    cmd = ["abotyper-readtyper", "--bam", str(ps / s / "alignment" / f"{s}.bam"), "--ref", str(ref), "--sample", s,
           "--out", str(d / f"{s}.ReadTyping.tsv"), "--haplotypes-out", str(d / f"{s}.ReadTypingHaplotypes.tsv")]
    r = subprocess.run(cmd, capture_output=True, text=True)
    return s, r.returncode, r.stderr[-300:]


samples = sorted(p.name for p in ps.iterdir() if (p / "alignment" / f"{p.name}.bam").exists())
fails = 0
with ThreadPoolExecutor(threads) as ex:
    for s, rc, err in ex.map(run, samples):
        if rc:
            fails += 1
            print(s, "FAILED", err)
print(f"{len(samples)} samples read-typed, {fails} failed -> {out}")
