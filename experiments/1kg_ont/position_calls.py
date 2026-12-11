"""Per-position calls (Clair3 + BAM pileup alone) for samples where the two methods agree.

usage: position_calls.py <results_dir> <samples.txt> [--out data/position_calls.tsv]

When the read-level and per-position calls agree, the pipeline reports only the read-level allele pair. "Agree"
allows the per-position call to be less specific: a bare ABO*A (A-subtype step named no subtype) agrees with
A1, A1.02 and A2, and the ABO*A1 family name with A1.02. O and B names cannot be broader than their class
(naming.py), so only agreeing samples with an A allele need their own per-position call. This script copies each
listed sample's per-position outputs from a pipeline results directory (no read_typing files), re-runs
abotyper-aggregate on them, so the per-position call is not replaced by the read-level call, and writes
sample -> per-position ExtendedGenotype. Use the abotyper-core version the pipeline ran.
"""
import argparse
import csv
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

FILES = {'': ('ABOPhenotype.txt',), 'clair2metrics': ('evidence_status.tsv', 'concordance.tsv', 'Haplotypes.tsv'),
         'alignment': ('coverage.txt', 'stats', 'flagstat')}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('results_dir', type=Path)
    ap.add_argument('samples', type=Path, help='one sample per line, as named in the pipeline samplesheet')
    ap.add_argument('--out', default='data/position_calls.tsv')
    a = ap.parse_args()
    samples = [s.strip() for s in a.samples.read_text().splitlines() if s.strip()]
    with tempfile.TemporaryDirectory() as tmp:
        for s in samples:
            src = a.results_dir / 'per_sample_processing' / s
            dst = Path(tmp) / 'per_sample_processing' / s / 'combined'
            dst.mkdir(parents=True)
            for sub, names in FILES.items():
                for n in names:
                    f = src / sub / f'{s}.{n}'
                    if f.exists():          # no phased VCF -> no Haplotypes.tsv
                        shutil.copy(f, dst)
        subprocess.run(['abotyper-aggregate', 'per_sample_processing', '--threads', '4'], cwd=tmp, check=True,
                       stdout=subprocess.DEVNULL)
        df = pd.read_csv(Path(tmp) / 'ABO_result.txt', sep='\t', header=[0, 1])
    ids = df.iloc[:, 1].astype(str)
    calls = dict(zip(ids, df[('Result', 'ExtendedGenotype')].astype(str)))
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'position_call'])
        for s in samples:
            w.writerow([s, calls[s]])
    print(f'{len(samples)} per-position calls written to {a.out}')


if __name__ == '__main__':
    main()
