"""Compare nf-core/abotyper calls on the 1000 Genomes R10 data with the NYGC 30x Illumina genotypes.

usage: 04_compare.py [--truth data/illumina_truth.tsv] [--readtyping data/ABO_readtyping.tsv]
                     [--export data/final_export.csv] [--position-calls data/position_calls.tsv]
                     [--out data/comparison.tsv]

Inputs are the pipeline's read-level typing table (ABO_readtyping_mqc.tsv without its comment lines) and its
final export (final_export.csv). Both calls are reduced to unordered pairs of allele classes (A1, A1.02, A2, B,
O1, O2) and compared with the Illumina classes:
  read-level call  - the reported call (the ISBT allele pair that best explains the reads);
  per-position call - the Clair3 + BAM pileup call. The pipeline reports it in the QC flags when it differs from
                      the read-level call. When the methods agree it may be less specific (a bare ABO*A agrees
                      with A1, A1.02 and A2), so for agreeing samples with an A allele it is taken from
                      position_calls.tsv (retype/harness.py); O and B names cannot be broader than their class,
                      so for the other agreeing samples it equals the read-level class.
"""
import argparse
import csv
import re

CLASS_PREFIX = (('A1.02', 'A1.02'), ('A1', 'A1'), ('A2', 'A2'), ('BW', 'B'), ('B', 'B'),
                ('O.01', 'O1'), ('O.02', 'O2'), ('O.03', 'O3'))


def allele_class(allele):
    a = allele.replace('ABO*', '').strip()
    return next((c for p, c in CLASS_PREFIX if a.startswith(p)), a or '?')


def class_pair(call):
    alleles = [x for x in call.split('/') if x]
    return '/'.join(sorted(allele_class(a) for a in alleles)) if len(alleles) == 2 else ''


def family(pair):
    return ''.join(sorted((c[0] for c in pair.split('/')), key='ABO'.index)) if pair else ''


def has_a(cls):
    return any(c.startswith('A') for c in cls.split('/'))


def compare(truth_path, readtyping_path, export_path, position_calls_path):
    position = {r['sample']: r['position_call'] for r in csv.DictReader(open(position_calls_path), delimiter='\t')}
    truth = {r['sample']: r for r in csv.DictReader(open(truth_path), delimiter='\t')}
    export = {r['Sample ID']: r for r in csv.DictReader(open(export_path))}
    rows = []
    for r in csv.DictReader(open(readtyping_path), delimiter='\t'):
        sample = re.sub(r'^GM', 'NA', r['Sample'])
        t = truth.get(sample)
        if not t:
            continue
        e = export.get(r['Sample'], {})
        expected = '/'.join(sorted((t['hap1'], t['hap2'])))
        read_cls = class_pair(r['Read-level call'])
        methods = r['Method agreement']
        flags = e.get('QC Flags', '')
        m = re.search(r'position \w+ (ABO\*\S+/ABO\*\S+)', flags)
        if methods.startswith('position caller no call'):
            pos_call, pos_cls = 'no call', ''
        elif m:
            pos_call, pos_cls = m.group(1), class_pair(m.group(1))
        elif has_a(read_cls):
            if r['Sample'] not in position:
                raise SystemExit(f"{r['Sample']}: methods agree on an A allele but it is not in {position_calls_path}")
            pos_call = position[r['Sample']]
            pos_cls = class_pair(pos_call)
        else:
            pos_call, pos_cls = 'same as read-level', read_cls
        rows.append({
            'sample': sample, 'population': t['population'], 'expected': expected, 'expected_family': t['family'],
            'readlevel_call': r['Read-level call'], 'readlevel_class': read_cls, 'readlevel_match': read_cls == expected,
            'position_call': pos_call, 'position_class': pos_cls, 'position_match': pos_cls == expected,
            'methods': 'agree' if methods == 'agree' else ('no position call' if pos_call == 'no call' else 'disagree'),
            'informative_reads': int(r['Informative reads']), 'margin': float(r['Margin']),
            'minor_allele_share': float(r['Minor allele share']), 'phenotype': e.get('ABO Pheno Type', ''),
            'a_subtype': e.get('A Subtype', ''), 'qc_status': e.get('QC Status', r['Final QC']), 'qc_flags': flags,
        })
    return sorted(rows, key=lambda x: (x['population'], x['sample']))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--truth', default='data/illumina_truth.tsv')
    ap.add_argument('--readtyping', default='data/ABO_readtyping.tsv')
    ap.add_argument('--export', default='data/final_export.csv')
    ap.add_argument('--position-calls', default='data/position_calls.tsv')
    ap.add_argument('--out', default='data/comparison.tsv')
    a = ap.parse_args()
    rows = compare(a.truth, a.readtyping, a.export, a.position_calls)
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    n = len(rows)
    a2 = [r for r in rows if 'A2' in r['expected']]
    print(f'samples: {n}')
    print(f"read-level classes match Illumina: {sum(r['readlevel_match'] for r in rows)}/{n}")
    print(f"A2 carriers called A2: {sum('A2' in r['readlevel_class'] for r in a2)}/{len(a2)}")
    print(f"per-position classes match Illumina: {sum(r['position_match'] for r in rows)}/{n} "
          f"(disagree {sum(r['methods'] == 'disagree' for r in rows)}, no call {sum(r['methods'] == 'no position call' for r in rows)})")
    print(f"QC PASS {sum(r['qc_status'] == 'PASS' for r in rows)}, REVIEW {sum(r['qc_status'] == 'REVIEW' for r in rows)}")
    print(f'written: {a.out}')


if __name__ == '__main__':
    main()
