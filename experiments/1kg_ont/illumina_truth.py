"""ABO allele class per haplotype from the NYGC 30x Illumina phased calls (GRCh38).

usage: illumina_truth.py <abo_gt.tsv> <vcf_samples.txt> <r10_samples.tsv> <out.tsv>

abo_gt.tsv is `bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n'` over chr9:133255600-133257600.
The GRCh38 reference carries the O1 deletion (c.261delG), so a haplotype WITHOUT the T>TC
insertion at chr9:133257521 is O1. The other sites are mapped from NG_006669.2 in data/hg38_sites.tsv
(made with hg38_sites.py). ABO is on the minus strand, so the GRCh38 alleles are the complements
of the coding change.
"""
import collections
import csv
import sys

SITES = {
    'ins261': (133257521, 'T', 'TC'),     # c.261G (not O1)
    'c467T': (133256264, 'G', 'A'),       # c.467C>T (A1.02, A2)
    'c526G': (133256205, 'G', 'C'),       # c.526C>G (B)
    'c703A': (133256028, 'C', 'T'),       # c.703G>A (B)
    'c796A': (133255935, 'G', 'T'),       # c.796C>A (B)
    'c802A': (133255929, 'C', 'T'),       # c.802G>A (O2)
    'c803C': (133255928, 'C', 'G'),       # c.803G>C (B)
    'c1061del': (133255669, 'CG', 'C'),   # c.1061delC (A2)
}


def read_genotypes(gt_path, samples):
    alt = {k: [[0, 0] for _ in samples] for k in SITES}
    phased = [True] * len(samples)
    for ln in open(gt_path):
        f = ln.rstrip('\n').split('\t')
        pos, ref, alts = int(f[0]), f[1], f[2].split(',')
        for k, (p, r, x) in SITES.items():
            if pos == p and ref == r and x in alts:
                idx = str(alts.index(x) + 1)
                for i, gt in enumerate(f[3:]):
                    if '|' not in gt:
                        phased[i] = False
                    al = gt.replace('|', '/').split('/')
                    for h in (0, 1):
                        alt[k][i][h] = int(al[h] == idx)
    return alt, phased


def allele_class(alt, i, h):
    def has(k):
        return alt[k][i][h]
    if not has('ins261'):
        return 'O1'
    if has('c802A'):
        return 'O2'
    if has('c796A') and has('c803C'):
        return 'B'
    if has('c1061del'):
        return 'A2'
    if has('c467T'):
        return 'A1.02'
    return 'A1'


def main(gt_path, samples_path, meta_path, out_path):
    samples = [s.strip() for s in open(samples_path) if s.strip()]
    pop = {r['vcf_id']: f"{r['superpopulation']}/{r['population']}" for r in csv.DictReader(open(meta_path), delimiter='\t')}
    alt, phased = read_genotypes(gt_path, samples)
    rows = []
    for i, s in enumerate(samples):
        h = sorted([allele_class(alt, i, 0), allele_class(alt, i, 1)])
        family = ''.join(sorted((h[0][0], h[1][0]), key='ABO'.index))
        rows.append([s, h[0], h[1], family, 'phased' if phased[i] else 'UNPHASED', pop.get(s, '')])
    with open(out_path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['sample', 'hap1', 'hap2', 'family', 'phasing', 'population'])
        w.writerows(rows)
    print(f'{len(rows)} samples:', dict(collections.Counter(r[3] for r in rows)))


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
