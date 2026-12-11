"""Map NG_006669.2 positions (1-based) to GRCh38 chr9 positions through a minimap2 alignment.

usage: hg38_sites.py <ng_to_hg38.paf> <panel_positions.tsv> [region_start]

The GRCh38 ABO region (chr9:133240001-133290000) was taken from the UCSC API,
  https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr9;start=133240000;end=133290000
and NG_006669.2 aligned to it with `minimap2 -c --cs=long -x asm5 hg38_abo.fa NG_006669.2.fa > ng_to_hg38.paf`.
panel_positions.tsv has `name<TAB>NG_position<TAB>type` rows (from the abotyper-core variant panel).
region_start is the 0-based start of the region (default 133240000).
Output (stdout): name, NG position, GRCh38 position, type, strand.
data/hg38_sites.tsv is the output for the primary diagnostic positions used by illumina_truth.py.
"""
import re
import sys


def main(paf, posfile, offset=133240000):
    want = {}
    for ln in open(posfile):
        p = ln.split()
        if len(p) >= 2 and p[1].isdigit():
            want[int(p[1])] = (p[0], p[2] if len(p) > 2 else '')
    for ln in open(paf):
        f = ln.rstrip('\n').split('\t')
        qs, qe, strand, ts = int(f[2]), int(f[3]), f[4], int(f[7])
        cs = [x for x in f[12:] if x.startswith('cs:Z:')][0][5:]
        # Walk the alignment: the target moves forward from ts; on the '-' strand the query runs backwards.
        t, q = ts, (qe - 1 if strand == '-' else qs)
        step = -1 if strand == '-' else 1
        qmap = {}
        for op, s in re.findall(r'([=:*+\-~])([A-Za-z0-9]+)', cs):
            if op == '=':
                for _ in s:
                    qmap[q] = t
                    q += step
                    t += 1
            elif op == '*':          # one substitution, written as two letters
                qmap[q] = t
                q += step
                t += 1
            elif op == '+':          # insertion in the query
                for _ in s:
                    qmap[q] = None
                    q += step
            elif op == '-':          # deletion from the query
                t += len(s)
        for ng1, (name, vtype) in sorted(want.items()):
            t0 = qmap.get(ng1 - 1)
            if t0 is not None:
                print(f'{name}\t{ng1}\t{t0 + offset + 1}\t{vtype}\t{strand}')


if __name__ == '__main__':
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], *(int(x) for x in sys.argv[3:]))
