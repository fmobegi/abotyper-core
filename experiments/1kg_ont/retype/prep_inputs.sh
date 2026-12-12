#!/bin/bash
# usage: prep_inputs.sh <results_dir> <inputs_dir> <NG_006669.2.fasta> <abo_variant_panel.bed>
# Rebuilds each sample's mpileup from its published BAM with the pipeline's SAMTOOLS_MPILEUP arguments
# (-a -B -d 0 -Q 7 -q 1, panel BED, NG_006669.2) and collects the other per-position inputs.
set -eu
R=$1; O=$2; REF=$3; BED=$4
n=0; skipped=0
for d in $R/per_sample_processing/*/; do
  s=$(basename $d); o=$O/$s
  # skip samples whose files are still downloading
  [ -s $d/alignment/$s.bam.bai ] && [ -s $d/alignment/$s.coverage.txt ] && [ -f $d/$s.ABOPhenotype.txt ] || { skipped=$((skipped+1)); continue; }
  mkdir -p $o
  [ -s $o/$s.pileup.gz ] || { samtools mpileup --fasta-ref $REF -a -B -d 0 -Q 7 -q 1 -l $BED $d/alignment/$s.bam 2>/dev/null | gzip -c > $o/$s.pileup.gz; }
  cp $d/clair2metrics/$s.clair3.AlignmentStatistics.tsv $o/$s.clair.AlignmentStatistics.tsv 2>/dev/null || true
  for f in alignment/$s.coverage.txt alignment/$s.stats alignment/$s.flagstat clair2metrics/$s.Haplotypes.tsv; do [ -f $d/$f ] && cp $d/$f $o/; done
  n=$((n+1))
done
echo "$n samples prepared in $O; $skipped skipped (incomplete download)"
