#!/usr/bin/env bash
# Expected ABO alleles of the R10 samples from the NYGC 30x Illumina phased panel (GRCh38).
#
# usage: 02_illumina_truth.sh [work_dir]
# needs: bcftools >= 1.17 with libcurl, python3
# writes: data/illumina_truth.tsv (sample, hap1, hap2, family, phasing, population)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=${1:-$here/work_truth}
mkdir -p "$work"
cd "$work"

vcf=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr9.filtered.SNV_INDEL_SV_phased_panel.vcf.gz

# The Illumina panel uses NA identifiers where the ONT data use GM.
cut -f2 "$here/data/r10_samples.tsv" | tail -n +2 > r10_samples.txt
bcftools view -r chr9:133255600-133257600 --force-samples -S r10_samples.txt "$vcf" -Oz -o abo_nygc_r10.vcf.gz
bcftools query -l abo_nygc_r10.vcf.gz > vcf_samples.txt
bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n' abo_nygc_r10.vcf.gz > abo_gt.tsv

python3 "$here/illumina_truth.py" abo_gt.tsv vcf_samples.txt "$here/data/r10_samples.tsv" "$here/data/illumina_truth.tsv"
