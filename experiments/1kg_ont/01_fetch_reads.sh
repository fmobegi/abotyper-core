#!/usr/bin/env bash
# Extract the ABO exon 2-7 region from the 1000 Genomes ONT (R10.4.1) GRCh38 BAMs and write one FASTQ per sample.
#
# usage: 01_fetch_reads.sh <out_dir> [threads]
# needs: samtools >= 1.17 built with libcurl (reads the public bucket over HTTPS, no AWS account needed)
#
# data/r10_bam_keys.txt lists one BAM per R10 sample. It was made from the bucket listing
# (PROCESSED_DATA/ALIGNED_TO_HG38/MINIMAP2_ALIGNED_BAMS/) and the sample metadata
# (PROCESSED_DATA/1kGP_LRSC_500_ONT_Metadata.tsv, ONT_pore == R10), taking the first BAM per sample.
set -euo pipefail
out=${1:?usage: 01_fetch_reads.sh <out_dir> [threads]}
threads=${2:-8}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"

fetch_one() {
    set -euo pipefail
    key=$1; out=$2
    s=$(basename "$key" | cut -d- -f1)
    [ -s "$out/$s.fastq.gz" ] && return 0
    tmp=$(mktemp -d)
    ok=0
    for i in 1 2 3; do
        (cd "$tmp" && samtools view -b -o "$tmp/$s.bam" "https://1000g-ont.s3.amazonaws.com/$key" chr9:133250000-133276000) && { ok=1; break; }
        sleep 5
    done
    [ "$ok" = 1 ] || { echo "failed to fetch $s" >&2; rm -rf "$tmp"; return 1; }
    samtools fastq "$tmp/$s.bam" 2>/dev/null | gzip > "$out/$s.fastq.gz.tmp"
    mv "$out/$s.fastq.gz.tmp" "$out/$s.fastq.gz"
    echo -e "$s\t$(samtools view -c "$tmp/$s.bam")" >> "$out/read_counts.tsv"
    rm -rf "$tmp"
}
export -f fetch_one

grep -v '^$' "$here/data/r10_bam_keys.txt" | xargs -P "$threads" -I{} bash -c 'fetch_one "$1" "$2"' _ {} "$out"
echo "$(ls "$out"/*.fastq.gz | wc -l) FASTQ files in $out"
