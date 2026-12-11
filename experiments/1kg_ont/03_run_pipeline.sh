#!/usr/bin/env bash
# Type the R10 FASTQs with nf-core/abotyper.
#
# usage: 03_run_pipeline.sh <fastq_dir> <out_dir> [extra nextflow arguments...]
#   local Docker:  03_run_pipeline.sh fastq results -profile docker
#   AWS Batch:     03_run_pipeline.sh s3://<bucket>/input results_s3 -profile docker -c awsbatch.config
#                  (with an s3:// fastq_dir the samplesheet lists s3:// paths; the FASTQ names are read from data/r10_samples.tsv)
#
# The run used for the results in data/ was the pipeline development version 1.1.0dev at commit 2ded272
# (https://github.com/fmobegi/abotyper, branch dev; abotyper-core 0.4.1, panel 2.3.0), with Clair3 run on
# every sample (--clair3_mode always) and the default Clair3 model r1041_e82_400bps_sup_v500.
set -euo pipefail
fq=${1:?usage: 03_run_pipeline.sh <fastq_dir> <out_dir> [nextflow args]}
out=${2:?usage: 03_run_pipeline.sh <fastq_dir> <out_dir> [nextflow args]}
shift 2
here=$(cd "$(dirname "$0")" && pwd)
pipeline=${PIPELINE:-fmobegi/abotyper}
revision=${REVISION:-2ded272}

{
    echo "sample,fastq_1,control,barcode"
    tail -n +2 "$here/data/r10_samples.tsv" | cut -f1 | while read -r s; do echo "$s,${fq%/}/$s.fastq.gz,,"; done
} > samplesheet_r10.csv

nextflow run "$pipeline" -r "$revision" \
    --input samplesheet_r10.csv --outdir "$out" --clair3_mode always \
    -ansi-log false "$@"
