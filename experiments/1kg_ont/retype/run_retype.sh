#!/bin/bash
# Re-type a finished pipeline run with the installed abotyper-core: per-position from the pileups and Clair3 calls,
# read-level from the alignments, then the pipeline's aggregation step; copies the outputs into ../data/.
# usage: run_retype.sh <results_dir> <NG_006669.2.fasta> <work_dir> [threads]
set -eu
here=$(cd "$(dirname "$0")" && pwd); R=$1; REF=$2; W=$3; T=${4:-6}
python -c "import abotyper_core; print('abotyper-core', abotyper_core.__version__)"
bash "$here/prep_inputs.sh" "$R" "$W/inputs" "$REF" "$R/pipeline_info/abo_variant_panel.bed"
python "$here/harness.py" "$W/inputs" "$W/position"
python "$here/readtype_all.py" "$R" "$W/readlevel" "$REF" "$T"
python "$here/collate.py" "$W/readlevel" "$W/inputs" "$W/position" collated
d="$here/../data"
grep -v '^#' "$W/position/collated/ABO_readtyping_mqc.tsv" > "$d/ABO_readtyping.tsv"
cp "$W/position/collated/final_export.csv" "$d/final_export.csv"
cut -f1,2 "$W/position/calls.tsv" | sed '1s/.*/sample\tposition_call/' > "$d/position_calls.tsv"
