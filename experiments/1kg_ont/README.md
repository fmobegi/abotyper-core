# 1000 Genomes nanopore genomes: concordance with Illumina 30x

An external check of nf-core/abotyper, the pipeline built on abotyper-core, using public data. It typed the 247
samples of the 1000 Genomes Project ONT data set sequenced on R10.4.1 flow cells, and compared the calls with
the ABO alleles of the same samples in the NYGC 30x Illumina phased panel.

**Result:**
- The read-level call matched the Illumina allele classes in **247 of 247 samples** (95% CI 98.5–100), including **all 26 A2 carriers**.
- The per-position call (Clair3 plus BAM pileup) matched in 231. It was wrong in 6, named no A subtype in 5 (a bare ABO\*A where Illumina has A1.02 or A2), and made no call in 5.
- The pipeline sent all 30 samples where the two calls differed, or where the per-position call was missing, to review.
- On AWS Batch, the per-sample steps took **3.75 task-minutes per sample**.

Everything below can be reproduced from the files in `data/` with
[`1kg_ont_concordance.ipynb`](1kg_ont_concordance.ipynb). The scripts rebuild those files from the public data.

![Agreement with Illumina and run time per step](1kg_ont_concordance.png)

## Data

| Data | Source |
| --- | --- |
| ONT reads | `s3://1000g-ont` (public, also at `https://1000g-ont.s3.amazonaws.com`): GRCh38 minimap2 BAMs in `PROCESSED_DATA/ALIGNED_TO_HG38/MINIMAP2_ALIGNED_BAMS/`. Samples come from `PROCESSED_DATA/1kGP_LRSC_500_ONT_Metadata.tsv` with `ONT_pore == R10`, one BAM per sample. Gustafson JA et al. *Genome Res* 2024;34:2061–2073. |
| Expected alleles | NYGC 30x Illumina phased SNV/INDEL/SV panel, chr9 (`1kGP_high_coverage_Illumina.chr9.filtered.SNV_INDEL_SV_phased_panel.vcf.gz`, 1000 Genomes FTP `data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/`). Byrska-Bishop M et al. *Cell* 2022;185:3426–3440. |

Sample identifiers are public Coriell identifiers. The ONT data use GM, the Illumina panel NA.

## Steps

| Step | Command | Writes |
| --- | --- | --- |
| 1. Extract reads over ABO exons 2–7 (chr9:133,250,000–133,276,000) from each BAM and convert them to FASTQ | `./01_fetch_reads.sh fastq 8` | `fastq/*.fastq.gz` (about 1 GB, not stored) |
| 2. Expected allele classes from the Illumina panel | `./02_illumina_truth.sh` | `data/illumina_truth.tsv` |
| 3. Type the FASTQs with the pipeline | `./03_run_pipeline.sh fastq results -profile docker` | `results/` |
| 4. Per-position calls where the two methods agree on an A allele | `python position_calls.py results <samples.txt>` | `data/position_calls.tsv` |
| 5. Compare the calls with the Illumina classes | `python 04_compare.py` | `data/comparison.tsv` |
| 6. Run time per task (AWS Batch runs) | `python batch_runtimes.py --queue <queue> --exclude-prefix ABO_` | `data/batch_tasks.tsv` |
| 7. Tables and figure | run `1kg_ont_concordance.ipynb` | `1kg_ont_concordance.png` |

After step 3, copy the pipeline outputs into `data/`:
- `results/ABO_readtyping_mqc.tsv` becomes `data/ABO_readtyping.tsv`, without its `#` comment lines;
- `results/final_export.csv` becomes `data/final_export.csv`;
- `results/pipeline_info/abotyper_software_mqc_versions.yml` becomes `data/software_versions.yml`.

**Requirements:**
- samtools and bcftools 1.17 or later, built with libcurl;
- Nextflow and Docker, or AWS Batch (`awsbatch.config.example`);
- Python 3.11 or later with pandas and matplotlib, plus Jupyter for the notebook.

**Expected alleles:** `illumina_truth.py` classes each phased Illumina haplotype from eight positions:
- c.261delG: GRCh38 carries the O1 deletion, so a haplotype without the restoring insertion is O1;
- c.802G>A: O2;
- c.796C>A and c.803G>C: B;
- c.1061delC: A2;
- c.467C>T: A1.02;
- otherwise A1.

The GRCh38 coordinates in `data/hg38_sites.tsv` were mapped from NG_006669.2 with `hg38_sites.py`.

**Comparison:** both calls are reduced to unordered pairs of allele classes (A1, A1.02, A2, B, O1, O2).
- The read-level call is the reported call.
- The per-position call is the one the pipeline reports in its QC flags when it differs from the read-level call.
- When the two calls agree, the pipeline reports only the read-level allele pair, and "agree" lets the per-position call be less specific: a bare ABO\*A agrees with A1, A1.02 and A2. O and B names cannot be broader than their class, so for agreeing samples without an A allele the per-position class is the read-level class. For the 75 agreeing samples with an A allele, `position_calls.py` re-runs the aggregation step on their per-position outputs alone (no read-level typing files) to get the per-position call itself.

## The run in `data/`

**Software:**
- nf-core/abotyper development version 1.1.0dev, commit `2ded272` on the `dev` branch of https://github.com/fmobegi/abotyper;
- abotyper-core 0.4.1, variant panel 2.3.0, ISBT allele table v9;
- Clair3 2.0.5 with model `r1041_e82_400bps_sup_v500`, run on every sample (`--clair3_mode always`);
- `data/software_versions.yml` has every tool version.

**Per-position calls (`data/position_calls.tsv`):** the 75 agreeing samples with an A allele were run again with the same pipeline commit and settings (AWS Batch, 4 vCPU / 15 GB per task). Their read-level calls and method agreement were identical to the first run.

**AWS Batch setup:**
- region ap-southeast-2;
- one job queue: spot instances first (m6i, m6a, r6i and c6i in 2xlarge and 4xlarge sizes, 24 vCPU cap), with on-demand instances for overflow (16 vCPU cap);
- the run was resumed once with smaller task requests. Most alignment tasks had run with 12 vCPUs / 60 GB, many samtools tasks with 1 vCPU / 6 GB, and later tasks with 1–4 vCPUs / 2–15 GB. `data/batch_tasks.tsv` records each task's request.

**How run time is counted:**
- run time is task start to stop, so it includes container start and S3 staging;
- queue wait is submission to start;
- the whole run used 15.7 task-hours, including the 14-minute collation step;
- wall time depended mostly on queue capacity, not on computation.

## Files

| File | Content |
| --- | --- |
| `data/r10_bam_keys.txt` | The 247 BAM keys in the bucket |
| `data/r10_samples.tsv` | Sample, Illumina identifier, population, superpopulation, ONT library |
| `data/hg38_sites.tsv` | NG_006669.2 → GRCh38 positions of the primary diagnostic sites |
| `data/illumina_truth.tsv` | Expected allele class per haplotype, genotype family and population |
| `data/ABO_readtyping.tsv`, `data/final_export.csv` | Pipeline outputs of the run (read-level typing table; final export with QC status and flags) |
| `data/position_calls.tsv` | Per-position call of the 75 samples where the two methods agree on an A allele |
| `data/comparison.tsv` | One row per sample: expected classes, read-level and per-position calls, match flags, reads, QC |
| `data/batch_tasks.tsv` | One row per AWS Batch task: step, sample, queue wait, run time, vCPUs, memory |
| `data/software_versions.yml` | Tool versions reported by the run |
