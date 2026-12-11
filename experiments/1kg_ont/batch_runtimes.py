"""Per-task run times of an nf-core/abotyper run on AWS Batch.

Lists the SUCCEEDED jobs of a Batch queue with the AWS CLI and writes one row per task:
step, sample, queue wait, run time, vCPUs and memory. Job and instance identifiers are not kept.

usage: batch_runtimes.py --queue <job queue> [--region ap-southeast-2] [--profile NAME]
                         [--exclude-prefix ABO_] [--out data/batch_tasks.tsv]

Run time is from task start to stop on the instance, so it includes container start and S3 staging.
Queue wait is from submission to start. The run-level steps (panel to BED, collation, MultiQC) keep
only their latest task, so a rerun on the same queue does not count them twice.
"""
import argparse
import csv
import json
import re
import subprocess

STEPS = ["ABOTYPERCORE_CLAIR2HAPLOTYPES", "ABOTYPERCORE_CLAIR2METRICS", "ABOTYPERCORE_PILEUP2METRICS",
         "ABOTYPERCORE_PREDICTPHENOTYPE", "ABOTYPERCORE_READTYPER", "ABOTYPERCORE_PANELTOBED", "ABOTYPERCORE_AGGREGATE",
         "BCFTOOLS_NORM", "BCFTOOLS_QUERY", "BCFTOOLS_VIEW", "CLAIR3", "MINIMAP2_ALIGN", "NANOPLOT", "MULTIQC",
         "SAMTOOLS_COVERAGE", "SAMTOOLS_FLAGSTAT", "SAMTOOLS_MPILEUP", "SAMTOOLS_STATS"]
# Batch job names are the Nextflow task name with ':', ' ' and '()' removed, e.g.
# NFCORE_ABOTYPERABOTYPERCLAIR3_HG00096 or NFCORE_ABOTYPERABOTYPERNANOPLOT_ABO_AB_barcode02
STEP = re.compile(r"^.*(?P<step>" + "|".join(sorted(STEPS, key=len, reverse=True)) + r")(?:_(?P<sample>.*))?$")
RUN_LEVEL = {"ABOTYPERCORE_PANELTOBED", "ABOTYPERCORE_AGGREGATE", "MULTIQC"}


def aws(args, region, profile):
    cmd = ["aws", *args, "--region", region, "--output", "json"]
    if profile:
        cmd += ["--profile", profile]
    return json.loads(subprocess.check_output(cmd))


def list_jobs(queue, region, profile):
    ids, token = [], None
    while True:
        a = ["batch", "list-jobs", "--job-queue", queue, "--job-status", "SUCCEEDED", "--max-results", "1000"]
        if token:
            a += ["--next-token", token]
        r = aws(a, region, profile)
        ids += [j["jobId"] for j in r["jobSummaryList"]]
        token = r.get("nextToken")
        if not token:
            break
    jobs = []
    for i in range(0, len(ids), 100):
        jobs += aws(["batch", "describe-jobs", "--jobs", *ids[i:i + 100]], region, profile)["jobs"]
    return jobs


def task_rows(jobs, exclude_prefix=None):
    rows, latest = [], {}
    for j in jobs:
        if not (j.get("startedAt") and j.get("stoppedAt")):
            continue
        m = STEP.search(j["jobName"])
        step, sample = (m.group("step"), m.group("sample") or "") if m else (j["jobName"], "")
        if exclude_prefix and sample.startswith(exclude_prefix):
            continue
        req = {x["type"]: x["value"] for x in j.get("container", {}).get("resourceRequirements", [])}
        row = {"step": step, "sample": "" if step in RUN_LEVEL else sample,
               "queue_wait_s": round((j["startedAt"] - j["createdAt"]) / 1000, 1),
               "run_s": round((j["stoppedAt"] - j["startedAt"]) / 1000, 1),
               "vcpus": req.get("VCPU", ""), "memory_mib": req.get("MEMORY", ""), "_stop": j["stoppedAt"]}
        if step in RUN_LEVEL:
            if step not in latest or row["_stop"] > latest[step]["_stop"]:
                latest[step] = row
        else:
            rows.append(row)
    rows += latest.values()
    for r in rows:
        r.pop("_stop")
    return sorted(rows, key=lambda r: (r["step"], r["sample"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--queue", required=True)
    ap.add_argument("--region", default="ap-southeast-2")
    ap.add_argument("--profile")
    ap.add_argument("--exclude-prefix", help="drop tasks of samples whose name starts with this (e.g. test samples)")
    ap.add_argument("--jobs-json", help="read saved describe-jobs output instead of calling AWS")
    ap.add_argument("--out", default="data/batch_tasks.tsv")
    a = ap.parse_args()
    if a.jobs_json:
        jobs = json.load(open(a.jobs_json))
        jobs = jobs["jobs"] if isinstance(jobs, dict) else jobs   # describe-jobs output or a bare list
    else:
        jobs = list_jobs(a.queue, a.region, a.profile)
    rows = task_rows(jobs, a.exclude_prefix)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} tasks written to {a.out}")


if __name__ == "__main__":
    main()
