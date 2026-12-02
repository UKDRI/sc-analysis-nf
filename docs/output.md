# ukdri/sc-analysis-nf: Output

## Introduction

This page describes the files the pipeline writes to `--outdir`. The stage outputs are added here
as the stages are ported.

## Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - `params.json`: every parameter of the run, as used.
  - `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`,
    `execution_trace_<timestamp>.txt`, `pipeline_dag_<timestamp>.html`: Nextflow's own reports.
  - `pipeline_report.html`, `pipeline_report.txt`: the completion summary, written only with
    `--email` or `--email_on_fail`.

</details>

Nextflow's reports describe the run: which tasks ran, with what resources, for how long. They help
to troubleshoot errors and to tune resources. `--help` and `--version` write none of these files.
A run that stops early (an unknown parameter, a stage that is not ported yet) still writes
Nextflow's own reports, but no `params.json`.
