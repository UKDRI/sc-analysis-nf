#!/usr/bin/env python3

import json
import platform

import pandas as pd
import yaml

# The input is a symlink into the previous task's work directory; never write through it
if "${sizes_tsv}" == "${prefix}.tsv":
    raise ValueError("CUSTOM_COLLECTSIZES: input and output are both named ${prefix}.tsv; set a different ext.prefix")

sizes_path = "${sizes_tsv}"

df = pd.read_csv(sizes_path, sep="\\t")

df = df.pivot(columns="state", index="sample", values="size")

# pipeline order: doublet removal runs before the QC thresholds
state_order = ["unfiltered", "filtered", "dedoubleted", "thresholded"]
state_order = [col for col in state_order if col in df.columns]

df = df[state_order].T

# Add a total column
df["total"] = df.sum(axis=1)

df.to_csv("${prefix}.tsv", sep="\\t")

# MultiQC

with open("${prefix}_mqc.json", "w") as f_json:
    json.dump({
        "id": "${prefix}",
        "plot_type": "table",
        "section_name": "Number of cells",
        "description": "The number of cells present in each sample at different pipeline stages.",
        "data": df.to_dict()
    },
    f_json)

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "pandas": pd.__version__
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
