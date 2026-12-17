#!/usr/bin/env python3
"""Markers JSON of the differential genes: the top genes up and down per group and contrast.

For every fitted group and contrast (status 'ok' in status/*, its table in results/*), the genes with
padj < thr_adj_pvalue and |log2FoldChange| >= min_logfc are split by the sign of the fold change; the
up set is ordered by the Wald statistic descending, the down set ascending, and each keeps its n_top
first genes. Genes without padj (DESeq2's independent filtering) are left out. Empty sets are omitted.

Set ids are genes<sep><contrast><sep><group><sep><up|down>, with the group's value as in obs (not the
file-safe name). A fit's note (e.g. counts rounded to integers) is added to its sets' descriptions.
NaN and infinite values are written as null, so that the JSON is valid.
"""

import csv
import glob
import gzip
import json
import math
import os
import platform

import numpy as np
import pandas as pd
import yaml

prefix = "${prefix}"
project_name = "${project_name}"
group_col = "${group_col}"
thr_adj_pvalue = float("${thr_adj_pvalue}")
n_top = int("${n_top}")
min_logfc = float("${min_logfc}")
# Separator between the parts of a set id (genes<sep><contrast><sep><group><sep><direction>)
sep = "${sep}"

if sep == "":
    raise ValueError("The set id separator (--markers_sep) must not be empty")

# Columns written by PYDESEQ2_DIFFERENTIAL_GENES (pydeseq2 DeseqStats.results_df) and in its status files
numeric_cols = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
status_cols = ["file", "group", "contrast", "variable", "target", "reference", "status", "note"]
# pandas to_csv writes NaN as an empty field; only those (and explicit NaN spellings) are missing
# values. Restricting NA parsing to the numeric columns keeps a gene called "NA" or "NULL" as a feature
# name instead of turning it into NaN.
na_strings = ["", "NaN", "nan", "NA"]


def to_float(x):
    """Python float, or None for NaN/inf so that the JSON stays valid."""
    if x is None:
        return None
    x = float(x)
    return x if math.isfinite(x) else None


def read_statuses(directory):
    """The status rows of every fit, as text, sorted by result file name."""
    frames = []
    for path in sorted(glob.glob(os.path.join(directory, "*"))):
        # Plain tab-separated text, not quoted
        frame = pd.read_csv(path, sep="\\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE).fillna("")
        missing = [col for col in status_cols if col not in frame.columns]
        if missing:
            raise ValueError(f"{path} is missing column(s): {', '.join(missing)}")
        frames.append(frame)
    if not frames:
        return pd.DataFrame(columns=status_cols)
    return pd.concat(frames, ignore_index=True).sort_values("file", kind="stable")


def read_results(path):
    df = pd.read_csv(
        path,
        sep="\\t",
        dtype={"feature": str},
        keep_default_na=False,
        na_values={col: na_strings for col in numeric_cols},
    )
    missing = [col for col in ["feature"] + numeric_cols if col not in df.columns]
    if missing:
        raise ValueError(f"{path} is missing column(s): {', '.join(missing)}")
    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    # pydeseq2 independent filtering leaves padj as NaN for genes that were not tested.
    return df[df["padj"].notna()]


def to_set(df, description):
    return {
        "description": description,
        "list_name": [str(x) for x in df["feature"]],
        "list_p_value": [to_float(x) for x in df["pvalue"]],
        "list_p_value_adjusted": [to_float(x) for x in df["padj"]],
        "list_logFC": [to_float(x) for x in df["log2FoldChange"]],
        "list_score": [to_float(x) for x in df["stat"]],
        "list_base_mean": [to_float(x) for x in df["baseMean"]],
    }


# main
statuses = read_statuses("status")
fitted = statuses[statuses["status"] == "ok"]
# Flushed at once, so that this output comes before an error message when stdout and stderr end up in one file
print(f"{len(fitted)} of {len(statuses)} group and contrast pairs were fitted", flush=True)

marker_sets_by_id = {}

for _, entry in fitted.iterrows():
    group = entry["group"]
    contrast = entry["contrast"]
    variable = entry["variable"]
    target = entry["target"]
    reference = entry["reference"]

    # The id parts must not contain the separator, otherwise ids cannot be split again.
    for part_name, part in [("contrast", contrast), (f"{group_col} value", group)]:
        if sep in part:
            raise ValueError(
                f"The {part_name} '{part}' contains the set id separator '{sep}', so its "
                f"set ids could not be split; choose a different --markers_sep"
            )

    df = read_results(os.path.join("results", entry["file"]))
    significant = df[(df["padj"] < thr_adj_pvalue) & (df["log2FoldChange"].abs() >= min_logfc)]

    df_up = (
        significant[significant["log2FoldChange"] > 0]
        .sort_values("stat", ascending=False)
        .head(n_top)
    )
    df_down = (
        significant[significant["log2FoldChange"] < 0]
        .sort_values("stat", ascending=True)
        .head(n_top)
    )

    base_description = (
        f"Differential genes - {group_col} {group} - {contrast}: "
        f"{variable} {target} vs {reference}"
    )
    # e.g. that the counts were rounded to integers for DESeq2
    note = f" ({entry['note']})" if entry["note"] else ""

    for direction, df_set, label in [
        ("up", df_up, f"higher in {target}"),
        ("down", df_down, f"lower in {target}"),
    ]:
        # Empty sets are omitted, as in the downstream marker JSON.
        if df_set.shape[0] == 0:
            continue
        set_id = f"genes{sep}{contrast}{sep}{group}{sep}{direction}"
        if set_id in marker_sets_by_id:
            raise ValueError(f"Duplicate marker set id '{set_id}' (result file {entry['file']})")
        marker_sets_by_id[set_id] = to_set(df_set, f"{base_description} - {label}{note}")

params = {
    "method": "pydeseq2 Wald test on pseudobulk profiles",
    "corr_method": "benjamini-hochberg",
    "n_top": n_top,
    "threshold_adj_pvalue": thr_adj_pvalue,
    "min_logfc": min_logfc,
    "group_col": group_col,
    "set_id_separator": sep,
}

marker_sets = {
    "project_name": project_name,
    "sets": marker_sets_by_id,
    "params": params,
    "method_summary": (
        "Differential genes per contrast are detected with PyDESeq2 on pseudobulk profiles (per sample "
        "and group label), tested within each instance of the group label."
    ),
}

# write output json; allow_nan=False guarantees valid JSON (NaN/inf were mapped to None)
with gzip.open(f"{prefix}.json.gz", "wt") as f:
    json.dump(marker_sets, f, allow_nan=False)

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
