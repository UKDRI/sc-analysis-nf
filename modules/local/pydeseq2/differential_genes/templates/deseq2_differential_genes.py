#!/usr/bin/env python3
"""DESeq2 for one contrast within one group of pseudobulk profiles, with PyDESeq2.

The profiles (one per sample, the summed raw counts in X) are fitted with the design
'~<variable> + <blocking 1> + ...' and the contrast's target is tested against its reference with
DESeq2's Wald test (Love, Huber & Anders 2014, Genome Biol 15:550; PyDESeq2: Muzellec et al. 2023,
Bioinformatics 39:btad547): DeseqDataSet(refit_cooks=True), deseq2(), DeseqStats(contrast=[variable,
target, reference]).summary(), without fold-change shrinkage. p-values are adjusted with
Benjamini-Hochberg after DESeq2's independent filtering, so padj is empty for the genes filtered out.

- Exclusion: the profiles whose exclude_samples_col value (as text) is one of exclude_samples_values
  are left out of this contrast first. Profiles without a value of the variable are left out too.
- The variable is a factor (its values as text); profiles with other levels of the variable stay in
  the fit. A numeric (not bool) blocking column is a continuous covariate; every other blocking column
  is a factor of its values as text.
- Column names are quoted in the formula (`name`), so names with '.', '(', '/' or spaces work.
- Counts that are not integers (e.g. sums of decontX-corrected counts) are rounded to the nearest
  integer, with a warning and a note in the status: DESeq2 models integer counts, and PyDESeq2 refuses
  others.

A contrast that cannot be fitted in this group is skipped with a warning: fewer than min_samples
profiles on a side (a level absent from the group has none), missing values in a blocking column, no
residual degrees of freedom (no more profiles than design columns), or a design matrix that is not of
full rank (e.g. a blocking column confounded with the variable, or constant in this group).

Outputs: the results table '<prefix>.tsv' (feature, baseMean, log2FoldChange, lfcSE, stat, pvalue,
padj; feature is the gene name, var_names) when fitted, and always one status row '<prefix>.status.tsv'
(file, group, contrast, variable, target, reference, status ok or skipped, reason, n_target,
n_reference, note). group is the value of obs[group_col] in this object; note says when the counts
were rounded.
"""

import base64
import csv
import json
import platform
import sys
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import pydeseq2
import yaml
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

adata = ad.read_h5ad("${h5ad}")
group_col = "${group_col}"
min_samples = int("${min_samples}")
n_cpus = int("${task.cpus}")

# The contrast and the output names, as base64-encoded JSON built by the Groovy expression below when
# Nextflow renders this template: base64 holds only letters, digits, '+', '/' and '=', so no contrast
# value is pasted into this script's text
payload = json.loads(base64.b64decode(
    "${groovy.json.JsonOutput.toJson([contrast: contrast, results: prefix + '.tsv', status: prefix + '.status.tsv']).getBytes('UTF-8').encodeBase64()}"
).decode("utf-8"))
contrast = payload["contrast"]
results_name = payload["results"]
status_name = payload["status"]

contrast_id = str(contrast["id"])
variable = str(contrast["variable"])
target = str(contrast["target"])
reference = str(contrast["reference"])
blocking = [column.strip() for column in str(contrast.get("blocking") or "").split(",") if column.strip()]
exclude_col = str(contrast.get("exclude_samples_col") or "").strip()
exclude_values = [value.strip() for value in str(contrast.get("exclude_samples_values") or "").split(",") if value.strip()]

RESULT_COLUMNS = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
STATUS_COLUMNS = [
    "file", "group", "contrast", "variable", "target", "reference", "status", "reason", "n_target", "n_reference", "note",
]


# The group: the value of obs[group_col] in this object (one group per object)
if group_col not in adata.obs.columns:
    raise ValueError(f"Group column '{group_col}' not found in obs of ${h5ad}")
group_values = sorted({str(value) for value in adata.obs[group_col].dropna().unique()})
group = ", ".join(group_values)


def write_status(status, reason, n_target, n_reference, note=""):
    row = {
        "file": results_name if status == "ok" else "",
        "group": group,
        "contrast": contrast_id,
        "variable": variable,
        "target": target,
        "reference": reference,
        "status": status,
        "reason": reason,
        "n_target": n_target,
        "n_reference": n_reference,
        "note": note,
    }
    # Plain tab-separated text, no quoting, so that every reader can split the line on tabs (tabs and line
    # breaks in a value become spaces)
    row = {key: str(value).translate({9: " ", 10: " ", 13: " "}) for key, value in row.items()}
    pd.DataFrame([row], columns=STATUS_COLUMNS).to_csv(status_name, sep="\\t", index=False, quoting=csv.QUOTE_NONE)


def warn(message):
    print(f"WARNING: PYDESEQ2_DIFFERENTIAL_GENES: {group_col} '{group}', contrast '{contrast_id}': {message}", file=sys.stderr)


def skip(reason, n_target, n_reference):
    warn(f"skipped: {reason}")
    write_status("skipped", reason, n_target, n_reference)


# The design's columns: the variable and the blocking columns, each once; a name is quoted in the formula
for column in [variable] + blocking:
    if column not in adata.obs.columns:
        raise ValueError(f"Contrast '{contrast_id}': column '{column}' not found in obs of ${h5ad}")
    if "`" in column:
        raise ValueError(f"Contrast '{contrast_id}': the column name '{column}' contains a backtick, which the design formula cannot quote")
design_columns = [variable] + blocking
if len(set(design_columns)) < len(design_columns):
    raise ValueError(f"Contrast '{contrast_id}': a column is named twice in the variable and blocking columns ({', '.join(design_columns)})")

# Exclusion, for this contrast only, before anything else is counted
n_excluded = 0
if bool(exclude_col) != bool(exclude_values):
    raise ValueError(f"Contrast '{contrast_id}': exclude_samples_col and exclude_samples_values must be set together")
if exclude_col:
    if exclude_col not in adata.obs.columns:
        raise ValueError(
            f"Contrast '{contrast_id}': exclude_samples_col '{exclude_col}' not found in the pseudobulk obs columns. "
            "Only obs columns that are constant within each pseudobulk profile survive aggregation, so this must "
            f"be sample-level metadata. Available columns: {', '.join(map(str, adata.obs.columns))}"
        )
    mask = adata.obs[exclude_col].astype(str).isin(exclude_values).to_numpy()
    n_excluded = int(mask.sum())
    adata = adata[~mask].copy()
    print(
        f"Contrast '{contrast_id}': excluding samples with {exclude_col} in [{', '.join(exclude_values)}]: "
        f"{n_excluded} pseudobulk sample(s) excluded, {adata.n_obs} remaining"
    )

# Profiles without a value of the variable belong to no level
no_level = adata.obs[variable].isna().to_numpy()
if no_level.any():
    adata = adata[~no_level].copy()
    print(
        f"Contrast '{contrast_id}': {int(no_level.sum())} pseudobulk sample(s) without a value of {variable} left out, "
        f"{adata.n_obs} remaining"
    )

# Counts (profiles x genes)
counts = pd.DataFrame(
    adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X),
    index=adata.obs_names,
    columns=adata.var_names.astype(str),
)

# The design factors: the variable as text; a numeric (not bool) blocking column as it is (a continuous
# covariate), any other as text (formulaic encodes a bool or a categorical of numbers inconsistently)
metadata = pd.DataFrame(index=counts.index)
metadata[variable] = adata.obs[variable].astype(str).values
nan_blocking = [column for column in blocking if adata.obs[column].isna().any()]
for column in blocking:
    values = adata.obs[column]
    if pd.api.types.is_numeric_dtype(values.dtype) and not pd.api.types.is_bool_dtype(values.dtype):
        metadata[column] = values.values
    else:
        metadata[column] = values.astype(str).values

# Samples on each side; a level absent from the group has none
level_counts = metadata[variable].value_counts()
n_target = int(level_counts.get(target, 0))
n_reference = int(level_counts.get(reference, 0))
exclusion_note = (
    f" after excluding {n_excluded} sample(s) with {exclude_col} in [{', '.join(exclude_values)}]" if n_excluded else ""
)


def describe(role, level, n):
    if n == 0:
        return f"{role} '{level}' is absent from this group"
    return f"{role} '{level}' has {n} sample(s)"


design = "~" + " + ".join(design_columns)
formula = "~" + " + ".join(f"`{column}`" for column in design_columns)

if n_target < min_samples or n_reference < min_samples:
    skip(
        f"too few samples: {describe('target', target, n_target)}, {describe('reference', reference, n_reference)} "
        f"(minimum {min_samples} per side){exclusion_note}",
        n_target,
        n_reference,
    )
elif nan_blocking:
    skip(f"missing values in the blocking column(s) {', '.join(nan_blocking)}{exclusion_note}", n_target, n_reference)
else:
    # DESeq2 models integer counts; sums of corrected counts are rounded
    note = ""
    deviation = float(np.abs(counts.to_numpy() - np.round(counts.to_numpy())).max()) if counts.size else 0.0
    if deviation > 0:
        note = f"counts rounded to integers (max |x - round(x)| = {deviation:.3g})"
        warn(
            "the pseudobulk counts are not integers (e.g. sums of decontX-corrected counts); rounded to the nearest "
            f"integer for DESeq2 (max |x - round(x)| = {deviation:.3g})"
        )
        counts = counts.round()

    inference = DefaultInference(n_cpus=n_cpus)
    with warnings.catch_warnings():
        # The rank is checked below, with the reason recorded
        warnings.filterwarnings("ignore", message="The design matrix is not full rank")
        dds = DeseqDataSet(
            counts=counts,
            metadata=metadata,
            design=formula,
            refit_cooks=True,
            inference=inference,
        )

    design_matrix = dds.obsm["design_matrix"]
    n_samples, n_design = design_matrix.shape
    rank = int(np.linalg.matrix_rank(design_matrix.to_numpy(dtype=float)))
    if n_samples <= n_design:
        skip(
            f"no residual degrees of freedom ({n_samples} samples{exclusion_note}, {n_design} design columns in "
            f"{design}): DESeq2 needs more samples than design columns to estimate the dispersion",
            n_target,
            n_reference,
        )
    elif rank < n_design:
        skip(
            f"the design {design} is not of full rank ({rank} of {n_design} columns of "
            f"{', '.join(map(str, design_matrix.columns))}): a blocking column is confounded with the variable "
            f"or with another blocking column, or constant in this group{exclusion_note}",
            n_target,
            n_reference,
        )
    else:
        dds.deseq2()
        stats = DeseqStats(dds, contrast=[variable, target, reference], inference=inference)
        stats.summary()

        result = stats.results_df[RESULT_COLUMNS].copy()
        result.insert(0, "feature", result.index.astype(str))
        result.to_csv(results_name, sep="\\t", index=False)
        write_status("ok", "", n_target, n_reference, note)

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "pydeseq2": pydeseq2.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
