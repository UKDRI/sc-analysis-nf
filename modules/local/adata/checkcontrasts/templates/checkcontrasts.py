#!/usr/bin/env python3
"""Check the input object of --stage differential_genes against the contrasts before any analysis.

Reads only what it checks, with h5py and anndata.io.read_elem: obs, the var names and whether
layers['counts'] exists. Every problem found is reported (one ERROR line each) before the task fails:
- the object has no layers['counts'] (the pseudobulk profiles are sums of the raw counts);
- the var names are not unique (the result tables name the genes);
- obs has no group column or no sample column;
- a contrast names a variable, blocking or exclude column that obs does not have, names a column twice
  in its variable and blocking columns, or a column name with a backtick (the design formula quotes the
  names with backticks);
- a contrast's target or reference is not a value of its variable column, or target = reference;
- a contrast's variable or blocking column has more than one value within a sample and group: a
  pseudobulk profile is one sample in one group, and decoupler would split such a sample into several
  profiles (pseudoreplication);
- an exclude column is not constant within the samples (only sample-level columns survive the
  pseudobulk aggregation), or only one of exclude_samples_col and exclude_samples_values is set;
- the sample column has cells without a value;
- the file names would be ambiguous: a file-safe group name (as ADATA_SPLITCOL names its files) or a
  file-safe contrast id contains one of the separators of the result file names
  ('<id><group_sep><group><contrast_sep><contrast>'), a separator forms across the parts of a name,
  or two contrast ids give the same file-safe name. File-safe: every character other than letters,
  digits and '_' becomes '_', runs of '_' become one, an empty result becomes 'unnamed'.
Warns (WARNING lines on stderr, and one line each in warnings.txt, which is always written) when:
- a blocking column is numeric: DESeq2 then models it as a continuous covariate (one slope), not as
  categories;
- exclude values match no sample.
The values of the variable and exclude columns are compared as text, as the DESeq2 step does.
"""

import csv
import platform
import re
import sys

import anndata as ad
import h5py
import pandas as pd
import yaml
from anndata.io import read_elem

h5ad = "${h5ad}"
contrasts_path = "${contrasts}"
group_col = "${group_col}"
sample_col = "${sample_col}"
# Separators of the result file names: '<id><group_sep><group file name><contrast_sep><contrast file name>'
group_sep = "${group_sep}"
contrast_sep = "${contrast_sep}"

REQUIRED_COLUMNS = ["id", "variable", "reference", "target"]
OPTIONAL_COLUMNS = ["blocking", "exclude_samples_col", "exclude_samples_values"]

errors = []
warning_messages = []


def warn(message):
    print(f"WARNING: ADATA_CHECKCONTRASTS: {message}", file=sys.stderr)
    warning_messages.append(message)


def file_safe(name):
    """A value as a file name, as ADATA_SPLITCOL names its files and the workflow names the contrasts."""
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9_]", "_", str(name))) or "unnamed"


def positions(text, part):
    """Every position at which part starts in text, overlapping occurrences included."""
    return [i for i in range(len(text) - len(part) + 1) if text.startswith(part, i)]


def preview(names, n=20):
    names = [str(name) for name in names]
    return ", ".join(names[:n]) + (f", ... ({len(names)} in total)" if len(names) > n else "")


def split_list(value):
    return [item.strip() for item in str(value).split(",") if item.strip()]


def fail_now():
    for message in errors:
        print(f"ERROR: ADATA_CHECKCONTRASTS: {message}", file=sys.stderr)
    sys.exit(1)


# Contrasts, by column name; every cell as text, empty cells as ''
contrasts = pd.read_csv(contrasts_path, sep="\\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)
contrasts.columns = [str(column).strip() for column in contrasts.columns]
missing_columns = [column for column in REQUIRED_COLUMNS if column not in contrasts.columns]
if missing_columns:
    errors.append(f"the contrasts file {contrasts_path} has no column(s) {', '.join(missing_columns)}")
    fail_now()
# Optional columns may be absent, and empty cells at the end of a row may be missing (NaN)
contrasts = contrasts.reindex(columns=REQUIRED_COLUMNS + OPTIONAL_COLUMNS, fill_value="").fillna("")
contrasts = contrasts.apply(lambda column: column.str.strip())
if contrasts.empty:
    errors.append(f"the contrasts file {contrasts_path} holds no contrast")
    fail_now()

with h5py.File(h5ad, "r") as f:
    has_counts = "layers" in f and "counts" in f["layers"]
    obs = read_elem(f["obs"])
    var_index_name = f["var"].attrs.get("_index", "_index")
    var_names = pd.Index(read_elem(f["var"][var_index_name])).astype(str)

if not has_counts:
    errors.append(f"{h5ad} has no layers['counts']; the pseudobulk profiles are sums of the raw counts")
if not var_names.is_unique:
    duplicated = var_names[var_names.duplicated()].unique()
    errors.append(
        f"the var names of {h5ad} are not unique ({len(duplicated)} duplicated: {preview(duplicated)}); "
        "the result tables name the genes"
    )

available = preview(obs.columns, 50)
for column, parameter in [(group_col, "--diffgenes_group_col"), (sample_col, "--diffgenes_sample_col")]:
    if column not in obs.columns:
        errors.append(f"{h5ad} has no obs column '{column}' ({parameter}); available columns: {available}")
if sample_col in obs.columns:
    no_sample = obs[sample_col].isna() | (obs[sample_col].astype(str).str.strip() == "")
    if no_sample.any():
        errors.append(
            f"{int(no_sample.sum())} of {obs.shape[0]} cells have no value in obs['{sample_col}'] "
            "(--diffgenes_sample_col); every cell needs a sample, so remove those cells or give them one"
        )

numeric_blocking = {}
# The (sample, group) pairs in which a column has several values, per column (columns recur in contrasts)
varying_cache = {}


def varying_pairs(column):
    if column not in varying_cache:
        n_values = obs.groupby([sample_col, group_col], observed=True)[column].nunique(dropna=False)
        varying_cache[column] = (n_values[n_values > 1].index, len(n_values))
    return varying_cache[column]


for _, contrast in contrasts.iterrows():
    cid = contrast["id"]
    variable = contrast["variable"]
    target = contrast["target"]
    reference = contrast["reference"]
    blocking = split_list(contrast["blocking"])
    exclude_col = contrast["exclude_samples_col"]
    exclude_values = split_list(contrast["exclude_samples_values"])

    # Columns
    for column, role in [(variable, "variable")] + [(column, "blocking column") for column in blocking]:
        if column not in obs.columns:
            errors.append(f"contrast '{cid}': the {role} '{column}' is not an obs column; available columns: {available}")
    if exclude_col and exclude_col not in obs.columns:
        errors.append(f"contrast '{cid}': exclude_samples_col '{exclude_col}' is not an obs column; available columns: {available}")
    if bool(exclude_col) != bool(exclude_values):
        errors.append(f"contrast '{cid}': exclude_samples_col and exclude_samples_values must be set together")
    design_columns = [variable] + blocking
    named_twice = sorted({column for column in design_columns if design_columns.count(column) > 1})
    if named_twice:
        errors.append(
            f"contrast '{cid}': {', '.join(named_twice)} named more than once in the variable and blocking columns; "
            "each column can enter the design once"
        )
    for column in design_columns:
        if "`" in column:
            errors.append(f"contrast '{cid}': the column name '{column}' contains a backtick, which the design formula cannot quote")

    # Levels, compared as text
    if target == reference:
        errors.append(f"contrast '{cid}': target and reference are the same level '{target}'")
    if variable in obs.columns:
        levels = obs[variable].dropna().astype(str).unique()
        for level, role in [(target, "target"), (reference, "reference")]:
            if level not in levels:
                errors.append(
                    f"contrast '{cid}': the {role} '{level}' is not a value of obs['{variable}'] "
                    f"(values: {preview(sorted(levels))})"
                )

    # The variable and the blocking columns must be constant within each sample and group, so that each
    # sample gives one profile per group
    if sample_col in obs.columns and group_col in obs.columns:
        for column, role in [(variable, "variable")] + [(column, "blocking column") for column in blocking]:
            if column not in obs.columns:
                continue
            varying, n_pairs = varying_pairs(column)
            if len(varying):
                examples = [f"{sample} in {group}" for sample, group in varying[:3]]
                errors.append(
                    f"contrast '{cid}': the {role} '{column}' has several values within a sample and group "
                    f"({len(varying)} of {n_pairs} sample and {group_col} pairs, e.g. {', '.join(examples)}); "
                    "a pseudobulk profile is one sample in one group, so the column must be constant there "
                    "(otherwise a sample would give several profiles: pseudoreplication)"
                )

    # Numeric blocking columns are continuous covariates
    for column in blocking:
        if column in obs.columns:
            dtype = obs[column].dtype
            if pd.api.types.is_numeric_dtype(dtype) and not pd.api.types.is_bool_dtype(dtype):
                numeric_blocking.setdefault(column, (str(dtype), []))[1].append(cid)

    # Exclusion: a sample-level column, and values that match samples
    if exclude_col in obs.columns and sample_col in obs.columns and exclude_values:
        n_values = obs.groupby(sample_col, observed=True)[exclude_col].nunique(dropna=False)
        varying = n_values[n_values > 1].index
        if len(varying):
            errors.append(
                f"contrast '{cid}': exclude_samples_col '{exclude_col}' is not constant within the samples "
                f"({len(varying)} of {len(n_values)} samples have several values, e.g. {preview(varying, 3)}); "
                "it must be sample-level metadata"
            )
        present = set(obs[exclude_col].dropna().astype(str))
        unmatched = [value for value in exclude_values if value not in present]
        if unmatched:
            warn(
                f"contrast '{cid}': exclude_samples_values {', '.join(unmatched)} match no value of "
                f"obs['{exclude_col}'] (values: {preview(sorted(present))}); no sample is excluded for them"
            )

# File names: '<id><group_sep><group file name><contrast_sep><contrast file name>' must split again
separators = [(group_sep, "--diffgenes_group_sep"), (contrast_sep, "--diffgenes_contrast_sep")]
for separator, parameter in separators:
    if separator == "":
        errors.append(f"the separator {parameter} is empty; it separates the parts of the result file names")
if group_sep and contrast_sep:
    names = {}
    for cid in contrasts["id"]:
        names.setdefault(file_safe(cid), []).append(cid)
    for name, ids in names.items():
        if len(ids) > 1:
            errors.append(
                f"the contrast ids {', '.join(repr(cid) for cid in ids)} give the same file name '{name}' "
                "(every character other than letters, digits and '_' becomes '_', runs of '_' become one); rename them"
            )
        for separator, parameter in separators:
            if separator in name:
                errors.append(
                    f"the file name '{name}' of contrast {', '.join(repr(cid) for cid in ids)} contains the separator "
                    f"'{separator}' ({parameter}), so the result file names would be ambiguous; change "
                    "--diffgenes_group_sep / --diffgenes_contrast_sep"
                )
    if group_col in obs.columns:
        values = obs[group_col]
        values = values[values.notna() & (values.astype(str).str.strip() != "")]
        group_names = {}
        for value in values.unique():
            group_names.setdefault(file_safe(value), []).append(value)
        for name, group_values in group_names.items():
            # Values with the same file name get a numeric suffix in ADATA_SPLITCOL
            candidates = [name] + [f"{name}_{suffix}" for suffix in range(1, len(group_values))]
            for separator, parameter in separators:
                if any(separator in candidate for candidate in candidates):
                    errors.append(
                        f"the file name '{name}' of the {group_col} value(s) {', '.join(repr(str(v)) for v in group_values)} "
                        f"contains the separator '{separator}' ({parameter}), so the result file names would be "
                        "ambiguous; change --diffgenes_group_sep / --diffgenes_contrast_sep"
                    )

        # contrast_sep can also form across the parts of a name (e.g. a group name that ends with the start of
        # contrast_sep). The prefix '<id><group_sep>' is the same for every fit, so the rest
        # '<group name><contrast_sep><contrast name>.status.tsv' must hold contrast_sep exactly once, right
        # after the group name, and the full names must all differ
        if not errors:
            result_id = "${meta.id}"
            ambiguous = []
            full_names = {}
            group_files = [
                (candidate, group_values)
                for name, group_values in group_names.items()
                for candidate in [name] + [f"{name}_{suffix}" for suffix in range(1, len(group_values))]
            ]
            for group_name, group_values in group_files:
                for contrast_name, ids in names.items():
                    rest = f"{group_name}{contrast_sep}{contrast_name}.status.tsv"
                    full = f"{result_id}{group_sep}{rest}"
                    described = (
                        f"'{full}' ({group_col} {', '.join(repr(str(v)) for v in group_values)}, "
                        f"contrast {', '.join(repr(cid) for cid in ids)})"
                    )
                    if positions(rest, contrast_sep) != [len(group_name)]:
                        ambiguous.append(described)
                    full_names.setdefault(full, []).append(described)
            if ambiguous:
                errors.append(
                    f"{len(ambiguous)} result file name(s) hold the separator '{contrast_sep}' (--diffgenes_contrast_sep) "
                    f"at another place than between the group and the contrast, so they would be ambiguous: "
                    f"{preview(ambiguous, 5)}; change --diffgenes_group_sep / --diffgenes_contrast_sep"
                )
            duplicated = [described for described_list in full_names.values() if len(described_list) > 1 for described in described_list]
            if duplicated:
                errors.append(
                    f"{len(duplicated)} fits would write result files of the same name: {preview(duplicated, 5)}; "
                    "change --diffgenes_group_sep / --diffgenes_contrast_sep"
                )

if errors:
    fail_now()

for column, (dtype, ids) in numeric_blocking.items():
    warn(
        f"the blocking column '{column}' is numeric ({dtype}), so DESeq2 models it as a continuous covariate "
        f"(contrasts {', '.join(ids)}); store it as text to use its values as categories"
    )

groups = obs[group_col].dropna().unique()
samples = obs[sample_col].dropna().unique()
print(f"{h5ad}: {obs.shape[0]} cells x {var_names.size} genes")
print(f"obs['{group_col}']: {len(groups)} groups; obs['{sample_col}']: {len(samples)} samples")
print(f"{len(contrasts)} contrast(s): {', '.join(contrasts['id'])}")

with open("warnings.txt", "w") as f:
    f.writelines(f"{message}\\n" for message in warning_messages)

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "anndata": ad.__version__,
        "h5py": h5py.__version__,
        "pandas": pd.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
