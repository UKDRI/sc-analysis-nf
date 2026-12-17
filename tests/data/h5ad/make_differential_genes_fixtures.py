#!/usr/bin/env python3
"""Write the fixtures of the differential_genes tests (modules/local/{adata/checkcontrasts,
decoupler/*,adata/splitcol,pydeseq2/*,report/differential_genes}, tests/differential_genes.nf.test):
tests/data/h5ad/differential_genes_small.h5ad, tests/data/h5ad/differential_genes_noninteger.h5ad
and the contrasts files in tests/data/differential_genes/.

differential_genes_small.h5ad stands in for a stage 2 output ([<project_name>_]downstream.h5ad) with
the keys differential_genes reads (DESIGN §2): integer raw counts in layers['counts'] and
log-normalised values in X. Synthetic, no source data:
- 8 samples (obs 'sample'): ctrl_1 to ctrl_4 (obs 'condition' = 'control') and trt_1 to trt_4
  ('treated');
- 3 groups (obs 'cell_type'): 'T cell' and 'B cell' in every sample, 'Monocyte' in the control
  samples only (so a contrast of condition cannot be tested in it: its target level is absent);
  CELLS_PER_PROFILE cells per sample and group;
- obs 'batch': numeric (int64), 1 or 2 per sample, balanced within each condition (a numeric
  blocking variable, which the check warns about);
- obs 'site': 'site_A' in every control and 'site_B' in every treated sample, i.e. confounded with
  condition (blocking on it gives a rank-deficient design);
- obs 'qc_flag': 'fail' for ctrl_4 and trt_4, 'pass' otherwise (sample-level, for exclusion);
- obs 'cell_cycle': 'G1' or 'S' per cell at random, so not constant within a sample (an exclude
  column, variable or blocking column that the check refuses);
- obs 'female': bool per sample, not confounded with condition (a bool blocking column);
- obs 'treated_code': int64, 0 in control and 1 in treated samples (a variable with numeric levels);
- obs 'donor_id': int64 per sample, 101 to 108 (a numeric sample column);
- obs 'pool': 'p1', 'p2' or 'p3' per sample; ctrl_1, ctrl_2, trt_1 and trt_2 (donor_id 101, 102, 105,
  106) are in 3 pools, so blocking on pool after excluding the other donors leaves no residual degrees
  of freedom (4 samples, 4 design columns);
- obs 'responder': 'yes' or 'no' per sample, missing in ctrl_4 and trt_4 (a variable with missing
  values);
- genes (var_names): N_GENES genes, PLANTED_UP (4-fold higher in treated) and PLANTED_DOWN (4-fold
  lower in treated) in 'T cell' and 'B cell', a gene called 'NA' (which a TSV reader must keep as a
  name), and background genes GENE001, ...;
- counts: per cell Poisson(gene mean x group profile x sample effect x cell size factor), stored as
  integer-valued float32 CSR in layers['counts']; X is log1p of the counts scaled to 1e4 per cell
  (CSR float32), no uns['log1p'] (scanpy stores base None there; DESIGN §9).

differential_genes_noninteger.h5ad: the 'T cell' cells of differential_genes_small.h5ad with
layers['counts'] scaled by NONINTEGER_FACTOR and kept as non-integer values, like decontX-corrected
counts.

differential_genes_missing_sample.h5ad: the 160 'Monocyte' cells of differential_genes_small.h5ad,
obs 'sample' missing in 40 of them and empty ('') in 10 (cells without a sample, which the check
refuses).

differential_genes_odd_groups.h5ad: the first 10 cells of every sample in 'T cell' and 'B cell' of
differential_genes_small.h5ad (160 cells), obs 'cell_type' renamed to '-1' and '(Unassigned)', whose
file-safe names ('_1', '_Unassigned_') start with '_' (valid next to the default separators).

differential_genes_separator_clash.h5ad: the first 5 cells of every sample in 'T cell' and 'B cell' of
differential_genes_small.h5ad (80 cells), with values that contain the default pseudobulk separator
'___' (modules/local/decoupler/pseudobulk):
- obs 'lineage' ('A' in T cells, 'A___B' in B cells) and 'subtype' ('B___C' in T cells, 'C' in B
  cells): both combinations are joined to 'A___B___C' with '___', but not with '-';
- obs 'donor' (per sample): 'd1' for ctrl_1, 'd1___B' for ctrl_2, the sample otherwise: with the
  group column subtype, the profiles of d1 in 'B___C' and of d1___B in 'C' are both named
  'd1___B___C' with '___'.

Contrasts files (tests/data/differential_genes/, columns of assets/schema_contrasts.json):
- contrasts.tsv: the four contrasts below in one file (the pipeline test);
- contrasts_plain.tsv: treated vs control (condition);
- contrasts_blocking.tsv: treated vs control, blocking on the numeric batch;
- contrasts_exclude.tsv: treated vs control without the samples with qc_flag 'fail';
- contrasts_confounded.tsv: treated vs control, blocking on site: no group can be fitted (rank
  deficient in 'T cell' and 'B cell', target absent in 'Monocyte');
- contrasts_exclude_unmatched.tsv: the exclusion with a second value, 'failed', that matches no sample
  (a warning of the check);
- contrasts_numeric_levels.tsv: contrasts of treated_code (1 vs 0) and of female (True vs False), whose
  levels are compared as text;
- failures for the check: contrasts_missing_level.tsv (target 'treatd'), contrasts_same_levels.tsv
  (target = reference), contrasts_missing_column.tsv (variable 'genotype' and blocking 'donor' not in
  obs), contrasts_exclude_not_constant.tsv (exclude column cell_cycle), contrasts_design_columns.tsv
  (variable cell_cycle and blocking cell_cycle, not constant within a sample and group; condition as
  the variable and a blocking column), contrasts_file_name_clash.tsv (ids 'treated-vs-control' and
  'treated vs control', the same file name);
- failures for the parameter checks of the pipeline: contrasts_exclude_no_values.tsv (exclude column
  without values), contrasts_duplicate_id.tsv (an id twice).

Run with the pipeline's anndata generation (anndata 0.12.2, pandas 2.3, numpy 2.2), e.g. the conda
environment of modules/local/adata/checkcontrasts, from the repository root:

    python tests/data/h5ad/make_differential_genes_fixtures.py
"""

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

SEED = 0
CELLS_PER_PROFILE = 40
N_GENES = 200
PLANTED_UP = [f"DEUP{i:02d}" for i in range(1, 9)]
PLANTED_DOWN = [f"DEDN{i:02d}" for i in range(1, 5)]
FOLD_CHANGE = 4.0
# Spread of the per-sample effect on each gene (log scale), i.e. the biological variation between
# samples that DESeq2 estimates as dispersion
SAMPLE_SD = 0.15
NONINTEGER_FACTOR = 0.93

SAMPLES = {
    # sample: (condition, batch, site, qc_flag)
    "ctrl_1": ("control", 1, "site_A", "pass"),
    "ctrl_2": ("control", 2, "site_A", "pass"),
    "ctrl_3": ("control", 1, "site_A", "pass"),
    "ctrl_4": ("control", 2, "site_A", "fail"),
    "trt_1": ("treated", 1, "site_B", "pass"),
    "trt_2": ("treated", 2, "site_B", "pass"),
    "trt_3": ("treated", 1, "site_B", "pass"),
    "trt_4": ("treated", 2, "site_B", "fail"),
}
# More sample-level columns: (female, donor_id, pool, responder); None is a missing value
SAMPLE_COLUMNS = {
    "ctrl_1": (True, 101, "p1", "yes"),
    "ctrl_2": (True, 102, "p2", "no"),
    "ctrl_3": (False, 103, "p1", "yes"),
    "ctrl_4": (False, 104, "p2", None),
    "trt_1": (True, 105, "p3", "yes"),
    "trt_2": (False, 106, "p1", "no"),
    "trt_3": (True, 107, "p3", "no"),
    "trt_4": (False, 108, "p1", None),
}
GROUPS = ["T cell", "B cell", "Monocyte"]
CONTROL_ONLY_GROUPS = ["Monocyte"]
# Groups in which the planted genes respond to the treatment
DE_GROUPS = ["T cell", "B cell"]

ROOT = Path(__file__).resolve().parents[3]
H5AD_DIR = ROOT / "tests" / "data" / "h5ad"
CONTRASTS_DIR = ROOT / "tests" / "data" / "differential_genes"

CONTRAST_COLUMNS = ["id", "variable", "reference", "target", "blocking", "exclude_samples_col", "exclude_samples_values"]
CONTRASTS = {
    "plain": ["treated_vs_control", "condition", "control", "treated", "", "", ""],
    "blocking": ["treated_vs_control_batch", "condition", "control", "treated", "batch", "", ""],
    "exclude": ["treated_vs_control_qc_pass", "condition", "control", "treated", "", "qc_flag", "fail"],
    "confounded": ["treated_vs_control_site", "condition", "control", "treated", "site", "", ""],
}
WARNING_CONTRASTS = {
    "exclude_unmatched": [["treated_vs_control_qc_pass", "condition", "control", "treated", "", "qc_flag", "fail,failed"]],
}
PASSING_CONTRASTS = {
    "numeric_levels": [
        ["code_1_vs_0", "treated_code", "0", "1", "", "", ""],
        ["female_vs_male", "female", "False", "True", "", "", ""],
    ],
}
FAILING_CONTRASTS = {
    "missing_level": [["treated_vs_control", "condition", "control", "treatd", "", "", ""]],
    "same_levels": [["control_vs_control", "condition", "control", "control", "", "", ""]],
    "missing_column": [["treated_vs_control", "genotype", "control", "treated", "batch,donor", "", ""]],
    "exclude_not_constant": [["treated_vs_control", "condition", "control", "treated", "", "cell_cycle", "S"]],
    "exclude_no_values": [["treated_vs_control", "condition", "control", "treated", "", "qc_flag", ""]],
    "design_columns": [
        ["g1_vs_s", "cell_cycle", "S", "G1", "", "", ""],
        ["treated_vs_control_cycle", "condition", "control", "treated", "cell_cycle", "", ""],
        ["treated_vs_control_twice", "condition", "control", "treated", "condition,batch", "", ""],
    ],
    "file_name_clash": [
        ["treated-vs-control", "condition", "control", "treated", "", "", ""],
        ["treated vs control", "condition", "control", "treated", "", "", ""],
    ],
    "duplicate_id": [CONTRASTS["plain"], CONTRASTS["plain"][:4] + ["batch", "", ""]],
}


def gene_names() -> list[str]:
    n_background = N_GENES - len(PLANTED_UP) - len(PLANTED_DOWN) - 1
    return PLANTED_UP + PLANTED_DOWN + ["NA"] + [f"GENE{i:03d}" for i in range(1, n_background + 1)]


def make_adata(rng: np.random.Generator) -> ad.AnnData:
    genes = gene_names()
    n_genes = len(genes)
    # Mean count per cell of each gene, and a profile per group (a few genes higher in each group)
    gene_mean = rng.lognormal(mean=-0.3, sigma=0.8, size=n_genes)
    gene_mean[: len(PLANTED_UP) + len(PLANTED_DOWN)] = rng.uniform(2.0, 4.0, len(PLANTED_UP) + len(PLANTED_DOWN))
    group_profile = {group: rng.lognormal(0.0, 0.3, n_genes) for group in GROUPS}
    sample_effect = {sample: rng.lognormal(0.0, SAMPLE_SD, n_genes) for sample in SAMPLES}
    up = np.isin(genes, PLANTED_UP)
    down = np.isin(genes, PLANTED_DOWN)

    blocks, obs_rows = [], []
    for sample, (condition, batch, site, qc_flag) in SAMPLES.items():
        for group in GROUPS:
            if group in CONTROL_ONLY_GROUPS and condition != "control":
                continue
            mean = gene_mean * group_profile[group] * sample_effect[sample]
            if condition == "treated" and group in DE_GROUPS:
                mean = mean * np.where(up, FOLD_CHANGE, 1.0) * np.where(down, 1.0 / FOLD_CHANGE, 1.0)
            size_factor = rng.lognormal(0.0, 0.2, CELLS_PER_PROFILE)
            blocks.append(rng.poisson(np.outer(size_factor, mean)))
            for i in range(CELLS_PER_PROFILE):
                female, donor_id, pool, responder = SAMPLE_COLUMNS[sample]
                obs_rows.append(
                    {
                        "cell": f"{sample}_{group.replace(' ', '')}_{i:02d}",
                        "sample": sample,
                        "condition": condition,
                        "batch": batch,
                        "site": site,
                        "qc_flag": qc_flag,
                        "cell_type": group,
                        "cell_cycle": rng.choice(["G1", "S"]),
                        "female": female,
                        "treated_code": int(condition == "treated"),
                        "donor_id": donor_id,
                        "pool": pool,
                        "responder": responder,
                    }
                )

    obs = pd.DataFrame(obs_rows).set_index("cell")
    obs.index.name = None
    for column in ["sample", "condition", "site", "qc_flag", "cell_type", "cell_cycle", "pool", "responder"]:
        obs[column] = pd.Categorical(obs[column])
    for column in ["batch", "treated_code", "donor_id"]:
        obs[column] = obs[column].astype("int64")
    obs["female"] = obs["female"].astype(bool)

    counts = sp.csr_matrix(np.vstack(blocks).astype(np.float32))
    adata = ad.AnnData(X=lognormalise(counts), obs=obs, var=pd.DataFrame(index=pd.Index(genes, dtype=object)))
    adata.layers["counts"] = counts
    return adata


def lognormalise(counts: sp.csr_matrix) -> sp.csr_matrix:
    """log1p of the counts scaled to 1e4 per cell (sc.pp.normalize_total(target_sum=1e4) + sc.pp.log1p)."""
    totals = np.asarray(counts.sum(axis=1)).ravel()
    scaled = sp.diags((1e4 / np.maximum(totals, 1)).astype(np.float32)) @ counts
    scaled = sp.csr_matrix(scaled, dtype=np.float32)
    scaled.data = np.log1p(scaled.data)
    return scaled


def write_contrasts(name: str, rows: list[list[str]]) -> None:
    # Empty cells at the end of a row are left out (no trailing tabs), as the pre-commit hooks strip them
    lines = ["\t".join(row).rstrip("\t") for row in [CONTRAST_COLUMNS] + rows]
    (CONTRASTS_DIR / f"contrasts{name}.tsv").write_text("\n".join(lines) + "\n")


def write_separator_clash(adata: ad.AnnData) -> None:
    obs = adata.obs
    first = obs[obs["cell_type"].isin(["T cell", "B cell"])].groupby(["sample", "cell_type"], observed=True).head(5).index
    clash = adata[first].copy()
    tcell = (clash.obs["cell_type"] == "T cell").to_numpy()
    clash.obs["lineage"] = pd.Categorical(np.where(tcell, "A", "A___B"))
    clash.obs["subtype"] = pd.Categorical(np.where(tcell, "B___C", "C"))
    clash.obs["donor"] = pd.Categorical(clash.obs["sample"].astype(str).replace({"ctrl_1": "d1", "ctrl_2": "d1___B"}))
    clash.write_h5ad(H5AD_DIR / "differential_genes_separator_clash.h5ad", compression="gzip")


def main() -> None:
    rng = np.random.default_rng(SEED)
    adata = make_adata(rng)
    adata.write_h5ad(H5AD_DIR / "differential_genes_small.h5ad", compression="gzip")

    tcells = adata[adata.obs["cell_type"] == "T cell"].copy()
    tcells.obs["cell_type"] = tcells.obs["cell_type"].cat.remove_unused_categories()
    tcells.layers["counts"] = tcells.layers["counts"] * np.float32(NONINTEGER_FACTOR)
    tcells.write_h5ad(H5AD_DIR / "differential_genes_noninteger.h5ad", compression="gzip")

    monocytes = adata[adata.obs["cell_type"] == "Monocyte"].copy()
    monocytes.obs["cell_type"] = monocytes.obs["cell_type"].cat.remove_unused_categories()
    sample = monocytes.obs["sample"].astype(object).to_numpy()
    sample[:40] = np.nan
    sample[40:50] = ""
    monocytes.obs["sample"] = pd.Categorical(sample)
    monocytes.write_h5ad(H5AD_DIR / "differential_genes_missing_sample.h5ad", compression="gzip")

    obs = adata.obs
    first = obs[obs["cell_type"].isin(["T cell", "B cell"])].groupby(["sample", "cell_type"], observed=True).head(10).index
    odd = adata[first].copy()
    odd.obs["cell_type"] = pd.Categorical(odd.obs["cell_type"].astype(str).map({"T cell": "-1", "B cell": "(Unassigned)"}))
    odd.write_h5ad(H5AD_DIR / "differential_genes_odd_groups.h5ad", compression="gzip")

    write_separator_clash(adata)

    CONTRASTS_DIR.mkdir(parents=True, exist_ok=True)
    write_contrasts("", list(CONTRASTS.values()))
    for name, row in CONTRASTS.items():
        write_contrasts(f"_{name}", [row])
    for name, rows in {**WARNING_CONTRASTS, **PASSING_CONTRASTS, **FAILING_CONTRASTS}.items():
        write_contrasts(f"_{name}", rows)

    print(adata)
    print(adata.obs.groupby(["cell_type", "condition"], observed=True).size())


if __name__ == "__main__":
    main()
