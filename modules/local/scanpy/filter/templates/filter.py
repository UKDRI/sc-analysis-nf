#!/usr/bin/env python3

import os
import platform

os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
# Non-interactive plotting: the default backend outside a container (e.g. macOS with conda) can
# block on the plt.show() that scanpy's plot functions call
os.environ["MPLBACKEND"] = "Agg"

import yaml
import base64
import json
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import scipy.stats as stat
from threadpoolctl import threadpool_limits
from matplotlib.pyplot import rc_context

def get_thresholds(adata, metric: str, nmads: dict[str, float]) -> dict[str, float]:
    """ Determines thresholds for outliers based on specified N median absolute deviations

    Parameters:
    adata: anndata object
    metric [str]: metric to be assessed, e.g. 'total_counts'
    nmads {side: float}: number of median absolute deviations for the bounds to compute,
        'lower' and/or 'upper'

    Returns:
    {side: float}: the bounds, median -/+ N * MAD, clamped at 0

   """
    mat = adata.obs[metric]

    # ignore NaN (pct_counts_mt of cells with zero counts); those cells still fail the filter mask
    median = np.nanmedian(mat)
    mad = stat.median_abs_deviation(mat, nan_policy="omit")

    bounds = {}
    if 'lower' in nmads:
        lower = median - nmads['lower'] * mad
        bounds['lower'] = 0 if lower < 0 else lower
    if 'upper' in nmads:
        upper = median + nmads['upper'] * mad
        bounds['upper'] = 0 if upper < 0 else upper

    return bounds


threadpool_limits(int("${task.cpus}"))
sc.settings.n_jobs = int("${task.cpus}")


# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCANPY_FILTER: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

adata = sc.read_h5ad("${h5ad}")
prefix = "${prefix}"
automatic_filtering = "${automatic_cell_filtering}".lower() == "true"
keep_outliers = "${keep_outliers}".lower() == "true"
# Upper limits: empty means none
max_genes_value = "${max_genes}"
max_counts_value = "${max_counts}"

# Automatic thresholds (val(nmads)): number of MADs per bound. pct_counts_mt has an upper bound only:
# a lower bound was never applied to the mask
namds_metric = {
    'n_genes_by_counts': {'lower': float("${nmads.genes_lower}"), 'upper': float("${nmads.genes_upper}")},
    'total_counts': {'lower': float("${nmads.counts_lower}"), 'upper': float("${nmads.counts_upper}")},
    'pct_counts_mt': {'upper': float("${nmads.mito_upper}")},
}

# Figure settings (val(figure)): width and height in inches, '' when unset (the histogram keeps its
# own size); dpi and font size
figure_width = "${figure.width}"
figure_height = "${figure.height}"
figure_size = (float(figure_width), float(figure_height)) if figure_width and figure_height else None
dpi_plots = int("${figure.dpi}")
fontsize = int("${figure.fontsize}")

# MultiQC section
section_name = "Filtering"
description = "Thresholds applied for filtering cells."


# thresholds cells
# metric -> (N-MAD lower bound, param name, floor) for lower bounds raised to a user floor
raised_floors = {}
# metric -> (N-MAD upper bound, param name, value) for upper bounds replaced by a parameter value
replaced_upper_bounds = {}

max_pct_mt = float("${max_mito_percentage}")

# Without any gene flagged mitochondrial (var["mt"] from SCANPY_QC), pct_counts_mt is 0 for every
# cell: the N-MAD upper bound would be 0 and fail every cell, so the criterion is skipped
has_mt_genes = "mt" in adata.var and bool(adata.var["mt"].any())
skipped_criteria = []
if not has_mt_genes:
    skipped_criteria.append('pct_counts_mt')
    print("WARNING: no gene is flagged mitochondrial (var['mt']); the pct_counts_mt criterion is skipped")

if automatic_filtering:

    # get automatic thresholds
    n_mads_thresholds = {
        metric: {side: float(bound) for side, bound in get_thresholds(adata, metric, nmads).items()}
        for metric, nmads in namds_metric.items()
    }

    # --min_genes / --min_counts act as floors for the N-MAD lower bounds: median - N*MAD
    # can be <= 0 (clamped to 0), which would let every barcode pass, including near-empty ones
    floors = {
        'n_genes_by_counts': int("${min_genes}"),
        'total_counts': int("${min_counts}")
    }
    floor_params = {'n_genes_by_counts': '--min_genes', 'total_counts': '--min_counts'}

    # the applied [lower, upper] bounds; pct_counts_mt has no lower bound (0)
    thresholds_metric = {
        metric: [bounds.get('lower', 0.0), bounds['upper']] for metric, bounds in n_mads_thresholds.items()
    }
    for metric, floor in floors.items():
        n_mads_lower = n_mads_thresholds[metric]['lower']
        if floor > n_mads_lower:
            thresholds_metric[metric][0] = float(floor)
            raised_floors[metric] = (n_mads_lower, floor_params[metric], floor)
            print(f"{metric}: N-MAD lower bound {n_mads_lower} raised to {floor_params[metric]} {floor}")

    # An N-MAD upper bound of pct_counts_mt <= 0 (median and MAD 0) would fail every cell:
    # --max_mito_percentage is used for that bound instead
    n_mads_upper_mt = n_mads_thresholds['pct_counts_mt']['upper']
    if has_mt_genes and n_mads_upper_mt <= 0:
        thresholds_metric['pct_counts_mt'][1] = max_pct_mt
        replaced_upper_bounds['pct_counts_mt'] = (n_mads_upper_mt, '--max_mito_percentage', max_pct_mt)
        print(f"pct_counts_mt: N-MAD upper bound {n_mads_upper_mt} replaced by --max_mito_percentage {max_pct_mt}")

    # store thresholds in anndata: 'thresholds' are the applied ones, 'n_mads_thresholds' before flooring
    adata.uns['n_mads_obs_thresholds'] = {
            'thresholds': thresholds_metric,
            'criteria_n_mads': namds_metric,
            'n_mads_thresholds': n_mads_thresholds,
            'floors': floors
            }
    if replaced_upper_bounds:
        adata.uns['n_mads_obs_thresholds']['replaced_upper_bounds'] = {
            metric: {'n_mads_upper': float(n_mads_upper), 'parameter': param, 'value': float(value)}
            for metric, (n_mads_upper, param, value) in replaced_upper_bounds.items()
        }

else:
    min_pct_mt = 0
    min_counts = int("${min_counts}")
    if max_counts_value:
        max_counts = int(max_counts_value)
    else:
        max_counts = np.max(adata.obs['total_counts']) + 1
    min_genes = int("${min_genes}")
    if max_genes_value:
        max_genes = int(max_genes_value)
    else:
        max_genes = np.max(adata.obs['n_genes_by_counts']) + 1

    thresholds_metric = {
        'n_genes_by_counts': [min_genes, max_genes],
        'total_counts': [min_counts, max_counts],
        'pct_counts_mt': [min_pct_mt, max_pct_mt]
    }


## plots

# threshold histograms (needs to be done before filtering)
sc.set_figure_params(dpi=dpi_plots, fontsize=fontsize, dpi_save=dpi_plots)

# the histogram's own size, unless the figure size is set
fig_width, fig_height = figure_size or (20, 10)

hist_color = sns.color_palette()[0]
line_color = sns.color_palette()[3]

with rc_context({'figure.figsize': (fig_width, fig_height)}):
    fig, (ax1, ax2, ax3) = plt.subplots(3)
    plt.subplots_adjust(hspace=0.5)
    sns.histplot(adata.obs['n_genes_by_counts'], kde=True, color=hist_color, edgecolor='black', ax=ax1)
    axis_ymax = ax1.get_ylim()[1]
    ax1.vlines(thresholds_metric['n_genes_by_counts'][0], 0, axis_ymax, colors=line_color, linestyles='solid')
    ax1.vlines(thresholds_metric['n_genes_by_counts'][1], 0, axis_ymax, colors=line_color, linestyles='solid')
    
    sns.histplot(adata.obs['total_counts'], kde=True, color=hist_color, edgecolor='black', ax=ax2)
    axis_ymax = ax2.get_ylim()[1]
    ax2.vlines(thresholds_metric['total_counts'][0], 0, axis_ymax, colors=line_color, linestyles='solid')
    ax2.vlines(thresholds_metric['total_counts'][1], 0, axis_ymax, colors=line_color, linestyles='solid')
    
    sns.histplot(adata.obs['pct_counts_mt'], kde=True, color=hist_color, edgecolor='black', ax=ax3)
    axis_ymax = ax3.get_ylim()[1]
    if has_mt_genes:
        ax3.vlines(thresholds_metric['pct_counts_mt'][1], 0, axis_ymax, colors=line_color, linestyles='solid')

    # Embedded in the MultiQC JSON below; not a process output
    path_plt_hist = "${prefix}_hist_thresholds.png"
    fig.savefig(path_plt_hist)


## filtering

# filter cells: one mask over all criteria; genes and counts per cell are counted on adata.X
min_genes, max_genes = thresholds_metric['n_genes_by_counts']
min_counts, max_counts = thresholds_metric['total_counts']
_ , max_pct_mt = thresholds_metric['pct_counts_mt']

pass_min_genes, n_genes = sc.pp.filter_cells(adata, min_genes=min_genes, inplace=False)
pass_max_genes, _ = sc.pp.filter_cells(adata, max_genes=max_genes, inplace=False)
pass_min_counts, n_counts = sc.pp.filter_cells(adata, min_counts=min_counts, inplace=False)
pass_max_counts, _ = sc.pp.filter_cells(adata, max_counts=max_counts, inplace=False)

# a skipped criterion passes every cell
pass_mito = (
    adata.obs['pct_counts_mt'].to_numpy() < max_pct_mt if has_mt_genes else np.ones(adata.n_obs, dtype=bool)
)
cell_mask = (
    pass_mito
    & pass_min_genes & pass_max_genes & pass_min_counts & pass_max_counts
)
n_outliers = int((~cell_mask).sum())

# the columns the in-place sc.pp.filter_cells calls add
adata.obs['n_genes'] = n_genes
adata.obs['n_counts'] = n_counts

if keep_outliers:
    if 'outlier' in adata.obs:
        print("WARNING: obs column 'outlier' already exists and is overwritten")
    adata.obs['outlier'] = ~cell_mask
else:
    adata = adata[cell_mask].copy()

adata.uns['cell_filtering'] = {
    'thresholds': {metric: [float(lower), float(upper)] for metric, (lower, upper) in thresholds_metric.items()},
    'keep_outliers': keep_outliers,
    'n_outliers': n_outliers
}
if skipped_criteria:
    adata.uns['cell_filtering']['skipped_criteria'] = skipped_criteria

# filter genes
sc.pp.filter_genes(adata, min_counts=int("${min_counts_gene}"))
sc.pp.filter_genes(adata, min_cells=int("${min_cells}"))

# remove cells left without counts by the gene filter, regardless of keep_outliers: empty cells
# break downstream steps. This can drop genes below min_cells again, which is accepted (no iteration)
counts_per_cell = np.asarray(adata.X.sum(axis=1)).ravel()
empty_cells = counts_per_cell == 0
n_empty = int(empty_cells.sum())
print(f"{n_empty} cells removed with no counts left after gene filtering")
if n_empty > 0:
    adata = adata[~empty_cells].copy()
adata.uns['cell_filtering']['n_empty_after_gene_filtering'] = n_empty

# n_genes / n_counts of the remaining cells, counted on the final matrix
adata.obs['n_genes'] = np.asarray((adata.X > 0).sum(axis=1)).ravel()
adata.obs['n_counts'] = np.asarray(adata.X.sum(axis=1)).ravel()

## output

# save anndata
adata.write_h5ad(f"{prefix}.h5ad")

# MultiQC
with open("${prefix}_mqc.json", "w") as f_json:
    
    image_html = ""

    with open(path_plt_hist, "rb") as f_plot:
        image_string = base64.b64encode(f_plot.read()).decode("utf-8")
        image_html += f'<figure><div class="mqc-custom-content-image"><img src="data:image/png;base64,{image_string}" /></div>'
        image_html +='<figcaption>The histograms show gene counts, total counts, and the percentage of mitochondrial gene expression per cell. '
        if automatic_filtering:
            image_html += 'Red lines indicate automatically determined thresholds based on N median absolute deviations (MADs).'
            for metric, (n_mads_lower, floor_param, floor) in raised_floors.items():
                image_html += f' Lower bounds for {metric} were raised from the N-MAD value {n_mads_lower} to the {floor_param} floor {floor}.'
            for metric, (n_mads_upper, param, value) in replaced_upper_bounds.items():
                image_html += f' The upper bound for {metric} was replaced by {param} {value}, since its N-MAD value was {n_mads_upper}.'
        else:
            image_html += 'Red lines indicate default or user specified thresholds.'
        if keep_outliers:
            image_html += f' {n_outliers} cells marked as outliers (kept).'
        else:
            image_html += f' {n_outliers} cells removed.'
        image_html += f' {n_empty} cells removed with no counts left after gene filtering. '
        if skipped_criteria:
            image_html += f'Skipped, since no gene is flagged mitochondrial: {", ".join(skipped_criteria)}. '

        image_html += "Thresholds:<br>"
        image_html += "<table style='border-collapse: separate; border-spacing: 0.5em;'>"
        image_html += "<tr style='background-color: #F3F4F6'><th>Metric</th><th>lower bound</th><th>upper bound</th></tr>"
        for metric in ['n_genes_by_counts', 'total_counts', 'pct_counts_mt']: 
            lower = thresholds_metric[metric][0]
            upper = thresholds_metric[metric][1]
            if metric in skipped_criteria:
                lower = upper = 'skipped'
            image_html += f"<tr style='background-color: #E0F2FE'><td>{metric}</td><td>{lower}</td><td>{upper}</td></tr>"
        image_html += '</table><br>'
        
        if automatic_filtering:
            image_html += 'The thresholds were determined using the following number of MADs:<br>'
            image_html += "<table style='border-collapse: separate; border-spacing: 0.5em;'>"
            image_html += "<tr style='background-color: #F3F4F6'><th>Metric</th><th>lower bound</th><th>upper bound</th></tr>"
            for metric in ['n_genes_by_counts', 'total_counts', 'pct_counts_mt']:
                # pct_counts_mt has no lower bound
                lower = namds_metric[metric].get('lower', 'n/a')
                upper = namds_metric[metric]['upper']
                image_html += f"<tr style='background-color: #E0F2FE'><td>{metric}</td><td>{lower}</td><td>{upper}</td></tr>"
            image_html += '</table><br>'
        
        image_html += '</figcaption></figure>'


    custom_json = {
        "id": prefix,
        "parent_id": section_name.replace(" ", "_"),
        "parent_name": section_name,
        "parent_description": description,

        "section_name": "${meta.id}",
        "plot_type": "image",
        "data": image_html,
    }

    json.dump(custom_json, f_json)

# Versions

versions = {
    "${task.process}": {"python": platform.python_version(), "scanpy": sc.__version__}
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
