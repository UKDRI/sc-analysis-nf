#!/usr/bin/env python3

import os

# These are needed to prevent errors during import of scanpy
# when using singularity/apptainer
os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
# Non-interactive plotting: the default backend outside a container (e.g. macOS with conda) can
# block on the plt.show() that scanpy's plot functions call
os.environ["MPLBACKEND"] = "Agg"

import scanpy as sc
import skimage
import platform
import yaml
import json
import base64
from threadpoolctl import threadpool_limits
threadpool_limits(int("${task.cpus}"))
sc.settings.n_jobs = int("${task.cpus}")

# The input is a symlink into the previous task's work directory; never write through it
if "${h5ad}" == "${prefix}.h5ad":
    raise ValueError("SCANPY_SCRUBLET: input and output are both named ${prefix}.h5ad; set a different ext.prefix")

adata = sc.read_h5ad("${h5ad}")
prefix = "${prefix}"
batch_col = "${batch_col}"  # empty: no batch key

kwargs = {}
if batch_col and adata.obs[batch_col].nunique() > 1:
    kwargs["batch_key"] = batch_col

# Figure settings (val(figure)): width and height in inches, '' when unset (each plot keeps its own
# size); dpi and font size
figure_width = "${figure.width}"
figure_height = "${figure.height}"
figure_size = (float(figure_width), float(figure_height)) if figure_width and figure_height else None
dpi_plots = int("${figure.dpi}")
fontsize = int("${figure.fontsize}")


def save_figure(fig, path: str) -> None:
    """Save a figure, at the figure size when it is set."""
    if figure_size:
        fig.set_size_inches(*figure_size)
    fig.savefig(path)

# MultiQC section
section_name = "Scrublet"
description = "Doublet detection using scrublet. Scrublet simulates doublets by combining gene expression profiles of pairs of cells and trains a KNN classifier for predicting doublets."


# run scrublet
sc.pp.scrublet(adata, **kwargs)

# plot doublet distribution
sc.set_figure_params(dpi=dpi_plots, fontsize=fontsize, dpi_save=dpi_plots)
path_plt = f"{prefix}_distributions.png"
fig = sc.pl.scrublet_score_distribution(adata, return_fig=True)
save_figure(fig, path_plt)

# cells scrublet could not score get NaN; count them as not doublets
adata.obs["predicted_doublet"] = adata.obs["predicted_doublet"].fillna(False).astype(bool)

# save anndata
adata.write_h5ad(f"{prefix}.h5ad")


# multiQC
with open(f"{prefix}_mqc.json", "w") as f_json:

    image_html = ""
    with open(path_plt, "rb") as f_plot:
        image_string = base64.b64encode(f_plot.read()).decode("utf-8")
        image_html += f'<figure><div class="mqc-custom-content-image"><img src="data:image/png;base64,{image_string}" /></div>'
        image_html += '<figcaption>You should see a bimodal distribution in the plots above. If there is no bimodal distribution the prediction of doublets is not realiable.'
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
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "scikit-image": skimage.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
