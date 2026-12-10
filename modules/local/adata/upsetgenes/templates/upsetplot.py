#!/usr/bin/env python3
"""UpSet plot of the gene sets of the samples, with a MultiQC section.

Port of the fork's ADATA_UPSETGENES with the same plot. Changes: the figure settings (size, dpi,
font size) come from the figure input; the sample names and files are paired and sorted by name.
"""

import os
import platform
import base64
import json
import sys

os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"
os.environ["MPLCONFIGDIR"] = "./tmp/matplotlib"
# Non-interactive plotting: the default backend outside a container (e.g. macOS with conda) can
# block on plt.show()
os.environ["MPLBACKEND"] = "Agg"

import scanpy as sc
import matplotlib.pyplot as plt
import upsetplot
import matplotlib
import yaml

prefix = "${prefix}"

# Figure settings (val(figure)): width and height in inches, '' when unset (upsetplot sizes the
# figure from its elements); dpi and font size
figure_width = "${figure.width}"
figure_height = "${figure.height}"
figure_size = (float(figure_width), float(figure_height)) if figure_width and figure_height else None
dpi_plots = int("${figure.dpi}")
fontsize = int("${figure.fontsize}")

# The fork's plot settings: intersections by size, with their counts; intersections with fewer
# genes than this are not shown
sort_by = "cardinality"
show_counts = True
min_subset_size = 10

# Versions

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "scanpy": sc.__version__,
        "matplotlib": matplotlib.__version__,
        "upsetplot": upsetplot.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)

# names[i] belongs to h5ads[i]; sorted as pairs by name, so the result does not depend on the order
pairs = sorted(zip("${names.join(' ')}".split(), "${h5ads}".split()))

adata_genes = dict(
    (name, sc.read_h5ad(path, backed="r").var.index.unique().to_list()) for name, path in pairs
)

if len(adata_genes) < 2:
    print("Fewer than two samples: no UpSet plot.")
    sys.exit(0)

plot_data = upsetplot.from_contents(adata_genes)

plt.rcParams["font.size"] = fontsize
if figure_size:
    # The figure size is set: upsetplot fits its elements into it
    fig = plt.figure(figsize=figure_size)
    upsetplot.plot(plot_data, fig=fig, element_size=None, sort_by=sort_by, show_counts=show_counts, min_subset_size=min_subset_size)
else:
    upsetplot.plot(plot_data, sort_by=sort_by, show_counts=show_counts, min_subset_size=min_subset_size)
plot_path = f"{prefix}_genes.png"
plt.savefig(plot_path, dpi=dpi_plots)

# MultiQC

with open(plot_path, "rb") as f_plot, open(f"{prefix}_mqc.json", "w") as f_json:
    image_string = base64.b64encode(f_plot.read()).decode("utf-8")
    image_html = f'<div class="mqc-custom-content-image"><img src="data:image/png;base64,{image_string}" /></div>'

    custom_json = {
        "id": prefix,
        "section_name": f"Genes upset: {prefix}",
        "plot_type": "image",
        "data": image_html,
    }

    json.dump(custom_json, f_json)
