#!/usr/bin/env python3
"""Report how the per-sample values of the input tuple arrive in a template.

For each value the output holds the rendered text, the parsed value and its Python type.
An empty text means unset. Anything that does not parse fails the task.
"""

import platform

import yaml

sample_id = "${meta.id}"
h5ad = "${h5ad}"
prefix = "${prefix}"
min_genes = "${min_genes}"  # tuple element; integer, '' means unset
max_mito_percentage = "${max_mito_percentage}"  # tuple element; number, '' means unset


def parse_int(name: str, text: str) -> int | None:
    """Parse an integer that may be rendered as '25' or '25.0'; '' is unset."""
    if text == "":
        return None
    try:
        value = float(text)
    except ValueError as err:
        raise ValueError(f"{name}: expected an integer or '', got {text!r}") from err
    if not value.is_integer():
        raise ValueError(f"{name}: expected an integer or '', got {text!r}")
    return int(value)


def parse_float(name: str, text: str) -> float | None:
    """Parse a number; '' is unset."""
    if text == "":
        return None
    try:
        return float(text)
    except ValueError as err:
        raise ValueError(f"{name}: expected a number or '', got {text!r}") from err


values = {
    "min_genes": (min_genes, parse_int("min_genes", min_genes)),
    "max_mito_percentage": (max_mito_percentage, parse_float("max_mito_percentage", max_mito_percentage)),
}

lines = [
    f"sample_id\\t{sample_id}",
    f"h5ad\\t{h5ad}",
    "name\\trendered\\tparsed\\ttype",
]
for name, (text, parsed) in values.items():
    lines.append(f"{name}\\t{text!r}\\t{parsed!r}\\t{type(parsed).__name__}")

with open(f"{prefix}.txt", "w") as f:
    f.write("\\n".join(lines) + "\\n")

print("\\n".join(lines))

versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "pyyaml": yaml.__version__,
    }
}

with open("versions.yml", "w") as f:
    yaml.dump(versions, f)
