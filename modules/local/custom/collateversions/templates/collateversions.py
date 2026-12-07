#!/usr/bin/env python3
"""Collate the versions.yml files of a stage into one MultiQC software-versions file.

Same content as the template's softwareVersionsToYAML / getWorkflowVersion: every entry keyed
on the short process name (the last ':' token), identical entries merged, plus a 'Workflow'
group with the pipeline and Nextflow versions and this process's own entry. Differing versions
of one tool under one short process name are kept as "a, b" (sorted, so the order in which the
files arrive does not change the result), with a warning.
"""

import platform
import re
from pathlib import Path

import yaml

stage = "${stage}"
process_name = "${task.process}".split(":")[-1]
workflow_name = "${workflow.manifest.name}"
workflow_version = "${workflow.manifest.version ?: ''}"
commit_id = "${workflow.commitId ?: ''}"
nextflow_version = "${workflow.nextflow.version}"

# Staged by the process input as versions/versions_<n>.yml
versions_dir = Path("versions")


def get_workflow_version(version: str, commit_id: str) -> str:
    """Pipeline version as v<version>[-g<sha7>], as getWorkflowVersion."""
    version_string = ""
    if version:
        prefix_v = "" if version.startswith("v") else "v"
        version_string += f"{prefix_v}{version}"
    if commit_id:
        version_string += f"-g{commit_id[:7]}"
    return version_string


def staged_index(path: Path) -> int:
    """Number of a staged versions_<n>.yml file, so that versions_10 sorts after versions_2."""
    digits = re.sub(r"\\D", "", path.stem)
    return int(digits) if digits else 0


# short process name -> tool -> distinct versions
collated: dict[str, dict[str, list[str]]] = {}
for path in sorted(versions_dir.glob("*.yml"), key=staged_index):
    with path.open() as f:
        # BaseLoader keeps every scalar a string, so '1.10' stays '1.10'
        data = yaml.load(f, Loader=yaml.BaseLoader)
    if not isinstance(data, dict) or not data:
        raise ValueError(f"{path}: expected a non-empty mapping of process to tool versions")
    for process, tools in data.items():
        if not isinstance(tools, dict):
            raise ValueError(f"{path}: entry {process!r} is not a mapping of tool to version")
        entry = collated.setdefault(process.split(":")[-1], {})
        for tool, version in tools.items():
            known = entry.setdefault(tool, [])
            if version not in known:
                known.append(version)

versions: dict[str, dict[str, str]] = {}
for process, tools in collated.items():
    versions[process] = {}
    for tool, known in tools.items():
        joined = ", ".join(sorted(known))
        if len(known) > 1:
            print(f"WARNING: {process} reports several versions of {tool}: {joined}")
        versions[process][tool] = joined

versions[process_name] = {
    "python": platform.python_version(),
    "pyyaml": yaml.__version__,
}
versions["Workflow"] = {
    workflow_name: get_workflow_version(workflow_version, commit_id),
    "Nextflow": nextflow_version,
}

with open(f"{stage}_software_mqc_versions.yml", "w") as f:
    yaml.safe_dump(versions, f, default_flow_style=False, sort_keys=True)
