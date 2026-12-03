#!/usr/bin/env bash
#
# Container check (DESIGN.md §7): every container reference of the pipeline resolves.
#
# Collects the image references of every `container` directive in modules/**/main.nf (all
# branches of a conditional such as `task.accelerator ? '<gpu>' : '<cpu>'`) and of every
# `container = ...` setting in the config files, and asks each registry for the manifest.
# Fails on:
#   - a reference whose manifest (or Singularity image URL) does not resolve;
#   - the literal CONTAINER_REGISTRY_MISSING anywhere in modules/ or the config files;
#   - a Docker Hub reference pinned by a mutable tag only (no @sha256 digest).
# A Docker Hub reference whose tag now points at another digest than the pinned one only warns
# (the pinned digest is what is pulled).
#
# Registries: Docker Hub (token from auth.docker.io), quay.io (anonymous), ghcr.io (anonymous
# token), Seqera Wave community registry (token from cerbero.seqera.io), and plain https://
# Singularity image URLs. Needs bash, python3 and network access; no container engine.
#
# Usage: tests/containers/check_containers.sh   (from anywhere)

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

python3 - "${ROOT}" <<'EOF'
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

root = Path(sys.argv[1])
TIMEOUT = 30
MANIFEST_TYPES = ", ".join([
    "application/vnd.oci.image.index.v1+json",
    "application/vnd.oci.image.manifest.v1+json",
    "application/vnd.docker.distribution.manifest.list.v2+json",
    "application/vnd.docker.distribution.manifest.v2+json",
])

failures: list[str] = []
warnings: list[str] = []


def relative(path: Path) -> str:
    return str(path.relative_to(root))


# --- collect the references ---------------------------------------------------------------

module_files = sorted((root / "modules").glob("**/main.nf"))
config_files = sorted(list((root / "conf").glob("*.config")) + [root / "nextflow.config"])

for path in module_files + config_files:
    if "CONTAINER_REGISTRY_MISSING" in path.read_text():
        failures.append(f"{relative(path)}: contains CONTAINER_REGISTRY_MISSING")

# An image reference: a registry host with a dot, or an https:// / oras:// URL
IMAGE = re.compile(r"""['"]((?:https://|oras://)?[a-z0-9-]+(?:\.[a-z0-9-]+)+/[^'"\s$]+)['"]""")


def container_statements(text: str, setting: bool) -> list[str]:
    """The text of each container directive (modules) or setting (config), with the lines
    of a conditional spread over several lines."""
    head = re.compile(r"^\s*container\s*=" if setting else r"^\s*container\s")
    lines = text.splitlines()
    statements = []
    i = 0
    while i < len(lines):
        if head.match(lines[i]):
            statement = [lines[i]]
            # continuation: the line ends with ? or :, or the next one starts with ? or :
            while i + 1 < len(lines) and (
                re.search(r"[?:]\s*$", lines[i]) or re.match(r"^\s*[?:]", lines[i + 1])
            ):
                i += 1
                statement.append(lines[i])
            statements.append("\n".join(statement))
        i += 1
    return statements


references: dict[str, list[str]] = {}
for path, setting in [(p, False) for p in module_files] + [(p, True) for p in config_files]:
    for statement in container_statements(path.read_text(), setting):
        found = IMAGE.findall(statement)
        if not found:
            failures.append(f"{relative(path)}: no image reference found in: {statement.strip()}")
        for ref in found:
            references.setdefault(ref, []).append(relative(path))


# --- resolve them ---------------------------------------------------------------------------

def request(url: str, headers: dict[str, str] | None = None, method: str = "GET"):
    # Some hosts refuse urllib's default User-Agent
    headers = {"User-Agent": "check-containers", **(headers or {})}
    req = urllib.request.Request(url, headers=headers, method=method)
    return urllib.request.urlopen(req, timeout=TIMEOUT)


def token(url: str) -> str:
    with request(url) as response:
        data = json.load(response)
    return data.get("token") or data.get("access_token") or ""


def manifest_digest(registry: str, repository: str, reference: str, auth: str | None) -> str | None:
    """The digest of a manifest (tag or digest), or None if the registry does not have it."""
    headers = {"Accept": MANIFEST_TYPES}
    if auth:
        headers["Authorization"] = f"Bearer {auth}"
    url = f"https://{registry}/v2/{repository}/manifests/{reference}"
    try:
        with request(url, headers, method="HEAD") as response:
            return response.headers.get("Docker-Content-Digest") or reference
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise


def split_reference(ref: str) -> tuple[str, str, str | None, str | None]:
    """registry, repository, tag, digest"""
    name, _, digest = ref.partition("@")
    registry, _, rest = name.partition("/")
    repository, tag = rest, None
    if ":" in rest.rsplit("/", 1)[-1]:
        repository, _, tag = rest.rpartition(":")
    return registry, repository, tag, digest or None


def check_registry(ref: str) -> None:
    registry, repository, tag, digest = split_reference(ref.removeprefix("oras://"))
    if registry in ("docker.io", "registry-1.docker.io", "index.docker.io"):
        if "/" not in repository:
            repository = f"library/{repository}"
        if not digest:
            failures.append(f"{ref}: Docker Hub reference pinned by a mutable tag only; pin it by digest")
        auth = token(
            "https://auth.docker.io/token?service=registry.docker.io&scope="
            + urllib.parse.quote(f"repository:{repository}:pull")
        )
        api = "registry-1.docker.io"
    elif registry == "quay.io":
        auth, api = None, registry
    elif registry == "ghcr.io":
        auth = token("https://ghcr.io/token?scope=" + urllib.parse.quote(f"repository:{repository}:pull"))
        api = registry
    elif registry == "community.wave.seqera.io":
        auth = token(
            "https://cerbero.seqera.io/auth/token?service=community.wave.seqera.io&scope="
            + urllib.parse.quote(f"repository:{repository}:pull")
        )
        api = registry
    else:
        failures.append(f"{ref}: registry {registry} is not known to this check")
        return

    if digest:
        if manifest_digest(api, repository, digest, auth) is None:
            failures.append(f"{ref}: digest {digest} not found")
            return
        if tag:
            current = manifest_digest(api, repository, tag, auth)
            if current is None:
                warnings.append(f"{ref}: tag {tag} no longer exists (the pinned digest does)")
            elif current != digest:
                warnings.append(f"{ref}: tag {tag} now points at {current}")
    else:
        if manifest_digest(api, repository, tag or "latest", auth) is None:
            failures.append(f"{ref}: tag {tag or 'latest'} not found")
            return
    print(f"OK    {ref}")


def check_url(ref: str) -> None:
    # The first byte only: a Singularity image is large
    try:
        with request(ref, {"Range": "bytes=0-0"}) as response:
            if response.status not in (200, 206):
                failures.append(f"{ref}: HTTP {response.status}")
                return
    except urllib.error.HTTPError as error:
        failures.append(f"{ref}: HTTP {error.code}")
        return
    print(f"OK    {ref}")


if not references:
    failures.append("no container references found")

for ref, files in sorted(references.items()):
    try:
        if ref.startswith("https://"):
            check_url(ref)
        else:
            check_registry(ref)
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        failures.append(f"{ref}: {error}")
    if any(f.startswith(ref) for f in failures):
        print(f"FAIL  {ref}  (used in {', '.join(sorted(set(files)))})")

for warning in warnings:
    print(f"WARN  {warning}")
for failure in failures:
    print(f"ERROR {failure}")

print(f"check_containers: {len(references)} references, {len(failures)} failures, {len(warnings)} warnings")
sys.exit(1 if failures else 0)
EOF
