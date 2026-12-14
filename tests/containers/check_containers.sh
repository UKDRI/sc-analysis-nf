#!/usr/bin/env bash
#
# Container check (DESIGN.md §7): every container reference of the pipeline resolves and has
# the pinned form.
#
# Collects the image references of every `container` directive in modules/**/main.nf (all
# branches of a conditional such as `task.accelerator ? '<gpu>' : '<cpu>'`) and of every
# `container = ...` setting in the config files, and asks each registry for the manifest.
#
# The pinned form is digest only, with the tag in a comment on the line directly above:
#
#     // docker.io/gcfntnu/scanpy:1.11.4
#     container "docker.io/gcfntnu/scanpy@sha256:a97059ba..."
#
# (Singularity/Apptainer cannot pull a reference with both a tag and a digest.) The comment line
# is exactly `// <image>:<tag>`, nothing else; for an oras:// reference it omits the scheme. A
# Singularity image of the Seqera community registry given by its content-addressed blob URL
# (https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/<xx>/<digest>/data) is
# pinned the same way: its comment names the Singularity image's tag
# (`// community.wave.seqera.io/library/<tool>:<tag>`), and the check warns when that tag's
# manifest no longer has the blob as its layer. A statement with several pinned references (a
# conditional) has one such comment line per reference, directly above it and in the same order
# as the references.
#
# Fails on:
#   - a reference whose manifest (or Singularity image URL) does not resolve;
#   - the literal CONTAINER_REGISTRY_MISSING anywhere in modules/ or the config files;
#   - a reference with both a tag and a digest;
#   - a digest-only reference or Seqera blob URL without its `// <image>:<tag>` comment directly
#     above, or whose comment names another image;
#   - a Docker Hub reference pinned by a mutable tag only (no @sha256 digest).
# Warns (the pinned digest is what is pulled) when the commented tag no longer exists or now
# points at another digest (for a Seqera blob URL: no longer has the blob).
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
DOCKER_HUB = ("docker.io", "registry-1.docker.io", "index.docker.io")

failures: list[str] = []
warnings: list[str] = []


def relative(path: Path) -> str:
    return str(path.relative_to(root))


def split_reference(ref: str) -> tuple[str, str, str | None, str | None]:
    """registry, repository, tag, digest"""
    name, _, digest = ref.removeprefix("oras://").partition("@")
    registry, _, rest = name.partition("/")
    repository, tag = rest, None
    if ":" in rest.rsplit("/", 1)[-1]:
        repository, _, tag = rest.rpartition(":")
    return registry, repository, tag, digest or None


# --- collect the references ---------------------------------------------------------------

module_files = sorted((root / "modules").glob("**/main.nf"))
config_files = sorted(list((root / "conf").glob("*.config")) + [root / "nextflow.config"])

for path in module_files + config_files:
    if "CONTAINER_REGISTRY_MISSING" in path.read_text():
        failures.append(f"{relative(path)}: contains CONTAINER_REGISTRY_MISSING")

# An image reference: a registry host with a dot, or an https:// / oras:// URL
IMAGE = re.compile(r"""['"]((?:https://|oras://)?[a-z0-9-]+(?:\.[a-z0-9-]+)+/[^'"\s$]+)['"]""")
# A Singularity image of the Seqera community registry by its content-addressed blob URL
SEQERA_BLOB = re.compile(
    r"^https://community-cr-prod\.seqera\.io/docker/registry/v2/blobs/sha256/[0-9a-f]{2}/([0-9a-f]{64})/data$"
)
SEQERA_REGISTRY = "community.wave.seqera.io"
# A tag comment: `// <registry>/<repository>:<tag>` and nothing else on the line
TAG_COMMENT = re.compile(r"^\s*//\s*([a-z0-9-]+(?:\.[a-z0-9-]+)+/[^\s:]+:[^\s/:]+)\s*$")


def container_statements(text: str, setting: bool) -> list[tuple[str, list[str], bool]]:
    """Each container directive (modules) or setting (config), with the lines of a conditional
    spread over several lines, the `// <image>:<tag>` comment lines directly above it (in order),
    and whether the line directly above is some other comment."""
    head = re.compile(r"^\s*container\s*=" if setting else r"^\s*container\s")
    lines = text.splitlines()
    statements = []
    i = 0
    while i < len(lines):
        if head.match(lines[i]):
            comments = []
            j = i - 1
            while j >= 0 and (match := TAG_COMMENT.match(lines[j])):
                comments.insert(0, match.group(1))
                j -= 1
            other_comment = not comments and i > 0 and lines[i - 1].strip().startswith("//")
            statement = [lines[i]]
            # continuation: the line ends with ? or :, or the next one starts with ? or :
            while i + 1 < len(lines) and (
                re.search(r"[?:]\s*$", lines[i]) or re.match(r"^\s*[?:]", lines[i + 1])
            ):
                i += 1
                statement.append(lines[i])
            statements.append(("\n".join(statement), comments, other_comment))
        i += 1
    return statements


# reference -> files using it; (reference, tag, file) whose tag is checked against the digest
references: dict[str, list[str]] = {}
commented_tags: set[tuple[str, str, str]] = set()
# Seqera blob URL -> (repository, tag, file) of its comment, whose manifest must have the blob
blob_tags: set[tuple[str, str, str, str]] = set()

for path, setting in [(p, False) for p in module_files] + [(p, True) for p in config_files]:
    for statement, comments, other_comment in container_statements(path.read_text(), setting):
        where = f"{relative(path)}"
        found = IMAGE.findall(statement)
        if not found:
            failures.append(f"{where}: no image reference found in: {statement.strip()}")
        digest_only = []
        for ref in found:
            references.setdefault(ref, []).append(where)
            if ref.startswith("https://"):
                # A Seqera blob URL is content-addressed (pinned); it gets a tag comment too
                if SEQERA_BLOB.match(ref):
                    digest_only.append(ref)
                continue
            registry, repository, tag, digest = split_reference(ref)
            if tag and digest:
                failures.append(
                    f"{ref}: both a tag and a digest ({where}); Singularity/Apptainer cannot pull that. "
                    f"Use {registry}/{repository}@{digest} with the comment // {registry}/{repository}:{tag} above"
                )
            elif digest:
                digest_only.append(ref)
        if not digest_only:
            continue
        # Comments and digest-only references are paired by position
        if not comments:
            detail = (
                "the comment line directly above must be exactly `// <image>:<tag>`"
                if other_comment
                else "no `// <image>:<tag>` comment on the line directly above"
            )
            for ref in digest_only:
                failures.append(f"{ref}: {detail} ({where})")
            continue
        if len(comments) != len(digest_only):
            for ref in digest_only:
                failures.append(
                    f"{ref}: {len(comments)} `// <image>:<tag>` comment line(s) above for "
                    f"{len(digest_only)} digest-only reference(s), one per reference in order ({where})"
                )
            continue
        for ref, comment in zip(digest_only, comments):
            c_registry, c_repository, c_tag, _ = split_reference(comment)
            if SEQERA_BLOB.match(ref):
                if c_registry != SEQERA_REGISTRY:
                    failures.append(
                        f"{ref}: its comment `// {comment}` must name the Singularity image of {SEQERA_REGISTRY} ({where})"
                    )
                else:
                    blob_tags.add((ref, c_repository, c_tag, where))
                continue
            registry, repository, _, _ = split_reference(ref)
            if (c_registry, c_repository) != (registry, repository):
                failures.append(f"{ref}: its comment `// {comment}` names another image ({where})")
            else:
                commented_tags.add((ref, c_tag, where))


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


def registry_access(registry: str, repository: str) -> tuple[str, str, str | None] | None:
    """API host, repository and token for a registry, or None if it is not known."""
    if registry in DOCKER_HUB:
        if "/" not in repository:
            repository = f"library/{repository}"
        auth = token(
            "https://auth.docker.io/token?service=registry.docker.io&scope="
            + urllib.parse.quote(f"repository:{repository}:pull")
        )
        return "registry-1.docker.io", repository, auth
    if registry == "quay.io":
        return registry, repository, None
    if registry == "ghcr.io":
        auth = token("https://ghcr.io/token?scope=" + urllib.parse.quote(f"repository:{repository}:pull"))
        return registry, repository, auth
    if registry == "community.wave.seqera.io":
        auth = token(
            "https://cerbero.seqera.io/auth/token?service=community.wave.seqera.io&scope="
            + urllib.parse.quote(f"repository:{repository}:pull")
        )
        return registry, repository, auth
    return None


def check_registry(ref: str) -> None:
    registry, repository, tag, digest = split_reference(ref)
    if registry in DOCKER_HUB and not digest:
        failures.append(f"{ref}: Docker Hub reference pinned by a mutable tag only; pin it by digest")
    access = registry_access(registry, repository)
    if access is None:
        failures.append(f"{ref}: registry {registry} is not known to this check")
        return
    api, repository, auth = access

    if digest:
        if manifest_digest(api, repository, digest, auth) is None:
            failures.append(f"{ref}: digest {digest} not found")
            return
        # The tag in the `// <image>:<tag>` comment (or, in the unsupported tag@digest form, the
        # reference's own tag) still points at the pinned digest
        tags: dict[str, set[str]] = {}
        for r, t, where in commented_tags:
            if r == ref:
                tags.setdefault(t, set()).add(where)
        if tag:
            tags.setdefault(tag, set()).update(references[ref])
        for checked_tag, files in sorted(tags.items()):
            current = manifest_digest(api, repository, checked_tag, auth)
            used_in = ", ".join(sorted(files))
            if current is None:
                warnings.append(f"{ref}: tag {checked_tag} no longer exists (the pinned digest does; {used_in})")
            elif current != digest:
                warnings.append(f"{ref}: tag {checked_tag} now points at {current} ({used_in})")
    else:
        if manifest_digest(api, repository, tag or "latest", auth) is None:
            failures.append(f"{ref}: tag {tag or 'latest'} not found")
            return
    if not any(f.startswith(f"{ref}: ") for f in failures):
        print(f"OK    {ref}")


def manifest_layers(registry: str, repository: str, reference: str, auth: str | None) -> list[str] | None:
    """The layer digests of a manifest, or None if the registry does not have it."""
    headers = {"Accept": MANIFEST_TYPES}
    if auth:
        headers["Authorization"] = f"Bearer {auth}"
    url = f"https://{registry}/v2/{repository}/manifests/{reference}"
    try:
        with request(url, headers) as response:
            manifest = json.load(response)
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise
    return [layer.get("digest", "") for layer in manifest.get("layers", [])]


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
    # A Seqera blob URL: the tag in its comment still has this blob as its layer
    if match := SEQERA_BLOB.match(ref):
        blob = f"sha256:{match.group(1)}"
        for r, repository, tag, where in sorted(blob_tags):
            if r != ref:
                continue
            access = registry_access(SEQERA_REGISTRY, repository)
            assert access is not None
            api, repository, auth = access
            layers = manifest_layers(api, repository, tag, auth)
            if layers is None:
                warnings.append(f"{ref}: tag {SEQERA_REGISTRY}/{repository}:{tag} no longer exists (the blob does; {where})")
            elif blob not in layers:
                warnings.append(f"{ref}: tag {SEQERA_REGISTRY}/{repository}:{tag} now has other layers ({where})")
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
    if any(f.startswith(f"{ref}: ") for f in failures):
        print(f"FAIL  {ref}  (used in {', '.join(sorted(set(files)))})")

for warning in warnings:
    print(f"WARN  {warning}")
for failure in failures:
    print(f"ERROR {failure}")

print(f"check_containers: {len(references)} references, {len(failures)} failures, {len(warnings)} warnings")
sys.exit(1 if failures else 0)
EOF
