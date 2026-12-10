#!/usr/bin/env bash
#
# Gate for the Nextflow language rules of DESIGN.md §8.
#
#   1. `nextflow lint` on the whole repository must report no errors and no warnings
#      (lint exits 0 on warnings, so its JSON summary is read).
#   2. A grep for every construct that lint does not report: deprecated, discouraged, legacy
#      operators and project rules.
#   3. nf-test files, which lint skips: no assertion on stdout (Nextflow's agent mode prints
#      errors there, but CI and users get them on stderr), every `script "..."` path of a
#      *.nf.test must exist, and every module directory under modules/local must have a main.nf.
#
# Usage: scripts/check_nextflow.sh   (from anywhere; needs nextflow, python3 and perl)

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"
NEXTFLOW="${NXF_BIN:-nextflow}"
failed=0

#
# Files checked by both steps
#
# Pipeline code only: nf-test files (*.nf.test, nf-test.config, and the .nf-test-*.nf wrapper
# scripts nf-test writes into the root) use nf-test API such as process.out, and
# generated/run directories are skipped.
# (no mapfile: macOS ships bash 3.2)
NF_FILES=()
CONFIG_FILES=()
NF_NOT_MAIN=()
while IFS= read -r f; do
    NF_FILES+=("${f}")
    [[ "${f}" != "./main.nf" ]] && NF_NOT_MAIN+=("${f}")
done < <(find . \( -path ./.git -o -path './.nf-test*' -o -path ./.nextflow -o -path ./work -o -path ./results -o -path ./null \) -prune -o -type f -name '*.nf' ! -name '.nf-test-*.nf' -print | sort)
while IFS= read -r f; do
    CONFIG_FILES+=("${f}")
done < <(find . \( -path ./.git -o -path './.nf-test*' -o -path ./.nextflow -o -path ./work -o -path ./results -o -path ./null \) -prune -o -type f -name '*.config' ! -name 'nf-test.config' -print | sort)
# The nf-test files, for the checks of step 3 only
NFTEST_FILES=()
while IFS= read -r f; do
    NFTEST_FILES+=("${f}")
done < <(find . \( -path ./.git -o -path './.nf-test*' -o -path ./.nextflow -o -path ./work -o -path ./results -o -path ./null \) -prune -o -type f -name '*.nf.test' -print | sort)

#
# 1. nextflow lint: no errors, no warnings
#
lint_json="$(mktemp)"
trap 'rm -f "${lint_json}"' EXIT
# The same file list as the greps below (lint's -exclude takes no glob for .nf-test-*.nf)
printf '%s\n' "${NF_FILES[@]}" "${CONFIG_FILES[@]}" \
    | "${NEXTFLOW}" lint -files-from - -o json > "${lint_json}" 2>&1 || true
if ! python3 - "${lint_json}" <<'EOF'
import json, sys
text = open(sys.argv[1]).read()
try:
    report = json.loads(text[text.index("{"):])
except ValueError:
    print(f"nextflow lint did not return JSON:\n{text}")
    sys.exit(1)
summary = report["summary"]
for kind in ("errors", "warnings"):
    for item in report.get(kind, []):
        print(f"lint {kind[:-1]}: {json.dumps(item)}")
print(f"nextflow lint: {summary['errors']} errors, {summary['warnings']} warnings")
sys.exit(1 if summary["errors"] or summary["warnings"] else 0)
EOF
then
    failed=1
fi

#
# 2. Constructs that lint does not report
#

# check <description> <perl regex> <files...>
# Line comments (// ...) and block-comment lines (/* ... */, lines starting with *) are
# skipped; a match in a string is still reported (rename it rather than work around).
# With SKIP_TRIPLE_QUOTED=1, lines inside """ / ''' strings (process script and stub
# text, where shell syntax such as pipes is legitimate) are skipped as well.
check() {
    local description="$1" regex="$2"
    shift 2
    [[ $# -eq 0 ]] && return 0
    local hits
    hits="$(REGEX="${regex}" perl -ne '
        BEGIN { $re = qr/$ENV{REGEX}/; $skip_tq = $ENV{SKIP_TRIPLE_QUOTED} }
        my $tq = () = /"""|\x27\x27\x27/g;
        if ($skip_tq && ($in_tq || $tq)) {
            $in_tq = !$in_tq if $tq % 2;
            close ARGV, $in_block = 0, $in_tq = 0 if eof;
            next;
        }
        if ($in_block) { $in_block = 0 if m{\*/}; close ARGV, $in_block = 0, $in_tq = 0 if eof; next }
        if (m{^\s*/\*} && !m{\*/}) { $in_block = 1; next }
        if (m{^\s*(//|/?\*)}) { close ARGV, $in_block = 0, $in_tq = 0 if eof; next }
        s{(?<![:"\x27])//.*$}{};
        print "$ARGV:$.: $_" if $_ =~ $re;
        close ARGV, $in_block = 0, $in_tq = 0 if eof;
    ' "$@")" || true
    if [[ -n "${hits}" ]]; then
        echo "FAIL: ${description}"
        echo "${hits}"
        failed=1
    fi
}

LEGACY_OPERATORS='branch|buffer|collate|collectFile|concat|count|countFasta|countFastq|countJson|countLines|cross|distinct|dump|first|flatten|groupTuple|ifEmpty|last|max|merge|min|multiMap|randomSample|set|splitCsv|splitFasta|splitFastq|splitJson|splitText|sum|take|tap|toList|toSortedList|transpose'

# Deprecated or removed
check "Channel.from (use channel.of / channel.fromList)" '\bChannel\.from\b' "${NF_FILES[@]}"
check "Channel. (use channel.)" '\bChannel\.' "${NF_FILES[@]}"
check "baseDir (use projectDir)" '\bbaseDir\b' "${NF_FILES[@]}" "${CONFIG_FILES[@]}"
check "storeDir" '\bstoreDir\b' "${NF_FILES[@]}" "${CONFIG_FILES[@]}"
check "nextflow.enable.* (dsl, strict, configProcessNamesValidation are deprecated; types not adopted yet)" '\bnextflow\.enable\.' "${NF_FILES[@]}" "${CONFIG_FILES[@]}"
check "Path.listFiles() (use listDirectory())" '\.listFiles\s*\(' "${NF_FILES[@]}" "${CONFIG_FILES[@]}"
check "manifest.defaultBranch" '\bdefaultBranch\b' "${CONFIG_FILES[@]}"
check "manifest.author (use manifest.contributors)" '(\bmanifest\.author\b|^\s*author\s*=)' "${CONFIG_FILES[@]}"
# file qualifier: only inside the input:/output: sections of a process
hits="$(perl -ne '
    $in_io = 1 if /^\s*(input|output):\s*$/;
    $in_io = 0 if /^\s*(script|shell|exec|stub|when|topic):\s*$/ || /^}/;
    print "$ARGV:$.: $_" if $in_io && (/^\s*file[\s(]/ || /\btuple\b.*[,\s]file\s*\(/);
    close ARGV if eof;
' "${NF_FILES[@]}")" || true
if [[ -n "${hits}" ]]; then echo "FAIL: file qualifier (use path)"; echo "${hits}"; failed=1; fi

# Discouraged
check "publishDir (use workflow outputs)" '\bpublishDir\b' "${NF_FILES[@]}" "${CONFIG_FILES[@]}"
check "PROC.out.x / WF.out.x (assign the call)" '\b[A-Z][A-Z0-9_]*\.out\b' "${NF_FILES[@]}"
SKIP_TRIPLE_QUOTED=1 check "| / & workflow operators (method calls and assignments)" "(^|[^|])\\|\\s*([A-Z][A-Z0-9_]+|map|flatMap|filter|view|collect|mix|join|combine|groupBy|reduce|unique|subscribe|until|${LEGACY_OPERATORS})\\b|\\b[A-Z][A-Z0-9_]+\\s*&\\s*[A-Z][A-Z0-9_]+\\b" "${NF_FILES[@]}"
check "set / tap (use assignment)" '\.(set|tap)\s*[({]' "${NF_FILES[@]}"
check "params outside the entry workflow (main.nf) and the config files" '(?<![\w.\x27"\/-])params\b' "${NF_NOT_MAIN[@]}"
check "legacy params.foo = ... declaration (use the params block)" '^\s*params\.\w+\s*=' "${NF_FILES[@]}"
check "Groovy-typed local (use def)" '^\s*(String|Integer|Boolean|Float|Double|Long|Map|List|Set|Path|Object|int|long|float|double|boolean)(<[^>]*>)?\s+[a-z_]\w*\s*=' "${NF_FILES[@]}"
# combine(by:): whole file at once, so that a call spread over several lines is caught
hits="$(perl -0777 -ne '
    s{//[^\n]*}{}g;
    # balanced parentheses, so that nested calls (channel.of(2)) do not end the match
    while (/\.combine\s*(\((?:[^()]++|(?1))*\))/g) {
        my ($args, $start) = ($1, $-[0]);
        next unless $args =~ /\bby\s*:/;
        my $line = 1 + (substr($_, 0, $start) =~ tr/\n//);
        print "$ARGV:$line: combine(..., by: ...)\n";
    }
' "${NF_FILES[@]}")" || true
if [[ -n "${hits}" ]]; then echo "FAIL: combine(by:) (use combine + filter on the key)"; echo "${hits}"; failed=1; fi
check "legacy operator or Groovy method of the same name (core operators only)" "\\.(${LEGACY_OPERATORS})\\s*[({]" "${NF_FILES[@]}"

# Project rules
check "process.when / ext.when (skip optional steps in the workflow)" '(\bprocess\.when\b|\bext\.when\b|^\s*when\s*=)' "${CONFIG_FILES[@]}" "${NF_FILES[@]}"
check "channel.topic (versions are mixed and collated, DESIGN.md §8)" '\bchannel\.topic\b' "${NF_FILES[@]}"

#
# 3. nf-test files are not linted. No assertion reads stdout: Nextflow's agent mode (set when it
#    detects an AI agent, e.g. CLAUDECODE or AGENT) prints errors and log.info there, so such a
#    test passes for an agent and fails on CI, where they go to stderr.
#
check "stdout in nf-test (agent mode prints there; assert on stderr)" '\b(workflow|process|function|pipeline)\.stdout\b' "${NFTEST_FILES[@]}"

# Every `script "..."` path in a *.nf.test (the test's own and those of
# `run("X") { script "..." }` setup blocks) must exist, as <p>, <p>.nf or <p>/main.nf, resolved
# as nf-test 0.9.5 does: a path starting with ./ or ../ against the test file's directory, any
# other path against the repository root (the launch directory). And every module directory
# under modules/local (one with a meta.yml, environment.yml, templates/ or tests/) has a
# main.nf, so that a renamed module leaves no stale directory behind.
if ! python3 - <<'EOF'
import os
import re
import sys
from pathlib import Path

root = Path(".").resolve()
# plus every .nf-test* directory (below): .nf-test and the NFT_WORKDIR of parallel runs (e.g. .nf-test-md)
skip = {".git", ".nextflow", "work", "results", "null"}
script_re = re.compile(r"""^\s*script\s*\(?\s*["']([^"']+)["']""", re.MULTILINE)
errors = []

def candidates(base, p):
    target = (base / p)
    return [target, Path(str(target) + ".nf"), target / "main.nf"]

for dirpath, dirnames, filenames in os.walk(root):
    dirnames[:] = [d for d in dirnames if d not in skip and not d.startswith(".nf-test")]
    for name in filenames:
        if not name.endswith(".nf.test"):
            continue
        test = Path(dirpath) / name
        for match in script_re.finditer(test.read_text()):
            p = match.group(1)
            line = test.read_text()[: match.start(1)].count("\n") + 1
            base = test.parent if p.startswith(("./", "../")) else root
            found = [c for c in candidates(base, p) if c.is_file()]
            if not found:
                errors.append(f"{test.relative_to(root)}:{line}: script path does not exist: {p}")

modules = root / "modules" / "local"
if modules.is_dir():
    for dirpath, dirnames, filenames in os.walk(modules):
        dirnames[:] = [d for d in dirnames if d not in skip and not d.startswith(".nf-test")]
        here = Path(dirpath)
        if here.name in ("tests", "templates") or "tests" in here.relative_to(modules).parts or "templates" in here.relative_to(modules).parts:
            continue
        marks = {"meta.yml", "environment.yml"} & set(filenames) or {"tests", "templates"} & set(dirnames)
        if marks and "main.nf" not in filenames:
            errors.append(f"{here.relative_to(root)}: module directory without main.nf")

for error in errors:
    print(error)
sys.exit(1 if errors else 0)
EOF
then
    echo "FAIL: stale nf-test script path or module directory without main.nf (see above)"
    failed=1
fi

if [[ ${failed} -ne 0 ]]; then
    echo "check_nextflow: FAILED"
    exit 1
fi
echo "check_nextflow: OK (${#NF_FILES[@]} scripts, ${#CONFIG_FILES[@]} config files, ${#NFTEST_FILES[@]} nf-test files)"
