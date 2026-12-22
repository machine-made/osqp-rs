#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Scan commits for secrets with a pinned gitleaks: file content, commit objects and file names.
# From the repo root: bash scripts/secret_scan.sh [RANGE]. The default range is origin/main..HEAD.
# The script prints the rule, file and line of a finding, never the matched text.
# The range HEAD scans all commits. It reports 13 findings in the first commit: SHA-256 values of
# vendored C files with "api" in their names, in three JSON files of reference/. They are not secrets.
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
RANGE=${1:-origin/main..HEAD}
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

curl --fail --silent --show-error --location https://github.com/gitleaks/gitleaks/releases/download/v8.30.1/gitleaks_8.30.1_linux_x64.tar.gz -o "$work/gitleaks.tar.gz"
echo "551f6fc83ea457d62a0d98237cbad105af8d557003051f41f3e7ca7b3f2470eb  $work/gitleaks.tar.gz" | sha256sum --check --status
curl --fail --silent --show-error --location https://raw.githubusercontent.com/gitleaks/gitleaks/v8.30.1/config/gitleaks.toml -o "$work/default.toml"
echo "e163e53b9e7e8a8511e77271e2b323ed057759542a6d988258afe3a1fa329caf  $work/default.toml" | sha256sum --check --status
tar -xzf "$work/gitleaks.tar.gz" -C "$work" gitleaks

commits=$(git rev-list "$RANGE")
[[ -n $commits ]] || { echo 'The range has no commits.' >&2; exit 1; }
# The built-in config never reads some paths (*.bin, *.svg, lock files, node_modules).
# Drop the global path list. Point the two per-rule path skips at a NUL byte, which no path has.
sed -e '/^\[allowlist\]/,/^\[\[rules\]\]/{/^paths = \[/,/^\]/d}' -e 's|@octokit/auth-token|\\x00|g' "$work/default.toml" > "$work/nopaths.toml"
sed "s|^useDefault = true$|path = '$work/nopaths.toml'|" .gitleaks.toml > "$work/scan.toml"
grep -qxF "path = '$work/nopaths.toml'" "$work/scan.toml" || { echo '.gitleaks.toml must contain the line: useDefault = true' >&2; exit 1; }

# The diff scan does not see commit messages, author names or file names.
# Write them to a file, commit it in an empty repository and scan that too.
# ";" separates objects, so a message ending "key:" does not match the next text.
meta="$work/meta"
git init --quiet "$meta"
{
    while read -r commit; do git cat-file commit "$commit"; echo ';'; done <<< "$commits"
    git log -z --diff-merges=separate --name-only --format= "$RANGE" | tr '\0' '\n'
} > "$meta/metadata"
git -C "$meta" add --force metadata
git -C "$meta" -c user.name=scan -c user.email=scan@invalid -c commit.gpgsign=false -c core.hooksPath=/dev/null commit --quiet -m metadata

# Ignore inline suppressions and repository fingerprint ignore files.
# gitleaks exits 0 when its git process fails silently; only the debug log says so.
# --text and --no-textconv: .gitattributes cannot replace or hide file content.
scan() {
    "$work/gitleaks" git "$1" --config "$work/scan.toml" \
        --log-opts="--text --no-textconv --no-ext-diff --diff-merges=separate $2" \
        --redact=100 --ignore-gitleaks-allow --gitleaks-ignore-path /dev/null \
        --report-format json --report-path "$work/report.json" \
        --no-banner --no-color --log-level=debug > "$work/scan.log" 2>&1 \
        && ! grep -qE ' ERR | DBG command aborted' "$work/scan.log"
}
list_findings() {
    [[ -f "$work/report.json" ]] || return 0
    python3 -I -c 'import json, sys
for hit in json.load(open(sys.argv[1])):
    print(hit["RuleID"], hit["File"], hit["StartLine"])' "$work/report.json" >&2
}
scan "$meta" HEAD || { echo 'Secret scan failed on commit objects or file names.' >&2; exit 1; }
scan . "$RANGE" || { list_findings; echo 'Secret scan failed on file content.' >&2; exit 1; }
echo "Secret scan passed: $(wc -l <<< "$commits") commit(s), $(grep -oE 'scanned ~[0-9]+ bytes' "$work/scan.log" | tail -1)."
