#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Run fuzzing and mutation checks by hand, one cargo command at a time.
# From the repo root: bash scripts/heavy_checks.sh fuzz [SECONDS], mutants [SHARD], or all.
# Logs go to $HOME/osqp-heavy-run/fuzz-UTC_DATE.log or mutants-UTC_DATE.log and the terminal.
# Add --dry-run to print commands without installing tools or running checks.
set -euo pipefail
set -E

repo_root=$(realpath -- "$(dirname -- "${BASH_SOURCE[0]}")/..")
if [[ $(pwd -P) != "$repo_root" || ! -f "$repo_root/Cargo.toml" ]]; then
    printf 'Run this script from the repository root.\n' >&2
    exit 1
fi

usage() {
    printf 'Usage: bash scripts/heavy_checks.sh [--dry-run] {fuzz [SECONDS]|mutants [SHARD]|all}\n' >&2
    exit 1
}

dry_run=false
args=()
for arg in "$@"; do
    if [[ $arg == --dry-run ]]; then
        dry_run=true
    else
        args+=("$arg")
    fi
done
set -- "${args[@]}"
mode=${1:-}
seconds=300
shards=(0 1 2 3 4 5 6 7)
case "$mode" in
    fuzz)
        [[ $# -le 2 ]] || usage
        seconds=${2:-300}
        [[ $seconds =~ ^[1-9][0-9]*$ ]] || usage
        ;;
    mutants)
        [[ $# -le 2 ]] || usage
        if [[ $# -eq 2 ]]; then
            [[ $2 =~ ^[0-7]$ ]] || usage
            shards=("$2")
        fi
        ;;
    all) [[ $# -eq 1 ]] || usage ;;
    *) usage ;;
esac

# This crate requires Rust 1.99.1. The nightly must be at least that compiler.
FUZZ_TOOLCHAIN=nightly-2026-11-09

run() {
    printf '+ '
    printf '%q ' "$@"
    printf '\n'
    if [[ $dry_run == false ]]; then
        "$@"
    fi
}

cargo_command() {
    run nice -n 19 env RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=2 cargo "$@"
}

# What this run installed, so fuzz mode can remove it again. Tools that were already there stay.
installed_tools=()
installed_toolchain=false

check_tools() {
    local tool
    for tool in cargo rustup nice; do
        if ! command -v "$tool" >/dev/null 2>&1; then
            printf 'Missing required command: %s\n' "$tool" >&2
            [[ $dry_run == true ]] || return 1
        fi
    done
    for tool in "$@"; do
        if command -v "$tool" >/dev/null 2>&1; then
            printf 'Tool found: %s\n' "$tool"
        else
            cargo_command install --locked "$tool"
            installed_tools+=("$tool")
        fi
    done
}

# Remove the nightly and cargo-fuzz only when this run installed them.
# A failed removal is printed and does not change the exit status.
remove_fuzz_installs() {
    if [[ $dry_run == true || $installed_toolchain == true ]]; then
        remove_one rustup toolchain uninstall "$FUZZ_TOOLCHAIN"
    fi
    if [[ $dry_run == true || " ${installed_tools[*]:-} " == *" cargo-fuzz "* ]]; then
        remove_one cargo uninstall cargo-fuzz
    fi
}

remove_one() {
    if [[ $dry_run == true ]]; then
        printf 'Remove after the run, only if this run installed it:\n'
    fi
    run "$@" || printf 'Removal failed (exit %s): %s\n' "$?" "$*"
}

run_fuzz() {
    check_tools cargo-fuzz
    if [[ $dry_run == true ]]; then
        printf 'Check rustup toolchain list; install only if %s is missing:\n' "$FUZZ_TOOLCHAIN"
        run rustup toolchain install "$FUZZ_TOOLCHAIN" --profile minimal
    elif ! rustup toolchain list | awk -v wanted="$FUZZ_TOOLCHAIN" '
        $1 == wanted || index($1, wanted "-") == 1 {found = 1}
        END {exit !found}
    '; then
        # Set before the install, so a half-finished install is removed too.
        installed_toolchain=true
        run rustup toolchain install "$FUZZ_TOOLCHAIN" --profile minimal || {
            remove_fuzz_installs
            return 1
        }
    fi
    local target status=0 code
    for target in read_case csc_new amd_order solve solve_calls; do
        if cargo_command +"$FUZZ_TOOLCHAIN" fuzz run "$target" -- -max_total_time="$seconds"; then
            :
        else
            code=$?
            printf 'Fuzz target %s exited %s.\n' "$target" "$code"
            status=1
        fi
    done
    remove_fuzz_installs
    if [[ $dry_run == true ]]; then
        printf 'Check fuzz/artifacts/ for files; print RESULT: OK only when all targets pass and no files remain.\n'
        return
    fi
    if [[ -d "$repo_root/fuzz/artifacts" ]]; then
        local artifacts
        artifacts=$(find "$repo_root/fuzz/artifacts" -type f -print)
        if [[ -n $artifacts ]]; then
            printf 'Fuzz artifacts:\n%s\n' "$artifacts"
            status=1
        fi
    fi
    [[ $status -eq 0 ]] || return 1
    printf 'RESULT: OK\n'
}

run_mutants() {
    check_tools cargo-nextest cargo-mutants
    local shard code category count
    local counts=()
    for shard in "${shards[@]}"; do
        code=0
        cargo_command mutants --shard "$shard/8" --timeout 300 || code=$?
        if [[ $dry_run == true ]]; then
            printf 'Read mutants.out/ for shard %s/8: caught, missed, unviable, timeout, and missed names.\n' "$shard"
            continue
        fi
        # Codes 2 and 3 report findings from a completed run. Other failures stop the run.
        case "$code" in
            0|2|3) ;;
            *) printf 'Mutation shard %s/8 exited %s.\n' "$shard" "$code"; return 1 ;;
        esac
        counts=()
        for category in caught missed unviable timeout; do
            count=$(wc -l < "$repo_root/mutants.out/$category.txt")
            counts+=("$count")
        done
        printf 'Shard %s/8: caught=%s missed=%s unviable=%s timeout=%s\n' "$shard" "${counts[@]}"
        printf 'Missed mutants for shard %s/8:\n' "$shard"
        cat "$repo_root/mutants.out/missed.txt"
    done
    if [[ $dry_run == false ]]; then
        printf 'RESULT: DONE\n'
    fi
}

run_logged() {
    local check=$1
    local log stamp
    stamp="$(date -u +%Y-%m-%dT%H-%M-%S)"
    log="$HOME/osqp-heavy-run/$check-$stamp-$$.log"
    printf 'Log: %s\n' "$log"
    if [[ $dry_run == true ]]; then
        "run_$check"
    else
        mkdir -p -- "$HOME/osqp-heavy-run"
        (
            trap 'printf "RESULT: FAIL\n"' ERR
            "run_$check"
        ) 2>&1 | tee "$log"
    fi
}

case "$mode" in
    fuzz|mutants) run_logged "$mode" ;;
    all) run_logged fuzz; run_logged mutants ;;
esac
