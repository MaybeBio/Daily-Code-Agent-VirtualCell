#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname -- "$0")/.."
LINT_TARGETS=(src evalkit trainkit tests load_projector.py modeling_projector.py examples)

run_cmd() {
    if [[ "${CHECK_DRY_RUN:-0}" == "1" ]]; then
        printf '[dry-run]'
        printf ' %q' "$@"
        printf '\n'
        return 0
    fi
    "$@"
}

lint_checks() {
    local targets=("$@")
    if (( ${#targets[@]} == 0 )); then
        targets=("${LINT_TARGETS[@]}")
    fi
    if [[ -x ".venv/bin/ruff" && "${CHECK_DRY_RUN:-0}" != "1" ]]; then
        run_cmd .venv/bin/ruff check "${targets[@]}"
    else
        run_cmd uv run --no-project --with ruff ruff check "${targets[@]}"
    fi
}

run_root_light_tests() {
    if [[ -x ".venv/bin/pytest" && "${CHECK_DRY_RUN:-0}" != "1" ]]; then
        run_cmd .venv/bin/pytest tests/test_check_sh.py tests/test_public_sanitization.py -rs
    else
        run_cmd uv run --no-project --with pytest pytest tests/test_check_sh.py tests/test_public_sanitization.py -rs
    fi
}

evalkit_checks() {
    run_cmd uv run --no-project --with pytest --with scipy --with ./evalkit pytest evalkit/tests -rs
}

trainkit_checks() {
    run_cmd uv run --no-project --with pytest --with ./evalkit --with ./trainkit pytest trainkit/tests -rs
}

packages_checks() {
    evalkit_checks
    trainkit_checks
}

full_pytest() {
    if [[ -x ".venv/bin/pytest" || "${CHECK_DRY_RUN:-0}" == "1" ]]; then
        if [[ "${CHECK_DRY_RUN:-0}" != "1" ]]; then
            export PATH="$PWD/.venv/bin:$PATH"
        fi
        run_cmd .venv/bin/pytest tests evalkit/tests trainkit/tests -rs
    else
        echo "Warning: .venv/bin/pytest not found; running isolated package tests and lightweight root tests only (create .venv per CONTRIBUTING.md for full torch-backed tests)." >&2
        packages_checks
        run_root_light_tests
    fi
}

collect_changed_files() {
    if [[ -n "${CHECK_CHANGED_FILES+x}" ]]; then
        printf '%s\n' "$CHECK_CHANGED_FILES" | sed '/^$/d' | sort -u
        return 0
    fi
    local base_ref="${1:-}"
    if [[ -n "$base_ref" ]]; then
        if ! git rev-parse --verify -q "${base_ref}^{commit}" >/dev/null; then
            echo "Unknown base ref: $base_ref" >&2
            return 2
        fi
    else
        if git rev-parse --verify -q origin/main >/dev/null; then
            base_ref="origin/main"
        elif git rev-parse --verify -q main >/dev/null; then
            base_ref="main"
        else
            base_ref="HEAD"
        fi
    fi
    {
        if [[ "$base_ref" != "HEAD" ]]; then
            git diff --name-only "$base_ref...HEAD"
        fi
        git diff --name-only HEAD
        git ls-files --others --exclude-standard
    } | sed '/^$/d' | sort -u
}

changed_checks() {
    local files=() f changed_output
    changed_output=$(collect_changed_files "${1:-}") || return $?
    while IFS= read -r f; do
        [[ -n "$f" ]] && files+=("$f")
    done <<< "$changed_output"

    if (( ${#files[@]} == 0 )); then
        echo "No changed files; nothing to run."
        return 0
    fi

    local need_all=0 need_evalkit=0 need_trainkit=0 need_root=0
    local py_files=()
    for f in "${files[@]}"; do
        case "$f" in
            pyproject.toml|ruff.toml|.github/*) need_all=1 ;;
            evalkit/pyproject.toml) need_evalkit=1; need_trainkit=1 ;;
            evalkit/*) need_evalkit=1 ;;
            trainkit/*) need_trainkit=1 ;;
            *.md|CITATION.cff|LICENSE|assets/*) ;;
            *) need_root=1 ;;
        esac
        if [[ "$f" == *.py && ( "${CHECK_DRY_RUN:-0}" == "1" || -f "$f" ) ]]; then
            py_files+=("$f")
        fi
    done

    if (( need_all )); then
        all_checks
        return
    fi

    if (( ${#py_files[@]} > 0 )); then
        lint_checks "${py_files[@]}"
    fi
    if (( need_root )); then
        full_pytest
        return
    fi
    (( need_evalkit )) && evalkit_checks
    (( need_trainkit )) && trainkit_checks
    run_root_light_tests
}

all_checks() {
    lint_checks
    full_pytest
}

case "${1:-all}" in
    lint) lint_checks ;;
    packages) packages_checks ;;
    test) full_pytest ;;
    changed) changed_checks "${2:-}" ;;
    all) all_checks ;;
    *) echo "Usage: $0 [all|changed [base_ref]|lint|packages|test]" >&2; exit 2 ;;
esac
