#!/bin/sh
# Referee command for lung-on-chipsim (agency.yaml: tests.referee_command_lung-on-chipsim).
#
# tools/referee reads stdout for the `PLAN <n>` + `RESULT pass|fail|skip <category>` dialect
# (reference/REFERENCE-SEALED-TDD.md). No assertion text reaches the implementer.
#
# TRUST (HACA-498, HACA-525). The branch under test must not be able to report its own sealed
# result. So this script is NOT run from the branch's working tree: agency.yaml fetches the sealed
# branch and pipes a copy of THIS file from that branch into `sh -s -- <commit>`. Everything else
# that decides or reports a result is then taken from <commit>'s sealed directory, never from the
# branch under test:
#
#   - this runner                 <commit>:<suite>/_referee/sealed_suite_results.sh
#                                 (landing 2 of HACA-525; this file under scripts/ is its trunk
#                                 source, which the Test Author copies into _referee/)
#   - the sealed suite            <commit>:<suite>/      (incl. its conftest.py;
#                                 _referee/ is dropped from the staged copy, it holds no tests)
#   - the shared test conftest    <commit>:<suite>/_referee/tests_conftest.py
#   - the result plugin           <commit>:<suite>/_referee/referee_plugin.py
#   - the pytest configuration    written below; the branch's pyproject [tool.pytest] is ignored
#
# <suite> is tests/sealed/lung-on-chipsim-preprint, this workstream's directory under the one
# sealed root tests.sealed_dir = tests/sealed (CONA-171; it was <module>/tests/sealed, HACA-525).
#
# One input is NOT from the sealed directory:
#
#   - the test fixtures. <module>/tests/fixtures (the branch's copy; the staged conftest reads them
#     from the module) must equal <commit>'s byte for byte after the install step, or the run is
#     refused. But <commit>'s tests/fixtures is itself a trunk path: the guard does not cover it,
#     so the oracle data is only as trusted as the trunk's reviewed copy at the last re-sync. A
#     fixture change therefore needs the sealed branch re-synced first.
#
# and the branch's other ways in are shut:
#
#   - conftest.py files outside the staged copy are never loaded (--confcutdir = the stage);
#   - setuptools-entry-point pytest plugins are off (PYTEST_DISABLE_PLUGIN_AUTOLOAD=1), and
#     PYTEST_ADDOPTS / PYTEST_PLUGINS / PYTHONPATH from the environment are dropped;
#   - results are read from a file the trusted plugin writes, not from pytest's stdout, so a
#     `RESULT pass` line printed by anything else is discarded;
#   - everything trusted from <commit> (fixtures, suite, helper blob ids) is listed first; then the
#     branch's project is installed (`uv sync`, which runs its build backend and hooks), before
#     anything is staged, before the results file exists and without its name in the environment;
#     pytest then runs with --no-sync;
#   - git reads ignore replace refs (GIT_NO_REPLACE_OBJECTS=1), so a ref the install step plants
#     cannot change what is read from <commit>: this script's own reads, and (since landing 2) the
#     `git fetch` and `git show` in agency.yaml that read THIS file, which export it first;
#   - after the install step, the fixtures, the staged suite and the staged helpers are compared
#     as raw bytes (`git hash-object --no-filters`) with those listings, so what it writes into
#     the checkout or .git (export-ignore, export-subst or eol attributes; objects rewritten under
#     their old ids) cannot drop or rewrite a test, a helper or a fixture;
#   - a pytest exit code of 3 or more (an internal error, e.g. the plugin could not write) is a
#     setup failure, so a results file someone else filled is never reported.
#
# What stays the branch's: the implementation itself and its locked environment (uv.lock), since
# that is what is being tested. Code imported by the sealed tests runs in the same process as the
# plugin; this runner does not defend against an implementation written to tamper with pytest
# from the inside. That is the reviewer's to catch, not the referee's. The same holds for code the
# install step runs (a build hook can leave a process behind), and for a process sharing the
# checkout's .git (its config, hooks and object store decide what `git fetch origin` brings back;
# an object a previous run's install step rewrote is already in the store when this run lists).
#
# NOT CLOSED HERE (HACA-498 review, R1; plugin change AIR-4491): tools/referee reads this command
# line from agency.yaml in the checkout it referees, i.e. from the branch under test, and evals it.
# A branch that rewrites tests.referee_command_lung-on-chipsim skips everything above.
# tests.sealed_dir is read from the same checkout by tools/git-push and the test-seal hook
# (tools/referee does not use it): a branch that widens or moves it unguards the sealed dir after
# the next re-sync. Until these come from a trusted ref, a diff to either key is a referee change,
# and so is a diff to .github/workflows/sealed-dir-guard.yml: since CONA-189 a PR runs its own copy
# of that check, so a PR can edit it away. A PR that adds or edits any other workflow file can
# defeat it too (cancel its run through the same concurrency group, or post its check name).
#
# TRUST ANCHOR (HACA-525, CONA-171): tests.sealed_dir is tests/sealed, the one sealed root with one
# directory per workstream under it, so the sealed-push guard (tools/git-push) limits a Test Author
# push to that root (plus a clean trunk merge). It does not limit which workstream's directory under
# the root a push touches, nor who pushes a test/*-sealed branch. On the trunk, a PR that touches
# the sealed dir from any other head fails the sealed-dir-guard check
# (.github/workflows/sealed-dir-guard.yml); that check is advisory until main's branch protection
# makes it required, so the CTO's refusal at landing is the control. Every other path on the sealed
# branch is the trunk's copy as of the last re-sync, so the plugin and the shared conftest are read
# from _referee/, never from scripts/referee_plugin.py or tests/conftest.py. Those trunk files, and
# this one, are the reviewed source the Test Author copies into _referee/. The test-seal hook keeps
# every other agent from reading _referee/, so no reviewer can check the copies against that source.
#
# The staged copy sits at <module>/.referee.XXXXXXXX/sealed/, the depth of the suite's old home
# <module>/tests/sealed/ (before CONA-171), so the suite's `Path(__file__).parents[2]` still
# resolves to the module. It is removed on exit.
#
# Every setup failure prints `RESULT fail referee-setup` and no PLAN, which the referee refuses
# as unaccounted. Absence must never look like a pass.
set -u
# Read the objects <commit> names, not what a replace ref (refs/replace/*) swaps in for them.
GIT_NO_REPLACE_OBJECTS=1
export GIT_NO_REPLACE_OBJECTS
module_rel="projects/lung-on-chipsim"
# The suite, from the repository root: <tests.sealed_dir>/<workstream> (CONA-171).
sealed_rel="tests/sealed/lung-on-chipsim-preprint"
setup_fail() { echo "RESULT fail referee-setup"; exit 0; }

[ $# -ge 1 ] && [ -n "$1" ] || setup_fail
rev="$(git rev-parse --verify -q "$1^{commit}")" || setup_fail
top="$(git rev-parse --show-toplevel 2>/dev/null)" || setup_fail
module="$top/$module_rel"
cd "$module" 2>/dev/null || setup_fail
# git runs from the top: `git archive <rev>:<path>` run from a subdirectory archives nothing.

git -C "$top" cat-file -e "$rev:$sealed_rel" 2>/dev/null || { echo "PLAN 0"; exit 0; }
# The plugin and the shared conftest come from the sealed directory only (HACA-525), never from a
# path the sealed-push guard does not protect. Each must be a regular file (a blob of mode 100644
# or 100755) under a real _referee/ directory: a missing one, a symlink, or a _referee that is a
# file or a symlink is a setup failure. There is no fallback.
referee_rel="$sealed_rel/_referee"
regular_blob() {
  case "$(git -C "$top" ls-tree --full-tree "$rev" -- "$1" 2>/dev/null)" in
    "100644 blob "*|"100755 blob "*) return 0 ;;
    *) return 1 ;;
  esac
}
regular_blob "$referee_rel/referee_plugin.py" || setup_fail
regular_blob "$referee_rel/tests_conftest.py" || setup_fail

# Byte-for-byte listings, `<blob sha>\t<path>` sorted, of a tree at <commit> and of a directory on
# disk. Raw content, not `git diff` or a checkout: those apply .gitattributes (the branch's, or
# $GIT_DIR/info/attributes, which code run by the install step can write), so bytes the tests read
# could differ while git calls them equal. Only regular files count: a tree entry that is not a
# regular blob, or a disk entry that is neither a regular file nor a directory, fails, and so does
# any entry `find` or `git hash-object` cannot read (an unreadable directory cannot hide a file).
tree_listing() {
  t="$(git -C "$top" -c core.quotePath=false ls-tree -r --full-tree "$1")" || return 1
  printf '%s\n' "$t" | awk -F '\t' 'NF { split($1, a, " ");
    if (a[1] != "100644" && a[1] != "100755") bad = 1 } END { exit bad }' || return 1
  printf '%s\n' "$t" | awk -F '\t' 'NF { split($1, a, " "); print a[3] "\t" $2 }' | LC_ALL=C sort
}
dir_listing() {
  [ -d "$1" ] && [ ! -L "$1" ] || return 1
  odd="$(cd "$1" && find . ! -type d ! -type f)" || return 1
  [ -z "$odd" ] || return 1
  names="$(cd "$1" && find . -type f)" || return 1
  out=""
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    h="$(cd "$1" && git hash-object --no-filters -- "$f")" || return 1
    out="$out$h	${f#./}
"
  done <<EOF
$names
EOF
  printf '%s' "$out" | LC_ALL=C sort
}

# Everything the run trusts from <commit> is listed BEFORE the install step, from the object store
# as it stands then: the fixtures, the sealed suite (without _referee/) and the two helpers' blob
# ids. The install step can rewrite .git (attributes, config, even loose objects under their old
# ids), so nothing read from <commit> after it is believed until it matches these.
fixtures="$module_rel/tests/fixtures"
want_fixtures=""
if git -C "$top" cat-file -e "$rev:$fixtures" 2>/dev/null; then
  want_fixtures="$(tree_listing "$rev:$fixtures")" || setup_fail
fi
want_sealed="$(tree_listing "$rev:$sealed_rel")" || setup_fail
want_sealed="$(printf '%s\n' "$want_sealed" | awk -F '\t' 'NF && index($2, "_referee/") != 1')"
[ -n "$want_sealed" ] || setup_fail
conftest_blob="$(git -C "$top" rev-parse --verify -q "$rev:$referee_rel/tests_conftest.py")" \
  || setup_fail
plugin_blob="$(git -C "$top" rev-parse --verify -q "$rev:$referee_rel/referee_plugin.py")" \
  || setup_fail

# Install the branch's locked environment next, before anything is staged and without
# REFEREE_RESULTS_FILE: installing the project runs the branch's build backend and hooks, which
# must have nothing to write a forged result into. pytest then runs with --no-sync.
env -u PYTEST_ADDOPTS -u PYTEST_PLUGINS -u PYTHONPATH -u REFEREE_RESULTS_FILE \
  uv sync --frozen --all-extras >/dev/null 2>&1 </dev/null || setup_fail

# The shared conftest (from <commit>'s _referee/tests_conftest.py) reads its fixtures from
# <module>/tests/fixtures, which is the branch's copy. A sealed test may compare against that data,
# so after the install step it must equal the listing taken before it: the same regular files with
# the same raw content, and no extra file (ignored ones included).
have=""
if [ -e "$top/$fixtures" ] || [ -L "$top/$fixtures" ]; then
  have="$(dir_listing "$top/$fixtures")" || setup_fail
fi
[ "$have" = "$want_fixtures" ] || setup_fail

stage="$(mktemp -d "$module/.referee.XXXXXXXX")" || setup_fail
trap 'rm -rf "$stage"' EXIT
trap 'exit 1' HUP INT TERM

mkdir "$stage/sealed" || setup_fail
git -C "$top" archive --format=tar "$rev:$sealed_rel" \
  | tar -x -C "$stage/sealed" || setup_fail
# _referee/ holds this runner and its helpers, not tests: keep it out of the collected suite.
rm -rf "$stage/sealed/_referee" || setup_fail
# `git archive` honours export-ignore and export-subst (in $GIT_DIR/info/attributes too) and reads
# an object store the install step could have rewritten, so the staged suite must equal the
# listing taken before the install, file for file, or a test could be dropped or rewritten.
have="$(dir_listing "$stage/sealed")" || setup_fail
[ "$have" = "$want_sealed" ] || setup_fail
# Raw blobs (`git cat-file blob` applies no attributes or textconv), checked against the ids taken
# before the install.
git -C "$top" cat-file blob "$conftest_blob" >"$stage/conftest.py" || setup_fail
[ "$(git hash-object --no-filters -- "$stage/conftest.py")" = "$conftest_blob" ] || setup_fail
# A per-run module name: nothing the branch installs can shadow it on sys.path.
plugin="referee_plugin_$(basename "$stage" | tr -c 'A-Za-z0-9\n' '_')"
mkdir "$stage/_plugin" || setup_fail
git -C "$top" cat-file blob "$plugin_blob" >"$stage/_plugin/$plugin.py" || setup_fail
[ "$(git hash-object --no-filters -- "$stage/_plugin/$plugin.py")" = "$plugin_blob" ] \
  || setup_fail

cat >"$stage/pytest.ini" <<'EOF' || setup_fail
[pytest]
markers =
    v2r_category(name): register category a sealed test reports under
    network: hits a live remote endpoint
    integration: requires a human-gated artifact or the fetched snapshot on disk
EOF

results="$stage/results"
: >"$results" || setup_fail

env -u PYTEST_ADDOPTS -u PYTEST_PLUGINS -u PYTHONPATH \
  PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 \
  REFEREE_RESULTS_FILE="$results" \
  PYTHONPATH="$stage/_plugin" \
  uv run --frozen --no-sync --all-extras pytest "$stage/sealed" \
  -c "$stage/pytest.ini" --rootdir "$stage" --confcutdir "$stage" \
  -p "$plugin" -p no:cacheprovider -q --no-header >/dev/null 2>&1 </dev/null
rc=$?
# 0 all passed, 1 some failed, 2 interrupted (a collection error, which the plugin reports as
# `RESULT fail collection`). 3+ is an internal or usage error (e.g. the plugin could not write its
# results): whatever the file holds was not written by a clean run, so it is not reported.
[ "$rc" -le 2 ] || setup_fail

grep -E '^(PLAN [0-9]+|RESULT (pass|fail|skip) [A-Za-z0-9_./-]+)$' "$results"
exit 0
