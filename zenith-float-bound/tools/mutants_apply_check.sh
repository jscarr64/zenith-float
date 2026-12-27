#!/usr/bin/env bash
# Every manifest row's patch (tools/mutants/manifest.txt and manifest.d/*.txt; patch path relative to tools/mutants) must
# `git apply --check` cleanly against REPO's working tree. Prints `STALE <id>: <patch> does not apply` per failure and exits 1;
# a missing patch file is also STALE. Never modifies the tree. usage: tools/mutants_apply_check.sh [REPO]   (default: this checkout)
# Fold layout: REPO may be a crate inside a larger git repo (zenith-float-bound in zenith-float); patch paths are
# crate-relative, so the check runs from the git top level with --directory=<crate path>. Checking from inside the crate
# instead makes git apply SKIP every patch (paths outside the cwd prefix) and exit 0 -- a false green that hid 107
# stale patches until the bound-mutants gate stage ran them (2026-12-25).
set -u
export LC_ALL=C
repo=$(cd "${1:-$(dirname "$0")/..}" && pwd) || { echo "mutants-apply-check: FAIL no repo"; exit 1; }
top=$(git -C "$repo" rev-parse --show-toplevel 2>/dev/null) && top=$(realpath "$top") || { echo "mutants-apply-check: FAIL cannot find the git top level of $repo"; exit 1; }
rrepo=$(realpath "$repo")
case "$rrepo/" in "$top"/*) sub=${rrepo#"$top"}; sub=${sub#/} ;; "$top"/) sub="" ;; *) echo "mutants-apply-check: FAIL $repo is not inside its git top level $top"; exit 1 ;; esac
mdir=$repo/tools/mutants; n=0; bad=0
for m in "$mdir/manifest.txt" "$mdir"/manifest.d/*.txt; do
  [ -f "$m" ] || continue
  while IFS=$'\t' read -r _ id patch _; do
    case "$id" in ''|'#'*) continue ;; esac
    case "$patch" in '') continue ;; esac
    n=$((n + 1))
    if [ ! -f "$mdir/$patch" ] || ! git -C "$top" apply --check ${sub:+"--directory=$sub"} "$mdir/$patch" >/dev/null 2>&1; then
      echo "STALE $id: $patch does not apply"; bad=$((bad + 1))
    fi
  done < <(grep -v '^[[:space:]]*#' "$m")
done
[ "$n" -gt 0 ] || { echo "mutants-apply-check: FAIL no manifest rows under $mdir"; exit 1; }
[ "$bad" -eq 0 ] || { echo "mutants-apply-check: FAIL $bad of $n patches do not apply"; exit 1; }
echo "mutants-apply-check: $n patches apply"
