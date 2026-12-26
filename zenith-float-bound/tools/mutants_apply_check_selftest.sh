#!/usr/bin/env bash
# Proves tools/mutants_apply_check.sh can fail: a fixture repo with one patch that applies and one stale patch (its context is gone)
# must FAIL naming only the stale id; with the stale row removed it must pass. Then runs the real check on this checkout.
# Why: 11 arith patches went stale at c52b43b and only the 3h mutants step noticed (INVALID). usage: tools/mutants_apply_check_selftest.sh
# shellcheck source=tools/runlog.sh
. "${BASH_SOURCE[0]%/*}/runlog.sh"; runlog_wrap mutants_apply_check_selftest "$@"   # run log (tools/runlog.sh)
set -u
export LC_ALL=C
here="$(cd "$(dirname "$0")" && pwd)"; . "$here/scratch.sh"
fail() { echo "mutants-apply-check selftest FAIL: $*"; exit 1; }
t=$(mktemp -d "$(zb_scratch)/mutants-apply-check-selftest.XXXXXX") || fail "mktemp failed"; runlog_on_exit "rm -rf \"$t\""
r=$t/repo; mkdir -p "$r/src" "$r/tools/mutants/manifest.d" "$r/tools/mutants/s" || fail "mkdir"
git -C "$r" init -q && printf 'a\nb\nc\n' > "$r/src/x.rs" && git -C "$r" add . && git -C "$r" -c user.name=t -c user.email=t@t commit -qm x || fail "fixture repo"
printf 'a\nB\nc\n' > "$r/src/x.rs"; git -C "$r" diff > "$r/tools/mutants/s/001-OK.patch"
printf 'a\nb\nc\n' > "$r/src/x.rs"
printf -- '--- a/src/x.rs\n+++ b/src/x.rs\n@@ -1,3 +1,3 @@\n a\n-gone\n+B\n c\n' > "$r/tools/mutants/s/002-STALE.patch"
printf '# c\nsrc/x.rs:f\t001-OK\ts/001-OK.patch\tharness\n' > "$r/tools/mutants/manifest.txt"
printf 'src/x.rs:f\t002-STALE\ts/002-STALE.patch\tharness\n' > "$r/tools/mutants/manifest.d/s.txt"
out=$("$here/mutants_apply_check.sh" "$r" 2>&1) && rc=0 || rc=$?
[ "$rc" -ne 0 ] || fail "stale patch not flagged (rc 0): $out"
grep -qx 'STALE 002-STALE: s/002-STALE.patch does not apply' <<<"$out" || fail "stale id not named: $out"
! grep -q '001-OK' <<<"$out" || fail "good patch flagged: $out"
: > "$r/tools/mutants/manifest.d/s.txt"
out=$("$here/mutants_apply_check.sh" "$r" 2>&1) || fail "all-good fixture failed: $out"
git -C "$r" diff --quiet || fail "check modified the fixture tree"
# Fold layout: the crate is a subdir of a larger git repo and patch paths are crate-relative. Checking from inside
# the crate makes git apply skip every patch and exit 0 (the false green that hid 107 stale patches, 2026-12-25);
# the stale row must still be named, and the all-good fold fixture must pass.
f=$t/fold; mkdir -p "$f/crate/src" "$f/crate/tools/mutants/manifest.d" "$f/crate/tools/mutants/s" || fail "mkdir fold"
git -C "$f" init -q && printf 'a\nb\nc\n' > "$f/crate/src/x.rs" && git -C "$f" add . && git -C "$f" -c user.name=t -c user.email=t@t commit -qm x || fail "fold fixture repo"
printf 'a\nB\nc\n' > "$f/crate/src/x.rs"; git -C "$f/crate" diff > "$f/crate/tools/mutants/s/001-OK.patch"
# git diff from the crate subdir still emits repo-root paths; a crate-relative patch is what the manifest carries:
sed -i 's|crate/src/x.rs|src/x.rs|g' "$f/crate/tools/mutants/s/001-OK.patch"
printf 'a\nb\nc\n' > "$f/crate/src/x.rs"
printf -- '--- a/src/x.rs\n+++ b/src/x.rs\n@@ -1,3 +1,3 @@\n a\n-gone\n+B\n c\n' > "$f/crate/tools/mutants/s/002-STALE.patch"
printf 'src/x.rs:f\t001-OK\ts/001-OK.patch\tharness\n' > "$f/crate/tools/mutants/manifest.txt"
printf 'src/x.rs:f\t002-STALE\ts/002-STALE.patch\tharness\n' > "$f/crate/tools/mutants/manifest.d/s.txt"
out=$("$here/mutants_apply_check.sh" "$f/crate" 2>&1) && rc=0 || rc=$?
[ "$rc" -ne 0 ] || fail "fold-layout stale patch not flagged (rc 0): $out"
grep -qx 'STALE 002-STALE: s/002-STALE.patch does not apply' <<<"$out" || fail "fold-layout stale id not named: $out"
! grep -q '001-OK' <<<"$out" || fail "fold-layout good patch flagged: $out"
: > "$f/crate/tools/mutants/manifest.d/s.txt"
out=$("$here/mutants_apply_check.sh" "$f/crate" 2>&1) || fail "all-good fold fixture failed: $out"
git -C "$f" diff --quiet || fail "check modified the fold fixture tree"
"$here/mutants_apply_check.sh" "$here/.." || fail "a manifest patch does not apply to this checkout (above)"
echo "mutants-apply-check selftest: PASS"
