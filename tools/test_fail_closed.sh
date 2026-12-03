#!/usr/bin/env bash
# ZF-T04 self-test: the gate's search steps and the bench baseline refresh fail closed.
# - The scans that scripts/zenith_prepublish.sh and scripts/ci.sh run (scripts/ci_no_intrinsics.sh,
#   scripts/ci_no_name.sh) see a stub git/rg/grep on PATH: rc 0 = hit (must FAIL), rc 1 = clean (must PASS),
#   rc 2 or 127 = tool error or missing tool (must FAIL with an "error:" line).
# - scripts/bench-compare.sh, every mode (--update-from, --update, --check, compare): a log that parses to zero
#   rows (empty, whitespace, non-Criterion, a name line with no time line, a malformed time triple, a change-%
#   line only) is refused with rc 1 and the zero-row error, and the baseline is left byte-for-byte unchanged, even
#   when the baseline is also empty or missing. One row: --update-from refreshes the baseline; --check and compare
#   pass against a matching baseline and exit 2 (no overlapping benchmarks) against an empty one. Argument errors
#   exit 1. Each case has its own fresh baseline (--update and compare use a stub cargo, no real bench run).
# usage: tools/test_fail_closed.sh   (no cargo build; scratch under ${TMPDIR:-$HOME}/fail_closed.XXXXXX, not a bare mktemp -d fallback to /tmp; compare mode uses a stub cargo)
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"
t="$(mktemp -d "${TMPDIR:-$HOME}/fail_closed.XXXXXX")" || exit 2
trap 'rm -rf "$t"' EXIT
# The inner run (TEST_FAIL_CLOSED_INNER) prints its own scratch path; the outer run asserts that exact path is gone.
if [[ -n "${TEST_FAIL_CLOSED_INNER:-}" ]]; then echo "scratch: $t"; fi
bad=0
fail() { echo "FAIL: $*" >&2; bad=1; }
ok() { echo "ok   $*"; }

# Pin N3: scratch is ${TMPDIR:-$HOME}/fail_closed.*, not a bare mktemp -d or a /tmp fallback.
case "$t" in
  "${TMPDIR:-$HOME}"/fail_closed.*) ok "scratch matches ${TMPDIR:-$HOME}/fail_closed.*" ;;
  *) fail "scratch $t does not match ${TMPDIR:-$HOME}/fail_closed.*" ;;
esac

# The callers must still run the scans this test covers (a scan moved back inline would be untested).
for pair in "scripts/zenith_prepublish.sh|scripts/ci_no_intrinsics.sh" "scripts/ci.sh|scripts/ci_no_intrinsics.sh" "scripts/ci.sh|scripts/ci_no_name.sh"; do
  IFS='|' read -r caller scan <<< "$pair"
  rc=0; grep -qF "$scan" "$caller" || rc=$?
  case $rc in
    0) ok "$caller runs $scan" ;;
    1) fail "$caller no longer runs $scan" ;;
    *) fail "grep on $caller exited $rc" ;;
  esac
done

# stub <dir> <rc>: fake git, rg and grep that print nothing and exit rc
stub() { mkdir -p "$1"; for tool in git rg grep; do printf '#!/bin/sh\nexit %s\n' "$2" > "$1/$tool"; chmod +x "$1/$tool"; done; }
for rc in 0 1 2 127; do stub "$t/bin$rc" "$rc"; done

for scan in scripts/ci_no_intrinsics.sh scripts/ci_no_name.sh; do
  for rc in 0 1 2 127; do
    got=0; PATH="$t/bin$rc:$PATH" bash "$scan" > "$t/out" 2>&1 || got=$?
    case $rc in
      1) if [[ $got -eq 0 ]]; then ok "$scan tool rc 1 (clean) passes"; else fail "$scan tool rc 1 (clean): rc=$got, want 0: $(tail -1 "$t/out")"; fi ;;
      0) if [[ $got -ne 0 ]]; then ok "$scan tool rc 0 (hit) fails rc=$got"; else fail "$scan tool rc 0 (hit): rc=0, want fail"; fi ;;
      2|127)
        if [[ $got -eq 0 ]]; then fail "$scan tool rc $rc (error/missing): rc=0, want fail"
        else
          mrc=0; grep -q 'error:' "$t/out" || mrc=$?
          case $mrc in
            0) ok "$scan tool rc $rc fails rc=$got with an error line" ;;
            1) fail "$scan tool rc $rc fails rc=$got but prints no error: line" ;;
            *) fail "grep on $scan output exited $mrc" ;;
          esac
        fi ;;
      *) fail "unexpected stub rc $rc" ;;
    esac
  done
done

# bench-compare.sh. Every case gets its own fresh baseline (so one bad case cannot change what a later case sees),
# pins the exit code (1 = refused by the zero-row guard or an argument/baseline error, 2 = no overlapping benchmarks,
# 0 = ok), checks the expected message, and checks the baseline afterwards (same bytes, changed, or still absent).
# Cargo stubs (compare and --update modes) print a fixed log and run no bench.
zero='error: no Criterion benchmark rows parsed'
crit='keep/1                  time:   [4.0000 ns 5.0000 ns 6.0000 ns]'
: > "$t/empty.log"
printf 'Compiling zenith-float-num\nno criterion lines here\n' > "$t/junk.log"
printf '   \n\t\n\n' > "$t/blank.log"
printf 'keep/1\n' > "$t/nameonly.log"
printf 'keep/1                  time:   [4.0000 ns]\n' > "$t/badtriple.log"
printf 'keep/1  change: [-1.0000%% +0.5000%% +2.0000%%] (p = 0.50 > 0.05)\n' > "$t/changeonly.log"
printf '%s\n' "$crit" > "$t/keep.log"
printf '%s\r\n' "$crit" > "$t/keep_crlf.log"
printf 'add/64                  time:   [1.0000 ns 2.0000 ns 3.0000 ns]\n' > "$t/one.log"
for kind in empty junk keep; do
  mkdir -p "$t/cargo$kind"
  { echo '#!/bin/sh'; echo "cat '$t/$kind.log'"; echo 'exit 0'; } > "$t/cargo$kind/cargo"
  chmod +x "$t/cargo$kind/cargo"
done
n=0
# bc NAME WANT_RC WANT_MSG BASE(keep|header|zero|missing) WANT_BASE(same|changed|absent) CARGO(none|empty|junk|keep) -- ARGS...
bc() {
  local name=$1 want_rc=$2 want_msg=$3 base_kind=$4 want_base=$5 cargo=$6; shift 7
  n=$((n + 1)); local d="$t/case$n"; mkdir -p "$d"; local base="$d/base.tsv" path="$PATH" got=0 before="" now="" msg_ok=1 base_ok=1
  case $base_kind in
    keep) printf 'benchmark_id\ttime_ns\tthroughput_per_s\nkeep/1\t5\t-\n' > "$base" ;;
    header) printf 'benchmark_id\ttime_ns\tthroughput_per_s\n' > "$base" ;;
    zero) : > "$base" ;;
    missing) ;;
  esac
  [[ -e "$base" ]] && before="$(sha256sum < "$base")"
  [[ $cargo != none ]] && path="$t/cargo$cargo:$PATH"
  PATH="$path" REGRESSION_FILE="$base" bash scripts/bench-compare.sh "$@" > "$d/stdout" 2> "$d/stderr" || got=$?
  cat "$d/stdout" "$d/stderr" > "$d/out"
  # An "error:" message must be on stderr; the zero-row error must be the whole line, naming the baseline it kept.
  if [[ -n "$want_msg" ]]; then
    case $want_msg in
      error:*) grep -qF -- "$want_msg" "$d/stderr" || msg_ok=0 ;;
      *) grep -qF -- "$want_msg" "$d/out" || msg_ok=0 ;;
    esac
  fi
  if [[ "$want_msg" == "$zero" ]]; then
    local want_mode=compare
    case ${1:-} in
      --update) want_mode=update ;;
      --update-from) want_mode=update-only ;;
      --check) want_mode=check-only ;;
    esac
    grep -qxF "error: no Criterion benchmark rows parsed from the bench log; refusing to $want_mode (baseline $base left unchanged)" "$d/stderr" || msg_ok=0
  fi
  [[ -e "$base" ]] && now="$(sha256sum < "$base")"
  case $want_base in
    same) [[ -n "$before" && "$now" == "$before" ]] || base_ok=0 ;;
    changed) [[ -n "$now" && "$now" != "$before" ]] || base_ok=0 ;;
    absent) [[ ! -e "$base" ]] || base_ok=0 ;;
  esac
  if [[ $got -eq $want_rc && $msg_ok -eq 1 && $base_ok -eq 1 ]]; then ok "bench-compare.sh $name: rc=$got, baseline $want_base"
  else fail "bench-compare.sh $name: rc=$got (want $want_rc), message ok=$msg_ok (want '$want_msg'), baseline $want_base ok=$base_ok: $(tail -1 "$d/out")"; fi
}
# Zero rows: every mode refuses with the zero-row error, rc 1, baseline untouched.
bc "--update-from empty log"                  1 "$zero" keep same none -- --update-from "$t/empty.log"
bc "--update-from non-Criterion log"          1 "$zero" keep same none -- --update-from "$t/junk.log"
bc "--update-from whitespace-only log"        1 "$zero" keep same none -- --update-from "$t/blank.log"
bc "--update-from name line, no time line"    1 "$zero" keep same none -- --update-from "$t/nameonly.log"
bc "--update-from malformed time triple"      1 "$zero" keep same none -- --update-from "$t/badtriple.log"
bc "--update-from change-% line only"         1 "$zero" keep same none -- --update-from "$t/changeonly.log"
bc "--update, bench run prints nothing"       1 "$zero" keep same empty -- --update
bc "--update, bench run prints no rows"       1 "$zero" keep same junk -- --update
bc "--check empty log"                        1 "$zero" keep same none -- --check "$t/empty.log"
bc "--check non-Criterion log"                1 "$zero" keep same none -- --check "$t/junk.log"
bc "--check whitespace-only log"              1 "$zero" keep same none -- --check "$t/blank.log"
bc "compare, bench run prints nothing"        1 "$zero" keep same empty --
bc "compare, bench run prints no rows"        1 "$zero" keep same junk --
# Both inputs empty, and the order of the checks: the zero-row guard comes before the baseline checks.
bc "--check empty log, 0-byte baseline"       1 "$zero" zero same none -- --check "$t/empty.log"
bc "--check empty log, header-only baseline"  1 "$zero" header same none -- --check "$t/empty.log"
bc "--check empty log, missing baseline"      1 "$zero" missing absent none -- --check "$t/empty.log"
# One row (the boundary above zero).
bc "--update-from one-row log refreshes"      0 "Updated" keep changed none -- --update-from "$t/one.log"
bc "--check one-row matching log"             0 "ok: 1 benchmarks" keep same none -- --check "$t/keep.log"
bc "--check one-row CRLF log"                 0 "ok: 1 benchmarks" keep same none -- --check "$t/keep_crlf.log"
bc "compare one-row matching bench run"       0 "ok: 1 benchmarks" keep same keep --
bc "--check one row, header-only baseline"    2 "error: no overlapping benchmarks" header same none -- --check "$t/keep.log"
bc "--check one row, 0-byte baseline"         2 "error: no overlapping benchmarks" zero same none -- --check "$t/keep.log"
bc "--check one row, missing baseline"        1 "error: missing baseline" missing absent none -- --check "$t/keep.log"
# Argument errors next to the guard.
bc "--update-from with no path"               1 "error: --update-from requires a bench log file path" keep same none -- --update-from
bc "--check with no path"                     1 "error: --check requires a bench log file path" keep same none -- --check
bc "--update-from missing log file"           1 "" keep same none -- --update-from "$t/no-such.log"

# Pin N2: dropping the CRLF case, or writing that log without a CR, must go red.
if [[ $n -eq 26 ]]; then ok "bench-compare.sh case count is 26"
else fail "bench-compare.sh case count is $n, want 26"; fi
cr=0; grep -a -F $'\r' -q "$t/keep_crlf.log" || cr=$?
case $cr in
  0) ok "keep_crlf.log contains a CR" ;;
  1) fail "keep_crlf.log does not contain a CR" ;;
  *) fail "grep for CR in keep_crlf.log exited $cr" ;;
esac
if grep -qE '^bc "--check one-row CRLF log".*keep_crlf\.log' "$root/tools/test_fail_closed.sh"; then
  ok "CRLF case checks keep_crlf.log"
else
  fail "CRLF case does not check keep_crlf.log"
fi

# Self-invocation pins (skipped when we are the inner run).
if [[ -z "${TEST_FAIL_CLOSED_INNER:-}" ]]; then
  # B2: a row with TMPDIR unset, so a /tmp fallback or bare mktemp -d goes red even if this run has TMPDIR set.
  got=0
  env -u TMPDIR TEST_FAIL_CLOSED_INNER=1 bash "$root/tools/test_fail_closed.sh" >"$t/inner_notmpdir.out" 2>&1 || got=$?
  if [[ $got -eq 0 && -n "$(grep -F 'test_fail_closed: ok' "$t/inner_notmpdir.out")" ]]; then
    ok "self-test with TMPDIR unset passes"
  else
    fail "self-test with TMPDIR unset: rc=$got, want 0: $(tail -3 "$t/inner_notmpdir.out" | tr '\n' ' ')"
  fi
  # B3: a stub-failing mktemp must exit 2 exactly (not 1 via set -e, and not swallowed).
  mkdir -p "$t/failmktemp"
  printf '#!/bin/sh\nexit 1\n' > "$t/failmktemp/mktemp"
  chmod +x "$t/failmktemp/mktemp"
  got=0
  TEST_FAIL_CLOSED_INNER=1 PATH="$t/failmktemp:$PATH" bash "$root/tools/test_fail_closed.sh" >"$t/inner_failmk.out" 2>&1 || got=$?
  if [[ $got -eq 2 ]]; then
    ok "mktemp failure exits 2"
  else
    fail "mktemp failure: rc=$got, want 2: $(tail -3 "$t/inner_failmk.out" | tr '\n' ' ')"
  fi
  # B1 (v2): the inner run's own scratch dir must be gone, by its exact path (not a scan of $HOME or /tmp, which
  # other runs on a shared box also use). A run without its EXIT trap leaves that path behind and goes red.
  inner_t="$(sed -n 's/^scratch: //p' "$t/inner_notmpdir.out")"
  case "$inner_t" in
    "$HOME"/fail_closed.??????) ;;
    *) fail "inner run did not print its scratch path as $HOME/fail_closed.XXXXXX: '$inner_t'"; inner_t="" ;;
  esac
  if [[ -n "$inner_t" ]]; then
    if [[ -e "$inner_t" ]]; then fail "inner run left its scratch dir $inner_t"
    else ok "inner run removed its scratch dir"; fi
  fi
fi

if [[ "$bad" -ne 0 ]]; then echo "test_fail_closed: FAIL" >&2; exit 1; fi
echo "test_fail_closed: ok"
