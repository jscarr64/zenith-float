#!/usr/bin/env bash
# Fails when any workspace test target (lib/bin unit harness, integration test,
# or Doc-tests) holds 0 tests. A target with nothing to run must be switched off
# in its Cargo.toml (`test = false` / `doctest = false`). Lists tests only; runs none.
#
# Fail-closed parsing (Spence review of PR #18): the old awk passed silently on
# every one of these, so each is now a hard failure:
#   - a header with no following count line (dangling header, including a header
#     followed by an error line and then nothing);
#   - a count line with no preceding header (orphan count);
#   - a target that vanishes entirely, caught by asserting the expected target
#     count for each pass (update the count in the same PR that adds or removes
#     a target; a count change without a target change is a failure, not a pass).
# While a header is pending, only test-name lines (": test") and blank lines may
# appear before its count; anything else (an error line, a second header, build
# chatter) fails, so an error cannot be swallowed between header and count.
#
# Expected counts on this branch (default features, no mpfr-tests): the
# workspace list has 131 targets. The mpfr-tests pass below is only for
# zenith-float-num, which has 112 targets with mpfr-tests on x86_64-linux,
# including integration_tests.
#
# The counts moved 52 -> 53 (46 -> 47 for mpfr-tests) when main brought in
# the crlf_inputs.rs test target from zf #19 (merged 2026-11-03), then
# 53 -> 54 (47 -> 48) with mp16_modf.rs, then 54 -> 55 (48 -> 49) with
# mp18_int_getters.rs on this stacked land tip, then 55 -> 56 (49 -> 50)
# with fp16_bf16.rs (zenith-float 2.0 Slice 1, Ieee16 / Bfloat16), then 56 -> 65 (mpfr-tests
# unchanged at 50) with the bound-layer fold (fold PR 1): zenith-float-bound's lib, its doc-tests and
# its 6 integration test targets (array, ball, enclosure, harness, mag, types), plus the facade's
# tests/fold_pr1_facade.rs, then 65 -> 66 (50 -> 51) with zenith-float-num/tests/top_precision_edges.rs
# (8da300e, a valid precision near the top is never InvalidArgument), then 66 -> 67 (51 -> 52) with
# zenith-float-num/tests/small_p_exhaustive.rs (ACCEPTANCE-pr39 I10), then 67 -> 68 (52 -> 53) with
# zenith-float-num/tests/complex_gamma_high_p_mpmath.rs (e363348, Spence F1/F3), then 68 -> 69 (mpfr-tests
# unchanged at 53) with the facade's tests/tier1_regressions.rs (Tier 1 in-repo rows, Spence B2), then 69 -> 70
# (53 -> 54) with zenith-float-num/tests/unary_ref_golds.rs (abb0d9c, which missed this bump), then
# 70 -> 71 (mpfr-tests unchanged at 54) with the zenith-float-testkit lib (test_time's 5 unit tests, which the 6
# binaries that #[path]-included test_time.rs each ran a copy of; doctest = false), then 71 -> 72 (54 -> 55)
# with zenith-float-num/tests/mp12_dim.rs (PR #21, ZF-MP12 dim, which missed this bump), then 72 -> 73 (55 -> 56)
# with zenith-float-num/tests/zeta_pole.rs (POLE-08), then 73 -> 74 (56 -> 57) with
# zenith-float-num/tests/untestable588_contract.rs (588 untestable audit rows), then 74 -> 75 (57 -> 58) with
# zenith-float-num/tests/full_prec_exhaustive_small_p.rs (PR #57 review finding 5), then 75 -> 76 (58 -> 59) with
# zenith-float-num/tests/audit_g1g5.rs (audit WRONG groups G1-G5), then 76 -> 77 (59 -> 60) with
# zenith-float-num/tests/g1_reflection_enclosure.rs (PR #58 review finding 4), then 79 -> 80 (62 -> 63) with
# zenith-float-num/tests/log_exact.rs (PR #61, exact logarithms), then 80 -> 129
# (63 -> 110) with PR #63's added test targets: 49 new top-level tests/*.rs
# files between 73d097ff and fe2d9421 (47 in zenith-float-num, which is the
# mpfr-tests step, plus 2 facade tests/ targets; the other 18 added files
# under tests/ paths are 8 nested submodule .rs files and 10 .txt/.hex data
# files, not targets); the count moves in the
# same PR that adds or removes a target; a count change without a target
# change is a failure, not a pass), then 129 -> 131 (110 -> 112) with
# distributions Slice A: zenith-float-num/tests/dist_mpmath.rs (independent
# mpmath goldens for the 18 dist kernels) and dist_mutant_kills.rs (mutation
# rows D01-D26).
# integration_tests minor (Spence review of PR #18): that target's tests live
# behind cfg(all(target_arch = "x86_64", target_os = "linux")) in
# zenith-float-num/tests/integration_tests.rs:7, so with mpfr-tests it is 0
# tests off x86_64-linux, and the default pass never sees it at all (it only
# builds under mpfr-tests). The mpfr pass below therefore runs only on
# x86_64-linux, where integration_tests actually has tests and is checked;
# off that platform it prints an explicit skip naming the cfg gate, instead of
# silently never checking it. The mpfr pass is a different feature set from the
# default pass, so its list is not a duplicate rebuild of the default list.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"

EXPECTED_TARGETS=131
EXPECTED_MPFR_TARGETS=112

tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

check_list() {
  local label="$1" expected="$2"
  shift 2
  local out="$tmpdir/list-$label.txt"
  # A list file override exists only so the parser's fail-closed cases can be
  # demonstrated without a real workspace: gates never set it.
  if [[ -n "${ZERO_TEST_LIST_FILE:-}" ]]; then
    cp "$ZERO_TEST_LIST_FILE" "$out"
  elif ! cargo test "$@" -- --list > "$out" 2>&1; then
    cat "$out" >&2
    echo "check_zero_test_targets: cargo test --list failed ($label)" >&2
    return 1
  fi
  awk -v expected="$expected" -v label="$label" '
    /^ *(Running|Doc-tests) / {
      if (pending != "") {
        print "FAIL (" label "): header without a count: " pending > "/dev/stderr"
        fail = 1
      }
      pending = $0; sub(/^ +/, "", pending); next
    }
    /^[0-9]+ tests?, [0-9]+ benchmarks?$/ {
      if (pending == "") {
        print "FAIL (" label "): count with no header: " $0 > "/dev/stderr"
        fail = 1; next
      }
      total++
      if ($1 == 0) { zero++; print "ZERO-TEST TARGET (" label "): " pending }
      pending = ""; next
    }
    {
      if (pending != "") {
        if ($0 ~ /: test$/ || $0 == "") next
        print "FAIL (" label "): unexpected line after header " pending ": " $0 > "/dev/stderr"
        fail = 1; pending = ""
      }
      next
    }
    END {
      if (pending != "") {
        print "FAIL (" label "): header without a count: " pending > "/dev/stderr"
        fail = 1
      }
      printf "check_zero_test_targets (%s): targets=%d zero=%d\n", label, total, zero
      if (fail || total == 0 || zero > 0) exit 1
      if (total != expected) {
        print "FAIL (" label "): expected " expected " targets, got " total > "/dev/stderr"
        exit 1
      }
    }' "$out"
}

check_list "workspace" "$EXPECTED_TARGETS" --workspace

if [[ "$(uname -s)" == Linux && "$(uname -m)" == "x86_64" ]]; then
  check_list "mpfr-tests" "$EXPECTED_MPFR_TARGETS" -p zenith-float-num --features mpfr-tests
else
  echo "check_zero_test_targets: mpfr-tests pass skipped off x86_64-linux (integration_tests is 0 there by cfg at zenith-float-num/tests/integration_tests.rs:7) - not checked on this platform"
fi
