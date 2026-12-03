#!/usr/bin/env bash
# scripts/use_rust_1_99.sh must not need the network when Rust 1.99 (with clippy and rustfmt) is already installed,
# and must still go online (rustup toolchain install) when any one of rustc, clippy or rustfmt is missing.
# Stub rustup on PATH: "toolchain install" succeeds or fails the way an offline rustup does (STUB_INSTALL), and
# afterwards every component is present; "run 1.99 <tool>" works unless that tool is listed in STUB_MISSING, and
# "run <other channel> ..." fails. "run 1.99 cargo" answers only "cargo clippy" (a bare `cargo --version` or
# `cargo fmt` works without the clippy component, so it must not count as clippy).
# When a component is missing, the stub prints rustup's usual line
# (`error: toolchain '1.99' is not installed`) to stderr. Each case asserts that
# line is absent from the script's captured stderr, which pins the 2>&1 on the
# detection probes (Cassie #46 N1; kills a drop of 2>&1 on the rustc probe).
# The script's own exit code is pinned apart from its effect: rc 3 = the sourced script returned nonzero,
# rc 4 = it returned 0 but RUSTUP_TOOLCHAIN is not 1.99. An "ok" case needs rc 0, a "fail" case rc 3.
# STUB_MISSING=NO_RUSTUP runs with no rustup on PATH at all.
# Every call is appended to $tmp/calls so a case can check whether the script went online.
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d "${TMPDIR:-$HOME}/use199.XXXXXX")"
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/bin" "$tmp/empty"
cat > "$tmp/bin/rustup" <<'STUB'
#!/usr/bin/env bash
echo "$*" >> "$STUB_DIR/calls"
case "$1" in
  toolchain)
    if [ "${STUB_INSTALL:-fail}" = ok ]; then : > "$STUB_DIR/installed"; exit 0; fi
    echo "error: could not download file (dns error)" >&2; exit 1 ;;
  run)
    # Only channel 1.99 is installed; any other channel is unknown, as with a real rustup.
    [ "${2:-}" = 1.99 ] || exit 1
    shift 2
    tool=$1
    if [ "$tool" = cargo ]; then
      [ "${2:-}" = clippy ] || exit 1
      tool=clippy
    fi
    if [ ! -e "$STUB_DIR/installed" ] && [[ " ${STUB_MISSING:-} " == *" $tool "* ]]; then
      echo "error: toolchain '1.99' is not installed" >&2
      exit 1
    fi
    case "$tool" in
      rustc) echo "rustc ${STUB_VER:-1.99.1} (stub)" ;;
      clippy) echo "clippy 0.1.99 (stub)" ;;
      rustfmt) echo "rustfmt 1.8.0 (stub)" ;;
      *) exit 1 ;;
    esac ;;
  *) exit 1 ;;
esac
STUB
chmod +x "$tmp/bin/rustup"
fails=0
# case NAME EXPECT(ok|fail) INSTALL_CALLS STUB_MISSING STUB_INSTALL STUB_VER
case_() {
  local name=$1 expect=$2 want_installs=$3 missing=$4 install=$5 ver=$6 rc got path want_rc
  rm -f "$tmp/calls" "$tmp/installed"; : > "$tmp/calls"
  path="$tmp/bin:$PATH"; [ "$missing" = NO_RUSTUP ] && path="$tmp/empty"
  STUB_DIR=$tmp STUB_MISSING=$missing STUB_INSTALL=$install STUB_VER=$ver PATH="$path" \
    "$BASH" -c ". '$root/scripts/use_rust_1_99.sh' || exit 3; [ \"\${RUSTUP_TOOLCHAIN:-}\" = 1.99 ] || exit 4" > "$tmp/out" 2>&1
  rc=$?
  got=$(grep -c '^toolchain install' "$tmp/calls")
  want_rc=0; [ "$expect" = fail ] && want_rc=3
  leaked=0
  grep -Fq "error: toolchain '1.99' is not installed" "$tmp/out" && leaked=1
  if [ $rc = $want_rc ] && [ "$got" = "$want_installs" ] && [ $leaked = 0 ]; then
    echo "ok: $name"; return
  fi
  echo "FAIL: $name (rc=$rc, expected $expect rc=$want_rc; toolchain install calls $got, expected $want_installs; leaked=$leaked)" >&2
  sed 's/^/    /' "$tmp/out" >&2
  fails=$((fails + 1))
}
# Installed 1.99 with clippy and rustfmt: used offline, no install call (red before the fix: install always ran).
case_ "installed 1.99 used offline"            ok   0 ""        fail 1.99.1
# Each component missing on its own forces the online install (the three checks are independent).
case_ "rustc missing goes online"             ok   1 "rustc"   ok   1.99.1
case_ "clippy missing goes online"            ok   1 "clippy"  ok   1.99.1
case_ "rustfmt missing goes online"           ok   1 "rustfmt" ok   1.99.1
# Missing component and no network: the install fails and the script refuses (no silent fallback).
case_ "clippy missing and offline refuses"    fail 1 "clippy"  fail 1.99.1
# The 1.99-line check still applies on the offline path: an installed channel reporting 1.98 is refused.
case_ "offline path still refuses 1.98"       fail 0 ""        fail 1.98.0
# 1.99.0, the first release of the accepted line, on the offline path (1.99.1 is the first case).
case_ "offline path accepts 1.99.0"           ok   0 ""        fail 1.99.0
# "1.99." needs the dot: 1.990.0 is another minor release and is refused on the offline path.
case_ "offline path refuses 1.990.0"          fail 0 ""        fail 1.990.0
# All three components missing: one install call, then 1.99 is used.
# Kept as documentation of that path (Cassie #46 N2). It is not a unique killer:
# R7 and R15 are also caught by other cases, and the stub's toolchain install
# restores all three components at once, as real rustup does with --component clippy,rustfmt.
case_ "all three missing goes online"         ok   1 "rustc clippy rustfmt" ok 1.99.1
# No rustup at all: refused before any rustup call, no fallback to another compiler.
case_ "no rustup refuses"                     fail 0 NO_RUSTUP fail 1.99.1
if [ $fails -gt 0 ]; then echo "test_use_rust_1_99_offline: FAIL ($fails case(s))" >&2; exit 1; fi
echo "test_use_rust_1_99_offline: ok (10 cases)"
