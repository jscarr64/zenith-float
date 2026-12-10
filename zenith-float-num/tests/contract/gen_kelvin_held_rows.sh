#!/usr/bin/env bash
# Quadrature (gen_kelvin_held_oracle.py quad, steepest descent, (P, deg 6) vs (2P, deg 8)) for the 53 large-order
# Kelvin cells converted from the pending-ruling pins on Jeff's ruling 2026-12-08 05:24 CT: the 33 rows of
# kelvin_large_nu_rows.tsv and the 20 cells of audit_g1g5 nu_refusals. Output: one header line per cell, then the
# script's `p=.. MODE (ber|ker tuple) (bei|kei tuple)` lines.
set -euo pipefail
PY=${PY:-$HOME/team-env/oracle-2026-10-30/bin/python3}
cd "$(dirname "$0")"
q() { echo "CELL $*"; "$PY" gen_kelvin_held_oracle.py quad "$@"; }
# kelvin_large_nu_rows.tsv: KIND NU_M NU_E X_M X_E P_LIST MODE
q ker 1 40 1 60 64 ToEven
q ker 1 62 1 60 64 ToEven
q ber 1 20 1 19 64 ToEven
q ber 1 20 1 20 1,64,65,128 ToEven
q ber 1 20 1 21 64 ToEven
q ber 1 40 1 30 64 ToEven
q ber 1 40 1 40 64 ToEven
q ber 1 40 1 50 64 ToEven
q ber 1 40 1 59 64 ToEven
q ber -1 40 1 60 64 ToEven
q ber 1 40 1 60 64 ToEven
q ber 1 40 2305843009213693951 0 64 ToEven
q ber 1 40 1 61 64 ToEven
q ber 4611686018427387903 0 1 60 64 ToEven
q ber 1 62 1 60 64 ToEven
# audit_g1g5 nu_refusals: T_old = 0xfaf2329bd5c8356c 2^-2 = 18082571098733950316 2^-2; x = T_old + 4ulp (0x...356d + 4), 2^61, T_old - ulp
for mode in ToEven Down; do
  q ber 1 40 18082571098733950321 -2 64 $mode
  q ber 1 40 1 61 64 $mode
  q ber -3 32 18082571098733950316 -2 64 $mode
  q ber 3 32 18082571098733950316 -2 64 $mode
  q ber 1 40 18082571098733950316 -2 64 $mode
done
