# HOLD index

The one index of held code in zenith-float (Jeff, 2026-11-10 15:36, HOLD method). Held code was folded in from the
bound-layer history but is not live: each held Rust file begins with a `// HOLD <id>:` line and every original line
follows commented out with a leading `// `. No `mod` line, `#[path]` or Cargo target names a held file (its
`mod` line stays in place, commented as `// HOLD <id>: ...`), so held code is not compiled, and held tests do
not run. Held code and held tests are never counted as passing or as ported. `tools/fold_pr1_selftest.sh` rows HOLD
and HOLDIDX check this index against the headers both ways.

Rules (Jeff, 2026-11-10 15:37 addendum): before writing code, check this file first; if a held block fits the work,
take it live, with its tests, instead of writing new code. When zenith-float 2.0 is 100% finished, every block still
held is deleted, and this file with it; that closing step is the LAST item of RELEASE-2.0-CHECKLIST.md (6.16).

To take a block live: uncomment the file whole (drop the two header lines and the leading `// `), restore its
`mod` line, and run the crate tests. To delete one: remove its files, its `mod` line and its row here, in one commit.

Data that belongs to a held slice stays where it was and is listed in the last column: goldens under
`zenith-float-bound/tests/goldens/slices/<slice>/`, mutants entries in `zenith-float-bound/tools/mutants/{manifest,floor}.d/<slice>.txt`
and test floors in `zenith-float-bound/tools/test_floor.d/<slice>.txt`. It is data, not code. Since the H10 wiring
(2026-12-25) the zf gate enforces the bound test floors (`bound-debug`/`bound-release`/`bound-floor`) and the bound
mutant floors (`bound-mutants`) for the live slices; a held slice's share stays 0 until it is taken live (H07 GLS
is 0 pending Jeff's statistics ruling, so the gate does not require GLS). Its CONTRACT text in
`zenith-float-bound/docs/` is unchanged.

H11 (`CBall::mul` / `CBall::div`, 16.CB.4 / 16.CB.7) was taken live: the ops are in the public API,
the gold_eval arms are restored, and `tests/harness/slice_cball/held_mul_div_reds.rs` runs green.
Parts are reused via the public mid/rad constructors because `Ball` binary ops still take the first
operand by value (O9/R9 not landed on Ball). The filename is kept. Since paul/t2-cball-mul-div (2026-11-22) the two ops are the Arb
`acb_mul` / `acb_div` port (CONTRACT 16.CB.4 / 16.CB.7).

| id | path(s) | origin | why held | decides use or delete | held data |
|----|---------|--------|----------|-----------------------|-----------|
| H07 | `zenith-float-bound/src/gls.rs`, `zenith-float-bound/tests/harness/slice_gls.rs` | zb 4f25b9a (LA API skeleton, via rusty/zb-la3-qr b3c68b62), merged at 0d769b3 | LA4 signature only: gls() returns Resource "not_implemented"; harness rows are gold-shape checks | An LA4 implementation (needs LA1) with Jeff keeping LA4 in 2.0; else delete | goldens slices/gls; manifest/floor/test_floor gls.txt |
| H10 | `tools/held/full_gate_bound_steps.txt` | fold plan M-08 (Paul order 5, 2026-11-10) | Partially wired 2026-12-25: `bound-scans` (grepq, pubfn coverage, LA4 red markers, mutant patches apply), `bound-debug`/`bound-release`/`bound-floor` (bound test floors) and `bound-mutants` (whole manifest, per-slice killed floors) are live `run` lines in `tools/full_gate.sh` and in `tools/test_full_gate_64bit_only.sh` WANT; mutate.sh fold layout verified live (mutant 600-PRECNOCHECK KILLED). Still held: bound-layer-scan as a stage (counts clone 1 / hidden-copy 8 against 0 baselines and 44 flagged added lines since the import; the scanner itself now reads fold-layout paths), digests, goldens-regen, tightness, gate-selftest and the other bound-gate steps listed in the block; mutant slices cholesky/eigen/elementary/gls/hypergeom/quadrature/zf_special have no mutants yet (0 floor share) | Clear the remaining blockers in the block (bound-layer-scan counts need code changes or a Jeff baseline ruling; digests/goldens-regen need their oracle/heavy inputs stated), wire each as a `run` line and update WANT, then delete this row and file; else delete the remaining steps | none (the live bound floors and mutants are enforced by the gate steps above) |
