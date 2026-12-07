//! R4 (pending Cassie's per-row check of `R4-cases.md`; red until R4 is implemented): the finite parts of
//! `Pi(n | 1 +- 0i)` along the real axis from the left (rows 5b, 5c), against the mpmath golden
//! (`tests/contract/cruling_golden.tsv`, rows `r4-*`) rounded by MPFR, every mode; the infinite part's sign too.

use crate::mpfr::audit_cruling_common::{self as cm, Res};
use zenith_float_num::Consts;

/// Rows 5b (`n = N +- 0i`, `N > 1`: `(-Inf, +-sqrt(N) pi / (2 (N - 1)))`) and 5c (`n = 1 +- i`:
/// `(Re c(n), +-Inf)`).
#[test]
fn r4_pi_complete_at_m_one_finite_parts_against_mpfr() -> Res<()> {
    let mut cc = Consts::new()?;
    let rows = cm::rows("r4")?;
    assert!(rows.len() >= 20, "golden r4 rows: {}", rows.len());
    for r in &rows {
        for rm in cm::MODES {
            let got = cm::eval(r, rm, &mut cc)?;
            cm::check_row(r, &got, rm)?;
            let other = if r.part == "re" { got.im() } else { got.re() };
            assert!(
                other.is_inf(),
                "{} p={} {rm:?}: the other part must be infinite, got {got:?}",
                r.id,
                r.p
            );
            let n = r.args.first().ok_or("no n")?;
            let want_neg = if r.part == "re" { n.im().is_negative() } else { true };
            assert_eq!(
                other.is_negative(),
                want_neg,
                "{} p={} {rm:?}: sign of the infinite part, got {got:?}",
                r.id,
                r.p
            );
        }
    }
    Ok(())
}
