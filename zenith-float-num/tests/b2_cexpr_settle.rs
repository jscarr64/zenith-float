//! macro_util::complex_settled, the cexpr! Ziv check's settle test (bug D), on the special parts its interval test
//! does not reach: NaN against a value, a zero against a nonzero, infinities. Kills the mut-ziv survivors
//! macro_util.rs 87:29, 89:22, 96:34 (ww/bugD-mutants.md); 86:21 and 94:33 are equivalent and agree on every row.
use zenith_float_num::{
    macro_util::complex_settled, ExactComplex, ExactNum, RoundingMode as R, INF_NEG, INF_POS,
};

fn third(w: usize) -> ExactNum {
    ExactNum::from_u64(1, 64).div(&ExactNum::from_u64(3, 64), w, R::ToEven)
}

fn c(re: ExactNum) -> ExactComplex {
    ExactComplex::new(re, ExactNum::from_u64(0, 64))
}

fn nan() -> ExactNum {
    ExactNum::nan(None)
}

fn t200() -> ExactNum {
    third(200)
}

fn t264() -> ExactNum {
    third(264)
}

fn zero() -> ExactNum {
    ExactNum::from_u64(0, 64)
}

fn inf() -> ExactNum {
    INF_POS
}

fn ninf() -> ExactNum {
    INF_NEG
}

type Mk = fn() -> ExactNum;

#[test]
fn settle_specials() {
    let rows: [(&str, Mk, Mk, bool); 11] = [
        ("value/value", t200, t264, true),
        ("nan/value", nan, t264, false),
        ("value/nan", t200, nan, false),
        ("nan/nan", nan, nan, true),
        ("zero/value", zero, t264, false),
        ("value/zero", t200, zero, false),
        ("inf/inf", inf, inf, true),
        ("-inf/inf", ninf, inf, false),
        ("value/inf", t200, inf, false),
        ("inf/value", inf, t264, false),
        ("zero/zero", zero, zero, true),
    ];
    let mut bad = Vec::new();
    for (name, prev, cur, want) in rows {
        for rm in [R::ToEven, R::Up, R::Down] {
            if complex_settled(&c(prev()), &c(cur()), 64, 264, rm) != want {
                bad.push(format!("{name} {rm:?}"));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}

/// The Ziv cap: 2^15 extra bits; the widening is one word, then doubling, refused just past the cap.
#[test]
fn ziv_cap_and_next_edges() {
    use zenith_float_num::macro_util::{ziv_next, ZIV_CAP};
    use zenith_float_num::Error;
    assert_eq!(ZIV_CAP, 32768);
    let rows = [
        (0, Ok(64)),
        (1, Ok(2)),
        (64, Ok(128)),
        (16384, Ok(32768)),
        (16385, Err(Error::InvalidArgument)),
        (32768, Err(Error::InvalidArgument)),
        (usize::MAX, Err(Error::InvalidArgument)),
    ];
    for (extra, want) in rows {
        assert_eq!(ziv_next(extra), want, "extra={extra}");
    }
}
