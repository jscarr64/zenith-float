//! Rusty round 5 kill rows (pinned 48b9e498, remapped): struve_h at tiny z and the third weber_tiny_int acceptance
//! condition. Gold: mpmath 1.3.0 at 400 bits of the leading series term (ww/d-kill-gold.py); the next term is
//! smaller by (z/2)^2, far below one ulp. Mutants each row kills (Rusty's line:col at 48b9e498): 1422:37 (row a),
//! 1500:45 '*' and 1657:80 (row b), 1551:49 and 1500:45 '-' (row c), 1436:42 (row d), weber third '&&' (row e).
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

fn mk(m: u64, e: i64) -> ExactNum {
    ExactNum::from_u64(m, 64).ldexp(e, 64, R::ToEven)
}

fn half(n: i64, d: u64) -> ExactNum {
    ExactNum::from_i64(n, 64).div(&ExactNum::from_u64(d, 64), 64, R::ToEven)
}

#[test]
fn struve_h_tiny_z_kill_rows_match_mpmath() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let minpos = ExactNum::min_positive(64);
    let z_a = ExactNum::from_u8(1, 64).ldexp(-2_767_011_611_056_432_742, 64, R::ToEven);
    let mut bad = Vec::new();
    // (row, z, nu, mode, want)
    let rows: [(&str, &ExactNum, ExactNum, R, ExactNum); 8] = [
        (
            "a",
            &z_a,
            half(1, 2),
            R::ToEven,
            mk(14_718_372_293_494_604_904, -4_150_517_416_584_649_178),
        ),
        (
            "a",
            &z_a,
            half(1, 2),
            R::Up,
            mk(14_718_372_293_494_604_905, -4_150_517_416_584_649_178),
        ),
        (
            "b",
            &minpos,
            half(-1, 4),
            R::ToEven,
            mk(11_482_162_858_344_920_857, -3_458_764_513_820_541_039),
        ),
        (
            "b",
            &minpos,
            half(-1, 4),
            R::Up,
            mk(11_482_162_858_344_920_857, -3_458_764_513_820_541_039),
        ),
        ("c", &minpos, half(1, 4), R::ToEven, ExactNum::new(64)),
        ("c", &minpos, half(1, 4), R::Up, ExactNum::min_positive(64)),
        (
            "d",
            &minpos,
            half(-11, 4),
            R::ToEven,
            ExactNum::from_u8(1, 64).div(&ExactNum::new(64), 64, R::ToEven),
        ),
        (
            "d",
            &minpos,
            half(-11, 4),
            R::Up,
            ExactNum::from_u8(1, 64).div(&ExactNum::new(64), 64, R::ToEven),
        ),
    ];
    for (row, z, nu, rm, want) in rows.iter() {
        let got = z.struve_h(nu, 64, *rm, &mut cc);
        let same = if want.is_inf() {
            got.is_inf() && got.is_negative() == want.is_negative()
        } else {
            !got.is_nan() && got.compare(want) == Some(0) && got.is_negative() == want.is_negative()
        };
        if !same {
            bad.push(format!("row {row} {rm:?}: got {got:?} want {want:?}"));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn weber_e_2_third_acceptance_kill_row_matches_mpmath() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let hex = "12D97C7F3321D235054C15BC473674E88E4AD08DE10E5DDE7C095130628391B617D00AAAFADF";
    let sixteen = ExactNum::from_u8(16, 64);
    let mut acc = ExactNum::new(512);
    for c in hex.chars() {
        let d = ExactNum::from_u32(c.to_digit(16).unwrap_or(0), 64);
        acc = acc.mul(&sixteen, 512, R::ToEven).add(&d, 512, R::ToEven);
    }
    let z = acc.ldexp(-(1i64 << 40) - 335, 512, R::ToEven);
    let got = z.weber_e(&ExactNum::from_u8(2, 64), 64, R::ToEven, &mut cc);
    let want = mk(9_223_372_036_854_775_809, -1_099_511_627_876);
    assert_eq!(got.compare(&want), Some(0), "{got:?}");
}
