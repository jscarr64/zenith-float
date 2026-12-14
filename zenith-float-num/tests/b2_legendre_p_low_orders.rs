//! legendre_p at the low orders: P_0 = 1, P_1(x) = x rounded to p, P_2(1/2) = -1/8 (exact closed forms). P_1 used to
//! return a clone of x from its own branch; it now comes out of the three-term recurrence with zero steps (pm1 = x),
//! so these rows pin it: x = 1 - 2^-64 (64 bits) at p = 1 rounds to 1 (ToEven, Up) or 1/2 (Down), both signs, and is
//! exact at p = 64 and 128.
use zenith_float_num::{ExactNum, RoundingMode as R};

fn dy(m: u64, e: i64, neg: bool) -> ExactNum {
    let v = ExactNum::from_u64(m, 64).ldexp(e, 64, R::ToEven);
    if neg {
        -v
    } else {
        v
    }
}

#[test]
fn low_orders_match_closed_forms() {
    let x = |neg| dy(u64::MAX, -64, neg);
    // (n, x, p, rm, want)
    let rows: Vec<(u32, ExactNum, usize, R, ExactNum)> = vec![
        (1, x(false), 1, R::ToEven, dy(1, 0, false)),
        (1, x(false), 1, R::Up, dy(1, 0, false)),
        (1, x(false), 1, R::Down, dy(1, -1, false)),
        (1, x(true), 1, R::ToEven, dy(1, 0, true)),
        (1, x(true), 1, R::Up, dy(1, -1, true)),
        (1, x(true), 1, R::Down, dy(1, 0, true)),
        (1, x(false), 64, R::Down, x(false)),
        (1, x(true), 64, R::Up, x(true)),
        (1, x(false), 128, R::ToEven, x(false)),
        (1, x(true), 128, R::ToEven, x(true)),
        (1, dy(3, 0, true), 64, R::ToEven, dy(3, 0, true)),
        (0, x(true), 1, R::ToEven, dy(1, 0, false)),
        (0, x(false), 128, R::Down, dy(1, 0, false)),
        (2, dy(1, -1, false), 64, R::ToEven, dy(1, -3, true)),
        (2, dy(1, -1, true), 1, R::Up, dy(1, -3, true)),
    ];
    let mut bad = Vec::new();
    for (n, x, p, rm, want) in rows {
        let v = x.legendre_p(n, p, rm);
        if v.compare(&want) != Some(0) {
            bad.push(format!("n={n} x={x:?} p={p} {rm:?}: got {v:?}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
