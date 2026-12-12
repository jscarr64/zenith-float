//! B2 (Cassie zf63 mut-core): two mutants of ball.rs that the partial suite missed.
//! ball.rs:45 (|| -> && in Ball::rounding_ulp): a NaN or infinite midpoint adds no rounding ulp to the radius.

use zenith_float_num::{Ball, ExactNum, RoundingMode, INF_POS, NAN};

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::ToOdd,
    RoundingMode::None,
];

#[test]
fn a_nan_or_infinite_midpoint_adds_no_rounding_ulp() {
    for p in [1, 64, 65, 128] {
        for rm in MODES {
            for nan in [true, false] {
                let special = if nan { NAN } else { INF_POS };
                let a = Ball::new(special, ExactNum::from_word(0, 64));
                let b = Ball::new(ExactNum::from_word(1, 64), ExactNum::from_word(0, 64));
                let s = a.add(&b, p, rm);
                assert!(
                    s.rad().is_zero(),
                    "p={p} {rm:?} nan={nan}: rad {:?}",
                    s.rad()
                );
            }
        }
    }
}
