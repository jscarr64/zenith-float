//! Ball Clebsch-Gordan / Wigner 3j/6j rows (`src/wigner.rs`): enclosure
//! containment against the exact kernel's directed roundings, selection
//! zeros, domain/resource errors under both policies, and the precision
//! ceiling. Values are pinned limb-exactly on the exact side in
//! `specials_oracle` (wigner rows).
//! COVERS: Ball::wigner_3j, Ball::clebsch_gordan, Ball::wigner_6j

use zenith_float_bound::ball::Ball;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::{ExactNum, RoundingMode};

const PREC: usize = 128;

fn contains(ball: &Ball, lo: ExactNum, hi: ExactNum) -> bool {
    // lo - mid >= -rad and hi - mid <= rad, decided with exact differences
    // at a wide precision (the radius as an ExactNum is exact at 64 bits).
    let rad = match ball.rad().to_exact_num() {
        Ok(r) => r,
        Err(_) => return false,
    };
    let wide = PREC + 128;
    let below = lo.sub(ball.mid(), wide, RoundingMode::Down);
    let above = hi.sub(ball.mid(), wide, RoundingMode::Up);
    below.compare(&rad.neg_ref()).is_some_and(|c| c >= 0)
        && above.compare(&rad).is_some_and(|c| c <= 0)
}

#[test]
fn wigner_enclosure_rows() -> Result<(), Box<dyn std::error::Error>> {
    for policy in [DomainPolicy::Strict, DomainPolicy::Clip] {
        let b = Ball::wigner_6j([2, 2, 2, 2, 2, 2], PREC, &policy)?;
        let lo = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], PREC, RoundingMode::Down);
        let hi = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], PREC, RoundingMode::Up);
        assert!(contains(&b, lo, hi));
        assert!(!b.rad().is_zero());
        let cg = Ball::clebsch_gordan([2, 2, 4], [2, 0, 2], PREC, &policy)?;
        let lo = ExactNum::clebsch_gordan([2, 2, 4], [2, 0, 2], PREC, RoundingMode::Down);
        let hi = ExactNum::clebsch_gordan([2, 2, 4], [2, 0, 2], PREC, RoundingMode::Up);
        assert!(contains(&cg, lo, hi));
        let t = Ball::wigner_3j([2, 2, 0], [0, 0, 0], PREC, &policy)?;
        let lo = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], PREC, RoundingMode::Down);
        let hi = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], PREC, RoundingMode::Up);
        assert!(contains(&t, lo, hi));
        // Selection-rule zeros are exact zero balls.
        let z = Ball::wigner_3j([2, 2, 6], [0, 0, 0], PREC, &policy)?;
        assert!(z.is_exact() && z.mid().is_zero());
        let z = Ball::clebsch_gordan([2, 2, 4], [2, 0, 0], PREC, &policy)?;
        assert!(z.is_exact() && z.mid().is_zero());
        let z = Ball::wigner_6j([1, 1, 1, 1, 1, 1], PREC, &policy)?;
        assert!(z.is_exact() && z.mid().is_zero());
        // Exact values enclose exactly.
        let one = Ball::wigner_6j([0, 0, 0, 0, 0, 0], PREC, &policy)?;
        assert!(one.is_exact());
    }
    Ok(())
}

#[test]
fn wigner_error_rows() {
    for policy in [DomainPolicy::Strict, DomainPolicy::Clip] {
        assert!(matches!(
            Ball::wigner_3j([-2, 2, 0], [0, 0, 0], PREC, &policy),
            Err(BoundError::Domain { .. })
        ));
        assert!(matches!(
            Ball::clebsch_gordan([2, 2, 4], [1, 1, 2], PREC, &policy),
            Err(BoundError::Domain { .. })
        ));
        assert!(matches!(
            Ball::wigner_6j([2, 2, 2, 2, 2, -2], PREC, &policy),
            Err(BoundError::Domain { .. })
        ));
        assert!(matches!(
            Ball::wigner_3j([20000, 20000, 0], [0, 0, 0], PREC, &policy),
            Err(BoundError::Resource { .. })
        ));
        assert!(matches!(
            Ball::wigner_6j([20000, 20000, 0, 20000, 20000, 0], PREC, &policy),
            Err(BoundError::Resource { .. })
        ));
        // Precision is checked first.
        assert!(matches!(
            Ball::wigner_3j([-2, 2, 0], [0, 0, 0], 0, &policy),
            Err(BoundError::InvalidArgument { .. })
        ));
        assert!(matches!(
            Ball::wigner_6j([2, 2, 2, 2, 2, 2], MAX_PRECISION + 1, &policy),
            Err(BoundError::InvalidArgument { .. })
        ));
    }
}
