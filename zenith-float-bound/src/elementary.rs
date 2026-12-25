//! Slice S3: Elementary functions on `Ball` (CONTRACT 16.S3.1 to 16.S3.3): `ln` first, then the exp/log,
//! trigonometric, hyperbolic and binary (`atan2`, `pow`) families in later commits of this slice.
//!
//! Owner: slice S3. Only that slice edits this file.
//! Every enclosure is built from a certified interval `[L, H]` for the image of the (clipped) input ball:
//! a monotone function is evaluated at the outward-rounded endpoints with directed rounding (`Down` for
//! the lower end, `Up` for the upper end) through the zenith-float-num kernel, whose elementary
//! operations are correctly rounded in every rounding mode (Ziv retry; each kernel documents
//! `Accuracy: correctly-rounded`), so `f_down(lo) <= f(lo)` and `f(hi) <= f_up(hi)` hold exactly.
//! The result is `round((L + H) / 2, prec) +- max(H - mid, mid - L)` rounded outward, as in slice S4b.
//! No heuristic radius is used anywhere. Contract text: `docs/CONTRACT.md` section "Slice S3";
//! harness rows: `tests/harness/slice_elementary.rs`; goldens: `tests/goldens/slices/elementary/`;
//! mutants: `tools/mutants/manifest.d/elementary.txt`.

use core::cmp::Ordering;

use zenith_float_num::working_width::WorkingWidth;
use zenith_float_num::{Consts, ExactNum, RoundingMode, EXPONENT_MIN};

use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Every Ball midpoint rounds to nearest, ties to even (CONTRACT 15.1, O19).
const MID_RM: RoundingMode = RoundingMode::ToEven;
/// Guard bits of the working precision over `prec` (16.S3.2). The kernel evaluations run at
/// `prec + GUARD_BITS`; zenith-float-num has no working-width elementary forms, so a working width
/// above `MAX_PRECISION` is an honest `Resource`, never a capped or wrong value (16.S3.2).
const GUARD_BITS: Precision = 64;
/// Endpoints `m +- r` are computed exactly when the exponents of `m` and `r` differ by at most this;
/// otherwise they are rounded outward at `prec + 2 * GUARD_BITS` bits (as in slice S4b).
const EXACT_GAP: i64 = 1 << 16;
/// `0.1b` as a `Mag`/`from_mag_parts` mantissa.
const TOP: u64 = 0x8000_0000_0000_0000;

/// The monotone kernels of this slice, evaluated with directed rounding at the working precision.
#[derive(Debug, PartialEq, Eq)]
enum Kernel {
    Exp,
    Expm1,
    Ln,
    Log1p,
    Log2,
    Log10,
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
    Sinh,
    Cosh,
    Tanh,
    Asinh,
    Acosh,
    Atanh,
}

impl Kernel {
    fn eval(&self, x: &ExactNum, wp: Precision, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
        match self {
            Kernel::Exp => x.exp(wp, rm, cc),
            Kernel::Expm1 => x.expm1(wp, rm, cc),
            Kernel::Ln => x.ln(wp, rm, cc),
            Kernel::Log1p => x.log1p(wp, rm, cc),
            Kernel::Log2 => x.log2(wp, rm, cc),
            Kernel::Log10 => x.log10(wp, rm, cc),
            Kernel::Sin => x.sin(wp, rm, cc),
            Kernel::Cos => x.cos(wp, rm, cc),
            Kernel::Tan => x.tan(wp, rm, cc),
            Kernel::Asin => x.asin(wp, rm, cc),
            Kernel::Acos => x.acos(wp, rm, cc),
            Kernel::Atan => x.atan(wp, rm, cc),
            Kernel::Sinh => x.sinh(wp, rm, cc),
            Kernel::Cosh => x.cosh(wp, rm, cc),
            Kernel::Tanh => x.tanh(wp, rm, cc),
            Kernel::Asinh => x.asinh(wp, rm, cc),
            Kernel::Acosh => x.acosh(wp, rm, cc),
            Kernel::Atanh => x.atanh(wp, rm, cc),
        }
    }
}

/// The domain of a monotone function in this slice (CONTRACT 10.2b).
#[derive(Debug, PartialEq, Eq)]
enum DomainKind {
    /// No restriction (`exp`, `expm1`): no `DomainPolicy` parameter (16.S3.1).
    All,
    /// `(0, inf)` (`ln`, `log2`, `log10`).
    PosOpen,
    /// `(-1, inf)` (`log1p`).
    GtMinusOne,
    /// `[-1, 1]` (`asin`, `acos`).
    ClosedUnit,
    /// `[1, inf)` (`acosh`).
    GeOne,
    /// `(-1, 1)` (`atanh`).
    OpenUnit,
}

/// Whether a monotone kernel increases or decreases on its domain.
#[derive(Debug, PartialEq, Eq)]
enum Direction {
    Increasing,
    Decreasing,
}

impl Ball {
    /// Natural logarithm of the ball, domain `(0, inf)` (CONTRACT 10.2b, 16.S3.3). `Strict` returns
    /// `Domain` when any point of the ball is `<= 0`; `Clip` returns `Domain` when the ball misses
    /// `(0, inf)` and the all-reals ball when it reaches `0` (the image is unbounded below, 10.2a).
    /// `ln(1 +- 0)` is exactly `0 +- 0` at every valid `prec`, including `MAX_PRECISION`.
    ///
    /// # Errors
    /// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first);
    /// `Domain` per `policy`; `Resource` when the working precision `prec + 64` exceeds
    /// `MAX_PRECISION` and no exact value applies (16.S3.2).
    pub fn ln(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::ln",
                kernel: Kernel::Ln,
                direction: Direction::Increasing,
                kind: DomainKind::PosOpen,
                special: Some((1, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }

    /// Base-2 logarithm of the ball, domain `(0, inf)`; domain rules and errors as [`Ball::ln`].
    /// `log2(1 +- 0)` is exactly `0 +- 0`.
    pub fn log2(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::log2",
                kernel: Kernel::Log2,
                direction: Direction::Increasing,
                kind: DomainKind::PosOpen,
                special: Some((1, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }

    /// Base-10 logarithm of the ball, domain `(0, inf)`; domain rules and errors as [`Ball::ln`].
    /// `log10(1 +- 0)` is exactly `0 +- 0`.
    pub fn log10(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::log10",
                kernel: Kernel::Log10,
                direction: Direction::Increasing,
                kind: DomainKind::PosOpen,
                special: Some((1, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }

    /// `ln(1 + x)` on the ball, domain `(-1, inf)` (CONTRACT 10.2b, 16.S3.3). `Strict` returns
    /// `Domain` when any point of the ball is `<= -1`; `Clip` returns `Domain` when the ball misses
    /// `(-1, inf)` and the all-reals ball when it reaches `-1` (unbounded below, 10.2a).
    /// `log1p(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::ln`].
    pub fn log1p(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::log1p",
                kernel: Kernel::Log1p,
                direction: Direction::Increasing,
                kind: DomainKind::GtMinusOne,
                special: Some((0, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }

    /// Exponential of the ball (CONTRACT 16.S3.3); no domain restriction, so no `DomainPolicy`
    /// (16.S3.1). An all-reals input, an unbounded radius, or an image past zenith-float's exponent
    /// range is the all-reals ball (10.4). `exp(0 +- 0)` is exactly `1 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Resource` at the ceiling (16.S3.2).
    pub fn exp(&self, prec: Precision) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::exp",
                kernel: Kernel::Exp,
                direction: Direction::Increasing,
                kind: DomainKind::All,
                special: Some((0, 1)),
                hull: None,
            },
            self,
            prec,
            None,
        )
    }

    /// `exp(x) - 1` on the ball; no domain restriction, so no `DomainPolicy` (16.S3.1). Overflow
    /// and unbounded inputs are the all-reals ball (10.4). `expm1(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::exp`].
    pub fn expm1(&self, prec: Precision) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::expm1",
                kernel: Kernel::Expm1,
                direction: Direction::Increasing,
                kind: DomainKind::All,
                special: Some((0, 0)),
                hull: None,
            },
            self,
            prec,
            None,
        )
    }
    /// Sine of the ball (CONTRACT 16.S3.4); no domain restriction, so no `DomainPolicy` (16.S3.1).
    /// The enclosure is endpoint evaluation plus the exact extremum `+-1` when a critical point
    /// lies inside, decided by the sign of `cos` at the endpoints; an interval at least `2 pi` wide
    /// (or an unbounded radius) is exactly `[-1, 1]`. `sin(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Resource` at the ceiling (16.S3.2), except the exact
    /// `[-1, 1]` hull and `sin(0)`, which return at every valid `prec`.
    pub fn sin(&self, prec: Precision) -> BoundResult<Ball> {
        trig("Ball::sin", true, self, prec)
    }

    /// Cosine of the ball (CONTRACT 16.S3.4); enclosure as [`Ball::sin`] with the roles of `sin`
    /// and `cos` exchanged. `cos(0 +- 0)` is exactly `1 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::sin`].
    pub fn cos(&self, prec: Precision) -> BoundResult<Ball> {
        trig("Ball::cos", false, self, prec)
    }

    /// Tangent of the ball, domain excluding `pi/2 + k pi` (CONTRACT 10.2d, 16.S3.4). A pole inside
    /// the ball is decided by the sign of `cos` at the endpoints (an interval at least `pi` wide
    /// always contains a pole): `Strict` returns `Domain`, `Clip` the all-reals ball. When the sign
    /// cannot be decided within the sign-precision cap, "cannot exclude" counts as "contains"
    /// (10.2d). `tan(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Domain` per `policy`; `Resource` at the ceiling when no
    /// pole is present (16.S3.2).
    pub fn tan(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::tan";
        check_prec(OP, prec)?;
        if self.rad().is_zero() && cmp(self.mid(), &num(0)) == Some(Ordering::Equal) {
            return Ball::exact(num(0), prec);
        }
        let strict = is_strict(policy);
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, strict);
        };
        let mut cc = consts(OP)?;
        if pole_inside(&lo, &hi, &mut cc) {
            return unbounded(OP, prec, strict);
        }
        let wp = working_prec(OP, prec)?;
        let l = Kernel::Tan.eval(&lo, wp, RoundingMode::Down, &mut cc);
        let h = Kernel::Tan.eval(&hi, wp, RoundingMode::Up, &mut cc);
        result_interval(OP, &l, &h, prec)
    }

    /// Inverse sine of the ball, closed domain `[-1, 1]` (CONTRACT 10.2b, 16.S3.4). `Strict`
    /// returns `Domain` when any point lies outside `[-1, 1]` (an exact touch is inside); `Clip`
    /// encloses over the intersection and returns `Domain` only when it is empty.
    /// `asin(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::ln`].
    pub fn asin(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::asin",
                kernel: Kernel::Asin,
                direction: Direction::Increasing,
                kind: DomainKind::ClosedUnit,
                special: Some((0, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }

    /// Inverse cosine of the ball, closed domain `[-1, 1]`, decreasing; domain rules and errors as
    /// [`Ball::asin`]. `acos(1 +- 0)` is exactly `0 +- 0`.
    pub fn acos(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::acos",
                kernel: Kernel::Acos,
                direction: Direction::Decreasing,
                kind: DomainKind::ClosedUnit,
                special: Some((1, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }

    /// Inverse tangent of the ball (CONTRACT 16.S3.4); no domain restriction, so no `DomainPolicy`.
    /// An unbounded radius is the hull `[-pi/2, pi/2]`. `atan(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Resource` at the ceiling (16.S3.2), except the exact
    /// hull and `atan(0)`.
    pub fn atan(&self, prec: Precision) -> BoundResult<Ball> {
        const OP: &str = "Ball::atan";
        check_prec(OP, prec)?;
        if self.rad().is_zero() && cmp(self.mid(), &num(0)) == Some(Ordering::Equal) {
            return Ball::exact(num(0), prec);
        }
        match endpoints(OP, self, prec)? {
            None => {
                let mut cc = consts(OP)?;
                let p = prec
                    .checked_add(GUARD_BITS)
                    .map_or(MAX_PRECISION, |w| w.min(MAX_PRECISION));
                let half_pi_up = cc.pi(p, RoundingMode::Up).ldexp_w(-1, p, RoundingMode::Up);
                let l = num(0).sub_full_prec(&half_pi_up);
                result_interval(OP, &l, &half_pi_up, prec)
            }
            Some(_) => monotone(
                &Spec {
                    op: OP,
                    kernel: Kernel::Atan,
                    direction: Direction::Increasing,
                    kind: DomainKind::All,
                    special: Some((0, 0)),
                    hull: None,
                },
                self,
                prec,
                None,
            ),
        }
    }
    /// Hyperbolic sine of the ball (CONTRACT 16.S3.5); no domain restriction, so no `DomainPolicy`.
    /// Overflow and unbounded inputs are the all-reals ball (10.4). `sinh(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Resource` at the ceiling (16.S3.2).
    pub fn sinh(&self, prec: Precision) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::sinh",
                kernel: Kernel::Sinh,
                direction: Direction::Increasing,
                kind: DomainKind::All,
                special: Some((0, 0)),
                hull: None,
            },
            self,
            prec,
            None,
        )
    }

    /// Hyperbolic cosine of the ball (CONTRACT 16.S3.5); no domain restriction, so no
    /// `DomainPolicy`. Even and increasing in `|x|`: the lower end is `1` when the ball contains
    /// `0`, else `cosh` of the endpoint nearer `0`; the upper end is `cosh` of the farther
    /// endpoint. Overflow is the all-reals ball (10.4). `cosh(0 +- 0)` is exactly `1 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::sinh`].
    pub fn cosh(&self, prec: Precision) -> BoundResult<Ball> {
        const OP: &str = "Ball::cosh";
        check_prec(OP, prec)?;
        if self.rad().is_zero() && cmp(self.mid(), &num(0)) == Some(Ordering::Equal) {
            return Ball::exact(num(1), prec);
        }
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return Ball::all_reals(prec);
        };
        let wp = working_prec(OP, prec)?;
        let mut cc = consts(OP)?;
        let (lo_sign, hi_sign) = endpoint_signs(self, 0);
        let l = if lo_sign != Ordering::Greater && hi_sign != Ordering::Less {
            num(1)
        } else if hi_sign == Ordering::Less {
            Kernel::Cosh.eval(&hi, wp, RoundingMode::Down, &mut cc)
        } else {
            Kernel::Cosh.eval(&lo, wp, RoundingMode::Down, &mut cc)
        };
        let far = if lo.abs_cmp(&hi).is_some_and(|s| s > 0) {
            &lo
        } else {
            &hi
        };
        let h = Kernel::Cosh.eval(far, wp, RoundingMode::Up, &mut cc);
        result_interval(OP, &l, &h, prec)
    }

    /// Hyperbolic tangent of the ball (CONTRACT 16.S3.5); no domain restriction, so no
    /// `DomainPolicy`. An unbounded radius is the hull `[-1, 1]`. `tanh(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::sinh`], except the exact hull returns at `MAX_PRECISION`.
    pub fn tanh(&self, prec: Precision) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::tanh",
                kernel: Kernel::Tanh,
                direction: Direction::Increasing,
                kind: DomainKind::All,
                special: Some((0, 0)),
                hull: Some((-1, 1)),
            },
            self,
            prec,
            None,
        )
    }

    /// Inverse hyperbolic sine of the ball (CONTRACT 16.S3.5); no domain restriction, so no
    /// `DomainPolicy`. `asinh(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::sinh`].
    pub fn asinh(&self, prec: Precision) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::asinh",
                kernel: Kernel::Asinh,
                direction: Direction::Increasing,
                kind: DomainKind::All,
                special: Some((0, 0)),
                hull: None,
            },
            self,
            prec,
            None,
        )
    }

    /// Inverse hyperbolic cosine of the ball, closed domain `[1, inf)` (CONTRACT 10.2b, 16.S3.5).
    /// `Strict` returns `Domain` when any point is below `1` (an exact touch is inside); `Clip`
    /// encloses over the intersection and returns `Domain` only when it is empty.
    /// `acosh(1 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::ln`].
    pub fn acosh(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::acosh",
                kernel: Kernel::Acosh,
                direction: Direction::Increasing,
                kind: DomainKind::GeOne,
                special: Some((1, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }

    /// Inverse hyperbolic tangent of the ball, open domain `(-1, 1)` (CONTRACT 10.2b, 16.S3.5).
    /// A ball missing `(-1, 1)` is `Domain` under both policies; a ball reaching `+-1` is `Domain`
    /// under `Strict` and all reals under `Clip` (unbounded, 10.2a). `atanh(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::ln`].
    pub fn atanh(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            &Spec {
                op: "Ball::atanh",
                kernel: Kernel::Atanh,
                direction: Direction::Increasing,
                kind: DomainKind::OpenUnit,
                special: Some((0, 0)),
                hull: None,
            },
            self,
            prec,
            Some(policy),
        )
    }
    /// Two-argument arctangent `atan2(self, other)` (self is `y`, other is `x`), principal value in
    /// `[-pi, pi]` (CONTRACT 16.S3.6). The domain excludes the origin: `Strict` returns `Domain`
    /// when the rectangle contains it; `Clip` encloses over the rectangle minus the origin. The
    /// enclosure is the hull of the corner values (the angular extrema of a rectangle not wrapping
    /// the branch cut are attained at corners), except when the rectangle reaches the negative
    /// `x`-axis from below, where the image wraps and the hull is exactly `[-pi, pi]`; an unbounded
    /// radius gives the corresponding half-plane hull. `atan2(0 +- 0, x)` with `x > 0` exact is
    /// exactly `0 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Domain` per `policy`; `Resource` at the ceiling when
    /// corner evaluation is needed (16.S3.2); exact hulls return at `MAX_PRECISION`.
    pub fn atan2(&self, other: &Ball, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::atan2";
        check_prec(OP, prec)?;
        if self.rad().is_zero()
            && cmp(self.mid(), &num(0)) == Some(Ordering::Equal)
            && other.rad().is_zero()
            && cmp(other.mid(), &num(0)) == Some(Ordering::Greater)
        {
            return Ball::exact(num(0), prec);
        }
        let strict = is_strict(policy);
        let (y_lo_sign, y_hi_sign) = endpoint_signs(self, 0);
        let (x_lo_sign, x_hi_sign) = endpoint_signs(other, 0);
        let origin_in = y_lo_sign != Ordering::Greater
            && y_hi_sign != Ordering::Less
            && x_lo_sign != Ordering::Greater
            && x_hi_sign != Ordering::Less;
        if strict && origin_in {
            return Err(domain(OP, "the rectangle contains the origin"));
        }
        let y_ends = endpoints(OP, self, prec)?;
        let x_ends = endpoints(OP, other, prec)?;
        let (Some((y_lo, y_hi)), Some((x_lo, x_hi))) = (y_ends, x_ends) else {
            // Unbounded rectangle: the half-plane hull its sign ranges prove.
            let (l, h) = if x_lo_sign == Ordering::Greater {
                (-1, 1) // [-pi/2, pi/2], in half-pi units below
            } else if y_lo_sign == Ordering::Greater {
                (0, 2) // [0, pi]
            } else if y_hi_sign == Ordering::Less {
                (-2, 0) // [-pi, 0]
            } else {
                (-2, 2) // [-pi, pi]
            };
            return pi_hull(OP, prec, l, h);
        };
        if y_lo_sign == Ordering::Less && y_hi_sign != Ordering::Less && x_lo_sign == Ordering::Less
        {
            // Reaches the negative x-axis from below: the image wraps around +-pi.
            return pi_hull(OP, prec, -2, 2);
        }
        let wp = working_prec(OP, prec)?;
        let mut cc = consts(OP)?;
        let mut l: Option<ExactNum> = None;
        let mut h: Option<ExactNum> = None;
        for y in [&y_lo, &y_hi] {
            for x in [&x_lo, &x_hi] {
                if y.is_zero() && x.is_zero() {
                    continue; // the excluded origin corner (Clip)
                }
                let down = y.atan2(x, wp, RoundingMode::Down, &mut cc);
                let up = y.atan2(x, wp, RoundingMode::Up, &mut cc);
                l = Some(match l {
                    None => down,
                    Some(v) => min_num(v, down),
                });
                h = Some(match h {
                    None => up,
                    Some(v) => max_num(v, up),
                });
            }
        }
        match (l, h) {
            (Some(l), Some(h)) => result_interval(OP, &l, &h, prec),
            _ => Err(domain(OP, "the rectangle is the origin")),
        }
    }

    /// Real power `self ^ other` (CONTRACT 10.2b, 10.2e, 16.S3.6). An exact zero exponent gives
    /// exactly `1` for every base (10.2e), an exact base `1` gives exactly `1`, and an exact integer
    /// exponent goes through `powi` (so negative bases are defined there; a negative integer
    /// exponent with a base containing `0` is `Domain` under `Strict`, all reals under `Clip`).
    /// Otherwise the base must be positive: a base reaching `0` or below is `Domain` under
    /// `Strict`; under `Clip` it is `Domain` when the base misses `[0, inf)`, all reals when the
    /// exponent can be negative, and otherwise the hull `[0, max(1, hi^y ends)]` including the
    /// whole limit range at `(0, 0)` (10.2e). A positive base encloses by directed corner
    /// evaluation (the extrema of `exp(y ln x)` over the rectangle are at its corners); overflow
    /// is the all-reals ball (10.4).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Domain` per `policy`; `Resource` at the ceiling on the
    /// real-exponent path (16.S3.2) and for an exact integer exponent beyond `i64` with a
    /// non-positive base.
    pub fn pow(&self, other: &Ball, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::pow";
        check_prec(OP, prec)?;
        let strict = is_strict(policy);
        if other.rad().is_zero() && cmp(other.mid(), &num(0)) == Some(Ordering::Equal) {
            return Ball::exact(num(1), prec);
        }
        if self.rad().is_zero() && cmp(self.mid(), &num(1)) == Some(Ordering::Equal) {
            return Ball::exact(num(1), prec);
        }
        let (base_lo_sign, base_hi_sign) = endpoint_signs(self, 0);
        if other.rad().is_zero() && other.mid().is_int() {
            match other.mid().to_i64(RoundingMode::ToZero) {
                Ok(n) if n >= 0 => {
                    let e = u64::try_from(n).map_err(|_| resource(OP, "integer exponent"))?;
                    return self.powi(e, prec);
                }
                Ok(n) => {
                    if base_lo_sign != Ordering::Greater && base_hi_sign != Ordering::Less {
                        return unbounded(OP, prec, strict);
                    }
                    let e = n
                        .checked_neg()
                        .and_then(|m| u64::try_from(m).ok())
                        .ok_or_else(|| resource(OP, "integer exponent"))?;
                    return self.powi(e, prec)?.inv(prec);
                }
                Err(_) if base_lo_sign != Ordering::Greater => {
                    return Err(resource(
                        OP,
                        "integer exponent beyond i64 with a non-positive base",
                    ));
                }
                Err(_) => {}
            }
        }
        let (exp_lo_sign, _) = endpoint_signs(other, 0);
        if base_hi_sign != Ordering::Greater {
            // Base at or below 0.
            if strict || base_hi_sign == Ordering::Less {
                return Err(domain(OP, "the base misses (0, inf)"));
            }
            // Clip with hi == 0: the clipped base is {0}.
            if exp_lo_sign == Ordering::Greater {
                return Ball::exact(num(0), prec);
            }
            return Ball::all_reals(prec);
        }
        if base_lo_sign != Ordering::Greater {
            if strict {
                return Err(domain(OP, "the base reaches 0 or below"));
            }
            if exp_lo_sign == Ordering::Less {
                return Ball::all_reals(prec);
            }
            // Clip hull [0, H] (10.2e): H from the hi corners, plus 1 when the exponent reaches 0.
            let wp = working_prec(OP, prec)?;
            let Some((_, base_hi)) = endpoints(OP, self, prec)? else {
                return Ball::all_reals(prec);
            };
            let Some((exp_lo, exp_hi)) = endpoints(OP, other, prec)? else {
                return Ball::all_reals(prec);
            };
            let mut cc = consts(OP)?;
            let mut h = base_hi.pow(&exp_lo, wp, RoundingMode::Up, &mut cc);
            h = max_num(h, base_hi.pow(&exp_hi, wp, RoundingMode::Up, &mut cc));
            if exp_lo_sign == Ordering::Equal {
                h = max_num(h, num(1));
            }
            return result_interval(OP, &num(0), &h, prec);
        }
        let wp = working_prec(OP, prec)?;
        let Some((base_lo, base_hi)) = endpoints(OP, self, prec)? else {
            return Ball::all_reals(prec);
        };
        let Some((exp_lo, exp_hi)) = endpoints(OP, other, prec)? else {
            return Ball::all_reals(prec);
        };
        if cmp(&base_lo, &num(0)) != Some(Ordering::Greater) {
            return Err(resource(
                OP,
                "endpoint cannot be represented inside (0, inf)",
            ));
        }
        let mut cc = consts(OP)?;
        let mut l: Option<ExactNum> = None;
        let mut h: Option<ExactNum> = None;
        for b in [&base_lo, &base_hi] {
            for e in [&exp_lo, &exp_hi] {
                let down = b.pow(e, wp, RoundingMode::Down, &mut cc);
                let up = b.pow(e, wp, RoundingMode::Up, &mut cc);
                l = Some(match l {
                    None => down,
                    Some(v) => min_num(v, down),
                });
                h = Some(match h {
                    None => up,
                    Some(v) => max_num(v, up),
                });
            }
        }
        match (l, h) {
            (Some(l), Some(h)) => result_interval(OP, &l, &h, prec),
            _ => Err(resource(OP, "pow corners")),
        }
    }
}

/// Certified image ends of a monotone kernel over `[lo, hi]`.
fn eval_ends(
    kernel: &Kernel,
    direction: &Direction,
    lo: &ExactNum,
    hi: &ExactNum,
    wp: Precision,
    cc: &mut Consts,
) -> (ExactNum, ExactNum) {
    match direction {
        Direction::Increasing => (
            kernel.eval(lo, wp, RoundingMode::Down, cc),
            kernel.eval(hi, wp, RoundingMode::Up, cc),
        ),
        Direction::Decreasing => (
            kernel.eval(hi, wp, RoundingMode::Down, cc),
            kernel.eval(lo, wp, RoundingMode::Up, cc),
        ),
    }
}

fn max_num(a: ExactNum, b: ExactNum) -> ExactNum {
    if cmp(&a, &b) == Some(Ordering::Less) {
        b
    } else {
        a
    }
}

fn min_num(a: ExactNum, b: ExactNum) -> ExactNum {
    if cmp(&a, &b) == Some(Ordering::Greater) {
        b
    } else {
        a
    }
}

/// The fixed shape of one monotone elementary function (16.S3.1 to 16.S3.4).
struct Spec {
    op: &'static str,
    kernel: Kernel,
    direction: Direction,
    kind: DomainKind,
    /// Exact point value `(a, b)` with `f(a) = b`, returned exactly at every valid `prec`.
    special: Option<(i64, i64)>,
    /// Exact image hull `(l, h)` for an unbounded input radius, when the image is bounded.
    hull: Option<(i64, i64)>,
}

/// A monotone function on its domain: exact domain decision (10.2c), then the certified
/// endpoint enclosure of 16.S3.2. `policy` is `None` exactly for the unrestricted domain,
/// matching the public signatures (16.S3.1).
fn monotone(
    spec: &Spec,
    x: &Ball,
    prec: Precision,
    policy: Option<&DomainPolicy>,
) -> BoundResult<Ball> {
    let (op, kernel, direction, kind, special) = (
        spec.op,
        &spec.kernel,
        &spec.direction,
        &spec.kind,
        spec.special,
    );
    check_prec(op, prec)?;
    if let Some((a, b)) = special {
        if x.rad().is_zero() && cmp(x.mid(), &num(a)) == Some(Ordering::Equal) {
            return Ball::exact(num(b), prec);
        }
    }
    let strict = policy.is_some_and(is_strict);
    let threshold = match kind {
        DomainKind::All | DomainKind::ClosedUnit | DomainKind::GeOne | DomainKind::OpenUnit => None,
        DomainKind::PosOpen => Some(0),
        DomainKind::GtMinusOne => Some(-1),
    };
    if let Some(c) = threshold {
        let (lo_sign, hi_sign) = endpoint_signs(x, c);
        if hi_sign != Ordering::Greater {
            return Err(domain(op, "the ball misses the domain"));
        }
        if lo_sign != Ordering::Greater {
            return unbounded(op, prec, strict);
        }
    }
    if *kind == DomainKind::ClosedUnit {
        let (lo_vs_m1, hi_vs_m1) = endpoint_signs(x, -1);
        let (lo_vs_1, hi_vs_1) = endpoint_signs(x, 1);
        if hi_vs_m1 == Ordering::Less || lo_vs_1 == Ordering::Greater {
            return Err(domain(op, "the ball misses [-1, 1]"));
        }
        if strict && (lo_vs_m1 == Ordering::Less || hi_vs_1 == Ordering::Greater) {
            return Err(domain(op, "input reaches outside [-1, 1]"));
        }
    }
    if *kind == DomainKind::GeOne {
        let (lo_vs_1, hi_vs_1) = endpoint_signs(x, 1);
        if hi_vs_1 == Ordering::Less {
            return Err(domain(op, "the ball misses [1, inf)"));
        }
        if strict && lo_vs_1 == Ordering::Less {
            return Err(domain(op, "input reaches below 1"));
        }
    }
    if *kind == DomainKind::OpenUnit {
        let (lo_vs_m1, hi_vs_m1) = endpoint_signs(x, -1);
        let (lo_vs_1, hi_vs_1) = endpoint_signs(x, 1);
        if hi_vs_m1 != Ordering::Greater || lo_vs_1 != Ordering::Less {
            return Err(domain(op, "the ball misses (-1, 1)"));
        }
        if lo_vs_m1 != Ordering::Greater || hi_vs_1 != Ordering::Less {
            return unbounded(op, prec, strict);
        }
    }
    let Some((lo, hi)) = endpoints(op, x, prec)? else {
        // An infinite or out-of-range radius, decided before the ceiling check: a bounded image
        // hull and the all-reals image return at every valid prec. For the closed unit domain
        // under Clip the clipped interval is all of [-1, 1], evaluated at the working precision.
        if let Some((l, h)) = spec.hull {
            return result_interval(op, &num(l), &num(h), prec);
        }
        if *kind == DomainKind::ClosedUnit && !strict {
            let wp = working_prec(op, prec)?;
            let mut cc = consts(op)?;
            let (l, h) = eval_ends(kernel, direction, &num(-1), &num(1), wp, &mut cc);
            return result_interval(op, &l, &h, prec);
        }
        return Ball::all_reals(prec);
    };
    let wp = working_prec(op, prec)?;
    let (lo, hi) = if *kind == DomainKind::GeOne {
        (max_num(lo, num(1)), hi)
    } else if *kind == DomainKind::ClosedUnit {
        // Clip the outward-rounded endpoints into [-1, 1]: sound, since the true clipped interval
        // lies inside, and it absorbs an exact touch rounded outward.
        (max_num(lo, num(-1)), min_num(hi, num(1)))
    } else {
        (lo, hi)
    };
    if let Some(c) = threshold {
        // A rounded endpoint across the open boundary cannot be evaluated; that needs the exact
        // endpoint within one endpoint-ulp of the boundary at a huge exponent gap. Honest refusal.
        if cmp(&lo, &num(c)) != Some(Ordering::Greater)
            || cmp(&hi, &num(c)) != Some(Ordering::Greater)
        {
            return Err(resource(
                op,
                "endpoint cannot be represented inside the domain",
            ));
        }
    }
    if *kind == DomainKind::OpenUnit
        && (cmp(&lo, &num(-1)) != Some(Ordering::Greater)
            || cmp(&hi, &num(1)) != Some(Ordering::Less))
    {
        return Err(resource(
            op,
            "endpoint cannot be represented inside (-1, 1)",
        ));
    }
    let mut cc = consts(op)?;
    let (l, h) = eval_ends(kernel, direction, &lo, &hi, wp, &mut cc);
    result_interval(op, &l, &h, prec)
}

/// Sign-precision cap for critical-point / pole decisions: signs are evaluated at doubling
/// precision from 128 bits to this cap. A sign still undecided there means the endpoint lies
/// within about `2^-65536` of a critical point or pole; the documented fallbacks apply (16.S3.4).
const SIGN_CAP: Precision = 1 << 16;

/// The decided sign of a kernel value at `x`, or `None` when undecided up to `SIGN_CAP`:
/// positive when the `Down` value is positive, negative when the `Up` value is negative
/// (correct rounding makes both tests exact).
fn kernel_sign(kernel: &Kernel, x: &ExactNum, cc: &mut Consts) -> Option<Ordering> {
    let mut wp: Precision = 128;
    loop {
        let down = kernel.eval(x, wp, RoundingMode::Down, cc);
        if finite(&down) && !down.is_zero() && !down.is_negative() {
            return Some(Ordering::Greater);
        }
        let up = kernel.eval(x, wp, RoundingMode::Up, cc);
        if finite(&up) && up.is_negative() {
            return Some(Ordering::Less);
        }
        if wp >= SIGN_CAP {
            return None;
        }
        wp = wp.checked_mul(2).map_or(SIGN_CAP, |w| w.min(SIGN_CAP));
    }
}

/// Whether `[lo, hi]` contains a pole of `tan` (`pi/2 + k pi`), or one cannot be excluded
/// (CONTRACT 10.2d). An interval at least `pi` wide always contains a pole; below that width the
/// sign of `cos` at the endpoints decides (zeros of `cos` are `pi` apart, so equal signs with
/// width below `pi` exclude a zero, and opposite signs force one by continuity).
fn pole_inside(lo: &ExactNum, hi: &ExactNum, cc: &mut Consts) -> bool {
    let width = hi.sub_full_prec(lo);
    if !finite(&width) || cmp(&width, &num(4)) != Some(Ordering::Less) {
        return true; // width >= 4 > pi, or unbounded
    }
    let pi_lo = cc.pi(128, RoundingMode::Down);
    if cmp(&width, &pi_lo) != Some(Ordering::Less) {
        return true; // width >= pi_lo: a pole is present or cannot be excluded
    }
    match (
        kernel_sign(&Kernel::Cos, lo, cc),
        kernel_sign(&Kernel::Cos, hi, cc),
    ) {
        (Some(a), Some(b)) => a != b,
        _ => true,
    }
}

/// `sin` (`is_sin`) or `cos` enclosure (16.S3.4).
fn trig(op: &'static str, is_sin: bool, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    check_prec(op, prec)?;
    if x.rad().is_zero() && cmp(x.mid(), &num(0)) == Some(Ordering::Equal) {
        return Ball::exact(num(if is_sin { 0 } else { 1 }), prec);
    }
    let Some((lo, hi)) = endpoints(op, x, prec)? else {
        return result_interval(op, &num(-1), &num(1), prec);
    };
    let mut cc = consts(op)?;
    let width = hi.sub_full_prec(&lo);
    let pi_lo = cc.pi(128, RoundingMode::Down);
    let pi_hi = cc.pi(128, RoundingMode::Up);
    let two_pi_lo = pi_lo.add_full_prec(&pi_lo);
    if !finite(&width) || cmp(&width, &two_pi_lo) != Some(Ordering::Less) {
        // At least 2 pi wide (or undecided against 2 pi_lo, within an ulp of it): image is [-1, 1]
        // up to that ulp, and [-1, 1] is always a sound hull.
        return result_interval(op, &num(-1), &num(1), prec);
    }
    let wp = working_prec(op, prec)?;
    let mid = x.mid().add_full_prec(&num(0));
    let (l, h) = if cmp(&width, &pi_hi) != Some(Ordering::Less) {
        // pi <= width < 2 pi: split at the ball midpoint; each half is below pi wide and goes
        // through the sign-decided path (or its [-1, 1] fallback when that cannot be proved).
        let (l1, h1) = trig_interval(is_sin, &lo, &mid, wp, &mut cc);
        let (l2, h2) = trig_interval(is_sin, &mid, &hi, wp, &mut cc);
        (min_num(l1, l2), max_num(h1, h2))
    } else if cmp(&width, &pi_lo) != Some(Ordering::Less) {
        // Width undecided against pi (within an ulp of it): the image width is at least about 1,
        // and [-1, 1] is the sound hull.
        (num(-1), num(1))
    } else {
        trig_interval(is_sin, &lo, &hi, wp, &mut cc)
    };
    result_interval(op, &l, &h, prec)
}

/// Certified `[L, H]` for `sin`/`cos` over `[lo, hi]` with `hi - lo < pi` (the caller proves it;
/// when the sign path cannot be used the Lipschitz hull, clamped to `[-1, 1]`, is returned).
fn trig_interval(
    is_sin: bool,
    lo: &ExactNum,
    hi: &ExactNum,
    wp: Precision,
    cc: &mut Consts,
) -> (ExactNum, ExactNum) {
    let width = hi.sub_full_prec(lo);
    let pi_lo = cc.pi(128, RoundingMode::Down);
    if !finite(&width) || cmp(&width, &pi_lo) != Some(Ordering::Less) {
        return (num(-1), num(1));
    }
    let (f, deriv) = if is_sin {
        (&Kernel::Sin, &Kernel::Cos)
    } else {
        (&Kernel::Cos, &Kernel::Sin)
    };
    let signs = (kernel_sign(deriv, lo, cc), kernel_sign(deriv, hi, cc));
    let f_lo_down = f.eval(lo, wp, RoundingMode::Down, cc);
    let f_lo_up = f.eval(lo, wp, RoundingMode::Up, cc);
    let f_hi_down = f.eval(hi, wp, RoundingMode::Down, cc);
    let f_hi_up = f.eval(hi, wp, RoundingMode::Up, cc);
    // For sin the derivative is cos; for cos it is -sin, which flips both signs. `rising` is the
    // sign of the derivative at lo, `falling` at hi, in derivative terms.
    let (d_lo, d_hi) = if is_sin {
        signs
    } else {
        (
            signs.0.map(Ordering::reverse),
            signs.1.map(Ordering::reverse),
        )
    };
    match (d_lo, d_hi) {
        (Some(Ordering::Greater), Some(Ordering::Greater)) => (f_lo_down, f_hi_up),
        (Some(Ordering::Less), Some(Ordering::Less)) => (f_hi_down, f_lo_up),
        (Some(Ordering::Greater), Some(Ordering::Less)) => (min_num(f_lo_down, f_hi_down), num(1)),
        (Some(Ordering::Less), Some(Ordering::Greater)) => (num(-1), max_num(f_lo_up, f_hi_up)),
        _ => {
            // An endpoint within about 2^-SIGN_CAP of a critical point: Lipschitz hull
            // f(lo) +- width (|f'| <= 1), clamped to [-1, 1]. Sound, documented in 16.S3.4.
            let l = f_lo_down.sub(&width, wp, RoundingMode::Down);
            let h = f_lo_up.add(&width, wp, RoundingMode::Up);
            (max_num(l, num(-1)), min_num(h, num(1)))
        }
    }
}

/// The ball enclosing `[l * pi/2, h * pi/2]` for small integers `l <= h`, with `pi` rounded up
/// at `min(prec + 64, MAX_PRECISION)` bits, so exact hulls return at the ceiling too.
fn pi_hull(op: &'static str, prec: Precision, l: i64, h: i64) -> BoundResult<Ball> {
    let mut cc = consts(op)?;
    let p = prec
        .checked_add(GUARD_BITS)
        .map_or(MAX_PRECISION, |w| w.min(MAX_PRECISION));
    let pi_up = cc.pi(p, RoundingMode::Up);
    let end = |k: i64| -> ExactNum {
        if k == 0 {
            return num(0);
        }
        let mag = num(if k == 2 || k == -2 { 2 } else { 1 }).mul(&pi_up, p, RoundingMode::Up);
        let half = mag.ldexp_w(-1, p, RoundingMode::Up);
        if k < 0 {
            num(0).sub_full_prec(&half)
        } else {
            half
        }
    };
    result_interval(op, &end(l), &end(h), prec)
}

fn check_prec(op: &'static str, prec: Precision) -> BoundResult<()> {
    if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {
        Ok(())
    } else {
        Err(BoundError::InvalidArgument {
            op,
            detail: "prec outside MIN_PRECISION..=MAX_PRECISION",
        })
    }
}

fn domain(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Domain { op, detail }
}

fn resource(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Resource { op, detail }
}

fn is_strict(policy: &DomainPolicy) -> bool {
    match policy {
        DomainPolicy::Strict => true,
        DomainPolicy::Clip => false,
    }
}

/// `Strict`: `Domain`; `Clip`: all reals (CONTRACT 10.2a, an unbounded image).
fn unbounded(op: &'static str, prec: Precision, strict: bool) -> BoundResult<Ball> {
    if strict {
        Err(domain(op, "input reaches outside the domain"))
    } else {
        Ball::all_reals(prec)
    }
}

/// The working precision `prec + GUARD_BITS`; `Resource` when it exceeds the ceiling (16.S3.2).
/// The caller has already checked `prec <= MAX_PRECISION` and decided the domain exactly, so a
/// truly out-of-domain ball at the ceiling stays `Domain` and an in-domain one is never a wrong value.
fn working_prec(op: &'static str, prec: Precision) -> BoundResult<Precision> {
    match prec.checked_add(GUARD_BITS) {
        Some(wp) if wp <= MAX_PRECISION => Ok(wp),
        Some(_) | None => Err(resource(
            op,
            "working precision prec + 64 exceeds MAX_PRECISION",
        )),
    }
}

fn consts(op: &'static str) -> BoundResult<Consts> {
    Consts::new().map_err(|_| resource(op, "zf constants cache"))
}

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

/// `a` compared with `b`; `None` when either is NaN.
fn cmp(a: &ExactNum, b: &ExactNum) -> Option<Ordering> {
    a.compare(b).map(|s| s.cmp(&0))
}

/// `x` rounded once to `p` bits with `rm` at a working width (`x` itself when it fits).
fn round_w(x: &ExactNum, p: Precision, rm: RoundingMode) -> ExactNum {
    num(1).mul_w(x, p, rm)
}

/// `2^EXPONENT_MIN`, the widening for a radius below zenith-float's range (as in slice S4b):
/// such a radius is below `2^(EXPONENT_MIN - 63)`, so this only widens the ball.
fn tiny_radius() -> Option<ExactNum> {
    let e = EXPONENT_MIN.checked_add(1)?;
    ExactNum::from_mag_parts(TOP, e, 64).ok()
}

/// The exact signs of `lo - c` and `hi - c` for `lo = m - r`, `hi = m + r` and a small integer `c`
/// (CONTRACT 10.2c: decided exactly through `Mag::cmp_exact_num`, never with a rounded sum).
/// An infinite radius gives `(Less, Greater)`.
fn endpoint_signs(x: &Ball, c: i64) -> (Ordering, Ordering) {
    let r = x.rad();
    if r.is_infinity() {
        return (Ordering::Less, Ordering::Greater);
    }
    let d = x.mid().sub_full_prec(&num(c));
    // `ord` compares `|d|` with `r`; the midpoint of a Ball is finite, so the comparison decides.
    let ord = match r.cmp_exact_num(&d) {
        Some(o) => o.reverse(),
        None => Ordering::Less,
    };
    let neg = d.is_negative() && !d.is_zero();
    let pos = !d.is_negative() && !d.is_zero();
    let lo = match (neg, pos, ord) {
        (false, true, Ordering::Greater) => Ordering::Greater,
        (false, true, Ordering::Equal) => Ordering::Equal,
        (false, false, Ordering::Equal) => Ordering::Equal,
        _ => Ordering::Less,
    };
    let hi = match (neg, pos, ord) {
        (true, false, Ordering::Greater) => Ordering::Less,
        (true, false, Ordering::Equal) => Ordering::Equal,
        (false, false, Ordering::Equal) => Ordering::Equal,
        _ => Ordering::Greater,
    };
    (lo, hi)
}

/// `(m - r, m + r)` rounded outward, or `None` when the interval is unbounded in zenith-float's
/// range (an infinite radius, or a radius above the range). Exact when the exponents are close,
/// else rounded outward at `prec + 2 * GUARD_BITS` bits through the working-width bodies, so the
/// endpoints still enclose the ball near the ceiling (as in slice S4b).
fn endpoints(
    op: &'static str,
    x: &Ball,
    prec: Precision,
) -> BoundResult<Option<(ExactNum, ExactNum)>> {
    let m = x.mid();
    let r = x.rad();
    if r.is_infinity() {
        return Ok(None);
    }
    if r.is_zero() {
        let v = m.add_full_prec(&num(0));
        let w = m.add_full_prec(&num(0));
        return Ok(Some((v, w)));
    }
    let rn = match r.to_exact_num() {
        Ok(v) => v,
        Err(_) => match r.exp() {
            Some(e) if e > 0 => return Ok(None),
            Some(_) | None => tiny_radius().ok_or_else(|| resource(op, "tiny radius"))?,
        },
    };
    let gap = match (m.exponent(), rn.exponent()) {
        (Some(a), Some(b)) => a.checked_sub(b).map(i64::abs),
        (Some(_), None) | (None, Some(_)) | (None, None) => None,
    };
    let close = m.is_zero() || gap.is_some_and(|g| g <= EXACT_GAP);
    if close {
        Ok(Some((m.sub_full_prec(&rn), m.add_full_prec(&rn))))
    } else {
        let p = GUARD_BITS
            .checked_mul(2)
            .and_then(|g| prec.checked_add(g))
            .ok_or_else(|| resource(op, "endpoint precision"))?;
        let neg = num(0).sub_w(&rn, p, RoundingMode::Up);
        Ok(Some((
            neg.add_w(m, p, RoundingMode::Down),
            rn.add_w(m, p, RoundingMode::Up),
        )))
    }
}

/// The ball enclosing `[l, h]`: `mid = round((l + h) / 2, prec)` (`ToEven`),
/// `rad = max(|h - mid|, |mid - l|)` rounded up (as in slice S4b). An infinite end is the
/// all-reals ball (midpoint overflow, CONTRACT 10.4); a NaN end is `Resource`, never a value.
fn result_interval(
    op: &'static str,
    l: &ExactNum,
    h: &ExactNum,
    prec: Precision,
) -> BoundResult<Ball> {
    if l.is_nan() || h.is_nan() {
        return Err(resource(op, "kernel returned NaN"));
    }
    if !finite(l) || !finite(h) {
        return Ball::all_reals(prec);
    }
    if cmp(l, h) == Some(Ordering::Greater) {
        return Err(resource(op, "kernel bounds are inverted"));
    }
    let wide = prec
        .checked_add(2)
        .ok_or_else(|| resource(op, "midpoint precision"))?;
    let mid = round_w(l, wide, MID_RM)
        .add_w(h, wide, MID_RM)
        .ldexp_w(-1, prec, MID_RM);
    if !finite(&mid) {
        return Ball::all_reals(prec);
    }
    let above = round_w(&h.sub_full_prec(&mid), 64, RoundingMode::Up);
    let below = round_w(&mid.sub_full_prec(l), 64, RoundingMode::Up);
    if above.is_nan() || below.is_nan() {
        return Err(resource(op, "radius"));
    }
    let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));
    Ball::from_mid_rad(mid, rad, prec)
}

/// In-module checks of private helpers (mutate.sh runs only integration suites, so these back the
/// harness, they do not replace it).
#[cfg(test)]
mod slice_elementary_unit {
    use super::{endpoint_signs, num, result_interval, Ball, Mag, Ordering};
    use crate::enclosure::Enclosure;
    use crate::tri::Tri;

    fn ball(m: i64, r: Mag) -> Result<Ball, String> {
        Ball::from_mid_rad(num(m), r, 53).map_err(|e| format!("Ball::from_mid_rad: {:?}", e))
    }

    /// Exact touches are decided exactly (10.2c): `1 +- 1` reaches 0, `2 +- 1` is above 0,
    /// `-2 +- 1` is below 0, and `0 +- 0` is exactly 0 at both ends.
    #[test]
    fn endpoint_signs_exact_touches() -> Result<(), String> {
        // no-source: hand-derived endpoint signs of the four balls named above.
        let one = || Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e));
        let cases = [
            (ball(1, one()?)?, (Ordering::Equal, Ordering::Greater)),
            (ball(2, one()?)?, (Ordering::Greater, Ordering::Greater)),
            (ball(-2, one()?)?, (Ordering::Less, Ordering::Less)),
            (ball(0, Mag::zero())?, (Ordering::Equal, Ordering::Equal)),
        ];
        for (x, want) in cases {
            let got = endpoint_signs(&x, 0);
            if got != want {
                return Err(format!("{:?}: signs {:?}, want {:?}", x, got, want));
            }
        }
        Ok(())
    }

    /// The ball from `result_interval` contains its certified `[l, h]`, here `l = -1`,
    /// `h = -1 + k/7` at 400 bits, where `mid - l` needs more than 64 bits.
    #[test]
    fn result_interval_contains_endpoints() -> Result<(), String> {
        use zenith_float_num::RoundingMode;
        let mut bad = Vec::new();
        // no-source: hand-chosen inputs: l = -1, h = k/7 - 1 (non-dyadic, so mid - l needs
        // > 64 bits); the expected outcome is the enclosure property, not a computed number.
        for prec in [2, 53, 100, 300] {
            for k in 1..17 {
                let l = num(-1);
                let h = num(k)
                    .div(&num(7), 400, RoundingMode::Down)
                    .sub_full_prec(&num(1));
                match result_interval("Ball::ln", &l, &h, prec) {
                    Ok(b) if b.contains(&l) == Tri::True && b.contains(&h) == Tri::True => {}
                    got => bad.push(format!("prec {} k {}: {:?}", prec, k, got)),
                }
            }
        }
        if bad.is_empty() {
            Ok(())
        } else {
            Err(format!(
                "{} lose an endpoint:\n{}",
                bad.len(),
                bad.join("\n")
            ))
        }
    }
}
