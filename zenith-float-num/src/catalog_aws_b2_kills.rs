//! B2 mutant kills for catalog_aws.rs internals: bit-exact snapshots of private helpers.
use super::*;
use alloc::format;
use alloc::string::String;
use alloc::vec::Vec;

struct Fnv(u64);
impl core::hash::Hasher for Fnv {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.0 ^= u64::from(*b);
            self.0 = self.0.wrapping_mul(0x0100_0000_01b3);
        }
    }
}

/// num / 2^sh at precision wp.
fn q(num: i64, sh: i64, wp: usize) -> ExactNum {
    let m = ExactNum::from_u64_body(num.unsigned_abs(), wp).ldexp_body(-sh, wp, N);
    if num < 0 {
        -m
    } else {
        m
    }
}

fn show<T: core::fmt::Debug>(out: &mut Vec<(String, String)>, key: &str, x: &T) {
    let fam: String = key.split(' ').next().unwrap_or("").into();
    out.push((fam, format!("{key}\t{x:?}\n")));
}

fn collect(cc: &mut Consts) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let nus: [(i64, i64); 6] = [(0, 0), (1, 2), (-3, 2), (5, 1), (-5, 1), (-3, 0)];
    for wp in [128usize, 192] {
        for (zn, zs) in [(1i64, 1i64), (3, 0), (10, 0), (30, 0), (100, 0), (1000, 0)] {
            let z = q(zn, zs, wp);
            for (nn, ns) in nus {
                let nu = q(nn, ns, wp);
                let k = format!("wp{wp} z{zn}/{zs} nu{nn}/{ns}");
                if zn <= 30 {
                    show(
                        &mut out,
                        &format!("struve_series {k}"),
                        &struve_series(&z, &nu, wp, cc),
                    );
                }
                if zn >= 10 {
                    show(
                        &mut out,
                        &format!("struve_asym {k}"),
                        &struve_asym(&z, &nu, wp, cc),
                    );
                }
                if zn <= 100 {
                    show(
                        &mut out,
                        &format!("struve_k_integral {k}"),
                        &struve_k_integral(&z, &nu, wp, cc),
                    );
                }
                if zn <= 100 {
                    show(
                        &mut out,
                        &format!("maclaurin_s {k}"),
                        &maclaurin_s(&z, &nu, wp, cc),
                    );
                }
                show(
                    &mut out,
                    &format!("anger_a_laplace {k}"),
                    &anger_a_laplace(&nu, &z, wp, cc),
                );
                if zn >= 30 {
                    show(
                        &mut out,
                        &format!("anger_a_u_path {k}"),
                        &anger_a_u_path(&nu, &z, wp, cc),
                    );
                }
                if (3..=100).contains(&zn) {
                    show(
                        &mut out,
                        &format!("anger_a_integral {k}"),
                        &anger_a_integral(&nu, &z, wp, cc),
                    );
                }
                for weber in [false, true] {
                    if zn <= 100 {
                        show(
                            &mut out,
                            &format!("connection w{weber} {k}"),
                            &anger_weber_connection(weber, &z, &nu, wp, cc),
                        );
                    }
                }
            }
        }
        for (nn, ns) in nus {
            let nu = q(nn, ns, wp);
            show(
                &mut out,
                &format!("h_circle_majorant wp{wp} nu{nn}/{ns}"),
                &h_circle_majorant(&nu, wp, cc),
            );
        }
        show(
            &mut out,
            &format!("k_panel_width wp{wp}"),
            &k_panel_width(wp),
        );
    }
    for wp in [64usize, 1024, 4096] {
        show(
            &mut out,
            &format!("k_panel_width wp{wp}"),
            &k_panel_width(wp),
        );
    }
    for n in 0..8usize {
        for j in 0..10usize {
            show(
                &mut out,
                &format!("binom {n} {j}"),
                &binom(n, j, 64, RoundingMode::ToEven),
            );
        }
    }
    out
}

/// Bit-exact outputs of the catalog_aws.rs private helpers (struve_series, struve_asym, struve_k_integral,
/// maclaurin_s, anger_a_laplace, anger_a_u_path, anger_a_integral, anger_weber_connection, h_circle_majorant,
/// k_panel_width, binom) over a fixed grid of (wp, z, nu), as one FNV-1a hash of the Debug text per helper.
/// The public values these helpers feed are checked against mpmath in tests/b2_struve_k_kills.rs and the
/// b3 catalog tests; this pins the working-precision values and good-bit counts, which those rounded tests
/// cannot see. Each B2 survivor in these helpers changes at least one of them (cargo-mutants, ww/b2-equiv.md).
#[test]
fn catalog_aws_helpers_are_bit_exact() -> Result<(), crate::Error> {
    let mut cc = Consts::new()?;
    let mut fams: alloc::collections::BTreeMap<String, Fnv> = alloc::collections::BTreeMap::new();
    for (fam, line) in collect(&mut cc) {
        core::hash::Hasher::write(
            fams.entry(fam).or_insert(Fnv(0xcbf2_9ce4_8422_2325)),
            line.as_bytes(),
        );
    }
    let got: Vec<(String, u64)> = fams
        .into_iter()
        .map(|(k, v)| (k, core::hash::Hasher::finish(&v)))
        .collect();
    let want: &[(&str, u64)] = &[
        ("anger_a_integral", 0x16528082a2bdcf14),
        ("anger_a_laplace", 0x4022d0d36fc10a25),
        ("anger_a_u_path", 0x233381efceb3d4d5),
        ("binom", 0x37f939ee78360ded),
        ("connection", 0x39bc139b15466df4),
        ("h_circle_majorant", 0x40d4796414ff3e84),
        ("k_panel_width", 0x1dc7214d9bac4bfa),
        ("maclaurin_s", 0x6b47276e51167386),
        ("struve_asym", 0x196751901ac09345),
        ("struve_k_integral", 0x4a84736258c69a8c),
        ("struve_series", 0x75f8b84d26cf70b6),
    ];
    let got_s = format!("{got:x?}");
    let want_s = format!(
        "{:x?}",
        want.iter()
            .map(|(k, v)| (String::from(*k), *v))
            .collect::<Vec<_>>()
    );
    assert_eq!(got_s, want_s);
    Ok(())
}

fn collect_extra(cc: &mut Consts) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for (nn, ns) in [(3i64, 0i64), (4, 0), (-3, 0), (-4, 0), (1, 1), (0, 0)] {
        let n = q(nn, ns, 64);
        show(
            &mut out,
            &format!("is_odd_int {nn}/{ns}"),
            &is_odd_int(&n, 64),
        );
    }
    for wp in [64usize, 128, 192, 512, 1024] {
        for (zn, zs) in [(1i64, 3i64), (1, 2), (1, 1), (1, 0), (2, 0), (3, 0), (10, 0)] {
            let z = q(zn, zs, wp);
            for (nn, ns) in [(0i64, 0i64), (1, 2), (-3, 2), (5, 1)] {
                let nu = q(nn, ns, wp);
                let k = format!("wp{wp} z{zn}/{zs} nu{nn}/{ns}");
                show(&mut out, &format!("pick_t {k}"), &pick_t(&nu, &z, wp, cc));
                let tau = q(1, 2, wp);
                show(
                    &mut out,
                    &format!("h_real_tail {k}"),
                    &h_real_tail(&nu, &z, &tau, wp, cc),
                );
            }
        }
    }
    for wp in [128usize, 192] {
        for zn in [10i64, 30] {
            for nn in [-12i64, -40, -10, -30] {
                let (z, nu) = (q(zn, 0, wp), q(nn, 0, wp));
                show(
                    &mut out,
                    &format!("laplace_neg wp{wp} z{zn} nu{nn}"),
                    &anger_a_laplace(&nu, &z, wp, cc),
                );
            }
        }
    }
    for wp in [128usize, 192] {
        for (zn, zs) in [(1i64, 1i64), (1, 0), (2, 0), (5, 0)] {
            for nn in [-7i64, -9, -11, -13] {
                let (z, nu) = (q(zn, zs, wp), q(nn, 1, wp));
                show(
                    &mut out,
                    &format!("struve_series_poles wp{wp} z{zn}/{zs} nu{nn}/2"),
                    &struve_series(&z, &nu, wp, cc),
                );
            }
        }
    }
    for wp in (64usize..=8192).step_by(64) {
        show(
            &mut out,
            &format!("k_panel_width_all wp{wp}"),
            &k_panel_width(wp),
        );
    }
    out
}

/// catalog_aws.rs struve_series at negative half-integer nu (poles of the gamma pair, 558:29),
/// k_panel_width at every wp = 64 .. 8192 in steps of 64 (927, 929, 930), is_odd_int (125:5), pick_t target (1761:51), h_real_tail sign split (2093:8) and the
/// anger_a_laplace nu + z <= 0 refusal (2144:9): bit-exact outputs over a small grid, one FNV-1a hash each.
#[test]
fn catalog_aws_helpers_extra_are_bit_exact() -> Result<(), crate::Error> {
    let mut cc = Consts::new()?;
    let mut fams: alloc::collections::BTreeMap<String, Fnv> = alloc::collections::BTreeMap::new();
    for (fam, line) in collect_extra(&mut cc) {
        core::hash::Hasher::write(
            fams.entry(fam).or_insert(Fnv(0xcbf2_9ce4_8422_2325)),
            line.as_bytes(),
        );
    }
    let got: Vec<(String, u64)> = fams
        .into_iter()
        .map(|(k, v)| (k, core::hash::Hasher::finish(&v)))
        .collect();
    let want2: &[(&str, u64)] = &[
        ("h_real_tail", 0xd03b63f46997e8f9),
        ("is_odd_int", 0x55006584a6f3c6df),
        ("k_panel_width_all", 0x8cfb07bc1c08b643),
        ("laplace_neg", 0x6295b4806a8859dd),
        ("pick_t", 0xdf462b43b54d7d66),
        ("struve_series_poles", 0x4d1bfd390ddafab3),
    ];
    let got_s = format!("{got:x?}");
    let want_s = format!(
        "{:x?}",
        want2
            .iter()
            .map(|(k, v)| (String::from(*k), *v))
            .collect::<Vec<_>>()
    );
    assert_eq!(got_s, want_s);
    Ok(())
}

fn u128_num(man: u128, ex: i64, p: usize) -> ExactNum {
    let hi = ExactNum::from_u64_body((man >> 64) as u64, p).ldexp_body(64, p, N);
    let lo = ExactNum::from_u64_body(man as u64, p);
    hi.add_body(&lo, p, N).ldexp_body(ex, p, N)
}

/// catalog_aws.rs:982:18 and 991:67 (inc_exp_moments lower-end series): I_k = int_0^h e^(-zs) s^k ds equals
/// gamma(k+1, zh) / z^(k+1). Checked against mpmath 1.3.0 (600 bits, rounded to 128; ww/incexp-gold.py) at z = 3,
/// h = 7/32, n = 108, wp = 128, within 2^-(wp-16) relative, for k = 0, 1, 2, 107, 108 (the real code is about 2^-120.5 off at k = 107).
/// A property test, not a snapshot.
#[test]
fn inc_exp_moments_match_lower_incomplete_gamma() -> Result<(), crate::Error> {
    let mut cc = Consts::new()?;
    let wp = 128usize;
    let m = inc_exp_moments(&q(3, 0, wp), &q(7, 5, wp), 108, wp, &mut cc)
        .ok_or(crate::Error::InvalidArgument)?;
    let gold: [(usize, u128, i64); 5] = [
        (0, 6822758357076103139678719634769194881, -125),
        (1, 85145495825616414496692478853293524891, -132),
        (2, 93681304769767234922227325814729250197, -135),
        (107, 30105929725433353559139660296034130549, -369),
        (108, 208796604321510961877834000924146534203, -374),
    ];
    for (k, man, ex) in gold {
        let g = u128_num(man, ex, 256);
        let d = ExactNum::sub_ref_body(&m[k], &g, 256, N).abs();
        let tol = g.ldexp_ref_body(-((wp as i64) - 16), 256, N).abs();
        assert!(
            d.abs_cmp(&tol) != Some(1),
            "k = {k}: got {:?} want {g:?}",
            m[k]
        );
    }
    Ok(())
}

/// catalog_aws.rs:1761:51 (pick_t target 2^-(wp+8)): pick_t's contract is a T whose tail bound is at most
/// 2^-(wp+8). Checked at nu = -z + z 2^-k (nu + z > 0, so the start T needs several 3/2 steps), at inputs where a
/// 2^-(wp-8) target would stop one step early (found by a scan, ww/pickt-scan2.out). A property test, not a
/// snapshot.
#[test]
fn pick_t_meets_its_tail_target() -> Result<(), crate::Error> {
    let mut cc = Consts::new()?;
    for (wp, zm, ks) in [
        (64usize, 7i64, 1i64),
        (64, 5, 2),
        (64, 3, 4),
        (128, 7, 1),
        (128, 5, 2),
        (512, 5, 1),
    ] {
        let z = q(zm, 0, wp);
        let nu = ExactNum::sub_ref_body(&z.ldexp_ref_body(-ks, wp, N), &z, wp, N);
        let t = pick_t(&nu, &z, wp, &mut cc).ok_or(crate::Error::InvalidArgument)?;
        let tb = tail_bound(&t, &nu, &z, wp, &mut cc).ok_or(crate::Error::InvalidArgument)?;
        let target = one(wp).ldexp_body(-((wp as i64) + 8), wp, N);
        assert!(
            tb.abs_cmp(&target) != Some(1),
            "wp {wp}, z {zm}, nu = -z + z 2^-{ks}: tail bound {tb:?}"
        );
    }
    Ok(())
}

/// catalog_aws.rs:2408:34 and 2408:70 (exp_uk_jk_tight scale floor): an enclosure [lo, hi] of J_k is tight when
/// hi - lo <= 2^-(wp-24) max(|J_k|, 2^-wp), with the 2^-wp floor applied when |J_k| < 2^-wp (exponent below -wp).
/// At wp = 128: J ~ 2^-200 with width 2^-240 is tight (floor in force); J = 3 2^-130 (exponent exactly -wp, no floor)
/// with width 7 2^-235 = 0.875 2^-232 > 0.75 2^-232 is not. A property test of the documented rule, not a snapshot.
#[test]
fn exp_uk_jk_tight_scale_floor() {
    let wp = 128usize;
    let lo = q(1, 200, wp);
    let hi = ExactNum::add_ref_body(&lo, &q(1, 240, wp), wp, N);
    assert!(
        exp_uk_jk_tight(&lo, &hi, wp),
        "tiny J must use the 2^-wp floor"
    );
    let lo = q(3, 130, wp);
    let hi = ExactNum::add_ref_body(&lo, &q(7, 235, wp), wp, N);
    assert!(
        !exp_uk_jk_tight(&lo, &hi, wp),
        "J at exponent -wp must not use the floor"
    );
}

/// catalog_aws.rs:3184:9 (only Weber needs nu < z; Anger takes nu >= z): anger_weber_connection(weber = false) at
/// z = 1000, nu = 1000 and 1001 must give a value that matches mpmath 1.3.0 angerj (500 bits, rounded to 128;
/// ww/anger-nuge-gold.py) within its returned good bits. A property test, not a snapshot.
#[test]
fn anger_connection_accepts_nu_at_or_above_z() -> Result<(), crate::Error> {
    let mut cc = Consts::new()?;
    let wp = 128usize;
    let gold: [(i64, i64, bool, u128, i64); 2] = [
        (
            1000,
            1000,
            false,
            243536948235193534850419344238342420089,
            -132,
        ),
        (
            1001,
            1000,
            false,
            221216843298835486562972514560289380777,
            -132,
        ),
    ];
    for (nu, z, neg, man, ex) in gold {
        let (v, good) = anger_weber_connection(false, &q(z, 0, wp), &q(nu, 0, wp), wp, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let g = u128_num(man, ex, 256);
        let g = if neg { -g } else { g };
        let d = ExactNum::sub_ref_body(&v, &g, 256, N).abs();
        let tol = g.ldexp_ref_body(2 - good, 256, N).abs();
        assert!(
            good >= 8 && d.abs_cmp(&tol) != Some(1),
            "nu = {nu}, z = {z}: {v:?} (good {good}) vs {g:?}"
        );
    }
    Ok(())
}

/// struve_tiny_z contract and helper tests (commit after 1452e5c3; mutants in ww/mut-b2k-tiny2). The values are
/// mpmath 1.3.0 struveh at 400 bits rounded to 64 bits per mode (ww/tiny-contract-gold.py).
mod struve_h_tiny_z_contract {
    use super::super::*;

    fn tiny_gold(man: u128, ex: i64, neg: bool) -> ExactNum {
        let a = ExactNum::from_u64_body(man as u64, 64).ldexp_body(ex, 64, N);
        if neg {
            a.neg()
        } else {
            a
        }
    }

    fn qq(n: i64, d: u8) -> ExactNum {
        let a = ExactNum::from_u64_body(n.unsigned_abs(), 64).div_body(
            &ExactNum::from_u8_body(d, 64),
            64,
            N,
        );
        if n < 0 {
            a.neg()
        } else {
            a
        }
    }

    /// Region: the path runs only when r_exp = 2ez - ed - 1 <= -2, where d is x = nu+3/2 for x > 0 and
    /// |frac(-nu) - 1/2| for negative non-pole x. z = 1/2 with nu = -1 (r_exp = -1), -9/4 and -7/4 (r_exp = 0)
    /// is outside the region. z = 1/2 with nu = 0, and z = 1/4 with nu = -9/4 and -7/4, sit on r_exp = -2 exactly;
    /// z = 1/4 with nu = -1 has r_exp = -3. Those four must be accepted with the mpmath value in each mode.
    #[test]
    fn struve_h_tiny_z_region_contract() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        for (zn, zd, nn, nd) in [(1i64, 2u8, -1i64, 1u8), (1, 2, -9, 4), (1, 2, -7, 4)] {
            let got = struve_tiny_z(&qq(zn, zd), &qq(nn, nd), 64, RoundingMode::ToEven, &mut cc);
            assert!(
                got.is_none(),
                "z = {zn}/{zd}, nu = {nn}/{nd} is outside the region: {got:?}"
            );
        }
        let gold: [(&str, RoundingMode, bool, u128, i64); 12] = [
            (
                "h0_half",
                RoundingMode::ToEven,
                false,
                5710298732829617509u128,
                -64,
            ),
            (
                "h0_half",
                RoundingMode::Up,
                false,
                5710298732829617509u128,
                -64,
            ),
            (
                "h0_half",
                RoundingMode::Down,
                false,
                11420597465659235017u128,
                -65,
            ),
            (
                "hm1_q",
                RoundingMode::ToEven,
                false,
                359372564345273589u128,
                -59,
            ),
            (
                "hm1_q",
                RoundingMode::Up,
                false,
                359372564345273589u128,
                -59,
            ),
            (
                "hm1_q",
                RoundingMode::Down,
                false,
                11499922059048754847u128,
                -64,
            ),
            (
                "hm94_q",
                RoundingMode::ToEven,
                true,
                14679105788730532339u128,
                -62,
            ),
            (
                "hm94_q",
                RoundingMode::Up,
                true,
                14679105788730532339u128,
                -62,
            ),
            (
                "hm94_q",
                RoundingMode::Down,
                true,
                3669776447182633085u128,
                -60,
            ),
            (
                "hm74_q",
                RoundingMode::ToEven,
                true,
                5258632738619609245u128,
                -62,
            ),
            (
                "hm74_q",
                RoundingMode::Up,
                true,
                10517265477239218489u128,
                -63,
            ),
            (
                "hm74_q",
                RoundingMode::Down,
                true,
                5258632738619609245u128,
                -62,
            ),
        ];
        for (lab, rm, neg, man, ex) in gold {
            let (z, nu) = match lab {
                "h0_half" => (qq(1, 2), qq(0, 1)),
                "hm1_q" => (qq(1, 4), qq(-1, 1)),
                "hm94_q" => (qq(1, 4), qq(-9, 4)),
                _ => (qq(1, 4), qq(-7, 4)),
            };
            let got =
                struve_tiny_z(&z, &nu, 64, rm, &mut cc).ok_or(crate::Error::InvalidArgument)?;
            assert_eq!(
                got.compare(&tiny_gold(man, ex, neg)),
                Some(0),
                "{lab} {rm:?}: {got:?}"
            );
        }
        Ok(())
    }

    /// Between min_positive/2 and min_positive: min_positive unless the mode rounds toward zero, with the sign of H.
    #[test]
    fn struve_h_tiny_z_band_modes() {
        use RoundingMode as R;
        let cases = [
            (false, R::ToZero, true),
            (false, R::None, true),
            (false, R::Down, true),
            (false, R::Up, false),
            (false, R::FromZero, false),
            (false, R::ToEven, false),
            (false, R::ToOdd, false),
            (true, R::ToZero, true),
            (true, R::None, true),
            (true, R::Up, true),
            (true, R::Down, false),
            (true, R::FromZero, false),
            (true, R::ToEven, false),
            (true, R::ToOdd, false),
        ];
        for (neg, rm, zero) in cases {
            let got = struve_band_minpos(neg, 64, rm);
            assert_eq!(got.is_zero(), zero, "neg = {neg}, {rm:?}: {got:?}");
            assert_eq!(got.is_negative(), neg, "neg = {neg}, {rm:?}: {got:?}");
            if !zero {
                assert_eq!(
                    got.abs_ref().compare(&ExactNum::min_positive_body(64)),
                    Some(0),
                    "{rm:?}"
                );
            }
        }
    }

    /// clamp_exp keeps i64 values at or above i64::MIN / 4 and clamps below; bitlen_u128 is the bit length.
    #[test]
    fn struve_h_tiny_z_tail_stop_is_sound_and_shrinks() {
        for wp in [128usize, 192, 384, 1 << 20, 1 << 25] {
            let w = wp as i128;
            for t_exp in [-w - 3, -w - 4, -w - 5, -w - 6, -2 * w, -(1i128 << 62), -w, -2, 0, 1] {
                match struve_tail_after_small(t_exp, wp) {
                    Some(e) => {
                        assert!(
                            e > t_exp,
                            "wp={wp} t_exp={t_exp}: budget 2^({e}+1) below the tail"
                        );
                        assert!(
                            e <= -w - 2,
                            "wp={wp} t_exp={t_exp}: budget 2^({e}+1) does not shrink"
                        );
                    }
                    None => assert!(
                        t_exp >= -w - 4,
                        "wp={wp} t_exp={t_exp}: must stop below 2^(-wp-4)"
                    ),
                }
            }
        }
    }

    #[test]
    fn struve_h_tiny_z_sum_budget_is_sound_and_shrinks() {
        for wp in [128usize, 192, 384, 4096, 1 << 25] {
            let w = wp as i128;
            for n in [0i128, 1, 2, 3, 5, 6, 7, 62, 63, 64, 100, 4094, 4095, 4096, 4097] {
                let r = struve_sum_err_exp(n, wp);
                let room = u32::try_from(r + w).ok().and_then(|s| 1u128.checked_shl(s));
                let need = u128::try_from(2 * n + 4).unwrap_or(u128::MAX);
                assert!(
                    room.is_some_and(|v| v >= need),
                    "wp={wp} n={n}: 2^({r}+wp) below 2n+4"
                );
                assert!(
                    r <= -w / 2,
                    "wp={wp} n={n}: budget 2^{r} does not shrink with wp"
                );
            }
        }
    }

    #[test]
    fn struve_h_tiny_z_exponent_helpers() {
        let lo = i64::MIN / 4;
        assert_eq!(clamp_exp(i128::from(lo)), lo);
        assert_eq!(clamp_exp(i128::from(lo) - 1), lo);
        assert_eq!(clamp_exp(i128::from(lo) + 1), lo + 1);
        assert_eq!(clamp_exp(i128::from(i64::MIN)), lo);
        assert_eq!(clamp_exp(5), 5);
        assert_eq!(clamp_exp(-5), -5);
        assert_eq!(clamp_exp(i128::from(i64::MAX)), i64::MAX);
        assert_eq!(clamp_exp(i128::from(i64::MAX) + 1), i64::MAX / 4);
        assert_eq!(bitlen_u128(0), 0);
        assert_eq!(bitlen_u128(1), 1);
        assert_eq!(bitlen_u128(2), 2);
        assert_eq!(bitlen_u128(3), 2);
        assert_eq!(bitlen_u128(4), 3);
        assert_eq!(bitlen_u128(u128::MAX), 128);
    }

    /// log2 min_positive(p), read off the representation as struve_tiny_z does.
    fn lmin_of(p: usize) -> Option<i128> {
        let mp = ExactNum::min_positive_body(p);
        let e_mp = mp.exponent()?;
        Some(i128::from(e_mp) + i128::from(mp.ldexp_ref_body(-e_mp, 64, N).exponent()?) - 1)
    }

    /// Far-underflow certificate at its boundaries, with lmin = log2 min_positive(p) = -2^62 - max(p, 64) + 1:
    /// - with x_lo = 2 (ex = 2), 3 ez <= 2 lmin - 4 holds at ez = floor((2 lmin - 4)/3) and fails one above, at p = 1,
    ///   64 and 2^24 (the old -2^63 - 4 bound, lmin taken as -2^62, accepted ez up to 42 above the p = 64 edge);
    /// - x_lo = 3/2 is refused (x_lo < 2);
    /// - with ez = 40, r_exp = 2ez - ex - 1 is -2 for x_lo = 2^80 (accepted, ex = 81 > 64) and -1 for x_lo = 2^79.
    #[test]
    fn struve_h_tiny_z_far_underflow_boundaries() {
        let two_ = ExactNum::from_u8_body(2, 64);
        for p in [1usize, 64, 1 << 24] {
            let lmin = -(1i128 << 62) - p.max(64) as i128 + 1;
            assert_eq!(lmin_of(p), Some(lmin), "p={p}");
            let ez0 = (2 * lmin - 4).div_euclid(3);
            assert!(struve_far_underflow_certain(ez0, &two_, lmin), "p={p}");
            assert!(!struve_far_underflow_certain(ez0 + 1, &two_, lmin), "p={p}");
            assert!(!struve_far_underflow_certain(
                -(1i128 << 70),
                &qq(3, 2),
                lmin
            ));
            let p80 = ExactNum::from_u8_body(1, 64).ldexp_body(80, 64, N);
            let p79 = ExactNum::from_u8_body(1, 64).ldexp_body(79, 64, N);
            assert!(struve_far_underflow_certain(40, &p80, lmin));
            assert!(!struve_far_underflow_certain(40, &p79, lmin));
            assert!(!struve_far_underflow_certain(41, &p80, lmin));
        }
        let l64 = -(1i128 << 62) - 63;
        assert!(!struve_far_underflow_certain(
            -((1i128 << 63) + 4) / 3,
            &two_,
            l64
        ));
    }

    /// struve_at_zero pole branch: H_nu(-0) at nu = -3/2 and -5/2 (half-integers, so no integer parity) is +0.
    #[test]
    fn struve_h_tiny_z_pole_minus_zero() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        for (nn, nd) in [(-3i64, 2u8), (-5, 2)] {
            let mz = ExactNum::from_u8(0, 64).neg();
            assert!(mz.is_zero() && mz.is_negative());
            let got = mz.struve_h(&qq(nn, nd), 64, RoundingMode::ToEven, &mut cc);
            assert!(
                got.is_zero() && !got.is_negative(),
                "nu = {nn}/{nd}: {got:?}"
            );
        }
        Ok(())
    }
}

mod anger_a_integral_width_guard {
    use super::super::*;
    use std::sync::mpsc;
    use std::time::Duration;

    /// nu = z = 2^(2^62-2): nu + z rounded up overflows, so 1/scale must never become a zero panel width
    /// (Rusty round 3, old line 1922:40). The real code returns None at once; a zero width loops forever.
    #[test]
    fn anger_a_integral_huge_nu_and_z_finishes() {
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let Ok(mut cc) = Consts::new() else {
                return;
            };
            let big = one(192).ldexp_body((1i64 << 62) - 2, 192, N);
            let r = anger_a_integral(&big, &big, 192, &mut cc);
            let _ = tx.send(r.is_none());
        });
        assert_eq!(
            crate::test_time::wait_row(&rx, Duration::from_secs(10)).ok(),
            Some(true),
            "no None within 10 s"
        );
    }
}
