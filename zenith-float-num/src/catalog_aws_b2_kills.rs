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
