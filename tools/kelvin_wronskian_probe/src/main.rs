//! Prints ber/bei/ker/kei at (nu, x) and (nu + 1, x) from the library, p bits ToEven, as `func nu_tag neg M E`
//! (finite, value (-1)^neg M 2^E) or `func nu_tag KIND neg`. usage: kelvin-wronskian p nu_m nu_e x_m x_e
#![forbid(unsafe_code)]
use zenith_float_num::{Consts, ExactNum, RawKind, RoundingMode, Sign};

fn spec(m: i128, e: i64) -> ExactNum {
    let mut v = ExactNum::from_word(u64::try_from(m.unsigned_abs()).expect("m fits"), 64);
    if e != 0 {
        v = v.ldexp(e, 64, RoundingMode::None);
    }
    if m < 0 {
        v.set_sign(Sign::Neg);
    }
    v
}

fn show(tag: &str, v: &ExactNum) {
    let rp = v.as_raw_parts();
    match rp.kind {
        RawKind::Finite => {
            let mut s = String::new();
            for w in rp.words.iter().rev() {
                s.push_str(&format!("{w:016x}"));
            }
            println!("{tag} {} {} {}", rp.negative, s, rp.exponent - rp.precision as i64);
        }
        k => println!("{tag} {k:?} {} {:?}", rp.negative, v.err()),
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let p: usize = a[1].parse().expect("p");
    let (nm, ne, xm, xe): (i128, i64, i128, i64) =
        (a[2].parse().expect("nu_m"), a[3].parse().expect("nu_e"), a[4].parse().expect("x_m"), a[5].parse().expect("x_e"));
    let x = spec(xm, xe);
    let nu = spec(nm, ne);
    let nu1 = ExactNum::add_ref(&nu, &ExactNum::from_word(1, 64), 128, RoundingMode::ToEven);
    let mut c = Consts::new().expect("consts");
    let rm = RoundingMode::ToEven;
    for (t, n) in [("nu", &nu), ("nu1", &nu1)] {
        show(&format!("ber {t}"), &x.kelvin_ber_nu(n, p, rm, &mut c));
        show(&format!("bei {t}"), &x.kelvin_bei_nu(n, p, rm, &mut c));
        show(&format!("ker {t}"), &x.kelvin_ker_nu(n, p, rm, &mut c));
        show(&format!("kei {t}"), &x.kelvin_kei_nu(n, p, rm, &mut c));
    }
}
