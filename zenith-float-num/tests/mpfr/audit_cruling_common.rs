//! Shared pieces of the audit c-ruling MPFR modules (`audit_cruling_mpfr`, `audit_cruling_r4_mpfr`): the golden
//! table `tests/contract/cruling_golden.tsv` (written by `tests/contract/gen_cruling_golden.py`, see its docstring)
//! and the parsers for its operands.

use crate::mpfr::shifted::{self as sh, Term};
use rug::Integer;
use zenith_float_num::{Consts, ExactComplex, ExactNum, RawKind, RawParts, RoundingMode, Sign};

pub type Res<T> = Result<T, Box<dyn std::error::Error>>;

pub const GOLDEN: &str = include_str!("../contract/cruling_golden.tsv");

pub const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

fn hex_to_words(h: &str) -> Res<Vec<u64>> {
    let h = h.trim_start_matches('0');
    let bytes = h.as_bytes();
    let mut words = Vec::new();
    let mut end = bytes.len();
    while end > 0 {
        let start = end.saturating_sub(16);
        let s = bytes
            .get(start..end)
            .and_then(|b| std::str::from_utf8(b).ok())
            .ok_or_else(|| format!("bad hex {h}"))?;
        words.push(u64::from_str_radix(s, 16)?);
        end = start;
    }
    Ok(words)
}

/// `0`, `-0`, or `[-]<hex>p<exp2>` (exact).
pub fn parse_real(t: &str) -> Res<ExactNum> {
    let (neg, body) = match t.strip_prefix('-') {
        Some(b) => (true, b),
        None => (false, t),
    };
    let mut v = if body == "0" {
        ExactNum::from_word(0, 64)
    } else {
        let (hex, e) = body
            .split_once('p')
            .ok_or_else(|| format!("bad real {t}"))?;
        let e2: i64 = e.parse()?;
        let words = hex_to_words(hex)?;
        let top = words.last().ok_or("empty mantissa")?;
        let bits = words.len() * 64 - top.leading_zeros() as usize;
        let mut m = Integer::new();
        for w in words.iter().rev() {
            m <<= 64;
            m += *w;
        }
        let width = words.len() * 64;
        m <<= u32::try_from(width - bits)?;
        let mut norm: Vec<u64> = Vec::with_capacity(words.len());
        for i in 0..words.len() {
            let w = Integer::from(&m >> u32::try_from(64 * i)?) & Integer::from(u64::MAX);
            norm.push(w.to_u64().ok_or("word")?);
        }
        let parts = RawParts {
            kind: RawKind::Finite,
            words: &norm,
            precision: width,
            negative: false,
            exponent: e2 + i64::try_from(bits)?,
            inexact: false,
            op_inexact: false,
        };
        ExactNum::from_raw_parts(&parts).map_err(|e| format!("{t}: {e:?}"))?
    };
    if neg {
        v.set_sign(Sign::Neg);
    }
    Ok(v)
}

pub fn parse_complex(t: &str) -> Res<ExactComplex> {
    let (re, im) = t
        .split_once(',')
        .ok_or_else(|| format!("bad complex {t}"))?;
    Ok(ExactComplex::new(parse_real(re)?, parse_real(im)?))
}

/// One golden row.
pub struct Row<'a> {
    pub id: &'a str,
    pub func: &'a str,
    pub p: usize,
    pub args: Vec<ExactComplex>,
    pub part: &'a str,
    pub term: Term,
}

pub fn rows(prefix: &str) -> Res<Vec<Row<'static>>> {
    let mut out = Vec::new();
    for line in GOLDEN
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        let [id, func, p, args, part, sign, mant, exp] = c.as_slice() else {
            return Err(format!("bad golden row {line}").into());
        };
        if !id.starts_with(prefix) {
            continue;
        }
        let m = Integer::from_str_radix(mant, 16)?;
        out.push(Row {
            id,
            func,
            p: p.parse()?,
            args: args.split(' ').map(parse_complex).collect::<Res<_>>()?,
            part,
            term: Term {
                m: if *sign == "-" { -m } else { m },
                k: i128::from(exp.parse::<i64>()?),
            },
        });
    }
    Ok(out)
}

pub fn eval(r: &Row, rm: RoundingMode, cc: &mut Consts) -> Res<ExactComplex> {
    let a = r.args.first().ok_or("no operand")?;
    let b = || r.args.get(1).ok_or("no second operand");
    Ok(match r.func {
        "c.ei" => a.ei(r.p, rm, cc),
        "c.li" => a.li(r.p, rm, cc),
        "c.elliptic_f" => a.elliptic_f(b()?, r.p, rm, cc),
        "c.elliptic_e" => a.elliptic_e(b()?, r.p, rm, cc),
        "c.elliptic_e_complete" => a.elliptic_e_complete(r.p, rm, cc),
        "c.elliptic_pi_complete" => a.elliptic_pi_complete(b()?, r.p, rm, cc),
        f => return Err(format!("unknown fn {f}").into()),
    })
}

/// The golden part against the MPFR-rounded reference. Complex results round at the word-rounded precision
/// `rp(p, 64)` (`round_p`) in every mode, `None` toward zero there; the golden's round-to-odd value at `p + 100`
/// bits rounds like the true value at that width.
pub fn check_row(r: &Row, got: &ExactComplex, rm: RoundingMode) -> Res<()> {
    let part = if r.part == "re" { got.re() } else { got.im() };
    let width = u32::try_from(r.p.div_ceil(64) * 64)?;
    let want = sh::ref_sum(
        &[Term {
            m: Integer::from(&r.term.m),
            k: r.term.k,
        }],
        width,
        rm,
    )?;
    sh::check(
        part,
        &want,
        false,
        &format!("{} {} p={} {rm:?} part {}", r.id, r.func, r.p, r.part),
    )
}
