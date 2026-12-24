// Shared rows and the exact-rounding gold for the integer constructor tests at p below the type width.
// The u8/i8 rows (every value, p 1..=8, every non-None mode) come from Python exact rounding (ww/int-ctor-gold.py).
// The wide grid is built here and checked against the same script by row count and an order-free hash.

use std::collections::BTreeSet;
use std::ops::Neg;
use zenith_float_num::{ExactNum, RoundingMode};

pub const TYPES: [(&str, u32, bool); 10] = [
    ("u8", 8, false),
    ("i8", 8, true),
    ("u16", 16, false),
    ("i16", 16, true),
    ("u32", 32, false),
    ("i32", 32, true),
    ("u64", 64, false),
    ("i64", 64, true),
    ("u128", 128, false),
    ("i128", 128, true),
];
pub const MODES: [&str; 6] = ["Up", "Down", "ToZero", "FromZero", "ToEven", "ToOdd"];

pub fn mode(m: &str) -> RoundingMode {
    match m {
        "Up" => RoundingMode::Up,
        "Down" => RoundingMode::Down,
        "ToZero" => RoundingMode::ToZero,
        "FromZero" => RoundingMode::FromZero,
        "ToEven" => RoundingMode::ToEven,
        _ => RoundingMode::ToOdd,
    }
}

pub struct Row {
    pub t: &'static str,
    pub neg: bool,
    pub mag: u128,
    pub p: usize,
    pub m: &'static str,
    pub gneg: bool,
    pub gmag: u128,
    pub inexact: bool,
}

fn bitlen(a: u128) -> u32 {
    128 - a.leading_zeros()
}

/// Exact rounding of -1^neg * a to p bits; None when the result is 2^128 or more.
pub fn round(neg: bool, a: u128, p: u32, m: &str) -> Option<(u128, bool)> {
    let n = bitlen(a);
    if n <= p {
        return Some((a, false));
    }
    let sh = n - p;
    let q = a >> sh;
    let r = a & ((1u128 << sh) - 1);
    let h = 1u128 << (sh - 1);
    let up = r != 0
        && match m {
            "Up" => !neg,
            "Down" => neg,
            "FromZero" => true,
            "ToEven" => r > h || (r == h && q & 1 == 1),
            "ToOdd" => r > h || (r == h && q & 1 == 0),
            _ => false,
        };
    let q = if up { q + 1 } else { q };
    let g = q.checked_shl(sh)?;
    if bitlen(q) + sh > 128 {
        return None;
    }
    Some((g, r != 0))
}

fn fnv(s: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h = (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
    }
    h
}

fn text(neg: bool, mag: u128) -> String {
    if neg && mag != 0 {
        format!("-{mag}")
    } else {
        format!("{mag}")
    }
}

pub fn grid() -> Vec<Row> {
    let mut set = BTreeSet::new();
    for (ti, &(_, w, sg)) in TYPES.iter().enumerate() {
        let hi_pos: u128 = if sg { (1u128 << (w - 1)) - 1 } else { u128::MAX >> (128 - w) };
        let lo_neg: u128 = if sg { 1u128 << (w - 1) } else { 0 };
        for p in 1u32..=64 {
            let mut xs: BTreeSet<(bool, u128)> = BTreeSet::new();
            xs.insert((false, 0));
            xs.insert((false, 1));
            xs.insert((false, hi_pos));
            if sg {
                xs.insert((true, lo_neg));
            }
            for k in [1, p - 1, p, p + 1, w - 2, w - 1, 63] {
                if k >= 1 && k < w {
                    for v in [(1u128 << k) - 1, 1u128 << k, (1u128 << k) + 1] {
                        xs.insert((false, v));
                    }
                }
            }
            for &(n0, x) in &xs {
                for neg in [n0, !n0] {
                    let ok = if x == 0 {
                        !neg
                    } else if neg {
                        x <= lo_neg
                    } else {
                        x <= hi_pos
                    };
                    let excluded = !sg && w == 128 && !neg && x == hi_pos;
                    if ok && !excluded {
                        for mi in 0..6 {
                            set.insert((ti, neg, x, p, mi));
                        }
                    }
                }
            }
        }
    }
    let mut rows = Vec::new();
    let mut sum: u64 = 0;
    for (ti, neg, x, p, mi) in set {
        let (t, _, _) = TYPES[ti];
        let m = MODES[mi];
        let Some((g, ix)) = round(neg, x, p, m) else {
            continue;
        };
        let line = format!(
            "{t} {} {p} {m} {} {}",
            text(neg, x),
            text(neg, g),
            u8::from(ix)
        );
        sum = sum.wrapping_add(fnv(&line));
        rows.push(Row {
            t,
            neg,
            mag: x,
            p: p as usize,
            m,
            gneg: neg,
            gmag: g,
            inexact: ix,
        });
    }
    assert_eq!(
        rows.len(),
        81_532,
        "grid row count differs from ww/int-ctor-gold.py"
    );
    assert_eq!(
        sum, 0x341d_f5f1_3dc1_19c6,
        "grid hash differs from ww/int-ctor-gold.py"
    );
    rows
}

pub fn exhaustive() -> Vec<Row> {
    let data = include_str!("../b2_int_ctor_low_p.txt");
    let mut rows = Vec::new();
    for line in data.lines() {
        let f: Vec<&str> = line.split(' ').collect();
        let t = TYPES
            .iter()
            .find(|x| x.0 == f[0])
            .map(|x| x.0)
            .unwrap_or("u8");
        let v: i128 = f[1].parse().unwrap_or(0);
        let g: i128 = f[4].parse().unwrap_or(0);
        let m = MODES.iter().copied().find(|x| *x == f[3]).unwrap_or("Up");
        rows.push(Row {
            t,
            neg: v < 0,
            mag: v.unsigned_abs(),
            p: f[2].parse().unwrap_or(0),
            m,
            gneg: g < 0,
            gmag: g.unsigned_abs(),
            inexact: f[5] == "1",
        });
    }
    assert_eq!(rows.len(), 24_576);
    rows
}

pub fn signed(neg: bool, mag: u128) -> i128 {
    if neg {
        (mag as i128).wrapping_neg()
    } else {
        mag as i128
    }
}

pub fn gold(r: &Row) -> ExactNum {
    let v = ExactNum::from_u128(r.gmag, 128);
    if r.gneg {
        v.neg()
    } else {
        v
    }
}

/// Checks one constructed value; returns a message on mismatch.
pub fn check(r: &Row, got: &ExactNum, api: &str) -> Option<String> {
    let want = gold(r);
    let same = got.compare(&want) == Some(0) && got.is_negative() == want.is_negative();
    if same && got.inexact() == r.inexact {
        None
    } else {
        Some(format!(
            "{api} {} {}{} p={} {}: got {:?} inexact={} want {}{} inexact={}",
            r.t,
            if r.neg { "-" } else { "" },
            r.mag,
            r.p,
            r.m,
            got,
            got.inexact(),
            if r.gneg { "-" } else { "" },
            r.gmag,
            r.inexact
        ))
    }
}
