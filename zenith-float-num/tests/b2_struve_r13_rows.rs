//! Struve H rows from Rusty's round-13 probes (~/pop-logs/rusty/2026-12-14/r13-struve-probes.log, src 0e7e296a).
//! Each row kills a survivor of the struve_h_positive / struve_tiny_z / far-underflow mutant list, or pins the
//! near-pole series bug (bug A):
//! - nu = 2600, z = 5000 and the four C rows (nu = 23297/2, 32001/2, 20001/2 at z near 2^11): the path choice
//!   mutants 1420:38, 1421:28, 1421:36, 1423:55, 1424:45 return NaN; 1501:19 ('2 * ez' to '2 + ez') is 1 ulp high
//!   on C_b and 105271 ulps off on C_d.
//! - nu = 1/4 at a 192-bit z just below 0.96: 1620:26 and 1620:43 accept v_lo without v_lo == v_hi (1 ulp low in
//!   Up and Down).
//! - nu = -49/2 + 2^-121, z = 0.984...: the term t_24 is 2^121 times t_23, so a tail bound from the next ratio
//!   alone misses it (bug A: 1 ulp off in Up and Down before the fix).
//! - z = nu = 2^24: 1424:62 ('&&' to '||') runs the Maclaurin series there for minutes.
//! - nu = 2^121 .. 2^200 at z = 1/2: H underflows; 1702 ('ex > 64' to '==') overflows the shift (debug panic).
//!
//! Gold: mpmath 1.3.0 struveh at 400 and 900 bits, both agree (ww/r13-gold.py, log 2026-12-14/1141-zfceil-r13gold.log).
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

/// sign * hex * 2^e, exact.
fn hexv(neg: bool, hex: &str, e: i64) -> ExactNum {
    let p = 4 * hex.len() + 64;
    let mut v = ExactNum::from_u64(0, p);
    for c in hex.chars() {
        // The tables hold hex literals only; a stray character would give a wrong value and fail the row.
        let d = c.to_digit(16).map_or(0, u64::from);
        v = v
            .ldexp(4, p, R::ToEven)
            .add(&ExactNum::from_u64(d, 64), p, R::ToEven);
    }
    let v = v.ldexp(e, p, R::ToEven);
    if neg {
        -v
    } else {
        v
    }
}

type Num = (bool, &'static str, i64);

/// Runs struve_h on a thread under the hang bound.
fn run(nu: Num, z: Num, p: usize, rm: R) -> Result<ExactNum, test_time::RowWait> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let nu = hexv(nu.0, nu.1, nu.2);
        let z = hexv(z.0, z.1, z.2);
        let _ = tx.send(z.struve_h(&nu, p, rm, &mut cc));
    });
    // Hang bound, not a speed claim: every row takes under 0.2 s in release on Pop.
    test_time::wait_row(&rx, Duration::from_secs(60))
}

/// (tag, nu, z, [ToEven, Up, Down] as (negative, 64-bit mantissa, exponent)); p = 64.
type Row = (&'static str, Num, Num, [(bool, u64, i64); 3]);

const ROWS: [Row; 7] = [
    (
        "E1 nu=2600 z=5000",
        (false, "A28", 0),
        (false, "1388", 0),
        [
            (false, 0xaefa_ea3a_82b5_ef16, 3527),
            (false, 0xaefa_ea3a_82b5_ef17, 3527),
            (false, 0xaefa_ea3a_82b5_ef16, 3527),
        ],
    ),
    (
        "C_a nu=23297/2 z=4095/2",
        (false, "5B01", -1),
        (false, "FFF", -1),
        [
            (false, 0xd2c8_20d1_81f7_6792, -24136),
            (false, 0xd2c8_20d1_81f7_6792, -24136),
            (false, 0xd2c8_20d1_81f7_6791, -24136),
        ],
    ),
    (
        "C_b nu=23297/2 z=2047",
        (false, "5B01", -1),
        (false, "7FF", 0),
        [
            (false, 0xc41f_a425_265c_9fbb, -24140),
            (false, 0xc41f_a425_265c_9fbb, -24140),
            (false, 0xc41f_a425_265c_9fba, -24140),
        ],
    ),
    (
        "C_c nu=32001/2 z=4095/2",
        (false, "7D01", -1),
        (false, "FFF", -1),
        [
            (false, 0xe0dc_a333_610a_50e2, -40453),
            (false, 0xe0dc_a333_610a_50e3, -40453),
            (false, 0xe0dc_a333_610a_50e2, -40453),
        ],
    ),
    (
        "C_d nu=20001/2 z=4095/2",
        (false, "4E21", -1),
        (false, "FFF", -1),
        [
            (false, 0xb701_dcf7_d3f4_95a4, -18531),
            (false, 0xb701_dcf7_d3f4_95a5, -18531),
            (false, 0xb701_dcf7_d3f4_95a4, -18531),
        ],
    ),
    (
        "E9 nu=1/4 z=0xF5C2..635*2^-194",
        (false, "1", -2),
        (
            false,
            "F5C28F5C28F5C28F05732BFDD3FEF0384B19F40A58F32635",
            -194,
        ),
        [
            (false, 0xb09d_f4e7_4bd3_fa4d, -67),
            (false, 0xb09d_f4e7_4bd3_fa4e, -67),
            (false, 0xb09d_f4e7_4bd3_fa4d, -67),
        ],
    ),
    (
        "bug A nu=-49/2+2^-121 z=0xFC00..8DED*2^-128",
        (true, "30FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", -121),
        (false, "FC0000000000000003C09D9EE6B98DED", -128),
        [
            (true, 0xcbcc_b6dc_bc8f_cbfd, -86),
            (true, 0xcbcc_b6dc_bc8f_cbfc, -86),
            (true, 0xcbcc_b6dc_bc8f_cbfd, -86),
        ],
    ),
];

#[test]
fn struve_h_r13_value_rows() {
    let mut bad = Vec::new();
    for (tag, nu, z, golds) in ROWS {
        for (rm, (s, m, e)) in [R::ToEven, R::Up, R::Down].into_iter().zip(golds) {
            let want = hexv(s, &format!("{m:X}"), e);
            match run(nu, z, 64, rm) {
                Ok(v) if v.compare(&want) == Some(0) => {}
                Ok(v) => bad.push(format!(
                    "{tag} {rm:?}: got {}",
                    format!("{v:?}").chars().take(160).collect::<String>()
                )),
                Err(w) => bad.push(format!("{tag} {rm:?}: no result ({w:?})")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

/// z = nu = 2^24 returns (today a refusal, NaN, in about 6 ms); the 1424:62 mutant sends it into a series of
/// about 2^24 terms.
#[test]
fn struve_h_z_eq_nu_2p24_returns() {
    let r = run((false, "1", 24), (false, "1", 24), 64, R::ToEven);
    assert!(r.is_ok(), "no result: {r:?}");
}

/// H_nu(1/2) for nu = 2^121 .. 2^200: log2 t0 is below -3e38 (mpmath, same log), far under min_positive, so
/// ToEven gives +0 and Up gives min_positive.
#[test]
fn struve_h_far_underflow_huge_nu() {
    let mut bad = Vec::new();
    for k in [121i64, 125, 128, 129, 200] {
        for rm in [R::ToEven, R::Up] {
            match run((false, "1", k), (false, "1", -1), 64, rm) {
                Ok(v) => {
                    let ok = match rm {
                        R::Up => v.compare(&ExactNum::min_positive(64)) == Some(0),
                        _ => v.is_zero() && !v.is_negative(),
                    };
                    if !ok {
                        bad.push(format!("nu=2^{k} {rm:?}: got {v:?}"));
                    }
                }
                Err(w) => bad.push(format!("nu=2^{k} {rm:?}: no result ({w:?})")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

const ZA: Num = (false, "FC0000000000000003C09D9EE6B98DED", -128);

/// (tag, nu, z, p, [ToEven, Up, Down] as (negative, mantissa hex, exponent)).
type SpikeRow = (&'static str, Num, Num, usize, [Num; 3]);

/// Negative nu where the 11.2.1 ratios cross a pole of Gamma(k + nu + 3/2) after the first terms
/// (struve_series_spike_tail): both sides of the pole, the crossing at k = 0, 1 and 23, a plain negative nu,
/// rho > 1/2 until past the crossing (z = 8), and a crossing 1000 terms out. p = 1, 64, 128. Gold: mpmath 1.3.0
/// struveh at 600 and 1500 bits, both agree (ww/spk-gold.py, log 2026-12-14/1144-zfceil-spkgold.log).
const SPIKE: [SpikeRow; 23] = [
    // Crossing 2^30 terms out: the spike bound must stop the series early (summing to the crossing is a hang).
    // Gold: ww/hang-gold.py, log 2026-12-14/1157-zfceil-hanggold.log.
    (
        "nu=-2^30-1/4 z=1",
        (true, "100000001", -2),
        (false, "1", 0),
        64,
        [
            (true, "AB17B5F0FB6BC4A9", 31736914452),
            (true, "AB17B5F0FB6BC4A9", 31736914452),
            (true, "AB17B5F0FB6BC4AA", 31736914452),
        ],
    ),
    (
        "nu=-2^30-1/4 z=4",
        (true, "100000001", -2),
        (false, "1", 2),
        64,
        [
            (true, "F1F6252263831195", 29589430805),
            (true, "F1F6252263831194", 29589430805),
            (true, "F1F6252263831195", 29589430805),
        ],
    ),
    (
        "pole -49/2+2^-121",
        (true, "30FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", -121),
        ZA,
        1,
        [(true, "1", -22), (true, "1", -23), (true, "1", -22)],
    ),
    (
        "pole -49/2+2^-121",
        (true, "30FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", -121),
        ZA,
        64,
        [
            (true, "CBCCB6DCBC8FCBFD", -86),
            (true, "CBCCB6DCBC8FCBFC", -86),
            (true, "CBCCB6DCBC8FCBFD", -86),
        ],
    ),
    (
        "pole -49/2+2^-121",
        (true, "30FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF", -121),
        ZA,
        128,
        [
            (true, "CBCCB6DCBC8FCBFCFFFFFA0828FE5EDB", -150),
            (true, "CBCCB6DCBC8FCBFCFFFFFA0828FE5EDB", -150),
            (true, "CBCCB6DCBC8FCBFCFFFFFA0828FE5EDC", -150),
        ],
    ),
    (
        "pole -49/2-2^-121",
        (true, "31000000000000000000000000000001", -121),
        ZA,
        1,
        [(false, "1", -22), (false, "1", -22), (false, "1", -23)],
    ),
    (
        "pole -49/2-2^-121",
        (true, "31000000000000000000000000000001", -121),
        ZA,
        64,
        [
            (false, "CBCCB6DCBC8FCBFD", -86),
            (false, "CBCCB6DCBC8FCBFE", -86),
            (false, "CBCCB6DCBC8FCBFD", -86),
        ],
    ),
    (
        "pole -49/2-2^-121",
        (true, "31000000000000000000000000000001", -121),
        ZA,
        128,
        [
            (false, "CBCCB6DCBC8FCBFD000011E78504E666", -150),
            (false, "CBCCB6DCBC8FCBFD000011E78504E667", -150),
            (false, "CBCCB6DCBC8FCBFD000011E78504E666", -150),
        ],
    ),
    (
        "pole -5/2+2^-60",
        (true, "27FFFFFFFFFFFFFFF", -60),
        (false, "1", 0),
        1,
        [(true, "1", 189), (true, "1", 188), (true, "1", 189)],
    ),
    (
        "pole -5/2+2^-60",
        (true, "27FFFFFFFFFFFFFFF", -60),
        (false, "1", 0),
        64,
        [
            (true, "D2A9A6DC4A23E85A", 125),
            (true, "D2A9A6DC4A23E859", 125),
            (true, "D2A9A6DC4A23E85A", 125),
        ],
    ),
    (
        "pole -5/2+2^-60",
        (true, "27FFFFFFFFFFFFFFF", -60),
        (false, "1", 0),
        128,
        [
            (true, "D2A9A6DC4A23E859B5D4F213CDC72150", 61),
            (true, "D2A9A6DC4A23E859B5D4F213CDC72150", 61),
            (true, "D2A9A6DC4A23E859B5D4F213CDC72151", 61),
        ],
    ),
    (
        "pole -3/2-2^-100",
        (true, "18000000000000000000000001", -100),
        (false, "1", -1),
        1,
        [(true, "1", -4), (true, "1", -4), (true, "1", -3)],
    ),
    (
        "pole -3/2-2^-100",
        (true, "18000000000000000000000001", -100),
        (false, "1", -1),
        64,
        [
            (true, "BBCE19C709CE2DF7", -67),
            (true, "BBCE19C709CE2DF6", -67),
            (true, "BBCE19C709CE2DF7", -67),
        ],
    ),
    (
        "pole -3/2-2^-100",
        (true, "18000000000000000000000001", -100),
        (false, "1", -1),
        128,
        [
            (true, "BBCE19C709CE2DF6F671097F66EF09DC", -131),
            (true, "BBCE19C709CE2DF6F671097F66EF09DB", -131),
            (true, "BBCE19C709CE2DF6F671097F66EF09DC", -131),
        ],
    ),
    (
        "nu=-117/16 z=1",
        (true, "75", -4),
        (false, "1", 0),
        1,
        [(false, "1", 13), (false, "1", 14), (false, "1", 13)],
    ),
    (
        "nu=-117/16 z=1",
        (true, "75", -4),
        (false, "1", 0),
        64,
        [
            (false, "819E2BDA4EA31ADA", -50),
            (false, "819E2BDA4EA31ADA", -50),
            (false, "819E2BDA4EA31AD9", -50),
        ],
    ),
    (
        "nu=-117/16 z=1",
        (true, "75", -4),
        (false, "1", 0),
        128,
        [
            (false, "819E2BDA4EA31AD9D00E7C905722A5E8", -114),
            (false, "819E2BDA4EA31AD9D00E7C905722A5E9", -114),
            (false, "819E2BDA4EA31AD9D00E7C905722A5E8", -114),
        ],
    ),
    (
        "nu=-41/2+2^-80 z=8 (rho>1/2 past the pole)",
        (true, "28FFFFFFFFFFFFFFFFFFFF", -80),
        (false, "1", 3),
        1,
        [(false, "1", 75), (false, "1", 76), (false, "1", 75)],
    ),
    (
        "nu=-41/2+2^-80 z=8 (rho>1/2 past the pole)",
        (true, "28FFFFFFFFFFFFFFFFFFFF", -80),
        (false, "1", 3),
        64,
        [
            (false, "AB0290CD9BD3B676", 12),
            (false, "AB0290CD9BD3B677", 12),
            (false, "AB0290CD9BD3B676", 12),
        ],
    ),
    (
        "nu=-41/2+2^-80 z=8 (rho>1/2 past the pole)",
        (true, "28FFFFFFFFFFFFFFFFFFFF", -80),
        (false, "1", 3),
        128,
        [
            (false, "AB0290CD9BD3B67629C63A68F867120C", -52),
            (false, "AB0290CD9BD3B67629C63A68F867120D", -52),
            (false, "AB0290CD9BD3B67629C63A68F867120C", -52),
        ],
    ),
    (
        "nu=-4001/4 z=1",
        (true, "FA1", -2),
        (false, "1", 0),
        1,
        [(true, "1", 9514), (true, "1", 9514), (true, "1", 9515)],
    ),
    (
        "nu=-4001/4 z=1",
        (true, "FA1", -2),
        (false, "1", 0),
        64,
        [
            (true, "94777BC7070E809A", 9451),
            (true, "94777BC7070E8099", 9451),
            (true, "94777BC7070E809A", 9451),
        ],
    ),
    (
        "nu=-4001/4 z=1",
        (true, "FA1", -2),
        (false, "1", 0),
        128,
        [
            (true, "94777BC7070E8099CC25F11AEF58972A", 9387),
            (true, "94777BC7070E8099CC25F11AEF589729", 9387),
            (true, "94777BC7070E8099CC25F11AEF58972A", 9387),
        ],
    ),
];

#[test]
fn struve_h_negative_nu_pole_crossing() {
    let mut bad = Vec::new();
    for (tag, nu, z, p, golds) in SPIKE {
        for (rm, g) in [R::ToEven, R::Up, R::Down].into_iter().zip(golds) {
            match run(nu, z, p, rm) {
                Ok(v) if v.compare(&hexv(g.0, g.1, g.2)) == Some(0) => {}
                Ok(v) => bad.push(format!(
                    "{tag} p={p} {rm:?}: got {}",
                    format!("{v:?}").chars().take(160).collect::<String>()
                )),
                Err(w) => bad.push(format!("{tag} p={p} {rm:?}: no result ({w:?})")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
