#!/usr/bin/env python3
"""Mutation check for the dist kernels: apply each mutant, require the dist suites to fail.

Manifest ids and kill rows live in zenith-float-num/tests/dist_mutant_kills.rs.
Each mutant is one exact text replacement in zenith-float-num/src/dist.rs; the
file is restored after every mutant (and on failure). Refuses to run with a
dirty dist.rs. A mutant whose replacement does not apply exactly once, or
whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 scripts/check_dist_mutants.py [--only D07]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / "zenith-float-num" / "src" / "dist.rs"
SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--lib", "--test", "dist_mpmath", "--test", "dist_mutant_kills",
    "--", "dist",
]

MUTANTS = [
    ("D01", """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let am1""",
     """        if below_zero(self) || self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let am1"""),
    ("D02", "if below_zero(self) || gt_one(self, p) {", "if below_zero(self) {"),
    ("D03", """        if below_zero(lambda) || lambda.is_inf() {
            return dist_nan();
        }
        if !nn_int(self) {
            return zero_at(p);
        }""",
     """        if below_zero(lambda) || lambda.is_inf() {
            return dist_nan();
        }
        if !nn_int(self) {
            return dist_nan();
        }"""),
    ("D04", "if !nn_int(self) || matches!(self.compare(n), Some(c) if c > 0) {",
     "if !nn_int(self) {"),
    ("D05", """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let s =""",
     """        if below_zero(self) {
            return one_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let s ="""),
    ("D06", ".gammainc_upper_body(&t, pw, none, cc)", ".gammainc_body(&t, pw, none, cc)"),
    ("D07", "let t = ExactNum::div_ref_body(self, beta, pw, none);",
     "let t = ExactNum::mul_ref_body(self, beta, pw, none);"),
    ("D08", "alpha\n            .betainc_body(beta, self, pw, RoundingMode::None, cc)",
     "beta\n            .betainc_body(alpha, self, pw, RoundingMode::None, cc)"),
    ("D09", """        if below_zero(self) {
            half_ib.set_prec_val(p, rm)
        } else {""",
     """        if !below_zero(self) {
            half_ib.set_prec_val(p, rm)
        } else {"""),
    ("D10", "let half_nu = ExactNum::div_ref_body(nu, &two, pw, none);",
     "let half_nu = ExactNum::div_ref_body(nu, &one_at(pw), pw, none);"),
    ("D11", """        let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);
        kp1.gammainc_upper_body(lambda, pw, none, cc)""",
     """        let kp1 = self.floor_ref();
        kp1.gammainc_upper_body(lambda, pw, none, cc)"""),
    ("D12", "kp1.gammainc_upper_body(lambda, pw, none, cc)",
     "kp1.gammainc_body(lambda, pw, none, cc)"),
    ("D13", "a.betainc_body(&b, &x, pw, none, cc)", "b.betainc_body(&a, &x, pw, none, cc)"),
    ("D14", "let x = one_at(pw).sub_body(prob, pw, none);",
     "let x = zero_at(pw).add_body(prob, pw, none);"),
    ("D15", "lx.neg().expm1_body(pw, none, cc).neg()", "lx.expm1_body(pw, none, cc).neg()"),
    ("D16", "ExactNum::mul_ref_body(lambda, &lx.neg().exp_body(pw, none, cc), p, rm)",
     "ExactNum::mul_ref_body(&one_at(pw), &lx.neg().exp_body(pw, none, cc), p, rm)"),
    ("D17", """        let pw = work_p(p);
        let width = ExactNum::sub_ref_body(b, a, pw, RoundingMode::None);
        one_at(pw).div_body(&width, p, rm)""",
     """        let pw = work_p(p);
        let width = ExactNum::add_ref_body(b, a, pw, RoundingMode::None);
        one_at(pw).div_body(&width, p, rm)"""),
    ("D18", "let num = ExactNum::sub_ref_body(self, a, pw, none);",
     "let num = ExactNum::sub_ref_body(self, &zero_at(pw), pw, none);"),
    ("D19", "let expo = one_at(pw).neg().add_body(&half_k, pw, none);",
     "let expo = zero_at(pw).add_body(&half_k, pw, none);"),
    ("D20", "x.is_negative() && !x.is_zero()", "x.is_negative()"),
    ("D21", """        if self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = ExactNum::from_u8_body(1, pw);""",
     """        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = ExactNum::from_u8_body(1, pw);"""),
    ("D22", "matches!(k.compare(n), Some(c) if c >= 0)", "matches!(k.compare(n), Some(c) if c > 0)"),
    ("D23", """        let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);
        kp1.gammainc_upper_body(lambda, pw, none, cc)""",
     """        let kp1 = one_at(pw).add_body(self, pw, none);
        kp1.gammainc_upper_body(lambda, pw, none, cc)"""),
    ("D24", """        if gt_one(self, p) {
            return one_at(p);
        }""",
     """        if gt_one(self, p) {
            return zero_at(p);
        }"""),
    ("D25", """        if matches!(self.compare(b), Some(c) if c >= 0) {
            return one_at(p);
        }""",
     """        if matches!(self.compare(b), Some(c) if c >= 0) {
            return zero_at(p);
        }"""),
    ("D26", """        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t =""",
     """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t ="""),
    ("D27", """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match d1.compare""",
     """        if below_zero(self) || self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return match d1.compare"""),
    ("D28", """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let half_d1 = ExactNum::div_ref_body(d1, &two, pw, none);""",
     """        if below_zero(self) {
            return one_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let half_d1 = ExactNum::div_ref_body(d1, &two, pw, none);"""),
    ("D29", """        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let half_d1 = ExactNum::div_ref_body(d1, &two, pw, none);""",
     """        if self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let half_d1 = ExactNum::div_ref_body(d1, &two, pw, none);"""),
    ("D30", "let ratio = ExactNum::div_ref_body(d1, d2, pw, none);",
     "let ratio = ExactNum::div_ref_body(d2, d1, pw, none);"),
    ("D31", "half_d1\n                .betainc_body(&half_d2, &z, pw, none, cc)",
     "half_d2\n                .betainc_body(&half_d1, &z, pw, none, cc)"),
    ("D32", """            let tail = half_d2.betainc_body(&half_d1, &w, pw, none, cc);
            one_at(pw).sub_body(&tail, p, rm)""",
     """            let tail = half_d2.betainc_body(&half_d1, &w, pw, none, cc);
            tail.set_prec_val(p, rm)"""),
    ("D33", "let expo = one_at(pw).neg().add_body(&half_d1, pw, none);",
     "let expo = zero_at(pw).add_body(&half_d1, pw, none);"),
    ("D34", "let z = ExactNum::div_ref_body(&d1x, &denom, pw, none);",
     "let z = ExactNum::div_ref_body(self, &denom, pw, none);"),
    ("D35", """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match d1.compare""",
     """        if self.is_negative() || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match d1.compare"""),
    ("D36", """        if !finite_pos(d1) || !finite_pos(d2) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }""",
     """        if below_zero(self) {
            return zero_at(p);
        }"""),
    ("D37", """        if !finite_pos(d1) || !finite_pos(d2) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() {""",
     """        if below_zero(self) || self.is_inf() {"""),
    ("D38", "let base = one_at(pw).add_body(&ExactNum::mul_ref_body(&ratio, self, pw, none), pw, none);",
     "let base = zero_at(pw).add_body(&ExactNum::mul_ref_body(&ratio, self, pw, none), pw, none);"),
    ("D39", """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match k.compare(&one_at(p)) {""",
     """        if below_zero(self) || self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return match k.compare(&one_at(p)) {"""),
    ("D40", "let km1 = ExactNum::sub_ref_body(k, &one_at(pw), pw, none);",
     "let km1 = ExactNum::add_ref_body(k, &one_at(pw), pw, none);"),
    ("D41", """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = ExactNum::div_ref_body(self, lambda, pw, none);""",
     """        if below_zero(self) {
            return one_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = ExactNum::div_ref_body(self, lambda, pw, none);"""),
    ("D42", """        t.pow_body(k, pw, none, cc)
            .neg()
            .expm1_body(pw, none, cc)""",
     """        t.pow_body(k, pw, none, cc)
            .expm1_body(pw, none, cc)"""),
    ("D43", """        if below_zero(self) || self.is_zero() || self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let z = self.ln_body(pw, none, cc)""",
     """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let z = self.ln_body(pw, none, cc)"""),
    ("D44", """        let den = ExactNum::mul_ref_body(
            self,
            &ExactNum::mul_ref_body(sigma, &root_two_pi, pw, none),""",
     """        let den = ExactNum::mul_ref_body(
            &one_at(pw),
            &ExactNum::mul_ref_body(sigma, &root_two_pi, pw, none),"""),
    ("D45", """        if below_zero(self) || self.is_zero() {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let lx = self.ln_body(pw, RoundingMode::None, cc);""",
     """        if below_zero(self) || self.is_zero() {
            return one_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let lx = self.ln_body(pw, RoundingMode::None, cc);"""),
    ("D46", "lx.normal_cdf_body(mu, sigma, p, rm, cc)", "lx.normal_cdf_body(sigma, mu, p, rm, cc)"),
    ("D47", """        if self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let z = ExactNum::sub_ref_body(self, x0, pw, none).div_body(gamma, pw, none);""",
     """        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let z = ExactNum::sub_ref_body(self, x0, pw, none).div_body(gamma, pw, none);"""),
    ("D48", "&one_at(pw).add_body(&z.sqr_body(pw, none), pw, none)",
     "&zero_at(pw).add_body(&z.sqr_body(pw, none), pw, none)"),
    ("D49", """            let tail = one_at(pw)
                .div_body(&z, pw, none)
                .atan_body(pw, none, cc)
                .div_body(&pi, pw, none);
            one_at(pw).sub_body(&tail, p, rm)""",
     """            let tail = one_at(pw)
                .div_body(&z, pw, none)
                .atan_body(pw, none, cc)
                .div_body(&pi, pw, none);
            tail.set_prec_val(p, rm)"""),
    ("D50", """            one_at(pw)
                .neg()
                .div_body(&z, pw, none)""",
     """            one_at(pw).div_body(&z, pw, none)"""),
    ("D51", """        let d = ExactNum::sub_ref_body(self, mu, pw, none)
            .abs_ref()
            .div_body(b, pw, none);""",
     """        let d = ExactNum::sub_ref_body(self, mu, pw, none).div_body(b, pw, none);"""),
    ("D52", "num.div_body(&ExactNum::from_u8_body(2, pw).mul_body(b, pw, none), p, rm)",
     "num.div_body(&ExactNum::from_u8_body(1, pw).mul_body(b, pw, none), p, rm)"),
    ("D53", """        if below_zero(&z) {
            z.exp_body(pw, none, cc).div_body(&two, p, rm)""",
     """        if below_zero(&z) {
            z.neg().exp_body(pw, none, cc).div_body(&two, p, rm)"""),
    ("D54", """            let tail = z.neg().exp_body(pw, none, cc).div_body(&two, pw, none);
            one_at(pw).sub_body(&tail, p, rm)""",
     """            let tail = z.neg().exp_body(pw, none, cc).div_body(&two, pw, none);
            tail.set_prec_val(p, rm)"""),
    ("D55", """        let e = if below_zero(&z) {
            z.exp_body(pw, none, cc)
        } else {
            z.neg().exp_body(pw, none, cc)
        };""",
     """        let e = if below_zero(&z) {
            z.neg().exp_body(pw, none, cc)
        } else {
            z.exp_body(pw, none, cc)
        };"""),
    ("D56", "&one_at(pw).add_body(&e, pw, none).sqr_body(pw, none)",
     "&one_at(pw).add_body(&e, pw, none)"),
    ("D57", """            let den = one_at(pw).add_body(&e, pw, none);
            e.div_body(&den, p, rm)""",
     """            let den = one_at(pw).add_body(&e, pw, none);
            one_at(pw).div_body(&den, p, rm)"""),
    ("D58", """            let e = z.neg().exp_body(pw, none, cc);
            one_at(pw).div_body(&one_at(pw).add_body(&e, pw, none), p, rm)""",
     """            let e = z.neg().exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            e.div_body(&den, p, rm)"""),
    ("D59", """        if self.is_inf() || self.compare(xm) == Some(-1) {
            return zero_at(p);
        }""",
     """        if self.is_inf() || self.compare(xm) == Some(-1) {
            return one_at(p);
        }"""),
    ("D60", "let ap1 = ExactNum::add_ref_body(alpha, &one_at(pw), pw, none);",
     "let ap1 = ExactNum::add_ref_body(alpha, &zero_at(pw), pw, none);"),
    ("D61", """        if self.compare(xm) == Some(-1) {
            return zero_at(p);
        }
        if self.compare(xm) == Some(0) {""",
     """        if self.compare(xm) == Some(-1) {
            return one_at(p);
        }
        if self.compare(xm) == Some(0) {"""),
    ("D62", "u.log1p_body(pw, none, cc)", "u.ln_body(pw, none, cc)"),
    ("D63", """        if below_zero(self) || self.is_inf() || self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let sig2 = sigma.sqr_body(pw, none);""",
     """        if below_zero(self) || self.is_inf() || self.is_zero() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let sig2 = sigma.sqr_body(pw, none);"""),
    ("D64", "let head = ExactNum::div_ref_body(self, &sig2, pw, none);",
     "let head = ExactNum::div_ref_body(self, sigma, pw, none);"),
    ("D65", """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let sig2 = sigma.sqr_body(pw, none);""",
     """        if below_zero(self) {
            return one_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let sig2 = sigma.sqr_body(pw, none);"""),
    ("D66", """        let t = self.sqr_body(pw, none).div_body(
            &ExactNum::from_u8_body(2, pw).mul_body(&sig2, pw, none),
            pw,
            none,
        );
        t.neg().expm1_body(pw, none, cc)""",
     """        let t = self.sqr_body(pw, none).div_body(
            &ExactNum::from_u8_body(1, pw).mul_body(&sig2, pw, none),
            pw,
            none,
        );
        t.neg().expm1_body(pw, none, cc)"""),
    ("D67", "let tail = ExactNum::mul_ref_body(self, &lq, pw, none).exp_body(pw, none, cc);",
     "let tail = ExactNum::mul_ref_body(&one_at(pw), &lq, pw, none).exp_body(pw, none, cc);"),
    ("D68", "ExactNum::mul_ref_body(prob, &tail, p, rm)",
     "ExactNum::mul_ref_body(&one_at(pw), &tail, p, rm)"),
    ("D69", """        let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);
        let lq = prob.neg_ref().log1p_body(pw, none, cc);""",
     """        let kp1 = self.floor_ref();
        let lq = prob.neg_ref().log1p_body(pw, none, cc);"""),
    ("D70", """        kp1.mul_body(&lq, pw, none)
            .expm1_body(pw, none, cc)
            .neg()
            .set_prec_val(p, rm)""",
     """        kp1.mul_body(&lq, pw, none)
            .expm1_body(pw, none, cc)
            .set_prec_val(p, rm)"""),
    ("D71", ".sub_body(&r.ln_gamma_body(pw, none, cc), pw, none)",
     ".add_body(&r.ln_gamma_body(pw, none, cc), pw, none)"),
    ("D72", "let lp = ExactNum::mul_ref_body(r, &prob.ln_body(pw, none, cc), pw, none);",
     "let lp = ExactNum::mul_ref_body(self, &prob.ln_body(pw, none, cc), pw, none);"),
    ("D73", "r.betainc_body(&kp1, prob, pw, none, cc)",
     "kp1.betainc_body(r, prob, pw, none, cc)"),
    ("D74", """        let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);
        r.betainc_body(&kp1, prob, pw, none, cc)""",
     """        let kp1 = self.floor_ref();
        r.betainc_body(&kp1, prob, pw, none, cc)"""),
    ("D75", "binom_mul(successes, self, pw)", "binom_mul(draws, self, pw)"),
    ("D76", ".div_body(&binom_mul(population, draws, pw), p, rm)",
     ".div_body(&binom_mul(population, successes, pw), p, rm)"),
    ("D77", "let num = ExactNum::sub_ref_body(successes, &k, pw, none)",
     "let num = ExactNum::sub_ref_body(draws, &k, pw, none)"),
    ("D78", "let den_tail = ExactNum::sub_ref_body(&failures, draws, pw, none)",
     "let den_tail = ExactNum::sub_ref_body(&failures, successes, pw, none)"),
    ("D79", """        if prob.compare(&one_at(p)) == Some(0) {
            return if self.is_zero() { one_at(p) } else { zero_at(p) };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let lq = prob.neg_ref().log1p_body(pw, none, cc);""",
     """        if prob.compare(&one_at(p)) == Some(0) {
            return if self.is_zero() { zero_at(p) } else { one_at(p) };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let lq = prob.neg_ref().log1p_body(pw, none, cc);"""),
    ("D80", "|| matches!(self.compare(hi), Some(c) if c > 0)",
     "|| matches!(self.compare(hi), Some(c) if c < 0)"),
    ("D81", """        if matches!(k_top.compare(hi), Some(c) if c >= 0) {
            return one_at(p);
        }""",
     """        if matches!(k_top.compare(hi), Some(c) if c >= 0) {
            return zero_at(p);
        }"""),
    ("D82", """        if !finite_pos(r) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if !nn_int(self) {""",
     """        if below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if !nn_int(self) {"""),
    ("D83", """        let width = ExactNum::sub_ref_body(b, a, pw, none);
        let offset = ExactNum::mul_ref_body(self, &width, pw, none);""",
     """        let width = ExactNum::add_ref_body(b, a, pw, none);
        let offset = ExactNum::mul_ref_body(self, &width, pw, none);"""),
    ("D84", "return ExactNum::add_ref_body(b, &zero_at(work_p(p)), p, rm);", "return ExactNum::add_ref_body(a, &zero_at(work_p(p)), p, rm);"),
    ("D85", """        let t = self.neg_ref().log1p_body(pw, none, cc).neg();
        t.div_body(lambda, p, rm)""",
     """        let t = self.neg_ref().log1p_body(pw, none, cc);
        t.div_body(lambda, p, rm)"""),
    ("D86", """        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = self.neg_ref().log1p_body(pw, none, cc).neg();
        t.div_body(lambda, p, rm)""",
     """        if self.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = self.neg_ref().log1p_body(pw, none, cc).neg();
        t.div_body(lambda, p, rm)"""),
    ("D87", "let inv_k = one_at(pw).div_body(k, pw, none);", "let inv_k = k.exact_copy_ext();"),
    ("D88", "ExactNum::mul_ref_body(lambda, &t.pow_body(&inv_k, pw, none, cc), p, rm)", "ExactNum::div_ref_body(lambda, &t.pow_body(&inv_k, pw, none, cc), p, rm)"),
    ("D89", "let root = ExactNum::from_u8_body(2, pw)", "let root = ExactNum::from_u8_body(1, pw)"),
    ("D90", "ExactNum::mul_ref_body(sigma, &root, p, rm)", "root.set_prec_val(p, rm)"),
    ("D91", "ExactNum::mul_ref_body(xm, &t.exp_body(pw, none, cc), p, rm)", "ExactNum::mul_ref_body(xm, &t.neg().exp_body(pw, none, cc), p, rm)"),
    ("D92", "return ExactNum::add_ref_body(xm, &zero_at(work_p(p)), p, rm);", "return zero_at(p);"),
    ("D93", """            self.ln_body(pw, none, cc)
                .sub_body(&self.neg_ref().log1p_body(pw, none, cc), pw, none)""",
     """            self.neg_ref()
                .log1p_body(pw, none, cc)
                .sub_body(&self.ln_body(pw, none, cc), pw, none)"""),
    ("D94", """            let r = ExactNum::sub_ref_body(&one_at(pw), self, pw, none);
            let ln_r = r.ln_body(pw, none, cc);""",
     """            let r = self.exact_copy_ext();
            let ln_r = r.ln_body(pw, none, cc);"""),
    ("D95", "            two_q.ln_body(pw, none, cc)", "            self.ln_body(pw, none, cc)"),
    ("D96", "                two_r.ln_body(pw, none, cc).neg()", "                two_r.ln_body(pw, none, cc)"),
    ("D97", """            let t = pi.mul_body(self, pw, none).tan_body(pw, none, cc);
            one.div_body(&t, pw, none).neg()""",
     """            let t = pi.mul_body(self, pw, none).tan_body(pw, none, cc);
            one.div_body(&t, pw, none)"""),
    ("D98", "let scaled = ExactNum::mul_ref_body(gamma, &z, pw, none);", "let scaled = z.set_prec_val(pw, none);"),
    ("D99", """        let offset = ExactNum::mul_ref_body(sigma, &z, pw, none);
        if upper {
            ExactNum::add_ref_body(mu, &offset, p, rm)""",
     """        let offset = ExactNum::mul_ref_body(sigma, &z, pw, none);
        if upper {
            ExactNum::sub_ref_body(mu, &offset, p, rm)"""),
    ("D100", """    pub(crate) fn normal_quantile_body(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || sigma.is_nan() {
            return NAN;
        }
        if mu.is_inf() || !finite_pos(sigma) {""",
     """    pub(crate) fn normal_quantile_body(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || sigma.is_nan() {
            return NAN;
        }
        if !finite_pos(sigma) {"""),
    ("D101", "t.exp_body(p, rm, cc)", "t.neg_ref().exp_body(p, rm, cc)"),
    ("D102", "ExactNum::mul_ref_body(beta, &y.exp_body(pw, none, cc), p, rm)",
     "ExactNum::div_ref_body(beta, &y.exp_body(pw, none, cc), p, rm)"),
    ("D103", "let y = gamma_inv_log(alpha, &r, upper, pw, cc);",
     "let y = gamma_inv_log(alpha, &r, !upper, pw, cc);"),
    ("D104", "ExactNum::mul_ref_body(&two, &y.exp_body(pw, none, cc), p, rm)",
     "ExactNum::mul_ref_body(&one_at(pw), &y.exp_body(pw, none, cc), p, rm)"),
    ("D105", "let a = ExactNum::div_ref_body(k, &two, pw, none);",
     "let a = ExactNum::div_ref_body(k, &one_at(pw), pw, none);"),
    ("D106", """        if self.compare(&one_at(p)) == Some(0) {
            return one_at(p);
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let (r, upper) = tail_split(self, pw);
        let y = beta_inv_logit(alpha, beta, &r, upper, pw, cc);""",
     """        if self.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let (r, upper) = tail_split(self, pw);
        let y = beta_inv_logit(alpha, beta, &r, upper, pw, cc);"""),
    ("D107", "let y = beta_inv_logit(alpha, beta, &r, upper, pw, cc);",
     "let y = beta_inv_logit(alpha, beta, &r, !upper, pw, cc);"),
    ("D108", """        if upper {
            mag
        } else {
            mag.neg()
        }""",
     """        if upper {
            mag.neg()
        } else {
            mag
        }"""),
    ("D109", "let two_r = ExactNum::mul_ref_body(&two, &r, pw, none);",
     "let two_r = ExactNum::add_ref_body(&zero_at(pw), &r, pw, none);"),
    ("D110", "let ratio = ExactNum::div_ref_body(d2, d1, pw, none);",
     "let ratio = ExactNum::div_ref_body(d1, d2, pw, none);"),
    ("D111", "ExactNum::mul_ref_body(&ratio, &y.exp_body(pw, none, cc), p, rm)",
     "ExactNum::mul_ref_body(&ratio, &y.neg_ref().exp_body(pw, none, cc), p, rm)"),
    ("D112", "let ln_two_r = ExactNum::mul_ref_body(&two, r, pw, none).ln_body(pw, none, cc);",
     "let ln_two_r = ExactNum::add_ref_body(&zero_at(pw), r, pw, none).ln_body(pw, none, cc);"),
    ("D113", """        let f = ExactNum::sub_ref_body(&ln_tail, &ln_r, pw, none);
        let ln_deriv = ExactNum::mul_ref_body(a, y, pw, none)""",
     """        let f = ExactNum::sub_ref_body(
            &ln_tail,
            &ExactNum::add_ref_body(&ln_r, &one_at(pw), pw, none),
            pw,
            none,
        );
        let ln_deriv = ExactNum::mul_ref_body(a, y, pw, none)"""),
    ("D114", "a.betainc_body(b, &x, pw, none, cc).ln_body(pw, none, cc)",
     "b.betainc_body(a, &x, pw, none, cc).ln_body(pw, none, cc)"),
    ("D115", """        } else {
            a.gammainc_body(&x, pw, none, cc)
                .ln_body(pw, none, cc)
                .sub_body(&ln_gamma_a, pw, none)
        };""",
     """        } else {
            a.gammainc_upper_body(&x, pw, none, cc)
                .ln_body(pw, none, cc)
                .sub_body(&ln_gamma_a, pw, none)
        };"""),
    ("D116", "if two_q.compare(&one_at(pw)) == Some(1) {",
     "if two_q.compare(&one_at(pw)) == Some(-1) {"),
    ("D117", "(ExactNum::sub_ref_body(&one_at(pw), q, pw, none), true)",
     "(ExactNum::add_ref_body(q, &zero_at(pw), pw, none), true)"),
    ("D118", """        let offset = ExactNum::mul_ref_body(sigma, &z, pw, none);
        if upper {
            ExactNum::add_ref_body(mu, &offset, p, rm)""",
     """        let offset = ExactNum::mul_ref_body(&one_at(pw), &z, pw, none);
        if upper {
            ExactNum::add_ref_body(mu, &offset, p, rm)"""),
    ("D119", """        let offset = ExactNum::mul_ref_body(sigma, &z, pw, none);
        let t = if upper {""",
     """        let offset = ExactNum::mul_ref_body(&one_at(pw), &z, pw, none);
        let t = if upper {"""),
    ("D120", """        } else {
            let e = y.neg_ref().exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            one_at(pw).div_body(&den, pw, none)
        };
        x.set_prec_val(p, rm)""",
     """        } else {
            let e = y.exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            one_at(pw).div_body(&den, pw, none)
        };
        x.set_prec_val(p, rm)"""),
    ("D121", "let mag = ExactNum::mul_ref_body(nu, &y.neg_ref().exp_body(pw, none, cc), pw, none)",
     "let mag = ExactNum::mul_ref_body(&one_at(pw), &y.neg_ref().exp_body(pw, none, cc), pw, none)"),
    ("D122", """        let a = ExactNum::div_ref_body(d1, &two, pw, none);
        let b = ExactNum::div_ref_body(d2, &two, pw, none);""",
     """        let a = ExactNum::div_ref_body(d2, &two, pw, none);
        let b = ExactNum::div_ref_body(d1, &two, pw, none);"""),
    ("D123", """        if self.is_zero() || lambda.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }""",
     """        if self.is_zero() || lambda.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }"""),
    ("D124", "|k, w, cc| k.poisson_cdf_body(lambda, w, none, cc)",
     "|k, w, cc| k.poisson_cdf_body(&one_at(w), w, none, cc)"),
    ("D125", """        if self.compare(&one_at(p)) == Some(0) || prob.compare(&one_at(p)) == Some(0) {
            return ExactNum::add_ref_body(n, &zero_at(work_p(p)), p, rm);
        }""",
     """        if self.compare(&one_at(p)) == Some(0) || prob.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }"""),
    ("D126", "k.binomial_cdf_body(n, prob, w, none, cc)",
     "k.binomial_cdf_body(n, &ExactNum::sub_ref_body(&one_at(w), prob, w, none), w, none, cc)"),
    ("D127", """        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::sub_ref_body(&one_at(pw), prob, pw, none)""",
     """        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::sub_ref_body(&one_at(pw), prob, pw, none)"""),
    ("D128", "k.geometric_cdf_body(prob, w, none, cc)",
     "k.geometric_cdf_body(&ExactNum::sub_ref_body(&one_at(w), prob, w, none), w, none, cc)"),
    ("D129", "k.negative_binomial_cdf_body(r, prob, w, none, cc)",
     "k.negative_binomial_cdf_body(&one_at(w), prob, w, none, cc)"),
    ("D130", """        if self.is_zero() || prob.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::mul_ref_body(
            r,""",
     """        if self.is_zero() || prob.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::mul_ref_body(
            r,"""),
    ("D131", """        let failures = ExactNum::sub_ref_body(population, successes, pw, none);
        let lo_raw = ExactNum::sub_ref_body(draws, &failures, pw, none);
        let lo = if below_zero(&lo_raw) { zero_at(pw) } else { lo_raw };
        let hi = if matches!(draws.compare(successes), Some(c) if c < 0) {
            draws
        } else {
            successes
        };
        if self.is_zero() {
            return lo.set_prec_val(p, rm);
        }""",
     """        let failures = ExactNum::sub_ref_body(population, successes, pw, none);
        let lo_raw = ExactNum::add_ref_body(draws, &failures, pw, none);
        let lo = if below_zero(&lo_raw) { zero_at(pw) } else { lo_raw };
        let hi = if matches!(draws.compare(successes), Some(c) if c < 0) {
            draws
        } else {
            successes
        };
        if self.is_zero() {
            return lo.set_prec_val(p, rm);
        }"""),
    ("D132", """        let hi = if matches!(draws.compare(successes), Some(c) if c < 0) {
            draws
        } else {
            successes
        };
        if self.is_zero() {
            return lo.set_prec_val(p, rm);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return ExactNum::add_ref_body(hi, &zero_at(pw), p, rm);
        }""",
     """        let hi = if matches!(draws.compare(successes), Some(c) if c > 0) {
            draws
        } else {
            successes
        };
        if self.is_zero() {
            return lo.set_prec_val(p, rm);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return ExactNum::add_ref_body(hi, &zero_at(pw), p, rm);
        }"""),
    ("D133", "matches!(gap2.compare(&tol2), Some(c) if c <= 0)",
     "false"),
    ("D134", """        if discrete_cdf_reaches(q, &mid, pw, cc, &mut cdf) {
            b = mid;
        } else {
            a = mid;
        }
    }
    b
}""",
     """        if discrete_cdf_reaches(q, &mid, pw, cc, &mut cdf) {
            b = mid;
        } else {
            a = mid;
        }
    }
    a
}"""),
    ("D135", """        let mid = ExactNum::add_ref_body(&a, &b, pw, none)
            .div_body(&two, pw, none)
            .floor_ref();""",
     """        let mid = ExactNum::add_ref_body(&a, &b, pw, none)
            .div_body(&two, pw, none)
            .floor_ref()
            .add_body(&one, pw, none);"""),
    ("D136", """        if below_zero(lambda) || lambda.is_inf() {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || lambda.is_zero() {""",
     """        if below_zero(lambda) || lambda.is_inf() {
            return zero_at(p);
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || lambda.is_zero() {"""),
    ("D137", """        if !nn_int(n) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || prob.is_zero() {""",
     """        if !nn_int(n) || below_zero(prob) || gt_one(prob, p) {
            return zero_at(p);
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || prob.is_zero() {"""),
    ("D138", """        if below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || prob.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::sub_ref_body(&one_at(pw), prob, pw, none)""",
     """        if below_zero(prob) || gt_one(prob, p) {
            return zero_at(p);
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || prob.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::sub_ref_body(&one_at(pw), prob, pw, none)"""),
    ("D139", """        if !finite_pos(r) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }""",
     """        if !finite_pos(r) || below_zero(prob) || gt_one(prob, p) {
            return zero_at(p);
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }"""),
    ("D140", """        {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let failures = ExactNum::sub_ref_body(population, successes, pw, none);""",
     """        {
            return zero_at(p);
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let failures = ExactNum::sub_ref_body(population, successes, pw, none);"""),
    ("D141", "if cov[i * n + j].compare(&cov[j * n + i]) != Some(0) {",
     "if false {"),
    ("D142", """                if acc.is_nan() || matches!(acc.compare(&tol), Some(c) if c <= 0) {
                    return None;
                }""",
     """                if acc.is_nan() || matches!(acc.compare(&tol), Some(c) if c <= 0) {
                    return Some(l);
                }"""),
    ("D143", """                let term = ExactNum::mul_ref_body(&l[i * n + k], &l[j * n + k], pw, none);
                acc = acc.sub_body(&term, pw, none);""",
     """                let term = ExactNum::mul_ref_body(&l[i * n + k], &l[j * n + k], pw, none);
                acc = acc.add_body(&term, pw, none);"""),
    ("D144", """            let term = ExactNum::mul_ref_body(&l[i * n + k], &y[k], pw, none);
            acc = acc.sub_body(&term, pw, none);""",
     """            let term = ExactNum::mul_ref_body(&l[i * n + k], &y[k], pw, none);
            acc = acc.add_body(&term, pw, none);"""),
    ("D145", ".add_body(&quad, pw, none)", ".sub_body(&quad, pw, none)"),
    ("D146", "&ExactNum::mul_ref_body(&two, &log_det_half, pw, none)",
     "&ExactNum::mul_ref_body(&one_at(pw), &log_det_half, pw, none)"),
    ("D147", "let head = ExactNum::mul_ref_body(&n_val, &ln_two_pi, pw, none)",
     "let head = ExactNum::mul_ref_body(&one_at(pw), &ln_two_pi, pw, none)"),
    ("D148", "let mut acc = ExactNum::sub_ref_body(&x[i], &mean[i], pw, none);",
     "let mut acc = ExactNum::add_ref_body(&x[i], &mean[i], pw, none);"),
    ("D149", """    if x.iter().any(|v| v.is_inf()) {
        return MvValue::Zero;
    }""",
     """    if x.iter().any(|v| v.is_inf()) {
        return MvValue::Nan;
    }"""),
    ("D150", "if n < 2 || mean.len() != n || cov.len() != n * n {",
     "if n < 1 || mean.len() != n || cov.len() != n * n {"),
    ("D151", "if alpha.iter().any(|a| !finite_pos(a)) {", "if false {"),
    ("D152", "sum.compare(&one_at(w)) == Some(0)", "sum.compare(&one_at(w)) != Some(0)"),
    ("D153", "if x.iter().any(|v| below_zero(v) || gt_one(v, p)) {",
     "if x.iter().any(|v| gt_one(v, p)) {"),
    ("D154", "let am1 = ExactNum::sub_ref_body(ai, &one, pw, none);",
     "let am1 = ExactNum::add_ref_body(ai, &zero_at(pw), pw, none);"),
    ("D155", "let mut acc = alpha0.ln_gamma_body(pw, none, cc);",
     "let mut acc = alpha0.ln_gamma_body(pw, none, cc).neg();"),
    ("D156", "Some(c) if c < 0 => singular = true,",
     "Some(c) if c < 0 => vanishing = true,"),
    ("D157", "Some(c) if c > 0 => vanishing = true,",
     "Some(c) if c > 0 => singular = true,"),
    ("D158", "if k < 2 || alpha.len() != k {", "if k < 1 || alpha.len() != k {"),
    ("D159", """        match multivariate_normal_log_pdf_value(x, mean, cov, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.exp_body(p, rm, cc),""",
     """        match multivariate_normal_log_pdf_value(x, mean, cov, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.set_prec_val(p, rm),"""),
    ("D160", """        match dirichlet_log_pdf_value(x, alpha, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.set_prec_val(p, rm),""",
     """        match dirichlet_log_pdf_value(x, alpha, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.exp_body(p, rm, cc),"""),
    ("D161", "if scale[i * n + j].compare(&scale[j * n + i]) != Some(0) {", "if false {"),
    ("D162", "if nu.is_inf() || nu.compare(&nm1) != Some(1) {", "if nu.is_inf() || nu.compare(&nm1) == Some(-1) {"),
    ("D163", "Some(c) if c < 0 => return MvValue::PosInf,", "Some(c) if c < 0 => return MvValue::Zero,"),
    ("D164", "            _ => return MvValue::Zero,\n        },\n    };", "            _ => return MvValue::PosInf,\n        },\n    };"),
    ("D165", "PsdClass::Indefinite => return MvValue::Zero,", "PsdClass::Indefinite => return MvValue::PosInf,"),
    ("D166", "if x[i * n + j].compare(&x[j * n + i]) != Some(0) {", "if false {"),
    ("D167", "acc = acc.sub_body(&trace.div_body(&two, pw, none), pw, none);", "acc = acc.add_body(&trace.div_body(&two, pw, none), pw, none);"),
    ("D168", "        let expo = ExactNum::sub_ref_body(nu, &n_val, pw, none)\n            .sub_body(&one, pw, none)", "        let expo = ExactNum::sub_ref_body(nu, &n_val, pw, none)\n            .add_body(&one, pw, none)"),
    ("D169", "&ExactNum::mul_ref_body(&nu_half, &log_det_scale, pw, none)", "&ExactNum::mul_ref_body(&nu_half, &log_det_scale_half, pw, none)"),
    ("D170", "let nu_n_half = ExactNum::mul_ref_body(nu, &n_val, pw, none).div_body(&two, pw, none);", "let nu_n_half = ExactNum::mul_ref_body(nu, &one_at(pw), pw, none).div_body(&two, pw, none);"),
    ("D171", "let pi_coeff = ExactNum::mul_ref_body(&n_val, &nm1, pw, none).div_body(&four, pw, none);", "let pi_coeff = ExactNum::mul_ref_body(&n_val, &nm1, pw, none).div_body(&two, pw, none);"),
    ("D172", "let arg = ExactNum::sub_ref_body(&nu_half, &shift, pw, none);", "let arg = ExactNum::add_ref_body(&nu_half, &shift, pw, none);"),
    ("D173", "acc = acc.sub_body(&arg.ln_gamma_body(pw, none, cc), pw, none);", "acc = acc.add_body(&arg.ln_gamma_body(pw, none, cc), pw, none);"),
    ("D174", "                let term = ExactNum::mul_ref_body(&l[i * n + k], &z[k * n + j], pw, none);\n                acc = acc.sub_body(&term, pw, none);", "                let term = ExactNum::mul_ref_body(&l[i * n + k], &z[k * n + j], pw, none);\n                acc = acc.add_body(&term, pw, none);"),
    ("D175", "                let term = ExactNum::mul_ref_body(&l[k * n + i], &y[k * n + j], pw, none);\n                acc = acc.sub_body(&term, pw, none);", "                let term = ExactNum::mul_ref_body(&l[k * n + i], &y[k * n + j], pw, none);\n                acc = acc.add_body(&term, pw, none);"),
    ("D176", "if n < 2 || n * n != x.len() || scale.len() != x.len() {", "if n < 1 || n * n != x.len() || scale.len() != x.len() {"),
    ("D177", "        match wishart_log_pdf_value(x, nu, scale, p, cc) {\n            MvValue::Finite(log_pdf, _pw) => log_pdf.exp_body(p, rm, cc),", "        match wishart_log_pdf_value(x, nu, scale, p, cc) {\n            MvValue::Finite(log_pdf, _pw) => log_pdf.set_prec_val(p, rm),"),
    ("D178", "        match wishart_log_pdf_value(x, nu, scale, p, cc) {\n            MvValue::Finite(log_pdf, _pw) => log_pdf.set_prec_val(p, rm),", "        match wishart_log_pdf_value(x, nu, scale, p, cc) {\n            MvValue::Finite(log_pdf, _pw) => log_pdf.exp_body(p, rm, cc),"),
    ("D179", "if a[i * n + j].abs_cmp(&tol) == Some(1) {", "if false {"),
    ("D180", "let log_det_scale = ExactNum::mul_ref_body(&two, &log_det_scale_half, pw, none);", "let log_det_scale = ExactNum::mul_ref_body(&one_at(pw), &log_det_scale_half, pw, none);"),
]

def main():
    only = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--only" else None
    original = DIST.read_text()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", str(DIST)],
                           cwd=ROOT, capture_output=True, text=True).stdout.strip()
    if dirty:
        print(f"refusing: dist.rs is dirty ({dirty})")
        return 2
    env = dict(os.environ)
    env["PATH"] = str(Path.home() / ".cargo" / "bin") + os.pathsep + env["PATH"]
    fails = []
    for mid, old, new in MUTANTS:
        if only and mid != only:
            continue
        if original.count(old) != 1:
            print(f"INVALID {mid}: anchor count {original.count(old)}")
            fails.append(mid)
            continue
        try:
            DIST.write_text(original.replace(old, new))
            r = subprocess.run(SUITE, cwd=ROOT, env=env, capture_output=True,
                               text=True, timeout=600)
        finally:
            DIST.write_text(original)
        if r.returncode == 0:
            print(f"SURVIVED {mid}", flush=True)
            fails.append(mid)
        else:
            print(f"KILLED {mid}", flush=True)
    print(f"{len(MUTANTS) - len(fails)}/{len(MUTANTS)} killed" if not only else "done")
    return 1 if fails else 0

if __name__ == "__main__":
    sys.exit(main())
