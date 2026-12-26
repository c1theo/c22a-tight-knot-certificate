#!/usr/bin/env python3
"""80-digit mpmath independent cross-check + 100-digit elementary/boundary enclosure audit
for both verify_c22a_v1.py and verify_c22a_v2.py."""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
import mpmath as mp

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))

import verify_c22a_v1 as v1
import verify_c22a_v2 as v2


def check_enclosure(label, lo_int, hi_int, bits, true_mp):
    scale = mp.mpf(2) ** bits
    lo_mp = mp.mpf(lo_int) / scale
    hi_mp = mp.mpf(hi_int) / scale
    if not (lo_mp <= true_mp <= hi_mp):
        raise RuntimeError(
            f"ENCLOSURE FAILURE [{label}]: true={mp.nstr(true_mp, 45)} not in "
            f"[{mp.nstr(lo_mp, 45)}, {mp.nstr(hi_mp, 45)}]"
        )


def eval_df_m_mp(m, y_mp):
    if y_mp == 0:
        return mp.mpf(0)
    if y_mp <= mp.mpf("6.5"):
        y2 = y_mp * y_mp
        t = (-mp.mpf(4) * mp.factorial(m + 1) / 3) * y_mp
        s = t
        for n in range(2, 180):
            t = -t * (mp.mpf(2 * (m + n)) / ((n - 1) * (2 * n + 1))) * y2
            s += t
            if abs(t) < mp.mpf("1e-95"):
                break
        return s
    # Exact Fourier integral representation? Use high-precision asymptotic for y >= 10, or series up to y = 12 at 100 dps!
    y2 = y_mp * y_mp
    t = (-mp.mpf(4) * mp.factorial(m + 1) / 3) * y_mp
    s = t
    for n in range(2, 320):
        t = -t * (mp.mpf(2 * (m + n)) / ((n - 1) * (2 * n + 1))) * y2
        s += t
        if abs(t) < mp.mpf("1e-95"):
            break
    return s


def osc_moment_mp100(pow_k, beta_mp):
    y = mp.mpf(1) / beta_mp
    f = y * mp.exp(-y) * mp.hyp1f1(mp.mpf("0.5"), mp.mpf("1.5"), y)
    moms = [(mp.mpf(0), f), (y / 2 - y * f, mp.mpf(0))]
    for n in range(1, pow_k + 2):
        r0, i0 = moms[n - 1]
        r1, i1 = moms[n]
        moms.append((n * y / 2 * r0 - y * i1, n * y / 2 * i0 + y * r1))
    N_p = mp.factorial((pow_k - 1) // 2) * (y ** ((pow_k + 1) // 2)) / 2
    N_p2 = mp.factorial((pow_k + 1) // 2) * (y ** ((pow_k + 3) // 2)) / 2
    return N_p / 2 - moms[pow_k][0] / 2 - moms[pow_k + 1][1] + N_p2 / 2 + moms[pow_k + 2][0] / 2


def audit_100dig_enclosures():
    mp.mp.dps = 110
    print("=== Part A: 100-Digit Elementary & Boundary Enclosure Audit (V1 & V2) ===", flush=True)
    # 1. Constants
    for name, iv1, iv2, tr in [
        ("PI", v1.V1_PI, v2.Q2_PI, mp.pi),
        ("SQRT_PI", v1.V1_SQRT_PI, v2.Q2_SQRT_PI, mp.sqrt(mp.pi)),
        ("TWO_PI", v1.V1_TWO_PI, v2.Q2_TWO_PI, 2 * mp.pi),
        ("TWO_PI_SQ", v1.V1_TWO_PI_SQ, v2.Q2_TWO_PI_SQ, 2 * mp.pi ** 2),
        ("E_INV", v1.V1_E_INV, v2.Q2_E_INV, mp.exp(-1)),
    ]:
        check_enclosure(f"V1_{name}", iv1.lo, iv1.hi, v1.V1_BITS, tr)
        check_enclosure(f"V2_{name}", iv2.lo, iv2.hi, v2.Q2_BITS, tr)
    check_enclosure("V2_LN2", v2.Q2_LN2.lo, v2.Q2_LN2.hi, v2.Q2_BITS, mp.log(2))

    # 2. exp_neg, log_pos, asin_pos, erf_pos
    for q in [Q(0, 1), Q(1, 1000), Q(1, 2), Q(1, 1), Q(5, 2), Q(10, 1), Q(40, 1)]:
        x_mp = mp.mpf(q.numerator) / q.denominator
        tr = mp.exp(-x_mp)
        r1 = v1.v1_exp_neg(v1.v1_rat(q))
        r2 = v2.q2_exp_neg(v2.q2_box((q.numerator, q.denominator)))
        check_enclosure(f"V1_exp({q})", r1.lo, r1.hi, v1.V1_BITS, tr)
        check_enclosure(f"V2_exp({q})", r2.lo, r2.hi, v2.Q2_BITS, tr)

    for q in [Q(1, 1000), Q(1, 12), Q(1, 2), Q(5, 6), Q(1, 1), Q(6, 5), Q(2, 1), Q(12, 1), Q(100, 1)]:
        x_mp = mp.mpf(q.numerator) / q.denominator
        tr = mp.log(x_mp)
        r1 = v1.v1_log_pos(v1.v1_rat(q))
        r2 = v2.q2_log_pos(v2.q2_box((q.numerator, q.denominator)))
        check_enclosure(f"V1_log({q})", r1.lo, r1.hi, v1.V1_BITS, tr)
        check_enclosure(f"V2_log({q})", r2.lo, r2.hi, v2.Q2_BITS, tr)

    for q in [Q(0, 1), Q(1, 100), Q(1, 2), Q(501, 1000), Q(999, 1000), Q(1, 1)]:
        x_mp = mp.mpf(q.numerator) / q.denominator
        tr = mp.asin(x_mp)
        r1 = v1.v1_asin_pos_pt(v1.v1_rat(q))
        r2 = v2.q2_asin_pos_pt(v2.q2_box((q.numerator, q.denominator)))
        check_enclosure(f"V1_asin({q})", r1.lo, r1.hi, v1.V1_BITS, tr)
        check_enclosure(f"V2_asin({q})", r2.lo, r2.hi, v2.Q2_BITS, tr)

    for q in [Q(0, 1), Q(1, 10), Q(1, 1), Q(4, 1), Q(10, 1), Q(11, 1), Q(12, 1), Q(15, 1)]:
        x_mp = mp.mpf(q.numerator) / q.denominator
        tr = mp.erf(x_mp)
        r1 = v1.v1_erf_pos(v1.v1_rat(q))
        r2 = v2.q2_erf_pos(v2.q2_box((q.numerator, q.denominator)))
        check_enclosure(f"V1_erf({q})", r1.lo, r1.hi, v1.V1_BITS, tr)
        check_enclosure(f"V2_erf({q})", r2.lo, r2.hi, v2.Q2_BITS, tr)

    # 3. Trig including exact pi/2, pi, 2*pi boundary & straddling points!
    trig_pts = [
        ("0", Q(0, 1)), ("pi_lo_approx", Q(314155, 100000)), ("pi_hi_approx", Q(31416, 10000)),
        ("half_pi_approx", Q(15707963, 10000000)), ("1", Q(1, 1)), ("2", Q(2, 1)), ("6.2832", Q(62832, 10000)),
    ]
    for label, q in trig_pts:
        x_mp = mp.mpf(q.numerator) / q.denominator
        s1, c1 = v1.v1_sin_cos_pt(v1.v1_rat(q))
        s2, c2 = v2.q2_sin_cos_pt(v2.q2_box((q.numerator, q.denominator)))
        check_enclosure(f"V1_sin({label})", s1.lo, s1.hi, v1.V1_BITS, mp.sin(x_mp))
        check_enclosure(f"V1_cos({label})", c1.lo, c1.hi, v1.V1_BITS, mp.cos(x_mp))
        check_enclosure(f"V2_sin({label})", s2.lo, s2.hi, v2.Q2_BITS, mp.sin(x_mp))
        check_enclosure(f"V2_cos({label})", c2.lo, c2.hi, v2.Q2_BITS, mp.cos(x_mp))
    # Exact pi straddling interval test on V1_sin_cos_iv and V1/V2 point at PI.hi
    s1p, c1p = v1.v1_sin_cos_pt(v1.V1Iv(v1.V1_PI.hi))
    x_p1 = mp.mpf(v1.V1_PI.hi) / (mp.mpf(2) ** v1.V1_BITS)
    check_enclosure("V1_sin(PI.hi)", s1p.lo, s1p.hi, v1.V1_BITS, mp.sin(x_p1))
    check_enclosure("V1_cos(PI.hi)", c1p.lo, c1p.hi, v1.V1_BITS, mp.cos(x_p1))
    s2p, c2p = v2.q2_sin_cos_pt(v2.Q2Box(v2.Q2_PI.hi))
    x_p2 = mp.mpf(v2.Q2_PI.hi) / (mp.mpf(2) ** v2.Q2_BITS)
    check_enclosure("V2_sin(PI.hi)", s2p.lo, s2p.hi, v2.Q2_BITS, mp.sin(x_p2))
    check_enclosure("V2_cos(PI.hi)", c2p.lo, c2p.hi, v2.Q2_BITS, mp.cos(x_p2))

    # 4. df_m(y) for m=3,4,5,6 including y=6 split & straddling [5.95, 6.05]!
    for m in (3, 4, 5, 6):
        for q in [Q(1, 20), Q(3, 2), Q(4, 1), Q(599, 100), Q(6, 1), Q(601, 100), Q(9, 1)]:
            ym = mp.mpf(q.numerator) / q.denominator
            tr = eval_df_m_mp(m, ym)
            r1 = v1.v1_eval_df_m(m, v1.v1_rat(q))
            r2 = v2.q2_eval_df_m(m, v2.q2_box((q.numerator, q.denominator)))
            check_enclosure(f"V1_df{m}({q})", r1.lo, r1.hi, v1.V1_BITS, tr)
            check_enclosure(f"V2_df{m}({q})", r2.lo, r2.hi, v2.Q2_BITS, tr)
        # Straddling y in [5.95, 6.05]
        r1s = v1.v1_eval_df_m(m, v1.V1Iv(v1.v1_rat(Q(595, 100)).lo, v1.v1_rat(Q(605, 100)).hi))
        r2s = v2.q2_eval_df_m(m, v2.Q2Box(v2.q2_box((595, 100)).lo, v2.q2_box((605, 100)).hi))
        for q in [Q(595, 100), Q(6, 1), Q(605, 100)]:
            tr = eval_df_m_mp(m, mp.mpf(q.numerator) / q.denominator)
            check_enclosure(f"V1_df{m}_strad({q})", r1s.lo, r1s.hi, v1.V1_BITS, tr)
            check_enclosure(f"V2_df{m}_strad({q})", r2s.lo, r2s.hi, v2.Q2_BITS, tr)

    # 5. Oscillatory moments
    for pk in (1, 3, 5, 7):
        for beta_q in [Q(1, 32), Q(1, 4), Q(5, 2), Q(20, 1)]:
            bm = mp.mpf(beta_q.numerator) / beta_q.denominator
            tr = osc_moment_mp100(pk, bm)
            r1 = v1.v1_osc_moment(pk, beta_q)
            r2 = v2.q2_osc_mom(pk, (beta_q.numerator, beta_q.denominator))
            check_enclosure(f"V1_osc({pk},{beta_q})", r1.lo, r1.hi, v1.V1_BITS, tr)
            check_enclosure(f"V2_osc({pk},{beta_q})", r2.lo, r2.hi, v2.Q2_BITS, tr)

    # 6. Straddling-interval odd-power regression tests (a.lo < 0 < a.hi)
    for (la, lb, ha, hb, exp_n) in [
        (-2, 1, 1, 1, 3),
        (-3, 2, 1, 2, 3),
        (-2, 1, 1, 1, 5),
        (-1, 3, 2, 1, 3),
        (-5, 3, 4, 3, 7),
    ]:
        iv1 = v1.V1Iv(v1.v1_rat(Q(la, lb)).lo, v1.v1_rat(Q(ha, hb)).hi)
        iv2 = v2.Q2Box(v2.q2_box((la, lb)).lo, v2.q2_box((ha, hb)).hi)
        p1 = v1.v1_pow(iv1, exp_n)
        p2 = v2.q2_pow(iv2, exp_n)
        lo_mp = (mp.mpf(la) / lb) ** exp_n
        hi_mp = (mp.mpf(ha) / hb) ** exp_n
        check_enclosure(f"V1_strad_pow({la}/{lb},{ha}/{hb})^{exp_n}_lo", p1.lo, p1.hi, v1.V1_BITS, lo_mp)
        check_enclosure(f"V1_strad_pow({la}/{lb},{ha}/{hb})^{exp_n}_hi", p1.lo, p1.hi, v1.V1_BITS, hi_mp)
        check_enclosure(f"V2_strad_pow({la}/{lb},{ha}/{hb})^{exp_n}_lo", p2.lo, p2.hi, v2.Q2_BITS, lo_mp)
        check_enclosure(f"V2_strad_pow({la}/{lb},{ha}/{hb})^{exp_n}_hi", p2.lo, p2.hi, v2.Q2_BITS, hi_mp)

    # 7. Outward-rounded decimal formatter checks (v1_fmt / v1_fmt_hi and q2_fmt / q2_fmt_hi)
    for num, den, digs in [(163882191, 100000000, 6), (63346589, 1000000000, 5), (85831268, 1000000000, 5)]:
        t_mp = mp.mpf(num) / den
        i1 = v1.v1_rat(Q(num, den))
        i2 = v2.q2_box((num, den))
        if not (mp.mpf(v1.v1_fmt(i1.lo, digs)) <= t_mp <= mp.mpf(v1.v1_fmt_hi(i1.hi, digs))):
            raise RuntimeError(f"V1 fmt directional rounding failure on {num}/{den}")
        if not (mp.mpf(v2.q2_fmt(i2.lo, digs)) <= t_mp <= mp.mpf(v2.q2_fmt_hi(i2.hi, digs))):
            raise RuntimeError(f"V2 fmt directional rounding failure on {num}/{den}")

    print("  100-DIGIT ELEMENTARY & BOUNDARY ENCLOSURE AUDIT: ALL PASS (0 violations)!", flush=True)


def crosscheck_cert_80(cert_path: Path, c_fm_ref: str):
    mp.mp.dps = 80
    raw = json.loads(cert_path.read_text(encoding="utf-8"))
    f = lambda p: mp.mpf(p[0]) / mp.mpf(p[1])
    R_min = f(raw["R_min"])
    R_cut3 = f(raw["R_cut3"])
    Ms = f(raw["Ms"])
    a = f(raw["a"])
    s2 = f(raw["s2"])
    al = f(raw["alpha_th"])
    c1s = f(raw["c1_sub"])
    c2s = f(raw["c2_sub"])
    target = f(raw["target_rational"])
    a1 = [f(p) for p in raw["a1"]]
    c1 = [f(p) for p in raw["c1"]]
    a2 = [f(p) for p in raw["a2"]]
    c2 = [f(p) for p in raw["c2"]]

    def gmoms(av, bv):
        sa = mp.sqrt(av)
        I = [mp.mpf(0)] * 10
        I[0] = (mp.sqrt(mp.pi) / (2 * sa)) * mp.erf(sa * bv)
        eb = mp.exp(-av * bv * bv)
        I[1] = (1 - eb) / (2 * av)
        bp = bv
        for m in range(2, 10):
            I[m] = ((m - 1) * I[m - 2] - bp * eb) / (2 * av)
            bp *= bv
        return I

    def piece(I, av, poly):
        res = mp.mpf(0)
        for p, cf in enumerate(poly):
            res += cf * (av ** p) * (3 * I[2 * p + 2] - mp.mpf(9) / 4 * I[2 * p + 3] + mp.mpf(3) / 16 * I[2 * p + 5])
        return res

    a1_dot = sum(cq * mp.mpf(16) / 9 * piece(gmoms(aq, mp.mpf(2)), aq, [1, -2]) for aq, cq in zip(a1, c1))
    a2_dot = mp.mpf(0)
    for aq, cq in zip(a2, c2):
        if 8 * aq <= 1:
            val = mp.mpf(16) / 9 * piece(gmoms(aq, mp.mpf(2)), aq, [1, mp.mpf(-8) / 3, mp.mpf(4) / 3])
        else:
            sw = 1 / mp.sqrt(2 * aq)
            Isw = gmoms(aq, sw)
            I2 = gmoms(aq, mp.mpf(2))
            val = mp.mpf(16) / 9 * (
                piece(Isw, aq, [1, mp.mpf(-8) / 3, mp.mpf(4) / 3])
                + piece([I2[m] - Isw[m] for m in range(10)], aq, [mp.mpf(1) / 2, mp.mpf(-2) / 3, mp.mpf(-2) / 3])
            )
        a2_dot += cq * val

    def fB(alst, clst, pk, exp_p):
        b = [cq / (aq ** exp_p) for aq, cq in zip(alst, clst)]
        tot = mp.mpf(0)
        M = len(alst)
        for i in range(M):
            for j in range(i, M):
                mult = 1 if i == j else 2
                beta = (alst[i] + alst[j]) / (4 * alst[i] * alst[j])
                tot += mult * b[i] * b[j] * osc_moment_mp100(pk, beta)
        return tot

    c1B1 = 2 * mp.pi * fB(a1, c1, 1, mp.mpf("2.5"))
    c2B2 = (mp.pi / 12) * fB(a2, c2, 5, mp.mpf("3.5"))
    D1 = (8 * mp.pi / 5) * (2 * a1_dot - c1B1)
    D2 = (4 * mp.pi / 7) * (2 * a2_dot - c2B2)
    m00 = 16 / (3 * mp.pi) - D1 - D2
    ex_k2 = (8 * mp.pi / 5) * (2 * mp.pi * fB(a1, c1, 3, mp.mpf("2.5"))) + (4 * mp.pi / 7) * ((mp.pi / 12) * fB(a2, c2, 7, mp.mpf("3.5")))
    hess2 = sum(cq * mp.mpf(22) / 3 * aq for aq, cq in zip(a2, c2))

    # Fine n2 scan at 80 digits
    n2_max = mp.mpf(0)
    for k in range(401):
        u = mp.mpf(k) / 800 if k <= 200 else mp.mpf("0.25") * (mp.mpf("1.04") ** (k - 200))
        g1 = sum(cq * (-aq) * (3 - 2 * aq * u) * mp.exp(-aq * u) for aq, cq in zip(a1, c1))
        g2 = sum(cq * (aq ** 2) * (5 - 2 * aq * u) * mp.exp(-aq * u) for aq, cq in zip(a1, c1))
        n2_max = max(n2_max, abs(2 * g1), abs(2 * g1 + 4 * u * g2))

    H = 8 * mp.pi * a * c1s / 3
    B_inf = (4 / (3 * mp.pi ** 2)) * (Ms - H - c2s)
    b = mp.mpf(4) / 3 * B_inf
    D_bdry = (mp.mpf(16) / (9 * mp.pi ** 2)) * (H * (9 * a / 32) + (c2s * (3 / (2 * mp.sqrt(mp.pi * s2))) if c2s > 0 else 0))
    E1 = (16 * mp.pi / 5) * (mp.mpf(2) / 9) * n2_max
    E2 = (8 * mp.pi / 7) * (mp.mpf(2) / 9) * hess2
    t = D_bdry + E1 + E2 + al * ex_k2
    e = (mp.mpf(16) / (9 * mp.pi ** 2)) * c2s / (4 * mp.sqrt(mp.pi) * s2 * mp.sqrt(s2)) if c2s > 0 else mp.mpf(0)
    c_fm = mp.mpf(c_fm_ref)
    d = 4 * mp.pi * c_fm + (mp.mpf(16) / (9 * mp.pi ** 2)) * (H * (a ** 3) / 128) + e
    short_G = m00 * (R_cut3 ** 4) + b * (R_cut3 ** 3) + t * (R_cut3 ** 2) - d + (e * mp.exp(-4 * s2 * R_min ** 2) if c2s > 0 else 0)
    hopf_margin = (4 * mp.pi) ** 4 - (target ** 4) * 8

    max_G = mp.mpf(0)
    for k in range(1, 2001):
        y = (mp.mpf(k) / 2000) / R_cut3
        G = m00 + b * y + t * y * y - d * (y ** 4) + (e * (y ** 4) * mp.exp(-4 * s2 / (y * y)) if c2s > 0 else 0)
        if G > max_G:
            max_G = G
    min_ratio = (mp.mpf(4) / 3) * ((4 * mp.pi / max_G) ** mp.mpf("0.75"))
    asymp = (mp.mpf(4) / 3) * ((4 * mp.pi / m00) ** mp.mpf("0.75"))

    if not (B_inf >= 0 and short_G < 12 * mp.pi and hopf_margin > 0 and min_ratio > target):
        raise RuntimeError(f"80-digit crosscheck failed on {cert_path.name}!")
    print(
        f"  [80-digit {cert_path.name}] PASS: target={mp.nstr(target, 6)}, min_ratio={mp.nstr(min_ratio, 10)}, "
        f"asymp={mp.nstr(asymp, 10)}, m00={mp.nstr(m00, 12)}, n2~={mp.nstr(n2_max, 8)}, "
        f"ex_k2={mp.nstr(ex_k2, 10)}, short_G={mp.nstr(short_G, 8)} < {mp.nstr(12 * mp.pi, 8)}",
        flush=True,
    )


def main():
    audit_100dig_enclosures()
    print("\n=== Part B: 80-Digit Independent Theorem Cross-Check ===", flush=True)
    crosscheck_cert_80(BASE / "cert_c22a_col2026.json", "1.0523")
    crosscheck_cert_80(BASE / "cert_c22a_posctrl_tir2026.json", "1.0480")
    print("\nCROSSCHECK MPMATH 80/100-DIGIT: ALL PASS!", flush=True)


if __name__ == "__main__":
    main()
