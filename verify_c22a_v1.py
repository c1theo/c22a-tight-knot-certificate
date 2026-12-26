#!/usr/bin/env python3
"""Independent Verifier V1 for the uniform tight-knot ropelength lower bound C_22a.

Architecture V1:
  - Pure Python 3 standard library (math strictly banned; zero float literals,
    zero ast.Div '/', zero assert statements, strict JSON parse_float/parse_constant).
  - Exact rational coefficients via fractions.Fraction and outward-rounded
    128-bit binary fixed-point interval arithmetic (256-bit for oscillatory moments).
  - Machin formula for pi, Newton-Raphson integer square root, monotone 48-bit
    threshold lookup for Module 1 Fary-Milnor self-tube discretization (120x180x120).
  - Supports both pure single-term (c2_sub = 0) and two-term (c2_sub > 0) kernels.
"""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
from time import monotonic_ns

V1_BITS = 128
V1_ONE = 1 << V1_BITS
V1_MBITS = 256
V1_MONE = 1 << V1_MBITS


def v1_req(cond, msg="verification failure"):
    if not cond:
        raise RuntimeError(msg)


def v1_cdiv(a, b):
    v1_req(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def v1_isqrt(n):
    v1_req(isinstance(n, int) and n >= 0, "isqrt domain")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def v1_fact(n):
    v1_req(isinstance(n, int) and n >= 0, "fact domain")
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def v1_comb(n, k):
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def v1_qdiv(a, b):
    a = Q(a)
    b = Q(b)
    v1_req(b != 0, "rational division by zero")
    return Q(a.numerator * b.denominator, a.denominator * b.numerator)


def v1_fmt(v, digits=6):
    """Downward-rounded (floor toward -inf) decimal string for >= lower bounds."""
    scale = 10 ** digits
    scaled = (v * scale) >> V1_BITS
    sign = "-" if scaled < 0 else ""
    av = -scaled if scaled < 0 else scaled
    return f"{sign}{av // scale}.{av % scale:0{digits}d}"


def v1_fmt_hi(v, digits=6):
    """Upward-rounded (ceil toward +inf) decimal string for <= upper bounds."""
    scale = 10 ** digits
    scaled = -((-(v * scale)) >> V1_BITS)
    sign = "-" if scaled < 0 else ""
    av = -scaled if scaled < 0 else scaled
    return f"{sign}{av // scale}.{av % scale:0{digits}d}"


def v1_sec(ns):
    ms = ns // 1000000
    return f"{ms // 1000}.{ms % 1000:03d}s"


class V1Iv:
    """Outward-rounded 128-bit binary fixed-point interval [lo / 2^128, hi / 2^128]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        v1_req(self.lo <= self.hi, f"empty interval: {self.lo} > {self.hi}")


def v1_rat(v):
    if isinstance(v, V1Iv):
        return v
    if isinstance(v, int):
        s = v << V1_BITS
        return V1Iv(s, s)
    q = Q(v)
    n, d = q.numerator, q.denominator
    ns = n << V1_BITS
    return V1Iv(ns // d, v1_cdiv(ns, d))


def v1_hull(a, b):
    a, b = v1_rat(a), v1_rat(b)
    return V1Iv(min(a.lo, b.lo), max(a.hi, b.hi))


def v1_add(a, b):
    a, b = v1_rat(a), v1_rat(b)
    return V1Iv(a.lo + b.lo, a.hi + b.hi)


def v1_neg(a):
    a = v1_rat(a)
    return V1Iv(-a.hi, -a.lo)


def v1_sub(a, b):
    a, b = v1_rat(a), v1_rat(b)
    return V1Iv(a.lo - b.hi, a.hi - b.lo)


def v1_mul(a, b):
    a, b = v1_rat(a), v1_rat(b)
    p1 = a.lo * b.lo
    p2 = a.lo * b.hi
    p3 = a.hi * b.lo
    p4 = a.hi * b.hi
    lo = min(p1, p2, p3, p4) >> V1_BITS
    hi = -((-max(p1, p2, p3, p4)) >> V1_BITS)
    return V1Iv(lo, hi)


def v1_scale_int(a, k):
    a = v1_rat(a)
    if k >= 0:
        return V1Iv(a.lo * k, a.hi * k)
    return V1Iv(a.hi * k, a.lo * k)


def v1_div_int(a, k):
    a = v1_rat(a)
    v1_req(k != 0, "div_int by zero")
    if k < 0:
        return v1_div_int(v1_neg(a), -k)
    return V1Iv(a.lo // k, v1_cdiv(a.hi, k))


def v1_div(a, b):
    a, b = v1_rat(a), v1_rat(b)
    v1_req(b.lo > 0 or b.hi < 0, "interval division by zero")
    if b.hi < 0:
        return v1_div(v1_neg(a), v1_neg(b))
    q1 = (a.lo << V1_BITS) // b.lo
    q2 = (a.lo << V1_BITS) // b.hi
    q3 = (a.hi << V1_BITS) // b.lo
    q4 = (a.hi << V1_BITS) // b.hi
    r1 = v1_cdiv(a.lo << V1_BITS, b.lo)
    r2 = v1_cdiv(a.lo << V1_BITS, b.hi)
    r3 = v1_cdiv(a.hi << V1_BITS, b.lo)
    r4 = v1_cdiv(a.hi << V1_BITS, b.hi)
    return V1Iv(min(q1, q2, q3, q4), max(r1, r2, r3, r4))


def v1_sq(a):
    a = v1_rat(a)
    if a.lo >= 0:
        return V1Iv((a.lo * a.lo) >> V1_BITS, -((-(a.hi * a.hi)) >> V1_BITS))
    if a.hi <= 0:
        return V1Iv((a.hi * a.hi) >> V1_BITS, -((-(a.lo * a.lo)) >> V1_BITS))
    m = max(-a.lo, a.hi)
    return V1Iv(0, -((-(m * m)) >> V1_BITS))


def v1_pow(a, n):
    a = v1_rat(a)
    v1_req(isinstance(n, int) and n >= 0, "pow exponent must be nonneg int")
    if n == 0:
        return V1Iv(V1_ONE, V1_ONE)
    if n == 1:
        return a
    if n == 2:
        return v1_sq(a)
    if (n & 1) == 0:
        return v1_sq(v1_pow(a, n >> 1))
    if a.lo >= 0:
        res = V1Iv(V1_ONE, V1_ONE)
        base = a
        k = n
        while k:
            if k & 1:
                res = v1_mul(res, base)
            base = v1_sq(base)
            k >>= 1
        return res
    if a.hi <= 0:
        return v1_neg(v1_pow(v1_neg(a), n))
    sh = (n - 1) * V1_BITS
    lo_mag = ((-a.lo) ** n + (1 << sh) - 1) >> sh
    hi_mag = -((-(a.hi ** n)) >> sh)
    return V1Iv(-lo_mag, hi_mag)


def v1_sqrt(a):
    a = v1_rat(a)
    v1_req(a.lo >= 0, f"sqrt of negative interval: {a.lo}")
    lo = v1_isqrt(a.lo << V1_BITS)
    hi_arg = a.hi << V1_BITS
    hi = v1_isqrt(hi_arg)
    if hi * hi < hi_arg:
        hi += 1
    return V1Iv(lo, hi)


def v1_abs(a):
    a = v1_rat(a)
    if a.lo >= 0:
        return a
    if a.hi <= 0:
        return v1_neg(a)
    return V1Iv(0, max(-a.lo, a.hi))


def v1_max_abs(a):
    return max(abs(a.lo), abs(a.hi))


# ============================================================================
# RIGOROUS ELEMENTARY FUNCTIONS AT 128-BIT BINARY PRECISION
# ============================================================================
def v1_exp_neg_pt(x_iv):
    v1_req(x_iv.lo >= 0, f"exp_neg requires x >= 0, got {x_iv.lo}")
    if x_iv.hi == 0:
        return V1Iv(V1_ONE, V1_ONE)
    y = x_iv
    k = 0
    while y.hi > (V1_ONE >> 1):
        y = V1Iv(y.lo >> 1, (y.hi + 1) >> 1)
        k += 1
    term = V1Iv(V1_ONE, V1_ONE)
    s = V1Iv(V1_ONE, V1_ONE)
    lower = None
    for n in range(1, 43):
        term = v1_div_int(v1_mul(term, y), n)
        s = v1_sub(s, term) if (n & 1) else v1_add(s, term)
        if n == 41:
            lower = s.lo
    val = V1Iv(lower, s.hi)
    v1_req(val.lo > 0, "exp_neg_pt nonpositive")
    for _ in range(k):
        val = v1_sq(val)
    return val


def v1_exp_neg(x_iv):
    x_iv = v1_rat(x_iv)
    v1_req(x_iv.lo >= 0, f"exp_neg requires x >= 0, got {x_iv.lo}")
    if x_iv.lo == x_iv.hi:
        return v1_exp_neg_pt(x_iv)
    return V1Iv(v1_exp_neg_pt(V1Iv(x_iv.hi)).lo, v1_exp_neg_pt(V1Iv(x_iv.lo)).hi)


def v1_atan_pos_pt(x_iv, terms=34):
    v1_req(x_iv.lo > 0 and x_iv.hi <= (V1_ONE >> 1), "atan arg out of range")
    x2 = v1_sq(x_iv)
    p = x_iv
    s = V1Iv(0, 0)
    upper = None
    for n in range(terms):
        t = v1_div_int(p, 2 * n + 1)
        if n & 1:
            s = v1_sub(s, t)
        else:
            s = v1_add(s, t)
            if n == terms - 2:
                upper = s.hi
        p = v1_mul(p, x2)
    return V1Iv(s.lo, upper)


def v1_init_constants():
    pi = v1_sub(
        v1_scale_int(v1_atan_pos_pt(v1_rat(Q(1, 5)), 46), 16),
        v1_scale_int(v1_atan_pos_pt(v1_rat(Q(1, 239)), 20), 4),
    )
    sqrt_pi = v1_sqrt(pi)
    two_pi = v1_scale_int(pi, 2)
    two_pi_sq = v1_scale_int(v1_sq(pi), 2)
    e_inv = v1_exp_neg_pt(V1Iv(V1_ONE, V1_ONE))
    return pi, sqrt_pi, two_pi, two_pi_sq, e_inv


V1_PI, V1_SQRT_PI, V1_TWO_PI, V1_TWO_PI_SQ, V1_E_INV = v1_init_constants()
V1_LN2_CACHE = [None]


def v1_log_pos_pt(x_iv):
    v1_req(x_iv.lo > 0, f"log requires x > 0, got {x_iv.lo}")
    m = 0
    z = x_iv
    while z.hi > (V1_ONE << 1):
        z = V1Iv(z.lo >> 1, (z.hi + 1) >> 1)
        m += 1
    while z.lo < (V1_ONE >> 1):
        z = V1Iv(z.lo << 1, z.hi << 1)
        m -= 1
    k = 0
    hi_lim = (V1_ONE * 6) // 5
    lo_lim = (V1_ONE * 5) // 6
    while z.hi > hi_lim or z.lo < lo_lim:
        z = v1_sqrt(z)
        k += 1
    t = v1_div(v1_sub(z, V1Iv(V1_ONE)), v1_add(z, V1Iv(V1_ONE)))
    t2 = v1_sq(t)
    p = t
    s = V1Iv(0, 0)
    nterms = 32
    for n in range(nterms):
        s = v1_add(s, v1_div_int(p, 2 * n + 1))
        p = v1_mul(p, t2)
    rem_hi = v1_div(v1_abs(p), v1_scale_int(v1_sub(V1Iv(V1_ONE), t2), 2 * nterms + 1)).hi
    ln_z = v1_scale_int(V1Iv(s.lo - rem_hi, s.hi + rem_hi), 2 << k)
    if m == 0:
        return ln_z
    if V1_LN2_CACHE[0] is None:
        V1_LN2_CACHE[0] = v1_log_pos_pt(V1Iv(V1_ONE << 1, V1_ONE << 1))
    return v1_add(ln_z, v1_scale_int(V1_LN2_CACHE[0], m))


def v1_log_pos(x_iv):
    x_iv = v1_rat(x_iv)
    v1_req(x_iv.lo > 0, "log requires positive interval")
    if x_iv.lo == x_iv.hi:
        return v1_log_pos_pt(x_iv)
    return V1Iv(v1_log_pos_pt(V1Iv(x_iv.lo)).lo, v1_log_pos_pt(V1Iv(x_iv.hi)).hi)


def v1_asin_pos_pt(x_iv):
    v1_req(x_iv.lo >= 0 and x_iv.hi <= V1_ONE, "asin domain")
    if x_iv.hi == 0:
        return V1Iv(0, 0)
    if x_iv.lo == V1_ONE and x_iv.hi == V1_ONE:
        return v1_div_int(V1_PI, 2)
    if x_iv.hi <= (V1_ONE >> 1):
        t = v1_div(x_iv, v1_sqrt(v1_sub(V1Iv(V1_ONE), v1_sq(x_iv))))
        arg = v1_div(t, v1_add(V1Iv(V1_ONE), v1_sqrt(v1_add(V1Iv(V1_ONE), v1_sq(t)))))
        return v1_scale_int(v1_atan_pos_pt(arg, 44), 2)
    y = v1_sqrt(v1_div_int(v1_sub(V1Iv(V1_ONE), x_iv), 2))
    t = v1_div(y, v1_sqrt(v1_sub(V1Iv(V1_ONE), v1_sq(y))))
    arg = v1_div(t, v1_add(V1Iv(V1_ONE), v1_sqrt(v1_add(V1Iv(V1_ONE), v1_sq(t)))))
    return v1_sub(v1_div_int(V1_PI, 2), v1_scale_int(v1_atan_pos_pt(arg, 44), 4))


def v1_sin_cos_pt(x_iv):
    v1_req(x_iv.lo >= 0, "sin_cos_pt expects x >= 0")
    mid = (x_iv.lo + x_iv.hi) >> 1
    k_int = (mid + V1_PI.lo) // V1_TWO_PI.lo
    r = v1_sub(x_iv, v1_scale_int(V1_TWO_PI, k_int))
    while r.lo > V1_PI.hi:
        r = v1_sub(r, V1_TWO_PI)
    while r.hi < -V1_PI.hi:
        r = v1_add(r, V1_TWO_PI)
    m = 0
    while v1_max_abs(r) > (V1_ONE >> 2):
        r = V1Iv(r.lo >> 1, (r.hi + 1) >> 1)
        m += 1
    r2 = v1_sq(r)
    p = r
    s_sin = V1Iv(0, 0)
    fac = 1
    for n in range(18):
        if n > 0:
            fac *= (2 * n) * (2 * n + 1)
            p = v1_mul(p, r2)
        t = v1_div_int(p, fac)
        s_sin = v1_sub(s_sin, t) if (n & 1) else v1_add(s_sin, t)
    rmax = v1_max_abs(r)
    tail_s = v1_cdiv((rmax ** 37) >> (36 * V1_BITS), v1_fact(37)) + 1
    s = V1Iv(s_sin.lo - tail_s, s_sin.hi + tail_s)
    p = V1Iv(V1_ONE, V1_ONE)
    s_cos = V1Iv(V1_ONE, V1_ONE)
    fac = 1
    for n in range(1, 19):
        fac *= (2 * n - 1) * (2 * n)
        p = v1_mul(p, r2)
        t = v1_div_int(p, fac)
        s_cos = v1_sub(s_cos, t) if (n & 1) else v1_add(s_cos, t)
    tail_c = v1_cdiv((rmax ** 38) >> (37 * V1_BITS), v1_fact(38)) + 1
    c = V1Iv(s_cos.lo - tail_c, s_cos.hi + tail_c)
    for _ in range(m):
        s_new = v1_scale_int(v1_mul(s, c), 2)
        c_new = v1_sub(v1_sq(c), v1_sq(s))
        s, c = s_new, c_new
    return (
        V1Iv(max(-V1_ONE, s.lo), min(V1_ONE, s.hi)),
        V1Iv(max(-V1_ONE, c.lo), min(V1_ONE, c.hi)),
    )


def v1_sin_cos_iv(x_iv):
    x_iv = v1_rat(x_iv)
    if x_iv.lo == x_iv.hi:
        return v1_sin_cos_pt(x_iv)
    mid = V1Iv((x_iv.lo + x_iv.hi) >> 1)
    h = (x_iv.hi - x_iv.lo + 1) >> 1
    sm, cm = v1_sin_cos_pt(mid)
    return (
        V1Iv(max(-V1_ONE, sm.lo - h), min(V1_ONE, sm.hi + h)),
        V1Iv(max(-V1_ONE, cm.lo - h), min(V1_ONE, cm.hi + h)),
    )


def v1_erf_pos_pt(x_iv):
    v1_req(x_iv.lo >= 0, "erf requires x >= 0")
    if x_iv.hi == 0:
        return V1Iv(0, 0)
    if x_iv.lo >= (11 << V1_BITS):
        tail = v1_div(v1_exp_neg_pt(v1_sq(x_iv)), v1_mul(V1_SQRT_PI, x_iv))
        return V1Iv(V1_ONE - tail.hi, V1_ONE)
    x2 = v1_sq(x_iv)
    two_x2 = v1_scale_int(x2, 2)
    e_neg = v1_exp_neg_pt(x2)
    term = x_iv
    s = x_iv
    for n in range(1, 360):
        term = v1_div_int(v1_mul(term, two_x2), 2 * n + 1)
        s = v1_add(s, term)
        den_next = 2 * n + 3
        if two_x2.hi < ((den_next << V1_BITS) >> 1) and term.hi <= 4:
            # Geometric tail strictly bounded by term_n * r / (1 - r) <= term_n since r < 1/2
            rem = V1Iv(0, term.hi + 2)
            out = v1_mul(v1_mul(v1_div(V1Iv(V1_ONE << 1), V1_SQRT_PI), e_neg), v1_add(s, rem))
            return V1Iv(max(0, out.lo), min(V1_ONE, out.hi))
    raise RuntimeError("v1_erf_pos_pt did not converge")


def v1_erf_pos(x_iv):
    x_iv = v1_rat(x_iv)
    if x_iv.lo == x_iv.hi:
        return v1_erf_pos_pt(x_iv)
    return V1Iv(v1_erf_pos_pt(V1Iv(x_iv.lo)).lo, v1_erf_pos_pt(V1Iv(x_iv.hi)).hi)


# ============================================================================
# MODULE 1: EXTENDED FARY-MILNOR / FENCHEL SELF-TUBE THEOREM (120x180x120)
# ============================================================================
def v1_certify_fm(Ms_q):
    t0 = monotonic_ns()
    s0 = Q(1, 12)
    ln2 = v1_log_pos_pt(v1_rat(2))
    ln_inv_s0 = v1_log_pos_pt(v1_rat(12))
    v1_req(Q(12, 1) > Q(1, 2) + s0, "FM Part A monotonicity")
    partA = v1_sub(
        v1_add(
            v1_sub(
                v1_add(v1_sub(v1_rat(12), v1_mul(v1_rat(Q(1, 2) + s0), ln_inv_s0)), v1_rat(Q(1, 2))),
                v1_rat((1 + s0) * s0),
            ),
            v1_sub(ln2, V1Iv(V1_ONE)),
        ),
        v1_add(
            v1_mul(v1_rat(1 + s0), v1_sub(ln2, v1_rat(Q(1, 2)))),
            v1_rat(3 + Q(3, 4) * s0),
        ),
    )
    v1_req(partA.lo > 0, f"FM g''>0 Part A failed: {v1_fmt(partA.lo)}")

    Ns_c, Nt_c = 18, 16
    s_grid_c = [s0 + (Q(1) - s0) * Q(i, Ns_c) for i in range(Ns_c + 1)]
    t_grid_c = [Q(j, Nt_c) for j in range(Nt_c + 1)]
    dt_c = v1_rat(Q(1, Nt_c))
    half = v1_rat(Q(1, 2))
    quarter = v1_rat(Q(1, 4))
    one = V1Iv(V1_ONE, V1_ONE)
    for i in range(Ns_c):
        s_iv = V1Iv(v1_rat(s_grid_c[i]).lo, v1_rat(s_grid_c[i + 1]).hi)
        H0_iv = v1_sub(v1_add(v1_div(one, s_iv), half), v1_mul(half, v1_log_pos(s_iv)))
        int_iv = V1Iv(0, 0)
        oms = v1_sub(one, s_iv)
        ops = v1_add(one, s_iv)
        for j in range(Nt_c):
            t_iv = V1Iv(v1_rat(t_grid_c[j]).lo, v1_rat(t_grid_c[j + 1]).hi)
            omt = v1_sub(one, t_iv)
            opt = v1_add(one, t_iv)
            A_til = v1_add(ops, v1_mul(oms, t_iv))
            B = v1_mul(opt, v1_add(omt, v1_mul(s_iv, opt)))
            sA_til = v1_sqrt(A_til)
            s_omt = v1_sqrt(omt)
            sA = v1_mul(s_omt, sA_til)
            sB = v1_sqrt(B)
            u = v1_add(sA, sB)
            us = v1_mul(half, v1_add(v1_div(v1_mul(omt, s_omt), sA_til), v1_div(v1_sq(opt), sB)))
            uss = v1_neg(v1_mul(
                quarter,
                v1_add(
                    v1_div(v1_mul(v1_sq(omt), s_omt), v1_mul(A_til, sA_til)),
                    v1_div(v1_pow(opt, 4), v1_mul(B, sB)),
                ),
            ))
            Phi = v1_log_pos(v1_div_int(u, 2))
            Phis = v1_div(us, u)
            Phiss = v1_sub(v1_div(uss, u), v1_sq(Phis))
            term = v1_add(v1_sub(Phi, v1_mul(ops, Phis)), v1_mul(v1_mul(s_iv, oms), Phiss))
            int_iv = v1_add(int_iv, v1_mul(term, dt_c))
        tot = v1_add(H0_iv, int_iv)
        v1_req(tot.lo > 0, f"FM g''>0 Part B failed at bin {i}")

    M_t = 24
    t_edges = [Q(1) - (Q(M_t - k, M_t) ** 3) for k in range(M_t + 1)]
    t_mids_w = [(v1_rat(v1_qdiv(t_edges[k] + t_edges[k + 1], 2)), v1_rat(t_edges[k + 1] - t_edges[k])) for k in range(M_t)]
    t_nodes = [v1_rat(te) for te in t_edges]
    t_widths = [v1_rat(t_edges[k + 1] - t_edges[k]) for k in range(M_t)]
    pi3 = v1_mul(v1_sq(V1_PI), V1_PI)
    four_over_pi3 = v1_div(v1_rat(4), pi3)

    def eval_Phi_pt(s_iv, t_iv):
        oms = v1_sub(one, s_iv)
        ops = v1_add(one, s_iv)
        p1 = v1_mul(v1_sub(one, t_iv), v1_add(ops, v1_mul(oms, t_iv)))
        p2 = v1_mul(v1_add(one, t_iv), v1_sub(ops, v1_mul(oms, t_iv)))
        return v1_log_pos(v1_div_int(v1_add(v1_sqrt(p1), v1_sqrt(p2)), 2))

    def S_upper_pt(s_iv):
        s = V1Iv(s_iv.lo)
        if s.lo >= V1_ONE:
            return V1Iv(0, 0)
        oms = v1_sub(one, s)
        phi_int = V1Iv(0, 0)
        for tm, wt in t_mids_w:
            phi_int = v1_add(phi_int, v1_mul(eval_Phi_pt(s, tm), wt))
        val = v1_mul(v1_mul(four_over_pi3, oms), v1_add(v1_sub(half, v1_mul(half, v1_log_pos_pt(s))), phi_int))
        return V1Iv(val.hi)

    def S_lower_pt(s_iv):
        s = V1Iv(s_iv.hi)
        if s.hi >= V1_ONE:
            return V1Iv(0, 0)
        oms = v1_sub(one, s)
        log_s = v1_log_pos_pt(s)
        vals = [v1_mul(half, v1_log_pos_pt(v1_add(one, s)))]
        for k in range(1, M_t):
            vals.append(eval_Phi_pt(s, t_nodes[k]))
        vals.append(v1_mul(half, log_s))
        phi_lo = V1Iv(0, 0)
        for k in range(M_t):
            phi_lo = v1_add(phi_lo, v1_mul(v1_mul(half, v1_add(vals[k], vals[k + 1])), t_widths[k]))
        val = v1_mul(v1_mul(four_over_pi3, oms), v1_add(v1_sub(half, v1_mul(half, log_s)), phi_lo))
        return V1Iv(max(0, val.lo))

    def neg_gp_upper_pt(s_iv):
        s = V1Iv(s_iv.lo)
        if s.lo >= V1_ONE:
            return V1Iv(0, 0)
        oms = v1_sub(one, s)
        phi_int = V1Iv(0, 0)
        for tm, wt in t_mids_w:
            phi_int = v1_add(phi_int, v1_mul(eval_Phi_pt(s, tm), wt))
        F_up = v1_add(v1_sub(half, v1_mul(half, v1_log_pos_pt(s))), phi_int)
        val = v1_div(v1_add(F_up, v1_div(oms, v1_scale_int(s, 2))), v1_scale_int(v1_mul(pi3, s), 2))
        return V1Iv(val.hi)

    # Straight-line Abel identity: 4 * int_0^1 S(s) ds = 1/pi
    N_chk = 80
    sl_lo = V1Iv(0, 0)
    sl_hi = V1Iv(0, 0)
    ds_chk = v1_rat(Q(1, N_chk))
    s1_chk = v1_rat(Q(1, N_chk))
    sl_hi = v1_add(
        sl_hi,
        v1_mul(
            v1_mul(four_over_pi3, s1_chk),
            v1_add(v1_sub(one, v1_mul(half, v1_log_pos_pt(s1_chk))), v1_div_int(s1_chk, 4)),
        ),
    )
    for k in range(1, N_chk):
        s_k = v1_rat(Q(k, N_chk))
        sl_lo = v1_add(sl_lo, v1_mul(S_lower_pt(s_k), ds_chk))
        sl_hi = v1_add(sl_hi, v1_mul(S_upper_pt(s_k), ds_chk))
    inv_pi = v1_div(one, V1_PI)
    v1_req(v1_scale_int(sl_lo, 4).lo < inv_pi.hi and v1_scale_int(sl_hi, 4).hi > inv_pi.lo, "Abel identity failed")

    # Monotone 2D interval lower bound on Psi_perp(h_j) using exact 48-bit threshold walk (ZERO isqrt in inner loop!)
    Nh = 120
    h_grid = [Q(2 * j, Nh) for j in range(Nh + 1)]
    N_stab = 1000
    S_lo_tab = [None] + [S_lower_pt(v1_rat(Q(k, N_stab))) for k in range(1, N_stab + 1)]
    S_lo_tab[0] = S_lo_tab[1]
    for k in range(N_stab - 1, -1, -1):
        if S_lo_tab[k].lo < S_lo_tab[k + 1].lo:
            S_lo_tab[k] = S_lo_tab[k + 1]
    # Scale S_tab_lo to 48-bit floor for fast exact inner sum (downward-rounded!)
    FM_B = 48
    FM_ONE = 1 << FM_B
    SH_DOWN = V1_BITS - FM_B
    S_tab_fm = [s.lo >> SH_DOWN for s in S_lo_tab]
    # Exact threshold: w2_hi <= W2_THRESH[k] => w2_hi * N_stab^2 <= 4 * FM_ONE * k^2 => sqrt(w2_hi/4)*N_stab <= k!
    N_stab2 = N_stab * N_stab
    W2_THRESH = [(4 * FM_ONE * k * k) // N_stab2 for k in range(N_stab + 1)]
    FOUR_FM = 4 * FM_ONE

    def F_mu_iv(m_q):
        if m_q <= Q(-1):
            return v1_neg(V1_PI)
        if m_q >= Q(1):
            return V1_PI
        if m_q == 0:
            return V1Iv(0, 0)
        if m_q < 0:
            mp = v1_rat(-m_q)
            return v1_neg(v1_scale_int(v1_add(v1_mul(mp, v1_sqrt(v1_sub(one, v1_sq(mp)))), v1_asin_pos_pt(mp)), 2))
        mp = v1_rat(m_q)
        return v1_scale_int(v1_add(v1_mul(mp, v1_sqrt(v1_sub(one, v1_sq(mp)))), v1_asin_pos_pt(mp)), 2)

    def to_fm_lo(q_val):
        q = Q(q_val)
        return (q.numerator << FM_B) // q.denominator

    def to_fm_hi(q_val):
        q = Q(q_val)
        return v1_cdiv(q.numerator << FM_B, q.denominator)

    Nmu = 120
    mu_edges = [Q(-1) + Q(2 * k, Nmu) for k in range(Nmu + 1)]
    F_mu = [F_mu_iv(m_q) for m_q in mu_edges]
    mu_w_fm = []
    for k in range(Nmu):
        w_lo = v1_sub(F_mu[k + 1], F_mu[k]).lo
        v1_req(w_lo > 0, "FM mu weight nonpositive")
        mu_w_fm.append(w_lo >> SH_DOWN)
    mu_lo_fm = [to_fm_lo(mu_edges[k]) for k in range(Nmu)]

    Nrho = 180
    Psi_lo = [None] * (Nh + 1)
    for j in range(1, Nh + 1):
        d_q = h_grid[j]
        d2_hi = to_fm_hi(d_q * d_q)
        h_max_rho = d_q + Q(2)
        dr_lo_128 = v1_rat(v1_qdiv(h_max_rho, Nrho)).lo
        acc_fm = 0
        for ir in range(Nrho):
            ra_q = h_max_rho * Q(ir, Nrho)
            rb_q = h_max_rho * Q(ir + 1, Nrho)
            ra2_hi = to_fm_hi(ra_q * ra_q)
            rb2_hi = to_fm_hi(rb_q * rb_q)
            td_ra_lo = to_fm_lo(Q(2) * d_q * ra_q)
            td_ra_hi = to_fm_hi(Q(2) * d_q * ra_q)
            td_rb_lo = to_fm_lo(Q(2) * d_q * rb_q)
            td_rb_hi = to_fm_hi(Q(2) * d_q * rb_q)
            if rb_q > Q(2) - d_q:
                m_cut = v1_qdiv(rb_q * rb_q + d_q * d_q - Q(4), Q(2) * d_q * rb_q)
                if m_cut >= Q(1):
                    continue
                im_start = max(0, int((m_cut + Q(1)) * Q(Nmu, 2)))
            else:
                im_start = 0
            idx = N_stab
            base_a = ra2_hi + d2_hi
            base_b = rb2_hi + d2_hi
            for im in range(im_start, Nmu):
                mla = mu_lo_fm[im]
                if mla >= 0:
                    term_a = -((td_ra_lo * mla) >> FM_B)
                    term_b = -((td_rb_lo * mla) >> FM_B)
                else:
                    term_a = -((td_ra_hi * mla) >> FM_B)
                    term_b = -((td_rb_hi * mla) >> FM_B)
                    # Note: for negative mla, -td_hi * mla >= 0; ceil((-td_hi*mla)/2^48) = -((td_hi*mla) >> 48)
                    # Wait: check sign! If td_hi*mla = -5 and FM_B=2 (div 4): (-5)>>2 = -2, so -(-2) = 2 = ceil(5/4)! EXACT!
                w2_hi = base_a + term_a
                wb = base_b + term_b
                if wb > w2_hi:
                    w2_hi = wb
                if w2_hi >= FOUR_FM:
                    continue
                if w2_hi <= 0:
                    idx = 0
                else:
                    while idx > 0 and w2_hi <= W2_THRESH[idx - 1]:
                        idx -= 1
                    while idx < N_stab and w2_hi > W2_THRESH[idx]:
                        idx += 1
                    if idx >= N_stab:
                        continue
                s_lo = S_tab_fm[idx]
                if s_lo > 0:
                    acc_fm += (mu_w_fm[im] * s_lo) >> FM_B
        # acc_fm is scaled by FM_ONE = 2^48; multiply by dr_lo_128 (scaled by 2^128) and shift right by FM_B -> scaled by 2^128!
        Psi_lo[j] = V1Iv((dr_lo_128 * acc_fm) >> FM_B)

    # Extended (2, pi) free self-tube deficit (Nh_ext=40, Nrho_ext=120, Nmu_ext=120)
    h_max_q = Q(314155, 100000)
    v1_req(v1_rat(h_max_q).hi < V1_PI.lo, "FM h_max_q must be < pi")
    Nh_ext = 40
    h_ext = [Q(2) + (h_max_q - Q(2)) * Q(j, Nh_ext) for j in range(Nh_ext + 1)]
    Nmu_ext = 120
    mu_edges_ext = [Q(k, Nmu_ext) for k in range(Nmu_ext + 1)]
    F_mu_ext = [F_mu_iv(m_q) for m_q in mu_edges_ext]
    mu_w_ext_fm = []
    for k in range(Nmu_ext):
        w_lo = v1_sub(F_mu_ext[k + 1], F_mu_ext[k]).lo
        v1_req(w_lo > 0, "FM ext mu weight nonpositive")
        mu_w_ext_fm.append(w_lo >> SH_DOWN)
    mu_lo_ext_fm = [to_fm_lo(mu_edges_ext[k]) for k in range(Nmu_ext)]
    Nrho_ext = 120
    cos_ext = [v1_sin_cos_pt(v1_rat(h_ext[j]))[1] for j in range(Nh_ext + 1)]
    delta_ext_lo = V1Iv(0, 0)
    for j in range(1, Nh_ext + 1):
        d_q = h_ext[j]
        d2_hi = to_fm_hi(d_q * d_q)
        r_start = d_q - Q(2)
        dr_lo_128 = v1_rat(Q(4, Nrho_ext)).lo
        acc_fm = 0
        for ir in range(Nrho_ext):
            ra_q = r_start + Q(4 * ir, Nrho_ext)
            rb_q = r_start + Q(4 * (ir + 1), Nrho_ext)
            ra2_hi = to_fm_hi(ra_q * ra_q)
            rb2_hi = to_fm_hi(rb_q * rb_q)
            td_ra_lo = to_fm_lo(Q(2) * d_q * ra_q)
            td_rb_lo = to_fm_lo(Q(2) * d_q * rb_q)
            m_cut = v1_qdiv(rb_q * rb_q + d_q * d_q - Q(4), Q(2) * d_q * rb_q)
            if m_cut >= Q(1):
                continue
            im_start = max(0, int(m_cut * Nmu_ext))
            idx = N_stab
            base_a = ra2_hi + d2_hi
            base_b = rb2_hi + d2_hi
            for im in range(im_start, Nmu_ext):
                mla = mu_lo_ext_fm[im]
                w2_hi = base_a - ((td_ra_lo * mla) >> FM_B)
                wb = base_b - ((td_rb_lo * mla) >> FM_B)
                if wb > w2_hi:
                    w2_hi = wb
                if w2_hi >= FOUR_FM:
                    continue
                if w2_hi <= 0:
                    idx = 0
                else:
                    while idx > 0 and w2_hi <= W2_THRESH[idx - 1]:
                        idx -= 1
                    while idx < N_stab and w2_hi > W2_THRESH[idx]:
                        idx += 1
                    if idx >= N_stab:
                        continue
                s_lo = S_tab_fm[idx]
                if s_lo > 0:
                    acc_fm += (mu_w_ext_fm[im] * s_lo) >> FM_B
        psi_j = V1Iv((dr_lo_128 * acc_fm) >> FM_B)
        sin_int_ext = v1_sub(cos_ext[j - 1], cos_ext[j])
        v1_req(sin_int_ext.lo > 0, "FM ext sin integral nonpositive")
        delta_ext_lo = v1_add(delta_ext_lo, v1_scale_int(v1_mul(psi_j, sin_int_ext), 2))

    # Fubini curvature-excess annihilation & C_FM(Ms)
    u0 = h_grid[1]
    s_u0 = v1_rat(v1_qdiv(u0, 2))
    c_small_chk = v1_add(
        v1_add(
            v1_rat(Q(1000, 998)),
            v1_mul(v1_mul(v1_rat(Q(500, 999)), s_u0), v1_log_pos_pt(v1_div(one, s_u0))),
        ),
        v1_sq(s_u0),
    )
    v1_req(c_small_chk.hi < v1_rat(Q(3, 2)).lo, "FM small-u K_sec bound failed")

    Nu1, Nu2 = 200, 80
    u_edges = [u0 + (Q(2) - u0) * Q(k, Nu1) for k in range(Nu1 + 1)]
    pi_hi_q = Q(31416, 10000)
    v1_req(v1_rat(pi_hi_q).lo > V1_PI.hi, "pi_hi_q must exceed pi")
    for k in range(1, Nu2 + 1):
        u_edges.append(Q(2) + (pi_hi_q - Q(2)) * Q(k, Nu2))
    Nu = len(u_edges) - 1

    K_sec_hi = []
    for k in range(Nu):
        ua = v1_rat(u_edges[k])
        s_ua, _ = v1_sin_cos_pt(v1_div_int(ua, 2))
        b_mvt = neg_gp_upper_pt(s_ua)
        S_top = S_upper_pt(s_ua)
        S_bot = S_lower_pt(v1_div_int(ua, 2)) if u_edges[k] < 2 else V1Iv(0, 0)
        den = v1_sub(v1_sq(ua), v1_scale_int(v1_sq(s_ua), 4))
        v1_req(den.lo > 0, "FM K_sec denom nonpositive")
        b_sec = v1_div(V1Iv(max(0, v1_sub(S_top, S_bot).hi)), V1Iv(den.lo))
        K_sec_hi.append(V1Iv(min(b_mvt.hi, b_sec.hi)))

    def int_u_minus_a_K(a_q):
        acc = V1Iv(0, 0)
        for k in range(Nu):
            if u_edges[k + 1] <= a_q:
                continue
            ua_eff = max(u_edges[k], a_q)
            ub = u_edges[k + 1]
            acc = v1_add(acc, v1_mul(v1_rat(Q(1, 2) * ((ub - a_q) ** 2 - (ua_eff - a_q) ** 2)), K_sec_hi[k]))
        return V1Iv(acc.hi)

    cos_h = [one] + [v1_sin_cos_pt(v1_rat(h_grid[j]))[1] for j in range(1, Nh + 1)]
    tan_h_2 = [V1Iv(0, 0)]
    for j in range(1, Nh + 1):
        sj, cj = v1_sin_cos_pt(v1_rat(v1_qdiv(h_grid[j], 2)))
        tan_h_2.append(v1_div(v1_scale_int(sj, 2), cj))
    v1_req(tan_h_2[1].hi < v1_mul(v1_rat(Q(101, 100)), v1_rat(u0)).lo, "FM 2tan(h1/2) bound")

    big_u_int = V1Iv(0, 0)
    for k in range(Nu):
        big_u_int = v1_add(big_u_int, v1_mul(v1_rat(Q(1, 2) * (u_edges[k + 1] ** 2 - u_edges[k] ** 2)), K_sec_hi[k]))

    fm_free_lo = V1Iv(0, 0)
    max_frac_iv = V1Iv(0, 0)
    three_pi2 = v1_scale_int(v1_sq(V1_PI), 3)
    two_ms = v1_scale_int(v1_rat(Ms_q), 2)
    exc_pref = v1_div(two_ms, three_pi2)
    two_pi_3 = v1_scale_int(pi3, 2)
    j1_base = v1_mul(v1_div(v1_rat(3), two_pi_3), v1_rat(Q(101, 100) * u0 * Q(10, 27)))
    four_pi = v1_scale_int(V1_PI, 4)

    for j in range(1, Nh + 1):
        ha = h_grid[j - 1]
        hb = h_grid[j]
        if j == 1:
            wtot_hi = v1_add(j1_base, v1_mul(big_u_int, tan_h_2[1]))
        else:
            w_dir = int_u_minus_a_K(ha)
            w_red = v1_scale_int(int_u_minus_a_K(max(Q(2), 2 * ha)), 8) if (2 * hb > 2 and 2 * ha < pi_hi_q) else V1Iv(0, 0)
            wtot_hi = v1_mul(v1_add(w_dir, w_red), tan_h_2[j])
        exc_hi = v1_mul(exc_pref, wtot_hi)
        dself_lo = v1_div(Psi_lo[j], V1_TWO_PI)
        v1_req(dself_lo.lo > exc_hi.hi, f"FM annihilation failed at bin {j}")
        frac_hi = v1_div(V1Iv(exc_hi.hi), V1Iv(dself_lo.lo))
        if frac_hi.hi > max_frac_iv.hi:
            max_frac_iv = V1Iv(frac_hi.hi)
        sin_int = v1_sub(cos_h[j - 1], cos_h[j])
        v1_req(sin_int.lo > 0, "FM sin integral nonpositive")
        fm_free_lo = v1_add(fm_free_lo, v1_mul(v1_mul(four_pi, v1_sub(dself_lo, exc_hi)), sin_int))

    c_fm_lo = V1Iv(v1_add(fm_free_lo, delta_ext_lo).lo)
    print(
        f"[V1 Module 1] Fary-Milnor/Fenchel PASS ({v1_sec(monotonic_ns() - t0)}): "
        f"C_FM({Ms_q}) >= {v1_fmt(c_fm_lo.lo, 6)}, max_frac <= {v1_fmt_hi(max_frac_iv.hi, 4)}",
        flush=True,
    )
    return {"c_fm_lo": c_fm_lo, "max_frac_hi": max_frac_iv}


# ============================================================================
# MODULE 2: SHERMAN-MORRISON ZONAL TRANSFER FOR ALL k > 0
# ============================================================================
def v1_build_W_exact(N_max=28):
    P_all = [[Q(1)], [Q(0), Q(1)]]
    for m in range(2, 2 * N_max + 1):
        prev1 = P_all[m - 1]
        prev2 = P_all[m - 2]
        cur = [Q(0)] * (m + 1)
        for j, v in enumerate(prev1):
            cur[j + 1] += Q(2 * m - 1, m) * v
        for j, v in enumerate(prev2):
            cur[j] -= Q(m - 1, m) * v
        P_all.append(cur)
    I_tab = [[Q(0)] * (N_max + 1) for _ in range(N_max + 1)]
    for j in range(N_max + 1):
        I_tab[0][j] = Q(1, 2 * j + 1)
        for n in range(1, N_max + 1):
            I_tab[n][j] = I_tab[n - 1][j] * Q(2 * n, 2 * n + 2 * j + 1)
    tab = [[Q(0)] * (N_max + 1) for _ in range(N_max + 1)]
    for L in range(N_max + 1):
        poly = P_all[2 * L]
        for n in range(L, N_max + 1):
            integ = Q(0)
            for j in range(L + 1):
                integ += poly[2 * j] * I_tab[n][j]
            tab[L][n] = Q((4 * L + 1) * ((-1) ** n), v1_fact(n) * v1_fact(n + 1)) * integ
    return tab


def v1_certify_sm(pkg):
    t0 = monotonic_ns()
    Ms = pkg["Ms"]
    a = pkg["a"]
    s2 = pkg["s2"]
    al_th = pkg["alpha_th"]
    c1 = pkg["c1_sub"]
    c2 = pkg["c2_sub"]
    v1_req(Ms > 0 and a > 0 and al_th > 0 and c1 >= 0 and c2 >= 0, "SM parameters domain")
    if c2 > 0:
        v1_req(s2 > 0, "s2 must be > 0 when c2_sub > 0")

    N_W = 28
    W_tab = v1_build_W_exact(N_W)
    W_iv = [[v1_rat(W_tab[L][n]) for n in range(N_W + 1)] for L in range(N_W + 1)]
    A_tab = [Q((-1) ** n, v1_fact(n) * v1_fact(n + 1)) for n in range(N_W + 1)]
    A_iv = [v1_rat(v) for v in A_tab]
    G1_iv = [v1_rat(v1_qdiv(W_tab[0][n] - A_tab[n], 4)) for n in range(1, N_W + 1)]
    lam_ratio = [None] + [v1_rat(Q((2 * L - 1) * (2 * L + 3), 3)) for L in range(1, N_W + 1)]

    Ms_iv = v1_rat(Ms)
    k0_iv = v1_div(V1_TWO_PI_SQ, Ms_iv)
    v1_req(k0_iv.hi < v1_rat(Q(9, 2)).lo, "k0 must be < 9/2")
    t_max = Q(81, 16)
    n1 = N_W + 1
    f_n1 = v1_fact(n1) * v1_fact(n1 + 1)
    first_W_tail = Q(4 * n1 * n1, f_n1) * (t_max ** n1)
    ratio_W = Q((n1 + 1) ** 2, n1 * n1 * (n1 + 1) * (n1 + 2)) * t_max
    v1_req(ratio_W < Q(1, 2), "W tail ratio")
    W_tail_err = v1_rat(2 * first_W_tail)
    A_tail_err = v1_rat(2 * Q(1, f_n1) * (t_max ** n1))
    G1_tail_err = v1_rat(2 * Q(4 * n1 * n1 + 1, 4 * f_n1) * (t_max ** (n1 - 1)))
    wL_tail_hi = v1_rat(2 * Q(4 * n1 * n1, f_n1) * (t_max ** (n1 - 1))).hi
    S_Ltail_div_k2 = v1_rat(2 * Q(2 * n1 * n1) * t_max * ((Q(4 * n1 * n1, f_n1) * (t_max ** (n1 - 1))) ** 2))

    N_h1 = 28
    H1_pref = v1_scale_int(v1_mul(V1_PI, v1_rat(a * c1)), 8)
    a_iv = v1_rat(a)
    al_th_iv = v1_rat(al_th)
    one = V1Iv(V1_ONE, V1_ONE)
    c2_iv = v1_rat(c2)
    four_s2_iv = v1_rat(4 * s2) if c2 > 0 else None

    def h1_hat_series(k_iv):
        ak = v1_mul(a_iv, k_iv)
        v1_req(ak.hi <= (9 << V1_BITS), "ak > 9 in series")
        z = v1_sq(ak)
        t_n = one
        val = v1_rat(Q(1, 3))
        for n in range(1, N_h1 + 1):
            t_n = v1_div_int(v1_mul(v1_neg(t_n), z), 2 * n * (2 * n + 1))
            val = v1_add(val, v1_div_int(t_n, (2 * n + 1) * (2 * n + 3)))
        t_next = v1_div_int(v1_mul(v1_abs(t_n), V1Iv(z.hi)), (2 * N_h1 + 2) * (2 * N_h1 + 3))
        rem_mag = v1_div_int(t_next, (2 * N_h1 + 3) * (2 * N_h1 + 5))
        return v1_mul(H1_pref, V1Iv(val.lo - rem_mag.hi, val.hi + rem_mag.hi))

    def h2_hat_iv(k_iv):
        if c2 == 0:
            return V1Iv(0, 0)
        return v1_mul(c2_iv, v1_exp_neg(v1_div(v1_sq(k_iv), four_s2_iv)))

    h0_iv = v1_add(v1_div_int(H1_pref, 3), c2_iv)
    v1_req(Ms_iv.lo > h0_iv.hi, "h_hat(0) >= Ms")

    def eval_F_and_Deff(k_iv):
        t = v1_sq(v1_div_int(k_iv, 2))
        w0 = W_iv[0][N_W]
        al = A_iv[N_W]
        for n in range(N_W - 1, -1, -1):
            w0 = v1_add(v1_mul(w0, t), W_iv[0][n])
            al = v1_add(v1_mul(al, t), A_iv[n])
        w0 = V1Iv(w0.lo - W_tail_err.hi, w0.hi + W_tail_err.hi)
        al = V1Iv(al.lo - A_tail_err.hi, al.hi + A_tail_err.hi)

        g1 = G1_iv[-1]
        for idx in range(len(G1_iv) - 2, -1, -1):
            g1 = v1_add(v1_mul(g1, t), G1_iv[idx])
        g1 = V1Iv(g1.lo - G1_tail_err.hi, g1.hi + G1_tail_err.hi)

        k2 = v1_sq(k_iv)
        inv_th_k2 = v1_div(v1_add(one, v1_mul(al_th_iv, k2)), al_th_iv)

        def wL_div_k2(L):
            s_val = W_iv[L][N_W]
            for n in range(N_W - 1, L - 1, -1):
                s_val = v1_add(v1_mul(s_val, t), W_iv[L][n])
            if L > 1:
                s_val = v1_mul(s_val, v1_pow(t, L - 1))
            return v1_div_int(V1Iv(s_val.lo - wL_tail_hi, s_val.hi + wL_tail_hi), 4)

        w1_k2 = wL_div_k2(1)
        w2_k2 = wL_div_k2(2)
        S_div_k2 = v1_mul(
            inv_th_k2,
            v1_add(v1_mul(lam_ratio[1], v1_sq(w1_k2)), v1_mul(lam_ratio[2], v1_sq(w2_k2))),
        )
        s3_sum = V1Iv(0, 0)
        for L in range(3, N_W + 1):
            s3_sum = v1_add(s3_sum, v1_mul(lam_ratio[L], v1_sq(wL_div_k2(L))))
        S_div_k2 = v1_add(v1_add(S_div_k2, v1_mul(k2, s3_sum)), V1Iv(0, S_Ltail_div_k2.hi))

        S_perp = v1_mul(k2, S_div_k2)
        ratio_raw = v1_sub(one, v1_div(v1_mul(k_iv, Ms_iv), V1_TWO_PI_SQ))
        ratio_pos = V1Iv(max(0, ratio_raw.lo), max(0, ratio_raw.hi))
        D_eff = v1_sub(v1_sq(w0), v1_mul(ratio_pos, S_perp))

        h_hat = v1_add(h1_hat_series(k_iv), h2_hat_iv(k_iv))
        F_val = v1_sub(
            v1_add(
                v1_sub(
                    v1_mul(v1_mul(V1_TWO_PI_SQ, k_iv), v1_mul(v1_add(w0, al), g1)),
                    v1_mul(v1_mul(V1_TWO_PI_SQ, ratio_raw), v1_mul(k_iv, S_div_k2)),
                ),
                v1_mul(Ms_iv, v1_sq(al)),
            ),
            v1_mul(h_hat, D_eff),
        )
        return D_eff, F_val

    stack = [(0, k0_iv.lo, 0)]
    bins_low = 0
    min_F_lo = None
    min_Deff_lo = None
    while stack:
        ka, kb, dp = stack.pop()
        k_bin = V1Iv(ka, kb)
        D_eff, F_val = eval_F_and_Deff(k_bin)
        if D_eff.lo > 0 and F_val.lo > 0:
            bins_low += 1
            min_F_lo = F_val.lo if min_F_lo is None else min(min_F_lo, F_val.lo)
            min_Deff_lo = D_eff.lo if min_Deff_lo is None else min(min_Deff_lo, D_eff.lo)
        else:
            v1_req(dp < 24, f"SM low-k failed on [{v1_fmt(ka)}, {v1_fmt(kb)}]")
            km = (ka + kb) >> 1
            stack.append((km, kb, dp + 1))
            stack.append((ka, km, dp + 1))

    D_s, F_s = eval_F_and_Deff(V1Iv(k0_iv.lo, k0_iv.hi))
    v1_req(D_s.lo > 0 and F_s.lo > 0, "SM sliver failed")

    K_tail_q = Q(12, 1)
    v1_req(a * K_tail_q <= 9, "a * K_tail must be <= 9")
    if c2 > 0:
        v1_req(K_tail_q * K_tail_q > 2 * s2, "K_tail must exceed sqrt(2*s2)")
    K_tail_iv = v1_rat(K_tail_q)
    tail_hi = v1_add(
        v1_mul(V1_TWO_PI_SQ, v1_rat(c1)),
        v1_div(v1_scale_int(v1_mul(V1_PI, v1_rat(c1)), 12), v1_sq(v1_mul(a_iv, K_tail_iv))),
    )
    if c2 > 0:
        tail_hi = v1_add(tail_hi, v1_mul(v1_mul(c2_iv, K_tail_iv), v1_exp_neg_pt(v1_div(v1_sq(K_tail_iv), four_s2_iv))))
    v1_req(tail_hi.hi < V1_TWO_PI_SQ.lo, f"SM high-k tail failed: {v1_fmt(tail_hi.hi)}")

    stack_h = [(k0_iv.lo, K_tail_iv.hi, 0)]
    bins_high = 0
    min_gap_hi = None
    while stack_h:
        ka, kb, dp = stack_h.pop()
        k_bin = V1Iv(ka, kb)
        kh = v1_mul(k_bin, v1_add(h1_hat_series(k_bin), h2_hat_iv(k_bin)))
        gap = v1_sub(V1_TWO_PI_SQ, kh)
        if gap.lo > 0:
            bins_high += 1
            min_gap_hi = gap.lo if min_gap_hi is None else min(min_gap_hi, gap.lo)
        else:
            v1_req(dp < 22, f"SM high-k failed on [{v1_fmt(ka)}, {v1_fmt(kb)}]")
            km = (ka + kb) >> 1
            stack_h.append((km, kb, dp + 1))
            stack_h.append((ka, km, dp + 1))

    print(
        f"[V1 Module 2] Sherman-Morrison PASS ({v1_sec(monotonic_ns() - t0)}): "
        f"bins={bins_low}+{bins_high}, min_F>={v1_fmt(min_F_lo, 6)}, "
        f"min_Deff>={v1_fmt(min_Deff_lo, 6)}, high_gap>={v1_fmt(min_gap_hi, 5)}",
        flush=True,
    )
    return {"bins_low": bins_low, "bins_high": bins_high, "min_F_lo": min_F_lo, "min_Deff_lo": min_Deff_lo}


# ============================================================================
# MODULE 3: MULTI-SCALE GAUSSIAN VIRIALS, BALL MOMENTS, RIESZ ADMISSIBILITY
# ============================================================================
class V1Jet5:
    __slots__ = ("c",)

    def __init__(self, c):
        self.c = c


def v1_jet_mul(a, b):
    ac, bc = a.c, b.c
    return V1Jet5((
        v1_mul(ac[0], bc[0]),
        v1_add(v1_mul(ac[0], bc[1]), v1_mul(ac[1], bc[0])),
        v1_add(v1_add(v1_mul(ac[0], bc[2]), v1_scale_int(v1_mul(ac[1], bc[1]), 2)), v1_mul(ac[2], bc[0])),
        v1_add(
            v1_add(v1_mul(ac[0], bc[3]), v1_scale_int(v1_mul(ac[1], bc[2]), 3)),
            v1_add(v1_scale_int(v1_mul(ac[2], bc[1]), 3), v1_mul(ac[3], bc[0])),
        ),
        v1_add(
            v1_add(v1_mul(ac[0], bc[4]), v1_scale_int(v1_mul(ac[1], bc[3]), 4)),
            v1_add(
                v1_scale_int(v1_mul(ac[2], bc[2]), 6),
                v1_add(v1_scale_int(v1_mul(ac[3], bc[1]), 4), v1_mul(ac[4], bc[0])),
            ),
        ),
        v1_add(
            v1_add(v1_mul(ac[0], bc[5]), v1_scale_int(v1_mul(ac[1], bc[4]), 5)),
            v1_add(
                v1_add(v1_scale_int(v1_mul(ac[2], bc[3]), 10), v1_scale_int(v1_mul(ac[3], bc[2]), 10)),
                v1_add(v1_scale_int(v1_mul(ac[4], bc[1]), 5), v1_mul(ac[5], bc[0])),
            ),
        ),
    ))


def v1_poly_deriv_exp_u2(poly):
    n = len(poly)
    out = [Q(0)] * (n + 1)
    for k, c in enumerate(poly):
        if k > 0:
            out[k - 1] += k * c
        out[k + 1] -= 2 * c
    return out


def v1_exact_L1_CS(poly):
    n = len(poly)
    even_moms = [Q(1, 2)]
    for j in range(1, n + 2):
        even_moms.append(even_moms[-1] * Q(2 * j - 1, 2))
    s_even = Q(0)
    s_odd = Q(0)
    for i, ci in enumerate(poly):
        if ci == 0:
            continue
        for j, cj in enumerate(poly):
            if cj == 0:
                continue
            if ((i + j) & 1) == 0:
                s_even += ci * cj * even_moms[(i + j) >> 1]
            else:
                k = (i + j - 1) >> 1
                s_odd += ci * cj * Q(v1_fact(k), 2)
    int_p2 = v1_add(v1_mul(v1_rat(s_even), V1_SQRT_PI), v1_rat(s_odd))
    return v1_sqrt(v1_mul(v1_div_int(V1_SQRT_PI, 2), int_p2))


def v1_build_df_tables():
    tiers = ((2, 46), (4, 86), (6, 128))
    K_asy = 11
    tables = {}
    for m in (3, 4, 5, 6):
        tier_data = []
        for ymax, nser in tiers:
            n1 = nser + 1
            ratio_chk = Q(2 * ymax * ymax * (m + n1 + 1), n1 * (2 * n1 + 3))
            v1_req(ratio_chk < Q(1, 2), f"df_{m} tier {ymax} tail ratio >= 1/2")
            tail_hi = v1_rat(
                2 * Q(2 * n1 * v1_fact(m + n1) * (4 ** n1) * (ymax ** (2 * n1 - 1)), v1_fact(2 * n1 + 1))
            ).hi
            tier_data.append((ymax << V1_BITS, nser, tail_hi))
        N_max = tiers[-1][1]
        lip = v1_rat(Q(4 * v1_fact(m + 1), 3))
        t1_coeff = v1_rat(Q(-4 * v1_fact(m + 1), 3))
        step_num = [0, 0] + [2 * (m + n) for n in range(2, N_max + 1)]
        step_den = [1, 1] + [(n - 1) * (2 * n + 1) for n in range(2, N_max + 1)]
        asy_c = [
            (j, v1_rat(Q(((-1) ** m) * (-(2 * j + 2)) * v1_fact(2 * j), v1_fact(j - m) * (2 ** (2 * j + 1)))))
            for j in range(m, K_asy)
        ]
        poly = [Q(0)] * (2 * m) + [Q(1)]
        for _ in range(2 * K_asy):
            poly = v1_poly_deriv_exp_u2(poly)
        L1_0 = v1_exact_L1_CS(poly)
        L1_u = v1_exact_L1_CS([Q(0)] + poly)
        tables[m] = {
            "tiers": tier_data, "t1_lo": t1_coeff.lo, "t1_hi": t1_coeff.hi,
            "step_num": step_num, "step_den": step_den, "lip": lip,
            "K_asy": K_asy, "asy_c": asy_c, "L1_0": L1_0, "L1_u": L1_u,
            "pow2_2K": v1_rat(1 << (2 * K_asy)),
        }
    return tables


V1_DF_TAB = v1_build_df_tables()


def v1_eval_df_m(m, y_iv):
    tb = V1_DF_TAB[m]
    six = 6 << V1_BITS
    if y_iv.hi <= six:
        ym = (y_iv.lo + y_iv.hi) >> 1
        hy = (y_iv.hi - y_iv.lo + 1) >> 1
        y2_lo = (ym * ym) >> V1_BITS
        y2_hi = y2_lo + 1
        for ymax_d, nser, tail_hi in tb["tiers"]:
            if ym <= ymax_d:
                break
        t_lo = ((tb["t1_lo"] * ym) >> V1_BITS) - 1
        t_hi = ((tb["t1_hi"] * ym) >> V1_BITS) + 1
        s_lo = t_lo
        s_hi = t_hi
        snum = tb["step_num"]
        sden = tb["step_den"]
        for n in range(2, nser + 1):
            num = snum[n]
            den = sden[n]
            a_lo = -t_hi
            a_hi = -t_lo
            if a_lo >= 0:
                t_lo = ((a_lo * num * y2_lo) >> V1_BITS) // den
                t_hi = v1_cdiv(-((-(a_hi * num * y2_hi)) >> V1_BITS), den)
            elif a_hi <= 0:
                t_lo = ((a_lo * num * y2_hi) >> V1_BITS) // den
                t_hi = v1_cdiv(-((-(a_hi * num * y2_lo)) >> V1_BITS), den)
            else:
                t_lo = ((a_lo * num * y2_hi) >> V1_BITS) // den
                t_hi = v1_cdiv(-((-(a_hi * num * y2_hi)) >> V1_BITS), den)
            s_lo += t_lo
            s_hi += t_hi
        err = tail_hi + ((tb["lip"].hi * hy) >> V1_BITS) + 1
        return V1Iv(s_lo - err, s_hi + err)
    if y_iv.lo >= six:
        inv_y = v1_div(V1Iv(V1_ONE), y_iv)
        inv_y2 = v1_sq(inv_y)
        s = V1Iv(0, 0)
        p = v1_pow(inv_y, 2 * m + 3)
        for idx, (_, cj) in enumerate(tb["asy_c"]):
            if idx > 0:
                p = v1_mul(p, inv_y2)
            s = v1_add(s, v1_mul(cj, p))
        K = tb["K_asy"]
        rem = v1_div(
            v1_add(v1_mul(tb["L1_u"], v1_pow(inv_y, 2 * K + 1)), v1_mul(tb["L1_0"], v1_pow(inv_y, 2 * K + 2))),
            tb["pow2_2K"],
        )
        return V1Iv(s.lo - rem.hi, s.hi + rem.hi)
    return v1_hull(v1_eval_df_m(m, V1Iv(y_iv.lo, six)), v1_eval_df_m(m, V1Iv(six, y_iv.hi)))


def v1_gauss_moments_0_to_b(a_iv, b_iv):
    sa = v1_sqrt(a_iv)
    I = [None] * 10
    I[0] = v1_mul(v1_div(V1_SQRT_PI, v1_scale_int(sa, 2)), v1_erf_pos(v1_mul(sa, b_iv)))
    eb = v1_exp_neg(v1_mul(a_iv, v1_sq(b_iv)))
    two_a = v1_scale_int(a_iv, 2)
    I[1] = v1_div(v1_sub(V1Iv(V1_ONE), eb), two_a)
    bp = b_iv
    for m in range(2, 10):
        I[m] = v1_div(v1_sub(v1_scale_int(I[m - 2], m - 1), v1_mul(bp, eb)), two_a)
        bp = v1_mul(bp, b_iv)
    return I


def v1_l1_norm_d4_batch(a_list, c_list, p_list, a_exp_pow, segs):
    one = V1Iv(V1_ONE, V1_ONE)
    weights = []
    alphas = []
    for a_q, c_q in zip(a_list, c_list):
        a_iv = v1_rat(a_q)
        a2_iv = v1_sq(a_iv)
        sa = v1_sqrt(a_iv)
        denom = v1_mul(a2_iv, sa) if a_exp_pow == Q(5, 2) else v1_mul(v1_mul(a2_iv, a_iv), sa)
        weights.append(v1_div(v1_rat(c_q), denom))
        alphas.append(v1_rat(v1_qdiv(Q(1, 4), a_q)))

    def exp_jet5(al, k_iv):
        k2 = v1_sq(k_iv)
        e = v1_exp_neg(v1_mul(al, k2))
        u = v1_scale_int(v1_mul(al, k_iv), 2)
        al2 = v1_sq(al)
        u2 = v1_sq(u)
        u4 = v1_sq(u2)
        return (
            e,
            v1_mul(v1_neg(u), e),
            v1_mul(v1_sub(u2, v1_scale_int(al, 2)), e),
            v1_mul(v1_mul(v1_neg(u), v1_sub(u2, v1_scale_int(al, 6))), e),
            v1_mul(v1_add(v1_sub(u4, v1_scale_int(v1_mul(al, u2), 12)), v1_scale_int(al2, 12)), e),
            v1_mul(
                v1_mul(v1_neg(u), v1_add(v1_sub(u4, v1_scale_int(v1_mul(al, u2), 20)), v1_scale_int(al2, 60))),
                e,
            ),
        )

    def kp_jet5(p, k_iv):
        cs = []
        for r in range(6):
            if r > p:
                cs.append(V1Iv(0, 0))
            else:
                coef = 1
                for j in range(r):
                    coef *= p - j
                cs.append(v1_scale_int(v1_pow(k_iv, p - r), coef))
        return V1Jet5(tuple(cs))

    totals = {p: V1Iv(0, 0) for p in p_list}
    for k_start, k_end, n_bins in segs:
        dk_iv = v1_rat(Q(k_end - k_start, n_bins))
        hk2_iv = v1_sq(v1_div_int(dk_iv, 2))
        for j in range(n_bins):
            ka = v1_rat(Q(k_start) + Q(j * (k_end - k_start), n_bins))
            kb = v1_rat(Q(k_start) + Q((j + 1) * (k_end - k_start), n_bins))
            k_bin = V1Iv(ka.lo, kb.hi)
            km = v1_rat(Q(k_start) + Q((2 * j + 1) * (k_end - k_start), 2 * n_bins))
            Um = [V1Iv(0, 0)] * 6
            Ub = [V1Iv(0, 0)] * 6
            for w_iv, al_iv in zip(weights, alphas):
                jm = exp_jet5(al_iv, km)
                jb = exp_jet5(al_iv, k_bin)
                for r in range(6):
                    Um[r] = v1_add(Um[r], v1_mul(w_iv, jm[r]))
                    Ub[r] = v1_add(Ub[r], v1_mul(w_iv, jb[r]))
            Um2 = v1_jet_mul(V1Jet5(tuple(Um)), V1Jet5(tuple(Um)))
            Ub2 = v1_jet_mul(V1Jet5(tuple(Ub)), V1Jet5(tuple(Ub)))
            for p in p_list:
                f4_m = v1_jet_mul(kp_jet5(p, km), Um2).c[4]
                f5_b = v1_jet_mul(kp_jet5(p, k_bin), Ub2).c[5]
                inc = v1_add(v1_mul(V1Iv(v1_max_abs(f4_m)), dk_iv), v1_mul(V1Iv(v1_max_abs(f5_b)), hk2_iv))
                totals[p] = v1_add(totals[p], V1Iv(inc.hi))

    K_cut = segs[-1][1]
    v1_req(K_cut >= 1, "K_cut must be >= 1")
    K2_iv = v1_sq(v1_rat(K_cut))
    al_min = min(alphas, key=lambda x: x.lo)
    B_u = [V1Iv(0, 0)] * 5
    for w_iv, al_iv in zip(weights, alphas):
        aw = V1Iv(v1_max_abs(w_iv))
        am = V1Iv(al_iv.hi)
        am2 = v1_sq(am)
        am3 = v1_mul(am2, am)
        am4 = v1_sq(am2)
        e_half = v1_exp_neg_pt(v1_mul(v1_div_int(V1Iv(al_iv.lo), 2), K2_iv))
        Br = (
            one,
            v1_scale_int(am, 2),
            v1_add(v1_scale_int(am2, 4), v1_scale_int(am, 2)),
            v1_add(v1_scale_int(am3, 8), v1_scale_int(am2, 12)),
            v1_add(v1_add(v1_scale_int(am4, 16), v1_scale_int(am3, 48)), v1_scale_int(am2, 12)),
        )
        for r in range(5):
            B_u[r] = v1_add(B_u[r], v1_mul(v1_mul(aw, Br[r]), e_half))
    C_u2 = []
    for r in range(5):
        acc = V1Iv(0, 0)
        for j in range(r + 1):
            acc = v1_add(acc, v1_scale_int(v1_mul(B_u[j], B_u[r - j]), v1_comb(r, j)))
        C_u2.append(acc)
    beta_int = V1Iv(al_min.lo)
    out = {}
    for p in p_list:
        C_k = [v1_rat(v1_fact(p) // v1_fact(p - r)) if r <= p else V1Iv(0, 0) for r in range(5)]
        C_tot = V1Iv(0, 0)
        for r in range(5):
            C_tot = v1_add(C_tot, v1_scale_int(v1_mul(C_k[r], C_u2[4 - r]), v1_comb(4, r)))
        p_odd = (p + 4) if (((p + 4) & 1) == 1) else (p + 5)
        q_int = (p_odd - 1) >> 1
        int_tail = v1_div(v1_rat(v1_fact(q_int)), v1_scale_int(v1_pow(beta_int, q_int + 1), 2))
        out[p] = V1Iv(v1_add(totals[p], v1_mul(C_tot, int_tail)).hi)
    return out


def v1_combined_G_lip(a_list, c_list, r_pow, a_exp_pow, outer_pref_iv):
    M = len(a_list)
    s = V1Iv(0, 0)
    rfac = v1_rat(Q(v1_fact(r_pow), 2))
    for i in range(M):
        for j in range(i, M):
            mult = 1 if i == j else 2
            cc = c_list[i] * c_list[j] * mult
            if cc == 0:
                continue
            gam_q = v1_qdiv(a_list[i] * a_list[j], a_list[i] + a_list[j])
            ab = v1_rat(a_list[i] * a_list[j])
            ab2 = v1_sq(ab)
            sab = v1_sqrt(ab)
            denom = v1_mul(ab2, sab) if a_exp_pow == Q(5, 2) else v1_mul(v1_mul(ab2, ab), sab)
            term = v1_div(v1_mul(v1_mul(v1_rat(cc), rfac), v1_pow(v1_rat(4 * gam_q), r_pow + 1)), denom)
            s = v1_add(s, term)
    res = v1_mul(outer_pref_iv, s)
    v1_req(res.lo >= 0, "combined Lipschitz integral must be nonneg")
    return V1Iv(res.hi)


# 256-bit binary fixed-point intervals for high-precision oscillatory moments
class V1Im:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        v1_req(self.lo <= self.hi, "high-prec empty interval")


def v1m_rat(x):
    if isinstance(x, V1Im):
        return x
    if isinstance(x, int):
        s = x << V1_MBITS
        return V1Im(s, s)
    q = Q(x)
    ns = q.numerator << V1_MBITS
    return V1Im(ns // q.denominator, v1_cdiv(ns, q.denominator))


def v1m_add(a, b):
    return V1Im(a.lo + b.lo, a.hi + b.hi)


def v1m_sub(a, b):
    return V1Im(a.lo - b.hi, a.hi - b.lo)


def v1m_mul(a, b):
    p1 = a.lo * b.lo
    p2 = a.lo * b.hi
    p3 = a.hi * b.lo
    p4 = a.hi * b.hi
    return V1Im(min(p1, p2, p3, p4) >> V1_MBITS, -((-max(p1, p2, p3, p4)) >> V1_MBITS))


def v1m_scale_int(a, k):
    if k >= 0:
        return V1Im(a.lo * k, a.hi * k)
    return V1Im(a.hi * k, a.lo * k)


def v1m_div_int(a, k):
    v1_req(k > 0, "v1m_div_int k>0")
    return V1Im(a.lo // k, v1_cdiv(a.hi, k))


def v1m_pow(a, n):
    out = V1Im(V1_MONE, V1_MONE)
    b = a
    k = n
    while k:
        if k & 1:
            out = v1m_mul(out, b)
        b = v1m_mul(b, b)
        k >>= 1
    return out


def v1m_to_iv(a):
    sh = V1_MBITS - V1_BITS
    return V1Iv(a.lo >> sh, -((-a.hi) >> sh))


def v1m_exp_neg(x):
    v1_req(x.lo >= 0, "v1m_exp_neg requires x >= 0")

    def pt(raw):
        y = V1Im(raw, raw)
        ns = 0
        while y.hi > (V1_MONE >> 1):
            y = V1Im(y.lo >> 1, (y.hi + 1) >> 1)
            ns += 1
        term = V1Im(V1_MONE, V1_MONE)
        s = V1Im(V1_MONE, V1_MONE)
        lower = None
        for n in range(1, 83):
            term = v1m_div_int(v1m_mul(term, y), n)
            s = v1m_sub(s, term) if (n & 1) else v1m_add(s, term)
            if n == 81:
                lower = s.lo
        val = V1Im(lower, s.hi)
        v1_req(val.lo > 0, "v1m_exp_neg nonpositive")
        for _ in range(ns):
            val = v1m_mul(val, val)
        return val

    lo = pt(x.hi)
    hi = lo if x.lo == x.hi else pt(x.lo)
    return V1Im(lo.lo, hi.hi)


def v1m_dawson_series(y):
    v1_req(y.lo >= 0, "dawson series requires y >= 0")
    term = V1Im(V1_MONE, V1_MONE)
    s = V1Im(V1_MONE, V1_MONE)
    for n in range(1, 1400):
        term = v1m_div_int(v1m_scale_int(v1m_mul(term, y), 2 * n - 1), n * (2 * n + 1))
        s = v1m_add(s, term)
        if ((n + 1) << V1_MBITS) > 2 * y.hi + (10 << V1_MBITS) and term.hi <= 2:
            # Next ratio < y/(n+1) < 1/2, so tail <= term.hi
            return V1Im(s.lo, s.hi + term.hi + 2)
    raise RuntimeError("v1m_dawson_series did not converge")


V1_OSC_CACHE = {}


def v1_osc_moment(pow_k, beta_q):
    key = (pow_k, beta_q)
    if key in V1_OSC_CACHE:
        return V1_OSC_CACHE[key]
    y = v1m_rat(v1_qdiv(Q(1), beta_q))
    f = v1m_mul(v1m_mul(y, v1m_exp_neg(y)), v1m_dawson_series(y))
    moms = [(V1Im(0, 0), f), (v1m_sub(v1m_div_int(y, 2), v1m_mul(y, f)), V1Im(0, 0))]
    for n in range(1, pow_k + 2):
        r0, i0 = moms[n - 1]
        r1, i1 = moms[n]
        ny2 = v1m_div_int(v1m_scale_int(y, n), 2)
        moms.append((
            v1m_sub(v1m_mul(ny2, r0), v1m_mul(y, i1)),
            v1m_add(v1m_mul(ny2, i0), v1m_mul(y, r1)),
        ))
    N_p = v1m_div_int(v1m_scale_int(v1m_pow(y, (pow_k + 1) >> 1), v1_fact((pow_k - 1) >> 1)), 2)
    N_p2 = v1m_div_int(v1m_scale_int(v1m_pow(y, (pow_k + 3) >> 1), v1_fact((pow_k + 1) >> 1)), 2)
    ans = v1m_add(
        v1m_add(
            v1m_sub(v1m_sub(v1m_div_int(N_p, 2), v1m_div_int(moms[pow_k][0], 2)), moms[pow_k + 1][1]),
            v1m_div_int(N_p2, 2),
        ),
        v1m_div_int(moms[pow_k + 2][0], 2),
    )
    v1_req(ans.lo > 0, "osc_moment nonpositive")
    out = v1m_to_iv(ans)
    V1_OSC_CACHE[key] = out
    return out


def v1_exact_fourier_B(a_list, c_list, pow_k, a_exp_pow):
    b = []
    for a_q, c_q in zip(a_list, c_list):
        a_iv = v1_rat(a_q)
        a2_iv = v1_sq(a_iv)
        sa = v1_sqrt(a_iv)
        denom = v1_mul(a2_iv, sa) if a_exp_pow == Q(5, 2) else v1_mul(v1_mul(a2_iv, a_iv), sa)
        b.append(v1_div(v1_rat(c_q), denom))
    total = V1Iv(0, 0)
    M = len(a_list)
    for i in range(M):
        for j in range(i, M):
            mult = 1 if i == j else 2
            beta_q = v1_qdiv(a_list[i] + a_list[j], 4 * a_list[i] * a_list[j])
            total = v1_add(total, v1_scale_int(v1_mul(v1_mul(b[i], b[j]), v1_osc_moment(pow_k, beta_q)), mult))
    v1_req(total.lo > 0, "exact_fourier_B nonpositive")
    return total


def v1_certify_package(pkg):
    t0 = monotonic_ns()
    R_min = pkg["R_min"]
    a_sub = pkg["a"]
    s2_sub = pkg["s2"]
    al_th = pkg["alpha_th"]
    c1_sub = pkg["c1_sub"]
    c2_sub = pkg["c2_sub"]
    a1 = pkg["a1"]
    c1 = pkg["c1"]
    a2 = pkg["a2"]
    c2 = pkg["c2"]
    M1, M2 = len(a1), len(a2)
    v1_req(M1 >= 1 and M2 >= 1, "a1 and a2 must be nonempty")
    v1_req(len(c1) == M1 and len(c2) == M2, "length mismatch in a1/c1 or a2/c2")
    v1_req(all(a1[i] > 0 for i in range(M1)) and all(a1[i] < a1[i + 1] for i in range(M1 - 1)), "a1 strictly increasing > 0")
    v1_req(all(v > 0 for v in a2) and all(v > 0 for v in c2), "a2 and c2 must be strictly positive")

    one = V1Iv(V1_ONE, V1_ONE)
    if c2_sub > 0:
        v1_req(s2_sub > 0, "s2 > 0 required when c2_sub > 0")
        s2_iv = v1_rat(s2_sub)
        s2_over_pi = v1_div(s2_iv, V1_PI)
        s2_pi_32 = v1_mul(s2_over_pi, v1_sqrt(s2_over_pi))
        r_in_iv = v1_mul(v1_rat(c2_sub * (a_sub ** 4) * s2_sub), s2_pi_32)
        r_out_iv = v1_div(v1_mul(v1_mul(v1_rat(c2_sub * 4), v1_sq(V1_E_INV)), v1_sqrt(s2_iv)), v1_mul(V1_PI, V1_SQRT_PI))
        phi_in_lo = min(v1_sub(v1_sub(one, v1_rat(c1_sub)), r_in_iv).lo, v1_sub(one, r_out_iv).lo)
        phi_mid_lo = v1_sub(one, r_out_iv).lo
    else:
        s2_iv = None
        s2_pi_32 = None
        phi_in_lo = v1_sub(one, v1_rat(c1_sub)).lo
        phi_mid_lo = V1_ONE
    v1_req(phi_in_lo > 0 and phi_mid_lo > 0, "phi_min must be strictly positive")

    # 3.1 Monotonicity P_mon(u) > 0 for all u >= 0
    lead_mon = c1[0] * a1[0]
    v1_req(lead_mon > 0, "c1[0]*a1[0] must be > 0")
    lead_iv = v1_rat(lead_mon)
    da1 = [a1[j] - a1[0] for j in range(M1)]
    ca1 = [c1[j] * a1[j] for j in range(M1)]
    da1_iv = [v1_rat(d) for d in da1]
    ca1_iv = [v1_rat(v) for v in ca1]
    neg_ca1_da1_iv = [v1_rat(-ca1[j] * da1[j]) for j in range(M1)]

    U_mon = 10
    while True:
        neg_sum = V1Iv(0, 0)
        for j in range(1, M1):
            if ca1[j] < 0:
                neg_sum = v1_add(neg_sum, v1_mul(v1_rat(-ca1[j]), v1_exp_neg_pt(v1_rat(da1[j] * U_mon))))
        if neg_sum.hi < (lead_iv.lo >> 1):
            break
        U_mon *= 2
        v1_req(U_mon <= 10000, "U_mon search failed")

    stack_m = [(0, U_mon << V1_BITS, 0)]
    bins_mon = 0
    min_Pmon = None
    while stack_m:
        ua, ub, dp = stack_m.pop()
        u_iv = V1Iv(ua, ub)
        um = V1Iv((ua + ub) >> 1)
        hu = V1Iv((ub - ua + 1) >> 1)
        val_m = lead_iv
        dval = V1Iv(0, 0)
        for j in range(1, M1):
            val_m = v1_add(val_m, v1_mul(ca1_iv[j], v1_exp_neg_pt(v1_mul(da1_iv[j], um))))
            dval = v1_add(dval, v1_mul(neg_ca1_da1_iv[j], v1_exp_neg(v1_mul(da1_iv[j], u_iv))))
        rad = v1_mul(V1Iv(v1_max_abs(dval)), hu).hi
        val = V1Iv(val_m.lo - rad, val_m.hi + rad)
        if val.lo > 0:
            bins_mon += 1
            min_Pmon = val.lo if min_Pmon is None else min(min_Pmon, val.lo)
        else:
            v1_req(dp < 26, f"P_mon failed on [{v1_fmt(ua)}, {v1_fmt(ub)}]")
            mid = (ua + ub) >> 1
            stack_m.append((mid, ub, dp + 1))
            stack_m.append((ua, mid, dp + 1))

    # 3.2 Exact ball integrals m00 and ex_ball_k2
    def ball_int_poly_exp(a_q, poly_x, b_q):
        I = v1_gauss_moments_0_to_b(v1_rat(a_q), v1_rat(b_q))
        a_iv = v1_rat(a_q)
        ans = V1Iv(0, 0)
        q94 = v1_rat(Q(9, 4))
        q316 = v1_rat(Q(3, 16))
        for p, coeff in enumerate(poly_x):
            if coeff == 0:
                continue
            term = v1_add(v1_sub(v1_scale_int(I[2 * p + 2], 3), v1_mul(q94, I[2 * p + 3])), v1_mul(q316, I[2 * p + 5]))
            ans = v1_add(ans, v1_mul(v1_mul(v1_rat(coeff), v1_pow(a_iv, p)), term))
        return ans

    q16_9 = v1_rat(Q(16, 9))
    a1_dot_c1 = V1Iv(0, 0)
    for a_q, c_q in zip(a1, c1):
        a1_dot_c1 = v1_add(a1_dot_c1, v1_mul(v1_rat(c_q), v1_mul(q16_9, ball_int_poly_exp(a_q, [Q(1), Q(-2)], Q(2)))))

    a2_dot_c2 = V1Iv(0, 0)
    q94 = v1_rat(Q(9, 4))
    q316 = v1_rat(Q(3, 16))
    for a_q, c_q in zip(a2, c2):
        if 8 * a_q <= 1:
            val = v1_mul(q16_9, ball_int_poly_exp(a_q, [Q(1), Q(-8, 3), Q(4, 3)], Q(2)))
        else:
            s_sw = v1_sqrt(v1_div(one, v1_rat(2 * a_q)))
            I_sw = v1_gauss_moments_0_to_b(v1_rat(a_q), s_sw)
            I_2 = v1_gauss_moments_0_to_b(v1_rat(a_q), v1_rat(2))
            a_iv = v1_rat(a_q)

            def piece(I_arr, poly_x):
                res = V1Iv(0, 0)
                for p, coeff in enumerate(poly_x):
                    term = v1_add(v1_sub(v1_scale_int(I_arr[2 * p + 2], 3), v1_mul(q94, I_arr[2 * p + 3])), v1_mul(q316, I_arr[2 * p + 5]))
                    res = v1_add(res, v1_mul(v1_mul(v1_rat(coeff), v1_pow(a_iv, p)), term))
                return res

            val = v1_mul(
                q16_9,
                v1_add(
                    piece(I_sw, [Q(1), Q(-8, 3), Q(4, 3)]),
                    piece([v1_sub(I_2[m], I_sw[m]) for m in range(10)], [Q(1, 2), Q(-2, 3), Q(-2, 3)]),
                ),
            )
        a2_dot_c2 = v1_add(a2_dot_c2, v1_mul(v1_rat(c_q), val))

    c1B1c1 = v1_mul(V1_TWO_PI, v1_exact_fourier_B(a1, c1, 1, Q(5, 2)))
    c2B2c2 = v1_mul(v1_div_int(V1_PI, 12), v1_exact_fourier_B(a2, c2, 5, Q(7, 2)))
    eight_pi_5 = v1_div_int(v1_scale_int(V1_PI, 8), 5)
    four_pi_7 = v1_div_int(v1_scale_int(V1_PI, 4), 7)
    Delta1 = v1_mul(eight_pi_5, v1_sub(v1_scale_int(a1_dot_c1, 2), c1B1c1))
    Delta2 = v1_mul(four_pi_7, v1_sub(v1_scale_int(a2_dot_c2, 2), c2B2c2))
    m00 = v1_sub(v1_sub(v1_div(v1_rat(16), v1_scale_int(V1_PI, 3)), Delta1), Delta2)

    c1B1k2 = v1_mul(V1_TWO_PI, v1_exact_fourier_B(a1, c1, 3, Q(5, 2)))
    c2B2k2 = v1_mul(v1_div_int(V1_PI, 12), v1_exact_fourier_B(a2, c2, 7, Q(7, 2)))
    ex_ball_k2 = v1_add(v1_mul(eight_pi_5, c1B1k2), v1_mul(four_pi_7, c2B2k2))

    # 3.3 Exact derivative norms n2 and hess2 (adaptive refinement on high-curvature bins)
    U_n = 260
    v1_req(min(a1) * U_n > 6, "U_n tail monotonicity")
    a1_iv = [v1_rat(a_q) for a_q in a1]

    def eval_gk_iv(k, u_iv):
        s = V1Iv(0, 0)
        c2k1 = v1_rat(2 * k + 1)
        for idx in range(M1):
            au = v1_mul(a1_iv[idx], u_iv)
            coef = v1_rat(c1[idx] * ((-a1[idx]) ** k))
            s = v1_add(s, v1_mul(v1_mul(coef, v1_sub(c2k1, v1_scale_int(au, 2))), v1_exp_neg(au)))
        return s

    u_nodes = [Q(0)]
    for j in range(1, 65):
        u_nodes.append(Q(j ** 3, 64 ** 3) * Q(1, 2))
    for j in range(1, 49):
        u_nodes.append(Q(1, 2) + Q(j ** 2, 48 ** 2) * Q(9, 2))
    for j in range(1, 33):
        u_nodes.append(Q(5, 1) + Q(j ** 2, 32 ** 2) * (Q(U_n) - Q(5, 1)))

    # First pass: compute exact point lower bound on true sup n2 at midpoints
    n2_pt_lo = 0
    stack_n2 = []
    for i in range(len(u_nodes) - 1):
        ua_i = v1_rat(u_nodes[i]).lo
        ub_i = v1_rat(u_nodes[i + 1]).hi
        stack_n2.append((ua_i, ub_i, 0))
        um = V1Iv((ua_i + ub_i) >> 1)
        g1_m = eval_gk_iv(1, um)
        rad_m = v1_add(v1_scale_int(g1_m, 2), v1_scale_int(v1_mul(um, eval_gk_iv(2, um)), 4))
        n2_pt_lo = max(n2_pt_lo, v1_abs(v1_scale_int(g1_m, 2)).lo, v1_abs(rad_m).lo)
    n2_thresh = n2_pt_lo + (n2_pt_lo >> 5) + (V1_ONE >> 10)

    n2_hi = 0
    while stack_n2:
        ua_i, ub_i, dp = stack_n2.pop()
        u_iv = V1Iv(ua_i, ub_i)
        um = V1Iv((ua_i + ub_i) >> 1)
        hu = V1Iv((ub_i - ua_i + 1) >> 1)
        g1_m = eval_gk_iv(1, um)
        g2_iv = eval_gk_iv(2, u_iv)
        rad1 = v1_mul(V1Iv(v1_max_abs(g2_iv)), hu).hi
        g1 = V1Iv(g1_m.lo - rad1, g1_m.hi + rad1)
        g3_iv = eval_gk_iv(3, u_iv)
        rad_m = v1_add(v1_scale_int(g1_m, 2), v1_scale_int(v1_mul(um, eval_gk_iv(2, um)), 4))
        rad_d = v1_mul(V1Iv(v1_max_abs(v1_add(v1_scale_int(g2_iv, 6), v1_scale_int(v1_mul(u_iv, g3_iv), 4)))), hu)
        rad_iv = V1Iv(rad_m.lo - rad_d.hi, rad_m.hi + rad_d.hi)
        bin_hi = max(v1_max_abs(v1_scale_int(g1, 2)), v1_max_abs(rad_iv))
        if bin_hi <= n2_thresh or dp >= 8:
            if bin_hi > n2_hi:
                n2_hi = bin_hi
        else:
            mid_i = (ua_i + ub_i) >> 1
            stack_n2.append((mid_i, ub_i, dp + 1))
            stack_n2.append((ua_i, mid_i, dp + 1))

    U_n_iv = v1_rat(U_n)
    t_n2 = V1Iv(0, 0)
    for a_q, c_q in zip(a1, c1):
        a_iv = v1_rat(a_q)
        ac = v1_rat(abs(c_q))
        eU = v1_exp_neg_pt(v1_mul(a_iv, U_n_iv))
        au = v1_mul(a_iv, U_n_iv)
        g1_t = v1_mul(v1_mul(v1_mul(ac, a_iv), v1_add(v1_rat(3), v1_scale_int(au, 2))), eU)
        g2_t = v1_mul(v1_mul(v1_mul(ac, v1_sq(a_iv)), v1_add(v1_rat(5), v1_scale_int(au, 2))), eU)
        t_n2 = v1_add(t_n2, v1_add(v1_scale_int(g1_t, 2), v1_scale_int(v1_mul(U_n_iv, g2_t), 4)))
    n2_iv = V1Iv(max(n2_hi, t_n2.hi))
    hess2_iv = v1_rat(sum(c_q * Q(22, 3) * a_q for a_q, c_q in zip(a2, c2)))

    # 3.4 Exact Riesz admissibility K_R'(s) < 0 on ALL s in (0, inf) for ALL R >= R_min
    s_in_iv = v1_rat(v1_qdiv(a_sub, R_min))
    R_min_iv = v1_rat(R_min)
    if c2_sub > 0:
        s_pk_iv = v1_div(v1_sqrt(v1_rat(v1_qdiv(Q(2), s2_sub))), R_min_iv)
        v1_req(s_in_iv.hi < s_pk_iv.lo, "require a^2 * s2 < 2 so s_in < s_pk")
    else:
        s_pk_iv = None

    def phi_min_lower_on(s_iv):
        if c2_sub > 0 and s_iv.lo > s_pk_iv.hi:
            rs = v1_mul(R_min_iv, V1Iv(s_iv.lo))
            x = v1_mul(s2_iv, v1_sq(rs))
            v1_req(x.lo > (2 << V1_BITS), "x must exceed 2 past s_pk")
            eps_hi = v1_mul(v1_mul(v1_mul(v1_mul(v1_rat(c2_sub), v1_pow(rs, 4)), s2_iv), s2_pi_32), v1_exp_neg_pt(x)).hi
            return V1Iv(max(0, V1_ONE - eps_hi))
        if s_iv.lo > s_in_iv.hi:
            return V1Iv(phi_mid_lo)
        return V1Iv(phi_in_lo)

    k2_fac_q = v1_qdiv(al_th, R_min * R_min)
    k2_fac_iv = v1_rat(k2_fac_q)
    pairs1 = []
    for i in range(M1):
        for j in range(i, M1):
            mult = 1 if i == j else 2
            cc = c1[i] * c1[j] * mult
            if cc == 0:
                continue
            gam_q = v1_qdiv(a1[i] * a1[j], a1[i] + a1[j])
            gam_iv = v1_rat(gam_q)
            sg = v1_sqrt(gam_iv)
            ab = v1_rat(a1[i] * a1[j])
            denom = v1_mul(v1_sq(ab), v1_sqrt(ab))
            pref1 = v1_mul(
                eight_pi_5,
                v1_mul(v1_div(v1_mul(v1_scale_int(V1_PI, 16), v1_mul(v1_pow(gam_iv, 4), sg)), denom), v1_rat(cc)),
            )
            pref1_k2 = v1_mul(v1_scale_int(gam_iv, 4), v1_mul(k2_fac_iv, pref1))
            pairs1.append((sg, pref1, pref1_k2))

    pairs2 = []
    for i in range(M2):
        for j in range(i, M2):
            mult = 1 if i == j else 2
            cc = c2[i] * c2[j] * mult
            if cc == 0:
                continue
            gam_q = v1_qdiv(a2[i] * a2[j], a2[i] + a2[j])
            gam_iv = v1_rat(gam_q)
            sg = v1_sqrt(gam_iv)
            ab = v1_rat(a2[i] * a2[j])
            denom = v1_scale_int(v1_mul(v1_mul(v1_sq(ab), ab), v1_sqrt(ab)), 3)
            pref2 = v1_mul(
                four_pi_7,
                v1_mul(v1_div(v1_mul(v1_scale_int(V1_PI, 32), v1_mul(v1_pow(gam_iv, 6), sg)), denom), v1_rat(cc)),
            )
            pref2_k2 = v1_mul(v1_scale_int(gam_iv, 4), v1_mul(k2_fac_iv, pref2))
            pairs2.append((sg, pref2, pref2_k2))

    pi2 = v1_sq(V1_PI)
    L_G1 = v1_combined_G_lip(a1, c1, 4, Q(5, 2), v1_div_int(pi2, 15))
    L_G2 = v1_combined_G_lip(a2, c2, 6, Q(7, 2), v1_div_int(pi2, 1008))
    L_G_inf = v1_add(L_G1, L_G2)
    L_G1k2 = v1_mul(k2_fac_iv, v1_combined_G_lip(a1, c1, 5, Q(5, 2), v1_div_int(pi2, 15)))
    L_G2k2 = v1_mul(k2_fac_iv, v1_combined_G_lip(a2, c2, 7, Q(7, 2), v1_div_int(pi2, 1008)))
    L_G_min = v1_add(L_G_inf, v1_add(L_G1k2, L_G2k2))

    # 3.4a Small-s check on (0, s0]
    s0_q = Q(1, 50)
    s0_iv = v1_rat(s0_q)
    C_lin = L_G_min
    sixteen_pi_5 = v1_div_int(v1_scale_int(V1_PI, 16), 5)
    eight_pi_7 = v1_div_int(v1_scale_int(V1_PI, 8), 7)
    for a_q, c_q in zip(a1, c1):
        C_lin = v1_add(C_lin, v1_mul(sixteen_pi_5, v1_rat(abs(c_q) * (6 * a_q + 4 * a_q * a_q * s0_q * s0_q))))
    for a_q, c_q in zip(a2, c2):
        x0 = a_q * s0_q * s0_q
        C_lin = v1_add(C_lin, v1_mul(eight_pi_7, v1_rat(c_q * 2 * a_q * (Q(11, 3) + Q(16, 3) * x0 + Q(4, 3) * x0 * x0))))
    eight_over_3pi = v1_div(v1_rat(8), v1_scale_int(V1_PI, 3))
    base_small_lo = v1_mul(eight_over_3pi, V1Iv(phi_in_lo))
    v1_req(v1_mul(C_lin, v1_pow(s0_iv, 4)).hi < base_small_lo.lo, "Riesz small-s failed")

    # 3.4b Large-s 4-IBP tail check on [S_tail, inf)
    S_tail_q = Q(50, 1)
    S_tail_iv = v1_rat(S_tail_q)
    if c2_sub > 0:
        v1_req(S_tail_iv.lo > s_pk_iv.hi, "S_tail must exceed s_pk")
    base_tail_lo = v1_mul(eight_over_3pi, phi_min_lower_on(V1Iv(S_tail_iv.lo, S_tail_iv.lo)))

    segs_t1 = [(0, 1, 240), (1, 3, 140), (3, 10, 100), (10, 26, 60), (26, 68, 40)]
    segs_t2 = [(0, 2, 180), (2, 10, 60)]
    pf1 = v1_div_int(pi2, 5)
    pf2 = v1_div_int(pi2, 336)
    l1_1 = v1_l1_norm_d4_batch(a1, c1, [6, 7, 8, 9, 10], Q(5, 2), segs_t1)
    l1_2 = v1_l1_norm_d4_batch(a2, c2, [10, 11, 12, 13, 14], Q(7, 2), segs_t2)
    C_t2_inf = v1_add(v1_mul(pf1, l1_1[8]), v1_mul(pf2, l1_2[12]))
    C_t1_inf = v1_add(v1_mul(pf1, l1_1[7]), v1_mul(pf2, l1_2[11]))
    C_t0_inf = v1_add(v1_mul(pf1, l1_1[6]), v1_mul(pf2, l1_2[10]))
    C_t2 = v1_add(C_t2_inf, v1_mul(k2_fac_iv, v1_add(v1_mul(pf1, l1_1[10]), v1_mul(pf2, l1_2[14]))))
    C_t1 = v1_add(C_t1_inf, v1_mul(k2_fac_iv, v1_add(v1_mul(pf1, l1_1[9]), v1_mul(pf2, l1_2[13]))))
    C_t0 = v1_add(C_t0_inf, v1_mul(k2_fac_iv, v1_add(v1_mul(pf1, l1_1[8]), v1_mul(pf2, l1_2[12]))))
    tail_v = v1_add(v1_div(C_t1, v1_sq(S_tail_iv)), v1_div(C_t0, v1_pow(S_tail_iv, 3)))
    for a_q, c_q in zip(a1, c1):
        v1_req(a_q * S_tail_q * S_tail_q > 3, "S_tail h1 monotonicity")
        if c_q < 0:
            a_iv = v1_rat(a_q)
            eS = v1_exp_neg_pt(v1_mul(a_iv, v1_sq(S_tail_iv)))
            tail_v = v1_add(
                tail_v,
                v1_mul(
                    v1_mul(sixteen_pi_5, v1_rat(-c_q)),
                    v1_mul(v1_scale_int(v1_mul(v1_sq(a_iv), v1_pow(S_tail_iv, 6)), 4), eS),
                ),
            )
    for a_q in a2:
        v1_req(a_q * S_tail_q * S_tail_q >= 2, "S_tail h2 positivity")
    v1_req(tail_v.hi < base_tail_lo.lo, f"Riesz 4-IBP tail failed: {v1_fmt(tail_v.hi)} >= {v1_fmt(base_tail_lo.lo)}")

    # 3.4c Adaptive bisection on [s0, S_tail]
    breaks = [s0_iv.lo, S_tail_iv.hi]
    pts_check = [s_in_iv] + ([s_pk_iv] if s_pk_iv is not None else [])
    for pt in pts_check:
        if s0_iv.lo < pt.lo and pt.hi < S_tail_iv.hi:
            breaks.extend((pt.lo, pt.hi))
    for a_q in a2:
        sw = v1_sqrt(v1_div(one, v1_rat(2 * a_q)))
        if s0_iv.lo < sw.lo and sw.hi < S_tail_iv.hi:
            breaks.extend((sw.lo, sw.hi))
    for lm in (Q(1, 20), Q(1, 5), Q(1, 2), Q(1, 1), Q(2, 1), Q(4, 1), Q(7, 1), Q(10, 1), Q(15, 1), Q(22, 1), Q(32, 1)):
        lv = v1_rat(lm).lo
        if s0_iv.lo < lv < S_tail_iv.hi:
            breaks.append(lv)
    breaks = sorted(set(breaks))

    c1_iv = [v1_rat(v) for v in c1]
    a2_iv = [v1_rat(v) for v in a2]
    c2_iv = [v1_rat(v) for v in c2]
    qm11_3 = v1_rat(Q(-11, 3))
    q16_3 = v1_rat(Q(16, 3))
    q4_3 = v1_rat(Q(4, 3))
    qm7_6 = v1_rat(Q(-7, 6))
    q2_3 = v1_rat(Q(2, 3))

    def eval_riesz_margin(s_iv):
        s2_v = v1_sq(s_iv)
        s3_v = v1_mul(s2_v, s_iv)
        base = v1_mul(eight_over_3pi, phi_min_lower_on(s_iv))
        sm = V1Iv((s_iv.lo + s_iv.hi) >> 1)
        hs = V1Iv((s_iv.hi - s_iv.lo + 1) >> 1)
        sm2 = v1_sq(sm)
        h1_m = V1Iv(0, 0)
        h1_d = V1Iv(0, 0)
        for idx in range(M1):
            xm = v1_mul(a1_iv[idx], sm2)
            poly_m = v1_add(v1_scale_int(xm, -6), v1_scale_int(v1_sq(xm), 4))
            h1_m = v1_add(h1_m, v1_mul(v1_mul(c1_iv[idx], poly_m), v1_exp_neg_pt(xm)))
            x = v1_mul(a1_iv[idx], s2_v)
            x2 = v1_sq(x)
            poly_d = v1_sub(v1_add(v1_scale_int(x, -24), v1_scale_int(x2, 36)), v1_scale_int(v1_mul(x2, x), 8))
            h1_d = v1_add(h1_d, v1_mul(v1_mul(c1_iv[idx], poly_d), v1_exp_neg(x)))
        h1_val_m = v1_mul(sm2, h1_m)
        h1_rad = v1_mul(V1Iv(v1_max_abs(v1_mul(s_iv, h1_d))), hs).hi
        h1_contrib = v1_mul(sixteen_pi_5, V1Iv(h1_val_m.lo - h1_rad, h1_val_m.hi + h1_rad))

        h2_term = V1Iv(0, 0)
        half_one = V1_ONE >> 1
        for idx in range(M2):
            x = v1_mul(a2_iv[idx], s2_v)
            e = v1_exp_neg(x)
            x2 = v1_sq(x)
            if x.hi <= half_one:
                dh = v1_mul(v1_sub(v1_add(qm11_3, v1_mul(q16_3, x)), v1_mul(q4_3, x2)), e)
            elif x.lo >= half_one:
                dh = v1_mul(v1_add(v1_sub(qm7_6, v1_mul(q2_3, x)), v1_mul(q2_3, x2)), e)
            else:
                dh1 = v1_mul(v1_sub(v1_add(qm11_3, v1_mul(q16_3, x)), v1_mul(q4_3, x2)), e)
                dh2 = v1_mul(v1_add(v1_sub(qm7_6, v1_mul(q2_3, x)), v1_mul(q2_3, x2)), e)
                dh = v1_hull(dh1, dh2)
            h2_term = v1_add(h2_term, v1_mul(c2_iv[idx], v1_mul(v1_scale_int(x, 2), dh)))
        h2_contrib = v1_mul(eight_pi_7, v1_mul(s2_v, h2_term))

        g_inf_m = V1Iv(0, 0)
        g_k2_m = V1Iv(0, 0)
        for sg, p1, p1k2 in pairs1:
            ym = v1_mul(sg, sm)
            g_inf_m = v1_add(g_inf_m, v1_mul(p1, v1_eval_df_m(3, ym)))
            g_k2_m = v1_add(g_k2_m, v1_mul(p1k2, v1_eval_df_m(4, ym)))
        for sg, p2, p2k2 in pairs2:
            ym = v1_mul(sg, sm)
            g_inf_m = v1_add(g_inf_m, v1_mul(p2, v1_eval_df_m(5, ym)))
            g_k2_m = v1_add(g_k2_m, v1_mul(p2k2, v1_eval_df_m(6, ym)))

        if s_iv.lo >= (3 << V1_BITS):
            sl = V1Iv(s_iv.lo)
            sl5 = v1_pow(sl, 5)
            sl6 = v1_mul(sl5, sl)
            sl7 = v1_mul(sl6, sl)
            loc_inf = v1_add(v1_add(v1_div(C_t2_inf, sl5), v1_div(v1_scale_int(C_t1_inf, 2), sl6)), v1_div(v1_scale_int(C_t0_inf, 2), sl7)).hi
            loc_min = v1_add(v1_add(v1_div(C_t2, sl5), v1_div(v1_scale_int(C_t1, 2), sl6)), v1_div(v1_scale_int(C_t0, 2), sl7)).hi
            L_use_inf = V1Iv(min(L_G_inf.hi, loc_inf))
            L_use_min = V1Iv(min(L_G_min.hi, loc_min))
        else:
            L_use_inf = L_G_inf
            L_use_min = L_G_min
        rad_inf = v1_mul(L_use_inf, hs).hi
        g_inf_iv = V1Iv(g_inf_m.lo - rad_inf, g_inf_m.hi + rad_inf)
        base_h = v1_add(base, v1_add(h1_contrib, h2_contrib))
        m_inf = v1_sub(base_h, v1_mul(s3_v, g_inf_iv))
        rad_min = v1_mul(L_use_min, hs).hi
        g_min_m = v1_add(g_inf_m, g_k2_m)
        g_min_iv = V1Iv(g_min_m.lo - rad_min, g_min_m.hi + rad_min)
        m_min = v1_sub(base_h, v1_mul(s3_v, g_min_iv))
        return m_inf.lo, m_min.lo

    stack_r = [(breaks[i], breaks[i + 1], 0) for i in range(len(breaks) - 1) if breaks[i] < breaks[i + 1]]
    bins_r = 0
    min_r_inf = None
    min_r_min = None
    while stack_r:
        sa, sb, dp = stack_r.pop()
        mi, mm = eval_riesz_margin(V1Iv(sa, sb))
        if mi > 0 and mm > 0:
            bins_r += 1
            min_r_inf = mi if min_r_inf is None else min(min_r_inf, mi)
            min_r_min = mm if min_r_min is None else min(min_r_min, mm)
        else:
            v1_req(dp < 22, f"Riesz admissibility failed on [{v1_fmt(sa, 5)}, {v1_fmt(sb, 5)}]")
            sm = (sa + sb) >> 1
            stack_r.append((sm, sb, dp + 1))
            stack_r.append((sa, sm, dp + 1))

    print(
        f"[V1 Module 3] Virial + Riesz PASS ({v1_sec(monotonic_ns() - t0)}): "
        f"m00<={v1_fmt_hi(m00.hi, 6)}, n2<={v1_fmt_hi(n2_iv.hi, 5)}, ex_k2<={v1_fmt_hi(ex_ball_k2.hi, 5)}, "
        f"Pmon_bins={bins_mon}, Riesz_bins={bins_r}, min_r>={v1_fmt(min_r_min, 5)}",
        flush=True,
    )
    return {
        "m00": m00, "ex_ball_k2": ex_ball_k2, "n2": n2_iv, "hess2": hess2_iv,
        "bins_mon": bins_mon, "bins_riesz": bins_r, "min_r_min": min_r_min,
    }


# ============================================================================
# MODULE 4: UNIFORM BOUND CERTIFICATION FOR ALL KNOTS AND FINITE LINKS
# ============================================================================
def v1_certify_uniform(pkg, fm_res, pkg_res, target_q, R_cut3_q):
    t0 = monotonic_ns()
    Ms = v1_rat(pkg["Ms"])
    a = v1_rat(pkg["a"])
    al = v1_rat(pkg["alpha_th"])
    c1 = v1_rat(pkg["c1_sub"])
    c2_q = pkg["c2_sub"]
    c2 = v1_rat(c2_q)

    v1_req(pkg["R_min"] * 2 >= pkg["a"], "flat-top radius a must satisfy a <= 2*R_min")
    v1_req(pkg["R_cut3"] > pkg["R_min"], "R_cut3 must exceed R_min")
    v1_req(v1_sub(v1_scale_int(V1_PI, 3), v1_pow(v1_rat(pkg["R_min"]), 3)).lo > 0, "R_4pi must exceed R_min")
    v1_req(target_q > 0, "target must be > 0")

    M = V1Iv(pkg_res["m00"].hi)
    H = v1_div_int(v1_scale_int(v1_mul(v1_mul(V1_PI, a), c1), 8), 3)
    pi2 = v1_sq(V1_PI)
    B_inf = v1_mul(v1_div(v1_rat(4), v1_scale_int(pi2, 3)), v1_sub(v1_sub(Ms, H), c2))
    v1_req(B_inf.lo >= 0, "B_inf must be nonnegative")
    b = v1_mul(v1_rat(Q(4, 3)), B_inf)

    pref16 = v1_div(v1_rat(Q(16, 9)), pi2)
    bdry_in = v1_mul(H, v1_div_int(v1_scale_int(a, 9), 32))
    if c2_q > 0:
        s2 = v1_rat(pkg["s2"])
        bdry_in = v1_add(bdry_in, v1_mul(c2, v1_div(v1_rat(3), v1_scale_int(v1_sqrt(v1_mul(V1_PI, s2)), 2))))
        e_coeff = v1_mul(pref16, v1_div(c2, v1_scale_int(v1_mul(v1_mul(V1_SQRT_PI, s2), v1_sqrt(s2)), 4)))
        decay = v1_scale_int(s2, 4)
    else:
        e_coeff = V1Iv(0, 0)
        decay = V1Iv(0, 0)
    D_bdry = v1_mul(pref16, bdry_in)
    E1 = v1_mul(v1_mul(v1_div_int(v1_scale_int(V1_PI, 16), 5), v1_rat(Q(2, 9))), pkg_res["n2"])
    E2 = v1_mul(v1_mul(v1_div_int(v1_scale_int(V1_PI, 8), 7), v1_rat(Q(2, 9))), pkg_res["hess2"])
    ex = v1_mul(al, V1Iv(pkg_res["ex_ball_k2"].hi))
    t_coeff = v1_add(v1_add(D_bdry, E1), v1_add(E2, ex))
    d_coeff = v1_add(
        v1_add(
            v1_mul(v1_scale_int(V1_PI, 4), fm_res["c_fm_lo"]),
            v1_mul(pref16, v1_div_int(v1_mul(H, v1_pow(a, 3)), 128)),
        ),
        e_coeff,
    )

    # 4.1 Short-radius exclusion C >= 3 => R > R_cut3
    r_lo = v1_rat(pkg["R_min"])
    r_hi = v1_rat(R_cut3_q)
    short_G_hi = v1_sub(
        v1_add(v1_add(v1_mul(M, v1_pow(r_hi, 4)), v1_mul(b, v1_pow(r_hi, 3))), v1_mul(t_coeff, v1_sq(r_hi))),
        d_coeff,
    )
    if c2_q > 0:
        short_G_hi = v1_add(short_G_hi, v1_mul(e_coeff, v1_exp_neg(v1_mul(decay, v1_sq(r_lo)))))
    v1_req(v1_sub(v1_scale_int(V1_PI, 12), short_G_hi).lo > 0, f"short-radius exclusion failed: {v1_fmt(short_G_hi.hi, 4)}")

    # 4.2 C = 2 Hopf-link check: (4*pi)^4 > target^4 * 8
    c4_u = v1_pow(v1_rat(target_q), 4)
    v1_req(v1_sub(v1_pow(v1_scale_int(V1_PI, 4), 4), v1_scale_int(c4_u, 8)).lo > 0, "C=2 Hopf-link check failed")

    # 4.3 Entire half-line R >= R_cut3 via y = 1/R in (0, 1/R_cut3]
    rhs_lead = v1_mul(v1_pow(v1_scale_int(V1_PI, 4), 3), v1_pow(v1_rat(Q(4, 3)), 4))
    y_max_q = v1_qdiv(Q(1), R_cut3_q)
    stack_u = [(Q(0), y_max_q, 0)]
    bins_u = 0
    max_G_hi = 0
    while stack_u:
        a_q, b_q, dp = stack_u.pop()
        mid_q = v1_qdiv(a_q + b_q, 2)
        rad_iv = v1_rat(v1_qdiv(b_q - a_q, 2))
        y_bin = V1Iv(v1_rat(a_q).lo, v1_rat(b_q).hi)
        xm = v1_rat(mid_q)
        P_m = v1_sub(v1_add(v1_add(M, v1_mul(b, xm)), v1_mul(t_coeff, v1_sq(xm))), v1_mul(d_coeff, v1_pow(xm, 4)))
        Pp_m = v1_sub(v1_add(b, v1_scale_int(v1_mul(t_coeff, xm), 2)), v1_scale_int(v1_mul(d_coeff, v1_pow(xm, 3)), 4))
        Ppp = v1_sub(v1_scale_int(t_coeff, 2), v1_scale_int(v1_mul(d_coeff, v1_sq(y_bin)), 12))
        upper = v1_add(
            v1_add(P_m, v1_mul(V1Iv(v1_max_abs(Pp_m)), rad_iv)),
            v1_div_int(v1_mul(V1Iv(v1_max_abs(Ppp)), v1_sq(rad_iv)), 2),
        )
        if c2_q > 0:
            b_iv = v1_rat(b_q)
            upper = v1_add(upper, v1_mul(v1_mul(e_coeff, v1_pow(b_iv, 4)), v1_exp_neg(v1_div(decay, v1_sq(b_iv)))))
        if v1_sub(rhs_lead, v1_mul(c4_u, v1_pow(upper, 3))).lo > 0:
            bins_u += 1
            if upper.hi > max_G_hi:
                max_G_hi = upper.hi
        else:
            v1_req(dp < 28, f"Uniform y-bisection failed on [{a_q}, {b_q}]")
            stack_u.append((mid_q, b_q, dp + 1))
            stack_u.append((a_q, mid_q, dp + 1))

    ratio_pow4_lo = v1_div(rhs_lead, v1_pow(V1Iv(max_G_hi), 3)).lo
    min_ratio_lo = v1_sqrt(v1_sqrt(V1Iv(ratio_pow4_lo))).lo
    print(
        f"[V1 Module 4] Uniform Theorem PASS ({v1_sec(monotonic_ns() - t0)}): "
        f"Rop(K) >= ({target_q}) C(K)^(3/4), bins=1+{bins_u}, "
        f"certified min_ratio >= {v1_fmt(min_ratio_lo, 6)}",
        flush=True,
    )
    return {
        "bins": bins_u, "min_ratio_lo": min_ratio_lo, "short_G_hi": short_G_hi.hi,
        "M_hi": M.hi, "b_hi": b.hi, "t_hi": t_coeff.hi, "d_lo": d_coeff.lo,
    }


def v1_reject_float(s):
    raise RuntimeError(f"float token forbidden in certificate JSON: {s}")


def v1_reject_const(s):
    raise RuntimeError(f"non-finite constant forbidden in certificate JSON: {s}")


def v1_pair_to_q(pair, name):
    v1_req(isinstance(pair, list) and len(pair) == 2, f"{name}: expected [num, den]")
    n, d = pair
    v1_req(type(n) is int and type(d) is int and d > 0, f"{name}: exact int num and positive int den required")
    return Q(n, d)


def v1_load_cert(path):
    raw = json.loads(
        Path(path).read_text(encoding="utf-8"),
        parse_float=v1_reject_float,
        parse_constant=v1_reject_const,
    )
    v1_req(isinstance(raw, dict), "certificate JSON must be an object")
    v1_req(raw.get("constant") == "C_22a" and raw.get("direction") == "lower_bound", "unexpected constant/direction")
    pkg = {
        "R_min": v1_pair_to_q(raw["R_min"], "R_min"),
        "R_cut3": v1_pair_to_q(raw["R_cut3"], "R_cut3"),
        "Ms": v1_pair_to_q(raw["Ms"], "Ms"),
        "a": v1_pair_to_q(raw["a"], "a"),
        "s2": v1_pair_to_q(raw["s2"], "s2"),
        "alpha_th": v1_pair_to_q(raw["alpha_th"], "alpha_th"),
        "c1_sub": v1_pair_to_q(raw["c1_sub"], "c1_sub"),
        "c2_sub": v1_pair_to_q(raw["c2_sub"], "c2_sub"),
        "a1": [v1_pair_to_q(p, "a1") for p in raw["a1"]],
        "c1": [v1_pair_to_q(p, "c1") for p in raw["c1"]],
        "a2": [v1_pair_to_q(p, "a2") for p in raw["a2"]],
        "c2": [v1_pair_to_q(p, "c2") for p in raw["c2"]],
    }
    target_q = v1_pair_to_q(raw["target_rational"], "target_rational")
    return pkg, target_q, pkg["R_cut3"]


def main():
    t_start = monotonic_ns()
    cert_path = Path(__file__).resolve().parent.joinpath("cert_c22a_col2026.json")
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--cert":
        cert_path = Path(args[1])
    elif len(args) == 1:
        cert_path = Path(args[0])
    elif len(args) != 0:
        raise RuntimeError("usage: verify_c22a_v1.py [--cert <path>]")

    pkg, target_q, R_cut3_q = v1_load_cert(cert_path)
    sm_res = v1_certify_sm(pkg)
    pkg_res = v1_certify_package(pkg)
    fm_res = v1_certify_fm(pkg["Ms"])
    thm_res = v1_certify_uniform(pkg, fm_res, pkg_res, target_q, R_cut3_q)

    elapsed = v1_sec(monotonic_ns() - t_start)
    print(
        f"\nV1 PASS ({elapsed}): {cert_path.name} -> C_22a >= {target_q}, "
        f"min_ratio >= {v1_fmt(thm_res['min_ratio_lo'], 6)}, "
        f"C_FM >= {v1_fmt(fm_res['c_fm_lo'].lo, 6)}, m00 <= {v1_fmt_hi(pkg_res['m00'].hi, 6)}, "
        f"SM_bins={sm_res['bins_low']}+{sm_res['bins_high']}",
        flush=True,
    )


if __name__ == "__main__":
    main()
