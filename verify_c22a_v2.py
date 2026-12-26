#!/usr/bin/env python3
"""Independent Orthogonal Verifier V2 for the uniform tight-knot ropelength bound C_22a.

Architecture V2 (completely orthogonal to V1, zero shared top-level helpers outside main):
  - Pure Python 3 standard library: fractions, ast, re, math ALL STRICTLY BANNED.
  - Raw (numerator, denominator) exact integer pairs with Euclid GCD reduction.
  - Outward-rounded 144-bit binary fixed-point interval arithmetic (Q2Box),
    272-bit binary fixed-point intervals (Q2Hi) for oscillatory moments.
  - Binary-search integer square root (q2_isqrt), Stormer 4-term pi formula,
    3-term rational atanh formula for ln(2), independent 128x192x128 Module 1 grid.
  - Zero float literals, zero ast.Div '/', zero assert statements, strict JSON hooks.
"""
import json
from pathlib import Path
import sys
from time import monotonic_ns

Q2_BITS = 144
Q2_ONE = 1 << Q2_BITS
Q2_HBITS = 272
Q2_HONE = 1 << Q2_HBITS


def q2_check(ok, msg="V2 verification failure"):
    if not ok:
        raise RuntimeError(msg)


def q2_gcd(a, b):
    a = -a if a < 0 else a
    b = -b if b < 0 else b
    while b:
        a, b = b, a % b
    return a


def q2_cdiv(a, b):
    q2_check(b > 0, "q2_cdiv denominator must be > 0")
    return -((-a) // b)


def q2_isqrt(n):
    q2_check(isinstance(n, int) and n >= 0, "q2_isqrt domain")
    if n < 2:
        return n
    lo = 1 << ((n.bit_length() - 1) >> 1)
    hi = 1 << ((n.bit_length() + 1) >> 1)
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid * mid <= n:
            lo = mid
        else:
            hi = mid
    return lo


def q2_fact(n):
    q2_check(isinstance(n, int) and n >= 0, "q2_fact domain")
    acc = 1
    k = 2
    while k <= n:
        acc *= k
        k += 1
    return acc


def q2_binom(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    i = 1
    while i <= k:
        num *= n - k + i
        den *= i
        i += 1
    return num // den


# Exact rational arithmetic on reduced integer pairs (n, d) with d > 0
def q2_mk(n, d=1):
    q2_check(d != 0, "rational zero denominator")
    if d < 0:
        n, d = -n, -d
    if n == 0:
        return (0, 1)
    g = q2_gcd(n, d)
    return (n // g, d // g)


def q2_radd(a, b):
    return q2_mk(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def q2_rsub(a, b):
    return q2_mk(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def q2_rmul(a, b):
    return q2_mk(a[0] * b[0], a[1] * b[1])


def q2_rdiv(a, b):
    q2_check(b[0] != 0, "rational division by zero")
    return q2_mk(a[0] * b[1], a[1] * b[0])


def q2_rneg(a):
    return (-a[0], a[1])


def q2_rabs(a):
    return (-a[0], a[1]) if a[0] < 0 else a


def q2_rpow(a, k):
    q2_check(isinstance(k, int) and k >= 0, "q2_rpow exponent")
    return (a[0] ** k, a[1] ** k)


def q2_rcmp(a, b):
    lhs = a[0] * b[1]
    rhs = b[0] * a[1]
    if lhs < rhs:
        return -1
    return 1 if lhs > rhs else 0


def q2_rfloor(a):
    return a[0] // a[1]


def q2_rstr(a):
    return str(a[0]) if a[1] == 1 else f"{a[0]}/{a[1]}"


def q2_fmt(v, digits=6):
    """Downward-rounded (floor toward -inf) decimal string for >= lower bounds."""
    scale = 10 ** digits
    scaled = (v * scale) >> Q2_BITS
    sign = "-" if scaled < 0 else ""
    av = -scaled if scaled < 0 else scaled
    return f"{sign}{av // scale}.{av % scale:0{digits}d}"


def q2_fmt_hi(v, digits=6):
    """Upward-rounded (ceil toward +inf) decimal string for <= upper bounds."""
    scale = 10 ** digits
    scaled = -((-(v * scale)) >> Q2_BITS)
    sign = "-" if scaled < 0 else ""
    av = -scaled if scaled < 0 else scaled
    return f"{sign}{av // scale}.{av % scale:0{digits}d}"


def q2_elapsed(ns):
    ms = ns // 1000000
    return f"{ms // 1000}.{ms % 1000:03d}s"


class Q2Box:
    """Outward-rounded 144-bit binary fixed-point interval [lo / 2^144, hi / 2^144]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        q2_check(self.lo <= self.hi, f"empty Q2Box: {self.lo} > {self.hi}")


def q2_box(r):
    if isinstance(r, Q2Box):
        return r
    if isinstance(r, int):
        s = r << Q2_BITS
        return Q2Box(s, s)
    n, d = r
    ns = n << Q2_BITS
    return Q2Box(ns // d, q2_cdiv(ns, d))


def q2_join(a, b):
    return Q2Box(min(a.lo, b.lo), max(a.hi, b.hi))


def q2_add(a, b):
    return Q2Box(a.lo + b.lo, a.hi + b.hi)


def q2_neg(a):
    return Q2Box(-a.hi, -a.lo)


def q2_sub(a, b):
    return Q2Box(a.lo - b.hi, a.hi - b.lo)


def q2_mul(a, b):
    v1 = a.lo * b.lo
    v2 = a.lo * b.hi
    v3 = a.hi * b.lo
    v4 = a.hi * b.hi
    return Q2Box(min(v1, v2, v3, v4) >> Q2_BITS, -((-max(v1, v2, v3, v4)) >> Q2_BITS))


def q2_imult(a, k):
    if k >= 0:
        return Q2Box(a.lo * k, a.hi * k)
    return Q2Box(a.hi * k, a.lo * k)


def q2_idiv(a, k):
    q2_check(k != 0, "q2_idiv by zero")
    if k < 0:
        return q2_idiv(q2_neg(a), -k)
    return Q2Box(a.lo // k, q2_cdiv(a.hi, k))


def q2_div(a, b):
    q2_check(b.lo > 0 or b.hi < 0, "Q2Box div by zero")
    if b.hi < 0:
        return q2_div(q2_neg(a), q2_neg(b))
    a_lo_s = a.lo << Q2_BITS
    a_hi_s = a.hi << Q2_BITS
    lo = min(a_lo_s // b.lo, a_lo_s // b.hi, a_hi_s // b.lo, a_hi_s // b.hi)
    hi = max(q2_cdiv(a_lo_s, b.lo), q2_cdiv(a_lo_s, b.hi), q2_cdiv(a_hi_s, b.lo), q2_cdiv(a_hi_s, b.hi))
    return Q2Box(lo, hi)


def q2_sq(a):
    if a.lo >= 0:
        return Q2Box((a.lo * a.lo) >> Q2_BITS, -((-(a.hi * a.hi)) >> Q2_BITS))
    if a.hi <= 0:
        return Q2Box((a.hi * a.hi) >> Q2_BITS, -((-(a.lo * a.lo)) >> Q2_BITS))
    m = max(-a.lo, a.hi)
    return Q2Box(0, -((-(m * m)) >> Q2_BITS))


def q2_pow(a, n):
    q2_check(isinstance(n, int) and n >= 0, "q2_pow nonneg int")
    if n == 0:
        return Q2Box(Q2_ONE, Q2_ONE)
    if n == 1:
        return a
    if n == 2:
        return q2_sq(a)
    if (n & 1) == 0:
        return q2_sq(q2_pow(a, n >> 1))
    if a.lo >= 0:
        acc = Q2Box(Q2_ONE, Q2_ONE)
        base = a
        k = n
        while k:
            if k & 1:
                acc = q2_mul(acc, base)
            base = q2_sq(base)
            k >>= 1
        return acc
    if a.hi <= 0:
        return q2_neg(q2_pow(q2_neg(a), n))
    sh = (n - 1) * Q2_BITS
    lo_mag = ((-a.lo) ** n + (1 << sh) - 1) >> sh
    hi_mag = -((-(a.hi ** n)) >> sh)
    return Q2Box(-lo_mag, hi_mag)


def q2_sqrt(a):
    q2_check(a.lo >= 0, f"q2_sqrt negative: {a.lo}")
    lo = q2_isqrt(a.lo << Q2_BITS)
    hi_arg = a.hi << Q2_BITS
    hi = q2_isqrt(hi_arg)
    if hi * hi < hi_arg:
        hi += 1
    return Q2Box(lo, hi)


def q2_abs(a):
    if a.lo >= 0:
        return a
    if a.hi <= 0:
        return q2_neg(a)
    return Q2Box(0, max(-a.lo, a.hi))


def q2_mag(a):
    return max(abs(a.lo), abs(a.hi))


# ============================================================================
# ORTHOGONAL ELEMENTARY FUNCTIONS (144-BIT, STORMER PI, 3-TERM LN2)
# ============================================================================
def q2_exp_neg_pt(x_b):
    q2_check(x_b.lo >= 0, "q2_exp_neg_pt domain")
    if x_b.hi == 0:
        return Q2Box(Q2_ONE, Q2_ONE)
    y = x_b
    k = 0
    while y.hi > (Q2_ONE >> 1):
        y = Q2Box(y.lo >> 1, (y.hi + 1) >> 1)
        k += 1
    term = Q2Box(Q2_ONE, Q2_ONE)
    s = Q2Box(Q2_ONE, Q2_ONE)
    lower = None
    for n in range(1, 47):
        term = q2_idiv(q2_mul(term, y), n)
        s = q2_sub(s, term) if (n & 1) else q2_add(s, term)
        if n == 45:
            lower = s.lo
    val = Q2Box(lower, s.hi)
    q2_check(val.lo > 0, "q2_exp_neg_pt nonpositive")
    for _ in range(k):
        val = q2_sq(val)
    return val


def q2_exp_neg(x_b):
    q2_check(x_b.lo >= 0, "q2_exp_neg domain")
    if x_b.lo == x_b.hi:
        return q2_exp_neg_pt(x_b)
    return Q2Box(q2_exp_neg_pt(Q2Box(x_b.hi)).lo, q2_exp_neg_pt(Q2Box(x_b.lo)).hi)


def q2_atan_inv(m_int, terms):
    """Alternating series for atan(1/m_int) with integer m_int >= 2."""
    q2_check(m_int >= 2, "q2_atan_inv m >= 2")
    m2 = m_int * m_int
    p = q2_box((1, m_int))
    s = Q2Box(0, 0)
    upper = None
    for n in range(terms):
        t = q2_idiv(p, 2 * n + 1)
        if n & 1:
            s = q2_sub(s, t)
        else:
            s = q2_add(s, t)
            if n == terms - 2:
                upper = s.hi
        p = q2_idiv(p, m2)
    return Q2Box(s.lo, upper)


def q2_atanh_inv(m_int, terms):
    """Positive series for atanh(1/m_int) with integer m_int >= 2 and exact geometric tail."""
    q2_check(m_int >= 2, "q2_atanh_inv m >= 2")
    m2 = m_int * m_int
    p = q2_box((1, m_int))
    s = Q2Box(0, 0)
    for n in range(terms):
        s = q2_add(s, q2_idiv(p, 2 * n + 1))
        p = q2_idiv(p, m2)
    # Tail <= p / (2*terms+1) * 1/(1 - 1/m^2) = p * m^2 / ((2*terms+1)*(m^2 - 1))
    rem_hi = q2_idiv(q2_imult(p, m2), (2 * terms + 1) * (m2 - 1)).hi
    return Q2Box(s.lo, s.hi + rem_hi)


def q2_atan_pos_pt(x_b, terms=40):
    q2_check(x_b.lo > 0 and x_b.hi <= (Q2_ONE >> 1), "q2_atan_pos_pt domain")
    x2 = q2_sq(x_b)
    p = x_b
    s = Q2Box(0, 0)
    upper = None
    for n in range(terms):
        t = q2_idiv(p, 2 * n + 1)
        if n & 1:
            s = q2_sub(s, t)
        else:
            s = q2_add(s, t)
            if n == terms - 2:
                upper = s.hi
        p = q2_mul(p, x2)
    return Q2Box(s.lo, upper)


def q2_init_consts():
    # Stormer 1896: pi/4 = 44 atan(1/57) + 7 atan(1/239) - 12 atan(1/682) + 24 atan(1/12943)
    pi_4 = q2_add(
        q2_sub(
            q2_add(q2_imult(q2_atan_inv(57, 26), 44), q2_imult(q2_atan_inv(239, 20), 7)),
            q2_imult(q2_atan_inv(682, 16), 12),
        ),
        q2_imult(q2_atan_inv(12943, 12), 24),
    )
    pi = q2_imult(pi_4, 4)
    # Exact 3-term ln(2) = 18 atanh(1/26) - 2 atanh(1/4801) + 8 atanh(1/8749)
    ln2 = q2_add(
        q2_sub(q2_imult(q2_atanh_inv(26, 22), 18), q2_imult(q2_atanh_inv(4801, 10), 2)),
        q2_imult(q2_atanh_inv(8749, 10), 8),
    )
    sqrt_pi = q2_sqrt(pi)
    two_pi = q2_imult(pi, 2)
    two_pi_sq = q2_imult(q2_sq(pi), 2)
    e_inv = q2_exp_neg_pt(Q2Box(Q2_ONE, Q2_ONE))
    return pi, ln2, sqrt_pi, two_pi, two_pi_sq, e_inv


Q2_PI, Q2_LN2, Q2_SQRT_PI, Q2_TWO_PI, Q2_TWO_PI_SQ, Q2_E_INV = q2_init_consts()


def q2_log_pos_pt(x_b):
    q2_check(x_b.lo > 0, "q2_log_pos_pt domain")
    m = 0
    z = x_b
    while z.hi > (Q2_ONE << 1):
        z = Q2Box(z.lo >> 1, (z.hi + 1) >> 1)
        m += 1
    while z.lo < (Q2_ONE >> 1):
        z = Q2Box(z.lo << 1, z.hi << 1)
        m -= 1
    k = 0
    hi_lim = (Q2_ONE * 6) // 5
    lo_lim = (Q2_ONE * 5) // 6
    while z.hi > hi_lim or z.lo < lo_lim:
        z = q2_sqrt(z)
        k += 1
    one = Q2Box(Q2_ONE, Q2_ONE)
    t = q2_div(q2_sub(z, one), q2_add(z, one))
    t2 = q2_sq(t)
    p = t
    s = Q2Box(0, 0)
    nt = 36
    for n in range(nt):
        s = q2_add(s, q2_idiv(p, 2 * n + 1))
        p = q2_mul(p, t2)
    rem_hi = q2_div(q2_abs(p), q2_imult(q2_sub(one, t2), 2 * nt + 1)).hi
    ln_z = q2_imult(Q2Box(s.lo - rem_hi, s.hi + rem_hi), 2 << k)
    if m == 0:
        return ln_z
    return q2_add(ln_z, q2_imult(Q2_LN2, m))


def q2_log_pos(x_b):
    q2_check(x_b.lo > 0, "q2_log_pos domain")
    if x_b.lo == x_b.hi:
        return q2_log_pos_pt(x_b)
    return Q2Box(q2_log_pos_pt(Q2Box(x_b.lo)).lo, q2_log_pos_pt(Q2Box(x_b.hi)).hi)


def q2_asin_pos_pt(x_b):
    q2_check(x_b.lo >= 0 and x_b.hi <= Q2_ONE, "q2_asin_pos_pt domain")
    if x_b.hi == 0:
        return Q2Box(0, 0)
    if x_b.lo == Q2_ONE and x_b.hi == Q2_ONE:
        return q2_idiv(Q2_PI, 2)
    one = Q2Box(Q2_ONE, Q2_ONE)
    if x_b.hi <= (Q2_ONE >> 1):
        t = q2_div(x_b, q2_sqrt(q2_sub(one, q2_sq(x_b))))
        arg = q2_div(t, q2_add(one, q2_sqrt(q2_add(one, q2_sq(t)))))
        return q2_imult(q2_atan_pos_pt(arg, 50), 2)
    y = q2_sqrt(q2_idiv(q2_sub(one, x_b), 2))
    t = q2_div(y, q2_sqrt(q2_sub(one, q2_sq(y))))
    arg = q2_div(t, q2_add(one, q2_sqrt(q2_add(one, q2_sq(t)))))
    return q2_sub(q2_idiv(Q2_PI, 2), q2_imult(q2_atan_pos_pt(arg, 50), 4))


def q2_sin_cos_pt(x_b):
    q2_check(x_b.lo >= 0, "q2_sin_cos_pt domain")
    mid = (x_b.lo + x_b.hi) >> 1
    k_int = (mid + Q2_PI.lo) // Q2_TWO_PI.lo
    r = q2_sub(x_b, q2_imult(Q2_TWO_PI, k_int))
    while r.lo > Q2_PI.hi:
        r = q2_sub(r, Q2_TWO_PI)
    while r.hi < -Q2_PI.hi:
        r = q2_add(r, Q2_TWO_PI)
    m = 0
    while q2_mag(r) > (Q2_ONE >> 2):
        r = Q2Box(r.lo >> 1, (r.hi + 1) >> 1)
        m += 1
    r2 = q2_sq(r)
    p = r
    s_sin = Q2Box(0, 0)
    fac = 1
    for n in range(20):
        if n > 0:
            fac *= (2 * n) * (2 * n + 1)
            p = q2_mul(p, r2)
        t = q2_idiv(p, fac)
        s_sin = q2_sub(s_sin, t) if (n & 1) else q2_add(s_sin, t)
    rmax = q2_mag(r)
    tail_s = q2_cdiv((rmax ** 41) >> (40 * Q2_BITS), q2_fact(41)) + 1
    s = Q2Box(s_sin.lo - tail_s, s_sin.hi + tail_s)
    p = Q2Box(Q2_ONE, Q2_ONE)
    s_cos = Q2Box(Q2_ONE, Q2_ONE)
    fac = 1
    for n in range(1, 21):
        fac *= (2 * n - 1) * (2 * n)
        p = q2_mul(p, r2)
        t = q2_idiv(p, fac)
        s_cos = q2_sub(s_cos, t) if (n & 1) else q2_add(s_cos, t)
    tail_c = q2_cdiv((rmax ** 42) >> (41 * Q2_BITS), q2_fact(42)) + 1
    c = Q2Box(s_cos.lo - tail_c, s_cos.hi + tail_c)
    for _ in range(m):
        sn = q2_imult(q2_mul(s, c), 2)
        cn = q2_sub(q2_sq(c), q2_sq(s))
        s, c = sn, cn
    return (
        Q2Box(max(-Q2_ONE, s.lo), min(Q2_ONE, s.hi)),
        Q2Box(max(-Q2_ONE, c.lo), min(Q2_ONE, c.hi)),
    )


def q2_erf_pos_pt(x_b):
    q2_check(x_b.lo >= 0, "q2_erf_pos_pt domain")
    if x_b.hi == 0:
        return Q2Box(0, 0)
    if x_b.lo >= (12 << Q2_BITS):
        tail = q2_div(q2_exp_neg_pt(q2_sq(x_b)), q2_mul(Q2_SQRT_PI, x_b))
        return Q2Box(Q2_ONE - tail.hi, Q2_ONE)
    x2 = q2_sq(x_b)
    two_x2 = q2_imult(x2, 2)
    e_neg = q2_exp_neg_pt(x2)
    term = x_b
    s = x_b
    for n in range(1, 420):
        term = q2_idiv(q2_mul(term, two_x2), 2 * n + 1)
        s = q2_add(s, term)
        den_next = 2 * n + 3
        if two_x2.hi < ((den_next << Q2_BITS) >> 1) and term.hi <= 4:
            rem = Q2Box(0, term.hi + 2)
            out = q2_mul(q2_mul(q2_div(Q2Box(Q2_ONE << 1), Q2_SQRT_PI), e_neg), q2_add(s, rem))
            return Q2Box(max(0, out.lo), min(Q2_ONE, out.hi))
    raise RuntimeError("q2_erf_pos_pt did not converge")


def q2_erf_pos(x_b):
    if x_b.lo == x_b.hi:
        return q2_erf_pos_pt(x_b)
    return Q2Box(q2_erf_pos_pt(Q2Box(x_b.lo)).lo, q2_erf_pos_pt(Q2Box(x_b.hi)).hi)


# ============================================================================
# MODULE 1: EXTENDED FARY-MILNOR / FENCHEL SELF-TUBE (INDEPENDENT 128x192x128)
# ============================================================================
def q2_run_fm(Ms_r):
    t0 = monotonic_ns()
    one = Q2Box(Q2_ONE, Q2_ONE)
    half = q2_box((1, 2))
    quarter = q2_box((1, 4))
    s0 = (1, 12)
    ln_inv_s0 = q2_log_pos_pt(q2_box(12))
    partA = q2_sub(
        q2_add(
            q2_sub(
                q2_add(q2_sub(q2_box(12), q2_mul(q2_box(q2_radd((1, 2), s0)), ln_inv_s0)), half),
                q2_box(q2_rmul(q2_radd((1, 1), s0), s0)),
            ),
            q2_sub(Q2_LN2, one),
        ),
        q2_add(
            q2_mul(q2_box(q2_radd((1, 1), s0)), q2_sub(Q2_LN2, half)),
            q2_box(q2_radd((3, 1), q2_rmul((3, 4), s0))),
        ),
    )
    q2_check(partA.lo > 0, "V2 FM g''>0 Part A failed")

    Ns_c, Nt_c = 20, 18
    s_grid_c = [q2_radd(s0, q2_rmul(q2_rsub((1, 1), s0), (i, Ns_c))) for i in range(Ns_c + 1)]
    t_grid_c = [(j, Nt_c) for j in range(Nt_c + 1)]
    dt_c = q2_box((1, Nt_c))
    for i in range(Ns_c):
        s_iv = Q2Box(q2_box(s_grid_c[i]).lo, q2_box(s_grid_c[i + 1]).hi)
        H0_iv = q2_sub(q2_add(q2_div(one, s_iv), half), q2_mul(half, q2_log_pos(s_iv)))
        int_iv = Q2Box(0, 0)
        oms = q2_sub(one, s_iv)
        ops = q2_add(one, s_iv)
        for j in range(Nt_c):
            t_iv = Q2Box(q2_box(t_grid_c[j]).lo, q2_box(t_grid_c[j + 1]).hi)
            omt = q2_sub(one, t_iv)
            opt = q2_add(one, t_iv)
            A_til = q2_add(ops, q2_mul(oms, t_iv))
            B = q2_mul(opt, q2_add(omt, q2_mul(s_iv, opt)))
            sA_til = q2_sqrt(A_til)
            s_omt = q2_sqrt(omt)
            sA = q2_mul(s_omt, sA_til)
            sB = q2_sqrt(B)
            u = q2_add(sA, sB)
            us = q2_mul(half, q2_add(q2_div(q2_mul(omt, s_omt), sA_til), q2_div(q2_sq(opt), sB)))
            uss = q2_neg(q2_mul(
                quarter,
                q2_add(
                    q2_div(q2_mul(q2_sq(omt), s_omt), q2_mul(A_til, sA_til)),
                    q2_div(q2_pow(opt, 4), q2_mul(B, sB)),
                ),
            ))
            Phi = q2_log_pos(q2_idiv(u, 2))
            Phis = q2_div(us, u)
            Phiss = q2_sub(q2_div(uss, u), q2_sq(Phis))
            term = q2_add(q2_sub(Phi, q2_mul(ops, Phis)), q2_mul(q2_mul(s_iv, oms), Phiss))
            int_iv = q2_add(int_iv, q2_mul(term, dt_c))
        q2_check(q2_add(H0_iv, int_iv).lo > 0, f"V2 FM Part B failed at bin {i}")

    M_t = 24
    t_edges = [q2_rsub((1, 1), q2_rpow((M_t - k, M_t), 3)) for k in range(M_t + 1)]
    t_mids_w = [(q2_box(q2_rdiv(q2_radd(t_edges[k], t_edges[k + 1]), (2, 1))), q2_box(q2_rsub(t_edges[k + 1], t_edges[k]))) for k in range(M_t)]
    t_nodes = [q2_box(te) for te in t_edges]
    t_widths = [q2_box(q2_rsub(t_edges[k + 1], t_edges[k])) for k in range(M_t)]
    pi3 = q2_mul(q2_sq(Q2_PI), Q2_PI)
    four_over_pi3 = q2_div(q2_box(4), pi3)

    def phi_pt(s_iv, t_iv):
        oms = q2_sub(one, s_iv)
        ops = q2_add(one, s_iv)
        p1 = q2_mul(q2_sub(one, t_iv), q2_add(ops, q2_mul(oms, t_iv)))
        p2 = q2_mul(q2_add(one, t_iv), q2_sub(ops, q2_mul(oms, t_iv)))
        return q2_log_pos(q2_idiv(q2_add(q2_sqrt(p1), q2_sqrt(p2)), 2))

    def S_hi_pt(s_iv):
        s = Q2Box(s_iv.lo)
        if s.lo >= Q2_ONE:
            return Q2Box(0, 0)
        oms = q2_sub(one, s)
        phi_int = Q2Box(0, 0)
        for tm, wt in t_mids_w:
            phi_int = q2_add(phi_int, q2_mul(phi_pt(s, tm), wt))
        val = q2_mul(q2_mul(four_over_pi3, oms), q2_add(q2_sub(half, q2_mul(half, q2_log_pos_pt(s))), phi_int))
        return Q2Box(val.hi)

    def S_lo_pt(s_iv):
        s = Q2Box(s_iv.hi)
        if s.hi >= Q2_ONE:
            return Q2Box(0, 0)
        oms = q2_sub(one, s)
        log_s = q2_log_pos_pt(s)
        vals = [q2_mul(half, q2_log_pos_pt(q2_add(one, s)))]
        for k in range(1, M_t):
            vals.append(phi_pt(s, t_nodes[k]))
        vals.append(q2_mul(half, log_s))
        phi_lo = Q2Box(0, 0)
        for k in range(M_t):
            phi_lo = q2_add(phi_lo, q2_mul(q2_mul(half, q2_add(vals[k], vals[k + 1])), t_widths[k]))
        val = q2_mul(q2_mul(four_over_pi3, oms), q2_add(q2_sub(half, q2_mul(half, log_s)), phi_lo))
        return Q2Box(max(0, val.lo))

    def ngp_hi_pt(s_iv):
        s = Q2Box(s_iv.lo)
        if s.lo >= Q2_ONE:
            return Q2Box(0, 0)
        oms = q2_sub(one, s)
        phi_int = Q2Box(0, 0)
        for tm, wt in t_mids_w:
            phi_int = q2_add(phi_int, q2_mul(phi_pt(s, tm), wt))
        F_up = q2_add(q2_sub(half, q2_mul(half, q2_log_pos_pt(s))), phi_int)
        val = q2_div(q2_add(F_up, q2_div(oms, q2_imult(s, 2))), q2_imult(q2_mul(pi3, s), 2))
        return Q2Box(val.hi)

    # Straight-line Abel check
    N_chk = 84
    sl_lo = Q2Box(0, 0)
    sl_hi = Q2Box(0, 0)
    ds_chk = q2_box((1, N_chk))
    s1_chk = q2_box((1, N_chk))
    sl_hi = q2_add(
        sl_hi,
        q2_mul(
            q2_mul(four_over_pi3, s1_chk),
            q2_add(q2_sub(one, q2_mul(half, q2_log_pos_pt(s1_chk))), q2_idiv(s1_chk, 4)),
        ),
    )
    for k in range(1, N_chk):
        s_k = q2_box((k, N_chk))
        sl_lo = q2_add(sl_lo, q2_mul(S_lo_pt(s_k), ds_chk))
        sl_hi = q2_add(sl_hi, q2_mul(S_hi_pt(s_k), ds_chk))
    inv_pi = q2_div(one, Q2_PI)
    q2_check(q2_imult(sl_lo, 4).lo < inv_pi.hi and q2_imult(sl_hi, 4).hi > inv_pi.lo, "V2 Abel identity failed")

    # Independent finer discretization grid: 128 x 192 x 128, N_stab=1024, 52-bit exact threshold walk
    Nh = 128
    h_grid = [q2_mk(2 * j, Nh) for j in range(Nh + 1)]
    N_stab = 1024
    S_lo_tab = [None] + [S_lo_pt(q2_box((k, N_stab))) for k in range(1, N_stab + 1)]
    S_lo_tab[0] = S_lo_tab[1]
    for k in range(N_stab - 1, -1, -1):
        if S_lo_tab[k].lo < S_lo_tab[k + 1].lo:
            S_lo_tab[k] = S_lo_tab[k + 1]
    FM_B = 52
    FM_ONE = 1 << FM_B
    SH_DN = Q2_BITS - FM_B
    S_tab_fm = [s.lo >> SH_DN for s in S_lo_tab]
    N_stab2 = N_stab * N_stab
    W2_TH = [(4 * FM_ONE * k * k) // N_stab2 for k in range(N_stab + 1)]
    FOUR_FM = 4 * FM_ONE

    def F_mu(m_r):
        if q2_rcmp(m_r, (-1, 1)) <= 0:
            return q2_neg(Q2_PI)
        if q2_rcmp(m_r, (1, 1)) >= 0:
            return Q2_PI
        if m_r[0] == 0:
            return Q2Box(0, 0)
        if m_r[0] < 0:
            mp = q2_box(q2_rneg(m_r))
            return q2_neg(q2_imult(q2_add(q2_mul(mp, q2_sqrt(q2_sub(one, q2_sq(mp)))), q2_asin_pos_pt(mp)), 2))
        mp = q2_box(m_r)
        return q2_imult(q2_add(q2_mul(mp, q2_sqrt(q2_sub(one, q2_sq(mp)))), q2_asin_pos_pt(mp)), 2)

    def fm_lo(r):
        return (r[0] << FM_B) // r[1]

    def fm_hi(r):
        return q2_cdiv(r[0] << FM_B, r[1])

    Nmu = 128
    mu_edges = [q2_radd((-1, 1), q2_mk(2 * k, Nmu)) for k in range(Nmu + 1)]
    F_mu_v = [F_mu(m_r) for m_r in mu_edges]
    mu_w_fm = []
    for k in range(Nmu):
        wl = q2_sub(F_mu_v[k + 1], F_mu_v[k]).lo
        q2_check(wl > 0, "V2 FM mu weight nonpositive")
        mu_w_fm.append(wl >> SH_DN)
    mu_lo_fm = [fm_lo(mu_edges[k]) for k in range(Nmu)]

    Nrho = 192
    Psi_lo = [None] * (Nh + 1)
    for j in range(1, Nh + 1):
        d_r = h_grid[j]
        d2_hi = fm_hi(q2_rmul(d_r, d_r))
        h_max_r = q2_radd(d_r, (2, 1))
        dr_lo_144 = q2_box(q2_rdiv(h_max_r, (Nrho, 1))).lo
        acc_fm = 0
        for ir in range(Nrho):
            ra_r = q2_rmul(h_max_r, (ir, Nrho))
            rb_r = q2_rmul(h_max_r, (ir + 1, Nrho))
            ra2_hi = fm_hi(q2_rmul(ra_r, ra_r))
            rb2_hi = fm_hi(q2_rmul(rb_r, rb_r))
            td_ra_r = q2_rmul((2, 1), q2_rmul(d_r, ra_r))
            td_rb_r = q2_rmul((2, 1), q2_rmul(d_r, rb_r))
            td_ra_lo, td_ra_hi = fm_lo(td_ra_r), fm_hi(td_ra_r)
            td_rb_lo, td_rb_hi = fm_lo(td_rb_r), fm_hi(td_rb_r)
            if q2_rcmp(rb_r, q2_rsub((2, 1), d_r)) > 0:
                m_cut = q2_rdiv(q2_rsub(q2_radd(q2_rmul(rb_r, rb_r), q2_rmul(d_r, d_r)), (4, 1)), td_rb_r)
                if q2_rcmp(m_cut, (1, 1)) >= 0:
                    continue
                im_start = max(0, q2_rfloor(q2_rmul(q2_radd(m_cut, (1, 1)), (Nmu, 2))))
            else:
                im_start = 0
            idx = N_stab
            ba = ra2_hi + d2_hi
            bb = rb2_hi + d2_hi
            for im in range(im_start, Nmu):
                mla = mu_lo_fm[im]
                if mla >= 0:
                    wa = ba - ((td_ra_lo * mla) >> FM_B)
                    wb = bb - ((td_rb_lo * mla) >> FM_B)
                else:
                    wa = ba - ((td_ra_hi * mla) >> FM_B)
                    wb = bb - ((td_rb_hi * mla) >> FM_B)
                w2_hi = wb if wb > wa else wa
                if w2_hi >= FOUR_FM:
                    continue
                if w2_hi <= 0:
                    idx = 0
                else:
                    while idx > 0 and w2_hi <= W2_TH[idx - 1]:
                        idx -= 1
                    while idx < N_stab and w2_hi > W2_TH[idx]:
                        idx += 1
                    if idx >= N_stab:
                        continue
                s_lo = S_tab_fm[idx]
                if s_lo > 0:
                    acc_fm += (mu_w_fm[im] * s_lo) >> FM_B
        Psi_lo[j] = Q2Box((dr_lo_144 * acc_fm) >> FM_B)

    h_max_r = (314155, 100000)
    q2_check(q2_box(h_max_r).hi < Q2_PI.lo, "V2 FM h_max_r >= pi")
    Nh_ext = 44
    h_ext = [q2_radd((2, 1), q2_rmul(q2_rsub(h_max_r, (2, 1)), (j, Nh_ext))) for j in range(Nh_ext + 1)]
    Nmu_ext = 128
    mu_edges_e = [(k, Nmu_ext) for k in range(Nmu_ext + 1)]
    F_mu_e = [F_mu(m_r) for m_r in mu_edges_e]
    mu_w_e_fm = []
    for k in range(Nmu_ext):
        wl = q2_sub(F_mu_e[k + 1], F_mu_e[k]).lo
        q2_check(wl > 0, "V2 FM ext mu weight nonpositive")
        mu_w_e_fm.append(wl >> SH_DN)
    mu_lo_e_fm = [fm_lo(mu_edges_e[k]) for k in range(Nmu_ext)]
    Nrho_ext = 128
    cos_ext = [q2_sin_cos_pt(q2_box(h_ext[j]))[1] for j in range(Nh_ext + 1)]
    delta_ext_lo = Q2Box(0, 0)
    for j in range(1, Nh_ext + 1):
        d_r = h_ext[j]
        d2_hi = fm_hi(q2_rmul(d_r, d_r))
        r_start = q2_rsub(d_r, (2, 1))
        dr_lo_144 = q2_box((4, Nrho_ext)).lo
        acc_fm = 0
        for ir in range(Nrho_ext):
            ra_r = q2_radd(r_start, (4 * ir, Nrho_ext))
            rb_r = q2_radd(r_start, (4 * (ir + 1), Nrho_ext))
            ra2_hi = fm_hi(q2_rmul(ra_r, ra_r))
            rb2_hi = fm_hi(q2_rmul(rb_r, rb_r))
            td_ra_r = q2_rmul((2, 1), q2_rmul(d_r, ra_r))
            td_rb_r = q2_rmul((2, 1), q2_rmul(d_r, rb_r))
            td_ra_lo = fm_lo(td_ra_r)
            td_rb_lo = fm_lo(td_rb_r)
            m_cut = q2_rdiv(q2_rsub(q2_radd(q2_rmul(rb_r, rb_r), q2_rmul(d_r, d_r)), (4, 1)), td_rb_r)
            if q2_rcmp(m_cut, (1, 1)) >= 0:
                continue
            im_start = max(0, q2_rfloor(q2_rmul(m_cut, (Nmu_ext, 1))))
            idx = N_stab
            ba = ra2_hi + d2_hi
            bb = rb2_hi + d2_hi
            for im in range(im_start, Nmu_ext):
                mla = mu_lo_e_fm[im]
                wa = ba - ((td_ra_lo * mla) >> FM_B)
                wb = bb - ((td_rb_lo * mla) >> FM_B)
                w2_hi = wb if wb > wa else wa
                if w2_hi >= FOUR_FM:
                    continue
                if w2_hi <= 0:
                    idx = 0
                else:
                    while idx > 0 and w2_hi <= W2_TH[idx - 1]:
                        idx -= 1
                    while idx < N_stab and w2_hi > W2_TH[idx]:
                        idx += 1
                    if idx >= N_stab:
                        continue
                s_lo = S_tab_fm[idx]
                if s_lo > 0:
                    acc_fm += (mu_w_e_fm[im] * s_lo) >> FM_B
        psi_j = Q2Box((dr_lo_144 * acc_fm) >> FM_B)
        sin_int_e = q2_sub(cos_ext[j - 1], cos_ext[j])
        q2_check(sin_int_e.lo > 0, "V2 FM ext sin integral nonpositive")
        delta_ext_lo = q2_add(delta_ext_lo, q2_imult(q2_mul(psi_j, sin_int_e), 2))

    # Fubini excess & C_FM(Ms)
    u0 = h_grid[1]
    s_u0 = q2_box(q2_rdiv(u0, (2, 1)))
    c_small_chk = q2_add(
        q2_add(
            q2_box((1000, 998)),
            q2_mul(q2_mul(q2_box((500, 999)), s_u0), q2_log_pos_pt(q2_div(one, s_u0))),
        ),
        q2_sq(s_u0),
    )
    q2_check(c_small_chk.hi < q2_box((3, 2)).lo, "V2 FM small-u bound failed")

    Nu1, Nu2 = 220, 88
    u_edges = [q2_radd(u0, q2_rmul(q2_rsub((2, 1), u0), (k, Nu1))) for k in range(Nu1 + 1)]
    pi_hi_r = (31416, 10000)
    q2_check(q2_box(pi_hi_r).lo > Q2_PI.hi, "V2 pi_hi_r must exceed pi")
    for k in range(1, Nu2 + 1):
        u_edges.append(q2_radd((2, 1), q2_rmul(q2_rsub(pi_hi_r, (2, 1)), (k, Nu2))))
    Nu = len(u_edges) - 1

    K_sec_hi = []
    for k in range(Nu):
        ua = q2_box(u_edges[k])
        s_ua, _ = q2_sin_cos_pt(q2_idiv(ua, 2))
        b_mvt = ngp_hi_pt(s_ua)
        S_top = S_hi_pt(s_ua)
        S_bot = S_lo_pt(q2_idiv(ua, 2)) if q2_rcmp(u_edges[k], (2, 1)) < 0 else Q2Box(0, 0)
        den = q2_sub(q2_sq(ua), q2_imult(q2_sq(s_ua), 4))
        q2_check(den.lo > 0, "V2 FM K_sec denom nonpositive")
        b_sec = q2_div(Q2Box(max(0, q2_sub(S_top, S_bot).hi)), Q2Box(den.lo))
        K_sec_hi.append(Q2Box(min(b_mvt.hi, b_sec.hi)))

    def int_uma(a_r):
        acc = Q2Box(0, 0)
        for k in range(Nu):
            if q2_rcmp(u_edges[k + 1], a_r) <= 0:
                continue
            ua_e = u_edges[k] if q2_rcmp(u_edges[k], a_r) >= 0 else a_r
            ub = u_edges[k + 1]
            diff = q2_rsub(q2_rpow(q2_rsub(ub, a_r), 2), q2_rpow(q2_rsub(ua_e, a_r), 2))
            acc = q2_add(acc, q2_mul(q2_box(q2_rmul((1, 2), diff)), K_sec_hi[k]))
        return Q2Box(acc.hi)

    cos_h = [one] + [q2_sin_cos_pt(q2_box(h_grid[j]))[1] for j in range(1, Nh + 1)]
    tan_h_2 = [Q2Box(0, 0)]
    for j in range(1, Nh + 1):
        sj, cj = q2_sin_cos_pt(q2_box(q2_rdiv(h_grid[j], (2, 1))))
        tan_h_2.append(q2_div(q2_imult(sj, 2), cj))
    q2_check(tan_h_2[1].hi < q2_mul(q2_box((101, 100)), q2_box(u0)).lo, "V2 FM 2tan(h1/2)")

    big_u_int = Q2Box(0, 0)
    for k in range(Nu):
        diff = q2_rsub(q2_rpow(u_edges[k + 1], 2), q2_rpow(u_edges[k], 2))
        big_u_int = q2_add(big_u_int, q2_mul(q2_box(q2_rmul((1, 2), diff)), K_sec_hi[k]))

    fm_free_lo = Q2Box(0, 0)
    max_frac_b = Q2Box(0, 0)
    three_pi2 = q2_imult(q2_sq(Q2_PI), 3)
    exc_pref = q2_div(q2_imult(q2_box(Ms_r), 2), three_pi2)
    j1_base = q2_mul(q2_div(q2_box(3), q2_imult(pi3, 2)), q2_box(q2_rmul(q2_rmul((101, 100), u0), (10, 27))))
    four_pi = q2_imult(Q2_PI, 4)

    for j in range(1, Nh + 1):
        ha = h_grid[j - 1]
        hb = h_grid[j]
        if j == 1:
            wtot_hi = q2_add(j1_base, q2_mul(big_u_int, tan_h_2[1]))
        else:
            w_dir = int_uma(ha)
            ha2 = q2_rmul((2, 1), ha)
            hb2 = q2_rmul((2, 1), hb)
            if q2_rcmp(hb2, (2, 1)) > 0 and q2_rcmp(ha2, pi_hi_r) < 0:
                cut = ha2 if q2_rcmp(ha2, (2, 1)) >= 0 else (2, 1)
                w_red = q2_imult(int_uma(cut), 8)
            else:
                w_red = Q2Box(0, 0)
            wtot_hi = q2_mul(q2_add(w_dir, w_red), tan_h_2[j])
        exc_hi = q2_mul(exc_pref, wtot_hi)
        dself_lo = q2_div(Psi_lo[j], Q2_TWO_PI)
        q2_check(dself_lo.lo > exc_hi.hi, f"V2 FM annihilation failed at bin {j}")
        frac_hi = q2_div(Q2Box(exc_hi.hi), Q2Box(dself_lo.lo))
        if frac_hi.hi > max_frac_b.hi:
            max_frac_b = Q2Box(frac_hi.hi)
        sin_int = q2_sub(cos_h[j - 1], cos_h[j])
        q2_check(sin_int.lo > 0, "V2 FM sin integral nonpositive")
        fm_free_lo = q2_add(fm_free_lo, q2_mul(q2_mul(four_pi, q2_sub(dself_lo, exc_hi)), sin_int))

    c_fm_lo = Q2Box(q2_add(fm_free_lo, delta_ext_lo).lo)
    print(
        f"[V2 Module 1] Fary-Milnor/Fenchel PASS ({q2_elapsed(monotonic_ns() - t0)}): "
        f"C_FM({q2_rstr(Ms_r)}) >= {q2_fmt(c_fm_lo.lo, 6)}, max_frac <= {q2_fmt_hi(max_frac_b.hi, 4)}",
        flush=True,
    )
    return {"c_fm_lo": c_fm_lo, "max_frac_hi": max_frac_b}


# ============================================================================
# MODULE 2: SHERMAN-MORRISON ZONAL TRANSFER FOR ALL k > 0
# ============================================================================
def q2_build_W_table(N_max=30):
    P_all = [[(1, 1)], [(0, 1), (1, 1)]]
    for m in range(2, 2 * N_max + 1):
        p1 = P_all[m - 1]
        p2 = P_all[m - 2]
        cur = [(0, 1)] * (m + 1)
        for j, v in enumerate(p1):
            cur[j + 1] = q2_radd(cur[j + 1], q2_rmul((2 * m - 1, m), v))
        for j, v in enumerate(p2):
            cur[j] = q2_rsub(cur[j], q2_rmul((m - 1, m), v))
        P_all.append(cur)
    I_tab = [[(0, 1)] * (N_max + 1) for _ in range(N_max + 1)]
    for j in range(N_max + 1):
        I_tab[0][j] = (1, 2 * j + 1)
        for n in range(1, N_max + 1):
            I_tab[n][j] = q2_rmul(I_tab[n - 1][j], (2 * n, 2 * n + 2 * j + 1))
    tab = [[(0, 1)] * (N_max + 1) for _ in range(N_max + 1)]
    for L in range(N_max + 1):
        poly = P_all[2 * L]
        for n in range(L, N_max + 1):
            integ = (0, 1)
            for j in range(L + 1):
                integ = q2_radd(integ, q2_rmul(poly[2 * j], I_tab[n][j]))
            pref = q2_mk((4 * L + 1) * ((-1) ** n), q2_fact(n) * q2_fact(n + 1))
            tab[L][n] = q2_rmul(pref, integ)
    return tab


def q2_run_sm(pkg):
    t0 = monotonic_ns()
    Ms = pkg["Ms"]
    a = pkg["a"]
    s2 = pkg["s2"]
    al_th = pkg["alpha_th"]
    c1 = pkg["c1_sub"]
    c2 = pkg["c2_sub"]
    q2_check(Ms[0] > 0 and a[0] > 0 and al_th[0] > 0 and c1[0] >= 0 and c2[0] >= 0, "V2 SM domain")
    if c2[0] > 0:
        q2_check(s2[0] > 0, "V2 s2 > 0 required when c2_sub > 0")

    N_W = 30
    W_tab = q2_build_W_table(N_W)
    W_iv = [[q2_box(W_tab[L][n]) for n in range(N_W + 1)] for L in range(N_W + 1)]
    A_tab = [q2_mk((-1) ** n, q2_fact(n) * q2_fact(n + 1)) for n in range(N_W + 1)]
    A_iv = [q2_box(v) for v in A_tab]
    G1_iv = [q2_box(q2_rdiv(q2_rsub(W_tab[0][n], A_tab[n]), (4, 1))) for n in range(1, N_W + 1)]
    lam_ratio = [None] + [q2_box(((2 * L - 1) * (2 * L + 3), 3)) for L in range(1, N_W + 1)]

    Ms_iv = q2_box(Ms)
    k0_iv = q2_div(Q2_TWO_PI_SQ, Ms_iv)
    q2_check(k0_iv.hi < q2_box((9, 2)).lo, "V2 k0 must be < 9/2")
    t_max = (81, 16)
    n1 = N_W + 1
    f_n1 = q2_fact(n1) * q2_fact(n1 + 1)
    first_W_tail = q2_rmul((4 * n1 * n1, f_n1), q2_rpow(t_max, n1))
    ratio_W = q2_rmul(((n1 + 1) ** 2, n1 * n1 * (n1 + 1) * (n1 + 2)), t_max)
    q2_check(q2_rcmp(ratio_W, (1, 2)) < 0, "V2 W tail ratio")
    W_tail_err = q2_box(q2_rmul((2, 1), first_W_tail))
    A_tail_err = q2_box(q2_rmul((2, f_n1), q2_rpow(t_max, n1)))
    G1_tail_err = q2_box(q2_rmul((2 * (4 * n1 * n1 + 1), 4 * f_n1), q2_rpow(t_max, n1 - 1)))
    wL_tail_hi = q2_box(q2_rmul((2 * 4 * n1 * n1, f_n1), q2_rpow(t_max, n1 - 1))).hi
    tmp_sl = q2_rmul((4 * n1 * n1, f_n1), q2_rpow(t_max, n1 - 1))
    S_Ltail_div_k2 = q2_box(q2_rmul(q2_rmul((4 * n1 * n1, 1), t_max), q2_rmul(tmp_sl, tmp_sl)))

    N_h1 = 30
    H1_pref = q2_imult(q2_mul(Q2_PI, q2_box(q2_rmul(a, c1))), 8)
    a_iv = q2_box(a)
    al_th_iv = q2_box(al_th)
    one = Q2Box(Q2_ONE, Q2_ONE)
    c2_iv = q2_box(c2)
    four_s2_iv = q2_box(q2_rmul((4, 1), s2)) if c2[0] > 0 else None

    def h1_hat_series(k_iv):
        ak = q2_mul(a_iv, k_iv)
        q2_check(ak.hi <= (9 << Q2_BITS), "V2 ak > 9 in series")
        z = q2_sq(ak)
        t_n = one
        val = q2_box((1, 3))
        for n in range(1, N_h1 + 1):
            t_n = q2_idiv(q2_mul(q2_neg(t_n), z), 2 * n * (2 * n + 1))
            val = q2_add(val, q2_idiv(t_n, (2 * n + 1) * (2 * n + 3)))
        t_next = q2_idiv(q2_mul(q2_abs(t_n), Q2Box(z.hi)), (2 * N_h1 + 2) * (2 * N_h1 + 3))
        rem_mag = q2_idiv(t_next, (2 * N_h1 + 3) * (2 * N_h1 + 5))
        return q2_mul(H1_pref, Q2Box(val.lo - rem_mag.hi, val.hi + rem_mag.hi))

    def h2_hat_iv(k_iv):
        if c2[0] == 0:
            return Q2Box(0, 0)
        return q2_mul(c2_iv, q2_exp_neg(q2_div(q2_sq(k_iv), four_s2_iv)))

    h0_iv = q2_add(q2_idiv(H1_pref, 3), c2_iv)
    q2_check(Ms_iv.lo > h0_iv.hi, "V2 h_hat(0) >= Ms")

    def eval_F_D(k_iv):
        t = q2_sq(q2_idiv(k_iv, 2))
        w0 = W_iv[0][N_W]
        al = A_iv[N_W]
        for n in range(N_W - 1, -1, -1):
            w0 = q2_add(q2_mul(w0, t), W_iv[0][n])
            al = q2_add(q2_mul(al, t), A_iv[n])
        w0 = Q2Box(w0.lo - W_tail_err.hi, w0.hi + W_tail_err.hi)
        al = Q2Box(al.lo - A_tail_err.hi, al.hi + A_tail_err.hi)

        g1 = G1_iv[-1]
        for idx in range(len(G1_iv) - 2, -1, -1):
            g1 = q2_add(q2_mul(g1, t), G1_iv[idx])
        g1 = Q2Box(g1.lo - G1_tail_err.hi, g1.hi + G1_tail_err.hi)

        k2 = q2_sq(k_iv)
        inv_th_k2 = q2_div(q2_add(one, q2_mul(al_th_iv, k2)), al_th_iv)

        def wL_div_k2(L):
            s_val = W_iv[L][N_W]
            for n in range(N_W - 1, L - 1, -1):
                s_val = q2_add(q2_mul(s_val, t), W_iv[L][n])
            if L > 1:
                s_val = q2_mul(s_val, q2_pow(t, L - 1))
            return q2_idiv(Q2Box(s_val.lo - wL_tail_hi, s_val.hi + wL_tail_hi), 4)

        w1_k2 = wL_div_k2(1)
        w2_k2 = wL_div_k2(2)
        S_div_k2 = q2_mul(
            inv_th_k2,
            q2_add(q2_mul(lam_ratio[1], q2_sq(w1_k2)), q2_mul(lam_ratio[2], q2_sq(w2_k2))),
        )
        s3_sum = Q2Box(0, 0)
        for L in range(3, N_W + 1):
            s3_sum = q2_add(s3_sum, q2_mul(lam_ratio[L], q2_sq(wL_div_k2(L))))
        S_div_k2 = q2_add(q2_add(S_div_k2, q2_mul(k2, s3_sum)), Q2Box(0, S_Ltail_div_k2.hi))

        S_perp = q2_mul(k2, S_div_k2)
        ratio_raw = q2_sub(one, q2_div(q2_mul(k_iv, Ms_iv), Q2_TWO_PI_SQ))
        ratio_pos = Q2Box(max(0, ratio_raw.lo), max(0, ratio_raw.hi))
        D_eff = q2_sub(q2_sq(w0), q2_mul(ratio_pos, S_perp))

        h_hat = q2_add(h1_hat_series(k_iv), h2_hat_iv(k_iv))
        F_val = q2_sub(
            q2_add(
                q2_sub(
                    q2_mul(q2_mul(Q2_TWO_PI_SQ, k_iv), q2_mul(q2_add(w0, al), g1)),
                    q2_mul(q2_mul(Q2_TWO_PI_SQ, ratio_raw), q2_mul(k_iv, S_div_k2)),
                ),
                q2_mul(Ms_iv, q2_sq(al)),
            ),
            q2_mul(h_hat, D_eff),
        )
        return D_eff, F_val

    stack = [(0, k0_iv.lo, 0)]
    bins_low = 0
    min_F_lo = None
    min_Deff_lo = None
    while stack:
        ka, kb, dp = stack.pop()
        D_eff, F_val = eval_F_D(Q2Box(ka, kb))
        if D_eff.lo > 0 and F_val.lo > 0:
            bins_low += 1
            min_F_lo = F_val.lo if min_F_lo is None else min(min_F_lo, F_val.lo)
            min_Deff_lo = D_eff.lo if min_Deff_lo is None else min(min_Deff_lo, D_eff.lo)
        else:
            q2_check(dp < 24, f"V2 SM low-k failed on [{q2_fmt(ka)}, {q2_fmt(kb)}]")
            km = (ka + kb) >> 1
            stack.append((km, kb, dp + 1))
            stack.append((ka, km, dp + 1))

    D_s, F_s = eval_F_D(Q2Box(k0_iv.lo, k0_iv.hi))
    q2_check(D_s.lo > 0 and F_s.lo > 0, "V2 SM sliver failed")

    K_tail_r = (12, 1)
    q2_check(q2_rcmp(q2_rmul(a, K_tail_r), (9, 1)) <= 0, "V2 a * K_tail <= 9")
    if c2[0] > 0:
        q2_check(q2_rcmp(q2_rmul(K_tail_r, K_tail_r), q2_rmul((2, 1), s2)) > 0, "V2 K_tail^2 > 2*s2")
    K_tail_iv = q2_box(K_tail_r)
    tail_hi = q2_add(
        q2_mul(Q2_TWO_PI_SQ, q2_box(c1)),
        q2_div(q2_imult(q2_mul(Q2_PI, q2_box(c1)), 12), q2_sq(q2_mul(a_iv, K_tail_iv))),
    )
    if c2[0] > 0:
        tail_hi = q2_add(tail_hi, q2_mul(q2_mul(c2_iv, K_tail_iv), q2_exp_neg_pt(q2_div(q2_sq(K_tail_iv), four_s2_iv))))
    q2_check(tail_hi.hi < Q2_TWO_PI_SQ.lo, "V2 SM high-k tail failed")

    stack_h = [(k0_iv.lo, K_tail_iv.hi, 0)]
    bins_high = 0
    min_gap_hi = None
    while stack_h:
        ka, kb, dp = stack_h.pop()
        k_bin = Q2Box(ka, kb)
        kh = q2_mul(k_bin, q2_add(h1_hat_series(k_bin), h2_hat_iv(k_bin)))
        gap = q2_sub(Q2_TWO_PI_SQ, kh)
        if gap.lo > 0:
            bins_high += 1
            min_gap_hi = gap.lo if min_gap_hi is None else min(min_gap_hi, gap.lo)
        else:
            q2_check(dp < 22, f"V2 SM high-k failed on [{q2_fmt(ka)}, {q2_fmt(kb)}]")
            km = (ka + kb) >> 1
            stack_h.append((km, kb, dp + 1))
            stack_h.append((ka, km, dp + 1))

    print(
        f"[V2 Module 2] Sherman-Morrison PASS ({q2_elapsed(monotonic_ns() - t0)}): "
        f"bins={bins_low}+{bins_high}, min_F>={q2_fmt(min_F_lo, 6)}, "
        f"min_Deff>={q2_fmt(min_Deff_lo, 6)}, high_gap>={q2_fmt(min_gap_hi, 5)}",
        flush=True,
    )
    return {"bins_low": bins_low, "bins_high": bins_high, "min_F_lo": min_F_lo, "min_Deff_lo": min_Deff_lo}


# ============================================================================
# MODULE 3: VIRIALS, BALL MOMENTS, RIESZ ADMISSIBILITY
# ============================================================================
class Q2Jet:
    __slots__ = ("c",)

    def __init__(self, c):
        self.c = c


def q2_jmul(a, b):
    ac, bc = a.c, b.c
    return Q2Jet((
        q2_mul(ac[0], bc[0]),
        q2_add(q2_mul(ac[0], bc[1]), q2_mul(ac[1], bc[0])),
        q2_add(q2_add(q2_mul(ac[0], bc[2]), q2_imult(q2_mul(ac[1], bc[1]), 2)), q2_mul(ac[2], bc[0])),
        q2_add(
            q2_add(q2_mul(ac[0], bc[3]), q2_imult(q2_mul(ac[1], bc[2]), 3)),
            q2_add(q2_imult(q2_mul(ac[2], bc[1]), 3), q2_mul(ac[3], bc[0])),
        ),
        q2_add(
            q2_add(q2_mul(ac[0], bc[4]), q2_imult(q2_mul(ac[1], bc[3]), 4)),
            q2_add(
                q2_imult(q2_mul(ac[2], bc[2]), 6),
                q2_add(q2_imult(q2_mul(ac[3], bc[1]), 4), q2_mul(ac[4], bc[0])),
            ),
        ),
        q2_add(
            q2_add(q2_mul(ac[0], bc[5]), q2_imult(q2_mul(ac[1], bc[4]), 5)),
            q2_add(
                q2_add(q2_imult(q2_mul(ac[2], bc[3]), 10), q2_imult(q2_mul(ac[3], bc[2]), 10)),
                q2_add(q2_imult(q2_mul(ac[4], bc[1]), 5), q2_mul(ac[5], bc[0])),
            ),
        ),
    ))


def q2_poly_du2(poly):
    n = len(poly)
    out = [(0, 1)] * (n + 1)
    for k, c in enumerate(poly):
        if k > 0:
            out[k - 1] = q2_radd(out[k - 1], q2_rmul((k, 1), c))
        out[k + 1] = q2_rsub(out[k + 1], q2_rmul((2, 1), c))
    return out


def q2_L1_cs(poly):
    n = len(poly)
    even_moms = [(1, 2)]
    for j in range(1, n + 2):
        even_moms.append(q2_rmul(even_moms[-1], (2 * j - 1, 2)))
    s_even = (0, 1)
    s_odd = (0, 1)
    for i, ci in enumerate(poly):
        if ci[0] == 0:
            continue
        for j, cj in enumerate(poly):
            if cj[0] == 0:
                continue
            prod = q2_rmul(ci, cj)
            if ((i + j) & 1) == 0:
                s_even = q2_radd(s_even, q2_rmul(prod, even_moms[(i + j) >> 1]))
            else:
                k = (i + j - 1) >> 1
                s_odd = q2_radd(s_odd, q2_rmul(prod, (q2_fact(k), 2)))
    int_p2 = q2_add(q2_mul(q2_box(s_even), Q2_SQRT_PI), q2_box(s_odd))
    return q2_sqrt(q2_mul(q2_idiv(Q2_SQRT_PI, 2), int_p2))


def q2_build_df_tabs():
    tiers = ((2, 50), (4, 92), (6, 136))
    K_asy = 11
    tables = {}
    for m in (3, 4, 5, 6):
        tier_data = []
        for ymax, nser in tiers:
            n1 = nser + 1
            ratio_chk = q2_mk(2 * ymax * ymax * (m + n1 + 1), n1 * (2 * n1 + 3))
            q2_check(q2_rcmp(ratio_chk, (1, 2)) < 0, f"V2 df_{m} tail ratio")
            tail_r = q2_mk(2 * 2 * n1 * q2_fact(m + n1) * (4 ** n1) * (ymax ** (2 * n1 - 1)), q2_fact(2 * n1 + 1))
            tier_data.append((ymax << Q2_BITS, nser, q2_box(tail_r).hi))
        N_max = tiers[-1][1]
        lip = q2_box((4 * q2_fact(m + 1), 3))
        t1_c = q2_box((-4 * q2_fact(m + 1), 3))
        step_num = [0, 0] + [2 * (m + n) for n in range(2, N_max + 1)]
        step_den = [1, 1] + [(n - 1) * (2 * n + 1) for n in range(2, N_max + 1)]
        asy_c = [
            (j, q2_box(q2_mk(((-1) ** m) * (-(2 * j + 2)) * q2_fact(2 * j), q2_fact(j - m) * (2 ** (2 * j + 1)))))
            for j in range(m, K_asy)
        ]
        poly = [(0, 1)] * (2 * m) + [(1, 1)]
        for _ in range(2 * K_asy):
            poly = q2_poly_du2(poly)
        L1_0 = q2_L1_cs(poly)
        L1_u = q2_L1_cs([(0, 1)] + poly)
        tables[m] = {
            "tiers": tier_data, "t1_lo": t1_c.lo, "t1_hi": t1_c.hi,
            "step_num": step_num, "step_den": step_den, "lip": lip,
            "K_asy": K_asy, "asy_c": asy_c, "L1_0": L1_0, "L1_u": L1_u,
            "pow2_2K": q2_box(1 << (2 * K_asy)),
        }
    return tables


Q2_DF_TAB = q2_build_df_tabs()


def q2_eval_df_m(m, y_b):
    tb = Q2_DF_TAB[m]
    six = 6 << Q2_BITS
    if y_b.hi <= six:
        ym = (y_b.lo + y_b.hi) >> 1
        hy = (y_b.hi - y_b.lo + 1) >> 1
        y2_lo = (ym * ym) >> Q2_BITS
        y2_hi = y2_lo + 1
        for ymax_d, nser, tail_hi in tb["tiers"]:
            if ym <= ymax_d:
                break
        t_lo = ((tb["t1_lo"] * ym) >> Q2_BITS) - 1
        t_hi = ((tb["t1_hi"] * ym) >> Q2_BITS) + 1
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
                t_lo = ((a_lo * num * y2_lo) >> Q2_BITS) // den
                t_hi = q2_cdiv(-((-(a_hi * num * y2_hi)) >> Q2_BITS), den)
            elif a_hi <= 0:
                t_lo = ((a_lo * num * y2_hi) >> Q2_BITS) // den
                t_hi = q2_cdiv(-((-(a_hi * num * y2_lo)) >> Q2_BITS), den)
            else:
                t_lo = ((a_lo * num * y2_hi) >> Q2_BITS) // den
                t_hi = q2_cdiv(-((-(a_hi * num * y2_hi)) >> Q2_BITS), den)
            s_lo += t_lo
            s_hi += t_hi
        err = tail_hi + ((tb["lip"].hi * hy) >> Q2_BITS) + 1
        return Q2Box(s_lo - err, s_hi + err)
    if y_b.lo >= six:
        inv_y = q2_div(Q2Box(Q2_ONE), y_b)
        inv_y2 = q2_sq(inv_y)
        s = Q2Box(0, 0)
        p = q2_pow(inv_y, 2 * m + 3)
        for idx, (_, cj) in enumerate(tb["asy_c"]):
            if idx > 0:
                p = q2_mul(p, inv_y2)
            s = q2_add(s, q2_mul(cj, p))
        K = tb["K_asy"]
        rem = q2_div(
            q2_add(q2_mul(tb["L1_u"], q2_pow(inv_y, 2 * K + 1)), q2_mul(tb["L1_0"], q2_pow(inv_y, 2 * K + 2))),
            tb["pow2_2K"],
        )
        return Q2Box(s.lo - rem.hi, s.hi + rem.hi)
    return q2_join(q2_eval_df_m(m, Q2Box(y_b.lo, six)), q2_eval_df_m(m, Q2Box(six, y_b.hi)))


def q2_gauss_moms(a_b, b_b):
    sa = q2_sqrt(a_b)
    I = [None] * 10
    I[0] = q2_mul(q2_div(Q2_SQRT_PI, q2_imult(sa, 2)), q2_erf_pos(q2_mul(sa, b_b)))
    eb = q2_exp_neg(q2_mul(a_b, q2_sq(b_b)))
    two_a = q2_imult(a_b, 2)
    I[1] = q2_div(q2_sub(Q2Box(Q2_ONE), eb), two_a)
    bp = b_b
    for m in range(2, 10):
        I[m] = q2_div(q2_sub(q2_imult(I[m - 2], m - 1), q2_mul(bp, eb)), two_a)
        bp = q2_mul(bp, b_b)
    return I


def q2_l1_d4_batch(a_list, c_list, p_list, is_L1, segs):
    one = Q2Box(Q2_ONE, Q2_ONE)
    weights = []
    alphas = []
    for a_r, c_r in zip(a_list, c_list):
        a_iv = q2_box(a_r)
        a2_iv = q2_sq(a_iv)
        sa = q2_sqrt(a_iv)
        denom = q2_mul(a2_iv, sa) if is_L1 else q2_mul(q2_mul(a2_iv, a_iv), sa)
        weights.append(q2_div(q2_box(c_r), denom))
        alphas.append(q2_box(q2_rdiv((1, 4), a_r)))

    def exp_jet(al, k_iv):
        k2 = q2_sq(k_iv)
        e = q2_exp_neg(q2_mul(al, k2))
        u = q2_imult(q2_mul(al, k_iv), 2)
        al2 = q2_sq(al)
        u2 = q2_sq(u)
        u4 = q2_sq(u2)
        return (
            e,
            q2_mul(q2_neg(u), e),
            q2_mul(q2_sub(u2, q2_imult(al, 2)), e),
            q2_mul(q2_mul(q2_neg(u), q2_sub(u2, q2_imult(al, 6))), e),
            q2_mul(q2_add(q2_sub(u4, q2_imult(q2_mul(al, u2), 12)), q2_imult(al2, 12)), e),
            q2_mul(
                q2_mul(q2_neg(u), q2_add(q2_sub(u4, q2_imult(q2_mul(al, u2), 20)), q2_imult(al2, 60))),
                e,
            ),
        )

    def kp_jet(p, k_iv):
        cs = []
        for r in range(6):
            if r > p:
                cs.append(Q2Box(0, 0))
            else:
                coef = 1
                for j in range(r):
                    coef *= p - j
                cs.append(q2_imult(q2_pow(k_iv, p - r), coef))
        return Q2Jet(tuple(cs))

    totals = {p: Q2Box(0, 0) for p in p_list}
    for k_start, k_end, n_bins in segs:
        dk_iv = q2_box((k_end - k_start, n_bins))
        hk2_iv = q2_sq(q2_idiv(dk_iv, 2))
        span = k_end - k_start
        for j in range(n_bins):
            ka = q2_box(q2_radd((k_start, 1), (j * span, n_bins)))
            kb = q2_box(q2_radd((k_start, 1), ((j + 1) * span, n_bins)))
            k_bin = Q2Box(ka.lo, kb.hi)
            km = q2_box(q2_radd((k_start, 1), ((2 * j + 1) * span, 2 * n_bins)))
            Um = [Q2Box(0, 0)] * 6
            Ub = [Q2Box(0, 0)] * 6
            for w_iv, al_iv in zip(weights, alphas):
                jm = exp_jet(al_iv, km)
                jb = exp_jet(al_iv, k_bin)
                for r in range(6):
                    Um[r] = q2_add(Um[r], q2_mul(w_iv, jm[r]))
                    Ub[r] = q2_add(Ub[r], q2_mul(w_iv, jb[r]))
            Um2 = q2_jmul(Q2Jet(tuple(Um)), Q2Jet(tuple(Um)))
            Ub2 = q2_jmul(Q2Jet(tuple(Ub)), Q2Jet(tuple(Ub)))
            for p in p_list:
                f4_m = q2_jmul(kp_jet(p, km), Um2).c[4]
                f5_b = q2_jmul(kp_jet(p, k_bin), Ub2).c[5]
                inc = q2_add(q2_mul(Q2Box(q2_mag(f4_m)), dk_iv), q2_mul(Q2Box(q2_mag(f5_b)), hk2_iv))
                totals[p] = q2_add(totals[p], Q2Box(inc.hi))

    K_cut = segs[-1][1]
    q2_check(K_cut >= 1, "V2 K_cut >= 1")
    K2_iv = q2_sq(q2_box(K_cut))
    al_min = min(alphas, key=lambda x: x.lo)
    B_u = [Q2Box(0, 0)] * 5
    for w_iv, al_iv in zip(weights, alphas):
        aw = Q2Box(q2_mag(w_iv))
        am = Q2Box(al_iv.hi)
        am2 = q2_sq(am)
        am3 = q2_mul(am2, am)
        am4 = q2_sq(am2)
        e_half = q2_exp_neg_pt(q2_mul(q2_idiv(Q2Box(al_iv.lo), 2), K2_iv))
        Br = (
            one,
            q2_imult(am, 2),
            q2_add(q2_imult(am2, 4), q2_imult(am, 2)),
            q2_add(q2_imult(am3, 8), q2_imult(am2, 12)),
            q2_add(q2_add(q2_imult(am4, 16), q2_imult(am3, 48)), q2_imult(am2, 12)),
        )
        for r in range(5):
            B_u[r] = q2_add(B_u[r], q2_mul(q2_mul(aw, Br[r]), e_half))
    C_u2 = []
    for r in range(5):
        acc = Q2Box(0, 0)
        for j in range(r + 1):
            acc = q2_add(acc, q2_imult(q2_mul(B_u[j], B_u[r - j]), q2_binom(r, j)))
        C_u2.append(acc)
    beta_int = Q2Box(al_min.lo)
    out = {}
    for p in p_list:
        C_k = [q2_box(q2_fact(p) // q2_fact(p - r)) if r <= p else Q2Box(0, 0) for r in range(5)]
        C_tot = Q2Box(0, 0)
        for r in range(5):
            C_tot = q2_add(C_tot, q2_imult(q2_mul(C_k[r], C_u2[4 - r]), q2_binom(4, r)))
        p_odd = (p + 4) if (((p + 4) & 1) == 1) else (p + 5)
        q_int = (p_odd - 1) >> 1
        int_tail = q2_div(q2_box(q2_fact(q_int)), q2_imult(q2_pow(beta_int, q_int + 1), 2))
        out[p] = Q2Box(q2_add(totals[p], q2_mul(C_tot, int_tail)).hi)
    return out


def q2_comb_G_lip(a_list, c_list, r_pow, is_L1, pref_iv):
    M = len(a_list)
    s = Q2Box(0, 0)
    rfac = q2_box((q2_fact(r_pow), 2))
    for i in range(M):
        for j in range(i, M):
            mult = 1 if i == j else 2
            cc = q2_rmul((mult, 1), q2_rmul(c_list[i], c_list[j]))
            if cc[0] == 0:
                continue
            gam_r = q2_rdiv(q2_rmul(a_list[i], a_list[j]), q2_radd(a_list[i], a_list[j]))
            ab = q2_box(q2_rmul(a_list[i], a_list[j]))
            ab2 = q2_sq(ab)
            sab = q2_sqrt(ab)
            denom = q2_mul(ab2, sab) if is_L1 else q2_mul(q2_mul(ab2, ab), sab)
            term = q2_div(q2_mul(q2_mul(q2_box(cc), rfac), q2_pow(q2_box(q2_rmul((4, 1), gam_r)), r_pow + 1)), denom)
            s = q2_add(s, term)
    res = q2_mul(pref_iv, s)
    q2_check(res.lo >= 0, "V2 combined Lipschitz nonneg")
    return Q2Box(res.hi)


# 272-bit binary fixed-point intervals for oscillatory moments
class Q2Hi:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        q2_check(self.lo <= self.hi, "V2 Q2Hi empty")


def q2h_rat(r):
    ns = r[0] << Q2_HBITS
    return Q2Hi(ns // r[1], q2_cdiv(ns, r[1]))


def q2h_add(a, b):
    return Q2Hi(a.lo + b.lo, a.hi + b.hi)


def q2h_sub(a, b):
    return Q2Hi(a.lo - b.hi, a.hi - b.lo)


def q2h_mul(a, b):
    p1 = a.lo * b.lo
    p2 = a.lo * b.hi
    p3 = a.hi * b.lo
    p4 = a.hi * b.hi
    return Q2Hi(min(p1, p2, p3, p4) >> Q2_HBITS, -((-max(p1, p2, p3, p4)) >> Q2_HBITS))


def q2h_imult(a, k):
    if k >= 0:
        return Q2Hi(a.lo * k, a.hi * k)
    return Q2Hi(a.hi * k, a.lo * k)


def q2h_idiv(a, k):
    q2_check(k > 0, "q2h_idiv k>0")
    return Q2Hi(a.lo // k, q2_cdiv(a.hi, k))


def q2h_pow(a, n):
    out = Q2Hi(Q2_HONE, Q2_HONE)
    b = a
    k = n
    while k:
        if k & 1:
            out = q2h_mul(out, b)
        b = q2h_mul(b, b)
        k >>= 1
    return out


def q2h_to_box(a):
    sh = Q2_HBITS - Q2_BITS
    return Q2Box(a.lo >> sh, -((-a.hi) >> sh))


def q2h_exp_neg(x):
    q2_check(x.lo >= 0, "q2h_exp_neg domain")

    def pt(raw):
        y = Q2Hi(raw, raw)
        ns = 0
        while y.hi > (Q2_HONE >> 1):
            y = Q2Hi(y.lo >> 1, (y.hi + 1) >> 1)
            ns += 1
        term = Q2Hi(Q2_HONE, Q2_HONE)
        s = Q2Hi(Q2_HONE, Q2_HONE)
        lower = None
        for n in range(1, 89):
            term = q2h_idiv(q2h_mul(term, y), n)
            s = q2h_sub(s, term) if (n & 1) else q2h_add(s, term)
            if n == 87:
                lower = s.lo
        val = Q2Hi(lower, s.hi)
        q2_check(val.lo > 0, "q2h_exp_neg nonpositive")
        for _ in range(ns):
            val = q2h_mul(val, val)
        return val

    lo = pt(x.hi)
    hi = lo if x.lo == x.hi else pt(x.lo)
    return Q2Hi(lo.lo, hi.hi)


def q2h_dawson(y):
    q2_check(y.lo >= 0, "q2h_dawson domain")
    term = Q2Hi(Q2_HONE, Q2_HONE)
    s = Q2Hi(Q2_HONE, Q2_HONE)
    for n in range(1, 1600):
        term = q2h_idiv(q2h_imult(q2h_mul(term, y), 2 * n - 1), n * (2 * n + 1))
        s = q2h_add(s, term)
        if ((n + 1) << Q2_HBITS) > 2 * y.hi + (10 << Q2_HBITS) and term.hi <= 2:
            return Q2Hi(s.lo, s.hi + term.hi + 2)
    raise RuntimeError("q2h_dawson did not converge")


Q2_OSC_CACHE = {}


def q2_osc_mom(pow_k, beta_r):
    key = (pow_k, beta_r)
    if key in Q2_OSC_CACHE:
        return Q2_OSC_CACHE[key]
    y = q2h_rat(q2_rdiv((1, 1), beta_r))
    f = q2h_mul(q2h_mul(y, q2h_exp_neg(y)), q2h_dawson(y))
    moms = [(Q2Hi(0, 0), f), (q2h_sub(q2h_idiv(y, 2), q2h_mul(y, f)), Q2Hi(0, 0))]
    for n in range(1, pow_k + 2):
        r0, i0 = moms[n - 1]
        r1, i1 = moms[n]
        ny2 = q2h_idiv(q2h_imult(y, n), 2)
        moms.append((
            q2h_sub(q2h_mul(ny2, r0), q2h_mul(y, i1)),
            q2h_add(q2h_mul(ny2, i0), q2h_mul(y, r1)),
        ))
    N_p = q2h_idiv(q2h_imult(q2h_pow(y, (pow_k + 1) >> 1), q2_fact((pow_k - 1) >> 1)), 2)
    N_p2 = q2h_idiv(q2h_imult(q2h_pow(y, (pow_k + 3) >> 1), q2_fact((pow_k + 1) >> 1)), 2)
    ans = q2h_add(
        q2h_add(
            q2h_sub(q2h_sub(q2h_idiv(N_p, 2), q2h_idiv(moms[pow_k][0], 2)), moms[pow_k + 1][1]),
            q2h_idiv(N_p2, 2),
        ),
        q2h_idiv(moms[pow_k + 2][0], 2),
    )
    q2_check(ans.lo > 0, "V2 osc_mom nonpositive")
    out = q2h_to_box(ans)
    Q2_OSC_CACHE[key] = out
    return out


def q2_fourier_B(a_list, c_list, pow_k, is_L1):
    b = []
    for a_r, c_r in zip(a_list, c_list):
        a_iv = q2_box(a_r)
        a2_iv = q2_sq(a_iv)
        sa = q2_sqrt(a_iv)
        denom = q2_mul(a2_iv, sa) if is_L1 else q2_mul(q2_mul(a2_iv, a_iv), sa)
        b.append(q2_div(q2_box(c_r), denom))
    total = Q2Box(0, 0)
    M = len(a_list)
    for i in range(M):
        for j in range(i, M):
            mult = 1 if i == j else 2
            beta_r = q2_rdiv(q2_radd(a_list[i], a_list[j]), q2_rmul((4, 1), q2_rmul(a_list[i], a_list[j])))
            total = q2_add(total, q2_imult(q2_mul(q2_mul(b[i], b[j]), q2_osc_mom(pow_k, beta_r)), mult))
    q2_check(total.lo > 0, "V2 fourier_B nonpositive")
    return total


def q2_run_package(pkg):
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
    q2_check(M1 >= 1 and M2 >= 1 and len(c1) == M1 and len(c2) == M2, "V2 virial array lengths")
    q2_check(all(a1[i][0] > 0 for i in range(M1)) and all(q2_rcmp(a1[i], a1[i + 1]) < 0 for i in range(M1 - 1)), "V2 a1 increasing")
    q2_check(all(v[0] > 0 for v in a2) and all(v[0] > 0 for v in c2), "V2 a2/c2 positive")

    one = Q2Box(Q2_ONE, Q2_ONE)
    if c2_sub[0] > 0:
        q2_check(s2_sub[0] > 0, "V2 s2 > 0")
        s2_iv = q2_box(s2_sub)
        s2_over_pi = q2_div(s2_iv, Q2_PI)
        s2_pi_32 = q2_mul(s2_over_pi, q2_sqrt(s2_over_pi))
        r_in_iv = q2_mul(q2_box(q2_rmul(q2_rmul(c2_sub, q2_rpow(a_sub, 4)), s2_sub)), s2_pi_32)
        r_out_iv = q2_div(q2_mul(q2_mul(q2_box(q2_rmul((4, 1), c2_sub)), q2_sq(Q2_E_INV)), q2_sqrt(s2_iv)), q2_mul(Q2_PI, Q2_SQRT_PI))
        phi_in_lo = min(q2_sub(q2_sub(one, q2_box(c1_sub)), r_in_iv).lo, q2_sub(one, r_out_iv).lo)
        phi_mid_lo = q2_sub(one, r_out_iv).lo
    else:
        s2_iv = None
        s2_pi_32 = None
        phi_in_lo = q2_sub(one, q2_box(c1_sub)).lo
        phi_mid_lo = Q2_ONE
    q2_check(phi_in_lo > 0 and phi_mid_lo > 0, "V2 phi_min positive")

    # 3.1 P_mon(u) > 0
    lead_mon = q2_rmul(c1[0], a1[0])
    q2_check(lead_mon[0] > 0, "V2 c1[0]*a1[0] > 0")
    lead_iv = q2_box(lead_mon)
    da1 = [q2_rsub(a1[j], a1[0]) for j in range(M1)]
    ca1 = [q2_rmul(c1[j], a1[j]) for j in range(M1)]
    da1_iv = [q2_box(d) for d in da1]
    ca1_iv = [q2_box(v) for v in ca1]
    neg_ca1_da1_iv = [q2_box(q2_rneg(q2_rmul(ca1[j], da1[j]))) for j in range(M1)]

    U_mon = 10
    while True:
        neg_sum = Q2Box(0, 0)
        for j in range(1, M1):
            if ca1[j][0] < 0:
                neg_sum = q2_add(neg_sum, q2_mul(q2_box(q2_rneg(ca1[j])), q2_exp_neg_pt(q2_box(q2_rmul(da1[j], (U_mon, 1))))))
        if neg_sum.hi < (lead_iv.lo >> 1):
            break
        U_mon *= 2
        q2_check(U_mon <= 10000, "V2 U_mon search failed")

    stack_m = [(0, U_mon << Q2_BITS, 0)]
    bins_mon = 0
    min_Pmon = None
    while stack_m:
        ua, ub, dp = stack_m.pop()
        u_iv = Q2Box(ua, ub)
        um = Q2Box((ua + ub) >> 1)
        hu = Q2Box((ub - ua + 1) >> 1)
        val_m = lead_iv
        dval = Q2Box(0, 0)
        for j in range(1, M1):
            val_m = q2_add(val_m, q2_mul(ca1_iv[j], q2_exp_neg_pt(q2_mul(da1_iv[j], um))))
            dval = q2_add(dval, q2_mul(neg_ca1_da1_iv[j], q2_exp_neg(q2_mul(da1_iv[j], u_iv))))
        rad = q2_mul(Q2Box(q2_mag(dval)), hu).hi
        val = Q2Box(val_m.lo - rad, val_m.hi + rad)
        if val.lo > 0:
            bins_mon += 1
            min_Pmon = val.lo if min_Pmon is None else min(min_Pmon, val.lo)
        else:
            q2_check(dp < 26, f"V2 P_mon failed on [{q2_fmt(ua)}, {q2_fmt(ub)}]")
            mid = (ua + ub) >> 1
            stack_m.append((mid, ub, dp + 1))
            stack_m.append((ua, mid, dp + 1))

    # 3.2 Exact ball moments m00 and ex_ball_k2
    q94 = q2_box((9, 4))
    q316 = q2_box((3, 16))
    q16_9 = q2_box((16, 9))

    def ball_int(a_r, poly_x, b_r):
        I = q2_gauss_moms(q2_box(a_r), q2_box(b_r))
        a_iv = q2_box(a_r)
        ans = Q2Box(0, 0)
        for p, coeff in enumerate(poly_x):
            if coeff[0] == 0:
                continue
            term = q2_add(q2_sub(q2_imult(I[2 * p + 2], 3), q2_mul(q94, I[2 * p + 3])), q2_mul(q316, I[2 * p + 5]))
            ans = q2_add(ans, q2_mul(q2_mul(q2_box(coeff), q2_pow(a_iv, p)), term))
        return ans

    a1_dot_c1 = Q2Box(0, 0)
    for a_r, c_r in zip(a1, c1):
        a1_dot_c1 = q2_add(a1_dot_c1, q2_mul(q2_box(c_r), q2_mul(q16_9, ball_int(a_r, [(1, 1), (-2, 1)], (2, 1)))))

    a2_dot_c2 = Q2Box(0, 0)
    for a_r, c_r in zip(a2, c2):
        if q2_rcmp(q2_rmul((8, 1), a_r), (1, 1)) <= 0:
            val = q2_mul(q16_9, ball_int(a_r, [(1, 1), (-8, 3), (4, 3)], (2, 1)))
        else:
            s_sw = q2_sqrt(q2_div(one, q2_box(q2_rmul((2, 1), a_r))))
            I_sw = q2_gauss_moms(q2_box(a_r), s_sw)
            I_2 = q2_gauss_moms(q2_box(a_r), q2_box(2))
            a_iv = q2_box(a_r)

            def piece(I_arr, poly_x):
                res = Q2Box(0, 0)
                for p, coeff in enumerate(poly_x):
                    term = q2_add(q2_sub(q2_imult(I_arr[2 * p + 2], 3), q2_mul(q94, I_arr[2 * p + 3])), q2_mul(q316, I_arr[2 * p + 5]))
                    res = q2_add(res, q2_mul(q2_mul(q2_box(coeff), q2_pow(a_iv, p)), term))
                return res

            val = q2_mul(
                q16_9,
                q2_add(
                    piece(I_sw, [(1, 1), (-8, 3), (4, 3)]),
                    piece([q2_sub(I_2[m], I_sw[m]) for m in range(10)], [(1, 2), (-2, 3), (-2, 3)]),
                ),
            )
        a2_dot_c2 = q2_add(a2_dot_c2, q2_mul(q2_box(c_r), val))

    c1B1c1 = q2_mul(Q2_TWO_PI, q2_fourier_B(a1, c1, 1, True))
    c2B2c2 = q2_mul(q2_idiv(Q2_PI, 12), q2_fourier_B(a2, c2, 5, False))
    eight_pi_5 = q2_idiv(q2_imult(Q2_PI, 8), 5)
    four_pi_7 = q2_idiv(q2_imult(Q2_PI, 4), 7)
    Delta1 = q2_mul(eight_pi_5, q2_sub(q2_imult(a1_dot_c1, 2), c1B1c1))
    Delta2 = q2_mul(four_pi_7, q2_sub(q2_imult(a2_dot_c2, 2), c2B2c2))
    m00 = q2_sub(q2_sub(q2_div(q2_box(16), q2_imult(Q2_PI, 3)), Delta1), Delta2)

    c1B1k2 = q2_mul(Q2_TWO_PI, q2_fourier_B(a1, c1, 3, True))
    c2B2k2 = q2_mul(q2_idiv(Q2_PI, 12), q2_fourier_B(a2, c2, 7, False))
    ex_ball_k2 = q2_add(q2_mul(eight_pi_5, c1B1k2), q2_mul(four_pi_7, c2B2k2))

    # 3.3 Derivative norms n2 and hess2 (adaptive refinement on high-curvature bins)
    U_n = 260
    a1_min_r = a1[0]
    q2_check(q2_rcmp(q2_rmul(a1_min_r, (U_n, 1)), (6, 1)) > 0, "V2 U_n tail")
    a1_iv = [q2_box(a_r) for a_r in a1]

    def eval_gk(k, u_iv):
        s = Q2Box(0, 0)
        c2k1 = q2_box(2 * k + 1)
        for idx in range(M1):
            au = q2_mul(a1_iv[idx], u_iv)
            coef = q2_box(q2_rmul(c1[idx], q2_rpow(q2_rneg(a1[idx]), k)))
            s = q2_add(s, q2_mul(q2_mul(coef, q2_sub(c2k1, q2_imult(au, 2))), q2_exp_neg(au)))
        return s

    u_nodes = [(0, 1)]
    for j in range(1, 65):
        u_nodes.append(q2_rmul((j ** 3, 64 ** 3), (1, 2)))
    for j in range(1, 49):
        u_nodes.append(q2_radd((1, 2), q2_rmul((j ** 2, 48 ** 2), (9, 2))))
    for j in range(1, 33):
        u_nodes.append(q2_radd((5, 1), q2_rmul((j ** 2, 32 ** 2), (U_n - 5, 1))))

    n2_pt_lo = 0
    stack_n2 = []
    for i in range(len(u_nodes) - 1):
        ua_i = q2_box(u_nodes[i]).lo
        ub_i = q2_box(u_nodes[i + 1]).hi
        stack_n2.append((ua_i, ub_i, 0))
        um = Q2Box((ua_i + ub_i) >> 1)
        g1_m = eval_gk(1, um)
        rad_m = q2_add(q2_imult(g1_m, 2), q2_imult(q2_mul(um, eval_gk(2, um)), 4))
        n2_pt_lo = max(n2_pt_lo, q2_abs(q2_imult(g1_m, 2)).lo, q2_abs(rad_m).lo)
    n2_thresh = n2_pt_lo + (n2_pt_lo >> 5) + (Q2_ONE >> 10)

    n2_hi = 0
    while stack_n2:
        ua_i, ub_i, dp = stack_n2.pop()
        u_iv = Q2Box(ua_i, ub_i)
        um = Q2Box((ua_i + ub_i) >> 1)
        hu = Q2Box((ub_i - ua_i + 1) >> 1)
        g1_m = eval_gk(1, um)
        g2_iv = eval_gk(2, u_iv)
        rad1 = q2_mul(Q2Box(q2_mag(g2_iv)), hu).hi
        g1 = Q2Box(g1_m.lo - rad1, g1_m.hi + rad1)
        g3_iv = eval_gk(3, u_iv)
        rad_m = q2_add(q2_imult(g1_m, 2), q2_imult(q2_mul(um, eval_gk(2, um)), 4))
        rad_d = q2_mul(Q2Box(q2_mag(q2_add(q2_imult(g2_iv, 6), q2_imult(q2_mul(u_iv, g3_iv), 4)))), hu)
        rad_iv = Q2Box(rad_m.lo - rad_d.hi, rad_m.hi + rad_d.hi)
        bin_hi = max(q2_mag(q2_imult(g1, 2)), q2_mag(rad_iv))
        if bin_hi <= n2_thresh or dp >= 8:
            if bin_hi > n2_hi:
                n2_hi = bin_hi
        else:
            mid_i = (ua_i + ub_i) >> 1
            stack_n2.append((mid_i, ub_i, dp + 1))
            stack_n2.append((ua_i, mid_i, dp + 1))

    U_n_iv = q2_box(U_n)
    t_n2 = Q2Box(0, 0)
    for a_r, c_r in zip(a1, c1):
        a_iv = q2_box(a_r)
        ac = q2_box(q2_rabs(c_r))
        eU = q2_exp_neg_pt(q2_mul(a_iv, U_n_iv))
        au = q2_mul(a_iv, U_n_iv)
        g1_t = q2_mul(q2_mul(q2_mul(ac, a_iv), q2_add(q2_box(3), q2_imult(au, 2))), eU)
        g2_t = q2_mul(q2_mul(q2_mul(ac, q2_sq(a_iv)), q2_add(q2_box(5), q2_imult(au, 2))), eU)
        t_n2 = q2_add(t_n2, q2_add(q2_imult(g1_t, 2), q2_imult(q2_mul(U_n_iv, g2_t), 4)))
    n2_iv = Q2Box(max(n2_hi, t_n2.hi))
    hess2_r = (0, 1)
    for a_r, c_r in zip(a2, c2):
        hess2_r = q2_radd(hess2_r, q2_rmul(c_r, q2_rmul((22, 3), a_r)))
    hess2_iv = q2_box(hess2_r)

    # 3.4 Riesz admissibility K_R'(s) < 0 on (0, inf) for all R >= R_min
    s_in_iv = q2_box(q2_rdiv(a_sub, R_min))
    R_min_iv = q2_box(R_min)
    if c2_sub[0] > 0:
        s_pk_iv = q2_div(q2_sqrt(q2_box(q2_rdiv((2, 1), s2_sub))), R_min_iv)
        q2_check(s_in_iv.hi < s_pk_iv.lo, "V2 a^2 * s2 < 2 required")
    else:
        s_pk_iv = None

    def phi_min_on(s_iv):
        if c2_sub[0] > 0 and s_iv.lo > s_pk_iv.hi:
            rs = q2_mul(R_min_iv, Q2Box(s_iv.lo))
            x = q2_mul(s2_iv, q2_sq(rs))
            q2_check(x.lo > (2 << Q2_BITS), "V2 x > 2 past s_pk")
            eps_hi = q2_mul(q2_mul(q2_mul(q2_mul(q2_box(c2_sub), q2_pow(rs, 4)), s2_iv), s2_pi_32), q2_exp_neg_pt(x)).hi
            return Q2Box(max(0, Q2_ONE - eps_hi))
        if s_iv.lo > s_in_iv.hi:
            return Q2Box(phi_mid_lo)
        return Q2Box(phi_in_lo)

    k2_fac_r = q2_rdiv(al_th, q2_rmul(R_min, R_min))
    k2_fac_iv = q2_box(k2_fac_r)
    pairs1 = []
    for i in range(M1):
        for j in range(i, M1):
            mult = 1 if i == j else 2
            cc = q2_rmul((mult, 1), q2_rmul(c1[i], c1[j]))
            if cc[0] == 0:
                continue
            gam_r = q2_rdiv(q2_rmul(a1[i], a1[j]), q2_radd(a1[i], a1[j]))
            gam_iv = q2_box(gam_r)
            sg = q2_sqrt(gam_iv)
            ab = q2_box(q2_rmul(a1[i], a1[j]))
            denom = q2_mul(q2_sq(ab), q2_sqrt(ab))
            pref1 = q2_mul(
                eight_pi_5,
                q2_mul(q2_div(q2_mul(q2_imult(Q2_PI, 16), q2_mul(q2_pow(gam_iv, 4), sg)), denom), q2_box(cc)),
            )
            pref1_k2 = q2_mul(q2_imult(gam_iv, 4), q2_mul(k2_fac_iv, pref1))
            pairs1.append((sg, pref1, pref1_k2))

    pairs2 = []
    for i in range(M2):
        for j in range(i, M2):
            mult = 1 if i == j else 2
            cc = q2_rmul((mult, 1), q2_rmul(c2[i], c2[j]))
            if cc[0] == 0:
                continue
            gam_r = q2_rdiv(q2_rmul(a2[i], a2[j]), q2_radd(a2[i], a2[j]))
            gam_iv = q2_box(gam_r)
            sg = q2_sqrt(gam_iv)
            ab = q2_box(q2_rmul(a2[i], a2[j]))
            denom = q2_imult(q2_mul(q2_mul(q2_sq(ab), ab), q2_sqrt(ab)), 3)
            pref2 = q2_mul(
                four_pi_7,
                q2_mul(q2_div(q2_mul(q2_imult(Q2_PI, 32), q2_mul(q2_pow(gam_iv, 6), sg)), denom), q2_box(cc)),
            )
            pref2_k2 = q2_mul(q2_imult(gam_iv, 4), q2_mul(k2_fac_iv, pref2))
            pairs2.append((sg, pref2, pref2_k2))

    pi2 = q2_sq(Q2_PI)
    L_G1 = q2_comb_G_lip(a1, c1, 4, True, q2_idiv(pi2, 15))
    L_G2 = q2_comb_G_lip(a2, c2, 6, False, q2_idiv(pi2, 1008))
    L_G_inf = q2_add(L_G1, L_G2)
    L_G1k2 = q2_mul(k2_fac_iv, q2_comb_G_lip(a1, c1, 5, True, q2_idiv(pi2, 15)))
    L_G2k2 = q2_mul(k2_fac_iv, q2_comb_G_lip(a2, c2, 7, False, q2_idiv(pi2, 1008)))
    L_G_min = q2_add(L_G_inf, q2_add(L_G1k2, L_G2k2))

    # 3.4a Small-s check
    s0_r = (1, 50)
    s0_iv = q2_box(s0_r)
    s0_sq = q2_rmul(s0_r, s0_r)
    C_lin = L_G_min
    sixteen_pi_5 = q2_idiv(q2_imult(Q2_PI, 16), 5)
    eight_pi_7 = q2_idiv(q2_imult(Q2_PI, 8), 7)
    for a_r, c_r in zip(a1, c1):
        term_r = q2_rmul(q2_rabs(c_r), q2_radd(q2_rmul((6, 1), a_r), q2_rmul((4, 1), q2_rmul(q2_rmul(a_r, a_r), s0_sq))))
        C_lin = q2_add(C_lin, q2_mul(sixteen_pi_5, q2_box(term_r)))
    for a_r, c_r in zip(a2, c2):
        x0 = q2_rmul(a_r, s0_sq)
        poly0 = q2_radd(q2_radd((11, 3), q2_rmul((16, 3), x0)), q2_rmul((4, 3), q2_rmul(x0, x0)))
        term_r = q2_rmul(q2_rmul(c_r, q2_rmul((2, 1), a_r)), poly0)
        C_lin = q2_add(C_lin, q2_mul(eight_pi_7, q2_box(term_r)))
    eight_over_3pi = q2_div(q2_box(8), q2_imult(Q2_PI, 3))
    base_small_lo = q2_mul(eight_over_3pi, Q2Box(phi_in_lo))
    q2_check(q2_mul(C_lin, q2_pow(s0_iv, 4)).hi < base_small_lo.lo, "V2 Riesz small-s failed")

    # 3.4b Large-s 4-IBP tail check
    S_tail_r = (50, 1)
    S_tail_iv = q2_box(S_tail_r)
    if c2_sub[0] > 0:
        q2_check(S_tail_iv.lo > s_pk_iv.hi, "V2 S_tail > s_pk")
    base_tail_lo = q2_mul(eight_over_3pi, phi_min_on(Q2Box(S_tail_iv.lo, S_tail_iv.lo)))

    segs_t1 = [(0, 1, 240), (1, 3, 140), (3, 10, 100), (10, 26, 60), (26, 68, 40)]
    segs_t2 = [(0, 2, 180), (2, 10, 60)]
    pf1 = q2_idiv(pi2, 5)
    pf2 = q2_idiv(pi2, 336)
    l1_1 = q2_l1_d4_batch(a1, c1, [6, 7, 8, 9, 10], True, segs_t1)
    l1_2 = q2_l1_d4_batch(a2, c2, [10, 11, 12, 13, 14], False, segs_t2)
    C_t2_inf = q2_add(q2_mul(pf1, l1_1[8]), q2_mul(pf2, l1_2[12]))
    C_t1_inf = q2_add(q2_mul(pf1, l1_1[7]), q2_mul(pf2, l1_2[11]))
    C_t0_inf = q2_add(q2_mul(pf1, l1_1[6]), q2_mul(pf2, l1_2[10]))
    C_t2 = q2_add(C_t2_inf, q2_mul(k2_fac_iv, q2_add(q2_mul(pf1, l1_1[10]), q2_mul(pf2, l1_2[14]))))
    C_t1 = q2_add(C_t1_inf, q2_mul(k2_fac_iv, q2_add(q2_mul(pf1, l1_1[9]), q2_mul(pf2, l1_2[13]))))
    C_t0 = q2_add(C_t0_inf, q2_mul(k2_fac_iv, q2_add(q2_mul(pf1, l1_1[8]), q2_mul(pf2, l1_2[12]))))
    tail_v = q2_add(q2_div(C_t1, q2_sq(S_tail_iv)), q2_div(C_t0, q2_pow(S_tail_iv, 3)))
    S_sq_r = q2_rmul(S_tail_r, S_tail_r)
    for a_r, c_r in zip(a1, c1):
        q2_check(q2_rcmp(q2_rmul(a_r, S_sq_r), (3, 1)) > 0, "V2 S_tail h1 monotonicity")
        if c_r[0] < 0:
            a_iv = q2_box(a_r)
            eS = q2_exp_neg_pt(q2_mul(a_iv, q2_sq(S_tail_iv)))
            tail_v = q2_add(
                tail_v,
                q2_mul(
                    q2_mul(sixteen_pi_5, q2_box(q2_rneg(c_r))),
                    q2_mul(q2_imult(q2_mul(q2_sq(a_iv), q2_pow(S_tail_iv, 6)), 4), eS),
                ),
            )
    for a_r in a2:
        q2_check(q2_rcmp(q2_rmul(a_r, S_sq_r), (2, 1)) >= 0, "V2 S_tail h2 positivity")
    q2_check(tail_v.hi < base_tail_lo.lo, f"V2 Riesz 4-IBP tail failed: {q2_fmt(tail_v.hi)}")

    # 3.4c Adaptive bisection on [s0, S_tail]
    breaks = [s0_iv.lo, S_tail_iv.hi]
    pts_c = [s_in_iv] + ([s_pk_iv] if s_pk_iv is not None else [])
    for pt in pts_c:
        if s0_iv.lo < pt.lo and pt.hi < S_tail_iv.hi:
            breaks.extend((pt.lo, pt.hi))
    for a_r in a2:
        sw = q2_sqrt(q2_div(one, q2_box(q2_rmul((2, 1), a_r))))
        if s0_iv.lo < sw.lo and sw.hi < S_tail_iv.hi:
            breaks.extend((sw.lo, sw.hi))
    for lm in ((1, 20), (1, 5), (1, 2), (1, 1), (2, 1), (4, 1), (7, 1), (10, 1), (15, 1), (22, 1), (32, 1)):
        lv = q2_box(lm).lo
        if s0_iv.lo < lv < S_tail_iv.hi:
            breaks.append(lv)
    breaks = sorted(set(breaks))

    c1_iv = [q2_box(v) for v in c1]
    a2_iv = [q2_box(v) for v in a2]
    c2_iv = [q2_box(v) for v in c2]
    qm11_3 = q2_box((-11, 3))
    q16_3 = q2_box((16, 3))
    q4_3 = q2_box((4, 3))
    qm7_6 = q2_box((-7, 6))
    q2_3 = q2_box((2, 3))

    def eval_riesz(s_iv):
        s2_v = q2_sq(s_iv)
        s3_v = q2_mul(s2_v, s_iv)
        base = q2_mul(eight_over_3pi, phi_min_on(s_iv))
        sm = Q2Box((s_iv.lo + s_iv.hi) >> 1)
        hs = Q2Box((s_iv.hi - s_iv.lo + 1) >> 1)
        sm2 = q2_sq(sm)
        h1_m = Q2Box(0, 0)
        h1_d = Q2Box(0, 0)
        for idx in range(M1):
            xm = q2_mul(a1_iv[idx], sm2)
            pm = q2_add(q2_imult(xm, -6), q2_imult(q2_sq(xm), 4))
            h1_m = q2_add(h1_m, q2_mul(q2_mul(c1_iv[idx], pm), q2_exp_neg_pt(xm)))
            x = q2_mul(a1_iv[idx], s2_v)
            x2 = q2_sq(x)
            pd = q2_sub(q2_add(q2_imult(x, -24), q2_imult(x2, 36)), q2_imult(q2_mul(x2, x), 8))
            h1_d = q2_add(h1_d, q2_mul(q2_mul(c1_iv[idx], pd), q2_exp_neg(x)))
        h1_val_m = q2_mul(sm2, h1_m)
        h1_rad = q2_mul(Q2Box(q2_mag(q2_mul(s_iv, h1_d))), hs).hi
        h1_contrib = q2_mul(sixteen_pi_5, Q2Box(h1_val_m.lo - h1_rad, h1_val_m.hi + h1_rad))

        h2_term = Q2Box(0, 0)
        half_one = Q2_ONE >> 1
        for idx in range(M2):
            x = q2_mul(a2_iv[idx], s2_v)
            e = q2_exp_neg(x)
            x2 = q2_sq(x)
            if x.hi <= half_one:
                dh = q2_mul(q2_sub(q2_add(qm11_3, q2_mul(q16_3, x)), q2_mul(q4_3, x2)), e)
            elif x.lo >= half_one:
                dh = q2_mul(q2_add(q2_sub(qm7_6, q2_mul(q2_3, x)), q2_mul(q2_3, x2)), e)
            else:
                dh1 = q2_mul(q2_sub(q2_add(qm11_3, q2_mul(q16_3, x)), q2_mul(q4_3, x2)), e)
                dh2 = q2_mul(q2_add(q2_sub(qm7_6, q2_mul(q2_3, x)), q2_mul(q2_3, x2)), e)
                dh = q2_join(dh1, dh2)
            h2_term = q2_add(h2_term, q2_mul(c2_iv[idx], q2_mul(q2_imult(x, 2), dh)))
        h2_contrib = q2_mul(eight_pi_7, q2_mul(s2_v, h2_term))

        g_inf_m = Q2Box(0, 0)
        g_k2_m = Q2Box(0, 0)
        for sg, p1, p1k2 in pairs1:
            ym = q2_mul(sg, sm)
            g_inf_m = q2_add(g_inf_m, q2_mul(p1, q2_eval_df_m(3, ym)))
            g_k2_m = q2_add(g_k2_m, q2_mul(p1k2, q2_eval_df_m(4, ym)))
        for sg, p2, p2k2 in pairs2:
            ym = q2_mul(sg, sm)
            g_inf_m = q2_add(g_inf_m, q2_mul(p2, q2_eval_df_m(5, ym)))
            g_k2_m = q2_add(g_k2_m, q2_mul(p2k2, q2_eval_df_m(6, ym)))

        if s_iv.lo >= (3 << Q2_BITS):
            sl = Q2Box(s_iv.lo)
            sl5 = q2_pow(sl, 5)
            sl6 = q2_mul(sl5, sl)
            sl7 = q2_mul(sl6, sl)
            loc_inf = q2_add(q2_add(q2_div(C_t2_inf, sl5), q2_div(q2_imult(C_t1_inf, 2), sl6)), q2_div(q2_imult(C_t0_inf, 2), sl7)).hi
            loc_min = q2_add(q2_add(q2_div(C_t2, sl5), q2_div(q2_imult(C_t1, 2), sl6)), q2_div(q2_imult(C_t0, 2), sl7)).hi
            L_use_inf = Q2Box(min(L_G_inf.hi, loc_inf))
            L_use_min = Q2Box(min(L_G_min.hi, loc_min))
        else:
            L_use_inf = L_G_inf
            L_use_min = L_G_min
        rad_inf = q2_mul(L_use_inf, hs).hi
        g_inf_iv = Q2Box(g_inf_m.lo - rad_inf, g_inf_m.hi + rad_inf)
        base_h = q2_add(base, q2_add(h1_contrib, h2_contrib))
        m_inf = q2_sub(base_h, q2_mul(s3_v, g_inf_iv))
        rad_min = q2_mul(L_use_min, hs).hi
        g_min_m = q2_add(g_inf_m, g_k2_m)
        g_min_iv = Q2Box(g_min_m.lo - rad_min, g_min_m.hi + rad_min)
        m_min = q2_sub(base_h, q2_mul(s3_v, g_min_iv))
        return m_inf.lo, m_min.lo

    stack_r = [(breaks[i], breaks[i + 1], 0) for i in range(len(breaks) - 1) if breaks[i] < breaks[i + 1]]
    bins_r = 0
    min_r_min = None
    while stack_r:
        sa, sb, dp = stack_r.pop()
        mi, mm = eval_riesz(Q2Box(sa, sb))
        if mi > 0 and mm > 0:
            bins_r += 1
            min_r_min = mm if min_r_min is None else min(min_r_min, mm)
        else:
            q2_check(dp < 22, f"V2 Riesz failed on [{q2_fmt(sa, 5)}, {q2_fmt(sb, 5)}]")
            sm = (sa + sb) >> 1
            stack_r.append((sm, sb, dp + 1))
            stack_r.append((sa, sm, dp + 1))

    print(
        f"[V2 Module 3] Virial + Riesz PASS ({q2_elapsed(monotonic_ns() - t0)}): "
        f"m00<={q2_fmt_hi(m00.hi, 6)}, n2<={q2_fmt_hi(n2_iv.hi, 5)}, ex_k2<={q2_fmt_hi(ex_ball_k2.hi, 5)}, "
        f"Pmon_bins={bins_mon}, Riesz_bins={bins_r}, min_r>={q2_fmt(min_r_min, 5)}",
        flush=True,
    )
    return {"m00": m00, "ex_ball_k2": ex_ball_k2, "n2": n2_iv, "hess2": hess2_iv, "bins_mon": bins_mon, "bins_riesz": bins_r}


# ============================================================================
# MODULE 4: UNIFORM THEOREM
# ============================================================================
def q2_run_uniform(pkg, fm_res, pkg_res, target_r, R_cut3_r):
    t0 = monotonic_ns()
    Ms = q2_box(pkg["Ms"])
    a = q2_box(pkg["a"])
    al = q2_box(pkg["alpha_th"])
    c1 = q2_box(pkg["c1_sub"])
    c2_r = pkg["c2_sub"]
    c2 = q2_box(c2_r)

    q2_check(q2_rcmp(q2_rmul((2, 1), pkg["R_min"]), pkg["a"]) >= 0, "V2 a <= 2*R_min")
    q2_check(q2_rcmp(R_cut3_r, pkg["R_min"]) > 0, "V2 R_cut3 > R_min")
    q2_check(q2_sub(q2_imult(Q2_PI, 3), q2_pow(q2_box(pkg["R_min"]), 3)).lo > 0, "V2 R_4pi > R_min")
    q2_check(target_r[0] > 0, "V2 target > 0")

    M = Q2Box(pkg_res["m00"].hi)
    H = q2_idiv(q2_imult(q2_mul(q2_mul(Q2_PI, a), c1), 8), 3)
    pi2 = q2_sq(Q2_PI)
    B_inf = q2_mul(q2_div(q2_box(4), q2_imult(pi2, 3)), q2_sub(q2_sub(Ms, H), c2))
    q2_check(B_inf.lo >= 0, "V2 B_inf >= 0")
    b = q2_mul(q2_box((4, 3)), B_inf)

    pref16 = q2_div(q2_box((16, 9)), pi2)
    bdry_in = q2_mul(H, q2_idiv(q2_imult(a, 9), 32))
    if c2_r[0] > 0:
        s2 = q2_box(pkg["s2"])
        bdry_in = q2_add(bdry_in, q2_mul(c2, q2_div(q2_box(3), q2_imult(q2_sqrt(q2_mul(Q2_PI, s2)), 2))))
        e_coeff = q2_mul(pref16, q2_div(c2, q2_imult(q2_mul(q2_mul(Q2_SQRT_PI, s2), q2_sqrt(s2)), 4)))
        decay = q2_imult(s2, 4)
    else:
        e_coeff = Q2Box(0, 0)
        decay = Q2Box(0, 0)
    D_bdry = q2_mul(pref16, bdry_in)
    E1 = q2_mul(q2_mul(q2_idiv(q2_imult(Q2_PI, 16), 5), q2_box((2, 9))), pkg_res["n2"])
    E2 = q2_mul(q2_mul(q2_idiv(q2_imult(Q2_PI, 8), 7), q2_box((2, 9))), pkg_res["hess2"])
    ex = q2_mul(al, Q2Box(pkg_res["ex_ball_k2"].hi))
    t_coeff = q2_add(q2_add(D_bdry, E1), q2_add(E2, ex))
    d_coeff = q2_add(
        q2_add(
            q2_mul(q2_imult(Q2_PI, 4), fm_res["c_fm_lo"]),
            q2_mul(pref16, q2_idiv(q2_mul(H, q2_pow(a, 3)), 128)),
        ),
        e_coeff,
    )

    # 4.1 Short-radius exclusion C >= 3 => R > R_cut3
    r_lo = q2_box(pkg["R_min"])
    r_hi = q2_box(R_cut3_r)
    short_G = q2_sub(
        q2_add(q2_add(q2_mul(M, q2_pow(r_hi, 4)), q2_mul(b, q2_pow(r_hi, 3))), q2_mul(t_coeff, q2_sq(r_hi))),
        d_coeff,
    )
    if c2_r[0] > 0:
        short_G = q2_add(short_G, q2_mul(e_coeff, q2_exp_neg(q2_mul(decay, q2_sq(r_lo)))))
    q2_check(q2_sub(q2_imult(Q2_PI, 12), short_G).lo > 0, "V2 short-radius exclusion failed")

    # 4.2 C = 2 Hopf-link check
    c4_u = q2_pow(q2_box(target_r), 4)
    q2_check(q2_sub(q2_pow(q2_imult(Q2_PI, 4), 4), q2_imult(c4_u, 8)).lo > 0, "V2 C=2 Hopf-link check failed")

    # 4.3 Half-line R >= R_cut3 via y in (0, 1/R_cut3]
    rhs_lead = q2_mul(q2_pow(q2_imult(Q2_PI, 4), 3), q2_pow(q2_box((4, 3)), 4))
    y_max_r = q2_rdiv((1, 1), R_cut3_r)
    stack_u = [((0, 1), y_max_r, 0)]
    bins_u = 0
    max_G_hi = 0
    while stack_u:
        a_r, b_r, dp = stack_u.pop()
        mid_r = q2_rdiv(q2_radd(a_r, b_r), (2, 1))
        rad_iv = q2_box(q2_rdiv(q2_rsub(b_r, a_r), (2, 1)))
        y_bin = Q2Box(q2_box(a_r).lo, q2_box(b_r).hi)
        xm = q2_box(mid_r)
        P_m = q2_sub(q2_add(q2_add(M, q2_mul(b, xm)), q2_mul(t_coeff, q2_sq(xm))), q2_mul(d_coeff, q2_pow(xm, 4)))
        Pp_m = q2_sub(q2_add(b, q2_imult(q2_mul(t_coeff, xm), 2)), q2_imult(q2_mul(d_coeff, q2_pow(xm, 3)), 4))
        Ppp = q2_sub(q2_imult(t_coeff, 2), q2_imult(q2_mul(d_coeff, q2_sq(y_bin)), 12))
        upper = q2_add(
            q2_add(P_m, q2_mul(Q2Box(q2_mag(Pp_m)), rad_iv)),
            q2_idiv(q2_mul(Q2Box(q2_mag(Ppp)), q2_sq(rad_iv)), 2),
        )
        if c2_r[0] > 0:
            b_iv = q2_box(b_r)
            upper = q2_add(upper, q2_mul(q2_mul(e_coeff, q2_pow(b_iv, 4)), q2_exp_neg(q2_div(decay, q2_sq(b_iv)))))
        if q2_sub(rhs_lead, q2_mul(c4_u, q2_pow(upper, 3))).lo > 0:
            bins_u += 1
            if upper.hi > max_G_hi:
                max_G_hi = upper.hi
        else:
            q2_check(dp < 28, "V2 Uniform y-bisection failed")
            stack_u.append((mid_r, b_r, dp + 1))
            stack_u.append((a_r, mid_r, dp + 1))

    ratio_pow4_lo = q2_div(rhs_lead, q2_pow(Q2Box(max_G_hi), 3)).lo
    min_ratio_lo = q2_sqrt(q2_sqrt(Q2Box(ratio_pow4_lo))).lo
    print(
        f"[V2 Module 4] Uniform Theorem PASS ({q2_elapsed(monotonic_ns() - t0)}): "
        f"Rop(K) >= ({q2_rstr(target_r)}) C(K)^(3/4), bins=1+{bins_u}, "
        f"certified min_ratio >= {q2_fmt(min_ratio_lo, 6)}",
        flush=True,
    )
    return {"bins": bins_u, "min_ratio_lo": min_ratio_lo}


def q2_ban_float(s):
    raise RuntimeError(f"V2 float literal forbidden in JSON: {s}")


def q2_ban_const(s):
    raise RuntimeError(f"V2 constant forbidden in JSON: {s}")


def q2_pair(p, name):
    q2_check(isinstance(p, list) and len(p) == 2, f"V2 {name}: expected [num, den]")
    n, d = p
    q2_check(type(n) is int and type(d) is int and d > 0, f"V2 {name}: exact int num and positive int den")
    return q2_mk(n, d)


def q2_load_cert(path):
    raw = json.loads(
        Path(path).read_text(encoding="utf-8"),
        parse_float=q2_ban_float,
        parse_constant=q2_ban_const,
    )
    q2_check(isinstance(raw, dict), "V2 cert must be dict")
    q2_check(raw.get("constant") == "C_22a" and raw.get("direction") == "lower_bound", "V2 constant/direction mismatch")
    pkg = {
        "R_min": q2_pair(raw["R_min"], "R_min"),
        "R_cut3": q2_pair(raw["R_cut3"], "R_cut3"),
        "Ms": q2_pair(raw["Ms"], "Ms"),
        "a": q2_pair(raw["a"], "a"),
        "s2": q2_pair(raw["s2"], "s2"),
        "alpha_th": q2_pair(raw["alpha_th"], "alpha_th"),
        "c1_sub": q2_pair(raw["c1_sub"], "c1_sub"),
        "c2_sub": q2_pair(raw["c2_sub"], "c2_sub"),
        "a1": [q2_pair(p, "a1") for p in raw["a1"]],
        "c1": [q2_pair(p, "c1") for p in raw["c1"]],
        "a2": [q2_pair(p, "a2") for p in raw["a2"]],
        "c2": [q2_pair(p, "c2") for p in raw["c2"]],
    }
    target_r = q2_pair(raw["target_rational"], "target_rational")
    return pkg, target_r, pkg["R_cut3"]


def main():
    t_start = monotonic_ns()
    cert_path = Path(__file__).resolve().parent.joinpath("cert_c22a_col2026.json")
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--cert":
        cert_path = Path(args[1])
    elif len(args) == 1:
        cert_path = Path(args[0])
    elif len(args) != 0:
        raise RuntimeError("usage: verify_c22a_v2.py [--cert <path>]")

    pkg, target_r, R_cut3_r = q2_load_cert(cert_path)
    sm_res = q2_run_sm(pkg)
    pkg_res = q2_run_package(pkg)
    fm_res = q2_run_fm(pkg["Ms"])
    thm_res = q2_run_uniform(pkg, fm_res, pkg_res, target_r, R_cut3_r)

    elapsed = q2_elapsed(monotonic_ns() - t_start)
    print(
        f"\nV2 PASS ({elapsed}): {cert_path.name} -> C_22a >= {q2_rstr(target_r)}, "
        f"min_ratio >= {q2_fmt(thm_res['min_ratio_lo'], 6)}, "
        f"C_FM >= {q2_fmt(fm_res['c_fm_lo'].lo, 6)}, m00 <= {q2_fmt_hi(pkg_res['m00'].hi, 6)}, "
        f"SM_bins={sm_res['bins_low']}+{sm_res['bins_high']}",
        flush=True,
    )


if __name__ == "__main__":
    main()
