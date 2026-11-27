#!/usr/bin/env python3
"""
Outward-rounded interval verification and exploratory rhombic-arc data generator for:
  "Disproof of Betermin's Conjecture on the Derivative Functional of the
   Two-Dimensional Epstein Zeta Function and Sharp Breakdown of Triangular
   Optimality for Steep Lennard-Jones Potentials"

Target disproved conjecture:
  L. Betermin, J. Phys. A: Math. Theor. 56 (2023), 145204 (arXiv:2104.09795v3),
  Conjecture 1.3 (derivative functional F_s(L)) and its implied quotient inequality
  Q_{alpha,beta}(L) > alpha/beta for all 2 < beta < alpha.

Uses ONLY the Python 3 standard library (decimal, math, json, pathlib).

Strict methodological separation:
  PART A [OUTWARD-ROUNDED INTERVAL CERTIFICATES]:
    Uses 60-digit Decimal interval arithmetic with explicit ROUND_FLOOR / ROUND_CEILING
    (plus a 2-ULP outward safety widening on Decimal.ln() and Decimal.exp() to cover
    libmpdec's < 1 ULP transcendental error bound), Machin-certified pi, Taylor-certified
    sin/cos with explicit Lagrange remainders, and Voronoi-Stieltjes tail bounds (Lemma 1).
    Every assertion in Part A is a verified interval inequality.

  PART B [NUMERICAL OBSERVATIONS — UNVERIFIED FLOATING-POINT RHOMBIC-ARC SCANS]:
    Uses standard 64-bit floating-point truncated lattice sums restricted to the rhombic
    arc |z| = 1 (and finite-difference Hessian checks). These curves and tables illustrate
    competing-branch behavior on the rhombic arc and do NOT certify global optimality on D.
"""

from __future__ import annotations

import json
import math
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from pathlib import Path

PREC = 60


# ===========================================================================
# Outward-rounded Decimal interval arithmetic (60-digit working precision)
# ===========================================================================

def _d_floor(fn):
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        return fn(ctx)


def _d_ceil(fn):
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_CEILING
        return fn(ctx)


def _next_minus_k(x: Decimal, k: int = 2) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        val = +x
        for _ in range(k):
            val = ctx.next_minus(val)
        return val


def _next_plus_k(x: Decimal, k: int = 2) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        val = +x
        for _ in range(k):
            val = ctx.next_plus(val)
        return val


def fmt_floor(x: Decimal, digits: int) -> str:
    """Directed downward fixed-point formatting: guarantees Decimal(out) <= x."""
    with localcontext() as ctx:
        ctx.prec = max(PREC, 80)
        q = Decimal(10) ** (-digits)
        ctx.rounding = ROUND_FLOOR
        res = str(x.quantize(q))
    assert Decimal(res) <= x, f"fmt_floor violated: {res} > {x}"
    return res


def fmt_ceil(x: Decimal, digits: int) -> str:
    """Directed upward fixed-point formatting: guarantees Decimal(out) >= x."""
    with localcontext() as ctx:
        ctx.prec = max(PREC, 80)
        q = Decimal(10) ** (-digits)
        ctx.rounding = ROUND_CEILING
        res = str(x.quantize(q))
    assert Decimal(res) >= x, f"fmt_ceil violated: {res} < {x}"
    return res


def fmt_floor_sci(x: Decimal, sig: int = 5) -> str:
    """Directed downward scientific formatting: guarantees Decimal(out) <= x."""
    with localcontext() as ctx:
        ctx.prec = sig
        ctx.rounding = ROUND_FLOOR
        val = +x
    res = f"{val:.{sig - 1}e}"
    assert Decimal(res) <= x, f"fmt_floor_sci violated: {res} > {x}"
    return res


def fmt_ceil_sci(x: Decimal, sig: int = 5) -> str:
    """Directed upward scientific formatting: guarantees Decimal(out) >= x."""
    with localcontext() as ctx:
        ctx.prec = sig
        ctx.rounding = ROUND_CEILING
        val = +x
    res = f"{val:.{sig - 1}e}"
    assert Decimal(res) >= x, f"fmt_ceil_sci violated: {res} < {x}"
    return res


class Interval:
    """Closed interval [lo, hi] with outward-rounded Decimal arithmetic."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: Decimal, hi: Decimal | None = None):
        if hi is None:
            hi = lo
        if not isinstance(lo, Decimal):
            lo = Decimal(lo)
        if not isinstance(hi, Decimal):
            hi = Decimal(hi)
        if lo > hi:
            raise ValueError(f"Invalid interval: lo={lo} > hi={hi}")
        self.lo = lo
        self.hi = hi

    @classmethod
    def exact(cls, val) -> "Interval":
        if isinstance(val, Interval):
            return val
        d = val if isinstance(val, Decimal) else Decimal(val)
        lo = _d_floor(lambda ctx: +d)
        hi = _d_ceil(lambda ctx: +d)
        return cls(lo, hi)

    def __neg__(self) -> "Interval":
        # Exact sign flip independent of global Decimal context precision.
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __add__(self, other) -> "Interval":
        o = Interval.exact(other)
        lo = _d_floor(lambda ctx: self.lo + o.lo)
        hi = _d_ceil(lambda ctx: self.hi + o.hi)
        return Interval(lo, hi)

    def __radd__(self, other) -> "Interval":
        return Interval.exact(other) + self

    def __sub__(self, other) -> "Interval":
        o = Interval.exact(other)
        lo = _d_floor(lambda ctx: self.lo - o.hi)
        hi = _d_ceil(lambda ctx: self.hi - o.lo)
        return Interval(lo, hi)

    def __rsub__(self, other) -> "Interval":
        return Interval.exact(other) - self

    def __mul__(self, other) -> "Interval":
        o = Interval.exact(other)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        lo = _d_floor(lambda ctx: min(a * c, a * d, b * c, b * d))
        hi = _d_ceil(lambda ctx: max(a * c, a * d, b * c, b * d))
        return Interval(lo, hi)

    def __rmul__(self, other) -> "Interval":
        return Interval.exact(other) * self

    def __truediv__(self, other) -> "Interval":
        o = Interval.exact(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError(f"Interval division across zero: [{o.lo}, {o.hi}]")
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        lo = _d_floor(lambda ctx: min(a / c, a / d, b / c, b / d))
        hi = _d_ceil(lambda ctx: max(a / c, a / d, b / c, b / d))
        return Interval(lo, hi)

    def __rtruediv__(self, other) -> "Interval":
        return Interval.exact(other) / self

    def sqrt(self) -> "Interval":
        if self.lo < 0:
            raise ValueError(f"sqrt of negative interval [{self.lo}, {self.hi}]")
        # Decimal.sqrt always uses ROUND_HALF_EVEN regardless of ctx.rounding,
        # so we adjust outward and verify containment via directed squaring.
        with localcontext() as ctx:
            ctx.prec = PREC
            if self.lo == 0:
                lo = Decimal(0)
            else:
                lo = ctx.sqrt(self.lo)
                while _d_ceil(lambda c: lo * lo) > self.lo:
                    lo = ctx.next_minus(lo)
                if lo < 0:
                    lo = Decimal(0)
            if self.hi == 0:
                hi = Decimal(0)
            else:
                hi = ctx.sqrt(self.hi)
                while _d_floor(lambda c: hi * hi) < self.hi:
                    hi = ctx.next_plus(hi)
        assert _d_ceil(lambda c: lo * lo) <= self.lo
        assert _d_floor(lambda c: hi * hi) >= self.hi
        return Interval(lo, hi)

    def ln(self) -> "Interval":
        if self.lo <= 0:
            raise ValueError(f"ln of non-positive interval [{self.lo}, {self.hi}]")
        lo_raw = _d_floor(lambda ctx: ctx.ln(self.lo))
        hi_raw = _d_ceil(lambda ctx: ctx.ln(self.hi))
        # Widen outward by 2 ULPs to guard against libmpdec's < 1 ULP transcendental bound.
        return Interval(_next_minus_k(lo_raw, 2), _next_plus_k(hi_raw, 2))

    def exp(self) -> "Interval":
        lo_raw = _d_floor(lambda ctx: ctx.exp(self.lo))
        hi_raw = _d_ceil(lambda ctx: ctx.exp(self.hi))
        return Interval(_next_minus_k(lo_raw, 2), _next_plus_k(hi_raw, 2))

    def pow_int(self, n: int) -> "Interval":
        """Exact binary exponentiation for integer n >= 0 (positive base if n even/odd safe)."""
        if n == 0:
            return Interval.exact(1)
        if n < 0:
            return Interval.exact(1) / self.pow_int(-n)
        if n == 2 and self.lo <= 0 <= self.hi:
            m = max(self.lo.copy_negate(), self.hi)
            return Interval(Decimal(0), _d_ceil(lambda ctx: m * m))
        if self.lo < 0 and n % 2 == 0:
            raise ValueError(f"pow_int with even exponent {n} on interval containing negative values")
        res = Interval.exact(1)
        base = self
        e = n
        while e > 0:
            if e & 1:
                res = res * base
            e >>= 1
            if e > 0:
                base = base * base
        return res

    def pow_iv(self, exponent) -> "Interval":
        if self.lo <= 0:
            raise ValueError(f"pow_iv requires strictly positive base, got [{self.lo}, {self.hi}]")
        e = Interval.exact(exponent)
        return (e * self.ln()).exp()

    def mid_float(self) -> float:
        return float((self.lo + self.hi) / Decimal(2))

    def fmt(self, digits: int = 12) -> str:
        return f"[{fmt_floor(self.lo, digits)}, {fmt_ceil(self.hi, digits)}]"

    def fmt_sci(self, sig: int = 5) -> str:
        return f"[{fmt_floor_sci(self.lo, sig)}, {fmt_ceil_sci(self.hi, sig)}]"

    def __repr__(self) -> str:
        return f"Interval({self.lo}, {self.hi})"


def _atan_recip_iv(q_int: int, n_terms: int = 55) -> Interval:
    """Outward-rounded interval for atan(1/q) via alternating series with explicit remainder."""
    q = Interval.exact(q_int)
    q2 = q * q
    term = Interval.exact(1) / q
    total = Interval.exact(0)
    for k in range(n_terms):
        denom = Interval.exact(2 * k + 1)
        if k % 2 == 0:
            total = total + term / denom
        else:
            total = total - term / denom
        term = term / q2
    # Remainder of alternating series bounded in magnitude by |first omitted term|
    rem = term / Interval.exact(2 * n_terms + 1)
    return Interval(
        _d_floor(lambda ctx: total.lo - rem.hi),
        _d_ceil(lambda ctx: total.hi + rem.hi),
    )


# Machin-certified pi: pi = 16*atan(1/5) - 4*atan(1/239)
PI_IV = Interval.exact(16) * _atan_recip_iv(5, 55) - Interval.exact(4) * _atan_recip_iv(239, 30)


def sin_cos_iv(x: Interval, n_terms: int = 30) -> tuple[Interval, Interval]:
    """Outward-rounded intervals for (sin(x), cos(x)) for x in [0, pi/2] via Taylor series."""
    if x.lo < 0 or x.hi > PI_IV.hi / Decimal(2) + Decimal("1e-10"):
        raise ValueError(f"sin_cos_iv expects x in [0, pi/2], got {x}")
    x2 = x * x
    # sin(x) = sum_{k=0}^{n_terms-1} (-1)^k x^{2k+1} / (2k+1)! + R_sin
    sin_sum = Interval.exact(0)
    term = x
    fact = 1
    for k in range(n_terms):
        t = term / Interval.exact(fact)
        sin_sum = sin_sum + t if k % 2 == 0 else sin_sum - t
        term = term * x2
        fact *= (2 * k + 2) * (2 * k + 3)
    rem_sin_ub = _d_ceil(lambda ctx: term.hi / Decimal(fact))
    sin_iv = Interval(
        _d_floor(lambda ctx: sin_sum.lo - rem_sin_ub),
        _d_ceil(lambda ctx: sin_sum.hi + rem_sin_ub),
    )

    # cos(x) = sum_{k=0}^{n_terms-1} (-1)^k x^{2k} / (2k)! + R_cos
    cos_sum = Interval.exact(0)
    term_c = Interval.exact(1)
    fact_c = 1
    for k in range(n_terms):
        t = term_c / Interval.exact(fact_c)
        cos_sum = cos_sum + t if k % 2 == 0 else cos_sum - t
        term_c = term_c * x2
        fact_c *= (2 * k + 1) * (2 * k + 2)
    rem_cos_ub = _d_ceil(lambda ctx: term_c.hi / Decimal(fact_c))
    cos_iv = Interval(
        _d_floor(lambda ctx: cos_sum.lo - rem_cos_ub),
        _d_ceil(lambda ctx: cos_sum.hi + rem_cos_ub),
    )
    return sin_iv, cos_iv


# ===========================================================================
# Exact shell enumerators & Lemma 1 outward-rounded Voronoi-Stieltjes bounds
# ===========================================================================

def a2_shells(k_max: int):
    """Exact multiplicities r_{A2}(k) = #{(m,n) in Z^2 : m^2 + mn + n^2 = k} for 1 <= k <= k_max."""
    counts = {}
    lim = int(math.sqrt(4.0 * k_max / 3.0)) + 2
    for m in range(-lim, lim + 1):
        for n in range(-lim, lim + 1):
            if m == 0 and n == 0:
                continue
            k = m * m + m * n + n * n
            if k <= k_max:
                counts[k] = counts.get(k, 0) + 1
    return sorted(counts.items())


def z2_shells(u_max: int):
    """Exact multiplicities r_{Z2}(u) = #{(m,n) in Z^2 : m^2 + n^2 = u} for 1 <= u <= u_max."""
    counts = {}
    lim = int(math.sqrt(u_max)) + 1
    for m in range(-lim, lim + 1):
        for n in range(-lim, lim + 1):
            if m == 0 and n == 0:
                continue
            u = m * m + n * n
            if u <= u_max:
                counts[u] = counts.get(u, 0) + 1
    return sorted(counts.items())


def voronoi_tail_g_ub(s: Interval, r_star: Interval, R_V: Interval) -> Decimal:
    """Outward-rounded upper bound (Lemma 1(a)) on sum_{|p| >= r_star} (s log|p| + 1) / |p|^s."""
    assert s.lo > Decimal(2) and r_star.lo > Decimal(1)
    C = PI_IV * (Interval.exact(1) + R_V / r_star).pow_int(2)
    sm2 = s - Interval.exact(2)
    lr = r_star.ln()
    bound = C * (s * s / sm2) * (lr + Interval.exact(1) / sm2) / r_star.pow_iv(sm2)
    return bound.hi


def voronoi_tail_logm_ub(s: Interval, r_star: Interval, R_V: Interval, m: int) -> Decimal:
    """Outward-rounded upper bound (Lemma 1(b)) on sum_{|p| >= r_star} (log|p|)^m / |p|^s
    for m in {0, 1, 2}, requiring s * log(r_star) > m."""
    assert s.lo > Decimal(2) and r_star.lo > Decimal(1)
    lr = r_star.ln()
    if m > 0:
        assert (s * lr).lo > Decimal(m), f"Lemma 1(b) requires s*log(r_star) > {m}"
    C = PI_IV * (Interval.exact(1) + R_V / r_star).pow_int(2)
    sm2 = s - Interval.exact(2)
    if m == 0:
        poly = Interval.exact(1)
    elif m == 1:
        poly = lr + Interval.exact(1) / sm2
    elif m == 2:
        poly = lr.pow_int(2) + Interval.exact(2) * lr / sm2 + Interval.exact(2) / sm2.pow_int(2)
    else:
        raise ValueError("m must be 0, 1, or 2")
    bound = C * (s / sm2) * poly / r_star.pow_iv(sm2)
    return bound.hi


def a2_constants():
    """Outward-rounded intervals for l^2 = 2/sqrt(3), l = (4/3)^{1/4}, R_V = l/sqrt(3)."""
    sqrt3 = Interval.exact(3).sqrt()
    l2 = Interval.exact(2) / sqrt3
    l = l2.sqrt()
    R_V = l / sqrt3
    return l2, l, R_V


def z2_rv():
    return Interval.exact(1) / Interval.exact(2).sqrt()


def rhombic_params_from_deg(theta_deg_str: str):
    """Given exact decimal degree string theta_deg in [60, 90], return outward-rounded
    intervals for (theta_rad, sin_th, cos_th, R_V(theta))."""
    deg = Interval.exact(theta_deg_str)
    assert Decimal(60) <= deg.lo and deg.hi <= Decimal(90)
    theta = deg * PI_IV / Interval.exact(180)
    sin_th, cos_th = sin_cos_iv(theta)
    _, cos_half = sin_cos_iv(theta / Interval.exact(2))
    R_V = Interval.exact(1) / (Interval.exact(2) * sin_th.sqrt() * cos_half)
    return theta, sin_th, cos_th, R_V


# ===========================================================================
# Outward-rounded evaluators for F_s, H(s), and Epstein zeta_L(s)
# ===========================================================================

def _inv_r_pow(r2: Interval, s_val) -> Interval:
    """Compute (r2)^{-s/2} = |p|^{-s} using exact integer powers when s is an integer."""
    if isinstance(s_val, int):
        q, rem = divmod(s_val, 2)
        denom = r2.pow_int(q)
        if rem:
            denom = denom * r2.sqrt()
        return Interval.exact(1) / denom
    r = r2.sqrt()
    return Interval.exact(1) / r.pow_iv(s_val)


def iv_F_A2(s_val, k_cut: int):
    """Outward-rounded enclosure for -F_s(A2) = sum'_{p in A2} (s log|p| + 1)/|p|^s."""
    s = Interval.exact(s_val)
    l2, _, R_V = a2_constants()
    finite = Interval.exact(0)
    for k, mult in a2_shells(k_cut - 1):
        r2 = l2 * Interval.exact(k)
        lr = Interval.exact("0.5") * r2.ln()
        term = Interval.exact(mult) * (s * lr + Interval.exact(1)) * _inv_r_pow(r2, s_val)
        finite = finite + term
    r_star = (l2 * Interval.exact(k_cut)).sqrt()
    tail_ub = voronoi_tail_g_ub(s, r_star, R_V)
    enclosure = Interval(finite.lo, _d_ceil(lambda ctx: finite.hi + tail_ub))
    return {"finite": finite, "tail_ub": tail_ub, "enclosure": enclosure}


def iv_F_Z2(s_val, u_cut: int):
    """Outward-rounded enclosure for -F_s(Z2) = sum'_{p in Z2} (s log|p| + 1)/|p|^s."""
    s = Interval.exact(s_val)
    R_V = z2_rv()
    finite = Interval.exact(0)
    for u, mult in z2_shells(u_cut - 1):
        if u == 1:
            finite = finite + Interval.exact(mult)
        else:
            r2 = Interval.exact(u)
            lr = Interval.exact("0.5") * r2.ln()
            term = Interval.exact(mult) * (s * lr + Interval.exact(1)) * _inv_r_pow(r2, s_val)
            finite = finite + term
    r_star = Interval.exact(u_cut).sqrt()
    tail_ub = voronoi_tail_g_ub(s, r_star, R_V)
    enclosure = Interval(finite.lo, _d_ceil(lambda ctx: finite.hi + tail_ub))
    return {"finite": finite, "tail_ub": tail_ub, "enclosure": enclosure}


def iv_H_A2(s_val, k_cut: int = 300) -> Interval:
    """Outward-rounded enclosure for H(s) = (4/s^2) Delta_H F_s(A2)
    = sum'_{p in A2} (1 - (s-2) log|p|) / |p|^s.
    Requires (s - 2) * log(r_star) > 1 and s * log(r_star) > 1 so every tail term
    is strictly negative and bounded in magnitude by (s - 2) * log|p| / |p|^s."""
    s = Interval.exact(s_val)
    sm2 = s - Interval.exact(2)
    l2, _, R_V = a2_constants()
    finite = Interval.exact(0)
    for k, mult in a2_shells(k_cut - 1):
        r2 = l2 * Interval.exact(k)
        lr = Interval.exact("0.5") * r2.ln()
        term = Interval.exact(mult) * (Interval.exact(1) - sm2 * lr) * _inv_r_pow(r2, s_val)
        finite = finite + term
    r_star = (l2 * Interval.exact(k_cut)).sqrt()
    assert (sm2 * r_star.ln()).lo > Decimal(1), "Tail terms of H(s) must be strictly negative"
    log1_ub = voronoi_tail_logm_ub(s, r_star, R_V, m=1)
    tail_mag_ub = (sm2 * Interval(Decimal(0), log1_ub)).hi
    # Every tail term is negative, so true H(s) lies in [finite.lo - tail_mag_ub, finite.hi].
    return Interval(_d_floor(lambda ctx: finite.lo - tail_mag_ub), finite.hi)


def iv_F_rhombic(s_val, theta_deg_str: str, r_star_str: str):
    """Outward-rounded enclosure for -F_s(L_{e^{i*theta}}) with exact bounding-box check
    and zero-straddling partition |p| < r_star vs |p| >= r_star."""
    s = Interval.exact(s_val)
    _, sin_th, cos_th, R_V = rhombic_params_from_deg(theta_deg_str)
    r_star = Interval.exact(r_star_str)
    r_star2 = r_star.pow_int(2)
    assert r_star.lo > Decimal(1)

    # For |p_{m,n}|^2 = (m^2 + 2mn cos(th) + n^2)/sin(th) >= max(m^2, n^2) * sin(th),
    # any (m,n) with max(|m|, |n|) >= M + 1 satisfies |p|^2 >= (M+1)^2 * sin_th.lo.
    M = int(math.ceil(float(r_star.hi) / math.sqrt(float(sin_th.lo)))) + 2
    assert (Interval.exact(M + 1).pow_int(2) * sin_th).lo >= r_star2.hi

    finite = Interval.exact(0)
    two_cos = Interval.exact(2) * cos_th
    n_included = 0
    for m in range(-M, M + 1):
        for n in range(-M, M + 1):
            if m == 0 and n == 0:
                continue
            r2 = (Interval.exact(m * m + n * n) + Interval.exact(m * n) * two_cos) / sin_th
            if r2.hi < r_star2.lo:
                lr = Interval.exact("0.5") * r2.ln()
                term = (s * lr + Interval.exact(1)) * _inv_r_pow(r2, s_val)
                finite = finite + term
                n_included += 1
            elif r2.lo >= r_star2.hi:
                continue
            else:
                raise RuntimeError(f"Vector ({m},{n}) straddles cutoff r_star={r_star_str}; pick a non-shell r_star.")

    tail_ub = voronoi_tail_g_ub(s, r_star, R_V)
    enclosure = Interval(finite.lo, _d_ceil(lambda ctx: finite.hi + tail_ub))
    return {"finite": finite, "tail_ub": tail_ub, "enclosure": enclosure, "n_included": n_included}


def iv_zeta_A2(s_int: int, k_cut: int) -> Interval:
    s = Interval.exact(s_int)
    l2, _, R_V = a2_constants()
    finite = Interval.exact(0)
    for k, mult in a2_shells(k_cut - 1):
        r2 = l2 * Interval.exact(k)
        finite = finite + Interval.exact(mult) * _inv_r_pow(r2, s_int)
    r_star = (l2 * Interval.exact(k_cut)).sqrt()
    tail_ub = voronoi_tail_logm_ub(s, r_star, R_V, m=0)
    return Interval(finite.lo, _d_ceil(lambda ctx: finite.hi + tail_ub))


def iv_zeta_Z2(s_int: int, u_cut: int) -> Interval:
    s = Interval.exact(s_int)
    R_V = z2_rv()
    finite = Interval.exact(0)
    for u, mult in z2_shells(u_cut - 1):
        if u == 1:
            finite = finite + Interval.exact(mult)
        else:
            finite = finite + Interval.exact(mult) * _inv_r_pow(Interval.exact(u), s_int)
    r_star = Interval.exact(u_cut).sqrt()
    tail_ub = voronoi_tail_logm_ub(s, r_star, R_V, m=0)
    return Interval(finite.lo, _d_ceil(lambda ctx: finite.hi + tail_ub))


def iv_zeta_rhombic(s_int: int, theta_deg_str: str, r_star_str: str) -> Interval:
    """Outward-rounded enclosure for zeta_{L_{e^{i*theta}}}(s_int) exploiting
    central (m,n) <-> (-m,-n) and swap (m,n) <-> (n,m) symmetries."""
    s = Interval.exact(s_int)
    _, sin_th, cos_th, R_V = rhombic_params_from_deg(theta_deg_str)
    r_star = Interval.exact(r_star_str)
    r_star2 = r_star.pow_int(2)
    M = int(math.ceil(float(r_star.hi) / math.sqrt(float(sin_th.lo)))) + 2
    assert (Interval.exact(M + 1).pow_int(2) * sin_th).lo >= r_star2.hi

    two_cos = Interval.exact(2) * cos_th
    finite = Interval.exact(0)
    # Use symmetry: iterate m >= 0, n >= -M, weight by orbit size under {(m,n),(-m,-n),(n,m),(-n,-m)}
    # Simpler and bug-free: group by canonical unordered pair {|m|,|n|} and sign of m*n!
    # r2 depends ONLY on A = m^2 + n^2 and B = m*n.
    pair_mult = {}
    for m in range(-M, M + 1):
        mm = m * m
        for n in range(-M, M + 1):
            if m == 0 and n == 0:
                continue
            key = (mm + n * n, m * n)
            pair_mult[key] = pair_mult.get(key, 0) + 1

    for (A, B), mult in pair_mult.items():
        r2 = (Interval.exact(A) + Interval.exact(B) * two_cos) / sin_th
        if r2.hi < r_star2.lo:
            finite = finite + Interval.exact(mult) * _inv_r_pow(r2, s_int)
        elif r2.lo >= r_star2.hi:
            continue
        else:
            raise RuntimeError(f"Orbit (m^2+n^2={A}, mn={B}) straddles cutoff r_star={r_star_str}")

    tail_ub = voronoi_tail_logm_ub(s, r_star, R_V, m=0)
    return Interval(finite.lo, _d_ceil(lambda ctx: finite.hi + tail_ub))


# ===========================================================================
# Outward-rounded certificates for derivative monotonicity & Z^2 saddle bounds
# ===========================================================================

def certify_Htilde_prime_on_interval(s_lo_str: str, s0_iv: Interval):
    """Certify Htilde'(s) < -0.4270 < 0 uniformly on [s_lo, s_0]:
      Htilde'(s) = -6 log(l) + sum_{k >= 3} r_{A2}(k) k^{-s/2} [(s-2)t(t+b) - (2t+b)],
    where t = (1/2) log k, b = log l = (1/4) ln(4/3)."""
    s_lo = Interval.exact(s_lo_str)
    l2, l, R_V = a2_constants()
    b = l.ln()
    lead = Interval.exact(-6) * b

    # k = 3, 4: bound original bracket at s_0 and power k^{-s/2} at s_lo
    k34_ub = Interval.exact(0)
    for k, mult in [(3, 6), (4, 6)]:
        t = Interval.exact("0.5") * Interval.exact(k).ln()
        bracket_s0 = (s0_iv - Interval.exact(2)) * t * (t + b) - (Interval.exact(2) * t + b)
        assert bracket_s0.lo > Decimal(0)
        k_pow = Interval.exact(k).pow_iv(-s_lo / Interval.exact(2))
        k34_ub = k34_ub + Interval.exact(mult) * bracket_s0 * k_pow

    # k >= 7: positive part (s-2)t(t+b) <= (s_0-2)(t+b)^2 = (s_0-2)(log|p|)^2,
    # and k^{-s/2} <= k^{-s_lo/2} = l^{s_lo} |p|^{-s_lo}.
    r_star = (l2 * Interval.exact(7)).sqrt()
    log2_tail_ub = voronoi_tail_logm_ub(s_lo, r_star, R_V, m=2)
    k7_ub = (s0_iv - Interval.exact(2)) * l.pow_iv(s_lo) * Interval(Decimal(0), log2_tail_ub)

    total_ub = _d_ceil(lambda ctx: lead.hi + k34_ub.hi + k7_ub.hi)
    assert k34_ub.hi < Decimal("0.004271")
    assert k7_ub.hi < Decimal("0.000159")
    assert total_ub < Decimal("-0.4270")
    return {
        "lead_neg": lead,
        "k34_ub": k34_ub.hi,
        "k7_tail_ub": k7_ub.hi,
        "total_ub": total_ub,
    }


def certify_Delta_prime_on_interval(s_lo_str: str = "15.8", s_hi_str: str = "17"):
    """Certify Delta'(s) = d/ds [F_s(Z^2) - F_s(A_2)] < -0.1189 < 0 on [15.8, 17]."""
    s_lo = Interval.exact(s_lo_str)
    s_hi = Interval.exact(s_hi_str)
    _, l, _ = a2_constants()
    b = l.ln()
    # A2 first shell: 6 s (log l)^2 l^{-s}; strictly decreasing for s > 1/log(l) ~ 13.904 < 15.8.
    assert (s_lo * b).lo > Decimal(1)
    a2_first_min = Interval.exact(6) * s_hi * b.pow_int(2) / l.pow_iv(s_hi)

    # Z2 u=2 shell: 4 s ((1/2) ln 2)^2 2^{-s/2} = s (ln 2)^2 2^{-s/2}; decreasing for s > 2/ln 2 ~ 2.885.
    ln2 = Interval.exact(2).ln()
    assert (s_lo * ln2 / Interval.exact(2)).lo > Decimal(1)
    z2_u2_max = s_lo * ln2.pow_int(2) / Interval.exact(2).pow_iv(s_lo / Interval.exact(2))

    # Z2 u >= 4 shells (|p| >= 2): each term s (log|p|)^2 |p|^{-s} is decreasing for s >= 15.8 > 1/ln 2.
    assert (s_lo * ln2).lo > Decimal(1)
    log2_tail_ub = voronoi_tail_logm_ub(s_lo, Interval.exact(2), z2_rv(), m=2)
    z2_tail_max = (s_lo * Interval(Decimal(0), log2_tail_ub)).hi

    total_ub = _d_ceil(lambda ctx: a2_first_min.lo.copy_negate() + z2_u2_max.hi + z2_tail_max)
    assert a2_first_min.lo > Decimal("0.15535")
    assert z2_u2_max.hi < Decimal("0.031782")
    assert z2_tail_max < Decimal("0.004646")
    assert total_ub < Decimal("-0.1189")
    return {
        "a2_first_min_lb": a2_first_min.lo,
        "z2_u2_max_ub": z2_u2_max.hi,
        "z2_tail_max_ub": z2_tail_max,
        "total_ub": total_ub,
    }


def certify_Z2_saddle_at_s8():
    """Certify at s = 8 (and hence all s >= 8 by analytic monotonicity):
      (4/s^2) d_xx F_8(i) < 0  and  (4/s^2) d_yy F_8(i) > 0."""
    s8 = Interval.exact(8)
    ln2 = Interval.exact(2).ln()
    R_V = z2_rv()
    r_star = Interval.exact(2)

    # d_xx at s = 8: u=2 shell = -2*(8*ln 2 - 2) / 2^4
    u2_xx = -Interval.exact(2) * (s8 * ln2 - Interval.exact(2)) / Interval.exact(16)
    # u >= 4 positive bound: sum_{|p| >= 2} (1 + 2 log|p|) / |p|^8
    t0 = voronoi_tail_logm_ub(s8, r_star, R_V, m=0)
    t1 = voronoi_tail_logm_ub(s8, r_star, R_V, m=1)
    tail_xx_ub = _d_ceil(lambda ctx: t0 + Decimal(2) * t1)
    tot_xx_ub = _d_ceil(lambda ctx: u2_xx.hi + tail_xx_ub)
    ratio_xx_ub = (Interval(Decimal(0), tail_xx_ub) / (-u2_xx)).hi
    assert tot_xx_ub < Decimal("-0.117") and ratio_xx_ub < Decimal("0.74")

    # d_yy at s = 8: normalized u=1 shell is +4, u=2 shell is +4 ln 2 / 16 > 0,
    # u >= 4 negative part <= (s/2 + 1) sum_{u >= 4} (log u) u^{-s/2} = (s + 2) sum_{|p| >= 2} (log|p|) |p|^{-s}.
    neg_yy_ub = _d_ceil(lambda ctx: Decimal(10) * t1)
    tot_yy_lb = _d_floor(lambda ctx: Decimal(4) - neg_yy_ub)
    assert neg_yy_ub < Decimal("1.032") and tot_yy_lb > Decimal("2.968")
    return {
        "xx_u2": u2_xx,
        "xx_tail_ub": tail_xx_ub,
        "xx_total_ub": tot_xx_ub,
        "xx_ratio_ub": ratio_xx_ub,
        "yy_neg_tail_ub": neg_yy_ub,
        "yy_total_lb": tot_yy_lb,
    }


# ===========================================================================
# PART B helpers: Unverified 64-bit float lattice sums (for exploratory scans)
# ===========================================================================

def eval_zeta_F_float(s: float, x: float, y: float, R: float = 22.0):
    n_max = int(math.ceil(R / math.sqrt(y))) + 1
    R2 = R * R
    zeta = 0.0
    F = 0.0
    for n in range(-n_max, n_max + 1):
        ny2 = (n * y) ** 2
        rem = R2 * y - ny2
        if rem < 0.0:
            continue
        dx = math.sqrt(rem)
        m_min = int(math.ceil(-n * x - dx))
        m_max = int(math.floor(-n * x + dx))
        for m in range(m_min, m_max + 1):
            if m == 0 and n == 0:
                continue
            r2 = ((m + n * x) ** 2 + ny2) / y
            if r2 > R2:
                continue
            inv_rs = r2 ** (-0.5 * s)
            zeta += inv_rs
            F -= (0.5 * s * math.log(r2) + 1.0) * inv_rs
    return zeta, F


def eval_zeta_float(s: float, x: float, y: float, R: float = 22.0) -> float:
    n_max = int(math.ceil(R / math.sqrt(y))) + 1
    R2 = R * R
    zeta = 0.0
    for n in range(-n_max, n_max + 1):
        ny2 = (n * y) ** 2
        rem = R2 * y - ny2
        if rem < 0.0:
            continue
        dx = math.sqrt(rem)
        m_min = int(math.ceil(-n * x - dx))
        m_max = int(math.floor(-n * x + dx))
        for m in range(m_min, m_max + 1):
            if m == 0 and n == 0:
                continue
            r2 = ((m + n * x) ** 2 + ny2) / y
            if r2 > R2:
                continue
            zeta += r2 ** (-0.5 * s)
    return zeta


def opt_rhombic_arc_float(s_v: float, R_val: float = 20.0):
    """Unverified float scan + golden-section minimization restricted to the rhombic arc |z| = 1."""
    sqrt3_2 = math.sqrt(3.0) / 2.0
    fA = eval_zeta_F_float(s_v, 0.5, sqrt3_2, R=R_val)[1]
    best_th = math.pi / 3.0
    best_val = fA
    for k in range(1, 121):
        th = math.pi / 3.0 + (math.pi / 6.0) * k / 120.0
        v = eval_zeta_F_float(s_v, math.cos(th), math.sin(th), R=R_val)[1]
        if v < best_val:
            best_val = v
            best_th = th
    if best_th == math.pi / 3.0:
        a, b = math.radians(64.0), math.radians(74.0)
    else:
        a = max(math.pi / 3.0 + 1e-5, best_th - 0.025)
        b = min(math.pi / 2.0 - 1e-7, best_th + 0.025)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc = eval_zeta_F_float(s_v, math.cos(c), math.sin(c), R=R_val)[1]
    fd = eval_zeta_F_float(s_v, math.cos(d), math.sin(d), R=R_val)[1]
    for _ in range(60):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = eval_zeta_F_float(s_v, math.cos(c), math.sin(c), R=R_val)[1]
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = eval_zeta_F_float(s_v, math.cos(d), math.sin(d), R=R_val)[1]
    th_opt = 0.5 * (a + b)
    f_opt = eval_zeta_F_float(s_v, math.cos(th_opt), math.sin(th_opt), R=R_val)[1]
    return th_opt, f_opt, fA


# ===========================================================================
# Main execution
# ===========================================================================

def _self_test_interval_arithmetic():
    """Verify outward-rounding invariants on exact edge cases (negation, sqrt, zero)."""
    # 1. 30-digit point negation must not truncate under default 28-digit Decimal context
    d30 = Decimal("1.234567890123456789012345678917")
    iv_neg = -Interval.exact(d30)
    exact_neg = d30.copy_negate()
    assert iv_neg.lo <= exact_neg <= iv_neg.hi, f"Negation lost containment: {iv_neg} vs {exact_neg}"

    # 2. sqrt(2) verified against exact rationals: lo^2 < 2 < hi^2
    s2 = Interval.exact(2).sqrt()
    assert Fraction(s2.lo) ** 2 < 2 < Fraction(s2.hi) ** 2, f"sqrt(2) not strictly outward: {s2}"

    # 3. Exact zero and exact square endpoints preserved
    s0 = Interval.exact(0).sqrt()
    assert s0.lo == Decimal(0) and s0.hi == Decimal(0)
    s4 = Interval.exact(4).sqrt()
    assert s4.lo == Decimal(2) and s4.hi == Decimal(2)


def _min_Q_rhombic_arc_float(alpha: float, beta: float, zA_a: float, zA_b: float,
                             thetas_arc, z_arc_b, R_a: float, R_b: float) -> float:
    """Unverified float scan + golden-section refinement for min_{theta in (pi/3, pi/2]} Q_{alpha,beta}(L_{e^{i*theta}})."""
    best_idx = 0
    best_q = float("inf")
    for idx, th in enumerate(thetas_arc):
        qv = (eval_zeta_float(alpha, math.cos(th), math.sin(th), R=R_a) - zA_a) / (z_arc_b[idx] - zA_b)
        if qv < best_q:
            best_q = qv
            best_idx = idx
    # Golden-section refinement around best grid angle
    th0 = thetas_arc[best_idx]
    step = (math.pi / 6.0) / len(thetas_arc)
    a = max(math.pi / 3.0 + 1e-6, th0 - 2.0 * step)
    b = min(math.pi / 2.0, th0 + 2.0 * step)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)

    def q_at(th_v: float) -> float:
        cx, cy = math.cos(th_v), math.sin(th_v)
        return (eval_zeta_float(alpha, cx, cy, R=R_a) - zA_a) / (eval_zeta_float(beta, cx, cy, R=R_b) - zA_b)

    fc, fd = q_at(c), q_at(d)
    for _ in range(35):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = q_at(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = q_at(d)
    return min(best_q, q_at(0.5 * (a + b)))


def _sign_bracket_bisect(diff_fn, beta: float, hi_init: float, n_iter: int = 44):
    """Find root of diff_fn(alpha) = Q(alpha, beta) - alpha/beta = 0 ONLY when a strict
    sign change diff_fn(lo) > 0 > diff_fn(hi) is verified; otherwise return None."""
    lo_a = None
    for eps in (1e-5, 1e-4, 5e-4, 2e-3, 1e-2, 5e-2, 0.25, 1.0):
        cand = beta + eps
        if cand >= hi_init:
            continue
        if diff_fn(cand) > 0.0:
            lo_a = cand
            break
    if lo_a is None:
        return None
    hi_a = hi_init
    while diff_fn(hi_a) >= 0.0:
        hi_a *= 1.5
        if hi_a > 250.0:
            return None
    assert diff_fn(lo_a) > 0.0 and diff_fn(hi_a) < 0.0
    for _ in range(n_iter):
        mid = 0.5 * (lo_a + hi_a)
        if diff_fn(mid) < 0.0:
            hi_a = mid
        else:
            lo_a = mid
    return 0.5 * (lo_a + hi_a)


def main():
    _self_test_interval_arithmetic()
    sqrt3_2 = math.sqrt(3.0) / 2.0
    out = {
        "certificates": {},
        "numerical_observations": {},
    }

    print("=" * 80)
    print("PART A: OUTWARD-ROUNDED 60-DIGIT INTERVAL CERTIFICATES")
    print("=" * 80)
    print("Interval self-tests (30-digit copy_negate, exact Fraction sqrt(2), sqrt(0))  [VERIFIED]")
    print(f"Machin-certified pi in {PI_IV.fmt(30)}")

    # --- Certificate 1: Theorem 1 (local instability & s_loc) ---
    print("\n[Certificate 1] Theorem 1: Local instability of A_2 and s_loc")
    s0_iv = Interval.exact(2) + Interval.exact(4) / (Interval.exact(4) / Interval.exact(3)).ln()
    print(f"  s_0 = 2 + 4/ln(4/3) in {s0_iv.fmt(15)}")

    htp = certify_Htilde_prime_on_interval("15.8", s0_iv)
    print(f"  On [15.8, s_0]: -6*log(l) in {htp['lead_neg'].fmt(8)}, "
          f"k=3,4 ub = {fmt_ceil(htp['k34_ub'], 8)} (< 0.004271), "
          f"k>=7 tail ub = {fmt_ceil(htp['k7_tail_ub'], 8)} (< 0.000159)")
    print(f"  => Htilde'(s) <= {fmt_ceil(htp['total_ub'], 8)} < -0.4270 < 0  [VERIFIED]")

    s_loc_lo_str = "15.88472999430674"
    s_loc_hi_str = "15.88472999430679"
    H_lo = iv_H_A2(s_loc_lo_str, k_cut=300)
    H_hi = iv_H_A2(s_loc_hi_str, k_cut=300)
    assert H_lo.lo > Decimal(0), f"H({s_loc_lo_str}) lower bound not positive: {H_lo}"
    assert H_hi.hi < Decimal(0), f"H({s_loc_hi_str}) upper bound not negative: {H_hi}"
    print(f"  H({s_loc_lo_str}) in {H_lo.fmt_sci(5)} > 0  [VERIFIED]")
    print(f"  H({s_loc_hi_str}) in {H_hi.fmt_sci(5)} < 0  [VERIFIED]")

    out["certificates"]["theorem1"] = {
        "s_termwise_lo": str(s0_iv.lo),
        "s_termwise_hi": str(s0_iv.hi),
        "s_termwise": s0_iv.mid_float(),
        "Htilde_prime_k34_ub": fmt_ceil(htp["k34_ub"], 10),
        "Htilde_prime_k7_tail_ub": fmt_ceil(htp["k7_tail_ub"], 10),
        "Htilde_prime_total_ub": fmt_ceil(htp["total_ub"], 10),
        "s_local_lo": s_loc_lo_str,
        "s_local_hi": s_loc_hi_str,
        "s_local_mid": 0.5 * (float(s_loc_lo_str) + float(s_loc_hi_str)),
        "H_at_lo": [fmt_floor_sci(H_lo.lo, 7), fmt_ceil_sci(H_lo.hi, 7)],
        "H_at_hi": [fmt_floor_sci(H_hi.lo, 7), fmt_ceil_sci(H_hi.hi, 7)],
    }

    # --- Certificate 2: Theorem 2 (global Z^2 disproof & s_Z2) ---
    print("\n[Certificate 2] Theorem 2: Global Z^2 disproof (s >= 17, s >= 16, s_Z2)")
    b17_k3 = iv_F_A2(17, k_cut=3)
    b16_k7 = iv_F_A2(16, k_cut=7)
    z16_u3 = iv_F_Z2(16, u_cut=3)
    assert b17_k3["enclosure"].hi < Decimal(4)
    assert b16_k7["enclosure"].hi < z16_u3["finite"].lo
    print(f"  s=17 (k_cut=3): -F_17(A2) <= {fmt_ceil(b17_k3['enclosure'].hi, 12)} < 4 < -F_17(Z2)  [VERIFIED]")
    print(f"  s=16 (k_cut=7 vs u_cut=3): -F_16(A2) <= {fmt_ceil(b16_k7['enclosure'].hi, 12)} < "
          f"{fmt_floor(z16_u3['finite'].lo, 12)} < -F_16(Z2)  [VERIFIED]")

    dp = certify_Delta_prime_on_interval("15.8", "17")
    print(f"  On [15.8, 17]: A2 k=1 min >= {fmt_floor(dp['a2_first_min_lb'], 8)} (> 0.15535), "
          f"Z2 u=2 max <= {fmt_ceil(dp['z2_u2_max_ub'], 8)} (< 0.031782), "
          f"Z2 u>=4 tail <= {fmt_ceil(dp['z2_tail_max_ub'], 8)} (< 0.004646)")
    print(f"  => Delta'(s) <= {fmt_ceil(dp['total_ub'], 8)} < -0.1189 < 0  [VERIFIED]")

    sz_lo_str = "15.86947892641648"
    sz_hi_str = "15.86947892641661"
    a_lo = iv_F_A2(sz_lo_str, k_cut=300)
    z_lo = iv_F_Z2(sz_lo_str, u_cut=350)
    a_hi = iv_F_A2(sz_hi_str, k_cut=300)
    z_hi = iv_F_Z2(sz_hi_str, u_cut=350)
    assert z_lo["enclosure"].hi < a_lo["enclosure"].lo
    assert a_hi["enclosure"].hi < z_hi["enclosure"].lo
    print(f"  At s={sz_lo_str}: -F(Z2) <= {fmt_ceil(z_lo['enclosure'].hi, 16)} < "
          f"{fmt_floor(a_lo['enclosure'].lo, 16)} <= -F(A2)  [VERIFIED]")
    print(f"  At s={sz_hi_str}: -F(A2) <= {fmt_ceil(a_hi['enclosure'].hi, 16)} < "
          f"{fmt_floor(z_hi['enclosure'].lo, 16)} <= -F(Z2)  [VERIFIED]")

    out["certificates"]["theorem2"] = {
        "s17_k1_shell_lo": fmt_floor(b17_k3["finite"].lo, 12),
        "s17_k1_shell_hi": fmt_ceil(b17_k3["finite"].hi, 12),
        "s17_k1_tail_ub": fmt_ceil(b17_k3["tail_ub"], 12),
        "s17_k1_upper": fmt_ceil(b17_k3["enclosure"].hi, 12),
        "s16_k7_shell_hi": fmt_ceil(b16_k7["finite"].hi, 12),
        "s16_k7_tail_ub": fmt_ceil(b16_k7["tail_ub"], 12),
        "s16_k7_upper": fmt_ceil(b16_k7["enclosure"].hi, 12),
        "s16_z2_two_shells_lo": fmt_floor(z16_u3["finite"].lo, 12),
        "Delta_prime_a2_lb": fmt_floor(dp["a2_first_min_lb"], 10),
        "Delta_prime_z2_u2_ub": fmt_ceil(dp["z2_u2_max_ub"], 10),
        "Delta_prime_z2_tail_ub": fmt_ceil(dp["z2_tail_max_ub"], 10),
        "Delta_prime_total_ub": fmt_ceil(dp["total_ub"], 10),
        "s_Z2_lo": sz_lo_str,
        "s_Z2_hi": sz_hi_str,
        "s_Z2_mid": 0.5 * (float(sz_lo_str) + float(sz_hi_str)),
    }

    # --- Certificate 3: Theorem 3 (Z^2 saddle for s >= 8 + s=15 fixed rhombic witness) ---
    print("\n[Certificate 3] Theorem 3: Z^2 saddle at s >= 8 & certified s = 15 rhombic witness")
    sad = certify_Z2_saddle_at_s8()
    print(f"  s=8 d_xx (u_cut=4): u=2 in {sad['xx_u2'].fmt(8)}, tail_ub={fmt_ceil(sad['xx_tail_ub'], 8)}, "
          f"total <= {fmt_ceil(sad['xx_total_ub'], 8)} < 0 (ratio <= {fmt_ceil(sad['xx_ratio_ub'], 6)} < 1)  [VERIFIED]")
    print(f"  s=8 d_yy (u_cut=4): u=1 = 4, u=2 > 0, u>=4 neg_ub = {fmt_ceil(sad['yy_neg_tail_ub'], 8)} (< 1.032), "
          f"total >= {fmt_floor(sad['yy_total_lb'], 8)} > 0  [VERIFIED]")

    # Fixed witness at s = 15, theta* = 70.2238 deg
    H_15 = iv_H_A2(15, k_cut=150)
    F15_A2 = iv_F_A2(15, k_cut=150)
    F15_rhom = iv_F_rhombic(15, "70.2238", "12")
    # F_15(L_*) - F_15(A_2) = (-F_15(A_2)) - (-F_15(L_*))
    diff_15 = F15_A2["enclosure"] - F15_rhom["enclosure"]
    assert H_15.lo > Decimal("0.12827")
    assert diff_15.hi < Decimal("-0.005631")
    print(f"  s=15 local stability of A2: H(15) in {H_15.fmt(10)} > 0.12827 > 0  [VERIFIED]")
    print(f"  s=15 rhombic witness (theta=70.2238 deg, {F15_rhom['n_included']} vectors, r*=12):")
    print(f"    -F_15(A2)   in {F15_A2['enclosure'].fmt(12)}")
    print(f"    -F_15(L_*)  in {F15_rhom['enclosure'].fmt(12)}")
    print(f"    F_15(L_*) - F_15(A2) in {diff_15.fmt(12)} < -0.005631 < 0  [VERIFIED]")

    out["certificates"]["theorem3"] = {
        "s8_xx_u2_hi": fmt_ceil(sad["xx_u2"].hi, 10),
        "s8_xx_tail_ub": fmt_ceil(sad["xx_tail_ub"], 10),
        "s8_xx_total_ub": fmt_ceil(sad["xx_total_ub"], 10),
        "s8_xx_ratio_ub": fmt_ceil(sad["xx_ratio_ub"], 10),
        "s8_yy_neg_tail_ub": fmt_ceil(sad["yy_neg_tail_ub"], 10),
        "s8_yy_total_lb": fmt_floor(sad["yy_total_lb"], 10),
        "s15_witness": {
            "s": 15,
            "theta_deg": "70.2238",
            "H15_lo": fmt_floor(H_15.lo, 12),
            "H15_hi": fmt_ceil(H_15.hi, 12),
            "negF15_A2_lo": fmt_floor(F15_A2["enclosure"].lo, 12),
            "negF15_A2_hi": fmt_ceil(F15_A2["enclosure"].hi, 12),
            "negF15_rhom_lo": fmt_floor(F15_rhom["enclosure"].lo, 12),
            "negF15_rhom_hi": fmt_ceil(F15_rhom["enclosure"].hi, 12),
            "F15_diff_lo": fmt_floor(diff_15.lo, 12),
            "F15_diff_hi": fmt_ceil(diff_15.hi, 12),
        },
    }

    # --- Certificate 4: Certified Lennard-Jones quotient counterexamples ---
    print("\n[Certificate 4] Theorem 4: Outward-rounded counterexamples to Q_{alpha,beta}(L) >= alpha/beta")
    # (alpha, beta, rhombic_deg, check_Z2, k_cut_A2, u_cut_Z2, r_star_rhom)
    certified_lj_specs = [
        (32, 6,  "66.2", False, 800, 900, "28"),
        (44, 6,  "64.5", True,  800, 900, "28"),
        (22, 11, "67.8", False, 160, 200, "13"),
        (24, 12, "67.0", True,  160, 200, "13"),
        (16, 15, "68.7", False, 120, 150, "11"),
        (17, 15, "68.3", True,  120, 150, "11"),
        (30, 15, "65.3", True,  120, 150, "11"),
        (40, 20, "63.8", True,  100, 120, "10"),
        (60, 30, "62.3", True,  80,  100, "9"),
    ]
    zeta_A2_cache = {}
    zeta_Z2_cache = {}
    certified_lj = []
    for alpha, beta, th_deg, check_z2, k_cut, u_cut, r_star_r in certified_lj_specs:
        if (alpha, k_cut) not in zeta_A2_cache:
            zeta_A2_cache[(alpha, k_cut)] = iv_zeta_A2(alpha, k_cut)
        if (beta, k_cut) not in zeta_A2_cache:
            zeta_A2_cache[(beta, k_cut)] = iv_zeta_A2(beta, k_cut)
        zA_a = zeta_A2_cache[(alpha, k_cut)]
        zA_b = zeta_A2_cache[(beta, k_cut)]
        ratio_iv = Interval.exact(alpha) / Interval.exact(beta)

        # Rhombic witness
        zR_a = iv_zeta_rhombic(alpha, th_deg, r_star_r)
        zR_b = iv_zeta_rhombic(beta, th_deg, r_star_r)
        denom_R = zR_b - zA_b
        assert denom_R.lo > Decimal(0), f"Denominator for ({alpha},{beta}) rhombic not > 0"
        Q_R = (zR_a - zA_a) / denom_R
        assert Q_R.hi < ratio_iv.lo, f"Rhombic witness failed for ({alpha},{beta}): {Q_R} vs {ratio_iv}"

        entry = {
            "alpha": alpha,
            "beta": beta,
            "ratio_lo": fmt_floor(ratio_iv.lo, 10),
            "rhombic_theta_deg": th_deg,
            "Q_rhombic_lo": fmt_floor(Q_R.lo, 8),
            "Q_rhombic_hi": fmt_ceil(Q_R.hi, 8),
            "Z2_certified_counterexample": False,
        }
        msg = (f"  ({alpha:2d},{beta:2d}) a/b={alpha/beta:7.4f}: "
               f"rhombic({th_deg} deg) Q in {Q_R.fmt(6)} < a/b [VERIFIED]")
        if check_z2:
            if (alpha, u_cut) not in zeta_Z2_cache:
                zeta_Z2_cache[(alpha, u_cut)] = iv_zeta_Z2(alpha, u_cut)
            if (beta, u_cut) not in zeta_Z2_cache:
                zeta_Z2_cache[(beta, u_cut)] = iv_zeta_Z2(beta, u_cut)
            zZ_a = zeta_Z2_cache[(alpha, u_cut)]
            zZ_b = zeta_Z2_cache[(beta, u_cut)]
            denom_Z = zZ_b - zA_b
            assert denom_Z.lo > Decimal(0)
            Q_Z = (zZ_a - zA_a) / denom_Z
            assert Q_Z.hi < ratio_iv.lo, f"Z2 witness failed for ({alpha},{beta}): {Q_Z} vs {ratio_iv}"
            entry["Z2_certified_counterexample"] = True
            entry["Q_Z2_lo"] = fmt_floor(Q_Z.lo, 8)
            entry["Q_Z2_hi"] = fmt_ceil(Q_Z.hi, 8)
            msg += f" | Z^2 Q in {Q_Z.fmt(6)} < a/b [VERIFIED]"
        print(msg)
        certified_lj.append(entry)

    out["certificates"]["theorem4_counterexamples"] = certified_lj

    # =========================================================================
    # PART B: NUMERICAL OBSERVATIONS (UNVERIFIED 64-BIT FLOAT RHOMBIC-ARC SCANS)
    # =========================================================================
    print("\n" + "=" * 80)
    print("PART B: NUMERICAL OBSERVATIONS (UNVERIFIED FLOATING-POINT RHOMBIC-ARC SCANS)")
    print("NOTE: Restricted to the rhombic arc |z|=1; does NOT certify global optimality on D.")
    print("=" * 80)

    # Finite-difference sanity check of Hess F_s(z_0) = (2/3) Delta_H F_s(A2) I_2
    print("\n[Observation B1] Finite-difference check of isotropic Hessian at z_0:")
    hess_checks = []
    eps = 1e-4
    for s_val in [14, 15, 16, 18, 20]:
        _, f0 = eval_zeta_F_float(float(s_val), 0.5, sqrt3_2, R=22.0)
        _, fxp = eval_zeta_F_float(float(s_val), 0.5 + eps, sqrt3_2, R=22.0)
        _, fxm = eval_zeta_F_float(float(s_val), 0.5 - eps, sqrt3_2, R=22.0)
        _, fyp = eval_zeta_F_float(float(s_val), 0.5, sqrt3_2 + eps, R=22.0)
        _, fym = eval_zeta_F_float(float(s_val), 0.5, sqrt3_2 - eps, R=22.0)
        fxx = (fxp + fxm - 2.0 * f0) / (eps * eps)
        fyy = (fyp + fym - 2.0 * f0) / (eps * eps)
        H_iv = iv_H_A2(s_val, k_cut=100)
        pred = float((Decimal(s_val * s_val) / Decimal(6)) * (H_iv.lo + H_iv.hi) / Decimal(2))
        hess_checks.append({"s": s_val, "fxx": fxx, "fyy": fyy, "analytic": pred})
        print(f"  s={s_val:2d}: fd f_xx={fxx:+.8f}, fd f_yy={fyy:+.8f}, (2/3)Delta_H={pred:+.8f}")

    # Rhombic-arc competing branch crossing s_arc (unverified float bisection on |z|=1)
    lo, hi = 14.85, 14.92
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        _, f_opt, fA = opt_rhombic_arc_float(mid, R_val=22.0)
        if f_opt < fA:
            hi = mid
        else:
            lo = mid
    s_arc = 0.5 * (lo + hi)
    th_arc, _, fA_arc = opt_rhombic_arc_float(s_arc, R_val=22.0)
    print(f"\n[Observation B2] Rhombic-arc competing-branch crossing (not a global proof on D):")
    print(f"  s_arc ~ {s_arc:.12f}, theta_arc ~ {math.degrees(th_arc):.6f} deg")

    # Fig 1 curves
    fig1_data = []
    for k in range(0, 121):
        s_v = 13.0 + 11.0 * k / 120.0
        fA = eval_zeta_F_float(s_v, 0.5, sqrt3_2, R=18.0)[1]
        fZ = eval_zeta_F_float(s_v, 0.0, 1.0, R=18.0)[1]
        if s_v <= s_arc:
            fmin = fA
            th_deg = 60.0
        else:
            th_opt, f_opt, _ = opt_rhombic_arc_float(s_v, R_val=18.0)
            fmin = min(fA, f_opt)
            th_deg = math.degrees(th_opt) if f_opt < fA else 60.0
        fig1_data.append({"s": round(s_v, 6), "F_A2": fA, "F_Z2": fZ, "F_arc_min": fmin, "theta_deg": th_deg})

    # Table 1: rhombic-arc minimizer vs heuristic shear scaling delta_heur(s)
    print("\n[Observation B3] Rhombic-arc minimizer vs heuristic shear scaling delta_heur(s):")
    arc_table = []
    for s_v in [15, 16, 17, 18, 20, 22, 25, 30, 35, 40]:
        th_opt, f_opt, fA = opt_rhombic_arc_float(float(s_v), R_val=18.0)
        fZ = eval_zeta_F_float(float(s_v), 0.0, 1.0, R=18.0)[1]
        delta_num = math.pi / 2.0 - th_opt
        delta_heur = math.sqrt((s_v * math.log(2.0) - 2.0) * (2.0 ** (-0.5 * s_v)))
        arc_table.append({
            "s": s_v,
            "F_A2": fA,
            "F_Z2": fZ,
            "F_arc_min": f_opt,
            "theta_deg": math.degrees(th_opt),
            "delta_num": delta_num,
            "delta_heur": delta_heur,
            "ratio": delta_num / delta_heur,
        })
        print(f"  s={s_v:2d}: F(A2)={fA:9.5f}, F(Z2)={fZ:9.5f}, F_arc={f_opt:9.5f}, "
              f"th_arc={math.degrees(th_opt):7.4f} deg, d/d_heur={delta_num/delta_heur:.5f}")

    # Fig 2 dense curve
    fig2_data = []
    for k in range(0, 101):
        s_v = 14.0 + 26.0 * k / 100.0
        if s_v < s_arc:
            fig2_data.append({"s": round(s_v, 4), "theta_deg": 60.0, "delta_num": None, "delta_heur": None})
        else:
            th_opt, _, _ = opt_rhombic_arc_float(s_v, R_val=16.0)
            dn = math.pi / 2.0 - th_opt
            dh = math.sqrt((s_v * math.log(2.0) - 2.0) * (2.0 ** (-0.5 * s_v)))
            fig2_data.append({"s": round(s_v, 4), "theta_deg": math.degrees(th_opt), "delta_num": dn, "delta_heur": dh})

    # Exploratory Table 2 & Fig 3 boundary on rhombic arc
    print("\n[Observation B4] Exploratory rhombic-arc scan for Lennard-Jones pairs:")
    lj_pairs = [(12, 6), (24, 6), (32, 6), (44, 6), (20, 10), (22, 11), (24, 12),
                (16, 15), (17, 15), (30, 15), (40, 20), (60, 30)]
    cert_map = {(c["alpha"], c["beta"]): c for c in certified_lj}
    lj_table = []
    for alpha, beta in lj_pairs:
        R_b = 26.0 if beta <= 6 else 20.0
        zA_a = eval_zeta_float(alpha, 0.5, sqrt3_2, R=20.0)
        zA_b = eval_zeta_float(beta, 0.5, sqrt3_2, R=R_b)
        zZ_a = eval_zeta_float(alpha, 0.0, 1.0, R=20.0)
        zZ_b = eval_zeta_float(beta, 0.0, 1.0, R=R_b)
        Q_Z2 = (zZ_a - zA_a) / (zZ_b - zA_b)
        min_Q = Q_Z2
        best_deg = 90.0
        for k in range(1, 181):
            th = math.pi / 3.0 + (math.pi / 6.0) * k / 180.0
            cx, cy = math.cos(th), math.sin(th)
            q_val = (eval_zeta_float(alpha, cx, cy, R=18.0) - zA_a) / (eval_zeta_float(beta, cx, cy, R=R_b) - zA_b)
            if q_val < min_Q:
                min_Q = q_val
                best_deg = math.degrees(th)
        ratio = alpha / beta
        V_A2 = (zA_a / zA_b) ** (2.0 / (alpha - beta))
        V_ab_arc = (min_Q / ratio) ** (2.0 / (alpha - beta))
        V_Z2 = (Q_Z2 / ratio) ** (2.0 / (alpha - beta))
        status = "certified_fail" if (alpha, beta) in cert_map else (
            "proved_in_Betermin2023" if (alpha, beta) in ((12, 6), (24, 6)) else "arc_above_ratio_unverified"
        )
        lj_table.append({
            "alpha": alpha, "beta": beta, "ratio": ratio,
            "Q_Z2": Q_Z2, "Q_min_arc": min_Q, "theta_min_deg": best_deg,
            "V_A2": V_A2, "V_ab_arc": V_ab_arc, "V_Z2": V_Z2,
            "status": status,
        })
        print(f"  ({alpha:2d},{beta:2d}) [{status:26s}]: a/b={ratio:6.4f} | "
              f"Q_arc={min_Q:6.4f} ({best_deg:5.1f} deg) | Q_Z2={Q_Z2:6.4f} | V_arc={V_ab_arc:.5f} | V_A2={V_A2:.5f}")

    fig3_boundary = []
    betas_grid = [4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0, 11.0, 12.0,
                  13.0, 14.0, 14.5, 14.8, 14.888, 15.2, 15.6, 15.869, 16.5, 17.5, 19.0, 20.0]
    thetas_arc = [math.pi / 3.0 + (math.pi / 6.0) * k / 120.0 for k in range(1, 121)]
    s_Z2_hi_f = float(sz_hi_str)
    for beta in betas_grid:
        R_b = 32.0 if beta <= 5.5 else 22.0
        R_a = 22.0
        zA_b = eval_zeta_float(beta, 0.5, sqrt3_2, R=R_b)
        zZ_b = eval_zeta_float(beta, 0.0, 1.0, R=R_b)
        z_arc_b = [eval_zeta_float(beta, math.cos(th), math.sin(th), R=R_b) for th in thetas_arc]

        # 1. Sign-bracketed Z^2 boundary alpha_Z2(beta)
        if beta >= s_Z2_hi_f:
            alpha_z2 = beta
        else:
            def diff_z2(a_v: float) -> float:
                r_use = R_b if a_v < 8.0 else R_a
                q_v = (eval_zeta_float(a_v, 0.0, 1.0, R=r_use) - eval_zeta_float(a_v, 0.5, sqrt3_2, R=r_use)) / (zZ_b - zA_b)
                return q_v - a_v / beta

            alpha_z2 = _sign_bracket_bisect(diff_z2, beta, hi_init=80.0, n_iter=48)

        # 2. Sign-bracketed rhombic-arc boundary alpha_rhom(beta)
        if beta >= s_arc:
            alpha_rhom = beta
        else:
            hi_r = alpha_z2 if alpha_z2 is not None else 80.0

            def diff_arc(a_v: float) -> float:
                r_use = R_b if a_v < 8.0 else R_a
                zA_m = eval_zeta_float(a_v, 0.5, sqrt3_2, R=r_use)
                min_q = _min_Q_rhombic_arc_float(a_v, beta, zA_m, zA_b, thetas_arc, z_arc_b, r_use, R_b)
                return min_q - a_v / beta

            alpha_rhom = _sign_bracket_bisect(diff_arc, beta, hi_init=hi_r, n_iter=44)

        fig3_boundary.append({"beta": beta, "alpha_rhom": alpha_rhom, "alpha_Z2": alpha_z2})
        a_r_s = f"{alpha_rhom:.5f}" if alpha_rhom is not None else "None"
        a_z_s = f"{alpha_z2:.5f}" if alpha_z2 is not None else "None"
        print(f"  Fig 3 sign-bracketed boundary beta={beta:6.3f}: alpha_rhom={a_r_s}, alpha_Z2={a_z_s}")

    out["numerical_observations"] = {
        "hess_fd_checks": hess_checks,
        "s_arc": s_arc,
        "theta_arc_deg": math.degrees(th_arc),
        "F_at_s_arc": fA_arc,
        "arc_table": arc_table,
        "fig1_data": fig1_data,
        "fig2_data": fig2_data,
        "lj_table_arc_scan": lj_table,
        "fig3_boundary_arc_scan": fig3_boundary,
        "hard_disk_covolume": sqrt3_2,
    }

    out_path = Path(__file__).resolve().parent / "results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nPart A interval certificates verified; Part B rhombic-arc numerical data exported to {out_path}")


if __name__ == "__main__":
    main()
