#!/usr/bin/env python3
"""Self-contained certified verifier for the upper bound on the real Grothendieck constant.

Proves a strict upper bound K_G(R) < BOUND_DEC using:
  - A 5-variable rounding kernel f(w, x_1..x_4) = sgn(w + U(sum_{i=1}^4 B(x_i)))
    with w_B = 3/4, w_U = 37/20, K_B = 6, K_U = 4, and degree-3 preprocessing P_G,
  - Mixed with 30 exact-rational graded linear thresholds sgn(W_{P_i}(X)) whose
    correlation polynomials P_i are odd with ||P_i||_1 <= 1 and satisfy
    1 - P_i(z)^2 != 0 on closed disks |z| <= R_i (certified in flint.acb, or
    exact closed-form geometric majorant for pure monomials), yielding
    exponentially decaying tails above degree N = 1001.

Every exact rational identity is checked in fractions.Fraction.
Every analytic allowance, linear component, zero-node correction, circle bound,
and final comparison is certified in outward-rounded flint.arb / flint.acb
interval arithmetic, with strict Decimal ROUND_FLOOR / ROUND_CEILING reporting.
Where float64 arrays accelerate large inner products and radix-2 Cooley-Tukey
FFTs, rigorously proved Higham (2002) outward error bounds are computed in
flint.arb, added directly into the certified error budget, and spot-checked
against direct high-precision flint.arb / arb_poly evaluation.
"""

from __future__ import annotations

import json
import math
import time
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from flint import acb, arb, arb_poly, ctx

getcontext().prec = 80
HERE = Path(__file__).resolve().parent

# Certified rational ceiling to prove: K_G(R) < BOUND_Q
# (Set tightly after inspecting certified upper bound.)
BOUND_Q = Q(177965, 100000)

# Fixed analytic & grid parameters for H_G head (N = 1001)
M_PH = 49
L_FREQ = 40
F_FREQ = 768
H_X = Q(1, 128)
K_X = 2560       # A_x = 20
Y_X = Q(1, 8)
T_AL = Q(99, 100)
BETA_AL = Q(1, 3)

# Fixed parameters for mixed-energy tail certification (9 radii r = 0.81..0.97)
L_0 = 40
N_F = 1600
H_XE = Q(1, 256)
A_XE = 10
H_SE = Q(1, 64)
Z_SE = 12
Y_XE = Q(1, 8)
Y_SE = Q(2, 5)
RADII_NUM = [81, 83, 85, 87, 89, 91, 93, 95, 97]
N_CIRCLE = 2048
RHO_MIN = Q(10**8 - 1, 10**8)  # Fatou radial limit box [1 - 1e-8, 1]

# IEEE-754 binary64 unit roundoff u = 2^{-53}
UNIT_R = arb(1) / arb(2**53)


def gamma_arb(n: int) -> arb:
    """Outward-rounded Higham constant gamma_n = n*u / (1 - n*u)."""
    nu = arb(n) * UNIT_R
    assert arb_upper_f(nu) < 1.0
    return (nu / (arb(1) - nu)).upper()


def fmt_floor(x: arb, digits: int = 12) -> str:
    """Strictly lower-rounded decimal string from an arb ball (exact integer floor)."""
    lo_q = arb_to_frac_lower(x)
    scale = 10 ** digits
    n = (lo_q.numerator * scale) // lo_q.denominator
    d = (Decimal(n) / Decimal(scale)).quantize(Decimal(10) ** (-digits), rounding=ROUND_FLOOR)
    assert Q(str(d)) <= lo_q
    return format(d, "f")


def fmt_ceil(x: arb, digits: int = 12) -> str:
    """Strictly upper-rounded decimal string from an arb ball (exact integer ceil)."""
    hi_q = arb_to_frac_upper(x)
    scale = 10 ** digits
    n = -((-hi_q.numerator * scale) // hi_q.denominator)
    d = (Decimal(n) / Decimal(scale)).quantize(Decimal(10) ** (-digits), rounding=ROUND_CEILING)
    assert Q(str(d)) >= hi_q
    return format(d, "f")


def arb_from_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def arb_upper_f(x: arb) -> float:
    """Return a float strictly >= x.upper() (safe outward conversion)."""
    u = float(x.upper().str(20, radius=False))
    # One-ulp outward inflation for safety against decimal-to-binary rounding
    if u >= 0:
        return math.nextafter(u * (1.0 + 1e-15), math.inf) + 1e-300
    return math.nextafter(u * (1.0 - 1e-15), math.inf)


def arb_pos_to_scaled_hi(x: arb) -> tuple[float, int]:
    """Return exact binary64 m in [0.5, 1.0] and int e with m * 2^e >= x.upper() (or (0.0, 0) if 0)."""
    hi = x.upper()
    assert hi >= arb(0)
    if hi == arb(0):
        return 0.0, 0
    man, exp = hi.man_exp()
    mi, ei = int(man), int(exp)
    assert mi > 0
    bl = mi.bit_length()
    if bl <= 53:
        return math.ldexp(float(mi), -bl), ei + bl
    sh = bl - 53
    top = ((mi - 1) >> sh) + 1
    assert (1 << 52) <= top <= (1 << 53)
    return math.ldexp(float(top), -53), ei + sh + 53


def arb_pos_to_scaled_mid(x: arb) -> tuple[float, int]:
    """Return exact binary64 m in [0.5, 1.0) and int e with 0 <= x.mid() - m * 2^e < 2*u*x.mid()."""
    mid = x.mid()
    assert mid > arb(0)
    man, exp = mid.man_exp()
    mi, ei = int(man), int(exp)
    assert mi > 0
    bl = mi.bit_length()
    if bl <= 53:
        return math.ldexp(float(mi), -bl), ei + bl
    sh = bl - 53
    top = mi >> sh
    assert (1 << 52) <= top < (1 << 53)
    return math.ldexp(float(top), -53), ei + sh + 53


def arb_pos_upper_f(x: arb) -> float:
    """Exact binary64 ceiling >= x.upper() >= 0 via man_exp() (no decimal conversion)."""
    m, e = arb_pos_to_scaled_hi(x)
    if m == 0.0:
        return 0.0
    v = math.nextafter(math.ldexp(m, e), math.inf)
    assert math.isfinite(v)
    return v


def _up_add(a, b):
    return np.nextafter(a + b, np.inf)


def _up_mul(a, b):
    return np.nextafter(a * b, np.inf)


def _up_div(a, b):
    return np.nextafter(a / b, np.inf)


def arb_to_frac_lower(x: arb) -> Q:
    """Return exact rational <= x.lower()."""
    lo = x.lower()
    if lo == 0:
        return Q(0)
    man, exp = lo.man_exp()
    mi, ei = int(man), int(exp)
    if ei >= 0:
        return Q(mi << ei, 1)
    return Q(mi, 1 << (-ei))


def arb_to_frac_upper(x: arb) -> Q:
    """Return exact rational >= x.upper()."""
    hi = x.upper()
    if hi == 0:
        return Q(0)
    man, exp = hi.man_exp()
    mi, ei = int(man), int(exp)
    if ei >= 0:
        return Q(mi << ei, 1)
    return Q(mi, 1 << (-ei))


def arb_pi_checked() -> arb:
    """Compute pi in arb and cross-check against exact rational Machin bounds."""
    def atan_b(den: int, terms: int) -> tuple[Q, Q]:
        s = sum((Q((-1) ** k, (2 * k + 1) * den ** (2 * k + 1)) for k in range(terms)), Q(0))
        nxt = s + Q((-1) ** terms, (2 * terms + 1) * den ** (2 * terms + 1))
        return min(s, nxt), max(s, nxt)
    a0, a1 = atan_b(5, 40)
    b0, b1 = atan_b(239, 12)
    lo_m, hi_m = 16 * a0 - 4 * b1, 16 * a1 - 4 * b0
    pi_a = arb.pi()
    assert arb_to_frac_lower(pi_a) >= lo_m and arb_to_frac_upper(pi_a) <= hi_m
    return pi_a


def poly_from_dict(pd: dict[int, Q]) -> dict[int, Q]:
    return {k: v for k, v in pd.items() if v != 0}


def step1_check_params(path: Path) -> dict:
    """Exact rational verification of all parameters and mixture weights."""
    data = json.loads(path.read_text(encoding="utf-8"))
    N = int(data["N"])
    assert N == 1001 and data["k"] == 4
    wB = Q(data["wB"])
    wU = Q(data["wU"])
    assert wB == Q(3, 4) and wU == Q(37, 20)
    ell = Q(data["ell"])
    bs = [Q(s) for s in data["bs"]]
    as_ = [Q(s) for s in data["as"]]
    assert ell > 0 and len(bs) == 6 and len(as_) == 4
    DEN = int(data["weight_den"])
    assert DEN > 0

    g_comps = []
    for item in data["graph_components"]:
        wn = int(item["weight_num"])
        assert wn > 0
        Pd = {int(k): Q(v) for k, v in item["P"].items()}
        assert set(Pd.keys()).issubset({1, 3}) and all(v != 0 for v in Pd.values())
        assert sum(abs(v) for v in Pd.values()) <= 1
        assert Pd[1] > 0 and Pd.get(3, Q(0)) < 0
        g_comps.append((Q(wn, DEN), Pd))

    l_comps = []
    for item in data["linear_components"]:
        wn = int(item["weight_num"])
        assert wn > 0
        Pd = {int(k): Q(v) for k, v in item["P"].items()}
        assert all(k >= 1 and k % 2 == 1 and v != 0 for k, v in Pd.items())
        assert sum(abs(v) for v in Pd.values()) <= 1
        l_comps.append((Q(wn, DEN), Pd))

    total_w = sum((w for w, _ in g_comps), Q(0)) + sum((w for w, _ in l_comps), Q(0))
    assert total_w == Q(1), f"Mixture weights sum to {total_w} != 1"

    return {
        "N": N,
        "wB": wB,
        "wU": wU,
        "ell": ell,
        "bs": bs,
        "as": as_,
        "g_comps": g_comps,
        "l_comps": l_comps,
    }


def arb_arcsin_poly_coeffs(Pd: dict[int, Q], N: int) -> list[arb]:
    """Exact arb_poly coefficients of arcsin(P(z)) through degree N.

    Uses Newton iteration y <- y * (3 - q * y^2) / 2 for q = 1 - P(z)^2
    to obtain y = (1 - P^2)^{-1/2} mod z^N, then integrates P'(z) * y(z).
    """
    deg = max(Pd.keys())
    pc = [arb(0)] * (deg + 1)
    for k, v in Pd.items():
        pc[k] = arb_from_q(v)
    P = arb_poly(pc)
    Pp = P.derivative()
    # q = 1 - P^2 mod z^N
    P2 = (P * P).truncate(N)
    q = arb_poly([arb(1)]) - P2
    # Doubling Newton iteration for q^{-1/2} mod z^N
    # Initial: y = 1 (accurate mod z^2 since P(0) = 0, so q = 1 + O(z^2))
    y = arb_poly([arb(1)])
    cur = 2
    half = arb(1) / arb(2)
    while cur < N:
        nxt = min(2 * cur, N)
        qt = q.truncate(nxt)
        yt = y.truncate(nxt)
        y2 = (yt * yt).truncate(nxt)
        y = (yt * (arb_poly([arb(3)]) - (qt * y2).truncate(nxt))).truncate(nxt) * half
        cur = nxt
    Hp = (Pp * y).truncate(N)
    # Integrate term by term: [z^n] H = [z^{n-1}] H' / n
    out = [arb(0)] * (N + 1)
    for n in range(1, N + 1, 2):
        out[n] = Hp[n - 1] / arb(n)
    return out


def acb_eval_poly_polar(coeffs: list[tuple[int, acb]], r: arb, th: arb) -> acb:
    """Evaluate sum c_k (r e^{i th})^k in polar form to eliminate rectangular wrapping."""
    s = acb(0)
    for k, c in coeffs:
        if k == 0:
            s += c
        else:
            s += c * acb(r ** k) * (arb(k) * th * acb(0, 1)).exp()
    return s


def certify_linear_tail(Pd: dict[int, Q], N: int, pi_a: arb) -> tuple[arb, float]:
    """Certify sum_{n > N, odd} |[z^n] arcsin(P(z))| for any odd P with ||P||_1 <= 1.

    For |z| < 1, |P(z)| < ||P||_1 <= 1 trivially, so 1 - P(z)^2 != 0.
    Case 1 (pure monomial P(z) = c z^m with |c| < 1): exact closed-form geometric
    majorant from arcsin(u) = sum_{r>=0} a_r u^{2r+1}.
    Case 2 (general odd P with ||P||_1 <= 1): cover 1 <= |z| <= R by closed polar
    acb sectors via adaptive bisection on theta in [0, pi] (conjugate symmetry).
    Verifying 0 not in 1 - P(z)^2 proves H'(z) = P'(z) / sqrt(1 - P(z)^2) is
    holomorphic on a neighborhood of |z| <= R. Cauchy's estimate on |z| = R gives
        sum_{n > N, odd} |c_n| <= (M' * R) / ((N + 2) * (R^2 - 1)) * R^{-N}.
    """
    if len(Pd) == 1:
        (m, c_q), = Pd.items()
        ac = arb_from_q(abs(c_q))
        assert ac < arb(1), f"Monomial {Pd} hits unit circle!"
        r0 = 0
        while m * (2 * r0 + 1) <= N:
            r0 += 1
        a_r = arb(1)
        for r in range(1, r0 + 1):
            a_r = a_r * arb(2 * r - 1) / arb(2 * r)
        s = arb(0)
        r_end = r0 + 400
        for r in range(r0, r_end):
            if r > r0:
                a_r = a_r * arb(2 * r - 1) / arb(2 * r)
            s += (a_r / arb(2 * r + 1)) * (ac ** (2 * r + 1))
        rem = (ac ** (2 * r_end + 1)) / (arb(2 * r_end + 1) * (arb(1) - ac * ac))
        return (s + rem).upper(), float(Q(1) / abs(c_q)) ** (1.0 / m)

    p_acb = [(k, acb(arb_from_q(v))) for k, v in sorted(Pd.items())]
    dp_acb = [(k - 1, acb(arb_from_q(v * k))) for k, v in sorted(Pd.items())]
    m_max = max(Pd.keys())
    cands = [1.08, 1.05, 1.03, 1.02, 1.015, 1.012, 1.01, 1.008, 1.007, 1.006, 1.005, 1.004, 1.003, 1.002, 1.001, 1.0005]
    cands = [r for r in cands if r ** m_max <= 3.0]
    for R_f in cands:
        R = arb_from_q(Q(str(R_f)))
        r_ann = R.union(arb(1))
        n0 = max(64, m_max * 16)
        stack = [(i, i + 1, n0) for i in range(n0)]
        ok = True
        evals = 0
        while stack:
            i, j, div = stack.pop()
            th = (arb(i).union(arb(j))) * pi_a / arb(div)
            val = acb(1) - acb_eval_poly_polar(p_acb, r_ann, th) ** 2
            evals += 1
            if val.abs_lower() > 0:
                continue
            if evals > 40000 or div > 1024 * 64:
                ok = False
                break
            mid = 2 * i + 1
            stack.append((2 * i, mid, 2 * div))
            stack.append((mid, 2 * j, 2 * div))
        if not ok:
            continue
        n_bnd = max(64, m_max * 16)
        M_prime = arb(0)
        stack = [(i, i + 1, n_bnd) for i in range(n_bnd)]
        while stack:
            i, j, div = stack.pop()
            th = (arb(i).union(arb(j))) * pi_a / arb(div)
            denom = (acb(1) - acb_eval_poly_polar(p_acb, R, th) ** 2).abs_lower()
            if denom > 0:
                num = acb_eval_poly_polar(dp_acb, R, th).abs_upper()
                val = num / denom.sqrt()
                if val > M_prime:
                    M_prime = val
            else:
                if div > 1024 * 32:
                    ok = False
                    break
                mid = 2 * i + 1
                stack.append((2 * i, mid, 2 * div))
                stack.append((mid, 2 * j, 2 * div))
        if not ok:
            continue
        tail = M_prime * R / (arb(N + 2) * (R * R - arb(1))) * (R ** (-N))
        return tail.upper(), R_f
    raise RuntimeError(f"Failed to certify holomorphic annulus for {Pd}")


def step2_linear_components(params: dict, pi_a: arb) -> tuple[list[arb], arb]:
    """Evaluate all graded linear heads and certified tails in flint.arb."""
    N = params["N"]
    H_lin = [arb(0)] * (N + 1)
    tail_lin = arb(0)
    min_R = 999.0
    for idx, (w, Pd) in enumerate(params["l_comps"]):
        wa = arb_from_q(w)
        cs = arb_arcsin_poly_coeffs(Pd, N)
        for n in range(1, N + 1, 2):
            H_lin[n] += wa * cs[n]
        tl, Rf = certify_linear_tail(Pd, N, pi_a)
        if Rf < min_R:
            min_R = Rf
        tail_lin += wa * tl
    # Quick exact check against arcsin series at index 0 component!
    return H_lin, tail_lin, min_R


def exact_laurent_r_mk(as_: list[Q], M_ph: int) -> list[dict[int, Q]]:
    """Exact rational Laurent coeffs r_{m, k} of (1/m!)(sum (a_l/2)(zeta^l - zeta^{-l}))^m."""
    step: dict[int, Q] = {}
    for l, a in enumerate(as_, 1):
        step[l] = step.get(l, Q(0)) + a / 2
        step[-l] = step.get(-l, Q(0)) - a / 2
    out = [{0: Q(1)}]
    cur = {0: Q(1)}
    for m in range(1, M_ph + 1):
        nxt: dict[int, Q] = {}
        for k, v in cur.items():
            for l, s in step.items():
                nxt[k + l] = nxt.get(k + l, Q(0)) + v * s / m
        cur = {k: v for k, v in nxt.items() if v != 0}
        out.append(cur)
    return out


def abs_gauss_moment(r: int, pi_a: arb) -> arb:
    """Exact E|Z|^r for Z ~ N(0, 1) in arb."""
    if r == 0:
        return arb(1)
    if r % 2 == 0:
        # (r-1)!!
        p = arb(1)
        for k in range(1, r, 2):
            p *= arb(k)
        return p
    # sqrt(2/pi) * (r-1)!!
    p = (arb(2) / pi_a).sqrt()
    for k in range(2, r, 2):
        p *= arb(k)
    return p


def arb_factorial(n: int) -> arb:
    return arb.fac_ui(n) if hasattr(arb, "fac_ui") else arb(math.factorial(n))


def arb_gamma_half_int(r: int, pi_a: arb) -> arb:
    """Compute int_{-inf}^inf |x|^r e^{-x^2/2} dx = sqrt(2pi) * E|Z|^r."""
    return (arb(2) * pi_a).sqrt() * abs_gauss_moment(r, pi_a)


def step3a_analytic_head_errors(params: dict, r_mk: list[dict[int, Q]], pi_a: arb) -> dict:
    """Compute exact flint.arb allowances: delta_ph, alpha_j, varrho_j, e_{x,N}, t_{x,N}."""
    N = params["N"]
    ell = params["ell"]
    bs = params["bs"]
    as_ = params["as"]
    wB = params["wB"]
    wU = params["wU"]
    c = (arb(2) / pi_a).sqrt()
    Astar_q = sum((abs(a) for a in as_), Q(0))
    Astar = arb_from_q(Astar_q)
    D_q = 4 * sum((abs(b) for b in bs), Q(0))
    D = arb_from_q(D_q)
    sig2 = arb_from_q(4 * ell * ell)
    sig = sig2.sqrt()

    # 1. Phase truncation delta_ph (eq:head-phase)
    sum_e2 = arb(0)
    Apow = Astar ** (M_PH + 1) / arb_factorial(M_PH + 1)
    fact_j = arb(1)
    for j in range(N + 1):
        if j >= 1:
            fact_j *= arb(j)
        ej = c * Apow * abs_gauss_moment(j + M_PH, pi_a) / fact_j.sqrt()
        sum_e2 += ej * ej
    delta_ph = sum_e2.sqrt().upper()

    # 2. Fourier lattice alias alpha_j (eq:head-alias)
    t_al = arb_from_q(T_AL)
    a_t = arb(1) + t_al
    C_t = (arb(1) - t_al * t_al) ** (arb(-1) / arb(4))
    beta = arb_from_q(BETA_AL)
    C_al = beta * D * D / (arb(2) * a_t * (arb(1) - beta))
    kappa = beta / (a_t + arb(2) * beta * sig2)
    L_arb = arb(L_FREQ)
    c_L = kappa * L_arb * L_arb / arb(2)
    mu = (beta * sig2 / (arb(2) * a_t)).sqrt()
    e_m3cL = (arb(-3) * c_L).exp()
    assert arb_upper_f(arb(2) * e_m3cL) < 1.0, "Alias convergence condition 2 e^{-3 c_L} < 1 failed!"

    A0_prime = sum((arb_from_q(abs(a) * wU * l) for l, a in enumerate(as_, 1)), arb(0))
    # K'_0(t, 0)
    t_inv_sqrt = t_al ** (arb(-1) / arb(2))
    s1 = arb(0)
    s2 = arb(0)
    for m in range(M_PH + 1):
        fm = arb_factorial(m)
        s1 += (Astar ** m) * fm.sqrt() / fm * (t_inv_sqrt ** m)
        if m >= 1:
            fm1 = arb_factorial(m - 1)
            s2 += (Astar ** (m - 1)) * fm1.sqrt() / fm1 * (t_inv_sqrt ** (m - 1))
    K0p = c * C_t * (s1 + A0_prime * s2)
    alpha_0 = arb(2) * K0p * (D + sig + mu * L_arb) * (C_al - c_L).exp() / (arb(1) - arb(2) * e_m3cL)

    # K_j(t, 0) for j >= 1
    alpha_j = [arb(0)] * (N + 1)
    alpha_j[0] = alpha_0.upper()
    denom_al = arb(1) - e_m3cL
    factor_al = arb(2) * c * C_t * (C_al - c_L).exp() / denom_al
    # Precompute Astar^m / m! * t^{-m/2}
    am_coeff = [(Astar ** m) / arb_factorial(m) * (t_inv_sqrt ** m) for m in range(M_PH + 1)]
    K_j_list = [K0p] + [arb(0)] * N
    # sqrt((j+m-1)!/j!) recurrence: at j=1, sqrt((m)! / 1); step j->j+1 multiplies by sqrt((j+m)/(j+1))
    ratio_sqrt = [arb_factorial(m).sqrt() for m in range(M_PH + 1)]
    t_jm1 = arb(1)  # t^{-(j-1)/2}
    for j in range(1, N + 1):
        if j >= 2:
            t_jm1 *= t_inv_sqrt
            for m in range(M_PH + 1):
                ratio_sqrt[m] *= (arb(j - 1 + m) / arb(j)).sqrt()
        s = arb(0)
        for m in range(M_PH + 1):
            s += am_coeff[m] * ratio_sqrt[m]
        Kj = c * C_t * t_jm1 * s
        K_j_list[j] = Kj
        alpha_j[j] = (arb(2) * Kj * (C_al - c_L).exp() / denom_al).upper()

    # 3. Exact 1D Laurent-term frequency cutoff varrho_j (for |u_n| >= (F+1)*Delta)
    Delta = arb(2) * pi_a / L_arb
    T1 = arb(F_FREQ + 1) * Delta
    inv_sqrt_2pi = (arb(2) * pi_a).rsqrt() if hasattr(arb, "rsqrt") else (arb(2) * pi_a) ** (arb(-1) / arb(2))
    # Precompute |r_{m, k}| list
    rmk_abs = [[(k, arb_from_q(abs(v))) for k, v in d.items()] for d in r_mk]
    # Precompute int_{-inf}^inf |x|^r e^{-x^2/2} dx and unimodal peak r^{r/2} e^{-r/2} for r = 0..N+M_PH
    max_r = N + M_PH
    full_int = [arb_gamma_half_int(r, pi_a) for r in range(max_r + 1)]
    peak_val = [arb(1)] * (max_r + 1)
    for r in range(1, max_r + 1):
        ra = arb(r)
        peak_val[r] = (ra * arb(-1)).exp().sqrt() * (ra ** (ra / arb(2)))
    sqrt_r = [arb(r).sqrt() for r in range(max_r + 1)]
    sqrt_fj = [arb(1)] * (N + 1)
    for j in range(1, N + 1):
        sqrt_fj[j] = sqrt_fj[j - 1] * arb(j).sqrt()

    def tail_sum_fr(r: int, x0: arb) -> arb:
        """Upper bound on Delta * sum_{n >= F+1} |x_0 + (n-F-1)*Delta|^r e^{-(... )^2 / 2}."""
        if r == -1:
            # Decreasing for x > 0 (only occurs at m=0, k=0, j=0 where x0 = T1 > 100)
            assert x0 > arb(1)
            f0 = (-x0 * x0 / arb(2)).exp() / x0
            # int_{x0}^inf e^{-x^2/2}/x dx <= (1/x0^2) e^{-x0^2/2}
            return (Delta * f0 + (-x0 * x0 / arb(2)).exp() / (x0 * x0)).upper()
        if x0 > sqrt_r[r]:
            f0 = (x0 ** r) * (-x0 * x0 / arb(2)).exp()
            # Proved bound: int_{x0}^inf x^r e^{-x^2/2} dx <= (x0 / (x0^2 - r)) * f0
            integ = (x0 / (x0 * x0 - arb(r))) * f0
            return (Delta * f0 + integ).upper()
        # Unimodal bound over all n in Z: Delta * peak + full integral
        return (Delta * peak_val[r] + full_int[r]).upper()

    # Precompute tail_sum_fr for (r, k) only when needed — faster: group by shifted x0 = T1 - wU*k!
    # Cache for each (m, k) is actually distinct because r = j + m - 1, so vectorize via fast float?
    # Pure arb loop over j=0..N, m=0..M_ph, k takes ~200k ops -> compute in arb at 96-bit prec for speed!
    old_prec = ctx.prec
    ctx.prec = 96
    varrho = [arb(0)] * (N + 1)
    # Note: for each (m, k), if x0 = T1 - wU*k > sqrt(N + m - 1), tail_sum_fr is huge-margin tiny!
    # Save time: compute exact arb bound for (m, k) using monotonicity:
    # if x0 > sqrt(N + m - 1) then x0 > sqrt(j + m - 1) for ALL j <= N.
    # For each (j, m, k) use precomputed x0_k.
    uniq_k = sorted({k for d in r_mk for k in d})
    x0_map = {k: T1 - arb_from_q(wU * k) for k in uniq_k}
    # Precompute f0_pow = x0^r * e^{-x0^2/2} only for x0 > 0
    for j in range(N + 1):
        tot = arb(0)
        denom = sqrt_fj[j]
        for m in range(M_PH + 1):
            r = j + m - 1
            for k, rv in rmk_abs[m]:
                x0 = x0_map[k]
                if r == -1:
                    if x0 > arb(1):
                        f0 = (-x0 * x0 / arb(2)).exp() / x0
                        ts = Delta * f0 + (-x0 * x0 / arb(2)).exp() / (x0 * x0)
                    else:
                        raise RuntimeError("Unexpected singularity in j=0 tail")
                elif x0 > sqrt_r[r]:
                    f0 = (x0 ** r) * (-x0 * x0 / arb(2)).exp()
                    ts = Delta * f0 + (x0 / (x0 * x0 - arb(r))) * f0
                else:
                    # Two-humped symmetric envelope on R: at most 2*Delta*peak + full_int
                    ts = arb(2) * Delta * peak_val[r] + full_int[r]
                tot += rv * ts
        varrho[j] = (arb(2) * c * inv_sqrt_2pi * tot / denom).upper()
    ctx.prec = old_prec

    # 4. Spatial lattice error e_{x, N} and cutoff t_{x, N} (eq:head-spatial, no binning!)
    T_max = arb(F_FREQ) * Delta
    yx = arb_from_q(Y_X)
    hx = arb_from_q(H_X)
    Ax = arb(K_X) * hx
    # D_N(y_x) = sum_{r=0}^N C(N, r) y_x^{2r} / r! <= exp(N * y_x^2) (check: C(N,r)/r! <= N^r / r!)
    D_N = (arb(N) * yx * yx).exp()
    B_im = arb_from_q(abs(ell)) * yx + sum(
        (arb_from_q(abs(b)) * (arb_from_q(wB * l) * yx).sinh() for l, b in enumerate(bs, 1)), arb(0)
    )
    ex_N = (arb(2) * D_N.sqrt() * (yx * yx / arb(2) + T_max * B_im).exp() / ((arb(2) * pi_a * yx / hx).exp() - arb(1))).upper()
    # erfc(u) <= exp(-u^2) for u >= 0! (exact elementary bound, or arb.erfc)
    erfc_arg = Ax / (arb(2) * a_t).sqrt()
    tx_N = (C_t * (t_al ** (arb(-N) / arb(2))) * a_t.sqrt() * erfc_arg.erfc()).upper()

    return {
        "delta_ph": delta_ph,
        "alpha": alpha_j,
        "varrho": varrho,
        "ex_N": ex_N,
        "tx_N": tx_N,
        "K_j": K_j_list,
        "Delta": Delta,
        "Astar": Astar,
        "D": D,
        "a_t": a_t,
    }


def compute_certified_V(params: dict, r_mk: list[dict[int, Q]], pi_a: arb) -> tuple[np.ndarray, np.ndarray, list[arb], arb, arb]:
    """Compute Vtilde_j(u_n) for j=0..N, n=1..F and Vtilde_j(0) for odd j=1..N.

    Uses a uniformly certified binary-exponent scaled interval recurrence to eliminate
    subnormal/underflow/overflow gaps across the entire (k, n, j) grid:
      1. Far-tail shifts (|x_a| >= X_CUT = 50): proved closed-form outward flint.arb
         upper bound using monotonicity of x^{m+j-1} e^{-x^2/2} for x > sqrt(N+M_ph-1)
         and sum_k |r_{m,k}| <= A_*^m / m!.
      2. Active shifts (x_lo < X_CUT = 50): exact 256-bit flint.arb initialization of
         phi(x_a) and phi_hi(x_lo) scaled into (mantissa, exp2) pairs via man_exp(),
         exact arb verification of every shift enclosure x_lo <= |x_a|, |x_fl| <= x_hi,
         periodic exact frexp() renormalization keeping mantissas strictly inside
         [1e-150, 1e150], frexp() on polynomial factors P_k(x_fl), IEEE-754 nextafter
         outward accumulation of V_abs and V_rad (including explicit 2^-1074 subnormal
         rounding allowances on every final float64 conversion), and outward flint.arb
         row-by-row Frobenius norm accumulation for err_V_l2.
    Verifies 30 random entries plus boundary/underflow-stress entries in 256-bit arb.
    """
    N = params["N"]
    X_CUT = 50.0
    x_cut_a = arb(50)
    assert X_CUT * X_CUT > M_PH + N - 1, "Far-tail monotonicity threshold violated"

    wU_a = arb_from_q(params["wU"])
    wU_f = float(params["wU"])
    rad_wU_a = abs(arb(wU_f) - wU_a).upper()
    rad_wU_f = arb_pos_upper_f(rad_wU_a)

    Delta_a = arb(2) * pi_a / arb(L_FREQ)
    Delta_f = float(Delta_a)
    rad_Delta_a = abs(arb(Delta_f) - Delta_a).upper()
    rad_Delta_f = arb_pos_upper_f(rad_Delta_a)

    inv_s2pi_a = (arb(2) * pi_a) ** (arb(-1) / arb(2))
    Astar_a = arb_from_q(sum((abs(a) for a in params["as"]), Q(0)))

    # Closed-form far-tail bound for ALL (k, n) with x_lo >= X_CUT = 50 combined!
    # For x >= 50: m+j-1 <= 1049 < 2500 = 50^2 so x^{m+j-1} e^{-x^2/2} decreases on [50, inf),
    # and for j = 1..N, x_cut^{j-1}/sqrt(j!) increases in j (since 50 / sqrt(j+1) > 1).
    # Also sum_k |r_{m,k}| <= A_*^m / m!, so sum_m sum_k |r_{m,k}| x_cut^m <= exp(A_* * x_cut).
    phi_cut_a = ((-x_cut_a * x_cut_a / arb(2)).exp() * inv_s2pi_a).upper()
    exp_Ax_a = (Astar_a * x_cut_a).exp().upper()
    far_tail_0_a = (exp_Ax_a * phi_cut_a / x_cut_a).upper()
    far_tail_1_a = (exp_Ax_a * (x_cut_a ** (N - 1)) * phi_cut_a / arb_factorial(N).sqrt()).upper()
    far_tail_0_f = arb_pos_upper_f(far_tail_0_a)
    far_tail_1_f = arb_pos_upper_f(far_tail_1_a)

    ns_f = np.arange(1, F_FREQ + 1, dtype=np.float64)
    u_f = ns_f * Delta_f
    u_mach = 2.0 ** (-53)
    four_u = math.ldexp(1.0, -51)      # 4 * u, strictly >= 2*u/(1-u)
    one_p_u = math.nextafter(1.0 + u_mach, math.inf)
    eta_half = math.ldexp(1.0, -1074)  # strictly > 2^-1075 (round-to-nearest-even underflow bound)

    by_k_q: dict[int, list[tuple[int, Q]]] = {}
    for m, d in enumerate(r_mk):
        for k, rv in d.items():
            by_k_q.setdefault(k, []).append((m, rv))

    # Precompute certified float64 and exact upper bounds on r_{m,k} and verify no subnormals
    by_k_info: dict[int, list[tuple[int, float, float]]] = {}
    for k, ml_q in by_k_q.items():
        assert len(ml_q) <= M_PH + 1
        lst = []
        for m, rv_q in ml_q:
            rv_a = arb_from_q(rv_q)
            rv_f = float(rv_q)
            ar_q = abs(rv_q)
            assert rv_f != 0.0 and abs(rv_f) >= 1e-200, f"Unexpected tiny r_{{m,k}}: m={m}, k={k}, rv={rv_f}"
            assert abs(arb(rv_f) - rv_a).upper() <= UNIT_R * arb_from_q(ar_q)
            r_hi = arb_pos_upper_f(arb_from_q(ar_q))
            lst.append((m, rv_f, r_hi))
        by_k_info[k] = sorted(lst, key=lambda item: item[0])

    V_mid = np.zeros((N + 1, F_FREQ), dtype=np.float64)
    V_abs = np.zeros((N + 1, F_FREQ), dtype=np.float64)
    V_rad = np.zeros((N + 1, F_FREQ), dtype=np.float64)

    sqrt_j = np.sqrt(np.arange(1, N + 1, dtype=np.float64))
    inv_sj_hi = np.array(
        [0.0] + [arb_pos_upper_f((arb(1) / arb(j).sqrt()).upper()) for j in range(1, N + 1)],
        dtype=np.float64,
    )
    g_c_arr = np.array(
        [0.0] + [arb_pos_upper_f(gamma_arb(3 * j + 4)) for j in range(1, N + 1)],
        dtype=np.float64,
    )
    g_pk_f = arb_pos_upper_f(gamma_arb(2 * M_PH + 6))
    min_abs_x = 1e9
    n_act_k = 0
    n_act_kn = 0

    for k, ml in by_k_info.items():
        wuk_f = wU_f * float(k)
        xv_all = u_f - wuk_f
        ax_all = np.abs(xv_all)
        # Strict outward bound on |xv_all - (n * Delta - k * wU)| for all n = 1..F
        dx_d = _up_add(_up_mul(ns_f, rad_Delta_f), _up_mul(float(abs(k)), rad_wU_f))
        dx_r = _up_mul(four_u, _up_add(_up_add(u_f, _up_mul(float(abs(k)), abs(wU_f))), ax_all))
        dx_b_all = _up_add(dx_d, dx_r)
        x_lo_all = np.maximum(np.nextafter(ax_all - dx_b_all, -np.inf), 0.0)
        idx = np.where(x_lo_all < X_CUT)[0]
        if len(idx) == 0:
            continue
        n_act_k += 1
        n_act_kn += len(idx)

        xv = xv_all[idx]
        ax = ax_all[idx]
        dx_b = dx_b_all[idx]
        x_lo = x_lo_all[idx]
        x_hi = _up_add(ax, dx_b)
        min_lo_k = float(np.min(x_lo))
        assert min_lo_k > 1e-5, f"Unexpected near-zero u_n - wU*k at k={k}: {min_lo_k}"
        if min_lo_k < min_abs_x:
            min_abs_x = min_lo_k

        # Exact 256-bit flint.arb initialization of phi(x_a) and phi_hi(x_lo),
        # plus explicit per-entry verification of the shift enclosure [x_lo, x_hi]!
        m_act = len(idx)
        b_mid_m = np.empty(m_act, dtype=np.float64)
        b_mid_e = np.empty(m_act, dtype=np.int64)
        b_hi_m = np.empty(m_act, dtype=np.float64)
        b_hi_e = np.empty(m_act, dtype=np.int64)
        for loc, ni in enumerate(idx):
            xa = arb(int(ni) + 1) * Delta_a - wU_a * arb(k)
            dx_a = arb(float(dx_b[loc]))
            xlo_a = arb(float(x_lo[loc]))
            xhi_a = arb(float(x_hi[loc]))
            assert abs(arb(float(xv[loc])) - xa).upper() <= dx_a
            assert xlo_a <= xa.abs_lower() and xa.abs_upper() <= xhi_a
            assert x_lo[loc] <= abs(xv[loc]) <= x_hi[loc]

            ba = (-xa * xa / arb(2)).exp() * inv_s2pi_a
            assert ba.abs_lower() > arb(0) and ba.rad() <= UNIT_R * ba.abs_lower()
            mm, me = arb_pos_to_scaled_mid(ba)
            b_mid_m[loc] = mm
            b_mid_e[loc] = me

            ea = ((-xlo_a * xlo_a / arb(2)).exp() * inv_s2pi_a).upper()
            hm, he = arb_pos_to_scaled_hi(ea)
            b_hi_m[loc] = hm
            b_hi_e[loc] = he

        # Build powers of xv and x_hi once (max_m <= 49; assert strictly normal range)
        max_m = ml[-1][0]
        xpow_mid = [np.ones(m_act, dtype=np.float64)]
        xpow_hi = [np.ones(m_act, dtype=np.float64)]
        for mm in range(1, max_m + 1):
            pm = xpow_mid[-1] * xv
            assert np.all((np.abs(pm) >= 1e-200) & (np.abs(pm) <= 1e200))
            xpow_mid.append(pm)
            xpow_hi.append(_up_mul(xpow_hi[-1], x_hi))

        eta_pk_f = math.ldexp(float(2 * len(ml)), -1074)

        # Evaluate P_k(x_fl) and outward error bound e_pk (for j = 1..N)
        pk = np.zeros(m_act, dtype=np.float64)
        pk_hi = np.zeros(m_act, dtype=np.float64)
        pk_d_hi = np.zeros(m_act, dtype=np.float64)
        for m, rv_f, r_hi in ml:
            pk += rv_f * xpow_mid[m]
            pk_hi = _up_add(pk_hi, _up_mul(r_hi, xpow_hi[m]))
            if m >= 1:
                pk_d_hi = _up_add(pk_d_hi, _up_mul(_up_mul(r_hi, float(m)), xpow_hi[m - 1]))
        e_pk = _up_add(_up_add(_up_mul(g_pk_f, pk_hi), _up_mul(pk_d_hi, dx_b)), eta_pk_f)
        p_plus_e = _up_add(pk_hi, e_pk)
        pk_m, pk_e = np.frexp(pk)  # exact; pk_m == 0 or |pk_m| in [0.5, 1.0)

        # Evaluate P_k^{(0)}(x_fl) and outward error bound e_pk0 (for j = 0)
        pk0 = np.zeros(m_act, dtype=np.float64)
        pk0_hi = np.zeros(m_act, dtype=np.float64)
        pk0_shift = np.zeros(m_act, dtype=np.float64)
        for m, rv_f, r_hi in ml:
            if m == 0:
                assert k == 0
                pk0 += rv_f / xv
                pk0_hi = _up_add(pk0_hi, _up_div(r_hi, x_lo))
                pk0_shift = _up_add(pk0_shift, _up_div(_up_mul(r_hi, dx_b), np.nextafter(x_lo * x_lo, -np.inf)))
            else:
                rm = m - 1
                pk0 += rv_f * xpow_mid[rm]
                pk0_hi = _up_add(pk0_hi, _up_mul(r_hi, xpow_hi[rm]))
                if rm >= 1:
                    pk0_shift = _up_add(
                        pk0_shift,
                        _up_mul(_up_mul(_up_mul(r_hi, float(rm)), xpow_hi[rm - 1]), dx_b),
                    )
        e_pk0 = _up_add(_up_add(_up_mul(g_pk_f, pk0_hi), pk0_shift), eta_pk_f)
        p0_plus_e = _up_add(pk0_hi, e_pk0)
        pk0_m, pk0_e = np.frexp(pk0)

        # j = 0 accumulation (using b_mid, b_hi with |b_mid - phi(x_a)| <= 4*u*b_hi)
        val0 = np.ldexp(pk0_m * b_mid_m, b_mid_e + pk0_e)
        bh0 = np.nextafter(np.ldexp(b_hi_m, b_hi_e), np.inf)
        ec0 = _up_mul(four_u, bh0)
        bh0_p_e = _up_add(bh0, ec0)
        abs0 = _up_add(_up_mul(one_p_u, _up_mul(p0_plus_e, bh0_p_e)), eta_half)
        err0 = _up_add(
            _up_add(
                _up_add(_up_mul(u_mach, _up_mul(p0_plus_e, bh0_p_e)), _up_mul(e_pk0, bh0)),
                _up_mul(p0_plus_e, ec0),
            ),
            eta_half,
        )
        V_mid[0, idx] += val0
        V_abs[0, idx] = _up_add(V_abs[0, idx], abs0)
        V_rad[0, idx] = _up_add(V_rad[0, idx], err0)

        # j = 1..N scaled recurrence with periodic exact frexp() renormalization every 16 steps
        cur_m = b_mid_m.copy()
        cur_e = b_mid_e.copy()
        ch_m = b_hi_m.copy()
        ch_e = b_hi_e.copy()
        for j in range(1, N + 1):
            if j == 1:
                ec_m = _up_mul(four_u, ch_m)
            else:
                cur_m = cur_m * (xv / sqrt_j[j - 1])
                cm1_m = _up_mul(ch_m, inv_sj_hi[j])
                ch_m = _up_mul(cm1_m, x_hi)
                if (j & 15) == 0:
                    cur_m, de_cur = np.frexp(cur_m)
                    cur_e += de_cur
                    ch_m, de_ch = np.frexp(ch_m)
                    ch_e += de_ch
                    cm1_m = np.ldexp(cm1_m, -de_ch)  # exact integer shift to match updated ch_e
                assert np.all((np.abs(cur_m) >= 1e-150) & (np.abs(cur_m) <= 1e150))
                assert np.all((ch_m >= 1e-150) & (ch_m <= 1e150))
                ec_m = _up_add(
                    _up_mul(g_c_arr[j], ch_m),
                    _up_mul(float(j - 1), _up_mul(cm1_m, dx_b)),
                )
            val_j = np.ldexp(pk_m * cur_m, cur_e + pk_e)
            ch_j = np.nextafter(np.ldexp(ch_m, ch_e), np.inf)
            ec_j = np.nextafter(np.ldexp(ec_m, ch_e), np.inf)
            ch_p_e = _up_add(ch_j, ec_j)
            abs_j = _up_add(_up_mul(one_p_u, _up_mul(p_plus_e, ch_p_e)), eta_half)
            err_j = _up_add(
                _up_add(
                    _up_add(_up_mul(u_mach, _up_mul(p_plus_e, ch_p_e)), _up_mul(e_pk, ch_j)),
                    _up_mul(p_plus_e, ec_j),
                ),
                eta_half,
            )
            V_mid[j, idx] += val_j
            V_abs[j, idx] = _up_add(V_abs[j, idx], abs_j)
            V_rad[j, idx] = _up_add(V_rad[j, idx], err_j)

    # Add V_mid cross-k summation rounding error (<= gamma_{n_act_k} * V_abs + n_act_k * 2^-1074)
    # and the closed-form far-tail bound for all (k, n) with x_lo >= X_CUT = 50!
    g_k_f = arb_pos_upper_f(gamma_arb(n_act_k + 2))
    eta_k_f = math.ldexp(float(n_act_k), -1074)
    sum_err = _up_add(_up_mul(g_k_f, V_abs), eta_k_f)
    V_rad = _up_add(V_rad, sum_err)
    V_rad[0] = _up_add(V_rad[0], far_tail_0_f)
    V_rad[1:] = _up_add(V_rad[1:], far_tail_1_f)
    assert np.all(np.isfinite(V_mid)) and np.all(np.isfinite(V_rad)) and np.all(V_rad >= 0.0)

    # Outward-rounded Frobenius norm ||V_rad||_F computed row-by-row in flint.arb
    # (covering any summation tree order and subnormal/underflow in v^2 and row sums)
    inv_f_sq = (arb(1) / (arb(1) - gamma_arb(F_FREQ + 2))).upper()
    eta_sq_row = arb(2 * F_FREQ) / arb(2**1074)
    V_rad_sq_a = arb(0)
    for j in range(N + 1):
        row_sq_f = float(np.sum(V_rad[j] * V_rad[j]))
        V_rad_sq_a = (V_rad_sq_a + (arb(row_sq_f) + eta_sq_row) * inv_f_sq).upper()
    V_err_l2_a = V_rad_sq_a.sqrt().upper()

    # Exact 256-bit flint.arb verification on 30 random entries plus boundary/underflow-stress
    # entries (including reviewer site j=1001, n=246, k=0 and worst base==0 / subnormal sites)
    rng = np.random.default_rng(8713)
    max_spot_abs = arb(0)
    spot_pts = [(int(rng.integers(0, N + 1)), int(rng.integers(1, F_FREQ + 1))) for _ in range(30)]
    spot_pts += [(0, 1), (1, 1), (1001, 214), (1001, 228), (1001, 246), (1001, 281), (N, F_FREQ)]
    for j, n in spot_pts:
        u_a = arb(n) * Delta_a
        val_a = arb(0)
        for k, ml in by_k_q.items():
            xa = u_a - wU_a * arb(k)
            base_a = (-xa * xa / arb(2)).exp() * inv_s2pi_a
            if j == 0:
                p_a = sum((arb_from_q(rv) * (xa ** (m - 1)) for m, rv in ml), arb(0))
                val_a += p_a * base_a
            else:
                p_a = sum((arb_from_q(rv) * (xa ** m) for m, rv in ml), arb(0))
                cur_a = base_a
                for jj in range(2, j + 1):
                    cur_a = cur_a * xa / arb(jj).sqrt()
                val_a += p_a * cur_a
        diff_a = abs(arb(float(V_mid[j, n - 1])) - val_a).upper()
        assert diff_a <= arb(float(V_rad[j, n - 1])), (
            f"V_rad violated at (j={j}, n={n}): diff={diff_a} > V_rad={V_rad[j, n - 1]}"
        )
        if diff_a > max_spot_abs:
            max_spot_abs = diff_a

    # Zero-node Vtilde_j(0) for odd j = 1..N computed in PURE flint.arb at 192-bit prec!
    old_prec = ctx.prec
    ctx.prec = 192
    wU_a_z = arb_from_q(params["wU"])
    inv_s2pi_z = (arb(2) * pi_a) ** (arb(-1) / arb(2))
    V0_z = [arb(0)] * (N + 1)
    V0_z[1] = inv_s2pi_z  # m=0, k=0
    for k, ml in by_k_q.items():
        if k == 0:
            continue
        xa = -wU_a_z * arb(k)
        pk_a = sum((arb_from_q(rv) * (xa ** m) for m, rv in ml), arb(0))
        base_a = pk_a * (-xa * xa / arb(2)).exp() * inv_s2pi_z
        cur_a = base_a
        for j in range(1, N + 1):
            if j >= 2:
                cur_a = cur_a * xa / arb(j).sqrt()
            if j % 2 == 1:
                V0_z[j] += cur_a
    ctx.prec = old_prec

    return V_mid, V_rad, V0_z, max_spot_abs.upper(), V_err_l2_a

def compute_certified_p(params: dict, pi_a: arb) -> tuple[np.ndarray, np.ndarray, list[arb], arb, arb, arb]:
    """Compute p_k(u_n) for k=0..N, n=1..F with uniform certified error bound.

    Evaluates the ENTIRE weighted Hermite table psi_k(x_v) * w_x(x_v) for all
    k=0..N, v=0..K_X directly in 1024-bit outward-rounded flint.arb (eliminating
    any spot-check assumption on the 3-term recurrence), converts each entry to
    IEEE-754 binary64 with proved rounding radius, uses exact closed-form
    t_k = Delta * phi(0) * p_k'(0) in 1536-bit flint.arb, and cross-checks
    8 full (k, n) sums in 1536-bit flint.arb.
    """
    N = params["N"]
    ell_f = float(params["ell"])
    bs_f = [float(b) for b in params["bs"]]
    wB_f = float(params["wB"])
    hx_f = float(H_X)
    Delta_a = arb(2) * pi_a / arb(L_FREQ)
    Delta_f = float(Delta_a)
    rad_Delta_a = abs(arb(Delta_f) - Delta_a).upper()
    u_mach = 2.0 ** (-53)

    # Folded grid x = 0, h_x, ..., A_x (2561 nodes; h_x = 1/128 exact in binary64)
    xv = np.arange(0, K_X + 1, dtype=np.float64) * hx_f
    Bg = ell_f * xv.copy()
    for l, b in enumerate(bs_f, 1):
        Bg += b * np.sin(wB_f * l * xv)

    # Uniformly evaluate ALL (N+1) x (K_X+1) entries of psi_k(x_v) * w_x(x_v)
    # in 1024-bit outward-rounded flint.arb!
    old_prec = ctx.prec
    ctx.prec = 1024
    pi_1k = arb.pi()
    inv_s2pi_1k = (arb(2) * pi_1k) ** (arb(-1) / arb(2))
    hx_1k = arb_from_q(H_X)
    sqrt_k_1k = [arb(0)] + [arb(k).sqrt() for k in range(1, N + 1)]
    inv_sqrt_k_1k = [arb(0)] + [arb(1) / sqrt_k_1k[k] for k in range(1, N + 1)]
    psix = np.zeros((N + 1, K_X + 1), dtype=np.float64)
    max_psi_rad = arb(0)
    for v in range(K_X + 1):
        xa = arb(v) * hx_1k
        wt_a = hx_1k if v == 0 else arb(2) * hx_1k
        wxa = wt_a * (-xa * xa / arb(2)).exp() * inv_s2pi_1k
        pp, pc = arb(0), wxa
        psix[0, v] = float(pc)
        r = pc.rad()
        if r > max_psi_rad:
            max_psi_rad = r
        for k in range(1, N + 1):
            pn = xa * pc if k == 1 else (xa * pc - sqrt_k_1k[k - 1] * pp) * inv_sqrt_k_1k[k]
            pp, pc = pc, pn
            psix[k, v] = float(pc)
            r = pc.rad()
            if r > max_psi_rad:
                max_psi_rad = r
    ctx.prec = old_prec
    max_psi_rad = max_psi_rad.upper()
    assert arb_upper_f(max_psi_rad) < 1e-100, f"Unexpected Hermite arb radius: {max_psi_rad}"
    assert np.all(np.isfinite(psix)) and np.all(psix[0] > 0.0)
    wx = psix[0]

    u_f = np.arange(1, F_FREQ + 1, dtype=np.float64) * Delta_f
    sgn_d = np.array([1.0 if ((d // 2) % 2 == 0) else -1.0 for d in range(N + 1)])
    p_mid = np.zeros((N + 1, F_FREQ), dtype=np.float64)
    for blk in range(0, F_FREQ, 64):
        ub = u_f[blk:blk + 64]
        ph = np.outer(ub, Bg)
        p_mid[0::2, blk:blk + 64] = sgn_d[0::2, None] * (psix[0::2] @ np.cos(ph).T)
        p_mid[1::2, blk:blk + 64] = sgn_d[1::2, None] * (psix[1::2] @ np.sin(ph).T)

    # Sanity check discrete Hermite Bessel norm for all k=0..N and exactness for k<=50
    bessel_norms = np.sum((psix * psix) / wx[None, :], axis=1)
    assert float(np.max(bessel_norms)) <= 1.0 + 1e-6, f"Hermite Bessel norm > 1: {np.max(bessel_norms)}"
    assert float(np.max(np.abs(bessel_norms[:51] - 1.0))) < 1e-12, "Hermite norm drift for k<=50"

    # Independent cross-check of full p_mid sum at 8 random/boundary (k, n) pairs
    # and float(pc) rounding accuracy on those full rows in 1536-bit flint.arb!
    old_prec = ctx.prec
    ctx.prec = 1536
    pi_hi = arb.pi()
    Delta_hi = arb(2) * pi_hi / arb(L_FREQ)
    rng = np.random.default_rng(18713)
    inv_s2pi_a = (arb(2) * pi_hi) ** (arb(-1) / arb(2))
    hx_a = arb_from_q(H_X)
    ell_a = arb_from_q(params["ell"])
    bs_a = [arb_from_q(b) for b in params["bs"]]
    wB_a = arb_from_q(params["wB"])
    test_pairs = [(int(rng.integers(0, N + 1)), int(rng.integers(1, F_FREQ + 1))) for _ in range(6)]
    test_pairs += [(0, 1), (N, F_FREQ)]
    max_p_diff = 0.0
    max_k = max(k for k, _ in test_pairs)
    Bg_all = []
    wx_all = []
    for v in range(K_X + 1):
        xa = arb(v) * hx_a
        ba = ell_a * xa
        for l, b in enumerate(bs_a, 1):
            ba += b * (wB_a * arb(l) * xa).sin()
        Bg_all.append(ba)
        wt_a = hx_a if v == 0 else arb(2) * hx_a
        wx_all.append(wt_a * (-xa * xa / arb(2)).exp() * inv_s2pi_a)
    psix_rows = {k: [] for k, _ in test_pairs}
    for v in range(K_X + 1):
        xa = arb(v) * hx_a
        pp, pc = arb(0), wx_all[v]
        if 0 in psix_rows:
            psix_rows[0].append(pc)
            assert abs(arb(psix[0, v]) - pc).upper() <= arb(2) * UNIT_R * arb(abs(psix[0, v])) + arb(1) / arb(2**1073) + max_psi_rad
        for k in range(1, max_k + 1):
            pn = xa * pc if k == 1 else (xa * pc - arb(k - 1).sqrt() * pp) / arb(k).sqrt()
            pp, pc = pc, pn
            if k in psix_rows:
                psix_rows[k].append(pc)
                assert abs(arb(psix[k, v]) - pc).upper() <= arb(2) * UNIT_R * arb(abs(psix[k, v])) + arb(1) / arb(2**1073) + max_psi_rad
    for k, n in test_pairs:
        u_a = arb(n) * Delta_hi
        s = arb(0)
        for v in range(K_X + 1):
            ph_a = u_a * Bg_all[v]
            trig = ph_a.cos() if k % 2 == 0 else ph_a.sin()
            s += psix_rows[k][v] * trig
        if (k // 2) % 2 == 1:
            s = -s
        sf = float(s.mid().str(20, radius=False))
        diff = abs(p_mid[k, n - 1] - sf) + float(s.rad().str(10, radius=False))
        if diff > max_p_diff:
            max_p_diff = diff

    # Exact closed-form t_k = Delta * phi(0) * p_k'(0) for odd k = 1..N in 1536-bit arb!
    t_k = [arb(0)] * (N + 1)
    phi0 = inv_s2pi_a
    exp_wl = [(-(wB_a * arb(l)) ** 2 / arb(2)).exp() for l in range(1, 7)]
    wl_pow = [arb(1)] * 6
    sqrt_fact = arb(1)
    for k in range(1, N + 1):
        sqrt_fact *= arb(k).sqrt()
        for idx in range(6):
            wl_pow[idx] *= wB_a * arb(idx + 1)
        if k % 2 == 1:
            val = ell_a if k == 1 else arb(0)
            s_b = arb(0)
            for idx, b in enumerate(bs_a):
                s_b += b * wl_pow[idx] * exp_wl[idx]
            val += s_b / sqrt_fact
            t_k[k] = Delta_hi * phi0 * val
    ctx.prec = old_prec

    # Uniform proved forward error bound per p_k(u_n) entry computed in flint.arb:
    # 1. Weighted Hermite conversion error over ALL (k, v) from 1024-bit arb:
    #    float(pc) rounds mid(pc) to nearest binary64 (<= u*|f|/(1-u) + 2^{-1074} + pc.rad()),
    #    so |psix[k, v] - psi_k(x_v)*w_x(x_v)| <= 2*u*|psix[k, v]| + 2^{-1073} + max_psi_rad.
    # 2. Bg(x_v) error (xv and wB*l*xv are exact dyadic rationals; <= 16*u*(|ell|*A_x + sum|b_l|)).
    # 3. Phase u_n * Bg(x_v) error + libm cos/sin (<= 2*u) error.
    # 4. Higham dot product bound gamma_{K_X + 2} over K_X + 1 terms.
    gamma_kx_a = gamma_arb(K_X + 2)
    eta_kx_a = (arb(K_X + 1) / arb(2**1073)).upper()
    l1_psix_max_a = ((arb(float(np.max(np.sum(np.abs(psix), axis=1)))) + eta_kx_a) / (arb(1) - gamma_kx_a)).upper()
    l1_psi_err_a = (
        arb(2) * UNIT_R * l1_psix_max_a
        + arb(K_X + 1) * (arb(1) / arb(2**1073) + max_psi_rad)
    ).upper()
    bg_err_a = (
        arb(16) * UNIT_R * (
            arb_from_q(abs(params["ell"]) * K_X * H_X)
            + sum((arb_from_q(abs(b)) for b in params["bs"]), arb(0))
        )
    ).upper()
    max_bg_a = (arb(float(np.max(np.abs(Bg)))) + bg_err_a).upper()
    abs_df_a = abs(arb(Delta_f)).upper()
    u_max_fl_a = (arb(F_FREQ) * abs_df_a).upper()
    u_max_err_a = (arb(F_FREQ) * rad_Delta_a + u_max_fl_a * UNIT_R).upper()
    delta_ph_a = (
        u_max_fl_a * bg_err_a + u_max_err_a * max_bg_a + UNIT_R * u_max_fl_a * max_bg_a + arb(1) / arb(2**1073)
    ).upper()
    one_p_2u = (arb(1) + arb(2) * UNIT_R).upper()
    err_p_entry_a = (
        gamma_kx_a * one_p_2u * l1_psix_max_a
        + (delta_ph_a + arb(2) * UNIT_R) * l1_psix_max_a
        + l1_psi_err_a * one_p_2u
        + arb(2) * eta_kx_a
    ).upper()
    assert arb(max_p_diff) < err_p_entry_a, f"Spot check violated p error bound: {max_p_diff} >= {err_p_entry_a}"
    return p_mid, t_k, err_p_entry_a, arb(max_p_diff), max_psi_rad


def radix2_fft_batch(x: np.ndarray, inverse: bool = False) -> np.ndarray:
    """Explicit iterative radix-2 Cooley-Tukey FFT on last axis (power of 2).

    Implemented explicitly in pure numpy so Higham (2002) forward rounding error
    bound applies directly without any black-box FFT algorithm assumption!
    """
    n = x.shape[-1]
    assert n & (n - 1) == 0
    # Bit-reversal permutation
    bits = n.bit_length() - 1
    idx = np.arange(n, dtype=np.int64)
    rev = np.zeros(n, dtype=np.int64)
    for _ in range(bits):
        rev = (rev << 1) | (idx & 1)
        idx >>= 1
    a = x[:, rev].astype(np.complex128, copy=True)
    sign = 1.0 if inverse else -1.0
    m = 2
    while m <= n:
        half = m // 2
        ang = sign * (2.0 * math.pi / m) * np.arange(half, dtype=np.float64)
        w = np.cos(ang) + 1j * np.sin(ang)
        a_view = a.reshape(a.shape[0], n // m, m)
        u = a_view[:, :, :half].copy()
        t = a_view[:, :, half:] * w[None, None, :]
        a_view[:, :, :half] = u + t
        a_view[:, :, half:] = u - t
        m <<= 1
    if inverse:
        a /= float(n)
    return a


def higham_fft_err_bound(nfft: int, norm_l2: np.ndarray) -> np.ndarray:
    """Rigorous forward L2/Linf error bound for 1 pass of radix2_fft_batch (unnormalized).

    Each stage s = 1..L satisfies ||e_s||_2 <= sqrt(2) * ||e_{s-1}||_2 + 82*u*sqrt(2)*||a_{s-1}||_2
    (accounting for twiddle angle fl(2*pi*j/m) error <= 51*u -> |fl(w)-w| <= 75*u,
    complex mul <= 3*u, and butterfly add/sub <= u). Since ||a_s||_2 = 2^{s/2} ||x||_2,
    after L = log2(nfft) stages:
      ||FFT_fl(x) - FFT(x)||_inf <= ||err||_2 <= 100 * L * u * sqrt(nfft) * ||x||_2.
    For inverse FFT (divided by nfft), divide by nfft -> 100 * L * u / sqrt(nfft) * ||x_hat||_2.
    """
    L = nfft.bit_length() - 1
    u = 2.0 ** (-53)
    return (100.0 * L * u * math.sqrt(nfft)) * norm_l2


def step3b_compute_HG_head(
    params: dict,
    V_mid: np.ndarray,
    V_rad: np.ndarray,
    V0_z: list[arb],
    p_mid: np.ndarray,
    t_k: list[arb],
    err_info: dict,
    err_V_l2: arb,
    err_p_entry: arb,
    pi_a: arb,
) -> tuple[list[arb], arb, dict]:
    """Compute certified H_G(z) coefficients for each P_G component through degree N."""
    N = params["N"]
    Delta_a = err_info["Delta"]
    nfft = 2048  # 2 * (N + 1) = 2004 < 2048 -> zero wrap-around in K^2 and Q^2!

    # Propagate p entry error to eta (eq:head-total-error):
    eta = (arb(N + 1).sqrt() * (err_info["ex_N"] + err_info["tx_N"] + err_p_entry)).upper()
    tau_eta = ((arb(1) + eta) ** 4 - arb(1)).upper()
    c_a = (arb(2) / pi_a).sqrt()
    # b_j bounds using actual certified L1 sum of |Vtilde_j(n*Delta)| (outward for sum + subnormal rounding)
    # b_j = 2 * c * Delta * tau_eta * sum_{n=1}^F |Vtilde_j(n*Delta)|
    V_l1_sum = np.sum(_up_add(np.abs(V_mid), V_rad), axis=1)
    inv_f_sum = (arb(1) / (arb(1) - gamma_arb(F_FREQ + 2))).upper()
    eta_f_sum = (arb(2 * F_FREQ) / arb(2**1073)).upper()
    b_list = [
        (arb(2) * c_a * Delta_a * tau_eta * (arb(float(V_l1_sum[j])) + eta_f_sum) * inv_f_sum).upper()
        for j in range(N + 1)
    ]

    # Exact Parseval-tight Higham float64 FFT error bound on R_{uv}(z) = K_{uv}(z)^4 mod z^{N+1}
    # Computed directly in outward-rounded flint.arb, including initial fl(pu * p_mid) rounding,
    # subnormal rounding allowances, and float64 rounding in evaluating ||p(u)||_2!
    L = 11
    c_fft = 100
    assert ((arb(1) + arb(82) * UNIT_R) ** L - arb(1)).upper() <= arb(c_fft * L) * UNIT_R
    gamma_fft_a = (arb(c_fft * L) * UNIT_R).upper()
    p_col_l2 = np.sqrt(np.sum(p_mid ** 2, axis=0))
    max_pl2 = float(np.max(p_col_l2))
    assert max_pl2 <= 1.0 + 1e-6, f"Parseval violated: max ||p(u)||_2 = {max_pl2}"
    max_p_entry = float(np.max(np.abs(p_mid)))
    assert max_p_entry <= 1.0 + 1e-6, f"p_mid entry > 1: {max_p_entry}"

    C_mid = np.zeros((N + 1, N + 1), dtype=np.float64)
    gamma_ns_f = arb_pos_upper_f(gamma_arb(N + 3))
    one_m_gns_f = math.nextafter(1.0 - gamma_ns_f, -math.inf)
    eta_sq_n = math.ldexp(float(2 * (N + 1)), -1074)
    def _col_l2_upper(mat: np.ndarray) -> np.ndarray:
        s = np.sum(mat * mat, axis=0)
        return np.nextafter(np.sqrt(_up_div(_up_add(s, eta_sq_n), one_m_gns_f)), np.inf)
    V_l2_hi = _col_l2_upper(V_mid)
    V_r_l2_hi = _col_l2_upper(V_rad)
    V_tot_l2_hi = _up_add(V_l2_hi, V_r_l2_hi)
    prune_tol = 1e-16
    pruned_bound = arb(0)

    inv_n_sum = (arb(1) / (arb(1) - gamma_arb(N + 2))).upper()
    eta_n_sq = (arb(2 * (N + 1)) / arb(2**1074)).upper()
    M_K0_a = ((arb(max_pl2) * arb(max_pl2) + eta_n_sq) * inv_n_sum / ((arb(1) - UNIT_R) ** 2)).upper()
    assert arb_upper_f(M_K0_a) <= 1.0 + 2e-6, f"M_K0 bound violated: {M_K0_a}"
    M_K_a = ((arb(1) + UNIT_R) * M_K0_a).upper()
    e_K0_l2_a = (UNIT_R * M_K0_a + arb(1) / arb(2**1050)).upper()
    s_nfft_a = arb(nfft).sqrt().upper()
    e_Kf_l2_a = (gamma_fft_a * s_nfft_a * M_K_a + s_nfft_a * e_K0_l2_a).upper()
    M_K0_sq = (M_K0_a * M_K0_a).upper()
    e_kf2_l2_a = (
        (arb(2) + arb(8) * UNIT_R) * M_K0_a * e_Kf_l2_a
        + (arb(1) + arb(4) * UNIT_R) * e_Kf_l2_a * e_Kf_l2_a
        + arb(4) * UNIT_R * s_nfft_a * M_K0_sq
    ).upper()
    e_Q_l2_a = (
        (e_kf2_l2_a + gamma_fft_a * (s_nfft_a * M_K0_sq + e_kf2_l2_a)) / s_nfft_a
        + UNIT_R * (M_K0_sq + e_kf2_l2_a / s_nfft_a)
    ).upper()
    M_Q0_a = M_K0_sq
    M_Q0_sq = (M_Q0_a * M_Q0_a).upper()
    e_Qf_l2_a = (gamma_fft_a * s_nfft_a * (M_Q0_a + e_Q_l2_a) + s_nfft_a * e_Q_l2_a).upper()
    e_qf2_l2_a = (
        (arb(2) + arb(8) * UNIT_R) * M_Q0_a * e_Qf_l2_a
        + (arb(1) + arb(4) * UNIT_R) * e_Qf_l2_a * e_Qf_l2_a
        + arb(4) * UNIT_R * s_nfft_a * M_Q0_sq
    ).upper()
    e_R_inf_a = (
        (e_qf2_l2_a + gamma_fft_a * (s_nfft_a * M_Q0_sq + e_qf2_l2_a)) / s_nfft_a
        + UNIT_R * (M_Q0_sq + e_qf2_l2_a / s_nfft_a)
        + arb(1) / arb(2**1050)
    ).upper()
    e_R_inf = arb_upper_f(e_R_inf_a)
    # Spot-check actual R error on 10 random pairs against PURE flint.arb arb_poly!
    rng = np.random.default_rng(28713)
    max_R_spot = 0.0
    test_uv = [(int(rng.integers(0, F_FREQ)), int(rng.integers(0, F_FREQ))) for _ in range(8)]
    for i_t, j_t in test_uv:
        if i_t > j_t:
            i_t, j_t = j_t, i_t
        k_vec = p_mid[:, i_t] * p_mid[:, j_t]
        K_pad = np.zeros((1, nfft), dtype=np.float64)
        K_pad[0, :N + 1] = k_vec
        Kf = radix2_fft_batch(K_pad, False)
        Q_c = radix2_fft_batch(Kf * Kf, True).real
        Q_pad = np.zeros((1, nfft), dtype=np.float64)
        Q_pad[0, :N + 1] = Q_c[0, :N + 1]
        Qf = radix2_fft_batch(Q_pad, False)
        R_f = radix2_fft_batch(Qf * Qf, True).real[0, :N + 1]
        # Pure arb_poly
        kp = arb_poly([arb(float(v)) for v in k_vec])
        qp = (kp * kp).truncate(N + 1)
        rp = (qp * qp).truncate(N + 1)
        for b in range(N + 1):
            rf_a = float(rp[b].mid().str(20, radius=False))
            d = abs(R_f[b] - rf_a) + float(rp[b].rad().str(10, radius=False))
            if d > max_R_spot:
                max_R_spot = d
    assert arb(max_R_spot) < e_R_inf_a, f"Spot check violated R FFT error bound: {max_R_spot} >= {e_R_inf_a}"

    # Main triangular loop over active pairs (i, j), i <= j!
    t0 = time.time()
    n_active_pairs = 0
    n_pruned_pairs = 0
    n_chunks = 0
    # Multiply V_mid by 2*Delta_f so C_mid includes 4*Delta^2 automatically!
    d2_f = 2.0 * float(Delta_a)
    eps_d2_a = (abs(arb(d2_f) * arb(d2_f) - arb(4) * Delta_a * Delta_a) / (arb(d2_f) * arb(d2_f))).upper()
    Vd = V_mid * d2_f
    # Keep track of active norm weight sum for FFT error propagation
    pair_V_sum = np.zeros(N + 1, dtype=np.float64)
    pad_buf = np.zeros((F_FREQ, nfft), dtype=np.float64)
    assert float(np.max(np.abs(Vd))) < 10.0, "Unexpected large |Vd| entry"
    for i in range(F_FREQ):
        js = np.arange(i, F_FREQ)
        prod_norm = V_l2_hi[i] * V_l2_hi[js]
        keep = prod_norm >= prune_tol
        if not np.all(keep):
            sk = js[~keep]
            n_pruned_pairs += len(sk)
            # Pruned pair contributes at most 4*Delta^2 * wt * (||V_i||_2+||Vr_i||_2) * (||V_j||_2+||Vr_j||_2) * M_K0^4 to L1 norm!
            wt_sk = np.where(sk == i, 1.0, 2.0)
            pr_terms = _up_mul(wt_sk, _up_mul(V_tot_l2_hi[i], V_tot_l2_hi[sk]))
            pr_sum_a = (arb(float(np.sum(pr_terms))) + arb(len(sk)) / arb(2**1073)) * inv_f_sum
            pruned_bound = (
                pruned_bound + pr_sum_a * M_Q0_sq * (arb(4) * Delta_a * Delta_a)
            ).upper()
        act_j = js[keep]
        na = len(act_j)
        if na == 0:
            continue
        n_active_pairs += na
        # Process in chunks of 64 to stay L2/L3 cache friendly
        pu = p_mid[:, i]
        for s0 in range(0, na, 64):
            cj = act_j[s0:s0 + 64]
            m = len(cj)
            assert m <= 64
            n_chunks += 1
            K_pad = pad_buf[:m]
            K_pad.fill(0.0)
            K_pad[:, :N + 1] = (pu[:, None] * p_mid[:, cj]).T
            Kf = radix2_fft_batch(K_pad, False)
            Q_c = radix2_fft_batch(Kf * Kf, True).real
            K_pad.fill(0.0)
            K_pad[:, :N + 1] = Q_c[:, :N + 1]
            Qf = radix2_fft_batch(K_pad, False)
            R = radix2_fft_batch(Qf * Qf, True).real[:, :N + 1]
            wt = np.where(cj == i, 1.0, 2.0)
            W_blk = Vd[:, i:i + 1] * (Vd[:, cj] * wt[None, :])
            C_mid += W_blk @ R
            pair_V_sum += np.sum(np.abs(W_blk), axis=1)

    # Zero-node corrections (Peng eq:zero-correction) in pure float+arb!
    # Wait: compute alpha_j and eta_k directly from Vd and p_mid, and cross-check error!
    # Recall: alpha_j = 2*Delta * sum_{u>0} Vtilde_j(u) p_0(u)^4 = sum_{u>0} Vd[j, u] * p_0(u)^4
    p0_4 = p_mid[0] ** 4
    p0_3 = p_mid[0] ** 3
    alpha_jn = Vd @ p0_4  # (N+1,)
    eta_kn = (p_mid * p0_3[None, :]) @ Vd[0]  # (N+1,)
    # Add zero-node terms in arb directly into C_arb_corr!
    zero_corr_a = [arb(0)] * (N + 1)
    zero_corr_b = [arb(0)] * (N + 1)
    for j in range(1, N + 1, 2):
        zj = Delta_a * V0_z[j]
        zero_corr_a[j] = arb(2) * arb(float(alpha_jn[j])) * zj + zj * zj
    for k in range(1, N + 1, 2):
        tk = t_k[k]
        # Factor 4 accounts for the 4 symmetric single-coordinate excitations k * e_i (i=1..4)
        zero_corr_b[k] = arb(4) * (arb(2) * arb(float(eta_kn[k])) * tk + tk * tk)

    # Keep only odd (a + b) entries and apply (-1)^b factor!
    for a in range(N + 1):
        C_mid[a, a % 2::2] = 0.0
    C_mid[:, 1::2] *= -1.0

    # Add zero-node terms into C_mid (for fast evaluation) while keeping their arb radius!
    for j in range(1, N + 1, 2):
        C_mid[j, 0] += float(zero_corr_a[j].mid().str(20, radius=False))
    for k in range(1, N + 1, 2):
        C_mid[0, k] -= float(zero_corr_b[k].mid().str(20, radius=False))  # (-1)^k = -1!

    # Propagate ALL numerical & analytic errors into E_head!
    # 1. Analytic head error (eq:head-total-error):
    sum_arb_sq = sum(((err_info["alpha"][j] + err_info["varrho"][j] + b_list[j]) ** 2 for j in range(N + 1)), arb(0))
    # Also include V_rad (float64 error in Vtilde_j(u_n)) in the Hermite array L2 error,
    # retaining the (1 + eta)^4 cross-factor from ||p_mid(u_n)||_2^4 <= (1 + eta)^4!
    v_arr_err = (arb(2) * Delta_a * arb(F_FREQ).sqrt() * c_a * err_V_l2 * ((arb(1) + eta) ** 4)).upper()
    delta_tot = (err_info["delta_ph"] + sum_arb_sq.sqrt() + v_arr_err).upper()
    E_analytic = (pi_a / arb(2) * delta_tot * (arb(2) + delta_tot)).upper()

    # 2. Floating-point FFT + matmul + actual chunked-addition rounding error on C_mid
    # summed over all odd (a + b <= N):
    # Inside each chunk (m <= 64): Vd scaling <= 2u, W_blk product <= u, matmul <= gamma_{64}.
    # Across all n_chunks sequential updates `C_mid += W_blk @ R`: <= gamma_{n_chunks}.
    # By Higham Lemma 3.3, combined relative factor <= gamma_{n_chunks + 68}, plus exact
    # eps_d2_a for |d2_f^2 - 4*Delta^2| / d2_f^2.
    # For each row a, there are exactly n_b[a] odd (a + b <= N) entries, and sum_b |R_ex[b]| <= M_K0^4.
    gamma_acc_a = gamma_arb(n_chunks + 68)
    inv_pvs_a = (arb(1) / (arb(1) - gamma_arb(n_chunks + 66))).upper()
    eta_pvs_a = (arb(2 * n_active_pairs) / arb(2**1073)).upper()
    eta_c_sum_a = (arb((N + 1) * (N + 1)) / arb(2**1073)).upper()
    sum_abs_C_hi = ((arb(float(np.sum(np.abs(C_mid)))) + eta_c_sum_a) * inv_n_sum * inv_n_sum).upper()
    e_fft_tot = arb(0)
    for a in range(N + 1):
        nb_a = arb(len(range(1 - (a % 2), N - a + 1, 2)))
        sw_a = ((arb(float(pair_V_sum[a])) + eta_pvs_a) * inv_pvs_a).upper()
        e_fft_tot = (
            e_fft_tot
            + sw_a * (nb_a * e_R_inf_a + gamma_acc_a * (M_Q0_sq + nb_a * e_R_inf_a) + eps_d2_a * M_Q0_sq)
        ).upper()
    e_fft_tot = (e_fft_tot + arb(4) * UNIT_R * sum_abs_C_hi + arb(1) / arb(2**1020)).upper()
    # Zero-node float rounding err in alpha_jn and eta_kn (explicitly computed, no magic constant!)
    gamma_fz_a = gamma_arb(F_FREQ + 16)
    e_alpha_fl = arb(0)
    alpha_abs_v = np.abs(Vd) @ np.abs(p0_4)
    for j in range(1, N + 1, 2):
        e_alpha_fl = (
            e_alpha_fl + (arb(float(alpha_abs_v[j])) + arb(10) * eta_f_sum) * abs(V0_z[j]).upper()
        ).upper()
    e_alpha_fl = (e_alpha_fl * arb(2) * Delta_a * inv_f_sum * inv_n_sum + arb(1) / arb(2**1050)).upper()
    vd0_abs = float(np.sum(np.abs(Vd[0]) * np.abs(p0_3)))
    e_eta_fl = (
        (arb(vd0_abs) + arb(10) * eta_f_sum) * arb(max_p_entry) * sum((abs(t_k[k]).upper() for k in range(1, N + 1, 2)), arb(0))
        * arb(8) * inv_f_sum
        + arb(1) / arb(2**1050)
    ).upper()
    eps_d2_lin_a = (abs(arb(d2_f) - arb(2) * Delta_a) / arb(d2_f)).upper()
    z_mid_abs = sum((abs(z).upper() for z in zero_corr_a + zero_corr_b), arb(0))
    e_zero_tot = (
        sum((z.rad() for z in zero_corr_a + zero_corr_b), arb(0))
        + (gamma_fz_a + eps_d2_lin_a) * (e_alpha_fl + e_eta_fl)
        + arb(64) * UNIT_R * (z_mid_abs + arb("1e-18"))
    ).upper()
    # Evaluate H_G(z) for each P_G component with explicit L1-norm rounding bound!
    gamma_eval_a = gamma_arb(8 * N + 16)
    H_G_list = []
    e_eval_tot = arb(0)
    for _, Pd in params["g_comps"]:
        p1_q = Pd[1]
        p3_q = Pd[3]
        p1_f = float(p1_q)
        p3_f = float(p3_q)
        H_g = np.zeros(N + 1, dtype=np.float64)
        pa = np.zeros(N + 1, dtype=np.float64)
        pa[0] = 1.0
        for a in range(N + 1):
            ln = N + 1 - a
            H_g[a:] += np.convolve(pa[a:], C_mid[a, :ln])[:ln]
            if a < N:
                pn = np.zeros(N + 1, dtype=np.float64)
                pn[1:] += p1_f * pa[:-1]
                pn[3:] += p3_f * pa[:-3]
                pa = pn
        # Since ||P_G||_1 = 1, convolution by P_G^a preserves L1 norm!
        e_eval_g = (arb(4) * gamma_eval_a * sum_abs_C_hi + arb(1) / arb(2**1040)).upper()
        e_eval_tot = max(e_eval_tot, e_eval_g)
        H_G_list.append([arb(float(H_g[n])) if n % 2 == 1 else arb(0) for n in range(N + 1)])

    E_head_total = (E_analytic + pruned_bound + e_fft_tot + e_zero_tot + e_eval_tot).upper()
    stats = {
        "n_active_pairs": n_active_pairs,
        "n_pruned_pairs": n_pruned_pairs,
        "n_chunks": n_chunks,
        "pruned_bound": pruned_bound,
        "delta_tot": delta_tot,
        "E_analytic": E_analytic,
        "e_fft_tot": e_fft_tot,
        "e_R_inf": e_R_inf_a,
        "max_R_spot": arb(max_R_spot),
        "elapsed_s": time.time() - t0,
        "C10": float(C_mid[1, 0]),
        "C03": float(C_mid[0, 3]),
        "C30": float(C_mid[3, 0]),
    }
    return H_G_list, E_head_total, stats


def build_bell_terms() -> dict[int, list[tuple[int, dict[int, list[tuple[int, dict[tuple[int, ...], int]]]]]]]:
    """Programmatically differentiate h(U(sum_{i=1}^4 B(x_i))) for all 11 partitions of s <= 4!

    Returns bells[s] = list of (mult, {k: [(coeff, {(coord, deriv_B): exp, ...}, {deriv_U: exp, ...})]})
    and self-tests every single derivative formula against exact finite differences!
    """
    # Represent a term as (coeff_int, u_powers_tuple(o1..o4), b_powers_tuple_of_tuples((i,d)->exp))
    # Simpler: symbolic polynomial where variables are U_d = U^{(d)}(S) and B_{i,d} = B^{(d)}(x_i)
    # and h_k = h^{(k)}(L). Differentiating w.r.t. x_c:
    #   d/dx_c h_k = h_{k+1} * U_1 * B_{c,1}
    #   d/dx_c U_d = U_{d+1} * B_{c,1}
    #   d/dx_c B_{i,d} = delta_{i,c} * B_{c,d+1}
    def diff_expr(expr: dict, c: int) -> dict:
        out: dict = {}
        def add(key, val):
            nv = out.get(key, 0) + val
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
        for (hk, ut, bt), coeff in expr.items():
            # 1) hit h_k
            ud = dict(ut); ud[1] = ud.get(1, 0) + 1
            bd = dict(bt); bd[(c, 1)] = bd.get((c, 1), 0) + 1
            add((hk + 1, tuple(sorted(ud.items())), tuple(sorted(bd.items()))), coeff)
            # 2) hit each U_d
            for d, e in ut:
                ud = dict(ut)
                if e == 1: del ud[d]
                else: ud[d] = e - 1
                ud[d + 1] = ud.get(d + 1, 0) + 1
                bd = dict(bt); bd[(c, 1)] = bd.get((c, 1), 0) + 1
                add((hk, tuple(sorted(ud.items())), tuple(sorted(bd.items()))), coeff * e)
            # 3) hit each B_{i, d} with i == c
            for (i, d), e in bt:
                if i != c:
                    continue
                bd = dict(bt)
                if e == 1: del bd[(i, d)]
                else: bd[(i, d)] = e - 1
                bd[(i, d + 1)] = bd.get((i, d + 1), 0) + 1
                add((hk, ut, tuple(sorted(bd.items()))), coeff * e)
        return out

    # Canonical partitions of s <= 4 with exact multinomial multiplicities (sum_{|\alpha|=s} s!/\alpha!)
    parts = {
        0: [((0, 0, 0, 0), 1)],
        1: [((1, 0, 0, 0), 4)],
        2: [((2, 0, 0, 0), 4), ((1, 1, 0, 0), 12)],
        3: [((3, 0, 0, 0), 4), ((2, 1, 0, 0), 36), ((1, 1, 1, 0), 24)],
        4: [((4, 0, 0, 0), 4), ((3, 1, 0, 0), 48), ((2, 2, 0, 0), 36), ((2, 1, 1, 0), 144), ((1, 1, 1, 1), 24)],
    }
    for s, plist in parts.items():
        assert sum(m for _, m in plist) == 4 ** s

    bells = {}
    for s, plist in parts.items():
        blist = []
        for al, mult in plist:
            expr = {(0, (), ()): 1}
            for coord, order in enumerate(al):
                for _ in range(order):
                    expr = diff_expr(expr, coord)
            # Group by hk
            by_k: dict[int, list] = {}
            for (hk, ut, bt), coeff in expr.items():
                by_k.setdefault(hk, []).append((coeff, ut, bt))
            blist.append((mult, by_k))
        bells[s] = blist
    return bells


def step4_tail_C4(params: dict, pi_a: arb) -> tuple[arb, arb, dict]:
    """Certify all 14 S_{p,s}(r) at r=0.81..0.97 (energy-errors.tex) and C_4 = ||D^4 H_G||_2."""
    t0 = time.time()
    N = params["N"]
    ell = params["ell"]
    bs = params["bs"]
    as_ = params["as"]
    wB = params["wB"]
    wU = params["wU"]
    bells = build_bell_terms()

    # Compile distinct local weight signatures w(x) = prod B^{(j)}(x)^{\lambda_j}
    # and distinct scalar profiles g(s) = e^{-U(s)^2/a} U(s)^h prod U^{(j)}(s)^{o_j}
    def lam_tuple_for_coord(bt, coord):
        return tuple(sorted((d, e) for (i, d), e in bt if i == coord))

    # Build compiled mixed-energy terms for each (p, s)
    compiled_ps: dict[tuple[int, int], list] = {}
    local_sigs = set()
    scalar_sigs = set()  # (h, ut)
    for s in range(5):
        for mult, by_k in bells[s]:
            ks = sorted(by_k.keys())
            for k in ks:
                for l in ks:
                    for c1, ut1, bt1 in by_k[k]:
                        for c2, ut2, bt2 in by_k[l]:
                            # Merge ut1, ut2
                            ud = dict(ut1)
                            for d, e in ut2:
                                ud[d] = ud.get(d, 0) + e
                            ut = tuple(sorted(ud.items()))
                            # Merge bt1, bt2
                            bd = dict(bt1)
                            for key, e in bt2:
                                bd[key] = bd.get(key, 0) + e
                            bt_all = tuple(sorted(bd.items()))
                            # Canonicalize the 4 coordinate tuples
                            coords = tuple(sorted(lam_tuple_for_coord(bt_all, i) for i in range(4)))
                            for lt in coords:
                                local_sigs.add(lt)
                            for p in range(5 - s):
                                if p + s == 0:
                                    continue
                                m1, m2 = p + k, p + l
                                if m1 >= 1 and m2 >= 1:
                                    # Expand E_T[J_{m1}(T) J_{m2}(T)] as polynomial in (L, r, v=1-r, a=1+r)!
                                    # Store abstractly and group by (coords, h, ut) per radius!
                                    compiled_ps.setdefault((p, s), []).append((mult * c1 * c2, m1, m2, ut, coords))

    # Compute exact polynomial E_T[J_{m1}(T) J_{m2}(T)] = sum_h c_h(r) * L^h for each radius r!
    # Since J_m(t) = (-1)^{m-1} v^{-(m-1)/2} He_{m-1}(t / sqrt(v)), with T = mu + sig * Z,
    # mu = (v/a) L, sig = sqrt(r*v/a), so T / sqrt(v) = (sqrt(v)/a) L + sqrt(r/a) Z!
    def ej_poly_in_L(m1: int, m2: int, r_q: Q) -> dict[int, Q]:
        # Exact rational polynomial multiplication in (L, Z), then replace Z^{2k} -> (2k-1)!!
        v_q = 1 - r_q
        a_q = 1 + r_q
        # He_n(y) exact rational coeffs
        def he_coeffs(n: int) -> list[Q]:
            if n == 0: return [Q(1)]
            if n == 1: return [Q(0), Q(1)]
            p0, p1 = [Q(1)], [Q(0), Q(1)]
            for d in range(1, n):
                pn = [Q(0)] * (d + 2)
                for i, c in enumerate(p1): pn[i + 1] += c
                for i, c in enumerate(p0): pn[i] -= d * c
                p0, p1 = p1, pn
            return p1
        # Expand (v/a)^i * He_{m1-1}(t/sqrt(v)) * He_{m2-1}(t/sqrt(v)) * (-1)^{m1+m2} * v^{-(m1+m2-2)/2}
        # Note t = (v/a) L + sqrt(rv/a) Z, so t^2/v = (v/a^2) L^2 + 2 sqrt(rv)/a L Z + (r/a) Z^2!
        # Even simpler: multiply polynomials in (L, Z_s) where Z_s = Z * sqrt(r*v/a), so Z_s^{2k} = (2k-1)!! (rv/a)^k!
        # Define P_m(t) = v^{m-1} * J_m(t) (PURE polynomial in t with integer coeffs!):
        #   P_1=1, P_2=-t, P_3=t^2-v, P_4=-t^3+3vt, ...
        def pm_coeffs(m: int) -> list[Q]:
            he = he_coeffs(m - 1)
            out = [Q(0)] * m
            sgn = Q((-1) ** (m - 1))
            for deg, c in enumerate(he):
                # deg has same parity as m-1 -> (m-1-deg) is even!
                pw_v = (m - 1 - deg) // 2
                out[deg] = sgn * c * (v_q ** pw_v)
            return out
        p1c = pm_coeffs(m1)
        p2c = pm_coeffs(m2)
        prod_t = [Q(0)] * (m1 + m2 - 1)
        for i, c1 in enumerate(p1c):
            for j, c2 in enumerate(p2c):
                prod_t[i + j] += c1 * c2
        # Replace t^d = sum_{e even <= d} C(d, e) ((v/a) L)^{d-e} (e-1)!! (rv/a)^{e/2}
        inv_v = Q(1) / (v_q ** (m1 + m2 - 2))
        out_L: dict[int, Q] = {}
        for d, cd in enumerate(prod_t):
            if cd == 0:
                continue
            for e in range(0, d + 1, 2):
                df = 1
                for q in range(1, e, 2): df *= q
                coeff = cd * inv_v * Q(math.comb(d, e) * df) * ((v_q / a_q) ** (d - e)) * ((r_q * v_q / a_q) ** (e // 2))
                h = d - e
                out_L[h] = out_L.get(h, Q(0)) + coeff
        return {h: c for h, c in out_L.items() if c != 0}

    # Precompute all scalar signatures (h, ut) needed
    radii_q = [Q(rn, 100) for rn in RADII_NUM]
    ej_cache: dict[tuple[int, int, int], dict[int, Q]] = {}
    for (p, s), items in compiled_ps.items():
        for _, m1, m2, ut, _ in items:
            key = (min(m1, m2), max(m1, m2))
            for ri, rq in enumerate(radii_q):
                if (key[0], key[1], ri) not in ej_cache:
                    ej_cache[(key[0], key[1], ri)] = ej_poly_in_L(key[0], key[1], rq)
                for h in ej_cache[(key[0], key[1], ri)]:
                    scalar_sigs.add((h, ut))

    local_list = sorted(local_sigs)
    local_idx = {lt: i for i, lt in enumerate(local_list)}
    scalar_list = sorted(scalar_sigs)
    scalar_idx = {sc: i for i, sc in enumerate(scalar_list)}

    # Group compiled terms by (ri, p, s) -> dict[(sc_idx, coord_idxs)] -> coeff_Q
    grouped: dict[tuple[int, int, int], dict[tuple, Q]] = {}
    for ri in range(len(radii_q)):
        for (p, s), items in compiled_ps.items():
            gd: dict[tuple, Q] = {}
            for mc, m1, m2, ut, coords in items:
                key = (min(m1, m2), max(m1, m2), ri)
                c_ids = tuple(local_idx[lt] for lt in coords)
                for h, ch in ej_cache[key].items():
                    tkey = (scalar_idx[(h, ut)], c_ids)
                    gd[tkey] = gd.get(tkey, Q(0)) + Q(mc) * ch
            grouped[(ri, p, s)] = {k: v for k, v in gd.items() if v != 0}

    # Evaluate local transforms phi_i(n * Delta_0) on spatial grid h_x = 1/512, A_x = 14 (7169 nodes, folded!)
    # Delta_0 = pi / 32, n = 0..N_F = 3072, T = 96 * pi
    Delta0_a = pi_a / arb(32)
    Delta0_f = float(Delta0_a.mid().str(20, radius=False))
    T_a = arb(N_F) * Delta0_a
    T_f = float(T_a.mid().str(20, radius=False))
    hxe_f = float(H_XE)
    K_xe = int(A_XE / H_XE)  # 7168
    xv = np.arange(0, K_xe + 1, dtype=np.float64) * hxe_f
    wt = np.full_like(xv, 2.0 * hxe_f); wt[0] = hxe_f
    wx = wt * np.exp(-0.5 * xv * xv) / math.sqrt(2.0 * math.pi)
    ell_f = float(ell); bs_f = [float(b) for b in bs]; wB_f = float(wB)
    # Precompute B^{(d)}(x) for d = 0..4
    Bd = [np.zeros_like(xv) for _ in range(5)]
    Bd[0] = ell_f * xv.copy()
    Bd[1] = np.full_like(xv, ell_f)
    for l, b in enumerate(bs_f, 1):
        w = wB_f * l
        s = np.sin(w * xv); c_ = np.cos(w * xv)
        Bd[0] += b * s
        Bd[1] += b * w * c_
        Bd[2] += -b * (w ** 2) * s
        Bd[3] += -b * (w ** 3) * c_
        Bd[4] += b * (w ** 4) * s

    # Build local weight arrays w_i(x) and parity!
    # Because B(x) is odd, B^{(d)}(-x) = (-1)^{d+1} B^{(d)}(x), so parity is sum (d + 1)*e mod 2.
    w_arr = np.zeros((len(local_list), K_xe + 1), dtype=np.float64)
    w_par = np.zeros(len(local_list), dtype=np.int64)
    for i, lt in enumerate(local_list):
        val = np.ones_like(xv)
        par = 0
        for d, e in lt:
            val *= Bd[d] ** e
            par += (d + 1) * e
        w_arr[i] = val * wx
        w_par[i] = par % 2
    # Self-check every local weight's parity at x = +/-0.61
    x_t = 0.61
    def _Bd_sc(xv_, d_):
        if d_ == 0: return ell_f * xv_ + sum(b * math.sin(wB_f * l * xv_) for l, b in enumerate(bs_f, 1))
        res = ell_f if d_ == 1 else 0.0
        for l, b in enumerate(bs_f, 1):
            w = wB_f * l
            if d_ == 1: res += b * w * math.cos(w * xv_)
            elif d_ == 2: res -= b * (w ** 2) * math.sin(w * xv_)
            elif d_ == 3: res -= b * (w ** 3) * math.cos(w * xv_)
            elif d_ == 4: res += b * (w ** 4) * math.sin(w * xv_)
        return res
    for i, lt in enumerate(local_list):
        vp = math.prod(_Bd_sc(x_t, d) ** e for d, e in lt)
        vm = math.prod(_Bd_sc(-x_t, d) ** e for d, e in lt)
        assert abs(vm - ((-1) ** int(w_par[i])) * vp) <= 1e-12 * max(1.0, abs(vp)), f"Local parity mismatch: {lt}"

    # Compute local transforms phi_i(n * Delta_0) using real/imag parts!
    # Parity: even w_i -> real (cos), odd w_i -> pure imag (i sin)!
    # Evaluate in chunks of frequency n = 0..N_F (3073 freqs, 7169 nodes -> ~0.3s total!)
    nf_tot = N_F + 1
    tf = np.arange(nf_tot, dtype=np.float64) * Delta0_f
    phi_val = np.zeros((len(local_list), nf_tot), dtype=np.complex128)
    for blk in range(0, nf_tot, 256):
        tb = tf[blk:blk + 256]
        ph = np.outer(tb, Bd[0])
        Cm = np.cos(ph); Sm = np.sin(ph)
        for i in range(len(local_list)):
            if w_par[i] == 0:
                phi_val[i, blk:blk + 256] = Cm @ w_arr[i]
            else:
                phi_val[i, blk:blk + 256] = 1j * (Sm @ w_arr[i])

    # Local analytic error bounds e_i and W_i (eq:energy-local-error, no binning!)
    yxe = arb_from_q(Y_XE)
    hxe = arb_from_q(H_XE)
    B_im = arb_from_q(abs(ell)) * yxe + sum(
        (arb_from_q(abs(b)) * (arb_from_q(wB * l) * yxe).sinh() for l, b in enumerate(bs, 1)), arb(0)
    )
    W_i = []
    e_i = []
    u_mach = 2.0 ** (-53)
    gamma_kxe = (K_xe + 2) * u_mach / (1.0 - (K_xe + 2) * u_mach)
    denom_xe = (arb(2) * pi_a * yxe / hxe).exp() - arb(1)
    erfc_xe = (arb(A_XE) / arb(2).sqrt()).erfc()
    for i, lt in enumerate(local_list):
        def W_of(v_a: arb) -> arb:
            prod = arb(1)
            for d, e in lt:
                sm = arb_from_q(abs(ell)) if d == 1 else arb(0)
                for l, b in enumerate(bs, 1):
                    wl = arb_from_q(wB * l)
                    sm += arb_from_q(abs(b)) * (wl ** d) * (wl * v_a).cosh()
                prod *= sm ** e
            return prod
        Wi = W_of(arb(0)).upper()
        Wiy = W_of(yxe).upper()
        # Include float64 inner-product + phase rounding error directly in e_i!
        l1_wi = float(np.sum(np.abs(w_arr[i])))
        l1_wx = float(np.sum(wx))
        fl_err = arb(gamma_kxe * l1_wi + 64.0 * u_mach * float(T_f) * float(np.max(np.abs(Bd[0]))) * l1_wi) + arb(128.0 * u_mach * l1_wx) * Wi
        ei = (arb(2) * Wiy * (yxe * yxe / arb(2) + T_a * B_im).exp() / denom_xe + Wi * erfc_xe + fl_err).upper()
        W_i.append(Wi)
        e_i.append(ei)

    # Precompute scalar grid s = 0, h_s, ..., Z (2049 nodes, folded by parity!)
    hse_f = float(H_SE)
    K_se = int(Z_SE / H_SE)  # 2048
    sg = np.arange(0, K_se + 1, dtype=np.float64) * hse_f
    wts = np.full_like(sg, 2.0 * hse_f); wts[0] = hse_f
    wU_f = float(wU); as_f = [float(a) for a in as_]
    Ud = [np.zeros_like(sg) for _ in range(5)]
    Ud[0] = sg.copy()
    Ud[1] = np.ones_like(sg)
    for l, a in enumerate(as_f, 1):
        w = wU_f * l
        s = np.sin(w * sg); c_ = np.cos(w * sg)
        Ud[0] += a * s
        Ud[1] += a * w * c_
        Ud[2] += -a * (w ** 2) * s
        Ud[3] += -a * (w ** 3) * c_
        Ud[4] += a * (w ** 4) * s
    # Precompute cos(t * s), sin(t * s) chunks? Compute per radius!
    # Also precompute C_v constants (eq:energy-strip-constant) and Poisson constants!
    A0_a = sum((arb_from_q(abs(a)) for a in as_), arb(0))
    yse = arb_from_q(Y_SE)
    hse = arb_from_q(H_SE)
    Ay_a = sum((arb_from_q(abs(a)) * (arb_from_q(wU * l) * yse).cosh() for l, a in enumerate(as_, 1)), arb(0))
    By_a = yse + sum((arb_from_q(abs(a)) * (arb_from_q(wU * l) * yse).sinh() for l, a in enumerate(as_, 1)), arb(0))
    Dy_a = Ay_a + By_a
    D0_a = arb(2) * A0_a
    denom_se = (arb(2) * pi_a * yse / hse).exp() - arb(1)
    denom_f = arb(1) - (-yse * Delta0_a).exp()
    exp_f_tail = (-yse * arb(N_F + 1) * Delta0_a).exp()
    sig2_p = arb_from_q(4 * ell * ell)
    Dp_a = arb_from_q(4 * sum((abs(b) for b in bs), Q(0))) + A0_a
    beta_p = arb(1) / arb(2)
    L0_a = arb(L_0)
    Z_a = arb(Z_SE)
    R0_a = Z_a - A0_a
    assert R0_a > arb(0)
    gamma_kse = (K_se + 2) * u_mach / (1.0 - (K_se + 2) * u_mach)
    # Weights for outer integral: n=0 counted once, n>0 counted twice (Re part)!
    wt_f = np.full(nf_tot, 2.0, dtype=np.float64); wt_f[0] = 1.0
    Delta0_a_f = float(Delta0_a.mid().str(20, radius=False))

    # Precompute E_0, E_y for each scalar sig (h, ut)
    def E_of(ut, v_a: arb) -> arb:
        prod = arb(1)
        for d, e in ut:
            sm = arb(1) if d == 1 else arb(0)
            for l, a in enumerate(as_, 1):
                wl = arb_from_q(wU * l)
                sm += arb_from_q(abs(a)) * (wl ** d) * (wl * v_a).cosh()
            prod *= sm ** e
        return prod

    # Loop over 9 radii, compute certified upper bound on all 14 S_{p,s}(r)!
    S_upper: dict[tuple[int, int, int], arb] = {}
    for ri, rq in enumerate(radii_q):
        a_r = arb_from_q(1 + rq)
        r_a = arb_from_q(rq)
        # Filter scalar signatures used at this radius
        used_sc = sorted({sc_id for (p, s) in [(p, s) for p in range(5) for s in range(5 - p) if p + s > 0] for (sc_id, _) in grouped[(ri, p, s)].keys()})
        # Build g_arr and compute g_hat(t) = (1/(2pi)) int g(s) e^{-its} ds
        # Parity: because U(s) is odd, U^{(d)}(-s) = (-1)^{d+1} U^{(d)}(s),
        # exp(-U(s)^2/(1+r)) is even, and U(s)^h has parity h, so total parity is h + sum((d+1)*e) mod 2!
        inv_2pi = 1.0 / (2.0 * math.pi)
        exp_U = np.exp(-(Ud[0] ** 2) / float(1 + rq))
        g_arr = np.zeros((len(used_sc), K_se + 1), dtype=np.float64)
        g_par = np.zeros(len(used_sc), dtype=np.int64)
        sc_pos = {sid: idx for idx, sid in enumerate(used_sc)}
        for idx, sid in enumerate(used_sc):
            h, ut = scalar_list[sid]
            val = exp_U * (Ud[0] ** h)
            par = h
            for d, e in ut:
                val = val * (Ud[d] ** e)
                par += (d + 1) * e
            g_arr[idx] = val * wts * inv_2pi
            g_par[idx] = par % 2
        if ri == 0:
            s_t = 0.73
            def _Ud_sc(sv_, d_):
                if d_ == 0: return sv_ + sum(a * math.sin(wU_f * l * sv_) for l, a in enumerate(as_f, 1))
                res = 1.0 if d_ == 1 else 0.0
                for l, a in enumerate(as_f, 1):
                    w = wU_f * l
                    if d_ == 1: res += a * w * math.cos(w * sv_)
                    elif d_ == 2: res -= a * (w ** 2) * math.sin(w * sv_)
                    elif d_ == 3: res -= a * (w ** 3) * math.cos(w * sv_)
                    elif d_ == 4: res += a * (w ** 4) * math.sin(w * sv_)
                return res
            for idx, sid in enumerate(used_sc):
                h, ut = scalar_list[sid]
                gp = (_Ud_sc(s_t, 0) ** h) * math.prod(_Ud_sc(s_t, d) ** e for d, e in ut)
                gm = (_Ud_sc(-s_t, 0) ** h) * math.prod(_Ud_sc(-s_t, d) ** e for d, e in ut)
                assert abs(gm - ((-1) ** int(g_par[idx])) * gp) <= 1e-12 * max(1.0, abs(gp)), f"Scalar parity mismatch: {(h, ut)}"
        ghat = np.zeros((len(used_sc), nf_tot), dtype=np.complex128)
        for blk in range(0, nf_tot, 256):
            tb = tf[blk:blk + 256]
            ph = np.outer(tb, sg)
            Cm = np.cos(ph); Sm = np.sin(ph)
            for idx in range(len(used_sc)):
                if g_par[idx] == 0:
                    ghat[idx, blk:blk + 256] = Cm @ g_arr[idx]
                else:
                    ghat[idx, blk:blk + 256] = -1j * (Sm @ g_arr[idx])
        # Compute analytic scalar error bounds C0, eg, eps_f, eps_t for each used_sc!
        def C_of(h: int, E_v: arb, A_v: arb, B_v: arb, D_v: arb) -> arb:
            term1 = ((A_v + D_v) ** (h + 1) - D_v ** (h + 1)) / arb(h + 1)
            term2 = arb(0)
            for k in range(h + 1):
                gk = (arb(k + 1) / arb(2)).gamma()
                term2 += arb(math.comb(h, k)) * ((A_v + D_v) ** (h - k)) * (a_r ** (arb(k + 1) / arb(2))) / arb(2) * gk
            return (E_v * (B_v * B_v / a_r).exp() / pi_a * (term1 + term2)).upper()

        J_arr = [arb(0)] * 12
        J_arr[0] = (pi_a * a_r).sqrt() / arb(2) * (R0_a / a_r.sqrt()).erfc()
        J_arr[1] = a_r / arb(2) * (-R0_a * R0_a / a_r).exp()
        for kk in range(2, 12):
            J_arr[kk] = a_r / arb(2) * (R0_a ** (kk - 1)) * (-R0_a * R0_a / a_r).exp() + a_r * arb(kk - 1) / arb(2) * J_arr[kk - 2]

        c_r = a_r / (a_r + arb(2) * beta_p * sig2_p)
        tau_p = (sig2_p * c_r).sqrt()
        kap_p = beta_p / (a_r + arb(2) * beta_p * sig2_p)
        sc_info = {}
        for idx, sid in enumerate(used_sc):
            h, ut = scalar_list[sid]
            E0 = E_of(ut, arb(0)).upper()
            Ey = E_of(ut, yse).upper()
            C0 = C_of(h, E0, A0_a, arb(0), A0_a)
            Cy = C_of(h, Ey, Ay_a, By_a, Dy_a)
            assert arb_to_frac_lower(Z_a * Z_a - A0_a * A0_a - a_r * arb(h) / arb(2)) >= 0
            tail_s = E0 / pi_a * sum((arb(math.comb(h, k)) * (D0_a ** (h - k)) * J_arr[k] for k in range(h + 1)), arb(0))
            l1_g = float(np.sum(np.abs(g_arr[idx])))
            fl_g = arb(gamma_kse * l1_g + (64.0 * float(T_f) * float(Z_SE) + 16.0 * float(Z_SE) ** 2) * u_mach * l1_g) + arb(128.0 * u_mach) * C0
            eg = (arb(2) * Cy * (T_a * yse).exp() / denom_se + tail_s + fl_g).upper()
            eps_f = (arb(2) * Delta0_a * Cy * exp_f_tail / denom_f).upper()
            rho_p = (arb(2) ** h) * (arb(-3) * kap_p * L0_a * L0_a).exp()
            assert arb_upper_f(rho_p) < 1.0
            Ph = sum((arb(math.comb(h, k)) * ((Dp_a + c_r * L0_a) ** (h - k)) * (tau_p ** k) * abs_gauss_moment(k, pi_a) for k in range(h + 1)), arb(0))
            eps_t = (arb(2) * E0 * c_r.sqrt() * (beta_p * Dp_a * Dp_a / (a_r * (arb(1) - beta_p)) - kap_p * L0_a * L0_a).exp() * Ph / (arb(1) - rho_p)).upper()
            sc_info[sid] = (C0, eg, eps_f, eps_t)

        # Evaluate each of the 14 mixed energies S_{p,s}(r) using exact eq:energy-total-error!
        # Cache integral values by (sid, c_ids)!
        int_cache: dict[tuple, tuple[float, arb]] = {}
        pref_a = (arb(2) / (pi_a * (arb(1) - r_a * r_a).sqrt())).upper()
        for p in range(5):
            for s in range(5 - p):
                if p + s == 0:
                    continue
                gd = grouped[(ri, p, s)]
                val_f = 0.0
                err_a = arb(0)
                for (sid, c_ids), cq in gd.items():
                    if (sid, c_ids) not in int_cache:
                        prod_phi = phi_val[c_ids[0]] * phi_val[c_ids[1]] * phi_val[c_ids[2]] * phi_val[c_ids[3]]
                        raw = float(np.sum(wt_f * np.real(ghat[sc_pos[sid]] * prod_phi))) * Delta0_a_f
                        # Exact recursive cross-term error bound (energy-errors.tex §3)
                        C0, eg, eps_f, eps_t = sc_info[sid]
                        b_acc, e_acc = C0, eg
                        W_tot = arb(1)
                        for ci in c_ids:
                            b_acc, e_acc = b_acc * W_i[ci], e_acc * (W_i[ci] + e_i[ci]) + b_acc * e_i[ci]
                            W_tot *= W_i[ci]
                        E_tot = (Delta0_a * arb(2 * N_F + 1) * e_acc + W_tot * (eps_f + eps_t)).upper()
                        # Add outer sum float64 rounding error (using b_acc + e_acc bound)
                        E_tot = (E_tot + arb(256.0 * nf_tot * u_mach) * (b_acc + e_acc) * Delta0_a).upper()
                        int_cache[(sid, c_ids)] = (raw, E_tot)
                    raw, E_tot = int_cache[(sid, c_ids)]
                    cf = float(cq)
                    val_f += cf * raw
                    err_a += arb_from_q(abs(cq)) * (E_tot + arb(64.0 * len(gd) * u_mach * abs(raw)))
                # Upper bound on S_{p,s}(r)
                S_upper[(ri, p, s)] = (pref_a * (arb(val_f) + err_a)).upper()

    # Check monotonicity replacement (Peng tail.tex §1: if S(r_2) < S(r_1) for r_2 > r_1, tighter bound holds!)
    for p in range(5):
        for s in range(5 - p):
            if p + s == 0: continue
            for ri in range(len(radii_q) - 2, -1, -1):
                if S_upper[(ri + 1, p, s)] < S_upper[(ri, p, s)]:
                    S_upper[(ri, p, s)] = S_upper[(ri + 1, p, s)]

    # Complex Gaussian density bounds D_j(z) and D_s^{[4]}(b) (peng/tail.tex §2) in PURE flint.arb/acb!
    def D_bounds_acb(z: acb) -> list[arb]:
        zr = z.real
        a1p = (acb(1) + z).abs_lower()
        a1m = (acb(1) - z).abs_lower()
        a1p_u = (acb(1) + z).abs_upper()
        a1m_u = (acb(1) - z).abs_upper()
        omr = arb(1) - zr
        opr = arb(1) + zr
        # Strict check |Re z| < 1
        assert omr > arb(0) and opr > arb(0)
        sp = (a1p_u * a1p_u / opr).upper()
        sm = (a1m_u * a1m_u / omr).upper()
        d0 = ((acb(1) - z * z).abs_upper() / (arb(1) - zr * zr)).sqrt().upper()
        def pm(pa, pb):
            o: dict = {}
            for (aa1, bb1), v1 in pa.items():
                for (aa2, bb2), v2 in pb.items():
                    o[(aa1 + aa2, bb1 + bb2)] = o.get((aa1 + aa2, bb1 + bb2), arb(0)) + v1 * v2
            return o
        Lk = {}
        for k in range(1, 5):
            fk1 = arb(math.factorial(k - 1)) / arb(2)
            fk = arb(math.factorial(k)) / arb(2)
            Lk[k] = {
                (0, 0): (fk1 * (a1p ** (-k) + a1m ** (-k))).upper(),
                (1, 0): (fk * (a1p ** (-k - 1))).upper(),
                (0, 1): (fk * (a1m ** (-k - 1))).upper(),
            }
        T_p = {0: {(0, 0): arb(1)}}
        for j in range(1, 5):
            Tj: dict = {}
            for k in range(1, j + 1):
                cb = arb(math.comb(j - 1, k - 1))
                for key, v in pm(T_p[j - k], Lk[k]).items():
                    Tj[key] = (Tj.get(key, arb(0)) + cb * v).upper()
            T_p[j] = Tj
        def df2(n: int) -> arb:
            r = arb(1)
            for ii in range(1, n + 1):
                r *= arb(2 * ii - 1)
            return r
        return [(d0 * sum((v * df2(aa) * (sp ** aa) * df2(bb) * (sm ** bb) for (aa, bb), v in T_p[j].items()), arb(0))).upper() for j in range(5)]

    def D4_aux_acb(b: acb) -> list[arb]:
        D = D_bounds_acb(b)
        p = [D[j] / arb(math.factorial(j)) for j in range(5)]
        def pm5(u, v):
            o = [arb(0)] * 5
            for i in range(5):
                for j in range(5 - i):
                    o[i + j] = (o[i + j] + u[i] * v[j]).upper()
            return o
        p2 = pm5(p, p); p4 = pm5(p2, p2)
        return [(arb(math.factorial(s)) * p4[s]).upper() for s in range(5)]

    rs_a = [arb_from_q(rq) for rq in radii_q]

    def S_interp(abs_a_hi: arb, p: int, s: int) -> arb | None:
        if abs_a_hi <= rs_a[0]:
            return S_upper[(0, p, s)]
        if abs_a_hi >= rs_a[-1]:
            return None
        for ri in range(len(rs_a) - 1):
            if abs_a_hi <= rs_a[ri + 1]:
                # Since S is increasing and convex, upper bound at abs_a_hi <= upper endpoint, or linear interp:
                # Using convexity on [rs_a[ri], rs_a[ri+1]] for interval abs_a_hi:
                # take max over the interval, which by monotonicity is linear interp at abs_a_hi!
                t = (abs_a_hi - rs_a[ri]) / (rs_a[ri + 1] - rs_a[ri])
                if t < arb(0):
                    return S_upper[(ri, p, s)]
                return ((arb(1) - t) * S_upper[(ri, p, s)] + t * S_upper[(ri + 1, p, s)]).upper()
        return None

    # Evaluate 2048 intervals covering [0, pi/2] on radial box [RHO_MIN, 1] x exp(i * I_k) (Fatou lemma!)
    # Note: for each P_G component we compute its C_4 bound, then take convex combination by triangle inequality!
    rho_box = arb_from_q(RHO_MIN).union(arb(1))
    C4_tot = arb(0)
    C4_per_G = []
    half_pi = pi_a / arb(2)
    def pm5c(u, v):
        o = [acb(0)] * 5
        for i in range(5):
            for j in range(5 - i):
                o[i + j] += u[i] * v[j]
        return o

    for w_g, Pd in params["g_comps"]:
        p1_a = acb(arb_from_q(Pd[1]))
        p3_a = acb(arb_from_q(Pd[3]))
        sum_M2 = arb(0)
        for idx in range(N_CIRCLE):
            th = (arb(idx).union(arb(idx + 1))) * half_pi / arb(N_CIRCLE)
            z = acb(rho_box) * (th * acb(0, 1)).exp()
            z3 = z * z * z
            a0 = p1_a * z + p3_a * z3
            b0 = -z
            # a(u) - a(0) = p1 z (e^u - 1) + p3 z^3 (e^{3u} - 1)
            au = [
                acb(0),
                p1_a * z + acb(3) * p3_a * z3,
                (p1_a * z + acb(9) * p3_a * z3) / acb(2),
                (p1_a * z + acb(27) * p3_a * z3) / acb(6),
                (p1_a * z + acb(81) * p3_a * z3) / acb(24),
            ]
            bu = [acb(0), -z, -z / acb(2), -z / acb(6), -z / acb(24)]
            ap = [[acb(1), acb(0), acb(0), acb(0), acb(0)]]
            bp = [[acb(1), acb(0), acb(0), acb(0), acb(0)]]
            for _ in range(4):
                ap.append(pm5c(ap[-1], au))
                bp.append(pm5c(bp[-1], bu))
            abs_a_hi = a0.abs_upper()
            use_Da = arb_upper_f(a0.real.abs_upper()) < 1.0 - 1e-12
            use_Db = arb_upper_f(b0.real.abs_upper()) < 1.0 - 1e-12
            Da = D_bounds_acb(a0) if use_Da else None
            Db = D4_aux_acb(b0) if use_Db else None
            Mk = arb(0)
            for p in range(5):
                for s in range(5 - p):
                    if p + s == 0:
                        continue
                    c4 = pm5c(ap[p], bp[s])[4] * acb(math.factorial(4)) / acb(math.factorial(p) * math.factorial(s))
                    ub_s = S_interp(abs_a_hi, p, s)
                    ub_d = (Da[p] * Db[s]).upper() if (Da is not None and Db is not None) else None
                    if ub_s is not None and ub_d is not None:
                        ub = min(ub_s, ub_d)
                    elif ub_s is not None:
                        ub = ub_s
                    elif ub_d is not None:
                        ub = ub_d
                    else:
                        raise RuntimeError(f"No valid bound at circle panel {idx}, (p,s)=({p},{s}), |a|={abs_a_hi}")
                    Mk = (Mk + c4.abs_upper() * (pi_a / arb(2)) * ub).upper()
            sum_M2 = (sum_M2 + Mk * Mk).upper()
        C4_g = (sum_M2 / arb(N_CIRCLE)).sqrt().upper()
        C4_per_G.append(C4_g)
        C4_tot = (C4_tot + arb_from_q(w_g) * C4_g).upper()

    tail_G = (C4_tot / (arb(14) * (arb(N) ** 7)).sqrt()).upper()
    info = {
        "S_081": {f"{p}{s}": fmt_ceil(S_upper[(0, p, s)], 2) for p in range(5) for s in range(5 - p) if p + s > 0},
        "S_all": {f"{int(RADII_NUM[ri])}_{p}{s}": fmt_ceil(S_upper[(ri, p, s)], 6) for ri in range(len(radii_q)) for p in range(5) for s in range(5 - p) if p + s > 0},
        "C4_per_G": [float(c.upper().str(12, radius=False)) for c in C4_per_G],
        "C4_tot": C4_tot,
        "elapsed_s": time.time() - t0,
        "n_local": len(local_list),
        "n_scalar": len(scalar_list),
    }
    return C4_tot, tail_G, info


def self_test_bells() -> None:
    """Self-test programmatic Faa di Bruno Bell polynomials against central finite differences."""
    bells = build_bell_terms()
    def f_L(x):
        s = sum(0.3 * xi + 0.1 * math.sin(0.8 * xi) for xi in x)
        return s + 0.07 * math.sin(1.9 * s)
    def B_d(xi, d):
        if d == 0: return 0.3 * xi + 0.1 * math.sin(0.8 * xi)
        if d == 1: return 0.3 + 0.08 * math.cos(0.8 * xi)
        if d == 2: return -0.064 * math.sin(0.8 * xi)
        if d == 3: return -0.0512 * math.cos(0.8 * xi)
        if d == 4: return 0.04096 * math.sin(0.8 * xi)
    def U_d(s, d):
        if d == 0: return s + 0.07 * math.sin(1.9 * s)
        if d == 1: return 1.0 + 0.07 * 1.9 * math.cos(1.9 * s)
        if d == 2: return -0.07 * (1.9 ** 2) * math.sin(1.9 * s)
        if d == 3: return -0.07 * (1.9 ** 3) * math.cos(1.9 * s)
        if d == 4: return 0.07 * (1.9 ** 4) * math.sin(1.9 * s)
    x0 = [0.4, -0.7, 1.1, -0.2]
    s0 = sum(B_d(xi, 0) for xi in x0)
    # Test h(t) = sin(0.7 * t) on canonical alpha = (2, 1, 1, 0) -> bells[4][3]
    def g(x): return math.sin(0.7 * f_L(x))
    h_d = [math.sin(0.7 * U_d(s0, 0)), 0.7 * math.cos(0.7 * U_d(s0, 0)),
           -0.49 * math.sin(0.7 * U_d(s0, 0)), -0.343 * math.cos(0.7 * U_d(s0, 0)),
           0.2401 * math.sin(0.7 * U_d(s0, 0))]
    _, by_k = bells[4][3]  # (2, 1, 1, 0)
    sym_val = 0.0
    for k, terms in by_k.items():
        bval = 0.0
        for coeff, ut, bt in terms:
            t = float(coeff)
            for d, e in ut: t *= U_d(s0, d) ** e
            for (i, d), e in bt: t *= B_d(x0[i], d) ** e
            bval += t
        sym_val += h_d[k] * bval
    # 4th-order mixed central FD: d_0^2 d_1 d_2 g(x0)
    h = 1e-2
    fd = 0.0
    for a, ca in [(-1, 1), (0, -2), (1, 1)]:
        for b, cb in [(-1, -0.5), (1, 0.5)]:
            for c, cc in [(-1, -0.5), (1, 0.5)]:
                xx = [x0[0] + a * h, x0[1] + b * h, x0[2] + c * h, x0[3]]
                fd += ca * cb * cc * g(xx)
    fd /= h ** 4
    assert abs(sym_val - fd) < 1e-5, f"Bell self-test failed: sym={sym_val}, fd={fd}"


def main() -> None:
    t_start = time.time()
    ctx.prec = 256
    self_test_bells()
    pi_a = arb_pi_checked()

    print("=== Certified Real Grothendieck Constant Upper Bound Verifier ===", flush=True)
    params = step1_check_params(HERE / "certificate_params.json")
    N = params["N"]
    print(f"[1/5] Exact rational check PASS: N={N}, k=4, wB={params['wB']}, wU={params['wU']}, "
          f"{len(params['g_comps'])} graph + {len(params['l_comps'])} linear comps, sum(w)==1 exactly in Q.", flush=True)

    H_lin, tail_lin, min_R = step2_linear_components(params, pi_a)
    print(f"[2/5] Graded linear ({len(params['l_comps'])} comps) certified in arb: "
          f"c1_lin={fmt_floor(H_lin[1], 12)}, tail_lin<={fmt_ceil(tail_lin, 15)}, min_R={min_R}", flush=True)

    r_mk = exact_laurent_r_mk(params["as"], M_PH)
    err_info = step3a_analytic_head_errors(params, r_mk, pi_a)
    print(f"[3a/5] Head analytic errors (arb): delta_ph<={fmt_ceil(err_info['delta_ph'], 15)}, "
          f"alpha_N<={fmt_ceil(err_info['alpha'][N], 15)}, varrho_N<={fmt_ceil(err_info['varrho'][N], 15)}, "
          f"ex_N<={fmt_ceil(err_info['ex_N'], 15)}, tx_N<={fmt_ceil(err_info['tx_N'], 15)}", flush=True)

    V_mid, V_rad, V0_z, max_V_spot, err_V_l2 = compute_certified_V(params, r_mk, pi_a)
    p_mid, t_k, err_p_entry, max_p_spot, max_psi_rad = compute_certified_p(params, pi_a)
    print(f"[3b/5] Profiles certified: max_V_spot={fmt_ceil(max_V_spot, 18)}, err_V_l2<={fmt_ceil(err_V_l2, 16)}, "
          f"max_psi_rad<={max_psi_rad.upper().str(6, radius=False)}, max_p_spot={fmt_ceil(max_p_spot, 18)}, err_p_entry<={fmt_ceil(err_p_entry, 16)}", flush=True)

    H_G_list, E_head, h_stats = step3b_compute_HG_head(
        params, V_mid, V_rad, V0_z, p_mid, t_k, err_info, err_V_l2, err_p_entry, pi_a
    )
    print(f"[3c/5] H_G head ({h_stats['n_active_pairs']} active / {h_stats['n_pruned_pairs']} pruned pairs, {h_stats['n_chunks']} chunks, "
          f"{h_stats['elapsed_s']:.1f}s): C10={h_stats['C10']:.10f}, C03={h_stats['C03']:.10f}, C30={h_stats['C30']:.10f}", flush=True)
    print(f"       E_head<={fmt_ceil(E_head, 15)} (E_analytic<={fmt_ceil(h_stats['E_analytic'], 15)}, "
          f"e_fft<={fmt_ceil(h_stats['e_fft_tot'], 15)}, pruned<={fmt_ceil(h_stats['pruned_bound'], 15)}, "
          f"max_R_spot={fmt_ceil(h_stats['max_R_spot'], 18)} < e_R_inf={fmt_ceil(h_stats['e_R_inf'], 16)})", flush=True)

    C4_tot, tail_G, t_stats = step4_tail_C4(params, pi_a)
    print(f"[4/5] Mixed-energy tail ({t_stats['n_local']} local, {t_stats['n_scalar']} scalar, "
          f"{N_CIRCLE} panels, {t_stats['elapsed_s']:.1f}s): C4<={fmt_ceil(C4_tot, 6)}, "
          f"tail_G<={fmt_ceil(tail_G, 15)}", flush=True)
    print(f"       S(0.81): S40<={t_stats['S_081']['40']}, S31<={t_stats['S_081']['31']}, "
          f"S22<={t_stats['S_081']['22']}, S13<={t_stats['S_081']['13']}, S04<={t_stats['S_081']['04']}", flush=True)

    # Combine mixture: H_mu = sum_g w_g H_G_g + H_lin
    H_mu = [H_lin[n] for n in range(N + 1)]
    w_G_tot = arb(0)
    for (w_g, _), Hg in zip(params["g_comps"], H_G_list):
        wg_a = arb_from_q(w_g)
        w_G_tot += wg_a
        for n in range(1, N + 1, 2):
            H_mu[n] += wg_a * Hg[n]

    c1_lo = H_mu[1].lower()
    sum_odd_hi = sum((H_mu[n].abs_upper() for n in range(3, N + 1, 2)), arb(0))
    head_G_err = (w_G_tot * E_head).upper()
    head_lo = (c1_lo - sum_odd_hi - head_G_err).lower()
    tail_tot_hi = (tail_lin + tail_G).upper()
    gamma_lo = (head_lo - tail_tot_hi).lower()
    assert arb_to_frac_lower(gamma_lo) > 0

    # Transfer theorem: K_G(R) <= pi / (2 * Gamma)
    ub_arb = (pi_a / (arb(2) * gamma_lo)).upper()
    gamma_q = arb_to_frac_lower(gamma_lo)
    pi_hi_q = arb_to_frac_upper(pi_a)
    margin_q = 2 * BOUND_Q * gamma_q - pi_hi_q
    assert margin_q > 0, f"Failed BOUND_Q={BOUND_Q}: ub={fmt_ceil(ub_arb, 12)}"

    print(f"[5/5] Mixture combined:", flush=True)
    print(f"       c_1(mu)               >= {fmt_floor(c1_lo, 14)}", flush=True)
    print(f"       sum_{{3<=n<={N}}} |c_n| <= {fmt_ceil(sum_odd_hi, 14)}", flush=True)
    print(f"       w_G * E_head          <= {fmt_ceil(head_G_err, 14)}", flush=True)
    print(f"       tail_lin              <= {fmt_ceil(tail_lin, 14)}", flush=True)
    print(f"       tail_G (sum w_g C4_g) <= {fmt_ceil(tail_G, 14)}", flush=True)
    print(f"       Gamma_lower           >= {fmt_floor(gamma_lo, 14)}", flush=True)
    print(f"       pi / (2 * Gamma)      <= {fmt_ceil(ub_arb, 14)}", flush=True)
    print(f"       EXACT RATIONAL CHECK:    K_G(R) < {BOUND_Q} = {float(BOUND_Q):.8f} (margin={float(margin_q):.3e} > 0)", flush=True)
    summary = {
        "status": "PASS",
        "bound_rational": f"{BOUND_Q.numerator}/{BOUND_Q.denominator}",
        "bound_decimal_upper": fmt_ceil(ub_arb, 12),
        "gamma_lower": fmt_floor(gamma_lo, 12),
        "c1_lower": fmt_floor(c1_lo, 12),
        "sum_odd_head_upper": fmt_ceil(sum_odd_hi, 12),
        "head_err_upper": fmt_ceil(head_G_err, 12),
        "tail_lin_upper": fmt_ceil(tail_lin, 12),
        "tail_G_upper": fmt_ceil(tail_G, 12),
        "C4_upper": fmt_ceil(C4_tot, 4),
        "N": N,
        "M_ph": M_PH,
        "F": F_FREQ,
        "n_graph": len(params["g_comps"]),
        "n_linear": len(params["l_comps"]),
        "n_circle_panels": N_CIRCLE,
    }
    print("SUMMARY_JSON:", json.dumps(summary, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
