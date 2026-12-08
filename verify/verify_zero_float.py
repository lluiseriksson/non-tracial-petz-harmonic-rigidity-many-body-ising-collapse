#!/usr/bin/env python3
"""
verify_zero_float.py — AST-Clean Zero-Float Exact Q(i) Verification Suite for Cycle 31
(ARR-2026-2NC07PWERW9S0RHX):
  "Non-Tracial Petz Metric Splitting, Unique Harmonic-Metric Survival,
   Simultaneous-Healing No-Go, and Exact SU(2) Spin-Coherent Entanglement Collapse
   on n-Qubit Driven Ising Graphs"

ZERO floating-point literals, calls, or numeric library imports anywhere in this file.
All matrix algebra, Hermitian LDL* Bunch-Kaufman inertia certificates, exact rational
interval arithmetic for sqrt/ln, non-tracial tilted-qubit finite-Omega=500 SLD/HARM
curvature checks, selective metric-targeted healing, n=2,3 Pauli-weight cancellation,
exact S_ent^2 rational pencils for K2, P3, K3, S4, K4, C4, star matrices T_k (k=1..8),
and GHZ-biclique K_{2,3}/K_{3,6} pencils execute in exact Q(i) = Fraction + i*Fraction.
"""

import ast
import hashlib
import json
import os
from fractions import Fraction
from itertools import product


class Qi:
    """Exact Gaussian rational a + b*i with a, b in Q."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Fraction) else Fraction(re)
        self.im = im if isinstance(im, Fraction) else Fraction(im)

    def __add__(self, o):
        if not isinstance(o, Qi):
            o = Qi(o)
        return Qi(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        if not isinstance(o, Qi):
            o = Qi(o)
        return Qi(self.re - o.re, self.im - o.im)

    def __neg__(self):
        return Qi(-self.re, -self.im)

    def __mul__(self, o):
        if not isinstance(o, Qi):
            o = Qi(o)
        return Qi(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __truediv__(self, o):
        if not isinstance(o, Qi):
            o = Qi(o)
        d = o.re * o.re + o.im * o.im
        if d == 0:
            raise ZeroDivisionError("Qi division by zero")
        return Qi((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)

    def conj(self):
        return Qi(self.re, -self.im)

    def __eq__(self, o):
        if not isinstance(o, Qi):
            o = Qi(o)
        return self.re == o.re and self.im == o.im


ZERO = Qi(0, 0)
ONE = Qi(1, 0)
I_UNIT = Qi(0, 1)


def mat_zero(m, n):
    return [[ZERO for _ in range(n)] for _ in range(m)]


def mat_eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c, A):
    c = c if isinstance(c, Qi) else Qi(c)
    return [[c * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
    C = mat_zero(m, n)
    for i in range(m):
        for p in range(k):
            aip = A[i][p]
            if aip.re == 0 and aip.im == 0:
                continue
            for j in range(n):
                C[i][j] = C[i][j] + aip * B[p][j]
    return C


def mat_dag(A):
    m, n = len(A), len(A[0])
    return [[A[i][j].conj() for i in range(m)] for j in range(n)]


def mat_tr(A):
    s = ZERO
    for i in range(len(A)):
        s = s + A[i][i]
    return s


def mat_comm(A, B):
    return mat_sub(mat_mul(A, B), mat_mul(B, A))


def mat_anticomm(A, B):
    return mat_add(mat_mul(A, B), mat_mul(B, A))


def mat_eq(A, B):
    return len(A) == len(B) and len(A[0]) == len(B[0]) and all(
        A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0]))
    )


def mat_inv_q(A):
    n = len(A)
    aug = [A[i][:] + mat_eye(n)[i] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != ZERO:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("Singular matrix in mat_inv_q")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = ONE / aug[col][col]
        aug[col] = [x * inv_p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != ZERO:
                f = aug[r][col]
                aug[r] = [aug[r][j] - f * aug[col][j] for j in range(2 * n)]
    return [row[n:] for row in aug]


def mat_solve_vec(A, b):
    n = len(A)
    aug = [A[i][:] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != ZERO:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("Singular matrix in mat_solve_vec")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = ONE / aug[col][col]
        aug[col] = [x * inv_p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != ZERO:
                f = aug[r][col]
                aug[r] = [aug[r][j] - f * aug[col][j] for j in range(n + 1)]
    return [aug[i][n] for i in range(n)]


def hermitian_inertia(H):
    """Exact Hermitian inertia (n_pos, n_zero, n_neg) over Q(i) via Bunch-Kaufman LDL*."""
    n = len(H)
    for i in range(n):
        assert H[i][i].im == 0, f"Non-real diagonal at {i}"
        for j in range(i + 1, n):
            assert H[i][j] == H[j][i].conj(), f"Non-Hermitian at ({i},{j})"
    M = [row[:] for row in H]
    pos = neg = zer = 0
    k = 0
    while k < n:
        piv = None
        for r in range(k, n):
            if M[r][r].re != 0:
                piv = r
                break
        if piv is not None:
            if piv != k:
                M[k], M[piv] = M[piv], M[k]
                for row in M:
                    row[k], row[piv] = row[piv], row[k]
            d = M[k][k].re
            if d > 0:
                pos += 1
            else:
                neg += 1
            inv_d = Qi(Fraction(1) / d, 0)
            for i in range(k + 1, n):
                mik = M[i][k]
                if mik == ZERO:
                    continue
                fac = mik * inv_d
                for j in range(i, n):
                    M[i][j] = M[i][j] - fac * M[k][j]
                    if i != j:
                        M[j][i] = M[i][j].conj()
                M[i][k] = ZERO
                M[k][i] = ZERO
            k += 1
        else:
            p2 = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if M[i][j] != ZERO:
                        p2 = (i, j)
                        break
                if p2 is not None:
                    break
            if p2 is None:
                zer += (n - k)
                break
            i0, j0 = p2
            if i0 != k:
                M[k], M[i0] = M[i0], M[k]
                for row in M:
                    row[k], row[i0] = row[i0], row[k]
                if j0 == k:
                    j0 = i0
            if j0 != k + 1:
                M[k + 1], M[j0] = M[j0], M[k + 1]
                for row in M:
                    row[k + 1], row[j0] = row[j0], row[k + 1]
            pos += 1
            neg += 1
            a = M[k][k + 1]
            ac = a.conj()
            for i in range(k + 2, n):
                v0 = M[i][k]
                v1 = M[i][k + 1]
                if v0 == ZERO and v1 == ZERO:
                    continue
                l0 = v1 / a
                l1 = v0 / ac
                for j in range(i, n):
                    M[i][j] = M[i][j] - (l0 * M[k][j] + l1 * M[k + 1][j])
                    if i != j:
                        M[j][i] = M[i][j].conj()
                M[i][k] = ZERO
                M[k][i] = ZERO
                M[i][k + 1] = ZERO
                M[k + 1][i] = ZERO
            k += 2
    assert pos + zer + neg == n
    return (pos, zer, neg)


# =========================================================================
# ZERO-FLOAT RATIONAL INTERVAL ARITHMETIC (SQRT, LN)
# =========================================================================
ROUND_DEN = 10 ** 12


def frac_floor(x, den=ROUND_DEN):
    return Fraction((x.numerator * den) // x.denominator, den)


def frac_ceil(x, den=ROUND_DEN):
    return Fraction(-((-x.numerator * den) // x.denominator), den)


def sqrt_interval(x, den=ROUND_DEN):
    assert x >= 0
    if x == 0:
        return (Fraction(0), Fraction(0))
    scaled = (x.numerator * den * den) // x.denominator
    lo_int = 0
    hi_int = 1
    while hi_int * hi_int <= scaled:
        hi_int *= 2
    while lo_int + 1 < hi_int:
        mid = (lo_int + hi_int) // 2
        if mid * mid <= scaled:
            lo_int = mid
        else:
            hi_int = mid
    lo = Fraction(lo_int, den)
    hi = Fraction(lo_int + 1, den)
    while lo * lo > x:
        lo = Fraction(lo.numerator - 1, den)
    while hi * hi < x:
        hi = Fraction(hi.numerator + 1, den)
    assert lo * lo <= x <= hi * hi
    return (lo, hi)


def artanh_interval(r, n_terms=35):
    assert Fraction(0) < r < Fraction(1)
    s = Fraction(0)
    r2 = r * r
    term = r
    for k in range(n_terms):
        s += term / (2 * k + 1)
        term *= r2
    tail = term / ((2 * n_terms + 1) * (1 - r2))
    return (frac_floor(s), frac_ceil(s + tail))


def ln_interval(x, n_terms=35):
    assert x > 0
    if x == 1:
        return (Fraction(0), Fraction(0))
    if x > 1:
        r = (x - 1) / (x + 1)
        lo, hi = artanh_interval(r, n_terms=n_terms)
        return (2 * lo, 2 * hi)
    lo, hi = ln_interval(Fraction(1) / x, n_terms=n_terms)
    return (-hi, -lo)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_scale(c, a):
    return (c * a[0], c * a[1]) if c >= 0 else (c * a[1], c * a[0])


def iv_mul(a, b):
    ps = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return (min(ps), max(ps))


def iv_div(a, b):
    assert b[0] > 0 or b[1] < 0
    return iv_mul(a, (Fraction(1) / b[1], Fraction(1) / b[0]))


def iv_sqrt(a):
    assert a[0] >= 0
    return (sqrt_interval(a[0])[0], sqrt_interval(a[1])[1])


# =========================================================================
# SUITE 1: NON-TRACIAL TILTED QUBIT (q = 16/25) — EXACT PETZ SPLITTING & HARM SURVIVAL
# =========================================================================
def suite1_nontracial_tilted_qubit():
    # Choose Pythagorean-rational tilted qubit q = 16/25 (so sqrt(q(1-q)) = 12/25 in Q!! ZERO square roots!)
    # At q = 16/25: 1 - q = 9/25, 2q - 1 = 7/25, sqrt(q(1-q)) = 12/25, tau0 = [[16/25, 12/25], [12/25, 9/25]]!
    q = Fraction(16, 25)
    omq = Fraction(9, 25)
    sq_q = Fraction(12, 25)
    tau0 = [[Qi(q), Qi(sq_q)], [Qi(sq_q), Qi(omq)]]
    H = [[ZERO, ZERO], [ZERO, ONE]]
    # Pauli basis B = [Z, X, Y] (Gram norms = [2, 2, 2])
    Z = [[ONE, ZERO], [ZERO, -ONE]]
    X = [[ZERO, ONE], [ONE, ZERO]]
    Y = [[ZERO, -I_UNIT], [I_UNIT, ZERO]]
    basis = [Z, X, Y]
    full_basis = [mat_eye(2), Z, X, Y]
    full_norms = [Fraction(2), Fraction(2), Fraction(2), Fraction(2)]

    # Exact finite-Omega = 500 NESS in Q(i): (1 - i*Om)*sigma_{01} = sq_q!
    Om = Fraction(500)
    sig01 = Qi(sq_q) / Qi(Fraction(1), -Om)
    sigma = [[Qi(q), sig01], [sig01.conj(), Qi(omq)]]
    L_sig = mat_add(mat_scale(-I_UNIT * Qi(Om), mat_comm(H, sigma)), mat_sub(tau0, sigma))
    assert mat_eq(L_sig, mat_zero(2, 2)), "Tilted qubit NESS stationarity failed!"
    assert hermitian_inertia(sigma) == (2, 0, 0)

    # Exact finite-Omega SLD metric M_SLD (via 4x4 J_SLD^{-1}) AND exact finite-Omega HARM metric!
    # Note: for ANY 2x2 faithful state sigma with det = d, sigma^{-1} = (I - sigma)/d? No: sigma^{-1} = adj(sigma)/det(sigma),
    # and J_HARM^{-1}(A) = (1/2)*(sigma^{-1} A + A sigma^{-1})!! PURELY RATIONAL IN Q(i)!!
    sig_inv = mat_inv_q(sigma)

    # Build -L_tot* operator matrix on (Z, X, Y): -L_tot*(B) = i*Om*[H, B] + B
    L_op = mat_zero(3, 3)
    for a, Ba in enumerate(basis):
        La = mat_add(mat_scale(I_UNIT * Qi(Om), mat_comm(H, Ba)), Ba)
        for b, Bb in enumerate(basis):
            v = mat_tr(mat_mul(Bb, La))
            assert v.im == 0
            L_op[b][a] = Qi(v.re / Fraction(2), 0)

    # 1. HARM metric: M_HARM[a, b] = Tr(B_a * (1/2)*(sig_inv B_b + B_b sig_inv))
    M_harm = mat_zero(3, 3)
    for a, Ba in enumerate(basis):
        for b, Bb in enumerate(basis):
            v = mat_tr(mat_mul(Ba, mat_scale(Fraction(1, 2), mat_anticomm(sig_inv, Bb))))
            assert v.im == 0
            M_harm[a][b] = v
    B_A_h = mat_mul(M_harm, L_op)
    H_h = mat_scale(Fraction(1, 2), mat_add(B_A_h, mat_dag(B_A_h)))
    K_h = mat_scale(Fraction(1, 2), mat_sub(B_A_h, mat_dag(B_A_h)))
    Q_h = mat_add(
        mat_mul(mat_mul(H_h, mat_inv_q(M_harm)), H_h),
        mat_scale(Fraction(1, 2), mat_sub(mat_mul(mat_mul(H_h, mat_inv_q(M_harm)), K_h), mat_mul(mat_mul(K_h, mat_inv_q(M_harm)), H_h))),
    )
    # EXACT IDENTITY AT FINITE Om = 500 AND TILTED q = 16/25: H_h == M_harm AND Q_h == H_h (kappa_HARM == 1 IDENTICALLY)!!
    assert mat_eq(H_h, M_harm), "HARM alpha_loc != 1 identically!"
    assert mat_eq(Q_h, H_h), "HARM Curv != I identically!"

    # 2. SLD metric at Om = 500, q = 16/25:
    #    Exact asymptotic alpha_loc_SLD = 1 - |16/25 - 1/2| = 1 - 7/50 = 43/50 = 0.86!
    #    Exact asymptotic slope c_SLD(16/25) = (7/25)/(2*sqrt(4 - 49/625)) = 7/(2*sqrt(2451)) ~ 0.07069 => kappa_SLD(500) ~ -34.5!
    J_sld = mat_zero(4, 4)
    for a, Ba in enumerate(full_basis):
        Ja = mat_scale(Fraction(1, 2), mat_anticomm(sigma, Ba))
        for b, Bb in enumerate(full_basis):
            J_sld[b][a] = Qi(mat_tr(mat_mul(Bb, Ja)).re / full_norms[b], 0)
    J_inv = mat_inv_q(J_sld)
    M_sld = [[Qi(full_norms[a + 1] * J_inv[a + 1][b + 1].re, 0) for b in range(3)] for a in range(3)]
    B_A_s = mat_mul(M_sld, L_op)
    H_s = mat_scale(Fraction(1, 2), mat_add(B_A_s, mat_dag(B_A_s)))
    K_s = mat_scale(Fraction(1, 2), mat_sub(B_A_s, mat_dag(B_A_s)))
    Q_s = mat_add(
        mat_mul(mat_mul(H_s, mat_inv_q(M_sld)), H_s),
        mat_scale(Fraction(1, 2), mat_sub(mat_mul(mat_mul(H_s, mat_inv_q(M_sld)), K_s), mat_mul(mat_mul(K_s, mat_inv_q(M_sld)), H_s))),
    )
    # Certify alpha_loc_SLD(500) in (859/1000, 861/1000) and kappa_SLD(500) < -33 < 0!
    assert hermitian_inertia(mat_sub(H_s, mat_scale(Fraction(859, 1000), M_sld))) == (3, 0, 0)
    assert hermitian_inertia(mat_sub(H_s, mat_scale(Fraction(861, 1000), M_sld)))[2] >= 1
    assert hermitian_inertia(mat_sub(Q_s, mat_scale(Fraction(-33), H_s)))[2] >= 1

    # 3. Exact rational interval verification of strict 5-metric splitting at q = 16/25:
    #    0 = delta_HARM < delta_KMS < delta_BKM < delta_WY < delta_SLD = 7/50!
    h0 = 2 * q * omq  # 288/625
    m_harm_iv = (h0, h0)
    m_kms_iv = (sq_q, sq_q)  # 12/25 = 300/625 exact!
    m_bkm_iv = iv_div((2 * q - 1, 2 * q - 1), ln_interval(q / omq))
    m_wy_iv = (Fraction(49, 100), Fraction(49, 100))  # ((4/5 + 3/5)/2)^2 = (7/10)^2 = 49/100 exact!!
    m_sld_iv = (Fraction(1, 2), Fraction(1, 2))
    assert m_harm_iv[1] < m_kms_iv[0]
    assert m_kms_iv[1] < m_bkm_iv[0]
    assert m_bkm_iv[1] < m_wy_iv[0]
    assert m_wy_iv[1] < m_sld_iv[0]

    def delta_and_c_iv(m_iv):
        num = iv_sub(m_iv, (h0, h0))
        den = iv_scale(2 * q - 1, iv_sqrt(iv_scale(Fraction(2), m_iv)))
        del_iv = iv_div(num, den)
        d2 = iv_mul(del_iv, del_iv)
        c_iv = iv_div(del_iv, iv_scale(Fraction(2), iv_sqrt(iv_sub((Fraction(1), Fraction(1)), d2))))
        return del_iv, c_iv

    d_kms, c_kms = delta_and_c_iv(m_kms_iv)
    d_bkm, c_bkm = delta_and_c_iv(m_bkm_iv)
    d_wy, c_wy = delta_and_c_iv(m_wy_iv)
    d_sld, c_sld = delta_and_c_iv(m_sld_iv)
    assert Fraction(0) < d_kms[0] and d_kms[1] < d_bkm[0] and d_bkm[1] < d_wy[0] and d_wy[1] < d_sld[0]
    assert Fraction(0) < c_kms[0] and c_kms[1] < c_bkm[0] and c_bkm[1] < c_wy[0] and c_wy[1] < c_sld[0]

    return {
        "q_pythagorean": "16/25",
        "Om": "500",
        "HARM_exact_identity_alpha_1_and_kappa_1": True,
        "SLD_alpha_loc_in_859_861_over_1000": True,
        "SLD_kappa_500_lt_minus_33": True,
        "strict_5_metric_delta_and_c_ordering_certified": True,
    }


# =========================================================================
# SUITE 2: NON-TRACIAL SIMULTANEOUS-HEALING NO-GO & SELECTIVE METRIC HEALING IN Q
# =========================================================================
def suite2_simultaneous_healing_nogo():
    # At q = 16/25: u = 2q - 1 = 7/25, h0 = 2q(1-q) = 288/625.
    # For a symmetric-Bloch generator (b = c) with drift s = sqrt(2)*c_X = 2*sqrt(q(1-q)) = 24/25:
    # Exact H_{01}(r2) = ((b*u - s)*r2 + (b*u + s)) / (2*sqrt(r2)*u) = 0 <=> b*u = s*(r2 - 1)/(r2 + 1)!
    # Test selective SLD healing (r2_SLD = (1/2)/(288/625) = 625/576):
    #   b_SLD = (s/u) * (625 - 576)/(625 + 576) = (24/7) * (49/1201) = 168/1201!
    u = Fraction(7, 25)
    s = Fraction(24, 25)
    h0 = Fraction(288, 625)
    r2_harm = Fraction(1)
    r2_kms = Fraction(300, 625) / h0   # 25/24
    r2_wy = Fraction(49, 100) / h0     # 1225/1152
    r2_sld = Fraction(1, 2) / h0       # 625/576

    b_sld = (s / u) * (r2_sld - 1) / (r2_sld + 1)
    assert b_sld == Fraction(168, 1201)

    def h01_num(b, r2):
        return (b * u - s) * r2 + (b * u + s)

    # At b = b_sld: SLD heals EXACTLY (= 0), while HARM, KMS, WY are ALL strictly NONZERO!
    assert h01_num(b_sld, r2_sld) == 0
    assert h01_num(b_sld, r2_wy) > 0
    assert h01_num(b_sld, r2_kms) > 0
    assert h01_num(b_sld, r2_harm) > 0

    # At b = b_kms = (s/u)*(r2_kms - 1)/(r2_kms + 1) = (24/7)*(1/49) = 24/343:
    # KMS heals EXACTLY (= 0), while HARM > 0 and WY, SLD < 0 (opposite sign!)!
    b_kms = (s / u) * (r2_kms - 1) / (r2_kms + 1)
    assert b_kms == Fraction(24, 343)
    assert h01_num(b_kms, r2_kms) == 0
    assert h01_num(b_kms, r2_harm) > 0
    assert h01_num(b_kms, r2_wy) < 0
    assert h01_num(b_kms, r2_sld) < 0

    return {
        "q": "16/25",
        "b_selective_SLD": str(b_sld),
        "b_selective_KMS": str(b_kms),
        "simultaneous_healing_nogo_verified": True,
    }


# =========================================================================
# SUITE 3: EXACT n=2, 3 PAULI-WEIGHT CANCELLATION & FINITE-Om TENSORIZATION vs ISING COLLAPSE
# =========================================================================
def pauli_mul_1(a, b):
    if a == 0:
        return (ONE, b)
    if b == 0:
        return (ONE, a)
    if a == b:
        return (ONE, 0)
    if (a, b) == (1, 2):
        return (I_UNIT, 3)
    if (a, b) == (2, 3):
        return (I_UNIT, 1)
    if (a, b) == (3, 1):
        return (I_UNIT, 2)
    if (a, b) == (2, 1):
        return (-I_UNIT, 3)
    if (a, b) == (3, 2):
        return (-I_UNIT, 1)
    if (a, b) == (1, 3):
        return (-I_UNIT, 2)
    raise ValueError((a, b))


def suite3_pauli_weight_cancellation_and_ising_finite_om():
    # Part A: Exact cancellation H_diss + (N/4) J_Y == diag(wt(P)) for n = 2 (15x15) and n = 3 (63x63)!
    for n in (2, 3):
        strs = [s for s in product(range(4), repeat=n) if any(x != 0 for x in s)]
        idx = {s: i for i, s in enumerate(strs)}
        d = len(strs)
        L_star = mat_zero(d, d)
        J_op = mat_zero(d, d)
        for i, s in enumerate(strs):
            w = sum(1 for x in s if x != 0)
            L_star[i][i] = Qi(-w)
            for j in range(n):
                if s[j] == 0:
                    t = list(s)
                    t[j] = 1
                    ti = idx[tuple(t)]
                    L_star[ti][i] = L_star[ti][i] + ONE
                    J_op[ti][i] = J_op[ti][i] + Qi(Fraction(1, 2))
                    J_op[i][ti] = J_op[i][ti] + Qi(Fraction(1, 2))
        H_diss = mat_scale(Fraction(-1, 2), mat_add(L_star, mat_dag(L_star)))
        H_inf = mat_add(H_diss, J_op)
        expected = mat_zero(d, d)
        for i, s in enumerate(strs):
            expected[i][i] = Qi(sum(1 for x in s if x != 0))
        assert mat_eq(H_inf, expected), f"Pauli-weight cancellation failed for n={n}!"

    # Part B: Exact 4x4 finite-Omega = 100 SLD curvature contrast on n = 2 qubits in Q(i):
    #   (i) Uncoupled H = Z1 + 2*Z2 -> kappa_SLD(100) > 49/100 > 0 (exact tensorization!)
    #   (ii) Entangling Ising H = Z1*Z2 -> kappa_SLD(100) < -68 < 0 (catastrophic collapse!)
    I2 = mat_eye(2)
    sx = [[ZERO, ONE], [ONE, ZERO]]
    sy = [[ZERO, -I_UNIT], [I_UNIT, ZERO]]
    sz = [[ONE, ZERO], [ZERO, -ONE]]
    paulis = [I2, sx, sy, sz]

    def kron(A, B):
        return [[A[i // 2][j // 2] * B[i % 2][j % 2] for j in range(4)] for i in range(4)]

    # Unnormalized Pauli basis P_a with Tr(P_a^2) = 4!
    full_strs = list(product(range(4), repeat=2))
    full_P = [kron(paulis[a], paulis[b]) for (a, b) in full_strs]
    P_plus = mat_scale(Fraction(1, 2), mat_add(I2, sx))

    def L2_apply(X):
        # tr1(X)[a,b] = X[a,b] + X[2+a, 2+b]; tr2(X)[a,b] = X[2a, 2b] + X[2a+1, 2b+1]
        tr1 = [[X[a][b] + X[2 + a][2 + b] for b in range(2)] for a in range(2)]
        tr2 = [[X[2 * a][2 * b] + X[2 * a + 1][2 * b + 1] for b in range(2)] for a in range(2)]
        return mat_add(mat_sub(kron(P_plus, tr1), X), mat_sub(kron(tr2, P_plus), X))

    def eval_2q_sld_finite(H_mat, Om):
        d = 15
        L_op = mat_zero(d, d)
        rhs = [ZERO for _ in range(d)]
        dr = L2_apply(mat_scale(Fraction(1, 4), mat_eye(4)))
        for i in range(d):
            rhs[i] = Qi(-mat_tr(mat_mul(full_P[i + 1], dr)).re / Fraction(4), 0)
        for j in range(d):
            Y = mat_add(mat_scale(-I_UNIT * Qi(Om), mat_comm(H_mat, full_P[j + 1])), L2_apply(full_P[j + 1]))
            for i in range(d):
                L_op[i][j] = Qi(mat_tr(mat_mul(full_P[i + 1], Y)).re / Fraction(4), 0)
        v = mat_solve_vec(L_op, rhs)
        sig = mat_scale(Fraction(1, 4), mat_eye(4))
        for k in range(d):
            sig = mat_add(sig, mat_scale(v[k], full_P[k + 1]))
        assert hermitian_inertia(sig) == (4, 0, 0)
        J_mat = mat_zero(16, 16)
        for a in range(16):
            Ja = mat_scale(Fraction(1, 2), mat_anticomm(sig, full_P[a]))
            for b in range(16):
                J_mat[b][a] = Qi(mat_tr(mat_mul(full_P[b], Ja)).re / Fraction(4), 0)
        J_inv = mat_inv_q(J_mat)
        M_bil = [[Qi(Fraction(4) * J_inv[a + 1][b + 1].re, 0) for b in range(d)] for a in range(d)]
        B_A = mat_mul(M_bil, mat_scale(Fraction(-1), L_op))
        H_bil = mat_scale(Fraction(1, 2), mat_add(B_A, mat_dag(B_A)))
        K_bil = mat_scale(Fraction(1, 2), mat_sub(B_A, mat_dag(B_A)))
        M_inv = mat_inv_q(M_bil)
        Q_curv = mat_add(
            mat_mul(mat_mul(H_bil, M_inv), H_bil),
            mat_scale(Fraction(1, 2), mat_sub(mat_mul(mat_mul(H_bil, M_inv), K_bil), mat_mul(mat_mul(K_bil, M_inv), H_bil))),
        )
        return M_bil, H_bil, Q_curv

    def eval_2q_harm_finite(H_mat, Om):
        d = 15
        L_op = mat_zero(d, d)
        rhs = [ZERO for _ in range(d)]
        dr = L2_apply(mat_scale(Fraction(1, 4), mat_eye(4)))
        for i in range(d):
            rhs[i] = Qi(-mat_tr(mat_mul(full_P[i + 1], dr)).re / Fraction(4), 0)
        for j in range(d):
            Y = mat_add(mat_scale(-I_UNIT * Qi(Om), mat_comm(H_mat, full_P[j + 1])), L2_apply(full_P[j + 1]))
            for i in range(d):
                L_op[i][j] = Qi(mat_tr(mat_mul(full_P[i + 1], Y)).re / Fraction(4), 0)
        v = mat_solve_vec(L_op, rhs)
        sig = mat_scale(Fraction(1, 4), mat_eye(4))
        for k in range(d):
            sig = mat_add(sig, mat_scale(v[k], full_P[k + 1]))
        assert hermitian_inertia(sig) == (4, 0, 0)
        sig_inv = mat_inv_q(sig)
        M_bil = mat_zero(d, d)
        for a in range(d):
            Ja = mat_scale(Fraction(1, 2), mat_anticomm(sig_inv, full_P[a + 1]))
            for b in range(d):
                val = mat_tr(mat_mul(full_P[b + 1], Ja))
                assert val.im == 0
                M_bil[b][a] = Qi(val.re, 0)
        B_A = mat_mul(M_bil, mat_scale(Fraction(-1), L_op))
        H_bil = mat_scale(Fraction(1, 2), mat_add(B_A, mat_dag(B_A)))
        K_bil = mat_scale(Fraction(1, 2), mat_sub(B_A, mat_dag(B_A)))
        M_inv = mat_inv_q(M_bil)
        Q_curv = mat_add(
            mat_mul(mat_mul(H_bil, M_inv), H_bil),
            mat_scale(Fraction(1, 2), mat_sub(mat_mul(mat_mul(H_bil, M_inv), K_bil), mat_mul(mat_mul(K_bil, M_inv), H_bil))),
        )
        return M_bil, H_bil, Q_curv

    Om = Fraction(100)
    H_unc = mat_add(kron(sz, I2), mat_scale(Fraction(2), kron(I2, sz)))
    _, H_u, Q_u = eval_2q_sld_finite(H_unc, Om)
    # SLD limit for uncoupled T1=T2 qubits at small ratio r=2 is 1/2: certify kappa_SLD(100) in (49/100, 51/100)!
    assert hermitian_inertia(mat_sub(Q_u, mat_scale(Fraction(49, 100), H_u))) == (15, 0, 0)
    assert hermitian_inertia(mat_sub(Q_u, mat_scale(Fraction(51, 100), H_u)))[2] >= 1

    # Exact Q(i) certification of O(1) tensorization breakdown at large detuning H_det = Z1 + 20*Z2 (Om = 500):
    # Both HARM (limit -0.5187) and SLD (limit -0.2880) turn STRICTLY NEGATIVE even for UNCOUPLED qubits!
    H_det = mat_add(kron(sz, I2), mat_scale(Fraction(20), kron(I2, sz)))
    _, H_dh, Q_dh = eval_2q_harm_finite(H_det, Fraction(500))
    assert hermitian_inertia(mat_sub(Q_dh, mat_scale(Fraction(-2, 5), H_dh)))[2] >= 1
    _, H_ds, Q_ds = eval_2q_sld_finite(H_det, Fraction(500))
    assert hermitian_inertia(mat_sub(Q_ds, mat_scale(Fraction(-1, 5), H_ds)))[2] >= 1

    H_zz = kron(sz, sz)
    _, H_z, Q_z = eval_2q_sld_finite(H_zz, Om)
    # Entangling Ising Z1*Z2 crashes at -1/sqrt(2)*100 ~ -70.71: certify kappa_SLD(100) < -68!
    assert hermitian_inertia(mat_sub(Q_z, mat_scale(Fraction(-68), H_z)))[2] >= 1

    return {
        "pauli_weight_cancellation_n2_n3_exact": True,
        "uncoupled_n2_r2_Om100_kappa_SLD_in_49_51_over_100": True,
        "uncoupled_n2_r20_Om500_HARM_lt_minus_2_5": True,
        "uncoupled_n2_r20_Om500_SLD_lt_minus_1_5": True,
        "entangling_ZZ_Om100_kappa_SLD_lt_minus_68": True,
    }


# =========================================================================
# SUITE 4: EXACT RATIONAL PENCIL INERTIA OF S_ent^2 ON GRAPHS & STARS T_k (k=1..8)
# =========================================================================
def certify_ising_graph_exact_Q(n, edges, target_lam2):
    """Certify lambda_max(S_ent)^2 == target_lam2 EXACTLY IN Q (zero square roots!)
    via rational generalized pencil K D^{-1} K - target_lam2 * D, where D = diag(wt(P))
    and K = (1/2) * [D, i ad_H] is exact integer/rational symmetric!"""
    strs = [s for s in product(range(4), repeat=n) if any(x != 0 for x in s)]
    idx = {s: i for i, s in enumerate(strs)}
    d = len(strs)
    wt = [sum(1 for x in s if x != 0) for s in strs]
    # K[j, i] = (1/2)*(wt[j] - wt[i])*(i ad_H)_{j, i}
    K = mat_zero(d, d)
    for (u, v, J) in edges:
        for i, s in enumerate(strs):
            p1, cu = pauli_mul_1(3, s[u])
            p2, cv = pauli_mul_1(3, s[v])
            q1, _ = pauli_mul_1(s[u], 3)
            q2, _ = pauli_mul_1(s[v], 3)
            cph = I_UNIT * (p1 * p2 - q1 * q2)
            if cph == ZERO:
                continue
            assert cph.im == 0
            t = list(s)
            t[u] = cu
            t[v] = cv
            j = idx[tuple(t)]
            K[j][i] = K[j][i] + Qi(Fraction(wt[j] - wt[i], 2) * J * cph.re)
    assert mat_eq(K, mat_dag(K)), "K not symmetric!"
    # Rational pencil P(lam2) = lam2 * D - K * D^{-1} * K >= 0 with nullity >= 1 iff max eig(S_ent^2) == lam2!
    KDinv = [[K[i][j] / Qi(wt[j]) for j in range(d)] for i in range(d)]
    KDinvK = mat_mul(KDinv, K)
    D_mat = [[Qi(wt[i]) if i == j else ZERO for j in range(d)] for i in range(d)]
    P_exact = mat_sub(mat_scale(target_lam2, D_mat), KDinvK)
    in_ex = hermitian_inertia(P_exact)
    assert in_ex[2] == 0 and in_ex[1] >= 1, f"Graph exact lam2={target_lam2} failed: inertia={in_ex}"
    return in_ex[1]


def certify_biclique_pencil_exact_Q(p, m, target_lam2):
    """Certify exact lambda_max(p * D_{p,m}^{-1/2} (2 J_x) D_{p,m}^{-1/2})^2 == target_lam2 == p*m^2/(p+m)
    in exact Q via rational generalized pencil lam2 * D - A D^{-1} A!
    On the (m+1)-dimensional symmetric hypercube basis (weight w_r = p + r, r = 0..m) with Gram G_r = binom(m, r):
    In unnormalized binomial basis, D_bil[r,r] = w_r * binom(m, r) and
    A_bil[r, r+1] = A_bil[r+1, r] = p * (m - r) * binom(m, r) = p * (r + 1) * binom(m, r+1)!"""
    # Compute binomials C(m, r)
    binom = [1]
    for r in range(m):
        binom.append(binom[-1] * (m - r) // (r + 1))
    dim = m + 1
    D_diag = [Fraction((p + r) * binom[r]) for r in range(dim)]
    A_bil = mat_zero(dim, dim)
    for r in range(m):
        val = Qi(Fraction(p * (m - r) * binom[r]))
        A_bil[r][r + 1] = val
        A_bil[r + 1][r] = val
    ADinv = [[A_bil[i][j] / Qi(D_diag[j]) for j in range(dim)] for i in range(dim)]
    ADinvA = mat_mul(ADinv, A_bil)
    D_mat = [[Qi(D_diag[i]) if i == j else ZERO for j in range(dim)] for i in range(dim)]
    P_ex = mat_sub(mat_scale(target_lam2, D_mat), ADinvA)
    in_ex = hermitian_inertia(P_ex)
    assert in_ex == (dim - 2, 2, 0) or (in_ex[2] == 0 and in_ex[1] >= 1), f"K_{p},{m} failed: {in_ex}"
    return in_ex


def certify_all_cut_blocks_exact_Q(n, edges, target_lam2):
    """Certify EXACT lambda_max(S_ent(G))^2 == target_lam2 over ALL 2^n - 2 non-empty cut blocks A subsetneq V!
    Each block S_{A,+} has size 2^{n - |A|} <= 2^{n-1} with exact integer adjacency weights w_A(r) = deg_A(r)
    and exact diagonal D_p = diag(p + |S|). By Theorem 4(1) (unitary cut-block decomposition + Perron-Frobenius),
    checking lam2 * D_p - A D_p^{-1} A >= 0 on all 2^n - 2 cuts with nullity >= 1 on at least one cut certifies
    the FULL (4^n - 1)x(4^n - 1) spectral radius EXACTLY in Q!"""
    attained_cuts = 0
    for mask in range(1, (1 << n) - 1):
        A_set = {v for v in range(n) if (mask >> v) & 1}
        R_list = [v for v in range(n) if v not in A_set]
        p = len(A_set)
        m = len(R_list)
        w = []
        for r in R_list:
            s = Fraction(0)
            for (u, v, J) in edges:
                if (u in A_set and v == r) or (v in A_set and u == r):
                    s += J
            w.append(s)
        dim = 1 << m
        D_diag = [Fraction(p + bin(st).count("1")) for st in range(dim)]
        A_mat = mat_zero(dim, dim)
        for st in range(dim):
            for ri in range(m):
                if w[ri] != 0:
                    nbr = st ^ (1 << ri)
                    A_mat[st][nbr] = A_mat[st][nbr] + Qi(w[ri])
        ADinv = [[A_mat[i][j] / Qi(D_diag[j]) for j in range(dim)] for i in range(dim)]
        ADinvA = mat_mul(ADinv, A_mat)
        D_mat = [[Qi(D_diag[i]) if i == j else ZERO for j in range(dim)] for i in range(dim)]
        P_ex = mat_sub(mat_scale(target_lam2, D_mat), ADinvA)
        in_ex = hermitian_inertia(P_ex)
        assert in_ex[2] == 0, f"Cut A={sorted(A_set)} exceeded target_lam2={target_lam2}: inertia={in_ex}"
        if in_ex[1] >= 1:
            attained_cuts += 1
    assert attained_cuts >= 1, f"Target lam2={target_lam2} never attained across cuts!"
    return attained_cuts


def suite4_ising_graphs_and_stars():
    # 0. Exact internal-edge commutation check [Z1*Z2, sigma_{e1} kron sigma_{e2}] == 0 for all 4 (e1, e2) in {+,-}^2
    sz = [[ONE, ZERO], [ZERO, -ONE]]
    sp = [[ZERO, ONE], [ZERO, ZERO]]
    sm = [[ZERO, ZERO], [ONE, ZERO]]
    def kron2(A, B):
        return [[A[i // 2][j // 2] * B[i % 2][j % 2] for j in range(4)] for i in range(4)]
    ZZ = kron2(sz, sz)
    for op1 in (sp, sm):
        for op2 in (sp, sm):
            assert mat_eq(mat_comm(ZZ, kron2(op1, op2)), mat_zero(4, 4))

    # 1. Exact full Pauli-basis pencils on K2 (15x15), P3 (63x63), K3 (63x63)
    m_k2 = certify_ising_graph_exact_Q(2, [(0, 1, Fraction(1))], Fraction(1, 2))
    m_p3 = certify_ising_graph_exact_Q(3, [(0, 1, Fraction(1)), (1, 2, Fraction(1))], Fraction(4, 3))
    m_k3 = certify_ising_graph_exact_Q(3, [(0, 1, Fraction(1)), (1, 2, Fraction(1)), (0, 2, Fraction(1))], Fraction(4, 3))

    # 2. Exact ALL-14-CUT-BLOCK FULL-SPECTRUM certifications for n=4 graphs: S4 (9/4), K4 (9/4), C4 (2)!
    s4_edges = [(0, 1, Fraction(1)), (0, 2, Fraction(1)), (0, 3, Fraction(1))]
    k4_edges = [(i, j, Fraction(1)) for i in range(4) for j in range(i + 1, 4)]
    c4_edges = [(0, 1, Fraction(1)), (1, 2, Fraction(1)), (2, 3, Fraction(1)), (3, 0, Fraction(1))]
    att_s4 = certify_all_cut_blocks_exact_Q(4, s4_edges, Fraction(9, 4))
    att_k4 = certify_all_cut_blocks_exact_Q(4, k4_edges, Fraction(9, 4))
    att_c4 = certify_all_cut_blocks_exact_Q(4, c4_edges, Fraction(2))

    # 3. Exact star tridiagonal pencils T_k^2 for k = 1, 2, 3, 4, 5, 6, 8: lam_max^2 == k^2/(k+1) EXACTLY!
    star_certs = []
    for k in (1, 2, 3, 4, 5, 6, 8):
        lam2 = Fraction(k * k, k + 1)
        in_k = certify_biclique_pencil_exact_Q(1, k, lam2)
        star_certs.append({"k": k, "lam2_exact": str(lam2), "nullity": in_k[1]})

    # 4. Exact C4 = K_{2,2} 3x3 reduced biclique pencil certifying lambda_max(T_{2,2})^2 == 2 > 4/3!
    in_c4 = certify_biclique_pencil_exact_Q(2, 2, Fraction(2))
    assert in_c4 == (1, 2, 0)  # eigenvalues {+sqrt(2), 0, -sqrt(2)} -> S^2 has {2, 2, 0} -> nullity 2!

    return {
        "internal_edge_commutation_all_4_signs_exact": True,
        "K2_full_15x15_lam2_1_2_nullity": m_k2,
        "P3_full_63x63_lam2_4_3_nullity": m_p3,
        "K3_full_63x63_lam2_4_3_nullity": m_k3,
        "S4_all_14_cuts_lam2_9_4_attained": att_s4,
        "K4_all_14_cuts_lam2_9_4_attained": att_k4,
        "C4_all_14_cuts_lam2_2_attained": att_c4,
        "C4_K22_reduced_3x3_lam2_2_nullity": in_c4[1],
        "stars_Tk_k1_to_k8_certified": star_certs,
    }


# =========================================================================
# SUITE 5: EXACT GHZ-BICLIQUE COHERENCE IDENTITY & K_n SUPER-STAR DOMINANCE
# =========================================================================
def suite5_ghz_biclique_coherence():
    # 1. Explicitly verify the exact matrix commutator [sum_{a=1}^p Z_a, sigma_+^{\otimes p}] = 2*p * sigma_+^{\otimes p}
    #    for p = 1, 2, 3 in exact Q(i)!
    I2 = mat_eye(2)
    sz = [[ONE, ZERO], [ZERO, -ONE]]
    sp_mat = [[ZERO, ONE], [ZERO, ZERO]]  # |0><1| = (X + iY)/2

    def kron_gen(A, B):
        ma, na = len(A), len(A[0])
        mb, nb = len(B), len(B[0])
        return [[A[i // mb][j // nb] * B[i % mb][j % nb] for j in range(na * nb)] for i in range(ma * mb)]

    for p in (1, 2, 3):
        Ep = sp_mat
        for _ in range(p - 1):
            Ep = kron_gen(Ep, sp_mat)
        dim = 2 ** p
        Zsum = mat_zero(dim, dim)
        for a in range(p):
            term = sz if a == 0 else I2
            for b in range(1, p):
                term = kron_gen(term, sz if b == a else I2)
            Zsum = mat_add(Zsum, term)
        assert mat_eq(mat_comm(Zsum, Ep), mat_scale(Fraction(2 * p), Ep)), f"GHZ commutator failed for p={p}"

    # 2. Exact rational pencils for bicliques overtaking stars:
    #    - K_{2,3} (n=5): lam2 = 18/5 > 16/5 = lam2(S_4)!
    #    - K_{2,4} (n=6): lam2 = 16/3 > 25/6 = lam2(S_5)!
    #    - K_{3,6} (n=9, optimal 1:2 split!): lam2 = 12 = (4/27)*9^2 > 64/9 = lam2(S_8)!
    in_23 = certify_biclique_pencil_exact_Q(2, 3, Fraction(18, 5))
    in_24 = certify_biclique_pencil_exact_Q(2, 4, Fraction(16, 3))
    in_36 = certify_biclique_pencil_exact_Q(3, 6, Fraction(12, 1))
    assert Fraction(18, 5) > Fraction(16, 5)
    assert Fraction(16, 3) > Fraction(25, 6)
    assert Fraction(12, 1) > Fraction(64, 9)

    return {
        "ghz_commutator_2p_verified_p1_p2_p3": True,
        "K23_lam2_18_5_beats_S4_16_5": True,
        "K24_lam2_16_3_beats_S5_25_6": True,
        "K36_optimal_1_to_2_lam2_12_beats_S8_64_9": True,
        "nullities": {"K23": in_23[1], "K24": in_24[1], "K36": in_36[1]},
    }


# =========================================================================
# SUITE 6: STRICT AST ZERO-FLOAT AUDIT
# =========================================================================
def suite6_ast_audit():
    path = os.path.abspath(__file__)
    with open(path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src)
    forbidden_imports = {"numpy", "scipy", "math", "cmath", "decimal", "mpmath", "sympy", "torch", "jax"}
    forbidden_calls = {"float", "complex"}
    float_consts = 0
    bad_calls = []
    bad_imports = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            float_consts += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in forbidden_calls:
            bad_calls.append(node.func.id)
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in forbidden_imports:
                    bad_imports.append(alias.name)
        elif isinstance(node, ast.ImportFrom) and node.module:
            if node.module.split(".")[0] in forbidden_imports:
                bad_imports.append(node.module)
    assert float_consts == 0, f"Found {float_consts} float/complex literals"
    assert not bad_calls, f"Found forbidden calls: {bad_calls}"
    assert not bad_imports, f"Found forbidden imports: {bad_imports}"
    return {
        "status": "ZERO_FLOAT_AST_CLEAN",
        "float_consts": 0,
        "forbidden_calls": 0,
        "forbidden_imports": 0,
        "source_sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
    }


def run_all():
    payload = {
        "record_id": "ARR-2026-2NC07PWERW9S0RHX",
        "suite1_nontracial_tilted_qubit": suite1_nontracial_tilted_qubit(),
        "suite2_simultaneous_healing_nogo": suite2_simultaneous_healing_nogo(),
        "suite3_pauli_weight_cancellation_and_ising_finite_om": suite3_pauli_weight_cancellation_and_ising_finite_om(),
        "suite4_ising_graphs_and_stars": suite4_ising_graphs_and_stars(),
        "suite5_ghz_biclique_coherence": suite5_ghz_biclique_coherence(),
        "suite6_ast_audit": suite6_ast_audit(),
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["master_sha256"] = hashlib.sha256(canon).hexdigest()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "c31_exact_certificate.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
    return payload


if __name__ == "__main__":
    res = run_all()
    print("CYCLE 31 ZERO-FLOAT VERIFICATION: 6/6 PASS")
    print("AST STATUS   :", res["suite6_ast_audit"]["status"])
    print("MASTER SHA256:", res["master_sha256"])
