#!/usr/bin/env python3
"""
reproduce_numerics.py — Reproducible numerical benchmarks for Cycle 31
(ARR-2026-2NC07PWERW9S0RHX): Tables 1-3 in paper/paper.tex.
Run with: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/reproduce_numerics.py
"""

import numpy as np
from scipy.linalg import eigh
from itertools import product


def petz_mean(q, kind):
    omq = 1.0 - q
    if abs(q - 0.5) < 1e-13:
        return 0.5
    if kind == "HARM":
        return 2.0 * q * omq
    if kind == "KMS":
        return np.sqrt(q * omq)
    if kind == "BKM":
        return (2.0 * q - 1.0) / np.log(q / omq)
    if kind == "WY":
        return 0.25 * (np.sqrt(q) + np.sqrt(omq)) ** 2
    if kind == "SLD":
        return 0.5
    raise ValueError(kind)


def tilted_qubit_exact(q, kind):
    if abs(q - 0.5) < 1e-13:
        return 0.0, 1.0, 0.0
    m = petz_mean(q, kind)
    h0 = 2.0 * q * (1.0 - q)
    delta = (m - h0) / (np.sqrt(2.0 * m) * abs(2.0 * q - 1.0))
    aloc = 1.0 - delta
    slope = delta / (2.0 * np.sqrt(1.0 - delta * delta))
    return delta, aloc, slope


def petz_mean_inv(p, q, kind):
    if abs(p - q) < 1e-13:
        return 1.0 / p
    if kind == "BKM":
        return (np.log(p) - np.log(q)) / (p - q)
    if kind == "SLD":
        return 2.0 / (p + q)
    if kind == "WY":
        return 4.0 / (np.sqrt(p) + np.sqrt(q)) ** 2
    if kind == "KMS":
        return 1.0 / np.sqrt(p * q)
    if kind == "HARM":
        return (p + q) / (2.0 * p * q)
    raise ValueError(kind)


def eval_2q_finite_omega(H_mat, Om, kind="BKM"):
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    paulis = [I2, sx, sy, sz]
    P_plus = 0.5 * (I2 + sx)
    b2 = [np.kron(paulis[i], paulis[j]) / 2.0 for i in range(4) for j in range(4) if (i, j) != (0, 0)]

    def L2(X):
        X4 = X.reshape(2, 2, 2, 2)
        tr1 = np.einsum("ijik->jk", X4)
        tr2 = np.einsum("ikjk->ij", X4)
        return (np.kron(P_plus, tr1) - X) + (np.kron(tr2, P_plus) - X)

    d = 15
    L_mat = np.zeros((d, d))
    rhs = np.zeros(d)
    dr = L2(np.eye(4, dtype=complex) / 4.0)
    for i, Bi in enumerate(b2):
        rhs[i] = -np.real(np.vdot(Bi, dr))
    for j, Bj in enumerate(b2):
        Y = -1j * Om * (H_mat @ Bj - Bj @ H_mat) + L2(Bj)
        for i, Bi in enumerate(b2):
            L_mat[i, j] = np.real(np.vdot(Bi, Y))
    v = np.linalg.solve(L_mat, rhs)
    sigma = np.eye(4, dtype=complex) / 4.0 + sum(v[k] * b2[k] for k in range(d))
    sigma = 0.5 * (sigma + sigma.conj().T)
    ev, U = eigh(sigma)
    Linv = np.array([[petz_mean_inv(ev[i], ev[j], kind) for j in range(4)] for i in range(4)])
    Be = [U.conj().T @ X @ U for X in b2]
    M = np.zeros((d, d))
    for a in range(d):
        Ja = Linv * Be[a]
        for b in range(a, d):
            M[a, b] = M[b, a] = np.real(np.sum(Be[b].conj() * Ja))
    evM, UM = eigh(M)
    Mh = UM @ np.diag(np.sqrt(evM)) @ UM.T
    Mmh = UM @ np.diag(1.0 / np.sqrt(evM)) @ UM.T
    A = Mh @ (-L_mat) @ Mmh
    HA = 0.5 * (A + A.T)
    KA = 0.5 * (A - A.T)
    evH, UH = eigh(HA)
    Hmh = UH @ np.diag(1.0 / np.sqrt(evH)) @ UH.T
    Curv = HA + 0.5 * Hmh @ (HA @ KA - KA @ HA) @ Hmh
    return evH[0], np.linalg.eigvalsh(0.5 * (Curv + Curv.T))[0]


def pauli_mul_1(a, b):
    if a == 0:
        return (1, b)
    if b == 0:
        return (1, a)
    if a == b:
        return (1, 0)
    tbl = {(1, 2): (1j, 3), (2, 3): (1j, 1), (3, 1): (1j, 2), (2, 1): (-1j, 3), (3, 2): (-1j, 1), (1, 3): (-1j, 2)}
    return tbl[(a, b)]


def ising_graph_exact_slope(n, edges):
    strs = [s for s in product(range(4), repeat=n) if any(x != 0 for x in s)]
    idx = {s: i for i, s in enumerate(strs)}
    d = len(strs)
    w = np.array([sum(1 for x in s if x != 0) for s in strs], dtype=float)
    S = np.zeros((d, d))
    for (u, v, J) in edges:
        for i, s in enumerate(strs):
            p1, cu = pauli_mul_1(3, s[u])
            p2, cv = pauli_mul_1(3, s[v])
            q1, _ = pauli_mul_1(s[u], 3)
            q2, _ = pauli_mul_1(s[v], 3)
            cph = 1j * (p1 * p2 - q1 * q2)
            if abs(cph) < 1e-12:
                continue
            t = list(s)
            t[u] = cu
            t[v] = cv
            j = idx[tuple(t)]
            S[j, i] += 0.5 * (w[j] - w[i]) / np.sqrt(w[j] * w[i]) * (J * cph.real)
    return -np.linalg.eigvalsh(0.5 * (S + S.T))[0]


def main():
    print("=== TABLE 1: NON-TRACIAL TILTED QUBIT (N=2) EXACT alpha_loc AND COLLAPSE SLOPE c_f(q) ===")
    for q in (0.50, 0.64, 0.70, 0.85, 0.95):
        print(f"\n  [q = {q:.2f}]")
        for kind in ("HARM", "KMS", "BKM", "WY", "SLD"):
            d, al, sl = tilted_qubit_exact(q, kind)
            print(f"    {kind:4s}: delta_f={d:.6f}, alpha_loc={al:.6f}, c_f(q)={sl:.6f}")

    print("\n=== TABLE 2: SELECTIVE METRIC-TARGETED HEALING COUPLING b_f*(q) AT q = 16/25 (0.64) ===")
    q = 16.0 / 25.0
    u = 2.0 * q - 1.0
    s = 2.0 * np.sqrt(q * (1.0 - q))
    h0 = 2.0 * q * (1.0 - q)
    for kind in ("HARM", "KMS", "BKM", "WY", "SLD"):
        r2 = petz_mean(q, kind) / h0
        bf = (s / u) * (r2 - 1.0) / (r2 + 1.0)
        print(f"  {kind:4s}: rho_f^2 = {r2:.8f}, b_f*(16/25) = {bf:.8f}")

    print("\n=== TABLE 3: TWO-QUBIT TENSORIZATION vs ENTANGLING ISING Z1*Z2 COLLAPSE ===")
    I2 = np.eye(2, dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    H_unc = np.kron(sz, I2) + 2.0 * np.kron(I2, sz)
    H_zz = np.kron(sz, sz)
    for name, Hm in [("Uncoupled Z1 + 2*Z2 (BKM)", H_unc), ("Entangling Ising Z1*Z2 (BKM)", H_zz)]:
        vals = [eval_2q_finite_omega(Hm, om, "BKM")[1] for om in (5.0, 20.0, 100.0, 500.0)]
        print(f"  {name:30s} | " + " | ".join(f"{v:+10.5f}" for v in vals))
    for name, Hm in [("Uncoupled Z1 + 2*Z2 (HARM)", H_unc), ("Entangling Ising Z1*Z2 (HARM)", H_zz)]:
        vals = [eval_2q_finite_omega(Hm, om, "HARM")[1] for om in (5.0, 20.0, 100.0, 500.0)]
        print(f"  {name:30s} | " + " | ".join(f"{v:+10.5f}" for v in vals))

    print("\n=== TABLE 4: EXACT ISING GRAPH ENTANGLEMENT COLLAPSE SLOPES & GHZ-BICLIQUE SCALING ===")
    graphs = [
        ("K2 (n=2, Delta=1)", 2, [(0, 1, 1.0)], 1),
        ("P3 (n=3, Delta=2)", 3, [(0, 1, 1.0), (1, 2, 1.0)], 2),
        ("K3 (n=3, Delta=2)", 3, [(0, 1, 1.0), (1, 2, 1.0), (0, 2, 1.0)], 2),
        ("S4 (n=4, Delta=3)", 4, [(0, 1, 1.0), (0, 2, 1.0), (0, 3, 1.0)], 3),
        ("K4 (n=4, Delta=3)", 4, [(0, 1, 1.0), (0, 2, 1.0), (0, 3, 1.0), (1, 2, 1.0), (1, 3, 1.0), (2, 3, 1.0)], 3),
        ("C4 = K2,2 (n=4, Delta=2)", 4, [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 0, 1.0)], 2),
    ]
    for label, n, edges, deg in graphs:
        sl = ising_graph_exact_slope(n, edges)
        star_lb = deg / np.sqrt(deg + 1.0)
        print(f"  {label:26s}: exact kappa_ent = {sl:.8f}, star_lb = {star_lb:.8f}, ratio = {sl/star_lb:.6f}")

    print("\n  Complete graph K_n biclique overtaking star (n = 4..12):")
    for n in (4, 5, 6, 9, 12):
        star = (n - 1) / np.sqrt(n)
        best_bic = max(np.sqrt(p * (n - p) ** 2 / n) for p in range(1, n))
        best_p = max(range(1, n), key=lambda p: p * (n - p) ** 2)
        print(f"    K_{n:2d}: star={star:.6f}, optimal biclique K_{{{best_p},{n-best_p}}}={best_bic:.6f}, asympt (2/(3sqrt3))n={2*n/(3*np.sqrt(3)):.6f}")


if __name__ == "__main__":
    main()
