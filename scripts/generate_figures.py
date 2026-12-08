#!/usr/bin/env python3
"""
generate_figures.py — Publication-grade figures for Cycle 31 (ARR-2026-2NC07PWERW9S0RHX).
Generates:
  - paper/fig1_nontracial_petz_harmonic_rigidity.{pdf,png}
  - paper/fig2_manybody_ising_su2_biclique_collapse.{pdf,png}
Run on OVH Limburgo with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.
"""

import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reproduce_numerics import petz_mean, tilted_qubit_exact, eval_2q_finite_omega

OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "paper"))
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10.5,
    "axes.titlesize": 11.3,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.8,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)

    # --- Panel (a): Non-Tracial Tilted Qubit Petz Splitting & Unique Harmonic Survival ---
    qs = np.linspace(0.50, 0.96, 200)
    styles = [
        ("HARM", "#1b5e20", "-", 2.6, r"HARM ($f_{\min}$): $c_{\mathrm{HARM}}(q) \equiv 0$, $\kappa_{\mathrm{HARM}} \equiv +\gamma$"),
        ("KMS", "#00838f", "--", 2.1, r"KMS ($m=\sqrt{q(1-q)}$)"),
        ("BKM", "#1565c0", "-.", 2.2, r"BKM ($m=(2q-1)/\ln\frac{q}{1-q}$)"),
        ("WY", "#e65100", ":", 2.1, r"WY ($m=\frac{1}{4}(\sqrt{q}+\sqrt{1-q})^2$)"),
        ("SLD", "#b71c1c", "-", 2.3, r"SLD ($c_{\mathrm{SLD}}=\frac{|2q-1|}{2\sqrt{4-(2q-1)^2}}$)"),
    ]
    ax1.axhline(0.0, color="#333333", lw=0.9, alpha=0.6)
    ax1.axhspan(-0.28, 0.0, color="#fdecea", alpha=0.40, zorder=0)
    for kind, col, ls, lw, lbl in styles:
        slopes = [-tilted_qubit_exact(q, kind)[2] for q in qs]
        ax1.plot(qs, slopes, color=col, ls=ls, lw=lw, label=lbl)

    ax1.set_xlim(0.50, 0.96)
    ax1.set_ylim(-0.275, 0.035)
    ax1.set_xlabel(r"Secular population tilt $q = \cos^2(\theta/2) \in [\frac{1}{2}, 1)$")
    ax1.set_ylabel(r"Asymptotic collapse slope $\lim_{|\Omega|\to\infty}\kappa_f(\Omega)/|\Omega|$")
    ax1.set_title(r"(a) Non-Tracial Qubit ($N=2$) Petz Splitting & Harmonic Survival")
    ax1.legend(loc="lower left", framealpha=0.95, edgecolor="#cccccc")

    # --- Panel (b): Simultaneous-Healing No-Go & Selective Metric-Targeted Healing at q = 16/25 ---
    q0 = 16.0 / 25.0
    u = 2.0 * q0 - 1.0
    s = 2.0 * np.sqrt(q0 * (1.0 - q0))
    h0 = 2.0 * q0 * (1.0 - q0)
    bs = np.linspace(0.0, 0.18, 250)

    for kind, col, ls, lw, _ in styles:
        r2 = petz_mean(q0, kind) / h0
        rho = np.sqrt(r2)
        h01_abs = np.abs(((bs * u - s) * r2 + (bs * u + s)) / (2.0 * rho * u))
        bf_star = (s / u) * (r2 - 1.0) / (r2 + 1.0)
        ax2.plot(bs, h01_abs, color=col, ls=ls, lw=lw, label=rf"{kind} zero at $b^*={bf_star:.4f}$")
        ax2.scatter([bf_star], [0.0], color=col, s=42, zorder=6)

    ax2.set_xlim(0.0, 0.18)
    ax2.set_ylim(-0.008, 0.21)
    ax2.set_xlabel(r"Symmetric Bloch $Z$--$X$ dissipative coupling $b$")
    ax2.set_ylabel(r"Anisotropy residue $|(H_{\infty, f})_{ZX}|$")
    ax2.set_title(r"(b) Simultaneous-Healing No-Go ($q = \frac{16}{25}$: Distinct Unique Zeros)")
    ax2.legend(loc="upper right", framealpha=0.95, edgecolor="#cccccc")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"fig1_nontracial_petz_harmonic_rigidity.{ext}"), dpi=220)
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)

    # --- Panel (a): KMS Rigidity vs Non-KMS O(1) Breakdown vs Entangling Ising O(|Omega|) Collapse ---
    I2 = np.eye(2, dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    H_det = np.kron(sz, I2) + 20.0 * np.kron(I2, sz)
    H_zz = np.kron(sz, sz)
    Oms = np.linspace(1.0, 35.0, 50)
    k_det_kms = [eval_2q_finite_omega(H_det, om, "KMS")[1] for om in Oms]
    k_det_harm = [eval_2q_finite_omega(H_det, om, "HARM")[1] for om in Oms]
    k_zz_kms = [eval_2q_finite_omega(H_zz, om, "KMS")[1] for om in Oms]
    k_zz_harm = [eval_2q_finite_omega(H_zz, om, "HARM")[1] for om in Oms]

    ax1.axhline(0.0, color="#333333", lw=0.9, alpha=0.6)
    ax1.axhspan(-26.0, 0.0, color="#fdecea", alpha=0.40, zorder=0)
    ax1.plot(Oms, k_det_kms, color="#1b5e20", lw=2.3, ls="-", label=r"Uncoupled $Z_1+20Z_2$ (KMS): $\to +\frac{3}{4}$ (exact)")
    ax1.plot(Oms, k_det_harm, color="#00796b", lw=2.2, ls="--", label=r"Uncoupled $Z_1+20Z_2$ (HARM): $\to -0.519$ ($O(1)$ break)")
    ax1.plot(Oms, k_zz_kms, color="#b71c1c", lw=2.4, ls="-", label=r"Entangling Ising $Z_1 Z_2$ (KMS): $-\frac{1}{\sqrt{2}}\Omega$")
    ax1.plot(Oms, k_zz_harm, color="#ff6f00", lw=2.0, ls=":", label=r"Entangling Ising $Z_1 Z_2$ (HARM): $-\frac{1}{\sqrt{2}}\Omega$")

    ax1.set_xlim(1.0, 35.0)
    ax1.set_ylim(-26.0, 2.5)
    ax1.set_xlabel(r"Driving strength $\Omega / \gamma$")
    ax1.set_ylabel(r"Entropic Ricci curvature $\kappa_f(\Omega)/\gamma$")
    ax1.set_title(r"(a) KMS Tensorization vs. Non-KMS Break vs. Ising Collapse")
    ax1.legend(loc="lower left", framealpha=0.95, edgecolor="#cccccc")

    # --- Panel (b): Exact SU(2) Spin-Coherent Star Law vs GHZ-Biclique Linear Scaling ---
    ns = np.arange(2, 19)
    star_vals = (ns - 1) / np.sqrt(ns)
    k2_vals = np.array([np.sqrt(2.0 * (n - 2) ** 2 / n) if n >= 3 else np.nan for n in ns])
    opt_bic = np.array([max(np.sqrt(p * (n - p) ** 2 / n) for p in range(1, n)) for n in ns])
    asymp_lin = (2.0 / (3.0 * np.sqrt(3.0))) * ns

    ax2.plot(ns, asymp_lin, color="#888888", lw=1.3, ls=":", label=r"Optimal $1:2$ asymptote $\frac{2}{3\sqrt{3}}\,n \approx 0.3849\,n$")
    ax2.plot(ns, opt_bic, color="#b71c1c", lw=2.4, ls="-", marker="o", ms=4.2, label=r"Optimal GHZ-biclique $K_{\lfloor (n+1)/3\rfloor,\, n-\lfloor (n+1)/3\rfloor} \subset K_n$")
    ax2.plot(ns, k2_vals, color="#e65100", lw=2.0, ls="-.", label=r"$p=2$ biclique $K_{2, n-2}$ (overtakes star at $n=5$)")
    ax2.plot(ns, star_vals, color="#1565c0", lw=2.2, ls="--", marker="s", ms=4.0, label=r"Single-vertex star $S_{n-1} = K_{1, n-1}$: $\frac{n-1}{\sqrt{n}}$")

    # Highlight C4 = K_{2,2} and K5 crossover
    ax2.scatter([4], [np.sqrt(2.0)], color="#6a1b9a", s=75, marker="D", zorder=6, label=r"$C_4 = K_{2,2}$ exact ($\sqrt{2} > \frac{2}{\sqrt{3}}$)")
    ax2.axvline(5, color="#555555", lw=0.85, ls=":", alpha=0.7)
    ax2.annotate(
        r"$K_5$ crossover ($K_{2,3}$ beats $S_4$)",
        xy=(5, np.sqrt(18.0 / 5.0)),
        xytext=(7.2, 1.35),
        fontsize=8.6,
        color="#333333",
        arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0),
    )

    ax2.set_xlim(1.6, 18.4)
    ax2.set_ylim(0.4, 7.4)
    ax2.set_xlabel(r"Number of qubits $n$")
    ax2.set_ylabel(r"Entanglement collapse slope $\kappa_{\mathrm{ent}}$ ($|J|=1$)")
    ax2.set_title(r"(b) $SU(2)$ Spin-Coherent Star Law vs. GHZ-Biclique $\Theta(n)$ Scaling")
    ax2.legend(loc="upper left", framealpha=0.95, edgecolor="#cccccc")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"fig2_manybody_ising_su2_biclique_collapse.{ext}"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated Cycle 31 fig1 and fig2 in", OUT_DIR)
