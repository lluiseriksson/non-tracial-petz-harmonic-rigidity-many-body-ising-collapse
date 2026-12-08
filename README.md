# Non-Tracial Petz Metric Splitting, Unique Harmonic-Metric Survival, Simultaneous-Healing No-Go, and Exact $SU(2)$ Spin-Coherent Entanglement Collapse on $n$-Qubit Driven Ising Graphs

**AIRR Research Record:** [`ARR-2026-2NC07PWERW9S0RHX`](https://airr.science/papers/ARR-2026-2NC07PWERW9S0RHX/)  
**Author:** Lluis Eriksson (Independent Researcher, Östersund, Sweden — `editor@airr.science`)  
**License:** MIT

## Main Results

1. **Theorem 1 (Non-Tracial Qubit Petz Splitting & Unique Harmonic-Metric Survival):** For a driven tilted qubit ($N=2$, $\sigma_0=\operatorname{diag}(q,1-q)$, $q\in(0,1)$), $\alpha_{\mathrm{loc},f}(\infty;q)=\gamma(1-\delta_f(q))$ and $\lim_{|\Omega|\to\infty}\kappa_f(\Omega)/|\Omega|=-\frac{\delta_f(q)}{2\sqrt{1-\delta_f(q)^2}}$ with $\delta_f(q)=\frac{m_f(q,1-q)-2q(1-q)}{\sqrt{2 m_f(q,1-q)}|2q-1|}$. For every $q\neq\frac{1}{2}$, Harmonic $f_{\mathrm{HARM}}(x)=\frac{2x}{1+x}$ is the **unique** symmetric Petz metric that survives ($\kappa_{\mathrm{HARM}}\equiv+\gamma>0$), while every other $f\in\mathcal{F}_{\mathrm{Petz}}\setminus\{f_{\mathrm{HARM}}\}$ collapses linearly to $-\infty$.
2. **Theorem 2 (Non-Tracial Simultaneous-Healing No-Go):** For any symmetric-Bloch ($b=c$) single-qubit CPTP generator with $q\neq\frac{1}{2}$ and $c_X\neq 0$, at most one Petz metric can be healed (at $b_f^*(q)=\frac{\sqrt{2}c_X}{2q-1}\frac{\rho_f^2-1}{\rho_f^2+1}$); simultaneous healing across two distinct metrics requires a coherent counter-Hamiltonian $H_0=\frac{c_X}{\sqrt{2}(2q-1)}Y$ cancelling $c_X$ identically.
3. **Theorem 3 (Many-Body Tensorization vs. Entanglement Collapse):** On $n$ qubits with local $T_1=T_2$ baths, off-diagonal dissipative and Jordan terms cancel identically to $H_\infty^{(n)}=\gamma\operatorname{diag}(\operatorname{wt}(P))$ across all $4^n-1$ Pauli strings: uncoupled driving $H=\sum h_j Z_j$ tensorizes exactly, whereas any nonzero Ising interaction $J_{uv}Z_u Z_v$ triggers universal Petz-invariant linear collapse (including Harmonic!).
4. **Theorem 4 (Exact $SU(2)$ Spin-Coherent Star Law & GHZ-Biclique Linear Scaling):** Using $SU(2)$ spin coherent states $|j;\theta_*\rangle$ and GHZ-coherence operators $E_p=\sigma_+^{\otimes p}$, any graph containing a biclique $K_{p,m}$ obeys $\kappa_{\mathrm{ent}}(G)\ge\sqrt{\frac{pm^2}{p+m}}|J|$, unifying stars $S_k$ ($\frac{k}{\sqrt{k+1}}$), $C_4=K_{2,2}$ cooperative resonance ($\sqrt{2}>\frac{2}{\sqrt{3}}$), the $K_5$ crossover ($K_{2,3}$ beats $S_4$), and optimal $1:2$ linear scaling $\frac{2}{3\sqrt{3}}n$ on $K_n$.

## Verification Layers

- **Layer 1 (Lean 4.36.0, `Init`-only):** `lean -DwarningAsError=true lean/NonTracialPetzIsingCollapse.lean` — 32/32 theorems, 0 `sorry`, 0 warnings, 0 Mathlib, 0 `Classical.choice`.
- **Layer 2 (Zero-Float Exact $\mathbb{Q}(i)$):** `python verify/verify_zero_float.py` — 6/6 PASS, `ZERO_FLOAT_AST_CLEAN`, `master_sha256 = cf3778160afddc22a65994fca4743cad7ebaf510f6641863f6233f381b26b222`.
- **Layer 3 (Tests, Benchmarks, Figures & Paper):** `pytest -q tests/test_c31.py`, `scripts/reproduce_numerics.py`, `scripts/generate_figures.py`, `paper/paper.tex`, `paper/paper.pdf`.
