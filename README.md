# Topological Relational Ancestral Causal Entanglement: Verification Suite

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24710203-blue)](https://doi.org/10.5281/zenodo.24710203)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-brightgreen)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-yellow)](https://www.python.org/)

Standalone numerical, algebraic, and Monte Carlo verification suite and publication figure pipeline accompanying:

> Dev S. Patel, *Topological Relational Ancestral Causal Entanglement: Combinatorial Singlet Correlations, Tsirelson Bound Saturation, and Exact No-Signaling on Discrete Causal Networks*, Zenodo Preprint (2026), DOI: [10.5281/zenodo.24710203](https://doi.org/10.5281/zenodo.24710203).

---

## 1. Theoretical & Foundational Overview

This repository verifies the complete bipartite, photonic, non-maximally entangled, and multi-party correlation calculus on discrete causal networks:

* **Discrete Cayley–Klein Transfer & $p = 2$ Uniqueness:** Verifies composite orthogonal transfer routing for both massive spin-$1/2$ frames ($T_{\theta} = (T_{\Delta\theta})^{N_{\mathrm{cells}}} \in SO(2)$) and massless spin-$1$ photonic null-cone helicity ($E_{\mathrm{phot}}(a,b) = -\cos(2(a-b))$), alongside rotational path-conservation uniqueness selecting the quadratic bit-momentum flux exponent $p = 2$.
* **Continuous Zero-Parameter $SU(2)$ Boundary-Flux Kernel:** Performs $2 \times 10^{6}$-sample Haar-measure Monte Carlo integration of $\rho_{\mathrm{flux}}(U;\hat{a},\hat{b}) = \frac{3\pi}{16}(\vert{}\mathcal{I}_{a}(U)\vert{} + \vert{}\mathcal{I}_{b}(U)\vert{})$, confirming setting-independent normalization ($\langle \rho_{\mathrm{flux}} \rangle = 1$), exact singlet correlation $E(\hat{a},\hat{b}) = -\hat{a}\cdot\hat{b}$, and automatic antipodal No-Signaling ($\langle B \rangle \equiv 0$).
* **Bell Information Floor & Core Equilibration Threshold:** Evaluates the Barrett–Gisin / Hall minimal mutual Shannon information ($I_{\min} \approx 0.04627\,\mathrm{bits}$) and the sub-equilibration LHV-crossing threshold $\tau_{\mathrm{crit}} = \tau_{\mathrm{core}}\ln(2+\sqrt{2}) \approx 1.2279\,\tau_{\mathrm{core}}$ anchored at $\tau_{\mathrm{core}} \in [1.97 \times 10^{-28}, 1.00 \times 10^{-27}]\,\mathrm{s}$.
* **Non-Maximally Entangled & Multi-Party Extensions:** Verifies asymmetric flux routing with non-zero setting-independent marginals ($\langle B \rangle = -\cos(2\gamma)\cos b$), Tilted CHSH saturation ($I_{\alpha}^{\max} = \sqrt{8+2\alpha^{2}}$), Hardy's paradox ($P_{\mathrm{Hardy}}^{\max} = (5\sqrt{5}-11)/2$), recursive $N$-party GHZ–MABK scaling ($\vert{}\langle\mathcal{M}_{N}\rangle\vert{} = 2^{(N+1)/2}$), and $W_{N}$ two-rail concurrence ($\mathcal{C}_{ij} = 2/N$).

---

## 2. Repository Directory Structure

```text
TRACE-Solvers-and-Figures/
├── README.md
└── verification and figure-generation script/
    ├── run_trace_verification.py
    └── TRACE_Quantum_Diagnostics.png
```

---

## 3. Quantitative Verification Benchmarks

All assertions pass to machine precision (algebraic) or $2 \times 10^{6}$-sample Monte Carlo convergence:

| Benchmark | Observable | Computed Value | Exact Theoretical Target |
| :--- | :--- | :--- | :--- |
| Spin-$1/2$ CHSH Saturation | $\|S_{\mathrm{CHSH}}\|$ | `2.82842712` | $2\sqrt{2} \approx 2.82842712$ |
| Spin-$1$ Photonic CHSH (halved angles) | $\|S_{\mathrm{CHSH}}\|$ | `2.82842712` | $2\sqrt{2} \approx 2.82842712$ |
| Minimal Mutual Information | $I_{\min}(2\sqrt{2})$ | `0.046274 bits` | $0.046274\,\mathrm{bits}$ |
| $SU(2)$ Haar Kernel Norm ($2 \times 10^{6}$) | $\langle \rho_{\mathrm{flux}} \rangle$ | `0.99986` | $1.00000$ |
| $SU(2)$ Singlet Integral ($\theta = \pi/3$) | $E(\hat{a},\hat{b})$ | `-0.49873` | $-0.50000$ |
| Antipodal No-Signaling Marginal | $\langle B \rangle$ | `-0.00001` | $0.00000$ |
| Tilted CHSH ($\alpha = 0.5, 1.0, 1.5$) | $I_{\alpha}^{\max}$ | `2.915476`, `3.162278`, `3.535534` | $\sqrt{8 + 2\alpha^{2}}$ |
| Hardy's Paradox Maximum | $P_{\mathrm{Hardy}}^{\max}$ | `0.090170` | $(5\sqrt{5}-11)/2 \approx 0.090170$ |
| $N$-Party GHZ–MABK ($N = 2\text{--}6$) | $\|\langle \mathcal{M}_{N} \rangle\|$ | `2.828427` to `11.313708` | $2^{(N+1)/2}$ |
| $N$-Party $W_{N}$ Concurrence ($N = 2\text{--}6$) | $\mathcal{C}_{ij}(W_{N})$ | `1.000000` to `0.333333` | $2/N$ |

---

## 4. Quick Reproduction Commands

Requires Python 3 with `numpy` and `matplotlib`:

```bash
python3 "verification and figure-generation script/run_trace_verification.py"
```

This executes all algebraic and Monte Carlo assertions and regenerates `TRACE_Quantum_Diagnostics.png`.

---

## 5. Citation

```bibtex
@misc{patel2026trace,
  author    = {Patel, Dev S.},
  title     = {{Topological Relational Ancestral Causal Entanglement: Combinatorial Singlet Correlations, Tsirelson Bound Saturation, and Exact No-Signaling on Discrete Causal Networks}},
  year      = {2026},
  month     = {dec},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24710203},
  url       = {[https://doi.org/10.5281/zenodo.24710203](https://doi.org/10.5281/zenodo.24710203)}
}
```

