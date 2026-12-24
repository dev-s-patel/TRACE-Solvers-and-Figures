# Topological Relational Ancestral Causal Entanglement: Verification Suite

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24710203-blue)](https://doi.org/10.5281/zenodo.24710203)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-brightgreen)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-yellow)](https://www.python.org/)

Standalone numerical, algebraic, and Monte Carlo verification suite and publication figure pipeline accompanying:

> Dev S. Patel, *Topological Relational Ancestral Causal Entanglement: Combinatorial Singlet Correlations, Tsirelson Bound Saturation, and Exact No-Signaling on Discrete Causal Networks*, Zenodo Preprint (2026), DOI: [10.5281/zenodo.24710203](https://doi.org/10.5281/zenodo.24710203).

---

## 1. Theoretical & Foundational Overview

This repository verifies the complete bipartite, photonic, non-maximally entangled, and multi-party correlation calculus on discrete causal networks:

* **Discrete Cayley–Klein Transfer & p = 2 Uniqueness:** Verifies composite orthogonal transfer routing for both massive spin-1/2 frames (`T_θ = (T_Δθ)^(N_cells) ∈ SO(2)`) and massless spin-1 photonic null-cone helicity (`E_phot(a, b) = −cos(2(a − b))`), alongside rotational path-conservation uniqueness selecting the quadratic bit-momentum flux exponent `p = 2`.
* **Continuous Zero-Parameter SU(2) Boundary-Flux Kernel:** Performs 2 × 10⁶-sample Haar-measure Monte Carlo integration of `ρ_flux(U; â, b̂) = (3π/16)(|I_a(U)| + |I_b(U)|)`, confirming setting-independent normalization (`⟨ρ_flux⟩ = 1`), exact singlet correlation (`E(â, b̂) = −â·b̂`), and automatic antipodal No-Signaling (`⟨B⟩ ≡ 0`).
* **Bell Information Floor & Core Equilibration Threshold:** Evaluates the Barrett–Gisin / Hall minimal mutual Shannon information (`I_min ≈ 0.04627 bits`) and the sub-equilibration LHV-crossing threshold `τ_crit = τ_core ln(2 + √2) ≈ 1.2279 τ_core` anchored at `τ_core ∈ [1.97 × 10⁻²⁸, 1.00 × 10⁻²⁷] s`.
* **Non-Maximally Entangled & Multi-Party Extensions:** Verifies asymmetric flux routing with non-zero setting-independent marginals (`⟨B⟩ = −cos(2γ) cos b`), Tilted CHSH saturation (`I_α^max = √(8 + 2α²)`), Hardy's paradox (`P_Hardy^max = (5√5 − 11)/2`), recursive *N*-party GHZ–MABK scaling (`|⟨M_N⟩| = 2^((N+1)/2)`), and W_N two-rail concurrence (`C_ij = 2/N`).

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

All assertions pass to machine precision (algebraic) or 2 × 10⁶-sample Monte Carlo convergence:

| Benchmark | Observable | Computed Value | Exact Theoretical Target |
| :--- | :--- | :--- | :--- |
| Spin-1/2 CHSH Saturation | `\|S_CHSH\|` | `2.82842712` | `2√2 ≈ 2.82842712` |
| Spin-1 Photonic CHSH (halved angles) | `\|S_CHSH\|` | `2.82842712` | `2√2 ≈ 2.82842712` |
| Minimal Mutual Information | `I_min(2√2)` | `0.046274 bits` | `0.046274 bits` |
| SU(2) Haar Kernel Norm (2 × 10⁶) | `⟨ρ_flux⟩` | `0.99986` | `1.00000` |
| SU(2) Singlet Integral (θ = π/3) | `E(â, b̂)` | `-0.49873` | `-0.50000` |
| Antipodal No-Signaling Marginal | `⟨B⟩` | `-0.00001` | `0.00000` |
| Tilted CHSH (α = 0.5, 1.0, 1.5) | `I_α^max` | `2.915476`, `3.162278`, `3.535534` | `√(8 + 2α²)` |
| Hardy's Paradox Maximum | `P_Hardy^max` | `0.090170` | `(5√5 − 11)/2 ≈ 0.090170` |
| N-Party GHZ–MABK (N = 2–6) | `\|⟨M_N⟩\|` | `2.828427` to `11.313708` | `2^((N+1)/2)` |
| N-Party W_N Concurrence (N = 2–6) | `C_ij(W_N)` | `1.000000` to `0.333333` | `2/N` |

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

