# \# Topological Relational Ancestral Causal Entanglement (TRACE) — Monte Carlo \& Bell-Bound Verification Suite

# 

# \[!\[DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24710204.svg)](https://doi.org/10.5281/zenodo.24710204)

# \[!\[License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

# \[!\[Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)

# 

# Official computational verification suite, importance-sampled Monte Carlo DAG phase-space simulator, and quantum correlation diagnostic codebase for the preprint:

# 

# > \*\*Topological Relational Ancestral Causal Entanglement (TRACE): Combinatorial Singlet Correlations, Tsirelson Bound Saturation, and Exact No-Signaling on Discrete Causal Networks\*\*  

# > Author: Dev S. Patel (December 2026)  

# > DOI: \[10.5281/zenodo.24710204](https://doi.org/10.5281/zenodo.24710204)

# 

# \---

# 

# \## 🔭 Overview \& Key Physical Results

# 

# This repository contains the numerical verification code and multi-panel diagnostic figures for \*\*Topological Relational Ancestral Causal Entanglement (TRACE)\*\*—a boundary-constrained relational quantum-foundational model deriving continuous SU(2) singlet correlations, exact algebraic saturation of the Tsirelson bound (|S\_CHSH| = 2√2), and strict relativistic No-Signaling (v\_signal ≤ c) on discrete causal networks without postulating primitive Hilbert spaces, non-local wavefunction collapse, or the Born probability rule:

# 

# \* \*\*Topological Non-Traversability:\*\* Models spatially separated singlet pairs as conserved 1D Weitzenböck axial-torsion filaments linking anti-phase chiral-frame soliton cores (U₁ U₂† = −I) across a coarse-grained spacetime manifold, maintaining O(1) relational adjacency across arbitrary metric separations while remaining strictly non-traversable for classical superluminal signaling.

# \* \*\*Combinatorial Derivation of Born-Rule Correlations \& Tsirelson Saturation:\*\* Derives continuous SU(2) rotational transformations via Cayley–Klein matrix multiplication across discrete lattice edges and real invariant projection −i Tr\[(â·σ)U]. Partitioning the orientation domain into exact Lebesgue phase-space intervals Ω₊(a,b) ⊔ Ω₋(a,b) weighted by discrete bit-momentum flux conservation yields exact sin²(θ/2) and cos²(θ/2) coincidence probabilities, reproducing the singlet correlation E(a,b) = −cos(a − b) and saturating |S\_CHSH| = 2√2.

# \* \*\*Two-Boundary Consistency \& Bell's Theorem:\*\* Reconciles Bell's theorem with underlying network determinism via Hall's relaxed Bell inequality and Barrett–Gisin information bounds, demonstrating that the minimal setting-parameter mutual Shannon information (I\_min(λ; a,b) ≈ 0.04627 bits) arises from global two-boundary topological constraints on admissible histories and many-to-one macroscopic coarse-graining rather than unconstrained local forward evolution.

# \* \*\*Exact Relativistic No-Signaling, Multipartite Scaling \& Sub-Equilibration Bound:\*\* Proves parity symmetry of the conditional SU(2) torsion kernel ρ(U; a,b) = ρ(−U; a,b), guaranteeing exact marginal independence P(B = ±1 | a,b) = 1/2, extends the Cayley–Klein transfer calculus to N-party GHZ–MABK states with exponential scaling |⟨M\_N⟩| = 2^((N+1)/2), and predicts a falsifiable drop in Bell visibility (|S\_CHSH| < 2√2) if analyzer orientations are modulated faster than the soliton core equilibration timescale τ\_core = R\_sol / c.

# 

# \---

# 

# \## ⚙️ Simulation Architecture \& Numerical Diagnostics

# 

# \* \*\*Function:\*\* Executes importance-sampled Monte Carlo simulations (N = 10⁵ trajectories per analyzer setting) over the SU(2) orientation domain subject to the anti-phase two-boundary filament constraint (U₁ U₂† = −I) and flux-weighted threshold readouts, alongside analytical information-theoretic and multipartite MABK verification.

# \* \*\*Verification:\*\* Reproduces the exact singlet correlation curve E(θ) = −cos θ across θ ∈ \[0, π], verifies exact No-Signaling marginal invariance P(B = +1 | a,b) = 0.500 ± 0.002 across full analyzer sweeps a ∈ \[0, 2π] at fixed b = π/3, confirms I\_min(λ; a,b) ≈ 0.04627 bits at the Tsirelson bound |S\_CHSH| = 2√2 ≈ 2.8284, and validates N-party GHZ–MABK exponential scaling |⟨M\_N⟩| = 2^((N+1)/2) for N = 2,...,6.

# \* \*\*Outputs:\*\*

# &#x20; \* `TRACE\_Quantum\_Diagnostics.png` (High-resolution 300 DPI 4-panel diagnostic figure: (a) combinatorial singlet correlation vs. classical LHV bound, (b) minimal setting-parameter mutual information up to the Tsirelson bound, (c) exact No-Signaling marginal invariance, and (d) N-party GHZ–MABK exponential scaling).

# 

# \---

# 

# \## 📦 Requirements

# 

# \* Python ≥ 3.8

# \* `numpy >= 1.24.0`

# \* `matplotlib >= 3.7.0`

# 

# Install all dependencies via `pip`:

# 

# ```bash

# pip install numpy matplotlib

# ```

# 

# \---

# 

# \## 📜 Citation

# 

# If you use or verify this computational simulation suite in your research, please cite the TRACE manuscript:

# 

# ```bibtex

# @article{patel2026trace,

# &#x20; title   = {Topological Relational Ancestral Causal Entanglement (TRACE): Combinatorial Singlet Correlations, Tsirelson Bound Saturation, and Exact No-Signaling on Discrete Causal Networks},

# &#x20; author  = {Patel, Dev S.},

# &#x20; year    = {2026},

# &#x20; month   = {dec},

# &#x20; doi     = {10.5281/zenodo.24710204},

# &#x20; url     = {\[https://doi.org/10.5281/zenodo.24710204](https://doi.org/10.5281/zenodo.24710204)}

# }

# ```

# 

# \---

# 

# \## 📄 License

# 

# This project is open-source and distributed under the \[MIT License](LICENSE).

