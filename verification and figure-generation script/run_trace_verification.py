import numpy as np
import matplotlib.pyplot as plt

# ==============================================================================
# 1. CAYLEY-KLEIN TRANSFER (SPIN-1/2 & SPIN-1 PHOTONIC) + p=2 UNIQUENESS
# ==============================================================================
def cayley_klein_correlation(a, b, spin=0.5, n_steps=1000):
    theta = abs(a - b)
    angle_factor = 0.5 if spin == 0.5 else 1.0
    dphi = (angle_factor * theta) / n_steps
    T_step = np.array([
        [np.cos(dphi), -np.sin(dphi)],
        [np.sin(dphi),  np.cos(dphi)],
    ])
    T_total = np.linalg.matrix_power(T_step, n_steps)
    v_trans = T_total @ np.array([1.0, 0.0])
    w_match = v_trans[1] ** 2
    w_mismatch = v_trans[0] ** 2
    return (+1.0) * w_match + (-1.0) * w_mismatch

# Assert p=2 uniqueness at theta = pi/2: f_p(pi/2) = 2^(1 - p/2)
for p_test in [1.0, 1.5, 2.0, 2.5, 3.0]:
    f_val = abs(np.cos(np.pi / 4.0)) ** p_test + abs(np.sin(np.pi / 4.0)) ** p_test
    assert np.isclose(f_val, 2.0 ** (1.0 - p_test / 2.0), atol=1e-14)
    if p_test == 2.0:
        assert np.isclose(f_val, 1.0, atol=1e-14)
    else:
        assert not np.isclose(f_val, 1.0, atol=1e-6)

# Spin-1/2 CHSH saturation
S_spin12 = (
    cayley_klein_correlation(0.0, np.pi / 4.0, spin=0.5)
    - cayley_klein_correlation(0.0, 3.0 * np.pi / 4.0, spin=0.5)
    + cayley_klein_correlation(np.pi / 2.0, np.pi / 4.0, spin=0.5)
    + cayley_klein_correlation(np.pi / 2.0, 3.0 * np.pi / 4.0, spin=0.5)
)
assert np.isclose(abs(S_spin12), 2.0 * np.sqrt(2.0), atol=1e-12)

# Spin-1 Photonic CHSH saturation at halved optical angles (0, pi/4, pi/8, 3pi/8)
S_phot = (
    cayley_klein_correlation(0.0, np.pi / 8.0, spin=1.0)
    - cayley_klein_correlation(0.0, 3.0 * np.pi / 8.0, spin=1.0)
    + cayley_klein_correlation(np.pi / 4.0, np.pi / 8.0, spin=1.0)
    + cayley_klein_correlation(np.pi / 4.0, 3.0 * np.pi / 8.0, spin=1.0)
)
assert np.isclose(abs(S_phot), 2.0 * np.sqrt(2.0), atol=1e-12)

print("=== 1. CAYLEY-KLEIN TRANSFER & p=2 UNIQUENESS ===")
print(f"Spin-1/2 CHSH |S| : {abs(S_spin12):.8f} (Tsirelson: {2*np.sqrt(2):.8f})")
print(f"Spin-1   CHSH |S| : {abs(S_phot):.8f} (Optical halved angles)")

# ==============================================================================
# 2. HALL / BARRETT-GISIN MUTUAL INFORMATION & SUB-EQUILIBRATION THRESHOLD
# ==============================================================================
def minimal_mutual_info(S_target):
    p_bad = (4.0 - S_target) / 8.0
    p_good = (1.0 - p_bad) / 3.0
    probs = np.array([p_good, p_good, p_good, p_bad])
    probs = probs[probs > 0]
    return 2.0 + np.sum(probs * np.log2(probs))

I_min = minimal_mutual_info(2.0 * np.sqrt(2.0))
assert np.isclose(I_min, 0.0462739, atol=1e-6)

hbar_GeVs = 6.582119569e-25  # GeV*s
tau_core_min = hbar_GeVs / 3340.0  # Lambda_core = 3.34 TeV
tau_core_max = hbar_GeVs / 656.0   # Lambda_core = 0.656 TeV
crit_ratio = np.log(2.0 + np.sqrt(2.0))
assert np.isclose(2.0 * np.sqrt(2.0) * (1.0 - np.exp(-crit_ratio)), 2.0, atol=1e-14)

print("\n=== 2. HALL INFORMATION & CORE EQUILIBRATION THRESHOLD ===")
print(f"I_min(2*sqrt(2))  : {I_min:.6f} bits")
print(f"tau_core window   : [{tau_core_min:.2e}, {tau_core_max:.2e}] s")
print(f"tau_crit/tau_core : {crit_ratio:.6f} -> [{crit_ratio*tau_core_min:.2e}, {crit_ratio*tau_core_max:.2e}] s")

# ==============================================================================
# 3. PIECEWISE PHASE-SPACE & EXACT CONTINUOUS SU(2) BOUNDARY-FLUX KERNEL
# ==============================================================================
def monte_carlo_singlet(a_val, b_val, n_samples=500_000, rng=None):
    if rng is None:
        rng = np.random.default_rng(42)
    alpha, beta = min(a_val, b_val), max(a_val, b_val)
    delta = beta - alpha
    if delta <= np.pi:
        theta = delta
        m_start1, m_start2 = alpha + 0.5 * np.pi, alpha + 1.5 * np.pi
        mm_start1, mm_start2 = beta + 0.5 * np.pi, beta + 1.5 * np.pi
    else:
        theta = 2.0 * np.pi - delta
        m_start1, m_start2 = beta + 0.5 * np.pi, beta + 1.5 * np.pi
        mm_start1, mm_start2 = alpha + 0.5 * np.pi, alpha + 1.5 * np.pi

    u = rng.random(n_samples)
    is_match = u < np.sin(theta / 2.0) ** 2
    lam = np.empty(n_samples)

    n_m = np.sum(is_match)
    if n_m > 0:
        r_m = rng.random(n_m) * (2.0 * theta)
        lam[is_match] = np.where(r_m < theta, m_start1 + r_m, m_start2 + (r_m - theta)) % (2.0 * np.pi)

    n_mm = n_samples - n_m
    if n_mm > 0:
        w_mm = np.pi - theta
        r_mm = rng.random(n_mm) * (2.0 * w_mm)
        lam[~is_match] = np.where(r_mm < w_mm, mm_start1 + r_mm, mm_start2 + (r_mm - w_mm)) % (2.0 * np.pi)

    A_out = np.sign(np.cos(a_val - lam))
    B_out = -np.sign(np.cos(b_val - lam))
    return np.mean(A_out * B_out), np.mean(B_out == 1.0)

def su2_haar_flux_kernel_mc(a_hat, b_hat, n_samples=2_000_000, rng=None):
    if rng is None:
        rng = np.random.default_rng(123)
    # Uniform Haar sampling on SU(2) ~= S^3 via normalized 4D Gaussian quaternions
    q = rng.normal(size=(n_samples, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    u_vec = q[:, 1:]  # vector part u = sin(chi) * n_hat
    I_a = 2.0 * (u_vec @ a_hat)
    I_b = -2.0 * (u_vec @ b_hat)
    rho_flux = (3.0 * np.pi / 16.0) * (np.abs(I_a) + np.abs(I_b))
    A_out = np.sign(I_a)
    B_out = np.sign(I_b)
    norm_est = np.mean(rho_flux)
    E_est = np.mean(A_out * B_out * rho_flux)
    B_marg = np.mean(B_out * rho_flux)
    return norm_est, E_est, B_marg

rng = np.random.default_rng(42)
E_mc, P_B1 = monte_carlo_singlet(0.2, 0.2 + np.pi / 3.0, n_samples=500_000, rng=rng)
assert np.isclose(E_mc, -np.cos(np.pi / 3.0), atol=5e-3)
assert np.isclose(P_B1, 0.5, atol=5e-3)

a_hat = np.array([1.0, 0.0, 0.0])
theta_su2 = np.pi / 3.0
b_hat = np.array([np.cos(theta_su2), np.sin(theta_su2), 0.0])
norm_su2, E_su2, B_su2 = su2_haar_flux_kernel_mc(a_hat, b_hat, n_samples=2_000_000, rng=rng)
assert np.isclose(norm_su2, 1.0, atol=3e-3)
assert np.isclose(E_su2, -np.dot(a_hat, b_hat), atol=5e-3)
assert np.isclose(B_su2, 0.0, atol=5e-3)

print("\n=== 3. CONTINUOUS SU(2) BOUNDARY-FLUX KERNEL (HAAR MONTE CARLO) ===")
print(f"Normalization <rho_flux> : {norm_su2:.5f} (Exact: 1.00000)")
print(f"Singlet E(a_hat, b_hat)  : {E_su2:.5f} (Exact: {-np.dot(a_hat, b_hat):.5f})")
print(f"Antipodal Marginal <B>   : {B_su2:+.5f} (Exact: 0.00000)")

# ==============================================================================
# 4. NON-MAXIMALLY ENTANGLED STATES: TILTED CHSH & HARDY'S PARADOX
# ==============================================================================
def asymmetric_C(a, b, gamma):
    Ta = np.array([[np.cos(a / 2.0), -np.sin(a / 2.0)], [np.sin(a / 2.0), np.cos(a / 2.0)]])
    Tb = np.array([[np.cos(b / 2.0), -np.sin(b / 2.0)], [np.sin(b / 2.0), np.cos(b / 2.0)]])
    Mg = np.array([[0.0, np.cos(gamma)], [-np.sin(gamma), 0.0]])
    return Ta.T @ Mg @ Tb

def asymmetric_observables(a, b, gamma):
    C = asymmetric_C(a, b, gamma)
    P = C ** 2  # [[P++, P+-], [P-+, P--]]
    assert np.isclose(np.sum(P), 1.0, atol=1e-14)
    A_avg = (P[0, 0] + P[0, 1]) - (P[1, 0] + P[1, 1])
    B_avg = (P[0, 0] + P[1, 0]) - (P[0, 1] + P[1, 1])
    E_ab = P[0, 0] + P[1, 1] - P[0, 1] - P[1, 0]
    return P, A_avg, B_avg, E_ab

# Tilted CHSH verification across alpha in {0.5, 1.0, 1.5}
print("\n=== 4. NON-MAXIMALLY ENTANGLED: TILTED CHSH & HARDY'S PARADOX ===")
for alpha in [0.5, 1.0, 1.5]:
    cos2g = alpha * np.sqrt(2.0 / (4.0 + alpha ** 2))
    gamma = 0.5 * np.arccos(cos2g)
    mu = np.arctan(np.sin(2.0 * gamma))
    a0, a1 = 0.0, np.pi / 2.0
    b0, b1 = np.pi + mu, np.pi - mu
    _, A0_avg, B0_avg, E00 = asymmetric_observables(a0, b0, gamma)
    _, _, B0_avg_alt, E10 = asymmetric_observables(a1, b0, gamma)
    _, _, _, E01 = asymmetric_observables(a0, b1, gamma)
    _, _, _, E11 = asymmetric_observables(a1, b1, gamma)
    # Assert exact No-Signaling with non-zero marginal <B>
    assert np.isclose(B0_avg, B0_avg_alt, atol=1e-14)
    assert np.isclose(B0_avg, -np.cos(2.0 * gamma) * np.cos(b0), atol=1e-14)
    I_val = alpha * A0_avg + E00 + E01 + E10 - E11
    I_exact = np.sqrt(8.0 + 2.0 * alpha ** 2)
    assert np.isclose(I_val, I_exact, atol=1e-13)
    print(f"Tilted CHSH (alpha={alpha:.1f}) : I_max = {I_val:.6f} (Exact: {I_exact:.6f}, LHV: {2+alpha:.1f})")

# Hardy's Paradox verification at sin(2*gamma) = 3 - sqrt(5)
gamma_H = 0.5 * np.arcsin(3.0 - np.sqrt(5.0))
t_H = np.tan(gamma_H)
a1_H = 2.0 * np.arctan(t_H ** (-0.5))
b1_H = 2.0 * np.arctan(t_H ** (0.5))
a0_H = 2.0 * np.arctan(-(t_H ** (-1.5)))
b0_H = 2.0 * np.arctan(-(t_H ** (1.5)))

P_a0b1, _, _, _ = asymmetric_observables(a0_H, b1_H, gamma_H)
P_a1b0, _, _, _ = asymmetric_observables(a1_H, b0_H, gamma_H)
P_a1b1, _, _, _ = asymmetric_observables(a1_H, b1_H, gamma_H)
P_a0b0, _, _, _ = asymmetric_observables(a0_H, b0_H, gamma_H)

assert np.isclose(P_a0b1[0, 1], 0.0, atol=1e-14)
assert np.isclose(P_a1b0[1, 0], 0.0, atol=1e-14)
assert np.isclose(P_a1b1[0, 0], 0.0, atol=1e-14)
P_hardy_exact = (5.0 * np.sqrt(5.0) - 11.0) / 2.0
assert np.isclose(P_a0b0[0, 0], P_hardy_exact, atol=1e-14)
print(f"Hardy's Paradox Max     : P_Hardy = {P_a0b0[0, 0]:.6f} (Exact: {P_hardy_exact:.6f})")

# ==============================================================================
# 5. RECURSIVE N-PARTY GHZ-MABK & W-STATE CONCURRENCE
# ==============================================================================
def mabk_ghz_expectation(N):
    def eval_poly(n):
        if n == 2:
            M_2 = {(0, 0): 1.0, (0, 1): 1.0, (1, 0): 1.0, (1, 1): -1.0}
            Mp_2 = {(1, 1): 1.0, (1, 0): 1.0, (0, 1): 1.0, (0, 0): -1.0}
            return M_2, Mp_2
        M_prev, Mp_prev = eval_poly(n - 1)
        M_curr, Mp_curr = {}, {}
        for seq, c in M_prev.items():
            for bit, sgn in ((0, +1.0), (1, +1.0)):
                k = seq + (bit,)
                M_curr[k] = M_curr.get(k, 0.0) + 0.5 * c * sgn
        for seq, c in Mp_prev.items():
            for bit, sgn in ((0, +1.0), (1, -1.0)):
                k = seq + (bit,)
                M_curr[k] = M_curr.get(k, 0.0) + 0.5 * c * sgn
        for seq, c in M_curr.items():
            swapped = tuple(1 - b for b in seq)
            Mp_curr[swapped] = Mp_curr.get(swapped, 0.0) + c
        return M_curr, Mp_curr

    M_N, _ = eval_poly(N)
    shifts = np.linspace(0.0, 2.0 * np.pi, 10000, endpoint=False)
    return max(
        abs(sum(c * np.cos(sum(0.0 if b == 0 else np.pi / 2.0 for b in seq) + sh)
                for seq, c in M_N.items()))
        for sh in shifts
    )

def w_state_concurrence(N):
    rho = np.zeros((4, 4), dtype=complex)
    rho[0, 0] = (N - 2.0) / N
    psi_p = np.array([0.0, 1.0, 1.0, 0.0]) / np.sqrt(2.0)
    rho += (2.0 / N) * np.outer(psi_p, psi_p.conj())
    sy = np.array([[0.0, -1j], [1j, 0.0]])
    sy_sy = np.kron(sy, sy)
    rho_tilde = sy_sy @ rho.conj() @ sy_sy
    eigs = np.sort(np.sqrt(np.maximum(0.0, np.real(np.linalg.eigvals(rho @ rho_tilde)))))[::-1]
    return max(0.0, eigs[0] - eigs[1] - eigs[2] - eigs[3])

print("\n=== 5. N-PARTY GHZ-MABK & W-STATE CONCURRENCE ===")
N_list = np.array([2, 3, 4, 5, 6])
M_vals = []
for n in N_list:
    val = mabk_ghz_expectation(int(n))
    M_vals.append(val)
    assert np.isclose(val, 2.0 ** ((n + 1) / 2.0), atol=1e-4)
    c_w = w_state_concurrence(int(n))
    assert np.isclose(c_w, 2.0 / n, atol=1e-13)
    print(f"N={n} | GHZ-MABK |<M_N>| = {val:.6f} (Exact: {2**((n+1)/2):.6f}) | W_N Concurrence = {c_w:.6f}")

# ==============================================================================
# 6. GENERATE CLEAN ACRONYM-FREE 4-PANEL PUBLICATION FIGURE
# ==============================================================================
fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=300)

# Panel (a): Singlet Correlation vs LHV Bound
thetas = np.linspace(0, np.pi, 120)
E_ck = [cayley_klein_correlation(0.0, th, spin=0.5) for th in thetas]
E_lhv = -1.0 + 2.0 * thetas / np.pi
mc_thetas = np.linspace(0.05, np.pi - 0.05, 14)
E_mc_pts = [monte_carlo_singlet(0.1, 0.1 + th, n_samples=80_000, rng=rng)[0] for th in mc_thetas]

axs[0, 0].plot(thetas, E_ck, color="#0d8585", lw=2.2, label=r"Cayley–Klein $E(\theta)=-\cos\theta$")
axs[0, 0].plot(thetas, E_lhv, "--", color="#596b80", lw=1.8, label="Classical LHV Linear Bound")
axs[0, 0].scatter(mc_thetas, E_mc_pts, color="#bf1a26", s=26, zorder=4, label="Monte Carlo DAG Sampling")
axs[0, 0].set_xlabel(r"Relative Analyzer Angle $\theta = |a - b|$ [rad]")
axs[0, 0].set_ylabel(r"Spin Correlation $E(\theta)$")
axs[0, 0].set_title("(a) Combinatorial Singlet vs. LHV Bound", fontweight="bold")
axs[0, 0].set_xticks([0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi])
axs[0, 0].set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])
axs[0, 0].grid(True, alpha=0.3)
axs[0, 0].legend(fontsize=8.5, loc="upper left")

# Panel (b): Minimal Mutual Information vs CHSH Violation
S_vals = np.linspace(2.0, 2.0 * np.sqrt(2.0), 150)
I_vals = [minimal_mutual_info(s) for s in S_vals]
axs[0, 1].plot(S_vals, I_vals, color="#1a4da6", lw=2.2)
axs[0, 1].scatter([2.0 * np.sqrt(2.0)], [I_min], color="#bf1a26", s=45, zorder=5)
axs[0, 1].annotate(
    rf"Tsirelson ($2\sqrt{{2}}$, {I_min:.5f} bits)",
    xy=(2.0 * np.sqrt(2.0), I_min), xytext=(2.25, 0.036),
    arrowprops=dict(arrowstyle="->", color="#bf1a26"), fontsize=8.5, color="#bf1a26",
)
axs[0, 1].set_xlabel(r"CHSH Non-Locality Parameter $|S_{\mathrm{CHSH}}|$")
axs[0, 1].set_ylabel(r"Minimal Mutual Info $I_{\min}(\lambda; a,b)$ [bits]")
axs[0, 1].set_title("(b) Setting-Parameter Mutual Information", fontweight="bold")
axs[0, 1].grid(True, alpha=0.3)

# Panel (c): No-Signaling Marginal Invariance across Alice's Settings
a_sweep = np.linspace(0.05, 2.0 * np.pi - 0.05, 24)
b_fixed = np.pi / 3.0
P_B_sweep = [monte_carlo_singlet(av, b_fixed, n_samples=100_000, rng=rng)[1] for av in a_sweep]
axs[1, 0].axhline(0.5, color="#0d8585", lw=2.0, label=r"Exact Theory $P(B=+1 \mid a,b) = 0.500$")
axs[1, 0].plot(a_sweep, P_B_sweep, "o-", color="#bf1a26", ms=4.5, lw=1.2, label="Monte Carlo Marginal ($N=10^5$)")
axs[1, 0].set_ylim(0.485, 0.515)
axs[1, 0].set_xlabel(r"Alice's Analyzer Setting $a$ [rad] (Fixed $b = \pi/3$)")
axs[1, 0].set_ylabel(r"Bob's Marginal $P(B = +1 \mid a,b)$")
axs[1, 0].set_title("(c) Exact No-Signaling Marginal Invariance", fontweight="bold")
axs[1, 0].grid(True, alpha=0.3)
axs[1, 0].legend(fontsize=8.5, loc="upper right")

# Panel (d): N-Party GHZ-MABK Scaling
axs[1, 1].plot(N_list, M_vals, "s-", color="#0d8585", lw=2.2, ms=6, label=r"Relational DAG / QM $|\langle\mathcal{M}_N\rangle| = 2^{(N+1)/2}$")
axs[1, 1].axhline(2.0, linestyle="--", color="#596b80", lw=1.8, label=r"Classical LHV Ceiling $|\mathcal{M}_N|_{\mathrm{LHV}} \leq 2$")
axs[1, 1].set_xlabel(r"Number of Entangled Parties $N$")
axs[1, 1].set_ylabel(r"MABK Bell Operator $|\langle\mathcal{M}_N\rangle|$")
axs[1, 1].set_title("(d) $N$-Party GHZ–MABK Exponential Scaling", fontweight="bold")
axs[1, 1].set_xticks(N_list)
axs[1, 1].grid(True, alpha=0.3)
axs[1, 1].set_ylim(0.0, 12.8)
axs[1, 1].legend(fontsize=8.5, loc="upper left")

plt.tight_layout()
plt.savefig("TRACE_Quantum_Diagnostics.png", dpi=300, bbox_inches="tight")
print("\n[PASS] All algebraic, SU(2) Haar MC, Tilted CHSH, Hardy, MABK, and W_N assertions passed.")
print("[SAVED] TRACE_Quantum_Diagnostics.png")