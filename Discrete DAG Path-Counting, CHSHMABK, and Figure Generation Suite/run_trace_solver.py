import numpy as np
import matplotlib.pyplot as plt

def cayley_klein_correlation(a, b, n_steps=1000):
    theta = abs(a - b)
    dtheta = theta / n_steps
    T_step = np.array([[np.cos(dtheta / 2.0), -np.sin(dtheta / 2.0)],
                       [np.sin(dtheta / 2.0),  np.cos(dtheta / 2.0)]])
    T_total = np.linalg.matrix_power(T_step, n_steps)
    v_A0 = np.array([1.0, 0.0])
    v_trans = T_total @ v_A0
    w_match = v_trans[1]**2      # sin^2(theta/2)
    w_mismatch = v_trans[0]**2   # cos^2(theta/2)
    return (+1.0) * w_match + (-1.0) * w_mismatch

def minimal_mutual_info(S_target):
    p_bad = (4.0 - S_target) / 8.0
    p_good = (1.0 - p_bad) / 3.0
    probs = np.array([p_good, p_good, p_good, p_bad])
    probs = probs[probs > 0]
    H_cond = -np.sum(probs * np.log2(probs))
    return 2.0 - H_cond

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
    is_match = u < np.sin(theta / 2.0)**2
    lam = np.empty(n_samples)

    n_m = np.sum(is_match)
    if n_m > 0:
        r_m = rng.random(n_m) * (2.0 * theta)
        lam[is_match] = np.where(r_m < theta,
                                 m_start1 + r_m,
                                 m_start2 + (r_m - theta)) % (2.0 * np.pi)

    n_mm = n_samples - n_m
    if n_mm > 0:
        w_mm = np.pi - theta
        r_mm = rng.random(n_mm) * (2.0 * w_mm)
        lam[~is_match] = np.where(r_mm < w_mm,
                                  mm_start1 + r_mm,
                                  mm_start2 + (r_mm - w_mm)) % (2.0 * np.pi)

    A_out = np.sign(np.cos(a_val - lam))
    B_out = -np.sign(np.cos(b_val - lam))
    return np.mean(A_out * B_out), np.mean(B_out == 1.0)

def mabk_ghz_expectation(N):
    def eval_poly(n):
        if n == 2:
            # Exact CHSH base case: M_2 = A1*A2 + A1*A'2 + A'1*A2 - A'1*A'2
            M_2 = {(0, 0): 1.0, (0, 1): 1.0, (1, 0): 1.0, (1, 1): -1.0}
            Mp_2 = {(1, 1): 1.0, (1, 0): 1.0, (0, 1): 1.0, (0, 0): -1.0}
            return M_2, Mp_2

        M_prev, Mp_prev = eval_poly(n - 1)
        M_curr, Mp_curr = {}, {}

        # M_n = 0.5 * M_{n-1} * (A_n + A'_n) + 0.5 * M'_{n-1} * (A_n - A'_n)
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

# --- Execute Numerical Verification ---
a, ap = 0.0, np.pi / 2.0
b, bp = np.pi / 4.0, 3.0 * np.pi / 4.0
S_chsh = (cayley_klein_correlation(a, b) - cayley_klein_correlation(a, bp)
          + cayley_klein_correlation(ap, b) + cayley_klein_correlation(ap, bp))
print(f"CHSH |S|: {abs(S_chsh):.6f} (Tsirelson: {2*np.sqrt(2):.6f})")

I_min = minimal_mutual_info(2.0 * np.sqrt(2.0))
print(f"Minimal Mutual Information I_min: {I_min:.5f} bits")

rng = np.random.default_rng(42)
E_mc, P_B1 = monte_carlo_singlet(0.2, 0.2 + np.pi / 3.0, n_samples=500_000, rng=rng)
print(f"Sampled E(a,b): {E_mc:.5f}, Exact: {-np.cos(np.pi/3.0):.5f}")
print(f"No-Signaling Marginal P(B=+1 | a,b): {P_B1:.5f}")

for N in [2, 3, 4, 5, 6]:
    print(f"N={N} Recursive GHZ-MABK Bound |M_N|: {mabk_ghz_expectation(N):.6f}")

# --- Generate 4-Panel Publication Figure ---
fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=300)

# Panel (a): Singlet Correlation vs LHV Bound
thetas = np.linspace(0, np.pi, 120)
E_ck = [cayley_klein_correlation(0.0, th) for th in thetas]
E_lhv = -1.0 + 2.0 * thetas / np.pi
mc_thetas = np.linspace(0.05, np.pi - 0.05, 14)
E_mc_pts = [monte_carlo_singlet(0.1, 0.1 + th, n_samples=80_000, rng=rng)[0] for th in mc_thetas]

axs[0, 0].plot(thetas, E_ck, color="#0d8585", lw=2.2, label=r"TRACE Cayley-Klein $E(\theta)=-\cos\theta$")
axs[0, 0].plot(thetas, E_lhv, "--", color="#596b80", lw=1.8, label="Classical LHV Linear Bound")
axs[0, 0].scatter(mc_thetas, E_mc_pts, color="#bf1a26", s=26, zorder=4, label="Monte Carlo DAG Sampling")
axs[0, 0].set_xlabel(r"Relative Analyzer Angle $\theta = |a - b|$ [rad]")
axs[0, 0].set_ylabel(r"Spin Correlation $E(\theta)$")
axs[0, 0].set_title("(a) Combinatorial Singlet vs. LHV Bound", fontweight="bold")
axs[0, 0].set_xticks([0, np.pi/4, np.pi/2, 3*np.pi/4, np.pi])
axs[0, 0].set_xticklabels(["0", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])
axs[0, 0].grid(True, alpha=0.3)
axs[0, 0].legend(fontsize=8.5, loc="upper left")

# Panel (b): Minimal Mutual Information vs CHSH Violation
S_vals = np.linspace(2.0, 2.0 * np.sqrt(2.0), 150)
I_vals = [minimal_mutual_info(s) for s in S_vals]
axs[0, 1].plot(S_vals, I_vals, color="#1a4da6", lw=2.2)
axs[0, 1].scatter([2.0 * np.sqrt(2.0)], [I_min], color="#bf1a26", s=45, zorder=5)
axs[0, 1].annotate(rf"Tsirelson ($2\sqrt{{2}}$, {I_min:.5f} bits)",
                   xy=(2.0 * np.sqrt(2.0), I_min), xytext=(2.25, 0.036),
                   arrowprops=dict(arrowstyle="->", color="#bf1a26"), fontsize=8.5, color="#bf1a26")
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
N_list = np.array([2, 3, 4, 5, 6])
M_vals = np.array([mabk_ghz_expectation(int(n)) for n in N_list])
axs[1, 1].plot(N_list, M_vals, "s-", color="#0d8585", lw=2.2, ms=6, label=r"TRACE / QM $|\langle\mathcal{M}_N\rangle| = 2^{(N+1)/2}$")
axs[1, 1].axhline(2.0, linestyle="--", color="#596b80", lw=1.8, label=r"Classical LHV Ceiling $|\mathcal{M}_N|_{\mathrm{LHV}} \leq 2$")
axs[1, 1].set_xlabel(r"Number of Entangled Parties $N$")
axs[1, 1].set_ylabel(r"MABK Bell Operator $|\langle\mathcal{M}_N\rangle|$")
axs[1, 1].set_title("(d) $N$-Party GHZ-MABK Exponential Scaling", fontweight="bold")
axs[1, 1].set_xticks(N_list)
axs[1, 1].grid(True, alpha=0.3)
axs[1, 1].set_ylim(0.0, 12.8)
axs[1, 1].legend(fontsize=8.5, loc="upper left")

plt.tight_layout()
plt.savefig("TRACE_Quantum_Diagnostics.png", dpi=300, bbox_inches="tight")