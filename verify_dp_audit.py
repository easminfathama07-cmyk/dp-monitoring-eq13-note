import numpy as np

# === বেসিস: |00>, |01>, |10>, |11> ===
z1 = np.array([1.0, 1.0, -1.0, -1.0])
z2 = np.array([1.0, -1.0, 1.0, -1.0])
z1z2 = z1 * z2

# প্রাথমিক স্টেট |++><++|
rho0 = np.full((4, 4), 0.25, dtype=complex)

def partial_transpose_B(rho):
    """দ্বিতীয় কিউবিটের (B) ওপর পার্শিয়াল ট্রান্সপোজ"""
    return rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)

def negativity(rho):
    evals = np.linalg.eigvalsh(partial_transpose_B(rho))
    return -np.sum(evals[evals < 0.0])

def evolve_rho(t, int_S_AB, int_JA, int_JB, int_JAB):
    """
    কমিউটিং Z1, Z2 মাস্টার সমীকরণের নির্ভুল বিশ্লেষণাত্মক সমাধান:
    d(rho)/dt = -i [2*S_AB(t)*Z1*Z2, rho]
                - 0.5 * sum J_ij(t) [Z_j, [Z_i, rho]]
    """
    rho = np.empty((4, 4), dtype=complex)
    for a in range(4):
        for b in range(4):
            dz1 = z1[a] - z1[b]
            dz2 = z2[a] - z2[b]
            phase = -2.0j * int_S_AB * (z1z2[a] - z1z2[b])
            damp = -0.5 * (
                int_JA * dz1 * dz1
                + int_JB * dz2 * dz2
                + 2.0 * int_JAB * dz1 * dz2
            )
            rho[a, b] = rho0[a, b] * np.exp(phase + damp)
    return rho

def run_benchmark(name, S_AB, JA, JB, JAB, mode="markov", tau_c=0.2, tau_ret=0.05, gamma_env=0.0):
    t_grid = np.linspace(0.0, 1.0, 2001)
    dt_slope = 1e-5

    def integrals(t):
        JA_tot = JA + gamma_env
        JB_tot = JB + gamma_env
        if mode == "markov":
            return S_AB * t, JA_tot * t, JB_tot * t, JAB * t
        elif mode == "ou":
            # J_eff(t) = J * (1 - exp(-t/tau_c)) => integral = J * (t - tau_c*(1 - exp(-t/tau_c)))
            mem = t - tau_c * (1.0 - np.exp(-t / tau_c))
            return S_AB * t, JA * mem + gamma_env * t, JB * mem + gamma_env * t, JAB * mem
        elif mode == "retarded":
            t_eff = max(0.0, t - tau_ret)
            return S_AB * t_eff, JA_tot * t, JB_tot * t, JAB * t_eff
        else:
            raise ValueError("Unknown mode")

    negs = [negativity(evolve_rho(t, *integrals(t))) for t in t_grid]
    n_max = float(np.max(negs))
    t_peak = float(t_grid[int(np.argmax(negs))])

    # প্রাথমিক ঢাল dN/dt (t -> 0+)
    slope = (negativity(evolve_rho(dt_slope, *integrals(dt_slope))) - negativity(rho0)) / dt_slope
    return slope, n_max, t_peak

# === ১) রিপোর্টের ৪টি বেঞ্চমার্ক যাচাই ===
print("=== ১) রিপোর্টের বেঞ্চমার্ক তুলনা (S_AB = 1.0, |S_A/S_AB| = 1.025) ===")
print(f"{'কেস':<35} | {'প্রাথমিক ঢাল':>12} | {'N_max':>8} | {'t_peak':>7}")
print("-" * 72)

cases = [
    ("ইউনিটারি QG (J=0)",             1.0, 0.00, 0.00,  0.00, "markov",   0.0, 0.0),
    ("মার্কভিয়ান DP (tau=0)",         1.0, 2.05, 2.05, -2.00, "markov",   0.0, 0.0),
    ("OU কালার্ড নয়েজ DP (tau_c=0.2)", 1.0, 2.05, 2.05, -2.00, "ou",       0.2, 0.0),
    ("রিটার্ডেড DP (tau_ret=0.05)",     1.0, 2.05, 2.05, -2.00, "retarded", 0.0, 0.05),
    ("বিশুদ্ধ SME (S_AB=0)",           0.0, 2.05, 2.05, -2.00, "markov",   0.0, 0.0),
]

for label, s, ja, jb, jab, mode, tc, tr in cases:
    slope, nmax, tp = run_benchmark(label, s, ja, jb, jab, mode=mode, tau_c=tc, tau_ret=tr)
    print(f"{label:<35} | {slope:12.4f} | {nmax:8.5f} | {tp:7.3f}")

# === ২) নয়েজ-উইন্ডো ডিসক্রিমিনেটর যাচাই ===
print("\n=== ২) নয়েজ-উইন্ডো ডিসক্রিমিনেটর (আদর্শ ইন্টারলিভ্ড প্লেট: J_A=J_B=2.0, J_AB=-2.0) ===")
print(f"{'gamma_env / |S_AB|':<20} | {'DP N_max':>10} | {'QG N_max':>10}")
print("-" * 46)
for g in [0.50, 0.78, 0.8284, 0.85, 1.00, 1.50, 1.99, 2.05]:
    _, dp_n, _ = run_benchmark("DP", 1.0, 2.0, 2.0, -2.0, gamma_env=g)
    _, qg_n, _ = run_benchmark("QG", 1.0, 0.0, 0.0,  0.0, gamma_env=g)
    print(f"{g:<20.4f} | {dp_n:10.5f} | {qg_n:10.5f}")

# === ৩) Feng-Vedral-Marletto Eq. (13) বিশুদ্ধ মনিটরিং চেক ===
print("\n=== ৩) বিশুদ্ধ পজিশন-ডিফেজিং (S_AB=0, J>=0) এ ঋণাত্মক আইগেনভ্যালু চেক ===")
evals_min = []
for t in [0.001, 0.01, 0.1, 0.5, 1.0]:
    rho_t = evolve_rho(t, 0.0, 2.05*t, 2.05*t, -2.0*t)
    ev = np.linalg.eigvalsh(partial_transpose_B(rho_t)).min()
    evals_min.append(ev)
print("সর্বনিম্ন আংশিক-ট্রান্সপোজ আইগেনভ্যালুসমূহ:", [round(float(x), 8) for x in evals_min])
print("সবই অ-ঋণাত্মক (এনট্যাঙ্গলমেন্ট শূন্য)? ->", all(x >= -1e-12 for x in evals_min))
