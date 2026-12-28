# dp-monitoring-eq13-note# Note on Pure DP Monitoring and Unconditional Negativity in Gravitationally Induced Entanglement

> **Status:** Unreviewed independent technical note and numerical verification draft (December 2026). This repository is **not** a peer-reviewed publication.  
> **AI Assistance Disclosure:** Large language model tools were used to assist with literature cross-checking, symbolic/numerical code drafting, and formatting. All mathematical steps and numerical outputs listed below were verified via Python/NumPy execution.

## Overview

This repository accompanies `technical_note_fvm_eq13.pdf`, a concise technical comment examining the claim in **Feng, Vedral, and Marletto** (*Phys. Rev. D* **113**, 104055, 2026; `arXiv:2503.19774v3`) that the pure stochastic-master-equation (SME) monitoring part of the Diósi–Penrose (DP) model—without gravitational backaction ($\hat{V}_G$)—generates first-order unconditional entanglement.

Diagonalizing the partial transpose of the averaged pure-monitoring master equation in the Bell/Hadamard basis $\{\vert{}++\rangle, \vert{}+-\rangle, \vert{}-+\rangle, \vert{}--\rangle\}$ yields the three eigenvalues in the zero-eigenspace orthogonal to $\vert{}++\rangle$ (up to the overall positive prefactor set by the dissipator convention):

$$\lambda_1 = 0, \qquad \lambda_{2,3} = \big[\tilde{f}(0) - \tilde{f}(a)\big] \pm \frac{1}{2}\big[\tilde{f}(\vert{}d-a\vert{}) + \tilde{f}(d+a) - 2\tilde{f}(d)\big]$$

where $\tilde{f}(z) = \mathrm{erf}(z / 2\sigma)/z$ for $z \neq 0$ and $\tilde{f}(0) = (\sigma\sqrt{\pi})^{-1}$. Rewriting $\tilde{f}(r)$ in Fourier space with positive spectral weight $w(\mathbf{k}) = \frac{4\pi e^{-\sigma^2 k^2}}{(2\pi)^3 k^2} > 0$ gives:

$$\lambda_{2,3} = \int d^3k \, w(\mathbf{k})\big(1 - \cos(k_x a)\big)\big(1 \mp \cos(k_x d)\big) \ge 0$$

for all $a, d, \sigma > 0$. Because negativity sums only *negative* eigenvalues of $\rho^{T_2}(t)$, the expression attributed to Eq. (13) corresponds to a non-negative eigenvalue ($\lambda_2$) rather than a negativity witness. Physically, a positive-semidefinite position-dephasing matrix ($J \succeq 0$) acts as a convex mixture of local random phase unitaries, so unconditional entanglement requires gravitational backaction/feedback ($S_{AB} \neq 0$), consistent with Angeli & Carlesso (*Phys. Rev. D* **112**, 024047, 2025) and Layton & Panella (`arXiv:2612.39828`).

The companion script also reproduces benchmark tests for Markovian interleaved plates, non-Markovian Ornstein–Uhlenbeck (OU) colored noise, causal cross-term retardation, and the local environmental dephasing discriminator window:

$$2(\sqrt{2}-1)\,\vert{}S_{AB}\vert{} < \gamma_{\text{env}} < 2.0\,\vert{}S_{AB}\vert{} \quad \big(\approx 0.8284\,\vert{}S_{AB}\vert{} < \gamma_{\text{env}} < 2.0\,\vert{}S_{AB}\vert{}\big)$$

## Repository Structure

- `README.md` — Project overview, mathematical summary, reproduction instructions, and verification results.
- `technical_note_fvm_eq13.pdf` — Draft technical note detailing the analytic derivation, Fourier positivity proof, and numerical checks.
- `verify_dp_audit.py` — Standalone Python/NumPy script reproducing all benchmark cases, the noise-window scan, and pure-dephasing partial-transpose eigenvalue checks.

## How to Reproduce

The verification script requires only `numpy` (no `qutip` installation needed) and runs in Google Colab or locally in under a second:

```bash
pip install numpy
python verify_dp_audit.py
```

## Recorded Numerical Verification Outputs

### 1. Benchmark Comparison ($S_{AB} = 1.0$, $\vert{}S_A / S_{AB}\vert{} = 1.025$)

| Case | Initial Slope $\dot{\mathcal{N}}(0^+)/\vert{}S_{AB}\vert{}$ | $\mathcal{N}_{\max}$ | $t_{\text{peak}}$ |
| :--- | :---: | :---: | :---: |
| Unitary Quantum Gravity ($J = 0$) | `2.0000` | `0.50000` | `0.393` |
| Markovian DP ($\tau = 0$) | `0.7784` | `0.07184` | `0.174` |
| OU Colored-Noise DP ($\tau_c S_{AB} = 0.2$, instantaneous $S_{AB}$) | `1.9999` | `0.18985` | `0.205` |
| Retarded Cross-Term DP ($\tau_{\text{ret}} S_{AB} = 0.05$) | `0.0000` | `0.00000` | `0.000` |
| Pure Monitoring / SME ($S_{AB} = 0$) | `0.0000` | `0.00000` | `0.000` |

### 2. Local Environmental Noise-Window Discriminator (Ideal Interleaved Plates: $J_A = J_B = 2.0$, $J_{AB} = -2.0$, $S_{AB} = 1.0$)

| $\gamma_{\text{env}} / |S_{AB}|$ | Markovian DP $\mathcal{N}_{\max}$ | Unitary QG $\mathcal{N}_{\max}$ |
| :---: | :---: | :---: |
| `0.5000` | `0.01685` | `0.23304` |
| `0.7800` | `0.00098` | `0.14995` |
| `0.8284` | `0.00000` | `0.13843` |
| `1.0000` | `0.00000` | `0.10276` |
| `1.5000` | `0.00000` | `0.03285` |
| `1.9900` | `0.00000` | `0.00011` |
| `2.0500` | `0.00000` | `0.00000` |

### 3. Pure Position-Dephasing Partial-Transpose Check ($S_{AB} = 0$, $J \succeq 0$)

For $t \in \{0.001, 0.01, 0.1, 0.5, 1.0\}$, the minimum eigenvalues of $\rho^{T_2}(t)$ are:

`[8.17e-06, 0.0004995, 0.00495033, 0.02379065, 0.04531731]`

All values are non-negative, confirming zero unconditional entanglement under pure position dephasing.

## Scope & Caveats

- This note audits the published expressions of Feng, Vedral, and Marletto (`arXiv:2503.19774v3` / *Phys. Rev. D* **113**, 104055) under the idealized qubitized, constant-position ($H_{\text{kin}} = 0$) limit.
- The interleaved-plate result by Layton & Panella (`arXiv:2612.39828`) is a recent preprint (submitted 23 December 2026) and has not yet completed journal peer review.
- Comments, corrections, and independent reproductions are welcome via GitHub Issues.

## References

1. T. Feng, V. Vedral, and C. Marletto, *Collapse-based models for gravity do not violate the entanglement-based witness of nonclassicality*, **Phys. Rev. D 113, 104055** (2026). DOI: [`10.1103/83rl-nygv`](https://doi.org/10.1103/83rl-nygv) | [`arXiv:2503.19774`](https://arxiv.org/abs/2503.19774) (v3: 16 Apr 2026)
2. D. Trillo and M. Navascués, *The Diósi-Penrose model of classical gravity predicts gravitationally induced entanglement*, **Phys. Rev. D 111, L121101** (2025). DOI: [`10.1103/PhysRevD.111.L121101`](https://doi.org/10.1103/PhysRevD.111.L121101) | [`arXiv:2411.02287`](https://arxiv.org/abs/2411.02287) (v2: 12 Jun 2025)
3. O. Angeli and M. Carlesso, *Entanglement in Markovian hybrid classical-quantum theories of gravity*, **Phys. Rev. D 112, 024047** (2025). DOI: [`10.1103/jzht-fbwt`](https://doi.org/10.1103/jzht-fbwt) | [`arXiv:2501.16253`](https://arxiv.org/abs/2501.16253) (v3: 5 Feb 2026)
4. I. Layton and E. Panella, *Entanglement on a plate, served by classical gravity*, preprint [`arXiv:2612.39828`](https://arxiv.org/abs/2612.39828) (submitted 23 Dec 2026; 22 pages, 1 figure).
