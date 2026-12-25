# PC-14511 Audit, Derivation, and Identifiability Analysis

## 1. Problem Scope and Solver Lineage

`PC-14511` asks which combinations of $(T_*, H_* R_*, K, v_w)$ can be constrained by LISA from a stochastic gravitational-wave background produced by plasma motion in a first-order phase transition near the electroweak scale, accounting for resolved amplitudes/breaks, plasma spectrum uncertainty, compact-binary foregrounds, and instrument noise.

The archived simulation dataset is an exploratory, **source-only** $2\times 2\times 2$ factorial grid on $N=192^3$ periodic boxes ($\Delta x = 1$, $\Delta t = 0.25$, $d_{\mathrm{wall}} = 1.0$, $c_s^2 = 1/3$, `slow = growth = HR = 0`, `seed = 14511`, `t_end = t_complete + 5 R_*`), solving relativistic perfect-fluid conservation $\partial_\mu T^{\mu\nu}=0$ in the Higgsless model ($e = e_{\mathrm{th}} + \varepsilon$, $p = c_s^2 e_{\mathrm{th}} - \varepsilon$, $w = (1+c_s^2)e_{\mathrm{th}}$) with MC-limited reconstruction, Rusanov fluxes, and SSP-RK2 time stepping (cf. [Jinno, Konstandin & Rubira 2020](https://arxiv.org/abs/2010.00971); [Jinno, Konstandin, Rubira & Stomberg 2022](https://arxiv.org/abs/2209.04369)).

| Shard | $\alpha$ | $v_w$ | Mode ($c_s=0.5774$) | $N_{b,\mathrm{target}}$ | $N_b$ | $R_*$ | $L/R_*$ | $d_{\mathrm{wall}}/R_*$ | $\beta$ | $t_c$ | $t_{\mathrm{end}}$ | Steps |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.055 | 0.54 | deflagration | 50 | 57 | 49.8896 | 3.8485 | 0.0200 | 0.030350 | 201.043 | 450.491 | 1825 |
| 1 | 0.055 | 0.54 | deflagration | 120 | 135 | 37.4274 | 5.1299 | 0.0267 | 0.040635 | 176.139 | 363.276 | 1476 |
| 2 | 0.055 | 0.65 | hybrid | 50 | 57 | 49.8896 | 3.8485 | 0.0200 | 0.036533 | 167.020 | 416.468 | 1685 |
| 3 | 0.055 | 0.65 | hybrid | 120 | 135 | 37.4274 | 5.1299 | 0.0267 | 0.048912 | 146.331 | 333.468 | 1353 |
| 4 | 0.075 | 0.54 | deflagration | 50 | 57 | 49.8896 | 3.8485 | 0.0200 | 0.030350 | 201.043 | 450.491 | 1825 |
| 5 | 0.075 | 0.54 | deflagration | 120 | 135 | 37.4274 | 5.1299 | 0.0267 | 0.040635 | 176.139 | 363.276 | 1476 |
| 6 | 0.075 | 0.65 | hybrid | 50 | 57 | 49.8896 | 3.8485 | 0.0200 | 0.036533 | 167.020 | 416.468 | 1685 |
| 7 | 0.075 | 0.65 | hybrid | 120 | 135 | 37.4274 | 5.1299 | 0.0267 | 0.048912 | 146.331 | 333.468 | 1353 |

Because `c_s^2 = 1/3` is fixed across all 8 shards, the pseudotrace strength $\alpha_{\bar\theta} = \alpha / (3 c_s^2)$ equals $\alpha$ identically — unlike `PC-3816` (`#7294`), there is **no** $\alpha_{\bar\theta}$ confound across runs. Because `seed = 14511` is fixed and $\beta \propto v_w$, bubble spatial positions $(x_n, y_n, z_n)$ and rescaled nucleation times $v_w t_n$ are **identical** across $(\alpha, v_w)$ pairs at fixed $N_b$ (common random numbers, CRN), whereas stepping $N_b: 57 \to 135$ alters the bubble realization and mixes finite-volume sample variance with scale/resolution effects.

The original solver `solve.cpp` (SHA-256 `632c9f72a5ac9ec6...`, 22,382 bytes) is byte-identical to that in `#7294` (`PC-3816`) and concurrent `PC-5808`, extending `#7280` (`PC-5502`, $N=512$ bag EoS) with `cs2`, `slow`, `growth`, `HR`; it is distinct from `#6191` (`PC-6059`, coupled scalar+fluid thin-shell supercooled transitions).

## 2. Line-by-Line Solver Audit and Differential Patch Bounds

Reading all 403 lines of `solve.cpp` identifies three code-level issues (and confirms correct physics in the hydrodynamics core):

- **Verified core equations:** Primitive inversion `prims()` (`lines 47–60`) solves $c_s^2 x v^2 - (1+c_s^2)v + x = 0$ in cancellation-free rationalized form; `flux()` (`lines 67–76`) uses the exact relativistic wave-speed bound $(v+c_s)/(1+vc_s)$ and face-averaged $\varepsilon$ so $\varepsilon$ cancels in $U_R-U_L$ and enters momentum flux as $-\partial_i p = -c_s^2\partial_i e_{\mathrm{th}} + \partial_i \varepsilon$ while conserving total $E = e_{\mathrm{th}}+\varepsilon+\text{kin}$; TT polarization projectors `e+`, `ex` (`lines 197–204`) form an orthonormal basis ($e^\lambda_{ij} e^{\lambda'}_{ij} = \delta_{\lambda\lambda'}$) with `sym = 1` (diagonal) / `2` (off-diagonal).
- **Bug 1 — Nyquist-plane Hermitian defect in `projL()` / `LTspec()` and `k == pi` boundary modes (`lines 133–163, 196, 209, 227`):** On even-$N$ real-to-complex FFTs, planes with $|n_x|=N/2$, $|n_y|=N/2$, or $n_z=N/2$ obey self-conjugate aliasing $-k_j \equiv +k_j \pmod N$. Projecting along $(+k_x,+k_y,+k_z)$ breaks Hermitian symmetry, leaking into real-space `qLr` and `qT = q - qLr` across all wavevectors upon squaring. The `k > M_PI` filter also retains the 6 axis-Nyquist modes at $k=\pi$.
- **Bug 2 — Missing post-loop `gw_history` push (`line 400`):** After `while (t < t_end)`, `solve.cpp` calls `diag(t, true)` without pushing the final GW spectrum to `hist`. Across all 8 `PC-14511` production shards, this bug is **dormant** (`max_hist_miss = 0.000e+00`) because the final loop iteration crosses `next_post = t_complete + 5.0 * Rstar` and sets `snap = true`.
- **Discretization caveat — right-endpoint Riemann sum in `gw_accumulate()` (`line 211`) & unnormalized GW units:** Time integration accumulates every `gw_every * dt = 0.5` ($k\,\Delta t_{\mathrm{gw}}$ reaches $\pi/2$ at $k=\pi$), and outputs unnormalized shell sums $\sum_{\text{shell}}\sum_{\lambda}(|A_\lambda^+|^2+|A_\lambda^-|^2)/N_C^2$ of dimension $[e_{\mathrm{th},0}]^2[L]^2$ without $(H_*R_*)$, $k/\Delta k$, or cosmological redshift factors.

`data/solve_fixed.cpp.gz` applies the `PC-3816` patch: zeroing Nyquist planes in `projL()`, skipping them in `LTspec()`, changing `k > M_PI` to `k >= M_PI || is_nyq(...)` in `gw_accumulate()`/`gw_spectra()`, pushing the final `hist` entry before `write_json`, and exposing `dt_cfg`, `gw_every_cfg`, `nyq_fix` CLI overrides.

Differential benchmarks ($N=48$, $\alpha=0.075$, $N_{b,\mathrm{target}}=12$, `tafter_Rstar=3`, `seed=14511`):

| Comparison | $\Delta\mathrm{FULL}/\mathrm{FULL}$ | $\Delta\mathrm{LL}/\mathrm{LL}$ | $\Delta\mathrm{TT}/\mathrm{TT}$ | $\Delta\mathrm{MIX}/\mathrm{MIX}$ | $\Delta f_{T,v}/f_{T,v}$ | Max bin $\mathrm{LL}$ ($k<1$) | Max bin $\mathrm{LL}$ ($k<\pi$) | Max bin $\mathrm{FULL}$ ($k<\pi$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $v_w=0.54$: `nyq 0 -> 1` | `-1.05e-11` | `+2.10e-05` | `-2.45e-03` | `-1.81e-04` | `-2.32e-04` | `6.63e-05` | **`2.60e-01`** | `2.75e-05` |
| $v_w=0.65$: `nyq 0 -> 1` | `-1.58e-11` | `+4.81e-05` | `-4.17e-03` | `-1.69e-04` | `-3.58e-04` | `9.48e-05` | **`2.38e-01`** | `1.10e-05` |
| $v_w=0.54$: `(dt,gw)=(0.25,2)->(0.125,1)` | `+3.25e-03` | `+3.41e-03` | `+5.16e-03` | `+6.72e-03` | `+4.86e-04` | `1.02e-02` | `8.14e-02` | `9.95e-02` |

All integrated `FULL` observables are invariant to `~1e-11` under the Nyquist patch, and `LL` is unaffected below `1e-4` for $k<1$, while near-Nyquist `LL` bins diverge by `24%–26%`.

## 3. Production Shard Audit, Normalization, and Non-Stationary Decay

All 8 shards finish with `final=true`, `fv_end=0`, zero NaN/Inf, zero power in $k>\pi$ bins, `max |E-E0|/E0 = 9.303e-13` (`0` for $\alpha=0.055$, `9.303e-13` for $\alpha=0.075$; initial $E_0 = 1+\alpha$ to within `8.2e-11`), and `max |<Sx>| = 3.985e-17`.

For a statistically homogeneous source in box volume $V=L^3$, $\langle |\tilde T_V(\mathbf k)|^2\rangle = P_T(k)/V$ and shell mode count $N_{\mathrm{shell}} \approx V k^2 \Delta k / (2\pi^2)$, so $V$ cancels in the shell sum, leaving dimension $[e_{\mathrm{th},0}]^2 [L]^2$. Normalizing by $R_*^2 (1+\alpha)^2$ yields the dimensionless spectrum $S_{\mathrm{norm}}(kR_*) = b\,\mathrm{FULL}(b)/[R_*^2 (1+\alpha)^2]$ (since $\Delta k / k = 1/b$) and total power $S_{\mathrm{norm,tot}} = \sum_b \mathrm{FULL}(b)/[R_*^2(1+\alpha)^2]$:

| Shard | $K_{\max}$ | $K_{\mathrm{end}}/K_{\max}$ | $f_{T,v,\mathrm{end}}$ | `LL/FULL` | `TT/FULL` | `MIX/FULL` | `interf/FULL` | $S_{\mathrm{norm,tot}}$ | $k_p R_*$ ($bF$) | FWHM (dex) | $\gamma_K R_*$ | $\tau_{\mathrm{decay}}/\tau_{\mathrm{sh}}$ | $S_{\mathrm{post}}/\int K_{\mathrm{frac}}^2 d\tau$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.01018 | 0.738 | 2.29e-3 | 0.99375 | 2.91e-6 | 3.77e-3 | +2.48e-3 | 2.686e-5 | 8.17 | 0.718 | 0.0846 | 1.033 | 0.0669 |
| 1 | 0.00891 | 0.645 | 2.40e-3 | 0.99428 | 2.50e-6 | 3.78e-3 | +1.94e-3 | 2.651e-5 | 6.07 | 0.663 | 0.0732 | 1.117 | 0.0763 |
| 2 | 0.00915 | 0.617 | 1.58e-3 | 0.98837 | 2.30e-6 | 3.47e-3 | +8.16e-3 | 1.719e-5 | 8.17 | 0.792 | 0.1096 | 0.756 | 0.0609 |
| 3 | 0.00807 | 0.621 | 1.51e-3 | 0.99185 | 1.92e-6 | 3.33e-3 | +4.81e-3 | 1.669e-5 | 6.16 | 0.780 | 0.0820 | 0.949 | 0.0685 |
| 4 | 0.01655 | 0.721 | 3.68e-3 | 0.99191 | 6.46e-6 | 5.65e-3 | +2.43e-3 | 7.061e-5 | 8.17 | 0.731 | 0.0923 | 1.207 | 0.0715 |
| 5 | 0.01467 | 0.614 | 3.99e-3 | 0.99184 | 5.82e-6 | 5.79e-3 | +2.36e-3 | 7.113e-5 | 6.07 | 0.663 | 0.0824 | 1.272 | 0.0812 |
| 6 | 0.01522 | 0.593 | 2.72e-3 | 0.98494 | 5.42e-6 | 5.38e-3 | +9.67e-3 | 4.534e-5 | 8.17 | 0.804 | 0.1214 | 0.880 | 0.0632 |
| 7 | 0.01359 | 0.576 | 2.62e-3 | 0.98902 | 4.65e-6 | 5.22e-3 | +5.76e-3 | 4.507e-5 | 6.07 | 0.786 | 0.0924 | 1.092 | 0.0709 |

- **Volume / $R_*$ invariance:** $S_{\mathrm{norm,tot}}$ agrees across $N_b=57 \to 135$ to `-1.29%` `(0,1)`, `-2.93%` `(2,3)`, `+0.73%` `(4,5)`, and `-0.60%` `(6,7)`.
- **Non-stationary GW emission:** Pre-completion emission ($t \le t_c$) accounts for `22.7%–26.9%` of total GW power. Post-completion kinetic energy decays with $\tau_{\mathrm{decay}}/\tau_{\mathrm{sh}} = 0.756\text{–}1.272$ (faster per $R_*$ at *larger* $R_*$ / higher $U_f$, indicating real nonlinear shock dissipation rather than pure $\Delta x/R_*^2$ numerical viscosity), attenuating $\int_0^5 K_{\mathrm{frac}}^2\,d\tau / (5 K_{\max,\mathrm{frac}}^2)$ to `0.528–0.735`. Across a `4.25×` span in $\int K_{\mathrm{frac}}^2\,d\tau$ ($1.80\times 10^{-4}$ to $7.64\times 10^{-4}$), the ratio $S_{\mathrm{post}}/\int K_{\mathrm{frac}}^2\,d\tau$ stays within `0.0609–0.0812` (mean `0.0699`, max deviation `16.15%`), directly confirming the time-integrated non-stationary scaling of [Caprini et al. (2024/2025)](https://arxiv.org/abs/2409.03651).

## 4. Exact 1D Self-Similar Check, Cell-Size vs. Wall-Width Separation, and Plausible 3D Link

For the bag EoS ($c_s^2 = 1/3$), $v_J(\alpha) = (c_s + \sqrt{\alpha^2 + 2\alpha/3})/(1+\alpha)$ equals `0.736093` ($\alpha=0.055$) and `0.756465` ($\alpha=0.075$). Thus $v_w = 0.54 < c_s = 0.577350$ is a **subsonic deflagration**, while $c_s < v_w = 0.65 < v_J$ is a **supersonic deflagration (hybrid)**. In revision 2, `verify.py` integrates the rarefaction behind the hybrid/detonation wall with $v$ as the independent variable (`dxi/dv`, `dlnw/dv`, `dI_K/dv`, regular at $\mu = c_s$ where `dxi/dv = 0`, with step cap $|dv| \le \min(\Delta v_{\max}, 0.02\,v)$) rather than $\xi$ (which previously returned a single point at $\mu = c_s$ and omitted the rarefaction kinetic energy). Step-halving `(h, dv_max, rel_cap)` agrees to `3.04e-12`–`8.51e-12` relative error in $K_{1\mathrm{D}}$ across all four grid points (and $\xi_{\min}$ reaches $c_s$ within `1.5e-9`; Chapman–Jouguet detonation $v_w = v_J$ also passes). The corrected exact profiles match the [Espinosa et al. (2010)](https://arxiv.org/abs/1004.4187) fitting formula to **`0.16%–3.51%`** across all four grid points (`1.37%` at $v_w=0.40$, `2.41%` at detonation $v_w=0.90$):

| $(\alpha, v_w)$ | Mode | $K_{1\mathrm{D}}$ (`comp` + `raref`) | $\kappa_{1\mathrm{D}}$ | $\kappa_{\mathrm{fit}}$ | Comp. width $/v_w$ | Total $\Delta_w$ | Comp. width $/R_*$ (cells $57 / 135$) | 3D $K_{\max}/K_{1\mathrm{D}}$ ($57/135$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `(0.055, 0.54)` | deflagration | 0.013692 (`0.013692` + `0`) | 0.24895 | 0.24050 | 0.1170 | 0.1170 | 0.0632 (`3.2 / 2.4`) | `0.743 / 0.651` |
| `(0.055, 0.65)` | hybrid | **0.020739** (`0.019975` + `0.000764`, `3.68%`) | 0.37706 | 0.37851 | 0.0288 | 0.1406 | 0.0187 (**`0.9 / 0.7`**) | **`0.441 / 0.389`** |
| `(0.075, 0.54)` | deflagration | 0.021683 (`0.021683` + `0`) | 0.28911 | 0.28215 | 0.1271 | 0.1271 | 0.0687 (`3.4 / 2.6`) | `0.763 / 0.677` |
| `(0.075, 0.65)` | hybrid | **0.031289** (`0.030543` + `0.000746`, `2.38%`) | 0.41719 | 0.41653 | 0.0362 | 0.1480 | 0.0235 (**`1.2 / 0.9`**) | **`0.486 / 0.434`** |

Crossing $c_s$ shrinks the **compression layer ahead of the wall** $(\xi_{\max} - v_w)/v_w$ by **`4.1×`** (`4.06×` at $\alpha=0.055$: `0.1170` $\to$ `0.0288`) and **`3.5×`** (`3.51×` at $\alpha=0.075$: `0.1271` $\to$ `0.0362`; in $R_*$ units, $\xi_{\max}-v_w$ shrinks `3.38×` and `2.92×`), pushing that compression layer down to **`0.70–1.17` cells** ($\le d_{\mathrm{wall}} = 1.0$ cell). By contrast, including the rarefaction tail behind the hybrid wall ($\xi_{\min} = c_s = 0.577350$, width $v_w - c_s = 0.07265$), the **total** self-similar fluid-shell width $\Delta_w = (\xi_{\max} - \xi_{\min})/v_w$ actually *widens* modestly from `0.1170` to `0.1406` (`1.20×`) at $\alpha=0.055$ and from `0.1271` to `0.1480` (`1.16×`) at $\alpha=0.075$. Running our exact 1D spherically symmetric FV twin `data/sph1d_fv.cpp.gz` at fixed $d_{\mathrm{wall}}=1.0, \Delta x=1.0, \Delta t=0.25$ from $N_R=37$ to $N_R=800$ gives:

| $N_R$ ($R/d_{\mathrm{wall}}$ at $d_{\mathrm{wall}}=1$) | $\partial\ln K^2/\partial\ln\alpha$ ($v_w=0.54$) | $\partial\ln K^2/\partial\ln\alpha$ ($v_w=0.65$) | $\partial\ln K^2/\partial\ln v_w$ ($\alpha=0.055$) | $\partial\ln K^2/\partial\ln v_w$ ($\alpha=0.075$) |
|---:|---:|---:|---:|---:|
| 37 (1D FV, $\approx N_b=135$) | +3.231 | +3.374 | **-0.165** | +0.074 |
| 50 (1D FV, $\approx N_b=57$) | +3.109 | +3.300 | +0.288 | +0.608 |
| 100 (1D FV) | +2.942 | +3.083 | +1.931 | +2.168 |
| 200 (1D FV) | +2.888 | +2.781 | +3.342 | +3.164 |
| 400 (1D FV) | +2.865 | +2.642 | +3.915 | +3.542 |
| 800 (1D FV) | +2.854 | +2.592 | +4.162 | +3.723 |
| **Exact 1D** | **+2.843** | **+2.531** | **+4.478** | **+3.956** |
| 3D `PC-14511` ($K_{\max}^2$, $N_b=57/135$) | +3.017 / +3.094 | +3.155 / +3.239 | **-1.140 / -1.070** | **-0.909 / -0.827** |
| 3D `PC-14511` ($S_{\mathrm{norm,tot}}$, $N_b=57/135$) | +3.116 / +3.182 | +3.127 / +3.203 | **-2.407 / -2.497** | **-2.389 / -2.461** |

At $N_R=800$ ($d_{\mathrm{wall}}=1.0$), `sph1d_fv` converges from below to **`98.8%–98.9%`** of exact $K_{1\mathrm{D}}$ for the deflagrations ($v_w=0.54$: `98.77%` at $\alpha=0.055$, `98.94%` at $\alpha=0.075$) and **`95.9%–96.8%`** for the hybrids ($v_w=0.65$: `95.92%` at $\alpha=0.055$, `96.83%` at $\alpha=0.075$; vs. `46.3%–60.5%` at $N_R=37$–$50$ for $v_w=0.65$). Extending `data/sph1d_fv.cpp.gz` ($d_{\mathrm{wall}}=1.0$, run outside the immutable `data/` archive as an extra check) confirms smooth monotonic approach toward the corrected exact values: for $v_w=0.65, \alpha=0.055$, $K = 0.020269$ (`97.74%`) at $N_R=1600$ and $0.020464$ (`98.68%`) at $N_R=3000$; for $v_w=0.65, \alpha=0.075$, $K = 0.030744$ (`98.26%`) at $N_R=1600$ and $0.030973$ (`98.99%`) at $N_R=3000$; and for $v_w=0.54$ at $N_R=1600$, $K = 0.013606$ (`99.37%`) and $0.021566$ (`99.46%`), giving $\partial\ln K^2/\partial\ln v_w = +4.300$ and $+3.825$.

### 4.1 Separating Cell Size ($R_*/\Delta x$) from Wall Width ($d_{\mathrm{wall}}/R_*$)

Because every production run and the $d_{\mathrm{wall}}=1.0$ sweep above keep $d_{\mathrm{wall}} = \Delta x = 1.0$, they conflate cell size $\Delta x$ and wall width $d_{\mathrm{wall}}$. A decoupled `sph1d_fv.cpp` sweep (`sph1d_fv_decoupled` in `data/auxiliary_checks.json.gz`, verified by `verify.py`) separates the two ratios:

**Fixed $R/d_{\mathrm{wall}} = 37$ ($d_{\mathrm{wall}}/R = 0.02703$), refining cells ($N_R = R/\Delta x$):**

| $N_R$ | $d_{\mathrm{wall}}/\Delta x$ | $\partial\ln K^2/\partial\ln v_w$ ($\alpha=0.055$) | $\partial\ln K^2/\partial\ln v_w$ ($\alpha=0.075$) | $\partial\ln K^2/\partial\ln\alpha$ ($v_w=0.54$) | $\partial\ln K^2/\partial\ln\alpha$ ($v_w=0.65$) |
|---:|---:|---:|---:|---:|---:|
| 37 | 1 | **-0.165** | +0.074 | +3.231 | +3.374 |
| 74 | 2 | +0.869 | +1.132 | +3.063 | +3.220 |
| 148 | 4 | +1.673 | +1.766 | +3.035 | +3.090 |
| 296 | 8 | +1.961 | +2.013 | +3.023 | +3.053 |
| 592 | 16 | **+2.083** | +2.123 | +3.021 | +3.044 |

**Fixed $N_R = R/\Delta x = 37$, reducing wall width $d_{\mathrm{wall}}$ (plus $N_R = 50$ check):**

| $N_R$ | $d_{\mathrm{wall}}/\Delta x$ | $d_{\mathrm{wall}}/R$ | $\partial\ln K^2/\partial\ln v_w$ ($\alpha=0.055$) | $\partial\ln K^2/\partial\ln v_w$ ($\alpha=0.075$) |
|---:|---:|---:|---:|---:|
| 37 | 1.00 | 0.02703 | **-0.165** | +0.074 |
| 37 | 0.50 | 0.01351 | -0.050 | +0.206 |
| 37 | 0.25 | 0.00676 | -0.037 | +0.211 |
| 37 | 0.10 | 0.00270 | **-0.046** | +0.184 |
| 37 | 0.05 | 0.00135 | -0.042 | +0.176 |
| 37 | 0.01 | 0.00027 | -0.010 | +0.210 |
| 50 | 1.00 | 0.02000 | +0.288 | +0.608 |
| 50 | 0.50 | 0.01000 | +0.464 | +0.791 |
| 50 | 0.10 | 0.00200 | +0.467 | +0.777 |

This cleanly separates two distinct effects in 1D FV:
1. **Cell size ($R_*/\Delta x$) drives the sign reversal:** Refining cells at fixed $R/d_{\mathrm{wall}}=37$ moves $\partial\ln K^2/\partial\ln v_w$ ($\alpha=0.055$) from `-0.165` to `+1.673` ($N_R=148$) and `+2.083` ($N_R=592$), whereas shrinking $d_{\mathrm{wall}}$ at fixed $N_R=37$ leaves it negative (`-0.046` at $d_{\mathrm{wall}}=0.10$, `-0.010` at `0.01`). Once $d_{\mathrm{wall}}/\Delta x \le 0.5$, the `tanh` wall is already grid-sharp and finite-volume diffusion across the thin hybrid compression shell dominates.
2. **Finite wall width ($d_{\mathrm{wall}}/R_*$) separately caps the continuum limit:** Even at $N_R=592$ ($R/d_{\mathrm{wall}}=37$), $\partial\ln K^2/\partial\ln v_w$ plateaus near `+2.083` (`-53.5%` below exact `+4.478`; $\alpha=0.075$: `+2.123`, `-46.3%` below `+3.956`). On the full 2D `sph1d_fv` grid ($N_R \in \{100, 200, 400, 800\} \times d_{\mathrm{wall}}/R \in [0.00125, 0.027]$, relative error vs. exact `+4.478` / `+3.956`):

| $N_R = R/\Delta x$ | $d_{\mathrm{wall}}/R = 0.00125$ | $0.0025$ | $0.005$ | $0.010$ | $0.015$ | $0.020$ | $0.027$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | `+2.156` (`-51.9%`) | `+2.161` (`-51.7%`) | `+2.121` (`-52.6%`) | `+1.931` (`-56.9%`) | `+1.755` (`-60.8%`) | `+1.573` (`-64.9%`) | `+1.308` (`-70.8%`) |
| 200 | `+3.543` (`-20.9%`) | `+3.497` (`-21.9%`) | `+3.342` (`-25.4%`) | `+2.970` (`-33.7%`) | `+2.632` (`-41.2%`) | `+2.305` (`-48.5%`) | `+1.834` (`-59.1%`) |
| 400 | **`+4.012` (`-10.4%`)** | **`+3.915` (`-12.6%`)** | **`+3.697` (`-17.4%`)** | `+3.300` (`-26.3%`) | `+2.930` (`-34.6%`) | `+2.564` (`-42.8%`) | `+2.031` (`-54.7%`) |
| 800 | **`+4.162` (`-7.1%`)** | **`+4.044` (`-9.7%`)** | **`+3.847` (`-14.1%`)** | `+3.468` (`-22.6%`) | `+3.087` (`-31.1%`) | `+2.690` (`-39.9%`) | `+2.112` (`-52.8%`) |

*(Table shows $\alpha=0.055$; at $\alpha=0.075$, `(200, 0.005)` gives `+3.164` (`-20.0%`), `(400, 0.005)` gives `+3.367` (`-14.9%`), `(400, 0.010)` gives `+3.070` (`-22.4%`), `(800, 0.005)` gives `+3.470` (`-12.3%`), `(800, 0.010)` gives `+3.177` (`-19.7%`), and `(800, 0.027)` gives `+2.148` (`-45.7%`).)*

**Decoupled 1D FV criterion (replaces $R_*/d_{\mathrm{wall}} \ge 200$):** Against the corrected exact exponents (`+4.478` / `+3.956`), recovering $\partial\ln K^2/\partial\ln v_w$ to **`<20%`** at both $\alpha=0.055$ and $0.075$ in the `sph1d_fv` table requires **both** $R_*/\Delta x \ge 400$ **and** $d_{\mathrm{wall}}/R_* \le 0.005$ (all 6 bolded entries satisfy this: `-7.1%` to `-17.4%` at $\alpha=0.055$ and `-5.9%` to `-14.9%` at $\alpha=0.075$). Neither $(200, 0.005)$ (`-25.4%` / `-20.0%`; even $d_{\mathrm{wall}}/R = 0.00125$ gives `-20.9%` at $N_R=200, \alpha=0.055$), nor $(400, 0.010)$ (`-26.3%` / `-22.4%`), nor $(800, 0.010)$ (`-22.6%` / `-19.7%`) meets `<20%` at both $\alpha$; the single ratio $R_*/d_{\mathrm{wall}} \ge 200$ likewise fails at $R_*/\Delta x = 100$ (`-51.9%`) and at $d_{\mathrm{wall}}/R = 0.020\text{–}0.027$ even for $N_R = 800$ (`-39.9%` to `-52.8%`). At $L/R_* = 3.85\text{–}5.13$ ($\approx 4\text{–}5$), $R_*/\Delta x \ge 400$ corresponds to **$N \gtrsim 1600\text{–}2000$** (exact `1540–2052`) as a 1D-calibrated baseline (not yet validated as sufficient in 3D).

### 4.2 Link Between 1D FV and 3D Runs (Plausible Explanation, Untested in 3D)

Because no 3D mesh-refinement test has been run, the connection between `sph1d_fv` and the 3D `PC-14511` exponents is a **plausible explanation**, not a proven 3D attribution:
- In `sph1d_fv` ($d_{\mathrm{wall}}=1.0$), $\partial\ln K^2/\partial\ln v_w$ is **negative only at $(N_R=37, \alpha=0.055)$** (`-0.165`), and slightly positive at $(37, 0.075)$ (`+0.074`), $(50, 0.055)$ (`+0.288`), and $(50, 0.075)$ (`+0.608`).
- In 3D `PC-14511`, $\partial\ln K_{\max}^2/\partial\ln v_w$ is **negative at all four grid points**: `-1.140` (`a=0.055, N_b=57`), `-1.070` (`a=0.055, N_b=135`), `-0.909` (`a=0.075, N_b=57`), and `-0.827` (`a=0.075, N_b=135`).
- The remaining gap (`3D K_max^2 - 1D FV`) is **`-0.90` to `-1.52`** (`-0.905` and `-0.901` comparing $N_b=135$ to $N_R=37$; `-1.428` and `-1.517` comparing $N_b=57$ to $N_R=50$). Potential contributors include bubble overlap, finite-box effects, 3D Cartesian grid effects, and nonlinear/numerical damping, none of which have been isolated by a test here.
- On the $\alpha$ direction, 3D $\partial\ln K_{\max}^2/\partial\ln\alpha$ exceeds exact 1D by **`+0.17` to `+0.71`** (`+0.174, +0.251` at $v_w=0.54$; `+0.624, +0.708` at $v_w=0.65$; `1D FV` at $N_R=37\text{–}50$: `+0.27` to `+0.84`), consistent with higher $\alpha$ widening the compression layer and partially relieving cell-size suppression, though again not separately tested in 3D.

## 5. Exact Structural Nullspace and Spectral-Sensitivity Jacobian

**Pre-shape redshift map:** Under $f = (k R_*)(H_* R_*)^{-1} f_{*,0}(T_*)$ and $\Omega_{\mathrm{GW}} \propto (H_* R_*) K^2 (\tau_{\mathrm{sw}}/R_*)$ (fixed $\tau_{\mathrm{sw}}/R_*$, $H_*\tau_{\mathrm{sw}}<1$), the peak-position/peak-amplitude Jacobian mapping $(\ln T_*, \ln(H_*R_*), \ln K, \ln v_w) \mapsto (\ln f_p, \ln \Omega_p)$ is
$$A = \begin{pmatrix} 1 & -1 & 0 & 0 \\ 0 & 1 & 2 & 0 \end{pmatrix}$$
(omitting the $v_w$-dependent prefactors, which cannot reduce nullity). $A^T A$ has exact rank `2` (eigenvalues `5.3028, 1.6972, 0, 0`), yielding a **2D exact nullspace** unless spectral shape or multiple breaks are resolved.

**Empirical 3D spectral Jacobian (single seed per $N_b$):** Interpolating $\ln S_{\mathrm{norm}}(kR_*)$ onto 40 log-spaced points on common overlap bands $[1.8, k_{\max}]$, we compute the $2^3$ factorial main effects for $\theta = (\ln\alpha, \ln v_w, \ln R_*^{-1})$ and the duration derivative $\ln(\tau/R_*)$ from `gw_history` between $\tau/R_*=4$ and $5$ (two-way interaction RMS stays `0.0074–0.0797` in $\ln S$). Crucially, resampling onto 40 points does **not** add independent $k$-shell degrees of freedom, and **one seed per $N_b$ (`seed = 14511`) provides no sample-variance estimate**. Moreover, the low-$k$ band $kR_* \in [1.8, 10]$ is **not resolved for the $v_w$ direction**, because it uses the $v_w = 0.65$ runs flagged as under-resolved in Section 4:

| Band $[1.8, k_{\max}]$ | Shells ($N_b=57 / 135$) | Max $k d_{\mathrm{wall}}$ ($N_b=135$) | Shape std $(\alpha, v_w, R_*^{-1}, \tau/R_*)$ | Avg `cos_shape` $(\alpha, \tau/R_*)$ | Avg `cos_shape` $(v_w, R_*^{-1})$ | `cond_unit` (shape) | Softest shape singular vector |
|---|---:|---:|---|---:|---:|---:|---|
| `[1.8, 10]` (low-$k$, *not* $v_w$-resolved) | `5 / 7` | 0.267 | `(0.134, 0.200, 0.349, 0.340)` | **+0.9629** | **-0.0625** | 9.51 | `[+0.737, -0.006, -0.124, -0.664]` |
| `[1.8, 15]` | `8 / 11` | 0.401 | `(0.197, 0.398, 0.442, 0.412)` | +0.9656 | -0.6289 | 12.55 | `[+0.753, +0.108, -0.071, -0.645]` |
| `[1.8, 20]` | `11 / 15` | 0.534 | `(0.224, 0.878, 0.537, 0.445)` | +0.9720 | -0.7797 | 14.06 | `[+0.764, +0.083, -0.096, -0.632]` |
| `[1.8, 30]` | `17 / 23` | 0.802 | `(0.237, 2.184, 0.909, 0.473)` | +0.9759 | -0.9327 | 12.17 | `[+0.715, -0.131, -0.175, -0.664]` |
| `[1.8, 40]` (UV-damped) | `23 / 31` | 1.069 | `(0.227, 3.558, 1.400, 0.482)` | +0.9364 | **-0.9745** | 12.76 | `[+0.085, -0.680, -0.728, +0.009]` |

**Per-corner cosines on $kR_* \in [1.8, 10]$** (`5` independent shells `b=2..6` for $N_b=57$, bracketing `b=1..7` in interpolation; `7` independent shells `b=2..8` for $N_b=135$, bracketing `b=1..9`):

| Corner / Pairing | `cos_shape` (40-pt interp on `[1.8, 10]`) | Native shell centers (no interp) |
|---|---:|---:|
| $(\alpha, \tau/R_*)$ at $(v_w=0.54, N_b=57)$ (`0->4`) | **`+0.5535`** | `+0.9917` (5 shells) |
| $(\alpha, \tau/R_*)$ at $(v_w=0.54, N_b=135)$ (`1->5`) | **`+0.8796`** | `+0.8725` (7 shells) |
| $(\alpha, \tau/R_*)$ at $(v_w=0.65, N_b=57)$ (`2->6`) | **`+0.7598`** | `+0.9939` (5 shells) |
| $(\alpha, \tau/R_*)$ at $(v_w=0.65, N_b=135)$ (`3->7`) | **`+0.9318`** | `+0.8890` (7 shells) |

| $(v_w, R_*^{-1})$ pairing on `[1.8, 10]` | `vw` step at $N_b=57$ | `vw` step at $N_b=135$ |
|---|---:|---:|
| $\alpha=0.055$, vs. $1/R_*$ at $v_w=0.54$ / $v_w=0.65$ / global | **`+0.5249` / `+0.1218` / `+0.4059`** | **`-0.5912` / `-0.4628` / `-0.5492`** |
| $\alpha=0.075$, vs. $1/R_*$ at $v_w=0.54$ / $v_w=0.65$ / global | **`+0.4609` / `+0.0917` / `+0.2998`** | **`-0.6356` / `-0.5337` / `-0.6189`** |

- **Limited low-$k$ conclusions on $[1.8, 10]$:** With only `5`–`7` independent $k$ shells, the band-averaged `cos_shape(alpha, tau/R*) = +0.9629` hides substantial corner-to-corner spread (`0.5535–0.9318` on the 40-pt grid; at $N_b=57$, interpolating into the fundamental box mode `b=1` at $kR_*=1.633$, where $\partial\ln S/\partial\ln(\tau/R_*)$ drops to `-0.045`, pulls the 40-pt cosines down from `+0.992/+0.994` on native interior shells). The data are therefore only *suggestive* of partial $(\alpha, \tau/R_*)$ shape similarity (in full amplitude+shape space, `cos_FULL = +0.9585`, `cond_unit = 43.77`, or `50.31` with $R_*^2$ retained; `cos_FULL(alpha, vw) = -0.9960` is strongly influenced by the negative $v_w$ amplitude derivative). For $(v_w, R_*^{-1})$, the cosine flips sign between $N_b=57$ (positive: `+0.09` to `+0.52`) and $N_b=135$ (negative: `-0.64` to `-0.46`), so the averaged `-0.0625` reflects cancellation across the two box/realization sizes rather than established orthogonality. Because $v_w=0.65$ is flagged as under-resolved in Section 4 and there is only one seed per $N_b$, no converged $v_w$-direction Fisher conclusion is claimed from $[1.8, 10]$.
- **Spurious UV $(v_w, R_*^{-1})$ anti-correlation on $[1.8, 40]$:** Pointwise, $\partial\ln S_{\mathrm{norm}}/\partial\ln R_*^{-1}$ fluctuates near zero for $kR_*\in[2, 10]$ (`+0.47, +0.04, +0.72, -0.17, -0.02`), then plunges monotonically across $kR_* = 15, 20, 30, 40, 60$ (`-0.91, -1.18, -2.83, -4.94, -8.27`) as $k d_{\mathrm{wall}}$ approaches $1.6$ in $N_b=135$. Simultaneously, the thinner hybrid shell drives $\partial\ln S_{\mathrm{norm}}/\partial\ln v_w$ from `-3.12` ($kR_*=5$) to `+10.03` ($kR_*=40$) and `+15.13` ($kR_*=60$). Across all corner pairings on $[1.8, 40]$ (`23`/`31` shells), `cos_shape(v_w, 1/R*)` stays consistently negative (`-0.9526` to `-0.9817`; averaged `-0.9745`), indicating that the rotation of the softest singular vector onto $(v_w, R_*^{-1})$ on $[1.8, 40]$ is a **lattice-cutoff confound** rather than a physical parameter degeneracy (still subject to the single-seed-per-$N_b$ caveat).

## 6. Literature Comparison (Verified References Only)

- **[Hindmarsh, Huber, Rummukainen & Weir (2017), PRD 96, 103520, arXiv:1704.05871](https://arxiv.org/abs/1704.05871):** Established the two-scale acoustic spectrum (bubble separation $R_*$ and sound-shell thickness $\Delta_w R_*$), showing steeper high-$k$ falloff for deflagrations vs. $k^{-3}$ for detonations. Our runs qualitatively confirm strong $v_w$-driven UV flattening crossing from deflagration ($v_w=0.54$, slope `-3.28` to `-4.07` on $kR_*\in[12,30]$) to hybrid ($v_w=0.65$, `-1.75` to `-2.47`).
- **[Hindmarsh & Hijazi (2019), JCAP 12 (2019) 062, arXiv:1909.10040](https://arxiv.org/abs/1909.10040) & [Caprini et al. (2020), JCAP 03 (2020) 024, arXiv:1910.13125](https://arxiv.org/abs/1910.13125):** Sound-shell double-broken-power-law templates tying break frequencies to $R_*$ and $\Delta_w R_*$.
- **[Gowling & Hindmarsh (2021), arXiv:2106.05984](https://arxiv.org/abs/2106.05984):** LISA Fisher-matrix analysis of the double-broken-power-law sound-shell spectrum finding $v_w$ is the best-constrained shape parameter while thermodynamic parameters are strongly degenerate. Our 3D runs qualitatively mirror the strong $v_w$ shape variation in the UV (`shape std` rises `18×` from `[1.8,10]` to `[1.8,40]` while $\alpha$ stays near `0.13–0.24`), but caution that extracting $v_w$ Fisher forecasts from coarsely resolved Higgsless lattices ($R_*/\Delta x \le 50$, $d_{\mathrm{wall}}/R_* \ge 0.020$) faces both severe cell-size bias (plausibly linked to the reversed 3D amplitude sign) and UV cutoff confounds.
- **[Espinosa, Konstandin, No & Servant (2010), JCAP 06 (2010) 028, arXiv:1004.4187](https://arxiv.org/abs/1004.4187) & [Giese, Konstandin & van de Vis (2020), arXiv:2004.06995](https://arxiv.org/abs/2004.06995):** Exact bag-EoS self-similar hydrodynamic energy budgets validating our corrected RK4+shooting solver (`0.16%–3.51%` agreement with the 2010 fit on the grid; `1.37%` and `2.41%` at $v_w=0.40, 0.90$) and clarifying why $\alpha_{\bar\theta}=\alpha$ here.
- **[Ellis, Lewicki & No (2020), JCAP 07 (2020) 050, arXiv:2003.07360](https://arxiv.org/abs/2003.07360) & [Caprini et al. (2024/2025), JHEP 07 (2025) 217, arXiv:2409.03651](https://arxiv.org/abs/2409.03651):** Finite acoustic-source lifetime and non-stationary $\Omega_{\mathrm{GW}} \propto \int K^2\,dt$ scaling, directly matched by our `S_post / intK2 = 0.0699 ± 16.1%` check and $\tau_{\mathrm{decay}}/\tau_{\mathrm{sh}} = 0.76\text{–}1.27$.
- **[Caprini et al. (2024), JCAP 10 (2024) 020, arXiv:2403.03723](https://arxiv.org/abs/2403.03723) & [Biekötter, Dashko & Radchenko (2026), arXiv:2611.25036](https://arxiv.org/abs/2611.25036):** LISA reconstruction pipeline with foregrounds/turbulence breaks and simulation-based inference of $v_w$-$\alpha$-$\beta$-$T_*$ degeneracies, defining the full observational context beyond our source-only grid.

## 7. Remaining Open Questions and Limitations

This partial result does **not** include: (i) LISA instrument noise, Galactic/extragalactic foregrounds, or Bayesian posteriors; (ii) $H_* > 0$, evolving $v_w$, non-bag EoS, or strong/turbulent transitions where `TT` exceeds $10^{-5}$; (iii) multiple random seeds per $N_b$ to quantify sample variance (and decouple realization variance from $1/R_*$); or (iv) 3D mesh-refinement tests at $R_*/\Delta x \ge 400$ and $d_{\mathrm{wall}}/R_* \le 0.005$ ($N \gtrsim 1600^3\text{–}2000^3$ at $L/R_* \approx 4\text{–}5$) needed to verify whether the 1D FV cell-size/wall-width baseline removes the 3D hybrid-branch reversal and isolates the remaining `-0.90` to `-1.52` 3D–1D offset.
