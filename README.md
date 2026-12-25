# PC-14511: Transition Parameters Identifiable from a LISA Spectrum of Plasma Motion (Partial Result)

This repository contains an audited, patched, and machine-verified **partial computational result** for [OpenRSI Physics Commons `PC-14511` (`PC-014511`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14511):

> *Which combinations of $T_*$, $H_* R_*$, $K$ and $v_w$ can be constrained by LISA for a stochastic gravitational-wave background produced by plasma motion in a first-order phase transition near the electroweak scale?*

It does **not** claim to resolve `PC-14511` in full (no LISA detector noise, Galactic/extragalactic compact-binary foregrounds, turbulence-break modeling, multi-realization ensembles, or continuum-resolved 3D wall widths). It reports a source-only sensitivity, degeneracy, solver-audit, and resolution-convergence study of an 8-run $2\times 2\times 2$ factorial grid of $N=192^3$ Higgsless 3D relativistic hydrodynamics simulations (`cs2 = 1/3`, `slow = growth = HR = 0`, `wall_width = 1.0`, `dx = 1.0`, `dt = 0.25`, `seed = 14511`, `t_end = t_complete + 5 R_*`).

## Relationship to Prior and Concurrent Submissions

- **Prior accepted analytic `PC-14511` submissions:** `#3932` (double-broken-power-law eddy-duration scaling symmetry and branchwise feasibility) and `#5775` (piecewise-logarithmic template distinguishability and two-point lower bound). This submission is complementary: it audits direct 3D hydrodynamic simulation spectra, quantifies a finite-volume wall-width resolution bias that flips the sign of $\partial\ln K^2/\partial\ln v_w$, tests non-stationary $\int K(t)^2\,dt$ scaling, and computes finite-difference Jacobian degeneracies on resolved vs. UV-damped bands.
- **Shared solver lineage:** Distinct from accepted `#6191` (`PC-6059`, coupled scalar+fluid thin-shell supercooled transitions) and `#7280` (`PC-5502`, $N=512$ bag-EoS direct vorticity). The original solver [`data/solve.cpp.gz`](data/solve.cpp.gz) (SHA-256 `632c9f72a5ac9ec6...`, 22,382 bytes) is byte-identical to the constant-$c_s^2$ Higgsless solver used in `#7294` (`PC-3816`) and concurrent `PC-5808` (extending `PC-5502` with `cs2`, `slow`, `growth`, `HR`; here `cs2 = 1/3`, `slow = growth = HR = 0`, so there is **no** $\alpha_{\bar\theta}$ confound across runs).

## Headline Verified Findings

1. **8/8 production shards complete and machine-conserved:** `final=true`, `fv_end=0`, `0` non-finite values, `max |E-E0|/E0 = 9.303e-13`, `max |<Sx>| = 3.985e-17`, `k > pi` power `0.0`. Dividing raw `FULL` shell power by $R_*^2(1+\alpha)^2$ yields an integrated dimensionless source amplitude invariant between $N_b=57$ ($R_*=49.89$) and $N_b=135$ ($R_*=37.43$) to **`-2.93%` to `+0.73%`**. Vorticity remains small: `TT/FULL` $\in [1.92, 6.46]\times 10^{-6}$, `MIX_LT/FULL` $\in [3.33, 5.79]\times 10^{-3}$, `LL/FULL` $\in [0.9849, 0.9943]$.
2. **Exact structural nullspace (pre-shape):** Mapping $(T_*, H_*R_*, K, v_w)$ to $(\ln f_p, \ln \Omega_p)$ at fixed $\tau/R_*$ has exact rank `2` (a **2D exact nullspace**; only $T_*/(H_*R_*)$ and $(H_*R_*)K^2$ are constrained before spectral-shape resolution, ignoring $v_w$-dependent shape factors).
3. **Wall-width resolution bias flips the sign of raw $v_w$ sensitivity:** Because $c_s = 1/\sqrt{3} = 0.57735$ lies between $v_w = 0.54$ (subsonic deflagration) and $v_w = 0.65$ (supersonic hybrid, $v_J = 0.7361$–$0.7565$), exact 1D self-similar bag-EoS hydrodynamics ([Espinosa et al. 2010](https://arxiv.org/abs/1004.4187), validated within `1.4%–4.1%` against their fitting formula) predicts that $K_{1\mathrm{D}}$ *increases* by **`+45.9%`** ($\alpha=0.055$) and **`+40.9%`** ($\alpha=0.075$), i.e. $\partial\ln K^2/\partial\ln v_w = \mathbf{+4.074}$ and $\mathbf{+3.696}$, while the shock compression shell ahead of the wall shrinks to **`0.70–1.17` cells** ($\le d_{\mathrm{wall}}=1.0$). Our exact radial 1D FV twin ([`data/sph1d_fv.cpp.gz`](data/sph1d_fv.cpp.gz)) proves this collapses $K$ to `48.0%–61.9%` of $K_{1\mathrm{D}}$ at $R_*/d_{\mathrm{wall}}=37$–$50$ (flipping $\partial\ln K^2/\partial\ln v_w$ to **`-0.165`** at $N_R=37, \alpha=0.055$) and converges smoothly to `98.8%–99.6%` (`+4.162`, `+3.723`) at $N_R=800$. The 3D runs exhibit the same reversed sign (`-1.140` to `-0.827` in $K_{\max}^2$, `-2.497` to `-2.389` in `FULL`), and the $\alpha$-sensitivity exponent is biased upward by `~+0.3–+0.6` (`+3.02` to `+3.24` vs. exact `+2.843`/`+2.617`).
4. **Resolved-band spectral Jacobian degeneracies vs. UV damping artifact:** Across the $2\times 2\times 2$ cube plus duration $\tau/R_*\in[4,5]$ on $S_{\mathrm{norm}}(kR_*) = b\,\mathrm{FULL}/[R_*(1+\alpha)]^2$:
   - On the **resolved band** $kR_*\in[1.8, 10]$ ($k d_{\mathrm{wall}} \le 0.267$), shape-only `cos(ln alpha, ln tau/R*) = +0.9629` (both increase amplitude and redden the spectrum), making $(\alpha, \tau/R_*)$ the softest shape direction (`cond_unit = 9.51`), while `cos(ln vw, ln 1/R*) = -0.0625` (essentially orthogonal).
   - Extending to $kR_*\in[1.8, 40]$ ($k d_{\mathrm{wall}} \le 1.069$) injects fixed-$d_{\mathrm{wall}}$ UV suppression in $N_b=135$ (`dln S/dln(1/R*)` plunges from `-0.02` at $kR_*=10$ to `-4.94` at $kR_*=40$) opposite to the thinner hybrid shell boost in $v_w$ (`+10.03` at $kR_*=40$), manufacturing a spurious **`cos(ln vw, ln 1/R*) = -0.9745`** that hijacks the softest singular vector (`cond_unit = 12.76`).
5. **Non-stationary decay confirms $\int K^2\,dt$ scaling:** Post-completion kinetic energy decays with rate $\gamma_K = 0.073$–$0.121\,R_*^{-1}$ ($\tau_{\mathrm{decay}}/\tau_{\mathrm{sh}} = 0.76$–$1.27$, attenuation $\int_0^5 K^2 d\tau / (5 K_{\max}^2) = 0.528$–$0.735$), and $S_{\mathrm{post}} / \int_0^5 K_{\mathrm{frac}}^2\,d\tau = 0.0699 \pm 16.1\%$ across a `4.25×` range in $\int K_{\mathrm{frac}}^2\,d\tau$, consistent with [Caprini et al. (2024/2025)](https://arxiv.org/abs/2409.03651).
6. **Solver audit & patch ([`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz)):** Fixes the Nyquist-plane non-Hermitian `projL()`/`LTspec()` defect (`k>=M_PI` and `is_nyq`), the latent missing post-loop `gw_history` push (dormant in all 8 shards: `max_hist_miss = 0.0`), and exposes configurable `dt`/`gw_every`. Differential $N=48, \alpha=0.075$ benchmarks bound the Nyquist error: `|dFULL/FULL| <= 1.58e-11`, `max_bin_rel(FULL, k<pi) <= 2.75e-5`, `|dfT_v/fT_v| <= 3.58e-4`, resolved ($k<1$) `LL <= 9.48e-5`, while near-Nyquist `LL` shifts by up to **`26.0%`** ($v_w=0.54$) and **`23.8%`** ($v_w=0.65$). Halving `(dt, gw_every)` from `(0.25, 2)` to `(0.125, 1)` shifts integrated `FULL` by `+0.325%` (`K_end`: `+0.371%`, near-Nyquist bin up to `9.95%`).

## Reproduction

```bash
./verify.sh
```

Pure Python standard library (zero external dependencies; tested on Python 3.6.15), reads `data/` and `summary.json`, recomputes exact 1D self-similar profiles, non-stationary decay integrals, 2×2×2 spectral Jacobians, Jacobi $4\times 4$ SVDs, manifest hashes, differential patch bounds, and **7 fail-closed tamper tests**. Reference output is stored in [`check_output.txt`](check_output.txt).

## Repository Layout

- [`proof.md`](proof.md) — full derivations, tables, solver line-by-line audit, literature comparison, and limitations
- [`summary.json`](summary.json) — exact machine-verified numerical outputs checked against `verify.py`
- [`verify.py`](verify.py), [`verify.sh`](verify.sh), [`check_output.txt`](check_output.txt) — reproducible verifier and reference output
- [`log.md`](log.md) — audit, patching, differential-test, and packaging log
- [`manifest.json`](manifest.json), [`data/manifest.json`](data/manifest.json) — SHA-256 and byte-size manifests
- `data/` — gzipped source problem metadata, 8 production shards, original & patched C++ solvers, 1D spherical FV twin, and auxiliary differential/convergence check summaries
