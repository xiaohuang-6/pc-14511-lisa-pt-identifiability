#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-14511 partial result submission.

Audits:
  1. SHA-256 and byte sizes of all data/* files + solve.cpp / solve_fixed.cpp patch checks.
  2. All 8 N=192 3D Higgsless relativistic hydrodynamics shards: completeness, finiteness,
     conservation of energy and momentum, CRN bubble-layout identity, GW shell decomposition
     (LL/TT/MIX_LT/FULL + interference), dormant line-400 gw_history bug, and R*^2*(1+alpha)^2 scaling.
  3. Exact 1D self-similar bag-EoS hydrodynamics (Espinosa et al. 2010, arXiv:1004.4187)
     cross-checked against their fitting formula, the 24-run 1D spherical FV convergence
     table (sph1d_fv.cpp.gz, NR=37..800, dwall=1.0), and the decoupled (NR, dwall) sweep
     separating cell size (R*/dx) from wall width (d_wall/R*).
  4. Non-stationary post-completion kinetic-energy decay and integral(K^2 dt) GW scaling.
  5. 2^3 factorial spectral sensitivity Jacobian, band-sensitivity UV damping confound
     (kR* in [1.8, 10]..[1.8, 40]), independent shell counts, per-corner cosine similarities,
     4x4 SVD via Jacobi eigensolver, and exact 2x4 LISA-frame (ln f_p, ln Omega_p) nullspace rank.
  6. Differential Nyquist-plane and dt/gw_every benchmark bounds.
  7. Exact consistency with summary.json and 9 fail-closed tamper tests (including rarefaction
     kinetic-energy drop and rejection of the under-resolved NR=200, d_wall/R=0.005 criterion).
"""
import copy
import gzip
import hashlib
import json
import math
import os
import sys

REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_DIR, "data")

EXPECTED_ORIG_SOLVE_SHA256 = "632c9f72a5ac9ec6"  # prefix of 22382-byte shared solver
EXPECTED_GRID = [
    (0.055, 0.54, 50, 57),
    (0.055, 0.54, 120, 135),
    (0.055, 0.65, 50, 57),
    (0.055, 0.65, 120, 135),
    (0.075, 0.54, 50, 57),
    (0.075, 0.54, 120, 135),
    (0.075, 0.65, 50, 57),
    (0.075, 0.65, 120, 135),
]
CS2 = 1.0 / 3.0
CS = math.sqrt(CS2)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def read_gz_json(path):
    with gzip.open(path, "rb") as f:
        return json.loads(f.read().decode("utf-8"))


def read_gz_text(path):
    with gzip.open(path, "rb") as f:
        return f.read().decode("utf-8")


def check_all_finite(obj):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise AssertionError("Non-finite float encountered: {!r}".format(obj))
    elif isinstance(obj, dict):
        for v in obj.values():
            check_all_finite(v)
    elif isinstance(obj, list):
        for v in obj:
            check_all_finite(v)


def trapz(ys, xs):
    total = 0.0
    for i in range(len(xs) - 1):
        total += 0.5 * (ys[i] + ys[i + 1]) * (xs[i + 1] - xs[i])
    return total


def geomspace(lo, hi, n):
    if n == 1:
        return [lo]
    r = math.log(hi / lo) / (n - 1)
    return [math.exp(math.log(lo) + i * r) for i in range(n)]


def log_log_interp(xs, ys, qx):
    lx = math.log(qx)
    if lx < math.log(xs[0]) - 1e-12 or lx > math.log(xs[-1]) + 1e-12:
        raise AssertionError("Interpolation point {} outside [{}, {}]".format(qx, xs[0], xs[-1]))
    if lx <= math.log(xs[0]):
        return ys[0]
    if lx >= math.log(xs[-1]):
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if math.log(xs[mid]) <= lx:
            lo = mid
        else:
            hi = mid
    x0, x1 = math.log(xs[lo]), math.log(xs[hi])
    y0, y1 = math.log(ys[lo]), math.log(ys[hi])
    t = (lx - x0) / (x1 - x0)
    return math.exp(y0 + t * (y1 - y0))


def linfit(xs, ys):
    n = float(len(xs))
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    return slope, my - slope * mx


def jacobi_eig_sym(A, tol=1e-14, max_iter=200):
    """Exact Jacobi eigensolver for small symmetric real matrices (returns desc eigvals, eigvecs)."""
    n = len(A)
    M = [[float(A[i][j]) for j in range(n)] for i in range(n)]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max_iter):
        p, q, mx = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                val = abs(M[i][j])
                if val > mx:
                    p, q, mx = i, j, val
        if mx < tol:
            break
        app, aqq, apq = M[p][p], M[q][q], M[p][q]
        phi = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c, s = math.cos(phi), math.sin(phi)
        for i in range(n):
            if i != p and i != q:
                mip, miq = M[i][p], M[i][q]
                M[i][p] = M[p][i] = c * mip - s * miq
                M[i][q] = M[q][i] = s * mip + c * miq
        M[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        M[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        M[p][q] = M[q][p] = 0.0
        for i in range(n):
            vip, viq = V[i][p], V[i][q]
            V[i][p] = c * vip - s * viq
            V[i][q] = s * vip + c * viq
    order = sorted(range(n), key=lambda k: M[k][k], reverse=True)
    eigvals = [max(M[k][k], 0.0) for k in order]
    eigvecs = [[V[i][k] for k in order] for i in range(n)]
    return eigvals, eigvecs


def gram_svd_stats(cols):
    """Return norms, cosine matrix, raw/unit-col singular values, condition numbers, softest vector."""
    m = len(cols)
    nrow = len(cols[0])
    norms = [math.sqrt(sum(x * x for x in c)) for c in cols]
    G = [[sum(cols[i][r] * cols[j][r] for r in range(nrow)) for j in range(m)] for i in range(m)]
    cos = [[G[i][j] / (norms[i] * norms[j]) for j in range(m)] for i in range(m)]
    ev_raw, vec_raw = jacobi_eig_sym(G)
    sv_raw = [math.sqrt(x) for x in ev_raw]
    ev_unit, vec_unit = jacobi_eig_sym(cos)
    sv_unit = [math.sqrt(x) for x in ev_unit]
    soft_raw = [vec_raw[i][-1] for i in range(m)]
    if soft_raw[0] < 0:
        soft_raw = [-x for x in soft_raw]
    soft_unit = [vec_unit[i][-1] for i in range(m)]
    if soft_unit[0] < 0:
        soft_unit = [-x for x in soft_unit]
    return {
        "norms": norms,
        "cosine": cos,
        "sv_raw": sv_raw,
        "cond_raw": sv_raw[0] / sv_raw[-1],
        "sv_unit": sv_unit,
        "cond_unit": sv_unit[0] / sv_unit[-1],
        "softest_raw": soft_raw,
        "softest_unit": soft_unit,
    }


# ---------- Exact 1D self-similar bag-EoS hydrodynamics ----------
def mu_rel(a, b):
    return (a - b) / (1.0 - a * b)


def jouguet_speed(alpha):
    return (CS + math.sqrt(alpha * alpha + 2.0 * alpha / 3.0)) / (1.0 + alpha)


def integrate_rarefaction_v(xi0, v0, dv_max=1e-4, v_min=1e-10, rel_cap=0.02, record_pts=False):
    """Integrate the rarefaction behind a hybrid or detonation wall with v as independent variable.

    Starting at mu(xi0, v0) = c_s makes dv/dxi singular, whereas dxi/dv = 0 is smooth and regular.
    Capping |dv| <= min(dv_max, rel_cap * v, v - v_min) smoothly resolves the approach to (c_s, 0).
    Returns (xi_end, v_end, lnw_end, I_K, nsteps, pts), where I_K = int_{xi_end}^{xi0} x^2 (w/w0) v^2/(1-v^2) dx.
    """
    def rhs(vv, xx, ll):
        m = mu_rel(xx, vv)
        dxi = (xx / (2.0 * vv * (1.0 - vv * vv))) * (1.0 - vv * xx) * (m * m / CS2 - 1.0)
        dlnw = 4.0 * m / (1.0 - vv * vv)
        dI = xx * xx * math.exp(ll) * (vv * vv / (1.0 - vv * vv)) * dxi
        return dxi, dlnw, dI

    v, xi, lnw, I_K = v0, xi0, 0.0, 0.0
    pts = [(xi, v, lnw)] if record_pts else None
    nsteps = 0
    while v > v_min:
        h = -min(dv_max, rel_cap * v, v - v_min)
        if h >= 0.0:
            break
        k1 = rhs(v, xi, lnw)
        k2 = rhs(v + 0.5 * h, xi + 0.5 * h * k1[0], lnw + 0.5 * h * k1[1])
        k3 = rhs(v + 0.5 * h, xi + 0.5 * h * k2[0], lnw + 0.5 * h * k2[1])
        k4 = rhs(v + h, xi + h * k3[0], lnw + h * k3[1])
        xi_n = xi + h * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0
        lnw_n = lnw + h * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0
        I_n = I_K + h * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]) / 6.0
        if not math.isfinite(xi_n) or xi_n < CS - 1e-12:
            raise AssertionError("Rarefaction v-ODE left physical domain: xi={}".format(xi_n))
        xi, lnw, I_K = xi_n, lnw_n, I_n
        v += h
        nsteps += 1
        if record_pts:
            pts.append((xi, v, lnw))
    return xi, v, lnw, -I_K, nsteps, pts


def integrate_compression_xi(xi0, v0, h=1e-4, max_steps=400000, record_pts=False):
    """Integrate the compression wave ahead of a deflagration/hybrid wall to the shock mu*xi = c_s^2."""
    def rhs(xx, vv, ll):
        m = mu_rel(xx, vv)
        denom = (1.0 - vv * xx) * (m * m / CS2 - 1.0)
        if abs(denom) < 1e-14:
            raise AssertionError("Singular denominator in compression wave ODE at xi={}, v={}".format(xx, vv))
        dv = (2.0 * vv / xx) * (1.0 - vv * vv) / denom
        dlnw = 4.0 * m * dv / (1.0 - vv * vv)
        dI = xx * xx * math.exp(ll) * (vv * vv / (1.0 - vv * vv))
        return dv, dlnw, dI

    xi, v, lnw, I_K = xi0, v0, 0.0, 0.0
    pts = [(xi, v, lnw)] if record_pts else None
    nsteps = 0
    for _ in range(max_steps):
        k1 = rhs(xi, v, lnw)
        hh = h
        if k1[0] < 0.0 and v + hh * k1[0] < -0.5 * v:
            hh = -0.5 * v / k1[0]
        k2 = rhs(xi + 0.5 * hh, v + 0.5 * hh * k1[0], lnw + 0.5 * hh * k1[1])
        k3 = rhs(xi + 0.5 * hh, v + 0.5 * hh * k2[0], lnw + 0.5 * hh * k2[1])
        k4 = rhs(xi + hh, v + hh * k3[0], lnw + hh * k3[1])
        vn = v + hh * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0
        lnwn = lnw + hh * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0
        In = I_K + hh * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]) / 6.0
        xin = xi + hh
        if mu_rel(xin, vn) * xin >= CS2:
            lo, hi = 0.0, hh
            for _b in range(52):
                hm = 0.5 * (lo + hi)
                k2m = rhs(xi + 0.5 * hm, v + 0.5 * hm * k1[0], lnw + 0.5 * hm * k1[1])
                k3m = rhs(xi + 0.5 * hm, v + 0.5 * hm * k2m[0], lnw + 0.5 * hm * k2m[1])
                k4m = rhs(xi + hm, v + hm * k3m[0], lnw + hm * k3m[1])
                vm = v + hm * (k1[0] + 2.0 * k2m[0] + 2.0 * k3m[0] + k4m[0]) / 6.0
                if mu_rel(xi + hm, vm) * (xi + hm) < CS2:
                    lo = hm
                else:
                    hi = hm
            hm = hi
            k2m = rhs(xi + 0.5 * hm, v + 0.5 * hm * k1[0], lnw + 0.5 * hm * k1[1])
            k3m = rhs(xi + 0.5 * hm, v + 0.5 * hm * k2m[0], lnw + 0.5 * hm * k2m[1])
            k4m = rhs(xi + hm, v + hm * k3m[0], lnw + hm * k3m[1])
            xi += hm
            v += hm * (k1[0] + 2.0 * k2m[0] + 2.0 * k3m[0] + k4m[0]) / 6.0
            lnw += hm * (k1[1] + 2.0 * k2m[1] + 2.0 * k3m[1] + k4m[1]) / 6.0
            I_K += hm * (k1[2] + 2.0 * k2m[2] + 2.0 * k3m[2] + k4m[2]) / 6.0
            nsteps += 1
            if record_pts:
                pts.append((xi, v, lnw))
            return xi, v, lnw, I_K, nsteps, pts
        xi, v, lnw, I_K = xin, vn, lnwn, In
        nsteps += 1
        if record_pts:
            pts.append((xi, v, lnw))
    raise AssertionError("Compression wave ODE did not reach shock condition")


def integrate_1d_ode(xi0, v0, direction, h=1e-4, dv_max=1e-4, rel_cap=0.02):
    """Dispatch wrapper returning list of (xi, v, lnw) points (uses v-ODE for rarefactions)."""
    if direction < 0:
        return integrate_rarefaction_v(xi0, v0, dv_max=dv_max, rel_cap=rel_cap, record_pts=True)[5]
    return integrate_compression_xi(xi0, v0, h=h, record_pts=True)[5]


def espinosa_fit_kappa(vw, alpha):
    vJ = jouguet_speed(alpha)
    kap_A = (vw ** 1.2) * (6.9 * alpha / (1.36 - 0.037 * math.sqrt(alpha) + alpha))
    kap_B = (alpha ** 0.4) / (0.017 + ((0.997 + alpha) ** 0.4))
    kap_C = math.sqrt(alpha) / (0.135 + math.sqrt(0.98 + alpha))
    kap_D = alpha / (0.73 + 0.083 * math.sqrt(alpha) + alpha)
    if vw < CS:
        return (CS ** 2.2) * kap_A * kap_B / (((CS ** 2.2) - (vw ** 2.2)) * kap_B + vw * (CS ** 1.2) * kap_A)
    if vw < vJ:
        d_k = -0.9 * math.log(math.sqrt(alpha) / (1.0 + math.sqrt(alpha)))
        return kap_B + (vw - CS) * d_k + (((vw - CS) / (vJ - CS)) ** 3) * (kap_C - kap_B - (vJ - CS) * d_k)
    return ((vJ - 1.0) ** 3) * (vJ ** 2.5) * (vw ** -2.5) * kap_C * kap_D / (
        (((vJ - 1.0) ** 3) - ((vw - 1.0) ** 3)) * (vJ ** 2.5) * kap_C + ((vw - 1.0) ** 3) * kap_D
    )


def validate_exact_1d_result(res, vw, alpha):
    """Fail-closed invariant check ensuring rarefaction kinetic energy is never silently dropped."""
    if res["K1D"] <= 0.0 or not math.isfinite(res["K1D"]):
        raise AssertionError("Non-positive or non-finite K1D for alpha={}, vw={}".format(alpha, vw))
    if vw >= CS:
        if res["K_raref"] <= 0.0 or res["K_raref_frac"] <= 0.01:
            raise AssertionError("Missing rarefaction kinetic energy for alpha={}, vw={}: K_raref={}".format(
                alpha, vw, res["K_raref"]))
        if abs(res["xi_min"] - CS) > 1e-5:
            raise AssertionError("Rarefaction did not reach c_s for alpha={}, vw={}: xi_min={}".format(
                alpha, vw, res["xi_min"]))
        if res["K1D"] <= res["K_comp"]:
            raise AssertionError("K1D <= K_comp for supersonic mode alpha={}, vw={}".format(alpha, vw))
        if res["raref_w_over_Rstar"] <= 0.0:
            raise AssertionError("Zero rarefaction width for alpha={}, vw={}".format(alpha, vw))
    else:
        if res["K_raref"] != 0.0 or abs(res["xi_min"] - vw) > 1e-12:
            raise AssertionError("Unexpected rarefaction in subsonic deflagration alpha={}, vw={}".format(alpha, vw))
    if abs((res["K_comp"] + res["K_raref"]) - res["K1D"]) > 1e-12:
        raise AssertionError("K_comp + K_raref != K1D for alpha={}, vw={}".format(alpha, vw))
    if abs(res["Delta_w"] - (res["xi_max"] - res["xi_min"]) / vw) > 1e-12:
        raise AssertionError("Delta_w inconsistent with xi range for alpha={}, vw={}".format(alpha, vw))


def exact_1d_bag(vw, alpha, h_comp=1e-4, dv_raref=1e-4, rel_cap=0.02):
    vJ = jouguet_speed(alpha)
    if vw >= vJ:
        vp = vw
        A = vp + (0.25 - 0.75 * alpha) * (1.0 - vp * vp) / vp
        disc = max(0.0, 16.0 * A * A - 12.0)
        vm = (4.0 * A + math.sqrt(disc)) / 6.0
        xi_min, _vf, _lnwf, I_b, _nb, _pb = integrate_rarefaction_v(
            vw, mu_rel(vw, vm), dv_max=dv_raref, rel_cap=rel_cap
        )
        wm_over_wp = (vp / vm) * (1.0 - vm * vm) / (1.0 - vp * vp)
        K_b = (3.0 / (vw ** 3)) * (4.0 / 3.0) * wm_over_wp * I_b
        res = {
            "mode": "detonation",
            "vJ": vJ,
            "K1D": K_b,
            "K1D_frac": K_b / (1.0 + alpha),
            "K_comp": 0.0,
            "K_raref": K_b,
            "K_raref_frac": 1.0,
            "kappa": K_b / alpha,
            "kappa_fit": espinosa_fit_kappa(vw, alpha),
            "Delta_w": (vw - xi_min) / vw,
            "shock_w_over_Rstar": 0.0,
            "comp_w_over_vw": 0.0,
            "raref_w_over_Rstar": vw - xi_min,
            "xi_min": xi_min,
            "xi_max": vw,
        }
        validate_exact_1d_result(res, vw, alpha)
        return res
    vm = CS if vw >= CS else vw

    def shoot(ap):
        A = vm + (1.0 - vm * vm) / (4.0 * vm)
        aq, bq, cq = 3.0 + 3.0 * ap, -4.0 * A, 1.0 - 3.0 * ap
        disc = bq * bq - 4.0 * aq * cq
        if disc < 0.0:
            return None
        vp = (4.0 * A - math.sqrt(disc)) / (2.0 * aq)
        if vp <= 0.0 or vp >= vm:
            return None
        v_ahead = mu_rel(vw, vp)
        if v_ahead <= 0.0 or v_ahead >= 1.0:
            return None
        xs_end, vs_end, lnws_end, I_f, _nf, _pf = integrate_compression_xi(vw, v_ahead, h=h_comp)
        mub = mu_rel(xs_end, vs_end)
        if mub <= 0.0 or xs_end <= 0.0 or abs(mub * xs_end - CS2) > 5e-3:
            return None
        ws_b_over_s = (xs_end / mub) * (1.0 - mub * mub) / (1.0 - xs_end * xs_end)
        wp_over_s = math.exp(-lnws_end) * ws_b_over_s
        return alpha - ap * wp_over_s, vp, xs_end, I_f, wp_over_s

    lo, hi = 1e-6, alpha
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        r = shoot(mid)
        if r is None or r[0] < 0.0:
            hi = mid
        else:
            lo = mid
    sres = shoot(lo)
    if sres is None:
        raise AssertionError("1D shooting failed for alpha={}, vw={}".format(alpha, vw))
    err, vp, xs_end, I_f, wp_over_s = sres
    K_f = (3.0 / (vw ** 3)) * (4.0 / 3.0) * wp_over_s * I_f
    if vw >= CS:
        xi_min, _vf, _lnwf, I_b, _nb, _pb = integrate_rarefaction_v(
            vw, mu_rel(vw, CS), dv_max=dv_raref, rel_cap=rel_cap
        )
        wm_over_s = (vp / CS) * (1.0 - CS2) / (1.0 - vp * vp) * wp_over_s
        K_b = (3.0 / (vw ** 3)) * (4.0 / 3.0) * wm_over_s * I_b
        K = K_f + K_b
        mode = "hybrid"
        raref_w = vw - xi_min
    else:
        K_b = 0.0
        K = K_f
        xi_min = vw
        mode = "deflagration"
        raref_w = 0.0
    res = {
        "mode": mode,
        "vJ": vJ,
        "K1D": K,
        "K1D_frac": K / (1.0 + alpha),
        "K_comp": K_f,
        "K_raref": K_b,
        "K_raref_frac": K_b / K,
        "kappa": K / alpha,
        "kappa_fit": espinosa_fit_kappa(vw, alpha),
        "Delta_w": (xs_end - xi_min) / vw,
        "shock_w_over_Rstar": xs_end - vw,
        "comp_w_over_vw": (xs_end - vw) / vw,
        "raref_w_over_Rstar": raref_w,
        "xi_min": xi_min,
        "xi_max": xs_end,
        "shoot_err": err,
    }
    validate_exact_1d_result(res, vw, alpha)
    return res


def verify_data_manifest():
    man_path = os.path.join(DATA_DIR, "manifest.json")
    with open(man_path, "r") as f:
        man = json.load(f)["files"]
    actual = sorted(fn for fn in os.listdir(DATA_DIR) if fn != "manifest.json")
    if actual != sorted(man.keys()):
        raise AssertionError("data/ directory mismatch: {} vs {}".format(actual, sorted(man.keys())))
    for fn, meta in man.items():
        with open(os.path.join(DATA_DIR, fn), "rb") as f:
            b = f.read()
        if len(b) != meta["bytes"] or sha256_bytes(b) != meta["sha256"]:
            raise AssertionError("Integrity failure on data/{}".format(fn))
    solve_orig = read_gz_text(os.path.join(DATA_DIR, "solve.cpp.gz"))
    solve_fixed = read_gz_text(os.path.join(DATA_DIR, "solve_fixed.cpp.gz"))
    orig_sha = sha256_bytes(solve_orig.encode("utf-8"))
    if not orig_sha.startswith(EXPECTED_ORIG_SOLVE_SHA256):
        raise AssertionError("Unexpected solve.cpp SHA-256: {}".format(orig_sha))
    for needle in ("is_nyq", "k>=M_PI", "hist.push_back({t,g[3]})", "dt_cfg", "gw_every_cfg"):
        if needle not in solve_fixed:
            raise AssertionError("Missing patch marker '{}' in solve_fixed.cpp".format(needle))
    return len(man), orig_sha


def run_core_checks(shards, aux):
    # 1. Per-shard completeness, conservation, CRN identity, GW decomposition
    shard_metrics = []
    max_dE = 0.0
    max_Sx = 0.0
    max_miss = 0.0
    max_kpi = 0.0
    for i, d in enumerate(shards):
        check_all_finite(d)
        alpha_e, vw_e, nbt_e, nb_e = EXPECTED_GRID[i]
        if d["problem"] != "PC-14511":
            raise AssertionError("Shard {}: wrong problem {}".format(i, d["problem"]))
        if abs(d["cs2"] - CS2) > 1e-6 or d["slow"] != 0 or d["growth"] != 0 or d["HR"] != 0:
            raise AssertionError("Shard {}: unexpected model flags".format(i))
        if d["N"] != 192 or d["wall_width"] != 1.0 or d["final"] is not True:
            raise AssertionError("Shard {}: bad grid/final flags".format(i))
        if abs(d["alpha"] - alpha_e) > 1e-12 or abs(d["vw"] - vw_e) > 1e-12 or d["Nbubbles"] != nb_e:
            raise AssertionError("Shard {}: parameter mismatch".format(i))
        rstar_exp = d["N"] / (nb_e ** (1.0 / 3.0))
        if abs(d["Rstar"] - rstar_exp) > 1e-3:
            raise AssertionError("Shard {}: Rstar mismatch {} vs {}".format(i, d["Rstar"], rstar_exp))
        beta_exp = vw_e * ((8.0 * math.pi * nbt_e) ** (1.0 / 3.0)) / d["N"]
        if abs(d["beta"] - beta_exp) > 1e-5:
            raise AssertionError("Shard {}: beta mismatch {} vs {}".format(i, d["beta"], beta_exp))
        if abs((d["t_end"] - d["t_complete"]) / d["Rstar"] - 5.0) > 1e-4:
            raise AssertionError("Shard {}: t_end != t_complete + 5 R*".format(i))
        if not (-1e-3 <= d["t_now"] - d["t_end"] < 0.25 + 1e-3):
            raise AssertionError("Shard {}: unexpected t_now overshoot {}".format(i, d["t_now"] - d["t_end"]))

        ts = d["timeseries"]
        if ts[-1][1] != 0.0:
            raise AssertionError("Shard {}: incomplete phase transition fv_end={}".format(i, ts[-1][1]))
        E0 = ts[0][3]
        if abs(E0 - (1.0 + d["alpha"])) > 1e-9:
            raise AssertionError("Shard {}: E0 mismatch vs 1+alpha: {}".format(i, E0 - (1.0 + d["alpha"])))
        dE = max(abs(r[3] - E0) / E0 for r in ts)
        sx = max(abs(r[4]) for r in ts)
        max_dE = max(max_dE, dE)
        max_Sx = max(max_Sx, sx)
        if dE > 1e-11:
            raise AssertionError("Shard {}: energy drift {} > 1e-11".format(i, dE))
        if sx > 1e-15:
            raise AssertionError("Shard {}: momentum drift {} > 1e-15".format(i, sx))

        gw = d["gw"]
        hist = d["gw_history"]
        kb = d["k_bins"]
        kR = d["kRstar_bins"]
        sL, sT, sM, sF = sum(gw["LL"]), sum(gw["TT"]), sum(gw["MIX_LT"]), sum(gw["FULL"])
        if min(sL, sT, sM, sF) <= 0.0:
            raise AssertionError("Shard {}: non-positive GW sum".format(i))
        miss = abs(sF - sum(hist[-1]["FULL"])) / sF
        max_miss = max(max_miss, miss)
        if miss > 1e-7:
            raise AssertionError("Shard {}: hist[-1] disagrees with gw FULL by {}".format(i, miss))
        k_gt_pi = sum(gw["FULL"][b] for b in range(len(kb)) if kb[b] > math.pi)
        max_kpi = max(max_kpi, k_gt_pi)
        if k_gt_pi != 0.0:
            raise AssertionError("Shard {}: non-zero GW power for k > pi: {}".format(i, k_gt_pi))
        ll_f, tt_f, mix_f = sL / sF, sT / sF, sM / sF
        interf_f = (sF - (sL + sT + sM)) / sF
        if not (0.98 < ll_f < 1.0):
            raise AssertionError("Shard {}: LL/FULL out of bounds: {}".format(i, ll_f))
        if tt_f >= 1e-5:
            raise AssertionError("Shard {}: TT/FULL {} >= 1e-5".format(i, tt_f))
        if mix_f >= 1e-2:
            raise AssertionError("Shard {}: MIX_LT/FULL {} >= 1e-2".format(i, mix_f))

        # Post-completion kinetic decay and non-stationary integral(K^2 dt)
        tc, R, a = d["t_complete"], d["Rstar"], d["alpha"]
        ts_post = [r for r in ts if r[0] >= tc]
        t_rel = [(r[0] - tc) / R for r in ts_post]
        Kf = [r[2] / (1.0 + a) for r in ts_post]
        gam_K = -linfit(t_rel, [math.log(k) for k in Kf])[0]
        intK2 = trapz([k * k for k in Kf], t_rel)
        Kmax = max(r[2] for r in ts)
        Kmax_f = Kmax / (1.0 + a)
        Kc = min(ts, key=lambda r: abs(r[0] - tc))[2]
        Kend = ts[-1][2]
        hpost = [h for h in hist if h["t"] >= tc - 1e-6]
        if len(hpost) != 21:
            raise AssertionError("Shard {}: expected 21 post-completion hist entries, got {}".format(i, len(hpost)))
        S_end = sF / (R * R * (1.0 + a) ** 2)
        S_tc = sum(hpost[0]["FULL"]) / (R * R * (1.0 + a) ** 2)
        S_post = S_end - S_tc
        Uf_max = math.sqrt(0.75 * Kmax)
        # FWHM and peak of b*FULL / (R*(1+a))^2 on [1.8, 30]
        ok_b = [b for b in range(1, len(kb)) if kb[b] <= math.pi and gw["FULL"][b] > 0.0]
        kR_ok = [kR[b] for b in ok_b]
        y_ok = [b * gw["FULL"][b] / (R * R * (1.0 + a) ** 2) for b in ok_b]
        kg_f = geomspace(1.8, 30.0, 200)
        yf = [log_log_interp(kR_ok, y_ok, q) for q in kg_f]
        ip = max(range(len(yf)), key=lambda idx: yf[idx])
        above = [math.log(kg_f[idx]) for idx, val in enumerate(yf) if val >= 0.5 * yf[ip]]
        fwhm_dex = (above[-1] - above[0]) / math.log(10.0)
        # UV slopes on fixed kR* and fixed k*dx
        def slope_on(xs_all, ys_all, lo, hi):
            xs_s, ys_s = [], []
            for x, y in zip(xs_all, ys_all):
                if lo <= x <= hi:
                    xs_s.append(math.log(x))
                    ys_s.append(math.log(y))
            return linfit(xs_s, ys_s)[0]

        kb_ok = [kb[b] for b in ok_b]
        shard_metrics.append({
            "shard": i,
            "alpha": a,
            "vw": d["vw"],
            "Nb_target": nbt_e,
            "Nbubbles": d["Nbubbles"],
            "Rstar": R,
            "L_over_Rstar": d["N"] / R,
            "dwall_over_Rstar": d["wall_width"] / R,
            "beta": d["beta"],
            "t_complete": tc,
            "t_end": d["t_end"],
            "t_now": d["t_now"],
            "steps": d["steps"],
            "dE_over_E0": dE,
            "max_abs_Sx": sx,
            "K_max": Kmax,
            "K_tc": Kc,
            "K_end": Kend,
            "K_decay_ratio": Kend / Kmax,
            "Uf_max": Uf_max,
            "fTv_end": ts[-1][5],
            "fTq_end": ts[-1][6],
            "fTS_end": ts[-1][7],
            "fTv_over_Uf_end2": ts[-1][5] / (0.75 * Kend),
            "gw_LL_sum": sL,
            "gw_TT_sum": sT,
            "gw_MIX_sum": sM,
            "gw_FULL_sum": sF,
            "S_norm_total": S_end,
            "S_norm_post": S_post,
            "frac_at_tc": S_tc / S_end,
            "LL_over_FULL": ll_f,
            "TT_over_FULL": tt_f,
            "MIX_over_FULL": mix_f,
            "interf_over_FULL": interf_f,
            "gam_K_per_Rstar": gam_K,
            "tau_decay_over_Rstar": 1.0 / gam_K,
            "tau_decay_over_tau_sh": Uf_max / gam_K,
            "int_Kfrac2_dtau": intK2,
            "S_post_over_intK2": S_post / intK2,
            "attenuation_factor": intK2 / (5.0 * Kmax_f * Kmax_f),
            "kR_peak_bF": kg_f[ip],
            "y_peak_bF": yf[ip],
            "FWHM_dex": fwhm_dex,
            "uv_slope_kR_12_30": slope_on(kR_ok, y_ok, 12.0, 30.0),
            "uv_slope_kd_0p2_0p7": slope_on(kb_ok, y_ok, 0.2, 0.7),
        })

    # CRN bubble-layout identity check
    for i0, i1 in [(0, 4), (2, 6), (1, 5), (3, 7)]:
        b0, b1 = shards[i0]["bubbles"], shards[i1]["bubbles"]
        if len(b0) != len(b1):
            raise AssertionError("CRN bubble count mismatch for ({}, {})".format(i0, i1))
        for p0, p1 in zip(b0, b1):
            if any(abs(p0[k] - p1[k]) > 1e-12 for k in range(4)):
                raise AssertionError("CRN bubble mismatch for ({}, {})".format(i0, i1))
    for i0, i1 in [(0, 2), (4, 6), (1, 3), (5, 7)]:
        v0, v1 = shards[i0]["vw"], shards[i1]["vw"]
        b0, b1 = shards[i0]["bubbles"], shards[i1]["bubbles"]
        for p0, p1 in zip(b0, b1):
            if any(abs(p0[k] - p1[k]) > 1e-12 for k in range(3)):
                raise AssertionError("CRN position mismatch across vw for ({}, {})".format(i0, i1))
            if abs(v0 * p0[3] - v1 * p1[3]) > 2e-4:
                raise AssertionError("CRN vw*t mismatch across vw for ({}, {})".format(i0, i1))
        if abs(v0 * shards[i0]["t_complete"] - v1 * shards[i1]["t_complete"]) > 1e-3:
            raise AssertionError("t_complete*vw mismatch for ({}, {})".format(i0, i1))

    # Cross-Nb R*^2*(1+alpha)^2 invariance check
    r2_invariance = {}
    for i0, i1 in [(0, 1), (2, 3), (4, 5), (6, 7)]:
        s0, s1 = shard_metrics[i0]["S_norm_total"], shard_metrics[i1]["S_norm_total"]
        rel = (s1 - s0) / s0
        if abs(rel) > 0.035:
            raise AssertionError("S_norm_total invariance broken ({}, {}): rel={}".format(i0, i1, rel))
        r2_invariance["pair_{}_{}".format(i0, i1)] = {
            "S_norm_Nb57": s0,
            "S_norm_Nb135": s1,
            "rel_diff": rel,
        }

    # Non-stationarity S_post / intK2 stability across 4.3x range in intK2
    sp_ratios = [m["S_post_over_intK2"] for m in shard_metrics]
    sp_mean = sum(sp_ratios) / len(sp_ratios)
    if max(abs(r - sp_mean) / sp_mean for r in sp_ratios) > 0.17:
        raise AssertionError("S_post/intK2 varies by >17%: {}".format(sp_ratios))

    # 2. Exact 1D self-similar hydro + validation against Espinosa fit + sph1d convergence table
    exact_1d = {}
    ode_step_rel_diffs = {}
    for a in (0.055, 0.075):
        for vw in (0.54, 0.65):
            res = exact_1d_bag(vw, a)
            fit_err = abs(res["kappa"] - res["kappa_fit"]) / res["kappa_fit"]
            if fit_err > 0.04:
                raise AssertionError("1D kappa disagrees with Espinosa fit: {}".format(fit_err))
            key = "a{}_vw{}".format(a, vw)
            exact_1d[key] = res
    # Sanity checks on deflagration (0.40), detonation (0.90), and CJ detonation (vJ) branches
    for vw_chk in (0.40, 0.90):
        res_chk = exact_1d_bag(vw_chk, 0.055)
        fit_err = abs(res_chk["kappa"] - res_chk["kappa_fit"]) / res_chk["kappa_fit"]
        if fit_err > 0.03:
            raise AssertionError("1D branch sanity check failed at vw={}: {}".format(vw_chk, fit_err))
    res_cj = exact_1d_bag(jouguet_speed(0.055), 0.055)
    validate_exact_1d_result(res_cj, jouguet_speed(0.055), 0.055)
    # Step-halving ODE convergence check (h, dv_max, rel_cap) vs half step -> < 1e-8
    for a, vw in ((0.055, 0.54), (0.055, 0.65), (0.075, 0.54), (0.075, 0.65)):
        key = "a{}_vw{}".format(a, vw)
        r_coarse = exact_1d_bag(vw, a, h_comp=2e-4, dv_raref=2e-4, rel_cap=0.04)
        rel_d = abs(r_coarse["K1D"] - exact_1d[key]["K1D"]) / exact_1d[key]["K1D"]
        if rel_d >= 1e-8:
            raise AssertionError("1D ODE step-halving check failed at {}: {}".format(key, rel_d))
        ode_step_rel_diffs[key] = rel_d

    # Attach 3D/1D ratios
    for m in shard_metrics:
        r1 = exact_1d["a{}_vw{}".format(m["alpha"], m["vw"])]
        m["K1D"] = r1["K1D"]
        m["Kmax_over_K1D"] = m["K_max"] / r1["K1D"]
        m["shock_w_cells"] = r1["shock_w_over_Rstar"] * m["Rstar"]
        m["dwall_over_Delta_w_Rstar"] = m["dwall_over_Rstar"] / r1["Delta_w"]

    # Check sph1d_fv convergence table
    sph_rows = aux["sph1d_fv_convergence"]
    if len(sph_rows) != 24:
        raise AssertionError("Expected 24 sph1d_fv rows, got {}".format(len(sph_rows)))
    sph_lookup = {}
    for row in sph_rows:
        key = (row["alpha"], row["vw"], row["NR"])
        sph_lookup[key] = row["K"]
        if row["NR"] == 800:
            k1 = exact_1d["a{}_vw{}".format(row["alpha"], row["vw"])]["K1D"]
            ratio = row["K"] / k1
            # At d_wall=1, NR=800 approaches K1D monotonically from below:
            # 98.8-98.9% (deflagrations) and 95.9-96.8% (hybrids).
            if not (0.955 <= ratio <= 1.005):
                raise AssertionError("sph1d NR=800 disagrees with exact 1D at {}: ratio={}".format(key, ratio))
    # Verify NR=37 sign flip at alpha=0.055
    da = math.log(0.075 / 0.055)
    dv = math.log(0.65 / 0.54)
    sph_exponents = {}
    for nr in (37, 50, 100, 200, 400, 800):
        sph_exponents["NR_{}".format(nr)] = {
            "dlnK2_dlna_vw0p54": 2.0 * math.log((sph_lookup[(0.075, 0.54, nr)] / 1.075) / (sph_lookup[(0.055, 0.54, nr)] / 1.055)) / da,
            "dlnK2_dlna_vw0p65": 2.0 * math.log((sph_lookup[(0.075, 0.65, nr)] / 1.075) / (sph_lookup[(0.055, 0.65, nr)] / 1.055)) / da,
            "dlnK2_dlnvw_a0p055": 2.0 * math.log(sph_lookup[(0.055, 0.65, nr)] / sph_lookup[(0.055, 0.54, nr)]) / dv,
            "dlnK2_dlnvw_a0p075": 2.0 * math.log(sph_lookup[(0.075, 0.65, nr)] / sph_lookup[(0.075, 0.54, nr)]) / dv,
        }
    if sph_exponents["NR_37"]["dlnK2_dlnvw_a0p055"] >= 0.0:
        raise AssertionError("Expected NR=37 sign flip in sph1d dlnK2/dlnvw")
    exact_exponents = {
        "dlnK2_dlna_vw0p54": 2.0 * math.log(exact_1d["a0.075_vw0.54"]["K1D_frac"] / exact_1d["a0.055_vw0.54"]["K1D_frac"]) / da,
        "dlnK2_dlna_vw0p65": 2.0 * math.log(exact_1d["a0.075_vw0.65"]["K1D_frac"] / exact_1d["a0.055_vw0.65"]["K1D_frac"]) / da,
        "dlnK2_dlnvw_a0p055": 2.0 * math.log(exact_1d["a0.055_vw0.65"]["K1D_frac"] / exact_1d["a0.055_vw0.54"]["K1D_frac"]) / dv,
        "dlnK2_dlnvw_a0p075": 2.0 * math.log(exact_1d["a0.075_vw0.65"]["K1D_frac"] / exact_1d["a0.075_vw0.54"]["K1D_frac"]) / dv,
    }
    exponents_3d = {
        "dlnKmax2_dlna_vw0p54_Nb57": 2.0 * math.log((shard_metrics[4]["K_max"] / 1.075) / (shard_metrics[0]["K_max"] / 1.055)) / da,
        "dlnKmax2_dlna_vw0p54_Nb135": 2.0 * math.log((shard_metrics[5]["K_max"] / 1.075) / (shard_metrics[1]["K_max"] / 1.055)) / da,
        "dlnKmax2_dlna_vw0p65_Nb57": 2.0 * math.log((shard_metrics[6]["K_max"] / 1.075) / (shard_metrics[2]["K_max"] / 1.055)) / da,
        "dlnKmax2_dlna_vw0p65_Nb135": 2.0 * math.log((shard_metrics[7]["K_max"] / 1.075) / (shard_metrics[3]["K_max"] / 1.055)) / da,
        "dlnS_dlna_vw0p54_Nb57": math.log(shard_metrics[4]["S_norm_total"] / shard_metrics[0]["S_norm_total"]) / da,
        "dlnS_dlna_vw0p54_Nb135": math.log(shard_metrics[5]["S_norm_total"] / shard_metrics[1]["S_norm_total"]) / da,
        "dlnS_dlna_vw0p65_Nb57": math.log(shard_metrics[6]["S_norm_total"] / shard_metrics[2]["S_norm_total"]) / da,
        "dlnS_dlna_vw0p65_Nb135": math.log(shard_metrics[7]["S_norm_total"] / shard_metrics[3]["S_norm_total"]) / da,
        "dlnKmax2_dlnvw_a0p055_Nb57": 2.0 * math.log(shard_metrics[2]["K_max"] / shard_metrics[0]["K_max"]) / dv,
        "dlnKmax2_dlnvw_a0p055_Nb135": 2.0 * math.log(shard_metrics[3]["K_max"] / shard_metrics[1]["K_max"]) / dv,
        "dlnKmax2_dlnvw_a0p075_Nb57": 2.0 * math.log(shard_metrics[6]["K_max"] / shard_metrics[4]["K_max"]) / dv,
        "dlnKmax2_dlnvw_a0p075_Nb135": 2.0 * math.log(shard_metrics[7]["K_max"] / shard_metrics[5]["K_max"]) / dv,
        "dlnS_dlnvw_a0p055_Nb57": math.log(shard_metrics[2]["S_norm_total"] / shard_metrics[0]["S_norm_total"]) / dv,
        "dlnS_dlnvw_a0p055_Nb135": math.log(shard_metrics[3]["S_norm_total"] / shard_metrics[1]["S_norm_total"]) / dv,
        "dlnS_dlnvw_a0p075_Nb57": math.log(shard_metrics[6]["S_norm_total"] / shard_metrics[4]["S_norm_total"]) / dv,
        "dlnS_dlnvw_a0p075_Nb135": math.log(shard_metrics[7]["S_norm_total"] / shard_metrics[5]["S_norm_total"]) / dv,
    }
    if exponents_3d["dlnKmax2_dlnvw_a0p055_Nb57"] >= 0.0 or exact_exponents["dlnK2_dlnvw_a0p055"] <= 0.0:
        raise AssertionError("Expected 3D vs 1D sign flip on dln(K^2)/dln(vw)")
    # Verify 1D FV (NR in {37,50}) is negative only at (NR=37, alpha=0.055), while 3D K_max^2 is negative at all 4 corners
    if not (
        sph_exponents["NR_37"]["dlnK2_dlnvw_a0p055"] < 0.0
        and sph_exponents["NR_37"]["dlnK2_dlnvw_a0p075"] > 0.0
        and sph_exponents["NR_50"]["dlnK2_dlnvw_a0p055"] > 0.0
        and sph_exponents["NR_50"]["dlnK2_dlnvw_a0p075"] > 0.0
    ):
        raise AssertionError("Unexpected sign pattern in sph1d_fv NR=37/50 dlnK2/dlnvw")
    for k3 in (
        "dlnKmax2_dlnvw_a0p055_Nb57",
        "dlnKmax2_dlnvw_a0p055_Nb135",
        "dlnKmax2_dlnvw_a0p075_Nb57",
        "dlnKmax2_dlnvw_a0p075_Nb135",
    ):
        if exponents_3d[k3] >= 0.0:
            raise AssertionError("Expected negative 3D K_max^2 exponent at {}".format(k3))
    gap_3d_vs_1d_fv = {
        "dlnK2_dlnvw_a0p055_Nb57_minus_NR50": exponents_3d["dlnKmax2_dlnvw_a0p055_Nb57"] - sph_exponents["NR_50"]["dlnK2_dlnvw_a0p055"],
        "dlnK2_dlnvw_a0p055_Nb135_minus_NR37": exponents_3d["dlnKmax2_dlnvw_a0p055_Nb135"] - sph_exponents["NR_37"]["dlnK2_dlnvw_a0p055"],
        "dlnK2_dlnvw_a0p075_Nb57_minus_NR50": exponents_3d["dlnKmax2_dlnvw_a0p075_Nb57"] - sph_exponents["NR_50"]["dlnK2_dlnvw_a0p075"],
        "dlnK2_dlnvw_a0p075_Nb135_minus_NR37": exponents_3d["dlnKmax2_dlnvw_a0p075_Nb135"] - sph_exponents["NR_37"]["dlnK2_dlnvw_a0p075"],
        "dlnK2_dlna_vw0p54_Nb57_minus_exact": exponents_3d["dlnKmax2_dlna_vw0p54_Nb57"] - exact_exponents["dlnK2_dlna_vw0p54"],
        "dlnK2_dlna_vw0p54_Nb135_minus_exact": exponents_3d["dlnKmax2_dlna_vw0p54_Nb135"] - exact_exponents["dlnK2_dlna_vw0p54"],
        "dlnK2_dlna_vw0p65_Nb57_minus_exact": exponents_3d["dlnKmax2_dlna_vw0p65_Nb57"] - exact_exponents["dlnK2_dlna_vw0p65"],
        "dlnK2_dlna_vw0p65_Nb135_minus_exact": exponents_3d["dlnKmax2_dlna_vw0p65_Nb135"] - exact_exponents["dlnK2_dlna_vw0p65"],
    }

    # Check decoupled sph1d_fv (R*/dx vs d_wall/R*) sweep
    def decoupled_row_stats(row):
        ev055 = 2.0 * math.log(row["K_a0p055_vw0p65"] / row["K_a0p055_vw0p54"]) / dv
        ev075 = 2.0 * math.log(row["K_a0p075_vw0p65"] / row["K_a0p075_vw0p54"]) / dv
        ea054 = 2.0 * math.log((row["K_a0p075_vw0p54"] / 1.075) / (row["K_a0p055_vw0p54"] / 1.055)) / da
        ea065 = 2.0 * math.log((row["K_a0p075_vw0p65"] / 1.075) / (row["K_a0p055_vw0p65"] / 1.055)) / da
        return {
            "NR": row["NR"],
            "dwall": row["dwall"],
            "dwall_over_R": row["dwall_over_R"],
            "dlnK2_dlnvw_a0p055": ev055,
            "dlnK2_dlnvw_a0p075": ev075,
            "dlnK2_dlna_vw0p54": ea054,
            "dlnK2_dlna_vw0p65": ea065,
            "rel_err_vw_a0p055": ev055 / exact_exponents["dlnK2_dlnvw_a0p055"] - 1.0,
            "rel_err_vw_a0p075": ev075 / exact_exponents["dlnK2_dlnvw_a0p075"] - 1.0,
        }

    dec_in = aux["sph1d_fv_decoupled"]
    sph_decoupled = {
        "fixed_R_over_dwall_37": [decoupled_row_stats(r) for r in dec_in["fixed_R_over_dwall_37"]],
        "fixed_NR_37": [decoupled_row_stats(r) for r in dec_in["fixed_NR_37"]],
        "fixed_NR_50": [decoupled_row_stats(r) for r in dec_in["fixed_NR_50"]],
        "grid_NR_doverR": [decoupled_row_stats(r) for r in dec_in["grid_NR_doverR"]],
    }
    if len(sph_decoupled["fixed_R_over_dwall_37"]) != 5 or len(sph_decoupled["fixed_NR_37"]) != 6:
        raise AssertionError("Unexpected decoupled sweep lengths")
    if len(sph_decoupled["fixed_NR_50"]) != 3 or len(sph_decoupled["grid_NR_doverR"]) != 28:
        raise AssertionError("Unexpected decoupled grid lengths")
    r_37_1 = sph_decoupled["fixed_R_over_dwall_37"][0]
    r_592_16 = sph_decoupled["fixed_R_over_dwall_37"][-1]
    if r_37_1["dlnK2_dlnvw_a0p055"] >= 0.0 or r_592_16["dlnK2_dlnvw_a0p055"] <= 2.0:
        raise AssertionError("Fixed R/d_wall=37 refinement did not show cell-size recovery")
    r_37_0p1 = [r for r in sph_decoupled["fixed_NR_37"] if abs(r["dwall"] - 0.1) < 1e-9][0]
    if r_37_0p1["dlnK2_dlnvw_a0p055"] >= 0.0:
        raise AssertionError("Expected negative dlnK2/dlnvw at NR=37, dwall=0.1, alpha=0.055")
    for r in sph_decoupled["grid_NR_doverR"]:
        if r["NR"] == 100 and abs(r["dwall_over_R"] - 0.00125) < 1e-9 and abs(r["rel_err_vw_a0p055"]) < 0.40:
            raise AssertionError("Expected NR=100 to fail even at small d_wall/R")
        if r["NR"] == 200 and abs(r["dwall_over_R"] - 0.005) < 1e-9 and abs(r["rel_err_vw_a0p055"]) < 0.20:
            raise AssertionError("Expected (NR=200, d_wall/R=0.005) to exceed 20% error at alpha=0.055")
        if r["NR"] == 400 and abs(r["dwall_over_R"] - 0.010) < 1e-9 and max(abs(r["rel_err_vw_a0p055"]), abs(r["rel_err_vw_a0p075"])) < 0.20:
            raise AssertionError("Expected (NR=400, d_wall/R=0.010) to exceed 20% error at both alpha")
        if r["NR"] >= 400 and r["dwall_over_R"] <= 0.005 + 1e-9:
            if max(abs(r["rel_err_vw_a0p055"]), abs(r["rel_err_vw_a0p075"])) > 0.20:
                raise AssertionError("Decoupled criterion NR>=400 & d_wall/R<=0.005 failed at {}".format(r))
        if r["NR"] == 800 and abs(r["dwall_over_R"] - 0.027) < 1e-9 and abs(r["rel_err_vw_a0p055"]) < 0.45:
            raise AssertionError("Expected NR=800, d_wall/R=0.027 to remain wall-width capped")

    # 3. Spectral sensitivity Jacobian, cosine similarities, Fisher SVD across kR* bands
    dinvR = math.log(shards[0]["Rstar"] / shards[1]["Rstar"])
    dtau = math.log(5.0 / 4.0)

    def spec_on_grid(d, kg, tau_idx):
        R, a = d["Rstar"], d["alpha"]
        kb = d["k_bins"]
        kR = d["kRstar_bins"]
        f = d["gw"]["FULL"] if tau_idx == -1 else d["gw_history"][tau_idx]["FULL"]
        ok = [b for b in range(1, len(kb)) if kb[b] <= math.pi and f[b] > 0.0]
        xs = [kR[b] for b in ok]
        ys = [b * f[b] / (R * R * (1.0 + a) ** 2) for b in ok]
        return [math.log(log_log_interp(xs, ys, q)) for q in kg]

    def mean(v):
        return sum(v) / len(v)

    def std(v):
        mu = mean(v)
        return math.sqrt(sum((x - mu) ** 2 for x in v) / len(v))

    def center_vec(v):
        mu = mean(v)
        return [x - mu for x in v]

    def cos_shape(u, v):
        uc, vc = center_vec(u), center_vec(v)
        nu = math.sqrt(sum(x * x for x in uc))
        nv = math.sqrt(sum(x * x for x in vc))
        return sum(x * y for x, y in zip(uc, vc)) / (nu * nv)

    def shell_stats_for_band(d, kmin, kmax):
        kb, kR, f = d["k_bins"], d["kRstar_bins"], d["gw"]["FULL"]
        inside = [b for b in range(1, len(kb)) if kb[b] <= math.pi and f[b] > 0.0 and kmin <= kR[b] <= kmax]
        ok = [b for b in range(1, len(kb)) if kb[b] <= math.pi and f[b] > 0.0]
        lo_b = max(b for b in ok if kR[b] <= kmin)
        hi_b = min(b for b in ok if kR[b] >= kmax)
        return {
            "count": len(inside),
            "bins": inside,
            "bracketing_count": hi_b - lo_b + 1,
            "bracketing_bins": [lo_b, hi_b],
        }

    jacobian_bands = {}
    for kmax in (10.0, 15.0, 20.0, 30.0, 40.0):
        kg = geomspace(1.8, kmax, 40)
        Se = [spec_on_grid(d, kg, -1) for d in shards]
        S4 = [spec_on_grid(d, kg, -5) for d in shards]
        Ja = [mean([Se[h][j] - Se[l][j] for h, l in ((4, 0), (5, 1), (6, 2), (7, 3))]) / da for j in range(40)]
        Jv = [mean([Se[h][j] - Se[l][j] for h, l in ((2, 0), (3, 1), (6, 4), (7, 5))]) / dv for j in range(40)]
        Jr = [mean([Se[h][j] - Se[l][j] for h, l in ((1, 0), (3, 2), (5, 4), (7, 6))]) / dinvR for j in range(40)]
        Jt = [mean([Se[i][j] - S4[i][j] for i in range(8)]) / dtau for j in range(40)]
        jt_i = [[(Se[i][j] - S4[i][j]) / dtau for j in range(40)] for i in range(8)]
        per_corner_a_tau = {}
        for l, h, label in ((0, 4, "vw0p54_Nb57"), (1, 5, "vw0p54_Nb135"), (2, 6, "vw0p65_Nb57"), (3, 7, "vw0p65_Nb135")):
            ja_c = [(Se[h][j] - Se[l][j]) / da for j in range(40)]
            jt_c = [0.5 * (jt_i[l][j] + jt_i[h][j]) for j in range(40)]
            per_corner_a_tau[label] = cos_shape(ja_c, jt_c)
        per_corner_v_r = {}
        for a_lbl, (s00, s10, s01, s11) in (("a0p055", (0, 2, 1, 3)), ("a0p075", (4, 6, 5, 7))):
            jv_57 = [(Se[s10][j] - Se[s00][j]) / dv for j in range(40)]
            jv_135 = [(Se[s11][j] - Se[s01][j]) / dv for j in range(40)]
            jr_54 = [(Se[s01][j] - Se[s00][j]) / dinvR for j in range(40)]
            jr_65 = [(Se[s11][j] - Se[s10][j]) / dinvR for j in range(40)]
            per_corner_v_r[a_lbl] = {
                "vw_Nb57_vs_invR_vw54": cos_shape(jv_57, jr_54),
                "vw_Nb57_vs_invR_vw65": cos_shape(jv_57, jr_65),
                "vw_Nb135_vs_invR_vw54": cos_shape(jv_135, jr_54),
                "vw_Nb135_vs_invR_vw65": cos_shape(jv_135, jr_65),
                "vw_Nb57_vs_invR_global": cos_shape(jv_57, Jr),
                "vw_Nb135_vs_invR_global": cos_shape(jv_135, Jr),
            }
        I_av = [mean([(Se[6][j] - Se[4][j]) - (Se[2][j] - Se[0][j]), (Se[7][j] - Se[5][j]) - (Se[3][j] - Se[1][j])]) / 2.0 for j in range(40)]
        I_aR = [mean([(Se[5][j] - Se[4][j]) - (Se[1][j] - Se[0][j]), (Se[7][j] - Se[6][j]) - (Se[3][j] - Se[2][j])]) / 2.0 for j in range(40)]
        I_vR = [mean([(Se[3][j] - Se[2][j]) - (Se[1][j] - Se[0][j]), (Se[7][j] - Se[6][j]) - (Se[5][j] - Se[4][j])]) / 2.0 for j in range(40)]
        full_stats = gram_svd_stats([Ja, Jv, Jr, Jt])
        shape_cols = [[x - mean(c) for x in c] for c in (Ja, Jv, Jr, Jt)]
        shape_stats = gram_svd_stats(shape_cols)
        Jr_raw = [x - 2.0 for x in Jr]
        raw_stats = gram_svd_stats([Ja, Jv, Jr_raw, Jt])
        key = "1p8_{}".format(int(kmax))
        jacobian_bands[key] = {
            "kR_min": 1.8,
            "kR_max": kmax,
            "max_kdwall_Nb135": kmax / shards[1]["Rstar"],
            "independent_shells_Nb57": shell_stats_for_band(shards[0], 1.8, kmax),
            "independent_shells_Nb135": shell_stats_for_band(shards[1], 1.8, kmax),
            "params": ["ln_alpha", "ln_vw", "ln_invRstar", "ln_tau_over_Rstar"],
            "means": [mean(Ja), mean(Jv), mean(Jr), mean(Jt)],
            "shape_stds": [std(Ja), std(Jv), std(Jr), std(Jt)],
            "interaction_rms": {
                "alpha_vw": math.sqrt(mean([x * x for x in I_av])),
                "alpha_invRstar": math.sqrt(mean([x * x for x in I_aR])),
                "vw_invRstar": math.sqrt(mean([x * x for x in I_vR])),
            },
            "per_corner_cos_shape": {
                "alpha_vs_tau": per_corner_a_tau,
                "vw_vs_invRstar": per_corner_v_r,
            },
            "full_Snorm": full_stats,
            "shape_only": shape_stats,
            "full_with_Rstar2": raw_stats,
        }

    # Native shell-center (uninterpolated) cos_shape(alpha, tau/R*) on 1.8 <= kR* <= 10
    native_shell_cos_alpha_tau = {}
    for nb_lbl, s00, s10, s01, s11 in (("Nb57", 0, 2, 4, 6), ("Nb135", 1, 3, 5, 7)):
        d0 = shards[s00]
        nbins = [b for b in range(1, len(d0["k_bins"])) if 1.8 <= d0["kRstar_bins"][b] <= 10.0 and d0["k_bins"][b] <= math.pi]
        def ln_native(idx, tidx):
            d = shards[idx]
            R, a = d["Rstar"], d["alpha"]
            f = d["gw"]["FULL"] if tidx == -1 else d["gw_history"][tidx]["FULL"]
            return [math.log(b * f[b] / (R * R * (1.0 + a) ** 2)) for b in nbins]
        for l, h, vw_lbl in ((s00, s01, "vw0p54"), (s10, s11, "vw0p65")):
            ja_n = [(x - y) / da for x, y in zip(ln_native(h, -1), ln_native(l, -1))]
            jt_l = [(x - y) / dtau for x, y in zip(ln_native(l, -1), ln_native(l, -5))]
            jt_h = [(x - y) / dtau for x, y in zip(ln_native(h, -1), ln_native(h, -5))]
            jt_n = [0.5 * (x + y) for x, y in zip(jt_l, jt_h)]
            native_shell_cos_alpha_tau["{}_{}".format(vw_lbl, nb_lbl)] = {
                "n_shells": len(nbins),
                "bins": nbins,
                "cos_shape_alpha_tau": cos_shape(ja_n, jt_n),
            }

    # Verify independent shell counts and sign-cancellation invariants on [1.8, 10]
    b10_j = jacobian_bands["1p8_10"]
    if b10_j["independent_shells_Nb57"]["count"] != 5 or b10_j["independent_shells_Nb135"]["count"] != 7:
        raise AssertionError("Unexpected shell counts on [1.8, 10]")
    if b10_j["shape_only"]["cosine"][0][3] < 0.93:
        raise AssertionError("Expected strong averaged shape collinearity between alpha and tau/R*")
    if abs(b10_j["shape_only"]["cosine"][1][2]) > 0.15:
        raise AssertionError("Expected near-zero averaged shape cos(vw, 1/R*) on [1.8, 10] band")
    for a_lbl in ("a0p055", "a0p075"):
        pcv = b10_j["per_corner_cos_shape"]["vw_vs_invRstar"][a_lbl]
        if pcv["vw_Nb57_vs_invR_global"] <= 0.0 or pcv["vw_Nb135_vs_invR_global"] >= 0.0:
            raise AssertionError("Expected opposite-sign cos(vw, 1/R*) between Nb=57 and Nb=135 at {}".format(a_lbl))
    if jacobian_bands["1p8_40"]["shape_only"]["cosine"][1][2] > -0.95:
        raise AssertionError("Expected strong spurious UV anti-correlation cos(vw, 1/R*) on [1.8, 40]")

    # Pointwise UV diagnostic
    pointwise = {}
    for kR0 in (2, 3, 5, 7, 10, 15, 20, 30, 40, 60):
        Se = [spec_on_grid(d, [float(kR0)], -1)[0] for d in shards]
        pointwise[str(kR0)] = {
            "kd_Nb57": kR0 / shards[0]["Rstar"],
            "kd_Nb135": kR0 / shards[1]["Rstar"],
            "Ja": mean([Se[h] - Se[l] for h, l in ((4, 0), (5, 1), (6, 2), (7, 3))]) / da,
            "Jv": mean([Se[h] - Se[l] for h, l in ((2, 0), (3, 1), (6, 4), (7, 5))]) / dv,
            "J_invRstar": mean([Se[h] - Se[l] for h, l in ((1, 0), (3, 2), (5, 4), (7, 6))]) / dinvR,
        }

    # 4. Exact 2x4 LISA-frame amplitude+peak structural nullspace check
    # Observables: (ln f_p, ln Omega_p) vs (ln T*, ln(H*R*), ln K, ln vw)
    # Fixed tau/R*: ln f_p = ln T* - ln(H*R*) + 0*ln K + s_f*ln vw
    #               ln Omega_p = 0*ln T* + ln(H*R*) + 2*ln K + s_o*ln vw
    # Check rank=2 -> 2 exact zero singular values!
    A_lisa = [
        [1.0, -1.0, 0.0, 0.0],
        [0.0, 1.0, 2.0, 0.0],
    ]
    AtA = [[sum(A_lisa[r][i] * A_lisa[r][j] for r in range(2)) for j in range(4)] for i in range(4)]
    ev_lisa, vec_lisa = jacobi_eig_sym(AtA)
    rank_lisa = sum(1 for x in ev_lisa if x > 1e-10)
    if rank_lisa != 2:
        raise AssertionError("Expected LISA peak+amp map rank 2, got {}".format(rank_lisa))

    # 5. Differential benchmark assertions
    db = aux["differential_benchmarks"]
    for key in ("vw0p54_nyq0_vs_nyq1", "vw0p65_nyq0_vs_nyq1"):
        b = db[key]
        if abs(b["gw_sum"]["FULL"]["rel"]) > 1e-10:
            raise AssertionError("{}: FULL integral shifted {}".format(key, b["gw_sum"]["FULL"]["rel"]))
        if b["max_bin_rel"]["k_lt_pi"]["FULL"]["max_rel"] > 5e-5:
            raise AssertionError("{}: FULL bin shifted too much".format(key))
        if abs(b["fTv_end"]["rel"]) > 5e-4:
            raise AssertionError("{}: fTv_end shifted too much".format(key))
        if b["max_bin_rel"]["k_lt_1p0"]["LL"]["max_rel"] > 2e-4:
            raise AssertionError("{}: resolved k<1 LL shifted too much".format(key))
        if b["max_bin_rel"]["k_lt_pi"]["LL"]["max_rel"] < 0.20:
            raise AssertionError("{}: expected large (>20%) near-Nyquist LL shift".format(key))
    dt_b = db["vw0p54_dt0p25_vs_dt0p125"]
    if abs(dt_b["gw_sum"]["FULL"]["rel"]) > 5e-3 or abs(dt_b["K_end"]["rel"]) > 5e-3:
        raise AssertionError("dt/gw_every benchmark exceeded 0.5% tolerance")

    return {
        "problem": "PC-14511",
        "grid": "2x2x2 factorial (alpha in {0.055, 0.075}, vw in {0.54, 0.65}, Nb_target in {50, 120} -> Nb in {57, 135}), N=192, cs2=1/3, dwall=1.0, dx=1.0, dt=0.25, t_end=t_complete+5*Rstar, seed=14511",
        "conservation": {
            "max_dE_over_E0": max_dE,
            "max_abs_Sx": max_Sx,
            "max_hist_end_miss": max_miss,
            "max_k_gt_pi_sum": max_kpi,
        },
        "rstar2_invariance": r2_invariance,
        "S_post_over_intK2_mean": sp_mean,
        "S_post_over_intK2_max_rel_dev": max(abs(r - sp_mean) / sp_mean for r in sp_ratios),
        "exact_1d_bag": exact_1d,
        "exact_1d_ode_step_rel_diffs": ode_step_rel_diffs,
        "exact_1d_exponents": exact_exponents,
        "sph1d_fv_exponents": sph_exponents,
        "sph1d_fv_decoupled": sph_decoupled,
        "exponents_3d": exponents_3d,
        "gap_3d_vs_1d_fv": gap_3d_vs_1d_fv,
        "shards": shard_metrics,
        "jacobian_bands": jacobian_bands,
        "native_shell_cos_alpha_tau_1p8_10": native_shell_cos_alpha_tau,
        "pointwise_uv_diagnostic": pointwise,
        "lisa_peak_amp_rank": rank_lisa,
        "lisa_peak_amp_eigvals": ev_lisa,
        "differential_benchmarks": db,
    }


def assert_close(a, b, path="root", rtol=1e-6, atol=1e-9):
    if isinstance(a, dict) and isinstance(b, dict):
        if sorted(a.keys()) != sorted(b.keys()):
            raise AssertionError("Key mismatch at {}: {} vs {}".format(path, sorted(a.keys()), sorted(b.keys())))
        for k in a:
            assert_close(a[k], b[k], "{}.{}".format(path, k), rtol, atol)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise AssertionError("Len mismatch at {}".format(path))
        for i, (xa, xb) in enumerate(zip(a, b)):
            assert_close(xa, xb, "{}[{}]".format(path, i), rtol, atol)
    elif isinstance(a, bool) or isinstance(b, bool):
        if a is not b:
            raise AssertionError("Bool mismatch at {}: {} vs {}".format(path, a, b))
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if abs(a - b) > max(atol, rtol * max(abs(a), abs(b))):
            raise AssertionError("Value mismatch at {}: {} vs {}".format(path, a, b))
    elif a != b:
        raise AssertionError("Mismatch at {}: {} vs {}".format(path, a, b))


def expect_fail(name, fn):
    try:
        fn()
    except AssertionError:
        return name
    raise AssertionError("Tamper test '{}' unexpectedly PASSED!".format(name))


def run_tamper_tests(shards, aux, summary):
    passed = []

    def t1():
        s = copy.deepcopy(shards)
        s[0]["timeseries"][-1][3] *= (1.0 + 1e-7)
        run_core_checks(s, aux)
    passed.append(expect_fail("energy_drift_1e-7", t1))

    def t2():
        s = copy.deepcopy(shards)
        s[4]["gw"]["FULL"][5] *= 1.02
        run_core_checks(s, aux)
    passed.append(expect_fail("gw_full_hist_mismatch_2pct", t2))

    def t3():
        s = copy.deepcopy(shards)
        s[2]["gw"]["FULL"][2] *= 1.25
        s[2]["gw_history"][-1]["FULL"][2] *= 1.25
        run_core_checks(s, aux)
    passed.append(expect_fail("rstar2_scaling_break_25pct", t3))

    def t4():
        s = copy.deepcopy(shards)
        s[1]["gw"]["TT"][3] = 2e-4 * sum(s[1]["gw"]["FULL"])
        run_core_checks(s, aux)
    passed.append(expect_fail("tt_vorticity_bound_exceeded", t4))

    def t5():
        s = copy.deepcopy(shards)
        s[6]["bubbles"][0][0] += 1.0
        run_core_checks(s, aux)
    passed.append(expect_fail("crn_bubble_identity_broken", t5))

    def t6():
        ax = copy.deepcopy(aux)
        for row in ax["sph1d_fv_convergence"]:
            if row["NR"] == 800 and row["alpha"] == 0.055 and row["vw"] == 0.65:
                row["K"] *= 1.05
        run_core_checks(shards, ax)
    passed.append(expect_fail("sph1d_nr800_exact1d_mismatch", t6))

    def t7():
        sm = copy.deepcopy(summary)
        sm["jacobian_bands"]["1p8_40"]["shape_only"]["cosine"][1][2] += 0.05
        assert_close(summary, sm, "summary")
    passed.append(expect_fail("summary_cosine_tamper", t7))

    def t8():
        bad = copy.deepcopy(summary["exact_1d_bag"]["a0.055_vw0.65"])
        bad["K1D"] = bad["K_comp"]
        bad["K1D_frac"] = bad["K_comp"] / 1.055
        bad["K_raref"] = 0.0
        bad["K_raref_frac"] = 0.0
        bad["xi_min"] = 0.65
        bad["raref_w_over_Rstar"] = 0.0
        bad["Delta_w"] = (bad["xi_max"] - bad["xi_min"]) / 0.65
        validate_exact_1d_result(bad, 0.65, 0.055)
    passed.append(expect_fail("rarefaction_ke_dropped", t8))

    def t9():
        ax = copy.deepcopy(aux)
        for row in ax["sph1d_fv_decoupled"]["grid_NR_doverR"]:
            if row["NR"] == 200 and abs(row["dwall_over_R"] - 0.005) < 1e-9:
                row["K_a0p055_vw0p65"] *= 1.03
        run_core_checks(shards, ax)
    passed.append(expect_fail("nr200_d005_criterion_rejected", t9))

    return passed


def main():
    emit = "--emit-summary" in sys.argv
    nfiles, orig_sha = verify_data_manifest()
    shards = [read_gz_json(os.path.join(DATA_DIR, "results_{}.json.gz".format(i))) for i in range(8)]
    aux = read_gz_json(os.path.join(DATA_DIR, "auxiliary_checks.json.gz"))
    computed = run_core_checks(shards, aux)
    computed["orig_solve_sha256"] = orig_sha
    computed["data_file_count"] = nfiles

    summary_path = os.path.join(REPO_DIR, "summary.json")
    if emit:
        with open(summary_path, "w") as f:
            json.dump(computed, f, indent=2, sort_keys=True)
            f.write("\n")
        print("Wrote summary.json")
        return

    with open(summary_path, "r") as f:
        summary = json.load(f)
    assert_close(computed, summary, "summary")
    tamper = run_tamper_tests(shards, aux, summary)

    b10 = computed["jacobian_bands"]["1p8_10"]["shape_only"]
    b10_pc = computed["jacobian_bands"]["1p8_10"]["per_corner_cos_shape"]
    b10_sh57 = computed["jacobian_bands"]["1p8_10"]["independent_shells_Nb57"]["count"]
    b10_sh135 = computed["jacobian_bands"]["1p8_10"]["independent_shells_Nb135"]["count"]
    b40 = computed["jacobian_bands"]["1p8_40"]["shape_only"]
    b40f = computed["jacobian_bands"]["1p8_40"]["full_Snorm"]
    r37_d1 = computed["sph1d_fv_decoupled"]["fixed_R_over_dwall_37"][0]["dlnK2_dlnvw_a0p055"]
    r148_d4 = computed["sph1d_fv_decoupled"]["fixed_R_over_dwall_37"][2]["dlnK2_dlnvw_a0p055"]
    r592_d16 = computed["sph1d_fv_decoupled"]["fixed_R_over_dwall_37"][4]["dlnK2_dlnvw_a0p055"]
    r37_d01 = [r for r in computed["sph1d_fv_decoupled"]["fixed_NR_37"] if abs(r["dwall"] - 0.1) < 1e-9][0]["dlnK2_dlnvw_a0p055"]
    print("PC-14511 VERIFICATION PASSED")
    print("data_files={} orig_solve_sha256={} shards=8/8 final=true non_finite=0".format(nfiles, orig_sha[:16]))
    print("max_dE/E0={:.3e} max_|<Sx>|={:.3e} max_hist_miss={:.3e} max_k>pi={:.3e}".format(
        computed["conservation"]["max_dE_over_E0"],
        computed["conservation"]["max_abs_Sx"],
        computed["conservation"]["max_hist_end_miss"],
        computed["conservation"]["max_k_gt_pi_sum"],
    ))
    print("R*^2*(1+alpha)^2 invariance rel_diffs: {}".format(
        ", ".join("{}={:+.4f}".format(k, v["rel_diff"]) for k, v in sorted(computed["rstar2_invariance"].items()))
    ))
    print("S_post/int(K^2 dtau): mean={:.4f} max_rel_dev={:.4f}".format(
        computed["S_post_over_intK2_mean"], computed["S_post_over_intK2_max_rel_dev"]
    ))
    e055 = computed["exact_1d_bag"]["a0.055_vw0.65"]
    e075 = computed["exact_1d_bag"]["a0.075_vw0.65"]
    max_ode_d = max(computed["exact_1d_ode_step_rel_diffs"].values())
    print("exact_1D [vw=0.65]: a=0.055 K={:.6f} (raref={:.2f}%) dlnK2/dlnvw={:+.3f} | a=0.075 K={:.6f} (raref={:.2f}%) dlnK2/dlnvw={:+.3f} | max_ode_step_rel={:.2e}".format(
        e055["K1D"], 100.0 * e055["K_raref_frac"], computed["exact_1d_exponents"]["dlnK2_dlnvw_a0p055"],
        e075["K1D"], 100.0 * e075["K_raref_frac"], computed["exact_1d_exponents"]["dlnK2_dlnvw_a0p075"],
        max_ode_d,
    ))
    print("dln(K^2)/dln(vw) [a=0.055]: exact_1D={:+.3f} sph1d_NR37={:+.3f} sph1d_NR800={:+.3f} 3D_Nb57={:+.3f} 3D_Nb135={:+.3f}".format(
        computed["exact_1d_exponents"]["dlnK2_dlnvw_a0p055"],
        computed["sph1d_fv_exponents"]["NR_37"]["dlnK2_dlnvw_a0p055"],
        computed["sph1d_fv_exponents"]["NR_800"]["dlnK2_dlnvw_a0p055"],
        computed["exponents_3d"]["dlnKmax2_dlnvw_a0p055_Nb57"],
        computed["exponents_3d"]["dlnKmax2_dlnvw_a0p055_Nb135"],
    ))
    print("sph1d decoupled [a=0.055]: R/d=37 (NR=37,148,592)={:+.3f},{:+.3f},{:+.3f} | NR=37 d=0.1 -> {:+.3f}".format(
        r37_d1, r148_d4, r592_d16, r37_d01
    ))
    print("band [1.8,10] shells: Nb57={} Nb135={} | avg shape cos(alpha,tau/R*)={:+.4f} (corners={:+.2f},{:+.2f},{:+.2f},{:+.2f})".format(
        b10_sh57, b10_sh135, b10["cosine"][0][3],
        b10_pc["alpha_vs_tau"]["vw0p54_Nb57"],
        b10_pc["alpha_vs_tau"]["vw0p54_Nb135"],
        b10_pc["alpha_vs_tau"]["vw0p65_Nb57"],
        b10_pc["alpha_vs_tau"]["vw0p65_Nb135"],
    ))
    print("shape cos(vw, 1/R*): [1.8,10] avg={:+.4f} (a055 Nb57/135 vs global={:+.2f}/{:+.2f}) [1.8,40]={:+.4f} | full_40_at={:+.4f}".format(
        b10["cosine"][1][2],
        b10_pc["vw_vs_invRstar"]["a0p055"]["vw_Nb57_vs_invR_global"],
        b10_pc["vw_vs_invRstar"]["a0p055"]["vw_Nb135_vs_invR_global"],
        b40["cosine"][1][2],
        b40f["cosine"][0][3],
    ))
    print("cond_unit([1.8,10])={:.2f} cond_unit([1.8,40])={:.2f} (1 seed/Nb; [1.8,10] not resolved for vw)".format(
        b10["cond_unit"], b40["cond_unit"]
    ))
    print("LISA (ln f_p, ln Omega_p) map rank={} (exact 2D nullspace)".format(computed["lisa_peak_amp_rank"]))
    print("diff_nyq vw=0.54/0.65: dFULL={:+.2e}/{:+.2e} max_bin_LL(k<pi)={:.3f}/{:.3f} dfTv={:+.2e}/{:+.2e}".format(
        computed["differential_benchmarks"]["vw0p54_nyq0_vs_nyq1"]["gw_sum"]["FULL"]["rel"],
        computed["differential_benchmarks"]["vw0p65_nyq0_vs_nyq1"]["gw_sum"]["FULL"]["rel"],
        computed["differential_benchmarks"]["vw0p54_nyq0_vs_nyq1"]["max_bin_rel"]["k_lt_pi"]["LL"]["max_rel"],
        computed["differential_benchmarks"]["vw0p65_nyq0_vs_nyq1"]["max_bin_rel"]["k_lt_pi"]["LL"]["max_rel"],
        computed["differential_benchmarks"]["vw0p54_nyq0_vs_nyq1"]["fTv_end"]["rel"],
        computed["differential_benchmarks"]["vw0p65_nyq0_vs_nyq1"]["fTv_end"]["rel"],
    ))
    print("tamper_tests_failed_closed={}/9 ({})".format(len(tamper), ", ".join(tamper)))


if __name__ == "__main__":
    main()
