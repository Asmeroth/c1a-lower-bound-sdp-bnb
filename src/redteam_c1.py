"""
Adversarial red-team diagnostics for the C_1a lower-bound certificate.

Tests 500+ diverse densities plus SciPy adversarial optimization (global minimization,
leaves selected by tree depth and stored generator scores). All sample moments,
CSC residuals and eigenvalues are evaluated in float64.
"""

import os
import sys
import gzip
import json
import math
import time
import pickle
import argparse
import urllib.request
from fractions import Fraction
from typing import Dict, List, Tuple, Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_PYLIBS = os.path.join(_ROOT, ".pylibs")
if os.path.isdir(_PYLIBS):
    if _PYLIBS not in sys.path:
        sys.path.insert(0, _PYLIBS)
    if hasattr(os, "add_dll_directory"):
        for _d in os.listdir(_PYLIBS):
            if _d.endswith(".libs"):
                os.add_dll_directory(os.path.join(_PYLIBS, _d))

import numpy as np
from scipy.optimize import minimize
from scipy.signal import fftconvolve

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c1_int_sdp import C1IntConicModel, real_emb
from test_c1_sdp import build_env_matrices


class ExactDensityEvaluator:
    """
    Evaluate analytic cell integrals and the piecewise-linear convolution at its
    breakpoints using float64. The fine grid aligns with the model cells.
    """

    def __init__(self, K: int = 20, N_fine: int = 384):
        assert N_fine % 48 == 0 and N_fine % 64 == 0
        self.K = K
        self.N_fine = N_fine
        self.edges = np.linspace(-0.25, 0.25, N_fine + 1)
        self.dx = 0.5 / N_fine
        self.centers = 0.5 * (self.edges[:-1] + self.edges[1:])

        self.cos_int = np.zeros((K, N_fine), dtype=np.float64)
        self.sin_int = np.zeros((K, N_fine), dtype=np.float64)
        for k in range(1, K + 1):
            w = 2.0 * math.pi * k
            self.cos_int[k - 1] = (np.sin(w * self.edges[1:]) - np.sin(w * self.edges[:-1])) / w
            self.sin_int[k - 1] = (-np.cos(w * self.edges[1:]) + np.cos(w * self.edges[:-1])) / w

    def normalize_density(self, raw: np.ndarray) -> Tuple[np.ndarray, float, np.ndarray, np.ndarray]:
        h = np.maximum(np.asarray(raw, dtype=np.float64), 0.0)
        mass = float(np.sum(h) * self.dx)
        if mass <= 0.0:
            raise ValueError("Density has zero mass")
        h = h / mass
        if float(self.sin_int[0] @ h) < 0.0:
            h = h[::-1].copy()
        a = self.cos_int @ h
        b = self.sin_int @ h
        conv_raw = np.convolve(h, h) * self.dx
        omega = float(np.max(conv_raw))
        return h, omega, a, b

    def cell_masses(self, h: np.ndarray, d: int) -> np.ndarray:
        assert self.N_fine % d == 0
        blk = self.N_fine // d
        return np.sum(h.reshape(d, blk) * self.dx, axis=1)


def route_to_leaf(tree: Dict[str, Any], b: np.ndarray) -> Dict[str, Any]:
    nd = tree
    while nd["type"] != "leaf":
        sk = nd["split_k"]
        mid = float(nd["mid"])
        # At an exact split boundary, try the tighter side or evaluate on exact box side
        nd = nd["left"] if float(b[sk - 1]) <= mid else nd["right"]
    return nd


def leaves_with_depth(nd: Dict[str, Any], depth: int = 0):
    if nd["type"] == "leaf":
        yield nd, depth
    else:
        yield from leaves_with_depth(nd["left"], depth + 1)
        yield from leaves_with_depth(nd["right"], depth + 1)


def box_dist_sq(b: np.ndarray, box: Dict[int, Tuple[Fraction, Fraction]]) -> float:
    d2 = 0.0
    for k, (lo, hi) in box.items():
        bk = float(b[k - 1])
        lf, hf = float(lo), float(hi)
        if bk < lf:
            d2 += (lf - bk) ** 2
        elif bk > hf:
            d2 += (bk - hf) ** 2
    return d2


def check_exact_conic_residual(
    ev: ExactDensityEvaluator,
    h: np.ndarray,
    omega: float,
    a_all: np.ndarray,
    b_all: np.ndarray,
    mdl: C1IntConicModel,
    box_b: Dict[int, Tuple[Fraction, Fraction]],
) -> Tuple[float, float]:
    """
    Evaluate CSC residuals and PSD eigenvalues in float64 for the supplied model.
    When omega > 2, omit only the violated 2 - Omega row.
    """
    K = mdl.K
    d = mdl.d
    L_b = mdl.L_b
    p = ev.cell_masses(h, d)
    a = a_all[:K]
    b = b_all[:K]
    u = a ** 2
    z = b ** 2
    w = a * b
    v = (u + z) ** 2

    x = np.zeros(mdl.n_vars, dtype=np.float64)
    x[mdl.idx_Omega] = omega
    x[mdl.p0:mdl.p0 + d] = p
    x[mdl.a0:mdl.a0 + K] = a
    x[mdl.b0:mdl.b0 + K] = b
    x[mdl.u0:mdl.u0 + K] = u
    x[mdl.z0:mdl.z0 + K] = z
    x[mdl.w0:mdl.w0 + K] = w
    x[mdl.v0:mdl.v0 + K] = v
    if mdl.use_Mb_core:
        for (j, k), idx in mdl.mb_idx.items():
            x[idx] = float(b[j - 1] * b[k - 1])

    A, rhs, _cones, specs = mdl.assemble_box(box_b)
    s = rhs - (A @ x)

    max_viol = 0.0
    min_eig = 1e9
    s2i = 1.0 / math.sqrt(2.0)
    off = 0
    handled_om_ub = False
    for ctype, sz in specs:
        if ctype == "zero":
            max_viol = max(max_viol, float(np.max(np.abs(s[off:off + sz]))))
            off += sz
        elif ctype == "nonneg":
            # Row d+1 of the FIRST (base) nonneg block is (2 - Omega >= 0): skip ONLY when raw omega > 2.0
            sl = s[off:off + sz].copy()
            if not handled_om_ub:
                handled_om_ub = True
                if omega > 2.0:
                    om_ub_row = d + 1
                    assert abs(sl[om_ub_row] - (2.0 - omega)) < 1e-12
                    sl[om_ub_row] = 0.0
            max_viol = max(max_viol, float(np.max(-sl)))
            off += sz
        elif ctype == "soc":
            t0 = float(s[off])
            nrm = math.hypot(float(s[off + 1]), float(s[off + 2]))
            max_viol = max(max_viol, nrm - t0)
            off += 3
        elif ctype == "psd":
            clen = sz * (sz + 1) // 2
            sl = s[off:off + clen]
            Y = np.zeros((sz, sz), dtype=np.float64)
            idx = 0
            for c_idx in range(sz):
                for r_idx in range(c_idx + 1):
                    val = float(sl[idx])
                    if r_idx == c_idx:
                        Y[r_idx, r_idx] = val
                    else:
                        uv = val * s2i
                        Y[r_idx, c_idx] = uv
                        Y[c_idx, r_idx] = uv
                    idx += 1
            min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(Y))))
            off += clen
    return max_viol, min_eig


def generate_suite_a(ev: ExactDensityEvaluator, n_target: int = 520, seed: int = 20261201) -> List[Tuple[str, np.ndarray]]:
    rng = np.random.default_rng(seed)
    x = ev.centers
    n = ev.N_fine
    cases: List[Tuple[str, np.ndarray]] = []

    # Anchor extremes
    cases.append(("uniform_f0", np.ones(n)))
    cases.append(("triangle", np.maximum(0.0, 0.25 - np.abs(x))))
    cases.append(("bathtub_sharp", (np.abs(x) > 0.18).astype(float) * 4.0 + 0.1))
    cases.append(("cloninger_step", (np.abs(x) > 0.16).astype(float) * 2.5 + (np.abs(x) < 0.04).astype(float) * 1.4 + 0.3))
    cases.append(("boundary_spikes", np.exp(-200 * (x + 0.23) ** 2) + np.exp(-200 * (x - 0.23) ** 2)))
    cases.append(("asym_double", 3.0 * np.exp(-150 * (x + 0.17) ** 2) + 1.2 * np.exp(-150 * (x - 0.19) ** 2)))

    # Bathtub & multi-peak sweeps (60)
    for i in range(30):
        c1 = rng.uniform(-0.24, 0.24)
        c2 = rng.uniform(-0.24, 0.24)
        w1 = rng.uniform(0.01, 0.08)
        w2 = rng.uniform(0.01, 0.08)
        amp = rng.uniform(0.2, 5.0)
        bg = rng.uniform(0.0, 0.5)
        cases.append((f"twin_gauss_{i}", amp * np.exp(-((x - c1) / w1) ** 2) + np.exp(-((x - c2) / w2) ** 2) + bg))

    for i in range(30):
        c = rng.uniform(-0.24, 0.24)
        rad = rng.uniform(0.005, 0.12)
        bg = rng.uniform(0.0, 0.2)
        cases.append((f"pulse_{i}", (np.abs(x - c) <= rad).astype(float) + bg))

    # Beta, exponential, sinusoidal families (60)
    for i in range(20):
        lam = rng.uniform(1.0, 20.0)
        cases.append((f"exp_{i}", np.exp(lam * x)))
    for i in range(20):
        u = (x + 0.25) / 0.5
        alpha = rng.uniform(0.2, 2.5)
        beta = rng.uniform(0.2, 2.5)
        cases.append((f"beta_{i}", np.power(np.clip(u, 1e-4, 1.0 - 1e-4), alpha - 1.0) * np.power(np.clip(1.0 - u, 1e-4, 1.0 - 1e-4), beta - 1.0)))
    for i in range(20):
        k = rng.integers(1, 10)
        ph = rng.uniform(0, 2 * math.pi)
        cases.append((f"sinusoid_{i}", 1.0 + 0.98 * np.cos(2 * math.pi * k * x + ph)))

    # Heavy Dirichlet & sparse random mixtures covering remaining slots
    alphas = [0.05, 0.2, 1.0, 5.0]
    grids = [8, 16, 48, 64, 192, n]
    idx = 0
    while len(cases) < n_target:
        g = int(grids[idx % len(grids)])
        al = alphas[(idx // len(grids)) % len(alphas)]
        raw_g = rng.dirichlet(np.full(g, al))
        if idx % 3 == 0:
            raw_g = raw_g ** 2
        cases.append((f"dir_{g}_{al}_{idx}", np.repeat(raw_g, n // g)))
        idx += 1

    return cases


def optimize_weights(ev: ExactDensityEvaluator, n_opt: int, obj_fn, init_logits: np.ndarray, maxiter: int = 120) -> np.ndarray:
    assert ev.N_fine % n_opt == 0
    rep = ev.N_fine // n_opt

    def eval_fn(logits: np.ndarray) -> float:
        lmax = np.max(logits)
        w = np.exp(logits - lmax)
        h = np.repeat(w, rep)
        _, om, a, b = ev.normalize_density(h)
        return float(obj_fn(om, a, b))

    res = minimize(eval_fn, init_logits, method="Powell", options={"maxiter": maxiter, "ftol": 1e-6, "xtol": 1e-6})
    best_w = np.exp(res.x - np.max(res.x))
    return np.repeat(best_w, rep)


def exact_cell_masses(h_vals: np.ndarray, d: int) -> np.ndarray:
    """Exact integral of piecewise-constant normalized density `h_vals` over d uniform cells on [-1/4, 1/4]."""
    n_bins = len(h_vals)
    p = np.zeros(d, dtype=np.float64)
    step = n_bins / d
    dx = 0.5 / n_bins
    cs = np.concatenate([[0.0], np.cumsum(h_vals) * dx])
    for j in range(d):
        x0, x1 = j * step, (j + 1) * step
        i0, i1 = int(math.floor(x0)), int(math.floor(x1))
        v0 = cs[i0] + ((x0 - i0) * h_vals[i0] * dx if i0 < n_bins else 0.0)
        v1 = cs[i1] + ((x1 - i1) * h_vals[i1] * dx if i1 < n_bins else 0.0)
        p[j] = v1 - v0
    return p


def check_b2026_extremal_witness(
    tree: Dict[str, Any], max_k: int
) -> None:
    """
    Compare a float64 replay of the published [B2026] witness with its exact
    reference peak, the routed leaf model, and its stored generator estimate.
    """
    url = "https://raw.githubusercontent.com/jblack874/c1a-n262144/a8bf926/certificate/C1_262144_values.json"
    print(f"\n[B2026 Replay] Downloading 262,144-step witness from {url}...", flush=True)
    with urllib.request.urlopen(url, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    arr = np.array(data["values"] if isinstance(data, dict) else data, dtype=np.float64)
    n_bins = len(arr)
    dx = 0.5 / n_bins
    h = arr / (np.sum(arr) * dx)
    omega = float(np.max(fftconvolve(h, h, mode="full") * dx))

    reference_peak = Fraction(735013052674165058348112707747577856,
                              489139719162107651610797699158672969)
    if n_bins != 262144 or not math.isclose(omega, float(reference_peak), rel_tol=0, abs_tol=1e-12):
        raise ValueError(f"[B2026] Unexpected witness size or FFT peak: N={n_bins}, Omega={omega!r}")

    edges = np.linspace(-0.25, 0.25, n_bins + 1)
    K_max = max_k
    a = np.zeros(K_max, dtype=np.float64)
    b = np.zeros(K_max, dtype=np.float64)
    for k in range(1, K_max + 1):
        w = 2.0 * math.pi * k
        ci = (np.sin(w * edges[1:]) - np.sin(w * edges[:-1])) / w
        si = (-np.cos(w * edges[1:]) + np.cos(w * edges[:-1])) / w
        a[k - 1] = float(ci @ h)
        b[k - 1] = float(si @ h)
    if b[0] < 0.0:
        h = h[::-1].copy()
        b = -b

    lf = route_to_leaf(tree, b)
    assert lf.get("leaf_type") != "infeasible", "Extremal witness landed in Farkas-infeasible leaf!"
    margin = omega - float(lf["dual_safe"])
    assert margin > 0.0, f"[B2026] Lower bound breach: Omega={omega:.10f} <= generator_estimate={lf['dual_safe']:.10f}"

    tcfg = lf["tier"]
    mdl = C1IntConicModel(
        K=tcfg["K"],
        d=tcfg["d"],
        K_f=tcfg["K_f"],
        use_var2=tcfg["use_var2"],
        use_Th=tcfg["use_Th"],
        L_b=tcfg["L_b"],
        use_Mb_core=tcfg["use_Mb_core"],
        K_odd=tcfg.get("K_odd", 0),
        M_slep_g=tcfg.get("M_slep_g", 0),
        branch_k=tcfg["branch_k"],
    )
    Kc, dc = mdl.K, mdl.d
    p = exact_cell_masses(h, dc)
    ak, bk = a[:Kc], b[:Kc]
    uk, zk, wk, vk = ak ** 2, bk ** 2, ak * bk, (ak ** 2 + bk ** 2) ** 2
    x = np.zeros(mdl.n_vars, dtype=np.float64)
    x[mdl.idx_Omega] = omega
    x[mdl.p0:mdl.p0 + dc] = p
    x[mdl.a0:mdl.a0 + Kc] = ak
    x[mdl.b0:mdl.b0 + Kc] = bk
    x[mdl.u0:mdl.u0 + Kc] = uk
    x[mdl.z0:mdl.z0 + Kc] = zk
    x[mdl.w0:mdl.w0 + Kc] = wk
    x[mdl.v0:mdl.v0 + Kc] = vk
    for (jj, kk), idx in mdl.mb_idx.items():
        x[idx] = float(bk[jj - 1] * bk[kk - 1])

    A, rhs, _cones, specs = mdl.assemble_box(lf["box"])
    s = rhs - (A @ x)
    max_viol = 0.0
    min_eig = 1e9
    s2i = 1.0 / math.sqrt(2.0)
    off = 0
    for ct, sz in specs:
        if ct == "zero":
            max_viol = max(max_viol, float(np.max(np.abs(s[off:off + sz]))))
            off += sz
        elif ct == "nonneg":
            max_viol = max(max_viol, float(np.max(-s[off:off + sz])))
            off += sz
        elif ct == "soc":
            max_viol = max(max_viol, math.hypot(s[off + 1], s[off + 2]) - s[off])
            off += 3
        elif ct == "psd":
            clen = sz * (sz + 1) // 2
            sl = s[off:off + clen]
            Y = np.zeros((sz, sz), dtype=np.float64)
            idx = 0
            for c_i in range(sz):
                for r_i in range(c_i + 1):
                    v = float(sl[idx])
                    if r_i == c_i:
                        Y[r_i, r_i] = v
                    else:
                        Y[r_i, c_i] = Y[c_i, r_i] = v * s2i
                    idx += 1
            min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(Y))))
            off += clen

    s_dot_z = float(s @ lf["z_proj"])
    assert max_viol < 1e-11 and min_eig > -1e-11 and s_dot_z >= -1e-12
    print(f"  [B2026 Replay] published exact Omega={reference_peak}")
    print(f"  [B2026 Replay] N={n_bins}, float64 FFT Omega={omega:.15f}, leaf=(K={Kc}, d={dc}), "
          f"generator_estimate={lf['dual_safe']:.10f}, Omega-estimate={margin:+.10f}")
    print(f"  [B2026 Replay, float64] max_viol={max_viol:.3e}, min_eig={min_eig:+.3e}, s^T z_cert={s_dot_z:+.6e} PASSED!", flush=True)


def main():
    parser = argparse.ArgumentParser(description="Adversarial Red-Team Search for C_1a Certificate")
    parser.add_argument("cert_path", nargs="?", default=os.path.join(_ROOT, "certificates", "c1_cert.pkl.gz"))
    parser.add_argument("--check_b2026", action="store_true", help="Also download & audit the [B2026] 262,144-step upper-bound witness")
    args = parser.parse_args()

    t0 = time.time()
    with gzip.open(args.cert_path, "rb") as f:
        payload = pickle.load(f)
    tree = payload["tree"]
    branch_k = payload["branch_k"]
    leaf_depths = list(leaves_with_depth(tree))
    leaves = [lf for lf, _ in leaf_depths]
    depths = {id(lf): depth for lf, depth in leaf_depths}
    opt_leaves = [lf for lf in leaves if lf.get("leaf_type") != "infeasible"]
    inf_leaves = [lf for lf in leaves if lf.get("leaf_type") == "infeasible"]
    print(f"Loaded certificate: {len(leaves)} leaves (opt={len(opt_leaves)}, inf={len(inf_leaves)}), branch_k={branch_k}", flush=True)

    max_k = max(lf["tier"]["K"] for lf in leaves)
    ev = ExactDensityEvaluator(K=max_k, N_fine=384)
    # Sanity check exact f_0 = 2 * 1_{[-1/4, 1/4]} -> Omega == 2.0 exactly
    h0, om0, _, _ = ev.normalize_density(np.ones(ev.N_fine))
    assert abs(om0 - 2.0) < 1e-13, f"Expected f0 Omega=2.0, got {om0}"

    model_cache = {}
    # Counters and residual extrema for each float64 admissibility class.
    csc_stats = {ok: {"samples": 0, "checked": 0, "violation": 0.0, "eigenvalue": math.inf}
                 for ok in (True, False)}

    def report_csc():
        for ok, label in [(True, "Omega<=2, full system"), (False, "Omega>2, cap row omitted")]:
            stats = csc_stats[ok]
            print(f"  [float64 CSC, {label}] samples={stats['samples']}, checked={stats['checked']}", end="")
            if stats["checked"]:
                print(f", max scalar/SOC violation={stats['violation']:.3e}, min PSD eigenvalue={stats['eigenvalue']:+.3e}", end="")
            print()

    min_opt_margin = 1e9
    min_omega_seen = 1e9
    min_omega_name = ""
    farkas_admissible_hits = 0
    farkas_best_dist_admissible = 1e9
    checked_count = 0
    opt_leaf_hits = set()

    def audit_candidate(name: str, raw_h: np.ndarray, check_full_csc: bool = True):
        nonlocal min_opt_margin, min_omega_seen, min_omega_name
        nonlocal farkas_admissible_hits, farkas_best_dist_admissible, checked_count
        h, omega, a, b = ev.normalize_density(raw_h)
        checked_count += 1
        if omega < min_omega_seen:
            min_omega_seen = omega
            min_omega_name = name

        lf = route_to_leaf(tree, b)
        stats = csc_stats[omega <= 2.0]
        stats["samples"] += 1
        if check_full_csc:
            cfg = lf["tier"]
            key = tuple(sorted((k, tuple(v) if k == "branch_k" else v) for k, v in cfg.items()))
            if key not in model_cache:
                model_cache[key] = C1IntConicModel(**cfg)
            viol, meig = check_exact_conic_residual(ev, h, omega, a, b, model_cache[key], lf["box"])
            stats["checked"] += 1
            stats["violation"] = max(stats["violation"], viol)
            stats["eigenvalue"] = min(stats["eigenvalue"], meig)
            assert viol < 1e-11 and meig > -1e-11, f"Primal soundness failed on {name}: viol={viol}, eig={meig}"

        if lf.get("leaf_type") == "infeasible":
            if omega <= 2.0:
                farkas_admissible_hits += 1
                raise AssertionError(f"Admissible (Omega={omega:.6f}<=2) hit Farkas leaf on {name}!")
        else:
            opt_leaf_hits.add(id(lf))
            margin = omega - float(lf["dual_safe"])
            min_opt_margin = min(min_opt_margin, margin)
            assert margin >= -1e-12, f"Lower bound breach on {name}: Omega={omega:.10f} < generator_estimate={lf['dual_safe']:.10f}"
        return omega, a, b, lf

    # --- Suite A: 520 diverse analytical densities ---
    suite_a = generate_suite_a(ev, n_target=520)
    for i, (name, raw) in enumerate(suite_a):
        # Full CSC check on all named extremes + every 4th random density, fast bound check on all
        audit_candidate(name, raw, check_full_csc=(i < 130 or i % 4 == 0))
    print(f"[Suite A] Audited {len(suite_a)} diverse densities: min_omega={min_omega_seen:.6f} ({min_omega_name}), "
          f"min_Omega_minus_generator_estimate={min_opt_margin:+.6f}", flush=True)
    report_csc()

    # --- Suite B1: Global adversarial minimization over M=48 / M=64 bins ---
    rng = np.random.default_rng(777)
    for r in range(8):
        if r == 0:
            # Bathtub warm start
            base_logits = np.where(np.abs(np.linspace(-0.25, 0.25, 48)) > 0.16, 1.5, 0.0)
            n_opt = 48
        else:
            n_opt = 48 if r < 5 else 64
            base_logits = rng.normal(0.0, 1.0, size=n_opt)
        h_adv = optimize_weights(ev, n_opt, lambda om, a, b: om, base_logits, maxiter=40)
        om_adv, _, _, _ = audit_candidate(f"global_opt_{r}", h_adv, check_full_csc=True)
    print(f"[Suite B1] 8 global adversarial minimizations done: global min_omega={min_omega_seen:.6f} ({min_omega_name}), "
          f"min_Omega_minus_generator_estimate={min_opt_margin:+.6f}", flush=True)

    # --- Suite B2: Targeted attack on the 15 tightest optimal leaves ---
    tightest_opt = sorted(opt_leaves, key=lambda lf: lf["dual_safe"])[:15]
    tightest_hits = 0
    for idx, lf in enumerate(tightest_opt):
        box = lf["box"]
        # Seed near box midpoints with bathtub base
        init48 = np.where(np.abs(np.linspace(-0.25, 0.25, 48)) > 0.16, 1.4, 0.0) + rng.normal(0.0, 0.3, size=48)
        h_tgt = optimize_weights(
            ev, 48, lambda om, a, b, _box=box: om + 80.0 * box_dist_sq(b, _box), init48, maxiter=35
        )
        _, _, b_tgt, lf_land = audit_candidate(f"target_opt_{idx}", h_tgt, check_full_csc=True)
        if id(lf_land) == id(lf) or box_dist_sq(b_tgt, box) < 1e-12:
            tightest_hits += 1
    print(f"[Suite B2] {len(tightest_opt)} leaves targeted by lowest generator estimate (min estimate={tightest_opt[0]['dual_safe']:.10f}): "
          f"within_target_tolerance={tightest_hits}/{len(tightest_opt)}, min_Omega_minus_generator_estimate={min_opt_margin:+.6f}", flush=True)

    # --- Suite B3: Targeted attack on 30 Farkas-infeasible leaves ---
    # Pick 15 shallowest (largest volume) + 15 smallest-margin Farkas-infeasible leaves
    inf_by_depth = sorted(inf_leaves, key=lambda lf: depths[id(lf)])[:15]
    inf_by_margin = sorted(inf_leaves, key=lambda lf: lf["farkas_margin"])[:15]
    target_inf = []
    seen_ids = set()
    for lf in inf_by_depth + inf_by_margin:
        if id(lf) not in seen_ids:
            seen_ids.add(id(lf))
            target_inf.append(lf)

    print(f"[Suite B3] {len(target_inf)} distinct targets from {len(inf_by_depth)} shallowest leaves "
          f"and {len(inf_by_margin)} lowest generator Farkas margin estimates", flush=True)
    for idx, lf in enumerate(target_inf):
        box = lf["box"]
        init48 = rng.normal(0.0, 0.8, size=48)
        h_inf = optimize_weights(
            ev, 48,
            lambda om, a, b, _box=box: 50.0 * box_dist_sq(b, _box) + max(0.0, om - 2.0) ** 2,
            init48, maxiter=35,
        )
        om_inf, _, b_inf, _ = audit_candidate(f"target_inf_{idx}", h_inf, check_full_csc=True)
        d2 = box_dist_sq(b_inf, box)
        if om_inf <= 2.0:
            farkas_best_dist_admissible = min(farkas_best_dist_admissible, math.sqrt(d2))
        if d2 == 0.0 and om_inf <= 2.0:
            raise AssertionError(f"Admissible Omega={om_inf} breached Farkas box {idx}!")

    dt = time.time() - t0
    print("\n=== ADVERSARIAL RED-TEAM COUNTEREXAMPLE AUDIT REPORT ===")
    print(f"  Total candidate densities audited : {checked_count}")
    print(f"  Distinct optimal leaves visited   : {len(opt_leaf_hits)} / {len(opt_leaves)}")
    print(f"  Global min ||f*f||_inf observed   : {min_omega_seen:.10f} ({min_omega_name})")
    print(f"  Min Omega minus generator estimate: {min_opt_margin:+.10f}")
    report_csc()
    print(f"  Admissible (<=2) Farkas hits      : {farkas_admissible_hits} samples (tree has {len(inf_leaves)} Farkas leaves)")
    if farkas_best_dist_admissible < 1e8:
        print(f"  Min L2 dist of <=2 dens to Farkas : {farkas_best_dist_admissible:.6f}")
    else:
        print("  Min L2 dist of <=2 dens to Farkas : N/A (no attacked density achieved ||f*f||_inf <= 2.0)")
    print(f"  Red-Team runtime                  : {dt:.2f}s")
    if args.check_b2026:
        check_b2026_extremal_witness(tree, max_k)
    print("  ALL RED-TEAM CHECKS PASSED!")


if __name__ == "__main__":
    main()
