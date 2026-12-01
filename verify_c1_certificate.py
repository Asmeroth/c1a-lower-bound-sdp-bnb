import os
import sys
import gzip
import math
import time
import pickle
import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple, Optional, Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

_PYLIBS = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".pylibs")
if os.path.isdir(_PYLIBS) and _PYLIBS not in sys.path:
    sys.path.insert(0, _PYLIBS)
    if hasattr(os, "add_dll_directory"):
        for _d in os.listdir(_PYLIBS):
            if _d.endswith(".libs"):
                os.add_dll_directory(os.path.join(_PYLIBS, _d))

import numpy as np
import scipy.sparse as sp
from mpmath import iv

iv.dps = 50


class VerificationError(RuntimeError):
    """Raised on any certificate invariant failure (never stripped by python -O)."""


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def iv_from_frac(q: Fraction):
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def iv_cos_sin_extrema(k: int, d: int, j: int):
    """
    Rigorous interval enclosures of:
      C_lo = min_{x in I_j} cos(2*pi*k*x), C_hi = max_{x in I_j} cos(2*pi*k*x),
      S_lo = min_{x in I_j} sin(2*pi*k*x), S_hi = max_{x in I_j} sin(2*pi*k*x),
    on exact rational interval I_j = [-1/4 + j/(2d), -1/4 + (j+1)/(2d)], computed at iv.dps=50.
    """
    a = Fraction(-1, 4) + Fraction(j, 2 * d)
    b = Fraction(-1, 4) + Fraction(j + 1, 2 * d)
    pts_c = [a, b]
    k_lo_c = math.ceil(2 * k * a)
    k_hi_c = math.floor(2 * k * b)
    for m in range(k_lo_c, k_hi_c + 1):
        x = Fraction(m, 2 * k)
        if a <= x <= b:
            pts_c.append(x)

    pts_s = [a, b]
    k_lo_s = math.ceil(2 * k * a - Fraction(1, 2))
    k_hi_s = math.floor(2 * k * b - Fraction(1, 2))
    for m in range(k_lo_s, k_hi_s + 1):
        x = Fraction(2 * m + 1, 4 * k)
        if a <= x <= b:
            pts_s.append(x)

    two_pi_k = 2 * iv.pi * k
    c_vals = [iv.cos(two_pi_k * iv_from_frac(x)) for x in pts_c]
    s_vals = [iv.sin(two_pi_k * iv_from_frac(x)) for x in pts_s]
    c_lo = iv.mpf([min(v.a for v in c_vals), min(v.b for v in c_vals)])
    c_hi = iv.mpf([max(v.a for v in c_vals), max(v.b for v in c_vals)])
    s_lo = iv.mpf([min(v.a for v in s_vals), min(v.b for v in s_vals)])
    s_hi = iv.mpf([max(v.a for v in s_vals), max(v.b for v in s_vals)])
    return c_lo, c_hi, s_lo, s_hi


class StandaloneBaseBuilder:
    """
    Independently reconstructs BOTH the float64 (A_base, b_base) and 50-digit interval (A_base_iv, b_base_iv)
    for a given tier config without importing any solver/model code from src/.
    """

    def __init__(self, cfg: Dict[str, Any]):
        self.cfg = cfg
        K = cfg["K"]
        d = cfg["d"]
        K_f = cfg["K_f"]
        use_var2 = cfg["use_var2"]
        use_Th = cfg["use_Th"]
        L_b = cfg["L_b"]
        use_Mb_core = cfg["use_Mb_core"]
        branch_k = cfg["branch_k"]
        _require(cfg.get("K_odd", 0) == 0 and cfg.get("M_slep_g", 0) == 0,
                 "Standalone verifier requires K_odd == 0 and M_slep_g == 0")
        _require(K >= 4 and d >= 8 and d % 2 == 0 and 2 <= K_f <= K,
                 f"Invalid (K, d, K_f)=({K}, {d}, {K_f})")
        _require(len(branch_k) == len(set(branch_k)) and all(1 <= k <= K for k in branch_k),
                 f"Invalid branch_k={branch_k} for K={K}")
        if use_Mb_core:
            _require(1 <= L_b and 2 * L_b <= K,
                     f"Covariance block C_b requires 1 <= L_b and 2*L_b <= K, got L_b={L_b}, K={K}")
            _require(all(k <= L_b for k in branch_k),
                     f"branch_k={branch_k} exceeds L_b={L_b}")

        self.idx_Omega = 0
        self.p0 = 1
        cur = 1 + d
        self.a0 = cur; cur += K
        self.b0 = cur; cur += K
        self.u0 = cur; cur += K
        self.z0 = cur; cur += K
        self.w0 = cur; cur += K
        self.v0 = cur; cur += K
        self.mb_idx: Dict[Tuple[int, int], int] = {}
        if use_Mb_core:
            for j in range(1, L_b + 1):
                for k in range(j + 1, L_b + 1):
                    self.mb_idx[(j, k)] = cur
                    cur += 1
        self.n_vars = cur
        # Tighter proved a-priori l1 bound X'(K, L_b) = 3 + 4*K + C(L_b, 2):
        #   Omega in [0, 2]; sum p_j = 1 (p >= 0); each M_{b,jk} in [-1, 1];
        #   and per mode k: |a_k|+|b_k| <= sqrt(2*(u_k+z_k)) <= sqrt(2), u_k+z_k <= 1,
        #   |w_k| <= (u_k+z_k)/2 <= 1/2, 0 <= v_k <= 1 => sum_6 <= sqrt(2) + 5/2 < 4.
        self.X_bound = iv.mpf(2 + 1 + 4 * K + len(self.mb_idx))  # X'=88 (K=16), 104 (K=20)

        # Exact float64 & interval COO assembly for A_base, b_base
        self.row_entries: List[List[Tuple[int, Any]]] = []  # each entry: (col, iv_val)
        self.b_iv: List[Any] = []
        self.base_specs: List[Tuple[str, int]] = []
        self._build()

        self.n_base_rows = len(self.b_iv)
        # Also materialize dense-by-row CSR sparse lists & float64 matrix for fast eps check
        rc, cc, vf = [], [], []
        bf = np.zeros(self.n_base_rows, dtype=np.float64)
        self.eps_A_base = iv.mpf(0)
        self.eps_b_base = iv.mpf(0)
        for r_idx, (terms, biv) in enumerate(zip(self.row_entries, self.b_iv)):
            bf_val = float(biv.mid) if not isinstance(biv, (int, float)) else float(biv)
            bf[r_idx] = bf_val
            eb = abs(biv - iv.mpf(bf_val))
            if eb.b > self.eps_b_base.b:
                self.eps_b_base = eb
            for col, viv in terms:
                fv = float(viv.mid) if not isinstance(viv, (int, float)) else float(viv)
                rc.append(r_idx); cc.append(col); vf.append(fv)
                ea = abs(viv - iv.mpf(fv))
                if ea.b > self.eps_A_base.b:
                    self.eps_A_base = ea

        self.c_iv = [iv.mpf(1) if i == self.idx_Omega else iv.mpf(0) for i in range(self.n_vars)]
        self.eps_c = iv.mpf(0)

    def _add_row_iv(self, rhs_const, terms):
        acc: Dict[int, Any] = {}
        c0 = rhs_const if not isinstance(rhs_const, (int, float)) else iv.mpf(rhs_const)
        for vi, cf in terms:
            cf_iv = cf if not isinstance(cf, (int, float)) else iv.mpf(cf)
            if vi is None:
                c0 = c0 + cf_iv
            else:
                acc[vi] = acc[vi] + cf_iv if vi in acc else cf_iv
        row_list = [(vi, -cf_iv) for vi, cf_iv in acc.items() if cf_iv != 0]
        self.row_entries.append(row_list)
        self.b_iv.append(c0)

    def _add_psd_real_iv(self, n, entry_fn):
        s2 = iv.sqrt(2)
        one = iv.mpf(1)
        for s in range(n):
            for r in range(s + 1):
                sc = one if r == s else s2
                acc: Dict[int, Any] = {}
                c0 = iv.mpf(0)
                for vi, cf in entry_fn(r, s):
                    cf_iv = (cf if not isinstance(cf, (int, float)) else iv.mpf(cf)) * sc
                    if vi is None:
                        c0 = c0 + cf_iv
                    else:
                        acc[vi] = acc[vi] + cf_iv if vi in acc else cf_iv
                row_list = [(vi, -cf_iv) for vi, cf_iv in acc.items() if cf_iv != 0]
                self.row_entries.append(row_list)
                self.b_iv.append(c0)

    def _add_psd_herm_iv(self, n, entry_fn):
        def real_entry(R, S):
            if R < n and S < n:
                return entry_fn(R, S)[0]
            if R >= n and S >= n:
                return entry_fn(R - n, S - n)[0]
            return [(vi, -c) for vi, c in entry_fn(R, S - n)[1]]
        self._add_psd_real_iv(2 * n, real_entry)

    def _fh(self, lag):
        if lag == 0:
            return [(None, 1)], []
        al = abs(lag)
        sgn = -1 if lag > 0 else 1
        return [(self.a0 + al - 1, 1)], [(self.b0 + al - 1, sgn)]

    def _gh(self, lag):
        if lag == 0:
            return [(None, 1)], []
        al = abs(lag)
        sgn = -1 if lag > 0 else 1
        return [(self.u0 + al - 1, 1), (self.z0 + al - 1, -1)], [(self.w0 + al - 1, 2 * sgn)]

    def _build(self):
        K, d, K_f = self.cfg["K"], self.cfg["d"], self.cfg["K_f"]
        L_b = self.cfg["L_b"]
        half = iv.mpf(1) / 2

        # 1. ZeroCone(1): sum(p) = 1
        self._add_row_iv(-1, [(self.p0 + j, 1) for j in range(d)])
        self.base_specs.append(("zero", 1))

        # 2. Nonnegative cone
        nn0 = len(self.b_iv)
        for j in range(d):
            self._add_row_iv(0, [(self.p0 + j, 1)])
        self._add_row_iv(0, [(self.idx_Omega, 1)])
        self._add_row_iv(2, [(self.idx_Omega, -1)])
        for k in range(K):
            self._add_row_iv(0, [(self.u0 + k, 1)])
            self._add_row_iv(0, [(self.z0 + k, 1)])
            self._add_row_iv(1, [(self.u0 + k, -1), (self.z0 + k, -1)])
            self._add_row_iv(0, [(self.v0 + k, 1)])
            self._add_row_iv(1, [(self.v0 + k, -1)])
        self._add_row_iv(0, [(self.b0, 1)])
        self._add_row_iv(0, [(self.b0, 1), (self.z0, -1)])
        self._add_row_iv(0, [(self.a0, 1), (self.u0, -1)])
        self._add_row_iv(-1, [(self.idx_Omega, 1)] + [(self.v0 + k, -2) for k in range(K)])

        # Exact interval analytical cell envelopes
        C_lo_iv = [[None] * d for _ in range(K)]
        C_hi_iv = [[None] * d for _ in range(K)]
        S_lo_iv = [[None] * d for _ in range(K)]
        S_hi_iv = [[None] * d for _ in range(K)]
        for k in range(1, K + 1):
            for j in range(d):
                clo, chi, slo, shi = iv_cos_sin_extrema(k, d, j)
                C_lo_iv[k - 1][j] = clo
                C_hi_iv[k - 1][j] = chi
                S_lo_iv[k - 1][j] = slo
                S_hi_iv[k - 1][j] = shi

        for mat_sgn, var_base, mat, p_sgn in [
            (1, self.a0, C_lo_iv, -1),
            (-1, self.a0, C_hi_iv, 1),
            (1, self.b0, S_lo_iv, -1),
            (-1, self.b0, S_hi_iv, 1),
        ]:
            for k in range(K):
                terms = [(var_base + k, mat_sgn)]
                for j in range(d):
                    terms.append((self.p0 + j, p_sgn * mat[k][j]))
                self._add_row_iv(0, terms)

        self.base_specs.append(("nonneg", len(self.b_iv) - nn0))

        # 3. SOC3
        for k in range(K):
            self._add_row_iv(1, [(self.v0 + k, 1)])
            self._add_row_iv(1, [(self.v0 + k, -1)])
            self._add_row_iv(0, [(self.u0 + k, 2), (self.z0 + k, 2)])
            self.base_specs.append(("soc", 3))

        # 4. 3x3 and 2x2 PSD
        for k in range(K):
            def b3(r, s, _k=k):
                return {
                    (0, 0): [(None, 1)], (0, 1): [(self.a0 + _k, 1)], (0, 2): [(self.b0 + _k, 1)],
                    (1, 1): [(self.u0 + _k, 1)], (1, 2): [(self.w0 + _k, 1)], (2, 2): [(self.z0 + _k, 1)],
                }[(r, s)]
            self._add_psd_real_iv(3, b3)
            self.base_specs.append(("psd", 3))
            if self.cfg["use_var2"] and 2 * (k + 1) <= K:
                a2i = self.a0 + (2 * k + 1)
                b2i = self.b0 + (2 * k + 1)
                def b2(r, s, _k=k, _a2=a2i, _b2=b2i):
                    if (r, s) == (0, 0): return [(None, half), (_a2, half), (self.u0 + _k, -1)]
                    if (r, s) == (0, 1): return [(_b2, half), (self.w0 + _k, -1)]
                    return [(None, half), (_a2, -half), (self.z0 + _k, -1)]
                self._add_psd_real_iv(2, b2)
                self.base_specs.append(("psd", 2))

        # 5. M_b and C_b - M_b
        if self.cfg["use_Mb_core"]:
            def mb_var(r, s):
                if r == 0 and s == 0: return [(None, 1)]
                if r == 0: return [(self.b0 + s - 1, 1)]
                if r == s: return [(self.z0 + r - 1, 1)]
                return [(self.mb_idx[(r, s)], 1)]
            self._add_psd_real_iv(L_b + 1, mb_var)
            self.base_specs.append(("psd", L_b + 1))

            def cb_diff(r, s):
                j, k = r + 1, s + 1
                _require(abs(j - k) <= K and 1 <= j + k <= K,
                         f"Cb index out of range: j={j}, k={k}, K={K}")
                a_diff = [(None, half)] if j == k else [(self.a0 + abs(j - k) - 1, half)]
                terms = a_diff + [(self.a0 + (j + k) - 1, -half)]
                for vi, cf in mb_var(j, k):
                    terms.append((vi, -cf))
                return terms
            self._add_psd_real_iv(L_b, cb_diff)
            self.base_specs.append(("psd", L_b))

        # 6. T_f and T_nu
        self._add_psd_herm_iv(K_f + 1, lambda r, s: self._fh(r - s))
        self.base_specs.append(("psd", 2 * (K_f + 1)))

        def tnu(r, s):
            lag = r - s
            r1, i1 = self._fh(lag - 1)
            r2, i2 = self._fh(lag + 1)
            return [(vi, half * cf) for vi, cf in r1] + [(vi, half * cf) for vi, cf in r2], [(vi, half * cf) for vi, cf in i1] + [(vi, half * cf) for vi, cf in i2]
        self._add_psd_herm_iv(K_f, tnu)
        self.base_specs.append(("psd", 2 * K_f))

        # 7. T_g and Om*I - T_g
        self._add_psd_herm_iv(K + 1, lambda r, s: self._gh(r - s))
        self.base_specs.append(("psd", 2 * (K + 1)))

        def om_tg(r, s):
            rg, ig = self._gh(r - s)
            re = ([(self.idx_Omega, 1)] if r == s else []) + [(vi, -cf) for vi, cf in rg]
            im = [(vi, -cf) for vi, cf in ig]
            return re, im
        self._add_psd_herm_iv(K + 1, om_tg)
        self.base_specs.append(("psd", 2 * (K + 1)))

        # 8. Optional T_h
        if self.cfg["use_Th"]:
            def th(r, s):
                al = abs(r - s)
                return [(None, 1)] if al == 0 else [(self.u0 + al - 1, 1), (self.z0 + al - 1, 1)]
            self._add_psd_real_iv(K + 1, th)
            self.base_specs.append(("psd", K + 1))


def certify_psd_block_iv(y_slice: np.ndarray, n: int, sigma_f: float = 1e-10) -> float:
    """
    Algorithm 3 (Kim & Pilanci, arXiv:2606.31182) in 50-digit mpmath.iv interval arithmetic:
    Given svec slice y_slice (column-major upper triangle scaled by sqrt(2)), verify Y >> 0 rigorously
    via floating Cholesky of Y_mid - sigma*I, exact interval triangular solve B = L^{-1},
    Gershgorin bound lambda_max(B^T B) <= lam_plus, and interval Frobenius residual ||E||_F^+.
    Returns rigorous lower bound on lambda_min(Y); raises AssertionError if <= 0.
    """
    s2_iv = iv.sqrt(2)
    # Build Y_iv (n x n symmetric interval matrix) and Y_mid (float64)
    Y_iv = [[None] * n for _ in range(n)]
    Y_mid = np.zeros((n, n), dtype=np.float64)
    idx = 0
    for s in range(n):
        for r in range(s + 1):
            yv = iv.mpf(float(y_slice[idx]))
            if r == s:
                Y_iv[r][r] = yv
                Y_mid[r, r] = float(y_slice[idx])
            else:
                val_iv = yv / s2_iv
                Y_iv[r][s] = val_iv
                Y_iv[s][r] = val_iv
                fval = float(val_iv.mid)
                Y_mid[r, s] = fval
                Y_mid[s, r] = fval
            idx += 1

    # (a) Floating Cholesky of Y_mid - sigma * I
    A_shift = Y_mid - sigma_f * np.eye(n)
    L_fl = np.linalg.cholesky(A_shift)  # raises LinAlgError if not PD

    # Convert L_fl cleanly (exact dyadic) to iv.mpf
    L_iv = [[iv.mpf(float(L_fl[r, s])) for s in range(n)] for r in range(n)]

    # (b) Exact interval inverse B = L^{-1} via forward substitution (B is lower triangular)
    B_iv = [[iv.mpf(0)] * n for _ in range(n)]
    for col in range(n):
        B_iv[col][col] = iv.mpf(1) / L_iv[col][col]
        for row in range(col + 1, n):
            acc = iv.mpf(0)
            for k in range(col, row):
                acc = acc + L_iv[row][k] * B_iv[k][col]
            B_iv[row][col] = (-acc) / L_iv[row][row]

    # C = B^T B (symmetric, only need C_{i,j} upper/lower to get Gershgorin upper bound!)
    lam_plus_up = iv.mpf(0).b
    for i in range(n):
        row_sum_up = iv.mpf(0).b
        diag_up = iv.mpf(0).b
        for j in range(n):
            cij = iv.mpf(0)
            k_start = max(i, j)
            for k in range(k_start, n):
                cij = cij + B_iv[k][i] * B_iv[k][j]
            if i == j:
                diag_up = cij.b
            else:
                row_sum_up = row_sum_up + max(abs(cij.a), abs(cij.b))
        bound_i_up = (iv.mpf(diag_up) + iv.mpf(row_sum_up)).b
        if bound_i_up > lam_plus_up:
            lam_plus_up = bound_i_up

    lam_min_LLT = iv.mpf(1) / iv.mpf(lam_plus_up)  # uses .a for lower bound!

    # (c) Interval Frobenius norm ||E||_F^+ where E = (Y_iv - sigma*I) - L_iv @ L_iv.T
    sig_iv = iv.mpf(sigma_f)
    frob_sq_up = iv.mpf(0)
    for r in range(n):
        for s in range(r, n):
            llt_rs = iv.mpf(0)
            for k in range(r + 1):
                llt_rs = llt_rs + L_iv[r][k] * L_iv[s][k]
            target_rs = Y_iv[r][s] - (sig_iv if r == s else iv.mpf(0))
            err_rs = target_rs - llt_rs
            abs_up = iv.mpf(max(abs(err_rs.a), abs(err_rs.b)))
            mult = 1 if r == s else 2
            frob_sq_up = frob_sq_up + mult * (abs_up * abs_up)
    err_F_up = iv.sqrt(frob_sq_up)

    # (d) Rigorous margin m = sigma + 1/lam_plus - ||E||_F^+
    margin_iv = sig_iv + lam_min_LLT - err_F_up
    margin_low = float(margin_iv.a)
    _require(margin_low > 0.0, f"PSD block (n={n}) failed Algorithm 3: margin_low={margin_low:.3e}")
    return margin_low


_VERIFIER_BASE_CACHE: Dict[Tuple[Any, ...], StandaloneBaseBuilder] = {}


def _get_base_builder(cfg: Dict[str, Any]) -> StandaloneBaseBuilder:
    key = (cfg["K"], cfg["d"], cfg["K_f"], cfg["use_var2"], cfg["use_Th"], cfg["L_b"], cfg["use_Mb_core"], tuple(cfg["branch_k"]))
    if key not in _VERIFIER_BASE_CACHE:
        os.environ["OMP_NUM_THREADS"] = "1"
        os.environ["OPENBLAS_NUM_THREADS"] = "1"
        os.environ["MKL_NUM_THREADS"] = "1"
        os.environ["RAYON_NUM_THREADS"] = "1"
        _VERIFIER_BASE_CACHE[key] = StandaloneBaseBuilder(cfg)
    return _VERIFIER_BASE_CACHE[key]


def _verify_leaf_worker(job: Tuple[int, Dict[str, Any]]):
    leaf_idx, leaf = job
    iv.dps = 50
    cfg = leaf["tier"]
    base = _get_base_builder(cfg)
    box = leaf["box"]
    z = np.asarray(leaf["z_proj"], dtype=np.float64)

    # Assemble box rows in mpmath.iv
    box_rows: List[List[Tuple[int, Any]]] = []
    box_b_iv: List[Any] = []
    bk_list = cfg["branch_k"]

    def add_box_row(rhs_iv, terms):
        acc: Dict[int, Any] = {}
        c0 = rhs_iv
        for col, cf_iv in terms:
            if col is None:
                c0 = c0 + cf_iv
            else:
                acc[col] = acc[col] + cf_iv if col in acc else cf_iv
        box_rows.append([(c, -v) for c, v in acc.items() if v != 0])
        box_b_iv.append(c0)

    for idx_j, j in enumerate(bk_list):
        lj_q, hj_q = box[j]
        lj = iv_from_frac(lj_q)
        hj = iv_from_frac(hj_q)
        bj = base.b0 + j - 1
        zj = base.z0 + j - 1
        aj = base.a0 + j - 1
        wj = base.w0 + j - 1
        add_box_row(-lj, [(bj, iv.mpf(1))])
        add_box_row(hj, [(bj, iv.mpf(-1))])
        add_box_row(-lj * hj, [(bj, lj + hj), (zj, iv.mpf(-1))])
        la = iv.mpf(0) if j == 1 else iv.mpf(-1)
        ha = iv.mpf(1)
        add_box_row(la * lj, [(wj, iv.mpf(1)), (bj, -la), (aj, -lj)])
        add_box_row(ha * hj, [(wj, iv.mpf(1)), (bj, -ha), (aj, -hj)])
        add_box_row(-la * hj, [(bj, la), (aj, hj), (wj, iv.mpf(-1))])
        add_box_row(-ha * lj, [(bj, ha), (aj, lj), (wj, iv.mpf(-1))])
        if cfg["use_Mb_core"]:
            for k in bk_list[idx_j + 1:]:
                lk_q, hk_q = box[k]
                lk = iv_from_frac(lk_q)
                hk = iv_from_frac(hk_q)
                bk = base.b0 + k - 1
                mjk = base.mb_idx[(min(j, k), max(j, k))]
                add_box_row(lj * lk, [(mjk, iv.mpf(1)), (bk, -lj), (bj, -lk)])
                add_box_row(hj * hk, [(mjk, iv.mpf(1)), (bk, -hj), (bj, -hk)])
                add_box_row(-lj * hk, [(bk, lj), (bj, hk), (mjk, iv.mpf(-1))])
                add_box_row(-hj * lk, [(bk, hj), (bj, lk), (mjk, iv.mpf(-1))])

    specs = list(base.base_specs) + [("nonneg", len(box_b_iv))]
    total_rows = base.n_base_rows + len(box_b_iv)
    _require(len(z) == total_rows, f"Leaf {leaf_idx}: len(z)={len(z)} != {total_rows}")

    # 1. Exact Dual-Cone Containment (Algorithm 3 in mpmath.iv)
    off = 0
    min_nn = float("inf")
    min_soc = float("inf")
    min_psd = float("inf")
    for ctype, sz in specs:
        if ctype == "zero":
            off += sz
        elif ctype == "nonneg":
            sl = z[off:off + sz]
            mval = float(np.min(sl))
            _require(mval >= 0.0, f"Leaf {leaf_idx}: negative nonneg dual {mval}")
            min_nn = min(min_nn, mval)
            off += sz
        elif ctype == "soc":
            _require(sz == 3, f"Leaf {leaf_idx}: expected SOC size 3, got {sz}")
            t_iv = iv.mpf(float(z[off]))
            x0_iv = iv.mpf(float(z[off + 1]))
            x1_iv = iv.mpf(float(z[off + 2]))
            soc_m = float((t_iv - iv.sqrt(x0_iv * x0_iv + x1_iv * x1_iv)).a)
            _require(soc_m > 0.0, f"Leaf {leaf_idx}: SOC margin {soc_m}")
            min_soc = min(min_soc, soc_m)
            off += 3
        elif ctype == "psd":
            clen = sz * (sz + 1) // 2
            m_psd = certify_psd_block_iv(z[off:off + clen], sz, sigma_f=1e-10)
            min_psd = min(min_psd, m_psd)
            off += clen

    # 2. Exact Theorem C.1 lower bound (or Farkas Infeasibility Certificate) on INTENDED exact data in mpmath.iv!
    leaf_type = leaf.get("leaf_type", "optimal")
    if leaf_type == "infeasible":
        grad = [iv.mpf(0) for _ in range(base.n_vars)]
    else:
        grad = list(base.c_iv)

    neg_b_dot_z = iv.mpf(0)
    for r_idx, (terms, biv) in enumerate(zip(base.row_entries, base.b_iv)):
        zr = iv.mpf(float(z[r_idx]))
        if zr != 0:
            neg_b_dot_z = neg_b_dot_z - biv * zr
            for col, aiv in terms:
                grad[col] = grad[col] + aiv * zr
    for r_off, (terms, biv) in enumerate(zip(box_rows, box_b_iv)):
        zr = iv.mpf(float(z[base.n_base_rows + r_off]))
        if zr != 0:
            neg_b_dot_z = neg_b_dot_z - biv * zr
            for col, aiv in terms:
                grad[col] = grad[col] + aiv * zr

    r_hat_up = iv.mpf(0).b
    for g in grad:
        ag = max(abs(g.a), abs(g.b))
        if ag > r_hat_up:
            r_hat_up = ag

    pen_iv = iv.mpf(r_hat_up) * base.X_bound
    L_iv = neg_b_dot_z - pen_iv
    if leaf_type == "infeasible":
        farkas_lo = math.nextafter(float(L_iv.a), -math.inf)
        _require(farkas_lo > 0.0, f"Leaf {leaf_idx}: Farkas infeasibility check failed: margin={farkas_lo:.3e}")
        return (leaf_idx, "infeasible", 2.0, farkas_lo, float(r_hat_up), math.nextafter(float(pen_iv.b), math.inf), min_nn, min_soc, min_psd)

    L_cert = math.nextafter(float(L_iv.a), -math.inf)  # strict downward-rounded lower endpoint!
    return (leaf_idx, "optimal", L_cert, math.nextafter(float(neg_b_dot_z.a), -math.inf), float(r_hat_up), math.nextafter(float(pen_iv.b), math.inf), min_nn, min_soc, min_psd)


def verify_partition_completeness(tree: Dict[str, Any], branch_k: List[int]) -> List[Dict[str, Any]]:
    expected_root = {k: (Fraction(0, 1), Fraction(1, 1)) if k == 1 else (Fraction(-1, 1), Fraction(1, 1)) for k in branch_k}
    _require(tree["box"] == expected_root, f"Root box mismatch: {tree['box']} vs {expected_root}")

    leaves: List[Dict[str, Any]] = []
    def walk(node: Dict[str, Any]):
        if node["type"] == "leaf":
            leaves.append(node)
            return
        _require(node["type"] == "split", f"Unexpected node type: {node.get('type')}")
        sk = node["split_k"]
        mid = node["mid"]
        _require(sk in node["box"], f"split_k={sk} missing from box")
        lo, hi = node["box"][sk]
        _require(isinstance(mid, Fraction) and lo < mid < hi, f"Invalid split midpoint {mid} for ({lo}, {hi})")
        exp_left = dict(node["box"]); exp_left[sk] = (lo, mid)
        exp_right = dict(node["box"]); exp_right[sk] = (mid, hi)
        _require(node["left"]["box"] == exp_left, f"Left child box mismatch at split_k={sk}")
        _require(node["right"]["box"] == exp_right, f"Right child box mismatch at split_k={sk}")
        walk(node["left"])
        walk(node["right"])

    walk(tree)
    return leaves


def verify_certificate(cert_path: str, claimed_bound: Optional[str] = None, workers: int = 12) -> float:
    t0 = time.time()
    print(f"Loading certificate: {cert_path}", flush=True)
    with gzip.open(cert_path, "rb") as f:
        payload = pickle.load(f)
        trailing = f.read(1)
        _require(trailing == b"", "Unexpected trailing bytes after pickled certificate payload")

    branch_k = payload["branch_k"]
    leaves = verify_partition_completeness(payload["tree"], branch_k)
    _require(len(leaves) == payload["n_leaves"], f"Leaf count mismatch: {len(leaves)} vs {payload['n_leaves']}")
    print(f"Partition check PASSED: {len(leaves)} leaves cover 100% of exact root domain [0,1]x[-1,1]^{len(branch_k)-1} with 0 gaps.", flush=True)

    # Verify all leaves in parallel using 50-digit mpmath.iv
    min_L = float("inf")
    worst_r = 0.0
    worst_pen = 0.0
    worst_farkas = float("inf")
    n_opt = 0
    n_inf = 0
    min_psd_margin = float("inf")
    min_soc_margin = float("inf")
    min_nn_margin = float("inf")

    done = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_verify_leaf_worker, (i, lf)) for i, lf in enumerate(leaves)]
        for fut in as_completed(futs):
            idx, ltype, L_cert, val_lo, r_up, pen_up, m_nn, m_soc, m_psd = fut.result()
            if ltype == "infeasible":
                n_inf += 1
                worst_farkas = min(worst_farkas, val_lo)
            else:
                n_opt += 1
                min_L = min(min_L, L_cert)
                worst_r = max(worst_r, r_up)
                worst_pen = max(worst_pen, pen_up)
            min_nn_margin = min(min_nn_margin, m_nn)
            min_soc_margin = min(min_soc_margin, m_soc)
            min_psd_margin = min(min_psd_margin, m_psd)
            done += 1
            if done % 100 == 0 or done == len(leaves):
                print(
                    f"  [mpmath.iv dps=50] verified {done}/{len(leaves)} leaves (opt={n_opt}, inf={n_inf}) | "
                    f"min_L={min_L:.8f}, worst_pen={worst_pen:.2e}, min_psd_eig={min_psd_margin:.2e}",
                    flush=True,
                )

    dt = time.time() - t0
    print("\n=== ZERO-GAP EXACT INTERVAL-ARITHMETIC CERTIFICATE REPORT ===", flush=True)
    print(f"  Total leaves verified       : {len(leaves)} (optimal={n_opt}, Farkas-infeasible={n_inf})", flush=True)
    print(f"  Min nonneg dual margin      : {min_nn_margin:.3e} (>= 0)", flush=True)
    print(f"  Min SOC dual margin         : {min_soc_margin:.3e} (> 0)", flush=True)
    print(f"  Min PSD lambda_min (Alg 3)  : {min_psd_margin:.3e} (> 0)", flush=True)
    if n_inf > 0:
        print(f"  Min Farkas infeas. margin   : {worst_farkas:.3e} (> 0)", flush=True)
    print(f"  Worst dual residual r_hat   : {worst_r:.3e}", flush=True)
    print(f"  Worst total penalty Pi_hat  : {worst_pen:.3e}", flush=True)
    sigma_up = math.nextafter(float(iv.sqrt(iv.mpf(2) / iv.mpf(min_L)).b), math.inf)

    def floor_dec(val: float, digits: int = 10) -> str:
        return str(Decimal(val).quantize(Decimal(f"1e-{digits}"), rounding=ROUND_FLOOR))

    def ceil_dec(val: float, digits: int = 10) -> str:
        return str(Decimal(val).quantize(Decimal(f"1e-{digits}"), rounding=ROUND_CEILING))

    min_L_str = floor_dec(min_L, 11)
    sigma_str = ceil_dec(sigma_up, 10)
    print(f"  RIGOROUS CERTIFIED C_1a >=  : {min_L_str}  (raw={min_L:.17g})", flush=True)
    print(f"  Implied Sidon upper bound   : sigma <= {sigma_str}  (raw={sigma_up:.17g})", flush=True)
    print(f"  Verification wall time      : {dt:.2f}s", flush=True)

    if claimed_bound is not None:
        claim_q = Fraction(str(claimed_bound))
        min_L_q = Fraction(min_L)
        _require(
            min_L_q >= claim_q,
            f"Certified bound {min_L:.17g} ({min_L_q}) < exact claimed {claimed_bound} ({claim_q})",
        )
        print(f"  Claim check C_1a >= {claimed_bound}: PASSED! (exact gap = {float(min_L_q - claim_q):+.3e})", flush=True)
    _require(min_L <= 2.0, "Logic check: certified lower bound cannot exceed Omega_ub = 2.0")
    return min_L


if __name__ == "__main__":
    default_cert = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates", "c1_cert.pkl.gz")
    parser = argparse.ArgumentParser()
    parser.add_argument("cert_path", type=str, nargs="?", default=default_cert)
    parser.add_argument("--claim", type=str, default=None, help="Exact decimal or rational lower-bound claim to assert")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    verify_certificate(args.cert_path, claimed_bound=args.claim, workers=args.workers)
