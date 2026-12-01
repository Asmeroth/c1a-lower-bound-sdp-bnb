import os
import sys
import math
import time
from fractions import Fraction
from typing import Dict, List, Tuple, Optional, Any

_PYLIBS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".pylibs")
if os.path.isdir(_PYLIBS):
    if _PYLIBS not in sys.path:
        sys.path.insert(0, _PYLIBS)
    if hasattr(os, "add_dll_directory"):
        for _d in os.listdir(_PYLIBS):
            if _d.endswith(".libs"):
                os.add_dll_directory(os.path.join(_PYLIBS, _d))

import numpy as np
import scipy.sparse as sp
import clarabel

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_c1_sdp import build_env_matrices


def root_sine_box(branch_k: List[int]) -> Dict[int, Tuple[Fraction, Fraction]]:
    """
    Exact integer rational root box for sine moments b_k = int_{-1/4}^{1/4} f(x) sin(2*pi*k*x) dx:
      - k == 1: [0, 1] by WLOG mirror symmetry f(x) -> f(-x) (since |sin(2*pi*x)| <= 1).
      - k >= 2: [-1, 1] (since |sin(2*pi*k*x)| <= 1 and int f = 1).
    """
    return {k: (Fraction(0, 1), Fraction(1, 1)) if k == 1 else (Fraction(-1, 1), Fraction(1, 1)) for k in branch_k}


def build_int_test_functions(d: int, K: int, K_odd: int = 0) -> List[Dict[str, Any]]:
    """
    10 diverse nonnegative piecewise-constant test functions on [-1/4, 1/4]
    with WLOG mirror flip b_1 >= 0, exact analytical cell masses p,
    exact integer Fourier moments a_1..a_K, b_1..b_K, optional odd half-int moments,
    and exact convolution max omega = ||f * f||_inf.
    """
    n_fine = 2304
    assert n_fine % d == 0
    dx = 0.5 / n_fine
    centers = -0.25 + (np.arange(n_fine) + 0.5) * dx
    edges = np.linspace(-0.25, 0.25, n_fine + 1)
    rng = np.random.default_rng(2026)

    funcs = [
        ("uniform", np.ones(n_fine)),
        ("triangle", np.maximum(0.0, 0.25 - np.abs(centers))),
        ("left_exp", np.exp(-8.0 * (centers + 0.25))),
        ("2bump_asym", 2.0 * np.exp(-200 * (centers + 0.14) ** 2) + 1.0 * np.exp(-200 * (centers - 0.16) ** 2)),
        ("3bump", np.exp(-300 * (centers + 0.2) ** 2) + 0.7 * np.exp(-300 * centers ** 2) + 1.3 * np.exp(-300 * (centers - 0.18) ** 2)),
        ("near_ext", (np.abs(centers) > 0.16).astype(float) * 2.5 + (np.abs(centers) < 0.04).astype(float) * 1.4 + 0.3),
        ("soft_edges", 1.8 * np.exp(-40 * (centers + 0.22) ** 2) + 1.8 * np.exp(-40 * (centers - 0.22) ** 2) + 0.4),
        ("left_mid_smooth", 1.6 * np.exp(-50 * (centers + 0.18) ** 2) + 1.1 * np.exp(-50 * centers ** 2) + 0.2),
        ("rand_jagged", rng.uniform(0.0, 1.0, size=n_fine) ** 3),
        ("rand_48step", np.repeat(rng.uniform(0.0, 1.0, size=48) ** 2, n_fine // 48)),
    ]

    cos_int = np.zeros((K, n_fine))
    sin_int = np.zeros((K, n_fine))
    for k in range(1, K + 1):
        w = 2.0 * math.pi * k
        cos_int[k - 1] = (np.sin(w * edges[1:]) - np.sin(w * edges[:-1])) / w
        sin_int[k - 1] = (-np.cos(w * edges[1:]) + np.cos(w * edges[:-1])) / w

    cos_odd_int = np.zeros((K_odd, n_fine))
    sin_odd_int = np.zeros((K_odd, n_fine))
    for r in range(K_odd):
        w = math.pi * (2 * r + 1)
        cos_odd_int[r] = (np.sin(w * edges[1:]) - np.sin(w * edges[:-1])) / w
        sin_odd_int[r] = (-np.cos(w * edges[1:]) + np.cos(w * edges[:-1])) / w

    block = n_fine // d
    out = []
    for name, raw in funcs:
        w = raw / (np.sum(raw) * dx)
        if float(sin_int[0] @ w) < 0.0:
            w = w[::-1].copy()
        p = np.sum(w.reshape(d, block) * dx, axis=1)
        a = cos_int @ w
        b = sin_int @ w
        assert b[0] >= -1e-15
        conv_raw = np.convolve(w, w) * dx
        g_nodes = np.concatenate([[0.0], conv_raw, [0.0]])
        omega = float(np.max(g_nodes))
        rec = {"name": name, "p": p, "a": a, "b": b, "omega": omega}
        if K_odd > 0:
            rec["ao"] = cos_odd_int @ w
            rec["bo"] = sin_odd_int @ w
        out.append(rec)
    return out


def real_emb(H_re: np.ndarray, H_im: np.ndarray) -> np.ndarray:
    return np.block([[H_re, -H_im], [H_im, H_re]])


def sinc_half(u: int) -> float:
    if u == 0:
        return 1.0
    if u % 2 == 0:
        return 0.0
    ang = 0.5 * math.pi * u
    return math.sin(ang) / ang


def run_soundness_gate_int(
    K: int = 24,
    d: int = 48,
    K_f: int = 24,
    L_b: int = 6,
    K_odd: int = 4,
    M_slep_g: int = 4,
) -> None:
    """Verify ALL constraints (envelopes, Parseval, 3x3, 2x2 var, T_f, T_nu, T_g, Om*I-T_g, T_h, M_b/C_b-M_b, odd half-int, box cuts) on 10 test functions."""
    td_list = build_int_test_functions(d, K, K_odd=K_odd)
    C_lo, C_hi, S_lo, S_hi = build_env_matrices(d, [float(k) for k in range(1, K + 1)], -0.25, 0.25)
    if K_odd > 0:
        Co_lo, Co_hi, So_lo, So_hi = build_env_matrices(d, [r + 0.5 for r in range(K_odd)], -0.25, 0.25)
    branch_k = list(range(1, L_b + 1))
    rbox = root_sine_box(branch_k)

    max_viol = 0.0
    min_eig = 1e9

    for td in td_list:
        p, a, b, om = td["p"], td["a"], td["b"], td["omega"]
        u, z, w = a ** 2, b ** 2, a * b
        dh = u + z
        cg = u - z
        sg = 2.0 * w
        v = dh ** 2

        max_viol = max(
            max_viol,
            abs(float(np.sum(p)) - 1.0),
            float(np.max(C_lo @ p - a)),
            float(np.max(a - C_hi @ p)),
            float(np.max(S_lo @ p - b)),
            float(np.max(b - S_hi @ p)),
            -float(b[0]),
            float(z[0] - b[0]),
            float(u[0] - a[0]),
            (1.0 + 2.0 * float(np.sum(v))) - om,
        )

        # 3x3 & 2x2 var
        for k in range(K):
            B3 = np.array([[1.0, a[k], b[k]], [a[k], u[k], w[k]], [b[k], w[k], z[k]]])
            min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(B3))))
            if 2 * (k + 1) <= K:
                a2, b2 = a[2 * k + 1], b[2 * k + 1]
                B2 = np.array([[0.5 * (1.0 + a2) - u[k], 0.5 * b2 - w[k]], [0.5 * b2 - w[k], 0.5 * (1.0 - a2) - z[k]]])
                min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(B2))))

        # C_b - M_b >= 0
        yb = np.concatenate([[1.0], b[:L_b]])
        Mb = np.outer(yb, yb)
        Cb = np.zeros((L_b, L_b))
        for j in range(1, L_b + 1):
            for k in range(1, L_b + 1):
                ajk = 1.0 if j == k else a[abs(j - k) - 1]
                Cb[j - 1, k - 1] = 0.5 * (ajk - a[j + k - 1])
        min_eig = min(
            min_eig,
            float(np.min(np.linalg.eigvalsh(Mb))),
            float(np.min(np.linalg.eigvalsh(Cb - Mb[1:, 1:]))),
        )

        # Tf, Tnu, Tg, Om*I - Tg, Th
        def fh(lag):
            if lag == 0: return 1.0, 0.0
            al = abs(lag)
            return a[al - 1], (-b[al - 1] if lag > 0 else b[al - 1])

        def gh(lag):
            if lag == 0: return 1.0, 0.0
            al = abs(lag)
            return cg[al - 1], (-sg[al - 1] if lag > 0 else sg[al - 1])

        Tf_re = np.array([[fh(r - s)[0] for s in range(K_f + 1)] for r in range(K_f + 1)])
        Tf_im = np.array([[fh(r - s)[1] for s in range(K_f + 1)] for r in range(K_f + 1)])
        Tnu_re = np.array([[0.5 * (fh(r - s - 1)[0] + fh(r - s + 1)[0]) for s in range(K_f)] for r in range(K_f)])
        Tnu_im = np.array([[0.5 * (fh(r - s - 1)[1] + fh(r - s + 1)[1]) for s in range(K_f)] for r in range(K_f)])
        Tg_re = np.array([[gh(r - s)[0] for s in range(K + 1)] for r in range(K + 1)])
        Tg_im = np.array([[gh(r - s)[1] for s in range(K + 1)] for r in range(K + 1)])
        Th = np.array([[1.0 if r == s else dh[abs(r - s) - 1] for s in range(K + 1)] for r in range(K + 1)])
        min_eig = min(
            min_eig,
            float(np.min(np.linalg.eigvalsh(real_emb(Tf_re, Tf_im)))),
            float(np.min(np.linalg.eigvalsh(real_emb(Tnu_re, Tnu_im)))),
            float(np.min(np.linalg.eigvalsh(real_emb(Tg_re, Tg_im)))),
            float(np.min(np.linalg.eigvalsh(real_emb(om * np.eye(K + 1) - Tg_re, -Tg_im)))),
            float(np.min(np.linalg.eigvalsh(Th))),
        )

        # Odd half-int
        if K_odd > 0:
            ao, bo = td["ao"], td["bo"]
            uo, zo, wo = ao ** 2, bo ** 2, ao * bo
            vo = (uo + zo) ** 2
            max_viol = max(
                max_viol,
                float(np.max(Co_lo @ p - ao)),
                float(np.max(ao - Co_hi @ p)),
                float(np.max(So_lo @ p - bo)),
                float(np.max(bo - So_hi @ p)),
                2.0 * float(np.sum(vo)) - om,
            )
            for r in range(K_odd):
                B3o = np.array([[1.0, ao[r], bo[r]], [ao[r], uo[r], wo[r]], [bo[r], wo[r], zo[r]]])
                min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(B3o))))
                if 2 * r + 1 <= K:
                    a_ev = a[2 * r]; b_ev = b[2 * r]
                    B2o = np.array([[0.5 * (1.0 + a_ev) - uo[r], 0.5 * b_ev - wo[r]], [0.5 * b_ev - wo[r], 0.5 * (1.0 - a_ev) - zo[r]]])
                    min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(B2o))))
            # Odd-lag Tg & Om*I - Tg (lags 2*(r-s), since ((2r+1)-(2s+1))/2 = r-s integer!)
            cgo, sgo = uo - zo, 2.0 * wo
            Tgo_re = np.array([[1.0 if r == s else cg[abs(r - s) - 1] for s in range(K_odd)] for r in range(K_odd)])
            Tgo_im = np.array([[0.0 if r == s else (-sg[abs(r - s) - 1] if r > s else sg[abs(r - s) - 1]) for s in range(K_odd)] for r in range(K_odd)])
            min_eig = min(
                min_eig,
                float(np.min(np.linalg.eigvalsh(real_emb(Tgo_re, Tgo_im)))),
                float(np.min(np.linalg.eigvalsh(real_emb(om * np.eye(K_odd) - Tgo_re, -Tgo_im)))),
            )
            # Small coupled half-int Slepian block 0 .. M_slep_g on g:
            def g_half(m):
                if m == 0: return 1.0, 0.0
                am = abs(m)
                if am % 2 == 0:
                    k = am // 2
                    re, im = cg[k - 1], (-sg[k - 1] if m > 0 else sg[k - 1])
                else:
                    r_idx = (am - 1) // 2
                    re, im = cgo[r_idx], (-sgo[r_idx] if m > 0 else sgo[r_idx])
                return re, im
            S_h = np.array([[sinc_half(r - s) for s in range(M_slep_g + 1)] for r in range(M_slep_g + 1)])
            Tgs_re = np.array([[g_half(r - s)[0] for s in range(M_slep_g + 1)] for r in range(M_slep_g + 1)])
            Tgs_im = np.array([[g_half(r - s)[1] for s in range(M_slep_g + 1)] for r in range(M_slep_g + 1)])
            min_eig = min(
                min_eig,
                float(np.min(np.linalg.eigvalsh(real_emb(Tgs_re, Tgs_im)))),
                float(np.min(np.linalg.eigvalsh(real_emb(om * S_h - Tgs_re, -Tgs_im)))),
            )

        # Box cuts check (root & tight)
        tight_box = {}
        for k in branch_k:
            bk = float(b[k - 1])
            lo_r, hi_r = rbox[k]
            lo_q = Fraction(max(float(lo_r), bk - 0.02)).limit_denominator(100000)
            hi_q = Fraction(min(float(hi_r), bk + 0.02)).limit_denominator(100000)
            if float(lo_q) > bk: lo_q = lo_r
            if float(hi_q) < bk: hi_q = hi_r
            tight_box[k] = (lo_q, hi_q)

        for box in (rbox, tight_box):
            for idx_j, j in enumerate(branch_k):
                bj, zj, aj, wj = float(b[j - 1]), float(z[j - 1]), float(a[j - 1]), float(w[j - 1])
                lj, hj = float(box[j][0]), float(box[j][1])
                max_viol = max(max_viol, lj - bj, bj - hj, zj - ((lj + hj) * bj - lj * hj))
                la = 0.0 if j == 1 else -1.0
                ha = 1.0
                max_viol = max(
                    max_viol,
                    (la * bj + lj * aj - la * lj) - wj,
                    (ha * bj + hj * aj - ha * hj) - wj,
                    wj - (la * bj + hj * aj - la * hj),
                    wj - (ha * bj + lj * aj - ha * lj),
                )
                for k in branch_k[idx_j + 1:]:
                    bk = float(b[k - 1])
                    lk, hk = float(box[k][0]), float(box[k][1])
                    mjk = bj * bk
                    max_viol = max(
                        max_viol,
                        (lj * bk + lk * bj - lj * lk) - mjk,
                        (hj * bk + hk * bj - hj * hk) - mjk,
                        mjk - (lj * bk + hk * bj - lj * hk),
                        mjk - (hj * bk + lk * bj - hj * lk),
                    )

    assert max_viol < 1e-11 and min_eig > -1e-11, f"Soundness FAILED: viol={max_viol}, min_eig={min_eig}"
    print(f"Soundness gate PASSED (K={K}, d={d}, K_f={K_f}, L_b={L_b}, K_odd={K_odd}, M_slep_g={M_slep_g}): "
          f"max_viol={max_viol:.2e}, min_eig={min_eig:+.2e}")


class C1IntConicModel:
    """
    Direct sparse Clarabel CSC conic model for the Integer-Frequency + Spatial-p + Unweighted-Bochner-g
    C_1 SDP with sine-mode moment matrix M_b and fast box-cut assembly.
    """

    def __init__(
        self,
        K: int = 24,
        d: int = 64,
        K_f: Optional[int] = None,
        use_var2: bool = True,
        use_Th: bool = True,
        L_b: int = 6,
        use_Mb_core: bool = True,
        K_odd: int = 0,
        M_slep_g: int = 0,
        branch_k: Optional[List[int]] = None,
        omega_ub: Fraction = Fraction(2, 1),
    ):
        if K_f is None:
            K_f = K
        assert K >= 4 and d >= 8 and d % 2 == 0 and 2 <= K_f <= K
        if use_Mb_core:
            assert 1 <= L_b and 2 * L_b <= K
        if branch_k is not None and branch_k:
            assert all(1 <= k <= K for k in branch_k)
            if use_Mb_core:
                assert all(k <= L_b for k in branch_k)
        if K_odd == 0:
            assert M_slep_g == 0, f"M_slep_g={M_slep_g} requires K_odd > 0"
        else:
            assert 2 * K_odd <= K, f"2*K_odd={2*K_odd} exceeds K={K}"
            assert (M_slep_g + 1) // 2 <= K_odd and M_slep_g // 2 <= K, (
                f"M_slep_g={M_slep_g} accesses out-of-range modes for K={K}, K_odd={K_odd}"
            )

        self.K = K
        self.d = d
        self.K_f = K_f
        self.use_var2 = use_var2
        self.use_Th = use_Th
        self.L_b = L_b
        self.use_Mb_core = use_Mb_core
        self.K_odd = K_odd
        self.M_slep_g = M_slep_g
        self.branch_k = list(branch_k) if branch_k is not None else []
        self.omega_ub = omega_ub

        # Variable layout:
        # 0: Omega
        # 1..d: p[0..d-1]
        # Next 6*K: a_1..a_K, b_1..b_K, u_1..u_K, z_1..z_K, w_1..w_K, v_1..v_K
        self.idx_Omega = 0
        self.p0 = 1
        cur = 1 + d
        self.a0 = cur; cur += K
        self.b0 = cur; cur += K
        self.u0 = cur; cur += K
        self.z0 = cur; cur += K
        self.w0 = cur; cur += K
        self.v0 = cur; cur += K

        # Optional M_b off-diagonals for 1 <= j < k <= L_b
        self.mb_idx: Dict[Tuple[int, int], int] = {}
        if use_Mb_core:
            for j in range(1, L_b + 1):
                for k in range(j + 1, L_b + 1):
                    self.mb_idx[(j, k)] = cur
                    cur += 1

        # Optional odd half-integer modes r = 0 .. K_odd - 1
        if K_odd > 0:
            self.ao0 = cur; cur += K_odd
            self.bo0 = cur; cur += K_odd
            self.uo0 = cur; cur += K_odd
            self.zo0 = cur; cur += K_odd
            self.wo0 = cur; cur += K_odd
            self.vo0 = cur; cur += K_odd

        self.n_vars = cur
        self.c = np.zeros(self.n_vars, dtype=np.float64)
        self.c[self.idx_Omega] = 1.0

        # Exact a-priori integer upper bound X' on ||x*||_1:
        # Omega <= 2; ||p||_1 = 1; each M_{b,jk} in [-1, 1]; and per mode:
        #   |a_k|+|b_k| <= sqrt(2*(u_k+z_k)) <= sqrt(2), u_k+z_k <= 1, |w_k| <= 1/2, 0 <= v_k <= 1 => sum_6 < 4.
        self.X_bound_int = (
            int(omega_ub.numerator // omega_ub.denominator)
            + 1
            + 4 * K
            + len(self.mb_idx)
            + 4 * K_odd
        )

        # Precompute analytical envelopes (save for reuse)
        self.C_lo, self.C_hi, self.S_lo, self.S_hi = build_env_matrices(d, [float(k) for k in range(1, K + 1)], -0.25, 0.25)
        if K_odd > 0:
            self.Co_lo, self.Co_hi, self.So_lo, self.So_hi = build_env_matrices(d, [r + 0.5 for r in range(K_odd)], -0.25, 0.25)

        self.base_r: List[int] = []
        self.base_c: List[int] = []
        self.base_v: List[float] = []
        self.base_b: List[float] = []
        self.base_cones: List[Any] = []
        self.base_specs: List[Tuple[str, int]] = []
        self.n_base_rows = 0

        self._build_base()
        self.A_base = sp.csc_matrix(
            (self.base_v, (self.base_r, self.base_c)),
            shape=(self.n_base_rows, self.n_vars),
        )
        self.b_base = np.array(self.base_b, dtype=np.float64)

    def _add_row(self, rhs_const, terms, rc, cc, vc, bl, row):
        acc = {}
        c0 = rhs_const
        for vi, cf in terms:
            if vi is None:
                c0 += cf
            else:
                acc[vi] = acc.get(vi, 0.0) + cf
        for vi, cf in acc.items():
            if cf != 0.0:
                rc.append(row); cc.append(vi); vc.append(-cf)
        bl.append(c0)
        return row + 1

    def _add_psd_real(self, n, entry_fn, rc, cc, vc, bl, row):
        s2 = math.sqrt(2.0)
        for s in range(n):
            for r in range(s + 1):
                sc = 1.0 if r == s else s2
                acc = {}
                c0 = 0.0
                for vi, cf in entry_fn(r, s):
                    if vi is None:
                        c0 += cf * sc
                    else:
                        acc[vi] = acc.get(vi, 0.0) + cf * sc
                for vi, cf in acc.items():
                    if cf != 0.0:
                        rc.append(row); cc.append(vi); vc.append(-cf)
                bl.append(c0)
                row += 1
        return row

    def _add_psd_herm(self, n, entry_fn, rc, cc, vc, bl, row):
        def real_entry(R, S):
            if R < n and S < n:
                return entry_fn(R, S)[0]
            if R >= n and S >= n:
                return entry_fn(R - n, S - n)[0]
            return [(vi, -c) for vi, c in entry_fn(R, S - n)[1]]
        return self._add_psd_real(2 * n, real_entry, rc, cc, vc, bl, row)

    def _a(self, k):
        return [(None, 1.0)] if k == 0 else [(self.a0 + k - 1, 1.0)]

    def _b(self, k):
        return [] if k == 0 else [(self.b0 + k - 1, 1.0)]

    def _fh(self, lag):
        if lag == 0:
            return [(None, 1.0)], []
        al = abs(lag)
        sgn = -1.0 if lag > 0 else 1.0
        return [(self.a0 + al - 1, 1.0)], [(self.b0 + al - 1, sgn)]

    def _gh(self, lag):
        if lag == 0:
            return [(None, 1.0)], []
        al = abs(lag)
        sgn = -1.0 if lag > 0 else 1.0
        return [(self.u0 + al - 1, 1.0), (self.z0 + al - 1, -1.0)], [(self.w0 + al - 1, 2.0 * sgn)]

    def _build_base(self):
        rc, cc, vc, bl = self.base_r, self.base_c, self.base_v, self.base_b
        row = 0
        K, d = self.K, self.d

        # 1. ZeroCone(1): sum(p) = 1 => -sum(p) + s = -1 -> lhs: sum(p) - 1 = 0
        row = self._add_row(-1.0, [(self.p0 + j, 1.0) for j in range(d)], rc, cc, vc, bl, row)
        self.base_cones.append(clarabel.ZeroConeT(1))
        self.base_specs.append(("zero", 1))

        # 2. NonnegativeCone: all scalar bounds, cell envelopes, Parseval, root secants
        nn0 = row
        # p >= 0
        for j in range(d):
            row = self._add_row(0.0, [(self.p0 + j, 1.0)], rc, cc, vc, bl, row)
        # 0 <= Omega <= omega_ub
        row = self._add_row(0.0, [(self.idx_Omega, 1.0)], rc, cc, vc, bl, row)
        row = self._add_row(float(self.omega_ub), [(self.idx_Omega, -1.0)], rc, cc, vc, bl, row)
        # u_k >= 0, z_k >= 0, u_k + z_k <= 1, 0 <= v_k <= 1
        for k in range(K):
            row = self._add_row(0.0, [(self.u0 + k, 1.0)], rc, cc, vc, bl, row)
            row = self._add_row(0.0, [(self.z0 + k, 1.0)], rc, cc, vc, bl, row)
            row = self._add_row(1.0, [(self.u0 + k, -1.0), (self.z0 + k, -1.0)], rc, cc, vc, bl, row)
            row = self._add_row(0.0, [(self.v0 + k, 1.0)], rc, cc, vc, bl, row)
            row = self._add_row(1.0, [(self.v0 + k, -1.0)], rc, cc, vc, bl, row)
        # WLOG b_1 >= 0, root secants z_1 <= b_1, u_1 <= a_1
        row = self._add_row(0.0, [(self.b0, 1.0)], rc, cc, vc, bl, row)
        row = self._add_row(0.0, [(self.b0, 1.0), (self.z0, -1.0)], rc, cc, vc, bl, row)
        row = self._add_row(0.0, [(self.a0, 1.0), (self.u0, -1.0)], rc, cc, vc, bl, row)
        # Unweighted Parseval: Omega - 1 - 2*sum v_k >= 0
        row = self._add_row(-1.0, [(self.idx_Omega, 1.0)] + [(self.v0 + k, -2.0) for k in range(K)], rc, cc, vc, bl, row)

        # Cell envelopes (vectorized insertion directly via COO for speed!)
        # a_k - C_lo[k] p >= 0 ; C_hi[k] p - a_k >= 0 ; b_k - S_lo[k] p >= 0 ; S_hi[k] p - b_k >= 0
        for mat_sgn, var_base, mat in [
            (1.0, self.a0, self.C_lo),
            (-1.0, self.a0, -self.C_hi),
            (1.0, self.b0, self.S_lo),
            (-1.0, self.b0, -self.S_hi),
        ]:
            # mat_sgn * var[k] - sum_j mat[k, j] * p[j] >= 0  (Wait: for C_hi: -a_k + C_hi p >= 0 => -(-a_k + C_hi p) -> +a_k - C_hi p)
            # Standard: var_coeff * x_var + (-p_sign) * sum M[k,j] p_j >= 0!
            # Let's check:
            # 1) a_k - C_lo p >= 0: coeff(a)=1, coeff(p) = -C_lo  -> A*x = -a + C_lo p
            # 2) -a_k + C_hi p >= 0: coeff(a)=-1, coeff(p) = C_hi -> A*x = +a - C_hi p
            for k in range(K):
                terms = [(var_base + k, mat_sgn)]
                for j in range(d):
                    cf = -float(mat[k, j])
                    if cf != 0.0:
                        terms.append((self.p0 + j, cf))
                row = self._add_row(0.0, terms, rc, cc, vc, bl, row)

        if self.K_odd > 0:
            for r in range(self.K_odd):
                row = self._add_row(0.0, [(self.uo0 + r, 1.0)], rc, cc, vc, bl, row)
                row = self._add_row(0.0, [(self.zo0 + r, 1.0)], rc, cc, vc, bl, row)
                row = self._add_row(1.0, [(self.uo0 + r, -1.0), (self.zo0 + r, -1.0)], rc, cc, vc, bl, row)
                row = self._add_row(0.0, [(self.vo0 + r, 1.0)], rc, cc, vc, bl, row)
                row = self._add_row(1.0, [(self.vo0 + r, -1.0)], rc, cc, vc, bl, row)
            row = self._add_row(0.0, [(self.idx_Omega, 1.0)] + [(self.vo0 + r, -2.0) for r in range(self.K_odd)], rc, cc, vc, bl, row)
            for mat_sgn, var_base, mat in [
                (1.0, self.ao0, self.Co_lo),
                (-1.0, self.ao0, -self.Co_hi),
                (1.0, self.bo0, self.So_lo),
                (-1.0, self.bo0, -self.So_hi),
            ]:
                for r in range(self.K_odd):
                    terms = [(var_base + r, mat_sgn)]
                    for j in range(d):
                        cf = -float(mat[r, j])
                        if cf != 0.0:
                            terms.append((self.p0 + j, cf))
                    row = self._add_row(0.0, terms, rc, cc, vc, bl, row)

        nn_len = row - nn0
        self.base_cones.append(clarabel.NonnegativeConeT(nn_len))
        self.base_specs.append(("nonneg", nn_len))

        # 3. SOC3 blocks: v_k >= (u_k + z_k)^2
        for k in range(K):
            row = self._add_row(1.0, [(self.v0 + k, 1.0)], rc, cc, vc, bl, row)
            row = self._add_row(1.0, [(self.v0 + k, -1.0)], rc, cc, vc, bl, row)
            row = self._add_row(0.0, [(self.u0 + k, 2.0), (self.z0 + k, 2.0)], rc, cc, vc, bl, row)
            self.base_cones.append(clarabel.SecondOrderConeT(3))
            self.base_specs.append(("soc", 3))

        if self.K_odd > 0:
            for r in range(self.K_odd):
                row = self._add_row(1.0, [(self.vo0 + r, 1.0)], rc, cc, vc, bl, row)
                row = self._add_row(1.0, [(self.vo0 + r, -1.0)], rc, cc, vc, bl, row)
                row = self._add_row(0.0, [(self.uo0 + r, 2.0), (self.zo0 + r, 2.0)], rc, cc, vc, bl, row)
                self.base_cones.append(clarabel.SecondOrderConeT(3))
                self.base_specs.append(("soc", 3))

        # 4. 3x3 & 2x2 PSD blocks for modes 1..K
        for k in range(K):
            def b3(r, s, _k=k):
                return {
                    (0, 0): [(None, 1.0)],
                    (0, 1): [(self.a0 + _k, 1.0)],
                    (0, 2): [(self.b0 + _k, 1.0)],
                    (1, 1): [(self.u0 + _k, 1.0)],
                    (1, 2): [(self.w0 + _k, 1.0)],
                    (2, 2): [(self.z0 + _k, 1.0)],
                }[(r, s)]
            row = self._add_psd_real(3, b3, rc, cc, vc, bl, row)
            self.base_cones.append(clarabel.PSDTriangleConeT(3))
            self.base_specs.append(("psd", 3))

            if self.use_var2 and 2 * (k + 1) <= K:
                a2i = self.a0 + (2 * k + 1)
                b2i = self.b0 + (2 * k + 1)
                def b2(r, s, _k=k, _a2=a2i, _b2=b2i):
                    if (r, s) == (0, 0):
                        return [(None, 0.5), (_a2, 0.5), (self.u0 + _k, -1.0)]
                    if (r, s) == (0, 1):
                        return [(_b2, 0.5), (self.w0 + _k, -1.0)]
                    return [(None, 0.5), (_a2, -0.5), (self.z0 + _k, -1.0)]
                row = self._add_psd_real(2, b2, rc, cc, vc, bl, row)
                self.base_cones.append(clarabel.PSDTriangleConeT(2))
                self.base_specs.append(("psd", 2))

        # 5. Optional M_b >> 0 and (C_b - M_b[1:, 1:]) >> 0
        if self.use_Mb_core:
            Lb = self.L_b
            def mb_var(r, s):
                if r == 0 and s == 0:
                    return [(None, 1.0)]
                if r == 0:
                    return [(self.b0 + s - 1, 1.0)]
                if r == s:
                    return [(self.z0 + r - 1, 1.0)]
                return [(self.mb_idx[(r, s)], 1.0)]
            row = self._add_psd_real(Lb + 1, mb_var, rc, cc, vc, bl, row)
            self.base_cones.append(clarabel.PSDTriangleConeT(Lb + 1))
            self.base_specs.append(("psd", Lb + 1))

            def cb_diff(r, s):
                j, k = r + 1, s + 1
                terms = [(vi, 0.5 * cf) for vi, cf in self._a(abs(j - k))] + [(vi, -0.5 * cf) for vi, cf in self._a(j + k)]
                for vi, cf in mb_var(j, k):
                    terms.append((vi, -cf))
                return terms
            row = self._add_psd_real(Lb, cb_diff, rc, cc, vc, bl, row)
            self.base_cones.append(clarabel.PSDTriangleConeT(Lb))
            self.base_specs.append(("psd", Lb))

        # 6. Bochner on f: T_f (Kf+1) and T_nu (Kf)
        Kf = self.K_f
        row = self._add_psd_herm(Kf + 1, lambda r, s: self._fh(r - s), rc, cc, vc, bl, row)
        self.base_cones.append(clarabel.PSDTriangleConeT(2 * (Kf + 1)))
        self.base_specs.append(("psd", 2 * (Kf + 1)))

        def tnu(r, s):
            lag = r - s
            r1, i1 = self._fh(lag - 1)
            r2, i2 = self._fh(lag + 1)
            return [(vi, 0.5 * cf) for vi, cf in r1] + [(vi, 0.5 * cf) for vi, cf in r2], [(vi, 0.5 * cf) for vi, cf in i1] + [(vi, 0.5 * cf) for vi, cf in i2]
        row = self._add_psd_herm(Kf, tnu, rc, cc, vc, bl, row)
        self.base_cones.append(clarabel.PSDTriangleConeT(2 * Kf))
        self.base_specs.append(("psd", 2 * Kf))

        # 7. Unweighted Bochner on g: T_g >> 0 and Om*I - T_g >> 0 (cond(I) = 1.0!)
        row = self._add_psd_herm(K + 1, lambda r, s: self._gh(r - s), rc, cc, vc, bl, row)
        self.base_cones.append(clarabel.PSDTriangleConeT(2 * (K + 1)))
        self.base_specs.append(("psd", 2 * (K + 1)))

        def om_tg(r, s):
            re_g, im_g = self._gh(r - s)
            re = ([(self.idx_Omega, 1.0)] if r == s else []) + [(vi, -cf) for vi, cf in re_g]
            im = [(vi, -cf) for vi, cf in im_g]
            return re, im
        row = self._add_psd_herm(K + 1, om_tg, rc, cc, vc, bl, row)
        self.base_cones.append(clarabel.PSDTriangleConeT(2 * (K + 1)))
        self.base_specs.append(("psd", 2 * (K + 1)))

        # 8. Optional T_h >> 0
        if self.use_Th:
            def th_entry(r, s):
                al = abs(r - s)
                return [(None, 1.0)] if al == 0 else [(self.u0 + al - 1, 1.0), (self.z0 + al - 1, 1.0)]
            row = self._add_psd_real(K + 1, th_entry, rc, cc, vc, bl, row)
            self.base_cones.append(clarabel.PSDTriangleConeT(K + 1))
            self.base_specs.append(("psd", K + 1))

        # 9. Optional odd half-integer blocks
        if self.K_odd > 0:
            Ko = self.K_odd
            for r in range(Ko):
                def b3o(rr, ss, _r=r):
                    return {
                        (0, 0): [(None, 1.0)], (0, 1): [(self.ao0 + _r, 1.0)], (0, 2): [(self.bo0 + _r, 1.0)],
                        (1, 1): [(self.uo0 + _r, 1.0)], (1, 2): [(self.wo0 + _r, 1.0)], (2, 2): [(self.zo0 + _r, 1.0)],
                    }[(rr, ss)]
                row = self._add_psd_real(3, b3o, rc, cc, vc, bl, row)
                self.base_cones.append(clarabel.PSDTriangleConeT(3))
                self.base_specs.append(("psd", 3))
                if 2 * r + 1 <= K:
                    aev = self.a0 + (2 * r); bev = self.b0 + (2 * r)
                    def b2o(rr, ss, _r=r, _ae=aev, _be=bev):
                        if (rr, ss) == (0, 0): return [(None, 0.5), (_ae, 0.5), (self.uo0 + _r, -1.0)]
                        if (rr, ss) == (0, 1): return [(_be, 0.5), (self.wo0 + _r, -1.0)]
                        return [(None, 0.5), (_ae, -0.5), (self.zo0 + _r, -1.0)]
                    row = self._add_psd_real(2, b2o, rc, cc, vc, bl, row)
                    self.base_cones.append(clarabel.PSDTriangleConeT(2))
                    self.base_specs.append(("psd", 2))

            if self.M_slep_g >= 2:
                Ms = self.M_slep_g
                def g_half(lag):
                    if lag == 0: return [(None, 1.0)], []
                    al = abs(lag)
                    sgn = -1.0 if lag > 0 else 1.0
                    if al % 2 == 0:
                        k = al // 2
                        assert 1 <= k <= self.K, f"g_half even lag k={k} out of range [1, {self.K}]"
                        return [(self.u0 + k - 1, 1.0), (self.z0 + k - 1, -1.0)], [(self.w0 + k - 1, 2.0 * sgn)]
                    r_idx = (al - 1) // 2
                    assert 0 <= r_idx < self.K_odd, f"g_half odd lag r_idx={r_idx} out of range [0, {self.K_odd})"
                    return [(self.uo0 + r_idx, 1.0), (self.zo0 + r_idx, -1.0)], [(self.wo0 + r_idx, 2.0 * sgn)]
                row = self._add_psd_herm(Ms + 1, lambda r, s: g_half(r - s), rc, cc, vc, bl, row)
                self.base_cones.append(clarabel.PSDTriangleConeT(2 * (Ms + 1)))
                self.base_specs.append(("psd", 2 * (Ms + 1)))
                row = self._add_psd_herm(
                    Ms + 1,
                    lambda r, s: ([(self.idx_Omega, sinc_half(r - s))] + [(vi, -cf) for vi, cf in g_half(r - s)[0]],
                                  [(vi, -cf) for vi, cf in g_half(r - s)[1]]),
                    rc, cc, vc, bl, row,
                )
                self.base_cones.append(clarabel.PSDTriangleConeT(2 * (Ms + 1)))
                self.base_specs.append(("psd", 2 * (Ms + 1)))

        self.n_base_rows = row

    def assemble_box(self, box_b: Optional[Dict[int, Tuple[Fraction, Fraction]]]):
        if not self.branch_k or box_b is None:
            return self.A_base, self.b_base, self.base_cones, self.base_specs

        rc, cc, vc, bl = [], [], [], []
        row = 0
        bk_list = self.branch_k
        for idx_j, j in enumerate(bk_list):
            lj, hj = float(box_b[j][0]), float(box_b[j][1])
            bj = self.b0 + j - 1
            zj = self.z0 + j - 1
            aj = self.a0 + j - 1
            wj = self.w0 + j - 1
            row = self._add_row(-lj, [(bj, 1.0)], rc, cc, vc, bl, row)
            row = self._add_row(hj, [(bj, -1.0)], rc, cc, vc, bl, row)
            row = self._add_row(-lj * hj, [(bj, lj + hj), (zj, -1.0)], rc, cc, vc, bl, row)
            # McCormick on w_j = a_j * b_j (a_1 in [0, 1], a_k in [-1, 1] for k >= 2)
            la = 0.0 if j == 1 else -1.0
            ha = 1.0
            row = self._add_row(la * lj, [(wj, 1.0), (bj, -la), (aj, -lj)], rc, cc, vc, bl, row)
            row = self._add_row(ha * hj, [(wj, 1.0), (bj, -ha), (aj, -hj)], rc, cc, vc, bl, row)
            row = self._add_row(-la * hj, [(bj, la), (aj, hj), (wj, -1.0)], rc, cc, vc, bl, row)
            row = self._add_row(-ha * lj, [(bj, ha), (aj, lj), (wj, -1.0)], rc, cc, vc, bl, row)

            if self.use_Mb_core:
                for k in bk_list[idx_j + 1:]:
                    lk, hk = float(box_b[k][0]), float(box_b[k][1])
                    bk = self.b0 + k - 1
                    mjk = self.mb_idx[(min(j, k), max(j, k))]
                    row = self._add_row(lj * lk, [(mjk, 1.0), (bk, -lj), (bj, -lk)], rc, cc, vc, bl, row)
                    row = self._add_row(hj * hk, [(mjk, 1.0), (bk, -hj), (bj, -hk)], rc, cc, vc, bl, row)
                    row = self._add_row(-lj * hk, [(bk, lj), (bj, hk), (mjk, -1.0)], rc, cc, vc, bl, row)
                    row = self._add_row(-hj * lk, [(bk, hj), (bj, lk), (mjk, -1.0)], rc, cc, vc, bl, row)

        A_box = sp.csc_matrix((vc, (rc, cc)), shape=(row, self.n_vars))
        A = sp.vstack([self.A_base, A_box], format="csc")
        b = np.concatenate([self.b_base, np.array(bl, dtype=np.float64)])
        cones = list(self.base_cones) + [clarabel.NonnegativeConeT(row)]
        specs = list(self.base_specs) + [("nonneg", row)]
        return A, b, cones, specs

    def project_dual_fast(
        self,
        z_raw: np.ndarray,
        A: sp.csc_matrix,
        b: np.ndarray,
        specs: List[Tuple[str, int]],
        is_infeasible: bool = False,
    ) -> Dict[str, Any]:
        """
        Project raw dual vector z onto strict interior of K^* (clip nonneg < 0, bump SOC,
        shift PSD dual blocks by delta = max(0, -min_eig) + 1e-8) and compute conservative
        Theorem C.1 lower bound (or Farkas PrimalInfeasible certificate if is_infeasible=True).
        """
        z = np.array(z_raw, dtype=np.float64, copy=True)
        off = 0
        s2i = 1.0 / math.sqrt(2.0)
        max_shift = 0.0
        for ctype, sz in specs:
            if ctype == "zero":
                off += sz
            elif ctype == "nonneg":
                sl = z[off:off + sz]
                np.maximum(sl, 0.0, out=sl)
                off += sz
            elif ctype == "soc":
                assert sz == 3
                t0 = z[off]
                nrm = math.hypot(z[off + 1], z[off + 2])
                if t0 <= nrm + 1e-10:
                    z[off] = nrm + 1e-9
                off += 3
            elif ctype == "psd":
                clen = sz * (sz + 1) // 2
                sl = z[off:off + clen]
                Y = np.zeros((sz, sz), dtype=np.float64)
                idx = 0
                for s in range(sz):
                    for r in range(s + 1):
                        val = sl[idx]
                        if r == s:
                            Y[r, r] = val
                        else:
                            uv = val * s2i
                            Y[r, s] = uv
                            Y[s, r] = uv
                        idx += 1
                min_e = float(np.min(np.linalg.eigvalsh(Y)))
                if min_e < 1e-8:
                    delta = (1e-8 - min_e) + 1e-8
                    max_shift = max(max_shift, delta)
                    idx = 0
                    for s in range(sz):
                        idx += s
                        sl[idx] += delta
                        idx += 1
                off += clen

        z_l1 = float(np.sum(np.abs(z)))
        dual_obj = float(-b @ z)
        if is_infeasible:
            r_zero = float(np.max(np.abs(A.T @ z)))
            pen = (r_zero + 1e-13 * z_l1) * self.X_bound_int + 1e-13 * z_l1
            farkas_margin = dual_obj - pen
            is_cert = farkas_margin > 1e-3
            return {
                "z_proj": z,
                "dual_obj_proj": dual_obj,
                "r_proj": r_zero,
                "pen_est": pen,
                "dual_safe": float(self.omega_ub) if is_cert else -1e9,
                "max_psd_shift": max_shift,
                "is_infeasible_cert": is_cert,
                "farkas_margin": farkas_margin,
            }

        r_proj = float(np.max(np.abs(A.T @ z + self.c)))
        pen = (r_proj + 1e-13 * z_l1 + 1e-15) * self.X_bound_int + 1e-13 * z_l1
        return {
            "z_proj": z,
            "dual_obj_proj": dual_obj,
            "r_proj": r_proj,
            "pen_est": pen,
            "dual_safe": dual_obj - pen,
            "max_psd_shift": max_shift,
            "is_infeasible_cert": False,
            "farkas_margin": 0.0,
        }

    def solve_box(
        self,
        box_b: Optional[Dict[int, Tuple[Fraction, Fraction]]] = None,
        max_iter: int = 250,
        static_reg: bool = False,
        project_dual: bool = True,
        max_threads: int = 1,
    ) -> Dict[str, Any]:
        if box_b is None and self.branch_k:
            box_b = root_sine_box(self.branch_k)
        A, b, cones, specs = self.assemble_box(box_b)
        P = sp.csc_matrix((self.n_vars, self.n_vars))

        def _run_clarabel(use_sreg: bool, n_iter: int):
            s = clarabel.DefaultSettings()
            s.verbose = False
            s.max_iter = n_iter
            s.max_threads = max_threads
            s.static_regularization_enable = use_sreg
            s.chordal_decomposition_enable = False
            s.tol_gap_abs = 1e-8
            s.tol_gap_rel = 1e-8
            s.tol_feas = 1e-8
            return clarabel.DefaultSolver(P, self.c, A, b, cones, s).solve()

        t0 = time.time()
        sol = _run_clarabel(static_reg, max_iter)
        status_str = str(sol.status)
        if not static_reg and ("NumericalError" in status_str or "MaxIterations" in status_str):
            sol = _run_clarabel(True, max(max_iter, 400))
            status_str = str(sol.status)
        dt = time.time() - t0

        z = np.array(sol.z, dtype=np.float64)
        x = np.array(sol.x, dtype=np.float64) if sol.x is not None else None
        is_inf = "PrimalInfeasible" in status_str
        gaps_b = {}
        gaps_a = {}
        if x is not None and not is_inf:
            for k in range(1, min(self.K, 8) + 1):
                gaps_b[k] = max(0.0, float(x[self.z0 + k - 1] - x[self.b0 + k - 1] ** 2))
                gaps_a[k] = max(0.0, float(x[self.u0 + k - 1] - x[self.a0 + k - 1] ** 2))

        out = {
            "status": status_str,
            "primal_val": float(self.c @ x) if (x is not None and not is_inf) else float("nan"),
            "dual_val": float(-b @ z),
            "dual_res": float(np.max(np.abs(A.T @ z + (0.0 if is_inf else self.c)))),
            "time": dt,
            "x": x,
            "z": z,
            "gaps_b": gaps_b,
            "gaps_a": gaps_a,
            "A": A,
            "b": b,
            "specs": specs,
        }
        if project_dual:
            proj = self.project_dual_fast(z, A, b, specs, is_infeasible=is_inf)
            out.update(proj)
        return out


def verify_against_cvxpy(K: int = 16, d: int = 48) -> None:
    import cvxpy as cp

    branch_k = [1, 2, 3, 4]
    box_b = root_sine_box(branch_k)
    box_b[1] = (Fraction(15, 100), Fraction(25, 100))
    box_b[2] = (Fraction(10, 100), Fraction(20, 100))
    box_b[3] = (Fraction(-10, 100), Fraction(10, 100))

    mdl = C1IntConicModel(K=K, d=d, K_f=K, use_var2=True, use_Th=True, L_b=4, use_Mb_core=True, K_odd=0, branch_k=branch_k)
    res = mdl.solve_box(box_b)

    # Independent CVXPY build
    C_lo, C_hi, S_lo, S_hi = build_env_matrices(d, [float(k) for k in range(1, K + 1)], -0.25, 0.25)
    Om = cp.Variable(nonneg=True)
    p = cp.Variable(d, nonneg=True)
    a = cp.Variable(K)
    b = cp.Variable(K)
    u = cp.Variable(K, nonneg=True)
    z = cp.Variable(K, nonneg=True)
    w = cp.Variable(K)
    v = cp.Variable(K, nonneg=True)
    Mb = cp.Variable((5, 5), symmetric=True)

    cons = [
        cp.sum(p) == 1.0, Om <= 2.0, v <= 1.0, u + z <= 1.0,
        C_lo @ p <= a, a <= C_hi @ p, S_lo @ p <= b, b <= S_hi @ p,
        b[0] >= 0.0, z[0] <= b[0], u[0] <= a[0],
        v >= cp.square(u + z),
        Om >= 1.0 + 2.0 * cp.sum(v),
        Mb >> 0, Mb[0, 0] == 1.0, Mb[0, 1:] == b[:4], cp.diag(Mb)[1:] == z[:4],
    ]
    # Cb - Mb[1:,1:] >> 0
    Cb_rows = []
    for j in range(1, 5):
        rr = []
        for k in range(1, 5):
            ajk = 1.0 if j == k else a[abs(j - k) - 1]
            rr.append(0.5 * (ajk - a[j + k - 1]))
        Cb_rows.append(rr)
    cons.append(cp.bmat(Cb_rows) - Mb[1:, 1:] >> 0)

    for k in range(K):
        cons.append(cp.bmat([[1.0, a[k], b[k]], [a[k], u[k], w[k]], [b[k], w[k], z[k]]]) >> 0)
        if 2 * (k + 1) <= K:
            cons.append(cp.bmat([[0.5 * (1.0 + a[2 * k + 1]) - u[k], 0.5 * b[2 * k + 1] - w[k]],
                                 [0.5 * b[2 * k + 1] - w[k], 0.5 * (1.0 - a[2 * k + 1]) - z[k]]]) >> 0)

    ii, jj = np.meshgrid(np.arange(K + 1), np.arange(K + 1), indexing='ij')
    lag = ii - jj; alag = np.abs(lag); sgn = np.sign(lag)
    ae = cp.hstack([1.0, a]); be = cp.hstack([0.0, b])
    Tf_re = ae[alag]; Tf_im = cp.multiply(-sgn, be[alag])
    cons.append(cp.bmat([[Tf_re, -Tf_im], [Tf_im, Tf_re]]) >> 0)

    ii_n, jj_n = np.meshgrid(np.arange(K), np.arange(K), indexing='ij')
    lagn = ii_n - jj_n
    Tnu_re = 0.5 * (ae[np.abs(lagn - 1)] + ae[np.abs(lagn + 1)])
    Tnu_im = 0.5 * (cp.multiply(-np.sign(lagn - 1), be[np.abs(lagn - 1)]) + cp.multiply(-np.sign(lagn + 1), be[np.abs(lagn + 1)]))
    cons.append(cp.bmat([[Tnu_re, -Tnu_im], [Tnu_im, Tnu_re]]) >> 0)

    cge = cp.hstack([1.0, u - z]); sge = cp.hstack([0.0, 2.0 * w])
    Tg_re = cge[alag]; Tg_im = cp.multiply(-sgn, sge[alag])
    cons.append(cp.bmat([[Tg_re, -Tg_im], [Tg_im, Tg_re]]) >> 0)
    cons.append(cp.bmat([[Om * np.eye(K + 1) - Tg_re, -Tg_im], [Tg_im, Om * np.eye(K + 1) - Tg_re]]) >> 0)
    dhe = cp.hstack([1.0, u + z])
    cons.append(dhe[alag] >> 0)

    for idx_j, j in enumerate(branch_k):
        lj, hj = float(box_b[j][0]), float(box_b[j][1])
        cons += [b[j - 1] >= lj, b[j - 1] <= hj, z[j - 1] <= (lj + hj) * b[j - 1] - lj * hj]
        la = 0.0 if j == 1 else -1.0
        ha = 1.0
        cons += [
            w[j - 1] >= la * b[j - 1] + lj * a[j - 1] - la * lj,
            w[j - 1] >= ha * b[j - 1] + hj * a[j - 1] - ha * hj,
            w[j - 1] <= la * b[j - 1] + hj * a[j - 1] - la * hj,
            w[j - 1] <= ha * b[j - 1] + lj * a[j - 1] - ha * lj,
        ]
        for k in branch_k[idx_j + 1:]:
            lk, hk = float(box_b[k][0]), float(box_b[k][1])
            cons += [
                Mb[j, k] >= lj * b[k - 1] + lk * b[j - 1] - lj * lk,
                Mb[j, k] >= hj * b[k - 1] + hk * b[j - 1] - hj * hk,
                Mb[j, k] <= lj * b[k - 1] + hk * b[j - 1] - lj * hk,
                Mb[j, k] <= hj * b[k - 1] + lk * b[j - 1] - hj * lk,
            ]

    prob = cp.Problem(cp.Minimize(Om), cons)
    cvx_val = float(prob.solve(solver=cp.CLARABEL))
    diff = abs(res["primal_val"] - cvx_val)
    print(f"CVXPY cross-check (K={K}, d={d}): direct_primal={res['primal_val']:.7f}, dual_raw={res['dual_val']:.7f}, "
          f"dual_safe={res['dual_safe']:.7f} (pen={res['pen_est']:.2e}, shift={res['max_psd_shift']:.2e}), "
          f"cvxpy={cvx_val:.7f}, |diff|={diff:.2e}, status={res['status']}, t={res['time']:.3f}s")
    assert diff < 1e-4, f"CVXPY mismatch {diff}"


def test_k_odd_regression() -> None:
    # 1. Verify M_slep_g out-of-range bug (K_odd=1, M_slep_g=3) is rejected
    rejected = False
    try:
        C1IntConicModel(K=8, d=16, K_odd=1, M_slep_g=3)
    except AssertionError:
        rejected = True
    assert rejected, "Expected AssertionError for K_odd=1, M_slep_g=3!"

    # 2. Verify valid K_odd=2, M_slep_g=3 is sound on uniform f_0 = 2 * 1_{[-1/4, 1/4]}
    mdl = C1IntConicModel(K=8, d=16, K_f=8, use_var2=True, use_Th=True, L_b=3, use_Mb_core=True, K_odd=2, M_slep_g=3)
    td = build_int_test_functions(16, 8, K_odd=2)[0]
    assert td["name"] == "uniform"
    p, a, b, om = td["p"], td["a"], td["b"], td["omega"]
    ao, bo = td["ao"], td["bo"]
    x = np.zeros(mdl.n_vars, dtype=np.float64)
    x[mdl.idx_Omega] = om
    x[mdl.p0:mdl.p0 + 16] = p
    x[mdl.a0:mdl.a0 + 8] = a
    x[mdl.b0:mdl.b0 + 8] = b
    x[mdl.u0:mdl.u0 + 8] = a ** 2
    x[mdl.z0:mdl.z0 + 8] = b ** 2
    x[mdl.w0:mdl.w0 + 8] = a * b
    x[mdl.v0:mdl.v0 + 8] = (a ** 2 + b ** 2) ** 2
    for (jj, kk), idx in mdl.mb_idx.items():
        x[idx] = float(b[jj - 1] * b[kk - 1])
    x[mdl.ao0:mdl.ao0 + 2] = ao
    x[mdl.bo0:mdl.bo0 + 2] = bo
    x[mdl.uo0:mdl.uo0 + 2] = ao ** 2
    x[mdl.zo0:mdl.zo0 + 2] = bo ** 2
    x[mdl.wo0:mdl.wo0 + 2] = ao * bo
    x[mdl.vo0:mdl.vo0 + 2] = (ao ** 2 + bo ** 2) ** 2

    A, rhs, _cones, specs = mdl.assemble_box(None)
    s = rhs - (A @ x)
    max_viol = 0.0
    min_eig = 1e9
    s2i = 1.0 / math.sqrt(2.0)
    off = 0
    for ctype, sz in specs:
        if ctype == "zero":
            max_viol = max(max_viol, float(np.max(np.abs(s[off:off + sz]))))
            off += sz
        elif ctype == "nonneg":
            max_viol = max(max_viol, float(np.max(-s[off:off + sz])))
            off += sz
        elif ctype == "soc":
            max_viol = max(max_viol, math.hypot(s[off + 1], s[off + 2]) - s[off])
            off += 3
        elif ctype == "psd":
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
    assert max_viol < 1e-12 and min_eig > -1e-12, f"K_odd regression failed: viol={max_viol}, eig={min_eig}"
    print(f"K_odd regression test PASSED (K_odd=1,M_slep=3 rejected; K_odd=2,M_slep=3 feasible: max_viol={max_viol:.2e}, min_eig={min_eig:+.2e})")


if __name__ == "__main__":
    run_soundness_gate_int(K=24, d=48, K_f=24, L_b=6, K_odd=4, M_slep_g=4)
    verify_against_cvxpy(K=16, d=48)
    test_k_odd_regression()
