import os
import sys
_PYLIBS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".pylibs")
if os.path.isdir(_PYLIBS):
    if _PYLIBS not in sys.path:
        sys.path.insert(0, _PYLIBS)
    if hasattr(os, "add_dll_directory"):
        for _d in os.listdir(_PYLIBS):
            if _d.endswith(".libs"):
                os.add_dll_directory(os.path.join(_PYLIBS, _d))

import math
import time
import numpy as np
import cvxpy as cp


def cos_extrema(freq, a, b):
    """Exact (min, max) of cos(2*pi*freq*x) on [a, b]."""
    pts = [a, b]
    if freq > 0:
        # 2*pi*freq*x = m*pi => x = m / (2*freq)
        k_lo = math.ceil(2.0 * freq * a)
        k_hi = math.floor(2.0 * freq * b)
        for m in range(k_lo, k_hi + 1):
            x = m / (2.0 * freq)
            if a <= x <= b:
                pts.append(x)
    vals = [math.cos(2.0 * math.pi * freq * x) for x in pts]
    return float(min(vals)), float(max(vals))


def sin_extrema(freq, a, b):
    """Exact (min, max) of sin(2*pi*freq*x) on [a, b]."""
    pts = [a, b]
    if freq > 0:
        # 2*pi*freq*x = (2m+1)*pi/2 => x = (2m+1)/(4*freq)
        k_lo = math.ceil(2.0 * freq * a - 0.5)
        k_hi = math.floor(2.0 * freq * b - 0.5)
        for m in range(k_lo, k_hi + 1):
            x = (2 * m + 1) / (4.0 * freq)
            if a <= x <= b:
                pts.append(x)
    vals = [math.sin(2.0 * math.pi * freq * x) for x in pts]
    return float(min(vals)), float(max(vals))


def verify_trig_extrema():
    rng = np.random.default_rng(1)
    for freq in [0.5, 1.0, 1.5, 2.0, 5.5, 12.0, 24.5]:
        for d in [16, 24, 48]:
            for j in range(d):
                a = -0.25 + j / (2.0 * d)
                b = -0.25 + (j + 1) / (2.0 * d)
                xs = np.linspace(a, b, 2001)
                cmin, cmax = cos_extrema(freq, a, b)
                smin, smax = sin_extrema(freq, a, b)
                cv = np.cos(2.0 * math.pi * freq * xs)
                sv = np.sin(2.0 * math.pi * freq * xs)
                assert cmin <= float(np.min(cv)) + 1e-15 and cmax >= float(np.max(cv)) - 1e-15
                assert smin <= float(np.min(sv)) + 1e-15 and smax >= float(np.max(sv)) - 1e-15
    print("Unit test: analytical cos_extrema / sin_extrema PASSED (0 grid violations).")


def build_env_matrices(d, freqs, lo_dom=-0.25, hi_dom=0.25):
    width = (hi_dom - lo_dom) / d
    M = len(freqs)
    C_lo = np.zeros((M, d))
    C_hi = np.zeros((M, d))
    S_lo = np.zeros((M, d))
    S_hi = np.zeros((M, d))
    for i, f in enumerate(freqs):
        for j in range(d):
            a = lo_dom + j * width
            b = lo_dom + (j + 1) * width
            C_lo[i, j], C_hi[i, j] = cos_extrema(f, a, b)
            S_lo[i, j], S_hi[i, j] = sin_extrema(f, a, b)
    return C_lo, C_hi, S_lo, S_hi


def build_test_functions(d, M_half):
    """
    Build 10 diverse valid nonnegative piecewise-constant functions on [-1/4, 1/4]
    evaluated at fine resolution L_fine = 256*d so g = f*f is known analytically/ultra-accurately!
    """
    # Represent each f on a fine uniform grid on [-1/4, 1/4] with n_fine = 1920 sub-intervals
    # Choose n_fine divisible by 16, 24, 48 => 2304!
    n_fine = 2304
    assert n_fine % d == 0
    dx = 0.5 / n_fine
    centers = -0.25 + (np.arange(n_fine) + 0.5) * dx
    rng = np.random.default_rng(2026)

    funcs = []
    # 1) uniform
    funcs.append(("uniform", np.ones(n_fine)))
    # 2) triangle
    funcs.append(("triangle", np.maximum(0.0, 0.25 - np.abs(centers))))
    # 3) left-skewed exponential
    funcs.append(("left_exp", np.exp(-8.0 * (centers + 0.25))))
    # 4) two-bump asymmetric
    funcs.append(("2bump_asym", 2.0 * np.exp(-200 * (centers + 0.14)**2) + 1.0 * np.exp(-200 * (centers - 0.16)**2)))
    # 5) 3-bump
    funcs.append(("3bump", np.exp(-300 * (centers + 0.2)**2) + 0.7 * np.exp(-300 * centers**2) + 1.3 * np.exp(-300 * (centers - 0.18)**2)))
    # 6) near-extremal symmetric Bathtub/Matolcsi-style step shape
    w_edge = (np.abs(centers) > 0.16).astype(float) * 2.5 + (np.abs(centers) < 0.04).astype(float) * 1.4 + 0.3
    funcs.append(("near_ext", w_edge))
    # 7) boundary spikes
    sp = np.full(n_fine, 1e-3)
    sp[:40] = 10.0; sp[-40:] = 10.0
    funcs.append(("edge_spikes", sp))
    # 8) center + left spike
    sp2 = np.full(n_fine, 1e-3)
    sp2[:30] = 8.0; sp2[n_fine // 2 - 20:n_fine // 2 + 20] = 6.0
    funcs.append(("left_center_spike", sp2))
    # 9) random jagged
    funcs.append(("rand_jagged", rng.uniform(0.0, 1.0, size=n_fine)**3))
    # 10) coarse step random
    coarse = rng.uniform(0.0, 1.0, size=48)**2
    funcs.append(("rand_48step", np.repeat(coarse, n_fine // 48)))

    # Normalize integral = 1 (so sum(f_vals) * dx = 1) and compute exact Fourier/spatial stats!
    freqs_half = [0.5 * m for m in range(1, M_half + 1)]
    test_data = []
    block = n_fine // d
    block_g = n_fine // d  # g grid has 2*n_fine-1 -> actually exact convolution of piecewise constant!
    # Wait: piecewise-constant on n_fine intervals convolved gives piecewise-linear on 2*n_fine+1 nodes!
    # Even simpler: represent each test function as weighted sum of fine intervals of width dx:
    # Exact integral of cos(pi*m*x) on [x0, x1] = (sin(pi*m*x1) - sin(pi*m*x0)) / (pi*m)
    edges = np.linspace(-0.25, 0.25, n_fine + 1)
    cos_int = np.zeros((M_half, n_fine))
    sin_int = np.zeros((M_half, n_fine))
    for mi, m in enumerate(range(1, M_half + 1)):
        w = math.pi * m
        cos_int[mi] = (np.sin(w * edges[1:]) - np.sin(w * edges[:-1])) / w
        sin_int[mi] = (-np.cos(w * edges[1:]) + np.cos(w * edges[:-1])) / w

    for name, raw in funcs:
        w = raw / (np.sum(raw) * dx)  # density on each n_fine subinterval
        p = np.sum(w.reshape(d, block) * dx, axis=1)
        a = cos_int @ w  # exact analytical a_m
        b = sin_int @ w  # exact analytical b_m

        # Exact convolution g(t) is piecewise-linear on grid t_k = -0.5 + k * dx, k=0..2*n_fine!
        # Value at t_k is dx * sum_{i} w[i]*w[k - i] for k=0..2*n_fine (exact!)
        # Wait: let's compute exact nodal values g_nodes[k] at t_k = -0.5 + k*dx via np.convolve!
        # Let's check: for continuous piecewise constant f with value w[i] on [x_i, x_{i+1}],
        # at t = -0.5 + k*dx, (f*f)(-0.5 + k*dx) = dx * sum_{i+j = k-1? NO}:
        # At k=0 (t=-0.5), overlap=0. At k=1 (t=-0.5+dx), overlap is w[0]*w[0]*dx!
        # In general g(-0.5 + k*dx) = dx * sum_{r=0}^{k-1} w[r] * w[k-1-r] = dx * convolve(w, w)[k-1]!
        conv_raw = np.convolve(w, w) * dx  # length 2*n_fine - 1, entry r is g(-0.5 + (r+1)*dx)!
        g_nodes = np.concatenate([[0.0], conv_raw, [0.0]])  # length 2*n_fine + 1
        omega = float(np.max(g_nodes))  # Exact max of piecewise-linear g(t) is attained at a node!
        # Wait: exact cell masses q_m on J_m = [-0.5 + m/(2d), -0.5 + (m+1)/(2d)] (each spans `block` fine intervals!):
        # Integral of piecewise-linear g on fine interval [t_r, t_{r+1}] is 0.5 * (g_nodes[r] + g_nodes[r+1]) * dx!
        fine_int_g = 0.5 * (g_nodes[:-1] + g_nodes[1:]) * dx  # length 2*n_fine
        q = np.sum(fine_int_g.reshape(2 * d, block), axis=1)
        assert abs(np.sum(p) - 1.0) < 1e-12 and abs(np.sum(q) - 1.0) < 1e-12
        test_data.append({"name": name, "p": p, "q": q, "a": a, "b": b, "omega": omega})
    return test_data


def hermitian_to_real(H_re, H_im):
    return cp.bmat([[H_re, -H_im], [H_im, H_re]])


def real_emb_np(H_re, H_im):
    return np.block([[H_re, -H_im], [H_im, H_re]])


def build_R0_baseline(K=24, d=48, test_data=None):
    """Kim & Pilanci (arXiv:2606.31182) R0 relaxation."""
    freqs = [float(k) for k in range(1, K + 1)]
    C_lo, C_hi, S_lo, S_hi = build_env_matrices(d, freqs)
    wk = np.array([1.0 - k / (K + 1.0) for k in range(1, K + 1)])

    p = cp.Variable(d, nonneg=True)
    a = cp.Variable(K)
    b = cp.Variable(K)
    M = cp.Variable((2 * K + 1, 2 * K + 1), symmetric=True)
    Omega = cp.Variable(nonneg=True)
    v = cp.Variable(K, nonneg=True)
    Q_re = cp.Variable((K + 1, K + 1), symmetric=True)
    Q_im = cp.Variable((K + 1, K + 1))

    cons = [
        cp.sum(p) == 1.0,
        C_lo @ p <= a, a <= C_hi @ p,
        S_lo @ p <= b, b <= S_hi @ p,
        M >> 0,
        M[0, 0] == 1.0,
        M[0, 1:K + 1] == a,
        M[0, K + 1:2 * K + 1] == b,
    ]
    for k in range(K):
        cons.append(v[k] >= cp.square(M[1 + k, 1 + k] + M[1 + K + k, 1 + K + k]))
    cons.append(Omega >= 1.0 + 2.0 * (wk @ v))

    # T_f >= 0, T_nu >= 0
    Tf_re_rows, Tf_im_rows = [], []
    Tnu_re_rows, Tnu_im_rows = [], []
    # Map lag m in Z -> Re f_hat(m), Im f_hat(m) (remember f_hat(m) = a_m - i b_m, f_hat(-m) = a_m + i b_m)
    def f_re_expr(m):
        am = abs(m)
        return 1.0 if am == 0 else a[am - 1]
    def f_im_expr(m):
        if m == 0:
            return 0.0
        return -b[m - 1] if m > 0 else b[-m - 1]

    # Wait: use exact (K+1)x(K+1) Hermitian embedding for T_f and T_nu
    Tf_re = cp.Variable((K + 1, K + 1), symmetric=True)
    Tf_im = cp.Variable((K + 1, K + 1))
    Tnu_re = cp.Variable((K + 1, K + 1), symmetric=True)
    Tnu_im = cp.Variable((K + 1, K + 1))
    cons += [
        hermitian_to_real(Tf_re, Tf_im) >> 0,
        hermitian_to_real(Tnu_re, Tnu_im) >> 0,
        Tnu_im == -Tnu_im.T,
        Tf_im == -Tf_im.T,
    ]
    for i in range(K + 1):
        for j in range(i, K + 1):
            d_ij = i - j  # <= 0, f_hat(i - j)
            ad = abs(d_ij)
            if d_ij == 0:
                cons += [Tf_re[i, j] == 1.0, Tf_im[i, j] == 0.0]
            else:
                cons += [Tf_re[i, j] == a[ad - 1], Tf_im[i, j] == b[ad - 1]]  # since i-j < 0 => +b
            # nu_m = 0.5*(f_hat(m-1) + f_hat(m+1)) for m = i - j
            if ad <= K - 1:
                cons += [
                    Tnu_re[i, j] == 0.5 * (f_re_expr(d_ij - 1) + f_re_expr(d_ij + 1)),
                    Tnu_im[i, j] == 0.5 * (f_im_expr(d_ij - 1) + f_im_expr(d_ij + 1)),
                ]
    # Note entries of T_nu with |i-j| == K use a_{K+1}, b_{K+1} which are unconstrained (left free in T_nu!)
    cons += [
        Q_im == -Q_im.T,
        hermitian_to_real(Q_re, Q_im) >> 0,
        cp.trace(Q_re) == Omega - 1.0,
    ]
    for k in range(1, K + 1):
        diag_re = cp.sum([Q_re[j, j + k] for j in range(K + 1 - k)])
        diag_im = cp.sum([Q_im[j, j + k] for j in range(K + 1 - k)])
        cons += [
            diag_re == -wk[k - 1] * (M[k, k] - M[K + k, K + k]),
            diag_im == 2.0 * wk[k - 1] * M[k, K + k],
        ]

    # Soundness check on test_data (need test_data built with d=48 or restrict!)
    prob = cp.Problem(cp.Minimize(Omega), cons)
    t0 = time.time()
    val = prob.solve(solver=cp.CLARABEL)
    print(f"[R0 Kim-Pilanci Baseline K={K}, d={d}] val = {val:.6f} (status={prob.status}, {time.time()-t0:.2f}s)")
    return val


def check_soundness_R1_R2(d, M_half, test_data, check_R2=True):
    """Explicitly check ALL analytical inequalities for R1/R2 on every test function."""
    freqs_half = [0.5 * m for m in range(1, M_half + 1)]
    C_lo, C_hi, S_lo, S_hi = build_env_matrices(d, freqs_half, -0.25, 0.25)
    Cg_lo, Cg_hi, Sg_lo, Sg_hi = build_env_matrices(2 * d, freqs_half, -0.5, 0.5)

    # Precompute S_{1/2} and S_{cos, 1/2} for r, s in 0..M_half
    S_half = np.zeros((M_half + 1, M_half + 1))
    S_cos = np.zeros((M_half + 1, M_half + 1))
    for r in range(M_half + 1):
        for s in range(M_half + 1):
            m = r - s
            if m == 0:
                S_half[r, s] = 1.0
            else:
                S_half[r, s] = math.sin(0.5 * math.pi * m) / (0.5 * math.pi * m)
            # int_{-1/2}^{1/2} cos(pi*t) e^{-i*pi*m*t} dt = 0.5 * (S_half(m-1) + S_half(m+1))
            def sh(u):
                return 1.0 if u == 0 else math.sin(0.5 * math.pi * u) / (0.5 * math.pi * u)
            S_cos[r, s] = 0.5 * (sh(m - 1) + sh(m + 1))

    max_err = 0.0
    max_neg_eig = 0.0
    for td in test_data:
        p, q, a, b, om = td["p"], td["q"], td["a"], td["b"], td["omega"]
        # 1) Trig envelopes on f & g
        err1 = max(np.max(C_lo @ p - a), np.max(a - C_hi @ p), np.max(S_lo @ p - b), np.max(b - S_hi @ p))
        cg = a**2 - b**2
        sg = 2.0 * a * b
        err2 = max(np.max(Cg_lo @ q - cg), np.max(cg - Cg_hi @ q), np.max(Sg_lo @ q - sg), np.max(sg - Sg_hi @ q))

        # 2) Unweighted Parseval (period 1 & period 2)
        even_idx = np.arange(1, M_half, 2)  # m = 2, 4, ... => index 1, 3, ...
        p1_rhs = 1.0 + 2.0 * np.sum((a[even_idx]**2 + b[even_idx]**2)**2)
        p2_rhs = 0.5 * (1.0 + 2.0 * np.sum((a**2 + b**2)**2))
        err3 = max(p1_rhs - om, p2_rhs - om, 0.0)

        # 3) Non-periodic Bochner matrices for g and cos(pi*t)*g
        Tg_re = np.zeros((M_half + 1, M_half + 1))
        Tg_im = np.zeros((M_half + 1, M_half + 1))
        Tcg_re = np.zeros((M_half + 1, M_half + 1))
        Tcg_im = np.zeros((M_half + 1, M_half + 1))
        def g_hat(u):
            if u == 0:
                return (1.0, 0.0)
            au = abs(u)
            if au > M_half:
                return (0.0, 0.0)
            re = cg[au - 1]
            im = -sg[au - 1] if u > 0 else sg[au - 1]
            return (re, im)

        for r in range(M_half + 1):
            for s in range(M_half + 1):
                re, im = g_hat(r - s)
                Tg_re[r, s] = re; Tg_im[r, s] = im
                if abs(r - s) <= M_half - 1:
                    r1, i1 = g_hat(r - s - 1)
                    r2, i2 = g_hat(r - s + 1)
                    Tcg_re[r, s] = 0.5 * (r1 + r2)
                    Tcg_im[r, s] = 0.5 * (i1 + i2)
        e_tg = float(np.min(np.linalg.eigvalsh(real_emb_np(Tg_re, Tg_im))))
        e_om = float(np.min(np.linalg.eigvalsh(real_emb_np(om * S_half - Tg_re, -Tg_im))))
        # On submatrix M_half (excluding lag > M_half-1 so exact!)
        e_tcg = float(np.min(np.linalg.eigvalsh(real_emb_np(Tcg_re[:-1, :-1], Tcg_im[:-1, :-1]))))
        e_omc = float(np.min(np.linalg.eigvalsh(real_emb_np(om * S_cos[:-1, :-1] - Tcg_re[:-1, :-1], -Tcg_im[:-1, :-1]))))

        # 4) Bochner matrices for f: T_f, T_{cos(2pi x) f}, T_{(cos(pi x) - sqrt(2)/2) f}
        def f_hat(u):
            if u == 0:
                return (1.0, 0.0)
            au = abs(u)
            re = a[au - 1]
            im = -b[au - 1] if u > 0 else b[au - 1]
            return (re, im)
        Tf_re = np.zeros((M_half + 1, M_half + 1))
        Tf_im = np.zeros((M_half + 1, M_half + 1))
        Tf2_re = np.zeros((M_half - 1, M_half - 1))
        Tf2_im = np.zeros((M_half - 1, M_half - 1))
        Tf1_re = np.zeros((M_half, M_half))
        Tf1_im = np.zeros((M_half, M_half))
        s2h = math.sqrt(2.0) * 0.5
        for r in range(M_half + 1):
            for s in range(M_half + 1):
                re, im = f_hat(r - s)
                Tf_re[r, s] = re; Tf_im[r, s] = im
                if r < M_half - 1 and s < M_half - 1:
                    r1, i1 = f_hat(r - s - 2)
                    r2, i2 = f_hat(r - s + 2)
                    Tf2_re[r, s] = 0.5 * (r1 + r2); Tf2_im[r, s] = 0.5 * (i1 + i2)
                if r < M_half and s < M_half:
                    r1, i1 = f_hat(r - s - 1)
                    r2, i2 = f_hat(r - s + 1)
                    Tf1_re[r, s] = 0.5 * (r1 + r2) - s2h * re
                    Tf1_im[r, s] = 0.5 * (i1 + i2) - s2h * im
        e_tf = float(np.min(np.linalg.eigvalsh(real_emb_np(Tf_re, Tf_im))))
        e_tf2 = float(np.min(np.linalg.eigvalsh(real_emb_np(Tf2_re, Tf2_im))))
        e_tf1 = float(np.min(np.linalg.eigvalsh(real_emb_np(Tf1_re, Tf1_im))))

        err4 = 0.0
        if check_R2:
            P = np.outer(p, p)
            # Check spatial window bounds and P <-> q coupling
            diag_sums = np.array([np.sum(np.diag(np.fliplr(P), k=(d - 1 - s))) for s in range(2 * d - 1)])
            # Direct index check:
            diag_P = np.zeros(2 * d - 1)
            for i in range(d):
                for j in range(d):
                    diag_P[i + j] += P[i, j]
            csP = np.concatenate([[0.0], np.cumsum(diag_P)])
            csQ = np.concatenate([[0.0], np.cumsum(q)])
            for L in range(2 * d - 1):
                for R in range(L, 2 * d - 1):
                    wval = (2.0 * d / (R - L + 2.0)) * (csP[R + 1] - csP[L])
                    err4 = max(err4, wval - om, (csP[R + 1] - csP[L]) - (csQ[R + 2] - csQ[L]))
            for L in range(2 * d):
                for R in range(L, 2 * d):
                    p_lo = max(0, L - 1)
                    p_hi = min(2 * d - 2, R)
                    err4 = max(err4, (csQ[R + 1] - csQ[L]) - (csP[p_hi + 1] - csP[p_lo]))
            err4 = max(err4, np.max(q) - om / (2.0 * d))

        max_err = max(max_err, err1, err2, err3, err4)
        max_neg_eig = min(max_neg_eig, e_tg, e_om, e_tcg, e_omc, e_tf, e_tf2, e_tf1)
        assert max_err < 1e-10 and max_neg_eig > -1e-10, f"Soundness FAILED on {td['name']}: err={max_err}, min_eig={max_neg_eig}"
    print(f"Soundness gate PASSED on all {len(test_data)} test functions (max_ineq_viol={max_err:.2e}, min_eig={max_neg_eig:+.2e}).")
    return S_half, S_cos


def solve_R1_or_R2(d, M_half, mode="R1", S_half=None, S_cos=None, left_mass_bounds=None):
    """
    Solve R1 (Fourier half-integer Bochner + unweighted Parseval) or
    R2 (Joint Spatial-Fourier Shor Matrix + RLT + exact g-cell mass coupling).
    """
    freqs_half = [0.5 * m for m in range(1, M_half + 1)]
    C_lo, C_hi, S_lo, S_hi = build_env_matrices(d, freqs_half, -0.25, 0.25)
    Cg_lo, Cg_hi, Sg_lo, Sg_hi = build_env_matrices(2 * d, freqs_half, -0.5, 0.5)

    p = cp.Variable(d, nonneg=True)
    a = cp.Variable(M_half)
    b = cp.Variable(M_half)
    Omega = cp.Variable(nonneg=True)

    if mode == "R1":
        Z_dim = 1 + 2 * M_half
        Z = cp.Variable((Z_dim, Z_dim), symmetric=True)
        idx_a0, idx_b0 = 1, 1 + M_half
        cons = [
            cp.sum(p) == 1.0,
            Z >> 0,
            Z[0, 0] == 1.0,
            Z[0, idx_a0:idx_b0] == a,
            Z[0, idx_b0:Z_dim] == b,
        ]
    else:
        Z_dim = 1 + d + 2 * M_half
        Z = cp.Variable((Z_dim, Z_dim), symmetric=True)
        idx_p0 = 1
        idx_a0 = 1 + d
        idx_b0 = 1 + d + M_half
        P = Z[idx_p0:idx_a0, idx_p0:idx_a0]
        R_pa = Z[idx_p0:idx_a0, idx_a0:idx_b0]
        R_pb = Z[idx_p0:idx_a0, idx_b0:Z_dim]
        cons = [
            cp.sum(p) == 1.0,
            Z >> 0,
            Z[0, 0] == 1.0,
            Z[0, idx_p0:idx_a0] == p,
            Z[0, idx_a0:idx_b0] == a,
            Z[0, idx_b0:Z_dim] == b,
            P >= 0,
            cp.sum(P, axis=1) == p,
            C_lo @ P <= R_pa.T, R_pa.T <= C_hi @ P,
            S_lo @ P <= R_pb.T, R_pb.T <= S_hi @ P,
        ]

    # Mirror symmetry WLOG
    cons.append(cp.sum(p[:d // 2]) >= 0.5)
    if left_mass_bounds is not None:
        lo_l, hi_l = left_mass_bounds
        cons += [cp.sum(p[:d // 2]) >= lo_l, cp.sum(p[:d // 2]) <= hi_l]

    cons += [C_lo @ p <= a, a <= C_hi @ p, S_lo @ p <= b, b <= S_hi @ p]

    M_aa = Z[idx_a0:idx_b0, idx_a0:idx_b0]
    M_bb = Z[idx_b0:Z_dim, idx_b0:Z_dim]
    M_ab = Z[idx_a0:idx_b0, idx_b0:Z_dim]

    # Unweighted Parseval (both period 1 and period 2)
    even_idx = [m - 1 for m in range(2, M_half + 1, 2)]
    v_even = [cp.square(M_aa[k, k] + M_bb[k, k]) for k in even_idx]
    v_all = [cp.square(M_aa[k, k] + M_bb[k, k]) for k in range(M_half)]
    cons.append(Omega >= 1.0 + 2.0 * cp.sum(v_even))
    cons.append(Omega >= 0.5 * (1.0 + 2.0 * cp.sum(v_all)))

    cg = cp.diag(M_aa) - cp.diag(M_bb)
    sg = 2.0 * cp.diag(M_ab)

    # Non-periodic Bochner blocks for g on [-1/2, 1/2]
    # Build (M_half+1) x (M_half+1) Toeplitz for g and (M_half x M_half) for cos(pi*t)*g
    Tg_re = cp.Variable((M_half + 1, M_half + 1), symmetric=True)
    Tg_im = cp.Variable((M_half + 1, M_half + 1))
    cons += [
        Tg_im == -Tg_im.T,
        hermitian_to_real(Tg_re, Tg_im) >> 0,
        hermitian_to_real(Omega * S_half - Tg_re, -Tg_im) >> 0,
    ]
    for r in range(M_half + 1):
        for s in range(r, M_half + 1):
            u = r - s  # <= 0 => lag s-r >= 0: g_hat(r-s) = c + i*s
            au = abs(u)
            if au == 0:
                cons += [Tg_re[r, s] == 1.0, Tg_im[r, s] == 0.0]
            else:
                cons += [Tg_re[r, s] == cg[au - 1], Tg_im[r, s] == sg[au - 1]]

    # Localized cos(pi*t)*g on size M_half (lags up to M_half - 1)
    Tcg_re = cp.Variable((M_half, M_half), symmetric=True)
    Tcg_im = cp.Variable((M_half, M_half))
    cons += [
        Tcg_im == -Tcg_im.T,
        hermitian_to_real(Tcg_re, Tcg_im) >> 0,
        hermitian_to_real(Omega * S_cos[:-1, :-1] - Tcg_re, -Tcg_im) >> 0,
    ]
    for r in range(M_half):
        for s in range(r, M_half):
            u = r - s  # <= 0
            def g_expr(w):
                aw = abs(w)
                if aw == 0:
                    return 1.0, 0.0
                return cg[aw - 1], (-sg[aw - 1] if w > 0 else sg[aw - 1])
            r1, i1 = g_expr(u - 1)
            r2, i2 = g_expr(u + 1)
            cons += [Tcg_re[r, s] == 0.5 * (r1 + r2), Tcg_im[r, s] == 0.5 * (i1 + i2)]

    # Bochner blocks for f: T_f (size M_half+1), T_{cos(2pi x)f} (size M_half-1), T_{(cos(pi x)-sqrt(2)/2)f} (size M_half)
    Tf_re = cp.Variable((M_half + 1, M_half + 1), symmetric=True)
    Tf_im = cp.Variable((M_half + 1, M_half + 1))
    Tf2_re = cp.Variable((M_half - 1, M_half - 1), symmetric=True)
    Tf2_im = cp.Variable((M_half - 1, M_half - 1))
    Tf1_re = cp.Variable((M_half, M_half), symmetric=True)
    Tf1_im = cp.Variable((M_half, M_half))
    cons += [
        Tf_im == -Tf_im.T, hermitian_to_real(Tf_re, Tf_im) >> 0,
        Tf2_im == -Tf2_im.T, hermitian_to_real(Tf2_re, Tf2_im) >> 0,
        Tf1_im == -Tf1_im.T, hermitian_to_real(Tf1_re, Tf1_im) >> 0,
    ]
    s2h = math.sqrt(2.0) * 0.5
    def f_expr(w):
        aw = abs(w)
        if aw == 0:
            return 1.0, 0.0
        return a[aw - 1], (-b[aw - 1] if w > 0 else b[aw - 1])
    for r in range(M_half + 1):
        for s in range(r, M_half + 1):
            u = r - s
            rf0, if0 = f_expr(u)
            cons += [Tf_re[r, s] == rf0, Tf_im[r, s] == if0]
            if r < M_half - 1 and s < M_half - 1:
                r1, i1 = f_expr(u - 2); r2, i2 = f_expr(u + 2)
                cons += [Tf2_re[r, s] == 0.5 * (r1 + r2), Tf2_im[r, s] == 0.5 * (i1 + i2)]
            if r < M_half and s < M_half:
                r1, i1 = f_expr(u - 1); r2, i2 = f_expr(u + 1)
                cons += [Tf1_re[r, s] == 0.5 * (r1 + r2) - s2h * rf0, Tf1_im[r, s] == 0.5 * (i1 + i2) - s2h * if0]

    # g-cell masses q (also helpful in R2!)
    q = cp.Variable(2 * d, nonneg=True)
    cons += [
        cp.sum(q) == 1.0,
        q <= Omega / (2.0 * d),
        Cg_lo @ q <= cg, cg <= Cg_hi @ q,
        Sg_lo @ q <= sg, sg <= Sg_hi @ q,
    ]

    if mode != "R1":
        # Exact spatial P anti-diagonal sums + P <-> q coupling
        diag_P = []
        for s_idx in range(2 * d - 1):
            terms = [P[i, s_idx - i] for i in range(max(0, s_idx - d + 1), min(d, s_idx + 1))]
            diag_P.append(cp.sum(terms))
        diag_P = cp.hstack(diag_P)
        csP = cp.hstack([0.0, cp.cumsum(diag_P)])
        csQ = cp.hstack([0.0, cp.cumsum(q)])
        for L in range(2 * d - 1):
            for R in range(L, 2 * d - 1):
                spanP = csP[R + 1] - csP[L]
                cons.append((2.0 * d / (R - L + 2.0)) * spanP <= Omega)
                cons.append(spanP <= csQ[R + 2] - csQ[L])
        for L in range(2 * d):
            for R in range(L, 2 * d):
                p_lo = max(0, L - 1)
                p_hi = min(2 * d - 2, R)
                cons.append(csQ[R + 1] - csQ[L] <= csP[p_hi + 1] - csP[p_lo])

    t0 = time.time()
    prob = cp.Problem(cp.Minimize(Omega), cons)
    val = prob.solve(solver=cp.CLARABEL)
    dt = time.time() - t0
    tag = f"{mode}(d={d}, M={M_half})"
    if left_mass_bounds is not None:
        tag += f" pL in {left_mass_bounds}"
    print(f"[{tag}] val = {val:.6f} (status={prob.status}, {dt:.2f}s)", flush=True)
    return float(val)


def main():
    verify_trig_extrema()
    td48 = build_test_functions(48, 24)
    build_R0_baseline(K=24, d=48, test_data=td48)

    d_test = 16
    M_test = 24
    td16 = build_test_functions(d_test, M_test)
    S_half, S_cos = check_soundness_R1_R2(d_test, M_test, td16, check_R2=True)

    solve_R1_or_R2(d_test, M_test, mode="R1", S_half=S_half, S_cos=S_cos)
    solve_R1_or_R2(d_test, M_test, mode="R2", S_half=S_half, S_cos=S_cos)

    # Also test R2 with d=24, M=28
    td24 = build_test_functions(24, 28)
    S_h24, S_c24 = check_soundness_R1_R2(24, 28, td24, check_R2=True)
    solve_R1_or_R2(24, 28, mode="R2", S_half=S_h24, S_cos=S_c24)

    # R3: Test minimal 1D spatial splits on left-half mass p_L = sum(p[:d//2]) in [0.5, 1.0]
    splits = [(0.50, 0.56), (0.56, 0.64), (0.64, 0.72), (0.72, 1.00)]
    split_vals = [solve_R1_or_R2(d_test, M_test, mode="R2", S_half=S_half, S_cos=S_cos, left_mass_bounds=sp_rng) for sp_rng in splits]
    print(f"[R3 4-way p_L split min] = {min(split_vals):.6f}", flush=True)


if __name__ == "__main__":
    main()
