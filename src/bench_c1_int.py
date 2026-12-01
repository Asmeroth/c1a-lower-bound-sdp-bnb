import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c1_int_sdp import C1IntConicModel, root_sine_box


def run_ablation():
    print("=== Step 2A: Ablation at K=24, d=64 (Root Box) ===", flush=True)
    bk = [1, 2, 3, 4, 5, 6]
    configs = [
        ("B0: Basic (3x3 + Tf/Tnu + Tg/OmI-Tg + Parseval + b1>=0)", dict(K=24, d=64, K_f=24, use_var2=False, use_Th=False, L_b=6, use_Mb_core=False, K_odd=0, M_slep_g=0, branch_k=None)),
        ("B1: B0 + 2x2 var + Th", dict(K=24, d=64, K_f=24, use_var2=True, use_Th=True, L_b=6, use_Mb_core=False, K_odd=0, M_slep_g=0, branch_k=None)),
        ("B2: B1 + Mb & Cb-Mb (Lb=6) + root box cuts", dict(K=24, d=64, K_f=24, use_var2=True, use_Th=True, L_b=6, use_Mb_core=True, K_odd=0, M_slep_g=0, branch_k=bk)),
        ("B3: B2 + odd half-int (K_odd=6, M_slep=4)", dict(K=24, d=64, K_f=24, use_var2=True, use_Th=True, L_b=6, use_Mb_core=True, K_odd=6, M_slep_g=4, branch_k=bk)),
        ("B2_Kf16: B2 with Kf=16", dict(K=24, d=64, K_f=16, use_var2=True, use_Th=True, L_b=6, use_Mb_core=True, K_odd=0, M_slep_g=0, branch_k=bk)),
    ]
    for name, kw in configs:
        mdl = C1IntConicModel(**kw)
        res = mdl.solve_box()
        gb = ", ".join([f"b{k}:{v:.4f}" for k, v in sorted(res["gaps_b"].items(), key=lambda kv: -kv[1])[:5]])
        ga = ", ".join([f"a{k}:{v:.4f}" for k, v in sorted(res["gaps_a"].items(), key=lambda kv: -kv[1])[:3]])
        print(
            f"[{name}]\n"
            f"  primal={res['primal_val']:.7f}, dual={res['dual_val']:.7f}, dual_safe={res['dual_safe']:.7f} "
            f"(pen={res['pen_est']:.2e}, r_proj={res['r_proj']:.2e}, shift={res['max_psd_shift']:.2e}), "
            f"status={res['status']}, t={res['time']:.3f}s, X={mdl.X_bound_int}\n"
            f"  gaps_b: {gb} | gaps_a: {ga}",
            flush=True,
        )


def run_scaling():
    print("\n=== Step 2B: Root Scaling (B2 config) Across K=24..64 ===", flush=True)
    bk = [1, 2, 3, 4, 5, 6]
    for K, d in [(24, 64), (32, 128), (48, 200), (64, 256)]:
        mdl = C1IntConicModel(K=K, d=d, K_f=K, use_var2=True, use_Th=True, L_b=6, use_Mb_core=True, K_odd=0, branch_k=bk)
        res = mdl.solve_box()
        gb = ", ".join([f"b{k}:{v:.4f}" for k, v in sorted(res["gaps_b"].items(), key=lambda kv: -kv[1])[:5]])
        print(
            f"[K={K:2d}, d={d:3d}] primal={res['primal_val']:.7f}, dual={res['dual_val']:.7f}, dual_safe={res['dual_safe']:.7f} "
            f"(pen={res['pen_est']:.2e}), status={res['status']}, t={res['time']:.3f}s, X={mdl.X_bound_int} | gaps_b: {gb}",
            flush=True,
        )


if __name__ == "__main__":
    run_ablation()
    run_scaling()
