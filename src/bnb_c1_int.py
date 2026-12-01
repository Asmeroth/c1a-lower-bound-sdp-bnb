import os
import sys
import time
import gzip
import pickle
import argparse
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple, Optional, Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("RAYON_NUM_THREADS", "1")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c1_int_sdp import C1IntConicModel, root_sine_box

_WORKER_MODELS: Dict[Tuple[Any, ...], C1IntConicModel] = {}


def _get_model(cfg: Dict[str, Any]) -> C1IntConicModel:
    key = (
        cfg["K"], cfg["d"], cfg["K_f"], cfg["use_var2"], cfg["use_Th"],
        cfg["L_b"], cfg["use_Mb_core"], cfg.get("K_odd", 0), cfg.get("M_slep_g", 0),
        tuple(cfg["branch_k"]),
    )
    if key not in _WORKER_MODELS:
        os.environ["OMP_NUM_THREADS"] = "1"
        os.environ["OPENBLAS_NUM_THREADS"] = "1"
        os.environ["MKL_NUM_THREADS"] = "1"
        os.environ["RAYON_NUM_THREADS"] = "1"
        _WORKER_MODELS[key] = C1IntConicModel(**cfg)
    return _WORKER_MODELS[key]


def _worker_solve(job: Tuple[int, Dict[int, Tuple[Fraction, Fraction]], Dict[str, Any]]):
    node_id, box_b, cfg = job
    mdl = _get_model(cfg)
    res = mdl.solve_box(box_b, max_iter=250, static_reg=False, project_dual=True)
    return (
        node_id,
        res["dual_safe"],
        res["dual_val"],
        res["r_proj"],
        res["pen_est"],
        res["status"],
        res["gaps_b"],
        res["gaps_a"],
        res["z_proj"],
        res["time"],
        res["is_infeasible_cert"],
        res["farkas_margin"],
    )


class BnBNode:
    def __init__(self, node_id: int, box: Dict[int, Tuple[Fraction, Fraction]], depth: int, tier_idx: int = 0):
        self.node_id = node_id
        self.box = box
        self.depth = depth
        self.tier_idx = tier_idx
        self.split_k: Optional[int] = None
        self.mid: Optional[Fraction] = None
        self.left: Optional["BnBNode"] = None
        self.right: Optional["BnBNode"] = None
        # Leaf certificate fields:
        self.is_leaf: bool = False
        self.leaf_type: str = "optimal"
        self.farkas_margin: float = 0.0
        self.tier_cfg: Optional[Dict[str, Any]] = None
        self.dual_safe: Optional[float] = None
        self.dual_raw: Optional[float] = None
        self.r_proj: Optional[float] = None
        self.pen_est: Optional[float] = None
        self.z_proj: Optional[Any] = None


def serialize_tree(node: BnBNode) -> Dict[str, Any]:
    if node.is_leaf:
        return {
            "type": "leaf",
            "leaf_type": node.leaf_type,
            "farkas_margin": node.farkas_margin,
            "box": node.box,
            "tier": node.tier_cfg,
            "dual_safe": node.dual_safe,
            "dual_raw": node.dual_raw,
            "r_proj": node.r_proj,
            "pen_est": node.pen_est,
            "z_proj": node.z_proj,
        }
    return {
        "type": "split",
        "box": node.box,
        "split_k": node.split_k,
        "mid": node.mid,
        "left": serialize_tree(node.left),
        "right": serialize_tree(node.right),
    }


def choose_split_coord(box: Dict[int, Tuple[Fraction, Fraction]], branch_k: List[int], gaps_b: Dict[int, float]) -> int:
    """
    Adaptive rank-1 gap heuristic: score each coordinate k by
    (z_k - b_k^2) + 0.02 * width_k^2, favoring larger rank-1 gaps and, all else equal, wider intervals.
    """
    best_k = branch_k[0]
    best_score = -1.0
    for k in branch_k:
        w = float(box[k][1] - box[k][0])
        g = gaps_b.get(k, 0.0)
        score = g + 0.02 * (w * w)
        if score > best_score:
            best_score = score
            best_k = k
    return best_k


def _rebuild_from_dict(
    dnode: Dict[str, Any],
    depth: int,
    target: float,
    margin: float,
    tiers: List[Dict[str, Any]],
    escalate_depth: int,
    next_id_ref: List[int],
    frontier: List[BnBNode],
    leaves: List[BnBNode],
    best_open_vals: Dict[int, float],
    stats: Dict[str, Any],
) -> BnBNode:
    nid = next_id_ref[0]
    next_id_ref[0] += 1
    nd = BnBNode(nid, dnode["box"], depth=depth, tier_idx=0)
    if dnode["type"] == "leaf":
        ltype = dnode.get("leaf_type", "optimal")
        dsafe = dnode["dual_safe"]
        if ltype == "infeasible":
            nd.is_leaf = True
            nd.leaf_type = "infeasible"
            nd.farkas_margin = dnode.get("farkas_margin", 1.0)
            nd.tier_cfg = dnode["tier"]
            nd.dual_safe = dsafe
            nd.dual_raw = dnode["dual_raw"]
            nd.r_proj = dnode["r_proj"]
            nd.pen_est = dnode["pen_est"]
            nd.z_proj = dnode["z_proj"]
            leaves.append(nd)
            stats["inf"] += 1
        elif dsafe >= target + margin:
            nd.is_leaf = True
            nd.leaf_type = "optimal"
            nd.tier_cfg = dnode["tier"]
            nd.dual_safe = dsafe
            nd.dual_raw = dnode["dual_raw"]
            nd.r_proj = dnode["r_proj"]
            nd.pen_est = dnode["pen_est"]
            nd.z_proj = dnode["z_proj"]
            leaves.append(nd)
            stats["opt"] += 1
            stats["min_leaf"] = min(stats["min_leaf"], dsafe)
        else:
            if len(tiers) > 1 and depth >= escalate_depth:
                nd.tier_idx = len(tiers) - 1
            best_open_vals[nd.node_id] = dsafe
            frontier.append(nd)
        return nd

    nd.split_k = dnode["split_k"]
    nd.mid = dnode["mid"]
    nd.left = _rebuild_from_dict(dnode["left"], depth + 1, target, margin, tiers, escalate_depth, next_id_ref, frontier, leaves, best_open_vals, stats)
    nd.right = _rebuild_from_dict(dnode["right"], depth + 1, target, margin, tiers, escalate_depth, next_id_ref, frontier, leaves, best_open_vals, stats)
    return nd


def run_bnb(
    target: float,
    tiers: List[Dict[str, Any]],
    margin: float = 2e-4,
    workers: int = 12,
    max_nodes: int = 4000,
    max_depth: int = 32,
    time_limit: float = 600.0,
    escalate_depth: int = 9,
    save_path: Optional[str] = None,
    resume_cert: Optional[str] = None,
) -> Dict[str, Any]:
    t_start = time.time()
    branch_k = tiers[0]["branch_k"]
    frontier: List[BnBNode] = []
    leaves: List[BnBNode] = []
    best_open_vals: Dict[int, float] = {}

    if resume_cert is not None:
        with gzip.open(resume_cert, "rb") as f:
            prev_payload = pickle.load(f)
        assert prev_payload["branch_k"] == branch_k, f"branch_k mismatch: {prev_payload['branch_k']} vs {branch_k}"
        next_id_ref = [0]
        stats = {"opt": 0, "inf": 0, "min_leaf": float("inf")}
        root = _rebuild_from_dict(prev_payload["tree"], 0, target, margin, tiers, escalate_depth, next_id_ref, frontier, leaves, best_open_vals, stats)
        next_id = next_id_ref[0]
        n_opt_leaves = stats["opt"]
        n_inf_leaves = stats["inf"]
        min_leaf_bound = stats["min_leaf"]
        print(f"Resumed {resume_cert} -> {len(leaves)} kept leaves (opt={n_opt_leaves}, inf={n_inf_leaves}), {len(frontier)} open leaves to refine for target={target:.4f}.", flush=True)
    else:
        root = BnBNode(0, root_sine_box(branch_k), depth=0, tier_idx=0)
        next_id = 1
        frontier = [root]
        n_opt_leaves = 0
        n_inf_leaves = 0
        min_leaf_bound = float("inf")

    n_solved = 0
    depth_limited = 0
    depth_limited_bound = float("inf")
    worst_open_bound = float("inf")
    sample_open_gaps: Optional[Tuple[float, Any, Any]] = None

    last_print = t_start
    with ProcessPoolExecutor(max_workers=workers) as ex:
        while frontier:
            if n_solved >= max_nodes or (time.time() - t_start) > time_limit:
                break

            frontier.sort(key=lambda nd: (nd.tier_idx, nd.depth))
            batch = frontier[:max(workers * 2, 16)]
            frontier = frontier[len(batch):]

            node_map = {nd.node_id: nd for nd in batch}
            futures = [ex.submit(_worker_solve, (nd.node_id, nd.box, tiers[nd.tier_idx])) for nd in batch]

            for fut in as_completed(futures):
                nid, dsafe, draw, rproj, pest, status, gb, ga, zproj, dt, is_inf_cert, fmargin = fut.result()
                nd = node_map[nid]
                n_solved += 1
                cfg = tiers[nd.tier_idx]

                if is_inf_cert:
                    nd.is_leaf = True
                    nd.leaf_type = "infeasible"
                    nd.farkas_margin = fmargin
                    nd.tier_cfg = cfg
                    nd.dual_safe = dsafe
                    nd.dual_raw = draw
                    nd.r_proj = rproj
                    nd.pen_est = pest
                    nd.z_proj = zproj
                    leaves.append(nd)
                    n_inf_leaves += 1
                elif dsafe >= target + margin and status in ("Solved", "AlmostSolved"):
                    nd.is_leaf = True
                    nd.leaf_type = "optimal"
                    nd.tier_cfg = cfg
                    nd.dual_safe = dsafe
                    nd.dual_raw = draw
                    nd.r_proj = rproj
                    nd.pen_est = pest
                    nd.z_proj = zproj
                    leaves.append(nd)
                    n_opt_leaves += 1
                    min_leaf_bound = min(min_leaf_bound, dsafe)
                else:
                    worst_open_bound = min(worst_open_bound, dsafe)
                    if sample_open_gaps is None or dsafe < sample_open_gaps[0]:
                        sample_open_gaps = (dsafe, gb, ga)
                    if nd.tier_idx + 1 < len(tiers) and nd.depth >= min(escalate_depth, max_depth):
                        nd.tier_idx += 1
                        best_open_vals[nd.node_id] = dsafe
                        frontier.append(nd)
                    elif nd.depth >= max_depth:
                        depth_limited += 1
                        depth_limited_bound = min(depth_limited_bound, dsafe)
                    else:
                        sk = choose_split_coord(nd.box, branch_k, gb)
                        lo, hi = nd.box[sk]
                        mid = (lo + hi) / 2
                        b_left = dict(nd.box); b_left[sk] = (lo, mid)
                        b_right = dict(nd.box); b_right[sk] = (mid, hi)
                        nd.split_k = sk
                        nd.mid = mid
                        nd.left = BnBNode(next_id, b_left, nd.depth + 1, nd.tier_idx); next_id += 1
                        nd.right = BnBNode(next_id, b_right, nd.depth + 1, nd.tier_idx); next_id += 1
                        best_open_vals[nd.left.node_id] = dsafe
                        best_open_vals[nd.right.node_id] = dsafe
                        frontier.append(nd.left)
                        frontier.append(nd.right)

            now = time.time()
            if now - last_print >= 5.0 or not frontier or n_solved >= max_nodes or (now - t_start) > time_limit:
                last_print = now
                dt_tot = now - t_start
                min_parent = min((best_open_vals.get(nd.node_id, 0.0) for nd in frontier), default=float("inf"))
                min_parent = min(min_parent, depth_limited_bound) if frontier or depth_limited else min_leaf_bound
                print(
                    f"  [target={target:.4f}] solved={n_solved}, leaves={len(leaves)} (opt={n_opt_leaves}, inf={n_inf_leaves}), "
                    f"open={len(frontier) + depth_limited} (depth_limited={depth_limited}), min_leaf={min_leaf_bound:.6f}, min_open={min_parent:.6f}, elapsed={dt_tot:.1f}s",
                    flush=True,
                )

    dt_tot = time.time() - t_start
    n_open = len(frontier) + depth_limited
    completed = (n_open == 0)
    print(
        f"=== BnB finished target={target:.4f}: completed={completed}, leaves={len(leaves)} "
        f"(opt={n_opt_leaves}, inf={n_inf_leaves}), open={n_open} (depth_limited={depth_limited}), solved={n_solved}, "
        f"min_leaf={min_leaf_bound:.6f}, time={dt_tot:.1f}s ===",
        flush=True,
    )
    if not completed and sample_open_gaps is not None:
        print(f"  Worst open bound={sample_open_gaps[0]:.6f}, gaps_b={sample_open_gaps[1]}, gaps_a={sample_open_gaps[2]}", flush=True)

    if completed and save_path is not None:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        payload = {
            "target": target,
            "margin": margin,
            "branch_k": branch_k,
            "tiers": tiers,
            "n_leaves": len(leaves),
            "min_leaf_dual_safe": min_leaf_bound,
            "tree": serialize_tree(root),
        }
        with gzip.open(save_path, "wb") as f:
            pickle.dump(payload, f, protocol=pickle.HIGHEST_PROTOCOL)
        sz_mb = os.path.getsize(save_path) / (1024 * 1024)
        print(f"Saved certificate tree to {save_path} ({sz_mb:.2f} MB).", flush=True)

    return {
        "completed": completed,
        "leaves": len(leaves),
        "open": n_open,
        "solved": n_solved,
        "min_leaf": min_leaf_bound,
        "time": dt_tot,
    }


def make_tiers(tier_mode: str, branch_k: List[int]) -> List[Dict[str, Any]]:
    Lb = max(branch_k)
    t16f = dict(K=16, d=48, K_f=16, use_var2=False, use_Th=False, L_b=Lb, use_Mb_core=True, K_odd=0, M_slep_g=0, branch_k=branch_k)
    t16 = dict(K=16, d=48, K_f=16, use_var2=True, use_Th=False, L_b=Lb, use_Mb_core=True, K_odd=0, M_slep_g=0, branch_k=branch_k)
    t20 = dict(K=20, d=64, K_f=20, use_var2=False, use_Th=False, L_b=Lb, use_Mb_core=True, K_odd=0, M_slep_g=0, branch_k=branch_k)
    t24 = dict(K=24, d=64, K_f=24, use_var2=False, use_Th=False, L_b=Lb, use_Mb_core=True, K_odd=0, M_slep_g=0, branch_k=branch_k)
    if tier_mode == "k16_fast":
        return [t16f]
    if tier_mode == "k16_fast_k20":
        return [t16f, t20]
    if tier_mode == "k16":
        return [t16]
    if tier_mode == "k16_k20":
        return [t16, t20]
    if tier_mode == "k16_k24":
        return [t16, t24]
    if tier_mode == "k20":
        return [t20]
    raise ValueError(tier_mode)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--target", type=float, default=1.32)
    parser.add_argument("--tiers", type=str, default="k16_fast")
    parser.add_argument("--branch_k", type=str, default="1,2,3,4,5,6")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--max_nodes", type=int, default=4000)
    parser.add_argument("--escalate_depth", type=int, default=8)
    parser.add_argument("--time_limit", type=float, default=900.0)
    parser.add_argument("--max_depth", type=int, default=32)
    parser.add_argument("--resume_cert", type=str, default=None)
    parser.add_argument("--save", type=str, default=None)
    args = parser.parse_args()

    branch_k = [int(x.strip()) for x in args.branch_k.split(",") if x.strip()]
    if args.probe:
        tiers = make_tiers(args.tiers, branch_k)
        for tgt in [1.30, 1.32, 1.34, 1.36, 1.38, 1.40]:
            res = run_bnb(
                target=tgt, tiers=tiers, margin=2e-4, workers=args.workers,
                max_nodes=1200, max_depth=18, time_limit=150.0,
                escalate_depth=args.escalate_depth, save_path=None,
            )
            if not res["completed"]:
                print(f"Stopped probe escalation at {tgt:.4f} (did not close within 1200 nodes / 150s).", flush=True)
                break
    else:
        tiers = make_tiers(args.tiers, branch_k)
        run_bnb(
            target=args.target, tiers=tiers, margin=2e-4, workers=args.workers,
            max_nodes=args.max_nodes, max_depth=args.max_depth, time_limit=args.time_limit,
            escalate_depth=args.escalate_depth, save_path=args.save, resume_cert=args.resume_cert,
        )
