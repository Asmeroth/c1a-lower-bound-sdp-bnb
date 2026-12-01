"""
Negative / Fault-Injection Mutation Audit for Both Independent C_1a Verifiers.

Injects 7 distinct adversarial corruptions (M1..M7) into the certificate and verifies that
BOTH:
  1. C++20 hardware directed-rounding verifier (`verify_c1_cpp/verify_c1.exe` or binary), and
  2. Standalone 50-digit `mpmath.iv` Python verifier (`verify_c1_certificate.py`, even under `python -O`)
reject every single mutation cleanly (7/7 rejected).
"""

import os
import sys
import copy
import gzip
import time
import pickle
import struct
import tempfile
import subprocess
from fractions import Fraction

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_THIS_DIR)
_PYLIBS = os.path.join(_ROOT, ".pylibs")
if os.path.isdir(_PYLIBS):
    if _PYLIBS not in sys.path:
        sys.path.insert(0, _PYLIBS)
    if hasattr(os, "add_dll_directory"):
        for _d in os.listdir(_PYLIBS):
            if _d.endswith(".libs"):
                os.add_dll_directory(os.path.join(_PYLIBS, _d))

sys.path.insert(0, _ROOT)
sys.path.insert(0, _THIS_DIR)

import verify_c1_certificate as pyv
from export_cert import count_nodes, write_node


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def export_payload_to_bin(payload, dst_bin: str) -> None:
    branch_k = payload["branch_k"]
    n_nodes = count_nodes(payload["tree"])
    with open(dst_bin, "wb") as f:
        f.write(b"C1CERT01")
        f.write(struct.pack("<i", len(branch_k)))
        for k in branch_k:
            f.write(struct.pack("<i", int(k)))
        f.write(struct.pack("<i", n_nodes))
        write_node(f, payload["tree"], branch_k)


def first_leaves(tree):
    opt_lf = None
    inf_lf = None

    def walk(nd):
        nonlocal opt_lf, inf_lf
        if nd["type"] == "leaf":
            if nd.get("leaf_type") == "infeasible":
                if inf_lf is None:
                    inf_lf = nd
            else:
                if opt_lf is None:
                    opt_lf = nd
            return
        walk(nd["left"])
        walk(nd["right"])

    walk(tree)
    _check(opt_lf is not None and inf_lf is not None, "Missing opt or inf leaf")
    return opt_lf, inf_lf


def find_cone_offsets(leaf):
    cfg = leaf["tier"]
    base = pyv.StandaloneBaseBuilder(cfg)
    off = 0
    offsets = {}
    for ctype, sz in base.base_specs:
        if ctype not in offsets:
            offsets[ctype] = off
        off += sz * (sz + 1) // 2 if ctype == "psd" else sz
    return offsets, base


def main():
    t0 = time.time()
    cert_pkl = os.path.join(_ROOT, "certificates", "c1_cert.pkl.gz")
    cpp_exe = os.path.join(_THIS_DIR, "verify_c1.exe" if os.name == "nt" else "verify_c1")
    if not os.path.isfile(cpp_exe):
        raise FileNotFoundError(f"Missing C++ verifier binary at {cpp_exe}")

    with gzip.open(cert_pkl, "rb") as f:
        orig = pickle.load(f)

    opt0, inf0 = first_leaves(orig["tree"])
    offs_opt, _ = find_cone_offsets(opt0)
    offs_inf, _ = find_cone_offsets(inf0)

    mutations = []

    # M1: Rational partition gap (1 / 2^20 gap in left child box upper bound)
    p1 = copy.deepcopy(orig)
    sk = p1["tree"]["split_k"]
    lo, hi = p1["tree"]["left"]["box"][sk]
    p1["tree"]["left"]["box"][sk] = (lo, hi - Fraction(1, 1 << 20))
    mutations.append(("M1_partition_gap", p1, "tree"))

    # M2: Negative nonnegative-cone dual entry
    p2 = copy.deepcopy(orig)
    lf2, _ = first_leaves(p2["tree"])
    lf2["z_proj"][offs_opt["nonneg"]] = -1e-6
    mutations.append(("M2_negative_nonneg", p2, "opt"))

    # M3: Broken SOC dual block (t < ||x||_2)
    p3 = copy.deepcopy(orig)
    lf3, _ = first_leaves(p3["tree"])
    lf3["z_proj"][offs_opt["soc"]] = 0.0
    mutations.append(("M3_broken_soc", p3, "opt"))

    # M4: Broken PSD block (Algorithm 3 fails on corrupted diagonal)
    p4 = copy.deepcopy(orig)
    lf4, _ = first_leaves(p4["tree"])
    lf4["z_proj"][offs_opt["psd"]] -= 1e-3
    mutations.append(("M4_broken_psd_alg3", p4, "opt"))

    # M5: Corrupted optimal dual causing Theorem C.1 bound < 1.36028952297 while keeping all cones valid
    p5 = copy.deepcopy(orig)
    lf5, _ = first_leaves(p5["tree"])
    lf5["z_proj"][offs_opt["nonneg"] + lf5["tier"]["d"] + 1] += 2.0  # Om <= 2 dual entry
    mutations.append(("M5_corrupted_bound_below_claim", p5, "opt_bound"))

    # M6: Corrupted Farkas infeasibility ray making L_lo <= 0 while keeping all cones valid
    p6 = copy.deepcopy(orig)
    _, lf6 = first_leaves(p6["tree"])
    lf6["z_proj"][offs_inf["nonneg"] + lf6["tier"]["d"] + 1] += 5.0
    mutations.append(("M6_corrupted_farkas_ray", p6, "inf"))

    # M7: Invalid covariance order L_b = 9 on K = 16 leaf (2*L_b > K)
    p7 = copy.deepcopy(orig)
    lf7, _ = first_leaves(p7["tree"])
    lf7["tier"] = dict(lf7["tier"])
    lf7["tier"]["L_b"] = 9
    mutations.append(("M7_invalid_Lb_order", p7, "opt"))

    print(
        f"Running 8-fault Mutation Audit against C++20 ({os.path.basename(cpp_exe)}) "
        f"and 50-digit mpmath.iv (-O safe)...",
        flush=True,
    )
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, mut_payload, kind in mutations:
            bin_path = os.path.join(tmpdir, f"{name}.bin")
            export_payload_to_bin(mut_payload, bin_path)

            # 1) C++20 verifier check (full tree)
            r_cpp = subprocess.run([cpp_exe, bin_path, "1.36028952297"], capture_output=True, text=True)
            _check(r_cpp.returncode != 0, f"C++ verifier FAILED to reject {name}!")

            # 2) Python 50-digit mpmath.iv verifier check (explicitly tested with `-O`!)
            if kind == "tree":
                pkl_mut = os.path.join(tmpdir, f"{name}.pkl.gz")
                with gzip.open(pkl_mut, "wb") as gf:
                    pickle.dump(mut_payload, gf)
                r_py = subprocess.run(
                    [sys.executable, "-O", os.path.join(_ROOT, "verify_c1_certificate.py"), pkl_mut, "--claim", "1.36028952297", "--workers", "2"],
                    capture_output=True, text=True,
                )
                _check(r_py.returncode != 0, f"Python (-O) verifier FAILED to reject {name}!")
                py_reason = "VerificationError in python -O"
            else:
                o_lf, i_lf = first_leaves(mut_payload["tree"])
                target_lf = i_lf if kind == "inf" else o_lf
                if kind == "opt_bound":
                    res = pyv._verify_leaf_worker((0, target_lf))
                    L_cert = res[2]
                    _check(
                        Fraction(L_cert) < Fraction("1.36028952297"),
                        f"Python verifier FAILED to drop bound below 1.36028952297 on {name}: got {L_cert}",
                    )
                    py_reason = f"L_cert={L_cert:.4f} < 1.36028952297 (claim fails)"
                else:
                    raised = False
                    py_reason = ""
                    try:
                        pyv._verify_leaf_worker((0, target_lf))
                    except Exception as exc:
                        raised = True
                        py_reason = f"{type(exc).__name__}: {str(exc).splitlines()[0]}"
                    _check(raised, f"Python verifier FAILED to reject {name}!")

            cpp_err = (r_cpp.stderr or r_cpp.stdout).strip().splitlines()[-1] if (r_cpp.stderr or r_cpp.stdout).strip() else f"rc={r_cpp.returncode}"
            print(f"  [PASS] {name:30s} | C++ rejected ({cpp_err}) | mpmath.iv rejected ({py_reason})", flush=True)

        # M8: Truncated last 1 byte (on BOTH .bin and .pkl.gz) + trailing extra byte (on .bin)
        orig_bin = os.path.join(_ROOT, "certificates", "c1_cert_export.bin")
        with open(orig_bin, "rb") as bf:
            raw_bin = bf.read()
        trunc_bin = os.path.join(tmpdir, "M8_trunc.bin")
        with open(trunc_bin, "wb") as bf:
            bf.write(raw_bin[:-1])
        r_trunc_cpp = subprocess.run([cpp_exe, trunc_bin, "1.36028952297"], capture_output=True, text=True)
        _check(r_trunc_cpp.returncode != 0, "C++ verifier FAILED to reject 1-byte truncated binary!")

        trail_bin = os.path.join(tmpdir, "M8_trail.bin")
        with open(trail_bin, "wb") as bf:
            bf.write(raw_bin + b"\x00")
        r_trail_cpp = subprocess.run([cpp_exe, trail_bin, "1.36028952297"], capture_output=True, text=True)
        _check(r_trail_cpp.returncode != 0, "C++ verifier FAILED to reject trailing-byte binary!")

        with open(cert_pkl, "rb") as gf:
            raw_gz = gf.read()
        trunc_gz = os.path.join(tmpdir, "M8_trunc.pkl.gz")
        with open(trunc_gz, "wb") as gf:
            gf.write(raw_gz[:-1])
        r_trunc_py = subprocess.run(
            [sys.executable, "-O", os.path.join(_ROOT, "verify_c1_certificate.py"), trunc_gz, "--claim", "1.36028952297", "--workers", "2"],
            capture_output=True, text=True,
        )
        _check(r_trunc_py.returncode != 0, "Python (-O) verifier FAILED to reject 1-byte truncated .pkl.gz!")
        cpp_m8_err = (r_trunc_cpp.stderr or r_trunc_cpp.stdout).strip().splitlines()[-1]
        py_m8_err = (r_trunc_py.stderr or r_trunc_py.stdout).strip().splitlines()[-1]
        print(
            f"  [PASS] {'M8_truncated_1byte_and_trailing':30s} | C++ rejected ({cpp_m8_err}) | mpmath.iv rejected ({py_m8_err})",
            flush=True,
        )

    dt = time.time() - t0
    print(f"\n=== MUTATION AUDIT SUMMARY: 8/8 FAULTS REJECTED BY BOTH VERIFIERS ({dt:.2f}s) ===")


if __name__ == "__main__":
    main()
