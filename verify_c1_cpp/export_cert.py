"""
Export certificates/c1_cert.pkl.gz to a simple standalone binary format
for zero-Python independent verification in C++20.

Binary format (little-endian):
  Magic: b"C1CERT01" (8 bytes)
  int32 n_branch_k (= 7)
  int32[n_branch_k] branch_k
  int32 n_nodes
  For each node in preorder:
    uint8 is_leaf (0=split, 1=leaf)
    For n_branch_k coords k:
      int64 lo_num, int64 lo_den, int64 hi_num, int64 hi_den
    If split:
      int32 split_k
      int64 mid_num, int64 mid_den
    Else (leaf):
      uint8 is_infeasible (0=optimal, 1=infeasible)
      int32 K, int32 d, int32 K_f, uint8 use_var2, uint8 use_Th, int32 L_b, uint8 use_Mb_core
      double dual_safe
      int32 z_len
      double[z_len] z_proj
"""
import argparse
import gzip
import pickle
import struct
import os
from fractions import Fraction


def count_nodes(nd):
    if nd["type"] == "leaf":
        return 1
    return 1 + count_nodes(nd["left"]) + count_nodes(nd["right"])


def write_node(f, nd, branch_k):
    is_leaf = 1 if nd["type"] == "leaf" else 0
    f.write(struct.pack("<B", is_leaf))
    for k in branch_k:
        lo, hi = nd["box"][k]
        assert isinstance(lo, Fraction) and isinstance(hi, Fraction)
        f.write(struct.pack("<qqqq", lo.numerator, lo.denominator, hi.numerator, hi.denominator))
    if not is_leaf:
        mid = nd["mid"]
        f.write(struct.pack("<iqq", int(nd["split_k"]), mid.numerator, mid.denominator))
        write_node(f, nd["left"], branch_k)
        write_node(f, nd["right"], branch_k)
    else:
        is_inf = 1 if nd.get("leaf_type") == "infeasible" else 0
        cfg = nd["tier"]
        f.write(
            struct.pack(
                "<BiiiBBiBd",
                is_inf,
                int(cfg["K"]),
                int(cfg["d"]),
                int(cfg["K_f"]),
                1 if cfg["use_var2"] else 0,
                1 if cfg["use_Th"] else 0,
                int(cfg["L_b"]),
                1 if cfg["use_Mb_core"] else 0,
                float(nd["dual_safe"]),
            )
        )
        z = nd["z_proj"]
        f.write(struct.pack("<i", len(z)))
        f.write(z.astype("<f8").tobytes())


def main():
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    parser = argparse.ArgumentParser(description="Export c1_cert.pkl.gz to standalone binary format.")
    parser.add_argument("src", nargs="?", default=os.path.join(repo_root, "certificates", "c1_cert.pkl.gz"))
    parser.add_argument("dst", nargs="?", default=os.path.join(repo_root, "certificates", "c1_cert_export.bin"))
    args = parser.parse_args()
    src, dst = args.src, args.dst
    with gzip.open(src, "rb") as f:
        payload = pickle.load(f)
    branch_k = payload["branch_k"]
    n_nodes = count_nodes(payload["tree"])
    os.makedirs(os.path.dirname(os.path.abspath(dst)), exist_ok=True)
    with open(dst, "wb") as f:
        f.write(b"C1CERT01")
        f.write(struct.pack("<i", len(branch_k)))
        for k in branch_k:
            f.write(struct.pack("<i", int(k)))
        f.write(struct.pack("<i", n_nodes))
        write_node(f, payload["tree"], branch_k)
    sz = os.path.getsize(dst) / (1024 * 1024)
    print(f"Exported {n_nodes} nodes ({payload['n_leaves']} leaves) to {dst} ({sz:.2f} MB).")


if __name__ == "__main__":
    main()
