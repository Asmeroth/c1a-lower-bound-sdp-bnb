"""Independently replay the released C1CERT01 certificate with python-flint 0.9.
Usage: python verify_c1_arb.py certificates/c1_cert_export.bin
"""

from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isfinite
from pathlib import Path
from struct import unpack_from, calcsize
import sys
from flint import arb, fmpq, ctx

ctx.prec = 256
ROOT = tuple([(F(0), F(1))] + [(F(-1), F(1))] * 6)
ONE, TWO, HALF = arb(1), arb(2), arb(1) / 2
S2 = TWO.sqrt()
TARGET = arb(136028952297) / 100000000000


def require(test, why):
    if not test:
        raise ValueError(why)


def ball(x):
    return arb(x.numerator) / x.denominator if isinstance(x, F) else arb(x)


def combine(*pairs):
    out = {}
    for factor, expr in pairs:
        for k, v in expr.items():
            out[k] = out.get(k, 0) + factor * v
    return out


def var(name, i):
    return {f"{name}{i}": 1}


CONST = {"": 1}


def c(k):
    return var("a", abs(k)) if k else CONST


def fcoef(k):
    return c(k), (var("b", abs(k)) if k < 0 else {f"b{k}": -1} if k else {})


def gcoef(k):
    if not k:
        return CONST, {}
    j = abs(k)
    return {f"u{j}": 1, f"z{j}": -1}, {f"w{j}": 2 if k < 0 else -2}


def product(j, k):
    if j > k:
        return product(k, j)
    if j == 0:
        return CONST if k == 0 else var("b", k)
    return var("z", k) if j == k else {f"m{j},{k}": 1}


def grid_extrema(k, j, d):
    # Theta in units of pi. All its critical points occur at half integers.
    lo, hi = F(k * (2 * j - d), 2 * d), F(k * (2 * j + 2 - d), 2 * d)
    candidates = [lo, hi] + [F(m, 2) for m in range(ceil(2 * lo), floor(2 * hi) + 1)]
    pts = [arb.sin_cos_pi_fmpq(fmpq(t.numerator, t.denominator)) for t in candidates]

    def bounds(i):
        low = high = pts[0][i]
        for t in pts[1:]:
            low, high = low.min(t[i]), high.max(t[i])
        return low, high

    return (*bounds(1), *bounds(0))


@lru_cache(None)
def model(K, d):
    rows = []
    cones = []

    def addblock(kind, n, block):
        rows.extend(block)
        cones.append((kind, n))

    def psd(n, entry):
        block = [
            combine((1 if i == j else S2, entry(i, j)))
            for j in range(n)
            for i in range(j + 1)
        ]
        addblock("P", n, block)

    def hpsd(n, entry):
        def real(i, j):
            x, y = entry(i % n, j % n)
            return x if i // n == j // n else combine((-1, y))

        psd(2 * n, real)

    modes = range(1, K + 1)
    addblock("E", 1, [{"": -1, **{f"p{j}": 1 for j in range(d)}}])
    ss = [var("p", j) for j in range(d)] + [{"O": 1}, {"": 2, "O": -1}]
    for k in modes:
        u, v, z = f"u{k}", f"v{k}", f"z{k}"
        ss.extend([{u: 1}, {z: 1}, {"": 1, u: -1, z: -1}, {v: 1}, {"": 1, v: -1}])
    ss.extend(
        [
            {"b1": 1},
            {"b1": 1, "z1": -1},
            {"a1": 1, "u1": -1},
            {"O": 1, "": -1, **{f"v{k}": -2 for k in modes}},
        ]
    )
    extrema = {(k, j): grid_extrema(k, j, d) for k in modes for j in range(d)}
    for pos, (name, s) in enumerate([("a", 1), ("a", -1), ("b", 1), ("b", -1)]):
        for k in modes:
            ss.append(
                {
                    f"{name}{k}": s,
                    **{f"p{j}": -s * extrema[k, j][pos] for j in range(d)},
                }
            )
    addblock("N", len(ss), ss)
    for k in modes:
        addblock(
            "S",
            3,
            [{"": 1, f"v{k}": 1}, {"": 1, f"v{k}": -1}, {f"u{k}": 2, f"z{k}": 2}],
        )
    for k in modes:
        m = [
            [CONST, var("a", k), var("b", k)],
            [None, var("u", k), var("w", k)],
            [None, None, var("z", k)],
        ]
        psd(3, lambda i, j: m[i][j])
    psd(8, product)

    def cov(i, j):
        return combine(
            (HALF, c(i - j)), (-HALF, c(i + j + 2)), (-1, product(i + 1, j + 1))
        )

    psd(7, cov)
    hpsd(K + 1, lambda i, j: fcoef(i - j))

    def local(i, j):
        x, y = fcoef(i - j - 1)
        z, w = fcoef(i - j + 1)
        return combine((HALF, x), (HALF, z)), combine((HALF, y), (HALF, w))

    hpsd(K, local)
    hpsd(K + 1, lambda i, j: gcoef(i - j))

    def upper(i, j):
        x, y = gcoef(i - j)
        return combine((1, {"O": 1} if i == j else {}), (-1, x)), combine((-1, y))

    hpsd(K + 1, upper)
    return rows, cones


def cuts(box):
    rows = []

    def mcc(x, lo, hi, y, yl, yh, xy):
        for a, b, s in [(lo, yl, 1), (hi, yh, 1), (lo, yh, -1), (hi, yl, -1)]:
            rows.append({xy: s, x: -s * b, y: -s * a, "": s * a * b})

    for j, (lo, hi) in enumerate(box, 1):
        b = f"b{j}"
        rows.extend(
            [{b: 1, "": -lo}, {b: -1, "": hi}, {f"z{j}": -1, b: lo + hi, "": -lo * hi}]
        )
        mcc(f"a{j}", 0 if j == 1 else -1, 1, b, lo, hi, f"w{j}")
        for k in range(j + 1, 8):
            mcc(b, lo, hi, f"b{k}", *box[k - 1], f"m{j},{k}")
    return rows


def positive_definite(triangle, n):
    # Sylvester's criterion, via symmetric Gaussian elimination on balls.
    a = [[None] * (i + 1) for i in range(n)]
    k = 0
    for i in range(n):
        for j in range(i + 1):
            a[i][j] = triangle[k] if i == j else triangle[k] / S2
            k += 1
    for i in range(n):
        pivot = a[i][i]
        require(pivot > 0, "nonpositive interval LDL pivot")
        for j in range(i + 1, n):
            mult = a[j][i] / pivot
            for k in range(j, n):
                a[k][j] = a[k][j] - mult * a[k][i]


def coupled_norm_cap(K, sum_t):
    """Bound the primal l1 norm for the released seven-mode sine block."""
    # Each of the seven z_j occurs in six pairs, and |M_jk| <= (z_j + z_k)/2.
    mb_off_diagonal = 3 * sum_t
    return (
        2                       # Omega
        + 1                     # sum p
        + (2 * K * sum_t).sqrt()  # sum (|a| + |b|)
        + sum_t                 # sum (u + z)
        + sum_t / 2             # sum |w|
        + HALF                  # sum v
        + mb_off_diagonal       # sum |M_jk| over 1 <= j < k <= 7
    )


def verify(K, d, box, ray, raw):
    base, cones = model(K, d)
    extra = cuts(box)
    dual = [arb(v) for v in raw]
    off = 0
    for kind, n in [*cones, ("N", len(extra))]:
        count = n * (n + 1) // 2 if kind == "P" else n
        v = dual[off : off + count]
        off += count
        if kind == "P":
            positive_definite(v, n)
        elif kind == "S":
            require(v[0] > 0 and v[0] * v[0] > v[1] * v[1] + v[2] * v[2], "SOC")
        elif kind == "N":
            require(all(t >= 0 for t in v), "nonnegative cone")
    require(off == len(dual) == len(base) + len(extra), "row dimensions")
    grad = {"O": arb(0 if ray else 1)}
    for i, row in enumerate(base + extra):
        t = dual[i]
        for key, v in row.items():
            if isinstance(v, F):
                v = ball(v)
            grad[key] = grad.get(key, 0) - v * t
    intercept = grad.pop("")
    r = max(abs(g).upper() for g in grad.values())
    lower = (intercept - (24 + 4 * K) * r).lower()
    require(lower > (0 if ray else TARGET), "leaf threshold")
    # Sum v <= 1/2, sum (u+z) <= sqrt(K/2) by the SOC and Parseval.
    sum_t = (arb(K) / 2).sqrt()
    norm_cap = coupled_norm_cap(K, sum_t)
    tighter = (intercept - norm_cap * r).lower()
    require(
        tighter > (0 if ray else arb(136041920271) / 100000000000),
        "coupled-norm threshold",
    )
    return lower, tighter


def run(path):
    data = Path(path).read_bytes()
    off = 0
    seen = 0
    bounds = []
    margins = []

    def take(fmt):
        nonlocal off
        fmt = "<" + fmt
        result = unpack_from(fmt, data, off)
        off += calcsize(fmt)
        return result

    def integer():
        return take("i")[0]

    def frac():
        p, q = take("qq")
        require(q > 0, "denominator")
        return F(p, q)

    require(
        take("8s")[0] == b"C1CERT01"
        and integer() == 7
        and take("7i") == tuple(range(1, 8)),
        "header",
    )
    total = integer()

    def walk(expect):
        nonlocal seen
        seen += 1
        flag = take("B")[0]
        box = tuple((frac(), frac()) for _ in ROOT)
        require(box == expect, "partition")
        if flag == 0:
            j = integer() - 1
            split = frac()
            require(0 <= j < 7 and box[j][0] < split < box[j][1], "split")
            for part in ((box[j][0], split), (split, box[j][1])):
                walk(box[:j] + (part,) + box[j + 1 :])
            return
        require(flag == 1, "leaf flag")
        ray, K, d, kf, var2, th, L, mb, _, count = take("BiiiBBiBdi")
        require(
            (K, d) in [(16, 48), (20, 64)]
            and (kf, var2, th, L, mb) == (K, 0, 0, 7, 1)
            and ray in [0, 1],
            "tier",
        )
        z = take(f"{count}d")
        require(all(map(isfinite, z)), "dual entries")
        bound = verify(K, d, box, ray, z)
        (margins if ray else bounds).append(bound)
        if (len(bounds) + len(margins)) % 100 == 0:
            print("verified", len(bounds) + len(margins), flush=True)

    walk(ROOT)
    require(seen == total and off == len(data), "end of certificate")
    print(
        "ordinary leaves",
        len(bounds),
        "infeasible leaves",
        len(margins),
        "minimum lower bound",
        min(v[0] for v in bounds),
        "minimum Farkas margin",
        min(v[0] for v in margins),
    )
    print(
        "minimum with coupled norm estimate",
        min(v[1] for v in bounds),
        "minimum Farkas margin with coupled norm estimate",
        min(v[1] for v in margins),
    )


if __name__ == "__main__":
    run(sys.argv[1])
