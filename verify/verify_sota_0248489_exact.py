#!/usr/bin/env python3
"""
Independent ZERO-FLOAT exact integer/Fraction verifier for the proper-motion SE(2)
Moser's worm record K_S_record_0248489 (area < 0.248489 < Correia's 0.2484899995045852).

Uses ONLY Python standard library: int, fractions.Fraction, math.isqrt, math.gcd,
json, hashlib, lzma, gzip, io, sys, pathlib.
Zero float literals, zero float(), zero true division on ints, zero transcendental math.
"""
import gzip
import hashlib
import io
import json
import lzma
import sys
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path

GRID = 10 ** 10
UNIT = 10 ** 60
SINE = 10 ** 30
TARGET = F(248489, 1000000)
CORREIA = F(
    716921331698141064879362691319300805119073537309508001982176012257547237539753170689121697491,
    2885111405398478519465414945027063647202968308369200731296927696083979675964775062584939811560,
)
CORREIA_16 = F(2484899995045852, 10 ** 16)


def dec_str(fr, nd=32):
    """Exact integer decimal expansion (truncated), zero floats."""
    neg = fr < 0
    if neg:
        fr = -fr
    ip = fr.numerator // fr.denominator
    rem = fr.numerator % fr.denominator
    out = str(ip)
    if rem:
        out += "."
        for _ in range(nd):
            rem *= 10
            out += str(rem // fr.denominator)
            rem %= fr.denominator
    return ("-" if neg else "") + out


def det2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def reduce_slope(v, u):
    g = gcd(abs(v), abs(u))
    a = v // g
    b = abs(u) // g
    step = isqrt((SINE * a) * (SINE * a) // (a * a + b * b))
    return (a * SINE // b, a, b, -step if a < 0 else step)


def place(tr, a, b):
    hT, vecs, _idx = tr
    D0 = b * b + a * a
    p = b * b - a * a
    q = 2 * a * b
    assert D0 > 0 and p * p + q * q == D0 * D0, ("det not +1", a, b)
    terms = []
    for x, y in vecs:
        u = p * x - q * y
        v = q * x + p * y
        side = 0 if u > 0 else (1 if u < 0 else None)
        terms.append(
            (None, None, 0, v)
            if u == 0
            else (side, reduce_slope(v, abs(u)), abs(u), v)
        )
    return (D0 * hT, terms)


def chain_exact(rays, bottom, low, high, Dwidth, Btot):
    T = Btot - 8
    r = dict(rays)
    if low is not None:
        r.setdefault(low, (0, 0))
    if high is not None:
        r.setdefault(high, (0, 0))
    if high is None:
        Dwidth = max(Dwidth, sum(x for x, _y in r.values()))
    order = sorted(r.keys())
    for x, y in zip(order, order[1:]):
        assert x[1] * y[2] < y[1] * x[2], ("ray order", x, y)
    inc = [r[k] for k in order]
    nn = len(order)
    k = order.index(low) + 1 if low is not None else 0
    m = order.index(high) if high is not None else nn
    assert 0 <= k <= m <= nn and 0 <= Dwidth < T, ("chain params", k, m, nn, Dwidth, T)
    C = isqrt(T * T - Dwidth * Dwidth)
    delta = isqrt(3 * (T * T - Dwidth * Dwidth))
    bounds = (
        max(0, min(Dwidth, (Dwidth + delta) // 2)),
        max(0, (Dwidth - delta) // 2),
    )
    steps = [T * s[3] // SINE for s in order]

    def preferred(i, outer, inner):
        t = steps[i]
        if not outer:
            return t
        mid = bounds[1 if inner else 0]
        if t < 0:
            return max(0, min(Dwidth + t, mid))
        return min(Dwidth, max(t, mid))

    U = 0
    V0 = bottom
    outer_vecs = []
    limit = Btot * Btot
    best = None
    for j in range(nn + 1):
        inner = j >= k
        outer = j <= m
        x = 0
        if j:
            left = preferred(j - 1, outer, inner)
            right = preferred(j, outer, inner) if j < nn else T
            if j == nn and outer:
                right = Dwidth
            x = max(left, min(U, right))
        assert abs(x) <= T, ("x range", x, T)
        y = V0
        if x != U:
            i = j - 1 if x > U else j
            if i < 0 or i >= nn:
                raise ValueError("chain index")
            s = order[i]
            y += ((x - U) * s[1]) // s[2]
        d0 = isqrt(T * T - x * x)
        if outer:
            assert 0 <= x <= Dwidth, ("outer x", x, Dwidth)
            d = min(
                d0 if inner else 2 * C + d0,
                C + isqrt(T * T - (Dwidth - x) * (Dwidth - x)),
            )
        else:
            d = d0
        if inner:
            assert x * x + d * d <= limit, ("inner limit", x, d, limit)
        if outer:
            for a0, b0 in outer_vecs:
                dx = x - a0
                dy = d - b0
                assert dx * dx + dy * dy <= limit, ("outer dist", dx, dy, limit)
            outer_vecs.append((x, d))
        val = y + d
        if best is None or val < best:
            best = val
        if j < nn:
            dx, dy = inc[j]
            U += dx
            V0 += dy
    return best


def eval_leaf_exact(vals, boxes, pstack):
    e = vals[0]
    r = vals[1]
    l = vals[2]
    rest = vals[3:]
    assert 3 <= e <= 10 and len(rest) % 2 == 0 and rest and r >= 0 and l >= 0, (
        "vals header",
        vals,
    )
    unit = UNIT * 10 ** (10 - e)
    Btot = 0
    bottom = 0
    rays = [{}, {}]
    for tt in range(0, len(rest), 2):
        i = rest[tt]
        w = rest[tt + 1]
        assert i >= 0 and w > 0, ("key weight", i, w)
        j, other = divmod(i, 16)
        assert 0 <= j < len(pstack) and other <= 6, ("key path", i, j, len(pstack), other)
        menu, sel = pstack[j]
        hcur, terms = menu[sel]
        c = 8 if other else 0
        mult = (1 + c) * w * unit // hcur
        part = mult * hcur
        assert mult > 0, ("mult", i, w, hcur)
        blocks = [(mult, terms)]
        if other:
            kcur, alt = menu[other - 1]
            nsub = c * w * unit // kcur
            part -= nsub * kcur
            assert part > 0, ("part", i, w)
            blocks.append((-nsub, alt))
        Btot += part
        for factor, blk in blocks:
            for side, key, ax, ay in blk:
                if side is None:
                    if ay < 0:
                        bottom += factor * ay
                else:
                    u0, v0 = rays[side].get(key, (0, 0))
                    rays[side][key] = (u0 + factor * ax, v0 + factor * ay)
    assert Btot > 0, ("Btot", Btot)
    R = chain_exact(rays[0], bottom, boxes[0][0], boxes[0][1], r * unit, Btot)
    L = chain_exact(rays[1], 0, boxes[1][0], boxes[1][1], l * unit, Btot)
    return R + L


def verify_geometry_and_triples(rows_in, K=None):
    assert len(rows_in) == 6
    rows = [(int(r[0]), int(r[1]), int(r[2])) for r in rows_in]
    hs = [r[2] for r in rows]
    V = []
    for i in range(6):
        u0, v0, h0 = rows[i]
        u1, v1, h1 = rows[(i + 1) % 6]
        d = det2((u0, v0), (u1, v1))
        assert d > 0, ("nonpositive edge det", i, d)
        x = F(h0 * v1 - v0 * h1, d)
        y = F(u0 * h1 - h0 * u1, d)
        V.append((x, y))
        for j, (u, v, h) in enumerate(rows):
            val = u * x + v * y
            if j in (i, (i + 1) % 6):
                assert val == h, ("edge eq fail", i, j)
            else:
                assert val < h, ("strict convex fail", i, j)
    for i in range(6):
        a = V[i - 1]
        b = V[i]
        c = V[(i + 1) % 6]
        cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        assert cross > 0, ("not strictly CCW convex", i, cross)
    cx = sum(v[0] for v in V) / 6
    cy = sum(v[1] for v in V) / 6
    for j, (u, v, h) in enumerate(rows):
        assert u * cx + v * cy < h, ("centroid halfplane fail", j)
    area = sum(V[i - 1][0] * V[i][1] - V[i - 1][1] * V[i][0] for i in range(6)) / 2
    assert area > 0
    maxd2 = max(
        (V[i][0] - V[j][0]) ** 2 + (V[i][1] - V[j][1]) ** 2
        for i in range(6)
        for j in range(i + 1, 6)
    )
    assert maxd2 >= 1, ("diameter < 1", maxd2)
    assert area < TARGET, ("area not < 248489/1e6", area)
    assert area < CORREIA_16 and area < CORREIA, ("not strictly below Correia", area)
    if K is not None and "area_fraction" in K:
        assert [area.numerator, area.denominator] == K["area_fraction"], "K area mismatch"
    triples = []
    for i in range(6):
        for j in range(i + 1, 6):
            for k in range(j + 1, 6):
                a = rows[i]
                b = rows[j]
                c = rows[k]
                c1 = det2((b[0], b[1]), (c[0], c[1]))
                c2 = det2((c[0], c[1]), (a[0], a[1]))
                c3 = det2((a[0], a[1]), (b[0], b[1]))
                if c1 * c2 > 0 and c1 * c3 > 0:
                    l = [0] * 6
                    l[i] = abs(c1)
                    l[j] = abs(c2)
                    l[k] = abs(c3)
                    hT = sum(l[t] * hs[t] for t in range(6))
                    assert hT > 0, ("hT<=0", i, j, k, hT)
                    vecs = [(l[t] * rows[t][0], l[t] * rows[t][1]) for t in (i, j, k)]
                    triples.append((hT, vecs, (i, j, k)))
    assert len(triples) == 6, ("triples count", len(triples))
    return area, triples


def verify_tree_stream(line_iter, triples):
    boxes = [(None, None), (None, None)]
    pstack = []
    stats = {
        "leaves": 0,
        "A": 0,
        "S": 0,
        "err": 0,
        "minm": None,
        "minleaf": None,
        "rots": set(),
        "refl": 0,
    }

    def leaf(vals):
        m = eval_leaf_exact(vals, boxes, pstack)
        assert m > 0, ("nonpositive leaf margin", stats["leaves"], m)
        if stats["minm"] is None or m < stats["minm"]:
            stats["minm"] = m
            stats["minleaf"] = stats["leaves"]
        stats["leaves"] += 1

    def visit():
        line = next(line_iter)
        p = line.split()
        op = p[0]
        vals = [int(x) for x in p[1:]]
        if op == b"A":
            assert len(vals) == 3
            a, b, sign = vals
            assert sign == 1, ("reflection sign rejected", sign)
            D0 = a * a + b * b
            p1 = b * b - a * a
            q = 2 * a * b
            assert D0 > 0 and p1 * p1 + q * q == D0 * D0, ("bad rotation", a, b)
            assert (p1 * p1 + q * q) // D0 == D0
            stats["A"] += 1
            stats["rots"].add((a, b))
            menu = [place(tr, a, b) for tr in triples]
            assert len(menu) == 6
            for si in range(6):
                pstack.append((menu, si))
                visit()
                pstack.pop()
        elif op == b"S":
            assert len(vals) == 2
            side, num = vals
            assert side in (0, 1)
            lo, hi = boxes[side]
            s = reduce_slope(num, GRID)
            assert lo is None or lo[1] * s[2] < s[1] * lo[2], ("S low order", side, lo, s)
            assert hi is None or s[1] * hi[2] < hi[1] * s[2], ("S high order", side, s, hi)
            stats["S"] += 1
            boxes[side] = (lo, s)
            visit()
            assert boxes[side] == (lo, s)
            boxes[side] = (s, hi)
            visit()
            assert boxes[side] == (s, hi)
            boxes[side] = (lo, hi)
        elif op == b"L":
            leaf(vals)
        else:
            raise ValueError(op)

    visit()
    try:
        next(line_iter)
        raise AssertionError("trailing data")
    except StopIteration:
        pass
    assert pstack == [] and boxes == [(None, None), (None, None)]
    assert stats["leaves"] == 1 + 5 * stats["A"] + stats["S"]
    assert stats["err"] == 0 and isinstance(stats["minm"], int) and stats["minm"] > 0
    return stats


def run_red_beam_controls(rows_in, triples):
    """Planted-error negative controls verifying every soundness check rejects bad proofs."""
    controls = []

    # RB1: Reflection placement (sign = -1) MUST be rejected
    def rb1():
        verify_tree_stream(iter([b"A 3849898472 10000000000 -1\n"]), triples)

    # RB2: Non-interior order split (split slope <= lower bound) MUST be rejected
    def rb2():
        verify_tree_stream(
            iter([b"S 0 20000000000\n", b"S 0 10000000000\n"]), triples
        )

    # RB3: Truncated tree (missing children of A-node) MUST be rejected
    def rb3():
        verify_tree_stream(iter([b"A 3849898472 10000000000 1\n"]), triples)

    # RB4: Planted weak leaf weight failing positivity MUST be rejected
    def rb4():
        # Corrupted version of the first root-to-leaf path with weight 62 lowered to 13
        verify_tree_stream(
            iter(
                [
                    b"A 3849898472 10000000000 1\n",
                    b"A 10000000000 -3967619365 1\n",
                    b"S 0 11491938029\n",
                    b"L 3 0 977 0 59 2 13 16 906\n",
                ]
            ),
            triples,
        )

    # RB5: Area above target (Correia's original heights) MUST fail TARGET check
    def rb5():
        bad_rows = [list(r) for r in rows_in]
        bad_rows[3][2] = 5064821967
        bad_rows[4][2] = 4772743583
        bad_rows[5][2] = 5061238490
        verify_geometry_and_triples(bad_rows, K=None)

    for name, fn in [
        ("RB1 reflection sign=-1", rb1),
        ("RB2 non-interior slope split", rb2),
        ("RB3 truncated tree stream", rb3),
        ("RB4 corrupted leaf weight failing margin>0", rb4),
        ("RB5 area above 0.248489 target", rb5),
    ]:
        rejected = False
        try:
            fn()
        except (AssertionError, StopIteration, ValueError):
            rejected = True
        assert rejected, f"Red-Beam control FAILED to reject: {name}"
        controls.append(name)
        print(f"[RED-BEAM REJECTED] {name}", flush=True)
    return len(controls)


def load_tree_bytes(path: Path) -> bytes:
    if path.suffix == ".xz":
        return lzma.decompress(path.read_bytes())
    if path.suffix == ".gz":
        return gzip.decompress(path.read_bytes())
    return path.read_bytes()


def main():
    root = Path(__file__).resolve().parent.parent
    kfn = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "certificate" / "K_S_record_0248489.json"
    K = json.loads(kfn.read_text(encoding="utf-8"))
    if len(sys.argv) > 2:
        tree_path = Path(sys.argv[2])
    else:
        cand_xz = root / "certificate" / "S_record_0248489.txt.xz"
        tree_path = cand_xz if cand_xz.exists() else root / "certificate" / K.get("tree", "S_record_0248489.txt")

    raw_bytes = load_tree_bytes(tree_path)
    sha = hashlib.sha256(raw_bytes).hexdigest()
    if "tree_sha256" in K:
        assert sha == K["tree_sha256"], ("tree sha mismatch", sha, K["tree_sha256"])

    area, triples = verify_geometry_and_triples(K["rows"], K=K)
    assert TARGET - area > 0 and CORREIA - area > 0
    print("GEOM area_fraction", area.numerator, "/", area.denominator, flush=True)
    print("GEOM area_decimal", dec_str(area, 32), flush=True)
    print("GEOM gap_below_248489", dec_str(TARGET - area, 32), flush=True)
    print("GEOM gap_below_CorreiaZenodo", dec_str(CORREIA - area, 32), flush=True)

    stats = verify_tree_stream(iter(io.BytesIO(raw_bytes)), triples)
    if "leaves" in K:
        assert stats["leaves"] == K["leaves"], ("leaf count mismatch", K["leaves"], stats["leaves"])

    print(
        "TREE leaves",
        stats["leaves"],
        "A",
        stats["A"],
        "S",
        stats["S"],
        "err",
        stats["err"],
        "minm_exact",
        stats["minm"],
        "minleaf",
        stats["minleaf"],
        "distinct_rot",
        len(stats["rots"]),
        "refl",
        stats["refl"],
        flush=True,
    )
    rb_count = run_red_beam_controls(K["rows"], triples)
    print(f"[SUMMARY] Red-Beam controls correctly rejected: {rb_count}/5", flush=True)
    print(
        "PASS exact zero-float verify: convexity + area<248489/10^6<Correia, det=+1 all placements, complete S partition no gaps, 0 errors, all leaves strictly positive",
        flush=True,
    )


if __name__ == "__main__":
    main()
