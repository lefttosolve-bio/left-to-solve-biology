"""Trusted checker for tanglegram-maximum-crossing-number (tools/biology_verify.py): re-derives crt(T), the tanglegram
crossing number, of a submitted tanglegram exactly, by trying every layout of the left tree.

object.json: {"L": <tree>, "R": <tree>}
  a tree is a nested JSON list: a leaf is an integer label, an internal vertex a list of exactly two subtrees;
  both trees have the leaves 0..n-1, each exactly once, and the matching joins equal labels.
For a fixed layout of L, a pair of matching edges crosses or not according to the flip at the pair's lowest common
ancestor v in R only, so crt = min over layouts of L of sum over internal v of R of min(x_v, a_v*b_v - x_v), where x_v
counts the pairs (one leaf below each child of v) in left-to-right order on the L side (the problem's verify_note).
The layouts of L are visited in Gray-code order (one flip per step; the root's flip changes nothing), updating x
incrementally. Cell: "n=<n>"; value: crt(T). 2^(n-2) steps: n <= 32 here (n = 28 about 15 s, n = 32 a few minutes); larger n: a maintainer.
"""
import sys

OBJECT = '{"L": nested pairs of leaf labels 0..n-1, "R": the same}'
MAX_N = 32


SIDE = "lower"   # the object shows the quantity is at least its value


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def parse(t, n_hint=None):
    """(leaves in left-to-right order, internal vertices as (left leaves, right leaves), root first)."""
    order, internal = [], []

    def walk(x, depth):
        if depth > 200:
            raise Beyond("tree deeper than 200 (more leaves than this checker takes: not decided here, a maintainer decides)")
        if isinstance(x, int) and not isinstance(x, bool):
            order.append(x)
            return [x]
        if isinstance(x, list) and len(x) == 2:
            slot = len(internal)
            internal.append(None)
            a = walk(x[0], depth + 1)
            b = walk(x[1], depth + 1)
            internal[slot] = (a, b)
            return a + b
        raise Refused("a tree is nested lists of exactly two subtrees, with integer leaf labels")

    walk(t, 0)
    return order, internal


def derive(o):
    if not isinstance(o, dict) or set(o) != {"L", "R"}:
        raise Refused("expected exactly the keys L and R")
    lorder, linternal = parse(o["L"])
    rorder, rinternal = parse(o["R"])
    n = len(lorder)
    if n < 2:
        raise Refused(f"n = {n} leaves: this checker takes 2 to {MAX_N}")
    if n > MAX_N:
        raise Beyond(f"n = {n} leaves: this checker takes 2 to {MAX_N} (larger: not decided here, a maintainer decides)")
    if sorted(lorder) != list(range(n)) or sorted(rorder) != list(range(n)):
        raise Refused(f"both trees must have the leaves 0..{n - 1}, each exactly once")
    # pairs of leaves: their R-vertex and orientation side
    pair_v = {}
    sizes = []
    for vi, (a, b) in enumerate(rinternal):
        sizes.append(len(a) * len(b))
        for p in a:
            for q in b:
                pair_v[(p, q)] = (vi, True)    # ordered for v when p (left child of v) comes first on the L side
                pair_v[(q, p)] = (vi, False)
    pos = {leaf: i for i, leaf in enumerate(lorder)}
    x = [0] * len(rinternal)
    # each unordered pair belongs to one L-vertex u (their LCA in L): flipping u toggles exactly those pairs
    groups = []
    state = []  # per pair id: 1 if currently ordered for its R-vertex
    pv = []     # per pair id: its R-vertex
    for ui, (a, b) in enumerate(linternal):
        ids = []
        for p in a:
            for q in b:
                v, first = pair_v[(p, q)]
                ordered = (pos[p] < pos[q]) == first
                pid = len(state)
                state.append(1 if ordered else 0)
                pv.append(v)
                x[v] += 1 if ordered else 0
                ids.append(pid)
        if ui > 0:   # the root's flip changes nothing
            groups.append(ids)
    groups.sort(key=len)
    total = sum(min(xv, s - xv) for xv, s in zip(x, sizes))
    best = total
    k = len(groups)
    for i in range(1, 1 << k):
        g = groups[(i & -i).bit_length() - 1]
        for pid in g:
            v = pv[pid]
            s, xv = sizes[v], x[v]
            total -= min(xv, s - xv)
            if state[pid]:
                state[pid] = 0
                xv -= 1
            else:
                state[pid] = 1
                xv += 1
            x[v] = xv
            total += min(xv, s - xv)
        if total < best:
            best = total
            if best == 0:
                break
    return f"n={n}", best
