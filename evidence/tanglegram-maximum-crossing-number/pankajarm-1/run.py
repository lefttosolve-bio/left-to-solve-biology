"""Exact crossing number crt(T) of one explicit size-N tanglegram (tanglegram-maximum-crossing-number).

The tanglegram is given below as two rooted binary trees in Newick form whose leaves are the
integers 0..N-1; left leaf i is matched to right leaf i.  The program computes crt(T), the minimum
over all layouts (child orders at every internal vertex of both trees) of the number of crossing
pairs of matching edges, with exact integer arithmetic, by two independent methods:

  Method A (lower and upper bound, all layouts of both trees): signed-matrix formulation,
           exact maximisation by degree-one elimination + exhaustive Gray-code enumeration;
           the attaining layout is rebuilt and its crossings are recounted directly.
  Method B (independent): enumerate the flips of the non-cherry internal vertices of the left tree
           (half of them, by global reversal), optimise every vertex of the right tree separately.

Both must agree; the program then prints {"interval": ["c", "c"]}.
Only the standard library is used.  See README.md for the proofs.
"""
import json
import sys
from itertools import combinations

N = 31
LEFT = "((((((24,6),25),(((15,12),30),(13,3))),((11,19),((18,29),14))),((10,20),(4,(5,21)))),(((0,(8,9)),(((16,22),17),(2,28))),(((27,26),(7,1)),23)))"
RIGHT = "((((15,(18,0)),((4,16),(24,27))),(((25,(11,2)),((10,8),(30,7))),((5,(13,23)),(14,17)))),(((3,22),((6,(20,9)),(19,1))),((12,26),(29,(21,28)))))"
CLAIM = 199


# ---------------------------------------------------------------- parsing and checks
def parse(s):
    pos = 0

    def rec():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            a = rec()
            assert s[pos] == ","
            pos += 1
            b = rec()
            assert s[pos] == ")"
            pos += 1
            return (a, b)
        j = pos
        while pos < len(s) and s[pos].isdigit():
            pos += 1
        assert j < pos, "bad Newick"
        return int(s[j:pos])

    t = rec()
    assert pos == len(s), "trailing characters in Newick"
    return t


def leaves(t):
    return [t] if isinstance(t, int) else leaves(t[0]) + leaves(t[1])


def internal_nodes(t, out):
    """pre-order list of (node, leafset_child0, leafset_child1)"""
    if isinstance(t, tuple):
        out.append((t, frozenset(leaves(t[0])), frozenset(leaves(t[1]))))
        internal_nodes(t[0], out)
        internal_nodes(t[1], out)
    return out


def layout(t, flip, idx):
    """left-to-right leaf order of tree t when internal vertex k is flipped iff flip[k]"""
    if isinstance(t, int):
        return [t]
    a = layout(t[0], flip, idx)
    b = layout(t[1], flip, idx)
    return b + a if flip[idx[id(t)]] else a + b


def crossings(orderL, orderR):
    """number of pairs of matching edges in opposite order on the two sides (direct count)"""
    pr = {x: i for i, x in enumerate(orderR)}
    seq = [pr[x] for x in orderL]
    return sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])


L = parse(LEFT)
R = parse(RIGHT)
assert sorted(leaves(L)) == list(range(N)), "left leaves must be 0..N-1, each once"
assert sorted(leaves(R)) == list(range(N)), "right leaves must be 0..N-1, each once"
IL = internal_nodes(L, [])
IR = internal_nodes(R, [])
assert len(IL) == N - 1 and len(IR) == N - 1
idxL = {id(t): k for k, (t, _, _) in enumerate(IL)}
idxR = {id(t): k for k, (t, _, _) in enumerate(IR)}
NP = N * (N - 1) // 2

# reference layouts (no flips) and leaf positions
refL = layout(L, [0] * (N - 1), idxL)
refR = layout(R, [0] * (N - 1), idxR)
posL = {x: i for i, x in enumerate(refL)}
posR = {x: i for i, x in enumerate(refR)}


def lca_index(nodes, a, b):
    """index of the internal vertex separating a and b (one in each child): the lowest common ancestor"""
    hits = [k for k, (_, c0, c1) in enumerate(nodes) if (a in c0 and b in c1) or (a in c1 and b in c0)]
    assert len(hits) == 1
    return hits[0]


# ---------------------------------------------------------------- Method A
# W[u][v] = sum over leaf pairs {a,b} with lca_L = u, lca_R = v of (+1 if the reference orders agree, else -1).
# Flipping vertex w reverses the relative order of a pair exactly when w is the pair's lca on that side,
# so with flip signs x_u, y_v in {+1,-1} the layout has  agreements - crossings = sum_uv W[u][v] x_u y_v,
# i.e. crossings = (NP - x^T W y) / 2.  Hence crt = (NP - M) / 2 with M = max_{x,y} x^T W y.
W = [[0] * (N - 1) for _ in range(N - 1)]
for a, b in combinations(range(N), 2):
    u = lca_index(IL, a, b)
    v = lca_index(IR, a, b)
    agree = (posL[a] < posL[b]) == (posR[a] < posR[b])
    W[u][v] += 1 if agree else -1


def max_bilinear(W, nr, nc):
    """exact max over x in {+-1}^nr, y in {+-1}^nc of sum W[i][j] x_i y_j, plus an attaining (x, y)."""
    E = {(i, j): W[i][j] for i in range(nr) for j in range(nc) if W[i][j] != 0}
    x = [1] * nr
    y = [1] * nc
    total = 0
    # (1) degree-one elimination.  If variable z (row or column) occurs in exactly one nonzero
    #     term w*z*z', then for every value of the other variables z can be chosen with w*z*z' = |w|;
    #     so the maximum equals |w| + the maximum of the remaining terms, and z is set afterwards.
    deferred = []  # (kind, index, partner kind, partner index, weight), resolved in reverse order
    changed = True
    while changed:
        changed = False
        rdeg = {}
        cdeg = {}
        for (i, j) in E:
            rdeg.setdefault(i, []).append(j)
            cdeg.setdefault(j, []).append(i)
        for i, js in rdeg.items():
            if len(js) == 1 and (i, js[0]) in E and len([1 for (a, b) in E if a == i]) == 1:
                j = js[0]
                w = E.pop((i, j))
                total += abs(w)
                deferred.append(("r", i, j, w))
                changed = True
                break
        if changed:
            continue
        for j, is_ in cdeg.items():
            if len(is_) == 1 and len([1 for (a, b) in E if b == j]) == 1:
                i = is_[0]
                w = E.pop((i, j))
                total += abs(w)
                deferred.append(("c", j, i, w))
                changed = True
                break
    # (2) connected components of the remaining bipartite graph; each is maximised separately by
    #     enumerating every sign vector on its smaller side (one sign fixed: (x,y) -> (-x,-y) is a
    #     symmetry) and choosing each opposite variable optimally (|column sum|).
    rows = sorted({i for (i, j) in E})
    adj = {}
    for (i, j) in E:
        adj.setdefault(("r", i), []).append(("c", j))
        adj.setdefault(("c", j), []).append(("r", i))
    seen = set()
    enumerated = 0
    for start in rows:
        if ("r", start) in seen:
            continue
        comp = []
        stack = [("r", start)]
        seen.add(("r", start))
        while stack:
            z = stack.pop()
            comp.append(z)
            for z2 in adj[z]:
                if z2 not in seen:
                    seen.add(z2)
                    stack.append(z2)
        cr = sorted(k for (t, k) in comp if t == "r")
        cc = sorted(k for (t, k) in comp if t == "c")
        if len(cr) <= len(cc):
            side, other = cr, cc
            wt = lambda s, o: E.get((s, o), 0)
            xs, ys = x, y
        else:
            side, other = cc, cr
            wt = lambda s, o: E.get((o, s), 0)
            xs, ys = y, x
        m = len(side)
        rowsw = [[wt(s, o) for o in other] for s in side]
        colsum = [sum(rowsw[a][b] for a in range(m)) for b in range(len(other))]
        signs = [1] * m
        cur = sum(abs(c) for c in colsum)
        best, bestsigns = cur, signs[:]
        for k in range(1, 1 << (m - 1)):  # Gray code: flip bit ctz(k); sign of side[m-1] stays +1
            a = (k & -k).bit_length() - 1
            d = -2 * signs[a]
            signs[a] = -signs[a]
            rw = rowsw[a]
            for b in range(len(other)):
                if rw[b]:
                    o = colsum[b]
                    colsum[b] = o + d * rw[b]
                    cur += abs(colsum[b]) - abs(o)
            if cur > best:
                best, bestsigns = cur, signs[:]
        enumerated += 1 << (m - 1)
        total += best
        for a, s in enumerate(side):
            xs[s] = bestsigns[a]
        for b, o in enumerate(other):
            c = sum(rowsw[a][b] * bestsigns[a] for a in range(m))
            ys[o] = 1 if c >= 0 else -1
    for kind, z, partner, w in reversed(deferred):
        if kind == "r":
            x[z] = 1 if w * y[partner] > 0 else -1
        else:
            y[z] = 1 if w * x[partner] > 0 else -1
    return total, x, y, enumerated


M, xbest, ybest, enum_count = max_bilinear(W, N - 1, N - 1)
assert (NP - M) % 2 == 0
crtA = (NP - M) // 2
# the attaining layout: flip vertex u iff its sign is -1; recount its crossings directly
flL = [1 if s < 0 else 0 for s in xbest]
flR = [1 if s < 0 else 0 for s in ybest]
direct = crossings(layout(L, flL, idxL), layout(R, flR, idxR))
assert direct == crtA, (direct, crtA)
print(f"Method A: N={N}, pairs={NP}, max signed agreement={M}, crt={crtA}, "
      f"sign vectors enumerated={enum_count}, attaining layout recounted directly: {direct} crossings")

# ---------------------------------------------------------------- Method B (independent check)
# For a fixed layout of L, each pair's order on the right is changed only by the flip of its right lca v,
# so the best right layout costs sum_v min(c_v, p_v - c_v) (c_v crossing pairs, p_v pairs at v).
# A cherry of L holds one pair that no other flip affects, so it can always be uncrossed: only flips of
# non-cherry internal vertices of L matter (minus one more by global reversal of both trees, which keeps
# every crossing).  Enumerate them all.
lcaR = {}
for a, b in combinations(range(N), 2):
    lcaR[(a, b)] = lca_index(IR, a, b)
cherryL = [k for k, (t, c0, c1) in enumerate(IL) if len(c0) == 1 and len(c1) == 1]
free = [k for k in range(N - 1) if k not in cherryL and k != 0]  # vertex 0 = root of L
if len(free) <= 18:
    bestB = None
    pairs = list(combinations(range(N), 2))
    cherry_pairs = set()
    for k in cherryL:
        _, c0, c1 = IL[k]
        cherry_pairs.add(tuple(sorted((next(iter(c0)), next(iter(c1))))))
    for mask in range(1 << len(free)):
        fl = [0] * (N - 1)
        for bit, k in enumerate(free):
            if mask >> bit & 1:
                fl[k] = 1
        oL = layout(L, fl, idxL)
        pL = {z: i for i, z in enumerate(oL)}
        cross = [0] * (N - 1)
        tot = [0] * (N - 1)
        for (a, b) in pairs:
            v = lcaR[(a, b)]
            tot[v] += 1
            if (a, b) in cherry_pairs:
                continue  # cherry of L: oriented to agree with the right side
            if (pL[a] < pL[b]) != (posR[a] < posR[b]):
                cross[v] += 1
        # a cherry pair never crosses (its cherry is oriented after the right layout is chosen),
        # so it is removed from p_v as well as from c_v.
        for (a, b) in cherry_pairs:
            tot[lcaR[(a, b)]] -= 1
        val = sum(min(cross[v], tot[v] - cross[v]) for v in range(N - 1))
        if bestB is None or val < bestB:
            bestB = val
    print(f"Method B: {1 << len(free)} layouts of the non-cherry vertices of L, crt={bestB}")
    assert bestB == crtA, (bestB, crtA)
else:
    print("Method B skipped (too many non-cherry vertices)")

assert crtA == CLAIM
print(json.dumps({"interval": [str(crtA), str(crtA)]}))
