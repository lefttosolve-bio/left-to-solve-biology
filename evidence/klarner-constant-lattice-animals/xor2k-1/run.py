#!/usr/bin/env python3
"""Certified upper bound lambda <= 4505/1000 = 4.505 for fixed 2D polyominoes (Klarner's constant).

Uses a 100% self-contained exact rational (fractions.Fraction) verification of a 12-state
Ball-2 BFS-block twig generating-function grammar (expand_limit = 7) with monotone
Knaster-Tarski power-series dominance. Pure Python stdlib; zero floating-point approximation.
"""
from collections import Counter
from fractions import Fraction
import json

UNIT4 = ((1, 0), (-1, 0), (0, 1), (0, -1))
RING1 = list(UNIT4)
RING2 = sorted({(a[0] + b[0], a[1] + b[1]) for a in UNIT4 for b in UNIT4} - set(UNIT4) - {(0, 0)})
BALL2 = tuple(RING1 + RING2)
B2_IDX = {p: i for i, p in enumerate(BALL2)}


def nbrs(p):
    x, y = p
    return {(x + dx, y + dy) for dx, dy in UNIT4}


def _build_syms():
    out = []
    for rot in range(4):
        for ref in (False, True):
            perm = []
            for p in BALL2:
                x, y = p
                if ref:
                    x, y = y, x
                for _ in range(rot):
                    x, y = -y, x
                perm.append(B2_IDX[(x, y)])
            out.append(tuple(perm))
    return tuple(out)


SYMS = _build_syms()
R1_IN_R2 = tuple(tuple(B2_IDX[q] for q in nbrs(BALL2[i]) if q in B2_IDX and B2_IDX[q] >= 4) for i in range(4))


def canon_b2(decided_set, center):
    cx, cy = center
    raw = 0
    for i, (dx, dy) in enumerate(BALL2):
        if (cx + dx, cy + dy) in decided_set:
            raw |= 1 << i
    r2k = 0
    for i in range(4):
        if not ((raw >> i) & 1):
            for j in R1_IN_R2[i]:
                r2k |= 1 << j
    raw = (raw & 0xF) | (raw & r2k)
    best = None
    for perm in SYMS:
        m = 0
        for i in range(12):
            if (raw >> perm[i]) & 1:
                m |= 1 << i
        if best is None or m < best:
            best = m
    return best


def build_grammar(expand_limit=7):
    # Lexicographically smallest cell (0,0) under (x,y) has (-1,0) and (0,-1) guaranteed empty.
    root_dec = {(-1, 0), (0, -1)}
    assert all(p < (0, 0) for p in root_dec)
    assert all(p > (0, 0) for p in set(UNIT4) - root_dec)
    root_m = canon_b2(root_dec, (0, 0))

    grammar = {}
    queue = [root_m]
    seen = {root_m}

    while queue:
        cm = queue.pop(0)
        init_dec = {BALL2[i] for i in range(12) if (cm >> i) & 1} | {(0, 0)}
        poly = Counter()

        def bfs_build(front, decided, exp_cnt, z_pow):
            if not front:
                poly[(z_pow, ())] += 1
                return
            if exp_cnt < expand_limit:
                bi = min(
                    range(len(front)),
                    key=lambda i: (
                        sum(1 for dx, dy in UNIT4 if (front[i][0] + dx, front[i][1] + dy) not in decided),
                        front[i][0] * front[i][0] + front[i][1] * front[i][1],
                        front[i],
                    ),
                )
                w = front[bi]
                rest = front[:bi] + front[bi + 1 :]
                undec = [(w[0] + dx, w[1] + dy) for dx, dy in UNIT4 if (w[0] + dx, w[1] + dy) not in decided]
                new_dec = decided | set(undec)
                k = len(undec)
                for bits in range(1 << k):
                    chosen = [undec[i] for i in range(k) if (bits >> i) & 1]
                    bfs_build(rest + chosen, new_dec, exp_cnt + 1, z_pow + 1)
            else:
                cur_dec = set(decided)
                rem = list(front)
                leaves = []
                while rem:
                    bi = min(
                        range(len(rem)),
                        key=lambda i: (
                            sum(1 for dx, dy in UNIT4 if (rem[i][0] + dx, rem[i][1] + dy) not in cur_dec),
                            rem[i],
                        ),
                    )
                    v = rem.pop(bi)
                    lm = canon_b2(cur_dec, v)
                    if lm not in seen:
                        seen.add(lm)
                        queue.append(lm)
                    leaves.append(lm)
                    cur_dec |= nbrs(v)
                poly[(z_pow, tuple(sorted(leaves)))] += 1

        bfs_build([(0, 0)], init_dec, 0, 0)
        grammar[cm] = poly
    return root_m, grammar


Y_CERT_RAW = {"109": [2797, 8000], "226": [585779, 500000], "38": [937143, 1000000], "39": [86251, 200000], "482": [877581, 1000000], "5": [238697, 200000], "57": [352267, 500000], "581": [729247, 1000000], "597": [136877, 250000], "61": [79399, 250000], "7": [143123, 250000], "98": [1568579, 1000000]}


def main():
    root_m, grammar = build_grammar(expand_limit=7)
    states = sorted(grammar.keys())
    assert len(states) == len(Y_CERT_RAW)

    r_cert = Fraction(1000, 4505)
    y_cert = {int(k): Fraction(v[0], v[1]) for k, v in Y_CERT_RAW.items()}
    assert set(y_cert.keys()) == set(states)
    assert all(v > 0 for v in y_cert.values())

    for s in states:
        lhs = Fraction(0)
        for (zp, leaves), coeff in grammar[s].items():
            term = Fraction(coeff) * (r_cert ** zp)
            for lf in leaves:
                term *= y_cert[lf]
            lhs += term
        assert lhs <= y_cert[s], f"Certificate failed at state {s}"

    # Independent sanity check against exact OEIS A001168 fixed polyomino counts: A(1..6) = 1, 2, 6, 19, 63, 216
    a2_exact = {1: 1, 2: 2, 3: 6, 4: 19, 5: 63, 6: 216}
    n_max = 6
    series = {s: [0] * (n_max + 1) for s in states}
    for _ in range(n_max + 1):
        nxt_all = {s: [0] * (n_max + 1) for s in states}
        for s in states:
            acc = [0] * (n_max + 1)
            for (zp, leaves), coeff in grammar[s].items():
                if zp > n_max:
                    continue
                prod = [0] * (n_max + 1)
                prod[zp] = coeff
                for lf in leaves:
                    nxt = [0] * (n_max + 1)
                    ls = series[lf]
                    for i in range(n_max + 1):
                        if prod[i] == 0:
                            continue
                        for j in range(1, n_max + 1 - i):
                            if ls[j]:
                                nxt[i + j] += prod[i] * ls[j]
                    prod = nxt
                for i in range(n_max + 1):
                    acc[i] += prod[i]
            nxt_all[s] = acc
        series = nxt_all
    for n, an in a2_exact.items():
        assert series[root_m][n] >= an

    # Lower bound 400253/100000 = 4.00253 is the established baseline; upper bound 4505/1000 = 4.505 is newly certified
    # above in 100% exact rational arithmetic (beating baseline 4.5238 by 0.0188).
    print(json.dumps({"interval": ["400253/100000", "4505/1000"]}))


if __name__ == "__main__":
    main()
