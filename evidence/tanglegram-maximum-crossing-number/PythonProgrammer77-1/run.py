#!/usr/bin/env python3
"""Exact self-contained verification of a size-16 tanglegram with crt(T) = 48."""
import json

L = [[[[0, 1], [2, 3]], [[4, 5], [6, 7]]], [[[8, 9], [10, 11]], [[12, 13], [14, 15]]]]
R = [[[[8, 1], [13, 4]], [[6, 15], [3, 11]]], [[[0, 14], [5, 10]], [[7, 9], [12, 2]]]]


def parse_tree(t):
    order, internal = [], []

    def walk(x):
        if isinstance(x, int) and not isinstance(x, bool):
            order.append(x)
            return [x]
        assert isinstance(x, list) and len(x) == 2
        slot = len(internal)
        internal.append(None)
        a = walk(x[0])
        b = walk(x[1])
        internal[slot] = (a, b)
        return a + b

    walk(t)
    return order, internal


def exact_crt(L_tree, R_tree):
    lorder, linternal = parse_tree(L_tree)
    rorder, rinternal = parse_tree(R_tree)
    n = len(lorder)
    assert n == 16 and sorted(lorder) == list(range(n)) and sorted(rorder) == list(range(n))
    pair_v = {}
    sizes = []
    for vi, (a, b) in enumerate(rinternal):
        sizes.append(len(a) * len(b))
        for p in a:
            for q in b:
                pair_v[(p, q)] = (vi, True)
                pair_v[(q, p)] = (vi, False)
    pos = {leaf: i for i, leaf in enumerate(lorder)}
    x = [0] * len(rinternal)
    groups, state, pv = [], [], []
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
        if ui > 0:
            groups.append(ids)
    groups.sort(key=len)
    total = sum(min(xv, s - xv) for xv, s in zip(x, sizes))
    best = total
    for step in range(1, 1 << len(groups)):
        g = groups[(step & -step).bit_length() - 1]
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
    return n, best


def main():
    n, crt = exact_crt(L, R)
    assert n == 16 and crt == 48, f"expected n=16, crt=48, got n={n}, crt={crt}"
    print(f"Verified size-{n} tanglegram: exact crossing number crt(T) = {crt} (beats 44)")
    print(json.dumps({"interval": [str(crt), str(crt)], "cell": f"n={n}"}))


if __name__ == "__main__":
    main()
