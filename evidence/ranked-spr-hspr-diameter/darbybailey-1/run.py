"""Exact HSPR diameter and RSPR distances of all HSPR-diametral pairs."""
from itertools import combinations
import json
import numpy as np


def graph(n):
    # Column v stores the parent rank of vertex v. Leaves come first,
    # then internal ranks 1 through n-2. Zero means still available.
    width = 2*n-2
    p = np.zeros((1, width), dtype=np.uint8)
    for r in range(1, n):
        active = np.where(p[:, :n+r-1] == 0)[1].reshape(len(p), n-r+1)
        pairs = list(combinations(range(n-r+1), 2))
        q = np.repeat(p, len(pairs), axis=0)
        for k, (i, j) in enumerate(pairs):
            rows = np.arange(k, len(q), len(pairs))
            q[rows, active[:, i]] = r
            q[rows, active[:, j]] = r
        p = q
    weights = 8 ** np.arange(width, dtype=np.int64)
    keys = p @ weights
    order = keys.argsort()
    keys, p = keys[order], p[order]
    assert (np.diff(keys) > 0).all()
    # Leaf labels may be permuted freely, while internal ranks are fixed.
    shapes = np.sort(p[:, :n], axis=1) @ weights[:n] + p[:, n:] @ weights[n:]
    _, roots, counts = np.unique(shapes, return_index=True, return_counts=True)
    adj = np.empty((len(p), (n-1)*(n-2)), dtype=np.int32)
    for start in range(0, len(p), 32768):
        block = slice(start, start+32768)
        b = p[block]
        col = 0
        for r in range(1, n-1):
            v = n+r-1
            children = np.where(b[:, :v] == r)[1].reshape(len(b), 2)
            targets = np.where(b[:, :v] > r)[1].reshape(len(b), n-r-1)
            pv = b[:, v].astype(np.int64)
            for x in children.T:
                # Prune x's sibling. Suppress v, then insert v above y.
                base = keys[block] + (pv-r)*weights[x]
                for y in targets.T:
                    py = b[np.arange(len(b)), y].astype(np.int64)
                    new = base + (py-pv)*weights[v] + (r-py)*weights[y]
                    ids = np.searchsorted(keys, new)
                    assert np.array_equal(keys[ids], new)
                    adj[block, col] = ids
                    col += 1
        assert col == adj.shape[1]
    swaps = np.empty((len(p), n-2), dtype=np.int32)
    for r in range(1,n-1):
        rows = np.flatnonzero(p[:,n+r-1] != r+1)
        if not len(rows):
            swaps[:,r-1] = np.arange(len(p))
            continue
        q = p[rows].copy()
        q[:,[n+r-1,n+r]] = q[:,[n+r,n+r-1]]
        q = np.where(q==r,r+1,np.where(q==r+1,r,q))
        new = q @ weights
        swaps[:,r-1] = np.arange(len(p))
        ids = np.searchsorted(keys,new)
        assert np.array_equal(keys[ids],new)
        swaps[rows,r-1] = ids
    return p,adj,swaps,roots,counts


def step(seen, adj, extra=None):
    out = seen.copy()
    for i in range(0,len(seen),32768):
        s = slice(i,i+32768)
        out[s] |= np.bitwise_or.reduce(seen[adj[s]],axis=1)
        if extra is not None:
            out[s] |= np.bitwise_or.reduce(seen[extra[s]],axis=1)
    return out


def solve(n):
    p,adj,swaps,roots,counts = graph(n)
    D = 3*(n-2)//2
    hist = [0]*(D+1)
    witness = {}
    for off in range(0,len(roots),64):
        group = roots[off:off+64]
        full = np.uint64((1 << len(group))-1)
        h = np.zeros(len(p),dtype=np.uint64)
        bits = np.left_shift(np.uint64(1),np.arange(len(group),dtype=np.uint64))
        h[group] = bits
        a = h
        for _ in range(D-1):
            h = step(h,adj)
        assert np.all(step(h,adj)==full)
        dest = np.flatnonzero(h!=full)
        far = h[dest]^full
        for d in range(1,D+1):
            a = step(a,adj,swaps)
            found = far & a[dest]
            far ^= found
            if found.any():
                j = int(np.argmax(found!=0))
                k = int(found[j]).bit_length()-1
                witness[d] = [p[group[k]].tolist(),p[dest[j]].tolist()]
                for k,bit in enumerate(bits):
                    hist[d] += int(counts[off+k])*int(np.count_nonzero(found & bit))
            if not far.any():
                break
        assert not far.any()
    assert (hist[D]>0 or n<8) and all(x%2==0 for x in hist)
    if n == 8:
        assert [x//2 for x in hist] == [0,0,0,37800,718200,4369680,16014600,28193760,13585320,2661120]
    print(n,len(p),len(roots),[x//2 for x in hist],witness,flush=True)
    return D


if __name__ == '__main__':
    for n in range(3,9):
        D = solve(n)
    print(json.dumps({'interval':[str(D),str(D)]}))
