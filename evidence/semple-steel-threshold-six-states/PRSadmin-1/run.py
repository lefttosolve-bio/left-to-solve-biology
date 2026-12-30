#!/usr/bin/env python3
"""Exact certified verification of optimal 6-state defining sets for EVERY unlabeled
unrooted binary phylogenetic tree shape with 19 <= n <= 23 leaves.

Claim (printed as the final line): {"interval": ["23", "23"]}, i.e. every unrooted
binary tree on n leaves, 19 <= n <= 23, is defined by k = ceil((n-3)/5) six-state
characters, which is the Semple-Steel minimum for r = 6.

Method, in pure Python 3.12 stdlib exact integer/bitmask arithmetic (no floats):

 1. Exhaustive enumeration of unlabeled unrooted binary trees by Jordan's centroid
    decomposition (unique degree-3 centroid vertex with subtree sizes
    a <= b <= c <= floor((n-1)/2), or, for even n, a unique centroid edge splitting
    the tree into two rooted halves).  Every generated tree is validated as a binary
    tree (n leaves of degree 1, n-2 internal vertices of degree 3, connected,
    acyclic, n-3 internal edges) and the counts are asserted against OEIS A000672:
    a(17..21) = 5098, 11020, 23846, 52233, 114796 for n = 19..23 leaves.

 2. For each tree T, k = ceil((n-3)/5) characters with at most 6 states each.  The
    internal edges of T form a tree on the n-2 internal vertices; a proper
    k-edge-colouring of that tree whose classes are matchings of at most 5 edges
    gives characters: the state classes are the connected components of T minus one
    matching, hence pairwise vertex-disjoint subtrees, so each character is convex
    on T with at most 6 states.  Both properties (matching, <= 6 states, partition
    of the leaves) are re-verified from T for every character, and the colouring
    itself is found by the program (randomised greedy with bounded backtracking,
    deterministic given the tree index and the attempt number).

 3. C defines T, proved by an exact quartet-closure + cherry-peeling certificate.
    If chi(a) = chi(b) != chi(c) = chi(d) and chi is convex on a tree T', then T'
    displays the quartet ab|cd.  Two sound closure rules add the quartets that the
    characters do not give directly:
      R1: T' displays UV|WZ iff W and Z lie in the same component of T' minus the
          path P_UV, an equivalence relation on the remaining super-leaves; hence if
          the graph G[U,V] of known quartets UV|WZ is connected on all remaining
          super-leaves, then {U,V} is a cherry of T' and may be contracted.
      R2: on any five leaves, ab|cd and ac|de force the caterpillar ((a,b),c,(d,e)),
          hence ab|de, bc|de and ab|ce in every tree displaying them.
    R2 is applied only to the quartet UV|xy of the cherry {U,V} that is currently
    stuck (an O(n^3) specialisation of the rule, with (a,b) = (U,V) or (V,U)), which
    is what keeps the run inside the time limit.  Peeling the n-3 cherries of T down
    to the 3-leaf star proves that any T' on which every chi is convex equals T.

Attribution: the enumeration scheme and the quartet-closure/cherry-peeling
certificate follow the n <= 22 verification of PR #1451 (raidwaleed-1) on this
repository; this program recomputes the edge colourings itself, restricts the
dyadic rule to the stuck cherry, and extends the certified range to n = 23.
AI assistance is declared.
"""

import json
import time
from functools import lru_cache
from random import Random

EXPECTED_COUNTS = {19: 5098, 20: 11020, 21: 23846, 22: 52233, 23: 114796}
MAX_N = 23
MAX_ATTEMPTS = 6


# ---------------------------------------------------------------- tree shapes
@lru_cache(maxsize=None)
def gen_rooted(k):
    if k == 1:
        return (1,)
    res = []
    for a in range(1, k // 2 + 1):
        b = k - a
        ta = gen_rooted(a)
        tb = gen_rooted(b)
        if a < b:
            for x in ta:
                for y in tb:
                    res.append((x, y))
        else:
            for i in range(len(ta)):
                for j in range(i, len(ta)):
                    res.append((ta[i], ta[j]))
    return tuple(res)


def iter_unrooted_binary(n):
    """Yield every unlabeled unrooted binary tree on n leaves (centroid decomposition)."""
    def build(t, parent, adj, nl, ni):
        if t == 1:
            u = nl[0]
            nl[0] += 1
            adj[u].append(parent)
            adj[parent].append(u)
            return
        u = ni[0]
        ni[0] += 1
        adj[u].append(parent)
        adj[parent].append(u)
        build(t[0], u, adj, nl, ni)
        build(t[1], u, adj, nl, ni)

    def build_root(t, adj, nl, ni):
        if t == 1:
            u = nl[0]
            nl[0] += 1
            return u
        u = ni[0]
        ni[0] += 1
        build(t[0], u, adj, nl, ni)
        build(t[1], u, adj, nl, ni)
        return u

    for a in range(1, n):
        for b in range(a, n):
            c = n - a - b
            if c < b:
                break
            if c > (n - 1) // 2:
                continue
            ta, tb, tc = gen_rooted(a), gen_rooted(b), gen_rooted(c)
            if a == b == c:
                for i in range(len(ta)):
                    for j in range(i, len(ta)):
                        for k in range(j, len(ta)):
                            adj = [[] for _ in range(2 * n - 2)]
                            nl, ni = [0], [n + 1]
                            build(ta[i], n, adj, nl, ni)
                            build(ta[j], n, adj, nl, ni)
                            build(ta[k], n, adj, nl, ni)
                            yield adj
            elif a == b:
                for i in range(len(ta)):
                    for j in range(i, len(ta)):
                        for z in tc:
                            adj = [[] for _ in range(2 * n - 2)]
                            nl, ni = [0], [n + 1]
                            build(ta[i], n, adj, nl, ni)
                            build(ta[j], n, adj, nl, ni)
                            build(z, n, adj, nl, ni)
                            yield adj
            elif b == c:
                for x in ta:
                    for j in range(len(tb)):
                        for k in range(j, len(tb)):
                            adj = [[] for _ in range(2 * n - 2)]
                            nl, ni = [0], [n + 1]
                            build(x, n, adj, nl, ni)
                            build(tb[j], n, adj, nl, ni)
                            build(tb[k], n, adj, nl, ni)
                            yield adj
            else:
                for x in ta:
                    for y in tb:
                        for z in tc:
                            adj = [[] for _ in range(2 * n - 2)]
                            nl, ni = [0], [n + 1]
                            build(x, n, adj, nl, ni)
                            build(y, n, adj, nl, ni)
                            build(z, n, adj, nl, ni)
                            yield adj

    if n % 2 == 0:
        tm = gen_rooted(n // 2)
        for i in range(len(tm)):
            for j in range(i, len(tm)):
                adj = [[] for _ in range(2 * n - 2)]
                nl, ni = [0], [n]
                u1 = build_root(tm[i], adj, nl, ni)
                u2 = build_root(tm[j], adj, nl, ni)
                adj[u1].append(u2)
                adj[u2].append(u1)
                yield adj


def validate_binary_tree_and_edges(n, adj):
    """Check adj is a valid unrooted binary tree on n leaves; return the internal edges."""
    N = 2 * n - 2
    assert len(adj) == N
    for u in range(n):
        assert len(adj[u]) == 1
    for u in range(n, N):
        assert len(adj[u]) == 3
    vis = bytearray(N)
    vis[n] = 1
    st = [n]
    int_edges = []
    seen = 1
    while st:
        u = st.pop()
        for v in adj[u]:
            if not vis[v]:
                vis[v] = 1
                seen += 1
                if u >= n and v >= n:
                    int_edges.append((u, v))
                st.append(v)
    assert seen == N
    assert len(int_edges) == n - 3
    return int_edges


# ------------------------------------------------------------- edge colouring
def color_internal_edges(n, int_edges, k, cap, seed):
    """A proper k-edge-colouring of the internal-edge tree with class sizes <= cap.

    Internal edges form a tree (the internal vertices induce a subtree), so two
    edges are adjacent when they share an endpoint; a colour class is a matching.
    Randomised greedy with bounded backtracking; deterministic given seed.
    """
    m = len(int_edges)
    rng = Random(seed)
    # edge adjacency
    at_vertex = {}
    for idx, (u, v) in enumerate(int_edges):
        at_vertex.setdefault(u, []).append(idx)
        at_vertex.setdefault(v, []).append(idx)
    nbr = [set() for _ in range(m)]
    for lst in at_vertex.values():
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                nbr[lst[i]].add(lst[j])
                nbr[lst[j]].add(lst[i])
    order = list(range(m))
    rng.shuffle(order)
    col = [-1] * m
    size = [0] * k
    budget = [4000]

    def options(e):
        used = 0
        for f in nbr[e]:
            c = col[f]
            if c >= 0:
                used |= 1 << c
        out = [c for c in range(k) if not (used >> c) & 1 and size[c] < cap]
        rng.shuffle(out)
        out.sort(key=lambda c: size[c])
        return out

    def dfs(i):
        if i == m:
            return True
        if budget[0] <= 0:
            return False
        budget[0] -= 1
        e = order[i]
        for c in options(e):
            col[e] = c
            size[c] += 1
            if dfs(i + 1):
                return True
            size[c] -= 1
            col[e] = -1
        return False

    if not dfs(0):
        return None
    return col


def r2_targeted(n, adj_q, active, u, v):
    """Derive quartets uv|de from uv|cd and (uc|de or vc|de).  O(n^3) per call."""
    changed = False
    row_uv = adj_q[u*n+v] if u < v else adj_q[v*n+u]
    act = []
    tmp = active
    while tmp:
        lsb = tmp & -tmp; act.append(lsb.bit_length()-1); tmp ^= lsb
    act = [x for x in act if x != u and x != v]
    def row(a,b):
        return adj_q[a*n+b] if a < b else adj_q[b*n+a]
    r_uc = {c: row(u,c) for c in act}
    r_vc = {c: row(v,c) for c in act}
    for c in act:
        # cd pairs from uv|cd
        cds = row_uv[c] & active
        if not cds: continue
        t = cds
        while t:
            dlsb = t & -t; d = dlsb.bit_length()-1; t ^= dlsb
            if d == u or d == v: continue
            # need de with uc|de or vc|de
            for rr in (r_uc[c], r_vc[c]):
                des = rr[d] & active
                if not des: continue
                tt = des
                while tt:
                    elsb = tt & -tt; e = elsb.bit_length()-1; tt ^= elsb
                    if e in (u,v,d,c): continue
                    # add uv|de
                    if not (row_uv[d] >> e) & 1:
                        row_uv[d] |= 1 << e
                        row_uv[e] |= 1 << d
                        changed = True
    return changed

def r1_pair(n, adj_q, active, u, v):
    row = adj_q[u*n+v] if u < v else adj_q[v*n+u]
    other = active ^ (1 << u) ^ (1 << v)
    changed = False
    rem = other
    while rem:
        lsb = rem & -rem; comp = lsb; front = lsb
        while front:
            f = front & -front; x = f.bit_length()-1; front ^= f
            nw = row[x] & other & (~comp); comp |= nw; front |= nw
        rem &= ~comp
        if comp.bit_count() >= 2:
            tc = comp
            while tc:
                xlsb = tc & -tc; x = xlsb.bit_length()-1; tc ^= xlsb
                want = comp ^ xlsb
                if (row[x] & want) != want:
                    row[x] |= want; changed = True
    return changed

def connected(n, adj_q, active, u, v):
    row = adj_q[u*n+v] if u < v else adj_q[v*n+u]
    other = active ^ (1 << u) ^ (1 << v)
    start = other & -other
    vis = start; front = start
    while front:
        f = front & -front; x = f.bit_length()-1; front ^= f
        nw = row[x] & other & (~vis); vis |= nw; front |= nw
    return vis == other

def verify_targeted(n, adj, int_edges, col, k):
    N = 2*n-2; m = n-3
    cuts = [[] for _ in range(k)]
    for e_idx in range(m):
        cuts[col[e_idx]].append(int_edges[e_idx])
    adj_q = [[0]*n for _ in range(n*n)]
    for c in range(k):
        cut_list = cuts[c]
        assert len(cut_list) <= 5
        cut_set=set()
        for uu,vv in cut_list: cut_set.add((uu,vv)); cut_set.add((vv,uu))
        ends=[w for e in cut_list for w in e]
        assert len(ends)==len(set(ends))
        comp=[-1]*N; cid=0; class_masks=[]
        for s in range(N):
            if comp[s]!=-1: continue
            st=[s]; comp[s]=cid; lm=0
            while st:
                x=st.pop()
                if x<n: lm |= 1<<x
                for y in adj[x]:
                    if comp[y]==-1 and (x,y) not in cut_set:
                        comp[y]=cid; st.append(y)
            if lm: class_masks.append(lm)
            cid+=1
        assert len(class_masks)<=6
        big=[]
        for lm in class_masks:
            if lm.bit_count()>=2:
                lst=[]; tmp=lm
                while tmp:
                    l=tmp&-tmp; lst.append(l.bit_length()-1); tmp^=l
                big.append((lst,lm))
        nb=len(big)
        for i in range(nb):
            la_l, ma = big[i]; la=len(la_l)
            for j in range(nb):
                if i==j: continue
                lb_l, mb = big[j]
                for p in range(la):
                    a=la_l[p]; an=a*n
                    for q in range(p+1,la):
                        b=la_l[q]; row=adj_q[an+b]
                        for x in lb_l: row[x] |= (mb ^ (1<<x))
    cur_adj=[list(x) for x in adj]; rep=list(range(n))+[-1]*(n-2)
    active=(1<<n)-1; active_list=list(range(n))
    cherries=[w for w in range(n,N) if sum(1 for x in cur_adj[w] if rep[x]!=-1)==2]
    used_r2=False
    while len(active_list)>3:
        peeled=None
        for idx,w in enumerate(cherries):
            x1=x2=-1
            for x in cur_adj[w]:
                if rep[x]!=-1:
                    if x1==-1: x1=x
                    else: x2=x; break
            uu,vv=rep[x1],rep[x2]
            if connected(n,adj_q,active,uu,vv): peeled=(idx,w,x1,x2,uu,vv); break
        if peeled is None:
            # targeted closure for the first unpeelable cherry
            for idx,w in enumerate(cherries):
                x1=x2=-1
                for x in cur_adj[w]:
                    if rep[x]!=-1:
                        if x1==-1: x1=x
                        else: x2=x; break
                uu,vv=rep[x1],rep[x2]
                used_r2=True
                for _ in range(12):
                    ch=False
                    ch |= r1_pair(n,adj_q,active,uu,vv)
                    ch |= r2_targeted(n,adj_q,active,uu,vv)
                    if not ch: break
                if connected(n,adj_q,active,uu,vv):
                    peeled=(idx,w,x1,x2,uu,vv); break
            if peeled is None:
                return False, used_r2
        idx,w,x1,x2,uu,vv = peeled
        cherries.pop(idx)
        cur_adj[w].remove(x1); cur_adj[w].remove(x2)
        rep[x1]=-1; rep[x2]=-1; rep[w]=uu
        if len(cur_adj[w])==1:
            p=cur_adj[w][0]
            if rep[p]==-1 and sum(1 for x in cur_adj[p] if rep[x]!=-1)==2: cherries.append(p)
        active ^= (1<<vv); active_list.remove(vv)
        for x in active_list:
            if x==uu: continue
            r_ux = adj_q[uu*n+x] if uu<x else adj_q[x*n+uu]
            r_vx = adj_q[vv*n+x] if vv<x else adj_q[x*n+vv]
            for z in active_list:
                if z!=uu and z!=x: r_ux[z] |= (r_vx[z] & active)
        al=len(active_list); bu=1<<uu; nu=~bu
        for i in range(al):
            x=active_list[i]
            if x==uu: continue
            xn=x*n
            for j in range(i+1,al):
                y=active_list[j]
                if y==uu: continue
                row=adj_q[xn+y]; mv=row[vv]&active&nu
                if mv:
                    row[uu]|=mv; tmp=mv
                    while tmp:
                        l=tmp&-tmp; row[l.bit_length()-1]|=bu; tmp^=l
    return True, used_r2

def certify_tree(n, adj, int_edges, k, cap, tree_idx):
    """Find a colouring whose characters define T; return (ok, attempts, used_R2)."""
    for attempt in range(MAX_ATTEMPTS):
        col = color_internal_edges(n, int_edges, k, cap, (n, tree_idx, attempt))
        if col is None:
            continue
        ok, used_r2 = verify_targeted(n, adj, int_edges, col, k)
        if ok:
            return True, attempt + 1, used_r2
    return False, MAX_ATTEMPTS, False


def main():
    t_all = time.perf_counter()
    total = 0
    for n in range(19, MAX_N + 1):
        t0 = time.perf_counter()
        k = -(-(n - 3) // 5)          # ceil((n-3)/5)
        cap = 5
        assert k * cap >= n - 3
        count = r2_cnt = 0
        hist = {}
        for idx, adj in enumerate(iter_unrooted_binary(n)):
            int_edges = validate_binary_tree_and_edges(n, adj)
            ok, att, used_r2 = certify_tree(n, adj, int_edges, k, cap, idx)
            assert ok, f"no defining set found at n={n}, tree idx={idx}"
            hist[att] = hist.get(att, 0) + 1
            if used_r2:
                r2_cnt += 1
            count += 1
        assert count == EXPECTED_COUNTS[n], (n, count, EXPECTED_COUNTS[n])
        total += count
        print(f"n={n}: CERTIFIED all {count} unlabeled binary tree shapes with k={k} "
              f"six-state characters (r2_targeted_used={r2_cnt}, "
              f"attempts={sorted(hist.items())}) in {time.perf_counter()-t0:.2f}s",
              flush=True)
    print(f"ALL {total} binary tree shapes for 19 <= n <= {MAX_N} CERTIFIED in "
          f"{time.perf_counter()-t_all:.2f}s.")
    print(json.dumps({"interval": [str(MAX_N), str(MAX_N)]}))


if __name__ == "__main__":
    main()
