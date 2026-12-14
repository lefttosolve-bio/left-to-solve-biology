"""Self-contained two-sided RNA certificate. No network or file writes.
Upper: original canonical system refined with whole-leaf exclusions and mask
propagation. Lower: source online policy, fixed original proposal mu=.3483,
then exact Bellman check at the new target. No precomputed H arrays required.
"""
from collections import deque
from fractions import Fraction
import json
import sys
import time

UPPER_NUM, UPPER_DEN = 50927, 125000
UPPER_STR = "0.407416"

COMPAT_MASK = (1 << 3, 1 << 2, (1 << 1) | (1 << 3), (1 << 0) | (1 << 2))


def _or_all(vals):
    out = 0
    for v in vals:
        out |= v
    return out


FORBID_FROM_SET = tuple(
    _or_all(COMPAT_MASK[c] for c in range(4) if (m >> c) & 1)
    for m in range(16)
)
PAIRS = ((0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2))
PAIR_ENDPOINTS = tuple((1 << i) | (1 << j) for i, j in PAIRS)
FORBID_EARLIER = tuple(
    sum(
        (1 << pa)
        for pa, (ia, ja) in enumerate(PAIRS)
        if ((COMPAT_MASK[ia] >> jb) & 1) and ((COMPAT_MASK[ja] >> ib) & 1)
    )
    for ib, jb in PAIRS
)


def build_maxspan_dag():
    start=(0,0,6)
    seen={start}; queue=deque([start]); adj={}
    while queue:
        state=queue.popleft()
        E,F,cp=state
        edges=[]
        for pa in range(6):
            if F>>pa&1:
                continue
            Fbase=F|(FORBID_EARLIER[cp] if cp<6 else 0)
            for kind in range(-1,16):
                if kind==0: # a leaf interior has at least three bases
                    continue
                E2=E|PAIR_ENDPOINTS[pa]|(kind if kind>=1 else 0)
                s1=(E2,Fbase,pa)
                s2=(E2,Fbase|FORBID_EARLIER[pa],6)
                edges.append((pa,kind,s1,s2))
                for nxt in (s1,s2):
                    if nxt not in seen:
                        seen.add(nxt);queue.append(nxt)
        adj[state]=edges
    indeg={s:0 for s in seen}
    for edges in adj.values():
        for _,_,a,b in edges:
            indeg[a]+=1;indeg[b]+=1
    queue=deque(s for s,d in indeg.items() if d==0)
    topo=[]
    while queue:
        s=queue.popleft();topo.append(s)
        for _,_,a,b in adj[s]:
            for target in (a,b):
                indeg[target]-=1
                if indeg[target]==0:queue.append(target)
    assert len(topo)==len(seen), 'propagated sibling graph is cyclic'
    idx={s:i for i,s in enumerate(topo)}
    return topo,[[(pa,kind,idx[a],idx[b]) for pa,kind,a,b in adj[s]] for s in topo]


def _cross_check_canonical_rules():
    """Verify rules M1, M2, P1+, E1, and Max-Span on 400 deterministic length-14 sequences."""
    compat_tbl = [[bool((COMPAT_MASK[a] >> b) & 1) for b in range(4)] for a in range(4)]

    def canonical_matching(seq):
        n = len(seq)
        # dp[i][j] = (best_key, pairs_tuple) on interval [i, j] inclusive
        dp = [[((0, 0, 0), ()) for _ in range(n)] for _ in range(n)]
        for length in range(5, n + 1):
            for i in range(n - length + 1):
                j = i + length - 1
                best = dp[i + 1][j]
                cand = dp[i][j - 1]
                if cand[0] < best[0]:
                    best = cand
                if compat_tbl[seq[i]][seq[j]]:
                    inner_k, inner_p = dp[i + 1][j - 1]
                    k = (inner_k[0] - 1, inner_k[1] + i + j, inner_k[2] - (j - i))
                    if k < best[0]:
                        best = (k, ((i, j),) + inner_p)
                for m in range(i, j):
                    lk, lp = dp[i][m]
                    rk, rp = dp[m + 1][j]
                    k = (lk[0] + rk[0], lk[1] + rk[1], lk[2] + rk[2])
                    if k < best[0]:
                        best = (k, lp + rp)
                dp[i][j] = best
        return sorted(dp[0][n - 1][1])

    def check_loop(seq, lo, hi, arcs, parent_open):
        # Extract top-level children in (lo, hi)
        children = []
        cur = lo
        for a, b in arcs:
            if lo <= a < b <= hi and a >= cur:
                children.append((a, b))
                cur = b + 1
        # Collect gaps G_0, G_1, ..., G_m
        gaps = []
        pos = lo
        for a, b in children:
            gaps.append(list(range(pos, a)))
            pos = b + 1
        gaps.append(list(range(pos, hi + 1)))
        # M1: intra-gap no compatible pair at dist >= 4
        for g in gaps:
            for idx1 in range(len(g)):
                for idx2 in range(idx1 + 4, len(g)):
                    if compat_tbl[seq[g[idx1]]][seq[g[idx2]]]:
                        raise AssertionError("M1 violated")
        # M2: cross-gap no compatible pair between distinct sibling gaps
        for gi in range(len(gaps)):
            for gj in range(gi + 1, len(gaps)):
                for u in gaps[gi]:
                    for v in gaps[gj]:
                        if compat_tbl[seq[u]][seq[v]]:
                            raise AssertionError("M2 violated")
        # P1+: parent opener cannot pair with any base in G_1..G_m
        if parent_open is not None and children:
            po = seq[parent_open]
            for g in gaps[1:]:
                for u in g:
                    if compat_tbl[po][seq[u]]:
                        raise AssertionError("P1+ violated")
        # E1: unpaired base left of sibling (a,b) cannot pair with b, or any endpoint right of (a,b), or leaf a+1..a+3 at dist>=4
        for ci, (a, b) in enumerate(children):
            for u in gaps[ci]:
                if compat_tbl[seq[u]][seq[b]]:
                    raise AssertionError("E1 (own closer) violated")
                if a - u >= 4 and compat_tbl[seq[u]][seq[a]]:
                    raise AssertionError("E1 (own opener dist>=4) violated")
                for a2, b2 in children[ci + 1 :]:
                    if compat_tbl[seq[u]][seq[a2]] or compat_tbl[seq[u]][seq[b2]]:
                        raise AssertionError("E1 (right sibling endpoint) violated")
                    if not any(a2 < x < y < b2 for x, y in arcs):
                        for v in range(a2+1,b2):
                            assert v-u>=4
                            if compat_tbl[seq[u]][seq[v]]:
                                raise AssertionError("E1 (right sibling leaf interior) violated")
                is_leaf = not any(a < x < y < b for x, y in arcs)
                if is_leaf:
                    for off in range(1, b-a):
                        if (a + off) - u >= 4 and compat_tbl[seq[u]][seq[a + off]]:
                            raise AssertionError("E1 (leaf interior) violated")
        # Max-Span: sibling pair (a1, b1) left of (a2, b2) with a2 - b1 >= 4 cannot have both (a1, b2) and (b1, a2) compatible
        for c1 in range(len(children)):
            a1, b1 = children[c1]
            for c2 in range(c1 + 1, len(children)):
                a2, b2 = children[c2]
                if a2 - b1 >= 4 and compat_tbl[seq[a1]][seq[b2]] and compat_tbl[seq[b1]][seq[a2]]:
                    raise AssertionError("Max-Span violated")
        for a, b in children:
            sub_arcs = [(x, y) for x, y in arcs if a < x < y < b]
            check_loop(seq, a + 1, b - 1, sub_arcs, a)

    state = 20261211
    for _ in range(400):
        seq = []
        for _ in range(14):
            state = (state * 1103515245 + 12345) & 0x7FFFFFFF
            seq.append((state >> 16) & 3)
        arcs = canonical_matching(seq)
        check_loop(seq, 0, 13, arcs, None)


def solve_tail_dp_exact(allowed_tail_mask, w):
    Z = Fraction(0)
    ONE = Fraction(1)
    T = [[[[None] * 5 for _ in range(5)] for _ in range(5)] for _ in range(16)]
    masks_by_pop = sorted(range(16), key=lambda m: -bin(m).count("1"))
    for om in masks_by_pop:
        avail = allowed_tail_mask & (~FORBID_FROM_SET[om] & 15)
        in_letters = [d for d in range(4) if (avail >> d) & 1 and ((om >> d) & 1)]
        out_letters = [d for d in range(4) if (avail >> d) & 1 and not ((om >> d) & 1)]
        L_in = sum((w[d] for d in in_letters), Z)
        if L_in >= ONE:
            raise ValueError(f"divergent intra-gap loop L_in={L_in}")
        inv_loop = ONE / (ONE - L_in)

        def norm(u):
            return 4 if (u == 4 or ((om >> u) & 1)) else u

        for x in range(4):
            if (om >> x) & 1:
                continue
            om2 = om | (1 << x)
            for y in range(5):
                if y < 4 and ((om >> y) & 1):
                    continue
                for z in range(5):
                    if z < 4 and ((om >> z) & 1):
                        continue
                    vec = [Z] * 16
                    tot = om | (1 << x) | (0 if y == 4 else (1 << y)) | (0 if z == 4 else (1 << z))
                    vec[tot] = ONE
                    ny = 4 if (y == 4 or ((om2 >> y) & 1)) else y
                    nz = 4 if (z == 4 or ((om2 >> z) & 1)) else z
                    for d in range(4):
                        if (avail >> d) & 1:
                            wd = w[d]
                            sub = T[om2][ny][nz][4 if ((om2 >> d) & 1) else d]
                            for m in range(16):
                                if sub[m]:
                                    vec[m] += wd * sub[m]
                    T[om][x][y][z] = vec

        for y in range(4):
            if (om >> y) & 1:
                continue
            for z in range(5):
                if z < 4 and ((om >> z) & 1):
                    continue
                vec = [Z] * 16
                tot = om | (1 << y) | (0 if z == 4 else (1 << z))
                vec[tot] = ONE
                for d in range(4):
                    if (avail >> d) & 1:
                        wd = w[d]
                        sub = T[om][y][z][norm(d)]
                        for m in range(16):
                            if sub[m]:
                                vec[m] += wd * sub[m]
                T[om][4][y][z] = vec

        for z in range(4):
            if (om >> z) & 1:
                continue
            vec = [Z] * 16
            tot = om | (1 << z)
            vec[tot] = ONE
            for d in range(4):
                if (avail >> d) & 1:
                    wd = w[d]
                    sub = T[om][4][z][norm(d)]
                    for m in range(16):
                        if sub[m]:
                            vec[m] += wd * sub[m]
            T[om][4][4][z] = vec

        vec = [Z] * 16
        vec[om] = ONE
        for d in out_letters:
            wd = w[d]
            sub = T[om][4][4][d]
            for m in range(16):
                if sub[m]:
                    vec[m] += wd * sub[m]
        T[om][4][4][4] = [v * inv_loop for v in vec]
    return T



def log_enclosure(x, terms=64):
    """Exact rational bounds on ln(x), x>0, via range reduction and atanh.
    For v in [1,2], y=(v-1)/(v+1) in [0,1/3], and
      ln(v)=2 sum_{j>=0} y^(2j+1)/(2j+1).
    Tail after N terms is between zero and
      2 y^(2N+1)/((2N+1)*(1-y*y)).
    """
    assert isinstance(x, Fraction) and x > 0
    v=x
    k=0
    while v < 1:
        v*=2; k-=1
    while v > 2:
        v/=2; k+=1
    def series(v):
        y=(v-1)/(v+1)
        yy=y*y
        power=y
        lo=Fraction(0)
        for j in range(terms):
            lo+=2*power/(2*j+1)
            power*=yy
        hi=lo+2*power/((2*terms+1)*(1-yy))
        return lo,hi
    a,b=series(v)
    l2,u2=series(Fraction(2))
    return (a+k*l2,b+k*u2) if k>=0 else (a+k*u2,b+k*l2)


def verify_upper_bound():
    t0 = time.monotonic()
    _cross_check_canonical_rules()
    r = Fraction(2990707, 1000000)
    z = Fraction(9083753, 100000000)
    t = Fraction(9398119, 100000)
    x_ac = Fraction(9817348, 100000000)
    x_gu = Fraction(9062866, 100000000)
    q = Fraction(UPPER_NUM, UPPER_DEN)

    Z = Fraction(0)
    ONE = Fraction(1)
    assert r > ONE and t > ONE and x_ac > Z and x_gu > Z
    w = (z * r / 4, z * r / 4, z / 4, z / 4)
    assert sum(w, Z) < ONE

    topo, edges_idx = build_maxspan_dag()
    nDAG = len(topo)
    T_cache = {}
    gd_cache = {}

    def gap_split(m1, m2, m3, mt):
        key = (m1, m2, m3, mt)
        if key in gd_cache:
            return gd_cache[key]
        if mt not in T_cache:
            T_cache[mt] = solve_tail_dp_exact(mt, w)
        T = T_cache[mt]
        vs = [Z] * 16
        vl = [Z] * 16
        vs[0] = ONE
        for a in range(4):
            if not ((m1 >> a) & 1):
                continue
            wa = w[a]
            vs[1 << a] += wa
            for b in range(4):
                if not ((m2 >> b) & 1):
                    continue
                wab = wa * w[b]
                vs[(1 << a) | (1 << b)] += wab
                for c in range(4):
                    if not ((m3 >> c) & 1):
                        continue
                    wabc = wab * w[c]
                    sub = T[0][a][b][c]
                    for m in range(16):
                        if sub[m]:
                            vl[m] += wabc * sub[m]
        gd_cache[key] = (vs, vl)
        return (vs, vl)

    leaf_int = []
    for i in range(4):
        mt = 15 & ~COMPAT_MASK[i]
        if mt not in T_cache:
            T_cache[mt] = solve_tail_dp_exact(mt, w)
        T = T_cache[mt]
        d = {}
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    # Cumulative mass: tail letters all belong to S. The first
                    # three fixed letters are not constrained to belong to S.
                    cumulative = []
                    for S in range(16):
                        allowed = mt & S
                        if allowed not in T_cache:
                            T_cache[allowed] = solve_tail_dp_exact(allowed, w)
                        cumulative.append(w[a] * w[b] * w[c] * sum(T_cache[allowed][0][a][b][c], Z))
                    # Boolean-lattice Mobius inversion gives exact tail-mask mass.
                    exact = cumulative[:]
                    for bit in range(4):
                        for S in range(16):
                            if S & (1 << bit):
                                exact[S] -= exact[S ^ (1 << bit)]
                    assert all(v >= 0 for v in exact)
                    assert sum(exact, Z) == cumulative[15]
                    d[(a, b, c)] = exact
        leaf_int.append(d)

    closing_dist = []
    for p in (0, 2):
        m = 15 & ~COMPAT_MASK[p]
        vs, vl = gap_split(m, m, m, m)
        closing_dist.append([vs[k] + vl[k] for k in range(16)])
    ext_vs, ext_vl = gap_split(15, 15, 15, 15)
    ext_closing = [ext_vs[k] + ext_vl[k] for k in range(16)]

    X=(x_ac,x_ac,x_gu,x_gu)
    kinds=(-1,)+tuple(range(1,16))
    comb_s=[[None]*4 for _ in range(16)]
    comb_l=[[None]*4 for _ in range(16)]
    comb_tot=[[None]*4 for _ in range(16)]
    for bf in range(16):
        m1=15&~bf
        for i in range(4):
            mt=15&~(bf|COMPAT_MASK[i])
            ns,nl=gap_split(m1,m1,m1,mt)
            cs={kind:[Z]*16 for kind in kinds}
            cl={kind:[Z]*16 for kind in kinds}
            cs[-1]=[X[i]*v for v in ns]
            cl[-1]=[X[i]*v for v in nl]
            for a in range(4):
                fa=COMPAT_MASK[a]
                for b in range(4):
                    fb=COMPAT_MASK[b]
                    for c in range(4):
                        fc=COMPAT_MASK[c]
                        for tail_mask,lv in enumerate(leaf_int[i][(a,b,c)]):
                            if not lv:continue
                            leaf_mask=tail_mask|(1<<a)|(1<<b)|(1<<c)
                            ft=FORBID_FROM_SET[tail_mask]
                            ls,ll=gap_split(15&~(bf|fc|ft),15&~(bf|fb|fc|ft),
                                15&~(bf|fa|fb|fc|ft),15&~(bf|COMPAT_MASK[i]|fa|fb|fc|ft))
                            for mask in range(16):
                                if ls[mask]:cs[leaf_mask][mask]+=lv*ls[mask]
                                if ll[mask]:cl[leaf_mask][mask]+=lv*ll[mask]
            comb_s[bf][i]=cs
            comb_l[bf][i]=cl
            comb_tot[bf][i]={kind:sum(cs[kind],Z)+sum(cl[kind],Z) for kind in kinds}

    F_out = []
    for idx_p, p in enumerate((0, 2)):
        fp = COMPAT_MASK[p]
        mass = [[Z] * 16 for _ in range(nDAG)]
        mass[0] = list(closing_dist[idx_p])
        tot = Z
        for k in range(nDAG):
            mv = mass[k]
            nz = [D for D in range(16) if mv[D]]
            if not nz:
                continue
            fe = FORBID_FROM_SET[topo[k][0]]
            for pa, kind, k1, k2 in edges_idx[k]:
                i, j = PAIRS[pa]
                wij = t * w[i] * w[j]
                base_ej = fe | COMPAT_MASK[j]
                mk1 = mass[k1]
                mk2 = mass[k2]
                for D in nz:
                    mD = mv[D] * wij
                    bf0 = base_ej | FORBID_FROM_SET[D]
                    tot += mD * comb_tot[bf0][i][kind]
                    bfp = bf0 | fp
                    cs = comb_s[bfp][i][kind]
                    cl = comb_l[bfp][i][kind]
                    for dg in range(16):
                        if cs[dg]:
                            mk1[D | dg] += mD * cs[dg]
                        if cl[dg]:
                            mk2[D | dg] += mD * cl[dg]
        F_out.append(tot)

    # Also explicitly certify finite exterior generating function S_ext (fp = 0)
    ext_mass = [[Z] * 16 for _ in range(nDAG)]
    ext_mass[0] = ext_closing
    S_ext = sum(ext_closing, Z)
    for k in range(nDAG):
        mv = ext_mass[k]
        nz = [D for D in range(16) if mv[D]]
        if not nz:
            continue
        fe = FORBID_FROM_SET[topo[k][0]]
        for pa, kind, k1, k2 in edges_idx[k]:
            i, j = PAIRS[pa]
            wij = t * w[i] * w[j]
            base_ej = fe | COMPAT_MASK[j]
            mk1 = ext_mass[k1]
            mk2 = ext_mass[k2]
            for D in nz:
                mD = mv[D] * wij
                bf0 = base_ej | FORBID_FROM_SET[D]
                S_ext += mD * comb_tot[bf0][i][kind]
                cs = comb_s[bf0][i][kind]
                cl = comb_l[bf0][i][kind]
                for dg in range(16):
                    if cs[dg]:
                        mk1[D | dg] += mD * cs[dg]
                    if cl[dg]:
                        mk2[D | dg] += mD * cl[dg]

    assert Z < F_out[0] < x_ac, f"F_ac={float(F_out[0])} not < x_ac={float(x_ac)}"
    assert Z < F_out[1] < x_gu, f"F_gu={float(F_out[1])} not < x_gu={float(x_gu)}"
    assert S_ext > Z
    lt, _ = log_enclosure(t)
    lz, _ = log_enclosure(z)
    lr, _ = log_enclosure(r)
    chernoff_log_lower = q * lt + lz + lr / 2
    assert chernoff_log_lower > 0, "exact Chernoff logarithm lower bound fails"
    certificate = {
        "upper": str(q), "parameters": {"r": str(r), "z": str(z), "t": str(t),
            "x_ac": str(x_ac), "x_gu": str(x_gu)},
        "states": nDAG, "F_ac": str(F_out[0]), "F_gu": str(F_out[1]),
        "slack_ac": str(x_ac - F_out[0]), "slack_gu": str(x_gu - F_out[1]),
        "exterior_finite": True, "exterior_value": str(S_ext),
        "chernoff_log_lower": str(chernoff_log_lower),
        "source": "https://github.com/lefttosolve-bio/left-to-solve-biology/pull/243",
        "source_commit": "73d1adea2d6cc62447efd40669d3ec25a7cbacbc", "method_changes": "whole-leaf E1 exclusion and propagation to all earlier sibling gaps; tail-mask Mobius inversion; exact log series"
    }
    print('Exact minimum relative supersolution slack:', float(min((x_ac-F_out[0])/x_ac,(x_gu-F_out[1])/x_gu)))
    print('Exact Chernoff logarithm lower bound:', float(chernoff_log_lower))
    print(
        f"[UPPER] Exact Fraction certificate PASSED in {time.monotonic()-t0:.2f}s "
        f"(DAG={nDAG} states, F_ac={float(F_out[0]):.12g}<{float(x_ac):.12g}, "
        f"F_gu={float(F_out[1]):.12g}<{float(x_gu):.12g}, S_ext={float(S_ext):.3f}, "
        f"beta <= {UPPER_NUM}/{UPPER_DEN} = {UPPER_STR})",
        file=sys.stderr,
        flush=True,
    )



# Lower-bound verifier derived from dr-jun PR243, commit
# 73d1adea2d6cc62447efd40669d3ec25a7cbacbc. Online policy and Bellman operator
# are unchanged. Potentials are proposed at ORIGINAL mu=0.3483, then checked
# at the strictly larger exact target 348307/1000000.
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import gc
import json
import sys
import time
from fractions import Fraction
import numpy as np

LOWER_NUM,LOWER_DEN=348307,1000000
LOWER=Fraction(LOWER_NUM,LOWER_DEN)
PROPOSAL_MU=0.3483  # FIXED at the old source value, independent of LOWER
SCALE=100_000_000
assert SCALE%LOWER_DEN==0
M_MU=(SCALE//LOWER_DEN)*LOWER_NUM
PAIR=np.zeros((4,4),dtype=np.bool_)
for _a,_b in ((0,3),(3,0),(1,2),(2,1),(2,3),(3,2)):
    PAIR[_a,_b]=True

def compute_nussinov(max_k):
    nuss = {k: np.zeros(4**k, dtype=np.int8) for k in range(5)}
    for k in range(5, max_k + 1):
        codes = np.arange(4**k, dtype=np.int32)
        b0 = codes & 3
        bk = (codes >> (2 * (k - 1))) & 3
        best = nuss[k - 1][codes >> 2].copy()
        np.maximum(best, nuss[k - 1][codes & ((1 << (2 * (k - 1))) - 1)], out=best)
        inner = (codes >> 2) & ((1 << (2 * (k - 2))) - 1)
        p = np.where(PAIR[b0, bk], 1 + nuss[k - 2][inner], 0).astype(np.int8)
        np.maximum(best, p, out=best)
        for m in range(5, k - 4):
            left = codes & ((1 << (2 * m)) - 1)
            right = codes >> (2 * m)
            np.maximum(best, nuss[m][left] + nuss[k - m][right], out=best)
        nuss[k] = best
    return nuss


def _cross_check_nussinov(nuss):
    """Independently cross-check vectorized Nussinov table for k=7 on 200 strings."""
    for code in range(0, 4**7, 83):
        seq = [(code >> (2 * j)) & 3 for j in range(7)]
        dp = [[0] * 7 for _ in range(7)]
        for ln in range(5, 8):
            for i in range(8 - ln):
                j = i + ln - 1
                best = max(dp[i + 1][j], dp[i][j - 1])
                if PAIR[seq[i], seq[j]]:
                    best = max(best, 1 + dp[i + 1][j - 1])
                for m in range(i, j):
                    best = max(best, dp[i][m] + dp[m + 1][j])
                dp[i][j] = best
        if dp[0][6] != int(nuss[7][code]):
            raise AssertionError(f"Nussinov mismatch at code={code}")


def flip_mask(k):
    return (4**k - 1) // 3


def expand_half(H_half, a, b):
    Sa, Sb = 4**a, 4**b
    full = np.empty((Sa, Sb), dtype=H_half.dtype)
    full[0::2, :] = H_half
    odd_L = np.arange(1, Sa, 2, dtype=np.int32)
    src_row = (odd_L ^ flip_mask(a)) >> 1
    src_col = np.arange(Sb, dtype=np.int32) ^ flip_mask(b)
    full[1::2, :] = H_half[src_row][:, src_col]
    return full


def compute_J_float(nuss, h_min, h_max, mu, K_max):
    J = {}
    V = nuss[K_max].astype(np.float32) - np.float32(mu * K_max)
    if K_max <= h_max:
        J[K_max] = V
    for k in range(K_max - 1, h_min - 1, -1):
        cont = V.reshape(4, 4**k).mean(axis=0)
        if k >= 5:
            V = np.maximum(nuss[k].astype(np.float32) - np.float32(mu * k), cont)
        else:
            V = cont
        if k <= h_max:
            J[k] = V
    return J


def build_gap_tables_float(U, mu, max_W=12):
    y4 = np.arange(256, dtype=np.int32)
    yb4 = [(y4 >> (2 * j)) & 3 for j in range(4)]
    y3 = np.arange(64, dtype=np.int32)
    yb3 = [(y3 >> (2 * j)) & 3 for j in range(3)]

    U_gap1 = {}
    for b in range(3, max_W - 4):
        if (5, b) in U:
            g1 = np.empty((4, 4**b), dtype=np.float32)
            U5, U3, U2, U1, U0 = U[(5, b)], U[(3, b)], U[(2, b)], U[(1, b)], U[(0, b)][0]
            for x0 in range(4):
                opt = U5[x0 + 4 * y4, :].copy()
                for j, Urem in ((0, U3), (1, U2), (2, U1)):
                    mj = PAIR[x0, yb4[j]]
                    opt[mj] = np.maximum(opt[mj], np.float32(1 - (j + 2) * mu) + Urem[y4[mj] >> (2 * (j + 1)), :])
                m3 = PAIR[x0, yb4[3]]
                opt[m3] = np.maximum(opt[m3], np.float32(1 - 5 * mu) + U0[None, :])
                g1[x0] = opt.mean(axis=0)
            U_gap1[b] = g1
    b_top1 = max_W - 4
    if (4, b_top1) in U:
        g1 = np.empty((4, 4**b_top1), dtype=np.float32)
        U4, U2, U1, U0 = U[(4, b_top1)], U[(2, b_top1)], U[(1, b_top1)], U[(0, b_top1)][0]
        for x0 in range(4):
            opt = U4[x0 + 4 * y3, :].copy()
            for j, Urem in ((0, U2), (1, U1)):
                mj = PAIR[x0, yb3[j]]
                opt[mj] = np.maximum(opt[mj], np.float32(1 - (j + 2) * mu) + Urem[y3[mj] >> (2 * (j + 1)), :])
            m2 = PAIR[x0, yb3[2]]
            opt[m2] = np.maximum(opt[m2], np.float32(1 - 4 * mu) + U0[None, :])
            g1[x0] = opt.mean(axis=0)
        U_gap1[b_top1] = g1

    U_gap2 = {}
    for b in range(3, max_W - 5):
        if (6, b) in U:
            g2 = np.empty((16, 4**b), dtype=np.float32)
            U6, U4, U3, U2, U1, U0 = U[(6, b)], U[(4, b)], U[(3, b)], U[(2, b)], U[(1, b)], U[(0, b)][0]
            for x01 in range(16):
                x0, x1 = x01 & 3, (x01 >> 2) & 3
                opt = U6[x01 + 16 * y4, :].copy()
                for j, Urem in ((0, U3), (1, U2), (2, U1)):
                    mj = PAIR[x0, yb4[j]]
                    opt[mj] = np.maximum(opt[mj], np.float32(1 - (j + 3) * mu) + Urem[y4[mj] >> (2 * (j + 1)), :])
                m3 = PAIR[x0, yb4[3]]
                opt[m3] = np.maximum(opt[m3], np.float32(1 - 6 * mu) + U0[None, :])
                for j, Urem in ((0, U4), (1, U3), (2, U2), (3, U1)):
                    mj = PAIR[x1, yb4[j]]
                    opt[mj] = np.maximum(opt[mj], np.float32(1 - (j + 2) * mu) + Urem[x0 + 4 * (y4[mj] >> (2 * (j + 1))), :])
                for j in range(3):
                    mj = PAIR[x1, yb4[j]]
                    for k in range(j + 1, 4):
                        mjk = mj & PAIR[x0, yb4[k]]
                        if k < 3:
                            opt[mjk] = np.maximum(opt[mjk], np.float32(2 - (k + 3) * mu) + (U3, U2, U1)[k][y4[mjk] >> (2 * (k + 1)), :])
                        else:
                            opt[mjk] = np.maximum(opt[mjk], np.float32(2 - 6 * mu) + U0[None, :])
                g2[x01] = opt.mean(axis=0)
            U_gap2[b] = g2
    b_top2 = max_W - 5
    if (5, b_top2) in U:
        g2 = np.empty((16, 4**b_top2), dtype=np.float32)
        U5, U3, U2, U1, U0 = U[(5, b_top2)], U[(3, b_top2)], U[(2, b_top2)], U[(1, b_top2)], U[(0, b_top2)][0]
        for x01 in range(16):
            x0, x1 = x01 & 3, (x01 >> 2) & 3
            opt = U5[x01 + 16 * y3, :].copy()
            for j, Urem in ((0, U2), (1, U1)):
                mj = PAIR[x0, yb3[j]]
                opt[mj] = np.maximum(opt[mj], np.float32(1 - (j + 3) * mu) + Urem[y3[mj] >> (2 * (j + 1)), :])
            m2 = PAIR[x0, yb3[2]]
            opt[m2] = np.maximum(opt[m2], np.float32(1 - 5 * mu) + U0[None, :])
            for j, Urem in ((0, U3), (1, U2), (2, U1)):
                mj = PAIR[x1, yb3[j]]
                opt[mj] = np.maximum(opt[mj], np.float32(1 - (j + 2) * mu) + Urem[x0 + 4 * (y3[mj] >> (2 * (j + 1))), :])
            for j in range(2):
                mj = PAIR[x1, yb3[j]]
                for k in range(j + 1, 3):
                    mjk = mj & PAIR[x0, yb3[k]]
                    if k < 2:
                        opt[mjk] = np.maximum(opt[mjk], np.float32(2 - (k + 3) * mu) + U1[y3[mjk] >> (2 * (k + 1)), :])
                    else:
                        opt[mjk] = np.maximum(opt[mjk], np.float32(2 - 5 * mu) + U0[None, :])
            g2[x01] = opt.mean(axis=0)
        U_gap2[b_top2] = g2

    return U_gap1, U_gap2


def warm_start_w10(nuss, mu, n_iter=35):
    """Fast W=10 solver WITH 1-step lookahead and gap1/gap2 to give an accurate W=12 warm start in ~7s."""
    S = [4**k for k in range(9)]
    fmu = np.float32(mu)
    J = compute_J_float(nuss, 4, 8, mu, 12)
    J6_5 = J[6].reshape(4, S[5]).T
    J7_6 = J[7].reshape(4, S[6]).T
    J8_7 = J[8].reshape(4, S[7]).T
    c5 = np.arange(S[5], dtype=np.int32); b0_5 = c5 & 3; b01_5 = c5 & 15; sh1_5 = c5 >> 2; sh2_5 = c5 >> 4; hp5_5 = PAIR[b0_5, (c5 >> 8) & 3]
    c6 = np.arange(S[6], dtype=np.int32); b0_6 = c6 & 3; b01_6 = c6 & 15; sh1_6 = c6 >> 2; sh2_6 = c6 >> 4; b5_6 = (c6 >> 10) & 3; hp5_6 = PAIR[b0_6, (c6 >> 8) & 3]
    c7 = np.arange(S[7], dtype=np.int32); b0_7 = c7 & 3; b01_7 = c7 & 15; sh1_7 = c7 >> 2; sh2_7 = c7 >> 4; b56_7 = (c7 >> 10) & 15; b6_7 = (c7 >> 12) & 3; hp5_7 = PAIR[b0_7, (c7 >> 8) & 3]
    c4 = np.arange(S[4], dtype=np.int32); b0_4 = c4 & 3; sh1_4 = c4 >> 2
    c3 = np.arange(S[3], dtype=np.int32); b0_3 = c3 & 3; sh1_3 = c3 >> 2
    cp55 = PAIR[b0_5[:, None], b0_5[None, :]]
    cp64 = PAIR[b0_6[:, None], b0_4[None, :]]
    cp73 = PAIR[b0_7[:, None], b0_3[None, :]]
    n5_5 = nuss[5][c5].astype(np.float32)
    n6_6 = nuss[6][c6].astype(np.float32)
    n6_7 = nuss[6][c7 & (S[6] - 1)].astype(np.float32)
    n7_7 = nuss[7][c7].astype(np.float32)

    H55 = np.zeros((S[5], S[5]), dtype=np.float32)
    H64 = np.zeros((S[6], S[4]), dtype=np.float32)
    H73 = np.zeros((S[7], S[3]), dtype=np.float32)

    for _ in range(n_iter):
        U = {(5, 5): H55, (6, 4): H64, (4, 6): H64.T, (7, 3): H73, (3, 7): H73.T}
        for m in range(9, -1, -1):
            for a in range(max(0, m - 7, (m + 1) // 2), min(m, 7) + 1):
                b = m - a
                best = None
                if (a + 1, b) in U:
                    best = U[(a + 1, b)].reshape(4, S[a], S[b]).mean(axis=0)
                if (a, b + 1) in U:
                    cand = U[(a, b + 1)].reshape(S[a], 4, S[b]).mean(axis=1)
                    best = cand if best is None else np.maximum(best, cand)
                if best is not None:
                    U[(a, b)] = best
                    if a != b:
                        U[(b, a)] = best.T
        Ug1, Ug2 = build_gap_tables_float(U, mu, max_W=10)

        T55_L = U[(4, 5)][sh1_5, :] - fmu
        T55_L = np.where(cp55, np.maximum(T55_L, np.float32(1 - 2 * mu) + U[(4, 4)][sh1_5][:, sh1_5]), T55_L)
        np.maximum(T55_L, J[4][sh1_5][:, None] + Ug1[5][b0_5, :], out=T55_L)
        acc = np.zeros((S[5], S[5]), dtype=np.float32)
        U54_shR = U[(5, 4)][:, sh1_5]
        for x in range(4):
            nx = sh1_5 + x * S[4]; nx2 = sh2_5 + x * S[3]
            bx = H55[nx, :] - fmu
            bx = np.where(cp55, np.maximum(bx, np.float32(1 - 2 * mu) + U54_shR[nx, :]), bx)
            np.maximum(bx, (n5_5 - np.float32(5 * mu))[:, None] + U[(1, 5)][x, :][None, :], out=bx)
            np.maximum(bx, J6_5[:, x][:, None] + U[(0, 5)][0][None, :], out=bx)
            np.maximum(bx, J[5][nx][:, None] + Ug1[5][b0_5, :], out=bx)
            np.maximum(bx, J[4][nx2][:, None] + Ug2[5][b01_5, :], out=bx)
            acc += bx
        np.maximum(T55_L, acc * np.float32(0.25), out=T55_L)
        T55 = np.maximum(T55_L, T55_L.T)

        T64 = np.maximum(U[(5, 4)][sh1_6, :] - fmu, U[(6, 3)][:, sh1_4] - fmu)
        T64 = np.where(cp64, np.maximum(T64, np.float32(1 - 2 * mu) + U[(5, 3)][sh1_6][:, sh1_4]), T64)
        np.maximum(T64, J[5][sh1_6][:, None] + Ug1[4][b0_6, :], out=T64)
        np.maximum(T64, J[4][sh2_6][:, None] + Ug2[4][b01_6, :], out=T64)
        acc = np.zeros((S[6], S[4]), dtype=np.float32)
        U63_shR = U[(6, 3)][:, sh1_4]
        for x in range(4):
            nx = sh1_6 + x * S[5]; nx2 = sh2_6 + x * S[4]
            bx = H64[nx, :] - fmu
            bx = np.where(cp64, np.maximum(bx, np.float32(1 - 2 * mu) + U63_shR[nx, :]), bx)
            c5v = np.float32(1 - 5 * mu) + U[(2, 4)][b5_6 + 4 * x, :]
            bx[hp5_6] = np.maximum(bx[hp5_6], c5v[hp5_6])
            np.maximum(bx, (n6_6 - np.float32(6 * mu))[:, None] + U[(1, 4)][x, :][None, :], out=bx)
            np.maximum(bx, J7_6[:, x][:, None] + U[(0, 4)][0][None, :], out=bx)
            np.maximum(bx, J[6][nx][:, None] + Ug1[4][b0_6, :], out=bx)
            np.maximum(bx, J[5][nx2][:, None] + Ug2[4][b01_6, :], out=bx)
            acc += bx
        np.maximum(T64, acc * np.float32(0.25), out=T64)
        acc.fill(0)
        U54_shL = U[(5, 4)][sh1_6, :]
        Ug1_6T = Ug1[6].T
        for y in range(4):
            ny = sh1_4 + y * S[3]
            by = H64[:, ny] - fmu
            by = np.where(cp64, np.maximum(by, np.float32(1 - 2 * mu) + U54_shL[:, ny]), by)
            np.maximum(by, J[4][ny][None, :] + Ug1_6T[:, b0_4], out=by)
            acc += by
        np.maximum(T64, acc * np.float32(0.25), out=T64)

        T73 = np.maximum(U[(6, 3)][sh1_7, :] - fmu, U[(7, 2)][:, sh1_3] - fmu)
        T73 = np.where(cp73, np.maximum(T73, np.float32(1 - 2 * mu) + U[(6, 2)][sh1_7][:, sh1_3]), T73)
        np.maximum(T73, J[6][sh1_7][:, None] + Ug1[3][b0_7, :], out=T73)
        np.maximum(T73, J[5][sh2_7][:, None] + Ug2[3][b01_7, :], out=T73)
        acc = np.zeros((S[7], S[3]), dtype=np.float32)
        U72_shR = U[(7, 2)][:, sh1_3]
        for x in range(4):
            nx = sh1_7 + x * S[6]; nx2 = sh2_7 + x * S[5]
            bx = H73[nx, :] - fmu
            bx = np.where(cp73, np.maximum(bx, np.float32(1 - 2 * mu) + U72_shR[nx, :]), bx)
            c5v = np.float32(1 - 5 * mu) + U[(3, 3)][b56_7 + 16 * x, :]
            bx[hp5_7] = np.maximum(bx[hp5_7], c5v[hp5_7])
            np.maximum(bx, (n6_7 - np.float32(6 * mu))[:, None] + U[(2, 3)][b6_7 + 4 * x, :], out=bx)
            np.maximum(bx, (n7_7 - np.float32(7 * mu))[:, None] + U[(1, 3)][x, :][None, :], out=bx)
            np.maximum(bx, J8_7[:, x][:, None] + U[(0, 3)][0][None, :], out=bx)
            np.maximum(bx, J[7][nx][:, None] + Ug1[3][b0_7, :], out=bx)
            np.maximum(bx, J[6][nx2][:, None] + Ug2[3][b01_7, :], out=bx)
            acc += bx
        np.maximum(T73, acc * np.float32(0.25), out=T73)

        ref = T55[0, 0]
        H55, H64, H73 = T55 - ref, T64 - ref, T73 - ref
    return H55, H64, H73


def propose_w12_float(nuss, mu, max_iter=26, stop_slack=0.00005):
    t0 = time.monotonic()
    S = [4**k for k in range(10)]
    fmu = np.float32(mu)
    H55_w, H64_w, H73_w = warm_start_w10(nuss, mu, n_iter=25)
    print(f"[LOWER] W=10 gap-aware warm-start done in {time.monotonic()-t0:.1f}s", file=sys.stderr, flush=True)

    H66 = H55_w[np.arange(S[6]) & (S[5] - 1), :][:, np.arange(S[6]) & (S[5] - 1)].copy()
    H75 = H64_w[np.arange(S[7]) & (S[6] - 1), :][:, np.arange(S[5]) & (S[4] - 1)].copy()
    H84 = H73_w[np.arange(S[8]) & (S[7] - 1), :][:, np.arange(S[4]) & (S[3] - 1)].copy()
    del H55_w, H64_w, H73_w

    J = compute_J_float(nuss, 4, 9, mu, 12)
    J5_4 = J[5].reshape(4, S[4]).T
    J6_5 = J[6].reshape(4, S[5]).T
    J7_6e = J[7].reshape(4, S[6]).T[0::2]
    J8_7e = J[8].reshape(4, S[7]).T[0::2]
    J9_8e = J[9].reshape(4, S[8]).T[0::2]

    c6e = np.arange(0, S[6], 2, dtype=np.int32); b0_6e = c6e & 3; b01_6e = c6e & 15; sh1_6e = c6e >> 2; sh2_6e = c6e >> 4; b5_6e = (c6e >> 10) & 3; hp5_6e = PAIR[b0_6e, (c6e >> 8) & 3]
    c7e = np.arange(0, S[7], 2, dtype=np.int32); b0_7e = c7e & 3; b01_7e = c7e & 15; b012_7e = c7e & 63; sh1_7e = c7e >> 2; sh2_7e = c7e >> 4; sh3_7e = c7e >> 6; b56_7e = (c7e >> 10) & 15; b6_7e = (c7e >> 12) & 3; hp5_7e = PAIR[b0_7e, (c7e >> 8) & 3]
    c8e = np.arange(0, S[8], 2, dtype=np.int32); b0_8e = c8e & 3; b01_8e = c8e & 15; b012_8e = c8e & 63; sh1_8e = c8e >> 2; sh2_8e = c8e >> 4; sh3_8e = c8e >> 6; b567_8e = (c8e >> 10) & 63; b67_8e = (c8e >> 12) & 15; b7_8e = (c8e >> 14) & 3; hp5_8e = PAIR[b0_8e, (c8e >> 8) & 3]
    c4a = np.arange(S[4], dtype=np.int32); b0_4a = c4a & 3; sh1_4a = c4a >> 2
    c5a = np.arange(S[5], dtype=np.int32); b0_5a = c5a & 3; b01_5a = c5a & 15; sh1_5a = c5a >> 2; sh2_5a = c5a >> 4
    c6a = np.arange(S[6], dtype=np.int32); b0_6a = c6a & 3; sh1_6a = c6a >> 2

    cp66e = PAIR[b0_6e[:, None], b0_6a[None, :]]
    cp75e = PAIR[b0_7e[:, None], b0_5a[None, :]]
    cp84e = PAIR[b0_8e[:, None], b0_4a[None, :]]
    n5_5a = nuss[5][c5a].astype(np.float32)
    n6_6e = nuss[6][c6e].astype(np.float32)
    n6_7e = nuss[6][c7e & (S[6] - 1)].astype(np.float32)
    n7_7e = nuss[7][c7e].astype(np.float32)
    n6_8e = nuss[6][c8e & (S[6] - 1)].astype(np.float32)
    n7_8e = nuss[7][c8e & (S[7] - 1)].astype(np.float32)
    n8_8e = nuss[8][c8e].astype(np.float32)

    for it in range(1, max_iter + 1):
        U = {(6, 6): H66, (7, 5): H75, (5, 7): H75.T, (8, 4): H84, (4, 8): H84.T}
        for m in range(11, -1, -1):
            for a in range(max(0, m - 8, (m + 1) // 2), min(m, 8) + 1):
                b = m - a
                best = None
                if (a + 1, b) in U:
                    best = U[(a + 1, b)].reshape(4, S[a], S[b]).mean(axis=0)
                if (a, b + 1) in U:
                    cand = U[(a, b + 1)].reshape(S[a], 4, S[b]).mean(axis=1)
                    best = cand if best is None else np.maximum(best, cand)
                if best is not None:
                    U[(a, b)] = best
                    if a != b:
                        U[(b, a)] = best.T

        U_gap1, U_gap2 = build_gap_tables_float(U, mu, max_W=12)

        # --- H66 ---
        T66_Le = U[(5, 6)][sh1_6e, :] - fmu
        T66_Le = np.where(cp66e, np.maximum(T66_Le, np.float32(1 - 2 * mu) + U[(5, 5)][sh1_6e][:, sh1_6a]), T66_Le)
        np.maximum(T66_Le, J[5][sh1_6e][:, None] + U_gap1[6][b0_6e, :], out=T66_Le)
        np.maximum(T66_Le, J[4][sh2_6e][:, None] + U_gap2[6][b01_6e, :], out=T66_Le)
        acc = np.zeros((S[6] // 2, S[6]), dtype=np.float32)
        U65_shR = U[(6, 5)][:, sh1_6a]
        U26, U16, U06 = U[(2, 6)], U[(1, 6)], U[(0, 6)][0]
        Ug1_6, Ug2_6 = U_gap1[6], U_gap2[6]
        for x in range(4):
            nx = sh1_6e + x * S[5]; nx2 = sh2_6e + x * S[4]
            bx = H66[nx, :] - fmu
            bx = np.where(cp66e, np.maximum(bx, np.float32(1 - 2 * mu) + U65_shR[nx, :]), bx)
            c5v = np.float32(1 - 5 * mu) + U26[b5_6e + 4 * x, :]
            bx[hp5_6e] = np.maximum(bx[hp5_6e], c5v[hp5_6e])
            np.maximum(bx, (n6_6e - np.float32(6 * mu))[:, None] + U16[x, :][None, :], out=bx)
            np.maximum(bx, J7_6e[:, x][:, None] + U06[None, :], out=bx)
            np.maximum(bx, J[6][nx][:, None] + Ug1_6[b0_6e, :], out=bx)
            np.maximum(bx, J[5][nx2][:, None] + Ug2_6[b01_6e, :], out=bx)
            acc += bx
        np.maximum(T66_Le, acc * np.float32(0.25), out=T66_Le)
        T66_L = expand_half(T66_Le, 6, 6)
        T66 = np.maximum(T66_L, T66_L.T)
        del T66_Le, T66_L, acc

        # --- H75 ---
        T75e = np.maximum(U[(6, 5)][sh1_7e, :] - fmu, U[(7, 4)][c7e][:, sh1_5a] - fmu)
        T75e = np.where(cp75e, np.maximum(T75e, np.float32(1 - 2 * mu) + U[(6, 4)][sh1_7e][:, sh1_5a]), T75e)
        np.maximum(T75e, J[6][sh1_7e][:, None] + U_gap1[5][b0_7e, :], out=T75e)
        np.maximum(T75e, J[5][sh2_7e][:, None] + U_gap2[5][b01_7e, :], out=T75e)
        np.maximum(T75e, J[4][sh1_5a][None, :] + U_gap1[7][b0_5a, :][:, c7e].T, out=T75e)
        acc = np.zeros((S[7] // 2, S[5]), dtype=np.float32)
        U74_shR = U[(7, 4)][:, sh1_5a]
        U35, U25, U15, U05 = U[(3, 5)], U[(2, 5)], U[(1, 5)], U[(0, 5)][0]
        Ug1_5, Ug2_5 = U_gap1[5], U_gap2[5]
        for x in range(4):
            nx = sh1_7e + x * S[6]; nx2 = sh2_7e + x * S[5]
            bx = H75[nx, :] - fmu
            bx = np.where(cp75e, np.maximum(bx, np.float32(1 - 2 * mu) + U74_shR[nx, :]), bx)
            c5v = np.float32(1 - 5 * mu) + U35[b56_7e + 16 * x, :]
            bx[hp5_7e] = np.maximum(bx[hp5_7e], c5v[hp5_7e])
            np.maximum(bx, (n6_7e - np.float32(6 * mu))[:, None] + U25[b6_7e + 4 * x, :], out=bx)
            np.maximum(bx, (n7_7e - np.float32(7 * mu))[:, None] + U15[x, :][None, :], out=bx)
            np.maximum(bx, J8_7e[:, x][:, None] + U05[None, :], out=bx)
            np.maximum(bx, J[7][nx][:, None] + Ug1_5[b0_7e, :], out=bx)
            np.maximum(bx, J[6][nx2][:, None] + Ug2_5[b01_7e, :], out=bx)
            acc += bx
        np.maximum(T75e, acc * np.float32(0.25), out=T75e)
        acc.fill(0)
        U65_shL = U[(6, 5)][sh1_7e, :]
        U71, U70 = U[(7, 1)], U[(7, 0)][c7e, 0]
        Ug1_7T = U_gap1[7][:, c7e].T; Ug2_7T = U_gap2[7][:, c7e].T
        for y in range(4):
            ny = sh1_5a + y * S[4]; ny2 = sh2_5a + y * S[3]
            by = H75[c7e][:, ny] - fmu
            by = np.where(cp75e, np.maximum(by, np.float32(1 - 2 * mu) + U65_shL[:, ny]), by)
            np.maximum(by, (n5_5a - np.float32(5 * mu))[None, :] + U71[c7e, y][:, None], out=by)
            np.maximum(by, J6_5[:, y][None, :] + U70[:, None], out=by)
            np.maximum(by, J[5][ny][None, :] + Ug1_7T[:, b0_5a], out=by)
            np.maximum(by, J[4][ny2][None, :] + Ug2_7T[:, b01_5a], out=by)
            acc += by
        np.maximum(T75e, acc * np.float32(0.25), out=T75e)
        T75 = expand_half(T75e, 7, 5)
        del T75e, acc

        # --- H84 ---
        T84e = np.maximum(U[(7, 4)][sh1_8e, :] - fmu, U[(8, 3)][c8e][:, sh1_4a] - fmu)
        T84e = np.where(cp84e, np.maximum(T84e, np.float32(1 - 2 * mu) + U[(7, 3)][sh1_8e][:, sh1_4a]), T84e)
        np.maximum(T84e, J[7][sh1_8e][:, None] + U_gap1[4][b0_8e, :], out=T84e)
        np.maximum(T84e, J[6][sh2_8e][:, None] + U_gap2[4][b01_8e, :], out=T84e)
        acc = np.zeros((S[8] // 2, S[4]), dtype=np.float32)
        U83_shR = U[(8, 3)][:, sh1_4a]
        U44, U34, U24, U14, U04 = U[(4, 4)], U[(3, 4)], U[(2, 4)], U[(1, 4)], U[(0, 4)][0]
        Ug1_4, Ug2_4 = U_gap1[4], U_gap2[4]
        for x in range(4):
            nx = sh1_8e + x * S[7]; nx2 = sh2_8e + x * S[6]
            bx = H84[nx, :] - fmu
            bx = np.where(cp84e, np.maximum(bx, np.float32(1 - 2 * mu) + U83_shR[nx, :]), bx)
            c5v = np.float32(1 - 5 * mu) + U44[b567_8e + 64 * x, :]
            bx[hp5_8e] = np.maximum(bx[hp5_8e], c5v[hp5_8e])
            np.maximum(bx, (n6_8e - np.float32(6 * mu))[:, None] + U34[b67_8e + 16 * x, :], out=bx)
            np.maximum(bx, (n7_8e - np.float32(7 * mu))[:, None] + U24[b7_8e + 4 * x, :], out=bx)
            np.maximum(bx, (n8_8e - np.float32(8 * mu))[:, None] + U14[x, :][None, :], out=bx)
            np.maximum(bx, J9_8e[:, x][:, None] + U04[None, :], out=bx)
            np.maximum(bx, J[8][nx][:, None] + Ug1_4[b0_8e, :], out=bx)
            np.maximum(bx, J[7][nx2][:, None] + Ug2_4[b01_8e, :], out=bx)
            acc += bx
        np.maximum(T84e, acc * np.float32(0.25), out=T84e)
        acc.fill(0)
        U74_shL = U[(7, 4)][sh1_8e, :]
        U80 = U[(8, 0)][c8e, 0]
        Ug1_8T = U_gap1[8][:, c8e].T
        for y in range(4):
            ny = sh1_4a + y * S[3]
            by = H84[c8e][:, ny] - fmu
            by = np.where(cp84e, np.maximum(by, np.float32(1 - 2 * mu) + U74_shL[:, ny]), by)
            np.maximum(by, J5_4[:, y][None, :] + U80[:, None], out=by)
            np.maximum(by, J[4][ny][None, :] + Ug1_8T[:, b0_4a], out=by)
            acc += by
        np.maximum(T84e, acc * np.float32(0.25), out=T84e)
        T84 = expand_half(T84e, 8, 4)
        del T84e, acc

        mn = min(float((T66 - H66).min()), float((T75 - H75).min()), float((T84 - H84).min()))
        mx = max(float((T66 - H66).max()), float((T75 - H75).max()), float((T84 - H84).max()))
        if it in (1, 5, 10, 15, 20, max_iter) or mn >= stop_slack:
            print(
                f"[LOWER] W=12 it={it:2d}: float slack=[{mn:+.6f}, {mx:+.6f}] ({time.monotonic()-t0:.1f}s)",
                file=sys.stderr,
                flush=True,
            )
        if mn >= stop_slack:
            # Keep H66, H75, H84 (before overwriting with T!) since T(H) - H >= stop_slack > 0!
            del T66, T75, T84, U, U_gap1, U_gap2
            gc.collect()
            return H66, H75, H84
        ref = T66[0, 0]
        H66, H75, H84 = T66 - ref, T75 - ref, T84 - ref
        del T66, T75, T84
    raise RuntimeError(f"float proposal did not reach positive slack within {max_iter} iterations")


def verify_lower_exact_int64(nuss, H66_f, H75_f, H84_f):
    """Exact integer Bellman certificate with conservative integer floor divisions (// 4, // 64, // 256).
    Stores potentials in int32 (checked against strict overflow bounds) and accumulates all sums
    in exact int64, checking ALL 3 * 4^12 = 50,331,648 states with peak RAM < 0.9 GiB.
    """
    t0 = time.monotonic()
    S = [4**k for k in range(10)]
    D = SCALE
    M = M_MU

    # Build exact integer adaptive local folding tables J[4..9] chunk-wise and free nuss[12] early
    J = {}
    V11 = np.empty(S[9] * 16, dtype=np.int32)  # 4^11 = 4,194,304
    n12 = nuss[12]
    # n12 has shape (4, 4^11) in C-order: reshape(4, 4^11) sums over leading axis 0
    n12_v = n12.reshape(4, 4**11)
    for c0 in range(0, 4**11, 1 << 18):
        c1 = min(c0 + (1 << 18), 4**11)
        s4 = n12_v[:, c0:c1].sum(axis=0, dtype=np.int64) * D - 4 * 12 * M
        cont = (s4 // 4).astype(np.int64)
        stop = nuss[11][c0:c1].astype(np.int64) * D - 11 * M
        mx = np.maximum(stop, cont)
        if int(np.abs(mx).max()) >= (1 << 30):
            raise ArithmeticError("int32 range exceeded in J[11]")
        V11[c0:c1] = mx.astype(np.int32)
    del n12, n12_v
    del nuss[12], nuss[11]
    gc.collect()

    V = V11
    for k in range(10, 3, -1):
        cont = V.reshape(4, 4**k).sum(axis=0, dtype=np.int64) // 4
        if k >= 5:
            V_i64 = np.maximum(nuss[k].astype(np.int64) * D - k * M, cont)
        else:
            V_i64 = cont
        if int(np.abs(V_i64).max()) >= (1 << 30):
            raise ArithmeticError(f"int32 range exceeded in J[{k}]")
        V = V_i64.astype(np.int32)
        if k <= 9:
            J[k] = V
    del V, V11
    del nuss[10], nuss[9]
    gc.collect()

    # Quantize H66, H75, H84 to exact int32 one by one and free float32 copies immediately
    def quant_i32(arr_f):
        out = np.empty(arr_f.shape, dtype=np.int32)
        for r0 in range(0, arr_f.shape[0], 512):
            r1 = min(r0 + 512, arr_f.shape[0])
            blk = np.rint(arr_f[r0:r1].astype(np.float64) * D).astype(np.int64)
            if int(np.abs(blk).max()) >= (1 << 29):
                raise ArithmeticError("int32 range exceeded in quantized potential")
            out[r0:r1] = blk.astype(np.int32)
        return out

    H66_f = np.float32(0.5) * (H66_f + H66_f.T)
    H66 = quant_i32(H66_f)
    del H66_f
    if not np.array_equal(H66, H66.T):
        raise AssertionError("H66 failed exact transpose symmetry")
    H75 = quant_i32(H75_f)
    del H75_f
    H84 = quant_i32(H84_f)
    del H84_f
    gc.collect()

    max_abs = max(int(np.abs(H66).max()), int(np.abs(H75).max()), int(np.abs(H84).max()))
    if max_abs >= (1 << 29) or 256 * (max_abs + 16 * D) >= (1 << 62):
        raise ArithmeticError(f"integer overflow guard triggered: max|H|={max_abs}")

    # Exact integer reveal-up tables U[(a, b)] for a + b <= 11 using int64 sums and // 4 floor division
    U = {(6, 6): H66, (7, 5): H75, (5, 7): H75.T, (8, 4): H84, (4, 8): H84.T}
    for m in range(11, -1, -1):
        for a in range(max(0, m - 8, (m + 1) // 2), min(m, 8) + 1):
            b = m - a
            best = None
            if (a + 1, b) in U:
                best = (U[(a + 1, b)].reshape(4, S[a], S[b]).sum(axis=0, dtype=np.int64) // 4).astype(np.int32)
            if (a, b + 1) in U:
                cand = (U[(a, b + 1)].reshape(S[a], 4, S[b]).sum(axis=1, dtype=np.int64) // 4).astype(np.int32)
                best = cand if best is None else np.maximum(best, cand)
            if best is not None:
                U[(a, b)] = best
                if a != b:
                    U[(b, a)] = best.T

    # Exact integer U_gap1, U_gap2 using int64 accumulation and // 256 (or // 64) floor division
    y4 = np.arange(256, dtype=np.int32)
    yb4 = [(y4 >> (2 * j)) & 3 for j in range(4)]
    y3 = np.arange(64, dtype=np.int32)
    yb3 = [(y3 >> (2 * j)) & 3 for j in range(3)]

    U_gap1 = {}
    for b in (4, 5, 6, 7):
        g1 = np.empty((4, S[b]), dtype=np.int32)
        U5, U3, U2, U1, U0 = U[(5, b)], U[(3, b)], U[(2, b)], U[(1, b)], U[(0, b)][0]
        for x0 in range(4):
            opt = U5[x0 + 4 * y4, :].astype(np.int64)
            for j, Urem in ((0, U3), (1, U2), (2, U1)):
                mj = PAIR[x0, yb4[j]]
                opt[mj] = np.maximum(opt[mj], (D - (j + 2) * M) + Urem[y4[mj] >> (2 * (j + 1)), :].astype(np.int64))
            m3 = PAIR[x0, yb4[3]]
            opt[m3] = np.maximum(opt[m3], (D - 5 * M) + U0[None, :].astype(np.int64))
            g1[x0] = (opt.sum(axis=0, dtype=np.int64) // 256).astype(np.int32)
        U_gap1[b] = g1
    g1 = np.empty((4, S[8]), dtype=np.int32)
    U4, U2, U1, U0 = U[(4, 8)], U[(2, 8)], U[(1, 8)], U[(0, 8)][0]
    for x0 in range(4):
        opt = U4[x0 + 4 * y3, :].astype(np.int64)
        for j, Urem in ((0, U2), (1, U1)):
            mj = PAIR[x0, yb3[j]]
            opt[mj] = np.maximum(opt[mj], (D - (j + 2) * M) + Urem[y3[mj] >> (2 * (j + 1)), :].astype(np.int64))
        m2 = PAIR[x0, yb3[2]]
        opt[m2] = np.maximum(opt[m2], (D - 4 * M) + U0[None, :].astype(np.int64))
        g1[x0] = (opt.sum(axis=0, dtype=np.int64) // 64).astype(np.int32)
    U_gap1[8] = g1

    U_gap2 = {}
    for b in (4, 5, 6):
        g2 = np.empty((16, S[b]), dtype=np.int32)
        U6, U4, U3, U2, U1, U0 = U[(6, b)], U[(4, b)], U[(3, b)], U[(2, b)], U[(1, b)], U[(0, b)][0]
        for x01 in range(16):
            x0, x1 = x01 & 3, (x01 >> 2) & 3
            opt = U6[x01 + 16 * y4, :].astype(np.int64)
            for j, Urem in ((0, U3), (1, U2), (2, U1)):
                mj = PAIR[x0, yb4[j]]
                opt[mj] = np.maximum(opt[mj], (D - (j + 3) * M) + Urem[y4[mj] >> (2 * (j + 1)), :].astype(np.int64))
            m3 = PAIR[x0, yb4[3]]
            opt[m3] = np.maximum(opt[m3], (D - 6 * M) + U0[None, :].astype(np.int64))
            for j, Urem in ((0, U4), (1, U3), (2, U2), (3, U1)):
                mj = PAIR[x1, yb4[j]]
                opt[mj] = np.maximum(opt[mj], (D - (j + 2) * M) + Urem[x0 + 4 * (y4[mj] >> (2 * (j + 1))), :].astype(np.int64))
            for j in range(3):
                mj = PAIR[x1, yb4[j]]
                for k in range(j + 1, 4):
                    mjk = mj & PAIR[x0, yb4[k]]
                    if k < 3:
                        opt[mjk] = np.maximum(opt[mjk], (2 * D - (k + 3) * M) + (U3, U2, U1)[k][y4[mjk] >> (2 * (k + 1)), :].astype(np.int64))
                    else:
                        opt[mjk] = np.maximum(opt[mjk], (2 * D - 6 * M) + U0[None, :].astype(np.int64))
            g2[x01] = (opt.sum(axis=0, dtype=np.int64) // 256).astype(np.int32)
        U_gap2[b] = g2
    g2 = np.empty((16, S[7]), dtype=np.int32)
    U5, U3, U2, U1, U0 = U[(5, 7)], U[(3, 7)], U[(2, 7)], U[(1, 7)], U[(0, 7)][0]
    for x01 in range(16):
        x0, x1 = x01 & 3, (x01 >> 2) & 3
        opt = U5[x01 + 16 * y3, :].astype(np.int64)
        for j, Urem in ((0, U2), (1, U1)):
            mj = PAIR[x0, yb3[j]]
            opt[mj] = np.maximum(opt[mj], (D - (j + 3) * M) + Urem[y3[mj] >> (2 * (j + 1)), :].astype(np.int64))
        m2 = PAIR[x0, yb3[2]]
        opt[m2] = np.maximum(opt[m2], (D - 5 * M) + U0[None, :].astype(np.int64))
        for j, Urem in ((0, U3), (1, U2), (2, U1)):
            mj = PAIR[x1, yb3[j]]
            opt[mj] = np.maximum(opt[mj], (D - (j + 2) * M) + Urem[x0 + 4 * (y3[mj] >> (2 * (j + 1))), :].astype(np.int64))
        for j in range(2):
            mj = PAIR[x1, yb3[j]]
            for k in range(j + 1, 3):
                mjk = mj & PAIR[x0, yb3[k]]
                if k < 2:
                    opt[mjk] = np.maximum(opt[mjk], (2 * D - (k + 3) * M) + U1[y3[mjk] >> (2 * (k + 1)), :].astype(np.int64))
                else:
                    opt[mjk] = np.maximum(opt[mjk], (2 * D - 5 * M) + U0[None, :].astype(np.int64))
        g2[x01] = (opt.sum(axis=0, dtype=np.int64) // 64).astype(np.int32)
    U_gap2[7] = g2

    J5_4 = J[5].reshape(4, S[4]).T
    J6_5 = J[6].reshape(4, S[5]).T
    J7_6 = J[7].reshape(4, S[6]).T
    J8_7 = J[8].reshape(4, S[7]).T
    J9_8 = J[9].reshape(4, S[8]).T
    c4a = np.arange(S[4], dtype=np.int32); b0_4a = c4a & 3; sh1_4a = c4a >> 2
    c5a = np.arange(S[5], dtype=np.int32); b0_5a = c5a & 3; b01_5a = c5a & 15; sh1_5a = c5a >> 2; sh2_5a = c5a >> 4
    c6a = np.arange(S[6], dtype=np.int32); b0_6a = c6a & 3; sh1_6a = c6a >> 2
    n5_5a_i = nuss[5][c5a].astype(np.int64) * D - 5 * M

    # --- Verify H66 on ALL 4^12 states (compute T66_L in int32, then check max(T66_L, T66_L.T) >= H66 in chunks!) ---
    T66_L = np.empty((S[6], S[6]), dtype=np.int32)
    U65 = U[(6, 5)]
    U26, U16, U06 = U[(2, 6)], U[(1, 6)], U[(0, 6)][0]
    Ug1_6, Ug2_6 = U_gap1[6], U_gap2[6]
    for r0 in range(0, S[6], 256):
        r1 = min(r0 + 256, S[6])
        c = np.arange(r0, r1, dtype=np.int32)
        b0 = c & 3; b01 = c & 15; sh1 = c >> 2; sh2 = c >> 4; b5 = (c >> 10) & 3
        hp5 = PAIR[b0, (c >> 8) & 3]
        cp = PAIR[b0[:, None], b0_6a[None, :]]
        n6_i = nuss[6][c].astype(np.int64) * D - 6 * M
        t_blk = U[(5, 6)][sh1, :].astype(np.int64) - M
        t_blk = np.where(cp, np.maximum(t_blk, (D - 2 * M) + U[(5, 5)][sh1][:, sh1_6a].astype(np.int64)), t_blk)
        np.maximum(t_blk, J[5][sh1].astype(np.int64)[:, None] + Ug1_6[b0, :].astype(np.int64), out=t_blk)
        np.maximum(t_blk, J[4][sh2].astype(np.int64)[:, None] + Ug2_6[b01, :].astype(np.int64), out=t_blk)
        acc = np.zeros((r1 - r0, S[6]), dtype=np.int64)
        for x in range(4):
            nx = sh1 + x * S[5]; nx2 = sh2 + x * S[4]
            bx = H66[nx, :].astype(np.int64) - M
            bx = np.where(cp, np.maximum(bx, (D - 2 * M) + U65[nx][:, sh1_6a].astype(np.int64)), bx)
            c5v = (D - 5 * M) + U26[b5 + 4 * x, :].astype(np.int64)
            bx[hp5] = np.maximum(bx[hp5], c5v[hp5])
            np.maximum(bx, n6_i[:, None] + U16[x, :].astype(np.int64)[None, :], out=bx)
            np.maximum(bx, J7_6[r0:r1, x].astype(np.int64)[:, None] + U06.astype(np.int64)[None, :], out=bx)
            np.maximum(bx, J[6][nx].astype(np.int64)[:, None] + Ug1_6[b0, :].astype(np.int64), out=bx)
            np.maximum(bx, J[5][nx2].astype(np.int64)[:, None] + Ug2_6[b01, :].astype(np.int64), out=bx)
            acc += bx
        np.maximum(t_blk, acc // 4, out=t_blk)
        T66_L[r0:r1] = t_blk.astype(np.int32)
    min_s66 = 1 << 62
    for r0 in range(0, S[6], 512):
        r1 = min(r0 + 512, S[6])
        dif = np.maximum(T66_L[r0:r1], T66_L[:, r0:r1].T).astype(np.int64) - H66[r0:r1].astype(np.int64)
        min_s66 = min(min_s66, int(dif.min()))
    del T66_L
    gc.collect()

    # --- Verify H75 on ALL 4^12 states in chunks of 1024 rows ---
    min_s75 = 1 << 62
    U74 = U[(7, 4)]
    U35, U25, U15, U05 = U[(3, 5)], U[(2, 5)], U[(1, 5)], U[(0, 5)][0]
    Ug1_5, Ug2_5 = U_gap1[5], U_gap2[5]
    U71, U70 = U[(7, 1)], U[(7, 0)][:, 0]
    for r0 in range(0, S[7], 1024):
        r1 = min(r0 + 1024, S[7])
        c = np.arange(r0, r1, dtype=np.int32)
        b0 = c & 3; b01 = c & 15; sh1 = c >> 2; sh2 = c >> 4
        b56 = (c >> 10) & 15; b6 = (c >> 12) & 3; hp5 = PAIR[b0, (c >> 8) & 3]
        cp = PAIR[b0[:, None], b0_5a[None, :]]
        n6_i = nuss[6][c & (S[6] - 1)].astype(np.int64) * D - 6 * M
        n7_i = nuss[7][c].astype(np.int64) * D - 7 * M
        t_blk = np.maximum(U[(6, 5)][sh1, :].astype(np.int64) - M, U74[c][:, sh1_5a].astype(np.int64) - M)
        t_blk = np.where(cp, np.maximum(t_blk, (D - 2 * M) + U[(6, 4)][sh1][:, sh1_5a].astype(np.int64)), t_blk)
        np.maximum(t_blk, J[6][sh1].astype(np.int64)[:, None] + Ug1_5[b0, :].astype(np.int64), out=t_blk)
        np.maximum(t_blk, J[5][sh2].astype(np.int64)[:, None] + Ug2_5[b01, :].astype(np.int64), out=t_blk)
        Ug1_7T = U_gap1[7][:, c].T.astype(np.int64); Ug2_7T = U_gap2[7][:, c].T.astype(np.int64)
        np.maximum(t_blk, J[4][sh1_5a].astype(np.int64)[None, :] + Ug1_7T[:, b0_5a], out=t_blk)
        acc = np.zeros((r1 - r0, S[5]), dtype=np.int64)
        for x in range(4):
            nx = sh1 + x * S[6]; nx2 = sh2 + x * S[5]
            bx = H75[nx, :].astype(np.int64) - M
            bx = np.where(cp, np.maximum(bx, (D - 2 * M) + U74[nx][:, sh1_5a].astype(np.int64)), bx)
            c5v = (D - 5 * M) + U35[b56 + 16 * x, :].astype(np.int64)
            bx[hp5] = np.maximum(bx[hp5], c5v[hp5])
            np.maximum(bx, n6_i[:, None] + U25[b6 + 4 * x, :].astype(np.int64), out=bx)
            np.maximum(bx, n7_i[:, None] + U15[x, :].astype(np.int64)[None, :], out=bx)
            np.maximum(bx, J8_7[r0:r1, x].astype(np.int64)[:, None] + U05.astype(np.int64)[None, :], out=bx)
            np.maximum(bx, J[7][nx].astype(np.int64)[:, None] + Ug1_5[b0, :].astype(np.int64), out=bx)
            np.maximum(bx, J[6][nx2].astype(np.int64)[:, None] + Ug2_5[b01, :].astype(np.int64), out=bx)
            acc += bx
        np.maximum(t_blk, acc // 4, out=t_blk)
        acc.fill(0)
        U65_shL = U[(6, 5)][sh1, :].astype(np.int64)
        for y in range(4):
            ny = sh1_5a + y * S[4]; ny2 = sh2_5a + y * S[3]
            by = H75[r0:r1, ny].astype(np.int64) - M
            by = np.where(cp, np.maximum(by, (D - 2 * M) + U65_shL[:, ny]), by)
            np.maximum(by, n5_5a_i[None, :] + U71[r0:r1, y].astype(np.int64)[:, None], out=by)
            np.maximum(by, J6_5[:, y].astype(np.int64)[None, :] + U70[r0:r1].astype(np.int64)[:, None], out=by)
            np.maximum(by, J[5][ny].astype(np.int64)[None, :] + Ug1_7T[:, b0_5a], out=by)
            np.maximum(by, J[4][ny2].astype(np.int64)[None, :] + Ug2_7T[:, b01_5a], out=by)
            acc += by
        np.maximum(t_blk, acc // 4, out=t_blk)
        min_s75 = min(min_s75, int((t_blk - H75[r0:r1].astype(np.int64)).min()))

    # --- Verify H84 on ALL 4^12 states in chunks of 4096 rows ---
    min_s84 = 1 << 62
    U83 = U[(8, 3)]
    U44, U34, U24, U14, U04 = U[(4, 4)], U[(3, 4)], U[(2, 4)], U[(1, 4)], U[(0, 4)][0]
    Ug1_4, Ug2_4 = U_gap1[4], U_gap2[4]
    U80 = U[(8, 0)][:, 0]
    for r0 in range(0, S[8], 4096):
        r1 = min(r0 + 4096, S[8])
        c = np.arange(r0, r1, dtype=np.int32)
        b0 = c & 3; b01 = c & 15; sh1 = c >> 2; sh2 = c >> 4
        b567 = (c >> 10) & 63; b67 = (c >> 12) & 15; b7 = (c >> 14) & 3; hp5 = PAIR[b0, (c >> 8) & 3]
        cp = PAIR[b0[:, None], b0_4a[None, :]]
        n6_i = nuss[6][c & (S[6] - 1)].astype(np.int64) * D - 6 * M
        n7_i = nuss[7][c & (S[7] - 1)].astype(np.int64) * D - 7 * M
        n8_i = nuss[8][c].astype(np.int64) * D - 8 * M
        t_blk = np.maximum(U[(7, 4)][sh1, :].astype(np.int64) - M, U83[c][:, sh1_4a].astype(np.int64) - M)
        t_blk = np.where(cp, np.maximum(t_blk, (D - 2 * M) + U[(7, 3)][sh1][:, sh1_4a].astype(np.int64)), t_blk)
        np.maximum(t_blk, J[7][sh1].astype(np.int64)[:, None] + Ug1_4[b0, :].astype(np.int64), out=t_blk)
        np.maximum(t_blk, J[6][sh2].astype(np.int64)[:, None] + Ug2_4[b01, :].astype(np.int64), out=t_blk)
        acc = np.zeros((r1 - r0, S[4]), dtype=np.int64)
        for x in range(4):
            nx = sh1 + x * S[7]; nx2 = sh2 + x * S[6]
            bx = H84[nx, :].astype(np.int64) - M
            bx = np.where(cp, np.maximum(bx, (D - 2 * M) + U83[nx][:, sh1_4a].astype(np.int64)), bx)
            c5v = (D - 5 * M) + U44[b567 + 64 * x, :].astype(np.int64)
            bx[hp5] = np.maximum(bx[hp5], c5v[hp5])
            np.maximum(bx, n6_i[:, None] + U34[b67 + 16 * x, :].astype(np.int64), out=bx)
            np.maximum(bx, n7_i[:, None] + U24[b7 + 4 * x, :].astype(np.int64), out=bx)
            np.maximum(bx, n8_i[:, None] + U14[x, :].astype(np.int64)[None, :], out=bx)
            np.maximum(bx, J9_8[r0:r1, x].astype(np.int64)[:, None] + U04.astype(np.int64)[None, :], out=bx)
            np.maximum(bx, J[8][nx].astype(np.int64)[:, None] + Ug1_4[b0, :].astype(np.int64), out=bx)
            np.maximum(bx, J[7][nx2].astype(np.int64)[:, None] + Ug2_4[b01, :].astype(np.int64), out=bx)
            acc += bx
        np.maximum(t_blk, acc // 4, out=t_blk)
        acc.fill(0)
        U74_shL = U[(7, 4)][sh1, :].astype(np.int64)
        Ug1_8T = U_gap1[8][:, c].T.astype(np.int64)
        for y in range(4):
            ny = sh1_4a + y * S[3]
            by = H84[r0:r1, ny].astype(np.int64) - M
            by = np.where(cp, np.maximum(by, (D - 2 * M) + U74_shL[:, ny]), by)
            np.maximum(by, J5_4[:, y].astype(np.int64)[None, :] + U80[r0:r1].astype(np.int64)[:, None], out=by)
            np.maximum(by, J[4][ny].astype(np.int64)[None, :] + Ug1_8T[:, b0_4a], out=by)
            acc += by
        np.maximum(t_blk, acc // 4, out=t_blk)
        min_s84 = min(min_s84, int((t_blk - H84[r0:r1].astype(np.int64)).min()))

    min_all = min(min_s66, min_s75, min_s84)
    print(
        f"[LOWER] EXACT int64 check (50,331,648 states, D={D}) in {time.monotonic()-t0:.1f}s: "
        f"min_slacks=(66:{min_s66}, 75:{min_s75}, 84:{min_s84}), overall={min_all}",
        file=sys.stderr,
        flush=True,
    )
    if min_all < 0:
        raise ArithmeticError(f"exact int64 Bellman inequality failed: min_slack={min_all}")


def run_lower_bound():
    nuss=compute_nussinov(12)
    _cross_check_nussinov(nuss)
    H66,H75,H84=propose_w12_float(nuss,PROPOSAL_MU,max_iter=28,stop_slack=0.00004)
    verify_lower_exact_int64(nuss,H66,H75,H84)
    return LOWER

if __name__=="__main__":
    t0=time.monotonic()
    verify_upper_bound()
    lo=run_lower_bound()
    hi=Fraction(UPPER_NUM,UPPER_DEN)
    print(f"Both exact inequalities checked in {time.monotonic()-t0:.2f}s",file=sys.stderr)
    print(json.dumps({"interval":[str(lo),str(hi)]}))
