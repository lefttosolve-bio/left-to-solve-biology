#!/usr/bin/env python3
"""Exact certified upper bound for the Nussinov random RNA constant (beta <= 40593/100000).

Combines:
1. Canonical Nussinov exclusion rules (S, OP, WL, XC, XL, EX, SL, REC-LR, OP-RS, SL-ANY, S-GC)
   yielding a finite loop automaton (193,313 states) reduced by exact A<->C, G<->U
   pairing-graph symmetry (XOR-1) to 96,657 states.
2. Positive dinucleotide tilt R[prev, next] > 0 preserving uniform measure bound (product >= 1).
3. Floating-point Kleene fixed point at (u=74, z=0.174273) followed by pure-Python
   exact integer verification F(Y) <= Y at rational z = 174271/1000000 and 2^48 scaling,
   yielding (74^(40593/100000) * z) > 1 => beta <= 40593/100000 = 0.40593.
"""
import json
import random
import time
from fractions import Fraction
import numpy as np

# Bases: 0=A, 1=C, 2=G, 3=U. Pairing-graph involution XOR-1 swaps 0<->1 (A<->C) and 2<->3 (G<->U).
PAIRS = [(0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2)]
PAIR_TO_IDX = {p: i for i, p in enumerate(PAIRS)}
PARTNER_MASK = [1 << 3, 1 << 2, (1 << 1) | (1 << 3), (1 << 0) | (1 << 2)]
EXT = 6
NONE = 4

U = 74
RD = 10000
RN = [
    [18220, 15287, 5891, 5813],
    [15287, 18220, 5813, 5891],
    [17410, 16530, 5941, 6133],
    [16530, 17410, 6133, 5941],
    [10000, 10000, 10000, 10000],
]
ZN, ZD = 174271, 1000000
ZF = 0.174273
QN, QD = 40593, 100000
SCB = 48


def can_pair(a, b):
    return bool(PARTNER_MASK[a] & (1 << b))


def flip_mask(m):
    return ((m & 1) << 1) | ((m & 2) >> 1) | ((m & 4) << 1) | ((m & 8) >> 1)


FLIP_PAIR = [PAIRS.index((a ^ 1, b ^ 1)) for a, b in PAIRS]


def flip_ex(m):
    r = 0
    for t in range(6):
        if m & (1 << t):
            r |= (1 << FLIP_PAIR[t])
    return r


def build_automaton(xor_reduce=True):
    """Build the canonical Nussinov loop automaton, optionally quotiented by XOR-1."""
    ex_forbid = [0] * 6
    for t1, (a1, b1) in enumerate(PAIRS):
        m = 0
        for t2, (a2, b2) in enumerate(PAIRS):
            if can_pair(a1, b2) and can_pair(b1, a2):
                m |= (1 << t2)
        ex_forbid[t1] = m

    def make_st(tau, cnt, win, PF, X1, X2, X3, prev, EXA, EXP, rs_cnt, sl_sig, sl_mode, up_mask):
        X3 = X3 & ~PF
        X2 = X2 & ~(PF | X3)
        X1 = X1 & ~(PF | X3 | X2)
        if tau == EXT:
            rs_cnt = 0
            sl_sig = NONE
            sl_mode = 0
            up_mask = 0
        if sl_mode in (0, 5):
            sl_sig = NONE
        return (tau, cnt, win, PF, X1, X2, X3, prev, EXA, EXP, rs_cnt, sl_sig, sl_mode, up_mask)

    def flip_st(st):
        tau, cnt, win, PF, X1, X2, X3, prev, EXA, EXP, rs_cnt, sl_sig, sl_mode, up_mask = st
        ftau = FLIP_PAIR[tau] if tau < 6 else EXT
        fwin = tuple(c ^ 1 for c in win)
        fprev = (prev ^ 1) if prev < 4 else NONE
        if sl_mode == 4:
            fsl_sig = flip_mask(sl_sig)
        elif sl_sig < 4:
            fsl_sig = sl_sig ^ 1
        else:
            fsl_sig = sl_sig
        return make_st(
            ftau, cnt, fwin, flip_mask(PF), flip_mask(X1), flip_mask(X2), flip_mask(X3),
            fprev, flip_ex(EXA), flip_ex(EXP), rs_cnt, fsl_sig, sl_mode, flip_mask(up_mask),
        )

    states = {}
    state_list = []

    def get_id_fl(raw):
        if xor_reduce:
            fl = flip_st(raw)
            if fl < raw:
                key, did_flip = fl, 1
            else:
                key, did_flip = raw, 0
        else:
            key, did_flip = raw, 0
        idx = states.get(key)
        if idx is None:
            idx = len(state_list)
            states[key] = idx
            state_list.append(key)
        return idx, did_flip

    get_id_fl(make_st(EXT, 0, (), 0, 0, 0, 0, NONE, 0, 0, 0, NONE, 0, 0))
    letter_trans, pair_trans, can_close = [], [], []
    letter_fl, pair_fl = [], []

    idx = 0
    while idx < len(state_list):
        st = state_list[idx]
        idx += 1
        tau, cnt, win, PF, X1, X2, X3, prev, EXA, EXP, rs_cnt, sl_sig, sl_mode, up_mask = st
        p_let, q_let = PAIRS[tau] if tau < 6 else (-1, -1)

        if tau == EXT:
            cc = 0
        elif cnt == 3 and sl_mode != 5:
            cc = (1 if rs_cnt == 4 else 0) | ((1 if sl_mode == 3 else 0) << 1)
        else:
            cc = -1
        can_close.append(cc)

        l_tr, l_f = [], []
        forb = PF | X3
        if tau < 6 and cnt == 3:
            forb |= PARTNER_MASK[p_let]
        for y in range(4):
            if forb & (1 << y):
                continue
            ncnt = cnt + 1 if cnt < 3 else 3
            if len(win) == 3:
                nPF = PF | PARTNER_MASK[win[0]]
                nwin = (win[1], win[2], y)
            else:
                nPF = PF
                nwin = win + (y,)
            nEXA, nEXP = (EXA | EXP, 0) if len(nwin) == 3 else (EXA, EXP)
            nX3 = X3 | X2
            nX2 = X1
            nX1 = 0
            if tau < 6:
                nrs = (rs_cnt + 1 if rs_cnt < 4 else 4) if rs_cnt >= 1 else (1 if can_pair(y, q_let) else 0)
            else:
                nrs = 0
            if tau < 6 and sl_mode not in (0, 4, 5):
                nsl_sig = sl_sig
                nsl_mode = 3 if can_pair(y, sl_sig) else 2
            else:
                nsl_sig, nsl_mode = NONE, 0
            nst = make_st(tau, ncnt, nwin, nPF, nX1, nX2, nX3, y, nEXA, nEXP, nrs, nsl_sig, nsl_mode, up_mask)
            nid, nfl = get_id_fl(nst)
            l_tr.append((y, nid))
            l_f.append(nfl)
        letter_trans.append(l_tr)
        letter_fl.append(l_f)

        p_tr, p_f = [], []
        all_unp = PF
        for ch in win:
            all_unp |= PARTNER_MASK[ch]
        lw = len(win)
        for t, (a, b) in enumerate(PAIRS):
            if EXA & (1 << t):
                continue
            if all_unp & (1 << b):
                continue
            if PF & (1 << a):
                continue
            if tau < 6 and cnt == 3 and can_pair(p_let, a) and (up_mask & (1 << b)):
                continue

            cX1 = PARTNER_MASK[win[-1]] if lw >= 1 else 0
            cX2 = PARTNER_MASK[win[-2]] if lw >= 2 else 0
            cX3 = PF | (PARTNER_MASK[win[-3]] if lw >= 3 else 0)
            if tau < 6 and (up_mask & (1 << b)):
                pm_p = PARTNER_MASK[p_let]
                if cnt >= 2:
                    cX3 |= pm_p
                elif cnt == 1:
                    cX2 |= pm_p
                else:
                    cX1 |= pm_p

            if all_unp:
                c_sl_sig, c_sl_mode = all_unp, 4
            elif sl_mode == 4 and (sl_sig & (1 << b)):
                c_sl_sig, c_sl_mode = p_let, 1
            elif sl_mode == 1 and can_pair(b, sl_sig):
                c_sl_sig, c_sl_mode = p_let, 1
            else:
                c_sl_sig, c_sl_mode = NONE, 0

            c_start = make_st(t, 0, (), 0, cX1, cX2, cX3, a, 0, 0, 0, c_sl_sig, c_sl_mode, all_unp)
            c_id, c_fl = get_id_fl(c_start)

            ncnt = 3
            nwin = ()
            base_nPF = all_unp
            nX3 = X3 | X2 | X1
            nEXA = EXA | EXP
            nEXP = ex_forbid[t]

            next_ids = [-1, -1, -1, -1]
            out_fls = [0, 0, 0, 0]
            for cls in range(4):
                rs_bit = cls & 1
                sl_bit = (cls >> 1) & 1
                if tau < 6 and cnt == 3 and rs_bit and can_pair(p_let, a):
                    continue
                nPF = base_nPF | (PARTNER_MASK[a] if rs_bit else 0)
                if tau < 6:
                    nrs = 4 if (rs_cnt >= 1 or (rs_bit and can_pair(a, q_let))) else 0
                else:
                    nrs = 0
                if tau < 6:
                    if sl_mode == 4:
                        nsl_sig, nsl_mode = (NONE, 5) if sl_bit else (NONE, 0)
                    elif sl_mode == 1:
                        nsl_sig, nsl_mode = sl_sig, (3 if sl_bit else 2)
                    elif sl_mode in (2, 3):
                        nsl_sig, nsl_mode = sl_sig, 2
                    else:
                        nsl_sig, nsl_mode = NONE, 0
                else:
                    nsl_sig, nsl_mode = NONE, 0
                nst = make_st(tau, ncnt, nwin, nPF, 0, 0, nX3, b, nEXA, nEXP, nrs, nsl_sig, nsl_mode, up_mask)
                nid, nfl = get_id_fl(nst)
                next_ids[cls] = nid
                out_fls[cls] = nfl
            p_tr.append((t, c_id, tuple(next_ids)))
            p_f.append((c_fl, tuple(out_fls)))
        pair_trans.append(p_tr)
        pair_fl.append(p_f)

    return state_list, letter_trans, pair_trans, can_close, letter_fl, pair_fl


def solve_float(state_list, letter_trans, pair_trans, can_close):
    """Compute floating-point Kleene fixed point to seed the integer certificate."""
    N = len(state_list)
    prev_arr = np.array([st[7] for st in state_list], dtype=np.int32)
    tau_arr = np.array([st[0] for st in state_list], dtype=np.int32)
    cc_arr = np.array(can_close, dtype=np.int32)

    l_src, l_dst, l_y = [], [], []
    for s, tr in enumerate(letter_trans):
        for y, ns in tr:
            l_src.append(s)
            l_dst.append(ns)
            l_y.append(y)
    l_src = np.array(l_src, dtype=np.int32)
    l_dst = np.array(l_dst, dtype=np.int32)
    l_y = np.array(l_y, dtype=np.int32)

    p_edges = [[] for _ in range(4)]
    for s, tr in enumerate(pair_trans):
        for t, cid, nids in tr:
            a = PAIRS[t][0]
            for k in range(4):
                if nids[k] >= 0:
                    p_edges[k].append((s, cid, a, nids[k]))
    p_arrays = []
    for k in range(4):
        arr = np.array(p_edges[k], dtype=np.int32)
        p_arrays.append((arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]))

    RN_f = np.array(RN, dtype=np.float64) / float(RD)
    lw = RN_f[prev_arr[l_src], l_y] * (ZF / 4.0)
    pw = [RN_f[prev_arr[ps], pa] * (U * ZF * ZF / 16.0) for (ps, _, pa, _) in p_arrays]

    base = np.zeros((N, 4), dtype=np.float64)
    for s in range(N):
        c = cc_arr[s]
        if c >= 0:
            base[s, c] = 1.0 if tau_arr[s] == EXT else RN_f[prev_arr[s], PAIRS[tau_arr[s]][1]]

    L = np.zeros((N, 4), dtype=np.float64)
    diff = float("inf")
    for _ in range(3500):
        nL = base.copy()
        for c in range(4):
            nL[:, c] += np.bincount(l_src, weights=lw * L[l_dst, c], minlength=N)
        for k in range(4):
            ps, pcid, _, pdst = p_arrays[k]
            coeff = pw[k] * L[pcid, k]
            for c in range(4):
                nL[:, c] += np.bincount(ps, weights=coeff * L[pdst, c], minlength=N)
        diff = float(np.max(np.abs(nL - L)))
        L = nL
        if diff < 1e-11:
            return L
    raise RuntimeError(f"Float Kleene did not converge at ZF={ZF} (diff={diff})")


def verify_exact_integer(state_list, letter_trans, pair_trans, can_close, L_float):
    """Exact pure-Python arbitrary-precision integer check of F(Y) <= Y."""
    N = len(state_list)
    S = 1 << SCB
    y_np = np.ceil(L_float * float(S)).astype(np.int64)
    y = [tuple(int(v) for v in row) for row in y_np]
    assert y[0][0] > 0

    rhs_mult = 16 * RD * ZD * ZD * S
    base_mult = 16 * ZD * ZD * S * S
    l_mult = 4 * ZN * ZD * S
    p_mult = U * ZN * ZN

    for s in range(N):
        st = state_list[s]
        tau, prev = st[0], st[7]
        cc = can_close[s]
        lhs0 = lhs1 = lhs2 = lhs3 = 0
        if cc >= 0:
            cw = RD if tau == EXT else RN[prev][PAIRS[tau][1]]
            bval = base_mult * cw
            if cc == 0:
                lhs0 += bval
            elif cc == 1:
                lhs1 += bval
            elif cc == 2:
                lhs2 += bval
            else:
                lhs3 += bval

        rn_prev = RN[prev]
        for letter, ns in letter_trans[s]:
            w = l_mult * rn_prev[letter]
            yn0, yn1, yn2, yn3 = y[ns]
            lhs0 += w * yn0
            lhs1 += w * yn1
            lhs2 += w * yn2
            lhs3 += w * yn3

        for t, cid, nids in pair_trans[s]:
            w = p_mult * rn_prev[PAIRS[t][0]]
            yc = y[cid]
            for k in range(4):
                nid = nids[k]
                if nid < 0:
                    continue
                yck = yc[k]
                if yck == 0:
                    continue
                wy = w * yck
                yn0, yn1, yn2, yn3 = y[nid]
                lhs0 += wy * yn0
                lhs1 += wy * yn1
                lhs2 += wy * yn2
                lhs3 += wy * yn3

        ys0, ys1, ys2, ys3 = y[s]
        if lhs0 > rhs_mult * ys0 or lhs1 > rhs_mult * ys1 or lhs2 > rhs_mult * ys2 or lhs3 > rhs_mult * ys3:
            raise AssertionError(f"Supersolution check failed at state {s}: tau={tau}")
    return y[0][0]


def canonical_nussinov(x):
    """Exact Nussinov DP maximizing (|M|, -sum(i+j), sum(j-i), pairs_tuple)."""
    n = len(x)
    if n == 0:
        return ()
    dp = [[(0, 0, 0, ()) for _ in range(n)] for _ in range(n)]
    for length in range(5, n + 1):
        for i in range(n - length + 1):
            j = i + length - 1
            best = dp[i + 1][j]
            for k in range(i + 4, j + 1):
                if can_pair(x[i], x[k]):
                    left = dp[i + 1][k - 1]
                    right = dp[k + 1][j] if k + 1 <= j else (0, 0, 0, ())
                    cand = (
                        1 + left[0] + right[0],
                        -(i + k) + left[1] + right[1],
                        (k - i) + left[2] + right[2],
                        ((i, k),) + left[3] + right[3],
                    )
                    if cand > best:
                        best = cand
            dp[i][j] = best
    return dp[0][n - 1][3]


def direct_rules_ok(x, pairs):
    """Direct combinatorial check of all 13 canonical Nussinov rules on (x, pairs)."""
    pairs = sorted(pairs)
    n = len(x)
    used = set()
    for a, b in pairs:
        if not (0 <= a < b < n and b - a >= 4 and can_pair(x[a], x[b])):
            return False
        if a in used or b in used:
            return False
        used.add(a)
        used.add(b)
    for i, (a1, b1) in enumerate(pairs):
        for a2, b2 in pairs[i + 1:]:
            if a1 < a2 < b1 < b2 or a2 < a1 < b2 < b1:
                return False

    children, unp = {None: []}, {None: []}
    for p in pairs:
        children[p] = []
        unp[p] = []
    stack = [None]
    om = {a: (a, b) for a, b in pairs}
    cm = {b: (a, b) for a, b in pairs}
    for pos in range(n):
        if pos in om:
            p = om[pos]
            children[stack[-1]].append(p)
            stack.append(p)
        elif pos in cm:
            stack.pop()
        else:
            unp[stack[-1]].append(pos)

    lr = {}

    def comp_lr(p):
        for c in children[p]:
            comp_lr(c)
        if p is None:
            return
        b = p[1]
        lr[p] = any(b - k >= 4 and can_pair(x[k], x[b]) for k in unp[p]) or any(
            lr[c] and can_pair(x[c[0]], x[b]) for c in children[p]
        )

    comp_lr(None)
    pset = set(pairs)

    for loop in [None] + list(pairs):
        ch, up = children[loop], unp[loop]
        for idx, k in enumerate(up):
            for l in up[idx + 1:]:
                if l - k >= 4 and can_pair(x[k], x[l]):
                    return False
        if loop is not None:
            p = loop[0]
            for k in up:
                if k - p >= 4 and can_pair(x[p], x[k]):
                    return False
            for (a, b) in ch:
                if a - p >= 4 and can_pair(x[p], x[a]) and lr[(a, b)]:
                    return False
        for (c, d) in ch:
            for u in up:
                if u < c:
                    if can_pair(x[u], x[d]):
                        return False
                    if c - u >= 4 and can_pair(x[u], x[c]):
                        return False
                    for k in unp[(c, d)]:
                        if k - u >= 4 and can_pair(x[u], x[k]):
                            return False
        for i, (a1, b1) in enumerate(ch):
            for (a2, b2) in ch[i + 1:]:
                if a2 - b1 >= 4 and can_pair(x[a1], x[b2]) and can_pair(x[b1], x[a2]):
                    return False
        for i, (a1, b1) in enumerate(ch):
            if not lr[(a1, b1)]:
                continue
            for v in up:
                if v > b1 and can_pair(x[a1], x[v]):
                    return False
            for (a2, b2) in ch[i + 1:]:
                if can_pair(x[a1], x[a2]) or can_pair(x[a1], x[b2]):
                    return False
                for m in unp[(a2, b2)]:
                    if can_pair(x[a1], x[m]):
                        return False
        elig_all = list(up) + [a1 for (a1, b1) in ch if lr[(a1, b1)]]
        for (c, d) in ch:
            elig = [u for u in elig_all if u < c]
            if not elig:
                continue
            h = 1
            while (c + h, d - h) in pset:
                h += 1
            for k in range(2, h + 1):
                if (d - k) in unp[(c + k - 1, d - k + 1)]:
                    if all(can_pair(x[c + t], x[d - 2 - t]) for t in range(k - 1)):
                        if any(can_pair(x[u], x[d - 1]) for u in elig):
                            return False

    def check_sgc(loop, up_mask):
        cur_mask = 0
        events = sorted([(p, 0, p) for p in unp[loop]] + [(a, 1, (a, b)) for (a, b) in children[loop]])
        for _, kind, obj in events:
            if kind == 0:
                cur_mask |= PARTNER_MASK[x[obj]]
            else:
                a, b = obj
                if loop is not None and (up_mask & (1 << x[b])):
                    p = loop[0]
                    if a - p >= 4 and can_pair(x[p], x[a]):
                        return False
                    for k in unp[(a, b)]:
                        if k - p >= 4 and can_pair(x[p], x[k]):
                            return False
                if not check_sgc((a, b), cur_mask):
                    return False
                if lr[(a, b)]:
                    cur_mask |= PARTNER_MASK[x[a]]
        return True

    return check_sgc(None, 0)


def trace_aut(lt_map, pt_map, can_close, x, pairs):
    """Exact acceptance check on the XOR-1 reduced automaton."""
    n = len(x)
    used = set()
    for a, b in pairs:
        if not (0 <= a < b < n and b - a >= 4 and can_pair(x[a], x[b])):
            return False
        if a in used or b in used:
            return False
        used.add(a)
        used.add(b)
    for i, (a1, b1) in enumerate(pairs):
        for a2, b2 in pairs[i + 1:]:
            if a1 < a2 < b1 < b2 or a2 < a1 < b2 < b1:
                return False

    open_m = {a: b for a, b in pairs}

    def tr(l, r, sid, xb):
        cur = sid
        i = l
        while i <= r:
            if i in open_m:
                j = open_m[i]
                t = PAIR_TO_IDX.get((x[i] ^ xb, x[j] ^ xb))
                if t is None:
                    return None
                entry = pt_map[cur].get(t)
                if entry is None:
                    return None
                cid, nids, c_fl, out_fls = entry
                cls = tr(i + 1, j - 1, cid, xb ^ c_fl)
                if cls is None:
                    return None
                nid = nids[cls]
                if nid < 0:
                    return None
                xb ^= out_fls[cls]
                cur = nid
                i = j + 1
            else:
                entry = lt_map[cur].get(x[i] ^ xb)
                if entry is None:
                    return None
                nid, out_fl = entry
                xb ^= out_fl
                cur = nid
                i += 1
        cc = can_close[cur]
        return cc if cc >= 0 else None

    return tr(0, n - 1, 0, 0) == 0


def run_self_tests(state_list, letter_trans, pair_trans, can_close, letter_fl, pair_fl):
    """Verify: (1) tilt invariance & product, (2) DP canonicality, (3) automaton equivalence, (4) n<=6 series."""
    N = len(state_list)
    for p in range(4):
        for y in range(4):
            assert RN[p][y] == RN[p ^ 1][y ^ 1]
    assert all(RN[4][y] == RD for y in range(4))

    prod_rn = 1
    for p in range(4):
        for y in range(4):
            prod_rn *= RN[p][y]
    assert prod_rn >= RD ** 16
    assert (U ** QN) * (ZN ** QD) > (ZD ** QD)

    lt_map = [{y: (ns, letter_fl[s][idx]) for idx, (y, ns) in enumerate(letter_trans[s])} for s in range(N)]
    pt_map = [
        {t: (cid, nids, pair_fl[s][idx][0], pair_fl[s][idx][1]) for idx, (t, cid, nids) in enumerate(pair_trans[s])}
        for s in range(N)
    ]

    rng = random.Random(20261213)
    for _ in range(350):
        n = rng.randint(6, 28)
        x = [rng.randrange(4) for _ in range(n)]
        pairs = canonical_nussinov(x)
        assert direct_rules_ok(x, pairs), "Canonical DP violated direct rules"
        assert trace_aut(lt_map, pt_map, can_close, x, pairs), "Canonical DP rejected by automaton"

    def rand_noncrossing(x, l, r):
        if r - l < 4 or rng.random() < 0.25:
            return []
        res = []
        i = l
        while i <= r - 4:
            if rng.random() < 0.45:
                cands = [j for j in range(i + 4, r + 1) if can_pair(x[i], x[j])]
                if cands:
                    j = rng.choice(cands)
                    res.append((i, j))
                    res.extend(rand_noncrossing(x, i + 1, j - 1))
                    i = j + 1
                    continue
            i += 1
        return res

    for idx_t in range(1500):
        n = rng.randint(6, 18)
        x = [rng.randrange(4) for _ in range(n)]
        if idx_t % 3 == 0:
            canon = list(canonical_nussinov(x))
            pairs = [p for p in canon if rng.random() < 0.7]
        else:
            pairs = rand_noncrossing(x, 0, n - 1)
        assert direct_rules_ok(x, pairs) == trace_aut(lt_map, pt_map, can_close, x, pairs)

    # Exact Fraction power-series verification for 1 <= n <= 6 at u = 3
    u_test = 3
    max_n = 6
    coeffs = [{} for _ in range(max_n + 1)]
    for s in range(N):
        c = can_close[s]
        if c >= 0:
            tau, prev = state_list[s][0], state_list[s][7]
            cw = Fraction(1) if tau == EXT else Fraction(RN[prev][PAIRS[tau][1]], RD)
            arr = [Fraction(0)] * 4
            arr[c] = cw
            coeffs[0][s] = arr
    for deg in range(1, max_n + 1):
        cur = {}
        prev_d = coeffs[deg - 1]
        for s in range(N):
            prev_let = state_list[s][7]
            a0 = a1 = a2 = a3 = Fraction(0)
            for y, ns in letter_trans[s]:
                v = prev_d.get(ns)
                if v is not None:
                    w = Fraction(RN[prev_let][y], 4 * RD)
                    a0 += w * v[0]
                    a1 += w * v[1]
                    a2 += w * v[2]
                    a3 += w * v[3]
            if deg >= 2:
                for t, cid, nids in pair_trans[s]:
                    w_base = Fraction(u_test * RN[prev_let][PAIRS[t][0]], 16 * RD)
                    for d_in in range(3, deg - 1):
                        d_out = deg - 2 - d_in
                        vc = coeffs[d_in].get(cid)
                        if vc is None:
                            continue
                        for k in range(4):
                            if nids[k] < 0 or vc[k] == 0:
                                continue
                            vo = coeffs[d_out].get(nids[k])
                            if vo is None:
                                continue
                            w = w_base * vc[k]
                            a0 += w * vo[0]
                            a1 += w * vo[1]
                            a2 += w * vo[2]
                            a3 += w * vo[3]
            if a0 or a1 or a2 or a3:
                cur[s] = [a0, a1, a2, a3]
        coeffs[deg] = cur

    def all_structs(l, r):
        if r - l < 4:
            return [[]]
        res = all_structs(l + 1, r)
        for j in range(l + 4, r + 1):
            for s1 in all_structs(l + 1, j - 1):
                for s2 in all_structs(j + 1, r):
                    res.append([(l, j)] + s1 + s2)
        return res

    for n in range(1, max_n + 1):
        structs = all_structs(0, n - 1)
        bf = Fraction(0)
        for code in range(4 ** n):
            s = [(code >> (2 * (n - 1 - i))) & 3 for i in range(n)]
            r_wt = Fraction(RN[4][s[0]], RD)
            for i in range(1, n):
                r_wt *= Fraction(RN[s[i - 1]][s[i]], RD)
            for pairs in structs:
                if direct_rules_ok(s, pairs):
                    bf += r_wt * (u_test ** len(pairs))
        bf /= (4 ** n)
        aut_val = coeffs[n].get(0, [Fraction(0)])[0]
        assert bf == aut_val, f"Series mismatch at n={n}: bf={bf}, aut={aut_val}"


def main():
    t0 = time.time()
    state_list, letter_trans, pair_trans, can_close, letter_fl, pair_fl = build_automaton(xor_reduce=True)
    t1 = time.time()
    L_float = solve_float(state_list, letter_trans, pair_trans, can_close)
    t2 = time.time()
    y_ext = verify_exact_integer(state_list, letter_trans, pair_trans, can_close, L_float)
    t3 = time.time()
    run_self_tests(state_list, letter_trans, pair_trans, can_close, letter_fl, pair_fl)
    t4 = time.time()

    print(
        f"States={len(state_list)}, Y_ext={y_ext / (1 << SCB):.6f}, "
        f"build={t1-t0:.2f}s float={t2-t1:.2f}s exact={t3-t2:.2f}s tests={t4-t3:.2f}s total={t4-t0:.2f}s"
    )
    print(json.dumps({"interval": ["0", f"{QN}/{QD}"]}))


if __name__ == "__main__":
    main()
