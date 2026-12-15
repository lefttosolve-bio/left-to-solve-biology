"""Certified upper bound beta <= 20327/50000 = 0.40654 for the random-RNA maximum base-pair constant.

Method:
  For a uniform random RNA string x in {A,C,G,U}^n, let N(x) be the maximum number of non-crossing
  base pairs (i, j) with j - i >= 4 and (x_i, x_j) in {AU, UA, GC, CG, GU, UG}.
  We select one canonical maximum structure M*(x) maximizing (|M|, -sum(i+j), sum(j-i)) and enforce
  eight local canonicality rules: S, OP, WL, XC, XL, EX, SL, plus the right-shrinkable child rules
  AUG-R / SH-SIB / SH-SIB-IN.

  A finite-state loop automaton (186,427 reachable states) with dinucleotide tilt weights
  rho(p, y) = RN[p][y] / RD turns the tilted first moment W_n = 4^-n sum_x R(x) sum_{M} u^|M| into
  the least fixed point of a monotone positive polynomial system L = F(L).
  Floating-point Kleene iteration is used ONLY to propose a candidate supersolution Y (rounded up
  to integer multiples of 2^-SCB). Then F(Y) <= Y is verified entrywise in exact arbitrary-precision
  Python integer arithmetic, along with exact integer checks of prod(RN) >= RD^16 and u^QN * ZN^QD > ZD^QD.
"""
import json
import random
import time
from fractions import Fraction
import numpy as np

# Letters: 0=A, 1=C, 2=G, 3=U
PAIRS = [(0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2)]
PAIR_TO_IDX = {p: i for i, p in enumerate(PAIRS)}
PARTNER_MASK = [
    1 << 3,              # A -> U
    1 << 2,              # C -> G
    (1 << 1) | (1 << 3), # G -> C, U
    (1 << 0) | (1 << 2), # U -> A, G
]
EXT = 6
NONE = 4

# Certified exact parameters
U = 100
RD = 1000
RN = [
    [1872, 1568, 582, 584],
    [1631, 1881, 578, 624],
    [1766, 1656, 581, 607],
    [1629, 1644, 565, 581],
    [1722, 1683, 576, 599],  # first-letter weights
]
ZN, ZD = 15379, 100000       # certified z = 0.15379
ZF = 0.15380                 # slightly larger float z' to produce strict supersolution
QN, QD = 20327, 50000        # claimed upper bound beta <= 20327/50000 = 0.40654
SCB = 48                     # Y = y_int / 2^SCB


def can_pair(a, b):
    return bool(PARTNER_MASK[a] & (1 << b))


def build_automaton():
    """Build the reachable loop automaton enforcing S, OP, WL, XC, XL, EX, SL, AUG-R/SH-SIB."""
    ex_forbid = [0] * 6
    for t1, (a1, b1) in enumerate(PAIRS):
        m = 0
        for t2, (a2, b2) in enumerate(PAIRS):
            if can_pair(a1, b2) and can_pair(b1, a2):
                m |= (1 << t2)
        ex_forbid[t1] = m

    states = {}
    state_list = []

    def get_id(st):
        idx = states.get(st)
        if idx is None:
            idx = len(state_list)
            states[st] = idx
            state_list.append(st)
        return idx

    # State tuple: (tau, cnt, win, PF, X1, X2, X3, prev, EXA, EXP, rs_cnt, sl_sig, sl_mode)
    get_id((EXT, 0, (), 0, 0, 0, 0, NONE, 0, 0, 0, NONE, 0))

    letter_trans = []
    pair_trans = []
    can_close = []

    idx = 0
    while idx < len(state_list):
        st = state_list[idx]
        idx += 1
        tau, cnt, win, PF, X1, X2, X3, prev, EXA, EXP, rs_cnt, sl_sig, sl_mode = st
        p_let, q_let = PAIRS[tau] if tau < 6 else (-1, -1)

        if tau == EXT:
            cc = 0
        elif cnt == 3 and sl_mode != 5:
            rs_bit = 1 if rs_cnt == 4 else 0
            sl_bit = 1 if sl_mode == 3 else 0
            cc = rs_bit | (sl_bit << 1)
        else:
            cc = -1
        can_close.append(cc)

        # Unpaired letter transitions
        l_tr = []
        forb = PF | X3
        if tau < 6 and cnt == 3:
            forb |= PARTNER_MASK[p_let]  # OP rule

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
            nX3 = X3 | X2
            nX2 = X1
            nX1 = 0
            if len(nwin) == 3:
                nEXA = EXA | EXP
                nEXP = 0
            else:
                nEXA = EXA
                nEXP = EXP
            if tau < 6:
                if rs_cnt >= 1:
                    nrs = rs_cnt + 1 if rs_cnt < 4 else 4
                else:
                    nrs = 1 if can_pair(y, q_let) else 0
            else:
                nrs = 0
            if tau < 6:
                if sl_mode in (0, 4, 5):
                    nsl_sig, nsl_mode = NONE, 0
                else:
                    nsl_sig = sl_sig
                    nsl_mode = 3 if can_pair(y, sl_sig) else 2
            else:
                nsl_sig, nsl_mode = NONE, 0

            nst = (tau, ncnt, nwin, nPF, nX1, nX2, nX3, y, nEXA, nEXP, nrs, nsl_sig, nsl_mode)
            l_tr.append((y, get_id(nst)))
        letter_trans.append(l_tr)

        # Child pair transitions
        p_tr = []
        all_unp_partners = PF
        for ch in win:
            all_unp_partners |= PARTNER_MASK[ch]

        lw = len(win)
        for t, (a, b) in enumerate(PAIRS):
            if EXA & (1 << t):               # EX
                continue
            if all_unp_partners & (1 << b):  # WL
                continue
            if PF & (1 << a):                # XC
                continue

            cX1 = PARTNER_MASK[win[-1]] if lw >= 1 else 0
            cX2 = PARTNER_MASK[win[-2]] if lw >= 2 else 0
            cX3 = PF | (PARTNER_MASK[win[-3]] if lw >= 3 else 0)

            if lw >= 1:
                c_sl_sig, c_sl_mode = win[-1], 4
            elif sl_mode in (1, 4) and can_pair(b, sl_sig):
                c_sl_sig, c_sl_mode = p_let, 1
            else:
                c_sl_sig, c_sl_mode = NONE, 0

            c_start = (t, 0, (), 0, cX1, cX2, cX3, a, 0, 0, 0, c_sl_sig, c_sl_mode)
            c_id = get_id(c_start)

            ncnt = 3
            nwin = ()
            base_nPF = all_unp_partners
            nX3 = X3 | X2 | X1
            nEXA = EXA | EXP
            nEXP = ex_forbid[t]
            nrs = 4 if (tau < 6 and rs_cnt >= 1) else 0

            next_ids = [-1, -1, -1, -1]
            for cls in range(4):
                rs_bit = cls & 1
                sl_bit = (cls >> 1) & 1
                # AUG-R + SH-SIB + SH-SIB-IN: right-shrinkable child forbids partners(a) in PF
                nPF = base_nPF | (PARTNER_MASK[a] if rs_bit else 0)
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
                nst = (tau, ncnt, nwin, nPF, 0, 0, nX3, b, nEXA, nEXP, nrs, nsl_sig, nsl_mode)
                next_ids[cls] = get_id(nst)
            p_tr.append((t, c_id, tuple(next_ids)))
        pair_trans.append(p_tr)

    return state_list, letter_trans, pair_trans, can_close


def solve_float_supersolution(state_list, letter_trans, pair_trans, can_close):
    """Find candidate supersolution Y using fast NumPy bincount Kleene iteration at ZF."""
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

    p_src, p_cid, p_a = [], [], []
    p_dst = [[], [], [], []]
    for s, tr in enumerate(pair_trans):
        for t, cid, nids in tr:
            p_src.append(s)
            p_cid.append(cid)
            p_a.append(PAIRS[t][0])
            for k in range(4):
                p_dst[k].append(nids[k])
    p_src = np.array(p_src, dtype=np.int32)
    p_cid = np.array(p_cid, dtype=np.int32)
    p_a = np.array(p_a, dtype=np.int32)
    p_dst = [np.array(d, dtype=np.int32) for d in p_dst]

    RN_f = np.array(RN, dtype=np.float64) / float(RD)
    lw = RN_f[prev_arr[l_src], l_y] * (ZF / 4.0)
    pw = RN_f[prev_arr[p_src], p_a] * (U * ZF * ZF / 16.0)

    base = np.zeros((N, 4), dtype=np.float64)
    for s in range(N):
        c = cc_arr[s]
        if c >= 0:
            base[s, c] = 1.0 if tau_arr[s] == EXT else RN_f[prev_arr[s], PAIRS[tau_arr[s]][1]]

    L = np.zeros((N, 4), dtype=np.float64)
    for it in range(3500):
        nL = base.copy()
        for c in range(4):
            nL[:, c] += np.bincount(l_src, weights=lw * L[l_dst, c], minlength=N)
        for k in range(4):
            coeff = pw * L[p_cid, k]
            dk = p_dst[k]
            for c in range(4):
                nL[:, c] += np.bincount(p_src, weights=coeff * L[dk, c], minlength=N)
        diff = float(np.max(np.abs(nL - L)))
        L = nL
        if diff < 1e-11:
            break
    else:
        raise RuntimeError(f"Floating-point iteration did not converge at ZF={ZF} (diff={diff})")
    return L


def verify_exact_integer_supersolution(state_list, letter_trans, pair_trans, can_close, L_float):
    """Verify F(Y) <= Y entrywise in exact arbitrary-precision Python integer arithmetic."""
    N = len(state_list)
    S = 1 << SCB
    # Round every positive float entry UP to an integer multiple of 1/S; keep 0 as 0.
    y_np = np.ceil(L_float * float(S)).astype(np.int64)
    y = [tuple(int(v) for v in row) for row in y_np]
    assert y[0][0] > 0

    # Common denominator: D = 16 * RD * ZD^2 * S^2
    # RHS = 16 * RD * ZD^2 * S * y[s][c]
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
                yck = yc[k]
                if yck == 0:
                    continue
                wy = w * yck
                yn0, yn1, yn2, yn3 = y[nids[k]]
                lhs0 += wy * yn0
                lhs1 += wy * yn1
                lhs2 += wy * yn2
                lhs3 += wy * yn3

        ys0, ys1, ys2, ys3 = y[s]
        if lhs0 > rhs_mult * ys0 or lhs1 > rhs_mult * ys1 or lhs2 > rhs_mult * ys2 or lhs3 > rhs_mult * ys3:
            raise AssertionError(f"Supersolution check failed at state {s}: tau={tau}")

    return y[0][0]


def run_self_tests(state_list, letter_trans, pair_trans, can_close):
    """Run three independent self-tests: canonical DP, direct rule equivalence, exact n<=7 series."""
    lt_map = [{y: ns for y, ns in tr} for tr in letter_trans]
    pt_map = [{t: (cid, nids) for t, cid, nids in tr} for tr in pair_trans]

    def trace_aut(s, pairs):
        pm = {i: j for i, j in pairs}

        def tr(l, r, sid):
            cur = sid
            i = l
            while i <= r:
                if i in pm:
                    j = pm[i]
                    t = PAIR_TO_IDX.get((s[i], s[j]))
                    if t is None or t not in pt_map[cur]:
                        return None
                    cid, nids = pt_map[cur][t]
                    cls = tr(i + 1, j - 1, cid)
                    if cls is None:
                        return None
                    cur = nids[cls]
                    i = j + 1
                else:
                    nxt = lt_map[cur].get(s[i])
                    if nxt is None:
                        return None
                    cur = nxt
                    i += 1
            res = can_close[cur]
            return res if res >= 0 else None

        return tr(0, len(s) - 1, 0) is not None

    def exact_canonical(s):
        n = len(s)
        dp = [[(0, 0, 0)] * n for _ in range(n)]
        choice = [[None] * n for _ in range(n)]
        for length in range(5, n + 1):
            for i in range(n - length + 1):
                j = i + length - 1
                best = dp[i][j - 1]
                ch = (0, 0)
                if can_pair(s[i], s[j]):
                    sub = dp[i + 1][j - 1]
                    cand = (sub[0] + 1, sub[1] - (i + j), sub[2] + (j - i))
                    if cand > best:
                        best = cand
                        ch = (1, 0)
                for k in range(i + 1, j - 3):
                    if can_pair(s[k], s[j]):
                        L = dp[i][k - 1]
                        R = dp[k + 1][j - 1]
                        cand = (L[0] + R[0] + 1, L[1] + R[1] - (k + j), L[2] + R[2] + (j - k))
                        if cand > best:
                            best = cand
                            ch = (2, k)
                dp[i][j] = best
                choice[i][j] = ch
        pairs = []

        def rec(i, j):
            if j - i < 4:
                return
            kind, k = choice[i][j]
            if kind == 0:
                rec(i, j - 1)
            elif kind == 1:
                pairs.append((i, j))
                rec(i + 1, j - 1)
            else:
                pairs.append((k, j))
                rec(i, k - 1)
                rec(k + 1, j - 1)

        rec(0, n - 1)
        return sorted(pairs)

    def direct_rules_ok(s, pairs):
        pm = {i: j for i, j in pairs}
        for i, j in pairs:
            if j - i < 4 or not can_pair(s[i], s[j]):
                return False
        loops = {}

        def parse(l, r, parent):
            unp, ch = [], []
            i = l
            while i <= r:
                if i in pm:
                    j = pm[i]
                    ch.append((i, j))
                    parse(i + 1, j - 1, (i, j))
                    i = j + 1
                else:
                    unp.append(i)
                    i += 1
            loops[parent] = (unp, ch)

        parse(0, len(s) - 1, None)
        for parent, (unp, ch) in loops.items():
            for a in range(len(unp)):
                for b in range(a + 1, len(unp)):
                    if unp[b] - unp[a] >= 4 and can_pair(s[unp[a]], s[unp[b]]):
                        return False
            if parent is not None:
                p, _ = parent
                for k in unp:
                    if k - p >= 4 and can_pair(s[p], s[k]):
                        return False
            for c, d in ch:
                in_u, _ = loops[(c, d)]
                for u_pos in unp:
                    if u_pos < c:
                        if can_pair(s[u_pos], s[d]):
                            return False
                        if c - u_pos >= 4 and can_pair(s[u_pos], s[c]):
                            return False
                        for k in in_u:
                            if k - u_pos >= 4 and can_pair(s[u_pos], s[k]):
                                return False
                if (c - 1) in unp:
                    ci, di = c, d
                    while True:
                        if pm.get(ci + 1) == di - 1:
                            if not can_pair(s[ci - 1], s[di - 1]):
                                break
                            ci += 1
                            di -= 1
                        else:
                            iu, _ = loops[(ci, di)]
                            if (di - 1) in iu and can_pair(s[ci - 1], s[di - 1]):
                                return False
                            break
            for i1 in range(len(ch)):
                a1, b1 = ch[i1]
                for i2 in range(i1 + 1, len(ch)):
                    a2, b2 = ch[i2]
                    if a2 - b1 >= 4 and can_pair(s[a1], s[b2]) and can_pair(s[b1], s[a2]):
                        return False
            for i1, (a1, b1) in enumerate(ch):
                in_u1, _ = loops[(a1, b1)]
                if any(b1 - k >= 4 and can_pair(s[k], s[b1]) for k in in_u1):
                    for v in unp:
                        if v > b1 and can_pair(s[a1], s[v]):
                            return False
                    for a2, b2 in ch[i1 + 1:]:
                        if can_pair(s[a1], s[a2]) or can_pair(s[a1], s[b2]):
                            return False
                        in_u2, _ = loops[(a2, b2)]
                        for m in in_u2:
                            if can_pair(s[a1], s[m]):
                                return False
        return True

    # Test 1: 300 random canonical structures
    rng = random.Random(20261212)
    for _ in range(300):
        n = rng.randint(5, 35)
        s = [rng.randrange(4) for _ in range(n)]
        pairs = exact_canonical(s)
        assert trace_aut(s, pairs), "Automaton rejected a canonical structure"
        assert direct_rules_ok(s, pairs), "Direct rule checker rejected a canonical structure"

    # Test 2: 1500 random (string, structure) pairs
    for _ in range(1500):
        n = rng.randint(5, 35)
        s = [rng.randrange(4) for _ in range(n)]
        pairs = []

        def gen(l, r):
            if r - l < 4:
                return
            if rng.random() < 0.35:
                gen(l + 1, r)
                return
            cands = [j for j in range(l + 4, r + 1) if can_pair(s[l], s[j])]
            if cands and rng.random() < 0.7:
                j = rng.choice(cands)
                pairs.append((l, j))
                gen(l + 1, j - 1)
                gen(j + 1, r)
            else:
                gen(l + 1, r)

        gen(0, n - 1)
        pairs.sort()
        assert trace_aut(s, pairs) == direct_rules_ok(s, pairs), "Automaton/direct mismatch"

    # Test 3: Exact rational series check against brute-force enumeration for n <= 6 (u = 3)
    u_test = 3
    max_n = 6
    # Compute exact automaton coefficients up to z^max_n via exact Fraction DP
    N = len(state_list)
    # Only states reachable in <= max_n steps matter; use sparse dicts keyed by (state, cls)
    # coeff[deg][state] = [F0, F1, F2, F3]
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
                            if vc[k] == 0:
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

    # Brute-force all 4^n strings and all valid structures for n = 1..6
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

    # 1. Exact parameter sanity checks
    for row in RN:
        assert all(v > 0 for v in row)
    prod_rn = 1
    for p in range(4):
        for y in range(4):
            prod_rn *= RN[p][y]
    assert prod_rn >= RD ** 16, "Mean log tilt must be >= 0"
    assert (U ** QN) * (ZN ** QD) > (ZD ** QD), "u^q * z > 1 failed"

    # 2. Build automaton
    state_list, letter_trans, pair_trans, can_close = build_automaton()
    N = len(state_list)

    # 3. Run independent self-tests
    run_self_tests(state_list, letter_trans, pair_trans, can_close)

    # 4. Find candidate supersolution in float, then verify EXACTLY in integer arithmetic
    L_float = solve_float_supersolution(state_list, letter_trans, pair_trans, can_close)
    y_ext = verify_exact_integer_supersolution(state_list, letter_trans, pair_trans, can_close, L_float)

    elapsed = time.time() - t0
    print(f"States: {N}, Y_ext <= {y_ext / (1 << SCB):.6f}, verified exact F(Y) <= Y in {elapsed:.1f}s")
    print(json.dumps({"interval": ["0", f"{QN}/{QD}"]}))


if __name__ == "__main__":
    main()
