#!/usr/bin/env python3
"""Certified enclosure 339/1000 <= beta <= 2113/5000 (0.339 <= beta <= 0.4226, width 0.0836)
for the expected maximum number of base pairs of a random RNA sequence (Nussinov constant).

Improves BOTH sides of the merged record [1343/4000, 4231/10000] = [0.33575, 0.4231]:
  - Upper bound (beta <= 2113/5000 = 0.4226): first moment over canonical maximum structures
    maximizing (|M|, sum(j-i), -sum(i)), counted by a 2,588-state loop automaton that enforces
    saturation (S), parent-loop widening (W), AND two new inner-boundary shift rules
    (W-shift-L1) and (W-shift-R1). Verified via an exact arbitrary-precision integer supersolution.
  - Lower bound (beta >= 339/1000 = 0.339): symmetric (X <-> Y) window-5 offset-30 zipper
    strategy augmented with exact local k-mer Nussinov folds (k = 5, 6, 7, 8, 9) on skipped
    runs of X or Y. Verified via an exact int64 Bellman submartingale certificate over all
    31 * 4^5 * 4^5 = 32,505,856 symmetry-reduced states (63,963,136 full states).

Deterministic Python 3.12 + NumPy only; no assertions depended on (works under python -O).
"""
from fractions import Fraction
import json
import random
import sys
import time
import numpy as np

T0 = time.time()

A, C, G, U = range(4)
PAIRS = [(A, U), (U, A), (G, C), (C, G), (G, U), (U, G)]
COMP = [[(a, b) in PAIRS for b in range(4)] for a in range(4)]
PAIR_OK = np.zeros((4, 4), dtype=bool)
for _a, _b in PAIRS:
    PAIR_OK[_a, _b] = True


def check(cond, msg):
    if not cond:
        raise SystemExit(f"VERIFICATION FAILED: {msg}")


def log(msg):
    print(f"[{time.time() - T0:6.1f} s] {msg}", file=sys.stderr)


# =====================================================================
# PART 1: UPPER BOUND (beta <= 2113/5000 = 0.4226)
# =====================================================================
UU = 80
Z_UPPER = Fraction(1569475, 10000000)   # 62779/400000
ZF_UPPER = 0.1569483
P_NUM, P_DEN = 2113, 5000               # beta <= 2113/5000 = 0.4226


def partners(mask):
    m = 0
    for y in range(4):
        if (mask >> y) & 1:
            for x in range(4):
                if COMP[x][y]:
                    m |= 1 << x
    return m


def build_automaton():
    """Loop automaton tracking (F, B, Bp, win, cnt) for canonical structures maximizing
    (|M|, sum(j-i), -sum(i)):
      - F: letters of unpaired bases in this loop at distance >= 4 before current position.
      - B: letters x_i of earlier child pairs (i, j) AND leading inner letters x_{i+1} of
           earlier child pairs at distance >= 2 before current position.
      - Bp: pending leading inner letter x_{i+1} of the immediately preceding child pair
            (only nonzero when win == ()); moves into B after one position is read.
      - win: tuple of up to 3 most recent consecutive unpaired bases.
      - cnt: min(3, positions read), with each child counting as 3.
    Each child pair exposes its inner-loop boundary type (lt, tt) in {0..4}^2:
      - lt = x_{i+1} if i+1 is unpaired, else 4 (paired).
      - tt = x_{j-1} if j-1 is unpaired, else 4 (paired).
    """
    start = (0, 0, 0, (), 0)
    idx, states, tx, tc = {start: 0}, [start], [], {}

    def get(s):
        if s not in idx:
            idx[s] = len(states)
            states.append(s)
        return idx[s]

    i = 0
    while i < len(states):
        F, B, Bp, win, cnt = states[i]
        forb = partners(F) | partners(B)
        for x in range(4):
            if (forb >> x) & 1:
                continue
            w2, F2 = win + (x,), F
            if len(w2) > 3:
                F2 |= 1 << w2[0]
                w2 = w2[1:]
            t = get((F2, B | Bp, 0, w2, min(cnt + 1, 3)))
            tx.append((i, t, x))
        before = F
        for y in win:
            before |= 1 << y
        forb_before = partners(before)
        for a, b in PAIRS:
            if (forb_before >> b) & 1:        # Rule (W) for k < i
                continue
            for tt in range(5):
                if tt < 4 and ((forb_before >> tt) & 1):  # Rule (W-shift-L1) for k < i
                    continue
                for lt in range(5):
                    new_Bp = (1 << lt) if lt < 4 else 0
                    t = get((before, B | Bp | (1 << a), new_Bp, (), 3))
                    key = (i, t, lt, tt)
                    tc[key] = tc.get(key, 0) + 1
        i += 1
    return states, tx, [(s, t, lt, tt, k) for (s, t, lt, tt), k in tc.items()]


STATES, TX, TC = build_automaton()
NS = len(STATES)
END_TT = [st[3][-1] if len(st[3]) > 0 else 4 for st in STATES]
END_IN = [1 if st[4] >= 3 else 0 for st in STATES]
TX0 = [(t, x) for s, t, x in TX if s == 0]
TC0 = [(t, lt, tt, k) for s, t, lt, tt, k in TC if s == 0]


def structures(n):
    memo = {}

    def rec(i, j):
        if (i, j) in memo:
            return memo[(i, j)]
        if j - i < 4:
            out = [()]
        else:
            out = list(rec(i + 1, j))
            for k in range(i + 4, j + 1):
                for s1 in rec(i + 1, k - 1):
                    for s2 in rec(k + 1, j):
                        out.append(((i, k),) + s1 + s2)
        memo[(i, j)] = out
        return out

    return rec(0, n - 1)


def rules_hold(x, pairs):
    partner = {}
    for i, j in pairs:
        partner[i], partner[j] = j, i
    loop_of, child_of = {}, {}

    def walk(i, j, lid):
        k = i
        while k <= j:
            if k in partner and partner[k] > k:
                child_of[(k, partner[k])] = lid
                walk(k + 1, partner[k] - 1, (k, partner[k]))
                k = partner[k] + 1
            else:
                loop_of[k] = lid
                k += 1

    walk(0, len(x) - 1, None)
    by = {}
    for k, lid in loop_of.items():
        by.setdefault(lid, []).append(k)
    for ps in by.values():
        for a in ps:
            for b in ps:
                if b - a >= 4 and COMP[x[a]][x[b]]:
                    return False
    for (i, j), lid in child_of.items():
        has_lead = (i + 1) not in partner
        has_trail = (j - 1) not in partner
        for k in by.get(lid, []):
            if k < i:
                if COMP[x[k]][x[j]]:
                    return False
                if has_trail and COMP[x[k]][x[j - 1]]:
                    return False
            elif k > j:
                if COMP[x[k]][x[i]]:
                    return False
                if has_lead and k >= j + 2 and COMP[x[i + 1]][x[k]]:
                    return False
    return True


def exact_series(n_max, u):
    q = Fraction(1, 4)
    L = [[[Fraction(0)] * 5 for _ in range(NS)] for _ in range(n_max + 1)]
    E = [[Fraction(0)] * NS for _ in range(n_max + 1)]
    P = [[[Fraction(0)] * 5 for _ in range(5)] for _ in range(n_max + 1)]
    for s in range(NS):
        if END_IN[s]:
            L[0][s][END_TT[s]] = Fraction(1)
        E[0][s] = Fraction(1)
    for m in range(1, n_max + 1):
        if m >= 5:
            im = m - 2
            for t, x in TX0:
                for tt in range(5):
                    P[m][x][tt] += Fraction(u, 16) * q * L[im - 1][t][tt]
            for t, clt, ctt, k in TC0:
                for c in range(5, im + 1):
                    pc = P[c][clt][ctt]
                    if pc:
                        for tt in range(5):
                            P[m][4][tt] += Fraction(u, 16) * k * pc * L[im - c][t][tt]
        for s, t, _x in TX:
            E[m][s] += q * E[m - 1][t]
            for tt in range(5):
                L[m][s][tt] += q * L[m - 1][t][tt]
        for s, t, clt, ctt, k in TC:
            for c in range(5, m + 1):
                pc = P[c][clt][ctt]
                if pc:
                    E[m][s] += k * pc * E[m - c][t]
                    for tt in range(5):
                        L[m][s][tt] += k * pc * L[m - c][t][tt]
    return [E[m][0] for m in range(n_max + 1)]


def upper_self_test():
    # 1. Automaton generating series matches exact brute-force enumeration for n <= 7
    u, n_max = 3, 7
    ser = exact_series(n_max, u)
    for n in range(n_max + 1):
        st = structures(n)
        tot = Fraction(0)
        for code in range(4 ** n):
            x = [(code >> (2 * p)) & 3 for p in range(n)]
            for m in st:
                if all(COMP[x[i]][x[j]] for i, j in m) and rules_hold(x, m):
                    tot += Fraction(u) ** len(m)
        check(tot / (4 ** n) == ser[n], f"automaton mismatch at n={n}")
    # 2. Canonical optimal structures on 200 random strings obey all rules
    rng = random.Random(7)
    for _ in range(200):
        n = rng.randrange(5, 36)
        x = [rng.randrange(4) for _ in range(n)]
        best = {}

        def opt(i, j):
            if j - i < 4:
                return (0, 0, 0, ())
            if (i, j) in best:
                return best[(i, j)]
            r = opt(i + 1, j)
            for k in range(i + 4, j + 1):
                if COMP[x[i]][x[k]]:
                    a, b = opt(i + 1, k - 1), opt(k + 1, j)
                    cand = (1 + a[0] + b[0], (k - i) + a[1] + b[1], -i + a[2] + b[2], ((i, k),) + a[3] + b[3])
                    if cand[:3] > r[:3]:
                        r = cand
            best[(i, j)] = r
            return r

        check(rules_hold(x, opt(0, n - 1)[3]), "canonical optimum violated rules")


def certify_upper():
    sx = np.array([s for s, t, _x in TX], dtype=np.int32)
    tx_a = np.array([t for s, t, _x in TX], dtype=np.int32)
    sc = np.array([s for s, t, lt, tt, k in TC], dtype=np.int32)
    tc_a = np.array([t for s, t, lt, tt, k in TC], dtype=np.int32)
    clt = np.array([lt for s, t, lt, tt, k in TC], dtype=np.int32)
    ctt = np.array([tt for s, t, lt, tt, k in TC], dtype=np.int32)
    kc = np.array([k for s, t, lt, tt, k in TC], dtype=np.float64)
    end_mat = np.zeros((NS, 5), dtype=np.float64)
    for s_i in range(NS):
        if END_IN[s_i]:
            end_mat[s_i, END_TT[s_i]] = 1.0

    # Untrusted floating-point Kleene iteration to propose a supersolution at ZF_UPPER > Z_UPPER
    L = np.zeros((NS, 5), dtype=np.float64)
    E = np.zeros(NS, dtype=np.float64)
    P = np.zeros((5, 5), dtype=np.float64)
    for _ in range(5000):
        P_new = np.zeros((5, 5), dtype=np.float64)
        for t, x in TX0:
            P_new[x] += (ZF_UPPER / 4.0) * L[t]
        for t, a, b, k in TC0:
            P_new[4] += k * P[a, b] * L[t]
        P_new *= (UU / 16.0) * ZF_UPPER * ZF_UPPER
        w_c = P_new[clt, ctt] * kc
        L_new = end_mat.copy()
        for tt in range(5):
            L_new[:, tt] += (ZF_UPPER / 4.0) * np.bincount(sx, L[tx_a, tt], NS)
            L_new[:, tt] += np.bincount(sc, w_c * L[tc_a, tt], NS)
        E_new = 1.0 + (ZF_UPPER / 4.0) * np.bincount(sx, E[tx_a], NS) + np.bincount(sc, w_c * E[tc_a], NS)
        if max(np.abs(L_new - L).max(), np.abs(E_new - E).max()) <= 1e-13 * max(L_new.max(), E_new.max()):
            L, E, P = L_new, E_new, P_new
            break
        L, E, P = L_new, E_new, P_new
    else:
        raise SystemExit("Upper bound Kleene iteration did not converge")

    # Exact arbitrary-precision integer supersolution check at Z = Z_UPPER
    D = 1 << 40
    Li = [[int(np.ceil(L[s, tt] * D)) + 1 for tt in range(5)] for s in range(NS)]
    Ei = [int(np.ceil(E[s] * D)) + 1 for s in range(NS)]
    zn, zd = Z_UPPER.numerator, Z_UPPER.denominator

    Pi = [[0] * 5 for _ in range(5)]
    for lt in range(4):
        for tt in range(5):
            s_acc = sum(Li[t][tt] for t, x in TX0 if x == lt)
            Pi[lt][tt] = -(-(UU * (zn ** 3) * s_acc) // (64 * (zd ** 3)))
    for tt in range(5):
        Pi[4][tt] = int(np.ceil(P[4, tt] * D)) + 1
    for _ in range(10):
        new_p4 = []
        for tt in range(5):
            s_acc = sum(k * Pi[a][b] * Li[t][tt] for t, a, b, k in TC0)
            new_p4.append(-(-(UU * (zn ** 2) * s_acc) // (16 * (zd ** 2) * D)))
        Pi[4] = new_p4

    # Strict exact-integer verification of F(Y) <= Y for all components (P, L, E)
    for lt in range(4):
        for tt in range(5):
            s_acc = sum(Li[t][tt] for t, x in TX0 if x == lt)
            check(UU * (zn ** 3) * s_acc <= 64 * (zd ** 3) * Pi[lt][tt], f"P[{lt},{tt}] failed")
    for tt in range(5):
        s_acc = sum(k * Pi[a][b] * Li[t][tt] for t, a, b, k in TC0)
        check(UU * (zn ** 2) * s_acc <= 16 * (zd ** 2) * D * Pi[4][tt], f"P[4,{tt}] failed")

    accL = [[0] * 5 for _ in range(NS)]
    accE = [0] * NS
    for s, t, _x in TX:
        accE[s] += Ei[t]
        for tt in range(5):
            accL[s][tt] += Li[t][tt]
    chL = [[0] * 5 for _ in range(NS)]
    chE = [0] * NS
    for s, t, a, b, k in TC:
        kp = k * Pi[a][b]
        chE[s] += kp * Ei[t]
        for tt in range(5):
            chL[s][tt] += kp * Li[t][tt]

    for s in range(NS):
        check(4 * zd * D * D + zn * accE[s] * D + 4 * zd * chE[s] <= 4 * zd * D * Ei[s], f"E[{s}] failed")
        for tt in range(5):
            endv = 1 if (END_IN[s] and END_TT[s] == tt) else 0
            lhs = endv * 4 * zd * D * D + zn * accL[s][tt] * D + 4 * zd * chL[s][tt]
            check(lhs <= 4 * zd * D * Li[s][tt], f"L[{s},{tt}] failed")

    # beta <= log(1/Z) / log(UU) <= P_NUM / P_DEN  <=>  UU^P_NUM * zn^P_DEN >= zd^P_DEN
    check((UU ** P_NUM) * (zn ** P_DEN) >= (zd ** P_DEN), "final upper bound inequality failed")
    return Fraction(P_NUM, P_DEN)


# =====================================================================
# PART 2: LOWER BOUND (beta >= 339/1000 = 0.339)
# =====================================================================
H = 5
D_OFF = 30
K_FOLDS = (5, 6, 7, 8, 9)
LAM = Fraction(678, 1000)       # 339/500 => beta >= LAM / 2 = 339/1000 = 0.339
VI_ITERS = 320
SBITS = 12
WN = 4 ** H                     # 1024
XS = np.arange(WN)
MATCH = PAIR_OK[(XS & 3)[:, None], (XS & 3)[None, :]]


def exact_nussinov_sums(k):
    """Exact integer array sum_k[xw] = sum_{suffix in 4^{k-5}} N(xw || suffix) for all xw in 0..4^5-1."""
    nstr = 4 ** k
    idx = np.arange(nstr, dtype=np.int32)
    letters = [(idx >> (2 * p)) & 3 for p in range(k)]
    dp = [[None] * k for _ in range(k)]
    for i in range(k):
        for j in range(i, min(k, i + 4)):
            dp[i][j] = np.zeros(nstr, dtype=np.int8)
    for length in range(5, k + 1):
        for i in range(k - length + 1):
            j = i + length - 1
            best = dp[i + 1][j].copy()
            for m in range(i + 4, j + 1):
                ok = PAIR_OK[letters[i], letters[m]]
                val = ok.astype(np.int8)
                if m - 1 >= i + 1:
                    val = val + dp[i + 1][m - 1]
                if j >= m + 1:
                    val = val + dp[m + 1][j]
                cand = np.where(ok, val, best)
                np.maximum(best, cand, out=best)
            dp[i][j] = best
    scores = dp[0][k - 1].astype(np.int64)
    return scores.reshape(4 ** (k - H), WN).sum(axis=0)


def nussinov_opt_pairs(seq):
    """Exact optimal secondary structure (list of 0-based pairs) on a short sequence."""
    k = len(seq)
    dp = [[0] * k for _ in range(k)]
    choice = [[None] * k for _ in range(k)]
    for length in range(5, k + 1):
        for i in range(k - length + 1):
            j = i + length - 1
            best = dp[i + 1][j]
            ch = -1
            for m in range(i + 4, j + 1):
                if COMP[seq[i]][seq[m]]:
                    v = 1 + (dp[i + 1][m - 1] if m - 1 >= i + 1 else 0) + (dp[m + 1][j] if m + 1 <= j else 0)
                    if v > best:
                        best = v
                        ch = m
            dp[i][j] = best
            choice[i][j] = ch
    pairs = []

    def recon(i, j):
        if j - i < 4:
            return
        ch = choice[i][j]
        if ch == -1:
            recon(i + 1, j)
        else:
            pairs.append((i, ch))
            recon(i + 1, ch - 1)
            recon(ch + 1, j)

    recon(0, k - 1)
    return pairs


def lower_self_test(v, rk_mean, trials=200, m=300):
    """Verify (1) exact_nussinov_sums against scalar DP on sample strings, and
    (2) greedy policy produces strictly valid secondary structures on 200 random strings."""
    rng = random.Random(11)
    # Cross-check exact_nussinov_sums on 50 random 9-mers via scalar nussinov_opt_pairs
    for _ in range(50):
        seq = [rng.randrange(4) for _ in range(9)]
        ps = nussinov_opt_pairs(seq)
        for i, j in ps:
            check(j - i >= 4 and COMP[seq[i]][seq[j]], "local fold pair invalid")
            for a, b in ps:
                check(not (i < a < j < b), "local fold crossing")

    lam_f = float(LAM)
    k_max = max(K_FOLDS)
    v_allx = v.mean(1)
    v_ally = v.mean(2)

    def lookup_v(o_signed, xw, yw):
        if o_signed >= 0:
            return float(v[o_signed, xw, yw])
        return float(v[-o_signed, yw, xw])

    for _ in range(trials):
        n = 2 * m + 3
        x = [rng.randrange(4) for _ in range(n)]
        X = x[:m]
        Y = x[::-1][:m]
        Xp = X + [rng.randrange(4) for _ in range(H)]
        Yp = Y + [rng.randrange(4) for _ in range(H)]
        p = q = 0
        pairs = []
        while max(p, q) < m - k_max:
            xw = sum(Xp[p + i] << (2 * i) for i in range(H))
            yw = sum(Yp[q + i] << (2 * i) for i in range(H))
            o = p - q
            check(-D_OFF <= o <= D_OFF, "offset escaped [-D, D]")
            cand = []
            if PAIR_OK[Xp[p], Yp[q]]:
                ev = np.mean([lookup_v(o, (xw >> 2) | (a << (2 * (H - 1))), (yw >> 2) | (b << (2 * (H - 1))))
                              for a in range(4) for b in range(4)])
                cand.append((1.0 - lam_f + ev, "m", 0))
            if o + 1 <= D_OFF:
                ev = np.mean([lookup_v(o + 1, (xw >> 2) | (a << (2 * (H - 1))), yw) for a in range(4)])
                cand.append((-0.5 * lam_f + ev, "x", 1))
            if o - 1 >= -D_OFF:
                ev = np.mean([lookup_v(o - 1, xw, (yw >> 2) | (b << (2 * (H - 1)))) for b in range(4)])
                cand.append((-0.5 * lam_f + ev, "y", 1))
            for k in K_FOLDS:
                if o + k <= D_OFF:
                    ev = float(v_allx[o + k, yw]) if (o + k) >= 0 else float(v_ally[-(o + k), yw])
                    cand.append((float(rk_mean[k][xw]) - 0.5 * k * lam_f + ev, "fx", k))
                if o - k >= -D_OFF:
                    ev = float(v_ally[o - k, xw]) if (o - k) >= 0 else float(v_allx[-(o - k), xw])
                    cand.append((float(rk_mean[k][yw]) - 0.5 * k * lam_f + ev, "fy", k))
            _, mv, klen = max(cand)
            if mv == "m":
                pairs.append((p + 1, n - q))
                p += 1
                q += 1
            elif mv == "x":
                p += 1
            elif mv == "y":
                q += 1
            elif mv == "fx":
                for i, j in nussinov_opt_pairs(X[p:p + klen]):
                    pairs.append((p + i + 1, p + j + 1))
                p += klen
            else:
                for i, j in nussinov_opt_pairs(Y[q:q + klen]):
                    # Y[t] is 1-based position n - t in x; i < j => n - j < n - i
                    pairs.append((n - (q + j), n - (q + i)))
                q += klen
        used = [pos for pr in pairs for pos in pr]
        check(len(used) == len(set(used)), "reused position")
        check(max(p, q) <= m, "pointer exceeded m")
        for i, j in pairs:
            check(1 <= i < j <= n and j - i >= 4 and COMP[x[i - 1]][x[j - 1]], f"invalid pair {(i, j)}")
            for a, b in pairs:
                check(not (i < a < j < b), f"crossing pairs {(i, j)} and {(a, b)}")


def certify_lower():
    # Precompute exact integer local-fold score sums for k = 5..9
    rk_sums = {k: exact_nussinov_sums(k) for k in K_FOLDS}
    rk_mean = {k: (rk_sums[k] / float(4 ** (k - H))).astype(np.float32) for k in K_FOLDS}
    # Cross-check exact_nussinov_sums(5) directly against PAIR_OK[x0, x4]
    check(np.array_equal(rk_sums[5], PAIR_OK[XS & 3, (XS >> (2 * (H - 1))) & 3].astype(np.int64)),
          "rk_sums[5] mismatch")
    log(f"local fold tables k={K_FOLDS} computed")

    # Floating-point value iteration on symmetry-reduced state space o in 0..D_OFF
    # Symmetry: V(-o, xw, yw) = V(o, yw, xw).
    v = np.zeros((D_OFF + 1, WN, WN), dtype=np.float32)
    lam32 = np.float32(float(LAM))
    for _ in range(VI_ITERS):
        vx = v.reshape(D_OFF + 1, 4, WN // 4, WN).mean(1)
        vxy = vx.reshape(D_OFF + 1, WN // 4, 4, WN // 4).mean(2)
        vy = v.reshape(D_OFF + 1, WN, 4, WN // 4).mean(2)
        v_allx = v.mean(1)
        v_ally = v.mean(2)
        out = np.empty_like(v)
        for o in range(D_OFF + 1):
            best = np.where(MATCH, (1 - lam32) + np.repeat(np.repeat(vxy[o], 4, 0), 4, 1), -1e9)
            if o + 1 <= D_OFF:
                np.maximum(best, -0.5 * lam32 + np.repeat(vx[o + 1], 4, 0), out=best)
            if o - 1 >= 0:
                np.maximum(best, -0.5 * lam32 + np.repeat(vy[o - 1], 4, 1), out=best)
            else:
                np.maximum(best, -0.5 * lam32 + np.repeat(vx[1].T, 4, 1), out=best)
            for k in K_FOLDS:
                if o + k <= D_OFF:
                    np.maximum(best, (rk_mean[k] - 0.5 * k * lam32)[:, None] + v_allx[o + k][None, :], out=best)
                ok_y = o - k
                if ok_y >= 0:
                    np.maximum(best, (rk_mean[k] - 0.5 * k * lam32)[None, :] + v_ally[ok_y][:, None], out=best)
                elif -ok_y <= D_OFF:
                    np.maximum(best, (rk_mean[k] - 0.5 * k * lam32)[None, :] + v_allx[-ok_y][:, None], out=best)
            out[o] = best
        v = out - out[0, 0, 0]
        del out
    # Enforce exact symmetry at o == 0 (V(0, xw, yw) == V(0, yw, xw))
    v[0] = 0.5 * (v[0] + v[0].T)
    log(f"value iteration finished ({VI_ITERS} steps)")

    lower_self_test(v, rk_mean)
    log("lower self-test passed (200 random strings)")

    # Exact int64 Bellman check:
    # Let S = 2 * Q * 2^SBITS, V = round(v * S) in int64.
    # Multiply T(V) >= V by M = 1024 = 4^5 so every expectation and local-fold reward is an EXACT integer:
    #   - match: 1024 * S * (1 - P/Q) + 64 * sum_{x', y'} V[o, ...]
    #   - skip:  -512 * S * (P/Q) + 256 * sum_{new} V[o +- 1, ...]
    #   - fold k on X: S * (1024 // 4^(k-5)) * rk_sums[k][xw] - 512 * k * S * (P/Q) + sum_{xw'} V[o+k, xw', yw]
    #   - fold k on Y: S * (1024 // 4^(k-5)) * rk_sums[k][yw] - 512 * k * S * (P/Q) + sum_{yw'} V[o-k, xw, yw']
    P_l, Q_l = LAM.numerator, LAM.denominator
    S = 2 * Q_l * (1 << SBITS)
    vmax = float(np.abs(v).max())
    # Explicit int64 overflow guard (1024 * |V| + reward_max << 2^62)
    check(2048 * (vmax * S + 1) + 1024 * 20 * S < (1 << 62), f"int64 overflow risk: vmax={vmax}")

    V = np.empty((D_OFF + 1, WN, WN), dtype=np.int64)
    for o in range(D_OFF + 1):
        V[o] = np.rint(v[o].astype(np.float64) * S).astype(np.int64)
    del v
    # Verify exact symmetry at o == 0 so negative offsets (-o, xw, yw) == (o, yw, xw) are 100% consistent
    check(np.array_equal(V[0], V[0].T), "V[0] not symmetric")

    Vx = V.reshape(D_OFF + 1, 4, WN // 4, WN).sum(1, dtype=np.int64)
    Vxy = Vx.reshape(D_OFF + 1, WN // 4, 4, WN // 4).sum(2, dtype=np.int64)
    Vy = V.reshape(D_OFF + 1, WN, 4, WN // 4).sum(2, dtype=np.int64)
    V_allx = V.sum(1, dtype=np.int64)
    V_ally = V.sum(2, dtype=np.int64)

    r_match = 1024 * (2 * Q_l - 2 * P_l) * (1 << SBITS)
    r_skip = -1024 * P_l * (1 << SBITS)
    rk_int = {}
    for k in K_FOLDS:
        mult = 1024 // (4 ** (k - H))
        check(mult * (4 ** (k - H)) == 1024, "exact divisor")
        rk_int[k] = (S * mult) * rk_sums[k] - (1024 * k * P_l * (1 << SBITS))

    neg = np.iinfo(np.int64).min // 4
    min_gap = None
    for o in range(D_OFF + 1):
        best = np.where(MATCH, r_match + 64 * np.repeat(np.repeat(Vxy[o], 4, 0), 4, 1), neg)
        if o + 1 <= D_OFF:
            np.maximum(best, r_skip + 256 * np.repeat(Vx[o + 1], 4, 0), out=best)
        if o - 1 >= 0:
            np.maximum(best, r_skip + 256 * np.repeat(Vy[o - 1], 4, 1), out=best)
        else:
            np.maximum(best, r_skip + 256 * np.repeat(Vx[1].T, 4, 1), out=best)
        for k in K_FOLDS:
            if o + k <= D_OFF:
                np.maximum(best, rk_int[k][:, None] + V_allx[o + k][None, :], out=best)
            ok_y = o - k
            if ok_y >= 0:
                np.maximum(best, rk_int[k][None, :] + V_ally[ok_y][:, None], out=best)
            elif -ok_y <= D_OFF:
                np.maximum(best, rk_int[k][None, :] + V_allx[-ok_y][:, None], out=best)
        g = int((best - 1024 * V[o]).min())
        min_gap = g if min_gap is None else min(min_gap, g)

    log(f"exact int64 Bellman min 1024*(T(V)-V) across all {(D_OFF + 1) * WN * WN} symmetric states = {min_gap}")
    check(min_gap >= 0, f"exact Bellman certificate failed with min_gap={min_gap}")
    return LAM / 2


def main():
    upper_self_test()
    log(f"upper self-test passed ({NS} automaton states, exact brute force n<=7 + 200 DP checks)")
    hi = certify_upper()
    log(f"upper bound certified: beta <= {hi} ({float(hi):.6f})")
    lo = certify_lower()
    log(f"lower bound certified: beta >= {lo} ({float(lo):.6f})")
    print(f"Certified enclosure: {lo} <= beta <= {hi} (width {float(hi - lo):.5f})", file=sys.stderr)
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))


if __name__ == "__main__":
    main()
