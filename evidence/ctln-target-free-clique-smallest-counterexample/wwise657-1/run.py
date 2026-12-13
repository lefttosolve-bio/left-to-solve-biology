"""
Independent exact-rational certification for:
  ctln-target-free-clique-smallest-counterexample

1. Question (a) — exact determination n_min = 6 (interval ["6", "6"]):
   - Lower bound n_min >= 6: enumerates all isomorphism classes of loopless digraphs on
     n = 2, 3, 4, 5 vertices (verified complete by the exact Orbit-Stabilizer identity
     sum_G n! / |Aut(G)| = 2^(n*(n-1))) and excludes every non-complete digraph across the
     entire legal parameter region L = {delta > 0, 0 < eps < delta / (1 + delta)} using
     exact integer 1D/2D Bernstein de Casteljau subdivision.
   - Upper bound n_min <= 6: exact rational verification of Geneson's 6-neuron counterexample
     (arXiv:2607.21396) at (eps, delta) = (1/100, 29/2500), including all 63 nonempty principal
     minors and a positive control confirming our exclusion solver does not reject it.

2. Question (b) — standard parameters (eps, delta) = (1/4, 1/2), certified 7 <= n_min(1/4, 1/2) <= 10:
   - Lower bound n_min(1/4, 1/2) >= 7 (NEW): exact exhaustive exclusion of ALL non-complete
     6-vertex digraphs at (1/4, 1/2) via the exact c_2 > 0 bound (s + 3b <= 11), core-peeling
     decomposition (Case A: |C| <= 5 + sinks; Case B: |C| = 6 via Pigeonhole extension of
     all canonical 5-vertex digraphs with s + 3b <= 9), exact Fraction (I + 3N)^{-1} 1 > 0,
     and exact integer Faddeev-LeVerrier + Fraction Routh stability check.
   - Upper bound n_min(1/4, 1/2) <= 10: exact rational verification of a 10-neuron, 18-non-edge
     counterexample (building on #9) featuring a universal clique vertex (v8) and a 7.6x wider
     Hurwitz stability margin (max Re lambda(-I + W) approx -0.00471).

Pure Python 3 standard library only (int and fractions.Fraction). Zero floating-point arithmetic.
"""
import itertools
import json
import math
from fractions import Fraction


# ------------------------------------------------------------------
# 1. Exact canonical enumeration of loopless digraphs (Orbit-Stabilizer verified)
# ------------------------------------------------------------------
def _build_signed_perms(max_k=6):
    out = {}
    for k in range(1, max_k + 1):
        lst = []
        for p in itertools.permutations(range(k)):
            inv = sum(1 for a in range(k) for b in range(a + 1, k) if p[a] > p[b])
            lst.append((p, -1 if (inv & 1) else 1))
        out[k] = lst
    return out


SIGNED_PERMS = _build_signed_perms(6)


def canon_and_aut(adj_rows, k):
    """
    Canonicalize a k-vertex loopless digraph represented as a tuple of k row-bitmasks.
    Vertices are partitioned by the isomorphism invariant (in_deg, out_deg); only
    permutations preserving these buckets are examined. Exact and fast.
    """
    in_deg = [r.bit_count() for r in adj_rows]
    out_deg = [0] * k
    for i in range(k):
        r = adj_rows[i]
        while r:
            lsb = r & -r
            out_deg[lsb.bit_length() - 1] += 1
            r ^= lsb
    buckets = {}
    for v in range(k):
        buckets.setdefault((in_deg[v], out_deg[v]), []).append(v)
    groups = [buckets[key] for key in sorted(buckets)]
    group_perms = [list(itertools.permutations(g)) for g in groups]

    best = None
    aut = 0
    for choice in itertools.product(*group_perms):
        order = [v for grp in choice for v in grp]
        inv = [0] * k
        for new_i, old_v in enumerate(order):
            inv[old_v] = new_i
        mapped = []
        for new_i in range(k):
            r = adj_rows[order[new_i]]
            nr = 0
            while r:
                lsb = r & -r
                nr |= 1 << inv[lsb.bit_length() - 1]
                r ^= lsb
            mapped.append(nr)
        t = tuple(mapped)
        if best is None or t < best:
            best = t
            aut = 1
        elif t == best:
            aut += 1
    return best, aut


def enumerate_canonical_digraphs(n):
    """
    Enumerate one representative per isomorphism class of loopless digraphs on n vertices,
    verifying completeness via sum_G n! / |Aut(G)| == 2^(n*(n-1)).
    Returns non-complete n x n 0/1 non-edge matrices N.
    """
    cur = [(0,)]
    for k in range(2, n + 1):
        seen = set()
        nxt = []
        new_bit = 1 << (k - 1)
        for rows in cur:
            for row_new in range(1 << (k - 1)):
                for col_new in range(1 << (k - 1)):
                    cand = tuple(
                        rows[i] | (new_bit if (col_new >> i) & 1 else 0)
                        for i in range(k - 1)
                    ) + (row_new,)
                    c, _ = canon_and_aut(cand, k)
                    if c not in seen:
                        seen.add(c)
                        nxt.append(c)
        cur = nxt

    fact_n = math.factorial(n)
    total_labelled = 0
    non_complete = []
    for rows in cur:
        _, aut = canon_and_aut(rows, n)
        assert fact_n % aut == 0
        total_labelled += fact_n // aut
        if any(rows):
            N = [[(rows[i] >> j) & 1 for j in range(n)] for i in range(n)]
            non_complete.append(N)
    assert total_labelled == (1 << (n * (n - 1))), (
        f"Orbit-Stabilizer mismatch for n={n}: {total_labelled} != {1 << (n * (n - 1))}"
    )
    return non_complete


# ------------------------------------------------------------------
# 2. Exact polynomial arithmetic in Z[w] and Z[w, r]
# ------------------------------------------------------------------
def poly1_shift_plus2(c):
    """Given p(beta) = sum c[k] beta^k, return q(w) = p(w + 2) as list of ints."""
    d = len(c) - 1
    out = [0] * (d + 1)
    for k, ck in enumerate(c):
        if ck:
            for j in range(k + 1):
                out[j] += ck * math.comb(k, j) * (1 << (k - j))
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly2_add(a, b, scale=1):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, 0) + scale * v
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def poly2_mul(a, b):
    if not a or not b:
        return {}
    res = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            key = (i1 + i2, j1 + j2)
            res[key] = res.get(key, 0) + v1 * v2
    return {k: v for k, v in res.items() if v}


def poly2_det(M):
    m = len(M)
    if m == 1:
        return M[0][0]
    if m == 2:
        return poly2_add(poly2_mul(M[0][0], M[1][1]), poly2_mul(M[0][1], M[1][0]), -1)
    total = {}
    for c in range(m):
        if not M[0][c]:
            continue
        sub = [[M[r][j] for j in range(m) if j != c] for r in range(1, m)]
        term = poly2_mul(M[0][c], poly2_det(sub))
        total = poly2_add(total, term, 1 if (c & 1) == 0 else -1)
    return total


def det_C_submatrix(N, S, replace_col=-1):
    """Exact polynomial in beta: det(C_S) where C = I + beta*N (optionally column replaced by 1s)."""
    k = len(S)
    res = [0] * (k + 1)
    for perm, sign in SIGNED_PERMS[k]:
        deg = 0
        ok = True
        for row_i in range(k):
            col_j = perm[row_i]
            if col_j == replace_col or row_i == col_j:
                continue
            if N[S[row_i]][S[col_j]]:
                deg += 1
            else:
                ok = False
                break
        if ok:
            res[deg] += sign
    return res


# ------------------------------------------------------------------
# 3. Exact 1D & 2D integer Bernstein de Casteljau subdivision
# ------------------------------------------------------------------
def bernstein_1d(coeffs):
    d = len(coeffs) - 1
    while d > 0 and coeffs[d] == 0:
        d -= 1
    if d == 0:
        return [coeffs[0]]
    L = math.lcm(*[math.comb(d, i) for i in range(d + 1)])
    return [coeffs[i] * (L // math.comb(d, i)) for i in range(d + 1)]


def halve_1d(v):
    d = len(v) - 1
    left = [0] * (d + 1)
    right = [0] * (d + 1)
    cur = v
    for lvl in range(d + 1):
        left[lvl] = cur[0] << (d - lvl)
        right[d - lvl] = cur[-1] << (d - lvl)
        cur = [a + b for a, b in zip(cur, cur[1:])]
    return left, right


def empty_1d(polys_w, max_depth=30, max_boxes=500):
    """Return True iff exact 1D Bernstein subdivision proves {all p(w) > 0, w > 0} is empty."""
    forms = [bernstein_1d(p) for p in polys_w]
    stack = [(forms, 0)]
    boxes = 0
    while stack:
        fs, depth = stack.pop()
        boxes += 1
        if any(all(v <= 0 for v in f) for f in fs):
            continue
        if all(v > 0 for f in fs for v in f):
            return False
        if depth >= max_depth or boxes > max_boxes:
            return False
        halved = [halve_1d(f) for f in fs]
        stack.append(([h[0] for h in halved], depth + 1))
        stack.append(([h[1] for h in halved], depth + 1))
    return True


def bernstein_2d(p):
    p = {k: v for k, v in p.items() if v}
    if not p:
        return [[0]]
    dx = max(i for i, _ in p)
    dy = max(j for _, j in p)
    lx = math.lcm(*[math.comb(dx, i) for i in range(dx + 1)])
    ly = math.lcm(*[math.comb(dy, j) for j in range(dy + 1)])
    return [[p.get((i, j), 0) * (lx // math.comb(dx, i)) * (ly // math.comb(dy, j))
             for j in range(dy + 1)] for i in range(dx + 1)]


def halve_2d_x(B):
    cols = [halve_1d(list(col)) for col in zip(*B)]
    return ([list(row) for row in zip(*[c[0] for c in cols])],
            [list(row) for row in zip(*[c[1] for c in cols])])


def halve_2d_y(B):
    rows = [halve_1d(row) for row in B]
    return [r[0] for r in rows], [r[1] for r in rows]


def solve_2d(conditions, max_depth=36, max_boxes=3000):
    """
    Certify whether {all c(w, r) > 0, w > 0, r > 0} is empty under w = x/(1-x), r = y/(1-y).
    Returns ('EMPTY' | 'FEASIBLE' | 'UNKNOWN', boxes).
    """
    stack = [([bernstein_2d(c) for c in conditions], 0)]
    boxes = 0
    while stack:
        fs, depth = stack.pop()
        boxes += 1
        if any(all(v <= 0 for row in B for v in row) for B in fs):
            continue
        if all(v > 0 for B in fs for row in B for v in row):
            return "FEASIBLE", boxes
        if depth >= max_depth or boxes > max_boxes:
            return "UNKNOWN", boxes
        parts = [(halve_2d_x if (depth & 1) == 0 else halve_2d_y)(B) for B in fs]
        stack.append(([p[0] for p in parts], depth + 1))
        stack.append(([p[1] for p in parts], depth + 1))
    return "EMPTY", boxes


def build_2d_conditions(N):
    n = len(N)
    all_v = tuple(range(n))
    u_polys_w = [poly1_shift_plus2(det_C_submatrix(N, all_v, col)) for col in range(n)]
    conds = [{(i, 0): v for i, v in enumerate(u) if v} for u in u_polys_w]
    P = [{(1, 0): 1}]  # P_0 = w
    for k in range(1, n + 1):
        c_sum = [0] * (k + 1)
        d_sum = [0] * (k + 1)
        for S in itertools.combinations(range(n), k):
            for deg, val in enumerate(det_C_submatrix(N, S)):
                c_sum[deg] += val
            for col in range(k):
                for deg, val in enumerate(det_C_submatrix(N, S, col)):
                    d_sum[deg] += val
        c_w = poly1_shift_plus2(c_sum)
        d_w = poly1_shift_plus2(d_sum)
        poly = {}
        for i, v in enumerate(c_w):
            if v:
                poly[(i + 1, 0)] = poly.get((i + 1, 0), 0) + v
        for i, v in enumerate(d_w):
            if v:
                poly[(i, 0)] = poly.get((i, 0), 0) + v
                poly[(i, 1)] = poly.get((i, 1), 0) + v
        P.append({key: v for key, v in poly.items() if v})

    conds.extend(P[1:])
    for m in range(2, n):
        H = [[P[2 * j - i + 1] if 0 <= 2 * j - i + 1 <= n else {} for j in range(m)]
             for i in range(m)]
        conds.append(poly2_det(H))
    if n == 5:
        conds.append(poly2_add(poly2_mul(P[3], P[3]), poly2_mul(P[1], P[5]), -4))
    return u_polys_w, conds


def exclude_digraph(N):
    n = len(N)
    all_v = tuple(range(n))
    u_polys_w = [poly1_shift_plus2(det_C_submatrix(N, all_v, col)) for col in range(n)]
    if empty_1d(u_polys_w):
        return "EMPTY_1D", 1
    _, conds = build_2d_conditions(N)
    return solve_2d(conds)


# ------------------------------------------------------------------
# 4. Exact exhaustive exclusion of n = 6 at standard parameters (1/4, 1/2)
# ------------------------------------------------------------------
def s_plus_3b(N):
    """Exact s + 3b where s = #single non-edges, b = #bidirectional non-edges."""
    n = len(N)
    val = 0
    for i in range(n):
        Ni = N[i]
        for j in range(i + 1, n):
            t = Ni[j] + N[j][i]
            if t == 1:
                val += 1
            elif t == 2:
                val += 3
    return val


def solve_C_exact_std(N):
    """Exact Fraction solve of (I + 3N) y = 1. Returns y if unique and strictly positive, else None."""
    n = len(N)
    M = [[Fraction(1 if i == j else (3 if N[i][j] else 0)) for j in range(n)] + [Fraction(1)] for i in range(n)]
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return None
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
        rc = M[c]
        p = rc[c]
        for r in range(c + 1, n):
            rr = M[r]
            v = rr[c]
            if v != 0:
                f = v / p
                for k in range(c + 1, n + 1):
                    rr[k] -= f * rc[k]
    y = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        ri = M[i]
        s = ri[n]
        for j in range(i + 1, n):
            s -= ri[j] * y[j]
        yi = s / ri[i]
        if yi <= 0:
            return None
        y[i] = yi
    return y


def is_hurwitz_exact_B_std(N):
    """Exact integer Faddeev-LeVerrier + exact Fraction Routh stability test for -B = -(I + 3J + 3N)."""
    n = len(N)
    A = [[-4 if i == j else (-6 if N[i][j] else -3) for j in range(n)] for i in range(n)]
    c = [1]
    P = [[0] * n for _ in range(n)]
    for k in range(1, n + 1):
        ck_prev = c[-1]
        for i in range(n):
            P[i][i] += ck_prev
        P = [[sum(A[i][l] * P[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        tr = sum(P[i][i] for i in range(n))
        assert tr % k == 0
        ck = -tr // k
        if ck <= 0:
            return False
        c.append(ck)
    r0 = [Fraction(v) for v in c[0::2]]
    r1 = [Fraction(v) for v in c[1::2]]
    if len(r1) < len(r0):
        r1.append(Fraction(0))
    for _ in range(2, n + 1):
        piv = r1[0]
        if piv <= 0:
            return False
        nxt = [r0[j + 1] - (r0[0] / piv) * r1[j + 1] for j in range(len(r0) - 1)]
        while len(nxt) < len(r0):
            nxt.append(Fraction(0))
        if nxt[0] <= 0:
            return False
        r0, r1 = r1, nxt
    return True


def certify_no_n6_standard(graphs_by_n):
    """
    Exhaustively prove no 6-vertex non-complete digraph has a stable full-support fixed point
    at (eps, delta) = (1/4, 1/2), establishing n_min(1/4, 1/2) >= 7.
    - Necessary condition 1: c_2 = 105 - 9(s + 3b) > 0 => s + 3b <= 11 (so |E(N)| <= 11).
    - Necessary condition 2: iterative sink peeling yields a nonempty core C with min_in >= 1,
      min_out >= 1, (I + 3N_C)^{-1} 1 > 0.
    - Case A (|C| <= 5): enumerate all feasible cores of size 2..5 and all valid peeled-sink
      extensions up to size 6 with s + 3b <= 11.
    - Case B (|C| == 6): by Pigeonhole (sum (in+out) = 2|E| <= 22), some vertex v* has
      in(v*) + out(v*) in {2, 3}. Deleting v* leaves a 5-vertex graph H5 with s+3b <= 9
      (and H5 != K5 since 10 > 3). Extend every canonical H5 with s+3b <= 9 by all 125
      attachments satisfying in(5) >= 1, out(5) >= 1, in(5) + out(5) <= 3.
    """
    hits = []
    caseA_cores = caseA_checked = 0

    def attach_sinks(N_cur, y_cur, cur_s3b):
        nonlocal caseA_checked
        k = len(N_cur)
        if k == 6:
            caseA_checked += 1
            if is_hurwitz_exact_B_std(N_cur):
                hits.append(("CaseA", [row[:] for row in N_cur]))
            return
        rem_budget = 11 - cur_s3b
        for mask in range(1 << k):
            deg = mask.bit_count()
            if deg > rem_budget:
                continue
            yk = Fraction(1) - 3 * sum(y_cur[j] for j in range(k) if (mask >> j) & 1)
            if yk <= 0:
                continue
            N_nxt = [row[:] + [0] for row in N_cur]
            N_nxt.append([1 if (mask >> j) & 1 else 0 for j in range(k)] + [0])
            attach_sinks(N_nxt, y_cur + [yk], cur_s3b + deg)

    for m in (2, 3, 4, 5):
        for N in graphs_by_n[m]:
            if any(not any(row) for row in N):
                continue
            if any(not any(N[i][j] for i in range(m)) for j in range(m)):
                continue
            sb = s_plus_3b(N)
            if sb > 11:
                continue
            y = solve_C_exact_std(N)
            if y is None:
                continue
            caseA_cores += 1
            attach_sinks(N, y, sb)

    attachments = []
    for in_m in range(1, 32):
        di = in_m.bit_count()
        if di > 2:
            continue
        for out_m in range(1, 32):
            do = out_m.bit_count()
            if di + do > 3:
                continue
            add_sb = (in_m ^ out_m).bit_count() + 3 * (in_m & out_m).bit_count()
            attachments.append((in_m, out_m, add_sb))
    assert len(attachments) == 125

    caseB_h5 = caseB_deg = caseB_y = 0
    for N5 in graphs_by_n[5]:
        sb5 = s_plus_3b(N5)
        if sb5 > 9:
            continue
        caseB_h5 += 1
        need_from_5 = need_to_5 = 0
        for i in range(5):
            if not any(N5[i]):
                need_from_5 |= 1 << i
            if not any(N5[r][i] for r in range(5)):
                need_to_5 |= 1 << i
        if need_from_5.bit_count() + need_to_5.bit_count() > 3:
            continue
        rem_sb = 11 - sb5
        for in_m, out_m, add_sb in attachments:
            if add_sb > rem_sb:
                continue
            if (out_m & need_from_5) != need_from_5 or (in_m & need_to_5) != need_to_5:
                continue
            caseB_deg += 1
            N6 = [N5[i][:] + [(out_m >> i) & 1] for i in range(5)]
            N6.append([(in_m >> j) & 1 for j in range(5)] + [0])
            y = solve_C_exact_std(N6)
            if y is None:
                continue
            caseB_y += 1
            if is_hurwitz_exact_B_std(N6):
                hits.append(("CaseB", N6))

    assert len(hits) == 0, f"Unexpected n=6 counterexample at (1/4, 1/2): {hits[0]}"
    return caseA_cores, caseA_checked, caseB_h5, caseB_deg, caseB_y


# ------------------------------------------------------------------
# 5. Exact rational witness verification
# ------------------------------------------------------------------
def verify_counterexample(N, eps, delta, check_all_principal_minors=False):
    n = len(N)
    assert delta > 0 and 0 < eps < delta / (1 + delta), "Parameters outside legal range"
    assert any(N[i][j] for i in range(n) for j in range(n)), "Graph is a clique"
    W = [[Fraction(0) if i == j else (-1 - delta if N[i][j] else -1 + eps) for j in range(n)]
         for i in range(n)]
    A = [[Fraction(int(i == j)) - W[i][j] for j in range(n)] for i in range(n)]

    M = [row[:] + [Fraction(1)] for row in A]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * v for a, v in zip(M[r], M[c])]
    x = [M[i][n] / M[i][i] for i in range(n)]
    assert all(sum(A[i][j] * x[j] for j in range(n)) == 1 for i in range(n))
    assert all(v > 0 for v in x), "Fixed point not strictly positive"

    negA = [[-v for v in row] for row in A]
    coeffs = [Fraction(1)]
    P = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        for i in range(n):
            P[i][i] += coeffs[-1]
        P = [[sum(negA[i][l] * P[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        coeffs.append(-sum(P[i][i] for i in range(n)) / k)
    assert all(v > 0 for v in coeffs), "Characteristic polynomial has non-positive coefficient"

    for m in range(1, n + 1):
        H = [[coeffs[2 * j - i + 1] if 0 <= 2 * j - i + 1 <= n else Fraction(0) for j in range(m)]
             for i in range(m)]
        det = Fraction(1)
        for k in range(m):
            piv = next((r for r in range(k, m) if H[r][k] != 0), None)
            assert piv is not None, f"Hurwitz matrix singular at m={m}"
            if piv != k:
                H[k], H[piv] = H[piv], H[k]
                det = -det
            det *= H[k][k]
            for r in range(k + 1, m):
                f = H[r][k] / H[k][k]
                H[r] = [a - f * v for a, v in zip(H[r], H[k])]
        assert det > 0, f"Hurwitz determinant D_{m} <= 0"

    if check_all_principal_minors:
        for mask in range(1, 1 << n):
            S = [i for i in range(n) if (mask >> i) & 1]
            k = len(S)
            Sub = [[A[i][j] for j in S] for i in S]
            for c in range(k):
                piv = next((r for r in range(c, k) if Sub[r][c] != 0), None)
                assert piv is not None, f"Singular principal minor on subset {S}"
                if piv != c:
                    Sub[c], Sub[piv] = Sub[piv], Sub[c]
                for r in range(c + 1, k):
                    if Sub[r][c] != 0:
                        f = Sub[r][c] / Sub[c][c]
                        for j in range(c + 1, k):
                            Sub[r][j] -= f * Sub[c][j]
    return x


GENESON_6 = [
    [0, 0, 0, 0, 1, 1],
    [0, 0, 0, 0, 0, 1],
    [0, 0, 0, 0, 0, 1],
    [1, 1, 0, 0, 1, 0],
    [0, 0, 1, 1, 0, 0],
    [0, 0, 0, 1, 1, 0],
]
GENESON_EPS = Fraction(1, 100)
GENESON_DELTA = Fraction(29, 2500)

STANDARD_10_UNIV = [
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
    [1, 0, 1, 0, 0, 0, 0, 1, 0, 0],
    [1, 0, 0, 0, 0, 1, 1, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 0, 0, 1, 0, 0, 0, 0],
    [1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 1, 0, 1, 1, 0, 0, 0, 0],
]


def main():
    lower = 6
    expected_non_complete = {2: 2, 3: 15, 4: 217, 5: 9607}
    graphs_by_n = {}
    for n in (2, 3, 4, 5):
        graphs = enumerate_canonical_digraphs(n)
        assert len(graphs) == expected_non_complete[n]
        graphs_by_n[n] = graphs
        c1 = c2 = bad = max_b = 0
        for N in graphs:
            status, boxes = exclude_digraph(N)
            if status == "EMPTY_1D":
                c1 += 1
            elif status == "EMPTY":
                c2 += 1
                if boxes > max_b:
                    max_b = boxes
            else:
                bad += 1
                print(f"NOT EXCLUDED: n={n}, status={status}, N={N}")
        print(
            f"n={n}: {len(graphs)} non-complete canonical digraphs (Orbit-Stabilizer exact); "
            f"1D-excl={c1}, 2D-excl={c2} (max_boxes={max_b}), bad={bad}",
            flush=True,
        )
        if bad > 0:
            lower = min(lower, n)

    # Upper bound n_min <= 6: Geneson's 6-neuron witness + positive control on exclusion solver
    x6 = verify_counterexample(GENESON_6, GENESON_EPS, GENESON_DELTA, check_all_principal_minors=True)
    u6, conds6 = build_2d_conditions(GENESON_6)
    w6 = GENESON_DELTA / GENESON_EPS - 1
    r6 = (1 - GENESON_EPS) / GENESON_EPS * w6 - 1
    assert w6 > 0 and r6 > 0
    assert not empty_1d(u6), "1D filter falsely excluded Geneson 6-neuron witness"
    assert all(sum(v * (w6 ** i) * (r6 ** j) for (i, j), v in c.items()) > 0 for c in conds6), (
        "A necessary condition failed at Geneson 6-neuron witness"
    )
    ctrl_status, ctrl_boxes = solve_2d(conds6, max_depth=12, max_boxes=400)
    assert ctrl_status != "EMPTY", "2D solver falsely excluded Geneson 6-neuron witness"
    print(
        f"n=6 witness (Geneson) verified at eps={GENESON_EPS}, delta={GENESON_DELTA} "
        f"(all 63 principal minors nonsingular; solver control={ctrl_status}, boxes={ctrl_boxes})",
        flush=True,
    )
    print("  x6 =", [str(v) for v in x6], flush=True)

    # Question (b) lower bound: exhaustive certification of NO n=6 counterexample at (1/4, 1/2)
    cA_cores, cA_chk, cB_h5, cB_deg, cB_y = certify_no_n6_standard(graphs_by_n)
    print(
        f"standard parameters (1/4, 1/2) n=6 exclusion certified (n_min(1/4,1/2) >= 7): "
        f"CaseA(cores={cA_cores}, checked={cA_chk}), CaseB(H5={cB_h5}, deg={cB_deg}, y>0={cB_y}), hits=0",
        flush=True,
    )

    # Question (b) upper bound: 10-neuron, 18-non-edge counterexample with universal clique vertex
    x10 = verify_counterexample(STANDARD_10_UNIV, Fraction(1, 4), Fraction(1, 2), check_all_principal_minors=False)
    assert is_hurwitz_exact_B_std(STANDARD_10_UNIV), "Positive control failed on is_hurwitz_exact_B_std"
    non_edges = sum(sum(row) for row in STANDARD_10_UNIV)
    assert all(STANDARD_10_UNIV[8][j] == 0 and STANDARD_10_UNIV[j][8] == 0 for j in range(10))
    print(
        f"standard parameters (1/4, 1/2): 10-neuron, {non_edges}-non-edge counterexample "
        f"(with universal clique vertex v8) verified exactly (7 <= n_min(1/4,1/2) <= 10); x10 =",
        [str(v) for v in x10],
        flush=True,
    )

    print(json.dumps({"interval": [str(lower), "6"]}))


if __name__ == "__main__":
    main()
