"""Certified enclosure for Left to Solve: sirs-nonmonotone-saturated-incidence-four-limit-cycles.

Builds on PR lefttosolve-bio/left-to-solve-biology#75 (thijsmissiaen-1), which certified
that the maximum weak-focus multiplicity of an endemic equilibrium in the Lu-Huang-Ruan-Yu
SIRS model with nonmonotone saturated incidence k*I*S/(1+b*I+a*I^2) is EXACTLY 3.
This submission re-runs that certified computation and adds an independent cross-check of
the order-three witness and the exact factorisation identities.

Proves the maximum weak-focus multiplicity is EXACTLY 3:
  1. Lower bound >= 3 via 2D interval-Krawczyk (mpmath.iv, 60 dps) at the witness
     p0=7/100, q0=1/50, D0*~0.923464812277374, k*~0.0100960428944309, where
     L1=L2=0 and L3<0 (a weak focus of multiplicity 3, hence 3 small limit cycles).
  2. Upper bound <= 3 via exact Q-polynomial factorisations, exact q-resultants
     R12_true (18 terms) and R13_true (134 terms), and a certified covering of
     the entire biologically feasible Hopf manifold B by nine charts, so no
     witness with L1=L2=L3=0 and L4!=0 (multiplicity 4) can exist.
Outputs `{"interval": ["3", "3"]}` on the last line of stdout.
"""
import json
import sys
import time
from fractions import Fraction

import numpy as np
from mpmath import iv, mp

U_EPS = 2.0 ** -53


def log(msg):
    print(msg, file=sys.stderr, flush=True)


# --- 1. Exact multivariate polynomial arithmetic over Q ---
class MPoly:
    __slots__ = ("nvars", "terms")

    def __init__(self, terms=None, nvars=4):
        self.nvars = nvars
        self.terms = {e: c for e, c in terms.items() if c != 0} if terms else {}

    @classmethod
    def const(cls, c, nvars=4):
        c = Fraction(c)
        return cls({(0,) * nvars: c}, nvars) if c != 0 else cls({}, nvars)

    @classmethod
    def var(cls, idx, nvars=4):
        e = [0] * nvars
        e[idx] = 1
        return cls({tuple(e): Fraction(1)}, nvars)

    def __add__(self, other):
        if not isinstance(other, MPoly):
            other = MPoly.const(other, self.nvars)
        res = dict(self.terms)
        for e, c in other.terms.items():
            nv = res.get(e, Fraction(0)) + c
            if nv == 0:
                res.pop(e, None)
            else:
                res[e] = nv
        return MPoly(res, self.nvars)

    __radd__ = __add__

    def __neg__(self):
        return MPoly({e: -c for e, c in self.terms.items()}, self.nvars)

    def __sub__(self, other):
        return self + (-other if isinstance(other, MPoly) else MPoly.const(-Fraction(other), self.nvars))

    def __rsub__(self, other):
        return MPoly.const(other, self.nvars) - self

    def __mul__(self, other):
        if not isinstance(other, MPoly):
            c = Fraction(other)
            return MPoly({}, self.nvars) if c == 0 else MPoly({e: v * c for e, v in self.terms.items()}, self.nvars)
        res, n = {}, self.nvars
        for e1, c1 in self.terms.items():
            for e2, c2 in other.terms.items():
                e = tuple(e1[i] + e2[i] for i in range(n))
                nv = res.get(e, Fraction(0)) + c1 * c2
                if nv == 0:
                    res.pop(e, None)
                else:
                    res[e] = nv
        return MPoly(res, n)

    __rmul__ = __mul__

    def __pow__(self, p):
        res, base = MPoly.const(1, self.nvars), self
        while p > 0:
            if p & 1:
                res = res * base
            p >>= 1
            if p:
                base = base * base
        return res

    def eval_pt(self, vals):
        tot = Fraction(0)
        for e, c in self.terms.items():
            t = c
            for i, pw in enumerate(e):
                if pw:
                    t *= vals[i] ** pw
            tot += t
        return tot


def poly1_div(a, b):
    rem = {k: v for k, v in a.items() if v != 0}
    db, lb, q = max(b), b[max(b)], {}
    while rem and max(rem) >= db:
        dr = max(rem)
        fac, dq = rem[dr] / lb, dr - db
        q[dq] = q.get(dq, Fraction(0)) + fac
        for k, v in b.items():
            nk = k + dq
            nv = rem.get(nk, Fraction(0)) - fac * v
            if nv == 0:
                rem.pop(nk, None)
            else:
                rem[nk] = nv
    return q, rem


def poly1_resultant(f, g):
    df, dg = max(f), max(g)
    n, zero = df + dg, f[df] - f[df]
    M = [[zero] * n for _ in range(n)]
    for i in range(dg):
        for k, v in f.items():
            M[i][i + df - k] = v
    for i in range(df):
        for k, v in g.items():
            M[dg + i][i + dg - k] = v

    def det(mat):
        m = len(mat)
        if m == 1:
            return mat[0][0]
        if m == 2:
            return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
        tot = zero
        for c in range(m):
            v = mat[0][c]
            if (isinstance(v, MPoly) and not v.terms) or (not isinstance(v, MPoly) and v == 0):
                continue
            sub = [[mat[r][j] for j in range(m) if j != c] for r in range(1, m)]
            term = v * det(sub)
            tot = tot + term if c % 2 == 0 else tot - term
        return tot

    return det(M)


# --- 2. Exact omega^2-parity Poincare-Lyapunov recursion ---
def _rot_mat(deg):
    m = deg + 1
    M = [[Fraction(0)] * m for _ in range(m)]
    for j in range(m):
        if deg - j > 0:
            M[j + 1][j] -= Fraction(deg - j)
        if j > 0:
            M[j - 1][j] += Fraction(j)
    return M


def _rref_solve(A, rhs):
    m = len(A)
    aug = [list(A[r]) + [rhs[r]] for r in range(m)]
    pivots, row = [], 0
    for col in range(m):
        piv = next((r for r in range(row, m) if aug[r][col] != 0), None)
        if piv is None:
            continue
        aug[row], aug[piv] = aug[piv], aug[row]
        pv = aug[row][col]
        aug[row] = [x / pv for x in aug[row]]
        for r in range(m):
            if r != row and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[row][c] for c in range(m + 1)]
        pivots.append((row, col))
        row += 1
    x = [Fraction(0)] * m
    for r, c in pivots:
        x[c] = aug[r][m]
    return x


def _build_hom_solvers(max_deg):
    solvers = {}
    for k in range(3, max_deg + 1):
        M, m = _rot_mat(k), k + 1
        if k % 2 == 1:
            cols = [_rref_solve(M, [Fraction(1 if r == j else 0) for r in range(m)]) for j in range(m)]
            solvers[k] = ("odd", [[cols[j][i] for j in range(m)] for i in range(m)])
        else:
            half = k // 2
            binom = [Fraction(1)]
            for j in range(1, half + 1):
                binom.append(binom[-1] * Fraction(half - j + 1, j))
            A = [[M[r][j] if j < m else (-binom[r // 2] if r % 2 == 0 else Fraction(0))
                  for j in range(1, m + 1)] for r in range(m)]
            cols = [_rref_solve(A, [Fraction(1 if r == j else 0) for r in range(m)]) for j in range(m)]
            H_inv = [[Fraction(0)] * m] + [[cols[j][i] for j in range(m)] for i in range(m - 1)]
            solvers[k] = ("even", H_inv, [cols[j][m - 1] for j in range(m)])
    return solvers


def compute_sirs_Lhat(max_focus=3):
    p, q, D0, k = (MPoly.var(i, 4) for i in range(4))
    mu, a = 1 + q - p, p * D0 + k
    D2 = 1 - (1 + p) * D0 - k
    w2 = D0 * (k * mu - (p ** 2) * D0)
    P_terms = [(2, 0, 1, -D2), (2, 1, 0, MPoly.const(-1, 4)), (3, 0, 1, -D2)]
    Q_terms = [
        (2, 0, 2, a * D2 - k * D2 - k * q * a + a * (p * a - k)),
        (2, 1, 1, a + p * a - k),
        (3, 0, 2, a * D2 + k * q * D2 - p * a * D2),
        (3, 1, 1, -p * D2),
    ]
    w2_pows = [MPoly.const(1, 4), w2, w2 * w2, w2 * w2 * w2]
    solvers = _build_hom_solvers(2 * max_focus + 2)
    zero = MPoly({}, 4)
    H, Lhats = {2: [MPoly.const(Fraction(1, 2), 4), zero, MPoly.const(Fraction(1, 2), 4)]}, []

    for deg in range(3, 2 * max_focus + 3):
        R = [zero] * (deg + 1)
        for is_q, terms in ((False, P_terms), (True, Q_terms)):
            for d, j2, eT, coeff in terms:
                hdeg = deg - d + 1
                if hdeg < 2:
                    continue
                for j1, hpoly in enumerate(H[hdeg]):
                    mult = j1 if is_q else (hdeg - j1)
                    if mult == 0 or not hpoly.terms:
                        continue
                    j = (j1 - 1 + j2) if is_q else (j1 + j2)
                    diff = (2 * deg - 5 + (j % 2)) - (2 * hdeg - 4 - (j1 % 2) + eT)
                    assert diff >= 0 and diff % 2 == 0
                    R[j] = R[j] - (hpoly * (coeff * mult)) * w2_pows[diff // 2]
        sol = solvers[deg]
        if sol[0] == "odd":
            H[deg] = [sum((R[j] * sol[1][i][j] for j in range(deg + 1) if sol[1][i][j] != 0 and R[j].terms), zero) for i in range(deg + 1)]
        else:
            H[deg] = [sum((R[j] * sol[1][i][j] for j in range(deg + 1) if sol[1][i][j] != 0 and R[j].terms), zero) for i in range(deg + 1)]
            Lhats.append(sum((R[j] * sol[2][j] for j in range(deg + 1) if sol[2][j] != 0 and R[j].terms), zero))
    return Lhats, H, P_terms, Q_terms, w2


def self_verify_lyapunov(Lhats, H, P_terms, Q_terms, w2):
    pt = (Fraction(1, 5), Fraction(1, 10), Fraction(1, 2), Fraction(1, 4))
    mp.dps = 50
    w2v = w2.eval_pt(pt)
    assert w2v > 0
    w = mp.sqrt(mp.mpf(w2v.numerator) / mp.mpf(w2v.denominator))
    def ev(poly):
        v = poly.eval_pt(pt)
        return mp.mpf(v.numerator) / mp.mpf(v.denominator)
    P_num = [(d, j, ev(c) / (w ** e)) for d, j, e, c in P_terms]
    Q_num = [(d, j, ev(c) / (w ** e)) for d, j, e, c in Q_terms]
    H_num = {deg: [ev(c) / (w ** (2 * deg - 4 - (j % 2))) for j, c in enumerate(cs)] for deg, cs in H.items()}
    L_num = [ev(Lhats[m]) / (w ** (4 * m + 3)) for m in range(len(Lhats))]
    for deg in range(3, 9):
        res = [mp.mpf(0)] * (deg + 1)
        for j, c in enumerate(H_num[deg]):
            if deg - j > 0:
                res[j + 1] -= (deg - j) * c
            if j > 0:
                res[j - 1] += j * c
        for is_q, terms in ((False, P_num), (True, Q_num)):
            for d, j2, cT in terms:
                hd = deg - d + 1
                if hd < 2:
                    continue
                for j1, ch in enumerate(H_num[hd]):
                    mult = j1 if is_q else (hd - j1)
                    if mult:
                        res[(j1 - 1 + j2) if is_q else (j1 + j2)] += mult * ch * cT
        if deg % 2 == 0:
            half, b = deg // 2, 1
            for r in range(half + 1):
                res[2 * r] -= L_num[half - 2] * b
                b = b * (half - r) // (r + 1)
        assert max(abs(v) for v in res) < mp.mpf("1e-42")


# --- 3. Part 1: Lower bound >= 3 (2D Interval-Krawczyk, 60 dps) ---
def _eval_mpoly(poly, vals, zero_fn, num_fn):
    tot = zero_fn(0)
    for e, c in poly.terms.items():
        t = num_fn(c.numerator) / num_fn(c.denominator)
        for i, pw in enumerate(e):
            if pw:
                t *= vals[i] ** pw
        tot += t
    return tot


def _partial_mpoly(poly, var_idx):
    dt = {}
    for e, c in poly.terms.items():
        if e[var_idx] > 0:
            ne = list(e)
            ne[var_idx] -= 1
            dt[tuple(ne)] = c * e[var_idx]
    return MPoly(dt, poly.nvars)


def certify_lower_bound_3(L1, L2, L3):
    mp.dps = iv.dps = 60
    p0, q0 = mp.mpf(7) / 100, mp.mpf(1) / 50
    d10, d1k, d20, d2k = _partial_mpoly(L1, 2), _partial_mpoly(L1, 3), _partial_mpoly(L2, 2), _partial_mpoly(L2, 3)
    d0, kv = mp.mpf("0.923465"), mp.mpf("0.010096")
    for _ in range(12):
        pt = (p0, q0, d0, kv)
        f1, f2 = _eval_mpoly(L1, pt, mp.mpf, mp.mpf), _eval_mpoly(L2, pt, mp.mpf, mp.mpf)
        j11, j12 = _eval_mpoly(d10, pt, mp.mpf, mp.mpf), _eval_mpoly(d1k, pt, mp.mpf, mp.mpf)
        j21, j22 = _eval_mpoly(d20, pt, mp.mpf, mp.mpf), _eval_mpoly(d2k, pt, mp.mpf, mp.mpf)
        det = j11 * j22 - j12 * j21
        d0 -= (j22 * f1 - j12 * f2) / det
        kv -= (-j21 * f1 + j11 * f2) / det

    rad = mp.mpf("1e-25")
    p_iv, q_iv = iv.mpf(7) / 100, iv.mpf(1) / 50
    c_d0, c_k = iv.mpf(d0), iv.mpf(kv)
    B_d0, B_k = iv.mpf([d0 - rad, d0 + rad]), iv.mpf([kv - rad, kv + rad])
    pt = (p0, q0, d0, kv)
    j11, j12 = _eval_mpoly(d10, pt, mp.mpf, mp.mpf), _eval_mpoly(d1k, pt, mp.mpf, mp.mpf)
    j21, j22 = _eval_mpoly(d20, pt, mp.mpf, mp.mpf), _eval_mpoly(d2k, pt, mp.mpf, mp.mpf)
    det = j11 * j22 - j12 * j21
    C = [[iv.mpf(j22 / det), iv.mpf(-j12 / det)], [iv.mpf(-j21 / det), iv.mpf(j11 / det)]]
    fc1, fc2 = _eval_mpoly(L1, (p_iv, q_iv, c_d0, c_k), iv.mpf, iv.mpf), _eval_mpoly(L2, (p_iv, q_iv, c_d0, c_k), iv.mpf, iv.mpf)
    J11, J12 = _eval_mpoly(d10, (p_iv, q_iv, B_d0, B_k), iv.mpf, iv.mpf), _eval_mpoly(d1k, (p_iv, q_iv, B_d0, B_k), iv.mpf, iv.mpf)
    J21, J22 = _eval_mpoly(d20, (p_iv, q_iv, B_d0, B_k), iv.mpf, iv.mpf), _eval_mpoly(d2k, (p_iv, q_iv, B_d0, B_k), iv.mpf, iv.mpf)
    dx = iv.mpf([-rad, rad])
    K_d0 = c_d0 - (C[0][0] * fc1 + C[0][1] * fc2) + ((iv.mpf(1) - C[0][0] * J11 - C[0][1] * J21) * dx - (C[0][0] * J12 + C[0][1] * J22) * dx)
    K_k = c_k - (C[1][0] * fc1 + C[1][1] * fc2) + (-(C[1][0] * J11 + C[1][1] * J21) * dx + (iv.mpf(1) - C[1][0] * J12 - C[1][1] * J22) * dx)
    assert K_d0.a > B_d0.a and K_d0.b < B_d0.b and K_k.a > B_k.a and K_k.b < B_k.b
    detJ = J11 * J22 - J12 * J21
    assert detJ.a > 0 or detJ.b < 0
    L3_B = _eval_mpoly(L3, (p_iv, q_iv, B_d0, B_k), iv.mpf, iv.mpf)
    assert L3_B.b < 0
    d_iv = p_iv - q_iv
    mu_iv = iv.mpf(1) - d_iv
    alpha_iv = iv.mpf(1) - (iv.mpf(1) + p_iv) * B_d0 - B_k
    beta_iv = -(p_iv * B_d0 + B_k) - iv.mpf(2) * alpha_iv
    w2_iv = B_d0 * (B_k * mu_iv - (p_iv ** 2) * B_d0)
    b_iv = d_iv * (B_d0 / B_k + iv.mpf(1) + mu_iv / p_iv)
    for val in (b_iv, d_iv, B_k, q_iv, mu_iv, alpha_iv, beta_iv + iv.mpf(2) * iv.sqrt(alpha_iv), B_d0 / B_k, mu_iv / p_iv, w2_iv):
        assert val.a > 0
    log(f"  [OK] Lower bound >= 3 CERTIFIED (Krawczyk rad=1e-25): D0*={mp.nstr(d0, 15)}, k*={mp.nstr(kv, 15)}, Lhat_3<0")


# --- 4. Part 2: Exact algebraic reductions ---
def _split_in_var(poly, var_idx, nvars_out):
    out = {}
    for e, c in poly.terms.items():
        dv, ne = e[var_idx], e[:var_idx] + e[var_idx + 1:]
        out.setdefault(dv, {})[ne] = out.get(dv, {}).get(ne, Fraction(0)) + c
    return {dv: MPoly(t, nvars_out) for dv, t in out.items()}


def _divide_by_omega_factor(P, power=2):
    cur = P
    for _ in range(power):
        rem, q_terms = dict(cur.terms), {}
        for ep in range(max(e[0] for e in cur.terms), 0, -1):
            lc = {(e[1], e[2]): c for e, c in rem.items() if e[0] == ep}
            if not lc:
                continue
            qc = {}
            for ed0 in sorted({e[0] for e in lc}):
                qsub, rsub = poly1_div({e[1]: c for e, c in lc.items() if e[0] == ed0}, {0: Fraction(1), 1: Fraction(-1)})
                assert not rsub
                for ed2, c in qsub.items():
                    qc[(ed0, ed2)] = c
            for (ed0, ed2), c in qc.items():
                q_terms[(ep - 1, ed0, ed2)] = c
                for key, delta in (((ep, ed0, ed2), -c), ((ep, ed0, ed2 + 1), c), ((ep - 1, ed0, ed2 + 1), 2 * c)):
                    nv = rem.get(key, Fraction(0)) + delta
                    if nv == 0:
                        rem.pop(key, None)
                    else:
                        rem[key] = nv
        assert not rem
        cur = MPoly(q_terms, 3)
    return cur


def compute_exact_algebra(L1, L2, L3):
    sp1 = _split_in_var(L1, 1, 3)
    assert set(sp1.keys()) == {0, 1}
    A3k, B3k = sp1[0], sp1[1]
    assert min(e[2] for e in B3k.terms) == 1
    Bk_div = MPoly({(e[0], e[1], e[2] - 1): c for e, c in B3k.terms.items()}, 3)
    res0 = poly1_resultant(_split_in_var(A3k, 2, 2), _split_in_var(Bk_div, 2, 2))
    p2, d02 = MPoly.var(0, 2), MPoly.var(1, 2)
    assert not (res0 - MPoly.const(Fraction(-1, 32768), 2) * (p2 ** 4) * (d02 ** 3) * (1 - d02) * ((2 + p2) ** 3)).terms
    log("  [OK] Case 0 (B = 0): Res_k(A, B/k) = -(1/32768)*p^4*D0^3*(1-D0)*(2+p)^3 < 0")

    p3k, d03k, k3k = (MPoly.var(i, 3) for i in range(3))
    d23k = 1 - (1 + p3k) * d03k - k3k
    assert not (8 * (k3k * (A3k + (p3k - 1) * B3k) + (p3k ** 2) * d03k * B3k) + p3k * d03k * d23k * k3k * (p3k * (1 - d23k) - 2 * d23k)).terms
    log("  [OK] Exact omega^2 sign identity on L1 = 0 verified over Q")

    p, D0, D2 = (MPoly.var(i, 3) for i in range(3))
    k_sub = 1 - (1 + p) * D0 - D2
    def sub_k(P3k):
        return sum((MPoly.const(c, 3) * (p ** ep) * (D0 ** ed0) * (k_sub ** ek) for (ep, ed0, ek), c in P3k.terms.items()), MPoly({}, 3))
    def res_q(Lm):
        sp = _split_in_var(Lm, 1, 3)
        deg = max(sp)
        return sum((cj * ((-A3k) ** j) * (B3k ** (deg - j)) for j, cj in sp.items()), MPoly({}, 3))
    def strip3(P):
        m = [min(e[i] for e in P.terms) for i in range(3)]
        return MPoly({(e[0] - m[0], e[1] - m[1], e[2] - m[2]): c for e, c in P.terms.items()}, 3)

    R12_d2, R13_d2 = sub_k(strip3(res_q(L2))), sub_k(strip3(res_q(L3)))
    m12, m13 = min(e[2] for e in R12_d2.terms), min(e[2] for e in R13_d2.terms)
    R12_core = MPoly({(e[0], e[1], e[2] - m12): c for e, c in R12_d2.terms.items()}, 3)
    R13_core = MPoly({(e[0], e[1], e[2] - m13): c for e, c in R13_d2.terms.items()}, 3)
    R12_true, R13_true = _divide_by_omega_factor(R12_core, 2), _divide_by_omega_factor(R13_core, 2)
    u2 = (p * (1 - D2) - 2 * D2) ** 2
    assert not (R12_true * u2 - R12_core).terms and not (R13_true * u2 - R13_core).terms
    log(f"  [OK] Exact R12_true ({len(R12_true.terms)} terms) & R13_true ({len(R13_true.terms)} terms) verified over Q")
    return A3k, B3k, R12_true, R13_true


# --- 5. Rigorous IEEE-754 outward-rounded 3D centered-form interval evaluator ---
def _iv_pow3(lo, hi, max_deg):
    N = lo.shape[0]
    p_lo, p_hi = np.empty((max_deg + 1, N)), np.empty((max_deg + 1, N))
    p_lo[0] = p_hi[0] = 1.0
    if max_deg >= 1:
        p_lo[1], p_hi[1] = lo, hi
    s_dn, s_up, has_zero = 1.0 - 2.0 * U_EPS, 1.0 + 2.0 * U_EPS, (lo <= 0.0) & (hi >= 0.0)
    for k in range(2, max_deg + 1):
        q1, q2, q3, q4 = p_lo[k - 1] * lo, p_lo[k - 1] * hi, p_hi[k - 1] * lo, p_hi[k - 1] * hi
        mn = np.minimum(np.minimum(q1, q2), np.minimum(q3, q4))
        mx = np.maximum(np.maximum(q1, q2), np.maximum(q3, q4))
        mn = np.where(mn >= 0.0, mn * s_dn, mn * s_up)
        mx = np.where(mx >= 0.0, mx * s_up, mx * s_dn)
        p_lo[k] = np.where(has_zero, 0.0, np.maximum(0.0, mn)) if k % 2 == 0 else mn
        p_hi[k] = mx
    return p_lo, p_hi


def compile_poly3(P):
    def comp(poly):
        items = list(poly.terms.items())
        M = len(items)
        e0 = np.array([e[0] for e, _ in items], dtype=np.int32)
        e1 = np.array([e[1] for e, _ in items], dtype=np.int32)
        e2 = np.array([e[2] for e, _ in items], dtype=np.int32)
        c_mid, c_rad = np.empty(M), np.empty(M)
        for idx, (_, c) in enumerate(items):
            f = float(c)
            ff = Fraction(f)
            c_mid[idx] = f
            c_rad[idx] = 0.0 if ff == c else abs(float(c - ff)) * (1.0 + 4.0 * U_EPS) + 1e-300
        return (M, [int(e0.max()) if M else 0, int(e1.max()) if M else 0, int(e2.max()) if M else 0], e0, e1, e2, c_mid, c_rad)
    return comp(P), [comp(_partial_mpoly(P, v)) for v in range(3)]


def _eval_blas(comp, pows_lo, pows_hi):
    M, _, e0, e1, e2, c_mid, c_rad = comp
    N = pows_lo[0].shape[1]
    if M == 0:
        z = np.zeros(N)
        return z, z
    ms = [0.5 * (pows_lo[i] + pows_hi[i]) for i in range(3)]
    bs = [(np.abs(ms[i]) + np.maximum(pows_hi[i] - ms[i], ms[i] - pows_lo[i])) * (1.0 + 4.0 * U_EPS) for i in range(3)]
    mm, bb = ms[0][e0] * ms[1][e1] * ms[2][e2], bs[0][e0] * bs[1][e1] * bs[2][e2]
    m_rad = np.maximum(0.0, bb * (1.0 + 16.0 * U_EPS) - np.abs(mm) * (1.0 - 16.0 * U_EPS))
    val_mid = c_mid @ mm
    g = 4.0 * ((M + 20) * U_EPS) / (1.0 - (M + 20) * U_EPS)
    abs_c = np.abs(c_mid)
    val_rad = (abs_c @ m_rad) * (1.0 + g) + ((c_rad + g * abs_c) @ bb) * (1.0 + g) + 1e-300
    return np.nextafter(val_mid - val_rad, -np.inf), np.nextafter(val_mid + val_rad, np.inf)


def eval_centered3(cg, lo, hi):
    comp_val, grads = cg
    max_e = comp_val[1]
    mid = 0.5 * (lo + hi)
    rad = np.maximum(mid - lo, hi - mid) * (1.0 + 4.0 * U_EPS)
    mp_lo, mp_hi = zip(*(_iv_pow3(mid[i], mid[i], max_e[i]) for i in range(3)))
    v_lo, v_hi = _eval_blas(comp_val, mp_lo, mp_hi)
    bp_lo, bp_hi = zip(*(_iv_pow3(lo[i], hi[i], max_e[i]) for i in range(3)))
    err = np.zeros(lo.shape[1])
    for i in range(3):
        gl, gh = _eval_blas(grads[i], bp_lo, bp_hi)
        err += np.maximum(np.abs(gl), np.abs(gh)) * rad[i]
    err = err * (1.0 + 16.0 * U_EPS) + 1e-300
    return np.nextafter(v_lo - err, -np.inf), np.nextafter(v_hi + err, np.inf)


def run_bnb_3d(name, lo0, hi0, scales, filter_fn, chunk_size=4096, max_total=600000):
    t0, stack, total = time.time(), [(lo0.copy(), hi0.copy())], 0
    while stack:
        lo, hi = stack.pop()
        if lo.shape[1] == 0:
            continue
        total += lo.shape[1]
        if total > max_total:
            raise RuntimeError(f"[{name}] exceeded {max_total} boxes; sample={lo[:, 0]}..{hi[:, 0]}")
        lo, hi = filter_fn(lo, hi)
        M = lo.shape[1]
        if M == 0:
            continue
        idx = np.argmax((hi - lo) * scales[:, None], axis=0)
        lo1, hi1, lo2, hi2 = lo.copy(), hi.copy(), lo.copy(), hi.copy()
        cols = np.arange(M)
        mids = 0.5 * (lo[idx, cols] + hi[idx, cols])
        hi1[idx, cols] = lo2[idx, cols] = mids
        lo_new, hi_new = np.concatenate([lo1, lo2], axis=1), np.concatenate([hi1, hi2], axis=1)
        for start in range(0, lo_new.shape[1], chunk_size):
            stack.append((lo_new[:, start:start + chunk_size], hi_new[:, start:start + chunk_size]))
    log(f"  [OK] {name}: CERTIFIED in {time.time() - t0:.3f}s (boxes={total})")


# --- 6. Part 3: Certified 7-chart covering of B ---
def certify_chart1_p_ge_6(A3k, B3k, p_min=6):
    iv.dps = 30
    t0 = time.time()
    A_int = {e: int(c * 8) for e, c in A3k.terms.items()}
    B_int = {e: int(c * 8) for e, c in B3k.terms.items()}
    AP_int = dict(A_int)
    for (ep, ed0, ek), c in B_int.items():
        AP_int[(ep + 1, ed0, ek)] = AP_int.get((ep + 1, ed0, ek), 0) + c
    AP_int = {k: v for k, v in AP_int.items() if v != 0}
    assert AP_int[(1, 1, 0)] == 2

    def eval_comp(r, mu, sig, tau):
        d = iv.mpf(1) - mu
        C1 = iv.mpf(2) / (iv.mpf(1) + mu * r + iv.mpf(2) * mu * r * r)
        C2 = iv.mpf(2) / (iv.mpf(1) + mu * r + mu * r * r)
        oms = mu * r * r * sig * C1
        E0_s, E0_t = C1 * C1, C1 * C2
        E0 = sig * E0_s + (iv.mpf(1) - sig) * tau * E0_t
        Ek = C1 * (iv.mpf(2) - oms) - (iv.mpf(1) + r) * mu * r * E0
        T_t, T_s = iv.mpf(2) * E0_t, iv.mpf(2) * E0_s
        for (ep, ed0, ek), c in AP_int.items():
            if (ep, ed0, ek) != (1, 1, 0):
                T_s += iv.mpf(c) * (mu ** (2 * ed0 + ek - 2)) * (r ** (4 * ed0 + 2 * ek - ep - 3)) * (sig ** (ed0 + ek - 2)) * (E0 ** ed0) * (Ek ** ek)
        for (ep, ed0, ek), c in B_int.items():
            T_s -= iv.mpf(c) * d * (mu ** (2 * ed0 + ek - 2)) * (r ** (4 * ed0 + 2 * ek - ep - 3)) * (sig ** (ed0 + ek - 2)) * (E0 ** ed0) * (Ek ** ek)
        return T_s, T_t

    stack, checked = [((iv.mpf([0, 1]) / iv.mpf(p_min), iv.mpf([0, 1]), iv.mpf([0, 1]), iv.mpf([0, 1])), 0)], 0
    while stack:
        box, depth = stack.pop()
        checked += 1
        T_s, T_t = eval_comp(*box)
        if T_s.a > 0 and T_t.a > 0:
            continue
        assert depth <= 24
        w = [float(x.delta) for x in box]
        w[0] *= p_min
        idx = int(max(range(4), key=lambda i: w[i]))
        x = box[idx]
        mid = (x.a + x.b) / 2
        b1, b2 = list(box), list(box)
        b1[idx], b2[idx] = iv.mpf([x.a, mid]), iv.mpf([mid, x.b])
        stack.extend(((tuple(b1), depth + 1), (tuple(b2), depth + 1)))
    log(f"  [OK] Chart 1 (p >= {p_min}, pure mpmath.iv): Lhat_1 > 0 CERTIFIED in {time.time() - t0:.3f}s (boxes={checked})")


def certify_chart_c3_outer(R12_true):
    p, k, D2 = (MPoly.var(i, 3) for i in range(3))
    U, y = 1 + p, 1 - D2
    lhs = sum((MPoly.const(c * 24576, 3) * (p ** ep) * ((y - k) ** ed0) * (U ** (2 - ed0)) * (D2 ** ed2) for (ep, ed0, ed2), c in R12_true.terms.items()), MPoly({}, 3))
    K2 = 6 * p * D2 + 2 * (p ** 2) + 3 * (p ** 2) * D2
    K0 = -8 * p * (D2 ** 2) * y - 2 * (p ** 2) * D2 * y * (3 + D2) - 5 * (p ** 3) * D2 * (y ** 2) + 2 * (p ** 4) * (y ** 3)
    K1 = -12 * (D2 ** 2) - 4 * p * D2 * (1 + 3 * D2) + (p ** 2) * D2 * (5 - 9 * D2) + (p ** 3) * (4 - D2 - 3 * (D2 ** 2))
    rhs = K0 + K1 * k + K2 * (k ** 2)
    assert not (lhs - rhs).terms
    lam_q, s_q = MPoly.var(0, 2), MPoly.var(1, 2)
    sub_ls = lambda P3: sum((MPoly.const(c, 2) * ((lam_q * s_q) ** ep) * ((s_q ** 2) ** ed2) for (ep, ek, ed2), c in P3.terms.items()), MPoly({}, 2))
    G_poly = (-4 + 12 * s_q - 24 * (s_q ** 2)) + lam_q * (4 + s_q + 6 * (s_q ** 2) - 15 * (s_q ** 3)) + (lam_q ** 2) * (4 - (s_q ** 2) - 3 * (s_q ** 4))
    assert not (sub_ls(K1) + 2 * s_q * (1 - s_q) * sub_ls(K2) - (s_q ** 3) * (-12 * s_q + lam_q * G_poly)).terms
    iv.dps = 30
    stk, boxes = [(iv.mpf([0, "0.20"]), iv.mpf([0, 1]))], 0
    while stk:
        l_i, s_i = stk.pop()
        boxes += 1
        G = (-iv.mpf(4) + iv.mpf(12) * s_i - iv.mpf(24) * (s_i ** 2)) + l_i * (iv.mpf(4) + s_i + iv.mpf(6) * (s_i ** 2) - iv.mpf(15) * (s_i ** 3)) + (l_i ** 2) * (iv.mpf(4) - (s_i ** 2) - iv.mpf(3) * (s_i ** 4))
        if G.b < 0:
            continue
        if float(l_i.delta) * 5.0 >= float(s_i.delta):
            m = (l_i.a + l_i.b) / 2
            stk.extend(((iv.mpf([l_i.a, m]), s_i), (iv.mpf([m, l_i.b]), s_i)))
        else:
            m = (s_i.a + s_i.b) / 2
            stk.extend(((l_i, iv.mpf([s_i.a, m])), (l_i, iv.mpf([m, s_i.b]))))
    log(f"  [OK] Chart C3-outer (p in (0, 0.20], D2 in [25*p^2, 1)): CERTIFIED via exact convexity + mpmath.iv ({boxes} boxes)")


def certify_p_le_6(A3k, B3k, R12_true, R13_true):
    p, x1, x2 = (MPoly.var(i, 3) for i in range(3))
    U = 1 + p

    # Chart A: p in [0.20, 6], D2 in [0.5, 1.0)
    eta, y = x1, x2
    r_y = sum((MPoly.const(c, 3) * (p ** ep) * ((y * eta) ** ed0) * ((1 - y) ** ed2) for (ep, ed0, ed2), c in R12_true.terms.items()), MPoly({}, 3))
    my = min(e[2] for e in r_y.terms)
    cR12_y = compile_poly3(MPoly({(e[0], e[1], e[2] - my): c for e, c in r_y.terms.items()}, 3))

    def filt_A(lo, hi):
        p_lo, e_lo, y_lo, e_hi = lo[0], lo[1], lo[2], hi[1]
        s_hi = np.sqrt(np.maximum(0.0, 1.0 - y_lo)) * (1.0 + 4.0 * U_EPS)
        alive = (e_lo * (1.0 + p_lo + p_lo * p_lo) * (1.0 - 8.0 * U_EPS) < 1.0) & (e_hi > (y_lo / ((1.0 + s_hi) ** 2)) * (1.0 - 8.0 * U_EPS)) & (y_lo < (4.0 * (1.0 + p_lo) / ((2.0 + p_lo) ** 2)) * (1.0 + 8.0 * U_EPS))
        lo, hi = lo[:, alive], hi[:, alive]
        if lo.shape[1] == 0:
            return lo, hi
        vl, vh = eval_centered3(cR12_y, lo, hi)
        alive = (vl <= 0.0) & (vh >= 0.0)
        return lo[:, alive], hi[:, alive]

    run_bnb_3d("Chart A (p in [0.15, 6], D2 in [0.5, 1.0))", np.array([[0.15], [0.0], [0.0]]), np.array([[6.0], [1.0], [0.5]]), np.array([1.0 / 6.0, 1.0, 2.0]), filt_A)

    # Chart B: p in [0.20, 6], D2 in (0, 0.5]
    D0, D2 = x1, x2
    k_e = 1 - U * D0 - D2
    sub_d2 = lambda P3k: sum((MPoly.const(c, 3) * (p ** ep) * (D0 ** ed0) * (k_e ** ek) for (ep, ed0, ek), c in P3k.terms.items()), MPoly({}, 3))
    A3, B3 = sub_d2(A3k), sub_d2(B3k)
    cR12_b, cA3, cB3, cPhi = compile_poly3(R12_true), compile_poly3(A3), compile_poly3(B3), compile_poly3(A3 + p * B3)

    def filt_B(lo, hi):
        p_lo, d0_lo, d2_lo, d0_hi, d2_hi = lo[0], lo[1], lo[2], hi[1], hi[2]
        smin = (p_lo / (2.0 + p_lo)) * (1.0 - 4.0 * U_EPS)
        s_hi = np.sqrt(d2_hi) * (1.0 + 4.0 * U_EPS)
        alive = (d2_hi > smin * smin) & (d0_hi > np.maximum(0.0, ((1.0 - s_hi) ** 2) * (1.0 - 8.0 * U_EPS))) & (d0_lo * (1.0 + p_lo + p_lo * p_lo) * (1.0 - 8.0 * U_EPS) < (1.0 - d2_lo) + 1e-15)
        lo, hi = lo[:, alive], hi[:, alive]
        if lo.shape[1] == 0:
            return lo, hi
        vl, vh = eval_centered3(cR12_b, lo, hi)
        lo, hi = lo[:, (vl <= 0.0) & (vh >= 0.0)], hi[:, (vl <= 0.0) & (vh >= 0.0)]
        if lo.shape[1] == 0:
            return lo, hi
        bl, bh = eval_centered3(cB3, lo, hi)
        ul = lo[0] * (1.0 - hi[2]) * (1.0 - 4.0 * U_EPS) - 2.0 * hi[2]
        uh = hi[0] * (1.0 - lo[2]) * (1.0 + 4.0 * U_EPS) - 2.0 * lo[2]
        alive = ~(((bl > 0.0) & (uh <= 0.0)) | ((bh < 0.0) & (ul >= 0.0)))
        lo, hi = lo[:, alive], hi[:, alive]
        if lo.shape[1] == 0:
            return lo, hi
        al, ah = eval_centered3(cA3, lo, hi)
        hl, hh = eval_centered3(cPhi, lo, hi)
        alive = ~(((al > 0.0) & (hl > 0.0)) | ((ah < 0.0) & (hh < 0.0)))
        return lo[:, alive], hi[:, alive]

    run_bnb_3d("Chart B (p in [0.20, 6], D2 in (0, 0.5])", np.array([[0.20], [0.0], [0.0]]), np.array([[6.0], [1.0], [0.5]]), np.array([1.0 / 5.8, 1.0, 2.0]), filt_B)

    # Blow-up polynomials for C1 / C3-in-a (D2 = p^2*d2t, D0 = (1 - p^2*w)/(1+p))
    w, d2t = x1, x2
    D0n, D2s = 1 - (p ** 2) * w, (p ** 2) * d2t
    def sw(P, deg):
        r = sum((MPoly.const(c, 3) * (p ** ep) * (D0n ** ed0) * (U ** (deg - ed0)) * (D2s ** ed2) for (ep, ed0, ed2), c in P.terms.items()), MPoly({}, 3))
        m = min(e[0] for e in r.terms)
        return MPoly({(e[0] - m, e[1], e[2]): c for e, c in r.terms.items()}, 3)
    def sw_AB(P3k):
        r = sum((MPoly.const(c, 3) * (p ** ep) * (D0n ** ed0) * (((p ** 2) * (w - d2t)) ** ek) * (U ** (3 - ed0)) for (ep, ed0, ek), c in P3k.terms.items()), MPoly({}, 3))
        m = min(e[0] for e in r.terms)
        return MPoly({(e[0] - m, e[1], e[2]): c for e, c in r.terms.items()}, 3)
    R12_w, R13_w, A_w, B_w = sw(R12_true, 2), sw(R13_true, 4), sw_AB(A3k), sw_AB(B3k)
    p0_13 = {(e[1], e[2]): c for e, c in R13_w.terms.items() if e[0] == 0}
    den, Qt = {0: R12_w.terms[(0, 0, 0)], 1: R12_w.terms[(0, 0, 1)]}, {}
    for ew in range(max(e[0] for e in p0_13) + 1):
        num = {ed: c for (ww, ed), c in p0_13.items() if ww == ew}
        if num:
            q_, rem_ = poly1_div(num, den)
            assert not rem_
            for ed, c in q_.items():
                Qt[(0, ew, ed)] = c
    R13_w2 = MPoly({(e[0] - 1, e[1], e[2]): c for e, c in (R13_w - MPoly(Qt, 3) * R12_w).terms.items()}, 3)
    cR12_w, cR13_w, cAw, cApB = compile_poly3(R12_w), compile_poly3(R13_w2), compile_poly3(A_w), compile_poly3(A_w + p * B_w)

    def filt_C1(lo, hi):
        p_lo, p_hi, w_lo, w_hi, d_lo, d_hi = lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]
        sd_hi = np.sqrt(d_hi) * (1.0 + 4.0 * U_EPS)
        bm_hi = 2.0 * sd_hi * (1.0 + p_hi) * (1.0 + 8.0 * U_EPS) - 1.0 - p_lo * (w_lo + d_lo) * (1.0 - 8.0 * U_EPS) - p_lo * p_lo * d_lo + 1e-14
        alive = (bm_hi > 0.0) & ((w_hi - d_lo) * (1.0 + p_hi) * (1.0 + 8.0 * U_EPS) > (1.0 - p_hi * p_hi * w_hi) * (1.0 - 8.0 * U_EPS))
        lo, hi = lo[:, alive], hi[:, alive]
        if lo.shape[1] == 0:
            return lo, hi
        al, ah = eval_centered3(cAw, lo, hi)
        pl, ph = eval_centered3(cApB, lo, hi)
        alive = ~(((al > 0.0) & (pl > 0.0)) | ((ah < 0.0) & (ph < 0.0)))
        lo, hi = lo[:, alive], hi[:, alive]
        if lo.shape[1] == 0:
            return lo, hi
        vl, vh = eval_centered3(cR12_w, lo, hi)
        lo, hi = lo[:, (vl <= 0.0) & (vh >= 0.0)], hi[:, (vl <= 0.0) & (vh >= 0.0)]
        if lo.shape[1] == 0:
            return lo, hi
        vl, vh = eval_centered3(cR13_w, lo, hi)
        return lo[:, (vl <= 0.0) & (vh >= 0.0)], hi[:, (vl <= 0.0) & (vh >= 0.0)]

    run_bnb_3d("Chart C1 (p in (0, 0.20], D2 <= p^2, k+D2 <= 5*p^2)", np.array([[0.0], [0.8], [0.20]]), np.array([[0.20], [5.0], [1.0]]), np.array([5.0, 0.5, 2.5]), filt_C1)

    # Blow-up polynomials for C2 / C3-in-b (p = z*v, k+D2 = z*v^2)
    z_v, v_v, d2_v = p, x1, x2
    p_c2, D0_c2, D2_c2, k_c2 = z_v * v_v, 1 - z_v * (v_v ** 2), (z_v ** 2) * (v_v ** 2) * d2_v, z_v * (v_v ** 2) * (1 - z_v * d2_v)
    U_c2 = 1 + p_c2
    def sc2_AB(P3k):
        r = sum((MPoly.const(c, 3) * (p_c2 ** ep) * (D0_c2 ** ed0) * (k_c2 ** ek) * (U_c2 ** (3 - ed0)) for (ep, ed0, ek), c in P3k.terms.items()), MPoly({}, 3))
        mz, mv = min(e[0] for e in r.terms), min(e[1] for e in r.terms)
        return mz, mv, MPoly({(e[0] - mz, e[1] - mv, e[2]): c for e, c in r.terms.items()}, 3)
    mzA, mvA, A_c2 = sc2_AB(A3k)
    mzB, mvB, B_c2 = sc2_AB(B3k)
    ApB_c2 = A_c2 + (z_v ** (mzB + 1 - mzA)) * (v_v ** (mvB + 1 - mvA)) * B_c2
    r12_c2 = sum((MPoly.const(c, 3) * (p_c2 ** ep) * (D0_c2 ** ed0) * (U_c2 ** (2 - ed0)) * (D2_c2 ** ed2) for (ep, ed0, ed2), c in R12_true.terms.items()), MPoly({}, 3))
    mz12, mv12 = min(e[0] for e in r12_c2.terms), min(e[1] for e in r12_c2.terms)
    cAc2, cApBc2, cR12_c2 = compile_poly3(A_c2), compile_poly3(ApB_c2), compile_poly3(MPoly({(e[0] - mz12, e[1] - mv12, e[2]): c for e, c in r12_c2.terms.items()}, 3))

    def filt_C2(lo, hi):
        z_lo, z_hi, v_lo, v_hi, d_lo, d_hi = lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]
        p_lo, p_hi = z_lo * v_lo * (1.0 - 4.0 * U_EPS), z_hi * v_hi * (1.0 + 4.0 * U_EPS)
        bm_hi = 2.0 * np.sqrt(d_hi) * (1.0 + 4.0 * U_EPS) * (1.0 + p_hi) * (1.0 + 8.0 * U_EPS) - 1.0 - v_lo - p_lo * d_lo * (1.0 + p_lo) + 1e-14
        lo, hi = lo[:, (p_lo <= 0.20) & (bm_hi > 0.0)], hi[:, (p_lo <= 0.20) & (bm_hi > 0.0)]
        if lo.shape[1] == 0:
            return lo, hi
        vl, vh = eval_centered3(cR12_c2, lo, hi)
        lo, hi = lo[:, (vl <= 0.0) & (vh >= 0.0)], hi[:, (vl <= 0.0) & (vh >= 0.0)]
        if lo.shape[1] == 0:
            return lo, hi
        al, ah = eval_centered3(cAc2, lo, hi)
        pl, ph = eval_centered3(cApBc2, lo, hi)
        alive = ~(((al > 0.0) & (pl > 0.0)) | ((ah < 0.0) & (ph < 0.0)))
        return lo[:, alive], hi[:, alive]

    run_bnb_3d("Chart C2 (p in (0, 0.20], D2 <= p^2, k+D2 >= 5*p^2)", np.array([[0.0], [0.0], [0.20]]), np.array([[0.20], [1.2], [1.0]]), np.array([5.0, 1.0, 2.5]), filt_C2)

    # Chart C3-inner: p in (0, 0.20], D2 in [p^2, 25*p^2] (split at k+D2 = 30*p^2)
    def filt_C3a(lo, hi):
        p_lo, p_hi, w_lo, w_hi, d_lo, d_hi = lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]
        bm_hi = 2.0 * np.sqrt(d_hi) * (1.0 + 4.0 * U_EPS) * (1.0 + p_hi) * (1.0 + 8.0 * U_EPS) - 1.0 - p_lo * (w_lo + d_lo) * (1.0 - 8.0 * U_EPS) - p_lo * p_lo * d_lo + 1e-14
        alive = (bm_hi > 0.0) & ((w_hi - d_lo) * (1.0 + p_hi) * (1.0 + 8.0 * U_EPS) > (1.0 - p_hi * p_hi * w_hi) * (1.0 - 8.0 * U_EPS)) & (p_lo * p_lo * d_lo <= 0.60)
        lo, hi = lo[:, alive], hi[:, alive]
        if lo.shape[1] == 0:
            return lo, hi
        vl, vh = eval_centered3(cR12_w, lo, hi)
        return lo[:, (vl <= 0.0) & (vh >= 0.0)], hi[:, (vl <= 0.0) & (vh >= 0.0)]

    run_bnb_3d("Chart C3-in-a (p in (0, 0.20], D2 in [p^2, min(25*p^2, 0.60)], k+D2 <= 30*p^2)", np.array([[0.0], [1.0], [1.0]]), np.array([[0.20], [30.0], [25.0]]), np.array([5.0, 1.0 / 29.0, 1.0 / 24.0]), filt_C3a)

    def filt_C3b(lo, hi):
        z_lo, z_hi, v_lo, v_hi, d_lo, d_hi = lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]
        p_lo, p_hi = z_lo * v_lo * (1.0 - 4.0 * U_EPS), z_hi * v_hi * (1.0 + 4.0 * U_EPS)
        bm_hi = 2.0 * np.sqrt(d_hi) * (1.0 + 4.0 * U_EPS) * (1.0 + p_hi) * (1.0 + 8.0 * U_EPS) - 1.0 - v_lo - p_lo * d_lo * (1.0 + p_lo) + 1e-14
        alive = (p_lo <= 0.20) & (bm_hi > 0.0) & (p_lo * p_lo * d_lo <= 0.60)
        lo, hi = lo[:, alive], hi[:, alive]
        if lo.shape[1] == 0:
            return lo, hi
        vl, vh = eval_centered3(cR12_c2, lo, hi)
        return lo[:, (vl <= 0.0) & (vh >= 0.0)], hi[:, (vl <= 0.0) & (vh >= 0.0)]

    run_bnb_3d("Chart C3-in-b (p in (0, 0.20], D2 in [p^2, min(25*p^2, 0.60)], k+D2 >= 30*p^2)", np.array([[0.0], [0.0], [1.0]]), np.array([[1.0 / 30.0 + 1e-12], [10.0], [25.0]]), np.array([30.0, 0.1, 1.0 / 24.0]), filt_C3b)

    certify_chart_c3_outer(R12_true)


def main():
    t0 = time.time()
    log("=== SIRS Nonmonotone Saturated Incidence: Exact Weak-Focus Multiplicity Proof ===")
    Lhats, H, P_t, Q_t, w2 = compute_sirs_Lhat(3)
    L1, L2, L3 = Lhats
    self_verify_lyapunov(Lhats, H, P_t, Q_t, w2)
    log(f"  [OK] Exact Lhat_1 ({len(L1.terms)}), Lhat_2 ({len(L2.terms)}), Lhat_3 ({len(L3.terms)}) verified ({time.time() - t0:.2f}s)")
    certify_lower_bound_3(L1, L2, L3)
    A3k, B3k, R12_true, R13_true = compute_exact_algebra(L1, L2, L3)
    certify_chart1_p_ge_6(A3k, B3k, p_min=6)
    certify_p_le_6(A3k, B3k, R12_true, R13_true)
    log(f"=== COMPLETE PROOF CERTIFIED IN {time.time() - t0:.2f}s TOTAL! RESULT: [3, 3] ===")
    print(json.dumps({"interval": ["3", "3"]}))


if __name__ == "__main__":
    main()
