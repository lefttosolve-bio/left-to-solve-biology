#!/usr/bin/env python3
"""Feliu-Helmer network (30) for n = 2: the bound three holds for every exponent pair
with entries <= 3, for every choice of the positive rate constants.

Reduction.  Put d_i = b_i - a_i (both nonzero as required).  A positive steady state x > 0
satisfies d_i R = c_i x_i - kappa_i with R = l1 x^a - l2 x^b, hence x_i = (kappa_i + d_i R)/c_i
and R is a root in [0, inf) of the integer-coefficient polynomial

    F(R) = l1*A(R) - l2*B(R) - R*C0,
    A(R) = prod_i (kappa_i + d_i R)^{a_i} * prod_j c_j^{M-a_j},
    B(R) = prod_i (kappa_i + d_i R)^{b_i} * prod_j c_j^{M-b_j},
    C0   = prod_j c_j^M,    M = max(sum a, sum b),

with x_i > 0 automatically when the root is admissible (it is a necessary condition, so the
number of positive steady states is at most the number of such roots in the "good" range).
For every exponent pair we bound the number of positive roots uniformly in the rates:

 (i) the published Gale-dual bound max(a_-, b_+ + b_- - a_+) + 2 of Feliu-Helmer Proposition 4.6
     (<= 3 forces at most three positive steady states);
 (ii) the variable x1: the two linear relations determine x2 = (d2 c1 x1 + d1 kappa2 - d2 kappa1)/(d1 c2)
     and R = (c1 x1 - kappa1)/d1, so the monomial equation becomes a univariate polynomial G(x1)
     whose positive roots include the x1 of every positive steady state;
 (iii) the variable R together with the possible boundary root R = 0 (SteadyState bound:
     F(0) = 0 gives one extra solution x_i = kappa_i/c_i, so we bound max(#positive roots of F,
     1 + #positive roots of F/R) to stay correct for every rate).

For (i)-(iii) the coefficient signs are tracked as *sets*: the sign of the coefficient of R^k is
prod_i sign(d_i)^{e_i} if the d_i have equal signs, and can be either sign otherwise; in G the
unknown sign of d1 kappa2 - d2 kappa1 is branched.  For every sign choice the number of positive
roots is at most the number of sign changes (Descartes), and Rolle's theorem iterated gives
#roots <= #roots(f^(k)) + k; the minimum over k and over the reversed polynomial (same positive
roots) is a certified upper bound valid for ALL positive rates.  Everything is integer arithmetic.

Of the 144 ordered pairs (a, b) with entries <= 3 and a_i != b_i, this settles 143.  For the
remaining pair a = (2,2), b = (3,3) (i.e. d = (1,1)) the substitution S = (R+kappa1)(R+kappa2)
turns the reduced equation into

    G(S) = S^2 (c - l2 S) - K f(S) = 0,   c = l1 c1 c2,  K = (c1 c2)^3,
    f(S) = (sqrt((k1+k2)^2 + 4(S - k1 k2)) - (k1+k2))/2   (the inverse of R -> S, S > k1 k2 > 0),

and G''(S) = 2c - 6 l2 S + 2K Q^{-3/2}, Q = (k1+k2)^2 + 4(S-k1 k2), so
G'''(S) = -6 l2 - 12 K Q^{-5/2} < 0: G'' is strictly decreasing, hence G' is strictly concave with
at most two zeros, hence G has at most three monotone pieces on (S0, inf) and therefore at most
three roots there; if G(S0) = 0 then c = l2 S0 and G(S) < 0 for S > S0, so the extra steady state
with R = 0 is the only one.  This is verified algebraically lower in this file (the identity
between F and the S-form is checked by exact multivariate polynomial expansion).

Attainment.  For a = (0,2), b = (1,3) and rates (l1,l2,c1,c2,k1,k2) = (12,6,14,8,3,1) the
reduced polynomial has exactly three roots R > 0 (exact Sturm count below), so there are exactly
three positive steady states and the maximum over the family is exactly 3.

Only the Python standard library is used.  The last line of output is the certified claim.
"""
import json
import sys
from fractions import Fraction


def stderr(*a):
    print(*a, file=sys.stderr)


# --------------------------------------------------------------------------------------------
# sign-set polynomials: a polynomial is a list of coefficient SIGN SETS, low degree first;
# each set is a subset of {+1, -1} (the possible signs of that coefficient over all rates)
# --------------------------------------------------------------------------------------------
def sig_mul(p, q):
    out = [set() for _ in range(len(p) + len(q) - 1)]
    for i, A in enumerate(p):
        if not A:
            continue
        for j, B in enumerate(q):
            if not B:
                continue
            for x in A:
                for y in B:
                    out[i + j].add(x * y)
    return out


def sig_pow(p, e):
    r = [{1}]
    for _ in range(e):
        r = sig_mul(r, p)
    return r


def sig_add(p, q):
    n = max(len(p), len(q))
    out = [set() for _ in range(n)]
    for i in range(n):
        A = p[i] if i < len(p) else set()
        B = q[i] if i < len(q) else set()
        out[i] = set(A) | set(B)
    return out


def sig_scale(p, s):
    return [{s * x for x in c} for c in p]


def sig_shift(p, k):
    return [set() for _ in range(k)] + [set(c) for c in p]


def sig_linpow(dsign, e):
    """(kappa + d R)^e with kappa > 0: coefficient of R^j has sign dsign^j"""
    return [{dsign ** j} for j in range(e + 1)]


def worst_sign_changes(signsets):
    """maximal number of sign changes of the coefficient sequence, over all allowed sign choices
    (indeterminate coefficients are free).  Zeros are skipped as in Descartes' rule."""
    ss = [s for s in signsets if s]
    if not ss:
        return 0
    deg = len(ss) - 1
    while deg > 0 and ss[deg] == {0}:
        deg -= 1
    ss = ss[:deg + 1]
    if deg == 0:
        return 0
    dp = {s: 0 for s in ss[deg] if s != 0}
    if not dp:
        return 0
    for k in range(deg - 1, -1, -1):
        cur = {}
        for s in ss[k]:
            if s == 0:
                continue
            cur[s] = max(dp[t] + (1 if t != s else 0) for t in dp)
        if not cur:  # coefficient could vanish: treat it as free (cannot lower the max)
            cur = {s: max(dp[t] + (1 if t != s else 0) for t in dp) for s in dp}
        dp = cur
    return max(dp.values())


def root_bound(poly):
    """certified upper bound on the number of positive roots, valid for every choice of the
    indeterminate signs: min over k of (Descartes of the k-th derivative or its reversal) + k."""
    best = None
    p = [set(c) for c in poly]
    k = 0
    while True:
        b = min(worst_sign_changes(p), worst_sign_changes(list(reversed(p)))) + k
        if best is None or b < best:
            best = b
        if best <= 1 or len(p) <= 1:
            break
        p = [p[i] for i in range(1, len(p))]
        k += 1
        if k > 2 * len(poly) + 2:
            break
    return best


# --------------------------------------------------------------------------------------------
# the three uniform bounds for an exponent pair
# --------------------------------------------------------------------------------------------
def gale_bound(a, b):
    """Feliu-Helmer Proposition 4.6: more than three positive steady states force
    max(a_-, b_+ + b_- - a_+) >= 2; the Gale-dual bound is that maximum + 2."""
    a_neg = sum(-x for x in a if x < 0)
    a_pos = sum(x for x in a if x > 0)
    b_pos = sum(x for x in b if x > 0)
    b_neg = sum(-x for x in b if x < 0)
    return max(a_neg, b_pos + b_neg - a_pos) + 2


def build_F(a, b):
    """sign sets of the coefficients of F(R) = l1 A - l2 B - R C0 (low degree first)."""
    M = max(sum(a), sum(b))
    A = [{1}]
    B = [{1}]
    for i in range(2):
        d = b[i] - a[i]
        if d == 0:
            return None
        s = 1 if d > 0 else -1
        if a[i]:
            A = sig_mul(A, sig_linpow(s, a[i]))
        if b[i]:
            B = sig_mul(B, sig_linpow(s, b[i]))
    F = sig_add(A, sig_scale(B, -1))
    while len(F) < 2:
        F.append(set())
    F[1] = set(F[1]) | {-1}   # -R * C0 with C0 > 0
    return F


def build_Gx1_sigsets(a, b):
    """sign sets of the x1-polynomial; the unknown sign sB of (d1 kappa2 - d2 kappa1) is branched.
    x2 = (A2 x1 + B2)/C2, A2 = d2 c1 (sign s2), C2 = d1 c2 (sign s1);
    the equation d1*(l1 x1^a1 x2^a2 - l2 x1^b1 x2^b2) - (c1 x1 - kappa1) = 0 is multiplied by
    C2^m, m = max(a2, b2)."""
    d = [b[i] - a[i] for i in range(2)]
    if 0 in d:
        return []
    s1 = 1 if d[0] > 0 else -1
    s2 = 1 if d[1] > 0 else -1
    m = max(a[1], b[1])
    out = []
    for sB in (1, -1):
        lin = [{sB}, {s2}]                       # B2 + A2 x1
        t1 = sig_scale(sig_shift(sig_pow(lin, a[1]), a[0]), s1 * (s1 ** (m - a[1])))   # d1*l1
        t2 = sig_scale(sig_shift(sig_pow(lin, b[1]), b[0]), -s1 * (s1 ** (m - b[1])))  # -d1*l2
        G = sig_add(t1, t2)
        G = sig_add(G, sig_scale([{1}, {-1}], s1 ** m))   # (kappa1 - c1 x1) C2^m
        out.append((sB, G))
    return out


def build_Gx1(a, b):
    best = None
    for _, G in build_Gx1_sigsets(a, b):
        r = root_bound(G)
        if best is None or r < best:
            best = r
    return best


def F_safe_bound(a, b):
    """bound on the number of solutions R in [0, inf): for F(0) != 0 that is #positive roots of F;
    for F(0) = 0 one extra solution R = 0 (x_i = kappa_i/c_i) may exist, and the remaining roots
    are the positive roots of F/R.  max() of the two case bounds is valid for every rate."""
    F = build_F(a, b)
    if F is None:
        return None
    b1 = root_bound(F)
    Ftil = [F[i] for i in range(1, len(F))]
    b2 = 1 + root_bound(Ftil) if Ftil else 1
    return max(b1, b2)


def certified_bound(a, b):
    vals = [gale_bound(a, b), F_safe_bound(a, b)]
    g = build_Gx1(a, b)
    if g is not None:
        vals.append(g)
    return min(v for v in vals if v is not None)


# --------------------------------------------------------------------------------------------
# exact multivariate polynomials (integer coefficients) for the algebraic identity
# variables: (R, k1, k2, c1, c2, l1, l2) = exponent tuple of length 7
# --------------------------------------------------------------------------------------------
def mp_mul(p, q):
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c}


def mp_pow(p, e):
    r = {(0,) * 7: 1}
    for _ in range(e):
        r = mp_mul(r, p)
    return r


def mp_add(p, q, scale=1):
    out = dict(p)
    for e, c in q.items():
        out[e] = out.get(e, 0) + scale * c
    return {e: c for e, c in out.items() if c}


def mp_var(i):
    e = [0] * 7
    e[i] = 1
    return {tuple(e): 1}


def mp_const(c):
    return {(0,) * 7: c}


def bespoke_pair_identity():
    """Verify exactly, by expanding multivariate integer polynomials in (R,k1,k2,c1,c2,l1,l2),
    that for a = (2,2), b = (3,3) (so d = (1,1), M = 6)

        F(R) = l1 A - l2 B - R C0  ==  c1^3 c2^3 [ S^2 (c - l2 S) - R c1^3 c2^3 ],
        S = (k1+R)(k2+R),  c = l1 c1 c2,

    the identity that reduces the steady-state equation to G(S) = S^2 (c - l2 S) - K f(S) = 0
    with K = (c1 c2)^3 and f the inverse of R -> (k1+R)(k2+R) on R >= 0."""
    R, k1, k2, c1, c2, l1, l2 = (mp_var(i) for i in range(7))
    S = mp_mul(mp_add(k1, R), mp_add(k2, R))
    A = mp_mul(mp_pow(mp_add(k1, R), 2), mp_pow(mp_add(k2, R), 2))
    A = mp_mul(A, mp_mul(mp_pow(c1, 4), mp_pow(c2, 4)))
    B = mp_mul(mp_pow(mp_add(k1, R), 3), mp_pow(mp_add(k2, R), 3))
    B = mp_mul(B, mp_mul(mp_pow(c1, 3), mp_pow(c2, 3)))
    C0 = mp_mul(mp_pow(c1, 6), mp_pow(c2, 6))
    F = mp_add(mp_mul(l1, A), mp_mul(l2, B), scale=-1)
    F = mp_add(F, mp_mul(R, C0), scale=-1)
    # right hand side
    c = mp_mul(l1, mp_mul(c1, c2))            # c = l1 c1 c2
    K = mp_mul(mp_pow(c1, 3), mp_pow(c2, 3))
    inner = mp_add(mp_mul(mp_pow(S, 2), mp_add(c, mp_mul(l2, S), scale=-1)),
                   mp_mul(R, K), scale=-1)
    rhs = mp_mul(mp_mul(mp_pow(c1, 3), mp_pow(c2, 3)), inner)
    diff = mp_add(F, rhs, scale=-1)
    return diff == {}


# --------------------------------------------------------------------------------------------
# exact univariate arithmetic with Fractions: Sturm count for the attainment instance
# --------------------------------------------------------------------------------------------
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def upoly_mul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return trim(out)


def upoly_pow(p, e):
    r = [Fraction(1)]
    for _ in range(e):
        r = upoly_mul(r, p)
    return r


def upoly_deriv(p):
    return trim([p[i] * i for i in range(1, len(p))])


def upoly_rem(p, q):
    """remainder of p divided by q (exact, Fractions); the zero polynomial is []."""
    if len(q) == 1:
        return []
    p = list(p)
    while len(p) >= len(q) and len(p) > 0:
        if len(p) == 1:
            break
        f = p[-1] / q[-1]
        sh = len(p) - len(q)
        for i in range(len(q)):
            p[i + sh] -= f * q[i]
        p = trim(p)
        if len(p) == 1 and p[0] == 0:
            return []
    return p


def upoly_gcd(p, q):
    p, q = trim(list(p)), trim(list(q))
    while not (len(q) == 1 and q[0] == 0):
        r = upoly_rem(p, q)
        p, q = q, r
        if not q:
            break
    return p


def upoly_div(p, q):
    """exact quotient p/q (Fractions)"""
    p = list(p)
    out = [Fraction(0)] * (len(p) - len(q) + 1)
    while len(p) >= len(q) and len(p) > 1:
        f = p[-1] / q[-1]
        sh = len(p) - len(q)
        out[sh] = f
        for i in range(len(q)):
            p[i + sh] -= f * q[i]
        p = trim(p)
    return trim(out)


def concrete_F(a, b, rates):
    """F as an exact univariate polynomial over the rationals (list, low degree first)."""
    l1, l2, c1, c2, k1, k2 = map(Fraction, rates)
    M = max(sum(a), sum(b))
    A = [Fraction(1)]
    B = [Fraction(1)]
    for i in range(2):
        d = Fraction(b[i] - a[i])
        kk = k1 if i == 0 else k2
        cc = c1 if i == 0 else c2
        if a[i]:
            A = upoly_mul(A, upoly_pow([kk, d], a[i]))
        if b[i]:
            B = upoly_mul(B, upoly_pow([kk, d], b[i]))
        A = [x * cc ** (M - a[i]) for x in A]
        B = [x * cc ** (M - b[i]) for x in B]
    n = max(len(A), len(B))
    A = A + [Fraction(0)] * (n - len(A))
    B = B + [Fraction(0)] * (n - len(B))
    F = [l1 * x - l2 * y for x, y in zip(A, B)]
    C0 = (c1 * c2) ** M
    while len(F) < 2:
        F.append(Fraction(0))
    F[1] -= C0
    return trim(F)


def squarefree(p):
    """p divided by gcd(p, p'), i.e. the same roots, all simple."""
    p = trim(list(p))
    if len(p) <= 1:
        return p
    g = upoly_gcd(p, upoly_deriv(p))
    if len(g) == 1:
        return p
    return upoly_div(p, g)


def sturm_count_nonneg(F):
    """number of distinct real roots of F in [0, inf), exact (Sturm + explicit root at 0)."""
    F = trim(list(F))
    extra = 0
    while len(F) > 1 and F[0] == 0:   # factor out R (the root R = 0)
        F = trim(F[1:])
        extra += 1
    if len(F) <= 1:
        return extra
    F = squarefree(F)
    chain = [F, upoly_deriv(F)]
    while True:
        r = upoly_rem(chain[-2], chain[-1])
        if not r:
            break
        chain.append([-x for x in r])
        if len(chain) > 80:
            raise RuntimeError("Sturm chain did not terminate")
    def variations(x):
        vals = []
        for p in chain:
            v = Fraction(0)
            xp = Fraction(1)
            for co in p:
                v += co * xp
                xp *= x
            if v != 0:
                vals.append(v)
        return sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))
    deg = len(F) - 1
    big = 1 + max(abs(co / F[-1]) for co in F[:-1])   # Cauchy bound on the roots
    return extra + variations(Fraction(0)) - variations(big)


# --------------------------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------------------------
def main():
    M = 3
    pairs = [(a, b) for a in ((i, j) for i in range(M + 1) for j in range(M + 1))
             for b in ((i, j) for i in range(M + 1) for j in range(M + 1))
             if a != b and a[0] != b[0] and a[1] != b[1]]
    stderr(f"[family] n=2, exponent entries <= {M}: {len(pairs)} ordered pairs (a,b) with a != b, a_i != b_i")
    assert len(pairs) == 144

    by_gale = by_F = by_x1 = 0
    need_bespoke = []
    for a, b in pairs:
        g = gale_bound(a, b)
        f = F_safe_bound(a, b)
        x = build_Gx1(a, b)
        best = min(v for v in (g, f, x) if v is not None)
        if best > 3:
            need_bespoke.append((a, b))
            continue
        if g <= 3:
            by_gale += 1
        elif x is not None and x <= 3:
            by_x1 += 1
        else:
            by_F += 1
    stderr(f"[family] certified at most 3 positive steady states: {by_gale} by the published Gale-dual bound, "
           f"{by_x1} by the x1 Descartes certificate, {by_F} by the R Descartes certificate")
    stderr(f"[family] pairs left to the S-variable argument: {need_bespoke}")
    assert need_bespoke == [((2, 2), (3, 3))], need_bespoke

    if not bespoke_pair_identity():
        raise SystemExit("the algebraic identity for the (2,2),(3,3) pair failed")
    stderr("[family] algebraic identity for a=(2,2), b=(3,3) verified exactly (multivariate integer expansion)")

    # attainment: a=(0,2), b=(1,3) with rates (12,6,14,8,3,1) has exactly three positive steady states
    a0, b0, rates = (0, 2), (1, 3), (12, 6, 14, 8, 3, 1)
    F = concrete_F(a0, b0, rates)
    nroots = sturm_count_nonneg(F)
    stderr(f"[attainment] a={a0}, b={b0}, rates={rates}: F(R) has exactly {nroots} roots in [0, inf) "
           f"(d = {b0[0]-a0[0]},{b0[1]-a0[1]} > 0, so each is a positive steady state)")
    assert nroots == 3, nroots

    claim = {"interval": ["3", "3"]}
    stderr("[result] every n=2 exponent pair with entries <= 3 has at most three positive steady states "
           "for all positive rates, and three are attained, so the maximum over the family is exactly 3")
    print(json.dumps(claim))


if __name__ == "__main__":
    main()
