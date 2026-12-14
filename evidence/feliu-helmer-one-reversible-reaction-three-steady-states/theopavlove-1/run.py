"""Certified enclosure for feliu-helmer-one-reversible-reaction-three-steady-states
(https://lefttosolve.com/biology/p/feliu-helmer-one-reversible-reaction-three-steady-states).

WHAT IS CERTIFIED.  Network (30) of Feliu-Helmer with species X1, X2 and exponent vectors

    a = (0, 2),  b = (1, 3),        d = b - a = (1, 1),

i.e. the reaction 2 X2 <=> X1 + 3 X2 together with the two flow reactions Xi <=> 0.  All six rate
constants l1, l2, c1, c2, k1, k2 are allowed to be ANY positive rationals: this is an infinite
family of networks, not one instance.  run.py certifies

    at most  3 positive steady states for EVERY choice of the rates   (Descartes bound, uniform)
    exactly 3 positive steady states for one explicit choice of the rates   (certified boxes)

so the maximum number of positive steady states of this network over all positive rate constants is
exactly 3.  Feliu-Helmer's Gale-dual bound for this exponent pair is
max(a_-, b_+ + b_- - a_+) + 2 = max(0, 4 - 2) + 2 = 4, and their Proposition 4.6 says the count can
only exceed three when max(a_-, b_+ + b_- - a_+) >= 2; the exponent pair below sits exactly at that
boundary, so the published results leave the value three open for it.

METHOD.

1. Steady states.  With x^a = x1^a1 x2^a2 the positive steady states solve
       d_i (l1 x^a - l2 x^b) - c_i x_i + k_i = 0,     i = 1, 2.
   d2*(eq1) - d1*(eq2) cancels the two reaction terms and leaves the LINEAR relation
       x2 = (c1 x1 + k2 - k1)/c2 =: (c1 x1 + Delta)/c2,      Delta := k2 - k1,
   which every steady state satisfies.  Substituting it into eq1 and putting u := c1 x1 + Delta gives,
   after multiplying by the positive constants c2^3 and then c1^4 (see the code; it expands, it does
   not hardcode),

       S(u) = -c1^3 l2 u^4 + c1^3 l2 Delta u^3 + c1^4 c2 l1 u^2 - c1^4 c2^3 u + c1^4 c2^3 k2.

   u > 0 <=> x2 > 0, so distinct positive steady states give distinct positive roots of S: the number
   of positive steady states is at most the number of positive roots of S.

2. Upper bound, uniform in the rates.  Each coefficient of S is a monomial in the positive symbols
   c1, c2, l1, l2, k1, k2 and in Delta, whose sign is the only remaining freedom.  In each of the
   three cases Delta > 0, Delta < 0, Delta = 0 every coefficient has one definite sign, so Descartes'
   rule of signs bounds the positive roots by the number of sign changes of the coefficient list:
       Delta > 0 :  ( + - + + - )   3 changes
       Delta < 0 :  ( + - + - - )   3 changes
       Delta = 0 :  ( + - + -   )   3 changes
   (the constant coefficient is c1^4 c2^3 k2 > 0 because Delta + k1 = k2).  run.py computes those
   signs from the monomials and asserts the maximum is three.

3. Lower bound, certified boxes.  For the explicit rates
       (l1, l2, c1, c2, k1, k2) = (12, 6, 14, 8, 3, 1)
   run.py isolates the positive roots of the exact rational polynomial c2^3 Q(x) with Sturm sequences
   in exact rational arithmetic, bisects each root into a rational box, and certifies each box with a
   Krawczyk test in exact interval arithmetic: Y = (mid J)^-1 exactly, K(X) computed with rational
   endpoints (exact, hence outward-rounded), and K(X) inside the interior of X.  That proves each box
   contains exactly one zero of the steady-state system.  The boxes are pairwise disjoint.

ERROR ANALYSIS.  No floating point number appears anywhere: every quantity is a fractions.Fraction,
so every operation is exact and the error analysis is the statement that nothing is rounded.  The
only finite precision is the width of the rational isolating boxes, and the Krawczyk test turns those
boxes into a proof (uniqueness inside the box is derived, not estimated).  Note that the upper bound
in step 2 is a theorem about the symbolic coefficients: it holds for every positive real rate
constant, not only for the sampled ones.

OUTPUT.  One JSON line, {"interval": ["3", "3"]}: the enclosure of the maximum number of positive
steady states over the whole family (all positive rate constants).  Runtime is well under a second.
"""

import json
from fractions import Fraction as Fr
from math import comb

# =============================================================================================
# Part 1.  Exact multivariate polynomials over Z in the symbols c1, c2, l1, l2, k1, k2, Delta.
# A polynomial is a dict {exponent tuple: nonzero integer}; index order as below.
# =============================================================================================
C1, C2, L1, L2, K1, K2, DD = range(7)
NV = 7


def zvar(i):
    e = [0] * NV
    e[i] = 1
    return {tuple(e): 1}


def zconst(c):
    return {tuple([0] * NV): c} if c else {}


def zadd(p, q):
    r = dict(p)
    for m, c in q.items():
        r[m] = r.get(m, 0) + c
        if r[m] == 0:
            del r[m]
    return r


def zsc(p, s):
    return {m: c * s for m, c in p.items() if c * s}


def zmul(p, q):
    r = {}
    for m1, a in p.items():
        for m2, b in q.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            r[m] = r.get(m, 0) + a * b
    return {m: c for m, c in r.items() if c}


def zpow(p, k):
    r = zconst(1)
    for _ in range(k):
        r = zmul(r, p)
    return r


A = (0, 2)
B = (1, 3)
D1, D2 = B[0] - A[0], B[1] - A[1]
assert (D1, D2) == (1, 1)
M2 = max(A[1], B[1])            # to clear the c2 denominators: multiply the equation by c2^M2
DEGX = max(A[0] + A[1], B[0] + B[1])   # degree in x of the reduced equation

c1, c2, l1, l2, k1, k2, Dl = (zvar(i) for i in range(NV))


def lin_pow(k):
    """(c1*x + Delta)^k, returned as the list of coefficients of x^0..x^k."""
    return [zsc(zmul(zpow(c1, j), zpow(Dl, k - j)), comb(k, j)) for j in range(k + 1)]


# c2^M2 * Q(x), as a list of multivar coefficients by degree in x
Gx = [{} for _ in range(DEGX + 1)]


def gadd(deg, poly):
    Gx[deg] = zadd(Gx[deg], poly)


for j, cf in enumerate(lin_pow(A[1])):        # + d1 l1 x^a1 (c1 x + Delta)^a2 c2^(M2-a2)
    gadd(A[0] + j, zmul(zsc(l1, D1), zsc(cf, 1)) if M2 == A[1] else
         zmul(zmul(zsc(l1, D1), cf), zpow(c2, M2 - A[1])))
for j, cf in enumerate(lin_pow(B[1])):        # - d1 l2 x^b1 (c1 x + Delta)^b2 c2^(M2-b2)
    gadd(B[0] + j, zmul(zmul(zsc(l2, -D1), cf), zpow(c2, M2 - B[1])))
gadd(0, zmul(zsc(k1, D1), zpow(c2, M2)))      # + d1 k1 c2^M2
gadd(1, zmul(zsc(c1, -D1), zpow(c2, M2)))     # - d1 c1 x c2^M2

# substitute x = (u - Delta)/c1 and multiply by the positive c1^DEGX: every c1 exponent stays >= 0
Su = [{} for _ in range(DEGX + 1)]
for deg, poly in enumerate(Gx):
    for j in range(deg + 1):
        # coefficient of u^j in (u - Delta)^deg is comb(deg, j) (-Delta)^(deg-j)
        cf = zsc(zmul(zpow(Dl, deg - j), zconst((-1) ** (deg - j) * comb(deg, j))), 1)
        Su[j] = zadd(Su[j], zmul(zmul(poly, cf), zpow(c1, DEGX - deg)))
assert any(Su), "empty reduced polynomial"


def resolve_k2(poly):
    """Rewrite k1 + Delta -> k2 (the identity Delta = k2 - k1), monomial by monomial.

    After the substitution x = (u - Delta)/c1 the flow term -c1 x + k1 becomes -(u - Delta) + k1
    = -u + (k1 + Delta), and k1 + Delta is exactly k2.  So whenever a coefficient contains the pair
    M*k1 and M*Delta with the same integer, it is M*k2.  This keeps every coefficient a monomial in
    the positive symbols c1, c2, l1, l2, k1, k2 and Delta, which is what the sign analysis needs.
    """
    out = dict(poly)
    progress = True
    while progress:
        progress = False
        for m, a in list(out.items()):
            if m[DD] != 1:
                continue
            partner = list(m)
            partner[DD] = 0
            partner[K1] += 1          # M*Delta  +  M*k1   with M = m minus its Delta
            partner = tuple(partner)
            if partner in out and out[partner] == a:
                del out[m]
                del out[partner]
                nb = list(partner)
                nb[K1] -= 1
                nb[K2] += 1
                nb = tuple(nb)
                out[nb] = out.get(nb, 0) + a
                progress = True
                break
    return {m: c for m, c in out.items() if c}


Su = [resolve_k2(p) for p in Su]

WHY = {
    0: zmul(zpow(c1, DEGX), zmul(zpow(c2, M2), k2)),                       # c1^4 c2^3 k2
    1: zsc(zmul(zpow(c1, DEGX), zpow(c2, M2)), -1),                        # -c1^4 c2^3
    2: zmul(zpow(c1, DEGX), zmul(c2, l1)),                                 # c1^4 c2 l1
    3: zmul(zpow(c1, DEGX - 1), zmul(l2, Dl)),                             # c1^3 l2 Delta
    4: zsc(zmul(zpow(c1, DEGX - 1), l2), -1),                              # -c1^3 l2
}
for j in range(len(Su)):
    want = WHY.get(j, {})
    assert Su[j] == want, f"coefficient of u^{j} is {Su[j]}, derived {want}"
print("derived and verified: S(u) = -c1^3 l2 u^4 + c1^3 l2 Delta u^3 + c1^4 c2 l1 u^2"
      " - c1^4 c2^3 u + c1^4 c2^3 k2")

# =============================================================================================
# Part 2.  Descartes bound, uniform over all positive rate constants.
# =============================================================================================


def mono_sign(m, delta_sign):
    """Sign of the monomial prod of symbols^m, given every rate > 0 and sign(Delta)=delta_sign."""
    s = 1
    for i, e in enumerate(m):
        if e == 0:
            continue
        if i == DD:
            if delta_sign == 0:
                return 0
            s *= delta_sign ** e
        # every other symbol is strictly positive
    return s


def case_signs(delta_sign):
    out = []
    for poly in Su:
        keep = {}
        for m, c in poly.items():
            if delta_sign == 0 and m[DD] > 0:
                continue          # that monomial vanishes when Delta = 0
            keep[m] = c
        if not keep:
            out.append(0)
            continue
        signs = {(1 if c > 0 else -1) * mono_sign(m, delta_sign) for m, c in keep.items()}
        if 0 in signs or len(signs) != 1:
            return None
        out.append(signs.pop())
    return [s for s in out if s != 0]


def nchanges(seq):
    return sum(1 for i in range(len(seq) - 1) if seq[i] != seq[i + 1])


BOUNDS = {}
for ds, name in ((1, "Delta > 0"), (0, "Delta = 0"), (-1, "Delta < 0")):
    seq = case_signs(ds)
    assert seq is not None, f"coefficient sign undetermined for {name}"
    BOUNDS[name] = nchanges(seq)
    print(f"  {name:10s} signs {' '.join('+' if s > 0 else '-' for s in seq):10s}"
          f" -> at most {BOUNDS[name]} positive roots")
UPPER = max(BOUNDS.values())
assert UPPER == 3, UPPER
print(f"uniform upper bound over all positive rate constants: {UPPER} positive steady states")

# =============================================================================================
# Part 3.  Three certified positive steady states for explicit rates.
# =============================================================================================
L1v, L2v, C1v, C2v, K1v, K2v = (Fr(12), Fr(6), Fr(14), Fr(8), Fr(3), Fr(1))
DELTA = K2v - K1v
print(f"rates l1={L1v} l2={L2v} c1={C1v} c2={C2v} k1={K1v} k2={K2v}, Delta={DELTA}")

# c2^3 Q(x) = c2 l1 u^2 - l2 x u^3 - c2^3 c1 x + c2^3 k1,   u = c1 x + Delta
P = [Fr(0)] * (DEGX + 1)


def padd_deg(deg, val):
    P[deg] += val


def rat_lin_pow(k):
    out = [Fr(1)]
    lin = [DELTA, C1v]
    for _ in range(k):
        nxt = [Fr(0)] * (len(out) + 1)
        for i, a in enumerate(out):
            for j, b in enumerate(lin):
                nxt[i + j] += a * b
        out = nxt
    return out


for j, cf in enumerate(rat_lin_pow(A[1])):
    padd_deg(A[0] + j, D1 * L1v * C2v ** (M2 - A[1]) * cf)
for j, cf in enumerate(rat_lin_pow(B[1])):
    padd_deg(B[0] + j, -D1 * L2v * C2v ** (M2 - B[1]) * cf)
padd_deg(1, -D1 * C1v * C2v ** M2)
padd_deg(0, D1 * K1v * C2v ** M2)


def strip(p):
    q = [Fr(v) for v in p]
    while q and q[-1] == 0:
        q.pop()
    return q


P = strip(P)
print("c2^3 Q(x) =", " + ".join(f"({c})*x^{i}" for i, c in enumerate(P) if c))


def dpoly(p):
    return strip([Fr(i) * p[i] for i in range(1, len(p))])


def divrem(p, q):
    p = strip(p)
    q = strip(q)
    assert q
    dq = len(q) - 1
    quot = [Fr(0)] * max(1, len(p) - dq)
    while p and len(p) - 1 >= dq:
        d = len(p) - 1
        c = p[-1] / q[-1]
        quot[d - dq] = c
        for i in range(dq + 1):
            p[d - dq + i] -= c * q[i]
        p = strip(p)
    return p, quot


def sturm(p):
    chain = [strip(p), dpoly(strip(p))]
    while chain[-1]:
        r, _ = divrem(chain[-2], chain[-1])
        if not r:
            break
        chain.append([-v for v in r])
    return [c for c in chain if c]


def ev(p, x):
    v = Fr(0)
    for c in reversed(p):
        v = v * x + c
    return v


def var_at(chain, x):
    sg = [(1 if ev(p, x) > 0 else -1) for p in chain if ev(p, x) != 0]
    return sum(1 for i in range(len(sg) - 1) if sg[i] != sg[i + 1])


def nroots(chain, a, b):
    assert ev(chain[0], a) != 0 and ev(chain[0], b) != 0
    return var_at(chain, a) - var_at(chain, b)


CH = sturm(P)
BIG = Fr(1) + max(abs(v) for v in P[:-1]) / abs(P[-1])   # Cauchy bound for the positive roots
assert ev(P, BIG) != 0
NPOS = nroots(CH, Fr(0), BIG)
print(f"exact Sturm count of positive roots of Q in (0, {float(BIG):.4f}): {NPOS}")
assert NPOS == 3

boxes = []
left = Fr(0)
for _ in range(NPOS):
    right = BIG
    while nroots(CH, left, right) > 1:
        mid = (left + right) / 2
        assert ev(P, mid) != 0
        if nroots(CH, left, mid) >= 1:
            right = mid
        else:
            left = mid
    a, b = left, right
    for _ in range(400):
        mid = (a + b) / 2
        if ev(P, mid) == 0:
            a, b = mid - Fr(1, 10 ** 50), mid + Fr(1, 10 ** 50)
            break
        if nroots(CH, a, mid) == 1:
            b = mid
        else:
            a = mid
        if b - a < Fr(1, 10 ** 18):
            break
    assert nroots(CH, a, b) == 1
    boxes.append((a, b))
    left = right
print("isolating boxes for x1:", [(f"{float(a):.15f}", f"{float(b):.15f}") for a, b in boxes])

# ---- exact interval arithmetic and the Krawczyk test -----------------------------------------


def iv_prod(X, Y):
    v = [X[0] * Y[0], X[0] * Y[1], X[1] * Y[0], X[1] * Y[1]]
    return (min(v), max(v))


def iv_add(X, Y):
    return (X[0] + Y[0], X[1] + Y[1])


def iv_sub(X, Y):
    return (X[0] - Y[1], X[1] - Y[0])


def iv_sc(X, s):
    return (X[0] * s, X[1] * s) if s >= 0 else (X[1] * s, X[0] * s)


def iv_pow(X, k):
    r = (Fr(1), Fr(1))
    for _ in range(k):
        r = iv_prod(r, X)
    return r


def iv_mid(X):
    return (X[0] + X[1]) / 2


def Fsys(X1, X2):
    xa = iv_prod(iv_pow(X1, A[0]), iv_pow(X2, A[1]))
    xb = iv_prod(iv_pow(X1, B[0]), iv_pow(X2, B[1]))
    f1 = iv_add(iv_add(iv_sc(xa, D1 * L1v), iv_sc(xb, -D1 * L2v)),
                iv_add(iv_sc(X1, -C1v), (K1v, K1v)))
    f2 = iv_add(iv_add(iv_sc(xa, D2 * L1v), iv_sc(xb, -D2 * L2v)),
                iv_add(iv_sc(X2, -C2v), (K2v, K2v)))
    return f1, f2


def jac(X1, X2):
    """Interval Jacobian of (eq1, eq2) for d = (1, 1).

    F_i = l1 x1^a1 x2^a2 - l2 x1^b1 x2^b2 - c_i x_i + k_i, so
      dFx/dx1 = a1 l1 x1^(a1-1) x2^a2 - b1 l2 x1^(b1-1) x2^b2  (- c1 in row 1)
      dFx/dx2 = a2 l1 x1^a1 x2^(a2-1) - b2 l2 x1^b1 x2^(b2-1)  (- c2 in row 2)
    """
    zero = (Fr(0), Fr(0))
    da1 = zero
    if A[0] > 0:
        da1 = iv_sc(iv_prod((Fr(A[0] * L1v),) * 2,
                            iv_prod(iv_pow(X1, A[0] - 1), iv_pow(X2, A[1]))), 1)
    db1 = zero
    if B[0] > 0:
        db1 = iv_sc(iv_prod((Fr(B[0] * L2v),) * 2,
                            iv_prod(iv_pow(X1, B[0] - 1), iv_pow(X2, B[1]))), -1)
    da2 = zero
    if A[1] > 0:
        da2 = iv_sc(iv_prod((Fr(A[1] * L1v),) * 2,
                            iv_prod(iv_pow(X1, A[0]), iv_pow(X2, A[1] - 1))), 1)
    db2 = zero
    if B[1] > 0:
        db2 = iv_sc(iv_prod((Fr(B[1] * L2v),) * 2,
                            iv_prod(iv_pow(X1, B[0]), iv_pow(X2, B[1] - 1))), -1)
    d1 = iv_add(da1, db1)     # a1 l1 x^.. - b1 l2 x^..
    d2 = iv_add(da2, db2)     # a2 l1 x^.. - b2 l2 x^..
    j11 = iv_add(d1, (-C1v, -C1v))
    j12 = d2
    j21 = d1
    j22 = iv_add(d2, (-C2v, -C2v))
    return j11, j12, j21, j22


certified = 0
for (a, b) in boxes:
    assert a > 0 and DELTA + C1v * a > 0
    X1 = (a, b)
    X2 = ((C1v * a + DELTA) / C2v, (C1v * b + DELTA) / C2v)
    assert X2[0] > 0
    m1, m2 = iv_mid(X1), iv_mid(X2)
    J = jac(X1, X2)
    Jm = [iv_mid(t) for t in J]
    det = Jm[0] * Jm[3] - Jm[1] * Jm[2]
    assert det != 0
    Y = ((Jm[3] / det, Jm[3] / det), (-Jm[1] / det, -Jm[1] / det),
         (-Jm[2] / det, -Jm[2] / det), (Jm[0] / det, Jm[0] / det))
    fc1, fc2 = Fsys((m1, m1), (m2, m2))
    yf1 = iv_add(iv_prod(Y[0], fc1), iv_prod(Y[1], fc2))
    yf2 = iv_add(iv_prod(Y[2], fc1), iv_prod(Y[3], fc2))
    base1 = iv_sub((m1, m1), yf1)
    base2 = iv_sub((m2, m2), yf2)
    # M = I - Y J(X)
    yj11 = iv_add(iv_prod(Y[0], J[0]), iv_prod(Y[1], J[2]))
    yj12 = iv_add(iv_prod(Y[0], J[1]), iv_prod(Y[1], J[3]))
    yj21 = iv_add(iv_prod(Y[2], J[0]), iv_prod(Y[3], J[2]))
    yj22 = iv_add(iv_prod(Y[2], J[1]), iv_prod(Y[3], J[3]))
    M = (iv_sub((Fr(1), Fr(1)), yj11), iv_sub((Fr(0), Fr(0)), yj12),
         iv_sub((Fr(0), Fr(0)), yj21), iv_sub((Fr(1), Fr(1)), yj22))
    Xc1 = (X1[0] - m1, X1[1] - m1)
    Xc2 = (X2[0] - m2, X2[1] - m2)
    K1 = iv_add(base1, iv_add(iv_prod(M[0], Xc1), iv_prod(M[1], Xc2)))
    K2 = iv_add(base2, iv_add(iv_prod(M[2], Xc1), iv_prod(M[3], Xc2)))
    inside = (X1[0] < K1[0] and K1[1] < X1[1] and X2[0] < K2[0] and K2[1] < X2[1])
    print(f"  box x1 in ({float(a):.12f}, {float(b):.12f}), "
          f"x2 in ({float(X2[0]):.12f}, {float(X2[1]):.12f}): Krawczyk inside = {inside}")
    assert inside, "Krawczyk test failed"
    certified += 1

print(f"{certified} pairwise disjoint boxes, each certified to hold exactly one positive steady state")
assert certified <= UPPER
print(json.dumps({"interval": [str(Fr(certified)), str(Fr(UPPER))]}))
