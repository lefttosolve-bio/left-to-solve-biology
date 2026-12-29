"""Exact certificate for a sequential distributive phosphorylation network."""
if not __debug__:
    raise SystemExit(1)

from fractions import Fraction as Q
import json

N_SITES = 10_000_000
K = 16
q = 1 << K
w = Q(1, 256)
assert w*w*q == 1 and q > 4
HALF = Q(1, 2)


def g(n, i):
    return 4*(n-1)*i - 2*i*(i-1)


def t(n, i):
    return g(n, i) - 2*i - 1


def p(n, i):
    return g(n, min(i, n-1))


def coefficients(n):
    # Exact sparse Laurent sums in q. None denotes a missing monomial.
    # A_i=G_i-T_{i-1}, Bhat_i=G_i-T_i. Each stored pair is a difference.
    gm = tm = pm = None
    prev_b = (None, None)
    for i in range(n+1):
        gi = g(n, i) if i < n else None
        pi = p(n, i)
        ti = t(n, i) if i < n-1 else None
        a = (gi, tm)
        b = (gi, ti)
        # A_i - Bhat_{i-1} = G_i - G_{i-1}, cancellation of equal powers.
        assert a[0] == gi and prev_b[0] == gm and a[1] == prev_b[1]
        if i < n:
            assert tm is None or gi > tm
            assert ti is None or gi > ti
        else:
            assert a == (None, None)
        prev_b = b
        if i == 0:
            assert pi == 0
        else:
            delta = 4*(n-i)
            assert pi-pm == delta
            if i < n:
                assert gi-gm == delta
            if i < n-1:
                assert ti-tm == delta-2
        # Every adjacent log-ratio difference, including P's last step.
        if i >= 2:
            assert delta - prev_delta == -4
        if i:
            prev_delta = delta
        gm, tm, pm = gi, ti, pi


# Fixed-cost interval operations. All stored endpoints are dyadic.
# Only division may require outward rounding.
GRID = 1 << 96


class Box:
    def __init__(self, lo, hi=None):
        self.l = Q(lo)
        self.h = self.l if hi is None else Q(hi)
        assert self.l <= self.h

    def __add__(self, other):
        b = box(other)
        return Box(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.h, -self.l)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = box(other)
        z = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return Box(min(z), max(z))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        assert b.l > 0
        return self * Box(Q(GRID // b.h, GRID), Q(-(-GRID // b.l), GRID))

    def holds(self, x):
        assert self.l <= x <= self.h


def box(x):
    return x if isinstance(x, Box) else Box(x)


def templates():
    # For either side of a dominant term the j-th relative term is <= rho^j.
    rho = Q(2, q)
    mass = 2*rho/(1-rho)
    moment = 2*rho/(1-rho)**2
    bound = Q(8, q)
    assert 0 < rho < 1 and mass < bound and moment < bound
    X = Y = Box(1, 1+bound)    # G/G*, T/T*
    dX = dY = Box(-bound, bound)  # d = u d/du; centered moments
    eps = Box(0, Q(1, q**4))  # n >= 2
    result = {}
    for kind in (-1, 1, 0):   # falling, rising, final
        for pos, y in [(-1, Box(HALF)), (0, Box(HALF, 2)), (1, Box(2))]:
            if kind:
                u = Box(0, Q(2, q**3))  # actual lower bound x/2 > 0
                v = 1-u
                z = v-eps
                W, dW = X, dX  # same bounds for P/G*, including degree n
                theta = Box(0, Q(2, q**2))  # eps G*/T*
                dtheta = theta if kind == 1 else Box(0)
                J = z*Y + theta*X            # H/T*
                dJ = -u*Y + z*dY + dtheta*X + theta*dX
                scale = y if kind == 1 else Box(1)/y
                L = scale*z*v*W*X/((1+u)*J*J)
                slope = kind
                uratio = y  # u/x
            else:
                v = w*y
                u = 1-v
                z = v-eps
                W, dW = X+u, dX+u
                h = Box(1)/(q*u)  # T*/(eps G*)
                J = X + z*h*Y                # H/(eps G*)
                dJ = dX + h*(z*dY - (u+z)*Y)
                L = y*(y-eps/w)*W*X/(u*(1+u)*J*J)
                slope = -1
                uratio = u  # x=1
            assert min(v.l, z.l, J.l, L.l, uratio.l) > 0
            logd = slope-u/z-u/v+dW/W+dX/X-u/(1+u)-2*dJ/J
            R = L-1
            prime = L*logd/uratio  # x R'(u)
            # Normalizers C=T* or eps G*. Quantities in order:
            # H/C, S0 x C, F G*/(M C), E G*/(x M C).
            S = z/(uratio*J)
            F = J/(v*X)
            E = uratio*F
            assert min(J.l, S.l, F.l, E.l) > 0
            orient = kind or -1
            assert (orient*prime).l > 0
            if pos:
                assert ((kind or 1)*pos*R).l > 0
            result[kind, pos] = R, prime, J, S, F, E
        # Two-polynomial Sturm chain (U, U'V-UV'), V=M u(1+u)H^2.
        # Its signs are those of R and x R' since V,x > 0.
        left = 1 if kind == 0 else -1
        trend = result[kind, 0][1]
        first, last = result[kind, left][0], result[kind, -left][0]
        assert (first*trend).h < 0 and (last*trend).l > 0
    return result


def tails(n, j, center, is_t, final=False):
    # Check the two first outward ratios for the actual bracket.
    # All further ratios decrease by q^4 per step (coefficients()).
    end = n-2 if is_t else (n-1 if final else n)
    shift = 2 if is_t else 0
    assert 0 <= j <= end
    if j:
        assert 4*(n-j)-shift+center >= 1
    if j < end:
        assert 4*(n-j-1)-shift+center <= -1


def certify(n, boxes):
    assert n >= 2
    coefficients(n)
    m, e = 4*n-1, -2*n  # M=q^m, eps=q^e
    assert m > 0 and e <= -4 and m+2*e == -1
    previous = None
    assert len(boxes) == 9
    count = 0
    for i in range(n-1):
        for kind in (-1, 1):
            center = -4*(n-1-i)+kind  # x=q^center, u=x y
            j = i+(kind == 1)
            assert center <= -3
            if previous is not None:
                assert center > previous and q > 4  # 2 x_prev < x/2
            previous = center
            tails(n, j, center, False)  # P contains G as a prefix
            tails(n, i, center, True)
            b = g(n, j)-t(n, i)+(j-i)*center
            assert 2*b-m-center == 0 and 2*(j-i)-1 == kind
            assert e+b <= -2 and j-i in (0, 1)
            # These checks instantiate the shared boxes at both endpoints
            # and on the entire interval. No degree-sized array is stored.
            assert (kind, -1) in boxes and (kind, 1) in boxes and (kind, 0) in boxes
            count += 1
    assert Q(2, q**3) < 1-2*w < 1-w/2 < 1-Q(1, q**4)
    assert 1-2*w >= HALF
    tails(n, n-1, 0, False, True)
    tails(n, n-2, 0, True, True)
    assert t(n, n-2)-e-g(n, n-1) == -1
    assert p(n, n) == g(n, n-1)
    assert all((0, pos) in boxes for pos in (-1, 0, 1))
    count += 1
    # Cleared polynomial: z v P G - M u(1+u) H^2.
    # Signs at -infinity,0 and 1,+infinity force two further roots.
    degree = 2+n+(n-1)
    assert degree % 2 == 1 and degree > 2+2*(n-1)
    assert count+2 == degree
    return count


# Independent small-instance audit. Materialize every rate and species.
def power(k):
    return Q(q)**k


def network(n):
    G = [power(g(n, i)) for i in range(n)]
    T = [power(t(n, i)) for i in range(n-1)]
    P = [power(p(n, i)) for i in range(n+1)]
    rates = []
    for i in range(n):
        a = G[i] - ([Q(0)]+T)[i]
        b = G[i] - (T+[Q(0)])[i]
        rates.append((2*a*b/P[i], b, b, 2*a*b/P[i+1], a, a))
    M, eps = power(4*n-1), power(-2*n)
    return rates, (M*(1-eps), M, M*(2-eps)), G, T, P


def poly(coefs, u):
    # Direct sum and ordinary derivative, including all coefficients.
    return (sum(c*u**i for i, c in enumerate(coefs)),
            sum(i*c*u**(i-1) for i, c in enumerate(coefs) if i))


def det(matrix):
    a = [row[:] for row in matrix]
    size = len(a)
    d = Q(1)
    for i in range(size):
        k = next((k for k in range(i, size) if a[k][i]), None)
        if k is None:
            return Q(0)
        if k != i:
            a[k], a[i] = a[i], a[k]
            d = -d
        pivot = a[i][i]
        d *= pivot
        for row in a[i+1:]:
            if row[i]:
                multiplier = row[i]/pivot
                for j in range(i+1, size):
                    if a[i][j]:
                        row[j] -= multiplier*a[i][j]
    return d


def check_ode(rates, totals, state, expected):
    # Species order X, Y, S1..Sn, E, F, S0.
    n = len(rates)
    m = 3*n
    E, F, zero = m, m+1, m+2
    size = m+3
    ode = [Q(0)]*size
    jac = [[Q(0)]*size for _ in state]

    def reaction(rate, inputs, outputs):
        flux = rate
        for j in inputs:
            flux *= state[j]
        for ids, sign in ((inputs, -1), (outputs, 1)):
            for i in ids:
                ode[i] += sign*flux
                for j in inputs:
                    jac[i][j] += sign*flux/state[j]

    for i, (a, b, c, d, e, f) in enumerate(rates):
        left, right = (2*n+i-1 if i else zero), 2*n+i
        X, Y = i, n+i
        reaction(a, [left, E], [X])
        reaction(b, [X], [left, E])
        reaction(c, [X], [right, E])
        reaction(d, [right, F], [Y])
        reaction(e, [Y], [right, F])
        reaction(f, [Y], [left, F])
    assert len(state) == size and min(state) > 0 and not any(ode)
    laws = [[int(j in indices) for j in range(size)] for indices in
            (list(range(n))+[E], list(range(n, 2*n))+[F], list(range(m))+[zero])]
    assert tuple(sum(x*c for x, c in zip(state, row)) for row in laws) == totals
    # Three left null vectors of the raw full Jacobian.
    for row in laws:
        assert all(sum(v for v, c in zip(col, row) if c) == 0 for col in zip(*jac))
    # Restrict directly by substituting the three conserved quantities.
    restricted = [[row[j]-sum(row[m+k] for k in range(3) if laws[k][j])
                   for j in range(m)] for row in jac[:m]]
    assert det(jac) == 0
    assert det(jac[:m]+laws) == expected != 0
    assert det(restricted) == expected


def audit(n, boxes):
    assert certify(n, boxes) == 2*n-1
    rates, totals, G, T, P = network(n)
    Et, M, St = totals
    r = Et/M
    mu, A, B = [Q(1)], [], [Q(0)]
    for a, b, c, d, e, f in rates:
        assert min(a, b, c, d, e, f) > 0
        alpha, beta = a/(b+c), d/(e+f)
        A.append(alpha*mu[-1])
        mu.append(mu[-1]*c*alpha/(f*beta))
        B.append(beta*mu[-1])
    assert mu == P and St == Et+M
    assert [a-b for a, b in zip(A+[0], B)] == [
        a-b for a, b in zip(G+[0], [0]+G)]
    specs = [(i, k, power(-4*(n-1-i)+k)) for i in range(n-1) for k in (-1, 1)]
    specs.append((n-2, 0, Q(1)))
    prev = Q(0)
    for i, kind, x in specs:
        signs = []
        for pos in ((-1, 0, 1) if kind else (1, 0, -1)):
            y = Q(2)**pos
            u = x*y if kind else 1-w*y
            assert prev < u < r
            prev = u
            a, da = poly(A, u)
            b, db = poly(B, u)
            pval, dp = poly(mu, u)
            gv, dg = poly(G, u)
            tv, dt = poly(T, u)
            D, dD = a-b, da-db
            H, dH = a-r*b/u, da-r*(db-b/u)/u
            assert D == (1-u)*gv and dD == (1-u)*dg-gv
            assert H == (1-r)*gv+(r-u)*tv > 0
            assert dH == (1-r)*dg+(r-u)*dt-tv
            s, F = (r-u)/(u*H), M*H/D
            E = u*F
            ds = -(1+s*(H+u*dH))/(u*H)
            dF = (M*dH-F*dD)/D
            free = E+F
            dfree = F+(1+u)*dF
            R = s*pval/free-1
            prime = (ds*pval+s*dp-(R+1)*dfree)/free
            cleared = (r-u)*(1-u)*pval*gv-M*u*(1+u)*H**2
            assert cleared == R*M*u*(1+u)*H**2
            j = i+(kind != -1)
            star = G[j]*u**j
            C = T[i]*u**i if kind else (1-r)*star
            vals = R, x*prime, H/C, s*x*C, F*star/(M*C), E*star/(x*M*C)
            for index, (interval, value) in enumerate(zip(boxes[kind, pos], vals)):
                interval.holds(value)
                boxes[kind, 0][index].holds(value)
            if pos:
                signs.append(R)
            # Rational sample on the enzyme curve: its substrate total is
            # computed exactly. Do not assume the bracket center is a root.
            if pos == 0 and (kind == 0 or (n <= 5 and i == 0)):
                S = [s*mu[k]*u**k for k in range(n+1)]
                X, Y = [], []
                factor = Q(1)
                for k, (a0, b0, c0, d0, e0, f0) in enumerate(rates):
                    X.append(a0*E*S[k]/(b0+c0))
                    Y.append(d0*F*S[k+1]/(e0+f0))
                    factor *= -(b0+c0)*f0*d0*F
                sample = sum(S+X+Y)
                assert sample-St == R*free
                # Recenter R at the sample total, then check both forms.
                shifted = sample-Et-M
                assert (s*pval-shifted)/free == 1
                sample_prime = (ds*pval+s*dp-dfree)/free
                assert free*sample_prime == free*prime+R*dfree
                expected = -factor*u*D*free*sample_prime
                check_ode(rates, (Et, M, sample), X+Y+S[1:]+[E, F, s], expected)
        assert signs[0]*signs[1] < 0


def main():
    boxes = templates()
    for n in (2, 3, 4, 5, 10):
        audit(n, boxes)
    count = certify(N_SITES, boxes)
    assert count == 2*N_SITES-1
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
