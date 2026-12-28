"""Ten hyperbolic limit cycles for one rational cubic Kolmogorov field."""
from fractions import Fraction as Q
from math import comb, lcm
import json

if not __debug__:
    raise RuntimeError("This certificate requires assertions. Run without -O.")

# In order: alpha, beta, mu, p20, p11, p02, q20, q11, q02.
# Subscripts refer to u = x - 1, v = y - 1. All nine use this denominator.
DEN = 10**240
NUM = (
    159759702832367072617139191549124451312646699068708784093658349495283609462167844205782601116968906463533046074559201261625828935488265764390085043289407002379558126353048921590316280707453378940892444690459816482293900252822867730610931756,
    771649589636311995811668360772732400180988107137844573870806422565605717561880993758803071237591774102050327359594402300985359751136675319961347417027165236124276528216770513106117860467699733994008855132689774730145684096896910742491190291,
    803529224561480509119783262424251770246233546528,
    -306937724065026578508940010138240773348180640692895735788762182045052509801044143455642761418878200966604469046578214215631965624970582846977384808444908673211654009711457366343403576932652059712284063728426844813886201036561883903812284586,
    2901847267938314481394097999112044354016687623285971434516865511713448363757516705707223770773915614832765926434055819045708194701330592170406550279241761191462664837263879748340805994800003969117065253574140487614675281204608487747804546082,
    -600912291804808009395742127343247149250273636391435561495197349747795235932214694609847486765592929624703720913890267911837144489071154807299380649075111390925935672113575564562325627249765372403852796665115780935622317518104860010765055374,
    -2992648862829421016783384982680497374742609279237349447658767174332308403008190178344433622088596149973616400823668876183805825716808893788581689029320587157021606758806676543794644485353642316256399230634062435842105416735498884490903515899,
    907111291340238831285349812343446653710935563098669380125960223786319459129771428902535608305110131976967790206276202181784117784120590758012979239948980435167603231810507665085455818160105766296198165458769734376815797084584418979682167509,
    1341635134696271268543933428862145550057985469639748522667599297230372773326617049372113939482818241237826641744243112128745892035816286651400961783205824746153262677079674743622824171522979961169380015990846477027343914619147355251762990462,
)
H_DEGREE = 24


def mul(p, q):
    out = {}
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            key = (i + k, j + l)
            out[key] = out.get(key, Q(0)) + a * b
    return out


def zero(d):
    return [Q(0)] * (d + 1)


def system():
    a, b, mu, p20, p11, p02, q20, q11, q02 = (Q(t, DEN) for t in NUM)
    assert b > 0 and mu > 0
    # Per-capita polynomials in the translated basis (u, v).
    p = {(1, 0): mu+a, (0, 1): -b, (2, 0): p20, (1, 1): p11, (0, 2): p02}
    q = {(1, 0): (1+a*a)/b, (0, 1): mu-a, (2, 0): q20, (1, 1): q11, (0, 2): q02}
    center = (Q(1), Q(1))
    assert min(center) > 0
    field = []
    for poly, axis in zip((p, q), ((1, 0), (0, 1))):
        assert all(type(c) is Q for c in poly.values())
        assert max(i+j for (i, j), c in poly.items() if c) == 2
        assert sum(c*(center[0]-1)**i*(center[1]-1)**j
                   for (i, j), c in poly.items()) == 0
        # Multiply by the actual population x = 1+u or y = 1+v.
        component = mul(poly, {(0, 0): Q(1), axis: Q(1)})
        assert max(i+j for (i, j), c in component.items() if c) == 3
        field.append(component)
    T = ((Q(1), Q(0)), (-a, b))
    U = ((Q(1), Q(0)), (a/b, 1/b))
    return center, field, T, U, mu, p, q


def coordinates(radius):
    center, field, T, U, mu, _, _ = system()
    for A, B in ((T, U), (U, T)):
        for i in range(2):
            for j in range(2):
                assert sum(A[i][k]*B[k][j] for k in range(2)) == int(i == j)
    # Bound the inverse image of the first nest in the original coordinates.
    for t, row in zip(center, U):
        assert radius * sum(map(abs, row)) < t/10
    u, v = [{(1, 0): s, (0, 1): t} for s, t in U]
    out = [[zero(k) for k in range(4)] for _ in T]
    for i, j in field[0].keys() | field[1].keys():
        term = {(0, 0): Q(1)}
        for factor in [u]*i + [v]*j:
            term = mul(term, factor)
        for row, comp in zip(T, out):
            c = sum(t*f.get((i, j), Q(0)) for t, f in zip(row, field))
            for (k, l), value in term.items():
                comp[k+l][l] += c*value
    F, G = out
    assert F[0] == G[0] == [0]
    assert F[1] == [mu, -1] and G[1] == [1, mu]
    return F, G


# A degree-d row lists coefficients of X^(d-j) Y^j in increasing j.
def lie(h, f, g):
    d, m = len(h)-1, len(f)-1
    out = zero(d+m-1)
    for j, v in enumerate(h):
        for k in range(m+1):
            if j < d:
                out[j+k] += (d-j)*v*f[k]
            if j:
                out[j+k-1] += j*v*g[k]
    return out


def radial(d):
    assert d % 2 == 0
    return [comb(d//2, j//2) if j % 2 == 0 else 0 for j in range(d+1)]


def rotation_solution(rhs):
    # Solve (-Y d_X + X d_Y) h = rhs, up to a radial correction
    # to rhs for even degrees. Sweep the two parities separately.
    d = len(rhs)-1
    h = zero(d)
    if d % 2 == 0:
        # Mean on the unit circle. The common factor cancels in the ratio.
        weights = [Q(1)]
        for j in range(0, d, 2):
            weights.append(weights[-1] * Q(j+1, d-j-1))
        r = radial(d)
        mean = (sum(w*rhs[2*j] for j, w in enumerate(weights))
                / sum(w*r[2*j] for j, w in enumerate(weights)))
        rhs = [v-mean*c for v, c in zip(rhs, r)]
    for j in range(0, d, 2):
        h[j+1] = (rhs[j] + ((d-j+1)*h[j-1] if j else 0))/(j+1)
    if d % 2 == 0:
        # Even coefficients are free up to a radial term. Set h[0] = 0.
        for j in range(1, d, 2):
            h[j+1] = (rhs[j] + (d-j+1)*h[j-1])/(j+1)
    else:
        for j in range(d, 0, -2):
            h[j-1] = (((j+1)*h[j+1] if j < d else 0) - rhs[j])/(d-j+1)
    assert lie(h, [0, -1], [1, 0]) == rhs
    grid = DEN
    return [Q(round(v*grid), grid) for v in h]


def certificate(F, G):
    H = {2: [Q(1, 2), Q(0), Q(1, 2)]}
    for d in range(3, H_DEGREE+1):
        rhs = zero(d)
        for k in (2, 3):
            if d+1-k in H:
                part = lie(H[d+1-k], F[k], G[k])
                rhs = [u-v for u, v in zip(rhs, part)]
        H[d] = rotation_solution(rhs)

    # Recompute the entire derivative from the actual rounded H,
    # retaining every term including linear dilation and the top degrees.
    P = {d: zero(d) for d in range(2, max(H)+3)}
    for m, h in H.items():
        for k in (1, 2, 3):
            d = m+k-1
            part = lie(h, F[k], G[k])
            P[d] = [a+b for a, b in zip(P[d], part)]
    L = {}
    residual = {}
    for d, row in P.items():
        if d % 2 == 0:
            L[d] = row[0]
            row = [v-L[d]*c for v, c in zip(row, radial(d))]
        residual[d] = sum(map(abs, row))
    assert all(type(c) is Q for row in H.values() for c in row)
    assert all(type(c) is Q for c in (*L.values(), *residual.values()))
    return H, L, residual


def local():
    radii = [Q(2**j, 10**12) for j in range(10)]
    R = 2*radii[-1]
    F, G = coordinates(R)
    # Linear rotation contributes exactly r^2 to XG-YF.
    angular_error = sum((sum(map(abs, F[k])) + sum(map(abs, G[k]))) * R**(k-1)
                        for k in (2, 3))
    assert angular_error < Q(1, 10**6)
    # Include linear dilation in the radial speed bound.
    radial_error = angular_error + abs(F[1][0])
    # Before the first exit from [s/2,2s], a turn changes r by
    # at most drift*s from the initial radius s (2*pi < 7).
    drift = 14*radial_error/(1-angular_error)
    assert drift < Q(1, 10**6)
    drift = Q(1, 10**6)

    H, L, residual = certificate(F, G)
    bounds = {d: sum(map(abs, h))*R**(d-2) for d, h in H.items() if d > 2}
    assert sum(d*v for d, v in bounds.items()) < Q(1, 10**6)

    # A full turn from either endpoint stays in its expanded shell.
    # All intermediate initial values stay between the shell extremes.
    previous = Q(0)
    count = 0
    for rho in radii[:-1]:
        left, right = rho*Q(14141, 10000), rho*Q(14143, 10000)
        assert previous < left < right and 2*right < R
        previous = right
        sign = (-1)**count
        for s, expected in ((left, sign), (right, -sign)):
            lo, hi = (1-drift)*s, (1+drift)*s
            error = sum(v*hi**d for d, v in residual.items())
            lower = sum(min(expected*v*lo**d, expected*v*hi**d)
                        for d, v in L.items()) - error
            assert lower > 0
        lo, hi = (1-drift)*left, (1+drift)*right
        # r*dP/dr has sign -sign, where P = dH/dt.
        slope = sum(d*min(-sign*v*lo**d, -sign*v*hi**d)
                    for d, v in L.items())
        slope -= sum(d*v*hi**d for d, v in residual.items())
        size = (sum(abs(v)*hi**d for d, v in L.items())
                + sum(v*hi**d for d, v in residual.items()))
        # |r*d(angular speed)/dr| <= 2*angular_error.
        assert slope*(1-angular_error) > 2*angular_error*size
        count += 1
    return count


# Clockwise square-polar coordinates about (36/25,49/50).
# R is the radius in units of 1/S, u in [0,1] parametrizes one step.
S = 10**18
M = 32
UNIT = M*S
CX, CY = 36*UNIT//25, 49*UNIT//50


def add(p, q):
    out = [0]*max(len(p), len(q))
    for i, v in enumerate(p):
        out[i] += v
    for i, v in enumerate(q):
        out[i] += v
    return out


def scale(p, a):
    return [v*a for v in p]


def prod(p, q):
    out = [0]*(len(p)+len(q)-1)
    for i, v in enumerate(p):
        for j, w in enumerate(q):
            out[i+j] += v*w
    return out


def rotate(a, b, turns):
    for _ in range(turns % 4):
        a, b = scale(b, -1), a
    return a, b


def integer_field():
    _, field, _, _, _, p, q = system()
    # Divergence minus p+q, with the same scale as both velocities.
    div = {}
    for poly, axis in ((p, 0), (q, 1)):
        for key, v in poly.items():
            n = key[axis]
            if n:
                k = list(key)
                k[axis] -= 1
                for idx in (key, tuple(k)):
                    div[idx] = div.get(idx, 0) + n*v
    field.append(div)
    factor = lcm(*(v.denominator for comp in field for v in comp.values()))
    rows = []
    for comp in field:
        row = []
        for (i, j), v in comp.items():
            c = factor*v*UNIT**(3-i-j)
            assert c.denominator == 1
            row.append((i, j, c.numerator))
        rows.append(row)
    return rows


def evaluate(field, X, Y, plus, times):
    # Inputs are UNIT times (x-1, y-1). Both velocities use
    # the same positive multiplier factor * UNIT**3.
    powers = []
    for z in (X, Y):
        vals = [[1]] if plus is add else [[1, 1]]
        for _ in range(3):
            vals.append(times(vals[-1], z))
        powers.append(vals)
    out = []
    for row in field:
        val = [0] if plus is add else [0, 0]
        for i, j, c in row:
            val = plus(val, scale(times(powers[0][i], powers[1][j]), c))
        out.append(val)
    return out


def equation(field, k, j, R):
    X, Y = rotate(scale(R, M), prod([j, 1], R), k)
    f, g = evaluate(field[:2], add([CX-UNIT], X), add([CY-UNIT], scale(Y, -1)), add, prod)
    A, B = rotate(f, scale(g, -1), -k)
    return prod(R, A), add(scale(B, M), prod([-j, -1], A))


def barrier(field, k, j, start, sign):
    # Construct a trial polynomial, then verify it independently.
    R = [start]
    for i in range(8):
        N, D = equation(field, k, j, R)
        assert D[0] > 0
        c = N[i] - sum(h*R[h]*D[i+1-h] for h in range(1, i+1))
        R.append(c//((i+1)*D[0]) + (sign*(S//10**9) if i == 0 else 0))
    N, D = equation(field, k, j, R)
    dR = [i*R[i] for i in range(1, len(R))]
    defect = add(prod(dR, D), scale(N, -1))
    assert sign*defect[0] > sum(map(abs, defect[1:])), (k, j, start, sign)
    return R


def isum(a, b):
    return [min(a)+min(b), max(a)+max(b)]


def imul(a, b):
    values = [x*y for x in a for y in b]
    return [min(values), max(values)]


PARTS = 4


def wedge(field, k, j, rows, part):
    # Horner interval bounds, rounded outward in units of 1/S.
    def bounds(row):
        lo = hi = row[-1]
        for c in row[-2::-1]:
            a, b = imul([lo, hi], [part, part+1])
            lo, hi = c + a//PARTS, c - (-b)//PARTS
        return lo, hi
    intervals = list(map(bounds, rows))
    lo = min(a for a, b in intervals)
    hi = max(b for a, b in intervals)
    assert S//100 < lo < hi
    phase = [j*PARTS + part, j*PARTS + part+1]
    a, b = imul(phase, [lo, hi])
    X, Y = rotate(scale([lo, hi], M), [a//PARTS, -((-b)//PARTS)], k)
    x, y = isum([CX], X), isum([CY], scale(Y, -1))
    assert min(x)*5 > 6*UNIT and min(y) > 0
    f, g, div = evaluate(field, isum(x, [-UNIT]), isum(y, [-UNIT]), isum, imul)
    A, B = rotate(f, scale(g, -1), -k)
    # Here D encloses PARTS times the scaled angular denominator.
    D = isum(scale(B, M*PARTS), imul(scale(phase, -1), A))
    assert min(D) > 0
    # The extra factor in D accounts for the subinterval length.
    num = min(imul(div, [lo, hi]))
    den = S*(max(D) if num >= 0 else min(D))
    return (10**12*num)//den


def equilibria():
    # Outside (1,1) write y-1 = t*(x-1). The vertical case would
    # require a common zero of p01+p02*v and q01+q02*v.
    _, _, _, _, _, p, q = system()

    def split(poly):
        return ([poly[1, 0], poly[0, 1]],
                [poly[2, 0], poly[1, 1], poly[0, 2]])
    pl, pq = split(p)
    ql, qq = split(q)
    f = add(prod(pl, qq), scale(prod(ql, pq), -1))
    # The leading coefficient excludes the vertical case.
    assert f[3] < 0 and f[2]**2 < 3*f[1]*f[3]
    t = [Q(-47089, 10**6), Q(-47088, 10**6)]

    def at(c, s):
        return sum(v*s**i for i, v in enumerate(c))
    assert at(f, t[0]) > 0 > at(f, t[1])

    def interval(c):
        return isum([c[0]], imul(t, isum([c[1]], imul(t, [c[2]]))))
    den = interval(pq)
    assert max(den) < 0
    u = imul(interval(pl+[0]), [-1/v for v in den])
    v = imul(t, u)
    x, y = isum([1], u), isum([1], v)
    assert Q(144, 100) < min(x) <= max(x) < Q(1441, 1000)
    assert Q(979, 1000) < min(y) <= max(y) < Q(98, 100)

    # Check trace and determinant of the population field there.
    def jac_row(l, h, z):
        return (imul(z, isum([l[0]], isum(scale(u, 2*h[0]), scale(v, h[1])))),
                imul(z, isum([l[1]], isum(scale(u, h[1]), scale(v, 2*h[2])))))
    a, b = jac_row(pl, pq, x)
    c, d = jac_row(ql, qq, y)
    trace = isum(a, d)
    det = isum(imul(a, d), scale(imul(b, c), -1))
    assert max(trace) < 0 and max(imul(trace, trace)) < 4*min(det)


def outer():
    field = integer_field()
    a, b = 23955*S//100000, 23965*S//100000
    starts = [a, a, b, b]
    integral = 0
    for k in range(5):
        for j in range(0 if k == 0 else -M, 0 if k == 4 else M):
            rows = [barrier(field, k, j, s, sign)
                    for s, sign in zip(starts, (-1, 1, -1, 1))]
            for part in range(PARTS):
                integral += wedge(field, k, j, rows, part)
            starts = list(map(sum, rows))
            assert 0 < starts[0] < starts[1] < starts[2] < starts[3]
    assert integral > 24*10**10
    assert starts[1] < 23954*S//100000
    assert starts[2] > 23968*S//100000
    assert starts[1] < a < b < starts[2]
    return 1


if __name__ == "__main__":
    equilibria()
    count = str(local() + outer())
    print(json.dumps({"interval": [count, count]}))
