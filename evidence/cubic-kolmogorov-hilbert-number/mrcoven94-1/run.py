"""Nine annuli in the open quadrant for one rational cubic Kolmogorov field."""
from fractions import Fraction as Q
from math import comb
import json

if not __debug__:
    raise RuntimeError("This certificate requires assertions. Run without -O.")

# In order: alpha, beta, mu, p20, p11, p02, q20, q11, q02.
# Subscripts refer to u = x - 1, v = y - 1. All nine use this denominator.
DEN = 10**240
NUM = (
    -4914977384722542342302944269909613178331086049847415568134479758670604907326855998493259118282608239061672861693087081549354184485300471425409304703639730800468172309502671376008029668001511412697953349515609499020148746732892194099033128,
    1202061526063280912935228915942266379624561911476265723650527524790026362738106646157914455695807055249747620597159904826725571871655170744543906934086754154254463529424535001386205719590928767867333918694688434778110232913633917076702311152,
    -439167415433351305163103852351971597,
    -140278448814058395900030444028179409241542877896410363995722359266289251369465891538123246502206547581126148601830531942283997505670680478850414029272784942105523988424653777618120888770049292969110490623186835040397948607510307427358146468,
    -578906421971514365751793817064957693911916024223676441182194581511708863795242803694615000602103226492613920056320300120865996939134514079206522092866411460679939406039751223165169133915159289660409937350672778070696369629955278168919030269,
    -296615131635369711421494221929827309495617766306062374514005705707727368520676300266378535087012843637515278452372356061311219494235526226225403834290958380836194698917789412134095096721860020047779164690761395920013307988748155157133517597,
    142700825036516996869300058814689124348927152331779871794930619207600241074088594536177860705780573565950590556775576562257185080173868329921717067606439792469479881625470286359250751738842718012398745387293524400811084155392196045484638853,
    580983969831442403693020283685123614617702897088415585130962601485307960475969065699413865502369315096637012215745977008503773693292281910557308436063564348504291678235712058174351975033151575645006039519013085978942376984382444929056207545,
    292640267786577958971775641647581744232119998582442211820351091761181884793497068395138219585956454309124441272195383060767314393673247800383028054266616339391829600190218988525091612791544829242703279502134519213154046555231673874087479980,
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
    assert b > 0 and mu < 0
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
    return center, field, T, U, mu


def coordinates(radius):
    center, field, T, U, mu = system()
    for A, B in ((T, U), (U, T)):
        for i in range(2):
            for j in range(2):
                assert sum(A[i][k]*B[k][j] for k in range(2)) == int(i == j)
    # There is only one disk. Bound its entire inverse image about (1,1).
    for t, row in zip(center, U):
        assert radius * sum(map(abs, row)) < t/2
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


def verify():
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
    assert drift < Q(1, 50000)

    H, L, residual = certificate(F, G)
    bounds = {d: sum(map(abs, h))*R**(d-2) for d, h in H.items() if d > 2}
    assert sum(d*v for d, v in bounds.items()) < Q(1, 10**6)
    eta = 2*sum(bounds.values())
    assert eta < 1
    assert (1-eta)*R**2 > radii[-1]**2

    previous = Q(0)
    signs = []
    shells = []
    for rho in radii:
        lo, hi = rho*Q(9999, 10000), rho*Q(10001, 10000)
        assert previous < lo < hi < R
        previous = hi
        assert (1+eta)*lo**2 < rho**2 < (1-eta)*hi**2
        # Bound P on the entire shell, including both radial endpoints.
        error = sum(v*hi**d for d, v in residual.items())
        lower, upper = -error, error
        for d, v in L.items():
            a, b = v*lo**d, v*hi**d
            lower += min(a, b)
            upper += max(a, b)
        assert lower > 0 or upper < 0, len(signs)
        sign = 1 if lower > 0 else -1
        margin = lower if sign == 1 else -upper
        assert margin > Q(1, 10**230)
        assert margin > 10**10 * error
        assert 20*margin > sum(abs(v)*hi**d for d, v in L.items())
        signs.append(sign)
        shells.append((lo, hi))
    assert signs[0] == -1
    assert all(a*b == -1 for a, b in zip(signs, signs[1:]))
    # Rational transversal intervals (s,0) in normalized coordinates.
    # The trajectory from either endpoint stays in its sign shell for
    # the entire turn. Interior points of the interval stay in the disk.
    previous = Q(0)
    for i in range(len(signs)-1):
        left = radii[i]*Q(20001, 20000)
        right = radii[i+1]*Q(19999, 20000)
        assert previous < left < right and 2*right < R
        assert radii[i]**2 < (1-eta)*left**2
        assert (1+eta)*right**2 < radii[i+1]**2
        for s, (lo, hi) in zip((left, right), shells[i:i+2]):
            assert lo < (1-drift)*s <= (1+drift)*s < hi
        previous = right
    return len(signs)-1


if __name__ == "__main__":
    count = str(verify())
    print(json.dumps({"interval": [count, count]}))
