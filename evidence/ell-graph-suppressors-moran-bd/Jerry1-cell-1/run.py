"""Exact balanced ell-graph fixation and the sharp quadratic bounds in the README.

Default: verify the finite range and the comparison certificate. With
--function N: emit the indexed forest polynomial description for one order.
Only integer arithmetic and fractions are used. No files or network needed.
"""
import json
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, isqrt, lcm
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

END = 1 << 20   # all pairs of half codes from a 20-bit alphabet
KEYS = [(u, v, e, f) for u, v, e, f in product(range(5), range(5), range(2), range(2))
        if 1 <= u+v+e+f <= 4 and (u, v, e, f) <= (v, u, f, e)]
assert len(KEYS) == 22


def exact(a, b):
    q, rem = divmod(a, b)
    assert rem == 0
    return q


def horner(coeffs, x):
    y = 0
    for c in reversed(coeffs):
        y = y*x+c
    return y


def envelope(n):
    """Common positive denominator followed by the numerators of K, T, M."""
    d = 6*(n-1)**2
    h = (2*n+1)*(3*n**3+22*n*n+51*n+20)
    g = 4*n*(n+1)**2*(4*n*n+n-1)
    t = 4*n*horner([78, -183, -1093, 2468, 5091, -11140, -12177,
                    24256, 19703, -24721, -22482, 1224, 2592], n)
    den = 18*(n-1)**5*(2*n-1)**2*(3*n+1)*(3*n+2)*(6*n*n+n-3)
    return den, h*exact(den, d), 2*t, g*exact(den, 3*(n-1)**3)


def orbit(i, j, a, b):
    return min((i, j, a, b), (j, i, b, a))


def rates(n, z):
    """Yield unweighted gains and losses by target class for a count state."""
    i, j, a, b = z
    m = n+1
    up = ((n-i)*(m*(i+j)+2*n*a), (n-j)*(m*(i+j)+2*n*b),
          (1-a)*(m*i+2*n*b), (1-b)*(m*j+2*n*a))
    down = (i*(m*(2*n-i-j)+2*n*(1-a)), j*(m*(2*n-i-j)+2*n*(1-b)),
            a*(m*(n-i)+2*n*(1-b)), b*(m*(n-j)+2*n*(1-a)))
    for direction, weights in ((1, up), (-1, down)):
        for k, weight in enumerate(weights):
            if weight:
                dest = list(z)
                dest[k] += direction
                yield orbit(*dest), weight, direction


def certificate(n, s):
    """Decode the integer witness in the monomial order in the README."""
    x = exact(n-5, 5)  # certificate interpolation nodes only
    it = iter(WITNESS)
    v0 = v = w = 0
    coeff = dict.fromkeys(KEYS, 0)
    for l in range(7):
        power = x**l
        if l < 6:
            z = power * next(it)
            v0 += z
            w += power*s*next(it)
            v += z+power*s*next(it)
        for j in range(2, 6):
            scale = power*s**j
            if l < 6:
                v += scale*next(it)
            for key in KEYS:
                coeff[key] += scale*next(it)
    assert next(it, None) is None
    terms = [(u, j, e, f, c*n**(4-u-j))
             for (u, j, e, f), c in coeff.items() if c]
    c0 = n**4*(n+3)*v
    c1 = s*n**3*(n-1)*v0
    c2 = n**3*w

    @lru_cache(None)
    def value(i, j, a, b):
        return (c0 + c1*(i+j-n*(a+b)) + c2*((n+1)*(i+j)+2*n*(a+b))
                + sum(c*(i**u*j**v*a**e*b**f + j**u*i**v*b**e*a**f)
                      for u, v, e, f, c in terms))
    return value


def differences(values):
    while values:
        yield values[0]
        values = [b-a for a, b in zip(values, values[1:])]


def controls(n, s):
    """Hypergeometric controls for each of three tip slices and four endpoints."""
    B = certificate(n, s)
    r = 1+s
    out = []
    weights = [[comb(h, u)*factorial(5-u)*factorial(u)*comb(n, u)
                for u in range(h+1)] for h in range(6)]
    for a, b in ((0, 0), (1, 0), (1, 1)):
        grid = {}
        for i in range(7):
            for j in range(7-i):
                z = (i, j, a, b)
                y = B(*z)
                # This is polynomial evaluation, including possible i or j > n.
                grid[i, j] = sum(c*(B(*dest)-r*y if direction == 1 else r*B(*dest)-y)
                                 for dest, c, direction in rates(n, z))
        dd = {}
        for j in range(7):
            for u, val in enumerate(differences([grid[i, j] for i in range(7-j)])):
                dd[u, j] = val
        mixed = {}
        for u in range(7):
            for v, val in enumerate(differences([dd[u, j] for j in range(7-u)])):
                if u+v == 6:
                    assert not val
                elif val:
                    mixed[u, v] = val
        for wy in weights:
            for wx in weights:
                out.append(sum(dx*wy[v]*wx[u] for (u, v), dx in mixed.items()
                               if u < len(wx) and v < len(wy)))
    C = B(0, 0, 0, 0)
    A = n*B(1, 0, 0, 0)+B(0, 0, 1, 0)-(n+1)*C
    E = B(n, n, 1, 1)-C
    B.cache_clear()
    return out+[C, A, 2*A-E, (2*n+2)*s*C-E]


LOW = [z for z in product(range(4), range(4), range(2), range(2))
       if 1 <= sum(z) <= 3 and z == orbit(*z)]
assert len(LOW) == 13


def low_solve(n, s, B):
    """Solve the tilted equations on layers 1, 2, 3. Return D, D times corrected A."""
    C = B(0, 0, 0, 0)
    r, m = s+1, n+1
    matrix = [[0]*14 for _ in range(14)]
    for i, z in enumerate(LOW):
        row = matrix[i]
        for dest, weight, direction in rates(n, z):
            row[i] += weight*(r if direction == 1 else 1)
            coeff = weight*(r if direction == -1 else 1)
            if dest in LOW:
                row[LOW.index(dest)] -= coeff
            else:
                assert sum(dest) in (0, 4)
                row[-1] += coeff*B(*dest)
    matrix[-1][LOW.index(orbit(1, 0, 0, 0))] = -n
    matrix[-1][LOW.index(orbit(0, 0, 1, 0))] = -1
    # Fraction-free elimination of the bordered matrix. No division is rounded.
    D = 1
    for k in range(13):
        pivot = matrix[k]
        assert pivot[k] > 0
        for i in range(k+1, 14):
            row = matrix[i]
            for j in range(k+1, 14):
                row[j] = exact(pivot[k]*row[j]-pivot[j]*row[k], D)
        D = pivot[k]
    W = matrix[-1][-1]-m*C*D
    return D, W


def tightened(n, s):
    """Return D, D*A' and the cleared scalar certificate after the three-layer solve."""
    B = certificate(n, s)
    C = B(0, 0, 0, 0)
    m = n+1
    D, W = low_solve(n, s, B)
    B.cache_clear()
    den, k0, t, leading = envelope(n)
    a, b = 6-4*n*s, 6+(2*n+3)*s
    G = (b*(k0+t*s+leading*s*s)+den*a)*W-den*b*m*s*C*D
    return [D, W, G]


def interpolate(samples):
    """Vector-valued polynomial at the consecutive integers starting at 0."""
    width = len(samples[0])
    values = [[0]*width for _ in samples]
    basis = [1]
    for i in range(len(samples)):
        factor = factorial(i)
        coeff = [exact(x, factor) for x in samples[0]]
        for j, w in enumerate(basis):
            if w:
                values[j] = [x+w*t for x, t in zip(values[j], coeff)]
        basis = [x-i*y for x, y in zip([0]+basis, basis+[0])]
        samples = [[b-a for a, b in zip(u, v)] for u, v in zip(samples, samples[1:])]
    return values


def positive_polynomials(evaluate, dx, ds, base=5):
    """Check every bivariate coefficient. Return each polynomial's support."""
    fits = [interpolate([evaluate(base*(x+1), j) for j in range(ds+1)]) for x in range(dx+1)]
    supports = [set() for _ in fits[0][0]]
    for j, col in enumerate(zip(*fits)):
        for l, row in enumerate(interpolate(list(col))):
            for index, val in enumerate(row):
                if val < 0:
                    raise ArithmeticError((evaluate.__name__, index, l, j, val))
                if val:
                    supports[index].add((l, j))
    return supports


def uniform_certificate():
    # The common-denominator numerator of T has degree 13 in n.
    translated = interpolate([[envelope(5+x)[2]] for x in range(14)])
    assert all(row[0] > 0 for row in translated)
    ctl = positive_polynomials(controls, 17, 6)
    assert len(ctl) == 112
    C, A, V, U = ctl[108:]
    assert (0, 0) in C and (0, 5) in C
    assert (0, 1) in A and (0, 1) in U
    assert min(j for _, j in A | U) == 1
    assert all(j >= 3 for supp in ctl[:108]+[V] for _, j in supp)
    D, W, G = positive_polynomials(tightened, 51, 21)
    assert (0, 0) in D and (0, 13) in D
    assert (0, 1) in W and (0, 17) in W and max(j for _, j in W) == 17
    assert (0, 2) in G and min(j for _, j in G) == 2 and max(j for _, j in G) <= 18
    print("Positive drift coefficients:", sum(map(len, ctl[:108])),
          " positive tightened endpoint coefficients:", len(G), file=sys.stderr)


def ell_index(x, y):
    """Sort the two half codes 2*count + tip and rank the unordered pair."""
    if x < y:
        x, y = y, x
    return x * (x + 1) // 2 + y


def ell_arc(n, k, slot):
    """Return (destination, coefficient, degree) or None for an empty slot.

    Slots select half, target (core or tip), and gain or loss. Remove
    self loops and multiply rates by total fitness times 2n(n+1).
    Each source in the core then has factor n+1 and each tip factor 2n.
    For equal halves distinct slots still count their full multiplicity.
    """
    x = (isqrt(8*k + 1) - 1) // 2
    y = k - x*(x + 1)//2
    if slot & 4:
        x, y = y, x
    i, a = divmod(x, 2)
    j, b = divmod(y, 2)
    gain = slot & 1
    if not gain:
        i, j, a, b = n-i, n-j, 1-a, 1-b
    if slot & 2:
        c = (1-a) * ((n+1)*i + 2*n*b)
        step = 1
    else:
        c = (n-i) * ((n+1)*(i+j) + 2*n*a)
        step = 2
    if c:
        return ell_index(x + (2*gain-1)*step, y), c, gain


def forest_term(n, word):
    """Return (A_w, B_w, d). Trace paths with constant auxiliary space."""
    end = ell_index(2*n+1, 2*n+1)
    weight, degree, starts = 1, 0, 0
    for k in range(1, end):
        arc = ell_arc(n, k, word[k-1])
        if arc is None:
            return 0, 0, 0
        dest, c, power = arc
        weight *= c
        degree += power
        for _ in range(end-1):
            if dest in (0, end):
                break
            arc = ell_arc(n, dest, word[dest-1])
            if arc is None:
                return 0, 0, 0
            dest = arc[0]
        else:
            return 0, 0, 0
        if dest == end:
            if k == ell_index(1, 0):
                starts += 1
            if k == ell_index(2, 0):
                starts += n
    return starts*weight, (n+1)*weight, degree


def ell_polynomials(n, r):
    """Evaluate (A(r), B(r)) efficiently for small n by eliminating vertices.

    Add a source feeding the two starting orbits. Eliminating k reroutes
    each incoming weight through its exits in their relative proportions.
    Discard induced self loops. This is a Laplacian Schur complement, so
    the product of eliminated exit sums equals the transient determinant.
    The final source weights sum to n+1 and preserve absorption probabilities.
    """
    if not isinstance(r, (int, Fraction)) or r <= 0 or n < 2:
        raise ValueError("require n >= 2 and positive exact rational fitness")
    r = Fraction(r)
    end = ell_index(2*n+1, 2*n+1)
    rows = [{ell_index(1, 0): Fraction(1), ell_index(2, 0): Fraction(n)}]
    for k in range(1, end):
        row = {}
        for slot in range(8):
            arc = ell_arc(n, k, slot)
            if arc:
                dest, c, power = arc
                row[dest] = row.get(dest, 0) + c*r**power
        rows.append(row)
    product = Fraction(1)
    for k in reversed(range(1, end)):
        exits = rows.pop()
        total = sum(exits.values())
        product *= total
        for i, row in enumerate(rows):
            incoming = row.pop(k, 0)
            if incoming:
                factor = incoming / total
                for dest, value in exits.items():
                    # Row zero is the extra source, distinct from root zero.
                    if i == 0 or dest != i:
                        row[dest] = row.get(dest, 0) + factor*value
    return product*rows[0][end], product*(n+1)


def triangular_polynomials(n, seeds):
    """Verify a full polynomial solution by solving from the loss-only end."""
    # The trial denominator is given constant first, using reflection to
    # pack the list. Every coefficient is checked by the recurrence.
    end = ell_index(2*n+1, 2*n+1)
    length = end-n
    q = list(seeds) + list(reversed(seeds[:length-len(seeds)]))
    assert len(q) == length and min(q) > 0
    layers = [[] for _ in range(2*n+3)]
    moves = {}
    for k in range(1, end):
        x = (isqrt(8*k+1)-1)//2
        y = k-x*(x+1)//2
        layers[(x+1)//2+(y+1)//2].append(k)
        down, up = [], []
        for slot in range(8):
            edge = ell_arc(n, k, slot)
            if edge:
                dest, c, gain = edge
                (up if gain else down).append((dest, c))
        moves[k] = down, up, sum(c for _, c in down)
    before = [0]*(end+1)
    top = []
    for value in q:
        curr = [0]*end+[value]
        for layer in layers:
            for k in layer:
                down, up, diag = moves[k]
                t = sum(c*curr[i] for i, c in down)
                t += sum(c*(before[i]-before[k]) for i, c in up)
                curr[k] = exact(t, diag)
        top.append(curr[1]+n*curr[3])
        before = curr
    assert all(v == q[-1] for v in before[1:])
    def shift(p):
        return [sum(p[k]*comb(k, j) for k in range(j, len(p))) for j in range(len(p))]
    return shift(top), shift([(n+1)*v for v in q])


def times(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def minus(a, b):
    c = [0]*max(len(a), len(b))
    for i, x in enumerate(a):
        c[i] += x
    for i, x in enumerate(b):
        c[i] -= x
    return c


def _labelled_solve(rows):
    """Integer row operations, followed by rational back substitution."""
    size = len(rows)
    for k, pivot in enumerate(rows):
        if not pivot[k]:
            raise ArithmeticError("zero pivot")
        for i in range(k + 1, size):
            row = rows[i]
            if row[k]:
                tail = [pivot[k] * row[j] - row[k] * pivot[j]
                        for j in range(k + 1, size + 1)]
                divisor = gcd(*tail)
                row[k:] = [0] + [a // divisor for a in tail]
    values = [Fraction(0)] * size
    for i in reversed(range(size)):
        row = rows[i]
        rhs = row[-1] - sum(row[j] * values[j] for j in range(i + 1, size)
                            if row[j])
        values[i] = Fraction(rhs) / row[i]
    return values


def labelled_checks():
    """Solve at random rational fitnesses and verify every labelled equation."""
    rng = Random(20261231)
    results = {}
    for order in range(6, 15, 2):
        n = order // 2 - 1
        a, b = order - 2, order - 1
        edges = [(u, v) for u in range(a) for v in range(u)]
        edges += [(u, a if u < n else b) for u in range(a)] + [(a, b)]
        degree = [0] * order
        for u, v in edges:
            degree[u] += 1
            degree[v] += 1
        scale = lcm(*degree)
        arcs = [(1 << u, 1 << v, scale // degree[u])
                for x, y in edges for u, v in ((x, y), (y, x))]

        # Use permutations within sides and exchange of sides only to
        # propose values. The final check needs no symmetry assumption.
        full = (1 << order) - 1
        half = (1 << n) - 1
        classes = {}
        index = []
        for s in range(full + 1):
            left = ((s & half).bit_count(), (s >> a) & 1)
            right = (((s >> n) & half).bit_count(), s >> b)
            key = tuple(sorted((left, right)))
            index.append(classes.setdefault(key, len(classes)))

        # Store the two parts of each labelled row separately. Equal-type
        # replacements cancel in the harmonic equation.
        moves = []
        for s in range(full + 1):
            gain, loss = {}, {}
            for source, target, weight in arcs:
                if bool(s & source) != bool(s & target):
                    part = gain if s & source else loss
                    dest = s ^ target
                    part[dest] = part.get(dest, 0) + weight
            moves.append((gain, loss))

        results[order] = []
        size = len(classes) - 2
        for p in rng.sample(range(18, 69), 3):
            r = Fraction(p, 17)
            rows = [None] * size
            for s in range(1, full):
                i = index[s] - 1
                if rows[i] is not None:
                    continue
                row = [0] * (size + 1)
                for factor, part in zip((p, 17), moves[s]):
                    for dest, weight in part.items():
                        row[i] += factor * weight
                        if dest == full:
                            row[-1] += factor * weight
                        elif dest:
                            row[index[dest] - 1] -= factor * weight
                rows[i] = row
            sol = [Fraction(0), *_labelled_solve(rows), Fraction(1)]
            den = lcm(*(v.denominator for v in sol))
            nums = [v.numerator * (den // v.denominator) for v in sol]
            f = [nums[i] for i in index]
            if f[0] != 0 or f[full] != den:
                raise ArithmeticError("incorrect absorbing values")
            # Uniqueness follows since every mixed state can reach an
            # absorbing state along a spanning tree with positive probability.
            for s, parts in enumerate(moves):
                residual = sum(factor * weight * (f[dest] - f[s])
                               for factor, part in zip((p, 17), parts)
                               for dest, weight in part.items())
                if residual:
                    raise ArithmeticError((order, r, s, residual))
            fixation = Fraction(sum(f[1 << u] for u in range(order)), order * den)
            results[order].append((r, fixation))
    return results


# The second comparison bounds fixation from below and normalized F from below.
LOWER_KEYS = [(u, v, e, f) for u, v, e, f in product(range(6), range(6), range(2), range(2))
              if 1 <= u+v+e+f <= 5 and (u, v, e, f) <= (v, u, f, e)]
assert len(LOWER_KEYS) == 32
LNUM = (203600, 4311660, 37814604, 183475369, 552828672, 1098862610,
        1494442959, 1424686960, 967502424, 472170776, 165710634, 41414929,
        7188592, 823442, 55971, 1710)
LDEN = (97200, 1406160, 6737040, 11674530, -780516, -21783438, -16993152,
        2662740, 9559080, 5529492, 1606608, 260874, 22572, 810)


def neutral_slope(n):
    return Fraction(horner(LNUM, n), horner(LDEN, n))


def lower_parameters(n, s):
    """Return den, den*(K+L*s+M*s^2)."""
    d = (n-1)*horner(LDEN, n)
    p = exact(d, 6*(n-1)**2)*(2*n+1)*(3*n**3+22*n*n+51*n+20)
    p += s*horner(LNUM, n)*(n-1)
    p += s*s*exact(d, 3*(n-1)**3)*4*n*(n+1)**2*(4*n*n+n-1)
    return d, p


@lru_cache(None)
def lower_rows(n):
    """Specialize all the coefficient polynomials at X=n/9-1."""
    x = exact(n-9, 9)
    assert len(LOWER_DATA) == 161
    assert len(LOWER_DATA[0]) <= 24 and all(len(v) <= 5 for v in LOWER_DATA[1:3])
    assert all(len(v) <= 27 for v in LOWER_DATA[3:29])
    assert all(len(v) <= 4 for v in LOWER_DATA[29:])
    return tuple(horner(row, x) for row in LOWER_DATA)


def lower_witness(n, s):
    it = iter(lower_rows(n))
    weight = next(it)
    alpha = s*s*(next(it)+s*next(it))*weight*(n+1)**3
    c0 = 0
    coeff = dict.fromkeys(LOWER_KEYS, 0)
    for j in range(8):
        factor = s**j*(1 if j <= 3 else weight)
        c0 += factor*next(it)
        for k in LOWER_KEYS:
            if j >= 4 or sum(k) <= j:
                coeff[k] += factor*next(it)
    assert next(it, None) is None
    c0 *= n**5
    terms = [(u, v, e, f, c*n**(5-u-v))
             for (u, v, e, f), c in coeff.items() if c]

    @lru_cache(None)
    def value(i, j, a, b):
        return c0 + sum(c*(i**u*j**v*a**e*b**f + j**u*i**v*b**e*a**f)
                        for u, v, e, f, c in terms)
    return value, alpha


def truncation(k, d, s):
    """2^d times the first d+1 binomial terms of (1+s/2)^k."""
    return sum(comb(k, j)*s**j*2**(d-j) for j in range(min(k, d)+1))


def geometric_drift(n, s, alpha, i, j, a, b):
    """Polynomial lower bound on minus the geometric term's tilted drift."""
    h, t, m = i+j, a+b, n+1
    core = m*h*(2*n-h)+2*n*(i*(1-a)+j*(1-b))
    z = exact(alpha, 64*m**t)*core*truncation(h-1, 4, s)*(m+s)**t
    if t:
        tips = n*m*((n-i)*a+(n-j)*b)+2*n*n*t*(2-t)
        z += exact(alpha, 16*m**(t+1))*tips*truncation(h, 4, s)*(m+s)**(t-1)
    return s*s*z


def lower_controls(n, s):
    B, alpha = lower_witness(n, s)
    r = s+1
    out = []
    weights = [[comb(i, u)*factorial(6-u)*factorial(u)*comb(n, u)
                for u in range(i+1)] for i in range(7)]
    for a, b in ((0, 0), (1, 0), (1, 1)):
        grid = {}
        for i in range(8):
            for j in range(8-i):
                z = i, j, a, b
                y = B(*z)
                rev = sum(c*(r*y-B(*dest) if sign == 1 else y-r*B(*dest))
                          for dest, c, sign in rates(n, z))
                grid[i, j] = rev+geometric_drift(n, s, alpha, *z)
        # The polynomial and the geometric part have already been added
        # at the same state. Form size-six controls of this sum.
        dd = {}
        for j in range(8):
            for u, val in enumerate(differences([grid[i, j] for i in range(8-j)])):
                dd[u, j] = val
        mixed = {}
        for u in range(8):
            for v, val in enumerate(differences([dd[u, j] for j in range(8-u)])):
                if u+v == 7:
                    assert not val
                elif val:
                    mixed[u, v] = val
        for wy in weights:
            for wx in weights:
                out.append(sum(dx*wy[v]*wx[u] for (u, v), dx in mixed.items()
                               if u < len(wx) and v < len(wy)))
    c = B(0, 0, 0, 0)
    e = B(n, n, 1, 1)-c
    B.cache_clear()
    den, p = lower_parameters(n, s)
    return out+[alpha, c, (2*n+2)*s*c-e, den, p-den]


def lower_endpoint(n, s):
    P, alpha = lower_witness(n, s)
    m, N = n+1, 2*n+2

    def value(i, j, a, b):
        h, t = i+j, a+b
        assert h+t <= 4
        return P(i, j, a, b) + exact(alpha, 2**h*m**t)*(2+s)**h*(m+s)**t

    C = value(0, 0, 0, 0)
    E_low = P(n, n, 1, 1) + exact(alpha, 32*m*m)*truncation(2*n, 5, s)*(m+s)**2-C
    D, W = low_solve(n, s, value)
    P.cache_clear()
    d, p = lower_parameters(n, s)
    b = 6+3*(N-1)*s+(N-1)*(N-2)*s*s
    return [D, D*E_low-2*W, d*b*m*s*C*D-(b*p+6*d)*W]


def lower_certificate():
    # The two rational endpoint formulas have positive denominators at n>=4.
    # LDEN has a double root at 1, so d/(n-1)^3 below is a polynomial.
    assert sum(LDEN) == sum(i*t for i, t in enumerate(LDEN)) == 0
    assert all(t % 6 == 0 for t in LDEN)
    assert all(t % (64*factorial(5)) == 0 for row in LOWER_DATA[1:3] for t in row)
    cross = []
    for n in range(4, 31):
        den, _, t, _ = envelope(n)
        d = horner(LDEN, n)
        cross.append([d, t*d-den*horner(LNUM, n)])
    # The cleared numerator of T-L has degree at most 26.
    coeff = interpolate(cross)
    assert all(a >= 0 and b > 0 for a, b in coeff) and coeff[0][0] > 0
    ctl = positive_polynomials(lower_controls, 39, 11, 9)
    assert len(ctl) == 152
    alpha, c, z, den, pm = ctl[147:]
    assert (0, 0) in c and (0, 1) in z and (0, 2) in alpha
    assert (0, 0) in den and (0, 0) in pm
    assert min(j for _, j in alpha) == 2
    assert all(j >= 4 for supp in ctl[:147] for _, j in supp)
    D, E, G = positive_polynomials(lower_endpoint, 76, 24, 9)
    assert (0, 0) in D and (0, 3) in G
    assert min(j for _, j in E) == 4 and min(j for _, j in G) == 3
    print("Reverse drift coefficients:", sum(map(len, ctl[:147])),
          " positive reverse endpoint coefficients:", len(G), file=sys.stderr)


def check_small(n):
    """Exact polynomials, including the optimal constrained upper quadratic."""
    N = 2*n+2
    P, Q = triangular_polynomials(n,DEN[n])
    R = [comb(N-1, j) for j in range(N)]
    S = [comb(N, j+1) for j in range(N)]
    gap = minus(times(R, Q), times(S, P))
    assert Q[0] > 0 and min(Q) >= 0 and N*P[0] == Q[0]
    assert min(gap) >= 0 and gap[0] == 0 and gap[1] > 0
    a = times(times(R, Q), minus(S, [N]))
    b = times(S, gap)
    while not a[-1]:
        a.pop()
    while not b[-1]:
        b.pop()
    assert len(a) == len(b)+2 and not a[0] and not b[0]
    K = Fraction(a[1], b[1])
    L = (a[2]-K*b[2])/b[1]
    M = Fraction(a[-1], b[-1])
    T = (a[-2]-M*b[-2])/b[-1]
    den, k, t, q = envelope(n)
    assert (den*K, den*T, den*M) == (k, t, q)
    assert (L > T if n <= 3 else T > L)
    if n <= 3:
        assert L == {2: Fraction(1495481, 8425), 3: Fraction(595854311, 4385907)}[n]
    # Clear the only possible extra rational denominator, that of L.
    slope = max(L, T)
    scale = lcm(den, slope.denominator)
    poly = [exact(c.numerator*scale, c.denominator) for c in (K, slope, M)]
    diff = minus(times(b, poly), [x*scale for x in a])
    assert min(diff) >= 0 and max(diff) > 0
    C = (a[3]-K*b[3]-L*b[2])/b[1]
    assert 0 < C < M
    assert L == neutral_slope(n)
    scale = lcm(K.denominator, L.denominator, C.denominator)
    poly = [exact(c.numerator*scale, c.denominator) for c in (K, L, C)]
    reverse = minus([x*scale for x in a], times(b, poly))
    assert min(reverse) >= 0 and max(reverse) > 0
    return P, Q


def check_labeled(expanded):
    """Compare the forest weights with complete labelled harmonic solutions."""
    for order, values in labelled_checks().items():
        n = order//2-1
        end = ell_index(order-1, order-1)
        expected = (n+1)*(2*n+3)-2
        assert end-1 == expected
        count = 0
        words = [[], []]
        for k in range(1, end):
            row = [ell_arc(n, k, slot) for slot in range(8)]
            count += sum(bool(x) for x in row)
            for power in (0, 1):
                words[power].append(next(i for i, a in enumerate(row) if a and a[2] == power))
        assert count == 12*n**2+20*n-4
        a, b, power = forest_term(n, words[0])
        assert a == 0 and b > 0 and power == 0
        a, b, power = forest_term(n, words[1])
        assert a == b > 0 and power == expected
        for r, value in values:
            p, q = ell_polynomials(n, r)
            assert q > 0 and p == q*value
            if n in expanded:
                a, b = (horner(c, r-1) for c in expanded[n])
                assert b > 0 and p*b == q*a
    print("All labelled equations passed at three rational fitnesses per size, N = 6..14.",
          file=sys.stderr)


def family(order):
    """The random-access specification of both polynomial sums at one order."""
    if order < 6 or order > END or order % 2:
        raise ValueError("order must be even and in the certified range")
    n = order//2-1
    end = ell_index(order-1, order-1)
    return n, end, (n+1)*(2*n+3)-2, 12*n*n+20*n-4


def emit(order):
    n, end, degree, arcs = family(order)
    out = {"order": order, "n": n, "roots": [0, end], "degree": degree,
           "nonempty_slots": arcs, "singleton_weights": {"1": 1, "3": n},
           "variable": "r", "indices": "w in {0,...,7}^degree",
           "term": "A,B,d = forest_term(n,w)",
           "numerator": "sum_w A*r^d", "denominator": "sum_w B*r^d"}
    if n <= 8:
        p, q = check_small(n)
        out["equivalent_quotient_in_r_minus_one_constant_first"] = {"numerator": p, "denominator": q}
    print(json.dumps(out))


def certify_range():
    """Instantiate every index set, and audit its orbit and arc counts."""
    # V(X,0) and [s]W(X,s) control the singleton slope. Clear a common
    # factor 5^5 to evaluate X=(n-5)/5 using integers at every order.
    v0, w1 = ([5**(5-i)*WITNESS[95*i+j] for i in range(6)] for j in (0, 1))
    total, slots, orders = 0, 0, 0
    for order in range(6, END+1, 2):
        n, end, degree, arcs = family(order)
        assert end == degree+1 and order-1 < (1 << 20)
        # Orbit size under half exchange. The diagonal contains exactly N pairs.
        assert 2*degree-(order-2) == order*order-2
        # Count the two classes of target on ordered pairs and on the diagonal.
        up = 2*n*order-2 + (n+1)*(order-1)
        diagonal = (2*n-1)+n
        assert arcs == 2*(up+diagonal)
        if n >= 5:
            c, a = horner(v0, n-5), horner(w1, n-5)
            h = (2*n+1)*(3*n**3+22*n*n+51*n+20)
            d = 6*(n-1)**2
            assert c > 0 and a > 0 and order*c > 2*a
            assert (h+d)*a == d*(n+1)*c
        total += degree
        slots += arcs
        orders += 1
    t = END//2-1
    linear = t*(t+1)//2-1
    square = t*(t+1)*(2*t+1)//6-1
    assert orders == t-1
    assert total == 2*square+5*linear+orders
    assert slots == 12*square+20*linear-4*orders
    print(orders, "orders,", total, "transient orbits,", slots, "nonempty slots.",
          file=sys.stderr)
    return 2*orders+4


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--function":
        emit(int(sys.argv[2]))
        return
    if len(sys.argv) != 1:
        raise SystemExit("usage: run.py [--function EVEN_ORDER]")
    expanded = {n: check_small(n) for n in range(2, 9)}
    check_labeled(expanded)
    uniform_certificate()
    lower_certificate()
    last = str(certify_range())
    sys.stderr.flush()
    print(json.dumps({"interval": [last, last]}))


# Each entry is a signed integer. See certificate() for the complete monomial order.
WITNESS = (
    10941381015531945140958415084407147302906265600000000000,
    473994845438207009716610039757710352472473600000000000,
    71335166117538174872926067014477561296644779725035520000,
    198727544873867817843130796235961289937199728115937280000,
    -226186621538771007963587532888778556696936751900518400000,
    1402234751088029070411638034283226459397734400000000000,
    236154258003928455596562106221160143781585093499013120000,
    -40724057137232618918152079249183281116593356800000000000,
    -31599656362547133981107335983847356831498240000000000000, 0,
    38314583339588399952092644880414920158191616000000000000, 0, 0, 0, 0, 0, 0, 0,
    40269812077021003867173661294415475362140569600000000000, 0, 0, 0, 0, 0, 0, 0,
    318055515155922487867760993798695052541603915303690240000,
    -487229105525474561128952876635721916769649800124774400000,
    9823144385524778823540298404762837275591646703687680000,
    475872024654768892665923914889587420621673319472312320000,
    -154375242206843769933749134768246504500722914726195200000,
    -112228411354097383751692000824539991352617943229798400000,
    -3391442157599580104332261368074113201779832317480960000,
    147368704164935282375413081235496591713519154111805440000,
    -40717547993142746127095166532716265864225729546444800000,
    -31074625659153403291138678757857749356148633687214080000,
    -1160854950269815573533920850160338527131534236764160000,
    24802377510690796680293084921421444288466382476400640000,
    1518701843022125653223707106188318915569608550881280000,
    498374571334235029347399589867391911163070231275520000,
    1888127041932334331410969819038807502372959561584640000,
    153832319255635745813163065943442194668958696489216000000,
    -70708814589017668894042933226733892746338536067543040000,
    -1527836665264730580072579024962101887763463705702400000,
    84683384533859419742031151080046975692153597989468160000,
    4278352690994802683847378686499173443582874788270080000,
    3411288591856390805474131575215530771183232706324480000,
    4904664146707339276981433714047595352712121551564800000,
    2223530563643797202779679388105086284995288684718080000,
    293123167578726178399975434842109518297023793738465280000,
    -587443488139241199601489920076421895832356513249822720000,
    25754745539847752592360557267989913064455768112783360000,
    563897350897306473662677860324104388920136306397747200000,
    -217377301688662063740627641890291606147930843750133760000,
    -144766606194706486083534297068837051894702229799833600000,
    -5771910009537871679793334997001827738846333163847680000,
    168431645202111412694134237323619262492824555762452480000,
    -105896551689749642526582866041139876489553291671101440000,
    -67929317033253655773978762915321243538743186868654080000,
    -18837745605643557236338965615182303391758634491289600000,
    62801146731713436134435887081295412743786217285918720000,
    -13995039353980133399256551380213368947168021536266240000,
    -25621184648860204914622134942975309237686556473917440000,
    20251374357893750349089135297750912259812925874391040000,
    166794110387552221526227723491001083101291495124172800000,
    -157619809043665264230450255777969987373269970056529920000,
    -9841235685499435506532244620144527383478319641200640000,
    286072262373566971498242109198172523082596089503395840000,
    -101260237221501866677621721035254336382485662052925440000,
    -66034887619089112348017286787213628964434412011755520000,
    110676638639886762017682489860838297613967935345827840000,
    44426150424050279219916046194485483036483048938782720000,
    121579757509240129252333659105715084567666596448696320000,
    -324212686691307011339556424281906892180444257196523520000,
    32139821756411575398096971328697378855482953879777280000,
    299027951634058347739650968499619026203967398600355840000,
    -182699361824277277794012954989120946822574051232808960000,
    -113816466645126348274834129726522899077349777294796800000,
    50287839525209310193115572680521847957255355606026240000,
    117302793963332511043071239351991065166523166897172480000,
    -23260447662841747484132380147929683219530069068963840000,
    7743422000025888435870120207299844886261447807211520000,
    -19734954987454174647516638565765938971139220057231360000,
    34869045581150896948328837390519816992472226796830720000,
    -117222930278399626254784283553873673155540919699061760000,
    -64649884285315220101834684474951626959833517480729088000,
    41176805167015689169756802033607532934167018107494400000,
    135537038080518650376038400127487716623615520636533234432,
    -7227727832561098648317338440126479414588017066072907264,
    -35691969191712634360209295188992242047657321564011967744,
    -29932784850445929309804046590979069783579740433159964160,
    -273222751286763615170606251818592311804158365524677114880,
    -188183842422812083901746760290554491283370249167015052800,
    281295317828116855899043092854912509219874054909724134400,
    232404305930903606938327603138564139159074793339544825600,
    39359676141162224435321976044464038470066688000000000000,
    1876229596526236080128248074040936811870208000000000000,
    273276318643574988597384385376760249862740624747479040000,
    835572240052768162263777066280203305981639389606471680000,
    -1151212564200263254457425583609799335128764324598272000000,
    16474612509848792247441897562412085514755072000000000000,
    1191943279714995166112570659597224699235640134164618240000,
    -229459588024287573939895040774374921325389824000000000000,
    -176628912543154084315231213426380121622728704000000000000, 0,
    205776303906732716753013032190647657533449216000000000000, 0, 0, 0, 0, 0, 0, 0,
    217329928264289012614855401909741847374965760000000000000, 0, 0, 0, 0, 0, 0, 0,
    1389710309764330364736910631324630279483919017736898560000,
    -2679686682939296275385323644339470662264723850373212160000,
    99576729048958876076771242396114683594504591154176000000,
    2681538603994077375651217982929133846631046104097628160000,
    -934514404835849011389493057240231776465982834373867520000,
    -680299792977433443825777629206719388219484151763169280000,
    -20450117021841439954362360498848797560656447440957440000,
    701844085848592581879446567520540941715089420790743040000,
    -226354561343047458566153360649829876221246425316526080000,
    -180184467207811321881504866438604886188118655002982400000,
    4122641794744886748066971622027318677634977132666880000,
    224653146643101711078034503730543271251078759309824000000,
    -4909341723858741877678507698476367963273455266437120000,
    513782087313044420345582968009065500905681548165120000,
    -10859991774873495743086310508059333521532160621066240000,
    752856015028028780670045627152933770273703810147911680000,
    -388661323207507532817468888122458302640373970624368640000,
    2037996198090795067531304923716908737286494275655680000,
    679200169824809900453433310982816671631161237005895680000,
    -17292979888602544854147038682480852545330749066137600000,
    -11367023987470795812325121967822639698177338007654400000,
    -25468863665983426163745025319456980916151781752053760000,
    -10623394394422794102313025906412793482628726529433600000,
    1246665103796132596792489665816073010654647942528512000000,
    -3189503449378062160444347539821760369770443941718251520000,
    223707275332457252646693103966891546328979156841297920000,
    3073141806613604007351483890773153616282673903526625280000,
    -1393140851083756210941353421850988710181675126880829440000,
    -908366885190003904948014432001601249962379313279590400000,
    135724941742180314792728097742666681809860185936926720000,
    1066888120834024960683747628889268969094868432835809280000,
    -630921332385069276449822760473958807691197039216998400000,
    -387276165022797855379170006331780829610316571634984960000,
    -168282368521734943012843285117117981904937473422663680000,
    243758525266748314399987025277699601220333545374105600000,
    -120576989239340489682318190177881991263430444676782080000,
    -123809477475357150182330264407253231420801797921536000000,
    151153826921949353150518338978901061486600785194885120000,
    1110481366971070894922916385716245459903367560771819520000,
    -808763988597441019977094759197990509679295750214277120000,
    -136076110699797057643850414292028082851031272698163200000,
    1112254557130478531971159929838485775759842291880857600000,
    -728362126335889339829269008195312471626209337671895040000,
    -771838237193430031029192892255939636282738400713943040000,
    789529957796632224690441992056767006594819860120862720000,
    628344054527372426293048297685977679820768733909555200000,
    474260641382043975176696062812783236973266300244756480000,
    -1602416592322228737283227442794408311283339568565729280000,
    209055037140924998667318886215326662650935125440276480000,
    1504188227888275045470640089434487625240122761989232640000,
    -911214289606437240920700075144354140799174102497955840000,
    -539689799103714342685285322923103345203184279896780800000,
    219487099605529185644951972317158428348677930103162880000,
    550131324221689812465673566910220860422272003043471360000,
    -299629991824264129818878835474985707738234608394670080000,
    -162347148416530080378921204650427612971073350342768640000,
    140658557056589276984851135946987995584514480039925760000,
    373285303908693028241464158446327818642524847428894720000,
    -576139266994963243683527328101282810384251150775070720000,
    -238121292169061574656336490364050986837281320288215040000,
    63626649554369836793598968808722549522979003550924800000,
    573595949269196926966380000566001042527800288507453440000,
    -517022246414523807598184053921272230358937627706357760000,
    -166463743046754945315058082818417968373483352468766720000,
    764192116894775268181461315233985424157441698326712320000,
    -1115632059284828010906636038875841411480511515184322560000,
    -534682664957545928611728700054364808818389543864350720000,
    832882982826149719960164217635441995632900365036088588416,
    611682997731352193550232681780160490729162054077543468256,
    56019442887510316295934424403656479591256320000000000000,
    2715595468656394326501411686111882227706880000000000000,
    449787714597955878518868434772721211203842759451361280000,
    1603560233440888616792625430235858909476889380439408640000,
    -2538370598393422623779552670482738054069646249421578240000,
    56132592698704332726205316557244474684077440000000000000,
    2620348349309625588630623296673660777403839160448680960000,
    -531248649902379323433681469473235869439960320000000000000,
    -404994033302801353875051442824231163141194240000000000000, 0,
    454656514070502383452130289871762100244864000000000000000, 0, 0, 0, 0, 0, 0, 0,
    482892535136645574460639286380766330226134400000000000000, 0, 0, 0, 0, 0, 0, 0,
    3152472820733999416977790158611719797214307997072291840000,
    -6749991441679439106221855532418969241273733171873300480000,
    310117737438667087360021915666825415400210046197104640000,
    6759159273247964316784321837159180738500465147179765760000,
    -2258449983479910871497586512300634901049032833248061440000,
    -1628904023992207294185075131720803015410792180088135680000,
    67308777566328600364354506237670412065084247019448320000,
    1918602863998553609666402640582460726384102526437232640000,
    -687164547680521211449601830165518765208720566680094720000,
    -499918703545315242429967855307859974835669278427893760000,
    -10118126069212460476780251205141282293218118919188480000,
    356767585282421650644881040865246021930684753141155840000,
    9803468363277285032443998624936359347507489079930880000,
    766013880631365045829411572930092022768920975370240000,
    36582160310118340827834863928996744190518914332323840000,
    2025241005397628170665975385250498149931679143999662080000,
    -1172052206832078536826393661525850185646534292150466560000,
    -1634779090983166753373449193798982896395482408960000000,
    1269002027371985059066633796715240116330087230031124480000,
    28626165056704816937286775774031380593776365007185920000,
    36015116537392525757588295230218104582168074087516160000,
    77417792747569427390415881370570908526743235891271680000,
    27457005510268520022964395732562859564242588805610240000,
    3317755512819104289772525196751474062682900087060264960000,
    -9238748322555988526342109131235128203206822821960939520000,
    711850159456850564682097178191060359196617039921653760000,
    9015549771383935363085821573684912578064729895673876480000,
    -4025802434558229680908693803661175641968092780426526720000,
    -2634397060197960458036325499157413370312122020906823680000,
    299300483245109310171253445776006530416400402594785280000,
    2850095718525613562067210961043872228199941348456550400000,
    -1854351552097732077288956695645085532540362764161822720000,
    -1184783964728317316595023038210912235552898694021509120000,
    23663182938882904310256090921643329480671729200988160000,
    1184747120721885614322955374843957002925070887462727680000,
    -723617256272059650315845272964266043231729217107927040000,
    -463621620370487535656183405835966704647770221700464640000,
    233080534338428854750465816713876935958288705583626240000,
    3111183069559912981691717204439591839551420741831495680000,
    -3035852409111367951004668901091119649599429256818749440000,
    -150696384056994223127943264819864436713497887303219200000,
    4051636740897200924816744097092372575824518996594933760000,
    -1416680996962214094281155607037186184295121603548190720000,
    -1812398829139935201380211076917847149825503803137884160000,
    2095750294330119225949920943439554679490695294271006720000,
    710655993745613487489880237970135920219700490131927040000,
    1440598020898028178577727133022649079478846147115397120000,
    -5130841930514021340297091589599213230256443662328184320000,
    700194229261035486717370249106795268659531850975129600000,
    4795546931815872772798699178846166897644733863881820160000,
    -2954293627514297742123976431980187134270096165423339520000,
    -1807050087161950467045793564010768721585208624984412160000,
    1027978346790938270365396176361152190308491143095367680000,
    2096838507537085247221573641704246999195632055801856000000,
    -1018880656723387542361197070946581736315705885126799360000,
    -468314518874493448430187588595362199092561537502832640000,
    -631232050099700758840713753928891835623163892510013440000,
    559472554112712859823987209302789099344013730415523840000,
    -1998438419389390870820487066435616059650208949471795200000,
    -948728999959046367342517907704657155654861989634109440000,
    667899107767490196756797561796419363748675636673267200000,
    2080708398548204629701852745459905787194323401451919360000,
    -1550534459794280782761900588761246115407766249524613120000,
    160657102358528521358401060572334461247310769091338240000,
    1638228730483155210588135527238871159768855740990535680000,
    -3317452384183112443032933286315223768103391870839398400000,
    -2588114997850403663273524949791362665402337983183247360000,
    2839423373896967167677979744070153871246262173444433920000,
    2476775014736015619076288431479400130117943336809605120000,
    39486712520093688336580659507810560233370400000000000000,
    1697247167910246454063382303819926392316800000000000000,
    384773886502479121270156014143758033192148132761036800000,
    1559028673615367440119072076408470059428200791251507200000,
    -3090253532815208614249769640709167877021588778973788160000,
    88179705132791440772474816966644357564459200000000000000,
    3186104215197473657905731392489231386079284756585605120000,
    -646599739241442982438934615867397412248691200000000000000,
    -487161368922601648875404763084313417818931200000000000000, 0,
    528666776937861312161136566695909799594678400000000000000, 0, 0, 0, 0, 0, 0, 0,
    565209022780292527482713328116032760253499200000000000000, 0, 0, 0, 0, 0, 0, 0,
    3357214035962022512278100964198447409551891051337789440000,
    -9338247187403717632025434057332274891892635621962301440000,
    522736059742378145061518613663878684471945647894794240000,
    9408894897525410596971298965836306707488342276122019840000,
    -3265458996304209717382824602626196426155717811239526400000,
    -2404904302072815566331891701279607789178067275679201280000,
    139978076874977782143563909736059502215428663650570240000,
    2403244707929689173126938558400397370871588801859860480000,
    -748931144439364666984672677886725030097321197791754240000,
    -420002813662949429157522913269570964637188750578401280000,
    9109654877993000268658686227405818873629009828986880000,
    590757665956825185851268218190635016747295436250501120000,
    -60596925654053112402590285366111476747440438865059840000,
    -96935449035942621030297486311176561895570570500792320000,
    25306211420849994067817879974475389700865579075225600000,
    2594052841562008787773742517824010086615036001899304960000,
    -1172137144499367585928224293178190061220868070917662720000,
    -8477087961219358674188916749993264288208008980992000000,
    1792530996824272424413228697404049005364123120510730240000,
    -157190736359079832376729801217366099002587460393594880000,
    -229945645682881467695798748262702001546467419381934080000,
    161246257021079574159985735084236425039288687462983680000,
    127534663210400874267804037690845130285868767195330560000,
    3812923850034603952910577070630450145748730971247994880000,
    -14201083394594862395661169869613105377192922350163107840000,
    1338677371492137192281849160391513126541410952913838080000,
    13957059098669927141406781593787659304046652949148743680000,
    -6653348763074080927838685011212482565711319156231731200000,
    -4380587383201015772692275989847586575784342188978769920000,
    927008857212205599866543485743599010487804411105812480000,
    4699741890328644470433295982831614163176958982634536960000,
    -3001768765538007941708959253585059494094746700899932160000,
    -1958330768181859372179977546330198022427460622850007040000,
    -182199314726087556012701445643527714723856390492508160000,
    1483982886518891629203595937166620396395710647214458880000,
    -885710717554829081626429587278586214975258700203837440000,
    -536899542614463231615265419678177821337467300394270720000,
    542018032665917222060494146816437911463937364944844800000,
    5005906094316335580459557808996194594107175675504148480000,
    -4289430642464937761421735858782644349453505271163627520000,
    -79401286370873027791317901617267482830991080613437440000,
    6463191667871499901204436415786588277809548405970524160000,
    -3162087036713687359425877570840842108910363822907781120000,
    -3111662428421344010282857561089983097505839384832143360000,
    2562961805609306501588833486849268177754094445535959040000,
    1691174160338060629298346482713697455159529559620075520000,
    1778574698028355773054580680270065562468678523048058880000,
    -8658197360016663452404724618694040949124641870608231680000,
    1452950429626008399499777083450398894960714120706508800000,
    8252050939232206804086896634033048740405773263652823040000,
    -5329089239406343383382921029545190496285749138107381760000,
    -3287987029973380696871460940398078723261131454184151040000,
    1544756085480071672114768661270632231371204018052720640000,
    3489436544946676326667643090052602055061926652222033920000,
    -2262958173282328666715752520170040525020468700205434880000,
    -1059028814838180217980708818772364888569020348752435200000,
    730462706686319926846409338205391435025711090641469440000,
    1358321848096956052450515785963540446158822202470973440000,
    -3209524882271111482623191264045720963969236473955031040000,
    -1563773852226141767633348786666821868104234853772165120000,
    1067561537639750830549978112158070758114911241356921600000,
    3536387559089737601037733094795527567750040799148216320000,
    -2521908107345197982535113740335656122319442963513753600000,
    -1516863512119936682492723037784051884765861895743037440000,
    3589556682607393053789215345565170607610446369365053440000,
    -7559080655715669153172500938882373948541962063943464960000,
    -6864807375306278182690557475395533890908799131547023360000,
    5283766320538137412689216491024249279277921810725160960000,
    4259573943914172866048076739635749846076070908803143680000,
    13822278071996325288773757398533491452580000000000000000,
    385737992706874194105314159959074180072000000000000000,
    166854900290172728930982945659269483546438418476861440000,
    785718290018369109169080940840546068086577306860482560000,
    -2158745544033160715368293032306031434684511235721564160000,
    71715121810753027254079657572391207978386000000000000000,
    2221293408732700843948894612731066626606105517003740160000,
    -436205380086023567834092762553719718631420000000000000000,
    -323955624208323177349446342005629132230468000000000000000, 0,
    340960240720151214739588941223824985668642000000000000000, 0, 0, 0, 0, 0, 0, 0,
    367383293220572097035802961181021567003574000000000000000, 0, 0, 0, 0, 0, 0, 0,
    1835453860306711572854982190017418025049603601677250560000,
    -7280819352110584542594706029804451281903069341462323200000,
    495948790026355437609435865486352501535627426702827520000,
    7338504942858930565869152052008471676852024109799116800000,
    -2609866931190086846898554369213389121201152179725230080000,
    -1850718731586479796166272493633913559041576151573626880000,
    200357893389376007629468728581552030714384239918970880000,
    1961593641316792478362392633388159604008338853225973760000,
    -778007065220257626588177118961315108112684121321052160000,
    -562652172091222580329435715588690410059634686435287040000,
    8869993227021636212499361959634702058034055551344640000,
    484305529949756345637182166246755154475119003211868160000,
    9359915991823160896673313959789955113173654551429120000,
    13024575101227063814821819386976422080075676654551040000,
    -8730466411268107047523517796815136679108592984832000000,
    2110547033015680144528233456525476122926650006854225920000,
    -1296725096310358377017958435387412073189055363328819200000,
    6347243109288316445828008053028602757083196481802240000,
    1612237047422674436005657115824505770158304759687587840000,
    1197960318940526364941138861255899930690538968965120000,
    20533232402122352210729765527156365124606927169617920000,
    -46295240146851901437528319681178364877995658029864960000,
    -34074352562903407650343888405911042620460951777054720000,
    2142816329897304641561306496878393621494584920347108800000,
    -11704472747753978184744150270711540135737932101293352960000,
    1363582184947240652915538183234558561644713969575352320000,
    11574585794714004631789953240908035107416892714189096960000,
    -5880924866442265255687782723610339679499808750552688640000,
    -3773657036162382110687639291791398050156118537816852480000,
    1268612861186377576876425959781973586147762610390712320000,
    4087455265162317101078727308235997446775556594056058880000,
    -2774335830298407204361119830049262328405954335084554240000,
    -1745837032785194185548963970828087314995365730358466560000,
    -49269867932854063597028113510968593811663133005404160000,
    1186651909572362926088725624661446722741535395258224640000,
    -670831913045206784154575222348064234135388410922260480000,
    -565906920977217128654285012499491442223461826336389120000,
    433982482291344417891946817744313381313646966820096000000,
    4400724195145150082339020148750295260232873328367554560000,
    -4275544230646119718809481199429171048770743257181849600000,
    -142428555068085632588099805451627435655763588245975040000,
    4699059077307833201487155390024609485648978845343027200000,
    -2290415415898239128293905003668529268032139074327244800000,
    -2227543599196848159408251608970144235189191409330800640000,
    2338247515793744744118365022255629468262100220287395840000,
    1796123272133429974195102678340403068407328035923148800000,
    1002198032375834611400364866616243677222919193239292800000,
    -7351482986667676990706870723879129076248238378195292800000,
    1443924192794248653639918264013457916063747857250754560000,
    7108661103170449792875007750986645181378887359774054400000,
    -4834837031819008183578032516694102571303683048859054080000,
    -3068266751895433637930293604460027254996903565624698880000,
    2062553491402083202523426825380043232577162383509207040000,
    3110275458207170898060294022323787458097099283278848000000,
    -2244914387895939083525372687849616717832030728586782720000,
    -1289580371361568974875478362311749869233202722306467840000,
    930242648293166684832923219596246426426240857914142720000,
    1735167135059644652185114214941922397145091509046323200000,
    -3232064288548477268709756428256222182418646098958448640000,
    -1464689642058164876583034817178801590270746158702243840000,
    554691990651343648031942953956747211103695504675900800000,
    3176581386127078555835791073755412586579789313161031680000,
    -3430400872987018319817825584640823287956452872092743680000,
    522847449018875818805623397856566245655420250277048320000,
    4385432759833483299794719369245737048348321417494241280000,
    -7918430901057876456832120594241961306773922763270440960000,
    -5814762162841058063403972588975931703236385859123148800000,
    3855534285527791628624264723726628256110031813585858560000,
    2913256103346675433168161307243673603700945204588257280000,
    1928689963534370970526570799795370900360000000000000000, 0,
    29901245646326609333978204936148627808697754977664000000,
    170214459201774970114074583148937368727525713124864000000,
    -813085116698161001142387879655879853240703112294963200000,
    29412521943899157300530204696879406230490000000000000000,
    829485532599747013682680088993460884746880867272627200000,
    -154616645410005406137213425783595567178860000000000000000,
    -112828362866760701775804391788029197671060000000000000000, 0,
    115560673648434393984050367087739306446570000000000000000, 0, 0, 0, 0, 0, 0, 0,
    125686295956989841579314863786665003673460000000000000000, 0, 0, 0, 0, 0, 0, 0,
    447228377590978112087082374358396473512384485981696000000,
    -3134617740941278697643676214932803951843941528729702400000,
    249200034564276812496178039678952306789572462018437120000,
    3158527352760890187457104676322016375322342957010918400000,
    -1171293887340879081926835314696348014395016798720051200000,
    -823752975690247859174642081617736488553812344350115840000,
    118619112534641291530425381606442350858073553107937280000,
    838186150611475852231928657675748348866863214095441920000,
    -318345570346040663568551915810701554686067912686776320000,
    -217895527891409091848790853642547580721892283250728960000,
    -175825941410657946175487800703594530817584393267200000,
    181473744566242003248891072756115625280377932237301760000,
    -996643284807144787125560407068842183175984844431360000,
    -314928641882572554127805562958450577695718055659520000,
    1342248413410226949994385340379633634854202483281920000,
    913358947036754372990542127605640261281406930785843200000,
    -533125511272151868267098865742124603644695966678958080000,
    769091007274720711250991865192392977858522076241920000,
    602812969415829873063675670051618692339334784806287360000,
    570842073145356985002252412575191549537044154910720000,
    -818726035182630603785692667302051781240791204823040000,
    7110594815151339875255310181588469965823979076423680000,
    4035096291929616121084895913507301106775376644973920000,
    548884663542314628024611393619463887168757545713664000000,
    -5274941702100179679364102574261731142500575747353088000000,
    740860387228755431627930105107622336813947925227991040000,
    5240855076987984740303167108386705498887980237397760000000,
    -2848988302647896231455238623712786019731130621284259840000,
    -1851978978452196492011914823512641217760075310186086400000,
    784229816612514907091444730857612383572308143881216000000,
    1894949735231453140354685890610418647186176779090032640000,
    -1283462937873483849439956816783609817431014919441776640000,
    -683076670072444237044980539977719321915300454911447040000,
    65853398282097552372887524648882156739083502049085440000,
    571165490931234983404316459248453614510153515365201920000,
    -642458887095841000829323089155524754526165378844354560000,
    -428250295239117960327286360797235870833262517426165760000,
    306180352919000984400692623737324261659278417372323840000,
    2076883869997161332543874383198634259414962329594296320000,
    -1873336523832182530825917883597802110065514575072399360000,
    46698770587758362047765149607708270428567556874741760000,
    2438701629809786720663211663573996727235965943717529600000,
    -1787594216988939244994272265502124903932290143343063040000,
    -1759062719906427852411779289960948150744033372931399680000,
    1553533640449583586688744636060426319645249470019143680000,
    970927472530433652630192179177167870284134372828774400000,
    253869638826790690326688941611914653980538772856832000000,
    -3267103997419958599480978991376353154998914301668728000000,
    721392775586241916857779415599791064741080012300369920000,
    3203636587713260926899306755973374491503779608454520000000,
    -2273148145967104613653565919698949430658601374361882000000,
    -1474819085481598015221420932982565617651866380003584000000,
    885367802364748667992273666971623925020744902070384640000,
    1499732532096624518642274114801053215659659413567641600000,
    -1220634968482978099436157184409715169120704968732067840000,
    -686830904900549673056504929329399944646277957747752960000,
    868084833839775334867930605238945305015196312237271040000,
    833249678672088317072513399981225038802502899065056000000,
    -1566903253073263957505365358341152740842332871801037280000,
    -394330888633164220235608212200602094364063648870420480000,
    123331251137491434091420539910171506305333124572976000000,
    1506648926425389504305132154405585903396753331327334400000,
    -1767415298097337499515698327972825198462989158195415040000,
    946879677345489193219445232476596329430934834861445120000,
    2294720117896530060396339466934195087878035490556989440000,
    -3099173482609972754299841533386335530898046467811594240000,
    -1935860295750538479313234648160272905773114156905420800000,
    1096879218366721780569658576917154060019094176760714354600,
    1432435082954399401028559917905803426376644074391377621400,
    -130219328596289336964625316682789430039888774888320000000,
    4821724908835927426316426999488427250900000000000000000,
    130219328596289336964625316682789430039888774888320000000,
    -22501382907900994656143325997612660504200000000000000000,
    -16072416362786424754388089998294757503000000000000000000, 0,
    16072416362786424754388089998294757503000000000000000000, 0, 0, 0, 0, 0, 0, 0,
    17679657999065067229826898998124233253300000000000000000, 0, 0, 0, 0, 0, 0, 0,
    -590633638816296176641122282379107983557851015847680000000,
    55466214480472813629679804342417860518144387444160000000,
    590633638816296176641122282379107983557851015847680000000,
    -228840490365005137396981318934466468412407141406080000000,
    -157028526572746242524659991811015288721947958147200000000,
    28930349453015564557898561996930563505400000000000000000,
    157028526572746242524659991811015288721947958147200000000,
    -61503779948262718726791757726807938711480000000000000000,
    -40073891464547485720940971062414928707480000000000000000, 0,
    34129750909831679563689871050099075556042657092134400000, 0, 0,
    -247361607161781430075569276261724993145981393750400000,
    173374275884532323767301514592048607894262753961920000000,
    -100934774758298747457557205189291077118840000000000000000, 0,
    115675783589398483154697100882220892870607971276403200000, 0, 0,
    -989446428647125720302277105046899972583925575001600000,
    -742084821485344290226707828785174979437944181251200000,
    -1054874610322298207153167307033766400446220398213120000000,
    184384390447202461061201532504718270742636733035520000000,
    1054874610322298207153167307033766400446220398213120000000,
    -632487433474979473910694891767878141596828565624320000000,
    -408435911961090967485948212136298206169732649329920000000,
    216791682596618917392965953828243979970514518251888640000,
    408435911961090967485948212136298206169732649329920000000,
    -331622864132041239180416336452070259406061808097351680000,
    -177808164602858380623409641416319616896941029285601280000,
    80956728413974470857279747247447921061578459399905280000,
    155247179323551974352189536233648365006352588686182400000,
    -170058576040492138383258077046278200142459663507097600000,
    -102891915525105231677742222614218398293335500826214400000,
    44957316861357114265448155202281597388470294393374720000,
    448103043027777012849493359263159870854191832588800000000,
    -502246814541136836119630113282899126811409862433808560000,
    79830570844115296481643424226377058740799644760051312000,
    554618979381074644444754050631442016631836149442350352000,
    -435436911203478399403512185527604556184756375848165504000,
    -360475996257146828233563283628803505633451428353157408000,
    228910407533517311065777597001849894221336316329022704000,
    165243048538348937625107209233763662796978316720022304000,
    -634674097066976725816722354029786634951346932142080000000,
    158668524266744181454180588507446658737836733035520000000,
    634674097066976725816722354029786634951346932142080000000,
    -476005572800232544362541765522339976213510199106560000000,
    -317337048533488362908361177014893317475673466071040000000,
    237978903088034382334511771479845340548621417442621440000,
    317337048533488362908361177014893317475673466071040000000,
    -290892294489030999332664412263652207686034010565120000000,
    -158990469074929696778620459498268164286606922011820000000,
    145790542645892786422959760362272121038291836177301220000,
    158569669614999167127009633381297880813845723047952000000,
    -315365367105807511718106918096544688980313559250944000000,
    -78812444077069906231801399677753510230524123788143040000,
    -9248465254237432523499696909809293843314789975840000000,
    317337048533488362908361177014893317475673466071040000000,
    -425395132768106978625736872878454728716874483412926400000,
    143079502000525478214763928184599720142670717470566400000,
    475846837156204795722606117905506711775682364499628000000,
    -750690741847602183309168980845945609844522845874380800000,
    -330298442833472692539206009642692338864494580159477600000,
    170541795750533962258913267100519832074534205482491778261,
    144181813442794577596528394397876754446772390759429781739,
)

# Trial denominators for the triangular recurrence. Ascending in r, first half only.
DEN = {
    2: (
        458178529536000, 4348278652370400, 20337610577756400, 62553199606016292, 142675034554939314,
        258455246914362165, 389144595227304763, 502587339007746881, 568281568737487785,
    ),
    3: (
        24738882490463289982215782400000, 424523912660404761477047943168000,
        3611789346923076232930727208960000, 20307769227659930986855960135649280,
        84885642498680465568151826190228480, 281386952271959705262635719509255168,
        770762312467098173986815122604445440, 1795299691785274636379094265638585696,
        3632830241970905441252224041006865056, 6494680202760476442064689470926081320,
        10401274788589090203608184836524348002, 15098555834951351869271499261251403627,
        20067973465600793088548934923843373045, 24634250905899366896933411908512443889,
        28123781934272574456164238477002859489, 30010449436073371905081309352146029508,
    ),
    4: (
        2375741330083451335766095766129787407298956305616792680957031250000000000,
        64338600989065298230255086654702740859089505822286213958183789062500000000,
        866497861712589839259247864197227622536001004760245619149389486328125000000,
        7736850405043562306825655140045533838649336744621650185430442886699218750000,
        51518738273195543394569889652869468236337851914034974412132815801962890625000,
        272874106404028426025604429100396182775984935022108827678623697702096093750000,
        1197456082662772259613901996561856981536545509669944512776050931935297539062500,
        4477953985785464793214679634315927682901758172216572550037929639917724537109375,
        14567309594059853939496427215601360891651112631034557047958672969545097214843750,
        41880891872026908049762302875360283442471829434617147123764678309030887662343750,
        107750735312887928467110422302164335080907632167707824964929935054802811306406250,
        250619337361085876548043203083905428740355817927095772836264389787357425775528125,
        531479676909163924782377534405250412205454129957794659352592154250848215218346250,
        1035090810638201578987102624121763622904457076420094275565872921802643794039686250,
        1863037162619280804258164546701933554201593619325370678408105636131351940646862375,
        3116286366143208479124582580745779621348910793879524854253223875182080300753638025,
        4868700475681160580934592258734049306121239095538598930052714345686034842763352660,
        7137688945752300754148555602632380237186119818808834027790194925292298154310391924,
        9861453057638544653423954236775332099116830581234750765483715663804200293339598179,
        12891830160861887042312930556116527397598369437831253112410533891470144462896563509,
        16007105895888022599162257822689893462535161251360064728821801563896312242360647038,
        18942233618940241647091803441935082761492815955915919866582115193155375473238462070,
        21428097029880373218311112435358229670656891082066760972501955864501432138378896531,
        23229638571555719229216639758779908371567103184777958578022936146359977963925746731,
        24175324370500354164860190934692518724010040432384751701759780229344617339731589708,
    ),
    5: (
        1288928953492714144786452796421065776366134595325127738282614545320014958428609980180253900800000000,
        50649228696344634561209575559068028299540765267530764465666138251335731843417822815511560323072000000,
        991380884312389119199331607227615461845594360720034475345720765169765636912052769330714250313728000000,
        12886773116458047394597462436273936533385280702614164427358160601618348191284183099530561645508034560000,
        125144631623598533817313299771916188147979143874271823547267826336020474917838768266439798845993910272000,
        968393460489219649509159924260582834383669510324582491034291782323997444971907854321931992288288833536000,
        6219747775181790155988770631397012262868646488856873348221690524670067778781070227532099914959676034252800,
        34103026635875118106410140458514125568042602630282030074090964712977322988202830211116923453705457736089600,
        162949559071716163237759322722599591937087421118380987038113734938227887825110926919226347334196603160166400,
        689257867982199172682067254781270155392722806335948928425018579373152556540656864928495539506613826572492800,
        2613155059649747447966617643875793667588282374336441875897250304458318463627340423178672492422825137131980800,
        8969392420283861618057718522260199261830316358836785148056993363800953325194292061954434960637826484419150240,
        28104604117154256349239726809119529483869659929523192835622087514484047341432489406194219030738096299517606880,
        80953729022713073070575538760277117223265952726082650710685326039023304486006179660182969310782302510906007280,
        215637761837476165744833057271623537127330318604575504761317767234099365152256098290642186598493794893527261960,
        533917320584973739693794541778630482188642017281858871618664222898960004104458042100937456914858329053456075370,
        1234343429867778260827371839224277121041885007301483665212837185547598351472516024435397861373259489586922146820,
        2675066725057487672596832182296860253334870803805355168816915709826078853981813927725797754762738347097952708520,
        5453904478336121349266245614320474655149940211991148942167888478989232170039804615273916165897968517948834745275,
        10493963550547476065661745056906688834916534734987319501977469552316768825398824745927103662504950404858132496380,
        19111278879700092083052127745028264002958991953720994106800734220659021956237491504949880740401616756872765904670,
        33030412399062925780099470929025866737149244042280826664181234709694322829954186223474174476368740366713622145115,
        54310540037537893400306523191631663979591719706454447855458070381568737096405526487259807422170201286939499896515,
        85153864041469243275175452973755079570958108623400301088444950696956747176568281143710535855619997981748251383410,
        127592605527915305494838718506615587157385359893680348358173359558975951932437435964796823859537982847068980329180,
        183086740184618511175134718319041725021207780439226392318986176960363818837323414984413650790367621549315222008955,
        252101827408710896653712994049519363400229511489337185923475619366445545819838208496443112442720593487947458158250,
        333760678517288777309420451084335181262463594869202830075390547685628618604245993002809000843330100144719165443190,
        425661891839232495804065895629978707385489720159742021130413010151540541888520089371392329742323513124358681795570,
        523928075710238968299534067245066040835815346712549470639390629114614368085045521769871613541908022720296928837050,
        623494003714854905439984970751040757189709276306676316507748709724084734771265497311318434990935767170222312760125,
        718587077969790437899828304476012774499938255320016673471578401970204575038349313636693039888744679747842903987650,
        803309686861948349259649100463213676031391607760598282081734726710426131128251039643672638805917158803504800987010,
        872219995576993268632958079189888182626279114334954352295645109989921689744958244305520595862052088406571717904565,
        920826460284929800432542371800260802324347854998605675656141634176624249987801820782710663995381847803384922500790,
        945950348487673383383164757317609751097171819012965157732412979456557206092422636498376000988949129548730084408830,
    ),
    6: (
        1597842392396349672382093873047956810161132364734723998462473181465197359170290676619879788535894568501640851931527743681682176009959975322869844672512000000000000000000000000000000,
        86005731840923565941602273490011755590112257761584324923408012460804613901394948023023018538500003425680504000246564830058887472074992619009072399079991705600000000000000000000000000,
        2308129365619644437578486479210250519556023626687300042867105278227890997570285568650231174595838286989172745473278670372508715345857397273295188408294368722636800000000000000000000000,
        41177412011036655743489193861139930883778257819875380732365353165477558631503510546644503374866321795623418975702197862474339111607105970681694029245144606025015270400000000000000000000,
        549370621094922396708031427181146045852077760344330619911770845523686830014117930481771743299120775315113529299986792934864511072099355670431679542353172141768490212915200000000000000000,
        5846520678510784655544689709768844997604234591256769758756422040234679751943235770873509071200411732985569473948197960483646770830556471584975496574386098275199910792288736000000000000000,
        51698043665506406990593906455323526107855687373850776207193861899716893068912945284930377714559011818261136740717853442564510935756263420351502805578090875758861334360145315200000000000000,
        390679384408517090840600275101673545396606614280149090501151235005087386322346484065173891295687257260682345475772150970915529277838978588048627499923635099378799447716417928480000000000000,
        2575626420313646184560313094661050528406353423496170185226325284079343764067604577506145111065807447074150424528069412846382633813194079292899679797986449625805669792593232318235968000000000,
        15048481520402825933145785914291826011059155542358162916811667312158670396974992028476926730494140459459342788455868739597434689649791981029042264753361164953359387981763844432013970240000000,
        78892843852690898532257399275569134861026657052408828204261644755195266989940485275641792069960030671219203649961424293843800642962230091841417123912482462365611717677313795933108054656000000,
        374865780085066645713305645810652559802176921563667578861342623765212292532933231074480794640898664148333825443688773588927816066446835990614604174716072185024075972513491586418665708184000000,
        1627816235020320888520239177715158218965628193648692411066000812709437184415411991105656265152123888506815228114184496105619513739804394449245920026298093122913560408534172293235763951161600000,
        6505003586542371241792972188719849770611088784299510422745526645045523835147056599250880168769253557050350241484034903208810334524081341812630755305872154605983853102447128301724311681162016000,
        24064410367414785743323999603483643847398160272947570502904748085976765856376129821130210193828464887666519409464843274496597806100056201188216474812992855952858286168300757971912378342621046400,
        82833541230111046470993291590591289203704694191461418703211158073571607158145238368095691986889742326235699456956106765889319461086588409305482944371833878597346937644033680567701643341247017600,
        266484705916311607572301884858035950146957966153694371223312344628242859253063196669090257139006024188158103383583842471434978073917830937806393202228306303518054179952924490306708061188831468000,
        804398807728910780264493471675048428999552644826454219733260651434722970719545417275994803634166638649041582325372808335892202213218647820243393820759204474589902879491187868073855618142739041960,
        2286168793115660539117003883476554442475552927870854749729788882153097597062107410545920169401738876985708978719252255276691527128024132794564103782146775558898314669236995836562650525810502956568,
        6136573593466226482750733048891678587209141753120271375410238174116360333021632514856856849507007876877012270833845075606530849692532031116022055220478654035802319815494875995622634617934134562080,
        15600230620173818131548937980025993421948004267954742216032281444385311145261535837402824778487280613532581381007971190311041164050829361462369188562226783944950986979133026257974420119391797350326,
        37654260360393450922609390833023653192137178365706444527252497075429266989351643376157859073377608418972586807553825983166594387694067337361197793043774367602225655779099806336571501806865075795682,
        86490121544062494867296422750246218737733047141544514220448231573759714936994699584357503806210077941819098528292141718210047418774183746757666812041587788157283534446101815730210815128112339815294,
        189449672957989521828161497622515964801008551731982859156090946965382718372298101086177765553160008564447134695646520602285746545362566439747729748143629534203443824821035068545448183823247150205578,
        396485988455727652289601052841095063514268201070233395071406740903245286074040878006691394136033121299080008595460002145201185152907459804130513924413677515304132353765574380985300148986404533463429,
        794211014854186911863662912532061330087709634732824432358248332483404203822739787286466866723782693728640172241134159248949728845426968541984796596693196412665675763229607050697514877784924794806845,
        1525210137733494958873257626107581660929283192075148346549479633675025105797564955136580928102595713091512643308158958580165197969816008811508684685479701146732849081357207375446967081615764749397927,
        2812369162856341446591449757132649961537123972567187635229162421017345289535878282456394078795537542945701208182308471895466569421248132200264665539935634470466471772254441484752756490839748778961099,
        4986375272608315564787353339805266837812455077481597905457101373903926405036239639340094103902780285783401521604597463120861044657457475605542642411788679572125074110047470721306169917910240359461953,
        8512408441147843833766606279536216067023512172219286310575111218810281310810360349887310044936374493822759535154812058785194957477638513248001924241977360005322843802991369523528273087622558679068249,
        14009694738433173555452668544980492587900310143466875352258790324633352344644635321254404752683479655688511962975227452421169957294858707626484574949540533140513944192682646550202228448668643565813428,
        22255701674283401155374357548757988726024483131345259295664881674980122529772530887096604458368313688454994099383690305313247560003951989644848981931180378897198059613555898291477152604661832515082304,
        34166167264728432806857210008720427623658593307064882572107171878919945795948930562779511549020980073652070684523606076792019475803795016984359528853772740198964286951840547727028179137746472087797286,
        50743681968375610946954218283176237292813375535408712606099554583506071401426130946294967178060924275103124136355007290684178349517390720358771879813053641827587742901015549932932113197431692081732614,
        72991638413004572582406167630566442430762312394306303657617040743808848300130264156437028807938987001568419190334187845461194166322819128512791367015475658244518211182775769951962579901856067941861204,
        101796803893205985516005618096939070765358170588688086813782342900300237861134718366520406846202504585632142878815234104164595994993548675944653498311809868632135700356600755742056255467140936376336184,
        137791488343489849968814021100731062433892458905093930052599182942427934054246429326896503950937178264371875491675587694563838623971856485041865512962318686108400217182503159265611667142435286689018193,
        181213473207712350774316195128522291512651822637030049065235793097062357158877232817754486815664996879116265756259127611143958913356566178996316815097732919180338740522609501139704046135454296997327697,
        231786416845054677061811942243773324880426143838652945001108880455953773061789673975881581694772082197199377693284813293055731400964802237082387976499238559432117420447218046855825262894629761976322151,
        288643579323880534701504841101340653186345067808895592946974580047543073796436131696163642637760155531059465616613176970432547249143997955572902171176203416970589196140741098155310679673193422849661755,
        350312646545225228106724288039095964965265784388995347255162239478126404823337519882293057658843057233245522215567155663176445817468450007354308499719571028691207842181858369586775007225578837840258851,
        414769863485470086282802849430593831409800795724789639830834160296414394201104472496755498880275023166162613348876360940331465062925704350723141699913273331697291388606927166047413212764172289802169883,
        479559720883545513625772626931166817428992502645549779596141960934470998909089287325657276337818645096918597127399804055064177998607373177012152941632136057058983075650049637292959934465943251705178140,
        541965075428602518644433440399060893943425503175160060714563550335767083604549386155834526364980487543712065853477792654672354928866394846459499176030444690991161984743253499186182158981973562694198968,
        599204773708485692601886169920541751263531748238266681250299939748817339707203100510413728395074614212397715296344853994902632140149488673125487239004223061233014748622832088576368321088486704598620652,
        648633510301034564332634805612300587520253173682718016966561902522172528482868676303185937869935917478544398833857836672583603544440440648366901413630281571562535904907777224938777898274363152094628416,
        687921976588700835376114128099546460847889791860996570975610529362214015438274094988645990876540362150073605687334558567580949752024044449961214653594336227221089842777622241857335667771976185432539916,
        715202746396475466129520892249604342413292846187793739977810427154778959472146744988551818154932927870361757356884933810912634498725908195165856615719032099326141804391745929866026443198950002178403404,
        729175984308285363781480664026300943473930045227712785150148173349054157543240557426960855567418217235356053671171818157757435786058718344773950575537662625488046948185702768685990555152526180324293964,
    ),
    7: (
        24417284296620979570042387536798281913832971156785340681067822451706990818684889870661473889837192164904378840968959463473058745590663373001384330324438909834383447343318614840169699502933994506285729447936000000000000000000000000000000000000000,
        1725994922244656719612907744767576354283574881230030781774599587106200845150790287421693232134002562790328133075892488953848282123529461991828654550468799427984179942233096354308234204698115428673650361152988774400000000000000000000000000000000000,
        60868238738493803825612269710451138387618191907590682957257202109779198630476954572930436363209819122764763165079192910616583996104829271480332462334722947717673016193459054051653679364759540445582906295855641683558400000000000000000000000000000000,
        1427855264268698894712866419298947247776258015223298258994500890805315522486922439589255864509541963105017885428336979121193148650315552376899995397136184893808693818978922660447319442325009803469050982222358818754815590400000000000000000000000000000,
        25064961299091556080409933194132534005591795454159386958617375291714219070781294203856033767301751338871070090318241475178874424616819091323699368027749239180153714453753113400560709520748074520446664126448189629137380861542400000000000000000000000000,
        351206764225177876835118623064685438726971340691569299749008109139451704969302949339603337995983252878025794047801463790204021484798052854681295776249142598969944467955011250770004263540540554841192645484144716787625635539320832000000000000000000000000,
        4091622109875943993407054895477589566189323894365192874235044971207621938303184914227224672585969367834958147874989878559335472915435600106598081187937068721938538710478799050620425621723540141669719152993898277245388650612439121920000000000000000000000,
        40765679813126048945101278789416182001786982560359322335459562670314354013694709516163634862839883424656816650788153224783868819513726714266067839707340779902279933695274376972677427451161336753102107524153901529126918391077404042854400000000000000000000,
        354577099172110751459241101371523329484557766332215679052393571949728471073455597490103268580367060594030442832659221156728421125101770167324263854684588722272102238312064572848517767220655966518841225013608011407121787809846780848242688000000000000000000,
        2735133705349393175972719370612201255324601155290889266321875126839301401922237131036647445600820428978618438987628469639721014332035835920503623727165165543881187674748873049978344183680863255303800345875341471310470423465502537518206156800000000000000000,
        18944763236776810314950458765176178405291738568351843641174221079441336249493129239767942076864821142577795477189716703875509845749357033827921914095104578537792833512259482507815528675759953037595711964697240980603373654963015514467849994240000000000000000,
        119015454534368200830922962135734982470775278878901871010941846745576617635419340232118866239226009676912859061934631686939572717291629120378617157873342842656321053956271085518904881934796431575432908720900342715787904427592007454998407413760000000000000000,
        683787902711694487272621891972673973702049224038398910704198840913285880746678035657873236584681032768146271830818466797085926230652575056038199155139224501003408638302690243733344718522499499907545143890642074500036301030044155782363721026764800000000000000,
        3617980148147392498347888074656646415298997566409955553882053622244951174785578271205871813572868867585792824460877940521000857582974557405735457821013814382785217136187603099823985895020265082904544597730406195364454870850016405944592190742200320000000000000,
        17734202145237858886235704041859093292989761791305383265585077690043000645203766131131582968911781811937997892223687486913172389544430955189167608944568200243698008697174600037346197809110223367055589416321934006765428077509942720113341988471832576000000000000,
        80942398055785549141951452073399601237077505917999155467038385196790267099036150262285449064868887752798868441922553664049827504188332738987126134777484801866934374033277140252395697606794199460552618571116966438822556490100222972051995947088373350400000000000,
        345534080309974228212566127259324488189467243347124335839940278184744575245269866388804049647350490864613836349265275631000999227976322466453092771063903254512477240862811064074160216936101671761778724929316471668811301473281941378654764319228559360000000000000,
        1385010571873442103094767943804339518257005601809928737221819182712598636511943040550597061163151478371157264309594723854338886274021863567863613892196231908821513161176136119139183036250443112113830893333600004097652390127494510840159352251125881372672000000000,
        5230767639759859964712163265379253901480990937011060105197607938723702004002336410856354440485328918000813948371732703197537449629089167904918684261578975739102806902221103791472012444136702767915126258772057509473624550402444373432071015482412374792601600000000,
        18671019814513145068700092520772218679998547080137775440063374965017198679369364534226181792730764577201998375400501527317717805544347992857303765410264572147101465894716434220691772333359153597054051883724420606180412811521751916690729243865853704504606720000000,
        63163112203173062596584130462589504244915684591296635964502518935420157820438539538188324373672313634218215534610355605999691339824985092378716948920094637511073957402070366563456848741449099455309712526452105114966214092254400145122300754629888831037374464000000,
        203019210678219088358231929323265565795893110203531057806596724644493594940158703984916841828546868244308710485932508266640160431376624852437716702781695198343952384655688964901021396799228967219371871940403866328166863306020733186929121598963529417665334476800000,
        621402876784546685196186973588630865044429990703893796185803519434737490430934242936210608418154006780771914488890076952023747948814581376233540800416578791402810380697456353238865289510266000243115664046625415973083971539416952238312893121532579146331156643840000,
        1814967744152888808647364783145728218280309771721732263086333932773033082970011118945003530112363044895661901219576528705079074729680380680075225409693556342933338834292357507363561990214974234124842082143493947211690957822996308150651357019720174587314043879424000,
        5068097711819525050545482022784246521857016163633088812147850580126814832452319934404441474235862733007862666343955784027939371011729816844272372048398331557615760684649370628565214184948373026237718636079534389965273444591106567215241619003833575949678118174720000,
        13553630293887890431366507217409731727882200503743490838219351640335298065991494472086286053860475624508208188345570282780872643833202450011921031754212491930939806097591774116425913738752647834818690740843419597642199534659838801715070057783375423814730293811609600,
        34769326171577901408973183831993965024387923109344722447304398861979544020616967973732617558979790172564146913215321443809037925074066111511787577726989582722976688035031219856552499809220359027322726608574434908598920297965541955690029899994994583722111237776998400,
        85686080316955235649909063968727467445970641395428633829432376814446701803786374671285498503308430180244439335055561499236713059611266491779991023765634535310033084690203727345426624702855334582894166925254239631153507932861007978110446421669978717110957460338769920,
        203139696302540388855645848209986515050320884931468195025516410469601353391764641912494248421479334383662450381590436364468977702563590314852463783718198141711452167644130425968200712273836513619168700230620262233183245161600425235044372547309664562634302953955000320,
        463880131897394609369884830093412370279363910747990759226429037494698763083492298594407210100838627417612957806474758675479601944171956306731748220605289705480066279858177928594942759656085612706598539021059412835485678105599635090357416542827187216638557865568632832,
        1021556156384421598582279884981512857602741872494222355510217542507029316267959783555529774006864915381755422886181344743476286358439282569528883281023327787390640446582528393849266746716555916284175307108481065866598729619600563257985222784216399285341934700141215744,
        2171951818717568728981488473765418719105007804791817379986852306006041487613643909780143432471029308274049983457733695704937952108379551917140972597349313000777827246877177857105607896623940203835589245313250325038209271138961443668516999272003130122006538088492302336,
        4462989149813084476402085883011733403421948863304133457433713116985979889742566443493584764323685103050968054437501083291884356128944039697601798463920911843102476643940062458416609757099472608708628500005511595873052380664183304402500514550037644114251919593356394496,
        8871941126593039408332101938102737550912522459572652625550170339993706383788363256352819958677343607475181307703617783758557022211931413492564027528087122679794812239562601752866572272493264153356196061536341714454356580318340845678095547617506409219281573164290670592,
        17077882396991944043915734251897011538453882002291484415122005006076246759320401012440816868783280468337524842561264700864237139953904945456239337366636807616127217300102974958364870438881801538927372124651503872651463701853201782873572999066849186887712328913476648960,
        31860721031160353086341255285026610705442818774109955293478989374962634543923276689136347697952531027030631236886827230426307253375711950315211348049180420817675462883953094122749138345193255525607906421812285211302657524769266207913478501511070240290728856975447162880,
        57656402543772165213780961497115226545330676786900308998972659266687850530719885459991088075024245693999263784421574814517632520780547936097407295928144933913908555352586688475546108529447458736818804262540633333913803281547399537115053049249827775691484468517287493632,
        101287644885781569673846142326920133728806207077127337503875424774814463745371503722850496902968836758771145607101341947094972720424903948190907500578706037816308588113357696368299025294594450642877319806032810053801690778018941540473742154729515091253379611383435886592,
        172867509390788179090041549989368591989052035741511185006883370489943964579838514644935851453672897245462817145063561067198130435339234238828009899283391889446124823092297848962407772548064067823354341824557430196917558084770149663543338357282328117338700683599459631104,
        286837099563912617981317252096452325975764760479971033579349907002648493418601461084348536911873694419740218077595549557332028964702823513434379876824590115319324676466675232498809242177235547120059618121667003251254822987534177249693733706536774912218809472972635967488,
        463049209519085347989588187745100539829736793901747504268134462487062511166372769960955554820185529043834962689517505141808450421165730427525365542183223029255052409446041507226606305669265657658654514554941394806907800488145836108606116928361670829384289822908391968768,
        727751360907378181942004573045740266663588438295888144324214323188971692213334410482878049113706265706012661759657132972192600528827123859880518019434322951685349177783300431129365770740134923856675906745729066770228052253179372726657791096867462399555591266300434852864,
        1114263793512943493620959372990969991857665942449144056088174832913596899294947816536094847306326953414769497436652012010946440606312997479397889885955794117486095527244537676376288056679979861769170896544981520349368992907180911364505421309118074996484430865360233124352,
        1663104590045972334351859446209776893938050297956175082013744748096869615636759457996278552898183652947558402905727254406977620076632372830372308476396386601829759251546062486068804364138784747044429946754049634551212479066785310739083736434499994434785386332703108130432,
        2421301828883567977031673654426460415970436435413069553423879981635456656801402236661040289868230100462288206403917610076833780939288779359622351801273026799365104192670474029276687576186842249104163983467472520361265670067233894280386780754571401671298489957621160769664,
        3440667105263806267379091653153013249765222086897799974164177195590030390638727426910507373489925667941303690935694757593205291918713431151588850562974018365556106498106191661353371780817733303841321672620647300535319465198196715370834284906765992312887311368089320656320,
        4774895839032418092873035521588630892076900627552402279025850156840009396667584931155443023773759831114843101882273272013624966497421668296237980522932615928688327123429294898009302205517892188131119667236619853123847717727141646628409198181292742323720818589971810140240,
        6475506851177335759373305970110281802367781901211562299668521900744747503739090596094374078349126764713455288379646215638016593952697831359702107428425075179122056526991861208902304776307824147403178620561460697424374169137764459899501993561096198154037464341828225356984,
        8586822259708065423978147562169803998734543666446523222245338522208010026745216180447342855628954188504805654167427192170870288834636654211680881334111040034761813112947318788255983990642775281488465144487111770263664449470833706734188263394435132568180853134471873046160,
        11140390247382967790498839512954880341863735215606194515401799258638803344768067375949004997305923499193510013697454061269777097815292233054578086110782808965856958380998149152345349719451694376389568823158532718411817653858936746665876085822754766824086546776978710933612,
        14149428800907681483984977491899711852757417965774475196035831364209642559753605314377538708307364531165135864729045304399827891933363690019330040914557730393591781384514614646034187985603965757845094592304055266181991619732871544942271312339167135237730987436978707633607,
        17603976595804346895718400109902801622739948584015976610825621039267520671571487030122395107722040888804163046829644895709473564496582604751124735498424079610176864373774433607841014887501308058699928927389186194521966211225614462189566422952738845403342388973658936097804,
        21467443837536821532653771317469238797190422879264956212500174831991038957336453996697014302670646522010892772120889887661574030778698701486455521050016167587118538062559924487212549189835625339380730448069168863700861619168799210674034302374662319438459205216129583774431,
        25675144758763475837185834227387957803874396848113296861672229689753856992787690135977528325071423280720226184759452690946440373353224813650104470151133431229957134947518541497372704629143811456596545986201022203951555102691069928816341310246110719453700647280359965478369,
        30135172914072828418378194813576827940449168863334834280478994147467262142590929276575126594444845439024138740326694160347511742585980835187698837818467290522782434681088812289157602117748788656982352110153146318263091954986579975611270699624723764720657915111555846281188,
        34731684479285051387828898771841795363997696190595509028447962032318641851902814167237249775933950063884562753340352523113820371599978393087633931192219548871706231442103192906779129198647086235800686920828156363453347110579086826421862611813797727762602157743620087694117,
        39330337453136017672139702016337572740183304008022644596838768263351635979480436889050463252298344574209101917857378859065125654468029779644143048123341404805393749443349694840192072398778026419422634353403845510323716609459263258690245157633919998265232447647535400399385,
        43785357876681126477657571419306052904602906224174163482903378860999494609518795868435132105664105408779577407433296390331865636058040518503094446884792094669387509903766447671314778831004614477655173839342309888287665497998501335115032878173895048248945396158048531387076,
        47947522408623937327684297989547216259463351021290591157509106725712955171242004973366774510367972533715001329802451628651784236970294693171626506627235890687393870745669287414666496338974702333866391927072482559876787949539025668314447514630001997573573875085158690212187,
        51672292510131145417164944387338976020365429749225093769066455406996348845651752637542841226443097183433108091760659872027758311445741331881731371809035686567313374790915699005498348875699985930042051623793183812741994794123699901488661034958597979353108587371514360001603,
        54827410951922173897082637886971313882761606074648934249294118309192835263418213595875426971806808761266628145659936430480016866504231532525134091831184928519718290236937003298347587547996129273205441374180125724545761308760786338258208968721607156026186737667072499837186,
        57299446714973114765797848170912925316158358544477164043719955652781561558486969077656808388926322758517675475258043497044427336659056791274814865508274881071520570851854190761700136849387828538686216604049034860362236014362916177655540492312482933563255529403658550258589,
        58998996839041179129153289901058856015904071989220965720119201176052006638496338366803168341216643451638202450904764187171981900419865714181525358095324291646729363402240320582602244812098334947390175897067427412721670436737123113141429560372885197874228061974981083285052,
        59864462704906552223787475466901261823456835531018311570439535858537531576384205994502989828719934160036525770328571089333316426218882898475092044819167087778891483093113545932046883368406794937856416640234506827702989482211064038690987092395831915481856821992267055511114,
    ),
    8: (
        394877303517805119294376955538753878280782787075870857881188579676180082840071453520154757424576243702843278461201320387310885708081379138665011802085930753174893337085130436560339451747340487235895028035659941608909678176093056043382420532936438892395251701100864343068884310521461436283217585568816490574796296002553946086824219400000000000000000000000000,
        35494876509919400269083885053667505252989861388838204966148439176800083070390438920283239273201138790510016090356042932459561714250579432804875088503622260508307632463503235118627065598746172241669356041074450275814724445604370030104170082309443975936975970051226746711497716884893004996075257201652426665931766314091327218203413094225837500000000000000000000,
        1592447747596460427285356818614792517851934347604406051492933978181141915722565840705332570347947630570065432560162894586091645454443573344060921095276905545111075031709020558717600680357643875706634246976007335366619283961523434076167791131735632170132321764068683670331597432132624218718353659107774800375881461005708556181783173330229499812500000000000000000,
        47544110996662284590265931324467441082704128023905273577773213498204273363777878157334882870377646277458687152264841235928433763164327359262256089244509088917637464751485591622746398346848083373985832976149915493513402055945071631441289048793274702574648816757996769951139565872922390108228881038079324411928198126077261812373935200736955517109687500000000000000,
        1062698710552478647162578342169022542733046614297480836297304415839624482066603814281940228384065863933870910936149431101656307333788176910422898128745924050041225244794798799076356658778433469370110316533932502283112663469870279906512785286290759898717496484934944231829035757457386525346028231409395888153736840185562345517553990760837229204003689062500000000000,
        18968439407308329573378458615141774290394694022169289712637999547357631120569890659228896841612950035682252946217338591366576810684956766916444015475507940185004142470208554703711133881515162771144320807243457728522981478660849327604539764232802600150213573506882311758161824015606176155319511096864040139052489637635043164633701588823070967933480594390625000000000,
        281635461560427077803400334668615538262598524681245498260014366626488142812018241360322840181699897926308065611625866652256744146240326280553434841469324637600119064709441431680863015548636714277002310046227559662937978523953592003279877184014712340033369121431288566981213406734355559406079987948641172255000577145820431101298373292367908117180180889311796875000000,
        3577745008437609819207634717334381381399676058939438370554838721873203212142918867743446880188457463901170757486632390771889492168978065266631670162083104328460267520022401719168480830029745078405618766136722878578888132180915647413419427204524666965130656805959813195509013302101019717984689484214278568177802351315346910953115860818212990102590362543992773437500000,
        39696317743423025429700852391168699409545393552327184098203841635217302321548125259542499627323361269509552441284617493426480650232162780332672779254153901399806839274867501558912835584890296781392057451757838798574772473583393201215575957687965966260306055897047514466926911484554170689575448875539755553785095652485117387325547022621428320360070701493523089257812500,
        390793185712476282166861129252905573285878287853723725063255923441670056067264012245040010004779566078861302458576102343637575385372453919707942686219861227982280676070972651834472300124852659759673028265261125703111842407126109796105678821301711191067079924567664166221701631646524040644145643851434225806719770472578054708197228691094150738591277579877557810449218750,
        3456149046703162742648966875533906985485381830352524349129370853314984921595814924386460481726528495820432690791047896169405744232663811493044930825843429033169855043303100932932841435903016186808672973786669804894200406393256749200286379437511232401446104035729969989686364613204483022267189080695983813929149254500404321409323664091785537584330607088284808810099609375,
        27736349695876112333004379766709004362797815849769414969943328882776578962284925407254191616418386287751327949580638296499550414416787434633527191523671530318779220673021500331178860020984398043615161298054260946086759663491718160283711199763027953820662272395243554981495017013408990005472973098131976574714957763819827489028957482296723638645113730670995632501943359375,
        203666464501512436152762199511021063705608543744878689303281983729184085340670045613472235988177253173097145384351024780662386992398888125399449614943143428452067034841484960575482481755224665950136727955863743783060669280972217585930816535888354486955516006224158217139898606327148496812864938116896916941168955297694092342629487461523894680547969748380147827505835468750,
        1377931201162294619475696629856254875626530244937112191357419479480391326226621441808209358304611083080793983237015095976219952751625057343070188085298754497527503305326940314549929098496219306183201493912747461177872939383817572099580353788767285195123543323993438256982345731259091730755268719520675247459406070892668747075258813494308619536873953439355611230287651171875,
        8640696920025343926556584260196739339873911929724062592428308642518736538809485360004917083857868917713128689235714231721749831621321321285812451583090700552975257860481384096067153517546855033757388692453030671802570414205116728124005934566274477205618463777975323110325818209309268831066130556423969916426992735005539189471547461404204028700365054359615999166964399987500,
        50478073741339342014115384267102192626134648249019952993445818728521030543662654506314914905716598673023411064999027594484839529954325299035270055000391732829792155242261126102189839643886900865586841801211805230547413158455223297222132873712331616152857908235699980527254318450045148041983823887745084012429187771070467547598736517699472324495655008227503044203925383365625,
        275944774167007638900374758731576299595697598772824622017001425941638101306202038981562370593552405762020607541825004532282036995105650235663219045644570515134164709852071630964102778621515242329826831159136316817804767479817747709575757696801720442141500979190813395736382133289434015487619137355980690332562145835407389698037074056377632520636880800795368841474702089402250,
        1417114534176959194556665325904460599714688247318494679433914471538224388834488744366812761447126005656626087653319736980717863825566420516317226841607544051642692603279581598575988791546491482573196503599978654903949334002489766805925404031647769928922640027922073705416095684800833685281912907866253659987746360128370164318552648686134963433118105588580352683350876254935000,
        6860483428827452727383650850895369834171496261372656956431673465626712014646092894692191551079059828022226352829174760724304786947434274647830867622124420875722151336424057162185927374216652352764830567660503710287831578812420855296334315273987139204785174978720882341018025781938725726132478269140100652799924550878843758270651992166304670961405462728277723538746540893971170,
        31405975041079267802888507773020263665818442888078772509089066774340339705122206658181446261682607755647468977453063686981145848652777390126606516327753844558036486164026427063901915900427650352928335395526707158821414424989020350890469171536291320898234992383488778187430181108578168077873033612353728487998190429734258231321272144258205078146918059795772553026588906723361215,
        136326636146081879964009255249260878879881098951299211508575918508631094133482976864249226900869648420265728591678910039052030687221624404572987903983375493784277222556384940828686195947973993783016780965651649509472916194398458115955894027210871875408886537344783984424624621895555507049831633456893674295524718197672483554744400320997331308260409832555430745028763285589330449,
        562529850886751988978216937681345325259688045766977986683035556540663189623670158489259722915077277393818163347655219206790559592837765322748148686387514220994674037730028535446276289357258673349629868565349102177080631374272893969437757964062163988594509819770819211879872517916516292213333518882160340236678101342838622388564975022279719532330615710892101271588066031030485306,
        2211522040797616582560769806505590592969208240872717899204294466253164531296212866680494294751486728647783680095646051095859910523286906141040750122481087788951917513286100147250321299400638673160958413308710502352662347602889850129110573318967141168372502641490156982905787991671406781566885296540176033204727617896711948449262856028280137733076027495591156647162247879007158678,
        8300698312264472411951188359813614514516812699069379031826249982455891060317880314323012589240330811919373903706930376220725379534999466457474170127921426853149008909978614238779734669934324518344735418113122861688059493207070793533853709932072670736179784195811653768454802144006658418801988311895062920614906935251764854704703655088880933887814959873476235018213876241242646218,
        29801358010687521454198642889769897501146254848906657687460496863302150834234032373582489852498951755633707603925225453086607688978738044979568634479946038233165421746149858790417756191584091646183372790970116557264368700435246229852210491144829506045994815170688001693761740321596378138929851166582613789153334175101645316555422402903081915553933390616157713819883800679764513860,
        102520076888046915201580663946582309568522572656932423432756955230247112701417970404322937039571529049773396656672676842374679869168505036041662733560006836172306048062811943517647626663621554437495303610526804940028318389621992448917511274201414097092800513529799254119540216842499846052121407447570017473318041722924724835329378489916840503916209879797499077686921370669706416198,
        338475691271158475602866761353579500631338213608262052408410567578424437015553640537965209621750667357791110260145944081192850506743478415732338815547130672634070237643587931055967121801527292272862892880002172874154808224756917572304060630109654065562352487331534991319071827971195899852157005719281881757046488910065584681631726979501884562659807867620516387294708171410648855505,
        1074072433865891926057201999579486398822533557633738410360663502977013984557804334974056912045979151080159903289815349343299781421482690080996612043469425832170849786159178048189184775576692442666012756618249019522199796638070059269330690870430385567157682140351925620148058949296346239468479285618812423560854111731882806055565853242380640728678904574759310326853095400653145753189,
        3280366281857252109456711995875236384825507523064475650641515932620082281604494355155314340156849842232640651102034012849251112770743836997587763395206476614225770319169630509064424965354661711562615901791230129137004307432611830317456310974047992779278278866248557287401444830394198570339750641886221367807809145334258706996062050880453617537595471444728347337214467326422987062292,
        9654887146958959343181871998937081132030830060674310700014246635874079130242126444619449641413481223021622783391703419431272850501392401285580975359229721677550450796454549147662481984853389779690976115173262332629790928827906252190996773659462002504241761453663948818966153932584119872750220778473394500066898901168405398324616706614121555744605075014877990234933474756366788709234,
        27417262644873328857080093494254892473957057140344345051467883165608127634971155563894305627366461989129383216841069113097008244277463369108425729019952050896256043254903557676599361361956119201142964743697721281220548167540949686045462580915178238589365639808180627155094073533840548653173882022078448006038137188413711040875836042442886297217338848693698091567357091973096683237641,
        75203001891812838991418571066000355625493294942046881017790835217697847544289553087298782068056024688957555264548385093805054245266617709308476413549146707279443248925377914382758667287723927891098806048245563214290085649250504543089698785923143282403880529038421589860268247746343922334345917986179793250699682298349528272468397831377943420512171119535870801010884866208787802485795,
        199449105554682757742466782905558426872766683280339975778805344734896885459804499270916927435294970114123997666298320872622408492507920357869044485357938391561001722077198596674784680747436439160851633724582778581746035515261615452485938003231361024750160563482700283964965221503460325345925017434192408556522156290846371037644092245454975545954964068855772022885545834038642297291434,
        511963261413600139591926357697575960131846821537034083096004985593351275553887805779123173278404887541798959535948426266345509416805893054270234976761824705211625177949877263111585594201611153253427206911961022340996785731076368844981985887664786931142640348236506616725897351411754847851490012648797570222249362682468062689824070840180194609944891146157279066293482993613622273315990,
        1273075238685547648355883514574429628748222239075738324162480179980785195916810060113522263765827318791059351172246572765965703196363275145158712881600921401736567127996415332139584463566158311382665705243333550058177585964584580633738365778733154450264703524855117018277610639291626859305260326646889631727642201692293560438888982951748197423020408172590284183458015297963836225069405,
        3069401822996709177877702997527969549284775231988969533483131674235039671865148498323850971677413173402627015668407932333791310867575679955985406292585827919716570003353228188100092408943799220656082531120417095548134173876542723137735808987268004550841212212143716750871167032673309331858649019637276065260880157273219726029323744834796795629597954302026017537675982454422863913815479,
        7181128203211621311880564330024751710645844614287945047867749007881131672979649637840013479313467688102186527745528204821131710056715608350708603116959479287165625635492021840445752264618581725794164522592623934241533387052877605865480875984471792074040160564818595883771412048731275301065307855239255940840648915786575041080523356985359528969610867197005712149216991523307297078463470,
        16315730336508550640968746052877106853349557678612148965840715619895489162712700303791709624218920535188904335142189035256233558485519082923892887751056145188692930568568010592730329079435808152113615455061741237388088033094749329548232964001461291147422222117975069876894519277842150276295672710128794991290456705457093739526157618972783504208481146965631350921387769355744712437574012,
        36025770962466250750441217440538191656511810824238502407282941951051548079340103641477016905960980029132406324833482468801759182053087712835214186189189751467924703861145540249983191900462284830290741669961319462673397354102069366654543900087322184746756041794510462948209006036919842506255430643228846770757936937409362903954885761923737701970760104686800082058519881740904682694677051,
        77359703323279293714604322183456862463611281858046687382578074918026080052230696531761274576668855049190983462872199681906961962351980390020588297738913121124160029720931419852447127394166681871350636923490642063570632680300002001020658547526467400906077012859779337308761080140280518193314155636188878912029921839711171480664305736659436429720362737533822955945131692147639242156466527,
        161658284042068268319833852312241597299589132010739850694939774876537544786314904822277115218272242048577809294362875329891612651894054773363821701014854674562582010008449381552867675995047735628384307382355920819338572841420879322618083250321751331571276488058759769072113757510021214691712520745126760980717085354917384609304007861949062241179984939297725489802569378330710660196093054,
        328954598155309073028172851315241545775956613527811916269627663331915193817494573030620397422937679307823908263311662497749654246008410171821423016122630867223082512796568306914001089986558791610990644304595204155528834479557155055775895244199639163179944434383389870260203420335325460892526567554174569560766857108065294330114160820487710274143324069769723210820871553337792421584290562,
        652212752895436913362369680557094020510057542244069561065687241463829888090773743398672602196917203088508871414057729355057109631905914392220146573929890433120148538475913993717841111606016392209795334563261218649749244237544352384968563699790258393988745281894687670792814164215362432794148436631073927541108251445761284976792131692750685308089419146497363697906889646153005237038184169,
        1260685479082170761466058806407639248653116401505584426691868250715333667448299840607283946131474950475836049245858377360441345317994177163874106800082790230312388129912144798134414530186191427609946934955866990194264499977906779077772324227782123050821147820224907511100579727481921821850128625330912946172888722615553458864790258252376304062208427717678445641116355616654289825482118269,
        2376984660448394300590970003401614126414173552841749313124974338453972337255830435295832539462832841688753773420810086309565490912160519544332256291873461053787831722014739862168865855388335280592318719111339485972291910567388065027115945904169054537584340523278781890743985295121336686371503954488238761217563308472972541317677356480273417090107361921276307431102691933648028331168289516,
        4373974538013371640934380040663430538326428274754774374256263807909629497732683037496572963881305857533787908588714881934360341110839151754723879100705161856649085476869324725842089619393487140756229572654594936631225038829742197609272161089660294386835826574280379690862556371357837643397365757831296022982008200507433279783224308267437419110404110099017609603914817279991778312858308470,
        7859144600308245568027476017939046578991305438844563818181464539971603799726735933432005284421428211863703799285789988193133631422835001702036482780124822389273831966286441937090715242405206160526854622912135983164345613855052732656330205194858539412866708427289950390730251471810223782492030776564505451227549008966409357587858715254011443365529378367755452554079246032393752270353715981,
        13795389008168502390199648726887720175290355615590980138777635323872751914607340013952303406071983369373457160675790036179484961094376624402985816420142153784947476428166361514671335672458326979094248964913086453002276899612490559069078167276881900869462407949690203138368570959758826063166079728700521937484974839925102915443355034282927408193641962980521761414405639396209056732737536691,
        23667643554629921492487899731556510045284905689598178089580872705189109719491996375034878007967525114240498560908075241985966880467774252124332478536833113632061893611578677814716298855908098876204670715842716750165283689223312861656660933832060409402454966212877565498364023341519403754456610987418223351179272213164432746071201028218565133339487746605235901454754804397590894748103976778,
        39703991639681083514469419700625498021185906393631543130959964015484137932713505044655951962885583585623749938264585724705741461193373512392205261945887090354538685445415906387010696964596089033852741877615302459857074680605611369442653964110648202854509568169746190441798034517272409395571235027903466235568692868211415336143008488507365550503440682693374848811872549771858614595335842446,
        65156937072318360471956932313798852204643857778232323293128726276784723733692003192446034113597286881916750905019057459504965262625166424116973233666983438926345454395927972639733242516138044510875394625542874747001939120130306615948554609852141283865383300676588327436464350150076581904390858749004905077358078378371843559351897023348344901385803599533975806843888184437343990153475159985,
        104644868847265280194916970366482605996512777287522569682796284702115057448069198664083214265168564283530339461717944083699707265093737489979394623549984987984530968139181740230213119224340011373280977594251017549050441749014249124314167231986723975449714160091967028011629145415977270244971678133668212292388885030484997841502700468957060174721819860215760887552789248411112174721149930903,
        164544833218835351429107776282892560876691474967176394222817832448814649451224306413311017974645122155289974326678710696440574680816567571559544723344213212489176009691036891400080807927011797657242681904465128406937732976978338001781772140100405869550155566620196729533167017360733553477172955666675404324843521056648442449304473187707772908402727792808542024766089917074122178623359551034,
        253415537837005643483912484372803745567092756423198538251228075125658680836354841389506896116397357565839123951531313485186030875003626469654368041435084051058508066766952724784964798888889240308284298161143054539870580043261914419383101403621119076050392316483286868118173671686022266427576069916003370208223967174231378653598341912778692032071815537771938024305652851882513438634067469588,
        382414668181992343566916695140600503007590585707832732012535429090303442126779625686929136856781803974248445870236678219163435606588922842346676782635068155726229284361777007532883755795430263087076476031791973591213686666146613451967983046604174862347699878899463864592190803099512917246306832619364901825532947920982508076240970226152146964974433117571167577875994953120872032881298034911,
        565658577602949044329940550466932141840809969883193758436091389240189840090688015694748997855887864916368719323203929433968109640444365117866151072078788832121474063052102772139661509964911516721717234979974171053400769473143905412967537801342110140192441500637183359088672992044919724771710786808968141949649330364861283846652806724964813467843487670531329488551912595878055880681693705603,
        820457605820213072881564823896999906474013251982091406747518523202686723878354202095299297352429546716965259319876439225663612321081325336491470572647028764408230356745912955842170404765341887203134139660348410142665676770769531114904706076477971153643357681858894070486806954252813735736008196628842358742808903914412643345113723796086260732141740990872556938432345306844630551878993743702,
        1167349836247159197877569308049207430347536713012707931739080896762627491390749602766682757563515952744372795524983606674933859954759202405243576373885138309024652527703038311226829198351167556779759555293227186408707841303594441195809184302012628303845685323430611347823559154690128794398202130570091157899550145691094950627651672173042359361866464857250102203738916830459328123099792802490,
        1629853543345065273556137355643522550339785005436697740888324186167911974177571720944481552955569638909057994384715275058268888400978198151005829204848576850947589215853451092118958232814612187555340333446488318211712088446719585218847306254839179405062683440407715059624265137020247002616664902808648388536913749046818588549518456381864080645313779392353121410302348742786992948957152110349,
        2233867178606501230266684511143442995534446150453915655100740725242609499575527627686984927914610223486788747434438391744884926131829142556047718103991537232808515455851399345948490350034318958104115270435535386115013899923048113908544112347129259382965275987654908032119604930406146542070910680977989609932034774881888047203470496074413824564073302851608529754536703035564442364463514881025,
        3006667727291452599140054263530988470210177225773011915092775028219117191575638090248424415768097685898098839496554857111708012851507912436940081657434419012955681700130955100551358186617594227593203201884878523757499510202191373926554341279942170433902650904389346983687964846506903577029723370123357468034064846552538185580130374033748005137346081728585851132083767127592785325147516263380,
        3975494018512970368229224317238087658334809532998570447265370541540270427827785927936902684121167108453740694225790888274792933523914494839392649402227693310247610910940629618935782506865157570432263356058170973283297372580713950566208765074754478129127414703881267463364105994373099611013847240106725177020144506741936547775882366463858934279022854716583096526674702435001977439797359405354,
        5165748992315125743129998224011442296609828518462666801361955363922279477284001721103362264081263761955789367219608038190789822950133016415912010412717760351238486734416113087678220754905488196822695475906846739464440950217436912059479902472376725996449260600798138999718654596171272155254374305765729221361660710425866952540786583870437582183139699293705131487091532235328057382483183016885,
        6598909204446188615835858127096313606244675803730901312322909744488438759564831387303819773448395993628957026290594842823311187199783894559025780326282127183003843912249795112186242213376908278104161914975106322843826616833506723211022308112895529835002709389073876783348060549543806290146304230020666279254465355992651007127067383182456766887083549615475320901771078158756627956193012874823,
        8290283760255260658033583813366010496118856394532431811484419382247250204081908323247285205599150528764927231015966222878940861346660772412050769615311076955739412227257367117689436060897082035483368427745426452123731391064138026947270287598386059239846976975270847505353900431072593492026209992597394003763651578150830692443998487148164664915122576226337250668840941333288918980082586552162,
        10246809707199431151711733928365529936945351409590383279492777939786513399498217441358252603332175557488940417444091026566649639958093081993176575527730864564773451021432513246557683290844125239560219054178184785124047804698186909415317820789341930480268338930059127300621500584219845621974584565003625715515313088685333828044809870290907841462785706392465886783874926317246405218700475165150,
        12465097945129560155130963761946118395390272088330353909182763520764528489626939068172422382842659329531789013886794681691319446962434192882810007640691063918670872247197061433273406783338221162867665717332079160719958620355539561232540341255174738730824244767125333116714103679648452378435373179942094603154150202463465311563878915603050835862916868161020424076522626435341625773700941680889,
        14929945917519860445900538465251819172559177658674936170481586645369307240110961062136686733562490973210876002611183796407124319906341241990836626641581833960495336202295907891706301549668413826285508163866634047002899536821746649025052213292565024514092704076259090414911194716713887613657799807925188222722575581252862805178454214032772833024479144434892616643045451018631900905837282354763,
        17613507106595304167890684344717209389953519033683648782856929073303842006306542083372748930325982629202279065261766723963738557111794765727699577858017093246137125955754270171061249495383879766446731775651027179633354540594162602097828092256027880752745058974737222718100630962080127438245160823042735324961521749166083791799552324176950319336974825823420062480706258974173095360745197277814,
        20475253654156657470251601599371730064284257725458419868833797934001034907421341749752874226410736428941222800739654699733667149341584805464571724015782697678260285833447288946071793988963594637278556988295786801317920619072758369767073217075764492278293896947952663676643261449233318476777142357981174552899238001199076648116721241123381163655613775039511085961703661782216045215989826971548,
        23462793220377414077251226865001997266149145603265404386272179112051032547192292445993218284217906428938041198782407243303444498050371342746704508145341035180449542644945614350639921284480393934808255564485772375976187199295506831972575528290755560317823645355691904341386930644587459117487814099457931680341941705877497315377157022980541369368202126716223157443977286708965924172559333325791,
        26513514726406262436941865038335953104452104617726997401208586924044729350417855958471988600154470424883071098787255004318696054163422159028911983801511752775986269625374711104212267963882482162655042043086550762849667092377208206831618193342642182116051949033731882358762877650825110358431953316347056567008818907995898428881620810117411014809489409361855663749196444452897181437105934536355,
        29556952775000287233775526732827527942222732202996956057456000713794910322484880210861849305162418849039349802074203054534436567804259523874841079750336876853764391163993300764220586037777555300978506516165771864330105818257992890457007319810140134442418210452263361238438797028913532565189449408855808288506936314277694006080882160284350815397540071648576989005248277444755628734542626053358,
        32517690396980903681756115236035632265794667390790983072826703856414608723612606429964785168606375616352069229364031690981817374870321506871008638592646031601043991895416784730918482514291116441214505467718819097072303516980178211365516146163043887368978281774628180031234123969389696706128056280851201110007628553884477519277510363485887153599262745314354345541305796012384399199896758046246,
        35318575010389367769443404030195445683650970966118021226440518936281573213105249076443485569537291281840465676012346190802506002585718641919013557030734678600758750491959037330451749561259878474990820580258725765718815234606309140233196191644803904663481488119227196644339248581291572283218414048423421499916606192253114502057814886266382444240648492871089950112274307555465432461305475393643,
        37884009119003847002288217389379618397767953660739268219478724481414741836265927467928675650391214416764513758052446468516640824761629108305757604745971562371002819939153976094378534832915746162913409140728889662023701509988705347700310564902238663823654104625400478928662741851866013571671838654580021571003478623587918011599368388133949931603505725620368871228365106272231758991121228425279,
        40143095343699973930196182274575375041295509168339417459073567974623679422443545593417279864858207228088582877459123118798613405549935386268143432590782644666469029806873402755376923973736683354172049771812948729105231104307430000690267418782558405000584984987410145463657781215065382679959247808295867864678741122249444604137413756477760171152707197878960760805520471447764717466188443692024,
        42032458886423297818957048721893992225821326047171835538596830001424493230574476280040042229602893264285258681420540427780095302155652855780886086634799957346537977308919813923493346106488545422351047218216675603676383965201578030252900840619793355378492864872848562703697141953197520194698009246663799195382882949221904002416126396490320092904498451053533955095047439243213827046880520206108,
        43498628811292407658868949774584887127882009446966345620115819443573501287687890304766750748831933486139279759076142122646889476305237285155161748919209712840945553161846879187518140366562635048899440507034099760194455651305330508608116444395439130041107047687066360095951856744926136782596375778546514614587808480289323065931548510293810673829133977285738798181478917232645769383435312431537,
        44499919692012421710414965852831468351872423348767263409242413153843351249668024417877231470897533114180244073662085192545116551842274682312573903837632447427117592601801040258619116199825312769292194157594050064051599373058895706864829148485798240279720580220721605417567431273378310121621357131248466933345038154129715087539727052722150380958990722664902832505652362918971938946319661021697,
        45007805058530807541609698914742209180231289685442463067805467485776322530148791648282621557865641995669657905447964323976238933804540483572083046023530182294043630642217451134462855752948351332525631028868294890991083443054021777558491116441804286811679812959644619492490646173375173360532664593663953715451706887029524882208066884075140512707119719483804034733850272152027571739098202068550,
    ),
}


# Lower comparison. Each row lists the coefficients of a polynomial in n/9-1.
LOWER_DATA = (
    (
        3616377400943246756120887296, 68236409725375294534720684032, 615081316896734263527874756608,
        3524226536793768133201162665984, 14407121848936588043871677054976,
        44711078299783783822725874384896, 109421458321216829309537409515520,
        216537067868081268046090781380608, 352496644939295085240007435597824,
        477651930620189131406535214595328, 543079868863687003623121381302336,
        520662345685512413829399167798448, 421907282661406993597413005004792,
        288966616433097513835798392070824, 166887129916343371187153991124242,
        80872451511973978273030753388766, 32622842928147192235741928319954,
        10825503729078057121281157029990, 2904900606038343519673061418774,
        614724383485226328559698504690, 98758049368783709061627453630,
        11320526474516508187039426314, 824891376672297582000303888, 28715919507674103550809960,
    ),
    (
        61609882218681032922773606400, 119647211093357910748911820800,
        53925417540827810490485145600,
    ),
    (
        2096738723625471752220979200, 499676592960284754919448678400,
        806153962160784753403182489600, 275444643488902010984383488000,
    ),
    (
        11987982895707828354365289437088827251127786517288714240,
        261890213655603100826031666321076054046198814292794408960,
        2721051445420024175583447234833093220964710139199729172480,
        17916179267483831600317765207774728949411632429267104563200,
        84010851031638441010219305522065352928122084220239567912960,
        298827025802938804024884467240976335611884446838429340139520,
        838428331725446764489292829304201025659042556811995963719680,
        1904581662266409569801323856716282401953819376294513798021120,
        3567082937364881717686316673537068698301329064599025683660800,
        5579768651904382025138950744484944053132317292634836370391040,
        7356746751144063934280383398578993821813558836755420112199680,
        8227222357446428754837509574684392261448403905808698517555200,
        7834934149710832062239241638408098268835941642481387940369920,
        6366007635168158478327246714229923822571296437246173315096320,
        4413289625963363075418615769611743210392603594537327961683200,
        2605638444500020396679286897282383193826192328623516699060800,
        1305072788155981240450424177895713350447022838549363054306240,
        551092546131595810418211754038276551872790181667347072774720,
        194420162249080502805216640233630184840955833674203016557760,
        56573819338503827096794105048092291187857423758320500976320,
        13335259371523832483021585372592312473062846198880352974400,
        2481014679398189449618144323965251484709142941015505690560,
        350429919787598630834948999910801276131844073379537336640,
        35285090945986310460941089165731832096465258668605207040,
        2254356937425717919341478499075424007226416146982636800,
        68611931050429993125454288584515169373928007567360000,
    ),
    (
        101143565228198638280995114041063200254609073365466480640,
        2125860101642055964150025776831970509459661933668529602560,
        21376321255278239341819465034863521893667202837656140513280,
        136890125142410581243468456089440608205819529249846145843200,
        626946417006828028767239741655757812542249755214615213506560,
        2186147663430714713303173282009146440296154412704374424862720,
        6032505370620385877712834351032026682215782083353686552084480,
        13516463323590328975203657183333970919063837918270100414136320,
        25035248849502540336698057716769075837212884536289421216972800,
        38822494389507730021322440354877090270223737350312534559293440,
        50858781637277034486637218892894429011081996725018110352916480,
        56634330200985650156675066216915869585437813578966709364531200,
        53815410440924851093409621390248504859817615541126882713477120,
        43718049019139901603835988947289378253482421695074785177323520,
        30363259755118125604423844575318770212068691948068416553651200,
        17995668502828636099204824628698552329538230465848262661772800,
        9066727509671446041529425981830538074225444875982603135024640,
        3859481145820403269004220244068367009156021273725977517457920,
        1375651082881903757441703438556388089094350666521135077199360,
        405399891774676992477697348474773334534799161983851897003520,
        97027199563180569808413184735063123456389732630089163686400,
        18381284820686139670662575800765527641868482036251270172160,
        2651975764079486138458402587678009359363560290618485399040,
        273729593565411987134245673666479631336034679355106493440,
        18000103328591270560963997740573663981497548395238860800,
        566517864291924995590767024142111173169169278241280000,
    ),
    (
        -7901615563623981347782423468647818539944260342969794560,
        -175699500022605034145825015436177501661721417689186959360,
        -1858526928202768438425617878622954904422029534199839457280,
        -12459941505708753499535866748994943874254274203329138524160,
        -59493728163863244378350477608911584166972116210478942781440,
        -215488434332387973154878697374011775182811808520841807790080,
        -615634528660522952917965032607119403636571431232706445312000,
        -1423899730159814947450416240924266692211670060449838858240000,
        -2715023149916159896595756884740325951504840144249913880084480,
        -4323192974176276306618317058434919750431011499102391363338240,
        -5801512140515990088101476958254274932712514450258836794859520,
        -6602476164277391006017501957084768915119321829310479266754560,
        -6397518547328750386022555090273467211050142716480418909514240,
        -5287909956584867202309596998307554244841283008839216326122240,
        -3728483224454254443613688097563235604984936907501560827056640,
        -2238428577327569860037545329957024538004968420265160404404800,
        -1139787617531934001432147781645009279218837235835148406988480,
        -489180190660424969533213814751598704170226848179222191213120,
        -175359668145517092103976894479329956241260432509117889549760,
        -51835876437070970674184676462441730229041548610498882395840,
        -12408467846207742794958134754719107613621871791127298440000,
        -2343768589953350658991229076926571801317103133527150797760,
        -335979313036609573600580480904739511990029150171922491200,
        -34322119329702284962021060416450010288206613076712906240,
        -2223862745847749033507943259704528376393559254730476800,
        -68611931050429993125454288584515169373928007567360000,
    ),
    (
        8443853764711406678549040405116216304789844354305884160,
        187452007503764544104624484961401247076514036509677977600,
        1979429352014745810266629475199641847478841170515952926720,
        13246369868869209720801959189069818850817221422922229350400,
        63127833235225393602643377108212523715835867845284404920320,
        228192984454803735168554107703038425958653600793431134699520,
        650564345216651032282372118582547606384139943513595523891200,
        1501400112058720694024189307380663445858047268035663733719040,
        2856284694358403188345566541510715729520787458447570563235840,
        4537378780255394762371736735350519820958411816598391780966400,
        6074016851772781029957000390269709985847539166623499006238720,
        6895064356225092297067607494774959471151706215917022664478720,
        6663501731460246188534225381463362078573922331765443842511360,
        5492850968467665444736091331987763826114865871792972268624640,
        3862181935206990825685446312281457916430790268472814161832960,
        2312039698153221129651595463562694309614427304829216880038720,
        1173797467240282369528794856321920956889412762634313508234560,
        502252499032470969589021725523281007166861697987243247963200,
        179487907889005334683472815327921272819056172847784585509440,
        52888118634695803171831893774511542304851257223670663462080,
        12619441311504469859038096352201236138813464005082203309760,
        2375777631748408099801959691657568799735440931315014178240,
        339430516469121213158012206793566119841409676356133908160,
        34557497514884574588317390107955215582995123725123101440,
        2231486293742241254966327069547252284101773477793516800,
        68611931050429993125454288584515169373928007567360000,
    ),
    (
        352891589240854953262356154681378246818186234557198499840,
        7455276084597875268266788671016262840529116537227082465280,
        75582679697032649577482304535023426803207926466325239562240,
        489513577810429112372172880031839432307165368906880152240128,
        2274538720841854921938194151789496676592652636686301450469376,
        8072709165514721094587666512909715391226203481986566260260864,
        22749791760939346486804046599786870237016821196053902872543232,
        52242080462059755768910688783051095801651264696403840999620608,
        99545224426071104197306180335240048786995754599147192615436288,
        159447011350966880317490784213483766006700673048444458057072640,
        216703195428262738006300515238416584651470090173878197781643264,
        251554029758204888255251149815645287038805533427761558481600512,
        250509047144779577126265776923580576308512025296795767537224704,
        214555043449123394196403271394796480563418305028305507224448768,
        158175249633285047207296675750191723415697903386616763301833984,
        100293447430729089778053261555719852591830117938361051402742976,
        54557566542798710556928924389092442684460875707829994682464032,
        25350591414197672355989670948318312263119082759080647869495376,
        9995847003036893169931601661488103634822934751037983130510128,
        3313635897701624623175180378045815166544717163196631917752272,
        911627670146722353855260473323216293559727485700809060558000,
        204408712189776046752611495513904521310555263170559319610992,
        36400916966724843664452790767297682817825788090883169353040,
        4952644795386491188867307782928896039210844494092037433520,
        483592628597384616209187216189550454250001953235354064112,
        30175602609267417250947791378796466455018748747092835584,
        903937235423422260860179138004808926018905854503417280,
    ),
    (
        -54987457315226102800890281425006881620959673403687567360,
        -1164678072859378940821073673419232727512481767787792957440,
        -11808627026206651249026438895738832543455660322873766051840,
        -76288018132334466068860644253594927428288765299964405350400,
        -352641381915468841494144538677210419071706643320882363105280,
        -1241608388485360968753501045026590135009527676421685934817280,
        -3460792699623520962787368406347374916000380607085542671646720,
        -7835639630286318686714365248104749938017136626191476387348480,
        -14670714482935510502487760962534326831436987060608317118545920,
        -23004985261501854078118927617284256660641326690104381254369280,
        -30485585260613468378617515552482599719498513381509901609185280,
        -34351985254335676335476122170873406685515590716985709257338880,
        -33043114989908060686522647377485572207892750549962577919754240,
        -27183430306056221190202527569914951842797786773121088651686400,
        -19126651374819350534198149084152074603508598911628910719445760,
        -11489401212606655159869333030583051775843644237044600907505280,
        -5869857781696961576582310655700218279970178653373088466689920,
        -2535025864754329362386236678654313080179393185316577590272640,
        -917255948322101034735269516964441248745055234611445926576000,
        -274583217625708772104155069893829440620054316361372735561600,
        -66803955306813316161565725518238647560167319403508025956480,
        -12875023377287910116102836201101855353671298540180502706560,
        -1891427805273937423836735054487745595524503504920772886400,
        -198984317215211189294745656605297762930986542311500764160,
        -13351415772062642861185884609386272758690005026979827200,
        -429294002191065009339858446973080834421313263106560000,
    ),
    (
        1295848886117263683989479919467532065802270678943006720,
        30506261566918046433555631851294651071602814927524331520,
        341358620209463367146853067546579203199865005949111500800,
        2418496746202490343749712300592077977672756481339697397760,
        12190129571185030038211098360676209376249713413727285411840,
        46555149018360488623028628437511720039983747711347992821760,
        140076562442337609433977009958808467804477011951358079139840,
        340812019436860089633351651622132827325876857874895652126720,
        682816236323851023450703389206642371174118062735050446929920,
        1141148837796114539005851381910334958484823373513749917163520,
        1605503165597721004453060686803730697505486402286348752332800,
        1913581417117778679942319916429097282131870480565960827089920,
        1939869099820383381516357563763424475985916043105568285016320,
        1675824063482636182967907573125179591836179338000328908483200,
        1233768970068866843167248883578454401188454556037156477114880,
        772655026598389882334314573801883245237952965273319138683680,
        410013894765826303917907362722873639411374239171860969059680,
        183220206266417155086184286625026755165863307028810144466720,
        68322785793627784686981516562873196615316304646905415451360,
        20989414515067680805789968343089937414757367292157262223200,
        5217023037983975447758843737194474256665325966296578108320,
        1022230426298779072134365042054447405231776964110975085280,
        151865789390540435898402054973224168256857688442476597920,
        16062063426749013690038148402693845330815574310733835520,
        1076354816082910816614847183919552618891779919737718400,
        34305965525214996562727144292257584686964003783680000,
    ),
    (
        57804721756219989850291979570756938457059247852806471680,
        1221844475608146070526838150976374210010634460770756198400,
        12363567443380519199450296537190709145501870354084638228480,
        79717722902207201529219895037503523354956599604175563653120,
        367791791090524990761558986822225410794820055700876684165120,
        1292517164200862715172804668626583221215570856891029703884800,
        3596002012431114479500544091611938840728430568910175351603200,
        8126779840918879009308803562226905694665383663628754084823040,
        15187965164729377582066018184733725596153790165127128556503040,
        23772611691806567772935777650250982912186327357213957363302400,
        31445339663144210087484570701914851143868320005530707184906240,
        35368659569867311084260345400939390638967233617940124450606080,
        33958537749563374908972048569624800877905121630490301396373760,
        27884815947390922608943699850227530659742615546516369335126400,
        19583498593396463292032354284102053529195209367631952718007040,
        11741585946102807202053912790101373387584205001760257658593760,
        5987188664683438185261582538323504762468185150798338241586240,
        2580650966400998056660373933945944656282650679375717140638560,
        931905081682225604396852629942927845608755648029879607968960,
        278399866447617230469059273794430101985470818283195841012640,
        67590725776380510154661120093472721980544080280483362989760,
        12998543007312503105245360763597451323689756160916042510240,
        1905307376361011488016678139539757094470574190846799074880,
        199978785643274507753885310911242388561589803089291676160,
        13385562131604775024075408774885105904366658992990707200,
        429294002191065009339858446973080834421313263106560000,
    ),
    (
        -10777988391429407014413857199228791498092733306807255040,
        -244833808209088921291234092475210209352534246375796244480,
        -2646701066267314833703004348319440623210823132636617113600,
        -18138404177780888056674452505740591796491021035089722081280,
        -88548226756340881422270195202967392085860630853550971289600,
        -327952619314593291716581282706732659865835369111956855193600,
        -958122402606381416383250784834136009270761946795393705574400,
        -2266230909038166071542668400119311767933574496128666806517760,
        -4419030810960633526022208729257317032548027252443330331934720,
        -7195766697021871954361326550402864365057804969016702299422720,
        -9874440951518292033535795712236316301153773994582222805463040,
        -11490731037130292742122224597695102559961078478933506734755840,
        -11383714959098956339238100403727268720305505383538971773524480,
        -9619273144038965695696363636104039640580722897344076098881280,
        -6933020245159701028664009670506917100174596325128054396450560,
        -4254065444834914642331886345684224162274795631803653603305920,
        -2213533914956855941119278249736975440395243642719329163270720,
        -970632434758446929522713441147630148238344515273588667593920,
        -355428930341328993388255273267046948364201409141664265633600,
        -107298628619779754772121091746276480990343954306233643826240,
        -26224962545207145558430602904065644801427333387091320507840,
        -5056193723419116845935670176285103648249033780235597729600,
        -739600919984886298179201018901218447238291236875618078400,
        -77068958467746324529573864554631630081221114623970082560,
        -5091601072770680470661407813542427390868900966343379200,
        -160094505784336650626060006697202061872498684323840000,
    ),
    (
        -8154660057464779835473511372333070830205532881593303040,
        -184917991326051088143923050426704086963459209370145914880,
        -1995368738094205145268828708111061172701029576463802695680,
        -13649007157723664042204655485763980131790092684268320849920,
        -66502895697236350330682242163768785621009213249633250181120,
        -245814125373557385346969814865910929433757555249959183319040,
        -716686450004019027135867460561104105218789559223478585917440,
        -1691621274228438569976078460409967254848766219835725040844800,
        -3291515224649693865205538203301274069444727231079350270033920,
        -5348050916683514775409310070852425190679872099651333522063360,
        -7322527278003530739597466958882180678647847907677337237135360,
        -8501727629361295215123767005015800279432457126727534681057280,
        -8403036429329901987469254064678892500169549538977946564933120,
        -7083852672558893714768179949780289798342094806725472604235520,
        -5093400265824537976516096024005631775953515547832318046992640,
        -3117679192226374399857217591076945282895594756938266976731200,
        -1618229473994441786441677812850205378600802041176463163917760,
        -707817322785535318748928757651154052302720268903363949949760,
        -258534576487175827191956071440464881613236695311697243491520,
        -77848089642577594638136785361371975257861442794491264420800,
        -18977840414025763793489608411001981058752366895652568792640,
        -3649438620353766658843319487612062492480475194653391375040,
        -532433284524409806272162250715074975728766613079451120960,
        -55336401017997848722599069729334176538244927292694521600,
        -3646296587467476419897099821859392022068908775942368000,
        -114353218417383321875757147640858615623213345945600000,
    ),
    (
        9021488070592038940629589280492967812618403988604190720,
        203599661503907357118422382266011298459403885999575531520,
        2186463751979697737824923685964560825223081815556499701760,
        14884964377981945932793257561091038749283488322598113116160,
        72182030758140844213541878616547495043679035759916797132800,
        265556617328484465361445363575556612733650265108180306493440,
        770664787176887985123980198747262797105299807380248844042240,
        1810727310872037549941348269630333864346740734426310830981120,
        3507433544723408578866794302433487180410068034298255851520000,
        5673679603851892077981277468086053944776031187072640373555200,
        7734629206688823098576171757467767286590592882014722819440640,
        8941896534234239772658486834504283177847592361228266158535680,
        8801127765491802926112101562716686776598544967004863380371200,
        7389034073317596673002140207465590585927978604031218141162880,
        5291503801207820282427269207873313392086244281363485214588800,
        3226216723817057078652666360144326976748917707276181401099040,
        1668135037241541597995874084426200612730904298997461263496160,
        726908872520629029551196082177136613381542344046890474731360,
        264535750938598375197220637635590655095907844210436128099040,
        79370769044111375096534738954341034563262548115016855626400,
        19281776733856792625242342601975553678488553414388469365920,
        3695351257968515663476401274033359553322031944604523581600,
        537362533803114597990419864031174764984752817402212741920,
        55671194626728271546960622832920363245181021731999684800,
        3657096613651340400296476885803250891322212258615008000,
        114353218417383321875757147640858615623213345945600000,
    ),
    (
        9617699055583999663116031513878358873501858630698270720,
        217265673512460752347378328005221494634629586153394667520,
        2335568052010845809516404179917033155775161035766533980160,
        15916514522368511768241263315167232562959001358648297390080,
        77266623452996388690132321717116417596826855348525051412480,
        284573607826836743596971506851477602519812069468756194099200,
        826778294303075826790375546369184592153177062914257896079360,
        1944793985076032418552760015111278129019291940150227373260800,
        3771529960747343325508957754243272105877896018257694055792640,
        6108164310745537029293830087721429424204831674876952486666240,
        8337063963734768764546615883436444366932043771387039605975040,
        9650296667999439384942431065688552916837304095019181757096960,
        9510341655311446908349660412761317961200534244254659721757440,
        7994684333527029073335079646398912444062939275082186176023680,
        5732675952779018281014700340608018276847605109333711253029760,
        3499813198442937577401084305283758359939207387671348583530720,
        1812022482618116729225532655683329720401513285247259469522560,
        790680305585041274450481132215523968821639920696783787314720,
        288138204483573269346147736916321580893334039579425524172160,
        86572274654118282090742927731203996594539014167369326869600,
        21060682873547351876691749566241702676059905474283468616960,
        4041965557569102134003987787913405492621841265571588489440,
        588597931452473772170156895400200930944278679979194334720,
        61065739587292883246109798574814086074102667975338795840,
        4017152143661392709411156582083555748904174602371420800,
        125788540259121654063332862404944477185534680540160000,
    ),
    (
        731246293206648568184015554635641568647479720865546895360,
        15751487528066177036878077061990825259980162337543269908480,
        163452365199454399850140920660674809528737839809198943109120,
        1087596082226424608007186592698467276012102727772287245746176,
        5210636411208032842628166045617207201781203984387093752184832,
        19133814015057233626356376121150032618587994282956410132103168,
        55970362824026755328019645323574136319943496909405419202412544,
        133823404108794194889945675547664463295064823203220382543773696,
        266263303848818379612123039297641180773910553914026183634190336,
        446528796775721312554588415972246105736652953596531837897932800,
        636968767773146654115946506974271046947963829034096348100722688,
        777852442832189245380582396974361688375324999838952617165512704,
        816608581941629480851519433958549635742835032448133957726711808,
        738731104219821470317924232354929543442998900383199431342206976,
        576236176177142592156006349946195328965306089215060461368593408,
        387199403378975243942865192545494966124963875737443183235950592,
        223529977148241709153201785497829105515327415305130665477842944,
        110367960628976449895982172298840419256435000792063411020276992,
        46296185807225840507780878162781440963642704777444276193241856,
        16343409903570346865837228257273881029634310381680679248493824,
        4792454332887425653777402341142380552078258169574692451761920,
        1146264734138512237475292806237560084061703880038542154649344,
        217891597826328639293641336998251889501884463017140978940160,
        31663819966250210634475546964506335754686386359582907600640,
        3303840172502916280683322050854827637942416335455599183104,
        220386741324072970864585656362611025798519571931507918848,
        7059887711955210530537714106860751333935986080696284160,
    ),
    (
        -151588574185855133571009942586292456789928617925672960000,
        -3259072939007458889536428041609466496273513138303795200000,
        -33673009851907600690196812518320969038797201784719802368000,
        -222574692038951101604183304505896038456828335731493727895552,
        -1056997800729724856493865113216991826115213764516601321750528,
        -3839568600100193502767750667094172884679514437352700465643520,
        -11089906716508681173932671184104329546979330849024919276224512,
        -26136859069073594897829880745274126921587613303614916241096704,
        -51182193117202925471371012061287312549773510895242941244653568,
        -84362440447960215728258563984024436772089085985262750952290304,
        -118136632664679801013686946211763428614345460552811124264269312,
        -141472035848046885411642525592895593414095314852174384047289472,
        -145510910428225980953586226836502344008504078001360144955992384,
        -128864643923423100895345220509716684291203013366449406281678016,
        -98338183417288133586068688821958277921600339686602589353970480,
        -64607754149918483721601712188217871752120232143992630165492368,
        -36450902844048343316685299142340283034575866230144075612375312,
        -17581968464100833561944886149567070958197159926892092580485344,
        -7202472987327740653504608173888068517431854822681518586408192,
        -2482433446684810579285139133690164767590708749769310691448192,
        -710560965082563525453566286738054000832536121082223007746240,
        -165869897977642511775023559335284380914940229893041267832672,
        -30768960457143580496433375442981576678374229299488081099664,
        -4363098052338894028939060798610715126833771100700096716912,
        -444221666413729325353985718717903139481592128334619141488,
        -28915264722474877338552439312403723041278830729989307904,
        -903937235423422260860179138004808926018905854503417280,
    ),
    (
        8614208647218861347327441550265714827046445771988664320,
        191451000166609322669572229016205325357827671530856775680,
        2031620003074858573416954582336248768333595196026897039360,
        13704504049929087049972034297417295779422435748774129172480,
        66000397413856926900464945368025867229335766736118187294720,
        241605831329844715471621473442744141854637428613837341327360,
        698819624473304527393531818900898835521669809699043177267200,
        1638841585425167940642919621448467283219649621005238274621440,
        3172771823957176483298756769565979855465509332227519858688000,
        5136067003728087828607645875379726904605443306959249379409920,
        7015593481246602109961649208512236938685301499469131200890880,
        8137074041166528838629316979910306654693624877253850951229440,
        8045959987506132929176139134532385592620134493888125878394880,
        6796244351206409067298929952392589179080349894369090364838400,
        4904776994145765599158554552272006065921538803034317045641600,
        3019329675148542909680954929691455038648465849918617719864320,
        1579689194768317865147715388858004873899277020910075417685120,
        698313443683634337373207652034756789490004731851946394666880,
        258575352466974562996729168206448494266841086217845270849280,
        79220023932054393464876374170466172760873479948188595969280,
        19734077170716574320421205731406093669380156690363852191360,
        3897479632451298999973528352283529643907730092693693836160,
        587515348003597027070869923165511713649117568801897124480,
        63539948746509912585928897439269852467669820022158256640,
        4393578060328741388122827158723503654961898523174156800,
        146035070045102511544474934902025247836728623985920000,
    ),
    (
        137734656668002204485443734429208638508083879890596659200,
        2996503059763587746675567652038059962649472592963541401600,
        31306656300741834862315284671604594626284631856810987356160,
        209101370238402575416114440833657687018838734176930058207232,
        1002711003786813878886142773003604241642271826792873036087296,
        3675370108032299968780615240434022132889248570451522213117952,
        10704395454904768667944382612418708665970782988718735290925056,
        25421694792016270025619193206285765101107313853486800713777152,
        50129231550530403229484779424484792982477501870942297762283520,
        83147634363080422910287663914347896901860133156875023947704320,
        117091480277204192250746845727335627900102205198626459641189888,
        140918110063313198421514068246361890236997650953151962437904512,
        145568510470589836319262810342088314847256776312533571181410176,
        129391723855375235656293310391984683574013396755486105360928672,
        99043552844861699873120976961649129588900607200349621582986160,
        65231292298177107934958720479004981239661261911261858296043512,
        36871313436142115322618340574372324183609078497623499696844904,
        17807550320766830623499855585442178012492790326293104090390184,
        7300081548291492279458611223561609344383374645137191666425016,
        2516468863375476781892390333641933942507225752898085850713400,
        720023739190495947266982239938268190634294465588384652923080,
        167924082689830174464929024839806106608668916170149827221208,
        31105046560525866754146216999214998915623935012342652048760,
        4402121449795766607649912874751837833745077973857605272432,
        447090319838608527918640614943596355165308004433404035504,
        29015702193077479811981348105515368477503153602711909824,
        903937235423422260860179138004808926018905854503417280,
    ),
    (
        -54893899309642135776363339726615384590204599794369822720,
        -1159779971566613103491532814183421820458498260132335452160,
        -11728631513632155818155830067747333762283930003669212200960,
        -75566244518200119911248792807435390311366936860531978403840,
        -348301116967119193311401141910087392941023552365372689612800,
        -1222557502314561112841067787971640708652598618479606838067200,
        -3396477341597854802116292249947380671617583541725298237112320,
        -7663034877109047567885340902811497326600812536258956297502720,
        -14294301163659053112879103952469654270841177318470050747105280,
        -22327901460909358752793455839565695843480405364611068883681280,
        -29470796189712152775152742000741272750846362005343004723712000,
        -33076470109205047851355479408898187225564013812683763623764480,
        -31693792569664212384702117064741921886433972422306031994030080,
        -25980967775006597712492716967225412298457711697459834532951040,
        -18225420353630600735371744075452244984204764663054406886429760,
        -10923863019802268576879218770479818279619559798391653043497120,
        -5575078453303954916157860469838834652934254210453920397099520,
        -2409007823458212140680136105535100879420141222375992484893600,
        -873946343283163727415301842897902113865212013296567794625920,
        -263006786022162638577862228543599076073614189587873768948960,
        -64542290266207865648328049357489624462910127682046766950400,
        -12598332488186474708228292104978497575853666588073565508320,
        -1883652770347490354804466465939360469261683492629348504640,
        -202845111896998834889289135162128262965355694932231636480,
        -14023687150257029028116798863364591180099194959252940800,
        -468037652498029519706136353946515074074735332835840000,
    ),
    (
        -39188557395733183362846598910833596100363565138674974720,
        -822114730031238705789448196870195920044523847832840437760,
        -8254048842174300338623955885940991182272996578627871047680,
        -52789508256303509065133193208377591433479206068652511068160,
        -241495353993699806767302006851184332235368416248096274513920,
        -841180758089470472126714748519697341443347455789455030353920,
        -2318708884194736973249338959042384910536309121877534413946880,
        -5189772586845295966155059943951106614767342785385683143229440,
        -9602329358337479923095886021574695320861030469419108926668800,
        -14875461326584703630226471711073895155547717536110242330787840,
        -19470469559140227831803429906151859144932220345009122318612480,
        -21668763372629579061798087664176619693246306306984548844101120,
        -20587764423490373305029003738483479714599748052935349394490880,
        -16735102104923758098621415289140732989834423043038431123715840,
        -11642436173402567464444331220267868838644560545654037981787200,
        -6922107158244174332946035680075480355333320726225654729105440,
        -3505661844805508540620417714930747397605975875880846701360000,
        -1503995203966056722340188452175485580644461463088859187656480,
        -542123067702139784969035234462497481194088370994634995306240,
        -162253948400181366425337741267926619529808218336182402902880,
        -39646151718968997590570347686732826656849588083744331031680,
        -7716436549490551069598776426437960905669759283513526808160,
        -1152313268306553336544293837456250514441313051337533385920,
        -124166229505813798203407606755268205930148068574923164160,
        -8606566293109060803706983021086848778088455664823564800,
        -288571321560210613896937393762595892375525613647360000,
    ),
    (
        2123421836626198668991213181648724766801673627589672960,
        54661559605637278558784627423307782906812304250026065920,
        663861045335712387886247766326566166720771547354711982080,
        5072952650383464579177554984601422080356402482759042334720,
        27433242650384115191104031922690046287206014927163118059520,
        111904834557434627038939865584079526978035719741779486965760,
        358269261774036120524794496869602185914142962251620855316480,
        924513658201068138444253148215977723001449642809676575539200,
        1959058139493416981449637205656949811396346586750834089164800,
        3454515839458356898262358883954596036708367099828636446965760,
        5117432514714410850774348866203727938430572840605236835409920,
        6410538962133691702654500629978798733739518891031439791595520,
        6819220629465799267315894306028540214899377444624202802193920,
        6172991743759576383232285872319299140568625520979539680101120,
        4756259776814690937368567198106155354183870411187838338754560,
        3113863090070212440001951740119287618170182990162207693438400,
        1725682532736075057841083567746605216717244273650071910100160,
        804619240381069377970777123773006090956266251770783726297280,
        312806380467232656271636041436591696472944775410520805812160,
        100107345518645390836448016204030731537618839706645248971840,
        25901389469954339349587424766649505960135907273179804767040,
        5279235051846377295772743973062671342994657428201485258560,
        815247903807778935767983908553429552281896703898209518400,
        89559354695640256426174832485333589605428804631137688320,
        6228575398785532453553303940475295825692229023972550400,
        205835793151289979376362865753545508121784022702080000,
    ),
    (
        46740760816866282588331548686488519027694737930007347200,
        984341885961794387267013296392478905195616087811135897600,
        9927201240805134761520289239346334368637387568508179578880,
        63816230922868321606244155557287440113970198410293611069440,
        293630337892805996592877977562873984182078280485510504775680,
        1029392334597771425242987625306842068766361922189211525447680,
        2857801280032008607682706770268003219947510949971484298444800,
        6446500700534983389767325568028054411428923768046930502615040,
        12029147283147546883595994225146111499736209420413109121843200,
        18805954009508158618080738599963193772278030991443706919976960,
        24856305114003699631297152428124416325436278400687339474360320,
        27949447015917732814589413397957877319870354066603427558323200,
        26843210258506610527765377722529489710952120634422160899121920,
        22064593085612107390190137636463846631581829659566910365837440,
        15525331071884519968503085219761189734154082854377589011990400,
        9336015892736441541342024614062084297367100014852866124342880,
        4780806246995960773988619722543421778733588787550507674859680,
        2072640034621092223754889241461247853657755036119893071444320,
        754200842800777365655830658504830569545191305041359584998560,
        227540353863786153728162421524849271739564947377251284327840,
        55933300543626446977946385651020258898728215122253475725920,
        10923819896284162577308868018078695639953471447120105866400,
        1631700943165096526341406964461833945967521297491105740640,
        175210793395438749789119677429635359716135349311252617600,
        12051251006004734072166975968620381888520451338180419200,
        399112766030347825043502636482092554144631848061440000,
    ),
    (
        -14747473115301184456062794299096908760586372985315655680,
        -343182532725698141765037052457860648042462991710672650240,
        -3802656055588819890495118117406028114216286101581321994240,
        -26725500872577490583236094778738375072210603904776945008640,
        -133856439846058713413751887971633682513200081530755733258240,
        -508826587197643190077073460087799371419661002437231525232640,
        -1526262474709588200359195129431025675916716954257414512967680,
        -3707654806206074272581751820175490817558948840215231221596160,
        -7427387862785621774168048329980597551196468351613638038568960,
        -12428498043699476926797401681513274384785851457244760345804800,
        -17530649031690115141553276456430580892345397264712371499376640,
        -20974044669824852674092519308073908525217114567495443165806080,
        -21368155803713107690715799083616221618341278517645355613826560,
        -18572389775460654845473094133294776187553901242011544594437120,
        -13771429914885107522659235443563113991431817467476529270880960,
        -8695098598438598347384707438223349765098431847530387604534560,
        -4656360729277802702209354224581372684858571999303231942071520,
        -2101716909931828532186973863179717533072596161711942678764000,
        -792302769200406615990381425020277959626460418140508359244640,
        -246263819682669974061400631029008023900206242107525251264800,
        -61976157238438929488946353082115926558775528612411297356960,
        -12304228987339296048811149240527530216402910352056306128800,
        -1853290777633982740105260770419199162900411186438158105440,
        -198840473648984826442485204549103876472023957782946551360,
        -13523247153981735644037725218143797577946503576012967680,
        -437591649143853511711230684972352302451496403818496000,
    ),
    (
        -10813074028508171061679692530084565782870164936253767680,
        -250633716857729035101121541354981972133566274699358371840,
        -2765919936312490069074747985639413677948901594382687272960,
        -19358755974461381267246117318548192953234926700433181245440,
        -96550488510759025831587468417503808693029247487477505064960,
        -365439871070678171843169295027258288178093121541638853754880,
        -1091379023479372016390942562829246677094738214448813964001280,
        -2639469906237796285877531295798768843418362264087785084682240,
        -5263765178208581723886343499457241187735049377266115388948480,
        -8767885340911173313827385537132503911361721658944153022545920,
        -12310156985848796641307996909187574448552108150965444715857920,
        -14659238301721793332467491238575738473812042568075962790494720,
        -14863968053332827355833906264792394102319727523540773123655680,
        -12857294383696596070303630019967703232659124293111746801066240,
        -9487488426241903011768593372040803274587428822782165536541120,
        -5960935600355716094998894917012407593522538116830331200458400,
        -3176381329801759510806746137150561548676609006804035477335520,
        -1426547198288522569198852911470197152192833944547353198101600,
        -535069997137243246841889421045898006998967641632495629954400,
        -165466996107914048608742817474411955157405760249337206037920,
        -41429862865794138596227738325593214598109666679937725162400,
        -8182985643194941616120149915290758954676566075862982002720,
        -1226209774780511855747525609542539790292152803489721089120,
        -130885483252527630954615120265936705291412745604954121280,
        -8856116489539324085253374409131471814910226783461927680,
        -285120691254009082543554488117874148287211942557696000,
    ),
    (
        10119207241825505130263123522908994460193092289072988160,
        232876354068614240318812111955299760679984348177912299520,
        2551606797096801033681032286193798068049427877052022784000,
        17731867616912939671107105220227720892965093894610590105600,
        87813237661840371764688962921725774087650741523294967562240,
        330052969550340519754329257427214359425119336584905930833920,
        978915849437383763540726784355756882868635811916561756979200,
        2351435182839567961104126158499959098749485700207956738703360,
        4658085072882101926009627816788067019022004469967561166110720,
        7708168962061055537399969340173058452497645454878633064325120,
        10752721974322831728409612983138396805291324669351611011082240,
        12723875388743415892296903950810654457164351521408855793840640,
        12821889410683389851575071705128272749958575839398324960531200,
        11023850534506228304773286162191386721223488652260629061004160,
        8086481597707170023462955859943135658332968614053429857887360,
        5051337371763778719691828984507438783021032771088898308233600,
        2676504373784036142787655926173027692658608097466891369018080,
        1195433489242937028979749060635314269412290744915349149344160,
        445979879054081116079882779341890316879866393054736985685280,
        137196773329718456692599608948926272286232297147890821497760,
        34177284985964459300142404624990231572022485810951189329120,
        6717268246993505887982871566946630646270471593097812417120,
        1001774312415235091935520066305561089288914791539376669920,
        106436599968677115405344440821765584992168209876936563040,
        7169869401931986971588914485189966915940893463733196480,
        229849969018940476970271866758125817402658825350656000,
    ),
    (
        49841999556063293884709848432464719175191789544092467200,
        1050595618490719396273019584475204678035346906070751641600,
        10604710635551634055730222654525362230675555483132603924480,
        68230227906717678064581432529263410703623588618780037611520,
        314203014999548701836011279359216735475709376841214024744960,
        1102409370133111444846400737330244767453499758895457380597760,
        3062908292532330823383167291515738700811210755240749075660800,
        6914361975613894903380119086487000986050061577974506673274880,
        12911414201313013784284860465348127074575714301942978342420480,
        20198948986576822872589147912371910308752918522297612593029120,
        26714487698358804801230632906609179020839531636445371615733760,
        30056746998771195508491830476206267786604942551392403650649600,
        28883034162290367190196941318240267707050858262359481987091200,
        23753360805822118303037314093664163546254022190493355952302720,
        16721403653443904443715955650893579296100736861170646599929600,
        10059578490905723569851738009639695984515094788365195532992960,
        5153380131570839603660417063125482397239892959359949514623360,
        2235005429586728820143461167269572565593101782053993313562720,
        813583828007329805163091072192987869849766680223050411498720,
        245549694739765777234935425374274316728467935570208498832640,
        60385494459220995317235302356786457831586761599158902520000,
        11799031860078241521659932291873985137091666171895085190880,
        1763461273681677498248533766981899704374215533537716127840,
        189496547766622732430657428342267141008768435293872598400,
        13045742291860717935442492441907169123926298901719542400,
        432544026923064219308226661763986488007112943264000000,
    ),
    (
        -25140838645840084663905119255628776645605865303687823360,
        -584287284519921186734365357282515590945068687059666862080,
        -6465659544985211191971412532358945082935599275873350451200,
        -45379882125453476970547594797936338245804125325432958484480,
        -226974464796229780059272891606486282818168261151254684631040,
        -861583185600325161182634206816063003130788770318366046945280,
        -2580694189564628596349374091734740150962234291918830664417280,
        -6260042843754448372388024226073061509184822960362088752742400,
        -12522068829423558488503463446096963618139376785251136919797760,
        -20922437920772740353311369543709006999332608999728930702704640,
        -29467096604358823113166082608082830065088531494114464048947200,
        -35201377570579368955898314160370400142854203933134630414192640,
        -35807614680633224850778352802209703100646939073621049449868800,
        -31074213803367615846417658021574305827160673425755337615438080,
        -23005355222013119528936783997239603466204351754328572142092800,
        -14502269129896886208566432180599569446766556949697077960510400,
        -7753791731664351794943853764852579811138534646118899864682240,
        -3494161207782956370632622558561018038624552833373977131374400,
        -1315094544826263036755752955213125063358334148929302600697600,
        -408094048268178099764085564415386590660881889999366418363840,
        -102535909280600681146369174311185800823765859398798450434560,
        -20323411958470997193594146359055346912417125588894780272320,
        -3056169989921713732732963293290973870410805842893037809920,
        -327365902356840508518444271767223755852144858501182240640,
        -22228497179629539122380367617259901986014793097266845440,
        -718138211661167261379754887184592106113779812538368000,
    ),
    (
        32662590749432297311422604678128308582078702250602004480,
        752874879949668957327221898000842403735827685724190146560,
        8262886698626699569913585527742365444059435566321840947200,
        57519991112787337602240662878787218856184894624867979100160,
        285361297411598561430009838906124660641163054813835826298880,
        1074516600943995936230824622815344298383072006886284444303360,
        3192951650184090236750744992039407699466046609930722246656000,
        7684581186083996489884504388410584896823155509545477325455360,
        15253070288728759600687415670627512381104492069944908196986880,
        25292166134412679084568982269371454293790421735443109060157440,
        35355771264099266512902656734876732541993294728633185991065600,
        41926678095925372794511820942351121309820208572760675333122560,
        42342272410479039275755022940959212911690533200707156376285440,
        36486175478404136213423054762410371418246836603622639711155840,
        26825580700235328106505189426251327815390365898359023666671360,
        16796227495874175738373277031803393015934001932698560995627840,
        8920929942595081736122240233867503855997392190445887003810720,
        3994153998386601117162948951958910667106746237193587530355360,
        1493796876064332660436214460253888003173315252800123036930400,
        460697383709635630577638725594179906901175306028188891337760,
        115059449305901604301290628918191756232706530103400809419680,
        22672833371166434346593925081954837610467270048089956806240,
        3390192825421349327951622683076743941852317411694842289440,
        361157475768879158503128179658623880323714521498366674720,
        24393443970497236732070013204790526434033473035378541120,
        784081900948524976994774842324153907789832842033664000,
    ),
    (
        259233573152808785664047093760, 950690119833139925953912504320,
        1498447654275313456831604920320, 729751752975470998226703685920,
    ),
    (
        -67531205179782441872263319040, -228132128713285211297845294080,
        -321045746627371809565642982400, -182895527329529071604708903760,
    ),
    (
        5748257413041348767879721600, 20116419289064958667266627840, 24851615550088694430945145080,
        15739305077482407395928958284,
    ),
    (
        67724632977499225636512791040, 193169441878442112285076008960,
        319834151652166415751297807360, 182895527329529071604708903760,
    ),
    (
        -26641354392829806753733384320, -89317169687903681899966348800,
        -144835635194874444558233649608, -73450090361584567847668471992,
    ),
    (
        -17365951887843230433411531840, -60144343312088037129034279680,
        -108588925362103839669426420232, -52464350258274691319763194280,
    ),
    (
        4280132973460561008775074000, 22586629861678712510340031680, 1841043176462686343152320000,
    ),
    (
        11159893330336107319773394080, 55164832771663116282641817600, 99538359638118400424653320960,
        52464350258274691319763194280,
    ),
    (
        -12847253729227757133799639680, -24197303703503147922922533120,
        36522464095632043532410283520,
    ),
    (
        -7921824886310675204713302720, -8744670029752158131681022720, 36116322532580304064497323520,
    ),
    (
        -165279189069259684789720140, -2413485133833246379267838400, 23309283373549615562277427200,
    ),
    (
        11194353601830548454209990400, 24536026058437472603632171200, 6393711721984151697586379520,
        11548449051815584020034944000,
    ),
    (
        -5662087844912446652036544240, -23796564760434331543986987840,
        -54134603325945338587533918720,
    ),
    (
        -4259925267054666083900025840, -20211376096666877939937731520,
        -35985776332199906273180152320,
    ),
    (
        8165438899937004805099155, -357876628605268850597841405,
    ),
    (
        2814798976762321515500430120, 13542504482634351144637469760, 16229594687914123124917815360,
        -4330668394430844007513104000,
    ),
    (
        -5432618564126009959100265, -653561225293727846501177310,
    ),
    (
        -13531977337178431781138475, 257963968517533153990298100,
    ),
    (
        16876246296512879391784725, -190423360937415566011215150, 208455128440842163010133024,
    ),
    (
        12556419713495164321221052800, 60318479132434090533342424320,
        106852893345156723779867156812, 57710785284102160451739513708,
    ),
    (
        -20132706193300645164534625920, -31401216179252984515198204800,
        73231900400588370851161704960,
    ),
    (
        -203970853342548187470478890, -2645294617301459248451337480, 23282735214809809622001484800,
    ),
    (
        36115453074155285719440599040, 79570394677979523054921623040, 15934695091010266559526800640,
        34645347155446752060104832000,
    ),
    (
        -15465471494645790731778215040, -68778915784328255388761975040,
        -143730087959863563143363642880,
    ),
    (
        -14104829734238176971798438720, -64736470365532726347923374080,
        -125611601718963623332182382080,
    ),
    (
        107599498848735210684278415, 3097545116231946915901704240,
    ),
    (
        12104195393164921469606544480, 54918833806689949106739187200, 77412195094216213764389525760,
        -17322673577723376030052416000,
    ),
    (
        -2788941334266928103162445, -2086633363634640537529876560,
    ),
    (
        -91211343952358084230537650, -1789619651606074946392357560,
    ),
    (
        -90471418756109884486602315, -1744408616415247666950789240, 1042275642204210815050665120,
    ),
    (
        9245650409338747309560738720, 41841771939879304918277894400, 61178807812196404076575147200,
        -12992005183292532022539312000,
    ),
    (
        89872122281633623970896725, -1713358044398702529958498200,
    ),
    (
        10368011082355733849156730, 134919218087338393858540860, 2084551284408421630101330240,
    ),
    (
        206066397676129160648007237120, 1116053204645381727293398609920,
        2098383877948917934296223948800, 1070454277254060237854674759680,
    ),
    (
        -63283143500715433353253977600, -312096326721475729165784755200,
        -623726835446126179958309038080, -363960698316412855017285878400,
    ),
    (
        7171651236804118531687725120, 32646624190309832093683689600, 61671369862436658868617212160,
        59969153509799721010496535312,
    ),
    (
        61883219162685199252565652480, 320872517696047303966888258560,
        624685261091970722668666951680, 363960698316412855017285878400,
    ),
    (
        -33446101052827279193089023360, -155284461247644697190157734400,
        -229458979863037314421039733760, -181922595896952607585425868800,
    ),
    (
        -22228742699450252184789057600, -107685361516556044343483988480,
        -142933017350364583265348866560, -108958971251656271747398914288,
    ),
    (
        8984847555552425948639992800, 23317083692802958426465184640, 47309027684982815963803737600,
        98574579389252609231294039040,
    ),
    (
        26155473567340413588595168320, 33074831781474369162670517760,
        102495629820023220039077306880, 117000659211892467325615664640,
    ),
    (
        -5324636974395176825240493360, -36135247982611275723927582720,
        -283467846330560314022181765120, -196148765065912572916222778880,
    ),
    (
        769484315218220393550932250, -9453573771659187849119095200, -224535807323460061044627594240,
        -119208252334799443898214881280,
    ),
    (
        3406087703774381647054183920, 40437181749478854036259221120, -32176787504069547279019618560,
        -24413469425697027698443169280,
    ),
    (
        -5837855679179039941107399360, 13759984018106211374576236800, 73356773600557781910019664640,
        91664691656441024351095891200,
    ),
    (
        -7874104374572373739363091040, -17386275598623023566164687360,
        265109880884811777721839098880, 8299997658096032753334429120,
    ),
    (
        -3517937070166261394133012720, 3560866510337640111786136560, 222748280476211427795958625280,
        -3578798225942525841268431600,
    ),
    (
        -1669585076276998613101971840, -15869164077010269518811756480,
        58796888701559941255621132800, -1451824731650174145409851300,
    ),
    (
        9900887306195307771926125920, 36900111667330562196374841600, -16773819709397683191238768320,
        146917901342673844448317056000,
    ),
    (
        -7753611662576040916691578080, -29040318831432284743370976000,
        -152330465985003183590198115840, -1160873412802126579203444720,
    ),
    (
        -6015945337752749456691411120, -22565069940364648069184118720,
        -119092206651040125123565432320, 7849674742342511384187688800,
    ),
    (
        2329192674834357088817713800, 7161100783691476404695915520, 33669427058655086117341722240,
        -41275233977688318715828842240,
    ),
    (
        27535940378031240327614480640, 39604969692646900826395144320,
        117883320323650752654317882880, 129995130347389082153146083840,
    ),
    (
        -3619906833267867322642885920, -43894116950873675509801088640,
        -504859588573924869585847142400, -316708299079607701397485347840,
    ),
    (
        3231189260662399972081183800, 44011035039835389969526487040, -18367657279501828062861996480,
        -22383817945797498734671041600,
    ),
    (
        -15731298409117838375591360640, 53001565001074813483512956160,
        258319945312624057212567060480, 301077107271926533607127505920,
    ),
    (
        -18554761563811159382514141120, -30920559800352867690784905600,
        770116591776135233731765063680, -29431042055390948975451025920,
    ),
    (
        -14658344259234968090985016320, -23354679136390258486322808000,
        716825814429313244472586721280, -68390452472416874407074781440,
    ),
    (
        -4758739960537990858644853920, -30547604443117306029994535040,
        68622398664143431896139599360, 48680884388545302765590772480,
    ),
    (
        41464231072489846519442974080, 146771755048691807345544360960, 163772718381544164077336760,
        469373812915077659643157555200,
    ),
    (
        -28654445680414123236973044480, -121630961743913450250122641920,
        -511302123894335361976878981120, -21996257692747500576645376320,
    ),
    (
        -26327216718612305912442539520, -114465356237214568658428554240,
        -422115323173594220638285977600, -8165365756463759885117989920,
    ),
    (
        10888841589450176500169041440, 8194649733970773679902854880, 188805199404851886266966868480,
        -268680466937832477411996887040,
    ),
    (
        31131016912562556442995440640, 102748051787076046339333228800,
        -1887842067761804010102996120, 354187019906790625591302712320,
    ),
    (
        -40019179221492334957508889600, -169163214480759402757279964160,
        -710836621092519180033683220480, 55349679918235097584501804800,
    ),
    (
        25204181806019017143042462720, 86289294090620949708593041920,
        254613922098671760948971827200, -380197621541146554641039523840,
    ),
    (
        93005416000568005758321039360, 777215238539403878773402798080,
        1506429606491440709981632450560, 805197848559376984491329464320,
    ),
    (
        -33207545055222469194062002560, -267800472494564154777808727040,
        -552626356643925986661310955520, -342532880621234527820103002880,
    ),
    (
        4767499788936290923555720080, 38435496088570053077358270720, 93221091022711334426405786880,
        71127493461223846694232111360,
    ),
    (
        32080381513175814158881376640, 257653934511793647082451804160,
        542272801433949827674131363840, 342532880621234527820103002880,
    ),
    (
        -14934844872290271313226802240, -123012483775606461565569922560,
        -347042465904612134790067737600, -226125099003070098989680481280,
    ),
    (
        759030331957337462676442110, -27371637342141345129104686080,
        -150136508360939778085970741760, -148564876861967128539603863040,
    ),
    (
        -2767441604804701233981531120, 1674113400461397364006298040, 167629529432821264295914183680,
        29361457184546245931927959680,
    ),
    (
        12026671045229554277787629280, 141088325304905060452843737600,
        278247483077846678807675765760, 151426400034045597404825226240,
    ),
    (
        -29107386859426649004307305600, -137186533146200279154260037120,
        -156680880934368029931279221760, 346553603886178263121042083840,
    ),
    (
        -56866474479082960307856602880, -249513473179026147656374548480,
        -440123092020883407585762109440, 307437753929723629388968458240,
    ),
    (
        36868094678176514129533242240, 138757062785300604367867146240,
        -14112473699722431356687145600, 240885221685404141817321154560,
    ),
    (
        10531857171754926216217713600, -103309930214207761716606493440,
        -169325928115154061697038136320, -143522776485032907846350154240,
    ),
    (
        41357104214765917300866380160, 61293059004127181454664197120, 21079452199772559872165160960,
        -740294460998017918784895559680,
    ),
    (
        75320648703069477022883715840, 255575085946139482691174092800,
        796613325559322513020527974400, -498221285002897696785619845120,
    ),
    (
        -29050280108902432893219356160, -94914600276211358698489351680,
        93560101342048081851931134720, 22153116113254500063729238080,
    ),
    (
        -10062449698805802269294238720, 79843625052143444869272376320, 7952038229802785382724561920,
        412495719719702621145998883840,
    ),
    (
        -26885370485448674062513896960, -55299083095591934090005059840,
        -14162180756488086660630264000, 34860192424630320395315525760,
    ),
    (
        -14070997609926654816662423040, -64921726320258648033682594560,
        -200928930756639781179241013760, 20924127508300558743995720640,
    ),
    (
        9383960898984873952376337600, 12777429360995525141035979040, 41139028467497557315068981120,
        119506691158432491630775887360,
    ),
    (
        13417231919781537830017344960, 148832784865248940377066539520,
        310208511736929688194222489600, 156449946407712700162643919360,
    ),
    (
        -91832549466975437587863271680, -478112935709627531058676654080,
        -544897798596143658616486072320, 611817615961015591696964935680,
    ),
    (
        29820897303469054237463702400, 120909264704672877292446074880,
        82887084670132282593161928960, 207266565190833203829516610560,
    ),
    (
        28481624786671842044247649920, -258434085484027777026490260480,
        -577897870259921643204606167040, -494167962584794270493641052160,
    ),
    (
        172957366621006878027229217280, 806656736839626232769109841920,
        387063211590260454406878443520, -1774728873615814238135523041280,
    ),
    (
        234905190847717169241506903040, 968397661011384586015058350080,
        1617356113785255112908105277440, -1533789001029877469845092679680,
    ),
    (
        -25487843117734057727532156480, -66220554677192270527113285120,
        -152543144683908197864205442560, 104908309156970274257934831360,
    ),
    (
        -39032028569702245051505180160, 221228626970005514404224583680,
        164857947759484286534328890880, 1483491083083485738577154703360,
    ),
    (
        -126464655435502619862996526080, -515048064266995230826826496000,
        -649546899100161788766315018240, 92788790731548952046821839360,
    ),
    (
        -169953536075182743953267089920, -587541096217310065901432893440,
        -1562973272775008176490324582400, 123077939730399475891493760000,
    ),
    (
        49488319504822120574737800960, 17570611724541915791854892160,
        509992527984658907950987223040, -600678246557794804685691955200,
    ),
    (
        -29782799700478520095073520000, 100040374875757950742892555520,
        286187933500058353048754273280, 1110288216366854466252057169920,
    ),
    (
        -208043504006400248387942361600, -1102510847654603726174624194560,
        -1242515812076592647661412208640, 79844812314737836104524862720,
    ),
    (
        108525136758348309400276807680, 328089190370618670899617797120,
        578846035146047847099260129280, -206912103737117879633007767040,
    ),
    (
        17256558570490937940319264320, 226187509375056120052662466560,
        456574719687017672325551339520, 240264174633815857702246917120,
    ),
    (
        -6900175280131307124286109760, -91987283940813230761624008960,
        -201313472170762400940755228160, -120132087316907928851123458560,
    ),
    (
        1412772247733803911438752520, 15071155940540551980732387840, 41938862831248083165311051520,
        30946678255989809429637669120,
    ),
    (
        6548514214171480975180471680, 88724142914456135869217164800, 195251197301956129671258647040,
        120132087316907928851123458560,
    ),
    (
        -4319711994567975166329260400, -59188993458854267346160838400,
        -125400843077362956448573294080, -89442767026838202786810247680,
    ),
    (
        9870840316111522434622457760, 37298020302007598779403143680, -96345276706542911874400465920,
        -57943305954163292330547371520,
    ),
    (
        -3030908047232108899082978520, 16375749019107032297812587840,
        -119571776125876287176866882560, 230359118093271802624076881920,
    ),
    (
        3293959952665681770327756480, 24699133250044414332912397440, 79532674901309347996420638720,
        61734967971316035705249050880,
    ),
    (
        -484605284584348324331833500, -5706055529949525320362464000,
        -166411978346257607275159357440, -52783015252195460160364383360,
    ),
    (
        -57828582009780045702574452480, -403093683935649381453112212480,
        -83942463796939495773690416640, 764163632960365688357549760,
    ),
    (
        12805523781705271438830852480, 57161153272792699078726982400,
        537760977442729592103427276800, -6987932517873562720801418880,
    ),
    (
        -1297249475408130697405228080, 93450924522144107033515223040,
        155130893326891504017370690560, 52906317765325293165894990720,
    ),
    (
        -4496751526921961783303822400, -89375284018312867936739427840,
        188782300946650053797460956160, 501836325535753443710801141760,
    ),
    (
        95745437632191955888707678720, 845918515862862820487802685440,
        1041116773399444046733383208960, 549188242687411330773987624960,
    ),
    (
        -15750754596411046601610473280, -136369017738210877537026332160,
        -617287129784603800916797992960, 98761394193958462674087072000,
    ),
    (
        5401411347296613578884738560, -149185143408223177576458762240,
        -224810604794085525498574126080, -274216933702893630330037094400,
    ),
    (
        153764485162046620131480210, 75551257933781585611400881920, -422977136841692657318902993920,
        -341347480156027513546070353920,
    ),
    (
        -18624924468727271363927462400, -267033285387352182535137100800,
        -919217257767348789188364042240, -474269160774969318641517895680,
    ),
    (
        -1767910063919278715994408480, 96687629208005951963647537920, 3160672009381671839057102400,
        328003694949354200559927567360,
    ),
    (
        2952766619952121725888648240, 32458511824577197688841321600, 62084029674469033620393742080,
        64430479718611431063002461440,
    ),
    (
        -63078317311525060909258782720, -350322547471515073683894435840,
        -238603559448720899010816000000, -76227238180519978602132149760,
    ),
    (
        12663286704864644161162953600, -9270005204044670686920617760,
        653890756250078473457122283520, -347744221654110372458729349120,
    ),
    (
        7563272162649516413243599680, 188896724518162480549172997120,
        688016786904982806617037404160, 216299929185792770119825121280,
    ),
    (
        107163940018550218774566543360, 468583587119834737773224970240,
        715190415307943100290756167680, 2212564483818621763055699927040,
    ),
    (
        210689560204736578066796728320, 1234436096872543832818538803200,
        1098611333761820487524049899520, 353897821321215609237183498240,
    ),
    (
        3372296196184952240028132000, 218146786384879379449710167040,
        -226750857701725413263593128960, 1421546360112696454911216230400,
    ),
    (
        -15433516227139813075747602240, -204445994643500165824504642560,
        -2100853973190911184696417730560, -1063929293650157485829186764800,
    ),
    (
        -69648701081623157118509418240, -201284002350593966835459187200,
        -1322399102599021975270364160000, -3762737747153651345803341004800,
    ),
    (
        -57319196180244128876793035520, -386724843894033684884910320640,
        -389562296653236678835048980480, -1395050097473688059155729797120,
    ),
    (
        20519964537789643155839655360, -155828412670650182686983836160,
        1945173962825484515529859399680, 574527416396988753501902346240,
    ),
    (
        -15673776550653536791643442240, -441111489494857572610458408960,
        -538755662945530744031673169920, -1604354146444171790956701020160,
    ),
    (
        -279843201370458499442594688000, -2068308852156140422213420277760,
        -1586013493659796717037324328960, -2649579979185890093752546959360,
    ),
    (
        61731645835260084478066944000, 887433655375925491125742571520,
        526027452649187061240861419520, 2301519230691498138857850961920,
    ),
)


if __name__ == "__main__":
    main()
