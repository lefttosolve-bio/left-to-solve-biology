"""Integral polynomial exclusions for uniform CTLNs with a derangement."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, gcd, isqrt
import json


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def interlace(p, q):
    """P has one higher degree. Both must have positive leading coefficients."""
    if p[0] <= 0:
        return False
    while q:
        if q[0] <= 0:
            return False
        if len(q) == 1:
            return True
        a, b = p[0], q[0]
        c = b*p[1] - a*q[1]
        # Negative remainder of P by Q multiplied by b**2.
        r = [c*q[j-1] - b*b*p[j] + (a*b*q[j] if j < len(q) else 0)
             for j in range(2, len(p))]
        if r[0] <= 0:
            return False
        g = gcd(*r)
        p, q = q, [v//g for v in r]
    return True


def hurwitz(q):
    """For a real polynomial use the Routh array, with positive row rescalings."""
    if q[0] <= 0:
        return False
    a, b = list(q[::2]), list(q[1::2])
    for _ in range(len(q)-1):
        if b[0] <= 0:
            return False
        x, y = a[0], b[0]
        r = [y*a[j] - x*(b[j] if j < len(b) else 0) for j in range(1, len(a))]
        if r:
            if r[0] <= 0:
                return False
            g = gcd(*r)
            r = [v//g for v in r]
        a, b = b, r
    return True


def integer_factors(n, a, limit):
    """All monic degree n polynomials of trace a with c_2 <= limit, Re z < 1/3."""
    co = [1, -a]
    shifted = [1, n-3*a]
    powers = [3**j for j in range(n+1)]
    shift = [[comb(n-j, k-j)*powers[j] for j in range(k)] for k in range(n+1)]
    derivative = [[comb(n-j, n-k) for j in range(k+1)] for k in range(n+1)]

    def visit(k):
        if k == n+1:
            yield tuple(co)
            return
        offset = sum(x*y for x, y in zip(co, shift[k]))
        step = powers[k]
        first = (-offset)//step + 1
        if k == 2:
            last = limit
        elif k == 3:
            last = (shifted[1]*shifted[2]-1-offset)//step
        else:
            # Newton's inequality for the even or odd coefficient list.
            d, j = (n-k%2)//2, k//2
            upper = ((d-j+1)*(j-1)*shifted[k-2]**2)//((d-j+2)*j*shifted[k-4])
            last = (upper-offset)//step
        for v in range(first, last+1):
            shifted.append(offset+step*v)
            # Derivatives of a Hurwitz polynomial must be Hurwitz (Gauss-Lucas).
            if hurwitz([x*y for x, y in zip(shifted, derivative[k])]):
                co.append(v)
                yield from visit(k+1)
                co.pop()
            shifted.pop()

    yield from visit(2)


def complex_exclusion(loss):
    """Root bound in the seventh-degree Fourier block over Eisenstein integers."""
    size = 7
    # coefficient c_k=(A_k+i*sqrt(3)*B_k)/2, A_k and B_k of the same parity.
    # The coefficients of the real transformed polynomials are stored as E,O.
    bound = [isqrt((4*comb(7, k)**2 * 37**k)//(21**k)) for k in range(8)]
    counts = [0]*8
    a, b = [2, -4], [0, 0]
    e, o = [54, 0], [0, 54]

    def descendants(k):
        if k == 8:
            raise ArithmeticError("unexcluded Eisenstein polynomial")
        weights = [comb(7-j, k-j)*3**j for j in range(k)]
        u = sum(x*y for x, y in zip(a, weights))
        v = sum(x*y for x, y in zip(b, weights))
        mag = 3**k
        sign = (-1)**(k//2)
        mult = [comb(7-j, 7-k) for j in range(k)]
        ep = [x*y for x, y in zip(e, mult)]
        op = [x*y for x, y in zip(o, mult)][1:]
        dep = [(k-j)*x for j, x in enumerate(ep)]
        dop = [(k-1-j)*x for j, x in enumerate(op)]
        ra = range(-bound[k], bound[k]+1)
        if k == 2:
            ra = (4-3*(b[1]//2)**2+loss//2,)
        rb = range(-bound[k], bound[k]+1)
        # One of A_k,B_k sets E's new constant, the other sets O's.
        ce, co = [], []
        for value in (rb if k%2 else ra):
            val = (sign*3**((7-k)//2)*(v+mag*value) if k%2 else
                   sign*3**((6-k)//2)*(u+mag*value))
            if interlace(ep+[val], dep):
                ce.append((value, val))
        if not ce:
            return
        for value in (ra if k%2 else rb):
            val = (sign*3**((7-k)//2)*(u+mag*value) if k%2 else
                   -sign*3**((8-k)//2)*(v+mag*value))
            if interlace(op+[val], dop):
                co.append((value, val))
        for (i, ei), (j, oj) in product(ce, co):
            if (i-j)%2 or not interlace(ep+[ei], op+[oj]):
                continue
            counts[k] += 1
            a.append(j if k%2 else i)
            b.append(i if k%2 else j)
            e.append(ei)
            o.append(oj)
            descendants(k+1)
            a.pop()
            b.pop()
            e.pop()
            o.pop()

    for h in (0, 1, 2):
        b[1] = 2*h
        e[1] = 27*3*b[1]
        descendants(2)
    print("Eisenstein block, L =", loss, "surviving prefixes, k=2..7", counts[2:])

# Numerical data from woud420 PR 343, rechecked here from scratch.
# Each entry contains an integer weight in millionths, a prime, and f.
AUX = (
    (1252984, 2, (1, 0)),
    (663877, 2, (1, -1, 1)),
    (181661, 2, (1, -1, 2, -1)),
    (95649, 5, (1, -1, 3, -1)),
    (68799, 2, (1, -1, 3, -1, 1)),
    (46223, 3, (1, -2, 7, -8, 10, -5, 2)),
    (68011, 7, (1, -2, 7, -8, 11, -6, 2)),
    (51483, 5, (1, -2, 7, -8, 11, -6, 3)),
)
LINES = {0: 1402, 2: -180, 3: -1400, 4: -2930, 7: -8190,
         8: -10210, 10: -14740}
UNIT = 10**10


def poly_at(p, x):
    v = 0
    for c in p:
        v = v*x+c
    return v


def auxiliary_checks():
    require(sum(w for w, _, _ in AUX) <= 3000000, "weight sum")
    require(sum(w*(len(f)-1) for w, _, f in AUX) <= 6000000, "weighted degrees")
    for _, prime, f in AUX:
        d = len(f)-1
        require(prime in (2, 3, 5, 7) and f[0] == 1, "monic and prime")
        require(sum(map(abs, f)) <= 64, "coefficient bound")
        for j in range(1, d//2+1):
            for a in product(range(prime), repeat=j):
                r = list(f)
                for k in range(d-j+1):
                    for l in range(j):
                        r[k+l+1] -= r[k]*a[l]
                require(any(x % prime for x in r[-j:]), "auxiliary factor")
        if f != (1, 0):
            shifted = [sum(f[j]*3**j*comb(d-j, i-j) for j in range(i+1))
                       for i in range(d+1)]
            require(not hurwitz(shifted), "unusable auxiliary polynomial")


def log_bracket(a, b):
    """Bounds on UNIT*log(a/b) for 1 <= a/b <= 2."""
    require(0 < b <= a <= 2*b, "log range")
    u, v = a-b, a+b
    total = sum((2*UNIT*u**j)//(j*v**j) for j in range(1, 20, 2))
    return total, total+11


LOG2 = log_bracket(2, 1)


def upper_log(a, b):
    require(min(a, b) > 0, "positive log argument")
    e = a.bit_length()-b.bit_length()
    a <<= max(0, -e)
    b <<= max(0, e)
    if a < b:
        e -= 1
        a *= 2
    return log_bracket(a, b)[1] + e*LOG2[int(e > 0)]


def norm_coefficients(f, a):
    """Numerator of |f(a/3+i sqrt(u))|^2 with denominator 9^d."""
    d = len(f)-1
    # Form 3^d f(a/3+X) in ascending degree.
    z = [sum(f[d-k]*comb(k, j)*a**(k-j)*3**(d-k+j)
             for k in range(j, d+1)) for j in range(d+1)]
    out = [0]*(d+1)
    for parity in (0, 1):
        c = [(-1)**j*x for j, x in enumerate(z[parity::2])]
        for i, x in enumerate(c):
            for j, y in enumerate(c):
                out[parity+i+j] += x*y
    require(out[-1] == 9**d, "norm")
    return out[::-1]


def certify_line(t, bound):
    """x=(1-t)/3. Enclose the auxiliary potential at 0 <= y^2 <= 64."""
    a = 1-t
    data = [(w, norm_coefficients(f, a)) for w, _, f in AUX]
    scale = 1 << 26
    stack = [(0, 64*scale)]
    leaves = 0
    while stack:
        lo, hi = stack.pop()
        penalty = 0
        for w, coeff in data:
            u = v = coeff[0]
            pow_scale = 1
            for c in coeff[1:]:
                pow_scale *= scale
                u = (u*lo if u >= 0 else u*hi) + c*pow_scale
                v = (v*hi if v >= 0 else v*lo) + c*pow_scale
            penalty += w*upper_log(v, pow_scale*coeff[0])
        # lo/scale - a^2/9 - bound/1000 > penalty/(2e6*UNIT)
        left = (9000*lo - (1000*a*a + 9*bound)*scale)*2000000*UNIT
        if left > penalty*9000*scale:
            leaves += 1
        else:
            require(hi-lo > 1, "vertical subdivision")
            mid = (lo+hi)//2
            stack.extend(((lo, mid), (mid, hi)))
    return leaves


def verify_potential():
    require(18*UNIT < 8*21*3**21, "log tail")
    auxiliary_checks()
    print("Verified subinterval counts", [certify_line(t, b) for t, b in LINES.items()])

def polygon(i):
    left = max(j for j in LINES if j <= i)
    if left == i:
        return LINES[i]
    right = min(j for j in LINES if j >= i)
    return ((right-i)*LINES[left]+(i-left)*LINES[right])//(right-left)


@lru_cache(None)
def potential_bound(h, a, cap):
    """Lower bound on L for h roots of trace a and 0 < 1-3 Re z <= cap."""
    options = [0] if a == 0 else []
    for m in range(1, h+1):  # number of nonzero roots
        total = m-3*a
        if not 0 < total <= m*cap:
            continue
        copies, remainder = divmod(total, cap)
        value = copies*polygon(cap)+(m-copies)*polygon(0)
        if remainder:
            value += polygon(remainder)-polygon(0)
        bound = value//1000+1
        options.append(bound + ((a-bound) % 2))
    require(options, "feasible trace")
    return min(options)


def verify_factor_bounds():
    # Compute the lower bounds for traces 1,2,3,4 by ruling out smaller c_2.
    for h, a, b in ((7, 1, 3), (10, 2, 7), (10, 3, 12), (13, 4, 17)):
        require(not list(integer_factors(h, a, b)), "low cost integer factor")
    # For trace 4 at degrees 14 to 16 with no zero roots the polygon suffices.
    for h in (14, 15, 16):
        require((h-1)*polygon(0)+polygon(h-12) > 18000,
                "trace-four extension")
    # Q is degree seven in the exceptional quotient, with 12 <= L <= 16.
    polys = list(integer_factors(7, 2, 10))
    require(len(polys) == 53, "quotient count")
    require(all(q[2] >= 9 or q[-1] % 2 for q in polys), "quotient parity")
    print("Quotient counts by c_2", sorted(Counter(q[2] for q in polys).items()))


def cost(h, a):
    value = potential_bound(h, a, 10)
    for aa, hh, b in ((1, 7, 7), (2, 10, 12), (3, 10, 17), (4, 16, 20)):
        if a == aa and h <= hh:
            value = max(value, b)
    return value


def partitions(n, smallest=2):
    if not n:
        yield ()
    for j in range(smallest, n+1):
        for rest in partitions(n-j, j):
            yield (j,) + rest


def phi(r):
    return sum(gcd(i, r) == 1 for i in range(1, r+1))


def dimensions(parts):
    return {r: phi(r)*sum(j%r == 0 for j in parts)-int(r == 1)
            for r in range(1, max(parts)+1) if any(j%r == 0 for j in parts)}


def balanced_square(a, length):
    q, r = divmod(a, length)
    return (length-r)*q*q+r*(q+1)**2


def prime_filter(parts, traces):
    """Rule out a singleton prime orbit or an impossible second moment."""
    for p, a in traces.items():
        if p < 3 or phi(p) != p-1 or any(j > p and j%p == 0 for j in parts):
            continue
        k = parts.count(p)
        if a < 0 or a > k*(p-1) or (k == 1 and a > 0):
            return False
        squares = balanced_square(a, (p-1)//2)
        # Multiply the squared second moment inequality by 18.
        if p*(2*k*k+9*squares) - 2*(k+3*a)**2 > 2*((p-1)*k-3*a)**2:
            return False
    return True


def partition_check():
    # The graph is regular of positive row sum d and has n <= 23 vertices.
    slopes = [(LINES[b]-LINES[a], b-a) for a, b in zip(LINES, list(LINES)[1:])]
    require(all(x*v >= y*u for (x,u),(y,v) in zip(slopes, slopes[1:])),
            "concavity")
    for d in (1, 2, 3):
        require(potential_bound(22, d, 1+3*d) > d*d, "small d")
    require(potential_bound(20, 4, 10) > 16, "d=4 through 20 nonzero roots")
    for m in (21, 22):
        require(potential_bound(m, 4, 8) > 16, "d=4 split case")
    counts = Counter()
    last = []
    for n in range(2, 24):
        for parts in partitions(n):
            if len(parts) == 1:  # circulant
                continue
            dims = dimensions(parts)
            require(sum(dims.values()) == n-1, "Fourier dimensions")
            require(max(dims.values()) <= 20, "d=4 component size")
            counts["partitions"] += 1
            if n <= 16 or len(dims) > n-1-15:
                continue
            ranges = [range(-1, (h+2)//3) for h in dims.values()]
            for values in product(*ranges):
                d = sum(values)
                if not 5 <= d <= 7:
                    continue
                counts["trace vectors"] += 1
                traces = dict(zip(dims, values))
                budget = d*d-sum(cost(h, traces[r]) for r,h in dims.items())
                if budget < 0:
                    continue
                counts["pass cost"] += 1
                if 2 in dims and all(j == 2 or j%2 for j in parts):
                    if 2*traces[2] > budget:
                        continue
                if not prime_filter(parts, traces):
                    continue
                last.append((parts, d, tuple(traces.items()), budget))
    expected = [
        ((11, 11), 5, ((1, 0), (11, 5)), 2),
        ((2, 3, 3, 3, 3, 3, 3, 3), 6, ((1, 2), (2, 0), (3, 4)), 4),
    ]
    print("Orbit enumeration", dict(counts), "last cases", last)
    require(last == expected, "unexpected orbit type")
    # At (11,11), any imbalance increases the least sum of squares by >=2.
    require(11*(2*2*2+9*7)-2*(2+3*5)**2 > 2*(10*2-3*5)**2,
            "uniform opposite-offset counts")
    require(2*(25*36+10) < 11*9*36, "discriminant Parseval contradiction")
    complex_exclusion(20)
    complex_exclusion(22)

# Seven-by-seven cyclic part from the M22 graph in woud420's PR 343.
BASE = (
    (2, 0, 0, 1, 1, 7, 0),
    (0, 2, 6, 1, 1, 0, 2),
    (1, 0, 4, 1, 0, 6, 1),
    (0, 2, 0, 4, 5, 3, 0),
    (6, 0, 6, 0, 0, 0, 2),
    (0, 7, 1, 0, 0, 0, 5),
    (0, 0, 6, 3, 2, 4, 0),
)


def witness():
    rows = []
    for a in range(3):
        for i, row in enumerate(BASE):
            sources = {7*((a+b)%3)+j for j, mask in enumerate(row)
                       for b in range(3) if mask & (1 << b)}
            if i == 4:
                sources.add(21+a)
            rows.append(sources)
    for _ in range(3):
        rows.append({7*a+j for a in range(3) for j in (0, 5)})
    return rows


def shift(i):
    return (i+7)%21 if i < 21 else 21+(i-20)%3


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            c[j+k] += x*y
    return c


def characteristic(A):
    """det(XI-A) via integer matrix traces and Newton's identities."""
    n = len(A)
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    trace = [0]
    c = [1]
    cols = list(zip(*A))
    for k in range(1, n+1):
        power = [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in power]
        trace.append(sum(power[i][i] for i in range(n)))
        new, rem = divmod(-sum(c[j]*trace[k-j] for j in range(k)), k)
        require(rem == 0, "Newton division")
        c.append(new)
    return c


def positive_minors(c):
    """All leading Hurwitz determinants by fraction-free elimination."""
    n = len(c)-1
    H = [[c[2*j+1-i] if 0 <= 2*j+1-i <= n else 0 for j in range(n)]
         for i in range(n)]
    prev = 1
    for k in range(n):
        pivot = H[k][k]
        require(pivot > 0, "Hurwitz minor")
        for i in range(k+1, n):
            for j in range(k+1, n):
                H[i][j], rem = divmod(pivot*H[i][j]-H[i][k]*H[k][j], prev)
                require(rem == 0, "Hurwitz division")
        prev = pivot


def certify_witness():
    N = witness()
    require(len(N) == 24 and len({shift(i) for i in range(24)}) == 24, "size")
    for i, row in enumerate(N):
        require(i not in row and len(row) == 6 and min(row) >= 0 and max(row) < 24,
                "nonclique simple digraph")
        require(i != shift(i) and N[shift(i)] == {shift(j) for j in row}
                and shift(shift(shift(i))) == i, "derangement")
    f = [1,-2,8,-10,14,-9,5,-1]
    c = characteristic([[-int(j in row) for j in range(24)] for row in N])
    require(c == multiply(multiply(multiply(f, f), f), [1, 6, 0, 0]), "factorization")
    # At t=33/10 the quotient factor transforms to 33^7 f((X+10)/33).
    shifted = [sum(f[j]*33**j*10**(k-j)*comb(7-j, k-j) for j in range(k+1))
               for k in range(8)]
    positive_minors(shifted)
    # For eps=1/4, delta=1/2 and theta=1, A is four times the active Jacobian.
    A = [[-4 if j == i else (-6 if j in row else -3) for j in range(24)]
         for i, row in enumerate(N)]
    require(all(4*sum(row)+4*91 == 0 for row in A), "equilibrium 4/91")
    c = characteristic(A)
    positive_minors(c)
    require(hurwitz(c), "Routh cross-check")
    print("Missing-input masks", [sum(1 << j for j in row) for row in N])
    print("Full support at standard weights, x_i = 4/91, all 24 Hurwitz minors positive")

def order24():
    """Necessary conditions on all rational Fourier blocks at t >= 3."""
    for d in (1,2,3):
        require(potential_bound(23,d,1+3*d)>d*d, "small degrees")
    require(not list(integer_factors(11,3,12)), "degree 11 trace three")
    counts = Counter()
    final = []
    for parts in partitions(24):
        if len(parts) < 2:
            continue
        counts["partitions"] += 1
        dim = dimensions(parts)
        require(sum(dim.values()) == 23 and len(dim)>=2, "orbit dimensions")
        hi = [(h-1)//3 for h in dim.values()]
        if sum(hi)<4:
            continue
        for v in product(*(range(-3,x+1) for x in hi)):
            d = sum(v)
            if d<4:
                continue
            counts["trace vectors"] += 1
            require(d<=7 and all(1<=h-3*a<=10 for h,a in zip(dim.values(),v)),
                    "deficit distribution")
            budget = d*d
            for h,a in zip(dim.values(),v):
                lower = cost(h,a)
                if a==3 and h==11:
                    lower = max(lower,17)
                budget -= lower
            if budget<0:
                continue
            tr = dict(zip(dim,v))
            if 2 in dim and all(j==2 or j%2 for j in parts) and 2*tr[2]>budget:
                continue
            if prime_filter(parts,tr):
                final.append((parts,d,v,budget))
    exceptions = [
        ((2,)*10+(4,),6,(3,3,0),2),
        ((2,)*8+(4,4),6,(2,3,1),0),
        ((2,)*4+(4,)*4,6,(2,2,2),0),
        ((2,)*3+(3,)*4+(6,),6,(2,1,3,0),0),
        ((2,)*2+(4,)*5,6,(1,2,3),0),
        ((2,11,11),5,(0,0,5),2),
        ((2,22),6,(0,0,3,3),2)
    ]
    triples = [((3,)*8,d,(a,b),s) for d,a,b,s in
               ((5,0,5,2),(6,1,5,6),(5,2,3,0),(6,2,4,4),(7,2,5,14))]
    require(sorted(final)==sorted(exceptions+triples), "order 24 enumeration")
    print("Order 24",dict(counts),len(exceptions),"exceptions",len(triples),"cubic cases")

# Complete order-24 enumeration, at the standard t=3 boundary.
F7 = (1, -2, 8, -10, 14, -9, 5, -1)
G7 = (1, -2, 8, -10, 15, -10, 5, -1)


def centered(prefix, offset, step, choices):
    """Necessary product bound around the mean of real roots."""
    n = len(prefix)
    if n < 3:
        return choices
    a,b,c = prefix[:3]
    var = (n-1)*b*b-2*n*a*c
    if var <= 0:
        return ()
    limit = isqrt(a*a*var**n)
    den = n*a
    base = a
    weight = 1
    for t in prefix[1:]:
        weight *= den
        base = -b*base+t*weight
    weight *= den
    base = -b*base+offset*weight
    step *= weight
    if step < 0:
        base, step = -base, -step
    lo = -((limit+base)//step)
    hi = (limit-base)//step
    if lo > hi:
        return ()
    if isinstance(choices, range):
        return range(max(choices.start,lo), min(choices.stop,hi+1))
    return (v for v in choices if lo<=v<=hi)


def enumerate_fourier(d, trace, loss, quotients):
    """All degree-eight Fourier blocks passing the necessary half-plane tests.

    quotients is a list of possible monic P of degree seven. An empty list
    means no reduction mod (1-omega) is imposed, enlarging the search.
    """
    num = 9*loss+28+(3*trace-14)**2
    bound = [isqrt(4*comb(8,k)**2*num**k // 144**k) for k in range(9)]
    table = [((2,)+tuple(2*(p[j]+d*p[j-1])%3 for j in range(1,8))
              +(2*d*p[-1]%3,), p) for p in quotients]
    survivors = []
    counts = [0]*9
    a, b = [2, -trace], [0, 0]
    e, o = [162, 0], [0, 27*(16-3*trace)]
    def visit(k, options):
        if k == 9:
            survivors.append((tuple(a),tuple(b),tuple(p for _,p in options)))
            return
        multi = [comb(8-j,k-j) for j in range(k)]
        weights = [multi[j]*3**j for j in range(k)]
        u = sum(x*y for x,y in zip(a,weights))
        v = sum(x*y for x,y in zip(b,weights))
        step = 3**k
        sign = (-1)**(k//2)
        ep = [x*y for x,y in zip(e,multi)]
        op = [x*y for x,y in zip(o,multi)][1:]
        de = [(k-j)*x for j,x in enumerate(ep)]
        do = [(k-1-j)*x for j,x in enumerate(op)]
        rb = range(-bound[k],bound[k]+1)
        ra = rb
        if k == 2:
            real, rem = divmod(2*loss+trace*trace-3*b[1]*b[1],4)
            require(rem == 0, "second coefficient parity")
            ra = (real,)
        sub = [[] for _ in range(3)]
        if options:
            for m,p in options:
                sub[m[k]].append((m,p))
            ra = [x for x in ra if sub[x%3]]
        if not ra:
            return
        ce, co = [], []
        me = sign*3**((9-k)//2)
        offe, stepe = me*(v if k%2 else u), me*step
        for y in centered(ep, offe, stepe, rb if k%2 else ra):
            z = offe+stepe*y
            if interlace(ep+[z], de):
                ce.append((y,z))
        if not ce:
            return
        mo = sign*3**((8-k)//2)*(1 if k%2 else -1)
        offo, stepo = mo*(u if k%2 else v), mo*step
        for y in centered(op, offo, stepo, ra if k%2 else rb):
            z = offo+stepo*y
            if interlace(op+[z], do):
                co.append((y,z))
        for (l,x),(r,y) in product(ce,co):
            if (l-r)%2 or not interlace(ep+[x],op+[y]):
                continue
            counts[k] += 1
            a.append(r if k%2 else l)
            b.append(l if k%2 else r)
            e.append(x)
            o.append(y)
            visit(k+1,sub[a[-1]%3])
            e.pop()
            o.pop()
            a.pop()
            b.pop()
    for h in range(trace%2,trace+1,2):
        b[1] = h
        e[1] = 81*3*h
        visit(2,table)
    print("Orbit Fourier constraints",d,trace,loss,len(table),counts[2:],survivors,flush=True)
    return survivors


def classification():
    sevens = list(integer_factors(7,2,10))
    require(len(sevens) == 53, "quotient enumeration")
    for loss in (23,25,27,29,31):
        require(not enumerate_fourier(0,5,loss,()), "low loss trace five")
    for d,trace,losses in [(5,3,(13,)),(6,4,(20,22,24)),(7,5,(33,35,37))]:
        for loss in losses:
            P = [p for p in sevens if 2*p[2]-4+loss == d*d]
            require(P, "quotient loss")
            ans = enumerate_fourier(d,trace,loss,P)
            target = []
            if (d,trace,loss)==(6,4,24):
                target = [(tuple(2*c for c in p)+(0,),(0,)*9,(p,)) for p in (F7,G7)]
            require(sorted(ans)==sorted(target), "classification")

SECOND = (
    (4,0,0,1,1,7,0,0),
    (0,4,6,1,4,0,2,0),
    (4,0,2,4,0,6,1,0),
    (0,4,0,2,6,6,0,0),
    (6,0,6,0,0,0,1,1),
    (0,7,1,0,0,0,6,0),
    (2,1,2,4,4,1,0,0),
    (6,1,5,0,0,0,2,0),
)


def other_witness():
    N = [{3*j+(a+b)%3 for j,m in enumerate(row) for b in range(3) if m & (1<<b)}
         for row in SECOND for a in range(3)]
    def rotate(v):
        return 3*(v//3)+(v+1)%3
    require(len(N)==24 and len({rotate(i) for i in range(24)})==24, "size g")
    for i,row in enumerate(N):
        require(i not in row and len(row)==6 and min(row)>=0 and max(row)<24,
                "nonclique g")
        require(i != rotate(i) and rotate(rotate(rotate(i)))==i and
                N[rotate(i)]=={rotate(j) for j in row}, "derangement g")
        require(all(i not in N[j] for j in row), "no reciprocal pair g")
    h = characteristic([[-int(j in row) for j in range(24)] for row in N])
    require(h==multiply(multiply(multiply(G7,G7),G7),[1,6,0,0]), "second factorization")
    A = [[-4 if j==i else (-6 if j in row else -3) for j in range(24)]
         for i,row in enumerate(N)]
    require(all(4*sum(row)+4*91==0 for row in A), "equilibrium g")
    positive_minors(characteristic(A))
    print("Second missing-input masks",[sum(1 << j for j in row) for row in N])


def check_cutoffs():
    def shifted(p,a,b):
        return [sum(p[j]*comb(7-j,k-j)*a**j*b**(k-j) for j in range(k+1))
                for k in range(8)]
    den = 10**45
    Lf = 3304727284678038355885812834461068784962503863
    Lg = 3073369109239291346466925678069310334578317010
    require(3*den < Lg < Lg+1 < Lf, "distinct thresholds")
    for p,L in [(F7,Lf),(G7,Lg)]:
        positive_minors(shifted(p,L,den))
        require(hurwitz(shifted(p,L,den)), "strict lower test")
        require(not hurwitz(shifted(p,L+1,den)), "upper test")
        print("Threshold in (L/D,(L+1)/D] for",p,"L =",L,"D =",den)


def residue_tests():
    for p,prime in [(F7,19),(G7,7)]:
        for degree in (1,2,3):
            for tail in product(range(prime),repeat=degree):
                r = list(p)
                for j in range(8-degree):
                    for k,c in enumerate(tail):
                        r[j+1+k] -= r[j]*c
                require(any(c%prime for c in r[-degree:]), "irreducible mod prime")
    for r in (5,7,9,11,13,17,19,23):
        require(phi(r)>3 and gcd(phi(r),7)==1, "cyclotomic degree")
    print("Irreducible reductions of f and g at 19 and 7")

def shifted_root_test(p, a, b):
    """True exactly when the real parts of the roots of p are below b/a."""
    n = len(p)-1
    q = [sum(p[j]*comb(n-j, k-j)*a**j*b**(k-j) for j in range(k+1))
         for k in range(n+1)]
    return hurwitz(q)


def line11(z):
    """Round the lower bound on 1000 H down at u=z/11."""
    lo = max(i for i in LINES if 11*i <= z)
    hi = min(i for i in LINES if 11*i >= z)
    if lo == hi:
        return LINES[lo]
    return ((11*hi-z)*LINES[lo]+(z-11*lo)*LINES[hi])//(11*(hi-lo))


@lru_cache(None)
def loss33(h, a):
    bounds = [0] if a == 0 else []
    for m in range(1, h+1):
        if 10*m <= 33*a:
            continue
        z = 11*(m-3*a)-(m-1)
        require(1 < z <= 110, "line range")
        w = ((m-1)*line11(1)+line11(z))//1000+1
        bounds.append(w+(a-w)%2)
    return min(bounds)


def cost33(h, a):
    w = loss33(h, a)
    for trace, degree, bound in ((1, 7, 7), (2, 10, 12), (3, 11, 17), (3, 10, 19)):
        if a == trace and h <= degree:
            w = max(w, bound)
    return w


def order25():
    """Exclude order 25 at and above the larger cutoff."""
    for d in (1,2,3):
        require(potential_bound(24,d,1+3*d)>d*d, "small degrees at 25")
    require(loss33(24,4)>16, "degree four at 25")
    tiny = list(integer_factors(10,3,13))
    require(len(tiny)==3 and not any(shifted_root_test(p,33,10) for p in tiny),
            "trace three degree ten")
    require(cost33(8,1)>=5, "trace one degree eight")
    for h in (7,8):
        polys = list(integer_factors(h,2,8))
        require([p for p in polys if shifted_root_test(p,33,10)]==[F7+(0,)*(h-7)],
                "order 25 orbit-constant quotient")
    counts = Counter()
    hits = []
    for parts in partitions(25):
        if len(parts)<2:
            continue
        counts["partitions"] += 1
        dim = dimensions(parts)
        require(sum(dim.values())==24, "order 25 dimensions")
        hi = [(10*h-1)//33 for h in dim.values()]
        if sum(hi)<5:
            continue
        for v in product(*(range(-2,x+1) for x in hi)):
            d = sum(v)
            if d<5:
                continue
            counts["trace vectors"] += 1
            require(d<=7 and all(1<=h-3*a<=8 for h,a in zip(dim.values(),v)),
                    "order 25 deficit")
            budget = d*d-sum(cost33(h,a) for h,a in zip(dim.values(),v))
            if budget<0:
                continue
            tr = dict(zip(dim,v))
            if 2 in dim and all(j==2 or j%2 for j in parts) and 2*tr[2]>budget:
                continue
            if prime_filter(parts,tr):
                hits.append((parts,d,v,budget))
    require(hits==[
        ((2,2,2,3,4,4,4,4),6,(2,2,0,2),0),
        ((2,2)+(3,)*7,5,(1,0,4),0),
        ((2,2)+(3,)*7,6,(2,0,4),4),
        ((3,)*7+(4,),6,(2,0,4,0),4),
        ((3,11,11),5,(0,0,5),2),
        ((5,)*5,5,(-1,6),0),
        ((5,)*5,5,(0,5),2),
        ((5,)*5,6,(0,6),8),
        ((5,)*5,6,(1,5),6),
        ((5,)*5,7,(1,6),14)],"order 25 orbit sieve")
    for p,d,v,budget in hits:
        if p==(5,)*5:
            require(d*d-cost33(4,v[0])<=42, "fifth-root cost")
    require(5*33**2>(200-5*33)**2, "five-orbit trace bound")
    require(2*(45*330**2+2000)<100*330**2, "fifth-root real square sum")
    require(10*80*22<330**2, "sine energy contradiction")
    print("Order 25",dict(counts),len(hits),"rows before final exclusions")


def main():
    certify_witness()
    verify_potential()
    verify_factor_bounds()
    partition_check()
    order24()
    classification()
    other_witness()
    check_cutoffs()
    residue_tests()
    order25()
    # This is the yes/no answer to part (b), existence at standard parameters.
    # The order 24 minimum has the two extra restrictions stated in the README.
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
