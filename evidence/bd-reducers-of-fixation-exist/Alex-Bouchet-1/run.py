"""Exact Bd certificate for a four-cycle and classification of weighted K_1,3.

Python 3.12 standard library. Every sign check uses integers or Fractions.
All univariate coefficient lists are in ascending order.
"""
from fractions import Fraction as F
from math import comb, lcm
from random import Random


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def det(rows):
    """Integer determinant by fraction-free elimination with row swaps."""
    a = [row[:] for row in rows]
    n = len(a)
    old = sign = 1
    for i in range(n-1):
        if not a[i][i]:
            k = next((j for j in range(i+1, n) if a[j][i]), None)
            if k is None:
                return 0
            a[i], a[k] = a[k], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i+1, n):
            u, v = a[j], a[i]
            for k in range(i+1, n):
                u[k], rem = divmod(pivot*u[k] - u[i]*v[k], old)
                require(not rem, "inexact Bareiss step")
        old = pivot
    return sign*a[-1][-1]


def solve(matrix, rhs):
    """Exact simultaneous solve. Successful elimination verifies invertibility."""
    n = len(matrix)
    a = [list(map(F, m+b)) for m, b in zip(matrix, rhs)]
    for i in range(n):
        k = next(j for j in range(i, n) if a[j][i])
        a[i], a[k] = a[k], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                a[j] = [v-a[j][i]*w for v, w in zip(a[j], a[i])]
    return [row[n:] for row in a]


def ev(p, x):
    v = 0
    for c in reversed(p):
        v = x*v+c
    return v


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            c[i+j] += u*v
    return c


def interp(values):
    """Newton interpolation on 0,1,...,n. Require integer coefficients."""
    out = [F(0)]*len(values)
    basis = [1]
    fact = 1
    for i in range(len(values)):
        for k, b in enumerate(basis):
            out[k] += F(b*values[0], fact)
        basis = mul(basis, [-i, 1])
        values = [b-a for a, b in zip(values, values[1:])]
        fact *= i+1
    require(all(v.denominator == 1 for v in out), "interpolation")
    return list(map(int, out))


def chain(arcs, r):
    # Rows 0..13 represent the nonempty proper mutant sets (bit masks 1..14).
    # Column 14 is -b. Empty has value 0 and full has value 1.
    m = [[0]*15 for _ in range(15)]
    for mask in range(1, 15):
        for i, j, rate in arcs:
            if ((mask >> i) ^ (mask >> j)) & 1:
                dest = mask ^ (1 << j)
                u = rate*r if (mask >> i) & 1 else rate
                m[mask-1][mask-1] += u
                if dest:
                    m[mask-1][dest-1] -= u
    for i in range(4):
        m[14][(1 << i)-1] = 1
    return det([row[:14] for row in m[:14]]), det(m)


def independent_solve(edges, r):
    """Separate check using all 16 states, including no-change probabilities."""
    states = [frozenset(j for j in range(4) if (k >> j) & 1) for k in range(16)]
    index = {v: i for i, v in enumerate(states)}
    a = [[int(i == j) for j in range(16)] for i in range(16)]
    b = [[int(i == 15)] for i in range(16)]
    for k, group in enumerate(states[1:-1], 1):
        total = r*len(group)+4-len(group)
        for parent in range(4):
            w = {j if i == parent else i: v for i, j, v in edges if parent in (i, j)}
            prob = (r if parent in group else 1)/total
            for j, v in w.items():
                dest = group | {j} if parent in group else group - {j}
                a[k][index[dest]] -= prob*F(v, sum(w.values()))
    sol = solve(a, b)
    return sum(sol[k][0] for k, group in enumerate(states) if len(group) == 1)/4


def cycle():
    edges = [(0,1,96), (2,3,5), (0,2,60), (1,3,60)]
    deg = [sum(w for a,b,w in edges if i in (a,b)) for i in range(4)]
    scale = lcm(*deg)
    arcs = [(i,j,w*scale//deg[i]) for a,b,w in edges for i,j in [(a,b),(b,a)]]
    p = [3042,8788,17229,16155,17229,8788,3042]
    h = [0,0,0,6084,17576,26953,17576,6084]
    k = mul([2,2], p)
    # D and B have degree at most 14. Cross products have degree at most 21.
    for r in range(1, 23):
        d, b = chain(arcs, r)
        require(d > 0 and b*ev(k,r) == 4*d*ev(h,r), "cycle identity")
    # r^3 K - (1+r+r^2+r^3) H = 1421 r^5 (r-1)^2 (r+1)
    gap = [a-b for a,b in zip([0]*3+k, mul([1]*4, h))]
    require(gap == [0]*5 + mul([1421,-2842,1421], [1,1]) + [0]*2, "gap identity")
    require(min(k) > 0, "positive denominator")
    # Cancel r+1. After removing r^5 (r-1)^2 the Bernstein vector is [1421].
    rng = Random(20261226)
    tests = set()
    while len(tests) < 20:
        v = F(rng.randrange(1, 1000), 1000)
        tests.update([v, 1/v])
    for r in sorted(tests):
        require(independent_solve(edges,r) == ev(h,r)/ev(k,r), "16-state solve")
    print("Cycle OK: 22-point polynomial identity, exact gap and 20 rational solves.")


# Weighted star. S=xy+xz+yz, T=xyz with x+y+z=1.
# A polynomial in S,T is a dict {(i,j): coefficient of S^i T^j}.
A = {(3,0):9, (2,1):3, (2,0):24, (1,2):7, (1,1):-68,
     (0,3):-3, (0,2):60, (0,1):-80}
DISC = {(2,0):1, (3,0):-4, (0,1):-4, (1,1):18, (0,2):-27}
L = {(2,0):1, (1,1):-1, (1,0):-10, (0,1):12, (0,0):2}


def at(p, s, t):
    return sum(c*s**i*t**j for (i,j), c in p.items())


def reconstruct_star():
    # The gap numerator is symmetric in x,y,z and has total degree <=14
    # in those variables and <=17 in r. Use a basis after setting e1 = 1.
    powers = [(i,j) for j in range(5) for i in range(8) if 2*i+3*j <= 14]
    points = [(a,b) for a in range(1,14) for b in range(1,a+1)]
    grid = Random(12).sample(points, len(powers))
    matrix, data = [], []
    for x,y in grid:
        z = 1-x-y  # polynomial evaluations outside the physical region are fine
        s, t = x*y+x*z+y*z, x*y*z
        matrix.append([s**i*t**j for i,j in powers])
        arcs = [(0,i,v) for i,v in enumerate([x,y,z],1)] + [(i,0,1) for i in range(1,4)]
        values = []
        for r in range(18):
            d, b = chain(arcs,r)
            values.append(4*r**3*d - (1+r+r*r+r**3)*b)
        data.append(interp(values))
    coeff = solve(matrix, data)
    require(all(v.denominator == 1 for row in coeff for v in row), "star coefficients")
    # Verify the full identity for H, coefficient by coefficient.
    # H = r^3(r-1)(3r+1) [8(3S-T+8)A + (r-1)Q].
    expected = {}
    for (i,j), c in A.items():
        for key, factor in [((i+1,j),24), ((i,j+1),-8), ((i,j),64)]:
            expected[key] = expected.get(key, 0) + factor*c
    require(set(expected) <= set(powers), "basis")
    q = [{} for _ in range(10)]
    for key, row in zip(powers, coeff):
        h = list(map(int, row))
        # Recover Q by triangular substitution and compare all 18 coefficients.
        const = expected.get(key,0)
        kernel = [0,0,0,-1,-2,3]
        times = mul(kernel, [-1,1])
        diff = h[:]
        for j,c in enumerate(kernel):
            diff[j] -= const*c
        for k in range(10):
            v = diff[k+3]
            if v:
                q[k][key] = v
            for j,c in enumerate(times):
                diff[j+k] -= v*c
        require(not any(diff), "star gap factorization")
    require(q[9] == {(i,j+1):16*c for (i,j),c in L.items()}, "leading term")
    require(all(i+j <= 4 for p in q for i,j in p), "degree bound")
    return q

def sylvester(p, q):
    """Fixed-degree resultant, padded even at vanishing leading coefficients."""
    m, n = len(p)-1, len(q)-1
    rows = [[0]*i+p[::-1]+[0]*(n-1-i) for i in range(n)]
    rows += [[0]*i+q[::-1]+[0]*(m-1-i) for i in range(m)]
    return det(rows)


def project(p):
    # Res_T(A,p). Every product has n coefficients from A and 3 from p.
    n = max(j for i,j in p)
    bound = 3*n+3*max(i for i,j in p)
    def specialize(poly, degree, s):
        values = [0]*(degree+1)
        for (i,j), c in poly.items():
            values[j] += c*s**i
        return values
    return interp([sylvester(specialize(A,3,s),specialize(p,n,s))
                   for s in range(bound+1)])


def one_sign(p, a, b):
    # Power coefficients of (1+u)^d p((a+b*u)/(1+u)), i.e. Bernstein
    # coefficients times positive binomial factors. Include both endpoints.
    d = len(p)-1
    v = [0]*(d+1)
    for i,c in enumerate(p):
        for j in range(i+1):
            for k in range(d-i+1):
                v[j+k] += c*comb(i,j)*a**(i-j)*b**j*comb(d-i,k)
    return min(v)>0 or max(v)<0


def anchor(s, checks):
    """Enclose the unique small T-root and evaluate signed polynomials there."""
    low, high = F(0), F(1,25)
    require(at(A,s,low)>0>at(A,s,high), "bracket")
    for _ in range(50):
        mid = (low+high)/2
        if at(A,s,mid)>0:
            low = mid
        else:
            high = mid
    for p, sign in checks:
        # S,T positive, so each monomial increases in T.
        lower = sum(min(sign*c*s**i*low**j,sign*c*s**i*high**j)
                    for (i,j),c in p.items())
        require(lower>0, "root interval sign")
    return low, high


def equal_leaves():
    # A(2x-3x^2,x^2-2x^3) = 8x^2(x^2-2) f(x).
    f = [-1,12,-28,19,-15,3]
    coeff = [0]*10
    for (i,j), c in A.items():
        term = [c]
        for _ in range(i):
            term = mul(term,[0,2,-3])
        for _ in range(j):
            term = mul(term,[0,0,1,-2])
        for k,v in enumerate(term):
            coeff[k] += v
    require(coeff == mul([0,0,-16,0,8],f), "repeated leaves")
    require(all(ev(f,u)!=0 for u in [F(1),F(-1),F(1,3),F(-1,3)]), "rational roots")
    require(ev(f,F(1,10))<0<ev(f,F(11,100)), "small root")


def star():
    q = reconstruct_star()
    # Test the two projection identities and the shape of the cut polynomials.
    g = [193,-1758,4060,-1211,81,3]
    f = [-3243,16065,-5754,-2274,748,-68,2]
    target = mul([0,0,-192],mul([28,12,1],g))
    res = project(DISC)
    require(res == target + [0]*(len(res)-len(target)), "discriminant resultant")
    # (12-S)^3 A(S,(10S-2-S^2)/(12-S)) = -8 f(S), degree <=6.
    for s in range(7):
        t = F(10*s-2-s*s,12-s)
        require((12-s)**3*at(A,s,t) == -8*ev(f,s), "threshold identity")
    third = F(1,3)
    df = [i*f[i] for i in range(1,len(f))]
    ddg = [i*(i-1)*g[i] for i in range(2,len(g))]
    for p in (df,ddg):
        require(p[0]>0 and one_sign(p,F(0),third), "monotonicity / convexity")
    for p, a, b in [(g,F(18,100),F(19,100)),(g,F(30,100),F(31,100)),
                    (f,F(22,100),F(23,100))]:
        require(ev(p,a)*ev(p,b)<0, "threshold bracket")
    anchor(F(18,100), [(DISC,-1)])
    anchor(F(31,100), [(DISC,-1)])
    low, high = anchor(F(1,5), [(DISC,1)]+[(p,1) for p in q[:9]])
    for p in q[:9]:
        require(one_sign(project(p),F(18,100),F(23,100)), "coefficient resultant")
    # A specific point with S=1/5. Its cubic for T is irreducible modulo 29.
    cubic = [-129,11685,-7675,375]
    require(all(-125*at(A,F(1,5),i)==ev(cubic,i) for i in range(4)), "cubic")
    require(cubic[3]%29 and all(ev(cubic,i)%29 for i in range(29)), "irreducibility")
    require(F(11120984,10**9)<low<high<F(11120985,10**9), "example product")
    # Uniformly for T in the root bracket, isolate the three leaf weights.
    for a,b in [(104,105),(141,142),(754,755)]:
        vals = [x**3-x*x+x/5-t for x in (F(a,1000),F(b,1000)) for t in (low,high)]
        require(all(u*v<0 for u in vals[:2] for v in vals[2:]), "weight interval")
    equal_leaves()
    print("Star OK: full determinant identity, feasibility, threshold, nine coefficient signs.")
    print("Examples OK: three distinct real weights and the repeated-weight case.")


if __name__ == "__main__":
    cycle()
    star()
    print('{"interval":["1","1"]}')
