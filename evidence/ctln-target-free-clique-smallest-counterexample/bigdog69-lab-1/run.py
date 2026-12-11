"""Robustness of the nine-neuron CTLN from jaykobdetar, PR #54.

Run with python3 -I run.py. All arithmetic is exact. No external packages.
The final JSON answers the existence question in part (b).
"""
import json
from functools import lru_cache
from itertools import combinations
from math import comb
from fractions import Fraction as F

# Missing inputs by target, bit j means source j. Vertex numbers start at 0.
# https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54/files
ROWS = (160, 24, 290, 128, 320, 130, 10, 272, 10)
SIZE = len(ROWS)
ONE = {(0, 0): 1}


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)

# Polynomials in u = 4*epsilon - 1 and v = 2*delta - 1.
# A = 4*(I - W) has diagonal 4 and off-diagonal 3-u or 6+2*v.
def entry(i, j):
    if i == j:
        return {(0, 0): 4}
    if (ROWS[i] >> j) & 1:
        return {(0, 0): 6, (0, 1): 2}
    return {(0, 0): 3, (1, 0): -1}


def accumulate(out, p, q, sign=1):
    for (i, j), x in p.items():
        for (k, h), y in q.items():
            e = (i + k, j + h)
            out[e] = out.get(e, 0) + sign*x*y


def determinant(matrix):
    # Repeated Laplace expansion along the first remaining row.
    n = len(matrix)
    @lru_cache(None)
    def minor(cols):
        if not cols:
            return ONE
        row = matrix[n-len(cols)]
        result = {}
        for h, col in enumerate(cols):
            if row[col]:
                accumulate(result, row[col], minor(cols[:h]+cols[h+1:]),
                           -1 if h % 2 else 1)
        return {e: x for e, x in result.items() if x}
    ans = minor(tuple(range(n)))
    minor.cache_clear()
    return ans


@lru_cache(None)
def basis(n, i, a, b):
    # Coefficients of a^i*b^(n-i)*(x-1)^i*(x+1)^(n-i).
    scale = a**i * b**(n-i)
    term = [0]*(n+1)
    for j in range(i+1):
        for k in range(n-i+1):
            term[j+k] += scale * (-1)**(i-j) * comb(i, j) * comb(n-i, k)
    return term


def signs(p, radius, expected=1):
    # Substitute u = r*(x-1)/(x+1), v = r*(y-1)/(y+1),
    # clear denominators, then test every coefficient strictly.
    if not p:
        return False
    d = max(i for i, _ in p)
    f = max(j for _, j in p)
    a, b = radius.numerator, radius.denominator
    mid = [[0]*(f+1) for _ in range(d+1)]
    for (i, j), z in p.items():
        for k, w in enumerate(basis(d, i, a, b)):
            mid[k][j] += z*w
    for row in mid:
        out = [0]*(f+1)
        for j, z in enumerate(row):
            for k, w in enumerate(basis(f, j, a, b)):
                out[k] += z*w
        if min(expected*t for t in out) <= 0:
            return False
    return True


def der(p, axis):
    if axis == 0:
        return {(i-1, j): z*i for (i, j), z in p.items() if i}
    return {(i, j-1): z*j for (i, j), z in p.items() if j}


def corner(p, radius):
    # Return a positive integer multiple of p(-radius,+radius).
    d = max(i+j for i,j in p)
    a, b = radius.numerator, radius.denominator
    return sum(z*(-1)**i * a**(i+j)*b**(d-i-j) for (i,j),z in p.items())


def check():
    require(any(ROWS) and all(0 <= m < 2**SIZE and not (m>>i & 1)
                              for i,m in enumerate(ROWS)), "graph")
    # A convenient slightly larger square for the global checks.
    cap = F(32,10000)
    e, delta = (1+cap)/4, (1-cap)/2
    require(0 < cap < 1 and e < delta/(1+delta), "legal parameters")
    coefs = [ONE] + [{} for _ in ROWS]
    count = replacements = 0
    fixed = []
    # The coefficient of s^(9-k) is the sum of order-k principal minors.
    for k in range(1, SIZE+1):
        for subset in combinations(range(SIZE), k):
            M = [[entry(i, j) for j in subset] for i in subset]
            D = determinant(M)
            accumulate(coefs[k], D, ONE)
            count += 1
            for j in range(-1,k):
                if j == -1:
                    P = D
                else:
                    old = [row[j] for row in M]
                    for row in M:
                        row[j] = ONE
                    P = determinant(M)
                    for row, original in zip(M, old):
                        row[j] = original
                    replacements += 1
                origin = P.get((0,0), 0)
                sign = 1 if k == SIZE or origin > 0 else -1
                require(signs(P, cap, sign), ("nondegeneracy", subset, j))
                if k == SIZE and j >= 0:
                    fixed.append(F(4*origin, D[0,0]))
    require(count == 511 and replacements == 2304, "coverage")
    print("Principal systems:", count, "Cramer determinants:", replacements)
    print("Fixed point at standard weights:", [str(x) for x in fixed])
    print("det(sI + A) at standard weights:", [p[0,0] for p in coefs])
    require(all(signs(c,cap) for c in coefs), "positive coefficients")
    # Hs[k] is the leading determinant of order k, with Hs[0] = 1.
    Hs = [ONE]
    for k in range(1,SIZE):
        H = [[coefs[2*j-i+1] if 0 <= 2*j-i+1 <= SIZE else {}
              for j in range(k)] for i in range(k)]
        D = determinant(H)
        Hs.append(D)
        if k < SIZE-1:
            require(signs(D, cap), ("Hurwitz", k))
        else:
            # Largest nontrivial Hurwitz determinant H_8.
            # H_9 equals H_8 times det(A), already checked positive.
            require(signs(der(D,0), cap, 1), "H8 increases with epsilon")
            require(signs(der(D,1), cap, -1), "H8 decreases with delta")
            require(corner(D, F(0))>0 and corner(D,cap)<0, "root exists")
    # Continuous, strictly decreasing H8(-r, r) has exactly one zero.
    scale = 10**20
    lo, hi = 0, int(cap*scale)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if corner(D,F(mid,scale)) > 0:
            lo = mid
        else:
            hi = mid
    lo, hi = F(lo,scale), F(hi,scale)
    require(signs(D,lo) and corner(D,hi)<0, "sharp bracket")
    # At the sharp corner the auxiliary polynomial in the Routh s^2
    # row is (H7/H6)*s^2 + c9. The actual Jacobian is -A/4.
    def enclose(P):
        lower = upper = F(0)
        for (i,j), z in P.items():
            w = z*(-1)**i
            left, right = w*lo**(i+j), w*hi**(i+j)
            lower += min(left, right)
            upper += max(left, right)
        require(lower > 0, "positive auxiliary coefficient")
        return lower, upper

    c, d = enclose(coefs[-1])
    a, b = enclose(Hs[6])
    g, h = enclose(Hs[7])
    freq_lo, freq_hi = F("0.47524217333085"), F("0.47524217333086")
    require(freq_lo**2 < c*a/(16*h) <= d*b/(16*g) < freq_hi**2,
            "angular frequency bracket")
    print("H8 increases in u and decreases in v on the whole 0.32% square.")
    print("First loss of stability is at u = -r, v = r.")
    print("0.47524217333085 < angular frequency < 0.47524217333086")
    print("Strict bounds for the sharp relative radius")
    print("Relative radius brackets", str(lo), str(hi))
    require(F("0.00314158665091304513") == lo and F("0.00314158665091304514") == hi, "radius endpoints")


# Exact search through Hamming distance three
def out_counts(g):
    return sorted(sum((row >> j) & 1 for row in g) for j in range(len(g)))


def flip(g, pairs):
    new = list(g)
    for source, target in pairs:
        new[target] ^= 1 << source
    return tuple(new)


def swap_twins(g):
    perm = (0,1,2,3,4,5,8,7,6)
    return tuple(sum(((g[i] >> j) & 1) << k for k,j in enumerate(perm))
                 for i in perm)


def stable_positive(g):
    n = len(g)
    A = [[3+(i==j)+3*((g[i]>>j)&1) for j in range(n)] for i in range(n)]
    M = [row + [1] for row in A]
    # Fraction-free elimination. Every leading principal minor is
    # congruent to 1 modulo 3, so no diagonal pivot is ever zero.
    old = 1
    for i in range(n-1):
        pivot = M[i][i]
        row = M[i]
        for j in range(i+1,n):
            nxt = M[j]
            mult = nxt[i]
            for k in range(i+1,n+1):
                nxt[k] = (nxt[k]*pivot - row[k]*mult)//old
        old = pivot
    det = M[-1][-2]
    if det <= 0:
        return False
    # Solve A z = det(A) * ones. Cramer's rule makes z integral.
    z = [0]*n
    for j in range(n-1,-1,-1):
        z[j] = (M[j][n]*det - sum(M[j][k]*z[k] for k in range(j+1,n)))//M[j][j]
        if z[j] <= 0:
            return False
    # Faddeev-LeVerrier recurrence on -A.
    B = [[int(i==j) for j in range(n)] for i in range(n)]
    c = [1]
    for k in range(1,n+1):
        cols = list(zip(*B))
        B = [[-sum(x*y for x,y in zip(row,col)) for col in cols] for row in A]
        c.append(-sum(B[j][j] for j in range(n))//k)
        if c[-1] <= 0:
            return False
        for j in range(n):
            B[j][j] += c[-1]
    require(c[n] == det, "determinant")
    # Positive first column in the Routh array.
    a, b = list(map(F,c[::2])), list(map(F,c[1::2]))
    for _ in range(n-1):
        a,b = b,[x - a[0]*y/b[0] for x,y in zip(a[1:],b[1:])] + [F(0)]
        if b[0] <= 0:
            return False
    return True

def wiring():
    g = ROWS
    edges = [(j,i) for i in range(len(g)) for j in range(len(g)) if i!=j]
    require(len(edges)==72 and stable_positive(g), "original")
    for n in range(1,4):
        survivors = []
        for count, flips in enumerate(combinations(edges,n), 1):
            new = flip(g, flips)
            if stable_positive(new):
                survivors.append(flips)
        expected = [((6,2),(8,2)),((6,7),(8,7))] if n==2 else []
        require(count==comb(72,n) and survivors==expected, "edge changes")
        print("Changed edges =", n, "| graphs =", count, "| survivors =", len(survivors))
        if n == 2:
            first, second = [flip(g, pairs) for pairs in survivors]
            require(out_counts(first) != out_counts(g), "distinct from original")
            require(swap_twins(first) == second, "isomorphism")
            require(g[6] == g[8] and g[6] & ((1<<6) | (1<<8)) == 0, "twins")
            for pairs in survivors:
                require((g[pairs[0][1]]>>6 & 1) == 0 and
                        (g[pairs[0][1]]>>8 & 1) == 1, "edge direction")
                print("    Remove", pairs[0], "and add", pairs[1], "(source, target)")
            print("    Survivors are isomorphic to each other via 6 <-> 8.")
            print("    Missing outgoing counts, original", out_counts(g))
            print("    Missing outgoing counts, survivors", out_counts(first))


# Seven-class graph of woud420, PR 121. Parameter region and ray tests.
from fractions import Fraction
from functools import lru_cache
from math import comb, floor, ceil
from itertools import product
import json


def requirement(condition, label):
    if not condition:
        raise ArithmeticError(label)


# Sparse polynomials in four variables. Each key is a tuple of four exponents.
ZERO = (0, 0, 0, 0)


def poly(x):
    return x if isinstance(x, P) else P({ZERO: x}) if x else P()


class P(dict):
    def __add__(self, rhs):
        out = P(self)
        for key, val in poly(rhs).items():
            out[key] = out.get(key, 0) + val
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return P({key: -val for key, val in self.items()})

    def __sub__(self, rhs):
        return self + (-rhs)

    def __mul__(self, rhs):
        out = P()
        rhs = poly(rhs)
        for (i,j,k,l), a in self.items():
            for (r,s,t,u), b in rhs.items():
                key = i+r, j+s, k+t, l+u
                out[key] = out.get(key, 0) + a*b
        return P({key: val for key, val in out.items() if val})

    __rmul__ = __mul__

    def __pow__(self, n):
        requirement(n >= 0, 'negative exponent')
        out = poly(1)
        for _ in range(n):
            out = out * self
        return out

    def at(self, *point):
        requirement(len(point) == 4, 'wrong evaluation dimension')
        out = 0
        for powers, coef in self.items():
            term = coef
            for x, d in zip(point, powers):
                term *= x**d
            out += term
        return out


def det(matrix):
    """Expand each subdeterminant along the first remaining row."""
    size = len(matrix)

    @lru_cache(None)
    def minor(cols):
        if not cols:
            return poly(1)
        row = matrix[size - len(cols)]
        return sum(((-1)**j * row[i] * minor(cols[:j] + cols[j+1:])
                    for j,i in enumerate(cols) if row[i]), poly(0))
    return minor(tuple(range(size)))


def positive(p, degree, label):
    """Homogeneous in u,v of given degree with other variables nonnegative."""
    requirement(all(i+j == degree for i,j,t,l in p), label+' homogeneity')
    requirement(all(a > 0 for a in p.values()), label+' coefficients')
    for key in ((degree,0,0,0), (0,degree,0,0)):
        requirement(p.get(key, 0) > 0, label+' endpoint')
    return len(p)


def ray_exceptions(missing, core):
    """Classify all singular principal blocks at c=3, a>1, any K>=76."""
    seen = {}
    # Include variables even for classes absent from the principal subset.
    # Their columns have zero weight, so they do not affect the present rows.
    for w in product(*(range(m+1) for m in core)):
        n = len(w)+1
        counts = (*w, 0)  # last column of the missing-arc matrix is zero
        G = [[Fraction(int(i == j)+3*counts[j]*int(j in missing[i]))
              for j in range(n)] + [Fraction(1)] for i in range(n)]
        for i in range(n):
            p = G[i][i]  # leading principal minors are 1 mod 3
            requirement(p != 0, 'ray pivot')
            G[i] = [x/p for x in G[i]]
            for j in range(n):
                if i != j and G[j][i]:
                    G[j] = [x-G[j][i]*y for x,y in zip(G[j],G[i])]
        v = tuple(row[-1] for row in G)
        requirement(all(v[i]+3*sum(counts[j]*v[j] for j in missing[i]) == 1
                    for i in range(n)), 'ray solution')
        intercept = sum(t*x for t,x in zip(w,v))
        slope = v[-1]
        requirement(slope != 0, 'clone slope')
        lo, hi = sorted(((-1-intercept)/slope, -intercept/slope))
        # The legal positive value a=-1/(intercept+m*slope) exceeds 1
        # exactly at integer clone counts in this open interval.
        for m in range(max(0, floor(lo)+1), ceil(hi)):
            a = -1/(intercept+m*slope)
            requirement(a > 1 and a not in seen, 'ray exception')
            seen[a] = (*w, m)
    expected = {Fraction(80,7*j): (1,1,1,3,1,0,20+j) for j in range(1,12)}
    requirement(seen == expected, 'ray classification')
    return [str(x) for x in sorted(seen)]


def verify():
    # Reuse the four variable slots in separate polynomial rings.
    V = [P({tuple(int(i == j) for j in range(4)): 1}) for i in range(4)]
    c, a, K, s = V
    sizes = [1, 1, 1, 3, 4, 1, K]
    missing = [{3,4}, {2}, {0}, {5}, {1,5}, {0,1}, {0}]
    I = range(7)
    L = [[sizes[j] if j in missing[i] else 0 for j in I] for i in I]

    # For the positivity check, use the homogeneous parametrization c=(2u+3v)/(u+v).
    # Scaling the matrix and RHS by u+v preserves the solution.
    u, v, t, ell = V
    C, B = 2*u+3*v, u+v
    requirement(all(row[6] == 0 for row in L), 'clone column')
    base = [[int(i == j)*B + C*L[i][j] for j in I] for i in I]
    cramer = []
    for col in [-1, *I]:
        mat = [[B if j == col else base[i][j] for j in I] for i in I]
        cramer.append(positive(det(mat), 7, 'Cramer '+str(col)))

    # In the (c,a,K,s) ring, s=z+1. Form det(zI+Q) directly from the graph.
    F = det([[int(i == j)*s + c*L[i][j] + a*sizes[j] for j in I] for i in I])
    # Remove s^2 and convert the remaining quintic to z. Substitute a=1+t,
    # K=76+ell, c=C/B and clear the denominators by multiplying by B^5.
    coeff = [poly(0) for _ in range(6)]  # ascending powers of z
    for (i,j,k,l), raw in F.items():
        requirement(2 <= l <= 7 and i <= 5, 'factor or degree')
        term = raw*C**i * B**(5-i) * (1+t)**j * (76+ell)**k
        for h in range(l-1):
            coeff[h] += comb(l-2,h) * term

    desc = coeff[::-1]
    requirement(desc[0] == B**5, 'leading coefficient')
    def entry(i,j):
        d = 2*j+1-i
        return desc[d] if 0 <= d <= 5 else poly(0)
    H = [det([[entry(i,j) for j in range(r)] for i in range(r)])
         for r in range(1,6)]
    counts = [positive(h, 5*r, 'Hurwitz '+str(r)) for r,h in enumerate(H,1)]
    requirement(H[4] == H[3]*coeff[0], 'last minor consistency')

    # The preceding family member K=75 fails at a legal pair, not just
    # at a boundary value. Here c=3, a=1001/1000, epsilon=1000/2001.
    bad = H[3].at(0, 1, Fraction(1,1000), -1)
    requirement(bad < 0, 'K=75 failure witness')
    return dict(cramer_term_counts=cramer, hurwitz_term_counts=counts,
                exceptional_a_at_c3=ray_exceptions(missing, sizes[:-1]),
                order_86_fourth_minor=str(bad), uniform_order_threshold=87)



if __name__ == '__main__':
    check()
    wiring()
    print('Family checks', json.dumps(verify(),sort_keys=True))
    # 1 = yes, a standard-parameter counterexample exists.
    print(json.dumps({'interval':['1','1']}))
