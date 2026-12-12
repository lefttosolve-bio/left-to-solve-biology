# SPDX-License-Identifier: Apache-2.0
"""Exact four-site Bd certificate. All determinants use Python integers."""
from fractions import Fraction
from math import comb, lcm


def require(test):
    if not test:
        raise ArithmeticError("certificate failed")


def det(matrix):
    """Bareiss elimination, including singular interpolation nodes."""
    a = [row[:] for row in matrix]
    n = len(a)
    old = sign = 1
    for i in range(n - 1):
        if not a[i][i]:
            j = next((j for j in range(i+1, n) if a[j][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i+1, n):
            for k in range(i+1, n):
                val = pivot*a[j][k] - a[j][i]*a[i][k]
                a[j][k], rem = divmod(val, old)
                require(rem == 0)
        old = pivot
    return sign*a[-1][-1]


def swap(m):
    return ((m & 5) << 1) | ((m & 10) >> 1)


def determinants(w, r, quotient):
    """Return D and the sum of singleton Cramer numerators F."""
    def rep(m):
        return min(m, swap(m)) if quotient else m

    states = [m for m in range(1, 15) if rep(m) == m]
    n = len(states)
    require(n == (8 if quotient else 14))
    index = {s: i for i, s in enumerate(states)}
    mat = [[0]*(n+1) for _ in states]
    for i, m in enumerate(states):
        for u in range(4):
            for v in range(4):
                if ((m >> u) ^ (m >> v)) & 1:
                    rate = w[u][v] * (r if (m >> u) & 1 else 1)
                    target = rep(m ^ (1 << v))
                    mat[i][i] += rate
                    if target == 15:
                        mat[i][n] += rate
                    elif target != 0:
                        mat[i][index[target]] -= rate
    selector = [int(m.bit_count() == 1) for m in states]
    require(sum(selector) == (2 if quotient else 4))
    return det([row[:n] for row in mat]), -det(mat + [selector+[0]])


def graph(a, b, c, e):
    return [[0, a, c, e], [a, 0, e, c], [c, e, 0, b], [e, c, b, 0]]


def witness():
    # No symmetry reduction in the existence proof.
    weights = graph(16, 1, 4, 10)
    deg = list(map(sum, weights))
    scale = lcm(*deg)
    w = [[z*(scale//d) for z in row] for row, d in zip(weights, deg)]
    coeff = [6600, 21065, 38234, 41116, 38234, 21065, 6600]
    require(min(coeff) > 0)
    # Under u=r/(1+r), (1-u)^2*(44*r^2+5) has these
    # degree-two Bernstein coefficients.
    bernstein = (5, 0, 44)
    require(min(bernstein) >= 0 and bernstein[0] > 0)
    for r in range(1, 23):
        D, F = determinants(w, r, False)
        A = r**3*(6600*r**4 + 21065*r**3 + 31062*r**2 + 21195*r + 6535)
        B = (r+1)*sum(c*r**k for k, c in enumerate(coeff))
        require(D > 0 and F*B == 4*D*A)
        q = sum(comb(2, k)*c*r**k for k, c in enumerate(bernstein))
        require(r**3*B - (r+1)*(r*r+1)*A == 13*r**3*(r-1)**2*(r+1)*q)


def gap(x, y, t, r):
    w = [[0, 1-x, x*t, x*(1-t)],
         [1-x, 0, x*(1-t), x*t],
         [y*t, y*(1-t), 0, 1-y],
         [y*(1-t), y*t, 1-y, 0]]
    D, F = determinants(w, r, True)
    return 2*r**3*D - (r+1)*(r*r+1)*F


def slope(values):
    # Derivative at 1 from f(1),...,f(12), by Newton differences.
    ans = Fraction(0)
    for k in range(1, len(values)):
        values = [b-a for a, b in zip(values, values[1:])]
        ans += Fraction((-1)**(k-1)*values[0], k)
    return ans


def Q(s, d):
    return s**4 - 2*s**3 + (10*s+4)*d*d + 3*d**4


def identities():
    # Rectangular polynomial grid. Only the algebra is used outside
    # the physical range. There is no division by a determinant.
    for x in range(11):
        for y in range(11):
            s, d = x+y, x-y
            h = [[gap(x, y, t, r) for r in range(1, 13)] for t in range(9)]
            for t, row in enumerate(h):
                a = t*(1-t)
                require(row[0] == 0)
                require(slope(row) == 64*d*d*(4-s)*(d*d-s-2) *
                        (x*x+y*y-a*x*y-1))
            for j, r in enumerate(range(1, 13)):
                U = h[0][j]
                V, rem = divmod(U-h[2][j], 2)
                require(rem == 0)
                for t in range(9):
                    require(h[t][j] == U + t*(1-t)*V)
                z = r*r*(1-d*d) + x*x + y*y - 1
                require(x*y*U + (x*x+y*y-1)*V ==
                        r**3*(r-1)**2*(r+1)**2*d*d*(s-1)*z*Q(s, d))


def same_degrees():
    examples = [(67900, 15379, 1690, 80470, -1),
                (63220, 10699, 39130, 47710, 1)]
    for a, b, c, e, sign in examples:
        deg = list(map(sum, graph(a, b, c, e)))
        require(deg == [150060, 150060, 97539, 97539])
        x, y = Fraction(c+e, deg[0]), Fraction(c+e, deg[2])
        t = Fraction(c, c+e)
        require(x != y and x*x+y*y-t*(1-t)*x*y == 1)
        require(sign*Q(x+y, x-y) > 0)


if __name__ == "__main__":
    witness()
    identities()
    same_degrees()
    print('{"interval":["1","1"]}')
