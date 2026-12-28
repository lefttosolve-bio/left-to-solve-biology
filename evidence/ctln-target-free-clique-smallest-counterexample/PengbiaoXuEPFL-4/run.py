"""Uniform CTLN stability at standard parameters and square-root threshold growth.

All labels start at zero. A row lists columns containing a one.
Only standard-library exact integer and rational operations are used.
"""
from collections import Counter
from fractions import Fraction
from math import comb
import json

if not __debug__:
    raise SystemExit(1)


def polynomial(w):
    """Ascending coefficients of P_k or descending coefficients of H_k."""
    a, b = (1,), (1, 1)
    for v in w:
        a, b = b, tuple(x+v*y for x, y in zip(b+(0,), (0, 0)+a))
    return b


def dag(w, d):
    """w is the tuple (w_2,...,w_k). Return children, root, clone counts."""
    k, m = len(w)+1, sum(w)
    assert k >= 3 and all(type(v) is int and v > 0 for v in w)
    assert type(d) is int and d >= 2*m-1
    rows, clones = [], []

    def add(children, size=1):
        children = tuple(children)
        assert len(children) <= d
        assert all(0 <= v < len(rows) and count <= clones[v]
                   for v, count in Counter(children).items())
        rows.append(children)
        clones.append(size)
        return len(rows)-1

    pool = []
    cuts = split = auxiliary = 0
    for r in range(d):
        assert len(pool) == len(set(pool)) == r
        c = d-r
        prefix = [0]
        for t in w:
            prefix.append(prefix[-1]+t)

        def number(i):
            nonlocal split
            inside = prefix[i] < c < prefix[i+1]
            split += inside
            return w[i]-int(inside)

        # The previous round built only its final pool. G_(r,0) is new.
        g = [add(pool, number(0))]
        left = g[0]
        token = []
        previous = 0
        for j in (*range(1, k-1), k):
            # The last iteration can append two runs. G_(r,k-1) is unused.
            while len(token) < prefix[j-1]:
                i = prefix.index(len(token))
                token.extend([g[i]]*w[i])
            a = len(token)
            cuts += int(previous < c < a)
            if min(previous, c) < min(a, c):
                if c == 1:
                    assert token[0] == g[0] and rows[g[1]] == tuple(pool+[g[0]])
                    left = g[1]
                else:
                    left = add(pool+token[:c])
                    auxiliary += 1
            current = list(pool)
            if a > c:
                excess = m-c
                q = d-m-excess
                assert 0 <= q < d-m < r
                old = pool[q]
                assert len(rows[old]) == d-excess
                current[q] = add(rows[old]+tuple(token[c:]))
                auxiliary += 1
            current.append(left)
            assert len(current) == len(set(current)) == r+1
            if j < k:
                g.append(add(current, number(j)))
            previous = a
        pool = current

    root = add(pool, d)
    assert len(rows[root]) == d
    assert cuts == m-k+2 and split == m-k+1
    assert auxiliary == d*(k-2)+cuts-1
    assert sum(clones) == d*(m+k-1)
    return rows, root, clones


def binary(rows, root, clones, d):
    """Fill missing arcs to the root, then expand repeated targets."""
    start = []
    size = 0
    for s in clones:
        assert s >= 1
        start.append(size)
        size += s
    graph = []
    for v, row in enumerate(rows):
        arcs = Counter(row)
        if len(row) < d:
            arcs[root] = d-len(row)
        assert all(w != v and 0 < count <= clones[w] for w, count in arcs.items())
        out = tuple(sorted(start[w]+i for w, count in arcs.items() for i in range(count)))
        assert len(out) == len(set(out)) == d
        graph.extend([out]*clones[v])
    assert len(graph) == size
    assert all(i not in row and all(0 <= j < size for j in row)
               for i, row in enumerate(graph))
    return graph


def twin_extension(graph, n):
    """A derangement on the doubled graph and any extension by at least two."""
    b = len(graph)
    d = len(graph[0])
    s = n-2*b
    assert s == 0 or (s >= 2 and d % 2 == 0)
    mat = list(graph)+[tuple(x+b for x in row) for row in graph]
    if s:
        mat.extend([tuple(range(d//2))+tuple(range(b, b+d//2))]*s)
    perm = list(range(b, 2*b))+list(range(b))
    perm.extend(2*b+(i+1) % s for i in range(s))
    assert len(mat) == n and sorted(perm) == list(range(n))
    for i, row in enumerate(mat):
        assert len(row) == len(set(row)) == d and i not in row
        assert perm[i] != i and {perm[j] for j in row} == set(mat[perm[i]])
    return mat, tuple(perm)


def product(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return tuple(c)


def verify(rows, root, d, w):
    """Compare an independent count of first-return walks with (1-dz) P_k^d."""
    h = polynomial(w)
    p = (1,)
    for _ in range(d):
        p = product(p, h)
    determinant = product(p, (1, -d))
    assert determinant[1] == 0 and max(determinant[2:]) <= 0
    live = {root: 1}
    for step, coeff in enumerate(determinant[1:]):
        assert sum(live.values()) == p[step]
        arrivals = {}
        returns = 0
        for v, number in live.items():
            returns += (d-len(rows[v]))*number
            for t in rows[v]:
                arrivals[t] = arrivals.get(t, 0)+number
        assert returns == -coeff
        live = arrivals
    assert not live


def graph(w, d, check=True):
    children, root, clones = dag(w, d)
    if check:
        verify(children, root, d, w)
    return binary(children, root, clones, d)


def routh(h, p, q):
    """Exact Routh test of Re(root of H)>-q/p."""
    k = len(h)-1
    # (-1)^k p^k H(-(x+q)/p)
    a = [sum((-p)**i*h[i]*comb(k-i, j-i)*q**(j-i)
             for i in range(j+1)) for j in range(k+1)]
    width = k//2+1

    def row(values):
        return [Fraction(v) for v in values]+[Fraction(0)]*(width-len(values))

    u, v = row(a[::2]), row(a[1::2])
    first = [u[0], v[0]]
    for _ in range(k-1):
        u, v = v, [x-u[0]*y/v[0] for x, y in zip(u[1:], v[1:])]+[Fraction(0)]
        first.append(v[0])
    assert min(first) > 0
    return first


def walk_determinant(g, d):
    rows = list(map(tuple, g))
    assert all(len(set(r)) == len(r) == d and i not in r
               and all(type(x) is int and 0 <= x < len(rows) for x in r)
               for i, r in enumerate(rows))
    # Equal rows map every vector to their common-value subspace.
    classes = list(dict.fromkeys(rows))
    names = {r: i for i, r in enumerate(classes)}
    quotient = [Counter(names[rows[x]] for x in row) for row in classes]
    root, = [names[r] for r, n in Counter(rows).items() if n == d]
    assert root == len(classes)-1 and root not in quotient[root]
    assert all(t == root or t < i for i, row in enumerate(quotient) for t in row)
    # Count paths back to the root from every vertex by ascending index.
    back = []
    for i, row in enumerate(quotient):
        length = 1+max(1 if j == root else len(back[j]) for j in row)
        counts = [0]*length
        for j, w in row.items():
            vals = [1] if j == root else back[j]
            for t, a in enumerate(vals):
                counts[t+1] += w*a
        back.append(counts)
    return [1]+[-m for m in back[root][1:]]


def divide(p, h):
    assert h[0] == 1 and len(p) >= len(h)
    a = list(p)
    for i in range(len(p)-len(h)+1):
        for j in range(1, len(h)):
            a[i+j] -= a[i]*h[j]
    assert not any(a[len(p)-len(h)+1:])
    return a[:len(p)-len(h)+1]


def leading_minors(h, p, q):
    # Direct rational elimination on the Hurwitz matrix, without Routh recursion.
    k = len(h)-1
    c = [sum(h[j]*(-p)**j*comb(k-j, t-j)*q**(t-j) for j in range(t+1))
         for t in range(k+1)]
    a = [[Fraction(c[2*j-i+1] if 0 <= 2*j-i+1 <= k else 0)
          for j in range(k)] for i in range(k)]
    product = Fraction(1)
    out = []
    for i in range(k):
        assert a[i][i] > 0
        product *= a[i][i]
        assert product.denominator == 1
        out.append(int(product))
        for j in range(i+1, k):
            ratio = a[j][i]/a[i][i]
            for col in range(i, k):
                a[j][col] -= ratio*a[i][col]
    return out


def check_block(w, d):
    # Compute the characteristic polynomial twice. The second calculation
    # uses only the binary row lists, after identifying equal rows.
    g = graph(w, d)
    k = len(w)+1
    h = polynomial(w)
    assert len(g) == d*(k+sum(w)-1)
    assert h[0:3] == (1, 1, sum(w))
    f = walk_determinant(g, d)
    assert len(f) == k*d+2
    f = divide(f, [1, -d])
    for _ in range(d):
        f = divide(f, h)
    assert f == [1]
    return g, h


def verify_graph(g, h, d, copies, s, p, q, prime):
    # t=p/q. Multiplication of the Jacobian by scale is positive.
    # The full monic polynomial over Q is recovered by scaling coefficient
    # i by scale**(-i), with i starting at the leading coefficient.
    eps = Fraction(1, 1+s)
    t = Fraction(p, q)
    delta = eps*(t-1)
    assert 0 < eps < delta/(1+delta)
    assert prime in (3, 7, 13) and s % prime == p % prime == 0 and q % prime
    k = len(h)-1
    n = len(g)
    assert copies in (1, 2)
    if copies == 2:
        assert n % 2 == 0
        b = n//2
        assert all(tuple(j+b for j in row) == tuple(g[i+b]) for i, row in enumerate(g[:b]))
    # Full support. There are no off-support inequalities.
    x = 1/(eps*(1+t*d+n*s))
    assert x > 0 and d > 0
    for i, row in enumerate(g):
        assert len(set(row)) == len(row) == d and i not in row and min(row) >= 0 and max(row) < n
        # This is row i of (I-W)x, using unit drive.
        assert x*(1+(n-d-1)*(1-eps)+d*(1+delta)) == 1
    scale = q*(1+s)
    # Exact determinant for the scaled Jacobian. The uniform line gives
    # a single linear factor. Stability of a product is factorwise.
    zero_count = n-copies*(k*d+1)
    assert zero_count >= 0
    poly = [1, q+p*d+q*n*s]
    if copies == 2:
        poly = product(poly, [1, q+p*d])
    poly = product(poly, [comb(zero_count, i)*q**i for i in range(zero_count+1)])
    factor = [sum(h[j]*(-p)**j*comb(k-j, i-j)*q**(i-j) for j in range(i+1))
              for i in range(k+1)]
    # Routh first column and independent rational Hurwitz elimination.
    assert factor[0] == 1
    assert min(routh(h, p, q)) > 0
    assert min(leading_minors(h, p, q)) > 0
    for _ in range(copies*d):
        poly = product(poly, factor)
    assert len(poly) == n+1 and poly[0] == 1 and poly[1] == n*scale
    assert min(poly) > 0
    rational = [Fraction(a, scale**i) for i, a in enumerate(poly)]
    assert rational[0] == 1 and rational[1] == n
    print('n', n, 'd', d, 'eps', eps, 'delta', delta, 'ratio', s*delta,
          'x_i', x, 'full support, Hurwitz, globally nondegenerate mod', prime)
    return rational


def main():
    # The 49-neuron example certifies part (b).
    small, h = check_block((2, 1, 1), 7)
    assert h == (1, 1, 4, 2, 2) and len(small) == 49
    poly = verify_graph(small, h, 7, 1, 3, 3, 1, 3)
    assert len(poly) == 50
    pair, _ = twin_extension(small, 98)
    verify_graph(pair, h, 7, 2, 7, 7, 2, 7)

    # A finite, exact q = delta*(1-eps)/eps = 13/2.
    high, h = check_block((2,)+(1,)*8, 19)
    assert h == (1, 1, 10, 8, 35, 21, 50, 20, 25, 5, 2) and len(high) == 361
    verify_graph(high, h, 19, 1, 78, 91, 12, 13)
    twins, _ = twin_extension(high, 722)
    verify_graph(twins, h, 19, 2, 78, 91, 12, 13)

    # Finite cross-checks for the separate analytic all-orders argument.
    for k in (3, 4, 5, 6, 7, 8, 10, 12):
        w = (3,)+(2,)*(k-2)
        d = 4*k-2
        block, h = check_block(w, d)
        assert len(block) == (4*k-2)*(3*k-2)
        for extra in (0, 2, 3):
            twin_extension(block, 2*len(block)+extra)
        print('Path', k, 'degree', d, 'block size', len(block),
              'all symmetric orders from', 2*len(block)+2)
    print(json.dumps({'interval': ['1', '1']}))


if __name__ == '__main__':
    main()
