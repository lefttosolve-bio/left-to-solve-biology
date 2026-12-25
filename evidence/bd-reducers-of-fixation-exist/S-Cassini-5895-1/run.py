"""No connected unweighted graph on at most N0 = 11 vertices is a Birth-death reducer of fixation.

Prints {"interval": ["11", "11"]} on its last line. The mathematics, the coverage argument and the error analysis are in
README.md. Python 3.12 and NumPy only, one core. Every bound printed here is a rigorous consequence of the checks below.
"""
import json
import os
import sys
import time
from math import factorial, gcd, prod

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

TOP = 11
L = 2520                                       # lcm(1..10): L/degree is an integer
F = np.float32
POP = np.bitwise_count(np.arange(1 << TOP, dtype=np.uint16)).astype(np.int64)
ROWS = ((np.arange(1 << TOP)[:, None] >> np.arange(TOP)) & 1).astype(F)              # the bits of 0..2047
STAT = dict(children=0, survivors=0, irregular=0, regular=0, below=0, above=0, double=0, exact=0)
CLOCK = {}
BLOCK = 2048                                   # graphs treated together in sections 1 and 4; it influences only the speed
ein, total = np.einsum, np.add.reduce


def tick(name, t0):
    t = time.perf_counter()
    CLOCK[name] = CLOCK.get(name, 0.0) + t - t0
    return t


# ---------------------------------------------------------------- small orders: one representative per code
def normal_form(g):
    """Relabel each column of g (row masks, shape (n, M)) by hashed colour refinement and return its lower triangle.
    The code always describes an isomorphic graph, so merging equal codes is sound. Nothing relies on it being canonical."""
    n, m = g.shape
    bit = [((g >> j) & 1).astype(np.uint64) for j in range(n)]

    def refine(h, sel):
        for _ in range(3):
            f = h * np.uint64(0x9E3779B97F4A7C15)
            f ^= f >> np.uint64(29)
            f *= np.uint64(0xBF58476D1CE4E5B9)
            f ^= f >> np.uint64(32)
            h = h * np.uint64(0x100000001B3) + sum(bit[j][:, sel] * f[j] for j in range(n))
        return h

    h = refine(sum(bit) + np.uint64(1), slice(None))
    todo = np.arange(m)
    for _ in range(n):
        s = np.sort(h[:, todo], axis=0)
        tied = s[1:] == s[:-1]
        bad = tied.any(axis=0)
        if not bad.any():
            break
        todo, s, tied = todo[bad], s[:, bad], tied[:, bad]
        value = s[tied.argmax(axis=0), np.arange(len(todo))]
        v = (h[:, todo] == value).argmax(axis=0)
        h[v, todo] += np.uint64(0x5851F42D4C957F2D)
        h[:, todo] = refine(h[:, todo], todo)
    p = np.argsort(h, axis=0, kind="stable")
    q = np.take_along_axis(g, p, axis=0)
    code = np.zeros(m, np.uint64)
    for i in range(n):
        for j in range(i):
            code = (code << np.uint64(1)) | ((q[i] >> p[j].astype(np.uint16)) & 1).astype(np.uint64)
    return code


def unpack(n, code):
    g = np.zeros((n, len(code)), np.uint16)
    b = n * (n - 1) // 2
    for i in range(n):
        for j in range(i):
            b -= 1
            e = ((code >> np.uint64(b)) & np.uint64(1)).astype(np.uint16)
            g[i] |= e << j
            g[j] |= e << i
    return g


def allowed(g):
    """Yield (S, columns): the new vertex may be joined to S when it then has minimum degree."""
    n = len(g)
    d = POP[g]
    low = d.min(axis=0)
    must = ((d == low) * (1 << np.arange(n))[:, None]).sum(axis=0)
    for S in range(1 << n):
        k = int(POP[S])
        ix = np.flatnonzero((low >= k) | ((low == k - 1) & ((must & ~S) == 0)))
        if len(ix):
            yield S, ix


def next_order(g):
    n = len(g)
    out = []
    for S, ix in allowed(g):
        x = ((S >> np.arange(n)) & 1).astype(np.uint16)
        h = np.vstack([g[:, ix] | (x[:, None] << n), np.full((1, len(ix)), S, np.uint16)])
        out.append(np.unique(normal_form(h)))
    return unpack(n + 1, np.unique(np.concatenate(out)))


def class_count(n):
    """Number of graphs on n unlabelled vertices (Burnside)."""
    def parts(m, lo=1):
        if m == 0:
            yield ()
        for i in range(lo, m + 1):
            for rest in parts(m - i, i):
                yield (i,) + rest
    total = 0
    for p in parts(n):
        size = factorial(n) // prod(k ** p.count(k) * factorial(p.count(k)) for k in set(p))
        orbits = sum(k // 2 for k in p) + sum(gcd(p[i], p[j]) for i in range(len(p)) for j in range(i))
        total += size << orbits
    return total // factorial(n)


# ---------------------------------------------------------------- copies of a graph that need not be tested
def misses_twin(g):
    """Which columns have a last vertex v that is joined to some j but not to a smaller twin i < j of j. (i and j are twins if they
    have the same neighbours apart from each other and v.) Joining v to i instead of j gives an isomorphic graph."""
    n = len(g) - 1
    v = np.uint16(1 << n)
    bad = np.zeros(g.shape[1], bool)
    for x in (g[:n], g[:n] | np.uint16(1) << np.arange(n, dtype=np.uint16)[:, None]):      # twins that are not adjacent, or are
        for j in range(1, n):
            bad |= (x[j] - x[:j] == v).any(axis=0)
    return bad


def mix(x):
    """A hash of 32-bit integers with values below 2^20. All integer arithmetic is modulo 2^32."""
    x = x * np.uint32(0x9E3779B1)
    x ^= x >> np.uint32(15)
    x *= np.uint32(0x85EBCA77)
    return x >> np.uint32(12)


def last_is_least(g):
    """Which columns have a last vertex of least degree whose key is least among the vertices of that degree. Keys do not depend on
    the labelling, so every graph passes for at least one choice of its last vertex; equal keys only add repetitions."""
    n, N = g.shape
    good = np.empty(N, bool)
    A = np.empty((n, n, BLOCK), F)
    for h in range(0, N, BLOCK):
        c = g[:, h:h + BLOCK]
        a = A[:, :, :c.shape[1]]
        for i in range(n):
            np.copyto(a[i], ROWS.take(c[i], axis=0)[:, :n].T)                     # adjacency matrices
        d = np.bitwise_count(c)
        x = d.astype(np.uint32)
        for _ in range(2):                    # add up at most 10 integers below 2^20: exact in single precision
            x = x * np.uint32(0xC2B2AE3D) + ein("ijm,jm->im", a, mix(x).astype(F)).astype(np.uint32)
        good[h:h + BLOCK] = ((d[:-1] > d[-1]) | ((d[:-1] == d[-1]) & (x[:-1] >= x[-1]))).all(axis=0)
    return good


def connected(g):
    n = len(g)
    seen, old = g[0] | np.uint16(1), 0
    while np.any(seen != old):
        old = seen
        for i in range(n):
            seen = seen | g[i] * (seen >> np.uint16(i) & np.uint16(1))
    return seen == (1 << n) - 1


# ---------------------------------------------------------------- the coefficient of r^-2 at large fitness
GAMMA = 5e-6
mul, add, sub, div = np.multiply, np.add, np.subtract, np.divide


def product(a, b, out):
    """out[j] = sum over h of a[h] b[h, j], for every parent."""
    np.einsum("hm,hjm->jm", a, b, out=out)


def replay(ops):
    for f, a, b, out in ops:
        f(a, b, out)


class LargeFitness:
    """README section 3 for M parents on q vertices at a time. i, j, l: vertices of the parent, m: parent (last index)."""

    def __init__(self, q, M):
        new = lambda *s: np.empty(s + (M,), F)
        self.q, self.M, self.tapes = q, M, {}
        self.mask = np.empty((1 << q, M), bool)
        self.d, self.a0, self.a1, self.dl, self.d2, self.b2, self.c2, self.da = (new(q) for _ in range(8))
        self.A, self.w, self.p, self.pp, self.Y, self.N, self.V0, self.t, self.z, self.X0, self.X1, self.R, self.V = (
            new(q, q) for _ in range(13))
        self.y, self.y2, self.e, self.lin, self.v0, self.T0 = (new(q) for _ in range(6))
        self.r0, self.thr = new(), new()
        # work arrays
        self.x_, self.y_, self.u_, self.v_ = (new(q) for _ in range(4))
        self.acc, self.u, self.xx, self.T = new(q), new(q), new(q), new(q, q)
        self.Tp, self.Vp, self.TL, self.VL, self.QL, self.base = new(q, q), new(q, q), new(q, q), new(q, q), new(q, q), new(q)
        self.rows, self.tail = self.list_forms()

    def list_forms(self):
        q, x, y, u, v = self.q, self.x_, self.y_, self.u_, self.v_
        d, a0, a1, dl, d2, b2, c2, da = self.d, self.a0, self.a1, self.dl, self.d2, self.b2, self.c2, self.da
        A, w, p, pp, Y, N, V0, X0, X1 = self.A, self.w, self.p, self.pp, self.Y, self.N, self.V0, self.X0, self.X1
        ops = []
        do = lambda *s: ops.append(s)
        for i in range(q):
            do(mul, d, d2[i], x); do(sub, x, d[i], x); do(np.maximum, x, 1, x)     # D(a, b) = 2 a b - a - b, a = d[i], b = d[j]
            do(add, x, d2, u); do(add, x, d2[i], y); do(add, u, d2[i], v); do(add, v, 2, v)   # D(a+1, b), D(a, b+1), D(a+1, b+1)
            do(add, d, d[i], w[i]); do(div, w[i], x, w[i]); do(mul, w[i], A[i], w[i])         # weight(a, b)
            do(mul, x, u, x); do(div, b2, x, p[i]); do(mul, p[i], A[i], p[i])                 # weight(a+1, b) - weight(a, b)
            do(mul, y, v, y); do(div, c2, y, pp[i]); do(mul, pp[i], A[i], pp[i])              # weight(a+1, b+1) - weight(a, b+1)
            do(mul, A[i], dl, self.t[i])
            do(sub, pp[i], p[i], self.z[i]); do(add, self.z[i], self.z[i], self.z[i])
        for i in range(q):
            do(product, w[i], A, Y[i]); do(sub, Y[i], A[i], Y[i])
            do(mul, p[i], a0, u)
            do(product, u, A, N[i])
            do(mul, da, Y[i], X1[i]); do(sub, X1[i], u, X1[i])
            do(product, p[i], A, V0[i]); do(mul, V0[i], da, V0[i])
            do(mul, p[:, i], a0[i], u); do(add, V0[i], u, V0[i])
            do(mul, pp[:, i], a1[i], u); do(sub, V0[i], u, V0[i])
        tail = []
        do = lambda *s: tail.append(s)
        for i in range(q - 1):
            j = slice(i + 1, q); r, s = X0[i, j], u[j]
            do(product, A[i], Y[:, j], r); do(mul, r, da[i], r); do(sub, r, N[i, j], r); do(mul, r, dl[j], r)
            do(mul, N[j, i], dl[i], s); do(sub, r, s, r)
            do(add, X1[i, j], X1[j, i], X1[i, j])
        return ops, tail

    def forms(self, g, k0):
        """Everything that does not depend on k = |S|, for parents with row masks g (q, M) and minimum degree k0 >= 1."""
        q, self.k0 = self.q, k0
        self.d[...] = np.bitwise_count(g)
        d, a0, a1, dl, da, A, w, p, Y, N = self.d, self.a0, self.a1, self.dl, self.da, self.A, self.w, self.p, self.Y, self.N
        div(1, d, a0); div(1, d + 1, a1); div(-1, d * (d + 1), dl); mul(dl, 2, da)
        sub(2 * d, 1, self.d2); mul(d * d, -2, self.b2); mul((d + 1) * (d + 1), -2, self.c2)
        for i in range(q):
            np.copyto(A[i], ROWS.take(g[i], axis=0)[:, :q].T)
        replay(self.rows)
        b = self.b = np.einsum("ijm,jm->im", A, a0)
        s0, s1 = w.sum(axis=1), p.sum(axis=1)
        wb, pb = np.einsum("ijm,jm->im", w, b), np.einsum("ijm,jm->im", p, b)
        # upper bound for the sum of the absolute values of all monomials: m0 + m1 / k + m2 / k^2 + (terms with y)
        c = 1 + 1 / (self.k0 + 1)
        f = 3 * wb - 10 * pb
        self.m = (c * c * np.einsum("im,im->m", b, f + b), c * (f.sum(axis=0) + np.einsum("im,im->m", b, 3 * s0 - 10 * s1 + 2)),
                  (3 * s0 - 10 * s1).sum(axis=0) + q, c * b.max(axis=0))
        wb -= b
        as0 = a0 * s0
        wb2 = 2 * wb - as0
        self.r0[...] = np.einsum("im,im->m", b, wb - as0)
        dg = np.arange(q)
        self.l0 = dl * (dl * np.einsum("ihm,him->im", A, Y) + np.einsum("ijm,im->jm", A, wb2) - N[dg, dg]) - np.einsum("ijm,jm->im", p, a0 * b)
        self.l1 = da * Y[dg, dg] + wb2
        self.v00 = 2 * pb - a1 * s1 - dl * s0 + self.V0[dg, dg]
        replay(self.tail)

    def with_k(self, k):
        """The arrays for sets S of size k."""
        q, d, a1 = self.q, self.d, self.a1
        kap = 1 / k
        div(d + (1 + k), d * (2 * k - 1) + (k - 1), self.y)     # weight of an edge from a vertex of S to the new vertex
        mul(self.y, 2, self.y2)
        add(a1, kap * self.y, self.e)
        if k > 1:
            if k not in self.tapes:
                ops = self.tapes[k] = []
                do = lambda *s: ops.append(s)
                kap2, u = F(2 * kap), self.u_
                for i in range(q - 1):
                    j = slice(i + 1, q); r, s = self.R[i, j], u[j]
                    do(mul, self.w[i, j], kap2, r); do(add, r, self.X1[i, j], r); do(mul, r, F(kap), r); do(add, r, self.X0[i, j], r)
                    do(mul, a1[i], self.e[j], s); do(sub, r, s, r); do(mul, self.e[i], a1[j], s); do(sub, r, s, r)
                for i in range(q):
                    v = self.V[i]
                    do(mul, self.p[i], kap2, v); do(add, v, self.V0[i], v); do(mul, a1, self.y2[i], u); do(add, v, u, v)
            replay(self.tapes[k])
        self.lin[...] = self.l0 + kap * self.l1 - kap * kap - a1 * self.e
        self.v0[...] = self.v00 + self.y * a1
        self.T0[...] = self.b + kap
        m0, m1, m2, bmax = self.m
        k0 = self.k0
        s, ym = k / (k0 + 1), (k0 + 1 + k) / (k0 * (2 * k - 1) + (k - 1))      # bounds for sum of a1 over S and for y
        big = m0 + kap * (m1 + kap * m2) + k * ym * (bmax + kap) * (2 * s + 1 / (k0 + 1)) + s * (s + ym)
        self.thr[...] = -GAMMA * big

    def list_walk(self, k, forced):
        """Operations that write, for every set S of size k containing the last `forced` vertices, a row of self.mask that is
        True where c2 is proved negative (for a parent with a component K2 it proves nothing; see the README); and the sets."""
        q, t, z, R, V, mask = self.q, self.t, self.z, self.R, self.V, self.mask
        ops, sets = [], []
        do = lambda *s: ops.append(s)

        def leaf(pre, lo, hi, Tp, Vp, TL, VL, QL, base):
            n, row = hi - lo, len(sets)
            acc, u, x, tn = self.acc[:n], self.u[:n], self.xx[:n], TL[lo:hi]
            do(mul, tn, VL[lo:hi], acc); do(add, acc, QL[lo:hi], acc); do(add, acc, base, acc)
            for c, i in enumerate(pre):
                do(mul, z[i, lo:hi], tn, u); do(add, u, V[i, lo:hi], u); do(add, u, Vp[c], u)
                for e in range(c):
                    do(mul, self.T[e, :n], z[i, pre[e]], x); do(add, u, x, u)
                T = self.T[c, :n]
                do(add, t[i, lo:hi], Tp[c], T); do(mul, u, T, u); do(add, acc, u, acc)
            do(np.less, acc, self.thr, mask[row:row + n])
            s = sum(1 << i for i in pre)
            sets.extend(s | 1 << j for j in range(lo, hi))

        def step(then, pre, j, lo, hi, Tp, Vp, TL, VL, QL, base):
            """Add vertex j to pre; then(...) takes the other vertices from lo..hi-1."""
            m = len(pre)
            T2, V2, TL2, VL2, QL2, b2 = self.Tp[m], self.Vp[m], self.TL[m], self.VL[m], self.QL[m], self.base[m]
            for c, i in enumerate(pre):
                do(add, Tp[c], t[i, j], T2[c]); do(add, Vp[c], V[i, j], V2[c])
            do(add, TL[lo:hi], t[lo:hi, j], TL2[lo:hi]); do(add, VL[lo:hi], V[lo:hi, j], VL2[lo:hi])
            do(add, QL[lo:hi], R[j, lo:hi] if lo > j else R[lo:hi, j], QL2[lo:hi])
            do(add, base, QL[j], b2)
            chosen = lambda new, old: [new[c] for c in range(m)] + [old[j]]
            then(pre + [j], lo, hi, chosen(T2, TL), chosen(V2, VL), TL2, VL2, QL2, b2)

        def node(pre, lo, hi, *a):
            m = len(pre)
            if m == k - 1:
                leaf(pre, lo, hi, *a)
            else:
                for j in range(lo, hi - (k - 1 - m)):
                    step(node, pre, j, j + 1, hi, *a)

        a = ([], [], self.T0, self.v0, self.lin, self.r0)
        if forced == 0:
            node([], 0, q, *a)
        elif k == 1:
            leaf([], q - 1, q, *a)
        elif forced == 1:
            step(node, [], q - 1, 0, q - 1, *a)
        elif k == 2:                                            # exactly the last two vertices
            step(leaf, [], q - 1, q - 2, q - 1, *a)
        else:
            step(lambda pre, lo, hi, *b: step(node, pre, q - 2, 0, q - 2, *b), [], q - 1, 0, q - 1, *a)
        return ops, np.array(sets, np.uint16)

    def walk(self, k, forced):
        """(sets, mask): the sets of size k and where they are excluded."""
        if (k, forced) not in self.tapes:
            self.tapes[k, forced] = self.list_walk(k, forced)
        ops, sets = self.tapes[k, forced]
        self.with_k(k)
        replay(ops)
        return sets, self.mask[:len(sets)]


# ---------------------------------------------------------------- the derivative at neutrality
SPACE, PAIRS = {}, {}
# The iterations for x and phi start with c0 A_ij + c1 A_ij (d_i + d_j) + c2 Q_ij. The rows are c0, c1, c2, each in the form
# (constant, factor of sum a_i T_i). Any numbers here would give a correct, perhaps slower program.
START = np.array([[[-0.7548, -1.4322], [-0.0829, 0.1471], [0.2665, -0.6641]],                       # x
                  [[1.7645, -0.0915], [-0.0224, -0.0586], [0.1604, -0.0331]]])                      # phi


def workspace(ty, name, *shape):
    """A reused uninitialised work array."""
    size = prod(shape)
    if (ty, name) not in SPACE or len(SPACE[ty, name]) < size:
        SPACE[ty, name] = np.empty(size, ty)
    return SPACE[ty, name][:size].reshape(shape)


def pairs(n):
    """The pairs i < j, row by row; for all i, j the number of the pair {i, j} (one more number if i = j); the first pair of each i."""
    if n not in PAIRS:
        i, j = np.triu_indices(n, 1)
        number = np.full((n, n), len(i))
        number[i, j] = number[j, i] = np.arange(len(i))
        PAIRS[n] = i, j, number.ravel(), np.searchsorted(i, np.arange(n))
    return PAIRS[n]


def eliminate(H, V):
    """Symmetric elimination without pivoting, for every graph: row i of H becomes p_i times row i of V, where V is upper
    triangular with unit diagonal, and H was V^T diag(p) V."""
    for i in range(len(H)):
        row = H[i, i:]
        if i:
            row -= ein("lm,ljm->jm", V[:i, i], H[:i, i:])
        np.divide(row, row[0], out=V[i, i:])


def neutral(g, ty, steps):
    """Certified sign of Phi_G'(1) - Phi_0'(1) for the connected irregular graphs in the columns of g; 0 where the bound does not
    decide. Functions of two vertices are symmetric and stored on the pairs i < j."""
    n, M = g.shape
    I, J, number, first = pairs(n)
    P, diag, unit = len(I), np.arange(n), np.finfo(ty).eps / 2
    w = lambda name, *shape: workspace(ty, name, *shape)
    s1, s2, t1, t2 = w("s1", P, M), w("s2", P, M), w("t1", 2, P, M), w("t2", 2, P, M)

    def plus(u, out, other):                   # u_i + u_j for vertex functions u[..., vertex, graph]
        u.take(I, -2, out, "clip")
        out += u.take(J, -2, other, "clip")
        return out

    def square(f, name):                       # n x n matrix from pairs; row P of f gives the diagonal
        return f.take(number, 0, w(name, n * n, M), "clip").reshape(n, n, M)

    def half(X, Y, out):                       # the entries i < j of the matrix product X Y
        for i in range(n - 1):
            ein("hm,hjm->jm", X[i], Y[:, i + 1:], out=out[first[i]:first[i] + n - 1 - i])
        return out

    def row_sums():                            # sum over j of a_j r_ij and of a_j s_ij
        return np.stack([ein("jm,ijm->im", a, square(f, "f")) for f in rs])

    # exact integers: adjacency matrix A (on pairs: E), degrees d, k = L a, t = L T, and on pairs S = L (T_i + T_j), e = d_i + d_j
    E1 = w("E", P + 1, M)
    E = E1[:P]
    E[:] = g.take(I, 0) >> J[:, None].astype(np.uint16) & 1
    E1[P] = 0
    A = square(E1, "A")
    d = np.bitwise_count(g).astype(ty, order="C")
    k = L / d
    t = ein("ijm,jm->im", A, k)
    S, e = plus(t, w("S", P, M), s1), plus(d, w("e", P, M), s1)
    # exact integers: LQ = L A a A and C = A A from one product, F1 = -L D(A), F2 = -L D(A_ij (d_i + d_j))
    B = np.multiply(A, k + 32768, out=w("B", n, n, M))
    Q1 = w("Q", P + 1, M)
    Q = half(B, A, Q1[:P])                     # LQ + 32768 C
    C = np.multiply(Q, 1 / 32768, out=w("C", P, M))
    np.floor(C, out=C)
    Q -= np.multiply(C, 32768, out=s1)
    R = np.subtract(Q, np.multiply(E, S, out=s1), out=w("R", P, M))
    F2 = np.multiply(C, 2 * L, out=C)
    F2 += np.multiply(e, R, out=s1)
    F1 = np.add(R, Q, out=R)
    # rounded from here on; F3 = -L D(Q)
    over = ty(1 / L)
    a, T = k * over, t * over
    U, aT = total(a), ein("im,im->m", a, T)
    W = np.multiply(a.take(I, 0, s1, "clip"), a.take(J, 0, s2, "clip"), out=w("W", P, M))
    np.multiply(A, a, out=B)
    Q1[P] = 0
    Qf = square(Q1, "f")
    Qf[diag, diag] = t
    F3 = half(B, Qf, w("F3", P, M))
    F3 *= 2
    F3 -= np.multiply(plus(a * t, s1, s2), E, out=s1)
    np.multiply(S, over, out=s1)
    F3 -= np.multiply(s1, Q, out=s1)
    Q *= over
    # At first x = X and phi = X' (not stored); X leaves out the functions u_i + u_j that are added to x below.
    # Always one = <1, phi>, r = 1 - D x and s = Psi - D phi, up to rounding.
    c = START[:, :, 0, None].astype(ty) + START[:, :, 1, None].astype(ty) * aT
    X = np.multiply(e, c[0, 1], out=w("X", P, M))
    X += c[0, 0]
    X *= E
    X += np.multiply(Q, c[0, 2], out=s1)
    one = (c[1, 0] * aT + c[1, 2] * ein("im,im,im->m", a, T, T - a)) / 2 + n * c[1, 1]
    rs = w("r", 2, P + 1, M)
    rs[:, P] = 0
    r = rs[:, :P]
    for q in (0, 1):
        np.multiply(F1, c[q, 0] * over, out=r[q])
        r[q] += np.multiply(F2, c[q, 1] * over, out=s1)
        r[q] += np.multiply(F3, c[q, 2] * over, out=s1)
    psi = d * (t - L) * over
    r[0] += 1
    r[1] += plus(psi, s1, s2)
    # factors of the matrix of D on the functions u_i + u_j, for the unknowns y = a u
    H1, V, y2 = w("H1", P + 1, M), w("V", n, n, M), w("y", 2, M)
    H1[P] = 0
    plus(a, H1[:P], s1)
    H1[:P] *= 2
    H1[:P] -= U
    H1[:P] *= E
    H = square(H1, "H")
    Td = T * d
    H[diag, diag] = U * Td
    eliminate(H, V)
    pivots = H[diag, diag]
    np.divide(L, S, out=S)
    usize = rsize = 0
    for step in range(steps + 1):
        if step:                               # x += z, phi += z' with z = r / (T_i + T_j), z' = s / (T_i + T_j)
            rsize = rsize + np.sqrt(ein("qpm,qpm,pm->qm", r, r, W))
            r *= S
            X += r[0]
            one += ein("pm,pm->m", r[1], W)
            for q in (0, 1):                   # r becomes r - D z = sum over h of A_ih a_h z_hj + A_jh a_h z_ih
                f = square(rs[q], "f")
                half(B, f, r[q])
                r[q] += half(f, B.swapaxes(0, 1), s1)
        # x += u_i + u_j, phi += u'_i + u'_j such that the row sums of the residuals vanish, up to rounding
        y = row_sums()
        for i in range(1, n):
            y[:, i] -= ein("lm,qlm->qm", V[:i, i], y[:, :i], out=y2)
        y /= pivots
        for i in range(n - 2, -1, -1):
            y[:, i] -= ein("jm,qjm->qm", V[i, i + 1:], y[:, i + 1:], out=y2)
        usize = usize + np.sqrt(ein("im,qim,qim->qm", d, y, y))
        one += ein("im,im->m", U - a, y[1])
        v = y * Td - np.stack([ein("ijm,jm->im", A, y[q]) for q in (0, 1)])                          # T_i u_i - sum of A_ih a_h u_h
        r -= v.take(I, 1, t1, "clip")
        r -= v.take(J, 1, t1, "clip")
        r -= np.multiply(plus(2 * y, t1, t2), E, out=t1)
    # certificate
    Wr = np.multiply(r, W, out=t1)
    norm = np.sqrt(np.stack([ein("pm,pm->m", r[q], Wr[q]) for q in (0, 1)]))
    est, inner = one + ein("pm,pm->m", X, Wr[1]), ein("pm,pm->m", r[0], Wr[1])
    Tmax, dmax, root = T.max(axis=0), d.max(axis=0), np.sqrt(2 * U)
    c = abs(c)
    csize = (c[:, 0] + 2 * dmax * c[:, 1] + Tmax * c[:, 2]) * np.sqrt(aT / 2)
    size = root * usize + csize + 5 * rsize                                                       # bounds the norms of x, phi
    right = np.stack((U, root * np.sqrt(ein("im,im,im->m", a, psi, psi))))                        # and of 1, |psi_i| + |psi_j|
    eps = unit * (root * (25 * Tmax + 5) * usize + 200 * Tmax * csize + 200 * rsize + 20 * norm + 8 * right)   # and of the errors of r, s
    y = row_sums()
    rho = np.sqrt(ein("qim,qim->qm", y, y))
    err = eps[1] * size[0] + rho[1] * usize[0] + 160 * unit * (U * size[1] + size[0] * norm[1])
    sign, product, tau = np.sign(est), norm[0] * norm[1], np.sqrt(norm[1] / norm[0])
    slack = ty(300 * unit) * product
    less = np.sqrt(np.maximum(2 * (product + sign * inner) - slack, 0)) - eps[0] * tau - eps[1] / tau
    eta = ty(0.71) * rho + np.sqrt(1 + U * dmax) * eps
    more = np.sqrt(2 * (product - sign * inner) + slack) + eta[0] * tau + eta[1] / tau
    value = abs(est) - ty(1.01) * err + ty(0.99) * np.maximum(less, 0) ** 2 / (16 * Tmax)
    need = ty(1.001) * more * more / (8 * value)
    np.subtract(W, np.multiply(W, E, out=s1), out=H1[:P])
    H = square(H1, "H")
    H[diag, diag] = a * (T - need - ty(300 * unit) * (1 + Tmax)) + a * a
    eliminate(H, V)
    ok = (need > 0) & (H[diag, diag] > 0).all(axis=0)              # value < 0: need < 0; value = 0: need = inf, pivots -inf; nan: False
    return np.where(ok, -sign, 0).astype(np.int64)


def exact_sign(g):
    """The same sign for one graph by fraction-free elimination over the integers."""
    n = len(g)
    adj = [[int(g[i]) >> j & 1 for j in range(n)] for i in range(n)]
    u = [L // sum(row) for row in adj]
    T = [sum(u[j] for j in range(n) if adj[i][j]) for i in range(n)]
    pairs = [(i, j) for i in range(n) for j in range(i)]
    pos = {frozenset(p): c for c, p in enumerate(pairs)}
    m = len(pairs)
    a = [[0] * (m + 1) for _ in range(m + 1)]
    for c, (i, j) in enumerate(pairs):
        a[c][c] += T[i] + T[j]
        for h in range(n):
            if adj[i][h] and h != j:
                a[c][pos[frozenset((h, j))]] -= u[h]
            if adj[j][h] and h != i:
                a[c][pos[frozenset((h, i))]] -= u[h]
        a[c][m] = 1
        a[m][c] = 4 * u[i] * u[j] * adj[i][j]
    a[m][m] = (n - 1) * sum(u)
    prev = 1
    for i in range(m):
        assert a[i][i] > 0                    # leading minors of a nonsingular M-matrix
        for r in range(i + 1, m + 1):
            for c in range(i + 1, m + 1):
                a[r][c] = (a[r][c] * a[i][i] - a[r][i] * a[i][c]) // prev
        prev = a[i][i]
    return -1 if a[m][m] > 0 else (1 if a[m][m] < 0 else 0)


# ---------------------------------------------------------------- all graphs of one order
SINGLE, DOUBLE = ((F, 0), (F, 1), (F, 3)), ((np.float64, 6), (np.float64, 24))                  # precision, number of iterations


def certify(g, passes):
    """Prove that the derivative difference is not 0 for as many columns of g as possible; return the others."""
    for ty, steps in passes:
        t0 = time.perf_counter()
        with np.errstate(all="ignore"):       # an inf or nan makes a comparison false, so the graph stays undecided
            sign = np.concatenate([np.zeros(0, np.int64)] + [neutral(g[:, h:h + BLOCK], ty, steps) for h in range(0, g.shape[1], BLOCK)])
        STAT["below"] += int((sign < 0).sum())
        STAT["above"] += int((sign > 0).sum())
        g = g.compress(sign == 0, axis=1)
        tick(f"neutral{steps}", t0)
    return g


class Order:
    """Certify, up to isomorphism, every connected graph on q + 1 vertices that has a vertex v of least key such that the graph without
    v is one of the parents passed to add()."""
    def __init__(self, q):
        self.q, self.tests = q, [LargeFitness(q, M) for M in ((2000, 250) if q > 7 else (250,))]
        self.pools, self.children, self.size, self.hard = {}, [], 0, []

    def add(self, g, k0, tied):
        """Parents with minimum degree k0 >= 1 at vertex q-1, and also at vertex q-2 if tied."""
        pool = self.pools.setdefault((k0, tied), [])
        pool.append(g)
        if sum(p.shape[1] for p in pool) >= self.tests[0].M:
            pool[:] = [self.blocks(pool, k0, tied, self.tests[0])]

    def blocks(self, pool, k0, tied, test):
        """Test as many of the parents in the pool as fill whole blocks; return the others."""
        g, M = np.hstack(pool), test.M
        rest = g.shape[1] // M * M
        for h in range(0, rest, M):
            self.block(g[:, h:h + M], k0, tied, test)
        return g[:, rest:]

    def block(self, g, k0, tied, test, count=None):
        """Section 3 for a block of parents, of which only the first `count` are wanted; collect the children that are left."""
        q, M = g.shape
        count = count or M
        t0 = time.perf_counter()
        test.forms(g, k0)
        t0 = tick("forms", t0)
        bits = np.arange(q, dtype=np.uint16)[:, None]
        for k in range(1, min(q, k0 + 1) + 1):
            sets, excluded = test.walk(k, 0 if k <= k0 else 2 if tied else 1)
            STAT["children"] += len(sets) * count
            i, m = np.divmod(np.flatnonzero(excluded.reshape(-1) == 0), M)
            S = sets[i]
            if count < M:
                m, S = m[m < count], S[m < count]
            child = np.empty((q + 1, len(S)), np.uint16)
            np.bitwise_or(g.take(m, axis=1), (S >> bits & np.uint16(1)) << np.uint16(q), out=child[:q])
            child[q] = S
            self.children.append(child); self.size += len(S)
        tick("filter", t0)
        if self.size >= 1 << 15:
            self.finish()

    def finish(self):
        """Certify the connected graphs among the collected children, except those that need double precision."""
        if not self.size:
            return
        t0 = time.perf_counter()
        g = np.hstack(self.children)
        self.children, self.size = [], 0
        STAT["survivors"] += g.shape[1]
        g = g.compress(~misses_twin(g), axis=1)
        g = g.compress(last_is_least(g), axis=1)
        g = g.compress(connected(g), axis=1)
        d = np.bitwise_count(g)
        regular = (d == d[0]).all(axis=0)
        STAT["regular"] += int(regular.sum())
        g = g.compress(~regular, axis=1)
        STAT["irregular"] += g.shape[1]
        tick("select", t0)
        self.hard.append(certify(g, SINGLE))

    def flush(self):
        """Certify what is left."""
        for (k0, tied), pool in self.pools.items():
            g = self.blocks(pool, k0, tied, self.tests[-1])
            n = g.shape[1]
            if n:                             # fill up the last block with repetitions
                self.block(g.take(np.resize(np.arange(n), self.tests[-1].M), axis=1), k0, tied, self.tests[-1], n)
        self.finish()
        if self.hard:
            g = np.hstack(self.hard)
            STAT["double"] += g.shape[1]
            for column in certify(g, DOUBLE).T:
                sign = exact_sign(column)
                STAT["exact"] += 1
                STAT["below" if sign < 0 else "above"] += 1
                if sign == 0:
                    print("tangent graph, not excluded:", [int(v) for v in column], flush=True)
                    sys.exit(1)


def extend_and_certify(g0):
    """g0: all graphs on q-1 vertices. Certify all connected graphs on q+1 vertices, up to isomorphism; return the number of parents."""
    q = len(g0) + 1
    run = Order(q)
    number = 0
    for S, ix in allowed(g0):
        if S == 0:
            continue
        t0 = time.perf_counter()
        k0 = int(POP[S])
        x = np.uint16(S) >> np.arange(q - 1, dtype=np.uint16)[:, None] & np.uint16(1)
        g = np.concatenate([g0.take(ix, axis=1) | x << np.uint16(q - 1), np.full((1, len(ix)), S, np.uint16)])
        g = g.compress(~misses_twin(g), axis=1)
        g = g.compress(last_is_least(g), axis=1)
        number += g.shape[1]
        # relabel: another vertex v of minimum degree, if there is one, becomes vertex q-2
        d = np.bitwise_count(g)
        eq = d[:-1] == k0
        first = np.where(eq.any(axis=0), eq.argmax(axis=0), q)
        tick("parents", t0)
        for v in range(q + 1):
            h = g.compress(first == v, axis=1)
            if h.shape[1]:
                if v < q:
                    h[[v, q - 2]] = h[[q - 2, v]]
                    z = (h >> np.uint16(v) ^ h >> np.uint16(q - 2)) & np.uint16(1)
                    h ^= z << np.uint16(v) | z << np.uint16(q - 2)
                run.add(h, k0, v < q)
    run.flush()
    return number


def report(n, number, start):
    print("order", n, "parents", number, " ".join(f"{k}={v}" for k, v in STAT.items()),
          f"{time.perf_counter() - start:.0f}s", flush=True)
    for k in STAT:
        STAT[k] = 0


def main():
    start = time.perf_counter()
    print("orders 1 to 3: K1, K2 and K3 are regular, and c2 = -3/2 < 0 for the path on three vertices", flush=True)
    g = np.zeros((1, 1), np.uint16)           # the graph on one vertex
    for q in range(3, TOP):
        g = next_order(g)                     # all graphs on q - 1 vertices
        assert g.shape[1] >= class_count(q - 1)
        print("graphs on", q - 1, "vertices:", g.shape[1], "codes for", class_count(q - 1), "classes", flush=True)
        number = extend_and_certify(g)                                            # the children have q + 1 vertices
        assert number >= class_count(q) - class_count(q - 1)                      # the graphs on q vertices without isolated vertices
        report(q + 1, number, start)
    print(" ".join(f"{k}={v:.0f}s" for k, v in CLOCK.items()))
    print(json.dumps({"interval": [str(TOP), str(TOP)]}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    main()
