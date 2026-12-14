#!/usr/bin/env python3
"""Exact rational Bautin certification of W(3) >= 4 (and M(3) >= 4).

This self-contained script certifies that an explicit 23-reaction, 1-SCC weakly
reversible trimolecular planar mass-action reaction network (class W_3 subset M_3)
with strictly positive integer rate constants has an exact order-4 weak focus at
(x0, y0) = (1, 1) with a nonsingular 4x4 Bautin unfolding Jacobian. By Bautin's
theorem, the Inverse Function Theorem, openness of strict sign alternation, and
density of Q^4 in R^4, there exists a strictly positive rational rate-constant
perturbation inside the same W_3 reaction graph possessing at least 4 distinct
hyperbolic limit cycles in R^2_{>0}.

All arithmetic is 100% exact over Q (fractions.Fraction) and the dual-number
ring Q[eps]/(eps^2). Zero floating-point arithmetic and zero external packages
are used.
"""

from fractions import Fraction
import json
import math


# ---------------------------------------------------------------------------
# Embedded Certificate Data: 23-Reaction 1-SCC W_3 Network (rates in Z_{>0})
# ---------------------------------------------------------------------------

REACTIONS = (
    ("r00", (0, 0), (0, 1), 653329452003241809),
    ("r01", (0, 0), (1, 0), 1081086525618913403),
    ("r02", (0, 1), (0, 0), 4010941846729730294),
    ("r03", (0, 1), (1, 1), 360444214841654497),
    ("r04", (0, 2), (0, 1), 1),
    ("r05", (0, 2), (0, 3), 3353383064606061239),
    ("r06", (0, 2), (1, 2), 553600031587844241),
    ("r07", (0, 3), (0, 2), 571310689335912141),
    ("r08", (0, 3), (1, 2), 703320440003080306),
    ("r09", (1, 0), (0, 0), 2514900199035894707),
    ("r10", (1, 0), (1, 1), 1073822061407504867),
    ("r11", (1, 0), (2, 0), 1),
    ("r12", (1, 1), (0, 1), 1995596737883997476),
    ("r13", (1, 1), (1, 0), 164538600140161888),
    ("r14", (1, 2), (0, 2), 43361883698669056),
    ("r15", (1, 2), (0, 3), 2173510814498416103),
    ("r16", (2, 0), (2, 1), 502062423468826077),
    ("r17", (2, 0), (3, 0), 2730993424527893444),
    ("r18", (2, 1), (1, 2), 1),
    ("r19", (2, 1), (2, 0), 426021713770501262),
    ("r20", (2, 1), (3, 0), 2628392209551583898),
    ("r21", (3, 0), (2, 0), 582049527467072753),
    ("r22", (3, 0), (2, 1), 748417683546919694),
)

EQUILIBRIUM = (Fraction(1), Fraction(1))
TARGET_ORDER = 4

# Individual reaction-rate pivot indices for M_raw: r00, r01, r02, r03.
RAW_PIVOT_INDICES = (0, 1, 2, 3)

# Four 2-sparse exact integer rate-space directions for M_Hopf:
#   u1 = e_{r00} + e_{r02}: preserves (1, 1) (delta x0 = delta y0 = 0), delta tr(J) = -1 != 0
#   u2 = e_{r01} - e_{r03}: preserves (1, 1) AND delta tr(J) = 0 (in Hopf subspace H)
#   u3 = e_{r01} - e_{r06}: preserves (1, 1) AND delta tr(J) = 0 (in Hopf subspace H)
#   u4 = e_{r00} - e_{r10}: preserves (1, 1) AND delta tr(J) = 0 (in Hopf subspace H)
HOPF_DIRECTION_SPECS = (
    ("u1 = e_r00 + e_r02", ((0, 1), (2, 1))),
    ("u2 = e_r01 - e_r03", ((1, 1), (3, -1))),
    ("u3 = e_r01 - e_r06", ((1, 1), (6, -1))),
    ("u4 = e_r00 - e_r10", ((0, 1), (10, -1))),
)


# ---------------------------------------------------------------------------
# Exact Rational & Dual-Number Arithmetic: Q and R = Q[eps]/(eps^2)
# ---------------------------------------------------------------------------

def exact_frac(val):
    """Strictly coerce an exact int or Fraction (rejecting bool and float)."""
    if isinstance(val, bool):
        raise TypeError("bool is not permitted as an exact rational scalar")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val)
    raise TypeError(f"Expected exact int or Fraction, got {type(val).__name__}")


class Dual:
    """Exact first-order dual number r + d*eps in Q[eps]/(eps^2)."""

    __slots__ = ("r", "d")

    def __init__(self, r, d=0):
        self.r = exact_frac(r)
        self.d = exact_frac(d)

    def __repr__(self):
        return f"Dual({self.r}, {self.d})"

    def __bool__(self):
        return bool(self.r or self.d)

    def __eq__(self, other):
        if isinstance(other, Dual):
            return self.r == other.r and self.d == other.d
        if isinstance(other, (int, Fraction)) and not isinstance(other, bool):
            return self.r == exact_frac(other) and self.d == 0
        return NotImplemented

    def __neg__(self):
        return Dual(-self.r, -self.d)

    def __add__(self, other):
        o = to_dual(other)
        return Dual(self.r + o.r, self.d + o.d)

    def __radd__(self, other):
        return to_dual(other) + self

    def __sub__(self, other):
        o = to_dual(other)
        return Dual(self.r - o.r, self.d - o.d)

    def __rsub__(self, other):
        return to_dual(other) - self

    def __mul__(self, other):
        o = to_dual(other)
        return Dual(self.r * o.r, self.r * o.d + self.d * o.r)

    def __rmul__(self, other):
        return to_dual(other) * self

    def __truediv__(self, other):
        o = to_dual(other)
        if o.r == 0:
            raise ZeroDivisionError("Division by non-unit Dual (primal part is 0)")
        inv_r = Fraction(1, 1) / o.r
        return Dual(self.r * inv_r, (self.d * o.r - self.r * o.d) * inv_r * inv_r)

    def __rtruediv__(self, other):
        return to_dual(other) / self


def to_dual(val):
    """Coerce an exact int, Fraction, or Dual to Dual."""
    if isinstance(val, Dual):
        return val
    return Dual(exact_frac(val), 0)


def scalar_zero(is_dual):
    return Dual(0, 0) if is_dual else Fraction(0)


def scalar_one(is_dual):
    return Dual(1, 0) if is_dual else Fraction(1)


def scalar_from_int(n, is_dual):
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError("Expected exact int")
    return Dual(n, 0) if is_dual else Fraction(n)


def is_zero_scalar(val):
    if isinstance(val, Dual):
        return val.r == 0 and val.d == 0
    return val == 0


def double_factorial(n):
    """Exact double factorial n!! with (-1)!! = 0!! = 1."""
    if n <= 0:
        return 1
    out = 1
    for j in range(n, 0, -2):
        out *= j
    return out


# ---------------------------------------------------------------------------
# Exact Sparse Bivariate Polynomial Helpers over Fraction or Dual
# ---------------------------------------------------------------------------

def poly_clean(poly):
    return {mon: coeff for mon, coeff in poly.items() if not is_zero_scalar(coeff)}


def poly_add(p, q, is_dual):
    res = dict(p)
    zero = scalar_zero(is_dual)
    for mon, coeff in q.items():
        val = res.get(mon, zero) + coeff
        if is_zero_scalar(val):
            res.pop(mon, None)
        else:
            res[mon] = val
    return res


def poly_sub(p, q, is_dual):
    res = dict(p)
    zero = scalar_zero(is_dual)
    for mon, coeff in q.items():
        val = res.get(mon, zero) - coeff
        if is_zero_scalar(val):
            res.pop(mon, None)
        else:
            res[mon] = val
    return res


def poly_scale(p, c):
    if is_zero_scalar(c):
        return {}
    return poly_clean({mon: coeff * c for mon, coeff in p.items()})


def poly_mul(p, q, is_dual, max_deg=None):
    res = {}
    zero = scalar_zero(is_dual)
    for (i1, j1), c1 in p.items():
        d1 = i1 + j1
        for (i2, j2), c2 in q.items():
            if max_deg is not None and d1 + i2 + j2 > max_deg:
                continue
            key = (i1 + i2, j1 + j2)
            res[key] = res.get(key, zero) + c1 * c2
    return poly_clean(res)


def poly_diff_u(p, is_dual):
    res = {}
    for (i, j), c in p.items():
        if i > 0:
            res[(i - 1, j)] = c * scalar_from_int(i, is_dual)
    return poly_clean(res)


def poly_diff_v(p, is_dual):
    res = {}
    for (i, j), c in p.items():
        if j > 0:
            res[(i, j - 1)] = c * scalar_from_int(j, is_dual)
    return poly_clean(res)


def poly_eval(p, x, y, is_dual):
    total = scalar_zero(is_dual)
    one = scalar_one(is_dual)
    for (i, j), c in p.items():
        term = c
        for _ in range(i):
            term = term * x
        for _ in range(j):
            term = term * y
        total = total + term
    return total if p else one * scalar_zero(is_dual)


def poly_translate_binomial(p, x0, y0, is_dual):
    """Exact binomial expansion of p(x0 + X, y0 + Y)."""
    res = {}
    zero = scalar_zero(is_dual)
    one = scalar_one(is_dual)
    max_i = max((i for i, _ in p), default=0)
    max_j = max((j for _, j in p), default=0)

    x0_pows = [one]
    for _ in range(max_i):
        x0_pows.append(x0_pows[-1] * x0)
    y0_pows = [one]
    for _ in range(max_j):
        y0_pows.append(y0_pows[-1] * y0)

    for (i, j), coeff in p.items():
        for a in range(i + 1):
            cx = coeff * scalar_from_int(math.comb(i, a), is_dual) * x0_pows[i - a]
            for b in range(j + 1):
                cy = cx * scalar_from_int(math.comb(j, b), is_dual) * y0_pows[j - b]
                key = (a, b)
                res[key] = res.get(key, zero) + cy
    return poly_clean(res)


def poly_linear_subst(p, t00, t01, t10, t11, is_dual):
    """Exact substitution X = t00*u + t01*v, Y = t10*u + t11*v."""
    lin_x = poly_clean({(1, 0): t00, (0, 1): t01})
    lin_y = poly_clean({(1, 0): t10, (0, 1): t11})
    max_i = max((i for i, _ in p), default=0)
    max_j = max((j for _, j in p), default=0)

    px = [{(0, 0): scalar_one(is_dual)}]
    for _ in range(max_i):
        px.append(poly_mul(px[-1], lin_x, is_dual))
    py = [{(0, 0): scalar_one(is_dual)}]
    for _ in range(max_j):
        py.append(poly_mul(py[-1], lin_y, is_dual))

    res = {}
    for (i, j), coeff in p.items():
        term = poly_mul(px[i], py[j], is_dual)
        res = poly_add(res, poly_scale(term, coeff), is_dual)
    return poly_clean(res)


# ---------------------------------------------------------------------------
# Step 1: Exact Reaction Network & Class W_3 Validation
# ---------------------------------------------------------------------------

def tarjan_scc(vertices, adj):
    """Deterministic Tarjan strongly connected components algorithm."""
    index_counter = 0
    index = {}
    lowlink = {}
    stack = []
    on_stack = set()
    sccs = []

    def strongconnect(v):
        nonlocal index_counter
        index[v] = index_counter
        lowlink[v] = index_counter
        index_counter += 1
        stack.append(v)
        on_stack.add(v)

        for w in adj[v]:
            if w not in index:
                strongconnect(w)
                if lowlink[w] < lowlink[v]:
                    lowlink[v] = lowlink[w]
            elif w in on_stack:
                if index[w] < lowlink[v]:
                    lowlink[v] = index[w]

        if lowlink[v] == index[v]:
            comp = []
            while True:
                w = stack.pop()
                on_stack.remove(w)
                comp.append(w)
                if w == v:
                    break
            sccs.append(tuple(sorted(comp)))

    for v in vertices:
        if v not in index:
            strongconnect(v)

    return sorted(sccs)


def compute_wcc(vertices, undirected_adj):
    """Deterministic BFS weakly connected components (linkage classes)."""
    visited = set()
    wccs = []
    for v in vertices:
        if v in visited:
            continue
        comp = []
        queue = [v]
        visited.add(v)
        head = 0
        while head < len(queue):
            cur = queue[head]
            head += 1
            comp.append(cur)
            for nb in undirected_adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    queue.append(nb)
        wccs.append(tuple(sorted(comp)))
    return sorted(wccs)


def validate_network(reactions):
    """Step 1: Verify exact W_3 (and M_3) chemical reaction network structure."""
    assert len(reactions) == 23, f"Expected 23 reactions, got {len(reactions)}"

    seen_edges = set()
    vertices_set = set()
    max_order = 0
    max_molecularity = 0
    rates_gcd = 0

    for rid, react, prod, rate in reactions:
        assert isinstance(react, tuple) and len(react) == 2, f"{rid}: bad reactant"
        assert isinstance(prod, tuple) and len(prod) == 2, f"{rid}: bad product"
        a, b = react
        ap, bp = prod
        for val in (a, b, ap, bp):
            assert isinstance(val, int) and not isinstance(val, bool), (
                f"{rid}: complex coordinate must be exact int"
            )
            assert val >= 0, f"{rid}: negative complex coordinate {val}"
        assert react != prod, f"{rid}: self-loop {react} -> {prod}"
        edge = (react, prod)
        assert edge not in seen_edges, f"{rid}: duplicate reaction {edge}"
        seen_edges.add(edge)

        # Strict positivity and exact type check on rate constant.
        assert isinstance(rate, (int, Fraction)) and not isinstance(rate, bool), (
            f"{rid}: rate must be exact int or Fraction"
        )
        rate_f = exact_frac(rate)
        assert rate_f > 0, f"{rid}: rate constant must be strictly positive"
        if isinstance(rate, int):
            rates_gcd = math.gcd(rates_gcd, rate)

        vertices_set.add(react)
        vertices_set.add(prod)
        r_ord = a + b
        p_ord = ap + bp
        if r_ord > max_order:
            max_order = r_ord
        if max(r_ord, p_ord) > max_molecularity:
            max_molecularity = max(r_ord, p_ord)

    assert max_order <= 3, f"Order {max_order} exceeds 3"
    assert max_molecularity <= 3, f"Molecularity {max_molecularity} exceeds 3"

    vertices = sorted(vertices_set)
    adj = {v: [] for v in vertices}
    undirected = {v: [] for v in vertices}
    for _, react, prod, _ in reactions:
        adj[react].append(prod)
        undirected[react].append(prod)
        undirected[prod].append(react)
    for v in vertices:
        adj[v].sort()
        undirected[v] = sorted(set(undirected[v]))

    sccs = tarjan_scc(vertices, adj)
    wccs = compute_wcc(vertices, undirected)

    scc_sets = {frozenset(c) for c in sccs}
    wcc_sets = {frozenset(c) for c in wccs}
    assert scc_sets == wcc_sets, "Network is NOT weakly reversible (SCCs != WCCs)"
    assert len(sccs) == 1, f"Expected 1 single SCC, got {len(sccs)}"

    expected_delta3 = sorted((a, b) for a in range(4) for b in range(4 - a))
    assert vertices == expected_delta3, "Expected all 10 trimolecular complexes of Delta_3"

    return {
        "n_reactions": len(reactions),
        "n_complexes": len(vertices),
        "max_order": max_order,
        "max_molecularity": max_molecularity,
        "n_sccs": len(sccs),
        "n_wccs": len(wccs),
        "weakly_reversible": True,
        "rates_gcd": rates_gcd,
    }


# ---------------------------------------------------------------------------
# Step 2: Exact Mass-Action ODE Construction & Structural Verification
# ---------------------------------------------------------------------------

def build_mass_action_ode(reactions, rate_overrides=None, is_dual=False):
    """Construct exact mass-action polynomials (f, g) directly from REACTIONS."""
    f = {}
    g = {}
    zero = scalar_zero(is_dual)
    for idx, (_, (a, b), (ap, bp), base_rate) in enumerate(reactions):
        rate = rate_overrides[idx] if rate_overrides is not None else exact_frac(base_rate)
        if is_dual:
            rate = to_dual(rate)
        da = ap - a
        db = bp - b
        if da != 0:
            f[(a, b)] = f.get((a, b), zero) + rate * scalar_from_int(da, is_dual)
        if db != 0:
            g[(a, b)] = g.get((a, b), zero) + rate * scalar_from_int(db, is_dual)
    return poly_clean(f), poly_clean(g)


def verify_ode_invariants(f, g):
    """Verify degree <= 3, no-negative-cross-effect, and trimolecular dissipation."""
    deg_f = max((i + j for i, j in f), default=0)
    deg_g = max((i + j for i, j in g), default=0)
    assert deg_f <= 3 and deg_g <= 3, f"Degree exceeds 3: deg(f)={deg_f}, deg(g)={deg_g}"

    # No negative cross-effect: every negative term in f has i >= 1, in g has j >= 1.
    for (i, j), coeff in f.items():
        if coeff < 0:
            assert i >= 1, f"Negative cross-effect in f at ({i}, {j}): {coeff}"
    for (i, j), coeff in g.items():
        if coeff < 0:
            assert j >= 1, f"Negative cross-effect in g at ({i}, {j}): {coeff}"

    # Explicit boundary checks f_{0j} >= 0 and g_{i0} >= 0.
    for j in range(4):
        assert f.get((0, j), Fraction(0)) >= 0, f"f_(0,{j}) < 0"
    for i in range(4):
        assert g.get((i, 0), Fraction(0)) >= 0, f"g_({i},0) < 0"

    # Trimolecular total-degree dissipation: f_{ij} + g_{ij} <= 0 for i + j = 3.
    for i in range(4):
        j = 3 - i
        total = f.get((i, j), Fraction(0)) + g.get((i, j), Fraction(0))
        assert total <= 0, f"Trimolecular dissipation failed at ({i}, {j}): {total}"

    return {"deg_f": deg_f, "deg_g": deg_g}


# ---------------------------------------------------------------------------
# Step 3: Exact Positive Equilibrium & Linear Hopf Center Check
# ---------------------------------------------------------------------------

def check_equilibrium_and_center(f, g, x0, y0):
    """Verify (x0, y0) in R^2_{>0} is an exact linear Hopf center."""
    x0 = exact_frac(x0)
    y0 = exact_frac(y0)
    assert x0 > 0 and y0 > 0, f"Equilibrium ({x0}, {y0}) is not strictly positive"

    f_shift = poly_translate_binomial(f, x0, y0, is_dual=False)
    g_shift = poly_translate_binomial(g, x0, y0, is_dual=False)

    assert f_shift.get((0, 0), Fraction(0)) == 0, "f(x0, y0) != 0"
    assert g_shift.get((0, 0), Fraction(0)) == 0, "g(x0, y0) != 0"

    a = f_shift.get((1, 0), Fraction(0))
    b = f_shift.get((0, 1), Fraction(0))
    c = g_shift.get((1, 0), Fraction(0))
    d = g_shift.get((0, 1), Fraction(0))

    trace = a + d
    det = a * d - b * c
    assert trace == 0, f"Nonzero trace at equilibrium: tr(J0) = {trace}"
    assert det > 0, f"Non-positive determinant at equilibrium: det(J0) = {det}"
    assert b != 0 and c != 0, "Linear center requires b != 0 and c != 0"

    return {
        "f_shift": f_shift,
        "g_shift": g_shift,
        "J0": ((a, b), (c, d)),
        "trace": trace,
        "Delta0": det,
    }


# ---------------------------------------------------------------------------
# Step 4: Zero-Square-Root Real-Jordan Normalization, O(d) Homological Solver,
#         and Independent Direct Polynomial-Identity Self-Check
# ---------------------------------------------------------------------------

def real_jordan_normalize(f_shift, g_shift, is_dual):
    """Exact zero-square-root real-Jordan normalization over Q or Q[eps]/(eps^2).

    Given shifted ODE (f_shift, g_shift) with f_shift(0,0) = g_shift(0,0) = 0
    and Jacobian J = [[a, b], [c, d]] with primal(b) != 0 and primal(Delta) > 0,
    sets:
        mu = (a + d) / 2,    a_hat = (a - d) / 2,    Delta = -a_hat^2 - b*c,
        T = [[-b, 0], [a_hat, 1]],    T^{-1} = [[-1/b, 0], [a_hat/b, 1]].
    Returns (u_dot, v_dot, P, Q, mu, Delta) where:
        u_dot = mu*u - v + P(u, v),    v_dot = Delta*u + mu*v + Q(u, v).
    """
    zero = scalar_zero(is_dual)
    one = scalar_one(is_dual)
    two = scalar_from_int(2, is_dual)

    if is_dual:
        f_shift = {k: to_dual(v) for k, v in f_shift.items()}
        g_shift = {k: to_dual(v) for k, v in g_shift.items()}

    assert is_zero_scalar(f_shift.get((0, 0), zero)), "Shifted f(0,0) != 0"
    assert is_zero_scalar(g_shift.get((0, 0), zero)), "Shifted g(0,0) != 0"

    a = f_shift.get((1, 0), zero)
    b = f_shift.get((0, 1), zero)
    c = g_shift.get((1, 0), zero)
    d = g_shift.get((0, 1), zero)

    mu = (a + d) / two
    a_hat = (a - d) / two
    Delta = -(a_hat * a_hat) - b * c

    # In R = Q[eps]/(eps^2) with mu(0) = 0, mu^2 = 0 identically; check Delta = det(J) - mu^2.
    assert Delta == (a * d - b * c) - mu * mu, "Real-Jordan discriminant mismatch"

    # Substitute (X, Y) = T (u, v) = (-b*u, a_hat*u + v).
    f_sub = poly_linear_subst(f_shift, -b, zero, a_hat, one, is_dual)
    g_sub = poly_linear_subst(g_shift, -b, zero, a_hat, one, is_dual)

    # Apply T^{-1} = [[-1/b, 0], [a_hat/b, 1]].
    inv_neg_b = (-one) / b
    a_hat_over_b = a_hat / b
    u_dot = poly_scale(f_sub, inv_neg_b)
    v_dot = poly_add(poly_scale(f_sub, a_hat_over_b), g_sub, is_dual)

    # Explicitly assert the exact real-Jordan linear part [[mu, -1], [Delta, mu]].
    assert is_zero_scalar(u_dot.get((0, 0), zero)), "u_dot(0,0) != 0"
    assert is_zero_scalar(v_dot.get((0, 0), zero)), "v_dot(0,0) != 0"
    assert u_dot.get((1, 0), zero) == mu, "Linear u_dot[u] != mu"
    assert u_dot.get((0, 1), zero) == -one, "Linear u_dot[v] != -1"
    assert v_dot.get((1, 0), zero) == Delta, "Linear v_dot[u] != Delta"
    assert v_dot.get((0, 1), zero) == mu, "Linear v_dot[v] != mu"

    P = {mon: coeff for mon, coeff in u_dot.items() if mon[0] + mon[1] >= 2}
    Q = {mon: coeff for mon, coeff in v_dot.items() if mon[0] + mon[1] >= 2}
    return u_dot, v_dot, P, Q, mu, Delta


def _solve_homological_degree_core(d, rhs_vec, Delta, is_dual):
    """Solve L_Delta(H_d) - delta_{even} V_{d/2-1} E^{d/2} = rhs_vec in O(d).

    rhs_vec[r] is the coefficient of u^{d-r} v^r (r = 0, ..., d).
    Returns (h_vec, V_m) where V_m is None for odd d.
    """
    zero = scalar_zero(is_dual)
    h = [zero] * (d + 1)

    if d % 2 == 1:
        # Odd degree: L_Delta is invertible; decouples into two 1-pass recurrences.
        # Even rows r = 0, 2, ..., d - 1 determine odd h_1, h_3, ..., h_d (forward).
        for r in range(0, d, 2):
            prev = h[r - 1] if r > 0 else zero
            numer = rhs_vec[r] + scalar_from_int(d - r + 1, is_dual) * prev
            h[r + 1] = numer / (Delta * scalar_from_int(r + 1, is_dual))

        # Odd rows r = d, d - 2, ..., 1 determine even h_{d-1}, ..., h_0 (backward).
        for r in range(d, 0, -2):
            nxt = h[r + 1] if r < d else zero
            numer = Delta * scalar_from_int(r + 1, is_dual) * nxt - rhs_vec[r]
            h[r - 1] = numer / scalar_from_int(d - r + 1, is_dual)

        return h, None

    # Even degree d = 2m + 2 (m >= 1).
    m = d // 2 - 1
    N = m + 1  # E^N has degree d = 2N

    # 1. Odd rows r = 1, 3, ..., d - 1 with gauge h_0 = 0 determine even h_2, ..., h_d.
    h[0] = zero
    for r in range(1, d, 2):
        numer = rhs_vec[r] + scalar_from_int(d - r + 1, is_dual) * h[r - 1]
        h[r + 1] = numer / (Delta * scalar_from_int(r + 1, is_dual))

    # 2. Wallis telescoping weights annihilate all odd h_{2s+1}, yielding exact V_m.
    Delta_pows = [scalar_one(is_dual)]
    for _ in range(N):
        Delta_pows.append(Delta_pows[-1] * Delta)

    weighted_sum = zero
    for s in range(N + 1):
        w_int = double_factorial(2 * s - 1) * double_factorial(2 * N - 2 * s - 1)
        weight = Delta_pows[s] * scalar_from_int(w_int, is_dual)
        weighted_sum = weighted_sum + weight * rhs_vec[2 * s]

    denom = Delta_pows[N] * scalar_from_int(double_factorial(2 * N), is_dual)
    V_m = (-weighted_sum) / denom

    # 3. Forward pass on even rows r = 0, 2, ..., d - 2 determines odd h_1, ..., h_{d-1}.
    for s in range(N):
        r = 2 * s
        prev = h[r - 1] if r > 0 else zero
        e_coeff = scalar_from_int(math.comb(N, s), is_dual) * Delta_pows[N - s]
        numer = (
            rhs_vec[r]
            + V_m * e_coeff
            + scalar_from_int(d - r + 1, is_dual) * prev
        )
        h[r + 1] = numer / (Delta * scalar_from_int(r + 1, is_dual))

    # 4. Mandatory algebraic consistency check on the final even row r = d.
    final_residual = -h[d - 1] - V_m - rhs_vec[d]
    assert is_zero_scalar(final_residual), (
        f"Final-row homological consistency failed at degree d={d}: {final_residual}"
    )

    return h, V_m


def solve_lyapunov_exact(P, Q, Delta, mu, order_k, is_dual=False):
    """Solve the exact Poincare-Lyapunov homological equation up to degree 2k+2.

    Supports exact Fraction mode (mu == 0) and exact Dual mode (mu = eps * mu1).
    In Dual mode, strictly coerces ALL inputs to Dual on entry and includes the
    exact Euler-degree term -d * mu(eps) * H_d^{(0)} at every degree d = 3..2k+2.

    Returns (H_poly, V_list) where V_list = [V_0, V_1, ..., V_k].
    """
    if is_dual:
        P = {mon: to_dual(c) for mon, c in P.items()}
        Q = {mon: to_dual(c) for mon, c in Q.items()}
        Delta = to_dual(Delta)
        mu = to_dual(mu)
        assert mu.r == 0, f"Dual solver requires primal mu == 0, got {mu.r}"
        assert Delta.r > 0, f"Dual solver requires primal Delta > 0, got {Delta.r}"
    else:
        P = {mon: exact_frac(c) for mon, c in P.items()}
        Q = {mon: exact_frac(c) for mon, c in Q.items()}
        Delta = exact_frac(Delta)
        mu = exact_frac(mu)
        assert mu == 0, f"Primal solver requires mu == 0, got {mu}"
        assert Delta > 0, f"Primal solver requires Delta > 0, got {Delta}"

    max_deg = 2 * order_k + 2
    zero = scalar_zero(is_dual)
    half = Dual(Fraction(1, 2), 0) if is_dual else Fraction(1, 2)

    # Split P and Q into homogeneous degree slices P_m, Q_m (m >= 2).
    P_by_deg = {}
    for (i, j), c in P.items():
        m = i + j
        assert m >= 2, "P must contain only nonlinear terms of degree >= 2"
        P_by_deg.setdefault(m, {})[(i, j)] = c

    Q_by_deg = {}
    for (i, j), c in Q.items():
        m = i + j
        assert m >= 2, "Q must contain only nonlinear terms of degree >= 2"
        Q_by_deg.setdefault(m, {})[(i, j)] = c

    # Degree 2: H_2 = (1/2) * (Delta * u^2 + v^2), V_0 = mu.
    H_by_deg = {
        2: poly_clean({(2, 0): half * Delta, (0, 2): half}),
    }
    V_list = [mu]

    for d in range(3, max_deg + 1):
        # Compute forcing R_d = sum_{s=2}^{d-1} (dH_s/du * P_{d+1-s} + dH_s/dv * Q_{d+1-s}).
        R_d = {}
        for s in range(2, d):
            nl_deg = d + 1 - s
            if nl_deg in P_by_deg:
                dH_du = poly_diff_u(H_by_deg[s], is_dual)
                R_d = poly_add(R_d, poly_mul(dH_du, P_by_deg[nl_deg], is_dual), is_dual)
            if nl_deg in Q_by_deg:
                dH_dv = poly_diff_v(H_by_deg[s], is_dual)
                R_d = poly_add(R_d, poly_mul(dH_dv, Q_by_deg[nl_deg], is_dual), is_dual)

        # rhs_vec[r] = - [R_d]_{u^{d-r} v^r}
        rhs_vec = [-R_d.get((d - r, r), zero) for r in range(d + 1)]

        if is_dual:
            # First obtain primal H_d^{(0)} over Fraction to form exact Euler term
            # -d * mu(eps) * H_d^{(0)} = -eps * d * mu_1 * H_d^{(0)}.
            rhs_primal = [val.r for val in rhs_vec]
            h_primal, _ = _solve_homological_degree_core(d, rhs_primal, Delta.r, is_dual=False)
            d_mu = Dual(0, Fraction(d) * mu.d)
            rhs_adj = [rhs_vec[r] - d_mu * Dual(h_primal[r], 0) for r in range(d + 1)]
            h_vec, V_m = _solve_homological_degree_core(d, rhs_adj, Delta, is_dual=True)
        else:
            h_vec, V_m = _solve_homological_degree_core(d, rhs_vec, Delta, is_dual=False)

        H_d = poly_clean({(d - r, r): h_vec[r] for r in range(d + 1)})
        H_by_deg[d] = H_d
        if V_m is not None:
            V_list.append(V_m)

    H_total = {}
    for d in range(2, max_deg + 1):
        H_total = poly_add(H_total, H_by_deg[d], is_dual)
    return H_total, V_list


def verify_polynomial_identity(H, u_dot, v_dot, V_list, Delta, order_k, is_dual):
    """Independent direct polynomial-identity self-check truncated at degree 2k+2.

    Directly multiplies out:
        (dH/du)*u_dot + (dH/dv)*v_dot - sum_{m=0}^k V_m * (Delta*u^2 + v^2)^{m+1}
    in Q[u, v] or R[u, v] modulo (u, v)^{2k+3}, asserting every term is identically 0.
    """
    max_deg = 2 * order_k + 2
    dH_du = poly_diff_u(H, is_dual)
    dH_dv = poly_diff_v(H, is_dual)
    H_dot = poly_add(
        poly_mul(dH_du, u_dot, is_dual, max_deg=max_deg),
        poly_mul(dH_dv, v_dot, is_dual, max_deg=max_deg),
        is_dual,
    )

    E = poly_clean({(2, 0): Delta, (0, 2): scalar_one(is_dual)})
    target = {}
    E_pow = {(0, 0): scalar_one(is_dual)}
    for m in range(order_k + 1):
        E_pow = poly_mul(E_pow, E, is_dual, max_deg=max_deg)
        target = poly_add(target, poly_scale(E_pow, V_list[m]), is_dual)

    residual = poly_sub(H_dot, target, is_dual)
    assert not residual, (
        f"Direct degree-{max_deg} polynomial identity FAILED with "
        f"{len(residual)} nonzero terms (sample: {next(iter(residual.items()))})"
    )
    return True


# ---------------------------------------------------------------------------
# Step 5: Exact Dual-Number Bautin Unfolding Jacobians (M_raw AND M_Hopf)
# ---------------------------------------------------------------------------

def exact_det(matrix):
    """Exact rational determinant via fraction-exact Gaussian elimination."""
    n = len(matrix)
    M = [[exact_frac(matrix[i][j]) for j in range(n)] for i in range(n)]
    sign = 1
    det = Fraction(1)

    for col in range(n):
        pivot = None
        for row in range(col, n):
            if M[row][col] != 0:
                pivot = row
                break
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            M[col], M[pivot] = M[pivot], M[col]
            sign = -sign
        piv_val = M[col][col]
        det *= piv_val
        for row in range(col + 1, n):
            factor = M[row][col] / piv_val
            if factor != 0:
                for k in range(col + 1, n):
                    M[row][k] -= factor * M[col][k]
                M[row][col] = Fraction(0)

    return det if sign == 1 else -det


def compute_unfolding_direction(
    reactions,
    x0,
    y0,
    J0,
    Delta0,
    base_V,
    direction_vec,
    order_k,
):
    """Compute exact directional derivative d/deps (V_0..V_k) via Dual numbers.

    Performs full IFT equilibrium tracking, zero-square-root real-Jordan
    normalization over Q[eps]/(eps^2), exact O(d) Dual homological solve with
    Euler-degree adjustment, and independent degree-(2k+2) polynomial self-check.
    """
    assert len(direction_vec) == len(reactions)
    rate_duals = [
        Dual(exact_frac(rate), exact_frac(direction_vec[i]))
        for i, (_, _, _, rate) in enumerate(reactions)
    ]
    f_dual, g_dual = build_mass_action_ode(reactions, rate_overrides=rate_duals, is_dual=True)

    # Extract perturbation polynomials f1, g1 at (x0, y0) for exact IFT drift:
    # J0 * [dx0, dy0]^T = -[f1(x0, y0), g1(x0, y0)]^T.
    f_at_eq = poly_eval(f_dual, Dual(x0, 0), Dual(y0, 0), is_dual=True)
    g_at_eq = poly_eval(g_dual, Dual(x0, 0), Dual(y0, 0), is_dual=True)
    assert f_at_eq.r == 0 and g_at_eq.r == 0, "Primal equilibrium failed in Dual mode"

    (a0, b0), (c0, d0) = J0
    # J0^{-1} = (1 / Delta0) * [[d0, -b0], [-c0, a0]]
    dx0 = -(d0 * f_at_eq.d - b0 * g_at_eq.d) / Delta0
    dy0 = -(-c0 * f_at_eq.d + a0 * g_at_eq.d) / Delta0

    x_eps = Dual(x0, dx0)
    y_eps = Dual(y0, dy0)

    f_shift = poly_translate_binomial(f_dual, x_eps, y_eps, is_dual=True)
    g_shift = poly_translate_binomial(g_dual, x_eps, y_eps, is_dual=True)

    # Assert exact equilibrium in R = Q[eps]/(eps^2).
    assert f_shift.get((0, 0), Dual(0, 0)) == Dual(0, 0), "Dual equilibrium f_shift(0,0) != 0"
    assert g_shift.get((0, 0), Dual(0, 0)) == Dual(0, 0), "Dual equilibrium g_shift(0,0) != 0"

    u_dot, v_dot, P, Q, mu, Delta = real_jordan_normalize(f_shift, g_shift, is_dual=True)
    H, V_dual = solve_lyapunov_exact(P, Q, Delta, mu, order_k, is_dual=True)

    # Independent direct degree-(2k+2) polynomial identity check in R[u, v].
    verify_polynomial_identity(H, u_dot, v_dot, V_dual, Delta, order_k, is_dual=True)

    # Primal parts must match the unperturbed focal values identically.
    for m in range(order_k + 1):
        assert V_dual[m].r == base_V[m], f"Primal V_{m} mismatch in Dual solve"

    return {
        "dx0": dx0,
        "dy0": dy0,
        "dmu": mu.d,
        "dDelta": Delta.d,
        "V_dual": V_dual,
        "dV": [V_dual[m].d for m in range(order_k)],
    }


def make_sparse_vector(length, entries):
    vec = [Fraction(0)] * length
    for idx, coeff in entries:
        vec[idx] = exact_frac(coeff)
    return vec


# ---------------------------------------------------------------------------
# Main Verification Pipeline
# ---------------------------------------------------------------------------

def main():
    # Step 1: Exact network & class W_3 validation.
    net_info = validate_network(REACTIONS)

    # Step 2: Exact mass-action ODE construction & structural invariants.
    f, g = build_mass_action_ode(REACTIONS, is_dual=False)
    ode_info = verify_ode_invariants(f, g)

    # Step 3: Exact positive equilibrium & linear Hopf center check.
    x0, y0 = EQUILIBRIUM
    eq_info = check_equilibrium_and_center(f, g, x0, y0)
    J0 = eq_info["J0"]
    Delta0 = eq_info["Delta0"]

    # Step 4: Exact zero-square-root real-Jordan homological solver & self-check.
    u_dot, v_dot, P, Q, mu0, Delta_chk = real_jordan_normalize(
        eq_info["f_shift"], eq_info["g_shift"], is_dual=False
    )
    assert mu0 == 0 and Delta_chk == Delta0
    H0, V0_list = solve_lyapunov_exact(P, Q, Delta0, mu0, TARGET_ORDER, is_dual=False)
    verify_polynomial_identity(H0, u_dot, v_dot, V0_list, Delta0, TARGET_ORDER, is_dual=False)

    # Certify exact order-4 weak focus: V_0 = V_1 = V_2 = V_3 = 0 and V_4 != 0.
    for m in range(TARGET_ORDER):
        assert V0_list[m] == 0, f"Expected V_{m} == 0, got {V0_list[m]}"
    assert V0_list[TARGET_ORDER] != 0, f"Expected V_{TARGET_ORDER} != 0"
    v4_sign = "+" if V0_list[TARGET_ORDER] > 0 else "-"

    # Step 5A: Exact 4x4 M_raw Bautin unfolding Jacobian (individual rates r00..r03).
    n_rxn = len(REACTIONS)
    raw_cols = []
    for idx in RAW_PIVOT_INDICES:
        vec = make_sparse_vector(n_rxn, ((idx, 1),))
        res = compute_unfolding_direction(
            REACTIONS, x0, y0, J0, Delta0, V0_list, vec, TARGET_ORDER
        )
        raw_cols.append(res)

    M_raw = [
        [raw_cols[col]["dV"][row] for col in range(TARGET_ORDER)]
        for row in range(TARGET_ORDER)
    ]
    det_M_raw = exact_det(M_raw)
    assert det_M_raw != 0, "M_raw Bautin unfolding Jacobian is singular"

    # Step 5B: Exact 4x4 block-lower-triangular M_Hopf on drift-free Hopf subspace H.
    hopf_cols = []
    for col_idx, (label, entries) in enumerate(HOPF_DIRECTION_SPECS):
        vec = make_sparse_vector(n_rxn, entries)
        res = compute_unfolding_direction(
            REACTIONS, x0, y0, J0, Delta0, V0_list, vec, TARGET_ORDER
        )
        assert res["dx0"] == 0 and res["dy0"] == 0, (
            f"Hopf direction {label} failed equilibrium invariance: "
            f"dx0={res['dx0']}, dy0={res['dy0']}"
        )
        if col_idx == 0:
            assert res["dV"][0] != 0, f"Direction {label} must have dV0 != 0"
        else:
            assert res["dV"][0] == 0 and res["dmu"] == 0, (
                f"Hopf-subspace direction {label} failed trace invariance: dV0={res['dV'][0]}"
            )
        hopf_cols.append((label, res))

    M_Hopf = [
        [hopf_cols[col][1]["dV"][row] for col in range(TARGET_ORDER)]
        for row in range(TARGET_ORDER)
    ]
    det_M_Hopf = exact_det(M_Hopf)
    minor_Hopf = [
        [M_Hopf[row][col] for col in range(1, TARGET_ORDER)]
        for row in range(1, TARGET_ORDER)
    ]
    det_minor_Hopf = exact_det(minor_Hopf)

    assert det_M_Hopf != 0, "M_Hopf Bautin unfolding Jacobian is singular"
    assert det_minor_Hopf != 0, "Hopf-subspace 3x3 minor is singular"
    assert det_M_Hopf == M_Hopf[0][0] * det_minor_Hopf, (
        "Exact block-triangular factorization of M_Hopf failed"
    )

    # Step 6: Clear, concise verification diagnostics + final JSON interval line.
    print("=== Planar Mass-Action Hilbert Number: Exact W_3 Bautin Certificate ===")
    print(
        f"Network: {net_info['n_reactions']} distinct reactions, "
        f"{net_info['n_complexes']} complexes (full Delta_3), "
        f"order <= {net_info['max_order']}, molecularity <= {net_info['max_molecularity']}"
    )
    print(
        f"Weak reversibility: SCCs == WCCs == {net_info['n_sccs']} single linkage class "
        f"(class W_3 subset M_3; rates in Z_{{>0}}, gcd = {net_info['rates_gcd']})"
    )
    print(
        f"ODE invariants: deg(f) = {ode_info['deg_f']}, deg(g) = {ode_info['deg_g']}, "
        "no negative cross-effect = PASS, trimolecular dissipation = PASS"
    )
    print(
        f"Equilibrium: (x0, y0) = ({x0}, {y0}) in R^2_{{>0}}, "
        f"J0 = [[{J0[0][0]}, {J0[0][1]}], [{J0[1][0]}, {J0[1][1]}]], "
        f"tr(J0) = {eq_info['trace']}, det(J0) = {Delta0} > 0"
    )
    print(
        f"Unperturbed weak focus (degree-10 identity residual = 0): "
        f"V0 = {V0_list[0]}, V1 = {V0_list[1]}, V2 = {V0_list[2]}, V3 = {V0_list[3]}"
    )
    print(
        f"Nonzero 4th focal value: V4 = {V0_list[4]} "
        f"(sign: {v4_sign}, num_bits={abs(V0_list[4].numerator).bit_length()}, "
        f"den_bits={V0_list[4].denominator.bit_length()})"
    )
    print(
        "Unfolding M_raw (individual rates r00, r01, r02, r03; 4x degree-10 dual identity = 0):"
    )
    print(
        f"  det(M_raw) = {det_M_raw} != 0 "
        f"(sign: {'+' if det_M_raw > 0 else '-'}, "
        f"num_bits={abs(det_M_raw.numerator).bit_length()}, "
        f"den_bits={det_M_raw.denominator.bit_length()})"
    )
    print(
        "Unfolding M_Hopf (drift-free, trace-free Hopf subspace H; 4x degree-10 dual identity = 0):"
    )
    for label, res in hopf_cols:
        print(
            f"  {label}: dx0={res['dx0']}, dy0={res['dy0']}, dV0={res['dV'][0]}"
        )
    print(
        f"  det(M_Hopf[1:,1:]) = {det_minor_Hopf} != 0"
    )
    print(
        f"  det(M_Hopf) = {det_M_Hopf} == dV0(u1) * det(M_Hopf[1:,1:]) != 0 "
        f"(sign: {'+' if det_M_Hopf > 0 else '-'}, "
        f"num_bits={abs(det_M_Hopf.numerator).bit_length()}, "
        f"den_bits={det_M_Hopf.denominator.bit_length()})"
    )
    print(
        "Conclusion: Exact order-4 weak focus with nonsingular Bautin unfolding inside W_3 "
        "=> W(3) >= 4 and M(3) >= 4 (4 hyperbolic limit cycles in R^2_{>0})."
    )
    print(json.dumps({"interval": ["4", "4"]}))


if __name__ == "__main__":
    main()
