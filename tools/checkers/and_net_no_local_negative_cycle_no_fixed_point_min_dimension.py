"""Trusted checker for and-net-no-local-negative-cycle-no-fixed-point-min-dimension (tools/biology_verify.py):
re-derives, over all 2^n states, that a submitted and-net has no fixed point and no local negative cycle.

object.json: {"n": n, "P": [[j, ...], ...], "N": [[j, ...], ...]}
  vertices 0..n-1; f_i(x) = prod_{j in P[i]} x_j * prod_{j in N[i]} (1 + x_j), P[i] and N[i] disjoint (loops allowed).
Checks, for every x in F_2^n: f(x) != x; and the local interaction graph G(f)(x) has no negative cycle. Flipping x_j
changes f_i exactly when j is a literal of f_i and every other literal of f_i holds at x; the arc j -> i is then
positive for j in P[i] and negative for j in N[i]. A signed digraph has no negative cycle iff, in every strongly
connected component, the vertices can be 2-coloured so that positive arcs join equal colours and negative arcs
different ones (a negative loop already fails).
Cell: none; value: n.
"""

OBJECT = '{"n": n, "P": [positive inputs of each f_i], "N": [negative inputs of each f_i]}'
SIDE = "upper"   # an and-net in dimension n with both properties shows d <= n
MAX_N = 12


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def sccs(n, out):
    """Tarjan's algorithm, iterative; returns the component id of every vertex."""
    index, low, comp, on, st, c, k = [None] * n, [0] * n, [None] * n, [False] * n, [], 0, 0
    for s in range(n):
        if index[s] is not None:
            continue
        work = [(s, 0)]
        index[s] = low[s] = k; k += 1; st.append(s); on[s] = True
        while work:
            v, i = work[-1]
            if i < len(out[v]):
                work[-1] = (v, i + 1)
                w = out[v][i][0]
                if index[w] is None:
                    index[w] = low[w] = k; k += 1; st.append(w); on[w] = True
                    work.append((w, 0))
                elif on[w]:
                    low[v] = min(low[v], index[w])
            else:
                work.pop()
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]], low[v])
                if low[v] == index[v]:
                    while True:
                        w = st.pop(); on[w] = False; comp[w] = c
                        if w == v:
                            break
                    c += 1
    return comp


def negative_cycle(n, arcs):
    """arcs: (j, i, sign) with sign +1/-1. True iff some cycle has negative sign."""
    out = [[] for _ in range(n)]
    for j, i, s in arcs:
        out[j].append((i, s))
    comp = sccs(n, out)
    colour = [None] * n
    for s in range(n):
        if colour[s] is not None:
            continue
        colour[s], stack = 1, [s]
        while stack:
            v = stack.pop()
            for w, sg in out[v]:
                if comp[w] != comp[v]:
                    continue
                want = colour[v] * sg
                if colour[w] is None:
                    colour[w] = want; stack.append(w)
                elif colour[w] != want:
                    return True
    return False


def derive(o):
    if not isinstance(o, dict) or set(o) != {"n", "P", "N"}:
        raise Refused("expected exactly the keys n, P, N")
    n, P, N = o["n"], o["P"], o["N"]
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise Refused(f'"n" must be an integer from 1 to {MAX_N}')
    if n > MAX_N:
        raise Beyond(f'"n" must be an integer from 1 to {MAX_N}' + " (not decided here: a maintainer decides)")
    if not (isinstance(P, list) and isinstance(N, list) and len(P) == n and len(N) == n):
        raise Refused(f'"P" and "N" must each be a list of {n} lists')
    lits = []
    for i in range(n):
        for L in (P[i], N[i]):
            if not (isinstance(L, list) and all(isinstance(j, int) and not isinstance(j, bool) and 0 <= j < n for j in L) and len(set(L)) == len(L)):
                raise Refused(f"inputs of f_{i} must be distinct vertices 0..{n - 1}")
        if set(P[i]) & set(N[i]):
            raise Refused(f"P[{i}] and N[{i}] overlap")
        lits.append([(j, 1) for j in P[i]] + [(j, 0) for j in N[i]])   # (variable, value that satisfies the literal)
    for x in range(1 << n):
        bits = [(x >> j) & 1 for j in range(n)]
        fx = [all(bits[j] == want for j, want in L) for L in lits]
        if all(int(fx[i]) == bits[i] for i in range(n)):
            raise Refused(f"fixed point at x = {''.join(map(str, bits))} (x_0 first)")
        arcs = []
        for i, L in enumerate(lits):
            false = [j for j, want in L if bits[j] != want]
            if len(false) > 1:
                continue
            for j, want in L:
                if not false or false == [j]:
                    arcs.append((j, i, 1 if want == 1 else -1))
        if negative_cycle(n, arcs):
            raise Refused(f"local negative cycle at x = {''.join(map(str, bits))} (x_0 first)")
    return None, n
