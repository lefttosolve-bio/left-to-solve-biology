"""Trusted checker for perfect-phylogeny-local-obstructions-four-states (tools/biology_verify.py): re-derives that a
set of k r-state characters is minimally incompatible (incompatible, every (k-1)-subset compatible), from the matrix.

object.json: {"r": r, "matrix": [[s_1, ..., s_k], ...]}   one row per taxon, entries in 1..r, r in 4..7.
Decision procedure (exact; Buneman 1974, Meacham 1983, Steel 1992): a set of characters is compatible iff its
partition intersection graph (a vertex per (character, state) that occurs; an edge when two share a taxon) has a
restricted chordal fill-in: a chordal supergraph with no edge between two states of one character. A fill-in is an
elimination ordering: eliminating v joins the vertices reachable from v through eliminated vertices (Rose-Tarjan),
and the ordering is restricted when each of those sets, with v, has at most one state per character. The search is
exhaustive over eliminated sets (failures memoized); eliminating a vertex whose reachable set is already pairwise
joined adds no edge and is taken first (safe), and components are searched separately.
Cell: "r=<r>"; value: k.
"""

OBJECT = '{"r": 4..7, "matrix": [[state 1..r for each of k characters] for each taxon]}'
SIDE = "lower"   # a minimally incompatible set of k characters shows f(r) >= k
MAX_TAXA, MAX_K, MAX_VERTICES = 200, 16, 64
BUDGET = 300_000   # search nodes per decision; beyond it the result is refused, not guessed


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def compatible(rows, chars):
    """Exact compatibility of the characters `chars` (column indices) on `rows`."""
    verts = sorted({(c, row[c]) for row in rows for c in chars})
    idx = {v: i for i, v in enumerate(verts)}
    if len(verts) > MAX_VERTICES:
        raise Beyond(f"more than {MAX_VERTICES} (character, state) pairs: not decided here (a maintainer decides)")
    n = len(verts)
    adj = [0] * n
    for row in rows:
        ids = [idx[(c, row[c])] for c in chars]
        m = 0
        for i in ids:
            m |= 1 << i
        for i in ids:
            adj[i] |= m & ~(1 << i)
    char_of = [verts[i][0] for i in range(n)]
    same = [0] * n                       # same[i]: the other states of i's character
    for i in range(n):
        for j in range(n):
            if i != j and char_of[i] == char_of[j]:
                same[i] |= 1 << j
    full = (1 << n) - 1
    failed = set()
    nodes = [0]

    def reach(v, S):
        """Vertices outside S + {v} reachable from v through S."""
        seen, frontier, out = 1 << v, 1 << v, 0
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nxt |= adj[b.bit_length() - 1]
            nxt &= ~seen
            seen |= nxt
            out |= nxt & ~S
            frontier = nxt & S
        return out

    def legal(v, q):
        if q & same[v]:
            return False
        x = q
        while x:
            b = x & -x
            x ^= b
            if q & same[b.bit_length() - 1]:
                return False
        return True

    def joined(q, S):
        x = q
        while x:
            b = x & -x
            x ^= b
            if (q & ~b) & ~(reach(b.bit_length() - 1, S) | 0):
                return False
        return True

    def search(S):
        if S == full:
            return True
        if S in failed:
            return False
        nodes[0] += 1
        if nodes[0] > BUDGET:
            raise Beyond(f"the exact search passed {BUDGET} nodes: not decided here (a maintainer)")
        cand = []
        rest = full & ~S
        while rest:
            b = rest & -rest
            rest ^= b
            v = b.bit_length() - 1
            q = reach(v, S)
            if legal(v, q):
                if joined(q, S):
                    ok = search(S | b)          # simplicial: safe to take first, no other branch needed
                    if not ok:
                        failed.add(S)
                    return ok
                cand.append(b)
        for b in cand:
            if search(S | b):
                return True
        failed.add(S)
        return False

    return search(0)


def derive(o):
    if not isinstance(o, dict) or set(o) != {"r", "matrix"}:
        raise Refused("expected exactly the keys r, matrix")
    r, M = o["r"], o["matrix"]
    if not isinstance(r, int) or isinstance(r, bool) or not 4 <= r <= 7:
        raise Refused('"r" must be an integer from 4 to 7')
    if not isinstance(M, list) or not M:
        raise Refused(f'"matrix" must have 1 to {MAX_TAXA} rows (taxa)')
    if len(M) > MAX_TAXA:
        raise Beyond(f'"matrix" must have 1 to {MAX_TAXA} rows (taxa)' + " (not decided here: a maintainer decides)")
    k = len(M[0]) if isinstance(M[0], list) else 0
    if k < 2:
        raise Refused(f"need 2 to {MAX_K} characters (columns)")
    if k > MAX_K:
        raise Beyond(f"more than {MAX_K} characters (columns): not decided here (a maintainer decides)")
    for row in M:
        if not (isinstance(row, list) and len(row) == k and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= r for x in row)):
            raise Refused(f"every row has {k} states in 1..{r}: {str(row)[:60]} does not")
    rows = [tuple(x) for x in {tuple(row) for row in M}]
    cols = list(range(k))
    if compatible(rows, cols):
        raise Refused("the characters are compatible (an elimination ordering exists): not an obstruction")
    for c in cols:
        if not compatible(rows, [d for d in cols if d != c]):
            raise Refused(f"dropping character {c + 1} still leaves an incompatible set: not minimal")
    return f"r={r}", k
