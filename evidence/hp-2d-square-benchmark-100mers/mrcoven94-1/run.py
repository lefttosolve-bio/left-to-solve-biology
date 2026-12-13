"""Exact bounds for the maximum number of non-chain HH edges on Z^2."""
from functools import cache
from itertools import combinations
import json

seqs = [
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH",
    "PPPHHPPHHHHPPHHHPHHPHHPHHHHPPPPPPPPHHHHHHPPHHHHHHPPPPPPPPPHPHHPHHHHHHHHHHHPPHHHPHHPHPPHPHHHPPPPPPHHH",
]
moves = [
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU",
    "URRRDRUULLLURRRULLLURURDRUUURRRRDLDDDLUUULDDDDDDDDLDDRRUURRULLURRULLURRUUURDDDRUURDRDLDLDDDDDLUUUUU",
]

# The order is only a branching heuristic. Indices below are one-based.
orders = [
    [
        55, 56, 57, 58, 54, 59, 87, 86, 88, 89, 90, 8, 7, 9, 10, 98,
        97, 99, 100, 38, 37, 36, 39, 40, 41, 42, 43, 44, 45, 19, 18, 17,
        16, 20, 21, 22, 23, 24, 25, 26, 27, 33, 32, 53, 52, 51, 50, 49,
        48, 47, 46, 60, 61, 62, 63, 64, 65, 83, 82, 81, 80, 79, 78, 77,
    ],
    [
        17, 18, 19, 20, 21, 22, 23, 24, 16, 15, 14, 25, 26, 27, 83, 84,
        82, 81, 80, 79, 78, 77, 60, 59, 61, 62, 63, 64, 88, 87, 89, 90,
        91, 11, 10, 9, 8, 5, 4, 65, 66, 67, 68, 69, 70, 71, 72, 73,
        74, 98, 99, 100, 36, 37, 38, 39, 40, 41, 44, 45, 46, 47, 48, 49,
    ],
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def witness(s, steps):
    require(len(s) == 100 and set(s) == set("HP") and len(steps) == 99, "input")
    delta = dict(U=(0, 1), D=(0, -1), L=(-1, 0), R=(1, 0))
    xy = [(0, 0)]
    for step in steps:
        x, y = xy[-1]
        dx, dy = delta[step]
        require(abs(dx) + abs(dy) == 1, "non-unit step")
        xy.append((x + dx, y + dy))
    require(len(set(xy)) == 100, "intersection")
    contacts = sum(s[i] == s[j] == "H" and abs(x-u) + abs(y-v) == 1
                   for i, (x, y) in enumerate(xy)
                   for j, (u, v) in enumerate(xy[:max(0, i-1)]))
    return contacts, xy


def analyze(s, order):
    # Replace precisely the singleton P's. Spaces are chain ends.
    k = " " + "".join("Q" if s[i-1:i+2] == "HPH" else letter
                      for i, letter in enumerate(s)) + " "
    blocks = k.strip().replace("P", " ").split()
    require(min(map(len, blocks)) >= 2 and sum(map(len, blocks)) == 64, "blocks")
    require("QHQ" not in k and "PHP" not in k, "H types")
    require(sorted(order) == [i for i, x in enumerate(k) if x in "HQ"], "indices")
    # Domains 0..4 are H without P, Q itself, H needing Q, H needing
    # ordinary P, and H needing both. Add 5 for even chain indices.
    plan = []
    seen = set()
    for i in order:
        sides = k[i-1:i+2:2]
        if k[i] == "Q":
            kind = 1
        elif "Q" in sides:
            kind = 4 if "P" in sides else 2
        else:
            kind = 3 if "P" in sides else 0
        prev = i-1 if i-1 in seen else i+1 if i+1 in seen else 0
        plan.append((i, kind + (0 if i % 2 else 5), prev))
        seen.add(i)
    freq = [sum(kind == j for i, kind, prev in plan) for j in range(10)]
    return plan, freq


# A row has at most ten columns. The low bit denotes the leftmost column.
def row_dp(w, t):
    mask = (1 << w) - 1
    pop = [x.bit_count() for x in range(mask+1)]
    reverse = [int(f"{x:0{w}b}"[::-1], 2) for x in range(mask+1)]
    runs = [pop[x & ~(x << 1)] for x in range(mask+1)]
    # Bound the area strictly after a row with k H's, given d units left.
    area = [[max(j * min(w, k+d-j) for j in range(d+1))
             for d in range(t+1)] for k in range(w+1)]

    @cache
    def transitions(x):
        groups = [[] for _ in range(t+1)]
        for y, k in enumerate(pop):
            if x == y == 0:
                continue
            cost = runs[y] + pop[y & ~x]
            if cost > t:
                continue
            l, r = (y << 1) & mask, y >> 1
            ready = ~y & ((l & r) | ((l | r) & x))
            wait = ~y & (l | r | x) & ~ready
            interior = y & x & l & r
            groups[cost].append((y, k, interior, wait, ready))
        return [sorted(g, key=lambda e: -e[1]) for g in groups]

    @cache
    def options(x, n, d):
        out = []
        for cost, group in enumerate(transitions(x)):
            rem = d - cost
            if rem < 0 or w + area[w][rem] < n:
                break
            for y, k, i, f, ready in group:
                if k + area[k][rem] < n:
                    break
                if k <= n:
                    out.append((y, n-k, rem, i, f, ready))
        return out

    # Bit 64*q+i means exactly i more interior H's and at least q
    # further candidate sites. The two cases need at most nine sites.
    cap = (1 << 640) - 1

    @cache
    def solve(x, n, d, u, v):
        if n == 0:
            return 1
        z = 0
        for y, a, r, i, f, ready in options(x, n, d):
            shift = 64 * (pop[ready] + pop[y & v]) + pop[y & u]
            # The uncoloured suffix problem is invariant under reflection.
            if reverse[y] < y:
                y, i, f = reverse[y], reverse[i], reverse[f]
            z |= solve(y, a, r, i, f) << shift
        # Close downwards by 0..15 candidate sites before truncation.
        z |= z >> 64
        z |= z >> 128
        z |= z >> 256
        z |= z >> 512
        return z & cap

    def clear():
        solve.cache_clear()
        options.cache_clear()
        transitions.cache_clear()

    return solve, options, clear, reverse


def possible(bits, q, budget):
    return budget >= 0 and (bits >> (64*q)) & ((1 << (budget+1)) - 1)


def exclude_disconnected():
    # d is the least component half-perimeter of K. Every component
    # contains a block of at least two cells, hence d >= 3.
    for d in range(5, 11):
        require(d*d//4 + (20-d)**2//4 < 64, "area split")
    # With d=3 or 4 the removed component has at most four cells.
    # Its complement has H half-perimeter <=17 and needs B + Q >=33.
    solve, _, clear, _ = row_dp(8, 17)
    for n in range(51, 57):
        bits = solve(0, n, 17, 0, 0)
        for q in range(10):
            require(not possible(bits, q, n - (33-q)), "disconnected case")
    clear()


def layouts(n, freq, dp):
    solve, options, _, reverse = dp
    even = 341  # even x coordinates
    pop = [x.bit_count() for x in range(1024)]

    @cache
    def viable(x, left, d, u, v, q, budget):
        out = []
        for y, a, r, i, f, ready in options(x, left, d):
            interior = y & u
            extra = y & v
            need = max(0, q - pop[ready] - pop[extra])
            if pop[interior] > budget:
                continue
            if reverse[y] < y:
                suffix = solve(reverse[y], a, r, reverse[i], reverse[f])
            else:
                suffix = solve(y, a, r, i, f)
            if possible(suffix, need, budget - pop[interior]):
                # Colour 0 means even columns on NEW row y. Late scores
                # from x are in the opposite phase.
                q0 = pop[ready & even] + pop[extra & ~even]
                q1 = pop[ready & ~even] + pop[extra & even]
                out.append((y, a, r, i, f, pop[y & even], q0, q1,
                            pop[interior & ~even], pop[interior & even]))
        return out

    # Each tuple of edges is a shared subtree. None denotes failure.
    @cache
    def build(x, left, d, u, v, h, q0, q1, c0, c1, touch):
        if left == 0:
            return None if h or q0 or q1 or touch else ()
        edges = []
        for y, a, r, i, f, m, z0, z1, j0, j1 in viable(
                x, left, d, u, v, q0+q1, c0+c1):
            if j0 > c0 or j1 > c1 or not m <= h <= m+a:
                continue
            child = build(y, a, r, i, f, a-(h-m), max(0, q1-z1),
                          max(0, q0-z0), c1-j1, c0-j0, touch and not y & 1)
            if child is not None:
                edges.append((y, child))
        return tuple(edges) if edges else None

    # Odd and even sequence positions each contribute their H count,
    # singleton quota and allowed interior count. Try both phases.
    odd = (sum(freq[:5])-freq[1], freq[1], freq[0])
    even_chain = (sum(freq[5:])-freq[6], freq[6], freq[5])
    roots = []
    for (h, q0, c0), (_, q1, c1) in sorted({(odd, even_chain), (even_chain, odd)}):
        root = build(0, n, 20, 0, 0, h, q0, q1, c0, c1, True)
        if root is not None:
            roots.append(root)
    build.cache_clear()
    viable.cache_clear()
    return roots


# A zero padding bit separates consecutive rows. With odd stride 11,
# the parity of the bit index equals that of x+y.
GRID = sum(1023 << (11*y) for y in range(20))
BLACK = GRID & sum(1 << j for j in range(0, 220, 2))


def neighbors(x):
    return GRID & ((x << 1) | (x >> 1) | (x << 11) | (x >> 11))


ADJ = [neighbors(1 << j) for j in range(220)]


def twice(x):
    a, b, c, d = x << 1, x >> 1, x << 11, x >> 11
    return (a & b) | (c & d) | ((a | b) & (c | d))


def bits(x):
    while x:
        z = x & -x
        yield z
        x -= z


def embed(plan, domains, inside, odd_slack, even_slack, pins):
    # where[k] is the set of sites next to the placement of index k.
    where = [0] * 101

    def dfs(j, free, r, s):
        if j == len(plan):
            return True
        k, kind, prev = plan[j]
        m = domains[kind] & free
        if prev:
            m &= where[prev]
        if pins is not None:  # Only in the witness self-test.
            m &= pins[k]
        if (kind == 0 and not r) or (kind == 5 and not s):
            m &= inside
        while m:
            z = m & -m
            m -= z
            where[k] = ADJ[z.bit_length()-1]
            if dfs(j+1, free ^ z, r - (kind == 0 and not z & inside),
                   s - (kind == 5 and not z & inside)):
                return True
        return False

    return dfs(0, GRID, odd_slack, even_slack)


def survives(H, plan, freq, pins=None):
    a, b, c, d = H << 1, H >> 1, H << 11, H >> 11
    X = GRID & ~H & twice(H)
    inside = H & a & b & c & d
    three = ((a & b) & (c | d)) | ((c & d) & (a | b))
    q = freq[1] + freq[6]
    require(X.bit_count() >= q, "candidate count")
    for omitted in combinations(bits(X), X.bit_count() - q):
        Q = X - sum(omitted)
        # A candidate with exactly two H neighbors forces both.
        if H & twice(Q & ~three):
            continue
        near_q = H & neighbors(Q)
        K = H | Q
        exposed = H & ~((K << 1) & (K >> 1) & (K << 11) & (K >> 11))
        both = near_q & exposed & ~three
        masks = (H, Q, near_q, exposed, both)
        for odd in (BLACK, GRID ^ BLACK):
            if (H & odd).bit_count() != sum(freq[:5]) - freq[1]:
                continue
            if (Q & odd).bit_count() != freq[1]:
                continue
            domains = [m & odd for m in masks] + [m & ~odd for m in masks]
            r = freq[0] - (inside & odd).bit_count()
            s = freq[5] - (inside & ~odd).bit_count()
            if r < 0 or s < 0:
                continue
            # Types 2 and 3 must each leave space for type 4 of their own colour.
            if any(domains[base+j].bit_count() < freq[base+j] + freq[base+4]
                   for base in (0, 5) for j in (2, 3)):
                continue
            if any(domains[j].bit_count() < freq[j] for j in (4, 9)):
                continue
            if embed(plan, domains, inside, r, s, pins):
                return True
    return False


def positive_control(s, xy, plan, freq):
    core = {i: xy[i-1] for i, _, _ in plan}
    if max(x for x, y in core.values()) - min(x for x, y in core.values()) >= 10:
        core = {i: (y, x) for i, (x, y) in core.items()}
    x0 = min(x for x, y in core.values())
    y0 = min(y for x, y in core.values())
    pins = {i: 1 << (x-x0 + 11*(y-y0)) for i, (x, y) in core.items()}
    require(all(z & GRID for z in pins.values()), "witness extent")
    H = sum(z for i, z in pins.items() if s[i-1] == "H")
    require(survives(H, plan, freq, pins), "witness pruned")


def refute(n, plan, freq, dp):
    rev = [int(f"{x:010b}"[::-1], 2) for x in range(1024)]
    rows = []
    count = 0

    def visit(node, H, union):
        nonlocal count
        if not node:
            w = union.bit_length()
            if w > len(rows) or rows > rows[::-1]:
                return
            mirror = [rev[y] >> (10-w) for y in rows]
            if rows > mirror or rows > mirror[::-1]:
                return
            count += 1
            require(not survives(H, plan, freq), ("unresolved", n, rows.copy()))
            return
        shift = 11 * len(rows)
        for y, child in node:
            rows.append(y)
            visit(child, H | (y << shift), union | y)
            rows.pop()

    for root in layouts(n, freq, dp):
        visit(root, 0, 0)
    require(count > 0, "unexpected empty search")
    return count


def main():
    exclude_disconnected()
    dp = row_dp(10, 20)
    for j, name in enumerate(("S100a", "S100b")):
        s = seqs[j]
        n = s.count("H")
        bonded = sum(u == v == "H" for u, v in zip(s, s[1:]))
        require((n, bonded) == (55+j, 39), "perimeter constants")
        lo, xy = witness(s, moves[j])
        require(lo == 48 + 2*j, "contacts")
        plan, freq = analyze(s, orders[j])
        required_boundary = n - freq[0] - freq[5]
        singletons = freq[1] + freq[6]
        require(singletons <= 9 and required_boundary + singletons >= 37,
                "disconnected thresholds")
        positive_control(s, xy, plan, freq)
        count = refute(n, plan, freq, dp)
        hi = 2*n - bonded - 21
        print(name, moves[j], "contacts", lo, "layouts", count, "upper", hi,
              flush=True)
    _, _, clear, _ = dp
    clear()
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
