"""Exact tanglegram witnesses, the 7 x 16 grid optimum and a seven-label formula."""

import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, gcd


def check(value):
    if not value:
        raise ArithmeticError("certificate check failed")


def leaves(t):
    if isinstance(t, int):
        return (t,)
    return leaves(t[0]) + leaves(t[1])


def parse(word, n):
    stack = []
    for c in word:
        if c == ".":
            b, a = stack.pop(), stack.pop()
            stack.append((a, b))
        else:
            stack.append(int(c, 16))
    check(len(stack) == 1 and sorted(leaves(stack[0])) == list(range(n)))
    return stack[0]


def replace(t, images):
    if isinstance(t, int):
        return images[t]
    return (replace(t[0], images), replace(t[1], images))


def newick(t):
    if isinstance(t, int):
        return str(t)
    return "(" + newick(t[0]) + "," + newick(t[1]) + ")"


def layouts(t, fixed=False):
    # The first child varies fastest, then the second, then this node's flip.
    if isinstance(t, int):
        yield (t,)
        return
    left, right = [tuple(layouts(child)) for child in t]
    for flip in range(1 if fixed else 2):
        for b in right:
            for a in left:
                yield b + a if flip else a + b


def splits(t):
    if not isinstance(t, int):
        yield from splits(t[0])
        yield from splits(t[1])
        yield leaves(t[0]), leaves(t[1])


def reversed_pairs(rank, a, b):
    return sum(rank[x] > rank[y] for x in a for y in b)


def orient(t, rank):
    if isinstance(t, int):
        return (t,)
    a, b = (orient(child, rank) for child in t)
    return b + a if 2 * reversed_pairs(rank, a, b) > len(a) * len(b) else a + b


def inversions(a, b):
    check(len(a) == len(set(a)) == len(b) and set(a) == set(b))
    rank = {x: i for i, x in enumerate(b)}
    return sum(rank[x] > rank[y] for i, x in enumerate(a) for y in a[i + 1:])


def axis(top, grafts):
    n = len(leaves(top))
    for t in [top, *grafts]:
        check(sorted(leaves(t)) == list(range(n)))
    cuts = [cut for t in grafts for cut in splits(t)]
    best = -1
    for count, order in enumerate(layouts(top, fixed=True), 1):
        rank = {x: i for i, x in enumerate(order)}
        total = sum(abs(len(a) * len(b) - 2 * reversed_pairs(rank, a, b))
                    for a, b in cuts)
        if total > best:
            best, opt, opt_rank = total, order, rank
    check(count == 2 ** (n - 2))
    orders = [orient(t, opt_rank) for t in grafts]
    cost = sum(inversions(opt, g) for g in orders)
    check(2 * cost + best == len(grafts) * comb(n, 2))
    return best, cost, opt, orders


def grid(row_top, col_top, row_grafts, col_grafts, expected):
    p, k = len(row_grafts), len(col_grafts)
    check(len(leaves(row_top)) == p and len(leaves(col_top)) == k)
    a, same_col, rows, col_orders = axis(row_top, col_grafts)
    b, same_row, cols, row_orders = axis(col_top, row_grafts)
    rect = comb(p, 2) * comb(k, 2)
    value = rect + same_col + same_row
    check((a, b, value) == expected)
    check(2 * value + a + b == comb(p*k, 2))
    row_ids = [[i*k + j for j in range(k)] for i in range(p)]
    col_ids = list(zip(*row_ids))
    left = replace(row_top, [replace(t, v) for t, v in zip(row_grafts, row_ids)])
    right = replace(col_top, [replace(t, v) for t, v in zip(col_grafts, col_ids)])
    ids = list(range(p*k))
    check(sorted(leaves(left)) == sorted(leaves(right)) == ids)
    x = [i*k + j for i in rows for j in row_orders[i]]
    y = [i*k + j for j in cols for i in col_orders[j]]
    check(inversions(x, y) == value)
    print(json.dumps(dict(n=p*k, L=newick(left)+";", R=newick(right)+";",
                          matching=[[u, u] for u in ids], left_order=x, right_order=y,
                          rectangles=rect, same_column=same_col, same_row=same_row,
                          worst_agreements=[a, b], minimum=value)))
    return value


def trees(n, words):
    return [parse(word, n) for word in words.split()]


TOP8 = parse("01.23..45.67...", 8)
TOP7 = parse("012..34.56...", 7)


def example104():
    top13 = parse("01.23..45.67..89.abc.....", 13)
    rows = trees(13, """
        c2.5.91.7..b60..a3.4.8... c3.6.90.4..b2.5.a81.7....
        c92.4..a0.7..b1.6.83.5... c1.6.842...b50..9.a3.7...
        c40..b2.6.8..a3.7.91.5... c61..8.a53...b40..92.7...
        c3.6.a91.4...b50..82.7... c92.6..b0.5..a43..81.7...
    """)
    cols = trees(8, """
        70.52..63.41... 72.40..63.51... 71.53..60.42... 73.40..62.51...
        73.50..62.41... 73.41..60.52... 71.52..60.43... 71.52..60.43...
        72.40..61.53... 70.53..62.41... 72.41..63.50... 71.53..62.40...
        70.52..61.43...
    """)
    return grid(TOP8, top13, rows, cols, (100, 136, 2560))


def example112():
    # Choosing a different seven-leaf shape here saves two units of agreement.
    top7 = parse("01.23.456....", 7)
    cols = trees(7, """
        641.3..50.2.. 6430...521... 61.3.50.2.4.. 6431...50.2..
        61.3.540.2... 621..540.3... 640.2..51.3.. 6421...530...
        640.3..51.2.. 621..540.3... 60.2.541.3... 640.2..51.3..
        630..541.2... 60.2.541.3... 60.3.51.2.4.. 6421...50.3..
    """)
    top16 = replace(TOP8, [(2*j, 2*j+1) for j in range(8)])
    halves = trees(8, """
        71.42..60.53... 71.53..62.40... 71.52..63.40... 71.53..60.42...
        71.43..62.50... 73.41..62.50... 72.50..61.43... 70.43..62.51...
        70.43..62.51... 71.52..60.43... 72.41..63.50... 73.50..62.41...
        70.42..63.51... 70.42..63.51...
    """)
    rows = []
    for i in range(7):
        first = [2*j + ((i & j).bit_count() % 2) for j in range(8)]
        rows.append((replace(halves[2*i], first),
                     replace(halves[2*i+1], [x ^ 1 for x in first])))
    check(axis(TOP8, halves)[0] == 106)
    return grid(top7, top16, rows, cols, (118, 124, 2987))


# Seven labels. Profiles use the 32 orders with fixed top root.
@cache
def shapes(n):
    if n == 1:
        return ("x",)
    return tuple(a + b + "." for i in range(1, n//2 + 1)
                 for a in shapes(i) for b in shapes(n-i)
                 if 2*i < n or a <= b)


def profiles(top):
    ranks = [{x: i for i, x in enumerate(o)} for o in layouts(top, fixed=True)]
    check(len(ranks) == 32)

    @cache
    def visit(s):
        if len(s) == 1:
            return {(0,) * 32}
        out = set()
        # The smallest label belongs to child a, avoiding mirror duplicates.
        for mask in range((1 << (len(s) - 1)) - 1):
            a = s[:1] + tuple(x for i, x in enumerate(s[1:]) if mask >> i & 1)
            b = tuple(x for x in s if x not in a)
            field = tuple(abs(len(a)*len(b) - 2*reversed_pairs(r, a, b)) for r in ranks)
            for u, v in product(visit(a), visit(b)):
                out.add(tuple(x+y+z for x, y, z in zip(u, v, field)))
        return out

    result = visit(tuple(range(7)))
    visit.cache_clear()
    return result


def four_grafts(P):
    # On the two shapes with minimum 236, a cap of 30 leaves 16 units
    # above 4*236. At most one graft can have sum greater than 236.
    best = [u for u in P if sum(u) == 236]
    check(all(sum(u) == 236 or sum(u) >= 248 for u in P))
    last = [u for u in P if sum(u) <= 252]
    ok = [[sum(1 << j for j, u in enumerate(last) if u[i] + s <= 30)
           for s in range(31)] for i in range(32)]
    for a, b, c in combinations_with_replacement(best, 3):
        possible = (1 << len(last)) - 1
        for i, (x, y, z) in enumerate(zip(a, b, c)):
            s = x + y + z
            possible &= ok[i][s] if s <= 30 else 0
            if not possible:
                break
        check(not possible)


def projection(base):
    """Find additive coordinates in which every minimum-weight row vanishes.

    Column operations only find useful linear tests. The verification below
    checks the required property directly on all base rows.
    """
    mod = 1 << 64
    rows = [(1,) + u for u in sorted(base)]
    forms = [[int(i == j) for j in range(33)] for i in range(33)]
    # Each column contains its 33 coefficients followed by its row evaluations.
    cols = [a + list(b) for a, b in zip(forms, zip(*rows))]
    tests = []
    combined = [0]*33
    while cols:
        d, i, j = min((gcd(v, mod), i, j) for j, col in enumerate(cols)
                      for i, v in enumerate(col[33:], 33))
        if d == mod:
            # One linear combination of all remaining tests is sufficient.
            for col in cols:
                combined = [(1000003*x + y) % mod for x, y in zip(combined, col)]
            tests.append((mod, combined))
            break
        col = cols.pop(j)
        unit = pow(col[i]//d, -1, mod)
        col = [(x*unit) % mod for x in col]
        if d > 1:
            tests.append((d, col[:33]))
        for j, other in enumerate(cols):
            q = other[i]//d
            cols[j] = [(x - q*y) % mod for x, y in zip(other, col)]

    # A zero guard bit after each field allows componentwise modular addition.
    mask = gap = 0
    for d, _ in tests:
        mask = mask*(2*d) + d-1
        gap = gap*(2*d) + d

    def encode(row):
        check(len(row) == 33)
        value = 0
        for d, coeff in tests:
            value = value*(2*d) + sum(x*y for x, y in zip(row, coeff)) % d
        return value

    check(all(encode(row) == 0 for row in rows))
    return encode, mask, gap


def smaller_sums(terms, limit, mask):
    """All projected sums for each cost at most limit. Repetition is allowed."""
    sums = [set() for _ in range(limit+1)]
    sums[0].add(0)
    for cost, group in sorted(terms.items()):
        for value in group:
            for j in range(cost, limit+1):
                sums[j].update((a+value) & mask for a in sums[j-cost])
    return sums


def reachable(cost, goal, terms, sums, mask, gap):
    limit = len(sums)-1
    if cost <= limit:
        return goal in sums[cost]
    # Two parts of cost <= limit, with at most one extra term between them.
    for d, middle in [(0, (0,)), *terms.items()]:
        if d > cost or 0 < d <= 2*limit-cost:
            continue  # A sufficiently small middle term fits in the cheaper part.
        for a in range(max(0, cost-d-limit), (cost-d)//2 + 1):
            b = cost-d-a
            left, right = sorted((sums[a], sums[b]), key=len)
            if not left:
                continue
            for m in middle:
                target = ((goal + gap - m) & mask) + gap
                if any(((target-x) & mask) in right for x in left):
                    return True
    return False


def bitrow(u):
    return sum(((v-1)//2 % 2) << i for i, v in enumerate(u))


def cheapest(changes, budget):
    # Minimum excess cost of each reachable XOR, ignoring the graft count.
    dist = {0: 0}
    pending = [0]
    while pending:
        s = pending.pop()
        for flip, price in changes.items():
            t, value = s ^ flip, dist[s] + price
            if value < dist.get(t, budget+1):
                dist[t] = value
                pending.append(t)
    return dist


BLOCK = (0, 11, 16, 25, 32, 41, 46, 55, 60, 69, 76, 85)


def bound(k, special):
    q, r = divmod(k, 12)
    if not special and k in (11, 16):
        return {11: 83, 16: 118}[k]
    return 88*q + BLOCK[r]


def exclude(P, special):
    if special:
        weight = tuple(5 if o[0] == 0 else 4 for o in layouts(TOP7, fixed=True))
    else:
        weight = (1,)*32

    def total(u):
        return sum(x*y for x, y in zip(weight, u))

    minimum = min(map(total, P))
    check((minimum == 1056) if special else (minimum >= 236))
    check(min(max(u) for u in P) >= 11)
    if not special and minimum == 236:
        four_grafts(P)
    cases = []
    for k in range(1, 13 if special else 57):
        if not special and k in (1, 4):
            continue  # Direct tests above or 4*minimum > 32*30.
        cap = bound(k, special)-2
        room = sum(weight)*cap - minimum*k
        if room >= 0:
            cases.append((k, cap, room))
    if not cases:
        return 0
    budget = max(room for k, cap, room in cases)
    base = sorted(u for u in P if total(u) == minimum)
    check(all(all(v % 2 == 1 for v in u) for u in P))
    encode, mask, gap = projection(base)
    if special:
        check(encode((12,) + (88,)*32) == 0)

    # Relative parity masks of the grafts, and positive-cost terms.
    ref = bitrow(base[0])
    changes, extra = {}, set()
    for u in P:
        cost = total(u)-minimum
        if cost <= budget:
            flip = bitrow(u) ^ ref
            changes[flip] = min(cost, changes.get(flip, budget+1))
            if cost:
                extra.add((cost, flip, encode((1,)+u)))
    dist = cheapest(changes, budget)
    # Table sizes only. Larger residuals are reduced in the loop below.
    limit, ceiling = (96, 192) if special else (20, 36)
    check(ceiling <= 2*limit)
    pending = set()
    for k, cap, room in cases:
        common = ref if k % 2 else 0
        if ((cap-k)//2) % 2:
            common ^= (1 << 32)-1
        for s, least in dist.items():
            forced = tuple(2*((s ^ common) >> i & 1) for i in range(32))
            rest = room-total(forced)
            if rest >= least:
                goal = encode((k,) + tuple(cap-x for x in forced))
                pending.add((rest, s, goal))

    # If a large remaining target requires a nonbase profile, remove one
    # in all possible ways. This limits the size of the tables below.
    goals = set()
    while pending:
        rest, s, goal = pending.pop()
        if rest <= ceiling:
            goals.add((rest, goal))
            continue
        check(dist[s] > 0)
        for cost, flip, z in extra:
            if cost + dist.get(s ^ flip, budget+1) <= rest:
                pending.add((rest-cost, s ^ flip, (goal + gap - z) & mask))

    terms = {}
    for cost, _, z in extra:
        if cost <= ceiling:
            terms.setdefault(cost, set()).add(z)
    for i, w in enumerate(weight):
        z = encode((0,)*(i+1) + (4,) + (0,)*(31-i))
        terms.setdefault(4*w, set()).add(z)
    sums = smaller_sums(terms, limit, mask)
    for cost, goal in goals:
        check(not reachable(cost, goal, terms, sums, mask, gap))
    return len(goals)


def seven():
    # Each upper bound minus two is at most 7/3 above the weighted mean.
    for k in range(1, 13):
        check((bound(k, True)-2) % 2 == k % 2)
        check(3*(bound(k, True)-2) - 22*k <= 7)
    counts = Counter()
    for code in shapes(7):
        labels = iter("0123456")
        t = parse("".join(next(labels) if x == "x" else x for x in code), 7)
        P = profiles(t)
        m = min(map(sum, P))
        counts[m] += 1
        check((m == 232) if t == TOP7 else (m == 236 or m > 240))
        goals = exclude(P, t == TOP7)
        print("top", code, "profiles", len(P), "minimum sum", m, "targets", goals)
    check(sum(counts.values()) == 11 and counts[232] == 1 and counts[236] == 2)
    blocks = {
        1: "62.40..51.3..",
        2: "05.24..16.3.. 03.16..24.5..",
        3: "62.31..50.4.. 62.4.50.31... 61.40..532...",
        6: """05.4.16.23... 06.14..25.3.. 05.13..26.4..
              03.5.14.26... 03.26..14.5.. 03.25..14.6..""",
        7: """62.30..541... 62.3.50.41... 60.42..531... 61.40..52.3..
              630..51.42... 641..50.32... 60.4.52.31...""",
        8: """06.24..15.3.. 06.23..15.4.. 04.5.16.23... 04.16..23.5..
              05.13..26.4.. 04.6.13.25... 03.25..16.4.. 04.15..23.6..""",
        9: """631..52.40... 62.3.50.41... 61.42..50.3.. 61.30..52.4..
              62.30..541... 62.31..50.4.. 630..52.41... 61.4.50.32... 60.41..532...""",
        12: """06.3.15.24... 06.14..25.3.. 04.26..15.3.. 05.14..26.3..
               04.5.13.26... 03.5.16.24... 05.24..13.6.. 03.16..25.4..
               04.6.13.25... 03.26..14.5.. 05.23..14.6.. 03.15..26.4.."""
    }
    # Some target bounds are attained by concatenating smaller blocks.
    for k in range(1, 13):
        parts = {4: [2, 2], 5: [2, 3], 10: [2, 8], 11: [2, 9]}.get(k, [k])
        grafts = trees(7, " ".join(blocks[i] for i in parts))
        check(len(grafts) == k and axis(TOP7, grafts)[0] <= bound(k, True))
    eleven = trees(7, """
        06.2.4.15.3.. 06.3.14.2.5.. 06.3.14.2.5.. 04.2.5.16.3..
        05.3.14.2.6.. 04.3.6.15.2.. 05.2.14.3.6.. 05.2.14.3.6..
        03.4.5.12.6.. 03.4.5.12.6.. 02.6.13.4.5..
    """)
    check(len(eleven) == 11 and axis(parse("01.23.456....", 7), eleven)[0] == bound(11, False))
    print("B(7,k) for k=1 through 24", [bound(k, False) for k in range(1, 25)])


def sixteen():
    # Lower bounds for the mean optimized agreement of a single graft.
    def mean(n, offset=0):
        return Fraction(sum(comb(n, i)*abs(offset+n-2*i) for i in range(n+1)), 2**n)

    F = [0, 0]
    for n in range(2, 17):
        options = [F[a] + F[n-a] + mean(n - gcd(n, a)) for a in range(1, n//2+1)]
        F.append(min(options))
        if n in (4, 8, 16):
            check(min(options[:-1]) >= F[n] + Fraction(1, 2))
            check(mean(n//2, 2) >= mean(n//2) + Fraction(1, 2))
    check((F[8], F[16]) == (Fraction(15, 2), Fraction(275, 16)))

    # Color a perfect top. Each state stores the red count and sorted nonzero
    # determinant magnitudes, with colors referring to the two graft children.
    states = {(0, ()), (1, ())}
    for m in [1, 2, 4, 8]:
        new = set()
        for (a, x), (b, y) in combinations_with_replacement(states, 2):
            field = (m*abs(a-b),) if a != b else ()
            new.add((a+b, tuple(sorted(x + y + field))))
        states = new

    def field_mean(coeffs):
        tally = Counter({0: 1})
        for c in coeffs:
            nxt = Counter()
            for x, count in tally.items():
                nxt[x+c] += count
                nxt[x-c] += count
            tally = nxt
        return Fraction(sum(abs(x)*count for x, count in tally.items()), 2**len(coeffs))

    bad = min(F[a] + F[16-a] + field_mean(s) for a, s in states
              if 0 < a < 16 and s != (1,)*8)
    check(bad - F[16] == Fraction(15, 8))
    check(bad + 6*F[16] > 122 and 7*mean(8) > 15)
    print("Sixteen-label mean bound", F[16], "nontransversal root bound", bad)


if __name__ == "__main__":
    example104()
    answer = example112()
    seven()
    sixteen()
    print(json.dumps({"interval": [str(answer), str(answer)]}))
