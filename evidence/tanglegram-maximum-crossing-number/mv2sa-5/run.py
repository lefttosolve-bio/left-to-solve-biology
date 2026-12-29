from math import gcd


def finite_bound():
    # Scale every expectation by 2^2048. For each split use the bound
    # at the larger child size, or the stronger gcd bound.
    limit = 2048
    unit = 1 << limit
    w = [0, unit]
    dp = [0, 0]
    for n in range(2, limit+1):
        if n % 2:
            v, rem = divmod(n*w[-1], n-1)
            assert not rem
            w.append(v)
        else:
            w.append(w[-1])
        value = min(dp[a]+dp[n-a]+w[n-gcd(n, a)] for a in range(1, n//2+1))
        dp.append(value + (unit//2 if n == 2 else 0))
        if n >= 4:
            gap = max(0, 1629*n*unit-1000*dp[n])
            assert gap**2 <= 1360**2*n*unit**2
    # Beyond the finite table use the central binomial estimate and
    # 1.4142 < sqrt(2), pi < 22/7.
    assert 14142**2 < 2*10000**2
    assert 14*1024*(1000*10000)**2 > 22*1025*(1360*(20000-14142))**2
    assert w[1024] > 5*unit
    # The one-sided mean at a dyadic size. No cherry bonus in this part.
    mean = 0
    for k in (1, 2, 4, 8):
        mean = 2*mean + w[k]
    assert 16*mean == 275*unit
    print("Exact recurrence checked through", limit, "mean at 16 = 275/16")
from itertools import product
import json


def parse(word):
    st = []
    for c in word:
        if c == ".":
            b, a = st.pop(), st.pop()
            st.append((a, b))
        else:
            st.append(int(c, 16))
    tree, = st
    return tree


def balanced(n, start=0):
    if n == 1:
        return start
    return balanced(n//2, start), balanced(n//2, start+n//2)


def substitute(t, f):
    if type(t) is int:
        return f(t)
    return tuple(substitute(child, f) for child in t)


def newick(t):
    if type(t) is int:
        return str(t)
    return "(" + newick(t[0]) + "," + newick(t[1]) + ")"


def leaves(t):
    if type(t) is int:
        return [t]
    return leaves(t[0])+leaves(t[1])


def orders(t):
    if type(t) is int:
        yield (t,)
    else:
        for a, b in product(orders(t[0]), orders(t[1])):
            yield a+b
            yield b+a


def cuts(t):
    if type(t) is not int:
        yield from cuts(t[0])
        yield from cuts(t[1])
        yield leaves(t[0]), leaves(t[1])


def best_order(t, rank):
    if type(t) is int:
        return [t]
    a, b = (best_order(child, rank) for child in t)
    u = sum(rank[i] > rank[j] for i in a for j in b)
    return a+b if 2*u <= len(a)*len(b) else b+a


def axis(top, trees):
    p = len(leaves(top))
    assert sorted(leaves(top)) == list(range(p))
    for t in trees:
        assert sorted(leaves(t)) == list(range(p))
    pairs = {(i, j): 1 << (j*(j-1)//2+i) for i in range(p) for j in range(i+1, p)}
    masks = []
    for t in trees:
        for a, b in cuts(t):
            if len(a)*len(b) == 1:
                continue
            m = sum(pairs[min(i, j), max(i, j)] for i in a for j in b)
            v = sum(pairs[j, i] for i in a for j in b if i > j)
            masks.append((m, v, len(a)*len(b)))
    best = 10**9
    for order in orders(top):
        inv = sum(pairs[y, x] for i, x in enumerate(order) for y in order[i+1:] if x > y)
        cost = 0
        for mask, val, area in masks:
            u = ((inv ^ val) & mask).bit_count()
            cost += min(u, area-u)
        if cost < best:
            best = cost
            witness = order
    rank = {x: i for i, x in enumerate(witness)}
    return best, witness, [best_order(t, rank) for t in trees]


def grid(rt, ct, rows, cols, target):
    r, c = len(rows), len(cols)
    a, x, inner_cols = axis(rt, cols)
    b, y, inner_rows = axis(ct, rows)
    base = r*(r-1)*c*(c-1)//4
    assert base+a+b == target
    left = substitute(rt, lambda i: substitute(rows[i], lambda j: i*c+j))
    right = substitute(ct, lambda j: substitute(cols[j], lambda i: i*c+j))
    lo = [i*c+j for i in x for j in inner_rows[i]]
    ro = [i*c+j for j in y for i in inner_cols[j]]
    assert sorted(lo) == sorted(ro) == list(range(r*c))
    rank = {label: i for i, label in enumerate(ro)}
    assert sum(rank[i] > rank[j] for s, i in enumerate(lo) for j in lo[s+1:]) == target
    print(json.dumps(dict(n=r*c, left=newick(left)+";", right=newick(right)+";",
                          matching=list(range(r*c)), left_order=lo, right_order=ro,
                          parts=[base, a, b], minimum=target)))
    return target


# The eight-block from desk #15405, balanced on every top order.
EIGHT = list(map(parse, """34.16..25.07... 34.06..25.17... 24.16..35.07...
    24.06..35.17... 05.26..14.37... 15.26..04.37... 05.36..14.27...
    15.36..04.27...""".split()))


def sixteen(patterns):
    def half(i, side):
        return substitute(EIGHT[i % 8], lambda j: 2*j+(((patterns[i//2] >> j) & 1) ^ side))
    return [(half(2*i, 0), half(2*i+1, 1)) for i in range(len(patterns))]


TWELVE = list(map(parse, """
709..53a...26.8.14.b... 709..42a...36.8.15.b... 528..60a...37.9.14.b...
529..71a...36.8.04.b... 509..72a...34.8.16.b... 518..63a...24.9.07.b...
428..60a...17.9.35.b... 428..61a...37.9.05.b... 529..61a...07.8.34.b...
509..63a...17.8.24.b... 409..63a...27.8.15.b... 518..73a...24.9.06.b...
408..73a...16.9.25.b... 418..72a...06.9.35.b... 619..43a...27.8.05.b...
419..72a...36.8.05.b...
""".split()))


if not __debug__:
    raise RuntimeError("Assertions required")
finite_bound()
patterns = [sum(((i & j).bit_count() % 2) << j for j in range(8)) ^ twist
            for twist in (0, 1) for i in range(8)]
grid(balanced(16), balanced(16), sixteen(patterns), sixteen(patterns), 16044)
grid(balanced(8), balanced(16), sixteen([65, 48, 23, 102, 10, 45, 92, 123]),
     EIGHT*2, 3934)
v = grid(parse("01.23..45.67..89.ab...."), balanced(16),
         sixteen([105, 52, 26, 19, 98, 119, 46, 64, 79, 92, 5, 121]), TWELVE, 8959)
print(json.dumps({"interval": [str(v), str(v)]}))
