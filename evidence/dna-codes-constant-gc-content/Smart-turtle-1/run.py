from itertools import combinations, product
import json
from collections import Counter
if not __debug__:
    raise RuntimeError("Assertions are required.")


V = tuple(range(7))

def match(S):
    """All pairings, by choosing the partner of the least element."""
    if not S:
        yield ()
        return
    x = S[0]
    for j, y in enumerate(S[1:], 1):
        for t in match(S[1:j] + S[j + 1:]):
            yield (((x, y),) + t)

def factors():
    """Partition K7 edges into near-matchings indexed by the omitted row."""
    choices = {v: list(match(V[:v] + V[v + 1:])) for v in V if v != 2}

    def go(S, es, cols):
        if not S:
            yield cols
            return
        v = S[0]
        for m in choices[v]:
            if es.isdisjoint(m):
                yield from go(S[1:], es.union(m), cols + [(v, m)])
    yield from go(tuple(choices), {(0, 1), (3, 4), (5, 6)}, [])

def blocks(F):
    """Pick one same-class edge per column to make a 2-factor."""
    for sel in product(range(3), repeat=6):
        deg = [1, 1, 0, 0, 0, 0, 0]
        for (_, m), i in zip(F, sel):
            x, y = m[i]
            deg[x] += 1
            deg[y] += 1
        if deg != [2] * 7:
            continue
        cols = []
        for (v, m), i in zip(F, sel):
            c = [0] * 7
            c[v] = 1
            for j in range(3):
                a, b = m[(i + j) % 3]
                c[a] = c[b] = (0, 2, 3)[j]
            cols.append(tuple(c))
        yield cols

def layouts(C):
    """Pair remaining columns and choose labels forcing R(row 0) = row 1."""
    for pairs in match(tuple(range(6))):
        opts = []
        for i, j in pairs:
            u, v = (C[i], C[j])
            if (u[0] // 2, u[1] // 2) != (v[1] // 2, v[0] // 2):
                break
            options = []
            for s, t in product(range(2), repeat=2):
                w = tuple((x ^ (s if x < 2 else t) for x in v))
                if (w[0], w[1]) == (u[1], u[0]):
                    options.append((u, w))
            if not options:
                break
            opts.append(options)
        else:
            for z in product(*opts):
                yield tuple(zip((0,) * 7, (0, 0, 1, 2, 2, 3, 3), *sum(z, ())))

def R(x):
    return tuple((x[i ^ 1] for i in range(8)))

def ok(x, y):
    return sum((a == b for a, b in zip(x, y))) <= 2


def mul(a, x):
    # F_2[t] / (t^3 + t + 1), low bit is the constant coefficient.
    z = 0
    while a:
        if a & 1:
            z ^= x
        x = (x << 1) ^ (0b1011 if x & 4 else 0)
        a >>= 1
    return z

def gc_rc_witness():
    alphabet = "ATCG"
    positions = (0, 2, 4, 6, 7, 5, 3, 1)
    def word(a, b):
        return ''.join(alphabet[(mul(a, x) >> 1) ^ b ^ (x & 1)] for x in positions)
    def rc(s):
        return s[::-1].translate(str.maketrans("ATCG", "TAGC"))
    representatives = [word(a, b) for a in range(2, 8) for b in range(4)
                       if b < (b ^ (a >> 1))]
    closure = representatives + list(map(rc, representatives))
    assert len(representatives) == 12
    assert len(set(closure)) == 24
    assert all(len(s) == 8 and sum(c in 'GC' for c in s) == 4 for s in closure)
    assert all(rc(word(a, b)) == word(a, b ^ (a >> 1))
               for a in range(2, 8) for b in range(4))
    distances = [sum(x != y for x,y in zip(s,t)) for s,t in combinations(closure, 2)]
    assert sorted(distances) == [6]*240 + [8]*36
    return representatives


def upper():
    # In normalized coordinates, 0 and 1 are one class, 2 and 3 the other.
    # R swaps positions in each consecutive pair. Every remaining orbit
    # avoids label 0 at both positions of the distinguished pair.
    pool = [x for x in product(range(4), repeat=8)
            if x[0] != 0 and x[1] != 0 and sum(a < 2 for a in x) == 4
            and x < R(x) and ok(x, R(x))]
    count = Counter()
    for F in factors():
        count['factorizations'] += 1
        for C in blocks(F):
            count['class_assignments'] += 1
            for L in layouts(C):
                count['layouts'] += 1
                assert R(L[0]) == L[1]
                assert all(sum(a < 2 for a in x) == 4 for x in L)
                U = L + tuple(R(x) for x in L[2:])
                if not all(ok(x,y) for x,y in combinations(U,2)):
                    continue
                count['compatible_starts'] += 1
                assert len(set(U)) == 12 and set(map(R,U)) == set(U)
                candidates = [x for x in pool if all(ok(x,y) for y in U)]
                deg = [sum(ok(x,y) and ok(x,R(y)) for y in candidates if y != x)
                       for x in candidates]
                assert sorted(deg) == [0,1,1,2,2,3,3,4]
                assert sum(deg) == 16
                for triple in combinations(candidates, 3):
                    assert not all(ok(x,y) and ok(x,R(y))
                                   for x,y in combinations(triple,2))
    assert count == dict(factorizations=416, class_assignments=640,
                         layouts=1856, compatible_starts=16)
    print(json.dumps(count))
    return 12


words = gc_rc_witness()
print(json.dumps(dict(table='GC,RC', n=8, d=6, w=4, words=words)))
bound = upper()
assert len(words) == bound
print(json.dumps({'interval': [str(len(words)), str(bound)]}))
