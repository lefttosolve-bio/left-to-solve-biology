"""Sharp attractive-cycle threshold for Boolean AND maps."""

from collections import Counter
from functools import reduce
from itertools import product
from math import factorial, prod
from operator import and_, or_
import json

LIMIT = 12
ALL = (1 << LIMIT) - 1


def normalize(events):
    words = []
    for t in range(len(events)):
        names = {}
        word = []
        for v in events[t:] + events[:t]:
            j = names.setdefault(abs(v), len(names) + 1)
            word.append(j if v > 0 else -j)
        words.append(tuple(word))
    return min(words)


def local_obstruction(required, ones, zeros, origin):
    # Walk backwards through required arcs. Pack the consistent
    # assignments for all inputs except each predecessor into two masks.
    def visit(root, i, used, parity, hi, lo):
        incoming = required[i] & ~used
        while incoming:
            edge = incoming & -incoming
            incoming -= edge
            p = ones[i] & ~edge
            q = zeros[i] & ~edge
            if p & lo or q & hi:
                continue
            neg = parity ^ (not ((ones[i] ^ origin) & edge))
            if edge == root:
                if neg:
                    return True
            elif visit(root, edge.bit_length() - 1, used | edge, neg, hi | p, lo | q):
                return True
        return False

    for i in range(len(required)):
        root = 1 << i
        if visit(root, i, root - 1, False, 0, 0):
            return True
    return False


def enumerate_words(limit, gap):
    counts = Counter()
    complete = set()
    moves = []
    states = [0]

    # States are relative to the initial bits, which only become known
    # as each coordinate fires. Before is the OR of all preceding inputs.
    def visit(origin, ones, zeros, parents, before):
        size = len(ones)
        low = (1 << size) - 1
        z = states[-1]
        last = moves[-1] if moves else 0
        if len(moves) < gap:
            choices = [1 << size, -(1 << size)]
        elif len(moves) == gap:
            choices = [1]
        else:
            choices = []
            allowed = low
            for bit in moves[1-gap:]:
                allowed &= ~bit
            while allowed:
                choices.append(allowed & -allowed)
                allowed &= allowed - 1
            if size < limit:
                choices.extend((1 << size, -(1 << size)))

        for choice in choices:
            bit = abs(choice)
            nxt = z ^ bit
            if nxt and nxt in states:
                continue
            i = bit.bit_length() - 1
            start = origin | bit if choice < 0 else origin
            active = nxt ^ start
            a, b, need = ones.copy(), zeros.copy(), parents.copy()
            if i == size:
                need.append(0)
                if choice < 0 and moves:
                    # A first downward flip follows all-true past outputs.
                    a.append(0)
                    b.append(ALL & ~(before | bit))
                else:
                    a.append(None)
                    b.append(None)
            need[i] |= last
            if not nxt:
                need[0] |= bit
            counts['tried'] += 1
            if not extend_rows(states, start, active, a, b, need):
                continue
            if len(moves) >= gap and local_obstruction(need, a, b, start):
                continue
            counts['kept'] += 1
            moves.append(bit)
            if not nxt:
                events = tuple(v.bit_length() * (-1 if x & v else 1)
                               for v, x in zip(moves, (state ^ start for state in states)))
                complete.add(normalize(events))
                counts['closed'] += 1
            else:
                states.append(nxt)
                visit(start, a, b, need, before | z)
                states.pop()
            moves.pop()

    visit(0, [], [], [], 0)
    return complete, counts


def extend_rows(states, origin, active, ones, zeros, required):
    # Rows can only lose allowed literals once they have a true sample.
    # Recheck preceding false samples whenever the conjunction weakens.
    z = states[-1]
    for i, must in enumerate(required):
        bit = 1 << i
        p, q = ones[i], zeros[i]
        if active & bit:
            if p is None:
                p = q = ALL ^ bit
            elif not (p & ~z or q & z):
                if must & ~(p | q):
                    return False
                continue
            p &= z
            q &= ~z
            if must & ~(p | q):
                return False
            for t in range(len(states) - 1):
                if not ((states[t + 1] ^ origin) & bit):
                    x = states[t]
                    if not (p & ~x or q & x):
                        return False
            ones[i], zeros[i] = p, q
        elif p is not None:
            if must & ~(p | q) or not (p & ~z or q & z):
                return False
        else:
            assert not must
    return True


def trace(word):
    origin = 0
    for v in reversed(word):
        bit = 1 << (abs(v)-1)
        origin = (origin | bit) if v < 0 else (origin & ~bit)
    states = [origin]
    for v in word:
        bit = 1 << (abs(v)-1)
        assert bool(states[-1] & bit) == (v < 0)
        states.append(states[-1] ^ bit)
    assert states[-1] == origin and len(set(states[:-1])) == len(word)
    return states[:-1]


def row_options(s, i):
    on = [x for x, y in zip(s, s[1:]+s[:1]) if y & (1 << i)]
    off = set(s) - set(on)
    positive = reduce(and_, on) & ~(1 << i)
    negative = ALL & ~reduce(or_, on) & ~(1 << i)
    available = positive | negative
    masks = []
    v = available
    while v:
        if all((x ^ positive) & v for x in off):
            masks.append(v)
        v = (v-1) & available
    return positive, negative, masks


def negative_cycles(edges, neg):
    def extend(i, root, used, parity, path):
        left = edges[i] & ~used
        while left:
            v = left & -left
            left -= v
            sign = parity ^ bool(neg[i] & v)
            row = (i, v)
            if v == root:
                if sign:
                    yield path + [row]
            else:
                yield from extend(v.bit_length()-1, root, used | v, sign, path + [row])
    for i in range(len(edges)):
        yield from extend(i, 1 << i, (1 << i)-1, False, [])


def blockers(cycle, pos, neg, high, low):
    choices = set()
    for i,u in cycle:
        for j,v in cycle:
            both = pos[i] & neg[j] & high[i] & high[j] & ~(u | v)
            while both:
                bit = both & -both
                both -= bit
                choices.add(tuple((r,bit) for r in (i,j) if not low[r] & bit))
    return choices


def classify(word):
    states = trace(word)
    pos, neg, rows = zip(*(row_options(states, i) for i in range(LIMIT)))
    rows = list(rows)
    while all(rows):
        low = [reduce(and_, v) for v in rows]
        high = [reduce(or_, v) for v in rows]
        change = None
        for cycle in negative_cycles(low, neg):
            choices = blockers(cycle, pos, neg, high, low)
            if not choices:
                return None
            if () not in choices and len(choices) == 1:
                change, = choices
                break
        if change is None:
            # Demand a universal check for any domain left unresolved.
            for cycle in negative_cycles(high, neg):
                assert () in blockers(cycle, pos, neg, high, low)
            return [{(mask & p, mask & q) for mask in options}
                    for p, q, options in zip(pos, neg, rows)]
        for i, bit in change:
            rows[i] = [m for m in rows[i] if m & bit]
    return None


def family():
    # Bit positions 3i,3i+1,3i+2 correspond to x_i, a_i, b_i.
    x = [1 << (3*i) for i in range(4)]
    a = [2*v for v in x]
    b = [4*v for v in x]
    rows = []
    word = []
    for i in range(4):
        j, k = (i + 1) % 4, (i + 2) % 4
        rows.append({(0, a[k] | b[k])})
        rows.append({(x[i], b[j] | a[k] | z) for z in (0, b[k])})
        rows.append({(a[i] | u, x[k] | v | w)
                     for u, v, w in product((0, x[i]), (0, a[k]), (0, b[k]))})
        word.extend((3*i+1, 3*i+2, -(3*k+1), 3*i+3,
                     -(3*((i-1) % 4)+2), -(3*((i-1) % 4)+3)))
    return rows, tuple(word)


def relabel(pattern, word, rows):
    maps = set()
    for t in range(len(word)):
        order = {}
        for a, b in zip(pattern, word[t:] + word[:t]):
            i, j = abs(a)-1, abs(b)-1
            if (a > 0) != (b > 0) or order.setdefault(i, j) != j:
                break
        else:
            assert sorted(order.values()) == list(range(LIMIT))
            maps.add(tuple(order[i] for i in range(LIMIT)))
    assert len(maps) == 4
    for perm in maps:
        def image(mask):
            return sum(1 << j for i, j in enumerate(perm) if (mask >> i) & 1)
        yield [{(image(a), image(b)) for a, b in rows[j]}
               for j in sorted(range(LIMIT), key=perm.__getitem__)]


def check_family(rows, word):
    cycle = trace(word)
    assert len(cycle) == 24
    tables = []
    for i, options in enumerate(rows):
        line = []
        for p, q in options:
            assert not (p & q) and 0 < (p | q) <= ALL
            values = bytes((s & (p | q)) == p for s in range(ALL + 1))
            for x, y in zip(cycle, cycle[1:] + cycle[:1]):
                assert (x ^ y).bit_count() == 1
                assert values[x] == (y >> i) & 1
            line.append(values)
        tables.append(line)

    for x in range(ALL + 1):
        edges = [set() for _ in rows]
        can_fix = True
        for i, line in enumerate(tables):
            if not any(v[x] == (x >> i) & 1 for v in line):
                can_fix = False
            for j in range(LIMIT):
                bit = 1 << j
                for values in line:
                    diff = values[x | bit] - values[x & ~bit]
                    if diff:
                        edges[j].add((i, diff < 0))
        assert not can_fix
        for i in range(LIMIT):
            todo = [(i, False)]
            seen = set()
            while todo:
                j, parity = todo.pop()
                assert j != i or not parity
                if (j, parity) in seen:
                    continue
                seen.add((j, parity))
                todo.extend((k, parity ^ sign) for k, sign in edges[j])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    words = set()
    total = Counter()
    for d in range(2, LIMIT + 1):
        found, counts = enumerate_words(LIMIT, d)
        total.update(counts)
        words.update(found)
        print("gap", d, "tried", counts["tried"], "closed", counts["closed"],
              "patterns so far", len(words), flush=True)
    assert total['closed'] == 89 and len(words) == 47
    assert all(len(w) == 24 and set(map(abs, w)) == set(range(1, 13)) for w in words)
    families = []
    for w in sorted(words):
        data = classify(w)
        if data is not None:
            families.append((w, data))
    (pattern, data), = families
    rows, word = family()
    assert normalize(word) == pattern
    assert all(r == rows for r in relabel(pattern, word, data))
    check_family(rows, word)
    assert prod(map(len, rows)) == 65536
    necklaces = {min(a[t:]+a[:t] for t in range(4))
                 for a in product(range(16), repeat=4)}
    assert len(necklaces) == 16456
    print("Dimension", LIMIT, "cycle", trace(word), "maps per labelling", 65536)
    print("Isomorphism classes", len(necklaces), "labelled maps", factorial(12)*65536//4)
    print(json.dumps({"interval": ["11", "11"]}))


if __name__ == "__main__":
    main()
