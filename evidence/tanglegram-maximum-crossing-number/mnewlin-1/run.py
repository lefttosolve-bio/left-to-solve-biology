# SPDX-License-Identifier: Apache-2.0
"""Single deletions from green87945-1 (#260). See README.md for the proof."""
import json

DEPTH = 13
N = 1 << DEPTH
# Shift spaces of the 8192-leaf matching by green87945, PR 260.
SHIFTS = {16: [9448, 18504, 63072, 61472], 32: [2120724770, 877711460]}


def require(condition):
    if not condition:
        raise ArithmeticError("certificate failed")


def columns(r):
    if r <= 8:
        return [2 * (j % (1 << (r - 1))) for j in range(4096 // r)]
    shifts = [0]
    for v in SHIFTS.get(r, []):
        shifts += [x ^ v for x in shifts]
    walsh = [sum((bin(i & j).count("1") % 2) << i for i in range(r))
             for j in range(r)]
    return [w ^ s for s in shifts for w in walsh]


tables = {r: columns(r) for r in [1, 2, 4, 8, 16, 32, 64]}


def partner(x):
    y = 0
    for t in range(DEPTH):
        k = DEPTH - 1 - t
        u, v = x >> (t + 1), y
        i, j = (u, v) if k <= t else (v, u)
        bit = (tables[1 << min(k, t)][j] >> i) & 1
        y = (y << 1) | (((x >> t) & 1) ^ bit)
    return y


def sign(b, i):
    return 1 - 2 * ((b >> i) & 1)


def dot(x, c, r):
    return r - 2 * bin(x ^ c).count("1")


def packed_search(rows, cols, free):
    # Each lane is 16 bits. Split the free positions between two lists.
    unit = sum(1 << (16 * j) for j in range(len(cols)))
    vectors = [sum(sign(c, i) << (16 * j) for j, c in enumerate(cols))
               for i in range(rows)]
    base = 128 * unit + sum(vectors)

    def halves(indices):
        pairs = [(0, 0)]
        for i in indices:
            pairs += [(mask | (1 << i), delta - 2 * vectors[i])
                      for mask, delta in pairs]
        return pairs

    high = halves(free[1::2])
    flag = unit << 7
    best, word = -1, None
    for a, left in halves(free[::2]):
        start = base + left
        for b, right in high:
            value = start + right
            neg = flag - (value & flag)
            one = neg >> 7
            absolute = ((value & (flag - unit)) ^ (neg - one)) + one
            total = absolute % 65535
            if total > best:
                best, word = total, a | b
    return best, word


def optimize(r):
    cols = tables[r]
    unique = set(cols)
    require(len(cols) * r == 4096 and 0 in unique)
    require(all(cols.count(c) * len(unique) == len(cols) for c in unique))
    require(all(c % 2 == 0 and 0 <= c < (1 << r) for c in cols))
    require(all((a ^ b) in unique for a in unique for b in unique))
    # Distinct row characters are orthogonal.
    patterns = [tuple((c >> i) & 1 for c in unique) for i in range(r)]
    require(len(set(patterns)) == r)
    if r == 64:
        best = 512  # Cauchy-Schwarz; attainment checked below
        word = sum(((((i & (i >> 1)) & 21) in (1, 4, 16, 21))) << i
                   for i in range(64))
    else:
        fixed = {32: [0, 1, 2, 3, 4, 5, 8, 16],
                 16: [0, 1, 2, 4, 8]}.get(r, list(range(r)))
        mask = sum(1 << i for i in fixed)
        orbit = unique | {c ^ ((1 << r) - 1) for c in unique}
        require(len({w & mask for w in orbit}) == 2 ** len(fixed))
        best, word = packed_search(r, cols, [i for i in range(r) if i not in fixed])
    require(sum(abs(dot(word, c, r)) for c in cols) == best)
    if r == 1:
        return best - 1, [1], [-1] + [1] * (len(cols) - 1)
    require(best > len(cols) or r == 2)
    # Translate a disagreeing column to index 0, then normalize row 0.
    shift = next(c for c in cols if sign(word, 0) * dot(word, c, r) <= 0)
    word ^= shift
    if word & 1:
        word ^= (1 << r) - 1
    x = [sign(word, i) for i in range(r)]
    y = [1 if dot(word, c, r) >= 0 else -1 for c in cols]
    y[0] = -1  # a zero dot product allows either sign
    require(x[0] == 1 and y[0] == -1)
    require(sum(dot(word, c, r) * s for c, s in zip(cols, y)) == best)
    return best + 1, x, y


def layout(signs, depth=0, prefix=0):
    if depth == DEPTH:
        return [prefix] if prefix else []
    a = layout(signs, depth + 1, 2 * prefix)
    b = layout(signs, depth + 1, 2 * prefix + 1)
    return a + b if signs[depth][prefix] == 1 else b + a


def newick(start, size):
    if size == 1:
        return str(start) if start else ""
    a = newick(start, size // 2)
    b = newick(start + size // 2, size // 2)
    return "(" + a + "," + b + ")" if a else b


def inversions(values):
    seen, result = 0, 0
    for x in values:
        result += bin(seen >> (x + 1)).count("1")
        seen |= 1 << x
    return result


def main():
    match = [partner(x) for x in range(N)]
    require(match[0] == 0 and sorted(match) == list(range(N)))
    opt = {r: optimize(r) for r in tables}
    left, right = {}, {}
    score = sum((s + 1) * (1 << (11 - s)) for s in range(12))
    for k in range(DEPTH):
        t = 12 - k
        value, x, y = opt[1 << min(k, t)]
        score += value
        a, b = (x, y) if k <= t else (y, x)
        left[k] = [z * a[0] for z in a]
        right[t] = [-z * b[0] for z in b]
        require(len(a) == 1 << k and len(b) == 1 << t)
    pos = {x: j for j, x in enumerate(layout(right))}
    count = inversions([pos[match[x]] for x in layout(left)])
    require(2 * count + score == (N - 1) * (N - 2) // 2)
    tree = newick(0, N) + ";"
    print(json.dumps(dict(L=tree, R=tree, right_partner_of_labels_1_to_8191=match[1:],
                          left_layout=layout(left), right_layout=layout(right),
                          block_scores=[o[0] for o in opt.values()], score=score)))
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
