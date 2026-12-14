# SPDX-License-Identifier: Apache-2.0
"""Exact crossing minimum for one 8192-leaf tanglegram."""
import json
import numpy as np

N = 8192
BASIS = {16: (9448, 18504, 63072, 61472), 32: (2120724770, 877711460)}


def check(ok):
    if not ok:
        raise ArithmeticError("certificate mismatch")


def span(basis):
    words = [0]
    for b in basis:
        words += [w ^ b for w in words]
    return words


def columns(r):
    """Bit i of a column word codes a minus sign on row i."""
    if r <= 8:
        return [(j % (1 << (r - 1))) << 1 for j in range(4096 // r)]
    return [m ^ sum(((i & j).bit_count() % 2) << i for i in range(r))
            for m in span(BASIS.get(r, ())) for j in range(r)]


TABLES = [columns(1 << k) for k in range(7)]


def twist(k, p, q):
    t = 12 - k
    row, col = (p, q) if k <= t else (q, p)
    return (TABLES[min(k, t)][col] >> row) & 1


def partner(x):
    y = 0
    for t in range(13):
        y = 2 * y + (((x >> t) & 1) ^ twist(12 - t, x >> (t + 1), y))
    return y


def check_boxes(perm):
    check(sorted(perm) == list(range(N)))
    for k in range(13):
        t = 12 - k
        counts = bytearray(N)
        for x, y in enumerate(perm):
            p, q = x >> (t + 1), y >> (k + 1)
            a, b = (x >> t) & 1, (y >> k) & 1
            check(a ^ b == twist(k, p, q))
            counts[2 * ((p << t) + q) + a] += 1
        check(counts == bytes([1]) * N)


def signs(words, r):
    a = np.asarray(words, dtype=np.int64)[:, None]
    return (1 - 2 * ((a >> np.arange(r)) & 1)).astype(np.int16)


def optimize32(words, fixed):
    # Columns and their negatives form a group acting on row flips.
    extended = set(words) | {w ^ 0xffffffff for w in words}
    check(len(extended) == 2 * len(words) == (1 << len(fixed)))
    check(all((v ^ w) in extended for v in extended for w in extended))
    mask = sum(1 << i for i in fixed)
    check(len({w & mask for w in extended}) == len(extended))

    # Every orbit has one representative zero on the fixed bits.
    low = span([1 << i for i in range(16) if i not in fixed])
    high = span([1 << i for i in range(16) if i + 16 not in fixed])
    mat = signs(words, 32).T
    a = signs(low, 16) @ mat[:16]
    b = signs(high, 16) @ mat[16:]
    best = -1
    for start in range(0, len(high), 64):
        dots = b[start:start+64, None, :] + a[None, :, :]
        scores = np.abs(dots).sum(axis=2, dtype=np.int32)
        i, j = np.unravel_index(scores.argmax(), scores.shape)
        if int(scores[i, j]) > best:
            best = int(scores[i, j])
            arg = (high[start + int(i)] << 16) + low[int(j)]
    return best, arg


def optimize(r, words):
    if r <= 16:
        dots = signs(np.arange(1 << r), r) @ signs(words, r).T
        scores = np.abs(dots).sum(axis=1)
        arg = int(scores.argmax())
        best = int(scores[arg])
    elif r == 32:
        best, arg = optimize32(words, (0, 1, 2, 3, 4, 5, 8, 16))
    else:
        # Orthogonality gives 64 sqrt(64). Quadratic signs attain it.
        check(len(words) == 64 and all((a ^ b).bit_count() == 32
              for i, a in enumerate(words) for b in words[:i]))
        arg = sum(((i & (i >> 1) & 21).bit_count() % 2) << i for i in range(64))
        best = 512
    dots = [r - 2 * (arg ^ w).bit_count() for w in words]
    check(sum(map(abs, dots)) == best)
    return best, [arg >> i & 1 for i in range(r)], [int(s < 0) for s in dots]


def newick(lo=0, size=N):
    if size == 1:
        return str(lo)
    h = size // 2
    return '(' + newick(lo, h) + ',' + newick(lo + h, h) + ')'


def position(label, flips):
    result = 0
    for k in range(13):
        branch = (label >> (12 - k)) & 1
        result = 2 * result + (branch ^ flips[k][label >> (13 - k)])
    return result


def main():
    perm = [partner(i) for i in range(N)]
    check_boxes(perm)
    left, right = {}, {}
    maxima = []
    for k, words in enumerate(TABLES):
        score, rows, cols = optimize(1 << k, words)
        maxima.append(score)
        left[k], right[12 - k] = rows, cols
        if k != 6:
            left[12 - k], right[k] = cols, rows
    check(maxima == [4096, 2048, 1536, 1120, 816, 632, 512])
    # Recompute the unshifted comparison with just one Walsh copy.
    base16 = 16 * optimize(16, TABLES[4][:16])[0]
    base32 = 4 * optimize32(TABLES[5][:32], (0, 1, 2, 4, 8, 16))[0]
    check((base16, base32) == (1024, 640))
    agreement = 2 * sum(maxima[:-1]) + maxima[-1]
    order = [0] * N
    for x, y in enumerate(perm):
        order[position(x, left)] = position(y, right)
    check(sorted(order) == list(range(N)))
    ranks = np.asarray(order)
    crossings = sum(int(np.count_nonzero(ranks[i+1:] < v)) for i, v in enumerate(order))
    check(2 * crossings + agreement == N * (N - 1) // 2)
    tree = newick() + ';'
    print(json.dumps(dict(left=tree, right=tree, partner=perm, maxima=maxima)))
    print(json.dumps({"interval": [str(crossings)] * 2}))


if __name__ == '__main__':
    main()
