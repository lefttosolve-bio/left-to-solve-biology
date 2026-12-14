"""Exact minimum for a 4096-leaf tanglegram. Python 3.12, standard library."""
import json
from itertools import combinations_with_replacement

D = 12
N = 1 << D
ROWS = (0, 1, 2, 4, 8, 16, 32, 64, 57, 55, 97, 35, 79, 52, 45, 91)


def require(condition):
    if not condition:
        raise ArithmeticError("certificate mismatch")


def block(r):
    # Column words, with bit i set for a negative sign on row i.
    def bit(i, j):
        if r <= 8:
            return (j >> i) & 1 if i else 0
        return ((ROWS[i] if r == 16 else i) & j).bit_count() % 2
    return [sum(bit(i, j) << i for i in range(r)) for j in range(2048 // r)]


TABLE = {r: block(r) for r in (1, 2, 4, 8, 16, 32)}


def twist(k, p, q):
    t = D - 1 - k
    i, j = (p, q) if k < t else (q, p)
    return (TABLE[1 << min(k, t)][j] >> i) & 1


def partner(x):
    y = 0
    for k in reversed(range(D)):
        y = 2*y + (((x >> (D-1-k)) & 1) ^ twist(k, x >> (D-k), y))
    return y


def newick(lo, n):
    if n == 1:
        return str(lo)
    h = n // 2
    return "(" + newick(lo, h) + "," + newick(lo+h, h) + ")"


def small_max(r):
    cols = TABLE[r]
    return max(sum(abs(r - 2*(x ^ c).bit_count()) for c in cols)
               for x in range(1 << (r-1)))


def large_max():
    # The two halves of a 32-row signing select two independent
    # 16-dimensional transforms. Only coordinatewise magnitudes matter.
    require(TABLE[32] == [sum(((i & j).bit_count() % 2) << i for i in range(32))
                          for j in range(64)])
    cols = [c & 65535 for c in TABLE[32][:16]]
    profiles = {tuple(abs(16 - 2*(x ^ c).bit_count()) for c in cols)
                for x in range(32768)}
    require(len(profiles) == 2261)
    best = 0
    for u, v in combinations_with_replacement(profiles, 2):
        total = sum(a if a > b else b for a, b in zip(u, v))
        best = max(best, total)
    return 4*best


def main():
    match = list(map(partner, range(N)))
    require(sorted(match) == list(range(N)))
    # Check the actual counts at every relevant pair of depths.
    for k in range(D):
        t = D - 1 - k
        seen = set()
        for x, y in enumerate(match):
            p, q = x >> (D-k), y >> (D-t)
            a, b = (x >> t) & 1, (y >> k) & 1
            require(a ^ b == twist(k, p, q))
            seen.add((p, q, a))
        require(len(seen) == N)
    scores = [small_max(r) for r in (1, 2, 4, 8, 16)] + [large_max()]
    require(scores == [2048, 1024, 768, 560, 416, 320])
    crossings = N*(N-1)//4 - sum(scores)
    require(crossings == 4188144)
    tree = newick(0, N) + ";"
    print(json.dumps(dict(left=tree, right=tree, left_to_right=match,
                          block_maxima=scores + scores[::-1])))
    print(json.dumps({"interval": [str(crossings)] * 2}))


if __name__ == "__main__":
    main()
