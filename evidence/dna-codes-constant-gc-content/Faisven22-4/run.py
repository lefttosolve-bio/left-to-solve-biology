"""Exact certificate for the ordinary constant-GC table, (19, 8, 9)."""
import json
from collections import Counter

if not __debug__:
    raise SystemExit(1)

N, D, W = 19, 8, 9
LETTERS = "ATCG"
MUL = ("0000", "0123", "0231", "0312")
# Quadratic-residue [19, 9, 8]_4 code and coordinate scaling from merged mrcoven94-9.
SCALE = "3333221221331332222"
OFFSET = "0000200000000000000"
LOW = sum(1 << (2 * i) for i in range(N))
HIGH = LOW << 1


def pack(row):
    return sum(int(a) << (2 * i) for i, a in enumerate(row))


def weight(x):
    return ((x | (x >> 1)) & LOW).bit_count()


def decode(x):
    return "".join(LETTERS[(x >> (2 * i)) & 3] for i in range(N))


def walsh(a):
    """Exact integer fast Walsh-Hadamard transform (in-place)."""
    step = 1
    size = len(a)
    while step < size:
        half = step
        step <<= 1
        for start in range(0, size, step):
            mid = start + half
            end = start + step
            left = a[start:mid]
            right = a[mid:end]
            a[start:mid] = [x + y for x, y in zip(left, right)]
            a[mid:end] = [x - y for x, y in zip(left, right)]


def parent_code():
    residues = {i * i % N for i in range(1, N)}
    seed = [3 ^ int(i in residues) ^ (2 if i == 0 else 0) for i in range(N)]
    parent = [0]
    for j in range(9):
        row = [int(MUL[int(s)][seed[(i - j) % N]])
               for i, s in enumerate(SCALE, start=-9)]
        multiples = [pack(m[a] for a in row) for m in MUL]
        parent = [x ^ y for y in multiples for x in parent]
    assert len(parent) == len(set(parent)) == 1 << 18
    assert all((x & HIGH).bit_count() % 2 == 0 for x in parent)
    assert min(map(weight, parent[1:])) == D
    return parent


def main():
    parent = parent_code()
    size = len(parent)
    off_i = pack(OFFSET)

    # Shift by odd-GC-weight OFFSET and filter to exact GC-weight 9 (C=2, G=3).
    f = [0] * size
    chosen = []
    for idx, v in enumerate(parent):
        w_int = v ^ off_i
        if (w_int & HIGH).bit_count() == W:
            f[idx] = 1
            chosen.append(w_int)
    assert len(chosen) == len(set(chosen)) == 92784 > 92378

    # Confirm DNA alphabet, length, and exact GC-weight on every decoded word.
    for w_int in chosen:
        s = decode(w_int)
        assert len(s) == N and set(s) <= set(LETTERS)
        assert s.count("G") + s.count("C") == W

    # Independent exact ordered-pair Hamming distance spectrum via integer FWHT.
    # Because parent is indexed in F_2-linear message order (parent[i ^ j] ==
    # parent[i] ^ parent[j]), autocorrelation at index m counts ordered pairs
    # (x, y) in C x C with x ^ y = parent[m].
    walsh(f)
    f = [x * x for x in f]
    walsh(f)
    counts = Counter()
    for mask, total in zip(parent, f, strict=True):
        cnt, rem = divmod(total, size)
        assert cnt >= 0 and rem == 0
        if cnt:
            counts[weight(mask)] += cnt
    assert counts.pop(0) == len(chosen)
    assert min(counts) == D
    assert sum(counts.values()) == len(chosen) * (len(chosen) - 1)
    assert all(v % 2 == 0 for v in counts.values())
    unord = {k: v // 2 for k, v in sorted(counts.items())}
    assert unord == {8: 9402632, 9: 44169088, 10: 88106688, 11: 163959272, 12: 469954216, 13: 706283248, 14: 802680384, 15: 884729720, 16: 659062344, 17: 337818848, 18: 119793360, 19: 18429136}

    # Elementary Singleton upper bound: projection onto the first N - D + 1 = 12
    # coordinates is injective since agreeing on 12 positions gives d_H <= 7 < 8.
    upper = 4 ** (N - D + 1)
    assert upper == 16777216
    print(f"A_4^GC({N},{D},{W}) >= {len(chosen)} (GK 2010: 92378, gain: +{len(chosen) - 92378})")
    print(f"Exact unordered distance spectrum: {unord}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(chosen)), str(upper)]}))


if __name__ == "__main__":
    main()
