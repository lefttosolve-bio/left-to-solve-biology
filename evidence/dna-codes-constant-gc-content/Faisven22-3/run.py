"""Exact certificate for the ordinary constant-GC table, (18, 8, 9)."""
import json
from collections import Counter

if not __debug__:
    raise SystemExit(1)

N, D, W = 18, 8, 9
LETTERS = "ATCG"
# Linear [18, 9, 8]_4 code and affine shift from merged mrcoven94-8.
ROWS = (
    "100000000122002222",
    "010000000032320313",
    "001000000031233023",
    "000100000220222201",
    "000010000213332232",
    "000001000120310321",
    "000000100332302130",
    "000000010333031220",
    "000000001122133001",
)
OFFSET = "000000000011000300"
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
LOW_MASK = sum(1 << (2 * i) for i in range(N))
GC_MASK = LOW_MASK << 1


def pack(row):
    return sum(int(a) << (2 * i) for i, a in enumerate(row))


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


def main():
    basis = [pack(r) for r in ROWS]
    off_i = pack(OFFSET)

    # Generate all 4^9 = 262,144 codewords of the linear [18, 9, 8]_4 code L.
    # Indexing by the 18-bit F_2-linear message vector (LSB-first across the
    # 9 basis vectors and their F_4 multiples) makes XOR in the message space
    # identical to XOR (addition) in the codeword space F_4^18.
    parent = [0]
    for b in basis:
        b2 = b3 = 0
        for i in range(N):
            v = (b >> (2 * i)) & 3
            b2 |= MUL[2][v] << (2 * i)
            b3 |= MUL[3][v] << (2 * i)
        parent = [x ^ m for x in parent for m in (0, b, b2, b3)]

    size = len(parent)
    assert size == len(set(parent)) == 1 << 18
    min_w = min(((v | (v >> 1)) & LOW_MASK).bit_count() for v in parent[1:])
    assert min_w == D

    # Shift by OFFSET and filter to exact GC-weight 9 (symbols C=2, G=3).
    f = [0] * size
    chosen = []
    for idx, v in enumerate(parent):
        w_int = v ^ off_i
        if (w_int & GC_MASK).bit_count() == W:
            f[idx] = 1
            chosen.append(w_int)
    assert len(chosen) == len(set(chosen)) == 97240 > 87516

    # Confirm DNA alphabet, length, and exact GC-weight on every decoded word.
    for w_int in chosen:
        s = decode(w_int)
        assert len(s) == N and set(s) <= set(LETTERS)
        assert s.count("G") + s.count("C") == W

    # Independent exact ordered-pair Hamming distance spectrum via integer FWHT.
    # Because parent[i ^ j] == parent[i] ^ parent[j], the autocorrelation of f
    # at message index m counts ordered pairs (x, y) in C x C with x ^ y = parent[m].
    walsh(f)
    f = [x * x for x in f]
    walsh(f)
    counts = Counter()
    for mask, total in zip(parent, f, strict=True):
        cnt, rem = divmod(total, size)
        assert cnt >= 0 and rem == 0
        if cnt:
            counts[((mask | (mask >> 1)) & LOW_MASK).bit_count()] += cnt
    assert counts.pop(0) == len(chosen)
    assert min(counts) == D
    assert sum(counts.values()) == len(chosen) * (len(chosen) - 1)
    assert all(v % 2 == 0 for v in counts.values())
    unord = {k: v // 2 for k, v in sorted(counts.items())}
    assert unord == {8: 53377200, 10: 338027400, 12: 1383023520, 14: 1969643520, 16: 929779020, 18: 53909520}

    # Elementary Singleton upper bound: projection onto the first N - D + 1 = 11
    # coordinates is injective since agreeing on 11 positions gives d_H <= 7 < 8.
    upper = 4 ** (N - D + 1)
    assert upper == 4194304
    print(f"A_4^GC({N},{D},{W}) >= {len(chosen)} (GK 2010: 87516, gain: +{len(chosen) - 87516})")
    print(f"Exact unordered distance spectrum: {unord}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(chosen)), str(upper)]}))


if __name__ == "__main__":
    main()
