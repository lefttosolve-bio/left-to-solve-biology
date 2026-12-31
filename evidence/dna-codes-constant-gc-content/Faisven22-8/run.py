"""Exact certificate for the ordinary constant-GC table, (20, 10, 10)."""
import json
from collections import Counter

if not __debug__:
    raise SystemExit(1)

N, D, W = 20, 10, 10
BASES = "ATCG"
MUL = ("0000", "0123", "0231", "0312")
# Reversible [20, 7, 10]_4 linear code obtained from the Hermitian self-dual
# extended quadratic-residue [30, 15, 12]_4 code over F_4 by puncturing {0, 29}
# and shortening at {1, 28, 2, 27, 3, 26, 4, 25} (same parent code as Faisven22-7).
ROWS = (
    "10000003232232022111",
    "01000001112131310203",
    "00100000031332331300",
    "00010003000223302221",
    "00001001131330222230",
    "00000102111303301010",
    "00000011210010122023",
)
SCALE = "33322123233232122333"
OFFSET = "02022220022002222020"
LOW = sum(1 << (2 * i) for i in range(N))
HIGH = LOW << 1


def pack(row):
    return sum(int(a) << (2 * i) for i, a in enumerate(row))


def weight(x):
    return ((x | (x >> 1)) & LOW).bit_count()


def decode(x):
    return "".join(BASES[(x >> (2 * i)) & 3] for i in range(N))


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
    sc = [int(c) for c in SCALE]
    off_i = pack(OFFSET)

    # Generate all 4^7 = 16,384 codewords in F_2-linear message order.
    parent = [0]
    for rstr in ROWS:
        row = [int(MUL[sc[i]][int(rstr[i])]) for i in range(N)]
        multiples = [pack(m[a] for a in row) for m in MUL]
        parent = [x ^ y for y in multiples for x in parent]

    size = len(parent)
    assert size == len(set(parent)) == 1 << 14
    assert min(map(weight, parent[1:])) == D

    f = [0] * size
    chosen = []
    for idx, v in enumerate(parent):
        w_int = v ^ off_i
        if (w_int & HIGH).bit_count() == W:
            f[idx] = 1
            chosen.append(w_int)
    assert len(chosen) == len(set(chosen)) == 6488 > 5882

    for w_int in chosen:
        s = decode(w_int)
        assert len(s) == N and set(s) <= set(BASES)
        assert s.count("G") + s.count("C") == W

    walsh(f)
    f = [x * x for x in f]
    walsh(f)
    counts = Counter()
    for mask, total in zip(parent, f, strict=True):
        cnt, rem = divmod(total, size)
        assert cnt >= 0 and rem == 0
        if cnt:
            counts[weight(mask)] += cnt
    assert counts.pop(0) == 6488
    assert min(counts) == D
    assert sum(counts.values()) == 6488 * 6487
    assert all(v % 2 == 0 for v in counts.values())
    unord = {k: v // 2 for k, v in sorted(counts.items())}
    assert unord == {10: 339416, 11: 591024, 12: 1640132, 13: 1484176, 14: 4336864, 15: 3350832, 16: 5055704, 17: 2036912, 18: 1764496, 19: 314336, 20: 129936}

    # Elementary Singleton upper bound: 4^(20-10+1) = 4^11 = 4,194,304.
    upper = 4 ** (N - D + 1)
    assert upper == 4194304
    print(f"A_4^GC({N},{D},{W}) >= {len(chosen)} (GK 2010: 5882, gain: +{len(chosen) - 5882})")
    print(f"Exact unordered distance spectrum: {unord}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(chosen)), str(upper)]}))


if __name__ == "__main__":
    main()
