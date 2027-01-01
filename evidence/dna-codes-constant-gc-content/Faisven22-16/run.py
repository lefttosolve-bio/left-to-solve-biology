"""Exact certificate for the ordinary constant-GC table, (17, 9, 8)."""
import json
from collections import Counter

if not __debug__:
    raise SystemExit(1)

N, D, W = 17, 9, 8
BASES = "ATCG"
MUL = ("0000", "0123", "0231", "0312")
ROWS = (
    "10000003230202123",
    "01000103031213233",
    "00100103313310020",
    "00010302011313012",
    "00001301331101210",
    "00000011133113222",
)
SCALE = "13311213123113313"
OFFSET = "00222002202002020"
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

    # Generate all 4^6 = 4096 codewords in F_2-linear message order.
    parent = [0]
    for rstr in ROWS:
        row = [int(MUL[sc[i]][int(rstr[i])]) for i in range(N)]
        multiples = [pack(m[a] for a in row) for m in MUL]
        parent = [x ^ y for y in multiples for x in parent]

    size = len(parent)
    assert size == len(set(parent)) == 4096
    assert min(map(weight, parent[1:])) >= D

    f = [0] * size
    chosen = []
    for idx, v in enumerate(parent):
        w_int = v ^ off_i
        if (w_int & HIGH).bit_count() == W:
            f[idx] = 1
            chosen.append(w_int)
    assert len(chosen) == len(set(chosen)) == 1600 > 1530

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
    assert counts.pop(0) == 1600
    assert min(counts) >= D
    assert sum(counts.values()) == 1600 * 1599
    assert all(v % 2 == 0 for v in counts.values())
    unord = {k: v // 2 for k, v in sorted(counts.items())}
    assert unord == {9: 60376, 10: 100752, 11: 153840, 12: 224440, 13: 272104, 14: 266408, 15: 134776, 16: 58704, 17: 7800}

    upper = 4 ** (N - D + 1)
    assert upper == 262144
    print(f"A_4^GC({N},{D},{W}) >= {len(chosen)} (GK 2010: 1530, gain: +{len(chosen) - 1530})")
    print(f"Exact unordered distance spectrum: {unord}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(chosen)), str(upper)]}))


if __name__ == "__main__":
    main()
