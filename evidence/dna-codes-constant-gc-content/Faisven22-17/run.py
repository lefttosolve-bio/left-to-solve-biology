"""Exact certificate for the ordinary constant-GC table, (16, 8, 8)."""
import json
from collections import Counter

if not __debug__:
    raise SystemExit(1)

N, D, W = 16, 8, 8
BASES = "ATCG"
MUL = ("0000", "0123", "0231", "0312")
ROWS = (
    "1000003101321232",
    "0100001000121223",
    "0010000101103312",
    "0001001301102120",
    "0000103301033022",
    "0000013100131011",
    "0000000011111131",
)
SCALE = "1232112232313223"
OFFSET = "0200000000020000"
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

    # Generate all 4^7 = 16384 codewords in F_2-linear message order.
    parent = [0]
    for rstr in ROWS:
        row = [int(MUL[sc[i]][int(rstr[i])]) for i in range(N)]
        multiples = [pack(m[a] for a in row) for m in MUL]
        parent = [x ^ y for y in multiples for x in parent]

    size = len(parent)
    assert size == len(set(parent)) == 16384
    assert min(map(weight, parent[1:])) >= D

    f = [0] * size
    chosen = []
    for idx, v in enumerate(parent):
        w_int = v ^ off_i
        if (w_int & HIGH).bit_count() == W:
            f[idx] = 1
            chosen.append(w_int)
    assert len(chosen) == len(set(chosen)) == 6720 > 6680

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
    assert counts.pop(0) == 6720
    assert min(counts) >= D
    assert sum(counts.values()) == 6720 * 6719
    assert all(v % 2 == 0 for v in counts.values())
    unord = {k: v // 2 for k, v in sorted(counts.items())}
    assert unord == {8: 1165888, 10: 4629760, 12: 10294144, 14: 5990400, 16: 495648}

    upper = 4 ** (N - D + 1)
    assert upper == 262144
    print(f"A_4^GC({N},{D},{W}) >= {len(chosen)} (GK 2010: 6680, gain: +{len(chosen) - 6680})")
    print(f"Exact unordered distance spectrum: {unord}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(chosen)), str(upper)]}))


if __name__ == "__main__":
    main()
