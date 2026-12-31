"""Exact certificate for the reverse-complement constant-GC table, (20, 10, 10)."""
import json
from collections import Counter

if not __debug__:
    raise SystemExit(1)

N, D, W = 20, 10, 10
BASES = "ATCG"
COMP = str.maketrans(BASES, "TAGC")
MUL = ("0000", "0123", "0231", "0312")
# Reversible [20, 7, 10]_4 linear code obtained from the Hermitian self-dual
# extended quadratic-residue [30, 15, 12]_4 code over F_4 by puncturing {0, 29}
# and shortening at {1, 28, 2, 27, 3, 26, 4, 25} (keeping coordinates 5..24).
ROWS = (
    "10000003232232022111",
    "01000001112131310203",
    "00100000031332331300",
    "00010003000223302221",
    "00001001131330222230",
    "00000102111303301010",
    "00000011210010122023",
)
# Palindromic scaling and RC-equivariant affine shift (rc_bits(OFFSET) == OFFSET).
SCALE = "33322123233232122333"
OFFSET = "02022220023113333131"
LOW = sum(1 << (2 * i) for i in range(N))
HIGH = LOW << 1


def pack(row):
    return sum(int(a) << (2 * i) for i, a in enumerate(row))


def weight(x):
    return ((x | (x >> 1)) & LOW).bit_count()


def rev4(x):
    return sum(((x >> (2 * i)) & 3) << (2 * (N - 1 - i)) for i in range(N))


def rc_bits(x):
    y = x ^ LOW
    return sum(((y >> (2 * i)) & 3) << (2 * (N - 1 - i)) for i in range(N))


def decode(x):
    return "".join(BASES[(x >> (2 * i)) & 3] for i in range(N))


def rc(s):
    return s.translate(COMP)[::-1]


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
    assert sc == sc[::-1]
    off_i = pack(OFFSET)
    assert rc_bits(off_i) == off_i

    # Generate all 4^7 = 16,384 codewords in F_2-linear message order so that
    # XOR in message space equals addition in F_4^20.
    parent = [0]
    for rstr in ROWS:
        row = [int(MUL[sc[i]][int(rstr[i])]) for i in range(N)]
        multiples = [pack(m[a] for a in row) for m in MUL]
        parent = [x ^ y for y in multiples for x in parent]

    size = len(parent)
    pset = set(parent)
    assert size == len(pset) == 1 << 14
    assert min(map(weight, parent[1:])) == D
    assert all(rev4(x) in pset for x in parent)

    # Shift by OFFSET (RC-closed coset) and keep GC-weight 10 with d(x, rc(x)) >= 10.
    f = [0] * size
    kept = []
    for idx, v in enumerate(parent):
        w_int = v ^ off_i
        assert (rc_bits(w_int) ^ off_i) in pset
        if (w_int & HIGH).bit_count() == W and weight(w_int ^ rc_bits(w_int)) >= D:
            f[idx] = 1
            kept.append(w_int)
    assert len(kept) == len(set(kept)) == 6432

    kept_str = [decode(x) for x in kept]
    kept_set = set(kept_str)
    for s in kept_str:
        assert len(s) == N and set(s) <= set(BASES)
        assert s.count("G") + s.count("C") == W
        rs = rc(s)
        assert rc(rs) == s and rs in kept_set and rs != s
        assert sum(a != b for a, b in zip(s, rs, strict=True)) >= D

    code = sorted({min(s, rc(s)) for s in kept_str})
    assert len(code) == 3216 > 2868
    mates = [rc(s) for s in code]
    assert set(code) | set(mates) == kept_set and set(code).isdisjoint(mates)

    # Independent exact ordered-pair Hamming distance spectrum over all 6,432 words
    # (code + mates) via exact integer FWHT.
    walsh(f)
    f = [x * x for x in f]
    walsh(f)
    counts = Counter()
    for mask, total in zip(parent, f, strict=True):
        cnt, rem = divmod(total, size)
        assert cnt >= 0 and rem == 0
        if cnt:
            counts[weight(mask)] += cnt
    assert counts.pop(0) == 6432
    assert min(counts) == D
    assert sum(counts.values()) == 6432 * 6431
    assert all(v % 2 == 0 for v in counts.values())
    unord = {k: v // 2 for k, v in sorted(counts.items())}
    assert unord == {10: 334400, 11: 581184, 12: 1612128, 13: 1460032, 14: 4262080, 15: 3287360, 16: 4968944, 17: 2003136, 18: 1735552, 19: 309376, 20: 127904}

    # Elementary Singleton upper bound on code + mates: 2*|C| <= 4^(20-10+1) = 4^11.
    upper = (4 ** (N - D + 1)) // 2
    assert upper == 2097152
    print(f"A_4^GC,RC({N},{D},{W}) >= {len(code)} (GK 2010: 2868, gain: +{len(code) - 2868})")
    print(f"Exact unordered distance spectrum over code + mates (6432 words): {unord}")
    print(f"Elementary Singleton upper bound: {upper}")
    print(json.dumps({"interval": [str(len(code)), str(upper)]}))


if __name__ == "__main__":
    main()
