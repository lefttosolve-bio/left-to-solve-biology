"""Integer certificates for the ordinary constant-GC cell (14,7,7)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from math import comb, perm
from operator import ne

N, D, W = 14, 7, 7
FULL = (1 << N) - 1
M, UPPER = 1920, 13572
ROWS = (
    (0, 13545), (0, 7482), (0, 14964),
    (13545, 0), (7482, 0), (14964, 0),
    (5888, 11799), (7296, 14684), (11776, 7342),
    (14615, 5888), (9692, 7296), (12974, 11776),
)
EXTRA = ROWS[:3] + ((2967, 1563), (5934, 683), (9675, 845))


def span(rows):
    out = [(0, 0)]
    for a, b in rows:
        assert 0 <= a <= FULL and 0 <= b <= FULL
        out += [(x ^ a, y ^ b) for x, y in out]
    assert len(set(out)) == len(out) == 1 << len(rows)
    return out


def lower_bound():
    parent = span(ROWS)
    sub = span(EXTRA)
    assert set(sub) <= set(parent)
    assert min((x | y).bit_count() for x, y in parent[1:]) == D
    base = [(x ^ 127, y) for x, y in parent if (x ^ 127).bit_count() == W]
    added = [(x ^ 16256, y ^ 127) for x, y in sub]
    assert len(base) == 1856 and len(added) == 64
    code = base + added
    words = sorted("".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in range(N)) for g, t in code)
    assert len(code) == len(set(code)) == len(words) == len(set(words)) == M
    hist = [0]*(N+1)
    for i, word in enumerate(words):
        assert len(word) == 14 and set(word) <= set("ACGT")
        assert word.count("G") + word.count("C") == 7
        for j in range(i):
            d = sum(map(ne, word, words[j]))
            assert 7 <= d <= 14
            hist[d] += 1
    assert hist[D] > 0 and sum(hist) == comb(M, 2) == 1842240
    return code, words, hist


def rotate(x):
    # Simultaneous cycling of positions 0..6 and 7..13.
    return ((x << 1) & (FULL ^ 129)) | ((x >> 6) & 129)


def tables():
    # Bit t refers to an 11-bit candidate low mask with three high zeros.
    # Tables count exact matches on six bits and at least k on five bits.
    block = (1 << 64) - 1
    repeat = ((1 << 2048) - 1) // block
    left, right = {}, {}
    for mask in range(64):
        bits = mask
        while True:
            row = [0]*7
            for x in range(64):
                k = (mask & ~(x ^ bits)).bit_count()
                row[k] |= 1 << x
            left[mask, bits] = [v*repeat for v in row]
            if mask < 32:
                col = [0]*9
                for x in range(32):
                    k = (mask & ~(x ^ bits)).bit_count()
                    col[k] |= block << (64*x)
                for i in range(4, -1, -1):
                    col[i] |= col[i+1]
                right[mask, bits] = col
            if not bits:
                break
            bits = (bits-1) & mask
    return left, right


def sparse(g, code, left, right):
    # Add one per word agreeing in at least eight positions, in parallel.
    ones = twos = fours = eights = 0
    for x, y in code:
        common = FULL ^ g ^ x
        if common.bit_count() < 8:
            continue
        v = common & y
        a = left[common & 63, v & 63]
        b = right[(common >> 6) & 31, (v >> 6) & 31]
        k = 8 - ((common & ~y) >> 11).bit_count()
        hits = ((a[0] & b[k]) | (a[1] & b[k-1]) | (a[2] & b[k-2])
                | (a[3] & b[k-3]) | (a[4] & b[k-4]) | (a[5] & b[k-5])
                | (a[6] & b[max(0, k-6)]))
        c = ones & hits
        d = twos & c
        e = fours & d
        overflow = eights & e
        ones = (ones ^ hits) | overflow
        twos = (twos ^ c) | overflow
        fours = (fours ^ d) | overflow
        eights |= e
    # Saturation at 15 preserves the threshold of 11.
    large = eights & (fours | (twos & ones))
    return ((1 << 2048) - 1) ^ large


def exchanges(code):
    selected = set(code)
    flips = [y for x, y in span(ROWS[:3])]
    assert {y >> 11 for y in flips} == set(range(8))
    assert all((rotate(x), rotate(y)) in selected for x, y in code)
    assert all((x, y ^ k) in selected for x, y in code for k in flips)
    left, right = tables()
    seen, reps, low = set(), {}, {}
    for g in range(1 << N):
        if g.bit_count() != W or g in seen:
            continue
        x = g
        for _ in range(7):
            seen.add(x)
            x = rotate(x)
        assert x == g
        bits = sparse(g, code, left, right)
        while bits:
            bit = bits & -bits
            bits -= bit
            t = bit.bit_length()-1
            if (g, t) in selected:
                continue
            h = [(x, y) for x, y in code if ((x ^ g) | (y ^ t)).bit_count() < D]
            assert 6 <= len(h) <= 10
            reps[g, t] = frozenset(h)
            u, v = g, t
            for _ in range(7):
                for k in flips:
                    key = u, v ^ k
                    row = frozenset((x, y ^ k) for x, y in h)
                    assert key not in selected and row <= selected
                    assert low.setdefault(key, row) == row
                u, v = rotate(u), rotate(v)
                h = [(rotate(x), rotate(y)) for x, y in h]
    assert len(seen) == comb(14, 7)
    # By symmetry the first outsider may be a representative. If two
    # neighborhoods fit inside ten deletions, they must intersect.
    incident = {w: [] for w in code}
    for key, row in low.items():
        for word in row:
            incident[word].append(key)
    for key, row in reps.items():
        for word in row:
            for other in incident[word]:
                if key != other:
                    assert len(row | low[other]) > 10
    counts = Counter(map(len, low.values()))
    assert counts == {6: 224, 7: 112, 8: 1680, 9: 4816, 10: 16800}
    return dict(ambient=len(seen) << N, minimum=min(counts),
                outsiders_by_degree=counts, max_deletions=10)


COEFF = {
    (0, 0, 2): 278253746295996275640000,
    (0, 0, 3): 32176946871946458410400,
    (0, 0, 4): 2306895923554744166190,
    (0, 0, 5): 121272042393871716204,
    (0, 0, 6): 3796623144790793460,
    (1, 0, 0): 18373491867517928342611200,
    (1, 0, 1): 10007849828705561997120000,
    (1, 0, 2): 1395552207814827365160000,
    (1, 0, 3): 120076895882098455206400,
    (1, 0, 4): 8110840146829289653212,
    (1, 0, 5): 571421082800581738296,
    (1, 0, 6): 115893560820796805475,
    (1, 1, 0): 33933174774851462565312000,
    (1, 1, 1): 7117616940056252777347200,
    (1, 1, 2): 713606839424171723302272,
    (1, 1, 3): 44991563183071579554480,
    (1, 1, 4): 1532217030757033821200,
    (1, 1, 6): 56632064497566066366,
    (2, 0, 0): 44424550549738889921664000,
    (2, 0, 1): 11576269436382155060075520,
    (2, 0, 2): 1211432728087438462307520,
    (2, 0, 3): 66553029409766777317440,
    (2, 1, 0): 88415562389215805776281600,
    (2, 1, 1): 14448681251951782603622400,
    (2, 1, 2): 1170692997710919821259264,
    (2, 1, 3): 50329649955451478040000,
    (2, 1, 5): 992290995497489461488,
    (2, 2, 0): 40247172091942130899584000,
    (2, 2, 1): 4782602402560673478627840,
    (2, 2, 2): 246642924692098502568000,
    (2, 2, 5): 1343005687830881594520,
    (3, 0, 0): 61125034494234108638822400,
    (3, 0, 1): 12875395113007405290748800,
    (3, 0, 2): 1099909280041113979008000,
    (3, 0, 3): 23447307312562564173600,
    (3, 1, 0): 63173503064175299162864640,
    (3, 1, 1): 7749111506729968418883840,
    (3, 1, 2): 362731468877174989912320,
    (3, 1, 4): 14894009592345480888720,
    (3, 2, 0): 44565850333943664189235200,
    (3, 2, 1): 2623982841368225284147200,
    (3, 2, 3): 4482855680645936880000,
    (3, 3, 0): 10135885818644197157145600,
    (3, 3, 2): 187486146275695902835200,
    (3, 3, 3): 64468560559625706884400,
    (4, 0, 0): 26510743189702989758661120,
    (4, 0, 1): 5632763468926830775418880,
    (4, 1, 0): 8405162153047970300390400,
    (4, 2, 2): 750135679635620995516800,
    (4, 3, 2): 878195525301796372070400,
    (4, 4, 0): 11117812742497455484089600,
    (5, 0, 0): 12771973702949262404803200,
    (5, 0, 2): 3212797361513197124066400,
    (5, 1, 1): 4257215664014132992972800,
    (5, 2, 1): 5389326144068628156595200,
    (5, 3, 0): 25590043793525830588569600,
    (5, 4, 0): 108090648211372381633478400,
    (5, 4, 2): 692581959198598597128000,
    (5, 5, 0): 34392193501770257266713600,
    (5, 5, 2): 22377913948660691348928000,
    (6, 0, 0): 67796870837847783375744000,
    (6, 1, 0): 99048930283952834888102400,
    (6, 5, 0): 228947095568308608345254400,
    (6, 6, 0): 238468458858324862642675200,
    (4, 2, 0, 0): 895332343670532606866227200,
}


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u-j, a)*comb(v-t, b)*comb(u-a, c)*comb(v-b, d)
    ell, = tail
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (comb(N, a)*comb(N-a, b)*comb(N-a-b, c)
             * comb(N-a-b-c, d)*2**(a+b))
    hits = m*comb(W, a)*comb(N-W, b)*comb(W-a, c)*comb(N-W-b, d)
    q, e = divmod(hits, cells)
    return (cells-e)*q*q + e*(q+1)**2


def score(r, j, t):
    return sum(w*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
               for idx, w in COEFF.items())


def upper_bound():
    m = UPPER + 1
    occupancy = 0
    for idx, w in COEFF.items():
        assert type(w) is int and w > 0 and all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        assert b <= a <= W
        if len(tail) == 1:
            assert tail[0] <= W-a
        else:
            c, d = tail
            assert a+c <= W and b+d <= W
            occupancy += 2*w*collisions(idx, m)
    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(W-r+1) if 2*r+j+t >= D]
    off = max(values)
    ceiling = m*diag + m*(m-1)*off
    gap = occupancy - ceiling
    assert len(values) == 154 and gap > 0
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                occupancy=occupancy, ceiling=ceiling, gap=gap)


def main():
    assert (N, D, W) == (14, 7, 7) and M > max(1856, 2*796)
    code, words, hist = lower_bound()
    record = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                  words=words, unordered_distances=hist,
                  exchanges=exchanges(code), dual=upper_bound())
    data = json.dumps(record, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(record["dual"]["excluded"]-1)]})
    assert data.isascii() and len(data)+len(claim)+2 < 950000
    print(data)
    print(claim)


if __name__ == "__main__":
    main()
