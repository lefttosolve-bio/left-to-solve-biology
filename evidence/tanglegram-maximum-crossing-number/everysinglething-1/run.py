"""Exact layout minima at heights 24 and 25.
New 32-row labels and exact syndrome counts. Background matrices and
merging bound from darbybailey, lefttosolve-bio PR 1162. See README.
"""
from functools import cache
from math import comb
import hashlib
import json
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("assertions required")

LABELS = {
    18: (19445,151953,150399,226736,166868,36508,128231,
         246377,91979,237515,198139,193379,227995),
    19: (436509,498243,366176,503699,433834,523997,
         22129,118782,258964,309049,50421,102220),
}


def digits(v, k):
    return np.array([(v >> i) & 1 for i in range(k)], dtype=np.uint8)


@cache
def parity_table(size):
    return np.fromiter((i.bit_count() % 2 for i in range(size)), np.uint8)


def characters(n, labels):
    x = np.arange(n, dtype=np.uint32)
    return np.stack([parity_table(n)[x & m] for m in labels])


@cache
def walsh(n):
    return characters(n, range(n))


def block32(k, middle):
    # The linear map on row masks has identity columns at the middle rows.
    b = 31-k
    assert len(middle) == b and all(0 <= a < 1 << k for a in middle)
    h = [sum(((a >> i) & 1) << j for j, a in enumerate(middle))
         for i in range(k)] + [1 << j for j in range(b)]
    last = 0
    for mask in h:
        last ^= mask
    h.append(last)
    count = np.zeros((1 << b, 33), dtype=np.int64)
    count[0, 0] = 1
    ix = np.arange(1 << b)
    for j, mask in enumerate(h):
        count[:, 1:j+2] += count[ix ^ mask, :j+1]
    assert list(count.sum(axis=0)) == [comb(32, j) for j in range(33)]
    assert np.all(count.sum(axis=1) == 1 << (k+1))
    scores = count @ abs(16 - np.arange(33, dtype=np.int64))
    row = int(scores.argmax()) << k
    points = [1 << i for i in range(k)] + list(middle) + [0]
    return characters(1 << k, points), digits(row, 32), int(scores.max())


def sign(X):
    return 1 - 2 * X.astype(np.int16)


@cache
def spectra16():
    inputs = np.arange(1 << 15, dtype=np.int32)[:, None]
    x = (inputs >> np.arange(16)) % 2
    mag = abs(sign(x) @ sign(walsh(16)))
    return np.unique(mag, axis=0)


def spectra(deleted):
    # Compute H32 spectra by joining two H16 halves. Restrict only the
    # first half by multiplying the entire input by a signed character.
    H = sign(walsh(16))
    sites = np.arange(deleted, 16)
    pivot = []
    for j in sites:
        view = H[pivot + [j]]
        if np.unique(np.c_[view, -view], axis=1).shape[1] == 2 << len(pivot):
            pivot.append(j)
    assert len(pivot) == 5
    free = sorted(set(sites) - set(pivot))
    second = spectra16()
    catalog = set()
    for mask in range(1 << len(free)):
        first = np.ones(16, dtype=np.int16)
        first[:deleted] = 0
        first[free] = sign(digits(mask, len(free)))
        values = abs(first @ H)
        merged = np.hstack([second + values, abs(second - values)])
        merged.sort(axis=1)
        catalog.update(merged.astype(np.uint8).view('V32').ravel().tolist())
    return sorted(tuple(v[::-1]) for v in catalog)


def pair(A):
    top = np.repeat(A, A.shape[1], axis=1)
    bottom = np.tile(A, (1, A.shape[1]))
    return np.block([[top, 1-top], [bottom, bottom]])


def block64():
    # Independent row toggles at three sites restore three deleted signs.
    profiles = spectra(3)
    assert len(profiles) == 283
    hist = []
    for vec in profiles:
        bins = [0]*33
        for x in vec:
            for j in range(4):
                bins[abs(x + 3 - 2*j)] += comb(3, j)
        hist.append(bins)
    C = np.array(hist, dtype=np.int64)
    m = np.arange(33, dtype=np.int64)
    bound = 2*int((C @ np.maximum.outer(m, m) @ C.T).max())
    A = np.concatenate([walsh(32) ^ digits(i, 32)[:, None] for i in range(8)], axis=1)
    return pair(A), digits(382403200 + (66389504 << 32), 64), bound

# Global upper bound for the depth-four construction of PR 1162.
def leaf_costs():
    types = spectra(0)
    assert len(types) == 40
    costs = {}
    for amplitudes in types:
        # Reduce each cost by its individual minimum before recursing.
        rows = [[24*i*i-17*i*a for i in range(9)] for a in amplitudes]
        start = 3072 + sum(map(min, rows))
        assert start >= 0
        extra = [[v-min(row) for v in row] for row in rows]
        counts = [0]*9

        def search(pos, cap, cost):
            if pos == 32:
                key = tuple(counts)
                costs[key] = min(cost, costs.get(key, 113))
                return
            for w in range(cap+1):
                value = cost + extra[pos][w]
                if value <= 112:
                    counts[w] += 1
                    search(pos+1, w, value)
                    counts[w] -= 1

        search(0, 8, start)
    return costs


def compatible(u, v):
    # Match entries in descending order of the left weights. Equal left
    # weights may be paired with right weights in nondecreasing order.
    r = len(v)-1
    big = [i for i in range(r, 1, -1) for _ in range(u[i])]
    unused = list(v)
    root = [0]*(1+r//2)

    def visit(pos, low):
        if pos == len(big):
            # By parity balance the remaining zeroes and ones are forced.
            t = root.copy()
            for a, count in enumerate(unused):
                t[a//2] += count
                t[(a+1)//2] += count
            yield tuple(t)
            return
        i = big[pos]
        for j in range(max(i % 2, low), r-i+1, 2):
            if not unused[j]:
                continue
            plus, minus = (i+j)//2, abs(i-j)//2
            root[plus] += 1
            root[minus] += 1
            unused[j] -= 1
            again = pos+1 < len(big) and big[pos+1] == i
            yield from visit(pos+1, j if again else 0)
            unused[j] += 1
            root[plus] -= 1
            root[minus] -= 1

    yield from visit(0, 0)


def advance(costs, cap):
    by_parity = {}
    for hist, cost in costs.items():
        by_parity.setdefault(sum(hist[1::2]), []).append((cost, hist))
    result = {}
    for targets in by_parity.values():
        targets.sort()
        for idx, (a, h) in enumerate(targets):
            for j in range(idx+1):
                b, g = targets[j]
                if a+b > cap:
                    break
                for key in compatible(h, g):
                    if a+b < result.get(key, cap+1):
                        result[key] = a+b
    return result


def merge_bound():
    costs = leaf_costs()
    assert len(costs) == 4857
    for cap, size in [(112, 1450), (112, 91), (224, 19)]:
        costs = advance(costs, cap)
        assert len(costs) == size
        if size == 91:
            assert min(costs.values()) == 68
    gap = min(v+costs[h[::-1]] for h, v in costs.items() if h[::-1] in costs)
    assert gap == 316
    return 2*(98304-gap)//17


# Order-512 mathematical witness of darbybailey, PR 1162. Permutations
# are given relative to sorted sign-normalized columns at each child.
INPUT512 = 0xc3f030003fc000003fc000003fc000035c60700333c0f00063a0100333c0f00063a0100063a0100333c0f00333c0f00063a0100063a0100333c0f00333c0f00
MATCH = [
    bytes.fromhex("a61031dedc5019cdc5e612be690054a8520b807e35c3b3b21b7325ea6c6d0d3faccc5da33dc94fb116d9efe9036a7755df3040ff39b665668e1e797afba751d036cabc0a3e4a4784d4728382f19f6e6f24422d2ed54867bb7038a5872caea0a1c63bf20e4b3246ba1d3c63faed6b7675d6f6270268db5664e0741cf8a40728f709295bf9069c8bc09ba997ebfcbf08d78a89ec9404e2c2e345b9b4ddf00cbde55e5f61d2785a8fc74498f5b72fd33a1490911f0f7d7c2b8d7bb8c1b52a183437d19e0558858671e1999a1a49fe26ce21aa88fd954111d8174eb0c89d5ca2533360f3929315dae48c4d4c62cb817fadf457ab9601e813e7c4224323af20cf59ee"),
    bytes.fromhex("00680203754c067608040a5f0c4b560f1038123f7015165a055c1a501c6c1e1f7c52220b2414444e1d462a0e2c432e18304f3227602b360d35393a6e013d3e374841547e1145234272494a51584d286267073c537155195731596b5b745d5e21786113632f65666a256933264064476f3b293473201b7b7709797a6d2d7d177f"),
    bytes.fromhex("616a6d7f7d4669531f7e062c641b4267595d62313e12432d6b262a2e074b720a276e32367c5a3b7a0976301365343a40000550544c486f3c56080b66370c2204237b4d5f51443977103d20736c4f587015711a5b552f29283f0e03384e1d45196063784a11745e3368171c1e492b14215c1825247935570116520247750f0d41"),
    bytes.fromhex("0103262c31093d0029211c1f143f1d0f10393622022e073733160524350d043b1208151a0b130e2b3e2819233c1e2d27200a3a11382a342f17321b18300c2506"),
    bytes.fromhex("0103262c31093d0029211c1f143f1d0f10393622022e073733160524350d043b1208151a0b130e2b3e2819233c1e2d27200a3a11382a342f17321b18300c2506"),
    bytes.fromhex("2f2736243b28023f1822151b1e05123033161c0021313d0a25292a1f090b1d20370d031138320e0c3e2d3a1a1714060801393c2e0719130435232c2b34260f10"),
    bytes.fromhex("362f06391a003d271c1733301e013a0f2b1b263c2904220c121f15342e322c0235130d110b2a202d371d3b1603192414180a3e21310e282338093f2507080510"),
    bytes.fromhex("000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f"),
    bytes.fromhex("100104030f1e0a0b08090c1c170d0e12000605131415021f18191a1b161d1107"),
    bytes.fromhex("000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f"),
    bytes.fromhex("100104030f1e0a0b08090c1c170d0e12000605131415021f18191a1b161d1107"),
    bytes.fromhex("171c0205041e061f13031d0d1b1a0e08100914151819010012160b0c070a110f"),
    bytes.fromhex("1b0016130e040f0714111d1c0c0d0103100a1e1809021a17150b05061f120819"),
    bytes.fromhex("1c0102030405061f08090a0b0c0d0e0f101112131415161718191a1b001d1e07"),
    bytes.fromhex("1c03081e14061a02120c010b1f0d0e0910170a0f111316000515181d04191b07"),
]


def block512():
    first = sorted(sum(int(b) << i for i, b in enumerate(v)) for v in walsh(32))
    level = [first]*16
    n = 32
    while n < 512:
        out = []
        for j in range(len(level)//2):
            a, b = level[2*j:2*j+2]
            perm = MATCH[len(level)//2-1+j]
            assert sorted(perm) == list(range(n))
            packed = [a[i] | (b[p] << n) for i, p in enumerate(perm)]
            flip = ((1 << n)-1) << n
            out.append(sorted(packed + [x ^ flip for x in packed]))
        level = out
        n *= 2
    return np.stack([digits(x, n) for x in level[0]], axis=1), digits(INPUT512, n), merge_bound()


def flat(n):
    half = (n.bit_length()-1)//2
    assert 1 << (2*half) == n
    return np.array([((x >> half) & x).bit_count() % 2 for x in range(n)], np.uint8)


def restriction():
    # Williamson order 36, restrict to a supported constant-magnitude input.
    i = np.arange(9)
    delta = (i[:, None]-i) % 9
    maps = [(1,2,3,4), (-2,1,-4,3), (-3,4,1,-2), (-4,-3,2,1)]

    def little(a):
        positive = (delta == 0) | (delta == abs(a)) | (delta == 9-abs(a))
        return (positive == (a < 0)).astype(np.uint8)

    W = np.block([[little(a) for a in row] for row in maps])
    assert np.array_equal(sign(W) @ sign(W).T, 36*np.eye(36, dtype=np.int16))
    use = np.flatnonzero(np.arange(36) % 9)
    B = W[np.ix_(use, use)].T
    text = '-+--++-++-+-+-+---++--++----++++'
    x = np.array([c == '-' for c in text], dtype=np.uint8)
    assert np.all(abs(sign(x) @ sign(B)) == 6)
    return B, x


def kron(A, B):
    return (np.kron(sign(A), sign(B)) < 0).astype(np.uint8)


def other_blocks():
    for d in range(5):
        n = 1 << d
        width = 1 << (n-1)
        A = ((np.arange(width) >> np.arange(n)[:, None]) % 2).astype(np.uint8)
        s = sum(comb(n, j) * abs(n-2*j) for j in range(n+1))//2
        yield d, (A, digits(0, n), s)
    yield 6, block64()
    B, x = restriction()
    for d, D, v, amplitude in [(7, walsh(16), flat(16), 10), (8, B, x, 15)]:
        A = pair(kron(walsh(4), D))
        witness = np.concatenate([kron(flat(4), v), np.tile(v, 4)])
        yield d, (A, witness, A.shape[1]*amplitude)
    yield 9, block512()
    yield 10, (walsh(1024), flat(1024), 32*1024)
    yield 11, (kron(walsh(64), B), kron(flat(64), x), 48*2048)


def evaluate(h, shared):
    entries = dict(shared)
    entries[5] = block32(h-6, LABELS[h-6])
    if h == 25:
        entries[12] = walsh(4096), flat(4096), 64*4096
    blocks = []
    bound = 0
    for d in range(len(entries)):
        A, u, score = entries[d]
        a, b = A.shape
        assert a == 2**d and b & (b-1) == 0 and a*b <= 1 << (h-1)
        assert A.dtype == u.dtype == np.uint8 and A.max() <= 1 and u.max() <= 1
        y = sign(u).astype(np.int32) @ sign(A).astype(np.int32)
        assert int(abs(y).sum()) == score
        v = (y < 0).astype(np.uint8)
        copies = (1 << (h-1))//(a*b)
        central = 2*d == h-1
        if central:
            assert np.array_equal(A, A.T) and np.array_equal(u, v)
        bound += (1 if central else 2) * copies*score
        blocks.append((A, u, v))
        print(h, d, b, copies, score*copies, flush=True)
    n = 1 << h
    return blocks, (n*(n-1)//2 - bound)//2


def encode(h, blocks):
    # Independently decodable complete trees and level tables.
    import base64
    import lzma
    out = []
    for d, (A, u, v) in enumerate(blocks):
        raw = np.packbits(A, bitorder='little').tobytes()
        packed = base64.b64encode(lzma.compress(raw, preset=3)).decode('ascii')
        out.append([A.shape[1], packed])
    return json.dumps(dict(height=h, left='heap', right='heap',
                           xor_tables=out), separators=(',', ':'))


def decode(record):
    import base64
    import lzma
    obj = json.loads(record)
    h = obj['height']
    assert obj['left'] == obj['right'] == 'heap'
    assert len(obj['xor_tables']) == (h+1)//2
    tables = []
    for d, (width, data) in enumerate(obj['xor_tables']):
        code = np.frombuffer(lzma.decompress(base64.b64decode(data)), dtype=np.uint8)
        bits = np.unpackbits(code, count=width << d, bitorder='little')
        tables.append(bits.reshape(1 << d, width))
    return h, tables


def parents(h):
    # Vertices 1 to 2*n-1. The root's parent is zero.
    return np.arange(1, 2 << h, dtype=np.uint32) >> 1


def matching(h, tables):
    n = 1 << h
    output = np.empty(n, dtype=np.uint32)
    for lo in range(0, n, 1 << 18):
        x = np.arange(lo, min(n, lo+(1 << 18)), dtype=np.uint32)
        y = np.zeros_like(x)
        for e in range(h):
            d = h-1-e
            A = tables[min(d, e)]
            prefix = x >> (e+1)
            mask = A.shape[1]-1
            toggle = A[prefix, y & mask] if d <= e else A[y, prefix & mask]
            y <<= 1
            y |= ((x >> e) & 1) ^ toggle
        output[lo:lo+len(x)] = y
    return output


def positions(h, blocks):
    # Rank of each leaf with the optimizing flips on its own path.
    n = 1 << h
    rank = np.empty(n, dtype=np.uint32)
    for lo in range(0, n, 1 << 18):
        x = np.arange(lo, lo+(1 << 18), dtype=np.uint32)
        y = x.copy()
        for d in range(h):
            k = h-1-d
            _, row, col = blocks[min(k, d)]
            flip = row if d <= k else col
            y ^= flip[(x >> (k+1)) & (len(flip)-1)].astype(np.uint32) << k
        rank[lo:lo+len(x)] = y
    return rank


def crossings(permutation, h):
    # Stable binary partitions. Each prefix group contains 2^j keys,
    # exactly half with next bit 0. Count 1-before-0 inside the groups.
    n = 1 << h
    total = 0
    for j in range(h-1, -1, -1):
        half = 1 << j
        groups = n // (2*half)
        zero = (permutation & half) == 0
        indices = np.flatnonzero(zero)
        assert len(indices) == n//2
        baseline = groups*half*(half-1)//2 + half**2*groups*(groups-1)
        total += int(indices.sum(dtype=np.int64))-baseline
        nxt = np.empty_like(permutation)
        nxt[:n//2] = permutation[indices]
        del indices
        nxt[n//2:] = permutation[~zero]
        permutation = nxt
    return total


def verify(h, shared):
    blocks, target = evaluate(h, shared)
    record = encode(h, blocks)
    print("bytes", len(record), flush=True)
    height, decoded = decode(record)
    assert h == height
    for A, (expected, _, _) in zip(decoded, blocks):
        assert np.array_equal(A, expected)
    n = 1 << h
    p = parents(h)
    assert len(p) == 2*n-1 and p[0] == 0
    assert np.array_equal(p[1::2], p[2::2])
    assert np.array_equal(p[2::2], np.arange(1, n, dtype=np.uint32))
    del p
    m = matching(h, decoded)
    assert np.array_equal(m[m], np.arange(n, dtype=np.uint32))
    print("matching", hashlib.sha256(m.astype('<u4', copy=False)).hexdigest(), flush=True)
    rank = positions(h, blocks)
    assert np.all(np.bincount(rank, minlength=n) == 1)
    sequence = np.empty_like(m)
    sequence[rank] = rank[m]
    del m, rank
    actual = crossings(sequence, h)
    assert target == actual
    print("leaves", n, "minimum", actual, flush=True)
    print(record)
    return actual


def main():
    if sys.argv[1:] == ['--expand']:
        h, t = decode(sys.stdin.readline())
        for a in (parents(h), parents(h), matching(h, t)):
            sys.stdout.buffer.write(a.astype('<u4', copy=False).tobytes())
        return
    common = dict(other_blocks())
    a = verify(24, common)
    b = verify(25, common)
    assert (a, b) == (70368716311968, 281474920848712)
    print(json.dumps(dict(interval=[str(a), str(a)])))


if __name__ == '__main__':
    main()
