"""Integer certificate for the ordinary GC cell (14, 6, 7)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 14, 6, 7, 9792
FULL = (1 << N) - 1

# Quadratic coset indices of #717, in variable-pair order 01,02,03,12,13,23.
COSET_PAIRS = (
    (1, 7), (1, 21), (1, 26), (1, 32), (1, 44), (1, 59), (2, 9), (2, 18), (2, 30), (2, 39),
    (2, 40), (2, 53), (3, 2), (3, 14), (3, 20), (3, 25), (3, 37), (3, 43), (3, 55), (3, 56),
    (4, 3), (4, 12), (4, 17), (4, 45), (4, 54), (4, 58), (5, 1), (5, 15), (5, 19), (5, 28),
    (5, 38), (5, 42), (5, 48), (5, 61), (6, 27), (6, 36), (7, 4), (7, 8), (7, 31), (7, 35),
    (7, 49), (7, 62), (8, 4), (8, 11), (8, 22), (8, 42), (8, 49), (8, 61), (9, 17), (9, 46),
    (10, 5), (10, 8), (10, 19), (10, 31), (10, 38), (10, 41), (10, 52), (10, 58), (11, 3), (11, 15),
    (11, 24), (11, 36), (11, 54), (11, 57), (16, 2), (16, 13), (16, 31), (16, 35), (16, 52), (16, 56),
    (17, 24), (17, 39), (20, 4), (20, 11), (20, 23), (20, 25), (20, 37), (20, 40), (20, 50), (20, 62),
    (21, 9), (21, 20), (21, 27), (21, 34), (21, 46), (21, 53), (24, 9), (24, 54), (25, 5), (25, 10),
    (25, 23), (25, 25), (25, 38), (25, 43), (25, 48), (25, 60), (30, 18), (30, 45), (31, 1), (31, 13),
    (31, 22), (31, 42), (31, 55), (31, 56), (32, 15), (32, 20), (32, 24), (32, 33), (32, 46), (32, 51),
    (34, 6), (34, 57), (36, 29), (36, 34), (38, 0), (38, 13), (38, 22), (38, 26), (38, 35), (38, 44),
    (38, 49), (38, 63), (40, 3), (40, 14), (40, 21), (40, 25), (40, 32), (40, 47), (40, 50), (40, 60),
    (42, 2), (42, 13), (42, 16), (42, 44), (42, 55), (42, 59), (45, 12), (45, 51), (47, 6), (47, 20),
    (47, 27), (47, 33), (47, 45), (47, 58), (48, 7), (48, 10), (48, 16), (48, 28), (48, 38), (48, 41),
    (48, 53), (48, 59), (51, 30), (51, 33), (52, 1), (52, 22), (52, 26), (52, 32), (52, 47), (52, 61),
    (55, 15), (55, 18), (55, 29), (55, 36), (55, 40), (55, 51), (56, 6), (56, 17), (56, 29), (56, 39),
    (56, 40), (56, 58), (59, 8), (59, 21), (59, 26), (59, 35), (59, 47), (59, 52), (61, 7), (61, 11),
    (61, 16), (61, 44), (61, 49), (61, 62), (62, 3), (62, 12), (62, 30), (62, 34), (62, 53), (62, 57),
)


def span(rows):
    values = [0]
    for row in rows:
        values += [x ^ row for x in values]
    return values


def construct():
    # Evaluate on points 2,...,15. Fix C at 0 and A at 1 before deletion.
    variables = [sum(((p >> k) & 1) << (p-2) for p in range(2, 16))
                 for k in range(4)]
    linear = variables[1:]
    quadratic = [x & y for x, y in combinations(variables, 2)]
    low, quad = span(linear), span(quadratic)
    assert len(set(low)) == 8 and len(set(quad)) == 64
    assert len(COSET_PAIRS) == len(set(COSET_PAIRS)) == 190
    blocks = []
    sizes = []
    for a, b in COSET_PAIRS:
        assert 0 < a < 64 and 0 <= b < 64
        masks = [FULL ^ variables[0] ^ quad[a] ^ x for x in low]
        chosen = [g for g in masks if g.bit_count() == W]
        sizes.append(len(chosen))
        blocks.extend((g, b) for g in chosen)
    assert sizes.count(6) == 148 and sizes.count(8) == 42
    assert len(blocks) == len(set(blocks)) == 1224
    assert len({g for g, b in blocks}) == 224
    words = []
    for g, b in blocks:
        for v in low:
            t = quad[b] ^ v
            words.append(''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                                 for i in range(N)))
    words.sort()
    assert (N, D, W, M) == (14, 6, 7, 9792)
    assert M > max(7424, 2*3712, 2*4096)
    assert len(words) == len(set(words)) == M
    for word in words:
        assert type(word) is str and len(word) == 14
        assert set(word) <= set("ACGT")
        assert word.count("C") + word.count("G") == 7
    # Bind the search for local exchanges to the literal output.
    decoded = {(sum((c in 'CG') << i for i, c in enumerate(w)),
                sum((c in 'TG') << i for i, c in enumerate(w))) for w in words}
    assert decoded == {(g, quad[b] ^ v) for g, b in blocks for v in low}
    return words, blocks, linear, quadratic


def all_distances(words):
    # Bit k in a column means that word k carries that letter here.
    columns = []
    for column in zip(*words, strict=True):
        masks = {}
        for letter in 'ACGT':
            data = bytearray((M+7)//8)
            for k, c in enumerate(column):
                if c == letter:
                    data[k//8] |= 1 << (k % 8)
            masks[letter] = int.from_bytes(data, 'little')
        columns.append(masks)
    assert len(columns) == 14
    hist = [0]*15
    for k, word in enumerate(words):
        # Count equal positions in every lane with bit-sliced binary adders.
        prior = (1 << k) - 1
        bits = [prior & columns[i][c] for i, c in enumerate(word)] + [0]
        digits = []
        while len(bits) > 1:
            carries = []
            while len(bits) > 1:
                x, y, z = bits.pop(), bits.pop(), bits.pop()
                w = x ^ y
                carries.append((x & y) | (w & z))
                bits.append(w ^ z)
            digits.append(bits[0])
            bits = carries
        digits.append(bits[0])
        # Only compare with earlier words. Nine or more equal letters fail.
        a, b, c, d = digits
        assert not (prior & d & (a | b | c))
        bins = [prior]
        for x in (d, c, b, a):
            nxt = []
            for mask in bins:
                yes = mask & x
                nxt.extend((mask ^ yes, yes))
            bins = nxt
        for matches, mask in enumerate(bins):
            if matches > N:
                assert not mask
                continue
            hist[N-matches] += mask.bit_count()
    assert not any(hist[:D]) and hist[D] and sum(hist) == comb(M, 2)
    assert hist[D:] == [697888, 1442976, 3128704, 7069984, 10768096,
                        11127776, 8706400, 4078176, 916736]
    return hist


def maximality(blocks, linear, quadratic):
    # Low masks modulo the eight linear functions. The first six quotient
    # basis vectors are the quadratics, so translating block b XORs b.
    basis = linear + quadratic
    covered = set(span(basis))
    for i in range(N):
        if 1 << i not in covered:
            basis.append(1 << i)
            covered.update([v ^ (1 << i) for v in covered])
    space = span(basis)
    assert len(space) == len(set(space)) == 16384
    cls = [0]*16384
    for i, t in enumerate(space):
        cls[t] = i >> 3
    # One 16-bit lane for each of the 2048 quotient classes. Every
    # partial sum counts a subset of at most M words, so no carries.
    assert M < 65536
    totals = {g: 0 for g in range(16384) if g.bit_count() == W}
    swaps = []
    for bit in range(6):
        shift = 16 << bit
        swaps.append(((1 << 32768) - 1) // ((1 << shift) + 1))
    units = [1 << i for i in range(N)]
    for u in range(16384):
        r = u.bit_count()
        if r >= D or r % 2:
            continue
        inside = span([p for p in units if p & u])
        outside = [p for p in units if not p & u]
        counts = bytearray(4096)
        for k in range(D-r):
            for bits in combinations(outside, k):
                y = sum(bits)
                for z in inside:
                    counts[2*cls[y | z]] += 1
        row = [int.from_bytes(counts, 'little')]
        for bit, mask in enumerate(swaps):
            shift = 16 << bit
            row += [((x & mask) << shift) | ((x >> shift) & mask) for x in row]
        for g, b in blocks:
            target = g ^ u
            if target in totals:
                totals[target] += row[b]
    # Every member of a selected block has just one hit (itself).
    # Move these lanes out of the range 0..8 before scanning.
    assert M + 8 < 32768
    for g, b in blocks:
        assert (totals[g] >> (16*b)) & 65535 == 1
        totals[g] += 8 << (16*b)
    one = ((1 << 32768)-1)//65535
    guard = one << 15
    nine = 9*one
    small = []
    for g, v in totals.items():
        # Guard bits prevent borrows. All original counts are below 2**15.
        flags = guard & ~v & ~((v | guard) - nine)
        while flags:
            b = (flags.bit_length()-1)//16
            flags ^= 1 << (16*b+15)
            n = (v >> (16*b)) & 65535
            assert 2 <= n <= 8
            small.append((g, b, n))
    counts = [8*sum(n == k for g, b, n in small) for k in range(2, 9)]
    assert counts == [64, 704, 864, 752, 2496, 5456, 8224]
    seen = len(totals)*16384 - M
    assert seen == 56220096
    del totals
    check_exchanges(blocks, space, small)
    return dict(outside_words=seen, minimum_neighbors=2,
                counts_by_degree_2_to_8=counts, max_removed_checked=8)


def check_exchanges(blocks, space, small):
    # Number each codeword by block and the three index bits of its translation.
    neighbors = []
    for g, b, n in small:
        t = space[8*b]
        ids = []
        for i, (h, a) in enumerate(blocks):
            diff = g ^ h
            if diff.bit_count() >= D:
                continue
            for v in range(8):
                if (diff | (t ^ space[8*a+v])).bit_count() < D:
                    ids.append(8*i+v)
        assert len(ids) == n
        for x in range(8):
            neighbors.append(frozenset(i ^ x for i in ids))
    assert len(set(neighbors)) == len(neighbors) == 18560
    incident = [[] for _ in range(M)]
    for s in neighbors:
        for i in s:
            incident[i].append(s)
    # Grow all unions connected by nonempty intersection, up to size eight.
    seen = set(neighbors)
    todo = list(seen)
    maxima = [0]*9
    while todo:
        u = todo.pop()
        adjacent = set().union(*(incident[i] for i in u))
        count = sum(s <= u for s in adjacent)
        maxima[len(u)] = max(maxima[len(u)], count)
        assert count <= len(u)
        if len(u) < 8:
            for s in adjacent:
                v = u | s
                if len(v) <= 8 and v not in seen:
                    seen.add(v)
                    todo.append(v)
    assert maxima[2:] == [1, 1, 2, 2, 4, 3, 4]


# Every tuple represents the sum of the kernel and its class interchange.
BASE = {
    (0, 0, 2): 26896571720762016,
    (0, 0, 3): 2875215402066147,
    (0, 0, 4): 184131186669300,
    (0, 0, 5): 7512921601444,
    (1, 0, 0): 56391379547181662208,
    (1, 0, 1): 11023794469732462592,
    (1, 0, 2): 1234734426295000576,
    (1, 0, 3): 112692272596187120,
    (1, 0, 4): 10380525880550418,
    (1, 0, 5): 1226895027361167,
    (1, 0, 6): 275229921194976,
    (1, 1, 0): 48994120280514412544,
    (1, 1, 1): 8742007329708638208,
    (1, 1, 2): 890619815653380096,
    (1, 1, 3): 71180054387999984,
    (1, 1, 4): 5158305160904657,
    (1, 1, 5): 345993935503644,
    (2, 0, 0): 47208294968061386752,
    (2, 0, 1): 8984091191939397632,
    (2, 0, 2): 945514553474086400,
    (2, 0, 3): 75392896537968800,
    (2, 0, 4): 4902957706769208,
    (2, 1, 0): 105946323493608112128,
    (2, 1, 1): 17604243572742791168,
    (2, 1, 2): 1594856320230699008,
    (2, 1, 3): 101551443071750416,
    (2, 1, 4): 4291835610484998,
    (2, 2, 0): 33465419858077290496,
    (2, 2, 1): 4732741849028770816,
    (2, 2, 2): 281276614110985984,
    (2, 2, 5): 1920661060885566,
    (3, 0, 0): 66170449514886873088,
    (3, 0, 1): 12477211003678994432,
    (3, 0, 2): 1387311040751094016,
    (3, 0, 3): 139229404274255552,
    (3, 0, 4): 22405949747646120,
    (3, 1, 0): 83591829269874229248,
    (3, 1, 1): 12138869148555235328,
    (3, 1, 2): 761441879332379904,
    (3, 2, 0): 54349355670847430656,
    (3, 2, 1): 5598676647609196544,
    (3, 2, 4): 59456639249571448,
    (3, 3, 0): 4438013514383307776,
    (3, 3, 3): 85577027013136288,
    (3, 3, 4): 77019324311822512,
    (4, 0, 0): 10197659142718255104,
    (4, 0, 1): 1133073238079805184,
    (4, 1, 0): 85617560519382843392,
    (4, 1, 1): 9513062279931441152,
    (4, 2, 0): 12323091889891471360,
    (4, 2, 3): 342308108052541184,
    (4, 3, 1): 73266561568793056,
    (4, 3, 2): 18316640392201148,
    (4, 4, 1): 7667213693430408192,
    (4, 4, 2): 1916803423357601280,
    (5, 0, 1): 3420446051706793472,
    (5, 1, 0): 24646183779783163904,
    (5, 2, 1): 91583201961049360,
    (5, 3, 0): 6926693235481280512,
    (5, 3, 1): 17066100695731240960,
    (5, 4, 1): 21587556533767589888,
    (5, 5, 1): 18415200359333588992,
    (6, 0, 0): 25287759065120497664,
    (6, 1, 0): 102010211970414624768,
    (6, 1, 1): 37705458378912464896,
    (6, 2, 0): 86067097711770419200,
    (6, 5, 1): 368616985446118457344,
    (6, 6, 1): 347866233993225437184,
    (7, 0, 0): 1996820617722551861248,
    (7, 1, 0): 671027110902143385600,
    (7, 5, 0): 285170155924754268160,
    (3, 0, 3, 0): 388605732526659796992,
    (3, 3, 0, 0): 31438287460693577728,
    (5, 0, 0, 0): 3177579031238780911616,
    (6, 0, 0, 0): 10358751789007767601152,
}

COEFF = {
    (0, 0, 2): 26091721370166100,
    (0, 0, 3): 2789177740894447,
    (0, 0, 4): 178621263260289,
    (0, 0, 5): 7288105678891,
    (1, 0, 0): 56929391777361870848,
    (1, 0, 1): 11054352218419636224,
    (1, 0, 2): 1231405748331190528,
    (1, 0, 3): 111739315783829504,
    (1, 0, 4): 10213910341360526,
    (1, 0, 5): 1193789356143103,
    (1, 0, 6): 264170300654088,
    (1, 1, 0): 49263767191472521216,
    (1, 1, 1): 8759308967295209472,
    (1, 1, 2): 889576987100148736,
    (1, 1, 3): 70855965771458680,
    (1, 1, 4): 5113704921763715,
    (1, 1, 5): 341354520660786,
    (2, 0, 0): 47005207282794373120,
    (2, 0, 1): 8927356628452743168,
    (2, 0, 2): 939194157982294528,
    (2, 0, 3): 74957729912264000,
    (2, 0, 4): 4885338397205335,
    (2, 1, 0): 106979169102879883264,
    (2, 1, 1): 17706196787431063552,
    (2, 1, 2): 1596235622752430848,
    (2, 1, 3): 100740960188756320,
    (2, 1, 4): 4156177650100494,
    (2, 2, 0): 33544016211602329600,
    (2, 2, 1): 4736921406148426752,
    (2, 2, 2): 281297316370540704,
    (2, 2, 5): 1919438028201932,
    (3, 0, 0): 63331412091971592192,
    (3, 0, 1): 11459243987360647168,
    (3, 0, 2): 1142995779162498688,
    (3, 0, 3): 79041576988550352,
    (3, 1, 0): 83739557347911598080,
    (3, 1, 1): 12153894283518943232,
    (3, 1, 2): 763139193816368640,
    (3, 1, 3): 212396828072418,
    (3, 2, 0): 55053683733463531520,
    (3, 2, 1): 5664209681980341248,
    (3, 2, 4): 60105248830586904,
    (3, 3, 0): 4258085645279375360,
    (3, 3, 3): 82198082833009424,
    (3, 3, 4): 73978274549708544,
    (4, 0, 0): 8222425477476775936,
    (4, 0, 1): 913602830830743936,
    (4, 1, 0): 86551558316045910016,
    (4, 1, 1): 9616839812894005248,
    (4, 2, 0): 11836523927953455104,
    (4, 2, 3): 328792331332038016,
    (4, 3, 1): 67004850496063064,
    (4, 3, 2): 16751212624014838,
    (4, 4, 1): 7901691839077316608,
    (4, 4, 2): 1975422959769323008,
    (5, 0, 1): 3718010950020172800,
    (5, 1, 0): 23673047855905009664,
    (5, 2, 1): 83756063120072976,
    (5, 3, 0): 5927689605780887552,
    (5, 3, 1): 17285306079599896576,
    (5, 4, 1): 21805401705251241984,
    (5, 5, 1): 18762514660142383104,
    (6, 0, 0): 25415295204183547904,
    (6, 1, 0): 102152840198818643968,
    (6, 1, 1): 37155415398667927552,
    (6, 2, 0): 80167306043344420864,
    (6, 5, 1): 364998283083003920384,
    (6, 6, 1): 349224522299657945088,
    (7, 0, 0): 2034521089552985358336,
    (7, 1, 0): 652040544614574325760,
    (7, 4, 0): 889478128213329313792,
    (7, 5, 0): 262004087951833137152,
    (3, 0, 3, 0): 384277946949548638208,
    (3, 3, 0, 0): 30497531257726369792,
    (5, 0, 0, 0): 3245555267715937599488,
    (6, 0, 0, 0): 10321850090299087388672,
}
FLIP = 685341511849133211648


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


def flip_score(r, j, t):
    # Within a GC support, account for flipping GC or AT low bits.
    if r:
        return 0
    if (j, t) in ((0, 0), (7, 7)):
        return 14
    if (j, t) in ((0, 7), (7, 0)):
        return -14
    return int(7-j+t == 10) + int(j+7-t == 10) - int(j+t == 10)


def check_flips():
    # The four translates in a fixed support are indexed by the two switches.
    for mask in range(16):
        orbit = {i for i in range(4) if (mask >> i) & 1}
        charge = sum(((i ^ 1) in orbit) + ((i ^ 2) in orbit)
                     - ((i ^ 3) in orbit) for i in orbit)
        assert charge <= (len(orbit) if len(orbit) >= 2 else 0)
    # At mutual distance >= 6, two four-sets intersect in at most one
    # point. A point is on at most four such sets, hence at most 14 sets.
    assert max(i for i in range(5) if 2*(4-i) >= D) == 1
    assert (N-1)//3 == 4 and N*4//4 == 14
    for j in range(8):
        for t in range(8):
            if j+t == 10:
                assert 14-j-t < D
            charge = 14*((j == t == 0) + (j == t == 7)
                         - ((j, t) in ((7, 0), (0, 7))))
            assert flip_score(0, j, t) == (charge + (t-j == 3)
                                            + (j-t == 3) - (j+t == 10))


def upper_bound(m, coeff, flip):
    assert type(flip) is int and flip >= 0
    assert sum(len(z) == 4 for z in coeff) == 4
    for z, weight in coeff.items():
        assert all(type(x) is int and x >= 0 for x in (*z, weight))
        assert weight > 0 and len(z) in (3, 4) and sum(z) > 0
        a, b, *rest = z
        assert a <= W and b <= N-W
        if len(rest) == 1:
            assert rest[0] <= min(W-a, N-W-b)
        else:
            c, d = rest
            assert c <= W-a and d <= N-W-b
        assert kernel(z, 0, 0, 0) > 0

    def score(r, j, t):
        full = sum(w*(kernel(z, r, j, t) + kernel(z, r, t, j))
                   for z, w in coeff.items())
        return full + flip*flip_score(r, j, t)

    diag = score(0, 0, 0)
    allowed = [score(r, j, t) for r in range(W+1)
               for j in range(W-r+1) for t in range(N-W-r+1)
               if 2*r+j+t >= D]
    off = max(allowed)
    floor = sum(2*w*collisions(z, m) for z, w in coeff.items() if len(z) == 4)
    gap = floor - m*diag - m*(m-1)*off
    assert len(allowed) == 170
    if flip == 0:
        assert m == 47193 and len(coeff) == 75
        assert diag == 4719284930454760992940056 and off == 5722922521470138904
        assert floor == 235463899181754963861530468352 and gap == 981257232933721839298920
    else:
        assert m == 47190 and len(coeff) == 76
        assert diag == 4718931986305450083548792 and off == 5551670358512915832
        assert floor == 235052603058728614704188227584
        assert gap == 3471538440629420109789984
    assert gap > 0
    return dict(excluded=m, classes=len(allowed), diagonal=diag, max_off=off,
                floor=floor, gap=gap)


def main():
    words, blocks, linear, quadratic = construct()
    counts = all_distances(words)
    local = maximality(blocks, linear, quadratic)
    base = upper_bound(47193, BASE, 0)
    check_flips()
    cert = upper_bound(47190, COEFF, FLIP)
    hi = cert['excluded'] - 1
    result = dict(problem='dna-codes-constant-gc-content', table='GC',
                  variant='ordinary-gc', n=N, d=D, w=W, size=M,
                  min_distance=D, lower_bound=M, upper_bound=hi, words=words,
                  unordered_pairs=counts, local_check=local,
                  base_certificate=base, upper_certificate=cert)
    first = json.dumps(result, separators=(',', ':'))
    last = json.dumps({'interval': [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == '__main__':
    main()
