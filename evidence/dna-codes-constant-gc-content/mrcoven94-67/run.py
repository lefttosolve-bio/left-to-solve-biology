"""Integer certificates for the ordinary constant-GC cell (15,6,7)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W = 15, 6, 7
LOWER, UPPER = 36480, 155375
FULL = (1 << N) - 1

# Quadratic coefficient indices of the packing from #686 and #717.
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
    out = [0]
    for row in rows:
        out += [x ^ row for x in out]
    return out


def construct():
    linear = [sum(((i >> k) & 1) << (i-1) for i in range(1, 16))
              for k in range(4)]
    quadratic = [x & y for x, y in combinations(linear, 2)]
    low, quad = span(linear), span(quadratic)
    assert len(set(low)) == 16 and len(set(quad)) == 64
    assert len(set(COSET_PAIRS)) == len(COSET_PAIRS) == 190
    blocks = []
    for a, b in COSET_PAIRS:
        assert 0 < a < 64 and 0 <= b < 64
        masks = [FULL ^ quad[a] ^ x for x in low]
        chosen = [g for g in masks if g.bit_count() == W]
        assert len(chosen) == 12
        blocks.extend((g, b) for g in chosen)
    assert len(set(blocks)) == len(blocks) == 2280
    words = []
    for g, b in blocks:
        for v in low:
            t = quad[b] ^ v
            words.append(''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                                 for i in range(N)))
    words.sort()
    assert len(words) == len(set(words)) == LOWER
    for word in words:
        assert len(word) == 15 and set(word) <= set('ACGT')
        assert word.count('G') + word.count('C') == 7
    # Independently match the literal output to the blocks used below.
    decoded = {(sum((c in 'CG') << i for i, c in enumerate(w)),
                sum((c in 'TG') << i for i, c in enumerate(w))) for w in words}
    assert len(decoded) == LOWER
    for g, b in blocks:
        for x in low:
            decoded.remove((g, quad[b] ^ x))
    assert not decoded
    return words, blocks, linear, quadratic


def all_distances(words):
    # Bit k in a column means that word k carries that letter here.
    columns = []
    for column in zip(*words, strict=True):
        masks = {}
        for letter in 'ACGT':
            data = bytearray((LOWER+7)//8)
            for k, c in enumerate(column):
                if c == letter:
                    data[k//8] |= 1 << (k % 8)
            masks[letter] = int.from_bytes(data, 'little')
        columns.append(masks)
    assert len(columns) == 15
    hist = [0]*16
    for k, word in enumerate(words):
        # Count equal positions in every lane with bit-sliced binary adders.
        prior = (1 << k) - 1
        bits = [prior & columns[i][c] for i, c in enumerate(word)]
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
        # Only compare with earlier words. Ten or more equal letters fail.
        a, b, c, d = digits
        assert not (prior & d & (b | c))
        bins = [prior]
        for x in (d, c, b, a):
            nxt = []
            for mask in bins:
                yes = mask & x
                nxt.extend((mask ^ yes, yes))
            bins = nxt
        for matches, mask in enumerate(bins):
            hist[N-matches] += mask.bit_count()
    assert not any(hist[:D]) and hist[D] and sum(hist) == comb(LOWER, 2)
    assert hist[D:] == [4202880, 9756288, 23947584, 62536320, 113971968,
                        144581760, 149425536, 103019904, 45002112, 8932608]
    return hist


def maximality(blocks, linear, quadratic):
    # Low masks modulo the 16 linear functions. The first six quotient
    # basis vectors are the quadratics, so translating block b XORs b.
    basis = linear + quadratic
    covered = set(span(basis))
    for i in range(N):
        if 1 << i not in covered:
            basis.append(1 << i)
            covered.update([v ^ (1 << i) for v in covered])
    space = span(basis)
    assert len(space) == len(set(space)) == 32768
    cls = [0]*32768
    for i, t in enumerate(space):
        cls[t] = i >> 4
    # One 16-bit lane for each of the 2048 quotient classes. Every
    # partial sum counts a subset of at most LOWER words, so no carries.
    assert LOWER < 65536
    totals = {g: 0 for g in range(32768) if g.bit_count() == W}
    swaps = []
    for bit in range(6):
        shift = 16 << bit
        swaps.append(((1 << 32768) - 1) // ((1 << shift) + 1))
    units = [1 << i for i in range(N)]
    for u in range(32768):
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
    assert LOWER + 8 < 65536
    for g, b in blocks:
        assert (totals[g] >> (16*b)) & 65535 == 1
        totals[g] += 8 << (16*b)
    one = ((1 << 32768)-1)//65535
    guard = one << 15
    nine = 9*one
    small = []
    for g, v in totals.items():
        # Guard bits prevent borrows. Lanes already having the high bit
        # set exceed eight and are masked out.
        flags = guard & ~v & ~((v | guard) - nine)
        while flags:
            b = (flags.bit_length()-1)//16
            flags ^= 1 << (16*b+15)
            n = (v >> (16*b)) & 65535
            assert 3 <= n <= 8
            small.append((g, b, n))
    counts = [16*sum(n == k for g, b, n in small) for k in range(3, 9)]
    assert counts == [192, 2304, 2304, 2592, 1152, 4032]
    check_exchanges(blocks, space, small)
    seen = len(totals)*32768 - LOWER
    assert seen == 210825600
    return {'outside_words': seen, 'minimum_neighbors': 3,
            'counts_by_degree_3_to_8': counts, 'max_removed_checked': 8}


def check_exchanges(blocks, space, small):
    # Number the members of block i by 16*i + j in span order.
    # Compute neighborhoods at class representatives, then translate.
    incident = [[] for _ in range(LOWER)]
    neighborhoods = []
    for g, b, n in small:
        hits = []
        for i, (h, c) in enumerate(blocks):
            u = g ^ h
            if u.bit_count() >= D:
                continue
            offset = (b ^ c) << 4
            for j in range(16):
                if (u | space[offset + j]).bit_count() < D:
                    hits.append(16*i + j)
        assert len(hits) == n
        for k in range(16):
            neighbors = {x ^ k for x in hits}
            for x in neighbors:
                incident[x].append(len(neighborhoods))
            neighborhoods.append(neighbors)
    assert len(neighborhoods) == 12576
    # In any triple of sets with union of size <= 8, some two
    # intersect, since each set has at least three elements. Their
    # union has size >= 7, so the third must meet that union too.
    joins = set()
    for group in incident:
        for i, j in combinations(group, 2):
            pair = neighborhoods[i] | neighborhoods[j]
            assert len(pair) >= 7
            if len(pair) <= 8:
                joins.add((i, j))
    assert len(joins) == 12672
    triples = set()
    for i, j in joins:
        pair = neighborhoods[i] | neighborhoods[j]
        nearby = {k for x in pair for k in incident[x]}
        for k in nearby - {i, j}:
            if len(pair | neighborhoods[k]) <= 8:
                triple = pair | neighborhoods[k]
                assert len(triple) == 8
                triples.add(frozenset(triple))
    assert len(triples) == 288
    for triple in triples:
        nearby = {k for x in triple for k in incident[x]}
        assert sum(neighborhoods[k] <= triple for k in nearby) == 3


WEIGHTS = {
    (0, 0, 2): 154061532887561440,
    (0, 0, 3): 21318358993247372,
    (0, 0, 4): 2019368677189956,
    (0, 0, 5): 168493208388970,
    (0, 0, 6): 12802608514506,
    (0, 1, 0): 2648049490398590976,
    (0, 1, 1): 2834694787981896192,
    (0, 1, 2): 478655289158334784,
    (0, 1, 3): 51141323437894520,
    (0, 1, 4): 4616068392175961,
    (0, 1, 5): 412309854352082,
    (0, 1, 6): 41071058051476,
    (0, 1, 7): 5306733354817,
    (0, 2, 0): 4227645952402201600,
    (0, 2, 1): 3343681692523615232,
    (0, 2, 2): 539375294406148480,
    (0, 2, 3): 55154577032480800,
    (0, 2, 4): 4626844272940711,
    (0, 2, 5): 337009989375923,
    (0, 3, 0): 8546405296518099968,
    (0, 3, 1): 4733642585681381376,
    (0, 3, 2): 724364762139311360,
    (0, 3, 3): 71064082512678104,
    (0, 3, 4): 5461359048083536,
    (0, 3, 5): 191952691456252,
    (0, 4, 1): 3346179970633484288,
    (0, 4, 2): 480174570588837888,
    (0, 4, 3): 27094199018501448,
    (0, 5, 0): 1336407433681973504,
    (0, 5, 1): 3680281829053575168,
    (0, 5, 2): 236062429021223360,
    (0, 7, 0): 21153445498449616896,
    (0, 8, 0): 1472083250116848517120,
    (1, 0, 0): 21138146948185415680,
    (1, 0, 1): 5108011713652477952,
    (1, 0, 2): 634208153863335296,
    (1, 0, 3): 59403311914083976,
    (1, 0, 4): 5108021771209677,
    (1, 0, 5): 477732596573913,
    (1, 0, 6): 63710617948021,
    (1, 1, 0): 37847740675371016192,
    (1, 1, 1): 7782270475729560576,
    (1, 1, 2): 872337665603045504,
    (1, 1, 3): 74289932553684304,
    (1, 1, 4): 5574298955289885,
    (1, 1, 5): 377013924429712,
    (1, 2, 0): 44514696521748905984,
    (1, 2, 1): 8677638249191185408,
    (1, 2, 2): 916234547311247104,
    (1, 2, 3): 71728858561430688,
    (1, 2, 4): 4730762848608361,
    (1, 2, 5): 264163028599595,
    (1, 3, 0): 42211189739058782208,
    (1, 3, 1): 7772960289014155264,
    (1, 3, 2): 712134797566165248,
    (1, 3, 3): 38233386013058296,
    (1, 3, 4): 340214451863792,
    (1, 4, 0): 34831275938181275648,
    (1, 4, 1): 5918684922013740032,
    (1, 4, 2): 377085054587896384,
    (1, 4, 4): 9665685682954324,
    (1, 5, 0): 26733467478485397504,
    (1, 5, 1): 3934273329865056768,
    (1, 5, 3): 82470786144970592,
    (1, 6, 0): 2858109592722189312,
    (1, 6, 2): 2006908054927789056,
    (1, 7, 0): 23729801378842058752,
    (1, 7, 1): 6006649911836451840,
    (1, 8, 0): 306976948122107838464,
    (2, 0, 0): 38881861047536959488,
    (2, 0, 1): 7309677715016412160,
    (2, 0, 2): 754047523397457792,
    (2, 0, 3): 57426433889251160,
    (2, 0, 4): 3401127393763494,
    (2, 1, 0): 62513934765992206336,
    (2, 1, 1): 11066710059956609024,
    (2, 1, 2): 1094427138199643136,
    (2, 1, 3): 80521647662951824,
    (2, 1, 4): 4601450905534179,
    (2, 2, 0): 59461257303972921344,
    (2, 2, 1): 9548023143899424768,
    (2, 2, 2): 790626896554464512,
    (2, 2, 3): 38058732591186984,
    (2, 3, 0): 49667429501296410624,
    (2, 3, 1): 7152507586977655808,
    (2, 3, 2): 434631439260403008,
    (2, 3, 5): 3104674689653913,
    (2, 4, 0): 29155255786578051072,
    (2, 4, 1): 3174279818469323264,
    (2, 4, 4): 37557675883560952,
    (2, 5, 0): 7259325125272394752,
    (2, 5, 1): 352980196226634048,
    (2, 5, 3): 221217137677936704,
    (2, 6, 1): 4145025576769454592,
    (2, 7, 0): 31945128515934081024,
    (3, 0, 0): 55082802462476386304,
    (3, 0, 1): 9801291587134406656,
    (3, 0, 2): 938622160367640704,
    (3, 0, 3): 59717704232367920,
    (3, 0, 4): 1690398396836532,
    (3, 1, 0): 69715104049825366016,
    (3, 1, 1): 11284778169736888320,
    (3, 1, 2): 942155840580870400,
    (3, 1, 3): 43106066627916888,
    (3, 2, 0): 55435021229362470912,
    (3, 2, 1): 7613838521940841472,
    (3, 2, 2): 425106765622141504,
    (3, 2, 4): 8977466791845382,
    (3, 3, 0): 31722870073066676224,
    (3, 3, 1): 3211802503696851456,
    (3, 3, 4): 34142309003616220,
    (3, 4, 0): 10414100835728166912,
    (3, 4, 1): 915142868536330624,
    (3, 4, 3): 28276550308657932,
    (3, 4, 4): 35617149372639980,
    (3, 5, 1): 4299646122840092160,
    (3, 5, 2): 1074911530710087296,
    (3, 6, 1): 14207452100976916480,
    (4, 0, 0): 34185077745228169216,
    (4, 0, 1): 4456933578194784256,
    (4, 1, 0): 51985696474590765056,
    (4, 1, 1): 6732773805163968512,
    (4, 1, 2): 140357586021376560,
    (4, 2, 0): 36704113176247922688,
    (4, 2, 1): 4177923684547766784,
    (4, 2, 3): 24472148691022120,
    (4, 3, 0): 7481320258681674752,
    (4, 3, 1): 723288654068926848,
    (4, 3, 3): 43457078275382496,
    (4, 4, 1): 5283271784264682496,
    (4, 4, 2): 1320817946066210816,
    (4, 5, 1): 15436984177756977152,
    (4, 5, 2): 3859246044439313408,
    (4, 6, 1): 24269878625183064064,
    (4, 7, 1): 37636286095617499136,
    (4, 8, 0): 141611521697633222656,
    (5, 0, 0): 23001912653878624256,
    (5, 0, 1): 2074506233006866944,
    (5, 1, 0): 43992711138568003584,
    (5, 1, 1): 6162373898470241280,
    (5, 3, 1): 7833621807112646656,
    (5, 4, 0): 808743018254232832,
    (5, 4, 1): 16868702009101494272,
    (5, 5, 1): 25499410701963411456,
    (5, 6, 1): 68771192609821499392,
    (5, 6, 2): 34438887460433043456,
    (5, 7, 1): 315823613244621127680,
    (5, 8, 0): 301706919441620205568,
    (6, 1, 1): 21361194925808889856,
    (6, 2, 0): 44741860016367837184,
    (6, 3, 0): 19077226713019154432,
    (6, 5, 1): 91161588700048015360,
    (6, 6, 1): 340468120351825985536,
    (6, 7, 1): 640266496236543148032,
    (6, 8, 0): 676076533827907616768,
    (7, 0, 0): 1332170263093995896832,
    (7, 1, 0): 1511103315582082875392,
    (7, 2, 0): 236023781506768863232,
    (7, 5, 0): 74724003181273202688,
    (7, 6, 0): 14896281682915594240,
    (7, 7, 0): 313754034517393145856,
    (0, 7, 0, 0): 3674975285673888579584,
    (1, 6, 0, 0): 1636334333096288321536,
    (2, 5, 0, 0): 496808140438183739392,
    (4, 3, 0, 0): 75869753069154222080,
    (5, 0, 1, 0): 1879912388203892703232,
    (5, 2, 0, 0): 511627591840538361856,
    (6, 1, 0, 0): 1748188048402088198144,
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


def upper_bound():
    m = UPPER + 1
    guarantee = 0
    psd = cells = 0
    for idx, multiplier in WEIGHTS.items():
        assert type(multiplier) is int and multiplier > 0
        assert len(idx) in (3, 4) and all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        assert a <= W and b <= N-W and sum(idx) > 0
        if len(idx) == 3:
            assert tail[0] <= min(W-a, N-W-b)
            psd += 1
        else:
            c, d = tail
            assert c <= W-a and d <= N-W-b
            guarantee += multiplier * collisions(idx, m)
            cells += 1
    assert (psd, cells) == (161, 7)

    def score(r, j, t):
        return sum(c * kernel(i, r, j, t) for i, c in WEIGHTS.items())

    diag = score(0, 0, 0)
    scores = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1)
              if 2*r + j + t >= D]
    assert len(scores) == 206
    ceiling = m * diag + m * (m-1) * max(scores)
    assert guarantee > ceiling
    assert guarantee - ceiling == 7059407946192925678218240
    return {"excluded": m, "pair_types": len(scores), "diagonal": diag,
            "max_off_diagonal": max(scores), "guarantee": guarantee,
            "ceiling": ceiling, "gap": guarantee - ceiling}


def main():
    assert (N, D, W) == (15, 6, 7)
    words, blocks, linear, quadratic = construct()
    hist = all_distances(words)
    extra = maximality(blocks, linear, quadratic)
    proof = upper_bound()
    record = json.dumps({"problem": "dna-codes-constant-gc-content",
                         "table": "GC", "variant": "ordinary-gc",
                         "n": N, "d": D, "w": W, "size": len(words),
                         "unordered_distances": hist, "maximality": extra,
                         "upper_certificate": proof, "words": words},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(proof["excluded"] - 1)]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
