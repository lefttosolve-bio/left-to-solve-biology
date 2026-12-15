"""An integer certificate for the reverse-complement entry (18,10,9)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W = 18, 10, 9
M = 737
F = (1 << N) - 1
MASK = (1 << W) - 1
P = (1, 0, 3, 2, 5, 4, 7, 6, 8)
ORDER = tuple(range(9)) + tuple(i+9 for i in reversed(P))
ROWS = (207300, 233832, 107938, 172769, 171650, 33679, 158979, 132921, 13863)
# Extra reverse-complement pairs, one raw (GC, low) mask pair per orbit.
EXTRA = (
    (7263, 119594), (7263, 142549), (7853, 86175), (7853, 175968),
    (10935, 66155), (10935, 195988), (12987, 129751), (14526, 226993),
    (15439, 45655), (15439, 216488), (15548, 59353), (15548, 202790),
    (15950, 25708), (15950, 236435), (20086, 56192), (20086, 205951),
    (20263, 248205), (22138, 9020), (22138, 253123), (22653, 180685),
    (23183, 114055), (26167, 16141), (27710, 1970), (27751, 93382),
    (27751, 168761), (27958, 163531), (28309, 126835), (28309, 135308),
    (29758, 111656), (29803, 158597), (30361, 71631), (30829, 24399),
    (30878, 2753), (30878, 259390), (31340, 35188), (35559, 127466),
    (35559, 134677), (40172, 5208), (40172, 256935), (41715, 79157),
    (42587, 20802), (42835, 236258), (43254, 18092), (43254, 244051),
    (43613, 157064), (44276, 251844), (44627, 226339), (45661, 131832),
    (46675, 68700), (47452, 107470), (47452, 154673), (47701, 195191),
    (47705, 7303), (52582, 62582), (52835, 35294), (52933, 72946),
    (52933, 189197), (53963, 101081), (53963, 161062), (54883, 61102),
    (54883, 201041), (55502, 63808), (55502, 198335), (57977, 48218),
    (57977, 254965), (58067, 149829), (59089, 120877), (59089, 141266),
    (59606, 50467), (59606, 211676), (60017, 75364), (60017, 186779),
    (60628, 43956), (60628, 218187), (61658, 15775), (61658, 246368),
    (62578, 88552), (62578, 173591), (69334, 106697), (70875, 160177),
    (71386, 88181), (71386, 173962), (71901, 17787), (71901, 244356),
    (76999, 256112), (77206, 97470), (79051, 61235), (79051, 200908),
    (79562, 14600), (80077, 74758), (80077, 187385), (80588, 127549),
    (80588, 134594), (83187, 20703), (83187, 241440), (84724, 85457),
    (84724, 176686), (84901, 219998), (86265, 90966), (86265, 171177),
    (86776, 111981), (86776, 150162), (91874, 124825), (91874, 137318),
    (92389, 64151), (92389, 197992), (94441, 555), (94441, 261588),
    (94952, 54288), (94952, 207855), (100039, 112581), (100043, 186358),
    (101830, 102207), (101830, 159936), (107738, 40783), (111313, 247202),
    (117220, 90663), (117220, 171480), (123128, 110774), (134487, 47123),
    (134487, 215020), (135077, 15270), (135077, 246873), (136107, 44429),
    (136107, 217714), (136975, 62180), (136975, 199963), (137129, 49946),
    (137129, 212197), (137646, 122388), (137646, 139755), (138668, 110723),
    (140211, 37358), (140211, 224785), (142663, 121198), (142663, 140945),
    (142772, 101600), (143174, 69461), (143174, 192682), (143802, 72395),
    (143802, 189748), (144715, 74194), (144715, 187949), (144824, 95324),
    (144824, 166819), (146197, 82339), (146201, 239443), (146252, 15580),
    (149362, 83973), (149362, 178170), (149877, 21771), (149877, 240372),
    (150407, 54974), (150407, 207169), (152459, 11778), (152459, 250365),
    (153481, 16533), (153481, 245610), (155020, 78604), (155020, 183539),
    (156563, 4705), (156563, 257438), (157027, 65347), (157027, 196796),
    (157585, 31990), (158012, 234727), (158102, 90616), (158564, 123469),
    (158564, 138674), (160060, 258967), (160105, 144181), (160154, 104772),
    (160154, 157371), (161176, 133164), (164835, 25199), (164835, 236944),
    (166733, 61244), (166733, 234114), (167396, 98145), (167396, 163998),
    (168426, 125258), (168781, 84653), (168781, 177490), (169448, 100317),
    (169448, 161826), (171338, 22435), (172530, 120105), (172530, 142038),
    (172885, 166193), (172889, 125186), (174929, 96190), (176476, 65003),
    (176476, 197140), (178516, 10101), (181187, 204319), (182209, 36727),
    (182209, 225416), (182726, 103033), (182726, 159110), (183650, 100658),
    (184684, 173252), (184696, 155416), (184778, 92869), (185698, 258381),
    (186728, 47803), (188882, 87718), (188882, 174425), (189904, 79921),
    (189904, 182222), (192880, 257070), (198610, 13132), (198610, 249011),
    (199125, 77378), (199125, 184765), (201177, 120574), (201177, 141569),
    (206275, 99338), (206275, 162805), (207812, 39172), (207812, 222971),
    (209864, 25016), (214000, 56916), (214000, 205227), (221665, 169709),
    (231884, 123856),
)
COMP = str.maketrans("ATCG", "TAGC")


def swap(x):
    return sum((((x >> i & 1) << 9) | (x >> (i+9) & 1)) << P[i] for i in range(9))


def mate(g, t):
    return swap(g), swap(t) ^ 130815


def literal(g, t):
    assert 0 <= g <= F and 0 <= t <= F
    t ^= 256
    return "".join("ATCG"[2*(g >> i & 1) + (t >> i & 1)] for i in ORDER)


def rc(word):
    return word.translate(COMP)[::-1]


def lower():
    assert sorted(ORDER) == list(range(N))
    H = [0]
    for i, row in enumerate(ROWS):
        assert swap(row) == ROWS[P[i]]
        H += [x ^ row for x in H]
    assert len(H) == 512 and H[-1] == 130815
    base = {(513*x ^ MASK, y ^ bit) for x, y in enumerate(H) for bit in (0, F)}
    assert len(base) == 1024 and all(mate(*u) in base for u in base)
    more = set(EXTRA) | {mate(*u) for u in EXTRA}
    assert len(more) == 2*len(EXTRA) == 450
    all_words = set()
    for u in base | more:
        word = literal(*u)
        assert rc(word) == literal(*mate(*u))
        all_words.add(word)
    words = sorted(w for w in all_words if w < rc(w))
    mates = list(map(rc, words))
    both = words + mates
    assert len(words) == M and len(set(both)) == 2*M and set(both) == all_words
    own = [0]*(N+1)
    for x, y in zip(words, mates):
        d = sum(i != j for i, j in zip(x, y))
        assert d >= D
        own[d] += 1
    pairs = [0]*(N+1)
    previous = []
    for w in both:
        assert len(w) == N and set(w) <= set("ACGT")
        assert w.count("C") + w.count("G") == W
        a = sum((c in "AG") << i for i, c in enumerate(w))
        b = sum((c in "AC") << i for i, c in enumerate(w))
        for x, y in previous:
            d = ((a ^ x) | (b ^ y)).bit_count()
            assert D <= d <= N
            pairs[d] += 1
        previous.append((a, b))
    assert sum(pairs) == comb(2*M, 2) and pairs[D] == 118512
    assert sum(own) == M and own[D] == 250
    saturated(H, more)
    return words, own, pairs


def compatible_shifts(H):
    # Bit y tests the low translation y. Complement symmetry fixes bit 17 to zero.
    full = (1 << (1 << 17)) - 1
    var = [full // ((1 << (1 << j)) + 1) << (1 << j) for j in range(17)] + [0]
    for a in range(512):
        if a.bit_count() % 2:
            continue
        tests = []
        for x, h in enumerate(H):
            mask = 513*x ^ a
            k = mask.bit_count()
            if k < D:
                tests.append((k, F ^ mask, h))
        tests.sort()
        live = full
        for pos, (k, common, h) in enumerate(tests):
            # Bit planes counting low differences where the GC bits agree.
            digits = [0]*5
            while common:
                bit = common & -common
                common ^= bit
                carry = var[bit.bit_length()-1]
                if h & bit:
                    carry ^= full
                j = 0
                while carry:
                    digits[j], carry = digits[j] ^ carry, digits[j] & carry
                    j += 1
            # Keep exactly counts in [10-k,8] (both complementary low masks).
            one, two, four, eight, sixteen = digits
            at_most = ~(sixteen | (eight & (one | two | four)))
            at_least = (0, 0, eight, 0, eight | (four & two), 0,
                        eight | four, 0, eight | four | two)[k]
            live &= at_least & at_most
            if live.bit_count() <= 96:
                break
        tail = tests[pos+1:]
        while live:
            bit = live & -live
            live ^= bit
            y = bit.bit_length()-1
            if all(10-k <= ((y ^ h) & common).bit_count() <= 8
                   for k, common, h in tail):
                yield a, y


def saturated(H, more):
    count = candidates = 0
    for a, y in compatible_shifts(H):
        count += 1
        for i, h in enumerate(H):
            g = 513*i ^ MASK ^ a
            if g.bit_count() != W:
                continue
            for t in (h ^ y, h ^ y ^ F):
                j, k = mate(g, t)
                if (g, t) >= (j, k) or ((g ^ j) | (t ^ k)).bit_count() < D:
                    continue
                candidates += 1
                assert any(((g ^ r) | (t ^ s)).bit_count() < D for r, s in more)
    assert (count, candidates) == (1266, 165932)


LIMIT = 19822
COEFF = {
    (2,): 11128198773090,
    (4,): 953983016654,
    (5,): 336273704443,
    (0, 0, 2): 19989305540,
    (0, 0, 3): 11886075935,
    (0, 0, 4): 200220751,
    (0, 0, 5): 1475829,
    (1, 0, 0): 14738001172414,
    (1, 0, 1): 1557961373039,
    (1, 0, 2): 519546204456,
    (1, 0, 3): 9799502101,
    (1, 0, 4): 73791431,
    (1, 1, 0): 20969846664571,
    (1, 1, 1): 4612521001693,
    (1, 1, 2): 111430964858,
    (1, 1, 3): 974046896,
    (2, 0, 1): 6934083704915,
    (2, 0, 2): 165458099334,
    (2, 0, 3): 1298729194,
    (2, 1, 0): 77465869304649,
    (2, 1, 1): 3207341617860,
    (2, 1, 2): 35065688242,
    (2, 2, 0): 14891228940064,
    (2, 2, 1): 303902631430,
    (3, 0, 0): 34676378799321,
    (3, 0, 1): 1396393629545,
    (3, 0, 2): 11688562747,
    (3, 1, 0): 19449768411512,
    (3, 1, 1): 303902631430,
    (3, 2, 0): 4254636840018,
    (7, 0, 0): 8,
    (4, 1, 0, 0): 136148378880588,
    (5, 0, 0, 0): 136148378880590,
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


def quaternary(j, d):
    return sum((-1)**i * 3**(j-i) * comb(d, i) * comb(N-d, j-i)
               for i in range(j+1))


def character_floor(j, m):
    assert m % 4 == 2
    h = comb(N, j)
    positive = min((h * 3**j + quaternary(j, v)) // 2 for v in range(N+1))
    s = m*kraw(N, j, W)
    return (s*s+h-1)//h + 4*max(0, positive-h)


def upper():
    m = LIMIT
    assert m == 19822 and N == 2*W and len(COEFF) == 33
    bound = 0
    for idx, c in COEFF.items():
        assert all(type(x) is int and x >= 0 for x in idx)
        assert type(c) is int and c > 0 and sum(idx) > 0
        if len(idx) == 1:
            j, = idx
            assert j <= N
            bound += c*character_floor(j, m)
        elif len(idx) == 3:
            a, b, ell = idx
            assert max(a, b)+ell <= W
        else:
            a, b, p, q = idx
            assert a+p <= W and b+q <= W
            bound += 2*c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*(quaternary(idx[0], 2*r+j+t) if len(idx) == 1 else
                      kernel(idx, r, j, t) + kernel(idx, r, t, j))
                   for idx, c in COEFF.items())

    diagonal = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    assert len(values) == 260
    assert bound == 109127945073879537044874
    assert diagonal == 1982370096466489332 and max(values) == 177741883275468
    gap = bound - m*diagonal - m*(m-1)*max(values)
    assert gap == 65546235504064554 and gap > 0
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower()
    hi = upper()
    assert hi == 9910 and M > 407
    record = json.dumps(dict(table="GC,RC", n=N, d=D, w=W, size=M, upper_bound=hi,
                             self_distances=own, unordered_distances=pairs,
                             words=words), separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
