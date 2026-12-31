"""Two exact certificates for GC,RC (17, 8, 8)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 17, 8, 8, 6139
COMP = str.maketrans("ACGT", "TGCA")
HIGH, LOW = 130557, 29298
BASE = (1, 0)
EXTRAS = (
    9081, 11355, 13772, 33658, 34524, 35452, 41055, 41310, 41430, 41565,
    41803, 41811, 41818, 41820, 42075, 42077, 42325, 42330, 42582, 42585,
    42840, 43095, 43350, 43353, 43597, 43605, 43610, 43612, 43860, 44115,
    44124, 44370, 44625, 44872, 44880, 45401, 45658, 45908, 58072, 58138,
    58697, 58832, 60737, 70890, 70983, 71059, 72930, 76995, 77250, 77450,
    78023, 78278, 78281, 78531, 78533, 78538, 78788, 79043, 79050, 79052,
    79139, 79298, 79300, 79553, 79808, 80321, 80578, 81090, 81092, 81218,
    81728, 91362, 94851, 95302, 95560, 96330, 112008, 112778, 120002,
)


def rc(x):
    return x[::-1].translate(COMP)


def reflect(x):
    # Swap the two eight-bit halves, leaving the center at bit 16.
    return (x & 255) << 8 | (x >> 8 & 255) | (x & 65536)


def parent():
    # Multiplier 2 in the basis 1, z with z^2 = z+1.
    span = [(0, 0)]
    for start in range(8):
        for mult in ((0, 1, 2, 3), (0, 2, 3, 1)):
            a = b = 0
            for i, q in enumerate((1, 2, 2, 0, 3, 3, 0, 2, 2, 1), start):
                j = 16 if i == 0 else i-1 if i <= 8 else 24-i
                a |= (mult[q] >> 1) << j
                b |= (mult[q] & 1) << j
            span += [(g ^ a, t ^ b) for g, t in span]
    assert HIGH | LOW == (1 << N) - 1
    assert reflect(HIGH) == HIGH and reflect(LOW) == LOW
    assert HIGH >> 16 == 1 and LOW >> 16 == 0
    # GC projection and a second independent bit at each coordinate.
    p = {((a & HIGH) ^ (b & LOW)): ((b & HIGH) ^ (a & ~HIGH))
         for a, b in span}
    assert len(p) == len(span) == 65536 and p[0] == 0
    assert min((g | t).bit_count() for g, t in p.items() if g) == D
    assert all(g.bit_count() % 2 == 0 and p[reflect(g)] == reflect(t)
               for g, t in p.items())
    return p


def construct():
    p = parent()
    # Use center low bit zero for each representative, one for its mate.
    extras = [(g, p[g] & 65535) for g in EXTRAS]
    assert all(g.bit_count() == W and p[g] >> 16 != BASE[g >> 16] for g in EXTRAS)
    assert len(set(EXTRAS) | set(map(reflect, EXTRAS))) == 2*len(extras)

    def fits(g, t):
        return all(((g ^ a) | (t ^ b)).bit_count() >= D for a, b in extras)

    chosen = []
    for g, t in sorted(p.items()):
        if g.bit_count() != W or g >= reflect(g) or t >> 16 != BASE[g >> 16]:
            continue
        t &= 65535
        if not fits(g, t):
            g, t = reflect(g), reflect(t)
            assert fits(g, t)
        chosen.append((g, t))
    assert len(chosen) == 6060 and len(chosen) + len(extras) == M
    assert sum(g < 65536 for g, t in chosen) == 3200
    assert len(extras) == 79 and sum(g < 65536 for g, t in extras) == 43
    order = (*range(8), 16, *range(15, 7, -1))
    assert sorted(order) == list(range(N))
    return sorted("".join("ATCG"[2*((g >> j) & 1) + (((t ^ 255) >> j) & 1)]
                          for j in order) for g, t in chosen + extras)


def distances(strings):
    # Bit i in a column mask refers to string i. Add the mismatches in
    # parallel, one five-bit counter per earlier string. No carry crosses
    # from one string to another.
    cols = [{c: 0 for c in "ACGT"} for _ in range(N)]
    hist = [0]*(N+1)
    earlier = 0
    for x in strings:
        bit = earlier + 1
        a = b = c = d = e = 0
        for col, letter in zip(cols, x, strict=True):
            carry = earlier ^ col[letter]
            col[letter] |= bit
            a, carry = a ^ carry, a & carry
            b, carry = b ^ carry, b & carry
            c, carry = c ^ carry, c & carry
            d, carry = d ^ carry, d & carry
            e ^= carry
        assert d | e == earlier  # All distances are at least eight.
        for h in range(D, N+1):
            mask = earlier
            for k, plane in enumerate((a, b, c, d, e)):
                mask &= plane if h >> k & 1 else ~plane
            hist[h] += mask.bit_count()
        earlier |= bit
    assert sum(hist) == comb(len(strings), 2)
    return hist


def lower_bound():
    assert (N, D, W) == (17, 8, 8) and M > 6060
    words = construct()
    mates = [rc(x) for x in words]
    doubled = words + mates
    assert len(words) == M and len(set(doubled)) == len(doubled) == 2*M
    for word in doubled:
        assert len(word) == N and set(word) <= set("ACGT")
        assert word.count("G") + word.count("C") == W
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        h = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= h <= N and h % 2 == 1
        own[h] += 1
    pairs = distances(doubled)
    assert sum(own) == M and pairs[D] > 0
    assert own[D:] == [0, 982, 0, 0, 0, 3771, 0, 0, 0, 1386]
    assert pairs[D:] == [1724132, 849686, 7920580, 3712840, 22373104,
                         8665343, 19944618, 5235190, 4502204, 440806]
    return words, own, pairs


# Positive weights for the three-index PSD and four-index occupancy kernels.
COEFF = {
    (0, 0, 2): 1895063106285,
    (0, 0, 3): 177399133975,
    (0, 0, 4): 10377123536,
    (0, 0, 5): 465302909,
    (0, 0, 6): 15230945,
    (0, 0, 7): 71697,
    (0, 1, 1): 26607953243924,
    (0, 1, 2): 3330848575658,
    (0, 1, 3): 232292080134,
    (0, 1, 4): 12062325303,
    (0, 1, 5): 527738032,
    (0, 1, 6): 23956933,
    (0, 1, 7): 3056268,
    (0, 1, 8): 1538526,
    (0, 2, 0): 106886706005417,
    (0, 2, 1): 36816165660060,
    (0, 2, 2): 3625444598002,
    (0, 2, 3): 210690928256,
    (0, 2, 4): 8337156469,
    (0, 2, 5): 181531398,
    (0, 2, 7): 5377989,
    (0, 3, 0): 260146945065619,
    (0, 3, 1): 46444056101650,
    (0, 3, 2): 3492252087745,
    (0, 3, 3): 153257452979,
    (0, 3, 4): 3548638994,
    (0, 3, 5): 23124606,
    (0, 3, 6): 53633682,
    (0, 4, 0): 252752741217089,
    (0, 4, 1): 37681487444026,
    (0, 4, 2): 1920498197197,
    (0, 4, 3): 21920787221,
    (0, 5, 0): 197142084980073,
    (0, 5, 1): 16736298257334,
    (0, 5, 2): 33600080755,
    (0, 5, 3): 92712135668,
    (0, 6, 0): 185894961204832,
    (0, 6, 2): 2994651611796,
    (0, 7, 1): 25608138613707,
    (0, 7, 2): 9709221798879,
    (0, 8, 1): 404944637036986,
    (1, 0, 0): 247781400593813,
    (1, 0, 1): 54494410938615,
    (1, 0, 2): 5109255938153,
    (1, 0, 3): 317562751277,
    (1, 0, 4): 15385458385,
    (1, 0, 5): 624995378,
    (1, 0, 6): 27035464,
    (1, 0, 7): 6279850,
    (1, 1, 0): 345505197684465,
    (1, 1, 1): 60765506496160,
    (1, 1, 2): 5010792344161,
    (1, 1, 3): 274479359941,
    (1, 1, 4): 10999028079,
    (1, 1, 5): 277884742,
    (1, 1, 7): 3886694,
    (1, 2, 0): 462385267137095,
    (1, 2, 1): 64009340624910,
    (1, 2, 2): 4422602661024,
    (1, 2, 3): 198437499834,
    (1, 2, 4): 5529028496,
    (1, 2, 7): 10927951,
    (1, 3, 0): 412617743817912,
    (1, 3, 1): 52185861441768,
    (1, 3, 2): 3004243842441,
    (1, 3, 3): 87699691127,
    (1, 3, 6): 48474850,
    (1, 4, 0): 296456204887258,
    (1, 4, 1): 30556047778836,
    (1, 4, 2): 1129051160419,
    (1, 4, 4): 1098925376,
    (1, 5, 0): 172361640393369,
    (1, 5, 1): 12018686614044,
    (1, 5, 3): 87028018591,
    (1, 6, 2): 1345303545479,
    (1, 7, 0): 143589641283969,
    (1, 7, 1): 7558739230950,
    (2, 0, 0): 498455321386698,
    (2, 0, 1): 78647397444596,
    (2, 0, 2): 6057489689525,
    (2, 0, 3): 304996617854,
    (2, 0, 4): 9823005888,
    (2, 1, 0): 598045427220302,
    (2, 1, 1): 75563937594101,
    (2, 1, 2): 4852913974029,
    (2, 1, 3): 200660682354,
    (2, 1, 4): 4811291502,
    (2, 1, 6): 39745750,
    (2, 2, 0): 482176043000016,
    (2, 2, 1): 55161953216793,
    (2, 2, 2): 2961065330995,
    (2, 2, 3): 81478704446,
    (2, 2, 6): 23126580,
    (2, 3, 0): 372390115889393,
    (2, 3, 1): 33892188230003,
    (2, 3, 2): 1189365500016,
    (2, 3, 5): 429591608,
    (2, 4, 0): 185464941973586,
    (2, 4, 1): 12433335295389,
    (2, 4, 4): 8706141695,
    (2, 5, 0): 10270238770058,
    (2, 5, 3): 16897968442,
    (2, 7, 0): 87520139871527,
    (3, 0, 0): 748461930516446,
    (3, 0, 1): 92462159816080,
    (3, 0, 2): 5537877993587,
    (3, 0, 3): 181554226065,
    (3, 0, 4): 106672311,
    (3, 1, 0): 562153228920550,
    (3, 1, 1): 61803548934558,
    (3, 1, 2): 3041090656946,
    (3, 1, 3): 63724920023,
    (3, 1, 5): 284101129,
    (3, 2, 0): 408320708033398,
    (3, 2, 1): 34252184588901,
    (3, 2, 2): 1022576854857,
    (3, 2, 4): 2705080885,
    (3, 3, 0): 222695767328605,
    (3, 3, 1): 13678307392719,
    (3, 3, 3): 3818283549,
    (3, 3, 4): 9236648491,
    (3, 4, 0): 38392913801913,
    (3, 4, 3): 26742415134,
    (3, 4, 4): 4019429214,
    (3, 5, 2): 76886805009,
    (3, 6, 1): 15899973256370,
    (4, 0, 0): 613740344929000,
    (4, 0, 1): 64142556976815,
    (4, 0, 2): 2312227148313,
    (4, 1, 0): 410769073698836,
    (4, 1, 1): 29222535259895,
    (4, 1, 2): 240581514529,
    (4, 2, 0): 186147976280360,
    (4, 2, 1): 9731347015014,
    (4, 2, 3): 76781724676,
    (4, 3, 0): 49413312203405,
    (4, 3, 3): 38812754994,
    (4, 4, 2): 130763736423,
    (4, 5, 1): 8789085533529,
    (4, 5, 4): 318918873274,
    (5, 0, 0): 350158489029719,
    (5, 0, 1): 8460086961398,
    (5, 1, 0): 135165411453624,
    (5, 2, 0): 927696728536,
    (5, 2, 2): 807875881969,
    (5, 3, 1): 2661932574248,
    (5, 4, 1): 13572657520275,
    (5, 7, 1): 71030717741626,
    (6, 0, 1): 25250772800650,
    (6, 1, 1): 2498899220029,
    (6, 2, 0): 62404223788762,
    (6, 3, 0): 58038498202585,
    (6, 6, 1): 58918572782169,
    (6, 7, 1): 32892405011949,
    (6, 8, 1): 47779783393404,
    (7, 0, 1): 1315300879935556,
    (7, 1, 0): 193994097770577,
    (7, 2, 0): 132887777659846,
    (7, 8, 1): 2862510225658118,
    (0, 6, 0, 1): 4194650854124475,
    (1, 6, 0, 0): 764469534856927,
    (2, 5, 0, 0): 2470546594515395,
    (4, 3, 0, 0): 1062085777641401,
}
LIMIT = 125120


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
    m = LIMIT
    assert m == 125120 and m % 2 == 0 and len(COEFF) == 163
    guarantee = 0
    for idx, c in COEFF.items():
        assert len(idx) in (3, 4)
        a, b, *tail = idx
        assert all(type(i) is int and i >= 0 for i in idx)
        assert type(c) is int and c > 0 and a <= W and b <= N-W
        if len(tail) == 1:
            assert tail[0] <= min(W-a, N-W-b) and sum(idx) > 0
        else:
            p, q = tail
            assert p <= W-a and q <= N-W-b
            guarantee += c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 260
    assert diag == 99999999995292309904
    assert max(values) == 265014252140442
    assert guarantee - cap == 37849490708783496320
    assert guarantee == 16660806623782305118946560 and guarantee > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 62559
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "upper_bound": hi,
                         "self_distances": own, "unordered_distances": pairs,
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
