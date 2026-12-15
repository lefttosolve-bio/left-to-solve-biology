"""Exact lower and upper certificates for GC,RC (13,6,6)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W, M = 13, 6, 6, 1196
FULL = (1 << N) - 1
LETTERS = "ATCG"
MATE = str.maketrans("ACGT", "TGCA")
OFFSET = 29888384
ROWS = (
    4889, 35791528, 20332544, 1313562, 11961000, 1312020,
    4260336, 3802528, 3803968, 1315144, 28705680, 34997040,
)
FLIP = 3598
REMOVE = (
    4129536, 4129774, 4129861, 4129963, 4132889, 4133111,
    4134748, 4134834, 9135693, 9135779, 9139540, 9139642,
    13264723, 13264829, 13268042, 13268132, 17539918, 17540000,
    17543255, 17543353, 21668432, 21668542, 21672265, 21672359,
    21673484, 26330713, 26330807, 35463494, 35463592, 35467871,
    35467953, 35468570, 35468788, 42562779,
)
ADD = (
    3957332, 3957434, 3978304, 3978414, 5076854, 5076888,
    5611842, 5616219, 5616309, 5718508, 5719623, 5719721,
    5723486, 5723568, 6000701, 6000851, 7156769, 7156943,
    7938604, 7938754, 7939433, 11847488, 11847598, 11850841,
    11850935, 11935813, 11935915, 11940700, 11940786, 14795594,
    14795684, 14798931, 14799037, 14885967, 14886049, 14890838,
    14890936, 19067918, 19711082, 19711108, 19715955, 19715997,
    19800943, 19800961, 19804278, 19804312, 20497979, 20498133,
    20501794, 20501964, 20586814, 20586960, 20591143, 20591305,
    25354849, 25354895, 25355834, 25355988, 25994102, 25994136,
    25997423, 25997441, 26502495, 26502577, 26506822, 26506920,
    26779943, 26780105, 26784318, 26784464, 29450581, 29450683,
    29454924, 29455010, 35299988, 36484970, 36484996, 36991299,
    36991405, 37270843, 37270997, 39937616, 39937726, 39941543,
    42133335, 42133433, 44212990, 52585747,
)


def spelling(z):
    return "".join(LETTERS[2*((z >> (N+i)) & 1) + ((z >> i) & 1)]
                   for i in range(N))


def reverse_complement(word):
    return word.translate(MATE)[::-1]


def pack(word):
    assert len(word) == N and set(word) <= set("ACGT")
    assert word.count("C") + word.count("G") == W
    high = sum((letter in "CG") << i for i, letter in enumerate(word))
    low = sum((letter in "TG") << i for i, letter in enumerate(word))
    z = (high << N) | low
    assert spelling(z) == word
    return z


def check_cover(packed):
    # For each low byte of a class difference and low byte of a
    # center, store the possible low bytes of a nearby word.
    @cache
    def balls(g, t):
        by_dist = [0] * D
        for i in range(256):
            distance = (g | (i ^ t)).bit_count()
            if distance < D:
                by_dist[distance] |= 1 << i
        for i in range(1, D):
            by_dist[i] |= by_dist[i - 1]
        return by_dist

    # Reversal pairs the class masks, since the code is RC closed.
    # XOR by FLIP pairs the five-bit prefixes, preserving distances.
    assert FLIP >> 8 and {x ^ FLIP for x in packed} == set(packed)
    full_byte_set = (1 << 256) - 1
    covered = 0
    for g in range(1 << N):
        if g.bit_count() != W:
            continue
        rev = int(format(g, "013b")[::-1], 2)
        if rev < g:
            continue
        candidates = []
        for x in packed:
            diff = (x >> N) ^ g
            if diff.bit_count() < D:
                candidates.append((diff >> 8, (x >> 8) & 31,
                                   balls(diff & 255, x & 255)))
        for h in range(32):
            if h > (h ^ (FLIP >> 8)):
                continue
            mask = 0
            for dg, t, row in candidates:
                cost = (dg | (h ^ t)).bit_count()
                if cost >= D:
                    continue
                mask |= row[D - 1 - cost]
                if mask == full_byte_set:
                    break
            assert mask == full_byte_set
            covered += 2 * 256 * (1 + (rev != g))
    assert covered == comb(N, W) * (1 << N) == 14057472


def orbit(z):
    other = pack(reverse_complement(spelling(z)))
    group = {z, z ^ FLIP, other, other ^ FLIP}
    assert z == min(group) and len(group) == 4
    return group


def lower_bound():
    assert (N, D, W, M) == (13, 6, 6, 1196)
    parent = [OFFSET]
    for row in ROWS:
        parent += [z ^ row for z in parent]
    assert len(parent) == len(set(parent)) == 4096
    assert all(0 <= z < 1 << (2*N) for z in parent)
    base = {z for z in parent if (z >> N).bit_count() == W}
    assert len(base) == 2176 and len({z >> N for z in base}) == 136
    assert all(pack(reverse_complement(spelling(z))) in base for z in base)
    assert {z ^ FLIP for z in base} == base
    assert 0 < FLIP <= FULL and int(format(FLIP, "013b")[::-1], 2) == FLIP
    removed = set().union(*(orbit(z) for z in REMOVE))
    added = set().union(*(orbit(z) for z in ADD))
    assert len(removed) == 4 * len(REMOVE) == 136
    assert len(added) == 4 * len(ADD) == 352
    assert removed <= base and added.isdisjoint(base)
    result = (base - removed) | added
    layer = {spelling(z) for z in result}
    assert len(result) == len(layer) == 2*M
    words = sorted(x for x in layer if x < reverse_complement(x))
    mates = [reverse_complement(x) for x in words]
    doubled = words + mates
    assert len(set(words)) == len(words) == M and M > 924
    assert len(doubled) == len(set(doubled)) == len(layer) == 2*M
    assert set(doubled) == layer
    packed = [pack(x) for x in doubled]
    assert len(set(packed)) == 2*M and set(packed) == result
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        distance = sum(a != b for a, b in zip(x, y, strict=True))
        assert reverse_complement(y) == x and distance >= D
        own[distance] += 1
    pairs = [0]*(N+1)
    for i, x in enumerate(packed):
        for y in packed[:i]:
            diff = x ^ y
            distance = ((diff | (diff >> N)) & FULL).bit_count()
            assert distance >= D
            pairs[distance] += 1
    assert min(i for i, count in enumerate(pairs) if count) == D
    assert sum(own) == M and sum(pairs) == comb(2*M, 2)
    assert own == [0, 0, 0, 0, 0, 0, 0, 166, 0, 264, 0, 304, 0, 462]
    assert pairs == [0, 0, 0, 0, 0, 0, 118884, 130884, 404000, 470416, 867176, 461018, 345688, 61570]
    check_cover(packed)
    return words, own, pairs


# Positive weights for Gram kernels (triples) and occupancies (quadruples).
LIMIT = 13826
COEFF = {
    (0, 0, 2): 3060178074813415058188701330833408,
    (0, 0, 3): 460444397134281457335447819649024,
    (0, 0, 4): 47744651060307193844869206376448,
    (0, 0, 5): 4063997770678669368320694681600,
    (0, 1, 1): 34638635805063512387680726975250432,
    (0, 1, 2): 6739214187947756786107442605850624,
    (0, 1, 3): 813522034794296338759413435203584,
    (0, 1, 4): 86719722857063823666641815732224,
    (0, 1, 5): 10371120365344734799954945507328,
    (0, 1, 6): 1994460138862676680154827194368,
    (0, 2, 0): 82344868555890258074814484857225216,
    (0, 2, 1): 40693475024560993445790752771670016,
    (0, 2, 2): 6253984040923324693284121837830144,
    (0, 2, 3): 627226933462568958771671968251904,
    (0, 2, 4): 48014954941253161112905919234048,
    (0, 3, 0): 248371970320952859266186672871571456,
    (0, 3, 1): 61071558327341828679098758141575168,
    (0, 3, 2): 7192364843148155930508735887179776,
    (0, 3, 3): 532860372390287280754177500774400,
    (0, 4, 0): 58524048848347201787434412074336256,
    (0, 4, 1): 10585885332621574228978547344539648,
    (0, 5, 0): 14951248993552797752263357941940224,
    (0, 5, 1): 44333726497351860322100491161960448,
    (0, 6, 0): 139789792461201226897288678267158528,
    (1, 0, 0): 72915822302376244421411118048608256,
    (1, 0, 1): 53608301529528749097364175347253248,
    (1, 0, 2): 9112911509585299977962769331781632,
    (1, 0, 3): 1039130069626877635913533064478720,
    (1, 0, 4): 111196142641112335784192440795136,
    (1, 0, 5): 16543686893996026455579674279936,
    (1, 1, 0): 228260435337379850346979951579758592,
    (1, 1, 1): 68797412287191932766511282933202944,
    (1, 1, 2): 9010282939336969370404652266291200,
    (1, 1, 3): 806340726909100257285630316249088,
    (1, 1, 4): 56718690612671710904118161702912,
    (1, 1, 5): 1830613322366749514947721428992,
    (1, 2, 0): 266099061528264643379450374313213952,
    (1, 2, 1): 59913219885597532348310868360953856,
    (1, 2, 2): 5977628846731625474054980353654784,
    (1, 2, 3): 311063905896339801307509264744448,
    (1, 2, 5): 2742364017648967729518389231616,
    (1, 3, 0): 338766771502278405637850199465394176,
    (1, 3, 1): 55423935064267343836456606964383744,
    (1, 3, 2): 3352810400754187069685687186882560,
    (1, 3, 4): 113214395516274755416073011462144,
    (1, 4, 0): 170963824638008293054198354301419520,
    (1, 4, 1): 15845246249189330334673614500003840,
    (1, 4, 3): 1468219106263092255006854196756480,
    (1, 5, 1): 12420539693788528866643977879683072,
    (2, 0, 0): 283129164572477885797148326312804352,
    (2, 0, 1): 86975260298319403732216058910605312,
    (2, 0, 2): 10672144414881055104736844962594816,
    (2, 0, 3): 743600339483029370422200249614336,
    (2, 1, 0): 359045094119580139336153833626664960,
    (2, 1, 1): 83108140868910793056433582569947136,
    (2, 1, 2): 8162499444295066471432392353513472,
    (2, 1, 3): 355407569783885001860253262807040,
    (2, 2, 0): 260247918064744664464994440551858176,
    (2, 2, 1): 48633149552247189422376864314294272,
    (2, 2, 2): 2948072855823263427958518686154752,
    (2, 2, 4): 162083304744211647646103437836288,
    (2, 3, 0): 211125791482181435901115315599179776,
    (2, 3, 1): 27272103804473104005381742965817344,
    (2, 3, 3): 86095470003487383834397287383040,
    (2, 3, 4): 477116076582293400702629414174720,
    (2, 4, 3): 340267769863323693937894845579264,
    (2, 5, 1): 68497369485727089464669234305957888,
    (2, 6, 0): 401032254964795497600778149403033600,
    (3, 0, 0): 611884361510939888973603247950397440,
    (3, 0, 1): 123377499023050211310182605197934592,
    (3, 0, 2): 7480115777556742777957740414238720,
    (3, 1, 0): 395693427172984012985274809398067200,
    (3, 1, 1): 62642709583031002025328255583649792,
    (3, 1, 3): 106410061223959046861707783700480,
    (3, 2, 0): 142226016209634265978030809711378432,
    (3, 2, 1): 20197031080608598298010225400086528,
    (3, 2, 3): 2085200481566366291512145500700672,
    (3, 3, 1): 2612460970973639812926774345465856,
    (3, 3, 3): 938752546870999916755691925143552,
    (3, 4, 1): 75253562328900113856682790859309056,
    (3, 4, 2): 18813390582225155285536204467994624,
    (3, 5, 1): 148854948362570742522015053275725824,
    (4, 0, 0): 704219116628273510195625835907514368,
    (4, 0, 1): 8546735892216548084943536431038464,
    (4, 1, 0): 375626628924672921726815332403773440,
    (4, 3, 1): 73601386033675268021466800368648192,
    (4, 4, 1): 167508043264846828090475938043658240,
    (4, 5, 1): 241109429298526643234356907816779776,
    (4, 6, 1): 687938791855103963238155982490042368,
    (4, 7, 0): 254834882828121778054487409038458880,
    (5, 1, 0): 106024977402520665080844563446235136,
    (5, 2, 0): 60700298963443928341134130875990016,
    (5, 3, 0): 309662010365324116805009805997506560,
    (5, 5, 1): 919745838601796969282334668168888320,
    (5, 6, 1): 3027546720913260818326314550556622848,
    (6, 0, 0): 7363054964421154477204775305941614592,
    (6, 1, 0): 6248846576556737168803063643716452352,
    (6, 5, 0): 3357818250203533913354895706499842048,
    (6, 7, 0): 230648919848117189267823674483802112,
    (1, 5, 0, 0): 9261478692866357686237724321255522304,
    (2, 4, 0, 0): 783976941765320461480623472212180992,
    (3, 3, 0, 0): 3667663387271611592964821181345562624,
    (4, 0, 1, 0): 780463241499184485743971086291173376,
    (5, 0, 0, 0): 7109032192538699091464961272179589120,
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
    m = LIMIT
    assert m == 13826 and len(COEFF) == 104
    floor = 0
    for idx, c in COEFF.items():
        assert len(idx) in (3, 4) and all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        assert type(c) is int and c > 0 and a <= W and b <= N-W and sum(idx)
        if len(idx) == 3:
            assert tail[0] <= min(W-a, N-W-b)
        else:
            assert tail[0] <= W-a and tail[1] <= N-W-b
            floor += c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(values) == 134
    assert diag == 13825904603114355274555020759816766226432
    assert max(values) == 204691281697748923137948045574930432
    assert floor == 230286708520934010590662748695572107917000704
    gap = floor - m*diag - m*(m-1)*max(values)
    assert gap == 4149018363650413369678370350486857449472 and gap > 0
    return (m-1)//2


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 6912 and hi >= M
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "upper_bound": hi, "self_distances": own,
                         "unordered_distances": pairs, "words": words},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
