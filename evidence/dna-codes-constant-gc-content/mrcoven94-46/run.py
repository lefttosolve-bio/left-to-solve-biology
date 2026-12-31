"""Integer certificates for the reverse-complement cell (15, 6, 7)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 15, 6, 7, 13120
ALL = (1 << N) - 1
OFFSET = 272713472
ROWS = (
    671260802, 604297357, 604299267, 839504917,
    302596225, 823235108, 823255043, 536932679,
    278999174, 675345409, 557936644, 541090563,
    994156546, 339835910, 901888134, 339829127,
)
COMP = str.maketrans("ACGT", "TGCA")


def rc(x):
    return x.translate(COMP)[::-1]


def encode(word):
    g = sum((c in "CG") << i for i, c in enumerate(word))
    t = sum((c in "TG") << i for i, c in enumerate(word))
    return (g << N) | t


def decode(x):
    return ''.join("ATCG"[2*((x >> (N+i)) & 1) + ((x >> i) & 1)]
                   for i in range(N))


def span(rows):
    values = [0]
    for r in rows:
        values += [x ^ r for x in values]
    return values


def walsh(a):
    step = 1
    while step < len(a):
        for start in range(0, len(a), step*2):
            for i in range(start, start + step):
                x, y = a[i], a[i+step]
                a[i], a[i+step] = x+y, x-y
        step *= 2


def pair_counts(space):
    # XOR autocorrelation counts ordered pairs for every difference.
    f = [int(((x ^ OFFSET) >> N).bit_count() == W) for x in space]
    assert sum(f) == 2*M
    walsh(f)
    counts = [a*a for a in f]
    walsh(counts)
    hist = [0]*(N+1)
    for x, total in zip(space, counts, strict=True):
        count, rem = divmod(total, len(space))
        assert not rem and count >= 0
        d = ((x >> N) | (x & ALL)).bit_count()
        if x:
            assert D <= d <= N and count % 2 == 0
            hist[d] += count//2
        else:
            assert d == 0 and count == 2*M
    assert not any(hist[:D]) and hist[D] and sum(hist) == comb(2*M, 2)
    return hist


def maximality():
    # Linear reduction, with the GC columns eliminated before the low ones.
    pivots = [0]*(2*N)

    def reduce_word(x):
        for i in range(2*N-1, -1, -1):
            if x >> i & 1:
                x ^= pivots[i]
        return x

    for row in ROWS:
        x = reduce_word(row)
        assert x
        pivots[x.bit_length()-1] = x
    red = [reduce_word(1 << i) for i in range(2*N)]
    low, high = span(red[:N]), span(red[N:])
    assert len(set(low)) == 2048 and max(low) <= ALL
    offset = reduce_word(OFFSET)
    groups = defaultdict(list)
    for g in range(1 << N):
        if g.bit_count() == W:
            groups[(high[g] ^ offset) >> N].append(g)
    assert len(groups) == 4 and len(groups[0]) == 1640

    # For each short difference, add a byte to each eligible GC mask.
    # Bound the number of summands independently so no byte can overflow.
    sums = defaultdict(int)
    terms = Counter()
    for u in range(1 << N):
        k = u.bit_count()
        if k >= D or k % 2:
            continue
        masks = groups[high[u] >> N]
        assert masks
        packed = int.from_bytes(bytes((g ^ u).bit_count() == W for g in masks),
                                "little")
        inside = span([1 << i for i in range(N) if u >> i & 1])
        outside = [1 << i for i in range(N) if not (u >> i & 1)]
        for j in range(D-k):
            for bits in combinations(outside, j):
                a = sum(bits)
                for b in inside:
                    s = high[u] ^ low[a | b]
                    if not s:
                        assert u == a == b == 0
                        continue
                    terms[s] += 1
                    sums[s] += packed
    assert max(terms.values()) < 256
    assert len(sums) == 4*2048-1
    hist = Counter()
    for s, total in sums.items():
        hist.update(total.to_bytes(len(groups[s >> N]), "little"))
    assert sum(hist.values())*16 == comb(N, W)*(1 << N)-2*M
    assert min(hist) == 7 and hist[7] == 16
    return min(hist)


def check_projections():
    # Bound every relabeling of this space that fixes GC parity.
    # Coordinates of a character are (high coefficient, low coefficient).
    basis = [1 << i for i in range(2*N)]
    for row in ROWS:
        pivot = next(v for v in basis if (v & row).bit_count() % 2)
        basis.remove(pivot)
        basis = [x ^ pivot if (x & row).bit_count() % 2 else x for x in basis]
    dual = span(basis)
    assert len(dual) == 16384
    full = [v for v in dual if ((v >> N) | (v & ALL)) == ALL]
    assert len(full) == 293
    values = Counter()
    for v in full:
        # A restriction uses either both coefficients of v or neither
        # on each position. Thus u and v XOR u have disjoint supports.
        checks = [((u >> N) | u) & ALL for u in dual
                  if not (u & ~v) and not (((u >> N) | u) &
                      (((v ^ u) >> N) | (v ^ u)) & ALL)]
        bound = sum(abs(kraw(N, W, z.bit_count())) for z in checks)
        values[len(checks), bound] += 1
    assert values == {(2, 12870): 232, (4, 12940): 44, (4, 12960): 12,
                      (8, 13080): 2, (8, 13100): 2, (8, 13120): 1}
    assert max(b for _, b in values) == M


def lower_bound():
    assert (N, D, W, M) == (15, 6, 7, 13120) and M > max(6634, 6648)
    assert len(ROWS) == 16 and all(0 < x < 1 << 30 for x in (*ROWS, OFFSET))
    space = span(ROWS)
    assert len(space) == len(set(space)) == 65536
    layer = {x ^ OFFSET for x in space if ((x ^ OFFSET) >> N).bit_count() == W}
    assert len(layer) == 2*M
    words = sorted(w for w in map(decode, layer) if w < rc(w))
    mates = [rc(w) for w in words]
    both = words + mates
    assert len(words) == M and len(set(both)) == len(both) == 2*M
    for w in both:
        assert len(w) == 15 and set(w) <= set("ACGT")
        assert w.count("C") + w.count("G") == 7
        assert rc(rc(w)) == w and decode(encode(w)) == w
    assert set(map(encode, both)) == layer
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= d <= N and d % 2 == 1
        own[d] += 1
    assert sum(own) == M and own[7] == 1056
    check_projections()
    return words, own, pair_counts(space), maximality()


LIMIT = 155376
COEFF = {
    (0, 0, 2): 2393738397335185569744342447292416,
    (0, 0, 3): 331235017163925743448316314648576,
    (0, 0, 4): 31376036901394633947458043904000,
    (0, 0, 5): 2617971242083105349444426530816,
    (0, 0, 6): 198921138929537194305368621056,
    (0, 1, 0): 41144194948633063537869029394874368,
    (0, 1, 1): 44044205140230712535488394677977088,
    (0, 1, 2): 7437129329240805546335610559528960,
    (0, 1, 3): 794610746169653544260435785547776,
    (0, 1, 4): 71722382271382271052848788668416,
    (0, 1, 5): 6406283979288567853134905344000,
    (0, 1, 6): 638143518594881689844562526208,
    (0, 1, 7): 82453621989533728185973211136,
    (0, 2, 0): 65687250132661631305822670667382784,
    (0, 2, 1): 51952613386639596072042850754232320,
    (0, 2, 2): 8380569299776150462694281550233600,
    (0, 2, 3): 856966864842146634780650757947392,
    (0, 2, 4): 71889813031470353648101141512192,
    (0, 2, 5): 5236308744528971856991733415936,
    (0, 3, 0): 132790178924131724889858493296672768,
    (0, 3, 1): 73549196897037307160828302040498176,
    (0, 3, 2): 11254851956295589279746468742168576,
    (0, 3, 3): 1104161563199221363906452039663616,
    (0, 3, 4): 84856126055636599553448491352064,
    (0, 3, 5): 2982474076416677879564659064832,
    (0, 4, 1): 51991430501635860918627142809419776,
    (0, 4, 2): 7460735236753052466307685916082176,
    (0, 4, 3): 420977406365041715294419244023808,
    (0, 5, 0): 20764494085898052924556366590246912,
    (0, 5, 1): 57182554023096631901892073144451072,
    (0, 5, 2): 3667831222534224044395898788118528,
    (0, 7, 0): 328672665892614429638022893232193536,
    (0, 8, 0): 22872563538944309018341776233859121152,
    (1, 0, 0): 328434963939449780704109550117060608,
    (1, 0, 1): 79365975034996459323809964675301376,
    (1, 0, 2): 9854039365645400307402419302563840,
    (1, 0, 3): 922981785215650346916743965835264,
    (1, 0, 4): 79366131304772998408561575854080,
    (1, 0, 5): 7422792949309757279478457827328,
    (1, 0, 6): 989906757655333692928545521664,
    (1, 1, 0): 588061071501462793895662915174793216,
    (1, 1, 1): 120917397789344704637457758806867968,
    (1, 1, 2): 13553987984266811388710929144217600,
    (1, 1, 3): 1154283361694063990997523602866176,
    (1, 1, 4): 86610935237423924442155007868928,
    (1, 1, 5): 5857871788774708061075494928384,
    (1, 2, 0): 691649215171706148598604605671079936,
    (1, 2, 1): 134829217170214871355290821089820672,
    (1, 2, 2): 14236037872378006073817802286825472,
    (1, 2, 3): 1114490552686056618609598972035072,
    (1, 2, 4): 73504452845248353049407278546944,
    (1, 2, 5): 4104445625480608027290950959104,
    (1, 3, 0): 655858368937117618871670686005329920,
    (1, 3, 1): 120772740320289322448681516388057088,
    (1, 3, 2): 11064828299850891922850018484027392,
    (1, 3, 3): 594053054284452533345624250122240,
    (1, 3, 4): 5286098232901991110553223823360,
    (1, 4, 0): 541192607127027033467126252243517440,
    (1, 4, 1): 91961848580941871378607365678956544,
    (1, 4, 2): 5858976976992124766673813354053632,
    (1, 4, 4): 150181051182601464050974780817408,
    (1, 5, 0): 415372522898818319622183420384247808,
    (1, 5, 1): 61128959051601198354902024158445568,
    (1, 5, 3): 1281393763605098202164666965164032,
    (1, 6, 0): 44408013782964043354551478619471872,
    (1, 6, 2): 31182429390126113183962021977128960,
    (1, 7, 0): 368702917963937576853537409174863872,
    (1, 7, 1): 93328608795338925598569999500312576,
    (1, 8, 0): 4769668937105399953291842145958756352,
    (2, 0, 0): 604128765986376058839110671371599872,
    (2, 0, 1): 113574465284269190261741875393200128,
    (2, 0, 2): 11716049271620209067039759399911424,
    (2, 0, 3): 892265948846932385615020940066816,
    (2, 0, 4): 52845178702862958194289450942464,
    (2, 1, 0): 971313235777484420331805858468986880,
    (2, 1, 1): 171949534099643381611955887846457344,
    (2, 1, 2): 17004713731532836372433857824161792,
    (2, 1, 3): 1251108931703115489130204392062976,
    (2, 1, 4): 71495262377199978799565797064704,
    (2, 2, 0): 923882114468006301804016197735284736,
    (2, 2, 1): 148352863883790067510320222034722816,
    (2, 2, 2): 12284403022457100245933212395634688,
    (2, 2, 3): 591339368432248335551182302871552,
    (2, 3, 0): 771710049003355058249009334228877312,
    (2, 3, 1): 111132426941871016614890449905123328,
    (2, 3, 2): 6753106666840598037395925196865536,
    (2, 3, 5): 48239030707834378734070396878848,
    (2, 4, 0): 453001173962065002606207623327907840,
    (2, 4, 1): 49320523708547908214235057646206976,
    (2, 4, 4): 583554175997744692946925275578368,
    (2, 5, 0): 112792109525435160910512339820740608,
    (2, 5, 1): 5484446593324680556777005146701824,
    (2, 5, 3): 3437171801962099002050343132463104,
    (2, 6, 1): 64403532115239296525141010200657920,
    (2, 7, 0): 496348954234055880404935774599905280,
    (3, 0, 0): 855851664045698574982338691710582784,
    (3, 0, 1): 152288034370819803215343137062912000,
    (3, 0, 2): 14583886475422501691060117710045184,
    (3, 0, 3): 927866670819423397308446197940224,
    (3, 0, 4): 26264645518337426473965047513088,
    (3, 1, 0): 1083201746149497539763094692137271296,
    (3, 1, 1): 175337777730816399307744074648256512,
    (3, 1, 2): 14638791199863798985229154660646912,
    (3, 1, 3): 669762561175039398525877989933056,
    (3, 2, 0): 861324279894417664930654550916857856,
    (3, 2, 1): 118300378293523139883301666123939840,
    (3, 2, 2): 6605116597011175656466824023769088,
    (3, 2, 4): 139487817417266153392418475474944,
    (3, 3, 0): 492895603102882585989481760179617792,
    (3, 3, 1): 49903534215558814491752892995731456,
    (3, 3, 4): 530487750600794848132507077967872,
    (3, 4, 0): 161809587227710763095603466670702592,
    (3, 4, 1): 14219075861474962643559031641210880,
    (3, 4, 3): 439348245790792833188655397863424,
    (3, 4, 4): 553403153005870863120669771563008,
    (3, 5, 1): 66805956206521685554809984698548224,
    (3, 5, 2): 16701489051630453670504625166352384,
    (3, 6, 1): 220748962995350575319830826011590656,
    (4, 0, 0): 531152271958505333847471045547655168,
    (4, 0, 1): 69249817527679557661045298038833152,
    (4, 1, 0): 807730232401698334438593189721931776,
    (4, 1, 1): 104610793336417551458411929541804032,
    (4, 1, 2): 2180812670880360751156979797327872,
    (4, 2, 0): 570291904821154879157328470251405312,
    (4, 2, 1): 64914688030115135324750649942343680,
    (4, 2, 3): 380237174647312955885005681197056,
    (4, 3, 0): 116241369473010832250716680756396032,
    (4, 3, 1): 11238131875947479788176448195395584,
    (4, 3, 3): 675216421348430797803910261112832,
    (4, 4, 1): 82089086720841806627010694692732928,
    (4, 4, 2): 20522271680210534667101005366165504,
    (4, 5, 1): 239852876138271714443151576546672640,
    (4, 5, 2): 59963219034568039291252336393977856,
    (4, 6, 1): 377094393875476168787921840434577408,
    (4, 7, 1): 584775585907521222105236952728993792,
    (4, 8, 0): 2200295756114348398740067157203222528,
    (5, 0, 0): 357393312267787379242936114335449088,
    (5, 0, 1): 32232739298271570102040784319545344,
    (5, 1, 0): 683538842444971435803990151049248768,
    (5, 1, 1): 95748177647079197332773624478695424,
    (5, 3, 1): 121715271543944495970806634461003776,
    (5, 4, 0): 12565883125397846025897757301014528,
    (5, 4, 1): 262098260062531264320325109778743296,
    (5, 5, 1): 396198307018407822555364605414080512,
    (5, 6, 1): 1068535677240179141427450082859417600,
    (5, 6, 2): 535095852484566864527315213557432320,
    (5, 7, 1): 4907124417362556968889968415318474752,
    (5, 8, 0): 4687785615742562170296619486098227200,
    (6, 1, 1): 331900582504314292726300679096762368,
    (6, 2, 0): 695178778777351444446017717383725056,
    (6, 3, 0): 296413317728948526717889263450456064,
    (6, 5, 1): 1416427521804917466733800764448178176,
    (6, 6, 1): 5290039619101974708874586693606309888,
    (6, 7, 1): 9948171148520204732746492159834718208,
    (6, 8, 0): 10504571311404977678799005476502634496,
    (7, 0, 0): 20698658846171687389108143997216358400,
    (7, 1, 0): 23478839662659217803549006733351321600,
    (7, 2, 0): 3667230734942473236123547784705998848,
    (7, 5, 0): 1161027754719752209717804334135115776,
    (7, 6, 0): 231451685394859825536576724890812416,
    (7, 7, 0): 4874968239418393513527165485599162368,
    (0, 7, 0, 0): 57100103352839105509477610681832308736,
    (1, 6, 0, 0): 25424622555647472191438531688409333760,
    (2, 5, 0, 0): 7719180119695613065960173721010307072,
    (4, 3, 0, 0): 1178829898119777071911542328108515328,
    (5, 0, 1, 0): 29209228176079142965024564435570655232,
    (5, 2, 0, 0): 7949438050954819834463374841749700608,
    (6, 1, 0, 0): 27162554979094603103855759269065392128,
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
    assert m == 155376 and m % 2 == 0 and len(COEFF) == 168
    floor = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(i) is int and i >= 0 for i in idx)
        assert type(c) is int and c > 0 and a <= W and b <= N-W
        assert sum(idx) > 0
        if len(tail) == 1:
            assert tail[0] <= min(W-a, N-W-b)
        else:
            p, q = tail
            assert p <= W-a and q <= N-W-b
            floor += c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 206
    assert diag == 155375475790064808891134242689338478428160
    assert max(values) == 181772540518960671153539451252113408
    assert floor - cap == 109692328063095061875475864309500336930816
    assert floor > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs, minimum = lower_bound()
    hi = upper_bound()
    assert hi == 77687
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "self_distances": own, "unordered_distances": pairs,
                         "minimum_external_neighbors": minimum, "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
