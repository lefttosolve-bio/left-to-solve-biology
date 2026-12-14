"""Exact certificate for A4^(GC,RC)(18,6,9)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W, M = 18, 6, 9, 781440
FULL = (1 << N) - 1
LETTERS = "ATCG"
COMP = str.maketrans("ACGT", "TGCA")
H = (
    "100000002111011113",
    "010000033101102333",
    "001000030021233213",
    "000100011131102102",
    "000010021110320211",
    "000001003133133331",
    "000000123032120100",
)
SHIFT = "330200000111111111"


def rev(x):
    return int(f"{x:018b}"[::-1], 2)


def checks(labels):
    values = [0]
    for x in labels:
        values += [y ^ x for y in values]
    return values


def columns():
    assert (N, D, W) == (18, 6, 9)
    assert len(H) == 7 and len(SHIFT) == N
    assert all(len(row) == N and set(row) <= set("0123") for row in H)
    assert set(SHIFT) <= set("0123")
    a, b = [], []
    for i in range(N):
        col = [int(row[i]) for row in H]
        b.append(sum(v << (2*j) for j, v in enumerate(col)))
        a.append(sum((0, 2, 3, 1)[v] << (2*j) for j, v in enumerate(col)))
        for g, t in product(range(2), repeat=2):
            x = LETTERS[2*g+t]
            assert x in "ACGT" and (x in "CG") == bool(g)
            assert x.translate(COMP) == LETTERS[2*g+(t ^ 1)]
            assert rev(1 << i) == 1 << (N-1-i)
    assert set(LETTERS) == set("ACGT") and len(LETTERS) == 4
    target = 0
    for i, v in enumerate(map(int, SHIFT)):
        if v & 2:
            target ^= a[i]
        if v & 1:
            target ^= b[i]
    return a, b, target


def distance_check(a, b):
    # Every nonzero XOR at a letter has one of these three syndromes.
    single = [(x, y, x ^ y) for x, y in zip(a, b, strict=True)]
    short = {0}
    for size in (1, 2):
        for cols in combinations(single, size):
            for labels in product(*cols):
                z = 0
                for v in labels:
                    z ^= v
                assert z not in short
                short.add(z)
    assert len(short) == 1432
    count = 0
    for cols in combinations(single, 3):
        for x, y, z in product(*cols):
            assert x ^ y ^ z not in short
            count += 1
    assert count == 22032


def pack(data):
    data = bytes(data)
    s = base64.b64encode(zlib.compress(data, 9)).decode("ascii")
    assert zlib.decompress(base64.b64decode(s, validate=True)) == data
    return s


def build():
    a, b, target = columns()
    distance_check(a, b)
    low = checks(b)
    rows = defaultdict(list)
    for t, k in enumerate(low):
        rows[k].append(t)
    assert len(rows) == 4096
    indices, images = {}, {}
    blocks = bytearray()
    for i, (k, row) in enumerate(sorted(rows.items())):
        assert len(row) == len(set(row)) == 64
        indices[k] = i
        image = {FULL ^ rev(t) for t in row}
        dest = low[next(iter(image))]
        assert len(image) == 64 and image == set(rows[dest])
        images[k] = dest
        prev = 0
        for t in row:
            assert 0 <= t <= FULL and low[t] == k
            blocks.extend((prev ^ t).to_bytes(3, "little"))
            prev = t
    # A table of all six-letter chunks. Concatenation is injective.
    chunks = ["".join(LETTERS[2*((g >> j) & 1)+((t >> j) & 1)]
                      for j in range(6)) for g in range(64) for t in range(64)]
    assert len(set(chunks)) == 4096

    def decode(g, t):
        return (chunks[((g & 63) << 6) | (t & 63)]
                + chunks[(g & 4032) | ((t >> 6) & 63)]
                + chunks[((g >> 12) << 6) | (t >> 12)])

    high = checks(a)
    doubled = {g: target ^ k for g, k in enumerate(high)
               if g.bit_count() == W and target ^ k in rows}
    assert len(doubled) == 24420
    groups = bytearray()
    hist = Counter()
    alphabet = set("ACGT")
    seen = set()
    for g, k in doubled.items():
        assert 0 <= g <= FULL and g.bit_count() == W
        assert k ^ high[g] == target
        h = rev(g)
        assert g != h and doubled[h] == images[k]
        if g > h:
            continue
        assert g not in seen and h not in seen
        seen.update((g, h))
        groups.extend(g.to_bytes(3, "little"))
        groups.extend(indices[k].to_bytes(2, "little"))
        for t in rows[k]:
            u = FULL ^ rev(t)
            assert high[h] ^ low[u] == high[g] ^ low[t] == target
            word, mate = decode(g, t), decode(h, u)
            assert word.translate(COMP)[::-1] == mate
            for s in (word, mate):
                assert len(s) == N and set(s) <= alphabet
                assert s.count("C") + s.count("G") == W
            dist = ((g ^ h) | (t ^ u)).bit_count()
            assert D <= dist <= N
            hist[dist] += 1
    assert seen == doubled.keys()
    assert sum(hist.values()) == M > 699624 > 698592
    assert len(groups) == M//64*5 and len(blocks) == 4096*64*3
    sizes = [len(rows[k]) for k in doubled.values()]
    assert sum(sizes) == 2*M
    within = sum(comb(s, 2) for s in sizes)
    across = sum(s*(2*M-s) for s in sizes)//2
    assert within + across == comb(2*M, 2)
    return {"blocks": pack(blocks), "groups": pack(groups)}, dict(sorted(hist.items()))


DUAL = {
    (0, 0): [0, 0, 920141158366812036000709014624000, 125636632041080730688477920288000, 9668792381731791610445212608000, 761201175965314758234398023680, 45002473840965293825169276720, 4051505087876944451099734960],
    (0, 1): [160155778446346710819127968414720000, 54897685770799610129871839492582400, 7288215078164648357850389224905600, 662146783769186659275749158608000, 51205285256170273263990414144000, 3870003918587586790510482163920, 324058476224140343883850490448, 35448422849230913204494871982, 7021881891805565543059773615],
    (0, 2): [333545552446386148373471503080499200, 86500166939475461165372901037056000, 10588711198259868661818853026451200, 929763212033050548305246108467200, 70392263585713489765415810617200, 5135747672670612180736792306704, 379561365973444480266296682840, 18391023988567562134516512084],
    (0, 3): [571571814048105615947155717259673600, 139655455305549409178882569143705600, 17119939473769752451427962085913600, 1551437391917924159123722728096000, 124696525912439183517031648953600, 9984605661848116193996433863232, 779566572197046779995192495152],
    (0, 4): [618793494632128305209191760179200000, 166110644704726404526041692474572800, 20995591260633213786672351119155200, 1868478726105138239538683894092800, 129323578660503052473067508524800],
    (0, 5): [738807156476752838546202397636608000, 216544601367560662365960541725004800, 26971195539569788905529273414272000, 2010322382454569172026126912659200],
    (0, 6): [706079211622672759497871454506752000, 227404135628493412403586266714419200, 19947849461694731546239102864012800],
    (0, 7): [0, 0, 69786203205165369894676712367360000],
    (0, 8): [54250737716204639245618882099200000],
    (0, 9): [102017160919469994213166536903598080000],
    (1, 1): [320412046869529837574556234859315200, 62305505927980972914571711907328000, 6588316437286585873835902671532800, 527945044466590843542776716104000, 37565517796939117317246753738240, 2645326505040040010216962915344, 201509396371145438311780188820, 17784872473432766443043856411, 1880535624713917057861287170],
    (1, 2): [1032190761990010542966369385626009600, 186731267798626511918425051043174400, 18978591331864925733345461092224000, 1489565776133647786506796898496000, 104936204797563202768171965288960, 7297649562730317771274422983712, 512845269266544049542498679888, 15661443986686047139352225320],
    (1, 3): [1326540758436393883681692955880448000, 234903616953415917203922335210880000, 23388745148169342342982544335680000, 1785020557427762888245806887184000, 119304653841032070697184168524800, 7093881736697144569136242005720],
    (1, 4): [1622687495708336134589502867717120000, 289308760614952113771206138945088000, 28479101911357922272159357070880000, 2062984939024787240328140210208000, 115591173549317036895476941588800, 1345580798516212867128848928600],
    (1, 5): [1792554655837340950423786656364953600, 308867352383496167308742154466406400, 26213259013910248906636946920857600, 1085740131431385618124362051225600],
    (1, 6): [1880794928587435188819951284613734400, 288927142122218846341214320201728000, 11342545452948767222668860438681600],
    (1, 7): [1863998465078332508251151341445529600, 149678828567082119435372143700198400],
    (1, 8): [3057172646932283234743198491512832000, 2986312932830335737036874743268992000],
    (2, 2): [666466415117301079820308436706816000, 112089951914565011437487126813760000, 10693939099680096752564365986000000, 788301942601013506849159686528000, 51811316008007215243918186944000, 3319258802240825921190193520040, 206542298440477738211706883650],
    (2, 3): [1585352690117835755489170705797120000, 257337616727585739266365837579200000, 23395747824298635136490612229120000, 1590839743373995362941654593632000, 89243112948546847645811891635200, 3925900199343477996294264210600],
    (2, 4): [1520101748448715298112726606322560000, 231360780888740921427179506438502400, 18076890742823900050861216564454400, 805698240671167980324560250278400, 0, 4605892843301913445090879870800],
    (2, 5): [1444016343220740138278935445945241600, 202996262499438576887825418224640000, 11577793892260910322152809650585600, 0, 237363778272059037389351833272000],
    (2, 6): [1113982010769317857963209860039193600, 132568427024659562990094172241510400, 0, 1259812589720369842953382178592000],
    (2, 7): [530789620460824069655961537798912000, 113487941432446690515462636547968000, 59947390536915100626552512727360000],
    (2, 8): [2739479943259827631429752644954496000, 52162468630965971123611232218752000],
    (3, 3): [744141147589689131828557535247360000, 108686302941350304726085193279616000, 8187641635511365907440815457781760, 358100053110218246045270330678400, 809437649347366448123234520000, 0, 1642411133816389994191545290880],
    (3, 4): [1245156390403609505475918105354240000, 163714478120515149289359003445248000, 9108035534697126146993044729958400, 0, 0, 55243656338165363336052841056000],
    (3, 5): [784972983691355794071264884708352000, 78045805160028362247122411687808000, 0, 0, 805138713314406253268565455376000],
    (3, 6): [173731054484072283156598371443712000, 13446875852691056043323736320640000, 0, 2328637311958073877504850186080000],
    (3, 7): [84247764864091594467219760290048000, 232185245346771297478633487239488000],
    (4, 4): [341566668366485916024022037317632000, 34785299099952316973845720994181120, 544826884827555902175687033350400, 0, 157308349021156690130517417273600, 135771192409955325724139210732160],
    (4, 5): [189812282993160085925742798987264000, 17385778679868129531988937696947200, 0, 221590224923316536192408639136000, 374993308056528318459908993587200],
    (4, 6): [0, 164984135380741264398130978834176000, 41246033845185316099532744708544000],
    (4, 7): [0, 537756361421534722984105276047360000],
    (4, 8): [922073832646552276960810029705216000],
    (4, 9): [914021712769736297174249439525888000],
    (5, 5): [0, 63336991239224519658548564150092800, 17593608677562366571819045597248000, 2639041301634354985772856839587200],
    (5, 6): [0, 430205089137227778387284220837888000, 107551272284306944596821055209472000],
    (5, 7): [164793842212424554286794947979468800, 943743889876974814349824010388480000, 74508909551911126407111189550156800],
    (5, 8): [0, 4371952001608213275235080679701120000],
    (6, 6): [0, 432194709356160523553191002463872000, 108048677339040130888297750615968000],
    (6, 7): [0, 2493342733762431401975122791881088000, 1338673156699687528481831979157248000],
    (6, 8): [0, 13552488121092691675778888306003712000],
    (6, 9): [68512439765631175600792213843559424000],
    (7, 7): [0, 3702421333100953715515600880454912000, 2979946465394370365575501070194944000],
    (7, 8): [0, 29861448339224029911730138333301760000],
    (7, 9): [50299790154964891921442484512842752000],
    (8, 8): [0, 28776410217545103890822086818416640000],
    (8, 9): [113796141561152551187497378762242048000],
}
CELLS = {(0, 8, 0, 0): 2177393693603678571198132992878313472000, (1, 7, 0, 0): 91616382779350777876419888996679680000, (3, 6, 0, 0): 15934346967366594981626809416155136000}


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
    # Exclude a doubled code of this size.
    m = 6753458
    raw = {(a, b, ell): v for (a, b), row in DUAL.items()
           for ell, v in enumerate(row) if v}
    raw.update(CELLS)
    for idx, v in raw.items():
        a, b, *tail = idx
        assert 0 <= a <= W and 0 <= b <= N-W and type(v) is int and v > 0
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W-a, N-W-b)
        else:
            c, d = tail
            assert 0 <= c <= W-a and 0 <= d <= N-W-b
        diag = kernel(idx, 0, 0, 0)
        assert diag > 0

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j)) for idx, c in raw.items())

    # r changes of class each way, j GC mismatches and t AT mismatches.
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*score(0, 0, 0) + m*(m-1)*max(values)
    floor = 2*sum(raw[idx]*collisions(idx, m) for idx in CELLS)
    assert len(raw) == 171 and len(values) == 351
    assert score(0, 0, 0) == 5535848092927567262005138202969245728768000
    assert max(values) == 185795240656320187200012387336192000
    assert floor - cap == 5784275759850230246193940109048543772672000
    assert floor > cap and m % 2 == 0
    return m//2 - 1


def main():
    words, hist = build()
    upper = upper_bound()
    assert M <= upper == 3376728
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "self_distances": hist,
                         "doubled_pairs_checked": comb(2*M, 2),
                         "encoding": "ATCG, LE24 masks, LE16 indices, zlib/base64",
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
