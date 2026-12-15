"""Integer certificate for ordinary GC(18,8,9)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from math import comb, perm

N, D, W, M = 18, 8, 9, 97240
F = (1 << N) - 1
ROWS = (
    "100000001302321111",
    "010000003302022330",
    "001000003101321232",
    "000100001000121223",
    "000010000101103312",
    "000001001301102120",
    "000000103301033022",
    "000000013100131011",
    "000000000011111131",
)


def construct():
    p, q = 7421, 254746
    assert p | q == F
    span = [0]
    # Low and high bits of each field row and its multiple by u.
    for row in ROWS:
        assert len(row) == N and set(row) <= set('0123')
        a = sum((int(c) & 1) << i for i, c in enumerate(row))
        b = sum((int(c) >> 1) << i for i, c in enumerate(row))
        for x, y in ((a, b), (b, a ^ b)):
            g = (x & p) ^ (y & q)
            t = (y & p) | (x & (F ^ p))
            v = (g << N) | t
            span += [u ^ v for u in span]
    assert len(span) == F+1 and span[0] == 0
    for v in span[1:]:
        assert 0 < v < 1 << (2*N)
        assert ((v >> N) | (v & F)).bit_count() >= D
        assert (v >> N).bit_count() % 2 == 0
    assert len(set(v >> N for v in span)) == 1 << 17
    f = [int(((v >> N) ^ 1).bit_count() == W) for v in span]
    assert sum(f) == M
    cols = [bytearray() for _ in range(N)]
    for v, use in zip(span, f, strict=True):
        if use:
            g, t = (v >> N) ^ 1, v & F
            for i, col in enumerate(cols):
                col.append(b'ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)])
    data = [base64.b64encode(zlib.compress(c, 6)).decode('ascii') for c in cols]
    recovered = [zlib.decompress(base64.b64decode(c, validate=True)) for c in data]
    assert len(recovered) == N and all(len(c) == M for c in recovered)
    seen = set()
    selected = iter(v for v, use in zip(span, f, strict=True) if use)
    for row in zip(*recovered, strict=True):
        word = bytes(row)
        assert len(word) == N and set(word) <= set(b'ACGT')
        assert word.count(b'C') + word.count(b'G') == W
        assert word not in seen
        seen.add(word)
        g = sum((c in b'CG') << i for i, c in enumerate(row))
        t = sum((c in b'TG') << i for i, c in enumerate(row))
        assert (((g ^ 1) << N) | t) == next(selected)
    assert len(seen) == M and next(selected, None) is None
    return span, data


def coverage(span):
    lifts = {v >> N: v & F for v in span}
    assert lifts[0] == F and len(lifts) == 1 << 17
    assert all(((v & F) ^ lifts[v >> N]) in (0, F) for v in span)
    edges = [(h, x, (h & -h).bit_length()-1, h.bit_length()-1)
             for h, x in lifts.items() if h.bit_count() == 2]
    assert len(edges) == 153
    exceptions = []
    tested = 0
    unit = [1 << i for i in range(N)]
    # r and r XOR F give the same two distances in reverse order.
    for r in range(1 << 17):
        if min(r.bit_count(), N-r.bit_count()) < D:
            continue
        tested += 1
        # A conflict-free class mask must be constant on each component.
        comp = unit.copy()
        for h, x, i, j in edges:
            d = (h | (x ^ r)).bit_count()
            # Complementing the low difference gives distance N+2-d.
            if min(d, N+2-d) < D and comp[i] != comp[j]:
                both = comp[i] | comp[j]
                if both.bit_count() > W:
                    break
                m = both
                while m:
                    k = m & -m
                    comp[k.bit_length()-1] = both
                    m ^= k
        else:
            # Bit k records that a union of components can have size k.
            sizes = 1
            for s in set(comp):
                sizes |= sizes << s.bit_count()
            if (sizes >> W) & 1:
                exceptions.append((r, set(comp)))
    assert tested == 68068 and len(exceptions) == 10
    # For these ten low differences, try every union of components
    # of size nine, and allow four class bits to change as well.
    for r, components in exceptions:
        unions = [0]
        for part in components:
            unions += [u | part for u in unions]
        possible = [g for g in unions if g.bit_count() == W]
        assert len(possible) == 2
        for g in possible:
            assert any(h.bit_count() == 4 and (h & g).bit_count() == 2
                       and min((h | (x ^ r)).bit_count(), (h | (x ^ r ^ F)).bit_count()) < D
                       for h, x in lifts.items())
    return comb(N, W)*(1 << N)


def projection_check(span):
    # Every codeword support is also a dual support by self-duality
    # with respect to the alternating binary inner product.
    for i in range(N):
        z = span[1 << i]
        for j in range(i+1):
            v = span[1 << j]
            cross = ((z >> N) & v) ^ ((v >> N) & z)
            assert cross.bit_count() % 2 == 0
    supports = {(v >> N) | (v & F) for v in span}
    assert not any((s ^ F) in supports for s in supports if s and s != F)
    full = sum(((v >> N) | (v & F)) == F for v in span)
    assert full == 2808 and len(supports) == 28817
    return full


def distances(span):
    # All odd class masks have precisely two lifts. For a fixed
    # difference, exactly half of the changing positions must be GC.
    hist = [0]*(N+1)
    for v in span:
        h, x = v >> N, v & F
        r = h.bit_count()
        assert r % 2 == 0
        pairs = 2*comb(r, r//2)*comb(N-r, W-r//2)
        d = (h | x).bit_count()
        assert pairs > 0 and (d >= D or v == 0)
        hist[d] += pairs
    assert hist[0] == M and sum(hist) == M*M
    hist[0] -= M
    assert hist[D] > 0 and not any(hist[:D]) and all(x % 2 == 0 for x in hist)
    hist = [x//2 for x in hist]
    assert sum(hist) == comb(M, 2)
    return hist


DUAL = {
    (0, 0): [0, 0, 197885452943514014842880, 18087205921790015569920, 1031023016720341401600, 45333854188576645120, 1539204499349331968, 25430893989297732, 0, 1973656138648330],
    (1, 0): [80209829275179490429894656, 15874628900364613054365696, 1422789863063231899107328, 86931778691652747526144, 4313420835630651801600, 197690400131763798016, 10564862343031846912, 1169121097384131584, 398684994866732224],
    (1, 1): [116551541252257036342657024, 15577255643823498493689856, 1093681394813665655390208, 53842495496741793562624, 2023989147230803853312, 52639294842585743360, 7962562457984273, 0, 117225336732989696],
    (2, 0): [118619057966794295998414848, 19089702862158352470769664, 1496653431407632472604672, 79114584889934223507456, 3096418616907736809472, 79241473797970165760, 0, 629290988039059840],
    (2, 1): [279346139399344456109916160, 33746316540693488213164032, 2103204122204394563305472, 86529426930195834601472, 2243869545730530344960, 4835573201030611968, 0, 2852084131104658432],
    (2, 2): [138648612078888600035393536, 14646133071209788755410944, 744086540533013908815872, 20337769449013959983104, 79377208144370679808, 0, 5239233283747855360, 1013896078821939328],
    (3, 0): [136274412116962528509034496, 20873763723474181447221248, 1565715569299955522732032, 79152950165396197998592, 3126329638681324814336, 146524542777479872512, 32070898423154798592],
    (3, 1): [268201816921378486669541376, 29388690818720294649200640, 1538842673698097642602496, 42214578364099678175232, 0, 0, 24542003603398975488],
    (3, 2): [226940744420866026907893760, 20327337943071368327200768, 698664540290018097233920, 0, 0, 239110078570478829568],
    (3, 3): [68801251881822432469712896, 4395704689510044779151360, 18271955594488439635968, 0, 2667466379483637874688, 526049934171689844736],
    (4, 0): [91755674562332188911599616, 13814478581228098985918464, 856814344274518711730176, 24755402150389947039744],
    (4, 1): [229614984678221891854401536, 21931856608302104196415488, 796703576324050387992576],
    (4, 2): [141136412997639825304584192, 8901935559022416561700864, 0, 0, 5653609442903303651328],
    (4, 3): [65806263315411146402430976, 2912219389121808759259136, 0, 36868633479578629701632, 9703215412436849917952],
    (5, 0): [76237978092408410159972352, 13331368704831182346387456, 958301276596481680211968, 61860286420933708611584],
    (5, 1): [153457097703874229610479616, 10462486265017815925784576, 0, 11939852193122727493632],
    (5, 2): [66623470652756535864721408, 2277439529387414106669056, 0, 70476487643917111525376],
    (5, 3): [283358271109988863705088, 0, 0, 6516257820003017949184],
    (5, 4): [0, 8013684196957192563195904, 478338464186463512690688, 0, 103017722757976535597056],
    (5, 5): [3527569165335729815945216, 7514529582488672165429248, 0, 0, 202612680823283178799104],
    (6, 1): [77820100462635821475823616],
    (6, 2): [0, 0, 625560750738444918980608],
    (6, 3): [0, 7652750362579088055468032],
    (6, 4): [9202520292479340751355904, 16608592339598907048722432, 0, 555413410802964753285120],
    (6, 5): [0, 27337176342841241259474944],
    (6, 6): [0, 42783310620126142766514176, 6243891723003538826067968],
    (7, 0): [65840899663772939758600192, 0, 18109934462403588661444608],
    (7, 1): [81902948617627866882899968],
    (7, 2): [58060924841222324074053632],
    (7, 3): [48223439528107309703102464],
    (7, 5): [0, 60751778768254430158520320],
    (7, 6): [0, 183372356120776050735054848],
    (7, 7): [0, 186172000332447783644561408],
    (8, 1): [85608897336194489089261568],
    (8, 7): [0, 961661918018203465306603520],
    (8, 8): [0, 2335038412880334224254566400],
    (9, 0): [4875236845542599566565572608],
    (9, 2): [3734157696322929507298181120],
    (9, 7): [343858099414889062257917952],
}
CELLS = {
    (5, 3, 0, 0): 888321595735263694852980736,
    (6, 0, 1, 0): 3361190112012093789455777792,
    (6, 1, 0, 0): 3899517452358670033449123840,
}


@cache
def sign(u, j, a):
    return sum((-1)**k * comb(j, k) * comb(u-j, a-k) for k in range(a+1))


@cache
def contrast(u, r, a, b, ell):
    return sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
               * perm(u-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def score(r, j, t):
    u = W-r
    total = 0
    for (a, b), row in DUAL.items():
        if max(a, b) > u:
            continue
        signs = sign(u, j, a)*sign(u, t, b) + sign(u, t, a)*sign(u, j, b)
        total += signs*sum(c*contrast(u, r, a, b, ell)
                           for ell, c in enumerate(row) if c)
    for (a, b, p, q), c in CELLS.items():
        if max(a, b) <= u:
            total += c*comb(u-a, p)*comb(u-b, q)*(
                comb(u-j, a)*comb(u-t, b) + comb(u-t, a)*comb(u-j, b))
    return total


def upper():
    m = 446832
    for (a, b), row in DUAL.items():
        for ell, c in enumerate(row):
            assert type(c) is int and c >= 0
            assert type(a) is type(b) is int and min(a, b) >= 0
            assert not c or 0 < max(a, b)+ell <= W
    floor = 0
    for (a, b, p, q), c in CELLS.items():
        assert all(type(x) is int and x >= 0 for x in (a, b, p, q, c))
        assert max(a+p, b+q) <= W and c > 0
        bins = comb(N, a)*comb(N-a, b)*comb(N-a-b, p)*comb(N-a-b-p, q)*2**(a+b)
        hits = m*comb(W, a)*comb(W, b)*comb(W-a, p)*comb(W-b, q)
        k, e = divmod(hits, bins)
        floor += 2*c*((bins-e)*k*k + e*(k+1)**2)
    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(W+1)
           for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    cap = m*(diagonal + (m-1)*max(off))
    assert sum(c > 0 for row in DUAL.values() for c in row) == 121
    assert len(CELLS) == 3 and len(off) == 315
    assert (diagonal, max(off)) == (200000000000017662372785173340160, 57504225451201660430475264)
    assert floor-cap == 110018243600660333845774592114688 > 0
    return m-1, dict(excluded=m, relations=len(off), diagonal=diagonal,
                     peak=max(off), occupancy=floor, cap=cap, gap=floor-cap)


def main():
    assert (N, D, W) == (18, 8, 9)
    assert M == 97240 > max(87516, 2*10908, 2*43632, 2*25740)
    span, columns = construct()
    full = projection_check(span)
    covered = coverage(span)
    hist = distances(span)
    hi, proof = upper()
    assert hi == 446831 > M
    result = json.dumps(dict(problem="dna-codes-constant-gc-content", table="GC",
                             n=N, d=D, w=W, size=M, lower_bound=M, upper_bound=hi,
                             min_distance=D, unordered_distances=hist,
                             covered=covered, full_checks=full, upper_certificate=proof,
                             encoding="18 ASCII columns, each zlib then base64",
                             words=columns), separators=(',', ':'))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert result.isascii() and len(result)+len(claim)+2 < 950000
    print(result)
    print(claim)


if __name__ == "__main__":
    main()
