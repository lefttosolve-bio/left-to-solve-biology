"""Integer certificates for ordinary constant-GC (13,5,6)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from math import comb, perm

N, W, D = 13, 6, 5
LOWER, UPPER = 14336, 45324
A = (270, 561, 785, 339, 512, 98, 424, 91, 806, 256, 13, 190, 0)
B = (105, 150, 202, 236, 240, 1, 2, 4, 8, 16, 32, 64, 128)
KEY = 256


def checksums(columns):
    values = [0]
    for c in columns:
        values += [x ^ c for x in values]
    return values


def witness(a, b):
    assert (N, D, W) == (13, 5, 6)
    assert len(a) == len(b) == 8192
    rows = defaultdict(list)
    for t, z in enumerate(b):
        rows[z].append(t)
    assert set(rows) == set(range(256))
    assert all(len(row) == 32 for row in rows.values())
    parent = Counter((g | t).bit_count() for g in range(8192)
                     if g.bit_count() % 2 == 0 and a[g] in rows
                     for t in rows[a[g]])
    assert parent[0] == 1 and sum(parent.values()) == 32768
    assert min(set(parent) - {0}) == 5
    masks = [g for g in range(8192) if g.bit_count() == 6]
    layers = Counter(a[g] >> 8 for g in masks)
    assert layers == {0: 428, 1: 448, 2: 420, 3: 420}
    words = []
    for g in masks:
        if a[g] ^ KEY not in rows:
            continue
        for t in rows[a[g] ^ KEY]:
            word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in range(N))
            assert len(word) == 13 and set(word) <= set('ACGT')
            assert word.count('C') + word.count('G') == 6
            words.append(word)
    assert len(set(words)) == len(words) == LOWER == 14336
    return sorted(words), masks


def distances(words):
    # In each bit plane, bit j belongs to comparison partner j.
    full = (1 << LOWER) - 1
    mismatch = []
    for column in zip(*words):
        bits = dict.fromkeys('ACGT', 0)
        for j, c in enumerate(column):
            bits[c] |= 1 << j
        mismatch.append({c: full ^ mask for c, mask in bits.items()})

    hist = [0]*14
    later = full
    for i, word in enumerate(words):
        later ^= 1 << i
        ones = twos = fours = eights = 0
        for masks, c in zip(mismatch, word):
            v = masks[c]
            ones, v = ones ^ v, ones & v
            twos, v = twos ^ v, twos & v
            fours, v = fours ^ v, fours & v
            eights ^= v
        # Counts fit in four bits. Only the diagonal may be below five.
        assert ((fours & (ones | twos)) | eights) == full ^ (1 << i)
        bins = [later]
        for plane in (ones, twos, fours, eights):
            right = [m & plane for m in bins]
            bins = [m ^ r for m, r in zip(bins, right)] + right
        assert not any(bins[:5] + bins[14:])
        for d in range(5, 14):
            hist[d] += bins[d].bit_count()
    assert hist[5] > 0 and sum(hist) == comb(LOWER, 2)
    return hist


def outside(a, b, masks, limit):
    # Enumerate short nonzero errors with even class-change count.
    errors = [[] for _ in range(1024)]
    for u in range(8192):
        if u.bit_count() in (0, 2, 4):
            for v in range(8192):
                if 0 < (u | v).bit_count() < 5:
                    errors[a[u] ^ b[v]].append((u, v))
    assert not errors[0]
    counts = Counter()
    small = {}
    by_class = [[g for g in masks if (a[g] ^ KEY) >> 8 == h] for h in range(4)]
    for residual in range(1, 1024):
        for g in by_class[residual >> 8]:
            hits = [(g ^ u, v) for u, v in errors[residual]
                    if (g ^ u).bit_count() == 6]
            counts[len(hits)] += 32
            if len(hits) <= limit:
                small[g, residual ^ a[g] ^ KEY] = hits
    assert sum(counts.values()) == comb(13, 6)*8192 - LOWER
    assert min(counts) == 3
    return dict(sorted(counts.items())), small


def exchanges(small, b, limit):
    # A minimal improving set must cover every deleted word at least twice.
    rep = {z: t for t, z in enumerate(b)}
    left = dict(small)
    sizes = [len(left)]
    while left:
        inverse = defaultdict(list)
        for row, hits in left.items():
            for h, v in hits:
                inverse[h].append((row, v))
        keep = {}
        for row, hits in left.items():
            g, z = row
            t = rep[z]
            removed = {(h, t ^ v) for h, v in hits}
            room = limit - len(removed)

            def shared(h, u):
                for other, v in inverse[h]:
                    j, k = other
                    s = u ^ v
                    if b[s] != k or ((g ^ j) | (t ^ s)).bit_count() < 5:
                        continue
                    extra = 0
                    for i, w in left[other]:
                        if (i, s ^ w) not in removed:
                            extra += 1
                            if extra > room:
                                break
                    else:
                        return True
                return False

            if all(shared(h, u) for h, u in removed):
                keep[row] = hits
        sizes.append(len(keep))
        assert len(keep) < len(left), sizes
        left = keep
    return dict(limit=limit, survivors=sizes)


PSD = {
    (0, 0, 2): 3330510044305520640,
    (0, 0, 3): 605547280782821632,
    (0, 0, 4): 74936475996874080,
    (0, 0, 5): 7401133431790017,
    (0, 1, 0): 438324028778657153024,
    (0, 1, 1): 119191997727219138560,
    (0, 1, 2): 18594950510966063104,
    (0, 1, 3): 2348741175517816320,
    (0, 1, 4): 289944196458572032,
    (0, 1, 5): 42428137439624784,
    (0, 1, 6): 10333688164851252,
    (0, 2, 0): 472119251652728586240,
    (0, 2, 1): 115906195912671526912,
    (0, 2, 2): 16836339649954832384,
    (0, 2, 3): 1948416306584332544,
    (0, 2, 4): 187867950686508640,
    (0, 3, 0): 591921637457927602176,
    (0, 3, 1): 146324837014204071936,
    (0, 3, 2): 22246574359900844032,
    (0, 3, 3): 2806996470047040512,
    (0, 3, 4): 282289954324158176,
    (0, 5, 0): 409253900173069778944,
    (0, 5, 1): 102313475043264102400,
    (0, 6, 0): 907382050963128713216,
    (0, 7, 0): 13443024940947614990336,
    (1, 0, 0): 531494024908866977792,
    (1, 0, 1): 140425155329774649344,
    (1, 0, 2): 21906317788070793216,
    (1, 0, 3): 2844285274843047424,
    (1, 0, 4): 376851207547350592,
    (1, 0, 5): 67404351120812512,
    (1, 1, 0): 1326175572011162796032,
    (1, 1, 1): 279739045107450118144,
    (1, 1, 2): 35870631387533635584,
    (1, 1, 3): 3772848140285075456,
    (1, 1, 4): 344016670349255040,
    (1, 1, 5): 3648524120928164,
    (1, 2, 0): 1554272387411691175936,
    (1, 2, 1): 301600387848073248768,
    (1, 2, 2): 35650474962591866880,
    (1, 2, 3): 3500093900434852864,
    (1, 2, 4): 300408705924920832,
    (1, 3, 0): 1566722356744016363520,
    (1, 3, 1): 266558357250655748096,
    (1, 3, 2): 25386159861807775744,
    (1, 3, 3): 1662145244503196416,
    (1, 4, 0): 1181027445320481767424,
    (1, 4, 1): 119424739257770557440,
    (1, 4, 3): 2950133111126203392,
    (1, 5, 0): 1111833265084215590912,
    (1, 5, 2): 13993558244762062848,
    (1, 6, 0): 1531788097424113795072,
    (2, 0, 0): 651959796403971424256,
    (2, 0, 1): 160396852172534022144,
    (2, 0, 2): 23272499656013377536,
    (2, 0, 3): 2494531444634296832,
    (2, 1, 0): 1779210116707919069184,
    (2, 1, 1): 357748755345916887040,
    (2, 1, 2): 43327174070017753088,
    (2, 1, 3): 3983234543846884352,
    (2, 2, 0): 1698783385582518403072,
    (2, 2, 1): 275850958054414286848,
    (2, 2, 2): 24012406735020347392,
    (2, 2, 3): 1289851782213231872,
    (2, 3, 0): 1465116757003614289920,
    (2, 3, 1): 161470184316725755904,
    (2, 3, 2): 1967523436040568064,
    (2, 3, 4): 1449796557767637760,
    (2, 4, 0): 934245998450602541056,
    (2, 4, 3): 25951277734738976768,
    (2, 5, 0): 1179092988716157239296,
    (2, 5, 2): 94495918842046906368,
    (2, 6, 0): 2353632291034316144640,
    (2, 7, 0): 3879465616720836689920,
    (3, 0, 0): 556620706439440826368,
    (3, 0, 1): 154342726390565896192,
    (3, 0, 2): 23123995307657138176,
    (3, 1, 0): 1839277711544206491648,
    (3, 1, 1): 340597314798987116544,
    (3, 1, 2): 34058281156852002816,
    (3, 2, 0): 1557193955564843958272,
    (3, 2, 1): 172516895327834406912,
    (3, 2, 3): 126163822620377792,
    (3, 3, 0): 950665012061500080128,
    (3, 3, 1): 3420627835604456448,
    (3, 3, 3): 25552204487251812352,
    (3, 4, 0): 994238247660025413632,
    (3, 4, 2): 28928208400537186304,
    (3, 4, 3): 56545937502204870656,
    (3, 5, 0): 1519266771077600641024,
    (3, 5, 2): 9452473251682502656,
    (3, 6, 0): 5958580016841808150528,
    (3, 7, 0): 8839262300352457736192,
    (4, 0, 1): 30375099561414922240,
    (4, 1, 0): 1832000896686391033856,
    (4, 1, 1): 236588764383511969792,
    (4, 2, 0): 1218050995947839684608,
    (4, 2, 2): 42791990475877318656,
    (4, 3, 0): 856690241113763479552,
    (4, 3, 2): 175096605742643150848,
    (4, 4, 0): 1557076664084335427584,
    (4, 5, 0): 4644652256806404882432,
    (4, 5, 1): 771893898180515594240,
    (4, 6, 0): 10720656078670928019456,
    (4, 7, 0): 16159652582086848544768,
    (5, 1, 0): 1617268632459009327104,
    (5, 2, 0): 1778805248848036364288,
    (5, 3, 0): 1210708315507735396352,
    (5, 4, 0): 5697282696334656143360,
    (5, 5, 0): 9454223527432201175040,
    (5, 6, 0): 18265835672697189695488,
    (5, 7, 0): 59085552800919300603904,
    (6, 0, 0): 10787755449060400562176,
    (6, 4, 0): 2109724094218791550976,
    (6, 5, 0): 9484870294833893212160,
    (6, 6, 0): 62377542376588264341504,
    (6, 7, 0): 84520048003015405207552,
}


OCC = {
    (0, 5, 0, 1): 23536083572320953696256,
    (0, 6, 0, 0): 61420172087841374863360,
    (1, 1, 0, 6): 3135013108248121180160,
    (1, 5, 0, 0): 24913226625349400395776,
    (4, 2, 0, 0): 10742893198911920406528,
    (5, 0, 0, 0): 208332906567593816489984,
}


def kraw(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def score(r, j, t):
    u, v = W-r, N-W-r
    value = 0
    for (a, b, ell), weight in PSD.items():
        if a > u or b > v:
            continue
        contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                       * perm(v-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
        value += weight * kraw(u, a, j) * kraw(v, b, t) * contrast
    for (a, b, x, y), weight in OCC.items():
        if a <= u and b <= v:
            value += (weight * comb(u-j, a) * comb(v-t, b)
                      * comb(u-a, x) * comb(v-b, y))
    return value


def upper_bound():
    m = UPPER + 1
    for (a, b, ell), weight in PSD.items():
        assert type(weight) is int and weight > 0
        assert a >= 0 and b >= 0 and 0 <= ell <= min(W-a, N-W-b)
    floor = 0
    for (a, b, x, y), weight in OCC.items():
        assert type(weight) is int and weight > 0
        assert min(a, b, x, y) >= 0 and a+x <= W and b+y <= N-W
        cells = (comb(N, a) * comb(N-a, b) * comb(N-a-b, x)
                 * comb(N-a-b-x, y) * 2**(a+b))
        hits = m * comb(W, a) * comb(N-W, b) * comb(W-a, x) * comb(N-W-b, y)
        q, s = divmod(hits, cells)
        floor += weight * ((cells-s)*q*q + s*(q+1)**2)
    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r+j+t >= D]
    off = max(values)
    cap = m*diag + m*(m-1)*off
    assert len(values) == 146 and floor > cap
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    a, b = checksums(A), checksums(B)
    words, masks = witness(a, b)
    hist = distances(words)
    limit = 9
    counts, small = outside(a, b, masks, limit)
    local = exchanges(small, b, limit)
    dual = upper_bound()
    print(json.dumps(dict(table="GC", n=N, d=D, w=W, size=LOWER,
                          words=words, unordered_distances=hist,
                          outside_conflicts=counts, exchanges=local,
                          upper_certificate=dual), separators=(',', ':')))
    print(json.dumps({"interval": [str(LOWER), str(UPPER)]}))


if __name__ == "__main__":
    main()
