"""Exact lower and upper certificates for A4^(GC,RC)(17,4,8)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 17, 4, 8, 7528960
LETTERS = "ATCG"
COMP = str.maketrans("ACGT", "TGCA")
A = (0, 10, 13, 7, 35, 43, 45, 37, 50, 59, 62, 55, 17, 26, 30, 21)
B = (64, 69, 75, 78, 82, 86, 91, 95, 97, 102, 105, 110, 115, 117, 121, 127)
ORDER = (0, 2, 4, 6, 8, 10, 12, 14, 15, 13, 11, 9, 7, 5, 3, 1)
# (outer GC mask, offset) pairs for center C, in three-byte records.
DATA = (
    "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"
    "A9sbSG1gZwO5DVQ14GiguoHGBo40cKyB4w30NHCigcEGTjUw0cDpBs42MNXAYgMXGtho4FoDhkb8GvFvJLiR"
    "kEaiGzE3EttIXCPxjSQ0ktRIciMpjWQ1Ym0kp5G8RvIbKWqkuBFbI5WN2BtpaKS1kbZG2hvpbMTZSHcjfY24"
    "GhloZLSRsUbGG5lsZK6R+UYWGllvxHCEoCMKOyLjEUUfwXyE2CN4vYD3C0S+QNQLxLxAxgtkvoChCb8m/JsI"
    "biKkiegmzE3ENhHXRHwTCU0kNZHcREoTWU1Ym8hpIq+J/CaKmihuwtZEZRP2JhqaaG2irYn2JjqbcDbR3URf"
    "E64mBpoYbWKsifEmJpuYa2K+iYUm1pu47SheR/E+is9RdJQ7jxJwlMCj3HOUyKNEHSXmKPcf5YGjZBwl8yjZ"
    "R3n8KE8epeIozUdpOcprR+k4Su9R3jrKJ/837UW8XyTyRaJeJOZFMl4k80Vu+TW3/prbf819v+axX2N4iaCX"
    "FPaSjC8p+iXMLxH7El4v4/0ykS8T9TIxL5PxMpkv4/PKzR/rgFcU+IpCX1HzK2p5RV6/wfs3RP6GqN8Q8xsy"
    "fkPmb7jlt9z6W27/Lff9lsd+y3+8qv98Vb97Vb9/VX96Vf/7qrY2a0czu5o52KyaZoabdaaZS8260qzrzWxt"
    "0UMteqRFj7boiRY91aKDLXqmRc+26LkWHW7R8y16oUVHW/Rii15u0Sster1Fb7RouEVvtuhki95u0bsteq9F"
    "77fowxZ91KKPW3S+RZda9EWLvmzRlRZ93aJvWvRti6626EaLvmvRDy36sUU/t+iXFplataVVEa2ytLK7Vemt"
    "2tOqwlbtbdW+VpW2an+rDrSqvFV1rTrUqq5W9bdqqFWeVp1r1UyrLrZquVWXW7Xaqq2vacdr7HqNg6+p5jWG"
    "X9OZ17j0mq68puuvYWqTpY1tbSS2sb2N1DZ2tpHbRlUbjjaq22hs40gbx9o43kZPGyfaGGzjVBsTbZxu42wb"
    "U20stnGhjY02rrVhateWdkW0y9LO7nalt2tPuwrbtbdd+9pV2q797TrQrvJ21bXrULu62tXfrqF2edp1rl0z"
    "7brYruV2XW7XarsMxwg6prBjMh5T9DHMx4g9xtYOPdShRzr0aIee6NBTHTrYoWc69GyHnuvQ4Q4936EXOnS0"
    "Qy926OUOvdKh1zv0RoeGO/Rmh0526O0Ovduh9zr0foc+7NBHHfq4Q+c7dKlDX3Toyw5d6dDXHfqmQ9926GqH"
    "bnTouw790KEfO/Rzh37pkKlTWzoV0SlLJ7s7ld6pPZ0q7NTeTu3rVGmn9nfqQKfKO1XXqUOd6upUf6eGOuXp"
    "1LlOzXTqYqeWO3W5U6udusupe50yObXFqQintjmV6NR2px50KtWpnU7tdirdqYedynVqj1OFTu11ap9TpU7t"
    "d+qAU+VOPe1UlVMOp6qdqnPqkFP1TjU6dcSpJqdecuqYU11OHXeqx6l+p044NejUkFMep0acOuXUhFOnnTrr"
    "1JRT7zh1zqkZpz5watapT51adOqCUxedWnbqc6cuO7Xq1FdOrTm14dQ1pzad+t6pn5zy7ZJfl/y7FNSl4C6F"
    "dCmsS8YuhXcprkvxXUrqUnKX0rqU1SVrl3K6lNel/C4VdKmoS8VdKulSWZdsXarsUm2XWrvU1qX2LnV2ydml"
    "vi65uuTu0miXxro03aW5Ls13aalLK10ydWtLtyK6Zelmd7fSu7WnW4Xd2tutfd0q7db+bh3oVnm36rp1qFtd"
    "3erv1lC3PN06162Zbl3s1nK3LndrtVuG4wQdV9hxGY8r+jjm48Qex7dHfj3y71FQj4J7FNKjsB4ZexTeo7ge"
    "xfcoqUfJPUrrUVaPrD3K6VFej/J7VNCjoh4V96ikR2U9svWoske1PWrtUVuP2nvU2SNnj/p65OqRu0ejPRrr"
    "0XSP5no036OlHq30yOf1m3Yn4HUFvq7Q19X8ulpe19ZePdSrR3r1aK+e6NVTvTrYq2d69WyvnuvV4V4936sX"
    "enW0Vy/26uVevdKr13v1Rq+Ge/Vmr0726u1evdur93r1fq8+7NVHvfq4V+d7dalXX/Tqy15d6dXXvfqmV9/2"
    "6mqvbvTqu1790Ksfe/Vzr37plalPW/oU0SdLH7v7lN6nPX0q7NPePu3rU2mf9vfpQJ/K+1TXp0N96upTf5+G"
    "+uTp07k+zfTpYp+W+3S5T6t9usule10yubTFpQiXtrmU6NJ2lx50KdWlnS7tdindpYddynVpj0uFLu11aZ9L"
    "pS7td+mAS+UuPe1SlUsOl6pdqnPpkEv1LjW6dMSlJpdecumYS10uHXepx6V+l064NOjSkEsel0ZcOuXShEun"
    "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"
    "uSTD5wR9rrDPZfxc0Z9j/pzYz/H6Au8viPyCqC+I+YKML8j8Ap8vb1YiAV8q8EuFfqnmL9XypUwr2rKiiBVZ"
    "Vti9ovQV7VlR4Yr2rmjfikpXtH9FB1ZUvqK6FR1aUdeK+lc0tCLPis6taGZFF1e0vKLLK1pdkeEyQZcVdlnG"
    "y4q+jPkysZfxXZXfqvxXFbSq4FWFrCpsVcZVha8qblXxq0paVfKq0laVtSrrqnJWlbeq/FUVrKpoVcWrKllV"
    "2apsq6pcVe2qWlfVtqr2VXWuyrmqvlW5VuVe1eiqxlY1vaq5Vc2vamlVK6vyuXIzjAm4osArCr2i5itquSLD"
    "VwR9pbCvZPxK0V9h/orYr/D6Gu+vifyaqK+J+ZqMr8n8Gp9vbhY1Ad8o8BuFfqPmb9TyjXzX5Lcm/zUFrSl4"
    "TSFrCluTcU3ha4pbU/yaktaUvKa0NWWtybqmnDXlrSl/TQVrKlpT8ZpK1lS2JtuaKtdUu6bWNbWtqX1NnWty"
    "rqlvTa41udc0uqaxNU2vaW5N82taWtPKmny+vVn4BHyrwG8V+q2av1XLt7rtqryuyvuqfK7ejH/uvKqAqwq8"
    "qnuuKvSqIq8q6qruv6oHrirjqjKvKvuqHr+qJ6+q4qqar6rlql67qo6r6r2qt67qk6u65U+69U+640+6+096"
    "9U/y+bP0ZwX8WYF/Vuif1fxntfxZt/xFt/5Fd/xFd/9Fr/5FpnVZ1tm2TuI629dJXWfnOrnrVK3jWKd6ncZ1"
    "jqxzbJ3j6/Ssc2KdwXVOrTOxzul1zq4ztc7iOhfW2Vjn2jqGDfw28N8geIOQDaI3MG8Qu0HcBvEbJGyQtEHy"
    "BikbZG1g3SBng7wN8jco2qB4A9sGlRvYN2jYoHWDtg3aN+jcwLlB9wZ9G7g2GNhgdIOxDcY3mNxgboP5DRY2"
    "WN/AcI2gawq7JuM1RV/DfI3Ya3hdx/s6kdeJuk7MdTKuk3kdwyZ+m/hvErxJyCbRm5g3id0kbpP4TRI2Sdok"
    "eZOUTbI2sW6Ss0neJvmbFG1SvIltk8pN7Js0bNK6Sdsm7Zt0buLcpHuTvk1cmwxsMrrJ2Cbjm0xuMrfJ/CYL"
    "m6xvctsNvG7gfQOfG+gGd94g4AaBN7jnBpE3iLpBzA3uv8EDN8i4QeYNsm/w+A2evEHFDZpv0HKD127QcYPe"
    "G7x1g0/+b9p3eH9H5HdEfUfMd2R8R+Z33PJXbv0rt/+V+/7KY3/F8D1B3yvsexm/V/T3mL8n9nu8fsD7ByJ/"
    "IOoHYn4g4wcyf8Dnx5sFWsCPCvxRoT+q+Ue1/Civv+H9NyL/RtTfiPkbGX8j82/c8ndu/Tu3/537/s5jf8fw"
    "E0E/KewnGX9S9E+YfyL2J7x+xvtnIn8m6mdifibjZzJ/xueXm3lbwC8K/EWhv6j5F7X8Iq9/4P0PIv9B1D+I"
    "+QcZ/yDzH9zyT279J7f/k/v+yWP/xOdf0r8U8C8F/kuh/1Lzv9TyL93yb936b93xb939b736b/1/JhVLbA=="
)


def checks(labels):
    row = [0]
    for a in labels:
        row += [x ^ a for x in row]
    return row


def reverse(x):
    return ((x & 0x5555) << 1) | ((x & 0xaaaa) >> 1)


def pack(data):
    s = base64.b64encode(zlib.compress(data, 9)).decode("ascii")
    assert zlib.decompress(base64.b64decode(s, validate=True)) == data
    return s


def alphabet():
    assert (N, D, W) == (17, 4, 8)
    assert len(A) == len(B) == N-1 and sorted(ORDER) == list(range(16))
    assert len(LETTERS) == 4 and set(LETTERS) == set("ACGT")
    for i, c in enumerate(LETTERS):
        assert (c in "CG") == bool(i >> 1)
        assert c.translate(COMP) == LETTERS[i ^ 1]
    for j, i in enumerate(ORDER):
        assert ORDER[15-j] == i ^ 1 and reverse(1 << i) == 1 << (i ^ 1)
    # Exhaust every pair of eight-bit masks.
    chunks = [[] for _ in range(256)]
    for g in range(256):
        for t in range(256):
            s = "".join(LETTERS[2*((g >> j) & 1)+((t >> j) & 1)] for j in range(8))
            chunks[g].append(s.encode("ascii"))
            assert len(s) == 8 and set(s) <= set("ACGT")
            assert s.count("C")+s.count("G") == g.bit_count()
            assert sum((c in "TG") << j for j, c in enumerate(s)) == t
            assert sum((c in "CG") << j for j, c in enumerate(s)) == g

    return chunks


def representatives(high):
    data = zlib.decompress(base64.b64decode(DATA, validate=True))
    assert len(data) == 3*4883
    reps = {}
    removed = set()
    for p in range(0, len(data), 3):
        g = int.from_bytes(data[p:p+2], "little")
        z = data[p+2]
        assert g.bit_count() == 7 and z < 128 and (2, g) not in reps
        reps[2, g] = high[g] ^ 16 ^ z
        # Remove every conflicting A group, against C and its mate G.
        for i, (a, b) in enumerate(zip(A, B, strict=True)):
            if g >> i & 1:
                continue
            h = g | (1 << i)
            for e in (a, a ^ b):
                if z ^ e in (0, *B):
                    removed.add(h)
                if z ^ e ^ 1 in (0, *B):
                    removed.add(reverse(h))
    assert len(removed) == 3048
    for g, s in enumerate(high):
        if g.bit_count() == 8 and g not in removed:
            reps[0, g] = s ^ 16
    assert len(reps)*512 == M
    return reps


def check_distances(groups, low):
    # For each class-mask XOR x, tabulate all possible syndromes of
    # a low-bit XOR y giving distance below four, excluding the diagonal.
    small = [sum(1 << i for i in I) for k in range(D)
             for I in combinations(range(16), k)]
    assert len(small) == 697
    bad = {}
    for x in small:
        if x.bit_count() > 2:
            continue  # Same center gives even weight, different costs one.
        for u in range(2):
            bad[x, u] = {low[y] for y in small if (x or y or u)
                         and u + (x | y).bit_count() < D}
    assert 0 not in bad[0, 0]
    close = 0
    for c, row in enumerate(groups):
        for e in range(c, 4):
            u = int(c != e)
            # Outer class-mask weights are 8-(center class bit).
            # Only 0,2 (same class) or 1 (different classes) can be close.
            changes = [x for x in small if x.bit_count()+u < D
                       and x.bit_count() % 2 == ((c ^ e) >> 1)]
            assert all(x.bit_count() <= 2 for x in changes)
            for x in changes:
                excluded = bad[x, u]
                for g, k in row.items():
                    h = g ^ x
                    if c == e and h < g:
                        continue
                    v = groups[e].get(h)
                    if v is not None:
                        assert k ^ v not in excluded
                        close += 1
    count = sum(map(len, groups))
    assert count == 2*M//512 and count <= close <= count*(count+1)//2
    pairs = count*comb(512, 2) + comb(count, 2)*512**2
    assert pairs == comb(2*M, 2)
    return pairs, close


def build():
    chunks = alphabet()
    left = checks([1 << (ORDER.index(i) % 8) if i % 2 == 0 else 0 for i in range(16)])
    right = checks([1 << (ORDER.index(i) % 8) if i % 2 else 0 for i in range(16)])
    high, low = checks(A), checks(B)
    rows = [[] for _ in range(128)]
    for t, k in enumerate(low):
        assert 0 <= k < 128
        rows[k].append(t)
    images, lifts = [], []
    blocks = bytearray()
    for k, row in enumerate(rows):
        assert len(set(row)) == len(row) == 512
        mates = set()
        prev = 0
        decoded = []
        for t in row:
            assert 0 <= t < 65536 and low[t] == k
            blocks.extend((t ^ prev).to_bytes(2, "little"))
            prev = t
            r = reverse(t) ^ 65535
            assert reverse(r) ^ 65535 == t
            mates.add(r)
            decoded.append((left[t], right[t], left[r], right[r], t ^ r))
        dest = low[min(mates)]
        assert mates == set(rows[dest]) and len(mates) == 512
        images.append(dest)
        lifts.append(decoded)

    reps = representatives(high)
    groups = [{} for _ in LETTERS]
    listing = bytearray()
    own = [0]*(N+1)
    complement = bytes.maketrans(b"ACGT", b"TGCA")
    for (c, g), k in sorted(reps.items()):
        assert c in (0, 2) and 0 <= k < 128
        e, h, v = c ^ 1, reverse(g), images[k]
        for center, mask, key in ((c, g, k), (e, h, v)):
            # Each row contains exactly 512 distinct 16-bit t masks.
            # The byte and center checks certify every letter in every lift.
            assert 0 <= mask < 65536 and len(ORDER)+1 == N
            assert mask.bit_count() + (LETTERS[center] in "CG") == W
            assert mask not in groups[center]
            groups[center][mask] = key
        listing.extend(g.to_bytes(2, "little"))
        listing.append(k | (c << 6))
        a, b = chunks[left[g]], chunks[right[g]]
        x, y = chunks[left[h]], chunks[right[h]]
        mid, other = LETTERS[c].encode(), LETTERS[e].encode()
        diff = g ^ h
        for i, j, p, q, delta in lifts[k]:
            word, mate = a[i]+mid+b[j], x[p]+other+y[q]
            assert len(word) == len(mate) == N
            assert word.translate(complement)[::-1] == mate
            assert word.count(b"C")+word.count(b"G") == W
            # Complement preserves GC, also checked on the mate mask above.
            d = 1 + (diff | delta).bit_count()
            assert D <= d <= N
            own[d] += 1
    assert sum(own) == M
    pairs, close = check_distances(groups, low)
    return {"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
            "self_distances": {i: v for i, v in enumerate(own) if v},
            "doubled_pairs_checked": pairs, "near_group_pairs": close,
            "words": {"order": ORDER, "groups": pack(listing),
                      "rows": pack(blocks)}}


DUAL = {
    (0, 0): [0, 1557297091810485043200, 167857902715909996800, 14594108052364185600, 1196200850925600000, 104282596415918592, 10994329840135824, 1668678914059456, 485853301870222],
    (0, 1): [13135680574836793344000, 2509137448186164768000, 284520224674981152000, 26334128167987464000, 2338433625654181440, 226996565417998740, 27869836304184420, 5286818412929625, 1935653475286245],
    (0, 2): [19191845886105702297600, 3798397586537040614400, 448792176461159232000, 43632844653849696000, 4125325697278793280, 438322042024291152, 63027969694858168, 16882877673779260],
    (0, 3): [31691855927543583744000, 6651455386672605600000, 845420210086463827200, 90395986342738003200, 9768807667306396800, 1286452948615494660, 288279874864281300],
    (0, 4): [49653522439505510400000, 10985303045046345523200, 1484979896290834944000, 170883242988085555200, 20307762423633484800, 3212847845339932800],
    (0, 5): [89705925508728246681600, 21626015891813984851200, 3261199299032226988800, 433912327172053329600, 63595712067287400000],
    (0, 6): [151721842001264930304000, 39166161760257098112000, 6124752220011384960000, 547707391093358496000],
    (0, 7): [304445746430104972492800, 86182656089267933395200, 10071219481741690272000],
    (0, 8): [441142896653685338112000],
    (1, 0): [14307297503142117196800, 2763657397366330752000, 317946870256974940800, 30014969008668336000, 2744297664672942000, 279696329081407056, 37855283892456030, 9364129590281466],
    (1, 1): [19582366210528414003200, 3910129526473665868800, 467764658745360192000, 46297426282146144000, 4493545614290940480, 496101198531700944, 75168272191228216, 21298087347968860],
    (1, 2): [27632524942480227840000, 5701476703475517120000, 708247900776422160000, 73282407189845817600, 7518348438124633200, 897782718787554600, 155288215316584350, 51732635625613800],
    (1, 3): [39179530185764371200000, 8453134323872404992000, 1107493853816960064000, 122378673455222446080, 13705420571344101600, 1882408709699918400, 444174197252745960],
    (1, 4): [59185947216295710720000, 13453446599105050137600, 1874366730934266441600, 222898275947569622400, 27410975731032894000, 4505606369999935200],
    (1, 5): [87190168503974006016000, 21119738550278659200000, 3158681287935229056000, 400018925272782816000, 45636187143983436000],
    (1, 6): [140501969752469983257600, 36774207734364875174400, 5840291205882845712000, 549571765415793120000],
    (1, 7): [210953589840075962880000, 60981464637217732608000, 8243067177198741888000],
    (1, 8): [231642910471390209792000],
    (1, 9): [656551929438706549248000],
    (2, 0): [23363103733446319718400, 4772425302271949414400, 588059955862689945600, 60646076723621088000, 6274753197346233600, 781522582739790528, 162860810587002528],
    (2, 1): [30464157848047644672000, 6397077617590933728000, 813703907212421702400, 87105691170219758400, 9430592405170547520, 1245594049959839580, 280343851339291740],
    (2, 2): [36991232605054135296000, 7909454615066210304000, 1021788210357008640000, 110296733929564815360, 11846865312508786560, 1504004064424942080, 310059173029525920],
    (2, 3): [49395956776349129856000, 10952838081352046880000, 1473223870469280384000, 165979858831036810560, 18556223708784762000, 2422448567844685380, 501592289369371200],
    (2, 4): [60906951644736637440000, 13921588947368374272000, 1914218480263151462400, 212690942251461273600, 19939775836074494400],
    (2, 5): [82489408704284546764800, 19885839598354310380800, 2864215580009880096000, 306880240715344296000],
    (2, 6): [94817212928622632448000, 24080562013618446336000, 3386329033165094016000],
    (2, 7): [125129841039602695296000, 40664464725418069536000, 9382004465517395712000],
    (2, 8): [0, 45434058281542554624000],
    (2, 9): [1161477456736279947264000],
    (3, 0): [42327393304633774848000, 9310989185944111411200, 1260647006205906950400, 147726587108343297600, 18596404314835729200, 3457220464027249920],
    (3, 1): [47647221930571060224000, 10644239664163284480000, 1461695231682058464000, 172953908290904832000, 21731050506843437760, 3924470864625030720],
    (3, 2): [55063021462972653312000, 12452308243009207372800, 1719810869897774908800, 201152352360285406080, 23835787036351290000, 3525453345366912960],
    (3, 3): [59652557618430905856000, 13695511492202222592000, 1899051139775034685440, 215132651352063244800, 21550483772348731200, 884350533179393280],
    (3, 4): [70770449467646248320000, 16984907872235099596800, 2476965731367618691200, 294876872781859368000, 29487687278185936800],
    (3, 5): [67632392754397126656000, 16908098188599281664000, 2536214728289892249600, 281801636476654694400],
    (3, 6): [79304060425434324480000, 25690637163056324659200, 6143640673730912352000, 1923871950340006867200],
    (3, 7): [57280259205398541312000, 48294725130328758681600, 33974660328979123353600],
    (3, 8): [76566756506118278400000, 331500800969955961344000],
    (3, 9): [2597404705144609231872000],
    (4, 0): [75023371560128185958400, 17936271569937505075200, 2697653158993578240000, 364052188123345612800, 57619755247992537600],
    (4, 1): [80177516249100473548800, 19381859291136851308800, 2937481018806386707200, 395173133994427588800, 59990782780832904000],
    (4, 2): [73741036734197176780800, 17501587919697458304000, 2511266610280024396800, 284252894805502022400, 14568829007999666400],
    (4, 3): [74239536045725238988800, 17897031011023048684800, 2577761668254348576000, 276188750170108776000],
    (4, 4): [60456153671484899328000, 15114038417871224832000, 2267105762680683724800, 251900640297853747200],
    (4, 5): [48845808822055672627200, 14765360842304046374400, 3114873160093670976000, 723278910624712041600, 269907781460337820800],
    (4, 6): [14345673942814025011200, 17903647293480748800000, 9943310148040773504000, 5865889267526531443200],
    (4, 7): [12411392578018405171200, 80909445273543222336000, 77806597129038621043200],
    (4, 8): [0, 532011013216770447360000],
    (4, 9): [2902783584522188150784000],
    (5, 0): [147319664834337899904000, 38745775141728771916800, 6448700096978902963200, 854469223611651648000],
    (5, 1): [129954447793440068198400, 34206049719004939776000, 5622623290134243993600, 680956632423010944000],
    (5, 2): [106519546117806735513600, 26629886529451683878400, 3698595351312733872000],
    (5, 3): [73299004255347526656000, 18615620128342228992000, 2617821580548125952000],
    (5, 4): [53228566203598513728000, 17647009522145933529600, 4375810175891394240000, 1442629078788202905600],
    (5, 5): [0, 13150689297464297779200, 8767126198309531852800, 5479453873943457408000],
    (5, 6): [0, 52801348233838748544000, 39601011175379061408000, 26400674116919374272000],
    (5, 7): [0, 185403267656892020736000, 185403267656892020736000],
    (5, 8): [208564407145948613760000, 950075406545014189440000],
    (5, 9): [3185981543879157703680000],
    (6, 0): [276639407867297767219200, 78108151944928315392000, 8948299978103873587200],
    (6, 1): [229155378817942383206400, 67034591159624530041600, 9745746455138934240000],
    (6, 2): [113564783038267072512000, 28391195759566768128000],
    (6, 3): [71106459400231871616000, 29775507082183358496000, 11998892232125390592000],
    (6, 4): [1155474661414993920000, 34529714428835430604800, 34240845763481682124800],
    (6, 5): [0, 88620836147080421184000, 88620836147080421184000],
    (6, 6): [0, 197961686051988418560000, 197961686051988418560000],
    (6, 7): [230865271417851662592000, 562742080855566131520000, 505025763001103215872000],
    (6, 8): [330857172490264003584000, 1349445140642262343680000],
    (6, 9): [3192697920047002278912000],
    (7, 0): [503543355145038002995200, 32819669495199133747200],
    (7, 1): [335313757819246542336000, 103991785737051244032000],
    (7, 2): [46020775653805784832000],
    (7, 3): [0, 193380937913837786112000],
    (7, 4): [0, 378682134342227299584000],
    (7, 5): [102797129879279842406400, 720880977789150712934400],
    (7, 6): [222673045658037182208000, 1026058089996297566208000],
    (7, 7): [541066641590270315520000, 1583853399496174270464000],
    (7, 8): [0, 1228087954334293468416000],
    (7, 9): [391061982331629633024000],
    (8, 2): [754368347801438802432000],
    (8, 3): [1818920930185170459648000],
    (8, 4): [3044170955745989701632000],
    (8, 5): [4371430479515154671616000],
    (8, 6): [3811888085817545750016000],
    (8, 7): [4738224789087561547776000],
}

@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, ell = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def upper_bound():
    coeff = {(a, b, ell): v for (a, b), row in DUAL.items()
             for ell, v in enumerate(row) if v}
    assert len(coeff) == 301 and (0, 0, 0) not in coeff
    for (a, b, ell), v in coeff.items():
        assert type(v) is int and v > 0
        assert 0 <= a <= W and 0 <= b <= N-W
        assert 0 <= ell <= min(W-a, N-W-b)

    def score(r, j, t):
        return sum(v*kernel(idx, r, j, t) for idx, v in coeff.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(values) == 317 and diag == 359678612558524575231704678400
    assert max(values) == -8504308617089712537600
    return (1 + diag // (-max(values))) // 2


def main():
    result = build()
    upper = upper_bound()
    assert 6587200 < M <= upper == 21146846
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record.encode())+len(claim.encode())+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
