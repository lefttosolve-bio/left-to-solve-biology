"""An explicit quaternary length-7 code with minimum edit distance 3.

The interval encloses the cardinality of this construction. It proves
E_4(7,3) >= 373. No optimality claim is made. Python standard library only.
"""
import json
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product

N = 7
D = 3
WORDS = """
AAAAAAA AAACACG AAACTTT AAAGAGT AAAGCCC AAATATC AAATGGG AACATCT AACCGTC AACCTGG
AACGAAG AACGGGA AACTCCG AACTTAC AAGACGC AAGCCAG AAGCGGT AAGGCTT AAGGTCG AAGTAAT
AAGTTTA AATAGTG AATCAAC AATCCCA AATGGAT AATGTTC AATTCGT AATTGCC ACAACCT ACACGCC
ACAGGTA ACATAAG ACCAATC ACCAGGG ACCCCGT ACCCTAA ACCGGAC ACCGTTG ACGAGCA ACGCTGC
ACGGAGG ACGTACC ACGTGTT ACTGTCA ACTTAGA ACTTCTC ACTTTAT AGAAGGC AGACAAT AGAGTGG
AGATTCA AGCCATA AGCCCAC AGCCGCG AGCTCGA AGGAACG AGGATTT AGGGCAA AGGGGTC AGGTCCT
AGGTTAG AGTATGA AGTCAGG AGTCTCC AGTGCTG AGTTATT ATAATTG ATACCGA ATAGAAC ATATCTT
ATCACTA ATCCACC ATCGATT ATCGCGG ATCTGCT ATGCGTA ATGGACA ATGGGAG ATGGTGT ATTAAGT
ATTACCC ATTCCAT ATTCGGC ATTTGAA ATTTTCG CAAACAT CAAAGCG CAACTAA CAAGATA CAATCGC
CAATTTG CACAGGC CACCATG CACCCGA CACCGCT CACGTAT CACTCTT CACTGAG CAGAAAG CAGCCTC
CAGGCCA CAGGGAC CAGTTCT CATACGG CATATAC CATCAGT CATCTCG CATGACC CATTCAA CCAAACC
CCAATGG CCACCTA CCAGCGT CCAGTAC CCATGCA CCCATTA CCCCAGC CCCGAAA CCCGGCG CCCTACT
CCCTCGG CCCTGTC CCGAATT CCGACCG CCGCACA CCGCGAG CCGTTAA CCTAGAT CCTCCCT CCTCTGA
CCTGGGC CCTGTTT CCTTATG CCTTTCC CGACCCC CGACGGG CGAGACG CGAGGTT CGATTAT CGCAGAA
CGCCTAG CGCGCCT CGCTAAC CGCTGGT CGGAAGA CGGACAC CGGAGCT CGGCTTA CGGGAAT CGGGCGG
CGGGTCC CGGTGTG CGTATTG CGTCATC CGTCGCA CGTGGAG CGTTCCG CTAACCA CTAAGGT CTACACT
CTACTGC CTAGCAG CTATAAA CTCAAAT CTCCCCG CTCCGAC CTCCTTT CTCGCTC CTCTTCA CTGAGTC
CTGCCAA CTGGGGA CTGTAGG CTGTCCC CTGTGAT CTTAACG CTTACTT CTTCGTG CTTGGCT CTTGTAA
CTTTTGT GAAAGAC GAAATGT GAACCCT GAACGTG GAAGCAA GAATACA GACACAG GACAGTT GACCGAA
GACGATC GACGCGT GACTAGG GAGATTG GAGCGCC GAGCTAT GAGGACT GAGGGTA GAGGTGC GAGTCAC
GATAAAT GATCCGC GATGGCG GATTGGA GATTTAG GCAAGGA GCAATTC GCACAAA GCAGAGC GCAGCTG
GCATGAT GCCAAGT GCCAGCC GCCCCTC GCCGTCT GCCTCAA GCCTTGC GCGAAAC GCGCCGA GCGGCCC
GCGGGGT GCGGTAG GCGTGCG GCTATCG GCTCATT GCTCGGG GCTCTAC GCTGGAA GCTTTTA GGAAAGG
GGAACTT GGACTGA GGAGGCA GGATCAG GGATGTC GGCATAC GGCCACT GGCCCGG GGCGCTA GGCGGGC
GGCTCCC GGCTTTG GGGACCA GGGCAGC GGGCGTT GGGCTCG GGGGATG GGGTAAA GGGTTGT GGTAACC
GGTAGGT GGTCCAA GGTGAGA GGTGTAT GTACCAC GTAGGGG GTAGTTT GTATAGT GTATTCC GTCACCT
GTCCGGT GTCGACG GTCGTGA GTCTTAT GTGATAA GTGCAAG GTGCTTC GTGGCAT GTGTGGC GTTAATA
GTTAGAG GTTATGC GTTCTCT GTTGCCA GTTTAAC GTTTCGG GTTTGTT TAAACTC TAAATAG TAACAGA
TAAGGGC TAAGTCT TAATGAA TACAAAC TACCCAT TACCTTA TACGGTG TACTTGT TAGAGAT TAGATCC
TAGCATT TAGGTAA TAGTACG TAGTGTC TATACCT TATCGAG TATGCAC TATGTGG TATTAGC TATTCTG
TATTTCA TCACATC TCACCGG TCAGGAG TCATCCC TCATTTT TCCAACA TCCACTG TCCATAT TCCCAAG
TCCCGTT TCCCTCC TCCGCGC TCCTGGA TCGAGGC TCGCCAC TCGGTTC TCGTAGT TCGTCTA TCTACAA
TCTCTTG TCTGAAT TCTGCCG TCTTGAC TGAACCG TGAATTA TGACTAC TGAGAAA TGATATG TGATGCT
TGCACGT TGCCCCA TGCGACC TGCGCAG TGCGTTT TGCTTAA TGGAATC TGGATGG TGGCCTG TGGCGAA
TGGGGCG TGGTCGC TGTAAAG TGTCTGT TGTGGTA TGTTCAT TGTTGGG TGTTTTC TTAAATT TTAAGCC
TTACGAT TTACTCG TTAGCTA TTATTGA TTCAAGG TTCATTC TTCGGAA TTCTATA TTCTCAC TTGACAG
TTGCCCT TTGCGGG TTGGAGC TTGGGTT TTGTGCA TTGTTTG TTTAGGA TTTCAAA TTTCCTC TTTGATG
TTTGCGT TTTGTCC TTTTACT
""".split()


def levenshtein(x, y):
    # Table entry (i,j) is the cost of transforming x[:i] into y[:j].
    a = [[0] * (len(y) + 1) for _ in range(len(x) + 1)]
    for i in range(len(x) + 1):
        a[i][0] = i
    for j in range(len(y) + 1):
        a[0][j] = j
    for i, u in enumerate(x, start=1):
        for j, v in enumerate(y, start=1):
            a[i][j] = min(a[i - 1][j] + 1, a[i][j - 1] + 1,
                          a[i - 1][j - 1] + int(u != v))
    return a[-1][-1]


GROUP = tuple((p, rev) for p in ("0123", "0231", "0312") for rev in (False, True))
CYCLE = ("1100322 1120323 1120033 2120133 2200133 2230131 "
         "2230011 3230211 3300211 3310212 3310022 1310322").split()
SWITCHES = (("0010313", "0010310"), ("0121321", "0121313"))


def action(x, g):
    p, rev = g
    x = x.translate(str.maketrans("0123", p))
    return x[::-1] if rev else x


def orbit(x):
    return {action(x, g) for g in GROUP}


def signatures(x):
    for i in range(7):
        yield x[:i] + x[i+1:]
        for j in range(i+1, 7):
            yield x[:i] + "." + x[i+1:j] + "." + x[j+1:]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify_family(code):
    require(len(code) == 373, "size")
    reps = {min(orbit(x)) for x in code}
    counts = Counter(len(orbit(x)) for x in reps)
    require(counts == {1:1, 3:8, 6:58}, "orbit sizes")
    require(code == set().union(*(orbit(x) for x in reps)), "orbit expansion")

    # This additional check also certifies the starting 373 words.
    used = set()
    for x in code:
        require(len(x) == 7 and set(x) <= set("0123"), "alphabet or length")
        keys = set(signatures(x))
        require(used.isdisjoint(keys), "shared signature in code")
        used.update(keys)

    edges = [(action(a, g), action(b, g)) for a, b in SWITCHES for g in GROUP]
    even, odd = set(CYCLE[::2]), set(CYCLE[1::2])
    selected = even | {a for a, b in edges}
    require(len(selected) == 18 and selected <= code, "distinguished witness")
    core = code - selected
    candidates = set(CYCLE) | {v for pair in edges for v in pair}
    require(len(core) == 355 and len(candidates) == 36, "core or candidate size")

    blocked = {s for x in core for s in signatures(x)}
    free = set()
    for t in product("0123", repeat=7):
        x = "".join(t)
        if blocked.isdisjoint(signatures(x)):
            free.add(x)
    require(free == candidates, "the 36 compatible words")
    graph = {frozenset((a, b)) for a, b in combinations(candidates, 2) if levenshtein(a, b) < 3}
    ring = list(zip(CYCLE, CYCLE[1:]+CYCLE[:1]))
    require(graph == {frozenset(e) for e in edges + ring}, "residual graph")
    print("All 16,384 words checked. Residual graph on 36 words, 12 edges and a 12-cycle.", file=sys.stderr)

    # Maximum independent sets pick one end of each isolated edge and one
    # of the two alternating halves of the cycle. This gives 13 bits.
    # No other alphabet permutation, even followed by reversal, can map
    # one completion to another since both would have to contain the core.
    stabilizer = set()
    intersections = Counter()
    for perm in permutations("0123"):
        for rev in (False, True):
            g = ("".join(perm), rev)
            image = {action(x, g) for x in core}
            intersections[len(core & image)] += 1
            if image == core:
                stabilizer.add(g)
            else:
                require(len(image | core) > 373, "potential additional equivalence")
    require(stabilizer == set(GROUP), "core stabilizer")
    print("Core intersections under 48 transformations", sorted(intersections.items()), file=sys.stderr)
    fix = []
    for g in GROUP:
        # Preserving the order of every edge makes a fixed choice constant
        # on each cycle of the induced permutation of the twelve edges.
        perm = [edges.index((action(x, g), action(y, g))) for x, y in edges]
        require(sorted(perm) == list(range(12)), "edge permutation")
        for half in (even, odd):
            require({action(x, g) for x in half} == half, "alternating halves")
        seen, cycles = set(), 0
        for v in range(12):
            if v in seen:
                continue
            cycles += 1
            while v not in seen:
                seen.add(v)
                v = perm[v]
        fix.append(2**(cycles+1))
    require(fix == [8192, 128, 32, 8, 32, 8], "fixed-point counts")
    require(sum(fix) == 6*1400, "Burnside count")
    print("Fixed completion counts", fix, file=sys.stderr)
    print("Maximum for this core 373. Exactly 8192 completions of size 373 in 1400 classes.", file=sys.stderr)
    return core, edges, even, odd


REPS_B = """
0000000
0102010 0110110 1113111 1120211 1201021 1331331
0001013 0001102 0010023 0010211 0011222 0011303 0012132 0013010
0100022 0100313 0101320 0102332 0103223 0110301 0111121 0111230
0112002 0112323 0113212 0121012 0121203 0122122 0123311 0131033
0132113 0133021 0133132 1000312 1002222 1003023 1003211 1010122
1010331 1012013 1013233 1021131 1021223 1021302 1022032 1030021
1031313 1033332 1101231 1102213 1111312 1112133 1112221 1113032
1120332 1121113 1121321 1122023 1132031 1133123 1200223 1210232
1220012 1311323 1332223
""".split()
RINGS_B = [
    "0100131 0100313 0300323 0300232 0200212 0200121".split(),
    "1210020 1310010 3130010 3230030 2320030 2120020".split(),
    ("1021302 1023102 1023103 1032103 2032103 2031203 "
     "2031201 2013201 3013201 3012301 3012302 3021302").split(),
]


def verify_second(first_core):
    code = set().union(*(orbit(x) for x in REPS_B))
    require(len(code) == 373 and len(REPS_B) == 66, "second code size")
    require(all(len(w) == 7 and set(w) <= set("0123") for w in code), "second alphabet")
    hist = Counter(levenshtein(x, y) for x, y in combinations(code, 2))
    require(hist == {3:7830, 4:18366, 5:24747, 6:16038, 7:2397}, "second distances")
    print("Second distance distribution", sorted(hist.items()), file=sys.stderr)
    tail = ("0010023", "0100313", "1021302", "1120211")
    core = code - set().union(*(orbit(x) for x in tail))
    blocked = {s for x in core for s in signatures(x)}
    free = {"".join(t) for t in product("0123", repeat=7)
            if blocked.isdisjoint(signatures("".join(t)))}
    require(len(core) == 352 and len(free) == 42, "second core")
    graph = {frozenset((a, b)) for a, b in combinations(free, 2) if levenshtein(a, b) < 3}
    # Partition into three even cycles and nine disjoint pairs, with
    # twelve further constraints between parts. This bounds additions by 21.
    pairs = sorted({(action(a, g), action(b, g))
                    for a, b in (("0020031", "0120231"), ("1120211", "1020201"))
                    for g in GROUP})
    links = [(action("0120231", g), action(v, g))
             for v in ("1120211", "0100131") for g in GROUP]
    rings = [(x, y) for c in RINGS_B for x, y in zip(c, c[1:]+c[:1])]
    parts = RINGS_B + pairs
    require(len(pairs) == 9 and sum(map(len, parts)) == 42, "second partition")
    require({x for part in parts for x in part} == free, "second candidates")
    require(graph == {frozenset(e) for e in rings + pairs + links}, "second graph")

    # Equality forces alternating choices on each cycle and one end per pair.
    winners = set()
    for bits in product((0, 1), repeat=len(parts)):
        add = frozenset(x for part, b in zip(parts, bits) for x in part[b::2])
        if all(a not in add or b not in add for a, b in links):
            winners.add(add)
    require(len(winners) == 374 and code-core in winners, "second completion count")
    fix = []
    across = []
    for p in permutations("0123"):
        for rev in (False, True):
            g = ("".join(p), rev)
            image = {action(x, g) for x in core}
            across.append(len(first_core & image))
            if image == core:
                require(g in GROUP, "second stabilizer")
            else:
                require(len(image | core) > 373 and g not in GROUP, "second equivalence")
    require(max(across) == 25, "possible overlap of the two families")
    for g in GROUP:
        fix.append(sum({action(x, g) for x in w} == w for w in winners))
    require(fix == [374, 70, 26, 10, 26, 10] and sum(fix) == 6*86, "second class count")
    print("Second core of size 352 has 374 completions of size 373 in 86 classes.", file=sys.stderr)
    print("Together the two families yield 8566 codes of size 373 in 1486 classes.", file=sys.stderr)
    return code, core, pairs, winners


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def largest(graph):
    # Every independent set either omits v or includes v and omits its
    # neighbors. Return both tied branches. Separate components multiply.
    @lru_cache(None)
    def visit(mask):
        if not mask:
            return 0, (0,)
        component = queue = mask & -mask
        while queue:
            b = queue & -queue
            new = graph[b.bit_length()-1] & mask & ~component
            queue = (queue ^ b) | new
            component |= new
        if component != mask:
            a, x = visit(component)
            b, y = visit(mask ^ component)
            return a+b, tuple(i | j for i in x for j in y)
        v = max(bits(mask), key=lambda i: (graph[i] & mask).bit_count())
        rest = mask ^ (1 << v)
        a, omitted = visit(rest)
        b, taken = visit(rest & ~graph[v])
        if a > b+1:
            return a, omitted
        included = tuple(i | (1 << v) for i in taken)
        return b+1, included + (omitted if a == b+1 else ())

    size, solutions = visit((1 << len(graph))-1)
    visit.cache_clear()
    return size, set(solutions)


def extended(core, expected, core_size=346, matching=None):
    require(len(core) == core_size, "extended core")
    keys = {s for w in core for s in signatures(w)}
    free = sorted(w for w in map("".join, product("0123", repeat=7))
                  if keys.isdisjoint(signatures(w)))
    graph = [0]*len(free)
    for i, j in combinations(range(len(free)), 2):
        if levenshtein(free[i], free[j]) < 3:
            graph[i] |= 1 << j
            graph[j] |= 1 << i
    edges = sum(m.bit_count() for m in graph)//2
    if matching is not None:
        pairs = {frozenset((free[i], free[j])) for i, mask in enumerate(graph)
                 for j in bits(mask)}
        require(pairs == matching and all(m.bit_count() == 1 for m in graph), "matching")
    size, winners = largest(graph)
    require(core_size+size == 373 and all(w.bit_count() == size for w in winners), "optimum")
    for p in permutations("0123"):
        for rev in (False, True):
            g = ("".join(p), rev)
            image = {action(x, g) for x in core}
            if g in GROUP:
                require(image == core, "core symmetry")
            else:
                require(len(image | core) > 373, "other equivalence")
    maps = [[1 << free.index(action(x, g)) for x in free] for g in GROUP]
    fixed = [0]*6
    classes = 0
    for w in winners:
        indices = list(bits(w))
        images = [sum(row[i] for i in indices) for row in maps]
        require(all(v in winners for v in images), "action")
        classes += int(min(images) == w)
        for i, v in enumerate(images):
            fixed[i] += int(v == w)
    require((len(free), edges, fixed, classes) == expected, "extended counts")
    require(sum(fixed) == 6*classes, "orbit count")
    print("Core", core_size, "candidates", len(free), "edges", edges, "size", core_size+size, "completions", len(winners), "classes", classes, file=sys.stderr)
    return len(winners), classes


def check_extended(first, second):
    a = first - orbit("0120210") - orbit("0012220")
    b = second - orbit("0012132")
    n, i = extended(a, (63, 144, [8704, 152, 40, 8, 40, 8], 1492))
    m, j = extended(b, (54, 63, [3179, 175, 26, 10, 26, 10], 571))
    overlap = max(len(a & {action(x, ("".join(p), rev)) for x in b})
                  for p in permutations("0123") for rev in (False, True))
    require(overlap == 25 and 2*346-overlap > 373, "cross-family overlap")
    print("Together", n+m, "codes in", i+j, "classes at size 373.", file=sys.stderr)
    return a, b, n+m, i+j


REPS_D = """
0000000
0011100 0123210 1003001 1012101 1113111 1130311 1220221 1300031
0000121 0001133 0010210 0011312 0012333 0100302 0101212 0102021
0102330 0103203 0110001 0111230 0112103 0120023 0120331 0121221
0121313 0122112 0122233 0130213 0131011 0132301 0133002 0133333
1000203 1001321 1002022 1003123 1010231 1010322 1011033 1011202
1013012 1021132 1022212 1022331 1031111 1033332 1100122 1103331
1111213 1112221 1112332 1120232 1121322 1123021 1131231 1132113
1133212 1200332 1201131 1201223 1210212 1212031 1213023 1231312
1303312 1312112
""".split()


def verify_fourth(a, b, c):
    code = set().union(*(orbit(x) for x in REPS_D))
    require(len(code) == 373 and len(REPS_D) == 67, "fourth code size")
    require(all(len(w) == 7 and set(w) <= set("0123") for w in code), "fourth alphabet")
    hist = Counter(levenshtein(x, y) for x, y in combinations(code, 2))
    require(hist == {3:7863, 4:18324, 5:25758, 6:14898, 7:2535}, "fourth distances")
    print("Fourth distance distribution", sorted(hist.items()), file=sys.stderr)
    small = code - orbit("0000121") - orbit("0121221")
    pairs = {frozenset((action(x, g), action(y, g))) for g in GROUP
             for x, y in (("0000121", "0100111"), ("0121221", "0212213"))}
    extended(small, (24, 12, [4096, 64, 16, 4, 16, 4], 700), 361, pairs)
    d = small - orbit("0102021") - {"0000000"}
    n, k = extended(d, (40, 42, [7168, 160, 16, 4, 16, 4], 1228), 354)
    for other, expected in ((a, 24), (b, 24), (c, 26)):
        overlap = max(len(d & {action(x, ("".join(p), rev)) for x in other})
                      for p in permutations("0123") for rev in (False, True))
        require(overlap == expected and len(d)+len(other)-overlap > 373, "fourth overlap")
    return code, n, k


REPS_E = """
0000000
0101010 0133310 1023201 1030301 1110111 1222221 1231321 1302031
0001031 0001222 0010220 0011112 0011233 0012021 0013302 0100022
0100213 0102221 0103120 0103303 0110133 0111023 0111311 0112203
0113031 0113212 0120001 0120112 0121202 0130232 0131121 0131333
0132113 1000332 1001121 1003102 1010123 1012212 1013321 1020011
1021333 1022022 1022131 1023312 1030233 1031211 1033113 1100323
1102112 1103131 1103222 1111012 1111231 1113313 1122232 1130013
1131223 1132021 1133032 1201032 1212323 1213112 1220331 1221213
1230212 1301312
""".split()


def verify_fifth(a, b, c, fourth):
    code = set().union(*(orbit(x) for x in REPS_E))
    require(len(code) == 373 and len(REPS_E) == 67, "fifth code size")
    require(all(len(w) == 7 and set(w) <= set("0123") for w in code), "fifth alphabet")
    hist = Counter(levenshtein(x, y) for x, y in combinations(code, 2))
    require(hist == {3:7824, 4:18297, 5:25158, 6:15522, 7:2577}, "fifth distances")
    print("Fifth distance distribution", sorted(hist.items()), file=sys.stderr)
    inner = code - orbit("1020011") - orbit("1023201") - orbit("1231321")
    extended(inner, (24, 21, [108, 54, 12, 6, 12, 6], 33), 361)
    e = inner - orbit("0103120") - orbit("1003102") - orbit("1031211") - orbit("0121202")
    n, k = extended(e, (75, 108, [48024, 216, 36, 6, 36, 6], 8054), 337)
    d = fourth - orbit("0000121") - orbit("0121221") - orbit("0102021") - {"0000000"}
    require(len(d) == 354, "fourth core")
    for other, expected in ((a, 22), (b, 19), (c, 14), (d, 16)):
        overlap = max(len(e & {action(x, ("".join(p), rev)) for x in other})
                      for p in permutations("0123") for rev in (False, True))
        require(overlap == expected and len(e)+len(other)-overlap > 373, "fifth overlap")
    return code, n, k


REPS_F = """
0000000
0103010 0120210 1001001 1133311 1200021 1231321 1313131 1330331
0001210 0010122 0011303 0012031 0013113 0013220 0100321 0101102
0102022 0102231 0110333 0111013 0111222 0112121 0113132 0120302
0121323 0122112 0123201 0130012 0131031 0131120 0132213 0133003
0133322 1000102 1000323 1002113 1003022 1003331 1011311 1012023
1013302 1020011 1021032 1023123 1030121 1031333 1032222 1033112
1100332 1102212 1103223 1110031 1112313 1113012 1120113 1121122
1121331 1123021 1132032 1201012 1210213 1211332 1222132 1310123
1311112 1321223
""".split()


REPS_G = """
0000000
0011100 0101010 1001001 1100011 1121211 1132311 1220221 1302031
1310131 1323231
0000112 0001032 0010211 0011023 0012222 0012303 0013132 0100121
0101323 0102202 0103113 0110033 0110312 0111122 0111231 0112011
0112320 0120002 0121021 0121103 0122132 0123223 0130301 0132333
0133131 0133322 1000202 1002122 1002211 1003313 1011113 1011221
1012233 1012312 1013022 1020111 1021132 1022103 1030021 1031333
1032131 1033223 1103321 1113031 1113213 1120023 1121322 1130132
1131121 1200113 1202223 1203332 1213323 1222331 1223112 1301012
1310223
""".split()


def verify_last(a, b, c, fourth, fifth):
    d = fourth - orbit("0000121") - orbit("0121221") - orbit("0102021") - {"0000000"}
    removed = "1020011 1023201 1231321 0103120 1003102 1031211 0121202".split()
    e = fifth - set().union(*(orbit(x) for x in removed))
    require((len(d), len(e)) == (354, 337), "earlier cores")
    earlier = [a, b, c, d, e]
    f, g = (set().union(*(orbit(x) for x in reps)) for reps in (REPS_F, REPS_G))
    for code, counts in ((f, [7959, 18390, 25716, 15054, 2259]),
                         (g, [7761, 17658, 25416, 15873, 2670])):
        require(len(code) == 373 and all(len(w) == 7 and set(w) <= set("0123") for w in code), "last lists")
        hist = Counter(levenshtein(x, y) for x, y in combinations(code, 2))
        require(hist == dict(zip(range(3, 8), counts)), "last distances")
        print("Additional distribution", sorted(hist.items()), file=sys.stderr)
    last = g - orbit("1213323")
    n, k = extended(last, (12, 6, [64, 8, 4, 2, 4, 2], 14), 367)
    for base in (f, last):
        images = set()
        for p in permutations("0123"):
            for rev in (False, True):
                image = frozenset(action(x, ("".join(p), rev)) for x in base)
                images.add(image)
                require(all(len(image & other) <= 25 for other in earlier), "separate families")
        require(len(images) == 8, "eight distinct images")
        earlier.append(base)
    return f, g, n+1, k+1


REPS_C = """
0000000
0110110 1002001 1021201 1100011 1122211 1203021 1312131 1320231
0001102 0001211 0010122 0011131 0011303 0012010 0013221 0100131
0101230 0103003 0103222 0111320 0112001 0112213 0112332 0113123
0120032 0120313 0121021 0121133 0122122 0123201 0130102 0130223
0131212 0131331 0132303 0133111 1000103 1000321 1003232 1010023
1010212 1011113 1013302 1020111 1022132 1023331 1031011 1031223
1032033 1102133 1103323 1110132 1111333 1120123 1121112 1123233
1132121 1133031 1200223 1202012 1213213 1221023 1222031 1223312
1230112 1313112
""".split()


def check_exchanges(code, radius):
    # A new word displaces all old words sharing at least one signature.
    owners = {key: 1 << i for i, x in enumerate(sorted(code)) for key in signatures(x)}
    candidates = []
    counts = Counter()
    for x in map("".join, product("0123", repeat=7)):
        if x in code:
            continue
        keys = set(signatures(x))
        mask = 0
        for key in keys:
            mask |= owners.get(key, 0)
        counts[mask.bit_count()] += 1
        if mask.bit_count() <= radius:
            candidates.append((mask.bit_count(), x, mask, keys))
    require(sum(counts.values()) == 16011 and min(counts) == 2, "outside words")
    candidates.sort()
    incident = [[] for _ in code]
    for i, (_, x, mask, keys) in enumerate(candidates):
        for j in bits(mask):
            incident[j].append(i)
    nodes = 0

    def visit(selected, used, once):
        nonlocal nodes
        nodes += 1
        if len(selected) >= used.bit_count():
            raise ValueError("Nonshrinking exchange")
        # A minimal exchange must hit every displaced word at least
        # twice. If there is no singleton, use connectedness instead.
        if once:
            pivot = min(bits(once), key=lambda j: len(incident[j]))
            rows = [incident[pivot]]
        else:
            rows = [incident[j] for j in bits(used)]
        for row in rows:
            for i in row:
                if i <= selected[0]:
                    continue
                _, _, mask, keys = candidates[i]
                more = used | mask
                if more.bit_count() > radius:
                    continue
                if any(not keys.isdisjoint(candidates[j][3]) for j in selected):
                    continue
                visit(selected + (i,), more, (once & ~mask) | (mask & ~used))

    for i, (_, _, mask, _) in enumerate(candidates):
        visit((i,), mask, mask)
    print("Exchange radius", radius, "candidates", len(candidates), "nodes", nodes, file=sys.stderr)


def verify_third(a, b, radius):
    code = set().union(*(orbit(x) for x in REPS_C))
    require(len(code) == 373 and len(REPS_C) == 67, "third code size")
    require(all(len(w) == 7 and set(w) <= set("0123") for w in code), "third alphabet")
    hist = Counter(levenshtein(x, y) for x, y in combinations(code, 2))
    require(hist == {3:8037, 4:18657, 5:25740, 6:14778, 7:2166}, "third distances")
    images = set()
    for p in permutations("0123"):
        for rev in (False, True):
            image = {action(x, ("".join(p), rev)) for x in code}
            images.add(frozenset(image))
            require(max(len(image&a), len(image&b)) <= 28, "third equivalence")
    require(len(images) == 8, "third orbit size")
    print("Third distance distribution", sorted(hist.items()), file=sys.stderr)
    check_exchanges(code, radius)
    return code


def enclosure():
    size = len(WORDS)
    if size != 373 or len(set(WORDS)) != size:
        raise ValueError("Wrong size or repeated word")
    if any(len(w) != N or any(c not in "ACGT" for c in w) for w in WORDS):
        raise ValueError("Malformed word")
    counts = [0] * (N + 1)
    for x, y in combinations(WORDS, 2):
        k = levenshtein(x, y)
        if k < D:
            raise ValueError(f"Too close: {x} and {y} at distance {k}")
        counts[k] += 1
    if sum(counts) != size * (size - 1) // 2 or counts[D] == 0:
        raise ValueError("Unexpected distance distribution")
    print("n", N, "d", D, "size", size, "counts", counts, file=sys.stderr)
    table = str.maketrans("ACGT", "0123")
    core, *_ = verify_family({word.translate(table) for word in WORDS})
    _, second_core, *_ = verify_second(core)
    a, b, n, k = check_extended(core, second_core)
    c = verify_third(a, b, 7)
    fourth, m, j = verify_fourth(a, b, c)
    fifth, z, t = verify_fifth(a, b, c, fourth)
    _, _, h, v = verify_last(a, b, c, fourth, fifth)
    print(8*(n+m+z+h+1), 'labeled codes in', k+j+t+v+1, 'classes', file=sys.stderr)
    print(" ".join(WORDS), file=sys.stderr)
    return size, size


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))
