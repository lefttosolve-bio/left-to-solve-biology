"""An explicit quaternary length-7 code with minimum edit distance 3.

The interval encloses the cardinality of this construction. It proves
E_4(7,3) >= 374. No optimality claim is made. Python standard library only.
"""
import json
import sys
from itertools import combinations, permutations, product
from functools import lru_cache

N = 7
D = 3
WORDS = """
AAAAACC AAACCGC AAAGGTG AAATTCT AACACTC AACCATT AACCCCG AACCGGA AACGTGG AACTGAC
AAGAGCG AAGCACA AAGCTAG AAGGGGT AAGGTTA AAGTCTT AATATGT AATCGCC AATGCAT AATTAGG
AATTCCA AATTTTC ACAACTG ACAATAT ACACGAA ACAGCGT ACAGTTC ACATAAC ACCAAAG ACCATCC
ACCCAGC ACCCTTG ACCGGCT ACCTCGG ACCTTAA ACGAATC ACGCTCT ACGGGAC ACGTAGT ACTAGGG
ACTCCGA ACTCTAC ACTGATT ACTTGTA AGAACAC AGAAGCT AGACAAG AGAGAGA AGATCCG AGATGTC
AGCATTT AGCCTCA AGCGCAG AGCGGTA AGCTACC AGGAAAT AGGACGG AGGCCAA AGGCGTT AGGGATG
AGGGCCT AGGTTGC AGTAACG AGTCATC AGTGCGC AGTTTAG ATAAGAG ATAATGC ATACGGT ATACTCG
ATAGAAT ATATATA ATCAAGT ATCCCAT ATCGACG ATCTGTG ATGACCC ATGCAGG ATGGCGA ATGTGAT
ATGTTCA ATTAAAC ATTAGTT ATTCCTG ATTGGAA ATTGTCC ATTTACT ATTTGGC CAAATTA CAACCAG
CAACGTC CAAGAGT CAATACA CAATGGG CACAAGA CACAGCC CACCTGC CACGGTT CACTCCT CACTTTG
CAGCATG CAGGGCA CAGTCAA CAGTTGT CATAGTG CATCTCA CATGATC CATGCCG CATTAAT CATTCGC
CCAAAAA CCAAGGC CCACCTT CCATCGA CCATGCT CCCAGTA CCCATGG CCCCACG CCCCGGT CCCGAAT
CCCGCTG CCCTATC CCGACAC CCGATTT CCGCGCC CCGCTAA CCGGAGG CCGTCCG CCTAAGT CCTACCA
CCTGTTA CCTTGAG CCTTTCC CGAATGT CGACCCA CGAGACG CGAGCTC CGATAGC CGATCAT CGCACGC
CGCAGAT CGCCAAA CGCGTGA CGCTGCG CGCTTAC CGGAACC CGGCCGT CGGCGAG CGGGGGC CGGGTAT
CGGTTTA CGTAATA CGTCAGG CGTCCAC CGTCTTT CGTGGCT CGTTCTG CGTTGGA CTAACGG CTAAGCA
CTACACT CTACTGA CTAGTAC CTATAAG CTATCCC CTATTTT CTCAATG CTCACAA CTCCCTC CTCCTAG
CTCGAGC CTCGTCT CTGAGGT CTGCAAC CTGGTTG CTGTAGA CTGTGTC CTTATCG CTTCGAT CTTGACA
CTTGCTT CTTGGGG CTTTTAA GAAAAAG GAAACCA GAACAGA GAACTTT GAAGGAT GAAGTCG GAATATC
GACATCT GACCAAC GACCGTG GACGCGA GACTACG GACTGGT GAGAATA GAGATGG GAGCCCT GAGCGGC
GAGGCTG GAGTTCC GATCCTC GATCGAA GATGACT GATTTGA GCAAGTT GCAATGA GCACAAT GCACCCC
GCACGGG GCAGAGC GCAGCTA GCATCAG GCCACGT GCCCCAA GCCGTAC GCCTAGA GCCTGCC GCCTTTT
GCGAACT GCGAGAA GCGGCAT GCGGGCG GCGTATG GCGTCGC GCTATTC GCTCATA GCTCTCG GCTGAAG
GCTTCCT GGAATTG GGACGTA GGACTGC GGAGGCC GGATTAA GGCAATC GGCAGGA GGCCCGG GGCCTAT
GGCTCCA GGGACTT GGGATCA GGGCACG GGGGAGT GGGGTTC GGGTAAC GGGTGCT GGTACCC GGTAGAG
GGTCGGT GGTGCAA GGTGTGG GGTTATT GTAACTC GTACATG GTACGAC GTAGGGA GTATAGT GTATGCG
GTCAACA GTCCGCT GTCCTTA GTCGATT GTCGCCC GTCGGAG GTCTTGC GTGAGTG GTGATAC GTGCCAG
GTGCTGT GTGGAAA GTGTCTA GTTAAGG GTTCCCA GTTGGTC GTTGTAT GTTTCAC GTTTTTG TAAAGGA
TAACACG TAAGATA TAAGCCC TAATCGT TAATTAC TACCCTA TACGGCG TACGTAA TACTAGC TAGACGC
TAGCAGT TAGCTTC TAGGAAG TAGGTCT TAGTGTA TATAACA TATACTT TATCCGG TATGGGC TATGTTG
TATTGCT TCAAGCG TCACATC TCACTGT TCAGACT TCAGTAG TCATTTA TCCAATT TCCCCCT TCCCGAG
TCCGGGA TCCTCAC TCCTTCG TCGAAGA TCGCCTG TCGGCCA TCGGTGC TCGTACC TCGTGGG TCGTTAT
TCTACAG TCTATCT TCTCGCA TCTGCTC TCTGGAT TCTTAAA TGAACTA TGAATCC TGACGAT TGAGAAC
TGAGGGG TGAGTTT TGATATG TGATGCA TGCACCG TGCCGGC TGCGACA TGCGCGT TGCTAAT TGGAGTC
TGGCATA TGGCCCC TGGCTGG TGGGGAA TGGTCAG TGTAAGC TGTATAA TGTCACT TGTCGTG TGTTGAC
TGTTTGT TTAACCT TTACCAA TTAGCTG TTAGTCA TTATTGG TTCAGGG TTCATAT TTCCACC TTCGTTC
TTCTCTT TTCTGAA TTGAACG TTGATTA TTGCGGA TTGGCAC TTGGGTT TTTACGA TTTAGCC TTTCAAG
TTTCTGC TTTGAGT TTTTATC TTTTCCG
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


REPS = """
0000000 0001121 0010131 0011033 0011112 0011220 0012322 0013201
0100132 0100303 0101010 0102123 0102331 0103001 0110002 0110311
0111021 0111332 0112213 0113122 0120031 0121313 0122201 0123023
0130222 0131120 0131301 0132033 1001102 1001231 1002023 1003222
1010211 1011321 1012233 1013113 1013332 1021032 1023323 1030232
1032031 1032112 1033121 1100221 1101133 1103213 1110322 1111012
1111223 1112132 1113031 1121211 1123112 1130023 1133311 1200323
1202012 1202131 1203021 1210121 1213212 1221123 1222221 1232213
1311131 1320223 1323231
""".split()


def require(test, name):
    if not test:
        raise ValueError(name)


def act(word, p, reverse):
    w = word.translate(str.maketrans("0123", p))
    return w[::-1] if reverse else w


def orbit(word):
    return {act(word, p, r) for p in ("0123", "0231", "0312") for r in (False, True)}


def signatures(w):
    # Two equal-length strings are within two edits iff they share a
    # deletion or coincide outside at most two positions.
    for i in range(7):
        yield w[:i] + w[i+1:]
        for j in range(i+1, 7):
            yield w[:i] + "." + w[i+1:j] + "." + w[j+1:]


def verify_exchange():
    seed = {w for x in REPS for w in orbit(x)}
    remove = {"0000000", "0022011", "0101010", "1102200"}
    add = {"0000011", "0021010", "0101200", "1100000", "2000002"}
    require(len(REPS) == 67 and len(seed) == 373 and remove <= seed, "seed")
    require(all(len(w) == 7 and set(w) <= set("0123") for w in seed), "digits")
    keys = set()
    for w in seed:
        signs = set(signatures(w))
        require(keys.isdisjoint(signs), "seed distance")
        keys.update(signs)
    result = {w.translate(str.maketrans("ACGT", "0123")) for w in WORDS}
    require(result == (seed - remove) | add, "exchange")

    core = seed - {w for x in remove for w in orbit(x)}
    blocked = {s for w in core for s in signatures(w)}
    free = sorted(w for w in map("".join, product("0123", repeat=7))
                  if blocked.isdisjoint(signatures(w)))
    require((len(core), len(free)) == (363, 25), "core")
    edges = [0]*len(free)
    for i, j in combinations(range(len(free)), 2):
        if levenshtein(free[i], free[j]) < 3:
            edges[i] |= 1 << j
            edges[j] |= 1 << i
    require(sum(x.bit_count() for x in edges) == 84, "edges")

    @lru_cache(None)
    def largest(mask):
        # Split all independent sets by membership of the first vertex.
        if not mask:
            return 0, (0,)
        low = mask & -mask
        rest = mask ^ low
        a, omitted = largest(rest)
        b, parents = largest(rest & ~edges[low.bit_length()-1])
        if a > b+1:
            return a, omitted
        included = tuple(m | low for m in parents)
        return b+1, included + (omitted if a == b+1 else ())

    score, winners = largest((1 << len(free))-1)
    require((score, len(winners), len(set(winners))) == (11, 6, 6), "completions")
    codes = [core | {w for i, w in enumerate(free) if mask >> i & 1} for mask in winners]
    require(result in codes, "completion witness")
    labeled, canonical = set(), set()
    for code in codes:
        images = {tuple(sorted(act(w, "".join(p), r) for w in code))
                  for p in permutations("0123") for r in (False, True)}
        require(len(images) == 24, "orbit size")
        labeled.update(images)
        canonical.add(min(images))
    require((len(labeled), len(canonical)) == (48, 2), "equivalence")
    print("Fixed core 363, additions 11, completions 6, images 48, classes 2", file=sys.stderr)


def enclosure():
    size = len(WORDS)
    if size != 374 or len(set(WORDS)) != size:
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
    verify_exchange()
    print(" ".join(WORDS), file=sys.stderr)
    return size, size


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))
