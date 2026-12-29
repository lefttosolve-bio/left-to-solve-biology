"""An explicit quaternary length-7 code with minimum edit distance 3.

The interval encloses the cardinality of this construction. It proves
E_4(7,3) >= 376. No optimality claim is made. Python standard library only.
"""
import json
import sys
from itertools import combinations, permutations, product
from functools import lru_cache

N = 7
D = 3
WORDS = """
AAAACTA AAATATT AAACACC AAACGAT AAAGAGG AAAGTAC AAATCAG AACAGCG AACCATA AACCCGT
AACGTTT AACTGAC AAGATGT AAGCGCA AAGCTAG AAGGGTC AAGTCCC AATAAGC AATCGGG AATGCAT
AATGTGA AATTTCG ACAAGGC ACACGTG ACAGCTC ACAGGAA ACATACA ACCACCA ACCAGTT ACCATGG
ACCCAAT ACCCTTC ACCGAGC ACGAAAA ACGCACG ACGGCGT ACGGTCA ACGTGGG ACGTTAC ACTATAT
ACTCCGC ACTGATG ACTTCTT AGAATTG AGACAGA AGAGTCT AGATGCG AGATTAA AGCACAC AGCCGCC
AGCGGTG AGCTACT AGGACTT AGGAGGA AGGATCC AGGGAAC AGGGCCG AGGTATG AGTCCAG AGTCTTT
AGTGAGT AGTTCGA AGTTGTC ATAAAAC ATAACCT ATACTGT ATAGATA ATATCGC ATCCTCG ATCGCCC
ATCGGAT ATCTATC ATCTCAA ATGAGAG ATGCAGC ATGCCTA ATGGTGG ATGTTCT ATTACGG ATTAGCC
ATTATTA ATTCACT ATTTAAG ATTTGGT CAAATCC CAACAGT CAACCTC CAAGGGA CAAGTTG CACACGA
CACCCCG CACCTAT CACGGAG CACTACC CACTTGG CAGACTG CAGCGAC CAGGCCT CAGGTGC CAGTCAA
CAGTGTT CATAACG CATATTT CATGAAA CATTCGT CATTGCA CCAAGCG CCACAAA CCACCCT CCACTGC
CCAGACC CCATATG CCATCAC CCCACAG CCCCGGG CCCGCTA CCCGTCG CCCTGAA CCCTTTT CCGAAGT
CCGATTA CCGCATC CCGCCGA CCGGGTG CCGGTAT CCGTGCC CCTAAAC CCTAGGA CCTCGTT CCTCTAG
CCTGCGG CCTTACT CGAAAGC CGACCGG CGACGTA CGAGATT CGAGCCA CGATGGT CGATTTC CGCAGCT
CGCCCTT CGCCTCA CGCGTGT CGCTATA CGCTCGC CGGAACA CGGCAAT CGGCGCG CGGGAGG CGGGCTC
CGGTTAG CGTACAT CGTAGTG CGTCACC CGTGGAC CGTTCCG CTAAGAT CTAATGG CTACGCC CTAGAAG
CTAGCGT CTATCTA CTCAATT CTCATAA CTCCAAC CTCGACA CTCGGGC CTCTCCT CTCTGTG CTGAGTC
CTGCCAG CTGCTTT CTGGGAA CTGTACG CTGTTGA CTTCATG CTTCCCA CTTGGCT CTTGTTC CTTTAGC
CTTTTAT GAAACGG GAAGATC GAAGGCG GAATCCT GAATTTA GACAAGT GACACCC GACCGTC GACCTGA
GACTAAA GAGAGTA GAGCAGG GAGCCTT GAGGCAC GAGGGGT GAGTTAT GATAGCT GATCGAA GATCTCC
GATGTAG GATTCTG GATTGGC GCAACTT GCAATAC GCACGCA GCAGTGG GCATAAT GCATGTC GCCCATG
GCCCCAC GCCGACT GCCGGGA GCCTCCG GCCTTGC GCGAACC GCGCGGC GCGCTCT GCGGAAG GCGTAGA
GCGTTTG GCTATCG GCTCAGT GCTCCTA GCTGCCC GCTGGAT GCTTTAA GGAATGT GGACACT GGACGAG
GGAGAAA GGAGCTG GGAGGGC GGATAGG GGCAAAG GGCATTA GGCCAGC GGCGCAT GGCGTCC GGCTGTT
GGGAGAT GGGCCCC GGGCTAA GGGGTTT GGGTCGT GGGTGCA GGTAATC GGTACCA GGTCTGG GGTGACG
GGTGGTA GGTTCAC GGTTTCT GTAAATG GTAACAA GTACCCG GTACTTC GTAGGTT GTAGTCA GTATACC
GTATGGA GTCAGAC GTCATCT GTCCGGT GTCGAGG GTCTTAG GTGATGC GTGCACA GTGCGTG GTGGCGA
GTGGGCC GTGTCTC GTTAAGA GTTCCAT GTTGAAC GTTGTGT GTTTATT GTTTGCG TAAAAGA TAAAGTT
TAACCCA TAACGGC TAATACG TAATTGT TACATGC TACCGCT TACCTTG TACGCGG TACGTAA TACTCAT
TAGAATC TAGAGGG TAGCAAA TAGGCTA TAGGTCG TATATCA TATCCAC TATGATT TATGGCC TATTGAG
TATTTTC TCAAACT TCACAGG TCACTTA TCAGCCG TCAGGGT TCATCGA TCATTCC TCCAATA TCCCACC
TCCCTGT TCCGGAC TCCTAAG TCCTCTC TCGACGC TCGATAG TCGCCAT TCGGTTC TCGTATT TCTACTG
TCTCGCG TCTGAGA TCTGTCT TCTTGTA TCTTTGG TGAACAG TGAAGCC TGACAAC TGACTCG TGAGTGA
TGATCTT TGCACGT TGCCCAA TGCGATC TGCGGCA TGCTGGG TGCTTAC TGGCCTG TGGCGGT TGGGACT
TGGGGAG TGGTAGC TGGTTTA TGTAAGG TGTAGAA TGTCATA TGTCCCT TGTGCGC TGTGTTG TGTTAAT
TTAACTC TTACATT TTAGAGC TTAGTAT TTATAAA TTATGCT TTATTTG TTCAACG TTCAGGA TTCCCGC
TTCCGAG TTCGCTT TTCTAGT TTCTTCA TTGAAAT TTGACCA TTGCTCC TTGGATG TTGTCGG TTGTGAC
TTTATAC TTTCGTC TTTCTGA TTTGCAA TTTGGGG TTTTCCC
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
0000000 0001011 0001203 0010212 0011123 0012333 0013220 0100221
0101232 0102131 0103010 0110110 0110233 0110322 0111003 0111331
0112021 0121012 0122123 0122210 0123222 0123301 0130303 0131121
0131310 0132032 0133133 1000311 1001023 1001131 1002332 1011112
1011303 1013011 1013322 1020132 1021201 1022113 1022321 1023233
1030012 1030333 1033123 1100212 1101113 1101321 1102011 1103032
1111222 1112312 1120023 1121031 1122232 1123211 1131233 1133013
1200021 1203223 1203331 1210213 1212323 1213121 1221212 1222131
1233112 1302123 1320231 1332331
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
    remove = set("""
0000000 0013220 0021330 0030131 0032110 0112300 0122210 0131310
0212120 0223100 0233320 0311130 0323230 0331200 2120100
""".split())
    add = set("""
0000130 0011030 0013201 0021210 0021302 0030021 0032103
0032320 0102200 0120000 0122310 0203300 0233120 0300001
0313100 0321130 1023100 2031200 2300100 3000020 3012300
""".split())
    require(len(REPS) == 68 and len(seed) == 370 and remove <= seed, "seed")
    require((len(remove), len(add)) == (15, 21) and seed.isdisjoint(add), "exchange sizes")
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
    free = sorted(w for w in map("".join, product("0123", repeat=N))
                  if blocked.isdisjoint(signatures(w)))
    require((len(core), len(free)) == (351, 64), "core")
    edges = [0] * len(free)
    for i, j in combinations(range(len(free)), 2):
        if levenshtein(free[i], free[j]) < D:
            edges[i] |= 1 << j
            edges[j] |= 1 << i
    require(sum(x.bit_count() for x in edges) == 372, "edges")

    def indices(mask):
        while mask:
            yield (mask & -mask).bit_length() - 1
            mask &= mask - 1

    @lru_cache(None)
    def alpha(live):
        if not live:
            return 0
        # The maximum size adds across connected components.
        part = todo = live & -live
        while todo:
            v = (todo & -todo).bit_length() - 1
            fresh = edges[v] & live & ~part
            todo = (todo & (todo - 1)) | fresh
            part |= fresh
        if part != live:
            return alpha(part) + alpha(live ^ part)
        v = max(indices(live), key=lambda i: (edges[i] & live).bit_count())
        rest = live ^ (1 << v)
        return max(alpha(rest), 1 + alpha(rest & ~edges[v]))

    def complete(live, need, chosen):
        if need == 0:
            yield frozenset(core | {free[i] for i in indices(chosen)})
        elif alpha(live) >= need:
            bit = live & -live
            v = bit.bit_length() - 1
            yield from complete(live ^ bit, need, chosen)
            yield from complete(live & ~bit & ~edges[v], need - 1, chosen | bit)

    full = (1 << len(free)) - 1
    require(alpha(full) == 25, "maximum completion size")
    winners = list(complete(full, 25, 0))
    require(len(winners) == len(set(winners)) == 6 and result in winners, "completions")
    require(len(frozenset.intersection(*winners)) == 357, "shared words")
    images = {frozenset(act(w, "".join(p), r) for w in result)
              for p in permutations("0123") for r in (False, True)}
    require(len(images) == 48 and set(winners) <= images, "equivalence")
    print("Fixed core 351, additions 25, completions 6, images 48, classes 1", file=sys.stderr)


def enclosure():
    size = len(WORDS)
    if size != 376 or len(set(WORDS)) != size:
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
    require(counts == [0, 0, 0, 7916, 18800, 26057, 15188, 2539], "distance counts")
    verify_exchange()
    print(" ".join(WORDS), file=sys.stderr)
    return size, size


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))
