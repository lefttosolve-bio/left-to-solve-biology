"""Verify a length-nine quaternary edit code and its local rigidity."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb

N, D = 9, 5
ALPHABET = "ACGT"
WORDS = """
AAAAGTATT AAACCGTCA AAATCTGGG AACATCCCC AACCCAAAT AAGCTTTGC AAGGAGGAA AATAAAGGT
AATGACCTG AATTGGTTC ACAGTAGCG ACCCGGGCC ACCTACAGC ACGACTCCA ACGGGACTT ACTATGAAT
AGAGAATAC AGCACGCAG AGGCCGGTT AGTTGCCGA AGTTTTTAG ATCCGATGG ATCGTTAAA ATGTTCTCT
ATTCCCACC ATTCTAGTA CAAATTTAA CAAGCACTA CACTGCTAT CAGCGTCCG CATCAGAAC CATTTCAGG
CCAAACCCG CCACGAAAA CCCAATGAC CCCCTGCGG CCCGAGTTT CCGCCCTTG CCGGTTGGA CCGTCAAGT
CCTAGGGTA CCTTCTTCC CGAATCGTT CGATGGCCC CGGAAACAA CGGAGCTGC CGTGGAGAG CTACATACT
CTCTCCGCA CTGGGGGCT CTGGTAATC CTTAATTGG GAATTAACC GACCATTAG GACCCCCGA GAGAGGCGT
GATGTATGA GCACCTCTC GCCTCGACG GCCTTTGTT GCTACCGGG GCTTAGCAA GGAAGAAGG GGATCCCAT
GGCAGTTCA GGCCAACCT GGCGGGAAC GGGCTCAAA GGGGACGCC GGGTTACTG GGTGCTTTT GGTTTGGGC
GTAAAGTCC GTAGTCTTG GTCGCAGGC GTGACGATA GTTCGTGAT GTTTAAATT TAAGATCAT TAAGGGTGG
TACAAGAGA TAGCAATTT TAGGCTACC TCAAAAATC TCAACGGCT TCCGGCCAA TCGTGCGTC TCTCTTATG
TGATACTTA TGCCCTGAA TGCTGAGGT TGGATGTCG TGGGCCCGG TGTCATCGC TTAACCAAG TTACTGGAC
TTATTTCCA TTCCTCCTT TTCGAAACG TTGGGTTTA TTGTAGGGG TTTAGACCC TTTGGCAGT TTTTCATAA
""".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def distance(x, y):
    row = list(range(len(y)+1))
    for i, a in enumerate(x, 1):
        new = [i]
        for j, b in enumerate(y, 1):
            new.append(min(row[j]+1, new[-1]+1, row[j-1]+(a != b)))
        row = new
    return row[-1]


def verify_words():
    require(len(WORDS) == len(set(WORDS)) == 104, "cardinality")
    for w in WORDS:
        require(len(w) == N and all(a in ALPHABET for a in w), "invalid word")
    hist = Counter()
    for x, y in combinations(WORDS, 2):
        h = distance(x, y)
        require(h >= D, "distance violation")
        hist[h] += 1
    require(sum(hist.values()) == comb(len(WORDS), 2), "pair count")
    require(hist == {5: 1562, 6: 1870, 7: 1244, 8: 548, 9: 132}, "histogram")
    print(json.dumps(dict(n=N, d=D, words=WORDS, histogram=hist)))


def upper_bound():
    # Published input: S. Houghten, August 2006, improvement 5 at
    # https://www.cosc.brocku.ca/~shoughten/quaternaryedit.html
    # The proof of this smaller-length result is not replayed here.
    length_seven_bound = 24
    require(N == 9 and D == 5 and len(ALPHABET) == 4, "bound parameters")
    # Within each common prefix class the suffixes must have distance >= D.
    return len(ALPHABET)**(N-7) * length_seven_bound


# The remaining routines check a separate property of this construction.
# Bit i represents the word with base-four index i in lexicographic order.
SIZE = 4**N
ALL = (1 << SIZE) - 1
LIMIT = 6


def masks():
    columns = []
    for j in range(N):
        span = 4**(N-1-j)
        copies = ALL // ((1 << (4*span))-1)
        block = copies * ((1 << span)-1)
        columns.append({x: block << (i*span) for i, x in enumerate(ALPHABET)})
    return columns


def ball(word, columns):
    # row[j][k] contains the words whose j-prefix is at distance <= k
    # from the current prefix of word. A substitution may also copy a match.
    prev = [[ALL if j <= k else 0 for k in range(D)] for j in range(N+1)]
    for i, x in enumerate(word, 1):
        row = [[ALL if i <= k else 0 for k in range(D)]]
        for j, column in enumerate(columns, 1):
            diag, up, left = prev[j-1], prev[j], row[j-1]
            match = column[x]
            cell = [diag[0] & match]
            for k in range(1, D):
                cell.append((diag[k] & match) | diag[k-1] | up[k-1] | left[k-1])
            row.append(cell)
        prev = row
    return prev[N][D-1]


def decode(i):
    return "".join(ALPHABET[(i >> (2*j)) & 3] for j in reversed(range(N)))


def indices(bits):
    for j, byte in enumerate(bits.to_bytes(SIZE//8, "little")):
        while byte:
            bit = byte & -byte
            yield 8*j + bit.bit_length()-1
            byte -= bit


def neighborhoods():
    columns = masks()
    balls = []
    counts = [ALL] + [0]*LIMIT
    for word in WORDS:
        b = ball(word, columns)
        balls.append(b.to_bytes(SIZE//8, "little"))
        # Keep only exact multiplicities 0 through LIMIT.
        for t in range(LIMIT, 0, -1):
            counts[t] = (counts[t] & ~b) | (counts[t-1] & b)
        counts[0] &= ~b
    sizes = [x.bit_count() for x in counts]
    require(sizes == [0, 104, 8, 212, 1460, 5704, 15540], "coverage")
    require({decode(i) for i in indices(counts[1])} == set(WORDS), "singletons")
    groups = defaultdict(list)
    for t in range(2, LIMIT+1):
        for v in indices(counts[t]):
            j, k = divmod(v, 8)
            key = tuple(i for i, b in enumerate(balls) if b[j] & (1 << k))
            require(len(key) == t, "neighborhood size")
            groups[key].append(v)
    return groups, sizes


def connected_unions(groups):
    # Grow unions one intersecting neighborhood at a time. To remain
    # within LIMIT, the overlap of sizes t,r must be at least t+r-LIMIT.
    levels = [set() for _ in range(LIMIT+1)]
    for s in groups:
        levels[len(s)].add(s)
    for t in range(2, LIMIT):
        for r in range(2, LIMIT):
            overlap = max(1, r+t-LIMIT)
            if overlap >= min(t, r):
                # Containment only. The union is already present.
                continue
            index = defaultdict(list)
            for x in groups:
                if len(x) == r:
                    for a in combinations(x, overlap):
                        index[a].append(x)
            for s in levels[t]:
                for a in combinations(s, overlap):
                    for x in index.get(a, ()):
                        u = tuple(sorted(set(s).union(x)))
                        if len(u) > t:
                            levels[len(u)].add(u)
    return levels


def verify_rigidity():
    groups, sizes = neighborhoods()
    levels = connected_unions(groups)
    totals = [len(level) for level in levels[2:]]
    require(totals == [8, 196, 1720, 12204, 101318], "union counts")
    tested = 0
    for t in range(2, LIMIT+1):
        for s in levels[t]:
            outside = [v for r in range(2, t+1) for a in combinations(s, r)
                       for v in groups.get(a, ())]
            if len(outside) < t:
                continue
            tested += 1
            candidates = [decode(v) for v in outside]
            conflicts = {(i, j) for i, j in combinations(range(len(candidates)), 2)
                         if distance(candidates[i], candidates[j]) < D}
            for chosen in combinations(range(len(candidates)), t):
                require(any(pair in conflicts for pair in combinations(chosen, 2)),
                        "found an exchange")
    require(tested == 1776, "exchange count")
    print(json.dumps(dict(coverage=sizes, unions=totals, tested=tested)))


if __name__ == "__main__":
    verify_words()
    verify_rigidity()
    print(json.dumps({"interval": [str(len(WORDS)), str(upper_bound())]}))
