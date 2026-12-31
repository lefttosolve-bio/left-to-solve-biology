"""Ordinary constant-GC (10,4,5). Exact lower and upper certificates."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, perm

N, D, W = 10, 4, 5
LOWER, UPPER = 2592, 5521
LETTERS = "ATCG"
T = (0, 165, 363, 462, 594, 759, 825, 924)
translations = tuple(t << N for t in T)
canonical = [all(t <= (t ^ v) for v in T) for t in range(1024)]
SEEDS = [
    "CACCCCAAAA",
    "ACCACACACA",
    "CCAAACCACA",
    "AACCCAACAC",
    "CAACACACAC",
    "ACAAAACCCC",
    "CGCCAAACAA",
    "AGACCCACAA",
    "ATCAACCCCA",
    "CGACCAAAAC",
    "AGCAACAACC",
    "CTCAAACACC",
    "ATAACCCACC",
    "GTCACCACAA",
    "TGACAACACC",
    "AGGACCCAAA",
    "CTTCAAACCC",
    "TCAGCCAACA",
    "GACTAACCAC",
    "GGATACCCAA",
    "GTCGACAACA",
    "TGATCACCAC",
    "TTCGCAAACC",
    "AATGCCCACA",
    "CCGTAAACAC",
    "TCGGACCAAA",
    "GCTGAACCAA",
    "GAGTACACCA",
    "TCTGCACAAC",
    "TAGTCCAACC",
    "GATTCAACCC",
    "GCTCTCACAA",
    "GATAGACCCA",
    "TAGATCCCCA",
    "GCTCGAAAAC",
    "TCGCTCAAAC",
    "TAGAGACACC",
    "GATATCCACC",
    "CGGATCACAA",
    "CTTCTCCACA",
    "ATGCTACCCA",
    "CGTAGCAAAC",
    "AGGAGAACAC",
    "ATTCGACACC",
    "GTGCGCAAAA",
    "GGGATACACA",
    "TGTAGCCACA",
    "GTGCTAACAC",
    "TTTCGCACAC",
    "TGTATACCCC",
    "CAAGGCCAAA",
    "AACGGACCAA",
    "CACTGACACA",
    "AAATGCCCCA",
    "CCCGTAAAAC",
    "ACAGTCACAC",
    "CCATTCAACC",
    "ACCTTAACCC",
    "AGCTTCCACA",
    "CTCTTCACCA",
    "CGATTACCCA",
    "ATCGGCAAAC",
    "AGAGGACAAC",
    "CTAGGAACAC",
    "GGCTTCAAAC",
    "ACGTTCCCAA",
    "CAGGTAACCA",
    "ACTTGCCAAC",
    "CATGGAAACC",
    "GCGTGAAACA",
    "TCTTGCACCA",
    "GAGGTACAAC",
    "TATGTCCCAC",
    "AGTGGAACCA",
    "CTGTTCCAAC",
    "GGTGTCCAAA",
    "TGGGTACCAA",
    "GTTTGCAACC",
    "TTGTGAACCC",
    "TCACCGCAAA",
    "TCCCATCCAA",
    "TACACGACCA",
    "GCACATCAAC",
    "GAAACGAACC",
    "GACAATACCC",
    "CGAACTCCAA",
    "CTACCGAACA",
    "ATCCCTACCA",
    "CGAAAGCAAC",
    "AGCAATCCAC",
    "GTCCAGCAAA",
    "GGCACTAACA",
    "GGAAAGACCA",
    "TGCCAGAAAC",
    "TTCCCTCAAC",
    "TTACAGCCAC",
    "TGAACTACCC",
    "GTTCATCCCA",
    "ACCTCGACAA",
    "CAAGATCACC",
    "GACGAGACAA",
    "GCCTATCACA",
    "TCATAGCCCA",
    "GACGCTAAAC",
    "TAAGCGACAC",
    "TCATCTCACC",
    "AGAGATCCCA",
    "CTCTCGAAAC",
    "GGAGCGAAAA",
    "TGCGCTACAA",
    "GTATAGCACC",
    "TTCTATCCCC",
    "TAGTCGCCAA",
    "GCTGATAACC",
    "CTTGCGCAAA",
    "ATGGCTCCAA",
    "AGGTCGAACA",
    "CTGTCTCACA",
    "CGTTCTACCA",
    "ATTTCGCCCA",
    "CGGGATAAAC",
    "ATGGAGCAAC",
    "AGTGAGACAC",
    "CTTGATCCAC",
    "CGTTAGAACC",
    "AGGTATACCC",
    "AAGCGGCAAA",
    "CAGCTTCCAA",
    "CCGATGAACA",
    "CATCTGCAAC",
    "AATCGTCCAC",
    "ACTAGGAACC",
    "CCTATTACCC",
    "GCGAGTCAAA",
    "TCTAGGCCAA",
    "GAGCTTAACC",
    "TATCTGACCC",
    "CGTCGTCAAA",
    "AGTCTGCCAA",
    "CTTAGGACCA",
    "AGGCTTCAAC",
    "CTGAGTAACC",
    "ATGATGACCC",
    "GTGATGCCAA",
    "GGTCTGAACA",
    "TGGCTTACCA",
    "GTTAGGCAAC",
    "TTGAGTCCAC",
    "TGTCGTAACC",
    "TCCGGGAAAA",
    "GCAGGTACAA",
    "TACTTGCACC",
    "GAATTTCCCC",
    "CTATGGCCAA",
    "GTAGGTCACA",
    "TGAGTGAACC",
    "TCTGTGCACA",
    "GAGTGTACAC",
    "GGTTGGACAA",
    "TTGGTTCACC",
    "AACCACGCAA",
    "CCCAAATCCA",
    "ACAACCTCCA",
    "CAAACAGCCA",
    "CACCAAGAAC",
    "AAACCCGAAC",
    "CCAACATACC",
    "GCAACCGAAA",
    "TCCACAGCAA",
    "GAACACTACC",
    "TACCAATCCC",
    "AGCCCAGAAA",
    "CGACACGAAA",
    "CTCACCTACA",
    "AGACAAGCAC",
    "ATCACATCCC",
    "CTAAACTCCC",
    "GGCCAATACA",
    "GTACCATCCA",
    "TGACACTCCA",
    "GTCACAGAAC",
    "TTAACCGCAC",
    "ACGCACTACA",
    "TCCGAAGACA",
    "GAATCCTCAC",
    "GGCTCATCAA",
    "TTAGACGACC",
    "CTGTCAGCAA",
    "GTGGACTCAA",
    "TGGTACGACA",
    "GGTTAAGCCA",
    "TTGGCCTAAC",
    "GTTGCATCAC",
    "TGTTCAGACC",
    "TACCTCGACA",
    "TCCAGCTAAC",
    "GCAAGATCAC",
    "CATAGAGCAC",
    "GCGCTAGAAA",
    "TCTCGCGAAA",
    "GAGAGCTACA",
    "TCTCTAGCAC",
    "GAGATATCCC",
    "TATAGCTCCC",
    "CTGCGATACA",
    "ATTCGCTCCA",
    "CGGATAGAAC",
    "AGTATCGCAC",
    "GTTCGAGCAA",
    "TTGCTCGCAA",
    "TGGAGATCCA",
    "GGTATCTCCA",
    "TTGCGAGAAC",
    "GGTAGATACC",
    "TGGATCTACC",
    "ACCGTCGAAA",
    "CACGTCTCAA",
    "CCAGTAGCAA",
    "AACTGCTACC",
    "ACATGAGACC",
    "CAATGATCCC",
    "GACTGCGAAA",
    "TCAGTATCCC",
    "CTCGGAGAAA",
    "ATAGGCGCAA",
    "CTATGCGACA",
    "ATCTGAGCCA",
    "CGAGTCTAAC",
    "AGCGTATCAC",
    "CGCTTATACC",
    "AGATTCTCCC",
    "CCGTGCTAAA",
    "AATGTAGCCC",
    "GCTTTCGACA",
    "TCGTTAGCCA",
    "GATGGCTAAC",
    "TAGGGATCAC",
    "CGTGTAGACA",
    "ATGTGCTCAC",
    "GGGGGATAAA",
    "TGTGGCTCAA",
    "GTGTTAGACC",
    "TTTTTCGCCC",
    "ACACCTGACA",
    "CACAAGTCAC",
    "GCCCCTTAAA",
    "GCACAGTCAA",
    "GAACCTGCAA",
    "GACAAGGACA",
    "TCACCTTCAC",
    "TACACTGACC",
    "TAAAAGGCCC",
    "CTCCATGACA",
    "ATACAGGCCA",
    "CGCACTTAAC",
    "AGAACGTCAC",
    "ATCCAGTACC",
    "TTCCCGTCAA",
    "TGAACGGACA",
    "TGCAATGCCA",
    "GTACCGTAAC",
    "GTCCATTCAC",
    "GGAAATGACC",
    "TAGCCGTACA",
    "TCGAAGGAAC",
    "GCTAATGCAC",
    "CCCTAGGAAA",
    "CAAGAGTCCA",
    "ACCTCTGAAC",
    "AAAGCTTCCC",
    "GCATCGTACA",
    "TCCTCTTCCA",
    "GAAGAGGAAC",
    "TACGATGCAC",
    "CGAGCTTACA",
    "ATCTAGGCAC",
    "GGCGATGAAA",
    "TGAGAGGCAA",
    "GTCTAGTCCA",
    "TTAGCTGCCA",
    "TGAGCTGAAC",
    "TGCGATTACC",
    "GTCTCTTACC",
    "TTATCGTCCC",
    "ACGGCGTAAA",
    "CAGGCTGAAA",
    "CCTGCTTCAA",
    "AATGCGGCAA",
    "CATTCGGACA",
    "AAGTCTGCCA",
    "CCTGAGTAAC",
    "ACGGATTCAC",
    "CCGTATTACC",
    "AAGTAGGACC",
    "ACTTAGTCCC",
    "CATTATGCCC",
    "TGGTAGTCAC",
    "CCACTTTCCA",
    "AACAGGGAAC",
    "CATCGGTCAA",
    "CCTAGTGACA",
    "ACTATGGCCA",
    "CAGCGTTAAC",
    "AAGCTGTCAC",
    "ACGATTGACC",
    "CGGCTGTAAA",
    "AGGCGTTCAA",
    "ATGAGGGACA",
    "CTGATTGCCA",
    "AGTCGGTAAC",
    "CGTCTTTCAC",
    "ATTAGTGCCC",
    "AACGGTGACA",
    "CCATTGTCAC",
    "TGCTGGTACA",
    "GGATGTTCCA",
    "TTCGTGGAAC",
    "GTAGTTGCAC",
    "TCGGGTTACA",
    "GATTTGGCAC",
    "GGGTTTGCAA",
    "TTGGTGTCCA",
    "GGTTGTGAAC",
    "TTTGGGTACC",
]


def encode(s):
    assert len(s) == N and set(s) <= set("ACGT")
    assert s.count("G") + s.count("C") == W
    g = sum((c in "GC") << i for i, c in enumerate(s))
    t = sum((c in "TG") << i for i, c in enumerate(s))
    return g | (t << N)


def witness():
    assert (N, D, W) == (10, 4, 5)
    assert len(T) == len(set(T)) == 8 and {a ^ b for a in T for b in T} == set(T)
    assert len(SEEDS) == 324 and sum(canonical) == 128
    words = []
    code = set()
    for s in SEEDS:
        p = encode(s)
        assert canonical[p >> N]
        for v in T:
            x = "".join(
                LETTERS[LETTERS.index(c) ^ ((v >> i) & 1)] for i, c in enumerate(s)
            )
            q = encode(x)
            assert q == (p ^ (v << N))
            words.append(x)
            code.add(q)
    assert len(words) == len(set(words)) == len(code) == LOWER
    hist = [0] * (N + 1)
    for x, y in combinations(code, 2):
        h = dist(x, y)
        assert D <= h <= N
        hist[h] += 1
    assert sum(hist) == comb(LOWER, 2)
    assert hist[D:] == [91872, 180928, 486528, 820224, 953360, 615744, 209280]
    return sorted(words), code, hist


def dist(x, y):
    v = x ^ y
    return ((v | (v >> 10)) & 1023).bit_count()


def outside(code, limit):
    # A conflict has either no class changes, or one GC/AT swap.
    shifts = {0: [t << 10 for t in range(1, 1024) if t.bit_count() < 4]}
    for a, b in combinations(range(10), 2):
        u = (1 << a) | (1 << b)
        shifts[u] = [u | (t << 10) for t in range(1024) if (u | t).bit_count() < 4]
    assert len(shifts[0]) == 175 and all(len(shifts[u]) == 36 for u in shifts if u)
    # Store only the short lists. Low translations preserve the code.
    hits = Counter()
    neighbors = defaultdict(list)
    for x in code:
        for u, diffs in shifts.items():
            if ((x ^ u) & 1023).bit_count() != 5:
                continue
            for v in diffs:
                y = x ^ v
                if not canonical[y >> 10]:
                    continue
                hits[y] += 1
                if hits[y] <= limit:
                    neighbors[y].append(x)
    assert len(hits) * 8 + len(code) == comb(10, 5) * 1024
    assert not hits.keys() & code
    hist = Counter(hits.values())
    return {
        y: frozenset(row) for y, row in neighbors.items() if hits[y] <= limit
    }, dict(sorted((d, n * 8) for d, n in hist.items()))


def peel(reps, limit):
    active = {}
    for y, row in reps.items():
        for v in translations:
            active[y ^ v] = frozenset(x ^ v for x in row)
    inv = defaultdict(list)
    for y, row in active.items():
        for x in row:
            inv[x].append(y)

    # A minimal improving replacement with y among its additions
    # needs at least |N(y)| compatible others sharing a deletion.
    def enough(need, pool, budget):
        if need == 0:
            return True
        while len(pool) >= need:
            y, cost = pool.pop()
            left = budget - len(cost)
            follow = [
                (z, other - cost)
                for z, other in pool
                if dist(y, z) >= 4 and len(other - cost) <= left
            ]
            if enough(need - 1, follow, left):
                return True
        return False

    def possible(y, row):
        budget = limit - len(row)
        options = {}
        for x in row:
            shared = False
            for z in inv[x]:
                if z in active and dist(y, z) >= 4:
                    cost = active[z] - row
                    if len(cost) <= budget:
                        options[z] = cost
                        shared = True
            if not shared:
                return False
        return enough(len(row), list(options.items()), budget)

    # Finish the surviving cases on individual words. If no deletion
    # is unique so far, use connectedness of a minimal improvement.
    def expand(chosen, touched, singles):
        if len(chosen) > len(touched):
            return chosen
        # One shared deletion still needed at each singleton.
        options = None
        if singles:
            for x in singles:
                new = [
                    z
                    for z in inv[x]
                    if z in active
                    and len(touched | active[z]) <= limit
                    and all(dist(y, z) >= 4 for y in chosen)
                ]
                if not new:
                    return None
                if options is None or len(new) < len(options):
                    options = new
        else:
            options = {
                z
                for x in touched
                for z in inv[x]
                if z in active
                and len(touched | active[z]) <= limit
                and all(dist(y, z) >= 4 for y in chosen)
            }
        for z in options:
            found = expand(
                chosen + [z],
                touched | active[z],
                (singles - active[z]) | (active[z] - touched),
            )
            if found:
                return found
        return None

    rounds = [len(active)]
    while active:
        remove = [y for y in reps if y in active and not possible(y, active[y])]
        if not remove:
            for y in reps:
                if y in active:
                    found = expand([y], active[y], active[y])
                    if found:
                        raise AssertionError(found)
            return rounds
        for y in remove:
            for v in translations:
                del active[y ^ v]
        rounds.append(len(active))
    return rounds


# Keys of length three index Gram matrices. Keys of length four
# count agreement on partial patterns, with the last two slots
# specifying class membership only.
WEIGHTS = {
    (0, 1, 0): 71666400,
    (1, 0, 0): 71666400,
    (0, 1, 1): 20444736,
    (1, 0, 1): 20444736,
    (0, 1, 2): 3951558,
    (1, 0, 2): 3951558,
    (0, 1, 3): 790192,
    (1, 0, 3): 790192,
    (0, 1, 4): 245791,
    (1, 0, 4): 245791,
    (0, 2, 0): 164605500,
    (2, 0, 0): 164605500,
    (0, 2, 1): 46707948,
    (2, 0, 1): 46707948,
    (0, 2, 2): 8616780,
    (2, 0, 2): 8616780,
    (0, 2, 3): 1512168,
    (2, 0, 3): 1512168,
    (0, 3, 0): 338320800,
    (3, 0, 0): 338320800,
    (0, 3, 1): 103400064,
    (3, 0, 1): 103400064,
    (0, 3, 2): 18819864,
    (3, 0, 2): 18819864,
    (0, 4, 0): 433188000,
    (4, 0, 0): 433188000,
    (1, 1, 0): 126743616,
    (1, 1, 1): 35487396,
    (1, 1, 2): 6512760,
    (1, 1, 3): 1170414,
    (1, 1, 4): 307944,
    (1, 2, 0): 185055840,
    (2, 1, 0): 185055840,
    (1, 2, 1): 50905584,
    (2, 1, 1): 50905584,
    (1, 2, 2): 8234856,
    (2, 1, 2): 8234856,
    (1, 2, 3): 648900,
    (2, 1, 3): 648900,
    (1, 3, 0): 236595744,
    (3, 1, 0): 236595744,
    (1, 3, 1): 61608960,
    (3, 1, 1): 61608960,
    (1, 3, 2): 2460024,
    (3, 1, 2): 2460024,
    (1, 3, 4, 0): 591736320,
    (3, 1, 0, 4): 591736320,
    (1, 4, 0): 192144960,
    (4, 1, 0): 192144960,
    (2, 2, 0): 189405216,
    (2, 2, 1): 52612560,
    (2, 2, 2): 7891884,
    (2, 3, 0): 125096832,
    (3, 2, 0): 125096832,
    (2, 3, 0, 1): 940101120,
    (3, 2, 1, 0): 940101120,
    (2, 3, 1): 31274208,
    (3, 2, 1): 31274208,
    (2, 4, 1): 55293840,
    (4, 2, 1): 55293840,
    (3, 3, 1): 30844800,
    (3, 3, 2): 30844800,
    (3, 4, 1): 302732640,
    (4, 3, 1): 302732640,
    (3, 5, 0): 623246400,
    (5, 3, 0): 623246400,
    (4, 4, 1): 543775680,
}


def sign_sum(u, a, j):
    return sum((-1) ** i * comb(j, i) * comb(u - j, a - i) for i in range(a + 1))


def entry(key, r, j, t):
    u = W - r
    a, b, ell = key[:3]
    if a > u or b > u:
        return 0
    if len(key) == 4:
        return comb(u - j, a) * comb(u - t, b) * comb(u - a, ell) * comb(u - b, key[3])
    pairs = sum(
        (-1) ** i
        * comb(ell, i)
        * perm(r, i) ** 2
        * perm(u - a, ell - i)
        * perm(u - b, ell - i)
        for i in range(ell + 1)
    )
    return sign_sum(u, a, j) * sign_sum(u, b, t) * pairs


def upper():
    m = UPPER + 1
    floor = 0
    bins = []
    assert len(WEIGHTS) == 67
    for key, c in WEIGHTS.items():
        assert type(c) is int and c > 0
        assert all(type(x) is int and 0 <= x <= W for x in key)
        assert len(key) in (3, 4) and sum(key)
        if len(key) == 3:
            a, b, ell = key
            assert max(a, b) + ell <= W
            continue
        a, b, p, q = key
        assert a + p <= W and b + q <= W
        count = (
            comb(N, a)
            * comb(N - a, b)
            * comb(N - a - b, p)
            * comb(N - a - b - p, q)
            * 2 ** (a + b)
        )
        hits = comb(W, a) * comb(W, b) * comb(W - a, p) * comb(W - b, q)
        assert hits == entry(key, 0, 0, 0)
        k, s = divmod(m * hits, count)
        minimum = (count - s) * k * k + s * (k + 1) ** 2
        bins.append([list(key), count, hits, k, s, minimum])
        floor += c * minimum

    def score(r, j, t):
        return sum(c * entry(key, r, j, t) for key, c in WEIGHTS.items())

    diag = score(0, 0, 0)
    scores = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(W - r + 1):
                if 2 * r + j + t >= D:
                    scores.append(score(r, j, t))
    cap = m * diag + m * (m - 1) * max(scores)
    assert len(bins) == 4 and floor > cap
    assert len(scores) == 78 and max(scores) == 0
    assert diag == 1147571712000 and floor - cap == 94735872000
    return {
        "excluded": m,
        "types": len(scores),
        "diagonal": diag,
        "max_off": max(scores),
        "patterns": bins,
        "floor": floor,
        "ceiling": cap,
        "gap": floor - cap,
    }


def main():
    words, code, hist = witness()
    limit = 8
    reps, counts = outside(code, limit)
    rounds = peel(reps, limit)
    assert rounds == [40384, 1136, 880, 816]
    assert sum(counts.values()) == 252 * 1024 - LOWER
    result = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC",
        "variant": "ordinary-gc",
        "n": N,
        "d": D,
        "w": W,
        "size": len(words),
        "words": words,
        "unordered_distances": hist,
        "outside_degrees": counts,
        "exchange_limit": limit,
        "peeling": rounds,
        "dual": upper(),
    }
    line = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(UPPER)]})
    assert line.isascii() and len(line) + len(claim) + 2 < 950000
    print(line)
    print(claim)


if __name__ == "__main__":
    main()
