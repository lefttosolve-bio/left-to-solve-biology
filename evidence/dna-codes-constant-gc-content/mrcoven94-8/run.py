"""Exact certificate for the reverse-complement GC cell (18, 8, 9)."""
import json
from collections import Counter
from functools import cache
from math import comb, perm

if not __debug__:
    raise SystemExit(1)

N, D, W = 18, 8, 9
LETTERS = "ATCG"
COMP = str.maketrans(LETTERS, "TAGC")
ROWS = (
    "100000000122002222",
    "010000000032320313",
    "001000000031233023",
    "000100000220222201",
    "000010000213332232",
    "000001000120310321",
    "000000100332302130",
    "000000010333031220",
    "000000001122133001",
)
OFFSET = "000000000011000300"
MUL = ("0000", "0123", "0231", "0312")


def pack(row):
    return sum(int(a) << (2*i) for i, a in enumerate(row))


def rc(s):
    return s.translate(COMP)[::-1]


def walsh(a):
    step = 1
    while step < len(a):
        for start in range(0, len(a), step * 2):
            for i in range(start, start + step):
                x, y = a[i], a[i+step]
                a[i], a[i+step] = x+y, x-y
        step *= 2


def spectrum(parent, chosen, low):
    # Ordered pair counts at each binary message difference.
    size = len(parent)
    f = [int(x in chosen) for x in parent]
    assert sum(f) == len(chosen) == 51480
    walsh(f)
    f = [x*x for x in f]
    walsh(f)
    counts = Counter()
    for mask, total in zip(parent, f, strict=True):
        n, rem = divmod(total, size)
        assert n >= 0 and rem == 0
        if n:
            counts[((mask | (mask >> 1)) & low).bit_count()] += n
    assert counts.pop(0) == len(chosen)
    assert sum(counts.values()) == len(chosen)*(len(chosen)-1)
    assert counts == {8: 33837600, 10: 196990416, 12: 766922496,
                      14: 1085739264, 16: 533069400, 18: 33579744}


def construct():
    assert len(ROWS) == 9 and all(len(row) == N for row in ROWS)
    assert all(row[:9] == "0"*i + "1" + "0"*(8-i) for i, row in enumerate(ROWS))
    parent = [0]
    for row in ROWS:
        multiples = [pack(m[int(a)] for a in row) for m in MUL]
        parent = [x ^ y for y in multiples for x in parent]
    space = set(parent)
    assert len(space) == len(parent) == 4**9

    # Reverse the outer 16 positions and leave the two central ones fixed.
    def flip(row):
        return row[:9:-1] + row[8:10] + row[7::-1]

    assert all(pack(flip(row)) in space for row in ROWS)
    shift = pack("112111003300111211")
    assert shift in space
    assert shift ^ pack(OFFSET) ^ pack(flip(OFFSET)) == pack("111111113311111111")
    low = pack("1"*N)
    high = low << 1
    assert min(((x | (x >> 1)) & low).bit_count() for x in parent[1:]) == D
    patterns = Counter(x & high for x in parent)
    assert len(patterns) == 1 << 17
    assert all(p.bit_count() % 2 == 0 and n == 2 for p, n in patterns.items())
    offset = pack(OFFSET)
    # Switch the order of the two middle digits and XOR each with 2
    # in the GC,AT half. This maps that half onto the mates of the AT,GC half.
    chosen = set()
    result = []
    switched = set()
    for v in parent:
        x = v ^ offset
        if (x & high).bit_count() != W:
            continue
        digits = [(x >> (2*i)) & 3 for i in range(N)]
        a, b = digits[8:10]
        if (a ^ b) < 2:
            continue
        chosen.add(v)
        if a < 2:
            result.append("".join(LETTERS[d] for d in digits))
        else:
            digits[8:10] = [b ^ 2, a ^ 2]
            switched.add("".join(LETTERS[d] for d in digits))
    assert switched == set(map(rc, result))
    spectrum(parent, chosen, low)
    return result


def verify(code):
    m = len(code)
    assert m == 2*comb(16, 8) == 25740 > 2*10908
    mates = [rc(x) for x in code]
    assert all(rc(y) == x for x, y in zip(code, mates, strict=True))
    words = code + mates
    assert len(set(words)) == len(words) == 2*m
    for i, x in enumerate(words):
        assert len(x) == N and set(x) <= set(LETTERS)
        assert sum(a in "GC" for a in x) == W
        assert (x[8] in "GC") == (i >= m) == (x[9] in "AT")
    self_dist = Counter(sum(a != b for a, b in zip(x, y, strict=True))
                        for x, y in zip(code, mates, strict=True))
    assert min(self_dist) >= D
    assert self_dist == {8: 640, 10: 2060, 12: 4352, 14: 7872, 16: 7808, 18: 3008}

    # Bit j tracks the distance to earlier word j. Latch the first carry
    # into bit 3 of each counter, so distances of 16 or more also pass.
    assert D == 8

    same = [dict.fromkeys(LETTERS, 0) for _ in range(N)]
    prefix = pairs = 0
    for x in words:
        bit = prefix + 1
        one = two = four = far = 0
        for col, a in zip(same, x, strict=True):
            diff = prefix ^ col[a]
            col[a] |= bit
            c2 = one & diff
            one ^= diff
            c4 = two & c2
            two ^= c2
            far |= four & c4
            four ^= c4
        assert far == prefix
        pairs += far.bit_count()
        prefix |= bit
    assert pairs == comb(2*m, 2) == 1325069460


# Integer dual weights indexed by (a, b), then by ell starting at zero.
DUAL = {
    (0, 0): [0, 0, 602059815, 2729723141, 5690334306, 6398855296, 3630949793, 646772577, 0, 131429977],
    (1, 0): [302558247, 4938079699, 26144593047, 69170524324, 104918482229, 96619978914, 60376558866, 38313245128, 26176926153],
    (1, 1): [4300453678, 37809713979, 132446174375, 237701666526, 225386847274, 94309579625, 0, 0, 7687484802],
    (2, 0): [2030511388, 22098470580, 86938836875, 167055573947, 163357763002, 66228007285, 0, 10432785177],
    (2, 1): [42796171944, 293648207191, 776444513338, 965276652612, 502887620863, 12369990940, 0, 93556252806],
    (2, 2): [87176421871, 454291794589, 834744768326, 571379264259, 34163707592, 0, 86826746130, 17240585071],
    (3, 0): [5756940981, 50686714183, 159347781451, 234695178419, 167875597146, 66353737543, 58263148129],
    (3, 1): [96977131162, 515609513016, 952378266523, 630646129573, 0, 0, 133227398688],
    (3, 2): [336402879347, 1271760273669, 1316295862384, 0, 0, 652868912666],
    (3, 3): [239730483502, 552819202750, 57089737409, 0, 1215525765885, 959526784047],
    (4, 0): [6187228321, 46248539168, 102064246550, 74296110399],
    (4, 1): [125216423999, 483467182132, 495461581534],
    (4, 2): [314842981962, 698345243924, 0, 0, 1287825345890],
    (4, 3): [346666276166, 464050494178, 0, 1387241445312, 2200989574913],
    (5, 0): [5415330467, 37198892828, 66017346486, 47159628526],
    (5, 1): [83734516603, 185292499086, 0, 53675651507],
    (5, 2): [149338106141, 146275600379, 0, 798380317666],
    (5, 3): [0, 0, 0, 99133284813],
    (5, 4): [0, 1266142526057, 896837334947, 0, 2374058099385],
    (5, 5): [26284737094, 951215487235, 0, 0, 924930750141],
    (6, 0): [0, 1544956681],
    (6, 1): [28621508135],
    (6, 2): [0, 0, 237919883550],
    (6, 3): [0, 485978452944],
    (6, 4): [46166630149, 1313877572560, 0, 1057677078034],
    (6, 5): [0, 1735508556306],
    (6, 6): [0, 1360093991964, 794808911170],
    (7, 0): [577512570, 0, 46968253875],
    (7, 1): [12860445841],
    (7, 2): [37336629896],
    (7, 3): [69239293502],
    (7, 5): [0, 1111873103075],
    (7, 6): [0, 1664494955257],
    (7, 7): [0, 484244270472],
    (8, 1): [2934702860],
    (8, 7): [0, 311891893152],
    (8, 8): [0, 94697762554],
    (9, 0): [2319094678],
    (9, 2): [67530405738],
    (9, 7): [5736735274],
}
CELLS = {(5, 3): 5075624182403, (6, 1): 1572229704507, (7, 0): 82035653015}


@cache
def kraw(n, k, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, k-i) for i in range(k+1))


@cache
def contrasts(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(9-a-r, ell-i)
               * perm(9-b-r, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(index, r, j, t):
    a, b, ell = index
    n = 9-r
    if max(a, b) > n:
        return 0
    if ell == -1:  # exact-letter cells, symmetrized
        return (comb(n-j, a)*comb(n-t, b) + comb(n-j, b)*comb(n-t, a))
    return contrasts(a, b, ell, r) * (
        kraw(n, a, j)*kraw(n, b, t) + kraw(n, b, j)*kraw(n, a, t))


def minimum_collisions(a, b, m):
    cells = comb(N, a) * comb(N-a, b) * 2**(a+b)
    hits = m * comb(9, a) * comb(9, b)
    q, rem = divmod(hits, cells)
    return (cells-rem)*q*q + rem*(q+1)**2


def upper_bound():
    # Exclude m words of GC weight 9 and distance at least 8.
    m = 446840
    raw = {(a, b, ell): v for (a, b), row in DUAL.items()
           for ell, v in enumerate(row) if v}
    raw.update({(a, b, -1): v for (a, b), v in CELLS.items()})
    coeff = {}
    for idx, v in raw.items():
        a, b, ell = idx
        assert 0 <= b <= a <= 9 and -1 <= ell <= 9-a and v > 0
        diagonal = kernel(idx, 0, 0, 0)
        assert diagonal > 0
        coeff[idx], rem = divmod(v * 263363788800, diagonal)
        assert rem == 0

    def score(r, j, t):
        return sum(c * kernel(idx, r, j, t) for idx, c in coeff.items())

    # r type changes each way, j GC mismatches, t AT mismatches.
    values = [score(r, j, t) for r in range(10)
              for j in range(10-r) for t in range(10-r) if 2*r+j+t >= D]
    cap = m * score(0, 0, 0) + m * (m-1) * max(values)
    floor = sum(2 * coeff[a, b, -1] * minimum_collisions(a, b, m)
                for a, b in CELLS)
    assert len(values) == 315
    assert floor - cap == 19783386660893047957094400
    assert floor > cap
    # A reverse-complement code doubles to an ordinary code.
    assert m % 2 == 0
    return (m >> 1) - 1


if __name__ == "__main__":
    words = construct()
    verify(words)
    upper = upper_bound()
    print(json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "words": words},
                     separators=(",", ":")))
    print(json.dumps({"interval": [str(len(words)), str(upper)]}))
