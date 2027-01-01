"""Two-sided row certificate for the width-27 twisted cylinder.

Mathematical ingredients from biology PRs 1311, 1323 section 5 and 1331.
A frontier word is read from low to high hexadecimal digits, oldest first.
A nonzero digit gives the index (1 to h) of the newest site of its component.
"""
from fractions import Fraction
from functools import cache

import numpy as np


def seg_require(test):
    if not test:
        raise ArithmeticError("invalid two-sided row certificate")


@cache
def seg_partitions(n):
    """Noncrossing partitions of n occupied runs, by newest run in each part."""
    if not n:
        return ((),)
    end = n - 1
    out = [a + (end,) for a in seg_partitions(end)]
    # If the last run has a previous partner j, the runs strictly
    # between j and end form a separate noncrossing subpartition.
    for j in range(end):
        for a in seg_partitions(j + 1):
            prefix = tuple(end if c == j else c for c in a)
            for b in seg_partitions(end - j - 1):
                out.append(prefix + tuple(j + 1 + c for c in b) + (end,))
    return tuple(out)


def seg_catalogue(h):
    labels = []
    for bits in range(1, 1 << h):
        units, tips = [], []
        for k in range(h):
            if (bits >> k) & 1:
                if not k or not ((bits >> (k - 1)) & 1):
                    units.append(0)
                    tips.append(0)
                units[-1] += 1 << (4 * k)
                tips[-1] = k + 1
        for part in seg_partitions(len(tips)):
            labels.append(sum(u * tips[p] for u, p in zip(units, part)))
    labels = np.array(sorted(labels), dtype=np.int64)
    seg_require(np.all(labels[1:] > labels[:-1]))
    return labels


def seg_edges(h):
    """Indices for skipped slots, row restarts, contact scans and tail scans."""
    rows = seg_catalogue(h)
    # Entry after j skipped columns is precisely a completed row
    # ending at site h-j. Extend it to the left by j zeros for the converse.
    cut = [np.searchsorted(rows, 1 << (4 * n)) for n in range(h + 1)]
    entry = [rows[cut[n - 1]:cut[n]] for n in range(h, 0, -1)]
    def seg_lookup(pool, values):
        pos = np.searchsorted(pool, values)
        seg_require(np.array_equal(pool[pos], values))
        return pos

    table = []
    x = entry[0]
    for j in range(h + 1):
        old = x & 15
        recent = (x >> (4 * (h - 1))) if j else np.zeros_like(x)
        # Moving the window one slot reduces every surviving index by one.
        # When occupied, all tags incident to the new site become h.
        border = 4 * (h - j)
        live_old = np.zeros(x.shape, dtype=np.bool_)
        vac = np.zeros_like(x)
        occ = np.full_like(x, h << (4 * (h - 1)))
        for k in range(h):
            t = (x >> (4 * k)) & 15
            live_old |= (t > 0) & (t <= h - j)
            if k:
                u = np.maximum(t - 1, 0)
                hit = (t != 0) & ((t == recent) | ((t == old) & (j < h)))
                vac |= u << (4 * (k - 1))
                occ |= np.where(hit, h, u) << (4 * (k - 1))
        can_erase = old != 1
        allow_vac = can_erase & ((x >> border) != 0)
        allow_occ = can_erase if j == h else np.ones_like(can_erase)
        # Vacancies for skipped positions are restricted to entry words.
        if j < h:
            selected = seg_lookup(x, entry[j])
            length = h - j
            odd = range(1, 1 << length, 2)
            starts = np.fromiter((sum(length << (4 * (length - 1 - b))
                                      for b in range(length) if code & (1 << b))
                                   for code in odd), dtype=np.int64)
            wired = seg_lookup(entry[j], starts)
            if j + 1 < h:
                keep = can_erase[selected]
                skip = np.full_like(selected, -1)
                skip[keep] = seg_lookup(entry[j + 1], vac[selected[keep]])
            else:
                skip = None
        else:
            selected = wired = skip = None
        if j + 1 < h:
            nxt = np.unique(np.concatenate((occ, vac[allow_vac], entry[j + 1])))
        else:
            nxt = rows
        to_vac = np.full_like(x, -1)
        to_occ = np.full_like(x, -1)
        to_vac[allow_vac] = seg_lookup(nxt, vac[allow_vac])
        to_occ[allow_occ] = seg_lookup(nxt, occ[allow_occ])
        close = np.flatnonzero((recent != 0) & ~live_old)
        back = seg_lookup(entry[0], (x[close] >> border) << border)
        table.append((to_vac, to_occ, close, back, selected, wired, skip,
                      np.flatnonzero(recent)))
        x = nxt
    return table


def seg_bound(table, q, p, scale, early):
    """Maximal weighted start sum for one of two final-row payment modes."""
    h = len(table) - 1
    seg_require((q, p, scale) == (25, 98, 10**8) and 2 <= h <= 14)
    # In units of 1/scale, B=floor(2**60/p). Each transfer input
    # is checked <= B, hence the numerator is < 2**60, the result
    # <= 2B, plus restart and final-row price <= 4B. Summing the h
    # possible gap choices is then bounded by 56B < 2**60.
    ceiling = (1 << 60) // p

    def seg_step(idx, next_values):
        seg_require(0 <= int(next_values.min()) and int(next_values.max()) <= ceiling)
        a, b = table[idx][:2]
        v = next_values[b]
        v *= q
        v += p - 1
        v //= p
        v += next_values[a]
        return np.append(v, np.int64(0))

    # Last row has no further restart. It pays at an early stop, or
    # after all contacts (the arbitrary tail), in two distinct passes.
    beyond = 0 if early else (p * scale + p - q - 1) // (p - q)
    final = np.full(len(table[h][0]) + 1, beyond, dtype=np.int64)
    final[-1] = 0
    price = [None] * h
    for j in range(h - 1, -1, -1):
        final = seg_step(j, final)
        if early:
            final[table[j][7]] += scale
        price[j] = final[table[j][4]]
        seg_require(int(price[j].max()) <= ceiling)

    def seg_sweep(tail, restart):
        seg_require(0 <= int(restart.min()) and int(restart.max()) <= ceiling)
        values = tail
        roots = [None] * h
        for j in range(h, -1, -1):
            _, _, close, back, selected, wired, skip, _ = table[j]
            values = seg_step(j, values)
            values[close] += restart[back]
            if j == h:
                new_tail = values
            else:
                fixed = values[selected] + price[j]
                roots[j] = fixed[wired]
                if skip is not None:
                    fixed += options[skip]
                options = np.append(fixed, np.int64(0))
        return new_tail, options, roots

    def seg_jump(new, old):
        diff = new - old
        seg_require(0 <= int(diff.min()) and int(diff.max()) <= (1 << 60) // 10000)
        return new + 881 * diff + (7638 * diff + 9999) // 10000

    # A fixed jump tuned on ratios of successive increments only proposes
    # a candidate. The simultaneous inequalities in the two unknown
    # vectors give the proof, independently of that empirical choice.
    tail = np.zeros(len(table[h][0]) + 1, dtype=np.int64)
    restart = np.zeros(len(table[0][0]) + 1, dtype=np.int64)
    for it in range(180):
        t, r, roots = seg_sweep(tail, restart)
        if np.all(t <= tail) and np.all(r <= restart):
            break
        if it == 110:
            t, r = seg_jump(t, tail), seg_jump(r, restart)
        tail, restart = t, r
    else:
        raise ArithmeticError("two-sided supersolution not found")

    # Exact incoming-contact correction. Bit 0 denotes the rightmost
    # occupied suffix position. The leading one of the augmented padding
    # is at distance bit_length + g - 1. It is wired at zero cost.
    z = Fraction(q, p)
    powers = [z**t / scale for t in range(h + 1)]
    base = Fraction(0)
    corrections = [Fraction(0) for _ in range(h)]
    for j, values in enumerate(roots):
        width = h - j
        for a in range(1, 1 << width, 2):
            term = powers[a.bit_count()]
            v = int(values[a >> 1])
            base += term * v
            for gap in range(1, 1 + width - a.bit_length()):
                add = (1 << width) - (1 << (a.bit_length() + gap - 1))
                augmented = int(values[(a | add) >> 1])
                corrections[gap] += term * max(0, augmented - v)
    extra = max(x * (1 - z) / (1 + z)**(2 * h - 2 - g)
                for g, x in enumerate(corrections))
    amount = base + extra
    return -(-amount.numerator // amount.denominator)


def segment():
    table = seg_edges(14)
    me, ml = (seg_bound(table, 25, 98, 10**8, early) for early in (True, False))
    seg_require(me <= 1958610 and ml <= 360133)
    return me, ml

"""Exact upper bounds for segment windows, width 27."""

# Numerical inputs only, from justinehler PR 1331 (lens triples from 1311).
WIN_K_LAST = (
    84, 81, 77, 80, 80, 76,
    77, 69, 78, 74, 75, 71,
    70, 71, 67, 68, 67, 68,
    67, 68, 59, 64, 63, 64,
    58, 58, 56, 57, 60, 60,
    56, 57, 60, 60, 57, 57,
    57, 53, 53, 49, 50, 53,
    53, 49, 50, 49, 46, 46,
    42, 46, 46, 42, 43, 42,
    42, 39, 39, 38, 39, 35,
    35, 36, 35, 35, 31, 32,
    31, 31, 29, 28, 29, 28,
    28, 25, 25, 24, 25, 22,
    22, 22, 19, 19, 17, 19,
    19, 17, 17, 15, 15, 13,
    13, 12, 12, 12, 11,
)

WIN_LENSES = (
    (1, 0, 34), (0, 1, 54), (0, 2, 29), (1, 1, 31), (1, 2, 25), (0, 3, 23),
    (2, 0, 24), (2, 1, 23), (3, 0, 22), (2, 2, 22), (3, 1, 21), (1, 3, 21),
    (2, 3, 20), (0, 4, 19), (4, 0, 19), (3, 2, 19), (1, 4, 17), (2, 4, 17),
    (3, 3, 18), (3, 4, 16), (4, 1, 18), (4, 2, 17), (5, 0, 17), (4, 3, 15),
    (4, 4, 14), (5, 1, 15), (5, 2, 14), (6, 0, 14), (6, 1, 13), (7, 0, 12),
    (5, 3, 13), (5, 4, 12), (6, 2, 12), (6, 3, 11), (7, 1, 11), (8, 0, 10),
    (6, 4, 10), (7, 2, 10), (7, 3, 9), (8, 1, 9), (9, 0, 8), (7, 4, 8),
    (8, 2, 8), (9, 1, 7), (8, 3, 7), (10, 0, 6), (9, 2, 6), (10, 1, 5),
    (11, 0, 4), (9, 3, 5), (10, 2, 4), (11, 1, 3), (11, 2, 2), (12, 0, 2),
    (12, 1, 1), (13, 0, 0),
)

WIN_P_WEIGHT = (
    1255555, 1255555, 4020829, 1429910, 1608535, 2751085,
    3062038, 360902, 381201, 272224, 285581, 939119,
    371626, 393965, 563689, 617302, 455777, 462720,
    603730, 618549, 210579, 1080186, 462039, 499290,
    245014, 214831, 518767, 515713, 1363256, 1386467,
    1523115, 1608807, 541465, 538541, 615302, 685861,
    2553477, 755762, 797618, 2693514, 2673553, 1199854,
    1161273, 904155, 1079659, 5419932, 2383710, 2316398,
    10260287, 1269987, 1353566, 4391950, 4822271, 1670015,
    1848544, 2109610, 2278692, 4113743, 4062732, 17762562,
    6995957, 7751739, 2891519, 3104695, 3526698, 3955397,
    6380109, 6568612, 27812124, 11549523, 13075425, 4616333,
    4929926, 9921061, 10208751, 5845922, 6411798, 42347137,
    7034668, 7742472, 15114980, 15357220, 60806456, 15764492,
    17518344, 13368015, 14733015, 24405191, 25460523, 39152438,
    42507879, 99921994, 47190645, 48317181, 214109774,
)

def win_f(v):
    return v[0] + 27*v[1]


def win_lenses():
    """Return oriented displacements in table order and interior lattice sets."""
    pairs = []
    inside = {}
    prior = {}
    for a, b, margin in WIN_LENSES:
        assert 0 <= a <= 13 and 0 <= b <= 4 and a+b
        assert (a,b) not in prior
        for y in ([b, -b] if a*b else [b]):
            v = a,y
            pairs.append(v)
            inside[v] = {
                (x,j) for (x,j), cap in prior.items()
                if -6 <= x <= a+6 and cap >= margin + abs(y-j)
                and prior.get((a-x,y-j), -1) >= margin + abs(j)
            }
            footprint = inside[v] | {(0,0), v}
            assert len(footprint) == len(inside[v]) + 2
            assert len(set(map(win_f, footprint))) == len(footprint)
        for i in {a, -a}:
            for j in {b, -b}:
                prior[i,j] = margin
    assert len(pairs) == 95
    assert all((a,0) in inside for a in range(1,14))
    return pairs, inside


# Bit j encodes position j-WIN_ORIGIN. Every shift is checked at construction.
WIN_ORIGIN = 768


def win_bit(i):
    return 1 << (WIN_ORIGIN+i)


def win_priority(v,u):
    x,y = v
    i,j = u
    return abs(x-2*i),abs(y-2*j),i,j


def win_ancestry(types, regions):
    """Necessary zero and one sites from all descents ending at one witness."""
    rank = {(a,b): i for i,(a,b,_) in enumerate(WIN_LENSES)}
    parents = {v: [] for v in types}
    for v in types:
        forbidden = 0
        for u in sorted(regions[v],key=lambda p: win_priority(v,p)):
            for other in ((0,0), v):
                a,b = sorted((u,other))
                child = b[0]-a[0], b[1]-a[1]
                assert rank[child[0],abs(child[1])] < rank[v[0],abs(v[1])]
                parents[child].append((v,win_f(a),forbidden,win_f(v)))
            forbidden |= win_bit(win_f(u))
    first = win_bit(0)
    for w in types:
        holes = sum(win_bit(win_f(u)) for u in regions[w])
        front = {w:{0:(holes,first | win_bit(win_f(w)))}}
        starts = {}
        for v in types:
            row = front.pop(v,None)
            if not row:
                continue
            if v[1] == 0:
                d = v[0]
                vacant = (1 << d)-2
                for r,(empty,full) in row.items():
                    gap = vacant << (r+WIN_ORIGIN)
                    if not (gap & full):
                        starts.setdefault(d,{})[r] = (empty | gap,full)
            for bigger, anchor, skipped, delta in parents[v]:
                dest = front.setdefault(bigger,{})
                for pos,(e,f) in row.items():
                    j = pos - anchor
                    # Checked using 2*128 spare sites on each side.
                    assert -512 <= j <= 512 and -128 <= delta <= 128
                    m = f | (1 << (j+WIN_ORIGIN)) | (1 << (j+delta+WIN_ORIGIN))
                    z = e | (skipped << j if j>=0 else skipped >> -j)
                    if z & m:
                        continue
                    if j in dest:
                        h,o = dest[j]
                        z &= h
                        m &= o
                    dest[j] = z,m
        assert not front and starts
        yield w,starts


def win_tail(m,empty,full):
    """Price the skip and outgoing gap, scaled by 98**m * 123**25.

    The first occupied point has index 0. The new segment begins at an
    occupied point at least m. The two masks use these same coordinates.
    """
    assert m>=1 and not (empty&full or empty&1)
    total = 0
    end = (full & ((1<<m)-1)).bit_length()-1
    for j in range(max(0,m-27,end), m):
        if (empty >> j)&1:
            continue
        # Final one in [0,m) occurs at j. Sum prices of admissible exits.
        weights = 0
        for g in range(m-j,28):
            stop = j+g
            if (full>>m) & ((1<<(stop-m))-1):
                break
            if not ((empty>>stop)&1):
                weights += WIN_E[g]
        before = (1<<j)-2 if j else 0
        ones = 1+(j!=0)+(before & full).bit_count()
        free = (before & ~(empty|full)).bit_count()
        total += weights * 25**ones * 123**free * 98**(m-ones-free)
    return total


WIN_E = [123**(25-min(g-1,25))*98**min(g-1,25) for g in range(1,28)]
WIN_E.insert(0,0)


def win_short(k, starts, base, bump):
    from fractions import Fraction
    total = Fraction(0)
    for d,hits in starts.items():
        price = base+bump*Fraction(123,98)**(26-d)
        if d>=k:
            total += price * Fraction(WIN_E[d],123**25)
            continue
        m=k-d
        upper = win_tail(m,0,1)
        partial = 0
        bound = (1<<(m+27))-2
        seen = set()
        for r,(e,f) in hits.items():
            a = r+d+WIN_ORIGIN
            restricted = ((e>>a)&bound, (f>>a)&bound)
            if restricted in seen:
                continue
            seen.add(restricted)
            if restricted==(0,0):
                partial = upper
                break
            partial += win_tail(m,*restricted)
            if partial>=upper:
                break
        total += price * Fraction(min(upper,partial),98**m * 123**25)
    return total


def win_long(k, starts, base, bump):
    from fractions import Fraction
    from bisect import bisect_left
    # Two histograms collect z^o A^p, p stored at index p+12.
    # Here z=25/98, A=1+z. The first case x=u is a single new site.
    data = sorted((r,d,e,f,win_bit(r)-1)
                  for d,hits in starts.items() for r,(e,f) in hits.items())
    point = [r for r,_,_,_,_ in data]
    span = point[-1]-point[0]
    rows = 3 + 2*max(f.bit_count() for _,_,_,f,_ in data)
    left = [[0]*(span+39) for _ in range(rows)]
    right = [[0]*(span+39) for _ in range(rows)]
    for r,d,h,w,_ in data:
        x = r+d
        after = -win_bit(x+1)
        cut = bisect_left(point, max(x,r+k))
        for u,g,e,f,before in data[cut:]:
            if (e&w) or (h&f):
                continue
            if u==x:
                occ,ix = 1,13-g
            else:
                common = after & before
                fixed = ((w|f) & common).bit_count()
                empty = ((h|e) & common).bit_count()
                occ = fixed+2
                ix = 12 + u-x-g-fixed-empty
            left[occ][ix] += 1
            right[occ][ix+26-d] += 1
    # No truncation. All exponents of z plus A are bounded by span+27.
    top = span+27
    def win_collect(hist):
        mass = 0
        for ones,row in enumerate(hist):
            for i,mult in enumerate(row):
                if mult:
                    assert ones+i <= top+12
                    mass += mult * 25**ones * 123**i * 98**(top+12-ones-i)
        return Fraction(mass,98**top * 123**12)
    return base*win_collect(left)+bump*win_collect(right)


def win_cost(weights):
    """For each weight W return h with W <= (501/500)^h P/sum(P)."""
    assert len(weights)==len(WIN_P_WEIGHT)==len(WIN_K_LAST)
    total = sum(WIN_P_WEIGHT)
    assert min(weights)>0 and min(WIN_P_WEIGHT)>0
    scale = 1<<100
    thresholds = [-((-scale*total*w.numerator)//(p*w.denominator))
                  for w,p in zip(weights,WIN_P_WEIGHT)]
    h = [0]*len(weights)
    n, value = 0,scale
    for i in sorted(range(len(weights)), key=thresholds.__getitem__):
        while value<thresholds[i]:
            value = value*501//500
            n += 1
        h[i] = n
        assert value*WIN_P_WEIGHT[i]*weights[i].denominator >= scale*total*weights[i].numerator
    return h


def windows(Me,Ml):
    from fractions import Fraction
    if not __debug__:
        raise RuntimeError('window certificate requires assertions')
    assert Me>0 and Ml>0
    types, regions = win_lenses()
    k_last = list(WIN_K_LAST)
    z = Fraction(25,98)
    common = (1+z)**25 / (1-z)
    base,bump = Me*common,(Ml+z)*common
    prices = []
    offsets = {}
    for k,(v,starts) in zip(k_last,win_ancestry(types,regions)):
        offsets[v] = {d: sorted(o) for d,o in starts.items()}
        price = win_short(k,starts,base,bump)+win_long(k,starts,base,bump)
        prices.append(price)
    assert list(offsets)==types
    return types, regions, offsets, win_cost(prices), k_last

# Starting coordinates and split parameters from justinehler-3, biology PR 1331.
points = [
    (0, (1, 0), 4, 0),
    (1, (0, 1), 4, 0),
    (2, (0, 1), 4, 0),
    (3, (1, 1), 4, 0),
    (4, (1, -1), 4, 0),
    (5, (1, 2), 4, 0),
    (6, (0, 0), 4, 0),
    (7, (0, 2), 4, 0),
    (8, (1, 0), 4, 0),
    (9, (1, 0), 4, 0),
    (10, (1, -1), 4, 0),
    (11, (2, 0), 4, 0),
    (12, (1, 1), 2, 0),
    (13, (1, -1), 2, 0),
    (14, (2, 0), 4, 0),
    (15, (1, -1), 4, 0),
    (16, (1, 2), 4, 0),
    (17, (0, -1), 4, 0),
    (18, (1, 2), 2, 0),
    (18, (1, 1), 2, 0),
    (19, (1, -1), 2, 0),
    (19, (1, -2), 2, 0),
    (20, (0, 2), 0, 0),
    (21, (2, 0), 0, 0),
    (22, (1, 1), 2, 0),
    (23, (2, -1), 2, 0),
    (24, (1, 2), 0, 2),
    (25, (1, -2), 0, 0),
    (25, (0, -2), 0, 1),
    (26, (1, 2), 0, 2),
    (27, (1, -2), 0, 0),
    (28, (1, 2), 2, 0),
    (28, (2, 1), 2, 2),
    (28, (1, 1), 2, 0),
    (29, (2, -1), 2, 0),
    (29, (1, -1), 2, 0),
    (29, (1, -2), 2, 0),
    (30, (2, 3), 2, 0),
    (30, (1, 1), 2, 0),
    (31, (1, -1), 2, 0),
    (31, (2, -3), 2, 0),
    (32, (2, 1), 0, 0),
    (32, (2, 0), 1, 0),
    (33, (2, 0), 0, 0),
    (33, (2, -1), 0, 3),
    (34, (2, 1), 1, 2),
    (35, (2, -1), 1, 0),
    (36, (3, 0), 2, 0),
    (36, (2, 0), 0, 0),
    (37, (2, 2), 1, 2),
    (37, (2, 1), 1, 0),
    (38, (2, -1), 1, 1),
    (38, (2, -2), 0, 0),
    (39, (2, 3), 1, 0),
    (39, (2, 1), 0, 0),
    (40, (2, -1), 1, 0),
    (40, (2, -3), 0, 0),
    (41, (2, 1), 0, 0),
    (41, (3, 0), 2, 0),
    (41, (2, 0), 0, 3),
    (42, (3, 0), 2, 0),
    (42, (3, -1), 0, 3),
    (42, (2, -1), 0, 3),
    (43, (2, 2), 0, 0),
    (43, (2, 1), 0, 0),
    (43, (3, 0), 1, 0),
    (43, (2, 0), 0, 0),
    (44, (3, 0), 2, 0),
    (44, (3, -1), 0, 0),
    (44, (3, -2), 0, 3),
    (44, (2, -2), 0, 3),
    (45, (3, 0), 1, 0),
    (45, (3, 1), 0, 0),
    (45, (3, -1), 3, 0),
    (46, (2, 1), 0, 0),
    (46, (4, 0), 2, 0),
    (46, (3, 0), 0, 3),
    (46, (2, 0), 0, 3),
    (46, (3, 2), 0, 0),
    (46, (3, -1), 0, 3),
    (47, (4, 0), 2, 0),
    (47, (4, -1), 0, 3),
    (47, (3, -1), 0, 3),
    (47, (2, -1), 0, 3),
    (47, (3, 1), 0, 0),
    (47, (3, -2), 0, 3),
    (48, (5, 0), 2, 0),
    (48, (4, 0), 1, 0),
    (48, (3, 0), 1, 0),
    (48, (2, 0), 0, 0),
    (48, (4, 1), 2, 0),
    (48, (3, 1), 0, 0),
    (48, (4, -1), 0, 0),
    (48, (3, -1), 0, 0),
    (49, (3, 3), 1, 0),
    (49, (2, 3), 0, 0),
    (49, (2, 0), 0, 0),
    (50, (3, 0), 1, 0),
    (50, (2, 0), 0, 0),
    (50, (3, -3), 0, 0),
    (51, (3, 2), 1, 0),
    (51, (2, 2), 0, 0),
    (51, (3, 3), 2, 0),
    (51, (2, 1), 1, 0),
    (51, (4, 3), 2, 0),
    (51, (1, 3), 2, 0),
    (51, (4, 2), 3, 0),
    (51, (1, 2), 2, 0),
    (51, (4, 1), 3, 0),
    (52, (3, -2), 0, 0),
    (52, (2, -2), 0, 0),
    (52, (3, -1), 2, 0),
    (52, (2, -1), 0, 0),
    (52, (3, -3), 1, 0),
    (52, (4, -1), 2, 0),
    (52, (1, -1), 3, 0),
    (52, (4, -2), 3, 0),
    (52, (1, -2), 2, 0),
    (52, (4, -3), 2, 0),
    (53, (4, 2), 2, 0),
    (53, (2, 2), 0, 0),
    (53, (2, 1), 0, 0),
    (53, (3, 0), 0, 3),
    (53, (2, 0), 0, 0),
    (54, (4, 0), 2, 0),
    (54, (2, 0), 0, 0),
    (54, (4, -1), 0, 0),
    (54, (4, -2), 0, 3),
    (54, (3, -2), 0, 3),
    (55, (4, 3), 1, 0),
    (55, (2, 0), 0, 0),
    (56, (3, 0), 0, 0),
    (56, (2, 0), 0, 0),
    (56, (4, -3), 0, 0),
    (57, (2, 1), 0, 0),
    (57, (5, 0), 3, 3),
    (57, (3, 0), 0, 3),
    (57, (2, 0), 0, 3),
    (57, (4, 2), 2, 0),
    (57, (3, 2), 0, 0),
    (58, (5, 0), 3, 0),
    (58, (3, 0), 0, 0),
    (58, (5, -1), 1, 3),
    (58, (4, -1), 1, 3),
    (58, (2, -1), 0, 3),
    (58, (4, 1), 2, 0),
    (58, (3, 1), 3, 0),
    (59, (6, 0), 4, 0),
    (59, (5, 0), 4, 0),
    (59, (4, 0), 4, 0),
    (59, (3, 0), 0, 0),
    (59, (2, 0), 0, 0),
    (59, (5, 1), 4, 0),
    (59, (3, 1), 2, 0),
    (59, (4, -1), 1, 0),
    (59, (3, -1), 1, 0),
    (59, (4, 2), 0, 0),
    (60, (4, 3), 2, 0),
    (60, (2, 1), 1, 0),
    (60, (5, 3), 2, 0),
    (60, (1, 1), 2, 0),
    (61, (4, -1), 2, 0),
    (61, (2, -1), 0, 0),
    (61, (4, -3), 3, 0),
    (61, (5, -1), 2, 0),
    (61, (1, -1), 3, 0),
    (61, (5, -2), 3, 0),
    (61, (5, -3), 2, 0),
    (62, (5, 2), 2, 0),
    (62, (2, 2), 0, 0),
    (62, (2, 1), 0, 0),
    (62, (2, 0), 0, 3),
    (62, (4, 3), 1, 0),
    (62, (1, 1), 2, 0),
    (63, (5, 0), 2, 0),
    (63, (2, 0), 0, 0),
    (63, (5, -1), 0, 0),
    (63, (5, -2), 0, 3),
    (63, (3, 1), 0, 0),
    (64, (5, 2), 2, 0),
    (64, (5, 3), 1, 0),
    (64, (2, 0), 0, 0),
    (65, (2, 0), 0, 0),
    (65, (5, -3), 1, 3),
    (66, (6, 1), 3, 0),
    (66, (5, 1), 1, 0),
    (66, (2, 1), 0, 0),
    (66, (6, 0), 3, 3),
    (66, (3, 0), 0, 3),
    (66, (2, 0), 0, 3),
    (66, (5, 2), 3, 0),
    (67, (6, 0), 3, 0),
    (67, (3, 0), 0, 0),
    (67, (2, 0), 0, 0),
    (67, (6, -1), 1, 3),
    (67, (5, -1), 1, 3),
    (67, (2, -1), 0, 3),
    (67, (3, 1), 2, 0),
    (68, (7, 0), 4, 0),
    (68, (6, 0), 4, 0),
    (68, (5, 0), 4, 0),
    (68, (4, 0), 0, 0),
    (68, (3, 0), 0, 0),
    (68, (2, 0), 0, 0),
    (68, (6, 1), 4, 0),
    (68, (3, 1), 2, 0),
    (68, (6, -1), 4, 0),
    (68, (3, -1), 1, 0),
    (68, (5, 2), 2, 0),
    (68, (4, 2), 3, 0),
    (68, (8, 0), 4, 0),
    (69, (5, 3), 2, 0),
    (69, (2, 1), 1, 0),
    (69, (6, 3), 2, 0),
    (69, (6, 2), 3, 0),
    (69, (1, 1), 2, 0),
    (70, (2, -1), 0, 0),
    (70, (5, -3), 3, 0),
    (70, (1, -1), 3, 0),
    (70, (6, -3), 3, 0),
    (71, (6, 2), 2, 0),
    (71, (2, 2), 0, 0),
    (71, (2, 0), 0, 3),
    (71, (5, 3), 1, 0),
    (71, (7, 1), 2, 0),
    (71, (1, 1), 2, 0),
    (72, (6, 0), 2, 0),
    (72, (2, 0), 0, 0),
    (72, (6, -1), 0, 0),
    (72, (6, -2), 0, 3),
    (72, (3, 1), 0, 0),
    (72, (7, -1), 2, 0),
    (72, (1, -1), 2, 0),
    (73, (7, 1), 3, 0),
    (73, (6, 1), 1, 0),
    (73, (2, 1), 0, 0),
    (73, (7, 0), 3, 3),
    (73, (3, 0), 0, 3),
    (73, (2, 0), 0, 3),
    (73, (6, 2), 3, 0),
    (73, (3, 2), 0, 0),
    (73, (5, 3), 1, 0),
    (74, (7, 0), 3, 0),
    (74, (3, 0), 0, 0),
    (74, (2, 0), 0, 0),
    (74, (7, -1), 1, 3),
    (74, (6, -1), 1, 3),
    (74, (6, 1), 3, 0),
    (74, (3, 1), 2, 0),
    (74, (4, 2), 2, 0),
    (75, (6, 2), 2, 0),
    (75, (6, 3), 1, 0),
    (75, (2, 0), 0, 0),
    (76, (2, 0), 0, 0),
    (76, (6, -3), 1, 3),
    (76, (7, -1), 2, 0),
    (77, (8, 0), 4, 0),
    (77, (7, 0), 4, 0),
    (77, (3, 0), 0, 0),
    (77, (2, 0), 0, 0),
    (77, (7, 1), 4, 0),
    (77, (3, 1), 2, 0),
    (77, (7, -1), 4, 0),
    (77, (3, -1), 1, 0),
    (77, (6, 2), 4, 0),
    (77, (4, 2), 4, 0),
    (77, (9, 0), 4, 0),
    (78, (7, 2), 3, 0),
    (78, (6, 2), 1, 0),
    (78, (2, 2), 0, 0),
    (78, (2, 1), 0, 0),
    (78, (2, 0), 0, 3),
    (78, (6, 3), 2, 0),
    (79, (7, 0), 3, 0),
    (79, (2, 0), 0, 0),
    (79, (7, -1), 3, 0),
    (79, (7, -2), 1, 3),
    (79, (3, 1), 2, 0),
    (80, (8, 1), 3, 0),
    (80, (7, 1), 1, 0),
    (80, (2, 1), 0, 0),
    (80, (3, 0), 0, 3),
    (80, (2, 0), 0, 3),
    (80, (7, 2), 3, 0),
    (80, (3, 2), 0, 0),
    (80, (6, 3), 2, 0),
    (81, (8, 0), 3, 0),
    (81, (3, 0), 0, 0),
    (81, (2, 0), 0, 0),
    (81, (8, -1), 1, 3),
    (81, (7, -1), 1, 3),
    (81, (7, 1), 3, 0),
    (81, (3, 1), 0, 0),
    (82, (9, 0), 4, 0),
    (82, (8, 0), 4, 0),
    (82, (4, 0), 0, 0),
    (82, (3, 0), 3, 0),
    (82, (2, 0), 2, 0),
    (82, (8, 1), 4, 0),
    (82, (7, 1), 4, 0),
    (82, (4, 1), 3, 0),
    (82, (3, 1), 2, 0),
    (82, (8, -1), 4, 0),
    (82, (3, -1), 4, 0),
    (82, (7, 2), 4, 0),
    (82, (4, 2), 4, 0),
    (83, (7, 2), 3, 0),
    (83, (2, 2), 0, 3),
    (83, (2, 1), 0, 0),
    (83, (6, 3), 2, 0),
    (83, (8, 2), 3, 0),
    (83, (1, 1), 2, 0),
    (84, (7, -1), 3, 3),
    (84, (2, -1), 0, 0),
    (84, (7, -2), 3, 3),
    (84, (2, -2), 0, 3),
    (84, (7, 0), 2, 0),
    (84, (3, 0), 2, 0),
    (84, (8, -1), 3, 0),
    (84, (1, -1), 3, 0),
    (84, (8, -2), 3, 0),
    (85, (8, 2), 3, 0),
    (85, (2, 0), 1, 3),
    (86, (8, -1), 3, 0),
    (86, (2, 0), 0, 0),
    (86, (8, -2), 2, 3),
    (87, (9, 1), 3, 0),
    (87, (8, 1), 1, 0),
    (87, (2, 1), 0, 0),
    (87, (2, 0), 0, 3),
    (87, (3, 2), 0, 0),
    (88, (9, 0), 3, 0),
    (88, (3, 0), 0, 0),
    (88, (2, 0), 0, 0),
    (88, (9, -1), 1, 3),
    (88, (8, 1), 3, 0),
    (89, (7, 2), 0, 0),
    (89, (2, 2), 2, 0),
    (89, (9, 1), 4, 0),
    (89, (8, 1), 0, 0),
    (89, (2, 1), 4, 0),
    (89, (9, 0), 1, 3),
    (89, (8, 2), 4, 0),
    (89, (6, 3), 4, 0),
    (90, (9, 0), 4, 0),
    (90, (4, 0), 3, 0),
    (90, (9, -1), 4, 3),
    (90, (3, -1), 4, 0),
    (90, (2, -1), 3, 0),
    (90, (3, 0), 2, 0),
    (90, (8, 1), 3, 0),
    (90, (5, 1), 4, 0),
    (91, (10, 0), 4, 0),
    (91, (9, 0), 4, 0),
    (91, (3, 0), 3, 0),
    (91, (2, 0), 2, 0),
    (91, (9, 1), 4, 0),
    (91, (8, 1), 4, 0),
    (91, (7, 1), 3, 0),
    (91, (4, 1), 3, 0),
    (91, (3, 1), 2, 0),
    (91, (9, -1), 4, 0),
    (91, (3, -1), 1, 0),
    (92, (9, 1), 4, 0),
    (92, (2, 1), 2, 0),
    (92, (10, 0), 4, 0),
    (93, (10, 0), 4, 0),
    (93, (4, 0), 3, 0),
    (93, (3, 0), 3, 0),
    (93, (2, -1), 0, 0),
    (93, (9, 1), 4, 0),
    (93, (5, 1), 4, 0),
    (94, (11, 0), 4, 0),
    (94, (10, 0), 4, 0),
    (94, (3, 0), 3, 0),
    (94, (2, 0), 0, 0),
    (94, (9, 1), 4, 0),
    (94, (5, 1), 3, 0),
    (94, (4, 1), 3, 0),
    (94, (7, 2), 4, 0),
]

import numpy as np
from functools import lru_cache
from fractions import Fraction

def br_change(s,y,take):
    if s is None:
        return False if take else None
    a=list(s)
    left,low=a[y],a[y-1] if y else 0
    if take:
        a[y]=left or low or max(a)+1
        if left and low and left!=low:
            a=[left if e==low else e for e in a]
    else:
        a[y]=0
        if left and left not in a:
            return False if any(a) else None
    d={0:0}
    return tuple(d.setdefault(e,len(d)) for e in a)

@lru_cache(None)
def br_graph(h):
    states=[[(0,)*h] for _ in range(h)]
    codes=[{(0,)*h:0} for _ in range(h)]
    links=[[] for _ in range(h)]
    while True:
        for y in range(h):
            ny=(y+1)%h
            while len(links[y]) < len(states[y]):
                s=states[y][len(links[y])]
                arrow=[]
                for take in (0,1):
                    t=br_change(s,y,take)
                    if t is False:
                        arrow.append(-1)
                    else:
                        if t not in codes[ny]:
                            codes[ny][t]=len(states[ny])
                            states[ny].append(t)
                        arrow.append(codes[ny][t])
                links[y].append(arrow)
        if len(links[0])==len(states[0]):
            break
    end=np.array([s is None or max(s)==1 for s in states[0]],dtype=bool)
    return [np.array(row,dtype=np.int32) for row in links],end


def br_graph_slice(req,optional,tags):
    xy=req|optional
    x0,y0=map(min,zip(*xy))
    x1,y1=map(max,zip(*xy))
    h=y1-y0+1
    trans,valid=br_graph(h)
    sites=[(i,j) for i in range(x0,x1+1) for j in range(y0,y1+1)]
    active=np.array([0])
    edges=[]
    for i,p in enumerate(sites):
        a=trans[i%h][active]
        if p in req:
            a[:,0]=-1
        if p not in xy:
            a[:,1]=-1
        active,idx=np.unique(a.ravel(),return_inverse=True)
        if active[0]<0:
            active=active[1:]
            idx-=1
        if not len(active):
            return None
        edges.append(idx.reshape(-1,2))
    ok=valid[active]
    for i in reversed(range(len(edges))):
        remap=np.append(ok.cumsum()-1,-1)
        remap[:-1][~ok]=-1
        a=remap[edges[i]]
        ok=(a>=0).any(axis=1)
        if not ok.any():
            return None
        edges[i]=a[ok]
    b=0
    choices=[]
    for i,(p,a) in enumerate(zip(sites,edges)):
        choices.append((len(a)+(1<<max(b,len(tags)-b)),i))
        b+=int(p in tags)
    cut=min(choices)[1]
    return sites,edges,cut

def br_cost(a):
    return (a>>24)*4191649+(((a&16777215)*4191649)>>24)


def br_side(sites,links,anchor,tag,back):
    step=49
    n=int(links[0].max())+1 if back else 1
    weights=np.full((n,1),1<<step,dtype=np.int64)
    obs=np.array([0],dtype=np.int32)
    for p,ab in zip(sites,links):
        if int(weights.max())>=1<<52:
            weights >>= 11
            step-=11
        if back:
            vals=np.vstack((weights,np.zeros_like(weights[:1])))
            out0,out1=vals[ab[:,0]],vals[ab[:,1]]
        else:
            size=int(ab.max())+1
            outs=[]
            for destinations in ab.T:
                f=np.flatnonzero(destinations>=0)
                out=np.zeros((size,len(obs)),dtype=np.int64)
                if len(f):
                    f=f[destinations[f].argsort()]
                    df=destinations[f]
                    start=np.r_[0,np.flatnonzero(np.diff(df))+1]
                    assert len(f)<=512 or np.diff(np.r_[start,len(f)]).max()<=512
                    out[df[start]]=np.add.reduceat(weights[f],start,axis=0)
                outs.append(out)
            out0,out1=outs
        if p!=anchor:
            out1=br_cost(out1)
        if p in tag:
            bit=tag[p]
            weights=np.concatenate((out0,out1),axis=1)
            obs=np.concatenate((obs,obs|bit))
            if len(obs)>=32:
                keep=weights.any(axis=0)
                weights,obs=weights[:,keep],obs[keep]
        else:
            weights=out0+out1
    return weights,obs,step


def br_weights(anchor,u,optional,tag):
    bits=len(tag)
    prep=br_graph_slice({anchor,u},optional,tag)
    if prep is None:
        return np.zeros(1<<bits,dtype=np.int64),48
    sites,edges,cut=prep
    a,ia,sa=br_side(sites[:cut],edges[:cut],anchor,tag,False)
    b,ib,sb=br_side(sites[cut:][::-1],edges[cut:][::-1],anchor,tag,True)
    assert len(a)==len(b)
    nb=62-(len(a)-1).bit_length()
    da=max(0,int(a.max()).bit_length()-nb//2)
    db=max(0,int(b.max()).bit_length()-(nb+1)//2)
    value=(a>>da).T @ (b>>db)
    result=np.zeros(1<<bits,dtype=np.int64)
    result[ia[:,None]|ib[None,:]]=value
    return result,sa+sb-da-db


BR_RING=((-1,0),(1,0),(0,-1),(0,1),(-1,-1),(-1,1),(1,-1),(1,1),
         (-2,0),(2,0),(0,-2),(0,2))
BR_BITS=(0,4,8,10,12)

def br_f(p):
    return p[0]+27*p[1]

def br_dist(p,a,b):
    return sum(max(min(i,j)-x,x-max(i,j),0) for x,i,j in zip(p,a,b))

def br_plan(v,D,u,k,policy):
    origin=(0,0)
    assert u in D|{origin,v}
    ring=[(u[0]+x,u[1]+y) for x,y in BR_RING]
    level=max(i for i,b in enumerate(BR_BITS) if set(ring[:b])<=D|{origin,v})
    obs=ring[:BR_BITS[level]]
    upper={p for p in D if br_f(p)>br_f(u)}
    rest=upper-set(obs)
    # Both ends may duplicate if their projections permit it.
    a,b=[(D-upper)|(upper&set(obs))|({e} if br_f(e)<=br_f(u) else set())
         for e in (v,origin)]
    for own,start in [(b,v),(a,origin)]:
        near=[(start[0]+i,start[1]+j) for i,j in BR_RING[:4]]
        nn=set(near)&(D|own)
        if len(nn)==1 and nn<=rest:
            own.update(nn)
            rest-=nn
    gap=lambda p,q: abs(p[0]-q[0])+abs(p[1]-q[1])
    order=sorted(rest,key=lambda p:(br_dist(p,origin,u)+br_dist(p,v,u),gap(p,u),br_f(p)))
    cross=order[:k]
    for p in order[k:]:
        delta=br_dist(p,origin,u)-br_dist(p,v,u)
        if policy==3:
            delta=p[0]-u[0]
        if policy==1 or (policy!=2 and (delta<0 or (delta==0 and gap(origin,u)>=gap(v,u)))):
            a.add(p)
        else:
            b.add(p)
    return level,obs,cross,upper,a,b


def br_array(start,u,pool,obs,cross):
    opts=(pool|set(cross))-{start,u}
    visible=[p for p in obs if p in opts]
    n=len(visible)
    tags={p:1<<j for j,p in enumerate(visible+cross)}
    a,e=br_weights(start,u,opts,tags)
    a=a.reshape((-1,1<<n))
    live=np.flatnonzero(a.any(axis=0))
    fixed=sum(1<<i for i,p in enumerate(obs) if p in {start,u})
    masks=np.full(len(live),fixed,dtype=np.int32)
    for j,p in enumerate(visible):
        masks|=(((live>>j)&1)<<obs.index(p)).astype(np.int32)
    return masks,a[:,live],e

def br_fills(v,D,u,k,policy):
    level,obs,cross,upper,a,b=br_plan(v,D,u,k,policy)
    ma,x,ea=br_array((0,0),u,a,obs,cross)
    mb,y,eb=br_array(v,u,b,obs,cross)
    if not (len(ma) and len(mb)):
        return None
    k=len(cross)
    # For every choice on the first side, sum choices on the second
    # contained in its complement on the shared high points.
    y=y.copy()
    d=max(0,int(y.max()).bit_length()+k-62)
    y >>= d
    eb-=d
    for j in range(k):
        r=y.reshape((-1,2,1<<j,len(mb)))
        r[:,1]+=r[:,0]
    cap=(62-k)//2
    sx=max(0,int(x.max()).bit_length()-cap)
    sy=max(0,int(y.max()).bit_length()-cap)
    e=ea+eb-sx-sy
    assert e>=40
    forbid=sum(1<<i for i,p in enumerate(obs) if p in upper)
    return level,ma,mb,x>>sx,y[::-1]>>sy,e,forbid

BR_POP=np.array([bin(x).count("1") for x in range(4096)],dtype=np.int16)


def br_pairs(pack):
    lev,ma,mb,m,n,e,no=pack
    totals=np.zeros(0,np.int64)
    codes=np.zeros(0,np.uint32)
    allk,allw=[],[]
    for j in range(0,len(ma),192):
        left=ma[j:j+192]
        amounts=m[:,j:j+192].T @ n
        i,l=np.nonzero(((left[:,None]&mb&no)==0)&(amounts>0))
        if len(i)==0:
            continue
        a,b=left[i],mb[l]
        levels=np.full(len(a),lev,dtype=np.int32)
        if lev>=4:
            levels[BR_POP[a&1023]+BR_POP[b&1023]>7]=3
        if lev>=3:
            levels[BR_POP[a&255]+BR_POP[b&255]>9]=2
        mask=np.array([0,15,255,1023,4095],np.int32)[levels]
        a&=mask
        b&=mask
        keys=(levels<<28)|(np.minimum(a,b)<<14)|np.maximum(a,b)
        ks,loc,cnt=np.unique(keys,return_inverse=True,return_counts=True)
        weight=amounts[i,l]
        sh=max(0,(int(weight.max())*int(cnt.max())).bit_length()-62)
        part=np.zeros(len(ks),np.int64)
        np.add.at(part,loc,weight>>sh)
        assert e-sh>=40
        allk.append(ks)
        allw.append(part>>(e-sh-40))
    if not allk:
        return codes,totals
    keys,idx,cnt=np.unique(np.concatenate(allk),return_inverse=True,return_counts=True)
    w=np.concatenate(allw)
    assert int(cnt.max())*int(w.max())<1<<62
    val=np.zeros(len(keys),np.int64)
    np.add.at(val,idx,w)
    assert int(val.max())*len(val)<1<<62
    use=val>(int(val.sum())>>21)
    return keys[use].astype(np.uint32),val[use]


from fractions import Fraction
import numpy as np

def alloc_parent(keys, level):
    # Cut back one stencil, then restore order in each unordered pair.
    mask = (1 << (0,4,8,10,12)[level-1]) - 1
    a, b = (keys >> 14) & mask, keys & mask
    return ((level-1) << 28) | (np.minimum(a,b) << 14) | np.maximum(a,b)


class alloc_Forest:
    """Nonempty observable prefixes and their ancestors."""
    def __init__(self, rows):
        clean = []
        for t, keys, mass in rows:
            assert 7 <= t <= 94 and len(keys) == len(mass)
            if len(keys):
                assert (mass > 0).all() and mass.dtype == np.int64
                clean.append((int(t), np.asarray(keys, np.uint32), mass))
        # Same type and prefix: keep one maximizing collision point.
        # Ties may be resolved by first occurrence in the input.
        pairs = np.concatenate([(k.astype(np.uint64) << 7) | t for t,k,m in clean])
        perm = np.argsort(pairs, kind='stable')
        pairs = pairs[perm]
        cuts = np.r_[0, np.flatnonzero(pairs[1:] != pairs[:-1])+1]
        gain = np.maximum.reduceat(np.concatenate([m for t,k,m in clean])[perm], cuts)
        keys = (pairs[cuts] >> 7).astype(np.uint32)
        labels = (pairs[cuts] & 127).astype(np.int32)
        del pairs, perm, cuts
        # Bound the sum of gains for each type before using signed 64-bit sums.
        bounds = [0] * 95
        for t, k, m in clean:
            assert int(m.max()) * len(m) < (1 << 62)
            bounds[t] += int(m.sum())
        assert 0 < min(bounds[7:]) <= max(bounds) < (1 << 62)
        self.bounds = bounds
        self.layers = []
        assert len(keys) and (keys[0] >> 28) >= 1 and (keys[-1] >> 28) <= 4
        up = np.empty(0, dtype=np.uint32)
        for level in range(4,0,-1):
            lo,hi = np.searchsorted(keys, [level << 28, (level+1) << 28])
            k = keys[lo:hi]
            a,b = (k >> 14) & 16383, k & 16383
            assert np.all(a <= b) and np.all(b < (1 << (0,4,8,10,12)[level]))
            # Node indices at this depth. Extra nodes receive no local bid.
            nodes = np.unique(np.concatenate((k,up)))
            child = np.searchsorted(nodes, up).astype(np.int32)
            at = np.searchsorted(nodes, k).astype(np.int32)
            first = np.flatnonzero(np.r_[True, k[1:] != k[:-1]]) if len(k) else np.empty(0,dtype=np.int64)
            self.layers.append((len(nodes), child, at, first, labels[lo:hi], gain[lo:hi]))
            up = alloc_parent(nodes, level)


    def base_policy(self, price):
        # Scores choose a default action. Correctness requires only
        # feasibility of the final decisions, never optimality of a score.
        assert len(price) == 95 and min(price) >= 0
        assert sum(int(p)*q for p,q in zip(price,self.bounds)) <= 1<<62
        plans = []
        value = np.empty(0, dtype=np.int64)
        for n,child,at,first,t,g in self.layers:
            wait = np.zeros(n,dtype=np.int64)
            np.add.at(wait,child,value)
            scores = price[t] * g
            value = np.zeros(n,dtype=np.int64)
            value[at[first]] = np.maximum.reduceat(scores,first)
            default = np.full(n,-1,dtype=np.int64)
            possible = np.flatnonzero((scores == value[at]) & (value[at] > wait[at]))
            if len(possible):
                k = possible[np.r_[True,np.diff(at[possible]) != 0]]
                default[at[k]] = k
            plans.append(default)
            value = np.maximum(value,wait)
        return plans[::-1]

    def replay(self, prices, edits, h_cost):
        # At a node, either spend on a local choice, or pass capacity
        # to every child. Edits are conditional shares out of 2^48.
        plans = self.base_policy(np.array(prices,dtype=np.int64))
        unit = 1 << 48
        left = np.full(len(plans[0]),unit,dtype=np.int64)
        credit = [0]*95
        checked = 0
        for depth,(plan,layer) in enumerate(zip(plans,self.layers[::-1]),1):
            n,child,at,first,t,g = layer
            assert len(left) == n and np.all(left >= 0)
            seen = set()
            for d,j,shares in edits:
                if d != depth:
                    continue
                assert 0 <= j < n and j not in seen
                checked += 1
                seen.add(j)
                plan[j] = -1
                start = int(left[j])
                lo = int(np.searchsorted(at,j))
                hi = int(np.searchsorted(at,j,side='right'))
                assert sum(num for tag,num in shares) <= unit
                for tag,num in shares:
                    a = lo + int(np.searchsorted(t[lo:hi],tag))
                    assert a < hi and t[a] == tag and 0 <= num
                    count = (start*num)//unit
                    assert count <= int(left[j])
                    credit[tag] += count * int(g[a])
                    left[j] -= count
            chosen = np.flatnonzero((plan >= 0) & (left > 0))
            idx = plan[chosen]
            assert np.array_equal(at[idx],chosen)
            for tag,w,count in zip(t[idx].tolist(),g[idx].tolist(),left[chosen].tolist()):
                credit[tag] += count*w
            left[chosen] = 0
            left = left[child]
        assert checked == len(edits)
        assert len(h_cost) == 95 and min(credit[7:]) > 0
        return max(Fraction(int(h_cost[t]) * unit * (1<<40), credit[t])
                   for t in range(7,95))


def allocate(rows,h_cost):
    return alloc_Forest(rows).replay(alloc_prices,alloc_split,h_cost)

# Integer priority vector and sparse shares found by offline optimization.
# Each triple gives depth, node number in sorted order at that depth,
# and a list of (witness type, share). Empty lists defer to children.
alloc_prices = [0, 0, 0, 0, 0, 0, 0, 48759, 74388, 43662, 43458, 190603, 42632, 47185, 94392, 94783, 73922, 73922, 65854, 70427, 4647, 193973, 63434, 70208, 13782, 10244, 42229, 42230, 185716, 204591, 199532, 213386, 86899, 88028, 82172, 97761, 497012, 100606, 111662, 373506, 390641, 211525, 211525, 135115, 183745, 1045271, 438979, 441672, 2066018, 214798, 230505, 735482, 796707, 314200, 348875, 382022, 409957, 799012, 803893, 3611416, 1233350, 1365057, 561037, 607136, 668344, 717275, 1346569, 1354802, 5844380, 2051346, 2295982, 929001, 989824, 2113950, 2117809, 1137282, 1227254, 8816099, 1421287, 1544193, 3170909, 3200804, 12764965, 2995364, 3366267, 2714463, 2941821, 5046541, 5221034, 7954035, 8513193, 20730816, 9651740, 9655440, 42918460]
alloc_split = [
    (1, 1, [(8, 6376834818504), (11, 14535394091285)]),
    (1, 7, [(9, 12833906356010), (14, 24407588003269)]),
    (1, 17, [(10, 12920024731897), (15, 24881378451485)]),
    (1, 31, [(7, 14093382631216), (16, 20170178897932), (17, 20624623747946)]),
    (2, 4, [(84, 72520563726740)]),
    (2, 18, [(52, 228677767923639), (61, 52797208787017)]),
    (2, 447, [(84, 116846661506439)]),
    (2, 473, [(31, 164357670245116)]),
    (2, 562, [(30, 164731026574831)]),
    (2, 564, [(18, 134596170806140), (28, 146878805904516)]),
    (2, 597, [(31, 246844750224677), (51, 34630226485979)]),
    (2, 678, [(69, 117499204922765)]),
    (2, 1103, [(18, 183193264303905), (30, 98281712406751)]),
    (2, 1123, [(19, 230107387982882), (29, 33613313262320), (31, 17754275465454)]),
    (2, 2103, [(12, 111582130626988), (22, 147984990234429), (60, 21907855849239)]),
    (2, 2108, [(60, 236082509284852), (69, 45392467425804)]),
    (2, 3375, [(13, 113489593234494), (23, 150168205356005), (61, 17817178120157)]),
    (2, 4411, [(61, 23342221836044), (70, 258132754874612)]),
    (3, 0, [(74, 215032134113033), (80, 66442842597623)]),
    (3, 2, [(80, 281474976710656)]),
    (3, 29, [(52, 281474976710656)]),
    (3, 31, [(40, 261296448077854), (52, 20178528632802)]),
    (3, 37, [(40, 281474976710656)]),
    (3, 39, [(40, 281474976710656)]),
    (3, 216, [(56, 215581246550862), (65, 65893730159794)]),
    (3, 246, [(65, 281474976710656)]),
    (3, 331, [(61, 6073931138602), (84, 275401045572054)]),
    (3, 436, [(55, 84801314317891), (64, 196673662392765)]),
    (3, 499, [(64, 205005943110050)]),
    (3, 900, [(40, 281474976710656)]),
    (3, 901, [(40, 281474976710656)]),
    (3, 906, [(40, 281474976710656)]),
    (3, 907, [(40, 281474976710656)]),
    (3, 908, [(40, 281474976710656)]),
    (3, 909, [(40, 281474976710656)]),
    (3, 1074, [(56, 281474976710656)]),
    (3, 1075, [(56, 281474976710656)]),
    (3, 1281, [(55, 281474976710656)]),
    (3, 1344, [(64, 281474976710656)]),
    (3, 1685, [(40, 281474976710656)]),
    (3, 2084, [(56, 281474976710656)]),
    (3, 2351, [(49, 133067637083820), (55, 148407339626836)]),
    (3, 2355, [(49, 281474976710656)]),
    (3, 2357, [(49, 281474976710656)]),
    (3, 2362, [(55, 281474976710655)]),
    (3, 2367, [(49, 281474976710656)]),
    (3, 2401, [(49, 281474976710656)]),
    (3, 2410, [(49, 281474976710656)]),
    (3, 2427, [(50, 239434018380171), (56, 42040958330485)]),
    (3, 2428, [(56, 281474976710656)]),
    (3, 2431, [(56, 281474976710656)]),
    (3, 2432, [(56, 281474976710656)]),
    (3, 2440, [(56, 281474976710656)]),
    (3, 2442, [(56, 281474976710656)]),
    (3, 2453, [(56, 281474976710656)]),
    (3, 2463, [(56, 281474976710656)]),
    (3, 2468, [(56, 281474976710656)]),
    (3, 2469, [(56, 281474976710656)]),
    (3, 2481, [(56, 281474976710656)]),
    (3, 2487, [(56, 281474976710656)]),
    (3, 2535, [(39, 64447776985521)]),
    (3, 2643, [(49, 281474976710656)]),
    (3, 2646, [(49, 281474976710656)]),
    (3, 2647, [(49, 281474976710656)]),
    (3, 2652, [(49, 281474976710656)]),
    (3, 2653, [(49, 281474976710656)]),
    (3, 2655, [(49, 281474976710656)]),
    (3, 2689, [(49, 281474976710656)]),
    (3, 2713, [(56, 281474976710656)]),
    (3, 2714, [(56, 281474976710656)]),
    (3, 2717, [(56, 281474976710656)]),
    (3, 2718, [(56, 281474976710656)]),
    (3, 2726, [(56, 281474976710656)]),
    (3, 2728, [(56, 281474976710656)]),
    (3, 2733, [(56, 281474976710656)]),
    (3, 2734, [(56, 281474976710656)]),
    (3, 2737, [(56, 281474976710656)]),
    (3, 2738, [(56, 281474976710656)]),
    (3, 2746, [(56, 281474976710656)]),
    (3, 2748, [(56, 281474976710656)]),
    (3, 2753, [(56, 281474976710656)]),
    (3, 2754, [(56, 281474976710656)]),
    (3, 2764, [(56, 281474976710656)]),
    (3, 2768, [(56, 281474976710656)]),
    (3, 2769, [(56, 281474976710656)]),
    (3, 2780, [(56, 281474976710656)]),
    (3, 2871, [(49, 281474976710656)]),
    (3, 2874, [(49, 281474976710656)]),
    (3, 2876, [(49, 281474976710656)]),
    (3, 2877, [(49, 281474976710656)]),
    (3, 2953, [(49, 281474976710656)]),
    (3, 2954, [(49, 281474976710656)]),
    (3, 2959, [(49, 281474976710656)]),
    (3, 2960, [(49, 281474976710656)]),
    (3, 3918, [(60, 281474976710656)]),
    (3, 3954, [(69, 169329519938202)]),
    (3, 4203, [(75, 163635805903045)]),
    (3, 4272, [(75, 45398561237457), (85, 236076415473199)]),
    (3, 4273, [(75, 281474976710656)]),
    (3, 4384, [(75, 281474976710656)]),
    (3, 4385, [(75, 281474976710656)]),
    (3, 4688, [(60, 35648091728678)]),
    (3, 5209, [(72, 281474976710656)]),
    (3, 5451, [(71, 270932279653873), (78, 10542697056783)]),
    (3, 5634, [(73, 266379904969422), (87, 15095071741234)]),
    (3, 6033, [(72, 281474976710656)]),
    (3, 6039, [(72, 281474976710656)]),
    (3, 6041, [(72, 281474976710656)]),
    (3, 6372, [(78, 281474976710656)]),
    (3, 6673, [(63, 174324326141656), (72, 107150650569000)]),
    (3, 6984, [(72, 281474976710656)]),
    (3, 6988, [(72, 281474976710656)]),
    (3, 7382, [(73, 247915235438840), (80, 33559741271816)]),
    (3, 8073, [(68, 281474976710656)]),
    (3, 8362, [(68, 281474976710656)]),
    (3, 8389, [(61, 51657071902365)]),
    (3, 10004, [(79, 281474976710656)]),
    (3, 10175, [(79, 281474976710656)]),
    (3, 10262, [(91, 281474976710656)]),
    (3, 11106, [(82, 233899833037953), (88, 47575143672703)]),
    (3, 11107, [(82, 281474976710656)]),
    (3, 11465, [(82, 281474976710656)]),
    (3, 11579, [(89, 281474976710656)]),
    (3, 11951, [(82, 61152685092157), (91, 220322291618499)]),
    (3, 12094, [(82, 281474976710656)]),
    (3, 12996, [(86, 281474976710656)]),
    (3, 13062, [(79, 281474976710656)]),
    (3, 13174, [(79, 281474976710656)]),
    (3, 13176, [(79, 281474976710656)]),
    (3, 13784, [(76, 168761178953661), (86, 112713797756995)]),
    (3, 13786, [(76, 281474976710656)]),
    (3, 13848, [(79, 281474976710656)]),
    (3, 13877, [(79, 281474976710656)]),
    (3, 13879, [(79, 281474976710656)]),
    (3, 13960, [(79, 281474976710656)]),
    (3, 14442, [(72, 83029826042196), (79, 198445150668460)]),
    (3, 14696, [(76, 281474976710656)]),
    (3, 14738, [(79, 281474976710656)]),
    (3, 14765, [(79, 281474976710656)]),
    (3, 15104, [(93, 281474976710656)]),
    (3, 16083, [(75, 281474976710656)]),
    (3, 16084, [(75, 281474976710656)]),
    (3, 16089, [(75, 281474976710656)]),
    (3, 16090, [(75, 281474976710656)]),
    (3, 16162, [(75, 281474976710656)]),
    (3, 16163, [(75, 281474976710656)]),
    (3, 16577, [(74, 123235634262967), (81, 158239342447689)]),
    (3, 16854, [(79, 281474976710656)]),
    (3, 16940, [(74, 281474976710656)]),
    (3, 16942, [(74, 281474976710656)]),
    (3, 17231, [(89, 281474976710656)]),
    (3, 17597, [(79, 281474976710656)]),
    (3, 17598, [(79, 281474976710656)]),
    (3, 17599, [(79, 281474976710656)]),
    (3, 17665, [(74, 281474976710656)]),
    (3, 17667, [(74, 281474976710656)]),
    (3, 17945, [(73, 22240751382558), (89, 259234225328098)]),
    (3, 18149, [(79, 281474976710656)]),
    (3, 18184, [(74, 281474976710656)]),
    (3, 18408, [(79, 281474976710656)]),
    (3, 18409, [(79, 281474976710656)]),
    (3, 18433, [(74, 281474976710656)]),
    (3, 18588, [(72, 281474976710656)]),
    (3, 18590, [(72, 281474976710656)]),
    (3, 18641, [(75, 281474976710656)]),
    (3, 18642, [(75, 281474976710656)]),
    (3, 18836, [(79, 145057860806080), (86, 136417115904576)]),
    (3, 18868, [(74, 281474976710656)]),
    (3, 18870, [(74, 281474976710656)]),
    (3, 19105, [(79, 281474976710656)]),
    (3, 19126, [(74, 281474976710656)]),
    (3, 19128, [(74, 281474976710656)]),
    (3, 19243, [(82, 281474976710656)]),
    (3, 19282, [(74, 281474976710656)]),
    (3, 19346, [(74, 281474976710656)]),
    (3, 26352, [(79, 281474976710656)]),
    (3, 27309, [(81, 281474976710656)]),
    (3, 27754, [(81, 281474976710656)]),
    (3, 27935, [(81, 7623852085333), (88, 273851124625323)]),
    (3, 28623, [(87, 281474976710656)]),
    (3, 29695, [(86, 115667611725606)]),
    (3, 29870, [(82, 281474976710656)]),
    (3, 30118, [(82, 281474976710656)]),
    (3, 33506, [(87, 281474976710656)]),
    (3, 37023, [(93, 281474976710656)]),
    (3, 37821, [(82, 281474976710656)]),
    (3, 37822, [(82, 281474976710656)]),
    (3, 37825, [(77, 166570384468851), (82, 114904592241805)]),
    (3, 37826, [(82, 281474976710656)]),
    (3, 38822, [(92, 281474976710656)]),
    (3, 39597, [(87, 281474976710656)]),
    (3, 39690, [(82, 281474976710656)]),
    (3, 39820, [(90, 281474976710656)]),
    (3, 39821, [(86, 121559054776120), (90, 159915921934536)]),
    (3, 40392, [(87, 281474976710656)]),
    (3, 41235, [(92, 281474976710656)]),
    (3, 42991, [(68, 281474976710656)]),
    (3, 43792, [(93, 281474976710656)]),
    (4, 268, [(46, 281474976710656)]),
    (4, 303, [(57, 281474976710656)]),
    (4, 2009, [(41, 76523520467416), (94, 204951456243240)]),
    (4, 2010, [(94, 281474976710656)]),
    (4, 2046, [(46, 281474976710656)]),
    (4, 2547, [(24, 152365975506937), (37, 129109001203719)]),
    (4, 3332, [(94, 281474976710656)]),
    (4, 3333, [(94, 281474976710656)]),
    (4, 3335, [(94, 281474976710656)]),
    (4, 4332, [(94, 281474976710656)]),
    (4, 4333, [(94, 281474976710656)]),
    (4, 4698, [(94, 281474976710656)]),
    (4, 4699, [(94, 281474976710656)]),
    (4, 4707, [(46, 179522949192061), (57, 101952027518595)]),
    (4, 4975, [(94, 281474976710656)]),
    (4, 4978, [(46, 281474976710656)]),
    (4, 5221, [(93, 281474976710656)]),
    (4, 5222, [(93, 281474976710656)]),
    (4, 5223, [(93, 281474976710656)]),
    (4, 5224, [(47, 281474976710656)]),
    (4, 5225, [(93, 281474976710656)]),
    (4, 5226, [(47, 281474976710656)]),
    (4, 5227, [(47, 281474976710656)]),
    (4, 5228, [(47, 281474976710656)]),
    (4, 5254, [(58, 281474976710656)]),
    (4, 5255, [(58, 281474976710656)]),
    (4, 5256, [(58, 281474976710656)]),
    (4, 5257, [(58, 281474976710656)]),
    (4, 5260, [(58, 281474976710656)]),
    (4, 5261, [(58, 281474976710656)]),
    (4, 5264, [(58, 281474976710656)]),
    (4, 5269, [(58, 281474976710656)]),
    (4, 5270, [(58, 237015082333385), (67, 44459894377271)]),
    (4, 5273, [(58, 281474976710656)]),
    (4, 5276, [(58, 281474976710656)]),
    (4, 5309, [(38, 195888289805726), (52, 85586686904930)]),
    (4, 5315, [(38, 281474976710656)]),
    (4, 5746, [(38, 281474976710656)]),
    (4, 5956, [(38, 281474976710656)]),
    (4, 6173, [(93, 281474976710656)]),
    (4, 6174, [(33, 281474976710656)]),
    (4, 6176, [(47, 281474976710656)]),
    (4, 6178, [(33, 281474976710656)]),
    (4, 6179, [(47, 281474976710656)]),
    (4, 6190, [(58, 281474976710656)]),
    (4, 6191, [(58, 281474976710656)]),
    (4, 6192, [(58, 281474976710656)]),
    (4, 6195, [(58, 281474976710656)]),
    (4, 6197, [(58, 281474976710656)]),
    (4, 6205, [(38, 281474976710656)]),
    (4, 6226, [(38, 281474976710656)]),
    (4, 6227, [(38, 281474976710656)]),
    (4, 6442, [(38, 281474976710656)]),
    (4, 6570, [(38, 281474976710656)]),
    (4, 6634, [(93, 281474976710656)]),
    (4, 6635, [(93, 281474976710656)]),
    (4, 6636, [(47, 83196248463018), (93, 198278728247638)]),
    (4, 6655, [(58, 281474976710656)]),
    (4, 6656, [(58, 281474976710656)]),
    (4, 6657, [(58, 281474976710656)]),
    (4, 6658, [(58, 281474976710656)]),
    (4, 6662, [(58, 281474976710656)]),
    (4, 6999, [(93, 219924800419228), (94, 61550176291428)]),
    (4, 7000, [(33, 281474976710656)]),
    (4, 7001, [(33, 281474976710656)]),
    (4, 7002, [(47, 281474976710656)]),
    (4, 7011, [(58, 281474976710656)]),
    (4, 7012, [(58, 281474976710656)]),
    (4, 7013, [(58, 281474976710656)]),
    (4, 7014, [(58, 281474976710656)]),
    (4, 7317, [(33, 281474976710656)]),
    (4, 7318, [(33, 281474976710656)]),
    (4, 7319, [(47, 281474976710656)]),
    (4, 7328, [(58, 281474976710656)]),
    (4, 7329, [(58, 281474976710656)]),
    (4, 7330, [(58, 281474976710656)]),
    (4, 7345, [(38, 281474976710656)]),
    (4, 7503, [(47, 281474976710656)]),
    (4, 7504, [(33, 281474976710656)]),
    (4, 7507, [(58, 281474976710656)]),
    (4, 7517, [(38, 281474976710656)]),
    (4, 7518, [(38, 281474976710656)]),
    (4, 7938, [(92, 281474976710656)]),
    (4, 8890, [(45, 281474976710656)]),
    (4, 8891, [(45, 228381573643931), (59, 53093403066725)]),
    (4, 8908, [(33, 3339318842554), (94, 278135657868102)]),
    (4, 8911, [(33, 281474976710656)]),
    (4, 8915, [(58, 281474976710656)]),
    (4, 9045, [(82, 281474976710656)]),
    (4, 9046, [(82, 281474976710656)]),
    (4, 9545, [(58, 281474976710656)]),
    (4, 9610, [(82, 281474976710656)]),
    (4, 9879, [(45, 281474976710656)]),
    (4, 9881, [(45, 281474976710656)]),
    (4, 9931, [(47, 141895432231270), (58, 139579544479386)]),
    (4, 9932, [(58, 281474976710656)]),
    (4, 9937, [(58, 281474976710656)]),
    (4, 10212, [(82, 281474976710656)]),
    (4, 10213, [(82, 281474976710656)]),
    (4, 10214, [(82, 281474976710656)]),
    (4, 10215, [(82, 281474976710656)]),
    (4, 10216, [(82, 281474976710656)]),
    (4, 10808, [(52, 281474976710656)]),
    (4, 10809, [(52, 281474976710656)]),
    (4, 10812, [(52, 281474976710656)]),
    (4, 10853, [(25, 26342188221203), (52, 255132788489453)]),
    (4, 11228, [(42, 61583189139801), (47, 219891787570855)]),
    (4, 11234, [(58, 281474976710656)]),
    (4, 11235, [(58, 281474976710656)]),
    (4, 11239, [(58, 281474976710656)]),
    (4, 11358, [(82, 281474976710656)]),
    (4, 11360, [(82, 281474976710656)]),
    (4, 11629, [(52, 281474976710656)]),
    (4, 11764, [(33, 281474976710656)]),
    (4, 11767, [(33, 281474976710656)]),
    (4, 11768, [(58, 281474976710656)]),
    (4, 11771, [(58, 281474976710656)]),
    (4, 11836, [(82, 281474976710656)]),
    (4, 12057, [(42, 281474976710656)]),
    (4, 12060, [(58, 281474976710656)]),
    (4, 12155, [(42, 281474976710656)]),
    (4, 12157, [(58, 281474976710656)]),
    (4, 12159, [(58, 281474976710656)]),
    (4, 12285, [(42, 281474976710656)]),
    (4, 12287, [(58, 281474976710656)]),
    (4, 12356, [(58, 281474976710656)]),
    (4, 12357, [(58, 281474976710656)]),
    (4, 12359, [(58, 281474976710656)]),
    (4, 12433, [(82, 281474976710656)]),
    (4, 12630, [(42, 281474976710656)]),
    (4, 12633, [(58, 281474976710656)]),
    (4, 12714, [(42, 281474976710656)]),
    (4, 12716, [(58, 281474976710656)]),
    (4, 15183, [(57, 281474976710656)]),
    (4, 15539, [(64, 281474976710656)]),
    (4, 15737, [(64, 281474976710656)]),
    (4, 15997, [(57, 84758237071424), (66, 196716739639232)]),
    (4, 16362, [(64, 281474976710656)]),
    (4, 16608, [(64, 153226140971380), (83, 128248835739276)]),
    (4, 16677, [(64, 281474976710656)]),
    (4, 16678, [(64, 281474976710656)]),
    (4, 17395, [(32, 281474976710656)]),
    (4, 17396, [(32, 281474976710656)]),
    (4, 17397, [(32, 281474976710656)]),
    (4, 17493, [(32, 136621772623787), (92, 144853204086869)]),
    (4, 17494, [(32, 281474976710656)]),
    (4, 17495, [(32, 281474976710656)]),
    (4, 17646, [(32, 281474976710656)]),
    (4, 17756, [(32, 281474976710656)]),
    (4, 17757, [(32, 281474976710656)]),
    (4, 19225, [(94, 281474976710613)]),
    (4, 19226, [(21, 281474976710656)]),
    (4, 19227, [(36, 281474976710656)]),
    (4, 19229, [(36, 281474976710656)]),
    (4, 19232, [(21, 281474976710656)]),
    (4, 19265, [(68, 281474976710656)]),
    (4, 19268, [(68, 281474976710656)]),
    (4, 19298, [(48, 281474976710656)]),
    (4, 19301, [(48, 252121778948093), (94, 29353197762563)]),
    (4, 19302, [(48, 281474976710656)]),
    (4, 19305, [(48, 281474976710656)]),
    (4, 19376, [(44, 133768530074283), (54, 147706446636373)]),
    (4, 19832, [(43, 77349585310414), (53, 204125391400242)]),
    (4, 20627, [(44, 281474976710656)]),
    (4, 20634, [(44, 170850627360070), (90, 110624349350586)]),
    (4, 20962, [(21, 281474976710656)]),
    (4, 20964, [(36, 281474976710656)]),
    (4, 20965, [(36, 281474976710656)]),
    (4, 20981, [(48, 281474976710656)]),
    (4, 20990, [(48, 281474976710656)]),
    (4, 21008, [(44, 281474976710656)]),
    (4, 21009, [(44, 281474976710656)]),
    (4, 21010, [(44, 281474976710656)]),
    (4, 21011, [(44, 281474976710656)]),
    (4, 21023, [(44, 281474976710656)]),
    (4, 21226, [(53, 281474976710656)]),
    (4, 21534, [(44, 281474976710656)]),
    (4, 21535, [(44, 281474976710656)]),
    (4, 21582, [(53, 281474976710656)]),
    (4, 21583, [(53, 281474976710656)]),
    (4, 21584, [(53, 281474976710656)]),
    (4, 21650, [(36, 68433295895242), (94, 213041680815414)]),
    (4, 21653, [(36, 281474976710656)]),
    (4, 21672, [(68, 281474976710656)]),
    (4, 21674, [(59, 69585925325710), (68, 211889051384946)]),
    (4, 21683, [(44, 281474976710656)]),
    (4, 21685, [(44, 281474976710656)]),
    (4, 21692, [(44, 281474976710656)]),
    (4, 21959, [(44, 281474976710656)]),
    (4, 22007, [(36, 281474976710656)]),
    (4, 22008, [(21, 32285251011343), (36, 249189725699313)]),
    (4, 22009, [(48, 281474976710656)]),
    (4, 22011, [(59, 281474976710656)]),
    (4, 22135, [(93, 281474976710656)]),
    (4, 22149, [(48, 281474976710656)]),
    (4, 22151, [(48, 281474976710656)]),
    (4, 22152, [(48, 281474976710656)]),
    (4, 22168, [(68, 281474976710656)]),
    (4, 22169, [(48, 281474976710656)]),
    (4, 22172, [(48, 281474976710656)]),
    (4, 22179, [(68, 281474976710656)]),
    (4, 22180, [(48, 281474976710656)]),
    (4, 23417, [(48, 281474976710656)]),
    (4, 23418, [(48, 281474976710656)]),
    (4, 23419, [(48, 281474976710656)]),
    (4, 23701, [(48, 281474976710656)]),
    (4, 23702, [(48, 281474976710656)]),
    (4, 23708, [(59, 281474976710656)]),
    (4, 23937, [(48, 281474976710656)]),
    (4, 23939, [(48, 281474976710656)]),
    (4, 23940, [(48, 281474976710656)]),
    (4, 23950, [(68, 281474976710656)]),
    (4, 23951, [(48, 281474976710656)]),
    (4, 23960, [(68, 281474976710656)]),
    (4, 23961, [(59, 281474976710656)]),
    (4, 23965, [(48, 22225356816651), (59, 259249619894005)]),
    (4, 24465, [(48, 281474976710656)]),
    (4, 24466, [(48, 281474976710656)]),
    (4, 24467, [(48, 281474976710656)]),
    (4, 24471, [(48, 281474976710656)]),
    (4, 24473, [(59, 281474976710656)]),
    (4, 24693, [(79, 281474976710656)]),
    (4, 24808, [(48, 281474976710656)]),
    (4, 24809, [(48, 281474976710656)]),
    (4, 24907, [(79, 281474976710656)]),
    (4, 24962, [(79, 281474976710656)]),
    (4, 24996, [(48, 281474976710656)]),
    (4, 25023, [(68, 281474976710656)]),
    (4, 26477, [(93, 281474976710656)]),
    (4, 27033, [(62, 281474976710628)]),
    (4, 28713, [(62, 143909859038509), (71, 137565117672147)]),
    (4, 28747, [(62, 281474976710656)]),
    (4, 28761, [(87, 124959507678584), (92, 156515469032072)]),
    (4, 28764, [(87, 281474976710656)]),
    (4, 28944, [(62, 281474976710656)]),
    (4, 28947, [(62, 281474976710656)]),
    (4, 28971, [(87, 281474976710656)]),
    (4, 29495, [(62, 281474976710656)]),
    (4, 29519, [(87, 281474976710656)]),
    (4, 29615, [(87, 281474976710656)]),
    (4, 30053, [(53, 281474976710656)]),
    (4, 30056, [(53, 281474976710656)]),
    (4, 30231, [(53, 281474976710656)]),
    (4, 30235, [(53, 281474976710656)]),
    (4, 30238, [(53, 281474976710656)]),
    (4, 30316, [(53, 281474976710656)]),
    (4, 30319, [(53, 281474976710656)]),
    (4, 30396, [(53, 281474976710656)]),
    (4, 30580, [(53, 281474976710656)]),
    (4, 30621, [(53, 1914520656947), (62, 279560456053709)]),
    (4, 30623, [(53, 281474976710656)]),
    (4, 30690, [(53, 281474976710656)]),
    (4, 30692, [(53, 281474976710656)]),
    (4, 31329, [(77, 164453407129627), (94, 117021569581029)]),
    (4, 32322, [(26, 281474976710656)]),
    (4, 32323, [(26, 281474976710656)]),
    (4, 32324, [(26, 281474976710656)]),
    (4, 32325, [(26, 281474976710656)]),
    (4, 32326, [(26, 281474976710656)]),
    (4, 32327, [(26, 281474976710656)]),
    (4, 32336, [(27, 28534404494811), (74, 252940572215845)]),
    (4, 32338, [(27, 281474976710656)]),
    (4, 32339, [(27, 281474976710656)]),
    (4, 32340, [(27, 281474976710656)]),
    (4, 32653, [(53, 281474976710656)]),
    (4, 32654, [(53, 281474976710656)]),
    (4, 33723, [(26, 59614838812750), (27, 221860137897898)]),
    (4, 33724, [(26, 281474976710656)]),
    (4, 33725, [(26, 281474976710656)]),
    (4, 33726, [(26, 281474976710656)]),
    (4, 33727, [(26, 281474976710656)]),
    (4, 33728, [(26, 281474976710656)]),
    (4, 33729, [(26, 281474976710656)]),
    (4, 33730, [(20, 281474976710656)]),
    (4, 33734, [(27, 281474976710656)]),
    (4, 33735, [(27, 281474976710656)]),
    (4, 33736, [(27, 281474976710656)]),
    (4, 33737, [(27, 281474976710656)]),
    (4, 33738, [(27, 281474976710656)]),
    (4, 34467, [(20, 206005968109033), (26, 75469008601623)]),
    (4, 34468, [(26, 281474976710656)]),
    (4, 34469, [(20, 281474976710656)]),
    (4, 34470, [(26, 281474976710656)]),
    (4, 34474, [(27, 281474976710656)]),
    (4, 34475, [(27, 281474976710656)]),
    (4, 34476, [(27, 281474976710656)]),
    (4, 34831, [(26, 281474976710656)]),
    (4, 34832, [(26, 281474976710656)]),
    (4, 34833, [(26, 281474976710656)]),
    (4, 34834, [(20, 281474976710656)]),
    (4, 34835, [(27, 281474976710656)]),
    (4, 34836, [(27, 281474976710656)]),
    (4, 35755, [(82, 281474976710656)]),
    (4, 36420, [(82, 281474976710656)]),
    (4, 38006, [(37, 281474976710656)]),
    (4, 38540, [(37, 281474976710656)]),
    (4, 38905, [(37, 277850429511173), (51, 3624547199483)]),
    (4, 38906, [(37, 281474976710656)]),
    (4, 38907, [(37, 281474976710656)]),
    (4, 38908, [(37, 281474976710656)]),
    (4, 39040, [(37, 281474976710656)]),
    (4, 39041, [(37, 281474976710656)]),
    (4, 39042, [(37, 281474976710656)]),
    (4, 39829, [(82, 281474976710656)]),
    (4, 39831, [(82, 281474976710656)]),
    (4, 39835, [(82, 281474976710656)]),
    (4, 39840, [(82, 281474976710656)]),
    (4, 40056, [(82, 281474976710656)]),
    (4, 40291, [(82, 281474976710656)]),
    (4, 40742, [(82, 281474976710656)]),
    (4, 40979, [(66, 92383299107867), (73, 189091677602789)]),
    (4, 40980, [(66, 281474976710656)]),
    (4, 40981, [(66, 281474976710656)]),
    (4, 40982, [(66, 281474976710656)]),
    (4, 41967, [(66, 281474976710656)]),
    (4, 41968, [(66, 281474976710656)]),
    (4, 41969, [(66, 281474976710656)]),
    (4, 42372, [(66, 281474976710656)]),
    (4, 42373, [(66, 281474976710656)]),
    (4, 42601, [(66, 281474976710656)]),
    (4, 43430, [(26, 281474976710656)]),
    (4, 44611, [(26, 281474976710656)]),
    (4, 47406, [(82, 281474976710656)]),
    (4, 48054, [(79, 281474976710656)]),
    (4, 48055, [(79, 281474976710656)]),
    (4, 48229, [(79, 281474976710656)]),
    (4, 49801, [(74, 281474976710656)]),
    (4, 49802, [(74, 281474976710656)]),
    (4, 52261, [(26, 281474976710656)]),
]

def br_debt(types,regions,offsets,h,k):
    left,right=[],[]
    for v in types:
        x=[o for seq in offsets[v].values() for o in seq]
        y=[br_f(p) for p in regions[v]|{(0,0),v}]
        left.append(max(x)-min(y))
        right.append(max(y)-min(x))
    # For each possible left reach of the newly appended trigger, pack
    # all previous incompatible triggers at their allowed separations.
    budgets={}
    for r in set(left):
        span=max([0]+[r+s for s in right])
        best=[0]*(span+1)
        for d in range(1,span+1):
            sol=best[d-1]
            for j,s in enumerate(right):
                if k[j]<=d<=r+s:
                    sol=max(sol,best[d-k[j]]+h[j])
            best[d]=sol
        budgets[r]=best[-1]
    return [budgets[r] for r in left]

def br_charge(M,budget,h):
    ceiling=0
    for d,c in zip(budget,h):
        z=Fraction(d)/M
        assert 0<=z<1
        multiplier=1+z+z*z/(2*(1-z/3))
        cap=M*multiplier+Fraction(c,2)
        ceiling=max(ceiling,-(-cap.numerator//cap.denominator))
    return ceiling


def br_compute(types,regions,h):
    singles=[0]*7
    rows=[]
    seen=set()
    for i,u,count,policy in points:
        v=types[i]
        assert (i,u) not in seen
        seen.add((i,u))
        pack=br_fills(v,regions[v],u,count,policy)
        if pack is None:
            continue
        keys,values=br_pairs(pack)
        assert (pack[0]==0)==(i<7)
        if i<7:
            singles[i]=max(singles[i],int(values.sum()))
        else:
            rows.append((i,keys,values))
    base=sum(Fraction(c<<40,w) for c,w in zip(h,singles))
    crown=allocate(rows,h)
    print("tree and flat rounded up",-( -crown//1),-(-base//1),flush=True)
    return base+crown

def br_check():
    import json
    if not __debug__:
        raise RuntimeError("assertions required")
    L=Fraction("4.0025325217")
    C=Fraction("4.00253176")
    assert L*4191649<=1<<24
    me,ml=segment()
    print("segment",me,ml,flush=True)
    types,regions,off,h,k=windows(me,ml)
    print("prices",min(h),max(h),sum(h),flush=True)
    debt=br_debt(types,regions,off,h,k)
    M=br_compute(types,regions,h)
    N=br_charge(M,debt,h)
    print("M upper, debt upper, N",-(-M//1),max(debt),N,flush=True)
    assert Fraction(98,25)**2000 * Fraction(501,500)**20855 < C**2000
    assert (L/C)**2000 < Fraction(1+N,N)**20855
    print(json.dumps({"interval":["4.0025325217","4.5238"]}))

if __name__=="__main__":
    br_check()

