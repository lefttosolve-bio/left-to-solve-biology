# Individual Testing Optimality Below $2.984575d$ in Adaptive Group Testing

**Status:** Published preprint (Zenodo DOI: `10.5281/zenodo.25121706`, v2.0.0, December 12, 2026) proving minimax optimality of individual testing ($M(d,n) = n - 1$) throughout $d < n \le c\,d$ for every fixed $c < c_0 \approx 2.984575189282555$, together with explicit finite thresholds down to $d \ge 480$ at $2.85d$, $d \ge 920$ at $2.90d$, and $d \ge 6{,}500$ at $2.95d$. Submitted here as a research note while `Statements/group-testing-hu-hwang-wang-cutoff.lean` awaits maintainer review.

## 1. Main Theorems

Let $M(d,n)$ denote the minimum worst-case number of noiseless adaptive OR-pool tests required to identify exactly $d$ defectives among $n$ items ($0 < d < n$). Hu, Hwang, and Wang (1981) conjectured $M(d,n) = n - 1$ for all $d < n \le 3d$.

**Theorem 1 (Asymptotic cutoff $c_0 \approx 2.984575$).**
Let $p_0 \in (0, 1/2)$ be the unique real root of
$$
8p_0^3 - 24p_0^2 + 25p_0 - 4 = 0 \qquad (p_0 \approx 0.19368988430205509),
$$
and set (using binary logarithms)
$$
c_0 = 1 + \frac{-\log_2 p_0 - 1}{1 + \log_2(1 - p_0)} = 2.984575189282555\ldots.
$$
Then for every fixed $1 < c < c_0$ and all sufficiently large $d$, individual testing is minimax optimal: $M(d,n) = n - 1$ for every integer $n$ with $d < n \le c\,d$. At the conjectured boundary $n = 3d$,
$$
M(d, 3d) \ge 2.989366\,d - O(\sqrt{d \log(2d)}).
$$
Explicit certified finite thresholds include $n \le 2.98d$ for $d \ge 360{,}000{,}000$ (11 thresholds verified in the script below).

**Theorem 2 (Sharp finite-order thresholds via double tilt at the exact mode).**
Using two changes of probability law at the exact mode yields explicit finite thresholds for $M(d,n) = n - 1$:

| Range | Sufficient $d$ for $M(d,n) = n - 1$ |
| --- | ---: |
| $d < n \le 2.85d$ | $480$ |
| $d < n \le 2.90d$ | $920$ |
| $d < n \le 2.95d$ | $6{,}500$ |

**Theorem 3 (Sublinear-width protocols cannot achieve linear savings up to $3d$).**
Throughout the entire conjectured range $1 \le d < n \le 3d$, every adaptive testing tree of width at most $w$ (bounding at each query the undetermined previously touched labels plus newly touched labels) has worst-case height at least $n - O(n^{2/3} w^{1/3})$.

## 2. Proof Mechanism and Sharp Local Ceilings

When a positive pair is contracted inside the adversary tree, the proof assigns a new reference probability law to the remaining free label while untouched components absorb the defective-count shift. Tracking path factors, short/long returns, marked triples, six-label component words, and 10,457 small layer systems yields the exact cubic root $p_0$ and constant $c_0 \approx 2.984575$.

The paper also establishes sharp local ceilings for this proof architecture: under a unit charge on one positive triple with arbitrary exterior laws, three adaptive probes followed by finite disclosure force exact ceilings $2.9672750456129\ldots$ (projected spare) and $c_0$ (newly chosen spare). The unrestricted Hu–Hwang–Wang conjecture at $n = 3d$ remains open.

## 3. Exact Self-Contained Verification Script

The standalone Python 3 script below (standard library only, zero external dependencies, ~1–2 seconds runtime) verifies all rational-interval roots, adversary endpoint bounds, 326 local products, 25,000 multi-mark inequalities, 10,457 small layer systems, 42,075 interlacing comparisons, 21,073 admissible probes, all 27 depth-5 leaves on three triples, 11 finite thresholds, and 25 semantic negative controls.

```sh
python3 -W error -I -B verify_hhw_29846.py
```

```python
#!/usr/bin/env python3
"""Exact finite certificates for the 2.984575 adaptive group testing lower bound in main.tex. Python 3.9, standard library only."""
import ast
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations_with_replacement
from pathlib import Path


class Invalid(Exception):
    pass


def need(test, message):
    if not test:
        raise Invalid(message)


mutations = []


def reject(name, function):
    try:
        function()
    except Invalid:
        mutations.append(name)
        return
    raise Invalid(('mutation accepted', name))


def audit():
    entries = list(ast.walk(ast.parse(Path(__file__).read_text(encoding='utf-8'))))
    names = {'float', 'complex', 'eval', 'exec', '__import__'}
    counts = (sum(isinstance(t, ast.Assert) for t in entries),
              sum(isinstance(t, ast.Div) for t in entries),
              sum(isinstance(t, ast.Constant) and
                  type(t.value).__name__ in ('float', 'complex') for t in entries),
              sum(isinstance(t, ast.Call) and
                  (getattr(t.func, 'id', '') in names or
                   getattr(t.func, 'attr', '') in names) for t in entries))
    need(counts == (0, 0, 0, 0), 'syntax')
    print('AST', *counts)


def pop(x):
    return bin(x).count('1')


def bits(x):
    while x:
        b = x & -x
        yield b
        x -= b


def ln(x):
    need(1 <= x <= 2, 'log argument')
    t = Q(x-1, x+1)
    y = 2*sum(Q(t**(2*j+1), 2*j+1) for j in range(40))
    return y, y+Q(2*t**81, 81*(1-t*t))


LN = ln(2)
UNIT = 10**31


def log2(x):
    need(x > 0, 'log domain')
    x = Q(x)
    k = 0
    while x < 1:
        k -= 1
        x *= 2
    while x >= 2:
        k += 1
        x *= Q(1, 2)
    l, h = ln(x)
    return k+Q((l*UNIT)//LN[1], UNIT), k+Q(1+(h*UNIT)//LN[0], UNIT)


def enclose(x, lo, hi, name):
    need(lo < x[0] <= x[1] < hi, name)


def systems(n, sizes, repeats):
    edges = [e for e in range(1, 1 << n) if pop(e) in sizes]
    def visit(start, h, once, twice):
        yield h
        for i in range(start, len(edges)):
            e = edges[i]
            if e & twice:
                continue
            yield from visit(i+int(not repeats), h+(e,), once | e,
                             twice | (e & once))
    yield from visit(0, (), 0, 0)


def layers():
    def interlace(a, b):
        return (all(b[i]*a[i+1] <= b[i+1]*a[i] for i in range(len(a)-1))
                and all(b[i+1]*a[i+1] >= b[i+2]*a[i] for i in range(len(a)-2)))
    count = transitions = 0
    for n in range(1, 6):
        w = tuple(pop(i) for i in range(1 << n))
        weights = [197**i*803**(n-i) for i in range(n+1)]
        def mode(r):
            mass = [w*z for w, z in zip(weights, r)]
            peak = max(mass)
            need(sum(mass)**2 <= 16*n*peak**2, 'mode mass')
            return mass.index(peak)
        def ranks(h):
            r = [0]*(n+1)
            for i, j in enumerate(w):
                if all(i & e for e in h):
                    r[j] += 1
            return r
        for h in systems(n, range(1, n+1), False):
            r = ranks(h)
            j = mode(r)
            need(all(r[i]*r[i] >= r[i-1]*r[i+1] for i in range(1, n)), 'layer shape')
            for i in range(len(h)):
                parent = ranks(h[:i]+h[i+1:])
                need(interlace(parent, r), 'single addition')
                need(0 <= j-mode(parent) <= 1, 'mode motion')
                transitions += 1
            count += 1
    print('Small layer systems', count, 'interlacing comparisons', transitions)


# H is a sorted tuple of bit masks. A repeated pair counts twice.
@lru_cache(5000)
def profile(h):
    pairs = [e for e in h if pop(e) == 2]
    tris = [e for e in h if pop(e) == 3]
    need(len(pairs)+len(tris) == len(h), 'clause arity')
    degree = {}
    for e in h:
        for v in bits(e):
            degree[v] = degree.get(v, 0)+1
            need(degree[v] <= 2, 'incidence cap')
    around = {}
    components = {}
    premium = 0
    isolated = []
    while pairs:
        first = pairs.pop()
        support, size = first, 1
        while True:
            for j, e in enumerate(pairs):
                if e & support:
                    support |= pairs.pop(j)
                    size += 1
                    break
            else:
                break
        if pop(support) == size:
            premium += 100000
        else:
            need(pop(support) == size+1, 'path')
            free = sum(degree[v] == 1 for v in bits(support))
            premium += 50000*free
            if size == 1 and free == 2:
                isolated.append(first)
        for v in bits(support):
            around[v] = size
            components[v] = support
    waiting = []
    for e in tris:
        p = [v for v in bits(e) if v in around]
        loops = [around[v] for v in p if any(v != x and
                 components[v] == components[x] for x in p)]
        if len(p) == 3:
            premium += 27350 if not loops and all(around[v] == 1 for v in p) else 2884
        elif loops:
            premium += 10000 if loops[0] == 2 else 2884
        if len(p) == 2:
            waiting.append(e ^ p[0] ^ p[1])
    premium += 28500*sum(waiting.count(v) == 2 for v in set(waiting))
    need(0 <= premium <= 100000*len(h), 'charge range')
    return premium, tuple(isolated)


def high_check(h, query):
    # Select a response by structure and certify it at both ends.
    g = list(h)
    dd = dg = 0
    touched = [(v, [e for e in h if e & v]) for v in bits(query)]
    touched.sort(key=lambda z: -len(z[1]))
    x, incident = touched[0]
    name = ''
    if len(incident) == 2:
        dd = 1
        g = [e for e in h if not e & x]
        name = 'center'
    elif len(touched) == 1:
        dg = 1
        if incident and pop(incident[0]) == 2:
            dd = 1
            g = [e for e in h if not e & (incident[0] ^ x)]
        else:
            g = [e & ~x for e in h]
        name = 'singleton'
    elif len(touched) >= 3:
        g.append(sum(row[0] for row in touched[:3]))
        name = 'triple'
    elif not touched[1][1] and (not incident or pop(incident[0]) == 3):
        dg = 2
        g = [e & ~query for e in h]
        name = 'with free'
    elif len(incident) == 1 and (incident[0] & query) == query:
        g.remove(incident[0])
        g.append(query)
        name = 'inner pair'
    else:
        g.append(query)
        name = 'pair'
        if profile(tuple(sorted(g)))[0] > profile(h)[0]:
            need(all(inc and pop(inc[0]) == 3 for v, inc in touched), 'paid pair')
            dg = 2
            g = [e & ~query for e in h]
            first = [tuple(sorted(e & ~v for e in h)) for v, inc in touched]
            choices = [profile(mid)[0] for mid in first]
            need(min(choices) <= profile(h)[0]+100000, 'free first shrink')
            name = 'two shrinks'
    cost, _ = profile(h)
    post, iso = profile(tuple(sorted(g)))
    for e in iso:
        g.remove(e)
    left = list(h)
    inserted = 0
    for e in g:
        if e in left:
            left.remove(e)
        else:
            inserted += 1
    need(dd+len(iso)+inserted <= 5 and dg <= 2 and -6 <= len(g)-len(h) <= 1,
         'move sizes')
    for k in (Q(1, 2), Q(52, 100)):
        drift = len(h)-len(g)-dd-len(iso)+k*dg
        need(-1 <= drift <= Q(152, 100), 'interpolation drift')
    need(len(iso) <= 4, 'interrupted isolated pairs')
    # Integer upper bounds, z in millionths, k at least 0.503886.
    for z in (0, 368180):
        unit = 10**11
        net = 100000*(2000000+z)*dd
        net += ((1000000**2-503886*(1000000+z))*dg+9)//10
        net += unit*(len(g)+len(iso)-len(h)) + z*(post-cost)
        need(net <= unit, ('response', name, h, query, net))
    return name


def probes():
    nstates = moves = 0
    names = set()
    for n in range(1, 6):
        for h in systems(n, (2, 3), True):
            if profile(h)[1]:
                continue
            nstates += 1
            for test in range(1, 1 << n):
                if not any(test & e == e for e in h):
                    names.add(high_check(h, test))
                    moves += 1
    need(len(names) == 7, ('response coverage', sorted(names)))
    # The new pair could complete two opposite halves of D at once.
    need(high_check((7, 25, 34, 80), 4 | 8) == 'two shrinks', 'simultaneous case')
    print('Small states', nstates, 'admissible probes', moves)
    profile.cache_clear()


def trap():
    words = tuple(sum(1 << (j*3+v) for j, v in enumerate(t))
                  for t in product(range(3), repeat=3))
    hits = tuple(sum(1 << i for i, w in enumerate(words) if w & e)
                 for e in range(512))

    @lru_cache(1500)
    def choose(f, height):
        if pop(f) == 1:
            return f.bit_length()-1
        if pop(f) > 1 << height:
            return None
        for e in range(1, 512):
            a, b = f & ~hits[e], f & hits[e]
            if min(a, b) == 0 or max(pop(a), pop(b)) > 1 << (height-1):
                continue
            t = choose(a, height-1)
            if t is not None:
                u = choose(b, height-1)
                if u is not None:
                    return e, t, u
        return None

    def replay(tree, height):
        for i, w in enumerate(words):
            v, h = tree, height
            while isinstance(v, tuple):
                need(h > 0 and 0 < v[0] < 512, 'tree shape')
                v = v[2] if v[0] & w else v[1]
                h -= 1
            need(v == i, 'wrong support')

    tree = choose((1 << 27)-1, 5)
    need(tree is not None and len(words) > 16, 'trap')
    replay(tree, 5)
    reject('four tests', lambda: replay(tree, 4))
    reject('root exchange', lambda: replay((tree[0], tree[2], tree[1]), 5))
    reject('empty test', lambda: replay((0, tree[1], tree[2]), 5))
    choose.cache_clear()
    print('Three triples, exact depth five, all 27 leaves replayed, root mask', tree[0])


P = Q(193689884302055089, 10**18)
U = P+Q(1, 10**18)
p0 = Q(19368988, 10**8)
p1 = Q(19368989, 10**8)
Z = Q(368180, 10**6)
KLO = Q(503886, 10**6)
S, L, D, C = (Q(v, 100000) for v in (27350, 2884, 28500, 10000))


def root(lo, hi):
    def residual(p):
        return 8*(1-(1-p)**3)-4+p
    need(p0 < lo < hi < p1 and residual(lo) < 0 < residual(hi), 'root')


def values(lo, hi):
    a, A = -log2(hi)[1], -log2(lo)[0]
    b, B = -log2(1-lo)[1], -log2(1-hi)[0]
    return [(a, A), (b, B), (Q(1-B, A-1), Q(1-b, a-1)),
            (1+Q(a-1, 1-b), 1+Q(A-1, 1-B)), (a+2*b, A+2*B)]


def digits(x, n, scale=10**15):
    enclose(x, Q(n, scale), Q(n+1, scale), 'decimal')


def params():
    root(P, U)
    reject('root moved', lambda: root(U, 2*U-P))
    v = values(P, U)
    for x, n in zip(v, (2368179485542711, 310593273093712, 503886174431874,
                        2984575189282555, 2989366031730137)):
        digits(x, n)
    reject('overstated boundary', lambda: digits(v[4], 2989366031730138))
    need(v[0][0] > 2+Q(368179, 10**6) and v[0][1] < 2+Z, 'alpha')
    need(KLO < v[2][0] < v[2][1] < Q(51, 100), 'slope')
    need(log2(Q(2, 2-p1))[1] < Q(16, 100), 'pending pair')
    need(Q(69, 100) < LN[0] < LN[1] < Q(694, 1000), 'ln two')
    need(2 > Q(288, 100)*LN[1], 'quadratic')
    need(log2(26)[1]+Q(5, 100) < 5, 'small mark cap')
    need((1+Z)**2 < 2 and Q(51, 100)-1+Q(1, 4) < 0 and 2*Z < 1,
         'interpolation')
    need(6*(Q(1, 2)-Q(3, 2)*p1) > 1+p1, 'start')
    print('p in (0.193689884302055089, 0.193689884302055090)')
    print('c in (2.984575189282555, 2.984575189282556)')
    print('boundary in (2.989366031730137, 2.989366031730138)')


def branch(short=S, long=L, double=D, loop=C, alpha=Z, k=KLO):
    need(0 < long <= loop <= short < double and double+loop < Q(1, 2),
         'local prices')
    for z in (0, alpha):
        b = 1-k*(1+z)
        need(z*(3-double) <= 1 and z*Q(5, 2) <= 1, 'double')
        need(z*(Q(5, 2)+short-2*long) <= 1, 'shortening cut')
        need(z*(2+2*short) <= 1 and z*(2+short) <= 1, 'other cuts')
        need(z+b+Q(z, 2) <= 1, 'mate')
        need(0 <= b and b+z <= 1 and 2*b+z*(1+long) <= 1, 'two shrinks')
        need(z*Q(3, 2) <= 1, 'inner pair')


def price_tests():
    branch()
    reject('old double price', lambda: branch(double=Q(1, 8)))
    reject('underfunded double', lambda: branch(double=Q(28, 100)))
    reject('undercharged long arms', lambda: branch(long=Q(28, 1000)))
    reject('overcharged long arms', lambda: branch(long=Q(29, 1000)))
    reject('wrong slope', lambda: branch(k=Q(1, 2)))
    reject('raised short price', lambda: branch(short=Q(274, 1000)))
    reject('old interval at gold', lambda: branch(alpha=Q(388, 1000)))
    h = (7, 25, 34, 80)
    high_check(h, 4 | 8)
    # Two triples sharing a position, four occupied arms.
    for word in ('ssss', 'Lsss', 'LLss', 'LsLs', 'LLLs', 'LLLL'):
        h = [7, 25]
        nxt = 32
        for v, letter in zip((2, 4, 8, 16), word):
            h.append(v | nxt)
            if letter == 'L':
                h.extend((7*nxt, 10*nxt, 20*nxt))
                nxt *= 16
            nxt *= 2
        h = tuple(sorted(h))
        price, iso = profile(h)
        after, new = profile(tuple(e for e in h if not e & 1))
        need(not iso and after-price == 200000-28500 and
             len(new) == 4-word.count('L'), 'fan')
        high_check(h, 1)
    # End-to-end checks on the two binding changes.
    h = (7, 56, 65, 72, 130, 260, 528, 1056)
    need(profile(tuple(e for e in h if not e & 1))[0]-profile(h)[0] ==
         150000+27350-2*2884, 'two full premiums')
    high_check(h, 1)
    h = (7, 25, 34, 72, 144, 1792)
    need(profile(tuple(e & ~(4+256) for e in h))[0]-profile(h)[0] ==
         100000+2884, 'long third arm')
    high_check(h, 4+256)
    for h in [(7, 10, 12, 49, 80, 96), (7, 11), (3, 3),
              (3, 6, 12, 24, 48, 96, 192), (7, 25, 10, 224)]:
        for test in range(1, 1 << max(h).bit_length()):
            if not any(e & test == e for e in h):
                high_check(tuple(sorted(h)), test)
    print('Adversary endpoint bounds, six fans, cuts and simultaneous changes checked')


# Factors and upper probabilities in millionths.
PORT = {'0': (1000000, 806311), 'N': (951570, 592910),
        'P': (794960, 446386), 'B': (811000, 446386),
        'E': (862790, 628900), '2': (946440, 697400),
        '3': (880000, 557470), '4': (891040, 620610),
        'I': (884000, 557470), 'J': (887000, 571360),
        '5': (907890, 648170)}


def paths(table, normal=1072200, weak=1007380, ret=1025800):
    p, r = p0, 1-p0
    z = Q(368179, 10**6)
    scale = 10**6
    f = {i: Q(row[0], scale) for i, row in table.items()}
    q = {i: Q(row[1], scale) for i, row in table.items()}
    gains = [Q(i, scale) for i in (normal, weak, ret)]
    for gain, price in zip(gains, (S, L, C)):
        need(log2(gain)[1] < z*price, 'premium multiplier')
    w = [1, 2*(1-r*r)]
    for _ in range(5):
        w.append(2*p*w[-1]+4*p*r*w[-2])
    need(2*p+4*p*r > 1 and w[4] > w[5] > Q(82426, 100000)
         and min(w[4:]) > Q(82426, 100000), 'path induction')
    need(min(w[2:]) > 4*p1, 'separate path and cycle')
    need(2*(1-r**3) >= f['N'] and r <= q['0'], 'plain ports')
    need(f['P']**2 <= p*(2-p)**2, 'pendant')
    need(f['B']*f['E'] <= w[1] and f['3']*f['4'] <= w[3]
         and f['I']*f['J'] <= w[3], 'bridge allocation')
    for length, names in ((2, '2'), (3, '3I'), (5, '5')):
        if length != 3:
            need(f[names]**2 <= w[length], 'symmetric port')
        for i in names:
            need(4*p1*f[i]**2 <= w[length]**2, 'one free end')
    def step(y):
        return Q(r*(1-y), 1-r*y)
    n = Q(r*(1-r*r), 1-r**3)
    a, b = [r], [n]
    for _ in range(5):
        a.append(step(a[-1]))
        b.append(step(b[-1]))
    c = Q(r, 1+r)
    h = Q(r*(1-c*c), p+r*(1-c*c))
    for i, y in [('N', n), ('P', a[1]), ('B', a[1]), ('E', b[1]),
                 ('2', a[2]), ('3', a[3]), ('4', b[3]), ('I', a[3]),
                 ('J', step(step(step(h))))]:
        need(y <= q[i], ('path miss', i))
    low = Q(59, 100)
    need(low <= step(q['5']) and step(low) <= q['5'] and
         low <= min(a[4], b[4]) <= max(a[4], b[4]) <= q['5'], 'path stability')
    # Conditional probability of two zeros on a return of length i>=4.
    # P_i/P_(i-4) is bounded below by the smaller of the ratios for i=4,5.
    bound = Q(460, 1000)
    need(all(16*r*r*p*p*w[i-4] < bound*w[i] for i in (4, 5)),
         'long return')
    count = 0
    for row in combinations_with_replacement(table, 3):
        key = sorted(row)
        if key in [sorted(x) for x in ('000', 'PPP', 'PP3', 'PP4')]:
            continue
        gain = (gains[0] if set(row) <= set('PBE') else
                1 if set(row) & set('0N') else gains[1])
        i, j, k = row
        need(2*gain*f[i]*f[j]*f[k]*(1-q[i]*q[j]*q[k]) > 1,
             ('three positions', row))
        count += 1
    for i in table:
        for j, mass, miss in [(1, w[1], 0), (2, w[2], Q(4*r*r*p, w[2])),
                              (3, w[3], Q(8*r*r*p*p, w[3])), (4, w[5], bound)]:
            gain = gains[2] if i in '0N' and j == 2 else gains[1]
            need(2*gain*f[i]*mass*(1-q[i]*miss) > 1, ('return', i, j))
            count += 1
    return count


def port_checks():
    n = paths(PORT)
    reject('wrong bridge', lambda: paths(dict(PORT, J=(888000, 571360))))
    reject('lost short premium', lambda: paths(PORT, normal=1000000))
    reject('lost long premium', lambda: paths(PORT, weak=1000000))
    reject('ordinary price for two-edge return', lambda: paths(PORT, ret=1007380))
    print('Path factors, short and long returns, local products', n)


def pos(x):
    return max(0, x)


def derivative(lo, hi, star):
    # Interval for (d/dq) d(log G + bonus)/d(log odds).
    a, b = lo, hi
    h, H = a*(1-b), b*(1-a)
    if star:
        x, y = Q(1-b, 2-b), Q(1-a, 2-a)
        m = Q(6, (2-a)**2*(1-x**3))-Q(9*b*y*y, (2-b)**3*(1-y**3)**2)
        M = Q(6, (2-b)**2*(1-y**3))-Q(9*a*x*x, (2-a)**3*(1-x**3)**2)
        def extra(q):
            return Q(1-2*q, 5)-pos(q-Q(1, 2))+2*pos(Q(18, 100)-q)
        second = -Q(2, 5)-int(a >= Q(1, 2))-2*int(b <= Q(18, 100))
    else:
        m = Q(9-6*b, (3-3*a+a*a)**2)
        M = Q(9-6*a, (3-3*b+b*b)**2)
        A = [Q(1-2*i, 4-j) for i in (a, b) for j in (a, b)]
        m += min(A)+Q(h, (4-a)**2)
        M += max(A)+Q(H, (4-b)**2)
        def extra(q):
            return 2*pos(Q(18, 100)-q)-2*pos(q-Q(1, 5))
        second = -2*int(b <= Q(18, 100) or a >= Q(1, 5))
    tmp = [(1-2*i)*extra(j) for i in (a, b) for j in (a, b)]
    zz = [k*t for k in LN for t in (min(tmp)+second*H, max(tmp)+second*h)]
    return m+min(zz), M+max(zz)


def upper_log(x):
    # Upper bound on -log2(1-x) for x <= 1/4.
    return Q(sum(Q(x**i, i) for i in range(1, 8))+Q(x**8, 8*(1-x)), LN[0])


def upper_w(a, b):
    h = pos(Q(18, 100)-b)**2
    t = upper_log(Q(b, 4))-pos(a-Q(1, 5))**2-h
    s = Q(b*(1-a), 5)-Q(2, 1000)-Q(pos(a-Q(1, 2))**2, 2)-h
    return t, s


def quad(q, linear, reward):
    c = Q(288, 100)
    x = min(q, pos(Q(1, 2)-Q(linear, 2*c)))
    need(c*(x-Q(1, 2))**2+linear*x >= reward, ('split', x, reward))


def rates():
    def means(q):
        t = Q(1-q, 2-q)
        return (Q(3, 3-3*q+q*q)-1, Q(3*q, (2-q)*(1-t**3)))
    for q, bound in ((Q(27, 1000), Q(4, 100)), (Q(88, 100), Q(85, 100))):
        mt, ms = means(q)
        a, b = means(bound)
        t = mt+q*(1-q)*(Q(1, 4-q)+2*LN[1]*(pos(Q(18, 100)-q)-pos(q-Q(1, 5))))
        s = ms+q*(1-q)*LN[1]*(Q(1-2*q, 5)+2*pos(Q(18, 100)-q)-pos(q-Q(1, 2)))
        need((t < a and s < b) if q < bound else (t > a and s > b), 'tails')
    need(665*6*LN[1] < 2800, 'harmonic allowance')
    checks = 0
    for i in range(1000):
        a, b = Q(i, 1000), Q(i+1, 1000)
        for star in (False, True):
            lo, hi = derivative(a, b, star)
            need(1 <= lo <= hi <= 10, ('curvature', i, star))
        t, s = upper_w(a, b)
        if b <= Q(4, 100) or a >= Q(85, 100):
            need(max(t, s) < 0, 'cap at ends')
        # All current saddle parameters lie in the next interval.
        b = min(1, b+Q(1, 1000))
        t, s = upper_w(a, b)
        r = 1-a
        n = Q(r*(1+r), 1+r+r*r)
        two = Q(r*r, 1+r+r*r)
        v = Q(r, 1+r)
        out = Q(v, 1-v**3)
        inside = Q(v-v**3, 1-v**3)
        need(two <= out and v*v <= v-v**3, 'categories')
        quad(two, 0, t)
        quad(inside, 0, s)
        need(s <= Q(a, 4*LN[1]), 'pendant contraction')
        delta = Q(Q(a, 2)+Q(a*a, 8), LN[1])
        for j in range(2, 7):
            for singles in range(j+1):
                q = n**singles*out**(j-singles)
                quad(q, singles*delta-int(j == 6), j*max(t, s))
                checks += 1
    reject('unpaid second mark', lambda: quad(Q(36, 100), 0, Q(14, 100)))
    reject('private continuation without miss bound',
           lambda: quad(Q(1, 4), -1, Q(1, 2)))
    need(Q(1, LN[0]*3) < Q(1, 2), 'variation')
    need(Q(18, 1200-6) < Q(16, 1000) and Q(1, LN[0]*Q(1, 100)*Q(99, 100)) < 146,
         'move curvature')
    need(Q(146*9, 2)*Q(1200, 1194) < 665, 'loss constant')
    need(Q(27-1-16, 1000) >= Q(1, 100) and
         Q(880+1+16, 1000) <= Q(9, 10), 'price interval')
    need(10 < 100*LN[0]*p0*(1-p1), 'global curvature')
    need(6*1000+2 < 7*1000, 'bin count')
    print('Two price derivatives on 1000 intervals, multi-mark inequalities', checks)


def components():
    def check(words, n, h, target):
        need(len(words) == len(set(words)) and all(all(x & e for e in h)
             for x in words), 'word set')
        rank = [sum(pop(x) == i for x in words) for i in range(n+1)]
        need(rank == target, 'component polynomial')
        return rank
    h = [7, 9, 18, 36]
    words = [x for x in range(64) if all(x & e for e in h)]
    ranks = [0, 0, 0, 7, 12, 6, 1]
    check(words, 6, h, ranks)
    reject('bad star polynomial', lambda: check(words, 6, h, ranks[:-1]+[2]))
    check(list(range(1, 8)), 3, [7], [0, 3, 3, 1])
    for s in range(1, 64):
        if any(s & e == e for e in h):
            continue
        miss = [x for x in words if not x & s]
        if pop(s) == 1 and s & 56:
            mate = s >> 3
            need(all(x & mate for x in miss), 'forced inner')
            free = [e for e in h[1:] if not e & mate]
            need(len(miss) == 9 and all(all(x & e for e in free)
                 for x in miss), 'two residual pairs')
    t = Q(1-p0, 2-p0)
    a = 2*(p0*(2-p0))
    norm = 2*a**3*(1-t**3)
    t1 = Q(1-p1, 2-p1)
    a1 = 2*(p1*(2-p1))
    norm1 = 2*a1**3*(1-t1**3)
    star = Q(p0*(1-p1), 5)-Q(2, 1000)
    need(log2(norm)[0]+Q(368179, 10**6)*(Q(3, 2)+S)+star > 0, 'star bonus')
    need(log2(norm1)[1]+Z*(Q(3, 2)+S) < 0, 'star deficit')
    need(Q(p1*(1-p0), 4-p1) < Q(1, 20) and
         0 < p0*(1-p1)*LN[0]*Q(1-2*p1, 5) < p1*LN[1]*Q(1, 5) < Q(1, 20),
         'stopping shifts')
    need(Q(3, 3-3*p1+p1*p1)-1 < 1 and
         Q(3*p1, (2-p1)*(1-t**3)) < 1, 'means')
    need(Q(p0, 1-p0)*Q(18, 100) > Q(1, 100) and Q(23, 15)*p1 < 1-p1,
         'layer extension slack')
    need(2+4*Q(16, 100)+2500+8100 < 11000 and
         6+Z+11000 < 12000, 'finite losses')
    print('Marked triple and six-label component words and counting factors checked')


def negentropy(q):
    need(0 < q < 1, 'interior probability')
    return 1+q*log2(q)[1]+(1-q)*log2(1-q)[1]


def mask_law(p, miss):
    r = 1-p
    n = Q(r+r*r, 1+r+r*r)
    m = Q(r*r, 1+r+r*r)
    t = Q(n-miss, n*(1-miss))
    x = Q(Q(1, 2)-t*n, r)
    y = Q(Q(1, 4)-t*m, r*r)
    need(0 < y < x < 1-t < 1, 'mask signs')
    return (t*(1-miss), Q(y*(1-miss), 1-n),
            Q((x-y)*(1-miss), 1-n), Q((1-t-x)*(1-miss), 1-n))


MASKS = (1, 0, 4, 6)


def replay_masks(p, miss, law, masks=MASKS):
    r = 1-p
    need(sum(law) == 1 and min(law) > 0, 'mask law')
    totals = [0]*4
    rows = []
    for m, prob in zip(masks, law):
        cells = [set() for _ in range(4)]
        row = [0]*4
        for assignment in range(1, 8):
            hit = assignment | m
            j = 0 if not hit & 1 else 1 if hit & 2 else 2 if not hit & 4 else 3
            cells[j].add(assignment)
            mass = Q(p**pop(assignment)*r**(3-pop(assignment)), 1-r**3)
            totals[j] += prob*mass
            row[j] += mass
        need(cells[0] == (set() if m & 1 else {2, 4, 6}), 'remaining pair')
        for cell in cells[1:]:
            if cell:
                high = low = next(iter(cell))
                for x in cell:
                    high |= x
                    low &= x
                need(low > 0 and len(cell) == 1 << pop(high ^ low),
                     'unresolved positive')
        rows.append(row)
    need(totals == [miss, Q(1-miss, 2), Q(1-miss, 4), Q(1-miss, 4)],
         'balanced continuations')
    if miss == Q(2-p, 4-p):
        gain = Q(4, 4-p)
        need([Q(4*totals[0], 2-p), 4*totals[1], 8*totals[2],
              8*totals[3]] == [gain]*4, 'equal columns')
    # Partition each conditional mask law using disjoint binary codewords.
    # One-hot indices within a row can carry a different group for every leaf.
    length = 2**14
    for j in range(1, 4):
        used = 0
        for k in range(4):
            w = Q(law[k]*rows[k][j], totals[j])
            groups = -((-(length-4)*w)//1)
            need(not w or (groups >= 1 and w*length*999 <= groups*1000),
                 'fair code approximation')
            used += groups
        need(used <= length, 'code space')


def limiting_root(lo, hi):
    def f(p):
        a, b = log2(4*(1-(1-p)**3)-1)
        v = Q(p, 2-p)
        return a+v, b+v
    need(f(lo)[1] < 0 < f(hi)[0], 'old threshold')


def barriers():
    old = Q(196777320036737985, 10**18)
    end = old+Q(1, 10**18)
    limiting_root(old, end)
    digits(values(old, end)[3], 29672750456129, 10**13)
    need(Q(2-Q(1, 5), 4-Q(1, 5)) > Q(47, 100) and
         Q(2, 3)-Q(47, 100) < Q(56, 100)*Q(2, 3)*Q(53, 100) and
         Q(56, 300) < Q(1, 2)-Q(5, 16), 'uniform mask margin')
    # 2^(1/9) < 53/47.
    need(2*47**9 < 53**9, 'ordinary optimizer')
    gl = Q(19098300562505257, 10**17)
    gu = gl+Q(1, 10**17)
    need(8*gl*(1-gl)**2 < 1 < 8*gu*(1-gu)**2, 'golden root')
    zg = -log2(gu)[1]-2
    need(zg*(3-Q(1, 8)) > 1 and zg*(Q(5, 2)+Q(1, 3)) > 1,
         'old prices at the golden point')
    vtest = Q(809, 1000)
    need(vtest**3+2*vtest**2-vtest-1 > 0 and 4*vtest > 1, 'free debit ceiling')
    need(Q(288, 100)*Q(1, 6)**2 > -log2(Q(19, 20))[0], 'two-position price')
    need(log2(Q(1000, 999))[1] < Q(2, 1000) and
         Q(2**14, 2**14-4) < Q(1000, 999), 'finite disclosure')
    omega = (-1-log2(1-(1-gu)**3)[1], -1-log2(1-(1-gl)**3)[0])
    boost = (-log2(1-Q(gl, 4))[1], -log2(1-Q(gu, 4))[0])
    ordinary = (Q(51820925679, 10**12), Q(51820925680, 10**12))
    # Invert the monotone transform by bracketing 2^-v.
    left, right = Q(929, 1000), Q(930, 1000)
    vl, vu = Q(gl, 2-gl), Q(gu, 2-gu)
    for _ in range(36):
        mid = Q(left+right, 2)
        a, b = log2(mid)
        if b < -vu:
            left = mid
        else:
            right = mid
    need(log2(left)[1] < -vu <= -vl < log2(right)[0], 'exponential bracket')
    enclose((1-log2(1+right)[1], 1-log2(1+left)[0]), *ordinary, 'ordinary gain')
    digits(omega, 87759427110, 10**12)
    digits(boost, 70581275331, 10**12)
    digits((omega[0]-boost[1], omega[1]-boost[0]), 17178151779, 10**12)
    need(omega[0]-ordinary[1] > Q(359385014, 10**10) and
         omega[1]-ordinary[0] < Q(359385015, 10**10), 'old gap')
    r = 1-gu
    n = Q(r+r*r, 1+r+r*r)
    R = 1-gl
    N = Q(R+R*R, 1+R+R*R)
    need(n*r < N*R < Q(1, 2) and negentropy(n*r)+vu*N*R < Q(51825, 10**6)
         and negentropy(n*n)+2*vu*N*N < Q(138, 1000), 'golden tests')
    for p in (P, U, gl, gu, old, Q(1, 10), Q(1, 5)):
        for miss in (Q(2-p, 4-p), Q(481, 1000), Q(47, 100), Q(1, 2)):
            replay_masks(p, miss, mask_law(p, miss))
    m = Q(2-gl, 4-gl)
    law = mask_law(gl, m)
    reject('mask flipped', lambda: replay_masks(gl, m, law, (1, 0, 6, 4)))
    reject('posterior interchanged', lambda: replay_masks(gl, m, law[::-1]))
    reject('unbalanced branch', lambda: replay_masks(gl, Q(1, 2), law))
    print('Golden probes, two sharp local ceilings, 28 mask trees and finite codes checked')


ROWS = [('2.967275', 70000000, 1000),
        ('2.97', 85000000, 1000),
        ('2.975', 140000000, 1000),
        ('2.98', 360000000, 1050),
        ('2.982', 850000000, 1600),
        ('2.983', 1900000000, 2300),
        ('2.984', 11000000000, 5400),
        ('2.9845', 570000000000, 36000),
        ('2.98457', 140000000000000, 510000),
        ('2.984575', 125000000000000000, 14000000),
        ('2.98457518', 60000000000000000000, 285000000)]


def threshold(c, d, k):
    need(d >= 1 and k >= 1000 and 1 < c < 3, 'parameters')
    gap = 1-Q(503886174431875, 10**15)*(c-1)-Q(2, 3*k)
    need(d*gap >= (12000+7*k)*log2(4*d+2)[1] and
         d*gap*LN[0] > 12000+7*k, 'finite guarantee')


def main():
    audit()
    params()
    price_tests()
    port_checks()
    components()
    rates()
    layers()
    probes()
    trap()
    barriers()
    for c, d, k in ROWS:
        threshold(Q(c), d, k)
    reject('threshold lowered', lambda: threshold(Q('2.98'), 300000000, 1050))
    reject('too few bins', lambda: threshold(Q('2.98'), 360000000, 999))
    reject('unsupported endpoint', lambda: threshold(Q('2.984576'), 10**25, 10**9))
    print('Finite thresholds verified', len(ROWS))
    need(len(mutations) == len(set(mutations)) >= 10, 'controls')
    print('Semantic negative controls rejected', len(mutations))
    print('PASS')


if __name__ == '__main__':
    main()
```
