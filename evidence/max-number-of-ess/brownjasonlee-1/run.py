"""A support certificate for an explicit symmetric partnership game.

Public local data and the one-charge construction are due to TanmayPatil-1,
Left to Solve #20945. See README.md for provenance and proofs. The test for a
singleton is per row at both endpoints. No potential-range cutoff is used.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
import json

if not __debug__:
    raise RuntimeError("Assertions are required")

L = 10**30
K = 10**17
T = 10**120
COPIES = 3682
TARGET = 22799
S = (18*L + 10)*COPIES
WINDOW = L*10**12
ERROR = 10**4
N = 54*COPIES
TYPES = (0,1,2,3,4,5,5,6,7,8,8,9,10,10,10,11,11,11)
DELTA = (614,74,-454,-298,74)
QUOTA = (2,3,3,3,3)
MARK = {0:(2,1), 2:(3,1), 6:(2,6), 7:(2,36)}
# Each row is mask, three linear coefficients, three pair corrections.
DATA = (
    (7,0,-45630,-28454,-37830,-28410,-27480),
    (7,0,-45630,-35462,-37830,-35730,-34800),
    (11,-913,-46309,-46309,-36660,1099,2614),
    (11,46309,0,-35744,-36844,-34354,-35029),
    (13,46309,9827,-36788,-39334,-39574,-39499),
    (14,37736,46309,0,-45454,-46309,-46309),
    (21,-1118,-11294,-46309,-11171,-38299,-10286),
    (21,-866,46309,-46309,45424,-39559,46309),
    (22,-46309,-37293,-46309,-42120,-42585,-41730),
    (25,46309,-36284,38,-37009,-39454,-37684),
    (26,46271,8403,46309,-45649,-46114,-45649),
    (28,46309,0,37906,-46309,-44794,-45649),
)
ROWS = [tuple(i for i in range(5) if mask >> i & 1) for mask,*_ in DATA]
CELLS = [(c,i) for c,t in enumerate(TYPES) for i in ROWS[t]]
MULT = Counter(TYPES)
HEIGHT = [L + 10*(t == 9) for t in range(12)]
ROW_MASS = [L*q + 4*L//5 + a for q,a in zip(QUOTA, DELTA)]
SHARED = (2*TARGET + 1)*(L//10)
F, Q, Z = {}, {}, {}
for t, rows in enumerate(ROWS):
    r,w = MARK.get(t, (-1,0))
    for a,u in zip(rows, DATA[t][1:4]):
        Z[t,a] = int(a == r)
        Q[t,a,a] = w*K*Z[t,a]
        F[t,a] = u*L - (L//10)*Q[t,a,a]
    for (a,b),h in zip(combinations(rows,2), DATA[t][4:]):
        Q[t,a,b] = Q[t,b,a] = -L-h


def payoff(i, j):
    """One exact integer matrix entry, indexed from zero."""
    assert 0 <= i < N and 0 <= j < N
    c,a = CELLS[i % 54]
    d,b = CELLS[j % 54]
    t,u = TYPES[c], TYPES[d]
    same = i//54 == j//54
    h = int(same and c == d) + int(same and a == b and a != 4) + Z[t,a]*Z[u,b]
    def dot(t, a):
        return HEIGHT[t] + (ROW_MASS[a] if a < 4 else 0) + Z[t,a]*SHARED
    norm = COPIES*(sum(HEIGHT[x]**2 for x in TYPES)
                   + sum(x*x for x in ROW_MASS[:4])) + SHARED**2
    quadratic = Q[t,a,b] if same and c == d else 0
    return (S*S*quadratic + S*(F[t,a]+F[u,b])
            - T*(S*S*h - S*(dot(t,a)+dot(u,b)) + norm))


def shapes():
    """Pruefer codes of all 5-row trees. Orient in removal order."""
    for code in product(range(5), repeat=3):
        rem, edges = set(range(5)), []
        for j,parent in enumerate(code):
            a = min(rem.difference(code[j:]))
            rem.remove(a)
            edges.append((a,parent))
        edges.append(tuple(sorted(rem)))
        yield tuple(edges)


def frames():
    for tree in shapes():
        choices = [[t for t,rs in enumerate(ROWS) if a in rs and b in rs]
                   for a,b in tree]
        for colors in product(*choices):
            left = MULT.copy()
            weight = 1
            for t in colors:
                weight *= left[t]
                left[t] -= 1
            if not weight:
                continue
            edges = tuple((t,a,b) for t,(a,b) in zip(colors, tree))
            for special in (ROWS[9] if left[9] else (None,)):
                free = tuple(t for t in left.elements() if t != 9)
                yield edges, special, free, weight


def potentials(edges, loads, mu):
    v = [0]*5
    for t,a,b in reversed(edges):
        val = loads[t,a,b]
        v[a] = v[b] + val[b] - val[a] + mu*(Z[t,a]-Z[t,b])
    return v


def gradient(t, x):
    return {a:F[t,a] + sum(Q[t,a,b]*mass for b,mass in x.items())
            for a in ROWS[t]}


def solve(edges, special, j, old, tau, external):
    """Local masses. j and old identify an inserted cell, if any."""
    need = [4*L//5 + d - 10*(special == i) for i,d in enumerate(DELTA)]
    loads = {}
    shifted = j is not None
    if shifted:
        new = MARK[j][0]
        need[new] -= tau
        if old is not None:
            need[old] += tau
    charge = tau
    for t,a,b in edges:
        x = need[a]
        y = HEIGHT[t] - x - tau*(t == j)
        if min(x,y) < L//20:
            return None
        need[b] -= y
        mass = {a:x, b:y}
        if t == j:
            assert new not in mass
            mass[new] = tau
        charge += Z[t,a]*x + Z[t,b]*y
        loads[t,a,b] = gradient(t,mass)
    assert need[b] == 0
    if old is not None:
        assert min(tau,L-tau) >= L//20
        loads[j,old,old] = gradient(j,{old:L-tau,new:tau})
    mu = external
    if shifted:
        p = potentials(edges,loads,0)
        key, = [k for k in loads if k[0] == j]
        a = key[1]
        mu = loads[key][new] - loads[key][a] + p[new] - p[a]
        if abs(mu) > WINDOW:
            return None
    v = potentials(edges,loads,mu)
    for (t,a,b),values in loads.items():
        score = {r:values[r]+v[r]-mu*Z[t,r] for r in ROWS[t]}
        if score[b] != score[a] or (t == j and score[new] != score[a]):
            return None
        for r in ROWS[t]:
            if r in (a,b) or (t == j and r == new):
                continue
            if score[r] >= score[a]:
                return None
    return v, mu, charge

@lru_cache(None)
def singleton(t, a):
    return gradient(t,{a:HEIGHT[t]})


def allowed(t, a, ends):
    g = singleton(t,a)
    for v,mu,_ in ends:
        baseline = g[a] + v[a] - mu*Z[t,a]
        for r in ROWS[t]:
            if r != a and g[r]+v[r]-mu*Z[t,r] >= baseline:
                return False
    return True


def options(edges, free):
    yield None,None
    split = {t:(a,b) for t,a,b in edges if t in MARK}
    for t,(r,_) in MARK.items():
        if t in free:
            for a in ROWS[t]:
                if a != r:
                    yield t,a
        elif r not in split[t]:
            yield t,None


def groups():
    for edges,special,free,weight in frames():
        for j,old in options(edges,free):
            q = list(QUOTA)
            if special is not None:
                q[special] -= 1
            if old is not None:
                q[old] -= 1
            if j is None:
                ends = [solve(edges,special,j,old,0,sign*WINDOW) for sign in (-1,1)]
            else:
                ends = [solve(edges,special,j,old,L//10+sign*ERROR*COPIES,0)
                        for sign in (-1,1)]
            if not all(ends):
                continue
            if j is not None:
                # Charge slope exactly +1 on the unique extra cycle.
                if ends[1][2] - ends[0][2] != 2*ERROR*COPIES:
                    continue
            offset = ends[0][2] - (L//10-ERROR*COPIES if j is not None else 0)
            degree = (offset+L//10)//(L//5)
            assert abs(offset - degree*(L//5)) <= ERROR
            if special is not None and not allowed(9,special,ends):
                continue
            remaining = tuple(t for t in free if t != j)
            menus = {t:tuple((a,5*Z[t,a]) for a in ROWS[t] if allowed(t,a,ends))
                     for t in set(remaining)}
            if not all(menus.values()):
                continue
            yield (edges, special, j, old, remaining, tuple(menus[t] for t in remaining),
                   tuple(q), degree, weight)


@lru_cache(maxsize=100000)
def polynomial(menus, q):
    if not menus:
        return () if any(q) else ((0,1),)
    answer = Counter()
    for a,charge in menus[0]:
        if q[a] > 0:
            q1 = list(q)
            q1[a] -= 1
            for d,v in polynomial(menus[1:],tuple(q1)):
                answer[d+charge] += v
    return tuple(answer.items())


def histograms():
    tables = [Counter(), Counter()]
    for _,_,j,_,_,menus,q,d,mult in groups():
        for a,ways in polynomial(menus,q):
            tables[j is not None][d+a] += mult*ways
    return [[t[i] for i in range(max(t)+1)] for t in tables]


def coefficient(v,w):
    # Circular buffer for [x^n] V^(COPIES-1), obtained by differentiation.
    buf = [0]*(len(v)+len(w))
    buf[0] = v[0]**(COPIES-1)
    for n in range(1,TARGET+1):
        top = sum((COPIES*i-n)*v[i]*buf[(n-i)%len(buf)]
                  for i in range(1,min(n+1,len(v))))
        buf[n%len(buf)],rem = divmod(top,n*v[0])
        assert rem == 0
    return COPIES*sum(x*buf[(TARGET-i)%len(buf)] for i,x in enumerate(w))


# A compact list of supports. Every index and label is zero based.
def layouts(edges, remaining):
    """Choose distinct column labels for the four edges within their types."""
    pools = [tuple(c for c,t in enumerate(TYPES) if t == color)
             for color,_,_ in edges]
    for ids in product(*pools):
        if len(set(ids)) == 4:
            free = [c for c,t in enumerate(TYPES) if c not in ids and t in remaining]
            assert tuple(TYPES[c] for c in free) == remaining
            yield ids, free


def fill(menus, q, residue):
    if not menus:
        if not any(q) and residue == 0:
            yield ()
        return
    for a,d in menus[0]:
        if q[a] == 0 or residue < d:
            continue
        sub = list(q)
        sub[a] -= 1
        if not dict(polynomial(menus[1:],tuple(sub))).get(residue-d):
            continue
        for row in fill(menus[1:],tuple(sub),residue-d):
            yield (a,)+row


def local_supports(exception, degree):
    for edges,special,j,old,remaining,menus,q,d,mult in groups():
        if (j is not None) != exception:
            continue
        if not dict(polynomial(menus,q)).get(degree-d):
            continue
        fixed = []
        if special is not None:
            fixed.append((TYPES.index(9),special))
        if j is not None:
            fixed.append((TYPES.index(j), MARK[j][0]))
            if old is not None:
                fixed.append((TYPES.index(j), old))
        for ids,free in layouts(edges, remaining):
            partial = fixed + [(c,a) for c,e in zip(ids,edges) for a in e[1:]]
            for row in fill(menus,q,degree-d):
                support = partial + list(zip(free,row))
                yield tuple(sorted(CELLS.index(cell) for cell in support))


def degrees():
    """Bounded compositions. Position zero holds the exceptional factor."""
    lim = [15]+[20]*(COPIES-1)
    d = [0]*COPIES
    free = TARGET
    for pos in range(COPIES):
        d[pos] = max(0,free-20*(COPIES-pos-1))
        free -= d[pos]
    assert free == 0
    while True:
        yield tuple(d)
        tail = 0
        for j in range(COPIES-1,-1,-1):
            if d[j] < lim[j] and tail > 0:
                d[j] += 1
                tail -= 1
                for i in range(j+1,COPIES):
                    d[i] = max(0,tail-20*(COPIES-i-1))
                    tail -= d[i]
                break
            tail += d[j]
        else:
            return


@lru_cache(None)
def first(exception, d):
    return next(local_supports(exception,d))


def options_for_block(exception, d):
    yield first(exception,d)
    it = local_supports(exception,d)
    next(it)
    yield from it


def supports():
    """Stream the certified list with an iterative Cartesian product."""
    for d in degrees():
        part = [None]*COPIES
        it = [None]*COPIES
        j = 0
        while j >= 0:
            if it[j] is None:
                it[j] = options_for_block(j == 0,d[j])
            x = next(it[j],None)
            if x is None:
                it[j] = None
                j -= 1
                continue
            part[j] = x
            if j+1 < COPIES:
                j += 1
                continue
            for b in range(COPIES):
                yield tuple(i+54*a for a in range(COPIES) for i in part[(a-b)%COPIES])


def direct():
    """Direct exact payoff equations on one global support, using symmetry."""
    ways = [(True,0,1), (False,6,2968), (False,7,713)]
    sizes = [r for _,_,r in ways]
    assert sum(sizes) == COPIES and sum(r*d for _,d,r in ways) == TARGET
    active = [(b,j) for b,(exc,d,_) in enumerate(ways) for j in first(exc,d)]
    assert sum(sizes[b] for b,j in active) == 22*COPIES+1
    assert len(set(active)) == len(active) == 67

    # Evaluate one block in each orbit. Block 3 represents a distinct copy.
    def row(b, i):
        x = 54*b+i
        return [payoff(x,54*c+j)+(sizes[c]-1)*payoff(x,162+j) for c,j in active]

    system = [row(b,i)+[-1,0] for b,i in active]
    system.append([sizes[b] for b,j in active]+[0,1])
    r = len(system)
    pivot = 1
    for k in range(r):
        a = next(j for j in range(k,r) if system[j][k])
        system[k],system[a] = system[a],system[k]
        lead = system[k]
        for line in system[k+1:]:
            x = line[k]
            for j in range(k+1,r+1):
                line[j],rem = divmod(line[j]*lead[k]-x*lead[j],pivot)
                assert rem == 0
            line[k] = 0
        pivot = lead[k]

    # Common denominator equal to the absolute determinant.
    den = abs(pivot)
    sol = [0]*r
    for i in range(r-1,-1,-1):
        a = system[i]
        sol[i],rem = divmod(den*a[-1]-sum(a[j]*sol[j] for j in range(i+1,r)),a[i])
        assert rem == 0
    assert min(sol[:-1]) > 0
    assert sum(sizes[b]*x for (b,i),x in zip(active,sol)) == den
    for b in range(3):
        for i in range(54):
            val = sum(x*y for x,y in zip(row(b,i),sol))
            if (b,i) in active:
                assert val == sol[-1]
            else:
                assert val < sol[-1]
    print('direct system passed, determinant bits',den.bit_length(),flush=True)


def bounds():
    assert sum(HEIGHT[t] for t in TYPES) == sum(ROW_MASS) == S//COPIES
    assert len(CELLS) == 54 and all(len(rs) == 3 for rs in ROWS)
    assert all(MULT[t] == 1 and t != 9 for t in MARK)
    assert L//10-ERROR*COPIES >= L//20 > 1
    assert L//10+ERROR*COPIES <= L//2
    assert all(Q[t,i,j] == Q[t,j,i] for t,i,j in Q)
    assert all(sum(abs(Q[t,i,j]) for j in ROWS[t]) <= 3*L for t,i in F)
    h, q = 5*(22*COPIES+1), 3*L
    f = N*max(map(abs,F.values()))
    beta = T - h*h*q
    # Positive leading principal minors, positive coordinates, strict gaps.
    assert beta > 0
    assert h*h*(q*S+f)*(1+3*h)*q < beta
    assert all(payoff(i,j) == payoff(j,i)
               for i in range(54) for j in range(108))


def main():
    bounds()
    direct()
    v,w = histograms()
    print('ordinary',v,flush=True)
    print('exceptional',w,flush=True)
    assert len(v)==21 and len(w)==16 and min(v+w)>0
    assert sum(v)==3041998489 and sum(w)==802177593
    amount = coefficient(v,w)
    assert 10**34917 <= amount < 10**34918
    print('strategies',N,'support size',22*COPIES+1,'count modulo 1000000007',
          amount % 1000000007,flush=True)
    lower = 1498356471648
    scale = 10**12
    scaled = amount * scale**N
    assert lower**N < scaled < (lower+1)**N
    print(json.dumps({'interval':['1.498356471648','1.498356471649']}))


if __name__ == '__main__':
    main()
