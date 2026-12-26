"""Exact optimization of a punctured square grid, using integer counts."""
import json


def pair_up(items):
    while len(items) > 1:
        items = list(zip(items[::2], items[1::2]))
    return items[0]


# Eight-label data from desk note 15405 via mv2sa, PR 1206.
blocks = ['34162507', '34062517', '24163507', '24063517',
          '05261437', '15260437', '05361427', '15360427']


def graft(i):
    halves = []
    for side in range(2):
        labels = []
        for j in map(int, blocks[(2*i + side) % 8]):
            bit = ((i & j).bit_count() + (i >= 8 and j == 0) + side) % 2
            labels.append(2*j + bit)
        halves.append(pair_up(labels))
    return tuple(halves)


def orders(t):
    if isinstance(t, int):
        yield (t,)
        return
    for a in orders(t[0]):
        for b in orders(t[1]):
            yield a+b
            yield b+a


def cuts(t):
    if isinstance(t, int):
        return [t]
    a, b = map(cuts, t)
    pairs = [(x, y) for x in a for y in b]
    tests.append((pairs, len(pairs)))
    return a+b


def newick(t, label):
    if isinstance(t, int):
        return label(t)
    a, b = (newick(c, label) for c in t)
    return '('+a+','+b+')' if a and b else a+b


top = pair_up(list(range(16)))
trees = list(map(graft, range(16)))
tests = []
for tree in trees:
    assert sorted(cuts(tree)) == list(range(16))


def residual(pairs, missing):
    return [(x,y) for x,y in pairs if x not in missing and y not in missing]


def score(pairs, rank):
    inv = sum(rank[x] > rank[y] for x,y in pairs)
    return min(inv, len(pairs)-inv)


# Remove row-zero entries in bit-reversal order.
sequence = [int(f'{i:04b}'[::-1], 2) for i in range(16)]
pruned = [residual(p, {0}) for p,_ in tests]
row = [[residual(p, set(sequence[:k])) for p,_ in tests[:15]]
       for k in range(16)]
left = [[10000]*16 for k in range(16)]
right = [{} for k in range(16)]
for order in orders(top):
    if order[0] >= 8:
        continue  # Reversal preserves costs. Fill both orientations below.
    rank = list(map(order.index, range(16)))
    costs = [score(p,rank) for p,_ in tests]
    full = sum(costs)
    current = full
    b = 0
    for k,j in enumerate(sequence):
        a = rank[0]
        for r in (a,15-a):
            left[k][r] = min(left[k][r],current)
        other = full-sum(costs[:15])+sum(score(p,rank) for p in row[k])
        for s in (b,15*k-b):
            right[k][s] = min(right[k].get(s,10000),other)
        b += rank[j]
        start = 15*j
        current += sum(score(p,rank) for p in pruned[start:start+15])-sum(costs[start:start+15])

for k in range(16):
    value = min(14400 - a*(15*k-b) - b*(15-a) + x+y
                for a,x in enumerate(left[k]) for b,y in right[k].items())
    if k == 0:
        assert value == 16044
        continue
    missing = set(sequence[:k])
    print('Leaves',256-k,'minimum',value,'match equal integer labels')
    for flip in (False, True):
        def group(i):
            def label(j):
                r,c = (j,i) if flip else (i,j)
                return '' if r == 0 and c in missing else str(16*r+c)
            return newick(trees[i], label)
        print(newick(top, group)+';')
    if k == 8:
        claim = value

# Check maximin rank sums over all deletion sets in one row.
m = [0,0]
for h in (1,2,4,8):
    m = [max(m[i]+m[k-i]+h*min(i,k-i)
             for i in range(max(0,k-h), min(k,h)+1))
         for k in range(2*h+1)]
assert [min(r) for r in right] == m[:16]
print(json.dumps({'interval': [str(claim)]*2}))
