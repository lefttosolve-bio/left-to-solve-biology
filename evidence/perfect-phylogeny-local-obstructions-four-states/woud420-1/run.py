"""Complete characters with explicit deletion and one-cell repair certificates."""
from collections import deque
import json


def build(m, length):
    assert m >= 3 and length >= 2
    n = 3*m + (m-1)*(length-1)
    a, b, c = (list(range(i, 3*m, 3)) for i in range(3))
    group = [list(range(3*m+j*(length-1), 3*m+(j+1)*(length-1))) + [c[j]]
             for j in range(m-1)] + [[c[-1]]]
    block = [{a[j], b[j], *group[j]} for j in range(m)]
    taxa = set(range(n))

    def join(items):
        it = iter(items)
        tree = next(it)
        for t in it:
            tree = tree, t
        return tree

    left = [a[0], b[0]]
    right = [b[0]]
    for j in range(m-1):
        left.extend([(join(group[j]), a[j+1]), b[j+1]])
        right.extend([b[j+1], (a[j], join(group[j]))])
    left.append(c[-1])
    right.extend([a[-1], c[-1]])
    cols, trees, changes = [], [], []

    def add(parts, branches, repair):
        parts = [s for s in parts if s]
        assert len(parts) <= length+5 and sum(map(len,parts)) == n
        assert set.union(*parts) == taxa
        cols.append([next(k for k,s in enumerate(parts,1) if x in s) for x in range(n)])
        trees.append(join(branches))
        changes.append(set(repair))

    first = {a[0],b[0]}
    add([first,taxa-first],right,first)
    for j in range(m-1):
        prefix = set().union(*block[:j])
        beyond = set().union(*block[j+2:])
        previous = set(group[j-1]) if j else set()
        tail = block[j+1].union(beyond) - {a[j+1]}
        route = [a[j],*group[j]]
        base, finish = left[:2*j+2], right[2*j+3:]
        for i in range(length):
            link = set(route[i:i+2])
            parts = [link, prefix-previous, tail, previous, {b[j]}, {a[j+1]}]
            parts.extend({v} for v in route if v not in link)
            middle = ([join(route[1:i+1])] if i else [])+[b[j+1],join(route[i+1:])]
            repair = link | {b[j+1]}
            if j == m-2:
                repair.add(c[-1])
            add(parts,base+middle+finish,repair)

        link = {c[j],a[j+1]}
        nxt = {b[j+2]} if j+2 < m else set()
        parts = [link,prefix|{b[j],b[j+1]},beyond-nxt,{a[j]},set(group[j+1]),nxt]
        parts.extend({v} for v in group[j][:-1])
        repair = link | {b[j+1]}
        if j == 0:
            repair.add(b[0])
        add(parts,base+[join(group[j]),b[j+1]]+finish,repair)
    last = {a[-1],c[-1]}
    add([last,taxa-last],left,last)
    return cols, trees, changes


def parents(tree, n):
    par = [-1]*n
    def visit(t):
        if type(t) is int:
            assert 0 <= t < n
            return t
        i,j = map(visit,t)
        assert i != j and par[i] == par[j] == -1
        par[i] = par[j] = len(par)
        par.append(-1)
        return len(par)-1
    root = visit(tree)
    assert root == 2*n-2 and all(i < p <= root for i,p in enumerate(par[:-1]))
    assert [par.count(i) for i in range(len(par))] == [0]*n+[2]*(n-1)
    return par


def extend(par, col, hole=None):
    """Fill the hulls, then extend through unlabeled vertices."""
    n = len(col)
    graph = [[] for _ in par]
    for i,j in enumerate(par[:-1]):
        graph[i].append(j)
        graph[j].append(i)
    labels = [0]*len(par)
    for i,v in enumerate(col):
        if i != hole:
            labels[i] = v
    for v in set(col):
        nodes = [i for i in range(n) if labels[i] == v]
        if not nodes:
            return None
        for x in nodes[1:]:
            y = nodes[0]
            while x != y:
                if y < x:
                    x,y = y,x
                x = par[x]
                if labels[x] not in (0,v):
                    return None
                labels[x] = v
    queue = deque(i for i,x in enumerate(labels) if x)
    while queue:
        i = queue.popleft()
        for j in graph[i]:
            if labels[j] == 0:
                labels[j] = labels[i]
                queue.append(j)
    assert all(i == hole or labels[i] == v for i,v in enumerate(col))
    assert set(labels) == set(col)
    for v in set(col):
        assert sum(labels[i] == labels[j] == v for i,j in enumerate(par[:-1])) == labels.count(v)-1
    return ''.join(map(str, labels))


def witnesses(m,length,full=True):
    cols, trees, changes = build(m,length)
    n,k = len(cols[0]),len(cols)
    assert k == (length+1)*(m-1)+2 and n == k+m
    assert len({frozenset(frozenset(x for x,v in enumerate(c) if v==u) for u in set(c)) for c in cols}) == k
    assert sum(map(len,changes)) == 3*k+length-1
    assert set.union(*changes) == set(range(n))
    out = []
    for i,t in enumerate(trees):
        par = parents(t,n)
        assert extend(par,cols[i]) is None
        labels = []
        for j,c in enumerate(cols):
            if i == j:
                continue
            ext = extend(par,c)
            assert ext is not None,(m,length,i,j)
            labels.append(ext)
        edits = {}
        for x in sorted(changes[i]):
            ext = extend(par,cols[i],x)
            assert ext is not None and int(ext[x]) != cols[i][x], (m,length,i,x)
            edits[x] = ext
        if full:
            out.append([par,labels,edits])
    return cols, out


def exclusion(cols):
    """Enumerate all possible edge splits, orienting away from taxon zero."""
    n = len(cols[0])
    full = (1 << n)-1
    classes = []
    for col in cols:
        row = []
        for v in set(col):
            mask = sum(1 << i for i,label in enumerate(col) if label == v)
            if mask & (mask-1):
                row.append(mask)
        classes.append(row)
    stack = [(1,0)]
    good = []
    while stack:
        left,right = stack.pop()
        while not left & right:
            before = left | right
            for row in classes:
                cross = 0
                for mask in row:
                    if mask & left and mask & right:
                        cross = mask
                        break
                if cross:
                    for mask in row:
                        if mask != cross:
                            if mask & left:
                                left |= mask
                            if mask & right:
                                right |= mask
            if before == left | right:
                if left & right:
                    break
                free = full ^ before
                if free:
                    bit = free & -free
                    stack.extend(((left|bit,right),(left,right|bit)))
                elif right:
                    good.append(right)
                break
    assert len(set(good)) == len(good)
    built = set()
    for x in sorted(good, key=int.bit_count):
        if x.bit_count() == 1 or any((x & y) == y and x^y in built for y in built):
            built.add(x)
    assert full-1 not in built
    return len(good),len(built)


def simultaneous(cols, anchor):
    """Root at a leaf and grow compatible binary subtrees in order of size.

    A state uses a branch exactly if observed leaves of that state occur on
    both sides.  A valid tree can use a branch for at most one state per
    column.  Conversely, in a binary tree each path using an internal vertex
    uses at least two of its three branches.  Two different states meeting
    there would share a branch.  Thus this condition exactly tests whether
    all the observed state hulls of each character are vertex-disjoint.
    Hulls can then be extended by growing into the unlabeled components.

    A general compatible tree may have internal taxa and multifurcations.
    Add pendant copies for internal taxa and refine high-degree vertices,
    copying their labels.  Pruning and suppressing degree-two vertices
    retain disjoint hulls.  Therefore binary trees with pendant taxa suffice.
    """
    k, n = len(cols), len(cols[0])
    all_bits = (1 << (k*n + 1)) - 1
    classes = []
    for i, col in enumerate(cols):
        masks = {}
        for x, val in enumerate(col):
            masks[val] = masks.get(val, 0) | 1 << x
        groups = [a for a in masks.values() if a.bit_count() > 1]
        classes.append((i*n, groups))

    def permissions(subset):
        # An omission may remove one crossing state, exactly when one side
        # of its split is a singleton and we omit that singleton occurrence.
        permit = all_bits
        for offset, groups in classes:
            first = 0
            for group in groups:
                inside = group & subset
                if inside == 0 or inside == group:
                    continue
                if first == 0:
                    first = group
                    continue
                if permit != all_bits:
                    return 0
                fixes = 0
                for state in (first, group):
                    for side in (state & subset, state & ~subset):
                        if side.bit_count() == 1:
                            fixes |= side
                if not fixes:
                    return 0
                permit = fixes << offset
        return permit

    full = ((1 << n) - 1) ^ (1 << anchor)
    dp = [{} for _ in range(n)]
    dp[1] = {1 << i: all_bits for i in range(n) if i != anchor}
    checks = 0
    for size in range(2, n):
        target = dp[size]
        for a in range(1, size // 2 + 1):
            b = size - a
            for left, i in dp[a].items():
                for right, j in dp[b].items():
                    if left & right or (a == b and left >= right):
                        continue
                    both = i & j
                    if not both:
                        continue
                    subset = left | right
                    old = target.get(subset, 0)
                    if both | old == old:
                        continue
                    checks += 1
                    possible = both & permissions(subset)
                    if possible:
                        target[subset] = old | possible
    bits = dp[-1].get(full, 0)
    print('anchor', anchor, 'candidate joins', checks,
          'nonempty clusters', sum(map(len, dp)), 'repairable', bits.bit_count(), flush=True)
    return bits


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for m,length in [(3,2),(4,2),(6,3),(7,4),(22,2)]:
        cols, certs = witnesses(m,length,full=(m==22))
        good,built = exclusion(cols)
        n = len(cols[0])
        bits = simultaneous(cols, n-1)
        critical = build(m,length)[2]
        expected = sum(1 << (i*n+x) for i,row in enumerate(critical) for x in row)
        assert not (bits >> (n*len(cols))) and bits == expected
        print("groups",m,"links",length,"columns",len(cols),"taxa",len(cols[0]),
              "splits",good,"buildable",built,"editable",sum(map(len,critical)))
    assert len(cols) == 65 and len(cols[0]) == 87 and len(certs) == 65
    assert max(map(max,cols)) == 7 and sum(map(len,critical)) == 196
    print(json.dumps({"matrix":list(zip(*cols)), "certificates":certs},separators=(',',':')))
    print(json.dumps({"interval":["65","65"]}))
