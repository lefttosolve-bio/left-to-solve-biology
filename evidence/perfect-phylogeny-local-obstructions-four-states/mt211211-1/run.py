"""Simultaneous pair subdivisions of a complete-character phylogeny obstruction."""
from collections import deque
import json
import sys


def column(n, blocks):
    row = [0]*n
    state = 0
    for block in blocks:
        if block:
            state += 1
            for x in block:
                assert row[x] == 0
                row[x] = state
    for x in range(n):
        if not row[x]:
            state += 1
            row[x] = state
    return row


def seed(m):
    """The character blocks of flevmas-1, PR 113, with taxa a_j,b_j,c_j in order."""
    n = 3*m
    cols = {"A": column(n, [[0,1], range(2,n)]),
            "B": column(n, [[n-3,n-1], [x for x in range(n) if x not in (n-3,n-1)]])}
    for j in range(m-1):
        a = 3*j
        cols["b",j] = column(n, [range(a-1), [a,a+2], range(a+4,n)])
        left = [x for x in range(a+2) if x != a] + [a+4]
        right = [x for x in range(a+6,n) if x != a+7]
        cols["a",j] = column(n, [left, [a+2,a+3], right])
    return cols


def build(s):
    m = 5*s+1
    base = seed(m)
    sites = {}
    for h in range(s):
        j = 5*h+1
        sites["b",j] = (3*j,3*j+2)
        j = 5*h+3
        sites["a",j] = (3*j+2,3*j+3)
    cols, origins = [], []
    for key, old in base.items():
        for excluded in (sites[key] if key in sites else (None,)):
            c = old[:]
            if excluded is not None:
                c[excluded] = max(c)+1
            for target,(u,v) in sites.items():
                if target == key:
                    c.append(old[u])
                elif old[u] == old[v]:
                    c.append(old[u])
                else:
                    c.append(max(c)+1)
            assert max(c) <= 7
            cols.append(c)
            origins.append((key,excluded))
    return m,sites,cols,origins


def groups(m, key):
    """Spine attachments of the seed's deletion tree from PR 113."""
    if key == "A":
        out = [[1]]
        for j in range(m-1):
            out += [[3*j+4],[3*j,3*j+2]]
        return out + [[3*m-3],[3*m-1]]
    out = [[0],[1]]
    stop = m-1 if key == "B" else key[1]
    for j in range(stop):
        out += [[3*j+2,3*j+3],[3*j+4]]
    if key == "B":
        return out + [[3*m-1]]
    a = 3*stop
    out += [[a+4],[a+2]] if key[0]=="b" else [[a+2],[a+4]]
    for j in range(stop+1,m-1):
        out += [[3*j+4],[3*j,3*j+2]]
    return out + [[3*m-3],[3*m-1]]


def tree(m, sites, origin):
    key, excluded = origin
    n = 3*m + len(sites)
    nxt = n
    edges = []
    roots = []
    for g in groups(m,key):
        if len(g)==1:
            roots.append(g[0])
        else:
            roots.append(nxt)
            edges.extend((nxt,x) for x in g)
            nxt += 1
    spine = list(range(nxt,nxt+len(roots)-2))
    nxt += len(spine)
    edges.extend(zip(spine,spine[1:]))
    edges.extend(zip([spine[0],*spine,spine[-1]],roots))
    for j,(site,(u,v)) in enumerate(sites.items()):
        # When one half is omitted, its excluded old endpoint belongs to the surviving pair.
        leaf = excluded if site==key else u
        i = next(i for i,e in enumerate(edges) if leaf in e)
        a,b = edges[i]
        edges[i] = (a+b-leaf,nxt)
        edges.extend([(nxt,leaf),(nxt,3*m+j)])
        nxt += 1
    assert nxt == 2*n-2
    return edges


def rooted(n, edges):
    v = 2*n-2
    assert len(edges) == v-1
    g = [[] for _ in range(v)]
    for a,b in edges:
        assert 0<=a<v and 0<=b<v and a!=b
        g[a].append(b)
        g[b].append(a)
    assert all(len(ns)==(1 if i<n else 3) for i,ns in enumerate(g))
    parents = {0:0}
    order = [0]
    for i in order:
        for j in g[i]:
            if j not in parents:
                parents[j] = i
                order.append(j)
    assert len(order)==v
    return g,parents,order


def extend(c, data, missing=None):
    """Build minimal state hulls in the rooted tree, then flood unlabeled vertices."""
    g,parents,order = data
    labels = [0]*len(g)
    for state in set(c):
        leaves = [i for i,x in enumerate(c) if x==state and i!=missing]
        if not leaves:
            continue
        size = [0]*len(g)
        for i in leaves:
            size[i] = 1
            labels[i] = state
        for i in reversed(order[1:]):
            p = parents[i]
            if 0 < size[i] < len(leaves):
                if labels[i] not in (0,state) or labels[p] not in (0,state):
                    return None
                labels[i] = labels[p] = state
            size[p] += size[i]
    queue = deque(i for i,x in enumerate(labels) if x)
    while queue:
        i = queue.popleft()
        for j in g[i]:
            if not labels[j]:
                labels[j] = labels[i]
                queue.append(j)
    assert all(labels[i]==x for i,x in enumerate(c) if i!=missing)
    for state in set(labels):
        assert state in c
        # A nonempty induced forest is connected exactly when edges = vertices - 1.
        assert sum(labels[i]==labels[parents[i]]==state for i in order[1:]) == labels.count(state)-1
    return ''.join(map(str,labels))


def good_clusters(cols):
    """Enumerate all admissible splits, oriented away from taxon zero."""
    n = len(cols[0])
    full = (1<<n)-1
    partitions = []
    for c in cols:
        partitions.append([sum(1<<j for j,x in enumerate(c) if x==s)
                           for s in set(c) if c.count(s)>1])
    good = []
    def visit(inside,outside):
        while True:
            old = (inside,outside)
            for blocks in partitions:
                cross = [b for b in blocks if b&inside and b&outside]
                if len(cross)>1:
                    return
                if cross:
                    for b in blocks:
                        if b!=cross[0]:
                            if b&inside: inside |= b
                            if b&outside: outside |= b
            if inside&outside:
                return
            if old==(inside,outside):
                break
        todo = full ^ (inside|outside)
        if todo:
            bit = todo & -todo
            visit(inside|bit,outside)
            visit(inside,outside|bit)
        elif inside:
            good.append(inside)
    visit(0,1)
    return good


def incompatible(cols):
    n = len(cols[0])
    good = sorted(good_clusters(cols),key=int.bit_count)
    built = set()
    for c in good:
        if c.bit_count()==1 or any((a&c)==a and (c^a) in built for a in built):
            built.add(c)
    assert ((1<<n)-2) not in built, "full character set admits a tree"
    return len(good)


def validate(s):
    m,sites,cols,origins = build(s)
    n,k = len(cols[0]),len(cols)
    assert (n,k)==(17*s+3,12*s+2)
    assert max(map(max,cols))==7
    ng = incompatible(cols)
    repairs = {}
    witnesses = []
    for i,origin in enumerate(origins):
        edges = tree(m,sites,origin)
        rt = rooted(n,edges)
        labels = [None if j==i else extend(c,rt) for j,c in enumerate(cols)]
        assert all(labels[j] for j in range(k) if j!=i)
        assert extend(cols[i],rt) is None
        for x in range(n):
            if x not in repairs:
                lab = extend(cols[i],rt,x)
                if lab:
                    assert int(lab[x]) != cols[i][x]
                    repairs[x] = [i,lab]
        witnesses.append({"edges":edges,"labels_by_character":labels})
    print(f"{n} taxa, {k} characters, {ng} admissible clusters, {len(repairs)} repairable rows",
          file=sys.stderr,flush=True)
    assert len(repairs)==n
    return {"taxa_by_characters":list(map(list,zip(*cols))),
            "deletion_witnesses":witnesses,"one_cell_repairs_by_row":repairs}


def five_state_scaffold():
    """Exhaust all characters on the eight seed deletion trees at m=4."""
    n = 12
    origins = list(seed(4))
    ordered = [rooted(n,tree(4,{},(key,None))) for key in origins]
    splits = []
    for _,parents,order in ordered:
        masks = [1<<i if i<n else 0 for i in range(len(order))]
        for i in reversed(order[1:]):
            masks[parents[i]] |= masks[i]
        splits.append([masks[i] for i in order[1:]])
    full = 2**n-1
    def all_displays(edge_splits, rank):
        # Each retained cut splits at most one current leaf block.
        found = {(full,)}
        for cut in edge_splits:
            extra = set()
            for col in found:
                if len(col)<rank:
                    for j,b in enumerate(col):
                        if b&cut and b&~cut:
                            extra.add(tuple(sorted((*col[:j],*col[j+1:],b&cut,b&~cut))))
            found.update(extra)
        return found
    for rank in [5,6]:
        displayed = [all_displays(tr,rank) for tr in splits]
        candidates = displayed[0] | displayed[1]
        private = [set() for _ in origins]
        total = 0
        for c in candidates:
            missing = [j for j,ps in enumerate(displayed) if c not in ps]
            if len(missing)<=1:
                total += 1
            if len(missing)==1:
                private[missing[0]].add(c)
        forced = [j for j,key in enumerate(origins) if key in
                  (("b",1),("b",2),("a",0),("a",1))]
        for j in forced:
            col = seed(4)[origins[j]]
            canonical = tuple(sorted(sum(1<<i for i,x in enumerate(col) if x==v)
                                     for v in set(col)))
            assert private[j] == (set() if rank==5 else {canonical})
        print(f"rank {rank}, admissible {total}, private counts {[len(p) for p in private]}",
              file=sys.stderr)


if __name__=="__main__":
    five_state_scaffold()
    result=validate(4)
    print(json.dumps(result,separators=(',',':')))
    count = str(len(result["deletion_witnesses"]))
    print(json.dumps({"interval":[count,count]}))
