# Six seven-character obstructions to five-state perfect phylogeny

**Result for review.** Consider complete characters, each with at most five states. An obstruction is an incompatible family that becomes compatible on deleting any one column. Suppose it has **at least seven columns** and remains incompatible on some set of **at most 10 taxa**. Then it has exactly seven columns. After collapsing identical rows it has exactly seven rows, and it is one of the six matrices below, up to permutations of taxa, columns and the state names within each column. Conversely, any of these matrices with arbitrary positive row multiplicities is an obstruction.

A different obstruction with at least seven columns must therefore admit a display on every restriction to 10 or fewer taxa. This also applies when the candidate originally has many more taxa. No claim is made about obstructions whose smallest incompatible restriction has more than 10 taxa.

[Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779) gave the seven-character lower bound. [PR 113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113) and [retiredrats' five-state computation](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-five-state-finite) already give the size ceiling through eight and ten taxa respectively. [PR 358](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/358) studies restrictions on the number of nonsingleton classes. The contribution here is a classification at equality, with counts, a separate seven-taxon proof by enumeration of quartets and a direct extension test. The [challenge](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states) asks for a larger obstruction. This supplementary note leaves that record unchanged and does not determine the unrestricted value of f(5).

## The six matrices

Read each word vertically as a column, with rows numbered 0 to 6 from left to right within a word. Its two repeated pairs give a quartet. For example, 0011234 requires 01|23. The first field is the number of permutations of the rows preserving the unordered set of partitions.

```text
2 0011234 0012134 0120334 0120344 0122341 0123244 0123441
2 0011234 0012134 0120334 0120344 0122344 0123241 0123441
14 0011234 0012134 0122304 0123241 0123403 0123441 0123443
1 0011234 0123124 0123143 0123240 0123410 0123423 0123443
2 0101234 0123042 0123043 0123412 0123413 0123442 0123443
2 0101234 0123042 0123143 0123403 0123412 0123442 0123443
```

Deleting a column always restores a display. The entries below count labelled unrooted binary trees displaying the remaining six characters, in column order. For each full family the count is zero. There are 945 trees in the test.

| Matrix | Distinct row labellings | Counts after one deletion | Fewest deletion tests forcing a duplicate eighth row |
|---|---:|---|---:|
| 1 | 2,520 | 3, 1, 3, 3, 1, 1, 1 | 7 |
| 2 | 2,520 | 1, 3, 3, 3, 3, 3, 1 | 7 |
| 3 | 360 | 3, 3, 3, 3, 3, 3, 3 | 7 |
| 4 | 5,040 | 15, 1, 1, 1, 1, 1, 1 | 5 |
| 5 | 2,520 | 45, 3, 3, 3, 3, 1, 1 | 6 |
| 6 | 2,520 | 45, 3, 3, 3, 3, 1, 1 | 6 |

**Counting convention.** State names are local to each column, and there is no marked column. The row-labelled count for the six forms is 15,480 by orbit-stabilizer. On n labelled taxa the count of their extensions is exactly **15,480 S(n,7)**, with S the Stirling number of the second kind. Partition the taxa into seven nonempty classes of identical rows, then put a labelled form on the seven classes. Each extended matrix recovers its partition uniquely. The four-state counting discussion in desk note #7605 by darbybailey motivated this convention.

## Why the reduction to seven rows works

Compatibility passes to row restrictions. Therefore an incompatible row restriction of an obstruction keeps all its columns essential. Conversely one can repeat a row without changing the compatibility of any subfamily, by attaching a copy at the corresponding leaf and extending each character with its value there. Fewer than seven taxa cannot suffice here. Repeating rows up to seven would then contradict the seven-distinct-row computation below.

For 7 through 10 taxa the full search below finds only repetitions of the displayed matrices. Fix one representative of each of the seven distinct rows in an incompatible restriction. Each extra taxon, taken singly with those seven, must still leave every one-column deletion compatible. The following direct test forces that taxon to copy an existing row. This applies separately to every extra taxon and has no upper limit on their number.

**Direct extension test.** All five states occur in each column. For each deletion j, form the set of words of length seven over five symbols for which the deletion has a display on the eight leaves. Enumerate the 10,395 labelled binary trees on eight leaves. Discard any tree already failing a retained column on the original seven leaves. For each retained column the new leaf may take state s exactly when the path from it to a chosen occurrence of s avoids the hulls of all other states. Take the Cartesian product of these choices, allowing any symbol in the deleted column, then union over trees. Intersecting the seven sets of words leaves precisely the seven original rows for each matrix. Testing every subcollection gives the last column in the table. For example, for matrix 4, deleting columns 2, 3, 4, 6 and 7 in separate tests (one-based numbering) suffices.

## Short independent proof on seven taxa

A tree displays a character exactly when the subtrees spanned by its distinct state classes are disjoint. Necessity follows from connectedness. For sufficiency grow each subtree into as yet unassigned neighbours until they cover the tree. Taxa may be made leaves by attaching copies, and resolving high-degree vertices preserves a display by copying the original vertex states. We may therefore test unrooted binary trees. On such a tree, a column is equivalent to the collection of all quartets ab|cd with a,b in one state and c,d in a different state. Indeed, two intersecting nonsingleton hulls have intersecting paths between pairs of their respective leaves. Singleton leaves never obstruct another state.

Take an inclusion-minimal incompatible subset Q of the union of these quartets. Each original column contributes a quartet to Q supplied by no other column, since deleting the column restores compatibility. Thus the number of columns is at most |Q|.

1. There are 105 possible quartets on seven taxa. A fixed one, 01|23, lies in 315 of the 945 trees. By renaming taxa we may require Q to contain this quartet. For every one of the 630 other trees T, search among its 35 displayed quartets for the remaining members of Q. Such a T exists by minimality.
2. Track the trees still displaying the fixed quartet and all choices so far. Branch on a surviving tree, picking a quartet it fails. Exclude earlier choices at that branch from later siblings. For each selected quartet maintain the trees that fail only it among those selected and the fixed quartet. An empty such set rules out minimality. The tree T serves as witness for the fixed quartet. Each future choice needs a different currently surviving tree as its eventual deletion witness, giving the size prune in `seven.py`.
3. This gives 1,032 distinct minimal systems of size at least seven containing 01|23. All have size seven and the set equals exactly the systems containing 01|23 obtained by permuting the six matrices. Double counting incidences gives 1,032 × 105 / 7 = 15,480 systems on labelled taxa.
4. Consequently there is exactly one private quartet in Q for each column, and the correspondence is bijective. Could a column enforce further constraints? For the column assigned q, start with all 877 partitions of seven taxa and keep those that require q by their state pairs. For every other quartet h in Q, some tree displaying Q without h must display this column, by the original deletion property. In all 42 choices of matrix and column only the partition with the two pairs and three singletons survives. This part works even without a five-state limit on seven taxa.

The short proof uses only distances on explicitly generated trees. Each tree is obtained exactly once by inserting successive leaves on edges, since deleting the last leaf and suppressing its degree-two neighbour uniquely recovers its predecessor. The eight-leaf extension check uses vertex sets of paths. Neither uses the larger search engine.

## Full search for equality cases

The enumeration adapts [retiredrats' frontier solver](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers) at revision `fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1`, building on the method of [Wu and Peng](https://doi.org/10.5281/zenodo.24711094). Their existence test is changed to enumerate **all** minimal hitting sets of cardinality at least six and recover every choice of columns with identical incidences. The independent computation above supplies both a positive control and a check on what the larger search returns after duplicate rows are removed.

| Taxa | Tree shapes | Rejected pivot orbits | Cover searches | Raw outputs | Row orbits | Row-labelled families |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 2 | 211 | 179 | 147 | 6 | 15,480 |
| 8 | 4 | 1,602 | 1,524 | 566 | 25 | 433,440 |
| 9 | 6 | 11,744 | 11,073 | 2,994 | 98 | 7,151,760 |
| 10 | 11 | 90,325 | 87,201 | 12,553 | 274 | 91,022,400 |

Raw outputs can repeat a family, for example with different reference trees. A cover search requires no empty rejection set, at least six distinct nonempty signatures and at least six rejection sets. The previous ceiling test used seven as the cutoff, so its cover-search counts need not agree. Every output has exactly seven columns with five states apiece and seven distinct rows. The row-orbit breakdown, in the order of the six matrices, is as follows.

* Seven taxa give 1, 1, 1, 1, 1, 1.
* Eight taxa give 4, 4, 1, 7, 4, 5.
* Nine taxa give 16, 16, 4, 28, 16, 18.
* Ten taxa give 44, 44, 8, 84, 44, 50.

**Completeness of the enumeration.**

* In each obstruction choose a pivot column D minimizing the number of displaying trees. There is a binary tree T displaying the rest but failing D. Generate unlabelled shapes of T by leaf insertion on each edge, retaining shapes up to isomorphism. This covers every shape by deleting the last leaf and suppressing its neighbour. Generate set partitions by first occurrence of each symbol. Test every rejected D up to the leaf automorphisms of T. The possible companions are the columns displayed by T whose display counts are at least that of D, keeping all ties.
* For each tree displaying D, form a rejection set of companions it fails. The selected companions must hit every rejection set. Minimality of the hitting set is equivalent to every companion having a deletion witness. T itself witnesses deletion of D. Redundant supersets of rejection sets may be discarded because they do not affect the collection of hitting sets.
* Compute the rejection sets by anchoring at leaf 0. A binary tree displays a character exactly when no edge cuts through two different state classes. Indeed at an internal vertex of degree three any two nonsingleton hulls meeting there share an edge. For each subset of the other leaves retain the inclusion-maximal masks of attainable companions on a rooted subtree. For a singleton start with the entire eligible pool. For each bipartition intersect the two child masks with the mask passing the current split, skipping splits that fail D. Supersets remain supersets under intersection with a fixed mask. Thus keeping only maximal masks at each step preserves all maximal root masks. Complementing gives the required minimal rejection sets.
* A companion hitting no rejection set is useless. Two with identical incidences cannot both be essential. Retain one per nonempty signature and expand the full Cartesian product of aliases at every solution. Branch on the choices hitting an uncovered rejection set, removing a choice from later siblings. Every selected companion must have a private rejection set, one hit by it alone. This property cannot be recovered once lost. Each further essential companion needs a distinct currently uncovered set. These tests justify both search prunes. In particular the search continues after finding any solution and has no upper cutoff on size.
* To canonicalize a family, partition rows by their sorted multisets of pairs (column state count, size of the row's class in that column). Fix the order of these profiles and try every permutation within each tie. For each permutation rename states by first occurrence in each column and sort columns. Keep the least tuple. The number of permutations attaining it is the row stabilizer order. Two isomorphic matrices have exactly the same candidate tuples and equality of a tuple supplies the relabelling. Dividing n! by each stabilizer order gives the row-labelled counts.

**Checks.** The second cover routine keeps bit sets of rejection sets hit zero times or once. It shares the frontier computation, so agreement tests the hitting-set stage. Through nine taxa the two routines return identical multisets for each shape after sorting the columns within each output. At ten taxa only the first cover routine was used.

Compare the pivot count from the second field of the solver's diagnostics with the entry of the same shape index in `pivots.py` (indices start at zero). For a leaf permutation g and a state permutation h, each leaf cycle of length L can start with any state fixed by the Lth power of h. Multiply over leaf cycles and average over all 120 state permutations to count fixed partitions, including those using fewer than five states. This follows by averaging over the state renamings of each partition. For each fixed partition the number of possible namings times the size of their stabilizer is 120. Subtract fixed displayed partitions, enumerated separately by cutting up to four tree edges. These cuts suffice since a convex extension has at most five connected state regions. Average over g in the tree group. The script also checks the splits and group actions, and that the sum of labelled shape sizes is the full binary-tree count.

Finally `audit.py` uses no row profiles. It permutes all seven labels of the six cores, records the partitions as sets of blocks, and looks up each compressed output by this encoding. For each core it enumerates all positive multiplicity vectors summing to n and quotients them by the core automorphisms. A repeated-row matrix has stabilizer order equal to the number of core automorphisms preserving the multiplicities times the product of their factorials. Both the raw output and the canonical catalogue must realize exactly these orbits. The audit also checks each reported stabilizer and rejects any duplicate orbit in the catalogue.

## Reproduction

Use Python 3.10 or later with assertions enabled. Save the named code blocks as separate files in an empty directory. The short proof needs only `audit.py`, `seven.py` and `extend.py`. Run `python3 seven.py` and `python3 extend.py`. Check for 1,032 fixed-quartet systems, six rows of seven unit choice counts, and a seven-word intersection for each extension test. The latter two scripts import the tree and matrix checks from `audit.py`.

For the full run also use a POSIX shell, a C++17 compiler and the two pinned inputs [verify.cpp](https://raw.githubusercontent.com/retiredrats/left-to-solve-biology/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers/verify.cpp) saved as `prior.cpp` and [shapes.py](https://raw.githubusercontent.com/retiredrats/left-to-solve-biology/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers/shapes.py) saved under its own name. Inspect the inputs and verify their SHA-256 hashes before running `sh replay.sh`. The commands below run shapes sequentially. Different shapes can be processed independently. This is a standalone note for human review. The larger enumeration is separate from the project's timed interval checker.

```text
73e055fd45edca6edeb7142eb0dc2c5ba98f3108da6e7f28ce604b4cb432e1aa  prior.cpp
173a602137803392c860d1d51380fb84040032bba811242feecb0ae759d1ed48  shapes.py
1c04d16edf593e70e725d5888d7b29116db399316deb2e4073754d2697d363eb  7/catalogue.txt
ab59e858bc35b95c3ee948bdafeb0c665379b3761eaabbd8a0f91483edd2d4a9  8/catalogue.txt
1e224e6885daa31211f6c37758c1340383e58ecb5e928c5446342326c49710e4  9/catalogue.txt
5ac4a18af8e224c5f08e6927e56e854d85a94c92971b891ce9d18510adaaa6f9  10/catalogue.txt
```

The optional script `certificates.py` computes the deletion counts again using binary parsimony. A tree admits a connected extension exactly when the minimum number of state changes equals the number of observed states minus one. Each changing edge adds one connected component of constant state. The script produces `certificates.json` with one fully labelled tree for each of the 42 deletions and explicitly checks connectedness of the state classes.

### Short proof

#### `audit.py`

```python
"""Verify orbits, deletions, and the whole set of row duplications."""
from collections import Counter,defaultdict
from itertools import combinations,permutations
from pathlib import Path
from math import factorial,prod
import sys

def trees(n):
    # Nonnegative leaf labels and negative internal vertices.
    if n==3:
        yield [(i,-1) for i in range(3)]
        return
    w=2-n
    for t in trees(n-1):
        for i,(a,b) in enumerate(t):
            yield t[:i]+t[i+1:]+[(a,w),(b,w),(n-1,w)]

def metric(t):
    adj=defaultdict(list)
    for x,y in t:
        adj[x].append(y)
        adj[y].append(x)
    d={}
    for i in range(7):
        todo=[(i,None,0)]
        while todo:
            v,p,k=todo.pop()
            d[i,v]=k
            todo.extend((w,v,k+1) for w in adj[v] if w!=p)
    return d

def quartet(c):
    g=defaultdict(list)
    for i,s in enumerate(c): g[s].append(i)
    assert sorted(map(len,g.values()))==[1,1,1,2,2]
    return [i for pair in g.values() if len(pair)==2 for i in pair]

def supports(d,a,b,c,e):
    return d[a,b]+d[c,e] < d[a,c]+d[b,e] == d[a,e]+d[b,c]

def key(rows):
    def blocks(col):
        m=defaultdict(int)
        for i,s in enumerate(col): m[s]|=1<<i
        return tuple(sorted(m.values()))
    return tuple(sorted(map(blocks,zip(*rows))))

CORES="""\
2 0011234 0012134 0120334 0120344 0122341 0123244 0123441
2 0011234 0012134 0120334 0120344 0122344 0123241 0123441
14 0011234 0012134 0122304 0123241 0123403 0123441 0123443
1 0011234 0123124 0123143 0123240 0123410 0123423 0123443
2 0101234 0123042 0123043 0123412 0123413 0123442 0123443
2 0101234 0123042 0123143 0123403 0123412 0123442 0123443
"""

def read(n):
    text=CORES if n==7 else Path(str(n),'catalogue.txt').read_text()
    for line in text.splitlines():
        a,*cols=line.split()
        yield int(a),cols

metrics=[metric(t) for t in trees(7)]
assert len(metrics)==945
group=[]; lookup={}
for k,(order,cols) in enumerate(read(7)):
    qs=[quartet(c) for c in cols]
    assert len(qs)==7
    fail=Counter(tuple(i for i,q in enumerate(qs) if not supports(d,*q)) for d in metrics)
    delete=[fail[i,] for i in range(7)]
    assert fail[()]==0 and min(delete)>0
    rows=list(zip(*cols))
    own=key(rows)
    aut=[]
    for p in permutations(range(7)):
        z=key([rows[i] for i in p])
        if z==own: aut.append(p)
        assert lookup.setdefault(z,(k,p))[0]==k
    assert len(aut)==order
    group.append(aut)
    print(k+1,order,5040//order,delete)
assert len(group)==6 and len(lookup)==15480

def orbit(k,m):
    v=[tuple(m[i] for i in p) for p in group[k]]
    return k,min(v),v.count(m)*prod(map(factorial,m))

def classify(cols,n):
    assert len(cols)==7 and all(len(c)==n and len(set(c))==5 for c in cols)
    freq=Counter(zip(*cols))
    assert len(freq)==7
    k,p=lookup[key(freq)]
    m=[0]*7
    for i,cnt in zip(p,freq.values()): m[i]=cnt
    return orbit(k,tuple(m))

def stream(f):
    return Counter(tuple(sorted(line.split())) for line in f.read_text().splitlines())

for n in map(int,sys.argv[1:]):
    if n==7: assert Path("7/catalogue.txt").read_text()==CORES
    want=set()
    for cuts in combinations(range(1,n),6):
        m=tuple(b-a for a,b in zip((0,)+cuts,cuts+(n,)))
        want.update(orbit(k,m) for k in range(6))
    seen=set()
    for a,cols in read(n):
        item=classify(cols,n)
        assert item[2]==a and item not in seen
        seen.add(item)
    assert seen==want
    raw=set()
    fs=sorted(Path(str(n)).glob("shape-*.txt"))
    assert len(fs)=={7:2,8:4,9:6,10:11}[n]
    assert sum(factorial(n)//int(f.read_text().split()[1]) for f in fs)==prod(range(1,2*n-4,2))
    for f in fs:
        hits=stream(Path(str(f)+".hits"))
        if n<=9: assert hits==stream(Path(str(f)+".replay"))
        raw.update(classify(cols,n) for cols in hits)
    assert raw==want
    print(n,len(want),sum(factorial(n)//a for k,m,a in want),
          [sum(i==k for i,m,a in want) for k in range(6)])
```

#### `seven.py`

```python
"""Independent labelled search on seven taxa via quartets. Python 3.10+."""
from audit import metrics, supports, key, lookup
from itertools import combinations
from functools import reduce
from operator import and_

U=(1<<945)-1
quartets=[]
for a,b,c,d in combinations(range(7),4):
    quartets.extend([(a,b,c,d),(a,c,b,d),(a,d,b,c)])
def encode(q):
    a,b,c,d=q
    return ''.join('a' if i in (a,b) else 'b' if i in (c,d) else str(i) for i in range(7))
columns=list(map(encode,quartets))
mask=[sum(1<<i for i,d in enumerate(metrics) if supports(d,*q)) for q in quartets]
assert len(set(mask))==105 and all(s.bit_count()==315 for s in mask)
show=[sum(1<<i for i,m in enumerate(mask) if m>>t&1) for t in range(945)]
assert all(s.bit_count()==35 for s in show)
def bits(x):
    while x:
        yield (x&-x).bit_length()-1
        x&=x-1

hits=set()
def search(pool,active,private,Q):
    if len(Q)+active.bit_count()<7: return
    if not active:
        hits.add(tuple(sorted(Q)))
        return
    pivot=min((pool&~show[t] for t in bits(active)),key=int.bit_count)
    for q in bits(pivot):
        pool ^= 1<<q
        keep=mask[q]
        nxt=[s&keep for s in private]
        if all(nxt):
            search(pool,active&keep,nxt+[active&~keep],Q+[q])

for base in show:
    if not base&1: search(base,mask[0],[],[0])
assert all(len(Q)==7 for Q in hits)
assert len(hits)==15480*7//105
expected={key(zip(*(columns[j] for j in Q))) for Q in hits}
assert expected=={k for k in lookup if (1+2,4+8,16,32,64) in k}
print("fixed quartet",len(hits))

def partitions(c=(),n=0):
    if len(c)==7:
        yield c
        return
    for j in range(n+1):
        yield from partitions(c+(j,),max(n,j+1))
def induces(w,q):
    a,b,c,d=q
    return w[a]==w[b]!=w[c]==w[d]
def support(w):
    return reduce(and_,(m for q,m in zip(quartets,mask) if induces(w,q)),U)
parts={w:support(w) for w in partitions()}
assert len(parts)==877
def compatible(Q):
    return reduce(and_,(mask[i] for i in Q),U)
for k in range(6):
    Q=next(Q for Q in hits if lookup[key(zip(*(columns[j] for j in Q)))][0]==k)
    tests=[compatible(set(Q)-{j}) for j in Q]
    choices=[[w for w,s in parts.items() if induces(w,quartets[q])
              and all(s&t for h,t in zip(Q,tests) if h!=q)] for q in Q]
    print(k+1,list(map(len,choices)))
    assert all(len(z)==1 for z in choices)
    assert key(zip(*(z[0] for z in choices)))==key(zip(*(columns[j] for j in Q)))
```

#### `extend.py`

```python
"""Eighth-leaf extension test, separate from the cover computation."""
from itertools import combinations,product
from collections import defaultdict
from audit import trees,read

def paths(t):
    adj=defaultdict(list)
    for a,b in t:
        adj[a].append(b)
        adj[b].append(a)
    p={}
    for x in range(8):
        s=[(x,{x})]
        while s:
            v,z=s.pop()
            if v>=0: p[x,v]=z
            s.extend((w,z|{w}) for w in adj[v] if w not in z)
    return p

def hulls(c,p):
    return {s:set.union(*(p[c.index(s),i] for i,v in enumerate(c) if v==s)) for s in set(c)}

def display(h):
    return sum(map(len,h.values()))==len(set.union(*h.values()))

def options(c,h,p):
    return [s for s in h if all(p[7,c.index(s)].isdisjoint(h[t]) for t in h if t!=s)]

def extend(cols):
    allowed=[set() for _ in cols]
    for p in paths8:
        hs=[hulls(c,p) for c in cols]
        bad=[j for j,h in enumerate(hs) if not display(h)]
        assert bad
        if len(bad)!=1: continue
        j=bad[0]
        choices=[sorted(set(c)) if i==j else options(c,h,p)
                 for i,(c,h) in enumerate(zip(cols,hs))]
        allowed[j].update(product(*choices))
    target=set(zip(*cols))
    assert set.intersection(*allowed)==target
    for k in range(1,8):
        good=[idx for idx in combinations(range(7),k)
              if set.intersection(*(allowed[i] for i in idx))==target]
        if good:
            print([len(a) for a in allowed],len(target),k,len(good),good[0])
            return
paths8=[paths(t) for t in trees(8)]
assert len(paths8)==10395
for _,cols in read(7): extend(cols)
```

#### `certificates.py`

```python
"""Construct explicit connected-state extensions on witnesses for all deletions."""
from itertools import product
from pathlib import Path
from collections import defaultdict
import json
from audit import read,trees

def assign(t,c):
    # Equal-state components = one plus the number of changing edges in a tree.
    k=len(set(c))
    def score(w): return 1+sum(w[u]!=w[v] for u,v in t)
    for labels in product(sorted(set(c)),repeat=5):
        w=c+''.join(labels)
        if score(w)==k:
            return w
    raise ValueError("No assignment")

def check(t,words):
    assert len(t)==11
    adj=defaultdict(set)
    for a,b in t:
        adj[a].add(b)
        adj[b].add(a)
    assert sorted(adj)==list(range(12))
    assert all(len(adj[j])==(1 if j<7 else 3) for j in range(12))
    def connected(S):
        todo=[min(S)]
        seen=set(todo)
        while todo:
            a=todo.pop()
            for b in adj[a]&S-seen:
                todo.append(b)
                seen.add(b)
        return seen==S
    assert connected(set(adj))
    for w in words:
        assert len(w)==12
        for s in set(w):
            assert connected({v for v in adj if w[v]==s})

def parsimony(t):
    nodes=defaultdict(list)
    for x,y in t:
        nodes[x].append(y)
        nodes[y].append(x)
    def test(c):
        # Binary Fitch recurrence, rooted on leaf 0's pendant edge.
        def combine(u,v):
            A,a=u
            B,b=v
            return A&B or A|B, a+b+int(not A&B)
        def solve(v,p):
            if v<7: return {c[v]},0
            return combine(*(solve(w,v) for w in nodes[v] if w!=p))
        _,cost=combine(({c[0]},0),solve(nodes[0][0],0))
        return cost==len(set(c))-1
    return test

tests=[]
for edges in trees(7):
    t=[(u%12,v%12) for u,v in edges]
    tests.append((t,parsimony(t)))
out={"format":"Leaves 0..6, internal vertices 7..11. The digit at position v of a state word labels vertex v. Omitted column indices are zero-based.","matrices":[]}
for index,(_,cols) in enumerate(read(7),1):
    found=[[] for c in cols]
    for t,test in tests:
        missing=[i for i,c in enumerate(cols) if not test(c)]
        assert missing
        if len(missing)==1: found[missing[0]].append(t)
    records=[]
    for j,options in enumerate(found):
        t=options[0]
        words={i:assign(t,c) for i,c in enumerate(cols) if i!=j}
        assert all(w[:7]==cols[i] for i,w in words.items())
        check(t,words.values())
        records.append(dict(omitted=j,tree_count=len(options),edges=t,states=words))
    print(index,[len(x) for x in found])
    out["matrices"].append(dict(index=index,columns=cols,deletions=records))
Path("certificates.json").write_text(json.dumps(out,indent=2)+"\n")
```

### Full enumeration

#### `build.py`

```python
from pathlib import Path
from shapes import write_shapes
for n in [7,8,9,10]:
 p=Path(str(n));p.mkdir(exist_ok=True)
 print(n,[v for f,v in write_shapes(n,p)])
```

#### `pivots.py`

```python
"""Check shape coverage and rejected pivot counts by Burnside and cuts."""
from functools import lru_cache
from itertools import combinations,permutations
from math import prod,factorial
from pathlib import Path

def cycles(p):
    left=set(range(len(p)))
    result=[]
    while left:
        i=min(left)
        length=0
        while i in left:
            left.remove(i)
            length+=1
            i=p[i]
        result.append(length)
    return tuple(sorted(result))

states=list(map(cycles,permutations(range(5))))
@lru_cache(None)
def fixed(g):
    v=sum(prod(sum(z for z in h if k%z==0) for k in g) for h in states)
    assert v%120==0
    return v//120

def count(f):
    records=[list(map(int,s.split())) for s in f.read_text().splitlines()]
    (n,order,*splits),*group=records
    full=(1<<n)-1
    assert len(set(map(tuple,group)))==len(group)==order
    assert len(set(splits))==len(splits)==n-3
    assert all(2<=x.bit_count()<=n-2 and x%2==0 for x in splits)
    assert all(x&y in (0,x,y) for x,y in combinations(splits,2))
    # Cutting edges refines the equivalence relation on the leaves.
    edges=splits+[1<<i for i in range(n)]
    displayed=set()
    for k in range(5):
        for cuts in combinations(edges,k):
            blocks=[full]
            for x in cuts:
                blocks=[u&v for u in blocks for v in (x,full^x) if u&v]
            displayed.add(tuple(sorted(blocks)))
    total=0
    for g in group:
        assert sorted(g)==list(range(n))
        image=[0]*(1<<n)
        for i,j in enumerate(g):
            for m in range(1<<i):
                image[m+(1<<i)]=image[m]|(1<<j)
        assert {min(image[x],full^image[x]) for x in splits}=={min(x,full^x) for x in splits}
        total+=fixed(cycles(g))-sum(tuple(sorted(image[x] for x in B))==B for B in displayed)
    assert total%order==0
    return total//order,factorial(n)//order

for n in (7,8,9,10):
    fs=sorted(Path(str(n)).glob("shape-*.txt"),key=lambda f:int(f.stem.split('-')[1]))
    pivots,sizes=zip(*map(count,fs))
    assert sum(sizes)==prod(range(1,2*n-4,2))
    print(n,fixed((1,)*n),sum(sizes),sum(pivots),pivots)
```

#### `adapt.py`

```python
"""Enumeration extension for retiredrats' finite-frontiers solver (fd18fec2).
Only use with the pinned version. No solver source redistribution needed."""
from pathlib import Path
source=Path('prior.cpp').read_text()
def modify(a,b):
    global source
    assert source.count(a)==1, a
    source=source.replace(a,b)
modify('vector<int> cover_witness;', r'''
// Local extension. Each distinct column with a shared rejection signature
// replaces its representative independently. Keep every cover, including
// larger ones, rather than stopping at the first.
vector<vector<int>> aliases;
int special;
long long covers=0, hits=0;
void recover(const vector<int>& selected, vector<int>& family, size_t at) {
  if (at < selected.size()) {
    for(int c:aliases.at(selected[at])) {
      family.push_back(c);
      recover(selected,family,at+1);
      family.pop_back();
    }
    return;
  }
  ++hits;
  for(int c:family) {
    for (int i=0;i<n;i++)
      for (int j=0;j<r;j++)
        if (parts[c][j] & (1<<i)) cout<<j;
    cout<<" ";
  }
  cout<<"\\n";
}
'''.replace('\\\\n','\\n'))
modify('    cover_witness = selected;\n    return true;', '''    ++covers;
    vector<int> family{special};
    recover(selected, family, 0);
    return false;''')
modify('        map<vector<int>, int> signatures;', '''        map<vector<int>, int> signatures;
        aliases.clear();
        special=i;''')
modify('            if (!h.empty() && signatures.emplace(h, j).second) {','''            if(h.empty()) continue;
            auto idx=signatures.emplace(h, int(aliases.size()));
            if (idx.second) aliases.emplace_back();
            aliases.at(idx.first->second).push_back(base_columns[j]);
            if (idx.second) {''')
source=source[:source.index('          if (compact_decision(')]+'''          compact_decision(rows, use, base_count, threshold);
        }
      }
    }
  cerr << argv[1] << " " << orbits << " " << cover_checks << " " << covers << " " << hits << "\\n";
}
'''
Path('enumerate.cpp').write_text(source)
```

#### `second.py`

```python
from pathlib import Path
s=Path("enumerate.cpp").read_text()
a="if (open_count == 0)\n    return true;"
b="bool answer = large_cover(small, SmallBits(words), avail, {}, target);"
assert s.count(a)==s.count(b)==1
s=s.replace(a,"""if (open_count == 0) {
    ++covers;
    vector<int> family{special};
    recover(selected, family, 0);
    return false;
  }""").replace(b,"bool answer = false;")
Path("transpose.cpp").write_text(s)
```

#### `catalogue.py`

```python
"""Classify rows up to relabelling, states per column and unordered columns."""
from collections import Counter,defaultdict
from itertools import permutations, product,chain
from math import factorial
from pathlib import Path
import sys
def normalize(c, p):
 d={}
 return ''.join(d.setdefault(c[i],str(len(d))) for i in p)
def canon(cols):
 n=len(cols[0])
 profiles=defaultdict(list)
 for i in range(n):
  z=tuple(sorted((len(set(c)),c.count(c[i])) for c in cols))
  profiles[z].append(i)
 best=None
 for blocks in product(*(permutations(v) for _,v in sorted(profiles.items()))):
  p=list(chain.from_iterable(blocks))
  w=tuple(sorted(normalize(c,p) for c in cols))
  if best is None or best>w: best=w; mult=1
  elif best==w: mult+=1
 return best,mult
def strip(cols):
 rows=sorted(set(zip(*cols)))
 return [''.join(c) for c in zip(*rows)]
def collect(n):
 found={}; raw=0
 for f in sorted(Path(str(n)).glob('*.hits')):
  for line in f.read_text().splitlines():
   cols=line.split()
   assert len(cols)>=7 and all(len(c)==n and len(set(c))<=5 for c in cols)
   raw+=1
   c,m=canon(cols)
   if c in found:assert m==found[c]
   found[c]=m
 print(n,'raw',raw,'canonical',len(found),'row-labelled',sum(factorial(n)//m for m in found.values()))
 print('k, distinct rows, arities',Counter((len(c),len(strip(c)[0]),tuple(sorted(len(set(w)) for w in c))) for c in found))
 cnt=Counter(canon(strip(c))[0] for c in found)
 print('distinct compressed patterns',len(cnt))
 Path(str(n),'catalogue.txt').write_text(''.join(f'{found[c]} '+' '.join(c)+'\n' for c in sorted(found)))
if __name__=='__main__':
 for arg in sys.argv[1:]: collect(int(arg))
```

#### `replay.sh`

```sh
#!/bin/sh
set -eu
py=${PYTHON:-python3}
cxx=${CXX:-c++}
"$py" -B seven.py
"$py" -B extend.py
"$py" -B build.py
"$py" -B pivots.py
"$py" -B adapt.py
"$py" -B second.py
"$cxx" -std=c++17 -O3 enumerate.cpp -o enumerate
"$cxx" -std=c++17 -O3 -DSECOND_COVER transpose.cpp -o transpose
"$cxx" -std=c++17 -O3 -DMASK_WORDS=32 enumerate.cpp -o enum10
for f in 7/shape-*.txt 8/shape-*.txt 9/shape-*.txt; do
  ./enumerate "$f" 5 6 > "$f.hits"
  ./transpose "$f" 5 6 > "$f.replay"
done
for f in 10/shape-*.txt; do
  ./enum10 "$f" 5 6 > "$f.hits"
done
"$py" -B catalogue.py 7 8 9 10
"$py" -B audit.py 7 8 9 10
```
