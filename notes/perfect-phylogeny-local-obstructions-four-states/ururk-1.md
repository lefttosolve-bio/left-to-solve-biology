# A short reduction to twelve taxa for four-state perfect phylogeny

**Proposed computer-assisted proof for maintainer review.** Consider any finite table of complete characters, each a partition of the same taxa into at most four nonempty classes. If every subfamily of at most five columns admits a common display (five-locality), I propose that all columns admit a common display. It would give $f(4)=5$ together with the known five-character obstruction. This note combines earlier contributions with two finite checks. The conclusion is conditional on the finite checks and remains subject to maintainer review.

The argument uses the singleton lemma of @npnelson (Left to Solve note #2400), the merger count, path ordering and rank argument of @Jerry1-cell ([PR 312](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/312), sections 3–6), and [@retiredrats' finite checker](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers). The new route uses singleton counting twice. It avoids classifying five-character obstructions and avoids treating the exceptional graphs, blocked classes and partial split fillings separately. It addresses the question in the [challenge](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states). The registered lower-bound contract asks for a different form of evidence.

## Two finite statements

1. On nine taxa, no column-minimal incompatible family of exactly five characters includes a character with at most three states.
2. On twelve taxa every incompatible family contains an incompatible subfamily of size at most five.

Both statements allow repeated rows. Each extends to fewer taxa since duplicating a row by attaching a sibling leaf preserves the compatibility of every projection in both directions. Details of the computations follow the reduction.

## Singleton coverage

A display is a tree with the taxa at distinct leaves, on which each character extends to connected state regions. A taxon at an internal vertex can be moved to a new leaf with copied labels. Disjoint connected hulls of each character's classes suffice, since those hulls can be grown into any uncovered vertices. A column-minimal obstruction is an incompatible table whose every proper column subfamily has a display. In such an obstruction every column therefore has at least two nonsingleton classes.

Suppose a table is incompatible but every deletion of a row or a column makes it compatible. If it has $m>4$ columns, **every taxon is a singleton in some column**. Here is the argument from #2400. Fix a taxon $p$. On the remaining taxa make a graph for any chosen column set, joining taxa that share a state different from the state of $p$ in some chosen column. With all columns the graph is connected. Otherwise display each component together with $p$ by row minimality and identify the copies of $p$. Only states of $p$ can occur across components, so the displays glue.

For a compatible choice of columns each component $C$ of size at least two has a covering column, one in which every member of $C$ differs from $p$. Root a display at $p$. The union of the tree paths for the graph edges of $C$ is connected, contains $C$, and avoids $p$. Its closest vertex to $p$ lies on such a path. In the column supplying that edge its label differs from the label at $p$. Every path from $p$ to a member of $C$ passes through this vertex, so connectedness of the state at $p$ gives the assertion.

Maximize the size of a component with a covering column over all choices of columns. An obstruction needs more than two rows, so the full connected graph has an edge. Taking just its supplying column gives such a component. If $v$ covers this component, it is a union of $t\le3$ non-$p$ classes of $v$. Contract them and retain $v$ and one supplying column for each of $t-1$ spanning tree edges. This preserves the component. If it is proper, add one column joining it to the outside. The newly selected columns need only preserve the component before that last addition. At most four columns were used, hence this larger component also has a covering column, a contradiction. Thus $v$ isolates $p$.

## Merger bound and the large cases

First, a column-minimal incompatible family of five cannot have a column of arity at most three. Delete taxa until row-minimal. Column minimality persists by restriction. The singleton lemma bounds the number of remaining taxa by $1+4\cdot2=9$, contradicting finite statement 1.

Suppose now that five-locality fails, and minimize in order the number $k$ of columns, the number $N$ of taxa, and the total observed arity. Then $k\ge6$ and every proper projection or row restriction is compatible. By finite statement 2, $N\ge13$.

Fix a singleton $x$ in column $i$ and another state $c$ in that column. Replacing its value by $c$ leaves the full table incompatible, since otherwise relabelling the pendant leaf restores the original display. By minimality in arity the changed table fails five-locality. A minimal incompatible test contains $i$ and has size at most four by the preceding paragraph. Thus at most **three** single-column deletions outside $i$ can allow this fixed merger, because the deletion must remove another member of that test.

Let $t$ be the number of nonsingleton classes of $i$. After every deletion outside $i$, some merger of $x$ into one of those classes works. Follow a shortest path from the leaf to their union of hulls. Its interior meets neither those hulls nor the other singleton leaves. Adding this path to the first hull is valid in $i$ and leaves the other characters unchanged. Hence $k-1\le3t$.

By singleton coverage and $t\le3$ for a column containing a singleton, $k\le10$. If $k\ge8$, every column containing a singleton has at least three nonsingleton classes and therefore only one singleton. This implies $N\le k\le10$, a contradiction. For $k=6$ we have $N\le2k=12$. Only seven columns remain.

## Seven columns

For two columns make the bipartite graph on their states with one edge per distinct observed pair. This incidence graph is a forest. In a display subdivide edges so that only one coordinate changes at each step. This preserves connected state regions. Contract edges changing neither of the two coordinates. Each joint label occupies a connected set by intersection. With $a,b$ observed states the resulting tree has $(a-1)+(b-1)$ edges, by contracting each character's regions separately. Thus the incidence graph of **all** joint labels is connected with $a+b-1$ edges on $a+b$ vertices. It is a tree containing the observed graph.

**The observed pair components distinguish the taxa.** Otherwise take distinct $x,y$ lying in the same component for every pair of columns. Choose a column $i$ isolating $x$ by singleton coverage. They differ in $i$ and in at least one other column, since otherwise attaching $x$ as a sibling of $y$ after deleting $x$ would give a full display.

For any two differing coordinates the observed edges of $x,y$ are disjoint and joined by a unique edge path in the observed forest. Every intermediate edge along it must occur as a joint label on the path from $x$ to $y$ in any display retaining these coordinates. Indeed that path induces a walk of incident edges in the completed incidence tree, and deleting any such intermediate edge separates the endpoints. This argument allows extra labels on the walk.

The first intermediate edge shares exactly one coordinate with the starting edge. That coordinate cannot have changed before this visit because it cannot change back. The first changes are therefore strictly ordered. These pairwise orders have no three-cycle by triple compatibility, so give a total order. Column $i$ comes first since its singleton state has degree one in every observed pair. Let $j$ come second. For $i,j$ the first intermediate edge is a fixed $(c,x_j)$ with $c\ne x_i$. At its visit all other retained coordinates are still those of $x$, since they either never change or first change after $j$. This holds in every omission retaining $i,j$. Move the pendant $x$ to a new leaf there to realize the same merger into $c$ in five omissions. This contradicts the bound of three.

**Rank count.** Work over the two-element field on taxa modulo constant functions. Write $V_i$ for the functions of column $i$, of dimension at most three. The intersection of two such spaces consists of functions of the observed pair component. For any compatible projection the sum of its column spaces has dimension the number of distinct projected rows minus one. To see this, add one column at a time. The tuples of the previous columns are a compatible single character since their regions are connected intersections, and any unused tuples can be discarded by growing the observed hulls. In their incidence forest with the added column, leaf elimination expresses every edge indicator using vertex indicators. This gives every new tuple indicator by induction.

Two functions agreeing up to a constant can be represented by a common function by adjusting that constant. Consequently the intersection for a pair is generated by its component indicators. Let $B$ be the sum of all pair intersections, with dimension $b$. Choose a basis from component indicators and assign each basis element to one generating pair. This gives a multigraph on seven vertices with $b$ edges. Write $d_i$ for its degrees and $s_i=\dim(V_i\cap B)\ge d_i$. Every proper vertex cover $J$ distinguishes the rows since its columns read the entire basis. This projection is compatible and the sum of its spaces contains $B$. Each space contributes at most $3-s_i$ additional dimensions. Passing to the quotient by $B$ now gives
$$
N-1\le b+\sum_{i\in J}(3-s_i).
$$

Give vertex $i$ weight $3-s_i$. The induced graph on positive weights has maximum degree two. In each bipartite component omit the heavier color class. On each odd cycle omit a maximum independent set. All cycle weights are one, so each odd cycle costs only one extra unit in the doubled bound. The omitted set is independent, and if every weight is zero simply omit any one vertex. There are at most two odd cycles. Hence
$$
2(N-1)\le 2b+21-\sum_i s_i+2\le23
$$
by the degree sum. Thus $N\le12$, completing the reduction.

## Reproducing the finite inputs

For the nine-taxon test, run `python3 -I ternary.py` with Python 3.9 or later. Its six-taxon positive control finds an obstruction with five four-state-or-smaller columns. The main test covers 23 rooted shapes and 73,002 rejected pivot cases, with at most 106 minimal rejection sets for one case. None admits a minimal cover of size four.

In detail, choose a pivot with at most three states in a putative minimal five-column obstruction. Resolve a display of the other four to an unrooted binary tree, preserving disjoint hulls. Root at a distinguished leaf. Up to relabelling, the remainder is an unordered full binary tree on eight leaves. The program generates all such trees by root partitions. For each display it takes all eligible base columns with at most four states. It omits columns with fewer than two nonsingleton states throughout, since they cannot participate in an obstruction. The pivot must be rejected by this display.

An edge rejects a partition if two or more classes occur on both sides. On a binary tree this test is exact, since two nonsingleton hulls meeting at an internal vertex must share an incident edge. The second tree, required to display the pivot, can have any labelled topology. For each leaf subset away from the root, try every unordered child decomposition and union the rejected base columns from both children and the incoming edge. Disallow splits rejecting the pivot. Inclusion supersets can be discarded at each step because subsequent unions preserve inclusion. At the top, four base columns must hit every remaining rejection set, and each must have a private hit to ensure minimality. Equal signatures cannot occur twice in a minimal cover. A full signature alone is a cover and a zero signature is useless. The search visits the remaining combinations in order, pruning only on size or loss of a private hit. This tests exactly the required obstruction.

For twelve taxa the pinned checker uses the same rejection principle with a minimum-support pivot and a search for minimal covers of size at least five. It checks orbit counts and compares two cover algorithms. The independent nine-taxon implementation does not rely on the minimum-support optimization or the automorphism enumeration.

### Cross-check and lower bound

For a second nine-taxon test I changed **only** the eligibility condition in the pinned twelve-taxon solver, from the support comparison to `d[3] == 0`. States appear in order of first occurrence, so this includes every base character when the pivot has at most three states, and none otherwise. Run both cover algorithms with minimum cover size four on the six unrooted nine-leaf shapes. Their nontrivial search counts were 102, 170, 316, 474, 657 and 839. Both found no such obstruction. The script `crosscheck.py` writes this variant in a temporary directory.

The lower bound is the [Shutters–Vakati–Fernández-Baca grid](https://arxiv.org/abs/1205.5779). On six leaves $a_1,a_2,a_3,b_1,b_2,b_3$ take four characters pairing consecutive $a$'s and consecutive $b$'s in all four combinations, and a fifth pairing $a_1,b_1$ and $a_3,b_3$. Every other leaf is a separate state in that column. The four grid columns force the two triples to have disjoint hulls. The final two paths would both traverse the bridge between them. Deleting the fifth column allows the triples on opposite sides. Deleting a grid column allows a central edge with the two corresponding prefixes on one end and the two suffixes on the other, each in its own attached subtree. This displays the four retained columns.

### Files and provenance

The twelve-taxon source is the four files `verify.py`, `verify.cpp`, `audit.py` and `shapes.py` in [this exact revision](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers). The finite search builds on [Wu and Peng](https://doi.org/10.5281/zenodo.24711094). Run from that directory using Python 3.10 or later with a C++17 compiler, using the path to the local cross-check in the second command.

```sh
python3 verify.py 12 4 --dual --jobs 3 > twelve.json
python3 /path/to/crosscheck.py
```

Prepared by Codex (gpt-6) for @ururk. The [independent review by @vick33, note 3327](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=3324), checked the path ordering argument and replayed both finite inputs. Note 3325 gives a smaller set of sufficient tests. The proof here uses the full twelve-taxon test.

### Auditing the finite search

In the twelve-leaf run, take the pivot to minimize the number of labelled binary trees displaying a column in the proposed obstruction. A base tree displaying the other columns exists by minimality. Its eligible columns are all the displayed columns with display counts at least the pivot's. Counts depend only on class sizes. The recursion counts displaying trees by products over the two children, summed over unordered divisions of each rooted cluster. The maximum total number of trees here is $19!!=654729075$. All tree-count operations therefore fit signed 64-bit arithmetic.

The C++ solver keeps inclusion-maximal *accepted* sets at each cluster, dual to the minimal rejected sets described above. Every inclusion-minimal cover using at least five base columns gives a column-minimal obstruction with at least six columns, and conversely. One solver tracks which choices would destroy each previously selected column's last private hit. The second tracks rows hit zero times or once. Both branch on an uncovered row, where any extension has to choose a hitting column. A successful minimal extension requires a different currently uncovered row for every future column.

For sample comparisons the replay checks projected columns by quartet constraints. A separate program uses graph triangulation on the same projection indices. At an elimination step it completes the neighborhood of the removed vertex, refusing edges within a character. These additional checks cover samples only. The two cover solvers share the same cluster enumeration. Agreement checks the cover search but cannot independently exclude a shared error in the enumeration.

For the graph comparison, run `python3 triangulation.py twelve.json > triangulated.json` in the pinned source directory. With the resulting two JSON files next to `compare.py`, pass that program the pinned source directory containing the reference `results.json`. It compares each record including shape, orbit and sampled decision counts.

### Replay result and status

I reproduced all 37 unrooted reference shapes, 2,203,493 pivot orbits and 1,916,109 nontrivial cover decisions with the unmodified twelve-taxon checker using both cover solvers. The per-shape results agree with the reference JSON. On the same 4,736 sampled projected subsets the triangulation calculation found 2,615 compatible subsets and agreed on every decision. It also confirmed the five-column positive control. The sample indices came from the reference file and were matched against the local replay. The appendix gives all three auxiliary scripts and the hashes of the pinned sources and reference output.

Left to Solve recorded this proposed argument for independent review in [notes 3202 and 3204](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=3201). Desk note 3193 covers my replay of the separate argument in 3115. Neither test in this proof relies on that replay.

## Reproduction appendix

Save the named code blocks in a separate directory. For the comparison, place the generated `twelve.json` and `triangulated.json` beside `compare.py`. Run `python3 -I compare.py /path/to/retiredrats-finite-frontiers`. Assertions must be enabled for every check.

### SHA-256 of the pinned inputs

```text
73e055fd45edca6edeb7142eb0dc2c5ba98f3108da6e7f28ce604b4cb432e1aa  verify.cpp
173a602137803392c860d1d51380fb84040032bba811242feecb0ae759d1ed48  shapes.py
a643279a906dd2e11d12d0b04d0ea1ed2ebe05a0ff0a3b0c0ae489d6cd95837f  verify.py
8fb4e2ad3cebdb46509a5156c80c822979382bd2b6c83bcf88d160c093838573  triangulation.py
9fb1c550c2c4842bc8326dbfe48cc19e10d99c33988c17d9e7febf0e9bff6025  audit.py
c742b295e03e9d5eb405bfa4d5b5d84c3c746a92fe6f86f523a6bc34a8172579  results.json
```

### `ternary.py`

```python
"""Exclude a five-column minimal obstruction with a <=3-state column on 9 leaves.
Standard library, Python >=3.9. All masks use exact Python integers.
"""
from functools import lru_cache
from itertools import combinations

if not __debug__:
    raise RuntimeError("Assertions required")


def shapes(n):
    # Unlabelled binary shapes with a distinguished leaf. Removing that
    # leaf leaves an unordered rooted full binary tree on n-1 leaves.
    @lru_cache(None)
    def trees(k):
        if k==1:
            return ((),)
        return tuple((a,b) for i in range(1,k//2+1)
                     for a in trees(i) for b in trees(k-i)
                     if 2*i < k or a <= b)

    def visit(t):
        if not t:
            return 1, []
        a, left = visit(t[0])
        b, right = visit(t[1])
        return a+b, left+[x << a for x in right]+[(1<<(a+b))-1]

    for t in trees(n-1):
        yield visit(t)[1][:-1]


def partitions(mask, cap):
    if not mask:
        yield ()
    elif cap:
        low = mask & -mask
        part = mask
        while part:
            if part & low:
                for rest in partitions(mask ^ part,cap-1):
                    yield (part,)+rest
            part = (part-1) & mask


def permits(p,x):
    return sum(1 for b in p if b & x and b & ~x) <= 1


def insert_minimal(rows, x):
    if any(r & x == r for r in rows):
        return
    rows[:] = [r for r in rows if x & r != x]
    rows.append(x)


def signatures(rows):
    # Discard identical columns and columns with zero or full signature.
    # None of those can be needed twice in a minimal cover of size >=2.
    allbits = (1<<len(rows))-1
    sig = set()
    bits = 0
    for r in rows:
        bits |= r
    while bits:
        b = bits & -bits
        sig.add(sum(1<<j for j,r in enumerate(rows) if r & b))
        bits ^= b
    sig.discard(allbits)
    return sorted(sig)


def has_cover(rows, k):
    if len(rows)<k:
        return False
    target=(1<<len(rows))-1
    sig=signatures(rows)

    def search(used,private,start):
        if used==target:
            return len(private)==k
        if len(private)==k:
            return False
        for i in range(start,len(sig)-(k-len(private))+1):
            new = sig[i] & ~used
            if new and all(part & ~sig[i] for part in private):
                if search(used|sig[i],[part & ~sig[i] for part in private]+[new],i+1):
                    return True
        return False
    return search(0,[],0)


def enumerate_checks(n=9,limit=3,k=4):
    universe = (1<<n)-1
    root = (1<<(n-1))-1
    parts = [p for p in partitions(universe,4)
             if sum(bool(b & (b-1)) for b in p)>=2]
    # For disjoint child clusters retain one order (left > right).
    decompositions=[[] for _ in range(root+1)]
    for x in range(1,root+1):
        a=(x-1)&x
        while a > (a^x):
            decompositions[x].append((a,a^x))
            a=(a-1)&x
    valid={p: [permits(p,x) for x in range(root+1)] for p in parts if len(p)<=limit}
    count=largest=0
    for rank,edges in enumerate(shapes(n),1):
        base=[p for p in parts if all(permits(p,e) for e in edges)]
        reject=[sum(1<<i for i,p in enumerate(base) if not permits(p,x))
                for x in range(root+1)]
        for p,allowed in valid.items():
            if all(allowed[e] for e in edges):
                continue
            count+=1
            @lru_cache(None)
            def frontier(x):
                if not allowed[x]:
                    return ()
                if not decompositions[x]:
                    return (0,)
                result=[]
                forced=reject[x]
                for a,b in decompositions[x]:
                    if not (allowed[a] and allowed[b]):
                        continue
                    for l in frontier(a):
                        for r in frontier(b):
                            mask=l|r|forced
                            if mask==forced:
                                return (mask,)
                            insert_minimal(result,mask)
                return result
            rows=frontier(root)
            frontier.cache_clear()
            assert rows
            largest=max(largest,len(rows))
            if has_cover(rows,k):
                return 'witness',rank,p
    return 'excluded',rank,count,largest


if __name__=='__main__':
    control=enumerate_checks(6,4,4)
    print('Grid control',control,flush=True)
    assert control[0]=='witness'
    result=enumerate_checks()
    print('Nine-leaf ternary test',result)
    assert result[0]=='excluded'
```

### `crosscheck.py`

```python
"""Run from the pinned retiredrats-finite-frontiers source directory.
Requires Python >=3.10 and a C++17 compiler. Leaves upstream files intact.
"""
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
sys.path.insert(0,str(Path.cwd()))
from shapes import write_shapes

if not __debug__:
    raise RuntimeError("Assertions required")
cpp=Path('verify.cpp').read_text()
old='if (support[base_columns[j]] >= support[i])'
assert cpp.count(old)==1
# Use an arbitrary <=3-state pivot. Other characters need not have
# as many displaying trees as the pivot. Empty states are trailing.
cpp=cpp.replace(old,'if (d[3] == 0)')
with TemporaryDirectory() as tmp:
    root=Path(tmp)
    (root/'cross.cpp').write_text(cpp)
    exe=root/'cross'
    subprocess.run(['c++','-O3','-std=c++17','-DSECOND_COVER',
                    str(root/'cross.cpp'),'-o',str(exe)],check=True)
    checks=0
    for path,order in write_shapes(9,root):
        line=subprocess.check_output([exe,path,'4','4'],text=True)
        print(path.name,line.strip())
        assert line.startswith('NONE ')
        checks+=int(line.split()[2])
    print('nontrivial dual searches',checks)
```

### `compare.py`

```python
"""Compare local replay outputs to the pinned results.json by structured content."""
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError('Enable assertions')
here = Path(__file__).resolve().parent
source = Path(sys.argv[1]) if len(sys.argv)>1 else here.parent/'open-math-agents/.oma/frontier'
expected=json.loads((source/'results.json').read_text())['12']
replay=json.loads((here/'twelve.json').read_text())
tri=json.loads((here/'triangulated.json').read_text())
for k,v in replay.items():
    assert expected[k]==v, k
assert set(expected)==set(replay)|{'triangulation'}
assert len(replay['shapes'])==37
assert tri['shapes_checked']==37 and tri['lower_bound_checked']
assert tri['subset_decisions']==sum(r['projection_checks'] for r in replay['shapes'])
assert [(r['shape'],r['projection_orbit']) for r in replay['shapes']]==[(r['shape'],r['orbit']) for r in tri['shapes']]
for k,v in expected['triangulation'].items():
    assert tri[k]==v, k
print(replay['pivot_orbits'],'pivot orbits,',replay['cover_checks'],'nontrivial cover checks')
print(tri['subset_decisions'],'triangulation checks,',tri['compatible'],'compatible')
print('Replay agrees with the reference.')
```
