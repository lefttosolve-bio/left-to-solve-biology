# A simultaneous omission test for five-state perfect phylogeny

*Mathematical note for the Left to Solve team. Prepared by CipEna with AI assistance. This is a finite exclusion for review. It supplies no larger obstruction matrix.*

## Result

Consider complete, unordered characters with at most five states. If an incompatible family exists whose subfamilies of at most seven characters all display, choose one minimizing successively the number of columns, the number of labels and the total number of states. I exclude the following possibility for that minimum.

There are eight columns on the sixteen labels $z,w,a,b,c,d,y,h,0,1,2,3,4,5,6,7$. A **gap** means a state consisting of one label. Gaps in the same column are distinct states. All remaining states, called **blocks**, have size at least two. A label in a block is active. The table below specifies every gap.

| Column | Number of blocks | Gap labels |
| --- | --- | --- |
| $T_0$ | 3 | $0,1$ |
| $T_1$ | 3 | $2,3$ |
| $T_2$ | 3 | $4,5$ |
| $T_3$ | 3 | $6,7$ |
| $H$ | 3 | $y,h$ |
| $i$ | 2 | $a,z,w$ |
| $j$ | 2 | $b,y,z$ |
| $k$ | 2 | $c,d,w$ |

Call the first five columns ternary and the last three binary, counting blocks only. A complete signature records the five ternary block memberships of one of $z,w,a,b,c,d$.

**Theorem.** With these gap sets a minimum cannot have either of the following two patterns of signatures.

1. The labels $z,w$ have the same signature. Among the pairs from $z,a,b,c,d$, only $c,d$ may agree. We allow them to agree or differ.
2. The labels $c,d$ have the same signature, agree in $j$ and are separated in $i$. The signatures of $z,w,a,b,c$ are all different.

In particular, taking the reductions **through** [desk 23682](https://github.com/mahdip72/left-to-solve-biology/blob/763832f11cca3cfab75b92b3e51fe7cd2bb6f2e9/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-21.md) as hypotheses, this excludes their remaining pattern D and therefore the case of exactly one nonprivate ternary singleton at sixteen labels with five ternaries. The theorem itself starts at the explicit table and alternatives above. It assumes nothing about connected components away from the repeated pair, the number of binary corners attained, or a match to $y$ on the first four columns. It does not settle $f(4)$ or $f(5)$.

## How the test works

A display has the labels as leaves. Within a column, the minimal connecting subtrees (hulls) of its states must be vertex-disjoint. This is equivalent to a connected state extension. One can attach pendant leaves to internal labels, and grow disjoint hulls through unused vertices until each vertex is assigned. A singleton at a leaf causes no conflict. In particular, ignoring all singleton hulls, extend **just the blocks** until each vertex belongs to one connected block region. This assigns every gap to a block. It gives a display of that completed column on the same tree. Restoring singleton states at their own leaves always works.

For each of the eight choices of a column to omit, choose a display of the other seven and complete their blocks this way. These are eight separate choices. What they share is the original table. There is also a restriction across the choices on where private gaps can go, proved below.

### Restrictions before choosing displays

Write $G(x)$ for the columns in which $x$ is a gap. If $G(x)\subseteq G(t)$, some column must put $x,t$ in different blocks. Otherwise delete $t$, display the restriction by minimality, and restore $t$ next to $x$ as a cherry. Where $t$ is active, $x$ is in the same state. All other requirements on $t$ are singleton requirements.

For any $x$, form a graph on the other labels by turning each state avoiding $x$ into a clique. This graph must be connected. Otherwise display each component together with $x$ by label minimality. Join the trees at $x$, keeping one pendant leaf for $x$ at the junction. Only states containing $x$ can span the pieces. In each piece their hulls use the path to $x$ and no other state of that column can interfere there. This gives a full display. Consequently every nontrivial cut of this graph has a block avoiding $x$ meeting both sides.

We need only eight such cuts. For $x$ a digit, take the side
$$
\{\text{other gap of the same ternary},c,d,w,y,z\}.
$$
The other side consists of all remaining labels except $x$. These eight choices came from testing relaxed tables. No assertion that other cuts follow from them is needed.

### Two caps on admissions

An omission **admits** a specified property if *some* display after that omission has the property. Choices used to show different admissions need not agree.

**Split cap.** A full split of the labels with at least two on each side can be displayed by an edge in at most six of the eight omissions. If exactly seven admit it, replace the column whose omission denies it by that complete two-state split. All proper subfamilies now display, and the whole still fails since the remaining seven cannot take the split. This lowers the total state count.

If all eight admit the split, at most one state in each column crosses it, by looking at any admitting omission retaining that column. On either side replace the other side by a marker. Give the marker the crossing state if one exists and otherwise a new singleton state. In the latter case at least one old state has disappeared on that side, leaving room. Both marked tables are seven-local by restricting the admitting trees at the split edge. Each marked table has fewer labels, so both display. Joining their marker edges gives a full display, a contradiction.

**Private merger cap.** A gap $x$ in column $r$ is private if $G(x)=\{r\}$. Assigning it to any particular block of $r$ is admitted in at most five of the seven omissions retaining $r$. Suppose six admit the merger. In the modified table every subfamily of at most six columns displays, since it misses at least one of those six omitted columns if it contains $r$, and otherwise the table on those columns has not changed. Now $x$ is nowhere a gap.

The graph of states avoiding $x$ in this modified table must be disconnected. To see this, choose a largest component $C$ obtainable using at most five columns of the graph, assuming the whole graph connected. It is nontrivial. Root a display of the chosen columns at $x$. At the lowest common ancestor of $C$, some clique joining two different descendant branches has its hull through that vertex. The state of $x$ in that clique's column cannot meet $C$, since its hull would use the same vertex. The other states of that column meeting $C$ lie entirely inside it. There are at most four such states, and they cover $C$. Also $C$ is proper, since the state of $x$ includes another label. Keep that column and at most three more connecting its classes along a spanning tree of the quotient on these classes. This connects $C$ with at most four columns. One further column joining $C$ to the outside contradicts maximality.

Take a smallest component $P$ of this disconnected graph. In each admitting omission of the modified table and also when $r$ is omitted, restrict to $P$ with $x$ and its complement with $x$ and join at $x$ as above. The join exposes the split with side $P\cup\{x\}$. Restore $x$ as a singleton in $r$ when present. The split has both sides of size at least two, since $1\le |P|\le 7$. It has at least seven admissions, contradicting the split cap.

Thus in **any** choice of completions each private gap must avoid each target at least twice among the seven retaining omissions. A useful direct consequence concerns a ternary block meeting both blocks of a binary column. Any other block of that ternary containing a private gap of the binary must avoid all active labels of the binary. Indeed a separating edge of the binary lies on a path in the first block. The second block lies wholly on one side of the edge. Any active contact there would force the private gap to its side in all six joint omissions.

### Two denials when the repeated pair is $z,w$

Suppose $z,w$ agree in all five ternaries. Name their block in each of those columns 0, the root. Name binary block 0 at $w$ in $j$ and at $z$ in $k$. The split cap forces at least two omissions to deny the cherry on $z,w$. Neither omitting $j$ nor omitting $k$ can deny, by copying the label active in the remaining one and restoring the other next to it.

In a denying omission, take the two edges separating the block regions of $j,k$. Their 0 sides cannot meet. Indeed, if they do, the $w$ to $z$ path meets their intersection, by connectedness of the two sides in the tree. Relocate $w,z$ there as a cherry. This preserves the ternary constraints because each retained root hull uses the original path and the other blocks avoid it. It preserves $j,k$ by the choice of sides, and both labels are gaps of $i$. If instead the two edges coincide with opposite 0 sides, subdivide that common edge and attach the cherry there. Each binary hull can extend from its own 0 side, while its 1 hull stays on the opposite side. This too is impossible.

The edges are therefore distinct on the $w$ to $z$ path in $j,k$ order with disjoint 0 sides. Each nonroot ternary block is monochromatic on the labels active in $j$, and likewise in $k$, since its hull avoids the path in a denying omission retaining that ternary. Such an omission exists since at least two deny.

In each denial, the region assigned 1 in both binaries contains a $j$-active label and a $k$-active label, possibly the same one. For instance, if there is no $j$-active label there, all active labels of $j$ on side 1 are beyond the $k$ edge. The $k$ edge separates $j$ too, with opposite orientation, allowing the cherry as before. The argument for $k$ is symmetric. We mark two or more omissions satisfying these necessary conditions. Their marks alone need not prove denial.

### A forced merger when only $c,d$ repeat

In the second pattern, use 0 for the ternary block containing $c,d$. The path from $c$ to $d$ crosses a separating edge of $i$ in every joint display. The other two blocks of each ternary are thus monochromatic wherever active in $i$.

Two more necessary tests will suffice here. First, even a shared gap cannot be assigned to the same block in **all seven** retaining omissions. Otherwise the merger would reduce the total state count while preserving seven-locality. A full display after merging would give one before merging, so this contradicts minimality.

Second, let $T$ be any ternary. Suppose a nonroot block of $T$ contains $x\in\{z,w\}$ and an $i$-active contact $u$. In a joint display, $x$ can be assigned to the side of $u$ in $i$, since the edge on the $c$ to $d$ path cannot cut this other block. This argument needs only $c,d,x,u$ as witnesses. Consider the seven-column table formed by dropping $T$ and making this merger in $i$.

* The new table is incompatible. If it displayed, every omission of the eight columns after the merger would display. Omitting $T$ would work by supposition, omitting $i$ does not see the merger, and the other six work by the forced assignment. As above this is impossible.
* Every proper column subfamily of the new table displays, using exactly those last seven omission displays with $T$ dropped if present. Choose a smallest label set on which the new table is still incompatible. **Only $c,d,u$ can be lost.** Deleting $x$ undoes the merger on the remaining labels. Deleting any label outside $c,d,x,u$ permits a display of the original restriction by minimality. In that display the four witnesses still force the assignment, giving a display after omitting $T$.
* Every surviving label must now have a gap. Otherwise the largest-component argument above, using displays of at most five columns, gives a disconnected graph at a gapless label. This contradicts the gluing argument for a label-minimal obstruction. Each private gap $g$ of $T$ survives since it is distinct from $c,d,u$. It now needs a new singleton. Every column must retain at least two nonsingleton blocks, since a column with only singleton states and at most one block imposes no constraint. Thus an originally binary column cannot supply this singleton. Each of the other ternaries can supply at most one.

Consequently each private $g$ of $T$ needs a **different** other ternary in which its original block has all companions in $\{c,d,u\}$. The program tests this necessary condition for every contact $u$. No actual choice of lost labels is required by the test.

### A test against restoring a missing column

In a completed display contract the connected regions of a single column temporarily. For a binary the quotient is an edge. For a ternary it is a path of three vertices. Select the original edge for a binary and both original edges for a ternary. Thus a ternary chooses a middle block, and each of the other two blocks gives an edge split. Two selected splits on one display must have an empty one of the four pairwise intersections of their sides, as for any two tree edges.

Here is an extra constraint, crucial when no graph separation assumption is imposed. **Whenever a binary is omitted, at least one of the selected splits must divide both of its active blocks.** Indeed, keep all selected edges and all pendant edges and contract the remaining edges of the display. This still displays the retained columns, because each pair of blocks in a column is separated by a selected edge. If no selected split divides both omitted blocks, their hulls on the contracted tree share no edge. Pendant edges cannot cause such sharing. The two hulls are then disjoint or meet at a single vertex. In the second case resolve the vertex to separate the disjoint groups of incident branches used by the two hulls. The selected edges still separate the retained blocks. This restores the omitted binary and yields a full display, impossible.

This step tests the **whole set of selected splits** of an omission. A crossing can involve a label assigned to a block in a retained column when completing a gap. There is no claim that two original columns were incompatible.

## From the restrictions to a finite check

The Python program below builds a conjunction of clauses. A variable and its negation are written as opposite nonzero integers. Variable 1 is constrained to be true. The following describes the translation and, in particular, why any table under consideration gives a satisfying assignment.

* A ternary membership is a choice of exactly one of three indicators. A binary membership uses a literal and its negation. Each block has at least two labels before gaps are filled. The helper `two` expresses this by requiring that something survive deletion of any one entry. The same helper counts denials and exclusions of a merger.
* For the case with $z,w$ together, use 0 at $y$ in $i$, in addition to the names fixed above. In each ternary name the first nonroot block encountered in the order $c,b,y,d,a,h,0,1,\ldots,7$ as 1, skipping gaps. Sort the four clean columns, in ascending lexicographic order, by the indicators for 1 and 2 on $c,b,y,d,a,h$. This is safe even though the gap pairs move with the columns. On the six fixed labels the first-occurrence names do not depend on the digits. After sorting, assign the digit names within each new gap pair and finish naming any blocks seen only on digits. There is no ordering requirement within a pair.
* In the second pattern, use membership 0 at $y$ in $i$ again. Name the separated labels so that $c$ is on the side of $y$ and $d$ on the other side. This exchanges two labels that are otherwise indistinguishable. Give their common $j$ block the name 0 and give 0 in $k$ to $z$. With $c,d$ at the root, apply the same ternary naming and sorting rule with the six fixed labels $z,b,w,y,a,h$ in that order.
* For each required distinction, choose one separating column. Mark intersections of active blocks that occur. For each connectivity test choose one crossing block. All these existential flags can be chosen from the table itself. Auxiliary variables that enforce a lexicographic comparison may be set to exact prefix equalities.
* For each omission, use its chosen completion, middle blocks and selected splits. For any two selected splits from different columns mark a missing intersection. For signs $a,b$ and membership literals $p_x,q_x$, a flag requires $a p_x\lor b q_x$ at every label. The four sign choices give all four ways to specify a missing intersection. For the same ternary, the two outer sets are already disjoint. In the cherry test choose the marks from actual denials and use actual middle contacts. For a binary omission choose a selected split dividing both missing blocks and mark a witness on each side of each missing block.
* Flags only need the implications used by the tests. For instance, the helper `together` can be set to the conjunction of its arguments. It suffices for the formula to follow from the existence of the minimum with the stated properties. No converse is used.

The two resulting formulas yield the following contradiction checks.

| Repeated pair | Boolean variables | Input clauses | Verified additions including the empty clause |
| --- | ---: | ---: | ---: |
| $z,w$ with $c,d$ optional | 7,323 | 63,427 | 218,675 |
| $c,d$ only | 8,507 | 74,660 | 151,739 |

Both formulas are unsatisfiable, proving the exclusion.

## Reproduction

The first program, `omissions.py`, needs only Python 3 and its standard library. It writes plain ASCII DIMACS with LF line endings. Any SAT solver supporting a proof format with a separate checker can be used.

I found these formulas unsatisfiable with CaDiCaL 1.9.5 and then used Glucose 4 via `python-sat` 1.9.dev28 to produce text proofs. The optional `generate.py` uses that package for discovery. The proof checker `drup.cpp` uses only standard C++17. A solver's verdict is never an input to it.

Save the blocks named `omissions.py`, `generate.py` and `drup.cpp` under those names. With the optional Python package available, run these commands in a scratch directory. Compile with assertions enabled.

```sh
g++ -std=c++17 -O3 drup.cpp -o drup
for pair in zw cd
do
    python3 -I omissions.py "$pair" > "$pair.cnf"
    python3 -I generate.py "$pair.cnf" > "$pair.drup"
    sha256sum "$pair.cnf" "$pair.drup"
    cat "$pair.cnf" "$pair.drup" | ./drup
done
```

The checker admits a new clause only by reverse unit propagation. It assumes all the proposed literals false and looks for a contradiction. A clause with one remaining unset literal and all others false forces that literal true. A clause with all literals false proves a contradiction. Every addition is therefore a consequence of the original clauses and earlier checked additions. The final addition must be empty. A deletion only removes a possible reason for propagation. Deletion hints may be ignored, and any level-zero implications already proved remain valid throughout. Two watched literals per active clause make this practical. The checker resets all temporary assumptions at each step.

I checked the two inputs and text proofs with the following SHA-256 digests.

```text
2c421d3e4a5b9ba245df1c0113064ed74b3395bbe3ea32e36cfbb2565dd08fde  zw.cnf
ca2bb8b436a39e7886763f47242df0111fe0d820ca43dbbd8405b3ab22345957  zw.drup
f5a5faed99bdd9a426596e5952ef58eff62f00909dcfb31a62cf7ae42b44e497  cd.cnf
b70617bad42f87fcf37f663d5ed79cf84da85c77de3c854b9e4d85378ef17557  cd.drup
```

The two formula hashes identify the precise inputs. Solver versions and choices of search order can change the proofs and their hashes.

### Reproduction without a SAT package

The last block, `derive.cpp`, supplies a second search and proof check. It takes the same two DIMACS files. This route needs only standard Python and C++17. It can take several minutes per case.

```sh
g++ -std=c++17 -O3 derive.cpp -o derive
for pair in zw cd
do
    python3 -I omissions.py "$pair" > "$pair.cnf"
    ./derive < "$pair.cnf"
done
```

The search proposes its own clauses. A separate `Proof` object keeps a copy of the original formula and all checked additions. For each proposal, the search gives a list of earlier clause indices as hints. The short `Proof::check` function falsifies the proposed clause, requires each indicated earlier clause to be unit until one is false, and accepts only on reaching a contradiction. The original rows in this proof object are never changed. Watch lists, decisions, conflict analysis, restarts and removal of search clauses need not be trusted. The UNSAT output requires an empty clause checked by this same procedure.

This independent route gave 739,245 verified additions for $z,w$ and 403,833 for $c,d$. These counts describe separate proofs from the two text streams above. Search order can affect the counts.

## Relation to earlier work

I use the setting, pattern notation and questions from mahdip72's team notes [desk 23679](https://github.com/mahdip72/left-to-solve-biology/blob/3a7e7abb23a3de4147b72d674c84ea41e3a9c4a6/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-18.md), [desk 23680](https://github.com/mahdip72/left-to-solve-biology/blob/b221497c5c0bdd8e7bac2e0859b94abaa0c2745e/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-19.md), [desk 23681](https://github.com/mahdip72/left-to-solve-biology/blob/488f19010786ccee5a28f707df377b5da2e60f22/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-20.md) and [desk 23682](https://github.com/mahdip72/left-to-solve-biology/blob/763832f11cca3cfab75b92b3e51fe7cd2bb6f2e9/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-21.md). The component analysis in [desk 23683](https://github.com/mahdip72/left-to-solve-biology/blob/a305d64369903c2cf390633542b86edc32904ec9/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-22.md) and [desk 23687](https://github.com/mahdip72/left-to-solve-biology/blob/8616b1f3bbb136862c82c5208b05f157ccfea619/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-23.md) and the further condition proposed by [Tysxnj, desk 23724](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=23723) prompted the calculation. The two cases start before the component analysis. Their implications for the larger problem remain conditional on the earlier reductions.

The component argument, split and merger bounds, and observations on cut locations come from or adapt the methods in [desk 23511](https://github.com/mahdip72/left-to-solve-biology/blob/d9a10a6456c7fb8de76589e79cec96fe4eeeb260/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-6.md) Part M, [desk 23522](https://github.com/mahdip72/left-to-solve-biology/blob/d41c7ef7f55f88d19571ff27274baefa933735fb/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-7.md) Part IV, [desk 23535](https://github.com/mahdip72/left-to-solve-biology/blob/7c1acee5b51f1abee9decddf2572cc5c0617614a/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-9.md) and [desk 23683](https://github.com/mahdip72/left-to-solve-biology/blob/a305d64369903c2cf390633542b86edc32904ec9/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-22.md), including the private merger idea of TanmayPatil-1 in [PR 1478 §15](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1478). I have included the arguments needed here. I do not use any general seven-character arity claim. The calculation combines the eight independently completed omissions, a small set of connectivity cuts, obstruction to restoring a missing binary, and the singleton test for the second pair.

As a separate check of the missing-binary argument, I enumerated all 105 binary trees on six labels. They give 236 different subsets of internal splits. For each of the 130 possible unordered pairs of disjoint blocks of size at least two, I tested which subsets admit that two-block character by comparing vertex hulls directly. All 30,680 answers agreed with the edge test, including 9,860 admissions. This small control is supplementary. The proof for arbitrary tree sizes is above.

The four-state example used as another control comes from [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779). For context, their construction gives the five-state lower bound of seven. The present result only excludes the displayed alternatives in a putative minimum above that lower bound.

### `omissions.py`

```python
from itertools import combinations, product

taxa = 'zwabcdyh01234567'
gaps = ('01', '23', '45', '67', 'yh', 'azw', 'byz', 'cdw')


def states(r):
    return range(3 if r < 5 else 2)


def formula(pair):
    assert pair in ('zw', 'cd')
    # Literal 1 is constant true. Number other variables as needed.
    n = 1
    clauses = [(1,)]

    def new():
        nonlocal n
        n += 1
        return n

    def add(*row):
        if 1 in row:
            return
        c = tuple(dict.fromkeys(x for x in row if x != -1))
        if all(-x not in c for x in c):
            clauses.append(c)

    def choose(r):
        a = new()
        if r >= 5:
            return a, -a
        b, c = new(), new()
        add(a, b, c)
        add(-a, -b)
        add(-a, -c)
        add(-b, -c)
        return a, b, c

    def two(items):
        # At least two. Some true literal must survive any one deletion.
        for i in range(len(items)):
            add(*items[:i], *items[i+1:])

    def together(a, b):
        f = new()
        add(-f, a)
        add(-f, b)
        return f

    # The block memberships, before filling any gaps.
    cell = {}
    for r in range(8):
        for x in taxa:
            if x not in gaps[r]:
                cell[r, x] = choose(r)
        for s in states(r):
            two([cell[r, x][s] for x in taxa if x not in gaps[r]])
    for r in range(5):
        add(cell[r, pair[0]][0])
        add(cell[r, pair[1]][0])
    add(cell[5, 'y'][0])
    if pair == 'zw':
        add(cell[6, 'w'][0])
    else:
        add(cell[5, 'c'][0])
        add(cell[5, 'd'][1])
        add(cell[6, 'c'][0])
        add(cell[6, 'd'][0])
    add(cell[7, 'z'][0])

    # Symmetry. Name the first away block 1. Sort the four clean
    # columns by their twelve bits on the six fixed labels only.
    fixed = 'cbydah' if pair == 'zw' else 'zbwyah'
    for r in range(5):
        preceding = []
        for x in fixed + '01234567':
            if (r, x) in cell:
                add(-cell[r, x][2], *preceding)
                preceding.append(cell[r, x][1])
    for r in range(3):
        prefix = 1
        for x in fixed:
            for k in (1, 2):
                a, b = cell[r, x][k], cell[r+1, x][k]
                add(-prefix, -a, b)
                v = new()
                add(-prefix, -a, -b, v)
                add(-prefix, a, b, v)
                prefix = v

    owners = {x: {r for r in range(8) if x in gaps[r]} for x in taxa}

    def distinguished(x, y, columns):
        flags = []
        for r in columns:
            f = new()
            flags.append(f)
            for s in states(r):
                add(-f, -cell[r, x][s], -cell[r, y][s])
        add(*flags)

    for x, y in combinations(taxa, 2):
        if owners[x] <= owners[y] or owners[y] <= owners[x]:
            both = set(range(8)) - owners[x] - owners[y]
            distinguished(x, y, sorted(both))
    reps = 'zabcd' if pair == 'zw' else 'zwabc'
    for x, y in combinations(reps, 2):
        if pair == 'cd' or x + y != 'cd':
            distinguished(x, y, range(5))

    # Meet indicators need only the forward implication.
    meet = {}
    for r in range(5):
        for s in states(r):
            for j in range(5, 8):
                for b in states(j):
                    f = new()
                    meet[r, s, j, b] = f
                    for x in taxa:
                        if (r, x) in cell and (j, x) in cell:
                            add(-cell[r, x][s], -cell[j, x][b], f)
    for r, s, j in product(range(5), range(3), range(5, 8)):
        if s and j in ((6, 7) if pair == 'zw' else (5,)):
            add(-meet[r, s, j, 0], -meet[r, s, j, 1])
        for x in gaps[j]:
            if (r, x) not in cell or len(owners[x]) != 1:
                continue
            for t in states(r):
                if t != s:
                    for b in (0, 1):
                        add(-meet[r, t, j, 0], -meet[r, t, j, 1],
                            -cell[r, x][s], -meet[r, s, j, b])

    if pair == 'cd':
        # A forced merger in i leaves only c,d,u available for deletion.
        for r in range(5):
            for u in taxa:
                if u in gaps[r] + 'cd' + gaps[5]:
                    continue
                gain = new()
                for s in (1, 2):
                    for x in 'zw':
                        add(-cell[r, x][s], -cell[r, u][s], gain)
                by = {}
                for g in gaps[r]:
                    if len(owners[g]) != 1:
                        continue
                    options = []
                    for k in range(5):
                        if k == r:
                            continue
                        by[g, k] = new()
                        options.append(by[g, k])
                        choices = []
                        for v in states(k):
                            q = new()
                            choices.append(q)
                            add(-q, cell[k, g][v])
                            for t in taxa:
                                if t not in 'cd' + u + g + gaps[k]:
                                    add(-q, -cell[k, t][v])
                        add(-by[g, k], *choices)
                    add(-gain, *options)
                if r < 4:
                    for k in range(5):
                        if r != k:
                            add(-by[gaps[r][0], k], -by[gaps[r][1], k])

    # One test cut in the graph avoiding each digit, in digit order.
    for i in range(8):
        x = str(i)
        side = str(i ^ 1) + 'cdwyz'
        options = []
        for r in range(8):
            for a in states(r):
                p = new()
                options.append(p)
                if (r, x) in cell:
                    add(-p, -cell[r, x][a])
                add(-p, *(cell[r, t][a] for t in side if t not in gaps[r]))
                add(-p, *(cell[r, t][a] for t in taxa
                          if t != x and t not in side and t not in gaps[r]))
        add(*options)

    # Independent completions for eight omissions of the same table.
    fill = {}
    deny = []
    for omit in range(8):
        current = dict(cell)
        splits = []
        for r in range(8):
            if r == omit:
                continue
            for x in gaps[r]:
                current[r, x] = fill[omit, r, x] = choose(r)
            if r < 5:
                middle = choose(r)
                for s in range(3):
                    splits.append((r, -middle[s], [current[r, x][s] for x in taxa]))
            else:
                splits.append((r, 1, [current[r, x][0] for x in taxa]))
        for (r, live, p), (s, use, q) in combinations(splits, 2):
            if r == s:
                continue
            flags = []
            for a, b in product((-1, 1), repeat=2):
                f = new()
                flags.append(f)
                for x, y in zip(p, q):
                    add(-f, a*x, b*y)
            add(-live, -use, *flags)
        if pair == 'zw' and omit < 6:
            d = new()
            deny.append(d)
            for x in taxa:
                add(-d, current[6, x][1], current[7, x][1])
            for r in (6, 7):
                add(-d, *(together(current[6, x][1], current[7, x][1])
                          for x in taxa if x not in gaps[r]))

        if omit >= 5:
            # Some selected split separates two active labels in EACH
            # block of the omitted binary, giving a crossing witness.
            candidates = []
            for r, live, row in splits:
                divided = []
                for i in states(omit):
                    q = new()
                    divided.append(q)
                    for side in (1, -1):
                        add(-q, *(together(cell[omit, x][i], side*v)
                                  for x, v in zip(taxa, row)
                                  if x not in gaps[omit]))
                gate = new()
                candidates.append(gate)
                add(-gate, live)
                add(-gate, divided[1])
                add(-gate, divided[0])
            add(*candidates)
    if pair == 'zw':
        two(deny)

    # A private gap must avoid each target in at least two omissions.
    for x in taxa:
        if pair == 'cd' and len(owners[x]) > 1:
            # No merger can be admitted in every retaining omission.
            for r in sorted(owners[x]):
                for b in states(r):
                    add(*(-fill[o, r, x][b] for o in range(8) if o != r))
        if len(owners[x]) == 1:
            r = next(iter(owners[x]))
            for b in states(r):
                two([-fill[o, r, x][b] for o in range(8) if o != r])
    return n, clauses


if __name__ == '__main__':
    import sys
    which = sys.argv[1]
    n, clauses = formula(which)
    assert (n, len(clauses)) == {'zw': (7323, 63427), 'cd': (8507, 74660)}[which]
    print('p cnf', n, len(clauses))
    for row in clauses:
        print(*row, 0)
```

### `generate.py`

```python
"""Optional proof discovery. All proposed additions are checked separately."""
import sys
from pysat.formula import CNF
from pysat.solvers import Solver

cnf = CNF(from_file=sys.argv[1])
with Solver(name='glucose4', bootstrap_with=cnf, with_proof=True) as solver:
    if solver.solve() is not False:
        raise RuntimeError("No refutation")
    for line in solver.get_proof():
        print(line)
```

### `drup.cpp`

```cpp
// Reverse unit propagation with optional deletions. No search routines.
// Read DIMACS followed by a text DRUP stream. Keep all established root facts.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using Clause = vector<int>;
int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n,m;
    string p,c;
    cin>>p>>c>>n>>m;
    assert(cin && p=="p" && c=="cnf" && n>0 && n<=1000000 && m>0);
    vector<Clause> clauses, watches(2*n+1);
    vector<int> v(n+1);
    vector<bool> removed;
    map<Clause,int> ids;
    Clause assigned;
    size_t head=0;
    bool root_conflict=false;
    auto value=[&](int x){return x>0?v[x]:-v[-x];};
    auto set_true=[&](int x){
        if (value(x)!=0) return value(x)>0;
        v[abs(x)]=x>0?1:-1;
        assigned.push_back(x);
        return true;
    };
    auto conflict=[&](){
        while (head<assigned.size()) {
            int lit=-assigned[head++];
            auto& w=watches[n+lit];
            for (size_t j=0;j<w.size();) {
                int id=w[j];
                if (removed[id]) { w[j]=w.back(); w.pop_back(); continue; }
                auto& a=clauses[id];
                if (a[1]!=lit) swap(a[0],a[1]);
                assert(a[1]==lit && value(lit)<0);
                if (value(a[0])>0) { ++j; continue; }
                size_t k=2;
                while (k<a.size() && value(a[k])<0) ++k;
                if (k==a.size()) {
                    if (!set_true(a[0])) return true;
                    ++j;
                } else {
                    swap(a[k],a[1]);
                    watches[n+a[1]].push_back(id);
                    w[j]=w.back();
                    w.pop_back();
                }
            }
        }
        return false;
    };
    auto install=[&](const Clause& row,bool input){
        if (root_conflict) return;
        Clause a;
        // Clauses are simplified only using permanent level-zero consequences.
        for (int x:row) {
            if (value(x)>0) return;
            if (!value(x)) a.push_back(x);
        }
        if (a.empty()) root_conflict=true;
        else if (a.size()==1) root_conflict=!set_true(a[0]) || conflict();
        else {
            int i=int(clauses.size());
            if (!input) ids[row]=i;
            watches[n+a[0]].push_back(i);
            watches[n+a[1]].push_back(i);
            clauses.push_back(move(a));
            removed.push_back(false);
        }
    };
    auto read_clause=[&](){
        Clause a;
        int x;
        while (cin>>x && x) {
            assert(-n<=x && x<=n);
            a.push_back(x);
        }
        assert(cin);
        sort(a.begin(),a.end());
        a.erase(unique(a.begin(),a.end()),a.end());
        return a;
    };
    for (int i=0;i<m;++i) install(read_clause(),true);
    int added=0,deleted=0;
    for (;;) {
        cin>>ws;
        if (cin.peek()=='d') {
            cin.get();
            auto row=read_clause();
            auto it=ids.find(row);
            if (it!=ids.end()) {
                removed[it->second]=true;
                ids.erase(it);
            }
            ++deleted;
            continue;
        }
        auto row=read_clause();
        if (!root_conflict) {
            assert(head==assigned.size());
            size_t fixed=head;
            bool valid=false;
            for (int x:row) if (!set_true(-x)) { valid=true; break; }
            valid=valid || conflict();
            while (assigned.size()>fixed) {
                v[abs(assigned.back())]=0;
                assigned.pop_back();
            }
            head=fixed;
            if (!valid) {
                cerr<<"Rejected unproved addition number "<<added+1<<"\n";
                return 2;
            }
        }
        install(row,false);
        ++added;
        if (row.empty()) {
            assert(root_conflict && !(cin>>p));
            cout<<n<<" variables, "<<m<<" clauses, "<<added<<" RUP additions, "
                <<deleted<<" deletion hints, UNSAT\n";
            return 0;
        }
    }
}
```

### `derive.cpp`

```cpp
// Standalone search. The Proof object checks each addition by unit resolution
// on its own immutable clause list. Search hints need not be trusted.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <queue>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Row = vector<int>;
#ifdef NDEBUG
#error Assertions required
#endif

struct Proof {
    vector<Row> rows;
    vector<int> val;
    explicit Proof(int n): val(n+1) {}
    int value(int x) const { return x<0 ? -val[-x] : val[x]; }

    // Falsify the proposed addition, then require the given earlier
    // clauses to be unit, ending with one all-false clause.
    void check(const Row& add, const Row& hints) {
        vector<int> assigned;
        for (int x:add) {
            assert(x && abs(x)<int(val.size()) && value(x)==0);
            val[abs(x)] = x<0 ? 1 : -1;
            assigned.push_back(abs(x));
        }
        bool conflict = false;
        for (int i:hints) {
            assert(i>=0 && i<int(rows.size()));
            int unit=0;
            for (int x:rows[i]) {
                assert(value(x)<=0);
                if (value(x)==0) {
                    assert(!unit);
                    unit=x;
                }
            }
            if (!unit) { conflict=true; break; }
            val[abs(unit)] = unit<0 ? -1 : 1;
            assigned.push_back(abs(unit));
        }
        assert(conflict);
        rows.push_back(add);
        for (int v:assigned) val[v]=0;
    }
};

struct Search {
    int n, head=0;
    Proof proof;
    vector<Row> db, watches;
    vector<int> sign, phase, level, reason, pos, mark, seen, use, glue;
    vector<double> activity;
    vector<char> retired;
    double inc=1.0;
    int step=0, given=0;
    Row trail, start;
    priority_queue<pair<double,int>> heap;
    explicit Search(int n): n(n), proof(n), watches(2*n+1),
        sign(n+1),phase(n+1,-1),level(n+1),reason(n+1),pos(n+1),
        mark(n+1),seen(n+1),activity(n+1) {}
    int value(int x) const {return x<0 ? -sign[-x] : sign[x];}
    int depth() const {return int(start.size());}
    void assign(int x,int why) {
        int v=abs(x);
        assert(!sign[v]);
        sign[v]=phase[v]=(x<0 ? -1 : 1);
        level[v]=depth();
        pos[v]=int(trail.size());
        reason[v]=why;
        trail.push_back(x);
    }
    void go(int d) {
        if (depth()<=d) return;
        while (int(trail.size())>start[d]) {
            int v=abs(trail.back());
            trail.pop_back();
            sign[v]=0;
            heap.emplace(activity[v],v);
        }
        head=int(trail.size());
        start.resize(d);
    }
    int install(const Row& c,int lbd=0) {
        int i=int(db.size());
        assert(i < given || int(proof.rows.size())==i+1);
        db.push_back(c);
        retired.push_back(false);
        use.push_back(step);
        glue.push_back(lbd);
        if (c.size()>=2) {
            watches[n+c[0]].push_back(i);
            watches[n+c[1]].push_back(i);
        }
        return i;
    }
    int propagate() {
        while (head<int(trail.size())) {
            int l=-trail[head++];
            auto& list=watches[n+l];
            for (size_t j=0;j<list.size();) {
                int id=list[j];
                if (retired[id]) { list[j]=list.back(); list.pop_back(); continue; }
                Row& c=db[id];
                if (c[0]==l) swap(c[0],c[1]);
                assert(c[1]==l);
                if (value(c[0])>0) { ++j; continue; }
                size_t k=2;
                while (k<c.size() && value(c[k])<0) ++k;
                if (k<c.size()) {
                    swap(c[1],c[k]);
                    watches[n+c[1]].push_back(id);
                    list[j]=list.back();
                    list.pop_back();
                } else {
                    if (value(c[0])<0) return id;
                    assign(c[0],id);
                    ++j;
                }
            }
        }
        return -1;
    }
    void resetHeap() {
        heap={};
        for (int v=1;v<=n;++v) {
            if (inc>1e80) activity[v]*=1e-80;
            if (!sign[v]) heap.emplace(activity[v],v);
        }
        if (inc>1e80) inc*=1e-80;
    }
    // Explain a conflict up to the first unique implication point.
    Row analyze(int fail) {
        Row out={0};
        int left=0, last=int(trail.size()), id=fail, var=0;
        if (!depth()) return {};
        do {
            assert(id>=0);
            use[id]=step;
            for (int x:db[id]) {
                int v=abs(x);
                if (v==var || mark[v]==step || !level[v]) continue;
                assert(value(x)<0);
                mark[v]=step;
                activity[v]+=inc;
                if (level[v]==depth()) ++left;
                else out.push_back(x);
            }
            assert(left>0);
            do { --last; assert(last>=0); var=abs(trail[last]); } while(mark[var]!=step);
            id=reason[var];
        } while (--left);
        out[0]=-trail[last];
        // Omit literals whose direct reasons use only earlier marked
        // assignments. Their reasons will be checked as part of the proof.
        size_t j=1;
        for (size_t i=1;i<out.size();++i) {
            int v=abs(out[i]), r=reason[v];
            bool drop=(r>=0);
            if (drop) for (int x:db[r]) {
                if (level[abs(x)] && mark[abs(x)]!=step) { drop=false; break; }
            }
            if (!drop) out[j++]=out[i];
        }
        out.resize(j);
        return out;
    }
    // Recover earlier clauses in trail order as explicit checkable hints.
    void certify(int fail,const Row& out) {
        Row stack={fail}, ord;
        for (int x:out) seen[abs(x)]=step;
        for (size_t j=0;j<stack.size();++j) {
            int i=stack[j];
            assert(i>=0);
            for (int x:db[i]) if (value(x)<0 && seen[abs(x)]!=step) {
                int v=abs(x);
                seen[v]=step;
                ord.push_back(pos[v]);
                stack.push_back(reason[v]);
            }
        }
        sort(ord.begin(),ord.end());
        Row hints;
        for (int k:ord) hints.push_back(reason[abs(trail[k])]);
        hints.push_back(fail);
        proof.check(out,hints);
    }
    void retire() {
        for (int i=given;i<int(db.size());++i)
            if (glue[i]>4 && use[i]+6000<step && db[i].size()>5) retired[i]=true;
    }
    void run() {
        given=int(proof.rows.size());
        int fail=-1;
        for (int i=0;i<given;++i) {
            const Row& c=proof.rows[i];
            install(c);
            if (c.empty() || (c.size()==1 && value(c[0])<0)) fail=i;
            else if (c.size()==1 && !value(c[0])) assign(c[0],i);
        }
        resetHeap();
        for (;;) {
            if (fail<0) fail=propagate();
            if (fail>=0) {
                ++step;
                Row c=analyze(fail);
                certify(fail,c);
                fail=-1;
                if (c.empty()) {
                    assert(proof.rows.back().empty());
                    cout<<step<<" verified additions, UNSAT\n";
                    return;
                }
                Row levels;
                for (int x:c) levels.push_back(level[abs(x)]);
                sort(levels.begin(),levels.end());
                int lbd=unique(levels.begin(),levels.end())-levels.begin();
                int back=0;
                for (size_t i=1;i<c.size();++i)
                    if (level[abs(c[i])]>back) { back=level[abs(c[i])]; swap(c[1],c[i]); }
                go(back);
                int add=install(c,lbd);
                assign(c[0],add);
                inc*=1.05;
                if (step%2000==0) retire();
                if (step%160==0) go(0);
                if (inc>1e80 || heap.size()>size_t(n*8)) resetHeap();
                if (!(step%100000)) cerr<<step<<" checked\n";
            } else {
                while (!heap.empty() && sign[heap.top().second]) heap.pop();
                if (heap.empty()) {
                    for (int i=0;i<given;++i)
                        assert(any_of(db[i].begin(),db[i].end(),[&](int x){return value(x)>0;}));
                    cout<<"SAT\n";
                    return;
                }
                int v=heap.top().second;
                heap.pop();
                start.push_back(int(trail.size()));
                assign(v*phase[v],-1);
            }
        }
    }
};

int main() {
    ios::sync_with_stdio(false);
    string s,t;
    int n,m;
    cin>>s>>t>>n>>m;
    assert(cin && s=="p" && t=="cnf" && 0<n && n<=1000000 && m>0);
    Search z(n);
    for (int i=0;i<m;++i) {
        Row c;
        int x;
        while (cin>>x && x) { assert(x>=-n && x<=n); c.push_back(x); }
        assert(cin);
        z.proof.rows.push_back(c);
    }
    assert(!(cin>>s));
    cout<<n<<" variables, "<<m<<" clauses\n"<<flush;
    z.run();
}
```
