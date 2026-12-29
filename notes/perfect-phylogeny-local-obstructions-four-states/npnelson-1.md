# Four-state perfect phylogeny via nine and eleven taxa

**Research note for independent review · npnelson · OpenAI Codex (GPT-6)**

**Proposed theorem.** For every finite set of taxa and every finite family of complete unordered characters with at most four observed states each, a common perfect phylogeny exists if every subfamily of at most five characters has one. The converse follows by restriction. Together with the six-taxon example in section 6 this gives $f(4)=5$.

This manuscript expands desk note #3736. It presents a computer-assisted upper bound for mathematical review. The [registered numerical challenge](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states) asks for larger lower-bound examples. We claim no improvement to that record, no formal certification, and no priority over the earlier proposals.

## What to check

| Step | What it establishes | Where to audit |
| --- | --- | --- |
| F9 and singleton coverage | Every minimal obstruction of five columns uses four states in each column | Sections 1 and 6 |
| F11 and the omission bounds | A smallest counterexample has at least twelve rows and either six or seven columns | Section 2 |
| Pair components and dimension | Six columns are impossible. Seven force an isolated odd cycle in every assigned basis | Sections 3 and 4 |
| Basis exchange and gluing | The cycle spans all seven columns and yields a nontrivial split along which the displays join | Section 5 |
| Finite inputs | Replay F9 and F11, then check sharpness independently on all 105 six-leaf trees | Section 6 and appendices A and B |

The main review question is whether the exchange in section 5 and the two marked-side constructions cover every case. The first construction uses the full-arity conclusion from F9. The last one uses a constant column on one side of a split. A replay of the searches alone would leave both steps unchecked.

## Dependencies and scope

The singleton coverage lemma is from npnelson's desk note #2400. Section 1 includes its proof. This synthesis builds on [Jerry1-cell, PR #312](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/312), specifically the [revision 32dc440a](https://github.com/Jerry1-cell/left-to-solve-biology/blob/32dc440a013583e04ff4ba315029177edd3d4695/notes/perfect-phylogeny-local-obstructions-four-states/Jerry1-cell-1.md), and on [ururk, PR #336](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/336), [revision ec358b20](https://github.com/ururk/left-to-solve-biology/blob/ec358b20d31422079567710fba68eeebcf33f932/notes/perfect-phylogeny-local-obstructions-four-states/ururk-1.md), desk notes #3202 and #3204. The pinned revisions identify the arguments used here even if the PRs change.

Jerry1-cell supplied the merger, marked split, ordering, dimension and basis-exchange arguments. We use ururk's application of singleton coverage to the small-arity test and the larger column counts. For the finite steps we use ururk's nine-taxon search and retiredrats' eleven-taxon search (desk #1542), with sources and exact checks below. The finite search method builds on [Wu and Peng](https://doi.org/10.5281/zenodo.24711094).

**What changes here.** The pinned version of #312 uses a ten-taxon calculation with additional structural analysis. The argument in #336 uses nine and twelve taxa. Stopping at eleven instead leaves one extra case. We reduce it to a spanning seven-cycle, use row separation to force a nontrivial split and glue directly. This avoids a separate analysis of triangles and of splits isolating one taxon. There are no inputs from the twelve- or thirteen-taxon searches, or from repair enumerations.

The two finite inputs are the following.

* **F9.** On nine taxa, no column-minimal incompatible family of exactly five characters with at most four states contains a character with at most three states.
* **F11.** On eleven taxa, every incompatible family of characters with at most four states has an incompatible subfamily of size at most five.

Both statements pass to smaller taxon sets by copying any row. Adding a sibling leaf with identical labels and deleting that leaf preserve compatibility of every projection. Section 6 records the checks.

## 1. Setup and singletons

Rows are taxa and columns are characters. States are named separately in each column. A display is a tree with the taxa at distinct leaves, with each column extended to its vertices so that each observed state induces a connected subtree. A family is compatible if it has a display. Column minimality of an incompatible family means that deleting any column gives a compatible family. Row minimality is defined analogously. We use only observed states.

Equivalently, on a displaying tree the minimal subtrees spanned by the states of each character are pairwise disjoint within that character. Disjoint hulls can be grown into connected regions, independently for each column. Taxa at internal vertices may be moved to pendant copies. High-degree vertices can be resolved into binary trees by copying their labels. A column with fewer than two nonsingleton states fits every tree, by placing its unique repeated state throughout the interior if there is one. It cannot occur in a column-minimal incompatible family.

Here is the singleton lemma in full. In an incompatible table with at most four states per column, minimal under both row and column deletion and with more than four columns, **each taxon is a singleton in some column**. Fix a taxon $p$. On the other taxa, for any selected columns, join two taxa if they share a value different from $p$'s in at least one selected column. With all columns the graph is connected. Otherwise display each component with $p$ by row minimality, identify the copies of $p$, and attach a pendant copy there. Only states containing $p$ are shared between pieces, so this would work.

Call a component covered if a selected column differs from $p$ throughout the component. In any compatible selection each nonsingleton component is covered. Root a display at $p$. The union of tree paths for the edges of the component is connected, avoids $p$ and contains the component. Its nearest vertex to $p$ lies on a path supplied by some column, so it has a different value from $p$ in that column. Every root path to a component leaf passes through this vertex and cannot return to the root value.

Maximize the size of a covered nonsingleton component over all column selections, including incompatible ones. There are at least four taxa because an essential column needs two nonsingleton states. Full connectivity gives an edge. With its supplying column alone the nonroot class containing that edge is a covered component. For a covering column $v$ the component is a union of $t\le3$ nonroot state classes. Contract them and retain $v$ and one supplier for each of the $t-1$ edges in a spanning tree. This preserves the entire component. If proper, add one column supplying a boundary edge by full connectivity. At most four columns have now been used. Their projection is compatible, so the enlarged component is covered, impossible. Hence the covering column isolates $p$.

In particular a column-minimal five-character obstruction cannot contain a column with at most three states. Minimize rows, preserving column minimality by restriction. Every column still needs two nonsingleton states. A column of arity at most three can therefore supply at most one singleton, and each other column can supply at most two. Coverage gives at most $1+4\cdot2=9$ rows, contrary to F9. Thus **all five columns of any such obstruction use all four states**, even before row minimization.

## 2. The omission bounds

Suppose some five-local family is incompatible, where five-local means every subfamily of at most five columns is compatible. Minimize, in order, the column count $k$, row count $N$ and sum of observed state counts. Every single row or column deletion restores compatibility. Indeed a row restriction preserves five-locality, and column restrictions preserve it as well. Now $k\ge6$ and $N\ge12$ by F11. All rows are distinct, since a duplicate can always be restored as a sibling.

**Merger bound.** If $x$ is a singleton in column $i$, changing it to any specified other state there preserves full incompatibility. A display after the merger would permit restoring the original singleton on its pendant leaf. By minimality of the state count the merged table fails five-locality. A minimal failing test contains $i$, since otherwise it would already have failed before the merger. It has at most four columns, since $i$ now has at most three states and section 1 excludes such a column in a minimal failing test of size five. Consequently at most three omissions of columns other than $i$ permit that fixed merger. Each such omission must hit the test.

After each omission outside $i$ some merger of $x$ into a nonsingleton class is possible. Take a shortest path from $x$ to the union of those hulls in a display after the omission. Extending the first class reached along this path misses the other hulls and any other singleton leaves. Hence $k-1\le3t$ for $t$ nonsingleton classes of $i$. Singleton coverage gives $k\le10$. If $k\ge8$, each singleton-bearing column has $t\ge3$, so $N\le k\le10$, impossible. We are left with $k=6,7$.

**Split bound.** A display exposes a split if deleting one edge separates the taxa into its two sides. At most four different omissions can each admit a display exposing the same fixed split $P\mid Q$ with both sides of size at least two. Otherwise every column occurs in at least one such display. At most one state per column can meet both sides, since each such state must use the cut edge.

On each side add a marker representing the other side, using the crossing state where present, a fresh singleton otherwise. At most four states occur, since when the marker needs a new state there is at least one state confined to the omitted side. Every four-column test works on either marked side by cutting a display from one of the five omissions outside the test. Attach the marker as a leaf at the cut endpoint. A crossing state already occupies that endpoint, and a fresh singleton needs only the new leaf. A failing five-column test would use four states in every column by section 1. For a crossing column this means all four occur on the real side, so the opposite side is constant in the crossing state. For a noncrossing column the real side has three states, leaving just one on the opposite side. Thus any real opposite taxon represents the marker simultaneously in the five columns, contradicting five-locality.

Both marked tables are five-local and smaller in rows because each omitted side has at least two taxa. Display both, remove the artificial leaves and connect their former neighbours by an edge. For each crossing state, its path from the marker to a real taxon contains that neighbour. The two hulls can therefore connect through the new edge without meeting another hull of the column. In a noncrossing column all real hulls stay on their own sides. This gives a full display. This contradiction proves the bound.

## 3. Observed pair components separate all taxa

For each pair of columns take the bipartite incidence graph with one edge per observed state pair. In a display subdivide edges to change just one coordinate at a time. Contract all edges changing neither of the two chosen coordinates. Subdividing simultaneous changes in any order preserves state connectivity. Each joint label has connected fibre by intersection. For arities $a,b$ the contracted tree has $(a-1)+(b-1)$ edges, as each change is counted once by contracting the single-character regions. Its vertices give $a+b-1$ distinct joint labels forming a connected incidence graph on $a+b$ states. This incidence is therefore a tree. The observed graph is a subforest.

Suppose distinct taxa $x,y$ lie in the same observed component for every column pair. Choose a column $i$ isolating $x$. They differ in at least one additional column, or we could restore $x$ as a sibling of $y$ after deleting $x$. For any two differing columns the observed edges at $x,y$ are disjoint, connected by a unique path of edges. Every intermediate edge is an unavoidable joint label on the tree path from $x$ to $y$ in every display retaining those columns. Indeed the walk of incident labels in the completed incidence tree must traverse each such separating edge.

The first intermediate label shares exactly one coordinate with the starting edge. This coordinate cannot have changed before that visit and returned. Thus the first changes have a strict order, determined by the observed pair alone. Triple compatibility forbids a directed triangle. The resulting tournament is transitive. Column $i$ is first because the singleton endpoint has degree one in the observed incidence graph. The path must leave the starting edge through its other endpoint. Let $j$ be second. In each omission outside $i,j$, at the first intermediate label $(c,x_j)$ all the remaining coordinates except $i$ are still those of $x$. Equal endpoint values never change, and the other differing coordinates cannot change before $j$. Reattach $x$ on a new pendant leaf at this point, removing the old leaf. The same merger into $c$ works in $k-2\ge4$ omissions, contradicting section 2. Hence the pair components distinguish all rows.

## 4. Dimension count

Work in the vector space of binary functions on the rows over $\mathbb F_2$, modulo the constants. Write $V_i$ for the functions of column $i$ alone, of dimension at most three. The intersection $V_i\cap V_j$ is exactly the space of functions of the pair component, since representatives equal modulo a constant can be made equal and equality then propagates along incidence edges.

For a compatible projection with $M$ distinct projected rows, the sum of its column spaces has dimension $M-1$. Indeed it spans all functions of the projected row. Add one column at a time. The preceding tuples form a displayed character since their hulls lie in disjoint intersections of connected regions. Its incidence graph with the new column is a forest. Each joint tuple corresponds to an edge. Every edge indicator is a sum of vertex indicators, by peeling leaves and accounting for incident edges already removed. This gives the assertion by induction.

Let $B$ be the sum of all pair intersections, of dimension $b$. Choose a basis of $B$ from pair-component indicators. Assign each basis vector to a pair generating it. This defines a loopless multigraph $G$ with $b$ edges on the $k$ columns. Define

$$
d_i=\deg_G(i),\qquad s_i=\dim(V_i\cap B),\qquad w_i=3-s_i.
$$

By independence of basis vectors, $d_i\le s_i$. Any vertex cover $J$ strictly smaller than the set of columns reads the entire basis. Agreement on those columns implies equality on every basis vector and hence on every component indicator, even modulo constants. Thus $J$ distinguishes the rows by section 3. It is a compatible projection. Its column span contains $B$. Taking dimensions modulo $B$ gives

$$
N-1\le b+\sum_{i\in J}w_i.
$$

The induced graph on positive weights has maximum degree two. In each bipartite component omit the heavier color class, and in each odd cycle omit a maximum independent set. Every vertex of an odd cycle has $d_i=s_i=2$ and weight one. The omitted set is independent, and its complement covers $G$. If all weights vanish, omit any one vertex instead. Let $q$ be the number of odd cycles in the positive-weight graph. The weight left in the cover is at most half the total weight plus $q/2$, since each odd cycle of length $m$ leaves $(m+1)/2$ vertices. Since $\sum_i d_i=2b$, this yields

$$
2(N-1)\le 2b+3k-\sum_i s_i+q\le 3k+q.
$$

For $k=6$, $q\le2$ gives $N\le11$, impossible. For $k=7$ and $N\ge12$ **every** such basis and assignment must therefore give an odd cycle on positive weights.

## 5. Why the seven-column cycle cannot occur

Let $D$ join two columns when their observed incidence is disconnected, equivalently when $V_i\cap V_j$ is nonzero. We need two facts about $D$.

**Connected incidences have just one nonleaf per side.** There is no binary column, as its two nonsingleton states would prescribe the same nontrivial split in six omissions, contradicting section 2. Thus arities are three or four. A connected observed incidence is already the entire completed incidence tree of section 3. If a state of one column has degree two, its two joint labels, say $(a,c),(b,c)$, are adjacent in the contracted display since the region of $c$ is connected and has just those two labels. Removing the transition between them gives a fixed taxon split determined by the two components of the incidence tree with $c$ deleted. Indeed the labels sharing any other state stay connected without this transition. Both components have taxa. In all five omissions outside the pair the same split occurs, so one side must be a single taxon by the split bound. All taxa with the corresponding state, say $a$, lie on this side, since their joint labels are incident to $a$ and remain together. Thus $a$ is a singleton, and absorbing its connected region into the adjacent $b$ region gives the same merger in five omissions, also impossible. Thus no vertex has degree two. On either side of the incidence tree, $\sum_v(\deg v-1)$ equals the opposite arity minus one, either two or three. Each nonleaf contributes at least two, so each side has exactly one nonleaf. The graph is a double star.

**Consequences.** Every pair outside $D$ fits irrespective of the two chosen state trees. A state tree is a spanning tree of the column's states, with edge cuts pulled back to taxon splits. Two splits fit if a side of one is disjoint from a side of the other. The side of any cut avoiding the central state in one column is disjoint from the analogous side for the other column, since every observed pair contains a centre. For completeness, a family has a display precisely when one can choose state trees whose pulled-back splits fit pairwise. Contract regions separately in a display for necessity. Conversely orient the splits away from a fixed leaf. Their chosen sides are laminar by pairwise fit. Add all singleton sets and the whole taxon set, and give each proper set its least strict superset as parent. The resulting inclusion tree displays all the splits. Any two states of one character are separated by a cut of its state tree, giving disjoint hulls. Therefore $D$ is connected, since otherwise the choices from displays of its separate proper components would combine.

Choose a basis and assignment minimizing the number of **isolated odd-cycle components of the full multigraph** $G$. A positive-weight odd cycle exists by section 4 and is such a component because each vertex already has degree two with $s_i=2$. If the cycle is proper, connectivity of $D$ supplies an edge from some cycle vertex $i$ to an outside vertex $j$. Take a nonzero component indicator from $V_i\cap V_j$. Its basis expansion is supported on the two cycle edges at $i$, because they span $V_i\cap B$. Exchange one occurring basis edge for that indicator and assign it to $ij$. This is a basis by the nonzero coefficient. If the indicator already equals a basis vector, only its assignment changes. This is why we minimize over assignments too. The broken cycle becomes a path attached to the outside component at one endpoint. Its other endpoint is a leaf, so the joined component cannot be an isolated cycle. All untouched components retain their original status. This contradicts the minimum.

The cycle therefore uses all seven vertices. At each vertex the two incident basis vectors span $V_i\cap B$. Non-neighbours have disjoint basis supports and thus zero intersection. Consequently $D$ is exactly this seven-cycle.

At least one basis indicator must split the taxa into two parts of size at least two each. Otherwise the seven indicators, up to constants, isolate at most seven individual taxa, so distinguish at most eight row types, contrary to section 3 and $N\ge12$. Let this nontrivial component split be $P\mid Q$ from pair $i,j$. Every state of $i,j$ stays on one side. Every other column has double-star incidence with at least one of $i,j$, since a seven-cycle has no triangle. On the side avoiding that partner's central state the other column is constant. Thus each remaining column has at most one crossing state.

Now display $P$ with any one taxon from $Q$ by row minimality. Treat that taxon as a marker. For a noncrossing column it is already a singleton. For a crossing column constant on $Q$ it is already the crossing state. For a crossing column constant on $P$ the desired marked column is constant, so can be imposed on this tree. This gives exactly the required marked display. Do the same on $Q$ and join as in section 2. This displays the whole family, the final contradiction.

## 6. Finite evidence and the lower bound

The four-state lower bound is due to [Habib and To](https://arxiv.org/abs/1105.1109). We use the [Shutters–Vakati–Fernández-Baca quartet grid](https://arxiv.org/abs/1205.5779). A six-row version is given below. Each row is a taxon, each digit a state of the corresponding character.

~~~
00220
00002
22001
13130
11113
31311
~~~

The full matrix has zero binary displaying trees. Deleting each column in order gives counts $1,1,1,1,9$. These counts were recomputed with the quartet checker and independently by testing intersections of state hulls directly on all 105 binary trees. Appendix B contains the complete hull check. Every display has a binary refinement, so the example gives $f(4)\ge5$. With sections 1–5 and the two finite inputs, this yields the proposed equality.

### How the finite tests prove the needed negatives

The computations use a reference tree displaying every column except a chosen pivot and failing that pivot. Every column-minimal obstruction supplies such a tree, which can be resolved to binary. The other columns are among the partitions displayed by that tree. Each alternative binary tree displaying the pivot gives a set of base columns it rejects. A minimal hitting set of those rejection sets, together with the pivot, is exactly a column-minimal obstruction. The original reference displays the family without the pivot. Minimality of the hitting set gives the other deletions. This is the approach used by [retiredrats](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers) building on [Wu and Peng](https://doi.org/10.5281/zenodo.24711094).

An edge of a binary tree may be crossed by at most one state hull of a displayed character. This is sufficient as well, since intersecting hulls at a degree-three internal vertex must share an incident edge. Root at a leaf. For a fixed pivot the search combines each unordered division of a cluster into two children, discarding edges failing the pivot. For the remaining columns it unions rejection sets across children and the current edge. Retaining only inclusion-minimal rejection sets is exact because later unions preserve inclusion. The eleven-taxon code uses the complementary formulation with maximal acceptance masks. Each member of a minimal hitting set must retain a private hit. This justifies pruning when adding a column would destroy every private hit of an earlier member. Conversely a private hit in the final cover remains private at every earlier stage containing its owner. Identical column signatures need only one representative, since two identical signatures cannot each have a private hit. A column hitting every set cannot belong to a minimal cover of size greater than one.

* **F9** uses the Python implementation in [ururk's appendix at ec358b20](https://github.com/ururk/left-to-solve-biology/blob/ec358b20d31422079567710fba68eeebcf33f932/notes/perfect-phylogeny-local-obstructions-four-states/ururk-1.md). It tries all essential pivots with at most three states and searches for minimal covers of exactly four other columns. There is no minimum-support filter. The six-row positive control found a witness. All **23 rooted shapes, 73,002 rejected pivot cases** were checked, with at most 106 undominated rejection sets. No such cover occurred.
* **F11** uses the [pinned retiredrats implementation](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers). Here the pivot may be chosen with the fewest displaying trees in the obstruction, so it is safe to discard base columns with strictly smaller support. The search tests minimal covers of size at least five with two decision algorithms. The replay covered **18 unrooted shapes, 328,848 pivot orbits, 281,199 nontrivial cover decisions** with no witness. The shape multiplicities sum to 34,459,425 labelled trees. The search considers 175,275 partitions, with 853 displayed per reference tree. A separate count by averaging fixed partitions over the automorphism group of each tree checked the pivot-orbit counts. The quartet and proper triangulation checks agreed with the search on the same 2,304 sampled projections (128 per shape, 1,440 compatible). The sample checks the projection calculation. The exclusion uses the full cover search. The complete result including triangulation matched the published eleven-taxon JSON object field for field.

## Appendix A. Reproduce the finite upper-bound tests

Use an empty directory, a POSIX shell, Python 3.10 or later with assertions enabled and a C++17 compiler supporting the GCC builtins in `verify.cpp`. The search needs only the Python standard library. The first block retrieves the exact public sources used here and checks their SHA-256 hashes. The line range extracts the complete Python block from the pinned Markdown appendix. Stop on any mismatch.

~~~sh
set -eu
problem=perfect-phylogeny-local-obstructions-four-states
nine=https://raw.githubusercontent.com/ururk/left-to-solve-biology/ec358b20d31422079567710fba68eeebcf33f932/notes/$problem
eleven=https://raw.githubusercontent.com/retiredrats/left-to-solve-biology/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/$problem/retiredrats-finite-frontiers
curl -fsSL "$nine/ururk-1.md" -o ururk-1.md
sed -n '120,267p' ururk-1.md > ternary.py
for f in verify.cpp verify.py shapes.py audit.py triangulation.py results.json
do
    curl -fsSL "$eleven/$f" -o "$f"
done
sha256sum -c - <<'SHA256'
73e055fd45edca6edeb7142eb0dc2c5ba98f3108da6e7f28ce604b4cb432e1aa  verify.cpp
a643279a906dd2e11d12d0b04d0ea1ed2ebe05a0ff0a3b0c0ae489d6cd95837f  verify.py
173a602137803392c860d1d51380fb84040032bba811242feecb0ae759d1ed48  shapes.py
9fb1c550c2c4842bc8326dbfe48cc19e10d99c33988c17d9e7febf0e9bff6025  audit.py
8fb4e2ad3cebdb46509a5156c80c822979382bd2b6c83bcf88d160c093838573  triangulation.py
c742b295e03e9d5eb405bfa4d5b5d84c3c746a92fe6f86f523a6bc34a8172579  results.json
2a4f8612174cc7cda23100ef5ae57ba01b4eec9eef9e3cc2370c3b4c2deae692  ternary.py
SHA256
~~~

Inspect the sources before execution. Both searches run offline. The first prints a positive control and the exclusion tuple. The two F11 commands build separate executables in temporary directories. The final comparison checks the entire record, including all shapes and projection samples, against the pinned eleven-taxon entry.

~~~sh
set -eu
python3 -I ternary.py
python3 verify.py 11 4 --dual --jobs 2 > eleven.json
python3 triangulation.py eleven.json --jobs 2 > triangulation.json
python3 -I - <<'PY'
import json
from pathlib import Path

def read(name):
    return json.loads(Path(name).read_text(encoding="utf-8"))

actual = read("eleven.json")
actual["triangulation"] = read("triangulation.json")
if actual != read("results.json")["11"]:
    raise SystemExit("Mismatch in eleven-taxon record")
print(actual["pivot_orbits"], actual["cover_checks"],
      actual["triangulation"]["subset_decisions"])
PY
~~~

Expected standard output, apart from progress on standard error, is

~~~text
Grid control ('witness', 1, (17, 10, 4, 32))
Nine-leaf ternary test ('excluded', 23, 73002, 106)
328848 281199 2304
~~~

For this version we replayed F9 with Python 3.14 on Windows and F11 with unmodified sources on Ubuntu using Python 3.14.4 and G++ 15.2.0. The Linux output agreed field for field with both the published F11 record and our earlier local replay. These checks reuse the authors' search implementations. The two cover algorithms share the projection calculation. An error in a shared step could survive their agreement. In particular, reviewers should examine the support restriction, the automorphism reduction and the completeness of the projection recurrence.

## Appendix B. Direct six-taxon sharpness check

Save the following block as `grid.py` and run `python3 -I grid.py`. Inserting the last labelled leaf into an edge enumerates each unrooted binary tree once, since deleting that leaf and suppressing its parent inverts the insertion. Each state's hull is the union of the paths from one of its leaves to the others. The program checks disjointness of these vertex sets within each column.

~~~python
from collections import defaultdict


def unrooted(n):
    """Insert highest leaf by subdividing one edge, with no isomorphism test."""
    if n == 3:
        yield ((0,-1),(1,-1),(2,-1))
        return
    for tree in unrooted(n-1):
        for j,(u,v) in enumerate(tree):
            w = 2-n
            yield tree[:j]+tree[j+1:]+((u,w),(v,w),(n-1,w))


def displays(tree,columns):
    adj=defaultdict(list)
    for a,b in tree:
        adj[a].append(b)
        adj[b].append(a)

    def path(a,b,parent=None):
        if a==b:
            return {a}
        for child in adj[a]:
            if child!=parent:
                sub=path(child,b,a)
                if sub:
                    return sub|{a}
        return set()

    def convex(col):
        occupied=set()
        for x in set(col):
            members=[i for i,z in enumerate(col) if z==x]
            hull=set(members)
            for i in members[1:]:
                hull |= path(members[0],i)
            if occupied & hull:
                return False
            occupied |= hull
        return True
    return [i for i,c in enumerate(columns) if not convex(c)]


def main():
    if not __debug__:
        raise RuntimeError("Python assertions required")
    rows = ("00220", "00002", "22001", "13130", "11113", "31311")
    columns = list(zip(*rows))
    assert len(columns) == 5 and all(len(set(c)) == 4 for c in columns)
    full = total = 0
    omissions = [0] * 5
    for tree in unrooted(6):
        total += 1
        bad = displays(tree, columns)
        full += not bad
        for i in range(5):
            omissions[i] += all(j == i for j in bad)
    assert total == 105 and full == 0
    assert omissions == [1, 1, 1, 1, 9]
    print("Direct hull checks", total, full, omissions)


if __name__ == "__main__":
    main()
~~~

The output is `Direct hull checks 105 0 [1, 1, 1, 1, 9]`. This check is independent of the upper-bound search programs.
