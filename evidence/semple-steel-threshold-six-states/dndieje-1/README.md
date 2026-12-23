# An induction from 23 leaves for six-state defining characters

[Problem](https://lefttosolve.com/biology/p/semple-steel-threshold-six-states)

**Finite claim.** Every binary phylogenetic tree on 19 through 28 leaves admits a defining set of \(\lceil(n-3)/5\rceil\) characters of at most six states. The interval `[28,28]` records the first full extension block of the construction below. The checker enumerates every tree shape for 19 through 23 leaves and verifies actual defining colorings. A constructive mathematical reduction covers the 24 through 28 leaf cases using that base.

**Mathematical result for maintainer review.** The same reduction inducts over all subsequent blocks of five leaves, yielding \(n_6=19\) when combined with the finite base and the published lower bound. This is a computer-assisted mathematical proof. A Lean formalization has not been supplied, and the mathematical reduction requires human review under the current contract.

## 1. Verified finite base and attribution

The earlier submissions [#633](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/633) and [#1120](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1120) give defining sets on every unlabeled binary shape through 23 and 24 leaves, respectively. Their verification uses exact refinement/patching and quartet-closure sufficient conditions, with routes described in detail in the README of #1120. They are proper cut colorings of internal edges. Each color class cuts at most five edges and no two edges in one class share an endpoint. Its character has the leaf sets of the resulting components as states.

The first part of `run.py` is adapted from [Tister's verified replay in #1120 at commit 453eccc5ffb4b60f326166b9ae101154b4c69d47](https://github.com/Tister/left-to-solve-biology/blob/453eccc5ffb4b60f326166b9ae101154b4c69d47/evidence/semple-steel-threshold-six-states/Tister-3/run.py). It retains the finite base algorithms and embedded tail witnesses for 19 through 23, credits their author, and independently checks the additional proper-coloring and edge-cover conditions needed below. The new induction is the contribution of this submission. The 24-leaf witness data from #1120 are not needed. For the base it checks the shape counts 5,098, 11,020, 23,846, 52,233 and 114,796, including all 206,993 shapes in the range.

The finite routines use patching, semi-dyadic quartet closure and hybrid quartet/leaf-insertion sufficient conditions for definability, as in #1120. They do not use the chordal-completion criterion. The induction below applies directly to the standard definition of a defining set and proves uniqueness even among potentially nonbinary competing phylogenetic trees.

## 2. Selecting separated leaves

For a binary tree \(T\) on \(n>3\) leaves, remove the leaves to form the internal tree. Mark each vertex adjacent to at least one original leaf. Its internal-tree degree is one or two. An internal vertex has at most two leaf neighbors, so at least \(\lceil n/2\rceil\) vertices are marked.

The graph on marks that joins pairs at internal-tree distance at most two admits a proper three-coloring. To see this, root the internal tree at any vertex and process it in breadth-first order. Earlier vertices at distance at most two of a mark can only be its parent, grandparent or earlier siblings. If its parent is a nonroot vertex of degree three, that parent is unmarked and has at most one other child, so there are at most two earlier marks in this list. If the nonroot parent is marked, it has at most one child, hence there is no sibling. If the parent is the root, there is no grandparent and the parent and sibling counts again give at most two marks. Therefore a greedy three-coloring always succeeds.

One color contains at least \(\lceil n/6\rceil\) marks, pairwise at distance at least three. Choose any \(m\) of them when \(1\le m\le\lceil n/6\rceil\). At each chosen vertex \(v_i\) delete one neighboring leaf \(x_i\) and suppress \(v_i\), retaining the labels of all surviving vertices. The reduced tree \(T'\) has \(n-m\) leaves. Its new edges \(e_i\), created by suppressing the vertices, form a matching. Indeed if two had a common endpoint, their original parents would have been at distance at most two. The edges \(e_i\) may be pendant or internal.

## 3. Extension lemma

Suppose the reduced tree \(T'\) has a defining set given by a proper coloring of its internal edges, with each color used on at most five edges. In particular every internal edge belongs to exactly one color. Introduce a new color, assuming \(m\le5\). For each suppressed edge perform one of the following operations when reconstructing \(T\).

- If \(e_i=uw\) is internal and has old color \(c_i\), restore \(v_i\) and \(x_i\), and color \(u v_i\) with the new color and \(v_iw\) with \(c_i\).
- If \(e_i=yw\) is pendant, with \(y\) a leaf of \(T'\), restore the cherry of \(y,x_i\) and color its stem \(v_iw\) with the new color.

Keep every other old internal-edge color. An old color retains the same number of cuts and remains a matching, since subdividing an old edge cannot create an adjacency between old cuts. The \(m\) new-cut edges are a matching, because the selected vertices were at distance at least three. Every internal edge of \(T\) is colored exactly once, and all colors have at most five cuts. Thus every color induces a convex character with at most six states.

Deleting the new leaves restricts **each old character exactly to its original character on \(T'\)**. This holds because restoration only subdivides edges or replaces a pendant edge by a cherry, with each old cut retained on one of the two replacement edges. No old state is refined or merged. The new character restricts to the leaf partition obtained by cutting the matching \(\{e_i\}\) of \(T'\).

### Uniqueness proof

Let \(S\) be any competing phylogenetic tree on the expanded leaf set, convex for every old and new character. Let \(S_0\) be its minimal connected subtree spanning the old leaves, and suppress its unlabeled degree-two vertices. The resulting tree displays each original character and thus is \(T'\) by the defining property. We identify internal vertices of \(T'\) with their corresponding branch vertices in \(S_0\), and an edge of \(T'\) with its subdivided path in \(S_0\).

A component obtained by cutting a matching of edges in a binary tree is spanned by its original leaves. Every old internal vertex still has degree at least two in its component, so the component cannot have an unlabeled terminal vertex. In particular, if an old internal vertex belongs to a state component of any of the old colors, or of the restricted new color, it belongs to the geometric span of that state's old leaves. These spans lift to their corresponding paths and branch vertices in \(S_0\).

Write \(p_i\) for the projection of \(x_i\) to \(S_0\), meaning the unique vertex where its path first reaches the old-leaf subtree. Suppose first that the suppressed edge was internal, \(e_i=uw\). In the extended old character of color \(c_i\), the vertex \(x_i\) has the state of \(u\) while \(w\) belongs to a different state. In the new character, \(x_i\) has the state of \(w\) while \(u\) belongs to a different state.

If \(p_i\) lies on the \(w\) side of the open \(uw\) path, including \(w\), then the path from \(x_i\) to an old leaf of its \(c_i\)-state passes through \(w\). This meets the span of a different state of \(c_i\), contradicting convexity. If \(p_i\) lies on the \(u\) side, including \(u\), then the path to an old leaf of its new-character state passes through \(u\), meeting the span of the other new-character state. Consequently \(p_i\) is strictly inside the subdivided \(uw\) path.

If \(e_i=yw\) was pendant, the new character has state \(\{y,x_i\}\), and \(w\) is in the span of a different state after restricting to the old leaves. Thus the path from \(x_i\) to \(y\) cannot pass through \(w\), forcing \(p_i\) inside the pendant path. It cannot equal \(y\) since \(y\) is a labeled leaf of \(S\).

These paths are distinct because the edges \(e_i\) are a matching. There is exactly one new leaf projecting to each designated edge of \(T'\), and no other leaves outside \(S_0\). Every component attached outside \(S_0\) must contain a new leaf. Since the projections are distinct and a phylogenetic tree has no unlabeled degree-two vertices, that component must be a single pendant edge. Every degree-two vertex of \(S_0\) must be such a projection, or it would be degree two in \(S\) as well. Hence exactly the designated edges of \(T'\) were subdivided, and \(S\) is the reconstructed labeled tree \(T\). This proves the defining property without restricting the competitor to be binary.

The extension lemma is therefore constructive, and adds just one character while preserving a defining proper coloring of internal edges.

## 4. Induction and exact verification

For any \(n\ge24\), set

\[
b=23+5\left\lfloor\frac{n-24}{5}\right\rfloor,\qquad m=n-b.
\]

Then \(1\le m\le5\); for \(n=24\) we have \(m=1\), and for \(n\ge25\) we have \(\lceil n/6\rceil\ge5\). The packing lemma supplies the required marked vertices. Since \(b-3\) is divisible by 5,

\[
\left\lceil\frac{n-3}{5}\right\rceil
=\left\lceil\frac{b-3}{5}\right\rceil+1.
\]

Consequently the finite verified base at 23 leaves implies the optimal upper bound for **all** \(n\ge24\). The finite base also covers 19 through 22. The Semple–Steel counting lower bound gives optimality for each size, and the published lower bound of Li–Long gives \(n_6\ge19\). Hence the mathematical conclusion is \(n_6=19\).

The appended implementation retains the actual verified 23-leaf cut masks. It constructs larger colorings using the separation lemma, explicit pruning and an exact centroid-based vertex isomorphism at the base. In particular it never assumes that leaf labels merely shift arithmetically after pruning. At every recursive step it checks the internal-edge partition, capacity, proper matching condition and equality of old-character restrictions. It also checks that the new character restricts to the partition from cutting the actual suppressed matching. It exercises the construction on 280 labeled trees at sizes across several induction blocks, including the first 24–28 block. The all-shapes assertion for the larger blocks uses the mathematical proof rather than an exhaustive re-run of identical induction steps on each shape.

All computational decisions are exact integer, bit mask or set operations. No randomness is used in the exhaustive finite replay, and the additional constructive controls use fixed seeds. The official sandbox has a 600-second limit. The earlier finite [19,23] replay fits this limit; this contribution adds only inexpensive coloring validation and constructive controls.

**Generalization.** A stronger packing bound gives a one-block finite reduction for every \(r\ge4\). Suppose \(n\ge7\), and let \(c\) be the number of cherry vertices (degree-one vertices of the internal tree). The number of marks is exactly \(n-c\), since a cherry accounts for two of the original leaves and every other mark accounts for one. The three-coloring above supplies a packing of at least \(\lceil(n-c)/3\rceil\) marks. Separately, choose one cherry vertex for each distinct neighbor of a cherry vertex. These chosen marks are at pairwise distance at least three, and each neighbor can have at most two cherry neighbors: three would make the entire internal tree a three-leaf star, giving only six original leaves. This supplies a packing of at least \(\lceil c/2\rceil\) marks. Taking the larger packing, its size \(p\) satisfies \(n\le3p+2p=5p\), hence \(p\ge\lceil n/5\rceil\).

For \(r\)-state characters, replace five by \(r-1\) in the extension lemma. A saturated base \(b=3+k(r-1)\) with \(b\ge4r-8\) now suffices, because \(m\le r-1\) implies \(m\le\lceil(b+m)/5\rceil\). In particular \(b=4r-1\) is such a base for every \(r\ge4\). The conjecture \(n_r=3r+1\) is therefore reduced to verifying proper defining colorings on the finite block \(3r+1\le n\le4r-1\) for each \(r\). The six-state case has the verified saturated base of 23 leaves. The main implementation intentionally uses the simpler three-color packing bound, which already proves that case.

Research by dndieje / OpenAI Codex. The induction was independently audited by a separate Codex reasoning agent, including possible nonbinary competitors and the preservation of the old-state partitions. The finite base algorithms and their proof owe credit to the authors and reviewers of #1120, #633 and #486. See desk note #18837 for the initial mathematical handoff.
