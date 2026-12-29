# Upper bounds for 13 and 14 strategies by counting missing sets

**Research note for human review · Moishepinto · 29 December 2026**

I propose $U_{13}\le683$ and $U_{14}\le1264$ for the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess). The calculation counts compatible missing sets across links. It uses the exact number of distinct neighbors at each prefix of a ranked independent set, including when leaves and degree-two vertices occur together.

| Order | Previous comparison | Proposed ceiling | Root split by 0, 1, 2 singletons | Table entries replayed |
|---:|---:|---:|---|---:|
| 13 | [790 in #909](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909) | 683 | 683, 330, 183 | 5,943 |
| 14 | [1,492 in #899](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899) | 1,264 | 1,264, 601, 331 | 7,003 |

This is a notes-only contribution. The project's object checker certifies lower bounds from a matrix. No new matrix record is claimed. The attached Lean code checks geometric lemmas and some counting implications. The finite calculation is in Python, with a second implementation checking every saved row. The application of the geometric lemmas and the counting induction below require human review.

**Reproduction.** Section 6 gives the commands and the exact limits of the formalization. The source blocks in Section 7 contain everything needed for the upper calculation with Python 3.12, and for the geometry audit with Lean and Mathlib v4.33.1. At order 14 the same recurrence gives 1,394 with signs disabled, 1,270 with degree-only lower estimates on prefix neighborhoods, and 1,264 with actual neighborhood counts. These are internal controls.

## Scope and prior work

For a symmetric payoff matrix $A$ write $U(A)$ for the number of strict local maxima of $x^TAx$ on the probability simplex. Let $U_N$ be its maximum over rational symmetric matrices of order $N$. The proposed finite bounds are

$$174\le U_{13}\le 683,\qquad 259\le U_{14}\le1264.$$

The lower endpoints come from the matrices in [Moishepinto #1299](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1299) and [mrcoven94 #899](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899). The upper argument also applies to arbitrary real symmetric matrices. Both maxima and the asymptotic question remain open.

**Attribution.** This calculation adapts the weighted link method used by mrcoven94, including [#899](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), the singleton and forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and especially the order, exchanges, forbidden pairs, dual signs and rank inequalities in [#1104](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1104) and its predecessors. Sections 1 and 3 give the geometric arguments so the proof can be checked locally. This implementation combines exact neighbor counts for every mixture of degrees, separate treatment of isolates with positive dual square, counts of pairs within a subset, and integer constraints on the weights in small links. Comparisons are with specified earlier calculations. No priority claim is intended.

## 1. Missing sets and the order property

For a point $x$ let $M(x)$ be the set of coordinates where $x_i=0$. Put $Q(v)=v^TAv$ on the tangent space $V=\{v:\sum v_i=0\}$, with bilinear form $D$. At a strict maximum the derivative on the tangent space of its support face vanishes and $Q$ is negative definite there. Indeed, small steps in both directions are feasible and a zero second derivative would make the quadratic constant along that line. For any two distinct strict maxima $x,y$ we have $Q(x-y)>0$, since a quadratic on their segment with strict local maxima at both ends must be strictly convex. Thus their missing sets are incomparable, including the case of equal sets. In particular an empty missing set rules out every other maximum.

A **link** at $P$ keeps points with $P\subseteq M(x)$ and replaces each missing set by $M(x)\setminus P$. The points remain strict maxima after deleting the coordinates of $P$. We may take any subfamily. If we further restrict the vertices allowed in the remaining missing sets, the other coordinates still belong to the simplex and stay positive at the counted points.

Call a family ordered if its points admit a linear order in which every nonzero choice of nonnegative coefficients on forward displacements gives a sum of positive $Q$. This passes to subfamilies and links. If $Q$ has at most one positive eigenvalue, such an order exists. With multiple points there is exactly one positive direction. In suitable coordinates $Q=t^2-\|z\|^2$, allowing additional null variables. Sort by $t$ from a common origin. Every forward displacement has $t>\|z\|$, preserved under positive addition. A singleton missing set suffices for this order since its face tangent has codimension one and is negative definite.

**Separation.** At an interior point $y$ of the order, write $S=M(y)$. Restrict $x-y$ to $S$ for every other point $x$ and divide by the sum on $S$, positive by incomparability. The earlier and later convex hulls of these probability vectors are disjoint. A common vector would let us subtract corresponding convex combinations of the full normalized displacements, later minus earlier. The result has positive $Q$ yet vanishes on $S$, a contradiction. Strictly separate these compact hulls and absorb the threshold into the coefficients since the vectors sum to one. The positive and negative coefficients separate $S$ into nonempty parts $B,C$ with zeros assigned arbitrarily. No earlier missing set contains $B$ and no later one contains $C$.

A singleton must occupy an endpoint. Thus every family has at most two singleton members. In the graph $G$ of two-element members every vertex has degree at most two, by taking its link. If there is a singleton, put it first by reversing the order when necessary. The earliest edge in a cycle would be interior, and separation forces one of its two vertices to disappear thereafter, contradicting its later cycle edge. Thus $G$ is then a forest. Independently, every pair of vertices occurs in at most two triple members by the link at that pair.

## 2. Weighted states and exchanges

Fix $N$ globally. After linking at $p$ vertices we count only residual missing sets of size $s\ge2$ on $m\le N-p$ available vertices. The weight of one such set is

$$W_p(s)=\frac{N!\,s!}{(p+s)!},\quad s\le N-p-1.$$

It is integral and $W_p(s)=sW_{p+1}(s-1)$. In particular all original weights are $N!$.

A table row has key $(p,m,b,f)$. The value $b=-1$ permits any family. Values $0,1,2$ require an order and $b$ uncounted singleton witnesses on distinct vertices outside the $m$ available vertices. These witnesses participate in the order. There is also a graph $F$ with $f$ edges and maximum degree at most two, no edge contained in any counted member. Its edges are disjoint from those of $G$, although vertices may coincide. The row entry at $e$ bounds total weight for exactly $e$ pair members. Rows need only cover
$0\le e\le\min(m-\mathbf1_{b>0},\binom m2-f)$.
Families with fewer than two available vertices or fewer than three simplex coordinates have weight zero. Unreachable child choices may be assigned zero. This can only enlarge the set of options in the maximization.

When ordered, at least $h=\max(0,e+b-2)$ pair events are interior. Select that many. Each replaces an outgoing vertex never seen later by an incoming vertex never seen earlier. A vertex used in both roles must enter before it leaves. Begin with the $k=m-h$ vertices outside the incoming list and perform these exchanges in their order, reusing the outgoing slot. Every member of size at least three is contained in the current set of $k$ vertices. For unordered states put $k=m$. Every large member also avoids $G$ by incomparability and avoids $F$. Its complement covers each graph, so its size is at most

$$L=\min(N-p-1,\ k,\ m-\lceil\max(e,f)/2\rceil).$$

If $L<3$ only the pair contribution remains. For ordered states we use two further restrictions.

* Assign each large member to the earliest set of live vertices that contains it. Initially the weight is at most $\max_{3\le s\le L}\binom ks W_p(s)$. At each exchange, newly eligible sets contain the incoming vertex. Delete it and bound their weight by $\max_{3\le s\le L}\binom{k-1}{s-1} W_p(s)$. Both bounds follow by averaging over the maximal chains of a Boolean lattice. An antichain intersects each chain at most once, and a fixed size-$j$ subset of a $q$-set lies on fraction $1/\binom qj$ of those chains.
* There are at most $2k-4$ triples for $k\ge3$. In the subsequence of triples, the first uses three first occurrences of slots and the last uses three last occurrences. Each intermediate triple has a singleton side in its separation partition in the full order. The corresponding vertex occurs for the first or last time there. Its slot must likewise be first or last among triples. Otherwise an intervening exchange would already have introduced that vertex or would later have to remove it, contradicting its occurrence property. There are only $2k$ slot occurrences of the two kinds together. This proves the bound for at least two triples, and smaller cases satisfy it directly.

## 3. Dual signs when a pair is present

This section concerns an unrestricted row with $e>0$. The face tangent at a pair has codimension two, so the positive index is at most two. Index at most one is covered by the ordered row. Assume index two. Nondegeneracy follows from the complementary dimensions of two positive and $\dim V-2$ negative directions. Thus the quadratic has a unique stationary point $o$ on the affine hull, possibly outside the simplex.

For each coordinate choose $n_i$ representing its differential, so $D(n_i,v)=v_i$. If $D(n_i,n_i)>0$, divide both $n_i$ and the corresponding affine coordinate by its positive square root. Use these scaled coordinates throughout this section. Set $B_{ij}=D(n_i,n_j)$ and $q_i=o_i$ in these coordinates. For a missing set $S$, the differentials indexed by $S$ are independent because $S$ is proper. Their representatives span the orthogonal complement of the face tangent $K$. Since $K$ is negative definite, $B_{SS}$ has inertia $(2,|S|-2)$, listing positive and negative indices.

Let $d_0=o-x$ at the point $x$. For any $v$ with nonnegative missing coordinates, $x+\epsilon v$ is feasible for sufficiently small positive $\epsilon$. Comparing the objective there and at $x$ gives

$$\epsilon^2D(v,v)-2\epsilon D(d_0,v)\le0.$$

Hence $D(d_0,v)\ge0$, strictly if $D(v,v)>0$. At a pair $ij$, the dual block is positive definite with diagonal entries one. The sum of the normals has both missing coordinates equal to $1+B_{ij}>0$ and positive curvature, so $q_i+q_j>0$. Every nonisolated vertex of $G$ has positive dual square.

Each coordinate with positive dual square has an ordered link, since restriction to its kernel removes one positive direction. Fix such orders using Section 1. Call a triple exceptional if it is at an endpoint in one of these links. Let $a,d,c$ count the vertices of degree one, two and zero in $G$, respectively. Let $r$ be the number of isolates with positive dual square. In each link the singleton members already occupy as many endpoints as the degree. At most $a+2r$ triples are exceptional. Call the others ordinary.

**Sign lemma from [#1104](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1104).** In an ordinary triple $S=\{i,j,k\}$ with $i,j$ nonisolated, $q_i+q_j<0$. The following proof works with the adjugate and inward directions.

Write $s=B_{ij},\ t=B_{ik},\ u=B_{jk},\ h=B_{kk}$. Set

$$M=B_{SS}=\begin{pmatrix}1&s&t\\s&1&u\\t&u&h\end{pmatrix},\qquad
\Delta=h(1-s^2)+2stu-t^2-u^2<0.$$

Here $\Delta$ is the determinant, negative by inertia. Write $J$ for the adjugate. For $v$ with vector of missing coordinates $p$, the projection to $K^\perp$ has coefficients $Jp/\Delta$ in the basis of normals. The discarded part has nonpositive curvature, so $p^TJp\le\Delta D(v,v)$. The Lean theorem `Block.project` checks the identity by multiplying out and using nonpositivity on the kernel.

In the link at $i$, take displacements towards a later and an earlier point. Their $j,k$ coordinates give two nonnegative rays $X=(x,y)$ and $Y=(z,w)$. Every $aX-bY$ with $a,b\ge0$ and $a+b>0$ has **negative** value for the $j,k$ subform of $J$, by the order property and the projection inequality. Write that form as $A\xi^2+2B\xi\eta+C\eta^2$. Both diagonal entries are negative. Indeed one can eliminate $\eta$ by taking $a=w,b=y$, unless both vanish, in which case the first ray already lies on the first axis. Swap the roles for the other axis. The negative-value condition excludes zero combinations throughout.

Also $AC-B^2=\Delta<0$. If $B\le0$, take $a=-Az-Bw$ and $b=-Ax-By$. Both are nonnegative. If both vanished we would have $x=z=0$ and two vertical rays, contradicting the negative-value condition by cancellation. For the resulting vector $A\xi+B\eta=0$. But $A$ times its form value equals $(A\xi+B\eta)^2+(AC-B^2)\eta^2\le0$, contradicting negativity of both $A$ and the form value. Thus $B>0$. This is `Opposed.offdiag`.

Applying this calculation at $i,j$ gives $1-s^2<0,\ I=su-t>0,\ J_0=st-u>0$. If $h>0$, the same argument at $k$ gives $T=tu-sh>0$, now with subdeterminant $h\Delta<0$. Suppose $s\ge0$. Even when $h\le0$ we get $T>0$, since $(s^2-1)t=sJ_0+I>0$ and $(s^2-1)u=sI+J_0>0$. This contradicts

$$s\Delta=(s^2-1)T+I J_0.$$

Consequently $s<-1$, and $(s-1)(t+u)=I+J_0>0$ gives $t+u<0$.

For the last step let $Z=(t-su)n_i+(u-st)n_j+(s^2-1)n_k$. Its three missing coordinates are $(0,0,-\Delta)$, so it is inward and $D(Z,Z)=(s^2-1)(-\Delta)>0$. Thus $D(d_0,Z)>0$. The direction

$$V=(-\Delta)(-n_i-n_j)-(-(t+u))Z$$

has its first two missing coordinates positive and its last one zero. Apply $D(d_0,V)\ge0$ to get $D(d_0,n_i+n_j)<0$. This is precisely $q_i+q_j<0$. The argument allows individual zero inward derivatives.

## 4. Counting neighbors and ordinary triples

Among nonisolates rank the $H$ negative $q$ values by decreasing magnitude and the $P=a+d-H$ nonnegative ones by decreasing value. Break ties arbitrarily. Negatives form an independent set. Write $z_l$ for the exact number of distinct neighbors of the first $l$ negatives. By the pair inequality at least $z_l$ nonnegatives strictly exceed the magnitude of negative number $l$. By the sign lemma the first $z_l$ nonnegatives cannot be its ordinary partners.

The procedure `prefixes` enumerates successive increments of $z_l$. It starts with $a$ untouched degree-one and $d$ untouched degree-two vertices. In addition it remembers how many previously reached nonnegatives still have one incident edge to use. Choose each next negative from the untouched pool. Fill its one or two edges with distinct neighbors from the remembered pool and the two untouched pools, removing the chosen negative first. Each fresh neighbor increases the union by one. A fresh degree-two neighbor enters the remembered pool. An old neighbor has used its last edge. At the end the remaining degree-one count must be even, and if any degree-two vertex remains there must be at least three vertices with positive residual degree. Every actual graph and rank order passes these tests. The independent replay generates every disjoint union of paths and cycles on the nonisolates, then every ordered independent sequence, and reads the union sizes directly.

The number of potential partners for negative rank $l$ is at most $m-1-z_l$. Nonnegative rank $j$ has at most $c+\#\{l:z_l<j\}$ partners. The ordinary triples through each nonisolate form a forest in its link, by Section 1. The total incidences for negatives and nonnegatives are therefore at most

$$A_-=\sum_l\max(0,m-2-z_l),\quad
 A_+=\sum_{j=1}^P\max(0,c-1+\#\{l:z_l<j\}).$$

Put $D_0=A_-+A_+$. Assign each exceptional triple to one endpoint witnessing it. At most $a$ assignments can go to leaves and at most $2r$ to isolates. An exception assigned to an isolate contains at most two nonisolates. All isolate incidences together are at most $c(m-1)$ by the degree-two bound in their links. Thus for $t$ total triples

$$3t\le D_0+c(m-1)+3a+4r.$$

Let the core consist of the $H$ negatives and $c$ isolates, with $u=H+c$. An ordinary triple has at most one nonnegative nonisolate. Write $X$ for the number entirely inside the core and $Y$ for the number meeting that last group. Then

$$Y\le A_+,\qquad 3X+Y\le u(u-1),\qquad
2(X+Y)\le D_0+c(c-1).$$

The middle inequality counts pairs within the core, each used at most twice. The last one charges each ordinary triple at least two units by counting its nonisolates plus its pairs of isolates. Finally

$$3X\le (H+r)\max(0,u-2)+(c-r)\max(0,u-1).$$

Indeed, on the other $u-1$ core vertices the ordinary edges in a positive-square vertex link form a forest. In the case of an isolate, the earliest edge of any cycle would be interior because ordinary triples are never endpoints in that order, so separation again rules it out. Other isolate links have maximum degree two. These inequalities, together with $t\le X+Y+a+2r$, give `triple_cap` by eliminating $X,Y$ and taking the largest allowance over possible rank sequences. The replay loops over $Y$ instead.

## 5. Recurrence and integer checks

For each permitted $e$, put $a=2(e-d)$ and $c=m-a-d$, ranging over $0\le d\le e$ with nonnegative counts. A degree-two vertex requires at least three nonisolates. With a singleton witness a nonempty forest needs leaves. Omit the corresponding impossible cases.

At a vertex with $G$-degree $g$ and $F$-degree $j$, link all the large members containing that vertex. Its $g$ pair neighbors become singleton witnesses. All $g+j$ neighbors are unavailable in the large members by incomparability or prohibition. The child has parameters

$$p'=p+1,\qquad m'=m-1-g-j,\qquad f'=\max(0,\max(e,f)-2(g+j)).$$

In either graph the deleted edges are all incident to the removed neighbors, including edges at the linking vertex. Thus at least $f'$ edges of the larger graph survive. Keep any $f'$ as forbidden. If $g>0$ set $b'=g$. Otherwise inherit an order when available, including at the $r$ positive-square isolates in the index-two case. In all other cases allow the unrestricted child. The sum of child weights equals the parental weight beyond pairs by the weight identity.

Two independent upper estimates on that sum suffice.

1. For every vertex take the maximum child weight over child pair counts at each $0\le j\le\min(2,f,m-1-g)$. Maximize the sum subject to $\sum j=2f$. Here any isolate without an inherited order may use an unrestricted link. This is the degree estimate.
2. For $m\le10$ retain each child pair count $t_i$ and maximize over $j$ separately at each vertex. In the index-two case try each $0\le r\le c$ using ordered links for those $r$ isolates. Maximize the sum subject to $\sum t_i=3t$, since an original triple is a pair in three vertex links. Both maximizations add arrays by taking the largest sum of entries whose indices add to the given budget.

Use the smaller estimate for each $t$. The capacity $C_0=m(m-1)-2(e+f)$ satisfies $3t\le C_0$, as each allowed pair has at most two triple extensions. Deficit $C_0-3t=1$ is impossible. At vertex $i$ the sum of incident deficits is $2(m-1-g_i-j_i-t_i)$, which is even. Apply the ordered triple restriction or Section 4 where appropriate.

Subtract $tW_p(3)$ from the budget, reject a negative remainder, round the rest down to a multiple of $\gcd_{4\le s\le L}W_p(s)$ and add the triple contribution back. When $L=3$ the remainder must be zero. Maximize across the allowed parameters, including the separate ordered alternative in Section 3. For $m>10$ skip the second estimate and signs, and discard any $F$ information for that row. Apply the ordered antichain estimate of Section 2 where relevant, round the large weight down to a multiple of $\gcd_{3\le s\le L}W_p(s)$, and add $eW_p(2)$. A positive-$f$ row may also take the minimum with the same entry for $f-1$, since forgetting an edge relaxes the problem.

This is an induction on decreasing $p$, using increasing $f$ at the same depth and evaluating the ordered alternative before the unrestricted row. Branches skipped because their degree bound is below a previous upper estimate cannot increase the maximum of these estimates. The numerical cutoff only relaxes constraints.

Finally count $j=0,1,2$ true singleton missing sets. The other members avoid their vertices. With $T$ denoting the row just constructed, the corresponding bound is

$$j+\left\lfloor\frac{\max T(0,N-j,b,0)}{N!}\right\rfloor,\qquad
 b=-1\text{ if }j=0,\quad b=j\text{ otherwise}.$$

Also allow one full-support point. The three bounds are $(683,330,183)$ at order 13 and $(1264,601,331)$ at order 14. The latter unrestricted root, split by $e=0,\ldots,14$, is

$$1264,\ 1177,\ 1115,\ 1079,\ 1017,\ 955,\ 893,\ 831,\ 769,\ 707,\ 645,\ 583,\ 521,\ 459,\ 398.$$

In each of the two root calculations the largest ceiling occurs in the branch with no singleton or pair missing sets. A possible further refinement is to impose joint compatibility of overlapping nine-vertex links within a ten-vertex family.

## 6. Verification and scope

The Lean file contains 35 theorems, including two small examples. The key correspondence is as follows.

| Lean declarations | What they prove |
|---|---|
| `positive_chord`, `negative_face`, `missing_antichain` | Start with strict local maxima of a real bilinear quadratic on a finite simplex. Derive both curvature signs and an index witnessing incomparability. |
| `orient`, `future_convex`, `hull_disjoint`, `ordered_partition` | Given a one-positive-direction model, a projection on whose kernel the quadratic form is nonpositive, and finite normalized displacements in the two cones, derive the partition using geometric Hahn–Banach separation. |
| `singleton_endpoint`, `pair_exchange` | Apply the partition to one or two missing coordinates. |
| `Block.project`, `linked_of_order`, `Block.rowSigns` | Prove the signed projection inequality, construct admissible rays from a link order, and derive the signs of the two row sums. |
| `sign_from_local`, `sign_pair_from_local` | Use one-sided local inequalities in coordinates centered at the stationary point to derive the ordinary triple and pair signs. |
| `count_caps` | Derive the integer caps from the incidence inequalities. |

The geometric hypotheses are explicit. The proof of the triple sign takes a symmetric form, three normalized dual representatives with the stated Gram entries, a negative determinant, nonpositivity on their common kernel, two-sided link witnesses wherever required, and the local maximum inequalities. The passage from the positive index of the original form to the dual block, the construction of all the orders and normalized inputs, the graph and incidence counts, and the induction connecting the recurrence to $U_N$ are justified in the written argument. They have not been formalized end to end. The two Python programs check the arithmetic of that recurrence and share its mathematical assumptions.

### Reproduction

Save each source block in Section 7 under its heading, in the same directory. With Python 3.12 the following runs without third-party libraries or a network connection.

```sh
python3 -IB verify.py
```

The expected observations are 105 graph shapes, 136,003 ordered independent sequences including the empty one for each graph, 415 cap checks, 888 and 1,030 rows, and the two root splits at the start of this note. The negative control changes a table entry and must be rejected. To run the primary implementation by itself use `python3 -IB upper.py 13 14`. The controls are `run(14, "unsigned")` and `run(14, "degree")` in `upper.py`.

For the Lean check, run the following from the directory with the source files. Set `MATHLIB_DIR` to a prepared Mathlib v4.33.1 checkout at `0df444a360eaa60ab8c11dca51a86af692955474` with its dependencies and cache available. Use Lean v4.33.1 at `819816b2e0a3bf405af45ae5c7af2491d8f5bee6` on the PATH.

```sh
export LEAN_PATH="$PWD:$(cd "$MATHLIB_DIR" && lake env printenv LEAN_PATH)"
lean -DwarningAsError=true -o ESSGeometry.olean ESSGeometry.lean
leanchecker -v ESSGeometry
lean -DwarningAsError=true Audit.lean
```

The compiler and kernel replay succeeded locally. The axiom report for all 35 declarations contains only subsets of `propext`, `Classical.choice` and `Quot.sound`. The two example theorems exercise the two-ray conditions and row signs at a block with diagonal one and off-diagonal entries $-2$. Neither the type checker nor the Python tests constitute an independent mathematical review.

I used OpenAI Codex (GPT-6) for the analysis, implementation and audit. The example matrices and previous mathematical arguments retain the credits listed above.

## 7. Source files

### ESSGeometry.lean

```lean
import Mathlib.Analysis.LocallyConvex.Separation
import Mathlib.Analysis.Convex.Topology
import Mathlib.LinearAlgebra.QuadraticForm.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

set_option autoImplicit false

open Filter Set Topology
open scoped BigOperators
namespace ESSGeometry

/-! Strict local maxima and face curvature on the simplex. -/
section Simplex

variable {ι : Type} [Fintype ι]

abbrev Game (ι : Type) := (ι → ℝ) →ₗ[ℝ] (ι → ℝ) →ₗ[ℝ] ℝ

def simplex (ι : Type) [Fintype ι] : Set (ι → ℝ) :=
  {x | (∀ i, 0 ≤ x i) ∧ ∑ i, x i = 1}

def Peak (B : Game ι) (x : ι → ℝ) : Prop :=
  x ∈ simplex ι ∧ ∀ᶠ z in 𝓝 x, z ∈ simplex ι → z ≠ x → B z z < B x x

variable {B : Game ι} {x y v : ι → ℝ}

theorem Peak.drop (hx : Peak B x) (hv : v ≠ 0)
    (hs : ∀ᶠ t in 𝓝[>] (0 : ℝ), x + t • v ∈ simplex ι) :
    ∀ᶠ t in 𝓝[>] (0 : ℝ), B (x + t • v) (x + t • v) < B x x := by
  have hc : Continuous (fun t : ℝ => x + t • v) :=
    continuous_const.add (continuous_id.smul continuous_const)
  have ht : Tendsto (fun t : ℝ => x + t • v) (𝓝[>] 0) (𝓝 x) :=
    tendsto_nhdsWithin_of_tendsto_nhds (by simpa using hc.tendsto 0)
  filter_upwards [ht.eventually hx.2, hs, self_mem_nhdsWithin] with t hm hd hp
  exact hm hd (by simp [hv, ne_of_gt (show 0 < t from hp)])

theorem segment_feasible (hx : x ∈ simplex ι) (hy : y ∈ simplex ι) :
    ∀ᶠ t in 𝓝[>] (0 : ℝ), x + t • (y - x) ∈ simplex ι := by
  filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < 1 by norm_num)] with t ht
  constructor
  · intro i
    simp only [Pi.add_apply, Pi.smul_apply, Pi.sub_apply, smul_eq_mul]
    nlinarith [mul_nonneg (sub_nonneg.mpr ht.2.le) (hx.1 i),
      mul_nonneg ht.1.le (hy.1 i)]
  · simp only [Pi.add_apply, Pi.smul_apply, Pi.sub_apply, smul_eq_mul,
      Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, hx.2, hy.2]
    ring

/-- Strict maxima at opposite ends of a segment force positive curvature. -/
theorem positive_chord (hx : Peak B x) (hy : Peak B y) (hne : x ≠ y) :
    0 < B (y - x) (y - x) := by
  have h₁ := hx.drop (sub_ne_zero.mpr hne.symm) (segment_feasible hx.1 hy.1)
  have h₂ := hy.drop (sub_ne_zero.mpr hne) (segment_feasible hy.1 hx.1)
  have ht : ∀ᶠ t in 𝓝[>] (0 : ℝ), t ∈ Ioo 0 1 := Ioo_mem_nhdsGT zero_lt_one
  obtain ⟨t, ⟨h, h'⟩, ht0, ht1⟩ := ((h₁.and h₂).and ht).exists
  by_contra! hbad
  have hpos := mul_nonneg (mul_nonneg ht0.le (sub_nonneg.mpr ht1.le))
    (neg_nonneg.mpr hbad)
  simp only [map_add, map_sub, map_smul, LinearMap.add_apply, LinearMap.sub_apply,
    LinearMap.smul_apply, smul_eq_mul] at h h' hpos
  linarith only [h, h', hpos]

theorem face_feasible (hx : x ∈ simplex ι)
    (hv : ∑ i, v i = 0) (hzero : ∀ i, x i = 0 → v i = 0) :
    ∀ᶠ t in 𝓝[>] (0 : ℝ), x + t • v ∈ simplex ι := by
  have hp : ∀ᶠ t in 𝓝 (0 : ℝ), ∀ i, 0 ≤ x i + t * v i := by
    apply eventually_all.mpr
    intro i
    by_cases h : x i = 0
    · simp [h, hzero i h]
    have hpos : 0 < x i := lt_of_le_of_ne (hx.1 i) (Ne.symm h)
    have hc : Continuous (fun t : ℝ => x i + t * v i) :=
      continuous_const.add (continuous_id.mul continuous_const)
    have hj := (hc.tendsto 0).eventually (lt_mem_nhds (show 0 < x i + 0 * v i by simpa))
    exact hj.mono fun _ he => le_of_lt he
  filter_upwards [hp.filter_mono nhdsWithin_le_nhds] with t ht
  refine ⟨ht, ?_⟩
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_add_distrib,
    ← Finset.mul_sum, hx.2, hv, mul_zero, add_zero]

/-- Negative definiteness on the support tangent, including boundary peaks. -/
theorem negative_face (hx : Peak B x) (hne : v ≠ 0)
    (hv : ∑ i, v i = 0) (hzero : ∀ i, x i = 0 → v i = 0) : B v v < 0 := by
  have ha := hx.drop hne (face_feasible hx.1 hv hzero)
  have hb := hx.drop (neg_ne_zero.mpr hne) (face_feasible hx.1
    (by simp [hv]) (by intro i hi; simp [hzero i hi]))
  obtain ⟨t, h, h'⟩ := (ha.and hb).exists
  by_contra! hbad
  have hn := mul_nonneg (sq_nonneg t) hbad
  simp only [map_add, map_neg, map_smul, LinearMap.add_apply, LinearMap.neg_apply,
    LinearMap.smul_apply, smul_eq_mul] at h h'
  linarith only [h, h', hn]

theorem missing_antichain (hx : Peak B x) (hy : Peak B y) (hne : x ≠ y) :
    ∃ i, x i = 0 ∧ 0 < y i := by
  by_contra! hbad
  have hz : ∀ i, x i = 0 → (y-x) i = 0 := by
    intro i hi
    exact sub_eq_zero.mpr ((le_antisymm (hbad i hi) (hy.1.1 i)).trans hi.symm)
  exact (negative_face hx (sub_ne_zero.mpr hne.symm)
    (by simp [Finset.sum_sub_distrib, hx.1.2, hy.1.2]) hz).not_gt (positive_chord hx hy hne)

end Simplex

/-! One positive direction and the separation partition. -/
section Cone

variable {E F : Type} [AddCommGroup E] [Module ℝ E]
  [NormedAddCommGroup F] [NormedSpace ℝ F]

def future (τ : E →ₗ[ℝ] ℝ) (w : E →ₗ[ℝ] F) : Set E :=
  {x | ‖w x‖ < τ x}

variable (τ : E →ₗ[ℝ] ℝ) (w : E →ₗ[ℝ] F)

theorem orient {x : E} (hp : 0 < (τ x)^2 - ‖w x‖^2) :
    x ∈ future τ w ∨ -x ∈ future τ w := by
  simp only [future, mem_ofPred_eq, map_neg, norm_neg]
  by_contra! h
  nlinarith [mul_nonneg (sub_nonneg.mpr h.1) (sub_nonneg.mpr h.2)]

theorem future_add {x y : E} (hx : x ∈ future τ w) (hy : y ∈ future τ w) :
    x + y ∈ future τ w := by
  simp only [future, mem_ofPred_eq, map_add]
  exact lt_of_le_of_lt (norm_add_le _ _) (add_lt_add hx hy)

theorem future_smul {x : E} (hx : x ∈ future τ w) {a : ℝ} (ha : 0 < a) :
    a • x ∈ future τ w := by
  simp only [future, mem_ofPred_eq, map_smul, norm_smul, Real.norm_eq_abs,
    abs_of_pos ha, smul_eq_mul]
  exact mul_lt_mul_of_pos_left hx ha

theorem future_convex : Convex ℝ (future τ w) := by
  intro x hx y hy a b ha hb hab
  rcases ha.eq_or_lt with rfl | ha
  · simp_all only [zero_add, zero_smul, one_smul]
  rcases hb.eq_or_lt with rfl | hb
  · simp_all only [add_zero, zero_smul, one_smul]
  exact future_add τ w (future_smul τ w hx ha) (future_smul τ w hy hb)

theorem future_pos {x : E} (hx : x ∈ future τ w) :
    0 < (τ x)^2 - ‖w x‖^2 := by
  change ‖w x‖ < τ x at hx
  nlinarith [norm_nonneg (w x)]

variable {ι : Type}

/-- Normalized earlier and later displacements cannot share a projected barycenter. -/
theorem hull_disjoint (P : E →ₗ[ℝ] (ι → ℝ))
    (hker : ∀ x, P x = 0 → (τ x)^2 - ‖w x‖^2 ≤ 0)
    {L R : Set E} (hL : ∀ x ∈ L, -x ∈ future τ w) (hR : R ⊆ future τ w) :
    Disjoint (convexHull ℝ (P '' L)) (convexHull ℝ (P '' R)) := by
  rw [← P.image_convexHull, ← P.image_convexHull]
  apply Set.disjoint_left.mpr
  rintro z ⟨x, hx, hpx⟩ ⟨y, hy, hpy⟩
  have hneg : Convex ℝ {u : E | -u ∈ future τ w} :=
    (future_convex τ w).linear_preimage (-LinearMap.id)
  have hx' : -x ∈ future τ w := convexHull_min (t := {u : E | -u ∈ future τ w})
    (fun u hu => hL u hu) hneg hx
  have hy' := convexHull_min hR (future_convex τ w) hy
  exact (hker (y + -x) (by rw [map_add, map_neg, hpx, hpy, add_neg_cancel])).not_gt
    (future_pos τ w (future_add τ w hy' hx'))

variable [Fintype ι]

theorem linear_average [DecidableEq ι] (f : StrongDual ℝ (ι → ℝ)) (p : ι → ℝ) :
    f p = ∑ i, p i * f (Pi.single i 1) := by
  have hp : (∑ i, p i • (Pi.single i 1 : ι → ℝ)) = p := by
    ext j
    simp [Finset.sum_apply, Pi.single_apply]
  calc
    f p = f (∑ i, p i • (Pi.single i 1 : ι → ℝ)) := congrArg f hp.symm
    _ = _ := by simp [map_sum, map_smul, smul_eq_mul]

/-- A finite separation argument with the threshold assigned to the second part. -/
theorem partition_hulls (L R : Set (ι → ℝ)) (lf : L.Finite) (rf : R.Finite)
    (ln : L.Nonempty) (rn : R.Nonempty)
    (lp : ∀ p ∈ L, (∀ i, 0 ≤ p i) ∧ ∑ i, p i = 1)
    (rp : ∀ p ∈ R, (∀ i, 0 ≤ p i) ∧ ∑ i, p i = 1)
    (hd : Disjoint (convexHull ℝ L) (convexHull ℝ R)) :
    ∃ S : Set ι, S.Nonempty ∧ Sᶜ.Nonempty ∧
      (∀ p ∈ L, ∃ i ∈ S, 0 < p i) ∧ (∀ p ∈ R, ∃ i ∈ Sᶜ, 0 < p i) := by
  classical
  obtain ⟨f, u, v, hL, huv, hR⟩ :=
    geometric_hahn_banach_compact_closed (convex_convexHull ℝ L)
      (lf.isCompact_convexHull ℝ) (convex_convexHull ℝ R)
      (rf.isCompact_convexHull ℝ).isClosed hd
  let S : Set ι := {i | f (Pi.single i 1) < u}
  have left : ∀ p ∈ L, ∃ i ∈ S, 0 < p i := by
    intro p hp
    have hf := hL p (subset_convexHull ℝ L hp)
    obtain ⟨hn, hs⟩ := lp p hp
    by_contra! hnex
    apply hf.not_ge
    rw [linear_average f p]
    calc
      u = ∑ i, p i * u := by rw [← Finset.sum_mul, hs, one_mul]
      _ ≤ _ := Finset.sum_le_sum fun i _ => by
        by_cases hi : i ∈ S
        · rw [le_antisymm (hnex i hi) (hn i), zero_mul, zero_mul]
        exact mul_le_mul_of_nonneg_left (le_of_not_gt hi) (hn i)
  have right : ∀ p ∈ R, ∃ i ∈ Sᶜ, 0 < p i := by
    intro p hp
    have hf := huv.trans (hR p (subset_convexHull ℝ R hp))
    obtain ⟨hn, hs⟩ := rp p hp
    by_contra! hnex
    apply hf.not_ge
    rw [linear_average f p]
    calc
      _ ≤ ∑ i, p i * u := Finset.sum_le_sum fun i _ => by
        by_cases hi : i ∈ S
        · exact mul_le_mul_of_nonneg_left (le_of_lt hi) (hn i)
        rw [le_antisymm (hnex i hi) (hn i), zero_mul, zero_mul]
      _ = u := by rw [← Finset.sum_mul, hs, one_mul]
  obtain ⟨p, hp⟩ := ln
  obtain ⟨q, hq⟩ := rn
  obtain ⟨i, hi, _⟩ := left p hp
  obtain ⟨j, hj, _⟩ := right q hq
  exact ⟨S, ⟨i, hi⟩, ⟨j, hj⟩, left, right⟩

theorem ordered_partition (P : E →ₗ[ℝ] (ι → ℝ))
    (hker : ∀ x, P x = 0 → (τ x)^2 - ‖w x‖^2 ≤ 0)
    (L R : Set E) (lf : L.Finite) (rf : R.Finite) (ln : L.Nonempty) (rn : R.Nonempty)
    (hL : ∀ x ∈ L, -x ∈ future τ w) (hR : R ⊆ future τ w)
    (lp : ∀ p ∈ P '' L, (∀ i, 0 ≤ p i) ∧ ∑ i, p i = 1)
    (rp : ∀ p ∈ P '' R, (∀ i, 0 ≤ p i) ∧ ∑ i, p i = 1) :
    ∃ S : Set ι, S.Nonempty ∧ Sᶜ.Nonempty ∧
      (∀ x ∈ L, ∃ i ∈ S, 0 < P x i) ∧ (∀ x ∈ R, ∃ i ∈ Sᶜ, 0 < P x i) := by
  obtain ⟨S, h₁, h₂, h₃, h₄⟩ := partition_hulls _ _ (lf.image P) (rf.image P)
    (ln.image P) (rn.image P) lp rp (hull_disjoint τ w P hker hL hR)
  exact ⟨S, h₁, h₂, fun x hx => h₃ _ ⟨x, hx, rfl⟩, fun x hx => h₄ _ ⟨x, hx, rfl⟩⟩

end Cone

/-! Two projected rays in a link. We work with the adjugate coefficients
rather than dividing by the negative determinant of the dual matrix. -/
section Rays

def binary (a b d x y : ℝ) : ℝ := a*x^2 + 2*b*x*y + d*y^2

def Opposed (a b d : ℝ) : Prop :=
  ∃ x y u v : ℝ, 0 ≤ x ∧ 0 ≤ y ∧ 0 ≤ u ∧ 0 ≤ v ∧
    ∀ r s : ℝ, 0 ≤ r → 0 ≤ s → 0 < r+s →
      binary a b d (r*x - s*u) (r*y - s*v) < 0

variable {a b d : ℝ}

theorem Opposed.swap (h : Opposed a b d) : Opposed d b a := by
  obtain ⟨x,y,u,v,hx,hy,hu,hv,hq⟩ := h
  refine ⟨y,x,v,u,hy,hx,hv,hu,?_⟩
  intro r s hr hs hp
  rw [show binary d b a (r*y-s*v) (r*x-s*u) =
      binary a b d (r*x-s*u) (r*y-s*v) by unfold binary; ring]
  exact hq r s hr hs hp

theorem Opposed.first (h : Opposed a b d) : a < 0 := by
  obtain ⟨x,y,u,v,hx,hy,hu,hv,hq⟩ := h
  by_contra! ha
  by_cases hsum : 0 < v+y
  · have H := hq v y hv hy hsum
    rw [show v*y-y*v = 0 by ring] at H
    exact H.not_ge (by simpa [binary] using mul_nonneg ha (sq_nonneg (v*x-y*u)))
  have H := hq 1 0 zero_le_one le_rfl (by norm_num)
  rw [show y = 0 by linarith] at H
  exact H.not_ge (by simpa [binary] using mul_nonneg ha (sq_nonneg x))

/-- A nonpositive off-diagonal would give a forbidden combination on
the line a X + b Y = 0. This avoids a choice of angular order. -/
theorem Opposed.offdiag (h : Opposed a b d) (hdet : a*d-b^2 < 0) : 0 < b := by
  have ha := h.first
  obtain ⟨x,y,u,v,hx,hy,hu,hv,hq⟩ := h
  by_contra! hb
  let r := (-a)*u + (-b)*v
  let s := (-a)*x + (-b)*y
  have hn : 0 < -a := neg_pos.mpr ha
  have hm : 0 ≤ -b := neg_nonneg.mpr hb
  have hr : 0 ≤ r := add_nonneg (mul_nonneg hn.le hu) (mul_nonneg hm hv)
  have hs : 0 ≤ s := add_nonneg (mul_nonneg hn.le hx) (mul_nonneg hm hy)
  have hp : 0 < r+s := by
    by_contra! hbad
    have hu0 : u = 0 := by
      by_contra hne
      have hpos := mul_pos hn (lt_of_le_of_ne hu (Ne.symm hne))
      have hmore := mul_nonneg hm hv
      unfold r at hbad
      linarith
    have hx0 : x = 0 := by
      by_contra hne
      have hpos := mul_pos hn (lt_of_le_of_ne hx (Ne.symm hne))
      have hmore := mul_nonneg hm hy
      unfold s at hbad
      linarith
    have hypos : 0 < y := by
      by_contra! hbad'
      have H := hq 1 0 zero_le_one le_rfl (by norm_num)
      simp [binary, hx0, le_antisymm hbad' hy] at H
    have H := hq v y hv hy (by linarith)
    rw [show v*y-y*v = 0 by ring] at H
    simp [binary, hx0, hu0] at H
  let X := r*x-s*u
  let Y := r*y-s*v
  have hz : a*X + b*Y = 0 := by unfold X Y r s; ring
  have he : a * binary a b d X Y = (a*X+b*Y)^2 + (a*d-b^2)*Y^2 := by
    unfold binary
    ring
  rw [hz, zero_pow (by decide : (2:ℕ) ≠ 0), zero_add] at he
  have hpos : 0 < a * binary a b d X Y := mul_pos_of_neg_of_neg ha (hq r s hr hs hp)
  rw [he] at hpos
  exact hpos.not_ge (mul_nonpos_of_nonpos_of_nonneg hdet.le (sq_nonneg Y))

end Rays

/-! A normalized dual Gram block [1,s,t; s,1,u; t,u,h]. -/
section DualSigns

def det3 (s t u h : ℝ) : ℝ := h*(1-s^2) + 2*s*t*u - t^2 - u^2

theorem pair_sign {s x y : ℝ} (hpos : 0 < binary 1 s 1 1 1)
    (hne : 0 < x+y) : 0 < (x+s*y) + (s*x+y) := by
  unfold binary at hpos
  have H : 0 < 1+s := by linarith
  linarith only [mul_pos H hne]

/-- The i,j,k link restrictions of the adjugate, in that order.
The third restriction is needed only if the k normal has positive square. -/
theorem triple_rows {s t u h : ℝ} (hd : det3 s t u h < 0)
    (hi : Opposed (h-t^2) (s*t-u) (1-s^2))
    (hj : Opposed (h-u^2) (s*u-t) (1-s^2))
    (hk : 0 < h → Opposed (h-u^2) (t*u-s*h) (h-t^2)) :
    1+s < 0 ∧ t+u < 0 := by
  have hK := hi.swap.first
  have hJ := hi.offdiag (by unfold det3 at hd; linarith only [hd])
  have hI := hj.offdiag (by unfold det3 at hd; linarith only [hd])
  have he : s*det3 s t u h = (s^2-1)*(t*u-s*h) + (s*u-t)*(s*t-u) := by
    unfold det3
    ring
  have hs : s < 0 := by
    by_contra! hs₀
    have hB : 0 < t*u-s*h := by
      rcases lt_or_ge 0 h with hp | hn
      · apply (hk hp).offdiag
        rw [show (h-u^2)*(h-t^2)-(t*u-s*h)^2 = h*det3 s t u h by unfold det3; ring]
        exact mul_neg_of_pos_of_neg hp hd
      · have hL : 0 < s^2-1 := by linarith only [hK]
        have ht : 0 < t := by
          by_contra! ht
          linarith only [mul_nonpos_of_nonneg_of_nonpos hL.le ht, hI,
            mul_nonneg hs₀ hJ.le]
        have hu : 0 < u := by
          by_contra! hu
          linarith only [mul_nonpos_of_nonneg_of_nonpos hL.le hu, hJ,
            mul_nonneg hs₀ hI.le]
        exact sub_pos.mpr ((mul_nonpos_of_nonneg_of_nonpos hs₀ hn).trans_lt (mul_pos ht hu))
    have hp := add_pos (mul_pos (show 0 < s^2-1 by linarith only [hK]) hB) (mul_pos hI hJ)
    rw [← he] at hp
    exact hp.not_ge (mul_nonpos_of_nonneg_of_nonpos hs₀ hd.le)
  constructor
  · by_contra! hbad
    linarith only [hK, mul_nonneg (show 0 ≤ 1-s by linarith only [hs]) hbad]
  · by_contra! hbad
    linarith only [mul_nonpos_of_nonpos_of_nonneg (show s-1 ≤ 0 by linarith only [hs]) hbad,
      hI, hJ]

/-- The row sum is negative even if some inward multipliers vanish. -/
theorem triple_sign {s t u h x y z : ℝ} (hd : det3 s t u h < 0)
    (hi : Opposed (h-t^2) (s*t-u) (1-s^2))
    (hj : Opposed (h-u^2) (s*u-t) (1-s^2))
    (hk : 0 < h → Opposed (h-u^2) (t*u-s*h) (h-t^2))
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) (hne : 0 < x+y+z) :
    (x+s*y+t*z) + (s*x+y+u*z) < 0 := by
  obtain ⟨ha,hb⟩ := triple_rows hd hi hj hk
  rcases lt_or_ge 0 z with hp | hzero
  · linarith only [mul_nonpos_of_nonpos_of_nonneg ha.le (add_nonneg hx hy),
      mul_neg_of_neg_of_pos hb hp]
  · have hp : 0 < x+y := by linarith only [hne, hzero]
    linarith only [mul_neg_of_neg_of_pos ha hp, mul_nonpos_of_nonpos_of_nonneg hb.le hz]

end DualSigns

/-! Relating the two-ray calculation to the original quadratic form.
All vectors in this section belong to the affine hull's translation space. -/
section Projection

variable {E : Type} [AddCommGroup E] [Module ℝ E]

abbrev Form (E : Type) [AddCommGroup E] [Module ℝ E] := E →ₗ[ℝ] E →ₗ[ℝ] ℝ

structure Block (B : Form E) (i j k : E) (s t u h : ℝ) : Prop where
  sym : ∀ x y, B x y = B y x
  ii : B i i = 1
  jj : B j j = 1
  kk : B k k = h
  ij : B i j = s
  ik : B i k = t
  jk : B j k = u
  det : det3 s t u h < 0
  ker : ∀ v, B i v = 0 → B j v = 0 → B k v = 0 → B v v ≤ 0

def adjForm (s t u h p q r : ℝ) : ℝ :=
  (h-u^2)*p^2 + (h-t^2)*q^2 + (1-s^2)*r^2 +
  2*(t*u-s*h)*p*q + 2*(s*u-t)*p*r + 2*(s*t-u)*q*r

variable {B : Form E} {i j k : E} {s t u h : ℝ}

theorem Block.project (H : Block B i j k s t u h) (v : E) :
    adjForm s t u h (B i v) (B j v) (B k v) ≤ det3 s t u h * B v v := by
  let Δ := det3 s t u h
  let x := (h-u^2)*B i v + (t*u-s*h)*B j v + (s*u-t)*B k v
  let y := (t*u-s*h)*B i v + (h-t^2)*B j v + (s*t-u)*B k v
  let z := (s*u-t)*B i v + (s*t-u)*B j v + (1-s^2)*B k v
  let w := x • i + y • j + z • k
  let e := Δ • v - w
  have hi : B i e = 0 := by
    simp only [e, w, map_sub, map_add, map_smul, H.ii, H.ij, H.ik, smul_eq_mul]
    unfold x y z Δ det3
    ring
  have hj : B j e = 0 := by
    simp only [e, w, map_sub, map_add, map_smul, H.sym j i, H.ij, H.jj, H.jk, smul_eq_mul]
    unfold x y z Δ det3
    ring
  have hk : B k e = 0 := by
    simp only [e, w, map_sub, map_add, map_smul, H.sym k i, H.sym k j, H.ik, H.jk,
      H.kk, smul_eq_mul]
    unfold x y z Δ det3
    ring
  have hew : B e w = 0 := by
    rw [H.sym e w]
    simp only [w, map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply,
      smul_eq_mul, hi, hj, hk, mul_zero, add_zero]
  have he : B e e = Δ * (Δ * B v v - adjForm s t u h (B i v) (B j v) (B k v)) := by
    calc
      _ = B e (Δ • v - w) := rfl
      _ = Δ * B e v := by rw [map_sub, map_smul, hew, sub_zero, smul_eq_mul]
      _ = _ := by
        simp only [e, w, map_sub, map_add, map_smul, LinearMap.sub_apply,
          LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul]
        unfold x y z adjForm
        ring
  have hn := H.ker e hi hj hk
  rw [he] at hn
  by_contra! hbad
  exact hn.not_gt (mul_pos_of_neg_of_neg H.det (sub_neg.mpr hbad))

/-- The two displacements point to opposite sides of the link order.
Their signed combinations stay in one open cone. -/
def Linked (D : Form E) (a b c : E) : Prop :=
  ∃ x y : E, D a x = 0 ∧ D a y = 0 ∧ 0 ≤ D b x ∧ 0 ≤ D c x ∧ 0 ≤ D b y ∧ 0 ≤ D c y ∧
    ∀ r s : ℝ, 0 ≤ r → 0 ≤ s → 0 < r+s →
      0 < D (r • x - s • y) (r • x - s • y)

theorem Linked.toOpposed {a b c Δ : ℝ} (H : Linked B i j k) (hd : Δ < 0)
    (hp : ∀ v, B i v = 0 → binary a b c (B j v) (B k v) ≤ Δ * B v v) :
    Opposed a b c := by
  obtain ⟨x,y,ix,iy,jx,kx,jy,ky,hq⟩ := H
  refine ⟨B j x, B k x, B j y, B k y, jx,kx,jy,ky,?_⟩
  intro r l hr hl hs
  have H₁ := hp (r • x - l • y) (by simp [ix, iy])
  have H₂ := H₁.trans_lt (mul_neg_of_neg_of_pos hd (hq r l hr hl hs))
  simpa only [map_sub, map_smul, smul_eq_mul] using H₂

theorem Block.rowSigns (H : Block B i j k s t u h) (hi : Linked B i j k)
    (hj : Linked B j i k) (hk : 0 < h → Linked B k i j) :
    1+s < 0 ∧ t+u < 0 := by
  apply triple_rows H.det
  · apply hi.toOpposed H.det
    intro v hv
    simpa [adjForm, hv, binary, add_assoc, add_comm, add_left_comm] using H.project v
  · apply hj.toOpposed H.det
    intro v hv
    simpa [adjForm, hv, binary, add_assoc, add_comm, add_left_comm] using H.project v
  · intro hpos
    apply (hk hpos).toOpposed H.det
    intro v hv
    simpa [adjForm, hv, binary, add_assoc, add_comm, add_left_comm] using H.project v

/-- If d is the displacement from a peak to the stationary point, the
one-sided derivative in direction v is -2 B d v. -/
def Inward (D : Form E) (a b c d : E) : Prop :=
  ∀ v, 0 ≤ D a v → 0 ≤ D b v → 0 ≤ D c v →
    0 ≤ D d v ∧ (0 < D v v → 0 < D d v)

/-- A direct inward-direction proof that permits individual zero multipliers.
Subtract a positive-curvature k-axis lift from an inward multiple of -(i+j). -/
theorem ordinary_sign (H : Block B i j k s t u h) (hi : Linked B i j k)
    (hj : Linked B j i k) (hk : 0 < h → Linked B k i j)
    {d : E} (hd : Inward B i j k d) : B i d + B j d < 0 := by
  obtain ⟨h₁,h₂⟩ := H.rowSigns hi hj hk
  let z := (t-s*u) • i + (u-s*t) • j + (s^2-1) • k
  have iz : B i z = 0 := by
    simp only [z, map_add, map_smul, H.ii, H.ij, H.ik, smul_eq_mul]
    ring
  have jz : B j z = 0 := by
    simp only [z, map_add, map_smul, H.sym j i, H.ij, H.jj, H.jk, smul_eq_mul]
    ring
  have kz : B k z = -det3 s t u h := by
    simp only [z, map_add, map_smul, H.sym k i, H.sym k j, H.ik, H.jk, H.kk, smul_eq_mul]
    unfold det3
    ring
  have pk : 0 < B k z := kz.symm ▸ neg_pos.mpr H.det
  have hr : 0 < s^2-1 := by nlinarith [sq_nonneg (1+s)]
  have hz : 0 < B z z := by
    change 0 < B ((t-s*u) • i + (u-s*t) • j + (s^2-1) • k) z
    simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply,
      smul_eq_mul, iz, jz, mul_zero, add_zero, zero_add]
    exact mul_pos hr pk
  have pd := (hd z iz.ge jz.ge pk.le).2 hz
  let v := (B k z) • (-(i+j)) - (-(t+u)) • z
  have iv : 0 ≤ B i v := by
    simp only [v, map_sub, map_smul, map_neg, map_add, H.ii, H.ij, iz, smul_eq_mul]
    linarith only [mul_pos pk (neg_pos.mpr h₁)]
  have jv : 0 ≤ B j v := by
    simp only [v, map_sub, map_smul, map_neg, map_add, H.sym j i, H.ij, H.jj, jz, smul_eq_mul]
    linarith only [mul_pos pk (neg_pos.mpr h₁)]
  have kv : 0 ≤ B k v := by
    simp only [v, map_sub, map_smul, map_neg, map_add, H.sym k i, H.sym k j, H.ik,
      H.jk, smul_eq_mul]
    exact le_of_eq (by ring)
  have hn := (hd v iv jv kv).1
  simp only [v, map_sub, map_smul, map_neg, map_add, H.sym d i, H.sym d j, smul_eq_mul] at hn
  by_contra! bad
  linarith only [hn, mul_pos (neg_pos.mpr h₂) pd, mul_nonneg pk.le bad]

end Projection

section Bridges

variable {E : Type} [AddCommGroup E] [Module ℝ E]

/-- The weak first-order inequality and the strict test along
positive-curvature directions use only an arbitrarily short initial ray. -/
theorem ray_test {c q : ℝ}
    (h : ∀ᶠ t in 𝓝[>] (0 : ℝ), t^2*q - 2*t*c ≤ 0) :
    0 ≤ c ∧ (0 < q → 0 < c) := by
  have hb : ∀ᶠ t in 𝓝[>] (0 : ℝ), t*q ≤ 2*c := by
    filter_upwards [h, self_mem_nhdsWithin] with t ht hp
    apply le_of_mul_le_mul_left _ (show 0 < t from hp)
    linarith only [ht]
  have ht : Tendsto (fun t : ℝ => t*q) (𝓝[>] 0) (𝓝 (0*q)) :=
    tendsto_nhdsWithin_of_tendsto_nhds ((continuous_id.mul continuous_const).tendsto 0)
  constructor
  · linarith only [le_of_tendsto ht hb]
  intro hq
  obtain ⟨t, h₁, h₂⟩ := (hb.and (eventually_mem_nhdsWithin
    (a := (0 : ℝ)) (s := Ioi 0))).exists
  linarith only [h₁, mul_pos (show 0 < t from h₂) hq]

/-- The objective in coordinates centered at the stationary point is a
constant plus B. The maximum is at -d in these coordinates. -/
theorem inward_of_local {B : Form E} {i j k d : E} (sym : ∀ x y, B x y = B y x)
    (localMax : ∀ v, 0 ≤ B i v → 0 ≤ B j v → 0 ≤ B k v →
      ∀ᶠ t in 𝓝[>] (0 : ℝ), B (t • v - d) (t • v - d) ≤ B d d) :
    Inward B i j k d := by
  intro v hi hj hk
  apply ray_test
  filter_upwards [localMax v hi hj hk] with t ht
  simp only [map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply,
    smul_eq_mul, sym v d] at ht
  linarith only [ht]

theorem linked_of_order {F : Type} [NormedAddCommGroup F] [NormedSpace ℝ F]
    {B : Form E} {i j k : E}
    (τ : E →ₗ[ℝ] ℝ) (w : E →ₗ[ℝ] F)
    (shape : ∀ v, B i v = 0 → B v v = (τ v)^2 - ‖w v‖^2)
    (x y : E) (ix : B i x = 0) (iy : B i y = 0)
    (hx : x ∈ future τ w) (hy : -y ∈ future τ w)
    (jx : 0 ≤ B j x) (kx : 0 ≤ B k x) (jy : 0 ≤ B j y) (ky : 0 ≤ B k y) :
    Linked B i j k := by
  refine ⟨x, y, ix, iy, jx, kx, jy, ky, ?_⟩
  intro r s hr hs hp
  rw [shape _ (by simp [ix, iy])]
  apply future_pos
  rw [sub_eq_add_neg, ← smul_neg]
  rcases hr.eq_or_lt with rfl | hr
  · rw [zero_smul, zero_add]
    exact future_smul τ w hy (by linarith)
  rcases hs.eq_or_lt with rfl | hs
  · rw [zero_smul, add_zero]
    exact future_smul τ w hx hr
  exact future_add τ w (future_smul τ w hx hr) (future_smul τ w hy hs)

/-- The sign conclusion with the actual one-sided maximum hypotheses. -/
theorem sign_from_local {B : Form E} {i j k d : E} {s t u h : ℝ}
    (H : Block B i j k s t u h) (hi : Linked B i j k)
    (hj : Linked B j i k) (hk : 0 < h → Linked B k i j)
    (localMax : ∀ v, 0 ≤ B i v → 0 ≤ B j v → 0 ≤ B k v →
      ∀ᶠ t in 𝓝[>] (0 : ℝ), B (t • v - d) (t • v - d) ≤ B d d) :
    B i d + B j d < 0 :=
  ordinary_sign H hi hj hk (inward_of_local H.sym localMax)

/-- The two-coordinate case needs just one inward direction. -/
theorem sign_pair_from_local {B : Form E} {i j d : E} (sym : ∀ x y, B x y = B y x)
    (ii : B i i = 1) (jj : B j j = 1) (pos : 0 < B (i+j) (i+j))
    (localMax : ∀ v, 0 ≤ B i v → 0 ≤ B j v →
      ∀ᶠ t in 𝓝[>] (0 : ℝ), B (t • v - d) (t • v - d) ≤ B d d) :
    0 < B i d + B j d := by
  have hi : 0 ≤ B i (i+j) ∧ 0 ≤ B j (i+j) := by
    simp only [map_add, LinearMap.add_apply, ii, jj, sym j i] at pos ⊢
    constructor <;> linarith
  have hd : Inward B i j j d := inward_of_local sym (fun v h₁ h₂ _ => localMax v h₁ h₂)
  have hh := (hd _ hi.1 hi.2 hi.2).2 pos
  rwa [map_add, sym d i, sym d j] at hh

end Bridges

/-! The integer truncations used to cap the number of triples. -/
theorem count_caps {X Y t A P a r c m u R : ℕ}
    (exc : t ≤ X+Y+a+2*r) (inc : 3*t ≤ A+c*(m-1)+3*a+4*r)
    (pos : Y ≤ P) (pairs : 3*X+Y ≤ u*(u-1))
    (iso : 2*(X+Y) ≤ A+c*(c-1)) (core : 3*X ≤ R) :
    t ≤ min ((A+c*(m-1)+3*a+4*r)/3)
      (min (min ((A+c*(c-1))/2) (u*(u-1)))
        (min ((u*(u-1)+2*P)/3) (P+R/3)) + a+2*r) := by
  omega

section Endpoints

/-- No genuine two-sided separation can occur at a singleton. -/
theorem singleton_endpoint {ι : Type} [Subsingleton ι] {S : Set ι}
    (hl : S.Nonempty) (hr : Sᶜ.Nonempty) : False := by
  obtain ⟨a, ha⟩ := hl
  obtain ⟨b, hb⟩ := hr
  exact hb ((Subsingleton.elim a b) ▸ ha : b ∈ S)

/-- Name the coordinates of a missing pair with Bool. Earlier members have a
positive incoming coordinate, and later members have a positive outgoing one. -/
theorem pair_exchange {L R : Set (Bool → ℝ)} {S : Set Bool}
    (hl : S.Nonempty) (hr : Sᶜ.Nonempty)
    (left : ∀ p ∈ L, ∃ i ∈ S, 0 < p i)
    (right : ∀ p ∈ R, ∃ i ∈ Sᶜ, 0 < p i) :
    ∃ a b : Bool, a ≠ b ∧ (∀ p ∈ L, 0 < p a) ∧ (∀ p ∈ R, 0 < p b) := by
  obtain ⟨a, ha⟩ := hl
  obtain ⟨b, hb⟩ := hr
  have hne : a ≠ b := fun h => hb (h ▸ ha)
  refine ⟨a,b,hne,?_,?_⟩
  · intro p hp
    obtain ⟨i, hi, hi'⟩ := left p hp
    have hne' : i ≠ b := fun h => hb (h ▸ hi)
    have he : i = a := by cases a <;> cases b <;> cases i <;> simp_all
    exact he ▸ hi'
  · intro p hp
    obtain ⟨i, hi, hi'⟩ := right p hp
    have hne' : a ≠ i := fun h => hi (h ▸ ha)
    have he : i = b := by cases a <;> cases b <;> cases i <;> simp_all
    exact he ▸ hi'

/-- Test the ray hypotheses on a concrete dual block with diagonal entries
one and all off-diagonal entries -2. -/
theorem example_rays : Opposed (-3) 6 (-3) := by
  refine ⟨1,0,0,1,by norm_num,le_rfl,le_rfl,by norm_num,?_⟩
  intro r s hr hs hp
  unfold binary
  nlinarith [mul_nonneg hr hs, mul_pos hp hp]

theorem example_rows : 1+(-2:ℝ) < 0 ∧ (-2:ℝ)+(-2) < 0 := by
  apply triple_rows (h := 1)
  · norm_num [det3]
  · convert example_rays using 1 <;> norm_num
  · convert example_rays using 1 <;> norm_num
  · intro _
    convert example_rays using 1 <;> norm_num

end Endpoints

end ESSGeometry
```

### Audit.lean

```lean
import ESSGeometry
#print axioms ESSGeometry.Peak.drop
#print axioms ESSGeometry.segment_feasible
#print axioms ESSGeometry.positive_chord
#print axioms ESSGeometry.face_feasible
#print axioms ESSGeometry.negative_face
#print axioms ESSGeometry.missing_antichain
#print axioms ESSGeometry.orient
#print axioms ESSGeometry.future_add
#print axioms ESSGeometry.future_smul
#print axioms ESSGeometry.future_convex
#print axioms ESSGeometry.future_pos
#print axioms ESSGeometry.hull_disjoint
#print axioms ESSGeometry.linear_average
#print axioms ESSGeometry.partition_hulls
#print axioms ESSGeometry.ordered_partition
#print axioms ESSGeometry.Opposed.swap
#print axioms ESSGeometry.Opposed.first
#print axioms ESSGeometry.Opposed.offdiag
#print axioms ESSGeometry.pair_sign
#print axioms ESSGeometry.triple_rows
#print axioms ESSGeometry.triple_sign
#print axioms ESSGeometry.Block.project
#print axioms ESSGeometry.Linked.toOpposed
#print axioms ESSGeometry.Block.rowSigns
#print axioms ESSGeometry.ordinary_sign
#print axioms ESSGeometry.ray_test
#print axioms ESSGeometry.inward_of_local
#print axioms ESSGeometry.linked_of_order
#print axioms ESSGeometry.sign_from_local
#print axioms ESSGeometry.sign_pair_from_local
#print axioms ESSGeometry.count_caps
#print axioms ESSGeometry.singleton_endpoint
#print axioms ESSGeometry.pair_exchange
#print axioms ESSGeometry.example_rays
#print axioms ESSGeometry.example_rows
```

### upper.py

```python
"""Upper bounds on the number of strict simplex maxima of a symmetric quadratic.

No example matrix or claimed result is an input. See proof.md for the invariants.
"""
from functools import cache
from itertools import accumulate, zip_longest
from math import comb, factorial, gcd
import json
import sys


@cache
def prefixes(a, d, live, left):
    """Increments of the number of distinct neighbors of ranked negative vertices.

    a,d count untouched vertices of degree one,two. live counts previously
    touched nonnegative vertices with one free edge. Each step fixes one
    further negative, attaching it only to nonnegative vertices.
    """
    if left == 0:
        if (a + live) % 2 or (d and a + d + live < 3):
            return frozenset()
        return frozenset({()})
    ans = set()
    for g in (1, 2):
        one, two = a - int(g == 1), d - int(g == 2)
        if min(one, two) < 0:
            continue
        for old in range(min(g, live) + 1):
            fresh = g - old
            for leaves in range(max(0, fresh-two), min(one, fresh)+1):
                inner = fresh-leaves
                for suffix in prefixes(one-leaves, two-inner, live-old+inner, left-1):
                    ans.add((fresh,) + suffix)
    return frozenset(ans)


@cache
def triple_cap(m, a, d, r, exact=True):
    """Index two only. r isolates have positive dual square."""
    c = m-a-d
    most = 0
    for h in range(a+d+1):
        P = a+d-h
        if exact:
            ranks = (tuple(accumulate(x)) for x in prefixes(a, d, 0, h))
        else:
            # Comparison run using only degree inequalities for each prefix.
            if min(2*P, P+d) < d+a//2:
                continue
            z = tuple(max(1+int(i > a), (i+max(0, i-a)+1)//2) for i in range(1, h+1))
            ranks = [z] if not z or z[-1] <= P else []
        for z in ranks:
            neg = sum(max(0, m-2-i) for i in z)
            pos = sum(max(0, c-1+sum(i < j for i in z)) for j in range(1, P+1))
            D = neg+pos
            u = c+h
            # All triples including the at most a+2r exceptions.
            incidence = (D + c*(m-1) + 3*a + 4*r)//3
            # Ordinary triples, by nonisolates and by pairs in the core.
            ordinary = min((D+c*(c-1))//2, u*(u-1), (u*(u-1)+2*pos)//3,
                           pos+(h*max(0, u-2)+c*(u-1)-r*int(u >= 2))//3)
            most = max(most, min(incidence, ordinary+a+2*r))
    return most


def convolve(x, y):
    # Position j stores the greatest weight for a total budget j.
    # Every position in either input is available as an upper estimate.
    out = [-1]*(len(x)+len(y)-1)
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            if u+v > out[i+j]:
                out[i+j] = u+v
    return tuple(out)


def run(n, mode="full", cutoff=10, trace=None):
    """Produce root estimates split by the number of singleton missing sets."""
    if not 3 <= n <= 24 or mode not in ("full", "degree", "unsigned"):
        raise ValueError("expected 3 <= n <= 24 and full, degree or unsigned")
    if not 0 <= cutoff <= 12:
        raise ValueError("cutoff outside 0..12")
    unit = factorial(n)
    W = [[unit//factorial(p+s)*factorial(s) for s in range(n-p+1)] for p in range(n)]

    @cache
    def table(p, m, b, f):
        # b = -1 unrestricted. Otherwise ordered with b external singleton witnesses.
        if m < 2 or p+2 >= n:
            return (0,)
        if f and m > cutoff:
            return table(p, m, b, 0)
        ceiling = min(m-int(b > 0), comb(m, 2)-f)
        if ceiling < 0:
            return (0,)   # impossible input, harmless relaxation for a parent
        row = tuple(e*W[p][2]+large(p, m, b, f, e) for e in range(ceiling+1))
        if f:
            row = tuple(map(min, row, table(p, m, b, f-1)))
        if trace is not None:
            trace[p, m, b, f] = row
        return row

    def large(p, m, b, f, e):
        w = W[p]
        moves = max(0, e+b-2) if b >= 0 else 0
        k = m-moves
        L = min(n-p-1, m-(max(e, f)+1)//2, k)
        if L < 3:
            return 0
        mult = gcd(*w[3:L+1])
        tail = gcd(*w[4:L+1])
        signed = b == -1 and e > 0 and m <= cutoff and mode != "unsigned"

        # Types 0,1,2 have that degree in G. Type 3 is an ordered isolate.
        by_degree, by_pairs = {}, {}
        for typ in list(range(min(e, 2)+1)) + ([3] if signed else []):
            g = typ if typ < 3 else 0
            child = g if g or b >= 0 or typ == 3 else -1
            rows = []
            for j in range(min(f, 2, m-1-g)+1):
                keep = max(0, max(e, f)-2*(g+j))
                rows.append(table(p+1, m-1-g-j, child, keep))
            by_degree[typ] = tuple(map(max, rows))
            by_pairs[typ] = tuple(map(max, zip_longest(*rows, fillvalue=-1)))

        # For index at most one an ordered estimate suffices.
        best = table(p, m, 0, f)[e]-e*w[2] if signed else 0
        capacity = m*(m-1)-2*(e+f)
        for d in range(max(0, 2*e-m), e+1):
            a = 2*(e-d)
            c = m-a-d
            if d and (a+d < 3 or (b > 0 and a == 0)):
                continue
            # Group identical link types to share convolution work.
            types = [2]*d + [1]*a
            if not f:
                deg_bound = sum(by_degree[t][0] for t in types+[0]*c)
            else:
                degrees = (0,)
                for t in types+[0]*c:
                    degrees = convolve(degrees, by_degree[t])
                if 2*f >= len(degrees):
                    continue
                deg_bound = degrees[2*f]
            if deg_bound <= best:
                continue
            if m > cutoff:
                best = deg_bound
                continue
            fixed = (0,)
            for t in types:
                fixed = convolve(fixed, by_pairs[t])
            for r in range((c if signed else 0)+1):
                links = fixed
                for typ in [0]*(c-r) + [3]*r:
                    links = convolve(links, by_pairs[typ])
                last = min(capacity//3, (len(links)-1)//3)
                if b >= 0:
                    last = min(last, 2*k-4)
                if signed:
                    last = min(last, triple_cap(m, a, d, r, mode == "full"))
                for t in range(last+1):
                    if capacity-3*t == 1:
                        continue
                    # Joint upper estimates on the weight of members of size >= 3.
                    budget = min(deg_bound, links[3*t])
                    extra = budget-t*w[3]
                    if extra >= 0:
                        extra = extra//tail*tail if tail else 0
                        best = max(best, t*w[3]+extra)
        if b >= 0:
            first = max(comb(k, s)*w[s] for s in range(3, L+1))
            new = max(comb(k-1, s-1)*w[s] for s in range(3, L+1))
            best = min(best, first+moves*new)
        return best//mult*mult

    roots = [table(0, n-j, j or -1, 0) for j in range(3)]
    split = [j+max(row)//unit for j, row in enumerate(roots)]
    result = dict(n=n, upper=max([1]+split), by_singletons=split,
                  by_pairs_no_singleton=[z//unit for z in roots[0]])
    table.cache_clear()
    return result


if __name__ == "__main__":
    for n in map(int, sys.argv[1:] or ["14"]):
        print(json.dumps(run(n)), flush=True)
```

### replay.py

```python
"""Second implementation. Rebuild the degree data from graphs and verify a saved
table in dependency order. This file deliberately does not import upper.py.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, gcd
from pathlib import Path
import json
import sys


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def graphs(size, least=(2, False), parts=()):
    # Each connected graph of degrees 1 and 2 is a path or a cycle.
    if size == 0:
        adj = [set() for _ in range(sum(x[0] for x in parts))]
        start = 0
        for length, cycle in parts:
            for i in range(length-1+int(cycle)):
                u, v = start+i, start+(i+1) % length
                adj[u].add(v)
                adj[v].add(u)
            start += length
        yield adj
    for k in range(2, size+1):
        for ring in [False, True]:
            if (k, ring) >= least and (not ring or k > 2):
                yield from graphs(size-k, (k, ring), parts+((k, ring),))


@cache
def graph_data(limit=10):
    data = defaultdict(set)
    instances = 0
    sequences = 0
    for v in range(2, limit+1):
        for adj in graphs(v):
            instances += 1
            a = sum(len(x) == 1 for x in adj)
            def visit(pool, touched, sizes):
                nonlocal sequences
                sequences += 1
                data[a, v-a].add(sizes)
                for i in pool:
                    larger = touched | adj[i]
                    visit(pool - adj[i] - {i}, larger, sizes+(len(larger),))
            visit(set(range(v)), set(), ())
    return data, instances, sequences


@cache
def cap(m, a, d, r):
    # Try ordinary and exceptional counts directly for each realizable rank pattern.
    c = m-a-d
    best = 0
    for counts in graph_data()[0][a, d]:
        h = len(counts)
        u = c+h
        pairs = 2*comb(u, 2)
        A = sum(max(0, m-2-q) for q in counts)
        B = sum(max(0, c-1+sum(q < i for q in counts)) for i in range(1, a+d-h+1))
        inside = (h+r)*max(0, u-2)+(c-r)*max(0, u-1)
        # Divide the ordinary triples into all-core and one nonnegative vertex.
        for y in range(min(pairs, B)+1):
            x = min((pairs-y)//3, inside//3)
            ordinary = min(x+y, (A+B+2*comb(c, 2))//2)
            best = max(best, min(ordinary+a+2*r, (A+B+c*(m-1)+3*a+4*r)//3))
    return best


@cache
def sums(rows):
    # Group identical rows and use a dictionary indexed by total budget.
    if not rows:
        return {0: 0}
    out = {}
    for k, w in sums(rows[:-1]).items():
        for i, x in enumerate(rows[-1]):
            new = k+i
            out[new] = max(out.get(new, -1), w+x)
    return out


def degree_limit(rows, counts, f):
    # Enumerate the degree histograms for each group of vertices.
    dp = {0: 0}
    for g, count in enumerate(counts):
        if not count:
            continue
        layer = [max(line) for line in rows[g]]
        choices = {}
        for degrees in combinations_with_replacement(range(len(layer)), count):
            k = sum(degrees)
            choices[k] = max(choices.get(k, -1), sum(layer[j] for j in degrees))
        tmp = {}
        for i, u in dp.items():
            for j, v in choices.items():
                if i+j <= 2*f:
                    tmp[i+j] = max(tmp.get(i+j, -1), u+v)
        dp = tmp
    return dp.get(2*f, -1)


def replay(n, trace):
    base = factorial(n)
    checked = {}

    def get(p, m, b, f):
        if m < 2 or n-p < 3:
            return (0,)
        if m > 10:
            f = 0
        if comb(m, 2) < f:
            return (0,)
        return checked[p, m, b, f]

    def check_one(p, m, b, f, e):
        weight = [base//comb(p+i, i)//factorial(p) for i in range(n-p)]
        pair = e*weight[2]
        ordered = b != -1
        special = not ordered and e and m <= 10
        k = min(m, m+2-b-e) if ordered else m
        sizes = [s for s in range(3, min(n-p, k+1)) if 2*(m-s) >= max(e, f)]
        if not sizes:
            return pair
        unit = gcd(*(weight[i] for i in sizes))
        tail = gcd(*(weight[i] for i in sizes if i > 3))
        top = get(p, m, 0, f)[e]-pair if special else 0
        lines = {}
        options = {}
        for kind, g in [(0, 0), (1, 1), (2, 2), (3, 0)]:
            if g > e or (kind == 3 and not special):
                continue
            child = g if ordered or kind else -1
            lines[kind] = []
            for j in range(min(2, f)+1):
                if g+j >= m:
                    continue
                lost = 2*(g+j)
                lines[kind].append(get(p+1, m-g-j-1, child, max(0, e-lost, f-lost)))
            x = lines[kind]
            options[kind] = tuple(max(line[i] for line in x if len(line) > i)
                                  for i in range(max(map(len, x))))

        # Enumerate the possible degrees by number of leaves, independently of upper.py.
        for a in range(0, m+1, 2):
            d = e-a//2
            c = m-a-d
            if min(d, c) < 0 or (d and a+d <= 2) or (b > 0 and e and not a):
                continue
            budget = degree_limit(lines, (c, a, d), f)
            if budget <= top:
                continue
            if m > 10:
                top = budget
                continue
            for r in range(c+1 if special else 1):
                block = [2]*d + [1]*a + [3]*r + [0]*(c-r)
                choices = sums(tuple(options[i] for i in block))
                for total, limit in choices.items():
                    if total % 3:
                        continue
                    t = total//3
                    missing = 2*(comb(m, 2)-e-f)-total
                    if missing < 0 or missing == 1 or (ordered and t > 2*k-4):
                        continue
                    if special and t > cap(m, a, d, r):
                        continue
                    z = t*weight[3]
                    remainder = min(budget, limit)-z
                    if remainder >= 0:
                        if tail:
                            z += remainder-remainder%tail
                        top = max(top, z)
        if ordered:
            bag = max(weight[s]*comb(k,s) for s in sizes)
            step = max(weight[s]*comb(k-1,s-1) for s in sizes)
            top = min(top, bag+(m-k)*step)
        return pair+top-top%unit

    order = sorted(trace, key=lambda z: (-z[0], z[1], z[3], z[2] == -1))
    for key in order:
        p, m, b, f = key
        require(0 <= p <= n-3 and 2 <= m <= n-p and -1 <= b <= 2 and
                0 <= f <= comb(m, 2) and (m <= 10 or not f), key)
        values = []
        for e in range(min(m-int(b >= 1), comb(m, 2)-f)+1):
            y = check_one(p, m, b, f, e)
            if f:
                y = min(y, get(p, m, b, f-1)[e])
            values.append(y)
        require(tuple(trace[key]) == tuple(values), (key, trace[key], values))
        checked[key] = tuple(values)
    result = [b+max(get(0, n-b, b or -1, 0))//base for b in range(3)]
    sums.cache_clear()
    return dict(n=n, upper=max(result+[1]), by_singletons=result,
                rows=len(checked), entries=sum(map(len, checked.values())))


def load(path):
    obj = json.loads(path.read_text(encoding="utf-8"))
    rows = {tuple(x[:4]): tuple(x[4:]) for x in obj["rows"]}
    require(len(rows) == len(obj["rows"]), "duplicate key")
    return obj["n"], rows


if __name__ == "__main__":
    if len(sys.argv) == 1:
        raise SystemExit("Pass table filenames or use verify.py to generate the tables in memory.")
    for arg in sys.argv[1:]:
        print(json.dumps(replay(*load(Path(arg)))), flush=True)
```

### verify.py

```python
"""Produce and replay the two tables using Python 3.12 and its standard library."""
import sys
from pathlib import Path
from itertools import accumulate
import json
sys.path.insert(0, str(Path(__file__).resolve().parent))
import upper
import replay

def check():
    graphs, shapes, sequences = replay.graph_data()
    cases = 0
    for v in range(2, 11):
        for a in range(0, v+1, 2):
            d = v-a
            proposed = {tuple(accumulate(inc)) for h in range(v+1)
                        for inc in upper.prefixes(a, d, 0, h)}
            replay.require(proposed == graphs.get((a,d), set()), ("ranks", a, d))
            if proposed:
                for m in range(v, 11):
                    for r in range(m-v+1):
                        replay.require(upper.triple_cap(m,a,d,r) == replay.cap(m,a,d,r),
                                       ("cap",m,a,d,r))
                        cases += 1
    print(json.dumps(dict(shapes=shapes, sequences=sequences, cap_checks=cases)))
    for n in (13,14):
        table = {}
        primary = upper.run(n, trace=table)
        checked = replay.replay(n, table)
        for key in ("n", "upper", "by_singletons"):
            replay.require(checked[key] == primary[key], (n,key))
        print(json.dumps(checked), flush=True)
        if n == 14:
            damaged = dict(table)
            key = max(table, key=lambda row: row[0])
            damaged[key] = (table[key][0]+1,) + table[key][1:]
            try:
                replay.replay(n, damaged)
            except ValueError:
                print("Changed entry rejected")
            else:
                raise ArithmeticError("Changed entry passed")

if __name__ == "__main__":
    check()
```
