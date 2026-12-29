# Finite bounds for strict simplex maxima by matching incidences in links

**Mathematical note for human review · @retiredrats**

For a real symmetric matrix $A$ let $U(A)$ count strict local maxima of $x^\top A x$ on the probability simplex. Write $U_N$ for the maximum over rational symmetric matrices of order $N$, as in [max-number-of-ess](https://lefttosolve.com/biology/p/max-number-of-ess).

**Result.** The last column gives upper bounds on $U_N$. They hold even for real entries and allow equality of inactive payoffs. The three singleton columns give the three cases according to the number of singleton missing sets, including those singletons in the count.

| Order | Earlier comparison | 0 singletons | 1 singleton | 2 singletons | Upper bound |
|---:|---:|---:|---:|---:|---:|
| 10 | [116 in #919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919) | 112 | 57 | 32 | **112** |
| 11 | [217 in #914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914) | 202 | 98 | 58 | **202** |
| 12 | [418 in #911](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/911) | 374 | 178 | 99 | **374** |
| 13 | [683 in #1498](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1498) | 672 | 318 | 179 | **672** |
| 14 | [1,264 in #1498](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1498) | 1,247 | 582 | 319 | **1,247** |
| 15 | [2,822 in #896](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896) | 2,295 | 1,065 | 583 | **2,295** |
| 16 | [5,356 in #893](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893) | 4,270 | 1,948 | 1,066 | **4,270** |
| 17 | [10,460 in #891](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891) | 7,992 | 3,593 | 1,949 | **7,992** |
| 18 | [20,046 in #879](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) | 15,062 | 6,851 | 3,594 | **15,062** |
| 19 | [37,022 in #903](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903) | 28,791 | 12,835 | 6,852 | **28,791** |
| 20 | [68,741 in #905](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905) | 54,308 | 24,122 | 12,836 | **54,308** |
| 21 | [135,694 in #881](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) | 103,476 | 45,086 | 24,123 | **103,476** |
| 22 | [255,223 in #888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) | 198,778 | 85,172 | 45,087 | **198,778** |
| 23 | [494,028 in #889](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889) | 382,008 | 160,119 | 85,173 | **382,008** |
| 24 | [940,135 in #883](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) | 731,672 | 312,857 | 160,120 | **731,672** |

These are finite upper bounds. The original challenge asks for an explicit matrix giving a lower bound on the growth constant or improving a fixed-order lower record. This note makes no such claim. It leaves both the exact maxima and the growth constant open. The comparison column refers to specific earlier calculations, without asserting priority over all other work.

I build on the weighted links, exchanges and signs of mrcoven94 ([#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), [#1104](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1104)) and the ranked neighborhood counts of Moishepinto ([#1498](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1498), [version used](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/609026f668f8212f97d30258d2a38a3442e3dfa3/notes/max-number-of-ess/Moishepinto-2.md)). I give the geometric argument below to specify the hypotheses of the calculation.

The main change is to make different vertex links agree on more counts. In particular, consider the graph of pairs covered **exactly once** by the triples. It has even degrees, and its edge count is a sum of half-leaf counts from the vertex links. It cannot have one or two edges. At the same time the total number of triples inside those links must be divisible by four. Both tests can be kept in just 20 classes, even though the actual counts are much larger. I also impose the forbidden degree budget together with the pair incidence budget, retain more forbidden edges when few vertices have degree two, and round to attainable integer sums.

## 1. Geometry of missing sets

For the equivalence with ESSs, a unit feasible direction $v$ has zero coordinate sum and nonnegative coordinates where $x$ vanishes. The ESS test for symmetric $A$ says $v^\top Ax\le0$ and $v^\top Av<0$ in case of equality. This follows by writing a mutant as $x+t v$ in the two payoff comparisons. The conditions are necessary for a strict maximum by expanding the quadratic along the ray. They suffice uniformly because the direction set is compact. Near the set of zero first derivatives the quadratic coefficient is strictly negative, and on the remaining compact part the first derivative is bounded away from zero on the negative side. This also handles an empty equality set.

Write $V=\{v:\sum v_i=0\}$, $D(v,w)=v^\top Aw$ and $Q(v)=D(v,v)$ on the current tangent space. For a strict maximum $x$ let $M(x)=\{i:x_i=0\}$. Its face tangent $K=\{v\in V:v_i=0\ (i\in M(x))\}$ is negative definite for $Q$, by taking steps in both directions. For any different maxima $x,y$, the restriction to the joining segment has both endpoints strict local maxima, hence $Q(x-y)>0$. It follows that distinct missing sets are incomparable and distinct points cannot have the same missing set. An empty missing set permits just one maximum.

A link at a set $P$ retains maxima with $P\subseteq M(x)$ and deletes those coordinates. Each remains a strict maximum on the smaller simplex. We can take subfamilies and limit the remaining missing sets to an available ground set. Other undeleted coordinates then stay positive, so the number of available vertices can be smaller than the simplex order.

Call an order of the points admissible if every nontrivial nonnegative combination of forward displacements has strictly positive $Q$. This property survives restriction to subfamilies and links. If the positive index is at most one, such an order exists. In the case of multiple points, write the form as $t^2-\|z\|^2$ with possible null coordinates and sort by the affine $t$ coordinate. Each forward difference satisfies $t>\|z\|$, and so does every such combination. A singleton missing set ensures this index condition by the codimension of its face tangent.

At an interior point $y$ of this order, project $x-y$ for each $x\ne y$ onto $S=M(y)$ and divide by the sum of those coordinates, positive by incomparability. The convex hulls for earlier and later points are disjoint. Otherwise subtract the earlier combination of full normalized displacements from the later one. The result has positive $Q$ and lies in the face tangent at $y$, a contradiction. Strict affine separation of the two compact hulls, with the constant absorbed using coordinate sum one, gives a partition $S=I\sqcup O$ into two nonempty parts. No earlier missing set contains $I$ and no later one contains $O$. Indeed the earlier projected vectors have strictly positive dot product with the separator and thus use a positive coefficient coordinate, and the later ones use a negative coefficient coordinate. Assign zero coefficients arbitrarily.

Singletons can only be endpoints, so at most two occur in any family. In the graph $G$ of pair members each vertex has degree at most two by its link. If a singleton occurs, put it first by reversing the order if necessary. The first pair of a cycle would be interior, forcing one of its vertices to disappear afterwards despite a later incident edge. Thus $G$ is then a forest. A link at two vertices shows that any pair occurs in at most two triples.

## 2. Ordered families and available sizes

At depth $p$ of linking, count residual members of size at least two on $m$ available vertices. The original order of the matrix is $N$, with $m\le N-p$. Let $b=-1$ impose no order, and let $b=0,1,2$ require an admissible order including $b$ additional singleton witnesses outside the available set. They are not counted in the row weight. Keep a further graph $F$ of $f$ forbidden pairs, with maximum degree two. No counted set contains an edge of $F$.

Write $e=|E(G)|$, and let $a,d,c$ count vertices of degrees one, two and zero in $G$, so $a=2(e-d)$ and $c=m-a-d$. We have $e+f\le\binom m2$ and $e\le m-[b>0]$. If $d>0$ then $a+d\ge3$. When $b>0$ a nonempty forest has leaves.

In an ordered row at least $h=\max(0,e+b-2)$ pairs are interior. Select that many. Each is an exchange, with $I$ the incoming vertex and $O$ the outgoing vertex in Section 1. No vertex enters twice or leaves twice. A vertex that does both must enter before it leaves. Start with the $k=m-h$ vertices that never enter and perform the exchanges in order, using the outgoing slot for the incoming vertex. Every member of size at least three is contained in the currently live set. In an unrestricted row use $h=0,k=m$.

For a large member, meaning size at least three, its complement in the ground set covers both graphs. Every vertex covers at most two edges of either one. Moreover a cover of $G$ with $v$ vertices covers at most $v+d$ edges. Thus the largest possible size is at most

$$L=\min\{N-p-1,\ k,\ m-\lceil\max(e,f)/2\rceil,\ m-e+d\}.$$

For ordered rows two further bounds apply, with $W_p(s)$ denoting the positive weight of a member of size $s$. For $L\ge3$ the large weight is at most

$$\max_{3\le s\le L}\binom ks W_p(s)
+h\max_{3\le s\le L}\binom{k-1}{s-1}W_p(s).$$

Assign each member to the first live set containing it. At any change newly covered members contain the incoming vertex, which we may delete for that batch. The bound follows by averaging over maximal chains on $k$ and $k-1$ elements. An antichain meets each chain at most once.

The triple count $t$ in an ordered row satisfies $t\le2k-4$ for $k\ge3$. For at least two triples, the first uses three first appearances of slots among triples and the last uses three last appearances. Every intermediate triple has a singleton side in the separation partition. This gives a first or last appearance of its slot. Indeed an earlier exchange introducing the first-occurrence vertex would already contain it, and similarly for a later exchange removing a last-occurrence vertex. The count is therefore $6+(t-2)\le2k$. The smaller cases are immediate.

## 3. Triple signs in the index-two case

Suppose $e>0$ in an unrestricted row. A pair member forces positive index at most two. Index at most one is covered by the ordered alternative $b=0$. For index two the form is nondegenerate because the negative definite tangent at a pair has codimension two. There is a unique stationary point $o$ on the affine hull, possibly outside the simplex.

Represent the coordinate differentials by normals $n_i$ with $D(n_i,v)=v_i$. When $D(n_i,n_i)>0$, scale the normal and its affine coordinate by the same positive factor making the square one. Use these coordinates in this section, including $q_i=o_i$. For any missing set $S$ the corresponding differentials are independent since $S$ is proper. The normals span $K^\perp$. The Gram matrix $B_{SS}=(D(n_i,n_j))_{i,j\in S}$ consequently has inertia $(2,|S|-2)$.

At $x$ set $d_0=o-x$. Every $v\in V$ nonnegative on the missing coordinates is feasible for a small positive step. Thus $D(d_0,v)\ge0$, strictly when $Q(v)>0$, by expanding the objective around $o$. At a pair $ij$ the Gram block is positive definite with unit diagonal. The sum $n_i+n_j$ is inward and positive for $Q$, giving $q_i+q_j>0$. Hence each nonisolate of $G$ has positive dual square. Each coordinate of positive dual square has an ordered link since restriction to its kernel removes one positive direction.

Fix these link orders. A triple is exceptional if it is an endpoint in any such link, otherwise ordinary. Let $r$ of the $c$ isolates have positive dual square. There are at most $a+2r$ exceptions, since singleton witnesses already occupy endpoints. Assign each exception to one witnessing link.

For an ordinary triple $ijk$ with $i,j$ nonisolates, the sign lemma of [#1104](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1104) gives $q_i+q_j<0$. Here is a derivation, allowing inactive ties. Write its Gram block as

$$M=\begin{pmatrix}1&s&t\\s&1&u\\t&u&v\end{pmatrix},
\qquad \Delta=\det M<0,\qquad J=\operatorname{adj}(M).$$

For a displacement $w$ with missing coordinates $z$, its projection to $K^\perp$ has coefficient vector $M^{-1}z$ in the normal basis. Removing the negative definite part and multiplying by $\Delta$ gives $z^\top Jz\le\Delta Q(w)$.

At the link of $i$, choose a later and an earlier displacement from the triple point. On $j,k$ they give nonnegative rays $X,Y$. Every $\lambda X-\mu Y$ with $\lambda,\mu\ge0$ not both zero is strictly negative for the corresponding subform of $J$. Indeed the full displacement is positive for $Q$ by the order. Write the subform as $A_0 x^2+2B_0xy+C_0y^2$. Eliminating one coordinate by a nonnegative difference gives $A_0,C_0<0$. If both rays vanish on the coordinate to eliminate, one ray alone suffices. Its determinant is $\Delta<0$ by the complementary minor identity. If $B_0\le0$, the functional $A_0x+B_0y$ has the same weak sign on both rays, so a nontrivial such difference lies in its kernel. There the form is nonnegative by completing the square, a contradiction. Thus $B_0>0$.

Using the links at $i,j$ gives $1-s^2<0$, $I=su-t>0$ and $J_0=st-u>0$. If $v>0$, the link at $k$ gives $T=tu-sv>0$ by the same argument with subdeterminant $v\Delta$. Suppose $s\ge0$. Then $s>1$ and $t,u>0$ from $(s^2-1)t=sJ_0+I$ and $(s^2-1)u=sI+J_0$. So $T>0$ also when $v\le0$. This contradicts $s\Delta=(s^2-1)T+I J_0$. Therefore $s<-1$ and $(s-1)(t+u)=I+J_0>0$ implies $t+u<0$.

Now $Z=-I n_i-J_0 n_j+(s^2-1)n_k$ has missing coordinates $(0,0,-\Delta)$, so $Q(Z)=(s^2-1)(-\Delta)>0$. The vector $(-\Delta)(-n_i-n_j)+(t+u)Z$ has its first two missing coordinates positive and the last zero. Pairing it with $d_0$ gives a nonnegative value, while $D(d_0,Z)>0$. Consequently $D(d_0,n_i+n_j)=q_i+q_j<0$, as required.

## 4. Bounding the number of triples

Here $t$ again denotes the triple count. In the index-two case order the $H$ negative $q$ values on nonisolates by decreasing magnitude and the remaining $P=a+d-H$ values by decreasing value. Break ties arbitrarily. Negative vertices are independent in $G$. Let $z_\ell$ count the distinct neighbors of the first $\ell$ negative vertices. At least that many nonnegative values exceed the magnitude of the $\ell$-th negative. Thus the first $z_\ell$ nonnegatives cannot occur in an ordinary triple with that negative.

The ordinary triples through any nonisolate form a forest in its link. The sum of their incidences at negative and nonnegative nonisolates, respectively, is bounded by

$$A_-=\sum_{\ell=1}^H (m-2-z_\ell)_+,\qquad
A_+=\sum_{j=1}^P (c-1+\#\{\ell:z_\ell<j\})_+,$$

where $(x)_+=\max(0,x)$. Indeed each negative has at most $m-1-z_\ell$ possible partners. Each nonnegative can use only isolates and the indicated negatives.

Put $D_*=A_-+A_+$ and $u=H+c$. An exception assigned to a leaf has at most three nonisolate incidences, and one assigned to an isolate has at most two. All triples together use at most $c(m-1)$ isolate incidences by the degree bound on pair graphs in their links. Thus

$$3t\le D_*+c(m-1)+3a+4r.$$

Among ordinary triples, let $X$ count those entirely on the $u$ negatives and isolates, and $Y$ the others. Each of the latter uses exactly one nonnegative nonisolate. We use

$$
\begin{aligned}
Y&\le A_+,& 3X+Y&\le u(u-1),\\
2(X+Y)&\le D_*+c(c-1),&
3X&\le (H+r)(u-2)_++(c-r)(u-1)_+,\\
t&\le X+Y+a+2r .
\end{aligned}
$$

The first line counts nonnegative incidences and pairs among the $u$ vertices. The next line counts at least two units per ordinary triple by adding its nonisolates and its pairs of isolates, then bounds the links induced on those $u$ vertices. At a positive-square vertex the ordinary edges form a forest even at an isolate. The earliest edge of a cycle would be interior in that link by ordinariness, and separation forbids this. Other links have maximum degree two.

For each $H$ the first implementation enumerates the possible increases of $z_\ell$. A new negative is chosen among untouched degree-one or degree-two vertices. Its distinct neighbors use fresh degree-one vertices, fresh degree-two vertices or previously touched nonnegatives with one unused incidence. A fresh degree-two neighbor becomes available for one more incidence. At the end the remaining degree-one count must be even, and a remaining degree-two vertex requires at least three vertices of positive residual degree. Every true graph passes these filters. The code tries all $Y$ and maximizes the allowance over all profiles. The replay instead builds disjoint unions of paths and cycles and extends independent sets in all possible orders.

## 5. Joint link counts

Use $U=(N-1)!/2$ and integer weights

$$W_p(s)=U\,\frac{s!}{(p+s)!},\qquad 2\le s\le N-p-1.$$

These are integral since $p+s\le N-1$ and $s!\,/2$ is an integer. In particular $W_0(s)=U$ and $W_p(s)=sW_{p+1}(s-1)$. For every key $(p,m,b,f)$ the table gives upper weights separately by $e$ and two further labels. Write $\alpha=e-d=a/2$. The first label distinguishes

$$0,\qquad 1,\qquad 2,\qquad \text{odd at least 3},\qquad \text{even at least 4}$$

for $\alpha$, with codes $0,1,2,3,4$. The second label is $t\bmod 4$. Both labels are preserved by addition in the sense that the label of a sum depends only on the labels of the summands. The table can overestimate a class or allow extra classes. A value $-1$ denotes an unavailable class. It is skipped before adding weights. Taking a minimum with an unavailable class also rules out that class.

Fix $e,d$ in a parent. At vertex $i$ write $g_i$ for its degree in $G$ and $j_i$ for its degree in $F$. Link the large members containing $i$ and retain its $g_i$ pair neighbors as singleton witnesses. None of the $g_i+j_i$ neighbors can occur in a linked large member, by incomparability and prohibition. With $s_i=g_i+j_i$, the child has

$$p'=p+1,\quad m'=m-1-s_i,\quad
f'=\max\{0,f-2s_i,e-2s_i+(s_i-d+[g_i=2])_+\}.$$

Indeed, every deleted edge of either graph meets the neighbor set, including those incident to $i$. The neighbors have total $G$-degree at most $s_i+\min(s_i,d-[g_i=2])$. For $F$ the bound $2s_i$ suffices. Take any $f'$ surviving edges from a graph with enough such edges. Each is forbidden in the child. Taking the larger surviving allowance uses just one graph and preserves the degree-two bound. Combining both edge sets could give degree four. Skip $j_i$ outside $[0,\min(2,f,m-1-g_i)]$ or with $f-j_i>m-1$, and skip an impossible $f'>\min(m',\binom{m'}2)$.

Use child order parameter $g_i$ if it is positive. For $g_i=0$ keep an order if the parent is ordered or the vertex is one of the $r$ positive-square isolates in Section 3. Otherwise use an unrestricted link. In the signed case maximize over $0\le r\le c$. Only the counts of vertex types are needed since the relaxation maximizes independently over their remaining local choices subject to the joint totals below.

Write $e_i,d_i,t_i$ for the child pair count, degree-two count and triple count. Denote the parent quadruple count by $q$. The basic identities are

$$\sum_i j_i=2f,\qquad \sum_i e_i=3t,\qquad \sum_i t_i=4q.$$

At the detailed levels in Section 6 the first two are imposed **in the same maximization**. For the third it suffices here to impose divisibility by four.

For a pair $ij$ let $c_{ij}$ count triples containing it. The pair graph at $i$ has degree $c_{ij}$ at $j$, taking zero on unavailable vertices. These numbers are $0,1,2$. In the simple graph consisting of all pairs with $c_{ij}=1$, the degree at $i$ is exactly $2(e_i-d_i)$. Thus its edge count

$$R=\sum_i(e_i-d_i)$$

is either zero or at least three, since every nonisolated vertex has even degree. Also $R\equiv3t\equiv t\pmod 2$ by summing $c_{ij}$ over unordered pairs. Hence for odd $t$ the sum of the first child labels must have code $3$. For even $t$ it must have code $0$ or $4$. The sum of the second labels must have code $0$ modulo four. These tests explain the twenty entries in each cell.

Separately, at most $C_0=m(m-1)-2(e+f)$ triple incidences on pairs are available. Thus $3t\le C_0$ and $C_0-3t\ne1$. A deficit of one would give exactly one singly covered pair.

## 6. Weight recursion and rounding

A child counts just the linked large members, since singleton witnesses carry no weight. Summing child weights therefore gives exactly the large weight in the parent. Process the vertices successively, starting at totals zero with weight zero. For each choice of the next vertex's forbidden degree, child pair count and labels, add its upper weight. Keep the highest sum at each resulting combination of totals. Truncate only above the final nonnegative count budgets. At the end use the tests of Section 5 and the caps of Sections 2 and 4, including the ordered alternative for unrestricted rows with a pair. Apply the ordered chain bound to the large weight where relevant.

At a fixed $t$, subtract $tW_p(3)$ from the resulting budget and discard a negative difference. The remaining actual weight is a nonnegative integer combination of $W_p(s)$ for $4\le s\le L$. With no such size it is zero. Otherwise divide the coins by their gcd and round the budget down in these units. For smallest normalized coin $n_0\le10000$, keep the least attainable sum at each residue modulo $n_0$. A value is attainable exactly when at least that minimum in its residue, since we can add $n_0$ freely. Decrease the rounded budget until this condition holds, then restore the units. The first implementation adds each coin by two traversals of each cycle of its translation on residues. Any shortest update by repeated uses of that coin uses fewer than one full cycle, and the two sweeps cover paths crossing the starting point. The replay uses Dijkstra's algorithm on the residue graph. For larger $n_0$ only the gcd test is used.

Restore the triple and pair contributions. Maximize in the parent class and take the minimum with the same upper entry at $f-1$ if $f>0$, since we may forget an edge. If $L<3$ there are only pairs. We always allow the pair-only value in the corresponding zero-triple residue. Fewer than two available vertices or fewer than three simplex coordinates give zero.

Three relaxations limit computation. At $m>10$ forget $F$ on entry. At $m\le15$ impose the joint budgets $\sum j_i,\sum e_i$ and use the sign calculation when relevant. Impose the additional twenty-class tests on their **sum** only for $f=0$. The classes of the parent itself are still stored when $f>0$. At $m>15$ use the sum of independent maxima of child weights, skip signs, and round the large weight to a multiple of $\gcd_{3\le s\le L} W_p(s)$. Allow this value in every triple residue. Each relaxation can only enlarge the bound. The induction uses greater depth first, then smaller $f$ at the same depth, with the ordered case before the unrestricted case.

At the root allow a single full-support point. For $j=0,1,2$ actual singleton missing sets, all remaining members avoid those $j$ vertices. Evaluate the largest weight in $(0,N-j,b,0)$ with $b=-1$ when $j=0$ and $b=j$ otherwise. Divide by $U$, take the floor, and add $j$. The three results are in the table above.

## 7. Reproduction

Save the source blocks below with the indicated names. The first uses signed 128-bit integers with overflow traps. The replay uses a different scale $N!$, explicit path and cycle representatives, sparse lists of transitions in a different order, and arbitrary-precision integers with `-DEXACT`. It requires the Boost headers in that mode. The optional audit output uses common units $N!$ and is keyed by $N,p,m,b,f$, followed by the twenty class weights per pair count. The run times printed on stdout are machine dependent.

```sh
clang++ -std=c++17 -O3 -ftrapv -DAUDIT link_bounds.cpp -o link_bounds
clang++ -std=c++17 -O3 -ftrapv -DAUDIT -DEXACT link_audit.cpp -o link_audit
orders="10 11 12 13 14 15 16 17 18 19 20 21 22 23 24"
./link_bounds $orders 2>primary.tab
./link_audit $orders 2>replay.tab
cmp primary.tab replay.tab
```

If the Boost headers are not on the default include path, add `-I` followed by their include directory. The replay can also run with signed 128-bit integers by omitting `-DEXACT`. The comparison tests the finite tables. The geometric reduction and the interpretation of the bounds require mathematical review.

In signed 128-bit builds, the two calculations agreed on all 45 singleton cases and all 270 entries split by pair count in the zero-singleton case. The commands above also allow a finer comparison of the intermediate tables using the arbitrary-precision replay.

### `link_bounds.cpp`

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <vector>
#include <set>
#include <numeric>
#include <string>
#include <ctime>
using namespace std;
using I = __int128;
I common(I x, I y) {
  while (y) {
    I z = x % y;
    x = y;
    y = z;
  }
  return x;
}
using Row = vector<I>;
const int Z = 29;
const I INF = I(1) << 122;
int C[Z][Z], N, limit;
I W[Z][Z], unit;
int pos(int x) { return max(0, x); }
using Key = array<int, 4>;
// A string records the successive increases in the neighborhood size.
map<Key, set<string>> P;
const set<string> &profiles(int a, int d, int j, int h) {
  Key key = {a, d, j, h};
  if (P.count(key))
    return P.at(key);
  auto &ans = P[key];
  if (!h) {
    if ((a + j) % 2 == 0 && (!d || d + a + j >= 3))
      ans.insert("");
    return ans;
  }
  for (int k : {1, 2}) {
    int A = a - (k == 1), D = d - (k == 2);
    for (int y = 0; y <= min(D, k); y++)
      for (int x = 0; x <= min(A, k - y); x++) {
        int z = k - x - y;
        if (z > j)
          continue;
        for (auto &s : profiles(A - x, D - y, j - z + y, h - 1))
          ans.insert(char(x + y) + s);
      }
  }
  return ans;
}
map<Key, int> capcache;
int cap(int m, int a, int d, int r) {
  Key k = {m, a, d, r};
  if (capcache.count(k))
    return capcache.at(k);
  int c = m - a - d, ans = 0;
  for (int h = 0; h <= a + d; h++) {
    int p = a + d - h, u = c + h;
    for (auto &list : profiles(a, d, 0, h)) {
      int D = 0, B = 0, z = 0, w[Z] = {};
      for (int v : list) {
        z += v;
        D += pos(m - 2 - z);
        for (int j = z; j < p; j++)
          w[j]++;
      }
      for (int j = 0; j < p; j++)
        B += pos(w[j] + c - 1);
      D += B;
      int t = 0;
      for (int Y = 0; Y <= min(B, u * (u - 1)); Y++)
        t = max(
            t, Y + min({(u * (u - 1) - Y) / 3, ((h + r) * pos(u - 2) + (c - r) * pos(u - 1)) / 3,
                        (D + c * (c - 1)) / 2 - Y}));
      ans = max(ans, min(t + a + 2 * r, (D + c * (m - 1) + 3 * a + 4 * r) / 3));
    }
  }
  return capcache[k] = ans;
}
// Least attainable sum in each residue class, using two sweeps of each cycle.
struct Reach {
  I scale = 0;
  vector<I> dist;
  void init(int p, int L) {
    for (int s = 4; s <= L; s++)
      scale = common(scale, W[p][s]);
    if (W[p][L] / scale > 10000)
      return;
    int n = W[p][L] / scale;
    dist.assign(n, INF);
    dist[0] = 0;
    for (int s = 4; s < L; s++) {
      I x = W[p][s] / scale;
      int m = common(n, x);
      for (int start = 0; start < m; start++) {
        int j = start;
        for (int count = 0; count < 2 * n / m; count++) {
          int k = (j + x) % n;
          dist[k] = min(dist[k], dist[j] + x);
          j = k;
        }
      }
    }
  }
  I lower(I value) {
    I j = value / scale;
    if (!dist.empty())
      while (dist[j % dist.size()] > j)
        j--;
    return j * scale;
  }
};
Reach reach[Z][Z];
// The 20 entries encode the five classes of half the leaf count and t modulo 4.
constexpr int B = 4, T = 5 * B;
using Kind = array<I, T>;
const Kind emptycell = []() {
  Kind r;
  r.fill(-1);
  return r;
}();
using Values = vector<Kind>;
using Lists = vector<Values>;
using Edges = vector<pair<int, const Values *>>;
int cls(int a) { return a <= 2 ? a : 3 + int(a % 2 == 0); }
I top(const Kind &x) { return *max_element(x.begin(), x.end()); }
I high(const Values &v) {
  I x = -1;
  for (auto &y : v)
    x = max(x, top(y));
  return x;
}
int mix[T][T];
// Maximize total weight at each sum of the two budgets and combined class.
Lists join(const Lists &A, const Edges &options, int jmax, int tmax, bool parity) {
  Lists out(min(jmax + 1, int(A.size()) + 2));
  for (int j = 0; j < int(A.size()); j++)
    for (auto [k, q] : options) {
      if (j + k > jmax || A[j].empty())
        continue;
      auto &V = out[j + k];
      const auto &B = *q;
      int len = min(int(A[j].size() + B.size()) - 1, tmax + 1);
      if (int(V.size()) < len)
        V.resize(len, emptycell);
      for (int i = 0; i < int(A[j].size()); i++) {
        auto &a = A[j][i];
        if (!parity) {
          I x = a[0];
          if (x < 0)
            continue;
          for (int l = 0; l < min(int(B.size()), len - i); l++) {
            I y = top(B[l]);
            if (y >= 0)
              V[i + l][0] = max(V[i + l][0], x + y);
          }
        } else
          for (int l = 0; l < min(int(B.size()), len - i); l++) {
            auto &b = B[l];
            auto &c = V[i + l];
            for (int h = 0; h < T; h++)
              if (a[h] >= 0)
                for (int u = 0; u < T; u++)
                  if (b[u] >= 0) {
                    int p = mix[h][u];
                    c[p] = max(c[p], a[h] + b[u]);
                  }
          }
      }
    }
  return out;
}
const Values zero = []() {
  auto v = emptycell;
  v[0] = 0;
  return Values{v};
}();
map<Key, Values> rows;
// A row is indexed by pair count e. Its keys are depth, vertices, order and forbidden edges.
const Values &row(int p, int m, int b, int f) {
  if (m < 2 || N - p < 3)
    return zero;
  if (m > 10)
    f = 0;
  Key key = {p, m, b, f};
  auto it = rows.find(key);
  if (it != rows.end())
    return it->second;
  auto &V = rows[key];
  bool parity = !f && m <= limit;
  for (int e = 0; e <= min(m - (b > 0), C[m][2] - f); e++) {
    int h = b < 0 ? 0 : pos(e + b - 2), k = m - h;
    int L0 = min({N - p - 1, k, m - (max(e, f) + 1) / 2});
    int cap0 = m * (m - 1) - 2 * (e + f);
    int last = b >= 0 ? min(cap0 / 3, 2 * k - 4) : cap0 / 3;
    bool signs = e && b < 0 && m <= limit;
    I pair = e * W[p][2];
    Kind cell = signs ? row(p, m, 0, f)[e] : emptycell;
    for (int d = max(0, 2 * e - m); d <= e; d++) {
      int a = 2 * (e - d), c = m - a - d;
      if (d && (a + d < 3 || (b > 0 && !a)))
        continue;
      int L = min(L0, m - (e - d));
      int off = B * cls(e - d);
      cell[off] = max(cell[off], pair);
      if (L < 3)
        continue;
      I ceiling = INF;
      if (b >= 0) {
        I A = 0, Bnew = 0;
        for (int s = 3; s <= L; s++) {
          A = max(A, C[k][s] * W[p][s]);
          Bnew = max(Bnew, C[k - 1][s - 1] * W[p][s]);
        }
        ceiling = A + h * Bnew;
      }
      Edges opt[4];
      I hi[4] = {-1, -1, -1, -1};
      // Type 3 is an isolate whose link is ordered by positivity of its dual square.
      for (int typ = 0; typ < 4; typ++) {
        if (!(typ == 0 ? c : typ == 1 ? a : typ == 2 ? d : c && signs))
          continue;
        int g = typ % 3;
        for (int j = 0; j <= min({2, f, m - 1 - g}); j++) {
          int m2 = m - 1 - g - j, b2 = typ || b >= 0 ? g : -1;
          int f2 = max({0, f - 2 * (g + j), e - 2 * (g + j) + pos(g + j - d + (g == 2))});
          if (f2 > m2 || f2 > C[m2][2] || f - j > m - 1)
            continue;
          auto &child = row(p + 1, m2, b2, f2);
          hi[typ] = max(hi[typ], high(child));
          opt[typ].push_back({j, &child});
        }
      }
      if ((c && hi[0] < 0) || (a && hi[1] < 0) || (d && hi[2] < 0))
        continue;
      I allowance = pair + min(ceiling, c * max(hi[0], hi[3]) + a * hi[1] + d * hi[2]);

      if (m > limit) {
        I mult = 0;
        for (int s = 3; s <= L; s++)
          mult = common(mult, W[p][s]);
        for (int z = 0; z < B; z++)
          cell[off + z] = max(cell[off + z], pair + (allowance - pair) / mult * mult);
        continue;
      }
      auto power = [&](Lists A, int g, int n) {
        while (n--)
          A = join(A, opt[g], 2 * f, last * 3, parity);
        return A;
      };
      Lists base = power(power(Lists{zero}, 2, d), 1, a);
      for (int r = 0; r <= (signs ? c : 0); r++) {
        if (r)
          base = power(base, 3, 1);
        Lists all = power(base, 0, c - r);
        if (int(all.size()) <= 2 * f)
          continue;
        auto &tline = all[2 * f];
        int end = signs ? min(last, cap(m, a, d, r)) : last;
        for (int t = 0; t <= end && 3 * t < int(tline.size()); t++) {
          if (cap0 - 3 * t == 1)
            continue;
          auto &cases = tline[3 * t];
          // Child triples sum to a multiple of four. A nonempty graph of
          // singly covered pairs needs at least three edges.
          I &best = cell[off + t % B];
          I score = !parity ? cases[0] : (t % 2 ? cases[3 * B] : max(cases[0], cases[4 * B]));
          score = min(score, ceiling);
          I w = t * W[p][3];
          if (score < w || pair + score <= best)
            continue;
          if (L >= 4) {
            auto &R = reach[p][L];
            if (!R.scale)
              R.init(p, L);
            w += R.lower(score - w);
          }
          best = max(best, pair + w);
        }
      }
    }
    if (f) {
      auto &old = row(p, m, b, f - 1)[e];
      for (int i = 0; i < T; i++)
        cell[i] = min(cell[i], old[i]);
    }
    V.push_back(cell);
  }
  return V;
}
// AUDIT prints the full integer tables in common units N! for comparison.
#ifdef AUDIT
void decimal(I x) {
  if (x < 0) {
    cerr << "-1";
    return;
  }
  if (x >= 10)
    decimal(x / 10);
  cerr << int(x % 10);
}
#endif
int main(int argc, char **argv) {
  ios::sync_with_stdio(false);
  cerr.tie(nullptr);
  cerr.unsetf(ios::unitbuf);
  if (argc < 2)
    return 2;

  for (int i = 0; i < T; i++)
    for (int j = 0; j < T; j++)
      mix[i][j] = B * cls(i / B + j / B) + (i + j) % B;
  for (int i = 0; i < Z; i++)
    for (int j = 0; j <= i; j++)
      C[i][j] = j == 0 ? 1 : C[i - 1][j - 1] + C[i - 1][j];
  limit = 15;
  for (int q = 1; q < argc; q++) {
    N = atoi(argv[q]);
    if (N < 10 || N > 24)
      return 2;
    unit = 1;
    for (int m = 3; m < N; m++)
      unit *= m;
    for (int p = 0; p < N; p++)
      for (int s = 2; s < N - p; s++)
        W[p][s] = p ? W[p - 1][s] / (p + s) : unit;
    rows.clear();
    for (auto &a : reach)
      for (auto &r : a)
        r = Reach();
    cout << "N " << N << " roots ";
    for (int j = 0; j <= 2; j++)
      cout << j + long(high(row(0, N - j, j ? j : -1, 0)) / unit) << " ";
    cout << " pairs";
    for (auto &x : row(0, N, -1, 0))
      cout << " " << long(top(x) / unit);
    cout << " states " << rows.size() << " sec " << double(clock()) / CLOCKS_PER_SEC << endl;
#ifdef AUDIT
    for (const auto &[key, entries] : rows) {
      cerr << N;
      for (int x : key)
        cerr << ' ' << x;
      for (auto &slot : entries)
        for (auto &v : slot) {
          cerr << ' ';
          decimal(v < 0 ? v : v * (2 * N));
        }
      cerr << '\n';
    }
#endif
  }
}
```

### `link_audit.cpp`

```cpp
// Independent replay. The order/sign limits come from actual unions of paths and cycles.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cassert>
#include <cstdio>
#include <iostream>
#include <functional>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <vector>
#include <queue>
#include <string>
#include <ctime>
#ifdef EXACT
#include <boost/multiprecision/cpp_int.hpp>
using Num = boost::multiprecision::cpp_int;
#else
using Num = __int128;
#endif
using namespace std;
constexpr int K = 28;
int n, cutoff, choose[K][K], add[20][20];
Num unit, fee[K][K];
using Index = array<int, 4>;
using Array = vector<Num>;
using Entry = array<Num, 20>;
using Layer = vector<Entry>;
map<Index, Layer> saved;
map<Index, int> triplelimit;
map<pair<int, int>, set<string>> ranks;
Num div0(Num x, Num y) {
  while (y > 0) {
    Num t = x % y;
    x = y;
    y = t;
  }
  return x;
}
void improve(Num &x, const Num &y) {
  if (y > x)
    x = y;
}
int bucket(int n) {
  while (n > 4)
    n -= 2;
  return n;
}
int pop(int x) { return __builtin_popcount(unsigned(x)); }
const set<string> &enumerate(int ones, int twos) {
  auto key = make_pair(ones, twos);
  if (ranks.count(key))
    return ranks.at(key);
  set<string> &data = ranks[key];
  int v = ones + twos;
  vector<int> edges(v);
  auto record = [&]() {
    // Build all possible ordered independent prefixes from actual labelled representatives.
    map<int, set<string>> all;
    all[0].insert("");
    for (auto &[mask, orders] : all) {
      int hit = 0;
      for (int i = 0; i < v; i++)
        if ((mask >> i) & 1)
          hit |= edges[i];
      for (int i = 0; i < v; i++)
        if (!((hit | mask) >> i & 1)) {
          auto &next = all[mask + (1 << i)];
          for (auto &s : orders)
            next.insert(s + char(pop(hit | edges[i])));
        }
      data.insert(orders.begin(), orders.end());
    }
  };
  auto gen = [&](auto &self, int first, int paths, int minimum) -> void {
    if (first == v) {
      if (paths == 0)
        record();
      return;
    }
    int reserve = paths ? 2 * (paths - 1) : 0;
    for (int len = minimum; first + len <= v - reserve; len++) {
      for (int i = first; i < first + len; i++) {
        edges[i] = 0;
        if (i > first)
          edges[i] |= 1 << (i - 1);
        if (i + 1 < first + len)
          edges[i] |= 1 << (i + 1);
      }
      if (!paths) {
        edges[first] |= 1 << (first + len - 1);
        edges[first + len - 1] |= 1 << first;
      }
      self(self, first + len, max(0, paths - 1), paths == 1 ? 3 : len);
    }
  };
  gen(gen, 0, ones / 2, ones ? 2 : 3);
  return data;
}
int tmax(int m, int ones, int twos, int r) {
  Index key = {m, ones, twos, r};
  if (triplelimit.count(key))
    return triplelimit.at(key);
  int best = 0, c = m - ones - twos;
  for (auto &z : enumerate(ones, twos)) {
    int h = z.size(), p = m - c - h, u = c + h;
    int sum = 0, y = 0;
    for (char k : z)
      sum += max(0, m - 2 - k);
    for (int j = 1; j <= p; j++) {
      int free = c;
      for (char k : z)
        if (j > k)
          free++;
      y += max(0, free - 1);
    }
    sum += y;
    int t1 = (sum + c * (m - 1) + 3 * ones + 4 * r) / 3;
    int x = ((h + r) * max(0, u - 2) + (c - r) * max(0, u - 1)) / 3;
    int t2 = min({(sum + c * (c - 1)) / 2, u * (u - 1), (u * (u - 1) + 2 * y) / 3, x + y});
    best = max(best, min(t1, t2 + ones + 2 * r));
  }
  return triplelimit[key] = best;
}
struct Coins {
  Num g;
  Array minsum;
  Coins(int depth, int L) {
    g = 0;
    for (int i = L; i >= 4; i--)
      g = div0(g, fee[depth][i]);
    if (fee[depth][L] > 10000 * g)
      return;
    int n = int(fee[depth][L] / g);
    minsum = Array(n, -1);
    minsum[0] = 0;
    using Pair = pair<Num, int>;
    priority_queue<Pair, vector<Pair>, greater<Pair>> q;
    q.emplace(0, 0);
    while (!q.empty()) {
      auto [s, i] = q.top();
      q.pop();
      if (s != minsum[i])
        continue;
      for (int j = L - 1; j >= 4; j--) {
        Num t = s + fee[depth][j] / g;
        int a = int(t % n);
        if (minsum[a] < 0 || minsum[a] > t) {
          minsum[a] = t;
          q.emplace(t, a);
        }
      }
    }
    for (auto x : minsum)
      assert(x >= 0);
  }
  Num below(Num x) const {
    x /= g;
    if (!minsum.empty()) {
      Num top = x;
      int n = int(minsum.size());
      for (int j = 0; j < n; j++) {
        if (minsum[int(x % n)] <= x)
          break;
        --x;
      }
      assert(top - x < n);
    }
    return g * x;
  }
};
map<pair<int, int>, Coins> coins;
struct Move {
  int deg, trip, tag;
  Num price;
};
using Moves = vector<Move>;
Num bestof(const Entry &v) { return *max_element(v.begin(), v.end()); }
Num high(const Layer &L) {
  Num ans = 0;
  for (auto &v : L)
    improve(ans, bestof(v));
  return ans;
}
const Layer &solve(int p, int m, int b, int f) {
  static const Layer nil = []() {
    Layer z(1);
    z[0].fill(-1);
    z[0][0] = 0;
    return z;
  }();
  if (p + 2 >= n || m < 2)
    return nil;
  if (m > 10)
    f = 0;
  Index key = {p, m, b, f};
  auto it = saved.find(key);
  if (it != saved.end())
    return it->second;
  int stop = min(choose[m][2] - f, m - int(b > 0));
  Layer ans(stop + 1);
  for (auto &x : ans)
    x.fill(-1);
  for (int e = stop; e >= 0; e--) {
    bool special = (b == -1 && e > 0 && m <= cutoff);
    if (special)
      ans[e] = solve(p, m, 0, f)[e];
    int free = 2 * (choose[m][2] - e - f);
    int exchanges = b < 0 ? 0 : max(0, e + b - 2);
    int k = m - exchanges;
    int tcap = free / 3;
    if (b >= 0)
      tcap = min(tcap, 2 * k - 4);
    for (int half = 0; half <= min(e, m - e); half++) {
      int d = e - half, a = half * 2, c = m - e - half;
      if (d > 0 && ((!a && b > 0) || a + d < 3))
        continue;
      int tag = 4 * bucket(half);
      int L = min({m - half, m - (e + 1) / 2, m - (f + 1) / 2, n - 1 - p, k});
      Num mine = fee[p][2] * e;
      improve(ans[e][tag], mine);
      if (L < 3)
        continue;
      Num maxlarge = unit * (Num(1) << m);
      if (b >= 0) {
        Num plain = 0, change = 0;
        for (int z = L; z > 2; z--) {
          improve(plain, fee[p][z] * choose[k][z]);
          improve(change, fee[p][z] * choose[k - 1][z - 1]);
        }
        maxlarge = plain + change * exchanges;
      }
      Moves options[4];
      Num upper[4] = {0, 0, 0, 0};
      auto activate = [&](int type, int count) {
        if (!count)
          return;
        int g = type == 3 ? 0 : type;
        int order = (g == 0 && b < 0 && type != 3) ? -1 : g;
        for (int j = 0; j <= 2; j++) {
          if (j > f || g + j >= m || f - j >= m)
            continue;
          int left = m - 1 - g - j;
          int deleted = g + j + min(g + j, d - int(g == 2));
          int keep = max({0, e - deleted, f - 2 * (g + j)});
          if (keep > min(left, choose[left][2]))
            continue;
          const auto &S = solve(p + 1, left, order, keep);
          improve(upper[type], high(S));
          if (m > cutoff)
            continue;
          for (int y = 0; y < int(S.size()); y++) {
            if (f) {
              Num z = bestof(S[y]);
              if (z >= 0)
                options[type].push_back({j, y, 0, z});
            } else
              for (int z = 0; z < 20; z++)
                if (S[y][z] >= 0)
                  options[type].push_back({0, y, z, S[y][z]});
          }
        }
      };
      activate(0, c);
      activate(1, a);
      activate(2, d);
      activate(3, c * int(special));
      if (m > cutoff) {
        Num amount = upper[2] * d + upper[1] * a + upper[0] * c;
        amount = min(maxlarge, amount);
        Num div = 0;
        for (int z = L; z > 2; z--)
          div = div0(div, fee[p][z]);
        amount -= amount % div;
        for (int j = 0; j < 4; j++)
          improve(ans[e][tag + j], mine + amount);
        continue;
      }
      int width = 3 * tcap + 1, buckets = f ? 1 : 20;
      // A compressed list of the reachable scores, expanded at one coordinate at a time.
      auto extend = [&](const Moves &A, int kind) {
        Array next((2 * f + 1) * width * buckets, -1);
        for (auto &x : A)
          for (auto &y : options[kind]) {
            int t = x.trip + y.trip, deg = x.deg + y.deg;
            if (t >= width || deg > 2 * f)
              continue;
            int z = add[x.tag][y.tag];
            auto &v = next[(width * deg + t) * buckets + z];
            improve(v, x.price + y.price);
          }
        Moves out;
        for (int i = 0; i < int(next.size()); i++)
          if (next[i] >= 0)
            out.push_back({i / buckets / width, i / buckets % width, i % buckets, next[i]});
        return out;
      };
      Moves initial{{0, 0, 0, 0}};
      for (int i = 0; i < a; i++)
        initial = extend(initial, 1);
      for (int i = 0; i < d; i++)
        initial = extend(initial, 2);
      for (int r = 0; r <= (special ? c : 0); r++) {
        if (r)
          initial = extend(initial, 3);
        int limit = special ? min(tcap, tmax(m, a, d, r)) : tcap;
        auto terminal = initial;
        for (int i = r; i < c; i++)
          terminal = extend(terminal, 0);
        for (auto &e0 : terminal) {
          if (e0.deg != 2 * f || e0.trip % 3 || e0.trip > 3 * limit || free - e0.trip == 1)
            continue;
          int t = e0.trip / 3;
          if (!f) {
            int odd = e0.tag / 4;
            if (e0.tag % 4 || odd == 1 || odd == 2 || odd % 2 != t % 2)
              continue;
          }
          Num w = t * fee[p][3], budget = min(e0.price, maxlarge);
          auto &target = ans[e][tag + t % 4];
          if (w > budget || mine + budget <= target)
            continue;
          if (L > 3) {
            auto key = make_pair(p, L);
            auto &coins0 = coins.try_emplace(key, p, L).first->second;
            w += coins0.below(budget - w);
          }
          improve(target, mine + w);
        }
      }
    }
  }
  if (f) {
    const auto &old = solve(p, m, b, f - 1);
    for (int i = 0; i <= stop; i++)
      for (int s = 0; s < 20; s++)
        ans[i][s] = min(ans[i][s], old[i][s]);
  }
  return saved.emplace(key, std::move(ans)).first->second;
}
// AUDIT prints the full integer tables in common units N! for comparison.
#ifdef AUDIT
void decimal(Num x) {
  if (x < 0) {
    cerr << "-1";
    return;
  }
  if (x >= 10)
    decimal(x / 10);
  cerr << int(x % 10);
}
#endif
int main(int argc, char **argv) {
  ios::sync_with_stdio(false);
  cerr.tie(nullptr);
  cerr.unsetf(ios::unitbuf);
  if (argc < 2)
    return 2;

  cutoff = 15;
  for (int i = 0; i < 20; i++)
    for (int j = 0; j < 20; j++)
      add[i][j] = 4 * bucket(i / 4 + j / 4) + (i % 4 + j % 4) % 4;
  for (int i = 0; i < K; i++)
    for (int j = 0; j <= i; j++)
      choose[i][j] = j ? choose[i - 1][j - 1] + choose[i - 1][j] : 1;
  for (int arg = 1; arg < argc; arg++) {
    n = atoi(argv[arg]);
    if (n < 10 || n > 24)
      return 2;
    saved.clear();
    coins.clear();
    Num fact[K];
    fact[0] = 1;
    for (int j = 1; j <= n; j++)
      fact[j] = fact[j - 1] * j;
    unit = fact[n];
    for (int p = 0; p < n; p++)
      for (int j = 2; j < n - p; j++)
        fee[p][j] = (unit / fact[p + j]) * fact[j];
    cout << "N " << n << " roots";
    for (int z = 0; z <= 2; z++) {
      const auto &V = solve(0, n - z, z ? z : -1, 0);
      cout << " " << long(high(V) / unit) + z;
    }
    cout << " pairs";
    for (auto &v : solve(0, n, -1, 0))
      cout << " " << long(bestof(v) / unit);
    cout << " states " << saved.size() << " sec " << double(clock()) / CLOCKS_PER_SEC << endl;
#ifdef AUDIT
    for (const auto &[key, entries] : saved) {
      cerr << n;
      for (int x : key)
        cerr << ' ' << x;
      for (auto &slot : entries)
        for (auto &v : slot) {
          cerr << ' ';
          decimal(v);
        }
      cerr << '\n';
    }
#endif
  }
}
```
