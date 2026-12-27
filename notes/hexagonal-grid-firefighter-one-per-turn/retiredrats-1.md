# The honeycomb firefighter game requires at least 230 protected sites

A single protected site per turn cannot achieve containment in the first **229 turns**. For **every** strategy, at least **6,333** vertices have burnt by then. If a strategy ever achieves containment, the outer vertex boundary of its final burnt set has size at least 230. These three bounds hold without any extra assumption on a finite search. They are proved in Lean, including the finite searches used to derive them.

There is also a bound in the other direction for a fixed budget. If a strategy succeeds and the boundary of its final burnt set has size at most $K$, the same strategy has already succeeded by turn **$3K-197$**. This gives an exact finite test for whether $K$ different protected sites can suffice. The test's candidate set is very large. I have neither excluded all budgets nor found a winning strategy. The unrestricted question remains open.

This is a partial result under the [problem's provision for explicit finite horizons](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn). The note includes proofs and their reproduction instructions. It does not propose a new formal statement of the full conjecture.

## Game and claims

Use the model of [PR 81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81) as in jamesl34j's `SplitProof`. Vertices are triples $(i,j,e)$ with $i,j$ integers and $e$ zero or one. The neighbours of $(i,j,0)$ are the three colour-one vertices at $(i,j)$, $(i-1,j)$ and $(i,j-1)$. Edges are undirected. Initially only $(0,0,0)$ burns. At each turn the defender may protect a single vertex, after which all unprotected neighbours of burning vertices catch fire simultaneously. Protections can be put in place well before the fire would reach them. Choosing a vertex already burnt or already protected adds no protection.

Let $C_j$ be the burnt set after turn $j$, including the origin. Write $\partial A=N(A)\setminus A$ for the set of all outside neighbours, including those in holes. A strategy has contained the fire once every member of $\partial C_j$ is protected. Let $G_j$ be the set of distinct outside sites already exposed to the spread and hence required to have been protected by turn $j$. Protecting a site in advance does not count it as exposed. In particular $|G_j|\le j$. Define
$$
F_L=\sum_{j=1}^L (j-|G_j|).
$$

All Lean names below are in the namespace `Bio.hexagonal_grid_firefighter_one_per_turn`.

| Claim | Source theorem |
|---|---|
| Containment at time $m$ implies $230\le |\partial C_m|\le m$ | `Align.guards230`, `Align.date230` |
| $|C_{229}|\ge 6333+F_{18}$ for every strategy | `Align.surplus6333`, `Align.sites6333` |
| A successful finite list has length at least 230 | `Align.len230` |
| For a live fire, $t+3+W(C_t)\le3|\partial C_t|$ with $W$ the sum of the three widths | `Geom.live` |
| Containment using at most $K$ distinct sites is equivalent to `Geom.allowed K = true` | `Geom.budget` |
| The negative conjecture is equivalent to failure of this test for every $K$ | `Geom.all_caps` |

The formalization also relates the brick-wall schedules of [PR 35](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/35) and the finite lists of [PR 1158](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1158) to the adaptive model. In the schedule convention a stabilization date $T$ means $C_{j+1}=C_j$ for all $j\ge T$. This implies containment by $T+1$, giving **$T\ge229$** in that convention. See `Equivalence.lean`, `Lists.lean` and `Ultimate.lean`. The finite-list definitions use [revision 6298cf9](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1158/commits/6298cf9e1b08c0b520804e41c704d4a9f6124a62).

## Prior work and dependencies

[Gavenčiak, Kratochvíl and Prałat](https://arxiv.org/abs/1305.7076) pose the negative conjecture as Conjecture 5. [Dean et al.](https://arxiv.org/abs/2010.05060) show that a single additional protection on one turn is enough. The deadline and exchange ideas below build on Desk records 1722 and 1732 by thatoneguy006 and [PR 346 by TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346), which reports an external computation ruling out 125 protections.

The two imported modules are jamesl34j's proof of necessary directional splitting from [PR 1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281) and the [growth proof from Desk 20300](https://github.com/jamesl34j/left-to-solve-biology/blob/0236516837293b176572cef9cfd8f6a09579eb67/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-3.md). The latter obtains a boundary of at least 56 and a population of at least 420 at turn 56. [PR 1326 by n8butcher-debug](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1326) reports 57 and 447 at turn 57, respectively. Figures at different dates refer to different questions. Both works also derive larger numbers under explicit extra hypotheses.

Here, the last turns at which certain directions fail to advance have a forced order. I combine constraints at these three turns with a finite calculation through turn 17. A separate argument transfers an area estimate through the exchange process without losing any of its constant term. The final geometric reduction uses the line-counting ideas of [Grußien](https://arxiv.org/abs/1201.0697) and [drdedge, PR 1241](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1241). I give the details below to specify which parts are used.

## Deadlines and a representative for the early turns

For a proposed burnt set $A$ containing the origin, let $B_j(A)$ be its internal distance ball about the origin of radius $j$. Set $G_0(A)=\varnothing$ and $G_{j+1}(A)=N(B_j(A))\setminus A$. Necessarily $|G_j(A)|\le j$ at each relevant date. Conversely, place the required protections in order of earliest exposure. The inequalities ensure that each is in place by its deadline. Induction now gives the burnt set $B_j(A)$ at each date. This works up to any specified horizon. For a finite connected target the deadlines suffice for eventual containment.

For a successful play with boundary budget $K$, minimize
$$
\Phi_L(A)=\sum_{j=0}^L |G_j(A)|
$$
over finite sets containing the origin with $|G_j(A)|\le\min(j,K)$ at every date. Unreachable pieces are harmless. For a fixed date $n\ge L$ and arbitrary play $s$, start instead with $A_0=C_n(s)$ and minimize $\Phi_L$ under the deadline tests through $n$ and the constraint
$$
|A|+\Phi_L(A)\le |A_0|+\Phi_L(A_0).
$$
The latter minimization makes no assumption about eventual containment.

Suppose $w$ first enters $G_{d+1}$, with $d+1\le L$. Put
$$
E=N(\{w\})\setminus(B_{d+2}\cup G_{d+1}),\qquad
A'=\{w\}\cup(A\setminus E).
$$
If $|E|\le1$, induction gives $B'_j\subseteq B_j$ except possibly for $w$ after time $d$. Indeed a step out of $w$ to a retained member of $A$ can reach only a member of $B_{d+2}$. Thus $G'_{j+1}$ is contained in $G_{j+1}\setminus\{w\}$ with at most the elements of $E$ added when $j>d$. Every deadline count weakly decreases and the count for $d+1$ decreases strictly. The size rises by at most one, so either minimization would improve. Therefore each newly exposed protected vertex has just one neighbour in $B_{d+2}\cup G_{d+1}$, namely the one that exposed it.

At a given turn consider the fresh candidates, the new neighbours reached by the last burning layer outside the burnt and previously exposed sets. Join candidates with a common neighbour outside those two sets. Through turn $L-1$ the members of a component must be protected together or burn together. If two joined candidates have opposite outcomes, their common neighbour must either burn by the following turn or itself require protection by then. In the first case the protected candidate has two early contacts. In the second, one of the adjacent exposed guards does. This is why the minimization uses one more turn than the search. Also, a candidate already neighbouring two burnt vertices or one earlier exposed protection cannot be newly protected. Enumerate the available components under the cumulative deadline count, including the possibility of unused capacity.

For the second minimization the induced representative play $p$ satisfies
$$
|C_n(p)|+F_L(s)\le |C_n(s)|+F_L(p).
$$
The bound follows from the constraint, $C_n(p)\subseteq A$ and $\Phi_L+F_L=L(L+1)/2$. A lower bound on $|C_n(p)|$ that keeps the term $F_L(p)$ consequently transfers with the same constant to every initial play. The details are in `Exchange`, `Minimum`, `Blocks`, `Economy`, `Rebate` and `Credited`.

## Directional estimates and the search through turn 17

The six height functions have the form $2x-e$ and their negatives for $x\in\{-i,-j,i+j+e\}$. Write $h_a(r)$ for the maximum of height $a$ over $C_r$, $H(r)$ for the sum of all six maxima and $w_a=h_a+h_{-a}$ for the span of one of the three axes. Use
$$
q(r)=H(r)-3r,\quad E_a(r)=H(r)-w_a(r)-2r,\quad W_a(r)=H(r)+w_a(r)-4r.
$$
A maximum advances by zero or one. A split is a turn on which exactly three directions advance and two of these are opposite. The imported results imply a split is necessary for any containment. Before the first split each of $q,E_a,W_a$ is nondecreasing.

Use $L=18$ in both minimizations and rotate the honeycomb so that both horizontal neighbours of the origin burn immediately. There is such a rotation since at most one neighbour can be protected. The rotation $(i,j,e)\mapsto(j,-i-j-e,e)$ preserves the deadline constraints and the exchange tests. In the search keep
$$
f(r)=\min(q(r),\min_a W_a(r)).
$$
A branch is certified as soon as $f(r)\ge18$. For each earlier $r\ge4$ require $f(r)\ge r+1$ and continue the search. Failure to reach 18 by turn 17 fails the check. Thus for representatives at all pre-split times $j\ge4$,
$$
f(j)\ge\min(18,j+1).
$$
This estimate only needs to hold on the representatives.

Here are implementation details for reviewing the exhaustive part.

* A vertex has brick coordinates $x=i-j$, $y=i+j+e$. Its bit is $2112+x+65y$ in a natural number. The proof of the representation invariant confines all temporary sets to a region where this encoding is injective. There is no fixed machine word size. Translations and tests for the six maximum heights are justified by the same invariant.
* The component-building loop may stop after 48 steps. Even then each group it has formed must be taken together. Splitting a true component into smaller groups can only add possibilities. If the separate loop over choices exhausts its fuel, it reports failure. Exhausting fuel never proves exclusion.
* Turn 5 residues modulo 43 and then turn 7 residues modulo a positive modulus depending on the first residue distribute the work over 139 kernel calculations. Equal residues do not identify game states. The coverage proof takes the disjunction over every residue from each actual encoding. `Checker.cleared` in `RiseChecked.lean` assembles the calculations, and `Early.lean` supplies their game interpretation.
* The source also contains an earlier, independent 113-part test giving the weaker boundary bound 201. Its evaluations and coverage proof remain available for comparison.

## From the first split to the boundary bound

Label the directions in circular order $(a,b,-c,-a,-b,c)$, reversing the circle if necessary, so a first split at turn $t+1$ advances exactly $a,b,-a$. For each of $b,-a,a$ take the last turn at or before $t$ on which that direction failed to advance. Use zero if it never stopped. Call the three dates $V,N,U$ respectively.

The split constraints force
$$
V<N<U,\quad U\ge4,\quad t\ge2q(U)+2,\quad
2t\ge2q(U)+q(N)+U.
$$
The proof in `Ordering` uses the five inequalities of the upstream `split_accounts`. The first excludes $N$ as a latest date and the second, with the angle bound, excludes $N$ as an earliest date. To exclude $U\le N\le V$, combine the first, second and fourth inequalities with weights $2,1,1$. In height units the three axes have weights $4,3,1$. Their total weighted advance is at least eight each turn through $N$. After $N$ the opposite pair $a,-a$ advances continuously. The other directions supply the remaining two units, contradicting the combined constraint. For the correct order, summing the first, second and fifth inequalities before rounding gives the bounds on $t$. For any $r\le U$, `Window` further gives
$$
2(t-U)\ge\min(W_b(r)-2, 2q(r)-r-1).
$$

The same split constraints imply $W_a(U)<U$, so the verified prefix estimate forces $U\ge19$. Use it at $U$ and at 17. At least four directions advance on every turn from $U+1$ through $t$, whence
$$
t\ge38,\qquad t-U\ge8,\qquad q(t)\ge26.
$$

At time $t$ set $Q=H(t)-2t$ and $Z_i=Q+E_i(t)+1=2Q-w_i(t)+1$. The following simultaneous bounds are proved in `Projection.lean`. I suppress the common time argument of the spans.
$$
\begin{aligned}
Z_a&\ge82, & Z_b&\ge86, & Z_c&\ge86,\\
Z_a+w_b&\ge121, & Z_a+w_c&\ge121, & 2Z_a-q(t)&\ge131.
\end{aligned}
$$
The proof separates $N\le17$ from $N\ge17$ and keeps the signs in the angle inequalities. Two useful inputs are
$$
\begin{aligned}
2h_{-a}(N)+h_c(t)+h_a(U)+1&\le2N,\\
2h_b(t)-h_a(t)+h_c(t)+h_{-b}(t)+h_{-a}(N)+h_a(U)&\le2t+\beta_a,
\end{aligned}
$$
where $\beta_a$ is one for a height $2x-e$ and zero for its opposite. The finite cases near the start are handled in `Levels18.lean`. The proofs of `early_axis` and `late_axis` then give the arithmetic deductions from the game's actual inequalities.

To see why both types of bounds are useful, take $i$ minimizing $E_i(t)$, $d$ minimizing $w_d(t)$, and put $D=1+E_i(t)$. For at least $D$ more turns, starting with the split itself, at least three directions advance each turn. Indeed, if at least three advance, each $E_j$ falls by at most one. While all $E_j$ remain nonnegative, `weak_many` guarantees another such turn. The sum of any two spans at the pre-split time is at least $2t+1$, so $u=\lfloor(Z_i+w_d+1)/2\rfloor\ge t+D$. From $t+D$ to $u$ the two-direction bound applies. At $u$ the subsequent cost estimate gives the necessary boundary size
$$
R\ge4\left\lfloor\frac{Z_i+2}{2}\right\rfloor+
\left\lfloor\frac{Z_i+w_d+1}{2}\right\rfloor+1.
$$
See `transverse_floor` in `Reserves.lean`.

* On axis $a$, the bounds above and $Z_a+w_a=2Q+1\ge129$ give $R\ge168+61+1=230$.
* On either other axis, the simultaneous estimate `coupled` at time 17 gives $Z_i+w_d\ge2t+36\ge112$. This yields $R\ge176+56+1=233$.

For an arbitrary successful play, apply the first minimization with $K$ equal to its actual boundary size. The representative has no larger boundary, so its bound also applies to that play.

## Population at turn 229

For a representative, let $M_j$ be the sum of the maxima of the six signed coordinates used before doubling and adjusting for the vertex colour. The global growth bound has the form
$$
|C_{j+1}|-|C_j|\ge M_j+3-|G_{j+1}|=(M_j+2-j)+(j+1-|G_{j+1}|).
$$
The last parenthesis accounts for the $F_{18}$ needed in the transfer argument. The initial growth bounds and the height estimate supply, up to a date $k$ where the early growth bounds hold, the lower bound $D(k)+F_{18}$ for $k\ge18$, where
$$
D(k)=15+\sum_{j=4}^{k-1}\min\left(j+1,\left\lfloor\frac{j+20}{2}\right\rfloor\right).
$$

The lemma `Align.choose` gives one of two certificates. For some $47\le u\le65$ it gives the early growth bounds through $u$ and `Ready` with parameter $p=42$. Alternatively $43\le u\le49$, the early bounds hold through 35, and $p=43$. Here `Ready` includes $H(u)\ge2u+2p-1$ and $H(u)+w_i(u)\ge4u-1$ on every axis. The second case uses $2Z_a-q(t)\ge131$ when the split comes early with $q(t)\ge36$. If no split occurs through turn 65, one can take $u=65$.

One can reduce $p$ to meet a deadline. With $v\le u$, $2d<p$ and $v-d$ inside the early range, the prior growth estimate for the $d$ turns ending at $u$ and the quadratic growth estimate for the next $4p+1$ turns give the constant term
$$
D(v-d)+d(p-1-d)+3p^2+2p
$$
by time $u+4p+1$. The dates and constants used by `Align.rise6333` are as follows.

| Certificate | $p$ | $v$ | $d$ | Constant term |
|---|---:|---:|---:|---:|
| $43\le u\le49$ with the stronger parameter | 43 | 43 | 8 | 6468 |
| $u=47$ with the other parameter | 42 | 47 | 6 | 6320 |
| $48\le u\le55$ | 42 | 48 | 5 | 6351 |
| $56\le u\le61$ | 41 | 56 | 2 | 6367 |
| $62\le u\le65$ | 40 | 62 | 0 | 6354 |

In the second row the bound is reached at turn 216. There must be a new burnt vertex on each of the remaining 13 turns, since a turn without growth would imply containment. Thus all rows give at least $6333+F_{18}$. Transfer from the representative proves the result for all strategies, including those that never achieve containment.

## A linear horizon in a fixed total budget

For a finite burnt set $A$ write $x,y,z$ for the numbers of values taken by the three coordinates $i,j,i+j+e$. Put $W=x+y+z$ and $R=|\partial A|$. Since $A$ is connected and every step changes these coordinates by at most one, each projection is an integer interval. The following two inequalities underlie the finite test.

### Width and area

Following the endpoint count in [Grußien, Lemma 3 and Theorem 1.1](https://arxiv.org/abs/1201.0697), consider one coordinate line meeting $A$. Just before its first and after its last occupied point, an outside vertex has exactly one of its two neighbours along this line in $A$. At any fixed outside vertex the three lines give the three pairs among its neighbours. At most two pairs have unequal membership in $A$. The $2W$ endpoint incidences therefore give $W\le R$. In each single direction, both endpoints of every line are distinct, so $2\max(x,y,z)\le R$.

Here is a count retaining the imbalance of the three spans. Let $a,b$ be the minima of $i,j$ in $A$, and $d=\lfloor(x+y-z)/2\rfloor$. Each span is at most the sum of the other two, so $0\le d\le\min(x,y)$. Set $\lambda=\min(i-a,b+y-1-j)$. Where $\lambda<d$, the triple $(\lambda,i+j+e,e)$ determines the vertex because for fixed $i+j$ both arguments of the minimum increase by one with $i$. Hence this part has at most $2dz$ points. The rest has at most $2(x-d)(y-d)$ points in a rectangle with both colours. If $x+y-z$ is odd we must deduct one more. The lower left corner of colour zero and the upper right corner of colour one have third coordinates differing by $z$, which is too much. In either parity the resulting inequality is
$$
6|A|+2\big((x-y)^2+(y-z)^2+(z-x)^2\big)\le W^2\le R^2.
$$

### Distance along occupied segments

The observation that a shortest path uses a new occupied segment at each step is from [PR 1241, equation (1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1241). A segment is a maximal contiguous occupied interval along one coordinate line. Orient each line by increasing values of the second column.

| Fixed on the line | Coordinate along the line |
|---|---|
| $i$ | $i+2j+e$ |
| $j$ | $-(2i+j+e)$ |
| $i+j+e$ | $i-j$ |

Every graph step changes each of the three along-line coordinates by at most one and one of them by zero. For that coordinate, if the endpoint's segment had already been visited, following the segment from the earlier visit would be strictly shorter. Indeed, the along-line coordinate changes at unit speed on that segment and the original path includes a zero increment. The starting point lies on three segments, so an internal shortest path of length $r$ requires at least $r+3$ segments.

Charge each segment to the outside vertex just before its low endpoint. For a fixed outside vertex the increasing neighbours in its three lines are distinct. If $h$ neighbours are in $A$, at most $h$ segments are charged there. If $b$ of the three neighbour pairs have unequal membership, $2h+b\le6$. Summing, and using $\sum b\ge2W$ from the endpoint count, gives
$$
r+3+W\le3R.
$$
See `Geom.walk_line`, `Geom.segments`, `Geom.label_cost` and `Geom.radius` for the formal argument. In particular a live fire at time $t$ has a point reached for the first time at time $t$, so $t+3+W(C_t)\le3|\partial C_t|$.

For a successful strategy, the final burnt set contains at least 6,333 points. Its width is at least 195 since $6\cdot6333>194^2$. Consequently, if its boundary has size at most $K$, every point is reached by turn $3K-198$. A turn later the fire must be contained. This proves the claimed horizon on the original strategy.

### Decision procedure for any given $K$

1. Put $b=\lfloor K/2\rfloor$ and form $B=[-b,b]^2\times\{0,1\}$ in integer coordinates. Any possible final burnt set with boundary at most $K$ is strictly inside in the first two coordinates by the single-axis bound and the presence of the origin. Its boundary lies in $B$.
2. For each $G\subseteq B$ with $|G|\le K$, expand from the origin inside $B\setminus G$ for $3K-197$ turns, using truncated natural-number subtraction. Call the result $A$. When $G$ is the true final boundary the expansion stays inside the true target, and the horizon ensures that the expansion recovers it in full.
3. Require $G=\partial A$. The test `lineCheck A` requires the origin, $|A|\ge6333$, $R\ge230$, $B_{3R-197}(A)=A$ and $|G_j(A)|\le j$ for every $j<R$. Later deadlines are automatic because there are only $R$ boundary sites. The deadline schedule therefore also proves sufficiency.
4. Accept if any candidate passes. The bound on the number of candidates is $\sum_{j=0}^K\binom{2(2b+1)^2}{j}$. The linear bound is on the number of expansion rounds per candidate.

The lemma `Geom.compact` shows that any successful play can be rescheduled with only its $R$ final boundary sites protected, all in place by turn $R$, preserving the burnt sets at every turn. Thus this decision procedure works for an actual budget of $K$ distinct protected vertices as well as for a bound on the final boundary.

## Limits of the result

Some additional theorems in the listings have explicit premises. In particular `Front.guards501`, `Align.surplus28131` and `Geom.sooner` assume `Front.Absent 500 37`. This finite assertion would give a boundary of at least 501, at least $28131+F_{38}$ burnt sites by turn 500, and a horizon of $3K-413$. Its verification is outside this Lean proof. Other theorems with names beginning `conditional` use their own stated hypotheses. None of these premises is used in the unconditional conclusions in the first table.


## Reproducing the Lean verification

The rest of this note gives all 354 new source files as plain Lean text. Each listing has its relative file name on the opening fence. Two additional modules by jamesl34j are dependencies, both pinned to public revisions. The verifier compiles all 356 modules from source in a fresh directory. It does not read any external computation result.

1. Save [SplitProof.lean at e856f6a](https://github.com/jamesl34j/left-to-solve-biology/blob/e856f6a018489e6b5777426bc5d9f725b8754cc7/research/hexagonal-grid-firefighter-one-per-turn/round2/SplitProof.lean) as `SplitProof.lean`. Save [the growth note at 0236516](https://github.com/jamesl34j/left-to-solve-biology/blob/0236516837293b176572cef9cfd8f6a09579eb67/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-3.md) as `Growth.md`. Use the raw texts with LF endings. The script verifies the SHA-256 of each Lean source.
2. Use a Lake project with Lean and Mathlib v4.33.1 and a populated Mathlib cache. The project supplies the Lean executable and the Mathlib search path. The new working directory `fire-check` must not exist beforehand.
3. Save the Python listing below as `extract.py`, and this entire raw Markdown file as `retiredrats-1.md`. The extraction step only copies text. Inspect the two short scripts before running the build. The four commands below should be run in order. The optional fourth command displays signatures of some of the main theorems.

```sh
python3 -I extract.py retiredrats-1.md SplitProof.lean Growth.md fire-check
sh fire-check/reproduce-all.sh /path/to/lake/project > verification.log
python3 -I fire-check/audit-all.py verification.log
tail -100 verification.log
```

The build uses one Lean worker, disables implicit parameters and treats warnings as errors. It takes tens of minutes locally and may require over 6 GB of RAM during the largest imported proof. The fresh build reported 356 module checks and 188 axiom listings. The latter count includes two listings for `Checker.cleared`. The audit tests coverage and the axiom names printed by Lean. A successful audit requires that the checked theorems use only a subset of `propext`, `Classical.choice` and `Quot.sound`. The two exhaustive finite computations are evaluated by Lean's kernel.

For a targeted review, start with `FinalAudit.lean` for the claims, `LastWall.lean` for the boundary argument, `Accrue.lean` for the burnt population, and `Linear.lean`, `Detector.lean`, `Thrift.lean` for the finite criterion. The short files named `PartNNN` and `RiseNN_NN` split the two finite computations into independent kernel evaluations. Their assembly and coverage are checked in `CheckedBits.lean` and `RiseChecked.lean`.

### Extraction script

```python
"""Extract literal source listings. Supply the two public upstream texts separately."""
from hashlib import sha256
from pathlib import Path
import re
import sys

note, split_path, growth_note, dest = map(Path, sys.argv[1:])
split = split_path.read_bytes()
blocks = re.findall(rb'^```lean\n(.*?)^```$', growth_note.read_bytes(), re.M | re.S)
if len(blocks) != 1:
    raise SystemExit('Expected one Lean block in the upstream growth note')
growth = blocks[0]
if sha256(split).hexdigest() != '1e3c97172a8c0849541201d247a5e5e5c325561cabfad2306e00fe50106338ec':
    raise SystemExit('Wrong SplitProof')
if sha256(growth).hexdigest() != 'ac1dae6dc7dd40092db5038f301189c6cb495e7166d4d6e7bbac3ef59dec862a':
    raise SystemExit('Wrong GrowthProof')
texts = {'lean/SplitProof.lean': split, 'lean/GrowthProof.lean': growth}
pattern = rb'^~~~~(?:lean|sh|python) file=([^\n]+)\n(.*?)^~~~~$'
for header, data in re.findall(pattern, note.read_bytes(), re.M | re.S):
    name = header.decode('ascii')
    if not re.fullmatch(r'(?:(?:lean|parts|heights|geometry)/[A-Za-z0-9_]+\.lean|reproduce-all\.sh|audit-all\.py)', name):
        raise SystemExit('Invalid path')
    if name in texts:
        raise SystemExit('Duplicate source')
    texts[name] = data
if len(texts) != 358 or sum(k.endswith('.lean') for k in texts) != 356:
    raise SystemExit('Incomplete source list')
dest.mkdir()
for name, data in texts.items():
    path = dest / name
    path.parent.mkdir(exist_ok=True)
    with path.open('xb') as out:
        out.write(data)
print('Prepared 356 Lean sources, the build script and the axiom audit')
```

### Build and audit

~~~~sh file=reproduce-all.sh
#!/bin/sh
# Pass the directory of a Lake project with mathlib v4.33.1.
# All 356 inputs are compiled from source in a new temporary directory.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
FC=$(cd "${1:-$HERE/../../../upstream/formal}" && pwd)
LP=$(cd "$FC" && lake env printenv LEAN_PATH)
LC=$(cd "$FC" && lake env printenv LEAN)
DIR=$(mktemp -d)
trap 'rm -rf "$DIR"' EXIT
cp "$HERE"/lean/*.lean "$HERE"/parts/*.lean "$HERE"/geometry/*.lean "$HERE"/heights/*.lean "$DIR"/
cd "$DIR"
export LEAN_PATH=".:$LP"
"$LC" --version
run_module() {
    echo "Checking $1"
    date -u
    nice -n 14 "$LC" -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false \
        -DwarningAsError=true -o "$1.olean" "$1.lean"
}
run_module Glyph
for source in Part[0-9][0-9][0-9].lean; do
    run_module "${source%.lean}"
done
for module in SplitProof GrowthProof Calendar Ledger Ordering Spacing Surplus Window Transfer \
    Area Brick Schedules Legalize Equivalence Deadlines Queue Feasible Horizon Certificate ExactSchedule \
    Pressure TwoSides Alternatives Budget Advance Busy Deferred Profile Settled Forecast PrefixCut \
    Exchange Minimum Waves Blocks NormalPrefix JointCost Middle Reserves Slack Coupled CombinedCost \
    Packed Debit Grid Guard Patch Explore Levels Readout Allowance Fare OneTurn Oriented Validation \
    CheckedBits Economy Burst PeakArea SiteBounds BoundaryTest External Envelope Sharp InnerArea \
    OuterArea Bound Screen FiniteMoves Roll Lists Inspect; do
    run_module "$module"
done
run_module RiseCheck
for source in Rise[0-9][0-9]_[0-9][0-9].lean; do
    run_module "${source%.lean}"
done
run_module RiseChecked
for module in Rebate Credited InnerBonus OuterBonus Threshold Rows Edges Perimeter Chains Capacity \
    Cases Spin Aligned Early Levels18 Projection LastWall Driven Accrue Longer External500 Ultimate \
    Lines Receipts Trails Linear Detector Thrift FinalAudit; do
    run_module "$module"
done
date -u
echo "All modules passed"
~~~~

~~~~python file=audit-all.py
#!/usr/bin/env python3
"""Audit source coverage and the #print axioms output in the complete source replay."""
from pathlib import Path
import collections
import re
import sys
root=Path(__file__).resolve().parent
files=[f for d in ('lean','parts','heights','geometry') for f in sorted((root/d).glob('*.lean'))]
log=Path(sys.argv[1]).read_text() if len(sys.argv)>1 else '\n'.join((root/f).read_text() for f in ['check.log','rise.log','derived.log'])
def require(cond,msg):
    if not cond:raise SystemExit(msg)
checked=re.findall(r"^Checking (\S+)$",log,re.M)
require(collections.Counter(checked)==collections.Counter(x.stem for x in files),'Module coverage mismatch')
require(log.rstrip().endswith('All modules passed'),'Incomplete log')
for f in files:
    forbidden=re.findall(r'\b(?:sorry|admit|native_decide|axiom)\b',f.read_text())
    require(not forbidden, f'Prohibited proof token in {f.name}: {forbidden}')
allowed={'propext','Classical.choice','Quot.sound'}
audits=re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]",log,re.S)
for name,lst in audits:
    extra=set(x.strip() for x in lst.split(','))-allowed
    require(not extra,f'Unexpected axioms for {name}: {extra}')
names={x[0].split('.')[-1] for x in audits}
required={'closed200','excludes','sound','unconditional201','time201','sites4285','screened','day200',
          'guards501','sites26818','screened_large','day500','equivalent_goals','envelope','exact_length','length201','population4285'}
required.update({'cleared','low','projected','guards230','date230','surplus6333','sites6333',
                 'sites28131','surplus28131','test6333','test28131','day229','len230',
                 'list6333','list28131','budget','compact','area','sharp','all_caps','detection'})
required.update({'walk_line','segments','label_cost','radius','live','capacity_live','soon','sooner','line_exact'})
require(not required-names,f'Missing axiom audits: {required-names}')
print(f'{len(files)} modules from source, {len(audits)} axiom listings. All use a subset of {sorted(allowed)}.')
print('Verified coverage of '+', '.join(sorted(required)))
~~~~

### Base arguments and first prefix search

**Advance.lean**

~~~~lean file=lean/Advance.lean
import Budget

/- Three projections of the same split, one per possible minimum width.
   Only linear combinations of the previously proved estimates are used. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
variable {s : Strategy} {t r : ℕ} {a b c : D}
set_option maxHeartbeats 3000000 in
theorem price_advancing (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (rn : r ≤ lastIdle s t (opp a)) (vr : lastIdle s t b ≤ r) :
    10 -58*(r:ℤ) +18*H s r a +35*H s r b
      +5*H s r (opp c) +36*H s r (opp a) +23*H s r (opp b) +23*H s r c ≤ split_price s t a ∧
    11 -56*(r:ℤ) +17*H s r a +34*H s r b
      +5*H s r (opp c) +34*H s r (opp a) +23*H s r (opp b) +22*H s r c ≤ split_price s t b ∧
    11 -56*(r:ℤ) +17*H s r a +33*H s r b
      +6*H s r (opp c) +34*H s r (opp a) +22*H s r (opp b) +23*H s r c ≤ split_price s t c := by
  obtain ⟨vn,lt⟩ := run_order p prior
  have nu := lt.le
  have ut := (idle_bounds s t a).1
  have nt := nu.trans ut
  have cn : ∀ i < lastIdle s t (opp a), ¬splitAt s i :=
    fun i h => prior i (h.trans_le nt)
  have cu : ∀ i < lastIdle s t a, ¬splitAt s i :=
    fun i h => prior i (h.trans_le ut)
  have z0 := reserve_span s a rn cn
  have z1 := reserve_span s b rn cn
  have z2 := height_mono s (opp a) rn
  have z3 := height_mono s (opp b) rn
  have z4 := height_mono s c rn
  have z5 := rate_from s (opp c) rn
  have z6 := other_axes s a nu cu
  have z7 := reserve_span s a nu cu
  have z8 := reserve_span s b nu cu
  have z9 := reserve_span s c nu cu
  have z10 := rate_from s (opp c) nu
  have z11 := other_axes s a ut prior
  have z12 := height_mono s (opp b) ut
  have z13 := height_mono s c ut
  have z14 := rate_from s a ut
  have z15 := rate_from s (opp c) ut
  have z16 := (four_fees p).1
  have z17 := (four_fees p).2.1
  have z18 := (four_fees p).2.2.2
  have z19 := height_run rn (fun i l h => (idle_bounds s t b).2.2 i (vr.trans l) (h.trans_le nt))
  have z20 := uninterrupted (vn.le.trans nu) ut
  have z21 := height_run nu (fun i l h => (idle_bounds s t b).2.2 i (vn.le.trans l) (h.trans_le ut))
  have z22 := uninterrupted nu ut
  have z23 := height_run nu (fun i l h => (idle_bounds s t (opp a)).2.2 i l (h.trans_le ut))
  have z24 := (mid_growth p prior).1
  simp only [split_price, extra, span, baseH] at z0 z1 z2 z3 z4 z5 z6 z7 z8 z9 z10 z11 z12 z13 z14 z15 z16 z17 z18 z19 z20 z21 z22 z23 z24 ⊢
  refine ⟨?_,?_,?_⟩
  · linarith only [h_lo s (lastIdle s t b) b, z5, z2, z3, z4, z0, z10, z6, z8, z9, z14, z12, z13, z11, z19, z21, z20, z23, z22, z24, z17, z18, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]
  · linarith only [h_lo s (lastIdle s t b) b, z5, z2, z4, z0, z1, z10, z7, z8, z9, z15, z12, z11, z19, z21, z20, z22, z16, z17, z18, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]
  · linarith only [h_lo s (lastIdle s t b) b, z5, z2, z4, z0, z1, z10, z7, z8, z9, z15, z13, z11, z19, z21, z20, z22, z16, z17, z18, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Allowance.lean**

~~~~lean file=lean/Allowance.lean
import Readout
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {s : Strategy} {t K m : ℕ} {a b c : D}

/-- The reader uses only these two families of inequalities, independent
    of whether the assumed small quantity is area or boundary size. -/
def Permits (s : Strategy) (t K : ℕ) (a b c : D) : Prop :=
  (split_price s t a ≤ 2*(K:ℤ) ∨ split_price s t b ≤ 2*(K:ℤ) ∨
    split_price s t c ≤ 2*(K:ℤ)) ∧
  (∀ {j : ℕ}, j ≤ lastIdle s t a → ∀ κ W : ℤ,
    κ ≤ bonus_width s j b - 1 → κ ≤ 2*surplusH s j - j →
    (∀ i, W ≤ bonus_width s j i) →
    4*(((t:ℤ) + surplusH s j + κ + 3)/2) + (2*(t:ℤ) + κ + W + 2)/2 + 1 ≤ (K:ℤ))

theorem permitted_small (stop : Contained (play s m)) (bound : (rim (burn s m)).card ≤ K)
    (p : pattern s t a b c) (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) :
    Permits s t K a b c := by
  refine ⟨?_,?_⟩
  · rcases three_prices stop p sp prior with h|h|h <;> omega
  intro j hi κ W h₁ h₂ hw
  have := coupled_price stop p prior hi κ W h₁ h₂ hw
  omega

theorem thin_time (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (i : D) : (t:ℤ)+10 ≤ high s t - 2*(t:ℤ) + extra s t i + 1 := by
  have lim := final_start p prior
  have le := lim.trans (idle_bounds s t a).1
  have clean : ∀ j < 4, ¬splitAt s j := fun j h => prior j (h.trans_le le)
  have fw : 5 ≤ bonus_width s 4 b := by
    have := reserve_five s b (by decide : 4 ≤ 4) clean
    unfold bonus_width
    omega
  have ht : 5 ≤ surplusH s 4 := by
    have := fourth_high s clean
    unfold surplusH
    omega
  have y := (coupled p prior lim i i 4 (by omega) (by omega)).1
  unfold surplusH at *
  omega

theorem permitted_thin (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (i : D) (thin : high s t - 2*(t:ℤ) + extra s t i + 1 ≤ 67) :
    Permits s t 200 a b c := by
  have late := (final_start p prior).trans (idle_bounds s t a).1
  have e := prior_surplus s t (by omega) prior i
  unfold span at e
  have time := thin_time p prior i
  have h : high s t - 2*(t:ℤ) ≤ 65 := by unfold extra at thin; omega
  obtain ⟨d,_,low⟩ := exists_min_image univ (span s t) univ_nonempty
  have narrow : span s t d ≤ 59 := by
    have x := low a (mem_univ _)
    have y := low b (mem_univ _)
    have z := low c (mem_univ _)
    have l := side_high s t p.1
    unfold span at *
    omega
  refine ⟨?_,?_⟩
  · obtain ⟨v,eq,same⟩ := side_cases p d
    rcases eq with rfl|rfl|rfl <;> unfold split_price <;> omega
  intro j hi κ W h₁ h₂ hw
  obtain ⟨x,y⟩ := coupled p prior hi i d κ h₁ h₂
  have z := hw d
  unfold surplusH at *
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Alternatives.lean**

~~~~lean file=lean/Alternatives.lean
import TwoSides
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {k j u t : ℕ} {a b c d f : D}

theorem pressure_or (adj : sides a b c) (kj : k ≤ j) (off : ¬active s j a) :
    H s k a + amount s k {a,opp c} + max 0 (amount s k {opp c} - 2*(k:ℤ) - 3) ≤
       H s (j+1) a + 2*(k:ℤ) + 4 ∨
    amount s k {a,opp c} + H s k (opp c) + bonus a ≤
      H s (j+1) (opp a) + H s k b + 2*(k:ℤ) + 8 := by
  obtain ⟨r,kr,rj,miss,run⟩ := stop_date kj off
  by_cases ex : ∃ l, k ≤ l ∧ l ≤ r ∧ ¬active s l (opp c)
  · obtain ⟨l,x,y,z⟩ := ex
    have diff : opp c ≠ a := by
      rcases adj with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
    have h := pair_early diff x y miss z run
    have g := height_mono s a (show r ≤ j+1 by omega)
    left
    omega
  have v := pair_late adj kr miss run (fun l x y =>
    Classical.byContradiction fun z => ex ⟨l,x,y,z⟩)
  have w := height_mono s (opp a) (show r+1 ≤ j+1 by omega)
  right
  omega

theorem prev_idle (le : k < lastIdle s t a) :
    ∃ j, k ≤ j ∧ j+1 = lastIdle s t a ∧ ¬active s j a := by
  classical
  by_cases e : ∀ i < t, active s i a
  · rw [lastIdle,if_pos e] at le
    omega
  have eq : lastIdle s t a = pause s t a + 1 := by rw [lastIdle,if_neg e]
  refine ⟨pause s t a,by omega,eq.symm,?_⟩
  rcases pause_cases s t a with h|h
  · push Not at e
    obtain ⟨i,l,v⟩ := e
    have w : i ≤ pause s t a := le_max' _ i
      (mem_insert_of_mem (mem_filter.mpr ⟨mem_range.mpr l,v⟩))
    rwa [show pause s t a = i by omega]
  exact h.2

theorem restart_alt (p : pattern s t a b c) (uk : k < lastIdle s t a) :
    H s k a + amount s k {a,opp c} + max 0 (amount s k {opp c} - 2*(k:ℤ) - 3) ≤
       baseH s t a + 2*(k:ℤ) + 4 ∨
    amount s k {a,opp c} + H s k (opp c) + bonus a ≤
      H s (lastIdle s t a) (opp a) + H s k b + 2*(k:ℤ) + 8 := by
  obtain ⟨j,x,y,z⟩ := prev_idle uk
  have h := pressure_or p.1 x z
  rw [y] at h
  exact h

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Area.lean**

~~~~lean file=lean/Area.lean
import Transfer

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u r n m q L T : ℕ}

/-- A clean prefix of t rounds forces three advancing directions on the
    following two rounds as well, inclusive of a possible first split. -/
theorem two_more (clean : ∀ i < t, ¬splitAt s i) : ∀ i < t+2, 3 ≤ (moves s i).card := by
  intro i e
  by_cases bound : i ≤ t
  · exact before_split s i (fun k f => clean k (lt_of_lt_of_le f bound))
  rw [show i=t+1 by omega]
  by_cases sp : splitAt s t
  · exact (post_split sp clean).1
  apply before_split
  intro j h
  by_cases same : j=t
  · rwa [same]
  exact clean j (by omega)

theorem site_prefix (s : Strategy) : 100 ≤ (burn s 15).card := by
  have clear : ∀ i < 12, ¬splitAt s i := by
    intro i e split
    have early : ∀ j < i, ¬splitAt s j := fun j h => clean11 s j (by omega)
    have := (first_split_bounds split early).1
    omega
  have w := fourth_high s (fun i e => clear i (by omega))
  refine le_trans (by decide : 100 ≤ 1 + ∑ j ∈ range 15, baseline j) (add_up s 15 ?_)
  intro j e
  apply start_quota s j (by omega)
  intro h
  have := over_span (s:=s) h 3 (fun i _ k => two_more clear i (by omega))
  omega

theorem three_later (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k)
    (ht : 2*(t:ℤ) + 2*(q:ℤ) - 4 ≤ high s t) :
    2*((t+3:ℕ):ℤ) + 2*(q:ℤ) - 1 ≤ high s (t+3) ∧
      ∀ d, 4*((t+3:ℕ):ℤ) ≤ high s (t+3) + span s (t+3) d + 1 := by
  have late := (first_split_bounds sp prior).1
  have more := gain_after (u:=t+3) sp prior (by omega) (by
    intro d
    have := reserve_five s d (t:=t) (by omega) prior
    omega)
  constructor
  · by_cases even : high s t % 2 = 0
    · have a := high_step s t
      have b := high_step s (t+1)
      have c := high_step s (t+2)
      have u := post_split sp prior
      have v := u.2 even
      have w := u.1
      rw [sp.1] at a
      change high s (t+2) = _ at b
      change high s (t+3) = _ at c
      omega
    omega
  intro d
  have f := reserve_five s d (t:=t) (by omega) prior
  have g := span_mono s d (show t ≤ t+3 by omega)
  omega

/-- A lower bound at the first split can be used at a fixed date even
    if the split never occurs. The second bound treats that branch. -/
theorem area_transfer (s : Strategy) (L T q m : ℕ) (pos : 0 < q)
    (openL : 4 ≤ L) (lt : L < T) (early : m ≤ (burn s (L+3)).card)
    (clean : ∀ i < L, ¬splitAt s i)
    (if_split : ∀ t < T, splitAt s t → (∀ k < t, ¬splitAt s k) →
      2*(t:ℤ)+2*(q:ℤ)-4 ≤ high s t)
    (otherwise : (∀ i < T, ¬splitAt s i) → 2*(T:ℤ)+2*(q:ℤ)-3 ≤ high s T) :
    m + 3*q^2 + 2*q ≤ (burn s ((T+2)+4*q+1)).card := by
  classical
  obtain ⟨u,lo,hi,h,w⟩ : ∃ u : ℕ, L+3 ≤ u ∧ u ≤ T+2 ∧
      2*(u:ℤ) + 2*(q:ℤ) - 1 ≤ high s u ∧
      ∀ d, 4*(u:ℤ) ≤ high s u + span s u d + 1 := by
    by_cases ex : ∃ i < T, splitAt s i
    · let j := Nat.find ex
      have p : j < T ∧ splitAt s j := Nat.find_spec ex
      have prior : ∀ i < j, ¬splitAt s i := fun i h a =>
        Nat.find_min ex h ⟨h.trans p.1,a⟩
      have le : L ≤ j := le_of_not_gt (fun z => clean j z p.2)
      exact ⟨j+3, by omega, by omega, three_later p.2 prior (if_split j p.1 p.2 prior)⟩
    have clear : ∀ i < T, ¬splitAt s i := fun i e w => ex ⟨i,e,w⟩
    have rise := over_span (s:=s) (show T ≤ T+2 by omega) 3
      (fun i _ e => two_more clear i e)
    have start := otherwise clear
    refine ⟨T+2, by omega, le_rfl, by omega, ?_⟩
    intro d
    have f := reserve_five s d (t:=T) (by omega) clear
    have g := span_mono s d (show T ≤ T+2 by omega)
    omega
  have first := early.trans (card_le_card (burn_mono s lo))
  have mid := quadratic pos h w
  have last := card_le_card (burn_mono s (show u+4*q+1 ≤ (T+2)+4*q+1 by omega))
  omega

theorem reached556 (s : Strategy) : 556 ≤ (burn s 67).card := by
  refine area_transfer s 12 16 12 100 (by decide) (by decide) (by decide)
    (site_prefix s) ?_ ?_ ?_
  · intro i e split
    have prior : ∀ j < i, ¬splitAt s j := fun j h => clean11 s j (by omega)
    have := (first_split_bounds split prior).1
    omega
  · intro t _ h p
    have := split_twenty h p
    omega
  intro p
  have := prefix_five s 16 (by decide) p
  omega

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem early263 (clean : ∀ i < 260, ¬splitAt s i) (early : 243 ≤ high s 64) :
    22657 ≤ (burn s 263).card := by
  refine le_trans (by decide : 22657 ≤ 1 + ∑ j ∈ range 263, baseline j) (add_up s 263 ?_)
  intro j e
  by_cases small : j < 64
  · exact start_quota s j small (fun a => prefix_five s j a (fun k g => clean k (by omega)))
  have f := over_span (s:=s) (show 64 ≤ j by omega) 3 (fun i _ k => two_more clean i (by omega))
  have g := total_bound s j
  unfold need baseline
  split_ifs <;> omega

theorem conditional105657 (clean : ∀ i < 260, ¬splitAt s i) (early : 243 ≤ high s 64) :
    105657 ≤ (burn s 945).card := by
  refine area_transfer s 260 278 166 22657 (by decide) (by decide) (by decide)
    (early263 clean early) clean ?_ ?_
  · intro t _ h p
    have late : 260 ≤ t := le_of_not_gt (fun e => clean t e h)
    have := later_height h p early (by omega)
    omega
  intro p
  have := surplus_before p (show 64 ≤ 278 by decide)
  unfold surplusH at this
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Blocks.lean**

~~~~lean file=lean/Blocks.lean
import Waves
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset Front
variable {A : Finset V} {d t L K m : ℕ} {w x y z : V} {s : Strategy}

theorem homogeneous (o : origin ∈ A) (nf : Normal A L) (lt : d+1 < L)
    (xg : x ∈ selected A d) (yo : y ∈ options A d) (xz : z ∈ nbrs x) (yz : z ∈ nbrs y)
    (fresh : z ∉ ball A d) : y ∈ selected A d := by
  have lx : d < L := by omega
  have xx : First A x d := mem_sdiff.mp xg
  obtain ⟨u,su,_⟩ := one_old nf lx xx
  have notEarly : z ∉ ball A (d+2) := by
    intro m
    have eq := unique_contact nf lx xx xz su.1 (mem_union_left _ m)
      (mem_union_left _ (balls A (by omega : d ≤ d+2) su.2))
    exact fresh (eq.symm ▸ su.2)
  refine (selected_iff o).mpr ⟨yo,?_⟩
  intro inside
  obtain ⟨p,k,a⟩ := mem_biUnion.mp (mem_sdiff.mp yo).1
  have yhit := reach_next k a inside
  have out : z ∉ A := fun e => notEarly (reach_next yhit yz e)
  have first : First A z (d+1) := ⟨due_next yhit yz out,no_peer o nf lx xx xz⟩
  exact no_peer o nf lt first (reverse_nbr xz) (obligations A (Nat.le_succ _) xx.1)

theorem eligible_of (stop : Contained (play s m)) (size : (rim (burn s m)).card ≤ K) :
    Eligible (burn s m) K := by
  refine ⟨origin_burn _ _,fun t => ⟨?_,(rim_cap (origin_burn _ _) t).trans size⟩⟩
  cases t with
  | zero => exact le_rfl
  | succ t => rw [← seen_as_due stop]; exact seen_le _ _

theorem correct_seen (o : origin ∈ A) (now : burn s t = ball A t)
    (later : burn s (t+1) = ball A (t+1)) : seen s t = due A (t+1) := by
  ext v
  rw [seen,due,now,mem_inter,mem_sdiff]
  refine and_congr_right fun x => ?_
  obtain ⟨p,e,h⟩ := mem_biUnion.mp x
  constructor
  · intro z y
    have next := reach_next e h y
    rw [← later] at next
    exact disjoint_left.mp (burn_free s _) next z
  intro out
  rw [← now] at e
  rcases spread e h with b|b
  · rw [later] at b
    exact (out (inner o _ b)).elim
  exact b

theorem closed_due {n : ℕ} (stop : Contained (play s n))
    (k : burn s n = ball A n) (l : burn s (n+1) = ball A (n+1)) :
    rim (burn s n) ⊆ due A (n+1) := by
    intro v g
    obtain ⟨off,u,p,q⟩ := mem_rim.mp g
    rw [k] at p
    refine due_next p q (fun b => off ?_)
    rw [← freeze stop (show n ≤ n+1 by omega),l]
    exact reach_next p q b

theorem realize_normal (e : Eligible A K) (L : ℕ) :
    ∃ s m, Contained (play s m) ∧ (rim (burn s m)).card ≤ K ∧
      (∀ t ≤ L, burn s t = ball A t) ∧ (∀ t < L, seen s t = due A (t+1)) := by
  let N := A.card+556+L
  obtain ⟨s,h⟩ := realize e.1 (show Fits A N from fun t _ => (e.2 t).1)
  let n := A.card+556-488
  have hn : n+1 ≤ N := by unfold n N; omega
  have k := h n (by omega)
  have l := h (n+1) hn
  have count : (burn s n).card ≤ A.card := by rw [k]; exact card_le_card (inner e.1 _)
  have stop : Contained (play s n) := saturate (A.card+556) (by omega) (by
    change (burn s n).card ≤ _
    omega)
  have small := closed_due stop k l
  refine ⟨s,n,stop,(card_le_card small).trans (e.2 _).2,?_,?_⟩
  · exact fun t w => h _ (by unfold N; omega)
  exact fun t w => correct_seen e.1 (h _ (by unfold N; omega)) (h _ (by unfold N; omega))

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**Bound.lean**

~~~~lean file=lean/Bound.lean
import CheckedBits
import OuterArea
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front

theorem unconditional201 {s : Strategy} {m : ℕ} (stop : Contained (play s m)) :
    201 ≤ (rim (burn s m)).card := sound 200 (by decide : 0 < 113) closed200 stop

theorem time201 {s : Strategy} {m : ℕ} (stop : Contained (play s m)) : 201 ≤ m :=
  (unconditional201 stop).trans (by
    have a := walls_card s m
    apply le_trans _ a
    apply card_le_card
    intro p e
    obtain ⟨notIn,q,mq,f⟩ := mem_rim.mp e
    exact (stop q mq p f).resolve_left notIn)

theorem sites4285 (s : Strategy) : 4285 ≤ (burn s 205).card := site_sharp s closed200

#print axioms unconditional201
#print axioms time201
#print axioms sites4285
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
open Finset Front Checker
variable {p : ℕ → Point} {T : ℕ}

theorem day200 (leg : Legal p)
    (stops : ∀ t, T ≤ t → infected p (t+1) = infected p t) : 200 ≤ T := by
  have := time201 (stable_implies leg T stops)
  omega

theorem day500 (test : Absent 500 37) (leg : Legal p)
    (stops : ∀ t, T ≤ t → infected p (t+1) = infected p t) : 500 ≤ T := by
  have hold := stable_implies leg T stops
  have x := guards501 test hold
  have y := card_le_card (rim_walls hold)
  have z := walls_card (readPlan p) (T+1)
  omega

theorem schedule_size (leg : Legal p) {n M : ℕ} (big : M ≤ (burn (readPlan p) n).card) :
    ∃ F : Finset Point, M ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p n := by
  refine ⟨(burn (readPlan p) n).image brick,?_,?_⟩
  · rw [card_image_of_injective _ injective]
    exact big
  intro u h
  obtain ⟨v,e,rfl⟩ := mem_image.mp h
  exact (same leg _ v).mpr e

theorem schedule4285 (leg : Legal p) :
    ∃ F : Finset Point, 4285 ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p 205 :=
  schedule_size (n:=205) leg (sites4285 _)

theorem schedule26818 (test : Absent 500 37) (leg : Legal p) :
    ∃ F : Finset Point, 26818 ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p 505 :=
  schedule_size (n:=505) leg (sites26818 _ test)

end Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
~~~~

**BoundaryTest.lean**

~~~~lean file=lean/BoundaryTest.lean
import SiteBounds
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset Deadlines
variable {s : Strategy} {m k t r : ℕ} {a b c : D}

/-- The finite assertion checked independently by simple.cpp and brick.cpp.
    A surviving prefix ends either after L rounds or just before a split
    observed in the first L rounds. All tests through its end must pass. -/
def Absent (K L : ℕ) : Prop :=
  ∀ (A : Finset V) (s : Strategy) (k : ℕ) (a b c : D),
    origin ∈ A → Fits A L → Normal A (L+1) →
    (∀ r ≤ L, burn s r = ball A r) → (∀ r < L, seen s r = due A (r+1)) →
    k ≤ L → (k = L ∨ splitAt s k) → sides a b c →
    (∀ i < k, ¬splitAt s i ∧ 3 ≤ (moves s i).card) →
    (∀ r, 0 < r → r ≤ k → settled s r a b c ∨ advancing s r a b c K ∨ deferred s r a b c K) →
    False

theorem test_prefix {K L : ℕ} (test : Absent K L) {A : Finset V}
    (o : origin ∈ A) (fits : Fits A L) (nf : Normal A (L+1))
    (playA : ∀ r ≤ L, burn s r = ball A r)
    (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) (rel : sides a b c)
    (preserved : ∀ r, 0 < r → r ≤ t →
      settled s r a b c ∨ advancing s r a b c K ∨ deferred s r a b c K) : False := by
  refine test A s (min t L) a b c o fits nf playA ?_ (min_le_right _ _) ?_ rel ?_ ?_
  · exact fun r h => correct_seen o (playA r h.le) (playA (r+1) h)
  · rcases le_total t L with h|h
    · exact .inr (by rwa [min_eq_left h])
    exact .inl (min_eq_right h)
  · exact fun i h =>
      ⟨prior i (lt_of_lt_of_le h (min_le_left _ _)),
        before_split s i (fun j e => prior j (lt_of_lt_of_le (e.trans h) (min_le_left _ _)))⟩
  exact fun r pos h => preserved r pos (h.trans (min_le_left _ _))

theorem guards501 (test : Absent 500 37) (stop : Contained (play s m)) :
    501 ≤ (rim (burn s m)).card := by
  by_contra! tiny
  obtain ⟨A,q,t,a,b,c,ok,nf,B,_,sp,prior,rel,_,passed⟩ :=
    normal_prefix (K:=500) stop (by omega) 37
  exact test_prefix test ok.1 (fun i _ => (ok.2 i).1) nf B sp prior rel passed

theorem cheap167 (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (i : D) (thin : high s t - 2*(t:ℤ) + extra s t i + 1 ≤ 167) :
    split_price s t a ≤ 1000 ∨ split_price s t b ≤ 1000 ∨ split_price s t c ≤ 1000 := by
  have late := (final_start p prior).trans (idle_bounds s t a).1
  have e := prior_surplus s t (by omega) prior i
  unfold span at e
  have time := Checker.thin_time p prior i
  have h : high s t - 2*(t:ℤ) ≤ 165 := by unfold extra at thin; omega
  have x := side_high s t p.1
  unfold split_price span
  omega

set_option maxHeartbeats 1500000 in
theorem forecast167 (p : pattern s t a b c)
    (prior : ∀ i < t, ¬splitAt s i) (pos : 0 < r) (rt : r ≤ t)
    (fee : split_price s t a ≤ 1000 ∨ split_price s t b ≤ 1000 ∨ split_price s t c ≤ 1000) :
    settled s r a b c ∨ advancing s r a b c 500 ∨ deferred s r a b c 500 := by
  rcases le_total (lastIdle s t (opp a)) r with nr|rn
  · exact Or.inl (settled_ok p prior rt nr)
  right
  have ru := rn.trans (run_order p prior).2.le
  obtain ⟨pc,pe⟩ := pending p rt
  rcases le_total (lastIdle s t b) r with vr|rv
  · left
    obtain ⟨x,y,z⟩ := price_advancing p prior rn vr
    obtain ⟨X,Y,Z⟩ := price_charged p prior rn vr _ _ _ (at_idle pos ru) pe pc
    unfold advancing
    dsimp only
    refine ⟨parity_fixed p.2.2.1 vr rt,?_⟩
    rcases fee with f|f|f
    · exact (min_le_left _ _).trans (max_le (by omega) (by omega))
    · exact (min_le_right _ _).trans ((min_le_left _ _).trans (max_le (by omega) (by omega)))
    exact (min_le_right _ _).trans ((min_le_right _ _).trans (max_le (by omega) (by omega)))
  right
  obtain ⟨x,y,z⟩ := price_deferred p prior rn _ _ _ (at_idle pos rv) pe pc
  unfold deferred
  dsimp only
  rw [← le_sub_iff_add_le']
  rcases fee with f|f|f
  · exact (min_le_right _ _).trans ((min_le_left _ _).trans (by omega))
  · exact (min_le_left _ _).trans (by omega)
  exact (min_le_right _ _).trans ((min_le_right _ _).trans (by omega))

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Brick.lean**

~~~~lean file=lean/Brick.lean
import Area
/- Brick-wall definitions from left-to-solve-biology PR #35, without its conjecture. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn

/-- The vertices of the hexagonal grid: the points of the integer lattice. -/
abbrev Point : Type := ℤ × ℤ

/-- The adjacency relation of the hexagonal grid in its brick-wall representation: horizontal
edges `(i, j)`--`(i + 1, j)` for every `(i, j)`, and vertical edges `(i, j)`--`(i, j + 1)` for
`i + j` even. The relation is symmetric, and every vertex has three neighbours. -/
def Adj (u v : Point) : Prop :=
  (v.1 = u.1 + 1 ∧ v.2 = u.2) ∨ (v.1 = u.1 - 1 ∧ v.2 = u.2) ∨
    (Even (u.1 + u.2) ∧ v.1 = u.1 ∧ v.2 = u.2 + 1) ∨
      (Even (v.1 + v.2) ∧ u.1 = v.1 ∧ u.2 = v.2 + 1)

/-- The vertex where the infection starts. -/
def start : Point := (0, 0)

/-- The vertices vaccinated on the first `t` turns (turns `0` to `t - 1`), for a schedule `p`. -/
def vaccinated (p : ℕ → Point) (t : ℕ) : Set Point := {v : Point | ∃ s : ℕ, s < t ∧ p s = v}

/-- The infected set at the start of turn `t`: the infection starts at `start` and, on each turn,
the vertex vaccinated on that turn is protected before the infection spreads to every unprotected
neighbour of an infected vertex. -/
def infected (p : ℕ → Point) : ℕ → Set Point
  | 0 => {start}
  | (t + 1) =>
    (infected p t ∪ {w : Point | ∃ v : Point, v ∈ infected p t ∧ Adj v w}) \ vaccinated p (t + 1)

/-- A schedule `p` wins if it only vaccinates uninfected vertices and the infected set is constant
from some turn on (the infection has stopped spreading). -/
def Wins (p : ℕ → Point) : Prop :=
  (∀ t : ℕ, p t ∉ infected p t) ∧
    ∃ T : ℕ, ∀ t : ℕ, T ≤ t → infected p (t + 1) = infected p t

/-- The hexagonal grid is `1`-containable: some schedule wins. -/
def OneContainable : Prop := ∃ p : ℕ → Point, Wins p

namespace Bridge
open Finset

def brick (x : V) : Point := (x.1-x.2.1, x.1+x.2.1+x.2.2.val)
def cell (p : Point) : V :=
  ((p.1+p.2)/2, (p.2-p.1)/2, ⟨((p.1+p.2)%2).toNat, by omega⟩)

@[simp] theorem brick_cell (p : Point) : brick (cell p) = p := by
  rcases p with ⟨x,y⟩
  simp only [cell,brick,Prod.mk.injEq]
  omega

@[simp] theorem cell_brick (x : V) : cell (brick x) = x := by
  rcases x with ⟨i,j,e⟩
  simp only [cell,brick,Prod.mk.injEq,Fin.ext_iff]
  omega

theorem injective : Function.Injective brick :=
  Function.LeftInverse.injective cell_brick

theorem neighbour (x y : V) : Adj (brick x) (brick y) ↔ y ∈ nbrs x := by
  rcases x with ⟨i,j,e⟩
  rcases y with ⟨k,l,f⟩
  fin_cases e <;> fin_cases f <;>
    simp [Adj,brick,nbrs,Int.even_iff] <;> omega

theorem cover {s : Strategy} {p : ℕ → Point}
    (tracks : ∀ t v, v ∈ walls s t → brick v ∈ vaccinated p t)
    (t : ℕ) (v : V) (h : brick v ∈ infected p t) : v ∈ burn s t := by
  induction t generalizing v with
  | zero =>
    have eq := injective (show brick v = brick origin from h)
    exact eq.symm ▸ origin_burn s 0
  | succ t ih =>
    rw [infected] at h
    rcases h with ⟨h,n⟩
    rcases h with e|⟨u,z,a⟩
    · exact burn_mono s (Nat.le_succ t) (ih _ e)
    have b : cell u ∈ burn s t := ih _ (by simpa using z)
    have d : v ∈ nbrs (cell u) := (neighbour _ _).mp (by simpa using a)
    exact (spread b d).resolve_right (fun j => n (tracks (t+1) v j))

end Bridge
end Bio.hexagonal_grid_firefighter_one_per_turn
~~~~

**Budget.lean**

~~~~lean file=lean/Budget.lean
import Alternatives
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t m r : ℕ} {a b c : D}

/-- Four constraints on a split, with rounding constants kept uniform. -/
theorem four_fees (p : pattern s t a b c) :
    H s t a + H s t b + H s t (opp b) + baseH s t (opp a) + 1 ≤ 2*(t:ℤ) ∧
    2*H s t (opp a) + H s t c + baseH s t a + baseH s t b ≤ 2*(t:ℤ) ∧
    H s t c + H s t (opp c) + H s t (opp b) + baseH s t (opp a) +
       baseH s t a + baseH s t b + 1 ≤ 2*(t:ℤ) ∧
    2*H s t b - H s t a + H s t c + H s t (opp b) + baseH s t (opp a) +
       baseH s t a ≤ 2*(t:ℤ) + 1 := by
  have A := (three_bills p).1
  have B := (combined_bills p).1
  have C := (split_accounts p).2.2.1
  have E := (height_bills p).2
  obtain ⟨e₁,e₂,e₃,e₄,e₅,sg⟩ := sign_pattern p.1
  have x := offset_cap a t
  have a₀ := lower_bill s t a
  have b₀ := lower_bill s t b
  have d₀ := lower_bill s t (opp a)
  have c₀ := bonus_upper s t c
  have e₀ := bonus_upper s t (opp b)
  have f₀ := bonus_upper s t (opp c)
  exact ⟨A,by omega,by omega,by omega⟩

noncomputable abbrev split_price (s : Strategy) (t : ℕ) (i : D) :=
  5*high s t + span s t i + 16 - 10*(t:ℤ)

theorem three_prices (stop : Contained (play s m)) (p : pattern s t a b c)
    (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k) :
    split_price s t a ≤ 2*((rim (burn s m)).card:ℤ) ∨
    split_price s t b ≤ 2*((rim (burn s m)).card:ℤ) ∨
    split_price s t c ≤ 2*((rim (burn s m)).card:ℤ) := by
  obtain ⟨i,_,sm⟩ := exists_min_image univ (span s t) univ_nonempty
  have late := (first_split_bounds sp prior).1
  have res := reserve_five s i (show 4 ≤ t by omega) prior
  let u := (high s t + span s t i - 2*(t:ℤ)+3).toNat / 2
  obtain ⟨n,d,_,_,e,v⟩ := later_single stop sp prior (show t+2 ≤ u by unfold u; omega)
    (by intro j; have z := sm j (mem_univ _); unfold u; omega)
  have bill : split_price s t i ≤ 2*((rim (burn s m)).card:ℤ) := by
    unfold split_price
    unfold u at v
    omega
  have rev (j : D) : split_price s t (opp j) = split_price s t j := by
    unfold split_price span
    rw [(opp_facts j).2,add_comm (H s t (opp j))]
  have all : i = a ∨ i = b ∨ i = c ∨ i = opp a ∨ i = opp b ∨ i = opp c := by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> fin_cases i <;> decide
  rcases all with rfl|rfl|rfl|rfl|rfl|rfl
  · exact .inl bill
  · exact .inr (.inl bill)
  · exact .inr (.inr bill)
  · exact .inl ((rev _).symm.le.trans bill)
  · exact .inr (.inl ((rev _).symm.le.trans bill))
  · exact .inr (.inr ((rev _).symm.le.trans bill))

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Burst.lean**

~~~~lean file=lean/Burst.lean
import Economy
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u n q b : ℕ}

def Growing (s : Strategy) (u : ℕ) : Prop :=
  ∀ j ≤ u, 4 ≤ j → 3*(j:ℤ)+5 ≤ high s j

def Ready (s : Strategy) (q u : ℕ) : Prop :=
  Growing s u ∧ 2*(u:ℤ)+2*(q:ℤ)-1 ≤ high s u ∧ ∀ i, 4*(u:ℤ) ≤ high s u + span s u i + 1

/-- If an axis loses its final unit of transverse surplus, both of its
    endpoints must have moved, so the axis has even width. -/
theorem even_reserve (initial : balanced s t) (gain : high s t + 3*(n:ℤ) ≤ high s (t+n))
    (fund : ∀ i, (n:ℤ) ≤ extra s t i + 1) (even : high s (t+n) % 2 = 0) :
    balanced s (t+n) := by
  cases n with
  | zero => exact initial
  | succ n =>
    intro i
    have f := fund i
    have x := rate_from s i (show t ≤ t+n by omega)
    have y := rate_from s (opp i) (show t ≤ t+n by omega)
    have p := height_change s (t+n) i
    have q := height_change s (t+n) (opp i)
    unfold span
    unfold extra at f
    by_contra! bad
    rw [show t+n.succ=t+n+1 by omega] at bad gain even
    have l := move_parity (show active s (t+n) i by unfold active; omega)
    have r := move_parity (show active s (t+n) (opp i) by unfold active; omega)
    omega

theorem gather (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) (early : t ≤ b)
    (soon : 3*(t:ℤ)+2*(q:ℤ)-1 ≤ high s t + b)
    (big : ∀ i, 2*(q:ℤ)-2 ≤ high s t - 2*(t:ℤ) + extra s t i + 1) :
    ∃ u, t ≤ u ∧ u ≤ b ∧ Ready s q u ∧
      3*(t:ℤ)+2*(q:ℤ)-2 ≤ high s t + u := by
  have start := (first_split_bounds sp prior).1
  have old : Growing s t := fun j le hj =>
    prefix_five s j hj (fun k h => prior k (h.trans_le le))
  have ht := old t le_rfl (by omega)
  by_cases enough : 2*(t:ℤ)+2*(q:ℤ)-1 ≤ high s t
  · refine ⟨t,le_rfl,early,⟨old,enough,?_⟩,by omega⟩
    intro d
    have := reserve_five s d (by omega : 4 ≤ t) prior
    omega
  let n := (2*(t:ℤ)+2*(q:ℤ)-2-high s t).toNat
  have ne : (n:ℤ) = 2*(t:ℤ)+2*(q:ℤ)-2-high s t := by unfold n; omega
  have fund (i : D) : (n:ℤ) ≤ extra s t i + 1 := by have := big i; omega
  have y := reserve_gain s t n fund
  have bigger : Growing s (t+n) := by
    intro j le g
    rcases le_total j t with w|w
    · exact old j w g
    have step := reserve_gain s t (j-t) (by intro i; have := fund i; omega)
    rw [Nat.add_sub_of_le w] at step
    omega
  have bonus (i : D) : 4*((t+n:ℕ):ℤ) ≤ high s (t+n) + span s (t+n) i := by
    have z := reserve_start (by omega : 0 < t) prior fund i
    have w := span_mono s i (show t ≤ t+n by omega)
    omega
  by_cases win : 2*((t+n:ℕ):ℤ)+2*(q:ℤ)-1 ≤ high s (t+n)
  · exact ⟨t+n,by omega,by omega,⟨bigger,win,fun i => by have := bonus i; omega⟩,by omega⟩
  have begin' : balanced s t := by
    intro i
    have := prior_surplus s t (by omega) prior i
    omega
  have many := weak_many (even_reserve begin' y fund (by omega))
  have step := high_step s (t+n)
  refine ⟨t+n+1,by omega,by omega,⟨?_,by omega,?_⟩,by omega⟩
  · intro j e g
    rcases le_or_gt j (t+n) with le|le
    · exact bigger j le g
    rw [show j=t+n+1 by omega]
    omega
  intro i
  have z := bonus i
  have w := span_mono s i (show t+n ≤ t+n+1 by omega)
  omega

theorem widen (five : 5 ≤ q) (pos : q ≤ b) (r : Ready s q u) (late : u ≤ b) :
    ∃ j, u ≤ j ∧ q ≤ j ∧ j ≤ b ∧ Ready s q j := by
  by_cases done : q ≤ u
  · exact ⟨u,le_rfl,done,late,r⟩
  have next : ∀ j, u ≤ j → j ≤ q → Ready s q j := by
    intro j h
    induction j,h using Nat.le_induction with
    | base => exact fun _ => r
    | succ k _ ih =>
      intro le
      obtain ⟨old,hi,_⟩ := ih (by omega)
      have safe : balanced s k := by
        intro d
        have x := height_rate s k d
        have y := height_rate s k (opp d)
        unfold span
        omega
      have many := weak_many safe
      have step := high_step s k
      refine ⟨?_,by omega,?_⟩
      · intro i e g
        rcases le_or_gt i k with b|b
        · exact old i b g
        rw [show i=k+1 by omega]
        omega
      intro d
      have lo : 0 ≤ span s (k+1) d := add_nonneg (h_lo _ _ _) (h_lo _ _ _)
      omega
  exact ⟨q,by omega,le_rfl,pos,next q (by omega) le_rfl⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Busy.lean**

~~~~lean file=lean/Busy.lean
import Advance

/- Three projections of the same split, one per possible minimum width.
   Only linear combinations of the previously proved estimates are used. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
variable {s : Strategy} {t r : ℕ} {a b c : D}
set_option maxHeartbeats 3000000 in
theorem price_charged (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (rn : r ≤ lastIdle s t (opp a)) (vr : lastIdle s t b ≤ r)
    (qa qe qc : ℤ) (pa : qa ≤ baseH s t a)
    (pe : qe ≤ H s t (opp b)) (pc : qc ≤ H s t c) :
    10 -46*(r:ℤ) +6*H s r a +35*H s r b
      +5*H s r (opp c) +24*H s r (opp a) +5*H s r (opp b) +5*H s r c
      +6*qa +18*qe +12*qc ≤ split_price s t a ∧
    11 -44*(r:ℤ) +5*H s r a +34*H s r b
      +5*H s r (opp c) +22*H s r (opp a) +5*H s r (opp b) +5*H s r c
      +6*qa +18*qe +11*qc ≤ split_price s t b ∧
    11 -44*(r:ℤ) +5*H s r a +33*H s r b
      +6*H s r (opp c) +22*H s r (opp a) +6*H s r (opp b) +6*H s r c
      +6*qa +16*qe +11*qc ≤ split_price s t c := by
  obtain ⟨vn,lt⟩ := run_order p prior
  have nu := lt.le
  have ut := (idle_bounds s t a).1
  have nt := nu.trans ut
  have cn : ∀ i < lastIdle s t (opp a), ¬splitAt s i :=
    fun i h => prior i (h.trans_le nt)
  have cu : ∀ i < lastIdle s t a, ¬splitAt s i :=
    fun i h => prior i (h.trans_le ut)
  have z0 := reserve_span s a rn cn
  have z1 := reserve_span s c rn cn
  have z2 := height_mono s (opp a) rn
  have z3 := height_mono s (opp b) rn
  have z4 := reserve_span s a nu cu
  have z5 := reserve_span s b nu cu
  have z6 := reserve_span s c nu cu
  have z7 := other_axes s a ut prior
  have z8 := (four_fees p).1
  have z9 := (four_fees p).2.2.2
  have z10 := pe
  have z11 := pc
  have z12 := pa
  have z13 := height_run rn (fun i l h => (idle_bounds s t b).2.2 i (vr.trans l) (h.trans_le nt))
  have z14 := uninterrupted (vn.le.trans nu) ut
  have z15 := height_run nu (fun i l h => (idle_bounds s t b).2.2 i (vn.le.trans l) (h.trans_le ut))
  have z16 := uninterrupted nu ut
  simp only [split_price, span, baseH] at z0 z1 z2 z3 z4 z5 z6 z7 z8 z9 z10 z11 z12 z13 z14 z15 z16 ⊢
  refine ⟨?_,?_,?_⟩
  · linarith only [z2, z3, z0, z1, z4, z5, z6, z7, z13, z15, z14, z16, z8, z9, z12, z10, z11, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]
  · linarith only [z2, z3, z0, z1, z4, z5, z6, z7, z13, z15, z14, z16, z8, z9, z12, z10, z11, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]
  · linarith only [z2, z3, z0, z1, z4, z5, z6, z7, z13, z15, z14, z16, z8, z9, z12, z10, z11, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Calendar.lean**

~~~~lean file=lean/Calendar.lean
import GrowthProof

/-!
On the last runs of directions at the first split.
The rules and moving-front estimates are imported from jamesl34j's
SplitProof (PR 1281) and GrowthProof (desk 20300). These supplement
the statement of gabriellignelli (PR 81). No search tables are assumed.
-/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r m n : ℕ} {a b c d : D}

/-- Number of the most recent stationary turn through time t, or zero. -/
noncomputable def lastIdle (s : Strategy) (t : ℕ) (d : D) : ℕ := by
  classical
  exact if ∀ k < t, active s k d then 0 else pause s t d + 1

theorem idle_bounds (s : Strategy) (t : ℕ) (d : D) :
    lastIdle s t d ≤ t ∧ M s (lastIdle s t d) d = paid s t d ∧
      ∀ k, lastIdle s t d ≤ k → k < t → active s k d := by
  classical
  have below (k : ℕ) (lt : k < t) (e : ¬active s k d) : k ≤ pause s t d :=
    le_max' _ k (mem_insert_of_mem (mem_filter.mpr ⟨mem_range.mpr lt,e⟩))
  unfold lastIdle paid
  split
  · rename_i all
    have z : pause s t d = 0 := by
      rcases pause_cases s t d with h|⟨x,y⟩
      · exact h
      exact False.elim (y (all _ x))
    rw [z]
    exact ⟨Nat.zero_le _,rfl,fun k _ l => all k l⟩
  · rename_i miss
    push Not at miss
    obtain ⟨k,kt,e⟩ := miss
    have h : pause s t d < t ∧ ¬active s (pause s t d) d := by
      rcases pause_cases s t d with z|yes
      · have u := below k kt e
        rw [show pause s t d = k by omega]
        exact ⟨kt,e⟩
      exact yes
    refine ⟨h.1, stationary h.2, ?_⟩
    intro j low bound
    by_contra wrong
    have := below j bound wrong
    omega

theorem uninterrupted (st : lastIdle s t d ≤ r) (rt : r ≤ t) :
    H s t d + r = H s r d + t :=
  height_run rt (fun k kr kt => (idle_bounds s t d).2.2 k (st.trans kr) kt)

theorem height_mono (s : Strategy) (d : D) (le : r ≤ t) : H s r d ≤ H s t d :=
  peak_mono _ _ le

theorem other_axes (s : Strategy) (d : D) (le : r ≤ t)
    (prior : ∀ k < t, ¬splitAt s k) :
    high s r - H s r d - H s r (opp d) + 2*(t:ℤ) ≤
      high s t - H s t d - H s t (opp d) + 2*(r:ℤ) := by
  induction t,le using Nat.le_induction with
  | base => exact le_rfl
  | succ k _ ih =>
    have pre : ∀ j < k, ¬splitAt s j := fun j e => prior j (by omega)
    have x := ih pre
    have y := track_step s k d (before_split s k pre) (prior k (by omega))
    change high s r - H s r d - H s r (opp d) + 2*((k+1:ℕ):ℤ) ≤
      high s (k+1) - H s (k+1) d - H s (k+1) (opp d) + 2*(r:ℤ)
    omega

theorem four_before (s : Strategy) (d : D)
    (prior : ∀ k < t, ¬splitAt s k) :
    2*(t:ℤ) ≤ high s t - H s t d - H s t (opp d) ∧
    (0 < t → 2*(t:ℤ) + 1 ≤ high s t - H s t d - H s t (opp d)) := by
  rcases Nat.eq_zero_or_pos t with eq|pos
  · subst t
    have z (i : D) : H s 0 i = 0 := (peak_zero _ s).trans (origin_val i).2
    have q : high s 0 = 0 := sum_eq_zero fun i _ => z i
    rw [q,z,z]
    omega
  have u := other_axes s d (show 1 ≤ t from pos) prior
  have l := first_high s
  have x := height_rate s 1 d
  have y := height_rate s 1 (opp d)
  omega

theorem corner (s : Strategy) (n : ℕ) (adj : sides a b c) :
    H s n (opp b) ≤ H s n (opp a) + H s n c + bonus c := by
  have rel (v : V) : height (opp b) v = height (opp a) v + 2*value c v := by
    have e : opp b = left (opp a) ∧ opp c = right (opp a) ∨
        opp b = right (opp a) ∧ opp c = left (opp a) := by
      rcases adj with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
    rcases e with ⟨x,y⟩|⟨x,y⟩
    · rw [x,(adjacent_rel (opp a) v).1,← y,flip]
      omega
    rw [x,(adjacent_rel (opp a) v).2,← y,flip]
    omega
  apply peak_le
  intro v e
  rw [rel]
  have z := short_step s n c
  change 2*M s n c - bonus c ≤ H s n c at z
  have h : height (opp a) v ≤ H s n (opp a) := peak_lb _ e
  have w : value c v ≤ M s n c := peak_lb _ e
  omega
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Certificate.lean**

~~~~lean file=lean/Certificate.lean
import Horizon
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset Front
variable {s : Strategy} {A : Finset V} {k m n : ℕ}

theorem rim_cap (o : origin ∈ A) (t : ℕ) : (due A t).card ≤ (rim A).card := by
  apply card_le_card
  intro v w
  cases t with
  | zero => exact (notMem_empty _ w).elim
  | succ t =>
    obtain ⟨x,y⟩ := mem_sdiff.mp w
    obtain ⟨u,e,a⟩ := mem_biUnion.mp x
    exact mem_rim.mpr ⟨y,u,inner o t e,a⟩

/-- Executable finite certificate for exactly the proposed final burnt set.
    The last tested deadline is min(card A - 488, card (rim A) - 1). -/
def check (A : Finset V) : Bool :=
  @decide (origin ∈ A ∧ 556 ≤ A.card ∧ 65 ≤ (rim A).card ∧
    ball A (A.card-488) = A ∧
    ∀ t ∈ range (min (A.card-487) (rim A).card), (due A t).card ≤ t) (by infer_instance)

theorem exact_set (A : Finset V) :
    check A = true ↔ ∃ (s : Strategy) (m : ℕ), Contained (play s m) ∧ burn s m = A := by
  rw [check,decide_eq_true_eq]
  constructor
  · rintro ⟨o,big,_,eq,hit⟩
    have cap : Fits A (A.card-488) := by
      intro t ht
      by_cases c : (rim A).card ≤ t
      · exact (rim_cap o t).trans c
      exact hit t (mem_range.mpr (by omega))
    obtain ⟨s,x⟩ := realize o cap
    have last := (x _ le_rfl).trans eq
    exact ⟨s,A.card-488,saturate _ big (by rw [last]),last⟩
  rintro ⟨s,m,stop,rfl⟩
  obtain ⟨big,last⟩ := early stop
  refine ⟨origin_burn s m,big,unconditional65 stop,?_,?_⟩
  · have core := inside_game s (le_refl ((burn s m).card - 488))
    rwa [last] at core
  intro t ht
  have b := mem_range.mp ht
  have x := necessary s (show t ≤ (burn s m).card - 488 by omega)
  rwa [last] at x

theorem certificate_iff : OneContainable ↔ ∃ A, check A = true := by
  rw [Bridge.models]
  constructor
  · rintro ⟨s,m,h⟩
    exact ⟨burn s m,(exact_set _).mpr ⟨s,m,h,rfl⟩⟩
  rintro ⟨A,e⟩
  obtain ⟨s,m,h,_⟩ := (exact_set A).mp e
  exact ⟨s,m,h⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**CheckedBits.lean**

~~~~lean file=lean/CheckedBits.lean
import Validation
import Part000
import Part001
import Part002
import Part003
import Part004
import Part005
import Part006
import Part007
import Part008
import Part009
import Part010
import Part011
import Part012
import Part013
import Part014
import Part015
import Part016
import Part017
import Part018
import Part019
import Part020
import Part021
import Part022
import Part023
import Part024
import Part025
import Part026
import Part027
import Part028
import Part029
import Part030
import Part031
import Part032
import Part033
import Part034
import Part035
import Part036
import Part037
import Part038
import Part039
import Part040
import Part041
import Part042
import Part043
import Part044
import Part045
import Part046
import Part047
import Part048
import Part049
import Part050
import Part051
import Part052
import Part053
import Part054
import Part055
import Part056
import Part057
import Part058
import Part059
import Part060
import Part061
import Part062
import Part063
import Part064
import Part065
import Part066
import Part067
import Part068
import Part069
import Part070
import Part071
import Part072
import Part073
import Part074
import Part075
import Part076
import Part077
import Part078
import Part079
import Part080
import Part081
import Part082
import Part083
import Part084
import Part085
import Part086
import Part087
import Part088
import Part089
import Part090
import Part091
import Part092
import Part093
import Part094
import Part095
import Part096
import Part097
import Part098
import Part099
import Part100
import Part101
import Part102
import Part103
import Part104
import Part105
import Part106
import Part107
import Part108
import Part109
import Part110
import Part111
import Part112

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 3000000 in
theorem closed200 : ∀ r : Fin 113, certify 200 113 r.val = true := by
  intro r
  fin_cases r
  · exact part000
  · exact part001
  · exact part002
  · exact part003
  · exact part004
  · exact part005
  · exact part006
  · exact part007
  · exact part008
  · exact part009
  · exact part010
  · exact part011
  · exact part012
  · exact part013
  · exact part014
  · exact part015
  · exact part016
  · exact part017
  · exact part018
  · exact part019
  · exact part020
  · exact part021
  · exact part022
  · exact part023
  · exact part024
  · exact part025
  · exact part026
  · exact part027
  · exact part028
  · exact part029
  · exact part030
  · exact part031
  · exact part032
  · exact part033
  · exact part034
  · exact part035
  · exact part036
  · exact part037
  · exact part038
  · exact part039
  · exact part040
  · exact part041
  · exact part042
  · exact part043
  · exact part044
  · exact part045
  · exact part046
  · exact part047
  · exact part048
  · exact part049
  · exact part050
  · exact part051
  · exact part052
  · exact part053
  · exact part054
  · exact part055
  · exact part056
  · exact part057
  · exact part058
  · exact part059
  · exact part060
  · exact part061
  · exact part062
  · exact part063
  · exact part064
  · exact part065
  · exact part066
  · exact part067
  · exact part068
  · exact part069
  · exact part070
  · exact part071
  · exact part072
  · exact part073
  · exact part074
  · exact part075
  · exact part076
  · exact part077
  · exact part078
  · exact part079
  · exact part080
  · exact part081
  · exact part082
  · exact part083
  · exact part084
  · exact part085
  · exact part086
  · exact part087
  · exact part088
  · exact part089
  · exact part090
  · exact part091
  · exact part092
  · exact part093
  · exact part094
  · exact part095
  · exact part096
  · exact part097
  · exact part098
  · exact part099
  · exact part100
  · exact part101
  · exact part102
  · exact part103
  · exact part104
  · exact part105
  · exact part106
  · exact part107
  · exact part108
  · exact part109
  · exact part110
  · exact part111
  · exact part112

#print axioms closed200
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**CombinedCost.lean**

~~~~lean file=lean/CombinedCost.lean
import Coupled

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r n u m : ℕ} {a b c d : D}

theorem coupled_price (stop : Contained (play s m)) (p : pattern s t a b c)
    (prior : ∀ j < t, ¬splitAt s j) (hi : r ≤ lastIdle s t a)
    (κ W : ℤ) (h₁ : κ ≤ bonus_width s r b - 1) (h₂ : κ ≤ 2*surplusH s r - r)
    (hw : ∀ i, W ≤ bonus_width s r i) :
    4*(((t:ℤ) + surplusH s r + κ + 3)/2) + (2*(t:ℤ) + κ + W + 2)/2 + 1 ≤
      ((rim (burn s m)).card:ℤ) := by
  obtain ⟨d,_,low⟩ := exists_min_image univ (span s t) univ_nonempty
  obtain ⟨i,_,minE⟩ := exists_min_image univ (extra s t) univ_nonempty
  have u := (idle_bounds s t a).1
  have v := final_start p prior
  have e := prior_surplus s t (by omega) prior i
  unfold span at e
  let n := (extra s t i + 1).toNat
  have en : (n:ℤ) = extra s t i + 1 := by unfold n extra; omega
  have fund (j : D) : (n:ℤ) ≤ extra s t j + 1 := by
    have := minE j (mem_univ _)
    omega
  have f := transverse_floor stop (by omega : 0 < t) prior fund d (fun j => low j (mem_univ j))
  obtain ⟨x,y⟩ := coupled p prior hi i d κ h₁ h₂
  have z := hw d
  unfold surplusH at *
  omega

theorem unconditional66 (stop : Contained (play s m)) :
    66 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  obtain ⟨a,b,c,p⟩ := orient sp
  have late := (first_split_bounds sp prior).1
  have clean : ∀ j < 4, ¬splitAt s j := fun j h => prior j (by omega)
  have fw (i : D) : 5 ≤ bonus_width s 4 i := by
    have := reserve_five s i (by decide : 4 ≤ 4) clean
    unfold bonus_width
    omega
  have ht : 5 ≤ surplusH s 4 := by
    have := fourth_high s clean
    unfold surplusH
    omega
  have x := coupled_price stop p prior (final_start p prior) 4 5 (by have := fw b; omega)
    (by omega) fw
  omega

theorem conditional993 (stop : Contained (play s m))
    (clean : ∀ i < 260, ¬splitAt s i) (early : 243 ≤ high s 64) :
    993 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have late : 260 ≤ t := le_of_not_gt (fun h => clean t h sp)
  obtain ⟨a,b,c,p⟩ := orient sp
  have fw (i : D) : 36 ≤ bonus_width s 64 i := by
    have := reserve64 early le_rfl (fun j h => prior j (by omega)) i
    unfold bonus_width
    omega
  have ht : 51 ≤ surplusH s 64 := by unfold surplusH; omega
  rcases le_total 64 (lastIdle s t a) with h|h
  · have x := coupled_price stop p prior h 35 36 (by have := fw b; omega) (by omega) fw
    omega
  have x := four_during p prior h (by omega)
  have y := split_cost stop sp prior
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Coupled.lean**

~~~~lean file=lean/Coupled.lean
import Slack

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r n u m : ℕ} {a b c d : D}

theorem side_cases (p : pattern s t a b c) (i : D) :
    ∃ j, (j=a ∨ j=b ∨ j=c) ∧ span s t i = span s t j := by
  have all : i = a ∨ i = b ∨ i = c ∨ i = opp a ∨ i = opp b ∨ i = opp c := by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> fin_cases i <;> decide
  have rev (x : D) : span s t (opp x) = span s t x := by
    unfold span
    rw [(opp_facts x).2,add_comm]
  rcases all with rfl|rfl|rfl|rfl|rfl|rfl
  · exact ⟨i,.inl rfl,rfl⟩
  · exact ⟨i,.inr (.inl rfl),rfl⟩
  · exact ⟨i,.inr (.inr rfl),rfl⟩
  · exact ⟨a,.inl rfl,rev _⟩
  · exact ⟨b,.inr (.inl rfl),rev _⟩
  exact ⟨c,.inr (.inr rfl),rev _⟩

theorem joint_gain (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (hi : r ≤ lastIdle s t a) (i : D) :
    min (bonus_width s r b - 1) (2*surplusH s r - r) + rear s t a b ≤
      (t:ℤ) - lastIdle s t a + extra s t i := by
  obtain ⟨d,e,f⟩ := side_cases p i
  have coinc : extra s t i = extra s t d := by
    unfold span at f
    unfold extra
    omega
  rw [coinc]
  rcases e with g|h|w
  · rcases le_total r (lastIdle s t (opp a)) with x|x
    · have q := loss_bound p prior le_rfl (run_order p prior).2.le (Or.inl g)
      have nt := (idle_bounds s t (opp a)).1
      have l := reserve_span s b x (fun j e => prior j (e.trans_le nt))
      unfold bonus_width at *
      omega
    have q := loss_bound p prior x hi (Or.inl g)
    have l := small_transverse p x hi
    unfold extra at l
    unfold bonus_width surplusH span at *
    omega
  · rcases le_total r (lastIdle s t (opp a)) with x|x
    · have q := loss_bound p prior le_rfl (run_order p prior).2.le (Or.inr h)
      have nt := (idle_bounds s t (opp a)).1
      have l := reserve_span s b x (fun j e => prior j (e.trans_le nt))
      unfold bonus_width at *
      omega
    have q := loss_bound p prior x hi (Or.inr h)
    have l := small_transverse p x hi
    unfold extra at l
    unfold bonus_width surplusH span at *
    omega
  rw [w]
  have q := gain_c p prior
  have v := final_run_window p prior hi
  unfold bonus_width
  omega

theorem rear_span (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (i : D) :
    span s (lastIdle s t a) i + t ≤ span s t i + lastIdle s t a + rear s t a b := by
  obtain ⟨vn,nu⟩ := run_order p prior
  have ut := (idle_bounds s t a).1
  have a₁ := idle_run s t a
  have b₁ := uninterrupted (vn.trans nu).le ut
  have d₁ := uninterrupted nu.le ut
  have y := height_mono s (opp b) ut
  have w := other_axes s a ut prior
  rw [side_high s t p.1,side_high s _ p.1] at w
  unfold baseH at a₁
  unfold rear span
  rcases (show i = a ∨ i = b ∨ i = c ∨ i = opp a ∨ i = opp b ∨ i = opp c from by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> fin_cases i <;> decide)
     with rfl|rfl|rfl|rfl|rfl|rfl <;> try rw [(opp_facts _).2]
  all_goals omega


theorem coupled (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (hi : r ≤ lastIdle s t a) (i d : D) (κ : ℤ)
    (h₁ : κ ≤ bonus_width s r b - 1) (h₂ : κ ≤ 2*surplusH s r - r) :
    surplusH s r + κ ≤ surplusH s t + extra s t i ∧
    (t:ℤ) + κ + bonus_width s r d ≤ surplusH s t + extra s t i + span s t d := by
  have ut := (idle_bounds s t a).1
  have small : ∀ j < lastIdle s t a, ¬splitAt s j := fun j e => prior j (e.trans_le ut)
  have a₁ := joint_gain p prior hi i
  have a₂ := rear_span p prior d
  have a₃ : 0 ≤ rear s t a b := sub_nonneg.mpr (height_mono s (opp b) ut)
  have a₄ := surplus_before small hi
  have a₅ := reserve_span s d hi small
  have a₆ := final_run_bound p prior
  unfold surplusH bonus_width at *
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Deadlines.lean**

~~~~lean file=lean/Deadlines.lean
import Equivalence

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset
variable {A : Finset V} {m n t : ℕ} {u v : V} {s : Strategy}

/-- Sites reachable from the origin in A in at most t edges. -/
def ball (A : Finset V) : ℕ → Finset V
  | 0 => {origin}
  | t+1 => ball A t ∪ ((ball A t).biUnion nbrs ∩ A)

/-- All exterior sites at which a protection would be needed by time t
    to make the fire follow exactly the induced graph on A. -/
def due (A : Finset V) : ℕ → Finset V
  | 0 => ∅
  | t+1 => (ball A t).biUnion nbrs \ A

theorem balls (A : Finset V) : Monotone (ball A) := by
  apply monotone_nat_of_le_succ
  intro i
  rw [ball]
  exact subset_union_left

theorem inner (o : origin ∈ A) (t : ℕ) : ball A t ⊆ A := by
  induction t with
  | zero => exact singleton_subset_iff.mpr o
  | succ t h => rw [ball]; exact union_subset h inter_subset_right

theorem obligations (A : Finset V) : Monotone (due A) := by
  apply monotone_nat_of_le_succ
  intro t v e
  cases t with
  | zero => exact (notMem_empty _ e).elim
  | succ i =>
    rw [due] at e ⊢
    obtain ⟨q,a⟩ := mem_sdiff.mp e
    obtain ⟨u,w,z⟩ := mem_biUnion.mp q
    exact mem_sdiff.mpr ⟨mem_biUnion.mpr ⟨u,balls A (Nat.le_succ i) w,z⟩,a⟩

theorem outside (h : v ∈ due A t) : v ∉ A := by
  cases t with
  | zero => exact (notMem_empty _ h).elim
  | succ t => exact (mem_sdiff.mp h).2

/-- No site already in the eventual burn set could have been protected. -/
theorem inside_game (s : Strategy) (h : t ≤ n) :
    ball (burn s n) t = burn s t := by
  induction t with
  | zero => rfl
  | succ t ih =>
    rw [ball,ih (by omega)]
    apply Subset.antisymm
    · intro v e
      rcases mem_union.mp e with old|q
      · exact burn_mono s (Nat.le_succ t) old
      obtain ⟨x,y⟩ := mem_inter.mp q
      obtain ⟨u,w,a⟩ := mem_biUnion.mp x
      exact (spread w a).resolve_right (fun j =>
        disjoint_left.mp (burn_free s n) y (walls_mono s h j))
    intro v a
    have latest := burn_mono s h a
    rw [burn_step] at a
    rcases mem_union.mp a with x|x
    · exact mem_union_left _ x
    exact mem_union_right _ (mem_inter.mpr ⟨(mem_sdiff.mp x).1,latest⟩)

theorem necessary (s : Strategy) (h : t ≤ n) : (due (burn s n) t).card ≤ t := by
  cases t with
  | zero => exact le_rfl
  | succ i =>
    refine le_trans (card_le_card ?_) (walls_card s (i+1))
    intro v z
    rw [due,inside_game s (by omega : i ≤ n)] at z
    obtain ⟨x,y⟩ := mem_sdiff.mp z
    obtain ⟨u,w,a⟩ := mem_biUnion.mp x
    exact (spread w a).resolve_left (fun e => y (burn_mono s h e))

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**Debit.lean**

~~~~lean file=lean/Debit.lean
import Packed
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset
variable {A B : Finset V} {x y i j k : ℕ} {p q : V}

theorem pin_spec (ne : x ≠ 0) :
    ∃ j, bitAt x j ∧ ∀ i, bitAt (pin x) i ↔ j=i := by
  induction x using Nat.strong_induction_on with
  | h x ih =>
    by_cases even : x%2=0
    · obtain ⟨j,m,one⟩ := ih (x/2) (by omega) (by omega)
      refine ⟨j+1,?_,?_⟩
      · simpa only [bitAt,Nat.testBit_succ] using m
      rintro (_|i)
      · rw [pin,bit_minus]
        simp only [bitAt,Nat.testBit_zero,decide_eq_true_eq]
        omega
      have e := one i
      rw [pin,bit_minus] at e ⊢
      simp only [bitAt,Nat.testBit_succ,show (x-1)/2 = x/2-1 by omega,Nat.succ.injEq]
      exact e
    refine ⟨0,?_,?_⟩
    · simp only [bitAt,Nat.testBit_zero,decide_eq_true_eq]
      omega
    rintro (_|i)
    · rw [pin,bit_minus]
      have a : x%2 = 1 := by omega
      have b : (x-1)%2 = 0 := by omega
      simp [bitAt,Nat.testBit_zero,a,b]
    rw [pin,bit_minus]
    simp [bitAt,Nat.testBit_succ,show (x-1)/2=x/2 by omega]

theorem one_bit (h : Codes A x) (ne : x ≠ 0) :
    ∃ p ∈ A, Codes {p} (pin x) := by
  obtain ⟨j,m,one⟩ := pin_spec ne
  obtain ⟨p,e,rfl⟩ := (h.2 j).mp m
  refine ⟨p,e,?_⟩
  constructor
  · simpa only [mem_singleton,forall_eq] using h.1 p e
  intro i
  simp only [one,mem_singleton,exists_eq_left]

theorem zeros (h : Codes A x) (e : x=0) : A = ∅ := by
  subst x
  exact eq_empty_iff_forall_notMem.mpr (fun p m => bit_zero _ ((read_bit h (h.1 _ m)).mpr m))

theorem debit_exact (h : Codes A x) (enough : A.card < k) :
    debit k x = k - A.card := by
  induction k generalizing A x with
  | zero => omega
  | succ k ih =>
    rw [debit]
    by_cases ne : x=0
    · rw [zeros h ne,ne]
      simp
    rw [if_neg (by simpa using ne : ¬(x == 0) = true)]
    obtain ⟨p,e,z⟩ := one_bit h ne
    have eq := card_sdiff_of_subset (singleton_subset_iff.mpr e)
    rw [card_singleton] at eq
    have ge := card_pos.mpr (show A.Nonempty from ⟨p,e⟩)
    rw [ih (minus_bits h z) (by omega)]
    omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Deferred.lean**

~~~~lean file=lean/Deferred.lean
import Busy

/- Three projections of the same split, one per possible minimum width.
   Only linear combinations of the previously proved estimates are used. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
variable {s : Strategy} {t r : ℕ} {a b c : D}
set_option maxHeartbeats 3000000 in
theorem price_deferred (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (rn : r ≤ lastIdle s t (opp a)) (qb qe qc : ℤ) (pb : qb ≤ baseH s t b)
    (pe : qe ≤ H s t (opp b)) (pc : qc ≤ H s t c) :
    16 -46*(r:ℤ) +18*H s r a +17*H s r b
      +11*H s r (opp c) +30*H s r (opp a) +17*H s r (opp b) +11*H s r c
      +12*qb +12*qc ≤ split_price s t a ∧
    17 -44*(r:ℤ) +17*H s r a +16*H s r b
      +11*H s r (opp c) +28*H s r (opp a) +16*H s r (opp b) +11*H s r c
      +12*qb +1*qe +11*qc ≤ split_price s t b ∧
    17 -44*(r:ℤ) +17*H s r a +15*H s r b
      +12*H s r (opp c) +28*H s r (opp a) +15*H s r (opp b) +12*H s r c
      +12*qb +1*qe +11*qc ≤ split_price s t c := by
  obtain ⟨vn,lt⟩ := run_order p prior
  have nu := lt.le
  have ut := (idle_bounds s t a).1
  have nt := nu.trans ut
  have cn : ∀ i < lastIdle s t (opp a), ¬splitAt s i :=
    fun i h => prior i (h.trans_le nt)
  have cu : ∀ i < lastIdle s t a, ¬splitAt s i :=
    fun i h => prior i (h.trans_le ut)
  have z0 := other_axes s c rn cn
  have z1 := reserve_span s a rn cn
  have z2 := reserve_span s b rn cn
  have z3 := reserve_span s c rn cn
  have z4 := height_mono s (opp a) rn
  have z5 := other_axes s a nu cu
  have z6 := other_axes s c nu cu
  have z7 := reserve_span s a nu cu
  have z8 := reserve_span s b nu cu
  have z9 := other_axes s a ut prior
  have z10 := height_mono s (opp b) ut
  have z11 := (four_fees p).2.1
  have z12 := (four_fees p).2.2.1
  have z13 := (four_fees p).2.2.2
  have z14 := pe
  have z15 := pc
  have z16 := pb
  have z17 := uninterrupted (vn.le.trans nu) ut
  have z18 := uninterrupted nu ut
  simp only [split_price, span, baseH] at z0 z1 z2 z3 z4 z5 z6 z7 z8 z9 z10 z11 z12 z13 z14 z15 z16 z17 z18 ⊢
  refine ⟨?_,?_,?_⟩
  · linarith only [z4, z1, z2, z0, z7, z8, z6, z10, z9, z17, z18, z11, z12, z13, z15, z16, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]
  · linarith only [z4, z1, z2, z5, z7, z6, z10, z9, z17, z18, z11, z12, z13, z14, z15, z16, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]
  · linarith only [z4, z1, z2, z3, z5, z7, z8, z10, z9, z17, z18, z11, z12, z13, z14, z15, z16, side_high s r p.1, side_high s (lastIdle s t (opp a)) p.1, side_high s (lastIdle s t a) p.1, side_high s t p.1]

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Economy.lean**

~~~~lean file=lean/Economy.lean
import Validation
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset
variable {A : Finset V} {L n : ℕ}

/-- An exchange may add one burnt site, but saves at least one unit of
    cumulative deadline load. Minimize this load with their sum capped. -/
theorem economical (o : origin ∈ A) (fits : Fits A n) (L : ℕ) :
    ∃ B, origin ∈ B ∧ Fits B n ∧ Normal B L ∧ B.card + weight B L ≤ A.card + weight A L := by
  classical
  have ex : ∃ j, ∃ B, origin ∈ B ∧ Fits B n ∧ B.card + weight B L ≤ A.card + weight A L ∧
      weight B L = j := ⟨_,A,o,fits,le_rfl,rfl⟩
  obtain ⟨B,h,cap,sum,eq⟩ := Nat.find_spec ex
  refine ⟨B,h,cap,?_,sum⟩
  intro d lt w first
  by_contra! bad
  have small : (spare B d w).card ≤ 1 := by omega
  have save := cheaper h first small lt
  have sz : (swapIn B d w).card ≤ B.card + 1 := by
    unfold swapIn
    exact (card_insert_le _ _).trans (Nat.add_le_add_right (card_le_card sdiff_subset) _)
  exact Nat.find_min ex (save.trans_eq eq) ⟨swapIn B d w,
    already h (balls B (Nat.zero_le (d+2)) (mem_singleton_self _)),
    fun t l => (swap_load h first small t).trans (cap t l),by omega,rfl⟩

theorem low_load (fits : Fits A n) (late : 18 ≤ n) : weight A 18 ≤ 171 := by
  apply le_trans (b := ∑ t ∈ range 19, t)
  · exact sum_le_sum fun i h => fits i (by have := mem_range.mp h; omega)
  decide

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {A : Finset V} {s : Strategy} {t : ℕ}

/-- The same certified search forces growth before or just after the first
    split. This statement does not assume eventual containment. -/
theorem normal_high (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18)
    (plays : ∀ k ≤ 17, burn s k = ball A k)
    (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i)
    (check : ∀ r : Fin 113, certify 200 113 r.val = true) (i : D) :
    68 ≤ high s t - 2*(t:ℤ) + extra s t i + 1 := by
  by_contra! thin
  obtain ⟨a,b,c,p⟩ := orient sp
  have perm := permitted_thin p prior i (by omega)
  obtain ⟨tag,lt,selected⟩ := choose_tag (ball A 5) (by decide : 0 < 113)
  have hb : Codes (ball A 0) (1 <<< 2112) := origin_bits
  have hf : Codes (wave A 0) (1 <<< 2112) := origin_bits
  have hg : Codes (due A 0) 0 := empty_bits
  have hw : Codes ((due A 0).biUnion nbrs) 0 := by simpa [due] using empty_bits
  exact excludes ok nf perm plays p prior selected (Nat.zero_le _) (by decide : 0+17=17)
    hb hf hg hw (by simp [due] : 0 + (due A 0).card = 0) (start_matches _) (check ⟨tag,lt⟩)

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Envelope.lean**

~~~~lean file=lean/Envelope.lean
import External
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u n q b d m v : ℕ}

def earlyCount (n : ℕ) := n*(n+12)/4-1

theorem count_step (le : 4 ≤ n) :
    earlyCount (n+1) = earlyCount n + (n+7)/2 := by
  have id : (n+1)*(n+1+12) = n*(n+12)+2*n+13 := by ring
  have enough : 4 ≤ n*(n+12) := le_trans le (Nat.le_mul_of_pos_right _ (by omega))
  unfold earlyCount
  rw [id]
  rcases Nat.even_or_odd n with ⟨k,e⟩|⟨k,e⟩
  · rw [show n*(n+12) = 4*(k*k+6*k) by rw [e]; ring] at *
    omega
  rw [show n*(n+12) = 4*(k*k+7*k+3)+1 by rw [e]; ring] at *
  omega

theorem early_area (g : Growing s u) (pos : 4 ≤ n) (le : n ≤ u) :
    earlyCount n ≤ (burn s n).card := by
  induction n,pos using Nat.le_induction with
  | base =>
    refine le_trans (by decide : earlyCount 4 ≤ 1 + ∑ j ∈ range 4, baseline j) (add_up s 4 ?_)
    intro j hj
    exact start_quota s j (by omega) (by intro h; omega)
  | succ k k4 ih =>
    have old := ih (by omega)
    have h := g k (by omega) k4
    have next := (advance_quota (s:=s) (n:=k) (q:=(k+7)/2) (by omega) (by omega)).1
    rw [count_step k4]
    omega

/-- A lower envelope at the specific date desired. v is any known lower
    bound on the date u of the burst, d is the length of the reverse estimate. -/
theorem envelope (r : Ready s q u) (lo : v ≤ u) (size : 4+d ≤ v) (prop : 2*d < q)
    (deadline : u+4*q+1 ≤ n) (number : m ≤ earlyCount (v-d) + d*(q-1-d) + 3*q^2 + 2*q) :
    m ≤ (burn s n).card := by
  obtain ⟨g,h,w⟩ := r
  have first := early_area g (by omega : 4 ≤ v-d) (by omega)
  have left := card_le_card (burn_mono s (show v-d ≤ u-d by omega))
  have pre := prior_area h (by omega : d ≤ u) prop
  have mid := quadratic (by omega : 0 < q) h w
  have last := card_le_card (burn_mono s deadline)
  omega

theorem band (five : 5 ≤ q) (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) (start : v ≤ max t q)
    (spanTime : max t q + 4*q + 1 ≤ n) (soon : 3*(t:ℤ)+6*(q:ℤ) ≤ high s t + n)
    (big : ∀ i, 2*(q:ℤ)-2 ≤ high s t - 2*(t:ℤ) + extra s t i + 1)
    (size : 4+d ≤ v) (prop : 2*d < q)
    (number : m ≤ earlyCount (v-d) + d*(q-1-d) + 3*q^2 + 2*q) :
    m ≤ (burn s n).card := by
  obtain ⟨u,e,f,r,_⟩ := gather sp prior (by omega : t ≤ n-(4*q+1)) (by omega) big
  obtain ⟨j,uj,qj,end',ok⟩ := widen five (by omega : q ≤ n-(4*q+1)) r f
  exact envelope ok (by omega : v ≤ j) size prop (by omega) number

theorem clean_bound (s : Strategy) (pos : 4 ≤ u)
    (clean : ∀ i < u, ¬splitAt s i) (ok : 2*q ≤ u+6) : Ready s q u := by
  have g : Growing s u := fun j le hj => prefix_five s j hj (fun k h => clean k (h.trans_le le))
  refine ⟨g,?_,?_⟩
  · have := g u le_rfl pos
    omega
  intro i
  have := reserve_five s i pos clean
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Equivalence.lean**

~~~~lean file=lean/Equivalence.lean
import Legalize

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
open Finset Front
variable {s : Strategy} {t T : ℕ} {p : ℕ → Point}

theorem bounded_iff (s : Strategy) :
    (¬∃ m, Contained (play s m)) ↔ ∀ n, ∃ t, n < (play s t).1.card := by
  refine ⟨fun h n => ⟨n,strict_growth h n⟩,?_⟩
  rintro h ⟨m,z⟩
  obtain ⟨j,l⟩ := h (burn s m).card
  have hi : (burn s j).card ≤ (burn s m).card := by
    rcases le_total j m with ab|ba
    · exact card_le_card (burn_mono s ab)
    rw [freeze z ba]
  exact (not_lt_of_ge hi) l

theorem stable_implies (legal : Legal p) (T : ℕ) :
    (∀ t, T ≤ t → infected p (t+1) = infected p t) →
      Contained (play (readPlan p) (T+1)) := by
  intro z
  apply equality
  ext v
  rw [← same legal, ← same legal,z T le_rfl]

theorem schedule_iff (legal : Legal p) :
    Wins p ↔ ∃ m, Contained (play (readPlan p) m) := by
  constructor
  · rintro ⟨_,T,h⟩
    exact ⟨T+1,stable_implies legal T h⟩
  rintro ⟨m,h⟩
  refine ⟨legal,m,?_⟩
  intro t ht
  ext y
  have a : brick (cell y) ∈ infected p (t+1) ↔ brick (cell y) ∈ infected p t := by
    rw [same legal,same legal,freeze h (by omega : m ≤ t+1),freeze h ht]
  simpa only [brick_cell] using a

/- The brick-wall negative statement (PR #35), the adaptive negative
    statement (PR #81) and the unbounded-growth goal are equivalent. -/
theorem models : OneContainable ↔ ∃ s : Strategy, ∃ m, Contained (play s m) := by
  constructor
  · rintro ⟨p,w⟩
    exact ⟨readPlan p,(schedule_iff w.1).mp w⟩
  rintro ⟨s,m,stop⟩
  obtain ⟨p,leg,sub⟩ := replace s
  refine ⟨p,(schedule_iff leg).mpr ?_⟩
  by_contra never
  exact ((bounded_iff s).mpr (fun n =>
    let ⟨k,f⟩ := (bounded_iff _).mp never n
    ⟨k,lt_of_lt_of_le f (card_le_card (sub k))⟩)) ⟨m,stop⟩

theorem equivalent_goals :
    (¬OneContainable) ↔ ∀ (s : Strategy) (n : ℕ), ∃ t, n < (play s t).1.card := by
  rw [models,not_exists]
  exact forall_congr' bounded_iff

theorem schedule_sites (leg : Legal p) :
    ∃ F : Finset Point, 556 ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p 67 := by
  refine ⟨(burn (readPlan p) 67).image brick,?_,?_⟩
  · rw [card_image_of_injective _ injective]
    exact reached556 _
  intro u h
  obtain ⟨v,e,rfl⟩ := mem_image.mp h
  exact (same leg _ v).mpr e

theorem day65 (leg : Legal p)
    (stops : ∀ t, T ≤ t → infected p (t+1) = infected p t) : 64 ≤ T := by
  have hold := stable_implies leg T stops
  have x := unconditional65 hold
  have y := card_le_card (rim_walls hold)
  have z := walls_card (readPlan p) (T+1)
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
~~~~

**ExactSchedule.lean**

~~~~lean file=lean/ExactSchedule.lean
import Certificate

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset Front Bridge
variable {s : Strategy} {A : Finset V} {m : ℕ}

/-- For a *contained* trajectory one can legalize illegal passes without
    changing even a single burnt set. Choose a site outside the final fire
    as the replacement, using it as often as needed. -/
theorem keep_tracks (stop : Contained (play s m)) :
    ∃ p, Legal p ∧ (∀ t v, brick v ∈ infected p t ↔ v ∈ burn s t) ∧
      (∀ t v, v ∈ walls s t → brick v ∈ vaccinated p t) := by
  classical
  obtain ⟨w,safe⟩ := (burn s m).exists_notMem
  let a := fun t => s t (burn s t) (walls s t)
  let b := fun t => if a t ∈ burn s t then w else a t
  let p := fun t => brick (b t)
  have never (t : ℕ) : b t ∉ burn s m := by
    unfold b
    split
    · exact safe
    next absent =>
      have z : a t ∈ walls s (t+1) := by
        rw [wall_step,if_neg absent]
        exact mem_insert_self _ _
      intro e
      exact disjoint_left.mp (burn_free s (max m (t+1)))
        (burn_mono s (le_max_left _ _) e) (walls_mono s (le_max_right _ _) z)
  have tracks (t : ℕ) (v : V) (e : v ∈ walls s t) : brick v ∈ vaccinated p t := by
    induction t with
    | zero => exact (notMem_empty v e).elim
    | succ t ih =>
      rw [protectedStep]
      rw [wall_step] at e
      split at e
      · exact .inr (ih e)
      next n =>
        rcases mem_insert.mp e with z|old
        · left
          change v = cell (brick (if a t ∈ burn s t then w else a t))
          rw [cell_brick,if_neg n]
          exact z
        exact .inr (ih old)
  have legal : Legal p :=
    fun t e => never t (upper stop t (cover tracks t (b t) e))
  refine ⟨p,legal,fun t v => ⟨cover tracks t v,?_⟩,tracks⟩
  induction t generalizing v with
  | zero =>
    intro h
    have e : v = origin := mem_singleton.mp h
    rw [e]
    rfl
  | succ t ih =>
    intro h
    have last := upper stop _ h
    rw [infected]
    constructor
    · rw [burn_step] at h
      rcases mem_union.mp h with old|fresh
      · exact .inl (ih _ old)
      obtain ⟨u,e,f⟩ := mem_biUnion.mp (mem_sdiff.mp fresh).1
      exact .inr ⟨brick u,ih _ e,(neighbour u v).mpr f⟩
    rintro ⟨j,_,e⟩
    have eq : b j = v := injective e
    exact never j (eq.symm ▸ last)

theorem keep_trace (stop : Contained (play s m)) :
    ∃ p, Legal p ∧ ∀ t v, brick v ∈ infected p t ↔ v ∈ burn s t := by
  obtain ⟨p,l,x,_⟩ := keep_tracks stop
  exact ⟨p,l,x⟩

/-- Exact-set version of the checker for the legal brick-wall game. -/
theorem brick_test (A : Finset V) :
    check A = true ↔ ∃ p, Legal p ∧ ∀ t ≥ A.card-488, ∀ v, brick v ∈ infected p t ↔ v ∈ A := by
  rw [exact_set]
  constructor
  · rintro ⟨s,m,h,rfl⟩
    obtain ⟨p,leg,x⟩ := keep_trace h
    obtain ⟨big,e⟩ := early h
    have sat := saturate _ big (s:=s) (by rw [e])
    refine ⟨p,leg,?_⟩
    intro t ht v
    rw [x,freeze sat ht,e]
  rintro ⟨p,leg,x⟩
  have eq (t : ℕ) (le : A.card-488 ≤ t) : burn (readPlan p) t = A := by
    ext v
    rw [← same leg,x t le]
  have now := eq _ le_rfl
  have later := eq _ (Nat.le_succ (A.card - 488))
  exact ⟨readPlan p,A.card-488+1,Bridge.equality (now.trans later.symm),later⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**Exchange.lean**

~~~~lean file=lean/Exchange.lean
import PrefixCut

/-!
A finite-prefix version of the deadline exchange in thatoneguy006
(#1722, #1732) and TheBeems PR #346. The objective is a finite sum of
cumulative counts. Disconnected target sets and unreachable sites are allowed.
-/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset
variable {A : Finset V} {d t n K : ℕ} {w x y z : V}

def Eligible (A : Finset V) (K : ℕ) : Prop :=
  origin ∈ A ∧ ∀ t, (due A t).card ≤ t ∧ (due A t).card ≤ K

def First (A : Finset V) (w : V) (d : ℕ) : Prop :=
  w ∈ due A (d+1) ∧ w ∉ due A d

def spare (A : Finset V) (d : ℕ) (w : V) : Finset V :=
  nbrs w \ (ball A (d+2) ∪ due A (d+1))

def swapIn (A : Finset V) (d : ℕ) (w : V) :=
  insert w (A \ spare A d w)

theorem reach_next (e : x ∈ ball A t) (a : y ∈ nbrs x) (v : y ∈ A) :
    y ∈ ball A (t+1) :=
  mem_union_right _ (mem_inter.mpr ⟨mem_biUnion.mpr ⟨x,e,a⟩,v⟩)

theorem due_next (e : x ∈ ball A t) (a : y ∈ nbrs x) (v : y ∉ A) :
    y ∈ due A (t+1) := mem_sdiff.mpr ⟨mem_biUnion.mpr ⟨x,e,a⟩,v⟩

theorem already (o : origin ∈ A) (h : x ∈ ball A (d+2)) :
    x ∈ swapIn A d w := by
  exact mem_insert_of_mem (mem_sdiff.mpr ⟨inner o _ h,
    fun a => (mem_sdiff.mp a).2 (mem_union_left _ h)⟩)

theorem exchanged_ball (hit : First A w d) (t : ℕ) (h : x ∈ ball (swapIn A d w) t) :
    x ∈ ball A t ∨ (x = w ∧ d < t) := by
  induction t generalizing x with
  | zero => exact .inl h
  | succ t ih =>
    rw [ball] at h
    rcases mem_union.mp h with old|fresh
    · rcases ih old with prior|⟨e,lt⟩
      · exact .inl (balls A (Nat.le_succ t) prior)
      exact .inr ⟨e,by omega⟩
    obtain ⟨p,q⟩ := mem_inter.mp fresh
    obtain ⟨y,v,a⟩ := mem_biUnion.mp p
    rcases mem_insert.mp q with eq|saved
    · subst x
      rcases ih v with prior|⟨_,lt⟩
      · refine .inr ⟨rfl,?_⟩
        have test := due_next prior a (outside hit.1)
        exact lt_of_not_ge (fun e => hit.2 (obligations A e test))
      exact .inr ⟨rfl,by omega⟩
    obtain ⟨inside,keep⟩ := mem_sdiff.mp saved
    left
    rcases ih v with prior|⟨rfl,lt⟩
    · exact reach_next prior a inside
    have safe : x ∈ ball A (d+2) ∪ due A (d+1) :=
      Classical.byContradiction (fun g => keep (mem_sdiff.mpr ⟨a,g⟩))
    have current := (mem_union.mp safe).resolve_right (fun f => outside f inside)
    exact balls A (show d+2 ≤ t+1 by omega) current

theorem exchanged_due (o : origin ∈ A) (hit : First A w d)
    (h : x ∈ due (swapIn A d w) (t+1)) :
    x ∈ (due A (t+1)).erase w ∨ (d < t ∧ x ∈ spare A d w) := by
  obtain ⟨p,q⟩ := mem_sdiff.mp h
  obtain ⟨y,v,a⟩ := mem_biUnion.mp p
  have ne : x ≠ w := fun e => q (mem_insert.mpr (.inl e))
  have late : x ∉ ball A (d+2) := fun e => q (already o e)
  rcases exchanged_ball hit t v with old|⟨e,lt⟩
  · by_cases inside : x ∈ A
    · have h' := reach_next old a inside
      have rem : x ∈ spare A d w :=
        Classical.byContradiction (fun k => q (mem_insert_of_mem (mem_sdiff.mpr ⟨inside,k⟩)))
      exact .inr ⟨lt_of_not_ge (fun e => late (balls A (by omega : t+1 ≤ d+2) h')),rem⟩
    exact .inl (mem_erase.mpr ⟨ne,due_next old a inside⟩)
  subst y
  by_cases old : x ∈ due A (d+1)
  · exact .inl (mem_erase.mpr ⟨ne,obligations A (by omega : d+1 ≤ t+1) old⟩)
  exact .inr ⟨lt,mem_sdiff.mpr ⟨a,fun m => (mem_union.mp m).elim late old⟩⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**Explore.lean**

~~~~lean file=lean/Explore.lean
import Patch
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Deadlines
variable {A T C P : Finset V} {b bad todo chosen left slack fuel j L : ℕ}
  {f : ℕ → ℕ → Bool}

theorem avoids_bits (cp : Codes P todo)
    (safe : ∀ p ∈ P, ¬bitAt bad (index p)) :
    bad &&& todo = 0 := by
  apply Nat.eq_of_testBit_eq
  intro i
  have h : ¬bitAt (bad &&& todo) i := by
    rw [bit_inter]
    rintro ⟨mb,mp⟩
    obtain ⟨p,g,rfl⟩ := (cp.2 i).mp mp
    exact safe _ g mb
  have z := bit_zero i
  unfold bitAt at *
  simp_all only [Bool.not_eq_true]

theorem branch_complete (o : origin ∈ A) (nf : Normal A L) (lt : j+1 < L) (bound : j ≤ 16)
    (hb : Codes (ball A j) b) (safe : ∀ p ∈ selected A j, ¬bitAt bad (index p))
    (ht : T ⊆ options A j) (ct : Codes T todo) (cc : Codes C chosen)
    (all : C ∪ (selected A j ∩ T) = selected A j)
    (count : left = (selected A j ∩ T).card + slack)
    (yes : branch j b bad f fuel todo chosen left = true) :
    ∃ out, Codes (selected A j) out ∧ f out slack = true := by
  induction fuel generalizing T C todo chosen left with
  | zero => simp [branch] at yes
  | succ k ih =>
    rw [branch] at yes
    split at yes
    · rename_i last
      have empty : selected A j ∩ T = ∅ := by
        rcases Bool.or_eq_true_iff.mp last with x|x
        · rw [zeros ct (beq_iff_eq.mp x)]
          simp
        exact card_eq_zero.mp (by have := beq_iff_eq.mp x; omega)
      rw [empty,union_empty] at all
      rw [empty,card_empty,zero_add] at count
      rw [count] at yes
      exact ⟨chosen,all ▸ cc,yes⟩
    rename_i ongoing
    have ne : todo ≠ 0 := by intro e; simp [e] at ongoing
    obtain ⟨P,sub,cp,hp⟩ := patch_cover o nf lt bound ht hb ct ne
    obtain ⟨skip,pick⟩ := Bool.and_eq_true_iff.mp yes
    have ct' := minus_bits ct cp
    have ht' : T \ P ⊆ options A j := sdiff_subset.trans ht
    rcases hp with take|drop
    · have inside := subset_inter take sub
      have size := card_le_card inside
      have admissible := avoids_bits cp (fun p e => safe p (take e))
      have debit₁ := debit_exact cp (show P.card < left+1 by omega)
      have diff : selected A j ∩ (T \ P) = (selected A j ∩ T) \ P := by
        ext p
        simp only [mem_inter,mem_sdiff,and_assoc]
      have union : C ∪ P ∪ (selected A j ∩ (T \ P)) = selected A j := by
        rw [diff,union_assoc,union_sdiff_of_subset inside,all]
      have cnt : left+1-P.card-1 = (selected A j ∩ (T \ P)).card + slack := by
        rw [diff,card_sdiff_of_subset inside]
        omega
      have pos : left+1-P.card ≠ 0 := by omega
      simp only [admissible,debit₁,bne_self_eq_false,Bool.false_or,beq_eq_false_iff_ne.mpr pos] at pick
      exact ih ht' ct' (union_bits cc cp) union cnt pick
    have diff : selected A j ∩ (T \ P) = selected A j ∩ T := by
      ext p
      simp only [mem_inter,mem_sdiff]
      exact ⟨fun e => ⟨e.1,e.2.1⟩,
        fun e => ⟨e.1,e.2,fun m => disjoint_left.mp drop m e.1⟩⟩
    exact ih ht' ct' cc (by rw [diff]; exact all) (by rw [diff]; exact count) skip

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**External.lean**

~~~~lean file=lean/External.lean
import BoundaryTest
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset Deadlines
variable {s : Strategy} {m t : ℕ} {A : Finset V}

theorem high168 (test : Absent 500 37) (o : origin ∈ A) (fits : Fits A 37)
    (nf : Normal A 38) (playA : ∀ r ≤ 37, burn s r = ball A r)
    (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) (i : D) :
    168 ≤ high s t - 2*(t:ℤ) + extra s t i + 1 := by
  by_contra! thin
  obtain ⟨a,b,c,p⟩ := orient sp
  have fee := cheap167 p prior i (by omega)
  exact test_prefix test o fits nf playA sp prior p.1
    (fun _ pos rt => forecast167 p prior pos rt fee)

theorem sites23658 (s : Strategy) (test : Absent 500 37) :
    23658 ≤ (burn s 505).card := by
  obtain ⟨A,p,o,fits,nf,plays,cost⟩ := Checker.normalize_game s 505 38 (by decide)
  have early : Fits A 37 := fun t e => fits t (by omega)
  have b := sites_at (q:=85) (d:=26) p (by decide) (by decide) (by decide)
    (fun _ _ sp prior i => high168 test o early nf (fun j le => plays j (by omega)) sp prior i)
  have lo : 24399 ≤ (burn p 505).card := le_trans (by decide) b
  rw [show ∑ t ∈ range (38+1), t = 741 by decide] at cost
  exact Nat.le_of_add_le_add_right (show 23658 + 741 ≤ (burn s 505).card + 741 from lo.trans cost)

#print axioms guards501
#print axioms sites23658
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Fare.lean**

~~~~lean file=lean/Fare.lean
import Allowance
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {s : Strategy} {A : Finset V} {t j K m : ℕ} {a b c : D} {h : Rise}

def total (h : Rise) : ℕ := h.a+h.b+h.c+h.d+h.e+h.f
def width (h : Rise) : ℕ := min (h.a+h.d) (min (h.b+h.e) (h.c+h.f))
def surplus (j : ℕ) (h : Rise) : ℕ := total h - 3*j
def spare (j : ℕ) (h : Rise) : ℕ := total h + width h - 4*j

theorem total_read (mh : Matches h s j) : (total h : ℤ) = high s j := by
  unfold high
  unfold Matches at mh
  rw [six]
  simp only [total,Nat.cast_add,← mh]
  rfl

theorem width_read (mh : Matches h s j) (d : D) : (width h : ℤ) ≤ span s j d := by
  unfold span
  rw [← mh,← mh]
  fin_cases d <;> simp [opp,atDir,width] <;> omega

theorem width_seen (mh : Matches h s j) : ∃ d : D, (width h : ℤ) = span s j d := by
  have w (d : D) : span s j d = (atDir h d : ℤ) + atDir h (opp d) := by
    rw [span,← mh,← mh]
  unfold width
  rcases le_total (h.a+h.d) (min (h.b+h.e) (h.c+h.f)) with x|x
  · exact ⟨0,by rw [min_eq_left x,w,Nat.cast_add]; rfl⟩
  rw [min_eq_right x]
  rcases le_total (h.b+h.e) (h.c+h.f) with y|y
  · exact ⟨1,by rw [min_eq_left y,w,Nat.cast_add]; rfl⟩
  exact ⟨2,by rw [min_eq_right y,w,Nat.cast_add]; rfl⟩

theorem metrics (mh : Matches h s j) (late : 4 ≤ j) (pre : ∀ i < j, ¬splitAt s i) :
    (surplus j h : ℤ) = surplusH s j ∧ 5 ≤ spare j h ∧
      ∀ d, (spare j h : ℤ) ≤ bonus_width s j d := by
  have z := total_read mh
  have a' := prefix_five s j late pre
  obtain ⟨d,de⟩ := width_seen mh
  have b' := reserve_five s d late pre
  unfold surplus surplusH spare bonus_width
  refine ⟨by omega,by omega,?_⟩
  intro i
  have := width_read mh i
  omega

theorem valid_price (perm : Permits s t K a b c)
    (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i) (mh : Matches h s j)
    (jt : j ≤ lastIdle s t a) (late : 4 ≤ j) (good : j ≤ 2*surplus j h) :
    (fee j h).1 ≤ K := by
  have ut := (idle_bounds s t a).1
  have clear : ∀ i < lastIdle s t a, ¬splitAt s i := fun i h => prior i (h.trans_le ut)
  obtain ⟨q,x,w⟩ := metrics mh late (fun i h => clear i (h.trans_le jt))
  have rise := surplus_before clear jt
  have horizon := (split_horizon p prior rfl).1
  let k := min (spare j h-1) (2*surplus j h-j)
  have l₁ : (k:ℤ) ≤ bonus_width s j b - 1 := by
    have := w b
    have e : k ≤ spare j h - 1 := min_le_left _ _
    omega
  have l₂ : (k:ℤ) ≤ 2*surplusH s j - j := by
    have e : k ≤ 2*surplus j h - j := min_le_right _ _
    omega
  have cp := perm.2 jt k (spare j h) l₁ l₂ w
  let t' := max j (2*surplus j h+2)
  have le : t' ≤ t := max_le (jt.trans ut) (by omega)
  change 4*((t'+surplus j h+k+3)/2) + (2*t'+k+spare j h+2)/2 + 1 ≤ K
  omega

theorem no_restart (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (mh : Matches h s j) (jt : j ≤ lastIdle s t a) (late : 4 ≤ j) (wide : j ≤ spare j h) :
    j < lastIdle s t a := by
  by_contra! no
  have eq : j = lastIdle s t a := by omega
  obtain ⟨n,v⟩ := run_order p prior
  have rt := jt.trans (idle_bounds s t a).1
  have x := uninterrupted (show lastIdle s t a ≤ j by omega) rt
  have y := uninterrupted (show lastIdle s t b ≤ j by omega) rt
  have z := uninterrupted (show lastIdle s t (opp a) ≤ j by omega) rt
  have e := height_mono s (opp b) rt
  have d := height_mono s c rt
  have l : baseH s t a = H s j a := by rw [eq]
  have A := (four_fees p).1
  have B := (four_fees p).2.1
  have ad : 0 ≤ baseH s t (opp a) := h_lo _ _ _
  have bb : 0 ≤ baseH s t b := h_lo _ _ _
  have c' := height_rate s j (opp c)
  have hi := side_high s j p.1
  have u := (metrics mh late (fun i h => prior i (h.trans_le rt))).2.2 a
  unfold bonus_width span at u
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Feasible.lean**

~~~~lean file=lean/Feasible.lean
import Queue

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset
variable {A : Finset V} {m n t : ℕ} {u v : V} {s : Strategy}

def Fits (A : Finset V) (n : ℕ) := ∀ t ≤ n, (due A t).card ≤ t

/-- The schedule is earliest deadline first, with deterministic tie breaking.
    After the queue empties the strategy passes by naming the burnt origin. -/
theorem queue (A : Finset V) (n : ℕ) :
    ∃ s : Strategy,
      (∀ j, s j (burn s j) (walls s j) = origin ∨ s j (burn s j) (walls s j) ∈ due A n) ∧
      ∀ v ∈ due A n, ∀ j, (before A (due A n) v).card = j → s j (burn s j) (walls s j) = v := by
  classical
  let F := due A n
  have pick (j : ℕ) : ∃ u, (u = origin ∨ u ∈ F) ∧
      ∀ v ∈ F, (before A F v).card = j → u = v := by
    by_cases h : ∃ x ∈ F, (before A F x).card = j
    · obtain ⟨x,e,a⟩ := h
      exact ⟨x,.inr e,fun _ f b => slot_inj e f (a.trans b.symm)⟩
    exact ⟨origin,.inl rfl,fun v e b => (h ⟨v,e,b⟩).elim⟩
  exact ⟨fun j _ _ => Classical.choose (pick j),fun j => (Classical.choose_spec (pick j)).1,
    fun v e j r => (Classical.choose_spec (pick j)).2 v e r⟩

theorem outside_walls
    (only : ∀ j, s j (burn s j) (walls s j) = origin ∨ s j (burn s j) (walls s j) ∈ due A n)
    (h : v ∈ A) (t : ℕ) : v ∉ walls s t := by
  induction t with
  | zero => exact notMem_empty _
  | succ k ih =>
    rw [wall_step]
    split
    · exact ih
    next miss =>
      intro f
      have e := (mem_insert.mp f).resolve_right ih
      rcases only k with same|off
      · exact miss (same.symm ▸ origin_burn s k)
      exact outside off (e ▸ h)

/-- Precise deadline realization, at every prefix of the prescribed horizon. -/
theorem realize (o : origin ∈ A) (cap : Fits A n) :
    ∃ s, ∀ t ≤ n, burn s t = ball A t := by
  obtain ⟨s,only,pick⟩ := queue A n
  refine ⟨s,?_⟩
  intro t tn
  induction t with
  | zero => rfl
  | succ t ih =>
    have eq := ih (by omega)
    have core : burn s t ⊆ A := eq.symm ▸ inner o t
    have guards : due A (t+1) ⊆ walls s (t+1) := by
      intro v e
      let j := (before A (due A n) v).card
      have jt : j < t+1 := slot_bound e (cap _ tn)
      have p := pick v (obligations A tn e) j rfl
      have free : v ∉ burn s j :=
        fun h => outside e (core (burn_mono s (by omega : j ≤ t) h))
      apply walls_mono s (show j+1 ≤ t+1 by omega)
      rw [wall_step,p,if_neg free]
      exact mem_insert_self _ _
    rw [burn_step,eq,ball]
    ext v
    simp only [mem_union,mem_inter,mem_sdiff]
    constructor
    · rintro (x|⟨x,g⟩)
      · exact .inl x
      exact .inr ⟨x,Classical.byContradiction fun h => g (guards (mem_sdiff.mpr ⟨x,h⟩))⟩
    rintro (x|⟨x,h⟩)
    · exact .inl x
    exact .inr ⟨x,outside_walls only h _⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**FiniteMoves.lean**

~~~~lean file=lean/FiniteMoves.lean
import Screen
/- Finite-list definitions from left-to-solve-biology PR #1158
   (6298cf9e1b08c0b520804e41c704d4a9f6124a62), in a subnamespace
   to permit all three statements to coexist. The conjecture is omitted. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.FiniteMoves

abbrev Vertex := ℤ × ℤ

/-- Brick-wall coordinates for the hexagonal tiling graph. Each vertex has two
horizontal neighbours and one vertical neighbour. If the coordinate sum is even,
the vertical neighbour is one row up; if odd, it is one row down. -/
def neighbors (v : Vertex) : Finset Vertex :=
  {(v.1 - 1, v.2), (v.1 + 1, v.2),
    (v.1, if (v.1 + v.2) % 2 = 0 then v.2 + 1 else v.2 - 1)}

/-- The cumulative infected and vaccinated sets after a finite number of turns. -/
structure State where
  infected : Finset Vertex
  vaccinated : Finset Vertex

/-- Initially only the starting vertex is infected and no vertex is vaccinated. -/
def initial (start : Vertex) : State :=
  ⟨{start}, ∅⟩

/-- Reject vaccination of an infected vertex. Otherwise vaccinate the selected vertex
first, then spread simultaneously from the previously infected set to all its
unvaccinated neighbours. Selecting an already vaccinated vertex just wastes the turn's
vaccination. Both infection and vaccination are permanent. -/
def turn (s : State) (v : Vertex) : Option State :=
  if v ∈ s.infected then none
  else
    let vaccinated := insert v s.vaccinated
    some ⟨s.infected ∪ (s.infected.biUnion neighbors \ vaccinated), vaccinated⟩

/-- Simulate one such turn per list entry, aborting on an illegal move. -/
def play (start : Vertex) (moves : List Vertex) : Option State :=
  moves.foldlM turn (initial start)

/-- Check that the play is legal and every neighbour outside the final infected set
is vaccinated whenever it is adjacent to an infected vertex. -/
def checkCertificate (start : Vertex) (moves : List Vertex) : Bool :=
  match play start moves with
  | none => false
  | some s => decide (s.infected.biUnion neighbors ⊆ s.infected ∪ s.vaccinated)

/-- One-containability: there is a finite successful play from the origin. This suffices
for an arbitrary single starting vertex: translations by vectors of even coordinate sum
and the symmetry `(x, y) ↦ (x, 1 - y)` act transitively. A finite list captures the
moves of any successful strategy because spread is deterministic. -/
def OneContainable : Prop :=
  ∃ moves : List Vertex, checkCertificate (0, 0) moves = true

open Finset Bridge
variable {p : ℕ → Point} {n : ℕ} {z : State}

theorem local_edges (u v : Vertex) : v ∈ neighbors u ↔ Adj u v := by
  rcases u with ⟨x,y⟩
  rcases v with ⟨i,j⟩
  simp only [neighbors,mem_insert,mem_singleton,Prod.mk.injEq,Adj,Int.even_iff]
  split <;> omega

theorem image_iff {S : Finset V} {v : V} : brick v ∈ S.image brick ↔ v ∈ S := by
  constructor
  · intro h
    obtain ⟨u,m,e⟩ := mem_image.mp h
    exact injective e ▸ m
  exact fun h => mem_image_of_mem _ h

theorem targets {S : Finset V} {v : V} :
    brick v ∈ (S.image brick).biUnion neighbors ↔ v ∈ S.biUnion nbrs := by
  constructor
  · intro h
    obtain ⟨x,hx,e⟩ := mem_biUnion.mp h
    obtain ⟨u,m,rfl⟩ := mem_image.mp hx
    exact mem_biUnion.mpr ⟨u,m,(neighbour u v).mp ((local_edges _ _).mp e)⟩
  intro h
  obtain ⟨u,m,e⟩ := mem_biUnion.mp h
  exact mem_biUnion.mpr ⟨brick u,mem_image_of_mem _ m,
    (local_edges _ _).mpr ((neighbour _ _).mpr e)⟩

def record (p : ℕ → Point) (n : ℕ) : State :=
  ⟨(burn (readPlan p) n).image brick, (walls (readPlan p) n).image brick⟩

theorem accept (p : ℕ → Point) (n : ℕ) :
    ((record p n).infected.biUnion neighbors ⊆
      (record p n).infected ∪ (record p n).vaccinated) ↔
      Contained (Bio.hexagonal_grid_firefighter_one_per_turn.play (readPlan p) n) := by
  constructor
  · intro h u m v e
    have b : v ∈ (burn (readPlan p) n).biUnion nbrs := mem_biUnion.mpr ⟨u,m,e⟩
    have c := h (targets.mpr b)
    exact (mem_union.mp c).imp image_iff.mp image_iff.mp
  intro stop y z
  rw [← brick_cell y] at z ⊢
  obtain ⟨u,m,e⟩ := mem_biUnion.mp (targets.mp z)
  exact mem_union.mpr ((stop u m _ e).imp image_iff.mpr image_iff.mpr)

theorem update (p : ℕ → Point) (n : ℕ) (leg : p n ∉ (record p n).infected) :
    turn (record p n) (p n) = some (record p (n+1)) := by
  have fresh : cell (p n) ∉ burn (readPlan p) n := fun h =>
    leg (by rw [← brick_cell (p n)]; exact image_iff.mpr h)
  have eq : (record p (n+1)).vaccinated = insert (p n) (record p n).vaccinated := by
    change (walls (readPlan p) (n+1)).image brick = _
    rw [wall_step,show readPlan p n _ _ = cell (p n) from rfl,if_neg fresh,
      image_insert,brick_cell]
    rfl
  have grow : (record p (n+1)).infected = (record p n).infected ∪
      ((record p n).infected.biUnion neighbors \ (record p (n+1)).vaccinated) := by
    ext y
    rw [← brick_cell y]
    simp only [record,mem_union,mem_sdiff,image_iff,targets]
    rw [burn_step,mem_union,mem_sdiff]
  rw [turn,if_neg leg]
  dsimp only
  rw [← eq,← grow]

end Bio.hexagonal_grid_firefighter_one_per_turn.FiniteMoves
~~~~

**Forecast.lean**

~~~~lean file=lean/Forecast.lean
import Settled

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {m t r : ℕ} {a b c : D}

/-- Formulas in the standalone finite enumeration, in the same variables. -/
noncomputable def advancing (s : Strategy) (r : ℕ) (a b c : D) (K : ℕ) : Prop :=
  let A := H s r a
  let B := H s r b
  let C := H s r c
  let P := H s r (opp a)
  let R := H s r (opp b)
  let J := H s r (opp c)
  let ra := pledge s a r
  let re := pledge s (opp b) r
  let rc := pledge s c r
  let off0 := A+B+2*P-2*(r:ℤ)-1
  let off2 := J-B-R+C
  let old := 11-56*(r:ℤ)+17*A+34*B+5*J+34*P+23*R+22*C
  let strong := 11-44*(r:ℤ)+5*(A+J+R+C)+34*B+22*P+6*ra+18*re+11*rc
  B%2=(r:ℤ)%2 ∧
    min (max (old+off0+C) (strong+off0+rc))
      (min (max old strong) (max (old+off2) (strong+off2+2*(R-re)))) ≤ 2*(K:ℤ)

noncomputable def deferred (s : Strategy) (r : ℕ) (a b c : D) (K : ℕ) : Prop :=
  let A := H s r a
  let B := H s r b
  let C := H s r c
  let P := H s r (opp a)
  let R := H s r (opp b)
  let J := H s r (opp c)
  let rb := pledge s b r
  let re := pledge s (opp b) r
  let rc := pledge s c r
  let off0 := A+B+2*P-2*(r:ℤ)-1
  let off2 := J-B-R+C
  let z := 17-44*(r:ℤ)+17*A+16*B+11*J+28*P+16*R+11*C+12*rb+re+11*rc
  z + min 0 (min (off0+R+rc-re) off2) ≤ 2*(K:ℤ)

set_option maxHeartbeats 1500000 in
theorem forecast (stop : Contained (play s m)) (p : pattern s t a b c)
    (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) (pos : 0 < r) (rt : r ≤ t)
    (K : ℕ) (bound : (rim (burn s m)).card ≤ K) :
    settled s r a b c ∨ advancing s r a b c K ∨ deferred s r a b c K := by
  rcases le_total (lastIdle s t (opp a)) r with nr|rn
  · exact Or.inl (settled_ok p prior rt nr)
  right
  have fee := three_prices stop p sp prior
  have ru := rn.trans (run_order p prior).2.le
  obtain ⟨pc,pe⟩ := pending p rt
  rcases le_total (lastIdle s t b) r with vr|rv
  · left
    obtain ⟨x,y,z⟩ := price_advancing p prior rn vr
    obtain ⟨X,Y,Z⟩ := price_charged p prior rn vr _ _ _ (at_idle pos ru) pe pc
    unfold advancing
    dsimp only
    refine ⟨parity_fixed p.2.2.1 vr rt,?_⟩
    rcases fee with f|f|f
    · exact (min_le_left _ _).trans (max_le (by omega) (by omega))
    · exact (min_le_right _ _).trans ((min_le_left _ _).trans (max_le (by omega) (by omega)))
    exact (min_le_right _ _).trans ((min_le_right _ _).trans (max_le (by omega) (by omega)))
  right
  obtain ⟨x,y,z⟩ := price_deferred p prior rn _ _ _ (at_idle pos rv) pe pc
  unfold deferred
  dsimp only
  rw [← le_sub_iff_add_le']
  rcases fee with f|f|f
  · exact (min_le_right _ _).trans ((min_le_left _ _).trans (by omega))
  · exact (min_le_left _ _).trans (by omega)
  exact (min_le_right _ _).trans ((min_le_right _ _).trans (by omega))

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Glyph.lean**

~~~~lean file=lean/Glyph.lean
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

def minus (x y : Nat) : Nat := x ^^^ (x &&& y)
def pin (x : Nat) : Nat := minus x (x-1)

def ladder (d : Nat) : Nat → Nat
  | 0 => 0
  | j+1 => (ladder d j <<< d) ||| 1

def liftY (j x : Nat) : Nat := if j%2 == 0 then x <<< 65 else x >>> 65

def around (j x : Nat) : Nat := ((x <<< 1) ||| (x >>> 1)) ||| liftY j x

def repeated (j x : Nat) : Nat :=
  ((x <<< 1) &&& (x >>> 1)) ||| (((x <<< 1) ||| (x >>> 1)) &&& liftY j x)

def linked (j burns todo x : Nat) : Nat :=
  around j (minus (around (j+1) x) burns) &&& todo

def closePatch (j burns todo : Nat) : Nat → Nat → Nat
  | 0, x => x
  | k+1, x =>
    let y := x ||| linked j burns todo x
    if x == y then x else closePatch j burns todo k y

def patch (j burns todo : Nat) : Nat :=
  closePatch j burns todo 48 (pin todo)

def debit : Nat → Nat → Nat
  | 0, _ => 0
  | k+1, x => if x == 0 then k+1 else debit k (minus x (pin x))

def branch (j b bad : Nat) (f : Nat → Nat → Bool) :
    Nat → Nat → Nat → Nat → Bool
  | 0, _, _, _ => false
  | fuel+1, todo, chosen, left =>
    if todo == 0 || left == 0 then f chosen left else
    let p := patch j b todo
    let rest := minus todo p
    branch j b bad f fuel rest chosen left &&
      ((bad &&& p) != 0 ||
        let next := debit (left+1) p
        next == 0 || branch j b bad f fuel rest (chosen ||| p) (next-1))

structure Rise where
  a : Nat
  b : Nat
  c : Nat
  d : Nat
  e : Nat
  f : Nat
  deriving Repr

def start : Rise := ⟨0,0,0,0,0,0⟩

def advance (x h w : Nat) : Nat :=
  if (x &&& w) == 0 then h else h+1

def climb (j x : Nat) (h : Rise) : Rise :=
  ⟨advance x h.a (ladder 64 37 <<< (2112 - 1152 - (h.a+1))),
   advance x h.b (ladder 66 37 <<< (2112 - 1188 + (h.b+1))),
   if h.c%2 == j%2 then
     advance x h.c (ladder 1 37 <<< (2112 - 18 + 65*((h.c+2)/2))) else h.c,
   advance x h.d (ladder 64 37 <<< (2112 - 1152 + (h.d+1))),
   advance x h.e (ladder 66 37 <<< (2112 - 1188 - (h.e+1))),
   if h.f%2 == j%2 then
     advance x h.f (ladder 1 37 <<< (2112 - 18 - 65*((h.f+1)/2))) else h.f⟩

def fee (j : Nat) (h : Rise) : Nat × Nat :=
  let total := h.a+h.b+h.c+h.d+h.e+h.f
  let width := min (h.a+h.d) (min (h.b+h.e) (h.c+h.f))
  let q := total - 3*j
  let x := total + width - 4*j
  let k := min (x-1) (2*q-j)
  let t := max j (2*q+2)
  (4*((t+q+k+3)/2)+(2*t+k+x+2)/2+1,x)

def trial (K j A B C P R J : Nat) : Bool :=
  let m := 2*j+1+B+R
  let shift := min m (min (A+2*B+2*P+C+R) (J+C+2*j+1))
  let late := 11+17*A+34*B+5*J+34*P+23*R+22*C
  let early := 17+17*A+28*B+11*J+28*P+17*R+22*C
  decide (2*P+C+A+1 ≤ 2*j) ||
    ((B%2==j%2) && decide (late+shift ≤ 2*K+56*j+m)) ||
    decide (early+shift ≤ 2*K+44*j+m)

def both (K j A P B E C F : Nat) : Bool :=
  trial K j A B C P E F || trial K j A C B P F E

def tested (K j : Nat) (h : Rise) : Bool :=
  both K j h.a h.d h.e h.b h.f h.c ||
  both K j h.b h.e h.f h.c h.d h.a ||
  both K j h.c h.f h.d h.a h.e h.b ||
  both K j h.d h.a h.b h.e h.c h.f ||
  both K j h.e h.b h.c h.f h.a h.d ||
  both K j h.f h.c h.a h.d h.b h.e

def reject (K j : Nat) (h : Rise) : Bool :=
  decide (4 ≤ j) && (
    decide (K < (fee j h).1 ∧ j ≤ 2*(h.a+h.b+h.c+h.d+h.e+h.f-3*j)) ||
    !tested K j h)

def visit (K m r : Nat) : Nat → Nat → Nat → Nat → Nat → Nat → Nat → Rise → Bool
  | 0, j, _, _, _, _, _, h => reject K j h
  | k+1, j, b, wave, guards, walls, left, h =>
    ((j==5) && (b%m != r)) || reject K j h ||
      ((decide (j < 4) || decide (j ≤ (fee j h).2)) &&
        let options := minus (around j wave) (b ||| guards)
        let bad := walls ||| repeated j wave
        branch j b bad (fun x avail =>
          let fresh := minus options x
          visit K m r k (j+1) (b ||| fresh) fresh (guards ||| x) (walls ||| around (j+1) x)
            avail (climb j fresh h)) 48 options 0 (left+1))

def certify (K m r : Nat) := visit K m r 17 0 (1 <<< 2112) (1 <<< 2112) 0 0 0 start
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Grid.lean**

~~~~lean file=lean/Grid.lean
import Debit
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Deadlines
variable {A B : Finset V} {x y i j k : ℕ} {p q : V}

def Layer (j : ℕ) (A : Finset V) : Prop :=
  ∀ p ∈ A, fits p j ∧ p.2.2.val=j%2

theorem narrow (h : Layer j A) (e : B ⊆ A) : Layer j B := fun p f => h p (e f)

theorem lift_layer (h : Layer j A) : Layer (j+1) (A.biUnion nbrs) := by
  intro q m
  obtain ⟨p,e,r⟩ := mem_biUnion.mp m
  obtain ⟨hp,par⟩ := h p e
  rcases p with ⟨a,b,u⟩
  fin_cases u <;> simp [nbrs] at r <;>
    rcases r with rfl|rfl|rfl <;> simp [fits,col,row] at hp par ⊢ <;> omega

theorem wave_layer (A : Finset V) (o : origin ∈ A) (j : ℕ) : Layer j (wave A j) := by
  induction j with
  | zero =>
    intro p e
    rw [wave,mem_singleton] at e
    subst p
    unfold fits
    decide
  | succ j ih =>
    rw [next_wave o,options_wave]
    exact narrow (lift_layer ih) (sdiff_subset.trans sdiff_subset)

theorem option_layer (A : Finset V) (o : origin ∈ A) (j : ℕ) : Layer (j+1) (options A j) := by
  rw [options_wave]
  exact narrow (lift_layer (wave_layer A o j)) sdiff_subset

def vertical (j : ℕ) (p : V) (i : ℕ) : Prop :=
  (j%2=0 ∧ index p+65=i) ∨ (j%2≠0 ∧ index p=i+65)

theorem spokes (hp : fits p 18) (par : p.2.2.val=j%2) (i : ℕ) :
    (∃ q ∈ nbrs p, index q = i) ↔
      index p + 1=i ∨ index p=i+1 ∨ vertical j p i := by
  rcases p with ⟨a,b,u⟩
  fin_cases u <;>
    simp [nbrs,index,col,row,fits,vertical] at hp par ⊢ <;> omega

theorem read_left (h : Codes A x) (i k : ℕ) :
    bitAt (x <<< k) i ↔ ∃ p ∈ A, index p + k=i := by
  have r : bitAt (x <<< k) i ↔ k ≤ i ∧ bitAt x (i-k) := by
    simp [bitAt,Nat.testBit_shiftLeft]
  rw [r,h.2]
  constructor
  · rintro ⟨f,p,e,r⟩
    exact ⟨p,e,by omega⟩
  rintro ⟨p,e,u⟩
  exact ⟨by omega,p,e,by omega⟩

theorem read_right (h : Codes A x) (i k : ℕ) :
    bitAt (x >>> k) i ↔ ∃ p ∈ A, index p = i+k := by
  have r : bitAt (x >>> k) i ↔ bitAt x (i+k) := by
    simp [bitAt,Nat.testBit_shiftRight,add_comm]
  exact r.trans (h.2 _)

theorem read_vertical (h : Codes A x) (i j : ℕ) :
    bitAt (liftY j x) i ↔ ∃ p ∈ A, vertical j p i := by
  by_cases e : j%2 = 0
  · simp [liftY,e,vertical,read_left h]
  simp [liftY,e,vertical,read_right h]

theorem around_bits (h : Codes A x) (r : Layer j A) (bound : j ≤ 18) :
    Codes (A.biUnion nbrs) (around j x) := by
  refine ⟨fun p e => fits_grow ((lift_layer r) p e).1 (by omega),?_⟩
  intro i
  rw [around,bit_union,bit_union,read_left h,read_right h,read_vertical h]
  have eq (p : V) (m : p ∈ A) := spokes (fits_grow (r p m).1 bound) (r p m).2 i
  constructor
  · rintro ((⟨p,m,a⟩|⟨p,m,a⟩)|⟨p,m,a⟩)
    · obtain ⟨q,e,f⟩ := (eq p m).mpr (.inl a)
      exact ⟨q,mem_biUnion.mpr ⟨p,m,e⟩,f⟩
    · obtain ⟨q,e,f⟩ := (eq p m).mpr (.inr (.inl a))
      exact ⟨q,mem_biUnion.mpr ⟨p,m,e⟩,f⟩
    obtain ⟨q,e,f⟩ := (eq p m).mpr (.inr (.inr a))
    exact ⟨q,mem_biUnion.mpr ⟨p,m,e⟩,f⟩
  rintro ⟨q,m,f⟩
  obtain ⟨p,g,e⟩ := mem_biUnion.mp m
  rcases (eq p g).mp ⟨q,e,f⟩ with l|l|l
  · exact .inl (.inl ⟨p,g,l⟩)
  · exact .inl (.inr ⟨p,g,l⟩)
  exact .inr ⟨p,g,l⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Guard.lean**

~~~~lean file=lean/Guard.lean
import Grid

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Deadlines
variable {A B : Finset V} {x y i j k L : ℕ} {p q : V}

theorem first_hit (e : p ∈ selected A j) : First A p j := mem_sdiff.mp e

theorem safe_bit (o : origin ∈ A) (nf : Normal A L) (lt : j < L)
    (h : Codes ((due A j).biUnion nbrs) x) (e : p ∈ selected A j) (bound : j ≤ 16) :
    ¬bitAt x (index p) := by
  have m := ((selected_iff o).mp e).1
  have fit := fits_grow ((option_layer A o j) p m).1 (show j+1 ≤ 20 by omega)
  rw [read_bit h fit]
  intro g
  obtain ⟨v,d,f⟩ := mem_biUnion.mp g
  exact no_peer o nf lt (first_hit e) (reverse_nbr f) (obligations A (Nat.le_succ j) d)

theorem single_bit (o : origin ∈ A) (nf : Normal A L) (lt : j < L)
    (h : Codes (wave A j) x) (e : p ∈ selected A j) (bound : j ≤ 16) :
    ¬bitAt (repeated j x) (index p) := by
  have m := ((selected_iff o).mp e).1
  have fit := fits_grow ((option_layer A o j) p m).1 (show j+1 ≤ 20 by omega)
  obtain ⟨z,_,uniq⟩ := one_old nf lt (first_hit e)
  have eq (q : V) (a : q ∈ wave A j)
      (w : index q + 1=index p ∨ index q=index p+1 ∨ vertical j q (index p)) :
      q=z := by
    have y := wave_layer A o j
    have s := spokes (fits_grow (y q a).1 (show j ≤ 18 by omega)) (y q a).2 (index p)
    obtain ⟨r,rq,idx⟩ := s.mpr w
    have rf := (lift_layer y) r (mem_biUnion.mpr ⟨q,a,rq⟩)
    have re := index_eq (fits_grow rf.1 (by omega)) fit idx
    rw [re] at rq
    apply uniq q
    refine ⟨reverse_nbr rq,?_⟩
    cases j with
    | zero => exact a
    | succ k =>
      rw [wave] at a
      exact (mem_sdiff.mp a).1
  rw [repeated,bit_union,bit_inter,bit_inter,bit_union,
    read_left h,read_right h,read_vertical h]
  rintro (⟨⟨u,a,g⟩,v,b,f⟩|⟨q,w⟩)
  · rw [eq u a (.inl g)] at g
    rw [eq v b (.inr (.inl f))] at f
    omega
  obtain ⟨v,b,f⟩ := w
  rw [eq v b (.inr (.inr f))] at f
  unfold vertical at f
  rcases q with ⟨u,a,g⟩|⟨u,a,g⟩
  · rw [eq u a (.inl g)] at g
    omega
  rw [eq u a (.inr (.inl g))] at g
  omega

theorem forbidden (o : origin ∈ A) (nf : Normal A L) (lt : j < L)
    (h : Codes (wave A j) x) (g : Codes ((due A j).biUnion nbrs) y)
    (bound : j ≤ 16) (p : V) (e : p ∈ selected A j) :
    ¬bitAt (y ||| repeated j x) (index p) :=
  fun u => (bit_union.mp u).elim (safe_bit o nf lt g e bound) (single_bit o nf lt h e bound)

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Horizon.lean**

~~~~lean file=lean/Horizon.lean
import Feasible

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset Front
variable {s : Strategy} {A : Finset V} {k m n : ℕ}

theorem persist (stop : Contained (play s m)) (le : m ≤ n) : Contained (play s n) := by
  intro u h v a
  have eq := freeze stop le
  have b : u ∈ burn s m := eq ▸ (show u ∈ burn s n from h)
  rcases stop u b v a with old|z
  · exact Or.inl (burn_mono s le old)
  exact Or.inr (walls_mono s le z)

/-- If there is no containment yet, every step so far has strictly grown. -/
theorem slopes (late : ¬Contained (play s n)) (kn : k ≤ n) :
    (burn s k).card + n ≤ (burn s n).card + k := by
  induction n,kn using Nat.le_induction with
  | base => exact le_rfl
  | succ i le ih =>
    have earlier : ¬Contained (play s i) := fun h => late (persist h (Nat.le_succ i))
    have x := ih earlier
    have y : (burn s i).card < (burn s (i+1)).card := by
      by_contra! bad
      exact late (Bridge.equality (eq_of_subset_of_card_le (burn_mono s (Nat.le_succ i)) bad))
    omega

/-- If a final set has K sites, its last containment step need be sought
    no later than K-488. This uses the certified 556 sites at date 67. -/
theorem saturate (K : ℕ) (hk : 556 ≤ K)
    (small : (burn s (K-488)).card ≤ K) : Contained (play s (K-488)) := by
  by_contra late
  have x := slopes late (show 67 ≤ K-488 by omega)
  have y := reached556 s
  omega

theorem upper (stop : Contained (play s m)) (t : ℕ) : burn s t ⊆ burn s m := by
  rcases le_total t m with h|h
  · exact burn_mono s h
  rw [freeze stop h]

theorem early (stop : Contained (play s m)) :
    556 ≤ (burn s m).card ∧ burn s ((burn s m).card-488) = burn s m := by
  have big := (reached556 s).trans (card_le_card (upper stop 67))
  refine ⟨big,?_⟩
  have small := card_le_card (upper stop ((burn s m).card-488))
  have reset := saturate _ big small
  exact Subset.antisymm (upper stop _) (upper reset _)

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**InnerArea.lean**

~~~~lean file=lean/InnerArea.lean
import Sharp
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {A : Finset V} {s : Strategy} {t u : ℕ}

theorem large_normal (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18)
    (plays : ∀ k ≤ 17, burn s k = ball A k)
    (check : ∀ r : Fin 113, certify 200 113 r.val = true) : 4456 ≤ (burn s 205).card := by
  classical
  by_cases ex : ∃ t < 64, splitAt s t
  · let t := Nat.find ex
    have p : t < 64 ∧ splitAt s t := Nat.find_spec ex
    have prior : ∀ i < t, ¬splitAt s i := fun i h a => Nat.find_min ex h ⟨h.trans p.1,a⟩
    obtain ⟨a,b,c,pat⟩ := orient p.2
    have h := seven pat prior
    by_cases early : t ≤ 45 ∨ t = 46 ∧ 64 ≤ high s t - 2*(t:ℤ)
    · obtain ⟨u,_,late,r,_⟩ := gather (q:=36) p.2 prior (by omega : t ≤ 64) (by omega)
        (normal_early ok nf plays p.2 prior check early)
      rcases le_or_gt u 60 with fast|slow
      · obtain ⟨j,_,lo,hi,ready⟩ := widen (by decide) (by decide : 36 ≤ 60) r fast
        exact envelope (d:=10) ready lo (by decide) (by decide) (by omega) (by decide)
      have r' : Ready s 35 u := ⟨r.1,by have := r.2.1; omega,r.2.2⟩
      exact envelope (d:=5) r' (by omega : 47 ≤ u) (by decide) (by decide) (by omega) (by decide)
    obtain ⟨u,lo,hi,r,x⟩ := gather (q:=35) p.2 prior (by omega : t ≤ 64) (by omega)
      (normal_high ok nf plays p.2 prior check)
    exact envelope (d:=5) r (by omega : 47 ≤ u) (by decide) (by decide) (by omega) (by decide)
  have clean : ∀ i < 64, ¬splitAt s i := fun i h a => ex ⟨i,h,a⟩
  have r := clean_bound s (by decide : 4 ≤ 64) clean (by decide : 2*35 ≤ 64+6)
  exact envelope (d:=5) r (by decide : 47 ≤ 64) (by decide) (by decide) (by decide) (by decide)

theorem site_sharp (s : Strategy) (check : ∀ r : Fin 113, certify 200 113 r.val = true) :
    4285 ≤ (burn s 205).card := by
  obtain ⟨A,p,o,fits,nf,plays,cost⟩ := normalize_game s 205 18 (by decide)
  have early : origin ∈ A ∧ Fits A 17 := ⟨o,fun t e => fits t (by omega)⟩
  have lo : 4456 ≤ (burn p 205).card := large_normal early nf (fun _ h => plays _ (by omega)) check
  rw [show ∑ t ∈ range (18+1), t = 171 by decide] at cost
  exact Nat.le_of_add_le_add_right (show 4285+171 ≤ (burn s 205).card + 171 from lo.trans cost)

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Inspect.lean**

~~~~lean file=lean/Inspect.lean
import Lists
open Bio.hexagonal_grid_firefighter_one_per_turn
open Bio.hexagonal_grid_firefighter_one_per_turn.Front
#print axioms run_order
#print axioms mid_growth
#print axioms split_horizon
#print axioms first_split_bounds
#print axioms final_run_window
#print axioms transfer
#print axioms split_twenty
#print axioms unconditional65
#print axioms reached556
#print axioms conditional944
#print axioms conditional105657

open Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
#print axioms neighbour
#print axioms same
#print axioms replace
#print axioms bounded_iff
#print axioms models
#print axioms equivalent_goals
#print axioms schedule_sites
#print axioms day65

open Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
#print axioms necessary
#print axioms realize
#print axioms saturate
#print axioms exact_set
#print axioms certificate_iff
#eval check {origin}
#print axioms keep_trace
#print axioms brick_test
#print axioms hold
#print axioms restart_alt
#print axioms four_fees
#print axioms three_prices
#print axioms price_advancing
#print axioms price_charged
#print axioms price_deferred
#print axioms pledge_bound
#print axioms settled_ok
#print axioms forecast
#print axioms seen_as_due
#print axioms contact
#print axioms prefix_necessary
#print axioms exchanged_ball
#print axioms exchanged_due
#print axioms normal_form
#print axioms options_wave
#print axioms next_wave
#print axioms one_old
#print axioms no_peer
#print axioms homogeneous
#print axioms correct_seen
#print axioms realize_normal
#print axioms normal_prefix

#print axioms narrow_gap
#print axioms transverse_floor
#print axioms coupled
#print axioms coupled_price
#print axioms unconditional66
#print axioms conditional993
#print axioms economical
#print axioms even_reserve
#print axioms gather
#print axioms envelope
#print axioms pricing
#print axioms guards501
#print axioms sites26818
#print axioms screened
#print axioms screened_large
#print axioms day200
#print axioms day500
#print axioms schedule4285
#print axioms schedule26818
open Bio.hexagonal_grid_firefighter_one_per_turn.Checker
#print axioms close_step
#print axioms branch_complete
#print axioms match_line
#print axioms climb_ok
#print axioms excludes
#print axioms sound
#print axioms normalize_game
#print axioms normal_early
#print axioms site_sharp
#print axioms closed200
#print axioms unconditional201
#print axioms time201
#print axioms sites4285
#print unconditional201
#print sites4285
#check guards501
#check sites26818
#print axioms FiniteMoves.local_edges
#print axioms FiniteMoves.exact_length
#print axioms FiniteMoves.equivalent
#print axioms FiniteMoves.length201
#print axioms FiniteMoves.length501
#print axioms FiniteMoves.population4285
#print axioms FiniteMoves.population26818
#check FiniteMoves.exact_length
#check FiniteMoves.length201
#check FiniteMoves.population4285
~~~~

**JointCost.lean**

~~~~lean file=lean/JointCost.lean
import NormalPrefix

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {k l j m n t : ℕ} {a b c d f : D}

theorem ordered_cost (ne : f ≠ a) (kl : k ≤ l) (lj : l ≤ j)
    (aoff : ¬active s j a) (foff : ¬active s l f)
    (run : ∀ i, k ≤ i → i < j → active s i a) :
    ((front s k {a,f}).card : ℤ) + (seen s k).card + M s k a + M s k f ≤
       k + 2 + M s j a + M s l f := by
  have x : credit s k {a,f} ≤ credit s l {a,f} := credit_mono s {a,f} kl
  have z : credit s l {a} ≤ credit s j {a} := credit_mono s {a} lj
  have y : front s l {a,f} = front s l {a} := by
    rw [Finset.pair_comm,drop_off foff]
  have r := height_run (kl.trans lj) run
  have b := seen_le s j
  have za := short_step s k a
  change 2*M s k a - bonus a ≤ H s k a at za
  have va := bonus_upper s j a
  have vf : M s k f ≤ M s l f := peak_mono _ _ kl
  simp only [credit,y,empty_side aoff,card_empty,mass,sum_pair ne.symm,sum_singleton] at x z
  omega

theorem joint_cost (ne : f ≠ a) (km : k ≤ m) (kn : k ≤ n)
    (aoff : ¬active s m a) (foff : ¬active s n f) :
    ((front s k {a,f}).card : ℤ) + (seen s k).card + M s k a + M s k f ≤
       k + 2 + M s m a + M s n f := by
  obtain ⟨j,kj,jm,aa,ar⟩ := stop_date km aoff
  obtain ⟨l,kl,ln,ff,fr⟩ := stop_date kn foff
  have x : M s j a ≤ M s m a := peak_mono _ _ jm
  have y : M s l f ≤ M s n f := peak_mono _ _ ln
  rcases le_total l j with h|h
  · have := ordered_cost ne kl h aa ff ar
    omega
  rw [Finset.pair_comm]
  have := ordered_cost ne.symm kj h ff aa fr
  omega

theorem any_capacity (s : Strategy) (k : ℕ) (dir : sides a b c) :
    ((front s k {a}).card : ℤ) + M s k a ≤
      M s (k+1) b + M s (k+1) c + bonus a := by
  by_cases yes : active s k a
  · have h := fresh_capacity yes
    rcases dir with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> omega
  rw [empty_side yes,card_empty]
  simp only [Nat.cast_zero,zero_add]
  apply peak_le
  intro p e
  have ep := burn_mono s (Nat.le_succ k) e
  have x : value b p ≤ M s (k+1) b := peak_lb _ ep
  have y : value c p ≤ M s (k+1) c := peak_lb _ ep
  have z := relation a p
  have w : sgn a * bit p ≤ bonus a := by
    rcases (side a p).2 with g|g <;> rw [g] <;>
      unfold sgn bonus <;> split <;> omega
  rcases dir with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> omega

theorem front_join (s : Strategy) (k : ℕ) (A B : Finset D) :
    ((front s k (A ∪ B)).card : ℤ) ≤
      ((front s k A).card : ℤ) + ((front s k B).card : ℤ) := by
  have eq : front s k (A ∪ B) = front s k A ∪ front s k B := by
    ext p
    simp only [front,mem_filter,mem_union]
    grind
  rw [eq]
  exact_mod_cast card_union_le _ _

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Ledger.lean**

~~~~lean file=lean/Ledger.lean
import Calendar

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r m n : ℕ} {a b c d : D}

noncomputable abbrev baseH (s : Strategy) (t : ℕ) (d : D) :=
  H s (lastIdle s t d) d

theorem sign_pattern (e : sides a b c) :
    bonus b = 1 - bonus a ∧ bonus c = 1 - bonus a ∧
    bonus (opp a) = 1 - bonus a ∧ bonus (opp b) = bonus a ∧
    bonus (opp c) = bonus a ∧ (bonus a = 0 ∨ bonus a = 1) := by
  rcases e with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide

theorem lower_bill (s : Strategy) (t : ℕ) (d : D) :
    baseH s t d ≤ 2 * paid s t d + 1 - bonus d := by
  have h := bonus_upper s (lastIdle s t d) d
  rw [(idle_bounds s t d).2.1] at h
  exact h

/-- Three of the split inequalities, in height units, with parity explicit. -/
theorem three_bills (p : pattern s t a b c) :
    H s t a + H s t b + H s t (opp b) + baseH s t (opp a) + 1 ≤ 2*(t:ℤ) ∧
    2*H s t (opp a) + H s t c + baseH s t a + baseH s t b + 1 + bonus a
      ≤ 2*(t:ℤ) + 2*((2*bonus a-1)*((t:ℤ)%2)) ∧
    2*H s t a - H s t b + H s t (opp b) + H s t (opp c) +
      baseH s t (opp a) + baseH s t b + (2*bonus a-1)*((t:ℤ)%2) ≤ 2*(t:ℤ) := by
  obtain ⟨A,B,_,D',_⟩ := split_accounts p
  obtain ⟨b₁,c₁,a₂,b₂,c₂,_⟩ := sign_pattern p.1
  have ha := active_mass p.2.1
  have hb := active_mass p.2.2.1
  have hp := active_mass p.2.2.2.1
  have hq := bonus_upper s t (opp b)
  have hr := bonus_upper s t (opp c)
  have hc := bonus_upper s t c
  have pa := lower_bill s t a
  have pb := lower_bill s t b
  have pp := lower_bill s t (opp a)
  rw [a₂] at hp pp B
  rw [b₁] at hb pb
  rw [b₂] at hq
  rw [c₁] at hc
  rw [c₂] at hr
  refine ⟨?_,?_,?_⟩
  · linarith only [A,ha,hb,hq,pp]
  · linarith only [B,hp,hc,pa,pb]
  · linarith only [D',hb,hq,hr,pp,pb]

theorem combined_bills (p : pattern s t a b c) :
    2*H s t (opp a) + H s t c + baseH s t a + baseH s t b + bonus c ≤ 2*(t:ℤ) ∧
    4*H s t a + H s t b + H s t (opp c) + 2*H s t (opp a) + 3*H s t (opp b)
      + H s t c + 2*baseH s t b + 2*baseH s t (opp a) + 3 ≤ 8*(t:ℤ) ∧
    2*H s t a - H s t b + H s t (opp c) + 6*H s t (opp a) + H s t (opp b)
      + 3*H s t c + 2*baseH s t a + 4*baseH s t b + 2*bonus b + 1 ≤ 8*(t:ℤ) := by
  obtain ⟨A,B,C⟩ := three_bills p
  obtain ⟨b₁,c₁,_,_,_,sign⟩ := sign_pattern p.1
  have u : 0 ≤ baseH s t a := h_lo _ _ _
  have v : 0 ≤ baseH s t (opp a) := h_lo _ _ _
  have pr : (t:ℤ)%2 = 0 ∨ (t:ℤ)%2 = 1 := by omega
  rcases sign with e|e <;> rw [e] at B C b₁ c₁ <;>
    rcases pr with h|h <;> rw [h] at B C <;>
    refine ⟨?_,?_,?_⟩ <;> linarith only [A,B,C,b₁,c₁,u,v]

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Legalize.lean**

~~~~lean file=lean/Legalize.lean
import Schedules

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
open Finset
variable {s : Strategy} {t : ℕ} {p : ℕ → Point}

/-- Encode an adaptive strategy as a fixed schedule. An attempted move on
    a burnt site can always be replaced by a legal (possibly stronger) move. -/
theorem replace (s : Strategy) :
    ∃ p, Legal p ∧ ∀ t, burn (readPlan p) t ⊆ burn s t := by
  classical
  have choices (t : ℕ) : ∃ v : V, v ∉ burn s t ∧
      (s t (burn s t) (walls s t) ∉ burn s t → v = s t (burn s t) (walls s t)) := by
    by_cases h : s t (burn s t) (walls s t) ∈ burn s t
    · obtain ⟨u,e⟩ := (burn s t).exists_notMem
      exact ⟨u,e,fun n => (n h).elim⟩
    exact ⟨_,h,fun _ => rfl⟩
  let a := fun t => Classical.choose (choices t)
  let p := fun t => brick (a t)
  have cert : ∀ t, a t ∉ burn s t ∧
      (s t (burn s t) (walls s t) ∉ burn s t → a t = s t (burn s t) (walls s t)) :=
    fun t => Classical.choose_spec (choices t)
  have tracks (t : ℕ) (v : V) (e : v ∈ walls s t) : brick v ∈ vaccinated p t := by
    induction t with
    | zero => exact (notMem_empty v e).elim
    | succ t ih =>
      rw [protectedStep]
      rw [wall_step] at e
      split at e
      · exact .inr (ih e)
      next n =>
        rcases mem_insert.mp e with z|old
        · left
          change v = cell (brick (a t))
          rw [cell_brick,(cert t).2 n,z]
        exact .inr (ih old)
  have legal : Legal p := fun t h => (cert t).1 (cover tracks t (a t) h)
  exact ⟨p,legal,fun t v h => cover tracks t v ((same legal t v).mpr h)⟩

/-- Equal consecutive burn sets imply containment after that turn.
    Protection on that last turn may have been necessary. -/
theorem equality (e : burn s t = burn s (t+1)) : Contained (play s (t+1)) := by
  intro u h v a
  have old : u ∈ burn s t := e.symm ▸ (show u ∈ burn s (t+1) from h)
  exact spread old a

theorem strict_growth (never : ¬∃ n, Contained (play s n)) (t : ℕ) :
    t < (burn s t).card := by
  induction t with
  | zero => exact card_pos.mpr ⟨origin,origin_burn s 0⟩
  | succ t ih =>
    have more : (burn s t).card < (burn s (t+1)).card := by
      by_contra! e
      exact never ⟨t+1,equality (eq_of_subset_of_card_le (burn_mono s (Nat.le_succ t)) e)⟩
    omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
~~~~

**Levels.lean**

~~~~lean file=lean/Levels.lean
import Explore
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front
variable {A : Finset V} {x h i j k n : ℕ} {p : V}

theorem read_ladder (i d n : ℕ) :
    bitAt (ladder d n) i ↔ ∃ k < n, i=d*k := by
  induction n generalizing i with
  | zero => simp [ladder,bit_zero]
  | succ n ih =>
    have left : bitAt (ladder d n <<< d) i ↔ d ≤ i ∧ bitAt (ladder d n) (i-d) := by
      simp [bitAt,Nat.testBit_shiftLeft]
    have one : bitAt 1 i ↔ i=0 := by
      have a := Nat.testBit_two_pow (n:=0) (m:=i)
      rw [pow_zero] at a
      simp [bitAt,a,eq_comm]
    rw [ladder,bit_union,left,one,ih]
    constructor
    · rintro (⟨ge,k,lt,eq⟩|e)
      · exact ⟨k+1,by omega,by rw [Nat.mul_succ]; omega⟩
      exact ⟨0,by omega,by omega⟩
    rintro ⟨k,e,g⟩
    cases k with
    | zero => right; omega
    | succ k =>
      rw [Nat.mul_succ] at g
      exact Or.inl ⟨by omega,k,by omega,by omega⟩

theorem read_line (i d n z : ℕ) :
    bitAt (ladder d n <<< z) i ↔ ∃ k < n, i=z+d*k := by
  have left : bitAt (ladder d n <<< z) i ↔ z ≤ i ∧ bitAt (ladder d n) (i-z) := by
    simp [bitAt,Nat.testBit_shiftLeft]
  rw [left,read_ladder]
  constructor
  · rintro ⟨lo,k,g,e⟩
    exact ⟨k,g,by omega⟩
  rintro ⟨k,g,e⟩
  exact ⟨by omega,k,g,by omega⟩

def line (j : ℕ) (d : D) (h : ℕ) : ℕ :=
  match d.val with
  | 0 => ladder 64 37 <<< (2112 - 1152 - (h+1))
  | 1 => ladder 66 37 <<< (2112 - 1188 + (h+1))
  | 2 => if h%2 == j%2 then ladder 1 37 <<< (2112 - 18 + 65*((h+2)/2)) else 0
  | 3 => ladder 64 37 <<< (2112 - 1152 + (h+1))
  | 4 => ladder 66 37 <<< (2112 - 1188 - (h+1))
  | _ => if h%2 == j%2 then ladder 1 37 <<< (2112 - 18 - 65*((h+1)/2)) else 0

theorem directions (p : V) :
    height 0 p = -col p - row p ∧ height 1 p = col p - row p ∧
    height 2 p = 2*row p - p.2.2.val ∧ height 3 p = col p + row p ∧
    height 4 p = -col p + row p ∧ height 5 p = -2*row p + p.2.2.val := by
  simp [height,value,sgn,bit,X,Y,Z,col,row]
  omega

set_option maxHeartbeats 1000000 in
theorem match_line (hp : fits p 18) (par : p.2.2.val=(j+1)%2)
    (hh : h ≤ 16) (d : D) :
    bitAt (line j d h) (index p) ↔ height d p = (h:ℤ)+1 := by
  have idx := formula (fits_grow hp (show 18 ≤ 20 by decide))
  obtain ⟨d₀,d₁,d₂,d₃,d₄,d₅⟩ := directions p
  unfold fits at hp
  have r := Int.toNat_of_nonneg (show 0 ≤ row p + 18 by omega)
  have c := Int.toNat_of_nonneg (show 0 ≤ col p + 18 by omega)
  fin_cases d
  · change bitAt (ladder 64 37 <<< (2112 - 1152 - (h+1))) (index p) ↔ height 0 p = _
    rw [read_line]
    constructor
    · rintro ⟨k,hk,e⟩
      omega
    exact fun e => ⟨(row p + 18).toNat,by omega,by omega⟩
  · change bitAt (ladder 66 37 <<< (2112 - 1188 + (h+1))) (index p) ↔ height 1 p = _
    rw [read_line]
    constructor
    · rintro ⟨k,hk,e⟩
      omega
    exact fun e => ⟨(row p + 18).toNat,by omega,by omega⟩
  · change bitAt (if h%2 == j%2 then ladder 1 37 <<< (2112 - 18 + 65*((h+2)/2)) else 0)
      (index p) ↔ height 2 p = _
    split
    · rename_i e
      have := beq_iff_eq.mp e
      rw [read_line]
      constructor
      · rintro ⟨k,hk,w⟩
        omega
      exact fun w => ⟨(col p + 18).toNat,by omega,by omega⟩
    rename_i e
    have a : h%2 ≠ j%2 := fun x => e (beq_iff_eq.mpr x)
    refine ⟨fun z => (bit_zero _ z).elim,?_⟩
    intro z
    exfalso
    omega
  · change bitAt (ladder 64 37 <<< (2112 - 1152 + (h+1))) (index p) ↔ height 3 p = _
    rw [read_line]
    constructor
    · rintro ⟨k,hk,e⟩
      omega
    exact fun e => ⟨(row p + 18).toNat,by omega,by omega⟩
  · change bitAt (ladder 66 37 <<< (2112 - 1188 - (h+1))) (index p) ↔ height 4 p = _
    rw [read_line]
    constructor
    · rintro ⟨k,hk,e⟩
      omega
    exact fun e => ⟨(row p + 18).toNat,by omega,by omega⟩
  change bitAt (if h%2 == j%2 then ladder 1 37 <<< (2112 - 18 - 65*((h+1)/2)) else 0)
    (index p) ↔ height 5 p = _
  split
  · rename_i e
    have := beq_iff_eq.mp e
    rw [read_line]
    constructor
    · rintro ⟨k,hk,w⟩
      omega
    exact fun w => ⟨(col p + 18).toNat,by omega,by omega⟩
  rename_i e
  have a : h%2 ≠ j%2 := fun x => e (beq_iff_eq.mpr x)
  refine ⟨fun z => (bit_zero _ z).elim,?_⟩
  intro z
  exfalso
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Lists.lean**

~~~~lean file=lean/Lists.lean
import Roll
namespace Bio.hexagonal_grid_firefighter_one_per_turn.FiniteMoves
open Finset Bridge Deadlines Front Checker
variable {p : ℕ → Point} {n : ℕ} {z : State} {s : Strategy} {moves : List Vertex}

theorem exact_run (yes : checkCertificate (0,0) moves = true) :
    ∃ p : ℕ → Point, play (0,0) moves = some (record p moves.length) ∧
      Contained (Bio.hexagonal_grid_firefighter_one_per_turn.play (readPlan p) moves.length) := by
  obtain ⟨p,e⟩ := from_list moves
  refine ⟨p,?_⟩
  unfold checkCertificate at yes
  cases h : play (0,0) moves with
  | none => simp [h] at yes
  | some z =>
    have eq : z = record p moves.length := row_ok (by rw [e,h])
    rw [eq] at h
    rw [h] at yes
    exact ⟨congrArg some eq,(accept p moves.length).mp (of_decide_eq_true yes)⟩

theorem legal_list (stop : Contained (Bio.hexagonal_grid_firefighter_one_per_turn.play s n)) :
    ∃ p, checkCertificate (0,0) (row p n) = true ∧
      play (0,0) (row p n) = some (record p n) ∧
      (record p n).infected = (burn s n).image brick := by
  obtain ⟨p,legal,tracked,defended⟩ := keep_tracks stop
  have id : burn (readPlan p) n = burn s n := by
    ext v
    rw [← same legal,tracked]
  have now : Contained (Bio.hexagonal_grid_firefighter_one_per_turn.play (readPlan p) n) := by
    intro u m v e
    rw [show (Bio.hexagonal_grid_firefighter_one_per_turn.play (readPlan p) n).1 =
      burn s n from id] at m ⊢
    exact (stop u m v e).imp_right (fun h => ((tracePlan legal n).1 v).mpr (defended n v h))
  refine ⟨p,?_,valid legal _,?_⟩
  · rw [checkCertificate,valid legal]
    exact decide_eq_true ((accept p n).mpr now)
  exact congrArg (fun S : Finset V => S.image brick) id

theorem exact_length (A : Finset V) (n : ℕ) :
    (∃ (moves : List Vertex) (z : State), moves.length = n ∧
      checkCertificate (0,0) moves = true ∧ play (0,0) moves = some z ∧
      z.infected = A.image brick) ↔
    ∃ s, Contained (Bio.hexagonal_grid_firefighter_one_per_turn.play s n) ∧ burn s n = A := by
  constructor
  · rintro ⟨moves,z,rfl,yes,h,f⟩
    obtain ⟨p,g,stop⟩ := exact_run yes
    rw [g] at h
    rw [← Option.some.inj h] at f
    refine ⟨readPlan p,stop,?_⟩
    change (burn (readPlan p) moves.length).image brick = _ at f
    ext v
    exact image_iff.symm.trans (by rw [f,image_iff])
  rintro ⟨s,stop,rfl⟩
  obtain ⟨p,yes,h,e⟩ := legal_list stop
  exact ⟨row p n,record p n,row_length _ _,yes,h,e⟩

theorem equivalent :
    OneContainable ↔ Bio.hexagonal_grid_firefighter_one_per_turn.OneContainable := by
  rw [Bridge.models]
  constructor
  · rintro ⟨moves,yes⟩
    obtain ⟨p,_,stop⟩ := exact_run yes
    exact ⟨readPlan p,_,stop⟩
  rintro ⟨s,n,stop⟩
  obtain ⟨p,yes,_⟩ := legal_list stop
  exact ⟨_,yes⟩

theorem length201 (yes : checkCertificate (0,0) moves = true) : 201 ≤ moves.length := by
  obtain ⟨p,_,stop⟩ := exact_run yes
  exact time201 stop

theorem length501 (test : Absent 500 37) (yes : checkCertificate (0,0) moves = true) :
    501 ≤ moves.length := by
  obtain ⟨p,_,stop⟩ := exact_run yes
  exact (guards501 test stop).trans ((card_le_card (rim_walls stop)).trans (walls_card _ _))

theorem population {n M : ℕ} (low : ∀ p, M ≤ (burn p n).card)
    (enough : n ≤ moves.length) (ok : play (0,0) moves = some z) : M ≤ z.infected.card := by
  obtain ⟨p,e⟩ := from_list moves
  have id : z = record p moves.length := row_ok (by rw [e,ok])
  rw [id,record,card_image_of_injective _ injective]
  exact (low _).trans (card_le_card (burn_mono _ enough))

theorem population4285 (enough : 205 ≤ moves.length) (ok : play (0,0) moves = some z) :
    4285 ≤ z.infected.card := population sites4285 enough ok

theorem population26818 (test : Absent 500 37) (enough : 505 ≤ moves.length)
    (ok : play (0,0) moves = some z) : 26818 ≤ z.infected.card :=
  population (fun p => sites26818 p test) enough ok

end Bio.hexagonal_grid_firefighter_one_per_turn.FiniteMoves
~~~~

**Middle.lean**

~~~~lean file=lean/Middle.lean
import JointCost

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {k j r t : ℕ} {a b c d f : D}

/-- Simultaneously pay for the next pauses of a,c and the final run of the
    isolated direction, measured just before its last stationary turn. -/
theorem stop_charge (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (eq : k+1 = lastIdle s t (opp a)) :
    ((front s k {a,c}).card : ℤ) + (seen s k).card + M s k a + M s k c
       + 2*M s k (opp a) + paid s t b + bonus a ≤ 2*(k:ℤ)+3 := by
  have kn : k < lastIdle s t (opp a) := by omega
  obtain ⟨j,kj,eqj,stop⟩ := prev_idle (kn.trans (run_order p prior).2)
  have le := (idle_bounds s t (opp a)).1
  have ca : c ≠ a := by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  have ch := joint_cost ca kj (kn.le.trans le) stop (pat_quiet p).1
  have h : M s j a ≤ paid s t a := by
    rw [← (idle_bounds s t a).2.1]
    exact peak_mono _ _ (by omega)
  have lo := short_step s k (opp a)
  change 2*M s k (opp a) - bonus (opp a) ≤ H s k (opp a) at lo
  have mo : H s k (opp a) ≤ baseH s t (opp a) := height_mono s _ kn.le
  have hi := bonus_upper s t (opp a)
  have run := idle_run s t (opp a)
  have b₁ := (split_accounts p).2.1
  have sign := (sign_pattern p.1).2.2.1
  omega

theorem four_mass (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (eq : k+1 = lastIdle s t (opp a)) :
    2*(M s k a + M s k c + M s k (opp a) + M s k (opp c)) +
       2*paid s t b + paid s k (opp b) ≤ 2*(k:ℤ) + M s (k+1) b := by
  have letters : a ≠ c ∧ a ≠ opp a ∧ a ≠ opp c ∧ c ≠ opp a ∧ c ≠ opp c ∧
      opp a ≠ opp c ∧ b ≠ opp b ∧ b ≠ a ∧ b ≠ c ∧ b ≠ opp a ∧ b ≠ opp c ∧
      opp b ≠ a ∧ opp b ≠ c ∧ opp b ≠ opp a ∧ opp b ≠ opp c := by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  obtain ⟨ac,ad,af,cd,cf,df,be,ba,bc,bd,bf,ea,ec,ed,ef⟩ := letters
  have angles : sides (opp c) b (opp a) := by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
  obtain ⟨j,_,e,off⟩ := prev_idle (show k < lastIdle s t (opp a) by omega)
  rw [show j=k by omega] at off
  have h := history (c:=a) (n:=k) s k {b,opp b} {a,c,opp a,opp c} (by
    intro i e
    rcases mem_insert.mp e with rfl|z
    · simp [ba,bc,bd,bf]
    rw [mem_singleton.mp z]
    simp [ea,ec,ed,ef]) (by simp) (by simp)
    (fun i _ => by have := pause_cases s k i; omega)
  have sub : front s k {a,c,opp a,opp c} = front s k ({a,c} ∪ {opp c}) := by
    symm
    apply restricted (by intro i hi; simp at hi ⊢; tauto)
    intro i hi act
    simp only [mem_insert,mem_singleton,mem_union] at hi ⊢
    rcases hi with g|g|g|g
    · exact Or.inl (Or.inl g)
    · exact Or.inl (Or.inr g)
    · exact (off (g ▸ act)).elim
    · exact Or.inr g
  have equal : paid s k b = paid s t b := by
    have q := (run_order p prior).1
    have u := (idle_bounds s t (opp a)).1
    rw [← (idle_bounds s k b).2.1,← (idle_bounds s t b).2.1,
       calendar_fixed (show lastIdle s t b ≤ k by omega) (by omega)]
  rw [credit,sub,sum_pair be,equal] at h
  simp [mass,ac,ad,af,cd,cf,df] at h
  have x := front_join s k {a,c} {opp c}
  simp at x
  have y := any_capacity s k angles
  rw [stationary off,(sign_pattern p.1).2.2.2.2.1] at y
  have z := stop_charge p prior eq
  omega

theorem narrow_gap (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (rk : r < lastIdle s t (opp a)) :
    2*extra s r b + 2*paid s t b + 2*paid s (lastIdle s t (opp a)-1) (opp b) +
        (lastIdle s t b : ℤ) ≤ (lastIdle s t (opp a) : ℤ) + 5 := by
  obtain ⟨k,kr,eq,_⟩ := prev_idle rk
  have h := four_mass p prior eq
  have z := other_axes s b kr (fun j u => prior j (by
    have le := (idle_bounds s t (opp a)).1
    omega))
  rw [side_high s k p.1] at z
  have a₁ := bonus_upper s k a
  have a₂ := bonus_upper s k (opp a)
  have c₁ := bonus_upper s k c
  have c₂ := bonus_upper s k (opp c)
  obtain ⟨_,sc,sd,_,sf,_⟩ := sign_pattern p.1
  have bv := (run_order p prior).1
  have u : H s (k+1) b + lastIdle s t b = baseH s t b + (k+1:ℕ) :=
    height_run (by omega) (fun i x y =>
      (idle_bounds s t b).2.2 i x (y.trans_le (by rw [eq]; exact (idle_bounds s t _).1)))
  have bound := short_step s (k+1) b
  change 2*M s (k+1) b - bonus b ≤ H s (k+1) b at bound
  have w := lower_bill s t b
  rw [show lastIdle s t (opp a)-1 = k by omega]
  unfold extra
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Minimum.lean**

~~~~lean file=lean/Minimum.lean
import Exchange
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset
variable {A : Finset V} {d t L K : ℕ} {w x y : V}

theorem before_swap (o : origin ∈ A) (hit : First A w d) (h : t ≤ d) :
    due (swapIn A d w) (t+1) ⊆ (due A (t+1)).erase w :=
  fun _ e => (exchanged_due o hit e).resolve_right (fun z => (not_lt_of_ge h) z.1)

theorem swap_load (o : origin ∈ A) (hit : First A w d)
    (small : (spare A d w).card ≤ 1) (t : ℕ) :
    (due (swapIn A d w) t).card ≤ (due A t).card := by
  cases t with
  | zero => exact le_rfl
  | succ t =>
    rcases le_or_gt t d with h|h
    · exact (card_le_card (before_swap o hit h)).trans card_erase_le
    have sub : due (swapIn A d w) (t+1) ⊆ (due A (t+1)).erase w ∪ spare A d w :=
      fun _ e => mem_union.mpr ((exchanged_due o hit e).imp_right And.right)
    have old := obligations A (show d+1 ≤ t+1 by omega) hit.1
    have left := card_erase_add_one old
    have cost := (card_le_card sub).trans (card_union_le _ _)
    omega

def weight (A : Finset V) (L : ℕ) := ∑ t ∈ range (L+1), (due A t).card

def Normal (A : Finset V) (L : ℕ) : Prop :=
  ∀ d < L, ∀ w, First A w d → 2 ≤ (spare A d w).card

theorem cheaper (o : origin ∈ A) (hit : First A w d)
    (small : (spare A d w).card ≤ 1) (lt : d < L) :
    weight (swapIn A d w) L < weight A L := by
  have e := card_le_card (before_swap o hit le_rfl)
  have f := card_erase_add_one hit.1
  exact sum_lt_sum (fun t _ => swap_load o hit small t)
    ⟨d+1,mem_range.mpr (by omega),by omega⟩

/-- The representative need only be normal through the depth being searched.
    Minimize a natural number, with no a priori coordinate bound. -/
theorem normal_form (someSet : ∃ A, Eligible A K) (L : ℕ) :
    ∃ A, Eligible A K ∧ Normal A L := by
  classical
  have ex : ∃ n, ∃ A, Eligible A K ∧ weight A L = n := by
    obtain ⟨A,h⟩ := someSet
    exact ⟨_,A,h,rfl⟩
  obtain ⟨A,h,eq⟩ := Nat.find_spec ex
  refine ⟨A,h,?_⟩
  intro d lt w first
  by_contra! bad
  have small : (spare A d w).card ≤ 1 := by omega
  have survive : Eligible (swapIn A d w) K := by
    refine ⟨already h.1 (balls A (Nat.zero_le (d+2)) (mem_singleton_self _)),?_⟩
    intro t
    have p := swap_load h.1 first small t
    exact ⟨p.trans (h.2 t).1,p.trans (h.2 t).2⟩
  exact Nat.find_min ex ((cheaper h.1 first small lt).trans_eq eq)
    ⟨_,survive,rfl⟩

/-- At most one neighbour is an early contact or already on the guard list. -/
theorem unique_contact (nf : Normal A L) (lt : d < L) (h : First A w d)
    (xw : x ∈ nbrs w) (yw : y ∈ nbrs w)
    (hx : x ∈ ball A (d+2) ∪ due A (d+1))
    (hy : y ∈ ball A (d+2) ∪ due A (d+1)) : x = y := by
  by_contra ne
  let T := ball A (d+2) ∪ due A (d+1)
  have s : ({x,y} : Finset V) ⊆ nbrs w ∩ T := by
    intro v e
    rcases mem_insert.mp e with rfl|q
    · exact mem_inter.mpr ⟨xw,hx⟩
    rw [mem_singleton.mp q]
    exact mem_inter.mpr ⟨yw,hy⟩
  have two := (card_pair ne).symm.le.trans (card_le_card s)
  have n := nf d lt w h
  change 2 ≤ (nbrs w \ T).card at n
  have z := card_sdiff_add_card_inter (nbrs w) T
  rw [three] at z
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**NormalPrefix.lean**

~~~~lean file=lean/NormalPrefix.lean
import Blocks

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset Front

/-- The mathematical reduction used by both standalone finite searches.
    No compiled search results or reachability tables are assumed. -/
theorem normal_prefix {s : Strategy} {m K : ℕ} (stop : Contained (play s m))
    (bound : (rim (burn s m)).card ≤ K) (L : ℕ) :
    ∃ (A : Finset V) (q : Strategy) (t : ℕ) (a b c : D),
      Eligible A K ∧ Normal A (L+1) ∧
      (∀ r ≤ L, burn q r = ball A r) ∧
      (∀ r < L, seen q r = due A (r+1)) ∧
      splitAt q t ∧ (∀ i < t, ¬splitAt q i) ∧ sides a b c ∧
      (∀ i < t, 3 ≤ (moves q i).card) ∧
      ∀ r, 0 < r → r ≤ t → settled q r a b c ∨ advancing q r a b c K ∨ deferred q r a b c K := by
  obtain ⟨A,ok,norm⟩ := normal_form (K:=K) ⟨_,eligible_of stop bound⟩ (L+1)
  obtain ⟨q,n,freezeQ,small,B,G⟩ := realize_normal ok L
  obtain ⟨t,a,b,c,h⟩ := prefix_necessary freezeQ small
  exact ⟨A,q,t,a,b,c,ok,norm,B,G,h⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**OneTurn.lean**

~~~~lean file=lean/OneTurn.lean
import Fare
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {s : Strategy} {A : Finset V} {t j K m : ℕ} {a b c : D} {h : Rise}
  {board activeSet guards banned left : ℕ} {f : ℕ → ℕ → Bool}

def newSites (j activeSet board guards : ℕ) :=
  minus (around j activeSet) (board ||| guards)

theorem candidates (o : origin ∈ A) (lim : j ≤ 16)
    (hb : Codes (ball A j) board) (hf : Codes (wave A j) activeSet)
    (hg : Codes (due A j) guards) :
    Codes (options A j) (newSites j activeSet board guards) := by
  rw [options_wave]
  exact minus_bits (around_bits hf (wave_layer A o j) (by omega)) (union_bits hb hg)

theorem phase (perm : Permits s t K a b c)
    (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i) (mh : Matches h s j)
    (jt : j ≤ lastIdle s t a) {rest : Bool}
    (go : (decide (4 ≤ j ∧ K < (fee j h).1 ∧ j ≤ 2*surplus j h) ||
      ((decide (j < 4) || decide (j ≤ spare j h)) && rest)) = true) :
    j+1 ≤ lastIdle s t a ∧ rest = true := by
  rcases Bool.or_eq_true_iff.mp go with x|x
  · obtain ⟨late,low,many⟩ := of_decide_eq_true x
    exact False.elim (not_lt_of_ge (valid_price perm p prior mh jt late many) low)
  obtain ⟨ok,end'⟩ := Bool.and_eq_true_iff.mp x
  refine ⟨?_,end'⟩
  by_cases e : 4 ≤ j
  · have wide : j ≤ spare j h :=
      of_decide_eq_true ((Bool.or_eq_true_iff.mp ok).resolve_left
        (fun z => (not_lt_of_ge e) (of_decide_eq_true z)))
    exact no_restart p prior mh jt e wide
  have := final_start p prior
  omega

theorem one_round (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18) (lim : j ≤ 16)
    (hb : Codes (ball A j) board) (hf : Codes (wave A j) activeSet)
    (hg : Codes (due A j) guards) (hw : Codes ((due A j).biUnion nbrs) banned)
    (sl : left + (due A j).card = j)
    (go : branch j board (banned ||| repeated j activeSet) f 48
      (newSites j activeSet board guards) 0 (left+1) = true) :
    ∃ selectedBits avail, Codes (selected A j) selectedBits ∧
      avail + (due A (j+1)).card = j+1 ∧ f selectedBits avail = true := by
  have ht : selected A j ⊆ options A j := fun _ m => ((selected_iff ok.1).mp m).1
  have eq : selected A j ∩ options A j = selected A j := inter_eq_left.mpr ht
  have cho : (selected A j).card = (due A (j+1)).card - (due A j).card :=
    card_sdiff_of_subset (obligations A (Nat.le_succ j))
  have size := ok.2 (j+1) (by omega)
  have mono : (due A j).card ≤ (due A (j+1)).card := card_le_card (obligations A (Nat.le_succ j))
  let next := j+1-(due A (j+1)).card
  have cc : left+1 = (selected A j ∩ options A j).card + next := by
    rw [eq]
    unfold next
    omega
  have ban := forbidden ok.1 nf (by omega : j < 18) hf hw (by omega)
  obtain ⟨x,e,hx⟩ := branch_complete ok.1 nf (by omega) lim hb ban (Subset.rfl)
    (candidates ok.1 lim hb hf hg) empty_bits (by rw [empty_union,eq]) cc go
  exact ⟨x,next,e,by unfold next; omega,hx⟩

theorem update (o : origin ∈ A) (lim : j ≤ 16) (x : ℕ)
    (hb : Codes (ball A j) board) (hf : Codes (wave A j) activeSet)
    (hg : Codes (due A j) guards) (hw : Codes ((due A j).biUnion nbrs) banned)
    (cur : Codes (selected A j) x) :
    let fresh := minus (newSites j activeSet board guards) x
    Codes (ball A (j+1)) (board ||| fresh) ∧
    Codes (wave A (j+1)) fresh ∧ Codes (due A (j+1)) (guards ||| x) ∧
    Codes ((due A (j+1)).biUnion nbrs) (banned ||| around (j+1) x) := by
  have e := minus_bits (candidates o lim hb hf hg) cur
  rw [← next_wave o] at e
  have layer := narrow (option_layer A o j)
    (show selected A j ⊆ options A j from fun _ h => ((selected_iff o).mp h).1)
  have b := union_bits hb e
  rw [← (accumulate A j).1] at b
  have g := union_bits hg cur
  rw [← (accumulate A j).2] at g
  refine ⟨b,e,g,?_⟩
  rw [(accumulate A j).2,union_biUnion]
  exact union_bits hw (around_bits cur layer (by omega))

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Ordering.lean**

~~~~lean file=lean/Ordering.lean
import Ledger
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r u m n : ℕ} {a b c d : D}

/-- Excess of the four heights transverse to d over twice the elapsed time. -/
noncomputable def extra (s : Strategy) (t : ℕ) (d : D) : ℤ :=
  high s t - H s t d - H s t (opp d) - 2*(t:ℤ)

theorem idle_run (s : Strategy) (t : ℕ) (d : D) :
    H s t d + lastIdle s t d = baseH s t d + t :=
  uninterrupted le_rfl (idle_bounds s t d).1

theorem middle_positive (p : pattern s t a b c) : 0 < lastIdle s t (opp a) := by
  have B := (split_accounts p).2.1
  have m := nonneg s t c
  have x := bill_nonneg s t a
  have y := bill_nonneg s t b
  have u := bonus_upper s t (opp a)
  have h := idle_run s t (opp a)
  have w : 0 ≤ baseH s t (opp a) := h_lo _ _ _
  omega

/-- If the earliest uninterrupted run of a,b has started by the
    isolated direction's last stop, the other run must start later. -/
theorem not_middle_last (p : pattern s t a b c)
    (prior : ∀ k < t, ¬splitAt s k)
    (x : lastIdle s t a ≤ lastIdle s t (opp a))
    (y : lastIdle s t b ≤ lastIdle s t (opp a)) : False := by
  let d := lastIdle s t (opp a)
  have le : d ≤ t := (idle_bounds s t (opp a)).1
  have e := (four_before s c (t:=d) (fun i h => prior i (lt_of_lt_of_le h le))).1
  rw [side_high s d p.1] at e
  have q := (three_bills p).1
  have h := height_mono s (opp b) le
  have l := uninterrupted x le
  have r := uninterrupted y le
  change H s t a + H s t b + H s t (opp b) + H s d (opp a) + 1 ≤ 2*(t:ℤ) at q
  linarith only [e,q,h,l,r]

/-- If a and b are both restarted after the isolated direction, the
    excess on the other four heights already violates the second bill. -/
theorem not_middle_first (p : pattern s t a b c)
    (prior : ∀ k < t, ¬splitAt s k)
    (x : lastIdle s t (opp a) ≤ lastIdle s t a)
    (y : lastIdle s t (opp a) ≤ lastIdle s t b) : False := by
  let d := lastIdle s t (opp a)
  have le : d ≤ t := (idle_bounds s t (opp a)).1
  have e := (four_before s c (t:=d) (fun i h => prior i (lt_of_lt_of_le h le))).2
    (middle_positive p)
  rw [side_high s d p.1] at e
  have q := (combined_bills p).1
  have h := height_mono s c le
  have l : H s d a ≤ baseH s t a := height_mono _ _ x
  have r : H s d b ≤ baseH s t b := height_mono _ _ y
  have z := corner s d p.1
  have f : H s t (opp a) + d = H s d (opp a) + t := idle_run _ _ _
  linarith only [e,q,h,l,r,z,f]

/-- Additional height in directions off the doubled axis. -/
theorem side_track (e : sides a b c) (le : m ≤ t) (prior : ∀ k < t, ¬splitAt s k) :
    H s m b + H s m (opp b) + H s m c + H s m (opp c) + 2*(t:ℤ) ≤
    H s t b + H s t (opp b) + H s t c + H s t (opp c) + 2*(m:ℤ) := by
  have f := other_axes s a le prior
  rw [side_high s m e,side_high s t e] at f
  linarith only [f]

theorem adjacent_last_left (p : pattern s t a b c)
    (prior : ∀ k < t, ¬splitAt s k)
    (x : lastIdle s t a ≤ lastIdle s t (opp a))
    (y : lastIdle s t (opp a) ≤ lastIdle s t b) : False := by
  let d := lastIdle s t (opp a)
  have le : d ≤ t := (idle_bounds s t (opp a)).1
  have early : ∀ i < d, ¬splitAt s i := fun i h => prior i (lt_of_lt_of_le h le)
  have e := (four_before s c early).1
  have f := (four_before s b early).1
  rw [side_high s d p.1] at e f
  have q := (combined_bills p).2.1
  have h := height_mono s (opp b) le
  have l := uninterrupted x le
  have r : H s d b ≤ baseH s t b := height_mono _ _ y
  have z : H s t (opp a) + d = H s d (opp a) + t := idle_run _ _ _
  have w := side_track p.1 le prior
  have g : baseH s t (opp a) = H s d (opp a) := rfl
  linarith only [e,f,q,h,l,r,z,w,g]

theorem adjacent_last_right (p : pattern s t a b c)
    (prior : ∀ k < t, ¬splitAt s k)
    (x : lastIdle s t (opp a) ≤ lastIdle s t a)
    (y : lastIdle s t a ≤ lastIdle s t b) : False := by
  let d := lastIdle s t a
  let j := lastIdle s t b
  have le : d ≤ t := (idle_bounds s t a).1
  have le' : j ≤ t := (idle_bounds s t b).1
  have early : ∀ i < d, ¬splitAt s i := fun i h => prior i (lt_of_lt_of_le h le)
  have e := (four_before s c early).1
  have f := (four_before s b early).1
  rw [side_high s d p.1] at e f
  have q := (combined_bills p).2.2
  have h := height_mono s c le
  have l : H s t (opp a) + d = H s d (opp a) + t := uninterrupted x le
  have r : H s t (opp a) + j = H s j (opp a) + t := uninterrupted (x.trans y) le'
  have z : H s t a + d = H s d a + t := idle_run _ _ _
  have g : H s t b + j = H s j b + t := idle_run _ _ _
  have w := side_track p.1 le prior
  have j₁ : H s d (opp c) ≤ H s j (opp c) := height_mono _ _ y
  have j₂ := corner s j (show sides a c b from
    p.1.elim (fun h => Or.inr ⟨h.2,h.1⟩) (fun h => Or.inl ⟨h.2,h.1⟩))
  have x₁ : baseH s t a = H s d a := rfl
  have x₂ : baseH s t b = H s j b := rfl
  linarith only [e,f,q,h,l,r,z,g,w,j₁,j₂,x₁,x₂]

/-- At the first split the direction b began its final run first, the
    isolated direction next, and its opposite a last. -/
theorem run_order (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    lastIdle s t b < lastIdle s t (opp a) ∧ lastIdle s t (opp a) < lastIdle s t a := by
  rcases le_total (lastIdle s t a) (lastIdle s t (opp a)) with u|u
  · rcases le_total (lastIdle s t b) (lastIdle s t (opp a)) with v|v
    · exact False.elim (not_middle_last p prior u v)
    exact False.elim (adjacent_last_left p prior u v)
  have v := not_lt.mp (show ¬lastIdle s t (opp a) < lastIdle s t b from
    fun h => not_middle_first p prior u h.le)
  constructor
  · exact lt_of_not_ge (not_middle_first p prior u)
  exact lt_of_not_ge (fun h => not_middle_last p prior h v)

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Oriented.lean**

~~~~lean file=lean/Oriented.lean
import OneTurn
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {s : Strategy} {A : Finset V} {t j K m : ℕ} {a b c : D} {h : Rise}

theorem lift_trial (h : Rise) (rel : sides a b c)
    (e : trial K j (atDir h a) (atDir h b) (atDir h c) (atDir h (opp a))
        (atDir h (opp b)) (atDir h (opp c)) = true) :
    tested K j h = true := by
  unfold tested both
  simp only [Bool.or_eq_true]
  rcases rel with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;>
    first
    | exact Or.inr (.inl e)
    | exact Or.inr (.inr e)
    | exact Or.inl (.inr (.inl e))
    | exact Or.inl (.inr (.inr e))
    | exact Or.inl (.inl (.inr (.inl e)))
    | exact Or.inl (.inl (.inr (.inr e)))
    | exact Or.inl (.inl (.inl (.inr (.inl e))))
    | exact Or.inl (.inl (.inl (.inr (.inr e))))
    | exact Or.inl (.inl (.inl (.inl (.inr (.inl e)))))
    | exact Or.inl (.inl (.inl (.inl (.inr (.inr e)))))
    | exact Or.inl (.inl (.inl (.inl (.inl (.inl e)))))
    | exact Or.inl (.inl (.inl (.inl (.inl (.inr e)))))

set_option maxHeartbeats 2000000 in
theorem trial_ok (perm : Permits s t K a b c)
    (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (mh : Matches h s j) (jt : j ≤ lastIdle s t a) :
    tested K j h = true := by
  apply lift_trial h p.1
  simp only [trial,Bool.or_eq_true,Bool.and_eq_true,decide_eq_true_eq,beq_iff_eq]
  have ha := mh a
  have hb := mh b
  have hc := mh c
  have hd := mh (opp a)
  have he := mh (opp b)
  have hf := mh (opp c)
  have le := jt.trans (idle_bounds s t a).1
  rcases le_total (lastIdle s t (opp a)) j with nj|jn
  · left; left
    have z := middle_budget p
    have x := idle_run s t (opp a)
    have y := uninterrupted nj le
    have l : H s j a ≤ baseH s t a := height_mono s _ jt
    have u := height_mono s c le
    omega
  have bill := perm.1
  rcases le_total (lastIdle s t b) j with vj|jv
  · left; right
    have par := parity_fixed p.2.2.1 vj le
    obtain ⟨x,y,z⟩ := price_advancing p prior jn vj
    refine ⟨by omega,?_⟩
    rcases bill with w|w|w <;> omega
  right
  have b₀ : H s j b ≤ baseH s t b := height_mono _ _ jv
  obtain ⟨x,y,z⟩ := price_deferred p prior jn _ _ _ b₀
    (height_mono s (opp b) le) (height_mono s c le)
  rcases bill with w|w|w <;> omega

theorem reject_no (perm : Permits s t K a b c)
    (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (mh : Matches h s j) (jt : j ≤ lastIdle s t a) :
    reject K j h ≠ true := by
  rw [ne_eq,reject,Bool.and_eq_true,decide_eq_true_eq,Bool.or_eq_true,decide_eq_true_eq,
    trial_ok perm p prior mh jt]
  rintro ⟨late,hyp⟩
  rcases hyp with ⟨lo,hi⟩|g
  · exact not_lt_of_ge (valid_price perm p prior mh jt late hi) lo
  contradiction

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**OuterArea.lean**

~~~~lean file=lean/OuterArea.lean
import InnerArea
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset Deadlines
variable {s : Strategy} {t : ℕ} {A : Finset V}

theorem pricing (test : Absent 500 37) (o : origin ∈ A) (fits : Fits A 37)
    (nf : Normal A 38) (playA : ∀ r ≤ 37, burn s r = ball A r)
    (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) :
    165 ≤ high s t - 2*(t:ℤ) ∧
    ∀ i, 1989 ≤ 10*(high s t - 2*(t:ℤ) + extra s t i + 1) + 2*(t:ℤ) := by
  obtain ⟨a,b,c,p⟩ := orient sp
  obtain ⟨d,_,low⟩ := exists_min_image univ (span s t) univ_nonempty
  have fee : 1000 < split_price s t d := by
    by_contra! small
    obtain ⟨v,eq,id⟩ := side_cases p d
    have ticket : split_price s t a ≤ 1000 ∨ split_price s t b ≤ 1000 ∨
        split_price s t c ≤ 1000 := by
      unfold split_price at *
      rcases eq with rfl|rfl|rfl <;> omega
    exact test_prefix test o fits nf playA sp prior p.1
      (fun _ pos rt => forecast167 p prior pos rt ticket)
  have late := (first_split_bounds sp prior).1
  have e := prior_surplus s t (by omega) prior d
  unfold split_price at fee
  refine ⟨by omega,?_⟩
  intro i
  have x := smallest_pair s t d (fun v => low v (mem_univ _)) i
  have y := prior_surplus s t (by omega) prior i
  unfold extra at x ⊢
  unfold span at *
  omega

set_option maxHeartbeats 1500000 in
theorem rise27559 (test : Absent 500 37) (o : origin ∈ A) (fits : Fits A 37)
    (nf : Normal A 38) (playA : ∀ r ≤ 37, burn s r = ball A r) :
    27559 ≤ (burn s 505).card := by
  classical
  by_cases ex : ∃ t < 164, splitAt s t
  · let t := Nat.find ex
    have p : t < 164 ∧ splitAt s t := Nat.find_spec ex
    have prior : ∀ i < t, ¬splitAt s i := fun i h a => Nat.find_min ex h ⟨h.trans p.1,a⟩
    obtain ⟨ht,x⟩ := pricing test o fits nf playA p.2 prior
    rcases le_or_gt t 99 with a99|a99
    · exact band (q:=91) (v:=91) (d:=28) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 109 with a109|a109
    · exact band (q:=90) (v:=100) (d:=24) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 119 with a119|a119
    · exact band (q:=89) (v:=110) (d:=20) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 129 with a129|a129
    · exact band (q:=88) (v:=120) (d:=16) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 139 with a139|a139
    · exact band (q:=87) (v:=130) (d:=12) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 149 with a149|a149
    · exact band (q:=86) (v:=140) (d:=8) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide)
    have z := (first_split_bounds p.2 prior).1
    have h := prefix_five s t (by omega) prior
    exact band (q:=85) (v:=150) (d:=4) (by decide) p.2 prior (by omega) (by omega) (by omega)
      (high168 test o fits nf playA p.2 prior) (by decide) (by decide) (by decide)
  have clean : ∀ i < 164, ¬splitAt s i := fun i h a => ex ⟨i,h,a⟩
  have r := clean_bound s (by decide : 4 ≤ 164) clean (by decide : 2*85 ≤ 164+6)
  exact envelope (d:=4) r (by decide : 150 ≤ 164) (by decide) (by decide) (by decide) (by decide)

theorem sites26818 (s : Strategy) (test : Absent 500 37) :
    26818 ≤ (burn s 505).card := by
  obtain ⟨A,p,o,fits,nf,plays,cost⟩ := Checker.normalize_game s 505 38 (by decide)
  have early : Fits A 37 := fun t e => fits t (by omega)
  have lo : 27559 ≤ (burn p 505).card := rise27559 test o early nf (fun _ h => plays _ (by omega))
  rw [show ∑ t ∈ range (38+1), t = 741 by decide] at cost
  exact Nat.le_of_add_le_add_right (show 26818+741 ≤ (burn s 505).card + 741 from lo.trans cost)

#print axioms sites26818
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Packed.lean**

~~~~lean file=lean/Packed.lean
import CombinedCost
import Glyph

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset

def col (p : V) : ℤ := p.1 - p.2.1
def row (p : V) : ℤ := p.1 + p.2.1 + p.2.2.val

def fits (p : V) (j : ℕ) : Prop :=
  -(j:ℤ) ≤ col p ∧ col p ≤ j ∧ -(j:ℤ) ≤ row p ∧ row p ≤ j

def index (p : V) : ℕ := (2112 + col p + 65*row p).toNat

def bitAt (x i : ℕ) : Prop := x.testBit i = true

/-- No wraparound or extraneous bits are allowed. -/
def Codes (A : Finset V) (x : ℕ) : Prop :=
  (∀ p ∈ A, fits p 20) ∧ (∀ i, bitAt x i ↔ ∃ p ∈ A, index p = i)

variable {A B : Finset V} {x y i j k : ℕ} {p q : V}

theorem fits_grow (e : fits p i) (le : i ≤ j) : fits p j := by
  unfold fits at *
  omega

theorem formula (e : fits p 20) : (index p : ℤ) = 2112 + col p + 65*row p := by
  unfold fits at e
  unfold index
  omega

theorem index_eq (hp : fits p 20) (hq : fits q 20) (eq : index p = index q) : p=q := by
  have ep := formula hp
  have eq' := formula hq
  unfold fits at hp hq
  have c : col p = col q := by omega
  have r : row p = row q := by omega
  rcases p with ⟨a,b,u⟩
  rcases q with ⟨f,g,v⟩
  simp only [col,row] at c r
  have z : u=v := Fin.ext (by omega)
  have z₁ : a=f := by omega
  have z₂ : b=g := by omega
  rw [z,z₁,z₂]

theorem bit_zero (i : ℕ) : ¬bitAt 0 i := by simp [bitAt]

theorem bit_union : bitAt (x ||| y) i ↔ bitAt x i ∨ bitAt y i := by
  simp [bitAt,Nat.testBit_or]

theorem bit_inter : bitAt (x &&& y) i ↔ bitAt x i ∧ bitAt y i := by
  simp [bitAt,Nat.testBit_and]

theorem bit_minus : bitAt (minus x y) i ↔ bitAt x i ∧ ¬bitAt y i := by
  unfold minus bitAt
  rw [Nat.testBit_xor,Nat.testBit_and]
  cases x.testBit i <;> cases y.testBit i <;> decide

theorem read_bit (h : Codes A x) (hp : fits p 20) : bitAt x (index p) ↔ p ∈ A := by
  rw [h.2]
  constructor
  · rintro ⟨u,e,g⟩
    rwa [← index_eq (h.1 _ e) hp g]
  exact fun m => ⟨p,m,rfl⟩

theorem subset_bit (h : Codes A x) (sub : B ⊆ A) (hy : ∀ i, bitAt y i → bitAt x i)
    (eq : ∀ p ∈ A, bitAt y (index p) ↔ p ∈ B) : Codes B y := by
  refine ⟨fun p e => h.1 p (sub e),?_⟩
  intro i
  constructor
  · intro e
    obtain ⟨u,f,rfl⟩ := (h.2 i).mp (hy i e)
    exact ⟨u,(eq u f).mp e,rfl⟩
  rintro ⟨u,g,rfl⟩
  exact (eq u (sub g)).mpr g

theorem union_bits (h : Codes A x) (g : Codes B y) : Codes (A ∪ B) (x ||| y) := by
  refine ⟨fun p e => (mem_union.mp e).elim (h.1 p) (g.1 p),?_⟩
  intro i
  rw [bit_union,h.2,g.2]
  simp only [mem_union]
  grind

theorem inter_bits (h : Codes A x) (g : Codes B y) : Codes (A ∩ B) (x &&& y) := by
  refine subset_bit h inter_subset_left (fun _ m => (bit_inter.mp m).1) ?_
  intro p e
  rw [bit_inter,mem_inter,read_bit h (h.1 p e),read_bit g (h.1 p e)]

theorem minus_bits (h : Codes A x) (g : Codes B y) : Codes (A \ B) (minus x y) := by
  refine subset_bit h sdiff_subset (fun _ m => (bit_minus.mp m).1) ?_
  intro p e
  rw [bit_minus,mem_sdiff,read_bit h (h.1 p e),read_bit g (h.1 p e)]

theorem empty_bits : Codes ∅ 0 := by simp [Codes,bit_zero]

theorem origin_bits : Codes {origin} (1 <<< 2112) := by
  constructor
  · simp only [mem_singleton,forall_eq]
    unfold fits
    decide
  intro i
  simp only [mem_singleton,exists_eq_left,decide_eq_true_eq,bitAt,Nat.one_shiftLeft,Nat.testBit_two_pow,show index origin = 2112 by rfl]

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Patch.lean**

~~~~lean file=lean/Patch.lean
import Guard
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Deadlines
variable {A T X : Finset V} {b todo x i j k L : ℕ} {p q : V}

def Monochrome (A : Finset V) (j : ℕ) (T : Finset V) (p : V) : Prop :=
  ∀ q ∈ T, q ∈ selected A j ↔ p ∈ selected A j

theorem adjacent_twice (j x : ℕ) : around (j+2) x = around j x := by
  unfold around liftY
  rw [show (j+2)%2=j%2 by omega]

theorem join_step (o : origin ∈ A) (nf : Normal A L) (lt : j+1 < L) (bound : j ≤ 16)
    (ht : T ⊆ options A j) (hb : Codes (ball A j) b) (ct : Codes T todo)
    (xx : X ⊆ T) (cx : Codes X x) (one : Monochrome A j X p) :
    ∃ Y, Y ⊆ T ∧ Codes Y (linked j b todo x) ∧ Monochrome A j Y p := by
  have layer := narrow (option_layer A o j) (xx.trans ht)
  have z := minus_bits (around_bits cx layer (by omega)) hb
  have z₁ := narrow (lift_layer layer) (show X.biUnion nbrs \ ball A j ⊆ X.biUnion nbrs
    from sdiff_subset)
  have z₂ := inter_bits (around_bits z z₁ (by omega)) ct
  rw [adjacent_twice j] at z₂
  refine ⟨_,inter_subset_right,z₂,?_⟩
  intro q eq
  obtain ⟨qh,qt⟩ := mem_inter.mp eq
  obtain ⟨v,ve,vq⟩ := mem_biUnion.mp qh
  obtain ⟨vx,off⟩ := mem_sdiff.mp ve
  obtain ⟨r,rx,rv⟩ := mem_biUnion.mp vx
  rw [← one _ rx]
  exact ⟨fun e => homogeneous o nf lt e (ht (xx rx)) (reverse_nbr vq) rv off,
    fun e => homogeneous o nf lt e (ht qt) rv (reverse_nbr vq) off⟩

theorem close_step (o : origin ∈ A) (nf : Normal A L) (lt : j+1 < L) (bound : j ≤ 16)
    (ht : T ⊆ options A j) (hb : Codes (ball A j) b) (ct : Codes T todo)
    (fuel : ℕ) (xx : X ⊆ T) (cx : Codes X x) (one : Monochrome A j X p) :
    ∃ Y, Y ⊆ T ∧ Codes Y (closePatch j b todo fuel x) ∧ Monochrome A j Y p := by
  induction fuel generalizing X x with
  | zero => exact ⟨X,xx,cx,one⟩
  | succ k ih =>
    rw [closePatch]
    split
    · exact ⟨X,xx,cx,one⟩
    obtain ⟨_,a,c,u⟩ := join_step o nf lt bound ht hb ct xx cx one
    refine ih (union_subset xx a) (union_bits cx c) ?_
    intro q h
    exact (mem_union.mp h).elim (one q) (u q)

theorem patch_cover (o : origin ∈ A) (nf : Normal A L) (lt : j+1 < L) (bound : j ≤ 16)
    (ht : T ⊆ options A j) (hb : Codes (ball A j) b) (ct : Codes T todo) (ne : todo ≠ 0) :
    ∃ P, P ⊆ T ∧ Codes P (patch j b todo) ∧ (P ⊆ selected A j ∨ Disjoint P (selected A j)) := by
  obtain ⟨p,m,c⟩ := one_bit ct ne
  have sub := singleton_subset_iff.mpr m
  have uni : Monochrome A j {p} p := by simp [Monochrome]
  obtain ⟨_,s₁,c₁,u₁⟩ := close_step o nf lt bound ht hb ct 48 sub c uni
  refine ⟨_,s₁,c₁,?_⟩
  by_cases e : p ∈ selected A j
  · exact Or.inl (fun _ a => (u₁ _ a).mpr e)
  exact Or.inr (disjoint_left.mpr (fun _ a b => e ((u₁ _ a).mp b)))

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**PeakArea.lean**

~~~~lean file=lean/PeakArea.lean
import Burst
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u n q d : ℕ}

theorem choose_burst (s : Strategy) (pos : 6 ≤ q)
    (big : ∀ t < 2*q-6, splitAt s t → (∀ i < t, ¬splitAt s i) →
      ∀ i, 2*(q:ℤ)-2 ≤ high s t - 2*(t:ℤ) + extra s t i + 1) :
    ∃ j, q ≤ j ∧ j ≤ 2*q-6 ∧ Ready s q j := by
  classical
  by_cases ex : ∃ t < 2*q-6, splitAt s t
  · let t := Nat.find ex
    have p : t < 2*q-6 ∧ splitAt s t := Nat.find_spec ex
    have prior : ∀ i < t, ¬splitAt s i := fun i h a =>
      Nat.find_min ex h ⟨h.trans p.1,a⟩
    have z := (first_split_bounds p.2 prior).1
    have h := prefix_five s t (by omega) prior
    obtain ⟨u,_,late,r,_⟩ := gather p.2 prior p.1.le (by omega) (big t p.1 p.2 prior)
    obtain ⟨j,_,y⟩ := widen (by omega) (by omega : q ≤ 2*q-6) r late
    exact ⟨j,y⟩
  have clean : ∀ i < 2*q-6, ¬splitAt s i := fun i h a => ex ⟨i,h,a⟩
  have g : Growing s (2*q-6) := fun j le hj =>
    prefix_five s j hj (fun k h => clean k (h.trans_le le))
  refine ⟨2*q-6,by omega,le_rfl,g,?_,?_⟩
  · have := g _ le_rfl (by omega)
    omega
  intro i
  have := reserve_five s i (by omega : 4 ≤ 2*q-6) clean
  omega

theorem high_cap (s : Strategy) (le : t ≤ u) :
    high s u + 6*(t:ℤ) ≤ high s t + 6*(u:ℤ) := by
  have a := rate_from s 0 le
  have b := rate_from s 1 le
  have c := rate_from s 2 le
  have x := rate_from s 3 le
  have y := rate_from s 4 le
  have z := rate_from s 5 le
  unfold high
  rw [six,six]
  omega

/-- Charge the final d turns preceding the burst, at descending differences
    of two as we work backwards from the peak. -/
theorem prior_area (ready : 2*(u:ℤ)+2*(q:ℤ)-1 ≤ high s u) (le : d ≤ u) (prop : 2*d < q) :
    (burn s (u-d)).card + d*(q-1-d) ≤ (burn s u).card := by
  induction d with
  | zero => simp
  | succ d ih =>
    have cost := ih (by omega) (by omega)
    have e := high_cap s (show u-(d+1) ≤ u by omega)
    have x := (advance_quota (s:=s) (n:=u-(d+1)) (q:=q-2*(d+1))
      (by omega) (by omega)).1
    rw [show u-(d+1)+1=u-d by omega] at x
    have eq : (d+1)*(q-1-(d+1)) = d*(q-1-d)+(q-2*(d+1)) := by
      rw [show q-1-d=q-1-(d+1)+1 by omega, mul_add,add_mul,one_mul,mul_one]
      omega
    rw [eq]
    omega

theorem sites_at (s : Strategy) (pos : 6 ≤ q) (prop : 2*d < q) (short : q-d ≤ 64)
    (big : ∀ t < 2*q-6, splitAt s t → (∀ i < t, ¬splitAt s i) →
      ∀ i, 2*(q:ℤ)-2 ≤ high s t - 2*(t:ℤ) + extra s t i + 1) :
    1 + (∑ j ∈ range (q-d), baseline j) + d*(q-1-d) + 3*q^2 + 2*q ≤
      (burn s (6*q-5)).card := by
  obtain ⟨u,lo,hi,old,h,w⟩ := choose_burst s pos big
  have initial := add_up s (q-d) (by
    intro j e
    apply start_quota s j (by omega)
    exact old j (by omega))
  have left := card_le_card (burn_mono s (show q-d ≤ u-d by omega))
  have pre := prior_area h (by omega : d ≤ u) prop
  have mid := quadratic (by omega : 0 < q) h w
  have last := card_le_card (burn_mono s (show u+4*q+1 ≤ 6*q-5 by omega))
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**PrefixCut.lean**

~~~~lean file=lean/PrefixCut.lean
import Forecast

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset Deadlines
variable {s : Strategy} {m k K : ℕ} {d : D} {x : V}

/-- A protection is counted at first contact, irrespective of whether it was
    played early. This identifies the observable prefix in the deadline search. -/
theorem seen_as_due (stop : Contained (play s m)) (k : ℕ) :
    seen s k = due (burn s m) (k+1) := by
  have ix := inside_game s (show k ≤ max m k by omega)
  rw [freeze stop (le_max_left m k)] at ix
  rw [seen,due,ix]
  ext v
  rw [mem_inter,mem_sdiff]
  refine and_congr_right fun h => ?_
  obtain ⟨u,e,a⟩ := mem_biUnion.mp h
  constructor
  · intro z b
    exact disjoint_left.mp (burn_free s (max m (k+1)))
      (burn_mono s (le_max_left _ _) b) (walls_mono s (le_max_right _ _) z)
  intro z
  exact (spread e a).resolve_left (fun j => z (Deadlines.upper stop _ j))

theorem contact :
    x ∈ front s k {d} ↔ x ∈ burn s (k+1) ∧ x ∉ burn s k ∧ H s k d < height d x := by
  constructor
  · intro h
    obtain ⟨e,p⟩ := past_active x h
    obtain ⟨z,m,a⟩ := peak_witness (height d) s k
    exact ⟨e,fun g => (lt_irrefl _ (p x g)),a.symm.le.trans_lt (p z m)⟩
  rintro ⟨e,_,b⟩
  exact mem_filter.mpr ⟨e,d,mem_singleton_self d,fun z m => (peak_lb _ m).trans_lt b⟩

/-- Every putative small containment survives the filter at each prefix
    through the day before the first split. No enumeration is assumed. -/
theorem prefix_necessary (stop : Contained (play s m))
    (bound : (rim (burn s m)).card ≤ K) :
    ∃ t a b c, splitAt s t ∧ (∀ i < t, ¬splitAt s i) ∧ sides a b c ∧
      (∀ i < t, 3 ≤ (moves s i).card) ∧
      ∀ r, 0 < r → r ≤ t → settled s r a b c ∨ advancing s r a b c K ∨ deferred s r a b c K := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  obtain ⟨a,b,c,p⟩ := orient sp
  exact ⟨t,a,b,c,sp,prior,p.1,
    fun i e => before_split s i (fun j g => prior j (g.trans e)),
    fun _ pos rt => forecast stop p sp prior pos rt K bound⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Pressure.lean**

~~~~lean file=lean/Pressure.lean
import ExactSchedule
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {k l j u t : ℕ} {a b c d f : D}

noncomputable abbrev amount (s : Strategy) (k : ℕ) (A : Finset D) : ℤ :=
  2*((front s k A).card : ℤ) + 2*((seen s k).card : ℤ)

theorem empty_side (off : ¬active s j d) : front s j {d} = ∅ := by
  apply eq_empty_iff_forall_notMem.mpr
  intro p h
  exact off (active_iff.mpr ⟨p,past_active p h⟩)

theorem drop_off (off : ¬active s j d) :
    front s j {d,f} = front s j {f} := by
  symm
  apply restricted (by simp)
  intro i h e
  rcases mem_insert.mp h with rfl|m
  · exact (off e).elim
  exact m

theorem stop_date (le : k ≤ j) (off : ¬active s j d) :
    ∃ r, k ≤ r ∧ r ≤ j ∧ ¬active s r d ∧ ∀ i, k ≤ i → i < r → active s i d := by
  classical
  have h : ∃ r, k ≤ r ∧ ¬active s r d := ⟨j,le,off⟩
  obtain ⟨b,e⟩ := Nat.find_spec h
  exact ⟨Nat.find h,b,Nat.find_min' h ⟨le,off⟩,e,
    fun i hi g => Classical.byContradiction fun z => Nat.find_min h g ⟨hi,z⟩⟩

theorem hold (le : k ≤ j) (off : ¬active s j d) :
    amount s k {d} + H s k d ≤ H s j d + 2*(k:ℤ)+3 := by
  obtain ⟨r,kr,rj,miss,run⟩ := stop_date le off
  have e : credit s k {d} ≤ credit s r {d} := credit_mono s {d} kr
  have h := height_run kr run
  have z := seen_le s r
  have u := short_step s k d
  change 2*M s k d - bonus d ≤ H s k d at u
  have v := bonus_upper s r d
  have late := height_mono s d rj
  unfold credit mass at e
  rw [empty_side miss,card_empty,sum_singleton,sum_singleton] at e
  unfold amount
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Profile.lean**

~~~~lean file=lean/Profile.lean
import Deferred
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {n t r j : ℕ} {a b c d : D}

/-- Accumulated lower bound on the height at a future stationary round. -/
noncomputable def pledge (s : Strategy) (d : D) : ℕ → ℤ
  | 0 => 0
  | k+1 => max (pledge s d k)
      (max (H s (k+1) d) (H s k d + amount s k {d} - 2*(k:ℤ) - 3))

theorem pledge_bound (le : r ≤ j+1) (miss : ¬active s j d) :
    pledge s d r ≤ H s (j+1) d := by
  induction r with
  | zero => exact h_lo _ _ _
  | succ n ih =>
    rw [pledge]
    have h := hold (show n ≤ j by omega) miss
    have h₁ := height_mono s d (show j ≤ j+1 by omega)
    have h₂ := height_mono s d le
    have h₃ := ih (by omega)
    exact max_le h₃ (max_le h₂ (by omega))

theorem at_idle (pos : 0 < r) (le : r ≤ lastIdle s t d) :
    pledge s d r ≤ baseH s t d := by
  obtain ⟨j,_,e,off⟩ := prev_idle (pos.trans_le le)
  unfold baseH
  rw [← e]
  exact pledge_bound (by omega) off

theorem pending (p : pattern s t a b c) (rt : r ≤ t) :
    pledge s c r ≤ H s t c ∧ pledge s (opp b) r ≤ H s t (opp b) := by
  obtain ⟨x,_,y⟩ := pat_quiet p
  have i := pledge_bound (show r ≤ t+1 by omega) x
  have j := pledge_bound (show r ≤ t+1 by omega) y
  unfold active at x y
  omega

theorem calendar_fixed (le : lastIdle s t d ≤ r) (rt : r ≤ t) :
    lastIdle s r d = lastIdle s t d := by
  by_contra h
  rcases lt_or_gt_of_ne h with x|x
  · obtain ⟨j,u,e,z⟩ := prev_idle x
    exact z ((idle_bounds s r d).2.2 j u (by omega))
  obtain ⟨j,u,e,z⟩ := prev_idle x
  have := (idle_bounds s r d).1
  exact z ((idle_bounds s t d).2.2 j u (by omega))

theorem parity_fixed (act : active s t d) (le : lastIdle s t d ≤ r) (rt : r ≤ t) :
    H s r d % 2 = (r:ℤ)%2 := by
  have a := uninterrupted le rt
  have b := move_parity act
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Queue.lean**

~~~~lean file=lean/Queue.lean
import Deadlines

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset
variable {A F : Finset V} {m n t : ℕ} {u v : V} {s : Strategy}

noncomputable def serial (F : Finset V) (v : V) :=
  if h : v ∈ F then (F.equivFin ⟨v,h⟩).val else 0

theorem serial_inj (e : u ∈ F) (f : v ∈ F) (same : serial F u = serial F v) :
    u = v := by
  rw [serial,serial,dif_pos e,dif_pos f] at same
  exact congrArg Subtype.val (F.equivFin.injective (Fin.ext same))

/-- 0 is an unused default on sites which are never due. -/
noncomputable def deadline (A : Finset V) (v : V) : ℕ := by
  classical
  exact if h : ∃ t, v ∈ due A t then Nat.find h else 0

theorem meet (h : v ∈ due A t) : deadline A v ≤ t ∧ v ∈ due A (deadline A v) := by
  classical
  have q : ∃ j, v ∈ due A j := ⟨t,h⟩
  rw [deadline,dif_pos q]
  exact ⟨Nat.find_min' q h,Nat.find_spec q⟩

def earlier (A F : Finset V) (u v : V) := deadline A u < deadline A v ∨
  (deadline A u = deadline A v ∧ serial F u < serial F v)

noncomputable def before (A F : Finset V) (v : V) : Finset V := by
  classical
  exact F.filter (fun u => earlier A F u v)

theorem predecessor : u ∈ before A F v ↔ u ∈ F ∧ earlier A F u v := by
  classical
  exact mem_filter

theorem not_self (A F : Finset V) (v : V) : v ∉ before A F v := by
  rw [predecessor]
  unfold earlier
  omega

theorem cmp (e : u ∈ F) (lt : earlier A F u v) :
    (before A F u).card < (before A F v).card := by
  apply card_lt_card
  have sub : before A F u ⊆ before A F v := by
    intro w k
    obtain ⟨m,x⟩ := predecessor.mp k
    refine predecessor.mpr ⟨m,?_⟩
    unfold earlier at *
    omega
  exact (ssubset_iff_of_subset sub).mpr ⟨u,predecessor.mpr ⟨e,lt⟩,not_self A F u⟩

theorem slot_inj (e : u ∈ F) (f : v ∈ F)
    (same : (before A F u).card = (before A F v).card) : u = v := by
  have p : ¬earlier A F u v := fun a => (ne_of_lt (cmp e a)) same
  have q : ¬earlier A F v u := fun a => (ne_of_lt (cmp f a)) same.symm
  apply serial_inj e f
  unfold earlier at *
  omega

/-- The index of a site in earliest-deadline order is strictly less
    than every round by which it is due, counting moves from index zero. -/
theorem slot_bound (h : v ∈ due A t) (cap : (due A t).card ≤ t) :
    (before A (due A n) v).card < t := by
  have sub : before A (due A n) v ⊆ due A t := by
    intro u x
    obtain ⟨e,f⟩ := predecessor.mp x
    have b := (meet h).1
    unfold earlier at f
    exact obligations A (by omega : deadline A u ≤ t) (meet e).2
  exact lt_of_lt_of_le (card_lt_card ((ssubset_iff_of_subset sub).mpr
    ⟨v,h,not_self _ _ _⟩)) cap

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**Readout.lean**

~~~~lean file=lean/Readout.lean
import Levels
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {s : Strategy} {A : Finset V} {x i j k n : ℕ} {p : V} {h : Rise}

def atDir (h : Rise) (d : D) : ℕ :=
  match d.val with
  | 0 => h.a
  | 1 => h.b
  | 2 => h.c
  | 3 => h.d
  | 4 => h.e
  | _ => h.f

def Matches (h : Rise) (s : Strategy) (j : ℕ) : Prop :=
  ∀ d : D, (atDir h d : ℤ) = H s j d

theorem start_matches (s : Strategy) : Matches start s 0 := by
  intro d
  have a : H s 0 d = 0 := (peak_zero _ s).trans (origin_val d).2
  rw [a]
  fin_cases d <;> rfl

theorem climb_eq (j x : ℕ) (h : Rise) (d : D) :
    atDir (climb j x h) d = advance x (atDir h d) (line j d (atDir h d)) := by
  fin_cases d
  · rfl
  · rfl
  · change (if h.c%2 == j%2 then advance x h.c _ else h.c) =
      advance x h.c (if h.c%2 == j%2 then _ else 0)
    split
    · rfl
    simp [advance]
  · rfl
  · rfl
  change (if h.f%2 == j%2 then advance x h.f _ else h.f) =
    advance x h.f (if h.f%2 == j%2 then _ else 0)
  split
  · rfl
  simp [advance]

theorem nonempty_mask {m : ℕ} (h : Codes A x) :
    x &&& m ≠ 0 ↔ ∃ p ∈ A, bitAt m (index p) := by
  constructor
  · intro ne
    obtain ⟨i,w,_⟩ := pin_spec ne
    obtain ⟨a,b⟩ := bit_inter.mp w
    obtain ⟨p,e,rfl⟩ := (h.2 i).mp a
    exact ⟨p,e,b⟩
  rintro ⟨p,e,f⟩ z
  have w : bitAt (x &&& m) (index p) :=
    bit_inter.mpr ⟨(read_bit h (h.1 p e)).mpr e,f⟩
  rw [z] at w
  exact bit_zero _ w

theorem touch (o : origin ∈ A) (a : ball A j = burn s j)
    (b : ball A (j+1) = burn s (j+1)) (bound : j ≤ 16)
    (cw : Codes (wave A (j+1)) x) (mh : Matches h s j) (d : D) :
    x &&& line j d (atDir h d) ≠ 0 ↔ active s j d := by
  rw [nonempty_mask cw]
  have hd := mh d
  have rate := height_rate s j d
  have z (p : V) (m : p ∈ wave A (j+1)) :=
    match_line (fits_grow ((wave_layer A o (j+1)) p m).1 (by omega : j+1 ≤ 18))
      ((wave_layer A o (j+1)) p m).2 (show atDir h d ≤ 16 by omega) d
  have eq : wave A (j+1) = burn s (j+1) \ burn s j := by rw [wave,b,a]
  unfold active
  constructor
  · rintro ⟨p,e,c⟩
    have q := (z p e).mp c
    rw [eq] at e
    have p₁ : height d p ≤ H s (j+1) d := peak_lb _ (mem_sdiff.mp e).1
    omega
  intro w
  obtain ⟨p,e,f⟩ := peak_witness (height d) s (j+1)
  change height d p = H s (j+1) d at f
  have g : p ∈ wave A (j+1) := by
    rw [eq]
    refine mem_sdiff.mpr ⟨e,?_⟩
    intro v
    have u : height d p ≤ H s j d := peak_lb _ v
    omega
  have step := height_change s j d
  exact ⟨p,g,(z p g).mpr (by omega)⟩

theorem climb_ok (o : origin ∈ A) (a : ball A j = burn s j)
    (b : ball A (j+1) = burn s (j+1)) (bound : j ≤ 16)
    (cw : Codes (wave A (j+1)) x) (mh : Matches h s j) :
    Matches (climb j x h) s (j+1) := by
  intro d
  rw [climb_eq,advance]
  have z := touch o a b bound cw mh d
  have step := height_change s j d
  have lo : H s j d ≤ H s (j+1) d := height_mono s d (Nat.le_succ j)
  have old := mh d
  unfold active at z
  split
  · rename_i e
    have := beq_iff_eq.mp e
    omega
  rename_i e
  have act := z.mp (fun m => e (beq_iff_eq.mpr m))
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Reserves.lean**

~~~~lean file=lean/Reserves.lean
import Middle

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u r n m q : ℕ} {a b c d : D}

/-- Each turn with at least three advancing directions can consume at
    most one unit of the least transverse excess. -/
theorem reserve_gain (s : Strategy) (t n : ℕ)
    (fund : ∀ i, (n:ℤ) ≤ extra s t i + 1) :
    high s t + 3*(n:ℤ) ≤ high s (t+n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have bound := ih (by intro i; have := fund i; omega)
    have ok : balanced s (t+n) := by
      intro i
      have f := fund i
      have e := rate_from s i (show t ≤ t+n by omega)
      have g := rate_from s (opp i) (show t ≤ t+n by omega)
      unfold extra at f
      unfold span
      omega
    have step : high s (t+(n+1)) = high s (t+n) + (moves s (t+n)).card := high_step s (t+n)
    have many := weak_many ok
    omega

theorem reserve_start (pos : 0 < t) (prior : ∀ j < t, ¬splitAt s j)
    (fund : ∀ i, (n:ℤ) ≤ extra s t i + 1) (d : D) :
    4*(t:ℤ) + n ≤ high s t + span s t d := by
  have f := fund (left d)
  have e := prior_surplus s t pos prior (right d)
  have g := side_high s t (show sides d (left d) (right d) from Or.inl ⟨rfl,rfl⟩)
  unfold extra at f
  unfold span at *
  omega

theorem along_reserve (pos : 0 < t) (prior : ∀ j < t, ¬splitAt s j)
    (fund : ∀ i, (n:ℤ) ≤ extra s t i + 1) (tu : t+n ≤ u)
    (up : ∀ i, 2*(u:ℤ) + 2*(t:ℤ) ≤ high s t + span s t i + n + 1) :
    high s t + n + 2*(u:ℤ) ≤ high s u + 2*(t:ℤ) := by
  have first := prior_surplus s t pos prior 0
  have h := h_lo s t 0
  have l := h_lo s t (opp 0)
  unfold span at first
  induction u,tu using Nat.le_induction with
  | base =>
    have := reserve_gain s t n fund
    omega
  | succ k tk ih =>
    have inc := ih (by intro i; have := up i; omega)
    have two := two_or_more (s:=s) (n:=k) (by omega) (by
      intro i
      have := span_mono s i (show t ≤ k by omega)
      have := up i
      unfold span at *
      omega)
    have step := high_step s k
    omega

theorem transverse_floor (stop : Contained (play s m)) (pos : 0 < t)
    (prior : ∀ j < t, ¬splitAt s j) (fund : ∀ i, (n:ℤ) ≤ extra s t i + 1)
    (d : D) (small : ∀ i, span s t d ≤ span s t i) :
    4*((high s t - 2*(t:ℤ) + n + 2)/2) +
      (high s t + span s t d + n + 1 - 2*(t:ℤ))/2 + 1 ≤ ((rim (burn s m)).card:ℤ) := by
  have first := prior_surplus s t pos prior d
  have hp : 0 ≤ span s t d := add_nonneg (h_lo _ _ _) (h_lo _ _ _)
  have begin' := reserve_start pos prior fund d
  let u := (high s t + span s t d + n + 1 - 2*(t:ℤ)).toNat / 2
  have tu : t+n ≤ u := by unfold u; omega
  have up : ∀ i, 2*(u:ℤ) + 2*(t:ℤ) ≤ high s t + span s t i + n + 1 := by
    intro i
    have := small i
    unfold u
    omega
  have l := along_reserve pos prior fund tu up
  obtain ⟨j,uj,g,i,one⟩ := find_one (s:=s) (t:=u) stop (by omega)
  have w := span_mono s i (show t ≤ u by omega)
  have y := up i
  have a := relaxed_cost stop uj one (by omega)
  have b := total_bound s j
  unfold need at a
  unfold u at a
  omega

theorem transverse_price (stop : Contained (play s m)) (pos : 0 < t)
    (prior : ∀ j < t, ¬splitAt s j) (fund : ∀ i, (n:ℤ) ≤ extra s t i + 1)
    (d : D) (small : ∀ i, span s t d ≤ span s t i) :
    5*(high s t - 2*(t:ℤ) + n) + span s t d + 6 ≤ 2*((rim (burn s m)).card:ℤ) := by
  have := transverse_floor stop pos prior fund d small
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Roll.lean**

~~~~lean file=lean/Roll.lean
import FiniteMoves
namespace Bio.hexagonal_grid_firefighter_one_per_turn.FiniteMoves
open Finset Bridge
variable {p : ℕ → Point} {n : ℕ} {z : State}

def row (p : ℕ → Point) (n : ℕ) := (List.range n).map p

theorem row_length (p : ℕ → Point) (n : ℕ) : (row p n).length = n := by simp [row]

theorem from_list (moves : List Vertex) : ∃ p, row p moves.length = moves := by
  refine ⟨fun i => moves[i]?.getD start,?_⟩
  apply List.ext_getElem
  · exact row_length _ _
  intro i _ h
  simp [row,List.getElem?_eq_getElem h]

theorem first (p : ℕ → Point) : play (0,0) (row p 0) = some (record p 0) := by
  simp [row,play,record,initial,burn,walls,
    Bio.hexagonal_grid_firefighter_one_per_turn.play,brick]

theorem append (p : ℕ → Point) (n : ℕ) :
    play (0,0) (row p (n+1)) = (play (0,0) (row p n)).bind (fun z => turn z (p n)) := by
  unfold play row
  rw [List.range_succ,List.map_append,List.foldlM_append]
  have step : (fun z => [p n].foldlM turn z) = (fun z => turn z (p n)) := by
    funext z
    simp [List.foldlM]
  rw [List.map_singleton,step]
  rfl

theorem valid (leg : Legal p) (n : ℕ) :
    play (0,0) (row p n) = some (record p n) := by
  induction n with
  | zero => exact first _
  | succ n ih =>
    rw [append,ih]
    apply update
    intro m
    have h := (same leg n (cell (p n))).mpr (image_iff.mp (by rw [brick_cell]; exact m))
    exact leg n (by simpa using h)

theorem row_ok (played : play (0,0) (row p n) = some z) : z = record p n := by
  induction n generalizing z with
  | zero =>
    rw [first] at played
    exact (Option.some.inj played).symm
  | succ n ih =>
    rw [append] at played
    cases h : play (0,0) (row p n) with
    | none => simp [h] at played
    | some w =>
      have id := ih h
      rw [h,id] at played
      change turn (record p n) (p n) = some z at played
      by_cases e : p n ∈ (record p n).infected
      · simp [turn,e] at played
      rw [update p n e] at played
      exact (Option.some.inj played).symm

end Bio.hexagonal_grid_firefighter_one_per_turn.FiniteMoves
~~~~

**Schedules.lean**

~~~~lean file=lean/Schedules.lean
import Brick

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
open Finset
variable {s : Strategy} {t : ℕ} {p : ℕ → Point}

def Legal (p : ℕ → Point) : Prop := ∀ n, p n ∉ infected p n

def readPlan (p : ℕ → Point) : Strategy := fun n _ _ => cell (p n)

theorem protectedStep (p : ℕ → Point) (t : ℕ) (v : V) :
    brick v ∈ vaccinated p (t+1) ↔ v = cell (p t) ∨ brick v ∈ vaccinated p t := by
  constructor
  · rintro ⟨u,h,e⟩
    rcases eq_or_lt_of_le (Nat.le_of_lt_succ h) with rfl|a
    · left
      rw [e,cell_brick]
    exact Or.inr ⟨u,a,e⟩
  rintro (rfl|⟨u,h,e⟩)
  · exact ⟨t,by omega,(brick_cell (p t)).symm⟩
  exact ⟨u,by omega,e⟩

theorem clear {v : Point} (h : v ∈ infected p t) : v ∉ vaccinated p t := by
  cases t with
  | zero => rintro ⟨u,h,_⟩; omega
  | succ n => rw [infected] at h; exact h.2

theorem tracePlan (legal : Legal p) (t : ℕ) :
    (∀ v, v ∈ walls (readPlan p) t ↔ brick v ∈ vaccinated p t) ∧
    (∀ v, v ∈ burn (readPlan p) t → brick v ∈ infected p t) := by
  induction t with
  | zero =>
    constructor
    · intro v
      simp [walls,play,vaccinated]
    intro v h
    have e : v = origin := mem_singleton.mp h
    rw [e]
    rfl
  | succ t ih =>
    have absent : cell (p t) ∉ burn (readPlan p) t := by
      intro h
      exact legal t (by simpa using ih.2 _ h)
    have w (v : V) : v ∈ walls (readPlan p) (t+1) ↔ brick v ∈ vaccinated p (t+1) := by
      rw [protectedStep,wall_step,show readPlan p t _ _ = cell (p t) from rfl,if_neg absent,
        mem_insert,ih.1 v]
    refine ⟨w,?_⟩
    intro v h
    rw [burn_step] at h
    rw [infected]
    rcases mem_union.mp h with old|fresh
    · have a := ih.2 _ old
      refine ⟨Or.inl a,fun q => ?_⟩
      rcases (protectedStep _ _ _).mp q with e|e
      · exact absent (e ▸ old)
      exact clear a e
    obtain ⟨z,n⟩ := mem_sdiff.mp fresh
    obtain ⟨u,h,a⟩ := mem_biUnion.mp z
    exact ⟨Or.inr ⟨brick u,ih.2 _ h,(neighbour _ _).mpr a⟩,fun g => n ((w v).mpr g)⟩

theorem same (legal : Legal p) (t : ℕ) (v : V) :
    brick v ∈ infected p t ↔ v ∈ burn (readPlan p) t :=
  ⟨cover (fun n x => ((tracePlan legal n).1 x).mp) t v,(tracePlan legal t).2 v⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Bridge
~~~~

**Screen.lean**

~~~~lean file=lean/Screen.lean
import Bound
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset Front
variable {s : Strategy} {A : Finset V} {K M j n m : ℕ}

/-- Earliest deadline first needs to handle only the smaller of the rim
    size less one and the final-set horizon. -/
def screen (K M j : ℕ) (A : Finset V) : Bool :=
  let t := A.card + j + 1 - M
  @decide (origin ∈ A ∧ M ≤ A.card ∧ K ≤ (rim A).card ∧
    ball A t = A ∧ ∀ k ∈ range (min (t+1) (rim A).card), (due A k).card ≤ k)
    (by infer_instance)

theorem horizon (big : ∀ p, M ≤ (burn p j).card) (ok : M ≤ n)
    (small : (burn s (n+j+1-M)).card ≤ n) : Contained (play s (n+j+1-M)) := by
  by_contra no
  have x := slopes no (show j ≤ n+j+1-M by omega)
  have y := big s
  omega

theorem screen_eq (big : ∀ p, M ≤ (burn p j).card)
    (guard : ∀ p m, Contained (play p m) → K ≤ (rim (burn p m)).card) (A : Finset V) :
    screen K M j A = true ↔ check A = true := by
  rw [exact_set]
  simp only [screen,decide_eq_true_eq]
  constructor
  · rintro ⟨o,size,_,eq,hit⟩
    have cap : Fits A (A.card+j+1-M) := by
      intro k hk
      by_cases c : (rim A).card ≤ k
      · exact (rim_cap o k).trans c
      exact hit k (mem_range.mpr (by omega))
    obtain ⟨p,x⟩ := realize o cap
    have last := (x _ le_rfl).trans eq
    exact ⟨p,_,horizon big size (by rw [last]),last⟩
  rintro ⟨p,m,stop,rfl⟩
  have size := (big p).trans (card_le_card (upper stop j))
  let t := (burn p m).card+j+1-M
  have sat := horizon big size (card_le_card (upper stop t))
  have same : burn p t = burn p m := Subset.antisymm (upper stop t) (upper sat m)
  refine ⟨origin_burn p m,size,guard p m stop,?_,?_⟩
  · have core := inside_game p (le_refl t)
    rw [same] at core
    exact core
  intro k hk
  have b := mem_range.mp hk
  have x := necessary p (show k ≤ t by unfold t; omega)
  rwa [same] at x

theorem screened (A : Finset V) :
    screen 201 4285 205 A = true ↔
      ∃ p n, Contained (play p n) ∧ burn p n = A :=
  (screen_eq Checker.sites4285 (fun _ _ => Checker.unconditional201) A).trans (exact_set A)

theorem screened_large (test : Absent 500 37) (A : Finset V) :
    screen 501 26818 505 A = true ↔
      ∃ p n, Contained (play p n) ∧ burn p n = A :=
  (screen_eq (fun s => sites26818 s test) (fun _ _ => guards501 test) A).trans (exact_set A)

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**Settled.lean**

~~~~lean file=lean/Settled.lean
import Profile

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {m t r : ℕ} {a b c : D}

/-- The middle restart N has already occurred. -/
noncomputable def settled (s : Strategy) (r : ℕ) (a b c : D) : Prop :=
  let n := lastIdle s r (opp a)
  let v := lastIdle s r b
  let u := lastIdle s r a
  let E := extra s n c
  H s r b % 2 = (r:ℤ)%2 ∧ H s r (opp a) % 2 = (r:ℤ)%2 ∧
    v < n ∧ (v:ℤ) + E ≤ n ∧
    (((n:ℤ) + E + 1 ≤ u ∧ H s r a % 2 = (r:ℤ)%2 ∧
       2*H s r (opp a) + pledge s c r + H s u a + H s v b + bonus c ≤ 2*(r:ℤ) ∧
       H s r a + H s r b + pledge s (opp b) r + H s n (opp a) + 1 ≤ 2*(r:ℤ)) ∨
      (2*H s r (opp a) + pledge s c r + pledge s a r + H s v b + bonus c ≤ 2*(r:ℤ)))

theorem settled_ok (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (rt : r ≤ t) (nr : lastIdle s t (opp a) ≤ r) : settled s r a b c := by
  obtain ⟨vn,nu⟩ := run_order p prior
  have vr := vn.le.trans nr
  have pos := (middle_positive p).trans_le nr
  have x := (three_bills p).1
  have y := (combined_bills p).1
  obtain ⟨pc,pe⟩ := pending p rt
  have b₁ := uninterrupted vr rt
  have d₁ := uninterrupted nr rt
  obtain ⟨u,v⟩ := mid_growth p prior
  unfold settled
  dsimp only
  rw [calendar_fixed nr rt,calendar_fixed vr rt]
  refine ⟨parity_fixed p.2.2.1 vr rt,parity_fixed p.2.2.2.1 nr rt,vn,v,?_⟩
  rcases le_total r (lastIdle s t a) with ru|ur
  · have pa := at_idle pos ru
    right
    unfold baseH at pa y
    omega
  have a₁ := uninterrupted ur rt
  left
  rw [calendar_fixed ur rt]
  unfold baseH at x y
  exact ⟨u,parity_fixed p.2.1 ur rt,by omega,by omega⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Sharp.lean**

~~~~lean file=lean/Sharp.lean
import Envelope
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u : ℕ} {a b c : D}

theorem smallest_pair (s : Strategy) (t : ℕ) (d : D) (small : ∀ v, span s t d ≤ span s t v)
    (i : D) : 2*span s t d ≤ 2*(t:ℤ)+extra s t i := by
  have x := small (left i)
  have y := small (right i)
  have z := side_high s t (show sides i (left i) (right i) from Or.inl ⟨rfl,rfl⟩)
  unfold span at *
  unfold extra
  omega

theorem seven (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i) :
    3*(t:ℤ)+7 ≤ high s t := by
  have w := final_start p prior
  have ut := (idle_bounds s t a).1
  have clean : ∀ j < 4, ¬splitAt s j := fun j h => prior j (by omega)
  have x := reserve_five s b (by decide : 4 ≤ 4) clean
  have y := fourth_high s clean
  have z := final_run_window p prior w
  have g := prefix_five s _ w (fun j h => prior j (h.trans_le ut))
  have f := final_run_bound p prior
  unfold surplusH at z
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {A : Finset V} {s : Strategy} {t u : ℕ} {a b c : D}

theorem permitted_before (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (i : D) (thin : high s t - 2*(t:ℤ) + extra s t i + 1 ≤ 69)
    (when' : t ≤ 45 ∨ t = 46 ∧ 64 ≤ high s t - 2*(t:ℤ)) :
    Permits s t 200 a b c := by
  have late := (final_start p prior).trans (idle_bounds s t a).1
  have e := prior_surplus s t (by omega) prior i
  unfold span at e
  have h : high s t - 2*(t:ℤ) ≤ 67 := by unfold extra at thin; omega
  obtain ⟨d,_,low⟩ := exists_min_image univ (span s t) univ_nonempty
  have narrow : span s t d ≤ 49 := by
    have x := smallest_pair s t d (fun v => low v (mem_univ _)) i
    have y := low i (mem_univ _)
    unfold span at *
    unfold extra at thin x
    omega
  refine ⟨?_,?_⟩
  · obtain ⟨v,eq,same⟩ := side_cases p d
    rcases eq with rfl|rfl|rfl <;> unfold split_price <;> omega
  intro j hi κ W h₁ h₂ hw
  obtain ⟨x,y⟩ := coupled p prior hi i d κ h₁ h₂
  have z := hw d
  unfold surplusH at *
  omega

theorem normal_early (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18)
    (plays : ∀ k ≤ 17, burn s k = ball A k)
    (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i)
    (check : ∀ r : Fin 113, certify 200 113 r.val = true)
    (when' : t ≤ 45 ∨ t = 46 ∧ 64 ≤ high s t - 2*(t:ℤ)) (i : D) :
    70 ≤ high s t - 2*(t:ℤ) + extra s t i + 1 := by
  by_contra! thin
  obtain ⟨a,b,c,p⟩ := orient sp
  have perm := permitted_before p prior i (by omega) when'
  obtain ⟨tag,lt,selected⟩ := choose_tag (ball A 5) (by decide : 0 < 113)
  have hb : Codes (ball A 0) (1 <<< 2112) := origin_bits
  have hf : Codes (wave A 0) (1 <<< 2112) := origin_bits
  have hg : Codes (due A 0) 0 := empty_bits
  have hw : Codes ((due A 0).biUnion nbrs) 0 := by simpa [due] using empty_bits
  exact excludes ok nf perm plays p prior selected (Nat.zero_le _) (by decide : 0+17=17)
    hb hf hg hw (by simp [due] : 0 + (due A 0).card = 0) (start_matches _) (check ⟨tag,lt⟩)

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**SiteBounds.lean**

~~~~lean file=lean/SiteBounds.lean
import PeakArea
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {s : Strategy} {m : ℕ}

theorem normalize_game (s : Strategy) (n L : ℕ) (le : L ≤ n) :
    ∃ (A : Finset V) (p : Strategy), origin ∈ A ∧ Fits A n ∧ Normal A L ∧
      (∀ j ≤ n, burn p j = ball A j) ∧
      (burn p n).card ≤ (burn s n).card + ∑ t ∈ range (L+1), t := by
  have source : Fits (burn s n) n := fun _ h => necessary s h
  obtain ⟨A,o,fits,nf,sum⟩ := economical (A:=burn s n) (origin_burn s n) source L
  obtain ⟨p,plays⟩ := realize o fits
  refine ⟨A,p,o,fits,nf,plays,?_⟩
  rw [plays _ le_rfl]
  have hu := card_le_card (inner o n)
  have low : weight (burn s n) L ≤ ∑ t ∈ range (L+1), t :=
    sum_le_sum fun i h => source i (by have := mem_range.mp h; omega)
  omega

/-- No hypotheses about future spread or containment are needed here. -/
theorem site_bound (s : Strategy) (check : ∀ r : Fin 113, certify 200 113 r.val = true) :
    4045 ≤ (burn s 205).card := by
  obtain ⟨A,p,o,fits,nf,plays,cost⟩ := normalize_game s 205 18 (by decide)
  have early : origin ∈ A ∧ Fits A 17 :=
    ⟨o,fun t e => fits t (by omega)⟩
  have b := sites_at (q:=35) (d:=9) p (by decide) (by decide) (by decide)
    (fun _ _ sp prior i => normal_high early nf (fun j le => plays j (by omega)) sp prior check i)
  have lo : 4216 ≤ (burn p 205).card := le_trans (by decide) b
  rw [show ∑ t ∈ range (18+1), t = 171 by decide] at cost
  exact Nat.le_of_add_le_add_right (show 4045 + 171 ≤ (burn s 205).card + 171 from lo.trans cost)

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Slack.lean**

~~~~lean file=lean/Slack.lean
import Reserves
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r n u m : ℕ} {a b c d : D}

noncomputable abbrev bonus_width (s : Strategy) (t : ℕ) (i : D) :=
  high s t + span s t i - 4*(t:ℤ)

noncomputable abbrev rear (s : Strategy) (t : ℕ) (a b : D) :=
  H s t (opp b) - H s (lastIdle s t a) (opp b)

theorem loss_bound (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j)
    (lo : lastIdle s t (opp a) ≤ r) (hi : r ≤ lastIdle s t a)
    (which : d=a ∨ d=b) :
    bonus_width s r b - 1 - (r:ℤ) + lastIdle s t (opp a) + rear s t a b ≤
      (t:ℤ) - lastIdle s t a + extra s t d := by
  have n := (run_order p prior).1
  have rt := hi.trans (idle_bounds s t a).1
  have x := (height_bills p).2
  have y := offset_cap a t
  have z := idle_run s t a
  have b₁ := uninterrupted (n.le.trans lo) rt
  have d₁ := uninterrupted lo rt
  have d₂ := idle_run s t (opp a)
  have early := height_mono s c rt
  have late := height_mono s (opp b) hi
  have plus := other_axes s d rt prior
  have eq := side_high s r p.1
  have sign := (sign_pattern p.1).2.1
  unfold bonus_width rear extra span
  rcases which with rfl|rfl
  · have corner' := corner s r (show sides (opp b) (opp d) c from by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases d <;> unfold sides <;> decide)
    rw [(opp_facts d).2,(opp_facts b).2] at corner'
    omega
  have corner' := corner s r p.1
  omega

theorem small_transverse (p : pattern s t a b c) (lo : lastIdle s t (opp a) ≤ r)
    (hi : r ≤ lastIdle s t a) :
    extra s r b + 1 ≤ lastIdle s t (opp a) := by
  have rt := hi.trans (idle_bounds s t a).1
  have m := middle_budget p
  have h : H s r a ≤ baseH s t a := height_mono _ _ hi
  have z : 0 ≤ baseH s t (opp a) := h_lo _ _ _
  have f := height_rate s r (opp c)
  have g := height_mono s c rt
  have d₁ := uninterrupted lo rt
  have d₂ := idle_run s t (opp a)
  unfold extra
  rw [side_high s r p.1]
  omega

theorem gain_c (p : pattern s t a b c) (prior : ∀ j < t, ¬splitAt s j) :
    (t:ℤ) - lastIdle s t a + rear s t a b + 1 ≤ extra s t c := by
  obtain ⟨vn,nu⟩ := run_order p prior
  have ut := (idle_bounds s t a).1
  have initial := prior_surplus s _ (show 0 < lastIdle s t a by omega)
    (fun i h => prior i (h.trans_le ut)) c
  have a₁ := idle_run s t a
  have b₁ := uninterrupted (vn.trans nu).le ut
  have d₁ := uninterrupted nu.le ut
  unfold baseH at a₁
  rw [side_high s _ p.1] at initial
  unfold span at initial
  unfold extra rear
  rw [side_high s t p.1]
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Spacing.lean**

~~~~lean file=lean/Spacing.lean
import Ordering

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r m n : ℕ} {a b c d : D}

theorem rate_from (s : Strategy) (d : D) (le : r ≤ t) :
    H s t d + r ≤ H s r d + t := by
  induction t,le using Nat.le_induction with
  | base => exact le_rfl
  | succ i _ ih =>
    have := height_change s i d
    change H s (i+1) d + r ≤ H s r d + ((i+1:ℕ):ℤ)
    omega

theorem idle_loss (act : active s t d) (pos : 0 < lastIdle s t d) :
    baseH s t d + 2 ≤ lastIdle s t d := by
  have idle : ¬∀ k < t, active s k d := by
    intro all
    unfold lastIdle at pos
    rw [if_pos all] at pos
    omega
  have eq : lastIdle s t d = pause s t d + 1 := by simp [lastIdle,idle]
  have small : ¬active s (pause s t d) d := by
    rcases pause_cases s t d with h|h
    · push Not at idle
      obtain ⟨k,l,e⟩ := idle
      have w : k ≤ pause s t d := le_max' _ k
        (mem_insert_of_mem (mem_filter.mpr ⟨mem_range.mpr l,e⟩))
      rw [show pause s t d = k by omega]
      exact e
    exact h.2
  have rate := height_rate s (pause s t d) d
  have parity := move_parity act
  have run := idle_run s t d
  unfold active at small
  have link : baseH s t d = H s (pause s t d+1) d := by unfold baseH; rw [eq]
  omega

theorem mid_growth (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    lastIdle s t (opp a) + extra s (lastIdle s t (opp a)) c + 1
      ≤ (lastIdle s t a : ℤ) ∧
    (lastIdle s t b : ℤ) + extra s (lastIdle s t (opp a)) c ≤ lastIdle s t (opp a) := by
  let r := lastIdle s t (opp a)
  have le : r ≤ t := (idle_bounds s t (opp a)).1
  obtain ⟨b₀,a₀⟩ := run_order p prior
  have L : H s r a ≤ baseH s t a := height_mono s a a₀.le
  have R : H s r b + lastIdle s t b = baseH s t b + r := by
    have e := idle_run s t b
    have f := uninterrupted b₀.le le
    linarith only [e,f]
  have g := height_mono s (opp b) le
  have h := height_mono s c le
  have u := idle_run s t a
  have v := idle_run s t b
  have w := idle_run s t (opp a)
  have z := corner s r p.1
  have E := side_high s r p.1
  have A := (three_bills p).1
  have B := (combined_bills p).1
  have P : baseH s t (opp a) = H s r (opp a) := rfl
  unfold extra
  constructor
  · linarith only [A,L,R,g,u,v,E,P]
  · linarith only [B,L,R,h,w,z,E,P]

theorem final_start (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    4 ≤ lastIdle s t a := by
  have pos := middle_positive p
  have len := idle_loss p.2.2.2.1 pos
  have start : 0 ≤ baseH s t (opp a) := h_lo _ _ _
  have le := (idle_bounds s t (opp a)).1
  have e := (four_before s c (t:=lastIdle s t (opp a))
    (fun i h => prior i (lt_of_lt_of_le h le))).2 pos
  have u := (mid_growth p prior).1
  unfold extra at u
  omega

theorem final_run_bound (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    high s (lastIdle s t a) + 4*(t:ℤ) ≤ high s t + 4*(lastIdle s t a : ℤ) := by
  have le := (idle_bounds s t a).1
  have w := other_axes s a le prior
  have h := uninterrupted (run_order p prior).2.le le
  have x : H s t a + lastIdle s t a = H s (lastIdle s t a) a + t := idle_run _ _ _
  linarith only [w,h,x]

theorem through_b (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    H s (lastIdle s t a) (opp c) ≤ H s (lastIdle s t a) b +
      baseH s t (opp a) + bonus b := by
  let n := lastIdle s t (opp a)
  let u := lastIdle s t a
  have z := corner s n (show sides a c b from
    p.1.elim (fun h => Or.inr ⟨h.2,h.1⟩) (fun h => Or.inl ⟨h.2,h.1⟩))
  obtain ⟨x,y⟩ := run_order p prior
  have r := rate_from s (opp c) y.le
  have w : H s u b + n = H s n b + u :=
    height_run y.le (fun k h l => (idle_bounds s t b).2.2 k (x.le.trans h)
      (l.trans_le (idle_bounds s t a).1))
  have P : baseH s t (opp a) = H s n (opp a) := rfl
  linarith only [z,r,w,P]

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Surplus.lean**

~~~~lean file=lean/Surplus.lean
import Spacing

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u n m : ℕ} {a b c d : D}

noncomputable abbrev surplusH (s : Strategy) (n : ℕ) : ℤ := high s n - 3*(n:ℤ)
def offsetH (n : ℕ) (d : D) : ℤ := (2*bonus d-1)*((n:ℤ)%2)

/-- Add the first, second and fifth bills before any rounding. -/
theorem height_bills (p : pattern s t a b c) :
    3*H s t b + 2*H s t (opp a) + 2*H s t c + 2*H s t (opp b) +
      2*baseH s t (opp a) + 2*baseH s t a + 2 + 2*bonus a ≤ 6*(t:ℤ) + 3*offsetH t a ∧
    2*H s t b - H s t a + H s t c + H s t (opp b) + baseH s t (opp a) +
      baseH s t a ≤ 2*(t:ℤ) + offsetH t a := by
  obtain ⟨A,B,_,_,E⟩ := split_accounts p
  obtain ⟨b₁,c₁,a₂,b₂,_,_⟩ := sign_pattern p.1
  have ha := active_mass p.2.1
  have hb := active_mass p.2.2.1
  have hp := active_mass p.2.2.2.1
  have hq := bonus_upper s t (opp b)
  have hc := bonus_upper s t c
  have pa := lower_bill s t a
  have pb := bill_nonneg s t b
  have pp := lower_bill s t (opp a)
  rw [a₂] at hp pp B
  rw [b₁] at hb
  rw [b₂] at hq
  rw [c₁] at hc
  unfold offsetH
  constructor
  · linarith only [A,B,E,hb,hp,hq,hc,pa,pb,pp]
  · linarith only [E,ha,hc,hq,pa,pp]

theorem limits_at_restart (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (e : u = lastIdle s t a) :
    2*surplusH s u + u + H s u b - 2*H s u (opp c) + 2*baseH s t (opp a)
      + 2 + 2*bonus a ≤ (t:ℤ) + 3*offsetH t a ∧
    surplusH s (lastIdle s t (opp a)) + H s u b ≤ (t:ℤ) + offsetH t a := by
  obtain ⟨B,E⟩ := height_bills p
  have le : u ≤ t := e ▸ (idle_bounds s t a).1
  obtain ⟨x,y⟩ := run_order p prior
  have a₁ : H s t a + u = H s u a + t := uninterrupted e.ge le
  have b₁ : H s t b + u = H s u b + t :=
    uninterrupted ((x.trans y).le.trans e.ge) le
  have p₁ : H s t (opp a) + u = H s u (opp a) + t := uninterrupted (y.le.trans e.ge) le
  have q₁ := height_mono s (opp b) le
  have c₁ := height_mono s c le
  have w : baseH s t a = H s u a := by rw [e]
  have r := side_high s u p.1
  unfold surplusH
  constructor
  · linarith only [B,b₁,p₁,q₁,c₁,w,r]
  · let n := lastIdle s t (opp a)
    have nt : n ≤ t := (idle_bounds s t (opp a)).1
    have S := side_high s n p.1
    have b₂ : H s t b + n = H s n b + t := uninterrupted x.le nt
    have q₂ := height_mono s (opp b) nt
    have c₂ := height_mono s c nt
    have a₂ := height_rate s n a
    have r₂ := height_rate s n (opp c)
    have pp : baseH s t (opp a) = H s n (opp a) := rfl
    linarith only [E,a₁,b₁,w,S,b₂,q₂,c₂,a₂,r₂,pp]

theorem split_horizon (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (e : u = lastIdle s t a) :
    2*surplusH s u + 2 ≤ t ∧ 2*surplusH s u + surplusH s (lastIdle s t (opp a)) + u ≤ 2*(t:ℤ) := by
  obtain ⟨L,E⟩ := limits_at_restart p prior e
  obtain ⟨b₁,_,a₂,_,_,sign⟩ := sign_pattern p.1
  have J : H s u (opp c) ≤ H s u b + baseH s t (opp a) + bonus b := by
    rw [e]
    exact through_b p prior
  have cap := height_rate s u (opp c)
  have tr : 2*surplusH s u + baseH s t (opp a) + 1 + 3*bonus a
      ≤ (t:ℤ) + 3*offsetH t a := by
    linarith only [L,J,cap,b₁]
  have init : bonus a ≤ baseH s t (opp a) := by
    rcases sign with h|h
    · rw [h]
      exact h_lo _ _ _
    rw [h]
    have l : opp a ∉ ({0,1,2} : Finset D) := by
      have k : ∀ i : D, bonus i = 0 → i ∉ ({0,1,2} : Finset D) := by decide
      exact k (opp a) (by omega)
    exact (minus_one s _ l).trans (height_mono s _ (middle_positive p))
  have parity : (t:ℤ)%2 = 0 ∨ (t:ℤ)%2 = 1 := by omega
  have le : offsetH t a ≤ bonus a := by
    unfold offsetH
    rcases sign with h|h <;> rw [h] <;> omega
  constructor
  · unfold offsetH at tr
    rcases sign with h|h <;> rw [h] at tr <;> omega
  · linarith only [L,E,J,b₁,le]

theorem first_split_bounds (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k) :
    12 ≤ t ∧ 2*(t:ℤ) + 18 ≤ high s t := by
  obtain ⟨a,b,c,p⟩ := orient sp
  let u := lastIdle s t a
  have le : u ≤ t := (idle_bounds s t a).1
  have st : 4 ≤ u := final_start p prior
  have h := prefix_five s u st (fun i l => prior i (lt_of_lt_of_le l le))
  have g := final_run_bound p prior
  obtain ⟨x,y⟩ := split_horizon p prior (show u = lastIdle s t a by rfl)
  unfold surplusH at x y
  constructor
  · omega
  · let n := lastIdle s t (opp a)
    have pos := idle_loss p.2.2.2.1 (middle_positive p)
    have ph : 0 ≤ baseH s t (opp a) := h_lo _ _ _
    have nt : n ≤ t := (idle_bounds s t (opp a)).1
    have minN : 2 ≤ n := by unfold n; omega
    have mid : 3*(n:ℤ)+3 ≤ high s n := by
      rcases eq_or_lt_of_le minN with e|e
      · rw [← e]
        exact second_high s
      have := prefix_high s n e (fun i hi => prior i (hi.trans_le nt))
      omega
    linarith only [h,g,y,mid]

theorem unconditional61 (stop : Contained (play s m)) : 61 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  obtain ⟨a,b⟩ := first_split_bounds sp prior
  have w := split_cost stop sp prior
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Transfer.lean**

~~~~lean file=lean/Transfer.lean
import Window
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u r n m : ℕ} {a b c d : D}

theorem surplus_before (prior : ∀ k < t, ¬splitAt s k) (rt : r ≤ t) :
    surplusH s r ≤ surplusH s t := by
  have x := over_span (s:=s) rt 3 (fun i _ e =>
    before_split s i (fun k h => prior k (lt_trans h e)))
  unfold surplusH
  omega

theorem four_during (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (lo : lastIdle s t a ≤ r) (hi : r ≤ t) :
    high s r + 4*(t:ℤ) ≤ high s t + 4*(r:ℤ) := by
  have x := uninterrupted lo hi
  have y := uninterrupted ((run_order p prior).2.le.trans lo) hi
  have w := other_axes s a hi prior
  linarith only [x,y,w]

/-- Apply the two restart estimates to any earlier observation. -/
theorem transfer (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) (rt : r ≤ t)
    (k : ℕ) (elapsed : r + k ≤ t)
    (wide : 2*(k:ℤ)+1 ≤ high s r + span s r b - 4*(r:ℤ))
    (tall : 2*(k:ℤ)+(r:ℤ) ≤ 2*surplusH s r) :
    surplusH s r + k ≤ surplusH s t := by
  rcases le_total r (lastIdle s t a) with ru|ur
  · have w := final_run_window p prior ru
    have ut := (idle_bounds s t a).1
    have g := surplus_before (t:=lastIdle s t a)
      (fun i h => prior i (h.trans_le ut)) ru
    have l := final_run_bound p prior
    unfold surplusH at *
    omega
  have h := four_during p prior ur rt
  unfold surplusH
  omega

theorem split_twenty (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k) :
    2*(t:ℤ)+20 ≤ high s t := by
  obtain ⟨a,b,c,p⟩ := orient sp
  let n := lastIdle s t (opp a)
  let u := lastIdle s t a
  have le : u ≤ t := (idle_bounds s t a).1
  have st : 4 ≤ u := final_start p prior
  have h := prefix_five s u st (fun i l => prior i (lt_of_lt_of_le l le))
  have g := final_run_bound p prior
  have late := (first_split_bounds sp prior).1
  rcases le_total 4 n with start|early
  · have nt : n ≤ t := (idle_bounds s t (opp a)).1
    have mid := prefix_five s n start (fun i l => prior i (lt_of_lt_of_le l nt))
    have y := (split_horizon p prior (show u = lastIdle s t a by rfl)).2
    unfold surplusH at y
    linarith only [h,g,y,mid]
  have w := after_middle p prior early st
  have e := fourth_high s (fun i l => prior i (by omega))
  unfold surplusH at w
  unfold u at h
  omega

theorem unconditional65 (stop : Contained (play s m)) : 65 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have a := (first_split_bounds sp prior).1
  have b := split_twenty sp prior
  have w := split_cost stop sp prior
  omega

theorem reserve64 (early : 243 ≤ high s 64) (rt : 64 ≤ t)
    (prior : ∀ k < t, ¬splitAt s k) (i : D) :
    4*(t:ℤ)+36 ≤ high s t + span s t i := by
  have f := fan_width s i 64 (fun k e => prior k (e.trans_le rt))
  have a := reserve_span s i rt prior
  omega

theorem later_height (sp : splitAt s t) (prior : ∀ k < t, ¬splitAt s k)
    (early : 243 ≤ high s 64) (late : 81 ≤ t) :
    3*(t:ℤ)+68 ≤ high s t := by
  obtain ⟨a,b,c,p⟩ := orient sp
  have wide := reserve64 early (t:=64) le_rfl (fun i e => prior i (by omega)) b
  have f := transfer p prior (r:=64) (by omega) 17 (by omega)
    (by omega) (by unfold surplusH; omega)
  unfold surplusH at f
  omega

theorem conditional944 (stop : Contained (play s m))
    (clean : ∀ i < 260, ¬splitAt s i) (early : 243 ≤ high s 64) :
    944 ≤ (rim (burn s m)).card := by
  obtain ⟨t,sp,prior⟩ := first_split_exists stop
  have late : 260 ≤ t := le_of_not_gt (fun h => clean t h sp)
  have hi := later_height sp prior early (by omega)
  obtain ⟨j,d,_,_,x,y⟩ := later_single (u:=t+19) stop sp prior (by omega) (by
    intro i
    have := reserve64 early (t:=t) (by omega) prior i
    omega)
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**TwoSides.lean**

~~~~lean file=lean/TwoSides.lean
import Pressure
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {k l j u t : ℕ} {a b c d f : D}

theorem pair_early (ne : f ≠ a) (kl : k ≤ l) (lj : l ≤ j)
    (aoff : ¬active s j a) (foff : ¬active s l f)
    (run : ∀ i, k ≤ i → i < j → active s i a) :
    H s k a + amount s k {a,f} + max 0 (amount s k {f} - 2*(k:ℤ) - 3) ≤
       H s j a + 2*(k:ℤ) + 4 := by
  have x : credit s k {a,f} ≤ credit s l {a,f} := credit_mono s {a,f} kl
  have z : credit s l {a} ≤ credit s j {a} := credit_mono s {a} lj
  have y : front s l {a,f} = front s l {a} := by
    rw [Finset.pair_comm,drop_off foff]
  have p := hold kl foff
  have q := height_mono s f kl
  have r := height_run (kl.trans lj) run
  have b := seen_le s j
  have za := short_step s k a
  have zf := short_step s k f
  change 2*M s k a - bonus a ≤ H s k a at za
  change 2*M s k f - bonus f ≤ H s k f at zf
  have va := bonus_upper s j a
  have vf := bonus_upper s l f
  simp only [credit,y,empty_side aoff,card_empty,mass,sum_pair ne.symm,sum_singleton] at x z
  unfold amount at *
  omega

theorem pair_late (adj : sides a b c) (kj : k ≤ j)
    (aoff : ¬active s j a)
    (run : ∀ i, k ≤ i → i < j → active s i a)
    (frun : ∀ i, k ≤ i → i ≤ j → active s i (opp c)) :
    amount s k {a,opp c} + H s k (opp c) + bonus a ≤
      H s (j+1) (opp a) + H s k b + 2*(k:ℤ) + 8 := by
  have ne : a ≠ opp c := by
    rcases adj with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  have angles : sides (opp c) b (opp a) := by
    rcases adj with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
  have cp : ((front s j {opp c}).card : ℤ) + M s j (opp c) ≤
      M s (j+1) b + M s (j+1) (opp a) + bonus (opp c) := by
    have h := fresh_capacity (frun j kj le_rfl)
    rcases angles with ⟨x,y⟩|⟨x,y⟩ <;> rw [x,y] <;> omega
  have x : credit s k {a,opp c} ≤ credit s j {a,opp c} := credit_mono s {a,opp c} kj
  simp only [credit,drop_off aoff,mass,sum_pair ne] at x
  have p := height_run kj run
  have q := height_run kj (fun i h f => frun i h f.le)
  have r := rate_from s b (show k ≤ j+1 by omega)
  have a₁ := short_step s k a
  have f₁ := short_step s k (opp c)
  have b₁ := short_step s (j+1) b
  have d₁ := short_step s (j+1) (opp a)
  change 2*M s k a - bonus a ≤ H s k a at a₁
  change 2*M s k (opp c) - bonus (opp c) ≤ H s k (opp c) at f₁
  change 2*M s (j+1) b - bonus b ≤ H s (j+1) b at b₁
  change 2*M s (j+1) (opp a) - bonus (opp a) ≤ H s (j+1) (opp a) at d₁
  have w := bonus_upper s j a
  have z := bonus_upper s j (opp c)
  have seenB := seen_le s j
  obtain ⟨signB,_,signD,_,signF,_⟩ := sign_pattern adj
  unfold amount
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

**Validation.lean**

~~~~lean file=lean/Validation.lean
import Oriented
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
open Finset Front Deadlines
variable {s : Strategy} {A : Finset V} {t j K m fuel modCount tag : ℕ} {a b c : D} {h : Rise}
  {board activeSet guards banned left : ℕ}

theorem choose_tag (A : Finset V) (pos : 0 < modCount) :
    ∃ tag < modCount, ∀ x, Codes A x → x%modCount = tag := by
  by_cases yes : ∃ x, Codes A x
  · obtain ⟨x,cx⟩ := yes
    refine ⟨x%modCount,Nat.mod_lt _ pos,?_⟩
    intro y cy
    have same : y=x := by
      apply Nat.eq_of_testBit_eq
      intro i
      have iff := (cy.2 i).trans (cx.2 i).symm
      unfold bitAt at iff
      cases e : y.testBit i <;> cases f : x.testBit i <;> simp_all only [Bool.false_eq_true,
        false_iff,not_true_eq_false,iff_false]
    rw [same]
  exact ⟨0,pos,fun y h => (yes ⟨y,h⟩).elim⟩

/-- The tag is only a partition of the search. All possible values are checked. -/
theorem excludes (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18)
    (perm : Permits s t K a b c)
    (plays : ∀ k ≤ 17, burn s k = ball A k)
    (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i)
    (correct : ∀ x, Codes (ball A 5) x → x%modCount = tag)
    (jt : j ≤ lastIdle s t a) (date : j+fuel = 17)
    (hb : Codes (ball A j) board) (hf : Codes (wave A j) activeSet)
    (hg : Codes (due A j) guards) (hw : Codes ((due A j).biUnion nbrs) banned)
    (sl : left + (due A j).card = j) (mh : Matches h s j)
    (yes : visit K modCount tag fuel j board activeSet guards banned left h = true) : False := by
  induction fuel generalizing j board activeSet guards banned left h with
  | zero =>
    rw [visit] at yes
    exact reject_no perm p prior mh jt yes
  | succ k ih =>
    have lim : j ≤ 16 := by omega
    let f := fun x avail =>
      let fresh := minus (newSites j activeSet board guards) x
      visit K modCount tag k (j+1) (board ||| fresh) fresh (guards ||| x) (banned ||| around (j+1) x)
        avail (climb j fresh h)
    let rest := branch j board (banned ||| repeated j activeSet) f 48
      (newSites j activeSet board guards) 0 (left+1)
    rw [visit] at yes
    rcases Bool.or_eq_true_iff.mp yes with hit|carry
    · rcases Bool.or_eq_true_iff.mp hit with w|w
      · obtain ⟨eq,wrong⟩ := Bool.and_eq_true_iff.mp w
        have e := beq_iff_eq.mp eq
        subst j
        rw [correct board hb] at wrong
        simp at wrong
      exact reject_no perm p prior mh jt w
    obtain ⟨later,go⟩ := phase perm p prior mh jt (rest:=rest)
      (Bool.or_eq_true_iff.mpr (Or.inr carry))
    obtain ⟨x,avail,cx,cost,run⟩ := one_round ok nf lim hb hf hg hw sl (f:=f) go
    obtain ⟨b',q',g',w'⟩ := update ok.1 lim x hb hf hg hw cx
    have up := climb_ok ok.1 (plays j (by omega)).symm (plays (j+1) (by omega)).symm lim q' mh
    exact ih later (by omega) b' q' g' w' cost up run

theorem sound (K : ℕ) (pos : 0 < modCount)
    (check : ∀ tag : Fin modCount, certify K modCount tag.val = true)
    (stop : Contained (play s m)) :
    K < (rim (burn s m)).card := by
  by_contra! small
  obtain ⟨A,ok,nf⟩ := normal_form (K:=K) ⟨_,eligible_of stop small⟩ 18
  obtain ⟨q,n,h,g,run,_⟩ := realize_normal ok 17
  obtain ⟨t,sp,prior⟩ := first_split_exists h
  obtain ⟨a,b,c,p⟩ := orient sp
  obtain ⟨tag,lt,selected⟩ := choose_tag (ball A 5) pos
  have hb : Codes (ball A 0) (1 <<< 2112) := origin_bits
  have hf : Codes (wave A 0) (1 <<< 2112) := origin_bits
  have hg : Codes (due A 0) 0 := empty_bits
  have hw : Codes ((due A 0).biUnion nbrs) 0 := by simpa [due] using empty_bits
  exact excludes ⟨ok.1,fun j _ => (ok.2 j).1⟩ nf (permitted_small h g p sp prior) run p prior selected (Nat.zero_le _) (by decide : 0+17=17)
    hb hf hg hw (by simp [due] : 0 + (due A 0).card = 0) (start_matches _) (check ⟨tag,lt⟩)

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Waves.lean**

~~~~lean file=lean/Waves.lean
import Minimum
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
open Finset
variable {A : Finset V} {d t L K : ℕ} {w x y z : V}

def wave (A : Finset V) : ℕ → Finset V
  | 0 => {origin}
  | t+1 => ball A (t+1) \ ball A t

def options (A : Finset V) (t : ℕ) :=
  (ball A t).biUnion nbrs \ (ball A t ∪ due A t)

def selected (A : Finset V) (t : ℕ) := due A (t+1) \ due A t

theorem selected_iff (o : origin ∈ A) :
    x ∈ selected A t ↔ x ∈ options A t ∧ x ∉ A := by
  rw [selected,options,mem_sdiff,mem_sdiff,mem_union,due,mem_sdiff]
  constructor
  · rintro ⟨⟨a,b⟩,c⟩
    exact ⟨⟨a,fun g => g.elim (fun v => b (inner o t v)) c⟩,b⟩
  rintro ⟨⟨a,b⟩,c⟩
  exact ⟨⟨a,c⟩,fun e => b (.inr e)⟩

theorem options_wave (A : Finset V) (t : ℕ) :
    options A t = (wave A t).biUnion nbrs \ (ball A t ∪ due A t) := by
  cases t with
  | zero => rfl
  | succ t =>
    ext v
    simp only [options,wave,mem_sdiff,mem_biUnion]
    constructor
    · rintro ⟨⟨y,m,a⟩,b⟩
      refine ⟨⟨y,⟨m,?_⟩,a⟩,b⟩
      intro h
      by_cases inside : v ∈ A
      · exact b (mem_union_left _ (reach_next h a inside))
      exact b (mem_union_right _ (due_next h a inside))
    rintro ⟨⟨y,⟨m,_⟩,a⟩,b⟩
    exact ⟨⟨y,m,a⟩,b⟩

theorem next_wave (o : origin ∈ A) (t : ℕ) :
    wave A (t+1) = options A t \ selected A t := by
  ext v
  rw [wave,ball,mem_sdiff,mem_union,mem_inter,mem_sdiff,selected_iff o]
  constructor
  · rintro ⟨m,h⟩
    obtain ⟨x,y⟩ := m.resolve_left h
    exact ⟨mem_sdiff.mpr ⟨x,fun a =>
      (mem_union.mp a).elim h (fun d => outside d y)⟩,fun a => a.2 y⟩
  rintro ⟨e,f⟩
  obtain ⟨x,y⟩ := mem_sdiff.mp e
  exact ⟨.inr ⟨x,Classical.byContradiction fun v => f ⟨e,v⟩⟩,
    fun a => y (mem_union_left _ a)⟩

theorem accumulate (A : Finset V) (t : ℕ) :
    ball A (t+1) = ball A t ∪ wave A (t+1) ∧
    due A (t+1) = due A t ∪ selected A t := by
  have e (X Y : Finset V) (sub : X ⊆ Y) : Y = X ∪ (Y \ X) := by
    ext v
    rw [mem_union,mem_sdiff]
    constructor
    · intro h
      by_cases m : v ∈ X
      · exact .inl m
      exact .inr ⟨h,m⟩
    exact fun h => h.elim (@sub v) And.left
  exact ⟨e _ _ (balls A (Nat.le_succ t)),e _ _ (obligations A (Nat.le_succ t))⟩

theorem one_old (nf : Normal A L) (lt : d < L) (h : First A w d) :
    ∃! x, x ∈ nbrs w ∧ x ∈ ball A d := by
  obtain ⟨x,u,v⟩ := mem_biUnion.mp (mem_sdiff.mp h.1).1
  refine ⟨x,⟨reverse_nbr v,u⟩,?_⟩
  intro y e
  exact unique_contact nf lt h e.1 (reverse_nbr v)
    (mem_union_left _ (balls A (by omega : d ≤ d+2) e.2))
    (mem_union_left _ (balls A (by omega : d ≤ d+2) u))

theorem no_peer (o : origin ∈ A) (nf : Normal A L) (lt : d < L) (h : First A w d)
    (v : x ∈ nbrs w) : x ∉ due A (d+1) := by
  intro e
  obtain ⟨u,⟨a,b⟩,_⟩ := one_old nf lt h
  have eq := unique_contact nf lt h v a (mem_union_right _ e)
    (mem_union_left _ (balls A (by omega : d ≤ d+2) b))
  exact outside e (eq.symm ▸ inner o d b)

end Bio.hexagonal_grid_firefighter_one_per_turn.Deadlines
~~~~

**Window.lean**

~~~~lean file=lean/Window.lean
import Surplus

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t u r n m : ℕ} {a b c d : D}

theorem offset_cap (i : D) (n : ℕ) : offsetH n i ≤ bonus i := by
  have h : bonus i = 0 ∨ bonus i = 1 := by unfold bonus; split <;> simp
  unfold offsetH
  rcases h with g|g <;> rw [g] <;> omega

theorem middle_budget (p : pattern s t a b c) :
    2*baseH s t (opp a) + H s t c + baseH s t a + 1 ≤ 2*(lastIdle s t (opp a):ℤ) := by
  have B := (split_accounts p).2.1
  have hp := active_mass p.2.2.2.1
  have hc := bonus_upper s t c
  have pa := lower_bill s t a
  have pb := bill_nonneg s t b
  have r := idle_run s t (opp a)
  have off := offset_cap a t
  obtain ⟨_,c₁,a₂,_,_,_⟩ := sign_pattern p.1
  rw [a₂] at hp B
  rw [c₁] at hc
  unfold offsetH at off
  linarith only [hp,hc,pa,pb,B,r,off]

theorem before_middle (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (le : r ≤ lastIdle s t (opp a)) :
    high s r + span s r b - 4*(r:ℤ) - 2 ≤ 2*((t:ℤ) - lastIdle s t a) := by
  let n := lastIdle s t (opp a)
  have nt : n ≤ t := (idle_bounds s t (opp a)).1
  have pitch := reserve_span s b le (fun k e => prior k (e.trans_le nt))
  have e := p.1
  have ac := corner s n (show sides a c b from
    e.elim (fun h => Or.inr ⟨h.2,h.1⟩) (fun h => Or.inl ⟨h.2,h.1⟩))
  have aa := corner s n (show sides (opp b) (opp a) c from by
    rcases e with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide)
  rw [(opp_facts a).2,(opp_facts b).2] at aa
  have x := offset_cap a t
  obtain ⟨b₁,c₁,_,_,_,_⟩ := sign_pattern p.1
  have side := side_high s n p.1
  have Eb := (height_bills p).2
  have A := idle_run s t a
  have B := uninterrupted (run_order p prior).1.le nt
  have f := height_mono s c nt
  have g := height_mono s (opp b) nt
  have P : baseH s t (opp a) = H s n (opp a) := rfl
  unfold span at pitch ⊢
  linarith only [pitch,aa,ac,x,b₁,c₁,side,Eb,A,B,f,g,P]

theorem after_middle (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (lo : lastIdle s t (opp a) ≤ r) (hi : r ≤ lastIdle s t a) :
    2*surplusH s r - (r:ℤ) - 1 ≤ 2*((t:ℤ) - lastIdle s t a) := by
  let n := lastIdle s t (opp a)
  have rt := hi.trans (idle_bounds s t a).1
  have ac := corner s n (show sides a c b from
    p.1.elim (fun h => Or.inr ⟨h.2,h.1⟩) (fun h => Or.inl ⟨h.2,h.1⟩))
  have b₁ := (sign_pattern p.1).1
  have x := offset_cap a t
  have side := side_high s r p.1
  have Eb := (height_bills p).2
  have A := idle_run s t a
  have B := uninterrupted ((run_order p prior).1.le.trans lo) rt
  have h := (run_order p prior).1
  have b₂ := height_run (s:=s) (d:=b) lo (fun k a₁ c₁ =>
    (idle_bounds s t b).2.2 k (h.le.trans a₁) (c₁.trans_le rt))
  have d₂ := height_run (s:=s) (d:=opp a) lo (fun k a₁ c₁ =>
    (idle_bounds s t (opp a)).2.2 k a₁ (c₁.trans_le rt))
  have f := height_mono s c rt
  have g := height_mono s (opp b) rt
  have P : baseH s t (opp a) = H s n (opp a) := rfl
  have w := rate_from s (opp c) lo
  have q := middle_budget p
  have v := h_lo s t c
  have l : H s r a ≤ baseH s t a := height_mono _ _ hi
  have l' := height_rate s r a
  unfold surplusH
  linarith only [ac,b₁,x,side,Eb,A,B,b₂,d₂,f,g,P,w,q,v,l,l']

theorem final_run_window (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (hi : r ≤ lastIdle s t a) :
    min (high s r + span s r b - 4*(r:ℤ) - 2) (2*surplusH s r - r - 1) ≤
      2*((t:ℤ) - lastIdle s t a) := by
  rcases le_total r (lastIdle s t (opp a)) with e|e
  · exact (min_le_left _ _).trans (before_middle p prior e)
  exact (min_le_right _ _).trans (after_middle p prior e hi)
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
~~~~

### First exhaustive calculation

**Part000.lean**

~~~~lean file=parts/Part000.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part000 : certify 200 113 0 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part001.lean**

~~~~lean file=parts/Part001.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part001 : certify 200 113 1 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part002.lean**

~~~~lean file=parts/Part002.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part002 : certify 200 113 2 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part003.lean**

~~~~lean file=parts/Part003.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part003 : certify 200 113 3 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part004.lean**

~~~~lean file=parts/Part004.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part004 : certify 200 113 4 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part005.lean**

~~~~lean file=parts/Part005.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part005 : certify 200 113 5 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part006.lean**

~~~~lean file=parts/Part006.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part006 : certify 200 113 6 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part007.lean**

~~~~lean file=parts/Part007.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part007 : certify 200 113 7 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part008.lean**

~~~~lean file=parts/Part008.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part008 : certify 200 113 8 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part009.lean**

~~~~lean file=parts/Part009.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part009 : certify 200 113 9 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part010.lean**

~~~~lean file=parts/Part010.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part010 : certify 200 113 10 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part011.lean**

~~~~lean file=parts/Part011.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part011 : certify 200 113 11 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part012.lean**

~~~~lean file=parts/Part012.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part012 : certify 200 113 12 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part013.lean**

~~~~lean file=parts/Part013.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part013 : certify 200 113 13 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part014.lean**

~~~~lean file=parts/Part014.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part014 : certify 200 113 14 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part015.lean**

~~~~lean file=parts/Part015.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part015 : certify 200 113 15 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part016.lean**

~~~~lean file=parts/Part016.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part016 : certify 200 113 16 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part017.lean**

~~~~lean file=parts/Part017.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part017 : certify 200 113 17 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part018.lean**

~~~~lean file=parts/Part018.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part018 : certify 200 113 18 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part019.lean**

~~~~lean file=parts/Part019.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part019 : certify 200 113 19 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part020.lean**

~~~~lean file=parts/Part020.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part020 : certify 200 113 20 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part021.lean**

~~~~lean file=parts/Part021.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part021 : certify 200 113 21 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part022.lean**

~~~~lean file=parts/Part022.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part022 : certify 200 113 22 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part023.lean**

~~~~lean file=parts/Part023.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part023 : certify 200 113 23 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part024.lean**

~~~~lean file=parts/Part024.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part024 : certify 200 113 24 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part025.lean**

~~~~lean file=parts/Part025.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part025 : certify 200 113 25 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part026.lean**

~~~~lean file=parts/Part026.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part026 : certify 200 113 26 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part027.lean**

~~~~lean file=parts/Part027.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part027 : certify 200 113 27 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part028.lean**

~~~~lean file=parts/Part028.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part028 : certify 200 113 28 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part029.lean**

~~~~lean file=parts/Part029.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part029 : certify 200 113 29 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part030.lean**

~~~~lean file=parts/Part030.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part030 : certify 200 113 30 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part031.lean**

~~~~lean file=parts/Part031.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part031 : certify 200 113 31 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part032.lean**

~~~~lean file=parts/Part032.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part032 : certify 200 113 32 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part033.lean**

~~~~lean file=parts/Part033.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part033 : certify 200 113 33 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part034.lean**

~~~~lean file=parts/Part034.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part034 : certify 200 113 34 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part035.lean**

~~~~lean file=parts/Part035.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part035 : certify 200 113 35 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part036.lean**

~~~~lean file=parts/Part036.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part036 : certify 200 113 36 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part037.lean**

~~~~lean file=parts/Part037.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part037 : certify 200 113 37 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part038.lean**

~~~~lean file=parts/Part038.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part038 : certify 200 113 38 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part039.lean**

~~~~lean file=parts/Part039.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part039 : certify 200 113 39 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part040.lean**

~~~~lean file=parts/Part040.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part040 : certify 200 113 40 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part041.lean**

~~~~lean file=parts/Part041.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part041 : certify 200 113 41 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part042.lean**

~~~~lean file=parts/Part042.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part042 : certify 200 113 42 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part043.lean**

~~~~lean file=parts/Part043.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part043 : certify 200 113 43 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part044.lean**

~~~~lean file=parts/Part044.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part044 : certify 200 113 44 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part045.lean**

~~~~lean file=parts/Part045.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part045 : certify 200 113 45 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part046.lean**

~~~~lean file=parts/Part046.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part046 : certify 200 113 46 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part047.lean**

~~~~lean file=parts/Part047.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part047 : certify 200 113 47 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part048.lean**

~~~~lean file=parts/Part048.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part048 : certify 200 113 48 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part049.lean**

~~~~lean file=parts/Part049.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part049 : certify 200 113 49 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part050.lean**

~~~~lean file=parts/Part050.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part050 : certify 200 113 50 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part051.lean**

~~~~lean file=parts/Part051.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part051 : certify 200 113 51 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part052.lean**

~~~~lean file=parts/Part052.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part052 : certify 200 113 52 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part053.lean**

~~~~lean file=parts/Part053.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part053 : certify 200 113 53 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part054.lean**

~~~~lean file=parts/Part054.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part054 : certify 200 113 54 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part055.lean**

~~~~lean file=parts/Part055.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part055 : certify 200 113 55 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part056.lean**

~~~~lean file=parts/Part056.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part056 : certify 200 113 56 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part057.lean**

~~~~lean file=parts/Part057.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part057 : certify 200 113 57 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part058.lean**

~~~~lean file=parts/Part058.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part058 : certify 200 113 58 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part059.lean**

~~~~lean file=parts/Part059.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part059 : certify 200 113 59 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part060.lean**

~~~~lean file=parts/Part060.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part060 : certify 200 113 60 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part061.lean**

~~~~lean file=parts/Part061.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part061 : certify 200 113 61 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part062.lean**

~~~~lean file=parts/Part062.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part062 : certify 200 113 62 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part063.lean**

~~~~lean file=parts/Part063.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part063 : certify 200 113 63 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part064.lean**

~~~~lean file=parts/Part064.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part064 : certify 200 113 64 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part065.lean**

~~~~lean file=parts/Part065.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part065 : certify 200 113 65 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part066.lean**

~~~~lean file=parts/Part066.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part066 : certify 200 113 66 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part067.lean**

~~~~lean file=parts/Part067.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part067 : certify 200 113 67 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part068.lean**

~~~~lean file=parts/Part068.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part068 : certify 200 113 68 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part069.lean**

~~~~lean file=parts/Part069.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part069 : certify 200 113 69 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part070.lean**

~~~~lean file=parts/Part070.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part070 : certify 200 113 70 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part071.lean**

~~~~lean file=parts/Part071.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part071 : certify 200 113 71 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part072.lean**

~~~~lean file=parts/Part072.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part072 : certify 200 113 72 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part073.lean**

~~~~lean file=parts/Part073.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part073 : certify 200 113 73 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part074.lean**

~~~~lean file=parts/Part074.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part074 : certify 200 113 74 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part075.lean**

~~~~lean file=parts/Part075.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part075 : certify 200 113 75 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part076.lean**

~~~~lean file=parts/Part076.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part076 : certify 200 113 76 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part077.lean**

~~~~lean file=parts/Part077.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part077 : certify 200 113 77 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part078.lean**

~~~~lean file=parts/Part078.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part078 : certify 200 113 78 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part079.lean**

~~~~lean file=parts/Part079.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part079 : certify 200 113 79 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part080.lean**

~~~~lean file=parts/Part080.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part080 : certify 200 113 80 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part081.lean**

~~~~lean file=parts/Part081.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part081 : certify 200 113 81 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part082.lean**

~~~~lean file=parts/Part082.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part082 : certify 200 113 82 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part083.lean**

~~~~lean file=parts/Part083.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part083 : certify 200 113 83 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part084.lean**

~~~~lean file=parts/Part084.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part084 : certify 200 113 84 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part085.lean**

~~~~lean file=parts/Part085.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part085 : certify 200 113 85 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part086.lean**

~~~~lean file=parts/Part086.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part086 : certify 200 113 86 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part087.lean**

~~~~lean file=parts/Part087.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part087 : certify 200 113 87 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part088.lean**

~~~~lean file=parts/Part088.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part088 : certify 200 113 88 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part089.lean**

~~~~lean file=parts/Part089.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part089 : certify 200 113 89 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part090.lean**

~~~~lean file=parts/Part090.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part090 : certify 200 113 90 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part091.lean**

~~~~lean file=parts/Part091.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part091 : certify 200 113 91 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part092.lean**

~~~~lean file=parts/Part092.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part092 : certify 200 113 92 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part093.lean**

~~~~lean file=parts/Part093.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part093 : certify 200 113 93 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part094.lean**

~~~~lean file=parts/Part094.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part094 : certify 200 113 94 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part095.lean**

~~~~lean file=parts/Part095.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part095 : certify 200 113 95 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part096.lean**

~~~~lean file=parts/Part096.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part096 : certify 200 113 96 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part097.lean**

~~~~lean file=parts/Part097.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part097 : certify 200 113 97 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part098.lean**

~~~~lean file=parts/Part098.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part098 : certify 200 113 98 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part099.lean**

~~~~lean file=parts/Part099.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part099 : certify 200 113 99 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part100.lean**

~~~~lean file=parts/Part100.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part100 : certify 200 113 100 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part101.lean**

~~~~lean file=parts/Part101.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part101 : certify 200 113 101 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part102.lean**

~~~~lean file=parts/Part102.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part102 : certify 200 113 102 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part103.lean**

~~~~lean file=parts/Part103.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part103 : certify 200 113 103 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part104.lean**

~~~~lean file=parts/Part104.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part104 : certify 200 113 104 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part105.lean**

~~~~lean file=parts/Part105.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part105 : certify 200 113 105 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part106.lean**

~~~~lean file=parts/Part106.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part106 : certify 200 113 106 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part107.lean**

~~~~lean file=parts/Part107.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part107 : certify 200 113 107 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part108.lean**

~~~~lean file=parts/Part108.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part108 : certify 200 113 108 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part109.lean**

~~~~lean file=parts/Part109.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part109 : certify 200 113 109 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part110.lean**

~~~~lean file=parts/Part110.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part110 : certify 200 113 110 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part111.lean**

~~~~lean file=parts/Part111.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part111 : certify 200 113 111 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Part112.lean**

~~~~lean file=parts/Part112.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 180000000 in
set_option maxRecDepth 24000 in
theorem part112 : certify 200 113 112 = true := by decide +kernel

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

### Height constraints and second exhaustive calculation

**Accrue.lean**

~~~~lean file=heights/Accrue.lean
import Driven
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Front Deadlines Checker Load
variable {s : Strategy} {u n j v q d m : ℕ}

theorem accrue (r : Ready s j u) (g : strong s (v-d)) (reduced : q ≤ j) (pos : 0 < q)
    (lo : v ≤ u) (prop : 2*d < q) (enough : 18 ≤ v-d)
    (deadline : u+4*q+1 ≤ n) (num : m ≤ earlySize (v-d) + d*(q-1-d) + 3*q^2 + 2*q) :
    m + freed s 18 ≤ (burn s n).card := by
  have init := early_size g (le_refl _)
  have granted := freed_mono s enough
  have left := card_le_card (burn_mono s (show v-d ≤ u-d by omega))
  have pressure : 2*(u:ℤ)+2*(q:ℤ)-1 ≤ high s u := by have := r.2.1;omega
  have pre := prior_area pressure (by omega : d ≤ u) prop
  have mid := quadratic pos pressure r.2.2
  have last := card_le_card (burn_mono s deadline)
  omega

theorem restrict {z : ℕ} (g : strong s u) (h : z ≤ u) : strong s z :=
  fun i e => g i (e.trans h)

set_option maxRecDepth 4000 in
set_option maxHeartbeats 1800000 in
theorem rise6333 (initial : Reached s 0) : 6333 + freed s 18 ≤ (burn s 229).card := by
  rcases choose initial with ⟨u,lo,hi,r,g⟩|⟨u,lo,hi,r,g⟩
  · by_cases earliest : u=47
    · have x := accrue (m:=6320) (q:=42) (d:=6) (n:=216) (v:=47) r
        (restrict g (by omega)) (by decide) (by decide) lo (by decide) (by decide)
        (by omega) (by decide)
      have late : ¬ Contained (play s 229) := fun h => by have := date230 h;omega
      have z := slopes late (by decide : 216 ≤ 229)
      omega
    rcases le_or_gt u 55 with first|after
    · exact accrue (v:=48) (q:=42) (d:=5) r (restrict g (by omega))
        (by decide) (by decide) (by omega) (by decide) (by decide) (by omega) (by decide)
    rcases le_or_gt u 61 with second|after'
    · exact accrue (v:=56) (q:=41) (d:=2) r (restrict g (by omega))
        (by decide) (by decide) (by omega) (by decide) (by decide) (by omega) (by decide)
    exact accrue (v:=62) (q:=40) (d:=0) r (restrict g (by omega))
      (by decide) (by decide) (by omega) (by decide) (by decide) (by omega) (by decide)
  exact accrue (v:=43) (q:=43) (d:=8) r g (by decide) (by decide)
    lo (by decide) (by decide) (by omega) (by decide)

theorem surplus6333 (s : Strategy) : 6333 + freed s 18 ≤ (burn s 229).card := by
  obtain ⟨A,p,o,fits,nf,pos,plays,cost⟩ := fixed_date s 229 (by decide)
  have initial : Reached p 0 := low ⟨o,fun t e => fits t (by omega)⟩ nf pos
    (fun _ h => plays _ (by omega))
  have z := rise6333 initial
  omega

theorem sites6333 (s : Strategy) : 6333 ≤ (burn s 229).card := by
  have := surplus6333 s
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Aligned.lean**

~~~~lean file=heights/Aligned.lean
import Spin
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Deadlines Front Checker Load
variable {s : Strategy} {m n L K : ℕ} {A : Finset V}

theorem small_boundary (stop : Contained (play s m)) (bound : (rim (burn s m)).card ≤ K) :
    ∃ B, Eligible B K ∧ Normal B 18 ∧ Positioned B := by
  obtain ⟨A,e,nf⟩ := normal_form (K:=K) ⟨_,eligible_of stop bound⟩ 18
  obtain ⟨B,o,c,_,h,p⟩ := align e.1 (e.2 1).1 nf
  exact ⟨B,⟨o,fun t => by rw [c t];exact e.2 t⟩,h,p⟩

theorem fixed_date (s : Strategy) (n : ℕ) (late : 18 ≤ n) :
    ∃ (B : Finset V) (p : Strategy), origin ∈ B ∧ Fits B n ∧ Normal B 18 ∧ Positioned B ∧
      (∀ j ≤ n, burn p j = ball B j) ∧
      (burn p n).card + freed s 18 ≤ (burn s n).card + freed p 18 := by
  have source : Fits (burn s n) n := fun _ h => necessary s h
  obtain ⟨A,o,fits,nf,sum⟩ := economical (A:=burn s n) (origin_burn s n) source 18
  obtain ⟨B,z,counts,e,norm,pos⟩ := align o (fits 1 (by omega)) nf
  have fits' : Fits B n := fun t le => (counts t).le.trans (fits t le)
  obtain ⟨p,plays⟩ := realize z fits'
  refine ⟨B,p,z,fits',norm,pos,plays,?_⟩
  have x := balance p (L:=18) z (fun t l => plays t (l.trans late))
  have y := balance s (L:=18) (origin_burn s n)
    (fun _ l => (inside_game s (l.trans late)).symm)
  have small := card_le_card (inner z n)
  have w : weight B 18 = weight A 18 := sum_congr rfl (fun j _ => counts j)
  rw [plays _ le_rfl]
  omega

theorem large_date (s : Strategy) (n : ℕ) (late : 38 ≤ n) :
    ∃ (B : Finset V) (p : Strategy), origin ∈ B ∧ Fits B n ∧ Normal B 38 ∧ Positioned B ∧
      (∀ j ≤ n, burn p j = ball B j) ∧
      (burn p n).card + freed s 38 ≤ (burn s n).card + freed p 38 := by
  have source : Fits (burn s n) n := fun _ h => necessary s h
  obtain ⟨A,o,fits,nf,sum⟩ := economical (A:=burn s n) (origin_burn s n) source 38
  obtain ⟨B,z,counts,e,norm,pos⟩ := align o (fits 1 (by omega)) nf
  have fits' : Fits B n := fun t le => (counts t).le.trans (fits t le)
  obtain ⟨p,plays⟩ := realize z fits'
  refine ⟨B,p,z,fits',norm,pos,plays,?_⟩
  have x := balance p (L:=38) z (fun t l => plays t (l.trans late))
  have y := balance s (L:=38) (origin_burn s n)
    (fun _ l => (inside_game s (l.trans late)).symm)
  have small := card_le_card (inner z n)
  have w : weight B 38 = weight A 38 := sum_congr rfl (fun j _ => counts j)
  rw [plays _ le_rfl]
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Driven.lean**

~~~~lean file=heights/Driven.lean
import LastWall
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Front Checker Load
variable {s : Strategy} {t u n j v q d m : ℕ} {a b c : D}

def strong (s : Strategy) (u : ℕ) :=
  ∀ i ≤ u, 4 ≤ i → min 18 ((i:ℤ)+1) ≤ surplusH s i

theorem choose (initial : Reached s 0) :
    (∃ u, 47 ≤ u ∧ u ≤ 65 ∧ Ready s 42 u ∧ strong s u) ∨
    (∃ u, 43 ≤ u ∧ u ≤ 49 ∧ Ready s 43 u ∧ strong s 35) := by
  classical
  by_cases ex : ∃ t < 65, splitAt s t
  · let t := Nat.find ex
    have p : t < 65 ∧ splitAt s t := Nat.find_spec ex
    have prior : ∀ i < t, ¬splitAt s i := fun i h a => Nat.find_min ex h ⟨h.trans p.1,a⟩
    obtain ⟨a,b,c,pat⟩ := orient p.2
    have late := (first initial pat prior).2.1
    have h := (q17 initial prior (by omega)).1
    unfold surplusH at h
    by_cases hot : t < 47 ∧ 36 ≤ surplusH s t
    · right
      obtain ⟨r,_,le,ok,_⟩ := gather (q:=43) p.2 prior
        (by omega : t ≤ 49) (by unfold surplusH at hot;omega) (projected_high initial pat prior hot.2)
      obtain ⟨u,_,a43,hi,z⟩ := widen (by decide) (by decide : 43 ≤ 49) ok le
      exact ⟨u,a43,hi,z,fun i e j4 => fast_growth initial
        (fun j x => prior j (by omega)) (by omega)⟩
    left
    unfold surplusH at hot
    let B := max 42 (max t (3*(t:ℤ)+83-high s t).toNat)
    have lo : t ≤ B := by unfold B;omega
    have span' : 3*(t:ℤ)+2*(42:ℤ)-1 ≤ high s t + B := by unfold B;omega
    have bound : B ≤ 65 := by unfold B;omega
    obtain ⟨r,tr,sr,rdy,delay⟩ := gather (q:=42) p.2 prior lo span' (projected initial pat prior)
    obtain ⟨u,ru,a42,le,k⟩ := widen (by decide) (by unfold B;omega : 42 ≤ B) rdy sr
    refine ⟨u,by omega,le.trans bound,k,?_⟩
    intro j ju j4
    rcases le_or_gt j t with early|after
    · exact fast_growth initial (fun i e => prior i (e.trans_le early)) (by omega)
    have v := k.2.1
    unfold surplusH
    by_cases small : u ≤ 42
    · have x := high_cap s ju
      omega
    rcases lt_or_eq_of_le ju with before|same
    · have funds (i : D) : ((j-t:ℕ):ℤ) ≤ extra s t i + 1 := by
        have z := projected initial pat prior i
        unfold B at le
        omega
      have gain := reserve_gain s t (j-t) funds
      rw [Nat.add_sub_of_le after.le] at gain
      omega
    subst j
    omega
  have clean : ∀ i < 65, ¬splitAt s i := fun i h a => ex ⟨i,h,a⟩
  have st : strong s 65 := fun j le hj =>
    fast_growth initial (fun i x => clean i (x.trans_le le)) (by omega)
  left
  refine ⟨65,by decide,le_rfl,⟨?_,?_,?_⟩,st⟩
  · intro i e h
    have := st i e h
    unfold surplusH at this
    omega
  · have := st 65 le_rfl (by decide)
    unfold surplusH at this
    omega
  intro i
  have z := reserve_five s i (by decide : 4 ≤ 65) clean
  omega

def pace (j : ℕ) : ℕ := if j < 4 then baseline j else min (j+1) ((j+20)/2)
def earlySize (n : ℕ) : ℕ := 1 + ∑ j ∈ range n, pace j

theorem early_size (g : strong s u) (le : n ≤ u) :
    earlySize n + freed s n ≤ (burn s n).card := by
  induction n with
  | zero =>
    simp only [earlySize,freed,range_zero,sum_empty,add_zero]
    exact card_pos.mpr ⟨_,origin_burn s 0⟩
  | succ i ih =>
    have h := ih (by omega)
    have f : (pace i:ℤ) ≤ need s i := by
      unfold pace
      split
      next h => exact start_quota s i (by omega) (by intro late;omega)
      next h =>
        have x := g i (by omega) (by omega)
        have y := total_bound s i
        unfold surplusH at x
        unfold need
        omega
    have z := Load.step s i
    unfold earlySize freed at *
    rw [sum_range_succ,sum_range_succ (f:=fun j => j+1-(seen s j).card)]
    omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Early.lean**

~~~~lean file=heights/Early.lean
import Aligned
import RiseChecked
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Deadlines Front Checker
variable {A : Finset V} {s : Strategy} {t r j tag modCount bucket fuel : ℕ} {h : Rise}
  {board activeSet guards banned left : ℕ}

def Level (s : Strategy) (j B : ℕ) :=
  (B:ℤ) ≤ surplusH s j ∧ ∀ d, (B:ℤ) ≤ bonus_width s j d

def Reached (s : Strategy) (j : ℕ) :=
  ∃ r, j ≤ r ∧ r ≤ 17 ∧ Level s r 18 ∧ ∀ i, j ≤ i → 4 ≤ i → i < r → Level s i (i+1)

theorem level {B : ℕ} (pos : 0 < B) (mh : Matches h s j) (size : B ≤ floorValue j h) :
    Level s j B := by
  change B ≤ total h + min (width h) j - 4*j at size
  have z := total_read mh
  unfold Level surplusH bonus_width
  refine ⟨by omega,?_⟩
  intro d
  have w := width_read mh d
  omega

theorem done (lim : j ≤ 17) (mh : Matches h s j) (size : 18 ≤ floorValue j h) :
    Reached s j :=
  ⟨j,le_rfl,lim,level (by decide) mh size,by intro i l _ z; omega⟩

theorem earlier (q : Reached s (j+1)) (mh : Matches h s j)
    (case' : j < 4 ∨ j < floorValue j h) : Reached s j := by
  obtain ⟨r,l,u,v,w⟩ := q
  refine ⟨r,by omega,u,v,?_⟩
  intro i le hi lt
  rcases lt_or_eq_of_le le with x|x
  · exact w i x hi lt
  subst i
  exact level (by omega) mh (by omega)

set_option maxHeartbeats 1400000 in
theorem scan (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18) (orient : Positioned A)
    (plays : ∀ k ≤ 17, burn s k = ball A k)
    (pass5 : ∀ x, Codes (ball A 5) x → x%43 = tag)
    (pass7 : ∀ x, Codes (ball A 7) x → x%modCount = bucket)
    (date : j+fuel = 17)
    (hb : Codes (ball A j) board) (hf : Codes (wave A j) activeSet)
    (hg : Codes (due A j) guards) (hw : Codes ((due A j).biUnion nbrs) banned)
    (sl : left + (due A j).card = j) (mh : Matches h s j)
    (yes : checkRise tag modCount bucket fuel j board activeSet guards banned left h = true) :
    Reached s j := by
  induction fuel generalizing j board activeSet guards banned left h with
  | zero =>
    rw [checkRise] at yes
    exact done (by omega) mh (of_decide_eq_true yes)
  | succ k ih =>
    have lim : j ≤ 16 := by omega
    let f := fun x avail =>
      let fresh := minus (newSites j activeSet board guards) x
      checkRise tag modCount bucket k (j+1) (board ||| fresh) fresh (guards ||| x)
        (banned ||| around (j+1) x) avail (climb j fresh h)
    rw [checkRise] at yes
    rcases Bool.or_eq_true_iff.mp yes with hit|carry
    · rcases Bool.or_eq_true_iff.mp hit with w|w
      · rcases Bool.or_eq_true_iff.mp w with late|late
        · rcases Bool.or_eq_true_iff.mp late with turn1|turn5
          · obtain ⟨eq,wrong⟩ := Bool.and_eq_true_iff.mp turn1
            have e := beq_iff_eq.mp eq
            subst j
            rw [bits orient hb] at wrong
            contradiction
          obtain ⟨eq,wrong⟩ := Bool.and_eq_true_iff.mp turn5
          have e := beq_iff_eq.mp eq
          subst j
          rw [pass5 board hb] at wrong
          simp at wrong
        obtain ⟨eq,wrong⟩ := Bool.and_eq_true_iff.mp late
        have e := beq_iff_eq.mp eq
        subst j
        rw [pass7 board hb] at wrong
        simp at wrong
      exact done (by omega) mh (of_decide_eq_true w)
    obtain ⟨bound,go⟩ := Bool.and_eq_true_iff.mp carry
    obtain ⟨x,avail,cx,cost,run⟩ := one_round ok nf lim hb hf hg hw sl (f:=f) go
    obtain ⟨b',q',g',w'⟩ := update ok.1 lim x hb hf hg hw cx
    have up := climb_ok ok.1 (plays j (by omega)).symm (plays (j+1) (by omega)).symm lim q' mh
    have next := ih (by omega) b' q' g' w' cost up run
    exact earlier next mh (by simpa only [Bool.or_eq_true,decide_eq_true_eq] using bound)

theorem low (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18) (orient : Positioned A)
    (plays : ∀ k ≤ 17, burn s k = ball A k) : Reached s 0 := by
  obtain ⟨tag,b,pass5⟩ := choose_tag (ball A 5) (by decide : 0 < 43)
  obtain ⟨m,pm,goal⟩ := cleared ⟨tag,b⟩
  obtain ⟨bucket,k,pass7⟩ := choose_tag (ball A 7) pm
  have hb : Codes (ball A 0) (1 <<< 2112) := origin_bits
  have hf : Codes (wave A 0) (1 <<< 2112) := origin_bits
  have hg : Codes (due A 0) 0 := empty_bits
  have hw : Codes ((due A 0).biUnion nbrs) 0 := by simpa [due] using empty_bits
  exact scan ok nf orient plays pass5 pass7 (by decide : 0+17=17)
    hb hf hg hw (by simp [due] : 0 + (due A 0).card = 0) (start_matches _) (goal ⟨bucket,k⟩)

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**External500.lean**

~~~~lean file=heights/External500.lean
import Longer
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Front Deadlines Checker Load
variable {s : Strategy} {A : Finset V}

set_option maxRecDepth 5000 in
set_option maxHeartbeats 3200000 in
theorem external500 (test : Absent 500 37) (initial : Reached s 0)
    (o : origin ∈ A) (fits : Fits A 37) (nf : Normal A 38)
    (playA : ∀ r ≤ 37, burn s r = ball A r) :
    28131 + freed s 38 ≤ (burn s 500).card := by
  classical
  by_cases ex : ∃ t < 163, splitAt s t
  · let t := Nat.find ex
    have p : t < 163 ∧ splitAt s t := Nat.find_spec ex
    have prior : ∀ i < t, ¬splitAt s i := fun i h a => Nat.find_min ex h ⟨h.trans p.1,a⟩
    obtain ⟨ht,x⟩ := pricing test o fits nf playA p.2 prior
    rcases le_or_gt t 99 with a99|a99
    · exact longer (q:=91) (v:=91) (d:=24) (n:=480) test initial p.2 prior ht
        (fun i => by have := x i;omega) (by decide) (by omega) (by omega) (by omega)
        (by decide) (by omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 109 with a109|a109
    · exact longer (q:=90) (v:=100) (d:=20) (n:=484) test initial p.2 prior ht
        (fun i => by have := x i;omega) (by decide) (by omega) (by omega) (by omega)
        (by decide) (by omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 119 with a119|a119
    · exact longer (q:=89) (v:=110) (d:=16) (n:=488) test initial p.2 prior ht
        (fun i => by have := x i;omega) (by decide) (by omega) (by omega) (by omega)
        (by decide) (by omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 129 with a129|a129
    · exact longer (q:=88) (v:=120) (d:=12) (n:=492) test initial p.2 prior ht
        (fun i => by have := x i;omega) (by decide) (by omega) (by omega) (by omega)
        (by decide) (by omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 139 with a139|a139
    · exact longer (q:=87) (v:=130) (d:=8) (n:=496) test initial p.2 prior ht
        (fun i => by have := x i;omega) (by decide) (by omega) (by omega) (by omega)
        (by decide) (by omega) (by decide) (by decide) (by decide)
    rcases le_or_gt t 149 with a149|a149
    · exact longer (q:=86) (v:=140) (d:=4) (n:=500) test initial p.2 prior ht
        (fun i => by have := x i;omega) (by decide) (by omega) (by omega) (by omega)
        (by decide) (by omega) (by decide) (by decide) (by decide)
    have h := (q17 initial prior (by omega)).1
    unfold surplusH at h
    exact longer (q:=84) (v:=150) (d:=0) (n:=500) test initial p.2 prior ht
      (fun i => by have := high168 test o fits nf playA p.2 prior i;omega)
      (by decide) (by omega) (by omega) (by omega) (by decide)
      (by omega) (by decide) (by decide) (by decide)
  have clean : ∀ i < 163, ¬splitAt s i := fun i h a => ex ⟨i,h,a⟩
  have r := clean_bound s (by decide : 4 ≤ 163) clean (by decide : 2*84 ≤ 163+6)
  have g : strong s 150 := fun j l h =>
    fast_growth initial (fun i e => clean i (by omega)) (by omega)
  exact beyond (d:=0) (v:=150) (n:=500) test r g (by decide) (by decide)
    (by decide) (by decide) (by decide) (by decide) (by decide)

theorem surplus28131 (s : Strategy) (test : Absent 500 37) :
    28131 + freed s 38 ≤ (burn s 500).card := by
  obtain ⟨A,p,o,fits,nf,pos,plays,cost⟩ := large_date s 500 (by decide)
  have initial : Reached p 0 := low ⟨o,fun t e => fits t (by omega)⟩
    (fun d h => nf d (by omega)) pos (fun _ h => plays _ (by omega))
  have z := external500 test initial o (fun t le => fits t (by omega)) nf
    (fun _ h => plays _ (by omega))
  omega

theorem sites28131 (s : Strategy) (test : Absent 500 37) : 28131 ≤ (burn s 500).card := by
  have := surplus28131 s test
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**LastWall.lean**

~~~~lean file=heights/LastWall.lean
import Projection
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Front Deadlines Checker
variable {s : Strategy} {t u m : ℕ} {a b c : D}

theorem wall_cost (stop : Contained (play s m)) (initial : Reached s 0)
    (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i) :
    230 ≤ (rim (burn s m)).card := by
  obtain ⟨d,_,low⟩ := exists_min_image univ (span s t) univ_nonempty
  obtain ⟨i,_,minE⟩ := exists_min_image univ (extra s t) univ_nonempty
  obtain ⟨big,late,_⟩ := first initial p prior
  have h := (idle_bounds s t a).1
  have e := prior_surplus s t (by omega) prior i
  unfold span at e
  let n := (extra s t i + 1).toNat
  have en : (n:ℤ) = extra s t i + 1 := by unfold n extra; omega
  have fund (j : D) : (n:ℤ) ≤ extra s t j + 1 := by
    have := minE j (mem_univ _)
    omega
  have f := transverse_floor stop (by omega : 0 < t) prior fund d (fun j => low j (mem_univ j))
  obtain ⟨height,width⟩ := q17 initial (t:=17) (fun i l => prior i (by omega)) le_rfl
  have W := width b
  have Y := width d
  have z := projected initial p prior i
  have y := (coupled p prior (by omega : 17 ≤ lastIdle s t a) i d 17
    (by omega) (by omega)).2
  have high' := (q17 initial (t:=lastIdle s t a) (fun i e => prior i (e.trans_le h))
    (by omega)).1
  have push := final_run_bound p prior
  have tall := (first initial p prior).2.2
  have sc := scales initial p prior
  have disj := axis_cost sc p i
  have width' : 121 ≤ price s t a + span s t d := by
    obtain ⟨v,w,eq⟩ := side_cases p d
    rw [eq]
    rcases w with rfl|rfl|rfl
    · unfold surplusH at high'
      unfold price extra span
      omega
    · exact sc.2.2.2.1
    exact sc.2.2.2.2.1
  unfold price at width' disj
  unfold surplusH at y
  omega

theorem guards230 (stop : Contained (play s m)) : 230 ≤ (rim (burn s m)).card := by
  obtain ⟨A,ok,nf,pos⟩ := small_boundary stop (le_refl _)
  obtain ⟨q,n,h,g,run,_⟩ := realize_normal ok 17
  obtain ⟨t,sp,prior⟩ := first_split_exists h
  obtain ⟨a,b,c,p⟩ := orient sp
  have reached := low ⟨ok.1,fun j _ => (ok.2 j).1⟩ nf pos run
  exact (wall_cost h reached p prior).trans g

theorem date230 (stop : Contained (play s m)) : 230 ≤ m :=
  (guards230 stop).trans ((card_le_card (rim_walls stop)).trans (walls_card s m))

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Levels18.lean**

~~~~lean file=heights/Levels18.lean
import Early
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Front Checker
variable {s : Strategy} {u t j : ℕ} {a b c : D}

theorem sustain (initial : Reached s 0) (pre : ∀ i < t, ¬splitAt s i) (late : 4 ≤ t) :
    Level s t (min 18 (t+1)) := by
  obtain ⟨r,_,_,goal,before⟩ := initial
  rcases le_or_gt r t with rt|rt
  · have x := surplus_before pre rt
    have y := goal.1
    refine ⟨by omega,?_⟩
    intro d
    have a' := reserve_span s d rt pre
    have b' := goal.2 d
    unfold bonus_width at *
    omega
  have h := before t (Nat.zero_le _) late rt
  have x := h.1
  exact ⟨by omega,fun d => by have := h.2 d;omega⟩

theorem q17 (initial : Reached s 0) (pre : ∀ i < t, ¬splitAt s i) (late : 17 ≤ t) :
    18 ≤ surplusH s t ∧ ∀ d, 18 ≤ bonus_width s t d := by
  have h := sustain initial pre (by omega)
  rw [show min 18 (t+1)=18 by omega] at h
  exact h

theorem fast_growth (initial : Reached s 0) (pre : ∀ i < t, ¬splitAt s i) (pos : 2 ≤ t) :
    min 18 ((t:ℤ)+1) ≤ surplusH s t := by
  by_cases large : 4 ≤ t
  · have x := (sustain initial pre large).1
    omega
  unfold surplusH
  rcases (show t=2 ∨ t=3 by omega) with rfl|rfl
  · have := second_high s
    omega
  have := third_high s
  omega

/-- The reserve on the axis of the final restart cannot reach its date. -/
theorem restart (p : pattern s t a b c) (prior : ∀ i < t, ¬splitAt s i) :
    bonus_width s (lastIdle s t a) a < (lastIdle s t a:ℤ) := by
  obtain ⟨n,v⟩ := run_order p prior
  have rt := (idle_bounds s t a).1
  have x := uninterrupted (le_refl (lastIdle s t a)) rt
  have y := uninterrupted (n.trans v).le rt
  have z := uninterrupted v.le rt
  have e := height_mono s (opp b) rt
  have d := height_mono s c rt
  have l : baseH s t a = H s (lastIdle s t a) a := rfl
  have A := (four_fees p).1
  have B := (four_fees p).2.1
  have ad : 0 ≤ baseH s t (opp a) := h_lo _ _ _
  have bb : 0 ≤ baseH s t b := h_lo _ _ _
  have c' := height_rate s (lastIdle s t a) (opp c)
  have hi := side_high s (lastIdle s t a) p.1
  unfold bonus_width span
  omega

theorem first (initial : Reached s 0) (p : pattern s t a b c)
    (prior : ∀ i < t, ¬splitAt s i) :
    19 ≤ lastIdle s t a ∧ 38 ≤ t ∧ lastIdle s t a + 8 ≤ t := by
  have u := (idle_bounds s t a).1
  have pre : ∀ i < lastIdle s t a, ¬splitAt s i := fun i e => prior i (e.trans_le u)
  have late : 19 ≤ lastIdle s t a := by
    have v := restart p prior
    have h := (sustain initial pre (final_start p prior)).2 a
    omega
  have h := (q17 initial pre (by omega)).1
  have g := (split_horizon p prior rfl).1
  have w := (q17 initial (t:=17) (fun i l => prior i (by omega)) le_rfl)
  have x := final_run_window p prior (by omega : 17 ≤ lastIdle s t a)
  have rb := w.2 b
  have rh := w.1
  unfold bonus_width at rb
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Longer.lean**

~~~~lean file=heights/Longer.lean
import Accrue
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Front Deadlines Checker Load
variable {s : Strategy} {t u n j v q d m : ℕ}

theorem enough_early (initial : Reached s 0) (prior : ∀ i < t, ¬splitAt s i)
    (height : 165 ≤ high s t - 2*(t:ℤ)) (bound : n ≤ t ∨ n ≤ 67) : strong s n := by
  intro j le hi
  rcases le_or_gt j t with jt|tj
  · exact fast_growth initial (fun i e => prior i (e.trans_le jt)) (by omega)
  have run : ∀ k, t ≤ k → k ≤ j → 2*(k:ℤ)+165 ≤ high s k := by
    intro k tk
    induction k,tk using Nat.le_induction with
    | base => intro;omega
    | succ k tk ih =>
      intro next
      have h := ih (by omega)
      have safe : balanced s k := by
        intro i
        have a := height_rate s k i
        have b := height_rate s k (opp i)
        unfold span
        omega
      have x := weak_many safe
      have y := high_step s k
      omega
  have z := run j tj.le le_rfl
  unfold surplusH
  omega

theorem beyond (test : Absent 500 37) (r : Ready s q u) (g : strong s (v-d))
    (pos : 0 < q) (lo : v ≤ u) (prop : 2*d < q) (enough : 38 ≤ v-d)
    (endBy : u+4*q+1 ≤ n) (before : n ≤ 500)
    (number : 28131+n ≤ earlySize (v-d) + d*(q-1-d) + 3*q^2 + 2*q + 500) :
    28131 + freed s 38 ≤ (burn s 500).card := by
  have init := early_size g (le_refl _)
  have granted := freed_mono s enough
  have left := card_le_card (burn_mono s (show v-d ≤ u-d by omega))
  have pre := prior_area r.2.1 (by omega : d ≤ u) prop
  have mid := quadratic pos r.2.1 r.2.2
  have last := card_le_card (burn_mono s endBy)
  have late : ¬ Contained (play s 500) := by
    intro h
    have big := (guards501 test h).trans ((card_le_card (rim_walls h)).trans (walls_card s 500))
    omega
  have z := slopes late before
  omega

theorem longer (test : Absent 500 37) (initial : Reached s 0)
    (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i)
    (height : 165 ≤ high s t - 2*(t:ℤ)) (big : ∀ i, 2*(q:ℤ)-2 ≤ high s t - 2*(t:ℤ) + extra s t i + 1)
    (size : 5 ≤ q) (start : v ≤ max t q) (endBy : max t q + 4*q + 1 ≤ n)
    (soon : 3*(t:ℤ)+6*(q:ℤ) ≤ high s t + n) (before : n ≤ 500)
    (bound : v-d ≤ t ∨ v-d ≤ 67) (prop : 2*d < q) (enough : 38 ≤ v-d)
    (number : 28131+n ≤ earlySize (v-d) + d*(q-1-d) + 3*q^2 + 2*q + 500) :
    28131 + freed s 38 ≤ (burn s 500).card := by
  obtain ⟨u,e,f,r,_⟩ := gather sp prior (by omega : t ≤ n-(4*q+1)) (by omega) big
  obtain ⟨j,uj,qj,end',ok⟩ := widen size (by omega : q ≤ n-(4*q+1)) r f
  exact beyond test ok (enough_early initial prior height bound) (by omega)
    (by omega : v ≤ j) prop enough (by omega) before number

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Projection.lean**

~~~~lean file=heights/Projection.lean
import Levels18
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Front Checker
variable {s : Strategy} {t : ℕ} {a b c : D}


noncomputable def price (s : Strategy) (t : ℕ) (i : D) :=
    high s t - 2*(t:ℤ) + extra s t i + 1

def Scales (s : Strategy) (t : ℕ) (a b c : D) :=
  82 ≤ price s t a ∧ 86 ≤ price s t b ∧ 86 ≤ price s t c ∧
  121 ≤ price s t a + span s t b ∧ 121 ≤ price s t a + span s t c ∧
  surplusH s t + 131 ≤ 2*price s t a

set_option maxHeartbeats 5000000 in
theorem early_axis (initial : Reached s 0) (p : pattern s t a b c)
    (prior : ∀ i < t, ¬splitAt s i) (near : lastIdle s t (opp a) ≤ 17) :
    Scales s t a b c := by
  have ut := (idle_bounds s t a).1
  have ru2 : 17 ≤ lastIdle s t a := (by decide : 17 ≤ 19).trans (first initial p prior).1
  have cu : ∀ i < lastIdle s t a, ¬splitAt s i := fun i e => prior i (e.trans_le ut)
  have nt := (idle_bounds s t (opp a)).1
  have cn : ∀ i < lastIdle s t (opp a), ¬splitAt s i := fun i e => prior i (e.trans_le nt)
  have cr : ∀ i < 17, ¬splitAt s i := fun i e => cu i (e.trans_le ru2)
  have short : (lastIdle s t (opp a):ℤ)+1 ≤ surplusH s (lastIdle s t (opp a)) := by
    have loss := idle_loss p.2.2.2.1 (middle_positive p)
    have h : 0 ≤ baseH s t (opp a) := h_lo _ _ _
    have x := fast_growth initial cn (by omega)
    omega
  have z_time : (38:ℤ) ≤ t := by exact_mod_cast (first initial p prior).2.1
  have z_r_rate0 := height_rate s 17 a
  have z_r__total := (q17 initial cr le_rfl).1
  have z_u_total := (q17 initial cu ru2).1
  have z_t_rate2 := height_rate s t (opp c)
  have z_ru_mono5 := height_mono s c ru2
  have z_ru_four0 := other_axes s a ru2 cu
  have z_ut_rate2 := rate_from s (opp c) ut
  have z_ut_mono5 := height_mono s c ut
  have z_ut_four0 := other_axes s a ut prior
  have z_run1 := uninterrupted ((run_order p prior).1.trans (run_order p prior).2).le ut
  have z_run3 := uninterrupted (run_order p prior).2.le ut
  have z_E := (height_bills p).2
  have z_offset := offset_cap a t
  have z_through := through_b p prior
  have z_bb := (sign_pattern p.1).1
  have z_bc := (sign_pattern p.1).2.1
  have z_idle_D := idle_run s t (opp a)
  have z_runN := uninterrupted (run_order p prior).1.le nt
  have z_n_angle4 := corner s (lastIdle s t (opp a)) p.1
  have z_earlyN := short
  have z_nr_rate3 := rate_from s (opp a) near
  have z_nr_mono5 := height_mono s c near
  have z_n_rate0 := height_rate s (lastIdle s t (opp a)) a
  have z_n_rate2 := height_rate s (lastIdle s t (opp a)) (opp c)
  have z_middle := middle_budget p
  have z_uSum := side_high s (lastIdle s t a) p.1
  have z_tSum := side_high s t p.1
  have z_rSum := side_high s 17 p.1
  have z_nSum := side_high s (lastIdle s t (opp a)) p.1
  have z_N := h_lo s (lastIdle s t (opp a)) c
  have z_base : 0 ≤ baseH s t b := h_lo _ _ _
  have pos : 0 ≤ bonus a := by unfold bonus; split <;> decide
  have bn : 0 ≤ bonus b := by unfold bonus; split <;> decide
  simp only [Scales,price,surplusH,extra,span,baseH] at z_base z_time z_r_rate0 z_r__total z_u_total z_t_rate2 z_ru_mono5 z_ru_four0 z_ut_rate2 z_ut_mono5 z_ut_four0 z_run1 z_run3 z_E z_offset z_through z_bb z_bc z_idle_D z_runN z_n_angle4 z_earlyN z_nr_rate3 z_nr_mono5 z_n_rate0 z_n_rate2 z_middle z_uSum z_tSum z_rSum z_nSum ⊢
  norm_num at z_r_rate0 z_r__total z_ru_four0 z_nr_rate3
  refine ⟨?_,?_,?_,?_,?_,?_⟩
  all_goals linarith only [z_N, z_base, z_time, z_r_rate0, z_r__total, z_u_total, z_t_rate2, z_ru_mono5, z_ru_four0, z_ut_rate2, z_ut_mono5, z_ut_four0, z_run1, z_run3, z_E, z_offset, z_through, z_bb, z_bc, z_idle_D, z_runN, z_n_angle4, z_earlyN, z_nr_rate3, z_nr_mono5, z_n_rate0, z_n_rate2, z_middle, z_uSum, z_tSum, z_rSum, z_nSum, pos, bn]

set_option maxHeartbeats 5000000 in
theorem late_axis (initial : Reached s 0) (p : pattern s t a b c)
    (prior : ∀ i < t, ¬splitAt s i) (far : 17 ≤ lastIdle s t (opp a)) :
    Scales s t a b c := by
  have ut := (idle_bounds s t a).1
  have ru2 : 17 ≤ lastIdle s t a := (by decide : 17 ≤ 19).trans (first initial p prior).1
  have cu : ∀ i < lastIdle s t a, ¬splitAt s i := fun i e => prior i (e.trans_le ut)
  have nt := (idle_bounds s t (opp a)).1
  have cn : ∀ i < lastIdle s t (opp a), ¬splitAt s i := fun i e => prior i (e.trans_le nt)
  have z_time : (38:ℤ) ≤ t := by exact_mod_cast (first initial p prior).2.1
  have z_u_total := (q17 initial cu ru2).1
  have z_u_eight2 := (q17 initial cu ru2).2 c
  have z_ut_rate2 := rate_from s (opp c) ut
  have z_ut_mono5 := height_mono s c ut
  have z_ut_four0 := other_axes s a ut prior
  have z_run1 := uninterrupted ((run_order p prior).1.trans (run_order p prior).2).le ut
  have z_run3 := uninterrupted (run_order p prior).2.le ut
  have z_C := (four_fees p).2.2.1
  have z_E := (height_bills p).2
  have z_offset := offset_cap a t
  have z_bb := (sign_pattern p.1).1
  have z_bc := (sign_pattern p.1).2.1
  have z_runN := uninterrupted (run_order p prior).1.le nt
  have z_n_angle4 := corner s (lastIdle s t (opp a)) p.1
  have z_lateN := (q17 initial cn far).1
  have z_nu_mono5 := height_mono s c (run_order p prior).2.le
  have z_nu_eight1 := reserve_span s b (run_order p prior).2.le cu
  have z_n_rate0 := height_rate s (lastIdle s t (opp a)) a
  have z_n_rate2 := height_rate s (lastIdle s t (opp a)) (opp c)
  have z_middle := middle_budget p
  have z_idle_D := idle_run s t (opp a)
  have z_uSum := side_high s (lastIdle s t a) p.1
  have z_tSum := side_high s t p.1
  have z_nSum := side_high s (lastIdle s t (opp a)) p.1
  have z_N := h_lo s (lastIdle s t (opp a)) c
  have z_base : 0 ≤ baseH s t b := h_lo _ _ _
  have pos : 0 ≤ bonus a := by unfold bonus; split <;> decide
  have bn : 0 ≤ bonus b := by unfold bonus; split <;> decide
  have z_horizon := (split_horizon p prior rfl).2
  have z_run0 := idle_run s t a
  have z_through := through_b p prior
  have z_u_eight1 := (q17 initial cu ru2).2 b
  have z_ut_mono4 := height_mono s (opp b) ut
  simp only [Scales,price,surplusH,extra,span,bonus_width,baseH] at z_base z_time z_u_total z_u_eight2 z_ut_rate2 z_ut_mono5 z_ut_four0 z_run1 z_run3 z_C z_E z_offset z_bb z_bc z_runN z_n_angle4 z_lateN z_nu_mono5 z_nu_eight1 z_n_rate0 z_n_rate2 z_middle z_idle_D z_uSum z_tSum z_nSum z_horizon z_run0 z_through z_u_eight1 z_ut_mono4 ⊢
  refine ⟨?_,?_,?_,?_,?_,?_⟩
  all_goals linarith only [z_N, z_base, z_time, z_u_total, z_u_eight2, z_ut_rate2, z_ut_mono5, z_ut_four0, z_run1, z_run3, z_C, z_E, z_offset, z_bb, z_bc, z_runN, z_n_angle4, z_lateN, z_nu_mono5, z_nu_eight1, z_n_rate0, z_n_rate2, z_middle, z_idle_D, z_uSum, z_tSum, z_nSum, pos, bn, z_horizon, z_run0, z_through, z_u_eight1, z_ut_mono4]


theorem scales (initial : Reached s 0) (p : pattern s t a b c)
    (prior : ∀ i < t, ¬splitAt s i) : Scales s t a b c := by
  rcases le_total (lastIdle s t (opp a)) 17 with near|far
  · exact early_axis initial p prior near
  exact late_axis initial p prior far

theorem axis_cost (v : Scales s t a b c) (p : pattern s t a b c) (i : D) :
    price s t i = price s t a ∨ 86 ≤ price s t i := by
  obtain ⟨d,e,f⟩ := side_cases p i
  have same : price s t i = price s t d := by unfold span at f;unfold price extra;omega
  rw [same]
  rcases e with rfl|rfl|rfl
  · exact .inl rfl
  · exact .inr v.2.1
  exact .inr v.2.2.1

theorem projected (initial : Reached s 0) (p : pattern s t a b c)
    (prior : ∀ i < t, ¬splitAt s i) (i : D) :
    82 ≤ high s t - 2*(t:ℤ) + extra s t i + 1 := by
  have v := scales initial p prior
  change 82 ≤ price s t i
  have side := v.1
  have := axis_cost v p i
  omega

theorem projected_high (initial : Reached s 0) (p : pattern s t a b c)
    (prior : ∀ i < t, ¬splitAt s i) (fast : 36 ≤ surplusH s t) (i : D) :
    84 ≤ high s t - 2*(t:ℤ) + extra s t i + 1 := by
  have v := scales initial p prior
  change 84 ≤ price s t i
  have side := v.2.2.2.2.2
  have := axis_cost v p i
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Rise00_00.lean**

~~~~lean file=heights/Rise00_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt00_00 : riseTest 0 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise01_00.lean**

~~~~lean file=heights/Rise01_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt01_00 : riseTest 1 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise02_00.lean**

~~~~lean file=heights/Rise02_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt02_00 : riseTest 2 3 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise02_01.lean**

~~~~lean file=heights/Rise02_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt02_01 : riseTest 2 3 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise02_02.lean**

~~~~lean file=heights/Rise02_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt02_02 : riseTest 2 3 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise03_00.lean**

~~~~lean file=heights/Rise03_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt03_00 : riseTest 3 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise04_00.lean**

~~~~lean file=heights/Rise04_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt04_00 : riseTest 4 3 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise04_01.lean**

~~~~lean file=heights/Rise04_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt04_01 : riseTest 4 3 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise04_02.lean**

~~~~lean file=heights/Rise04_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt04_02 : riseTest 4 3 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_00.lean**

~~~~lean file=heights/Rise05_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_00 : riseTest 5 27 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_01.lean**

~~~~lean file=heights/Rise05_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_01 : riseTest 5 27 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_02.lean**

~~~~lean file=heights/Rise05_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_02 : riseTest 5 27 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_03.lean**

~~~~lean file=heights/Rise05_03.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_03 : riseTest 5 27 3 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_04.lean**

~~~~lean file=heights/Rise05_04.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_04 : riseTest 5 27 4 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_05.lean**

~~~~lean file=heights/Rise05_05.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_05 : riseTest 5 27 5 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_06.lean**

~~~~lean file=heights/Rise05_06.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_06 : riseTest 5 27 6 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_07.lean**

~~~~lean file=heights/Rise05_07.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_07 : riseTest 5 27 7 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_08.lean**

~~~~lean file=heights/Rise05_08.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_08 : riseTest 5 27 8 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_09.lean**

~~~~lean file=heights/Rise05_09.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_09 : riseTest 5 27 9 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_10.lean**

~~~~lean file=heights/Rise05_10.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_10 : riseTest 5 27 10 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_11.lean**

~~~~lean file=heights/Rise05_11.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_11 : riseTest 5 27 11 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_12.lean**

~~~~lean file=heights/Rise05_12.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_12 : riseTest 5 27 12 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_13.lean**

~~~~lean file=heights/Rise05_13.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_13 : riseTest 5 27 13 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_14.lean**

~~~~lean file=heights/Rise05_14.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_14 : riseTest 5 27 14 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_15.lean**

~~~~lean file=heights/Rise05_15.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_15 : riseTest 5 27 15 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_16.lean**

~~~~lean file=heights/Rise05_16.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_16 : riseTest 5 27 16 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_17.lean**

~~~~lean file=heights/Rise05_17.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_17 : riseTest 5 27 17 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_18.lean**

~~~~lean file=heights/Rise05_18.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_18 : riseTest 5 27 18 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_19.lean**

~~~~lean file=heights/Rise05_19.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_19 : riseTest 5 27 19 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_20.lean**

~~~~lean file=heights/Rise05_20.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_20 : riseTest 5 27 20 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_21.lean**

~~~~lean file=heights/Rise05_21.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_21 : riseTest 5 27 21 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_22.lean**

~~~~lean file=heights/Rise05_22.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_22 : riseTest 5 27 22 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_23.lean**

~~~~lean file=heights/Rise05_23.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_23 : riseTest 5 27 23 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_24.lean**

~~~~lean file=heights/Rise05_24.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_24 : riseTest 5 27 24 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_25.lean**

~~~~lean file=heights/Rise05_25.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_25 : riseTest 5 27 25 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise05_26.lean**

~~~~lean file=heights/Rise05_26.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt05_26 : riseTest 5 27 26 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_00.lean**

~~~~lean file=heights/Rise06_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_00 : riseTest 6 19 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_01.lean**

~~~~lean file=heights/Rise06_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_01 : riseTest 6 19 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_02.lean**

~~~~lean file=heights/Rise06_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_02 : riseTest 6 19 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_03.lean**

~~~~lean file=heights/Rise06_03.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_03 : riseTest 6 19 3 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_04.lean**

~~~~lean file=heights/Rise06_04.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_04 : riseTest 6 19 4 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_05.lean**

~~~~lean file=heights/Rise06_05.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_05 : riseTest 6 19 5 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_06.lean**

~~~~lean file=heights/Rise06_06.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_06 : riseTest 6 19 6 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_07.lean**

~~~~lean file=heights/Rise06_07.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_07 : riseTest 6 19 7 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_08.lean**

~~~~lean file=heights/Rise06_08.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_08 : riseTest 6 19 8 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_09.lean**

~~~~lean file=heights/Rise06_09.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_09 : riseTest 6 19 9 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_10.lean**

~~~~lean file=heights/Rise06_10.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_10 : riseTest 6 19 10 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_11.lean**

~~~~lean file=heights/Rise06_11.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_11 : riseTest 6 19 11 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_12.lean**

~~~~lean file=heights/Rise06_12.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_12 : riseTest 6 19 12 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_13.lean**

~~~~lean file=heights/Rise06_13.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_13 : riseTest 6 19 13 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_14.lean**

~~~~lean file=heights/Rise06_14.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_14 : riseTest 6 19 14 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_15.lean**

~~~~lean file=heights/Rise06_15.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_15 : riseTest 6 19 15 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_16.lean**

~~~~lean file=heights/Rise06_16.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_16 : riseTest 6 19 16 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_17.lean**

~~~~lean file=heights/Rise06_17.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_17 : riseTest 6 19 17 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise06_18.lean**

~~~~lean file=heights/Rise06_18.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt06_18 : riseTest 6 19 18 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise07_00.lean**

~~~~lean file=heights/Rise07_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt07_00 : riseTest 7 5 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise07_01.lean**

~~~~lean file=heights/Rise07_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt07_01 : riseTest 7 5 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise07_02.lean**

~~~~lean file=heights/Rise07_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt07_02 : riseTest 7 5 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise07_03.lean**

~~~~lean file=heights/Rise07_03.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt07_03 : riseTest 7 5 3 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise07_04.lean**

~~~~lean file=heights/Rise07_04.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt07_04 : riseTest 7 5 4 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_00.lean**

~~~~lean file=heights/Rise08_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_00 : riseTest 8 9 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_01.lean**

~~~~lean file=heights/Rise08_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_01 : riseTest 8 9 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_02.lean**

~~~~lean file=heights/Rise08_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_02 : riseTest 8 9 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_03.lean**

~~~~lean file=heights/Rise08_03.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_03 : riseTest 8 9 3 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_04.lean**

~~~~lean file=heights/Rise08_04.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_04 : riseTest 8 9 4 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_05.lean**

~~~~lean file=heights/Rise08_05.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_05 : riseTest 8 9 5 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_06.lean**

~~~~lean file=heights/Rise08_06.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_06 : riseTest 8 9 6 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_07.lean**

~~~~lean file=heights/Rise08_07.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_07 : riseTest 8 9 7 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise08_08.lean**

~~~~lean file=heights/Rise08_08.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt08_08 : riseTest 8 9 8 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise09_00.lean**

~~~~lean file=heights/Rise09_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt09_00 : riseTest 9 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise10_00.lean**

~~~~lean file=heights/Rise10_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt10_00 : riseTest 10 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise11_00.lean**

~~~~lean file=heights/Rise11_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt11_00 : riseTest 11 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise12_00.lean**

~~~~lean file=heights/Rise12_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt12_00 : riseTest 12 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise13_00.lean**

~~~~lean file=heights/Rise13_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt13_00 : riseTest 13 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_00.lean**

~~~~lean file=heights/Rise14_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_00 : riseTest 14 17 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_01.lean**

~~~~lean file=heights/Rise14_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_01 : riseTest 14 17 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_02.lean**

~~~~lean file=heights/Rise14_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_02 : riseTest 14 17 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_03.lean**

~~~~lean file=heights/Rise14_03.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_03 : riseTest 14 17 3 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_04.lean**

~~~~lean file=heights/Rise14_04.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_04 : riseTest 14 17 4 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_05.lean**

~~~~lean file=heights/Rise14_05.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_05 : riseTest 14 17 5 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_06.lean**

~~~~lean file=heights/Rise14_06.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_06 : riseTest 14 17 6 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_07.lean**

~~~~lean file=heights/Rise14_07.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_07 : riseTest 14 17 7 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_08.lean**

~~~~lean file=heights/Rise14_08.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_08 : riseTest 14 17 8 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_09.lean**

~~~~lean file=heights/Rise14_09.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_09 : riseTest 14 17 9 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_10.lean**

~~~~lean file=heights/Rise14_10.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_10 : riseTest 14 17 10 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_11.lean**

~~~~lean file=heights/Rise14_11.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_11 : riseTest 14 17 11 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_12.lean**

~~~~lean file=heights/Rise14_12.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_12 : riseTest 14 17 12 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_13.lean**

~~~~lean file=heights/Rise14_13.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_13 : riseTest 14 17 13 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_14.lean**

~~~~lean file=heights/Rise14_14.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_14 : riseTest 14 17 14 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_15.lean**

~~~~lean file=heights/Rise14_15.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_15 : riseTest 14 17 15 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise14_16.lean**

~~~~lean file=heights/Rise14_16.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt14_16 : riseTest 14 17 16 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise15_00.lean**

~~~~lean file=heights/Rise15_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt15_00 : riseTest 15 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise16_00.lean**

~~~~lean file=heights/Rise16_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt16_00 : riseTest 16 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise17_00.lean**

~~~~lean file=heights/Rise17_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt17_00 : riseTest 17 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise18_00.lean**

~~~~lean file=heights/Rise18_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt18_00 : riseTest 18 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise19_00.lean**

~~~~lean file=heights/Rise19_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt19_00 : riseTest 19 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise20_00.lean**

~~~~lean file=heights/Rise20_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt20_00 : riseTest 20 3 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise20_01.lean**

~~~~lean file=heights/Rise20_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt20_01 : riseTest 20 3 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise20_02.lean**

~~~~lean file=heights/Rise20_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt20_02 : riseTest 20 3 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise21_00.lean**

~~~~lean file=heights/Rise21_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt21_00 : riseTest 21 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise22_00.lean**

~~~~lean file=heights/Rise22_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt22_00 : riseTest 22 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_00.lean**

~~~~lean file=heights/Rise23_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_00 : riseTest 23 9 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_01.lean**

~~~~lean file=heights/Rise23_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_01 : riseTest 23 9 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_02.lean**

~~~~lean file=heights/Rise23_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_02 : riseTest 23 9 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_03.lean**

~~~~lean file=heights/Rise23_03.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_03 : riseTest 23 9 3 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_04.lean**

~~~~lean file=heights/Rise23_04.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_04 : riseTest 23 9 4 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_05.lean**

~~~~lean file=heights/Rise23_05.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_05 : riseTest 23 9 5 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_06.lean**

~~~~lean file=heights/Rise23_06.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_06 : riseTest 23 9 6 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_07.lean**

~~~~lean file=heights/Rise23_07.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_07 : riseTest 23 9 7 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise23_08.lean**

~~~~lean file=heights/Rise23_08.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt23_08 : riseTest 23 9 8 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise24_00.lean**

~~~~lean file=heights/Rise24_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt24_00 : riseTest 24 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise25_00.lean**

~~~~lean file=heights/Rise25_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt25_00 : riseTest 25 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise26_00.lean**

~~~~lean file=heights/Rise26_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt26_00 : riseTest 26 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise27_00.lean**

~~~~lean file=heights/Rise27_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt27_00 : riseTest 27 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise28_00.lean**

~~~~lean file=heights/Rise28_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt28_00 : riseTest 28 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise29_00.lean**

~~~~lean file=heights/Rise29_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt29_00 : riseTest 29 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise30_00.lean**

~~~~lean file=heights/Rise30_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt30_00 : riseTest 30 3 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise30_01.lean**

~~~~lean file=heights/Rise30_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt30_01 : riseTest 30 3 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise30_02.lean**

~~~~lean file=heights/Rise30_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt30_02 : riseTest 30 3 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise31_00.lean**

~~~~lean file=heights/Rise31_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt31_00 : riseTest 31 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise32_00.lean**

~~~~lean file=heights/Rise32_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt32_00 : riseTest 32 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise33_00.lean**

~~~~lean file=heights/Rise33_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt33_00 : riseTest 33 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_00.lean**

~~~~lean file=heights/Rise34_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_00 : riseTest 34 9 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_01.lean**

~~~~lean file=heights/Rise34_01.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_01 : riseTest 34 9 1 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_02.lean**

~~~~lean file=heights/Rise34_02.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_02 : riseTest 34 9 2 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_03.lean**

~~~~lean file=heights/Rise34_03.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_03 : riseTest 34 9 3 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_04.lean**

~~~~lean file=heights/Rise34_04.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_04 : riseTest 34 9 4 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_05.lean**

~~~~lean file=heights/Rise34_05.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_05 : riseTest 34 9 5 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_06.lean**

~~~~lean file=heights/Rise34_06.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_06 : riseTest 34 9 6 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_07.lean**

~~~~lean file=heights/Rise34_07.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_07 : riseTest 34 9 7 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise34_08.lean**

~~~~lean file=heights/Rise34_08.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt34_08 : riseTest 34 9 8 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise35_00.lean**

~~~~lean file=heights/Rise35_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt35_00 : riseTest 35 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise36_00.lean**

~~~~lean file=heights/Rise36_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt36_00 : riseTest 36 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise37_00.lean**

~~~~lean file=heights/Rise37_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt37_00 : riseTest 37 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise38_00.lean**

~~~~lean file=heights/Rise38_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt38_00 : riseTest 38 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise39_00.lean**

~~~~lean file=heights/Rise39_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt39_00 : riseTest 39 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise40_00.lean**

~~~~lean file=heights/Rise40_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt40_00 : riseTest 40 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise41_00.lean**

~~~~lean file=heights/Rise41_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt41_00 : riseTest 41 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Rise42_00.lean**

~~~~lean file=heights/Rise42_00.lean
import RiseCheck
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker
set_option maxHeartbeats 200000000 in
set_option maxRecDepth 24000 in
theorem rt42_00 : riseTest 42 1 0 = true := by decide +kernel
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**RiseCheck.lean**

~~~~lean file=heights/RiseCheck.lean
import Glyph
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

/-- Both the excess height and the smallest transverse reserve must
    be high. Test the lower thresholds as well until that happens. -/
def floorValue (j : Nat) (h : Rise) : Nat :=
  let total := h.a+h.b+h.c+h.d+h.e+h.f
  let width := min (h.a+h.d) (min (h.b+h.e) (h.c+h.f))
  total + min width j - 4*j

def checkRise (tag m bucket : Nat) : Nat → Nat → Nat → Nat → Nat → Nat → Nat → Rise → Bool
  | 0, j, _, _, _, _, _, h => decide (18 ≤ floorValue j h)
  | k+1, j, b, wave, guards, walls, left, h =>
    ((j==1) && !(b.testBit 2111 && b.testBit 2113)) ||
    ((j==5) && (b%43 != tag)) || ((j==7) && (b%m != bucket)) ||
    decide (18 ≤ floorValue j h) ||
      ((decide (j < 4) || decide (j < floorValue j h)) &&
        let options := minus (around j wave) (b ||| guards)
        let bad := walls ||| repeated j wave
        branch j b bad (fun x avail =>
          let fresh := minus options x
          checkRise tag m bucket k (j+1) (b ||| fresh) fresh (guards ||| x)
            (walls ||| around (j+1) x) avail (climb j fresh h)) 48 options 0 (left+1))

def riseTest (tag m bucket : Nat) :=
  checkRise tag m bucket 17 0 (1 <<< 2112) (1 <<< 2112) 0 0 0 start

end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**RiseChecked.lean**

~~~~lean file=heights/RiseChecked.lean
import Validation
import Rise00_00
import Rise01_00
import Rise02_00
import Rise02_01
import Rise02_02
import Rise03_00
import Rise04_00
import Rise04_01
import Rise04_02
import Rise05_00
import Rise05_01
import Rise05_02
import Rise05_03
import Rise05_04
import Rise05_05
import Rise05_06
import Rise05_07
import Rise05_08
import Rise05_09
import Rise05_10
import Rise05_11
import Rise05_12
import Rise05_13
import Rise05_14
import Rise05_15
import Rise05_16
import Rise05_17
import Rise05_18
import Rise05_19
import Rise05_20
import Rise05_21
import Rise05_22
import Rise05_23
import Rise05_24
import Rise05_25
import Rise05_26
import Rise06_00
import Rise06_01
import Rise06_02
import Rise06_03
import Rise06_04
import Rise06_05
import Rise06_06
import Rise06_07
import Rise06_08
import Rise06_09
import Rise06_10
import Rise06_11
import Rise06_12
import Rise06_13
import Rise06_14
import Rise06_15
import Rise06_16
import Rise06_17
import Rise06_18
import Rise07_00
import Rise07_01
import Rise07_02
import Rise07_03
import Rise07_04
import Rise08_00
import Rise08_01
import Rise08_02
import Rise08_03
import Rise08_04
import Rise08_05
import Rise08_06
import Rise08_07
import Rise08_08
import Rise09_00
import Rise10_00
import Rise11_00
import Rise12_00
import Rise13_00
import Rise14_00
import Rise14_01
import Rise14_02
import Rise14_03
import Rise14_04
import Rise14_05
import Rise14_06
import Rise14_07
import Rise14_08
import Rise14_09
import Rise14_10
import Rise14_11
import Rise14_12
import Rise14_13
import Rise14_14
import Rise14_15
import Rise14_16
import Rise15_00
import Rise16_00
import Rise17_00
import Rise18_00
import Rise19_00
import Rise20_00
import Rise20_01
import Rise20_02
import Rise21_00
import Rise22_00
import Rise23_00
import Rise23_01
import Rise23_02
import Rise23_03
import Rise23_04
import Rise23_05
import Rise23_06
import Rise23_07
import Rise23_08
import Rise24_00
import Rise25_00
import Rise26_00
import Rise27_00
import Rise28_00
import Rise29_00
import Rise30_00
import Rise30_01
import Rise30_02
import Rise31_00
import Rise32_00
import Rise33_00
import Rise34_00
import Rise34_01
import Rise34_02
import Rise34_03
import Rise34_04
import Rise34_05
import Rise34_06
import Rise34_07
import Rise34_08
import Rise35_00
import Rise36_00
import Rise37_00
import Rise38_00
import Rise39_00
import Rise40_00
import Rise41_00
import Rise42_00
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Checker

set_option maxHeartbeats 2400000 in
theorem cleared : ∀ tag : Fin 43, ∃ m : ℕ, 0 < m ∧ ∀ r : Fin m, riseTest tag.val m r.val = true := by
  intro tag
  fin_cases tag
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt00_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt01_00
  · refine ⟨3,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt02_00
    · exact rt02_01
    · exact rt02_02
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt03_00
  · refine ⟨3,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt04_00
    · exact rt04_01
    · exact rt04_02
  · refine ⟨27,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt05_00
    · exact rt05_01
    · exact rt05_02
    · exact rt05_03
    · exact rt05_04
    · exact rt05_05
    · exact rt05_06
    · exact rt05_07
    · exact rt05_08
    · exact rt05_09
    · exact rt05_10
    · exact rt05_11
    · exact rt05_12
    · exact rt05_13
    · exact rt05_14
    · exact rt05_15
    · exact rt05_16
    · exact rt05_17
    · exact rt05_18
    · exact rt05_19
    · exact rt05_20
    · exact rt05_21
    · exact rt05_22
    · exact rt05_23
    · exact rt05_24
    · exact rt05_25
    · exact rt05_26
  · refine ⟨19,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt06_00
    · exact rt06_01
    · exact rt06_02
    · exact rt06_03
    · exact rt06_04
    · exact rt06_05
    · exact rt06_06
    · exact rt06_07
    · exact rt06_08
    · exact rt06_09
    · exact rt06_10
    · exact rt06_11
    · exact rt06_12
    · exact rt06_13
    · exact rt06_14
    · exact rt06_15
    · exact rt06_16
    · exact rt06_17
    · exact rt06_18
  · refine ⟨5,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt07_00
    · exact rt07_01
    · exact rt07_02
    · exact rt07_03
    · exact rt07_04
  · refine ⟨9,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt08_00
    · exact rt08_01
    · exact rt08_02
    · exact rt08_03
    · exact rt08_04
    · exact rt08_05
    · exact rt08_06
    · exact rt08_07
    · exact rt08_08
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt09_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt10_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt11_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt12_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt13_00
  · refine ⟨17,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt14_00
    · exact rt14_01
    · exact rt14_02
    · exact rt14_03
    · exact rt14_04
    · exact rt14_05
    · exact rt14_06
    · exact rt14_07
    · exact rt14_08
    · exact rt14_09
    · exact rt14_10
    · exact rt14_11
    · exact rt14_12
    · exact rt14_13
    · exact rt14_14
    · exact rt14_15
    · exact rt14_16
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt15_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt16_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt17_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt18_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt19_00
  · refine ⟨3,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt20_00
    · exact rt20_01
    · exact rt20_02
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt21_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt22_00
  · refine ⟨9,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt23_00
    · exact rt23_01
    · exact rt23_02
    · exact rt23_03
    · exact rt23_04
    · exact rt23_05
    · exact rt23_06
    · exact rt23_07
    · exact rt23_08
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt24_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt25_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt26_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt27_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt28_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt29_00
  · refine ⟨3,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt30_00
    · exact rt30_01
    · exact rt30_02
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt31_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt32_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt33_00
  · refine ⟨9,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt34_00
    · exact rt34_01
    · exact rt34_02
    · exact rt34_03
    · exact rt34_04
    · exact rt34_05
    · exact rt34_06
    · exact rt34_07
    · exact rt34_08
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt35_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt36_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt37_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt38_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt39_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt40_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt41_00
  · refine ⟨1,by decide,?_⟩
    intro i
    fin_cases i
    · exact rt42_00

#print axioms cleared
end Bio.hexagonal_grid_firefighter_one_per_turn.Checker
~~~~

**Spin.lean**

~~~~lean file=heights/Spin.lean
import Rebate
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Deadlines Front Checker
variable {A B : Finset V} {L : ℕ} {x : V}

def turn (p : V) : V := (p.2.1,-p.1-p.2.1-p.2.2.val,p.2.2)
def rot (A : Finset V) := A.image turn
def west : V := (-1,0,1)
def east : V := (0,-1,1)
def north : V := (0,0,1)

theorem injective : Function.Injective turn := by
  rintro ⟨x,y,e⟩ ⟨u,v,f⟩ h
  simp only [turn,Prod.mk.injEq] at h
  obtain ⟨rfl,w,rfl⟩ := h
  rw [show x=u by omega]

theorem rotate_edges (x : V) : nbrs (turn x) = rot (nbrs x) := by
  rcases x with ⟨i,j,e⟩
  fin_cases e <;> simp [turn,nbrs,rot] <;> ring_nf <;>
    ext p <;> simp only [mem_insert,mem_singleton] <;> tauto

theorem rotate_neighbors (A : Finset V) : (rot A).biUnion nbrs = rot (A.biUnion nbrs) := by
  unfold rot
  rw [image_biUnion,biUnion_image]
  exact congrArg (fun f => A.biUnion f) (funext rotate_edges)

theorem rotate_ball (A : Finset V) (j : ℕ) : ball (rot A) j = rot (ball A j) := by
  induction j with
  | zero => rw [ball,ball,rot,image_singleton]; rfl
  | succ j ih =>
    rw [ball,ball,ih,rotate_neighbors]
    unfold rot
    rw [image_union,image_inter _ _ injective]

theorem rotate_due (A : Finset V) (j : ℕ) : due (rot A) j = rot (due A j) := by
  cases j with
  | zero => simp [due,rot]
  | succ j =>
    rw [due,due,rotate_ball,rotate_neighbors]
    unfold rot
    rw [image_sdiff _ _ injective]

theorem rotate_spare (A : Finset V) (j : ℕ) (x : V) :
    Deadlines.spare (rot A) j (turn x) = rot (Deadlines.spare A j x) := by
  rw [Deadlines.spare,Deadlines.spare,rotate_edges,rotate_ball,rotate_due]
  unfold rot
  rw [image_sdiff _ _ injective,image_union]

theorem rotate_card (A : Finset V) : (rot A).card = A.card := card_image_of_injective _ injective

theorem rotate_nf (nf : Normal A L) : Normal (rot A) L := by
  intro d lt w first
  obtain ⟨e,h⟩ := first
  rw [rotate_due] at e h
  obtain ⟨u,m,rfl⟩ := mem_image.mp e
  rw [rotate_spare,rotate_card]
  exact nf d lt u ⟨m,fun k => h (mem_image_of_mem turn k)⟩

theorem rotate_mem (e : x ∈ A) : turn x ∈ rot A := mem_image_of_mem turn e

theorem rotate_count (A : Finset V) (t : ℕ) : (due (rot A) t).card = (due A t).card := by
  rw [rotate_due,rotate_card]

def Positioned (A : Finset V) := west ∈ A ∧ east ∈ A

theorem align (o : origin ∈ A) (paid : (due A 1).card ≤ 1) (nf : Normal A L) :
    ∃ B, origin ∈ B ∧ (∀ j, (due B j).card = (due A j).card) ∧ B.card = A.card ∧
      Normal B L ∧ Positioned B := by
  have outside1 (v : V) (x : v ∈ nbrs origin) (miss : v ∉ A) :
      v ∈ due A 1 := due_next (mem_singleton_self origin : origin ∈ ball A 0) x miss
  have next (v w : V) (x : v ∈ nbrs origin) (y : w ∈ nbrs origin)
      (diff : v ≠ w) (miss : v ∉ A) : w ∈ A := by
    by_contra h
    have both : 1 < (due A 1).card :=
      one_lt_card.mpr ⟨v,outside1 _ x miss,w,outside1 _ y h,diff⟩
    omega
  by_cases left : west ∈ A
  · by_cases right : east ∈ A
    · exact ⟨A,o,fun _ => rfl,rfl,nf,left,right⟩
    have top := next east north (by decide) (by decide) (by decide) right
    exact ⟨rot (rot A),rotate_mem (rotate_mem o),fun j => (rotate_count _ j).trans
      (rotate_count _ j),(rotate_card _).trans (rotate_card _),rotate_nf (rotate_nf nf),
      rotate_mem (rotate_mem top),rotate_mem (rotate_mem left)⟩
  have right := next west east (by decide) (by decide) (by decide) left
  have top := next west north (by decide) (by decide) (by decide) left
  exact ⟨rot A,rotate_mem o,rotate_count A,rotate_card A,rotate_nf nf,rotate_mem right,rotate_mem top⟩

theorem bits (p : Positioned A) {b : ℕ} (hb : Codes (ball A 1) b) :
    (b.testBit 2111 && b.testBit 2113) = true := by
  have visible (x : V) (edge : x ∈ nbrs origin) (h : x ∈ A) : bitAt b (index x) :=
    (hb.2 _).mpr ⟨x,reach_next (mem_singleton_self origin : origin ∈ ball A 0) edge h,rfl⟩
  exact Bool.and_eq_true_iff.mpr ⟨visible west (by decide) p.1,visible east (by decide) p.2⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

**Ultimate.lean**

~~~~lean file=heights/Ultimate.lean
import External500
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Front Deadlines Checker
variable {p : ℕ → Point} {T : ℕ}
  {moves : List FiniteMoves.Vertex} {z : FiniteMoves.State}

theorem day229 (leg : Bridge.Legal p)
    (stops : ∀ t, T ≤ t → infected p (t+1) = infected p t) : 229 ≤ T := by
  have := date230 (Bridge.stable_implies leg T stops)
  omega

theorem legal6333 (leg : Bridge.Legal p) :
    ∃ F : Finset Point, 6333 ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p 229 :=
  Bridge.schedule_size (n:=229) leg (sites6333 _)

theorem legal28131 (test : Absent 500 37) (leg : Bridge.Legal p) :
    ∃ F : Finset Point, 28131 ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p 500 :=
  Bridge.schedule_size (n:=500) leg (sites28131 _ test)

theorem len230 (yes : FiniteMoves.checkCertificate (0,0) moves = true) : 230 ≤ moves.length := by
  obtain ⟨p,_,stop⟩ := FiniteMoves.exact_run yes
  exact date230 stop

theorem list6333 (enough : 229 ≤ moves.length)
    (ok : FiniteMoves.play (0,0) moves = some z) : 6333 ≤ z.infected.card :=
  FiniteMoves.population sites6333 enough ok

theorem list28131 (test : Absent 500 37) (enough : 500 ≤ moves.length)
    (ok : FiniteMoves.play (0,0) moves = some z) : 28131 ≤ z.infected.card :=
  FiniteMoves.population (fun s => sites28131 s test) enough ok

theorem test6333 (A : Finset V) :
    screen 230 6333 229 A = true ↔
      ∃ p n, Contained (play p n) ∧ burn p n = A :=
  (screen_eq sites6333 (fun _ _ => guards230) A).trans (exact_set A)

theorem test28131 (test : Absent 500 37) (A : Finset V) :
    screen 501 28131 500 A = true ↔
      ∃ p n, Contained (play p n) ∧ burn p n = A :=
  (screen_eq (fun s => sites28131 s test) (fun _ _ => guards501 test) A).trans (exact_set A)

end Bio.hexagonal_grid_firefighter_one_per_turn.Align
~~~~

### Line segments, area and bounded search

**Capacity.lean**

~~~~lean file=geometry/Capacity.lean
import Chains
/- A chain-counting proof of B. Grußien's vertex isoperimetric bound for
   a fire. Keep the squared imbalance term as well. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset
variable {A : Finset V} {s : Strategy} {m K : ℕ}

def penalty (x y z : ℤ) : ℤ := 2*((x-y)^2+(y-z)^2+(z-x)^2)

theorem estimate (x y z d n e : ℤ)
    (balance : x+y=z+2*d+e) (round : e^2 ≤ 2*e)
    (bound : n+e ≤ d*z*2+(x-d)*(y-d)*2) :
    6*n + penalty x y z ≤ (x+y+z)^2 := by
  have h : (x+y-z-2*d)^2 = e^2 := by rw [show x+y-z-2*d=e by omega]
  unfold penalty
  nlinarith only [h,round,bound]

theorem shape {a g c : ℤ}
    (i : Strip A 0 a (width A 0)) (j : Strip A 1 g (width A 1))
    (k : Strip A 2 c (width A 2)) :
    6*(A.card:ℤ) + penalty (width A 0) (width A 1) (width A 2) ≤
      ((width A 0:ℤ)+width A 1+width A 2)^2 := by
  obtain ⟨tri1,tri2,tri3⟩ := triangle i j k
  let x := width A 0
  let y := width A 1
  let z := width A 2
  let d := (x+y-z)/2
  have eq : x+y=z+2*d ∨ x+y=z+2*d+1 := by unfold d x y z; omega
  have dx : d ≤ x := by unfold d x y z; omega
  have dy : d ≤ y := by unfold d x y z; omega
  have sub := short_subset i j d
  have total := card_sdiff_add_card_eq_card (show outer A a g y d ⊆ A from filter_subset _ _)
  have early := long_bound i j d
  have cap := card_le_card sub
  rw [short_area] at cap
  have comb (e : ℕ) (h : x+y=z+2*d+e) (r : e^2 ≤ 2*e)
      (b : A.card+e ≤ d*z*2+(x-d)*(y-d)*2) :
      6*(A.card:ℤ) + penalty x y z ≤ ((x:ℤ)+y+z)^2 := by
    apply estimate _ _ _ d _ e
    · omega
    · exact_mod_cast r
    rw [← Int.ofNat_sub dx,← Int.ofNat_sub dy]
    exact_mod_cast b
  rcases eq with even|odd
  · apply comb 0 (by omega) (by decide)
    unfold x y z at *
    omega
  have miss := odd_hole k a g x y d (by omega) (by omega) odd
  have lt := card_lt_card ((Finset.ssubset_iff_subset_ne.mpr ⟨sub,fun h =>
    miss (by rw [← h]; exact sdiff_subset)⟩))
  rw [short_area] at lt
  apply comb 1 odd (by decide)
  unfold x y z at *
  omega

theorem sharp (s : Strategy) (m : ℕ) :
    let A := burn s m
    6*(A.card:ℤ) + penalty (width A 0) (width A 1) (width A 2) ≤ ((rim A).card:ℤ)^2 := by
  intro A
  obtain ⟨_,_,_,i⟩ := tight s m 0
  obtain ⟨_,_,_,j⟩ := tight s m 1
  obtain ⟨_,_,_,k⟩ := tight s m 2
  apply (shape i j k).trans
  have b := Nat.pow_le_pow_left (perimeter A) 2
  exact_mod_cast b

def cap (K : ℕ) := K^2 / 6

theorem area (bound : (rim (burn s m)).card ≤ K) : (burn s m).card ≤ cap K := by
  have nonneg (x y z : ℤ) : 0 ≤ penalty x y z := by
    unfold penalty
    nlinarith only [sq_nonneg (x-y),sq_nonneg (y-z),sq_nonneg (z-x)]
  have eq := sharp s m
  have b : (6:ℤ)*(burn s m).card ≤ ((rim (burn s m)).card:ℤ)^2 :=
    le_trans (le_add_of_nonneg_right (nonneg _ _ _)) eq
  have h : 6*(burn s m).card ≤ (rim (burn s m)).card^2 := by exact_mod_cast b
  have r := Nat.pow_le_pow_left bound 2
  unfold cap
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Cases.lean**

~~~~lean file=geometry/Cases.lean
import Capacity
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset
variable {A : Finset V} {s : Strategy} {m K : ℕ} {x : V}

def box (K : ℕ) : Finset V :=
  let span := Icc (-((K/2 : ℕ):ℤ)) ((K/2 : ℕ):ℤ)
  span ×ˢ (span ×ˢ (univ : Finset (Fin 2)))

theorem box_size (K : ℕ) : (box K).card = 2*(2*(K/2)+1)^2 := by
  unfold box
  dsimp only
  rw [card_product,card_product,Int.card_Icc,show (univ : Finset (Fin 2)).card=2 by decide]
  rw [show (((K/2:ℕ):ℤ) + 1 - -((K/2:ℕ):ℤ)).toNat = 2*(K/2)+1 by omega]
  ring

theorem middle (bound : (rim (burn s m)).card ≤ K) (h : x ∈ burn s m) (d : Axis) :
    -((K/2 : ℕ):ℤ) < coord d x ∧ coord d x < ((K/2 : ℕ):ℤ) := by
  obtain ⟨a,lo,hi,z⟩ := tight s m d
  have card := (axis_budget (burn s m) d).trans bound
  unfold width at card
  have hx := z x h
  omega

theorem covered (bound : (rim (burn s m)).card ≤ K) : burn s m ⊆ box K := by
  intro x h
  obtain ⟨p,q⟩ := middle bound h 0
  obtain ⟨r,t⟩ := middle bound h 1
  exact mem_product.mpr ⟨mem_Icc.mpr ⟨p.le,q.le⟩,mem_product.mpr
    ⟨mem_Icc.mpr ⟨r.le,t.le⟩,mem_univ _⟩⟩

theorem rim_covered (bound : (rim (burn s m)).card ≤ K) : rim (burn s m) ⊆ box K := by
  intro x h
  obtain ⟨_,y,mw,nb⟩ := mem_rim.mp h
  have outer (d : Axis) :
      -((K/2 : ℕ):ℤ) ≤ coord d x ∧ coord d x ≤ ((K/2 : ℕ):ℤ) := by
    have a := middle bound mw d
    have b := little d nb
    omega
  exact mem_product.mpr ⟨mem_Icc.mpr (outer 0),mem_product.mpr
    ⟨mem_Icc.mpr (outer 1),mem_univ _⟩⟩

def candidates (K : ℕ) : Finset (Finset V) :=
  (range (K+1)).biUnion (fun r => (box K).powersetCard r)

theorem candidate : A ∈ candidates K ↔ A ⊆ box K ∧ A.card ≤ K := by
  rw [candidates,mem_biUnion]
  constructor
  · rintro ⟨r,h,sub⟩
    obtain ⟨q,e⟩ := mem_powersetCard.mp sub
    exact ⟨q,e.symm ▸ Nat.le_of_lt_succ (mem_range.mp h)⟩
  rintro ⟨q,h⟩
  exact ⟨A.card,mem_range.mpr (Nat.lt_succ_of_le h),mem_powersetCard.mpr ⟨q,rfl⟩⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Chains.lean**

~~~~lean file=geometry/Chains.lean
import Perimeter
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset
variable {A : Finset V} {s : Strategy} {m k b d w : ℕ} {x y : V} {a g c : ℤ}

/-- Split a square into chains along which the third coordinate is strictly
    increasing at fixed bipartite colour. The first chains are longest. -/
def rank (a g : ℤ) (b : ℕ) (x : V) := min (x.1-a) (g+(b:ℤ)-1-x.2.1)

def longCode (a g : ℤ) (b : ℕ) (x : V) : V :=
  (rank a g b x, coord 2 x, x.2.2)

theorem mono_code (a g : ℤ) (b : ℕ) : Function.Injective (longCode a g b) := by
  rintro ⟨x,y,e⟩ ⟨u,v,f⟩ h
  simp only [longCode,Prod.mk.injEq] at h
  obtain ⟨z,w,rfl⟩ := h
  change x+y+(e.val:ℤ) = u+v+(e.val:ℤ) at w
  simp only [rank] at z
  have p : x=u := by omega
  have q : y=v := by omega
  rw [p,q]

def outer (A : Finset V) (a g : ℤ) (b d : ℕ) :=
  A.filter (fun x => rank a g b x < (d:ℤ))

theorem long_bound (i : Strip A 0 a w) (j : Strip A 1 g b)
    (d : ℕ) :
    (outer A a g b d).card ≤ d * width A 2 * 2 := by
  let box := Ico (0:ℤ) (d:ℤ) ×ˢ ((A.image (coord 2)) ×ˢ (univ : Finset (Fin 2)))
  have sub : (outer A a g b d).image (longCode a g b) ⊆ box := by
    intro v h
    obtain ⟨x,hx,rfl⟩ := mem_image.mp h
    obtain ⟨old,lim⟩ := mem_filter.mp hx
    have l : a ≤ x.1 := (i x old).1
    have r : x.2.1 < g+(b:ℤ) := (j x old).2
    exact mem_product.mpr ⟨mem_Ico.mpr ⟨by unfold longCode rank; omega,lim⟩,
      mem_product.mpr ⟨mem_image_of_mem _ old,mem_univ _⟩⟩
  have bound := card_le_card sub
  rw [card_image_of_injective _ (mono_code _ _ _)] at bound
  have count : box.card = d * (A.image (coord 2)).card * 2 := by
    simp [box,Int.card_Ico,mul_assoc]
  rw [count] at bound
  exact bound

def core (a g : ℤ) (w b d : ℕ) : Finset V :=
  Ico (a+(d:ℤ)) (a+w) ×ˢ (Ico g (g+(b:ℤ)-d) ×ˢ (univ : Finset (Fin 2)))

theorem short_area (a g : ℤ) (w b d : ℕ) :
    (core a g w b d).card = (w-d)*(b-d)*2 := by
  unfold core
  rw [card_product,card_product,Int.card_Ico,Int.card_Ico]
  rw [show (a+(w:ℤ)-(a+d)).toNat = w-d by omega,
    show (g+(b:ℤ)-d-g).toNat=b-d by omega,show (univ : Finset (Fin 2)).card=2 by decide]
  ring

theorem short_subset (i : Strip A 0 a w) (j : Strip A 1 g b) (d : ℕ) :
    A \ outer A a g b d ⊆ core a g w b d := by
  intro x h
  obtain ⟨old,no⟩ := mem_sdiff.mp h
  have lo : (d:ℤ) ≤ rank a g b x := le_of_not_gt (fun e => no (mem_filter.mpr ⟨old,e⟩))
  have u : x.1 < a+(w:ℤ) := (i x old).2
  have v : g ≤ x.2.1 := (j x old).1
  unfold rank at lo
  exact mem_product.mpr ⟨mem_Ico.mpr ⟨by omega,u⟩,mem_product.mpr
    ⟨mem_Ico.mpr ⟨v,by omega⟩,mem_univ _⟩⟩

theorem odd_hole (z : Strip A 2 c k) (a g : ℤ) (w b d : ℕ)
    (dw : d < w) (db : d < b) (odd : w + b = k + 2*d + 1) :
    ¬ core a g w b d ⊆ A := by
  intro all
  have m : (a+(d:ℤ),g,(0 : Fin 2)) ∈ core a g w b d :=
    by simp only [core,mem_product,mem_Ico,mem_univ,and_true]; omega
  have n : (a+(w:ℤ)-1,g+(b:ℤ)-d-1,(1 : Fin 2)) ∈ core a g w b d :=
    by simp only [core,mem_product,mem_Ico,mem_univ,and_true]; omega
  have lo : c ≤ a+(d:ℤ)+g+0 := (z _ (all m)).1
  have hi : a+(w:ℤ)-1+(g+(b:ℤ)-d-1)+1 < c+k := (z _ (all n)).2
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Credited.lean**

~~~~lean file=geometry/Credited.lean
import Rebate
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Load
open Finset Front Deadlines Checker
variable {s : Strategy} {t u n q b d m v L : ℕ} {A : Finset V}

theorem credited (r : Ready s q u) (lo : v ≤ u) (size : 4+d ≤ v) (prop : 2*d < q)
    (deadline : u+4*q+1 ≤ n) (enough : L ≤ v-d) (number : m ≤ earlyCount (v-d) + d*(q-1-d) + 3*q^2 + 2*q) :
    m + freed s L ≤ (burn s n).card := by
  obtain ⟨g,h,w⟩ := r
  have first := early g (by omega : 4 ≤ v-d) (by omega)
  have allowance := freed_mono s enough
  have left := card_le_card (burn_mono s (show v-d ≤ u-d by omega))
  have pre := prior_area h (by omega : d ≤ u) prop
  have mid := quadratic (by omega : 0 < q) h w
  have last := card_le_card (burn_mono s deadline)
  omega

theorem interval (five : 5 ≤ q) (sp : splitAt s t) (prior : ∀ i < t, ¬splitAt s i) (start : v ≤ max t q)
    (spanTime : max t q + 4*q + 1 ≤ n) (soon : 3*(t:ℤ)+6*(q:ℤ) ≤ high s t + n)
    (big : ∀ i, 2*(q:ℤ)-2 ≤ high s t - 2*(t:ℤ) + extra s t i + 1)
    (size : 4+d ≤ v) (prop : 2*d < q)
    (enough : L ≤ v-d) (number : m ≤ earlyCount (v-d) + d*(q-1-d) + 3*q^2 + 2*q) :
    m + freed s L ≤ (burn s n).card := by
  obtain ⟨u,e,f,r,_⟩ := gather sp prior (by omega : t ≤ n-(4*q+1)) (by omega) big
  obtain ⟨j,uj,qj,end',ok⟩ := widen five (by omega : q ≤ n-(4*q+1)) r f
  exact credited ok (by omega : v ≤ j) size prop (by omega) enough number


end Bio.hexagonal_grid_firefighter_one_per_turn.Load
~~~~

**Detector.lean**

~~~~lean file=geometry/Detector.lean
import Cases
import Linear
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset Deadlines
variable {A B : Finset V} {s : Strategy} {m K : ℕ}

theorem protected_component (o : origin ∈ A) (inside : A ⊆ B) (n : ℕ) :
    ball (B \ rim A) n = ball A n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [ball,ih,ball]
    congr 1
    ext v
    simp only [mem_inter,mem_sdiff]
    constructor
    · rintro ⟨near,_,away⟩
      obtain ⟨u,e,nb⟩ := mem_biUnion.mp near
      refine ⟨mem_biUnion.mpr ⟨u,e,nb⟩,?_⟩
      exact Classical.byContradiction fun p => away (mem_rim.mpr ⟨p,u,inner o n e,nb⟩)
    exact fun p => ⟨p.1,inside p.2,fun h => (mem_rim.mp h).1 p.2⟩

def component (K : ℕ) (G : Finset V) := ball (box K \ G) (limit K)

theorem recover (stop : Contained (play s m)) (bound : (rim (burn s m)).card ≤ K) :
    component K (rim (burn s m)) = burn s m := by
  have last := (soon stop bound).2
  rw [component,protected_component (origin_burn s m) (covered bound)]
  have now := inside_game s (le_refl (limit K))
  rwa [last] at now

def good (K : ℕ) (G : Finset V) : Bool :=
  let A := component K G
  lineCheck A && decide (rim A = G)

def allowed (K : ℕ) : Bool :=
  @decide (∃ G ∈ candidates K, good K G = true) (by infer_instance)

theorem detection (K : ℕ) : allowed K = true ↔
    ∃ s m, Contained (play s m) ∧ (rim (burn s m)).card ≤ K := by
  rw [allowed,decide_eq_true_eq]
  constructor
  · rintro ⟨G,mem,ok⟩
    simp only [good,Bool.and_eq_true,decide_eq_true_eq] at ok
    obtain ⟨sc,e⟩ := ok
    obtain ⟨s,m,stop,last⟩ := (line_exact _).mp sc
    exact ⟨s,m,stop,by rw [last,e]; exact (candidate.mp mem).2⟩
  rintro ⟨s,m,stop,bound⟩
  refine ⟨_,candidate.mpr ⟨rim_covered bound,bound⟩,?_⟩
  simp only [good,recover stop bound,Bool.and_eq_true,decide_eq_true_eq,and_true]
  exact (line_exact _).mpr ⟨s,m,stop,rfl⟩

theorem all_caps : (¬ OneContainable) ↔ ∀ K, allowed K = false := by
  rw [Bridge.models]
  constructor
  · intro h K
    apply Bool.eq_false_iff.mpr
    intro yes
    obtain ⟨s,m,stop,_⟩ := (detection K).mp yes
    exact h ⟨s,m,stop⟩
  rintro h ⟨s,m,stop⟩
  have yes := (detection (rim (burn s m)).card).mpr ⟨s,m,stop,le_rfl⟩
  rw [h] at yes
  contradiction

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Edges.lean**

~~~~lean file=geometry/Edges.lean
import Rows
/- Endpoint counting in the spirit of B. Grußien, arXiv:1201.0697,
   Lemma 3. The fire is connected, so no compression is needed. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset
variable {A : Finset V} {s : Strategy} {m : ℕ}

def lower (d : Axis) (x : V) : V :=
  if x.2.2=0 then
    if d=0 then (x.1,x.2.1-1,1) else (x.1-1,x.2.1,1)
  else if d=2 then (x.1,x.2.1+1,0) else (x.1,x.2.1,0)

def higher (d : Axis) (x : V) : V :=
  if x.2.2=0 then
    if d=2 then (x.1,x.2.1-1,1) else (x.1,x.2.1,1)
  else if d=0 then (x.1,x.2.1+1,0) else (x.1+1,x.2.1,0)

theorem ends (d : Axis) (x : V) :
    lower d x ∈ nbrs x ∧ coord d (lower d x) = coord d x ∧
    orderOn d (lower d x) < orderOn d x ∧ higher d (lower d x) = x ∧
    higher d x ∈ nbrs x ∧ coord d (higher d x) = coord d x ∧
    orderOn d x < orderOn d (higher d x) ∧ lower d (higher d x) = x := by
  rcases x with ⟨i,j,e⟩
  fin_cases d <;> fin_cases e <;> simp [nbrs,lower,higher,coord,orderOn] <;> omega

def offered (A : Finset V) (d : Axis) (x : V) : Bool :=
  decide (lower d x ∈ A) != decide (higher d x ∈ A)

def selected (A : Finset V) (d : Axis) := (rim A).filter (fun x => offered A d x)

theorem two_ends (d : Axis) (z : ℤ) (h : z ∈ A.image (coord d)) :
    2 ≤ (row (selected A d) d z).card := by
  obtain ⟨p,m,e⟩ := mem_image.mp h
  have ne : (row A d z).Nonempty := ⟨p,mem_filter.mpr ⟨m,e⟩⟩
  obtain ⟨a,ha,lo⟩ := exists_min_image (row A d z) (orderOn d) ne
  obtain ⟨b,hb,hi⟩ := exists_max_image (row A d z) (orderOn d) ne
  obtain ⟨hq,cq,sq,iq,_⟩ := ends d a
  obtain ⟨_,_,_,_,hr,cr,sr,ir⟩ := ends d b
  let q := lower d a
  let r := higher d b
  have mq : coord d q = z := cq.trans (mem_filter.mp ha).2
  have mr : coord d r = z := cr.trans (mem_filter.mp hb).2
  have oq : q ∉ A := fun u => not_le_of_gt sq (lo q (mem_filter.mpr ⟨u,mq⟩))
  have or' : r ∉ A := fun u => not_le_of_gt sr (hi r (mem_filter.mpr ⟨u,mr⟩))
  have lq : lower d q ∉ A := fun u => not_le_of_gt (lt_trans (ends d q).2.2.1 sq)
    (lo _ (mem_filter.mpr ⟨u,(ends d q).2.1.trans mq⟩))
  have ur : higher d r ∉ A := by
    have sl : orderOn d r < orderOn d (higher d r) := (ends d r).2.2.2.2.2.2.1
    exact fun u => not_le_of_gt (lt_trans sr sl)
      (hi _ (mem_filter.mpr ⟨u,(ends d r).2.2.2.2.2.1.trans mr⟩))
  have uq : higher d q ∈ A := by rw [show higher d q = a from iq]; exact (mem_filter.mp ha).1
  have lr : lower d r ∈ A := by rw [show lower d r = b from ir]; exact (mem_filter.mp hb).1
  have bq : q ∈ selected A d := mem_filter.mpr ⟨mem_rim.mpr
    ⟨oq,a,(mem_filter.mp ha).1,hq⟩,by simp [offered,lq,uq]⟩
  have br : r ∈ selected A d := mem_filter.mpr ⟨mem_rim.mpr
    ⟨or',b,(mem_filter.mp hb).1,hr⟩,by simp [offered,lr,ur]⟩
  have diff : q ≠ r := fun w => ne_of_lt (lt_trans sq (lt_of_le_of_lt (lo b hb) sr))
    (congrArg (orderOn d) w)
  exact one_lt_card.mpr ⟨q,mem_filter.mpr ⟨bq,mq⟩,r,mem_filter.mpr ⟨br,mr⟩,diff⟩

def width (A : Finset V) (d : Axis) := (A.image (coord d)).card

theorem axis_count (A : Finset V) (d : Axis) :
    2*width A d ≤ (selected A d).card := by
  have lo := sum_le_sum (s:=A.image (coord d)) (f:=fun _ => 2)
    (g:=fun z => (row (selected A d) d z).card) (fun z h => two_ends d z h)
  unfold row at lo
  rw [sum_const_nat (m:=2) (fun _ _ => rfl),sum_card_fiberwise_eq_card_filter] at lo
  rw [mul_comm]
  exact lo.trans (card_le_card (filter_subset _ _))

theorem axis_budget (A : Finset V) (d : Axis) : 2*width A d ≤ (rim A).card :=
  (axis_count A d).trans (card_le_card (filter_subset _ _))

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**FinalAudit.lean**

~~~~lean file=geometry/FinalAudit.lean
import Thrift
import Threshold
open Bio.hexagonal_grid_firefighter_one_per_turn
#print axioms Load.balance
#print axioms Load.surplus4456
#print axioms Load.surplus27559
#print axioms Load.test4456
#print axioms Load.test27559
#print axioms Geom.walk_line
#print axioms Geom.segments
#print axioms Geom.label_cost
#print axioms Geom.radius
#print axioms Geom.live
#print axioms Geom.capacity_live
#print axioms Geom.soon
#print axioms Geom.sooner
#print axioms Geom.line_exact
#print axioms Geom.perimeter
#print axioms Geom.sharp
#print axioms Geom.area
#print axioms Geom.detection
#print axioms Geom.compact
#print axioms Geom.budget
#print axioms Geom.all_caps
#print axioms Checker.cleared
#print axioms Align.align
#print axioms Align.low
#print axioms Align.first
#print axioms Align.early_axis
#print axioms Align.late_axis
#print axioms Align.projected
#print axioms Align.guards230
#print axioms Align.date230
#print axioms Align.surplus6333
#print axioms Align.sites6333
#print axioms Align.surplus28131
#print axioms Align.sites28131
#print axioms Align.day229
#print axioms Align.legal6333
#print axioms Align.legal28131
#print axioms Align.len230
#print axioms Align.list6333
#print axioms Align.list28131
#print axioms Align.test6333
#print axioms Align.test28131
#check Align.guards230
#check Align.surplus6333
#check Align.sites6333
#check Front.guards501
#check Align.sites28131
#check Align.surplus28131
#check Align.len230
#check Align.test6333
#check Geom.area
#check Geom.radius
#check Geom.live
#check Geom.capacity_live
#check Geom.soon
#check Geom.sooner
#check Geom.line_exact
#check Geom.budget
#check Geom.all_caps
~~~~

**InnerBonus.lean**

~~~~lean file=geometry/InnerBonus.lean
import Credited
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Load
open Finset Front Deadlines Checker
variable {s : Strategy} {t u n q b d m v L : ℕ} {A : Finset V}

theorem normal4456 (ok : origin ∈ A ∧ Fits A 17) (nf : Normal A 18)
    (plays : ∀ k ≤ 17, burn s k = ball A k)
    (check : ∀ r : Fin 113, certify 200 113 r.val = true) : 4456 + freed s 18 ≤ (burn s 205).card := by
  classical
  by_cases ex : ∃ t < 64, splitAt s t
  · let t := Nat.find ex
    have p : t < 64 ∧ splitAt s t := Nat.find_spec ex
    have prior : ∀ i < t, ¬splitAt s i := fun i h a => Nat.find_min ex h ⟨h.trans p.1,a⟩
    obtain ⟨a,b,c,pat⟩ := orient p.2
    have h := seven pat prior
    by_cases early : t ≤ 45 ∨ t = 46 ∧ 64 ≤ high s t - 2*(t:ℤ)
    · obtain ⟨u,_,late,r,_⟩ := gather (q:=36) p.2 prior (by omega : t ≤ 64) (by omega)
        (normal_early ok nf plays p.2 prior check early)
      rcases le_or_gt u 60 with fast|slow
      · obtain ⟨j,_,lo,hi,ready⟩ := widen (by decide) (by decide : 36 ≤ 60) r fast
        exact credited (d:=10) ready lo (by decide) (by decide) (by omega) (by decide) (by decide)
      have r' : Ready s 35 u := ⟨r.1,by have := r.2.1; omega,r.2.2⟩
      exact credited (d:=5) r' (by omega : 47 ≤ u) (by decide) (by decide) (by omega) (by decide) (by decide)
    obtain ⟨u,lo,hi,r,x⟩ := gather (q:=35) p.2 prior (by omega : t ≤ 64) (by omega)
      (normal_high ok nf plays p.2 prior check)
    exact credited (d:=5) r (by omega : 47 ≤ u) (by decide) (by decide) (by omega) (by decide) (by decide)
  have clean : ∀ i < 64, ¬splitAt s i := fun i h a => ex ⟨i,h,a⟩
  have r := clean_bound s (by decide : 4 ≤ 64) clean (by decide : 2*35 ≤ 64+6)
  exact credited (d:=5) r (by decide : 47 ≤ 64) (by decide) (by decide) (by decide) (by decide) (by decide)


theorem surplus4456 (s : Strategy) : 4456 + freed s 18 ≤ (burn s 205).card := by
  obtain ⟨A,p,o,fits,nf,plays,cost⟩ := normalize s 205 18 (by decide)
  have early' : origin ∈ A ∧ Fits A 17 := ⟨o,fun t e => fits t (by omega)⟩
  have lo := normal4456 (s:=p) early' nf (fun _ h => plays _ (by omega)) closed200
  omega

theorem sites4456 (s : Strategy) : 4456 ≤ (burn s 205).card := by
  have := surplus4456 s
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Load
~~~~

**Linear.lean**

~~~~lean file=geometry/Linear.lean
import Trails
import Ultimate
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset Deadlines Align Front
variable {s : Strategy} {t m K : ℕ} {A : Finset V}

/-- Applies to any date, regardless of eventual containment. -/
theorem live (growing : ¬ Contained (play s t)) :
    t + 3 + widths (burn s t) ≤ 3*(rim (burn s t)).card := by
  have fresh : ∃ v ∈ burn s t, ∀ j < t, v ∉ burn s j := by
    cases t with
    | zero => exact ⟨origin,origin_burn s 0,fun j h => (Nat.not_lt_zero j h).elim⟩
    | succ t =>
      by_contra! no
      apply growing
      apply Bridge.equality
      apply Subset.antisymm (burn_mono s (Nat.le_succ _))
      intro v hv
      obtain ⟨i,le,h⟩ := no v hv
      exact burn_mono s (by omega : i ≤ t) h
  obtain ⟨v,e,p⟩ := fresh
  have hit : v ∈ ball (burn s t) t := by rwa [inside_game s le_rfl]
  have early (j : ℕ) (l : j < t) : v ∉ ball (burn s t) j := by
    rw [inside_game s l.le]
    exact p j l
  obtain ⟨U,sub,big,_⟩ := segments (origin_burn s t) hit early
  have := card_le_card sub
  have charge := label_cost (burn s t)
  omega

theorem capacity_live (growing : ¬ Contained (play s t)) :
    6*(burn s t).card ≤ (3*(rim (burn s t)).card-t-3)^2 := by
  have h := live growing
  exact (squared s t).trans (Nat.pow_le_pow_left (by omega) _)

theorem line_upper (stop : Contained (play s m)) (bound : (rim (burn s m)).card ≤ K)
    {w : ℕ} (size : w ≤ widths (burn s m)) :
    Contained (play s (3*K-w-3+1)) ∧ burn s (3*K-w-3+1) = burn s m := by
  let r := 3*K-w-3
  have early : burn s m ⊆ burn s r := by
    rcases le_total m r with mr|rm
    · exact burn_mono s mr
    rw [← inside_game s rm]
    intro x h
    have hit : x ∈ ball (burn s m) m := by rwa [inside_game s le_rfl]
    have z := radius (origin_burn s m) hit
    exact balls (burn s m) (show 3*(rim (burn s m)).card-widths (burn s m)-3 ≤ r
      from by unfold r; omega) z
  have e : burn s r = burn s (r+1) :=
    Subset.antisymm (burn_mono s (Nat.le_succ r)) ((upper stop _).trans early)
  exact ⟨Bridge.equality e,Subset.antisymm (upper stop _) (e ▸ early)⟩

def limit (K : ℕ) := 3*K-197

theorem soon (stop : Contained (play s m)) (bound : (rim (burn s m)).card ≤ K) :
    Contained (play s (limit K)) ∧ burn s (limit K) = burn s m := by
  have big := (sites6333 s).trans (card_le_card (upper stop 229))
  have large : 195 ≤ widths (burn s m) := by
    by_contra! h
    have w := (squared s m).trans (Nat.pow_le_pow_left (show widths (burn s m) ≤ 194 from by omega) 2)
    omega
  have guard := (guards230 stop).trans bound
  rw [show limit K=3*K-195-3+1 from by unfold limit;omega]
  exact line_upper stop bound large

theorem sooner (test : Absent 500 37) (stop : Contained (play s m))
    (bound : (rim (burn s m)).card ≤ K) :
    Contained (play s (3*K-413)) ∧ burn s (3*K-413) = burn s m := by
  have big := (sites28131 s test).trans (card_le_card (upper stop 500))
  have large : 411 ≤ widths (burn s m) := by
    by_contra! h
    have w := (squared s m).trans (Nat.pow_le_pow_left (show widths (burn s m) ≤ 410 from by omega) 2)
    omega
  have guard := (guards501 test stop).trans bound
  rw [show 3*K-413=3*K-411-3+1 from by omega]
  exact line_upper stop bound large

/-- A target of given rim size only needs a linear flood fill. -/
def lineCheck (A : Finset V) : Bool :=
  @decide (origin ∈ A ∧ 6333 ≤ A.card ∧ 230 ≤ (rim A).card ∧
    ball A (limit (rim A).card) = A ∧
    ∀ t ∈ range (rim A).card, (due A t).card ≤ t) (by infer_instance)

theorem line_exact (A : Finset V) : lineCheck A = true ↔
    ∃ p n, Contained (play p n) ∧ burn p n = A := by
  rw [lineCheck,decide_eq_true_eq]
  constructor
  · rintro ⟨o,_,_,eq,dates⟩
    let n := limit (rim A).card
    have fits : Fits A (n+1) := by
      intro t _
      rcases lt_or_ge t (rim A).card with h|h
      · exact dates t (mem_range.mpr h)
      exact (rim_cap o t).trans h
    obtain ⟨p,x⟩ := realize o fits
    have now : burn p n = A := (x n (by omega)).trans eq
    have last : burn p (n+1) = A := by
      apply Subset.antisymm
      · rw [x _ le_rfl]
        exact inner o _
      rw [← now]
      exact burn_mono p (Nat.le_succ _)
    exact ⟨p,n+1,Bridge.equality (now.trans last.symm),last⟩
  rintro ⟨p,m,stop,rfl⟩
  have big := (sites6333 p).trans (card_le_card (upper stop 229))
  have guard := guards230 stop
  obtain ⟨_,last⟩ := soon stop le_rfl
  refine ⟨origin_burn p m,big,guard,?_,?_⟩
  · have h := inside_game p (le_refl (limit (rim (burn p m)).card))
    rw [last] at h
    exact h
  intro t h
  have le := mem_range.mp h
  have x := necessary p (show t ≤ limit (rim (burn p m)).card from by unfold limit;omega)
  rwa [last] at x

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Lines.lean**

~~~~lean file=geometry/Lines.lean
import Edges
import Deadlines
/- Along a zigzag row the following coordinate has speed one. On
   every edge changing the row it has speed zero. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset Deadlines
variable {A : Finset V} {x y v b : V} {d : Axis} {j t : ℕ}

def along (d : Axis) (x : V) :=
  if d=0 then x.1+2*x.2.1+x.2.2.val
  else if d=1 then -(2*x.1+x.2.1+x.2.2.val) else x.1-x.2.1

def back (d : Axis) (x : V) := if d=1 then higher d x else lower d x
def ahead (d : Axis) (x : V) := if d=1 then lower d x else higher d x

theorem alone (r : coord d x = coord d y) (a : along d x = along d y) : x=y := by
  rcases x with ⟨i,j,e⟩
  rcases y with ⟨p,q,f⟩
  fin_cases d <;> simp [along,coord,Fin.ext_iff] at * <;> omega

theorem oriented_ends (d : Axis) (x : V) :
    back d x ∈ nbrs x ∧ coord d (back d x) = coord d x ∧
    along d (back d x) < along d x ∧ ahead d (back d x) = x ∧
    ahead d x ∈ nbrs x ∧ coord d (ahead d x) = coord d x ∧
    along d x < along d (ahead d x) ∧ back d (ahead d x) = x := by
  rcases x with ⟨i,j,e⟩
  fin_cases d <;> fin_cases e <;> simp [nbrs,back,ahead,lower,higher,coord,along] <;> omega

theorem spacing (d : Axis) (x : V) :
    along d (back d x) = along d x - 1 ∧
    along d (ahead d x) = along d x + 1 := by
  rcases x with ⟨i,j,e⟩
  fin_cases d <;> fin_cases e <;> simp [back,ahead,lower,higher,along] <;> omega

theorem slope (adj : y ∈ nbrs x) (d : Axis) :
    along d x - 1 ≤ along d y ∧ along d y ≤ along d x + 1 := by
  rcases x with ⟨i,j,e⟩
  fin_cases d <;> fin_cases e <;> simp [nbrs,along] at adj ⊢ <;>
    rcases adj with rfl|rfl|rfl <;> simp <;> omega

theorem flat (adj : y ∈ nbrs x) : ∃ d, along d y = along d x := by
  rcases x with ⟨i,j,e⟩
  have choice : along 0 y = along 0 (i,j,e) ∨ along 1 y = along 1 (i,j,e) ∨
      along 2 y = along 2 (i,j,e) := by
    fin_cases e <;> simp [nbrs] at adj <;> rcases adj with rfl|rfl|rfl <;>
      simp [along] <;> omega
  rcases choice with h|h|h
  · exact ⟨0,h⟩
  · exact ⟨1,h⟩
  exact ⟨2,h⟩

/-- b is the first exterior point reached by walking down a row from x. -/
def Foot (A : Finset V) (d : Axis) (b x : V) : Prop :=
  coord d b = coord d x ∧ along d b < along d x ∧
    ∀ z, coord d z = coord d x → along d b < along d z → along d z ≤ along d x → z ∈ A

theorem foot_exists (h : x ∈ A) (d : Axis) : ∃ b ∈ rim A, Foot A d b x := by
  obtain ⟨q,_,lo⟩ := exists_min_image A (along d) ⟨x,h⟩
  suffices ∀ n : ℕ, ∀ y ∈ A, along d y ≤ along d q + n → ∃ b ∈ rim A, Foot A d b y by
    exact this (along d x - along d q).toNat x h (by omega)
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro y hy e
    have r := (oriented_ends d y).2.1
    have a := (spacing d y).1
    by_cases near : back d y ∈ A
    · have low := lo _ near
      obtain ⟨b,hb,br,ba,f⟩ := ih (n-1) (by omega) _ near (by omega)
      refine ⟨b,hb,br.trans r,by omega,?_⟩
      intro z rz az hz
      rcases lt_or_eq_of_le hz with less|same
      · exact f z (rz.trans r.symm) az (by omega)
      exact (alone rz same).symm ▸ hy
    refine ⟨_,mem_rim.mpr ⟨near,y,hy,(oriented_ends d y).1⟩,r,by omega,?_⟩
    intro z rz az hz
    have e : z=y := alone rz (by omega)
    exact e.symm ▸ hy

theorem entered (f : Foot A d b x) : ahead d b ∈ A := by
  have r := (oriented_ends d b).2.2.2.2.2.1
  have e := (spacing d b).2
  have l := f.2.1
  exact f.2.2 _ (r.trans f.1) (by omega) (by omega)

def gap (d : Axis) (x y : V) : ℤ :=
    max (along d x - along d y) (along d y - along d x)

theorem walk_line (fx : Foot A d b x) (fy : Foot A d b y)
    (hit : x ∈ ball A j) (len : gap d x y ≤ t) : y ∈ ball A (j+t) := by
  induction t generalizing y with
  | zero =>
    rw [Nat.add_zero]
    unfold gap at len
    rwa [alone (fy.1.symm.trans fx.1) (by omega : along d y = along d x)]
  | succ t ih =>
    unfold gap at len
    by_cases eq : along d y = along d x
    · rw [alone (fy.1.symm.trans fx.1) eq]
      exact balls A (Nat.le_add_right j _) hit
    have edge (z : V) (rev : y ∈ nbrs z) (rz : coord d z = coord d y)
        (zz : along d x ≤ along d z ∧ along d z = along d y-1 ∨
              along d z ≤ along d x ∧ along d z = along d y+1) :
        y ∈ ball A (j+(t+1)) := by
      have fz : Foot A d b z := by
        have rx := fx.1
        have ry := fy.1
        have ax := fx.2.1
        have ay := fy.2.1
        refine ⟨ry.trans rz.symm,by omega,?_⟩
        intro w rw aw wz
        rcases zz with l|r
        · exact fy.2.2 w (rw.trans rz) aw (by omega)
        exact fx.2.2 w (rw.trans (rz.trans (ry.symm.trans rx))) aw (by omega)
      have h := ih fz (by unfold gap;omega)
      rw [← Nat.add_assoc,ball]
      exact mem_union_right _ (mem_inter.mpr ⟨mem_biUnion.mpr ⟨z,h,rev⟩,
        fy.2.2 y rfl fy.2.1 le_rfl⟩)
    rcases lt_or_gt_of_ne eq with l|g
    · obtain ⟨_,_,_,_,a,r,_,e⟩ := oriented_ends d y
      have inv := (oriented_ends d (ahead d y)).1
      rw [e] at inv
      exact edge _ inv r (.inr ⟨by have := (spacing d y).2;omega,(spacing d y).2⟩)
    obtain ⟨a,r,_,e,_⟩ := oriented_ends d y
    have inv := (oriented_ends d (back d y)).2.2.2.2.1
    rw [e] at inv
    exact edge _ inv r (.inl ⟨by have := (spacing d y).1;omega,(spacing d y).1⟩)

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**OuterBonus.lean**

~~~~lean file=geometry/OuterBonus.lean
import InnerBonus
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Load
open Finset Front Deadlines Checker
variable {s : Strategy} {t u n q b d m v L : ℕ} {A : Finset V}

set_option maxHeartbeats 1500000 in
theorem normal27559 (test : Absent 500 37) (o : origin ∈ A) (fits : Fits A 37)
    (nf : Normal A 38) (playA : ∀ r ≤ 37, burn s r = ball A r) :
    27559 + freed s 38 ≤ (burn s 505).card := by
  classical
  by_cases ex : ∃ t < 164, splitAt s t
  · let t := Nat.find ex
    have p : t < 164 ∧ splitAt s t := Nat.find_spec ex
    have prior : ∀ i < t, ¬splitAt s i := fun i h a => Nat.find_min ex h ⟨h.trans p.1,a⟩
    obtain ⟨ht,x⟩ := pricing test o fits nf playA p.2 prior
    rcases le_or_gt t 99 with a99|a99
    · exact interval (q:=91) (v:=91) (d:=28) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide) (by decide)
    rcases le_or_gt t 109 with a109|a109
    · exact interval (q:=90) (v:=100) (d:=24) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide) (by decide)
    rcases le_or_gt t 119 with a119|a119
    · exact interval (q:=89) (v:=110) (d:=20) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide) (by decide)
    rcases le_or_gt t 129 with a129|a129
    · exact interval (q:=88) (v:=120) (d:=16) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide) (by decide)
    rcases le_or_gt t 139 with a139|a139
    · exact interval (q:=87) (v:=130) (d:=12) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide) (by decide)
    rcases le_or_gt t 149 with a149|a149
    · exact interval (q:=86) (v:=140) (d:=8) (by decide) p.2 prior (by omega) (by omega) (by omega)
        (fun i => by have := x i; omega) (by decide) (by decide) (by decide) (by decide)
    have z := (first_split_bounds p.2 prior).1
    have h := prefix_five s t (by omega) prior
    exact interval (q:=85) (v:=150) (d:=4) (by decide) p.2 prior (by omega) (by omega) (by omega)
      (high168 test o fits nf playA p.2 prior) (by decide) (by decide) (by decide) (by decide)
  have clean : ∀ i < 164, ¬splitAt s i := fun i h a => ex ⟨i,h,a⟩
  have r := clean_bound s (by decide : 4 ≤ 164) clean (by decide : 2*85 ≤ 164+6)
  exact credited (d:=4) r (by decide : 150 ≤ 164) (by decide) (by decide) (by decide) (by decide) (by decide)


theorem surplus27559 (s : Strategy) (test : Absent 500 37) :
    27559 + freed s 38 ≤ (burn s 505).card := by
  obtain ⟨A,p,o,fits,nf,plays,cost⟩ := normalize s 505 38 (by decide)
  have early' : Fits A 37 := fun t e => fits t (by omega)
  have lo := normal27559 (s:=p) test o early' nf (fun _ h => plays _ (by omega))
  omega

theorem sites27559 (s : Strategy) (test : Absent 500 37) : 27559 ≤ (burn s 505).card := by
  have := surplus27559 s test
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Load
~~~~

**Perimeter.lean**

~~~~lean file=geometry/Perimeter.lean
import Edges
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset
variable {A : Finset V} {s : Strategy} {m : ℕ}

def vote (A : Finset V) (d : Axis) (x : V) : ℕ :=
  if offered A d x then 1 else 0

theorem trilemma (p q r : Bool) :
    (if p != q then 1 else 0) + (if p != r then 1 else 0) +
    (if q != r then 1 else 0) ≤ (2:ℕ) := by
  cases p <;> cases q <;> cases r <;> decide

theorem local_budget (A : Finset V) (x : V) : vote A 0 x + vote A 1 x + vote A 2 x ≤ 2 := by
  rcases x with ⟨i,j,e⟩
  fin_cases e
  · let p := decide ((i,j,(1 : Fin 2)) ∈ A)
    let q := decide ((i,j-1,(1 : Fin 2)) ∈ A)
    let r := decide ((i-1,j,(1 : Fin 2)) ∈ A)
    change (if q != p then 1 else 0) + (if r != p then 1 else 0) +
      (if r != q then 1 else 0) ≤ (2:ℕ)
    cases p <;> cases q <;> cases r <;> decide
  · exact trilemma (decide ((i,j,(0 : Fin 2)) ∈ A))
      (decide ((i,j+1,(0 : Fin 2)) ∈ A)) (decide ((i+1,j,(0 : Fin 2)) ∈ A))

theorem cost (A : Finset V) (d : Axis) :
    ∑ x ∈ rim A, vote A d x = (selected A d).card := by
  simp only [vote,← sum_filter,selected,card_eq_sum_ones]

theorem perimeter (A : Finset V) : width A 0 + width A 1 + width A 2 ≤ (rim A).card := by
  have h := sum_le_sum (s:=rim A) (f:=fun x => vote A 0 x + vote A 1 x + vote A 2 x)
    (g:=fun _ => 2) (fun x _ => local_budget A x)
  rw [sum_add_distrib,sum_add_distrib,cost,cost,cost,sum_const_nat (m:=2) (fun _ _ => rfl)] at h
  have i := axis_count A 0
  have j := axis_count A 1
  have k := axis_count A 2
  omega

theorem triangle {a g c : ℤ}
    (i : Strip A 0 a (width A 0)) (j : Strip A 1 g (width A 1))
    (k : Strip A 2 c (width A 2)) :
    width A 0 ≤ width A 1 + width A 2 ∧ width A 1 ≤ width A 2 + width A 0 ∧
    width A 2 ≤ width A 0 + width A 1 := by
  have rect (x : V) (h : x ∈ A) :
      a ≤ x.1 ∧ x.1 < a+(width A 0:ℤ) ∧ g ≤ x.2.1 ∧ x.2.1 < g+(width A 1:ℤ) ∧
      c ≤ x.1 + x.2.1 + x.2.2.val ∧ x.1 + x.2.1 + x.2.2.val < c+(width A 2:ℤ) :=
    ⟨(i x h).1,(i x h).2,(j x h).1,(j x h).2,k x h⟩
  have sub (d : Axis) (l u : ℤ) (f : ∀ x ∈ A, l ≤ coord d x ∧ coord d x < u) :
      width A d ≤ (u-l).toNat := by
    rw [← Int.card_Ico]
    apply card_le_card
    intro t ht
    obtain ⟨x,m,rfl⟩ := mem_image.mp ht
    exact mem_Ico.mpr (f x m)
  have p := sub 0 (c-g-width A 1) (c+width A 2-g) (by
    intro x h
    have := rect x h
    change _ ≤ x.1 ∧ x.1 < _
    omega)
  have q := sub 1 (c-a-width A 0) (c+width A 2-a) (by
    intro x h
    have := rect x h
    change _ ≤ x.2.1 ∧ x.2.1 < _
    omega)
  have r := sub 2 (a+g) (a+g+width A 0+width A 1) (by
    intro x h
    have := rect x h
    change _ ≤ x.1+x.2.1+x.2.2.val ∧ x.1+x.2.1+x.2.2.val < _
    omega)
  omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Rebate.lean**

~~~~lean file=geometry/Rebate.lean
import Lists
/- Count the unused deadline capacity in the growth lower bound.
   This pays for every extra vertex accepted during normalization. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Load
open Finset Front Deadlines
variable {s : Strategy} {u n j L : ℕ} {A : Finset V}

def freed (s : Strategy) (L : ℕ) := ∑ j ∈ range L, (j+1-(seen s j).card)

theorem freed_mono (s : Strategy) : Monotone (freed s) := by
  apply monotone_nat_of_le_succ
  intro j
  unfold freed
  rw [sum_range_succ]
  omega

theorem balance (s : Strategy) (o : origin ∈ A) (plays : ∀ t ≤ L, burn s t = ball A t) :
    freed s L + weight A L = ∑ i ∈ range (L+1), i := by
  induction L with
  | zero => simp [freed,weight,due]
  | succ L ih =>
    have old := ih (fun t e => plays t (by omega))
    have id := correct_seen (A:=A) (s:=s) (t:=L)
      o
      (plays _ (by omega)) (plays _ le_rfl)
    have used := seen_le s L
    unfold freed weight at *
    rw [sum_range_succ,sum_range_succ (n:=L+1),sum_range_succ (n:=L+1) (f:=fun i => i)]
    rw [id] at used ⊢
    omega

theorem normalize (s : Strategy) (n L : ℕ) (le : L ≤ n) :
    ∃ (A : Finset V) (p : Strategy), origin ∈ A ∧ Fits A n ∧ Normal A L ∧
      (∀ j ≤ n, burn p j = ball A j) ∧
      (burn p n).card + freed s L ≤ (burn s n).card + freed p L := by
  have source : Fits (burn s n) n := fun _ h => necessary s h
  obtain ⟨A,o,fits,nf,sum⟩ := economical (A:=burn s n) (origin_burn s n) source L
  obtain ⟨p,plays⟩ := realize o fits
  refine ⟨A,p,o,fits,nf,plays,?_⟩
  have x := balance p (L:=L) o (fun t e => plays t (e.trans le))
  have y := balance s (L:=L) (origin_burn s n)
    (fun _ e => (inside_game s (e.trans le)).symm)
  have small := card_le_card (inner o n)
  rw [plays _ le_rfl]
  omega

theorem step (s : Strategy) (j : ℕ) :
    ((burn s j).card : ℤ) + need s j + (j+1-(seen s j).card : ℕ) ≤
      (burn s (j+1)).card := by
  have dis : Disjoint (burn s j) (front s j univ) := by
    refine disjoint_left.mpr ?_
    intro p m h
    obtain ⟨_,i,_,k⟩ := mem_filter.mp h
    exact (lt_irrefl _) (k p m)
  have sub : burn s j ∪ front s j univ ⊆ burn s (j+1) :=
    union_subset (burn_mono s (Nat.le_succ j)) (filter_subset _ _)
  have x := card_le_card sub
  rw [card_union_of_disjoint dis] at x
  have c := global_bound s j
  have lim := seen_le s j
  unfold need
  omega

theorem base (s : Strategy) (n : ℕ) (le : n ≤ 4) :
    1 + ∑ j ∈ range n, baseline j + freed s n ≤ (burn s n).card := by
  induction n with
  | zero =>
    simp only [freed,range_zero,sum_empty,add_zero]
    exact card_pos.mpr ⟨_,origin_burn s 0⟩
  | succ i ih =>
    have h := ih (by omega)
    have f := start_quota s i (by omega) (by intro x; omega)
    have z := step s i
    unfold freed at *
    rw [sum_range_succ,sum_range_succ (f:=fun j => j+1-(seen s j).card)]
    omega

theorem early (g : Growing s u) (pos : 4 ≤ n) (le : n ≤ u) :
    earlyCount n + freed s n ≤ (burn s n).card := by
  induction n,pos using Nat.le_induction with
  | base =>
    exact (Nat.add_le_add_right (show earlyCount 4 ≤ 1 + ∑ j ∈ range 4, baseline j by decide) _).trans
      (base s 4 (by decide))
  | succ k k4 ih =>
    have old := ih (by omega)
    have h := g k (by omega) k4
    have x := total_bound s k
    have z := step s k
    unfold need at z
    unfold freed at *
    rw [count_step k4,sum_range_succ]
    omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Load
~~~~

**Receipts.lean**

~~~~lean file=geometry/Receipts.lean
import Lines
import Capacity
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset

def labels (A : Finset V) : Finset (Axis × V) :=
  (univ ×ˢ rim A).filter (fun e => ahead e.1 e.2 ∈ A)

def unitCost (A : Finset V) (d : Axis) (x : V) : ℕ :=
  if decide (ahead d x ∈ A) then 1 else 0

theorem cost_all (A : Finset V) :
    (labels A).card =
    ∑ x ∈ rim A, (unitCost A 0 x + unitCost A 1 x + unitCost A 2 x) := by
  unfold labels
  rw [card_eq_sum_ones,sum_filter,sum_product,sum_comm]
  apply sum_congr rfl
  intro x _
  rw [show (univ : Finset Axis) = {0,1,2} by decide, sum_insert (by decide),
    sum_insert (by decide),sum_singleton]
  simp only [unitCost,decide_eq_true_eq,add_assoc]

theorem local_sum (A : Finset V) (x : V) :
    2*(unitCost A 0 x + unitCost A 1 x + unitCost A 2 x) +
      (vote A 0 x + vote A 1 x + vote A 2 x) ≤ 6 := by
  rcases x with ⟨i,j,e⟩
  fin_cases e
  · let p := decide ((i,j,(1 : Fin 2)) ∈ A)
    let q := decide ((i,j-1,(1 : Fin 2)) ∈ A)
    let r := decide ((i-1,j,(1 : Fin 2)) ∈ A)
    change 2*((if p then 1 else 0)+(if r then 1 else 0)+(if q then 1 else 0))+
      ((if q != p then 1 else 0)+(if r != p then 1 else 0)+(if r != q then 1 else 0)) ≤ (6:ℕ)
    cases p <;> cases q <;> cases r <;> decide
  let p := decide ((i,j,(0 : Fin 2)) ∈ A)
  let q := decide ((i,j+1,(0 : Fin 2)) ∈ A)
  let r := decide ((i+1,j,(0 : Fin 2)) ∈ A)
  change 2*((if q then 1 else 0)+(if p then 1 else 0)+(if r then 1 else 0))+
    ((if p != q then 1 else 0)+(if p != r then 1 else 0)+(if q != r then 1 else 0)) ≤ (6:ℕ)
  cases p <;> cases q <;> cases r <;> decide

def widths (A : Finset V) := width A 0 + width A 1 + width A 2

theorem label_cost (A : Finset V) :
    (labels A).card + widths A ≤ 3*(rim A).card := by
  have h := sum_le_sum (s:=rim A)
    (f:=fun x => 2*(unitCost A 0 x + unitCost A 1 x + unitCost A 2 x) +
      (vote A 0 x + vote A 1 x + vote A 2 x))
    (g:=fun _ => 6) (fun x _ => local_sum A x)
  rw [sum_add_distrib,← Finset.mul_sum,← cost_all,sum_add_distrib,sum_add_distrib,
    cost,cost,cost,sum_const_nat (m:=6) (fun _ _ => rfl)] at h
  have a := axis_count A 0
  have b := axis_count A 1
  have c := axis_count A 2
  unfold widths
  omega

theorem squared (s : Strategy) (m : ℕ) :
    6*(burn s m).card ≤ (widths (burn s m))^2 := by
  obtain ⟨_,_,_,a⟩ := tight s m 0
  obtain ⟨_,_,_,b⟩ := tight s m 1
  obtain ⟨_,_,_,c⟩ := tight s m 2
  have nonneg (x y z : ℤ) : 0 ≤ penalty x y z := by
    unfold penalty
    nlinarith only [sq_nonneg (x-y),sq_nonneg (y-z),sq_nonneg (z-x)]
  have h := (le_add_of_nonneg_right (nonneg _ _ _)).trans (shape a b c)
  unfold widths
  exact_mod_cast h

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Rows.lean**

~~~~lean file=geometry/Rows.lean
import SplitProof
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset
variable {A : Finset V} {s : Strategy} {m k : ℕ} {x y : V}

abbrev Axis := Fin 3

def coord (d : Axis) (x : V) : ℤ :=
  if d=0 then x.1 else if d=1 then x.2.1 else x.1+x.2.1+x.2.2.val

def orderOn (d : Axis) (x : V) : ℤ :=
  2*(if d=0 then x.2.1 else x.1) + x.2.2.val

theorem zero (d : Axis) : coord d origin = 0 := by fin_cases d <;> decide

theorem little (d : Axis) (h : y ∈ nbrs x) :
    coord d x - 1 ≤ coord d y ∧ coord d y ≤ coord d x + 1 := by
  rcases x with ⟨i,j,e⟩
  fin_cases d <;> fin_cases e <;> simp [nbrs,coord] at h ⊢ <;>
    rcases h with rfl|rfl|rfl <;> simp <;> omega

def row (A : Finset V) (d : Axis) (z : ℤ) := A.filter (fun x => coord d x = z)

theorem segment (d : Axis) (h : x ∈ burn s m) (z : ℤ)
    (between : coord d x ≤ z ∧ z ≤ 0 ∨ 0 ≤ z ∧ z ≤ coord d x) :
    z ∈ (burn s m).image (coord d) := by
  induction m generalizing x with
  | zero =>
    have eq : x = origin := mem_singleton.mp h
    rw [eq,zero] at between
    exact mem_image.mpr ⟨origin,origin_burn s 0,by rw [zero]; omega⟩
  | succ m ih =>
    by_cases same : coord d x = z
    · exact mem_image.mpr ⟨x,h,same⟩
    apply image_mono (coord d) (burn_mono s (Nat.le_succ m))
    rw [burn_step] at h
    rcases mem_union.mp h with old|new
    · exact ih old between
    obtain ⟨y,hy,f⟩ := mem_biUnion.mp (mem_sdiff.mp new).1
    have := little d f
    exact ih hy (by omega)

def Strip (A : Finset V) (d : Axis) (lo : ℤ) (b : ℕ) : Prop :=
  ∀ x ∈ A, lo ≤ coord d x ∧ coord d x < lo + b

theorem tight (s : Strategy) (m : ℕ) (d : Axis) :
    let k := ((burn s m).image (coord d)).card
    ∃ a, a ≤ 0 ∧ 0 < a + (k:ℤ) ∧ Strip (burn s m) d a k := by
  intro k
  have ne : (burn s m).Nonempty := ⟨origin,origin_burn s m⟩
  obtain ⟨p,hp,lo⟩ := exists_min_image _ (coord d) ne
  obtain ⟨q,hq,hi⟩ := exists_max_image _ (coord d) ne
  have sub : Icc (coord d p) (coord d q) ⊆ (burn s m).image (coord d) := by
    intro z h
    obtain ⟨a,b⟩ := mem_Icc.mp h
    rcases le_total z 0 with e|e
    · exact segment d hp z (.inl ⟨a,e⟩)
    exact segment d hq z (.inr ⟨e,b⟩)
  have size := card_le_card sub
  rw [Int.card_Icc] at size
  have bil : (coord d q + 1 - coord d p).toNat ≤ k := size
  have use : Strip (burn s m) d (coord d p) k := by
    intro x h
    have w := hi x h
    exact ⟨lo x h,by omega⟩
  have at0 := use origin (origin_burn s m)
  rw [zero] at at0
  exact ⟨_,at0.1,at0.2,use⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Threshold.lean**

~~~~lean file=geometry/Threshold.lean
import OuterBonus
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Load
open Finset Front Deadlines Checker
variable {p : ℕ → Point} {z : FiniteMoves.State} {moves : List FiniteMoves.Vertex}

theorem test4456 (A : Finset V) :
    screen 201 4456 205 A = true ↔
      ∃ p n, Contained (play p n) ∧ burn p n = A :=
  (screen_eq sites4456 (fun _ _ => unconditional201) A).trans (exact_set A)

theorem test27559 (test : Absent 500 37) (A : Finset V) :
    screen 501 27559 505 A = true ↔
      ∃ p n, Contained (play p n) ∧ burn p n = A :=
  (screen_eq (fun s => sites27559 s test) (fun _ _ => guards501 test) A).trans (exact_set A)

theorem legal4456 (leg : Bridge.Legal p) :
    ∃ F : Finset Point, 4456 ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p 205 :=
  Bridge.schedule_size (n:=205) leg (sites4456 _)

theorem legal27559 (test : Absent 500 37) (leg : Bridge.Legal p) :
    ∃ F : Finset Point, 27559 ≤ F.card ∧ ∀ u ∈ F, u ∈ infected p 505 :=
  Bridge.schedule_size (n:=505) leg (sites27559 _ test)

theorem list4456 (enough : 205 ≤ moves.length)
    (ok : FiniteMoves.play (0,0) moves = some z) : 4456 ≤ z.infected.card :=
  FiniteMoves.population sites4456 enough ok

theorem list27559 (test : Absent 500 37) (enough : 505 ≤ moves.length)
    (ok : FiniteMoves.play (0,0) moves = some z) : 27559 ≤ z.infected.card :=
  FiniteMoves.population (fun s => sites27559 s test) enough ok

end Bio.hexagonal_grid_firefighter_one_per_turn.Load
~~~~

**Thrift.lean**

~~~~lean file=geometry/Thrift.lean
import Detector
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset Deadlines Front
variable {A : Finset V} {s : Strategy} {m K : ℕ} {v : V}

theorem always (stop : Contained (play s m)) (t : ℕ) :
    ball (burn s m) t = burn s t ∧ (due (burn s m) t).card ≤ t := by
  have bound := Nat.le_add_left t m
  have eq := freeze stop (Nat.le_add_right m t)
  exact ⟨by simpa only [eq] using inside_game s bound,by simpa only [eq] using necessary s bound⟩

theorem final_debt (s : Strategy) (m : ℕ) :
    due (burn s m) (m+1) = rim (burn s m) := by
  rw [due,inside_game s (le_refl m)]
  rfl

theorem due_rim (o : origin ∈ A) (t : ℕ) : due A t ⊆ rim A := by
  intro x h
  cases t with
  | zero => exact (notMem_empty _ h).elim
  | succ t =>
    obtain ⟨e,u⟩ := mem_sdiff.mp h
    obtain ⟨y,w,z⟩ := mem_biUnion.mp e
    exact mem_rim.mpr ⟨u,y,inner o t w,z⟩

theorem early_slot (A F : Finset V) (v : V) (hv : v ∈ F) : (before A F v).card < F.card := by
  apply card_lt_card
  have sub : before A F v ⊆ F := fun _ h => (predecessor.mp h).1
  exact (ssubset_iff_of_subset sub).mpr ⟨v,hv,not_self A F v⟩

/-- The same burnt sets at every date, with exactly the exposed guards,
    all installed by date R and no new guard after R. -/
theorem compact (stop : Contained (play s m)) :
    let A := burn s m
    ∃ q : Strategy, Contained (play q m) ∧ (∀ t, burn q t = burn s t) ∧
      (∀ t, walls q t ⊆ rim A) ∧ walls q (rim A).card = rim A := by
  intro A
  have o : origin ∈ A := origin_burn s m
  obtain ⟨q,only,pick⟩ := queue (burn s m) (m+1)
  rw [final_debt] at only pick
  have paid (v : V) (h : v ∈ rim A) (b : ℕ) (good : burn q b ⊆ A)
      (le : (before A (rim A) v).card ≤ b) : v ∈ walls q (b+1) := by
    let j := (before A (rim A) v).card
    have free : v ∉ burn q j := fun x => (mem_rim.mp h).1 (good (burn_mono q le x))
    apply walls_mono q (show j+1 ≤ b+1 from Nat.succ_le_succ le)
    rw [wall_step,pick v h j rfl,if_neg free]
    exact mem_insert_self _ _
  have guards (t : ℕ) : walls q t ⊆ rim A := by
    induction t with
    | zero => exact empty_subset _
    | succ t ih =>
      rw [wall_step]
      split
      · exact ih
      next h =>
        exact insert_subset ((only t).resolve_left (fun e => h (e.symm ▸ origin_burn q t))) ih
  have desired (t : ℕ) : burn q t = ball A t := by
    induction t with
    | zero => rfl
    | succ t ih =>
      have core : burn q t ⊆ A := ih.symm ▸ inner o t
      have all : due A (t+1) ⊆ walls q (t+1) := by
        intro v h
        have idx := slot_bound (n:=m+1) h (always stop (t+1)).2
        change (before (burn s m) (due (burn s m) (m+1)) v).card < t+1 at idx
        rw [final_debt] at idx
        exact paid v (due_rim o _ h) t core (Nat.le_of_lt_succ idx)
      rw [burn_step,ih,ball]
      ext v
      simp only [mem_union,mem_inter,mem_sdiff]
      constructor
      · rintro (x|⟨x,g⟩)
        · exact .inl x
        exact .inr ⟨x,Classical.byContradiction fun h => g (all (mem_sdiff.mpr ⟨x,h⟩))⟩
      rintro (x|⟨x,h⟩)
      · exact .inl x
      exact .inr ⟨x,fun z => (mem_rim.mp (guards _ z)).1 h⟩
  have same (t : ℕ) : burn q t = burn s t := (desired t).trans (always stop t).1
  have last : walls q (rim A).card = rim A := by
    apply Subset.antisymm (guards _)
    intro v e
    have lt := early_slot A (rim A) v e
    let j := (before A (rim A) v).card
    exact walls_mono q lt (paid v e j (by rw [desired j]; exact inner o _) le_rfl)
  refine ⟨q,?_,same,guards,last⟩
  have le : (rim A).card ≤ m := (card_le_card (rim_walls stop)).trans (walls_card s m)
  intro u h v adj
  change u ∈ burn q m at h
  rw [same] at h
  change v ∈ burn q m ∨ v ∈ walls q m
  rw [same]
  by_cases w : v ∈ burn s m
  · exact .inl w
  exact .inr (walls_mono q le (by rw [last]; exact mem_rim.mpr ⟨w,u,h,adj⟩))

theorem budget (K : ℕ) : allowed K = true ↔
    ∃ q : Strategy, Contained (play q (limit K)) ∧
      (walls q K).card ≤ K ∧ ∀ t, walls q t ⊆ walls q K := by
  rw [detection]
  constructor
  · rintro ⟨s,m,stop,bound⟩
    obtain ⟨q,k,eq,sub,end'⟩ := compact stop
    refine ⟨q,(soon k (by rw [eq];exact bound)).1,walls_card _ _,?_⟩
    intro t
    apply (sub t).trans
    have z := walls_mono q bound
    rw [end'] at z
    exact z
  rintro ⟨q,k,b,u⟩
  exact ⟨q,_,k,(card_le_card ((rim_walls k).trans (u _))).trans b⟩

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~

**Trails.lean**

~~~~lean file=geometry/Trails.lean
import Receipts
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset Deadlines
variable {A : Finset V} {x y v : V} {j t : ℕ}

def Link (A : Finset V) (d : Axis) (b : V) (t : ℕ) (v : V) : Prop :=
   ∃ x j, x ∈ ball A j ∧ Foot A d b x ∧ (j:ℤ)+gap d x v ≤ t

/-- A shortest path uses at least t+3 distinct segments, counting the
    three row families. A label records a row family and a lower end. -/
theorem segments (o : origin ∈ A) (hit : v ∈ ball A t)
    (first : ∀ j < t, v ∉ ball A j) :
    ∃ U : Finset (Axis × V), U ⊆ labels A ∧ t+3 ≤ U.card ∧
      ∀ e ∈ U, Link A e.1 e.2 t v := by
  induction t generalizing v with
  | zero =>
    rw [show v = origin from mem_singleton.mp hit] at *
    choose f mem foot using foot_exists o
    let g : Axis → Axis × V := fun d => (d, f d)
    have inj : Function.Injective g := fun _ _ e => congrArg Prod.fst e
    refine ⟨univ.image g,?_,?_,?_⟩
    · intro u e
      obtain ⟨d,_,rfl⟩ := mem_image.mp e
      exact mem_filter.mpr ⟨mem_product.mpr ⟨mem_univ _,mem d⟩,entered (foot d)⟩
    · rw [card_image_of_injective _ inj]
      decide
    intro u e
    obtain ⟨d,_,rfl⟩ := mem_image.mp e
    exact ⟨_,0,mem_singleton_self _,foot d,by simp [gap]⟩
  | succ t ih =>
    have fresh := first t (by omega)
    rw [ball] at hit
    obtain ⟨fromOld,inA⟩ := mem_inter.mp ((mem_union.mp hit).resolve_left fresh)
    obtain ⟨y,old,adj⟩ := mem_biUnion.mp fromOld
    have last (j : ℕ) (h : j < t) : y ∉ ball A j := by
      intro early
      apply first (j+1) (by omega)
      rw [ball]
      exact mem_union_right _ (mem_inter.mpr ⟨mem_biUnion.mpr ⟨y,early,adj⟩,inA⟩)
    obtain ⟨U,sub,big,links⟩ := ih old last
    obtain ⟨d,flat'⟩ := flat adj
    obtain ⟨b,hb,fv⟩ := foot_exists inA d
    have unused : (d,b) ∉ U := by
      intro used
      obtain ⟨x,j,hx,fx,short⟩ := links (d,b) used
      change Foot A d b x at fx
      change (j:ℤ)+gap d x y ≤ t at short
      unfold gap at short
      have len : gap d x v ≤ ((t-j:ℕ):ℤ) := by unfold gap;omega
      have passed := walk_line fx fv hx len
      rw [Nat.add_sub_of_le (by omega : j ≤ t)] at passed
      exact fresh passed
    refine ⟨insert (d,b) U,insert_subset (mem_filter.mpr ⟨mem_product.mpr ⟨mem_univ _,hb⟩,entered fv⟩) sub,?_,?_⟩
    · rw [card_insert_of_notMem unused]
      omega
    intro e he
    rcases mem_insert.mp he with rfl|prev
    · exact ⟨v,t+1,by rw [ball]; exact mem_union_right _ (mem_inter.mpr ⟨fromOld,inA⟩),
        fv,by simp [gap]⟩
    obtain ⟨x,j,hx,fx,short⟩ := links e prev
    refine ⟨x,j,hx,fx,?_⟩
    have := slope adj e.1
    unfold gap at short ⊢
    omega

theorem radius (o : origin ∈ A) (hit : v ∈ ball A t) :
    v ∈ ball A (3*(rim A).card-widths A-3) := by
  classical
  have ex : ∃ j, v ∈ ball A j := ⟨t,hit⟩
  have early := Nat.find_spec ex
  obtain ⟨U,sub,big,_⟩ := segments o early (fun _ h => Nat.find_min ex h)
  have size := card_le_card sub
  have z := label_cost A
  exact balls A (by omega : Nat.find ex ≤ 3*(rim A).card-widths A-3) early

end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
~~~~
