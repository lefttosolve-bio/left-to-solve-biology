# One firefighter on the honeycomb requires at least 542 guards

Partial Lean result for [hexagonal-grid-firefighter-one-per-turn](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn) by jamesl34j with Codex GPT-6.

**Any successful strategy requires at least 542 different guards. Every strategy has at least 29,090 burning sites by the end of turn 542.** The proofs apply to arbitrary play and include guards placed in advance. A strategy that eventually wins with at most $K$ distinct protections must already have contained the fire by turn $3K-425$. Whether any finite number of turns suffices remains open.

These improve the 446 guards, 20,366 by turn 446 and $3K-352$ in [Desk 21764](https://github.com/jamesl34j/left-to-solve-biology/blob/6ab1bf4344a6ed02cea091737e3f75afeb2db6e5/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-6.md), following the 230, 6,333 by date 229 and $3K-197$ results in [retiredrats #1367](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1367). The counts of burning sites are at different dates. This note uses the verified opening estimates of that work, including its kernel computations. No unverified enumeration enters these three conclusions.

## Statements and conventions

Use [gabriellignelli #81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81) as in [#1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281) and [#1373](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1373). Vertices are pairs of integers with a color 0 or 1. Vertex $(i,j,0)$ is adjacent to $(i,j,1)$, $(i-1,j,1)$ and $(i,j-1,1)$. Only $(0,0,0)$ burns initially. Each turn, protect at most one site and then let fire spread from all burning sites to all unprotected neighbors. An illegal or redundant request adds no protection. The state is contained once every neighbor of a burning vertex has burned or is protected.

Write $C_t$ for all sites burning after $t$ turns, $R$ for the number of exterior neighbors of the final burnt set including any in holes, and $G_j$ for the guards already exposed by turn $j$. Put $F_{18}=\sum_{j=1}^{18}(j-|G_j|)$. All Lean names below are relative to `Bio.hexagonal_grid_firefighter_one_per_turn`.

| Scope | Bound | Lean theorem |
| --- | --- | --- |
| Containment at date $m$ | $542\le R\le m$ | `Align.guards542`, `Align.date542` and the existing rim bound |
| Any strategy | $29090+F_{18}\le \lvert C_{542}\rvert$ | `Align.surplus29090`, `Align.sites29090` |
| Eventual containment with $R\le K$ | The very same strategy has contained by $3K-425$ with the same burnt set | `Geom.horizon425` |

Credit also to thatoneguy006 for the deadline approach (Desk 1722, 1732), TheBeems [#346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346) and drdedge [#1241](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1241) for the occupied segment method. The question is Conjecture 5 of [Gavenčiak, Kratochvíl and Prałat](https://arxiv.org/abs/1305.7076).

The stronger bound comes from tracking how the six directions of spread depend on one another. At the first date with fewer than three moving directions, exactly two adjoining directions have to move. As long as the count stays at two, the same pair must keep moving. These restrictions and the time needed for a direction to restart make it impossible to close the last front on the previous budget.

The first part of the argument works on a representative satisfying the opening hypotheses of the earlier proof. The final statements above transfer to arbitrary strategies. The first split timing statement below is specifically for the representative.

## Charging the isolated front at the first split

Use the notation and hypotheses of the first split argument in #1367 and #21764. A date is the state **before** the following turn. Use circular order $(a,b,-c,-a,-b,c)$, with the split on turn $t+1$ advancing $a,b,-a$. Let $V,N,U$ be the most recent stationary turns through $t$ for $b,-a,a$, with zero allowed. The earlier proof gives $V<N<U$. Write $h_i$ for an individual maximum, $H=\sum_i h_i$, $w_i=h_i+h_{-i}$, $q(r)=H(r)-3r$, $Q(r)=H(r)-2r$, and $Z_i=2Q(t)-w_i(t)+1$.

## The middle restart

At the split the maximum in direction $-a$ advances without either of its neighbours advancing. Retain its entire front together with one or both of the other fronts. The union has cardinality at most the sum of the two retained pieces. Write $M_i$ for the maximum in lattice coordinates, $P_i$ for the coordinate paid at the last stationary turn, and $\beta_i$ for the sign bit. All maxima below refer to date $t$ unless otherwise marked. The projection of the adjacent pair on the $c$ axis, the one-sided capacity for a single adjacent direction, and the isolated capacity give these additional inequalities in `joint_accounts39`.

$$
\begin{aligned}
 M_a+M_b+2M_{-a}+1&\le t+M_{-c}+\beta_{-a},\\
 h_b+2M_{-a}+M_c+P_a+1&\le t+M_a+M_{-c}+\beta_{-a},\\
 h_a+2M_{-a}+P_b+1&\le t+M_b+\beta_{-a}.
\end{aligned}
$$

Here is the useful improvement at the middle restart. At $N$, the pointwise identity for the corner gives $h_{-c}(N)\le h_b(N)+2P_{-a}$. Since $b$ advances without interruption, this inequality still holds at $U$. One may also use the older rounded estimate $h_{-c}(U)\le h_b(U)+h_{-a}(N)+\beta_b$. Add the second new inequality to the older bound $M_a+M_b+M_{-b}+P_{-a}+1\le t$. Doubling this sum and using both versions of the corner bound gives

$$
                   q(U)\le N+1.
$$

This argument is `middle_angle39` and `middle_time39`. The verified prefix estimate from #1367 and $U\ge19$ give $q(U)\ge18$, so $N\ge17$. In particular $q(N)\ge18$, and the width estimate at 17 applies to $N$ too.

## The first split is later

The two earliest dates remaining in #1367 can now be ruled out. Use $q(N)\ge18$ and $H(N)+w_a(N)-4N\ge18$ in the linear front bounds. Retain the parity of each advancing height through the identity
$$
    2M_i(t)=h_i(t)+(2\beta_i-1)(t\bmod 2).
$$

* At $t=38$ the bounds give $2P_a=17$, impossible for an integer coordinate.
* At $t=39$ they give $18\le N\le19$, $h_{-a}(N)=1$, and $17\le2P_a\le19$. Continuous advance of $-a$ after $N$ and parity at $t$ force $N=19$, and $P_a=9$. Substitution gives $h_a(t)=36$, of the wrong parity for an advance.

Thus on the representatives satisfying the prefix estimate the first split cannot occur before turn 41. See `time40` and `first40`.

## A restriction at turn N

Suppose $N>17$, $q(N)=18$, and $h_{-c}(t)\ge t-1$. Since $q$ has not increased since date 17, turn $N$ advances exactly three directions. One of them is $b$ by the restart order. Another must be $a$, since $-a$ is stationary and the turn is before the first split. The third is $-c$. Indeed, missing at $N$ would cost at least two steps by $t$ because a direction that advances has its current height congruent to the current date modulo two.

Project the $a,b$ pair as before and bound the remaining front by its one-sided capacity. Combining the result with the paid coordinate at $U$ gives

$$
 2h_a(N)+h_{-c}(N)+h_{-b}(N)+2\beta_a
    \le 2N+3+2P_a.
$$

For the rounding in `rotate_cap41`, add $h_a(N)\le2M_a(N-1)+2-\beta_a$ and $h_a(N)\le2P_a+1-\beta_a$. The doubled height on the left is even. This saves one unit on the right.

## Projections and the first sparse date

The linear combinations in `prices40` use the old and new front bounds, motion at full speed along the three final runs, corner inequalities in lattice coordinates, and the monotonicity of the pre-split reserves. The following estimates hold without the prefix hypothesis.

$$
\begin{aligned}
Q(t)&\ge 3q(U)+q(N)+2,\\
3Z_a&\ge 9q(U)+5q(N)+9,\\
3Z_b&\ge 16q(N)+9,\\
2Z_c&\ge 10q(N)+7,\\
2(t-U)&\ge H(N)+w_b(N)-4N.
\end{aligned}
$$

With the prefix estimate, the last line gives $t-U\ge9$, so $q(t)\ge27$ and $Q(t)\ge74$. For the remaining projections, take the four possibilities $N\le17$, $q(N)\ge19$, $h_{-c}(t)\le t-2$, or the consecutive triple bound above. When a bound falls between integers, use that $Z_a$ is odd and $t-h_{-a}(t)$ is even. In particular, split the last deficit at 12 or 14 in the first case and 14 or 16 in the third. This gives $Z_a\ge91$, $Z_b\ge99$, $Z_c\ge94$, and

$$
                  2Z_i+3q(t)\ge273\quad\text{for every axis }i.
$$

Let $n+1$ be the first turn with fewer than three advances. The `priced_delay` argument from #21764 uses the adjacent-pair expression $3Z_d+h_{-i}(t)+h_{-j}(t)+t-h_d(t)$, where $d$ is the other neighbour of $i$, and the distance-two expression $2Z_d+q(t)$. The new estimates give at least 295 for the former, and at least 400 after adding $3q(t)$. Apply `priced_delay` first to the constant 100 and then to $135-q(t)$. Thus

$$
             n\ge100,\qquad n+q(t)\ge135.
$$

The estimates are proved with ordinary kernel-checked Lean deductions. Small numerical linear programs guided the choice of inequalities and case divisions. The verification of the new estimates has no dependency on an external solver or any new exhaustive prefix search.

## Why the first sparse pair must be adjacent

Here and below a date $r$ is the position after turn $r$. The active directions are the ones whose height increases on turn $r+1$. Write $h_i$ for the six heights, $H=\sum_i h_i$, $w_i=h_i+h_{-i}$, $q(r)=H(r)-3r$ and $Q(r)=H(r)-2r$. A date is *sparse* if fewer than three directions advance.

The theorem `first_adjacent39` is independent of any prefix search or normalization. For **every** strategy, at the first sparse date there are exactly two moving directions and they are neighbors on the six-direction cycle. The following quantity controls how the pair can change. With $\ell,r'$ the two neighbors of $i$, put

$$
T_i(r)=Q(r)+h_i(r)-h_\ell(r)-h_{r'}(r).
$$

Equivalently, add twice the height at $i$ to the heights in the three directions neither equal nor adjacent to $i$, then subtract $2r$. In particular $T_i$ cannot decrease while $i$ moves.

On a date with at least three movers, $T_i$ can decrease only if exactly three move and these include both neighbors of the stationary $i$. There are two cases.

* For the split pattern with active directions $a,b,-a$, write $c$ for the other neighbor of $a$ and $i=-c$. Temporarily denote heights in directions $a,b,-a,-b,c,i$ by $a,b,d,e,c,g$. Projecting the adjacent pair onto the silent axis and bounding the isolated front gives $a+b+2d-g\le 2r+1$. Twice this inequality plus $2b-a+e+c\le 2r+1$ from the earlier split accounts gives $4q(r)\le3T_i(r)+3$.
* For the alternating triple the third mover is $-i$. Charge this mover separately and bound each of the two isolated neighboring fronts. This gives $h_\ell+h_{r'}\le r+h_i$, hence $T_i(r)\ge q(r)$.

At date 1, $q\ge2$ and every $T_i\ge1$. Until the first sparse date $q$ cannot decrease. Each possible drop in $T_i$ is at most one and requires $T_i\ge2$. Thus all six quantities remain positive through the first sparse date.

Write $B_i$ for the sum of the ordinary coordinate maxima at the three directions neither equal nor adjacent to $i$. The inequality $h_i+B_i+1\le r$ implies $T_i\le0$. As in the earlier proof, a nonadjacent pair would force this inequality at the older mover's last idle turn. Nonnegative coordinate maxima exclude the inequality at turn zero. At the first sparse date $H\ge3r$ already excludes zero or one mover. This proves `first_adjacent39`.

The same test continues to work while $q$ stays above a threshold. On an adjacent pair, $T_i$ can drop only on one of the two transverse directions, and by at most one. Projection gives $w_i\ge Q-1$. The corner inequalities give $2T_i\ge H+w_i-4r-2$, whence $T_i\ge q-1$. Consequently if $q\ge3$ on dates from 2 to $t-1$, then $h_i(r)+B_i(r)+1>r$ for every direction and every $r\le t$ (`maintained39`).

## From the first sparse date to the last run

Write $n$ for the first sparse date. Assume the hypotheses of `Opening40` with parameter $B$. These include $n\ge99$, $Q(n)\ge B$, and bounds on the axis costs $Z_i(t)=2Q(t)-w_i(t)+1$ at a date $t\le n$ no later than the first split. The two required bounds are $2Z_i(t)\ge B+2$ and $2Z_i(t)+3q(n)\ge2B$.

One consequence of restart accounting is useful independently. If at least two directions advance on each date from $n$ to $y-1$, then every mover at a sparse date $y\le Q(n)$ has advanced throughout that interval. Indeed, suppose it missed a turn. At its first sparse appearance after that miss, say $z$, let $p$ be its most recent idle turn. All dates from $p$ to $z-1$ have at least three movers. Then $Q(z)\ge Q(n)+z-p$, while the restart bound gives $Q(z)+p+1\le2z$. This forces $z>Q(n)$. In particular, a direction $c$ idle at date $n$ satisfies, for $v>Q(n)$ with at least two movers throughout $[n,v)$,

$$
h_c(v)-h_c(n)\le Q(v)-Q(n)+v-Q(n)-1 .
$$

Now suppose $m$ is the first date with a single mover $d$. Use the previous extraction of $u$, the last idle turn of $d$ before $m$, and $v$, the first sparse date from $u$ onward. At $v$ the movers are $d,j$. Write $p$ for the last idle turn of $j$ through $v$ and set $L=Q(v)+u-v$. The lag test at $u$ forces $n<u$. Then $L\ge Q(u)\ge Q(n)\ge B$ and $L+p+1\le v$.

Our target is $v+L+Q(v)\ge4B$. It holds immediately for $v\ge2B$. Otherwise $p\le B-2$. The test `maintained39` still holds through the earlier of $u$ and $B-2$, since after $n$ we have $q(r)\ge B-r$ until the first single mover. Thus $u\ge B-1$. The pair at $v$ must be adjacent, since otherwise the lag test would already hold at $p$. In fact $p\le n$. Otherwise every date from $p$ through $B-2$ must have three or more movers by the preceding continuity argument. This gives $L\ge B+(B-1-p)$, contradicting $v<2B$.

Write $c$ for the other neighbor of $j$ besides $d$. The capacity and lag bounds on the later pair give

$$
2L+w_j(v)\le2v+1,\quad
L+w_j(v)+w_d(v)\le2v,\quad
L+h_j(v)+\operatorname{bonus}(j)\le h_d(v)+h_c(v)+1.
$$

At $n$ the companion of $j$ is either $c$ or $d$. Let $x$ be the later of the two restart dates at $n$, plus $q(n)$. The sparse-pair certificate from the earlier proof gives $x\ge Z_i(t)$ for some axis $i$, so $2x\ge B+2$ and $2x+3q(n)\ge2B$. The older mover has height at least $x+1$. The heights of its two neighbors sum to at least $2x$. Keeping the parity term from both active endpoints is what gives this bound.

* If $j$ is older, $v\ge2L+x-n$ and $Q(v)-L+1\ge T_j(v)\ge T_j(n)\ge q(n)+x+1-n$.
* If the older mover is $c$, then $h_j(n)+h_{-d}(n)\ge2x$. Together with $h_c(v)\le v$ this gives $w_d(v)\ge L+2x-n-1$ and $w_j(v)\ge v+2x-2n$.
* If the older mover is $d$, then $c$ is idle at $n$. Apply the displayed growth estimate for $c$ and the corner bound $h_c(n)\le h_j(n)+h_{-d}(n)+\operatorname{bonus}(j)$. This gives $w_d(v)\ge L+2Q(n)-n-Q(v)$ and again $w_j(v)\ge v+2x-2n$.

In each case substitution gives $v+L+Q(v)\ge4B$ (`cost40`). Since $m\ge u+Q(m)+1$ and $Q(m)\ge Q(v)$, we obtain $m+Q(m)\ge4B+1$. The final boundary must therefore have at least $4B+2$ sites.

## Why consecutive sparse dates improve the count

Through date $3B+1$, either there has been no sparse date or $Q\ge B$. The latter follows because after the first single mover $H(r)-r\ge4B+1$ persists over this range. In the former case the previously verified opening gives $Q(r)\ge r+18$ from date 99 onward.

The stronger count uses a second unconditional result, `fixed_interval40`. If the first sparse date is followed by an interval with exactly two movers on each date, the moving pair is fixed throughout the interval.

Indeed, while a direction moves its $T_i$ cannot decrease. Suppose the pair were to change between consecutive dates. A new mover just missed a turn, so the restart bound on the other mover gives the full lag inequality there. If that other mover belonged to the preceding pair, this contradicts its positive $T_i$. If both movers are new, the two restart dates coincide with the current date and the joint charge requires $Q<0$, impossible.

For $B=135$, consider any date $r$ in $[118,405]$. If $Q(r)>135$ the usual quota gives at least 69 fresh burnt sites. If $Q(r)=135$, at least one sparse date must already have occurred, since a three-mover prefix gives $Q(r)\ge r+18$. There has been no single mover yet, since then $H(r)-r\ge541$ would force $Q(r)>135$. Every date from the first sparse date through $r-1$ must therefore have had exactly two movers. They are adjacent by the two unconditional results above. Their heights had even sum at $r-1$ and still have even sum at $r$. Keeping both endpoints in the demand estimate gives $2\,\mathrm{need}(r)\ge Q(r)+2$, again enough for 69 new sites.

The early total through date 117 is at least $4458+F_{18}$. The next turn contributes at least 68 new sites. After 288 further turns with at least 69 new sites each, date 406 has $Q\ge135$, so the next 136 turns contribute at least $68,68,67,67,\ldots,1,1$. The same representative arguments for final boundaries and for fixed dates transfer the results to arbitrary strategies. In particular,

$$
|C_{542}|\ge 4458+68+288\cdot69+68\cdot69+F_{18}=29090+F_{18}.
$$

## A variable saving in the simulation length

In fact for any $d$ satisfying both $542\le 3K-d$ and

$$
d^2 < 18K+171279+6F_{18},
$$

the same strategy is guaranteed to have contained by $3K-d$ if it ever wins with boundary at most $K$ (Geom.horizon_gap). The constant 425 always works because $K\ge542$.

To see the estimate, suppose $T=3K-d$ is still live. Each step through $T$ must have grown the fire. At least $29090+F_{18}+T-542$ sites therefore burn in the final set. If $w$ is the final sum of widths, the geometric time estimate in Linear gives $w+3\le d$. The area bound in Receipts gives $6\lvert C_{\rm final}\rvert\le w^2$. Combining these, the terms linear in $d$ cancel, leaving the reverse weak inequality to the displayed strict bound.

## Reproduction

Use Lean and Mathlib v4.33.1. Follow [Desk 21764](https://github.com/jamesl34j/left-to-solve-biology/blob/6ab1bf4344a6ed02cea091737e3f75afeb2db6e5/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-6.md) through FinalBounds39 and the pinned dependencies of [retiredrats #1367](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/9b41cefb009f79c52fa37803c4f3fb5c29852785/notes/hexagonal-grid-firefighter-one-per-turn/retiredrats-1.md) including Linear, Levels18, Window and Alternatives. The optional conditional hypotheses of LaunchPair39, Dual39 and Harvest39 are unused. Save the Lean blocks below in order under the indicated filenames. With those dependencies and this directory on LEAN_PATH run the following for each name X.

    lean -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true -o X.olean X.lean

Stop at any nonzero exit and inspect the axiom reports. Only propext, Classical.choice and Quot.sound are used. Results40 gives the bounds for arbitrary strategies. Time40 gives the first split date estimate and Scope40 the time horizon.

## Joint39.lean

```lean
import Window

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {n t r u v : ℕ} {a b c d i j k : D}

theorem joint_bound39 (s : Strategy) (t : ℕ) (S T : Finset D) :
    ((front s t (S ∪ T)).card : ℤ) ≤ (front s t S).card + (front s t T).card := by
  have sub : front s t (S ∪ T) ⊆ front s t S ∪ front s t T := by
    intro p hp
    obtain ⟨m,a,ma,h⟩ := mem_filter.mp hp
    exact (mem_union.mp ma).elim
      (fun e => mem_union_left _ (mem_filter.mpr ⟨m,a,e,h⟩))
      (fun e => mem_union_right _ (mem_filter.mpr ⟨m,a,e,h⟩))
  exact_mod_cast le_trans (card_le_card sub) (card_union_le _ _)

/-- Retain the isolated front alongside either or both adjacent fronts. -/
theorem joint_accounts39 (p : pattern s t a b c) :
    M s t a + M s t b + 2*M s t (opp a) + 1 ≤
      t + M s t (opp c) + bonus (opp a) ∧
    H s t b + 2*M s t (opp a) + M s t c + paid s t a + 1 ≤
      t + M s t a + M s t (opp c) + bonus (opp a) ∧
    H s t a + 2*M s t (opp a) + paid s t b + 1 ≤
      t + M s t b + bonus (opp a) := by
  obtain ⟨q,r,f⟩ := pat_quiet p
  have ne : a ≠ b ∧ a ≠ opp a ∧ b ≠ opp a ∧ c ≠ a ∧ c ≠ b ∧
      opp c ≠ a ∧ opp c ≠ b := by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
  obtain ⟨ab,ak,bk,ca,cb,xa,xb⟩ := ne
  have cap : ((front s t {opp a}).card : ℤ) + M s t (opp a) ≤
      M s t (opp b) + M s t (opp c) + bonus (opp a) := by
    have rel : sides (opp a) (opp b) (opp c) := by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
    rcases rel with ⟨l,h⟩|⟨l,h⟩ <;> rw [l] at f ⊢ <;> rw [h] at r ⊢
    · exact single_capacity p.2.2.2.1 f r
    · have := single_capacity p.2.2.2.1 r f
      omega
  constructor
  · have full : front s t ({a,b} ∪ {opp a}) = front s t univ := by
      apply restricted (subset_univ _)
      intro i _ e
      simpa using p.2.2.2.2 i e
    have fee := joint_bound39 s t {a,b} {opp a}
    rw [full] at fee
    have front := need_bound s t
    unfold need at front
    rw [side_mass s t p.1] at front
    have ab' := proj_card s t p.1
    rw [stationary q,stationary r] at ab'
    omega
  constructor
  · have h := paid_need (c:=c) s t {a} ({b} ∪ {opp a}) (by simp [ca]) (by simp [xa])
      (by simp [ab.symm,ak.symm]) (by
        intro i e
        rcases p.2.2.2.2 i e with w|w|w <;> simp [w])
    have fee := joint_bound39 s t {b} {opp a}
    have rev : sides b a (opp c) := by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
    have op := open_side rev p.2.2.1 p.2.1 r
    unfold need at h
    rw [side_mass s t p.1] at h
    simp [mass] at h
    simp at fee
    omega
  · have h := paid_need (c:=c) s t {b} ({a} ∪ {opp a}) (by simp [cb]) (by simp [xb])
      (by simp [ab,bk.symm]) (by
        intro i e
        rcases p.2.2.2.2 i e with w|w|w <;> simp [w])
    have fee := joint_bound39 s t {a} {opp a}
    have op := open_side p.1 p.2.1 p.2.2.1 q
    unfold need at h
    rw [side_mass s t p.1] at h
    simp [mass] at h
    simp at fee
    omega

theorem joint_heights39 (p : pattern s t a b c) :
    H s t a + H s t b + 2*H s t (opp a) ≤ 2*(t:ℤ) + H s t (opp c) + bonus a ∧
    2*H s t b + 2*H s t (opp a) + H s t c + baseH s t a ≤
      2*(t:ℤ) + H s t a + H s t (opp c) + 1 + 2*bonus a ∧
    2*H s t a + 2*H s t (opp a) + baseH s t b ≤ 2*(t:ℤ) + H s t b := by
  obtain ⟨z₁,z₂,z₃⟩ := joint_accounts39 p
  obtain ⟨b₁,c₁,a₂,b₂,c₂,ha⟩ := sign_pattern p.1
  have h₁ := active_mass p.2.1
  have h₂ := active_mass p.2.2.1
  have h₃ := active_mass p.2.2.2.1
  have h₄ := lower_bill s t a
  have h₅ := lower_bill s t b
  have h₆ := bonus_upper s t c
  have h₇ : 2*M s t (opp c)-bonus (opp c) ≤ H s t (opp c) := short_step s t _
  rw [b₁] at h₂ h₅
  rw [c₁] at h₆
  rw [c₂] at h₇
  rw [a₂] at h₃ z₁ z₂ z₃
  rcases ha with ha|ha <;> rw [ha] at h₁ h₂ h₃ h₄ h₅ h₆ h₇ z₁ z₂ z₃ ⊢ <;>
    norm_num at h₁ h₂ h₃ <;> omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Middle39.lean

```lean
import Joint39

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {n t r u v : ℕ} {a b c d i j k : D}

/-- Keep the lattice coordinate in the corner inequality before rounding. -/
theorem sharp_corner39 (s : Strategy) (n : ℕ) (adj : sides a b c) :
    H s n (opp b) ≤ H s n (opp a) + 2*M s n c := by
  apply peak_le
  intro v e
  have rel : height (opp b) v = height (opp a) v + 2*value c v := by
    have h : opp b = left (opp a) ∧ opp c = right (opp a) ∨
        opp b = right (opp a) ∧ opp c = left (opp a) := by
      rcases adj with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
    rcases h with ⟨x,y⟩|⟨x,y⟩
    · rw [x,(adjacent_rel (opp a) v).1,← y,flip]
      omega
    rw [x,(adjacent_rel (opp a) v).2,← y,flip]
    omega
  rw [rel]
  have h : height (opp a) v ≤ H s n (opp a) := peak_lb _ e
  have w : value c v ≤ M s n c := peak_lb _ e
  omega

theorem middle_angle39 (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    H s (lastIdle s t a) (opp c) ≤ H s (lastIdle s t a) b + 2 * paid s t (opp a) := by
  have rel : sides (opp b) c (opp a) := by
    rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
  have z := sharp_corner39 s (lastIdle s t (opp a)) rel
  rw [(opp_facts b).2,(idle_bounds s t (opp a)).2.1] at z
  obtain ⟨x,y⟩ := run_order p prior
  have r := rate_from s (opp c) y.le
  have w := height_run (s:=s) (d:=b) y.le (fun k h l => (idle_bounds s t b).2.2 k (x.le.trans h)
      (l.trans_le (idle_bounds s t a).1))
  omega

/-- The last stationary turn of the isolated direction reaches q(U)−1. -/
theorem middle_time39 (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    surplusH s (lastIdle s t a) ≤ (lastIdle s t (opp a):ℤ) + 1 := by
  let u := lastIdle s t a
  obtain ⟨x,y⟩ := run_order p prior
  have ut := (idle_bounds s t a).1
  have b₀ := uninterrupted (x.trans y).le ut
  have d₀ := uninterrupted y.le ut
  have d₁ := idle_run s t (opp a)
  have a₁ : H s u a = baseH s t a := rfl
  have mA := (split_accounts p).1
  have mBD := (joint_accounts39 p).2.1
  have g₁ := middle_angle39 p prior
  have g₂ := through_b p prior
  have c₀ := height_mono s c ut
  have e₀ := height_mono s (opp b) ut
  have g₀ := rate_from s (opp c) ut
  have h₁ := active_mass p.2.2.1
  have h₂ := active_mass p.2.2.2.1
  have h₃ := lower_bill s t a
  have h₄ := bonus_upper s t c
  have h₅ := bonus_upper s t (opp b)
  have h₆ : 2*M s t (opp c) - bonus (opp c) ≤ H s t (opp c) := short_step s t _
  obtain ⟨bb,bc,bd,be,bg,sig⟩ := sign_pattern p.1
  rw [bb] at h₁ g₂
  rw [bc] at h₄
  rw [bd] at h₂ mBD
  rw [be] at h₅
  rw [bg] at h₆
  unfold surplusH
  rw [side_high s _ p.1]
  unfold u at a₁
  rcases sig with ha|ha <;> rw [ha] at h₁ h₂ h₃ h₄ h₅ h₆ mBD g₂ <;>
    norm_num at h₁ h₂ <;> omega

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Rotation40.lean

```lean
import Middle39
import Delay
import Alternatives

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t r n : ℕ} {a b c d : D}

theorem speed40 (rt : r + 1 < t) (fast : (t:ℤ) < H s t d + 2) : active s r d := by
  by_contra off
  have hr := height_rate s r d
  have e := rate_from s d (show r+1+1 ≤ t by omega)
  by_cases act : active s (r+1) d
  · have p := move_parity act
    have h := height_change s (r+1) d
    unfold active at off
    omega
  unfold active at off act
  omega

/-- At the middle restart a consecutive triple bounds both outer heights.
The inequality retains the cost of the later restart of a. -/
theorem rotate_cap41 (side : sides a b c)
    {P : ℤ} (allowance : H s (n+1) a + bonus a ≤ 2*P+1)
    (all' : ∀ i, active s n i → i=a ∨ i=b ∨ i=opp c)
    (ab : active s n b) (ag : active s n (opp c)) :
    2*H s (n+1) a + H s (n+1) (opp c) + H s (n+1) (opp b) + 2*bonus a ≤ 2*((n:ℤ)+1)+3+2*P := by
  have off : ¬active s n c ∧ ¬active s n (opp a) ∧ ¬active s n (opp b) := by
    have x : ∀ i : D, (i=a ∨ i=b ∨ i=opp c) → i≠c ∧ i≠opp a ∧ i≠opp b := by
      intro i m
      rcases m with q|q|q <;> subst i <;>
        rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
    exact ⟨fun h => (x _ (all' _ h)).1 rfl,fun h => (x _ (all' _ h)).2.1 rfl,
      fun h => (x _ (all' _ h)).2.2 rfl⟩
  have g : sides (opp c) b (opp a) := by
    rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide
  have f : front s n ({a,b} ∪ {opp c}) = front s n univ := by
    apply restricted (subset_univ _)
    intro i _ h
    simpa using all' i h
  have pay := joint_bound39 s n {a,b} {opp c}
  rw [f] at pay
  have need' := need_bound s n
  unfold need at need'
  rw [side_mass s n side] at need'
  have x := proj_card s n side
  rw [stationary off.1] at x
  have y := open_side g ag ab off.2.1
  have h := height_change s n a
  have m := height_change s n (opp c)
  have u := bonus_upper s n a
  have v := bonus_upper s n (opp b)
  have w : 2*M s (n+1) (opp c) - bonus (opp c) ≤ H s (n+1) (opp c) := short_step s (n+1) _
  have e := off.2.2
  unfold active at e
  obtain ⟨_,_,_,be,bg,_⟩ := sign_pattern side
  rw [be] at v
  rw [bg] at w
  omega

/-- If the middle restart is late but the surplus has stayed at 18, then
either the height opposite c has lost two steps or a,b,−c advance together. -/
theorem rotate41 (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (base : 18 ≤ surplusH s 17) :
    let n := lastIdle s t (opp a)
    n ≤ 17 ∨ 19 ≤ surplusH s n ∨ H s t (opp c)+2 ≤ t ∨
    2*H s n a + H s n (opp c) + H s n (opp b) + 2*bonus a ≤ 2*(n:ℤ)+3+2*paid s t a := by
  intro n
  by_cases small : n ≤ 17
  · exact Or.inl small
  by_cases many : 19 ≤ surplusH s n
  · exact Or.inr (Or.inl many)
  by_cases slow : H s t (opp c)+2 ≤ t
  · exact Or.inr (Or.inr (Or.inl slow))
  obtain ⟨k,_,eq,off⟩ := prev_idle (middle_positive p)
  change k+1=n at eq
  have nt : n < t := lt_of_lt_of_le (run_order p prior).2 (idle_bounds s t a).1
  have full := fun i (ih : i < t) => before_split s i (fun j jh => prior j (jh.trans ih))
  have high' := high_three_window s 17 k (by omega) (fun i _ l => full i (by omega))
  have card : (moves s k).card = 3 := by
    have h := full k (by omega)
    unfold surplusH at base many
    rw [←eq,high_step] at many
    omega
  have early := prior k (by omega)
  have aa := (axis_present card early a).resolve_right off
  have low : lastIdle s t b < n := (run_order p prior).1
  have ab := (idle_bounds s t b).2.2 k (by omega) (by omega)
  have ag := speed40 (show k+1 < t by omega) (lt_of_not_ge slow)
  have act (i : D) (h : active s k i) : i = a ∨ i = b ∨ i = opp c := by
    have z : i=a ∨ i=b ∨ i=opp c ∨ i=opp a ∨ i=opp b ∨ i=c := by
      have e := p.1
      rcases e with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> fin_cases i <;> decide
    rcases z with rfl|rfl|rfl|rfl|rfl|rfl
    · exact Or.inl rfl
    · exact Or.inr (Or.inl rfl)
    · exact Or.inr (Or.inr rfl)
    · exact (off h).elim
    · exact (early ⟨card,b,ab,h⟩).elim
    exact (early ⟨card,i,h,ag⟩).elim
  refine Or.inr (Or.inr (Or.inr ?_))
  rw [←eq]
  have y := lower_bill s t a
  have z := height_mono s a (run_order p prior).2.le
  unfold baseH at y
  change H s n a ≤ _ at z
  have f : H s (k+1) a + bonus a ≤ 2*paid s t a + 1 := by rw [eq];omega
  simpa using rotate_cap41 p.1 f act ab ag

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Ledger40.lean

```lean
import Rotation40
import Gain

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {t : ℕ} {a b c : D}

def PriceList40 (s : Strategy) (t : ℕ) (a b c : D) : Prop :=
  91 ≤ horizonCost s t a ∧
  295 ≤ 3*horizonCost s t a + H s t (opp b) + H s t c + t - H s t a ∧
  295 ≤ 3*horizonCost s t a + H s t (opp b) + H s t c + t - H s t (opp a) ∧
  295 ≤ 3*horizonCost s t a + H s t b + H s t (opp c) ∧
  295 ≤ 3*horizonCost s t c + H s t a + H s t b ∧
  295 ≤ 3*horizonCost s t c + H s t (opp a) + H s t (opp b)

def Weighted135 (s : Strategy) (t : ℕ) (a b c : D) : Prop :=
  272 < 2*horizonCost s t a + 3*surplusH s t ∧
  399 < 3*horizonCost s t a + H s t (opp b) + H s t c + t - H s t a + 3*surplusH s t ∧
  399 < 3*horizonCost s t a + H s t (opp b) + H s t c + t - H s t (opp a) + 3*surplusH s t ∧
  399 < 3*horizonCost s t a + H s t b + H s t (opp c) + 3*surplusH s t ∧
  16 ≤ H s t a ∧ 16 ≤ H s t (opp a) ∧
  129 ≤ horizonCost s t b + surplusH s t ∧ 129 ≤ horizonCost s t c + surplusH s t

/- An arithmetic projection at the first split. The last implication
uses the preliminary growth bounds through turn 17. -/
set_option maxHeartbeats 85000000 in
theorem prices40 (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k) :
    let n := lastIdle s t (opp a)
    let u := lastIdle s t a
    3*surplusH s u + surplusH s n + 2 ≤ high s t - 2*(t:ℤ) ∧
    9*surplusH s u + 5*surplusH s n + 9 ≤ 3*horizonCost s t a ∧
    16*surplusH s n + 9 ≤ 3*horizonCost s t b ∧
    10*surplusH s n + 7 ≤ 2*horizonCost s t c ∧
    high s n + span s n b - 4*(n:ℤ) ≤ 2*((t:ℤ)-u) ∧
    (18 ≤ surplusH s 17 → 18 ≤ surplusH s n →
      PriceList40 s t a b c ∧ Weighted135 s t a b c) := by
  intro n u
  have v := (run_order p prior).1
  have nu := (run_order p prior).2.le
  have ut := (idle_bounds s t a).1
  have nt := (idle_bounds s t (opp a)).1
  have cu : ∀ k < u, ¬splitAt s k := fun k e => prior k (e.trans_le ut)
  have nSum := side_high s n p.1
  have uSum := side_high s u p.1
  have tSum := side_high s t p.1
  have ud := uninterrupted nu ut
  have td := idle_run s t (opp a)
  have ub := uninterrupted (v.le.trans nu) ut
  have tb := uninterrupted v.le nt
  have ta := idle_run s t a
  have ug := rate_from s (opp c) nu
  have tg := rate_from s (opp c) ut
  have te := height_mono s (opp b) ut
  have tc := height_mono s c ut
  have uc := height_mono s c nu
  have ue := height_mono s (opp b) nu
  have ua := height_mono s a nu
  have na := height_rate s n a
  have ng := height_rate s n (opp c)
  have gc := height_rate s t (opp c)
  have ea := other_axes s a nu cu
  have wa := reserve_span s a nu cu
  have wb := reserve_span s b nu cu
  have wc := reserve_span s c nu cu
  have qt : surplusH s u + t ≤ surplusH s t + u := by
    have z0 := other_axes s a ut prior
    unfold surplusH
    unfold baseH at ta
    unfold u
    omega
  have ma := active_mass p.2.1
  have mb := active_mass p.2.2.1
  have md := active_mass p.2.2.2.1
  have pa := lower_bill s t a
  have pd := lower_bill s t (opp a)
  have me := bonus_upper s t (opp b)
  have mc := bonus_upper s t c
  have mg' : 2*M s t (opp c)-bonus (opp c) ≤ H s t (opp c) := short_step s t _
  have mg := bonus_upper s t (opp c)
  have pb := bill_nonneg s t b
  obtain ⟨fA,fD,f0,_,fb⟩ := split_accounts p
  obtain ⟨fAB,fBD,_⟩ := joint_accounts39 p
  have angleG := sharp_corner39 s n
    (show sides (opp b) c (opp a) from by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide)
  have angleE := sharp_corner39 s n p.1
  have angleE' := sharp_corner39 s n
    (show sides (opp c) b (opp a) from by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide)
  have angleA := sharp_corner39 s n
    (show sides (opp b) (opp a) c from by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide)
  rw [(opp_facts a).2,(opp_facts b).2] at angleA
  rw [(opp_facts b).2,(idle_bounds s t (opp a)).2.1] at angleG
  rw [(opp_facts c).2,(idle_bounds s t (opp a)).2.1] at angleE'
  have mm : M s n c ≤ M s t c := peak_mono _ _ nt
  have loss := idle_loss p.2.1 ((middle_positive p).trans (run_order p prior).2)
  have off := offset_cap a t
  have pos : 0 ≤ bonus a := by unfold bonus; split <;> decide
  have one : bonus a ≤ 1 := by unfold bonus; split <;> decide
  obtain ⟨bb,bc,bd,be,bg,_⟩ := sign_pattern p.1
  rw [bb] at mb
  rw [bc] at mc
  rw [bd] at md pd fD fAB fBD
  rw [be] at me
  rw [bg] at mg mg'
  have qu := high_three_window s n u nu
    (fun i _ g => before_split s i (fun j l => prior j (l.trans (g.trans_le ut))))
  have zeroE := nonneg s t (opp b)
  have zeroD := bill_nonneg s t (opp a)
  have zeroA := bill_nonneg s t a
  have zeroC := nonneg s t c
  have zeroH := h_lo s t (opp b)
  have zeroN := h_lo s (lastIdle s t (opp a)) (opp a)
  have lossD := idle_loss p.2.2.2.1 (middle_positive p)
  unfold baseH at lossD
  have ug' := height_rate s (lastIdle s t a) (opp c)
  have nb := height_rate s (lastIdle s t (opp a)) b
  have eu := other_axes s b nu cu
  have ec := other_axes s c nu cu
  refine ⟨?_,?_,?_,?_,?_,?_⟩
  case refine_6 =>
    intro base qn
    have cases' := rotate41 p prior base
    constructor
    · have lim : 89 < horizonCost s t a ∧
          295 ≤ 3*horizonCost s t a + H s t (opp b) + H s t c + t - H s t a ∧
          295 ≤ 3*horizonCost s t a + H s t (opp b) + H s t c + t - H s t (opp a) := by
        simp only [horizonCost, offsetH, surplusH, span, baseH, n, u] at nSum uSum ud td ub tb ta ug tg te tc uc ue ua na ng ea wa wb wc qt pa pd angleG angleE angleE' angleA mm loss off qn qu ⊢
        rcases cases' with f|f|f|f
        all_goals try unfold surplusH at f
        all_goals refine ⟨?_,?_,?_⟩
        all_goals linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
          ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,mg',pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,mm,loss,off,pos,one,qn,qu,zeroE,zeroD,zeroA,zeroC,zeroH,zeroN,f]
      have parity : 91 ≤ horizonCost s t a := by
        have x := lim.1
        have y := move_parity p.2.1
        have z := move_parity p.2.2.2.1
        unfold horizonCost span at x ⊢
        omega
      refine ⟨parity,lim.2.1,lim.2.2,?_,?_,?_⟩
      all_goals simp only [horizonCost, offsetH, surplusH, span, baseH, n, u] at nSum uSum ud td ub tb ta ug tg te tc uc ue ua na ng ea wa wb wc qt pa pd angleG angleE angleE' angleA mm loss off qn qu ⊢
      all_goals linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
        ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,mg',pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,mm,loss,off,pos,one,qn,qu,zeroE,zeroD,zeroA,zeroC,zeroH,zeroN]
    · have par := move_parity p.2.2.2.1
      have choice :
          (lastIdle s t (opp a) ≤ 17 ∧
            ((t:ℤ) ≤ H s t (opp a)+12 ∨ H s t (opp a)+14 ≤ (t:ℤ))) ∨
          19 ≤ surplusH s (lastIdle s t (opp a)) ∨
          (H s t (opp c)+2 ≤ t ∧
            ((t:ℤ) ≤ H s t (opp a)+14 ∨ H s t (opp a)+16 ≤ (t:ℤ))) ∨
          2*H s n a + H s n (opp c) + H s n (opp b) + 2*bonus a ≤ 2*(n:ℤ)+3+2*paid s t a := by
        rcases cases' with f|f|f|f
        · exact Or.inl ⟨f,by omega⟩
        · exact Or.inr (Or.inl f)
        · exact Or.inr (Or.inr (Or.inl ⟨f,by omega⟩))
        exact Or.inr (Or.inr (Or.inr f))
      unfold Weighted135
      refine ⟨?_,?_,?_,?_,?_,?_,?_,?_⟩
      all_goals simp only [horizonCost, offsetH, surplusH, span, baseH, n, u] at nSum uSum ud td ub tb ta ug tg te tc uc ue ua na ng ea wa wb wc qt pa pd angleG angleE angleE' angleA mm loss off qn qu ⊢
      all_goals try linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
        ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,mg',pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,mm,loss,off,pos,one,qn,qu,zeroE,zeroD,zeroA,zeroC,zeroH,zeroN,lossD,ug',nb,eu,ec]
      all_goals rcases choice with f|f|f|f
      all_goals try unfold surplusH at f
      all_goals have g := qn
      all_goals try (rcases f with ⟨g,f|f⟩)
      all_goals linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
        ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,mg',pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,mm,loss,off,pos,one,qn,qu,zeroE,zeroD,zeroA,zeroC,zeroH,zeroN,lossD,ug',nb,eu,ec,f,g]
  all_goals simp only [horizonCost, offsetH, surplusH, span, baseH, n, u] at nSum uSum ud td ub tb ta ug tg te tc uc ue ua na ng ea wa wb wc qt pa pd angleG angleE angleE' angleA mm loss off ⊢
  all_goals linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
    ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,mm,loss,off,pos,one]

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Boost40.lean

```lean
import Ledger40
import Close91
import Levels18

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset Align
variable {s : Strategy} {t : ℕ} {a b c d i j : D}

set_option maxHeartbeats 2500000 in
theorem transverse40 (h : sides a b c) (g : sides i j d)
    (e : d=c ∨ d=opp c) :
    ({opp i,opp j} : Finset D) = {a,b} ∨
    ({opp i,opp j} : Finset D) = {opp a,opp b} := by
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;>
    rcases g with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases i <;> fin_cases a <;>
    first | exact absurd e (by decide) | decide

theorem priced100 (p : pattern s t a b c)
    (list : PriceList40 s t a b c) (high' : 27 ≤ surplusH s t)
    (b0 : 99 ≤ horizonCost s t b) (c0 : 94 ≤ horizonCost s t c) :
    (∀ d, 91 ≤ horizonCost s t d) ∧ priced s t 100 := by
  have z : ∀ d, 91 ≤ horizonCost s t d := by
    intro d
    have e : d=a ∨ d=opp a ∨ d=b ∨ d=opp b ∨ d=c ∨ d=opp c := by
      have := p.1
      rcases this with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> fin_cases d <;> decide
    have w := list.1
    rcases e with rfl|rfl|rfl|rfl|rfl|rfl <;> try rw [flip_cost]
    all_goals omega
  refine ⟨z,fun d => ?_,?_⟩
  · have := z d
    unfold surplusH at high'
    omega
  intro i j d g
  obtain ⟨_,v,w,x,y,u⟩ := list
  have height := height_rate s t d
  rcases enumerate_axes p.1 g with ⟨e,k⟩|⟨e,_⟩
  · rcases k with f|f <;> have := pair_height s t f <;>
      rcases e with rfl|rfl <;> try rw [flip_cost]
    all_goals omega
  rcases e with e|e|e
  · have lo := h_lo s t (opp j)
    have hi := h_lo s t (opp i)
    rw [e]
    rw [e] at height
    omega
  · have lo := h_lo s t (opp j)
    have hi := h_lo s t (opp i)
    rw [e,flip_cost]
    rw [e] at height
    omega
  rcases transverse40 p.1 g e with f|f <;> have := pair_height s t f <;>
    rcases e with rfl|rfl <;> try rw [flip_cost]
  all_goals omega

theorem boost40 (initial : Reached s 0) (early : ∀ k < t, ¬splitAt s k)
    (p : pattern s t a b c) :
    27 ≤ surplusH s t ∧ 74 ≤ high s t - 2*(t:ℤ) ∧
    (∀ i, 91 ≤ horizonCost s t i) ∧ priced s t 100 := by
  have ut := (idle_bounds s t a).1
  have nt := (idle_bounds s t (opp a)).1
  have ku := (Align.first initial p early).1
  have qu := (q17 initial (t:=lastIdle s t a)
    (fun i h => early i (h.trans_le ut)) (by omega)).1
  have bound := middle_time39 p early
  obtain ⟨qn,wn⟩ := q17 initial (t:=lastIdle s t (opp a))
    (fun i h => early i (h.trans_le nt)) (by omega)
  have base := (q17 initial (t:=17) (fun i h => early i (by omega)) le_rfl).1
  obtain ⟨cost,_,cb,cc,width,extension⟩ := prices40 p early
  have win := wn b
  unfold bonus_width at win
  have step : surplusH s (lastIdle s t a) + t ≤ surplusH s t + lastIdle s t a := by
    have z := other_axes s a ut early
    have h := idle_run s t a
    have j := uninterrupted (run_order p early).2.le ut
    unfold surplusH
    unfold baseH at h
    omega
  have high' : 27 ≤ surplusH s t := by omega
  have list := (extension base qn).1
  exact ⟨high',by omega,priced100 p list high' (by omega) (by omega)⟩

theorem boost39 (initial : Reached s 0) {t : ℕ} (early : ∀ i < t, ¬splitAt s i)
    (sp : splitAt s t) :
    27 ≤ surplusH s t ∧ (∀ i, 91 ≤ horizonCost s t i) ∧ (∀ k < 100, 3 ≤ (moves s k).card) := by
  obtain ⟨a,b,c,p⟩ := orient sp
  obtain ⟨q,_,all',price⟩ := boost40 initial early p
  refine ⟨q,all',?_⟩
  intro k low
  by_cases x : k < t
  · exact before_split s k (fun i e => early i (e.trans x))
  by_contra! sparse
  have ex : ∃ n, t ≤ n ∧ (moves s n).card < 3 := ⟨k,by omega,sparse⟩
  classical
  let n := Nat.find ex
  obtain ⟨tn,g⟩ : t ≤ n ∧ (moves s n).card < 3 := Nat.find_spec ex
  have nk : n ≤ k := Nat.find_min' ex ⟨by omega,sparse⟩
  have dense : ∀ r, t ≤ r → r < n → 3 ≤ (moves s r).card :=
    fun r l h => le_of_not_gt fun f => Nat.find_min ex h ⟨l,f⟩
  unfold surplusH at q
  have := priced_delay s t n tn (by omega) early dense price g
  omega

#print axioms boost39

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Coupled135.lean

```lean
import Boost40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset Align
variable {s : Strategy} {t n : ℕ} {a b c : D}

theorem coupled_price135 (initial : Reached s 0) (early : ∀ i < t, ¬splitAt s i)
    (p : pattern s t a b c) :
    priced s t (135-surplusH s t) ∧ ∀ i, 273 ≤ 2*horizonCost s t i + 3*surplusH s t := by
  have ut := (idle_bounds s t a).1
  have nt := (idle_bounds s t (opp a)).1
  obtain ⟨ku,_,_⟩ := Align.first initial p early
  obtain ⟨qu,_⟩ := q17 initial (t:=lastIdle s t a)
    (fun i h => early i (h.trans_le ut)) (by omega)
  have bound := middle_time39 p early
  have qn := (q17 initial (t:=lastIdle s t (opp a))
    (fun i h => early i (h.trans_le nt)) (by omega)).1
  have base := (q17 initial (t:=17) (fun i h => early i (by omega)) le_rfl).1
  obtain ⟨q,_,_,_⟩ := boost40 initial early p
  obtain ⟨_,_,_,_,_,extension⟩ := prices40 p early
  obtain ⟨za,la,ld,lg,ha,hd,wb,wc⟩ := (extension base qn).2
  have all' : ∀ i, 273 ≤ 2*horizonCost s t i + 3*surplusH s t := by
    intro i
    have e : i=a ∨ i=opp a ∨ i=b ∨ i=opp b ∨ i=c ∨ i=opp c := by
      have := p.1
      rcases this with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> fin_cases i <;> decide
    rcases e with rfl|rfl|rfl|rfl|rfl|rfl <;> try rw [flip_cost]
    all_goals omega
  refine ⟨⟨fun d => ?_,?_⟩,all'⟩
  · have w := all' d
    unfold surplusH at w ⊢
    omega
  intro i j d shape
  have upper := height_rate s t d
  rcases enumerate_axes p.1 shape with ⟨e,k⟩|⟨e,k⟩
  · rcases k with f|f <;> have := pair_height s t f <;>
      rcases e with rfl|rfl <;> try rw [flip_cost]
    all_goals omega
  have h : 16 ≤ H s t (opp i) + H s t (opp j) := by
    have x := h_lo s t b
    have y := h_lo s t (opp b)
    have v := h_lo s t c
    have w := h_lo s t (opp c)
    rcases k with f|f|f|f <;> rw [pair_height s t f] <;> omega
  rcases e with rfl|rfl|rfl|rfl <;> try rw [flip_cost]
  all_goals omega

theorem coupled135 (initial : Reached s 0) (early : ∀ i < t, ¬splitAt s i)
    (sp : splitAt s t) {n : ℕ} (tn : t ≤ n)
    (dense : ∀ r, t ≤ r → r < n → 3 ≤ (moves s r).card)
    (small : (moves s n).card < 3) :
    135 ≤ (n:ℤ) + surplusH s t ∧ ∀ i, 273 ≤ 2*horizonCost s t i + 3*surplusH s t := by
  obtain ⟨a,b,c,p⟩ := orient sp
  obtain ⟨price,all'⟩ := coupled_price135 initial early p
  refine ⟨?_,all'⟩
  have q := (boost39 initial early sp).1
  have cost := priced_delay s t n tn (by unfold surplusH at q;omega) early dense price small
  omega

#print axioms coupled135

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Pressure40.lean

```lean
import Joint39
import FinalBounds39

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset

variable {s : Strategy} {n t r u v p m : ℕ} {i j d a b c : D}

/-- Twice the height of one direction and the heights at the opposite
three directions, less two per turn. -/
noncomputable def tension39 (s : Strategy) (n : ℕ) (i : D) : ℤ :=
  high s n + H s n i - H s n (left i) - H s n (right i) - 2*n

theorem split_tension39 (sp : pattern s n a b c) :
    4*surplusH s n ≤ 3*tension39 s n (opp c) + 3 := by
  have mix := (joint_heights39 sp).1
  have side := (height_bills sp).2
  have shape : H s n (left (opp c)) + H s n (right (opp c)) =
      H s n b + H s n (opp a) := by
    have h := sp.1
    rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;>
      simp [opp,left,right] <;> omega
  have ua : 0 ≤ baseH s n a := h_lo _ _ _
  have ud : 0 ≤ baseH s n (opp a) := h_lo _ _ _
  have sign : bonus a ≤ 1 := by unfold bonus;split <;> simp
  have adj := offset_cap a n
  unfold tension39 surplusH
  rw [side_high s n sp.1]
  omega

theorem alternate_tension39 (la : active s n (left i)) (ra : active s n (right i))
    (only : ∀ d, active s n d → d = left i ∨ d = right i ∨ d = opp i) :
    surplusH s n ≤ tension39 s n i := by
  have out : left i ≠ opp i ∧ right i ≠ opp i := by fin_cases i <;> decide
  have outside : opp (left i) ≠ opp i := by fin_cases i <;> decide
  have pay := paid_need (c:=left i) s n {opp i} {left i,right i} (by simp [out])
    (by simp [outside]) (by simp [out]) (by
      intro d h
      simpa [or_assoc,or_left_comm,or_comm] using only d h)
  have len := joint_bound39 s n {left i} {right i}
  rw [singleton_union] at len
  have charge (x : D) (act : active s n x)
      (either : x = left i ∨ x = right i) :
      ((front s n {x}).card : ℤ) + M s n x ≤
        M s n (left x) + M s n (right x) + bonus x := by
    have both : ∀ y, y = left x ∨ y = right x → ¬active s n y := by
      intro y near hit
      have e : ∀ x y : D, (x=left i ∨ x=right i) →
          (y=left x ∨ y=right x) → ¬(y=left i ∨ y=right i ∨ y=opp i) := by
        fin_cases i <;> decide
      exact e x y either near (only y hit)
    exact single_capacity act (both _ (Or.inl rfl)) (both _ (Or.inr rfl))
  have l := charge _ la (Or.inl rfl)
  have r := charge _ ra (Or.inr rfl)
  have edges : left (left i) = opp (right i) ∧ right (left i) = i ∧
      left (right i) = i ∧ right (right i) = opp (left i) := by fin_cases i <;> decide
  rw [edges.1,edges.2.1] at l
  rw [edges.2.2.1,edges.2.2.2] at r
  unfold need at pay
  rw [side_mass s n (a:=i) (b:=left i) (c:=right i) (Or.inl ⟨rfl,rfl⟩),
      mass,sum_singleton,sum_singleton] at pay
  have z := nonneg s (pause s n (opp i)) (opp i)
  have hl := bonus_upper s n (left i)
  have hr := bonus_upper s n (right i)
  have hi : 2*M s n i - bonus i ≤ H s n i := short_step _ _ _
  have a := h_lo s n i
  have bi : bonus i ≤ 1 := by unfold bonus;split <;> simp
  unfold paid at pay
  unfold tension39 surplusH
  omega


theorem both_neighbors39 (q : 2 ≤ surplusH s n) (three : (moves s n).card = 3)
    (off : ¬active s n i) (la : active s n (left i)) (ra : active s n (right i)) :
    surplusH s n ≤ tension39 s n i := by
  have split (x y : D) (rel : sides (opp x) y (opp i))
      (ne : y ≠ x ∧ y ≠ opp x) (ax : active s n x) (ay : active s n y)
      (ao : active s n (opp x)) : surplusH s n ≤ tension39 s n i := by
    have xx := (opp_facts x).1
    have sub : ({opp x,y,x} : Finset D) ⊆ moves s n := by
      intro k h
      simp only [mem_insert,mem_singleton] at h
      apply mem_filter.mpr
      refine ⟨mem_univ _,?_⟩
      rcases h with g|g|g <;> rw [g] <;> assumption
    have eq := eq_of_subset_of_card_le sub (by simp [three,xx,ne.1,ne.2.symm])
    have sp : pattern s n (opp x) y (opp i) := by
      unfold pattern
      rw [(opp_facts x).2]
      refine ⟨rel,ao,ay,ax,?_⟩
      intro k hk
      have z : k ∈ moves s n := mem_filter.mpr ⟨mem_univ _,hk⟩
      rw [←eq] at z
      simpa using z
    have bound := split_tension39 sp
    rw [(opp_facts i).2] at bound
    omega
  by_cases ar : active s n (opp (right i))
  · exact split (right i) (left i) (by fin_cases i <;> unfold sides <;> decide)
      (by fin_cases i <;> decide) ra la ar
  by_cases al : active s n (opp (left i))
  · exact split (left i) (right i) (by fin_cases i <;> unfold sides <;> decide)
      (by fin_cases i <;> decide) la ra al
  apply alternate_tension39 la ra
  intro x hx
  have e : x = i ∨ x = opp (right i) ∨ x = opp (left i) ∨ x = left i ∨
      x = right i ∨ x = opp i := by fin_cases i <;> fin_cases x <;> decide
  exact ((e.resolve_left (by rintro rfl;contradiction)).resolve_left
    (by rintro rfl;contradiction)).resolve_left (by rintro rfl;contradiction)

theorem tense_step39 (s : Strategy) (n : ℕ) (i : D)
    (three : 3 ≤ (moves s n).card) (q : 2 ≤ surplusH s n) :
    min (tension39 s n i) (surplusH s n - 1) ≤ tension39 s (n+1) i := by
  have g := high_step s n
  have h := height_mono s i (show n ≤ n+1 by omega)
  have l := height_change s n (left i)
  have r := height_change s n (right i)
  by_cases special : (moves s n).card = 3 ∧ ¬active s n i ∧
      active s n (left i) ∧ active s n (right i)
  · have := both_neighbors39 q special.1 special.2.1 special.2.2.1 special.2.2.2
    unfold tension39 at *
    omega
  unfold active at special
  unfold tension39
  omega

theorem positive39 (s : Strategy) (n : ℕ) (late : 1 ≤ n)
    (many : ∀ t < n, 3 ≤ (moves s t).card) :
    2 ≤ surplusH s n ∧ ∀ i, 1 ≤ tension39 s n i := by
  induction n,late using Nat.le_induction with
  | base =>
    have h := first_high s
    refine ⟨by unfold surplusH;omega,?_⟩
    intro i
    have x := height_rate s 1 (left i)
    have y := height_rate s 1 (right i)
    have z := h_lo s 1 i
    unfold tension39
    omega
  | succ n _ ih =>
    obtain ⟨q,good⟩ := ih (fun k h => many k (by omega))
    have three := many n (by omega)
    constructor
    · have := high_step s n
      unfold surplusH at *
      omega
    intro i
    have := tense_step39 s n i three q
    exact le_trans (le_min (good i) (by omega)) this

#print axioms positive39
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Hold40.lean

```lean
import Pressure40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front

open Finset
variable {s : Strategy} {n t r u v p m : ℕ} {i j d a b c : D}

theorem tension_lag39 (s : Strategy) (t : ℕ) (i : D) :
    tension39 s t i ≤ 2*(H s t i + back s t i + 1 - t) - bonus i := by
  let rel : sides i (left i) (right i) := Or.inl ⟨rfl,rfl⟩
  have sign := sign_pattern rel
  have a := bonus_upper s t (opp i)
  have b := bonus_upper s t (opp (left i))
  have c := bonus_upper s t (opp (right i))
  unfold tension39 back
  rw [side_high s t rel,side_mass s t rel]
  omega

theorem dense_no_lag39 (s : Strategy) (i : D)
    (many : ∀ t < n, 3 ≤ (moves s t).card) : (n:ℤ) < H s n i + back s n i + 1 := by
  by_cases en : n=0
  · subst n
    have x := h_lo s 0 i
    let rel : sides i (left i) (right i) := Or.inl ⟨rfl,rfl⟩
    have y := nonneg s 0 (opp i)
    have z := nonneg s 0 (opp (left i))
    have t := nonneg s 0 (opp (right i))
    unfold back
    rw [side_mass s 0 rel]
    omega
  have h := tension_lag39 s n i
  have e := (positive39 s n (by omega) many).2 i
  have : 0 ≤ bonus i := by unfold bonus;split <;> simp
  omega

theorem healthy_pair39 (s : Strategy) (n : ℕ)
    (h : 3*(n:ℤ) ≤ high s n)
    (safe : ∀ r ≤ n, ∀ i, (r:ℤ) < H s r i + back s r i + 1) (small : (moves s n).card < 3) :
    ∃ i : D, moves s n = {i,left i} := by
  have pos := need_three s n (by omega)
  have low := need_bound s n
  obtain ⟨x,hit⟩ := card_pos.mp (show 0 < (front s n univ).card by omega)
  obtain ⟨i,_,ai⟩ := nonzero x hit
  have other : ∃ j, j ≠ i ∧ active s n j := by
    by_contra! none
    exact no_sole_three ⟨ai,fun j a => of_not_not (fun ne => none j ne a)⟩ (by omega)
  obtain ⟨j,ne,aj⟩ := other
  have sub : ({i,j} : Finset D) ⊆ moves s n := by
    intro k hk
    rcases mem_insert.mp hk with rfl|z
    · exact mem_filter.mpr ⟨mem_univ _,ai⟩
    rw [mem_singleton.mp z]
    exact mem_filter.mpr ⟨mem_univ _,aj⟩
  have eq := eq_of_subset_of_card_le sub (by simp [ne.symm]; omega)
  have pair : ∀ y, active s n y → y=i ∨ y=j := by
    intro y a
    have g : y ∈ moves s n := mem_filter.mpr ⟨mem_univ _,a⟩
    rw [←eq] at g
    simpa using g
  by_cases near : j = left i ∨ i = left j
  · rw [←eq]
    rcases near with rfl|rfl
    · exact ⟨i,rfl⟩
    exact ⟨j,pair_comm _ _⟩
  have far (a b : D) (ne' : a ≠ b) (ha : active s n a)
      (p : ∀ y, active s n y → y=a ∨ y=b) (q : ¬(b = left a ∨ a = left b))
      (old : lastIdle s n a ≤ lastIdle s n b) : False := by
    have separated : b = opp a ∨ b = opp (left a) ∨ b = opp (right a) :=
      (positions a b ne').imp_right fun e => ((e.resolve_left
        (fun h => q (Or.inl h))).resolve_left (fun h => q (Or.inr h))).1
    have kick : lastIdle s n b=0 ∨ ∃ k, lastIdle s n b=k+1 ∧ ¬active s k b :=
      (Nat.eq_zero_or_pos _).imp_right (last_idle_step39 s n b)
    have z := old_lag39 ne' ha p separated (idle_bounds s n a).1 old
      (idle_bounds s n b).1 (idle_bounds s n a).2.2 kick
    exact (not_le_of_gt (safe _ (idle_bounds s n a).1 a)) z
  rcases le_total (lastIdle s n i) (lastIdle s n j) with old|old
  · exact (far i j ne.symm ai pair near old).elim
  exact (far j i ne aj (fun y a => (pair y a).symm) (fun g => near g.symm) old).elim



/-- The first sparse date for any strategy has exactly two movers,
sitting next to one another on the six-direction cycle. -/
theorem first_adjacent39 (s : Strategy) (n : ℕ)
    (many : ∀ t < n, 3 ≤ (moves s t).card) (small : (moves s n).card < 3) :
    ∃ i : D, moves s n = {i,left i} := by
  have late : 1 ≤ n := by
    have z := initial s
    by_contra! bad
    rw [show n=0 by omega] at small
    omega
  have h := (positive39 s n late many).1
  unfold surplusH at h
  exact healthy_pair39 s n (by omega) (fun r rn i =>
    dense_no_lag39 s i (fun k h => many k (h.trans_le rn))) small

theorem strip_fund39 (s : Strategy) (n : ℕ) (i : D) :
    high s n + span s n i - 4*(n:ℤ) ≤ 2*tension39 s n i + 2 := by
  have rel : sides (opp i) (opp (left i)) (opp (right i)) ∧
      sides (opp i) (opp (right i)) (opp (left i)) := by
    fin_cases i <;> unfold sides <;> decide
  have a := corner s n rel.1
  have b := corner s n rel.2
  rw [(opp_facts _).2,(opp_facts _).2] at a b
  have sign : bonus (opp (left i)) ≤ 1 ∧ bonus (opp (right i)) ≤ 1 := by
    fin_cases i <;> decide
  have side : sides i (left i) (right i) := Or.inl ⟨rfl,rfl⟩
  unfold tension39 span
  rw [side_high s n side]
  omega

theorem transverse39 (pair : moves s n = {a,left a}) :
    high s n ≤ span s n (right a) + 2*n + 1 := by
  have rel : sides a (left a) (right a) := Or.inl ⟨rfl,rfl⟩
  have all (x : D) (h : active s n x) : x ∈ ({a,left a} : Finset D) := by
    rw [←pair]
    exact mem_filter.mpr ⟨mem_univ _,h⟩
  have ne : right a ∉ ({a,left a} : Finset D) ∧
      opp (right a) ∉ ({a,left a} : Finset D) := by fin_cases a <;> decide
  have f := tight_strip (s:=s) rel (fun h => ne.1 (all _ h)) (fun h => ne.2 (all _ h))
  rw [restricted (subset_univ _) (fun i _ h => all i h)] at f
  have g := need_bound s n
  have x := total_bound s n
  unfold need at g
  omega

theorem pair_drop39 (pair : moves s n = {a,left a}) (i : D) :
    min (tension39 s n i) (surplusH s n - 2) ≤ tension39 s (n+1) i := by
  have growth := high_step s n
  have units : (moves s n).card = 2 := by
    rw [pair]
    exact card_pair (different a).1.symm
  have inc : H s n i ≤ H s (n+1) i := height_mono _ _ (Nat.le_succ _)
  have x := height_change s n (left i)
  have y := height_change s n (right i)
  have down (d : D) (absent : d ∉ ({a,left a} : Finset D)) : H s (n+1) d ≤ H s n d := by
    by_contra! act
    rw [←pair] at absent
    exact absent (mem_filter.mpr ⟨mem_univ _,act⟩)
  have loc : i=right a ∨ i=opp (right a) ∨ i=a ∨ i=left a ∨
      (left i ∉ ({a,left a} : Finset D) ∧ right i ∉ ({a,left a} : Finset D)) := by
    fin_cases i <;> fin_cases a <;> decide
  have growth' : 2*(n:ℤ)+1+span s n (right a) ≥ high s n := by
    have := transverse39 pair
    omega
  have hit (e : i=right a ∨ i=opp (right a)) :
      min (tension39 s n i) (surplusH s n - 2) ≤ tension39 s (n+1) i := by
    have equal : span s n (right a) = span s n i := by
      rcases e with rfl|rfl
      · rfl
      unfold span
      rw [(opp_facts _).2,add_comm]
    have cap := strip_fund39 s n i
    have quiet : left i ∉ ({a,left a} : Finset D) ∨ right i ∉ ({a,left a} : Finset D) := by
      rcases e with rfl|rfl <;> fin_cases a <;> decide
    unfold tension39 surplusH at *
    rcases quiet with q|q <;> have := down _ q <;> omega
  rcases loc with e|e|e|e|e
  · exact hit (Or.inl e)
  · exact hit (Or.inr e)
  · subst i
    have w : a ∈ moves s n := by rw [pair]; simp
    have m := (mem_filter.mp w).2
    have f := down (right a) (by fin_cases a <;> decide)
    unfold active at m
    unfold tension39
    omega
  · subst i
    have w : left a ∈ moves s n := by rw [pair]; simp
    have m := (mem_filter.mp w).2
    have f := down (left (left a)) (by fin_cases a <;> decide)
    unfold active at m
    unfold tension39
    omega
  have g := down _ e.1
  have h := down _ e.2
  unfold tension39
  omega

/-- A sparse turn may occur, but the sole-direction test remains
impossible throughout any prefix with at least three units of surplus. -/
theorem maintained39 (s : Strategy) (n : ℕ)
    (floor : ∀ k, 2 ≤ k → k < n → 3 ≤ surplusH s k) :
    (∀ k ≤ n, ∀ i, (k:ℤ) < H s k i + back s k i + 1) ∧
    (1 ≤ n → ∀ i, 1 ≤ tension39 s n i) := by
  induction n with
  | zero =>
    refine ⟨?_,by omega⟩
    intro k h i
    exact dense_no_lag39 s i (fun _ h' => by omega)
  | succ n ih =>
    obtain ⟨prior,good⟩ := ih (fun k a b => floor k a (by omega))
    have next_tense (i : D) : 1 ≤ tension39 s (n+1) i := by
      by_cases late : 2 ≤ n
      · have q := floor n late (by omega)
        have prev := good (by omega) i
        by_cases many : 3 ≤ (moves s n).card
        · exact (le_min prev (by omega)).trans (tense_step39 s n i many (by omega))
        have low : 3*(n:ℤ) ≤ high s n := by unfold surplusH at q;omega
        obtain ⟨a,pair⟩ := healthy_pair39 s n low prior (lt_of_not_ge many)
        exact (le_min prev (by omega)).trans (pair_drop39 pair i)
      apply (positive39 s (n+1) (by omega) _).2 i
      intro k h
      exact before_split s k (fun j f a => by have := split_late a;omega)
    refine ⟨?_,fun _ => next_tense⟩
    intro k bound i
    rcases eq_or_lt_of_le bound with rfl|h
    · have x := next_tense i
      have y := tension_lag39 s (n+1) i
      have : 0 ≤ bonus i := by unfold bonus;split <;> simp
      omega
    exact prior k (by omega) i

#print axioms first_adjacent39
#print axioms maintained39
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Continuity40.lean

```lean
import Hold40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front

open Finset
variable {s : Strategy} {k n r t u v w m : ℕ} {i j d c : D}

noncomputable abbrev excess39 (s : Strategy) (n : ℕ) : ℤ :=
  high s n - 2*(n:ℤ)

/-- Support of any sparse date up to the indicated deadline persists
backwards through the whole interval, including the dense dates. -/
theorem continuous_free39
    (many : ∀ k, n ≤ k → k < v → 2 ≤ (moves s k).card)
    (short : (v:ℤ) ≤ excess39 s n)
    (sp : (moves s v).card < 3) (act : active s v i) :
    ∀ k, n ≤ k → k < v → active s k i := by
  classical
  intro k nk kv
  by_contra bad
  have ex : ∃ y, k < y ∧ y ≤ v ∧ (moves s y).card < 3 ∧ active s y i :=
    ⟨v,kv,le_refl _,sp,act⟩
  let y := Nat.find ex
  obtain ⟨ky,yv,two,ay⟩ : k < y ∧ y ≤ v ∧ (moves s y).card < 3 ∧ active s y i :=
    Nat.find_spec ex
  let p := lastIdle s y i
  have py : p ≤ y := (idle_bounds s y i).1
  have kp : k < p := by
    by_contra! le
    exact bad ((idle_bounds s y i).2.2 k le ky)
  have dense : ∀ t, p ≤ t → t < y → 3 ≤ (moves s t).card := by
    intro t pt ty
    by_contra! small
    exact Nat.find_min ex ty ⟨kp.trans_le pt,ty.le.trans yv,small,(idle_bounds s y i).2.2 t pt ty⟩
  have np : n ≤ p := by omega
  have h := over_span (s:=s) np 2 (fun t a b => many t a (by omega))
  have g := high_three_window s p y py dense
  have kpos : 0 < p := by omega
  have f := run_price39 (u:=p) py (last_idle_step39 s y i kpos) (idle_bounds s y i).2.2 ay two
  unfold excess39 at short
  omega

/-- A direction missing at n can move only under the cover of a
three-or-more-direction advance through the date Q(n). -/
theorem missing_rate39 (nv : n ≤ v)
    (many : ∀ r, n ≤ r → r < v → 2 ≤ (moves s r).card)
    (cap : excess39 s n < v) (miss : ¬active s n c) :
    H s v c - H s n c ≤ excess39 s v - excess39 s n + v - excess39 s n - 1 := by
  have rate (j : ℕ) (nj : n ≤ j) (jv : j ≤ v) :
      H s j c - H s n c ≤ excess39 s j - excess39 s n +
        max 0 ((j:ℤ) - excess39 s n - 1) := by
    induction j,nj using Nat.le_induction with
    | base => omega
    | succ j nj ih =>
      have a := ih (by omega)
      have x := many j nj (by omega)
      have b := height_change s j c
      have g := high_step s j
      by_cases h : (j:ℤ) ≤ excess39 s n
      · by_cases l : (moves s j).card < 3
        · have off : ¬active s j c := by
            intro act
            rcases nj.eq_or_lt with rfl|lt
            · exact miss act
            exact miss (continuous_free39 (fun k a b => many k a (by omega)) h l act n le_rfl lt)
          unfold active at off
          unfold excess39 at *
          omega
        unfold excess39 at *
        omega
      unfold excess39 at *
      omega
  have := rate v nv le_rfl
  omega

#print axioms continuous_free39
#print axioms missing_rate39
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Gather40.lean

```lean
import Continuity40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {B n t r u v p m : ℕ} {i j d a b c : D}

/-- Requirements on the first date with fewer than three moving directions. -/
def Opening40 (s : Strategy) (B : ℕ) : Prop :=
  99 ≤ B ∧ ∀ n, (∀ t < n, 3 ≤ (moves s t).card) → (moves s n).card < 3 →
    99 ≤ n ∧ (B:ℤ) ≤ excess39 s n ∧
      ∃ t, t ≤ n ∧ (∀ i < t, ¬splitAt s i) ∧
        ∀ i, (B:ℤ)+2 ≤ 2*horizonCost s t i ∧
          2*(B:ℤ) ≤ 2*horizonCost s t i + 3*surplusH s n

theorem back_earlier39 (s : Strategy) (d : D) (um : u ≤ m) :
    back s u d ≤ back s m d := by
  have x : M s u (opp d) ≤ M s m (opp d) := peak_mono _ _ um
  have y : M s u (opp (left d)) ≤ M s m (opp (left d)) := peak_mono _ _ um
  have z : M s u (opp (right d)) ≤ M s m (opp (right d)) := peak_mono _ _ um
  let rel : sides d (left d) (right d) := Or.inl ⟨rfl,rfl⟩
  unfold back
  rw [side_mass s m rel,side_mass s u rel]
  omega

theorem gather40 (op : Opening40 s B) (one : sole s m d)
    (uv : u ≤ v) (vm : v ≤ m)
    (kick : ∃ k, u=k+1 ∧ ¬active s k d)
    (run : ∀ r, u ≤ r → r < m → active s r d)
    (ne : j ≠ d) (aj : active s v j)
    (pair : ∀ i, active s v i → i=j ∨ i=d)
    (dense : ∀ r, u ≤ r → r < v → 3 ≤ (moves s r).card)
    (prior : ∀ r, 91 ≤ r → r < u → 2 ≤ (moves s r).card)
    : (B:ℤ) + 3*(v:ℤ) ≤ high s v + u ∧
      ∃ n, 99 ≤ n ∧ n ≤ u ∧ (∀ k < n, 3 ≤ (moves s k).card) ∧
        (moves s n).card < 3 ∧
        (v < 2*B → (∃ c, sides j d c) ∧ lastIdle s v j ≤ n) := by
  classical
  have lagged : H s u d + back s u d + 1 ≤ (u:ℤ) := by
    have a := lag one
    have b := height_run (uv.trans vm) run
    have c := back_earlier39 s d (uv.trans vm)
    omega
  have ex : ∃ k, k < u ∧ (moves s k).card < 3 := by
    by_contra! many
    exact (not_le_of_gt (dense_no_lag39 s d many)) lagged
  let n := Nat.find ex
  obtain ⟨nu,two⟩ : n < u ∧ (moves s n).card < 3 := Nat.find_spec ex
  have early : ∀ k < n, 3 ≤ (moves s k).card :=
    fun k h => le_of_not_gt fun e => Nat.find_min ex h ⟨h.trans nu,e⟩
  obtain ⟨n99,price,_⟩ := op.2 n early two
  unfold excess39 at price
  have a₀ := over_span (s:=s) nu.le 2 (fun r l h => prior r (by omega) h)
  have up := high_three_window s u v uv dense
  refine ⟨by omega,n,n99,nu.le,early,two,?_⟩
  intro small
  have mod : 99 ≤ B := op.1
  have stable (k : ℕ) (ku : k ≤ u) (kb : k + 2 ≤ B) (i : D) :
      (k:ℤ) < H s k i + back s k i + 1 := by
    refine (maintained39 s k ?_).1 _ le_rfl i
    intro z low high'
    unfold surplusH
    rcases le_total z n with zn|nz
    · have x := high_three_window s 2 z low (fun r _ b => early r (by omega))
      have y := second_high s
      omega
    have x := over_span (s:=s) nz 2 (fun r l h => prior r (by omega) (by omega))
    omega
  have late : B-1 ≤ u := by
    by_contra! h
    exact (not_le_of_gt (stable u le_rfl (by omega) d)) lagged
  let p := lastIdle s v j
  have bill : high s v + u + p + 1 ≤ 4*(v:ℤ) := both_runs39 uv vm kick run ne pair
  have few : p + 2 ≤ B := by omega
  have old : p ≤ u := by omega
  have sep : ¬separated39 j d := by
    intro far
    have b := old_lag39 (r:=p) ne aj pair far (idle_bounds s v j).1 old uv
      (idle_bounds s v j).2.2 (Or.inr kick)
    exact (not_le_of_gt (stable p old few j)) b
  constructor
  · rcases positions j d ne with e|e|e|⟨e,_⟩
    · exact (sep (Or.inl e)).elim
    · exact ⟨right j,Or.inl ⟨e,rfl⟩⟩
    · exact ⟨left j,Or.inr ⟨by rw [e];fin_cases d <;> decide,rfl⟩⟩
    exact (sep (Or.inr e)).elim
  change p ≤ n
  by_contra! np
  have z := over_span (s:=s) np.le 2 (fun r l h => prior r (by omega) (by omega))
  have cont : ∀ k, p ≤ k → k < (B-1) → 3 ≤ (moves s k).card := by
    intro k pk smallk
    by_contra! sparse
    have a := (idle_bounds s v j).2.2 k pk (by omega)
    obtain ⟨r,eq,off⟩ : ∃ r, p=r+1 ∧ ¬active s r j := last_idle_step39 s v j (by omega)
    have many : ∀ z, n ≤ z → z < k → 2 ≤ (moves s z).card :=
      fun z l g => prior z (by omega) (by omega)
    have x : (k:ℤ) ≤ excess39 s n := by
      unfold excess39
      omega
    exact off (continuous_free39 many x sparse a r (by omega) (by omega))
  have g := high_three_window s p (B-1) (by omega) cont
  have q := over_span (s:=s) late 2 (fun r l h => prior r (by omega) h)
  omega

#print axioms gather40
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Charge40.lean

```lean
import Gather40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {L k B n t r u v p m : ℕ} {i j d a b c : D}

theorem weighted_age40 (op : Opening40 s B) (two : (moves s n).card < 3)
    (many : ∀ k < n, 3 ≤ (moves s k).card)
    (ne : i ≠ j) (ai : active s n i) (aj : active s n j)
    (pair : ∀ x, active s n x → x=i ∨ x=j)
    (old : lastIdle s n i ≤ lastIdle s n j) (side : sides i j c) :
    (B:ℤ)+2 ≤ 2*((lastIdle s n j:ℤ) + surplusH s n) ∧
    2*(B:ℤ) ≤ 2*((lastIdle s n j:ℤ) + surplusH s n) + 3*surplusH s n ∧
    (lastIdle s n j:ℤ) + surplusH s n + 1 ≤ H s n i ∧
    2*((lastIdle s n j:ℤ) + surplusH s n) ≤ H s n j + H s n c := by
  classical
  obtain ⟨kn,_,t,tn,clean,price⟩ := op.2 n many two
  let r := lastIdle s n j
  have rn : r ≤ n := (idle_bounds s n j).1
  have ri : ∀ k, r ≤ k → k < n → active s k i :=
    fun k l h => (idle_bounds s n i).2.2 k (old.trans l) h
  have rj : ∀ k, r ≤ k → k < n → active s k j := (idle_bounds s n j).2.2
  have kick : r=0 ∨ ∃ k, r=k+1 ∧ ¬active s k j :=
    (Nat.eq_zero_or_pos _).imp_right (last_idle_step39 s n j)
  have lo : 3*(n:ℤ) ≤ high s n := by
    have h := (positive39 s n (by omega) many).1
    unfold surplusH at h
    omega
  obtain ⟨z,short,bill⟩ := sparse_witness ne ai aj pair lo rn kick ri rj
  have cost := cost_window tn clean (fun k _ h => many k h) rn short
  have lower := price z
  dsimp [r] at cost
  refine ⟨by unfold surplusH at *; omega,by unfold surplusH at *;omega,?_⟩
  have ne' : c ≠ i ∧ c ≠ j := by
    rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases i <;> decide
  have ps := last_charge ne pair rn kick
  have off : ¬active s n c := fun z => (pair _ z).elim ne'.1 ne'.2
  have cap := open_side side ai aj off
  have bh := speed_bill ne pair rn kick rj
  have upper_j := bonus_upper s r j
  have smj : 2*M s n j - bonus j ≤ H s n j := short_step s n j
  have smc : 2*M s n c - bonus c ≤ H s n c := short_step s n c
  have hj := height_run rn rj
  have pos := both_endpoints side ai aj
  have boundH := need_pair s n ne
  have f := active_mass aj
  have fl : (2*bonus j-1)*((n:ℤ)%2) ≤ bonus j := offset_cap j n
  have sign := sign_pattern side
  unfold need at ps boundH
  change (r:ℤ) + surplusH s n + 1 ≤ H s n i ∧
    2*((r:ℤ) + surplusH s n) ≤ H s n j + H s n c
  unfold surplusH
  omega

theorem late_constraints39 (one : sole s m d) (uv : u ≤ v) (vm : v ≤ m)
    (kick : ∃ r, u=r+1 ∧ ¬active s r d)
    (run : ∀ r, u ≤ r → r < m → active s r d) (ne : j ≠ d)
    (aj : active s v j) (ad : active s v d)
    (pair : ∀ i, active s v i → i=j ∨ i=d)
    (big : (L:ℤ) + 3*(v:ℤ) ≤ high s v + u) (h : sides j d c) :
    2*(L:ℤ) + span s v j ≤ 2*(v:ℤ)+1 ∧
    (L:ℤ) + span s v j + span s v d ≤ 2*(v:ℤ) ∧
    (L:ℤ) + H s v j + bonus j ≤ H s v d + H s v c + 1 := by
  have rel : sides d j (opp c) ∧ sides (opp j) (opp c) (opp d) := by
    rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases j <;> unfold sides <;> decide
  have sign := sign_pattern h
  have demand := seed_older39 uv vm kick run ne pair big
  have capacity : (L:ℤ)-1 + H s v j + bonus j ≤ H s v d + H s v c := by
    have q : c ≠ j ∧ c ≠ d := by
      rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases j <;> decide
    have side := open_side h aj ad (fun aa => (pair _ aa).elim q.1 q.2)
    have hcost := last_charge ne pair uv (Or.inr kick)
    have len := height_run uv (fun r x y => run r x (y.trans_le vm))
    have v1 := bonus_upper s v (opp j)
    have v2 := bonus_upper s v (opp d)
    have v3 := bonus_upper s v (opp c)
    have v4 : 2*M s v d - bonus d ≤ H s v d := short_step s v d
    have v5 := bonus_upper s u d
    unfold need at hcost
    rw [side_mass s v h] at hcost
    rw [side_high s v h] at big
    omega
  have angle := corner s v rel.2
  rw [(opp_facts c).2,(opp_facts j).2] at angle
  have delay := lag one
  have eq : back s m d = M s m (opp d) + M s m (opp j) + M s m c := by
    unfold back
    rw [side_mass s m h]
    rcases rel.1 with ⟨e,f⟩|⟨e,f⟩ <;> rw [←e,←f] <;> ring
  rw [eq] at delay
  have len := height_run vm (fun r x y => run r (uv.trans x) y)
  have cap (i : D) : H s v i ≤ 2*M s m i + 1 - bonus i :=
    (height_mono s i vm).trans (bonus_upper s m i)
  have v1 := cap (opp d)
  have v2 := cap (opp j)
  have v3 := cap c
  have total : 2*(L:ℤ) + H s v j + H s v (opp j) ≤ 2*(v:ℤ)+1 := by omega
  unfold span
  omega

theorem tension_stays39 (nv : n ≤ v)
    (run : ∀ t, n ≤ t → t < v → active s t j) :
    tension39 s n j ≤ tension39 s v j := by
  have z := height_run nv run
  have a := height_mono s (opp j) nv
  have b := height_mono s (opp (left j)) nv
  have c := height_mono s (opp (right j)) nv
  let rel : sides j (left j) (right j) := Or.inl ⟨rfl,rfl⟩
  unfold tension39
  rw [side_high s n rel,side_high s v rel]
  omega

set_option maxHeartbeats 2500000 in
theorem cost40 (op : Opening40 s B) (one : sole s m d)
    (uv : u ≤ v) (vm : v ≤ m)
    (kick : ∃ k, u=k+1 ∧ ¬active s k d)
    (run : ∀ r, u ≤ r → r < m → active s r d)
    (ne : j ≠ d) (aj : active s v j) (ad : active s v d)
    (pair : ∀ i, active s v i → i=j ∨ i=d)
    (dense : ∀ r, u ≤ r → r < v → 3 ≤ (moves s r).card)
    (prior : ∀ r, 91 ≤ r → r < u → 2 ≤ (moves s r).card) :
    4*(B:ℤ) ≤ (v:ℤ) + excess39 s v + (high s v + u - 3*(v:ℤ)) := by
  classical
  obtain ⟨big,n,kn,nu,early,two,support⟩ :=
    gather40 op one uv vm kick run ne aj pair dense prior
  by_cases far : 2*B ≤ v
  · unfold excess39
    omega
  obtain ⟨⟨c,side⟩,pn⟩ := support (by omega)
  let L := (high s v + u - 3*(v:ℤ)).toNat
  have eq : (L:ℤ) = high s v + u - 3*(v:ℤ) := by unfold L;omega
  obtain ⟨a1,a2,a3⟩ := late_constraints39 (L:=L) one uv vm kick run ne aj ad pair
    (by omega) side
  have nv := nu.trans uv
  have ne_run : ∀ k, n ≤ k → k < v → active s k j :=
    fun k l h => (idle_bounds s v j).2.2 k (pn.trans l) h
  have jn : active s n j := nv.eq_or_lt.elim (fun e => e.symm ▸ aj) (ne_run n le_rfl)
  have lo : 3*(n:ℤ) ≤ high s n := by
    have h := (positive39 s n (by omega) early).1
    unfold surplusH at h
    omega
  have sign_j : 0 ≤ bonus j := by unfold bonus;split <;> simp
  have grow := height_run nv ne_run
  have old := height_mono s (opp j) nv
  have b := over_span (s:=s) nu 2 (fun k l h => prior k (by omega) h)
  have g := high_three_window s u v uv dense
  have bank := (op.2 n early two).2.1
  unfold excess39 at bank
  have many : ∀ r, n ≤ r → r < v → 2 ≤ (moves s r).card := by
    intro r l h
    rcases lt_or_ge r u with y|y
    · exact prior r (by omega) y
    exact le_trans (by decide) (dense r y h)
  have tmono := tension_stays39 nv ne_run
  have tight : high s n + H s n j - H s n d - H s n c - 2*n ≤ (v:ℤ) - u + 1 := by
    unfold tension39 at tmono
    rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> omega
  obtain ⟨i,ni,ai,both⟩ := companion39 lo two jn
  have orient : i=d ∨ i=c := by
    obtain ⟨a,e⟩ := first_adjacent39 s n early two
    have x : i ∈ moves s n := mem_filter.mpr ⟨mem_univ _,ai⟩
    have y : j ∈ moves s n := mem_filter.mpr ⟨mem_univ _,jn⟩
    rw [e] at x y
    have h : ∀ a i : D, i ∈ ({a,left a} : Finset D) → j ∈ ({a,left a} : Finset D) →
        i ≠ j → i=d ∨ i=c := by
      rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases j <;> decide
    exact h a i x y ni
  have jd := height_rate s n d
  have jc := height_rate s n c
  have qj := h_lo s n (opp j)
  have older {a : D} (side' : sides j i a) (ord : lastIdle s n j ≤ lastIdle s n i) :
      4*(B:ℤ) ≤ (v:ℤ) + excess39 s v + (high s v + u - 3*(v:ℤ)) := by
    obtain ⟨x,y,z,_⟩ := weighted_age40 op two early ni.symm jn ai
      (fun k h => (both k h).symm) ord side'
    unfold surplusH at x y z
    unfold span at a1
    unfold excess39
    omega
  rcases le_total (lastIdle s n j) (lastIdle s n i) with ord|ord
  · rcases orient with e|e
    · subst i; exact older side ord
    subst i
    exact older (a:=d) (side.elim (fun g => Or.inr ⟨g.2,g.1⟩)
      (fun g => Or.inl ⟨g.2,g.1⟩)) ord
  have lower (x : D) (hx : sides i j x) := weighted_age40 op two early ni ai jn both ord hx
  have delay := height_mono s (opp d) nv
  have old_j := h_lo s n (opp j)
  have sv : (v:ℤ) > excess39 s n := by
    have := both_runs39 uv vm kick run ne pair
    unfold excess39
    omega
  rcases orient with e|e
  · subst i
    have rel : sides d j (opp c) ∧ sides (opp j) (opp c) (opp d) := by
      rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases j <;> unfold sides <;> decide
    have angle := corner s n rel.2
    rw [(opp_facts c).2,(opp_facts j).2] at angle
    have sign : bonus (opp d) = bonus j := by
      rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases j <;> decide
    have mn : ¬active s n c := by
      intro act
      have z : c ≠ d ∧ c ≠ j := by
        rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases j <;> decide
      exact (both c act).elim z.1 z.2
    have miss := missing_rate39 nv many sv mn
    obtain ⟨x,y,_,z⟩ := lower _ rel.1
    have c0 := height_rate s n (opp c)
    unfold surplusH at x y z
    unfold excess39 at miss ⊢
    unfold span at a2
    omega
  subst i
  have rel : sides c j (opp d) := by
    rcases side with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases j <;> unfold sides <;> decide
  obtain ⟨x,y,_,w⟩ := lower _ rel
  have cv := height_rate s v c
  have dn := height_rate s n (opp d)
  unfold surplusH at x y w
  unfold excess39
  unfold span at a2
  omega

#print axioms cost40
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Reserve40.lean

```lean
import Charge40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {B m n : ℕ} {d : D}

theorem sole_floor40 (raw : Stage39 s) (op : Opening40 s B) (late : 99 ≤ m)
    (many : ∀ r, 99 ≤ r → r < m → 2 ≤ (moves s r).card)
    (one : sole s m d) : 4*(B:ℤ)+1 ≤ high s m - (m:ℤ) := by
  obtain ⟨u,v,j,ku,uv,vm,kick,run,ne,aj,ad,pair,big,dense,prior⟩ := extract39 raw late many one
  have z := cost40 op one uv vm kick run ne aj ad pair dense prior
  have floor : 99 ≤ v := by
    have := both_runs39 uv vm kick run ne pair
    omega
  have g := over_span (s:=s) vm 2 (fun i l h => many i (by omega) h)
  have y := run_end39 (uv.trans vm) kick run one
  unfold excess39 at z
  omega

theorem boundary40 (raw : Stage39 s) (op : Opening40 s B) (stop : Contained (play s m)) :
    4*B+2 ≤ (rim (burn s m)).card := by
  obtain ⟨n,late,many,d,one⟩ := first_single39 raw stop
  have z := sole_floor40 raw op late many one
  have f := final_cost stop one
  have x := total_bound s n
  unfold need at f
  omega

theorem no_sparse99 (op : Opening40 s B) : ∀ i < 99, 3 ≤ (moves s i).card := by
  classical
  by_contra! ex
  obtain ⟨l,h⟩ := Nat.find_spec ex
  have early : ∀ k < Nat.find ex, 3 ≤ (moves s k).card :=
    fun k g => le_of_not_gt fun t => Nat.find_min ex g ⟨g.trans l,t⟩
  exact (not_le_of_gt l) (op.2 _ early h).1

/-- Up to date 3B+1, we either still have three movers per date, or
the height sum exceeds twice the elapsed time by at least B. -/
theorem persistent40 (raw : Stage39 s) (op : Opening40 s B) (late : 99 ≤ n)
    (early : n ≤ 3*B+1) :
    (∀ r < n, 3 ≤ (moves s r).card) ∨
    ((B:ℤ) ≤ excess39 s n ∧
      (4*(B:ℤ)+1 ≤ high s n - (n:ℤ) ∨ ∀ r, 99 ≤ r → r < n → 2 ≤ (moves s r).card)) := by
  induction n,late using Nat.le_induction with
  | base => exact Or.inl (no_sparse99 op)
  | succ j h ih =>
    have step := high_step s j
    have paid : (B:ℤ) ≤ excess39 s j ∧
        (4*(B:ℤ)+1 ≤ high s j - (j:ℤ) ∨ ∀ r, 99 ≤ r → r < j → 2 ≤ (moves s r).card) ∨
        (∀ r < j+1, 3 ≤ (moves s r).card) := by
      rcases ih (by omega) with prev|prev
      · by_cases dense : 3 ≤ (moves s j).card
        · refine Or.inr ?_
          intro r hr
          rcases lt_or_eq_of_le (Nat.le_of_lt_succ hr) with l|l
          · exact prev r l
          exact l.symm ▸ dense
        exact Or.inl ⟨(op.2 _ prev (lt_of_not_ge dense)).2.1,Or.inr
          (fun r _ l => le_trans (by decide) (prev r l))⟩
      exact Or.inl prev
    rcases paid with ⟨g,z⟩|all'
    · right
      have amt := op.1
      unfold excess39 at *
      by_cases high : 4*(B:ℤ)+1 ≤ high s j - (j:ℤ)
      · have c := (advance_quota (s:=s) (n:=j) (q:=1) (by omega) (by decide)).2
        exact ⟨by omega,Or.inl (by omega)⟩
      have prior := z.resolve_left high
      have two : 2 ≤ (moves s j).card := by
        by_contra! tiny
        have f := need_bound s j
        have x := total_bound s j
        unfold need at f
        obtain ⟨p,hp⟩ := card_pos.mp (show 0 < (front s j univ).card by omega)
        obtain ⟨d,_,act⟩ := nonzero p hp
        apply high
        apply sole_floor40 raw op h prior (d:=d)
        refine ⟨act,?_⟩
        intro i a
        by_contra ne
        have large : 1 < (moves s j).card := one_lt_card.mpr
          ⟨i,mem_filter.mpr ⟨mem_univ _,a⟩,d,mem_filter.mpr ⟨mem_univ _,act⟩,ne⟩
        omega
      refine ⟨by omega,Or.inr ?_⟩
      intro i hi hj
      rcases lt_or_eq_of_le (Nat.le_of_lt_succ hj) with l|l
      · exact prior i hi l
      exact l.symm ▸ two
    exact Or.inl all'

theorem steady40 (raw : Stage39 s) (op : Opening40 s B) (late : 99 ≤ n)
    (early : n ≤ 3*B+1) : min (n+18:ℤ) B ≤ excess39 s n := by
  rcases persistent40 raw op late early with dense|price
  · have h := (bridge91 raw).1
    have g := high_three_window s 99 n late (fun i _ h => dense i h)
    unfold excess39
    omega
  exact le_trans (min_le_right _ _) price.1

theorem progress40 (raw : Stage39 s) (op : Opening40 s B)
    {q k : ℕ} (rate : B+1 = 2*q) (base : k+18 = B) (start : 99 ≤ k) :
    (burn s k).card + (3*B+1-k)*q + q*(q+1) ≤ (burn s (4*B+2)).card := by
  have gain (n : ℕ) (kn : k ≤ n) (hn : n ≤ 3*B+1) :
      (burn s k).card + (n-k)*q ≤ (burn s n).card := by
    induction n,kn using Nat.le_induction with
    | base => simp
    | succ t h ih =>
      have g := steady40 raw op (start.trans h) (by omega)
      unfold excess39 at g
      have z := (advance_quota (s:=s) (n:=t) (q:=q) (by omega) (by omega)).1
      have y := ih (by omega)
      rw [show t+1-k=t-k+1 by omega,add_mul,one_mul]
      omega
  have carried := gain (3*B+1) (by omega) le_rfl
  have f := steady40 raw op (show 99 ≤ 3*B+1 by omega) le_rfl
  unfold excess39 at f
  have tail := taper (s:=s) (n:=3*B+1) q (by omega)
  rw [show 3*B+1+2*q=4*B+2 by omega] at tail
  omega

#print axioms boundary40
#print axioms progress40
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Fixed40.lean

```lean
import Reserve40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {B q n t r v j : ℕ} {a b c d i : D}

/-- At two consecutive sparse dates, a new companion forces exactly
the same lag test as an immediate drop to one mover. -/
theorem fresh_companion40 (ne : a ≠ b) (aa : active s (t+1) a) (ab : active s (t+1) b)
    (pair : ∀ x, active s (t+1) x → x=a ∨ x=b) (fresh : ¬active s t b) :
    H s (t+1) a + back s (t+1) a + 1 ≤ ((t+1:ℕ):ℤ) := by
  have kick : ∃ k, t+1=k+1 ∧ ¬active s k b := ⟨t,rfl,fresh⟩
  by_cases sep : separated39 a b
  · exact old_lag39 ne aa pair sep le_rfl le_rfl le_rfl (fun _ g h => by omega) (Or.inr kick)
  have sides' : ∃ c, sides a b c := by
    rcases positions a b ne with e|e|e|⟨e,_⟩
    · exact (sep (Or.inl e)).elim
    · exact ⟨right a,Or.inl ⟨e,rfl⟩⟩
    · exact ⟨left a,Or.inr ⟨by rw [e];fin_cases b <;> decide,rfl⟩⟩
    exact (sep (Or.inr e)).elim
  obtain ⟨c,h⟩ := sides'
  have off : ¬active s (t+1) c := by
    have g : c ≠ a ∧ c ≠ b := by
      rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> decide
    exact fun ac => (pair _ ac).elim g.1 g.2
  have cost := last_charge ne pair le_rfl (Or.inr kick)
  have bound := open_side h aa ab off
  unfold need at cost
  unfold back
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> omega

theorem unchanged40 (first : (moves s t).card = 2) (next : (moves s (t+1)).card = 2)
    (high' : 0 ≤ excess39 s (t+1)) (good : ∀ i ∈ moves s t, 1 ≤ tension39 s t i) :
    moves s (t+1) = moves s t ∧ ∀ i ∈ moves s (t+1), 1 ≤ tension39 s (t+1) i := by
  have extend (i : D) (h : i ∈ moves s t) : 1 ≤ tension39 s (t+1) i := by
    have act := (mem_filter.mp h).2
    apply (good i h).trans
    exact tension_stays39 (s:=s) (j:=i) (show t ≤ t+1 by omega)
      (fun k a b => by rw [show k=t by omega];exact act)
  have sub : moves s (t+1) ⊆ moves s t := by
    intro b hb
    have ab := (mem_filter.mp hb).2
    by_contra off
    have inactive : ¬active s t b := fun x => off (mem_filter.mpr ⟨mem_univ _,x⟩)
    obtain ⟨a,ne,aa⟩ : ∃ a, a ≠ b ∧ active s (t+1) a := by
      by_contra! bad
      have tiny : moves s (t+1) ⊆ {b} := by
        intro x hx
        exact mem_singleton.mpr (of_not_not fun e => bad _ e (mem_filter.mp hx).2)
      have z := card_le_card tiny
      rw [card_singleton] at z
      omega
    have pair : ∀ x, active s (t+1) x → x=a ∨ x=b := by
      have sub' : ({a,b} : Finset D) ⊆ moves s (t+1) := by
        intro x e
        rcases mem_insert.mp e with rfl|g
        · exact mem_filter.mpr ⟨mem_univ _,aa⟩
        exact (mem_singleton.mp g).symm ▸ hb
      have eq := eq_of_subset_of_card_le sub' (by simp [ne,next])
      intro x h
      have z : x ∈ moves s (t+1) := mem_filter.mpr ⟨mem_univ _,h⟩
      rw [←eq] at z
      simpa using z
    have claim := fresh_companion40 ne aa ab pair inactive
    have old : active s t a := by
      by_contra no
      have end' : t < lastIdle s (t+1) a :=
        lt_of_not_ge fun l => no ((idle_bounds s (t+1) a).2.2 t l (by omega))
      have charge := both_runs39 (le_refl (t+1)) (le_refl (t+1))
        ⟨t,rfl,inactive⟩ (fun _ l h => by omega) ne pair
      unfold excess39 at high'
      omega
    have h := extend a (mem_filter.mpr ⟨mem_univ _,old⟩)
    have price := tension_lag39 s (t+1) a
    have : 0 ≤ bonus a := by unfold bonus;split <;> simp
    omega
  exact ⟨eq_of_subset_of_card_le sub (by omega),fun i h => extend i (sub h)⟩

#print axioms unchanged40
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Quota40.lean

```lean
import Fixed40
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset
variable {s : Strategy} {B q n t r v j : ℕ} {a b c d i : D}

theorem fixed_interval40 (prior : ∀ k < n, 3 ≤ (moves s k).card)
    (nt : n ≤ t) (two : ∀ k, n ≤ k → k ≤ t → (moves s k).card = 2) :
    ∃ a, ∀ k, n ≤ k → k ≤ t → moves s k = {a,left a} := by
  have few := two n le_rfl nt
  obtain ⟨a,e⟩ := first_adjacent39 s n prior (by omega)
  have late : 1 ≤ n := by
    by_contra! h
    rw [show n=0 by omega] at few
    have := initial s
    omega
  obtain ⟨sur,good⟩ := positive39 s n late prior
  have step (k : ℕ) (nk : n ≤ k) (kt : k ≤ t) :
      moves s k = {a,left a} ∧ ∀ i ∈ moves s k, 1 ≤ tension39 s k i := by
    induction k,nk using Nat.le_induction with
    | base => exact ⟨e,fun i _ => good i⟩
    | succ x hx ih =>
      have nz : 0 ≤ excess39 s (x+1) := by
        have z := over_span (s:=s) (show n ≤ x+1 by omega) 2
          (fun k l h => (two k l (by omega)).ge)
        unfold surplusH at sur
        unfold excess39
        omega
      obtain ⟨pair,health⟩ := ih (by omega)
      obtain ⟨eq,still⟩ := unchanged40 (two x hx (by omega)) (two _ (by omega) kt) nz health
      exact ⟨eq.trans pair,still⟩
  exact ⟨a,fun k l h => (step k l h).1⟩

theorem advance_pair40 (pair : moves s t = {a,left a}) :
    excess39 s (t+1) + 2 ≤ 2*need s (t+1) := by
  have x : a ∈ moves s t := by rw [pair];simp
  have y : left a ∈ moves s t := by rw [pair];simp
  have h := (mem_filter.mp x).2
  have g := (mem_filter.mp y).2
  have cap := need_pair s (t+1) (different a).1.symm
  let rel : sides a (left a) (right a) := Or.inl ⟨rfl,rfl⟩
  have mass' := both_endpoints rel h g
  have signs := sign_pattern rel
  have x₁ := bonus_upper s (t+1) a
  have x₂ := bonus_upper s (t+1) (left a)
  have y₁ := height_change s t a
  have y₂ := height_change s t (left a)
  unfold active at h g
  unfold excess39
  omega

theorem high_count40 (raw : Stage39 s) (op : Opening40 s B)
    (late : 99 ≤ j) (started : B ≤ j+17) (cap : j ≤ 3*B) :
    (B:ℤ) + 2 ≤ 2*need s j := by
  classical
  have base := (bridge91 raw).1
  have typical : high s j ≤ 2*need s j + 2*j - 1 := by
    have := total_bound s j
    unfold need
    omega
  by_cases high : (B:ℤ) < excess39 s j
  · unfold excess39 at high
    omega
  have ex : ∃ n, n < j ∧ (moves s n).card < 3 := by
    by_contra! dense
    have z := high_three_window s 99 j late (fun r _ h => dense r h)
    unfold excess39 at high
    omega
  let n := Nat.find ex
  obtain ⟨nj,small⟩ : n < j ∧ (moves s n).card < 3 := Nat.find_spec ex
  have prior : ∀ k < n, 3 ≤ (moves s k).card :=
    fun k h => le_of_not_gt fun e => Nat.find_min ex h ⟨h.trans nj,e⟩
  obtain ⟨n99,start,_⟩ := op.2 n prior small
  have result := persistent40 raw op late (by omega)
  have keep := result.resolve_left (fun dense => (not_le_of_gt small) (dense n nj))
  have many : ∀ r, 99 ≤ r → r < j → 2 ≤ (moves s r).card :=
    keep.2.resolve_left (by unfold excess39 at high;omega)
  obtain ⟨t,et⟩ : ∃ t, j=t+1 := Nat.exists_eq_succ_of_ne_zero (by omega)
  subst j
  have two (k : ℕ) (nk : n ≤ k) (kt : k ≤ t) : (moves s k).card = 2 := by
    have x := over_span (s:=s) nk 2 (fun r l h => many r (by omega) (by omega))
    have y := over_span (s:=s) (show k+1 ≤ t+1 by omega) 2 (fun r l h => many r (by omega) h)
    have z := high_step s k
    have w := many k (by omega) (by omega)
    unfold excess39 at high start
    omega
  obtain ⟨a,pair⟩ := fixed_interval40 prior (show n ≤ t by omega) two
  have := advance_pair40 (pair t (by omega) le_rfl)
  omega

#print axioms fixed_interval40
#print axioms high_count40
end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Results40.lean

```lean
import Quota40
import Coupled135

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Align
open Finset Front Deadlines Checker Load
variable {s : Strategy} {m : ℕ}

theorem opening135 (initial : Reached s 0) : Opening40 s 135 := by
  classical
  refine ⟨by decide,?_⟩
  intro n many two
  have ex : ∃ t, t < n ∧ splitAt s t := by
    by_contra bad
    exact (not_le_of_gt two) (before_split s n (fun k h g => bad ⟨k,h,g⟩))
  let t := Nat.find ex
  obtain ⟨tn,sp⟩ : t < n ∧ splitAt s t := Nat.find_spec ex
  have clean : ∀ k < t, ¬splitAt s k :=
    fun k h g => Nat.find_min ex h ⟨h.trans tn,g⟩
  obtain ⟨surplus,cost,early⟩ := boost39 initial clean sp
  have late : 100 ≤ n := le_of_not_gt (fun h => (not_le_of_gt two) (early n h))
  have growth := high_three_window s t n tn.le (fun k _ h => many k h)
  obtain ⟨launch,tariff⟩ := coupled135 initial clean sp tn.le (fun k _ h => many k h) two
  unfold surplusH at launch surplus
  refine ⟨by omega,by unfold excess39;omega,t,tn.le,clean,?_⟩
  intro i
  have := cost i
  have y := tariff i
  unfold surplusH at y ⊢
  omega

theorem guards542 (stop : Contained (play s m)) : 542 ≤ (rim (burn s m)).card := by
  obtain ⟨A,ok,nf,pos⟩ := small_boundary stop (le_refl _)
  obtain ⟨q,n,h,g,run,_⟩ := realize_normal ok 17
  have reached := low ⟨ok.1,fun j _ => (ok.2 j).1⟩ nf pos run
  exact (boundary40 (verified39 reached) (opening135 reached) h).trans g

theorem date542 (stop : Contained (play s m)) : 542 ≤ m :=
  (guards542 stop).trans ((card_le_card (rim_walls stop)).trans (walls_card s m))

set_option maxRecDepth 4000 in
set_option maxHeartbeats 1800000 in
theorem rise29090 (initial : Reached s 0) :
    29090 + freed s 18 ≤ (burn s 542).card := by
  have o := verified39 initial
  have op := opening135 initial
  have h : strong s 117 := by
    intro n hn lo
    rcases le_total n 99 with l|l
    · exact (bridge91 o).2.2 n l lo
    have g := steady40 o op l (by omega)
    unfold excess39 at g
    unfold surplusH
    omega
  have z := early_size h (le_refl _)
  have a := freed_mono s (show 18 ≤ 117 by decide)
  have first := steady40 o op (show 99 ≤ 117 by decide) (by decide)
  unfold excess39 at first
  have jump := (advance_quota (s:=s) (n:=117) (q:=68) (by omega) (by decide)).1
  change (burn s 117).card + 68 ≤ (burn s 118).card at jump
  have gain (n : ℕ) (late : 118 ≤ n) (cap : n ≤ 406) :
      (burn s 118).card + (n-118)*69 ≤ (burn s n).card := by
    induction n,late using Nat.le_induction with
    | base => simp
    | succ j lo ih =>
      have u := ih (by omega)
      have y := high_count40 o op (show 99 ≤ j by omega) (by omega) (by omega)
      have f := count_new s j
      omega
  have b := gain 406 (by decide) le_rfl
  have end' := steady40 o op (show 99 ≤ 406 by decide) (by decide)
  unfold excess39 at end'
  have tail := taper (s:=s) (n:=406) 68 (by omega)
  change (burn s 406).card + 4692 ≤ (burn s 542).card at tail
  have c : earlySize 117 = 4458 := by decide
  omega

theorem surplus29090 (s : Strategy) : 29090 + freed s 18 ≤ (burn s 542).card := by
  obtain ⟨A,p,o,fits,nf,pos,plays,cost⟩ := fixed_date s 542 (by decide)
  have initial : Reached p 0 := low ⟨o,fun t e => fits t (by omega)⟩ nf pos
    (fun _ h => plays _ (by omega))
  have z := rise29090 initial
  omega

theorem sites29090 (s : Strategy) : 29090 ≤ (burn s 542).card := by
  have := surplus29090 s
  omega

#print axioms opening135
#print axioms guards542
#print axioms date542
#print axioms surplus29090
#print axioms sites29090
end Bio.hexagonal_grid_firefighter_one_per_turn.Align
```

## Time40.lean

```lean
import Boost40

namespace Bio.hexagonal_grid_firefighter_one_per_turn.Front
open Finset Align
variable {s : Strategy} {t : ℕ} {a b c : D}

private theorem time_cases40 (late : 38 ≤ t) (bad : t<40) :
    (t:ℤ)=38 ∨ (t:ℤ)=39 := by omega

private theorem time_fraction40 (p : ℤ) (f : 2*p=17) : False := by omega

private theorem time_round40 (n x p : ℤ)
    (h : 18 ≤ n ∧ n ≤ 19 ∧ x = 1 ∧ 17 ≤ 2*p ∧ 2*p ≤ 19)
    (d : ℤ) (stamp : (t:ℤ)=39) (run : d+n=x+t)
    (par : (t:ℤ)%2=d%2) : n=19 ∧ p=9 := by omega

private theorem time_odd40 (x : ℤ) (stamp : (t:ℤ)=39) (par : (t:ℤ)%2=x%2)
    (h : x=36) : False := by omega

set_option maxHeartbeats 25000000 in
theorem time40 (p : pattern s t a b c) (prior : ∀ k < t, ¬splitAt s k)
    (late : 38 ≤ t) (qn : 18 ≤ surplusH s (lastIdle s t (opp a)))
    (win : 18 ≤ high s (lastIdle s t (opp a)) + span s (lastIdle s t (opp a)) a -
        4*(lastIdle s t (opp a):ℤ)) : 40 ≤ t := by
  by_contra! bad
  let n := lastIdle s t (opp a)
  let u := lastIdle s t a
  have v := (run_order p prior).1
  have nu := (run_order p prior).2.le
  have ut := (idle_bounds s t a).1
  have nt := (idle_bounds s t (opp a)).1
  have cu : ∀ k < u, ¬splitAt s k := fun k e => prior k (e.trans_le ut)
  have nSum := side_high s n p.1
  have uSum := side_high s u p.1
  have tSum := side_high s t p.1
  have ud := uninterrupted nu ut
  have td := idle_run s t (opp a)
  have ub := uninterrupted (v.le.trans nu) ut
  have tb := uninterrupted v.le nt
  have ta := idle_run s t a
  have ug := rate_from s (opp c) nu
  have tg := rate_from s (opp c) ut
  have te := height_mono s (opp b) ut
  have tc := height_mono s c ut
  have uc := height_mono s c nu
  have ue := height_mono s (opp b) nu
  have ua := height_mono s a nu
  have na := height_rate s n a
  have ng := height_rate s n (opp c)
  have gc := height_rate s t (opp c)
  have ea := other_axes s a nu cu
  have wa := reserve_span s a nu cu
  have wb := reserve_span s b nu cu
  have wc := reserve_span s c nu cu
  have qt : surplusH s u + t ≤ surplusH s t + u := by
    have z0 := other_axes s a ut prior
    unfold surplusH
    unfold baseH at ta
    unfold u
    omega
  have ma := active_mass p.2.1
  have mb := active_mass p.2.2.1
  have md := active_mass p.2.2.2.1
  have pa := lower_bill s t a
  have pd := lower_bill s t (opp a)
  have me := bonus_upper s t (opp b)
  have mc := bonus_upper s t c
  have mg' : 2*M s t (opp c)-bonus (opp c) ≤ H s t (opp c) := short_step s t _
  have mg := bonus_upper s t (opp c)
  have pb := bill_nonneg s t b
  obtain ⟨fA,fD,f0,_,fb⟩ := split_accounts p
  obtain ⟨fAB,fBD,_⟩ := joint_accounts39 p
  have angleG := sharp_corner39 s n
    (show sides (opp b) c (opp a) from by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide)
  have angleE := sharp_corner39 s n p.1
  have angleE' := sharp_corner39 s n
    (show sides (opp c) b (opp a) from by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide)
  have angleA := sharp_corner39 s n
    (show sides (opp b) (opp a) c from by
      rcases p.1 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases a <;> unfold sides <;> decide)
  rw [(opp_facts a).2,(opp_facts b).2] at angleA
  rw [(opp_facts b).2,(idle_bounds s t (opp a)).2.1] at angleG
  rw [(opp_facts c).2,(idle_bounds s t (opp a)).2.1] at angleE'
  have mm : M s n c ≤ M s t c := peak_mono _ _ nt
  have loss := idle_loss p.2.1 ((middle_positive p).trans (run_order p prior).2)
  have off := offset_cap a t
  have pos : 0 ≤ bonus a := by unfold bonus; split <;> decide
  have one : bonus a ≤ 1 := by unfold bonus; split <;> decide
  obtain ⟨bb,bc,bd,be,bg,_⟩ := sign_pattern p.1
  rw [bb] at mb
  rw [bc] at mc
  rw [bd] at md pd fD fAB fBD
  rw [be] at me
  rw [bg] at mg mg'
  have qu := high_three_window s n u nu
    (fun i _ g => before_split s i (fun j l => prior j (l.trans (g.trans_le ut))))
  have zeroE := nonneg s t (opp b)
  have zeroD := bill_nonneg s t (opp a)
  have zeroA := bill_nonneg s t a
  have zeroC := nonneg s t c
  have zeroH := h_lo s t (opp b)
  have zeroN := h_lo s (lastIdle s t (opp a)) (opp a)
  have lossD := idle_loss p.2.2.2.1 (middle_positive p)
  unfold baseH at lossD
  have ug' := height_rate s (lastIdle s t a) (opp c)
  have nb := height_rate s (lastIdle s t (opp a)) b
  have eu := other_axes s b nu cu
  have ec := other_axes s c nu cu
  have nd : bonus a ≤ H s n (opp a) := by
    rcases (sign_pattern p.1).2.2.2.2.2 with e|e
    · rw [e]
      exact h_lo s n _
    have h : opp a ∉ ({0,1,2} : Finset D) := by fin_cases a <;> simp [opp,bonus] at e ⊢
    rw [e]
    exact (minus_one s (opp a) h).trans (height_mono s _ (middle_positive p))
  have ne := height_mono s (opp b) nt
  have un := height_mono s c nt
  simp only [offsetH, surplusH, span, baseH, n, u] at nSum uSum ud td ub tb ta ug tg te tc uc ue ua na ng ea wa wb wc qt pa pd angleG angleE angleE' angleA mm loss off qn qu nd win
  have par := move_parity p.2.2.2.1
  have ap := move_parity p.2.1
  rcases time_cases40 late bad with tt|tt
  · have z : (2*bonus a - 1)*((t:ℤ)%2) = 0 := by rw [tt];norm_num
    have f : 2*paid s t a = 17 := by
      apply le_antisymm <;> linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
      ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,mg',pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,
      mm,loss,off,pos,one,qn,qu,zeroE,zeroD,zeroA,zeroC,zeroH,zeroN,lossD,ug',nb,eu,ec,win,nd,ne,un,tt,z]
    exact time_fraction40 _ f
  have z : (2*bonus a - 1)*((t:ℤ)%2) = 2*bonus a - 1 := by rw [tt];norm_num
  have h : 18 ≤ (lastIdle s t (opp a):ℤ) ∧ (lastIdle s t (opp a):ℤ) ≤ 19 ∧
      H s (lastIdle s t (opp a)) (opp a) = 1 ∧
      17 ≤ 2*paid s t a ∧ 2*paid s t a ≤ 19 := by
    refine ⟨?_,?_,le_antisymm ?_ ?_,?_,?_⟩
    all_goals linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
      ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,mg',pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,
      mm,loss,off,pos,one,qn,qu,zeroE,zeroD,zeroA,zeroC,zeroH,zeroN,lossD,ug',nb,eu,ec,win,nd,ne,un,tt,z]
  obtain ⟨nn,pp⟩ := time_round40 _ _ _ h _ tt td par
  have aa : H s t a = 36 := by
    apply le_antisymm <;> linarith only [nSum,uSum,tSum,ud,td,ub,tb,ta,ug,tg,te,tc,uc,ue,ua,na,ng,gc,
      ea,wa,wb,wc,qt,ma,mb,md,pa,pd,me,mc,mg,mg',pb,fA,fD,f0,fb,fAB,fBD,angleG,angleE,angleE',angleA,
      mm,loss,off,pos,one,qn,qu,zeroE,zeroD,zeroA,zeroC,zeroH,zeroN,lossD,ug',nb,eu,ec,win,nd,ne,un,tt,z,nn,pp]
  exact time_odd40 _ tt ap aa

theorem first40 (initial : Reached s 0) (early : ∀ i < t, ¬splitAt s i)
    (sp : splitAt s t) : 40 ≤ t := by
  obtain ⟨a,b,c,p⟩ := orient sp
  obtain ⟨ku,late,_⟩ := Align.first initial p early
  have ut := (idle_bounds s t a).1
  have nt := (idle_bounds s t (opp a)).1
  have qu := (q17 initial (t:=lastIdle s t a)
    (fun i h => early i (h.trans_le ut)) (by omega)).1
  have bound := middle_time39 p early
  obtain ⟨qn,wn⟩ := q17 initial (t:=lastIdle s t (opp a))
    (fun i h => early i (h.trans_le nt)) (by omega)
  have w := wn a
  unfold bonus_width at w
  exact time40 p early late qn (by omega)

#print axioms first40

end Bio.hexagonal_grid_firefighter_one_per_turn.Front
```

## Scope40.lean

```lean
import Linear
import Results40
/-! A budget-dependent bound on the simulation length. -/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Geom
open Finset Deadlines Align Front Load
variable {s : Strategy} {m K d : ℕ}

/-- If t is still live, a further step must fit into the
    geometric horizon. Thus the final sum of widths is at most d-3. -/
theorem live_gap (stop : Contained (play s m)) (budget : (rim (burn s m)).card ≤ K)
    (early : 542 ≤ 3*K-d) (late : ¬Contained (play s (3*K-d))) :
    18*K + 171279 + 6*freed s 18 ≤ d^2 := by
  let w := widths (burn s m)
  have pos := (line_upper stop budget (le_refl _)).1
  have cut : 3*K-d < 3*K-w-3+1 := lt_of_not_ge (fun h => late (persist pos h))
  have sep : w+3 ≤ d := by omega
  have step := slopes late early
  have lo := surplus29090 s
  have up := card_le_card (Deadlines.upper stop (3*K-d))
  have area : 6*(burn s m).card ≤ w^2 := squared s m
  have sq : w^2 + 6*d ≤ d^2 + 9 := by
    have r : 3 ≤ d := by omega
    obtain ⟨j,hj⟩ := Nat.exists_eq_add_of_le r
    have hw : w^2 ≤ j^2 := Nat.pow_le_pow_left (by omega) 2
    rw [hj]
    calc
      _ ≤ j^2 + 6*(3+j) := Nat.add_le_add_right hw _
      _ = _ := by ring
  omega

theorem horizon_gap (stop : Contained (play s m)) (budget : (rim (burn s m)).card ≤ K)
    (early : 542 ≤ 3*K-d) (save : d^2 < 18*K + 171279 + 6*freed s 18) :
    Contained (play s (3*K-d)) ∧ burn s (3*K-d) = burn s m := by
  have done' : Contained (play s (3*K-d)) := by
    by_contra late
    exact save.not_ge (live_gap stop budget early late)
  exact ⟨done',Subset.antisymm (Deadlines.upper stop _) (Deadlines.upper done' _)⟩

theorem horizon425 (stop : Contained (play s m)) (budget : (rim (burn s m)).card ≤ K) :
    Contained (play s (3*K-425)) ∧ burn s (3*K-425) = burn s m := by
  have := (guards542 stop).trans budget
  exact horizon_gap stop budget (by omega) (by omega)

#print axioms live_gap
#print axioms horizon_gap
#print axioms horizon425
end Bio.hexagonal_grid_firefighter_one_per_turn.Geom
```
