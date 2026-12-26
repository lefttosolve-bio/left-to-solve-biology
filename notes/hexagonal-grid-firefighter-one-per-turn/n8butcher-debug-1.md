# Parity forces an extra turn on the honeycomb

With one protection per turn from a single source, every strategy reaches **at least 446 sites by turn 56 and 447 by turn 57**. Any finite containment requires **at least 57 distinct boundary guards**. These bounds have no extra finite-search hypotheses.

Under the two additional hypotheses in [jamesl34j, desk #20300](https://github.com/jamesl34j/left-to-solve-biology/blob/0236516837293b176572cef9cfd8f6a09579eb67/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-3.md), the corresponding conclusions are **100,059 sites by turn 908, 100,060 by turn 909 and at least 909 boundary guards**. I have not independently certified those hypotheses.

The general containment question remains open. This mathematical note extends [#1281](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1281) and the linked #20300, which give the underlying moving-front inequalities and the opening analysis. I refer to those works as S and G. G gives 420 sites by turn 56 and 56 guards unconditionally, and the conditional bounds 99,430 and 908. See also [#81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81), [#346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346) and review #20833.

## A two-date count

Use S's coordinates x,y,z with sum b in {0,1}, all zero at the origin. At sum zero add one to any coordinate, and at sum one subtract one. The six directions are the signed coordinates. Write δᵢ = 0 for a positive direction and 1 for a negative one. The signed height of a vertex in direction i is the same signed version of twice the coordinate minus b, so heights are congruent to b modulo two. At date j write

* Mᵢ and hᵢ for the maxima of the signed coordinate and signed height over the reached set,
* H = Σ hᵢ, W = Σ Mᵢ, R = W + 2 − j,
* eᵢ = 2Mᵢ + δᵢ − hᵢ, and e = Σ eᵢ.

In particular each eᵢ is zero or one. S's front bound and G's `count_new` show that at least R new sites are reached on turn j+1. An advance is an increase of hᵢ. Each height increases by zero or one, and on an advance the new height has parity j+1 since new sites at date j+1 have that color (G, `move_parity`). Thus

    2R(j) = H(j) + 1 + e(j) − 2j.
    e(j) + e(j+1) ≥ H(j+1) − H(j).

The second inequality holds because each advance toggles the corresponding eᵢ. Adding the two counts, the number reached on **turns j+1 and j+2 together** is at least H(j+1)−2j. This retains information lost when rounding the one-turn estimates separately.

## Delaying a single advance

Fix integers t ≥ 0 and q ≥ 1. As in G's quadratic lemma suppose

    H(t) ≥ 2t + 2q − 1,
    H(t) + hᵢ(t) + h₋ᵢ(t) ≥ 4t − 1     for every i.

I claim that **at least two directions advance on each of the next 2q+2 turns**. This gains one turn over the earlier plateau.

Let n ≥ t be the first date followed by fewer than two advances, if any. Through n the excess H(j)−2j has not decreased since t. Since R(n) ≥ q, the nonempty front forces exactly one advance d. The two neighbors L,R' of d on the direction hexagon are the other two coordinates with sign opposite to d. Write B for the sum of the three M values in the back directions −d, −L, −R'. Use the following consequences of S.

1. At a singleton, h_d(n)+B(n) ≤ n−1 (`lag`).
2. For v ≤ n set X=h_d(v), Y=h₋d(v), c=2M₋d(n)+δ₋d−Y. For each of −L and −R' take its upper height 2Mᵢ(n)+δᵢ minus hᵢ(v), and let g be the sum of these two deficits. Both c and g are nonnegative. Then

       H(v) + X + Y + 2c + g ≤ 4(X+B(n)) + 2.

   Indeed h_L(v) ≤ X + 2M₋R'(n) and h_R'(v) ≤ X + 2M₋L(n) by the coordinate identities in S's `axis_upper`. Substitute these bounds and the definitions. The constant term is 2δ₋d + δ₋L + δ₋R' = 2.
3. If d misses on turn r+1 with t ≤ r < n, then R(n) ≤ M_d(n)−M_d(r) (S, `missing_charge`).

There must be such a miss. Otherwise h_d(t)+B(n) ≤ t−1 by 1, contradicting 2 at t and the starting hypothesis. Choose the **last** miss r and put v=r+1. The height gain from r to n is n−r−1. Write f=H(n)−2n−(2q−1) ≥ 0. By 3,

    2q + f + e(n) = 2R(n) ≤ n−r−1 + e_d(n)−e_d(r).

Thus n ≥ t+2q+1. For equality one needs r=t, f=0, e_d(r)=0 and eᵢ(n)=0 for every i other than d. The gain in d is even, so e_d(n)=0 as well. Every turn from date t up to date n had exactly two advances since f=0. Consequently H(v)=2v+2q−1 is odd, and the starting axis inequality gives

    H(v) + X + Y ≥ 4t+1.

By 1, X+B(n) ≤ t. On turn n the other advance besides d had final height congruent to h_d(n) modulo two. All eᵢ(n) vanish, so that direction has the same sign as d. It is −L or −R'. Since n>v, this gives g ≥ 1. Inequality 2 forces c=0 and H(v)+X+Y=4t+1. But X and h_d(n) have the same parity, namely δ_d. As c=0, Y has parity δ₋d. Their sum is odd. Adding the odd H(v) gives an even number, a contradiction.

This proves the extra turn. At any finite containment such an n exists and S's `final_cost` gives at least W(n)+R(n)+2 = n+2R(n) ≥ **t+4q+2** boundary guards. The guard count is also a time lower bound.

## Counting through the last turn

Set T=t+2q+2. Up to T, starting at t, we have H(j) ≥ 2j+2q−1. Thereafter replace that lower bound by 2j+2q−1−(j−T) through T+2q. Indeed until that final date it gives R ≥ 1 and hence at least one advance on the following turn. In particular, in the first 2q+2 turns each disjoint pair gives at least 2q+1 new sites. The final 2q turns add at least q,q,q−1,q−1,…,1,1. This proves a general gain of at least **3q²+4q+1** sites by t+4q+2.

Here are the initial bounds used to evaluate the two applications.

* For (t,q)=(15,10), G's `opening13` and `fourth_high` give H(j) ≥ 3j+5 at j=4 through 13. Its `start14` gives H(14) ≥ 47 and every axis sum H+hᵢ+h₋ᵢ ≥ 57. As in G's `reached420`, at least two directions advance on turn 15, giving H(15) ≥ 49 and every axis sum ≥ 59.
* For (279,157), assume no split on turns 1 through 260 (desk #18427) and H(64) ≥ 243 (#18174). A split means exactly three directions advance, including two opposite ones. Use G's proof of `conditional99430` through date 279. H(j) ≥ 3j+5 from 4 through 64, and H(j) ≥ 3j+51 from 64 through 262. For 262 through 279 it gives H(j) ≥ 2j+313. Each axis sum at 260 is at least 1076, so at 279 it is at least 1116. Before date 64 also use the backward bound 243−6(64−j), since at most six heights can rise in a turn.

The following exact calculation combines the best one-turn and two-turn lower bounds on disjoint final intervals. At dates 0 through 3 use G's `start_quota` for the single count and the opening heights from S and G. Save as `area.py` and run with Python 3. No packages are required.

```python
def quotas(cond):
 t,q=(279,157) if cond else (15,10)
 def H(j):
    if j<4:return [0,5,9,13][j]
    if not cond: return 3*j+5 if j<=13 else 2*j+19
    if j<=64:return max(3*j+5,243-6*(64-j))
    if j<=262:return 3*j+51
    return 2*j+313
 def geth(j):
    if j<t:return H(j)
    return 2*j+2*q-1-max(0,j-(t+2*q+2))
 def g(j):
    if j<4:return j+2
    return (geth(j)-2*j+2)//2
 dp=[1]
 for j in range(t+4*q+2):
    dp.append(max(dp[-1]+g(j), (dp[-2]+geth(j)-2*j+2) if j>0 else 0))
 expected = (100059,100060) if cond else (446,447)
 assert tuple(dp[-2:]) == expected
 print([(j,dp[j]) for j in (4,13,15,t,t+2*q+2,len(dp)-2,len(dp)-1)])
for v in [False,True]:quotas(v)
```

## Scope of the Lean check

This standalone Lean 4.33.1 block checks the integer steps in the new argument. It does not formalize the full game. In `edge_case`, a,b are e_d(r),e_d(n), e is the sum for the other directions at n, f is the excess, and z=R(n). In `forbidden` use h=H(v), x=X, y=Y, w=B(n), m=M₋d(n). The equation for the opposite direction uses x modulo two equal to δ_d. The game-to-inequality deductions and use of the prior results above need mathematical review.

```lean
import Std
set_option autoImplicit false

namespace HoneycombParity

-- Two consecutive lower bounds on the number of new sites.
theorem two_dates (j h k e f x y : Int)
    (first : h + 1 + e - 2*j ≤ 2*x)
    (second : k + 1 + f - 2*(j+1) ≤ 2*y)
    (toggles : k - h ≤ e + f) :
    k - 2*j ≤ x + y := by
  omega

-- The last miss argument, with excess charges separated from the d charge.
theorem edge_case (t q n r a b e f z : Int)
    (late : t ≤ r) (early : n ≤ t + 2*q + 1)
    (lo : 0 ≤ a) (hi : a ≤ 1) (lo' : 0 ≤ b) (hi' : b ≤ 1)
    (other : 0 ≤ e) (excess : 0 ≤ f)
    (need : 2*q + f + b + e ≤ 2*z)
    (run : 2*z ≤ n-r-1+b-a)
    (flip : (b-a) % 2 = (n-r-1) % 2) :
    r = t ∧ n = t + 2*q + 1 ∧ a = 0 ∧ b = 0 ∧ e = 0 ∧ f = 0 := by
  omega

-- H at v=t+1 is odd. The opposite defect counts twice in the axis bound.
theorem forbidden (t h x y c w g m : Int)
    (par : h % 2 = 1)
    (level : 4*t + 1 ≤ h + x + y)
    (opposite : y = 2*m + 1 - x % 2 - c)
    (cost : x + w ≤ t)
    (nonneg : 0 ≤ c)
    (loss : 1 ≤ g)
    (cap : h + x + y + 2*c + g ≤ 4*(x+w)+2) :
    False := by
  have z : c = 0 := by omega
  have s : h + x + y = 4*t + 1 := by omega
  have u : h = 2*(h/2) + 1 := by omega
  have w0 : x + y = 2*(x/2) + 2*m + 1 := by omega
  have k : 2*(h/2 + x/2 + m - 2*t) = -1 := by omega
  omega

end HoneycombParity
#print axioms HoneycombParity.two_dates
#print axioms HoneycombParity.edge_case
#print axioms HoneycombParity.forbidden

```

Prepared with OpenAI Codex (GPT-6).
