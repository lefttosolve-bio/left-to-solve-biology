# Removing the endpoint cost in a four-mask bound for planar exponential FPP

[Left to Solve problem](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2) · Candidate prepared for Alex-Bouchet with Codex (GPT-6)

For independent rate-one exponential times on the unoriented edges of the square lattice, the proposed enclosure for the axial time constant is

$$
\boxed{0.40169086171631=\frac{40169086171631}{10^{14}}\ \le\ \mu(e_1)\ \le\ \frac{503}{1000}.}
$$

The contribution is the **lower endpoint**. The upper endpoint is the published bound of [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266), also stated by [Alm and Deijfen, p. 4](https://arxiv.org/pdf/1412.5924#page=4). Other submissions address the upper endpoint. No claim of priority or clinical prediction is made here.

## 1. What changes

The reference is [justinehler-3, PR 1339](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1339). All probability tables, price data, current, skew, interior contact inequalities and crossing length are retained. The change is a comparison at the two ends of the row word. It removes the two endpoint charges from the drift bound in exchange for **two extra contacts**. The rational improvement over the proposed lower endpoint $0.40169057807960$ is $28363671/10^{14}$.

The key is to change the rule for automatically filling holes at the two physical boundaries at the same time as extending the word. Merely extending the word while retaining the old automatic filling there would give the wrong repair counts.

The proof below specifies the reduction from the existing four-mask interior certificate and supplies the new boundary argument. It uses the interior inequalities and crossing argument of the preceding submissions. The program reruns their numerical checks. The analytic validity of those ingredients, including their rounding bounds, is part of what a reviewer must assess. A successful interval comparison alone does not establish those facts.

### Notation and inherited comparison

Use the rectangle $[-10N,3T]\times[-T,T]$ with $N=2T$, the left edge occupied and all sites through column zero also occupied in the rows $|y|\le w$. The target is column $\ell$ with $0<\ell\le T$. There are $N+1$ physical rows. The expected passage time within the rectangle is denoted by $D(T,w,\ell)$.

In the finite comparison a row $(h,m)$ owns all sites through the integer leader $h$ except for the offsets in the table. The lists indicate the missing sites.

| $m$ | Holes |
| --- | --- |
| 0 | none |
| 1 | $h-1$ |
| 2 | $h-1,h-2$ |
| 3 | $h-2$ |

Initially every mask is zero and each leader is the rightmost source site in its row. Growth stops at the first leader reaching the target. For a state $f$ let $A(f)$ denote its reached physical sites. If the boundary edge $e$ hits site $x$ of row $(h,m)$, make the following substitution.

* At $x=h+1$, set the leader to $x$ and the mask to 3 for $m=1,2$ and to 0 otherwise.
* At $x=h+2$, use $(x,1)$. At $x\ge h+3$, use $(x,2)$.
* When filling a hole of mask 1 or 3, keep the leader and set the mask to 0. For a hole of mask 2 set it to 3 when filling $h-1$, or to 1 when filling $h-2$.

These are the four-mask substitutions of [PR 1285, §1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1285). They preserve ownership of all previously owned sites and never decrease any leader. Every hole created by a jump is strictly to the right of the physical left edge. Forward steps and repairs create no new hole in absolute coordinates.

## 2. Two fixed exterior rows

Add a dense auxiliary row to each end **of the word only**, with leader
$$H=-10N-100.$$
These two rows stay fixed in the physical comparison. There are no additional clocks, sites or paths in the physical rectangle.

A physical site at column $x$ is reached if owned, or if $x\le h$ and **both** adjacent leaders in the extended word are at least $x$. In particular neither physical end row gets any automatic filling. This agrees with the prescribed initial sources. All automatic filling is preserved by the substitutions because leaders never decrease. Thus
$$ A(f^e)\supseteq A(f)\cup\{\text{site hit by }e\}. $$

Two invariants of the four-mask comparison apply without change. For each column $x$ and every nonempty subset of the indicated rows, there must be a neighboring row outside the subset satisfying the stated condition.

| Subset taken from | Required outside witness |
| --- | --- |
| leader $x$, mask 1 or 2 | owns $x$ |
| leader $>x$, with a hole at $x$ | has leader $>x$ |

Initially the two sets are empty. Old witnesses persist under monotonicity of ownership and leaders. For a set containing a newly eligible row, membership must come from a vertical jump. The donor owns the jump site since the receiving row was lower, so it witnesses the first condition at the new leader and the second condition at every newly created hole. If the donor is also in the set, remove the new row and use the old witness for this nonempty remainder. The new row was too low before the jump to have been that witness. Neither fixed exterior row belongs to either set.

### Matching the physical rates

Each physical row has one forward horizontal edge. A vertical hit above its leader is possible exactly at a site owned by the neighboring row, because the receiving row is too low to support automatic filling of the donor at that column.

For a missing site $x$ below a physical leader, at least one adjacent leader is below $x$. The second invariant forces the other neighbor's leader to exceed $x$, hence the low neighbor is unique. The high neighbor supplies a vertical edge. If it does not own $x$, apply the second invariant to the pair of rows with holes at $x$. The low neighbor cannot witness it, so the far neighbor on the high side has leader above $x$. Automatic filling then reaches the high donor at $x$.

This argument also works at a physical end, where the unique low neighbor is the fixed exterior row. A lone hole has two horizontal donors and one vertical donor. With both holes active, each has one horizontal donor and one vertical donor. If only the front hole of mask 2 is active, the rear site is already reached and supplies the other horizontal donor. These are precisely the multiplicities in the directed contact function.

In particular, at each physical end we obtain the following actual numbers of edges. The columns count repairs of the indicated missing site.

| Mask | $h-1$ | $h-2$ |
| --- | ---: | ---: |
| 0 | 0 | 0 |
| 1 | 3 | 0 |
| 2 | 2 | 2 |
| 3 | 0 | 3 |

The extra code verifies this table on representatives of all local height comparisons. For a physical end at height 0, the relevant holes are at $-1,-2$. Testing neighboring leaders from $-4$ through 4 covers all comparisons, since leaders outside that range have the same tests at the two holes as the nearest endpoint.

## 3. Why the extra formal moves have the right sign

We recall the message potential used in [PR 1220, §3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220) with the current four masks. An input is blank or a height and an auxiliary mark. The row kernel $G_i$ returns a probability law. Working relative to the leader, inputs at most $-12$ give the blank law. Blank output heights lie in $[-2,4]$. All outputs are at least the leader minus two. A nonblank input never loses mean height. Inputs at least 13 above the leader have the free law, with zero mean displacement supported in $[-9,9]$.

A symmetric join $I$ returns the ordinary height when paired with a blank. For ordinary inputs more than eight apart it is their maximum. The identity $I(a,G_i b)=I(b,G_i a)$ allows a cut to pass through a row. The potential $F$ is two plus the expected join of the two inward messages obtained from blanks at the ends. Equivalently, insert every row successively from one end and take two plus the mean final height. The identity and tail reductions are those of the cited comparison, with the current tables checked in the program.

For each physical word, inserting a fixed outer row first gives a height at most $H+4$. The next physical row treats it exactly as a blank. At the opposite end the final physical insertion produces height at least $-10N-2=H+98$. The remaining auxiliary row acts freely and preserves that mean. Thus the extended and original potentials agree on **every physical word**, in particular on all physical successors. The initial bound stays the same. The stopping bound $F\ge\ell$ follows from the output floor at the row reaching $\ell$ and preservation of mean thereafter.

Let $\mathcal L$ sum potential increments over real boundary edges. Let $\mathcal L_+$ denote the formal sum given by the four-mask rules on the extended word, including moves that would update an auxiliary row. This is an algebraic sum at the current word. We never iterate an auxiliary update. By §2 the terms targeting physical rows agree exactly.

For any term targeting an auxiliary row, place the cut at its outer end. Condition on the incoming atom from the physical side. Its height $x$ is at least $H+98$. Before the move the final mean is $x$. After any proposed change of this last row the mean is at least $x$ by the nonloss property, regardless of the new mask and height. Therefore each omitted increment is nonnegative, giving
$$ \mathcal L F\le\mathcal L_+F. $$
This uses no global monotonicity of the potential with respect to the reached set.

## 4. Vanishing end terms and the new drift

For clarity, write $v=V/D$ with $D=10^{26}$ the integer scale. For a substitution let $\Delta_i$ denote the change of the join. The directed horizontal expression, in unscaled units, is
$$
 E_i(a,b)=2\Delta_i^{\rm fwd}(a,b)+S_i(a,b)
             -j(a,G_i b)-j(b,G_i a).
$$
Here $S_i$ is skew in the two inputs and $j$ is the antisymmetric current, with $j(\bot,b)=v$ for ordinary $b$. For a contact add the two faces, each consisting of this expression with the opposite row inserted, plus four times all increments targeting the near row from the pair. Two copies of the horizontal expression split the forward edge. The skew cancels, and summing the current differences over the cuts telescopes from $v$ to $-v$. This gives the identity
$$4\mathcal L_+ F=4v+E_{\rm left}+E_{\rm right}+\sum_{\rm contacts}C_{ij}.$$

At a fixed exterior end the outside input is blank, and the inward height relative to $H$ is at least 98. Advancing $H$ by one still leaves the inward input in the free regime, so the horizontal increment vanishes. The skew vanishes above relative height 13. The blank output has height at most $H+4$, and the current saturates at height difference 27. Thus $j(a,G_i\bot)=-v$ while $j(\bot,G_i a)=v$. **Each end term is exactly zero**, pointwise in the incoming atom. In fact relative height 31 suffices. The program checks this at 31 through 40 for all marks and checks the support bounds yielding the constant tail.

### Interior certificate used here

For a supported word with $n+1$ rows the existing contact estimates give
$$
 \sum C_{ij}\le n\varepsilon+P(n),\qquad
 P(n)=3\lambda(1+\xi)\frac{1+2(n+1)\beta}{1-\delta}.
$$

The inputs to this inequality are as follows.

* [PR 1285](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1285) supplies the four-mask support reductions. A central leader difference beyond 16 reduces to a dense low row at difference 16. The equal-height cases require 13 rectangles, differences 1 through 15 give 240, and the final difference gives 4. The extra rows have mask zero and meet the same support assumptions. The missing exterior at the very end is treated as a blank, equivalently the limit of a dense exterior with matching input sent to minus infinity. The contact law stabilizes, the omitted exterior's price tends to zero and the remaining prices have their blank limits.
* In the allocation of [PR 1277, lower-bound §§3–5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277) and the update in [PR 1312, §1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1312), each contact uses up to six oriented nonnegative payments. Each payment occurs at most three times. Before the signed correction the complementary prices telescope to one. The lagged correction costs at most $\delta$ times the total payments plus $2(n+1)\beta$. Moving the first term to the left gives the displayed denominator. The large-gap correction costs the factor $1+\xi$.
* We use the numerical tables and signed-price checks of [PR 1339](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1339). The parameters are $\lambda=8393/10^8$, $\xi=156657/10^{11}$, $\beta=61/10^{26}$, $\delta=2353/50000000$, $\varepsilon=12/2^{73}$ and $v=2.4894128957522236$. The checker recomputes the signed-price inequalities, auxiliary support bounds and all 257 contact rectangles.

Here the extended word has $N+3$ rows, so **both** occurrences of the contact count use $n=N+2$. We obtain
$$
 v_{\rm new}=v+\frac{(N+2)\varepsilon+P(N+2)}4.
$$
The previous expression was $v+(2\eta+N\varepsilon+P(N))/4$ with $\eta=140627/40000000000$. This isolates the improvement as $(2\eta-2\varepsilon-P(N+2)+P(N))/4$. We retain the historical endpoint check as a regression test. Its allowance is absent from the new drift.

For the comparison with genuine passage times let $H_{\rm hit}(A)$ be the mean time from a reached set $A$ to the target in the physical rectangle. With $b$ boundary edges, the exponential race and monotonicity in the starting set give
$$b H_{\rm hit}(A(f))=1+\sum_e H_{\rm hit}(A(f)\cup\{\text{hit}_e\})
  \ \ge\ 1+\sum_e H_{\rm hit}(A(f^e)).$$
Each successor strictly enlarges $A$. Backward induction using the stopping bound and $\mathcal L F\le v_{\rm new}$ gives $H_{\rm hit}(A(f))\ge(\ell-F(f))/v_{\rm new}$. In particular $D(T,w,\ell)\ge(\ell-B(w))/v_{\rm new}$ whenever $B(w)$ bounds the initial potential.

## 5. From a rectangle to the time constant

This section specifies the unchanged crossing argument, following [PR 1277, lower-bound §§6–7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277) and [PR 1220, §7 and appendix](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220).

With $\sigma^2$ the variance of the symmetric 19-point scalar displacement stencil, the initial bound is
$$B(w)=11+\left\lceil\sqrt{(4w+1)\sigma^2/\pi_0}\right\rceil,\qquad
\pi_0=3.1415926535897.$$
The recessed rows supply blank inputs at the central block. The flat-row convolution identity bounds the initial excess over 11 by the mean absolute value of a sum of $2w$ independent stencil steps. The cosine integral bound for this sum is $\sqrt{(4w+1)\sigma^2/\pi}$ as in the cited proof. The code checks the convolution identity and a strict lower approximation to $\pi$ via the alternating Machin series.

Use $R=78901063969614$, $T=5R$, $N=10R$, $s=1/6275746$, $a=41/s=257305586$, $X=4R-a$ and $Y=4R$. These are physical dimensions. The two added contacts affect only the drift. For horizontal and vertical crossings use $B_X=B(R)=13273454$ and $B_Y=B(R+a)=13273476$. Put
$$
 c=1.609438,\quad b_0=16,\quad z=\frac{s}{2+s},\quad
 q=2(z+z^3/3+z^5/5)\le\log(1+s).
$$
The program rounds down $[q(X-B_X)/v_{\rm new}-c]/(sX)$ to 14 decimal places, obtaining $L$. For $\theta=sL$ it verifies
$$
 q(X-B_X)/v_{\rm new}\ge\theta X+c,\qquad
 q(Y-B_Y)/v_{\rm new}\ge\theta X+c+b_0,\qquad
 \theta(X-2R)\ge40,\qquad e^c>5+2e^{-b_0}+13e^{-40}.
$$

For the implication, track exits of simple paths to $(kX,0)$ from squares of radius $T$ centered initially at $(-R-a,0)$. Round the tangential coordinate of an exit to the nearest of $-4R,-2R,0,2R,4R$. Move the center by that amount tangentially and $X$ normally for east/west exits. For north/south exits use normal displacement $Y$ and clip the tangential displacement to $[-X,X]$. The errors keep each starting point within the required source range. Each marked piece is in the corresponding translated or rotated rectangle. Stop when the target is at most $T$ to the right of the center or after $2k$ marks.

For each fixed list the mean infimum of total path costs is at least the sum of the crossing means, by the pointwise lower bound for each piece. For an infimum $B$ of costs of a fixed countable family of finite edge sets the exponential lower-tail inequality is $\mathbb E e^{-sB}\le e^{-\log(1+s)\mathbb E B}$, by entropy tensorization as proved in the cited crossing argument. Applying it to whole path families avoids assuming independence of overlapping boxes. Let $A(t)=\sum_j \exp(t d_j-\log(1+s)D_j)$ over the 20 marks with horizontal shift $d_j$ and mean crossing time $D_j$. Five east marks have shift $X$, two vertical marks attain $X$, and the other 13 shifts are at most $2R$. The inequalities give $A(\theta)\le1$ and $A(0)\le e^{-\theta X/2}$. The shorter lists have displacement at least $(k-1)X$. Jensen and summation over the lists therefore give
$$
 e^{-s\mathbb E T(0,kXe_1)}\le
 2k e^{-\theta(k-1)X}+e^{-k\theta X}.
$$
Taking logarithms, dividing by $skX$ and taking the limit proves $\mu(e_1)\ge L$ by the subadditive limit for the means.

## 6. Reproduction, error accounting and provenance

Run **python3 -I -B run.py** with Python 3.12 and NumPy as pinned by the biology repository. Assertions are required. The executable contains its data and needs no network. The last line is the interval as two exact rational strings. All changes to the potential argument use integer identities or inequalities. The final choice of the length, two added contacts, slack, square-root ceilings and truncated series is evaluated with Python integers and fractions. The floating-point diagnostic for the drift does not enter the claim.

The executable adapts [the prior verifier at commit 55b643ea](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/55b643eae4195361df74dc55cb9a4d804612b1f1/evidence/eden-fpp-time-constant-z2/justinehler-3/run.py). Its original SHA-256 is 927c3d132f8871a5c6715556c923159bf7921c85ba429d7958f25fabd3eb930a. The changes comprise the fixed-end checks, the revised formula in **price**, the invocation from **solve**, the final exact regression assertions and the identifying comments. The Machin check now subtracts a five-term upper sum for the second arctangent from a ten-term lower sum for the first, with the appropriate factors. This makes the bound one-sided directly and leaves the numerical result unchanged. No interior optimization was performed. The prior proof chain also includes [PR 1333](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1333), [PR 1298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1298) and the contributions cited therein.

The inherited arithmetic uses the following safeguards.

* Integer laws have scale $2D^2$. The interior comparison uses floors at scale $K=2^{60}$ and assigns each lost mass of at most 31 units to a 97th column evaluated at a maximum. This gives an upper estimate on every averaged contact, including when some entries are negative. Credits are rounded down.
* For the raw matrices the verifier bounds discarded bits after splitting off 256 bits on the face side and 75 on the law side. It checks the combined remainder explicitly against one unit at scale $2^{73}$, using the number of positive summands and the 284-column bound. Powers of two and integer carries implement upward rounding. The packed matrix products use 20-bit digits. A component dot product of at most 284 such pairs is below $284\cdot2^{40}<2^{49}$, exactly representable in binary64. The signed high digit is shifted for the nonnegative product and the corresponding term is removed in integer arithmetic.
* Group screening uses IEEE binary32 and binary64 arithmetic with one-sided inflations on the contact side and deflations on lower credits. For a 97-term dot product the usual absolute error factor $97u/(1-97u)$ is below $5.79\cdot10^{-6}$ and $1.08\cdot10^{-14}$ respectively at unit roundoffs $2^{-24}$ and $2^{-53}$. The comparison inflates signed entries by an additive multiple of their absolute value, with factors $1.2\cdot10^{-5}$ and $4.5\cdot10^{-14}$, leaving room for input conversions and short scalar operations. Positive and negative entries therefore get the same direction of protection. The additional additive margins in the filters favor further checking. This relies on ordinary IEEE arithmetic for NumPy matrix products, without reduced-precision tensor operations. Unresolved groups are subdivided. The singleton fallback uses four limbs for upward projection. This computer-assisted argument depends on the inherited interval filters.
* The new fixed-end check verifies the free law, zero end expression, nonloss and boundary repair counts before accepting the contact computation. The gap-support proof and the proof that virtual increments have the right sign are mathematical arguments, independent of the number of small strips one might test.

The claim concerns only the mean-one exponential square-lattice model. It gives no estimate of an individual tumour's speed.
