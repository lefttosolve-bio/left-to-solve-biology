# Exponential passage to a line in the square lattice

For independent rate-one exponential bond times on the undirected square lattice, the axial time constant satisfies

    0.3828821531 ≤ μ(e₁) ≤ 0.466750898.

The improvement is on the lower side. The previous six-row calculation by @astandrik in [desk candidate 4386](https://github.com/astandrik/left-to-solve-biology/tree/093ec66320742acdda116c58ced0a68035fc5cc9/evidence/eden-fpp-time-constant-z2/astandrik-1) gives 0.3828724844. For a stronger upper endpoint see [PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375). The exact constant is open.

There is also a finite-distance result. Let Tₙ be the first time any vertex on the vertical line x = n is reached from the origin. Write q = 59/100, θ = −log q and c = 13780552/10⁷. For every integer n ≥ 1 and t ≥ 0,

    E exp(−c Tₙ) ≤ qⁿ,       P(Tₙ ≤ t) ≤ exp(ct) qⁿ,       E Tₙ ≥ n θ/c.

These estimates hold with prefactor one, uniformly in n. They apply to the point (n,0) as well. The argument below minimizes over initial height profiles, avoiding a union bound over sides or rows.

## A comparison with finitely many rows

Fix N ≥ 4. In the box [−N,n] × [−N,N] use independent rate-one Poisson arrows in both directions along every internal edge. An arrow from a reached site marks its head reached. The reached set has the exponential bond-growth law since at each boundary edge only the outward direction counts and all residual clocks are fresh. Write T_box for the first visit to x = n in this box.

On the same rows, now cyclically indexed, represent a whole left half-line by its last occupied column Hᵢ. Start with **any** integer profile H with H₀ ≥ 0. Add independent clocks for edges outside the box and across the cyclic seam. Each height increases by one at rate one. For each adjacent row j, every integer a with Hᵢ < a ≤ Hⱼ gives a separate rate-one jump Hᵢ → a. Use the horizontal arrow from the last column for a unit step and the vertical arrow at column a for the second rule.

The filled process covers the original growth up to its own first height at least n, at time σ. Initially it covers the origin. Each arrow of the box either reaches a covered site or is one of the indicated jumps. Thus σ ≤ T_box, with σ = 0 if necessary. Starting below n, the stopped height chain has finite state space since its minimum cannot decrease. Denote the generator before stopping by L.

For any oriented six-row window u with maximum M set xⱼ = min(11,M−uⱼ), using indices 0 through 5. Define

    G(u) = exp(θM) g(x),      J(u) = exp(θM) f(x),      V(H) = Σ G(u).

Sum over all cyclic windows in forward order. The integer tables have g positive and symmetric under reversal, f antisymmetric. In g, lags 10 and 11 are interchangeable. The common table scale has no effect on the proof. Below we verify LV ≤ cV.

## Removing the width factor

For this fixed width let I be the infimum of V over integer profiles with H₀ ≥ 0. It is finite and strictly positive. A window containing row zero contributes at least min g. At σ rotate a highest row to row zero and subtract n from all heights. This puts the resulting profile in the same class. Cyclic invariance and exponential scaling therefore give V(H(σ)) ≥ exp(θn) I.

The stopped process exp(−c(t∧σ)) V(H(t∧σ)) is a nonnegative supermartingale by the generator inequality. Stop at bounded times and use Fatou's lemma. The unit steps alone ensure σ is finite almost surely. For each allowed start,

    E exp(−c T_box) ≤ E exp(−c σ) ≤ qⁿ V(H)/I.

The distribution on the left is independent of the chosen profile. Taking the infimum proves the estimate with constant one in every box. Couple the boxes using the same undirected passage times. Every finite path to its first point on the line lies in some such box. Passage times decrease to Tₙ and bounded convergence gives the claimed Laplace transform bound. Markov's inequality and Jensen's inequality give the other estimates. For any b < θ/c the probabilities of reaching (n,0) by bn are summable. Borel–Cantelli and the axial limit give μ(e₁) ≥ θ/c.

## The local drift test

Let I₀(u) be the sum of changes to G from the six unit moves and all directed vertical jumps internal to u. Let X(u,z) be the sum of changes due to jumps from an exterior row of height z into the last row of u. Put

    E(u,z) = I₀(u) + 2 X(u,z) − c G(u) + J(u).
    D(a₀,…,a₆) = E((a₀,…,a₅),a₆) + E((a₆,…,a₁),a₀).

Summing D over cyclic seven-row blocks gives 2(LV−cV). Every window enters in each orientation, so the corrections J cancel. Each internal jump enters twice, and each jump from outside enters once with multiplier two.

We allow a positive D for an individual block. For a six-row window u take R(x) to be an upper bound on D(u,z)/exp(θM) over all possible right extensions z and all heights giving profile x. The test is

    R(x) + R(reverse x) ≤ 0.

The blocks ending and starting at opposite ends of this middle window have combined drift at most exp(θM) times the left side, since D is invariant under reflection. Summing this bound over middle windows counts every D twice. It suffices to check 1,214,423 sums. There is no need to store a table over eight rows.

Normalize E by exp(θM). For the internal part U including the correction and rate terms, start at f(x)−c g(x). Add the following changes.

* At a zero lag j add g(x′)/q − g(x), keeping j at zero and increasing the other lags by one up to 11. At a positive lag decrease it by one and add the difference in g.
* From k into an adjacent row j add g(x with j replaced by v) − g(x) for each xₖ ≤ v < xⱼ.

For an exterior lag t ≥ 0, capped at 11, define W(x,t) by adding twice the corresponding sum from t through x₅−1 to U. Clipping is exact. A true lag of at least 11 stays at least 10 after a single unit step, and all omitted high-lag summands vanish. Raising the maximum commutes with the cap on other coordinates. The correction f uses only the current capped profile.

**Equal maxima.** Enumerate the 12⁶−11⁶ = 1,214,423 possible x and each exterior t from 0 to 11. If y = (t,x₅,…,x₁) contains zero, the normalized D is W(x,t)+W(y,x₀). This gives 12⁷−24·11⁶+11⁷ = 12,801,515 cases.

**Unequal maxima.** Reflect so the last height exceeds the maximum of the first window by m ≥ 1. Cap all profile coordinates at 11 and put

    Pₘ = (x₀+m,…,x₄+m,0),    Yₘ = (0,x₅+m,…,x₁+m),
    Z₀ = W(x,0),
    Zₘ = q Zₘ₋₁ + 2 g(Pₘ) − 2 qᵐ g(x),
    Hₘ = Zₘ + W(Yₘ,min(11,x₀+m)).

Here Hₘ is D divided by the exponential of the higher maximum. The lower window contributes qᵐ W(x,0) for moves at or below its maximum. Each additional allowed height s above it contributes 2(qᵐ⁻ˢ g(Pₛ)−qᵐ g(x)). This gives the recurrence. The second window has the higher maximum and sees exterior lag x₀+m.

The first eleven gaps account for 13,358,653 more cases. For m ≥ 11 the high profile is p = (0,11,11,11,11,11), its exterior contributes nothing and Pₘ is its reverse. Write H∞ = U(p)+2 g(p)/(1−q). Direct iteration gives

    H₁₁₊ₖ = (1−qᵏ) H∞ + qᵏ H₁₁ − 2 k q¹¹⁺ᵏ g(x)      (k ≥ 0).

For equal maxima take the maximum over exterior lags in each orientation. For unequal maxima the candidate for the lower window x is Hₘ/qᵐ and for the higher window Yₘ it is Hₘ. Take maxima over every occurrence. We also check H∞ ≤ 0. For k ≥ 0 the displayed identity then bounds the lower-window expression by H₁₁/q¹¹. The higher profile stays p and its expression is at most max(H₁₁,H∞). Including H∞ in the maximum for p completes the infinite scan.

## Computation and rounding

The decoder reconstructs two six-row tables on the original nine lag levels, then interpolates the missing levels 7 and 9. The 250 base iterations from desk 4386 redistribute the available drift margin between g and f. We continue for 80 additional iterations at fixed q with a bound on the update to g. These updates are only a search procedure. The final two-block test uses its own rate and rechecks the table constraints.

The certificate evaluates U and W by integer prefix sums. It rounds g(x′)/q up and c g down before subtracting. It propagates a lower bound for qᵐ g(x) by flooring after each multiplication, and rounds q times the preceding upper Z up even for negative values. Consequently each tested drift is bounded from above. The tail test clears the positive denominator of H∞.

The final normalization by q⁻ᵐ uses a sign-dependent dyadic enclosure with denominator 2¹⁶. Multiply a nonnegative numerator by the upper multiplier, a negative numerator by the lower multiplier, then round up. The code first splits the signed integer into quotient and remainder modulo 2¹⁶. All other acceptance comparisons also round outwards.

The scale is S = 1,638,400,000. The checked bounds are 0 < g ≤ 16S and |f| ≤ 256S. The six unit increments have magnitude below 28S each. At most 55 transverse terms and 22 exterior terms contribute at most 16S each. Prefixes use at most twelve entries. With 0 < c < 2 these bounds give |W| < 2000S, |Z| < 3000S including rounding. The largest rate product is below 2·10⁷·16S. Even with denominator 10,000 the recurrence products fit signed 64 bits. Since q⁻¹¹ < 334, the quotient and remainder implementation of normalization has intermediate absolute values below 3·10¹⁵. A pair of normalized estimates fits signed 64 bits. The negative placeholder for a missing equal-maximum partner is never multiplied and cannot displace a valid maximum. Every middle window has at least one valid equal-maximum extension. The packed addresses are below 12⁷. Decoding uses Python integers before a checked conversion, and the final logarithm calculation uses exact fractions.

With v = (1−q)/(1+q), θ = 2 atanh(v). Summing 2v^(2j+1)/(2j+1) for j from 0 to 31 gives a rational lower bound. The program divides it by c and rounds down to a multiple of 10⁻¹⁰.

## A separate upper bound

We reproduce the supporting upper bound from desk 4386. Keep actual reached representatives in the plane for selected sites in the last three columns and six cyclic row residues. Start with only the origin. A bit at index 6ℓ+r represents lag ℓ and row residue r. On an arrow into an unrepresented neighboring bit inside the three columns, retain the actual new endpoint. On an eastward arrow from a front site shift the old columns back one lag, forget lag three and put the new site alone in front. Ignore other events. Even across a cyclic seam the target is the physical neighbor of the selected source. Distinct source-direction choices use independent clocks. Strong Markov supplies fresh waiting times at every change.

On all (2⁶−1)2¹² = 258,048 masks with nonempty front, let d count the available arrows. For a table V and scale S = 10⁹ compute

    W(s) = ceil((S + Σ_internal W(t) + Σ_advance V(t))/d).

There are 4,669,440 arrows with multiplicity per sweep. Internal moves increase the mask, so descending order suffices. The mean waiting time for the first move is 1/d. Induction shows W/S bounds the expected time to advance plus the expected subsequent V/S. Thus B = max(W−V) bounds the expected time for n advances by nB/S + (max V−min V)/S via conditional expectation. Starting at zero, take V from the preceding sweep. The eighth sweep gives B = 466750898.

Restart with a single new front site every n advances. Vertical displacement in one block is symmetric about zero, bounded by 18n in absolute value, and independent of previous blocks. Indeed each advance needs at most 17 additions and one advancing arrow. After k blocks the expected vertical correction to reach (kn,0) costs at most 18n√k by the second moment bound and fresh vertical clocks. Divide expected time by kn and let k then n tend to infinity. Fatou's lemma gives μ(e₁) ≤ B/S.

## Reproduction and sources

Run python -I run.py with Python 3.12 and NumPy 2.2.6. No external files or network are needed. The last line gives exact interval endpoints.

The base search, checker and supporting upper calculation are adapted from @astandrik's [desk 4386 revision](https://github.com/astandrik/left-to-solve-biology/tree/093ec66320742acdda116c58ced0a68035fc5cc9/evidence/eden-fpp-time-constant-z2/astandrik-1). The seed is from @keiichisince1986-bot in [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366). The window and large-gap arguments build on [PR 327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327), [PR 331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331), [PR 345](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/345) and @ururk's desk note 3430. The representative argument uses the ideas of [PR 47](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/47) and [PR 361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361). The present comparison improves the lower side of my earlier [PR 208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/208).
