# A rate bound from the residual of a fixed lattice dual

For the nearest-neighbor contact process on the square lattice with unit recovery rate and parameter per occupied neighbor, I obtain

$$
\frac{49714831869}{125000000000}\le \lambda_c(\mathbb Z^2)\le 1 .
$$

The submitted lower endpoint is exactly 0.397718654952. The upper endpoint uses the Holley–Liggett $2/d$ bound recorded in [Liggett's survey, p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10). The critical value remains open.

## What is new

I use exactly the signed vector of [ryouiki-1, desk candidate 3245](https://github.com/ryouiki/left-to-solve-biology/tree/6bd863a27eac1109d2e0735a1286389e4ae3b6a7/evidence/contact-process-z2-critical-rate-lower-bound/ryouiki-1) at $p/q=173/435$. It had a strictly negative residual bound. I derive an inequality for **every** larger rate admitting a nonzero invariant density. It charges sites with one internal neighbor at a discount fixed by the stationary equation of an adjacent pair. A forest estimate also tightens the contribution of the residual itself. Together these give the endpoint above by one exact division. No new optimization or convergence assumption is needed.

The program adapts the enumeration, 150,000 selected pairs, integer vector decoder and residual calculation of that candidate, itself an extension of [woud420-2, PR 330](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/330) and [PR 328](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/328). Earlier stages include [PR 235](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/235) and [PR 108](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/108). The additional checks are in `leaf_vector` and `transport`.

## Stationarity and the cost of increasing the rate

Let $\lambda>\lambda_c$. Take the upper invariant law with density $\rho>0$. It is invariant under translations and square symmetries by construction from full occupancy. See also [Cho's invariant-measure formulation](https://arxiv.org/abs/2505.13609). Set $v(A)=\Pr(A\text{ is hit})/\rho$, where a hit means at least one occupied site. This is a monotone submodular function by the union-of-events formula. It vanishes on the empty set and lies between $1$ and $|A|$ otherwise. Write

$$
D(A)=\sum_{x\in A}[v(A)-v(A-\{x\})],\quad
B(A)=\sum_{x\in A,\ y\sim x,\ y\notin A}[v(A+\{y\})-v(A)] .
$$

Applying the generator to the indicator of a hit gives $D(A)=\lambda B(A)$. A loss requires the unique occupied site in $A$ to recover. A gain requires $A$ vacant and the exterior endpoint occupied, counted once for each edge.

Put $t=1/(4\lambda)$. Singleton stationarity gives $v(\{x,y\})=1+t$ for neighbors. Every outward edge contributes at most $t$ to $B(A)$ by diminishing returns from the singleton at its inner endpoint.

Call $x$ a leaf of $A$ if it has exactly one neighbor $z$ in $A$. For this site bound its three outward increments by those from the pair $\{x,z\}$. This pair has $D=2t$ and hence $B=2t/\lambda$. Reflection exchanging the endpoints splits the latter sum equally between them. The three increments together therefore cost at most $t/\lambda$. For $\lambda>p/q$, if $d_A$ counts outward edges and $\ell_A$ leaves,

$$
B(A)\le t\,[d_A-(3-q/p)\ell_A].
$$

Here each directed edge belongs to one site, even when two edges have the same outer endpoint.

## The finite dual

With integer coefficients $h_A$, form the reference expression
$$
S=\sum_A h_A[-qD(A)+pB(A)] .
$$
After collecting coefficients on all congruent sets, bound an exterior term $z v(X)$ using two interior subsets $a,b$ with union $X$ and intersection $c$. Then
$$ z v(X)\le z v(a)+\max(z,0)(v(b)-v(c)). $$
For $z<0$ use monotonicity and for $z\ge0$ use submodularity. This yields $S\le\sum_A R_A v(A)$ for every such law, with $R$ supported on the finite family. Discard its empty entry.

For any nonempty $A$ let $e_A=(4|A|-d_A)/2$ count its internal edges. The horizontal edges alone form a forest, and so do the vertical ones. The larger forest has at least $\lceil e_A/2\rceil$ edges. Order each component from a root, paying at most 1 per root and $t$ for each other site because it has an earlier neighbor. Also, any internal edge forces $v(A)\ge 1+t$. Thus with $r^+=\max(r,0)$ and $r^-=\min(r,0)$ define
$$
U=\sum_A(R_A^-+|A|R_A^+),\quad
T=\sum_A R_A^+\lceil e_A/2\rceil,\quad
N=\sum_{e_A>0} R_A^- .
$$
For $\lambda>p/q>1/4$ this gives $S\le U-T+t(T+N)$.

Let $F=\sum h_A^+d_A$, $L=\sum h_A^+\ell_A$ and $W=F-(3-q/p)L$. Now assume $\lambda>\max(\lambda_c,p/q)$. All birth increments are nonnegative. By the leaf bound and stationarity,
$$
0=S+(q\lambda-p)\sum_A h_A B(A)
 \le U-T+t[T+N+(q\lambda-p)W] .
$$
Multiplying by $4\lambda$ and dividing by the checked positive denominator gives
$$
\lambda\ge\frac{pW-T-N}{qW+4(U-T)} .
$$
The right hand side is strictly above $p/q$. If $\lambda_c$ were below it we could choose $\lambda$ strictly between the maximum above and that fraction, a contradiction. This uses no assertion at criticality.

For the submitted LP parameter we round strictly below the root to a multiple of $10^{-12}$. At that parameter the same identity gives a strict contradiction directly. For $a/b$ with $b=10^{12}$ the exact positive slack after clearing denominators is
$$
b p (pW-T-N)-a[q p W+4p(U-T)]=669535069061685952.
$$
The program also emits the unrounded root $185240728711655611/465758209742121906$. All inequalities used here are sums of nonnegative cylinder probabilities (or bounds on increments obtained by dropping terms of that kind), stationary equations and symmetry identities. Multiplying back by the density makes them linear in unnormalized probabilities. A positive-density translation-invariant law could be averaged over square symmetries first. More generally the upper invariant law dominates any invariant law by the order-preserving graphical coupling from full occupancy.

## Reproducing the certificate

Run `python -I run.py` with the project requirements and assertions enabled. The penultimate JSON record describes the exact dual, including its little-endian signed 64-bit SHA-256. The optional `--expand` flag prints the full vector outside the sandbox output limit. The last line is the rational enclosure.

* Grow connected sets up to size 13 by adjoining neighbors. At sizes 11, 12 and 13 cap the sum of coordinate ranges and the Manhattan diameter by $(10,9),(9,7),(8,6)$ respectively. Close under deletion. Sort by size then by the minimum tight rectangle code over square symmetries. Each code has the width above bit 55 and a row-major occupancy mask starting at bit zero. Width plus height is at most 13, hence at most 42 mask bits are needed. All operations fit in a translated 13 by 13 window. There are 1,918,157 nonempty classes.
* For each class generate all deletions and every directed outward edge, retaining multiplicity. For an exterior class with two or more legal one-site deletions, take the most widely separated legal pair by squared Euclidean distance, breaking ties by site order. With just one legal deletion, take that subset and the longest proper interior prefix in order of distance from the deleted site, breaking ties by bit index. This prefix contains the deleted site. In both cases the intersection is a subset of a legal deletion.
* The LZMA/base85 block overrides 150,000 pairs. For each source size 2 through 13 it encodes a count, then positive index gaps from $-1$ in the sorted list of exterior classes and bytes $16i+j$. Counts and gaps use little-endian base-128 varints. Reconstruct both deletions and the double deletion for every override and check membership. Only their validity matters.
* Initialize $h$ to $2^{45}$ at the singleton and zero elsewhere. Compute $R$ after redistribution with the empty entry set to zero. Use $u=R$ for 225 updates, then subtract its sum from the singleton entry for 345 more. With $d=q|A|+p d_A$ (1 at the empty placeholder) add $\lfloor(17u+10d)/(20d)\rfloor$ simultaneously to each coordinate. Evaluate once more and independently assemble the final residual with indexed signed additions. The proof uses the final inequality regardless of how the vector was obtained.
* In the decoder every magnitude is at most $2^{46}$ before the norm is computed in 32 blocks of fewer than 60,000 entries. With $H=\sum |h_A|$, the guards check $13(2q+16p)H<2^{63}$. Each deletion contributes at most two terms of size $q|h_A|$, each outward edge at most four of size $p|h_A|$ after redistribution. This controls every signed partial sum. Weighted counts add integers of total absolute value at most $52H<2^{53}$ and are exact in binary64. The singleton correction is formed in Python integers. The update checks $|u|<2^{58}$ before multiplication by 17. Site counts are at most 13 and each local degree at most four. The program rebuilds all leaf counts from coordinates and checks the resulting outward degrees. All five final statistics and the fraction use arbitrary-precision integers.

The integer totals are $U=-101087167111$, $F=26898992005200$, $L=4410452220155$, $T=33132859442$ and $N=-8131624090$. The vector digest is `9fac45675d33adfb75861c762c573441e3c4147499f77c355e43c15d26637541`.
