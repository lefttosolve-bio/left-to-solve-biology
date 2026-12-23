# Household-size mixing can reverse the comparison at every finite local rate

Let H be household size when sampling households uniformly. Let M be the number of housemates of a uniformly sampled person, so
$P(M=m)=(m+1)P(H=m+1)/E H$. Write $F(x)=E[x^M]$.
Assume the standard model of [Ball, Critcher, Neal and Sirl (2023)](https://doi.org/10.1007/s00285-023-02010-7), common per-pair local rate $0<\lambda_L<\infty$, iid infectious periods T with finite positive mean, and $R_*>1$.

**Claim.** In the household threshold equations the following strict comparisons hold for every such choice of rates and infectious-period law.

| Distribution of M | Comparison |
|---|---|
| Binomial$(m,a)$, integer $m\ge1$, $0<a\le1$ | $\tilde h_D>h_C$ |
| Poisson$(b)$, $b>0$ | $\tilde h_D>h_C$ |
| Negative binomial with $F(x)=(1+b(1-x))^{-r}$, $b>0$, $0<r\le1$ | $\tilde h_D<h_C$ |

The first two rows correspond to ordinary household sizes distributed as positive-conditioned binomial$(m+1,a)$ and positive-conditioned Poisson$(b)$. Every row defines a legitimate household law by normalising $P(M=m)/(m+1)$. The last row includes logarithmic household size ($r=1$). For that case Ball et al., Theorem 4.3, obtain equality under complete local spread. The strict reverse inequality here concerns finite rates. We assume uniform global contacts, a perfect vaccine independently allocated to individuals and a first epidemic in which only the global rate is reduced. The two thresholds compare the immune fraction at the unit residual reproduction number under that epidemic and under uniform vaccination, respectively. At $a=1$ the first row is the common-household-size Conjecture 4.12 itself. That case was proposed earlier, with a Lean proof, in [PR 187](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/187), and the binomial argument below is that proof's single-crossing argument, applied to $s_k=1-a+aq_k$. What I add here is $a<1$ and the Poisson and negative-binomial mixtures. None of the rows is a counterexample to the conjecture.

## Aggregation before comparison

Write $q_k=E[e^{-k\lambda_L T}]$, let $\pi\in(0,1)$ be the probability of escaping global exposure and let $p$ be the overall surviving susceptible fraction. Thus $0<p<\pi$ since some people have housemates and there is positive local transmission. Compare uniform vaccination leaving fraction p susceptible. Set $v_k=1-p+p q_k$ and $B=\lambda_G E T$.

Use the fixed-size weight identities of [AkiRA-COM-FP, PR 187, section 2](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/f579e261556ee76e0864632d5f9ee1e8fcf88127/proofs/household-herd-immunity-hd-exceeds-hc.lean). With $j=k-1$, the common positive coefficient is $G_j(1)=\beta_k/k$ in that proof. Conditional on M, the two weights are this coefficient times
$\binom Mj\pi^k q_k^{M-j}$ and $\binom Mj p^k v_k^{M-j}$ respectively, zero for $M<j$. Averaging gives

$$D_k=\frac{\beta_k}{k!}\pi^k F^{(k-1)}(q_k),\qquad
U_k=\frac{\beta_k}{k!}p^k F^{(k-1)}(v_k).$$

Both sum to p. The first moments multiplied by B give $R_{DI}(\pi)$ and $R_U(1-p)$ respectively. These identities follow by conditioning, since global contacts sample individuals. In particular p in the vaccination weights is common to every size. All sums are nonnegative and the first moments are bounded by $E[M+1]$, finite in every row. No infinite-size limiting strict inequality is assumed.

Put $L=\log(\pi/p)>0$ and
$$A_k=k^{-1}\log\frac{F^{(k-1)}(v_k)}{F^{(k-1)}(q_k)}.$$
On the common support, $\log(D_k/U_k)=k(L-A_k)$. If the differences change sign once from negative to positive, the disease first moment is strictly larger. Indeed subtract a crossing index times the zero total difference before summing. Reversing signs reverses the conclusion. At $R_{DI}=1$ the conclusion follows from strict decrease of $R_U$ with coverage. The interior threshold exists since the residual reproduction number increases continuously from zero to $R_*$ as escape increases from zero to one. This follows by coupling the same local contact graph with nested sets of global seeds, then coupling a fresh graph on the nested surviving sets. The event that an entire household escapes has strictly increasing probability, and adding a susceptible increases the sum of reachable counts by at least one. Continuity follows by conditioning and domination by $M+1$.

## A direct graph derivation

In each household draw an outgoing row for each person independently. Conditional on its infectious period T, a row contains each arrow to another member independently with probability 1-exp(-lambda_L T). Arrows from one row need not be independent after averaging over T. Mark each person as a global seed independently with probability 1-pi. Infection follows directed paths. Choose a uniform individual and let X count all vertices that can reach that individual, including the individual. Then

    p(pi) = E[pi^X].

The same X explains the residual reproduction number. Explore the first epidemic by revealing outgoing rows only when their sources become infected. Once the exploration stops, the rows of all remaining susceptibles are unexamined and still have their original independent law, conditional on the exploration history. They can therefore be reused for the restarted epidemic. For a surviving individual every ancestor in the original graph also survived, since an infected ancestor would infect that individual. Every path to this individual lies entirely among its ancestors. Thus the residual ancestor count is X on survival and contributes zero otherwise.

Within any directed graph the sum of ancestor counts equals the sum of descendant counts, by counting ordered reachable pairs. Averaging over uniform global introductions gives the expected size of the local outbreak, including a zero for introductions to immune people. Each reached vertex contributes mean B global transmissions because its own reachability from the introduction can be decided without its outgoing row. Consequently

    R_DI(pi) = B E[X pi^X],      R_* = B E[X].

This argument bypasses any need to interchange derivatives and infinite size mixtures.

Let g_k be the probability that all vertices in a graph on k people reach a specified root. It is positive because they can all contact the root directly. For a specified set of k including the root to be its exact ancestor set, everyone inside must reach the root internally and nobody outside may send an arrow inside. A given outsider avoids the k vertices with probability q_k, using its single shared infectious period. Conditional on M=m this gives

    P(X=k | M=m) = choose(m,k-1) g_k q_k^(m+1-k).

Under vaccination the k specified vertices must all escape vaccination, and each outsider is vaccinated or avoids those k. This replaces the factors by p^k and (1-p+p q_k)^(m+1-k). Under disease, weight the original probability by pi^k. Both totals equal p after averaging, even though the disease totals for different household sizes need not equal p individually. This proves the derivative formulas with g_k=beta_k/k by the fixed-size normalisation recurrence. In particular one must not substitute the size-specific disease survivor probability into the vaccination formula.

## Admissibility and strictness

Set t=-log(pi) and z(t)=1-E[exp(-tX)]. Since X>=1 and E X is finite, z'(t)=E[X exp(-tX)] decreases continuously from E X to zero. At the unique positive t satisfying B z'(t)=1 we have

    t z'(t) < z(t) < t E X.

Both inequalities follow by integrating the strictly decreasing derivative. Therefore the multiplier kappa=t/(B z(t)) satisfies 1/R_* < kappa < 1 and solves the global final-size equation. Also z(t)/t strictly decreases, so this is the unique positive outbreak solution at that multiplier. Coverage thresholds are unique since enlarging the vaccinated set can only remove reachable pairs and removing a susceptible removes at least its self-pair. All first moments are dominated by E[M+1], finite for each law here.

## Two infinite-support laws

For Poisson housemates, $A_k=b(1-p)(1-q_k)/k$ strictly decreases, since $(1-x^k)/k$ strictly decreases for $0<x<1$ and $P(T>0)>0$. Equal mass therefore forces both signs in the required order.

For negative binomial housemates,
$$A_k=\left(1+\frac{r-1}{k}\right)\log\frac{1+b(1-q_k)}{1+bp(1-q_k)}.$$
The first factor is positive and nondecreasing for $0<r\le1$. The second strictly increases because $q_k$ strictly decreases and $p<1$. Hence the crossing is strictly reversed. In particular at $r=1$ strictness comes entirely from variation of the transform with k.

## Binomial housemates

Set $n=m+1$ and $s_k=1-a+a q_k$. The derivative ratio gives
$A_k=(n-k)\log[p+(1-p)/s_k]/k$ for $1\le k\le n$. Although the coefficients $\beta_k$ remain those of the original transform, the sign calculation uses only $s_k$, itself a moment sequence (mix $e^{-\lambda_L T}$ with an atom at 1). Thus $-\log(s_k)/k$ is nonincreasing by the power mean inequality.

For $k<n$ the condition $D_k\ge U_k$ is equivalent to
$$-\log(s_k)/k\le g(t)/k,\qquad t=k/(n-k),\qquad g(t)=\log[(e^{Lt}-p)/(1-p)].$$
The right side equals $(1+1/t)g(t)/n$ and strictly increases. Indeed the derivative of $(1+1/t)g(t)$ has numerator $J=(t+t^2)g'-g$ over $t^2$. Here $J(0)=0$ and
$$J'=t g'\left[2-\frac{(1+t)Lp}{e^{Lt}-p}\right]>0,$$
since $pL\le1-p$ and $e^{Lt}-p\ge1-p+Lt$. The final term has $D_n>U_n$, so equal mass forces a negative term and the desired strict crossing.

## Scope and checks

This is a mathematical extension of the weight argument in PR 187. The crossing argument for the binomial family is also due to PR 187. I checked the related PR descriptions (#67, #89, #172, #554 and #1159) and the original paper, especially Theorems 4.3–4.7. I found no matching finite-rate classification in that search. Priority is unverified. This paper proof uses the fixed-size identities from #187. A supplementary Lean calculation checks the sign crossing conditional on the weight identities for the two infinite-support cases. The derivation from the model remains informal. For unbounded sizes the conclusions refer to the mixed threshold equations, without a separate stochastic limit theorem.

As a numerical cross-check, with $q_k=1/(1+k)$, $\pi=0.55$ and terms through $k=45$, the first-moment differences before multiplying by B were +0.0932494 for Binomial(5, 0.4), +0.0208810 for Poisson(1), and -0.0129695 and -0.0132820 for negative binomial $b=1$ with shapes 1 and 0.5 respectively. The two mass sums agreed within $6\times10^{-17}$ in floating-point arithmetic. These are checks of the formulas, without certified truncation bounds.

## Round Five supplementary results

For the mixed threshold equations, the [small-household calculation](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/household/audit/README.md) gives a two-reversal example. The [interpolation argument](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/household/audit/arbitrary.md) and [support reduction](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/household/support.md) propose that one finite mixture on at most k+1 sizes can realize prescribed strict signs at k distinct supercritical targets. Household sizes can grow. This concerns the approximate disease-induced threshold in Ball et al. (2023), with fixed local rate. It leaves the common-size question in #187 separate. The support reduction uses classical quadrature.
