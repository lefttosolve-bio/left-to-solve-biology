# Gaussian adjacent NK, K = 1. Two spectral modes and the parity of the finite-size error

This addresses the Gaussian main target in the [problem](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant). The last line of `run.py` encloses the probability growth constant $\lambda=0.57075918847484298893\ldots$ in a rational interval of width $10^{-120}$. The program also encloses the magnitude $\beta=0.08510245657320265888\ldots$ of the most negative eigenvalue to width at most $2\cdot10^{-120}$. Both use the full Gaussian domain.

For a ring of $N\ge2$ sites let $M_N$ denote the expected number of local maxima. The second mode gives the finite-size result

$$M_N=(2\lambda)^N+(-2\beta)^N+E_N,\qquad 0\le E_N\le (0.032\cdot 2\lambda)^N.$$

Thus the one-term approximation **overestimates on odd rings and underestimates on even rings**. Its absolute error divided by $(2\lambda)^N$ is at most $0.153^N$. These statements concern the random mathematical model. No assertion about observed biological populations is intended.

| Sites | One-term approximation, rounded | Certified interval for expected peaks |
| ---: | ---: | ---: |
| 3 | 1.487471736 | [1.4825409488, 1.4825896904] |
| 4 | 1.697976322 | [1.6988155663, 1.6988173469] |
| 10 | 3.756895149 | [3.7568951695, 3.7568951696] |
| 100 | 560132.465716066 | [560132.4657160661, 560132.4657160662] |

## Model and reflection

Use standard Gaussian measure $\gamma$ with CDF $\Phi$. At a fixed binary genotype, condition on its independent table contributions $X_j$. A flip at $j$ replaces $X_{j-1},X_j$ by two fresh standard Gaussians. Different flips use distinct fresh table entries even where the affected windows overlap. Multiplying the conditional probabilities around the ring and integrating gives

$$M_N/2^N=\operatorname{tr}(T^N),\qquad T(x,y)=\Phi((x+y)/\sqrt2)$$

on $L^2(\gamma)$. The trace identity follows by composing Hilbert–Schmidt kernels, and the factor $2^N$ follows by symmetry of the genotypes. See [Hwang et al., Sec. 3.2.3](https://arxiv.org/abs/1708.06556), who use window length $k=2$. Since $(X+Y)/\sqrt2$ is standard normal, the kernel evaluated on two independent inputs is uniform on $[0,1]$. In particular $\|T\|_{HS}^2=1/3$.

Let $R$ reflect the argument and $P$ project onto constants. By CDF symmetry, $T-P=-RTR$. Write the positive eigenvalues of $T$ as $p_1,p_2,\ldots$ in decreasing order and the magnitudes of the negative ones as $q_1,q_2,\ldots$ in decreasing order, padding by zeros as needed. The latter are exactly the positive eigenvalues of $T-P$. Hence

$$p_j\ge q_j\ge p_{j+1}.$$

The first inequality follows by order. For the second, intersect the span of the first $j+1$ positive eigenvectors with the orthogonal complement of the constants. At least $j$ dimensions remain and the two quadratic forms agree there. This proves interlacing by the min-max principle. The argument applies to any continuous symmetric base law with its two-summand CDF in the kernel.

The computation below isolates $p_1=\lambda$ and $q_1=\beta$. For odd $N$ the trace after dropping the first pair is nonnegative by pairing $p_j^N-q_j^N$ for $j\ge2$. For even $N$ every term is nonnegative. In either case the absolute sum of omitted powers is at most $(1/3-\lambda^2-\beta^2)^{N/2}$ by the sequence norm inequality. The analogous bound after dropping just $\lambda$ is $(1/3-\lambda^2)^{N/2}$. The checker proves

$$1/3-\lambda^2-\beta^2 < (0.032\lambda)^2 < \beta^2,\qquad 1/3-\lambda^2 < (0.153\lambda)^2.$$

This gives the claimed signs, both error bounds and the probability growth rate. As a separate check at $N=3$, the three fitness differences are centered Gaussians with pairwise correlation $1/4$. Expanding the three positive-sign indicators and using the bivariate Gaussian sign identity gives $M_3=1+(6/\pi)\arcsin(1/4)$.

## Signed Hermite matrix

Use the orthogonal basis $b_i=(-1)^{\lfloor i/2\rfloor}\mathrm{He}_i$ of probabilists' Hermite polynomials with squared norms $i!$. Before the sign changes, the generating function for the matrix elements follows by exponential tilting:

$$\mathbb E[e^{sX-s^2/2}e^{tY-t^2/2}\Phi((X+Y)/\sqrt2)]=\Phi((s+t)/2).$$

Indeed the tilted Gaussian means are $s,t$, and subtracting an independent normal of variance two from the sum gives variance four. Take the mixed derivative at zero. For $m=i+j=2k+1$ the sign $(-1)^k$ from the derivative is cancelled by the basis signs. Thus $H_{ij}=\langle b_i,Tb_j\rangle$ equals $1/2$ at $(0,0)$, zero at positive even $m$, and otherwise

$$H_{ij}=\alpha (m-2)!!/2^m,\qquad \alpha=1/\sqrt{2\pi},\quad (-1)!!=1.$$

For the first $n=256$ modes the integer table `h` stores $2^{2n-m}(m-2)!!$ at odd indices. The checker brackets $\alpha$ by $z/S,(z+1)/S$ with $S=10^{135}$, using Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, alternating series and integer square tests.

## Residual with a one-sided projection

For an integer trial vector $x$, put $g=\sum_{i<n}x_i b_i$ and $D=\sum i!x_i^2$. The rounded iterations merely select $x$. The filter $T(7T-4I)$ helps find the negative mode. No assumption about convergence, eigenvalue order of the filter or iteration error enters the certificate.

With $y=Hx$ in the retained rows, the Rayleigh quotient of $\pm T$ is $\pm x^T y/D$. The squared norm of the projected image divided by $D$ is $\sum_{i<n}y_i^2/(i!D)$. The first expression is affine and the second is convex in $\alpha$, so the endpoints give valid bounds. `image` scales $y$ by $S2^{2n}$. For the positive mode, $|g|$ also gives a nonnegative piecewise polynomial trial function with integer polynomial pieces and at least the same quotient by kernel positivity.

Only the output rows $i\ge n$ are missing, since the input is a polynomial of degree below $n$. In the orthonormal basis the squared entry in such a row satisfies

$$H_{ij}^2/(i!j!)\le \binom{i+j}{i}4^{-(i+j)}$$

by $((m-2)!!)^2\le m!$ at odd $m$ and $\alpha<1$. Summing over all $j\ge0$ gives $(4/3)3^{-i}$, and then over $i\ge n$ gives $2\cdot3^{-n}$. By Cauchy–Schwarz this bounds the discarded squared norm divided by $D$. Orthogonality lets us add it directly to the squared projected norm.

Let $l,h$ bound the Rayleigh quotient $r$ and let $V$ be the resulting upper bound on the full squared image norm divided by $D$. If the spectrum other than the top eigenvalue $\theta$ lies below $b<l$, then

$$l\le\theta\le h+(V-l^2)/(l-b).$$

Indeed $(\theta-t)(t-b)\le0$ on the spectrum. Averaging with the trial vector gives $(\theta-r)(r-b)\le\operatorname{Var}(t)$. For $T$ we use $b=1/10$, justified by $1/3-l^2<b^2$. For $-T$ use $b=1/50$ after subtracting the squares of both Rayleigh lower bounds from $1/3$. These isolation checks depend only on the lower bounds, so there is no circularity. All final endpoints are rounded outwards with integer division.

## Reproduction and prior work

Run `python3 -I run.py`. The standard library suffices. Every acceptance check uses integer or rational arithmetic. The additional printed intervals concern finite rings and the negative mode. The JSON claim concerns only the Gaussian $K=1$ probability growth constant.

[PR 29](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/29) gave a Newton–Cotes certificate for the Gaussian model. Zjjj10's desk notes 1105 and 1145 describe the reflection and rank-one structure. [woud420's candidate 1313](https://github.com/woud420/left-to-solve-biology/tree/bb1f2d59c743625c5e853b50b3f1ddd8af3681f2/evidence/nk-model-uniform-local-maxima-growth-constant/woud420-1) already uses analytic Hermite coefficients and a total-degree tail with Schur signs to reach width $1.2\cdot10^{-20}$. Here a squared residual with an output-row tail isolates both extremes, and rank-one interlacing controls the sign of the finite-size remainder.
