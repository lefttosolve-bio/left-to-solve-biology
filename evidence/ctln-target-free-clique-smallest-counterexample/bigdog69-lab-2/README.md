# A sharp instability bound and a family with more stable states than the clique maximum

This submission gives two quantitative results for the [CTLN problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample).

* **Small supports.** Every nonclique equilibrium on at most five active neurons has an eigenvalue with real part at least $(\delta-\varepsilon)/2$ in the active Jacobian. A directed triangle attains equality. This rules out a stable nonclique on five neurons throughout the legal region. The verifier also checks known examples on six neurons at special weights and nine at the standard weights.
* **Many supports.** For every $n\ge25$ an explicit network has more stable fixed points than the maximum possible number of target-free cliques on $n$ vertices. For instance, at $n=27$ there are 19,683 stable nonclique supports and 27 stable clique supports, for a total of 19,710. The result holds on a parameter box around the standard weights.

## How to reproduce

Run `python3 -I run.py` using Python 3.12 and the standard library. The checker uses integer and rational arithmetic. It stops with an error if any case is unresolved. Require exit code zero and the final JSON line `{"interval":["6","6"]}`. This interval records the minimum over all legal weights. The checks of the standard-weight example and the count theorem run before that line is printed. The combinatorial lifting argument is given in Part II.

## Part I. A sharp instability bound for active noncliques on at most five vertices

Use the [Left to Solve CTLN equations](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample) with uniform drive $\theta>0$. Allow $0<\varepsilon\le1$ and $\delta>0$, including weights outside the usual legal region. Write $J_\sigma=-I+W_{\sigma\sigma}$ for the active Jacobian and $\alpha(J_\sigma)$ for the largest real part of its eigenvalues.

**Claim.** If a fixed point has a nonclique support $\sigma$ of size at most five, then

$$
\alpha(J_\sigma)\ \ge\ \frac{\delta-\varepsilon}{2}.
$$

This is sharp at every parameter pair in that range. The directed three-cycle has a uniform positive equilibrium with equality. In particular, at standard weights even the least unstable nonclique on at most five active vertices has a growing mode with real part at least $1/8$ in model time units. The bound applies to the active block in larger networks as well. No nondegeneracy or invertibility assumption enters this bound.

The project asks two questions.

1. **Can five neurons suffice at legal weights?** No. Legality forces $\delta>\varepsilon$, and the bound excludes every nonclique support of size at most five. A six-neuron example below attains the minimum. The final JSON interval $[6,6]$ encodes this minimum.
2. **Can the standard weights give a counterexample?** Yes. A nine-neuron example below witnesses it. This certificate does not require a minimality claim at those weights.

### Proof

Let $m=|\sigma|$ and $N$ be the zero-diagonal missing-arc matrix on the support. Its entry $N_{ij}$ is one when $j\ne i$ and the arc $j\to i$ is missing. Let $U$ denote the all-ones matrix. On the active block,

$$
 A=-J_\sigma=\varepsilon I+(1-\varepsilon)U+(\varepsilon+\delta)N,\qquad Ax=\theta\mathbf 1,\quad x>0.
$$

**Remove the weight ratio from the spectral test.** Set $b=2(1-\varepsilon)/(\varepsilon+\delta)\ge0$. Then

$$
 J_\sigma=\frac{\delta-\varepsilon}{2}I-\frac{\varepsilon+\delta}{2}B(b),
 \qquad B(b)=I+2N+bU.
$$

It suffices to find one eigenvalue of $B(b)$ with real part at most zero. We will do this for **every** $b\ge0$ once a graph passes a necessary test for a positive equilibrium. For the directed triangle, $N$ is a cyclic permutation. Its two nontrivial cube roots of unity act on the zero-sum subspace, where $U$ vanishes. Hence $B(b)$ has eigenvalues $3+3b$ and $\pm i\sqrt3$, giving equality. The common row sum of $A$ is positive, so the uniform equilibrium exists.

**Eliminate impossible input patterns.** Define $R_i=\{j:N_{ij}=1\}$ and $c=1+\delta/\varepsilon>1$. The fixed-point equations give the same value of

$$
 x_i+c\sum_{j\in R_i}x_j
$$

for every $i$. Thus equal rows imply equal coordinates. Let $L_i$ be the multiset of row labels $R_j$ over $j\in R_i$. If some $L_i$ contains all of $L_k$ plus an extra copy of label $R_k$, then $\sum_{j\in R_i}x_j\ge\sum_{j\in R_k}x_j+x_k$. Subtraction gives $x_i\le(1-c)x_k<0$, a contradiction. Equal rows are used only to compare coordinates. No graph contraction or change of dimension is made.

**Exclude positive stability.** For the remaining rows form

$$
 P(z)=\det(zI+B(b))=z^m+p_1z^{m-1}+\cdots+p_m.
$$

Every $p_i$ is affine in $b$ because the rank-one term has identical columns, so its contribution from any two columns vanishes. Evaluation at $b=0,1$ recovers the entire polynomial exactly. If all eigenvalues of $B(b)$ had positive real parts, $P$ would have only roots with negative real part. Each real linear or conjugate-pair quadratic factor then has strictly positive coefficients. The leading Hurwitz minors must also be strictly positive by Routh–Hurwitz.

Write $a,d,e,f,g$ for $p_1,\ldots,p_5$ with zeros for missing entries. Set $Q=af-g$. The minors used are

$$
 H_2=ad-e,\qquad H_3=eH_2-aQ,\qquad H_4=fH_3-g(dH_2-Q).
$$

The checker tests $H_j$ only when $j<m$. These formulas expand the first $j$ rows and columns of the matrix with entries $p_{2s+1-r}$ for zero-based row $r$ and column $s$, where $p_0=1$ and out-of-range entries vanish. For every surviving graph one $p_i$ or $H_j$ has **all coefficients in $b$ nonpositive**, including the constant term. This permits the zero polynomial and covers $b=0$. Strict positivity is impossible, proving the bound.

**Finite coverage.** Simultaneously permuting rows and columns preserves the equations and spectrum. Relabel the vertices in order of nondecreasing missing-input counts. For each nondecreasing sequence of $m$ integers from $0$ through $m-1$, choose every subset of the prescribed size from each row's $m-1$ allowed sources. Only the all-zero sequence is skipped. This covers every nonclique and may repeat equivalent graphs. No isomorphism checker is needed. The number of descriptions before the row test is $\sum_{d_1\le\cdots\le d_m}\prod_i\binom{m-1}{d_i}-1$.

| Active size | Descriptions | Row obstruction | Coefficient obstruction | Hurwitz obstruction | Unresolved |
|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 1 | 1 | 0 | 0 |
| 3 | 25 | 14 | 9 | 2 | 0 |
| 4 | 730 | 459 | 238 | 33 | 0 |
| 5 | 70,435 | 46,623 | 21,301 | 2,511 | 0 |

**Clique supports.** On a clique, each coordinate is $v=\theta/[m-(m-1)\varepsilon]>0$, and the active Jacobian is strictly stable. An outside vertex missing $r$ inputs from this clique has net input $(\varepsilon-r(\varepsilon+\delta))v$. This is positive for a target ($r=0$) and strictly negative for $r\ge1$. Hence a clique with a target cannot be a fixed-point support, including for a singleton.

### Exact witnesses and implementation

Bit $j$ of mask $i$ indicates a missing arc $j\to i$, with indices starting at zero. The drive is 1.

| Graph | Masks | $(\varepsilon,\delta)$ | Scaling $D$ |
|---|---|---|---:|
| [Geneson's six-neuron graph](https://arxiv.org/abs/2607.21396), parameters from [#5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/5) | 48, 32, 32, 19, 12, 24 | $(1/100,29/2500)$ | 2,500 |
| [jaykobdetar's nine-neuron graph in #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) | 160, 24, 290, 128, 320, 130, 10, 272, 10 | $(1/4,1/2)$ | 4 |

Both graphs have full support, so no outside inequalities remain. For each, set $M=D(I-W)$. The program checks legality and graph structure, computes $y=\operatorname{adj}(M)\mathbf1$, checks $My=\det(M)\mathbf1$, $y>0$ and $\det(M)>0$, and reports $x=Dy/\det(M)$. It verifies all leading Hurwitz minors of $\det(zI+M)$ by eliminating each column with a strictly positive pivot. Each step multiplies each remaining row by that pivot before subtraction, preserving the signs of the relevant determinants. Scaling by $D>0$ preserves stability.

For both witnesses, $M\equiv I\pmod 3$. Every principal determinant therefore equals one modulo three. Replacing any one column of a principal block by ones still gives determinant one modulo three. This proves global nondegeneracy in both cases.

The shared integer routine uses the Faddeev–LeVerrier recurrence for $\det(zI+M)$. With $B_0=I$, compute $p_k=\operatorname{tr}(MB_{k-1})/k$ and $B_k=p_k I-MB_{k-1}$. Comparing coefficients in $(zI+M)\operatorname{adj}(zI+M)=\det(zI+M)I$ and taking the trace of the adjugate for the determinant derivative gives the recurrence and $B_{m-1}=\operatorname{adj}(M)$. Each division is checked for zero remainder.

### Related work

The minimum was already reported by [Poindexter](https://zenodo.org/records/21747508), [Evidence Press](https://evidencepress.org/releases/ctln-six-is-minimal/) and in [#5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/5), [#9](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/9) and [#63](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/63). See also [#252](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/252) for a six-neuron classification and [#222](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/222) for standard-weight minimality. The contribution here is a quantitative lower bound on the active spectral abscissa and its one-variable certificate. The proof uses an exhaustive certificate, without a Lean formalization.

## Part II. More stable states than the maximum number of target-free cliques

Work in the [CTLN problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample) with drive $\theta=1$. For any integer $n\ge25$ put $m=\lceil n/3\rceil$, $b=3m-n$ and $M(n)=2^b3^{m-b}$. Let $d=5$ if $m=11$ or $m\ge16$, and $d=6$ otherwise. There is an explicit $n$-vertex network whose exact number of strictly linearly stable fixed points is

$$
M(n)+3^{m-d}.
$$

The first summand consists entirely of nonclique supports. The second consists entirely of target-free clique supports. The **same graph** works throughout the independent relative perturbations

$$
\varepsilon=(1+u)/4,\quad \delta=(1+v)/2,\qquad |u|,|v|\le r,
$$

where $r=0.003$ for $m=9$ and $0.0032$ for $m\ge10$. These closed boxes are legal. Scaling $\theta$ to any positive value scales the solutions and preserves stability.

By [Curto, Geneson and Morrison, Theorem 1.10](https://doi.org/10.1016/j.aam.2023.102652), $M(n)$ is the maximum number of **target-free cliques** on $n$ vertices. Indeed each is a maximal clique in the undirected graph of mutual arcs, so the Moon–Moser bound applies. A complete multipartite mutual graph with $b$ pairs and $m-b$ triples attains this clique bound. The construction here exceeds this benchmark for **total stable states** by a factor of at least $730/729$ for all $n\ge25$ and $244/243$ for $n\ge46$. It gives a lower bound for the best possible network. It leaves both optimality and smaller sizes open.

| n | m | Nonclique states | Clique states | Total |
|---:|---:|---:|---:|---:|
| 25 | 9 | 8,748 | 27 | 8,775 |
| 27 | 9 | 19,683 | 27 | 19,710 |
| 33 | 11 | 177,147 | 729 | 177,876 |
| 48 | 16 | 43,046,721 | 177,147 | 43,223,868 |

### Step 1. Build a graph with exactly two stable supports

Use zero-based numbering. Bit $j$ in row $i$ marks a **missing** arc $j\to i$. The diagonal is always zero. Write $N$ for this missing-arc matrix and $U$ for the all-ones matrix. The first $p$ rows form a core. Every other row, called a tail row, contains missing inputs only from the core. Tail vertices send an arc to every other vertex. Define the common nine-row core $K=(66,24,10,64,132,66,144,10,22)$.

| m | Core rows | Tail rows | Clique mask on the core |
|---:|---|---|---:|
| 9 | 6,32,80,33,3,68,3 | 40,73 | 14 |
| 10 | 64,24,10,64,132,66,144,3 | 35,96 | 57 |
| 11 | 66,260,160,64,66,258,132,258,64 | 25,32 | 285 |
| 12 | 66,24,10,64,132,66,144,10,64 | 64,41,256 | 313 |
| 13 | K | 0,297,4,64 | 57 |
| 14 | K | 0,297,4,64,132 | 57 |
| 15 | K | 0,297,4,64,66,256 | 57 |
| 16 or larger | K | 6,128,256,256,256,256,260 then the first $m-16$ terms of the repeating sequence 0,4,66,262 | 57 |

Extend the indicated core clique by all tail vertices whose masks are disjoint from that core clique. Call this extended set $C$. It omits exactly $d$ vertices. Its members receive every other member's arc and each nonmember misses at least one arc from $C$. Each new four-row block belongs entirely to $C$. A clique has scaled active matrix $I+sU$ with $s=1/\varepsilon-1>0$. Its uniform fixed point is positive and every outside input is strictly negative by the missing arc. Thus $C$ is stable.

#### Why no third support can be stable

Set $c=1+\delta/\varepsilon$, so $2.987\le c\le3.013$. Write $A=(I-W)/\varepsilon=I+cN+sU$. Any equilibrium has nonempty support and satisfies $q=\theta/\varepsilon-s\sum x_i>0$ because $x_i+c(Nx)_i=q$ at each active vertex. Normalize $y=x/q$. If no core vertex were active, every core vertex would receive strictly positive drive. With active core $S$, the requirements are therefore

$$
B y_S=\mathbf1,\quad B=I+cN_{SS},\quad y_S>0,
\qquad cN_{iS}y_S>1\quad (i\text{ inactive in the core}).
$$

For any tail $i$, $y_i=\max(0,1-cN_{iS}y_S)$ is forced, and zero drive would violate strictness. Conversely $q=(\theta/\varepsilon)/(1+s\sum y_i)$ reconstructs the solution. A stable active set $L$ must have $\det A_{LL}>0$ since all eigenvalues have positive real parts. The identity

$$
A_{LL}=(I+cN_{LL})(I+s y_L\mathbf1^\top)
$$

gives $\det A_{LL}=\det B\,(1+s\sum y_i)$ by block triangularity. Thus $\det B>0$ is necessary even before applying Cramer's rule. This excludes singular cases.

The checker examines 1,905 nonempty proper candidate core supports other than the selected cliques across the five distinct cores. Parameterize $c=(2987+26t)/1000$ on $0\le t\le1$. Let $D=\det(1000B)$, with $P_j$ its determinant after replacing column $j$ by ones. Then $y_j=1000P_j/D$. The routine **classify** proves that at least one of $D$, a $P_j$, or an inactive margin $(2987+26t)\sum_j N_{ij}P_j-D$ is strictly negative on the whole interval for each rejected candidate. For the full core, **feasibility** proves $D>0$, all $P_j>0$ and all tail activation margins $D-(2987+26t)\sum_j N_{ij}P_j>0$. This proves strict existence on the full nonclique. It remains to establish stability there.

#### Why the full support is stable for arbitrarily many tails

Let $a$ be the number of tails, and $w^\top$ the sum of their missing-arc rows on the core. In coordinates consisting of the core and the sum of the tail activities, the quotient of $A$ is

$$
Q(c,s)=\begin{pmatrix}
I+cN_{\rm core}+sU & s\mathbf1\\
as\mathbf1^\top+cw^\top & 1+as
\end{pmatrix}.
$$

The kernel of the projection has eigenvalue 1 throughout. For $T\ge c$ use
$Q(c,s)=(1-c/T)I+(c/T)Q(T,s')$ where $s'=Ts/c=T(3-u)/(3+u+2v)$. Positive real parts at $(T,s')$ suffice. For $m\ge10$ take $T=3.013$ and enclose $s'$ by $[2.987,3.04]$. For $m=9$ split the $u$ interval into 16 equal closed strips. On $u_0\le u\le u_1$ use $T=1+2(1+r)/(1+u_0)$ and the extrema of $s'$ at $(u_1,r)$ and $(u_0,-r)$. At fixed $T$, the expression for $s'$ decreases in each of $u$ and $v$.

After clearing denominators with one constant positive integer, form $\det(zI+Q)$ for the scaled quotient and test every leading Hurwitz minor for positivity. The shared trace recurrence called from **hurwitz** computes its coefficients with checked exact divisions. Write $s'$ as an affine function of $t$ on the unit interval. For $m\ge16$ write $m=16+j+4k$, $0\le j\le3$, $k$ a nonnegative integer. For fixed $k$ the variable part in $s'$ is rank one. For fixed $s'$ only the last row varies with $k$. Each characteristic coefficient is affine in each variable separately. Thus minor $h$ has degree at most $h$ in each variable.

For each residue $j$, expand the minor in the Newton basis $\binom{k}{i}$ by forward differences at integer block counts. The program proves that the constant coefficient is strictly positive throughout $0\le t\le1$ and all other coefficients are either identically zero or strictly positive there. Since the binomial basis is nonnegative at every nonnegative integer $k$, this covers all block counts. The first seven fixed sizes require only the constant coefficient. All active eigenvalues of $-I+W$ therefore have negative real parts.

**Polynomial test used throughout.** For a polynomial $p$ of degree at most $h$, evaluate at integers $0,\ldots,h$. Newton's formula yields $h!\,p(t)$ in the ordinary power basis using integers. The routine **positive** requires all coefficients of $(1+z)^h h!\,p(z/(1+z))$ to be strictly positive. This proves positivity through both endpoints, including $t=1$ by the degree-$h$ coefficient. This criterion is sufficient and is only used when it passes. The determinants in the support classification and feasibility tests have degree at most the corresponding core subset size. The evaluations outside the unit interval serve polynomial interpolation.

### Step 2. Multiply states by replacing vertices with groups

Replace each vertex of the $m$-vertex base by three vertices, except for $b$ vertices **outside** $C$ which receive two each. Choose the first $b$ such vertices in numerical order. Within a group put no arcs. Between groups copy each directed base arc to every possible ordered pair.

* Two active vertices from the same group give a difference eigenvector of the active Jacobian with eigenvalue $\delta>0$. A stable support has at most one per group.
* With one active representative in a group, each unused member's net input is $-\delta x_i<0$, since all inputs from other groups match those of the representative. An entirely unused group has the original inactive drive.
* Thus the active Jacobian, fixed point equations and remaining outside tests are exactly those of the represented base support. Every stable state of the base lifts once for every way of choosing its representatives, and every stable state arises this way.

Full support contributes $2^b3^{m-b}$ choices. All vertices of $C$ have groups of size three and give $3^{m-d}$ choices. This proves the formula. At the center, $A=I+3N+3U$ is the identity modulo 3, so every principal determinant and every such determinant with one column replaced by ones is 1 modulo 3. The standard networks are globally nondegenerate. Away from the center the claim uses exactly the strict stability definition in the problem.

### Sources and scope

The graph data draw on [jaykobdetar's #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [woud420's #253](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/253) ([source at a386f30](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a386f30e324132dcf70d706e2ce021952e55be08/evidence/ctln-target-free-clique-smallest-counterexample/woud420-9/run.py)). Orders 9–14 are relabelled witnesses. The larger construction reuses the nine-row core of order 13. The one-dimensional reduction and use of forward differences follow the strategy in #253. [Our #257](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/257) bounds the exact independent perturbation radius for the order-nine example. The present calculation gives the exact number of stable states for this family. Both computer-assisted arguments await mathematical review. No priority claim is made.
