# Square-root growth of the uniform CTLN stability threshold

The exact interval **[1,1]** answers part (b) of the [problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample). The program constructs a 49-neuron example at the standard pair with full support and unit drive. Existence there is already known from [PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54), which has a smaller example. The new mathematical result is a quantitative family and a matching order of growth under equal activity. It neither improves the unrestricted standard-pair minimum nor relies on the order-24 classification of [desk candidate 15840](https://github.com/PengbiaoXuEPFL/left-to-solve-biology/tree/4995d830b256a8ef9db5dad1b78cb21ee7c24214/evidence/ctln-target-free-clique-smallest-counterexample/PengbiaoXuEPFL-3).

## Results and scope

Use the parameter $q=\delta(1-\varepsilon)/\varepsilon$. As in [Liu, Section 1](https://arxiv.org/pdf/2612.00072#page=2), let $q^*(n)$ be the supremum of legal $q>1$ at which a globally nondegenerate, nonclique CTLN on exactly $n$ vertices has a linearly stable fixed point of full support. Give an empty class value one. Write $q_{\rm u}$ for the same quantity with equal activities and $q_{\rm a}$ when the support graph must in addition admit a fixed-point-free automorphism. Then $q_{\rm a}\le q_{\rm u}\le q^*$. With
$$
 a=\sqrt2\log\frac{3+\sqrt2}{3-\sqrt2}
$$
the bounds proved here are
$$
 \liminf_{n\to\infty}\frac{q^*(n)}{\sqrt n}\ \ge\
 \liminf_{n\to\infty}\frac{q_{\rm u}(n)}{\sqrt n}
 \ \ge\ \frac1{\sqrt{12}\,a},\qquad
 \liminf_{n\to\infty}\frac{q_{\rm a}(n)}{\sqrt n}
 \ \ge\ \frac1{\sqrt{24}\,a}.
$$
Also $q_{\rm u}(n)\le n/\sqrt{n-1}-1$ for $n\ge2$. Thus $q_{\rm u}$ and $q_{\rm a}$ both have order $\sqrt n$. For the unrestricted $q^*$ this gives a lower bound only. The lower bounds hold even with rational parameters.

The background includes [Geneson's counterexample](https://arxiv.org/abs/2607.21396), [Liu's divergence theorem and growth question](https://arxiv.org/pdf/2612.00072#page=11), a [logarithmic lower-bound project](https://www.trureturing.org/research/liu-2026-ctln-logarithmic-lower-bound/), the [all-weights construction in PR 283](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/283), and the [uniform examples in PR 343](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/343). The proof uses a quadratic-size binary realization of a powered path polynomial. No priority claim is needed for the argument.

## Exact reproduction

Run `python3.12 -I run.py` with assertions enabled. Only the standard library is used. All degrees, vertex labels and matrix indices are explicit. A graph is a list of rows of its **missing** matrix $N$, with labels starting at zero. Row $i$ lists the missing sources $j$ of vertex $i$. The CTLN contains every other arc between distinct vertices. All supports in the checker are the full vertex set.

| $n$ | $\varepsilon$ | $\delta$ | $q$ | Each coordinate at unit drive |
|---:|---:|---:|---:|---:|
| 49 | $1/4$ | $1/2$ | $3/2$ | $4/169$ |
| 98 | $1/8$ | $5/16$ | $35/16$ | $16/1423$ |
| 361 | $1/79$ | $1/12$ | $13/2$ | $948/339637$ |
| 722 | $1/79$ | $1/12$ | $13/2$ | $948/677533$ |

The second and fourth rows are doubled missing matrices, with an involution swapping the two copies. For comparison, [Liu, Table 1](https://arxiv.org/pdf/2612.00072#page=11) includes a $q=13/2$ example on 10,069,305 vertices. This compares explicit sizes at one ratio without claiming a minimum. These are exact Python computations with a mathematical proof. They carry no Lean certification.

To obtain the two base adjacency lists directly, run the following beside the checker.

```python
from runpy import run_path
r = run_path("run.py")
standard = r["graph"]((2, 1, 1), 7)
high = r["graph"]((2,) + (1,)*8, 19)
```

## Equal activity and the upper bound

Use $N_{ij}=1$ when $j\to i$ is a missing edge for $i\ne j$. Set $s=1/\varepsilon-1$ and $t=1+\delta/\varepsilon$. On the induced support the active system has coefficient matrix
$$
I-W=\varepsilon(I+tN+s\mathbf1\mathbf1^T).
$$
A uniform equilibrium is equivalent to a constant row sum $d$, and the active value at drive $\theta>0$ is $\theta/[\varepsilon(1+td+ns)]$. On the uniform line the coefficient matrix has positive eigenvalue. On the quotient by that line the last term vanishes, so strict stability is equivalent to $\Re\lambda>-1/t$ for every quotient eigenvalue of $N$. The graph is a nonclique because $d>0$.

For the converse let $p$ count the nonzero eigenvalues $\lambda$ on this quotient with algebraic multiplicity. They sum to $-d$, so $p\ge1$. Their product has absolute value at least one by dividing the monic integer characteristic polynomial by $X-d$ and every factor $X$. Thus $\sum|\lambda|^2\ge p$. Also $\sum\lambda^2=\operatorname{tr}(N^2)-d^2\ge-d^2$. Each $x=\Re\lambda$ satisfies $-1/t<x\le d$, giving $x^2\le(d-1/t)x+d/t$, with strict inequality for some $x$ since the sum is negative. Hence
$$
p\le2\sum x^2-\sum\lambda^2
<-d^2+2d(p+1)/t\le(p+1)^2/t^2.
$$
Since $\sqrt p+1/\sqrt p$ increases for $p\ge1$ and $p\le n-1$, we have $t<n/\sqrt{n-1}$. Since $q=(t-1)s/(s+1)<t-1$, this proves the upper bound on $q_{\rm u}$.

## The realization used in the lower bound

Let $k\ge3$ be an integer. For positive integers $w_2,\ldots,w_k$ set $m=\sum_{i=2}^k w_i$, and define
$$
H_0=1,\qquad H_1=X+1,\qquad H_j=XH_{j-1}+w_jH_{j-2}.
$$

**Realization theorem.** For every integer $d\ge2m-1$ there is an explicit binary matrix $N$ of size $b=d(k+m-1)$, with diagonal zero and every row sum $d$, such that
$$
\det(XI-N)=X^{b-kd-1}(X-d)H_k(X)^d.
$$
In particular, the construction works at the limiting degree $d=2m-1$. For a first-return construction of this spectrum one cannot take a smaller $d$, since $\operatorname{tr}(N^2)=d(d+1-2m)\ge0$.

## 1. Counting paths ending anywhere

Write $P_j(z)=z^j H_j(1/z)$ and $P=P_k$. The recursion telescopes to
$$
P_0=1,\qquad P_j=1+z+z^2\sum_{\ell=0}^{j-2}w_{\ell+2}P_\ell
\quad (1\le j\le k).
$$
Use a directed acyclic multigraph whose arcs point from a state to earlier states. Count paths starting at $v$ and ending anywhere, including the length-zero path, by the polynomial
$$
F_v=1+z\sum_{v\to u}F_u.
$$
Parallel arcs occur with multiplicity. The aim is to realize $F_o=P^d$ at one final state $o$, keeping every outdegree at most $d$.

Suppose an ordered list of $r$ distinct states, called the pool, has polynomial sum
$$
S_r=(P^r-1)/z.
$$
Start with the empty pool at $r=0$. In round $r$, for $0\le r<d$, let $G_{r,j}=P^r P_j$. Create a fresh state for $G_{r,0}=P^r$ by pointing to the pool. For $j\ge1$, telescoping gives
$$
G_{r,j}=1+z\left(S_r+P^r+z\sum_{\ell=0}^{j-2}w_{\ell+2}G_{r,\ell}\right).
$$
It suffices to represent the parentheses by a new list of $r+1$ distinct states. For $j<k$ the state pointing to this list realizes $G_{r,j}$. Only $j=1,\ldots,k-2,k$ are needed, as $G_{r,k-1}$ never occurs on the right. At $j=k$ keep only the list, whose polynomial sum is $S_{r+1}$. The next round creates a new $G_{r+1,0}$. After the last round, create the final root $o$ by pointing to the pool of size $d$. Its polynomial is $1+zS_d=P^d$.

## 2. Fitting the lists into the degree bound

Let $c=d-r$, and let $A_j=\sum_{h=2}^j w_h$, with $A_1=0$. For a given $j$, make the ordered list of $A_j$ targets formed by $w_{\ell+2}$ copies of each $G_{r,\ell}$, in increasing order of $\ell=0,\ldots,j-2$. All these states already exist. Even the last iteration, which skips $j=k-1$, uses only states up to $G_{r,k-2}$.

Form a principal state pointing to the old pool together with the first $\min(c,A_j)$ targets. Reuse the same principal state whenever this prefix has already been used in the round. In particular, the empty prefix at $j=1$ gives $G_{r,0}$ itself. At capacity $c=1$ the one-entry prefix gives $G_{r,1}$, because that state points exactly to the old pool and one copy of $G_{r,0}$. It exists by the time a nonempty prefix is needed, also when $k=3$.

If $A_j\le c$, append the principal state to the old pool to obtain the desired list. Otherwise let $e=m-c$ and $q=d-m-e$. The overflow has length $A_j-c\le e$. The inequalities
$$
1\le e\le m-1,\qquad 0\le d-2m+1\le q<d-m<r
$$
follow from $d\ge2m-1$. Number the pool slots from zero. Its slot $q$ is still the principal state installed at the end of round $q$, with outdegree $q+m=d-e$. Indeed round $q$ had capacity at least $m$, and the replacement slots in the earlier overflow rounds were strictly larger than $q$. Make a **new** state with the same outgoing multiset as the state in slot $q$, adding all overflow targets. Its outdegree is at most $d$. Replace slot $q$ by this copy in the current list and append the principal state. Start from the unchanged old pool for each $j$. Only the final list at $j=k$ becomes the pool for the next round.

These operations add precisely $z$ times the target polynomials of the overflow to the list sum, because the constant terms in the replacement cancel. The principal state contributes $P^r$ plus $z$ times the target polynomials of the prefix. This proves the identity in Section 1 and the invariant on the pool.

Every new list has distinct state labels. In the overflow case the replacement is fresh and the principal state was made during the current round, outside the old pool. The only two special reuses of $G$ states described above are also outside the old pool. No outgoing list of an older state is changed. All arcs point to earlier states.

At $r=0$ the old pool is empty and there is no overflow. At $r=d-m$ the capacity is exactly $m$, and the final prefix fits without replacement. In the uniform case $d=2m$ this is $r=m$. At $r=d-1$ the capacity is one, the last replaced slot is $d-2m+1$, and the final pool has size $d$. The construction is valid also when that slot is zero.

## 3. First returns and the spectrum

Fill each row of outdegree $h$ by adding $d-h$ arcs to $o$. There is no loop because $o$ already has outdegree $d$. Call the resulting nonnegative integer adjacency matrix $B$, with row $v$ listing the successors of $v$. Before filling, the number of paths of length $j$ from $o$ was $p_j=[z^j]P^d$. These are exactly the paths avoiding a return to $o$ for $j$ steps. Thus the number of first returns of length $j\ge1$ in $B$ is $d p_{j-1}-p_j$. The empty path has count $p_0=1$. Every directed cycle visits $o$, and a first return has no repeated nonroot state. In the determinant expansion only the empty family and the single cycles contribute. Therefore
$$
\det(I-zB)=1-\sum_{j\ge1}(dp_{j-1}-p_j)z^j=(1-dz)P(z)^d.
$$

Give each state $v$ at least as many clones as the greatest multiplicity with which it occurs in any one outgoing row. Every clone of $u$ points to the first $B_{uv}$ clones of $v$. This gives a binary matrix with zero diagonal and row sum $d$. Its image is in the subspace of vectors constant on each clone class. Its restriction there is $B$, so all additional eigenvalues are zero. No diagonalizability assumption is needed.

## 4. Exact size of the binary construction

Call states other than the $G_{r,j}$ states and $o$ auxiliary. Each is a principal or a replacement state. It only appears in lists with distinct members, or in copies of their outgoing rows disjoint from the new targets. Thus one clone per auxiliary state suffices. Use $d$ clones of $o$.

At a given round the sequence of prefix lengths before truncation is
$$
0=A_1<A_2<\cdots<A_{k-2}<A_k=m,
$$
read as $(0,m)$ for $k=3$. For each successive interval $(a,b)$, a principal state is needed if $a<c$, and a replacement state if $c<b$. There is one such state plus one extra exactly if $a<c<b$. At $c=1$, reuse of $G_{r,1}$ saves one principal state. As $r$ ranges from zero to $d-1$, $c$ runs through $d,d-1,\ldots,1$. The total number of capacities strictly inside these intervals is $m-(k-2)$. The total number of auxiliaries is therefore
$$
d(k-2)+m-k+2-1.
$$

For $G_{r,\ell}$ use $w_{\ell+2}$ clones, reduced by one if $c$ cuts strictly inside its consecutive run in the full target list. This is always at least one. In the split case no single principal or replacement row receives the entire run. The only early rows copied in later rounds are final principal states with unsplit target lists, and the extra targets appended to such a copy come from a different round. A $G$ state appearing in a pool can occur there just once, and the reuse of $G_{r,1}$ as a principal occurs in the last round only. Thus the stated multiplicities suffice even for copied rows. Across all rounds there are exactly $\sum_{j=2}^k(w_j-1)=m-k+1$ split runs. The $G$ states therefore cost $dm-(m-k+1)$ clones in all. Adding the three counts gives
$$
b=d+[d(k-2)+m-k+1]+[dm-(m-k+1)]=d(k+m-1).
$$

This proves the realization theorem. The trace obstruction follows by summing the squares of the roots of the characteristic polynomial, since the first two nonleading coefficients of $H_k$ are $1,m$.

## 5. Finite certificates and global nondegeneracy

For the block of order 49 take $k=4$, $w=(2,1,1)$, $d=7$. Its polynomial is $X^4+X^3+4X^2+2X+2$. At order 361 use $k=10$, $w=(2,1,1,1,1,1,1,1,1)$, $d=19$. Here
$$
 H=X^{10}+X^9+10X^8+8X^7+35X^6+21X^5+50X^4+20X^3+25X^2+5X+2 .
$$
The code verifies the determinant both by counting walks in the acyclic graph and by a separate computation from the final binary rows. The latter collapses identical rows, recovers the first-return polynomial of the resulting quotient and divides out the prescribed monic factors exactly.

For each finite example let $t=P/Q$ in lowest terms, and let $h$ count copies of the block. The constant vector above solves every active equation exactly. There are no inactive vertices. Put $L=Q(1+s)$. The full monic characteristic polynomial of the scaled Jacobian $L(W-I)$ is
$$
 (X+Q+Pd+Qns)(X+Q+Pd)^{h-1}
 (X+Q)^{n-h(kd+1)}
 \left[(-P)^k H_k\!\left(-\frac{X+Q}{P}\right)\right]^{hd}.
$$
The code expands this product and rescales all coefficients to the rational characteristic polynomial of $W-I$. The linear factors are strictly stable. It checks the bracketed factor by both rational Routh recursion and independent positive Hurwitz leading minors. Thus every factor is strictly stable, making the full system nonsingular and the positive solution unique on full support.

For global nondegeneracy use primes $3,7,13,13$, respectively, in the four rows. Both $s$ and $t$ reduce to zero modulo the indicated prime, and $\varepsilon$ reduces to one. Every principal coefficient matrix reduces to the identity. Its determinant and each determinant replacing one column by ones therefore equal one modulo that prime. This also rules out a threshold equality at an external vertex of any smaller support, since adjoining it with zero activity would violate the corresponding column replacement test.

In addition the code checks instances from the asymptotic family, including the capacities at both ends and extensions by two and three vertices. The proof for arbitrary order is mathematical and does not depend on extrapolating these checks.

## 6. An improved path constant

Use the quadratic realization for the positive weights $w_2=3$, $w_j=2$ for $j\ge3$. Write $m=2k-1$ and choose $d=2m$. The size of the binary block is
$$
 b=d(k+m-1)=(4k-2)(3k-2).
$$
The polynomial $H_0=1$, $H_1=X+1$, $H_j=X H_{j-1}+w_jH_{j-2}$ has positive real-part damping. More precisely, set
$$
 \rho_k=\max_{H_k(\lambda)=0}(-\Re\lambda),\qquad
 a=\sqrt2\log\frac{3+\sqrt2}{3-\sqrt2}.
$$
Then
$$
 \limsup_{k\to\infty} k\rho_k \le a.
$$

## 7. Proof of the spectral strip

Put $Q_k(X)=(-1)^k H_k(-X)$. This is the characteristic polynomial of the skew-symmetric path with upper entries $\sqrt{w_2},\ldots,\sqrt{w_k}$ and opposite lower entries, plus a one on its first diagonal entry. Thus a zero $w$ satisfies $\Re w=|x_1|^2/\|x\|^2>0$ for an eigenvector $x$, since the path recurrence precludes $x_1=0$.

Write $F_0=1$, $F_1=X$, $F_j=XF_{j-1}+2F_{j-2}$. Expansion at the first vertex gives
$$
 Q_k=(X-1)F_{k-1}+3F_{k-2}.
$$
Choose $z$ with $w=\sqrt2(z-z^{-1})$, $r=|z|>1$, and put $y=-1/z$. This is possible because $zy=-1$ and neither choice has modulus one. With $A(z)=2z^2-\sqrt2 z+1$ the recurrence gives
$$
 F_j(w)=2^{j/2}\frac{z^{j+1}-y^{j+1}}{z-y},\qquad
 z^{k-1} A(z)= y^{k-1} A(y).
$$
The two zeros of $A$ have modulus $1/\sqrt2$. Thus $|A(z)|\ge 2(1-1/\sqrt2)^2$ and $|A(y)|\le3+\sqrt2$. In particular $r^{2k-2}=|A(y)/A(z)|$ is bounded above by an absolute constant and $\log r=O(1/k)$ uniformly over the eigenvalues.

For each $k$ take a maximizing root. On any convergent subsequence of the arguments, write $z/r\to e^{i\theta}$ and $u=\cos\theta\in[0,1]$. The nonnegativity follows from $\Re w>0$. Then
$$
 (2k-2)\log r \longrightarrow
 \tfrac12\log\frac{3+8u^2+6\sqrt2 u}{3+8u^2-6\sqrt2 u}
 =\operatorname{artanh} h(u),\qquad h(u)=\frac{6\sqrt2 u}{3+8u^2}.
$$
Indeed $|A(e^{i\theta})|^2=3+8u^2-6\sqrt2 u$, and $y\to-e^{-i\theta}$. Since $\Re w=\sqrt2(r-r^{-1})\Re(z/r)$ and $r-r^{-1}=2\log r+O((\log r)^3)$, every such limit of $k\rho_k$ equals $\sqrt2 u\operatorname{artanh} h(u)$.

This last expression is increasing on $[0,1]$. For $0<u\le1$ set $x=u^2$ and $h=h(u)$. Then $0<h<1$, and $\operatorname{artanh}h\ge h+h^3/3$ implies
$$
 \frac{(u\operatorname{artanh}h)'}{h}
 \ge 1+\frac{h^2}{3}+\frac{3-8x}{(3+8x)(1-h^2)}
 =\frac{18(9+48x-32x^2)}{(3+8x)^2(9-24x+64x^2)}>0.
$$
The endpoint value gives $a$. Compactness of the unit circle now proves the stated limsup.

In fact $k\rho_k\to a$ for this particular path. To obtain the reverse inequality put $l=k-1$ and $z=\exp(v/(2l))$. The root equation becomes
$$
 e^v A(e^{v/(2l)})-(-1)^l A(-e^{-v/(2l)})=0.
$$
For each parity $\nu$ of $l$ the left side converges locally uniformly to $e^v A(1)-(-1)^\nu A(-1)$. The latter has a simple zero at $v_0=\log(A(-1)/A(1))+i\pi\nu$. By Rouché's theorem on a sufficiently small circle there are zeros $v_l\to v_0$. The corresponding $z$ lies outside the unit circle and $z\ne-1/z$, so reversing the recurrence gives a genuine eigenvalue with $k\Re w\to a$. This exact limit concerns the path, with no claim that its prefactor is best among all graphs.

## 8. Exact order and nondegeneracy

The graph of order $b$ with missing row sum $d$ has eigenvalues $d$, the roots of $H_k$ and possibly zero. For any number of new vertices append zero columns and identical rows pointing to $d$ old vertices. This adds only zero eigenvalues, so every $n\ge b$ occurs with uniform activity. For the additional derangement, use two copies exchanged by an involution. Attach $n-2b\ge2$ vertices with rows selecting both members of $d/2$ old pairs. A cycle on the new vertices extends the swap to a derangement. The extra eigenvalue $d$ is harmless.

All legal $t=1+\delta/\varepsilon<1/\rho_k$ work. At equality an eigenvalue reaches the imaginary axis, so strict stability is lost. For any fixed $1<q<1/\rho_k-1$, set $\delta=q\varepsilon/(1-\varepsilon)$ with $\varepsilon>0$ small. This gives $t=1+q/(1-\varepsilon)<1/\rho_k$ for all sufficiently small positive $\varepsilon$. Apply [Liu, Lemma 2.1](https://arxiv.org/pdf/2612.00072#page=3). The required determinants are rational functions of $\varepsilon$. At the algebraic test point $\varepsilon=1+q$, a principal coefficient matrix of order $l$ becomes $(1+q)I-qJ$. Its determinant is $(1+q)^{l-1}(1-(l-1)q)$, and replacing any one column by ones gives determinant $(1+q)^{l-1}$. Both are nonzero for $q>1$. Thus we may omit finitely many exceptional values and obtain globally nondegenerate parameters at that exact ratio. For rational $q$ choose $\varepsilon$ rational.

Take $k=\lfloor\sqrt{n/12}\rfloor$ for the uniform case and $k=\lfloor\sqrt{n/24}\rfloor$ with the derangement. These choices guarantee $n\ge b$ and $n\ge2b+2$, respectively, for all large $n$. With $q_{\rm u},q_{\rm a}$ denoting the two restricted suprema, we have proved
$$
 \liminf_n\frac{q^*(n)}{\sqrt n}\ge
 \liminf_n\frac{q_{\rm u}(n)}{\sqrt n}\ge\frac{1}{\sqrt{12}\,a},\qquad
 \liminf_n\frac{q_{\rm a}(n)}{\sqrt n}\ge\frac{1}{\sqrt{24}\,a}.
$$
The constants are about 0.199389 and 0.140989. The spectral upper bound $q_{\rm u}(n)\le n/\sqrt{n-1}-1$ gives the matching order for both restricted classes only.
