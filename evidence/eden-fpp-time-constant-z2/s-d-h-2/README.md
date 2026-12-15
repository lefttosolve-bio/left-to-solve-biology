# Axial exponential first-passage percolation on the square lattice

The submitted enclosure is

$$
\frac{3}{10}\leq\mu(e_1)\leq\frac{10^{13}}{24390644227871}<0.40999327064.
$$

Only the **upper endpoint** is new here. The lower endpoint is the published bound of [Alm and Parviainen](https://doi.org/10.1017/S0963548302005266) used in the problem. Each undirected nearest-neighbor edge of the full square lattice has an independent mean-one exponential time. Each traversal pays that same time. The endpoint is the point $(n,0)$, and $\mu(e_1)$ is the almost-sure limit of the passage time from zero divided by $n$.

Run `python -I run.py` with Python 3.12. The script contains both verifier and witness. It needs only the standard library. The [paper](https://github.com/s-d-h/axial-fpp-lean/releases/download/v1.0.0/manuscript.pdf) gives the full argument, with a [standalone Lean specification](https://github.com/s-d-h/axial-fpp-lean/blob/2065dd1ca49f2fa3eebac540b3760baae49c2935/spec/PaperStatement.lean), [proof](https://github.com/s-d-h/axial-fpp-lean/blob/2065dd1ca49f2fa3eebac540b3760baae49c2935/spec/PaperProof.lean) and [replay instructions](https://github.com/s-d-h/axial-fpp-lean/tree/v1.0.0). The computation here tests the finite inequalities directly. It downloads nothing and runs no Lean code.

## Why a drift lower bound gives a time upper bound

Keep finitely many consecutive rows including row zero, with no fixed upper limit on the number of rows $w$. In each row retain the rightmost column $h$ and an arbitrary subset of $h-1,h-2,h-3$. A mask bit is 1 for a missing column. Start with just the origin. Each retained site gives four arrows, one to each neighbor. An arrival inserts its destination, creating a singleton row if necessary. Discard columns more than three behind the new row leader. Write $\mathcal L f$ for the sum of successor values minus the old value over these arrows, and $X$ for the largest column.

Here is the comparison in Section 2 of the paper. Let $H(A)$ be the expected minimum time from the recorded set $A$ to a fixed target, capped at $M$. Closing a bond from $A$ to a neighbor $x$ means setting its weight to $M$. Let $B_0,C_0$ be the capped times with this bond closed, first from $A$ and then from $A\cup\{x\}$. The original times are $\min(B_0,C_0+\tau)$ and $C_0$, by considering the walk after its last crossing. Conditional on all other weights, the expected drop is

$$
\mathbb E\min(\tau,B_0-C_0)=1-\exp(-(B_0-C_0))=\Pr(\tau<B_0-C_0).
$$

This is the probability that closing the bond strictly increases the first time. At most one incident bond can have that property. After trimming a walk at its last visit to $A$, it uses at most one incident bond. Taking infima proves the claim even without attainment. Reverse arrows on the same bond have zero drop since both ends are recorded. Discarding sites only increases the remaining time. Thus $\mathcal L H\ge-1$.

Suppose $\mathcal L F\ge v>0$ and for every $b>0$ there is a constant $C_b$ with $F\le X+C_b+bw/2$. Set $q=v-9b>0$. Since $\mathcal L w\le8$, the drift of $F-bw+qH$ is at least $b$. Restrict to $0\le X\le n$, $w\le N$ with $bN/2\ge qn$. If $H\le z+n-X$ there, then any point above the barrier $n+C_b+qz$ has $X<n,w<N$, so all successors stay inside. A point within less than $b/(16N)$ of a larger supremum would contradict the drift, as there are at most $16N$ arrows. At the seed this bounds $H$ by $z+(n+C_b+b-F_{\rm seed})/q$.

To fix the terminal height, average the comparison over the two vertical reflections in each block. From starting height $d$ the two heights at the front are $d\pm j$, with $|j|\le N$. A horizontal walk to column $n$ costs at most $n-X$ in expectation. The average of $(d\pm j)^2$ is at most $d^2+N^2$. Thus the correction $(d^2+kN^2+r^2)/(2r)$ dominates the terminal vertical distance when $k=0$ and works inductively for $k$ blocks. With $k=r=N^2$ and $d=0$ the correction is one per block. Remove the cap by monotone convergence, use the subadditive mean infimum, let $n$ grow and then $b$ decrease to zero. This gives $\mu(e_1)\le1/v$. The almost-sure limit and mean formula are also proved in the supplement.

## The potential

Use the notation of Sections 4–6. A message has three real channels on integer levels. Let $e=(1,0,0)$ at every level, $\Pi$ scalar projection, and $s_x$ the step from zero to $e$ at $x$. Add to $s_x$ an auxiliary pair $\eta_i-\beta$ at level $x$ to form atom $g_{x,i}$. The three $\eta_i$ are $(1,1),(-1,1),(0,-2)$ and $\beta$ is the final two bias entries divided by $D=10^{12}$. Allowed exterior messages are the blank $e$ and finite convex mixtures of atoms.

The convolution $P$ is `steps` divided by $D$, using lags $-7$ to $7$. The symmetric row operator $K_r$ acts by `sites` divided by $B=10^{13}$ on `coords` translated with the row, copies the scalar above relative level 6 and vanishes elsewhere. Write $G_r=K_rP$. For a nonempty profile the message is $f=G_1\cdots G_w e$, and $F=\langle Pe,s_0-f\rangle$. Every product used in this pairing is finitely supported.

- `cone` verifies preservation of mixtures. For scalar jump $\delta$ and auxiliary pair $(a,b)$ the three masses are $\delta/3+\eta_{i,1}(a+\beta_1\delta)/2+\eta_{i,2}(b+\beta_2\delta)/6$. They sum to the jump and recover the auxiliary pair. Exact tails make their total one. The code tests the neutral scalar, all 45 scalar jump comparisons and 19,800 recovered masses. The row block and first copied level need thresholds from $-10$ through $14$ inclusive. Earlier thresholds agree with the blank there, and later ones give zero, by the convolution radius and zero auxiliary columns at the extreme lags.
- Above $X+6$ auxiliary outputs vanish. From $X+14$ up, each further scalar update is the centered scalar convolution. The positive-part second moment about $X+14$ therefore increases by at most $7^2$ per row. Each label contributes a bounded offset to its threshold in $F$. Applying $u\le\lambda(u_+)^2+1/(4\lambda)$ with $\lambda=b/98$ gives the required width estimate.

## Computing a contact

For a neighboring pair $l,r$, let $A=K_lPK_r$. A horizontal or vertical arrival into this pair gives a new operator $A'$. Define $H$ as the sum of $A-A'$ for the horizontal arrows in the two rows, and $V$ as the sum for vertical arrows between the rows. Let $S_k f(t)=f(t-k)$, $U_k=S_{-k}-S_k$, and $c_k$ be `shifts[k-1]` divided by $B$. The skew matrices $Y,Z$ use the upper triangles `flux` and `rawFlux` divided by $B$ with the lower triangles filled by negative reflection. The index lists in `run.py` specify the ordering completely.

For the two exterior messages $a,b$, the contact is $\langle a,Mb\rangle$, where

$$
\begin{aligned}
L &= 2H+4V+4(Y_lPK_r+K_lPY_r^\top)-\sum_{k=1}^8 c_k[U_k,A],\\
M &= PLP+4(Z_lK_rP+PK_l Z_r^\top).
\end{aligned}
$$

Here $[U,A]=UA-AU$. This is the joint-matrix expansion of (19)–(21) in the paper. Prefixes transpose to give the left exterior in reversed order. At each outer end use a virtual singleton 40 columns behind the end row and a blank outside it. The virtual row acts as $\Pi$ wherever the real row needs it. The identity $F(\Pi P f)=F(f)$ for the message functional follows from symmetry and the centered scalar law. Hence an arrival into the virtual row accounts for the birth of a singleton, and its other terms vanish. This also covers width one.

Summed over all contacts, horizontal arrows occur twice with weight two and vertical arrows once with weight four. The skew contributions on opposite faces of each row cancel. Since $P$ commutes with $U_k$, the commutators telescope across cuts. The initial cut contributes $\langle Pe,U_k f\rangle=2k$ and the final cut contributes zero. With two faces the total contact sum is $4(\mathcal L F-v)$ for $v=\sum k c_k$. Nonnegativity of every contact proves the drift estimate.

### Finite ranges and integer scales

1. Swap the two rows and exteriors together if necessary, and translate the leaders to $-d,0$. For $d\ge19$, the lower row acts as $\Pi$ wherever it meets the higher row across $P$. The low skew support ends at $-d+8$, which even after convolution lies below $-3$. High skew outputs see the low operator only above its block. Each effective arrival into the low row from the high one makes a singleton. Combining both commutators into $[U_k,A]$ before replacing the low operator removes the apparent long-range terms. Section 7 proves the reduction with absolute exterior positions held fixed. `verify` also tests agreement with a missing low row at both gaps 19 and 20.
2. `joint` forms $B^2 D$ times each row product. Its internal level on the right ranges from $-5$ to $22$. Below this range the right matrix is zero, even for the skew terms. Above it all compared products copy the same scalar tails, since shifts are at most eight and lags at most seven. These tails cancel before the exterior convolutions. In `core` the two translated differences use $A_{\rm new}=S_k A S_{-k}$, so shifting the first and second indices down by $k$ in $A_{\rm new}-A$ and adding gives $-[U_k,A]$.
3. `core` returns $B^3D L$. The two exterior convolutions give the factor $B^3D^3$. `correction` uses $4BD^2$ on products already at $B^2D$ to put the raw skew terms at this same scale. `table` verifies support inside $[-18-d,28]\times[-18,28]$. Only scalar channels need suffix sums. Each auxiliary term is evaluated at its threshold. `project` contracts one variable with the three marks, contributing a factor $D$ on each side. The final integers are the contacts multiplied by $B^3D^5=10^{99}$.
4. Thresholds below the input ranges give the blank case and those above give zero. Bilinearity covers mixtures. The verifier tests all $21$ gaps, both masks independently, and all labels and thresholds. It requires all **32,405,184** integers to be nonnegative and counts **5,068,800** zeros. The SHA-256 comparison with the Lean decoder is an additional check after testing signs.

## Error analysis and provenance

The data are exact integers. The input hash binds them to [cedar.json](https://github.com/s-d-h/axial-fpp-lean/blob/v1.0.0/cedar.json). The program uses unbounded Python integers and `Fraction`. There is no error tolerance or numerical truncation. The finite reductions above justify all cutoffs. The weighted sum of shift numerators is 24,390,644,227,871. Taking the reciprocal of the computed speed gives the upper endpoint. The lower endpoint is inherited, and the exact time constant remains unknown.

This follows [#584](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/584), which used 13 rows, and adapts the reflected-block argument of Anton Standrik in [#559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559). The present records permit arbitrarily many rows. The script is a standalone version of the joint-array verifier from the linked proof package. OpenAI Codex (GPT-6) was used for the argument, numerical search, code, formalization and writing. The earlier candidate's verification pertains only to its own certificate.
