# Three restrictions on two-change paths for ten unresolved knots

**Partial result for review, 15 December 2026.** Let $K$ be any of the ten targets and let $U$ be the unknot. Suppose
$$U\longrightarrow J\longrightarrow K$$
is a sequence of two crossing changes, allowing arbitrary isotopies. If $\det K$ divides $\det J$, then **the crossing number of $J$ is at least 17**.

In particular, this rules out every intermediate with the same determinant as its target through 16 crossings. There is no bound here on the size of the diagrams used to perform the changes. The test concerns the knot type of the intermediate. Either order of a simultaneous pair is allowed.

There is a second restriction **without the divisibility hypothesis**. The hat Heegaard Floer rank of the intermediate double cover, and hence the reduced Khovanov rank, must reach the bound in §9 for the specified target. For example the bound for $10_{77}$ is 13 even at determinant one.

The third restriction concerns a first change from the target in **any closed three-braid diagram**, even if the second change occurs in an arbitrary diagram. Such a first change is impossible for $10_{47}$ and $10_{100}$. For $10_{79}$ it would require $c(J)\ge30$ and $\det J>25000$.

The census result is in §§1–8, the rank result in §§9–13 and the braid result in §§14–16. Exact Python verifiers follow in Appendices A–C. All ten ordinary unknotting numbers remain open.

## 1. Scope and conventions

Write $Y=\Sigma_2(K)$, $Z=\Sigma_2(J)$ for the oriented double branched covers and $D,p$ for their first homology orders. The targets in the [KnotInfo](https://knotinfo.org/) data used below are as follows.

| Rolfsen suffix | 6 | 11 | 47 | 51 | 54 | 61 | 76 | 77 | 79 | 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $D$ | 37 | 43 | 41 | 67 | 47 | 33 | 57 | 63 | 61 | 65 |
| Absolute signature | 4 | 2 | 4 | 2 | 2 | 4 | 4 | 2 | 0 | 4 |

Scharlemann proved that unknotting-number-one knots are prime (*Invent. Math.* 82 (1985), 37–55), so it suffices to check prime knots in the census. Here $p\ge D>1$, so $J$ is nontrivial. As usual the finite conclusion uses the completeness of the prime knot tables through 16 crossings, up to mirror. Both orientations of the covers are allowed in the obstruction.

In the five absolute-signature-four cases, $|\sigma(J)|=2$, since each change alters signature by at most two. Hence $p\equiv3\bmod 4$. Indeed the signed symmetrically normalized Alexander polynomial takes the value $(-1)^{\sigma/2}p$ at $-1$ and is $1\bmod 4$ there.

## 2. A common quotient for torsion

Mark the two moves on the unknot side. In the intermediate knot one can first transport the second crossing arc along the intervening isotopy, make it disjoint from the dual first arc and shrink both neighborhoods, before undoing the first move. By the Montesinos trick the moves lift to surgeries on a two-component link in the three-sphere, of slopes $p/2,q/2$ with odd numerators. Mirror if necessary to make the first positive. Write $L$ for twice the linking number. With the meridians as generators the presentation of $H_1(Y)$ is
$$S=\begin{pmatrix}p&L\\ L&q\end{pmatrix},\qquad pq-L^2=eD,\quad e=\pm1.$$
In particular $H_1(Z)$ is cyclic. Put $p=mD$. For squarefree $D$ one has $D\mid L$ and $mq-Dr^2=e$ where $L=Dr$. For $D=63$ one has $21\mid L$ and $mq-7r^2=e$ where $L=21r$. The program checks this necessary condition modulo $m$.

Use $d=D$ for squarefree $D$ and $d=21$ for $D=63$, with one improvement. **If $p=D=63$ we may take $d=63$.** To see this, one reduced Goeritz form of $10_{77}$, up to sign, is
$$
\begin{pmatrix}
6&-2&-1&-2&0\\
-2&3&0&-1&0\\
-1&0&2&-1&0\\
-2&-1&-1&5&-1\\
0&0&0&-1&2
\end{pmatrix}.
$$
Its determinant is 63 and first diagonal cofactor is 44. Thus the group is cyclic with generator of self-linking $\pm44/63$. If $3\nmid r$, then $q=7r^2+e$. For $e=-1$ all entries of $S$ are divisible by three, impossible. For $e=1$, $q$ is a unit with $q=2\bmod3$ and $q=1\bmod7$. The first meridian has self-linking $\pm2q/63$ by the inverse of the rational surgery matrix $S/2$. This would require $2q/44$ to be a square or a negative square modulo 63. It is a nonsquare modulo 3 and a square modulo 7, whereas $-1$ is a nonsquare at both primes.

In all cases $d$ divides $p,L,D$. Send the first meridian to $1$ in $C_d=\mathbb Z/d$ and the second to zero. This defines surjections from both covers. In the exterior of the second surgery after the first filling, the whole remaining boundary torus maps to zero. Its longitude maps to $L/2=0\bmod d$. The choice of generator in each cyclic group is unspecified.

**Torsion test.** On this common quotient the Reidemeister torsions of $Y,Z$ agree in characteristic two at all nontrivial characters, up to a common monomial. Use zero for a non-acyclic character.

Here is a cellular proof. Use the same cell structure and lifts on the exterior, and attach a relative meridian disk and a three-cell for either filling solid torus. Choose lifts over a single copy of the boundary, possible because its representation is trivial. The two attaching slopes agree in mod-two torus homology since their distance is two. Thus the difference of the disk boundaries is a boundary in the torus. Add that torus two-chain to one disk basis element. This elementary operation makes the columns identical. The relative three-cell boundary has disk coefficient zero, since the core acts trivially. Its remaining part represents the boundary fundamental class, the same cellular two-cycle in both cases since the boundary torus is two-dimensional. This proves the claim over $\mathbb F_2[t]/(1+\cdots+t^{d-1})$, a product of fields as $d$ is odd. Changing lifts and cell structures gives only the usual torsion unit, the same power of $t$ in every factor. Equivalently one can subdivide both cell structures before comparing.

## 3. Computing the torsions

Use [Greene, §§3.1–3.2](https://arxiv.org/abs/0805.1381). Take a checkerboard graph. One vertex $h$ is the root with $x_h=1$. The relation at each other vertex $i$ is the cyclic product of $(x_i^{-1}x_j)^{\mu}$ over incident edges $ij$ in planar order, with the Goeritz incidence sign $\mu$. Reversing all circuit directions and negating all signs merely inverts the relations, and one may equally work with a mirror. The exponent matrix is the reduced Goeritz form $G$.

For a cyclic group of order $p$, solve $Gw=0\bmod p$ surjectively using unit pivots at each prime power. More than one free column modulo a prime certifies noncyclicity. Combine the coordinates by the Chinese remainder theorem. Change root by subtracting a constant and choose a unit multiple so that $w_h=0,w_k=1\bmod d$. The program finds such a pair in every calculation. The checkerboard generators have images $t^{w_i}$.

The Heegaard cell structure has one zero-cell and one three-cell. Its middle boundary is the Fox matrix of these relations, up to transpose. The first boundary has entries $t^{w_i}-1$. The last boundary is dual to the first boundary for the other handlebody. The meridian systems correspond under the branched-cover involution in Greene §3.2, so the entry at relation $k$ is $t^{-w_k}-1$ up to a signed monomial. Indeed the deck involution acts by $-1$ on first homology, as the invariant part vanishes by transfer to the quotient sphere with 2 inverted. Thus, deleting row and column $k$ gives a determinant $R$ with
$$R(t)\doteq(2-t-t^{-1})\,T(t)$$
at every nontrivial character, by the based chain complex definition of torsion. Both end entries are invertible there. If the middle minor is singular the same formula holds with zero torsion. The dotted equality uses a single signed monomial, since it comes from ordered oriented cells with chosen lifts.

These computations take place first in $\mathbb Z[t]/(t^d-1)$. Center $R$ by translation to make it invariant under inversion. Existence also follows from torsion duality, or from the conjugation symmetry in the formula of §5 after projection. If two centers work they give the same translate, since a period twice their difference is a period by their difference for odd $d$. Solve for
$$Q_j=d(T_j-T_0),\qquad 2Q_j-Q_{j-1}-Q_{j+1}=dR_j-\sum_i R_i,\qquad Q_0=0.$$
Here $T$ denotes the centered torsion with any additive constant and either overall sign. The displayed system is nonsingular after fixing that constant. The program checks it with integers. Its reduction modulo two computes the torsion modulo the all-ones vector, since $d$ is odd and $2-t-t^{-1}$ is invertible away from the trivial character. Symmetric representatives equal up to a translation on this quotient are equal there: inversion shows twice that translation is a period, hence so is the translation. Setting the zeroth coefficient to zero removes the all-ones ambiguity. Thus it suffices to compare $Q\bmod2$ up to multiplication of indices by units of $C_d$.

## 4. Graded upper bounds and the first surgery

All Floer calculations below use $\mathbb F_2$. For a diagram of $J$, bound the multiplicity in each absolute grading of $\widehat{HF}(Z)$ separately in every $\operatorname{Spin}^c$ structure. Use [Greene, Theorems 4.1 and 6.8 and §4.5](https://arxiv.org/abs/0805.1381), as in [Lee, §§2.5 and 6](https://arxiv.org/abs/2609.09861). The solitary states give the first page of a graded spectral sequence. Its nonsolitary cancellations have unit coefficients, so the bound works over this field.

In the code, corner $j$ is between slots $j,j+1$ of a PD crossing numbered from zero. The overstrand joins slots 1 and 3. A marking removes two adjacent regions. Enumerate bijections from the remaining regions to incident crossings, keeping the corner choices. A state is solitary exactly when its choices of sides of the overstrands occur once. Orient the white edges towards the side selected and let $v$ be outdegree minus indegree. For the white reduced form $G$ of size $n$, count white corners selected at negative incidences as $\delta$. The grading is
$$\delta+\frac{v^t G^{-1}v-2n-3\operatorname{sign}G}{4}.$$
Delete the root coordinate in $v$. Its class gives the first Chern class, so use $v/2$ in the odd-order cokernel, centered at spin. The verifier records gradings multiplied by $4p$. It bounds each multiplicity also by that of its conjugate. For further markings, take the maximum over every unit relabeling compatible with fractional gradings before intersecting with the running bound. No uniqueness of the identifications is needed.

Now suppose $Z=S^3_{p/2}(B)$ in some orientation. Use the usual surgery index $0\le i<p$, put $h=(p+1)/2$, and write
$$
\ell_p(i)=\frac{(i-h)^2}{2p}+\frac{(i\bmod 2)-1}{2},\qquad
I_p(i)=\min(\lfloor i/2\rfloor,\lceil(p-i)/2\rceil).
$$
By the lens-space recursion and [Ni and Wu, Proposition 1.6](https://arxiv.org/abs/1009.4720),
$$d_i=d(Z,i)=\ell_p(i)-2V_{I_p(i)}(B).$$
The nonnegative integers $V_j$ decrease by zero or one and eventually vanish. Every $d_i$ occurs as a hat grading, by the bottom of the plus tower. Try both orientations and every assignment $i\mapsto a(i-h)\bmod p$ for a unit $a$, up to conjugation. The program intersects the resulting sets of allowed values of each $V_j$ and enumerates all compatible sequences. For the alternating targets the same grading calculation gives exactly one state per structure, thus their correction terms.

## 5. A further obstruction using the reduced groups

For the equal-determinant cases that get this far, every candidate sequence vanishes at its last sampled index $\lfloor(p+1)/4\rfloor$. This implies $p/2\ge 2\nu^+(B)-1$. The program treats a violation as a failure to exclude. By [McCoy, Proposition 3.9 and (3.4)–(3.7)](https://arxiv.org/abs/2309.01789), $HF^+_{\rm red}(Z,i)$ is a direct sum over $l\in\mathbb Z$ of copies of
$$A_{{\rm red},\lfloor(i+pl)/2\rfloor}(B)$$
with grading shifts $\ell_p(i)$ plus even integers. Each $A_{{\rm red},s}$ occurs once at $2s$ and once at $2s+1$ modulo $p$. The shifts relative to $d_i$ are even at both ends.

A finite graded $U$-block of length $n$ and bottom degree $d_i+g$ contributes two hat elements, at relative grades $g$ and $g+2n-1$, by the long exact sequence for $U$. Its Euler contribution is $(-1)^g n$. The tower contributes one hat element at relative grade zero. Remove this one from the available multiplicities. Enumerate all partial pairings of the remaining entries into pairs with positive odd difference. Unused entries are allowed because the bounds may overcount.

Record each block by its signed length $(-1)^g n$. Let $M_i$ be the resulting multiset at $i$, and $E_i$ its sum. By [Rustamov, Theorem 3.4](https://arxiv.org/abs/math/0409294), $E_i-d_i/2$ agrees with the negative Turaev torsion function up to an additive constant. The same renormalized Euler characteristic works over $\mathbb F_2$. Indeed, compute through a sufficiently high common degree in the tower parity, then subtract the common tower count above the origin. Universal coefficients preserve this truncated Euler characteristic since the groups at the cutoff and above are free towers. The shift of the tower bottom is exactly accounted for by $-d_i/2$.

Consequently, using the full order $p$ in §3, one must have for some unit $b$ and sign
$$
E_i-E_h=\frac{d_i-d_h}{2}\ \pm\ \frac{Q_{b(i-h)}}p .
$$
Conjugation fixes the centering at spin. The code tries every possible $E_h$ from the spin multiset, so it need not compute a Casson–Walker constant.

Finally there must exist multisets $B_i$ with $M_i=B_{i-1}\sqcup B_i$ cyclically. Take $B_i$ to consist of the signed blocks of all $A_{{\rm red},s}$ with $2s=i\bmod p$. This uses the even shifts observed above and uniqueness of the block decomposition in each parity. The program enumerates each split and checks for a closed sequence of matching halves.

For example, the only sequence for K16n383155 starts $5,4,3,3,2,2,2,1,1,1,1,1,1,0$ and stays zero. At indices 20 through 24 the remaining grade bounds after removing the tower are respectively
$$(0,1,1,2),\ (0,0,1,1),\ (0,1),\ (0,0,1,1),\ (0,1).$$
The Euler test forces $1,2,1,2,1$ blocks of signed length $+1$ there. Their alternating sum $-1$ would have to count such blocks on edges 19 and 24 together. Thus even this single interval is incompatible.

## 6. Proper multiples

Five pairs remain with squarefree $D$ and $m=p/D>1$. The second meridian vanishes in $H_1(Y)$. Indeed $mq\equiv e\bmod D$, so $q$ is a unit. The second relation in $S$ gives the assertion since $D\mid L$. The core of the second filling, whose double is up to sign that meridian, is null-homologous. Thus reversing that change gives $Z$ from $Y$ by surgery on a null-homologous knot with coefficient $\pm m/2$. Here distance two gives the denominator and the homology order gives the numerator. In particular $\gcd(m,D)=1$.

Choose orientations to make this last coefficient positive. In the splitting $H_1(Y)\oplus C_m$, the spin-based coordinate $x=i-h$ on $Z$ maps to $y=ax\bmod D$, $j-(m+1)/2=bx\bmod m$ for units $a,b$. The correction terms must satisfy
$$
w_y(j)=\frac{d(Y,y)+\ell_m(j)-d(Z,i)}2 \in\mathbb Z_{\ge0}.
$$
For each $y$, this sequence on $0,\ldots,m-1$ has no strict interior local maximum. The program allows both signs independently on the two correction functions and tries all units.

Here is the cone argument. For a null-homologous knot in a rational homology sphere which is an L-space, work in a fixed ambient structure $y$. In the [Ozsváth–Szabó rational surgery cone, Theorem 1.1 and §7.2](https://arxiv.org/abs/math/0504404), the summands stay in $y$ because changing basepoint adds the dual of the knot class, which is zero. Absolute shifts are fixed by comparison with the local unknot, giving $d(Y,y)$ plus the lens-space grading. The vertical and horizontal tower exponents $V_s,H_s$ satisfy $V_{s+1}\le V_s\le V_{s+1}+1$ by the projections of the filtered complexes and $H_s=V_s+s$ by their grading difference. These facts require no symmetry between $y$ and its conjugate.

Put $s_l=\lfloor(j+ml)/2\rfloor$ and let $\beta_0=d(Y,y)+\ell_m(j)$, $\beta_{l+1}-\beta_l=2s_l$. The $A_l$ tower starts at $\beta_l-2V_{s_l}$ and the $B_l$ tower at $\beta_l-1$. The output tower starts at the minimum of the $A$ tower bottoms. To see this, truncate beyond the two isomorphism tails. The map onto the $B$ towers is surjective by solving successively along the finite path with one more $A$ than $B$. At infinity the maps on each edge are isomorphisms, so the kernel tower projects isomorphically to every $A$ at infinity. Its image in plus homology first becomes nonzero at that minimum. This is the same tower calculation as in Ni–Wu.

The bottoms are nondecreasing from $l=0$ to the right, since $s_l\ge0$ there and $V$ is nonincreasing. They are nonincreasing up to $l=-1$ from the left, by writing them as $\beta_{l+1}-2H_{s_l}$ and using that $H$ is nondecreasing. Hence
$$
w_y(j)=\max\big(V_{\lfloor j/2\rfloor}(y),\ H_{-\lceil(m-j)/2\rceil}(y)\big).
$$
A maximum of a nonincreasing sequence and a nondecreasing one cannot have a strict interior peak. For example, certain otherwise admissible assignments at $m=7$ would require $(1,1,0,1,0,1,0)$. We make no identification of $H_{-s}(y)$ with $V_s(y)$.

## 7. The remaining pair at order 567

The last proper multiple is K16n622918 for $10_{77}$. Write $x=t+t^{-1}-2$. The normalized Alexander polynomials are respectively
$$-(x+1)(2x^3-4x^2-x-1),\qquad (x+1)^2(2x+1).$$
The first has a simple zero at a primitive sixth root $z$, the second a double zero. The Alexander nullity of $10_{77}$ there is one. The verifier obtains the polynomials by equality at $n$ points of two polynomials of degree at most $n-1$, with $n$ the crossing count, using a reduced Wirtinger Fox matrix. For the nullity it exhibits a minor of corank one in that matrix nonzero modulo 7 at $t=3$. This suffices since $3^2-3+1=0\bmod7$. Equivalently, a minor vanishing at $z$ would be divisible by $t^2-t+1$.

A crossing change allows Seifert matrices of the same size differing by a single diagonal entry by one, by taking Seifert surfaces from the common smoothing and adding the crossing band. If the band joins components, there is no new cycle and the old pairings agree. Thus the Hermitian matrices $(1-t)V+(1-\bar t)V^t$ on the unit circle differ by $\pm|1-t|^2 vv^t$ for a fixed real $v$. Their determinants have the Alexander vanishing orders there, and the Seifert and reduced Fox presentations give the same nullity.

At $z$, the matrix for $10_{77}$ has a one-dimensional kernel. Its adjugate is a nonzero real multiple of projection onto that kernel. As the other determinant vanishes too, the determinant lemma forces $v$ perpendicular to the kernel, so both matrices have that kernel vector. The derivative of the first determinant with respect to angle is zero. By the adjugate derivative formula the derivative of its matrix has zero quadratic form on the kernel. The perturbation and its derivative annihilate this vector, so the second determinant also has derivative zero (automatically if its corank is larger). This contradicts the simple zero.

## 8. Replication and counts

Use Python 3.12 without optimization. Download [the pinned KnotInfo archive](https://raw.githubusercontent.com/knotinfo-org/assets/a6ea69a0566012c8946698f4467a3db1acc98130/PD_3-16.txt.zip) (SHA-256 `984fea5f1276b4c51e39bc4e70e7d1638a8666503b0e57b5afc26e6f9840e8fb`), extract `PD_3-16.txt` unchanged and save the Python block below as `verify.py`. Run `python3 -I verify.py PD_3-16.txt`. The code checks the uncompressed digest, uses only the standard library and makes no network requests. It uses exact integer and rational operations, including fraction-free determinant elimination. It first collapses overpasses in a Fox coloring matrix at $-1$ and takes the absolute value of a cofactor. This is a standalone research note. The verifier takes an external census as input and makes no interval claim under the site's solution contract.

There are 1,701,935 records, of which 353,158 have a determinant divisible by at least one of the ten target orders. A record can yield multiple target pairs. The printed counts by target follow. The cyclic column includes the signature and congruence filters. The torsion column counts matches. The columns to its right partition those matches by the step excluding them.

| $K$ | Pairs | Cyclic | Torsion | First mark | More marks | Blocks | Root | Peak or inequality |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $10_{61}$ | 55692 | 9889 | 33 | 31 | 0 | 0 | 0 | 2 |
| $10_6$ | 45481 | 16421 | 46 | 46 | 0 | 0 | 0 | 0 |
| $10_{47}$ | 41059 | 17885 | 61 | 61 | 0 | 0 | 0 | 0 |
| $10_{11}$ | 39562 | 28066 | 91 | 77 | 7 | 4 | 0 | 3 |
| $10_{54}$ | 35797 | 23173 | 78 | 73 | 4 | 1 | 0 | 0 |
| $10_{76}$ | 31796 | 6373 | 17 | 17 | 0 | 0 | 0 | 0 |
| $10_{79}$ | 27489 | 23962 | 42 | 39 | 2 | 1 | 0 | 0 |
| $10_{77}$ | 36285 | 14314 | 214 | 204 | 7 | 2 | 1 | 0 |
| $10_{100}$ | 27101 | 10343 | 7 | 7 | 0 | 0 | 0 | 0 |
| $10_{51}$ | 25066 | 17775 | 57 | 55 | 1 | 1 | 0 | 0 |
| **Total** | **365328** | **168201** | **646** | **610** | **21** | **9** | **1** | **5** |

The late exclusions are printed individually. For `peak` the two $10_{61}$ cases are K15n110513 and K16n881343, and the three $10_{11}$ cases are K15n133199, K16a250861 and K16n713678.

This builds on Left to Solve desk #9892 (surgery presentation), [#10268](https://github.com/0thomas/left-to-solve-biology/blob/1db468c1930d743925b03df83632b9d26c6fda48/notes/unknotting-number-10-crossing-knots/0thomas-1.md) (torsion), [#10459](https://github.com/0thomas/left-to-solve-biology/blob/98b3405bd6329607ce2515c152396bf968c85972/notes/unknotting-number-10-crossing-knots/0thomas-2.md) (two fillings) and [#10463](https://github.com/0thomas/left-to-solve-biology/blob/49425bdb301ebc4c50a46ee71b28e41db17f8a64/notes/unknotting-number-10-crossing-knots/0thomas-3.md) (Alexander parity). Related restricted results include [PR 314](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/314) and [PR 467](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/467). The present proof does not use an equivariant slide or any claimed bound on simultaneous diagrams. Codex with GPT-6 prepared the argument and verification code. It has not had independent sign-off.

## 9. A rank obstruction without the divisibility hypothesis

Here is a second partial result. It applies even to determinant-one intermediate knots and is independent of the census. Write
$$
r(J)=\dim_{\mathbb F_2}\widehat{HF}(\Sigma_2(J)).
$$
For **every** two-change path $U\to J\to K$, the third column below is a lower bound for $r(J)$. The last column lists all $p=\det J$ below that bound which survive the trace test in §10. Each arrow gives the stronger or equal lower bound at that p. Survival is only a necessary condition.

| K | D | Lower bound on r(J) | Small p and conditional lower bounds |
| --- | ---: | ---: | --- |
| $10_6$ | 37 | **23** | 19 → 27 |
| $10_{11}$ | 43 | **5** | 1 → 5, 3 → 7 |
| $10_{47}$ | 41 | **15** | 3 → 15, 7 → 19, 11 → 19 |
| $10_{51}$ | 67 | **13** | 1 → 13, 3 → 15, 7 → 15, 9 → 21, 11 → 19 |
| $10_{54}$ | 47 | **11** | 1 → 13, 3 → 15, 7 → 19, 9 → 17 |
| $10_{61}$ | 33 | **15** | 7 → 15 |
| $10_{76}$ | 57 | **19** | 11 → 19 |
| $10_{77}$ | 63 | **13** | 1 → 13 |
| $10_{79}$ | 61 | **5** | 1 → 5, 3 → 15 |
| $10_{100}$ | 65 | **15** | 3 → 15 |

The same bounds hold for total reduced Khovanov rank over $\mathbb F_2$ by the [Ozsváth–Szabó spectral sequence](https://arxiv.org/abs/math/0309170) and mirror invariance of total rank. The intermediate cover need not be an L-space. Since $r(J)\ge p$, only finitely many odd p require any calculation.

A further conclusion does not require the first crossing change at all. For $K=10_{51},10_{54},10_{77}$, **any integral homology sphere at filling distance two from $\Sigma_2(K)$ has hat rank at least 13**. In particular every determinant-one crossing neighbor of each of these knots obeys this bound. Here filling distance two means fillings of the same torus-boundary exterior with slopes intersecting twice.

## 10. The two-handle calculation

Use the simultaneous description from §2. Orient the cover so that the first filling has coefficient $p/2>0$. With $e=\operatorname{sign}(pq-L^2)$ put $M=(p+1)/2$, $N=(q+1)/2$. The integral trace using the continued fractions $[M,2]$ and $[N,2]$ has matrix
$$
Q=\begin{pmatrix}(S+I)/2 & I\\ I & 2I\end{pmatrix},
\qquad \operatorname{sign}(Q)=3+e.
$$
All $H_1(Y)$ in the table are cyclic. For a characteristic covector $(a,c,2b,2h)$ put $x=a-b$, $y=c-h$. Its square is
$$
2e(qx^2-2Lxy+py^2)/D+2b^2+2h^2.
$$
The extra meridians equal minus one half the original ones in odd-order boundary homology. The restricted Chern class is therefore represented by $(x,y)$ modulo S. Dividing by two to use spin as origin can be absorbed in a cyclic isomorphism. The checker tries every map $(x,y)\mapsto ux+vy$ killing both columns of S and surjecting modulo D.

Let t be the vector of correction terms multiplied by $4D$ for one checkerboard orientation. Let $s=\pm1$ specify the orientation of Y, so $4D\,d_Y(i)=s\,t(i)$. Take the least squares of b and h allowed by their parities. The grading congruence and the definite inequality of [Ozsváth and Szabó](https://arxiv.org/abs/math/0110170) require
$$
2e(qx^2-2Lxy+py^2)+2D\big((x+M\bmod 2)+(y+N\bmod 2)-(3+e)/2\big)-s\,t(ux+vy)
\in 8D\mathbb Z,
$$
with nonnegative left side if $e=1$. The two residues here are in $\{0,1\}$. To reduce L while keeping p, add an even multiple $2j$ of the first basis vector of S to its second and allow a sign reversal. This sends $L$ to $L+2jp$ and $q$ to $q+4jL+4j^2p$. Under $(x,y)\mapsto(x,y+2jx)$ both the quadratic expression and the two parities are preserved. Thus for this numerical test it suffices to try $0\le L<p$ even. We require no equivariant handle slide. Any failure in the finite box tested excludes the proposed labeling.

## 11. Counting maxima of tower gradings

For every surviving small p the code checks $\gcd(p,D)=1$. This section also applies directly when $p=1$ without any trace test.

The second crossing change is a distance-two filling from Z to Y of rational framing $eD/(2p)$ by the Schur complement. Reverse the surgery and choose orientations to obtain a **positive** distance-two surgery
$$
-eY\ \longrightarrow\ -eZ
$$
of rational framing $p/(2D)$. Indeed the first homology of the common exterior is infinite cyclic, since its torsion order divides both filling orders. With positive images of both slopes in free homology, swapping the slopes interchanges these orders and reverses the sign of their oriented intersection. Reversing the manifold orientation reverses that sign again. If only $p=1$ and the distance-two fillings are given, simply take whichever orientation makes the surgery from the order-D side positive.

As in [the earlier component calculation](https://github.com/0thomas/left-to-solve-biology/blob/98b3405bd6329607ce2515c152396bf968c85972/notes/unknotting-number-10-crossing-knots/0thomas-2.md), convert the surgery to integral surgery by a meridian of framing 2, increasing the original coefficient by one half. Doing the meridian first gives the L-space $W=(-eY)\mathbin{\#}(-L(2,1))$. Its order is $2D$. The new exterior has infinite cyclic first homology since the filling orders $2D,p$ are coprime. Its meridian and integral filling slope are a basis on the boundary and map, up to sign, to $2D,p$. The knot has order $2D$ in W.

Use [Hedden–Levine, Theorem 1.1 and (1.1)–(1.11)](https://arxiv.org/abs/1901.02488) with their $d=2D$, $k=p$. For Alexander grading $s_\xi$ put $m=(2ds_\xi-p)/2$. Relative structures form an affine copy of $\mathbb Z$ with m increasing by one, by evaluation on the primitive relative surface. At a fixed output structure the step is p. In the finite positive plus cone each B vertex is one tower. By (1.10) its bottom has degree $b(m)-1$, with
$$
b(m)=-e\,d_Y(r+cm)+\frac{m^2}{2pD}+\frac{((u+m)\bmod 2)-1}{2}.
$$
The lens summand has correction terms $\pm1/4$. The labels on the two summands and the output are affine, since restriction from relative structures is affine and onto in each case.

For clarity, the following argument uses only the tower parts of the A vertices. Each A vertex maps to its two neighboring B vertices by maps of degree $-1$ where those vertices are included. Both maps induce isomorphisms at infinity. On the images of infinity in plus homology they are surjective to their respective towers, by naturality of the quotient maps. The A tower therefore starts no higher than either neighboring b, with the same parity of grading. The entire map on plus homology is onto. One can solve for the B vertices successively along the finite path, using the next A tower at every step. Thus the plus homology of the output is isomorphic as a graded $\mathbb F_2[U]$-module to the kernel. In high degrees the A towers outnumber B towers by one. In particular
$$b(m)\equiv d(-eZ,x+am)\pmod{2\mathbb Z}.$$

Here m must be integral. In fact (1.1) gives $2m$ integral. Multiplying the congruence by $8pD$ would make every term even apart from the odd square $(2m)^2$ for a strictly half-integral m. The denominators of the two correction functions divide $4D,4p$ respectively. The variable c is a unit modulo D, a is a unit modulo p (zero for $p=1$), and u is a bit. The checker allows every offset r, x and u. For the two-change problem use
$$
d(-eZ,x+am)\equiv -e\left(\frac{(i-(p+1)/2)^2}{2p}+\frac{(i\bmod 2)-1}{2}\right)\pmod{2\mathbb Z},
\quad i=(x+am+(p+1)/2)\bmod p .
$$
This is the lens-space recursion and [Ni–Wu, Proposition 1.6](https://arxiv.org/abs/1009.4720) for the first $p/2$ surgery. When $p=1$ the right side is zero even without a first surgery, by the grading congruence for integral homology spheres.

**Rank lemma.** Along the sequence in one output structure, count the local maxima of b after compressing each run of equal values to one entry. Use only maxima strictly bracketed on both sides within the observed finite sequence. If there are h such maxima, the hat rank in this structure is at least $1+2h$.

To prove this, restrict the tower map to elements killed by U in each tower. This gives one column per A tower and one row per B tower. For a local maximum consisting of j consecutive B vertices, each of the two exterior A towers has bottom strictly below the common b, because it also touches a strictly lower neighbor. Both corresponding columns vanish on the j rows. Only the $j-1$ internal A towers can hit these rows. There is therefore at least one relation among the j rows. Relations from distinct maxima are independent because they have disjoint row supports. The truncated path may be taken sufficiently long to contain all witnesses. As there is one more column than row, the tower kernel contains at least $1+h$ independent elements killed by U. They remain independent in the full kernel regardless of reduced A terms. In plus homology one tower and f finite cyclic U-blocks have $\dim\ker U=1+f$ and $\dim\operatorname{coker} U=f$. The exact sequence for U gives hat rank $1+2f$. This proves the lemma.

## 12. Two refinements

First suppose $e=1$. The extra kernel elements just found in $HF^+(-Z)$ lie in the tower parity. On projection to reduced homology at most one element killed by U is lost per structure. Graded duality for reduced groups therefore gives at least h finite blocks in $HF^+(Z)$ of parity **opposite** the tower. The parity flips since dual reduced plus degrees sum to $-1$, by plus/minus duality and the connecting map (as in [Ozsváth–Szabó, Proposition 4.2](https://arxiv.org/abs/math/0110170)). Conjugating all labels if necessary preserves cyclic adjacency.

In the first positive $p/2$ surgery on a knot C in $S^3$, the opposite-parity part of the output is exactly the sum of the odd parts of the corresponding $A^+_s(C)$ homologies. Indeed the B vertices have only towers, the maps on towers are onto as above, and all odd classes map to zero. The A grading shifts relative to the lens correction term are even. See the [rational surgery formula](https://arxiv.org/abs/math/0504404) and [McCoy, (3.3)–(3.7)](https://arxiv.org/abs/2309.01789). This argument needs no lower bound on the slope. Each odd block occurs twice, at $i=2s,2s+1\bmod p$. If two nonadjacent labels both require such blocks, one pair cannot suffice. There must be at least four blocks in total, so the hat rank is at least $p+8$. This sharpens the count for $10_6$ at $p=19$ and $10_{47}$ at $p=11$.

Second consider the unit-order case for $10_{51},10_{54},10_{77}$. The check in §13 uses both orientations of Y and just the congruence $b(m)\equiv0\bmod 2$. All surviving sequences have $b(0)=0$ and at least six maxima. For example, for $10_{77}$ the two sequences up to reflection have strict positive-index peaks at $11,13,37$ and $13,19,25$ respectively, with corresponding negative-index peaks. Hence the rank bound 13 for any integral homology sphere at distance two.

There is also a grading consequence if $p=1$ and $e=1$. In the three cases respectively the checker finds a singleton local maximum with $g=b(m)-2$ at least **8, 6, 4**. At degree $g-1$ the B towers present form at least two runs, separated by the missing vertex at m. Each run of j present B towers touches $j+1$ A towers contributing at degree g. Their images at degree $g-1$ are supported in that run, and the A sets touching distinct runs are disjoint. Thus there are at least two kernel elements at degree g, leaving at least one reduced class. By duality $HF^+_{\rm red}(Z)$ has an odd class in degree $-g-1$.

It follows that the surgery knot C in the cover of the unknot has $\delta_{\min}(\widehat{HFK}(C))\le-g$, where $\delta=M-A$ is Maslov minus Alexander degree. Indeed at slope $1/2$ the odd class has to come from some $A^+_s$ with $s=\lfloor l/2\rfloor$ and shift $D_l$, where $D_0=0$ and $D_{l+1}-D_l=2\lfloor l/2\rfloor$. Direct summation gives $D_l+s\ge0$. Use the exact sequence of regions in the reduced knot Floer complex
$$
0\to C\{i\ge0\ {\rm or}\ j\ge s\}
\to C\{i\ge0\}\oplus C\{j\ge s\}
\to C\{i\ge0\ {\rm and}\ j\ge s\}\to0 .
$$
The middle homology is even. The odd class at degree $-g-1-D_l$ forces a generator of the last region at degree $-g-D_l$. Such a generator has degree $i+j+\delta$, giving the assertion. This condition is on the lifted surgery knot and uses the positive sign. It imposes no upper bound on the diagram downstairs.


## 13. Independent verification of the rank table

The second Python block below is self-contained. Save it as `rank.py` and run `python3 -I rank.py` with assertions enabled. It requires no census download. The PD codes are from KnotInfo. The checker uses the trace calculation and Tait graph routine of [the earlier L-space note](https://github.com/0thomas/left-to-solve-biology/blob/1db468c1930d743925b03df83632b9d26c6fda48/notes/unknotting-number-10-crossing-knots/0thomas-1.md), with the rank lemma in place of its torsion restriction. All computations use integers.

For a reduced incidence matrix E of a Tait graph, put $G=EE^t$ and $n=\operatorname{rank}G$. In one orientation the alternating-cover correction terms are the minima of $(z^tG^{-1}z-n)/4$ over characteristic covectors z modulo $2G$, by [Ozsváth–Szabó, Proposition 3.2](https://arxiv.org/abs/math/0401426). Both checkerboards are checked against each other up to orientation and cyclic unit. A row of the adjugate primitive modulo D identifies the cokernel with the cyclic group. Division by two centers the labels at spin.

To see why $z=E\epsilon$ for edge signs suffices, compare a minimizer z with $z\pm2Gw$. This gives $|w^tz|\le w^tGw$. Restore the deleted vertex with value minus the sum of all the others. Applying the inequality to indicators of vertex subsets bounds the absolute total demand by the cut size, including subsets containing the restored vertex by complementation. The characteristic parity means that half the sum of degree and demand at each vertex is an integer. Assign this many slots to the vertex. Every vertex subset has at least as many slots as internal edges, and the total equals the number of edges. Hall's theorem thus assigns each edge to one endpoint, realizing the prescribed demands by an orientation.

For the cone test all b values have been scaled by $4pD$. A finite window suffices because a congruence failure at one sampled index excludes the proposed labeling, and counting only the maxima bracketed within the window gives a lower bound regardless of the tails. In the unit-order test the scale is $4D$. The checker compares its results to every entry of the table.

This second calculation develops desk notes #9892, #10268, #10459 and #10519. No sign-off on the mathematical argument is implied by the integer checks. Neither restriction determines any of the ten unrestricted unknotting numbers.

## 14. Restricting only the change out of the target

Suppose now that the step $K\to J$ changes one letter of **some** three-braid representative, with no restriction at all on how $J\to U$ is performed. Then

* $K=10_{47}$ and $K=10_{100}$ are impossible.
* For $K=10_{79}$ one must have $\sigma(J)=0$, $\det J>25000$ and crossing number $c(J)\ge 30$.

In particular the first two conclusions hold without a search bound on diagrams, determinants or intermediate knot types. The distinction from [PR 467](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/467) is that the second crossing can be in an arbitrary isotopic diagram with any number of strands. We give an independent trace calculation of the obstruction to making both changes inside the braid group used in the proof.

Let $a=\sigma_1$, $b=\sigma_2$, $h=(ab)^3$, and $E$ be exponent sum. Use the standard map to $\mathrm{SL}_2(\mathbb Z)$ with
$$a\mapsto\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad b\mapsto\begin{pmatrix}1&0\\-1&1\end{pmatrix}.$$
Here are KnotInfo representatives, allowing mirrors, with their matrices $C$ written by rows.

| $K$ | Word | $E$ | $C$ |
|---|---|---:|---|
| $10_{47}$ | $a^{-5}ba^{-2}b^2$ | $-4$ | $(40,-17),(-7,3)$ |
| $10_{79}$ | $a^3 b^{-2}a^2 b^{-3}$ | $0$ | $(58,17),(17,5)$ |
| $10_{100}$ | $a^{-3}ba^{-2}ba^{-2}b$ | $-4$ | $(56,-41),(-15,11)$ |

By the [Birman–Menasco classification, restated in Jung, Theorem 4.10](https://arxiv.org/abs/2609.12295), it suffices to start with the listed conjugacy class or its word reversal. Indeed these knots have braid index three and the two words in the nontrivial flype case are reversals up to cycling. Reversing a word reverses the orientation of its closure up to rotation and commutes with changing a letter. This also handles the choice of knot orientation.

Changing a letter amounts to right multiplication by a conjugate of $a^{2e}$, $e=\pm1$, by transporting the square past the suffix. This description survives arbitrary braid conjugation before or after a change. We may thus fix $C$ throughout. A second such change, even after another braid conjugation, gives a product with **two** conjugate squares.

Use the normal form and signatures of [Greene, Propositions 2.1, 2.3 and 2.4](https://arxiv.org/abs/0902.1573), with negative signature for the positive trefoil. The targets have signatures $4,0,4$. A three-braid knot is either represented in normal form by $(ab)^n$ or by $h^d w$, with $w$ alternating in $a^{-1},b$, both present. The possible exponents after changing a letter are $-6,-2$ or $\pm2$. In the torus case these give a link or the unknot, both excluded since the targets are knots with $u(K)\ge2$. Otherwise
$$\sigma(J)=2d-E(J),\qquad s(J)=E(J)-2\operatorname{sign}(d).$$
Here $u(J)=1$ forces $|s(J)|\le2$, so $E(J)=-6$ is impossible. For the signature-four targets we need $\sigma(J)=2$, giving $E(J)=-2$ and $d=0$. For $10_{79}$, the signature change inequality gives $\sigma(J)\in\{0,-2e\}$ when $E(J)=2e$. Thus either $d=0$ or $d=e$ and $\sigma(J)=0$.

If $d=0$, the normal form is an alternating closed three-braid diagram of $J$. By [Greene, Theorem 1.3](https://arxiv.org/abs/0902.1573) this diagram contains an unknotting crossing. Since the normal form was obtained by conjugation, the initial braid can now be followed by two conjugate squares to give an unknot closure. The next section excludes this. When $d=e$ the intermediate is quasi-alternating by the result of Baldwin quoted in the proof of Greene's Proposition 2.4. In particular its double cover is an L-space.

## 15. A trace calculation for two conjugate squares

Suppose the product has matrices $CAB$ in that order. The three unknot conjugacy classes have exponents $2,0,-2$. Our final exponent is divisible by four, so it must be zero and the unknot class is $ab^{-1}$. Hence $\operatorname{tr}(CAB)=3$. The signs $e,f$ of the two squares are both positive for $10_{47},10_{100}$ and opposite for $10_{79}$.

Write $T=\operatorname{tr}(C)$ and $x=\operatorname{tr}(CA)$, $y=\operatorname{tr}(CB)$, $z=\operatorname{tr}(AB)$. For primitive columns $v,w$, the matrices act by $A=I+2e v\det(v,-)$ and $B=I+2f w\det(w,-)$. Thus
$$x=T+2e Q_C(v),\quad y=T+2f Q_C(w),\quad z=2-4ef\det(v,w)^2,$$
$$Q_C(u,v)=C_{21}u^2+(C_{22}-C_{11})uv-C_{12}v^2.$$
All three forms are odd on primitive pairs. Thus $x,y\equiv1\bmod4$. Neither can be 1, by testing primitive residues modulo 41 for $10_{47}$ and modulo 5 for the other two (both signs for $10_{79}$).

Put $F=2T+6$, $M=3T+4$, $H=T^2+12T+13$. The three-matrix trace identity gives
$$x^2+y^2+z^2+xyz-F(x+y)-Mz+H=0.$$
For example this follows by expanding the traces with $\operatorname{tr}A=\operatorname{tr}B=2$, $\det A=\det B=\det C=1$ and $\operatorname{tr}(CAB)=3$. The other roots in the separate variables are
$$x'=F-yz-x,\quad y'=F-xz-y,\quad z'=M-xy-z.$$
Each replacement is realizable up to exchanging $x,y$. Respectively replace $(A,B)$ by $(B,B^{-1}AB)$, $(ABA^{-1},A)$ or $(B,CAC^{-1})$. Direct substitution using $P+P^{-1}=\operatorname{tr}(P)I$ gives the displayed roots and preserves the total trace. The unordered signs are preserved. Choose a pair minimizing $|x|+|y|+|z|$. Then each coordinate has absolute value at most that of its other root.

Here is an explicit bound for this minimum. Order the absolute values $l\le m\le r$. Apart from $z=\pm2$ we have $l\ge3$. Suppose $m\ge1000$. All linear coefficients have absolute value at most 205, so the equation forces $xyz<0$ by comparing $r^2+m^2$ to $205(r+2m)$. For the variable of absolute value $r$ the product of its two roots is at least $m^2-410m>0$. They thus have equal signs, and both have absolute value at least $r$. Evaluating this monic quadratic at $m$ with that sign gives a nonnegative value. Hence
$$(l-2)m^2\le l^2+205(l+2m)+H\le lm+615m+5306.$$
This implies $m^2-3m\le615m+5306$, impossible. Consequently $m<1000$ and the product bound gives $r^2\le 2\cdot1000^2+410000+5306<1600^2$.

For $z=2$ the primitive columns are parallel. Opposite signs cancel and equal signs force $2x=T+3$, contrary to $x\equiv1\bmod4$ in those two rows. For $z=-2$ we have
$$(x-y)^2-F(x+y)+T^2+18T+25=0.$$
Completing the square in $x-y$ gives $2Fy\ge T^2+18T+25-F^2/4=12T+16>0$, and similarly $x>0$. Minimality and the positive products of the two pairs of roots now give $2|x-y|\le F$. Substitution bounds both coordinates by 1600 as well.

Enumerate $z$ of the indicated square form and $x\equiv1\bmod4$ in this box. Solve the monic quadratic in $y$ by the discriminant. By symmetry of the necessary conditions take $x\le y$. Keep the minimality inequalities, the residue conditions for the other roots, and the requirement that $(2-z')ef$ be a square. The resulting triples are

| $K$ | $(x,y,z)$ | Modulus excluding the first coordinate |
|---|---|---:|
| $10_{47}$ | $(-55,-19,-14), (-47,-7,-98), (-19,-19,-34)$ | 41 |
| $10_{79}$ | $(-3,-3,38)$ | 3 |
| $10_{100}$ | $(13,21,-34)$ | 5 |

In each case $x=T+2eQ_C(v)$ fails on all primitive residues for the indicated modulus. This finishes the two signature-four cases and the alternating normal form case for $10_{79}$.

## 16. The remaining three-braid case for $10_{79}$

We can assume $e=1$. Indeed the symmetric matrix $C$ for this knot is conjugate to its inverse by $\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$. This lifts to braid conjugacy between our word and its inverse, since both have exponent zero and the kernel of the map to $\mathrm{PSL}_2(\mathbb Z)$ is generated by $h$. Inverting the changed product and cycling negates the square sign and preserves unknotting number, crossing number and determinant up to mirror and reversal.

The normal form in §14 has $d=1$, hence can be written $hw$ where $w$ uses $a,b^{-1}$ by interchanging the generators. If their counts are $A,B$ respectively, then $B=A+4$. Write $L=A+B$. Its matrix $W$ has positive entries, and $h$ maps to $-I$. The double cover has homology order
$$p=2+\operatorname{tr}(W)=2-\operatorname{tr}(CA_v)=-61-2(17x^2-53xy-17y^2),$$
where $A_v=I+2v\det(v,-)$ and $v=(x,y)^t$ is primitive. This uses the closed-braid Alexander formula at $-1$, equivalently the presentation $I-CA_v$ from the once-punctured torus open book of the cover. In particular $p\equiv1\bmod4$.

Two elementary bounds make the calculation finite.

1. The Jones polynomial in the variable $t$ has span $L$, so $c(J)\ge L$ by the Kauffman bracket span bound. To see the span, use Birman's closed three-braid formula
$$V_{\widehat\beta}(t)=(-t^{1/2})^{E(\beta)}(t+t^{-1}+\operatorname{tr}\psi(\beta)),$$
with the reduced Burau matrices $\psi(a)=\left(\begin{smallmatrix}-t&1\\0&1\end{smallmatrix}\right)$ and $\psi(b)=\left(\begin{smallmatrix}1&0\\t&-t\end{smallmatrix}\right)$. The formula also follows by checking the skein relation with the matrices and the six words $1,a,b,ab,ba,aba$, which span by the braid and quadratic relations. At $t=-q$ both $\psi(a)$ and $\psi(b^{-1})$ have nonnegative Laurent coefficients. The trace of their product has extremes $-B,A$ by the two diagonal paths. Multiplication by $\psi(h)=t^3I$ shifts these to $-B+3,A+3$, strictly outside $[-1,1]$. Thus the other terms cannot interfere.
2. Both letter matrices at $-1$ have operator norm $\phi=(1+\sqrt5)/2$. The positive larger eigenvalue of $W$ is at most $\phi^L$ and the smaller is its reciprocal. If $L\le28$ this gives $p\le 2+\phi^{28}+\phi^{-28}=710649$.

Consequently any failure of $p>25000$ or $c(J)\ge30$ has $p\le710649$ and either $p\le25000$ or $L\le28$, since $L$ is even.

We may replace $v$ by $\pm C^jv$ by conjugation. In an orthonormal eigenbasis of $C$ write its coordinates as $u_1,u_2$. The eigenvalues are $\lambda,\lambda^{-1}$ with $\lambda>1$ and sum 63. We have
$$\sqrt{3965}\,|u_1u_2|=|\det(v,Cv)|=(p+61)/2.$$
Choose $j$ so that $\lambda^{-1}\le |u_1/u_2|\le\lambda$, possible since the ratio changes by $\lambda^2$ per step. Then $x^2+y^2\le63|u_1u_2|$, so
$$3965[2(x^2+y^2)]^2\le63^2(p+61)^2.$$
The code uses $\sqrt{3965}>62$ to set the loop limits, takes $x\ge0$, and checks this exact inequality. It constructs the corresponding conjugate square by the Euclidean algorithm. Each subtraction in the reduction of the column is undone by the appropriate braid generator. A primitive coordinate axis gives $a^2$ or $b^2$.

For clarity, normal form extraction only uses the presentation $B_3=\langle X,Y\mid X^2=Y^3\rangle$, with $X=aba$, $Y=ab$. Quotienting by $h$ gives the free product of the cyclic groups of orders 2 and 3. Cyclically reduce there. Each pair $Y^2X$ reads $a$ and each $YX$ reads $b^{-1}$. The exponent sum of the resulting alternating word is checked to be $-4$, so the lift of exponent 2 is precisely $hw$. Only identical cyclic words are deduplicated.

**Testing the remaining words.** For a quasi-alternating intermediate the reduced Floer groups of the cover vanish. Thus §5 gives the differences of correction terms from the torsion of §3. Use the notation $Q_j=p(T_j-T_0)$ for the centered torsion, and $h_p=(p+1)/2$ for the spin index. The label $h_p$ is odd, $\ell_p(h_p)=0$ and $I_p(h_p)$ is maximal. Subtract the spin equation in §4 to see that for some unit $a_0\bmod p$ and some sign $\epsilon$ we need
$$
\frac{2(i-h_p)^2+2p((i\bmod 2)-1)-8\epsilon Q_{a_0(i-h_p)}}{8p}
=V_{I_p(i)}-V_{I_p(h_p)}.
$$
This avoids any assumption about the absolute spin correction term. The right side must be a nonnegative integer, constant at equal indices and decreasing by zero or one as the index increases.

The implementation does the same Fox determinant as §3 using sparse coefficient dictionaries. For the centered numerator $R$ let $c=\sum R_i$. Its difference equation gives $2Q_k\equiv ck^2\bmod p$. So the equation at $i=h_p+1$ requires $2\epsilon ca_0^2\equiv1\bmod p$. We can first test this with the determinant at 1, up to sign. The function computing roots uses every prime power and combines by the Chinese remainder theorem up to simultaneous negation. For the remaining tests $c$ is a unit. The symmetry center of the unshifted numerator is then $\sum kR_k/c\bmod p$ by pairing symmetric entries. The code checks this symmetry and uses the centered numerator for the full difference equation.

Save Appendix A as `verify.py` and Appendix C beside it as `check3.py`. No census file is needed for this part. Run `python3 check3.py` with assertions enabled. To split work use `python3 check3.py 28 i n` for every integer $0\le i<n$. The enumeration has 14,205 primitive vectors, 14,201 distinct cyclic words and 1,399 words passing the length-or-determinant cutoff. Of those, 380 fail the congruence and 1,019 fail the remaining torsion test. None survives. For a smaller check, argument 26 in place of 28 gives 801 words, 201 excluded by the congruence and 600 by the remaining torsion test.

**Positive controls.** As a check against false exclusions, start from the three-braid unknot $ab^{-1}$ and append the positive conjugate square for each primitive pair with $1\le x\le32$ and $-32\le y\le32$. Keep $p=-1-2(x^2-xy-y^2)>1$. These knots admit an unknotting crossing by construction, since the square can be canceled with one change. For replication call `normform([1,-2]+twist(x,y))` and deduplicate its output. For all 319 resulting words $v$, `determinant(as_pd(v))` gave $p$ and `fast(as_pd(v),p)` returned `SURVIVES`.

The lower bounds for $10_{79}$ leave larger intermediates open. In deriving them the only diagram restriction was on the change out of $10_{79}$.

## Appendix A. Census verifier for §§1–8

```python
"""Python 3.12. Run without -O. The sole argument is PD_3-16.txt."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd
import sys

targets = {43:'K10a11', 47:'K10a54', 61:'K10a79', 63:'K10a77', 67:'K10a51',
           33:'K10a61', 37:'K10a6', 41:'K10a47', 57:'K10a76', 65:'K10a100'}
digest = '96a8cc9fb3d90410e95796f0812f859a807d42a88d48eb3e01d6e24b4f75d0a4'

def det(M):
    A = [r[:] for r in M]
    n = len(A)
    if not n:
        return 1
    old = sign = 1
    for k in range(n-1):
        if not A[k][k]:
            i = next((i for i in range(k+1, n) if A[i][k]), None)
            if i is None:
                return 0
            A[k], A[i] = A[i], A[k]
            sign *= -1
        pivot = A[k][k]
        for i in range(k+1,n):
            r, c = A[i], A[i][k]
            if not c and pivot == old:
                continue
            for j in range(k+1,n):
                r[j] = (pivot*r[j]-c*A[k][j])//old
        old = pivot
    return sign*A[n-1][n-1]

def data(path):
    # The pinned file uses lists and tuples, and either 0- or 1-based arcs.
    H = sha256()
    counts = Counter()
    with open(path,'rb') as f:
        for index,line in enumerate(f):
            H.update(line)
            start, key, tail = line.split(b"'")
            assert int(start[1:-1]) == index
            a = list(map(int,tail.translate(None, b'[]()')[1:].split(b',')))
            n = len(a)//4
            assert len(a) == 4*n and 3 <= n <= 16
            counts[n] += 1
            pd = [a[j:j+4] for j in range(0,len(a),4)]
            D = determinant(pd)
            yield key.decode(),D,pd
    assert H.hexdigest() == digest and sum(counts.values()) == 1701935

def determinant(pd):
    # Collapse the two over half-arcs at each crossing, then use a Fox minor.
    n = len(pd)
    roots = list(range(2*n+1))
    def root(a):
        while a != roots[a]:
            a = roots[a]
        return a
    for a,b,c,d in pd:
        roots[root(b)] = root(d)
    ids = {b:j for j,b in enumerate(sorted({root(r[1]) for r in pd}))}
    # An arc containing no overcrossing needs a generator as well.
    for a,b,c,d in pd:
        ids.setdefault(root(a),len(ids))
        ids.setdefault(root(c),len(ids))
    assert len(ids) == n
    F = [[0]*n for _ in range(n-1)]
    for row,(a,b,c,d) in zip(F,pd):
        row[ids[root(a)]] -= 1
        row[ids[root(c)]] -= 1
        row[ids[root(b)]] += 2
    return abs(det([r[:-1] for r in F]))


@cache
def powers(p):
    factors = []
    q = 3
    while q*q<=p:
        v = 1
        while p%q==0:
            p //= q
            v *= q
        if v>1:
            factors.append(v)
        q += 2
    if p>1:
        factors.append(p)
    return factors

def faces(pd):
    ends = {}
    for i,r in enumerate(pd):
        for j,x in enumerate(r):
            ends.setdefault(x,[]).append((i,j))
    mate = {a:b for a,b in ends.values()}
    mate.update({b:a for a,b in ends.values()})
    F,walks = {},[]
    for start in mate:
        if start in F:
            continue
        walk = []
        u = start
        while u not in F:
            F[u] = len(walks)
            walk.append(u)
            i,j = u
            u = mate[i,(j+1)%4]
        assert u == start
        walks.append(walk)
    assert len(walks) == len(pd)+2
    colors = {0:0}
    stack = [0]
    while stack:
        u = stack.pop()
        for i,j in walks[u]:
            v = F[i,(j+1)%4]
            if v not in colors:
                stack.append(v)
                colors[v] = 1-colors[u]
            assert colors[v] != colors[u]
    assert len(colors) == len(walks)
    f = [[F[i,j] for j in range(4)] for i in range(len(pd))]
    return f,walks,colors

def graph(pd,color=None):
    f,walks,colors = faces(pd)
    if color is None:
        color = int(2*sum(colors.values()) <= len(walks))
    V = [v for v in range(len(walks)) if colors[v] == color]
    return [[(V.index(f[i][(j+2)%4]),1-2*(j%2)) for i,j in walks[v]] for v in V]

def form(g):
    n = len(g)-1
    G = [[0]*n for _ in range(n)]
    for i,row in enumerate(g[:-1]):
        for j,s in row:
            G[i][i] -= s
            if j<n:
                G[i][j] += s
    return G

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def null(G,q):
    # q is a prime power exactly dividing |det G|.
    n = len(G)
    A = [r[:] for r in G]
    pivots,free = [],[]
    for j in range(n):
        i = len(pivots)
        k = next((k for k in range(i,n) if gcd(A[k][j],q)==1),None)
        if k is None:
            free.append(j)
            continue
        inv = pow(A[k][j],-1,q)
        A[i],A[k] = A[k],A[i]
        A[i] = [x*inv%q for x in A[i]]
        for k,r in enumerate(A):
            if k!=i and r[j]%q:
                A[k] = [(x-r[j]*y)%q for x,y in zip(r,A[i])]
        pivots.append(j)
    if len(free)>1:
        return None
    h, = free
    w = [0]*n
    w[h] = 1
    for k,j in enumerate(pivots):
        w[j] = -A[k][h] % q
    assert all(dot(r,w)%q==0 for r in G)
    return w

def label(G,D):
    assert abs(det(G)) == D
    a = [0]*len(G)
    for q in powers(D):
        v = null(G,q)
        if v is None:
            return None
        a = [(x+(D//q)*y)%D for x,y in zip(a,v)]
    assert gcd(*a,D)==1 and all(dot(r,a)%D==0 for r in G)
    return a

def foxminor(g,D,p):
    w = label(form(g),p)
    if w is None:
        return None
    w.append(0)
    n = len(g)
    h,k = next((i,j) for i in range(n) for j in range(i)
               if gcd(w[i]-w[j],D)==1)
    unit = pow(w[k]-w[h],-1,D)
    w = [(x-w[h])*unit%D for x in w]
    A = []
    for i,edges in enumerate(g):
        if i in (h,k):
            continue
        row = [Counter() for _ in g]
        b = 0
        for j,s in edges:
            l,r = (i,j) if s==1 else (j,i)
            b = (b-w[l])%D
            row[l][b] -= 1
            row[r][b] += 1
            b = (b+w[r])%D
        assert b == 0
        A.append([x for j,x in enumerate(row) if j not in (h,k)])
    return A

def numerator(A,D):
    # Exact determinant in Z[t]/(t^D-1), up to a row permutation.
    states = {0:[1]+[0]*(D-1)}
    for row in sorted(A,key=lambda r:sum(map(len,r))):
        out = defaultdict(lambda: [0]*D)
        for j,poly in enumerate(row):
            if not poly:
                continue
            for mask,y in states.items():
                if mask & (1<<j):
                    continue
                sign = (-1)**((mask>>(j+1)).bit_count())
                z = out[mask|(1<<j)]
                for k,c in poly.items():
                    if c:
                        for b,v in enumerate(y):
                            if v:
                                z[(b+k)%D] += sign*c*v
        states = out
    return states.get((1<<len(A))-1,[0]*D)

def torsion(pd,D,p,color=None):
    A = foxminor(graph(pd,color),D,p)
    if A is None:
        return None
    R = numerator(A,D)
    # Center by symmetry. Compute D*(T_i-T_0).
    centers = [j for j in range(D) if all(R[(j+i)%D]==R[j-i] for i in range(D))]
    j = centers[0]
    R = R[j:]+R[:j]
    c = sum(R)
    Q = [0,(c-D*R[0])//2]
    for i in range(1,D-1):
        Q.append(2*Q[i]-Q[i-1]+c-D*R[i])
    assert all(2*Q[i]-Q[i-1]-Q[(i+1)%D]==D*R[i]-c for i in range(D))
    assert all(Q[i]==Q[-i] for i in range(D))
    return Q

def orbit(Q):
    D = len(Q)
    return {tuple(Q[(a*j)%D]%2 for j in range(D)) for a in range(1,D) if gcd(a,D)==1}

def minor(G,i,j):
    return [r[:j]+r[j+1:] for r in G[:i]+G[i+1:]]

def signature(G):
    if not G:
        return 0
    M = [r[:] for r in G]
    if not M[0][0]:
        j = next(j for j,r in enumerate(M) if r[0])
        b = -1 if M[j][j]+2*M[j][0]==0 else 1
        M[0] = [x+b*y for x,y in zip(M[0],M[j])]
        for row in M:
            row[0] += b*row[j]
    a = M[0][0]
    return (1 if a>0 else -1) + signature([
        [x-Fraction(r[0]*y,a) for x,y in zip(r[1:],M[0][1:])] for r in M[1:]])

def upper(pd,D,full):
    f,walks,colors = faces(pd)
    V = [i for i in range(len(walks)) if colors[i]==0]
    m = len(V)-1
    mu = [1 if r[0] in V else -1 for r in f]
    edges = [(r[0],r[2]) if s==1 else (r[3],r[1]) for r,s in zip(f,mu)]
    E = [[int(v==b)-int(v==a) for a,b in edges] for v in V[:-1]]
    G = form(graph(pd,0))
    assert G == [[-sum(a*b*c for a,b,c in zip(x,y,mu)) for x in E] for y in E]
    sig = signature(G)
    A = [[(-1)**(i+j)*det(minor(G,i,j))*(D//det(G)) for j in range(m)] for i in range(m)]
    w = label(G,D)
    @cache
    def grade(code):
        v = [sum(x*(1-2*((code>>i)&1)) for i,x in enumerate(r)) for r in E]
        a = dot(w,v)*pow(2,-1,D)%D
        g = dot(v,[dot(r,v) for r in A])-D*(2*m+3*sig)
        return a,g
    def marked(mark):
        choices = [[] for _ in walks]
        for i,r in enumerate(f):
            for j,u in enumerate(r):
                if u not in mark:
                    choices[u].append((1<<i,(j in (1,2))<<i,int(mu[i]<0 and u in V)))
        steps = sorted((r for r in choices if r),key=len)
        assert len(steps)==len(f)
        solitary = {}
        def visit(k,used,code,delta):
            if k==len(steps):
                solitary[code] = None if code in solitary else delta
                return
            for b,c,d in steps[k]:
                if not b&used:
                    visit(k+1,used|b,code|c,delta+d)
        visit(0,0,0,0)
        H = [Counter() for _ in range(D)]
        for code,delta in solitary.items():
            if delta is not None:
                a,g = grade(code)
                H[a][g+4*D*delta] += 1
        for r in H:
            assert r and all((x-min(r))%(4*D)==0 for x in r)
            assert abs(sum((-1)**((x-min(r))//(4*D))*c for x,c in r.items()))==1
        return [r & H[-i] for i,r in enumerate(H)]
    marks = sorted({tuple(sorted((r[j-1],r[j]))) for r in f for j in range(4)})
    if not full:
        return marked(marks[0])
    levels = [marked(mark) for mark in marks]
    H = levels[0]
    # Permit every multiplicative relabeling preserving the fractional gradings.
    for T in levels[1:]:
        units = [a for a in range(1,(D+1)//2) if gcd(a,D)==1
                 and all(H[i] and T[i*a%D] and (min(H[i])-min(T[i*a%D]))%(4*D)==0
                         for i in range(D))]
        assert units
        for i in range(D):
            U = Counter()
            for a in units:
                U |= T[i*a%D]
            H[i] &= U
        assert all(H)
    return H

def profiles(H):
    D = len(H)
    h = (D+1)//2
    ell = [2*(i-h)**2+2*D*(i%2-1) for i in range(D)]
    indices = [min(i//2,(D+1-i)//2) for i in range(D)]
    for sign in (-1,1):
        for a in range(1,h):
            if gcd(a,D)!=1:
                continue
            L = [H[(i-h)*a%D] for i in range(D)]
            choices = [None]*(1+max(indices))
            for i,j in enumerate(indices):
                options = {(ell[i]-sign*x)//(8*D) for x in L[i]
                           if (ell[i]-sign*x)%(8*D)==0 and ell[i]>=sign*x}
                if choices[j] is None:
                    choices[j] = options
                else:
                    choices[j] &= options
                if not choices[j]:
                    break
            else:
                def seq(v):
                    if len(v)==len(choices):
                        yield v
                    else:
                        for x in choices[len(v)]:
                            if not v or v[-1]-x in (0,1):
                                yield from seq(v+[x])
                for v in seq([]):
                    d = [ell[i]-8*D*v[j] for i,j in enumerate(indices)]
                    caps = []
                    for r,b in zip(L,d):
                        assert all((sign*g-b)%(4*D)==0 for g in r)
                        M = Counter({(sign*g-b)//(4*D):c for g,c in r.items()})
                        assert M[0]
                        M[0] -= 1
                        caps.append(tuple(sorted(M.elements())))
                    yield v,d,caps

@cache
def blocks(grades):
    # A signed block length is positive exactly for even bottom parity.
    if not grades:
        return {()}
    a,tail = grades[0],grades[1:]
    result = blocks(tail).copy()
    for j,b in enumerate(tail):
        if (b-a)%2:
            length = (-1)**(a%2)*((b-a+1)//2)
            for x in blocks(tail[:j]+tail[j+1:]):
                result.add(tuple(sorted(x+(length,))))
    return result

@cache
def splits(M):
    if not M:
        return {((),())}
    return {(a+(M[-1],),b) for a,b in splits(M[:-1])} | {
        (a,b+(M[-1],)) for a,b in splits(M[:-1])}

def cycle(C):
    R = [{p for x in c for p in splits(x)} for c in C]
    start = min(range(len(C)),key=lambda i:len(R[i]))
    R = R[start:]+R[:start]
    for first in {a for a,b in R[0]}:
        active = {first}
        for edges in R:
            active = {b for a,b in edges if a in active}
            if not active:
                break
        if first in active:
            return True
    return False

def compatible(Q,d,caps):
    D = len(d)
    h = (D+1)//2
    C = [blocks(M) for M in caps]
    for a in range(1,h):
        if gcd(a,D)!=1:
            continue
        for sign in (-1,1):
            delta = [x-d[h]+8*sign*Q[a*(i-h)%D] for i,x in enumerate(d)]
            if any(x%(8*D) for x in delta):
                continue
            for base in set(map(sum,C[h])):
                sets = [{m for m in r if sum(m)==base+x//(8*D)}
                        for r,x in zip(C,delta)]
                if all(sets) and cycle(sets):
                    return True
    return False

def alex(pd,t):
    n = len(pd)
    ids = {x % (2*n) : i for i,(x,_,_,_) in enumerate(pd)}
    assert len(ids)==n
    for _ in range(2*n):
        for j in range(2*n):
            if j not in ids and (j+1)%(2*n) in ids:
                ids[j] = ids[(j+1)%(2*n)]
    F = [[0]*n for _ in range(n-1)]
    for row,(a,b,c,d) in zip(F,pd):
        assert (c-a)%(2*n)==1 and (d-b)%(2*n) in (1,2*n-1)
        if (d-b)%(2*n)!=1:
            a,c = c,a
        row[ids[a%(2*n)]] += t
        row[ids[b%(2*n)]] += 1-t
        row[ids[c%(2*n)]] -= 1
    return [r[:-1] for r in F]

def cyclotomic(K,J):
    for pd,P,g in ((K,lambda x:(x+1)**2*(2*x+1),3),
                   (J,lambda x:-(x+1)*(2*x**3-4*x**2-x-1),4)):
        n = len(pd)
        values = [det(alex(pd,t)) for t in range(1,n+1)]
        assert any(all(y==sign*t**e*P(t+Fraction(1,t)-2)
                       for t,y in enumerate(values,1))
                   for sign in (-1,1) for e in range(g,n-g))
    F = alex(K,3)
    assert any(det(minor(F,i,j))%7 for i,j in product(range(len(F)),repeat=2))

def admissible(D,p):
    m = p//D
    for e in (-1,1):
        for r in range(m):
            # L=D*r for squarefree D, 21*r for D=63.
            a = D if D!=63 else 7
            if (e+a*r*r)%m == 0:
                return True
    return False

def null_test(D,p,d,t):
    # d and t have scales 4p and 4D respectively.
    m = p//D
    h,g = (p+1)//2, (m+1)//2
    ell = [2*(i-g)**2+2*m*(i%2-1) for i in range(m)]
    for s,r in product((-1,1),repeat=2):
        for a,b in product(range(1,D),range(1,m)):
            if gcd(a,D)!=1 or gcd(b,m)!=1:
                continue
            W = [[0]*m for _ in range(D)]
            for x in range(p):
                y,i = x*a%D, (x*b+g)%m
                w,rem = divmod(r*m*t[y]+D*ell[i]-s*d[(x+h)%p],8*p)
                if rem or w<0:
                    break
                W[y][i] = w
            else:
                if all(row[i]<=max(row[i-1],row[i+1])
                       for row in W for i in range(1,m-1)):
                    return True
    return False

def evaluate(D,k,p,pd,Y):
    H = upper(pd,p,False)
    if next(profiles(H),None) is None:
        return 'first mark'
    H = upper(pd,p,True)
    if next(profiles(H),None) is None:
        return 'marks'
    if k=='K16n622918' and D==63:
        cyclotomic(Y,pd)
        return 'root'
    if p==D:
        Q = torsion(pd,p,p)
        assert not any(v[-1] or compatible(Q,d,caps) for v,d,caps in profiles(H)), k
        return 'blocks'
    assert D!=63 and gcd(p//D,D)==1, k
    T = upper(Y,D,False)
    assert all(sum(r.values())==1 for r in T)
    t = [next(iter(r)) for r in T]
    assert not any(null_test(D,p,d,t) for v,d,caps in profiles(H)), k
    return 'peak'

def run(path):
    C = Counter()
    saved = {}
    matches = []
    scans = Counter()
    for k,p,pd in data(path):
        C['total'] += 1
        if k in targets.values():
            assert targets[p]==k
            saved[p] = pd
        if not any(p%D==0 for D in targets):
            continue
        C['divisible'] += 1
        for D in targets:
            if p%D:
                continue
            scans[D,'pairs'] += 1
            if D in (33,37,41,57,65) and p%4!=3:
                continue
            if not admissible(D,p):
                continue
            matches.append((D,k,p,pd))
    assert C['total']==1701935 and C['divisible']==353158
    reference = {D:orbit(torsion(Y,D,D)) for D,Y in saved.items()}
    reference[21] = orbit(torsion(saved[63],21,63))
    for D,k,p,pd in matches:
        d = 21 if D==63 and p!=63 else D
        Q = torsion(pd,d,p)
        if Q is None:
            continue
        scans[D,'cyclic'] += 1
        if tuple(x%2 for x in Q) not in reference[d]:
            continue
        scans[D,'torsion'] += 1
        reason = evaluate(D,k,p,pd,saved[D])
        scans[D,reason] += 1
        if reason in ('blocks','root','peak'):
            print(k,D,p,reason,flush=True)
    print(C)
    for D in sorted(targets):
        print(targets[D],D,[scans[D,key] for key in
            ('pairs','cyclic','torsion','first mark','marks','blocks','root','peak')])
    print("No intermediate in the stated class.")

if __name__ == '__main__':
    run(sys.argv[1])
```

## Appendix B. Rank verifier for §§9–13

```python
"""Rank bounds. Standalone Python 3.12. Leave assertions enabled."""
from itertools import product, groupby
from math import gcd

# KnotInfo pd_notation indexed by the subscript of the Rolfsen name 10_n.
PD = {
    6: [[2,11,3,12],[4,16,5,15],[6,18,7,17],[8,20,9,19],[10,14,11,13],[12,1,13,2],[14,10,15,9],[16,6,17,5],[18,8,19,7],[20,4,1,3]],
    11: [[2,15,3,16],[4,13,5,14],[6,2,7,1],[8,18,9,17],[10,20,11,19],[12,5,13,6],[14,3,15,4],[16,12,17,11],[18,10,19,9],[20,8,1,7]],
    47: [[2,9,3,10],[4,11,5,12],[6,17,7,18],[8,1,9,2],[10,3,11,4],[12,5,13,6],[14,20,15,19],[16,14,17,13],[18,7,19,8],[20,16,1,15]],
    51: [[2,18,3,17],[4,11,5,12],[6,13,7,14],[8,15,9,16],[10,19,11,20],[12,7,13,8],[14,5,15,6],[16,2,17,1],[18,9,19,10],[20,4,1,3]],
    54: [[2,16,3,15],[4,9,5,10],[6,11,7,12],[8,19,9,20],[10,5,11,6],[12,18,13,17],[14,2,15,1],[16,14,17,13],[18,7,19,8],[20,4,1,3]],
    61: [[1,9,2,8],[3,16,4,17],[5,14,6,15],[7,1,8,20],[9,3,10,2],[11,19,12,18],[13,6,14,7],[15,4,16,5],[17,11,18,10],[19,13,20,12]],
    76: [[2,11,3,12],[4,18,5,17],[6,20,7,19],[8,14,9,13],[10,16,11,15],[12,1,13,2],[14,10,15,9],[16,8,17,7],[18,6,19,5],[20,4,1,3]],
    77: [[1,7,2,6],[3,14,4,15],[5,9,6,8],[7,3,8,2],[9,18,10,19],[11,20,12,1],[13,16,14,17],[15,4,16,5],[17,12,18,13],[19,10,20,11]],
    79: [[6,2,7,1],[8,4,9,3],[12,6,13,5],[18,13,19,14],[16,9,17,10],[10,17,11,18],[20,15,1,16],[14,19,15,20],[2,8,3,7],[4,12,5,11]],
    100: [[2,9,3,10],[4,17,5,18],[6,12,7,11],[8,1,9,2],[10,16,11,15],[12,19,13,20],[14,8,15,7],[16,3,17,4],[18,5,19,6],[20,13,1,14]],
}
def incidence(pd, colour):
    """Facial permutation, then reduced incidence matrix of the Tait graph."""
    ends = {}
    for c, cross in enumerate(pd):
        for j, arc in enumerate(cross):
            ends.setdefault(arc, []).append((c, j))
    mate = {a: b for a, b in ends.values()}
    mate.update({b: a for a, b in ends.values()})
    assert len(mate) == 4 * len(pd)
    faces = {}
    count = 0
    for start in mate:
        if start[1] % 2 != colour or start in faces:
            continue
        u = start
        while u not in faces:
            assert u[1] % 2 == colour
            faces[u] = count
            c, j = mate[u]
            u = (c, (j+1) % 4)
        assert u == start
        count += 1
    edges = [(faces[i, colour], faces[i, colour+2]) for i in range(len(pd))]
    assert all(a != b for a, b in edges)
    return [[(a == vertex) - (b == vertex) for a, b in edges]
            for vertex in range(1, count)]


def minor(G, i, j):
    return [r[:j] + r[j+1:] for r in G[:i] + G[i+1:]]


def det(G):
    if not G:
        return 1
    return sum((-1)**j * v * det(minor(G, 0, j))
               for j, v in enumerate(G[0]) if v)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def correction(pd, colour):
    E = incidence(pd, colour)
    n = len(E)
    G = [[dot(a, b) for b in E] for a in E]
    D = det(G)
    A = [[(-1)**(i+j)*det(minor(G, j, i)) for j in range(n)] for i in range(n)]
    assert all(dot(G[i], A[j]) == D*(i == j) for i, j in product(range(n), repeat=2))
    w = next(row for row in A if gcd(*row, D) == 1)
    t = [None] * D
    for eps in product((-1, 1), repeat=len(pd)):
        k = [dot(row, eps) for row in E]
        i = dot(k, w)*pow(2, -1, D) % D
        norm = dot(k, [dot(k, row) for row in A]) - D*n
        if t[i] is None or t[i] > norm:
            t[i] = norm
    assert None not in t and all(t[i] == t[-i] for i in range(D))
    return t


# Suffix -> (D, universal bound, conditional lower bounds at all
# determinants below it that survive the finite trace test).
table = {
    6: (37, 23, {19: 27}),
    11: (43, 5, {1: 5, 3: 7}),
    47: (41, 15, {3: 15, 7: 19, 11: 19}),
    51: (67, 13, {1: 13, 3: 15, 7: 15, 9: 21, 11: 19}),
    54: (47, 11, {1: 13, 3: 15, 7: 19, 9: 17}),
    61: (33, 15, {7: 15}),
    76: (57, 19, {11: 19}),
    77: (63, 13, {1: 13}),
    79: (61, 5, {1: 5, 3: 15}),
    100: (65, 15, {3: 15})
}


def signs(t, p):
    """Output e and s, with d(Y) = s*t/(4D) after labeling."""
    D = len(t)
    for L, e in product(range(0, p, 2), (-1, 1)):
        q, rem = divmod(e*D + L*L, p)
        if rem:
            continue
        M, N = (p+1)//2, (q+1)//2
        for u, v in product(range(D), repeat=2):
            if (p*u + L*v) % D or (L*u + q*v) % D or gcd(u, v, D) != 1:
                continue
            for s in (-1, 1):
                def passes(x, y):
                    z = 2*e*(q*x*x - 2*L*x*y + p*y*y)
                    z += 2*D*((x+M) % 2 + (y+N) % 2 - (3+e)//2)
                    z -= s*t[(u*x + v*y) % D]
                    return z % (8*D) == 0 and (e < 0 or z >= 0)
                if all(passes(x, y) for x in range(-M-1, M+2)
                       for y in range(-abs(N)-1, abs(N)+2)):
                    yield e, s


def lens(p, x):
    """4p times the lens-space correction term, x centered at spin."""
    i = (x + (p+1)//2) % p
    return 2*(i - (p+1)//2)**2 + 2*p*(i % 2 - 1)


def peaks(b, p, residue, D):
    # Only count maxima bracketed on both sides within this finite sample.
    window = (5*D + p - 1)//p
    values = (b(residue + p*j) for j in range(-window, window+1))
    heights = [v for v, group in groupby(values)]
    return sum(a < x > c for a, x, c in zip(heights, heights[1:], heights[2:]))


def tests(t, p, e, s):
    D = len(t)
    assert gcd(p, D) == 1
    units = [a for a in range(p) if gcd(a, p) == 1]
    generators = [c for c in range(D) if gcd(c, D) == 1]
    for r, x, u in product(range(D), range(p), range(2)):
        if (-e*s*p*t[r] + 2*p*D*(u-1) + e*D*lens(p, x)) % (8*p*D):
            continue
        for c in generators:
            def b(m):
                return (-e*s*p*t[(r+c*m) % D] + 2*m*m
                        + 2*p*D*((u+m) % 2 - 1))
            for a in units:
                # A finite set of necessary grading congruences suffices.
                if any((b(m)+e*D*lens(p, x+a*m)) % (8*p*D)
                       for m in range(-2*D, 2*D+1)):
                    continue
                count = [0]*p
                for residue in range(p):
                    i = (x + a*residue + (p+1)//2) % p
                    count[i] = peaks(b, p, residue, D)
                lower = p + 2*sum(count)
                # If two distinct occupied labels are not adjacent, odd
                # summands in a positive p/2 surgery need at least two pairs.
                if e == 1 and any(count[i] and count[j] and
                                  (i-j) % p not in (0, 1, p-1)
                                  for i, j in product(range(p), repeat=2)):
                    lower = max(lower, p+8)
                yield lower


def unit_order(t, min_degree):
    # For p=1 use no data from the first crossing.
    D = len(t)
    answers = []
    for sign, r, u in product((-1, 1), range(D), range(2)):
        if (sign*t[r]+2*D*(u-1)) % (8*D):
            continue
        for c in range(D):
            if gcd(c, D) != 1:
                continue
            def b(m):
                return sign*t[(r+c*m) % D] + 2*m*m + 2*D*((u+m) % 2 - 1)
            if any(b(m) % (8*D) for m in range(-2*D, 2*D+1)):
                continue
            assert b(0) == 0 and peaks(b, 1, 0, D) >= 6
            # At g = b(m)/(4D)-2, there are two separated runs.
            high = max(b(m)//(4*D)-2 for m in range(1, 2*D)
                       if b(m-1) < b(m) > b(m+1))
            assert high >= min_degree
            answers.append(high)
    assert answers and min(answers) == min_degree


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    for n, (D, bound, expected) in table.items():
        t, w = (correction(PD[n], colour) for colour in (0, 1))
        assert len(t) == len(w) == D
        assert any(all(t[i] == -w[a*i % D] for i in range(D))
                   for a in range(D) if gcd(a, D) == 1)
        if n in (51, 54, 77):
            unit_order(t, {51: 8, 54: 6, 77: 4}[n])
        result = {}
        for p in range(1, bound, 2):
            surviving = set(signs(t, p))
            if not surviving:
                continue
            lower = min(h for e, s in surviving for h in tests(t, p, e, s))
            assert lower >= bound
            result[p] = lower
        assert result == expected, (n, result, expected)
        print(n, D, bound, result)


if __name__ == "__main__":
    main()
```

## Appendix C. Three-braid verifier for §§14–16

```python
"""Appendix C. Run with Python 3.12 and verify.py from Appendix A."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt
from verify import det, determinant, foxminor, graph, powers
import sys

mat = {47: (40, -17, -7, 3), 79: (58, 17, 17, 5), 100: (56, -41, -15, 11)}


def traces(k, lim=1600):
    A, B, C, D = mat[k]
    T = A + D
    F = 2 * T + 6
    M = 3 * T + 4
    H = T * T + 12 * T + 13
    ef = 1 if k != 79 else -1
    result = []
    for n in range(0, isqrt(lim // 4 + 1) + 1):
        z = 2 - 4 * ef * n * n
        for x in range(-lim + (1 + lim) % 4, lim + 1, 4):
            if x == 1:
                continue
            b = F - z * x
            c = x * x + z * z - F * x - M * z + H
            disc = b * b - 4 * c
            if disc < 0 or isqrt(disc) ** 2 != disc:
                continue
            for y in set([(b + isqrt(disc)) // 2, (b - isqrt(disc)) // 2]):
                if y % 4 != 1 or y == 1 or x > y:
                    continue
                u = F - x - y * z
                v = F - y - x * z
                w = M - z - x * y
                if u % 4 != 1 or v % 4 != 1:
                    continue
                if abs(u) < abs(x) or abs(v) < abs(y) or abs(w) < abs(z):
                    continue
                if (2 - w) * ef < 0 or isqrt((2 - w) * ef) ** 2 != (2 - w) * ef:
                    continue
                result.append((x, y, z, u, v, w))
    return sorted(result)


def feasible(k, x, M):
    A, B, C, D = mat[k]
    T = A + D
    Q = {(x - T) // 2}
    Q |= {-q for q in Q} if k == 79 else set()
    return any(
        (C * u * u + (D - A) * u * v - B * v * v - q) % M == 0 and gcd(u, v, M) == 1
        for q in Q
        for u, v in product(range(M), repeat=2)
    )


def trace_test():
    for k in mat:
        bad = lambda x: any(not feasible(k, x, m) for m in (3, 5, 41))
        assert bad(1)
        L = traces(k)
        assert all(bad(t[0]) for t in L)
        print(k, [t[:3] for t in L], flush=True)


def classes(bound):
    L = isqrt((bound + 61) * 63 // 124)
    for x in range(L + 1):
        for y in range(-L, L + 1):
            if gcd(x, y) != 1:
                continue
            p = -61 - 2 * (17 * x * x - 53 * x * y - 17 * y * y)
            r = x * x + y * y
            if 0 < p <= bound and 3965 * (2 * r) ** 2 <= 63**2 * (p + 61) ** 2:
                yield p, x, y


def twist(x, y):
    w = []
    while x * y != 0:
        if abs(x) >= abs(y):
            a = 1 if x * y > 0 else -1
            w.append(a)
            x -= a * y
        else:
            a = -1 if x * y > 0 else 1
            w.append(2 * a)
            y += a * x
    h = 1 if x else 2
    return w + [h, h] + [-i for i in w[::-1]]


def normform(w):
    # In the quotient by the center, A=aba has order 2, B=ab has order 3.
    u = []

    def add(x):
        if not u or (u[-1] == 0) != (x == 0):
            u.append(x)
        else:
            z = (u.pop() + x) % 3
            if z:
                u.append(z)

    for i in w:
        for x in {1: (2, 0), -1: (0, 1), 2: (0, 2), -2: (1, 0)}[i]:
            add(x)
    while len(u) > 1 and (u[0] == 0) == (u[-1] == 0):
        a = u.pop(0)
        add(a)
    if u[0] == 0:
        u = u[1:] + u[:1]
    assert len(u) % 2 == 0 and set(u[1::2]) == {0}
    v = [1 if x == 2 else -2 for x in u[::2]]
    assert sum(1 if i > 0 else -1 for i in v) == -4, v
    return min(tuple(v[i:] + v[:i]) for i in range(len(v)))


def family(N):
    seen = set()
    for p, x, y in sorted(classes(N)):
        w = [1] * 3 + [-2] * 2 + [1] * 2 + [-2] * 3 + twist(x, y)
        v = normform(w)
        if v in seen:
            continue
        seen.add(v)
        yield p, x, y, v


def as_pd(v):
    w = [1, 2] * 3 + list(v)
    # Label the two outgoing segments of crossing j by 2j and 2j+1.
    strands = [None] * 3
    for j, k in enumerate(w):
        i = abs(k) - 1
        strands[i : i + 2] = [2 * j, 2 * j + 1]
    first = strands[:]
    pd = []
    for j, k in enumerate(w):
        i = abs(k) - 1
        l, r = strands[i : i + 2]
        s, t = 2 * j, 2 * j + 1
        pd.append([r, l, s, t] if k > 0 else [l, s, t, r])
        strands[i : i + 2] = [s, t]
    assert first == strands
    return pd


def sparse(A, D):
    states = {0: {0: 1}}
    for row in sorted(A, key=lambda r: sum(map(len, r))):
        out = defaultdict(lambda: defaultdict(int))
        for j, poly in enumerate(row):
            if not poly:
                continue
            for mask, y in states.items():
                if mask & (1 << j):
                    continue
                sign = (-1) ** ((mask >> (j + 1)).bit_count())
                z = out[mask | (1 << j)]
                for k, c in poly.items():
                    if c:
                        for b, v in y.items():
                            if v:
                                z[(b + k) % D] += sign * c * v
        states = {
            m: {k: c for k, c in z.items() if c}
            for m, z in out.items()
            if any(z.values())
        }
    return states.get((1 << len(A)) - 1, {})


def roots(c, p):
    # 2 e c a^2 = 1 (mod p).
    out = []
    for e in (-1, 1):
        m = 1
        L = [0]
        for q in powers(p):
            x = pow(2 * e * c, -1, q)
            R = [i for i in range(1, (q + 1) // 2) if i * i % q == x]
            L = [
                a + m * ((s * r - a) * pow(m, -1, q) % q)
                for a in L
                for r in R
                for s in (-1, 1)
            ]
            if not L:
                break
            m *= q
        out.extend((e, a) for a in L if a * 2 < p)
    return out


def fast(pd, p):
    A = foxminor(graph(pd), p, p)
    if A is None:
        return "noncyclic"
    c = det([[sum(col.values()) for col in row] for row in A])
    assert gcd(c, p) == 1
    L = roots(c, p)
    if not L:
        return "linking"
    R = sparse(A, p)
    assert abs(sum(R.values())) == abs(c)
    c = sum(R.values())
    j = sum(k * v for k, v in R.items()) * pow(c, -1, p) % p
    R = {(k - j) % p: v for k, v in R.items()}
    assert all(R.get(-k % p) == v for k, v in R.items())
    Q = [0, (c - p * R.get(0, 0)) // 2]
    for i in range(1, p - 1):
        Q.append(2 * Q[i] - Q[i - 1] + c - p * R.get(i, 0))
    assert Q[1] == Q[-1] and 2 * Q[1] == c - p * R.get(0, 0)
    h = (p + 1) // 2
    for e, a in roots(c, p):
        V = {}
        for i in range(p):
            j = min(i // 2, (p + 1 - i) // 2)
            g = 2 * (i - h) ** 2 + 2 * p * (i % 2 - 1) - 8 * e * Q[(i - h) * a % p]
            d, rem = divmod(g, 8 * p)
            if rem or d < 0 or V.get(j, d) != d or (j and V[j - 1] - d not in [0, 1]):
                break
            V[j] = d
        else:
            return "SURVIVES"
    return "torsion"


def test79(limit=28, idx=0, ng=1):
    assert limit in (26, 28) and 0 <= idx < ng
    a, b = 2, 1
    for _ in range(limit):
        a, b = b, a + b
    counts = Counter()
    for i, (p, x, y, v) in enumerate(family(a + 2)):
        if i % ng != idx or (len(v) > limit and p > 25000):
            continue
        pd = as_pd(v)
        assert determinant(pd) == p and p % 4 == 1 and p > 1
        result = fast(pd, p)
        assert result != "SURVIVES", (p, x, y, v)
        counts[result] += 1
    print(counts, flush=True)
    if ng == 1:
        assert sum(counts.values()) == {26: 801, 28: 1399}[limit]


if __name__ == "__main__":
    trace_test()
    test79(*map(int, sys.argv[1:]))
```
