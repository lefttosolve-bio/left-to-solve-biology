# A two-channel lower bound for exponential first-passage percolation

For independent mean-one exponential weights on undirected nearest-neighbor edges of the square lattice, let $T_n$ be the minimum travel time from the origin to $(n,0)$. The proposed enclosure is

$$
0.4001336209 < \mu=\lim_n T_n/n < 0.4661072776.
$$

The main contribution is the lower endpoint. The comparison process remembers a possible hole immediately behind each row leader. A second component of the potential carries information across rows through a signed label. These changes improve the earlier [0.3950275 candidate](https://github.com/lettuceclashroyale-dev/left-to-solve-biology/tree/a552423761c92a771b3cc58c8c2d59eed1680916/evidence/eden-fpp-time-constant-z2/lettuceclashroyale-dev-1). The upper endpoint also improves our earlier 0.497174. We allow the retained window to follow the most recent advance, and control the final vertical displacement by concatenating independent blocks. Other submissions, including [PR 735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735), propose sharper upper bounds.

Run `python3.12 -I run.py`. Only the standard library is required. A floating-point search proposed the coefficients. The proof uses the integers listed here as exact data and verifies the inequalities from scratch.

## 1. A faster growth process on a square

Use the first-passage growth process on a finite graph. Each edge with exactly one occupied endpoint adds the other endpoint at rate one. One may reveal each independent exponential edge time when the first endpoint becomes occupied. Memorylessness gives independent exponential residual times after each event. Equivalently put independent rate-one Poisson arrows in each direction along each edge, acting when the source is occupied and the destination is empty. This representation couples growths by inclusion, even with extra fillings in the faster process or suppressed arrows and removals in the slower process.

Fix a square of integer radius $L$ in the sup norm. For a prescribed boundary vertex, orient the first coordinate so this vertex is in column $L$. Start the faster process with every column through zero occupied in all $W=2L+1$ rows. After each arrival fill all sites at least two columns behind the rightmost occupied site of its row. There is no wrap at the ends. Stop when any row reaches column $L$. This happens no later than ordinary growth from the center reaches the prescribed vertex within the square.

A row state $i=(h,m)$ records the rightmost occupied column $h$ and the bit $m$ indicating whether $h-1$ is empty. Relative to $h$, all positions through $-2$ are occupied, position $-1$ is occupied for $m=0$, and position zero is occupied. For each empty destination $x$ relative to the leader count the following rate-one moves with multiplicity.

* Count each occupied horizontal neighbor of $x$. The move to $1$ always occurs at rate one and a hole at $-1$ fills horizontally at rate two.
* Count each adjacent row occupied at the same column. For a neighboring leader at relative level $d$, it suffices to test $-1\le x\le \max(1,d)$ for all moves together.

An arrival in the hole clears the bit. An arrival at $x>0$ moves the leader by $x$ and sets the bit to $1_{x\ge2}$. These are the transitions in `moves`. All required sites are inside the square up to the stop since $L\ge2$ and leaders never go left.

Let $\mathcal L F$ sum the changes of a function $F$ over the moves. We will show that at the stop $F\ge L-4$, initially $F\le B-4$, and always before the stop $\mathcal L F\le r$ for $r>0$. Then every center-to-boundary distance restricted to the square has mean at least $(L-B)/r$. Indeed, with $d$ active moves the next jump has expected increment at most $r/d$ and mean waiting time $1/d$. Sum until the stop. There are at most $WL$ jumps since each occupies at least one new site.

## 2. Messages and the potential

Functions on integer levels $t$ have scalar and auxiliary entries in coordinates $2t,2t+1$. Write $e=(1,0)$ at every level, $\Pi$ for projection onto the scalar component, and $s_x(t)=e\,1_{t\ge x}$. An atom $g_{x,\alpha}$ adds $(0,\alpha)$ to $s_x$ at level $x$, with $\alpha=\pm1$. Allowed messages are the blank $e$ or finite convex mixtures of atoms. For a function with tails zero on the left and $e$ on the right, being a mixture is equivalent to
$$
\delta(t)=f_0(t)-f_0(t-1)\ge |f_1(t)|.
$$
Indeed give $g_{t,\pm1}$ masses $(\delta(t)\pm f_1(t))/2$. The total is one by telescoping.

Use $D=10^{22}$. Write $p_j=$ `SCALAR[abs(j)]/D`, $b_j=$ `CROSS[9+j]/D` and $q_j=$ `AUX[abs(j)]/D`. Set
$$
(Pf)(t)=\sum_{j=-9}^9
\begin{pmatrix}p_j& b_j\\ b_{-j}& q_j\end{pmatrix} f(t+j).
$$
This convolution is symmetric under transposition. The $p_j$ form a centered probability law with variance $\sigma^2$. We have $Pe=(1,\beta)$ where $\beta=\sum b_j$ satisfies $|\beta|\le1$.

For row $i=(h,m)$ define $K_i$ as the cutoff $1_{t\ge h}\Pi$ plus a symmetric matrix on the coordinates `SITE` shifted by $2h$. Its upper triangle including the diagonal is `SITE_CORRECTION[m]` divided by $D$, in lexicographic pair order. All corrections lie at relative levels $[-3,5]$. Write $G_i=K_iP$. For a nonempty row list in order define
$$
f=G_{i_1}\cdots G_{i_w}e,\qquad F=\langle Pe,s_0-f\rangle.
$$
Brackets denote the sum of dot products over levels with finite support of the summand. The message of the empty list is $e$.

### Preservation of messages

`cone` checks that the scalar output of $P$ on either atom at zero has nonnegative jumps of total one. These jumps are confined to $[-9,9]$ by the lag support and zero extreme auxiliary taps. Translation handles all thresholds. The blank gives scalar one.

For $G_i$ translate $h$ to zero. Below $-3$ the output is zero. Above 5 it copies the scalar output of $P$ and has zero auxiliary part. It remains to test $\delta(t)\ge |f_1(t)|$ at $-3,\ldots,6$, including the first copied level. Input reads range from $-12$ to 15, so thresholds $-13,\ldots,16$ include both a blank and a zero representative on these reads. The tails and linearity give preservation for every allowed input.

### Increments, reversal and the terminal value

For a single row change $i\to i'$ with messages $a,b$ from the two exterior lists, each read nearest first, the increment is
$$
\langle Pa,(K_i-K_{i'})Pb\rangle .
$$
The difference has finite support. Transpose the preceding factors using symmetry of each $P,K$ to obtain this formula. It is symmetric in $a,b$, so reversing a list preserves $F$ by comparison with an all-identical list of the same length, changing one row at a time.

Prepending $\Pi P$ to a nonempty message leaves the functional unchanged. In fact $\langle Pe,f-\Pi P f\rangle=0$ on $s_0$ by centering, and on the finite difference $f-s_0$ by $\Pi Pe=e$ and symmetry of $P$. Thus prepending a row $i$ changes $F$ by
$$
\langle Pe,(\Pi-K_i)Pf\rangle=\langle e-G_i e,Pf\rangle.
$$
Below $h-3$ the scalar contribution is nonnegative. Above $h+5$ the summand vanishes. In the remaining block `cone` checks the sum is nonnegative on the same finite atom representatives, which also covers the blank. Hence either end can be removed without increasing $F$.

Remove rows until just a row with largest height remains. Its threshold is at least $h-3$. On one atom the functional is $x-\beta\alpha$, so the singleton has $F\ge h-4$. This proves the required terminal estimate.

### Initial value

For the flat profile, the first $G_{(0,0)}e$ has threshold $X\le6$. Each further application increases $\mathbb E[(X-15)_+^2]$ by at most $\sigma^2$. Indeed, replacing the convolved output by the row output leaves the scalar tail above 5 unchanged. Input thresholds $x\le5$ give no mass above 15 after convolution. For each $x>5$ the two labels have equal mass since the incoming message has no auxiliary output there. Their scalar convolution averages to the law of $x-J$ for $J$ of law $p$. For $x\ge15$ bound the squared positive part by the full square and use centering. For $x<15$ bound it by $J^2$. This proves the increase bound. Consequently
$$
F_{\rm initial}\le 16+\sqrt{W\sigma^2}
$$
by Cauchy-Schwarz and the bound on $\beta$. Taking $B\ge20+\sqrt{W\sigma^2}$ suffices.


## 3. Bounding the drift by pair calculations

Let $H_i$ sum $K_i-K_{i'}$ over horizontal moves into row $i$, and $V_{ij}$ sum it over vertical moves into $i$ from neighbor $j$. With $c_k=$ `SHIFT[k-1]/D` put
$$
(Uf)(t)=\sum_{k=1}^9 c_k(f(t+k)-f(t-k)),\qquad
v=\sum_{k=1}^9 k c_k,\qquad N_i=U K_i-K_i U.
$$
$N_i$ is symmetric because $U$ is skew and $K_i$ is symmetric. The skew matrices $Y_i,Z_i$ have strict upper triangles `Y[m]/D`, `Z[m]/D` in lexicographic order on `Y_INDEX`, `Z_INDEX` translated by $2h$. They vanish elsewhere.

For one face of a row define
$$
E_i(a,b)=\langle Pa,(2H_i+4Y_i-N_i)Pb\rangle+4\langle a,Z_i b\rangle .
$$
For consecutive rows $i,j$ with exterior messages $a,b$ on the sides of $i,j$ respectively, use
$$
B_{ij}(a,b)=E_i(a,G_j b)+4\langle Pa,V_{ij}P G_j b\rangle,\qquad
C_{ij}(a,b)=B_{ij}(a,b)+B_{ji}(b,a).
$$
At each exposed end use $E_i(a,e)$ with the inside message $a$.

Summing $C$ over consecutive pairs and adding both exposed terms gives $4(\mathcal L F-v)$. Indeed, the two faces at each row exchange the arguments of $E_i$. Thus the two skew terms cancel, the horizontal changes count twice with coefficient two, and each vertical change counts once with coefficient four. For the remaining terms set $J(a,b)=\langle Pa,U b\rangle$. Then
$$
\langle Pa,N_i Pb\rangle=J(a,G_i b)-J(G_i a,b),
$$
by commutation of $P$ with $U$ and symmetry of $K_i,P$. The shifted differences have finite support. The two contributions of $N_i$ are equal. In left-to-right order the displayed differences telescope across the cuts. The initial cut contributes $J(e,f)=2v$ since $Pe=(1,\beta)$, the scalar step difference sums to $2k$ for each shift $k$, and the auxiliary difference sums to zero. The final cut has second argument $e$ and contributes zero. This proves the identity.

Thus bounding each $C$ and each exposed term by $\eta\ge0$ gives
$$
r=v+(W+1)\eta/4 .
$$
Bilinearity, or linearity at an end, reduces these tests to atoms and blanks.

## 4. A finite exact verifier

Translate the higher of two leaders to 0 and the other to $-d$. We can make the first row the lower one by swapping both rows and their exterior messages. At equal heights sort the bits the same way. For a single end translate its leader to zero.

### Why gaps above 27 introduce no new cases

In coordinates relative to its own leader, $H_i,Y_i,Z_i$ have support on both indices in $[-4,6]$. The cutoff commutator sees only levels crossing the step, and shifting the correction block by at most nine extends the support of $N_i$ to $[-12,14]$. A vertical move to relative position $x$ has difference supported in $[-3,\max(0,x)+5]$ on each index.

Keep exterior thresholds fixed relative to the higher row as $d$ varies. For $d\ge27$ the following facts imply exactly the same contact as at 27.

* On the lower face, the higher message vanishes below $-3$ and its convolution below $-12$. The nonvertical terms vanish because $-d+14<-12$. The old lower row acts as $\Pi$ on levels at least $-12$, with no matrix entries coupling them to the lower block. Filling a hole or moving the leader to an absolute level below $-17$ leaves this property unchanged. All these vertical differences therefore give zero.
* Remaining arrivals into the lower row occur at absolute levels from $-17$ to zero occupied in the higher row. Their multiplicities are independent of $d$. Each jump is at least two, so its new bit is one. On the relevant columns each difference is $\Pi$ minus the operator for that new state, independent of the old lower height.
* On the higher face no vertical arrival is possible from the lower row. To evaluate the other terms, the lower message is needed only at levels at least $-21$ (one convolution below $-12$). Here $-d+5\le -22$, so this message equals $\Pi P$ applied to the lower exterior on all such levels.

### Exterior thresholds

For $0\le d\le27$ the combined row supports are contained in $[-39,14]$ in absolute levels. Direct exterior reads use at most one convolution beyond this range. For $P G_j b$, the first convolution can extend the range by nine in both directions. The intervening $K_j$ either copies a scalar, vanishes, or reads its block within $[-30,5]$. The final convolution extends by at most nine again. Hence all exterior reads are in $[-57,32]$. This also covers an exposed end. The threshold $-58$ equals the blank on all reads, and 33 gives zero there. Testing every threshold from $-58$ to 33 with both signs suffices.

### Integer evaluation

`matrices` evaluates one oriented term, translating its target to zero and giving its neighbor a signed height. The exterior thresholds are always relative to the higher leader. Write $b'=G_j b$ or $e$ at an exposed end. In the code `p`, `b`, `bp` represent $D Pa,D^2 b',D^3 Pb'$. The horizontal and vertical differences and the commutator are symmetric. Transposing the skew terms changes their signs. Thus `left` and `right` represent
$$
D^3(2H_i+4V_{ij}-4Y_i-N_i)Pa,\qquad -4D^5 Z_i a .
$$
At an end $V_{ij}=0$. Dotting these arrays with `bp` and `b` respectively and adding gives scale $D^6$. The two orders are added after transposing the reverse table.

There are $3+27\cdot4=111$ row pairs, each with $184^2$ exterior pairs, and $2\cdot184$ exposed cases. The maximum of zero, all contact integers and all exposed integers divided by $D^6$ is the value $\eta$ used in `lower`. The exposed maximum including zero is zero and $\eta<7.46\cdot10^{-30}$. The caches reuse translated atoms, and two equal columns of integer reads give identical dot products. All finite tests and the final interval arithmetic use unbounded integers or exact fractions.

## 5. From a square to the full lattice

Here we use the shared-edge moment argument from [astandrik-12](https://github.com/astandrik/left-to-solve-biology/blob/a4a1e3d3669e5acc01351f36dc88705c0393cfa4/evidence/eden-fpp-time-constant-z2/astandrik-12/README.md), applied directly to square exits. For a nonempty finite family of sums of independent rate-one exponential weights, each weight appearing at most once per sum, their minimum $X$ satisfies
$$
\mathbb E e^{-sX}\le (1+s)^{-\mathbb E X}\quad(s>0).
$$
A derivation is given below.

For any simple path to $(mL,0)$ mark its first hit of the boundary of the square of radius $L$ about the origin. Repeat from the new mark. There are at least $m$ hits by the sup norm triangle inequality. Take the first $m$ segments. There are at most $(8L)^m$ lists of marks. For a fixed list take the minimum $X$ over all **simple prefixes** realizing that list with these first hits. Skip empty families. The family is finite since the union of those squares is finite. Each prefix uses each edge at most once across the entire list. Its cost dominates the sum of the restricted square distances, hence $\mathbb E X\ge m(L-B)/r$ even when squares overlap.

Loops can be erased and costs are nonnegative, so $T_{mL}$ dominates the minimum across lists. Jensen's inequality and the moment bound give
$$
\exp(-s\mathbb E T_{mL})\le (8L)^m(1+s)^{-m(L-B)/r}.
$$
The subadditive ergodic theorem gives $\lim_m\mathbb E T_{mL}/(mL)=\mu$ (stationary ergodic shifts, nonnegative costs, integrability by the straight path). Thus
$$
\mu\ge\frac{\log(1+s)}s\frac{1-B/L}{r}-\frac{\log(8L)}{sL}.
$$
Use $L=3\cdot10^{20}$, $B=33\cdot10^9$, $s=9\cdot10^{-10}$. The code checks $(B-20)^2\ge W\sigma^2$. Integrating $1/(1+t)\ge1-t$ gives $\log(1+s)/s\ge1-s/2$. The exponential series through degree four at 1 exceeds 2.7 and $2.7^{50}>8L$, so $\log(8L)<50$. With these rational relaxations the lower endpoint exceeds 0.4001336209.

### Moment inequality

Cap $X$ at a constant $H>0$ and call the result $Y$. With all but one weight $x$ fixed we can write $Y=b+\min(x,A)$ with $0\le A\le H$, since each alternative has slope zero or one and the cap is constant. This includes the case of an unused weight. Define $\operatorname{Ent}(f)=\mathbb E(f\log f)-(\mathbb E f)\log(\mathbb E f)$.

For $\lambda<0$, set $R=1-\lambda$, $y=e^{-RA}$, $M=1+(R-1)y$, $C=\lambda+R\log R$. In the one-variable calculation $f=e^{\lambda\min(x,A)}$ has mean $M/R$ and $I=\int_0^A x e^{-Rx}\,dx=(1-y-RAy)/R^2$. Direct substitution gives
$$
R(CI-\operatorname{Ent}(f))=
M\log M-yR\log R+(1-R+\log R)y\log y.
$$
As a function of $R$ holding $y$ fixed, the right side starts at zero at 1 and has derivative
$y[\log(M/R)+(1/R-1)\log y]\ge0$ by concavity of log, since $M/R=(1-1/R)y+1/R$. Hence the conditional entropy of $e^{\lambda Y}$ is at most $C$ times the conditional mean of $x e^{\lambda Y}\mathbf1_{x<A}$. This uses homogeneity to restore the factor $e^{\lambda b}$.

On $x<A$ every minimizing option uses that edge. At any realization the sum of the weights so charged is bounded by $Y$, including when the cap wins. Entropy tensorization over independent coordinates now gives
$$
\operatorname{Ent}(e^{\lambda Y})\le C\,\mathbb E[Y e^{\lambda Y}].
$$
For completeness, split off one independent coordinate. The entropy equals its mean conditional entropy plus the entropy of its conditional mean over the remaining variables. This last term is bounded by the mean of the remaining-variable entropies by convexity of the entropy functional (joint convexity of $a\log(a/b)$ in the value and mean). Iterate to obtain tensorization.

Put $g(\lambda)=\log\mathbb E e^{\lambda Y}$, differentiable by boundedness. We have $\lambda g'-g\le Cg'$. With $u=-\log R<0$ and $h(u)=g(1-e^{-u})$ this is $uh'\le h$. Thus $h(u)/u$ is nonincreasing and tends to $\mathbb E Y$ at zero. Multiplication by negative $u$ gives $h(u)\le u\mathbb E Y$. Let $H$ increase to infinity, using bounded convergence on the exponential and monotone convergence on the mean. One fixed competing sum has finite mean. Taking $\lambda=-s$ proves the inequality.

## 6. A moving window for the upper bound

For a slower growth process let the front column be $q$ and let $y$ be the row of the last advance (zero initially). In columns $q,q-1,q-2$ keep sites only within vertical distances $4,4,3$ respectively of $y$. Start with just the origin. Allow all arrows into unoccupied sites inside the window. Also allow each front site to advance horizontally to column $q+1$. On an advance recenter the new window vertically at the arrival row, shift it one column right and discard all old sites outside it. Keep every other occupied site and add the arrival. All other arrows are suppressed. The current front center is always occupied.

The retained set stays inside ordinary growth by the arrow coupling, including if a discarded site later reenters the window. Up to $n$ advances this needs only a finite rectangle with columns $-2$ through $n$ and vertical distance at most $R(n+1)$ from the origin, where $R$ is the largest radius.

### Enumerating states

In `band`, $W=2R+1$ denotes the window height. Bit $jW+r$ represents column $q-j$ and row $y+r-R$. The masks in `allow` specify each permitted column. On an advance from row index $r$ the old row index $a$ becomes $a+R-r$, which explains the two bit shifts before intersecting with the next column mask. The list `inside` contains all permitted nearest neighbors with no row wrap.

Vertical reflection preserves all moves, including recentering, so assigning the same index to a mask and its mirror preserves all transition counts to reflection classes. Iterate through the growing list of representatives until closed. Each occupied source contributes one move per eligible destination, even when several moves have the same successor. `internal` and `adv` are the two lists of successor indices. The resulting graph has 1,393,935 states.

### A drift certificate

Write $U_0=10^{12}$. The code constructs an integer vector $V$ and integer $c$ and checks separately in every state $b$ that
$$
d(b)V(b)+c\,a(b)-\sum_{b\to b'}V(b')\ge U_0 ,
$$
where $d$ counts all moves and $a$ counts advances. To choose $V$, start from zero and sweep 17 times, using current values for internal successors (one more occupied bit) and previous values for advancing successors. The update is the ceiling of $(U_0+\sum V(b'))/d(b)$. Take $c$ to be the largest last-sweep increase. Only the final displayed inequalities are needed. The result is $c=466107277551$.

The function $(cq-V(b))/U_0$ therefore has drift at least one. Until the $n$th advance the number of jumps is bounded deterministically, since a fixed front permits only finitely many internal additions. Summing the conditional one-jump inequalities gives expected time at most $(cn+\operatorname{osc} V)/U_0$. The oscillation is finite.

### Returning to the axis

At the $n$th advance discard all sites except the arrival, and repeat this block $k$ times in total. The Poisson arrows after each stopping time have fresh independent increments. By translation invariance the vertical displacements are independent with identical distribution. Each is centered by vertical symmetry and has absolute value at most $Rn$. These facts concern the actual growth process before identifying reflected states in the calculation. The expected absolute final displacement is at most $Rn\sqrt{k}$ by Cauchy-Schwarz. From there follow the vertical path to $(kn,0)$ using fresh arrows, at expected additional cost at most $Rn\sqrt{k}$. The entire comparison for fixed $k,n$ fits in a finite rectangle enlarged to vertical radius $R(kn+1)$. The coupled ordinary growth reaches the target no later. Hence
$$
\mathbb E T_{kn}\le k(cn+\operatorname{osc} V)/U_0+Rn\sqrt{k}.
$$
Divide by $kn$, let $k$ tend to infinity for fixed $n$, then let $n$ tend to infinity. This gives $\mu\le c/U_0<0.4661072776$.

## Provenance

The signed-label construction adapts the message and cancellation method of [s-d-h, PR 735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735) to an upper drift inequality for an accelerated process, with open ends, one possible hole per row and two channels. See also [mrcoven94, PR 709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709) and [PR 945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/945). The square comparison and moment argument build on [Anton Standrik, candidate 10260](https://github.com/astandrik/left-to-solve-biology/tree/a4a1e3d3669e5acc01351f36dc88705c0393cfa4/evidence/eden-fpp-time-constant-z2/astandrik-12) and our earlier candidate 10941. The moving window builds on the fixed strip of [brightburrow-1](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5/evidence/eden-fpp-time-constant-z2/brightburrow-1) and the block idea in PR 735.

Codex (GPT-6) developed this adaptation, searched for coefficients using NumPy, SciPy and HiGHS, and wrote the proof and standalone checker. The proposed result concerns bounds only and is subject to review of the mathematical argument.
