# Charging signed corrections to adjacent rows in axial Eden growth

Consider independent mean-one exponential passage times on the undirected nearest-neighbour edges of the square lattice. This certificate gives the proposed lower bound
$$ \mu(e_1)\ \ge\ 401470062427/1000000000000=0.401470062427. $$
The upper endpoint $503/1000$ is supplied by the [problem](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2). Only the lower endpoint is claimed as an improvement. The mathematical reduction is submitted for review.

Run `python -I -B run.py` with Python 3.12, NumPy 2.2.6 and assertions enabled. The script has no input files. It rebuilds the contact matrices, tests the finite inequalities in integer arithmetic and computes the final bound by fractions. Its last stdout line is the interval.

## Provenance and changes

The comparison process, four-mark insertion, join and skew, embedded TABLES, raw matrices, digit products, entropy estimate and path decomposition are inherited from [Anton Standrik with Codex, commit 6cac3d5](https://github.com/astandrik/left-to-solve-biology/tree/6cac3d5525e669652b13f929b71aed3f89c754cf/evidence/eden-fpp-time-constant-z2/astandrik-14), [PR #1220](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220), and our [first certificate, PR #1248](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1248). The first certificate gave $0.401437440303$. The current one gains $0.000032622124$.

The short initial segment, cosine bound and initial grouping for the search are due to [cornels-lab, commit 6d62267](https://github.com/cornels-lab/left-to-solve-biology/tree/6d622670f65eb71fbca64c2f304932c30d8a3234/evidence/eden-fpp-time-constant-z2/cornels-lab-1) (desk #17373, $0.401446509186$). We use the discarded-mass refinement and exit count of Tysxnj ([desk #17461](https://lefttosolve.com/api/desk/board?problem=eden-fpp-time-constant-z2&since=17460), conditional $0.401446575442$). The improvement over the latter figure is $0.000023486985$.

The new argument is in Sections 3 to 5. A geometric price has range $1/4$. A small signed correction makes every insertion increment nonnegative. Its cost is bounded by passing a signed upper estimate through as many as fourteen adjacent insertions. Entrywise bounds for discarded probabilities are included before rounding each matrix product. This requires a new comparison for the changes of the correction when reducing arbitrarily large gaps. Four nested height thresholds and a refined grouping allow the resulting price to pay for every tested contact. The older alpha array remains in the common data stream for compatibility. All new gains are recomputed. Numerical searches only suggested the integers and group labels. The certificate uses none of their floating-point estimates.

## 1. Finite comparison

Use $N=2T$ and $W=N+1$ rows indexed vertically from $-T$ to $T$ in the rectangle $[-10N,3T]\times[-T,T]$. Give the rows with vertical coordinate of absolute value at most $w$ initial height zero, and the rest initial height $-10N$. The source consists of all sites of the rectangle at or to the left of their row's initial height. Write $D(T,w,l)$ for the expected minimum passage time within the rectangle to $x\ge l$. We use $0<w<T$ and $0<l\le T$.

Each row $i=(h_i,m_i)$ has a leader and a mask in $\{0,1,2\}$. It owns the leader and all sites $x<h_i-m_i$. Count a site as reached if owned, or if $x\le h_i$ and every adjacent row present has leader at least $x$. Start with the stated heights and masks zero. All ownership and edges are restricted to the rectangle. The left endpoint of every row stays owned throughout. On a hit at $x>h_i$ set the row to $(x,\min(2,x-h_i-1))$. A hit of the missing site $h_i-1$ clears the mask. A hit at $h_i-2$ changes mask 2 to mask 1. Ownership is preserved, leaders never decrease, and the reached set includes the old reached set plus the hit. Stop when a leader reaches $l$.

For every nonempty subset of marked rows at a common height, some member has a neighbour outside the subset owning that height. To see the invariant, a newly marked leader was reached from a vertical donor. The old lower leader prevents that donor from being reached only by automatic filling. For a subset with other old members, their old witness cannot have been the row just raised to the common height. Repairs remove marks or preserve the height, and do not remove ownership.

Until stopping there is one forward horizontal arrow per row, to $i^+=(h_i+1,0)$. Charge the other arrows into $i$ to its neighbours $j$, with the following multiset $V_{ij}$.

* Include a jump to each $x>h_i$ owned by $j$. Automatic filling in $j$ cannot provide extra donors above $h_i$.
* For a positive mask and $h_i-h_j\ge2$ include three front repairs. When $m_i=2$ and the difference is at least three, replace those by two front and two rear repairs.

Indeed, an active gap has one low side. Support at the leader gives a high donor on the other side. A higher owner also owns the gap sites. At equal height a marked donor has its holes filled there, by the support invariant applied to the pair. Thus for one active gap the two horizontal neighbours and one vertical neighbour contribute. For two active gaps there is one horizontal and one vertical donor at each. When the difference is two the rear gap is already filled. The low side is unique, so the rule counts each bond once, including at ends. Multiplicities count the incident edges of the reached set.

For a reached set $A$ denote by $H_A$ its expected static distance to the target. If there are $b$ boundary edges then
$$
 bH_A=1+\sum_e H_{A\cup\{\mathrm{hit}_e\}}\ \ge\ 1+\sum_e H_{A(f^e)}.
$$
Here $f^e$ is the new word of rows. The equality is the exponential race from the reached set. The first waiting time has mean $1/b$, the winner is uniform, and losing clocks have independent fresh residual times. The inequality follows by adding sources. Write $\mathcal L F=\sum_e(F(f^e)-F(f))$. If $F\ge l$ at stopping, $F\le B_0$ at the start and $\mathcal L F\le r$ before stopping, induction on the number of unreached sites gives
$$D(T,w,l)\ge (l-B_0)/r.$$
Indeed $b(l-F)-\mathcal L F$ is the sum of the successor deficits. The induction only needs the inequality at states reachable by these rules.

## 2. Local identity for the potential

All laws below are auxiliary finite averages. A message is blank or an integer height with one of four marks. Each insertion $G_i$ maps an input to an ordinary probability law. Products of insertions act from right to left. A function of two laws is extended bilinearly, so the left and right averages are product averages.

Use $D=10^{26}$ and $D_g=2D^2$. A triple in G gives mass in units of $1/D_g$, height and mark. At leader zero the 295 lists encode three blank laws, 288 laws indexed by mask, input height $-11,\ldots,12$ and mark, and four free increments. Heights below this window use the blank law. Heights above it use the free increments translated by the input height. Translate to and from leader zero for other leaders. The tests ensure mean height cannot decrease on an ordinary input, output height is at least the leader minus two, and free steps have mean zero and magnitude at most nine. The tests also give mean absolute displacement at most one from the larger of the input and leader heights, and an output between 14 below and 9 above that larger height.

The join $I(a,b)$ is the height of a lone nonblank, zero on two blanks, and otherwise the larger height plus the table I correction divided by $D$. The correction uses second height minus first in $[-8,8]$, column $4s+t$ for marks $s,t$, and is zero elsewhere. Symmetry of the table and of the matrices in make_forms gives $I(a,G_i b)=I(G_i a,b)$. The matrix check at leader zero covers $[-46,65]$. Either argument at or below $-12$ is equivalent to a blank by the output floor and range eight. For two free inputs translate the lower one to 13. If they differ by at least 18 the larger height wins in expectation on either side. A central input against height above 65 is likewise separated.

Feed both ends of a word inwards from blanks. The potential $F$ is two plus the joined value at any cut. The identity makes this independent of the cut. At a terminal leader the outgoing height is at least $l-2$ and later insertions preserve this in expectation. The increment for replacing $i$ by $k$ between messages $a,b$ is the symmetric
$$\Delta_i^k(a,b)=I(a,G_k b)-I(a,G_i b).$$

Put $v=249075553320840493662526434/D$. The skew current $J$ equals $v$ for a blank followed by an ordinary message, zero for two blanks, and for ordinary inputs is specified by J in units $1/D^2$ at height differences 0 through 26. Above this use $v$, below zero use skew symmetry. The local skew $S_i$ is computed by make_skew in units $1/D^3$, with a common low slot through relative height $-12$ and zero above 13. Only skew symmetry, these cutoffs and the actual numerical checks are needed. Define
$$
\begin{aligned}
E_i(a,b)&=2\Delta_i^{i^+}(a,b)+S_i(a,b)-J(a,G_i b)-J(b,G_i a),\\
R_{ij}(a,b)&=\mathbb E_{t\sim G_j b}\left[E_i(a,t)+4\sum_{k\in V_{ij}}\Delta_i^k(a,t)\right],\\
C_{ij}(a,b)&=R_{ij}(a,b)+R_{ji}(b,a).
\end{aligned}
$$

Adding both orientations of a row cancels the skew and gives four times the horizontal increment plus twice the outgoing current minus twice the incoming current. The two end currents are $v,-v$. The vertical multisets already have factor four. Therefore
$$
4\mathcal L F=4v+E_\mathrm{left}+E_\mathrm{right}+\sum_\mathrm{pairs} C_{ij}.
$$
The free end of each end term has blank input. Each contact is averaged over the incoming laws just outside the central pair. In a contact the two mixed currents cancel by skew symmetry, which explains their omission in face.

## 3. A geometric price and a signed correction

The purpose of this section is to improve the price paid for the contacts, without changing the front process, the potential or the numerical row laws. The sign of one row's price increment can be wrong, even for an increasing price. We make every increment nonnegative by a signed correction. Our bound controls its *average after an adjacent insertion*.

Write $r=47/50$, $u(d)=r^{|d|}$, $M=1/4$, $K=2^{60}$, $A=2K$. Use the increasing price
$$f(d)=\frac M2[1+\operatorname{sgn}(d)(1-u(d))].$$
Let $p$ be the symmetric scalar walk in the first entry of the matrices in the table P, in units of $1/D$. The mark law $\nu_s$ at $k$ is the first difference of the smoothed scalar step, $(\operatorname{smooth}(0,s,3k)-\operatorname{smooth}(0,s,3k-3))/D$. All are checked probability laws on $[-9,9]$. For messages $a=(x,s), b=(y,t)$ average $f(y-x+k)$ over $k$ with law $(-\nu_s)*\nu_t*p$ to obtain $P(a,b)$. Here minus reflects a law. Convolve this law with another $p$ to get $Q(a,b)$ by the same formula. Each price plus its reversal equals $M$. A blank against an ordinary message has price $M$, in reverse order zero, and two blanks have price $M/2$.

For a row $i$ of leader $h$ and mask $m$ set
$$
 D_i(a,b)=P(a,G_i b)-Q(a,b),\qquad
 q_i(a,b)=u(x-h)c_m(y-h,t),\qquad
 W_i=D_i+q_i .
$$
The signed coefficients $c$ are ADJ in units $10^{-20}$, indexed by mask, relative height from $-12$ to 13 and mark, clamping outside that range. Negative entries occur only at height 6, with absolute value at most $10^{-8}$. Positive ones are at heights 8 through 12 and at most $5\cdot10^{-10}$. A blank on either side gives correction zero. All functions of input laws are extended by independent averaging over the two arguments. The recursive coefficient functions below use a single input. In particular $W_i$ can be evaluated on a random incoming pair even when its expected value is the only quantity used.

### 3.1. One insertion

The checker verifies
$$W_i(a,b)\ \ge\ u(x-h)\,\alpha_m(y-h,t)\ \ge\ 0 \tag{1}$$
for ordinary inputs. The nonnegative numbers $\alpha$ are recomputed from the new price. The test gives $\alpha\ge6/100$ in the lowest slot and $\alpha\ge7/1000$ in all negative slots. The top slot is zero.

For precision, move $h$ to zero and average first over the inserted output $(z,v)$. Form the signed measure
$$
 (-\nu_s)*p*\left(\sum_{z,v}(G_i b)(z,v)\,\delta_z*\nu_v-\delta_y*\nu_t*p\right).
$$
It has zero total mass. Its integral of $f(j-x)$ is $D_i(a,b)$. The constant part of $f$ cancels. The code uses integer weights with denominator $D_gD^3$ and odd prices with denominator $8\cdot50^{100}$. For each relative input height $-12$ through 13 the support lies in $[-49,49]$. Thus it suffices to divide $W_i$ by $u(x)$ and test $-50\le x\le50$. Further out this ratio is constant on each tail, by zero total mass and the geometric formula. The minimum over first marks at each $x$, rounded down in units $1/K$ and capped at two, gives the grid. Its row minimum gives $\alpha$. There are 126,048 inequalities. At height 13 the signed measure itself vanishes. Higher inputs translate this identity. Below $-12$ the insertion stays the same and $Q$ can only decrease. This also proves the inequality with the lowest slot when the second input is blank. A blank first input gives zero for ordinary second input and a nonnegative value otherwise.

We will use the following strengthened observation. If $y\le h-12$ we may apply (1) at **any** intermediate leader $h'$ with $y+12\le h'\le h$. Indeed the correction is zero and the output law for the higher leader is a right translate, increasing $P$.

### 3.2. The total cost of corrections

Index the word by $0,\ldots,N$. Let $A_{<k}$ be the message from the prefix of indices below $k$ and $B_{\ge k}$ the message from the suffix starting at $k$, clipping ranges to the word. Use the two oriented increments
$$
 R_i=W_i(A_{<i-1},B_{\ge i+1}),\qquad
 L_i=W_i(B_{\ge i+2},A_{<i}).
$$
These one-index terms are distinct from the two-index faces of Section 2. There is one skipped row on the side opposite the insertion. Set out-of-range increments to zero and define $S=\sum_i(R_i+L_i)$.

Replacing $W$ by $D$ in this sum gives exactly $M$. Indeed, set $\Psi_k=P(A_{<k-1},B_{\ge k})$. The uncorrected terms at $R_k$ and $L_{k-1}$ add to $\Psi_k-\Psi_{k+1}$ by complementarity of $Q$. Sum from 0 through $N+1$. The two extreme differences are zero, the missing terms are zero and the endpoint prices are $M$ and 0.

Put $p_*=14$, $\tau=3/100000$ and $\beta=10^{-18}$. The key bound, with $q(R_i)$ denoting the correction part of $R_i$, is
$$
 q(R_i)\le \beta+\tau\left(L_{i-1}+\sum_{t=1}^{p_*}R_{i+t}\right). \tag{2}
$$
It uses up to fourteen conditional averages before paying a constant. Retaining intermediate negative values is important. Truncating them all at zero would lose the cancellation.

**Finite recursion.** Translate the leader of $i$ to zero. Start with the function $c_0(y,s)=\max_m c_m(y,s)$ supported on $[6,H_0]$, where $H_0=12$. Every function $c_t$ here vanishes on blanks. For $t\ge1$ put
$$
 d_t=14t+\begin{cases}0&t\le2,\\ H_{t-3}+2&t\ge3.\end{cases}
$$
Given a row $J$ of leader $j\le H_{t-1}+2$ and mask $m$, and incoming message $b=(z,s)$, construct a common upper bound
$$
 \mathbb E\,c_{t-1}(G_J b)
 \le c_t(b)+\tau r^{d_t+|j|}\alpha_m(z-j,s). \tag{3}
$$
Use the lowest slot of $\alpha$ for blank. The notation on the left means the expectation on an output of the row. The functions must dominate the difference for **every** such row, including all its masks.

Here is the full enumeration in check_prices. Write $H=H_{t-1}$. An anchor $\max(j,z)$ below $-3$ gives output below 6, and one above $H+14$ gives output above $H$. In the former case $z<6$, and in the latter $z>H+14$ since $j\le H+2$. These inputs need zero only. For the remaining anchors enumerate the 312 profiles, skipping leaders above $H+2$. At relative input 13 or more the anchored law is free and $\alpha=0$, so the test at 13 covers all lower leaders. At relative input $-12$ the result covers **every** lower input with the same mark, as well as blank. The code propagates that bound to all such heights from 6 up to the representative and also checks it is nonpositive, as required on blank and below 6. All other relative inputs are exact. Use zero below 6, after checking every such residual is nonpositive. At each remaining height and mark take the maximum over the relevant tests.

In units $10^{-40}$ the expectation is rounded up. The coefficient of $\alpha$ is rounded down and the product is rounded down again. Thus every entry is an upper estimate. The last positive height is $H_t$, and entries above it may now be set to zero. The lists cover all heights from 6 through $H+14$. The computed cutoffs are $12,21,30,\ldots,138$ and are nondecreasing. The final supremum is at most $7303160286667712418267/10^{40}<\beta$ after 349,272 tests. The constants and all the successive tables are recomputed inside the certificate.

**From the recursion to a word.** If either initial message is blank the correction is zero. Otherwise condition on $a=(x,s)$ arriving from the prefix at $R_i$. Write $l$ for the leader at $i-1$ and $Y=B_{\ge i+1}$ for the incoming suffix message. We can couple the prefix and suffix averages by using independent insertion randomness. In all the terms used below the two arguments of a given $W$ come from disjoint segments.

If $l>x$, the two arguments at $L_{i-1}$ are exactly $Y,a$. A positive correction requires the height of $Y$ in $[8,12]$. Lower the leader $l$ to $\min(l,x+12)$ if needed, using the strengthened observation after (1). The second argument now has negative relative height and the leader is within 12 of $x$. Thus on this event $W_{i-1}(Y,a)\ge(7/1000)r^{24}u(x)$. The checker verifies $5\cdot10^{-10}\le\tau(7/1000)r^{24}$. Elsewhere the correction is nonpositive. This proves (2) in this case.

Suppose $l\le x$. Initially $q_i(a,Y)\le u(x)c_0(Y)$. At step $t$ set $J=i+t$ and use (3) on the suffix message entering $J$ from the right. If $J$ is missing, the residual is evaluated on blank and is zero. If its leader $j$ exceeds $H_{t-1}+2$, the output floor $j-2$ makes the residual zero, and we may stop. Otherwise (3) bounds the residual by the next one plus a term paid by $\tau R_{i+t}$, as we now show.

The prefix at $R_{i+t}$ has passed through precisely the $t$ rows $i-1,\ldots,i+t-2$ since $a$. Its height $x_t$ is at least $x-14t$. For $t=1,2$ the leaders met are at most $\max(x,0)$. For $t\ge3$ all additional leaders are at most $H_{t-3}+2$, since their own steps did not stop and the cutoffs increase. Each output is at most nine above its anchor. Consequently $|x_t|\le|x|+d_t$, giving
$$ u(x_t-j)\ge u(x)r^{d_t+|j|}. $$
Equation (1) on this prefix and the suffix entering $J$ therefore pays for the second term of (3) multiplied by $u(x)$. Integrate over the suffix, then iterate. The last residual is at most $\beta$ since $u(x)\le1$. The case split depends only on the prefix and fixed leaders. All the unused increments are nonnegative, so removing the conditioning proves (2) as stated.

Reflect the word for $L_i$. In the sum of (2) and its reflections each oriented payment occurs at most fourteen times in its own direction and once in the other direction. Therefore
$$ S\le\frac{M+2(N+1)\beta}{1-15\tau}. \tag{4}$$
The factor $N+1$ counts rows.

### 3.3. Allocation to contacts

For four consecutive rows $l,i,j,r'$ with outside inputs $a,b$, let $Y=G_l a$, $X=G_{r'} b$, $V=G_i Y$, $U=G_j X$. Put
$$
 \mathcal W=W_l(U,a)+W_i(X,Y)+W_j(b,V)
             +W_{r'}(V,b)+W_j(Y,X)+W_i(a,U).
$$
For a missing exterior omit its term and take the transmitted message blank. The corresponding uncorrected sum, by complementarity and cancellation, equals
$$ \mathcal A=P(a,G_iG_jG_{r'} b)+P(b,G_jG_iG_l a)-M. \tag{5}$$
In the full word, after averaging the exterior inputs, the terms displayed in order are $L_l,L_i,L_j,R_{r\prime},R_j,R_i$. Each nonnegative oriented term is therefore used by at most three contacts. Put
$$\lambda=871/(500\cdot4096),\qquad \xi=1/20000,\qquad
 e_0=2/2^{61}=1/K.$$
For each fixed pair of exterior inputs, with all displayed insertions averaged, Sections 4 and 5 give
$$ C_{ij}(Y,X)\le e_0+\lambda(1+\xi)\mathcal W. \tag{6}$$
Average over the incoming messages. The local identity from Section 2 and the end bound $\eta=76124/10^{10}$ now give the drift bound
$$ v_* = v+\frac{2\eta+Ne_0+3\lambda(1+\xi)(M+2(N+1)\beta)/(1-15\tau)}4 . \tag{7}$$

## 4. Reduction to finitely many contacts

We must justify both the reduction of the raw contact and the change in its payment. In this section $C$ means the two-row contact averaged on its exterior inputs. We will either have $C\le0$, or move to a tested case with $C_{\rm new}\ge C$ and $\mathcal W_{\rm new}\le(1+\xi)\mathcal W$. The signed terms require care even if the uncorrected price (5) stays fixed.

**Support and admissibility.** A present exterior next to $i$ is strong when dense or when its incoming height is at least its leader minus two. Otherwise the next row out could not own that leader, since it sends height at least its own leader minus two. Such a weak exterior needs ownership by $i$. In particular it cannot be the sole support for a marked central leader. Its leader cannot be higher than $i$'s, and at equality one can adjoin it to the set of marked rows in the support invariant. Thus a marked row not supported by its central neighbour needs a strong exterior owning the required height. If both central rows are marked with equal heights, at least one of the two exteriors must give that support. The two possible choices are covered by separate rectangles. Additional eligible inputs in the test only strengthen it.

**Blanks and missing rows.** It is sufficient to prove the bound for ordinary exterior inputs and present exterior rows. For a blank entering a fixed exterior send an ordinary height to minus infinity. Eventually the output is the blank-input law, the support condition is unchanged and the six corrected increments have the specified limits. For an absent exterior use a dense leader and a matching ordinary input tending to minus infinity. Its output is uniformly low, giving the low plateau below, and the next insertion eventually uses the blank-input law. In the added exterior term both prices tend to zero against the opposite central output and the coefficient is zero at relative height zero. Other occurrences of a low input converge to their blank versions because $u$ tends to zero and the correction vanishes at low second inputs. This works on both sides at once, since a central output stays bounded for fixed central data and fixed present inputs. These substitutes cannot supply any missing central support. Take limits after the inequalities for ordinary inputs.

**Exterior profiles first.** Let $x$ be the height of $a$ and $h_l$ the exterior leader. Write $z=\max(x,h_l)$ and $\delta=x-h_l$. For $\delta\ge13$ keep the input and take a dense leader $x-13$. This preserves the free law, can only add ownership, and leaves the exterior correction zero. For $\delta<-12$ raise $x$ to $x'=h_l-12$ with the same mark. This leaves both support and the output law unchanged. There are now $3\cdot26\cdot4=312$ profiles. The exterior output ranges from $z-14$ to $z+9$ and differs from the ordinary input by at most 21 after these replacements.

To see that the raise does not increase $\mathcal W$, use (5). The only correction that can change is $q_i(a,U)$, since $q_l(U,a)=0$ throughout. Fix $U$. A nonzero coefficient requires its height in $[h_i+6,h_i+12]$, so $G_i U$ has heights in $[h_i-2,h_i+21]$. The noise in $P$ is bounded by 27. A unit step in the decreasing first-height price at either endpoint $x_0=x,x'$ saves at least $(3/400)r^{48}u(x_0-h_i)$, directly from the formula for $f$. Use the first or the last step, choosing the larger bound, even if they are the same step. This dominates the change in correction, which is bounded by $10^{-8}$ times the larger of the two $u$ values. When the coefficient is zero use monotonicity alone. Apply the same argument on the right.

**Central gap.** Reflect and translate to $i=(-d,m), j=(0,n)$ with $d\ge0$, ordering masks for ties. For $d\ge16$ replace $i$ by $(-16,0)$. It owns every site previously owned by $i$ and cannot support the high leader. Every output at height at least 5 relative to its leader agrees, including its mark, with free translation, as tested by check_edges. Hence the changed low law differs only at heights at most $-12$. The high insertion treats these alike. In the other order a high output is at least $-2$, so the low insertion is free. Both orders of the two insertions, and thus the uncorrected price (5), are unchanged.

For the contact, cancel the mixed currents. The high terms use the same compositions, including after changing the high row to height 0 or 1, the same repairs and the same low slot of the skew. The low skew vanishes against a high output. Its horizontal replacement and jumps up to height $-15$ act freely there. From $-13$ upward the low jump always has mask 2. Only at $-14$ can the destination mask switch from 1 to 2, only for $d>16$, and only on the high output $-2$. The original contact minus the reduced one on raw inputs $a,b'$ is then
$$
4\sum_t (G_j b')(-2,t)\,\Delta_{(0,1)}^{(0,2)}(a+14,(12,t)).
$$
The shift preserves a blank. The 388 representative signs in check_edges are nonpositive. Lower inputs are equivalent to a blank and higher ones give zero by moving the cut to the free input. At $d=16$ there is no jump discrepancy. The direction of this inequality is essential. This leaves 144 central cases and 147 rectangles including the support choices.

**Correction at a large gap.** Denote the new low row by $i'$ and its output by $V'$. Fix $Y$ of height $y$ and write $B$ for the height of $b$. The laws of $V,V'$ agree above $-12$. Match their equal high parts. On the remaining mass $V$ has height at most $-12$ and $V'$ has height in $[-18,-12]$. The corrections at $l$ and in $W_j(Y,X)$ are unchanged. Both versions of $q_i(a,U)$ vanish as $U$ has height at least $-2$. The expectation of $q_j(b,V)$ is unchanged since it vanishes on the unmatched parts. Only two increases need bounds. We compare each to the **original** expected $W_j(b,V)$.

* Losing a negative $q_i(X,Y)$ requires $y=-d+6$. Gaining a positive $q_{i'}(X,Y)$ requires $-8\le y\le-4$. In either case $y>-d$ and $y\le-4$, so the mean absolute displacement bound of check_rows gives $\Pr(V_x\le-1)\ge3/4$ by Markov's inequality. Here $V_x$ denotes the output height. In the first case $-d-2\le V_x\le-d+16$. On the indicated event apply (1) with the high leader lowered to $\min(0,V_x+12)$ when necessary. This leader is within 28 of $-d$ and above $V_x$. Thus $W_j(b,V)\ge(7/1000)r^{28}u(B+d)$. In the second case use the actual high leader zero to obtain $(7/1000)u(B)$. Since $|X_x-B|\le21$, an upper bound for the increase as a multiple of the expected payment is
$$ \frac{10^{-8}r^{-49}+5\cdot10^{-10}r^{-37}}{(3/4)(7/1000)}. $$
The exponent 37 allows for 21 and the new gap 16.
* For $q_{r'}(V,b)$ consider only unmatched mass. A lost negative term has $B-h_{r'}=6$. At the auxiliary leader $V_x+12\le0$ the lowest slot in (1) gives $W_j(b,V)\ge(6/100)r^{12}u(V_x-B)$. A gained positive term has $8\le B-h_{r'}\le12$ and $|V'_x|\le18$. Use $W_j(b,V)\ge(6/100)u(B)$ at the actual leader. The corresponding upper multiple is
$$ \frac{10^{-8}r^{-19}+5\cdot10^{-10}r^{-30}}{6/100}. $$

The sum of these two rational coefficients is below $\xi$, as checked in check_prices. The estimates apply also to zero unmatched mass, without dividing by any random payment. Nonnegativity of the six terms gives the desired factor $1+\xi$. A weak left exterior formerly owned by the low central row is still owned by its replacement. The high row still has the same exterior support requirement.

**Plateaux.** A raw argument next to $i$ at height $\le h_i-29$ gives the blank value. Indeed, insertions at $i$ and its replacements output at least $h_i-2$, the join returns their height, the current saturates and the other orientation sees the blank law. At height $\ge31$ each insertion involved in the increments acts freely on this input. The increments therefore vanish by the cut identity, as does the skew. To cancel the two current terms in $E_i$ use $J((x,s),t)=-v$ for $x\ge31$ and $t$ of height at most $h_i+4$. The other input's insertion can thus be replaced by the free law, using the output identity from relative height 5 and equal total masses. Free-law current cancellation is checked for differences 0 through 35 and follows by saturation beyond this. The ordinary-blank case uses the opposite two saturated values. This argument is before the mixed-current cancellation. A raw input at 40 or higher stays at or above 31 even through one free step, so the whole contact vanishes.

**Exterior anchors last.** If either anchor is at least 54 the output is at least 40, so the contact vanishes by the upper plateau. Otherwise, if $z<h_i-38$ take a dense exterior with both leader and input at $h_i-38$, retaining the mark. Make the reflected change on the right whenever needed. This retains the low plateau, including the blank law after the first central insertion. No required support comes from such low exteriors. In (5) the three-insertion laws are therefore unchanged, and each changed input increases by at least one. At a raised endpoint the new input is at least $-54$ and at most $-38$, the opposite final output lies in $[-18,80]$ by the three steps from an anchor at most 53, and the price noise is bounded by 27. The last step alone saves at least $(3/400)r^{161}$, which exceeds $12\cdot 10^{-8}$, the maximum possible change across all six corrections. Thus no additional factor is needed. The remaining anchors are $h_i-38\le z\le53$ on the left and $-38\le z'\le53$ on the right.

At a free end of the word the analogous end expression is constant through relative height $-29$ and zero from 31. For exterior anchors $-37,\ldots,44$ all masks and profiles are tested, including unnecessary ones. A still lower neighbour cannot support a marked end. Only a dense end needs the double-blank test. The resulting 76,752 averaged end tests and the double-blank test verify the stated $\eta$.

## 5. Integer checks of the reduced cases

**Constructing the matrix.** The join and current matrices use units $1/(D_gD)$ and $1/(D_gD^2)$ respectively. After removing the cancelling mixed current, a directed face has units $1/(2D^4)$. Averaging on the neighbouring insertion and adding both faces in raw yields integer numerators $c$ with denominator $4D^6$. These operations use arbitrary precision. Let $p=\lfloor2^{661}/(4D^6)\rfloor$. The matrix used thereafter is
$$ Z=\left\lceil\frac{c(p+\mathbf1_{c>0})}{2^{600}}\right\rceil .$$
By the choice of rounding direction, $Z\ge Ac/(4D^6)$ entrywise. The program checks $|c|<2^{580}$ and $|Z|\le A$.

**Entrywise discarded mass.** We use the upward quantization of discarded probability suggested by Tysxnj (desk #17461), inside each projection. This lets the proof account for the position of each discarded fraction before the projection is rounded. Write $L^\circ=L+l$ and $R^\circ=R+r_0$ for the two true exterior laws in units $1/K$. The integer parts $L,R$ are taken entrywise. Each true row sums to $K$. In a profile of 96 entries let $U_j=\lceil 2^{16}l_j\rceil$, and similarly on the right. For any column $y$ with $y_j\le 2K$ write $p_j=\lceil 2^{-25}\max(0,y_j)\rceil$. Then
$$ L^\circ y\le Ly+2^9\sum_j U_jp_j. \tag{8} $$
The second product uses only the 96 probability coordinates. Its unscaled sum is nonnegative and at most $96\cdot2^{16}\cdot2^{36}<2^{63}$. The same estimate holds for $R^\circ$. In particular negative coordinates cannot create a positive loss bigger than this allowance. Use the same bound on the actual column in each call to project, including after grouping.

**Four height thresholds.** All heights here refer to the frame of the higher central leader. For $k=0,1,2,3$ use $t_k=-\infty,1,7,12$ respectively, and $H_k(a)=u(x)\mathbf1_{x\ge t_k}$ for the height $x$ of $a$. The first threshold is implemented as $-200$ on the finite range in use. For a row $i$ of leader $h$ and a fixed second input $b$ let $E_b(j)$ denote its integer grid from Section 3, with clamped relative second input, first relative height $j$ clamped into $[-50,50]$, and mask understood. Form
$$
 b_k=\min\left(K,\min_{x\ge t_k}\left\lfloor E_b(x-h)r^{|x-h|-|x|}\right\rfloor\right),
 \qquad g_{i,k}(b)=(b_k-b_{k-1})/K,
$$
where $b_{-1}=0$. For leaders $-67$ through 53 it suffices to test $-130\le x\le130$, since both the clamped index and the exponent are constant on each remaining tail. The minima are nondecreasing. Telescoping the differences at the actual first height gives
$$ W_i(a,b)\ge\sum_k H_k(a)g_{i,k}(b). $$
For each $k$ write, omitting the subscript,
$$ U_L=g_l(a)+\mathbb E g_i(Y)+\mathbb E g_j(V),\qquad
 H_L=\min(H(a),\mathbb E H(Y),\mathbb E H(V)). $$
Define the right quantities by reflection. Opposite sides are independent at each multiplication. Applying the preceding inequality to the six terms gives
$$ \mathcal W\ge\sum_k(H_L U_R+U_L H_R)_k. \tag{9} $$

Both height and gain approximations are made from below. The checker floors $K H$, uses rounded-down insertion probabilities and divides down by $K$ after each average. Let $h'$ be the minimum of the three height estimates. For the gains let $s'$ be the sum of the direct term and the two nested averages in these units. Use
$$
 H_L^*=\lfloor h'/64\rfloor\le K H_L/64,\qquad
 U_L^*=\lfloor871s'/16000\rfloor\le64 A\lambda U_L .
$$
The factors 64 cancel in a cross product. Division with remainder by 16000 before multiplication by 871 gives the exact floor without overflow even for $s'\le3K$. The same bounds hold on the right. The first output ranges from $-68$ to 62. The next step uses the actual output height.

**Grouping.** Each of the 4,953,312 labels is an unsigned little-endian 16-bit grouping hint. In each rectangle compute an upper column $p_R\ge Z(R^\circ)^\top/K$ by (8) and a ceiling. When sharing a column product the code checks equality of both the integer row and the discarded-mass vector. Each input retains its own credits. Group zero must have all entries at most $e=2$. For each other group take the coordinatewise maximum $h$ of $p_R-e$ and the separate minima $u'_k,v'_k$ of $U^*_{R,k},H^*_{R,k}$. Test
$$ L^\circ h-\sum_k(H_{L,k}^*u'_k+U_{L,k}^*v'_k)\le0 $$
by applying (8) to the probability coordinates of this product. The test includes eight exact credit coordinates. It checks that the ceiling of the upper dot product divided by $K$ is nonpositive. Missing high entries are padded by zero, an upper bound for $0-e$. Hence
$$
 AK^2 C\le L^\circ Z(R^\circ)^\top
 \le K^2 e + K\sum_k(H_L^* U_R^*+U_L^* H_R^*)_k.
$$
Together with (9) this proves $C\le e_0+\lambda\mathcal W$ on all reduced cases. Section 4 gives (6) on the original cases. There are 25,036 nonzero groups, 621,555,580 left tests, 704,694,160 right coordinates and 18,411,168 credit entries, in all 1,344,660,908.

**Machine integers.** The routine project uses the checked signed-integer multiplication scheme of #1220. For each dot product of length at most 104 the first row has entries in $[0,K]$ and sum at most $3K$. The high-digit test precedes summation, giving a preliminary sum bound $3K+104\cdot2^{40}<2^{63}$. Entries on the other side lie in $[-2K-1024,2K]$. Split both arguments into three base-$b$ digits, $b=2^{20}$, with a signed high digit. The product polynomial has degrees 0 to 4. Evaluate at $0,1,-1,2$ and take the leading coefficient directly. Each coefficient has magnitude at most $3\cdot104 b(2b+1)<2^{50}$, also bounding partial sums in absolute-value arithmetic. The evaluation and interpolation intermediates fit within $2^{57}$, and divisions in interpolation are exact. Three floor shifts starting from the constant term minus one, with the addition explained below, compute the carry for the ceiling after division by $b^3=K$. For the leading term $|b v_4|\le3b^2(2b+1)$ by the high-digit check. Even adding $2^{57}$ for the remaining terms stays below $2^{63}$. Only this integer ceiling is used for the sign.

For clarity, in the first carry the upper correction $2^9 m$ from (8) is included by adding $(m\bmod 2048)2^9$ before shifting and $\lfloor m/2048\rfloor$ afterwards. This never forms the full large product in a machine integer. It adds less than $2^{48}$ after that shift. The stated intermediate bounds still apply. The final sign therefore includes the discarded fractions from the first 96 coordinates.

## 6. Initial cost for a short source

Start each recessed segment from its outer blank. Its first output is at most $-10N+4$, and subsequent outputs are at most the maximum of this bound and the preceding height plus nine. For the $N$ below they remain below $-12$ even over $N$ steps. Hence the first central insertion treats this input as blank. At the other end of the central block the join returns exactly the central height since this height is at least $-2$ and the other input is below $-12$. This is the short-source construction of cornels-lab. Consequently the initial potential is two plus the expected terminal height of just $2w+1$ dense zero rows.

Write $H_j$ for the random height after $j$ dense zero-leader insertions from blank and $X_j=(H_j-9)_+$. In particular $X_1=0$. For $j\ge1$ the law of $X_{j+1}$ is that of $(H_j+Z-9)_+$ with $Z$ independent of law $p$. Indeed check_flat compares two successive insertions to one insertion followed by $p$ at all final heights above 9. Inputs through $-12$ give the same law as blank. From 22 both insertions are free and the entire identity translates. This comparison averages over the intermediate marks.

For any even convex function $g$, both $g$ and the function $x\mapsto\mathbb E g(x+Z)$ are even convex and increasing on the nonnegative half-line in the weak sense. Since $(H_j+Z-9)_+\le|X_j+Z|$, iterate the comparison with $g(x)=|x|$. This yields $\mathbb E X_{k+1}\le\mathbb E|S_k|$ for $k=2w$ independent steps with sum $S_k$.

Let $\sigma^2=\mathbb E Z^2$ and $\phi(t)=\mathbb E\cos(tZ)$. The integral of $(1-\cos tx)/t^2$ on the positive half-line is $\pi|x|/2$, by integration by parts and the Dirichlet integral (equivalently use exponential damping). Apply Tonelli and use even $k$ with $\phi(t)\ge1-\sigma^2t^2/2$. Setting $u=\sigma t/\sqrt2$ gives
$$
\begin{aligned}
 \mathbb E |S_k| &=\frac2\pi\int_0^\infty\frac{1-\phi(t)^k}{t^2}\,dt\\
 &\le\frac{\sqrt2\sigma}\pi\int_0^\infty\frac{1-(1-u^2)_+^k}{u^2}\,du\\
 &=\sqrt{2/\pi}\,\sigma\frac{\Gamma(k+1)}{\Gamma(k+1/2)}
 \le\sqrt{(2\sigma^2/\pi)(k+1/2)}.
\end{aligned}
$$
Indeed integration by parts gives $2k\int_0^1(1-u^2)^{k-1}du$ for the last integral. Evaluate it by the beta integral and apply Cauchy–Schwarz to $\Gamma(k+1)^2\le\Gamma(k+1/2)\Gamma(k+3/2)$. Thus the initial cost is at most eleven plus the last square root. Using the alternating series in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ gives $\pi>3.1415926$. The checker computes the variance exactly and compares squares with positive sides.

## 7. Passing to the lattice without assuming independent boxes

Use $R=1016523000000$, $a=23558986$, $T=5R$, $p_0=R+a$, $X=T-p_0$, $Y=T-R$, $N=2T$. Then $W=N+1$. Use $w=R$ for horizontal marks with initial bound $B_X=1506621$ and $w=p_0$ for vertical marks with $B_Y=1506639$. The corresponding means $D(T,R,X)$ and $D(T,p_0,Y)$ are at least $(X-B_X)/v_*$ and $(Y-B_Y)/v_*$ by Sections 1 to 6. Let $T_n$ be the unrestricted passage time to $(n,0)$.

**Moment estimate.** For the infimum $B$ of costs of a deterministic nonempty countable collection of finite edge sets,
$$\mathbb E e^{-sB}\le e^{-\log(1+s)\mathbb E B},\qquad s>0. \tag{10}$$
Here is a derivation. First use a finite collection with an extra constant cap, and denote its minimum by $Y'$. Holding all but one edge cost $x$ fixed, its dependence is $c_0+\min(x,a')$, $a'\ge0$, since each option uses the edge at most once. For $v<0$ set $r'=1-v$, $y=e^{-r'a'}$, $m=1-y+yr'$, $C=v+r'\log r'$, $g=e^{v\min(x,a')}$. With $\operatorname{Ent}(g)=\mathbb E[g\log g]-\mathbb Eg\log\mathbb Eg$, integration gives
$$\mathbb E g=m/r',\qquad I=\int_0^{a'} x e^{-r'x}dx=(1-y-r'a'y)/(r')^2.$$
The expression $r'(CI-\operatorname{Ent}(g))$ equals
$$m\log m-yr'\log r'+(1-r'+\log r')y\log y.$$
At fixed $y$ it vanishes at $r'=1$ and has derivative $y[\log(m/r')+(1/r'-1)\log y]\ge0$ for $r'\ge1$ by concavity at $m/r'=y(1-1/r')+1/r'$. This proves the required conditional entropy inequality.

Multiply by $e^{vc_0}$ and sum the conditional inequalities by entropy tensorization. Tensorization follows by iteration of the two-variable entropy identity and convexity of the entropy functional (log-sum inequality). Each edge with $x<a'$ lies in every minimizing option, so the sum of $x\mathbf1_{x<a'}$ is at most $Y'$. Writing $g_0(v)=\log\mathbb E e^{vY'}$ gives $vg_0'-g_0\le Cg_0'$. For $h(u)=g_0(1-e^{-u})$ this is $uh'(u)\le h(u)$ on $u<0$. Hence $h(u)/u\ge h'(0)=\mathbb E Y'$ and $h(u)\le u\mathbb E Y'$. Set $u=-\log(1+s)$. Remove the cap and increase the family by dominated convergence, using the first edge-set cost as an integrable bound on the minima. This proves (10).

**Marked paths.** Restrict to simple paths to $(kX,0)$ by loop erasure. Begin with centre $(-p_0,0)$. At a stage the current point relative to the centre lies in $[-p_0,p_0]\times[-R,R]$. Stop if the target's horizontal coordinate is at most the centre's plus $T$, or after $2k$ marks. Otherwise follow the path to the first boundary hit of the square of radius $T$ about the centre. Record the side and the nearest tangential coordinate $b'\in\{-4R,-2R,0,2R,4R\}$, breaking ties deterministically. For east or west move the centre by $(\pm X,b')$, and for north or south by $(\operatorname{clip}(b',-X,X),\pm Y)$. The error in the tangential coordinate is at most $R$ before clipping and the extra displacement is at most $a$. This preserves the start condition.

Rotate or reflect each exit direction to the east, putting the old centre at $(-p_0,0)$ for a horizontal exit and $(-R,0)$ for a vertical exit. The actual start of this piece then lies in $[-2p_0,0]\times[-R,R]$ or $[-2R,0]\times[-p_0,p_0]$, respectively. It is in the appropriate short source. The whole piece stays within $[-10N,3T]\times[-T,T]$ and reaches column $X$ or $Y$, respectively. For a fixed list of marks these transformations are deterministic. Each path dominates the sum of those crossing costs on its original field since the successive pieces use disjoint segments of the path. The same pointwise inequality holds on taking the infimum over the list's paths, even for overlapping rectangles. Thus the mean of this infimum is at least the sum of the relevant short-source means.

Let $D_j$ be the corresponding mean and $d_j$ the horizontal centre displacement for mark $j$. Write $\ell=\log(1+s)$, $A(t)=\sum_{j=1}^{20}e^{td_j-\ell D_j}$. On early stopping the total displacement is at least $(k-1)X$. Apply (10) to each nonempty list family. By Jensen, summing the exponential bounds, using the tilt on short lists and no tilt on lists of length $2k$, gives
$$
e^{-s\mathbb E T_{kX}}\le e^{-\theta(k-1)X}\sum_{i=0}^{2k-1} A(\theta)^i + A(0)^{2k}.
$$

**Final comparison.** Use $s=1/712216$, $c=1.609438595763$, $b_0=13.28$. The first three terms of $2\sum_{i\ge0}z^{2i+1}/(2i+1)$ at $z=s/(2+s)$ give a rational lower estimate $q$ of $\ell$. Compute
$$
 L=10^{-12}\left\lfloor10^{12}\frac{\min\{q(X-B_X)/v_*-c,\ q(Y-B_Y)/v_*-c-b_0\}}{sX}\right\rfloor.
$$
The result is $401470062427/10^{12}$. Put $\theta=sL$. The two passage costs times $\ell$ exceed or equal $\theta X+c$ and $\theta X+c+b_0$. The five east marks have shift $X$, two vertical marks have shift $X$ after clipping, and the thirteen remaining shifts are at most $2R$. The code checks $\theta(X-2R)\ge40$ and $e^c>5+2e^{-b_0}+13e^{-40}$ by lower Taylor polynomials through degree 50 on all three positive arguments. Thus $A(\theta)\le1$. Also $\theta X\ge40$ gives $A(0)\le20e^{-\theta X-c}\le e^{-\theta X/2}$. The list bound is therefore at most $2k e^{-\theta(k-1)X}+e^{-k\theta X}$. Taking logarithms, dividing by $skX$ and passing to the limit gives $\mu(e_1)\ge L$. The subadditive ergodic theorem identifies the limit of the axial means with the almost sure constant by translation ergodicity and integrability of the straight path.

## Review and scope

The comparison uses the supplied upper bound from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266) only for the other endpoint. The new lower bound is a computer-assisted argument by mellon6767 with Codex, subject to independent review. No formal verification of the new proof is claimed. Two rejection tests are to raise the lower claim alone by $10^{-12}$ in the repository's interval comparison, or to set all 40 nonzero correction coefficients to zero in a disposable copy and repeat the nonnegativity test. The signed recursion in (2) and (3) and the comparison of the six corrections in Section 4 are particularly important for review.
