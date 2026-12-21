# A localized price certificate for the axial Eden time constant

For independent mean-one exponential edge weights on the undirected nearest-neighbour square lattice, the claim is

$$
\mu(e_1) \ge 401437440303 / 10^{12}.
$$

The improvement over [PR #1220](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220) is $7171517/10^{12}$. Only the lower endpoint is new. The other endpoint is the upper bound $503/1000$ supplied by the [problem](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2). This is a certificate for a bound, with the mathematical argument subject to independent review.

Run `python -I run.py` with Python 3.12, NumPy 2.2.6 and assertions enabled. There are no input files. The last line on stdout is the interval. The code recomputes the contact matrices and all inequalities with integers. It uses fractions for the passage to the infinite lattice.

## What changed

This builds directly on Anton Standrik's [four-mark proof and checker, commit 6cac3d5](https://github.com/astandrik/left-to-solve-biology/tree/6cac3d5525e669652b13f929b71aed3f89c754cf/evidence/eden-fpp-time-constant-z2/astandrik-14), developed with Codex and reviewed on the desk in #15553 and #15756. In particular the compressed TABLES, row comparison, joining and current identities, skew, arithmetic of raw contacts and integer projection, flat-wall argument and the twenty exit marks are inherited. The first stream has the same numerical tables. I retain the old gain numerators but change their height weights and how they are paid for. The second stream is a refinement of the right grouping in that commit.

The key observation is that payment for a contact can be localized *after* putting the two central rows at a common origin. The global quantity that telescopes need only depend on height differences. The local weights used to lower-bound its increments may have compact support, even though the walk has unbounded width and the heights are unbounded. I use a second taper after height 26, cut off at 72, and replace a uniform displacement estimate by a minimum of three separately computed expectations. This permits a different price with range $M=0.81112399252099926326$ in place of one. A decrease in range reduces the boundary contribution. It does not multiply the local additive error. The latter must be charged separately.

I searched for the increments of the price by linear programming and used floating point to suggest group splits. Neither search is run or trusted by the certificate. All increments are supplied as integers. The 147 groupings now have 12,192 nonzero classes. The candidate also tightens the end estimate.

## 1. Finite comparison

Write $D(T,l)$ for the expected distance inside $[-T,3T]\times[-T,T]$ from the union of columns $x\le0$ to $x\ge l$. Only $0<l\le T$ will be used. There are $W=N+1=2T+1$ rows. Here is the finite comparison underlying the four-mark method.

Each row $i=(h_i,m_i)$ has a leader and a mask in $\{0,1,2\}$. It owns the leader and all sites $x<h_i-m_i$. Count a site as reached if owned, or if $x\le h_i$ and every adjacent row present has leader at least $x$. Start with all rows $(0,0)$. On a hit at $x>h_i$ set the row to $(x,\min(2,x-h_i-1))$. A hit of the missing site $h_i-1$ clears the mask. A hit at $h_i-2$ changes mask 2 to mask 1. Ownership is preserved, leaders never decrease, and the reached set includes the old reached set plus the hit. Stop when a leader reaches $l$.

For every nonempty subset of marked rows at a common height, some member has a neighbour outside the subset owning that height. To see the invariant, a newly marked leader was reached from a vertical donor. The old lower leader prevents that donor from being reached only by automatic filling. For a subset with other old members, their old witness cannot have been the row just raised to the common height. Repairs remove marks or preserve the height, and do not remove ownership.

There is one forward horizontal arrow per row, to $i^+=(h_i+1,0)$. Charge the other arrows into $i$ to its neighbours $j$, with multiset $V_{ij}$ as follows.

* Include a jump to each $x>h_i$ owned by $j$. Automatic filling in $j$ cannot provide extra donors above $h_i$.
* For a positive mask and $h_i-h_j\ge2$ include three front repairs. When $m_i=2$ and the difference is at least three, replace those by two front and two rear repairs.

Indeed, an active gap has one low side. Support at the leader gives a high donor on the other side. A higher owner also owns the gap sites. At equal height a marked donor has its holes filled there, by the support invariant applied to the pair. Thus for one active gap the two horizontal neighbours and one vertical neighbour contribute. For two active gaps there is one horizontal and one vertical donor at each. When the difference is two the rear gap is already filled. The low side is unique, so the rule counts each bond once, including at ends. These are multisets of replacements, not rates conditional on a chosen path.

For a reached set $A$ denote by $H_A$ its expected static distance to the target. If there are $b$ boundary edges then
$$
 bH_A=1+\sum_e H_{A\cup\{\mathrm{hit}_e\}}\ \ge\ 1+\sum_e H_{A(f^e)}.
$$
Here $f^e$ is the new word of rows. The equality is the exponential race from the reached set. The first waiting time has mean $1/b$, the winner is uniform, and losing clocks have independent fresh residual times. The inequality follows by adding sources. Write $\mathcal L F=\sum_e(F(f^e)-F(f))$. If $F\ge l$ at stopping, $F\le B_0$ at the start and $\mathcal L F\le r$ before stopping, induction on the number of unreached sites gives
$$D(T,l)\ge (l-B_0)/r.$$
Indeed $b(l-F)-\mathcal L F$ is the sum of the successor deficits. The induction only needs the inequality at states reachable by these rules.

## 2. Local identity for the potential

All laws below are auxiliary finite averages. A message is blank or an integer height with one of four marks. Each insertion $G_i$ maps an input to an ordinary probability law. Products of insertions act from right to left. A function of two laws is extended bilinearly, so the left and right averages are product averages.

Use $D=10^{26}$ and $D_g=2D^2$. A triple in G gives mass in units of $1/D_g$, height and mark. At leader zero the 295 lists encode three blank laws, 288 laws indexed by mask, input height $-11,\ldots,12$ and mark, and four free increments. Heights below this window use the blank law. Heights above it use the free increments translated by the input height. Translate to and from leader zero for other leaders. The tests ensure mean height cannot decrease on an ordinary input, output height is at least the leader minus two, and free steps have mean zero and magnitude at most nine.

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


## 3. Localized complementary prices

Write $\rho=197/200$, $\sigma=17/20$, $\lambda=19/(20\cdot4096)$, $\beta=4001/10^{15}$, $\eta=76124/10^{10}$. The new price has mass $M=81112399252099926326/10^{20}$. The first 218 integers in COEFS divided by $10^{20}$ are $c_1,\ldots,c_{218}$ and the last gives $c_*$. They are nonnegative and sum to $M$. Define the increasing (weakly) profile
$$
 f(0)=M/2,\qquad
 f(k)=
 \begin{cases}
 (M+\sum_{j=1}^k c_j)/2&1\le k\le218,\\
 M-c_*\rho^{k-218}/2 & k>218,
 \end{cases}
 \qquad f(-k)=M-f(k).
$$

Let $p$ be the scalar-to-scalar column of the stencil P, and $\nu_s$ the first differences of the smoothed scalar step at mark $s$, in each case divided by $D$. The program checks that they are probability laws supported on $[-9,9]$, with $p$ symmetric. In the following convolution a minus on a law means reflection. For $a=(x,s)$, $b=(y,t)$, average $f(y-x+k)$ over $k$ of law $(-\nu_s)*\nu_t*p$ for $P(a,b)$, and over that law convolved with another $p$ for $Q(a,b)$. Thus $P(a,b)+P(b,a)=M$, and likewise for $Q$. A blank first argument against an ordinary second gives $M$, a blank second gives zero, and two blanks give $M/2$.

For a central pair work in coordinates with higher leader zero. Define
$$
 w(k)=\mathbf1_{\{|k|\le72\}}\rho^{|k|}\sigma^{(|k|-26)_+},\qquad
 b(k)=\mathbf1_{\{k\le144\}}\rho^k\sigma^{(k-52)_+}\quad(k\ge0).
$$
Use $H((x,s))=w(x)$ and $g_i((y,t))=w(h_i)\alpha_{m_i}(y-h_i,t)$, both zero on blanks. The table alpha is in units of $1/K$, $K=2^{60}$. Clamp heights below $-12$ to $-12$ and use zero from 13 up. The triangle inequality and
$(|x|-26)_++(|h|-26)_+\ge (|x-h|-52)_+$
give $w(x)w(h)\le b(|x-h|)$. If $|x-h|>144$ at least one factor vanishes. The cuts affect only these lower estimates for credits. They do not truncate the price itself.

**The one-row test.** At leader zero, check_prices certifies
$$
 Q(a,b')+ b(|x|)\alpha_m(y,t) \le P(a,G_{(0,m)} b')+\beta,
 \quad a=(x,s),\quad b'=(y,t).
$$
It rounds $b(|x|)$ **up** in units of $10^{-21}$. All price entries use the exact common denominator $2\cdot200^{98}\cdot10^{20}D^4$ before averaging over the inserted row. The 667,680 checks use all $|x|\le267$, $-12\le y\le13$, marks and masks. For $|x|=267$ the argument of $f$ in either price has magnitude at least $267-22-27=267-13-36=218$. From there the difference of the two prices scales by $\rho$ per outward step because all terms are on the same tail and total masses match. The gain is zero there. The largest magnitude needed on the finite test is $316=218+98$. For $y<-12$ the insertion and gain do not change and $Q$ can only decrease. For $y>13$ translate both inputs down to relative height 13, using the free law and zero gain. Translation to leader $h_i$ and the product inequality above therefore imply
$$
 Q(a,b')+H(a)g_i(b')\le P(a,G_i b')+\beta. \tag{1}
$$
The blank cases follow from the definitions. This derivation does not require $H$ to be translation invariant. Only $P,Q$ are used across different coordinate systems.

**Payment on a word.** Take consecutive rows $l,i,j,r$ and inputs $a,b'$ outside $l,r$. An absent exterior acts as identity on a blank. The allowance is
$$\mathcal A=P(a,G_iG_jG_r b')+P(b',G_jG_iG_l a)-M.$$
For two present exteriors put
$$
 U_L=g_l(a)+(G_l a)[g_i]+(G_iG_l a)[g_j],\qquad
 H_L=\min\{H(a),(G_l a)[H],(G_iG_l a)[H]\}.
$$
Use reflected definitions on the right. Brackets mean expectation. Two uses of (1) and complementarity give
$$P(a,G_i t)-P(G_l a,t)\ge H(a)g_i(t)+H(t)g_l(a)-2\beta.$$
Take $t\sim G_jG_r b'$ and add the reflected inequality. For $x'\sim G_l a$ and $y'\sim G_r b'$ two more applications give
$$P(x',G_j y')+P(y',G_i x')-M\ge H(x')g_j(y')+H(y')g_i(x')-2\beta.$$
All six gains are nonnegative. Independence of the auxiliary averages on opposite sides now yields
$$\mathcal A\ge H_L U_R + U_L H_R - 6\beta. \tag{2}$$
In particular $\mathcal A\ge-6\beta$, also for missing exteriors, where a blank term supplies $M$.

Number rows from 0 to $N$. Denote by $A_{<k},B_{\ge k}$ the messages from the prefix and suffix indicated, with ranges clipped to the word. Set $\Psi_k=P(A_{<k-1},B_{\ge k})$. The averaged allowance at the pair $k,k+1$ is $\Psi_k-\Psi_{k+3}$. This uses only the globally defined prices. Since $0\le\Psi_k\le M$, summing the allowances costs at most $3M$. The numerical tests below give
$$
 C_{ij}(G_l a,G_r b')\le\epsilon+\lambda\mathcal A,\qquad
 \epsilon=1024/2^{61}+58/2^{60}+6\lambda\beta.
$$
Each averaged end costs at most $\eta$. A valid drift bound is consequently
$$
 r=v+\frac{2\eta+N\epsilon+3\lambda M}{4}.
 \tag{3}
$$
In particular the $6\lambda\beta$ term in $\epsilon$ is **not** multiplied by $M$.


## 4. Why the contact enumeration is finite

Here are the reduction details to specify the scope of the numerical tests. They follow the contact argument of #1220. It is essential to reduce inputs in the **allowance**, before replacing the allowance by local gains. Neither a clipped height weight nor a minimum of credits needs to be monotone.

**Support and admissibility.** A present exterior next to $i$ is strong when dense or when its incoming height is at least its leader minus two. Otherwise the next row out could not own that leader, since it sends height at least its own leader minus two. Such a weak exterior needs ownership by $i$. In particular it cannot be the sole support for a marked central leader. Its leader cannot be higher than $i$'s, and at equality one can adjoin it to the set of marked rows in the support invariant. Thus a marked row not supported by its central neighbour needs a strong exterior owning the required height. If both central rows are marked with equal heights, at least one of the two exteriors must give that support. The two possible choices are covered by separate rectangles. Additional eligible inputs in the test only strengthen it.

**Central gap.** Reflect and translate to $i=(-d,m), j=(0,n)$ with $d\ge0$, ordering masks for ties. For $d\ge16$ replace $i$ by $(-16,0)$. It owns every site previously owned by $i$ and cannot support the high leader. Every output at height at least 5 relative to its leader agrees, including its mark, with free translation, as tested by check_edges. Hence the changed low law differs only at heights at most $-12$. The high insertion treats these alike. In the other order a high output is at least $-2$, so the low insertion is free. Both orders of the two insertions, and thus the allowance, are unchanged.

For the contact, cancel the mixed currents. The high terms use the same compositions, including after changing the high row to height 0 or 1, the same repairs and the same low slot of the skew. The low skew vanishes against a high output. Its horizontal replacement and jumps up to height $-15$ act freely there. From $-13$ upward the low jump always has mask 2. Only at $-14$ can the destination mask switch from 1 to 2, only for $d>16$, and only on the high output $-2$. The original contact minus the reduced one on inputs $a,b'$ is then
$$
4\sum_t (G_j b')(-2,t)\,\Delta_{(0,1)}^{(0,2)}(a+14,(12,t)).
$$
The shift preserves a blank. The 388 representative signs in check_edges are nonpositive. Lower inputs are equivalent to a blank and higher ones give zero by moving the cut to the free input. At $d=16$ there is no jump discrepancy. The reduction is an upper bound rather than an assumed equality. This leaves 144 central cases and 147 rectangles including the support choices.

**Plateaux.** A raw argument next to $i$ at height $\le h_i-29$ gives the blank value. Indeed, insertions at $i$ and its replacements output at least $h_i-2$, the join returns their height, the current saturates and the other orientation sees the blank law. At height $\ge31$ each insertion involved in the increments acts freely on this input. The increments therefore vanish by the cut identity, as does the skew. To cancel the two current terms in $E_i$ use $J((x,s),t)=-v$ for $x\ge31$ and $t$ of height at most $h_i+4$. The other input's insertion can thus be replaced by the free law, using the output identity from relative height 5 and equal total masses. Free-law current cancellation is checked for differences 0 through 35 and follows by saturation beyond this. The ordinary-blank case uses the opposite two saturated values. This argument is before the mixed-current cancellation. A raw input at 40 or higher stays at or above 31 even through one free step, so the whole contact vanishes.

**Exterior variables.** For exterior leader $h_l$ and ordinary input height $x$, set $z=\max(x,h_l)$ and $\delta=x-h_l$. Raising $\delta<-12$ to $-12$ with the same mark preserves the output and any required support. It can only decrease the allowance because the price is nonincreasing in its first height. A blank input may likewise be replaced by relative height $-12$ and mark 0. For $\delta\ge13$ the input may be retained and a dense leader $x-13$ used instead. This preserves the free output and can only add ownership. There are $3\cdot26\cdot4=312$ representative profiles.

The output is between $z-14$ and $z+9$. For $z\le h_i-38$ it feeds the low plateau, also after insertion at $i$. Use a dense exterior at $h_i-38$ with input at that same height, retaining the mark. It cannot donate at $h_i$. The same substitute with mark 0 works for an absent exterior and its blank. These replacements leave the contact fixed and do not increase the allowance. For $z\ge54$ the raw contact vanishes, and (2) without gains suffices. Reflect on the right. The finite ranges used by valid are therefore $h_i-38\le z\le53$ on the left and $-38\le z'\le53$ on the right. All arguments above use the actual allowance, which is translation invariant.

At a free end of the word the analogous end expression is constant through relative height $-29$ and zero from 31. For exterior anchors $-37,\ldots,44$ all masks and profiles are tested, including unnecessary ones. A still lower neighbour cannot support a marked end. Only a dense end needs the double-blank test. The resulting 76,752 averaged end tests and the double-blank test verify the stated $\eta$.

## 5. Integer arithmetic and the grouped comparisons

**Constructing the matrix.** make_forms uses units $1/(D_gD)$ for the joins and $1/(D_gD^2)$ for currents. A directed face, with the mixed current omitted, uses $1/(2D^4)$. Averaging against the neighbouring row and adding both directions in raw gives integers $c$ in units $1/(4D^6)$. All these operations use arbitrary precision. With $K=2^{60}$, $A=2K$, the program forms
$$Z=\left\lfloor c\left\lfloor2^{661}/(4D^6)\right\rfloor/2^{600}\right\rfloor+2.$$
The check $|c|<2^{580}$ bounds the effect of truncating the inner multiplier by $2^{-20}$ in either direction. Thus $Z\ge Ac/(4D^6)$ entrywise and the program verifies $|Z|\le A$.

**Contacts and credits.** For each exterior input round each outgoing probability down in units $1/K$. Denote the two integer rows by $L,R$. They lose at most 29 units each, as checked on every profile. Use the plateaux above to index $Z$. Since the product loses at most $58K$ units and $Z\le A$, the exact contact satisfies
$$ AK^2 C_{ij}(G_l a,G_r b')\ \le\ LZR^\top+58KA. $$
This one-sided bound is valid also for negative entries.

All terms in (2) measuring gains and heights are nonnegative. The code rounds $Kw$ down and then rounds the resulting scaled gain down. It applies the rounded insertion laws by summing integer products and dividing down by $K$ after each average. In credits, the candidate heights are the input weight, the average after the exterior row, and the nested average after the exterior and first central rows. Their minimum $H_L^*$ is at most $K H_L$. The second average is cached only by the first central leader and mask. For the gains, local supplies the direct term and integrate supplies the other two terms in units $1/K$. If $s$ is their integer sum then
$$U_L^*=\lfloor 19\lfloor s/2048\rfloor/20\rfloor \le A\lambda U_L.$$
Use the reflected bounds for $R$. This is where the new factor $19/20$ enters. The intermediate combined sum is at most $3K$ and the division by 2048 precedes multiplication by 19. The window for the first output spans $[-68,62]$, and the nested step is evaluated at its actual height. The support cutoff is not a clamp to the nearest nonzero entry.

**Group test.** The 4,953,312 labels are bytes of untrusted grouping hints. For each rectangle compute all admissible right columns $p_R=\lceil ZR^\top/K\rceil$. Identical rows of rounded probabilities are coalesced for this product only, and reconstructed before grouping. Each input keeps its own credits. The group numbered zero has every entry at most $e=1024$. For every other group use the coordinatewise maximum $h$ of $p_R-e$, and the separate minima $u,v'$ of $U_R^*,H_R^*$. The integer test for every allowed left input is
$$ Lh-H_L^*u-U_L^*v'\le0. $$
The windows use zero for missing high entries, which is also an upper bound for $0-e$. Hence
$$ LZR^\top\le K^2e+K(H_L^* U_R^*+U_L^* H_R^*). $$
This and (2) prove (3) with the stated $\epsilon$. Labels can only make this test looser or tighter, never bypass an allowed input. The program checks 298,366,892 left inequalities, 704,694,160 right coordinates and 4,602,792 credit conditions, together 1,007,663,844.

**Machine integers.** The routine project uses the checked signed-integer multiplication scheme of #1220. For each dot product of length at most 98 the first row has entries in $[0,K]$ and sum at most $3K$. The high-digit test precedes summation, giving a preliminary sum bound $3K+98\cdot2^{40}<2^{63}$. Entries on the other side lie in $[-2K-1024,2K]$. Split both arguments into three base-$b$ digits, $b=2^{20}$, with a signed high digit. The product polynomial has degrees 0 to 4. Evaluate at $0,1,-1,2$ and take the leading coefficient directly. Each coefficient has magnitude at most $3\cdot98 b(2b+1)<2^{50}$, also bounding partial sums in absolute-value arithmetic. The evaluation and interpolation intermediates fit within $2^{57}$, and divisions in interpolation are exact. Three floor shifts starting from the constant term minus one compute the carry for the ceiling after division by $b^3=K$. For the leading term $|b v_4|\le3b^2(2b+1)$ by the high-digit check. Even adding $2^{57}$ for the remaining terms stays below $2^{63}$. Only this integer ceiling is used for the sign.


## 6. Initial cost of a wall

Here is the flat-start estimate used in #1220, included to make the reduction reproducible. Write $H_j$ for the random height after $j$ dense zero-leader insertions from blank and $X_j=(H_j-9)_+$. In particular $X_1=0$. For $j\ge1$ the law of $X_{j+1}$ is that of $(H_j+Z-9)_+$ with $Z$ independent of law $p$. Indeed check_flat compares two successive insertions to one insertion followed by $p$ at all final heights above 9. Inputs through $-12$ give the same law as blank. From 22 both insertions are free and the entire identity translates. This comparison averages over the intermediate marks.

The last expression is bounded by $|X_j+Z|$. The step is symmetric, $|7Z|\le63$, $49\mathbb E Z^2\le86$. To bound successive expectations compare with a lazy walk of $m$ steps with probabilities $(1,2,1)/4$ on $-1,0,1$. Its mass function and smoothed absolute value are
$$p_m(x)=4^{-m}\binom{2m}{m+x},\qquad f_m(x)=\mathbb E|x+S_m|.$$
The centered second difference of $f_m$ is $2p_m$ and $f_{m+1}-f_m=p_m/2$. For $x\ge0$ the forward slope of $f_m$ equals $p_m(0)+2\sum_{i=1}^x p_m(i)$, between $(2x+1)p_m(x)$ and 1. The consecutive binomial ratio then gives $|p_m(x+1)-p_m(x)|\le1/(m+1)$, extended by symmetry.

Summing the second differences with triangular weights for a shift of magnitude at most 63 gives
$$\mathbb E f_m(x+7Z)\le f_m(x)+86(p_m(x)+63/(m+1)).$$
The same gradient bound gives $p_{m+1}\ge p_m-1/(2(m+1))$, so $f_{m+k}\ge f_m+kp_m/2-k(k-1)/(8(m+1))$. Use $m=172(j+1)$, $k=172$. The price verifies $86\cdot63+172\cdot171/8\le53\cdot172$. Starting with $f_{172}(7X_{N+1})$, use evenness and monotonicity on the nonnegative half-line and apply the inequalities backwards one insertion at a time. Jensen and $X_1=0$ yield
$$7\mathbb E X_{N+1}\le f_{172(N+1)}(0)+53\sum_{j=1}^N 1/j.$$
The harmonic sum is at most 36 by dyadic blocks up to $2^{35}$. The central binomial recurrence gives $f_m(0)=mp_m(0)$ by induction and $(3m+1)p_m(0)^2$ nonincreasing. The latter follows by subtracting $(3m+4)(2m+1)^2$ from $(3m+1)(2m+2)^2$, giving $m$. At 1024 the expression is at most 0.955008 by the integer check. Thus for the $N$ below
$$F(\mathrm{start})\le 11+\big(\sqrt{0.318336\cdot172(N+1)}+1908\big)/7\le B_0=187887.$$
The last inequality is checked after isolating the square root with a nonnegative right-hand side.

## 7. Passing to the lattice without assuming independent boxes

Use $R=3149658153$, $a=1179755$, $T=5R$, $p_0=R+a$, $X=T-p_0$, $Y=T-R$, $N=2T$. Then $W=N+1$. Let $T_n$ be the unrestricted passage time to $(n,0)$.

**Moment estimate.** For the infimum $B$ of costs of a deterministic nonempty countable collection of finite edge sets,
$$\mathbb E e^{-sB}\le e^{-\log(1+s)\mathbb E B},\qquad s>0. \tag{4}$$
Here is a derivation. First use a finite collection with an extra constant cap, and denote its minimum by $Y'$. Holding all but one edge cost $x$ fixed, its dependence is $c_0+\min(x,a')$, $a'\ge0$, since each option uses the edge at most once. For $v<0$ set $r'=1-v$, $y=e^{-r'a'}$, $m=1-y+yr'$, $C=v+r'\log r'$, $g=e^{v\min(x,a')}$. With $\operatorname{Ent}(g)=\mathbb E[g\log g]-\mathbb Eg\log\mathbb Eg$, integration gives
$$\mathbb E g=m/r',\qquad I=\int_0^{a'} x e^{-r'x}dx=(1-y-r'a'y)/(r')^2.$$
The expression $r'(CI-\operatorname{Ent}(g))$ equals
$$m\log m-yr'\log r'+(1-r'+\log r')y\log y.$$
At fixed $y$ it vanishes at $r'=1$ and has derivative $y[\log(m/r')+(1/r'-1)\log y]\ge0$ for $r'\ge1$ by concavity at $m/r'=y(1-1/r')+1/r'$. This proves the required conditional entropy inequality.

Multiply by $e^{vc_0}$ and sum the conditional inequalities by entropy tensorization. Tensorization follows by iteration of the two-variable entropy identity and convexity of the entropy functional (log-sum inequality). Each edge with $x<a'$ lies in every minimizing option, so the sum of $x\mathbf1_{x<a'}$ is at most $Y'$. Writing $g_0(v)=\log\mathbb E e^{vY'}$ gives $vg_0'-g_0\le Cg_0'$. For $h(u)=g_0(1-e^{-u})$ this is $uh'(u)\le h(u)$ on $u<0$. Hence $h(u)/u\ge h'(0)=\mathbb E Y'$ and $h(u)\le u\mathbb E Y'$. Set $u=-\log(1+s)$. Remove the cap and increase the family by dominated convergence, using the first edge-set cost as an integrable bound on the minima. This proves (4).

**Marked paths.** Restrict to simple paths to $(kX,0)$ by loop erasure. Begin with centre $(-p_0,0)$. At a stage the current point relative to the centre lies in $[-p_0,p_0]\times[-R,R]$. Stop if the target's horizontal coordinate is at most the centre's plus $T$, or after $2k$ marks. Otherwise follow the path to the first boundary hit of the square of radius $T$ about the centre. Record the side and the nearest tangential coordinate $b'\in\{-4R,-2R,0,2R,4R\}$, breaking ties deterministically. For east or west move the centre by $(\pm X,b')$, and for north or south by $(\operatorname{clip}(b',-X,X),\pm Y)$. The error in the tangential coordinate is at most $R$ before clipping and the extra displacement is at most $a$. This preserves the start condition.

Rotate or reflect each exit direction to the east, putting the old centre at $(-p_0,0)$ for a horizontal exit and $(-R,0)$ for a vertical exit. Starting at a first coordinate at most zero, the suffix from its last visit to column zero reaches $X$ or $Y$ in the wall rectangle. For a fixed list of marks these transformations are deterministic. Each path dominates the sum of those crossing costs on its original field since the successive pieces use disjoint segments of the path. The same pointwise inequality holds on taking the infimum over the list's paths, even for overlapping rectangles. Thus the mean of this infimum is at least the sum of the relevant wall means.

Let $D_j$ be the corresponding mean and $d_j$ the horizontal centre displacement for mark $j$. Write $\ell=\log(1+s)$, $A(t)=\sum_{j=1}^{20}e^{td_j-\ell D_j}$. On early stopping the total displacement is at least $(k-1)X$. Apply (4) to each nonempty list family. By Jensen, summing the exponential bounds, using the tilt on short lists and no tilt on lists of length $2k$, gives
$$
e^{-s\mathbb E T_{kX}}\le e^{-\theta(k-1)X}\sum_{i=0}^{2k-1} A(\theta)^i + A(0)^{2k}.
$$

**Final comparison.** Write $s=1/39632$, $c=1.609457914$, $b_0=11.95$, and let $q$ be the rational lower approximation to $\ell$ used in price. For $\log(1+z)$ the first $m$ terms of $2\sum_{i\ge0}w^{2i+1}/(2i+1)$, $w=z/(2+z)$, underestimate with remainder at most $2w^{2m+1}/((2m+1)(1-w^2))$. Use $m=3$ at $s$ and $m=40$ at 4. With (3) compute
$$
 L=10^{-12}\left\lfloor10^{12}\frac{\min\{q(X-B_0)/r-c,\ q(Y-B_0)/r-c-b_0\}}{sX}\right\rfloor .
$$
This gives $L=401437440303/10^{12}$. For $\theta=sL$ the code confirms $\theta X\ge40$, $2\theta X\ge b_0$, $\ell D(T,X)\ge\theta X+c$ and $\ell D(T,Y)\ge\theta X+c+b_0$. The bounds $c\ge\log 5+1/50000$ and $e^{b_0}\ge150000$ (40 nonnegative Taylor terms for the latter) imply $A(\theta)\le 5e^{-c}+15e^{-c-b_0}\le1$. Also $A(0)\le20e^{-\theta X-c}\le e^{-\theta X/2}$. Taking logs and dividing by $skX$ gives the bound in the limit. The subadditive ergodic theorem gives convergence of the axial means to the same deterministic constant as the almost sure limit, using translation ergodicity and the integrable straight path.

## Sources and checks

* [Left to Solve, Eden/Richardson](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2), with the supplied upper endpoint from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266).
* [Standrik, version 6](https://github.com/astandrik/eden-fpp-lean/releases/tag/eden-kernel-v6) and [PR #1220](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220) are the starting point for the lower proof and code. The older construction builds on [#1145](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1145), [#1077](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1077), [#735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735) and [#709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709). The separate upper witness is not used.
* The new local comparison, profile, grouping refinement and readout are submitted by mellon6767 with Codex for independent review. No formal proof of the new bound is claimed. As a rejection test, increasing the lower endpoint in claim.json by $10^{-12}$ while keeping the code fixed must fail exact containment. Decreasing the local error allowance in a disposable copy to $3.99\cdot10^{-12}$ must fail a one-row test.
