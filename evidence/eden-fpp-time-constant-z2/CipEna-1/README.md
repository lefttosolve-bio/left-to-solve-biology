# Bounding the axial time constant by signed transfers between adjacent comparisons

Give each undirected nearest-neighbor edge of the square lattice an independent exponential passage time with mean one. For the [asymptotic time per unit distance along the first axis](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2), I obtain
$$
 \boxed{\frac{40169467647217}{100000000000000}\ \le\ \mu(e_1)\ \le\ \frac{50000000000000000}{122361892669391589}}.
$$

The two arguments are independent. The lower bound comes from an upper bound on the drift of a potential for an enlarged reached set. The upper bound comes from a lower bound on the drift of another potential for a set that forgets sites. Both use a finite comparison and explicit arithmetic margins. The result is about the lattice model alone.

| Calculation | Lower | Upper |
|---|---:|---:|
| [PR #1523](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1523) | 0.40169179447603 | 0.408647921175564 |
| [PR #1557](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1557) | 0.4016919973053012 | 0.408648589149149 |
| [Desk #23509](https://lefttosolve.com/api/desk/board?problem=eden-fpp-time-constant-z2&since=23508) | 0.40169401041071 | 0.408625879272238 |
| This certificate | **0.40169467647217** | **0.408623950718829** |

Decimal upper bounds are rounded up. The table compares public calculations, irrespective of their review status.

**New lower argument.** In §4 each nonnegative payment has an exterior, a middle and an inward use. Instead of assigning weight one at each use, assign three positive weights adding to three. Two signed amounts change the assignment. I prove that the redistribution cancels, including at the ends, and commutes with the reductions that keep the verification finite. The allocation uses 384 nonzero records with second-input bands ending at 0, 7 and 12, and clipped-leader bands ending at $-4,-1,0,1,37$. The two adjustments may depend on the skipped leader even though that leader is sometimes replaced by the finite reduction. This improves the divisor from 1.349 to 1.5074 with the same underlying kernels, current, price slopes and correction as #23509.

**New upper calculation.** I refit the current and skew terms on the eleven-mask model, including the physical neighbor and incoming-threshold tables. The kernels, masks and cutpoints remain fixed. The retained physical read is at relative height five. The new speed numerator is 244723785338783178 at scale $10^{17}$, up from 244722630338783178. This is a numerical improvement under the upper comparison of #23509.

### How I selected the data

For the lower bound I held fixed the outward-rounded raw contact values and formed linear inequalities in the candidate divisor and the two arrays of signed fractions. I started with restricted arrays and selected difficult profiles in the earlier certificate. I then varied the bands, separately priced the three uses, and alternated sparse linear programming with additional tests. A failing right profile in a grouped test may admit many failing left partners. I revisited every admissible left partner of the recorded right profiles to avoid assuming the first witness was the limiting one. I rounded the proposed amounts to integer billionths.

For the upper bound each fixed pair of addresses gives an affine inequality. I evaluated the three-channel signals separately and computed the contribution of changes in individual current, skew and transfer entries. With $q$ the speed weights $(1,\ldots,8,1,\ldots,4,0,\ldots,0)$, a trial increment $t$ can be imposed by writing the update as $t e_1+(I-e_1q^\top)D y$, where $D$ is diagonal. I penalized long shifts and remote raw channels more strongly. I sought small $\|y\|_2$ subject to the sampled inequalities with part of the old margins held back. Alternating one-side minimizations and grouped tests supplied further contacts. The numerical solver and the choice of samples are unnecessary for verification. The final program reconstructs the inequalities from integer tables.

### What to check

The mathematical steps specific to the lower improvement are in §4, the cost assembly in §5, and the reserve in §6. Sections U1–U8 give the upper argument. The code uses no data other than what is in `run.py`. The complete comparison visits 257 lower rectangles covering 122,849 right groups and 2,601 upper rectangles covering 3,900,739,005,715 admissible pairs. These checks certify the inequalities for the supplied data, without any assumption that the search was exhaustive or the parameters optimal.

## A lower bound by reallocating the three uses of a comparison term

The starting point is the four-mask proof in [mahdip72-3, desk #23509](https://github.com/mahdip72/left-to-solve-biology/commit/62463e47c3693069d45e26a9f13e6835f3d7aac6). Its lower endpoint is $0.40169401041071$. I reviewed that version separately in [#23697](https://lefttosolve.com/api/desk/board?problem=eden-fpp-time-constant-z2&since=23696). That review applies only to the cited commit.

The global drift calculation bounds a sum over adjacent rows. I use the same nonnegative terms, called payments below, to bound each local contribution. A payment can be used in three different positions. The new freedom is to **trade part of it between all three positions in either direction**. This requires knowing which information from a row and its neighbors is the same in all three comparisons. On large height gaps the verification removes part of this information. The support and clipping rules in §4 ensure that this reduction preserves the transfers.

The new divisor is $b_*=1.5074$, compared to 1.349 in the cited calculation. The larger divisor decreases the cost per payment, hence decreases the upper bound on drift and increases the lower bound on passage time. The checks use fixed integer data. How I found the data does not enter the inference.

### 1. A faster finite model

Let $N=2T$. In the integer rectangle $[-10N,3T]\times[-T,T]$, start from the left edge together with the sites of columns at most zero in rows $|y|\le w$. Denote the expected first time to column $\ell$ by $D(T,w,\ell)$, where $0<\ell\le T$. Each bond has an independent exponential time with mean one.

Keep the rightmost reached column $h$ of a row and a mask $m$. The row *owns* every column up to $h$ in the rectangle except the holes indicated in this table. The mask starts at zero.

| $m$ | Holes | New mask on a step to $h+1$ |
|---:|---|---:|
| 0 | none | 0 |
| 1 | $h-1$ | 3 |
| 2 | $h-1,h-2$ | 3 |
| 3 | $h-2$ | 0 |

The reached set includes the owned sites. It also includes a hole if the two rows on its sides both have leaders at or above that column. The two end rows lack this extra rule. Keep a fixed auxiliary row of mask zero and height $-10N-100$ beyond each end.

For each boundary edge insert its destination $x$ in the receiving row. At $x=h+1$ use the table. At $h+2$ use mask 1 and at larger $x$ use mask 2. In all three cases set the leader to $x$. In a repair delete that hole from the listed set, keeping the leader. The new word never loses an owned site. The reached set can gain several sites for one hit.

Here are the invariants that make it possible to charge all the edge increments at adjacent pairs.

* In a nonempty subset of rows at a fixed leader $x$ with masks 1 or 2, some row has a neighbor outside that subset owning $x$.
* In a nonempty subset of rows having holes at $x$, some row has a neighbor outside that subset with leader strictly greater than $x$.

Both are vacuous initially. Consider one hit that brings a row into such a subset. A horizontal move cannot create either new membership. A jump from a neighboring row has a donor owning the new leader, since the old receiving leader is too low to support an automatic filling there. If the donor belongs to the subset, apply the invariant before the jump to the remainder. The jumping row was too low to be the old witness. If the donor lies outside, it supplies the witness directly. For a subset unchanged by the update use monotonicity of ownership and of leaders.

In particular, a hole still outside the reached set has one low neighbor. The other neighbor supplies an edge, even if its own record has a hole there. In that event apply the second invariant to the pair. The far row must reach high enough to make the neighboring hole automatically filled. The same count works at an end with the auxiliary row as low neighbor.

Count a repair at the pair containing the low neighbor. With just one hole the count is three. For mask 2, a low neighbor at $h-2$ leaves three edges to the front hole. Below $h-2$ there are two edges to each of the holes. In addition each row has a forward horizontal step, and each adjacent row supplies one arrival for every column it owns above the receiving leader. These are exactly the changes used in the contact calculation.

### 2. Potential and oriented comparisons

Use $D=10^{26}$, $D_g=2D^2$. The kernel $G_i$ of a row $i$ takes a blank or a marked height $(x,s)$, $0\le s\le3$, and returns a distribution of marked heights. Translate by the leader before and after applying the integer table in `profile` with denominator $D_g$. The lowest output is $h_i-2$. At relative inputs through $-12$ the law is the blank law, with heights between $-2$ and 4 relative to the row. From relative height 13 on it is a translated law with mean displacement zero and range $[-9,9]$. Call these inputs free. All ordinary inputs have output mean at least $x$. The first absolute moment of the difference from $\max(h_i,x)$ is at most $97/100$. Direct summation on the four masks, 26 input slots and four marks suffices for these claims.

For ordinary inputs use the following three functions specified by integer tables.

* $I$ is `height_cost` divided by $D$. It is a symmetric maximum with a correction at separations up to eight. Against a blank it gives the other height.
* $j$ is `flux` divided by $D^2$. It is antisymmetric. At signed separations of magnitude at least 27 it saturates at $\pm v$, where $v=248941780220867456005936800/D$. In particular $j(\bot,a)=v$ for ordinary $a$.
* $S_i$ is `make_skew` divided by $D^3$, evaluated on slots relative to $h_i$. It is antisymmetric and vanishes if either input is more than 13 above the leader. It includes the signed shifts credited below.

Use independent expectations for inputs from disjoint segments. The identity
$$I(a,G_i b)=I(b,G_i a)$$
is checked by symmetry of the integer matrix on relative heights $[-46,65]$. A lower input gives the blank law and pairs with any output as a blank. For an input above 65 and one at most 12, the higher height dominates the maximum on either side and its free mean is unchanged. Two free inputs may be translated to checked representatives at separations up to 17. Beyond 17 the maximum always selects the higher side with no correction. These observations extend the identity to all inputs.

Process the rows on either side of any cut from blank, from the outside toward the cut. Define $F$ as two plus the expectation of $I$ on the resulting messages. The identity allows the cut to move one row in either direction, so at an end $F$ is two plus the mean of the outgoing message. The two fixed rows leave $F$ unchanged. Initially entering from one of them supplies a blank-equivalent input and exiting through one supplies a free step with unchanged mean. At a hit of column $\ell$, $F\ge\ell$ by the lower support bound in the row reaching $\ell$ and the mean bound on all following rows.

Given incoming messages $a,b$ on the two sides of row $i$, let $\Delta_i$ be the increment in $I(a,G_i b)$ for a specified update. Put
$$
E_i(a,b)=2\Delta_i^{\rm forward}+S_i(a,b)-j(a,G_i b)-j(b,G_i a).
$$
For a contact between consecutive rows $i,j$, take $E_i(a,G_j b)+E_j(b,G_i a)$ and add four times each arrival or repair increment assigned to the pair. The two currents between the intermediate messages cancel by antisymmetry. `face` computes a directed numerator before averaging the opposite kernel. Its scale is $2D^4$. Write $C$ for the sum of the two resulting directed contributions in ordinary units.

For the full word add an outer $E$ at each end with outside input blank. Every row now occurs in both orientations. The horizontal factors give four, the skew terms cancel, and the current differences telescope from $v$ to $-v$ in each of the two sums. Thus for the sum $\mathcal L_+ F$ of increments including formal moves into auxiliary rows,
$$
 4\mathcal L_+F=4v+E_{\rm left}+E_{\rm right}+\sum C.
$$
Here contacts have been averaged over their incoming messages. For each outer term the inward height is at least 98 above the auxiliary leader. The forward step preserves the mean, the skew is zero, and the currents saturate with opposite signs. The outer terms vanish. A formal arrival into an auxiliary row cannot decrease $F$ by the mean bound at the outer cut. Omitting those moves gives $\mathcal L F\le\mathcal L_+F$.

### 3. Nonnegative payments with a summable total

Let $M=10^{12}$, $\rho=24/25$, $u(x)=\rho^{|x|}$ and $K=2^{60}$. Define the increasing price $f$ on the integers by $f(0)=1/2$, $f(-k)=1-f(k)$ and the following slopes on the nonnegative half. For $0\le k<31$ use $q_k/(2M)$ from `QDIGITS`. For $k\ge31$ use
$$
 \frac{r}{2M}(1-\rho)\rho^{k-31},\qquad r=M-\sum q_k=205336396804 .
$$

Take $p$ from the scalar entries of the stencil and define
$$
 \nu_s(k)=\frac{\operatorname{smooth}(0,s,3k)-\operatorname{smooth}(0,s,3k-3)}{D}.
$$
The first is symmetric and all five are probability laws on $[-9,9]$. For $a=(x,s)$, $b=(y,t)$, take the expectation $P(a,b)$ of $f(y-x+Z)$ with $Z$ the difference of independent noises of laws $\nu_t$ and $\nu_s$, in that order. For $Q$ add an independent step of law $p$. Each price plus its reversal is one. With a blank first and an ordinary second argument the price is one, in reverse it is zero, and with both arguments blank it is $1/2$.

Let $c$ vanish off $[4,12]$ and have these values on that interval in units of $10^{-9}$,
$$
 (-1600,0,20,15,5,5,5,5,5).
$$
For row $i$ at height $h$ the basic payment is
$$
 W_i(a,b)=P(a,G_i b)-Q(a,b)+u(x-h)c(y-h).
$$
The correction is zero on blanks. We use the estimate
$$
 W_i(a,b)\ \ge\ u(x-h)\alpha_i(b)\ \ge\ 0, \tag{1}
$$
where the right side is zero for a blank first input.

#### Checking the price grid

For each mask and second slot $y-h=-12,\ldots,13$ with each second mark, `check_prices` uses all four first marks at the 145 first heights $x-h=-72,\ldots,72$. It computes each payment by clearing the denominators in the noise convolution. It records a lower bound by flooring at $10^{38}$. For $\alpha_i$ take the smaller of one and the minimum of $W_i/u$ rounded down at $K$. This covers 241,280 payments. All gains through second slot 12 are positive.

For these second slots the difference of the two averages is an integral of $f$ against a difference of laws of total mass zero. Before subtracting the first height the support in leader coordinates is within $[-40,40]$. Indeed one law uses an output between $-2$ and 22 and two noises, the other a height between $-12$ and 13 and three noises. Consequently $W_i/u$ is constant on each ray starting at distance 72, by the geometric tail of the price. At second slot 13 the payment vanishes for all first inputs. Translation of this free case gives the entire higher half-line. Below $-12$, raising the second argument to that slot does not affect insertion and can only increase $Q$. This gives a lower estimate and also works for blank by taking the limit. In this low regime one may apply (1) with a smaller leader still at least $y+12$. Raising a blank-equivalent insertion law increases $P$ and leaves the correction zero.

#### Telescoping and the signed correction

Number the rows from 0 to $n$, including both auxiliary rows. Let $A_{<i}$ be the message from the prefix before $i$ and $B_{\ge i}$ the message from the suffix starting at $i$, with empty segment giving blank. Put
$$
 R_i=W_i(A_{<i-1},B_{\ge i+1}),\qquad
 L_i=W_i(B_{\ge i+2},A_{<i})
$$
on this word and zero outside. The first argument comes from across one skipped row. Without the signed corrections, $R_i+L_{i-1}$ equals the difference
$$
 P(A_{<i-1},B_{\ge i})-P(A_{<i},B_{\ge i+1})
$$
by the reversal identities. The sum is one.

The following estimate controls what the corrections add. Take $\tau_0=4000/10^9$ and
$$
 \tau_{r+1}=\max(1,\lfloor80000(4/5)^r\rfloor)/10^9\quad(0\le r<170),\quad
 \delta=\sum_r\tau_r=404090/10^9,\qquad
 \beta=12102384893/10^{41}.
$$
Then the correction in $R_i$ is at most
$$
 \beta+\tau_0 L_{i-1}+\sum_{r=1}^{170}\tau_r R_{i+r}. \tag{2}
$$

Set $h_i=0$ and condition on the first input $(x,s)$ of $R_i$. Denote its second height by $Y$. Blanks need no positive estimate. If $h_{i-1}>x$, a positive correction requires $6\le Y\le12$. In $L_{i-1}$ apply (1) with leader $\min(h_{i-1},x+12)$. Its distance from $Y$ is at most $|x|+24$. The checked inequality $\max c\le\tau_0\rho^{24}\min_{z<0}\alpha(z)$ proves this case.

Otherwise propagate $c$ through the suffix. Start with $a_0=c$, $H_0=12$. At step $r$ put $b_r=0$ through step two and $b_r=H_{r-3}+2$ thereafter. For a row $J$ with leader $j\le H_{r-1}+2$, and input $b$, the verifier checks
$$
 \mathbb E\, a_{r-1}(G_J b)
 \le a_r(b)+\tau_r\rho^{r+\max(|j|,|b_r-j|)}\alpha_J(b)+10^{-36}. \tag{3}
$$
The envelopes vanish outside $[4,H_r]$ and at blank.

Here are details of the finite reduction and integer propagation. Write $H=H_{r-1}$. Outside the anchor range $[-5,H+14]$, where the anchor is the maximum of the leader and the incoming height, insertion cannot meet the previous support and the next envelope is zero. This uses the relative output floor, the maximum output of a nonfree law and the free displacement bound. For relative slot $d$ it suffices to test
$$
 -5-\max(0,d)\le j\le\min(H+2,H+14-\max(0,d)).
$$
The lowest leader is $-18$. For free inputs with a fixed anchor the output law is the same and the gain is zero. The bottom slot $-12$ also represents all lower inputs with unchanged law and the same gain estimate. A suffix maximum over possible representative heights bounds these cases. The bottom slot is also checked to have nonpositive residual for a blank input.

Use units of $S^{-1}=10^{-41}$ and floor probabilities at $P_0=2^{104}$. Assign lost mass to $U=\max(0,\max S a_{r-1})$ in envelope units. This is conservative even for negative envelope values. Round the positive deduction in (3) down by flooring $S\tau_r\rho^{r+\max(|j|,|b_r-j|)}$, multiplying by $K\alpha_J(b)$ and flooring after division by $K$. Initialize the maximum at $-\min(S,10000U)$. If even the least deduction leaves an upper bound below this initial value, skip that profile.

`advance` computes these signed sums simultaneously with radix $2^{256}$. A value at height $y$ begins at digit $y-4$. A probability at relative output $k$ shifts it by $22-k$ digits, giving digit $j+18$ for $j=y-k$. The bias $3SP_0$ per digit places each resulting coefficient between $SP_0$ and $4SP_0$, below half a radix. Each cut times gain fits in a digit, with a shift and mask implementing the individual floors. Comparing by a half-radix bias before subtraction avoids borrowing across digits. Doubling the shift successively takes suffix maxima. Taking ceilings after division by $P_0$ commutes with the maxima. The next cutoff is the greater of $H$ and the last height with residual above $10^5$ envelope units. This accounts for $10^{-36}$ per truncation. At step 170 the height is 202 and the maximum is 12,085,384,893 units. Adding all 170 truncation allowances gives $\beta$.

To sum (3), stop if row $J=i+r$ is missing or if its leader exceeds $H_{r-1}+2$. The remaining envelope term is then zero. Given the original atom, the prefix in $R_{i+r}$ passes through rows $i-1,\ldots,i+r-2$. Replacing each insertion by the maximum of input and leader changes the final height $X_r$ in mean absolute distance by at most $r$, since the maximum is Lipschitz and each error has mean magnitude at most one. The first leader is at most $x$, the next is zero and all later ones are at most $b_r$ by the preceding stops. Hence
$$
 \mathbb E|X_r-j|\le |x|+r+\max(|j|,|b_r-j|).
$$
The estimate holds conditional on the suffix entering $J$ because the two segments are disjoint. Jensen for $\rho^z$ and (1) allow $\tau_r R_{i+r}$ to cover the deduction in (3) times $u(x)$. Iteration and averaging give (2). Reflect the argument for $L_i$ and sum, using each payment at most once per lag. We obtain
$$
 \sum_i(R_i+L_i)\le\frac{1+2(n+1)\beta}{1-\delta}. \tag{4}
$$

### 4. Paying for a contact on four rows

Write $l,i,j,r$ for two central rows $i,j$ with their immediate exterior rows, in order. Condition on the two messages $a,b$ entering from beyond those four rows. Use
$$
 Y=G_l a,\qquad X=G_r b,\qquad V'=G_iY,\qquad U'=G_jX .
$$
The six terms available at this contact have sum
$$
 B=W_l(U',a)+W_i(X,Y)+W_j(b,V')+
 W_r(V',b)+W_j(Y,X)+W_i(a,U').
$$
After averaging, these are $L_l,L_i,L_j,R_r,R_j,R_i$. A missing row contributes no payment and supplies blank. Each oriented payment can appear in at most three contacts. Before including the six corrections the sum simplifies by reversal of prices to
$$
 P(a,G_iG_jG_r b)+P(b,G_jG_iG_l a)-1. \tag{5}
$$

Here are the reductions used to make the comparison finite. First consider the unadjusted $B$. Below I check separately how they interact with the transfers.

#### Necessary support conditions

An exterior with leader $l$ and entering height $x$ will be called strong if its mask is zero, or it has mask 1 or 2 and $x-l\ge-2$, or it has mask 3 and $x-l\ge-3$. If it is weak, the farther neighbor has leader at most $x+2$ by the support floor. For masks 1 and 2 this is below $l$, so the central neighbor must own $l$. For mask 3 it is below $l-1$, so the central neighbor has leader at least $l-1$. Similarly a central mask 3 at height $h$ with the other central leader at most $h-2$ needs an exterior leader of at least $h-1$.

For a central mask 1 or 2 at $h$ with the other central row not owning $h$, a strong exterior must own $h$. For two such central masks at equal height at least one of the two exteriors is a strong owner. To see this, assume otherwise and adjoin the weak exterior owners to the central singleton or pair. A weak owner of mask 1 or 2 must have leader $h$ by the preceding support condition. A weak owner of mask 3 has leader $h$ or $h+1$. At $h$ it cannot have advanced from a mask 1 or 2 at $h-1$, because neither neighbor could have owned $h-1$. In particular the central record still has a hole there. So it repaired a mask 2 at $h$. At $h+1$ it cannot have repaired a mask 2 there since neither neighbor could supply $h+1$. It must have advanced from a mask 1 or 2 at $h$. Every included row thus first owned $h$ by a vertical jump to $h$ from below $h-1$. This needs an earlier adjacent owner, impossible for the first acquisition since no outside neighbor ever owned $h$. These conditions give the filters in `valid`.

#### The two exterior slots

By translation and reflection put the central leaders at $-d,0$ and sort the masks at equality. If $x-l\ge13$, replace the exterior by a dense one of height $x-13$. It retains the same free insertion, the exterior payment is still zero, and ownership only increases.

If $x-l<-12$, raise the input to $l-12$. The same insertion law is used and (5) decreases. The only possible change among the signed corrections is in $W_i(a,U')$. For this to matter, the second height is between 4 and 12 above $h_i$. Thus the next insertion has relative height in $[-2,21]$, and the noise perturbation in the comparison has magnitude at most 27. Write $s_*$ for the minimum of the nonnegative-ray slopes divided by $\rho^k$, checking through $k=31$ since it is then constant. The unit step adjacent to the endpoint with larger $u(x-h_i)$ saves at least $s_*\rho^{48}$ times that larger value. Indeed the slope index is bounded by its distance to the leader plus 48 using the preceding ranges and reflected slopes. The program checks $s_*\rho^{48}\ge\max|c|$. This covers the possible increase in the correction. Apply the same argument at the other end.

#### Large central gap

When $d\ge16$, raise the low row to $-16$ and make it dense. The compositions in (5) are unchanged. In the forward order, `check_edges` checks agreement with the free kernel on all relative output heights at least five. Thus any difference lies at absolute heights at most $-12$, which the high row treats as blank. In the reverse order the high output is at least $-2$, so the low row acts freely.

The original contact is at most the resulting contact. For the high directed face, including the leader-zero and leader-one replacements, low inputs that differ have the same slot. Repair counts are unchanged. The low skew term on the high output vanishes. Forward moves and jumps up to $-15$ act freely on the high output. Jumps from $-13$ upward use mask 2. The only exceptional column is $-14$ where an old mask 2 can change to a new mask 1, and only high output $-2$ matters. The integer difference of the corresponding join matrices, mask 2 minus mask 1 at second input 12, is negative on all first heights $-12$ through 12, constant below that range and zero above by the cut identity and the free law. This is checked explicitly.

The increase in $B$ is at most $\xi B$ with $\xi=1/10000$. To track the corrections define $a(k)$ as the least gain over all masks, marks and slots through $\max(-12,k)$, and put
$$
 c_-=1600/10^9,\qquad c_+=20/10^9,\qquad
 C_0=\rho^{-12}\left(1+\frac{\rho^{-14}-1}{14}\right).
$$
With $b$ also denoting the entering height on the right, $\mathbb E u(X-t)\le C_0 u(b-t)$. Indeed the exterior normalization gives $|X-b|$ at most 12 plus a deviation of at most 14 with mean at most one. Use the chord bound for $\rho^{-x}$ on $[0,14]$.

Couple the low outputs $V'$ to agree above $-12$, leaving unmatched old heights $v_0\le-12$ and new heights $v_1\in[-18,-12]$. Only corrections in $W_i(X,Y)$ and $W_r(V',b)$ can increase. The correction in $W_i(a,U')$ vanishes because $U'\ge-2$.

* In the first of the two affected payments, losing a negative correction requires $Y=-d+4$. Set $z=V'-Y$ for the old insertion. Then $-6\le z\le9$ and $\mathbb E(|z|\mid Y)\le1$. In the old $W_j(b,V')$ use (1) at leader $\min(0,V'+12)$, whose distance from $-d$ is at most $16+z$. The finite inequalities
  $\rho^{16+z}a(-12+z)\ge(610-90|z|)/10000$ give a lower bound $520u(b+d)/10000$ in conditional expectation. The increase is at most $c_-C_0 u(b+d)$.
* Gaining a positive correction requires $-10\le Y\le-4$. Here $-14\le z\le9$ and the same moment bound applies. At leader zero the checks $a(-4+z)\ge(500-135|z|)/10000$ give at least $365u(b)/10000$ for the conditional mean of the old high payment. The possible increase is at most $c_+C_0\rho^{-16}u(b)$.
* For the exterior correction on unmatched mass, losing a negative term requires $b-h_r=4$. Use (1) on the old high payment at leader $v_0+12$, leaving a height-factor ratio of at most $\rho^{-8}$. Gaining a positive correction requires $6\le b-h_r\le12$. Use leader zero and the bound $\rho^{-30}$. These possibilities are disjoint.

Together the relative cost, even if paid entirely by the old high payment, is at most
$$
 C_0\left(\frac{10000c_-}{520}+\frac{10000c_+\rho^{-16}}{365}\right)+
 \frac{\max(c_-\rho^{-8},c_+\rho^{-30})}{a(-12)}\le\xi,
$$
verified by rational comparison.

#### Low and high plateaux

A message at relative height $-29$ or lower acts as blank at the central row. Use the output floor, constant low slot and saturation of the current. An absolute height at least 31 sees every change in that row as free. Its skew term is zero. The two currents may use the free law because any difference is at relative heights through four, where the current has saturated. The resulting two currents cancel by direct checks through separation 35 and by saturation beyond. At height at least 40 the next free insertion still leaves at least 31, and the contact is zero.

An exterior anchor $z=\max(l,x)$ gives output in $[z-14,z+9]$. Consequently $z\ge54$ gives zero contact. For $z<h_i-38$ replace the exterior by a dense row with input and leader at $h_i-38$. It still cannot supply required support, and the output stays on the low plateau. The compositions in (5) agree. The last unit step of the entering height ends in $[-54,-38]$, the opposite final output is between $-18$ and 80, and the noise is within 27. Thus the price argument on that step ranges from $-161$ to 162. The verifier checks that the least slope through index 161 covers $12\max(c_-,c_+)$, enough for all six corrections before and after replacement. Reflection gives the other side. Missing exterior rows and blank inputs follow as limits, since the correction at an absent exterior tends to zero and its input and output have the blank limits.

This leaves $h_i-38\le z\le53$ on each side, with 416 possible profiles per anchor before the support filter. There are ten ordered mask pairs at equal leaders and three more choices for the side providing support. Gaps 1 through 15 contribute 240 cases, and the dense reduced row at gap 16 adds four. We have 257 rectangles.

#### A signed allocation among the three uses of one payment

A payment on a row of leader $h$ and mask $m$ has a first argument $(x,s)$
coming across a skipped neighbor of leader $g$, and a second argument
$(y,t)$ from the other side. The two adjustments below depend on these
same data at each appearance. No independent samples are needed to
identify the appearances. Expectations use the corresponding two
disjoint segments of the word.

Write $a,b$ for the two entries of the tables in `COUPONS` divided by
$10^9$. A record gives the table number (0 for $a$ and 1 for $b$),
mask $m$, offset $x-h$, first mark $s$, combined band index, and
signed numerator. The bands on the second input start at $-11$. Their inclusive upper ends are in `BINS`. There is a second band index. Let

$$
 e=\max(g-h,x-h-13).
$$

Select its band by the first entry of `GAPS` at least $e$. The first
band extends to minus infinity and contains all integers through
$-16$. The last ends at 37. Outside this range on the high side both
transfers vanish. With zero-based indices $q$ for $e$ and $r$ for
$y-h$, the single index stored in each record is $q$ times the
number of second-input bands, plus $r$. Unspecified entries are
zero. Both adjustments vanish if a row or an argument is absent, on blanks, or
unless $-11\le y-h\le12$. In addition impose

$$
\begin{array}{c|ccc}
 & x-h & x-g & g-h\\ \hline
 a & [-11,28] & \ge-11 & \le15\\
 b & [-11,49] & [-11,12] & \le37 .
\end{array}
$$

A failed test sets that adjustment to zero. Require $a\ge0$ when
$x-h>16$ and $a\le0$ when $y-h\ge8$. The verifier checks
$|a|,|b|,|a+b|\le 17/20$ with the table
entries before imposing the additional tests. The bounds persist
if either entry is set to zero.

For a payment $W$ assign $(1-b)W$ to its exterior appearance,
$(1-a)W$ to its middle appearance and $(1+a+b)W$ to its inward
appearance. Here is the order at the contact $(i,j)$ of §4.

| Appearance | Two payments | Skipped rows |
|---|---|---|
| Exterior | $W_l(U',a_{\rm in})$, $W_r(V',b_{\rm in})$ | $i,j$ |
| Middle | $W_i(X,Y)$, $W_j(Y,X)$ | $j,i$ |
| Inward | $W_i(a_{\rm in},U')$, $W_j(b_{\rm in},V')$ | $l,r$ |

In this table $a_{\rm in},b_{\rm in}$ denote the original entering
messages, distinct from the two transfer fractions. Call the adjusted
sum $B'$ and put $T=B'-B$.

**Cancellation.** Consider $L_s$ on row $s$ in a word numbered from
0 to $n$. For its transfers to be nonzero both inputs must be
ordinary, so $1\le s\le n-2$. Its three appearances, exterior to
inward, are at $(s+1,s+2)$, $(s,s+1)$, $(s-1,s)$. The skipped row
is always $s+1$. After averaging over the exterior insertion laws,
each appearance uses exactly the same two incoming distributions. Thus
the three contributions to $T$ sum to zero by $-b-a+(a+b)=0$
pointwise. Reflection proves the assertion for $R_s$. This accounts
for the endpoints of the padded word too.

**Compatibility with the reductions.** In each nonzero-contact
reduction the change to $B$ was estimated above. It suffices to show
that the value of $T$ is preserved. Use the left exterior for
illustration and reflect the argument for the right.

* Replacing a very low incoming threshold by its slot $-12$ has no
  effect on the exterior output. The exterior adjustment vanishes
  by the second-input test. On the inward payment both adjustments
  vanish by $x-g\le-12$. Replacing a free exterior by a dense one at
  its incoming height minus 13 also leaves its output unchanged. The
  exterior adjustment again vanishes, and the inward $b$ is zero
  on both descriptions by $x-g\ge13$. For the inward $a$, if
  $x-h\le28$ the new skipped leader $x-13$ is at most $h+15$.
  Its old value was no larger. The clipped
  value $e=x-h-13$ does not change. The remaining tests are identical.
* Raise the low central row to $-16$ for a gap of at least 16.
  The low middle adjustment is zero by its skipped-leader test.
  For the high middle term that leader is at most $-16$ and
  $x\ge-11$ on its support, so both skipped-leader tests still
  give the same answer. Taking the maximum with $x-h-13$ keeps
  the same band, because any change is confined to $e\le-16$.
  The low inward payment sees second height
  at least $-2$, hence relative height at least 14. The high inward
  payment can change its second height only at $-12$ and below.
  Both regions are outside the bands. For the exterior payment
  on the low side, the first input is $U'\ge-2$ and the skipped
  leader is at most $-16$. Thus $x-g\ge14$ excludes $b$. For the
  exterior on the high side only $V'$ at heights at most $-12$ can
  change. Its skipped leader is zero and $x-g\le-12$ excludes $b$
  on this part as well. These are the reasons for the two cutoffs
  on $x-g$ in the exterior transfer.
* Below the low exterior anchor cutoff, the exterior leader is at
  least 38 below the central leader, before and after normalization,
  so the exterior transfer is zero. The near inward term has first
  offset at most $-38$. The first exterior output lies at least 29
  below the near central leader. Thus as a second argument it is
  below the bands, and as a first argument it is at least 29 below
  the skipped leader. Neither middle transfer can use it. The
  two-insertion law reaching the opposite side is unchanged.
* Where the contact vanishes, $B+\chi T=(1-\chi)B+\chi B'\ge0$
  suffices. In the final free square with both anchors at least 17,
  each first output has height at least 8. Therefore the two
  middle adjustments $-aW$ are nonnegative. The exterior payment has
  second slot 13. In
  the inward appearance $x-g=13$ rules out $b$, and $x-h\ge17$
  ensures that $a$ is nonnegative. Consequently $T\ge0$ there and
  the original high-square inequality remains sufficient.

For fixed original entering laws these observations apply by
averaging. Taking an absent row or a blank as a limit introduces no
additional term. An absent exterior is placed arbitrarily far below
the adjacent central row, with its own input at its leader. Its
exterior, middle and inward transfers are zero in this limit by the
same tests.

### 5. The finite comparison and its rounding

Let $A=2^{75}$, $e_0=12$, $\lambda=7062/(10^8 b_*)$ and $\chi=9999/10000$. The target of the rectangle checks is
$$
 A C\le e_0+\chi A\lambda B'. \tag{6}
$$
Here $C$ and $B'$ include the expectations over both exterior insertions. Section 6 accounts for the constant allowance, including the region where all the basic payments can be very small.

#### The raw contact

Conditional on exterior outputs $Y,X$, the two directed faces contracted with the opposite kernel have total denominator $4D^6$. The program computes a signed integer upper bound $Z(Y,X)$ in units of $1/A$. The following is the arithmetic justification of the five-limb implementation retained from the previous certificate.

Take floors of the separate face components after dividing by $2^{256}$ and of the nonnegative kernel entries after dividing by $2^{75}$. For the first operation only positive coefficients need an allowance. If their multiplicities sum to $m$ across both directions, including unit translations, the total error relevant to an upper bound before rescaling is at most
$$
 m 2^{256}D_g+ 2\cdot284\cdot2^{256+99+75}<4D^6/A.
$$
Indeed there are at most 284 columns and the signed truncated face entries have magnitude at most $2^{99}$ by the top digit test. The inequality is checked for every pair. The $2^{256}$ factor applies to the second error since the face entries are in reduced units. The resulting allowance is one scaled unit.

Write the truncated inputs in five digits of radix $2^{20}$. The absolute sum of face coefficients per direction is at most 341, using at most 35 positive copies, 33 base copies and 273 translation units. Repairs and upward jumps cannot both occur in one direction. The carry-adjusted face sums are smaller than $2^{29}$ in magnitude. Add $2^{19}$ to the signed top digit for the product and subtract its effect using the row sum of truncated weights. Each dot uses at most 284 products of unsigned 20-bit digits. Their sums are less than $2^{49}$, so binary64 gives exact integers in every order. At most five such results, the carry and the weight correction are combined at a digit, still below $2^{52}$. The code uses signed 64-bit values for this part.

For each of the two products $p$ use the upper multiple
$2^{100}(1+\lfloor p/2^{100}\rfloor)$. Call their sum $u$, with the bottom 100 bits implicit. For the conversion to units of $1/A$ the factor to be approximated before the final division by $2^{176}$ is
$$
 q=\frac{2^{61+256+75+190}}{4D^6}.
$$
Take the ceiling if $u\ge0$, otherwise the floor. Write the integer as $2^{30}q_H+q_L$. The whole part includes the integer parts of $uq_H/2^{160}$ and $uq_L/2^{190}$. The fractional calculation retains the first 30 bits of each remainder, adds three units at that precision, then rounds upward at the final 14-bit scale. This bounds both discarded tails. The carry into the top digit is included. Finally add the one-unit allowance above. The directed rounding of $q$ matters even when the true contact is negative.

The high input digit has magnitude below $2^{29}$ and $q_H<2^{32}$, $q_L<2^{30}$. Lower products with carries fit below $2^{52}$. The two top products with carries fit below $2^{61}$ and $2^{59}$. The whole part has magnitude below $2^{62}$ and the fractional adjustment below $2^{16}$. The code keeps the low 60-bit block separate, below $2^{61}$ even with carries. The final guard on the high limb bounds $|Z|$ by $2^{75}$.

#### The two projections

For clarity put $\kappa=\chi A\lambda$. Write $D_0(Y,X)$ for the two middle payments after applying $1-a$, using the appropriate transfer at each row. Write $D_r(V')$ for the adjusted exterior payment on $r$ plus the adjusted inward payment on $j$. Let $D_l(U')$ similarly refer to $l$ and $i$. All are nonnegative. With the incoming right profile fixed, the first signed calculation bounds
$$
 F_r(Y)=\mathbb E_X[Z(Y,X)-\kappa D_0(Y,X)]
       -\kappa\mathbb E_{V'\mid Y}D_r(V').
$$
The second comparison is
$$
 \mathbb E_Y[F_r(Y)-e_0]-\kappa\mathbb E_{U'}D_l(U')\le0.
$$
This order is valid because the two incoming messages have been conditioned on and the two exterior insertions are independent. The sum of the three expected charges is $B'$.

Each exterior output has 96 possible coordinates, four marks at each height from 14 below to nine above its anchor. On a signed average floor the 96 probabilities to multiples of $1/K$ and assign the missing mass to the largest of the 96 entries. This produces the 97th coordinate of the window. It gives an upper estimate for signed entries of either sign. For a nonnegative cost subtracted from a signed sum one can instead omit missing mass.

At $X\ge40$ the raw contact is zero. One may replace the central residual and the contribution to the law of $U'$ by zero. At $Y\ge40$ replace $F_r(Y)-e_0$ by zero. These are upper estimates. At the low plateau we may omit a central cost with clamped first argument. For a low second argument the bottom slot gives a lower estimate, with the transfer zero. All relevant distances in the price calculation fit in $[-120,120]$. Exterior leaders are in $[-67,53]$, exterior inputs in $[-66,53]$, and retained second outputs in $[-18,48]$.

For $G_i$ at height $-d$, retain all four output marks through relative level four. At higher levels only marks 0 and 1 occur and their probabilities are equal, by the free tail checks. Each merged atom uses the average of its two costs. There are $72+d$ positions for the right cost and 72 for the left. In `settled` the exterior fraction can depend on the merged mark. Both transfer computations are done **before** averaging. The tables cache only values depending on the indicated leader, mask and exterior profile. The right cache starts at anchor index 16 because that leader is zero and the lowest feasible anchor is $-38$.

The right profiles still requiring comparison are partitioned into groups. For a group take the componentwise maximum of the stored upper values for $F_r$ and the componentwise minimum of the two-step laws used for the subtracted left price. These extrema give an upper comparison for every member. If it fails, split the group into disjoint nonempty parts and repeat. An unresolved singleton rejects the entire certificate. Hints and coordinate selection affect only order and partition, never the acceptance rule.

#### Floating-point margins

Assume ordinary full-precision IEEE binary64 and binary32 operations, round to nearest. The certificate allows reordering of additions and fused multiply-adds. For precision $t$ use unit roundoffs $u_{64}=2^{-53}$ and $u_{32}=2^{-24}$ and put $\gamma_{n,t}=nu_t/(1-nu_t)$. In a sum of products, expand the contribution of each signed monomial with its own rounding factors. A product of $n$ such factors differs from one by at most $\gamma_{n,t}$. A full-precision dot of length $n$ costs at most $n$ factors per term. Underflow in binary32 is considered separately below.

**Nonnegative terms.** The tensor begins with downward integers at scale $10^{38}$. Past distance 72 extend the floored value geometrically. In the conversion to units of $\kappa$ apply the further factor $1-2^{-36}$. Entries below $2^{-40}$ may be dropped, as may two-step law entries below $2^{-66}$. The signed table coefficients are integers in billionths. Their sums with the unit numerator are formed exactly and remain positive. The quotients used to scale a payment are between $3/20$ and $37/20$. No subtraction between two approximated prices is needed to assign a transfer.

Each path from a price to a subtracted cost uses fewer than 512 binary64 rounding factors. The elementary conversions, ray factor, multiplication by a transfer fraction, sum of two prices, mark average and law conversions take fewer than 32. There is either one dot of length at most 88, or the two dots of lengths 96 and 72 for the last payment. Since $(1-2^{-36})(1+u_{64})^{512}<1$, the computed deductions are lower bounds. For a coordinatewise minimum of rounded laws, compare the selected value with the value for the individual member before applying the error bound. Rounding the law itself downward is unnecessary.

**Signed terms.** The adjustment used for an upper estimate is $x+\epsilon_t|x|$, formed in binary64 with $\epsilon_{64}=4.5\cdot10^{-14}$ or $\epsilon_{32}=2.2\cdot10^{-5}$. Allowing for representation and multiplication we can use $a_{64}=4.4\cdot10^{-14}$ and $a_{32}=2.1\cdot10^{-5}$ as lower bounds on the adjustment coefficients. The profile multiplier is $1+b_t$ with $b_{64}=0$ and $b_{32}=2^{-22}$, the latter from rounding $1+2\cdot10^{-7}$ to binary32. Both precisions satisfy
$$
 (1+a_t)(1-\gamma_{256,t})>1,\qquad
 (1-a_t)(1+b_t)(1+\gamma_{256,t})<1.
$$
Thus each positive term is protected from underestimation and a negative term from overestimation of its magnitude, even with cancellation.

For reconstruction of the scaled signed integer from four limbs, the first two combine exactly. Write the result as $2^{20}T+z_0$ with $0\le z_0<2^{20}$. If the three-limb prefix $T$ incurs error then $|T|>2^{53}$ and $|2^{20}T|\le2|Z|$. Power-of-two rescaling is exact. Including the last addition the error is at most $4u_{64}|Z|$. The adjustment before subtracting the central payment covers this.

Each subtraction of central or right cost, or of $e_0$, is followed by a new adjustment. Charge the subtraction to that adjustment. The first projection uses 97 terms. The second binary32 dot has 169 terms, the final 72 being nonpositive payments whose cost factors are first reduced by $1-\epsilon_{32}$. They obey the same negative-term inequality. The second binary64 comparison keeps the two dots of lengths 97 and 72 separate. A final rounded subtraction cannot reverse the sign of a strictly positive difference here. Besides each dot fewer than 20 factors cover all adjustments, input conversions, scalings and additive operations. This fits the budget of 256, even charging binary64 work within a mixed-precision comparison at the lower precision.

**Range.** A single unscaled payment is at most $1+20\cdot10^{-9}$. After the assignment its scaled value is below $2^{63}$ since
$(37/20)2^{75}(7062/10^8)(1+20/10^9)<2^{63}$.
The tensor prior to scaling is below $2\cdot10^{38}$. Intermediate preparation stays below $2^{140}$ and even absolute sums with weights bounded by two keep the projections below $2^{100}$.

Binary64 rounding preserves multiples of $2^{-s}$ in these ranges for $s\le1022$. The original profile grid is $2^{-60}$. The smallest positive kernel entry is at least $1/(2\cdot10^{52})$ before rounding, so grid exponent 230 suffices after conversion. The ray and scaling factors are normal. Thresholded prices multiplied by at least $3/20$ and, if necessary, halved, remain above $2^{-44}$ when positive. Grid exponent 100 suffices for these costs and the adjustment constants. Thus the right payment and the two-step law need at most 330 and 290, respectively. The initial signed adjustments and projection need at most 260. Even with two more adjustments and the last projection, exponent $330+100+100+60=590$ suffices. In particular the relevant nonzero binary64 results are normal.

For binary32 allow $2^{-126}$ additional absolute error at every rounding. Profile weights, retained payments and retained two-step entries are normal on conversion. Each absolute error in a signed conversion, multiplication or addition acquires a multiplier below four, including the profile weight. Four errors per term in 169 terms still cost less than $2^{-110}$. The initial maximum screen uses a threshold below $e_0$. Acceptance after adding 2.5 in the first binary32 dot implies the stored dot was below 11. Acceptance after adding two in the last dot implies it was below $-1$. Both margins dominate the absolute allowance. For a nonpositive second-window maximum no positive difference from $e_0$ was lost, since such a difference would give a stored value at least $1/2$ after adjustment. The omitted payment is nonnegative. The positive binary64 offsets are also conservative.

### 6. The reserve and the high free square

Write $T'=B'-B$ for the net transfer on one contact. We prove
$$
 C\le\varepsilon_*+\lambda B+\chi\lambda T',\qquad
 \varepsilon_*=10^{-46}. \tag{7}
$$
Relative to (6) this leaves $(1-\chi)\lambda B$ to pay for the allowance. Put $a_*=\min_{y<13}\alpha(y)$ over all masks and marks in the nonfree slots.

In a normalized rectangle an exterior anchor $z$ has $|z|\le54$. Its output differs from $z$ by at most one in expected absolute distance. The next insertion has expected distance at most two from the maximum of $z$ and its leader. The latter is nonpositive, with magnitude at most 16. Thus the maximum has absolute value at most $|z|$. The entering heights are at most 66 in absolute value. Consequently for every first argument $X'$ among the payments,
$$
 \mathbb E\,u(X'-h)\ge\rho^{66+|h|}
$$
by Jensen. The two arguments of an individual payment are independent.

* A nonfree exterior input supplies an exterior payment of at least $a_*\rho^{133}$ since its leader has absolute value at most 67. The code checks $(1-\chi)A\lambda a_*\rho^{133}\ge e_0$.
* If both inputs are free but one anchor is at most 16, its first output is at most 12 with probability at least $1/200$. This follows from the checked mass of a free displacement at most $-4$. Use the payment at the central leader zero with this second argument if it is the nearer central row. If it is the farther one, the intervening insertion keeps the output at most 12 with conditional probability at least $1/2$, by the checked probability of staying below or at the larger of input and leader. Hence the gain is at least $a_*\rho^{66}/400$ in expectation. The program checks that this too covers $e_0$ after multiplying by $(1-\chi)A\lambda$.
* A free anchor at least 49 makes the contact vanish. It remains to handle both free anchors in $[17,48]$. Here $T'\ge0$ by §4. We check the stronger $C\le\varepsilon_*+\lambda B$ directly.

For this last square, both exterior outputs are at least eight and have equal mass on marks zero and one at each height. In each of the 128 rows indexed by anchor and incoming mark let $W_0$ store the integer probability numerator of **one** of those two marks on heights from 8 through 39. Omitted higher outputs give zero contact, and omitting their nonnegative gains is safe. Sum each directional face and its opposite input matrix over the two marks before multiplying. Their product plus the transposed reverse product gives a signed matrix $J$ on the height indices. Only columns identically zero in the other factor may be removed.

Thus $W_0 J W_0^\top$ has contact denominator $4D^6D_g^2$. For each side take a lower estimate on the middle and inward payments by summing the gains on the first and the second insertion respectively, including both possible first-output marks. For the common factor of (1) take $\rho^{50}\rho^{|h|}$. This follows from Jensen and the distance bounds above, now with input heights at most 48. Leaving out the common $\rho^{50}$, the integer denominator of each side's estimate is $K D_g^2 25^{16}$.

The code checks divisibility and uses $W=W_0/D$. This divides the contact denominator by $D^2$ and the payment denominator by $D$. It first upper-bounds all sixteen mark pairs at each anchor pair by replacing $J$ by its entrywise positive part and $W$ by the componentwise maximum at that anchor. Use the smallest payment at each anchor. If necessary it then tests the exact signed product with individual payment bounds. Both comparisons clear denominators and round the positive $\varepsilon_*$ allowance downward. This proves (7).

### 7. From drift to a mean crossing estimate

The padded word has $n=N+2$ contacts. Section 4 gives a factor at most $1+\xi$ on $B$ and preserves $T'$ whenever the contact reductions require it. For a contact that already vanishes, $B+\chi T'\ge0$. On summing over the original word the net transfers cancel. The unadjusted charges occur at most three times. Using (4), (7) and the drift identity gives
$$
 \mathcal L F\le v_*=
 v+\tfrac14\left(n\varepsilon_*+
 3\lambda(1+\xi)\frac{1+2(n+1)\beta}{1-\delta}\right). \tag{8}
$$

For the true mean hitting time $H(A)$ from a reached set $A$ with $b$ boundary edges, the exponential race and source monotonicity yield
$$
 bH(A)\ge1+\sum_e H(A_e).
$$
Here $A_e$ is the enlarged successor of §1, containing the old set and the new destination. The waiting time to the first hit has mean $1/b$. The unused boundary clocks retain independent exponential laws. Since each successor strictly increases $A$, backward induction gives $H(A)\ge(\ell-F)/v_*$. At stopping this holds by $F\ge\ell$. At earlier states substitute the induction hypothesis and use (8).

For the initial potential let $\sigma^2=\sum k^2p(k)$. The recessed rows give a blank-equivalent input upon entering the central block and act freely after leaving it, since $10N>9T+20$. On the flat block `check_flat` verifies that two dense insertions agree in output height law above nine with one dense insertion followed by one independent $p$ step. The check covers all input heights through 22 and extends by translation since at 22 both steps are free. The first insertion reaches at most four. Subsequently the law is stochastically dominated by the iteration $x\mapsto\max(9,x+Z)$ with independent $Z$ of law $p$. This map is monotone, so the bound can be iterated on the height marginals. Reversing the increments bounds the resulting mean by $9+\mathbb E\max_{j\le 2w} S_j$ for the walk started at zero. At a first crossing of a positive level the conditional probability of finishing at or above that level is at least one half by symmetry. Summing over levels gives $\mathbb E\max_{j\le 2w} S_j\le\mathbb E|S_{2w}|$.

For even $m=2w>0$ write $\phi$ for the characteristic function of $p$. The integral representation of absolute value gives
$$
 \mathbb E|S_m|
 =\frac2\pi\int_0^\infty\frac{1-\phi(t)^m}{t^2}\,dt
 \le \sigma\sqrt{2/\pi}\frac{\Gamma(m+1)}{\Gamma(m+1/2)}
 \le \sigma\sqrt{(2m+1)/\pi}.
$$
Indeed $\phi(t)^m\ge(1-\sigma^2t^2/2)_+^m$ by the cosine bound and parity. Integrate by parts on the positive part and use the beta integral for the first inequality. Cauchy–Schwarz gives $\Gamma(m+1)^2\le\Gamma(m+1/2)\Gamma(m+3/2)$ for the second. With $\pi_0=3.1415926535897<\pi$, certified by the alternating arctangent sums in `price`, it follows that
$$
 B(w)=11+\Big\lceil\sqrt{(4w+1)\sigma^2/\pi_0}\Big\rceil,\qquad
 D(T,w,\ell)\ \ge\ \frac{\ell-B(w)}{v_*}. \tag{9}
$$
Here $B(w)$ is an initial allowance, distinct from the local payment sum.

### 8. From finite rectangles to the axis

For the minimum cost $Z$ of any nonempty finite family of finite edge sets we use
$$
 \mathbb E e^{-sZ}\le \exp[-\log(1+s)\,\mathbb E Z]\qquad(s>0). \tag{10}
$$
Here the cost of a set is the sum of its edge times. To verify (10), fix all times except one exponential $t$. Conditional on those times, $Z=a+\min(t,u)$ for some $a\ge0$ and $0\le u\le\infty$. Set $l=\log(1+s)$, $k=(1+s)l-s$, $r=e^{-(1+s)u}$. For $\operatorname{Ent}(f)=\mathbb E(f\log f)-\mathbb E f\log\mathbb E f$ direct integration gives
$$
\begin{aligned}
 &(1+s)e^{sa}\left(\operatorname{Ent}_t(e^{-sZ})
 -k\mathbb E_t[t\mathbf1_{t<u}e^{-sZ}]\right)\\
 &\qquad=(1+s)lr+(s-l)r\log r-(1+sr)\log(1+sr)\le0 .
\end{aligned}
$$
The expression is zero at both endpoints and its derivative is zero at one. Its second derivative $(s-l)/r-s^2/(1+sr)$ changes sign once, from positive to negative. This gives the inequality including the limiting cases. Apply entropy tensorization by iterating the conditional entropy identity and convexity of entropy. Each edge with $t<u$ belongs to every minimizing set. Thus for $g(s)=\log\mathbb E e^{-sZ}$ we have $sg'-g\le-k g'$. The ratio $g(s)/\log(1+s)$ is nonincreasing and tends to $-\mathbb E Z$ at zero. This proves (10). It extends to a countable infimum by dominated convergence using the cost of the first set.

Use $R=21\cdot10^{22}$, $T=5R$, $N=10R$, $c=1.609438$ and set
$$
 1/s=\left\lceil\sqrt{2R/(v_*c)}\right\rceil,\quad
 a=41/s,\quad X=4R-a,\quad Y=4R.
$$
For $z=s/(2+s)$ put $q=2(z+z^3/3+z^5/5)\le\log(1+s)$ by the positive series. The exact result is
$$
 L=10^{-14}\left\lfloor10^{14}\,
 \frac{q(X-B(R))/v_*-c}{sX}\right\rfloor
 =0.40169467647217 .
$$
Writing $\theta=sL$, the program confirms $1/s=323769219067$,
$B(R)=684781142641$ and $B(R+a)=684781142663$. Integer and rational comparisons verify
$$
 q(X-B(R))/v_*\ge\theta X+c,\qquad
 q(Y-B(R+a))/v_*\ge\theta X+c+16,\qquad
 \theta(X-2R)\ge40.
$$
Positive Taylor sums also give $e^c>5+2e^{-16}+13e^{-40}$.

Take simple paths from zero to $(kX,0)$. Removing loops does not increase time. Center a square of radius $T$ at $(-R-a,0)$. Stop recording once the target is at most $T$ to the right of the current center or after $2k$ marks. Otherwise follow the path to the boundary. Record the side and the nearest tangential coordinate $b$ in $\{-4R,-2R,0,2R,4R\}$, breaking ties deterministically. Move the center by $(\pm X,b)$ on a horizontal exit and by $(\operatorname{clip}(b,-X,X),\pm Y)$ on a vertical exit.

Rounding leaves the current point in $[-R-a,R+a]\times[-R,R]$ relative to the new center. After rotating or reflecting each piece eastward, place its old center at $(-R-a,0)$ for a horizontal crossing and $(-R,0)$ for a vertical one. The piece starts in the corresponding source of half-width $R$ or $R+a$, stays inside the finite rectangle, and reaches column $X$ or $Y$.

For a fixed list of marks the comparison rectangles are deterministic. The pieces of any such path have disjoint edge sets. Hence its cost dominates the sum of the crossing minima pointwise, and this lower bound holds for the infimum of costs of paths with that list. Expectations therefore add on the lower-bound side even if comparison rectangles overlap. Apply (10) to the whole path family for a list.

Write $D_j$ for the mean crossing cost for mark $j$ and $d_j$ for its horizontal displacement. Let
$$
 A(t)=\sum_{j=1}^{20}\exp(td_j-\log(1+s)D_j).
$$
Five east and two vertical marks have displacement $X$. The other thirteen are at most $2R$. By (9) and the comparisons above, $A(\theta)\le1$ and $A(0)\le20e^{-\theta X-c}\le e^{-\theta X/2}$. A list shorter than $2k$ must advance at least $(k-1)X$. By Jensen, (10) and summation over lists, the unrestricted time $T_m$ to $(m,0)$ satisfies
$$
 e^{-s\mathbb E T_{kX}}\le
 e^{-\theta(k-1)X}\sum_{j=0}^{2k-1} A(\theta)^j+A(0)^{2k}
 \le 2k e^{-\theta(k-1)X}+e^{-k\theta X}.
$$
Taking logarithms, dividing by $skX$ and using the subadditive limit of means gives $\mu(e_1)\ge L$.

## Upper bound from a positive drift on retained records

For this endpoint the new coefficients give speed numerator $s=244723785338783178$ at scale $B=10^{17}$. The method uses [the eleven retained masks](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1184) with the currents, finite-label reduction and threshold transfers developed through [mahdip72-3](https://github.com/mahdip72/left-to-solve-biology/commit/62463e47c3693069d45e26a9f13e6835f3d7aac6). The upper and lower calculations have separate notation and separate integer tables.

### U1. Reaching the axis

A record consists of consecutive nonempty rows spanning row zero. In a row with rightmost site $h$, keep $h$ and those $h-j$, $1\le j\le4$, for which bit $j-1$ of the mask is zero. Index the eleven masks from zero in the order
$$
 (8,9,10,11,12,13,14,15,0,4,6).
$$
Start with the four sites from $-3$ to zero in row zero. Use four arrows from each retained site, including loops in the space of records and repeated transitions. Insert the destination in the receiving row, updating the leader. Forget lags greater than four and, if needed for the list, forget lag four too. On insertion outside the existing rows, start a new row with the destination alone.

Let $S$ be the retained set, $w$ the number of rows, $X$ the greatest leader and $m=4|S|$. Now $\mathcal L$ sums increments over the $m$ arrows. Both $w$ and $X$ are nondecreasing with steps of size at most one. We have $m\le20w$ and $\mathcal Lw\le10$ by the number of sites at the two ends.

For a fixed target $z$, let $H(S)$ be the true expected passage time from $S$ to $z$ in the original model on the infinite lattice. If $z\notin S$ the exponential race gives
$$
 \sum_{p:S\to S^c}\left[H(S\cup\{\operatorname{dest}p\})-H(S)\right]=-1 .
$$
First use a finite box containing the immediate neighbors. The least time over the boundary edges has mean reciprocal to their count and uniform index. Upon this first arrival, residual times on the unused edges of the boundary are fresh exponentials by memorylessness. Each undirected edge needs to be revealed only when its first endpoint is reached. This is shortest-path exploration and gives the stated identity in the box. Take expanding boxes by domination by the cost of a fixed path. Since the record after each arrow is a subset of the enlarged set, $\mathcal LH\ge-1$. This also holds for $z\in S$ by nonnegativity.

Write $v=s/B$. Suppose a potential on records satisfies
$$
 \mathcal L F\ge v,\qquad F\le X+C_\eta+\eta w/2\quad(\eta>0).
$$
Choose an arrow uniformly at each step and charge $1/m$ before moving. Let $\tau$ be the first step with $X=n$, $n\ge1$, and let $A_t$ be the accumulated charge up to $t$. For $t=\min(\tau,k)$ summing conditional expectations gives
$$
 v\,\mathbb E A_t\le \mathbb E F_t-F_*,\qquad
 \mathbb E w_t\le 1+10\mathbb E A_t ,
$$
where the star denotes the initial state. All quantities at bounded times range over a finite set. Hence
$$
 \mathbb E A_t\le(n+C_\eta+\eta/2-F_*)/(v-5\eta)
$$
for $0<5\eta<v$. Monotone convergence gives the same bound at $\tau$. If $\tau$ were infinite, then $w_i\le i+1$ would give the divergent harmonic lower bound $\sum_i1/(20(i+1))$ for the charges. Thus $\tau$ is almost surely finite and $\mathbb E w_\tau<\infty$.

The same calculation gives $H(S_*)\le\mathbb E[A_t+H(S_t)]$. A path from any rightmost site bounds the second term by $\|z\|_1+n+w_\tau$, permitting passage to $\tau$. Choose one rightmost site $(n,J)$ deterministically at stopping. Starting from the origin costs at most three extra in expectation to reach the initial segment. Write $h(u,z)$ for the true mean between single sites. Translating the comparison to $u$, and averaging with its vertical reflection, gives
$$
 h(u,z)\le3+\mathbb E A_\tau+\mathbb E h(u+(n,D_1),z)
$$
with $D_1$ equal to $J$ times an independent uniform sign. We can iterate the deterministic inequality for means using independent copies of $D_1$. A vertical route at the last step then gives
$$
 h(0,(kn,0))\le k(3+\mathbb E A_\tau)+\mathbb E\big|\sum_{i=1}^kD_i\big|.
$$
Symmetry and integrability make the last term $o(k)$. For example, after division by $k$ the contribution truncated at magnitude $R$ is bounded by $R/\sqrt{k}$, and the rest by the first absolute tail moment. Sending $k$ and then $n$ to infinity and finally $\eta$ to zero gives $\mu(e_1)\le1/v$. Fatou's lemma suffices to compare the deterministic limit with the limit inferior of the means.

### U2. A potential on messages

Put $A=10^{12}$ and $D=10^{16}$. At each integer level use three channels indexed by $3x+c$, $c=0,1,2$. Write $e=(1,0,0)$ for the constant blank, $\Pi$ for projection onto channel zero and $s_x(t)=e\mathbf1_{t\ge x}$. There are three marks $i=0,1,2$. An atom at $x$ of mark $i$ is $s_x$ with the auxiliary channels at $x$ replaced by $\ell_i-\beta_1,m_i-\beta_2$, where $\ell=(1,-1,0)$, $m=(1,1,-2)$ and $\beta_j$ is `bias[j]` divided by $A$. Ordinary messages are finite probability mixtures. For scalar jump $d$ and auxiliary entries $y,z$, direct substitution recovers the three masses at that level as
$$
 p_i=d/3+\ell_i(y+\beta_1d)/2+m_i(z+\beta_2d)/6 .
$$

Use the symmetric convolution $P$ with the matrix at index $b+7$ of `steps`, divided by $D$, acting on the input at $t-b$ for $|b|\le7$. At the two extremes only the scalar-to-scalar tap can be nonzero. The scalar taps form a centered probability law. In particular $\Pi Pe=e$.

For row $r$ of mask index $u$ and leader $h_r$ use $G_r=K_rP$. Relative to $h_r$, $K_r$ has the symmetric block from `sites[u]` divided by $B$ on scalar levels $-3$ through 6 and auxiliary levels 2 and 3. Outside the block it is zero through level 6 and is $\Pi$ above 6.

The verifier applies the mass formula to $G_r$ on ordinary atoms of all three marks at relative levels $-10$ through 14 for every mask. It also checks 15 with mask index zero. The masses on relative levels $-3$ through 22 are nonnegative and sum to one. For all inputs through $-10$ the convolution reads the same as $Pe$ on the block and above, including equality by the extreme tap condition. From 14 on the block reads zero and the output is a translate of the free law $\Pi P$ on an atom. This covers all inputs, including blank.

For the ordered rows let $f=G_1\cdots G_w e$ and
$$
 F=\langle Pe,s_0-f\rangle.
$$
The difference has finite support. An atom contributes its level plus a bounded mark cost. Put $H=X+14$. There are no jumps above $H$ after the first insertion into blank. At subsequent insertions every jump strictly above $H$ sees only the previous scalar distribution convolved with the scalar taps. Indeed the convolution at both consecutive levels reads above the auxiliary support. For a centered step $\xi$ with those taps,
$$
 \mathbb E(x+\xi-H)_+^2
 \le\mathbb E((x-H)_++\xi)^2
 \le (x-H)_+^2+49.
$$
The second moment of the excess is therefore at most $49w$. Cauchy–Schwarz gives $F\le X+14+C_0+7\sqrt w$, sufficient for U1 with $C_\eta=14+C_0+49/(2\eta)$.

### U3. Changes and currents

Form the message entering from either side of a row or a pair by processing exterior rows from the outside toward the cut. On inserting at $x$ let $\Delta_r(x)=K_r-K_{r'}$, where $r'$ is the updated row. If the incoming messages are $a,b$, transposition against the finitely supported change in the product gives increment $\langle Pa,\Delta_r(x)Pb\rangle$ in $F$. Define
$$
 H_r=\sum_{j\in J_r}[\Delta_r(h_r-j-1)+\Delta_r(h_r-j+1)],\qquad
 D_{rt}=\sum_{j\in J_t}\Delta_r(h_t-j),
$$
where $J_r$ is the list of retained lags of row $r$.

Let $U_k f(x)=f(x+k)-f(x-k)$ and $S_k=\Pi U_k$. Divide the eight shift entries and four projected shift entries by $B$ to give $c_k,w_k$. The speed checked in the program is $v=\sum k c_k+\sum k w_k$. For every raw specification $(b,i,j)$ map channel $j$ at $x+b$ to channel $i$ at $x$ with the listed weight divided by $B$. Sum these maps and subtract the transpose to form $V$. It is skew and uses only auxiliary channels at shifts of magnitude at most 12. Define
$$
 J(a,b)=\sum c_k\langle Pa,U_k b\rangle+
         \sum w_k\langle Pa,S_k P b\rangle+\langle a,V b\rangle.
$$
Everything paired with a background value has finite support. The convolution commutes with shifts, and transposition against finite differences gives
$$
\begin{aligned}
 \nabla_rJ(a,b)&=J(a,G_r b)-J(G_r a,b)\\
 &=\langle Pa,(N_r+B_r)Pb\rangle
   +\langle a,V G_r b\rangle+\langle b,V G_r a\rangle,\\
 N_r&=\sum c_k(U_k K_r-K_r U_k),\\
 B_r&=\sum w_k(S_k P K_r-K_r P S_k).
\end{aligned}
$$
The two auxiliary terms have the same sign here. $N_r,B_r$ are symmetric. Outside relative levels $[-11,14]$ and $[-14,17]$ respectively the output vanishes, since there the block and its shifts see either zero or only the scalar projection, where the terms cancel. By symmetry these are also input windows.

The two flux arrays divided by $B$ specify skew matrices $Y_r$ and $Z_r$ by putting opposite entries in the transposed positions. Their level supports lie in $[-4,8]$ and $[-11,15]$ relative to the leader. Let $p_r(a)$ be the masses of scalar jumps grouped in the listed bins. Use endpoint differences of the scalar channel beginning from zero, including the upper cutoff in the final bin. The first bin extends down indefinitely and receives the entire blank. Let $L_u$ be the integer skew table for these bins divided by $B$. Put
$$
\begin{aligned}
 E_r(a,b)&=2\langle Pa,H_rPb\rangle +4\langle Pa,Y_rPb\rangle
          +4\langle a,Z_r b\rangle+p_r(a)^\top L_u p_r(b)-\nabla_rJ(a,b),\\
 L_{rt}(a,b)&=E_r(a,G_t b)+4\langle Pa,D_{rt}P G_t b\rangle,\\
 C_{rt}(a,b)&=L_{rt}(a,b)+L_{tr}(b,a).
\end{aligned}
$$
When combining the two orientations, the terms in $V$ directly between $G_r a$ and $G_t b$ cancel. The remaining ones are $-\langle a,V G_rG_t b\rangle$ and the term in reverse order.

### U4. End rows and the drift identity

At an exposed end with real row $t$, put a virtual singleton $r$ at $h_t-40$. Evaluate $C_{rt}(e,b)$ with $b$ the inward message. Since $PG_t b$ vanishes below $h_t-10$, the low row's horizontal, skew and current terms vanish and $K_r PG_t b=\Pi PG_t b$. The low message $G_r e$ agrees with blank on all high reads. An arrow from below cannot affect the high row. Each arrival from the high row replaces the virtual row by the appropriate singleton $n_j$ at column $h_t-j$. Thus
$$
 C_{rt}(e,b)=E_t(b,e)+4\sum_{j\in J_t}\langle Pe,(\Pi-K_{n_j})PG_t b\rangle .
$$
At the beginning of the product, $\langle Pe,f-\Pi P f\rangle=0$ for an ordinary message $f$. This follows from centering for $s_0$ and from transposing the finitely supported difference $f-s_0$ using $\Pi Pe=e$. At the other end $G_tG_r e=G_t e$. Transpose against the change to $n_j$ to recover the same birth contribution. Thus this convention counts precisely the vertical births, also for a one-row record.

Sum over the two ends and all internal cuts. Horizontal steps occur twice with coefficient two, vertical steps once with coefficient four. The three skew forms cancel between the two orientations and each row contributes twice the negative of its symmetric current difference. The differences telescope to $J(e,f)-J(f,e)=2v$. Indeed $J(f,e)=0$ and a scalar step difference sums to $2k$ at shift $k$, while differences of auxiliary entries sum to zero. Hence
$$
 \sum_{\text{cuts}} C=4(\mathcal L F-v). \tag{11}
$$

#### Transfers using an actual neighbor and the incoming threshold

The data also redistribute terms across the two cuts of each row. For a selected read height $h_r+k$ with $0\le k\le12$, label neighbor $s$ of $r=(h_r,u)$ as follows. If its mask is $w$ and relative leader $z=h_s-h_r$ lies in $[k-6,k+3]$, set
$$
 i=1+11(z-k+6)+w .
$$
Otherwise set $i=0$, also for an absent neighbor. Use the same rule to obtain $j$ for the other neighbor $t$.

Let $D[i,j]$ denote the integer skew table at $(k,u)$ given by the bond entries. Let $\theta_i(p)$ be the selector for relative input threshold $p$ at that neighbor. It vanishes outside $[-8,13]$ and at label zero. Unspecified entries are zero. For the law entering $s$, write $\alpha_{p,c}$ for the mass at threshold $h_s+p$ and mark $c$. Let $y_s(p,c)$ be the scalar read at $h_r+k$ after applying $G_s$ to that atom. Put
$$
 Y_s=\sum\alpha_{p,c}y_s(p,c),\qquad
 Q_s=\sum\alpha_{p,c}\theta_i(p)y_s(p,c).
$$
For a blank entering an actual neighbor use $p=-10$ and mark zero. For an absent neighbor take $Y_s=1,Q_s=0$.

Add the following term to the contribution of $r$ to its cut toward $t$ at each selected height,
$$
 \frac{D[i,j]Y_sY_t+Q_sY_t-Y_sQ_t}{B}.
$$
At the cut toward $s$ the two neighbors exchange roles. The term changes sign exactly, including at the two ends. Thus (11) continues to hold. No inference of an input threshold from its image is made. The terms are bilinear on the incoming laws at the two neighbors.

For the finite check, fix the opposite label $j$ and set
$m=\min_i(D[i,j]+\min_p\theta_i(p))$, including zeros. For an atom $b$ entering $t$ at relative threshold $q$, write $X_b=BAD\,(G_t b)_0(h_r+k)$, with $D$ here the convolution scale. The coefficient in the numerator at exterior input $p$ splits as
$$
 D[i,j]+\theta_i(p)-\theta_j(q)
 = (m-\theta_j(q))+(D[i,j]+\theta_i(p)-m).
$$
The first part is nonpositive by the zero diagonal. Multiply it by $10^{77}X_b$ on rows of the raw sheet whose threshold is at most $h_r+k$. The second is nonnegative. Multiply $10^{77}$ times this part by the cumulative mass of the exterior law at the read. It is paired with the projection of $X_b$ on the opposite side. The scale follows from $10^{77} B(BAD)=10^{139}$. The program computes both coefficient differences in integers. Each table entry has magnitude at most $B/16$, so the signed coefficient is bounded by $3B/16$ and the nonnegative one by $B/4$. The exact threshold on the opposite input is obtained by subtracting 21 from its zero-based level index, with clipping to $[-10,15]$ harmless outside selector support.

### U5. Finite reduction

Order the two central leaders as $h_r\le h_t$. For $h_t-h_r\ge19$ the low row can be changed independently of the contact, at fixed exterior messages, provided the gap remains at least 19.

Indeed $Q=K_t P K_r=K_t P\Pi$ since the lowest possible read of $K_r$ is $h_t-10$. Also $G_rG_t b=\Pi PG_t b$. Low horizontal and skew terms vanish because $PG_t b$ is zero through $h_r+8$ and $G_t b$ through $h_r+15$. At the high row $G_r a=\Pi Pa$ on reads from $h_t-11$ up, and $PG_r a=P\Pi Pa$ on reads from $h_t-4$ up. There are no effective arrivals from the low row into the high one. Arrivals from the high row create singletons independent of the low row, using $\Pi PG_t b$ for the old term.

For the two commutators in U3 expand the products, writing $B_{rk}=S_k P K_r-K_r P S_k$ at a single shift. The cancellation identities are
$$
\begin{aligned}
 K_t P[U_k,K_r]+[U_k,K_t]P K_r&=[U_k,Q],\\
 K_t P B_{rk}+B_{tk}P K_r&=S_k P Q-Q P S_k .
\end{aligned}
$$
The surviving auxiliary term is $-\langle b,V G_t\Pi P a\rangle$, using $V\Pi=0$. For the extra transfers the low row's high-side read vanishes, and then so does the corresponding threshold-weighted read by nonnegativity of the raw masses and reads. In the other orientation the low row has label zero and selector zero. Its scalar read is just that of $Pa$ above the low block. At a virtual boundary this read is one. Thus for a gap above 20 raise the low row to gap 20 and use mask index zero, keeping the same contact.

Translate the central leaders to $0,d$ and order the two masks at ties. There are $66+20\cdot121=2486$ triples. On either side let $h$ be the corresponding leader, $H=d$ and $\delta=H-h$. Direct exterior reads require $[h-14,H+17]$ and convolved exterior reads require $[h-14,H+24]$. To see the upper limits, a changed block reaches at most the new leader plus six. The currents have the windows from U3. The output of $V K_r$ uses relative levels $[-10,15]$. Reading $P G_r a$ through $H+17$ uses $G_r a$ only through $H+24$. Below its block the site operator gives zero. Thus raw levels $[h-21,H+31]$ suffice. A threshold through $h-21$ gives blank on all relevant reads, including at equality by the extreme tap condition. Thresholds above $H+31$ give zero. For the incoming selector the former case gives the same opposite read as applying the row to blank, which need not equal one. In the latter case the read vanishes.

#### Which pairs of exterior labels are necessary?

For connectivity only, add the ray $x\le h_r-4$ to every row. Every retained site has a path to one of the rays in the resulting set. This holds at the start. Each update keeps all the old completed sites, since discarded ones fall on the new ray, and adds a site next to an old one. Raising a row and filling it through its leader with mask index zero preserves these paths, since even at lag four the ray is present. Adding such a row at a missing end has the same property.

In the two central rows and their two immediate exterior rows, form the graph of occupied sites at lags zero through three using nearest-neighbor edges. Each component requires an exit. Allow an exit at lag three, at a site meeting a ray of an adjacent row, or at an exterior site that might meet the next row outward. We derive the last test using the threshold of the message that enters the exterior row.

Let $s$ be that immediate exterior row and $q$ the next one out. An atom from $G_q$ at $x=h_s+p$ implies $h_q\le x+3$. If $x\ge h_q+2$, we can use $h_q\le x-2$. Below $h_q+2$ there is only a scalar jump, so keep that jump together as a special mark if required. An outward exit at lag $k$ is allowed for $-k\le p+3$ with a special mark and for $-k\le p-2$ with an ordinary one.

A special mark is needed only if $s$ has an occupied lag $k\le2$ with lag $k+1$ missing and $p-2<-k\le p+3$. Indeed a component losing its last exit under the stronger rule must have a largest exterior lag satisfying these conditions. Lag three would already give an exit. The finite list has 47 mask-threshold pairs, all with $-5\le p\le1$. In these cases take the U2 mixture for jump one and both auxiliaries zero, checking divisibility in integers. The same threshold applies to every mark in that mixture. Elsewhere the scalar jump may be resolved into ordinary marks before the test.

When $q$ is absent, or $p\le-10$, take threshold $-10$ and mark zero. No relevant outward edge can be lost. At 14 fill the exterior row through its leader. At $p\ge15$ replace it by a filled row at $x-15$ using threshold 15. These operations preserve its output law and only fill or raise the row. For a positive transfer read at $h+k$ and $p\ge14$ one must have $h+k\ge h_s+7$ before and after replacement, so both exterior labels are zero in that transfer. If the scalar read vanishes the corresponding weighted read vanishes too. At $p\le-10$ the selector is zero. This proves that the reductions preserve the additional terms.

Initially there are $25\cdot11\cdot3+3=828$ ordinary laws. Identical marks at $-10$ free 22 slots, and identical masks at 14 free 30 more. The code checks these equalities and replaces 47 of those slots by the special laws. If $z=h_s-h>34+\delta$, the lowest output is above the raw window, so that side contributes zero. For $z<-43$ the output lies entirely below $h-21$ since the highest level is at most $h_s+22$. Use a filled row at $h-43$, input threshold $-10$ and mark zero here and for a missing row. It acts as blank on the relevant reads, including the physical label zero and scalar one for the transfers.

For a computational test, first find components within the central and exterior row on each side separately. Mark those already having exits. An unmarked component containing no central site invalidates that side. Record the central lags of each remaining unmarked component. Across the central link join equal columns, allowing exits to already marked components or to rays. A negative opposite lag means no link. Every resulting component must reach an exit. Clipping the special $p$ or the ordinary $p-5$ to $[-6,-3]$ before adding three does not change the test at lags zero through two. Grouping left signatures with identical sets of allowable right signatures gives disjoint rectangles. Connectivity is used only as a necessary condition.

### U6. Projected comparisons

For each central triple form a sheet of the contact values on ordinary atoms in increasing level and mark order. There are $159+3d$ rows and 159 columns. The common integer scale before exterior projection is $A^2 B^3D^4=10^{139}$. Signals $a,Pa,G_t b,P G_t b$ have scales $A,AD,BAD,BAD^2$ respectively. For the three matrix contractions in `forward` the matrix scales are

| Inputs | Scale | Included terms |
|---|---|---|
| $Pa,PG_t b$ | $B^2 D$ | All changes with their rates, convolved flux and the negatives of the two symmetric current matrices |
| $a,PG_t b$ | $B^2 D^2$ | $-VK_r$ |
| $a,G_t b$ | $B^2 D^3$ | Four times the raw flux |

The bin term uses a row of scale $AB^2D^3$ and endpoint differences of scale $BAD$. Add the transpose of the reverse direction and the signed threshold contributions of U4. The site-change square reaches at most 26 above the old leader, so $[-14,26]$ contains the operators. The assembly window $[-35,39]$ covers intermediate reads. For the further convolution on a site output the code keeps scalar inputs through level 53, since the last output at level 46 reads at most seven farther. The only nonzero auxiliary inputs are at levels two and three. Restricting a matrix update to the rows and columns of its nonzero entries and caching exact repeated products does not change any coefficient or multiplicity.

Each exterior law has 78 integer masses, over levels $-3$ through 22, summing to $M=6BA^2D$. At slide $j=z+43$ with $0\le j<78+\delta$ send mass number $i$ (zero-based) to $\max(0,3j+i-75)$, dropping indices $\ge159+3\delta$. This implements the low blank and high zero cases. The two exterior projections and nonnegative remainders therefore give the full contact times $10^{139} M^2$. The verifier accounts for 11,728,151,113,536 pairs before the connectivity test and checks **3,900,739,005,715** admissible pairs in 2,601 rectangles. Since all mixture weights are nonnegative, a nonnegative sign on these pairs suffices for (11), hence for the upper bound.

### U7. Arithmetic of the sign test

Use round-to-nearest IEEE binary64, with ordinary full-precision dot products. This permits reordering of sums and fused multiply-adds. Write $u=2^{-53}$ and $\gamma_j=ju/(1-ju)$ as in the lower calculation. The following allowances protect the sign even under severe cancellation.

**Contact sheet.** Assemble all kernels, operators and laws in integers before conversion. For an exact entry $Z$ of the signed sheet, expand each contraction into monomials and keep individual arrow contributions separate. Let $T$ be the resulting sum of absolute values. The second contraction uses absolute values throughout, including separate absolute arrow updates. The signed parts of the physical transfers are nonpositive, so subtracting their signed values adds their absolute values to the majorant.

There are at most three input conversions, 15 arrow updates, two dots of length at most 123 or a bin dot of length at most 27, and the final additions including at most eight signed terms. Even charging twice the dot lengths uses fewer than 600 rounding factors per monomial. Thus
$$
 |\widehat Z-Z|\le\gamma_{600}T,\qquad
 |\widehat T-T|\le\gamma_{600}T .
$$
Subtract $e_0\widehat T$ with $e_0=2^{-42}$. The excess over $Z$ after the rounded subtraction is bounded above by
$$
 \left[\gamma_{600}+u(1+\gamma_{600})
  -e_0(1-u)(1-\gamma_{600})\right]T\le0 .
$$

**Projecting nonnegative masses.** In an exterior law, the triples at 24 of the 26 heights are integer multiples of one fixed nonnegative vector whose entries sum to $6A$. The program checks these identities in integers. Keep the other six entries individually. This leaves 30 terms instead of 78. The three-way combination is performed on the corresponding input values before contraction. In the low padding every coordinate sees the first row, and in the high padding every coordinate sees zero.

Let $a=2^{-44}$ and $d(x)=\operatorname{fl}(x-a|x|)$. This is monotone and commutes with taking minima. Apply it to signed sheet entries before each projection. In the first projection, at most four already selected nonnegative products can be included as extra dot entries, using $d$ on the opposite vectors. In the second projection or a preliminary screen, debit each added nonnegative product separately. On a nonnegative input, multiplication by $1-a$ gives the same rounded value as $d$ on these grids.

For nonnegative weights $w_i$, signed inputs $x_i$ and extra nonnegative terms $q_j$, the resulting excess over the required sum is at most
$$
 [\gamma_{160}(1+a)-a]\left(\sum_i w_i|x_i|+\sum_j q_j\right)\le0.
$$
Indeed each signed monomial has the indicated debit and each nonnegative correction receives a factor $1-a$. The longest main dot has length 34. Charging even twice its length leaves room for the initial conversions, triple combination, scaling, products and remaining additions. The path through the auxiliary projection of a scalar vector has a dot of length 30 and uses fewer than 80 factors to that point and fewer than 160 in total. The cumulative masses and coefficient differences are first computed in integers. For a minimum over a group, compare the selected nonnegative factor with each member's computed factor before applying the relative estimate. The minimum need not be attained by the same member for different terms.

**Range.** The conversion check keeps exact input magnitudes below $L=2\cdot10^{95}$. Even $1000\cdot123^2 L^3$ leaves room for rounding below $10^{294}$. Checked sheet entries have magnitude below $2\cdot10^{149}$. Each projection grows the bound by at most $2M$ including rounding. The split heuristic uses the first projection and at most one more factor of this size. The two coefficient parts after multiplication by $10^{77}$ are bounded in magnitude by $2.5\cdot10^{93}$ and $5\cdot10^{93}$ respectively. The opposite scalar entry before projection is at most $10^{45}$. Thus the two factors in a correction before its final product are below $4\cdot10^{151}$ and $7\cdot10^{102}$. Projections and split scores stay below $10^{267}$. Rounded integer inputs, products and sums remain multiples of one before the debits. The successive binary scalings refine this grid at worst to $2^{-42}$, $2^{-86}$ and $2^{-130}$. A split midpoint costs at most one more bit. All nonzero values on these grids are normal.

### U8. Coverage of the comparison

If the lower sheet is nonnegative, the nonnegative extras need no testing. Otherwise consider the columns with negative values. The coordinatewise minimum on these columns is a lower bound for each. Its projection with a nonnegative law, if nonnegative, discharges that law against the whole opposite side. The program can partition the negative columns into blocks and repeat the same test on each block, including the extras that are already determined. For a block $J$, nonnegative physical factors $F_h$ and corresponding vectors $X_h$, the bound used for every $\ell\in J$ is
$$
 \sum_i w_i\min_{j\in J}Z_{ij}+\sum_h F_h\min_{j\in J}X_{hj}
 \ \le\ \sum_i w_i Z_{i\ell}+\sum_h F_h X_{h\ell}.
$$
Additional omitted columns and corrections are nonnegative. Skipping a preliminary screen leaves more cases to verify.

The program can choose either side for the first projection. For the remaining vectors take the coordinatewise minimum over a group, together with separate minima for the projected extra vectors. Compare against every allowed opposite law. A window with no negative entry needs no comparison. For other windows one can omit the remaining extra costs if the uncorrected answer already has the required sign. In the sparse path with $m$ groups the flattened index $((b m+j)828+c)$ identifies group $j$ and address $828\,\mathrm{sel}[b]+c$. Test only allowed negative entries and include zero when taking the group minimum. This preserves each negative minimum, which is all that matters. A tie affects only the choice of splitting coordinate.

A failed group splits into two nonempty groups, moving addresses, projected values and extra vectors together. The two sets exchanged to place the high entries first have equal size and are disjoint. The code bisects if all decisions agree. For an individual rectangle a failing singleton aborts.

For efficiency the program may check a batch of gaps with maximum $D_0$ at once. With $b=D_0-d$, shift each left slide by $b$ and prepend $3b$ copies of the first sheet row. For a mass originally sent to $\max(0,t)$ with $t=3j+i-75$, the new address $\max(0,t+3b)$ reads the same entry. High truncation is equivalent since the limit increases by the same amount. Right addresses need no shift.

After alignment use the coordinatewise minimum over sheets and the two separate unions of allowed law sets. This tests a superset with lower prices. For nonnegative remainders keep only as many terms as occur in the shortest list, matched by position. Take minima of the factors separately, with the same left padding for a vector and the slide shift for a label table. A table imposes no constraint at slides preceding its shift. This is conservative term by term on every original rectangle, regardless of which members supplied the minima.

Finally a failed small batch group may be deferred. The code checks that the counts discharged and deferred sum to the number remaining. Intersect each original rectangle with the deferred addresses on that side, undoing the slide shift when appropriate. The intersections undergo the individual checks with no deferral. This establishes nonnegativity on the entire required set and completes the upper comparison.

## Reproduction and credit

The two verifiers share imports but have separate data, scales and proof arguments. The program requires Python 3.12, NumPy 2.2.6 and enabled assertions. It sets the numerical libraries to one thread. It needs no other files, external optimizer, network access, random seed or input. The embedded compressed strings are JSON integer arrays. The last line contains the interval in rational notation. Diagnostic times or floating-point approximations printed to standard error have no role in the comparison of endpoints.

The immediate source for the program, the drift estimates and the arithmetic arguments is [mahdip72-3](https://github.com/mahdip72/left-to-solve-biology/commit/62463e47c3693069d45e26a9f13e6835f3d7aac6) on the Left to Solve desk, candidate #23509. I verified the three original files at that commit. The previous run.py has SHA-256 `1eb56a5444e48a4136b70c9b5b7d5f9e3854b7f1497f77fc985f44b0ffdf42cf`. I adapted its integer tables, operator and law constructions, arithmetic bounds, projection and grouping code, with the changes described above. The proof here makes the new transfer checks explicit. The computational comparison is with that public candidate, irrespective of later decisions on its associated PRs.

For the lower calculation the earlier work includes

* [Jerry1-cell, desk #23398](https://github.com/Jerry1-cell/left-to-solve-biology/commit/8b11479854b1ae4538b9fbbd9b7a68209ee0cecc) for the scaled current and skew entries, [C3lly91, PR #1502](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1502) and [winsid96, PR #1517](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1517) for the six comparisons.
* [mahdip72, PR #1523](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1523), [mcmorrod-web, PR #1457](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1457), [Alex-Bouchet, PR #1361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1361), [justinehler, PR #1339](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1339), [mcmorrod-web, PR #1333](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1333) and [justinehler, PR #1312](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1312) for the four-mask tables, finite comparisons, fixed end rows, payments and crossing construction.
* [tanaeem-moosa, PR #1285](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1285) and [PR #1277](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277), including the earlier work of 0thomas, Tysxnj, cornels-lab, [mellon6767](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1252) and [Anton Standrik](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220).

The upper calculation also uses the approach of [s-d-h, PR #1184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1184), [justinehler, PR #1329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1329), [Anton Standrik, desk #22239](https://github.com/astandrik/left-to-solve-biology/commit/ea7a125c0040b7586f3b02e620bf318d6b5acf57), mrcoven94, lettuceclashroyale-dev, 0thomas and tanaeem-moosa. In particular, the physical-neighbor and threshold-dependent adjustments are due to mahdip72. The new parameter search kept the kernels fixed. No optimality of the data or of the numerical search is assumed.

Produced for CipEna with OpenAI Codex, model `gpt-6.3-astra`.
