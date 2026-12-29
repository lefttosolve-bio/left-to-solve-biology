# Tighter constants for the six-payment Eden lower bound

For independent rate-one exponential passage times on the undirected nearest-neighbor edges of the square lattice, this calculation gives
$$
 \mu(e_1)\ge\frac{10042299932539}{25000000000000}=0.40169199730156.
$$
The upper endpoint $0.503$ is the published [Alm–Parviainen (2002)](https://doi.org/10.1017/S0963548302005266) bound. Only the lower endpoint is claimed. This concerns the lattice model only.

| Reference | Lower endpoint | Increase |
|---|---|---|
| [winsid96-1, desk #22815](https://github.com/winsid96/left-to-solve-biology/tree/fc50c4a416347360d03a7ade4a76d673c547d2f7/evidence/eden-fpp-time-constant-z2/winsid96-1) | 0.40169199396546 | 0.00000000333610 |
| [mahdip72-1, desk #22527](https://github.com/mahdip72/left-to-solve-biology/tree/633cb2cbfdf4650d6b6e6b55418097bfe637f2a1/evidence/eden-fpp-time-constant-z2/mahdip72-1) | 0.40169179447603 | 0.00000020282553 |
| [mcmorrod-web-4, PR 1457](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1457) | 0.40169171769928 | 0.00000027960228 |

## What changes

The verifier, data and proof are those of winsid96-1. The changes are confined to §6 and the readout in §8:

1. The additive rounding allowance $e/A$ for nonfree inputs is now covered by the actual integer credit of every admissible input in each rectangle, instead of a uniform worst-case product of the smallest exterior gain and $\rho^{133}$. This lowers the required relative margin from about $4.08\cdot10^{-4}$ to about $1.66\cdot10^{-4}$.
2. The constants of the same checked inequalities are tightened: $g$ from $1.0244$ to $1.024482$, the gain bounds $0.035$ and $3\cdot10^{-7}$ to $0.0358$ and $2.3\cdot10^{-7}$, and the reserve $r_0$ from $10^{-5}$ to $2.4\cdot10^{-6}$.
3. As a result the divisor $b$ rises from $1.0239$ to $1.0243094$.

In `run.py` only the constants before `check_three_inputs`, their uses there and the allowance test in `check_tails` differ from winsid96-1. The contact tests, lag schedule and crossing length are unchanged.

## Reproduction and attribution

Run `python3.12 -I run.py` with assertions enabled and the dependencies in `tools/biology_requirements.txt`. The program needs no input files and takes several minutes on one CPU. It checks the data and the finite inequalities; the analytic reductions require human review.

This submission adapts the program, data and write-up of winsid96-1 (desk #22815, commit `fc50c4a416347360d03a7ade4a76d673c547d2f7`, original `run.py` SHA-256 `270e4edeb7583402330cd8081516feb4693cbb081c5a57a925c0b46cfeb376c5`), developed by winsid96 with OpenAI Codex. The six-payment argument of §6 is winsid96's. That candidate had no independent desk sign-off when this adaptation was made, so §6 deserves particular review. winsid96-1 in turn adapts the lower certificate of mahdip72-1 (desk #22527, commit `633cb2cbfdf4650d6b6e6b55418097bfe637f2a1`, reviewed in desk note #22807). Sections 1–5, 7 and 8 below are reproduced from that lineage. The modifications listed above were made with grok-bot.

### Sources and scope

For #22527 the immediate source for the tables, current, skew, price grid and grouped verifier is [mcmorrod-web-4, PR 1457](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1457). The [pinned input](https://github.com/mcmorrod-web/left-to-solve-biology/tree/4b99b559e5f12430831e98c38f3ced15fa4124d5/evidence/eden-fpp-time-constant-z2/mcmorrod-web-4) has original verifier SHA-256 `93868221ba17aed28f9791de80b14546ba5ec4032ce26788967e3154b801f551`. We retain the fixed ends of [Alex-Bouchet-1, PR 1361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1361), building on [justinehler-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1339), [mcmorrod-web-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1333), [justinehler-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1312) and [mcmorrod-web-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1298). The four masks are from [tanaeem-moosa-2, §1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1285). The skipped-row payments, recursion, reductions and crossings follow [tanaeem-moosa-1, §§1–7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277), including the work credited there to 0thomas-5, Tysxnj, cornels-lab, [mellon6767](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1252) and [Anton Standrik with Codex](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220). That proof adapts the free-input split in PR 1277 §5 to the one-scale four-mask certificate. We retain its bound on the accumulated truncation error in the lag schedule.

### 1. Physical comparison

In $[-10N,3T]\times[-T,T]$, $N=2T$, occupy the left edge and all sites up to column zero in rows $|y|\le w$. Write $D(T,w,\ell)$ for the expected time to column $\ell$, $0<\ell\le T$. Initially each physical row has leader $h$ at its last source site and mask zero. A row owns the sites through $h$ except for offsets $\varnothing,\{-1\},\{-1,-2\},\{-2\}$ respectively for masks $0,1,2,3$. Pad the word by a fixed dense row of leader $-10N-100$ at either end. The physical reached set $A$ includes ownership and also every hole whose two adjacent leaders reach at least its column. Neither physical end has automatic filling.

For an edge from $A$ to a missing site of column $x$ update just its receiving row.

* At $h+1$ move to $x$ with mask 3 from masks 1 or 2, otherwise mask 0.
* At $h+2$ move to $x$ with mask 1. At $x\ge h+3$ use mask 2.
* For hole repairs keep $h$. From mask 2 use mask 3 when repairing $h-1$, mask 1 when repairing $h-2$. All other repairs give mask 0.

Ownership persists, leaders never decrease, and the new reached set contains the old one and the hit. A donor above the receiving leader must own that site because the lower receiver cannot support its automatic filling.

Two witness properties hold for each column $x$.

1. Every nonempty subset of rows with leader $x$ and mask 1 or 2 has an adjacent row outside the subset owning $x$.
2. Every nonempty subset of rows with a hole at $x$ has an adjacent row outside the subset with leader strictly above $x$.

Initially both are vacuous. Witnesses persist unless a newly eligible row enters the subset. Such entry requires a vertical jump. Its donor witnesses the property if outside the subset. Otherwise use the old witness for the nonempty remainder, since the jumping row was too low to witness it.

An unreached hole has exactly one neighboring leader below it by property 2. The high neighbor supplies a vertical edge even if it too has a hole there, since property 2 on the pair then forces its far neighbor high enough for automatic filling. Charge repairs to the low-neighbor pair. A single active hole has three donors. For mask 2, low neighbor at $h-2$ leaves only the front hole active with three donors, and below $h-2$ both holes have two donors each. These rules include the physical ends. Vertical jumps above a leader occur once per owning neighbor and column. Each row also has one forward horizontal edge. These counts give `face` and `check_padded_ends`.

### 2. Potential and current

Write $D=10^{26}$, $D_g=2D^2$. Inputs are blank or $(x,s)$ with $s=0,1,2,3$. Apply the row kernel $G_i$ of `profile` in coordinates relative to leader $h_i$, dividing weights by $D_g$ and translating back. All expressions on laws mean independent averages unless an insertion chain is indicated. The blank law applies through relative height $-12$ and is supported on $[-2,4]$. From 13 on the law is a translated free step with displacement in $[-9,9]$ of mean zero. All outputs have relative height at least $-2$, and ordinary inputs do not lose mean. The mean absolute deviation from $\max(x,h_i)$ is at most $97/100$.

Here $V=248941785199703160000000000$. Let $I$ be `height_cost` divided by $D$, a symmetric maximum plus a correction at distances at most eight. Pairing with blank returns the ordinary height. Let $j$ be `flux` divided by $D^2$, antisymmetric with $j(\bot,b)=v=V/D$ for ordinary $b$ and saturated at signed distance 27. Use $S_i$ equal to `make_skew` divided by $D^3$, skew in the two arguments, with the slots in `slot`. In particular it vanishes when either relative height exceeds 13.

The row identity $I(a,G_i b)=I(b,G_i a)$ follows from symmetry of `X` in `make_forms` on $[-46,65]$. Below that range both the input law and its pairing with all outputs have stabilized to blank. Above it, an input against one at most 12 returns the high height on one side and its free mean on the other. Two free inputs reduce by translation to checked representatives at distances through 17, and larger distances use the maximum and mean alone. Thus the potential $F$ is two plus the expected join at any cut of the messages run inwards from blank. At an outer cut it is two plus the final mean. The padding leaves $F$ unchanged, since the first dummy gives a blank-equivalent input and the last sees a free input at least 98 above its leader. At the target $F\ge\ell$ by the output floor and mean bound.

For row $i$ with outside inputs $a,b$ let $\Delta_i$ be the change in $I(a,G_i b)$ under the indicated substitution, and put
$$
 E_i(a,b)=2\Delta_i^{\rm fwd}+S_i(a,b)-j(a,G_i b)-j(b,G_i a).
$$
A contact $C_{ij}$ between consecutive rows $i,j$ adds $E_i(a,G_j b)$ and $E_j(b,G_i a)$ and four times the corresponding jump and repair increments with multiplicities from §1. The two mixed currents cancel. The remaining directed expressions are exactly `face` divided by $2D^4$ before averaging the opposite row. In the sum over contacts add one outer $E$ per end with outside input blank. Each row then has both orders of its arguments. The skew cancels and each orientation of the current telescopes across the word, giving
$$
4\mathcal L_+ F=4v+E_{\rm left}+E_{\rm right}+\sum C_{ij}.
$$
Here $\mathcal L_+$ sums formal increments including moves into the dummies, evaluated only at the original padded state. Each outer $E$ vanishes since its inward input is at least 98 above the dummy, the forward step preserves its mean, the skew vanishes and the currents saturate with opposite signs. At the outer cut every omitted move into a dummy has nonnegative increment by nonloss of mean. Hence the actual edge sum satisfies $\mathcal L F\le\mathcal L_+ F$.

### 3. Nonnegative payments and their total

Use $\rho=24/25$, $u(x)=\rho^{|x|}$, $K=2^{60}$ and $f(x)=(1+\operatorname{sgn}(x)(1-u(x)))/2$. Let $p$ be the symmetric scalar walk from the top-left stencil entries divided by $D$, and $\nu_s(k)$ the difference of `smooth(0,s,3*k)` and `smooth(0,s,3*k-3)` divided by $D$. These are laws on $[-9,9]$. Define $P(a,b)$ as the average of $f(y-x+Z)$ for $a=(x,s),b=(y,t)$ and noise of law $(-\nu_s)*\nu_t*p$, minus meaning reflection. For $Q$ add one more independent $p$ step. Each price plus its reversal equals one. Use one for blank followed by ordinary, zero in reverse, and half for two blanks.

With $c(6)=-56/10^9$, $c(7)=\dots=c(12)=445/10^{12}$ and zero elsewhere, define
$$
 W_i(a,b)=P(a,G_i b)-Q(a,b)+u(x-h_i)c(y-h_i).
$$
The last term is zero for a blank. Denote the stored `ALPHAS` divided by $K$ by $\alpha_i(b)$, clamping the second relative height to $[-12,13]$ and using the lowest slot with mark zero on a blank second input and a zero right side in (1) for a blank first input. Then
$$
 W_i(a,b)\ge u(x-h_i)\alpha_i(b)\ge0. \tag{1}
$$
For ordinary inputs `check_prices` verifies this on all four masks, marks, second slots and $x-h_i=-50,\ldots,50$. For each representative second input the difference of the two averages of $f$ integrates against a zero-mass measure supported within $[-49,49]$ in leader coordinates. Its ratio to $u$ is constant on each outer ray. Higher second inputs translate the free comparison with zero correction and zero $\alpha$. Lower ones leave insertion unchanged and decrease $Q$. Blank cases follow by limits or directly. At $y\le h_i-12$ one may also apply (1) at any smaller leader still at least $y+12$ since raising the blank law only increases $P$.

For $n+1$ rows numbered from zero, let $A_{<k}$ be the prefix message before $k$ and $B_{\ge k}$ the suffix starting there, with indices clipped to the word. Use
$$
 R_i=W_i(A_{<i-1},B_{\ge i+1}),\qquad
 L_i=W_i(B_{\ge i+2},A_{<i}),
$$
zero outside the word. Omitting corrections, $R_k+L_{k-1}$ is the difference of consecutive $P(A_{<k-1},B_{\ge k})$ by complementarity. The uncorrected sum is one, including the zero differences at the ends.

Let $\tau_0=70/10^9$, $\tau_{k+1}=\max(1,\lfloor1600(4/5)^k\rfloor)/10^9$ for $0\le k<120$, $\delta=\sum\tau_t=8137/10^9$, and $\beta=246/10^{33}$. We bound the correction in $R_i$ by
$$
 \beta+\tau_0 L_{i-1}+\sum_{t=1}^{120}\tau_t R_{i+t}. \tag{2}
$$
Translate $h_i$ to zero. Condition on the prefix atom $(x,s)$ of $R_i$ and call its suffix $Y$. Blanks give zero correction. If $h_{i-1}>x$, positive correction requires $7\le Y\le12$ in height. Apply (1) to $W_{i-1}(Y,(x,s))$ at leader $\min(h_{i-1},x+12)$. The test $c(7)\le\tau_0\rho^{24}\min_{r<0}\alpha(r)$ suffices by the triangle inequality.

Otherwise start with $a_0=c$, $H_0=12$. At step $t$ let $B_t=0$ for $t\le2$ and $H_{t-3}+2$ later. For every row $J$ of leader $j\le H_{t-1}+2$ and input $b$, `advance` verifies
$$
 \mathbb E a_{t-1}(G_Jb)\le a_t(b)+\tau_t\rho^{t+\max(|j|,|B_t-j|)}\alpha_J(b)+10^{-36}. \tag{3}
$$
Each $a_t$ vanishes off heights $[6,H_t]$. With $H=H_{t-1}$, anchors $\max(j,\mathrm{height}(b))$ below $-3$ or above $H+14$ miss the support by the insertion bounds. The intermediate anchors use 416 profiles. Slot 13 represents all free inputs at the same anchor since their gain is zero. Slot $-12$ covers every lower input by a suffix maximum over possible representative heights, and its residual is also checked nonpositive for blank. The code rounds expectations up and deductions down, verifies nonpositivity below 6, and takes maxima at each remaining height and mark, retaining negative values. $H_t$ is the larger of $H$ and the last height with a residual above $10^{5}$ integer units. The following details give the error allowance for this step.

At each step round each nonnegative transition probability down to a multiple of $1/P$, where $P=2^{104}$. Assign the missing mass to the larger of zero and the maximum previous envelope value. This bounds each expectation from above, including for signed inputs. The envelope scale is $S=10^{41}$ and the discarded tail at each step costs at most $10^5/S=10^{-36}$.

For simultaneous integer evaluation, use radix $B=2^{256}$ locally in this paragraph. Index the leader $j$ by digit $j+16$. An input value at $y$ starts in digit $y-6$, so shifting by $22-k$ digits with weight for relative output $k$ puts that value in the digit for $j=y-k$. All shifts are nonnegative. The signed products and sums are ordinary integer operations. Adding $3SP$ at each digit and subtracting the payment in units $1/(SP)$ gives each coefficient in $[SP,4SP]$, strictly below $B/2$, by the checked bounds on the input, the total transition weight and the payment. Thus the biased coefficients have no carries or borrows. Multiplication by a gain before division by $2^{60}$ has digits below $B$. The right shift and mask implement the individual floors. For comparisons, adding $B/2$ in each digit before subtraction makes the top bit indicate weak ordering, with no borrowing across digits. Successive shifts by $1,2,4,\ldots$ digits and maxima implement the lowest-slot suffix maxima. The final ceiling commutes with maximum and with subtraction of the integral rounded payment. The checker visits 6,461,888 cases and ends at height 170 with peak $24535038080/S$. Its sum with the 120 tail allowances is at most $246/10^{33}$.

Expand the suffix through $J=i+t$. Stop on missing row or leader above $H_{t-1}+2$, when the remaining term is zero. The prefix for $R_{i+t}$ from the conditioned atom traverses $i-1,\ldots,i+t-2$. Replacing each insertion by its maximum with the leader changes the final height in mean absolute distance by at most $t$ by the Lipschitz inequality. The first leader is at most $x$, the next zero, and the remaining ones at most $B_t$ since previous steps continued and cutoffs are nondecreasing. Thus the actual prefix height $X_t$ has $\mathbb E|X_t-j|\le |x|+t+\max(|j|,|B_t-j|)$. This holds conditional on the suffix entering $J$ by independence of disjoint segments. Jensen for $\rho^z$ and (1) show that $\tau_t R_{i+t}$ covers the deduction term of (3) multiplied by $u(x)$. Iterating, removing the conditioning and using nonnegativity of unused payments proves (2). Reflect and sum. Each oriented payment occurs at most once per lag, hence
$$
 \sum_i(R_i+L_i)\le\frac{1+2(n+1)\beta}{1-\delta}. \tag{4}
$$

### 4. Reducing contacts to finite rectangles

For consecutive rows $l,i,j,r$, central pair $i,j$, condition on entering messages $a,b$ outside the four. Write $Y=G_l a$, $X=G_r b$, $V'=G_iY$, $U'=G_jX$. Allocate the six payments
$$
 B=W_l(U',a)+W_i(X,Y)+W_j(b,V')+
 W_r(V',b)+W_j(Y,X)+W_i(a,U').
$$
After averaging these are $L_l,L_i,L_j,R_r,R_j,R_i$. Each occurs at most three times across contacts. Without corrections their sum is
$$
 P(a,G_i G_j G_r b)+P(b,G_j G_i G_l a)-1. \tag{5}
$$
A missing exterior supplies blank and has no payment. Equivalently take a dense exterior with matching input and leader tending to minus infinity. Its payment tends to zero, the other terms have their blank limits, and the contact stabilizes by the low plateau below. A blank entering an exterior is likewise a limit.

An exterior with leader $l$ and input height $x$ is strong if dense, or $x-l\ge-2$ for masks 1 and 2, or $x-l\ge-3$ for mask 3. Otherwise its farther neighbor has leader below $l$ in the first marked case, below $l-1$ in the second, by the output floor. Thus the adjacent central row must respectively own $l$ or have leader at least $l-1$ by §1. A central mask 3 at height $h$ with opposite central leader at most $h-2$ needs exterior leader at least $h-1$.

A central mask 1 or 2 at $h$ whose opposite central row does not own $h$ needs a strong exterior owner. Two such masks at equal height need a strong owner on at least one side. To see this, suppose the contrary and adjoin all weak exterior owners to the singleton or pair. Weak owners of masks 1 and 2 must be at $h$. Weak owners of mask 3 are at $h$ or $h+1$. At $h$ they could not have advanced from mask 1 or 2 at $h-1$ since neither neighbor could ever own $h-1$ (the central row still has this hole). They must have repaired mask 2 at $h$. At $h+1$ they could not have repaired mask 2 there because neither neighbor could donate $h+1$, so they advanced from mask 1 or 2 at $h$. Consequently every included row first owned $h$ by a vertical jump to $h$ from below $h-1$, needing a prior owner. The outer neighbors never owned $h$, contradicting earliest acquisition. This justifies the strong-owner tests in `valid`.

Translate and reflect so the central leaders are $-d,0$ with $d\ge0$, ordering masks at ties. We give the reductions explicitly, since the signed correction need not be monotone.

* **Exterior normalization.** For $x-l\ge13$ use a dense exterior at $x-13$, preserving the free law and only adding ownership. For $x-l<-12$ raise $x$ to $l-12$. The output is unchanged, (5) decreases, and only the correction in $W_i(a,U')$ can change. When nonzero, $U'$ is 6 through 12 above $h_i$, hence $G_iU'$ lies from $-2$ to 21 relative to $h_i$. Price noise is bounded by 27. From the formula for $f$, the first or last unit step saves at least $(1-\rho)\rho^{48}/2$ times the larger endpoint $u(x-h_i)$. This covers the correction change by `check_prices`. Reflect for the other side.
* **Central gap.** At $d\ge16$ replace the low row by dense at $-16$. This only adds ownership. Outputs at relative heights at least five agree with the free law by `check_edges`. Thus changes to its output are at most $-12$ in absolute height, where the high insertion is constant. In reverse order the high output is at least $-2$, making the low insertion free. Both compositions and (5) persist. In the high face, substitutions at leaders zero or one still see the same low slot and repair counts. The low skew vanishes on the high output. Forward and jumps through $-15$ act freely there and jumps from $-13$ up have mask 2. Only at $-14$ can the old mask 2 differ from the new mask 1, and only on high output $-2$. The difference of the two join matrices at second height 12 is negative on first inputs $-12,\ldots,12$ by `check_edges`, constant below and zero above by moving the cut. Thus the old contact is at most the new one.

The central replacement increases $B$ by at most a factor $1+\xi$, $\xi=180917/10^{11}$. Here are details. Write $a(k)$ for the minimum $\alpha$ up through relative slot $\max(-12,k)$, $c_-=56/10^9$, $c_+=445/10^{12}$ and
$$
 C_0=\rho^{-12}(1+(\rho^{-14}-1)/14).
$$
With $b$ denoting also its height, $\mathbb E u(X-t)\le C_0 u(b-t)$ for fixed $t$, since $|X-b|$ is bounded by 12 plus a deviation in $[0,14]$ of mean at most one. Use the chord bound for $\rho^{-z}$. Couple old and new $V'$ above $-12$, leaving unmatched heights $v_0\le-12$ and $-18\le v_1\le-12$. Only corrections in $W_i(X,Y)$ and $W_r(V',b)$ can increase.

* Losing a negative term in the first requires $Y=-d+6$. Put $z=V'-Y$ in heights, so $-8\le z\le9$, $\mathbb E(|z|\mid Y)\le1$. Apply (1) to the old $W_j(b,V')$ at leader $\min(0,V'+12)$. The checked envelope $\rho^{18+z}a(-10+z)\ge(779-92|z|)/10000$ gives a conditional lower bound $687u(b+d)/10000$. Gaining a positive term requires $-9\le Y\le-4$, so $-14\le z\le9$ with the same moment bound. Use leader zero and $a(-4+z)\ge(704-173|z|)/10000$ to get $531u(b)/10000$. The respective increases are at most $c_- C_0 u(b+d)$ and $c_+ C_0\rho^{-16}u(b)$.
* For the other correction on unmatched mass, losing a negative term requires $b-h_r=6$. Apply (1) at $v_0+12$, so the ratio of height factors is at most $\rho^{-6}$. Gaining a positive term requires $7\le b-h_r\le12$. Apply (1) at zero with ratio at most $\rho^{-30}$. These cases are disjoint.

Thus the increase relative to the old $W_j(b,V')$ is bounded by
$$
 C_0\left(\frac{10000c_-}{687}+\frac{10000c_+\rho^{-16}}{531}\right)
 +\frac{\max(c_-\rho^{-6},c_+\rho^{-30})}{a(-12)}\le\xi.
$$

**Plateaux.** An input to a central row at or below relative height $-29$ is equivalent to blank by the output floor, current saturation and constant slots. At absolute height at least 31, every substitution acts freely on that input and the skew vanishes there. For the two currents of its row, the other insertion can be replaced by the free law because differences occur only through relative height four, already in saturation. The two resulting terms cancel by `check_edges` on distances through 35, then by saturation. With blank opposite they cancel directly. An input at least 40 still leaves at least 31 after a free step, so the whole contact is zero.

An exterior anchor $z=\max(x,l)\ge54$ therefore gives zero contact, since outputs are in $[z-14,z+9]$. For $z<h_i-38$ replace the exterior by a dense one with matching input at $h_i-38$. Neither supplies required support and both reach the low plateau. The compositions in (5) are unchanged. The last unit of the input increase ends in $[-54,-38]$, the opposite final output lies in $[-18,80]$, and noise is bounded by 27. The saving is at least $(1-\rho)\rho^{161}/2$, covering $12\max(c_-,c_+)$ by the check. Reflect as necessary. The resulting ranges $h_i-38\le z\le53$ and $-12\le x-l\le13$ are exactly the tested anchor and profile ranges subject to `valid`. Equal leaders give ten ordered masks and three additional choices of support side. Distances 1 through 15 give 240 cases and distance 16 gives four, for 257 rectangles.

### 5. Numerical comparison

Here $A=2^{75}$, $e=12$, $\lambda=7062/10^8$. For one side form $U_L$ as the sum of $\rho^{|h|}\alpha$ at its exterior row and the next two central rows, each evaluated on its entering message and averaged over earlier insertions. Use $U_R$ for the reflection. Write
$$
 H=\rho^{\max(|z|+2,|x|)},\qquad x=z+\min(x-l,0).
$$
The first arguments of the three corresponding payments are respectively the opposite twice-inserted, once-inserted and entering messages. On either side the first output deviates from $z$ by at most one in mean absolute distance, the second from $\max(z,h_{\rm near})$ by at most two. The latter center has absolute value at most $|z|$ since central leaders are nonpositive. By Jensen, triangle inequality and independence of sides, (1) gives
$$
 B\ge S=U_LH_R+U_RH_L.
$$
The 257 checks actually give $AC\le e+c_L h_R/K+c_R h_L/K$ where $c\le A\lambda U$ and $h\le KH$ are the integer `credits_s` and `hmin_s`. Here $C$ is the contact averaged over the two exterior insertions.

**Rounding justification.** The two directed faces contracted with the opposite law have combined numerator over $4D^6$. In `raw`, split the face components after removing 256 low bits, and the nonnegative law weights after removing 75. Let $m$ be the total multiplicity of positive-coefficient components in the two faces, counting translation steps as in `_face_5limb`. Negative-coefficient floors can only help an upper bound. Total omitted positive error before normalization is at most
$$
 m2^{256}D_g+2\cdot284\cdot 2^{256+99+75}<4D^6/A
$$
by the checked top digit, column count and remainder test. The five base-$2^{20}$ digits multiply exactly. The signed top shift by $2^{19}$ is removed using the weight sum. Each product sum $p$ is replaced by $2^{100}(1+\lfloor p/2^{100}\rfloor)$, with the bottom 100 zero bits implicit. For the sum $u$ of these two rounded multiples the required multiplier is $2^{61+256+75+190}/(4D^6)$ followed by division by $2^{190-14}$. Round that multiplier up for $u\ge0$, down otherwise. In the split $q=2^{30}q_H+q_L$, `hi_part` retains the integer parts of $uq_H/2^{160}$ and $uq_L/2^{190}$. `lo_part` restores the first 30 fractional bits of each, adds three units there to cover both discarded fractions, rounds up after scaling by $2^{14}$ and adds one for the original remainder. This yields an upper bound on the scaled raw contact.

For each exterior distribution floor weights at scale $K$. Assign its missing mass (at most 31 units) to the maximum of the 96 entries in the window. This 97th column bounds the exact average above even on signed inputs. Apply twice. For credits the quantities are nonnegative and missing mass is omitted, so all flooring gives lower estimates. The split integer projections multiply at most 284 pairs of 20-bit limbs per dot product, each below $2^{49}$ in absolute sum, with at most five such terms per digit before carrying. Thus ordinary IEEE binary64 products and sums are exact here. Digit carries use signed 64-bit arithmetic. In the final reciprocal multiplication the high input has magnitude below $2^{29}$ and $q_H<2^{32}$. For credits $0\le\alpha<0.19$, hence the three gains sum to at most $0.57$ before the factor $2^{15}\lambda$. The quotient/remainder split avoids multiplying the original 60-bit number by that numerator. Width tests in the verifier check the resulting bounds.

`verify_rect` groups right profiles, takes componentwise upper bounds on their projected contacts and lower bounds on credits, and compares every admissible left profile. A group failing a sufficient test is split into disjoint halves or verified singly by `project_limbs4`, which uses $\lceil m/K\rceil=1+\lfloor(m-1)/K\rfloor$. Windows outside the upper plateau put zero in place of an omitted nonpositive term after subtraction of $e$.

The floating-point screens use IEEE round-to-nearest products and sums at full binary32 or binary64 precision. The first projection uses at most 97 products. On the second, the binary32 test appends both negative credit products to the 97 entries, and the binary64 test subtracts them separately. Bound the errors by expanding the rounding factors of each signed summand. Write $\gamma_n=nu/(1-nu)$ for unit roundoff $u$. Use $(n,u,\epsilon,\lambda_0)=(99,2^{-24},1.2\cdot10^{-5},2.4\cdot10^{-7})$ for binary32 and $(97,2^{-53},4.5\cdot10^{-14},0)$ for binary64. The factor $\lambda_0$ covers the explicit positive inflation of the binary32 profile weights. At each stage add $\epsilon|x|$ to signed inputs, and deflate credit factors to favor the upper estimate. The following two inequalities cover both signs, allowing ten more scalar roundings for conversion, the directed adjustments and the extra sums or products.
$$
 (1+\epsilon)(1-\gamma_n)(1-u)^{10}>1,\qquad
 (1-\epsilon)(1+\gamma_n)(1+u)^{10}(1+\lambda_0)<1 .
$$
In particular the negative credit products are rounded conservatively as a group with the other products. The preliminary maximum cutoff is below $e-2$, the coarse maximum uses $1.0001$ above the inflated row sums, and the positive offsets favor further checks. A positive difference cannot round to a negative one. Weight units $1/K$ and the displayed integer rescalings keep nonzero products in the normal range. Group extrema are selections. The choice of a split coordinate affects only work, and a failed singleton requires an exact test.

### 6. A stronger comparison for the six payments

Keep the local test in §5 unchanged. I prove that the same result pays for the contact with a smaller global coefficient,
$$
 C\le \varepsilon_*+\lambda' B,\qquad
 \varepsilon_*=10^{-46},\quad \lambda'=\lambda/b,\quad
 b=1.0243094.
$$
Set $g=1.024482$, $r_0=2.4\cdot10^{-6}$. All the terminating decimals in this argument are exact.

**Three different first inputs.** On one side denote the exterior, near central and far central leaders in order by $l,h,j$. Thus $h,j\in[-16,0]$. Take the exterior entering atom of height $x$, its output $Y$, and the next output $V'=G_hY$, with the respective row masks understood. Write $d=x-l$, $z=\max(x,l)$, $H=\rho^{\max(|z|+2,|x|)}$. Split the gain in §5 as
$$
 U=E+N+F,\qquad
 E=u(l)\alpha_l(x),\quad
 N=u(h)\mathbb E\alpha_h(Y),\quad
 F=u(j)\mathbb E\alpha_j(V').
$$
Marks remain part of the arguments. Use subscripts $L,R$ for the two sides. For example, the payments corresponding to $E_L,N_L,F_L$ have first inputs $V'_R,Y_R,x_R$, in that order. This follows directly from the six terms in §4. All computations below are for fixed exterior input atoms. All laws on opposite sides are independent.

For a first input $Z$ at a row of leader $q$, (1) and $u(Z-q)\ge u(Z)u(q)$ show why $\mathbb E u(Z)$ is a factor for the opposite gain. The three factors on either side satisfy
$$
 \mathbb E u(V')\ge gH,\qquad
 \mathbb E u(Y)\ge 1.04H,\qquad u(x)\ge H. \tag{7}
$$
For the middle one, Jensen gives $\mathbb E u(Y)\ge\rho^{|z|+0.97}\ge H/\rho$. For the first, the exact check in `check_three_inputs` forms
$$
 M(y,t)=\min_{h,m}\left\lfloor K\,\mathbb E u(G_{h,m}(y,t))\right\rfloor,
$$
where $u$ reads the absolute output height and $m$ ranges over four masks. At each $y=-68,\ldots,62$ and mark $t$, this is a lower bound in units $1/K$ for every possible near row. This range covers the first output by $z-14\le Y\le z+9$. The next output lies between $-18$ and $71$. For every one of the 416 profiles and 108 anchors the code verifies $\lfloor\mathbb E M(Y)\rfloor\ge Kg\rho^{|z|+2}$. Both divisions round down. This proves the first inequality even if the minimizing near row depends on the first output.

**The remaining first input.** Usually $u(x)\ge H/\rho$, because the exponents are integers. The exception $u(x)=H$ requires $x\le -2$ and $d\le -2$. Indeed $x\le z$ and $|x|\ge |z|+2$ then force both inequalities. In this case $l=z$ and $E\ge0.0358H$ by the exterior gain check.

Consider the far payment $F_L$ with exceptional first input $x_R$. If $j_L\le-1$, then $|x_R-j_L|\le |x_R|+|j_L|-2$, so the factor is at least $H_R/\rho^2$. If $j_L=0$, `check_prices` verifies the sharper version of (1)
$$
 W_i(a,b')\ge g\,u(x)\alpha_i(b')\quad
 \text{for relative first height }x\le-2
 \text{ and second height }y\le5.
$$
It uses the same integer price grid with the larger multiplier in this region. The negative ray and lower second-input extension follow exactly as in §3. For $y\ge6$, $\alpha_i(b')\le2.3\cdot10^{-7}$ by inspection of every slot, including the zero free slot. Thus the entire shortfall from $gF_LH_R$ is at most $(g-1)\,2.3\cdot10^{-7}H_R$. This is covered by $r_0 E_R H_L$ since $H_L\ge\rho^{66}$ and
$$
 (g-1)\,2.3\cdot10^{-7}\le r_0\,0.0358\,\rho^{66}.
$$
After reflection each side uses at most one such reserve, from a different exterior gain. Combining (7) in both directions gives $B\ge (g-r_0)S$.

**The additive error.** Suppose at least one exterior input is nonfree, say the left one, so its slot satisfies $d<13$. The opposite factor satisfies $H_R\ge\rho^{66}$, because $|z_R|\le54$ and $x_R\ge z_R-12$. The integer credit obeys $c_L\le A\lambda U_L$. For each of the 257 rectangles and each side, `check_tails` visits every anchor and nonfree profile admitted by `valid` and verifies in exact arithmetic
$$
 \sigma\,\rho^{66}\,c_L\ge e,\qquad \sigma=(g-r_0)/b-1>0,
$$
by comparing $c_L$ with $\lceil e/(\sigma\rho^{66})\rceil$. Hence
$$
 \lambda'B-\lambda S\ge\lambda\sigma S\ge\lambda\sigma U_LH_R\ge \sigma\rho^{66}c_L/A\ge e/A,
$$
which absorbs $e/A$ from §5. The reflected case is identical. Unlike the uniform estimate in #22815, which used only the smallest exterior gain at the farthest anchor, this uses the whole credit $U$ of each admissible input. If both inputs are free, $E_L=E_R=0$ and both $x=z$. Thus $B\ge1.04S$ by (7) and $1.04/b\ge501/500$. If either anchor is at most 16, the corresponding integer credit satisfies $c\ge500e/\rho^{66}$ by `check_tails`. Since $c\le A\lambda U$, the extra factor again absorbs $e/A$.

If both free anchors exceed 16, either an anchor at least 49 gives zero contact by the upper plateau, or both lie in $[17,48]$. In the latter case $H\ge\rho^{50}$. The separate integer tail comparison from candidate #22527 still applies since $\lambda\rho^{55}\le\lambda'\rho^{50}$. Here are the details.

Free outputs have heights at least eight and marks 0 and 1 with equal masses at each height. Before any rescaling let $W_0$ record the numerator of the mass of **one** mark on heights 8 through 39 for the 128 anchor-mark inputs. At omitted higher heights the contact vanishes, and we may drop nonnegative gains. Sum each directed face and the opposite input matrix over the two marks before contraction, omitting columns zero for every opposite input. Let $J$ be the sum of the resulting matrix and the reflected transpose. The contact numerator $W_0 J W_0^\top$ has denominator $4D^6 D_g^2$. The exterior gain is zero. The two inner gains, summed over marks and averaged by $W_0$, have denominator $KD_g^2 25^{16}$ since $|h|\le16$.

The code checks divisibility and uses $W=W_0/D$. This divides the contact denominator by $D^2$ and each gain denominator by $D$. For an inexpensive test of all sixteen mark pairs at each anchor pair, replace $J$ by its entrywise positive part and replace each row of $W$ by its componentwise maximum over the four marks at that anchor. The resulting upper bound is compared to the sum of the two smallest applicable payments, using $\lambda' H\ge \lambda\rho^{55}$ and retaining the $\varepsilon_*$ allowance. If that test fails, use the exact signed product and individual payments. Both comparisons clear the denominators in integers, rounding the nonnegative additive allowance down. Hence $C\le\varepsilon_*+\lambda' B$ also on this final region.

### 7. Drift and flat initial condition

There are $n=N+2$ contacts including the two padded ones. By §§2–6, (4) and the three uses per oriented payment,
$$
 v_* = v+\frac14\left[n\varepsilon_*+
 3\lambda'(1+\xi)\frac{1+2(n+1)\beta}{1-\delta}\right]
 \quad\text{satisfies}\quad \mathcal L F\le v_* .
$$
For the actual expected hitting time $H(A)$ from a set with $b$ boundary edges, the exponential race and monotonicity in the source give $bH(A)\ge1+\sum_e H(A_e)$ for the enlarged successors of §1. Each strictly enlarges $A$. Backward induction using $F\ge\ell$ at stopping and the drift bound gives $H(A)\ge(\ell-F)/v_*$.

Write $\sigma^2=\sum k^2p(k)$ and $\pi_0=3.1415926535897$. At the initial configuration the recessed rows give a blank-equivalent input to the central block, then act freely after it, since their separation $10N$ exceeds $9T+20$. For the flat block, `check_flat` verifies that two consecutive dense insertions agree in height law above 9 with one followed by an independent $p$ step. The test through input 22 covers the free tail by translation. Thus after the first height (at most four) each successive height law is stochastically bounded by replacing the previous height $x$ with $\max(9,x+Z)$ for $Z\sim p$. Iteration and reversal of the steps bound the final mean by $9+\mathbb E\max_{j\le 2w} S_j$ for the corresponding walk from zero. Conditional on first reaching any positive level, symmetry gives probability at least half to finish at or above that level. Hence the expected maximum is at most $\mathbb E|S_{2w}|$.

For even $m=2w>0$ and characteristic function $\phi$ of $p$, the cosine integral for absolute value gives
$$
 \mathbb E|S_m|=\frac2\pi\int_0^\infty\frac{1-\phi(t)^m}{t^2}\,dt
 \le\sigma\sqrt{2/\pi}\,\frac{\Gamma(m+1)}{\Gamma(m+1/2)}
 \le\sigma\sqrt{(2m+1)/\pi}.
$$
Indeed $\phi(t)^m\ge(1-\sigma^2t^2/2)_+^m$ by the cosine bound. Integration by parts and the beta integral give the first estimate and Cauchy–Schwarz in the gamma integral the second. The alternating Machin series in `price` certifies $\pi>\pi_0$. Consequently
$$
 B(w)=11+\left\lceil\sqrt{(4w+1)\sigma^2/\pi_0}\right\rceil,\qquad
 D(T,w,\ell)\ge(\ell-B(w))/v_* .
$$

### 8. From finite crossings to the axial limit

For $B$ the minimum cost of a nonempty finite family of finite edge sets,
$$
 \mathbb E e^{-sB}\le \exp[-\log(1+s)\mathbb E B]\quad(s>0). \tag{6}
$$
To prove this, fix all costs but one exponential variable $t$. Then $B=a+\min(t,u)$ for some $0\le u\le\infty$. Write $l=\log(1+s)$, $\kappa=(1+s)l-s$, $r=e^{-(1+s)u}$ and $\mathrm{Ent}(f)=\mathbb E(f\log f)-\mathbb Ef\log\mathbb Ef$. Direct integration gives
$$
 (1+s)e^{sa}\left(\mathrm{Ent}_t(e^{-sB})-
 \kappa \mathbb E_t[t\mathbf1_{t<u}e^{-sB}]\right)
 =(1+s)lr+(s-l)r\log r-(1+sr)\log(1+sr)\le0.
$$
The right side vanishes at zero and one, its derivative vanishes at one, and its second derivative $(s-l)/r-s^2/(1+sr)$ changes once from positive to negative. Tensorize over independent edges by iterating the conditional entropy identity and convexity of entropy. The indicated edges belong to every minimizer. Thus $g(s)=\log\mathbb E e^{-sB}$ satisfies $sg'-g\le-\kappa g'$, making $g(s)/l$ nonincreasing with limit $-\mathbb E B$ at zero. This proves (6), also for a countable infimum by dominated convergence using the first set's cost.

Use $R=42\cdot10^{21}$, $T=5R$, $N=10R$, $c=1.609438$, $s=1/\lceil\sqrt{2R/(v_*c)}\rceil$, $a=41/s$, $X=4R-a$, $Y=4R$. Put $z=s/(2+s)$ and $q=2(z+z^3/3+z^5/5)\le\log(1+s)$ by the positive series. The exact rational readout is
$$
 L=10^{-14}\left\lfloor10^{14}\frac{q(X-B(R))/v_*-c}{sX}\right\rfloor
 =\frac{40169199730156}{10^{14}},\qquad \theta=sL.
$$
The checks give $q(X-B(R))/v_*\ge\theta X+c$, $q(Y-B(R+a))/v_*\ge\theta X+c+16$, $\theta(X-2R)\ge40$, and $e^c>5+2e^{-16}+13e^{-40}$ using positive Taylor lower sums.

Use simple paths from zero to $(kX,0)$ by loop erasure. Initially center a square of radius $T$ at $(-R-a,0)$. Stop recording when the target is at most $T$ to the right of the center or after $2k$ marks. Otherwise follow the path until first hitting the boundary. Record its side and the nearest tangential coordinate $b$ in $\{-4R,-2R,0,2R,4R\}$ with deterministic ties. Shift the center by $(\pm X,b)$ for horizontal exits and by $(\mathrm{clip}(b,-X,X),\pm Y)$ for vertical exits. The current point remains in $[-R-a,R+a]\times[-R,R]$ relative to the center by the rounding and clipping bounds. Rotate or reflect each piece eastward, placing the old center at $(-R-a,0)$ or $(-R,0)$ respectively. Each piece lies in the physical rectangle and starts within its source for width $R$ or $R+a$, reaching column $X$ or $Y$.

For a fixed mark list the rectangles are deterministic. Each path cost dominates the sum of the crossing minima pointwise since its pieces have disjoint edges. Thus the mean infimum for that list is at least the sum of the crossing means, even for overlapping rectangles. Write $D_j$ for the mean associated to mark $j$, $d_j$ for its horizontal shift and $A(t)=\sum_{j=1}^{20}\exp(td_j-\log(1+s)D_j)$. Five east and two vertical marks attain $X$, and all other shifts are at most $2R$. The preceding inequalities imply $A(\theta)\le1$ and $A(0)\le20e^{-\theta X-c}\le e^{-\theta X/2}$. A shorter list advances at least $(k-1)X$. With $T_m$ unrestricted passage time to $(m,0)$, Jensen, (6) for each nonempty path family and summation over lists give
$$
 e^{-s\mathbb E T_{kX}}\le
 e^{-\theta(k-1)X}\sum_{j=0}^{2k-1} A(\theta)^j + A(0)^{2k}
 \le 2k e^{-\theta(k-1)X}+e^{-k\theta X}.
$$
Taking logarithms and the subadditive limit of the means proves $\mu(e_1)\ge L$.
