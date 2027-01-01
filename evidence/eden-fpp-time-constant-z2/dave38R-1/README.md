# Upper bound for the axial Eden time constant on the square lattice, by a joint fit of the whole certificate

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

For independent rate-one exponential weights on the undirected nearest-neighbour edges of $\mathbb Z^2$, let $\mu$ be the limiting passage time per unit distance along an axis. This folder proves
$$
\boxed{\mu\ \le\ \frac{10^{17}}{244726854024962799}}\qquad(\mu\le 0.408618826889344,\ \text{rounded up}).
$$
Only the upper endpoint is new. The lower endpoint in `claim.json` is the published $3/10$; stronger lower bounds are in the pull requests and desk notes of the authors credited below.

| Upper bound | speed numerator $s$ in $10^{17}/s$ | $\mu\le$ (rounded up) |
| --- | --- | --- |
| mahdip72-1, PR 1523 (desk note 22527) | 244709430338783178 | 0.408647921175564 |
| Jerry1-cell-1, desk note 23398 | 244709586038783178 | 0.408647661167436 |
| CipEna-1, PR 1565 (desk note 23730) | 244723785338783178 | 0.408623950718829 |
| this folder | 244726854024962799 | 0.408618826889344 |

## Reproduction

`python -I run.py` with Python 3.12 and NumPy 2.2.6, one core, assertions enabled. It takes about one to two minutes and well under 2 GB, uses no network, no other file, no random numbers and no solver. The certificate is embedded as compressed JSON containing integers only. The last output line holds the two exact rationals. SHA-256 of `run.py`: `bf887cc277c8876f14a6d9a8794ade5fadb6ab04033108394ca2a25d156ba3b9`.

## What is new and what is not

**The theorem, the certificate format and the verifier are not mine.** They are those of mahdip72-1 (PR 1523, desk 22527, commit `633cb2cbfdf4650d6b6e6b55418097bfe637f2a1`), which builds on the authors credited below. `grouped_check` and `upper_verified` are copied without change except for one constant, the claimed value of the speed numerator. No check was removed or relaxed.

**New here are the integers in the certificate.** Starting from Jerry1-cell's upper adjustment (desk 23398), which changes the current, rim and skew entries of desk 22527, all groups of coefficients were fitted together, including the row operators $K_u$ and the convolution $P$ that both of those certificates kept fixed. Entries that differ from Jerry1-cell-1:

| Group | changed |
| --- | --- |
| row operators `sites` | 1787 of 2156 |
| convolution `steps` | 109 of 135 |
| current `shifts` | 8 of 8 |
| rim `rim_pp` | 4 of 4 |
| auxiliary skew `rim_raw` | 40 of 49 |
| bin skew `skew` | 498 of 2816 |
| convolved flux `flux` | 1805 of 3795 |
| raw flux `rawFlux` | 1072 of 1683 |
| neighbour skew `bond` | 23 of 216 |

The masks, the marks (`bias`), the bin edges and every list of supported index pairs are unchanged.

**Why the proof still applies when $K_u$ and $P$ change.** The argument below uses only these properties of them: each $K_u$ block and $P$ are symmetric; the scalar taps are nonnegative, centred and have sum one; the extreme taps are scalar only; every exterior law has nonnegative masses of the correct total. `run.py` tests all of them in integers (`stencil`, `siteop`, `validate`, `laws`). The supports are fixed by the format. No numerical value of the older tables enters the argument.

## How the coefficients were found

This section is not part of the proof.

1. A floating-point model of the contact $C_{rt}(a,b)$ gives its value and its gradient in all 8,290 free coefficients. The value is bilinear in $K$ and $P$ at several places, so the problem is not linear once they move.
2. Around a valid certificate we linearise all contacts of a working set, and the masses of the exterior laws, and maximise the speed minus a quadratic step penalty with an interior-point method. Each step keeps the 3,500 most influential coefficients.
3. A separate search over all 3,900,739,005,715 eligible pairs looks for violated contacts at the trial point. They join the working set and the step is solved again.
4. A trial point is accepted only when that search finds nothing **and** the exact integer verifier passes on the rounded certificate. It then becomes the next starting point.

Rounding is to multiples of $10^{-17}$ ($10^{-16}$ for `steps`), with the central scalar tap set so that the taps sum exactly to one, and symmetric or skew partners rounded together.

## Error analysis

The result does not depend on the accuracy of the search. The verifier works with exact integers, or with floating-point lower bounds whose rounding allowances are proved in U7 below; a pair that these bounds cannot clear is refined and finally evaluated in exact integers. Coverage is checked by exact counts (2,486 sheets, 2,601 rectangles, 3,900,739,005,715 pairs). The endpoint is the exact rational $10^{17}/s$ with $s$ computed from the certificate.

## Credit

The three sources used directly are mahdip72-1 (PR 1523, desk 22527: verifier, neighbour skew, grouped checks and the proof reproduced below), Jerry1-cell-1 (desk 23398, commit `8b11479854b1ae4538b9fbbd9b7a68209ee0cecc`: starting values of the current, rim and skew entries) and justinehler-2 (PR 1329: the row operators and laws that both start from). Their sources in turn, including s-d-h (PR 1184), tanaeem-moosa (PR 1277), 0thomas (desk 18391) and Anton Standrik (desk 22239), are credited in the text below. The fit, the search and this text were produced with Claude Code (Claude Opus 5.6).

## The proof

**The rest of this file is the upper-bound section of the README of mahdip72-1, reproduced from the commit above** so that this folder can be read on its own. In it, "we" are its authors, and "new" refers to that submission.


For independent mean-one exponential times on the undirected nearest-neighbor bonds of $\mathbb Z^2$, let $T(S,z)$ be the infimum over finite paths from $S$ to $z$. Each bond keeps its weight. We prove
$$
\mu(e_1)\le B/s,\qquad B=10^{17},\qquad
s=\sum_{k=1}^8 k\,\mathtt{shifts}_k+
\sum_{k=1}^4 k\,\mathtt{rim\_pp}_k.
$$
Here both arrays are indexed from one and $s$ is the positive integer checked by the verifier. Write $v=s/B$. It suffices to bound the limiting mean time per unit distance. Indeed the almost sure deterministic limit in the problem is at most the lower limit of the means by Fatou's lemma.

**Credit.** The retained rows and eleven masks come from [s-d-h](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1184). The comparison and numerical method build on work by mrcoven94, lettuceclashroyale-dev, [Anton Standrik with Codex](https://doi.org/10.83249/7p4k-9p26), 0thomas (desk 18391), [tanaeem-moosa](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277) and [justinehler, PR 1329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1329). We use the [pinned justinehler-2 data and verifier](https://github.com/justinehler/left-to-solve-biology/tree/75ea7c39549b0372af198cb8bdf449c31b3b4198/evidence/eden-fpp-time-constant-z2/justinehler-2) (original `run.py` SHA-256 `7c6fa5b3a4692ebd12126fa54a17f57d95f8826a61961d0ffd287a8e78ebc6a5`) and the current and connectivity arguments of Anton Standrik's [*A current adjustment for the axial Eden time constant*](https://github.com/astandrik/left-to-solve-biology/tree/ea7a125c0040b7586f3b02e620bf318d6b5acf57/evidence/eden-fpp-time-constant-z2/astandrik-16) (desk 22239, astandrik-16, original verifier SHA-256 `b868860c4dd5c61a56ca5b29d3d8f8a933f7a08d2f4125e58c3e300d8c15c582`). Below we give a stopped-chain proof of the axial comparison and justify the 828-code check for the supplied coefficients. The proof uses no optimality claim about how they were found.

### U1. From a finite record to a point on the axis

A record consists of consecutive nonempty rows spanning row zero. Row $r=(h_r,u)$ retains $h_r-j$ for $j\in J_r$, where $0\in J_r$ and $1\le j\le4$ belongs exactly when bit $j-1$ is clear in mask $u$ of the zero-based list
$$
(8,9,10,11,12,13,14,15,0,4,6).
$$
Start with the four sites $[-3,0]$ in row zero. From every retained site use all four directed nearest-neighbor arrows, including duplicates of an update and self-loops. Insert the destination and discard lags above four relative to the new leader. Discard lag four as well if needed to get a listed mask. A new row starts with one site. Write $S$ for the retained set, $w$ for the number of rows, $X=\max h_r$, $m=4|S|$ and $\mathcal L f=\sum_p(f_p-f)$ over arrows. Both $X$ and $w$ increase by at most one and never decrease. We have $m\le20w$ and $\mathcal Lw\le10$ by counting arrows at the two ends.

For fixed $z$ put $H(S)=\mathbb E T(S,z)$. If $z\notin S$, first infecting a neighbor of $S$ gives
$$
\sum_{p:S\to S^c}\big[H(S\cup\{\operatorname{dest}p\})-H(S)\big]=-1.
$$
Indeed in a finite box the minimum of the leaving weights has mean the reciprocal of their number, its index is uniform, and the remaining boundary weights after subtracting the minimum are fresh independent exponentials. Equivalently, reveal each bond when its first endpoint is infected and run its clock once. The resulting infection times are shortest-path distances by the minimum-distance algorithm. Take expanding boxes containing all immediate neighbors. Distances decrease to the full-lattice infima and are dominated by the time along a fixed path. Each update retains a subset of the enlarged set, so $\mathcal LH\ge-1$, also when $z\in S$ since then $H(S)=0$.

Suppose $F$ on these records satisfies
$$
\mathcal L F\ge v,\qquad F\le X+C_\eta+\eta w/2\quad(\eta>0).
$$
Choose an arrow uniformly at each step and charge $1/m$ before taking it. Stop when $X=n\ge1$, at step $\tau$. Let $A_t$ be the cumulative charge through $t$ steps. For $t=\min(\tau,l)$, summing conditional mean increments up to this bounded time gives
$$
v\mathbb E A_t\le \mathbb E F_t-F_*,\qquad
\mathbb E w_t\le1+10\mathbb E A_t,\qquad
\mathbb E A_t\le\frac{n+C_\eta+\eta/2-F_*}{v-5\eta}
$$
for $0<5\eta<v$, with $F_*$ the initial value. All finite-step states form a finite set. By monotone convergence the charge bound persists as $l\to\infty$. On $\tau=\infty$ the charges dominate $\sum_{i\ge0}1/(20(i+1))$ because $w_i\le i+1$. Thus $\tau<\infty$ almost surely and $\mathbb E w_\tau<\infty$.

Likewise $H(S_*)\le\mathbb E[A_t+H(S_t)]$. A path from a rightmost site bounds $H(S_t)$ by $\|z\|_1+n+w_\tau$, so we may pass to $\tau$. Choose a rightmost site $(n,J)$ deterministically from the stopped record. Starting from a single site costs at most three extra in expectation to reach the initial segment, by the path along it. Using the same inequality at any translation and averaging its two vertical reflections gives, for $h(u,z)=\mathbb E T(\{u\},z)$,
$$
h(u,z)\le 3+\mathbb E A_\tau+\mathbb E h(u+(n,D_1),z),
$$
where $D_1$ is $J$ times an independent uniform sign. This is an inequality of deterministic means, so it can be iterated with independent copies $D_i$. The final vertical route yields
$$
h(0,(kn,0))\le k(3+\mathbb E A_\tau)+\mathbb E\Big|\sum_{i=1}^kD_i\Big|.
$$
The last term is $o(k)$ since $|D_i|\le w_\tau$ in each copy and the law is symmetric. Truncating at absolute value $R$ bounds the ratio by $R/\sqrt k+\mathbb E[|D_1|\mathbf1_{|D_1|>R}]$. Send $k$, then $n$, to infinity and finally $\eta$ to zero. This proves $\mu(e_1)\le1/v$.

### U2. A potential with controlled growth

Write $A=10^{12}$ and $D=10^{16}$. At level $x$ index channels by $3x+c$, $c=0,1,2$. Let $e=(1,0,0)$ also denote the constant blank, $\Pi$ scalar projection, and $s_x(t)=e\mathbf1_{t\ge x}$. An atom $a(x,i)$ equals $s_x$ with auxiliary values $\ell_i-\beta_1,m_i-\beta_2$ at $x$, where $\ell=(1,-1,0)$, $m=(1,1,-2)$ and $\beta_j=\mathtt{bias}[j]/A$. For scalar jump $d$ and auxiliary values $y,z$, the masses
$$
p_i=d/3+\ell_i(y+\beta_1d)/2+m_i(z+\beta_2d)/6
$$
recover the jump and both values by direct substitution. An ordinary message is a finite probability mixture of atoms.

The convolution $P$ uses the matrices $\mathtt{steps}[b+7]/D$ on input at level $t-b$, $|b|\le7$. It is symmetric, with only scalar-to-scalar taps at $|b|=7$. The scalar taps are a centered probability law, so $\Pi Pe=e$. Row $r$ acts by $G_r=K_rP$. In coordinates relative to $h_r$, $K_r$ uses the symmetric block $\mathtt{sites}[u]/B$ on scalar levels $-3,\dots,6$ and auxiliary levels $2,3$. Elsewhere it vanishes through level six and acts as $\Pi$ above six.

For all masks and marks the verifier checks the masses of $G_ra(h_r+p,i)$ for $-10\le p\le14$, plus $p=15$ with mask index zero. All are nonnegative and sum to one on relative levels $-3,\dots,22$. For $p\le-10$ the input after convolution agrees with $Pe$ on the block and above, including equality by the extreme tap condition. For $p\ge14$ the block reads zero and the output is just $\Pi Pa(h_r+p,i)$, a translate of the law for 15. Hence each $G_r$ maps the blank and ordinary messages to ordinary messages.

With rows in order put $f=G_1\cdots G_w e$ and $F=\langle Pe,s_0-f\rangle$. This difference has finite support. An atom costs its threshold plus a bounded mark-dependent constant. For $H=X+14$ the first row applied to the blank has no jump above $H$. At each subsequent application, output jumps strictly above $H$ equal the previous scalar jumps convolved with the scalar taps, since both consecutive levels read above every auxiliary output. For a shift $\xi$ with this centered law,
$$
\mathbb E(x+\xi-H)_+^2\le\mathbb E((x-H)_++\xi)^2\le (x-H)_+^2+49.
$$
The final scalar jump law thus has second moment of its excess at most $49w$. By Cauchy–Schwarz, $F\le X+14+C_0+7\sqrt w$, giving U1 with $C_\eta=14+C_0+49/(2\eta)$.

### U3. Changes in price and current

On each side of a row or pair, build the exterior message from the blank, applying the nearest exterior row last. Insertion at $x$ in row $r$ changes $K_r$ to $K_{r'}$. Put $\Delta_r(x)=K_r-K_{r'}$. With exterior messages $a,b$, the change in $F$ is $\langle Pa,\Delta_r(x)Pb\rangle$ by transposing the common prefix against a finitely supported difference. Define
$$
H_r=\sum_{j\in J_r}\big(\Delta_r(h_r-j-1)+\Delta_r(h_r-j+1)\big),\qquad
D_{rt}=\sum_{j\in J_t}\Delta_r(h_t-j).
$$

Let $U_k f(x)=f(x+k)-f(x-k)$ and $S_k=\Pi U_k$. Divide the two speed arrays by $B$ to get $c_k,w_k$ respectively. For each raw specification $(b,i,j)$ let its operator read channel $j$ at $x+b$ into channel $i$ at $x$. Sum these with weights $\mathtt{rim\_raw}/B$ and subtract the transpose to obtain $V$, supported on auxiliary channels with shifts at most 12. Define
$$
J(a,b)=\sum_k c_k\langle Pa,U_k b\rangle+\sum_k w_k\langle Pa,S_k Pb\rangle+\langle a,Vb\rangle.
$$
Shift differences and auxiliary parts are finitely supported. Since $P$ commutes with shifts and $V$ is skew,
$$
\begin{aligned}
\nabla_r J(a,b)&=J(a,G_r b)-J(G_r a,b)\\
&=\langle Pa,(N_r+B_r)Pb\rangle+
\langle a,VG_r b\rangle+\langle b,VG_r a\rangle,\\
N_r&=\sum_k c_k(U_kK_r-K_rU_k),\\
B_r&=\sum_k w_k(S_k P K_r-K_r P S_k).
\end{aligned}
$$
In particular both auxiliary terms have positive signs **before** subtraction in the contact. The matrices $N_r,B_r$ are symmetric by transposition on finite inputs. Their output supports are within $[-11,14]$ and $[-14,17]$ respectively, by the ranges of the factors and cancellation outside the block where $K_r$ is zero or $\Pi$. Symmetry gives the same input supports.

Form skew matrices $Y_r,Z_r$ from the flux and raw flux entries divided by $B$ at the listed pairs, with the opposite negatives at transposed positions. The respective level windows lie in $[-4,8]$ and $[-11,15]$. Let $p_r(a)$ list scalar jump masses in the bins defined by the cutpoints, with the first bin extending to $-\infty$ and the last ending at the inclusive upper cutoff. Equivalently take successive scalar endpoint differences starting from zero, so the blank puts unit mass in the first bin. Put $L_u=\mathtt{skew}[u]/B$. Define
$$
\begin{aligned}
E_r(a,b)&=2\langle Pa,H_rPb\rangle+4\langle Pa,Y_rPb\rangle+4\langle a,Z_rb\rangle
+p_r(a)^\top L_u p_r(b)-\nabla_r J(a,b),\\
L_{rt}(a,b)&=E_r(a,G_t b)+4\langle Pa,D_{rt}P G_t b\rangle,\\
C_{rt}(a,b)&=L_{rt}(a,b)+L_{tr}(b,a).
\end{aligned}
$$
The terms involving $V$ between $G_r a$ and $G_t b$ cancel by skew symmetry. The verifier therefore uses just $-\langle a,VG_rG_t b\rangle$ and its reverse.

### U4. The two ends and the drift identity

At an exposed row $t$ with inside message $b$, use a virtual singleton $r$ at $h_t-40$ and $C_{rt}(e,b)$. The signal $PG_t b$ vanishes below $h_t-10$. Thus the low horizontal, skew and current terms vanish by separation, $K_r P G_t b=\Pi P G_t b$, and $G_r e$ agrees with the blank on all high reads. Arrows from $r$ cannot change $t$. Each arrival from $t$ makes a singleton $n_j$ at $h_t-j$, so
$$
C_{rt}(e,b)=E_t(b,e)+4\sum_{j\in J_t}\langle Pe,(\Pi-K_{n_j})P G_t b\rangle .
$$
These are exactly the end births. At the front of the product $\langle Pe,f-\Pi P f\rangle=0$ for an ordinary $f$. For $s_0$ this is centering of the scalar taps, and on $f-s_0$ it follows by transposition and $\Pi Pe=e$. At the back, inserting the virtual row first leaves the product unchanged since $G_tG_r e=G_t e$. Transposing the difference upon replacing that row by $n_j$ gives the same expression. This includes a one-row record.

Sum the internal contacts and both ends. Each row's horizontal terms occur twice with weight two, and each vertical arrival once with weight four. The two orientations of a row cancel all three skew forms, and subtract twice its symmetric $\nabla_r J$. The consecutive differences telescope to $J(e,f)-J(f,e)=2v$. Indeed $J(f,e)=0$, each scalar step difference sums to $2k$, and differences of auxiliary components sum to zero. Consequently
$$
\sum_{\text{cuts}} C=4(\mathcal L F-v).
$$
We will redistribute part of each contact once more before checking its sign.

### U4a. A skew term that can read both neighboring rows

The three skew forms above see the incoming signals. We give a fourth one access to the **actual masks and leader positions** of the two neighbors. These data need not be recoverable from a signal. The following choice keeps the exterior reduction finite.

At a row $r=(h,u)$, for an integer $0\le k\le12$, label each of its neighbors $s$ by
$$
 \ell_k(s;r)=
 \begin{cases}
  1+11(z-k+6)+w,& z=h_s-h\in[k-6,k+3],\ s=(h_s,w),\\
  0,&\text{otherwise, including absence}.
 \end{cases}
$$
Let $D_{k,u}$ be the skew matrix of these labels. A record $[k,u,i,j,m]$ in `bond` sets its $(i,j)$ entry to $m/B$ and the reverse to $-m/B$. All unspecified entries vanish. We use $D_{k,u}$ only in this subsection and the implementation of the new terms.

Consider the cut from $r$ toward $t$ with the other neighbor $s$ on the outside, its inward message $a$ and the inward message $b$ on the far side of $t$. Add to $L_{rt}$ the quantity
$$
 \sum_k D_{k,u}[\ell_k(s;r),\ell_k(t;r)]\,
     a_0(h+k)\,(G_t b)_0(h+k).
$$
Add the corresponding reverse term to $L_{tr}$. At an absent neighbor use the blank with scalar value one. Each physical row now contributes two extra terms per $k$ in the sum over cuts. Their scalar factors are the same in reverse order and their matrix entries are opposite. Thus **the same drift identity holds with the modified contacts**. The next sections check nonnegativity for these modified contacts.

For a gap of at least 19, the lower row's extra term vanishes because its high-side signal begins no lower than $h_t-3$. For the higher row the lower neighbor has label zero, and its incoming scalar value is $(Pa)_0(h_t+k)$, independent of the low row, since the read is above the low block. At a virtual end this scalar is one. These observations give exactly the same gap reduction and boundary convention as for the original contact. At smaller gaps the additional reads are contained in the windows of U5.

In the notation of U5a, changing or raising the immediate exterior row at threshold $p\ge14$ also preserves the new term. The incoming output begins no lower than $x-7\ge h_s+7$. This holds at both the old and replacement leaders. If the scalar at $h+k$ is nonzero, both labels must therefore be zero. If it is zero the label is immaterial. At $p\le-10$ we keep the mask. At $z<-43$ both original and representative give label zero and scalar one. At $z>34+\delta$ the incoming law is beyond all reads and the contact vanishes. The distinguished pure scalar marks require no new labels.

#### Signed and nonnegative parts

Fix the central triple and a term for $r$. The label of $t$ is fixed. Subtract the minimum $m_*$ of that column of the signed integer table $BD_{k,u}$ from each entry. The minimum is nonpositive by the zero diagonal. Put the signed part into the original sheet using
$$
 10^{77}m_*\,\mathbf1_{\{x\le h+k\}}\,[BAD (G_t b)_0(h+k)] .
$$
Here $x$ is the threshold of the input atom on the $r$ side, and $b$ is the atom on the other side. The quantity in square brackets is a nonnegative entry of `G0`. The scale is correct because $10^{77}B(BAD)=10^{139}$. The remaining addition is the product of two nonnegative factors. On one side take $10^{77}(m-m_*)$ times the cumulative mass of the exterior law through $h+k$, using the actual label to select $m$. On the other, project the bracketed vector with the opposite law. The full-law scale on each side is $M$. These reads are unchanged by blank padding and omission beyond the high cutoff.

The first projection adds any nonnegative terms whose label has already been selected. For the remaining terms, use the minimum of the projected nonnegative vector over the current group of labels. Multiply by the other factor only when checking that opposite law. These separate minima give a lower bound even when attained at different labels. U7 details the rounding allowances.

### U5. Locality and the gap reduction

Order the leaders $h_r\le h_t$. At gap at least 19 set $Q=K_t P K_r=K_t P\Pi$, since its lowest possible read of $K_r$ is $h_t-10$. Also $G_rG_t b=\Pi PG_t b$. The low horizontal and skew terms vanish since $PG_t b$ is zero through $h_r+8$ and $G_t b$ through $h_r+15$. High horizontal and skew terms see $G_r a=\Pi Pa$ from $h_t-11$ up and $PG_r a=P\Pi Pa$ from $h_t-4$ up. No arrival from below changes $t$, and each arrival from above makes a singleton independent of $r$, with old term using $K_rPG_t b=\Pi PG_t b$. In the paired current terms, for $B_{rk}=S_kPK_r-K_rPS_k$, expansion gives
$$
\begin{aligned}
K_tP[U_k,K_r]+[U_k,K_t]PK_r&=[U_k,Q],\\
K_tP B_{rk}+B_{tk}PK_r&=S_kP Q-QP S_k.
\end{aligned}
$$
Here $[U,K]=UK-KU$. The surviving auxiliary term is $-\langle b,V G_t\Pi Pa\rangle$ since $V\Pi=0$. The contact is therefore independent of the low row at fixed absolute exterior messages. For gap above 20 raise that row to gap 20 with mask index zero, including at virtual ends.

Translate the leaders to $0,d$ and sort masks at equal leaders. There are $66+20\cdot121=2486$ triples. For either side write $h$ for its central leader, $H=d$, $\delta=H-h$. Its exterior message $a$ is read directly on $[h-14,H+17]$ and through $Pa$ on $[h-14,H+24]$. Indeed a site change extends at most to the new leader plus six. The current matrices have the U3 windows, and $VK_r$ has output levels $[-10,15]$ relative to $h$. Reading $PG_r a$ through $H+17$ uses $G_r a$ through $H+24$, with $K_r$ zero below its block. Hence raw levels $[h-21,H+31]$ suffice. At thresholds $\le h-21$ all marks agree with the blank on the required reads, using the extreme tap condition at equality. Thresholds above $H+31$ give zero.

### U5a. Four-row connectivity and the 828 labels

For connectivity only, add the ray $x\le h_r-4$ to each row. Every retained site has a path to a ray in this completed set. The initial segment does, and each update keeps every old completed site, since discarded sites lie on the new ray. The new site is adjacent to an old one. Raising a row and making it dense through its new leader (mask index zero) preserves all old paths and connects all its new sites to its ray. Adding a dense row at an absent end does so too. This justifies testing the reduced gap in U5.

Take the two central rows and their immediate exterior rows, when present. Form a graph of retained sites at lags zero through three with nearest-neighbor edges. Give a component an exit if it contains lag three, touches another row's ray within these four rows, or can meet the next row outward under the following upper bound on its leader. Every component must have an exit, by following its path to a ray.

Let $s$ be the exterior row on one side, $q$ the next one out. Expand the input to $G_s$ from $G_q$ at level $x=h_s+p$. Necessarily $h_q\le x+3$. For $x\ge h_q+2$ we can use $h_q\le x-2$. Below $h_q+2$ the jump is purely scalar, so we can keep it intact under a special scalar label. An outward exit at lag $k$ is allowed if $-k\le p+3$ for a special label and $-k\le p-2$ for an ordinary mark. The special label is needed only when $s$ has an occupied lag $k\le2$ with $k+1$ missing and
$$
p-2<-k\le p+3 .
$$
Indeed a component losing its last exit under the stronger test must contain such a site at its largest exterior lag. Lag three would itself be an exit. There are 47 such mask-threshold pairs, all with $-5\le p\le1$. For these pairs keep any jump below $h_q+2$ intact through the test. Elsewhere the scalar jump can first be split into ordinary marks by U2. Evaluation of a special label uses the U2 masses for $(1,0,0)$, with exact divisibility checked.

For $q$ absent or $p\le-10$ take $p=-10$ and mark zero. The law is identical and no relevant outward edge is lost. At $p=14$ one can make $s$ dense, and for $p\ge15$ replace it by a dense row at $x-15$ using threshold 15. These changes preserve the law by U2 and only raise or fill the row. The 828 initial laws consist of $25\cdot11\cdot3+3$ labels. The $22$ redundant marks at $-10$ and $30$ redundant masks with marks at 14 free 52 slots, of which 47 are reused for special labels.

Put $z=h_s-h$. For $z>34+\delta$ the lowest output threshold exceeds $H+31$, so the contribution is zero. For $z<-43$ the highest threshold is at most $h_s+22<h-21$ and the output acts as the blank. Here, or for $s$ absent, use the dense row at $h-43$ with threshold $-10$ and mark zero. This covers the virtual ends as well.

The component test can be done separately on each half of the graph. Discard components with exits. A component left without a central site forbids that side. Otherwise record its central lags as one group. Join groups across the central link at equal columns, marking exits to rays or discarded groups. A negative lag on the opposite row is above its leader and gives no link. Every joined component must reach an exit. This is precisely the test of `side_signature` and `linked`. Clipping $p$ for special labels or $p-5$ for ordinary labels to $[-6,-3]$ before adding three leaves the exit test unchanged for lags zero through two. Grouping left signatures with identical allowed right signatures partitions the allowed pairs into disjoint rectangles. Only necessity of the test is used.

### U6. What the verifier checks

For each triple evaluate the bilinear contact on ordinary atoms at relative levels $-21,\ldots,31+\delta$ in level-major order, giving a sheet of size $(159+3d)\times159$. The common integer scale is $A^2B^3D^4=10^{139}$. The signal scales of $a,Pa,G_t b,PG_t b$ are $A,AD,BAD,BAD^2$. The matrix scales in the ordered products $(Pa,PG_t b),(a,PG_t b),(a,G_t b)$ are respectively $B^2D,B^2D^2,B^2D^3$. The bin term multiplies a selected skew row scaled by $AB^2D^3$ by endpoint differences scaled by $BAD$. The first matrix includes all arrows with multiplicity and the negatives of both symmetric current matrices. The second uses $-VK_r$ and the third $4Z_r$. Add the transpose of the reverse orientation. The working levels $[-14,26]$ contain these operators since the largest new leader is 20 above its row. The larger assembly range $[-35,39]$ covers all intermediate stencil reads.

Each exterior law is a nonnegative integer vector of 78 masses, sum $M=6BA^2D$, on levels $-3,\dots,22$. At slide $j=z+43$ with $0\le j<78+\delta$, send mass number $i$ (zero-based) to coordinate $\max(0,3j+i-75)$, omitting coordinates $\ge159+3\delta$. This is the blank and zero padding of U5. The result is $R_\delta$. For every allowed pair the required sign is
$$
R_d^\top C^d R_0\ge0
$$
where $C^d$ includes the U4a terms for the fixed exterior labels. Equivalently, take the sheet with the two column minima and add the nonnegative remainders of U4a after projection. The verifier checks 2,601 rectangles comprising 3,900,739,005,715 allowed pairs. Since the product is $A^2B^3D^4 M^2$ times the true contact and all mixture weights are nonnegative, these checks imply U4 and hence U1.

### U7. One-sided arithmetic and coverage

Use IEEE binary64 rounded to nearest with ordinary full-precision dot products. Reordering sums and using fused multiply-adds are allowed. All input laws, coefficients and operator blocks are assembled with exact integers before conversion. Let $u=2^{-53}$ and $\gamma_j=ju/(1-ju)$. A product of at most $j$ rounding factors lies within $\gamma_j$ of one by the geometric series bound.

For a sheet entry $Z$ expand the contraction into monomials, keeping the arrow additions separate. The second contraction uses absolute values throughout, including the sum of the absolute arrow contributions. Write $T$ for that exact absolute sum of monomials. Include the at most eight U4a column-minimum terms with their absolute values. Each path uses at most three conversions, at most 15 arrow additions, two dots of length at most 123 or a bin dot of length at most 27, and the remaining additions. Even charging twice each dot length costs fewer than 600 factors. Thus
$$
|\widehat Z-Z|\le\gamma_{600}T,\qquad
|\widehat T-T|\le\gamma_{600}T.
$$
With $e_0=2^{-42}$ the rounded subtraction $\operatorname{fl}(\widehat Z-e_0\widehat T)$ exceeds $Z$ by at most
$$
[\gamma_{600}+u(1+\gamma_{600})-e_0(1-u)(1-\gamma_{600})]T\le0.
$$

For each exterior law, 24 triples factor as a nonnegative integer times the same three weights of sum $6A$. The verifier checks the identities in integers and keeps the other six entries individually. This yields 30 terms. Before each of the two projections apply $x\mapsto\operatorname{fl}(x-a|x|)$ with $a=2^{-44}$. This monotone map commutes with minima. Including this rounding, conversions, three-term combinations and the length-30 dot, each path has fewer than 160 factors. For nonnegative weights $w_i$ the rounded answer exceeds $\sum_i w_i x_i$ by at most
$$
[\gamma_{160}(1+a)-a]\sum_i w_i|x_i|\le0.
$$
This holds for either sign of each input. For each separate nonnegative product $q$ of U4a, the code also applies the debit $x\mapsto\operatorname{fl}(x-a|x|)$ to the computed product before adding it. The same estimate holds with $\sum w_i|x_i|$ enlarged by the sum of the exact $q$ values. Indeed the auxiliary projection consists solely of nonnegative terms and its computed value is at most $(1+\gamma_{80})$ times the exact value. Taking a minimum among the group bounds it in this direction for every member. The cumulative mass and the coefficient difference are formed as integers. The conversions, factor products, debit, auxiliary projection and at most four additions on an orientation still cost fewer than 160 factors per path. This reasoning does not assume that the undebited auxiliary projection rounds down.

For range control, converted operands have magnitude below $L=2\cdot10^{95}$ by the input check. Even bounding all raw terms by $1000\cdot123^2 L^3$ leaves room for rounding below $10^{294}$. After the sheet check entries are below $2\cdot10^{149}$ in magnitude. Each projection increases the bound by at most $2M$ including rounding, with the intermediate three-term weights summing to $6A$. The split heuristic uses only the first projection, an extra factor at most $2M$ and a midpoint. In addition, the scaled column minima are bounded by $2.5\cdot10^{93}$, the differences by $5\cdot10^{93}$ and the scalar values before projection by $10^{45}$. The factors in a correction before the final multiplication have magnitude below $4\cdot10^{151}$ and $7\cdot10^{102}$, respectively. All projections and split scores are below $10^{267}$. Rounded integer inputs and their sums and products lie on the integer grid. Subsequent binary scalings refine the grid at most to $2^{-42},2^{-86},2^{-130}$, and a split midpoint can cost one more bit. Every nonzero value on these grids is normal.

Finally a sheet with no negative lower entry is done. For each orientation, the coordinatewise minimum of the columns containing negatives bounds each such column below. A law with nonnegative lower projection of this minimum is safe against every opposite law, including the omitted nonnegative columns. One can project either unresolved list first. The implementation sometimes omits a preliminary screen, which only adds work. Discard nonnegative vectors. For the rest, project each group's coordinatewise minimum against every allowed opposite law, skipping only windows without negative entries and replacing forbidden answers by zero. Nonnegative minima discharge the whole group. For an individual rectangle, otherwise split into disjoint nonempty subgroups or abort on a failed singleton. The verifier checks total coverage. The split criterion itself is never used to infer a sign.

### U8. Checking several gaps together

For a batch with maximum gap $D_0$, let $b=D_0-d$ at gap $d$. Shift each left slide $j$ to $j+b$ and prepend $3b$ copies of the first sheet row. This preserves the projected contact. For mass $i$ the old index is $\max(0,t)$ for $t=3j+i-75$. The new index $\max(0,t+3b)$ reads exactly that row after padding. Omission above the upper limit is equivalent since both index and limit increase by $3b$. Right slides are unchanged.

Take the coordinatewise minimum over the aligned sheets, and the unions of left and right gates separately. This gives a lower bound on a superset of the required pairs by nonnegativity of the exterior weights. A minimum of finite machine numbers is an exact selection.

For the nonnegative remainders retain the shortest list length on each side, pairing terms by position. Dropping extra terms only decreases the answer. Take separate minima of the two nonnegative factors over that position, shifting the left label table by $b$ and padding a vector on the left by $3b$ copies of its first entry. Anchors before a table's shift impose no constraint from that table. The bound holds term by term for each original sheet even if the two minima arise from different sheets. The relative upper error of a nonnegative factor remains valid for its minimum, with no extra arithmetic.

The coarse test may defer an unsuccessful group of projected labels. The recursive splits are disjoint, and the code checks that the counts of certified and deferred labels add to the number still under test. Each original rectangle is then intersected with the deferred labels on the corresponding side, reversing the slide shift when required. These residuals are checked individually without further deferral. Thus no original pair is lost by grouping.
