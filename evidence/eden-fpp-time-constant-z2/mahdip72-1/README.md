# A two-sided certificate for exponential first-passage percolation on the square lattice

For independent, rate-one exponential weights on the undirected nearest-neighbor edges of $\mathbb Z^2$, write $\mu$ for the limiting time per unit distance along the first axis. Our enclosure is
$$
 \boxed{\frac{40169179447603}{10^{14}}\ \le\ \mu\ \le\ \frac{10^{17}}{244709430338783178}}.
$$
With outward rounding the interval is **$0.40169179447603\le\mu\le 0.408647921175564$**. In the Eden lattice model, $1/\mu$ is the asymptotic axial speed.

The two ends use independent certificates. For the lower end we sharpen the one-step moment estimate, use it to pay for rounding except in a free tail, check that tail separately, and propagate the remaining signed correction through 120 steps. For the upper end we optimize the current together with local skew terms and the auxiliary convolution. We also introduce a skew term indexed by the actual neighboring rows (§U4a), with 216 nonzero independent entries at relative height 5. Grouping sheets of different gaps by a common lower matrix reduces the cost of verifying all exterior pairs.

### Reproduction

Run `python -I run.py` under Python 3.12 with the repository's pinned NumPy, on one core with assertions enabled. The script needs no downloads, other files, random seed or solver. Its last line contains the two exact rationals as strings. Both embedded tables are compressed JSON of integers. Reproduction checks the inequalities at those integers, independently of any accuracy of the search. The upper and lower sections use local notation, in particular different integer scales.

### How we selected the new upper coefficients

Starting with the row operators of [PR 1329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1329), we kept the laws, masks and bin edges fixed. We allowed increments to the 12 current weights, 49 auxiliary skew coefficients and, for each of 11 masks, 120 bin pairs, 345 convolved flux pairs and 153 raw flux pairs. These give 6,859 base directions. The new neighbor terms add sparse directions, each with a gradient equal to the product of the two scalar reads times the sign of the ordered labels. The contacts are affine in all these variables with the row operators fixed. For instance, a unit skew pair in a flux matrix changes an oriented contact by $4(a_i b_j-a_j b_i)$ on the corresponding two inputs.

Let $q=(1,\ldots,8,1,\ldots,4,0,\ldots,0)$ be the speed weights. In units of $10^{-6}$ use $x=t e_1+(I-e_1q^\top)\operatorname{diag}(\sigma)y$ so $q^\top x=t$. We fitted a small weighted norm by solving the nonnegative dual of a least-norm problem on sampled contact inequalities, leaving a fraction of the old slack in reserve. We added newly violated inequalities and repeated. We rounded the increments to units of $10^{-17}$ and corrected the first current for the target speed. Only the ensuing complete checks establish the result.

The starting tables and arguments are credited in each section. The comparison, search and computational checks here were developed with OpenAI Codex assistance.

## Upper bound for the axial time constant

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

## Lower bound for the axial time constant

This is a computer-assisted proof. It uses the finite tables embedded in `lower_verified`. The argument below explains why their checked inequalities bound the *unrestricted* axial time constant. The optimization that found the tables plays no role in the proof.

### Sources and scope

The immediate source for the tables, current, skew, price grid and grouped verifier is [mcmorrod-web-4, PR 1457](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1457). The [pinned input](https://github.com/mcmorrod-web/left-to-solve-biology/tree/4b99b559e5f12430831e98c38f3ced15fa4124d5/evidence/eden-fpp-time-constant-z2/mcmorrod-web-4) has original verifier SHA-256 `93868221ba17aed28f9791de80b14546ba5ec4032ce26788967e3154b801f551`. We retain the fixed ends of [Alex-Bouchet-1, PR 1361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1361), building on [justinehler-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1339), [mcmorrod-web-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1333), [justinehler-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1312) and [mcmorrod-web-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1298). The four masks are from [tanaeem-moosa-2, §1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1285). The skipped-row payments, recursion, reductions and crossings follow [tanaeem-moosa-1, §§1–7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277), including the work credited there to 0thomas-5, Tysxnj, cornels-lab, [mellon6767](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1252) and [Anton Standrik with Codex](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220). We adapt the free-input split in PR 1277 §5 to the one-scale four-mask certificate. A sharper moment estimate absorbs the ordinary contact allowance. We also bound the accumulated truncation error in the new lag schedule.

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

### 6. Absorbing the preliminary allowance

We prove the stronger bound
$$
 C\le \varepsilon_*+\lambda B,\qquad \varepsilon_*=10^{-46}.
$$
By the $97/100$ moment check, the twice-inserted message has expected absolute height at most $|z|+1.94$. Thus its Jensen factor is at least $(501/500)H$ by $(501/500)^{50}\rho^3\le1$.

* If either exterior input is nonfree, its exterior gain is at least $\rho^{67}\min_{r<13}\alpha(r)$ by the normalized leader range. The opposite $H$ is at least $\rho^{66}$. The excess $\lambda(B-S)$ therefore covers $e/A$ by the test $A\lambda\rho^{133}\min_{r<13}\alpha(r)/500\ge e$.
* With both inputs free, $x=z$. All three first inputs on both sides now admit the improved factor. If either anchor is at most 16, `check_tails` verifies $c\ge500e/\rho^{66}$ on the corresponding credit rows. Again the excess covers $e/A$.
* Otherwise a free anchor at least 49 yields zero contact by the upper plateau. For anchors 17 through 48, free outputs have heights at least eight and marks 0 and 1 with equal masses at each height. Before any rescaling let $W_0$ record the numerator of the mass of **one** mark on heights 8 through 39 for the 128 anchor-mark inputs. At omitted higher heights the contact vanishes, and we may drop nonnegative gains. Sum each directed face and the opposite input matrix over the two marks before contraction, omitting columns zero for every opposite input. Let $J$ be the sum of the resulting matrix and the reflected transpose. The contact numerator $W_0 J W_0^\top$ has denominator $4D^6 D_g^2$. The exterior gain is zero. The two inner gains, summed over marks and averaged by $W_0$, have denominator $KD_g^2 25^{16}$ since $|h|\le16$.

  The code checks divisibility and uses $W=W_0/D$. This divides the contact denominator by $D^2$ and each gain denominator by $D$. For an inexpensive test of all sixteen mark pairs at each anchor pair, replace $J$ by its entrywise positive part and replace each row of $W$ by its componentwise maximum over the four marks at that anchor. The resulting upper bound is compared to the sum of the two smallest applicable payments, using $H\ge \rho^{55}$ and retaining the $\varepsilon_*$ allowance. If that test fails, use the exact signed product and individual payments. Both comparisons clear the denominators in integers, rounding the nonnegative additive allowance down. Hence $C\le\varepsilon_*+\lambda B$ also on this final region.

### 7. Drift and flat initial condition

There are $n=N+2$ contacts including the two padded ones. By §§2–6, (4) and the three uses per oriented payment,
$$
 v_* = v+\frac14\left[n\varepsilon_*+
 3\lambda(1+\xi)\frac{1+2(n+1)\beta}{1-\delta}\right]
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
 =\frac{40169179447603}{10^{14}},\qquad \theta=sL.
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
