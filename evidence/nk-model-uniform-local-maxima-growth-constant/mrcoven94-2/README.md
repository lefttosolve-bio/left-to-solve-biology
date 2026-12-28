# Gaussian adjacent NK with K = 1

## Result

For the Gaussian main target of the [growth-constant problem](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant), the probability constant begins

$$
\lambda=0.57075918847484298893251779587782794474095555097162880657725585990277295757501454\ldots
$$

The line beginning `Full enclosure` gives both endpoints at width $10^{-4096}$. The [repository comparator](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/tools/biology_claim.py#L51) caps each endpoint at 400 characters. For the final JSON and `claim.json`, the verifier rounds out to two consecutive multiples of $10^{-399}$, using a decimal point and 399 digits. The same run checks both widths.

The expected peak count has growth factor $2\lambda$. Write the nonzero eigenvalues in decreasing order of magnitude as $z_{2j-1}=p_j$ and $z_{2j}=-q_j$, with $p_1=\lambda$. The computation isolates the first **512 simple eigenvalues** and proves their indices. For every integer $N\ge2$,

$$
0<\frac{M_N}{(2\lambda)^N}-\sum_{i=1}^{512}(z_i/\lambda)^N
 < (4.492\cdot10^{-295})^N.
$$

The sharp base with a non-strict upper bound is the normalized square root of the unused spectral mass. The table below encloses it. The one-term approximation has its largest absolute error after normalization and taking the $N$th root at **$N=2$**. All even sizes rank above all odd sizes. Within each parity the order is strict.

## From peak counting to a trace

Condition on the $N$ independent standard Gaussian table entries $X_i$ used by a fixed binary genotype. Flipping site $i$ replaces the two entries at $i-1,i$ by two independent fresh entries. Different flips use disjoint fresh entries, including for $N=2$, where the two single-bit changes in a given table use different addresses. Ties have probability zero. The conditional probability of a peak is therefore the cyclic product of $K(X_{i-1},X_i)$, where

$$
K(x,y)=\Phi((x+y)/\sqrt2),\qquad Tg(x)=\int K(x,y)g(y)\,d\gamma(y).
$$

Here $\gamma$ is standard Gaussian measure. The real symmetric bounded kernel gives a compact self-adjoint Hilbert-Schmidt operator. Products of two Hilbert-Schmidt operators are trace class. Taking the Hilbert-Schmidt inner product of $T$ and $T^{N-1}$ and composing kernels gives the cyclic integral by Fubini. Hence

$$
M_N=2^N\operatorname{tr}(T^N)=2^N\sum_i z_i^N,\qquad
\sum_i z_i^2=\|T\|_{\rm HS}^2=\mathbb E K(X,Y)^2=1/3.
$$

Indeed $(X+Y)/\sqrt2$ is standard normal for independent $X,Y$, so $K(X,Y)$ is uniform. For any finite orthogonal projection $Q$, deletion of matrix entries outside the square gives exactly
$\|T-QTQ\|_{\rm HS}^2=1/3-\|QTQ\|_{\rm HS}^2$. Each off-diagonal block accounts for at most half of this difference. The spectral bounds below imply $|z_2|<\lambda$ and $\sum_{i\ge2}|z_i/\lambda|^N\to0$, establishing the stated growth normalizations.

## Two Hermite representations

### Standard Gaussian basis

Completing the square shifts the means of $X,Y$ by $s,t$. Comparing their shifted sum with an independent $N(0,2)$ variable gives

$$
\mathbb E[e^{sX-s^2/2}e^{tY-t^2/2}K(X,Y)]=\Phi((s+t)/2).
$$

Differentiation at zero is justified by Gaussian exponential moments. Use the probabilists' generating function $e^{sx-s^2/2}=\sum_{i\ge0}{\rm He}_i(x)s^i/i!$ and set $\psi_i=(-1)^{\lfloor i/2\rfloor}{\rm He}_i/\sqrt{i!}$. In this orthonormal basis $H_{00}=1/2$, positive even $i+j$ gives zero, and for $i+j=2k+1$,

$$
H_{ij}=\frac{(2k)!}{\sqrt{2\pi}\,k!\,2^{3k+1}\sqrt{i!j!}}.
$$

The coefficient of $u^{2k+1}$ in $\Phi(u)$ is $(-1)^k/(\sqrt{2\pi}\,2^k k!(2k+1))$. The basis signs cancel $(-1)^k$. In particular $H_{k,k+1}=\binom{2k}{k}/(2^{3k+1}\sqrt{2\pi(k+1)})$ has order $2^{-k}/k$. The central entries decay geometrically. To avoid a large dense calculation the verifier changes basis.

### Scaled Hermite functions

Multiplication by $w(x)=(2\pi)^{-1/4}e^{-x^2/4}$ carries $L^2(\gamma)$ unitarily to $L^2(dx)$. Write $F$ for the transformed operator, with kernel $w(x)K(x,y)w(y)$. Put

$$
r=2-\sqrt3,\qquad \rho=r^2,\qquad \omega=\sqrt3/2,\qquad L=\partial_x+x/2.
$$

Use the orthonormal oscillator functions
$h_n(x)=(\omega/\pi)^{1/4}e^{-\omega x^2/2}H_n^{\rm phys}(\sqrt\omega x)/\sqrt{2^n n!}$,
where the physicists' generating function is $e^{2xt-t^2}$. Differentiating the kernel gives

$$
(LF)(x,y)=\frac{\exp(-(x^2+y^2)/2-xy/2)}{2\sqrt{\pi}\sqrt{2\pi}}.
$$

In fact $LFh_n=d(-r)^n h_n$ with $d>0$ and $d^2=(1-\rho)/(8\pi\omega)$. To see the normalization, integrate this kernel against $e^{-\omega y^2/2+2\sqrt\omega yt-t^2}$. The Gaussian integral contributes $\sqrt{2\pi/(1+\omega)}$ and changes the exponent to

$$
-x^2/2-t^2+\frac{(2\sqrt\omega t-x/2)^2}{2(1+\omega)}
=-\omega x^2/2+2\sqrt\omega x(-rt)-(-rt)^2.
$$

Comparing coefficients proves the formula since $r=1/(2(1+\omega))$ and $1-\rho=4\omega r$. All derivatives here have Gaussian domination on bounded parameter sets.

The ladder identity from the same generating function is
$L h_n=\alpha(\sqrt n h_{n-1}-r\sqrt{n+1}h_{n+1})$,
where $\alpha=(\omega+1/2)/\sqrt{2\omega}=1/\sqrt{1-\rho}$. Thus $Lw=0$ gives $u_i=\langle w,h_{2i}\rangle>0$ with
$u_{i+1}/u_i=r\sqrt{(2i+1)/(2i+2)}$.
Odd coefficients vanish. Normalization and the binomial series give $u_0^2=\sqrt{1-\rho}$.

Reflection $R f(x)=f(-x)$ gives $F+RFR=w\otimes w$ since $K(x,y)+K(-x,-y)=1$. In even and odd order this fixes the diagonal blocks. For $B_{ij}=\langle h_{2j+1},Fh_{2i}\rangle$, take the $2j$ coefficient of $LFh_{2i}$ by integration by parts. With $B_{i,-1}=0$,

$$
\alpha(\sqrt{2j+1}B_{ij}-r\sqrt{2j}B_{i,j-1})=d\rho^j\,{\bf1}_{i=j}.
$$

Induction gives $B_{ij}=0$ for $j<i$. On the diagonal $B_{ii}=d\rho^i/(\alpha\sqrt{2i+1})$. Dividing by $u_i$ and using the recurrence gives the exact factorization

$$
F=\begin{pmatrix}uu^t/2&B\\ B^t&0\end{pmatrix},\qquad
B_{ij}=u_i v_j\,{\bf1}_{i\le j}.
$$

Indeed $v_i=B_{ii}/u_i$ gives $v_{i+1}/v_i=r\sqrt{(2i+2)/(2i+3)}$, the same successive ratio as each row once it starts. Only the squares $A_j=u_j^2$ and $C_j=v_j^2$ are needed. They are the arrays in `weights`, given by

$$
A_0=\sqrt{1-\rho},\quad C_0=A_0r/(2\pi),\quad
A_{j+1}=\rho\frac{2j+1}{2j+2}A_j,\quad
C_{j+1}=\rho\frac{2j+2}{2j+3}C_j .
$$

## Finite roots and infinite eigenvalues

### Shooting recurrence

Compress to the first $m$ even and $m$ odd functions, obtaining $F_m$. For eigenvalue $s t$, $s=\pm1$, $t>0$, and eigenvector coordinates $e_j,o_j$, put

$$
X_j=\sum_{i<j}u_i e_i,\qquad
Y_j=X_m/2+\sum_{k=j}^{m-1}v_k o_k.
$$

Then $st e_j=u_jY_j$ and $st o_j=v_j X_{j+1}$. The vector is determined by $Y_0$, which cannot vanish for a nonzero vector. Normalize it to 1 and put $x_j=sX_j$, $y_j=Y_j$. Starting at $(0,1)$, perform

$$
x_{j+1}=x_j+(A_j/t)y_j,\qquad
y_{j+1}=y_j-(C_j/t)x_{j+1}.
$$

The endpoint condition is $f_s(t)=2y_m-sx_m=0$. Conversely this condition reconstructs the eigenvector by the two coordinate equations, since telescoping supplies the defining sums. Thus opposite strict signs of this continuous function at two positive endpoints prove existence. There are no divisions by intermediate pivots.

### A quadratic bound for the discarded block

In the compression splitting write $F=\left(\begin{smallmatrix}F_m&G^*\\G&D\end{smallmatrix}\right)$. Let $E=F-(F_m\oplus0)$. With $U=\sum_{i\ge m} A_i$, direct summation gives

$$
\|E\|_{\rm HS}^2
=\frac{1-(1-U)^2}{4}+2\sum_{j\ge m}C_j\sum_{i\le j}A_i
\le \frac{5\rho^m}{2(1-\rho)} < H_m=3(9/125)^m.
$$

We used $\sum A_i=1$, both sequences bounded by $\rho^i$, and $\rho<9/125$. Hence $\|D\|^2<H_m$ and $\|G\|^2<H_m/2$. A direct Weyl estimate would use $\sqrt{H_m}$. Instead, for a unit eigenvector $v$ of $F_m$ at $\mu$ with $|\mu|>2\sqrt{H_m}$, append $w'=(\mu-D)^{-1}Gv$. The lower residual vanishes and the top residual is $G^*w'$. The augmented vector has norm at least one. The self-adjoint spectral theorem therefore gives

$$
\operatorname{dist}(\mu,\sigma(F))\le
\frac{\|G\|^2}{|\mu|-\|D\|}<\frac{H_m}{|\mu|}.
$$

This Schur complement argument needs no prior gap estimate between neighboring roots. For comparison, the Kato-Temple estimate for the top mode can be applied after indexing. The zero extension of $v$ has Rayleigh quotient $\mu$ and squared residual $\|Gv\|^2$. If $\mu>p_2$, then $(\lambda-z)(z-p_2)\le0$ throughout the spectrum. Averaging this inequality against the spectral measure of the zero extension gives
$0\le\lambda-\mu\le\|Gv\|^2/(\mu-p_2)$.
This comparison depends on the exact Rayleigh quotient. The verifier uses the Schur estimate for every rank.

In `bracket`, let $Q$ be the decimal scale and $c$ the proposed integer center. The sign test puts $|\mu|$ between $(c-1)/Q$ and $(c+1)/Q$. The checks $c-1>4$ and $H_m Q^2<c-1$ imply $|\mu|>2\sqrt{H_m}$ and a correction below $1/Q$. The resulting interval $[(c-2)/Q,(c+2)/Q]$ encloses the magnitude of a nonzero eigenvalue with sign $s$.

### Exact indexing

For ranks $64g+1$ through $64g+64$, $0\le g<8$, use $m=580$ and $Q=10^{608-36g}$. Let $l_i,h_i$ be the resulting magnitude endpoints. The code checks strict separation in descending order and

$$
0<1/3-\sum_{i=1}^{512}l_i^2<l_{512}^2.
$$

Select one eigenvalue from each interval. Even one extra copy or missed eigenvalue of magnitude at least $l_{512}$ would exceed the exact Hilbert-Schmidt budget. This proves simplicity, signs and ranks without an inertia oracle. For rank one repeat with $m=3600$ and $Q=10^{4098}$. The outward-rounded 4,096-place interval is checked to lie strictly inside the first isolated interval.

## Interlacing and finite rings

### Strict alternation throughout the spectrum

The rank-one identity $F-w\otimes w=-RFR$ gives $p_j\ge q_j\ge p_{j+1}$ by the min-max principle. For the second inequality restrict the span of the first $j+1$ positive eigenvectors to $w^\perp$. Both lists are infinite. Each $m\times m$ leading triangular cross block is invertible, so the compression has $m$ positive and $m$ negative directions. Indeed the quadratic form $\langle u,e\rangle^2/2+2e^tBo$ reduces to $2e^tBo'$ by setting $o'=o+B^{-1}uu^t e/4$ with the finite blocks. Apply min-max for every $m$.

To exclude equality, use the same shooting equations for any nonzero eigenvalue with $m=\infty$. The coordinate sums converge absolutely by Cauchy-Schwarz. If the eigenvector were perpendicular to $w$, we would have $X_\infty=0$ and $Y_j\to0$. Each update is a product of two shears whose inverse has norm at most $(1+A_j/t)(1+C_j/t)$. The product of these bounds over all $j$ is finite because both sequences are summable. Thus a limiting zero vector forces the initial vector to vanish, a contradiction. Every nonzero eigenspace is consequently one-dimensional. Nor can $F$ and $F-w\otimes w$ share a nonzero eigenvalue. Taking the inner product of their eigen-equations against the opposite eigenvector would give a zero product of the two overlaps with $w$. Reflection makes both overlaps nonzero. Hence

$$
p_1>q_1>p_2>q_2>\cdots>0.
$$

### Error after any number of modes

Write $a_i=|z_i|/\lambda$ and
$D_{k,N}=M_N/(2\lambda)^N-\sum_{i=1}^k(z_i/\lambda)^N$.
For even $N$ the error is strictly positive. For odd $N$ the alternating series has the sign of its first omitted term, $(-1)^k$, and

$$
a_{k+1}^N-a_{k+2}^N<|D_{k,N}|<a_{k+1}^N.
$$

For either parity and $N\ge2$, comparison of sequence norms gives

$$
|D_{k,N}|\le R_k^N,\qquad
R_k=\lambda^{-1}\sqrt{1/3-\sum_{i=1}^k z_i^2}.
$$

Equality at $N=2$ makes $R_k$ the smallest possible uniform base. The following rows enclose $R_k$ by replacing the magnitudes with their upper endpoints for the lower bound and their lower endpoints for the upper bound.

**Table convention.** Each pair of integers $m,e$ in any results table means the exact closed interval $[m,m+1]\,10^e$. All rows are reproduced and checked by `cell`. For example the last remainder row gives $4.49193334\cdot10^{-295}\le R_{512}\le4.49193335\cdot10^{-295}$.

| Modes $k$ | $m$ | $e$ |
|---:|---:|---:|
|1|152411258|-9|
|2|315784777|-10|
|10|410369485|-15|
|20|560945491|-21|
|40|145359284|-32|
|64|216165213|-46|
|128|380707873|-83|
|256|166447238|-156|
|512|449193334|-303|

### Ranking every ring size

Put $b_N=|D_{1,N}|^{1/N}$. For even $N$ this is the $\ell^N$ norm of $(a_i)_{i\ge2}$, strictly decreasing to $a_2$ since there is more than one nonzero entry. For odd $N$ put $E=\bigcup_{j\ge1}[a_{2j+1},a_{2j}]$. Then

$$
b_N^N=\int_E N x^{N-1}\,dx.
$$

For $M>N$ both odd, compare $E$ with $[0,b_N]$. Their measures under $N x^{N-1}dx$ agree. The density ratio $(M/N)x^{M-N}$ is strictly increasing, so the extra mass of $E$ above $b_N$ contributes more than the missing mass below it. This is strict because $E$ has gaps and contains a top interval of positive length. Thus $b_M^M>b_N^M$. The top interval gives $(a_2^N-a_3^N)^{1/N}\le b_N<a_2$, proving convergence from below. In particular

$$
b_3<b_5<b_7<\cdots<a_2<\cdots<b_8<b_6<b_4<b_2.
$$

The unique maximum is $b_2=\sqrt{1/(3\lambda^2)-1}$. The unique minimum is $b_3=(1-M_3/(2\lambda)^3)^{1/3}$. The table encloses the maximum and the common limit using the first two isolated modes and integer square roots.

| Quantity | $m$ | $e$ |
|---|---:|---:|
| $b_2$ |152411258961381885332620606045677587|-36|
| $a_2=q_1/\lambda$ |149103962391932072972112645514721436|-36|

## Independent small rings and bounds on counts

We have $M_2=4/3$. For $N=3$, compare each adjacent sum to an independent $N(0,2)$ variable. The three differences have variance 4 and pairwise covariance 1. Expanding the product of the three positive-half-line indicators as $(1+\operatorname{sgn})/2$ factors, odd terms vanish by symmetry. A bivariate normal sign product has mean $2\arcsin(c)/\pi$ for correlation $c$. Indeed the two unit projection directions in a rotationally invariant Gaussian plane have angle $\arccos c$, and the fraction of directions with opposite signs is $\arccos(c)/\pi$. Multiplying the orthant probability by 8 gives

$$
M_3=1+\frac{6}{\pi}\arcsin(1/4).
$$

Starting at $1/4$, the positive arcsine series has successive ratios $(2j+1)^2/[16(2j+2)(2j+3)]$ for $j\ge0$. After 608 terms the tail is bounded by $16/15$ times the next term. The spectral enclosure for $M_2$ contains $4/3$ and has width below $10^{-580}$. For $M_3$ the spectral and arcsine enclosures overlap and lie in the same interval between consecutive multiples of $10^{-580}$.

For any $N\ge2$ let $L_N,U_N$ bound the sum of the first 512 signed powers $(2z_i)^N$ by endpoint substitution, reversing endpoints for negative odd powers. Then

$$
L_N\le M_N\le U_N+\left(2\sqrt{1/3-\sum_{i=1}^{512}l_i^2}\right)^N.
$$

The verifier uses binary powering with outward rounding on the $10^{-608}$ grid. The positive omitted tail follows from even prefix length. These rows bound the expected counts.

| $N$ | $m$ | $e$ |
|---:|---:|---:|
|2|133333333333333333333333333333333333|-35|
|3|148258373953099746262570115997090553|-35|
|4|169881709005144874929488065988643415|-35|
|5|193812838516815544979011230307452008|-35|
|6|221259648069394750305627867333005810|-35|
|7|252568764992523148540099311597215525|-35|
|8|288312429483969124636140175196204670|-35|
|9|329113844169981894273296782599317756|-35|
|10|375689516953595341360345259851016056|-35|
|11|428856484953404609717328479578592895|-35|
|12|489547559103906999545266550399933410|-35|
|13|558827535030435681078606322961072135|-35|
|14|637911900795933851305962272871175432|-35|
|15|728188157631217288616602022875069082|-35|
|16|831240163813551565758468803462725656|-35|
|17|948875922651771405716369227505948477|-35|
|18|108315930315209694266639636132111204|-34|
|19|123644624971213269986085616002808234|-34|
|20|141142611615692017363442612132297600|-34|
|32|690960209936697569263781035157691315|-34|
|64|477426011715765178333990573229395686|-32|
|100|560132465716066139431445237402805164|-30|
|256|519546362260366485603896082237107045|-21|
|512|269928422537979964832249871930407399|-6|
|1000|304023710043954035787709691040647996|22|

## Replaying the proof

Run `python3 -I run.py` in the evidence directory with standard Python 3.12. The verifier reads no data files. It uses integer arithmetic throughout and rejects optimization flags. The only imports are `json`, `sys` and `math.isqrt`.

1. `guess` and `improve` propose integers using approximate Newton steps for $t^{\rm rank} f_s(t)$ with successively increased precision. The derivative variables approximate $t$ times the derivatives of the two coordinates, scaled together with those coordinates. The first guesses are $57/100$ and $85/1000$, then a quarter of the preceding lower endpoint. Neither convergence nor a prescribed root count enters the certificate.
2. The proof starts from newly evaluated endpoint signs. With binary scale $S=2^{\operatorname{bitlength}(Q)+80}$, each interval is stored as two integers enclosing $S$ times the real value. `pi_bounds` uses Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, obtained by the tangent addition formula with angles in the first quadrant. Successive divisions by $q^2$ give $\lfloor S/q^j\rfloor$ exactly. Each alternating term is rounded between its floor and floor plus one. After a whole pair, the remaining positive alternating tail is at most one grid unit when that floor reaches zero.
3. `weights` bounds $r,\rho,A_0,C_0$ by integer square roots and directed divisions. It propagates nonnegative lower and upper endpoints separately, rounding out at each operation. `sign` encloses the reciprocal magnitude and uses the corresponding nonnegative coefficient intervals. For a product with a signed coordinate, a negative lower endpoint uses the larger coefficient for the lower bound, and a negative upper endpoint uses the smaller coefficient for the upper bound. Subtraction reverses the bounds. Python right shift rounds toward minus infinity even for negative integers, so adding one after a shift gives a safe upper bound. The optional common power-of-two rescaling encloses a positive multiple of both coordinates and preserves the final sign. A final sign interval containing zero fails.
4. `bracket` applies the Schur estimate. `spectrum` uses the exact square sum to rule out skipped ranks. `leading` refines the first interval and verifies nesting. The remaining tests reconstruct the tables and check both small-ring identities. The final JSON is computed independently of `claim.json`.

## Credit and scope

[PR #29, woud420-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/29) gave an early Gaussian enclosure by quadrature and a continuous residual. [PR #276, green87945-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/276) supplied the two-mode comparison at width $10^{-120}$, the Hermite approach and the reflection-based parity argument, crediting earlier work by woud420 and Zjjj10. Its relative remainder base after two modes is $0.032$. [PR #469, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/469) treated the uniform adjacent $K=2$ target and motivated the ranking question. Here the scaled oscillator factorization turns the Gaussian problem into a sequence of two-coordinate sign tests. The result concerns the stated mathematical model.

## Certified spectrum

Each row encloses $p_j$ and $q_j$ in the table convention above. The negative eigenvalue lies in $[-(m_q+1),-m_q]10^{e_q}$. The proof uses the finer internal intervals from `bracket` before rounding for display.

| $j$ | $m_p$ | $e_p$ | $m_q$ | $e_q$ |
|---:|---:|---:|---:|---:|
|1|570759188474842988932517|-24|851024565732026588845865|-25|
|2|175553831724804851590950|-25|396627506262646680467405|-26|
|3|936178470606798980950115|-27|226750019376999380938246|-27|
|4|558654543610204272986754|-28|139315864011822896792648|-28|
|5|350581469658240814698166|-29|888437415624316725124990|-30|
|6|226412087581011133047157|-30|579644404554848482924578|-31|
|7|148963385553101009655332|-31|384058397581374504786037|-32|
|8|992919402055559763956368|-33|257317455132392861625497|-33|
|9|668240443904693401103160|-34|173859065844253837269689|-34|
|10|453078804805167223395090|-35|118246107267615263338585|-35|
|11|309010220247587588525893|-36|808494452115635035137874|-37|
|12|211764059010988340077922|-37|555210203681814749960692|-38|
|13|145699047332663085560299|-38|382664784015893084923869|-39|
|14|100580749470596970649261|-39|264558065994874449643129|-40|
|15|696329447595747441416073|-41|183390262764961244691883|-41|
|16|483267589601941712950273|-42|127418596015009393153711|-42|
|17|336122113176134130171266|-43|887088986047603859551323|-44|
|18|234223789322998370300930|-44|618696207339621922431950|-45|
|19|163491954489879772906942|-45|432193736261209937130315|-46|
|20|114291809580650471345294|-46|302341926443778439703950|-47|
|21|800057007467723561804548|-48|211775630080495055682369|-48|
|22|560734413466298270691643|-49|148511041995185702928740|-49|
|23|393436923424445526491484|-50|104256037475984612533806|-50|
|24|276332692876442755178624|-51|732594766130278838152083|-52|
|25|194263698389822721770608|-52|515242714825751495076663|-53|
|26|136684962297413488602869|-53|362672650494116679416167|-54|
|27|962477949980370787769950|-55|255473343981243910629982|-55|
|28|678228909405706457271187|-56|180086079069032072255131|-56|
|29|478249488684176287732536|-57|127027262173414954138593|-57|
|30|337446606802206149697502|-58|896554447616900194375785|-59|
|31|238237231162321623768478|-59|633143195824613449149052|-60|
|32|168287433612595608121961|-60|447359886571816528926148|-61|
|33|118936803450788030635175|-61|316247934198962669541026|-62|
|34|840987929006686295700561|-63|223666501855968935067997|-63|
|35|594921688416339151078794|-64|158257736272858729774561|-64|
|36|421031961023319968975084|-65|112023434042709509480539|-65|
|37|298088475209102921092916|-66|793273254459427998631476|-67|
|38|211125477297204833664654|-67|561949915228432048512746|-68|
|39|149586595839999821098101|-68|398221644423468768725430|-69|
|40|106021319621107765793358|-69|282290846186697882532675|-70|
|41|751683038001279941867490|-71|200173333326095327747756|-71|
|42|533102096557527188490819|-72|141986309190780795721537|-72|
|43|378193186616103530293115|-73|100742180866721339790120|-73|
|44|268372928929121454142151|-74|714981970668379961847904|-75|
|45|190493360060456087544591|-75|507565767362544076055383|-76|
|46|135248332105334665695287|-76|360410993663901673977784|-77|
|47|960483884395106423347720|-78|255980874111073191838351|-78|
|48|682259820679714038157617|-79|181851293036455602077518|-79|
|49|484737706790727870892778|-80|129217262550765827519163|-80|
|50|344474528652425567128943|-81|918366592645243018858079|-82|
|51|244848234048219589080718|-82|652828907872116274231372|-83|
|52|174069570868795195422032|-83|464159251637246218241228|-84|
|53|123774573161815939582897|-84|330077370355220821029174|-85|
|54|880277448861404293135834|-86|234769972376750474108778|-86|
|55|626158548739585077490873|-87|167010788884179248558621|-87|
|56|445474504072203568384753|-88|118828048442935683221263|-88|
|57|316980498850153670586291|-89|845596708197022944563820|-90|
|58|225585344101581448059869|-90|601831677194968540581475|-91|
|59|160566700939801086584815|-91|428402431012497292073555|-92|
|60|114304702767870359724330|-92|304994309225743374954338|-93|
|61|813831660250216072198335|-94|217166275096609627645946|-94|
|62|579515284003465980729476|-95|154650695825717506860207|-95|
|63|412717705738807050770609|-96|110145899384530958736301|-96|
|64|293966170159702982190207|-97|784584901280779685797761|-98|
|65|209409267164373907667552|-98|558939754038682080975154|-99|
|66|149192520605335653444626|-99|398237226858425566478994|-100|
|67|106303904716942392141453|-100|283771613076836034254439|-101|
|68|757531794900353745939234|-102|202229629792432970384258|-102|
|69|539884098229791606567974|-103|144134498136635683099248|-103|
|70|384810426595081969831176|-104|102739404133510841082794|-104|
|71|274307962012437221198611|-105|732404131487595220895880|-106|
|72|195557286949462200211854|-106|522165189373071423235511|-107|
|73|139428762862473445975794|-107|372312169902332123293844|-108|
|74|994196771958801749382009|-109|265489642867321544452009|-109|
|75|708978066036088219955020|-110|189333674309954052637146|-110|
|76|505629778211547673795981|-111|135035205770672020880488|-111|
|77|360637463187537129296803|-112|963172348511228598240695|-113|
|78|257244672326879884849443|-113|687065069642894033737207|-114|
|79|183509406647131603356551|-114|490148478480901781424341|-115|
|80|130919922909364738140581|-115|349697451314539193145741|-116|
|81|934087863278295558970201|-117|249511990868030395727749|-117|
|82|666505042712001461677197|-118|178042499027431066028163|-118|
|83|475611171185709635210331|-119|127054027727293767818406|-119|
|84|339416347583442190984407|-120|906744453562990210097329|-121|
|85|242239409863089008673208|-121|647161004391318574671541|-122|
|86|172896992707161192915018|-122|461923448269308775769255|-123|
|87|123412730439361634780070|-123|329729049910327810817274|-124|
|88|880971127784906464876632|-125|235382012226975598704001|-125|
|89|628914948511144681382038|-126|168041881132828401658542|-126|
|90|449003828564488580901521|-127|119974616182679316533844|-127|
|91|320579268843063553558376|-128|856619909774729575739141|-129|
|92|228900892643086619019091|-129|611664574530089700036219|-130|
|93|163450261465227030081435|-130|436781555151815761800589|-131|
|94|116721073098169956222414|-131|311918042278571196233637|-132|
|95|833561980722567385594438|-133|222762155235442434085072|-133|
|96|595320682980656956735331|-134|159098657658428804328849|-134|
|97|425194835724865826315158|-135|113635834835798623113677|-135|
|98|303702545789061212694821|-136|811684584988539668266297|-137|
|99|216936108668015673861632|-137|579805081293108203499818|-138|
|100|154966475507096822628066|-138|414189424257145767710426|-139|
|101|110704611346924323811985|-139|295895131374220350301850|-140|
|102|790888527041586909469748|-141|211396614248880708774748|-141|
|103|565048885728361883061459|-142|151035560261267185734808|-142|
|104|403717468306182735521898|-143|107914788486633447524734|-143|
|105|288462544490898765531521|-144|771086130378335412150296|-145|
|106|206120553771989154260581|-145|550991133708180127805296|-146|
|107|147289834720433475336061|-146|393736565020600996827430|-147|
|108|105255181747625656428824|-147|281375281509222671000461|-148|
|109|752199560795463685958132|-149|201087391911227709170850|-149|
|110|537577641557063073868674|-150|143715001035337398204869|-150|
|111|384208982557039310072736|-151|102715832948005818480071|-151|
|112|274607058730427445535109|-152|734159439461980628273062|-153|
|113|196278813906868253702455|-153|524760057891079414119329|-154|
|114|140298293356536641483172|-154|375101013663621340012849|-155|
|115|100287841278571915075532|-155|268134370743146422801494|-156|
|116|716903688316473354494783|-157|191678423677273328107268|-157|
|117|512495074189718180973414|-158|137028271376698983821649|-158|
|118|366382435670633880064604|-159|979632220417073337687227|-160|
|119|261936120855140792083642|-160|700376563088202243694306|-161|
|120|187271490778932448310288|-161|500743762563261231314924|-162|
|121|133894646997733158420011|-162|358026056758191153800554|-163|
|122|957347878650263643892234|-164|255993310078563140445459|-164|
|123|684527838888134618300571|-165|183044737126097569779000|-165|
|124|489471017146856833253565|-166|130888138009966404787530|-166|
|125|350007332644374724033487|-167|935960482759873782234124|-168|
|126|250288773994416220069090|-168|669312120668307710553730|-169|
|127|178986156279946891127127|-169|478645080456427388208540|-170|
|128|128000343937410849527815|-170|342304041110483370769620|-171|
|129|915411243695199444803784|-172|244806959007992403949623|-172|
|130|654688256499062443528923|-173|175084859578271970003145|-173|
|131|468237139819638235149274|-174|125223640180274840822132|-174|
|132|334896004307500762742749|-175|895646759545894666698669|-176|
|133|239533731198975299334751|-176|640618835992117234009336|-177|
|134|171330944509942320579418|-177|458220981928791072996129|-178|
|135|122551087345412135947690|-178|327764850754670532507038|-179|
|136|876618390749864945505564|-180|234456212289245207636179|-180|
|137|627069759615373062547773|-181|167715381623973219951591|-181|
|138|448572695857319003026568|-182|119976353250149621939669|-182|
|139|320893810482695962283602|-183|858281721992843192266611|-184|
|140|229562638287655902618296|-184|614009867332427797345203|-185|
|141|164229916959918854267382|-185|439270416689206800836316|-186|
|142|117493645553874097403465|-186|314267537990767688838350|-187|
|143|840596096906250502419502|-188|224842237190407169895261|-188|
|144|601410617126473585465183|-189|160866987538382290152445|-189|
|145|430294103343961344898711|-190|115097653343924499340740|-190|
|146|307871958653097097148102|-191|823524214180086233044832|-192|
|147|220285122767656715622157|-192|589245805662104579626338|-193|
|148|157619647890526683426847|-193|421625345323334677098737|-194|
|149|112783496299529339536855|-194|301694134983072672580862|-195|
|150|807031775715488845993897|-196|215882201989013764649340|-196|
|151|577491324695775765160707|-197|154481505958392943270164|-197|
|152|413247194023819679489781|-198|110546680296247038965125|-198|
|153|295722149784115644444774|-199|791087179057045145614761|-200|
|154|211625094060862261704711|-200|566124947939329746139078|-201|
|155|151446666982445589719316|-201|405144014999700833680476|-202|
|156|108383058506183706796451|-202|289945003718258224700432|-203|
|157|775661247651749691788036|-204|207506059388730769949919|-204|
|158|555126143967090322624312|-205|148509684223533938650708|-205|
|159|397301358162495365560664|-206|106288797205829639987822|-206|
|160|284352525231346288251040|-207|760726993544205889445478|-208|
|161|203517937054828124763450|-208|544475911478609559074893|-209|
|162|145665515554515449806972|-209|389705843392788462932799|-210|
|163|104260345631128378096577|-210|278935291106866580569573|-211|
|164|746259407986119105085356|-212|199654089627311661048240|-212|
|165|534156633819666612484267|-213|142909485110791401611630|-213|
|166|382345059442139440967690|-214|102294409324166828303678|-214|
|167|273684556193724158226362|-215|732235276151222521154811|-216|
|168|195908354303913004933403|-216|524151950149620390617284|-217|
|169|140237249315704864641703|-217|375207474333408520499380|-218|
|170|100387926502184731398789|-218|268592191078595143473796|-219|
|171|718633012734940536465948|-220|192274999546105396927439|-220|
|172|514446641044167756423609|-221|137644766701449852211586|-221|
|173|368282355741274906945812|-222|985380470510117122814185|-223|
|174|263650626659998755557843|-223|705432515705312688405730|-224|
|175|188748686487276655469973|-224|505026526655091499078694|-225|
|176|135128271033025286107685|-225|361559700061749826055730|-226|
|177|967421138043695441875684|-227|258852804736287716697011|-227|
|178|692615035876964690659649|-228|185324434504303121897843|-228|
|179|495878375825496448407024|-229|132684247315161121265920|-229|
|180|355030169068762086609067|-230|949976458199669549094814|-231|
|181|254192133849167594992668|-231|680163060318339688365269|-232|
|182|181997590430429343691069|-232|486989824790530435076770|-233|
|183|130309410322697481845439|-233|348685033214296831105068|-234|
|184|933023234047543918866099|-235|249662449732775842848378|-235|
|185|668060207886084976800740|-236|178763800961589356769636|-236|
|186|478349304287841597092557|-237|128000685345735762244278|-237|
|187|342516120761625350770639|-238|916539746765333902713530|-239|
|188|245257979809516795290482|-239|656291135419145886434570|-240|
|189|175618987870786237107965|-240|469945974065611270398705|-241|
|190|125755190883714318474397|-241|336515772053326979693193|-242|
|191|900505634784879722680426|-243|240973311250774337765017|-243|
|192|644841453326595174526374|-244|172559325697919250366928|-244|
|193|461769663914238187685987|-245|123570223058774472445879|-245|
|194|330676798310676017641822|-246|884901784880619379511940|-247|
|195|236803362185752080998651|-247|633697649473884409376700|-248|
|196|169581221627169175808136|-248|453810820464950111003948|-249|
|197|121443241549499101613726|-249|324992444441475506212713|-250|
|198|869710233827088455700553|-251|232743355697009299922189|-251|
|199|622847020417222576984446|-252|166681297302071836513866|-252|
|200|446060459098300597494440|-253|119371856872242798939398|-253|
|201|319456355401954928622739|-254|854914079430137843493956|-255|
|202|228788796288393367515836|-255|612277609159399869357852|-256|
|203|163856372360831324413464|-256|438510120390549540832094|-257|
|204|117353818859580026400338|-257|314062545716867954729056|-258|
|205|840497399890382442446622|-259|224935448551347583066567|-259|
|206|601978148706054979375232|-260|161103449502154053038026|-260|
|207|431151830598690633202246|-261|115387006204492698433135|-261|
|208|308805371812038771776185|-262|826445180588915036102635|-263|
|209|221179317790093285383053|-263|591938010791993014971729|-264|
|210|158419700915669294615874|-264|423978065747326027032573|-265|
|211|113469416955310018809236|-265|303679506856639625886153|-266|
|212|812743247498307844131724|-267|217516632395852450155802|-267|
|213|582147159225062790052150|-268|155802455931458706810580|-268|
|214|416981718934310745030687|-269|111599159860522301052801|-269|
|215|298679917849537952244691|-270|799378206519252982213540|-271|
|216|213943827785842192510841|-271|572596107362257655008920|-272|
|217|153249189760858841774613|-272|410156070518435372438116|-273|
|218|109774446474766698477225|-273|293801844716042899021948|-274|
|219|786337388127250851074960|-275|210457531744859994323516|-275|
|220|563275879290744819982157|-276|150757513215953238029528|-276|
|221|403494760892500097765839|-277|107993583947817692814871|-277|
|222|289040781209070072224653|-278|773608796786534376242266|-279|
|223|207054551026408911726070|-279|554177974336816272467692|-280|
|224|148325163308390582217536|-280|396991765579887665340280|-281|
|225|106254968427552437857489|-281|284392457432767076509595|-282|
|226|761181064651583551794576|-283|203731859086921424214595|-283|
|227|545294334569430291361103|-284|145949994639650936494605|-284|
|228|390641372422947821634475|-285|104557079015804856099204|-285|
|229|279852823827535291040028|-286|749043409131537283236258|-287|
|230|200486584841094908404092|-287|536617315003033921667408|-288|
|231|143629971504883813466531|-288|384438160657817439786690|-289|
|232|102898472222944469069506|-289|275418036473594828257386|-290|
|233|737185593940724871982854|-291|197316002338959041130721|-291|
|234|528139656237530206897044|-292|141363160641171137915115|-292|
|235|378376981693271691317493|-293|101277776873061113349108|-293|
|236|271084443586148989352238|-294|725597893300410748869136|-295|
|237|194217521276315856884859|-295|519854459302260722369299|-296|
|238|139147724558703302062131|-296|372452941431299814245842|-297|
|239|996936894169273978524714|-298|266848573089132524274105|-298|
|240|714271058993513629741569|-299|191188678259846886055756|-299|
|241|511755162496290927205182|-300|136981915400048768136301|-300|
|242|366661383984720333555095|-301|981449696145508032596818|-302|
|243|262707121166746681860259|-302|703196290006238151601039|-303|
|244|188227128756655665092727|-303|503835520039602897656686|-304|
|245|134864069278575399155662|-304|360997876662631612762602|-305|
|246|966304365532049496063159|-306|258656941702724728211540|-306|
|247|692365204518849757272189|-307|185330639665466958894516|-307|
|248|496089582369434084363182|-308|132792601052254242511238|-308|
|249|355458196108121070117044|-309|951489649704199530479520|-310|
|250|254695036526731511333277|-310|681769814032749310414144|-311|
|251|182497082453271917911833|-311|488511677933307653266507|-312|
|252|130765999493637181624563|-312|350038315484675106812577|-313|
|253|936994818545791845315839|-314|250818546395648255079141|-314|
|254|671402499443004712525904|-315|179724426807007095256375|-315|
|255|481096396345584058979389|-316|128782822820828565408868|-316|
|256|344734392618351319768129|-317|922809632985691227139489|-318|
