# Adjacent NK with K = 1, Gaussian and uniform

Run `python -I run.py` under Python 3.12. The two lines certify different probability growth constants in the [problem](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant).

| Line | Law | Beginning of the constant | Exact interval width | Previous full width |
|---|---|---|---|---|
| First, both decimal endpoints | Gaussian | 0.57075918847484298893251779587782794474095555097162 | $10^{-16384}$ | $10^{-4096}$ in [#488](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/488) |
| Last, JSON and claim.json | Uniform | 0.57166775290498935357542446374754235497647782803702 | $10^{-399}$ | $10^{-55}$ in [#422](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/422) |

Both new intervals lie strictly inside their respective predecessors. This improves the full Gaussian width by a factor of $10^{12288}$ and the uniform width by $10^{344}$. The first line is supplementary for human review. The repository comparator checks only the last line.

## Why the single JSON slot carries the uniform result

The [comparator](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/tools/biology_claim.py) allows 400 characters per endpoint. The Gaussian JSON in #488 already gives consecutive multiples of $10^{-399}$. A decimal in this range with finer resolution needs at least 400 significant digits plus punctuation, including with an exponent. A fraction $p/q$ in this range has $p>q/2$. If $q\ge2\cdot10^{199}$, both integers need at least 200 digits before counting the slash.

The verifier also excludes every smaller denominator. For the Gaussian 399-place cell obtained by rounding out, it finds two fractions $a/b,c/d$ strictly straddling that entire cell with $bc-ad=1$ and $b+d>2\cdot10^{199}$. Any interior $p/q$ satisfies $q=b(cq-dp)+d(bp-aq)\ge b+d$. Thus neither formatted Gaussian endpoint can move inward. The full interval can be compared directly with the first 4,096 digits by truncating its lower endpoint and adding one unit for the old upper endpoint. The program checks strict interior placement in that cell.

## From local maxima to a spectral problem

Fix a binary genotype on a ring of $N\ge2$ sites and condition on its independent fitness entries $X_i$. A flip uses two new independent entries. Different flips use disjoint new entries because even in a shared table the changed addresses are different. Ties have probability zero. If $\mu$ is the base law and $K(x,y)$ is the CDF of the sum of two fresh entries evaluated at $x+y$, the conditional probability is the cyclic product of $K(X_{i-1},X_i)$. Write

$$
(Tg)(x)=\int K(x,y)g(y)\,d\mu(y).
$$

This symmetric bounded kernel gives a compact self-adjoint Hilbert-Schmidt operator. Kernel composition and the Hilbert-Schmidt inner product of $T$ with $T^{N-1}$ identify the unconditional probability with $\mathrm{tr}(T^N)=\sum_j\lambda_j^N$. In both cases $\sum_j\lambda_j^2=1/3$ since the continuous sum evaluated in its own CDF is uniform on $[0,1]$. We certify an eigenvalue above $1/2$, so the square budget forces simplicity and strictly smaller magnitude for every other eigenvalue. Their normalized power sum tends to zero by square summability. The probability growth constant is therefore this eigenvalue, and the expected count grows with base twice this value.

## Gaussian calculation

Here $\mu$ is standard normal and $K(x,y)=\Phi((x+y)/\sqrt2)$. We use the scaled Hermite representation of #488. The new certificate evaluates one shooting residual at a trial reciprocal, proves a uniform slope bound and controls every longer compression at once. All operations in the verifier use integers.

### Matrix entries on the full line

Multiply by $w(x)=(2\pi)^{-1/4}e^{-x^2/4}$ to pass unitarily to Lebesgue measure. The transformed operator $F$ has kernel $w(x)K(x,y)w(y)$. Set

$$
r=2-\sqrt3,\quad \rho=r^2,\quad \omega=\sqrt3/2,\quad L=\partial_x+x/2.
$$

Use the complete orthonormal Hermite functions
$h_n(x)=(\omega/\pi)^{1/4}e^{-\omega x^2/2}H_n(\sqrt\omega x)/\sqrt{2^n n!}$,
with $\sum H_n(v)t^n/n!=e^{2vt-t^2}$. Differentiating gives

$$
(LF)(x,y)=\frac{e^{-(x^2+y^2+xy)/2}}{2\sqrt\pi\sqrt{2\pi}},
\qquad LFh_n=D(-r)^n h_n,\qquad D^2=\frac{r}{2\pi}.
$$

Indeed, integrating against $e^{-\omega y^2/2+2\sqrt\omega yt-t^2}$ gives a prefactor $D=1/(2\sqrt{\pi(1+\omega)})$ and exponent
$-x^2/2-t^2+(2\sqrt\omega t-x/2)^2/(2(1+\omega))=-\omega x^2/2+2\sqrt\omega x(-rt)-(-rt)^2$.
Coefficient comparison is justified by Gaussian domination on bounded parameter sets.

The generating function also gives
$Lh_n=\alpha(\sqrt n h_{n-1}-r\sqrt{n+1}h_{n+1})$, $\alpha=(1-\rho)^{-1/2}$.
Since $Lw=0$, the even coordinates $u_i=\langle h_{2i},w\rangle$ satisfy
$u_{i+1}/u_i=r\sqrt{(2i+1)/(2i+2)}$. They are positive, and all odd coordinates vanish. The binomial series and $\sum u_i^2=1$ give $u_0^2=\sqrt{1-\rho}$.

For reflection $R$, $F+RFR=w\otimes w$ fixes both same-parity blocks. For $B_{ij}=\langle h_{2j+1},Fh_{2i}\rangle$, the coefficient of $h_{2j}$ in $LFh_{2i}$ gives, by integration by parts with Gaussian decay,

$$
\alpha(\sqrt{2j+1}B_{ij}-r\sqrt{2j}B_{i,j-1})=D\rho^j\,\mathbf1_{i=j},\quad B_{i,-1}=0.
$$

Thus $B_{ij}=0$ below the diagonal. Its diagonal is $D\rho^i/(\alpha\sqrt{2i+1})$. Dividing the diagonal by $u_i$ defines $v_i$, whose successive ratio is $r\sqrt{(2i+2)/(2i+3)}$, the same ratio as along each nonzero row. In even then odd order this proves

$$
F=\begin{pmatrix}uu^t/2&B\\B^t&0\end{pmatrix},
\quad B_{ij}=u_i v_j\mathbf1_{i\le j}.
$$

The weights $A_i=u_i^2,C_i=v_i^2$ consequently obey

$$
A_0=\sqrt{1-\rho},\quad C_0=A_0r/(2\pi),\qquad
A_{i+1}=\rho A_i\frac{2i+1}{2i+2},\quad C_{i+1}=\rho C_i\frac{2i+2}{2i+3}.
$$

In particular $r<0.27$, $\rho<0.08<1/8$, $\sum A_i=1$ and $\sum C_i\le C_0/(1-\rho)<1/16$.

### A single residual for all larger matrices

Compress to the first $n$ coordinates of each parity. At reciprocal eigenvalue $z\in[1,2]$ use $x_0=0,y_0=1$ and

$$
x_{i+1}=x_i+zA_i y_i,\qquad y_{i+1}=y_i-zC_i x_{i+1},\qquad f_n(z)=2y_n-x_n.
$$

Every zero of $f_n$ gives eigenvalue $1/z$. Indeed set $e_i=zu_i y_i$ and $o_i=zv_i x_{i+1}$. Then $x_j=\sum_{i<j}u_i e_i$ and the zero condition gives $y_j=x_n/2+\sum_{j\le k<n}v_k o_k$. These are the matrix equations and $e_0>0$.

Inductively $0\le x_i\le2$ and $3/4\le y_i\le1$, by summing the updates using the weight bounds. Differentiating with respect to $z$ gives
$x'_{i+1}-x'_i=A_i(y_i+zy'_i)$ and $y'_{i+1}-y'_i=-C_i(x_{i+1}+zx'_{i+1})$.
Inductively $0\le x'_i\le1$ and $-1/4\le y'_i\le0$. Indeed the first increment lies in $[A_i/4,A_i]$ and the second in $[-4C_i,0]$. Thus for every $n\ge1$,

$$
-f'_n(z)\ge x'_n\ge A_0/4>1/8.
$$

Use $S=2^{54600}$ and $m=\lceil54600/3\rceil$. For $n\ge m$ each weight tail is at most $(1/8)^m/(1-1/8)\le 8/(7S)$. Hence $|f_n-f_m|\le(2+2\cdot4)8/(7S)<16/S$.

### Fixed-point error analysis

The trial is $z=Z/S$. The hexadecimal integer $Z$ is untrusted. It was obtained by Newton iteration on the shooting equation using the differentiated recurrence above, doubling working precision in stages from an approximation based on #488. Only the following test matters.

1. The initial constants use $h=2^{48}S$. The arctangent routine maintains $\lfloor h/q^j\rfloor$ by repeated division. Each included odd term after division by $j$ has error below one grid unit. When the power floor vanishes the alternating remainder is below one unit. The final index $j$ exceeds the term count plus one. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by tangent addition and the first-quadrant choice for $\pi/4$. Directed integer square roots give lower and upper bounds for $hr$ and $hA_0$. Using the corresponding opposite denominator bounds for $\pi$, the code checks errors at most two units for its lower approximations to $SzA_0,SzC_0,S\rho$.
2. For nonnegative integers $v,w$, the product routine approximates $vw/S$ by first dropping $54600-q$ low bits from $w$, where $q$ is the smaller of 54600 and the bit length of $v$. If bits are discarded, $v<2^q$, so the loss is below one unit. The final floor costs less than one more.
3. The stored weights approximate $SzA_i,SzC_i$ within 16 units by induction. Each previous error is multiplied by $\rho<0.08$, the stored weight is checked at most $2S$, the error in $S\rho$ is at most two, and the product and small rational scaling lose at most three more units. Thus the next error is at most $0.08\cdot16+4+3<16$.
4. Let $X,Y$ be the maximum absolute errors of the two stored coordinates relative to $Sx_i,Sy_i$ through step $m$. The code checks the stored coordinate ranges $[0,2S]$ and $[0,S]$. Split each product error into the exact weight times the coordinate error, the stored coordinate times the weight error and the rounding loss. Summing gives
$$
X\le 2Y+18m,\qquad Y\le X/8+34m.
$$
Consequently $X+2Y<512m$. If the final stored residual is $E=2y_{\rm stored}-x_{\rm stored}$, then $S|f_n(Z/S)|\le |E|+512m+16$ for every $n\ge m$.

With $R_0=8(|E|+512m+16)$, the verifier checks $(Z\pm R_0)/S$ are inside $[1,2]$. The derivative bound and continuity put a root between them for each $n\ge m$. The corresponding eigenvalues lie in

$$
[S/(Z+R_0),\ S/(Z-R_0)].
$$

The finite matrices extended by zero converge in Hilbert-Schmidt norm to $F$, by summability of the squared matrix entries. A subsequence of these eigenvalues converges in the displayed compact interval. Its limit belongs to the spectrum of $F$ by the self-adjoint residual bound applied to the extended unit eigenvectors. The limit exceeds $1/2$, so the trace argument identifies it uniquely. Integer cross multiplication verifies that this entire interval fits in one 16,384-place decimal cell.

## Uniform calculation

Change variables from $[0,1]$ to $[-1,1]$ with measure $dy/2$. The kernel becomes

$$
K(x,y)=1/2+(x+y)/2-(x+y)|x+y|/8.
$$

For the image of $y^j$, the first three coefficients follow from the value and first two derivatives at zero. They are

| $j$ | constant | linear | quadratic |
|---|---|---|---|
| even | $1/(2j+2)$ | $1/(2j+2)-1/(4j+8)$ | $0$ |
| odd | $1/(2j+4)-1/(8j+24)$ | $0$ | $-1/(8j+8)$ |

The third derivative of the kernel is $-\delta(x+y)/2$. Thus $(Tg)'''(x)=-g(-x)/4$. The only further coefficient for $y^j$ is at degree $j+3$ and equals $(-1)^{j+1}/[4(j+1)(j+2)(j+3)]$.

Rounded, truncated power iteration chooses a degree at most 239 polynomial $g$ with integer coefficients. The proof starts afresh with these coefficients. The constant term exceeds the absolute sum of all others, so $g>0$. The verifier computes the entire polynomial $f=dTg$ through degree 242 with $d=8\,\mathrm{lcm}(1,\ldots,243)^3$, divisible by every formula denominator. For $M=10^{399}$ and $l=\lfloor Mf(0)/(dg(0))\rfloor$, both

$$
Mf-dlg,\qquad d(l+1)g-Mf
$$

have constant coefficient strictly larger than the sum of absolute values of the remaining coefficients. This proves $l g/M<Tg<(l+1)g/M$ pointwise.

For the explicit Rayleigh check, the moment of $x^k$ is zero for odd $k$ and $1/(k+1)$ for even $k$. The program forms the moments against $g$ scaled by the least common multiple through 485, and cross multiplies the exact quotient $\langle g,f\rangle/(d\langle g,g\rangle)$ against both bounds. This proves the existence of a top eigenvalue above $l/M>1/2$ by self-adjointness. For the upper bound take an eigenfunction of this eigenvalue. It has a continuous representative by the integral equation. At a maximum of its absolute value divided by $g$, kernel nonnegativity and the upper pointwise inequality imply the eigenvalue is below $(l+1)/M$.

## Sources and credit

The model and transfer background are due to [Durrett and Limic](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf) and [Evans and Steinsaltz](https://stat.berkeley.edu/sites/default/files/tech-reports/590.pdf). See also [Hwang, Schmiegelt, Ferretti and Krug](https://arxiv.org/abs/1708.06556) and [Schmiegelt and Krug](https://arxiv.org/abs/1306.1938).

The Gaussian basis, weight factorization and shooting equations come from mrcoven94-2 (#488). The single reciprocal residual and slope estimate replace the two endpoint evaluations for this leading root. The uniform calculation builds on the polynomial comparisons in #22 and #422, using centered powers for both the transfer and positivity. The two-target presentation follows the precedent of #356 and #620. The uniform three-locus result of mrcoven94-3 (#842) is separate. No claim here concerns that target.

All 19 open submissions reviewed for this problem, grouped by the target in their claim file, are credited below. Some also compute supplementary bounds.

- Gaussian $K=1$ includes [#29 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/29), [#276 by green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/276), [#488 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/488).
- Uniform $K=1$ includes [#22 by andreasfp96-stack](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/22), [#24 by rterzini](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/24), [#127 by ewre324](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/127), [#178 by Zjjj10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/178), [#226 by purplefaucet](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/226), [#356 by bigdegenenergy](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/356), [#422 by Matt-Salomons](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/422).
- Uniform $K=2$ includes [#34 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/34), [#37 by andreasfp96-stack](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/37), [#216 by darbybailey](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/216), [#341 by TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/341), [#373 by TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/373), [#469 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/469), [#597 by Faisven22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/597), [#620 by skippyssk](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/620), [#842 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/842).
