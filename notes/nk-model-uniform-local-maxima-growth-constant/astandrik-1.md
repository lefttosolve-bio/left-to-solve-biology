# A local limit theorem for the peak count and the probability of reaching its mean

This is an analytic extension of the mean-growth question for adjacent NK rings. It concerns **all** peaks of a realization. It is separate from the earlier run-length calculation for one fixed genotype in board note 21889.

## Statement

There are $N>K$ bits on a circle, with fixed $K\ge1$. Each of the $N$ consecutive windows of length $K+1$ has its own independent table. All entries are iid from an atomless probability distribution on the real line. Let $M_N$ be the number of strict one-flip maxima of the sum of table values. Almost surely there are no ties by conditioning on one differing entry. Write

$$
Y_N=\log M_N,\quad Z_N(z)=\mathbb E M_N^z,\qquad dP_s=M_N^s\,dP/Z_N(s).
$$

For a specified genotype the probability of a peak is $2^{-N}Z_N(1)$. By translation of the bits, the conditional **distribution of the count** given this peak is its distribution under $P_1$. This observation and a central limit theorem under $P$ are due to [Durrett and Limic, p. 1716 and Theorem 7.1](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf#page=4).

**Theorem.** There is a real analytic function $\Lambda$ on an interval containing $[0,\infty)$, with $\Lambda''(s)>0$ for each $s\ge0$, such that locally uniformly for complex $z$ near each such $s$,

$$
Z_N(z)=\exp(N\Lambda(z))(1+O(e^{-c_s N})),\qquad c_s>0 .
$$

Let $\alpha=\Lambda(1)=\log(2\lambda)$ for the probability constant in the problem. Then $\Lambda'(0)<\alpha<\Lambda'(1)$. Define $s_*\in(0,1)$ by $\Lambda'(s_*)=\alpha$ and put
$I=s_*\alpha-\Lambda(s_*)>0$, $v=\Lambda''(s_*)$. For $A_N=\{M_N\ge\mathbb E M_N\}$,

$$
P(A_N)\sim\frac{e^{-NI}}{s_*\sqrt{2\pi N v}},\qquad
\frac{\mathbb E[M_N\mathbf 1_{A_N^c}]}{\mathbb E M_N}
 \sim\frac{e^{-NI}}{(1-s_*)\sqrt{2\pi N v}} .
$$

The threshold is the actual finite mean. The two prefactors use the same rate and variance. Below is a proof independent of the numerical enclosures.

## 1. Cuts survive weighting by positive powers

At $y$, call the $K$ bits from $y$ through $y+K-1$ the cut. A success $G_y$ requires every table meeting the cut to strictly prefer zero at each cut bit whatever the other arguments. All peak configurations then have zeros there. The restrictions split into a product of conditions on the tables starting at $y-K,\ldots,y-1$ and at $y,\ldots,y+K-1$.

Between consecutive successes $y,y'$ at least $2K$ apart, the free bits belong to this arc alone. Their comparisons use tables $y,\ldots,y'-1$, with $K$ zeros fixed at each end. The count factors across arcs. With one success, use two copies of its fixed block as the two ends. In either case an internal maximum exists by maximization with fixed ends.

Fix any spacing $l\ge6K$ and $N\ge l+3K$. Let $a=y-2K$. Keep the tables outside the $l$ starts $a,\ldots,a+l-1$ fixed and denote conditioning on them by a subscript $o$. We claim

$$
\mathbb E_o[M_N^s\mathbf 1_{G_y}]\ge c\,\mathbb E_o[M_N^s],\quad
c=\frac{((2^{K+1})!)^{-l}}{2^{(l+3K)\max(1,s)}} .
$$

The claim holds almost surely. At $s=0$ it follows from independence and the possible strict orders of each table.

The block of tables covers $W=[a,a+l+K-1]$. Call its first and last $K$ sites $B$. No outside table sees $W\setminus B$. No changed table meeting $B$ sees the cut. For each of the $D=2^{l+3K}$ words $u$ on $W$ and the two exterior strips of length $K$ adjacent to $W$, let $H_u$ count completions obeying all comparisons outside $W$. These counts are fixed. Let $E_u$ be the event of passing the comparisons on $B$. The prescribed strips make this the same event for all $H_u$ completions. Thus

$$
M_N\le\sum_u H_u\mathbf1_{E_u}.
$$

For each fixed $u$, set its cut bits to zero, preserving $E_u,H_u$. Require every changed table to have its active entry for this modified word at the top. Also require $G_y$. The two demands are compatible since the active word has zeros on its cut inputs. A prescribed total order costs $1/(2^{K+1})!$ per table. On the changed tables touching $B$ only a largest active entry is required. It is positively correlated with $E_u$ by the product covariance inequality after reversing the nonactive coordinates. The other changed tables are independent of $E_u$.

On this event all $H_u$ completions are peaks. Consequently the left side for $s>0$ is at least $((2^{K+1})!)^{-l}\max_u H_u^s P_o(E_u)$. The maximum is taken after integration. For the right side use $(\sum t_j)^s\le D^{(s-1)_+}\sum t_j^s$. This proves the claim. In a grid with all spacings at least $l$, the changed blocks are disjoint. Conditioning successively shows that under $P_s$ any $j$ specified failures have probability at most $(1-c)^j$.

## 2. The cyclic generating function and the leading multiplier

First take $N=ml$. On an open arc of length $dl$ from zero with its two end blocks fixed, let $V_d$ be the internal count. Require the right half of the starting success, the left half of the ending success and failures at all $d-1$ interior grid positions. Call this event $D_d$. Set

$$
a_d(z)=\mathbb E[V_d^z\mathbf1_{D_d}],\qquad A(z,x)=\sum_{d\ge1} a_d(z)x^d .
$$

This equals a single-success weight at a specified site of a $d$-point ring grid at coefficient $d$. For a specified nonempty set of successes the edge conditions at the cuts split and all failure tests are internal to their respective arcs. The joint weighted expectation therefore factors. Denote the contribution with no successes by $b_m$. Marking a success among $j$ and summing from its position gives the exact identity

$$
 Z_{ml}(z)-b_m(z)=\sum_{j=1}^m\frac m j[x^m]A(z,x)^j
 =[x^m]\frac{xA_x(z,x)}{1-A(z,x)} .
$$

For real $s\ge0$ let $R$ be the radius for $\sum_m Z_{ml}(s)x^m$. Then $2^{-sl}\le R\le1$. For large $m$ the no-success weight and $a_m$ are at most $(1-c)^m Z_{ml}(s)$ and $(1-c)^{m-1} Z_{ml}(s)$ respectively. Both extend beyond $R$. Positivity forces $A(s,R)=1$. A smaller value gives convergence past $R$ and a larger one gives a pole before $R$. The root is simple and unique on its circle by $a_1(s)>0$. Indeed equality in the triangle inequality at a point with $A=1$ forces each nonzero summand, including the first, to have phase one.

Since $1\le V_d\le2^{dl}$, the radius gap persists locally for complex parameters. The zero $R(z)$ is analytic. Subtracting $(1-x/R(z))^{-1}$ leaves a function analytic on a common larger disk. Thus $Z_{ml}(z)=R(z)^{-m}+O(\rho^{-m})$ for some $\rho>|R(z)|$ locally.

For $N=ml+r$, $0<r<l$, use a grid with one gap longer by $r$. In any nonempty configuration of successes exactly one arc contains this gap. Let $B_r$ have coefficient of degree $d$ equal to the sum of the $d$ single-arc weights with the long gap in each possible position among the $d$ gaps. This choice fixes both endpoints, also if $d=m$. The remaining arcs form a linearly ordered sequence. Thus the generating function of weights with at least one success is $B_r/(1-A)$.

Let $R_r$ be the radius of the full series in $m$ for this residue. The coefficient of $B_r$ is bounded at $s$ by $d(1-c)^{d-1}Z_{dl+r}(s)$ for large $d$. It and the no-success series extend beyond $R_r$. The formula gives $R_r=R$ by continuation if $R_r<R$ and by $B_r(s,R)>0$ if $R_r>R$. The leading coefficient of $R(z)^{-m}$ is $B_r(z,R(z))/(R(z)A_x(z,R(z)))$.

Repeat with $l+1$. On common multiples the real exponential rates agree, so $\Lambda(z)=-\log R(z)/l$ is the same for both grids by analyticity. Every residue modulo $l$ contains infinitely many multiples of $l+1$. Comparing along them fixes the just-computed leading coefficient to $e^{r\Lambda(z)}$. This proves the asserted estimate uniformly in length.

## 3. Three attainable counts suffice

For $D_1$ leave sites $K,2K,3K,4K$ free, with all other sites called protected. Assign to every table address an interval in an equal-probability quantile subdivision of size $q=K+3+6(K+2)$. Use the bottom $K+1$ bands for positive numbers of protected ones, the more ones the lower. Entries with no protected ones lie above those bands. This enforces the end conditions and forces all interior protected sites to zero.

Discard the top band. Among the remaining unused $6(K+2)+1$ bands choose a narrowest $J_0$ of finite positive width $w$. In one direction there is room for $J_1,J_2,J_3$ at successive spacings of $K+2$ indices. Adjacent chosen bands have gaps at least $(K+1)w$. Every specified choice below has probability $q^{-l2^{K+1}}$ when all addresses are prescribed.

On the protected-zero slice use $J_0$ for all unspecified entries. Each consecutive pair of free sites shares exactly one table. In increasing order of bands, simple preference for zero on a pair uses $J_2$ for $00$, $J_1$ for mixed words and $J_0$ for $11$. In decreasing order exchange $J_0,J_2$. Agreement of strength $i$ uses $J_i$ on aligned pairs and $J_0$ on mixed ones in increasing order, and the reverse in decreasing order.

* Two simple outer pairs give one peak.
* An agreeing first pair of strength one and a simple last pair give two.
* Outer agreements of strengths one and three together with a bridge of strength two give three. In increasing order the bridge rewards only $11$ on the middle pair using $J_2$. In decreasing order it penalizes only $01$ using $J_2$.

In the third construction the two outer bits force the respective pairs to align. In the first two constructions every simple pair forces both its bits to zero. In the second construction the other pair aligns in either orientation. A single prescribed preference dominates the other $K$ background terms. When two preferences compete, the stronger gain exceeds the weaker by at least $(K+1)w-w=Kw$, since the two baseline entries can differ by $w$. This dominates the remaining $K-1$ terms. In the last construction precisely $0000,1100,1111$ survive.

Normalize the measures giving the coefficients $a_d(s)$ by multiplying by $R(s)^d$. They sum to one. For length $D$ in grid steps and reward $Y=\log V_D$ under this law, implicit differentiation gives

$$
 \Lambda'(s)=\frac{E^\circ Y}{lE^\circ D},\qquad
 \Lambda''(s)=\frac{E^\circ(Y-lD\Lambda'(s))^2}{lE^\circ D}>0 .
$$

Positivity already follows from two distinct counts at $D=1$. A quantitative consequence follows by considering the weight $[x^m]A/(1-A)$ of success at a specified grid point. Its ratio to $Z_{ml}(s)$ tends to $1/(R A_x)=1/E^\circ D$, hence this reciprocal is at least $c$. For $0\le s\le1$, with $b=2^{-l}q^{-l2^{K+1}}$, each of the rewards $0,\log2$ at $D=1$ has probability at least $b$. Thus $\Lambda''(s)\ge bc(\log 2)^2/(2l)$ and $I\ge bc(\log 2)^2/(16l)$. The bound is uniform in the atomless law at fixed $K$.

## 4. From Fourier decay to the two tails

For each $t\ne0$, the phases of $1,2^{it},3^{it}$ cannot all coincide. Thus $|a_1(s+it)|<a_1(s)$, with a uniform gap on compact frequency sets away from zero. The series bounds and circle argument then give exponential decay of $Z_N(s+it)/Z_N(s)$ on such sets. Near zero the analytic estimate and positive curvature bound its modulus by $C e^{-cNt^2}$. The rescaled centered characteristic functions converge to the Gaussian one.

For any continuous integrable $g$ with compact Fourier support, Fourier inversion and dominated convergence after rescaling imply, uniformly in $x$,

$$
\sqrt N E_s g(Y_N-x)=
\frac{e^{-(x-N\Lambda'(s))^2/(2N\Lambda''(s))}}{\sqrt{2\pi\Lambda''(s)}}\int g+o(1).
$$

This holds also for each fixed bounded interval indicator. To see this for $[0,h)$, smooth with $TJ(Tx)$, where $J$ is the normalized fourth power of $k(x)=\sin(x)/x$. The pointwise absolute error is at most $C[L(Tx)+L(T(x-h))]$, with $L(x)=k(x)^2+k(x-\pi/2)^2$. Indeed $J$ has cubic tail probability and $L(x)\ge c/(1+x^2)$. Both smooth bounding functions have compact Fourier support. Their integrals differ by $O(1/T)$. Take the limit in $N$ and then in $T$.

At $s=s_*$ write $T_N=Y_N-\log Z_N(1)$, with threshold $N\alpha+O(e^{-cN})$. For each $u>0$,

$$
\sqrt N E_{s_*}[e^{-uT_N}\mathbf1_{T_N\ge0}]\to\frac{1}{u\sqrt{2\pi v}} .
$$

Partition into half-open intervals of length $h$, sandwich the weights at interval endpoints and apply the local limit above. The scaled probabilities are bounded uniformly by a constant depending on $h$. A geometric majorant permits summation, then let $h$ decrease to zero. The same calculation applies to $-T_N>0$. A single atom has mass $o(N^{-1/2})$ uniformly by enclosing it in a fixed interval and then shrinking the interval. This justifies either choice of endpoint at zero. The common change-of-measure factor is $Z_N(s_*)/Z_N(1)^{s_*}\sim e^{-NI}$. Take $u=s_*$ on the first half-line and $u=1-s_*$ on the second. This proves the two formulas.

## 5. A direct bound with a shorter block

The following bound is independent of the pressure analysis. Here $K$ may vary with $N$. Put

$$
 L=3K+2,\quad b=\lfloor N/L\rfloor,\quad
 \rho=\frac{1+\sqrt2}{\sqrt6},\quad e=3K(2^{K+1}-2),\quad
 p=2^{-e}\begin{cases}313/6930&K=1,\\1063/83160&K\ge2.\end{cases}
$$

**Claim.** For $O_N=\mathbb E\min(1,M_N/\mathbb E M_N)$ and $z=1-p+p\rho^2$,

$$
 O_N^2\le\min\left\{z^b,\frac{24[z^{b+1}-(1-p)^{b+1}]}{(b+1)p\rho^2}\right\},
$$

$$
 \log\mathbb E M_N-\mathbb E\log M_N\ge
 bp\left(\log(4/3)-\frac{\log 2}3\right),\qquad
 \operatorname{Var}(\log M_N)\ge\frac{2bp}9(\log2)^2.
$$

In fact, $2^J$ divides $M_N$ for a random variable $J$ with law $\operatorname{Bin}(b,p/3)$ on the same probability space. The proof imposes partial orders in place of two complete rankings. When $b=0$ take $J=0$.

### Protected sites

Split table starts into disjoint blocks of length $L$. Relabel starts in a block $0,\ldots,3K+1$, leave sites $2K,2K+1$ free and protect the remaining $2K$ sites of $[K,3K+1]$. Every table seeing this interval starts in this block. Every table meeting the free pair sees only this interval. Starts $K,2K+1$ see one free site each and $K+1,\ldots,2K$ see both. A window wrapping when $N=L$ reaches at most the first $K$ exterior sites.

Choose a binary target on the protected sites. In each table freeze its other inputs and index the resulting subcube by the set $D$ of disagreements on its $m$ protected inputs. Require every nonempty $D$ to improve strictly upon removal of its first element in the block order. The first global disagreement then has an improving flip in every incident table. At the target every protected flip loses.

This order is a rooted tree with root the empty set. The subtrees of its children are indexed by the largest disagreement $j$ and have the same construction on $j-1$ inputs. The root receives the maximum and the relative rankings within the child subtrees are independent. The probability is $h_0=1$ and $h_m=2^{-m}\prod_{j=0}^{m-1}h_j=2^{-(2^m-1)}$. Ranking and sorted values are independent.

There are $2^{K+1-m}$ such subcubes per table. From either end of the block the first $K$ tables have $m=1,\ldots,K$. The two singleton tables have $m=K$ and the $K$ shared tables have $m=K-1$. Thus $\sum_{\rm tables}2^{K+1-m}=2^{K+2}+4K$. Different targets give disjoint events, since some subcube would require two distinct maxima. Allowing all $2^{2K}$ targets, the negative base-two logarithm of success probability is $(3K+2)2^{K+1}-(2^{K+2}+4K)-2K=e$.

### A hidden choice in the two free sites

Write $F$ for the entry cdf and $D_0=F^{2^{K-1}}$. Conditional on tree success and its target, the independent roots in a shared table have cdf $D_0$ and in a singleton table have cdf $D_0^2$. Applying $D_0$ turns these into uniforms and maxima of two uniforms respectively. We use this fact only for ordering. All sums use the original units.

Order the four roots of one specified shared table as $w_1<\cdots<w_4$, and let $t_i$ be the sum of the other shared roots at the same free address. Put $W_i=w_i+t_i$. For $K\ge2$ the $t_i$ are iid atomless conditional on the $w_i$ and singleton roots. Define $A=\{\min(t_3,t_4)>\max(t_1,t_2)\}\subset B=\{t_4>\max(t_1,t_2)\}$, of respective probabilities $a_K=1/6,b_K=1/3$. At $K=1$ put $t_i=0$ and take both events to be certain.

Let $E_0,E_1$ require all four singleton roots to lie in $(w_2,w_3)$ or $(w_2,w_4)$ respectively. The densities of the corresponding pairs of uniform order statistics give

$$
 \Pr(E_0)=24\int_0^1\int_0^b a(1-b)(b^2-a^2)^4\,da\,db=1/55,\qquad
 \Pr(E_1)=24\int_0^1\int_0^b a(b-a)(b^2-a^2)^4\,da\,db=437/3465.
$$

For each free address collect the $K$ shared subcubes with all their entries as a tuple. Reveal the four tuples as an unordered set, also revealing the target and all other tables in the block. Permuting the addresses synchronously preserves both the tree event and the law. The indices defined by the distinguished root are known and the 24 assignments to addresses are uniform. Orient the two free bits so that the singleton biases favor 1.

* On $E_0\cap A$ accept all 24 assignments. The two largest sums exceed either remaining sum by at least $w_3-w_2$, more than each singleton bias. Opposite top addresses give two peaks and adjacent ones give one. The former occupy eight assignments.
* On $(E_1\cap B)\setminus(E_0\cap A)$, write $W_{(j)}$ in increasing order. Then $W_{(4)}-W_{(2)}\ge W_4-\max(W_1,W_2)\ge w_4-w_2$, more than either bias. Accept two assignments placing the largest and second largest at $00,11$ respectively. The gap stabilizes $00$ and the biases help $11$. Also accept four assignments placing the largest at $11$ and second largest at either neighbor. Here $11$ beats its neighbors and $00$ improves toward the runner-up. These give one peak.

In both cases the conditional probability of two peaks is $1/3$. A block is active upon tree success and acceptance. Thus its probability is $2^{-e}(3a_K/(4\cdot55)+437b_K/(4\cdot3465))=p$. Reveal the acceptance status and the inactive blocks and leftover tables in full, keeping the accepted permutation hidden in each active block. Denote all revealed information by $\mathcal F$. Active choices are conditionally independent because the blocks use disjoint table starts.

Fix active protected bits at their targets. Exterior comparisons cannot see the free pairs or the hidden tuples. The number $C$ of exterior solutions is measurable under $\mathcal F$ and positive by maximization with the active intervals fixed. Hence

$$
 H\sim\operatorname{Bin}(b,p),\quad J\mid\mathcal F\sim\operatorname{Bin}(H,1/3),\quad
 M_N=C2^J,\quad J\sim\operatorname{Bin}(b,p/3)
$$

where $H$ counts active blocks. The log bounds follow from conditional Jensen and total variance. Also $\mathbb E[\sqrt{M_N}\mid\mathcal F]=\rho^H\sqrt{\mathbb E[M_N\mid\mathcal F]}$. Using $\min(1,x)\le\sqrt x$ and Cauchy-Schwarz gives $O_N^2\le z^b$.

### Optimizing the conditional law

Let $\pi_h=\Pr(H=h)$, $c_{hj}=(4/3)^h2^{-j}$ and $X=\mathbb E[M_N\mid\mathcal F]/\mathbb E M_N$. For $x\ge0$ define

$$
 f_h(x)=\mathbb E_{J\sim\operatorname{Bin}(h,1/3)}\min(1,x/c_{hJ})
       =\mathbb E_{Z\sim\operatorname{Bin}(h,1/2)}\min(x,c_{hZ}).
$$

Divide the first mass at $j$ by $c_{hj}$ to obtain the second one. Now $O_N=\mathbb E f_H(X)$ and $\mathbb E X=1$. Concavity conditional on $H$ gives $O_N\le V$ where

$$
 V=\max_{\substack{x_h\ge0\\\sum_h\pi_h x_h=1}}\sum_h\pi_h f_h(x_h)
 =\min_{0\le t\le1}\left[t+\sum_h\pi_h\max_{x\in\{0,c_{h0},\ldots,c_{hh}\}}(f_h(x)-tx)\right].
$$

Indeed, allocate the unit budget in decreasing order of the segment slopes $\Pr(Z\le j)$ for segments ending at $c_{hj}$, paying $\pi_h$ times the segment length. All slope-one segments cost $(1-p/3)^b\le1$ in total. The total cost up to all final breakpoints is $\mathbb E(4/3)^H\ge1$. Interpolating on tied last slopes permits a positive allocation on every positive-mass index. Its last price attains the dual upper bound by maximizing each $f_h(x)-tx$. With arbitrary positive real $C=x_H(3/4)^H$ the optimum is attained in this abstract model. The next subsection proves a strict gap for actual NK counts. In particular one cannot simply set all $x_h=1$. At $b=2,p=1/2$ this gives $125/144$, while $(1,19/18,8/9)$ attains $7/8$ at price $1/2$.

Set $k=2^{-1/2},q=\sqrt2-1$, $Y\sim\operatorname{Bin}(h,q)$ and $B_h=\max_{0\le j\le h}\mathbb E k^{|Y-j|}$ over integers. Tilting the mass by $2^{J/2}$ gives $f_h(x)/\sqrt{x}=\rho^h\mathbb E k^{|Y-a|}$ for $a=\log_2((4/3)^h/x)$ and $x>0$. Between successive integers the expression is convex in $a$, and outside $[0,h]$ moving toward that interval increases it. Thus $V^2\le\mathbb E[\rho^{2H}B_H^2]$ by Cauchy-Schwarz.

For $h\le23$ use $B_h\le1$. Otherwise put $j=\lfloor(h+1)q\rfloor$ and $u=j/h$. This is a mode by binomial ratios. We have $0.389<u<0.433$ and $u(1-u)>0.237$. The mass at $j$ is largest over success parameters at $u$. Let $d_n=n!e^n/n^{n+1/2}$ for $n\ge1$. Expanding the logarithm,

$$
 0<\log(d_n/d_{n+1})=\sum_{r\ge1}\frac{(2n+1)^{-2r}}{2r+1}
 \le\frac1{12n(n+1)}.
$$

Thus $d_n$ decreases and $d_n\ge e^{11/12}>5/2$ by a positive Taylor sum through degree six. The modal mass is at most $d_h/(d_jd_{h-j}\sqrt{hu(1-u)})<2/(5\sqrt{0.237h})$. The geometric kernel sums to $3+2\sqrt2$, whose square is below 34. Hence $B_h^2<34\cdot4/(25\cdot0.237h)<24/(h+1)$ for $h\ge24$. Integrating $\mathbb E[\rho^{2H}t^H]=(1-p+p\rho^2t)^b$ on $[0,1]$ proves the remaining bound.

In particular $O_N=O(z^{b/2}/\sqrt{bp})$ when $bp\to\infty$. This sufficient condition for separation does not extend the fixed-$K$ local limit theorem to growing $K$.

### Why actual NK counts cannot attain the abstract optimum

Write $\mu=\mathbb E M_N$ and $m=2^{K+1}$. For every finite $N>K\ge1$,

$$
 \boxed{\displaystyle V-O_N\ \ge
 (1-1/\mu)\,3^{-b}\,2^{-N(m-2)}>0.}
$$

First, $\mu>1$. With probability $\binom{m}{2}^{-N}$ the two largest entries of each table are the all-zero and all-one addresses, in either order. Both constant words are then strict peaks since $K+1\ge2$, and every landscape has at least one peak almost surely. This gives the explicit substitute $1-1/\mu\ge 1/(1+{\binom{m}{2}}^N)$, where the power is on the binomial coefficient.

Choose an optimal dual price $t$. If $b\ge1$, the slope-one segments cost $(1-p/3)^b<1$. All smaller slopes have the form $\Pr(\operatorname{Bin}(h,1/2)\le j)$ with $j<h\le b$, at most $1-2^{-b}$. Thus the last filled slope gives $1-t\ge2^{-b}$. If $b=0$, choose $t=0$.

To lower-bound $\Pr(H=0,M_N=1)$, choose any global target word and order sites by their ordinary integer labels, also inside windows that cross the cyclic seam. In each table, on its full address cube, require improvement upon removal of the first disagreement with this target. The tree calculation above gives probability $2^{-(m-1)}$ per table. The earliest global disagreement can always be corrected by one strictly improving flip. The target itself is a peak, so these events for different target words are disjoint. Their union has probability $2^{-N(m-2)}$.

In each complete block require that one of its two singleton tables has a larger maximum than the distinguished shared table. Conditional on the target and the tree constraints, each table's sorted entries retain their original law. Thus the three maxima are iid and atomless. The new condition has probability $2/3$ per block and is independent between blocks. If a block passed the protected-site tree test, its protected target would have to agree with the actual peak. Its singleton and distinguished shared roots would then include the corresponding table maxima. The new condition rules out $E_1$ and hence $E_0$. It follows that $H=0$ on the joint event, of probability $(2/3)^b2^{-N(m-2)}$.

The pointwise dual slack $\max_{y\ge0}(f_H(y)-ty)+tX-f_H(X)$ is nonnegative and has expectation $V-O_N$. On the joint event $H=0$ and $X=1/\mu$ since $J=0$ and the exterior count is revealed. The slack equals $(1-t)(1-1/\mu)$. Multiplying the bounds proves the claim. No measurability of the joint event with respect to $\mathcal F$ is needed. The strict finite gap leaves asymptotic sharpness open.

## Scope and comparison

The arguments in Sections 1–4 use a fixed positive interaction range and an atomless table law. At $K=0$ there is almost surely only one peak. The local limit theorem and the two asymptotic equivalents require fixed $K$. The separate bound in Section 5 permits $K$ to grow and implies separation when $\lfloor N/(3K+2)\rfloor p\to\infty$. The [logarithmic transition preprint](https://doi.org/10.83249/14g9-5p56) gives a different, stronger asymptotic range. Ties and arbitrary interaction graphs are outside the present result. Tilting and local limits follow a standard strategy, see [Chaganty and Sethuraman](https://doi.org/10.1214/aop/1176989136) and [Chi](https://doi.org/10.1214/105051607000000023). The model-specific steps are the conditional insertion bound, the cyclic normalization for all lengths and the nonarithmetic support. The strict dual-slack argument was suggested during a separate OpenResearch review. We use independent within-table rankings to make the gap explicit. This AI-assisted proof does not assert bibliographic priority or formal verification.
