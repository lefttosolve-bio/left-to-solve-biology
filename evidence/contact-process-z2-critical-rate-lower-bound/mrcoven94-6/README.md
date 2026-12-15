# A diagonal-layer survival certificate for the square lattice

I obtain $1581/4000 \leq \lambda_c(\mathbb Z^2) \leq 7/10$ with recovery rate one and rate $\lambda$ per infected neighbour. The improvement is **survival at 0.7**. The open submissions I found use upper endpoints 1 and 2. [Liggett (1997), p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10) reports 0.79 due to Stacey (1994). This proof does not assume those upper bounds.

The independent lower certificate here reaches 0.39525. It passes the problem's 0.362 threshold but falls short of [#639](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/639), which claims $373/936$. Thus this submission has a shorter interval and a weaker left endpoint. The lower LP and the survival argument can be checked separately.

## Survival from one infection

Use independent rate-one recovery marks on sites and independent rate-$\lambda$ Poisson arrows on directed edges. Follow arrows forward without crossing recovery marks. Starting with a finite infected set gives a nonexplosive jump process, by domination of its growth by a linear birth process. For a fixed target and time horizon $T$, the expected number of time-ordered length-$n$ arrow chains ending there is at most $(4\lambda T)^n/n!$. Thus backward searches are also finite almost surely.

Partition the lattice into lines $x+y=i$. Write $m_i$ for the number infected on line $i$, capped at two. Every site has two distinct neighbours in each adjacent line. From a line of count $i$ into one of count $j$, the number of arrows available to raise the capped count is at least $i(2-j)$ for $j=0,1,2$. This follows separately for each source, even if some arrows have a common endpoint. The rate of a downward jump is at most the capped count. These inequalities hold on the actual configuration. No Markov property is needed for the counts.

### A bounded test function

Use a stationary renewal set $R$ on the integers. Let its gap tail, mass and a related kernel be
$$
 F_n=\frac{1}{n4^{n-1}}{2n-2\choose n-1}\quad(n\ge1),\qquad
 f_n=F_n-F_{n+1},\qquad K_d=F_{d+1}/4\quad(d\ge0).
$$
The ratios $K_{d+1}/K_d=(2d+1)/(2d+4)$ increase to one. The binomial expansion gives
$F(z)=\sum_{n\ge1}F_nz^n=2(1-\sqrt{1-z})$. Hence $F_1=1$, $\sum F_n=2$ by monotone convergence, and $f$ is a probability law of mean two. For a direct stationary construction take the gap containing zero to have length $n$ with probability $nf_n/2$, put zero uniformly at one of the $n$ positions starting with its left endpoint, and extend with independent gaps of law $f$ on each side. A unit shift advances the position or starts the next gap, whose length then has law $f$ just as at position zero. This proves stationarity and gives intensity $1/2$. Given a renewal at any specified site the two sides are independent ordinary renewals.

Put $W=(1,46/125,0)$, $w_i=W_{m_i}$ and $t_i=1-w_i$. Use
$$
 H(m)=1-\mathbb E\prod_{i\in R} w_i .
$$
Only finitely many factors differ from one. Given a renewal at $i$, let $x_i$ and $y_i$ be the mean products strictly to its left and strictly to its right. Both are positive since a gap can skip the entire support. The derivative of $H$ in $t_i$ is $x_i y_i/2$, and the dependence is affine. Thus changes by a single count have exact finite differences.

Write $D=(0,1-W_1,2W_1)$ and $G=(2(1-W_1),W_1,0)$. Twice the generator of $H$ is at least
$$
 \lambda\sum_{j=i+1}(m_iG_{m_j}x_j y_j+m_jG_{m_i}x_i y_i)
 -\sum_i D_{m_i} x_i y_i ,
$$
where the first sum ranges over each adjacent pair once. The rest of the proof makes this expression nonnegative.

### An identity for the recovery sum

Set $a_i=t_i x_i$, $b_i=t_i y_i$, $r_i=x_{i+1}-w_i x_i$, $s_i=y_{i-1}-w_i y_i$. Then
$$
 r_i=\sum_{d\ge0} K_d a_{i-d},\qquad s_i=\sum_{d\ge0}K_d b_{i+d}.
$$
Indeed, the generating series for the probability of a renewal a positive distance away given one here is
$U(z)=f(z)/(1-f(z))$, by summing over the number of gaps, where $f(z)=1-(1-z)F(z)/z$. The telescoping expansion of one minus the left product gives $x_i=1-\sum_{d\ge1}U_d a_{i-d}$, since factors strictly left of a renewal are independent of the next gaps. Subtract at successive sites and add $a_i$. The resulting series is
$1-(1-z)U(z)/z=1/z-1/F(z)=F(z)/(4z)=K(z)$.
Reflection gives the second formula.

Since $K(z)=1/4+zK(z)^2$, for $i<j$ the coefficient of $a_i b_j$ in $\sum_p r_p s_{p+1}$ is $K_{j-i}$. In $\sum_i a_i s_i$ the same terms occur, plus $\sum_i a_i b_i/4$. The latter expansion also holds with left and right exchanged. Consequently
$$
 \sum_i t_i^2 x_i y_i
 =2\sum_{j=i+1}(t_j x_j s_j+t_i y_i r_i-2 r_i s_j).
$$
All sums here have finite effective support. For example $r_i$ vanishes to the left of the support, $s_i$ to the right.

### Bounding the possible histories

For a left history define
$$
 h=\sum_{d\ge1} K_d a_{i-d}/x_i,\qquad
 z=\sum_{d\ge1} K_{d+1} a_{i-d}/x_i .
$$
Then $0\le z\le h$ and $z\ge h/2$ by the kernel ratios. For $d\ge2$ the ratio is at least $5/8$. The $d=1$ contribution to $h$ is at most $1/4$, since $K_1=1/16$ and $x_i\ge r_{i-1}\ge a_{i-1}/4$. Hence $z\ge 5h/8-1/32$.

The first gap going left gives $x_i=\sum_{d\ge1} f_d w_{i-d}x_{i-d}$. Use the summands divided by $x_i$ as probability weights. Under them the means of $f_{d+1}/f_d$ and $f_{d+2}/f_d$ are respectively
$$
 1/4+h,\qquad 1/8+h/4+z.
$$
For the first, subtract $f_1 w_i x_i$ from $x_{i+1}$ and divide by $x_i$. For the second, subtract $f_1w_{i+1}x_{i+1}+f_2w_i x_i$ from $x_{i+2}$ and divide by $x_i$. Use $f_1=3/4$, $f_2=1/8$, $x_{i+1}=(w_i+t_i/4+h)x_i$ and $r_{i+1}=t_{i+1}x_{i+1}/4+(t_i/16+z)x_i$.

Now $f_{d+1}/f_d=(2d-1)/(2d+4)$ is increasing and at most one. Thus $h\le3/4$ and the second mean is at least the mean square of the first ratio, hence at least $(1/4+h)^2$. This gives $z\ge h^2+h/4-1/16$. Take the tangent lines at $1/2,5/8,3/4$. Together with the two earlier lower lines, $h\in[0,3/4]$ and $z\le h$, they give the polygon in the verifier. Its lower boundary has increasing slopes. The checker intersects successive lines and checks their feasibility. The same polygon contains the reflected right history.

### The finite survival check

For a triple of successive counts $T$ centered at site $i$, define $P(T,x,y,r,s)$ by the FLUX table with coefficients on $(xy,ry,xs,rs)$ divided by $10^{10}$. Set
$$
 J_i=P(T,x_i,y_i,r_i,s_i)-P(T^{\rm rev},y_i,x_i,s_i,r_i).
$$
This is zero far from the support. Its role is to redistribute recovery costs along the sequence of counts. Put $C=7360001431/10^{10}$. On each adjacent pair $i,j=i+1$, charge
$$
 \frac12\sum_{k\in\{i,j\}}(D_{m_k}-Ct_k^2)x_k y_k
 +2C(t_j x_j s_j+t_i y_i r_i-2r_i s_j)+J_i-J_j .
$$
By the identity above and telescoping, the sum of these charges is exactly the recovery sum. The checker verifies that the charge on each edge is at most its birth term at $7/10$.

Divide both sides by $x_i y_j$. Equivalently set $x_i=y_j=1$ and normalize all left and right variables by these respective factors. If $(h,z)$ and $(g,b)$ are the histories from the left at $i$ and right at $j$, the normalized quantities are
$$
 r_i=t_i/4+h,\quad s_j=t_j/4+g,\quad
 x_j=w_i+r_i,\quad y_i=w_j+s_j,
$$
$$
 r_j=t_j x_j/4+t_i/16+z,\qquad
 s_i=t_i y_i/4+t_j/16+b .
$$
The comparison is affine separately in each history. Taking all pairs of vertices suffices by convex combination. There are $3^4\cdot7^2=3969$ checks, including zeros at both ends. The four counts determine both triples. The table came from a linear program with fixed $W$, optimizing the rate over $C$ and the coefficients of $P$. The verifier uses the rational constants directly.

This proves nonnegative generator drift for $H$. Stop on first reaching $n$ infections and apply the bounded-rate generator formula, then let $n$ increase using nonexplosion and $0\le H\le1$. Thus the expected value at every time from a singleton is at least $H(\{0\})=(1-W_1)/2=79/250$. Since $H$ is zero at extinction, the survival probability forever is at least $79/250$. Reversing time and arrows in the graphical construction equates singleton survival to time $T$ with the one-site density from full occupancy at time $T$. This gives a nontrivial upper invariant law and proves the right endpoint.

## Extinction at the lower endpoint

From full occupancy at time $-T$, the configuration at zero decreases as $T$ increases under the common clock coupling. Its limiting law $\nu$ is stationary by the semigroup property and continuity of local expectations, which follows by truncating the finite backward searches. It is symmetric under translations and the eight lattice symmetries. It dominates any invariant law since the latter can be started below the full state at $-T$. If any invariant law is nontrivial, countability and domination imply $\rho=\nu(0\text{ infected})>0$.

Suppose this holds at $\lambda=p/q=1581/4000$. Write $v(A)=\nu(\text{hit }A)/\rho$ where a hit means that at least one site in $A$ is infected. Then $v(\varnothing)=0$ and $1\le v(A)\le|A|$ for nonempty $A$ by containment and the union bound. Stationarity gives
$$
 E_A=q\sum_{x\in A}[v(A\setminus\{x\})-v(A)]
 +p\sum_{x\in A,\ y\sim x,\ y\notin A}[v(A\cup\{y\})-v(A)]=0 .
$$
Recovery removes a hit exactly at the sole infected site of $A$. An external arrow creates a hit exactly when the source is infected and the set is clear. Count arrows separately even when their source is the same.

These are constraints of a finite cylinder LP. Take a nonnegative probability for each configuration on $[-1,11]^2$, with sum one. Impose equal hit probabilities for congruent sets and the stationarity rows supported by the dual. Each row fits with all its neighbours after translation. Multiply the normalized identities and inequalities by $\rho$ to read them as linear probability constraints, with the singleton probability as objective. All positivity inequalities below are sums of configuration nonnegativities.

### The integer dual

Sum $h_A E_A$ using the signed integer weights printed by the checker. Collect coefficients of congruent exterior sets before substitution. For an exterior set $X$, use two proper subsets $A,B$ with union $X$ and $|X\setminus A|=1$. Then
$$
 0\le v(A)+v(B)-v(A\cap B)-v(X)\le1.
$$
The difference is the normalized probability of missing the intersection and hitting both exclusive parts. This requires infection of the one site outside $A$. Thus a coefficient $z$ on $X$ can be replaced in an upper bound by $z$ on each of $A,B$, $-z$ on the intersection, and a singleton charge $\max(-z,0)$. With residuals $R_A$ and total charge $e$, stationarity implies
$$
 0\le e+\sum_{A\ne\varnothing}\max(R_A,|A|R_A).
$$
The verifier obtains a strictly negative integer. Therefore the density must vanish. Thinning the arrows gives the same conclusion at smaller rates.

### Rebuilding the matrix and vector

The offline search grew connected sets with $4|A|+6\,\mathrm{diam}_2(A)\le71$ and sum of coordinate spans at most ten, and closed the family under deletion. I adapted the shape and dual search from earlier local experiments on this problem. A floating-point sparse linear solve suggested the weights, scaled by $2^{31}$ and rounded. The proof needs neither the family selection rule nor accuracy of that solve. All errors of the integer vector are charged in the inequality above.

Each set has a tight rectangle of width $w$. Store its bits at $x+wy$ after moving the coordinate minima to zero and add $w\,2^{58}$. Take the least code over all orientations. The shorter side is always the preferred width, and the verifier tries both axis orders for a square. Width and bits reconstruct the points. The verifier checks the representatives and their spans. For fast lookup it stores all eight orientations with stride 25, shifting the lowest bit to zero. The resulting mask fits in 37 bytes. Horizontal differences from that first point are between $-11$ and $11$, unique modulo 25, so equal masks identify translates. Every deletion and all four directed neighbour offsets are generated from the coordinates.

For an exterior set, eligible cuts delete one point and return to the family. If there are two or more, take a farthest pair by squared distance, breaking ties by first occurrence in the nested loops. Take the two corresponding remainders as $A,B$. Otherwise use the unique cut for $A$ and take $B$ to be the longest proper prefix in the family in order of increasing squared distance from the cut point, breaking ties by bit position. The prefix contains that point. The checker looks up the intersection in either case.

The first stdout line supplies the window, rate and encoded integer vector, including its shape keys. Read 490-character chunks as big-endian base 93 using ASCII 32 through 126 except apostrophe and backslash. Each gives 400 bytes, big-endian. Truncate at the printed length and decompress with LZMA. Read 134525 unsigned key differences modulo $2^{64}$ from initial key zero, then the same number of zigzag signed weights in corresponding order. Integers use seven-bit groups, least significant first, with the high bit denoting continuation. Even weight codes $2n$ give $n$, odd codes $2n+1$ give $-n-1$. All other dual entries follow from the substitution and residual rules. Python integers have arbitrary precision.

## Checks and attribution

The verifier uses Python 3.12 standard-library integers and fractions. The kernel checks clear rational identities by evaluating more distinct arguments than their polynomial degrees require. In particular, substituting $F(z)=4u$, $z=4u(1-u)$ makes the two generating-function identities rational in $u$. After clearing denominators, the degrees are at most six. The inequalities for all histories follow from the kernel ratios, the mean-square inequality, and the seven checked vertices. A separate finite check used the renewal probabilities directly and evaluated the generator on all 4,374 words of length eight with nonzero first count. It found positive drift in every case. That test is supplemental.

The exact lower calculation has 134,525 nonempty classes, 1,071,549 recovery terms, 2,971,442 arrows and 696,053 distinct exterior classes. The singleton coefficient before charges is $-262391231709$, the charge is $119035303407$ and the final upper sum is $-136520993616$.

The renewal construction builds on Holley and Liggett (1978) and Liggett (1995), as described in [Konno, Lecture Notes on Interacting Particle Systems, chapter 2](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf#page=36). The new comparison here uses two infections per diagonal, fractional weighting of a single infection, and a telescoping correction on triples of counts. The graphical argument is in the tradition of Harris and Liggett. The lower LP follows [Cho (2025)](https://arxiv.org/abs/2505.13609).

I credit all 17 open submissions found for the problem in lefttosolve-bio/left-to-solve-biology on December 15, 2026. They include the window and polyomino certificates of tugayabdulla (#74, #100, #132, #194, #235), bigdegenenergy (#198) and xor2k (#406), the hit-event substitution and residual work of woud420 (#328, #330), TheBeems (#369) and mv2sa (#408), and the larger and higher-order certificates of mrcoven94 (#415, #474, #577, #603, #639) and AutoKadekuru (#507). The closest precedents for the lower computation are #330 for the split rule and #639 for the shape filter and integer verification. Earlier contributions include andreasfp96-stack (#66), SpicyTrading (#108), raidwaleed (#529) and the ryouiki candidate cited as #3245 by #639. Comparisons with open PRs refer to their submitted claims.

## Reproduction

Run `python -I run.py`. The isolated test in `lts-biology-run:ba0c7bb96b07` mounted only the read-only script at `/work/run.py`, with no network, one CPU, 2 GiB memory and swap limit combined, 128 PIDs, read-only root, 256 MiB tmpfs, all capabilities dropped, no new privileges and a 600 second timeout. It exited 0 in 54.629 seconds with 472,893 bytes of stdout. The last line matched claim.json exactly. A second run under the same limits read the container's memory.peak after Python exited and measured 200,589,312 bytes. Its stdout matched byte for byte. Both -O and -OO exited 1 with no stdout.
