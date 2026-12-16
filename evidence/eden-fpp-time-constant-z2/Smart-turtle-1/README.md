# Compensating positive drift terms in exponential first-passage percolation

For rate-one exponential edge weights on the square lattice I obtain
$$
 \mu\ \ge\ \frac{4882812500000000000}{12202954806162389513}-10^{-100}
 \ >\ 0.4001336215335502 .
$$
This improves the proposed lower endpoint 0.4001336209 in [#1077](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1077). The improvement is small. The main point is a way to use the dependence of consecutive messages to reduce the positive drift allowance from about $7.46\cdot10^{-30}$ per contact to less than $10^{-344}$. The upper endpoint is carried over from #1077. Other submissions including #1014 give better upper estimates.

Run python -I run.py. The code uses only the standard library, with integers for all contact calculations and rational arithmetic for the final bounds. The last line is the enclosure of the [axial time constant](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2).

## Ingredients and notation

I use the [proof by lettuceclashroyale-dev in #1077](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/33326418d2639e85c310d99fa5c38b6763781fe1/evidence/eden-fpp-time-constant-z2/lettuceclashroyale-dev-2/README.md), specifically Sections 1–4 through the contact reduction, the shared-edge moment inequality in Section 5, and the moving-window upper bound. The arrays, local matrix evaluation, cone tests and upper window code are adapted from [that submission](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/33326418d2639e85c310d99fa5c38b6763781fe1/evidence/eden-fpp-time-constant-z2/lettuceclashroyale-dev-2/run.py). Earlier contributions include #735, #709, #945 and [Anton Standrik's moment argument](https://github.com/astandrik/left-to-solve-biology/tree/a4a1e3d3669e5acc01351f36dc88705c0393cfa4/evidence/eden-fpp-time-constant-z2/astandrik-12). The changes here are the tests in routing and certificate, the compensation proof below and the passage to the lattice by expanding exit segments.

Here is the precise interface to those results.

* In a rectangle with W rows, occupy all columns through zero. After every arrival also occupy all sites at least two columns behind each row leader. This can only accelerate ordinary growth. The state of a row i is its leader height $h_i$ and the flag for a hole one position behind it. Stop at the first arrival in column L. There are at most WL changes.
* A nonempty list of rows produces a message $G_1\cdots G_w e$ in order from nearest to farthest. Here $e=(1,0)$ is the blank at every level, $G_i=K_iP$, and P is the two-channel convolution of radius nine. A message other than the blank is a probability mixture of atoms with threshold x and sign $\alpha=\pm1$. An atom has scalar part $1_{t\ge x}$ and auxiliary part $\alpha 1_{t=x}$. Its mixture's threshold mass at x is the scalar jump there. Write $M(x)$ for this mass, with zero finite masses for a blank. For a nonempty list the cone inequalities ensure nonnegative atom weights, half the jump plus or minus half the auxiliary value. At levels above $h_i+5$, $G_i$ copies the scalar convolution with zero auxiliary component. Below $h_i-3$ it vanishes.
* The potential F of #1077 is the inner product of $Pe$ with the difference between the threshold-zero scalar step and the message. It starts at most $B-4$ for $B\ge20+\sqrt{W\sigma^2}$, and ends at least $L-4$. For the flat initial condition the threshold starts below 7. Each additional row increases its expected squared excess above 15 by at most the scalar variance $\sigma^2$, since the high tail is a centered convolution with equally weighted signs. At the stop one can remove end rows down to the highest row by the attachment inequalities, leaving threshold at least $L-3$. The auxiliary correction to the mean threshold has magnitude at most one.
* The sum of adjacent contact terms C and two exposed ends is $4(\mathcal L F-v)$, with $v=\sum k\,\mathrm{SHIFT}_{k-1}/D$ and $D=10^{22}$. This uses the skew cancellation and telescoping cut identity of Section 3 of #1077. A contact depends bilinearly on the messages from outside the two rows, with the two row operators included in the contact evaluation. Thus its expansion uses the **product** of the two exterior atom distributions. This is linear algebra and requires no stochastic independence of rows. The estimates below apply to every deterministic row configuration.

## Local checks

Write $\epsilon=10^{-29}$ and $R=40$. Denote the two exterior thresholds by x,y relative to the higher of the two leaders. Order the rows lower first, breaking equal-height ties arbitrarily. All inequalities hold for either sign on each atom.

1. Both exposed terms are nonpositive. Every positive entry of C is at most $\epsilon$ and occurs at $(24,15)$, also allowing $(15,24)$ for a tie.
2. The entry at $(24,14)$ is at most $-124R\epsilon$, with the same reversal convention.
3. At leader difference at least 8, all entries with $2\le x\le16$ and $y\le16$ are at most $-3R\epsilon$. The blank on the higher side is included in this test.

The code checks all 3,758,016 contact entries in units of $D^{-6}$, including both tags, with 456 positive entries. I use the support reduction of Section 4 of #1077. Above a gap of 27 the lower face's nonvertical terms are below the support of the convolved higher message. Only arrivals at absolute levels from -17 through 0 can contribute to the lower face, with the same differences as at gap 27. The higher face reads the lower message only where the row operator copies the scalar. With the gap capped, all exterior reads lie between -57 and 32. Threshold -58 represents the blank or any smaller threshold on these reads, and 33 represents larger thresholds. The extra inequalities concern only the explicitly covered ranges or this same blank tail.

For an atom at zero let $w_\alpha(u)$ be the scalar jump of its convolution at u. These nonnegative jumps sum to one and vanish outside $[-9,9]$. The code checks
$$
 w_\alpha(u)\le124w_\alpha(u-1)\quad(-8\le u\le9),\qquad
 w_\alpha(0)\ge1/3,\qquad w_\alpha(-9)=w_\alpha(9)=p_9.
$$
Here $p_9=\mathrm{SCALAR}[9]/D>0$.

## Compensation over a finite range

Fix a positive orientation. Call the two rows $i,r_0$, with $h_i\le h_{r_0}=0$ after translation. Read the list in this direction, reversing it if necessary. The outer message before i has mass A at 24. The rows after $r_0$ are $r_1,r_2,\ldots$. Write $M_j$ for the mass function of the message starting at $r_j$ and continuing outward. After the list ends the message is blank. The positive contribution in this orientation is at most $\epsilon A M_1(15)$. A tie may have two orientations, with distinct positive entries.

Put $T_j=15+9(j-1)$. Examine up to R rows, stopping at the first missing row or the first row with $h_{r_j}\ge T_j-7$. On every row before that stop, $T_j-2\ge h_{r_j}+6$. Thus the two jumps at $T_j$ and $T_j-1$ both come entirely from the scalar convolution. For all input atoms except those at threshold $T_j+9$, the first jump is at most 124 times the second. Indeed the only potentially nonzero shifts for the first are -8 through 9 after excluding -9, and the code checks every ratio. A blank input gives zero jumps. Therefore
$$
 M_j(T_j)\le124 M_j(T_j-1)+p_9 M_{j+1}(T_{j+1}),\qquad
 M_j(T_j-1)\ge p_9 M_{j+1}(T_{j+1}-1).
$$
In particular each term $p_9^{j-1}M_j(T_j-1)$ is bounded by $M_1(14)$. We pay for **all R uses** of that mass with test 2. No disjointness of these histories is assumed. Unrolling leaves zero if the list ended, at most $\epsilon A p_9^R$ if all R rows passed the low test, or the following amount at a first high row k:
$$
 \epsilon A p_9^{k-1} M_k(T_k).
$$

Suppose this amount is positive. Write $h=h_{r_k}$. Then $T_k-7\le h\le T_k+3$ by the support below the leader. The exterior message beyond $r_k$ has mass Z at thresholds at most $h+16$, counting the blank as $Z=1$. We have $M_k(T_k)\le Z$. Indeed the row block reads convolved levels only through $h+5$, and the direct cutoff for these two levels reads through $T_k\le h+7$. No threshold above $h+16$ contributes and each individual output has mass at most one.

Use the contact between $r_{k-1}$ and $r_k$. The height gap is at least 8 for $k=1$ and at least 10 otherwise. Its exterior message on the lower side is obtained from the original left exterior by applying first the operator at i and then those at $r_0,\ldots,r_{k-2}$, the latter list empty for $k=1$. Starting from threshold 24, keep it at 24 in the first operation with mass at least $1/3$. Advance by nine at each of the next $k-1$ operations with mass $p_9$ per step. All these output jumps are in the copied scalar region. In particular at $r_j$ for $j\ge1$ the output level is $24+9(j+1)$ while $h_{r_j}\le T_j-8$. The estimates are uniform in the signs, so they can be multiplied successively. The final threshold is $T_k+9$, between 6 and 16 above h.

Consequently test 3 supplies negative magnitude at least $3R\epsilon (A p_9^{k-1}/3) Z$ at this contact. Allocate only $1/R$ of its available magnitude to this request. A contact used this way has a unique orientation towards the higher leader. For each $k=1,\ldots,R$ it has at most one requesting pair, located exactly k edges earlier in that orientation. Thus all allocations fit. Test 2 and test 3 use disjoint entries because the former has a threshold 24. These comparisons use only actual exterior messages and hold simultaneously on each fixed list.

Adding over the list, each contact leaves at most $\eta=2\epsilon p_9^R$ from the two possible orientations. Hence
$$
 \mathcal L F\le r:=v+(W+1)\eta/4.
$$
The slightly larger count $W+1$ also covers the ends. Summing expected increments over the bounded number of jumps shows that the mean stopping time is at least $(L-B)/r$.

## Passing from finite fronts to the lattice with twelve choices per step

We use the finite-front estimate and the shared-edge exponential-moment inequality of [#1077](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1077). The change here is to record a boundary interval and expand that entire interval for the next step. There is no need to record the exact vertex where the last step ended or to assume a distribution for that vertex.

Fix an integer $L\ge2$. Write
$$
 W=3L+1,\qquad r=v+(W+1)\eta/4,\qquad B\ge20+\sqrt{W\sigma^2}.
$$
A mark $S$ is a closed horizontal or vertical lattice segment of span at most $L$ (at most $L+1$ vertices), possibly a singleton. Write $a_i,b_i$ for its coordinate minima and maxima. Use the lattice rectangle
$$
 D(S)=[a_1-L,b_1+L]\times[a_2-L,b_2+L].
$$
Its sides have span at most $3L$. On each side list the sites in increasing order of the varying coordinate and split the list into successive groups of at most $L+1$ sites, using full groups except possibly the last. This gives at most three segments per side. Fix a priority on the four sides to resolve corner hits. Keep the side as part of the label, even if a segment is a single point.

### Uniform estimate for a segment transition

For any fixed child segment $S'$ on a specified side of $D(S)$ let $Y(S,S')$ be the minimum cost of a path in the induced lattice graph on $D(S)$ from **any** site of $S$ to **any** site of $S'$. Then
$$
 \mathbb E Y(S,S')\ge (L-B)/r.
$$
To see this, rotate or reflect coordinates so that the specified side is the forward face. Translate the greatest forward coordinate of $S$ to zero. The target face is now in column $L$, all possible starting sites are in columns at most zero, and the transverse interval has at most $W$ rows. Pad that interval to exactly $W$ consecutive rows, extending the graph if necessary with independent exponential edges. The longitudinal interval is $[-L-a,L]$ for some $0\le a\le L$.

Start the faster process with all sites through column zero occupied and stop at the first arrival anywhere in column $L$. Ordinary growth starting from all of $S$ inside the original rectangle has hitting time of $S'$ distributed as $Y(S,S')$. In the common Poisson-arrow coupling it is contained in the faster growth up to that stop. Padding rows, starting with a larger occupied set, adding the extra fillings and allowing the whole target face can only speed up the stop. The extra columns to the left of zero are already full and have no effect on the row-state calculation. In particular the initial flat profile, the pre-stop move rates, the bound of $WL$ jumps, the terminal potential bound and the drift bound with exactly $W$ rows all apply unchanged. The mean time of this faster stop is at least $(L-B)/r$, as required. This comparison concerns one deterministic transition at a time. No common coupling between transitions is needed.

### Fixed lists and overlapping rectangles

For a simple path from $0$ to $(mL,0)$ start with $S_0=\{0\}$. From the current path vertex in $S_i$, follow the path to its first hit of the boundary of $D(S_i)$, and use the hit's segment as $S_{i+1}$. There are at least $m$ hits. Indeed $\max_{x\in S_i} x_1\le iL$ by induction. For every $i<m$, the destination is on or beyond the right face of $D(S_i)$, while the current vertex is strictly inside. The next hit therefore exists, even when the destination is itself on the boundary.

Keep only the first $m$ hits. There are at most $12^m$ possible label lists since the preceding labels determine the current rectangle. For a fixed list let $X$ be the minimum cost over all simple prefixes from the origin ending at their $m$th hit and realizing these labels with the stated first-hit rule. Skip lists with no such prefix. The family is deterministic and finite, since the union of the finitely many specified rectangles is finite and vertices cannot repeat. Every candidate prefix has cost at least
$$
 \sum_{i=0}^{m-1} Y(S_i,S_{i+1}).
$$
The right side depends on the list and the edge weights, but not on which individual hit vertices were used. Taking the minimum and then expectations gives $\mathbb E X\ge m(L-B)/r$. This is an unconditional comparison. Conditioning on a particular path or on which list minimizes the cost would not justify applying the transition estimate.

For completeness, the shared-edge inequality applies to the entire prefix cost because an undirected edge occurs at most once in **each** simple prefix. Different candidate prefixes may share edges, and different rectangles may overlap or even coincide. We never multiply moment bounds for their individual passage times. With $s>0$ the inequality gives
$$
 \mathbb E e^{-sX}\le(1+s)^{-\mathbb E X}
 \le(1+s)^{-m(L-B)/r}.
$$
All full paths can be loop-erased without increasing cost. Thus $T(0,(mL,0))$ dominates the minimum of $X$ over the nonempty lists. Jensen's inequality followed by a sum over lists yields
$$
 \exp\{-s\mathbb E T(0,(mL,0))\}
 \le 12^m(1+s)^{-m(L-B)/r}.
$$
Pass to the limit in expected times using subadditivity and integrability along the axis. This proves
$$
 \mu\ge\frac{\log(1+s)}s\frac{1-B/L}{r}-\frac{\log 12}{sL}.
$$
Use $L=10^{220}$, $B=10^{111}$ and $s=10^{-110}$. The program checks the initial condition, $\eta<10^{-344}$ and the strict final comparison using $\log(1+s)/s\ge1-s/2$ and $\log 12<3$. The long rational endpoint is deliberate. The residual is retained throughout the argument.

## Upper endpoint

The unchanged band computation from #1077 checks the integer drift inequality on all 1,393,935 reachable states modulo reflection. It uses radii 4,4,3 in the last three columns. The coefficient per advance is 466107277551 at scale $10^{12}$. Suppression and discarding sites only slow the growth. Concatenating independent blocks and returning to the axis costs a sublinear expected correction by vertical symmetry, as proved there. This yields the other endpoint $0.466107277551$.
