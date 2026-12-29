# A four-mark lower bound for exponential first-passage percolation on the square lattice

For independent rate-one exponential passage times on the undirected nearest-neighbor bonds of $\mathbb Z^2$, write $T_n=T(0,(n,0))$. We prove

$$
\mu(e_1)=\lim_{n\to\infty} T_n/n \ \ge\ 401430268786/10^{12}.
$$

Only the **lower** endpoint is an improvement claimed here. The upper endpoint $503/1000$ is the [problem's supplied upper bound](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/40df138ebc9826807c54e5fa3d291dab0bddc7f5/problems/eden-fpp-time-constant-z2.json). For a separate stronger upper bound see [version 6, Theorem 1](https://www.alphaxiv.org/abs/2612.eden-fpp-leanv6). No upper witness enters the lower calculation.

## Reproduction and what is being tested

Run `python3.12 -I run.py` with assertions enabled and NumPy 2.2.6. The program reads no other files. Progress goes to standard error. The last output line contains the exact interval as rational strings. The code recovers every contact from the row laws, checks a finite system of upper bounds for the drift of a potential, then uses rational inequalities to price two rectangle crossings and a bound on $\mu$. The reserve in that drift matters because it is charged over more than 31 billion neighboring pairs.

The input consists of two base64-encoded LZMA streams at the end of the file. The first is JSON containing positive-mass rows, the join, a current, coefficient arrays and one-step gains. The second is an array of grouping hints, one unsigned byte for each of $147\cdot108\cdot312$ slots. No stored answers to dot products, signs or crossing bounds are used. The algorithm recomputes even the vectors associated to the grouping hints. Changing the labels cannot make an invalid inequality valid.

This is an autonomous implementation of the lower calculation in [the preprint](https://www.alphaxiv.org/abs/2612.eden-fpp-leanv6.pdf), Sections 3 and 5–8. Its numerical steps are described below. A [separate Lean 4.33.1 development](https://github.com/astandrik/eden-fpp-lean/releases/tag/eden-kernel-v6) gives another way to check the mathematics. Neither its proof logs nor the large derived tables are needed here.

## 1. From a wall to the infinite lattice

Let $D(T,l)$ denote the **mean** minimum cost in the induced rectangle $[-T,3T]\times[-T,T]$ from any site of first coordinate at most 0 to any site of first coordinate at least $l$. We use integers

$$
R=3149658153,\quad a=1179755,\quad T=5R,\quad p=R+a,\quad
X=T-p,\quad Y=T-R,\quad N=2T,\quad W=N+1.
$$

Sections 2–7 give $D(T,l)\ge(l-B_0)/r$ for $l=X,Y$. Here $B_0=187887$ and $r$ is computed below. The reduction to $\mu$ uses the following moment fact, proved in the appendix.

For a nonempty deterministic countable family of finite bond sets let $F$ be the infimum of their costs. For $s>0$,

$$
\mathbb E e^{-sF}\le e^{-\ell\mathbb E F},\qquad \ell=\log(1+s).
$$

**Marking a walk.** Consider a simple walk from 0 to $(kX,0)$ with $k\ge1$. Loop erasure permits this restriction. Initially the center is $z=(-p,0)$. At the start of each stage the walk is in $z+[-p,p]\times[-R,R]$. Stop if the target has first coordinate at most $z_1+T$, or after $2k$ exits. Otherwise take the walk up to its first hit of the boundary of the square of radius $T$ about $z$. Record the side and a tangential coordinate $b\in\{-4R,-2R,0,2R,4R\}$ within $R$ of the exit's tangential coordinate relative to $z$. Break ties deterministically. The center moves by $(\pm X,b)$ for an east or west exit and by $(\max(-X,\min(X,b)),\pm Y)$ for a north or south exit. This preserves the starting condition since clipping moves $b$ by at most $a$.

Rotate or reflect the selected side to the east and send the old center to $(-p,0)$ for a horizontal exit and $(-R,0)$ otherwise. The start is then at first coordinate at most zero. The suffix from its last visit to column zero stays inside the wall rectangle and reaches $X$ or $Y$. For each fixed list of marks the corresponding lattice isometries are deterministic. The walk's cost dominates the sum of the resulting crossing costs **on the same field**, since its stages use disjoint segments of the walk. Hence the infimum over all walks with that list has mean at least the sum of the corresponding $D(T,l)$, even if the rectangles overlap.

**Summing lists.** For each of the 20 marks $j$ let $d_j$ be the horizontal displacement of the center and $D_j$ its crossing mean. Put $A(t)=\sum_j e^{t d_j-\ell D_j}$. On stopping before $2k$ marks the total displacement $d$ satisfies $d\ge kX+p-T=(k-1)X$. For such a list multiply its negative exponential by the factor $e^{\theta(d-(k-1)X)}\ge1$. For lists of length $2k$ use factor one. Apply the moment fact to each nonempty family of simple walks with the given list. Jensen's inequality and summation over the lists give

$$
e^{-s\mathbb E T_{kX}}\le
e^{-\theta(k-1)X}\sum_{i=0}^{2k-1} A(\theta)^i + A(0)^{2k}.
$$

Let $c=1.609457914$, $b_0=11.95$, $s=1/39632$, $\theta=s\,401430268786/10^{12}$. It is enough to check

$$
\theta X\ge40,\quad \ell D(T,X)\ge\theta X+c,\quad
\ell D(T,Y)\ge\theta X+c+b_0. \tag{1}
$$

Indeed $2\theta X\ge b_0$. The five east marks cost at most $e^{-c}$ each, the five west and ten transverse marks at most $e^{-c-b_0}$ each. We check $c\ge\log5+1/50000$ and $e^{b_0}\ge150000$, giving $A(\theta)\le1$ by $1+x\le e^x$. Also $A(0)\le20e^{-\theta X-c}\le e^{-\theta X/2}$. The display is thus bounded above by $(2k+1)e^{-\theta(k-1)X}$. Taking logarithms and the limit of the means gives $\mu\ge\theta/s$. The almost sure and $L^1$ limits agree by the subadditive ergodic theorem, using translation ergodicity and the integrable straight path.

## 2. A finite comparison and its arrows

Represent each of the $W$ rows by a leader and a mask $i=(h_i,m_i)$ with $m_i=0,1,2$ stored gaps. The row **owns** $x$ if $x=h_i$ or $x<h_i-m_i$. It reaches $x$ if

$$
x\le h_i \quad\text{and}\quad
(i\text{ owns }x \ \text{or every existing adjacent row has leader at least }x).
$$

Automatic filling can leave a stored gap inactive. Start all rows at $(0,0)$. An arrival at $x>h_i$ replaces $i$ by $(x,\min(2,x-h_i-1))$. An arrival at an active front gap $h_i-1$ clears the mask, and an arrival at an active rear gap $h_i-2$ leaves mask 1. Each update preserves every owned site, never lowers a leader and reaches at least the previous set plus the arrival site. Leaders are nonnegative. A newly stored gap lies strictly to the right of the old leader.

Every nonempty set of marked rows (positive masks) at a common leader height has an adjacent row outside the set owning that height. Initially there are no marked rows. A newly marked leader required a vertical arrival from an owner. Indeed the old lower leader precluded mere automatic filling in that donor. This proves the singleton case. For a larger set containing the new leader use the old invariant on the others, since the old row could not own the new height. Repairs create no new marked rows.

Stop at a first leader at least $l$. This first arrival has mask 0 since a vertical jump there would need a previous leader already at least $l$. Before stopping, every boundary bond is counted once by its missing site and donor direction. Each row has one horizontal advance to $i^+=(h_i+1,0)$. For an ordered adjacent pair $i,j$, let $V_{ij}$ be the following multiset of other replacements of $i$.

* For every $h_i<x\le h_j$ owned by $j$, include the jump to $x$ with its stated mask. The low leader prevents automatic filling at $x$ in the donor.
* If $m_i>0$ and $h_i-h_j\ge2$, include three front repairs, except that for $m_i=2$ and $h_i-h_j\ge3$ include two front and two rear repairs instead.

For the second rule an active gap has a neighbor below its column. Support at the marked leader forces an owner on the opposite side. Assign the repair to the unique low side. The opposite donor reaches the gap column. If it owns the leader by extending strictly past it, it owns the lower gap too. If the donor is at the same height and marked, apply support to the pair at that height. Its other neighbor must be high enough to fill the donor's gaps. A single active gap has two horizontal arrivals and one vertical arrival. With two active gaps, each has one horizontal and one vertical arrival. At height difference two the stored rear gap is already filled. These arguments apply with the row adjacency of a finite path, including both ends.

Let $H(A)$ be the mean static distance to the target set from the currently reached set $A$. For $d$ boundary bonds and $A_e$ obtained by adjoining the site of bond $e$, the exponential clocks give

$$
d H(A)=1+\sum_e H(A_e)\ \ge\ 1+\sum_e H(A(f^e)).
$$

Here $f^e$ denotes the updated word of rows. For the identity, subtract the minimum of the boundary weights from every boundary weight. The minimum has mean $1/d$ and a uniform winning bond. The suffix after the last departure from $A$ gives a lower bound of this minimum plus the residual distance from the enlarged set. Conversely, start a residual walk at its last visit to $A$ if it has one. Otherwise prepend the winning edge. This adds at most the minimum. By memorylessness the losing residuals have fresh laws. The winning edge joins two sources and can have its weight independently restored.

Define $\mathcal L F(f)=\sum_e(F(f^e)-F(f))$. If $\mathcal L F\le r$ before stopping and $F\ge l$ at a stop, backward induction on the number of missing sites gives $l-F(f)\le r H(A(f))$. Indeed the sum of the successor deficits is $d(l-F(f))-\mathcal L F(f)$. Thus $F(\text{start})\le B_0$ implies the crossing estimate used in (1).

## 3. A potential on words of rows

**Messages.** An atom is blank $\bot$ or $(x,s)$ with $x\in\mathbb Z$ and $s\in\{0,1,2,3\}$. A row $i$ sends the input $a$ to a finite probability law $G_i a$ on nonblank atoms. All operations on laws use linear extension, bilinear for two laws. Compositions act right to left. No independence of physical passage times is implied.

Put $D=10^{26}$ and $M=2D^2$. The field G of the JSON contains 295 lists of triples (mass in units of $1/M$, height, mark). At leader zero there are three blank laws, then $3\cdot24\cdot4$ central laws ordered by mask, height $-11,\ldots,12$ and mark, then four free laws of displacements. Heights $\le-12$ use the blank law. At $x\ge13$ shift the free law for mark $s$ by $x$. For other leaders work in relative coordinates, translate outputs back, and keep the blank fixed. Every output has height at least $h_i-2$ and at most $\max(h_i,x)+9$ for a nonblank input. The blank output range is $[h_i-2,h_i+4]$. A nonblank input never loses mean height. Free displacements have mean zero and lie in $[-9,9]$. These are integer checks in the program.

Use a symmetric join $I$ which returns zero for two blanks and the other height for a single blank. On two ordinary atoms put

$$
 I((x,s),(y,t))=\max(x,y)+B_{st}(y-x)/D .
$$

The input field I gives $B$ on $[-8,8]$ in increasing order, with column $4s+t$, and we use zero elsewhere. The code checks

$$
 I(a,G_i b)=I(b,G_i a).
$$

For leader zero the matrix of these values scaled by $MD$ is computed in `make_forms` on $[-46,65]$ with all marks. An input at or below $-12$ agrees with a blank on both sides, by the output floor and the join range. When both inputs are free, translate the lower to 13 while keeping both in the free regime. For a height difference at least 18 both joins then give the higher input height in expectation. If the lower input is central and the higher exceeds 65, the lower output is at most 21, the other output is at least $x_{\rm high}-9$, and the same conclusion holds. Translation proves the assertion at every leader.

At any cut, feed the rows inward from the two ends starting with blanks and take the join of the two messages. The identity lets us move the cut through any row. Define $F$ to be this common value plus 2. At the final cut it is 2 plus the mean final height. A row reaching $l$ ensures height at least $l-2$ at that insertion and no later loss of mean. Thus $F\ge l$ at a stop. Given the messages from either side, the change on replacing $i$ by $k$ is the symmetric expression

$$
 \Delta_i^k(a,b)=I(a,G_k b)-I(a,G_i b).
$$

**Two orientations.** Let $v=249075553320840493662526434/D$. Take an antisymmetric current $j$, with $j(\bot,b)=v$ for ordinary $b$ and $j(\bot,\bot)=0$. On ordinary atoms of height difference $y-x=0,\dots,26$ the input J gives it in units of $1/D^2$. At differences at least 27 it is $v$. Use antisymmetry for negative differences. A second skew table $S_i$ uses the blank slot at heights below $h_i-11$ and zero at heights above $h_i+13$. The routine `make_skew` constructs its upper triangle by integer bilinear forms in the data P, Y and Z and fills the other triangle by negation. Its unit is $1/D^3$. The argument needs only these shape and skew properties and the actual contact tests.

Define the oriented horizontal cost and the joint contact by

$$
\begin{aligned}
 E_i(a,b)&=2\Delta_i^{i^+}(a,b)+S_i(a,b)-j(a,G_i b)-j(b,G_i a),\\
 R_{ij}(a,b)&=\mathbb E_{t\sim G_j b}\left[E_i(a,t)+4\sum_{k\in V_{ij}}\Delta_i^k(a,t)\right],\\
 C_{ij}(a,b)&=R_{ij}(a,b)+R_{ji}(b,a).
\end{aligned}
$$

Here $i,j$ as subscripts denote rows and $j(\cdot,\cdot)$ denotes the current. Adding the orientations at a row gives four times the horizontal change minus twice the difference $j(a,G_i b)-j(G_i a,b)$. These differences telescope across the word, from $v$ to $-v$ at the end cuts. The vertical terms already count the multiset in Section 2. Hence

$$
 4\mathcal L F=4v+E_{\rm left}+E_{\rm right}+\sum C_{ij}. \tag{2}
$$

Each end uses $E_i(a,\bot)$ averaged over the actual incoming message from inside. Each contact uses the incoming messages just outside the pair. In computing the two directions of $C$, the terms $-j(G_j b,G_i a)$ and $-j(G_i a,G_j b)$ cancel. The implemented directed matrix omits this pair of terms.

## 4. A payment with cancellation over three rows

Let $l,i,j,r$ be consecutive rows, $i,j$ the tested pair. Write $a,b$ for inputs of $l,r$ from further outside. A missing exterior row acts as the identity with blank input. Let $P,Q$ be complementary prices, meaning **each** satisfies $P(a,b)+P(b,a)=1$, and likewise for $Q$. They take values in $[0,1]$, are nondecreasing in the height of the second input at fixed marks and depend only on height difference and marks. For ordinary $b$ set $P(\bot,b)=Q(\bot,b)=1$ and use complementarity otherwise.

The allowance, with $\lambda=1/4096$, $\eta=8/10^6$, is

$$
 \mathcal A=P(a,G_iG_jG_r b)+P(b,G_jG_iG_l a)-1 .
$$

We will bound the average end by $\eta$ and prove

$$
 C_{ij}(G_l a,G_r b)\le\epsilon+\lambda\mathcal A. \tag{3}
$$

Number the rows $0,\ldots,W-1$. Write $A_{<k}$ for the left message after rows of index less than $k$, and $B_{\ge k}$ for the right message after rows of index at least $k$. Ranges are intersected with the word. Put $\Psi_k=P(A_{<k-1},B_{\ge k})$, omitting row $k-1$. For the pair $k,k+1$, the allowance averaged over the two incoming messages is precisely $\Psi_k-\Psi_{k+3}$ by complementarity. The sum is at most 3. In particular no independence of neighboring contacts is used. From (2) we can take

$$
 r=v+(2\eta+N\epsilon+3\lambda)/4. \tag{4}
$$

**The price tables.** They are specified by the integer convolutions in `check_prices`. For clarity, the field P of the JSON is a stencil, distinct from the price $P$. Write $p$ for its scalar column-to-scalar entries at offsets $-9,\dots,9$, divided by $D$. Write $\nu_s$ for the first differences of the smoothed scalar step with mark $s$ in the code, divided by $D$. For $y-x=w$ take the average of $f(w+k)$ under $k\sim(-\nu_s)*\nu_t*p$ for $P$, and convolve with $p$ once more for $Q$. Here $-\nu_s$ means reflection of the law. With $\rho=197/200$, $f(k)=\rho^{-k}/2$ for $k\le0$ and $f(k)=1-f(-k)$ otherwise. The program checks the required order, complementarity and bounds on $[-72,72]$. From distance 27 for $P$ and 36 for $Q$, the lower tail is multiplied by $\rho$ per outward step and the higher tail follows by complementarity. This follows from the supports and is also tested in the stored range.

Set $H((x,s))=\rho^{|x|}$ and $H(\bot)=0$. Each row has $g_i((y,t))=\rho^{|h_i|}\alpha_{m_i}(y-h_i,t)$ with $\alpha$ in units of $1/K$, $K=2^{60}$. Clamp the relative height below at $-12$, set the gain to zero for relative heights at least 13, and put $g_i(\bot)=0$. For $\beta=4/10^{12}$ we check

$$
 Q(a,b)+H(a)g_i(b)\le P(a,G_i b)+\beta. \tag{5}
$$

At leader zero, for the second height $-12,\ldots,13$, test the first height $-50,\ldots,50$ for every mark pair and mask, giving 126048 tests. At $x=50$ the two separations have magnitudes at least $50-22=28$ and $50-13=37$. Beyond this point the price terms and gain term scale by $\rho$ per step. Below $-50$ the two prices follow $t\mapsto1-\rho+\rho t$ while the gain term scales by $\rho$. The positive error $\beta$ covers either continuation. Lowering the second height below $-12$ preserves the output and the gain and only reduces $Q$. Above 13 translate to 13, using freeness and zero gain. Translating to another leader preserves the result since $\rho^{|x|+|h_i|}\le \rho^{|x-h_i|}$. The blank cases follow directly from the definitions.

**Separating the credits.** With both exterior rows present put

$$
 U_L=g_l(a)+G_l a[g_i]+(G_iG_l a)[g_j].
$$

Define $U_R$ by swapping $l,i,a$ with $r,j,b$. For nonblank $a=(x,s)$, let $z=\max(h_l,x)$ and $H_L=\rho^{\max(|z|+2,|x|)}$, and define $H_R$ correspondingly. Use coordinates with $\max(h_i,h_j)=0$. Each insertion has mean absolute displacement at most 1 from its anchor $z$ by `check_rows`. Thus $G_l a[H]\ge\rho^{|z|+1}$ using $\rho^k\ge1-k(1-\rho)$. Also $|\max(y,h_i)|\le |y|$ since $h_i\le0$, so the next average is at least $\rho G_l a[H]$. Consequently $H_L$ is below each of $H(a),G_l a[H],(G_iG_l a)[H]$.

By two applications of (5) and complementarity,

$$
 P(G_l a,t)+H(a)g_i(t)+H(t)g_l(a)\le P(a,G_i t)+2\beta.
$$

Use this with $t$ distributed as $G_jG_r b$ and use its reflection on the other side. For $x'\sim G_l a,y'\sim G_r b$, two more uses of (5) give
$1+H(x')g_j(y')+H(y')g_i(x')\le P(x',G_j y')+P(y',G_i x')+2\beta$.
Averaging over the product law and collecting the six nonnegative gains proves

$$
 \mathcal A\ge H_LU_R+U_LH_R-6\beta. \tag{6}
$$

More generally the same calculation gives $\mathcal A\ge-6\beta$ with a blank input. If an exterior row is absent, its blank first argument already gives a term equal to one in the allowance.

## 5. Why the local tests suffice

**Admissibility.** A present exterior row $l$ with input $a$ is strong if $m_l=0$ or the nonblank input height is at least $h_l-2$. It can be an exterior donor at $y$ if it is strong and owns $y$. A weak exterior must be supported by the adjacent inner row. Indeed the outer neighbor, if present, has leader at most two above the height of the message it sends, so cannot own $h_l$ when the input is weak. A missing exterior is never a donor.

A marked central leader needs ownership by the other central row or an exterior donor at its height. To see why the latter must be strong, suppose a weak marked exterior owns this height. It can be no higher since it needs support from inside. At equality include it with the central row in the support condition of Section 2. It then cannot supply the only support. Similarly, for two marked central rows of equal height at least one exterior must be a donor, by applying support to the pair together with any weak adjacent rows at the same height.

**Large central gaps.** Translate and reflect the word to $i=(-d,m)$, $j=(0,n)$, $d\ge0$. Translation adds the same constant to both joins in a difference and preserves the current, skew and prices. Reflection exchanges the two terms of the contact and allowance. At $d=0$ take $m\le n$. For $d\ge16$ replace the low row by $i_*=(-16,0)$, keeping both exteriors and their inputs in absolute coordinates. This preserves admissibility since $i_*$ owns all previously owned columns of $i$, needs no support, and neither low row could donate at height 0.

The code checks that at heights $\ge5$ relative to a leader the central outputs agree with those of the translated free law **including the marks**. This holds for lower inputs as well since then both upper tails vanish. Consequently two rows with leaders at most $-16$ acting on the same input can differ only at heights at most $-12$. At those heights the high row acts as on a blank. In the other order every high output starts at $-2$ or higher and the following insertion at a leader $\le-15$ is free. Thus both compositions with the high row agree before and after replacement, so the allowance agrees.

For the contact first cancel the mixed currents as in Section 3. The high-side terms remain fixed. Its repair multiplicities stay fixed, its skew is constant on low inputs through $-12$, and the other terms use the unchanged compositions, also for the high replacement rows of height 0 or 1. The low skew vanishes on each high output. The low horizontal increment is zero and jumps into heights $\le-15$ also give zero since their action on a high output is free. Jumps to heights at least $-13$ have mask 2 in both calculations. When $d>16$ the jump to $-14$ has mask 2 instead of 1. Only a high output at $-2$ can distinguish them. Therefore, for $d>16$, the difference (original contact minus that at $i_*$), on raw inputs $a,b$, is

$$
4\sum_{t=0}^3 (G_j b)(-2,t)\,\Delta_{(0,1)}^{(0,2)}(a+14,(12,t)) \le 0 .
$$

Here $a+14$ shifts the atom height and preserves a blank. This uses $4(1+24\cdot4)=388$ signs checked in `check_edges`. Lower inputs agree with the blank and higher ones give zero by the join identity and freeness. The code also checks the formula at two blank inputs for $d=17$ versus 16. The rounded difference is $-1987$. Assuming equality of the contacts at the cutoff would be incorrect. At $d=16$ changing the low mask to 0 alone makes no difference. This leaves $6+15\cdot9+3=144$ central cases.

**Tails of the raw contact.** On an exterior argument of height at most $h_i-29$ next to $i$, the contact is the same as on a blank. The insertions of $i$ and all its replacements have output at least $h_i-2$. Thus the join with that argument returns the output height, the corresponding current has saturated at $v$, the skew uses its blank slot and $G_i$ itself uses the blank law. The opposite face sees the same law.

For the high cutoff, an argument of height $x\ge31$ sees only free insertions at the central rows and their replacements, whose leaders are at most 1. Thus all increments involving that argument vanish by the join identity. The skew also vanishes. To treat the **sum** of the two current terms of $E_i$, note that $j((x,s),\cdot)=-v$ below and including $h_i+4$. The other output law can therefore be replaced by its free translation on a nonblank input, by the tail check from height 5 and equality of total mass. For two free laws the sum vanishes by the 576 checks at separations $0,\ldots,35$ and saturation beyond, using displacement at most 9. For a blank the two terms are $-v,v$. Thus either argument at height at least 31 makes the whole oriented side zero before composition. This argument uses $E_i$ with both current terms, before canceling the two mixed terms between orientations. At height 40 or above, passage through the other insertion still leaves height at least 31. Hence either raw input at 40 or above makes the full contact zero.

**Exterior anchors.** Represent a nonblank input of $l$ by its mark $s$, $u=m_l$, $\delta=x-h_l$ and $z=\max(x,h_l)$. Raise an input below relative height $-12$ to $-12$, keeping its mark. Use the same representative with mark 0 for a blank. This preserves the output law, preserves any required support and can only decrease the allowance by monotonicity of the first price argument. For relative height at least 13 take the dense row of height $x-13$ and keep the input fixed. The law is free and the new row owns all formerly owned columns. We now have 312 profiles with index $104u+4(\delta+12)+s$, $-12\le\delta\le13$. Only $u=0$ is needed at 13.

The output lies in $[z-14,z+9]$. If $z\le h_i-38$ the whole output feeds the low plateau. Replace this exterior by the dense row at $h_i-38$ with input at the same height, retaining the mark. A missing exterior with input blank admits that same replacement with mark 0. This is valid because neither original could donate at $h_i$, the new row is strong, and the raw contact and the result after insertion at $i$ are constant on the plateau. For a nonblank first argument of the remaining price, increasing its height can only decrease the allowance. For a blank first argument use $P(\bot,t)=1\ge P(a',t)$ for every nonblank $t$. At least one central insertion has occurred in that second argument, so it is always nonblank. If $z\ge54$ the contact vanishes and $\epsilon\ge 6\lambda\beta$ suffices. The right side has the reflected rules, so it suffices to check anchors $h_i-38\le z\le53$ and $-38\le z'\le53$. These are the ranges and admissibility tests in `valid`. The two choices of donor at $d=0,mn>0$ give a union of two rectangles. Overlap and extra cases at $\delta=13$ are harmless. The total number of rectangles is 147.

For an exposed end translate its leader to zero. The same argument for $E_i(\cdot,\bot)$ gives a plateau through $-29$ and zero from 31. Thus an anchor below $-37$ uses the blank test and an anchor above 44 uses zero. The low exterior cannot donate at 0 and a marked end needs a donor, so the double-blank test is needed only for the dense end. `end_check` tests that case and all $3\cdot82\cdot312=76752$ averages inside the end window, even without discarding inadmissible inputs.

## 6. Exact numerical certificate

**Contact matrices.** The four marks at any height are consecutive in memory. In the notation of Section 3, `make_forms` tabulates $I(a,G_i t)$ and $j(a,G_i t)$ at leader 0 in units $1/(MD)$ and $1/(MD^2)$, respectively. Use relative inputs and add the leader height to the join. `face` takes the horizontal difference, the skew, one current term and the vertical differences with the multiplicities above, in units $1/(2D^4)$. The second current term is exactly the mixed term canceled in Section 3. For one fixed directed matrix, identical full input laws produce identical columns of this product, so `push` can reuse them. The reverse product is computed separately. As a check, rows 3 and 4 of the input law at $(0,0,0)$ coincide in zero-based indexing but entries $(3,0)$ and $(4,0)$ in the full rounded matrix differ by 627. `push` sums against the integer weights of the neighboring row. For inputs $x=-d-29,\ldots,39$ and $y=-29,\ldots,39$ the two orientations add to $c/(4D^6)$ for an integer matrix $c$.

For $A=2^{61}$ set $q=\lfloor 2^{661}/(4D^6)\rfloor$ and $Z=\lfloor cq/2^{600}\rfloor+2$ entrywise. Python integers give $|c|<2^{580}$, so the error from using the multiplier $q$ is less than $2^{-20}$ for either sign. Hence $Ac/(4D^6)\le Z$. The program checks $|Z|\le A$. Extend a low index to the first stored height with its mark preserved. Above 39 use actual zero, distinct from the value 2 obtained by rounding an internal zero.

**Prices and rounding.** Replace each exterior law by its integer row $L$ or $R'$ obtained by rounding every probability $p$ down to $\lfloor Kp\rfloor$ **before** coalescing positions. Each row loses at most 29 mass units, checked on all profiles. Thus

$$
 AK^2 C_{ij}(G_l a,G_r b) \le L Z (R')^\top +58KA .
$$

In fact the product row loses at most $58K$ units, and the rounding matrix is bounded above by $A$. The extension for an absent exterior was already dealt with in Section 5.

Write $D_k=\lfloor K\rho^k\rfloor$. The left credit for height is $H_L^*=D_{\max(|z|+2,|x|)}\le K H_L$. Use integer gains $g_i^*(a)=\lfloor K\alpha_{m_i}(x-h_i,s) D_{|h_i|}/K\rfloor$, where $K\alpha$ is the stored numerator. For an insertion on $t$ write $L_{i,t}$ for its rounded row. The code computes

$$
 b_{ij}(t)=g_i^*(t)+\lfloor L_{i,t}[g_j^*]/K\rfloor,\qquad
 U_L^*=\left\lfloor\frac{g_l^*(a)+\lfloor L[b_{ij}]/K\rfloor}{2048}\right\rfloor.
$$

Brackets mean a sum with the integer weights. All terms are nonnegative. Therefore $U_L^*\le A\lambda U_L$ since $K/2048=A\lambda$. Use the reflected definitions on the right. In computing the credits, each translated profile at anchor $z$ uses heights from $z-14$ to $z+9$, hence the full window $[-68,62]$ in the program. These prices use the actual heights, without clipping to the contact matrix.

**Grouped inequalities.** Each admissible right input has a label. For label zero the code checks every coordinate of $\lceil Z(R')^\top/K\rceil$ is at most $e=1024$. For each other label take the coordinatewise maximum $h$ of those vectors minus $e$, and the minima $u,v'$ of $U_R^*,H_R^*$ over the same group. For every allowed left input check

$$
 Lh-H_L^* u-U_L^* v'\le0.
$$

The weights are nonnegative and the mass is at most $K$, so each pair satisfies

$$
 LZ(R')^\top\le K^2 e+K(H_L^* U_R^*+U_L^* H_R^*).
$$

This proves (3) by (6), with

$$
\epsilon=\frac{1024}{2^{61}}+\frac{58}{2^{60}}+6\lambda\beta.
$$

The label choices need no trust. There are 11741 groups with nonzero labels. The 288324692 left comparisons, 704694160 right coordinates and 4602792 credit comparisons total 997621644, counting overlaps. The credit minima and coordinate maxima implement whole families of these inequalities.

**Machine arithmetic.** Row, join, current, gain, raw contact and price-table calculations use Python integers, including object arrays for the large products. The final scalar bounds use rational arithmetic. The large batches in `project` use only signed 64-bit integer operations. For a row $x$ and column $y$ of length at most 98, $0\le x_i\le K$, $\sum x_i\le3K$ and $-2K-1024\le y_i\le2K$. In actual calls the first row block has mass at most $K$ and its two optional credits are each at most $K$. In particular the gain numerator is at most $K$, its one-step sum at most $2K$, and their combined amount before division by 2048 at most $3K$.

Write the entries as degree-two polynomials at $b=2^{20}$, with nonnegative low and middle digits below $b$, and signed high digit. First check that the high digits of $x$ sum to at most $3b$. This test itself sums at most 98 values at most $b$ and implies that the full sum fits, since it is below $3K+98b^2$. Only then check that full sum. Columns of the left matrix vanishing for every row can be omitted with the corresponding right rows.

Let $P(t)$ be the scalar product of the two polynomial vectors with coefficients $v_0,\ldots,v_4$ in increasing degree. The integer contractions evaluate $P(0),P(1),P(-1),P(2)$ and the dot product of the high digits, $v_4$. For these finite evaluation points each factor is bounded in magnitude by $7b$ on the left and $12b$ on the right. Each partial dot sum is therefore below $98\cdot84b^2<2^{54}$ in magnitude. Recover

$$
 o=(P(1)-P(-1))/2,\quad v_2=(P(1)+P(-1))/2-v_0-v_4,\qquad
 v_3=(P(2)-v_0-4v_2-16v_4-2o)/6,\quad v_1=o-v_3 .
$$

Divisions are exact by expansion. Each coefficient sums at most three products of digits per position, so its magnitude is bounded by $3\cdot98b(2b+1)<2^{50}$. Using this bound for the coefficients and twice it for $o$ puts the entire interpolation, including the numerator before division by 6, within $2^{57}$. Three signed floor shifts by 20, starting at $v_0-1$ and adding $v_1,v_2$ between shifts, compute the carry into degree three. Add $v_3+bv_4+1$ to obtain $\lceil P(b)/K\rceil$ exactly, also for negative multiples of $K$. In this final recombination $|bv_4|\le3b^2(2b+1)$ by the high-digit check. The carry and $v_3$ together with 1 have magnitude below $2^{57}$, so the total is strictly inside signed 64-bit range. A nonpositive ceiling is equivalent to a nonpositive exact numerator.

## 7. Initial value and final arithmetic

Write $H_j$ for the height after $j$ insertions of the dense row $(0,0)$ starting with a blank, and let $X_j=(H_j-9)_+$. We have $X_1=0$. The scalar law $p$ in Section 4 is symmetric with support $[-9,9]$ and $49\mathbb E Z^2\le86$ for $Z\sim p$ (here $Z$ denotes a step). For $j\ge1$ and $t\ge9$,

$$
 \Pr(H_{j+1}>t)=\mathbb E_Z\Pr(H_j>t-Z).
$$

Indeed, `check_flat` tests the equality of the masses at every height above 9 after two insertions versus one insertion and a scalar step, given any incoming atom to the first insertion. It uses heights $-12,\dots,22$ and every mark, with the blank covered at $-12$. At 22 both steps are free since $22-9=13$, and all output heights are checked to permit translation. This is an identity after averaging over the intermediate marks.

Taking successive differences against these tails gives the same expectation for any nondecreasing function of $X_{j+1}$ as for that function of $(H_j+Z-9)_+$ with an independent scalar step. This argument only involves finite sums at each $j$. We have $(h+Z-9)_+\le |(h-9)_+ +Z|$.

For a lazy walk $S_m$ with step probabilities $(1/4,1/2,1/4)$ at $(-1,0,1)$ put $p_m(x)=\Pr(S_m=x)$ and $f_m(x)=\mathbb E|x+S_m|$. Both functions are even. With $\Delta$ denoting centered second difference,

$$
 \Delta f_m=2p_m,\qquad f_{m+1}=f_m+p_m/2,\qquad
 (m+x+1)p_m(x+1)=(m-x)p_m(x).
$$

These follow from convolution and $p_m(x)=4^{-m}{2m\choose m+x}$. For $x\ge0$ the forward slope of $f_m$ is $p_m(0)+2\sum_{i=1}^x p_m(i)$, at least $(2x+1)p_m(x)$ and at most one. The ratio formula and symmetry give $|p_m(x+1)-p_m(x)|\le1/(m+1)$. Thus for $|u|\le63$,

$$
 f_m(x+u)+f_m(x-u)\le2f_m(x)+2u^2(p_m(x)+63/(m+1))
$$

by summing the second differences with triangular weights. Taking $u=7Z$ and using symmetry bounds $\mathbb E_Z f_m(x+7Z)$ by $f_m(x)+86(p_m(x)+63/(m+1))$. The gradient bound also gives $p_{m+1}(x)\ge p_m(x)-1/(2(m+1))$, hence

$$
 f_{m+k}(x)\ge f_m(x)+(k/2)p_m(x)-k(k-1)/(8(m+1)).
$$

Take $m_j=172(j+1)$ and $k=172$. Since $86\cdot63+172\cdot171/8<53\cdot172$, the expected value after a spatial step $7Z$ at time $m_j$ is at most $f_{m_{j+1}}(x)+53/(j+1)$. Apply this to the tail comparison with the increasing function $f_{m_j}(7x)$ on nonnegative $x$. Starting at $X_{N+1}$ with $j=0$, each substitution reduces the number of rows by one and increases $j$ by one. Using $f_m(x)\ge|x|$ gives

$$
 7\mathbb E X_{N+1}\le f_{m_N}(0)+53\sum_{j=1}^N1/j\le f_{m_N}(0)+1908.
$$

The last sum of reciprocals is at most 36 by dyadic grouping up to $2^{35}$. The recurrence $(2m+2)p_{m+1}(0)=(2m+1)p_m(0)$ implies $f_m(0)=mp_m(0)$ by induction and shows $(3m+1)p_m(0)^2$ is nonincreasing since $(3m+1)(2m+2)^2-(3m+4)(2m+1)^2=m$. At $m=1024$ the latter quantity is at most $0.955008$, checked rationally. It follows that $f_{m_N}(0)^2\le0.318336m_N$. Finally

$$
 F(\text{start})=2+\mathbb E H_{N+1}
 \le11+(\sqrt{0.318336m_N}+1908)/7\le187887.
$$

`price` checks the last inequality by squaring after a sign test, then calculates (4) and (1). For $z>0$, put $w=z/(2+z)$. The first $n$ terms of $2\sum_{i\ge0}w^{2i+1}/(2i+1)$ bound $\log(1+z)$ below, with remainder at most $2w^{2n+1}/((2n+1)(1-w^2))$. Use three terms at $s$, forty at 4, and the first forty Taylor terms for $e^{b_0}$. If $q_0$ is the lower estimate at $s$, the program takes

$$
 \frac{\min\{q_0(X-B_0)/r-c,\ q_0(Y-B_0)/r-c-b_0\}}{sX}
$$

and rounds down to a multiple of $10^{-12}$. The resulting rational is $200715134393/500000000000$. Substitution verifies both inequalities (1) without a numerical logarithm.

## Appendix. Moment inequality for overlapping walks

For completeness, on a finite product first minimize finitely many set costs together with a constant cap $N'>0$, obtaining $Y$. Each bond is paid at most once in each option. Conditional on the others the section in one coordinate $x\ge0$ is $c_0+\min(x,a)$ for some $a\ge0$. This follows by separating the options using the bond from those avoiding it, including the cap.

Write $\operatorname{Ent}(f)=\mathbb E[f\log f]-(\mathbb E f)\log\mathbb E f$. For $v<1$, $r'=1-v$, $y=e^{-r'a}$, $M'=1-y+yr'$, $C=v+r'\log r'\ge0$, put $f(x)=e^{v\min(x,a)}$. Integration with the exponential density gives

$$
 Z'=\mathbb E f=M'/r',\qquad I'=\int_0^a x e^{-r'x}\,dx=(1-y-r'ay)/(r')^2,\qquad
 \operatorname{Ent}(f)=v(I'+ay)-Z'\log Z'.
$$

The difference $r'(CI'-\operatorname{Ent}(f))$ is
$M'\log M'-yr'\log r'+(1-r'+\log r')y\log y$.
At fixed $y$ it vanishes at $r'=1$, with derivative $y[\log(M'/r')+(1/r'-1)\log y]$. For $r'\le1$ apply $\log u\le u-1$ to both logarithms to see the derivative is nonpositive. For $r'\ge1$ it is nonnegative by concavity of the logarithm at $M'/r'=(1-1/r')y+1/r'$. This proves $\operatorname{Ent}(f)\le C I'$.

Restore the factor $e^{vc_0}$ and tensorize entropy over the independent coordinates. The tensorization bound is $\operatorname{Ent}(g)\le\sum_e\mathbb E[\operatorname{Ent}_e(g)]$, where each entropy integrates only bond $e$. It follows by iterating the two-factor identity $\operatorname{Ent}(g)=\mathbb E_1\operatorname{Ent}_2(g)+\operatorname{Ent}_1(\mathbb E_2g)$ and convexity of the entropy functional, itself a consequence of the log-sum inequality. Here $g=e^{vY}$ is bounded between positive constants. Every bond with $x_e<a_e$ belongs to every minimizing option. The sum of the charges $x_e\mathbf1_{\{x_e<a_e\}}$ is therefore at most $Y$. Thus

$$
 \operatorname{Ent}(e^{vY})\le C\mathbb E[Y e^{vY}].
$$

For $g(v)=\log\mathbb E e^{vY}$ this says $vg'(v)-g(v)\le Cg'(v)$. With $h(u)=g(1-e^{-u})$ we get $uh'(u)\le h(u)$. The ratio $h(u)/u$ is nonincreasing on each side of zero, with common limit $\mathbb E Y$. In particular for negative $u$ multiplication by $u$ gives $h(u)\le u\mathbb E Y$. Take $u=-\log(1+s)$. For countably many options enlarge the list and let the cap tend to infinity. The first cost dominates the minima, and the negative exponentials are bounded by one. Dominated convergence gives the moment fact used in Section 1.

## Two optional rejection tests

In a disposable copy change **only** the grouping byte `labels[5,68,0]` from 38 to 0 before running `solve()`. The decoded array is read-only, so start with `labels = labels.copy()`. This targets $(d,m,n,g)=(0,1,2,0)$, anchor 14 and profile 0. All groups are still represented. The first exact dot product for that input is $631443111218120307856774627613$. Its ceiling after division by $K$ is $547689594387$, so the zero-label bound of 1024 must reject the change.

A separate test leaves the code untouched. Increase the claimed lower bound by $10^{-12}$. The correctly computed lower endpoint is then outside the claimed interval and the repository's exact containment check rejects it.

## Sources and scope

* The target and the supplied interval are from the [Eden/Richardson problem](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2). We use the standard axial subadditive limit for i.i.d. exponential weights. The entropy argument is given above so the calculation does not require independence of overlapping passages.
* This implements the lower result in Anton Standrik, [Improved Certified Bounds for the Axial Time Constant in Exponential First-Passage Percolation, v6](https://www.alphaxiv.org/abs/2612.eden-fpp-leanv6), with [published Lean sources and checks](https://github.com/astandrik/eden-fpp-lean/tree/935232dec8beda676693e4eeea7dc2a3e56eb36c/edition6). The literal rows, join, current and gains correspond to TrData, TrJoinData, TrFlux and GainCode. The skew and price recipes reproduce TrSkew and TrCashData. Only the right group indices are retained from the 147 S6Forest tables. The large S6Raw matrices, group vectors and verifications are computed here.
* The wall comparison builds on [our earlier two-mark submission #1145](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1145) and the preceding open-wall certificates. Related ingredients include the row and operator framework of [s-d-h, #735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735), work of [mrcoven94, #709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709) and the possible-hole comparison of [lettuceclashroyale-dev, #1077](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1077). The present calculation uses two stored gaps, a four-mark law, separated payments, and the lazy-walk initial estimate. The upper result of s-d-h in [#1184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1184) is separate.
* Anton Standrik selected and directed the problem. OpenAI Codex developed the construction, code and exposition. OpenResearch contributed mathematical checks and counterexamples within the project. This candidate requests independent checking under the certified-computation contract.
