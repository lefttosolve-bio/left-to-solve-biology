# Polynomial density at two exact block-transposition distances

Let $d$ be the fewest exchanges of adjacent nonempty blocks that sort a permutation. For some absolute $C$ and every sufficiently large $n$,

$$
\boxed{\quad
\min_{j=0,1}\#\{\pi\in S_n : d(\pi)=\lfloor(n+1)/2\rfloor+j\}
\ \ge\ n!n^{-C}.
\quad} \tag{1}
$$

This is a supplementary mathematical result for review on [transposition-diameter-s18](https://lefttosolve.com/biology/p/transposition-diameter-s18). It improves the loss $\exp(O(\log^2 n))$ in [@mv2sa, desk #15570](https://github.com/mv2sa/left-to-solve-biology/blob/2acf9736bed5d2fc1f693f5ddd65f206fc50cc22/notes/transposition-diameter-s18/mv2sa-1.md), using exactly the same random lift. The distance inputs are from §§1–2 there, based on the sign test and lift of [@sturdy4days, desk #15053](https://github.com/sturdy4days/left-to-solve-biology/blob/fbe213e2d8850077912eae42776a1c94d7ba138d/notes/transposition-diameter-s18/sturdy4days-1.md). I give no new diameter or positive constant density bound.

The expected number of possible inverse cuts really does incur a logarithm in the one-step entropy bound. Short gaps account for the logarithm. I calculate their local bias, then use a nonuniform distribution on the possible last cuts. The resulting entropy repair removes the entire logarithmic term.

## 1. The lift and the entropy budget

At odd size $m$ fix a standard directed circle $S$. The state is another $m$-cycle $G$, with target $F=SG$. Composition acts right to left. In our construction $F$ also has one cycle. Labeling by $F$ from a fixed zero and reading in $S$ order after zero gives a permutation of $m-1$ letters, injectively. Uniform reference measures below use **all** $(m-1)!$ cycles $G$, with no restriction on $SG$.

Start at size five with either seed in §2 of #15570. From size $m$ to $N=m+2$ pick a uniform old vertex $z$ and a uniform weak composition of $m-1$ into the lengths of three strings $A,B,C$. Change the current and discrepancy orders as follows, followed by an independent uniform rotation to the new standard current circle.

$$
 S:\ z\,A\,B\,C\ \longmapsto\ z\,B\,x\,A\,y\,C,
 \qquad G:\ \cdots w\,z\cdots\ \longmapsto\ \cdots w\,x\,y\,z\cdots .
 \tag{2}
$$

Here $x,y$ are new labels. The inverse is available at any consecutive triple $(x,y,z)$ in $G$ positive in $S$, meaning clockwise in that order. It cuts the three outgoing edges, fixes $x,y$ in the discrepancy and suppresses them. The previous state is determined up to rotation. The two seeds yield distances $(m+1)/2$ and $(m-1)/2$ at every odd size $m$, by the upper path and the sign obstruction or odd-cycle lower bound in #15570. For even circle size the same reference gives injective extensions by a fixed contiguous reverse nine-block for the higher level and by a shared edge for the lower, both from the higher odd level. Those change the factorial comparison by only a fixed power of $n$. Thus it suffices to bound the entropy deficit $D_m$ of the state relative to uniform by $O(\log m)$, since entropy is at most log support size.

Write $P$ for the actual law of one step including its marked positive triple, and $Q$ for the law starting this step from a uniform old state. Under $Q$ the density on the new state with a specified marked start is $2/N$ relative to uniform new state times counting measure on its positive starts. Indeed all positive triples and cyclic identifications are equally available by reversal of (2). Equivalently, with $G$ indexed in its own clockwise order from a uniform origin, the positions are uniform distinct slots in $S$ conditioned on positivity of the marked triple at a uniform start. Put
$$
 q=\frac{2}{N}\#\{\text{positive starts}\}.
$$
Use $B$ for the finite measure consisting of the actual new state, weighted $2/N$ for **each** positive start, without normalization. Thus $\mathbb E_B 1=\mathbb E_P q$.

For any positive weight $W$ of the new state and marked start, the entropy chain rule or data processing gives
$$
 D_N-D_m \le \mathbb E_B W-1-\mathbb E_P\log W. \tag{3}
$$
Indeed relative entropy of $P$ from $Q$ is at most $D_m$ since the step rule is shared. Test this relative entropy with log new-state density plus $\log W$ and bound log normalization by normalization minus one. Zeros off the support are harmless by restriction or a limit.

For slots $u,v$ let $d$ denote the clockwise edge distance, $\delta=\min(d,N-d)$, $w_N(d)=1-2d/N$. A triple has sign $+1$ or $-1$ equal to the sum of $w_N$ round the triple, since the three distances sum to $N$ or $2N$. Thus with $a_1=2,\ a_2=-1$,
$$
 q=1+N^{-1}\sum_{i}\sum_{\ell=1,2} a_\ell w_N(d(i,G^\ell i)). \tag{4}
$$

## 2. A local density expansion

A pattern is an ordered list of disjoint directed windows in $G$, each consisting of a fixed number of consecutive vertices. Choose the windows uniformly among all disjoint placements, allowing adjacency and imposing no ordering between windows. Let $F_N(p)$ be the density of their positions $p$ in the current circle, relative to uniform distinct slots. We work modulo simultaneous rotation. A singleton window just samples a uniform unused slot and can be omitted. Constants throughout may depend on the bounded pattern size. For $t$ windows with $k$ total vertices the placement count is
$$
 L_N=N(t-1)!\binom{N-k+t-1}{t-1}
$$
by cyclic ordering and gaps.

Define
$$
 f_N(d)=\frac13\left(\frac1d-\frac1{N-d}+
                \frac2N\log\frac{N-d}{d}\right).
$$
We will prove, uniformly in $p$,
$$
 F_N(p)=1+\sum_{(u,v)}a_\ell f_N(d(u,v))
  + O\left(\frac1N+\sum_{\{u,v\}}\delta(u,v)^{-3/2}\right). \tag{5}
$$
The main sum uses ordered pairs at forward offsets $\ell=1,2$ **within a window**. The error uses all unordered pairs of specified slots. In particular $F_N$ is bounded. A single short pair at forward offset $\ell$ and clockwise distance $d\ll N$ has a leading excess $a_\ell/(3d)$, with opposite sign at counterclockwise distance $d$.

### 2.1. Transport of the old slots

For this section $m=N-2$. The reverse kernel $K_N$ on $k$ marked positions chooses an unordered pair of distinct unmarked slots $x,y$ uniformly and then $z$ uniformly outside that pair, possibly marked. Order $x,y$ so $(x,y,z)$ is positive, undo the current-circle part of (2), and track the marks. This sends uniform distinct slots to uniform distinct slots at size $m$. Indeed, forward transport of $k$ uniformly distinct old slots chooses $z$ and lengths independently of them. After random rotation the unordered omitted pair is uniform and, given this pair, $z$ uniform outside it. Old marks are uniform in the complement of the pair. Conditioning on the marks gives precisely $K_N$.

The exact density recurrence is
$$
 F_N=(L_m/L_N)K_N F_m + R_N,\qquad |R_N|\le C/N. \tag{6}
$$
Here and below kernels act on functions by conditional expectation. We justify boundedness and (6) together by induction on the number of marked slots, omitting singleton windows. Transport all old placements. Subtract those broken by insertion, namely with $z$ internal to a window in the sense of having a marked predecessor in it, and add the new placements containing $x$ or $y$. The subtracted density is $O(\|F_m\|_\infty/N)$ since under reverse transport specifying $z$ at a given mark costs $1/m$.

For additions classify which of $x,y,z$ occur, at which marked slots. Under the reference law a pattern hitting $x$ or $y$ costs $O(1/N)$ by uniformity of placements in the discrepancy. Given these membership choices, marked positions have density at most two under the reference law, by conditioning an otherwise uniform placement on clockwise order of the triple. Under the actual law the joint density, including the cut positions, gains a factor given by an old pattern density. To see this, erase marked $x,y$, retain $z$ or include it as an auxiliary position, and require the predecessor of $x$ to precede $z$ if that predecessor was specified in its window. Retain all old edges between successive surviving marks. These requirements form disjoint paths and isolated slots, since the full discrepancy is a long cycle. Conversely every such old placement with indicated $z$ reconstructs the specified new windows. No nonadjacency is required. Given the old slots and pivot, the composition and rotation use the same law under both measures.

The old pattern has fewer slots unless exactly one new mark occurs and $z$ is absent. Then only $x$ can occur, at a window end, since $y$ alone would be isolated. Replace $x$ there by $z$ to recover the same pattern. For each end the reference probability is at most $1/N$ and the conditional marked density is exactly one since only one triple member is marked. Hence the sup norm multiplier from this case and old transport together is at most
$$
 L_m/L_N+t/N=1-t/N+O(N^{-2}).
$$
All smaller patterns cost $O(1/N)$ by induction. This proves uniform boundedness and the asserted remainder, starting sufficiently far out that every fixed pattern fits.

### 2.2. Pointwise mixing estimates

We need quantitative smoothing for the reverse kernel on any fixed number of marks. On a time interval with sizes between $b$ and $2b$, write
$$
 V_s=\sum_{\{u,v\}}(b/\delta(u,v))^s,\qquad s=1,\ 3/2.
$$
For large $b$, one step satisfies
$$
 \mathbb E(V_s'-V_s)\le C-c\sum_{\{u,v\}}(b/\delta(u,v))^{s-1}
 \quad(s=3/2).
 \tag{7}
$$
For $s=1$ use instead $\widetilde V=\sum(b/\delta-1/\varepsilon)_+$. For a pair the expected positive increment of its summand is $O(\varepsilon)$. If $\delta\le\varepsilon b/2$, its expected decrease ignoring increases is bounded below by a fixed positive constant.

Here are the geometric details. For $r\ge1$ the probability of $\delta'\le r,\ \delta'<\delta$ is $O(r^2/b^2)$. A shorter arc must cross a new join. Before suppression the current circle is divided at three distinct cut tails into pieces $(z,x],(x,y],(y,z]$, which reverse cyclic order, losing the final letters $x,y$ of the first two. On the new short arc the first exit and last entry require original cut tails within $r+2$ of the endpoints. If those tails are distinct, the sampling probability is $O(r^2/b^2)$. If they agree, the new route joins originally consecutive pieces across their common cut, traversing the third piece between them in reversed cyclic order. Thus that third piece has original length at most $r+2$ (possibly disappearing on suppression). Its two bounding cuts are within $r+2$ of **each other**. Choosing the common cut near an endpoint and requiring the other two to be this close again costs $O(r^2/b^2)$. Dyadic summation up to $r=\varepsilon b$ gives the positive-increment bound for the truncated potential, and up to $2b$ gives $O(1)$ for $s=3/2$.

For short $\delta$, choose $z$ in the half-open short arc from its start up to but excluding its end, and the other two cuts near the one-third and two-thirds points of the long arc. This has probability at least $c_0\delta/b$, including $\delta=1$ since $z$ may be marked. The new distance is at least $b/5$. This gives the decreases above and proves (7), absorbing separated pairs in $C$.

For completeness the kernel has a common component after a bounded number of steps from all configurations with distances at least $\varepsilon b/2$. Here the number of steps and the fixed positive mass may depend on the number of marks and $\varepsilon$. We give the details to cover larger patterns. In the continuous unit circle, adjacent intervals can be exchanged with cuts strictly off the marks. With one mark anchored at zero, exchange two intervals each containing just one of two neighboring marks to permute their order while keeping them between their exterior neighbors. Repetition sorts all marks other than the anchor. Next move each mark to any interior position between its neighbors by swapping a small interval containing just that mark with an adjacent empty interval of the desired displacement. To reach prescribed ordered positions first move the marks left to a tightly spaced ordered list preceding both configurations, working left to right. Then move them right to their targets from right to left. All cuts can have positive spacings and avoid the anchor. These operations depend continuously on the starting configuration and cut locations as long as no cut meets a mark.

Choose targets equally spaced in label order, with each nonanchor shifted left by a common small $\tau>0$, say $1/(20k)$, and require final errors less than $\tau/10$. Compactness of the initial separated set gives a finite list of successful procedures with open cut boxes of positive volume covering that set. Pad them to a common length by exchanges inside empty gaps. Shrinking neighborhoods and cut boxes if necessary leaves strict margins on a finite cover. The discrete inverse step realizes each box with probability bounded below, since suppression changes normalized positions by $O(1/b)$ and the number of steps is fixed.

Finally fix every nonanchor to an arbitrary prescribed integer position within $\tau/10$ of its unshifted target in normalized units. Work in increasing order, always in a small neighborhood of that mark, disjoint from the anchor and all the other such neighborhoods. In $z B x A y C$ choose the cut tails $z,x$ on the two sides within $\tau/4$ of the mark in $B$ and set $|A|$ to the required positive displacement. The mark shifts exactly by $|A|$ in slots from the anchor. Later marks move left by two, already fixed marks are unaffected. There are $\Omega(b^2)$ choices of $z,x$ and then one $y$, giving at least $c/b$ probability for this placement. The small changes of size are harmless by the strict margins. Each of $\Omega(b^{k-1})$ final states therefore has probability at least $c' b^{-(k-1)}$. This proves the common component claim.

Couple two copies by first waiting for both to be separated. Choose $\varepsilon$ small enough that the summed positive increments above are less than half the guaranteed decrease outside separation. Summing the drift bounds expected waiting time truncated at the available horizon by a constant times the initial sum of $\widetilde V$. At separation use the bounded-step common component with probability $\rho>0$, otherwise couple the remainders. The expected truncated potential after a failed trial is bounded by a constant, since it starts at most $1/\varepsilon$ per pair, has bounded positive increments and conditioning costs at most $1/(1-\rho)$ with $\rho<1$. Repeat, counting an incomplete last trial at bounded cost. This gives a coupling time $T$, truncated at the horizon, satisfying
$$
 \mathbb E T\le C(1+V_1(p)+V_1(\tilde p)).
 \tag{8}
$$
We keep the copies together after success. Trial interiors may be filled using the conditional paths. In summing drift estimates up to $T$ one sums over waiting steps and whole trials, with success recorded only at the end of each trial. Consequently the individual path laws in an entered trial are the ordinary kernel laws for its whole duration. In particular (7) gives
$$
 \mathbb E\sum_{j<T}\sum_{\text{both copies, pairs}}\delta_j^{-1/2}
 \le C b^{-1/2}\big(V_{3/2}(p)+V_{3/2}(\tilde p)+\mathbb E T\big).
 \tag{9}
$$

Take a horizon of $\lfloor N/4\rfloor$ steps and $b=N/2$. Couple $p$ to a uniform configuration, whose mean $V_1$ is $O(\log N)$ and mean $V_{3/2}$ is $O(\sqrt N)$. By (6) and boundedness, $F_N=K_N F_m+O(1/N)$. Iterate on both copies and subtract. After coupling all differences vanish. The terminal error is bounded times the probability of using the whole horizon, at most $O(\mathbb E T/N)$. The second copy stays uniform and the density has mean one. Thus
$$
 |F_N-1|\le C H_N,\qquad H_N(p)=\frac{\log N}{N}+\sum_{\{u,v\}}\frac1{\delta(u,v)}. \tag{10}
$$

### 2.3. The forcing and its inverse

Replace the old law by uniform in the remainder of (6). The resulting new density is the projection of $q$ in (4) onto the specified slots. Every prescribed offset contributes its indicated term. An unspecified relation between two marked windows has probability $O(1/N)$, by the placement count. A pair with one mark and one free slot has mean $w_N$ of order $O(1/N)$ after excluding the finitely many marked slots, and there are only boundedly many such terms. A free-free pair has mean zero by symmetry. Thus for $g_N=F_N-1$,
$$
 g_N=K_N g_m+N^{-1}\sum_{(u,v)}a_\ell w_N(d(u,v))+O(H_N/N).
 \tag{11}
$$
Indeed replacing old densities in the added and subtracted terms costs $O(H_N/N)$ by (10). To see this pointwise, include the three cut slots with the marks. The old minimum spacing is at least the minimum spacing of this enlarged set minus two, since reassembly concatenates intervals between consecutive specified positions, then suppresses two slots. Its reciprocal is bounded by three times the sum of inverse spacings in that set. Unspecified cut positions before imposing orientation are uniform among unused slots, costing $O(\log N/N)$ on average. Imposing orientation in the **joint reference density** costs at most two, even if some cut positions were prescribed. The change of the multiplier $L_m/L_N$ to one on $g_m$ costs the same by (10).

For a specified pair with clockwise distance $d$, write $d'$ for its transported distance. We claim
$$
 f_N(d)-\mathbb E f_m(d')=N^{-1} w_N(d)+O(H_N/N). \tag{12}
$$
First choose three distinct cut tails uniformly, ignoring marked slots, exchange the pieces and do not suppress. Denote the resulting distance by $s$. The off-diagonal probability for $s\ne d$ is
$$
 \frac{6\min(d,s)(N-\max(d,s))}{N(N-1)(N-2)} .
$$
In fact with one cut in the half-open arc of length $d$ the distance increases by the separation of two tails on the other arc, and with two it decreases by the analogous separation. The total probability of changing is $3d(N-d)/(N(N-1))$.

Put $t=d/N$, $f(t)=N f_N(d)$. On $(0,1)$,
$$
 3t(1-t)f(t)-6\int_0^1\min(t,u)(1-\max(t,u)) f(u)\,du=1-2t.
$$
Both terms on the left have second derivative $-6f(t)$, and the limiting differences at zero and one are $1,-1$. This identity evaluates the discrete drift to error $O(1/N^2)$. Indeed the integrand has uniformly bounded total variation in $u$. On $u<t$ integrate the absolute derivative of $u f(u)$ up to $t$ and multiply by $1-t$, using $|(u f(u))'|\le C(1+|\log u|+(1-u)^{-2})$. Reflect for the other side. The omitted diagonal cell and the denominator corrections also cost $O(1/N^2)$ since $t(1-t)f(t)$ is bounded.

Conditioning the designated $x,y$ to avoid the marks costs $O(1/(N\delta)+\log N/N^2)$ in this estimate. The excluded event has probability $O(1/N)$, and with one tail fixed the off-diagonal probability at any given $s$ is $O(1/N)$ by the same separation count. Finally suppression changes $s$ by at most two and the size by two. Off the diagonal the change in $f$ is $O(\min(s,N-s)^{-2})$ by differentiation or direct subtraction, and hence its expectation is $O(\log N/N^2)$ by the displayed probabilities. On the diagonal assume by reflection $d\le N/2$. If no cut is in the short arc its length is unchanged and the error is $O(\log N/N^2)$. If all three are there the event costs $O((d/N)^3)$ and the error is $O(1/d^2)$. These bounds prove (12).

Subtract the main sum of (5) from $g_N$ and call the remainder $r_N$. It has mean zero, is $O(H_N)$, and $r_N=K_N r_m+O(H_N/N)$ by (11)–(12). Couple as before, this time iterating to an independently uniform integer time between $N/8$ and $N/4$. The terminal error now also costs at most a constant times $1/N$ times the expected sum of the two $H$'s before coupling, by averaging the stopping index. One may extend the coupling a bounded number of steps past the last time to include this endpoint, or use the half-open interval up to the horizon. Applying (8)–(9) and $\delta^{-1}\le\delta^{-1/2}$ gives
$$
 |r_N(p)|\le C\left(
 \sum\delta^{-3/2}+N^{-1}+
 (N^{-1/2}+\log N/N)H_N(p)\right).
$$
The last term is absorbed since $\delta\le N$. This proves (5).

## 3. Which inverse cuts to favor

From (4) and (5) on a window of length $\ell+1$ we get
$$
 \mathbb E_B1-1=\frac{2(a_1^2+a_2^2)}{3N}\log N+O(1/N). \tag{13}
$$
Indeed a uniform pair has mean $w_N f_N=(2/3N)\log N+O(1/N)$ by summing the two harmonic ends. Here this notation means the mean of the product. For a different pair sharing a mark, conditional on the first pair the mean of its $f_N$ is $O(1/N)$ by antisymmetry and omission of one bounded value. The error of (5) averages to $O(1/N)$.

We describe a score on the marked inverse cut. In its vicinity the two circles in (2) have three boundary slots each. On the large side these are $z,x,y$. On the small side use $z$ and the ends of $A,B$, allowing repeated boundaries for empty strings, so the three pieces after boundaries are $A,B,Cz$. On the large side the pieces after boundaries are $Bx,Ay,Cz$. Corresponding pieces have the same old contents in the indicated order. We compare the positions on the two circles of each window $I$ of length $\ell+1$, $\ell=1,2$, disjoint in $G$ from $x,y,z$. Such windows correspond in both directions, since insertion was immediately before $z$.

Choose one side and let $d$ be the shorter distance between the window endpoints there. Use this side only when all the following tests hold, with $h=\sqrt{Nd}$ and $r=d^{3/4}$.
* $1\le d\le N/10^6$. All three boundaries on this side have pairwise distances at least $10h$.
* The short arc contains a boundary strictly inside, at least $r$ from both ends.
* If the window has a middle vertex, its slot is at distance at least $3h$ from each boundary and each endpoint on this side.

There is only one boundary on the short arc. On changing sides, the endpoints go to different joins, each within $d+2$ of a boundary. They are at least $h$ apart there, since the three pieces reverse cyclic order and their lengths change by at most one each. More precisely the endpoint before the crossed boundary stays near the end of its piece, the other endpoint near the start of the next original piece. Those ends are now at distinct boundaries. The distance to each nearby boundary is at least $r-2$. Any middle vertex remains at least $h$ from the endpoints and all boundaries. These statements follow by measuring distances within the three pieces. In particular a passing side has strictly smaller endpoint distance than the other side, so at most one side passes.

On a passing side put
$$
 \psi_I=\begin{cases}
 +a_\ell e/(3d)&\text{small side},\\
 -a_\ell e/(3d)&\text{large side},
 \end{cases}
$$
where $e=1$ if the first endpoint goes clockwise to the last along the short arc, $e=-1$ otherwise. Put $\psi_I=0$ if neither side passes. Write $\psi=\sum_I\psi_I$ over both window lengths. Every single score is antisymmetric under exchange of its endpoint slots.

Here and in moment computations we use the following reference rule. Given the marked cut under $Q$, positions of further windows disjoint from the triple are sampled without replacement in the remaining slots. This works on either side, using all slots except $z$ on the old circle. For any disjoint list of windows the joint marked density relative to this reference is

* under $B$, the large-side density (5) for the windows **and** the marked triple as one more window,
* under $P$, the small-side density (5) for just the windows.

Indeed under $B$ the triple is a uniform window start weighted twice its positivity indicator, just as under $Q$ before applying the density. Under $P$ the old pivot is uniform outside the sampled old windows, hence a singleton. Positions of the other two boundaries are determined by the independent lengths. The rule applies when sampling disjoint placements uniformly for each marked start. The number of such placements depends only on the lengths and sizes. The cut itself under $Q$ is uniform clockwise on the large circle, and has a uniform pivot and composition on the small circle.

For a single window write $F_B,F_P$ for these two densities. On its passing event, (5) and the geometry give
$$
 F_B-F_P=-\psi_I+O(h^{-1}+d^{-9/8}),\qquad
 F_B,F_P=1+O(1/d). \tag{14}
$$
Only the short endpoint pair contributes a main term of size $1/d$. Indeed $f_N(d)=1/(3d)+O(1/h)$ for the clockwise short distance, with opposite sign on reversal and equally for $N-2$. Pairs between a cut and a window occur only in the error of (5), bounded by $O(r^{-3/2})$ when close. The same reasoning covers a cut close to an endpoint on the opposite side.

For a given side, sign $e$ and distance $d$, the reference probability of passing with these data is
$$
 \frac{3d}{N^2}\left(1+O(d^{-1/4}+\sqrt{d/N})\right). \tag{15}
$$
The three boundaries satisfy the separation with probability $1-O(h/N)$ on either side, by uniform slots or uniform composition. Then each of the three boundaries allows $d+O(r+1)$ placements of the ordered endpoints, among $N^2+O(N)$ equally likely ordered pairs. Excluding middle-vertex positions costs $O(h/N)$ of their choices. The window counts per length are $N+O(1)$. Summing the four possibilities of side and sign yields, with $J=4(a_1^2+a_2^2)/3$,
$$
 \begin{aligned}
 \mathbb E_B\psi-\mathbb E_P\psi
     &=-J\,\log N/N+O(1/N),\\
 \mathbb E_B\sum_I\psi_I^2
     &=J\,\log N/N+O(1/N). \tag{16}
 \end{aligned}
$$
Indeed each reference square contributes $a_\ell^2/(9d^2)$ on (15), and the relative errors are summable against $1/d$ up to the cutoff. The linear error from (14) costs $O(N^{-1}\sum_{d\le N}(1/\sqrt{Nd}+d^{-9/8}))=O(1/N)$.

## 4. Overlaps and higher moments

We prove
$$
 \mathbb E_B\sum_{I\ne I'}\psi_I\psi_{I'}=O(N^{-1}),\qquad
 \mathbb E_P\psi^3=O(N^{-1}),\qquad
 \mathbb E_P\psi^4=O(N^{-1}). \tag{17}
$$
The cubic estimate is signed. We give the details since absolute first moments alone would not give the needed cancellation.

Expand each expression in tuples of windows, allowing repetitions where appropriate. Form components by **intersections in the discrepancy**. Each component is a single longer window, disjoint from the other components and from the cut. There are boundedly many intersection types, and $O(N^c)$ placements for $c$ components, for each marked start. For a fixed type sum by sampling the component windows uniformly disjointly, since their internal offsets determine exactly the tuple. Thus the density rule of §3 applies.

Here are uniform estimates for reference sampling conditional on the cut. For upper bounds involving different components one can sample them independently and charge a bounded factor for conditioning on disjoint slots. For bounds involving just the endpoints one can ignore the middle-vertex test. For a single window the number of endpoint placements at passing distance $d$ on either side is $O(d)$, so
$$
 \mathbb E|\psi_I|=O(N^{-1}),\quad
 \mathbb E|\psi_I|^2=O(N^{-2}\log N),\quad
 \mathbb E|\psi_I|^j=O(N^{-2})\quad(j=3,4). \tag{18}
$$
For a fixed endpoint slot $u$ let $s(u)$ be its distance to the nearest large-side boundary. The two coordinates of an old slot on the two circles are identified by the cut. A passing $d$ has $s(u)\le d+2$ on either event, and $O(1)$ choices of the other endpoint per $d$. Thus the mean absolute score given $u$ is bounded by
$$
 C N^{-1}\big(1+\log(N/(1+s(u)))\big).
$$
The parenthesis has bounded mean square by summation over distances from the three boundary slots. In particular for the single-window measure with weight $N|\psi_I|$ each slot marginal has bounded $L^2$ density relative to uniform, and sup norm $O(\log N)$. This also holds for the middle slot by ignoring its test, and on the small side by the bijection of surviving slots. For two distinct windows forming a component, the absolute product has expectation $O(N^{-2})$: if the two endpoint pairs are disjoint use the first bound of (18) twice ignoring middle tests. If one endpoint is shared use the conditional mean-square bound. Both endpoints cannot be shared by different windows of these lengths. All estimates in this paragraph concern reference sampling and are uniform over positions of the cut.

First suppose all components are singleton windows, with at least two components. The constant and every main term of (5) vanish against the product by interchanging the endpoints of one window outside that term. This uses sampling without replacement and the symmetry of the tests, and applies even to main terms on the marked triple. For the error use absolute weights $N|\psi_I|$ on each window, absorbing the number of placements. Their masses are bounded. Every pair error $\delta^{-3/2}$ in (5) integrates to $O(1/N)$ as follows.

* Within a window or between it and a boundary, the geometry bounds the error on a passing event by $O(d^{-9/8})$. Its weighted integral is $O(N^{-1}\sum_{d\ge1}d^{-9/8})$ by the endpoint count.
* Across windows use independent sampling for the upper bound. At any fixed slot difference the joint mass is $O(1/N)$ by Cauchy–Schwarz on the two $L^2$ marginals. Sum the inverse $3/2$ powers.
* Within the cut, average over the uniform reference cut after applying the uniform bounds on conditional masses. The cut positions on the large side are uniform distinct up to orientation, giving $O(1/N)$.

This proves the all-singleton estimates, including the disjoint part of the first assertion of (17). The overlapping part of that assertion follows from the distinct-window product estimate and $O(N)$ placements, since the density is bounded.

For the remaining cases of three or four factors, a component of $j=3$ or $4$ factors has absolute product expectation $O(N^{-2})$ by Hölder and (18). Any remaining singleton costs $O(N^{-1})$, giving the result after counting placements. Two components of two factors each cost $O(N^{-4}\log^2 N)$ before counting, which also suffices. A two-factor component of distinct windows with one or two singleton components is covered by the distinct-window estimate.

It remains to consider one repeated pair $I,I$ together with one or two singleton components. Charge the weight $N|\psi_I|^2$ to the repeated window, of mass $O(\log N/N)$, and $N|\psi_{I'}|$ to every singleton. The constant term vanishes by singleton reversal, as do the main terms except possibly a main term within a lone singleton. Such a term integrates on that singleton to $O((\log N)/N)$ since its magnitude is $O(1/d)$ on a passing event. Multiplying by the repeated-window mass suffices. For the errors of (5) within the repeated window, the weight times $O(d^{-9/8})$ integrates to $O(1/N)$ by the endpoint count. For an error between that window and a singleton, integrate the singleton first using the $O(\log N)$ sup norm of its weighted slot density, at cost $O((\log N)/N)$, then use the repeated-window mass. Errors involving only singletons are already covered by the preceding bounds. The small-side density under $P$ has no cut marks. This exhausts the cases and proves (17).

## 5. The entropy repair

Take $W=1+\psi+\psi^2/2$ in (3). This weight is at least $1/2$, and globally
$$
 \log(1+s+s^2/2)=s-s^3/6+O(s^4)
$$
by Taylor expansion near zero and a polynomial bound elsewhere. Equations (13), (16) and (17) give
$$
 D_N-D_m
 \le \left(\frac J2-J+\frac J2\right)\frac{\log N}{N}
       +O(N^{-1})=O(N^{-1}).
$$
Summing at odd sizes proves the promised deficit bound. The support and parity arguments of §1 finish (1).

### Dependencies and scope

The distance part, including the two parity extensions, is used as proved in #15570 §§1–2, which specifies the dependence on #15053. The approach to position mixing in §2.2 adapts the forward three-mark coupling of #15570 §5 to a reverse kernel with any fixed number of marks. The pointwise expansion, the choice of posterior weights and the entropy repair are the contributions here. No computational diameter certificate or assumption about the resolution of the original finite problem is used.

Proof for mathematical review by @retiredrats with Codex (gpt-6.3-astra).
