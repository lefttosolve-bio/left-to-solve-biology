# Axial first-passage percolation with exponential edge times

For independent Exp(1) times on undirected nearest-neighbor edges of the
square lattice, the certified interval for the almost sure limit of
T(0,(n,0))/n is

    190007935497/500000000000 <= mu <= 25000000000000000000/60980195994378997037.

The new upper bound is approximately 0.40996916445307. Relative to #735
the speed certificate increases by the factor 100005880/100000000.
The extra transfer is a skew form on reconstructed probability masses.
It allows a change to all eight shift coefficients and a further increase
in the first one. The lower bound 0.380015870994 is an independent,
smaller replay of the window method. The separate #709 has a stronger
lower endpoint, 0.386000302100.

Run python -I run.py in Python 3.12. The proof below explains the analytic
reductions. All finite sign tests and endpoint calculations use exact
integers or fractions. No solver, input file or numerical tolerance is
needed. The program rejects optimized execution.

## Comparison with passage times

Give every directed nearest-neighbor edge an independent rate-one Poisson
process. In full growth, a ring from a reached site reaches its neighbor.
This has the undirected first-passage discovery law. When the first endpoint
of a bond is discovered, the waiting time on its outward arrow is an
independent Exp(1), and the timer becomes irrelevant once both ends are
reached. This is precisely revealing each undirected weight on first need.
Equivalently the two constructions have the same boundary rates, by
memorylessness. The total discovery rate with k sites is at most 4k,
so comparison with a linear birth chain rules out explosion.

### Upper bound by a retained subset

Keep consecutive nonempty rows. Each records its largest column h and a
subset of h-1,h-2,h-3. A set bit of the mask denotes a missing site. Start
with just the origin. Follow all rings out of recorded sites, inserting
the destination and dropping points more than three behind that row's
new maximum. A new row starts as a singleton. The retained sites remain
inside full growth by induction, including when a discarded point returns.
Write L for the sum of increments over these arrows, w for the number
of rows and X for the largest column. Then Lw <= 8.

We prove LF >= v and F <= X + C + 7 sqrt(w) with a fixed C. Stop at
the first X=n, at time T. To justify the drift argument, first also stop
at time t or after m retained arrow events, whichever comes first, giving
a stopping time U. Up to this stop only finitely many states are possible.
Dynkin's formula and Jensen's inequality give

    F(seed) + v E U <= E F(U) <= n + C + 7 sqrt(1 + 8 E U).

These inequalities bound E U uniformly. Nonexplosion and monotone convergence
give the same bound on E T (using the two outer expressions). Solving the
quadratic in sqrt(1+8 E T) gives E T <= n/v + O(sqrt(n)+1).
Also E w(T) <= 1+8 E T by Fatou. Select a front site uniformly at T.
Its vertical displacement has mean zero by reflection and finite absolute
mean since the rows include the starting row.

Reset to this singleton and repeat k times in all, using fresh future rings
by the strong Markov property. The displacements are iid. Their sum S_k
satisfies E|S_k|/k -> 0, for example by truncating each symmetrically at a
fixed magnitude, using the variance bound for the bounded part and then
letting the integrable tail tend to zero. The endpoint is reached by full
growth. Following fresh vertical arrows to (kn,0) costs E|S_k| more in mean.
Fatou and the almost sure axial limit in the problem give mu <= E T/n
as k tends to infinity. Let n tend to infinity to get mu <= 1/v.

### Messages and the potential

Levels are integer columns, with three real coordinates at each level.
Let e be constant (1,0,0), Pi projection onto coordinate zero, s_x the
step from zero to e at level x, and S_j f(t)=f(t-j). The blank is e.
An atom a(x,i) adds ETA[i] minus beta to the auxiliary coordinates of s_x
at level x, where beta is BIAS[1:] / D. A message is blank or a finite
convex combination of atoms. For scalar jump b and auxiliary entries y,z
at a level, its masses for the three labels (l,m) in ETA are

    b/3 + l (y + beta_1 b)/2 + m (z + beta_2 b)/6.

The columns of ETA have zero sum, are orthogonal, and have squared norms
2 and 6. Thus the masses sum to b and reconstruct the auxiliary pair.
For the two tails zero and e, nonnegativity suffices since jumps sum to one.

P is convolution with STEP[j+7]/D at lag j, -7 through 7. Its transposed
lags agree and its scalar law is centered by symmetry. K_r for row r is
the symmetric SITE[mask]/B block on KID translated by h, with scalar copy
above h+6 and zero elsewhere. Index 3t+c means level t and channel c.
Let G_r=K_r P. The routine cone proves G_r maps messages to mixtures.
Indeed P a(x,i) is zero below x-7 and equals Pe from x+7 up, since
extreme lags have no auxiliary entries. Its scalar jumps are checked
on their whole possible support. Relative to h=0 the mass test for G
needs only levels -3 through 7. Below these the result vanishes and above
them the scalar convolution passes through and the auxiliary pair vanishes.
On the relevant input levels [-3,7], x<=-10 agrees with the blank and
x>14 gives zero. The split test multiplies the recovery formula by 6D
in the units of its arguments. This proves closure by linearity.

For rows in order let f=G_1 ... G_w e and F=<Pe,s_0-f>, summing over
levels and channels. Differences here have finite support. Each atom
contributes x plus a bounded label offset. Above X+6 intermediate messages
have no auxiliary entries. From H=X+14 on, a further scalar update is
convolution by the centered scalar law. Thus the second moment of
(x-H)_+ under the masses increases by at most 49 per row, starting at
zero for the blank. Indeed only values at H and above affect this moment.
For x<=H each shifted positive part is at most 7, and for x>H use the
ordinary square and centering. Cauchy-Schwarz gives the required bound on F.
Also replacing f by Pi P f preserves F. This holds for s_0 by centering
and for the finite difference by symmetry and Pi Pe=e.

### A local drift inequality

For a row r put Delta_r(x)=K_r-K_after inserting column x, in absolute
coordinates. Let H_r sum these differences over its horizontal arrows,
and V_rt over arrows into r from its neighbor t. The exterior message
on either side is obtained from that side's rows with the nearest operator
outermost, or e for no rows. For exteriors a,b of r the F increment for
an insertion is <Pa,Delta_r(x) P b>. This follows by subtracting the two
products and moving the common prefix to the other side using symmetry.
All such transpositions have a finitely supported difference on one side.

Set U_k=S_{-k}-S_k, c_k=COEFF[k-1]/(A B), v=sum k c_k and
N_r=sum c_k [U_k,K_r], with [U,K]=UK-KU. The two skew matrices Y_r,Z_r
have upper entries Y[mask]/B and Z[mask]/B on the translated pairs YP,ZP
respectively, lower entries by skew symmetry and zeros elsewhere.

The new transfer uses the vector M_r(a) consisting of the scalar at h-7
followed by the recovered masses at relative levels -6 through HI, in
level then label order. The first entry collects all earlier thresholds
and also represents the blank. For an atom M is a unit vector or zero.
Let R_r have the skew entries (i,j,z/S) in FLOW[mask], adding them if
repeated. Define the face value

    E_r(a,b) = <Pa,(2 H_r + 4 Y_r - N_r) P b>
                 + 4 <a,Z_r b> + M_r(a)^T R_r M_r(b).

For neighboring r,t with exteriors a,b outside the pair, take the contact

    L_rt(a,b) = E_r(a,G_t b) + 4 <Pa,V_rt P G_t b>,
    contact = L_rt(a,b) + L_tr(b,a).

At each end include a virtual singleton 40 columns below the end leader
in column coordinate, with blank beyond. In the real row's face the
virtual message is blank wherever read, and incoming arrows from the
virtual row have no effect. In the virtual face, all terms except arrivals
from the real row vanish by separation of supports. Each such arrival
replaces the virtual row by a singleton at the arrival column, exactly
accounting for a birth. To see the old value is correct, a virtual row m
outside real row t satisfies K_t P K_m=K_t P Pi and K_m P K_t=Pi P K_t.
This follows from the lag bound and scalar tail. Appending m on the right
therefore leaves the old message unchanged, and prepending it on the left
preserves F by the padding identity above. The same argument works for
one real row. Each outer contact is evaluated separately.

In the sum of contacts each row contributes two opposite faces. All three
skew terms cancel by reversal, horizontal increments count four times and
each vertical increment counts four times. For J(a,b)=sum c_k <Pa,U_k b>,
commuting U_k with P and using symmetry yields

    <Pa,N_r P b> = J(a,G_r b) - J(G_r a,b).

Here U_k b is finitely supported and N_r symmetric. Summing in row order
telescopes from J(e,f)=2v to J(reversed profile message,e)=0. Indeed
<Pe,U_k f>=2k by shifting the scalar step, with the finite difference
summing to zero against constant Pe. The two faces double this subtraction.
Thus the sum is 4(LF-v), so nonnegative contacts suffice.

### Exhaustion of the contacts

By bilinearity it suffices to use atoms and blanks. Translate the lower
leader to 0 and the higher to d>=0, interchanging rows and exteriors
together. All coordinate supports below apply to both matrix indices.
Relative to its leader H_r uses [-3,7], Y_r and Z_r use [-4,8], M_r
uses [-7,HI] and N_r uses [-11,14]. The last assertion follows because
each shift commutes with the constant zero and projection tails away from
the block. A difference for insertion x uses [h-3,max(x,h)+6].

Gaps d>=19 give the same contact at fixed absolute exterior messages and
fixed high row, irrespective of the low row position and mask. Write l,t
for low and high. G_t vanishes below h_t-3 and P G_t below h_t-10.
Thus the low H,Y,Z and mass terms vanish against the high side.
On the high side G_l equals Pi P on levels >=h_t-11, enough for all
noncommutator terms including the mass term. No low arrival changes t,
and each high arrival into l replaces l by a singleton independent of l.
In the vertical term K_l acts as Pi on P G_t. For the remaining terms
combine the two commutators first, using symmetry of each commutator,

    [U,K_l] P K_t + K_l P [U,K_t] = [U,K_l P K_t] = [U,Pi P K_t].

Indeed P K_t is supported from h_t-10 up. These are operator identities
with finite differences, so no infinite tail is subtracted in a pairing.
This proves reduction to d=19 with one low mask. At d=0 symmetry suffices
to order the two masks.

For a face with its own leader at 0 and opposite leader at signed gap j,
write it as <u,G_other b>. Before the mass term the vector u is

    P (2 H + 4 V - 4 Y - N) P a - 4 Z a.

The mass term adds M^T R^T M(a) where M denotes the linear map above.
This vector is supported in [-18,max(21,j+13)]. The input a is needed
only within the same bounds. Relative to the other row, K_other reads
the block and scalar levels 7 through 21+max(0,-j) at most. Transposing
through P then needs b only at [-10,28+max(0,-j)] relative to that row.
Combining both faces, the atom thresholds relative to the low and high
leaders therefore range over [-18,28+d] and [-18,28]. Earlier thresholds
match the blank (at -18 the extreme auxiliary columns vanish), later
thresholds give zero. For b in a single face -10 already gives the blank.
The verifier checks 28,471,284 pairs of labeled thresholds.

### Integer representation

All candidate arrays are integers. The rational scales in this proof
are exact. Packed integers encode a linear combination of the exterior
atoms a, one power of 2^448 per atom in level then label order, starting
at -18. Function atom supplies D a and p supplies D^2 P a. No products
of two packed inputs are taken. The convolution routine scatters by the
transpose stencil, equal to P after dividing by D. The vector routine
returns 6 A B^2 D^3 times u. In particular delta uses B D^2, the shift
numerators use A B, and scatter applies 6D times the recovered-mass
functional to the second argument. The vector tag for the first argument
uses 36 atoms for the aggregate and one per subsequent entry.
The block and scalar tail then apply B K_other, followed by D P.
A descending scalar sum and two auxiliary coordinates implement the
pairing with D b. Each face now has scale 6 A B^3 D^5.

For clarity, no size restriction on intermediate coefficients is needed.
The final unscaled absolute face is below 10^22. Indeed the checked
entry bounds give absolute row sums at most 450 for P, 140 for K, 190
for each original skew matrix, 2240 for H and 1120 for V. The row sum of
N is at most 8 times 20 times 4 times 140. Atom coordinates are bounded
by 4, hence |Pa| and |P b| by 1800 per coordinate and |P G_t b| by
450 times 140 times 1800. There are fewer than 300 active coordinates
in each first pairing by the support bounds for gaps through 19.
The new mass vectors have entries in [0,1] so their pairing costs at
most 4000 in absolute value. These bounds more than suffice.
The checker compares the scaled bound with half the radix. Adding half
a radix to every coefficient thus puts each in the unsigned digit range
without carry. The two packed orientations are decoded with opposite
indices and the sum of biased digits must be at least one radix.

## Lower bound by a covering process

Fix n>0 and restrict paths to the line x=n to the box [-N,n] by [-N,N],
N>=6, stopping on first reaching that line. On a cycle of the 2N+1 rows
cover everything up through an integer height H_i in row i, initially
with H_0>=0. Each height takes a unit east step at rate one. For each
neighbor j and every H_i<a<=H_j it jumps to a at rate one. These moves
are exactly the relevant Poisson arrows out of covered half-lines, with
extra arrows across the seam and beyond the box. A west arrow cannot
escape coverage. Induction on discoveries gives coverage of the box
growth until the first height reaches n, at time sigma no later than
the box passage time. Set sigma=0 if already there. Otherwise the stopped
chain has finitely many states for any given start, and east moves ensure
almost sure arrival.

### Window potentials

Write Q=5/8 and c=RATE/10^7. For each consecutive window u of r heights,
use M=max u, weight w(u)=Q^(-M), and clipped lags x_i=min(d,M-u_i).
The two choices (r,d) are (5,9) and (6,6). The integer arrays g and f
are symmetric and antisymmetric under reversal respectively. Each seed
stores signed little-endian 32-bit pairs for the lexicographically first
of a word and its reverse, in increasing order, only for words containing
zero. Base85 and LZMA are lossless. Let G(u)=w(u)g(x) and J(u)=w(u)f(x).
Write V_r for the sum of G over forward cyclic windows, V=V_5+V_6.

For a window followed by a height z let E(u,z) sum the increments of G
from east and internal vertical jumps, add twice the increments from z
into the last row, subtract cG and add J. For a block of r+1 rows add
this expression to the one obtained by reversing the entire block. Call
the result A_r. Summing over the cycle gives 2(L-c)V_r with L now the
covering generator. Both orientations include the internal moves, each
exterior move enters once with factor two, and the J terms cancel.

At width five the verifier builds a reversal-symmetric table transfer
bounding A_5 divided by the whole block's weight from above, indexed by
the block clipped at six. At width six add half the transfer times the
window weight to each E. Each six-row window occurs twice, so the sum
of the modified A_6 dominates 2(L-c)V. Every modified block is checked
nonpositive.

### Checking every jump and gap

In units of the window weight, W[x][t] bounds E for an outside height
at clipped lag t from the window maximum, at or below that maximum.
Subtract floor(cg) and round half the transfer up where used. A zero-lag
east step increments all other lags up to d, keeping its own lag zero,
and the new g is divided by Q and rounded up. At a positive lag decrease
it by one. At d take the maximum of that change and zero since the true
lag may exceed d. An internal vertical step changes the larger lag to
any lag from the smaller up to but excluding the larger, once per level.
Targets remaining at or beyond d give no change, so clipping is exact.
Use the same sum doubled for the outside input.

If the two overlapping maxima agree, enumerate x followed by t and
require the reversed suffix y also contains zero. Then the block bound
is W[x][t]+W[y][x_0]. If they differ, reflect so the last row exceeds
the first window maximum by k>=1. Let P_k be the first r-1 lags of x
increased by k and clipped, followed by zero. Let Y_k be zero followed
by the reversed last r-1 lags increased by k and clipped. The bound in
units of the higher maximum follows from

    z_0 = W[x][0],
    z_k = Q z_(k-1) + 2 (g(P_k) - Q^k g(x)),
    H_k = z_k + W[Y_k][min(d,x_0+k)].

Each increase rescales the low window and adds the two copies of its
new external arrival. Round the first product up and the discounted
g down recursively, also for negative g. The high window sees the low
outside lag increased by k. For transfer use the entire block's lags
clipped at six. All addresses are exact because increasing a lag cannot
undo clipping. The scanner takes maxima including both reflections.

At k>=d, Y_k is tip=(0,d,...,d), P_k its reversal and the high outside
lag is saturated. Continue the real recurrence after the explicit limit
L (9 or 18), starting from the computed upper bound. With
H_inf=W[tip][d]+2g(tip)/(1-Q) one obtains for j>=1

    H_(L+j) <= Q^j H_L + (1-Q^j) H_inf - 2 j Q^(L+j) g(x).

Since j Q^j <= Q(1-Q^j)/(1-Q) by a geometric sum, the maximum of H_L
and H_inf + 2 max(0,-min g) Q^(L+1)/(1-Q) suffices. At width five g is
positive and the key has saturated, so insert the ceiling of H_inf.
At width six check the second expression after clearing denominators.

### Positivity and the limit

Let S_r be the sum of w over windows of length r, S_0=0. For adjacent
windows the maximum of their two weights is the weight of their union,
and their intersection weight (zero for an empty intersection) is at
most the smaller. Summation gives S_(r+2)+S_r <= 2 S_(r+1), hence
S_6 <= (6/5) S_5 by decreasing successive differences.

For the positivity check add GAUGE times Q^(-H_i) at each endpoint of
every five-row window and subtract 2/3 as much at each interior row.
The additions sum to zero. After normalization each uses Q to the true
lag. At the cutoff use zero for the positive terms and the cutoff power
for the negative ones, rounding down everywhere. Thus first in lower()
gives V_5 >= first S_5. With m=min(0,min g at width six) we have
V >= (first + 6m/5) S_5, with the coefficient checked strictly positive.

On this fixed cycle let I be the infimum of V over starts with H_0>=0.
It is positive since S_5>=1 and finite by the flat start. At sigma,
rotation of a highest row to row zero and subtraction of n from all
heights show V >= Q^(-n) I. The generator inequality gives the
nonnegative stopped supermartingale exp(-c(t wedge sigma)) V(H(t wedge
sigma)). By Fatou and coverage,

    E exp(-c T_box) <= E exp(-c sigma) <= Q^n V(start)/I.

Take the infimum over starts, since the box law is fixed. On common
undirected weights the box times decrease to the plane time to the line
as every finite path truncated at first arrival fits eventually. Bounded
convergence gives the same transform bound Q^n there. Reaching (n,0)
by bn requires reaching the line by then, with probability at most
exp(cbn) Q^n. This is summable for b < log(8/5)/c. Borel-Cantelli and
the given limit imply mu >= log(8/5)/c. Integrating the positive geometric
series for 2/(1-t^2) from 0 to 3/13 gives log(8/5). The verifier keeps
the first 21 positive terms, divides by c and rounds down to 12 decimals.

## Search and attribution

This is mrcoven94-12 by @mrcoven94 with OpenAI Codex. Numerical search
used NumPy and SciPy with HiGHS to find a sparse skew array in the
recovered-mass coordinates. The two parts of the relative speed increment
are 3822/10^8 on the original shift vector and 2058/10^8 of the old speed
on the first shift. The final upper witness has 430 additional skew
pairs. The lower search adapted the integer potential iteration from
#709 and used a five-row table followed by a signed six-row correction.
Both searches were offline proposal steps. The checker reconstructs and
tests the rounded witnesses without assuming any optimizer result.

The main source is [s-d-h-2, PR #735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735),
head c479875505468193d0695607f0fe925fb046a0c0, and the associated
[mathematical supplement](https://github.com/s-d-h/axial-fpp-lean/tree/v1.0.0).
The bias, convolution, row blocks, original two skew arrays and starting
shifts are the numerical data of cedar.json from that work. The message
construction, cut cancellation, support argument and signed packing idea
are due to s-d-h. The new code uses separate packed orientations for the
two faces. The earlier Lean verification applies only to the earlier
witness. This submission gives a Python certificate with a mathematical
argument for human review.

The earlier restricted growth comparisons include #559 and #584.
For the lower bound, the window and transfer methods developed in #327,
#345, #366, #382, #383, #398, #411, #417, #419, #427, #451, #560,
#561 and their successors led to the calculation in #709. The present
checker implements a smaller two-width version using only the standard
library. The prior local mrcoven94-11 upper-bound experiments are also
acknowledged. No public mrcoven94-11 PR appeared in the repository search.

All 43 open contributions returned by the problem search at staging are
listed below, including the research note in #540. Listing a submission
does not attest to its correctness.

- [#195](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/195) bigdegenenergy-1
- [#203](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/203) Deldor14-1
- [#208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/208) TheBeems-1
- [#241](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/241) dr-jun-1
- [#279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279) green87945-1
- [#285](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/285) chambersmason-1
- [#327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327) woud420-8
- [#331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331) ururk-1
- [#334](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334) vick33-1
- [#339](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/339) woud420-9
- [#342](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342) ururk-3
- [#345](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/345) keiichisince1986-bot-1
- [#361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361) matthew-walters-1
- [#366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366) keiichisince1986-bot-2
- [#375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375) lucasfreund2-cmd-1
- [#382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382) TheBeems-2
- [#383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383) astandrik-1
- [#398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398) aaroncaoyiran258-2
- [#409](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/409) astandrik-2
- [#411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411) TheBeems-3
- [#417](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/417) astandrik-3
- [#419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419) mrcoven94-1
- [#427](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/427) astandrik-4
- [#450](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/450) astandrik-7
- [#451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451) astandrik-8
- [#491](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/491) xor2k-1
- [#540](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/540) j-a-martins-1
- [#559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559) astandrik-9
- [#560](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/560) astandrik-11
- [#561](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/561) bjquinn-2
- [#568](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/568) mrcoven94-2
- [#584](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/584) s-d-h-1
- [#596](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/596) andreasfp96-stack-1
- [#610](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/610) mrcoven94-3
- [#653](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/653) AlfredMelson-1
- [#660](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/660) mrcoven94-4
- [#670](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/670) mrcoven94-5
- [#676](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/676) mrcoven94-6
- [#679](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/679) mrcoven94-7
- [#687](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/687) mrcoven94-8
- [#698](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/698) mrcoven94-9
- [#709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709) mrcoven94-10
- [#735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735) s-d-h-2

## Local verification

The offline one-CPU Docker run on lts-biology-run:ba0c7bb96b07 with only
run.py mounted took 97.63 seconds including startup. The 89-byte output
matched claim.json byte for byte. Both -O and -OO exited with status 1.
A second run of the same file via a measurement wrapper inside the same
image took 130.49 seconds, with peak RSS 239492 KiB and cgroup memory
peak 240693248 bytes. Its output also matched. Wall time varies with load.

As a separate implementation check, 60 exact contact values at gaps
0, 1, 3, 6, 10 and 19 agreed with direct joint-matrix calculations using
the #735 program's original matrix expansion, the adjusted shift terms
and a separately evaluated mass transfer. The full verification uses the
packed calculation above.
