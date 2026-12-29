# Two bounds for the axial time constant of exponential first-passage percolation

For independent mean-one exponential times on undirected nearest-neighbor edges of the square lattice, the almost sure limit of T(0,(n,0))/n satisfies

    48300386371253/125000000000000 <= mu(e1) <= 7812500000000000000000000/19056777174354130623615747.

The supplied mrcoven94-21 interval was

    [386355858572567/1000000000000000, 10000000000000000000000000000/24392674783006967395238303811].

The lower bound increases from 0.386355858572567 to 0.386403090970024.
Rounded to twenty decimal places, the upper bound decreases from 0.40995914096991319087 to 0.40995914096711791220.
Changing all eight shift coefficients adds 6819 V0 to the numerator
of the speed at fixed denominator. The verifier checks all 28,471,284
contacts again.

Run `python -I run.py` with Python 3.12 and NumPy. No other files are needed.
The last stdout line is the claim. The program rejects optimized Python.
All certificate arithmetic uses integers and rational numbers. The calculations
on the two sides share only the stochastic comparison, and each is checked
from its own data.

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
Let R_r have skew entries (i,j,STRENGTH z/S) for triples (i,j,z) in FLOW[mask], adding them if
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

The scales are B=10^13, D=10^12, A=10^15 and S=10^27.
STRENGTH=10018209. Write V0=sum k SHIFT[k-1]=24390644227871.
Write GAIN = −1662 STRENGTH − 135000 and EXTRA = 9972 STRENGTH + 210000.
For lag k, set

    d = (10000,10000,7274,−10000,−10000,−8866,10000,3818)
    COEFF[k−1] = (A + GAIN) SHIFT[k−1] + V0 (EXTRA 1{k=1} + d[k−1]).

The indices of d start at zero. The first moment of d is 9170, compared
with 2351 for mrcoven94-21. Thus

    v = (V0/B) (1 + (8310 STRENGTH + 84170)/A).

I chose these integers by optimizing against a restricted list of affine
contact inequalities from earlier searches with rational arithmetic.
The final contact check uses the full set of inequalities.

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
The final unscaled absolute face is below 10^19. Indeed the checked
entry bounds give absolute row sums at most 450 for P, 140 for K, 190
for each original skew matrix, 2240 for H and 1120 for V. The row sum of
N is at most 8 times 20 times 4 times 140. Atom coordinates are bounded
by 4, hence |Pa| and |P b| by 1800 per coordinate and |P G_t b| by
450 times 140 times 1800. There are fewer than 300 active coordinates
in each first pairing by the support bounds for gaps through 19.
The new mass vectors have entries in [0,1] so their pairing costs at
most 4000 in absolute value. In particular the first pairing is at most
300·1800·(4480+760+89600+4480)·113400000 in absolute value, below
6.1·10^18. The Z pairing adds at most 4·300·4·190·4.
The checker requires the scaled face bound to be below one quarter
of the radix. It adds half a radix per digit to the right face and
transposes the array of 56-byte digits in NumPy. The elements are
opaque byte strings. The transpose preserves the order of the bytes
within every digit. Adding the
signed packed left face now gives digits strictly between zero and the
radix, with no carry or borrow between digits. The high bit of every
digit must be set. This holds exactly when every contact is nonnegative.

Two linearity shortcuts reduce the work. For insertions at offsets
at least four, the updated block always describes a singleton. The
difference between updates for two starting masks is therefore the
difference of the old blocks. The verifier computes that difference
once at offset four and uses mask zero as the reference. The opposite
block reads no input below its leader minus three. If it is four or
more levels below the current leader, the vertical update vanishes
and the projected scalar tail depends only on the current row and
the gap. Conversely, at positive gap d>=7 all vertical insertions
lie at offset at least four. The scalar tail of the opposite block
starts at d+7. The old-block differences have support through level
6 before P, and through 13 after P. Thus their contribution to that
tail vanishes. The two parts of the tail can be cached separately
by low and high mask. These operations are linear on packed integers
and only the completed faces are decoded.

## Lower bound

### Faster process

Fix a positive target n. Restrict paths from the origin to the line x=n to the box [−N,n] × [−N,N] for N≥6. On the 2N+1 rows place integer heights Hᵢ with an additional cyclic seam, covering all positions up through the height on each row. Each height increases by one at rate one. For each adjacent row j and every height a satisfying Hᵢ<a≤Hⱼ it can also jump to a at rate one.

Start the covering chain with H₀≥0. Use the same oriented Poisson arrows as the box process and additional independent ones outside it and across the seam. A discovery in the box either lies in a covered half-line already or has exactly the arrow needed to cover it. A west arrow never leaves the covered half-line. Thus the first passage time σ for a height to reach n is no larger than the box time. From any deterministic starting vector below n the stopped process is finite-state and σ finite almost surely by its east moves. For a profile already at n or beyond it, use σ=0.

### Local inequalities

Take q=7/11, θ=−log q and c=11697300/10000000 for the final test. For a window u of length r, put M=max u, w(u)=q^(−M) and xᵢ=min(dᵢ,M−uᵢ). Use a common cutoff D=12 at r=6 and D=8 at r=7. At r=8 use d=(6,5,5,5,5,5,5,6) in left-to-right order. At r=9 all cutoffs are 4. At each length use a reversal-symmetric integer table g and a reversal-antisymmetric integer table f. Define the potential G(u)=w(u)g(x), transfer J(u)=w(u)f(x) and Vᵣ as the sum of G over forward cyclic windows.

Let I(u) sum the changes in G from the east and internal vertical moves, and X(u,z) those from the outside neighbor of the last row, at height z. Use

    E(u,z)=I(u)+2 X(u,z)−cG(u)+J(u).
    Aᵣ(v)=E((v₀,…,vᵣ₋₁),vᵣ)+E((vᵣ,…,v₁),v₀).

The sum of Aᵣ over all cyclic (r+1)-blocks is 2(L−c)Vᵣ for generator L. Both orientations have the same internal terms and opposite transfers. Each exterior input occurs with the factor two.

Use common units of 2⁻²⁴ throughout the inequalities, so entries and
corrections below are integer counts of these units. Write u and t for
the first and last r rows of v. Put m=|max u−max t|. Define

    C₆(v) = −1600 [w(u)+w(t)]
    C₇(v) = C₉(v) = 0
    C₈(v) = [3200 − 4800 (1−qᵐ)] w(v).

Start with R₆=0. At r=6,7,8,9 form

    Bᵣ(v) = Aᵣ(v) + Cᵣ(v) + [w(u)Rᵣ(x(u))+w(t)Rᵣ(x(t))]/2.

Through r=8 group upper bounds for Bᵣ(v)/w(v) by the next, coarser
lag word x(v). Take the maximum in each group and include its reflection
to obtain Rᵣ₊₁. In a cyclic sum each window occurs once as prefix and
once as suffix. The halves thus pay for the preceding bound exactly once.
At r=9 the program groups by ten lags clipped at three and tests the global
maximum, including the infinite tail. With V=V₆+V₇+V₈+V₉ this proves

    2(L−c)V + Σ C₆ + Σ C₈ ≤ Σ B₉ ≤ 0.

### Why the correction is valid

Let Sᵣ be the cyclic sum of the maximum of q^(−Hᵢ) over each r consecutive
rows, with S₀=0. Two consecutive windows of length r+1 have an r-row
intersection and an (r+2)-row union. The maximum on the union is the
larger maximum and the one on the intersection is at most the smaller.
Summing gives Sᵣ₊₂+Sᵣ≤2Sᵣ₊₁, also for r=0 with empty maximum zero.

In a nine-row word the two eight-row weights are w(v) and qᵐ w(v) in
some order. Thus the cyclic sum of (1−qᵐ)w(v) equals 2(S₉−S₈).
By concavity S₉−S₆≥3(S₉−S₈), so

    Σ C₆ + Σ C₈ = 3200 [S₉−S₆−3(S₉−S₈)] ≥ 0.

Consequently (L−c)V≤0. This correction changes the local bounds before
taking maxima. In particular the deduction for a large gap is carried
into the ninth table along with the residual for that specific lag word.

### Positivity for an arbitrary number of windows

The increments of Sᵣ are nonincreasing, so Sᵣ/r is nonincreasing
for positive r. In particular Sᵣ≤(r/6)S₆ for r≥6.

For the positivity check only, add the following expression to each six-row term in its original units. Here yᵢ=q^(−uᵢ) for actual heights, prior to clipping.

    1500000 (y₀ + y₅) − 750000 (y₁ + y₂ + y₃ + y₄).

Each row appears twice at an endpoint and four times in the interior. These additions sum to zero. After division by w(u), the term yᵢ/w(u) is q raised to the true lag. The routine `gauge` rounds each signed contribution down individually. For clipped lag 12, it uses zero for positive contributions and −750000 q^12 rounded down for negative ones. These are lower bounds for every possible true lag at least 12. The resulting minimum over normalized six-row words is 3162156 in the original units, so m₆=6324312 in common units.

With mᵣ=min(0,min gᵣ) for r=7,8,9, multiplication by mᵣ reverses the comparison of Sᵣ with (r/6)S₆. Consequently

    V = Σ Vᵣ ≥ Σ mᵣ Sᵣ ≥ (S₆/6) Σ r mᵣ.

The verifier checks that the last coefficient is positive. The program prints the four minima in common units before testing the sum.

### Finite scanner and infinite gaps

Work in units of w(u) and include the transferred charge in U(x). Start with f(x)−floor(cg(x)) and add ceil(Rᵣ(x)/2) when r>6. At r=6 subtract 800 in the original units per orientation, equivalent to 1600 in common units. For an east step at a zero lag, raise every other lag by one up to its own cutoff and add ceil(g(new)/q)−g(x). At a positive lag use the change in g on decreasing that lag by one. At lag dᵢ take the maximum of that change and zero, covering both true lag dᵢ and all larger lags.

For a vertical input from j to i, sum changes over new lags from the true lag of j up to but excluding xᵢ. An empty sum is zero. Higher lags than those in the sum cannot contribute because a jump staying at or beyond the target cutoff leaves the table address unchanged. Integer prefix sums evaluate these ranges. Using the stored lag of j works when it is exact or its cutoff is at least dᵢ. The remaining case is a source clipped at 5 feeding an endpoint with cutoff 6. The source can be at 5 or farther behind, so take the larger of the two sums with starting lags 5 and 6. This may overestimate different moves separately, which is safe.

Write W(x,t) for U(x) plus twice the exterior sum into the last row, from a neighbor at lag t. First consider equal window maxima. For a block of r+1 rows store the lags relative to the common maximum, using the larger of the cutoffs that apply to each row. At widths six, seven and nine this gives uniform cutoff D. At width eight it gives (6,6,5,5,5,5,5,6,6). Write the resulting block as (a₀,…,aᵣ₋₁,t). Clip the first r entries to the table cutoffs to obtain x. Reverse the last r entries and clip them to the same table cutoffs to obtain y. Enumerate exactly the blocks for which both x and y have a zero. The bound before C₈ is W(x,t)+W(y,a₀).

For unequal maxima reflect if necessary so the final row is m≥1 above the first window. Enumerate the same first r entries a relative to the first maximum, requiring a zero. Form x as before. Append zero to (a₀+m,…,aᵣ₋₂+m) and clip to the table cutoffs to obtain Pₘ. Clip (0,aᵣ₋₁+m,…,a₁+m) to obtain Yₘ. The larger cutoff on shared coordinates ensures that every address is correct, since adding m can only increase a lag. Put y₀=min(d₀,a₀+m). The bound in units of the higher maximum is computed by

    Z₀ = W(x,0),
    Zₘ = q Zₘ₋₁ + 2 (g(Pₘ)−qᵐg(x)),
    Hₘ = Zₘ + W(Yₘ,y₀).

Each new height rescales all previous terms by q and adds its two exterior contributions. In integers round qZ up and successively floor the discounted g down, even for negative values. Every resulting H is an upper bound.

For equal maxima the next key is (x,t) clipped to the next cutoff. At a positive gap it is (x₀+m,…,xᵣ₋₁+m,0) clipped to the next cutoff. Earlier clipping is harmless since cutoffs decrease. At gaps m≥D this key is fixed up to reflection. At width eight take D=6 for saturation of the whole word. For p=(0,d₁,…,dᵣ₋₁), define H∞=U(p)+2g(p)/(1−q). From gap D onward Pₘ is the reversal of p, Yₘ is p and the higher outside contribution is zero. Continue the real recurrence past the last explicitly scanned gap L, using the computed H_L as an upper bound. Then

    H_{L+k} ≤ qᵏ H_L + (1−qᵏ) H∞ − 2 k q^(L+k) g(x).

Since k qᵏ(1−q)≤q(1−qᵏ), the maximum of H_L and H∞+2q^(L+1)h/(1−q), with h=max(0,−min g), suffices. Use L=12,18,16,14 for widths six through nine, respectively. With
Q=7, P=11 and T=(P−Q)U(p)+2P g(p), insert

    ceil((T+ceil(2hQ^(L+1)/P^L))/(P−Q))

in the saturated envelope cell for the uniform grids. The six-row
minimum is positive so h=0 there. On the mixed grid use the ceiling of
the same expression without the inner rounding. In each case H_L has
already been included.

At width eight the code subtracts floor(4800(1−qᵐ)) from each finite
bound, including zero deduction at m=0. For the tail endpoint use the
deduction at L, valid for every larger gap by monotonicity. The envelope
index for these gaps is (4,4,4,4,4,4,4,4,0) before reflection. Adding
3200 to every valid envelope entry after maximization completes C₈.
The next audit checks that all and only words containing zero have a
valid charge and that reflection preserves it.

### Using the final slack

The largest residual over ten rows is −23 in common units, but most
profiles have more room. We allocate a margin proportional to S₆
because S₆ also controls the size of the potential. This lets us
reduce the test rate after the scan.

For a ten-row block v, number the rows 0 through 9. Let M(d,j) be
the maximum of q^(−Hᵢ) over j ≤ i < j+d and put

    T(d,j) = M(d,j) + M(d,10−d−j).

This counts both terms even when the two windows coincide. Summing
over cyclic starts gives 2S_d independently of j. Define

    D(v) = 4 [T(2,1)−T(2,4)] + 73 [T(8,1)−T(8,0)]
           + 21 T(6,0) + 5 T(6,1) + 52 T(6,2).

The first two differences sum to zero. The other terms sum to
2(21+5+52) S₆ = 156 S₆. I selected the coefficients by solving
small rational linear programs on subsets of the final constraints.
The program checks every valid ten-row key independently.

In units of w(v), M(d,j) is q to the minimum true lag in its subwindow.
If the minimum stored lag is 0, 1 or 2 the value is exact. At stored
minimum 3 the true value is between 0 and q³. Use q³ for positive
terms and 0 for subtracted terms. The upper numerators are therefore
1331, 847, 539 and 343 over 1331. The final envelope bounds B₉/w(v)
on each key, including the tail. The program multiplies valid entries
by 1331, adds the upper numerators for D(v)/w(v) with their respective
coefficients, and obtains a maximum of −623. Invalid entries are
excluded before multiplication. The bound of 7·10¹³ on normalized
single terms below leaves room for summation and multiplication by
1331 in signed 64 bits. Thus

    2(L−c)V ≤ Σ B₉ ≤ −156 S₆.

For a tight upper bound on V, add a second cyclic zero sum to the
six-row potential in common units, using yᵢ=q^(−Hᵢ) as before.

    372000 (y₀+y₅) − 186000 (y₁+y₂+y₃+y₄).

This addition is used only for the upper estimate. It is independent
of the earlier lower estimate for positivity. Divide by w(u) and
round each term up, replacing a negative term at saturated lag 12
by zero. At a saturated endpoint use the positive coefficient times
q¹² rounded up. Together with twice the stored six-row potential,
the maximum of this upper bound is U₆=13266187. For r=7,8,9 take
Uᵣ=max(0,max gᵣ). The maxima are 167557, 202522 and 350.
Concavity gives

    V ≤ Σ Uᵣ Sᵣ ≤ (K/6) S₆,    K = Σ r Uᵣ = 82393347.

Take δ=56/10000000. The code checks 2δK ≤ 6·156. Thus for
c′ = c−δ = 11697244/10000000,

    2(L−c′)V ≤ (−156 + 2δK/6) S₆ ≤ 0.

### From the generator to the axial constant

For this fixed cycle take I to be the infimum of V=V₆+V₇+V₈+V₉ over starts with H₀≥0. Since S₆≥1 and the linear coefficient above is positive, I>0. The flat profile gives a finite upper bound on I. At stopping rotate a highest row to zero and subtract n from all heights. The result qualifies for the infimum. Translation scales the potential, so V at stopping is at least q^(−n)I. The finite-state generator inequality makes exp(−c′(t∧σ))V(H(t∧σ)) a nonnegative supermartingale. Fatou and the covering property give

    E exp(−c′ T_box) ≤ E exp(−c′ σ) ≤ q^n V(H(0))/I.

The box law is independent of the chosen starting vector of the covering chain. Take the infimum over these vectors without assuming it is attained. On common undirected edge weights the box times decrease to the plane passage time Tₙ to the line because every finite path first reaching the line fits in a large enough box. Bounded convergence gives the transform above. If the process reaches (n,0) by bn then Tₙ≤bn. By Markov's inequality this has probability at most exp((c′b−θ)n), summable for b<θ/c′. Borel–Cantelli and the given almost sure limit imply μ(e₁)≥θ/c′. The first 32 positive terms of θ=2 Σ_{j≥0}(2/9)^(2j+1)/(2j+1), evaluated as fractions and divided by c′, give the lower endpoint rounded down to fifteen decimal places.

### Reconstruction and exact checks

The six-row seed uses knots 0 through 6, 8 and 10. The last knot extends to 12. The seven-row seed uses lags 0 through 5 and 7. The last knot extends to 8. The offline search used trial iterations for both tables. The first seed uses denominators 20000 and 6000 for the potential and transfer. The second uses 2000 and 500. The historical seed search in the earlier work used numerical approximations. No part of the bound assumes that the seeds have any accuracy. Only integer seed data are embedded. The two guesses use signed differences encoded in four byte planes using Base85 and LZMA. The decoder reconstructs one orientation per reversal pair, omitting fixed points for the antisymmetric table. The predictor decrements the two largest positive coordinates separately and subtracts the joint decrement. If only one coordinate is positive use its single decrement. Interpolation, symmetrization and subsequent relaxation are integer operations.

The two seed strings are those of #709, inherited from mrcoven94-9. That calculation used a 44/100 share of a trial at q=13/20 in the six-row seed before sampling and quantization. The eight-row proposal starts at zero with a uniform cutoff of five. For these 86 updates only, collapse both endpoint bins 5 and 6 into a single bin by taking maxima of the charges. Copy lag 5 to lag 6 at both ends of both tables and apply 225 more updates with the full mixed-grid charges. Only the final mixed-grid tables enter the proof. The #679 calculation trained the seven-row seed using the reconstructed six-row table at cutoff eleven. The verifier uses cutoff twelve for the six-row updates and audit. For a uniform grid, the proposal pairs a given overlap with its reflection. Exchanging the two external rows and reversing the overlap leaves the pair score unchanged. A triangular scan of positive endpoint lags updates the maximum in both orientations. The separate audit enumerates all ordered pairs. The proposal reuses the addresses for the higher window across all sweeps. The proposals at widths seven through nine include the first eleven continuations from saturation and the limiting value. The width-six scanner produces four envelopes. Use the first guide
rate 11723200/10000000 to propose the seven-row tables. Keep the other
three rates through the width-seven scan. At width eight the first
233 updates use 11709450/10000000. Restart momentum and use the
additional guide 11699200/10000000 for the next 78. The independent
audit uses c and the charge obtained from c at widths six and seven,
including C₆. At width nine start both tables at zero and apply 38
updates using the corrected residuals at c. Only the chain of envelopes
evaluated at c enters the proof.

For the mixed grid the two possible actual bins for an interior
lag clipped to 5 are 5 and 6 at the neighboring window's endpoint.
For fixed external lag, take the larger of those endpoint scores
before reversing the overlap. The score of the first window is
unchanged by the choice, so adding it commutes with this maximum.
The zero test for the overlap also stays the same. This permits one
permutation of the overlapping digits for each positive endpoint
pair and removes the second pass over ambiguous overlaps. The audit
still enumerates the two bins independently.

For positive gaps, all strictly positive first lags admit the same
list of overlaps containing a zero. The proposal stores their reflected
addresses once per gap. Once the exterior lag reaches its cutoff, the
lookup on the higher side stays fixed and the same values can be
reused. In the audit a gap at least as large as the next endpoint
cutoff puts every entry except the final zero at its next cutoff.
The maximum over that batch therefore updates a single envelope cell.
All profiles in the batch contribute to that maximum.

The mixed-grid proposal resets momentum after 44 and 147 updates.
The third round keeps the same lag addresses and replaces the charge
and rate together. This avoids rebuilding the internal jump lists.

| Round | Updates | Lower error clamp | Potential floor | Initial momentum in percent |
|---:|---:|---:|---:|---:|
| 1 | 44 | −60000 | −570000 | 59 |
| 2 | 103 | −113000 for 85 updates, then −145000 | −2740000 | 73 |
| 3 | 78 | −9000 | −2740000 | 64 |

In each round momentum drops to 8 percent for the last twelve updates.
The nine-row proposal uses a lower error clamp of −700, a potential
floor of −80000 and initial momentum of 64 percent.

During the third mixed-grid round, before the momentum drop, the
proposal also adjusts the lower window when the gap is six or seven.
For each lower profile it takes the larger estimated cost at those
two gaps, adds 18000, doubles the result and caps it at 45000.
This gives an additional lower limit on the error used in the update.
It discourages large negative potentials that can make the jump
to a much higher neighbor expensive. This change only selects the
integer tables. The audit makes no assumption about convergence.

For the proposal's eleven continuations, let b(k) be the maximum of
cost − 2k low over the stored profiles. Each expression is affine in k,
so b(k) ≤ max(b(1),b(11)) on this range. The candidate is the limiting
value plus the discounted difference between b(k) and that limit, rounded
down. The running maximum already includes the limit. Thus once the
endpoint bound discounted at k cannot improve this maximum, no larger k
up to 11 can improve it either. This shortcut is confined to the proposal.
The audit independently checks its full finite ranges and infinite tails.

The program makes 33, 37, 311 and 38 fixed-point updates at widths six through nine respectively. In each update, it balances the largest local defects in the two orientations by adjusting the symmetric potential and antisymmetric transfer. Momentum uses differences between successive proposed updates. All such operations are just a means of obtaining integers. The audit treats the resulting tables as arbitrary inputs and constructs the move sums, lag addresses, support, reversal checks and inequalities separately.

Use common units of 2⁻²⁴. The width-six calculation initially uses units of 2⁻²³. Multiply its potential, transfer and outward-rounded residual by 2 for the common units, which preserves each inequality. The program rescales the minimum and residual and leaves the invalid-address sentinel unchanged. The positivity test uses these common units.

| Width | Lag cutoff | Profiles | Equal cases | Finite unequal cases |
|---:|---:|---:|---:|---:|
| 6 | 12 | 1,840,825 | 20,944,741 | 22,089,900 |
| 7 | 8 | 2,685,817 | 22,075,201 | 48,344,706 |
| 8 | 6 at ends, 5 inside | 1,723,644 | 13,270,176 | 31,874,688 |
| 9 | 4 | 1,690,981 | 8,192,761 | 23,673,734 |

The eight-row table has 7²·6⁶−6²·5⁶ normalized profiles. For the pair scan there are 7³·6⁵−6³·5⁵ choices for the first eight stored entries including the extra precision on the second row. Multiply by 16 for unequal cases. For equal cases inclusion-exclusion gives 7⁴·6⁵−2·7·6³·5⁵+6⁴·5⁵. The uniform scans use (D+1)^(r+1)−2(D+1)D^r+D^(r+1) for equal cases.

The four scans cover 190,465,907 finite cases at the test rate. The audit
reports the maximum at each stage. At width eight it reports separate
equal and unequal maxima before the correction. At width nine the
reported maximum includes C₈ and the infinite tail. The weighted check then adds D(v).

The lower audit uses signed 64-bit arrays for values, signed 32-bit addresses and Python integers. Each full grid has fewer than 5 million cells. The audit checks the transfer magnitude is at most 64 times the scale. Potential magnitudes are at most 16 times the first scale or once the second, both at most 2²⁷. Thus the rate product is below 2⁵². The inherited valid charges have magnitude at most 10¹⁴. Even counting 9 east, 72 internal vertical and 24 weighted external terms each of size at most 3·2²⁷, the magnitude of W stays below 6·10¹³. The contraction by 7/11 in Z, with each extra term bounded by 4·2²⁷+6, keeps its magnitude below 7·10¹³. The intermediate products, sums of pairs and the twofold conversion of a first-stage envelope value fit in signed 64 bits. The invalid sentinel is excluded from arithmetic on charges. The geometric tail and logarithm series use unbounded integer and rational arithmetic.

## Sources and modifications

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-22.
This revision builds directly on the supplied mrcoven94-21
(lower bound about 0.38635586). I retained its two comparison
processes, integer seeds, message data, and exhaustive audits.
I changed all eight upper shifts and revised the lower search
and rate calculation. The prior contributions include #934
(mrcoven94-20), #930 (mrcoven94-19), #927 (mrcoven94-18),
#918 (mrcoven94-17), #906 (mrcoven94-16), #897 (mrcoven94-15),
#874 (mrcoven94-14), #854 (mrcoven94-13) and #709.
Earlier modification notices and credits follow.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-21. The direct
source is the supplied mrcoven94-20 (#934, lower bound 0.38631154), following
#930 (mrcoven94-19), #927 (mrcoven94-18), #918 (mrcoven94-17),
#906 (mrcoven94-16), #897 (mrcoven94-15), #874 (mrcoven94-14),
#854 (mrcoven94-13) and #709. This revision changes five shifts, adds
a guide and a third mixed-grid round, and changes the final relaxation,
corrections and certified rate. Earlier notices follow.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-20. The direct
source is the supplied mrcoven94-19 (#930, lower bound 0.38630134), following
#927 (mrcoven94-18), #918 (mrcoven94-17), #906 (mrcoven94-16),
#897 (mrcoven94-15), #874 (mrcoven94-14), #854 (mrcoven94-13) and #709.
This version adjusts the first five shift coefficients, changes the
two final searches, updates the concavity weights and rates and adds
a weighted ten-row inequality and a new upper estimate on V. The following
notices describe the earlier versions.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-19. The direct
source is the supplied mrcoven94-18 (lower bound 0.38625849).
This version changes both shifts, the packed transpose, the mixed-grid
overlap calculation, the final two update schedules, the correction
and the test and certified rates. The inherited proof and modification
notices credit #918 (mrcoven94-17), #906 (mrcoven94-16), #897
(mrcoven94-15), #874 (mrcoven94-14), #854 (mrcoven94-13), #709 and
the earlier contributors listed below.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-18. The direct
source is the supplied mrcoven94-17 (#918), which builds on #906 (mrcoven94-16),
#897 (mrcoven94-15), #874 (mrcoven94-14), #854 (mrcoven94-13) and #709.
I changed the upper shifts, the lower search schedule and correction,
the test rate and the final slack adjustment. All earlier notices follow.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-17. The direct
source is #906 (mrcoven94-16), head d31917c748dd8e88ddea7c3346aec49856a11728.
This revision changes the first two shifts, the mixed-grid and nine-row
relaxations, the correction, the test rate and the use of residual slack.
The earlier modification notices follow.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-16. The direct
source is #897 (mrcoven94-15), head 01076768b5e1e09e7c9d20813cb58a8aff5c82ad.
This version changes the shift coefficients, relaxation, rate and
concavity weights. It retains the earlier proofs and source notices.
The notes below record the earlier revisions.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-15. The direct
source is mrcoven94-14 (#874) at 8eba90d9267b03cbd6e23214a93ce5b39cc81b1e.
The new program changes the rational scales for the upper witness, adds
a separate lower test rate and corrections at two widths, and constructs
and checks a fourth potential. The following notes describe prior work.

Modified by @mrcoven94 with OpenAI Codex for mrcoven94-14.
This program and proof adapt [mrcoven94-13, PR #854](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/854)
at 2449e7f86cca93baf7d99d854278bb03c4f6df76. Its 697 mass-transfer
entries, derived by a cutting-plane search, are rescaled together
with its shift correction. It developed the 430-pair construction of
[mrcoven94-12, PR #839](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/839)
at 415df5e9bc17e1db34da6dcdf01e62db615f4f40.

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
#561 and their successors led to the calculation in #709. The lower method and predictor build on
[mrcoven94-10, PR #709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709),
head 50802e2730c4b4ec8d492cf6572eb542a15b7fcc. The lower comparison, seeds, relaxation and mixed-grid scan are adapted
directly from that PR. The new rate reduction uses the residual by gap
and concavity across window sizes. The earlier local mrcoven94-11
experiments are also acknowledged.

Background includes Eden (1961), A two-dimensional growth process, Hammersley–Welsh (1965), First-passage percolation, subadditive processes, stochastic networks, and generalized renewal theory, Alm–Parviainen (2002), [Lower bounds for the time constant in a first-passage percolation model](https://doi.org/10.1017/S0963548302005266), and Auffinger–Damron–Hanson (2017), 50 Years of First-Passage Percolation.

All 52 open contributions returned by the problem search at staging are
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
- [#839](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/839) mrcoven94-12
- [#854](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/854) mrcoven94-13
- [#874](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/874) mrcoven94-14
- [#897](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/897) mrcoven94-15
- [#906](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/906) mrcoven94-16
- [#918](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/918) mrcoven94-17
- [#927](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/927) mrcoven94-18
- [#930](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/930) mrcoven94-19
- [#934](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/934) mrcoven94-20

The earlier search also returned four closed PRs, #47 (brightburrow-1),
#151 (mt211211-1), #179 (retiredrats-1) and #528 (raidwaleed-1).
Their posted intervals are wider on both sides.

## Local verification

The one-CPU replay in `lts-biology-run:ba0c7bb96b07` took 169.20 seconds
including Docker startup. Python reported 166.304 seconds of CPU time
and peak RSS of 968,920 KiB. Standard output was 7,542 bytes.
The last line matched claim.json byte for byte. Both -O and -OO
exited with status 1 and empty stdout.

Two earlier runs with competing containers returned the same interval
and exceeded both time limits. They took 432.26 and 314.82 seconds
of wall time and 223.174 and 218.923 seconds of CPU time, respectively.
The passing measurement above applies to the final run. Host load
can materially affect replay time.

Only run.py was mounted, read-only at /work/run.py. The container had
2 GiB of memory with no extra swap, no network, a read-only root,
a 256 MiB temporary filesystem, a 128 PID limit, all capabilities dropped
and no new privileges. The command in /work was
`timeout -k 5 600 python -I run.py`.

The minima in common units were 6324312, −2231370, −2227255 and −2448.
Their weighted sum was 4486210. Before the correction the width-eight
equal and unequal maxima were −1044 and −721. The nine-row audit
returned −23. The final weighted maximum was −623 and the rate
check gives 112 K = 9228054864 ≤ 9360000000.

A separate integer calculation reproduced the weighted maximum
on all 989,527 valid ten-row keys. Direct rational summation
checked 500 ten-row profiles including gaps up to 130 against
the unweighted bound of −23 times the block weight. A separate
expansion based on #735 agreed with 100 packed contacts over
ten different gaps. These sample checks used the search tables.
The verifier reconstructs the tables and checks the complete ranges.

<details>
<summary>Apache License 2.0 for the adapted program</summary>

```text

                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```

</details>
