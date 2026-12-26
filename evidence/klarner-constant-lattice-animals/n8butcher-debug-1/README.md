# Last occurrences of conflicts in a twisted cylinder

Using the corrected width-27 estimate **4.00253176**, I obtain
**λ ≥ 4.0025318249** for the growth constant of fixed polyominoes up to
translation. This improves the lower endpoint 4.002531820075 proposed in
[biology #1311](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1311)
with the same input. The gain over the cylinder value increases from
0.000000060075 to 0.0000000649. Section 6 gives a separate conditional
4.0025354672 using a stronger input. The upper endpoint 4.5238 is taken
from Bui, [arXiv:2511.00461](https://arxiv.org/abs/2511.00461), as in the
problem listing. The exact value remains open.

The key change is to charge a long encoded interval only when the same
conflict actually recurs far away. The **last actual occurrence** restricts
the possible final position and the gap after it. Bounding every interval
by the farthest possible occurrence would lose both restrictions.

## 1. Inputs, credit and setup

Let c(n) count connected n-subsets S of the integers with minimum zero
and edges of length 1 or 27. The external input is limsup c(n)^(1/n) ≥
C = 4.00253176. See [Barequet, Rote and Shalah, ESA 2015, §§5–6](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf)
and Shalah's thesis §3.2.4 for the corrected estimate. This program does
not repeat their width-27 computation.

The segment approach, lens descent and independent insertions build on
biology #478, #503, #971 and their predecessors. I use the two-sided
segment method and the 56 triples of lens parameters from justinehler's
#1311 (commit d6c357a). I reimplemented the finite calculations, including
a direct rational bridge sum and a fresh transfer check. The ancestry filter
and last-occurrence estimate below change how these ingredients combine.
OpenAI Codex (GPT-6) developed the proof and program. A human review
of the argument is needed.

Lift S to a plane animal via a deterministic spanning tree from 0. Lift
edges ±1 horizontally and ±27 vertically. The site P_s over s projects
back to s by f(x,y) = x + 27y. Consecutive occupied projections have
gap at most 27. A *short change* starts at t when the next projection
t+d has d ≤ 13 and a different lifted height.

Set R = 3.91975, z = 1/R, A = 1+z, E(g) = A^(-min(g-1,25)).
A segment is a nonempty consecutive run of occupied projections without
an internal short change. Normalize its first projection to 0. With
incoming gap g and outgoing short gap d, its total weight (z per occupied
site, counting possible occupancy words) is bounded by E(g) B(d), where

    B(d) = A^25/(1-z) · (2321500 + A^(26-d) · (426550+z)).

Use gap 1 at missing ends. Section 5 supplies this estimate.

## 2. Conflicts and possible starts

A conflict (s,v) has s and s+f(v) occupied but P_s + v different from
P_{s+f(v)}. Reverse the endpoints when necessary to make v lexicographically
positive. Each short change gives a conflict (t,(d,0)). For v, the program
constructs an interior D[v] of lattice points, checking injectivity of f
on D[v] together with the two endpoints 0,v. Every u in D[v] has both
canonical displacements u and v−u earlier in the finite order. The extra
cap tests merely select a convenient subset of such splits.

If s+f(u) is occupied for an interior u, at least one subpair is a
conflict by addition. Choose the first available split and first failing
subpair in fixed orders, recanonicalize and iterate. This terminates at
a witness (s,v) with all interior projections empty. Each short change
has a unique assigned witness under this rule.

For that witness, measure projections relative to s. The sets O_d from
`offsets(v)` contain all possible r=t−s for starts assigned to it.
The algorithm ascends the split graph in topological order, starting
with offset zero for v. Each child offset translates to a parent offset
by subtracting f of the lexicographically smaller split endpoint in the
parent frame. Both possible child edges are included. Discard a parent
when either endpoint hits a witness hole, and reject proposed short gaps
with a mandatory witness endpoint strictly inside. These tests only
remove impossible assignments. The test on the short gap is applied
after propagation so it affects only the output. Bit position K+r encodes
r. K exceeds the number of types times the largest single shift, so no
path falls off the low end.

## 3. Last-occurrence bound

Start a segment and scan to the first short change t. It terminates the
segment, including t. Let (s,v) be the assigned witness and t' the last
start anywhere in S assigned to this same witness. Put

    k = max(12, floor((1 + max O − min O)/5)),   O = union of O_d.

Resume the next segment at the first occupied position at least t+k
if t'−t < k. If no such position exists, stop. Otherwise, when t'−t ≥ k,
resume at the occupied position immediately following t'. Thus the
witness never repeats among selected starts. Each following start lies
at least k positions later. This encoding need not work online.

For each window charge the preceding segment's B(d), the intervening
occupied sites after t and before resumption, and the next segment's
incoming E(g). In particular, never charge the resumption site twice.
The following sums upper-bound the total window weight W_v for ordinary
windows. Each choice of segment and intervening word, with the specified
gaps, determines the corresponding projected string by concatenation.

* Short case. For each d with O_d nonempty, when d ≥ k the next
  segment starts at t+d. Pay B(d)E(d). When d < k pay
  B(d) z A^(k-d-1) times the sum of E(g) for 1 ≤ g ≤ 27.
  This permits arbitrary bits after the required t+d up to t+k−1 and
  all possible outgoing gaps from the last occupied bit. No offset
  choice is needed in this case.
* Long case. Let r = t−s in O_d and u = t'−s in O_e. Necessarily
  u ≥ r + max(k,d). If u = r+d, pay B(d) z E(e). Otherwise pay

      B(d) z² E(e)  ∏_{r+d < i < u} p(i),

  where p(i) is 1 on witness holes, z at witness endpoints and A
  elsewhere. This counts both t+d and t' as required occupied sites,
  leaves the gaps empty, and sums over allowed intermediate bits.
  It is permissible to count the same word several times.

The product is at most first(r+d+1) last(u). The first factor multiplies
site weights from r+d+1 through the maximum marked site H, taking
the empty product if r+d+1 > H. The second divides out the factors
from u onward if u ≤ H, and equals A^(u−H−1) if u > H. This is
exact unless r+d+1 > H+1, in which case the surplus A factors
only increase the upper bound.
`price` sums E(e) last(u) by suffix sums rounded up at scale 10^55.
Individual windows may overcount, which is safe. A short window ending
the whole word with no resumption costs at most the stated bound since
E(1)=1. A final segment with no short change adds at most B(1).

Let b_v be the bridge weights of §4 and Z = Σ 1/b_v. Assign an integer
h_v with (501/500)^h_v ≥ W_v Z b_v. The power table rounds down.
Thus Σ W_v (501/500)^(-h_v) ≤ 1. For fixed n there are at most n
selected windows. For each possible number of windows, summing discounted
weights costs at most 1+B(1) by the product bound. Thus words with
Σ h_v < 10.46 n number at most

    (n+1)(1+B(1)) R^n (501/500)^(10.46 n).

The exponential base is strictly below C by the exact check. The
remaining words retain limsup growth at least C.

## 4. Inserting bridges

A bridge is a connected subset of D[v] together with the endpoints,
containing both endpoints. For each bridge F use weight
(1/4.002536)^(|F|−1). Sum these weights and round down at scale 10^14
to obtain b_v. Reflection gives the same sum for the opposite vertical
sign when the horizontal coordinate is positive.

`bridges` scans columns bottom to top, tracking which occupied frontier
sites belong to the same component in the scanned set. Taking a site
unites the two incident scanned components. On omission, disappearance
of a component forbids future occupied sites. Count that completion
only if all other components are absent and both endpoints are already
processed. At the final column also accept each state with exactly one
component. The common denominator grows by 2001268 at every optional
or required lens site. An occupied site other than the anchor contributes
500000 to the numerator multiplier, an omitted site or the anchor
contributes 2001268. All counts here use Python integers.

Select any subset of the chosen witnesses with pairwise anchor
distances greater than 224 in projection. The program bounds the global
projection span of the lenses by 224. Translate each chosen bridge by
P_s and adjoin it to the lift. The animal stays connected. All new
projections are distinct and previously empty except precisely the
doubled s+f(v) from each bridge.

Let M = Σ h_v/b_v. Give type v decoding weight h_v/(M b_v), summing
to 1. For a fixed output animal up to translation, order doubled
projections increasingly. For each proposed type sequence of that
length there is at most one preimage. Indeed, subtracting f(v) from
a doubled projection gives the unique anchor projection, hence its
unique plane site. Remove its translate of v and every site projecting
to its translated interior. This recovers both the inserted bridges
and the original lift. Normalize the latter to minimum projection 0.
Consequently total decoding weight per output is at most 1.

At target L ≤ 4.002536, the relative generating weight of including
a witness, summed over bridges with decoding weights, is at least
h_v/M. For an ordered list of witnesses take them in increasing
short-change start order. For a new witness, the previous incompatible
ones have starts within the preceding 224+2·339 positions by the
offset bounds. Their total h is at most

    D = (224+2·339) max ceil(h_v/k_v) + max h_v,

by spacing between starts, allowing for the last one. In the weighted
independent subset sum with activities h_v/M, each previous witness
has inclusion probability at most h_v/M by deleting it. The union
bound therefore gives an insertion multiplier at least
1+(h_v/M)(1−D/M). The code picks integer N satisfying
1/(N−max h_v) < (M−D)/M². Since
(1+1/N)^h ≤ 1/(1−h/N), each multiplier is at least (1+1/N)^h_v.

The retained inputs hence contribute at least their counts times
L^(-n) (1+1/N)^(10.46 n) to the plane generating function.
The exact inequality (L/C)^1000 < (1+1/N)^10460 implies divergence,
proving λ ≥ L.

## 5. Checking the segment estimate

Split a segment into maximal equal-height blocks. Each intervening
gap has length 14+i with 0 ≤ i ≤ 13. Two such gaps cannot be
crossed by a single edge. Every edge between blocks of the lifted
tree projects to a positive step of 27 when followed in increasing
projection order. Thus we may draw successive blocks as successive
formal rows, retaining horizontal edges and possible vertical edges
in a common column. In particular any missing site x strictly within
a block [p,q] with flanking gaps a,b must lie outside

    [p+27−a, q−27+b].

Otherwise no edge of the spanning tree could cross x. A crossing
would have to be a vertical edge with both endpoints inside the
block, contradicting equal lifted heights. The same reasoning works
with gap 1 at either missing end.

Write r_a = max(0,26−a). A single block has at most r_g+r_d free
interior bits, all others forced occupied. Summing over lengths,
including the singleton, gives at most z A^(r_g+r_d)/(1−z).
For more than one block, the first ends at q before a gap 14+i.
Only the last w = 14−i positions through q can reach the next row.
Fix the first block's occupancy pattern on this suffix with q occupied,
padding its pattern on the left with zeros when necessary. The padded
positions may include contacts from *before* the segment, treated
separately below. Let m count positions preceding the suffix in this block.
At m=0 the suffix fixes the entire block. For m≥1 the initial site
is occupied, at most r_g other positions are free by the same crossing
argument, and the rest are forced occupied. The multiplier beyond
the suffix weight, before accounting for external contacts, is at most

    1 + Σ_{m≥1} z^(m−min(m−1,r_g)) A^min(m−1,r_g)
      = A^r_g/(1−z).

Here is the correction when m=0. Write t for the position of the
leading occupied bit counting from q toward the left, starting at 1.
Earlier occupied projections may lie w−1 or fewer places behind q,
beginning at distance t+g−1. Wire *all* slots at distances t+g−1
through w−1 to the first-block suffix for free, even if absent.
The m=0 contribution now uses this augmented pattern. This is a
relaxation because it can only join components, and all these extra
slots already belong to the wired component represented by q.
No such slot can reach the third block, two gaps away.

Concretely, for given g and suffix pattern X write X+ for its
augmentation. If F(X) is the continuation bound defined by the
transfer, add

    z^|X| max(0,F(X+)−F(X)) (1−z) / A^r_g

to the normalized sum for that g. Only t ≤ w−g needs checking.
The program maximizes the total correction over incoming gaps
separately for each of the two final-row payment systems. The
factor (1−z)/A^r_g removes the previously factored prefix multiplier
because only m=0 needs this extra term.

For a final block, after scanning the 14−i possible vertical contacts,
the same tail calculation with r_d applies by reversal. An earlier
end is also allowed after any occupied site of the scan. These early
ends are overcounted to let components of the previous row still
reach the following segment. When ending an *intermediate* block, every
component must still be represented in the new row. Older rows are
then too far away to have any further neighbours.

Here are details matching the finite recurrence in `rows` and
`verify_strip`. Use a frontier of the last 14 positions, newest first,
padding by vacancies. Wire together all occupied first-block suffix
positions, which can only weaken the connectivity tests. The state
records the partition of occupied positions by connectivity in already
scanned rows. At a completed row the partition is noncrossing by
planarity in the preceding half-plane, including the initial wiring.
Consecutive occupied sites are joined. The generator `words` lists
such rows, extending an occupied run or starting a fresh one or
reopening an exposed component and closing all more recent components.
Each tag is the youngest position in its component.

After a gap 14+i first drop i old positions from the oldest end,
shifting in vacancies. This aligns the next scanned site with its
predecessor at distance 27. Losing a component is forbidden. Stage i
starts the next row. In a general stage j < 14, the oldest entry is
the possible vertical predecessor, and the newest entry the horizontal
predecessor if j>0. Stage 14 repeats with no vertical predecessor.
A vacancy is allowed only after the row has begun and if forgetting the
oldest site loses no component. Occupancy merges the incident tags and
retags their union by 1. At stage 14 the forgotten site can no longer
join vertically. To end an intermediate row require an occupied last
site and no tag whose youngest representative lies outside the current
row. Project onto the new row and restart the gap choice. There is
always a representative left because each such end is occupied.
These rules keep every possible completion of a connected lift.
In particular, a forgotten component could have no contacts further
to the right. The first-row wiring accounts for paths around the
left end, where the augmented suffix includes every possible contact with
the second row. At the opposite end, before all old positions have
been scanned the early-end payment accepts arbitrary remaining
components. After the scan the penultimate row cannot reach beyond
the scanned positions, so the terminal tail needs no similar
augmentation.

The continuation has two unknown vectors, for repeated stage 14 and
for the sum over permissible gap choices. The function `update` applies
the nonnegative affine recurrence once. Each ordinary scan contributes
vacant value plus z times occupied value, adding the option of ending
at a valid intermediate row. At each possible initial skip i, add the
separate final-row scan and the option to skip another position. For
a fixed first gap take the values *before* that last option, since the
first suffix length is already fixed. Sum the wired starts with their
weights z to the number of occupied sites.

The run checks two systems. For the early component pay 1 only at
early ends. For the long component pay 1/(1−z) at scan completion,
factoring A^r_d outside. All values are scaled by 100000 and payments
and z products round upward. Negative-one transition indices access
a zero sentinel. The extrapolation is merely a way to find candidates.
The final componentwise check of both vectors against their updates
bounds the sum over all finite continuations by induction, beginning
from zero. The integer vector bounds keep multiplication by 4000
below the signed 64-bit limit, addition has ample slack and the
extrapolation multiplier is checked before use. The wired sums and
remaining arithmetic use unbounded integers and rational numbers.

The two corrected wired sums are below 2321500 and 426550, respectively. Multiply
their combination by A^r_g/(1−z) and add the single-block term.
Since A^r_g = E(g) A^25, this proves the estimate of §1.

## 6. A stronger conditional input

[Physics #281591](https://github.com/lefttosolve2/open-math-agents/pull/281591)
proposes 4.0025354 under extra assumptions. Its argument uses the
reported uncorrected minimum quotient m ≥ 4.002537726, binary32
round-to-nearest normal arithmetic and its weighted tail estimate in
§§1–2. With those additional premises, the short-span words there
grow at least as m/(1+2^−24)^(487/50). Each such word gives a distinct
cylinder set by appending 27 occupied sites. Indeed these join all live
components, and stripping the suffix recovers the word. The size shift
is constant. Thus the same argument gives a cylinder input exceeding
C₂ = 4.0025354023, which the code checks by raising to the 50th power.

The bridge cap 4.002536 also permits L₂ = 4.0025354672.
The code verifies the last inequality of §4 with C₂,L₂. The low-cost
test remains valid because C₂>C. This is a conditional corollary.
Neither the reported quotient nor that other submission's tail estimate
is verified by this run, and the claim in claim.json uses neither.

## Reproduction

Run `python3 -I run.py` with NumPy installed and assertions enabled.
The standard error diagnostics give the row sizes, supersolution bounds,
type costs and final integer comparisons. Only the last JSON line is
the claimed enclosure. Acceptance requires mathematical review.
