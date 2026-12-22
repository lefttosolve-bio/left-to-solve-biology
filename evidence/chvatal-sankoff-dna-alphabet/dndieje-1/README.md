# Separate row bounds for four-letter LCS

This experiment refines [tanaeem-moosa #1238](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1238).
The lifted graph is due to darbybailey-3 (desk #13171), with continuation
contexts from mkahugu #1171, exchange-compatible tie probabilities from
Smart-turtle #1083 and the profile construction of mrcoven94 #634 and
predecessors. The original prices, graph and tie rules are held fixed here.
The new test keeps separate strict rational row bounds for singles and
matches. It also uses extra power iterations and combines equal prices in
the proposal only. The final pass reconstructs both sums independently.

## What the row bounds prove

Let D be 10^9, b the 15 prices NEW divided by 10^8, and T the rational
tilt. Each single has price b times a tie charge depending on whether
the next forward step is single (S) or match (M). A match has price
T times the product of its two b values. Each integer edge weight is
the ceiling of D times that price. The script checks these ceilings
against exact fractions. With destination potentials u,w for S,M,
sum the two weighted contributions at each outgoing edge and group by
the current operation. Denote the resulting row sums by s and m.

For each positive u the checker bounds s/u strictly by RS, and similarly
m/w by RM. Zero components require a zero sum. Every real state has
u+w positive. In each batch, only ratios with maximum integer part q
can attain the maximum. On those rows the remainder s-q*u lies in
[0,u). Multiplying by 10^9 fits int64 because u <= 2^31-1. Round the
fractional part strictly up to the next billionth. The sums themselves
fit by the checked bound 12 max(weight) (2^31-1) < 2^63.

Set hS=D/RS, hM=D/RM, c=hS b and A=T hM/hS². This multiplies every
single price by hS and every match price by hM, so the two weighted
row sums with real prices are at most rho u and rho w for some rho<1.
The code checks 4 max(c)<=1 and A>1. A common cap would force both
scales down to the smaller one. Separate scales retain both margins.

## Why these paths cover the inputs

Prefix both independent uniform words by 00. This adds two to their
LCS by the common-prefix rule. Backtrack the exact prefix scores to
(2,2), choosing a score-preserving single deletion whenever possible.
Otherwise the last letters agree and the diagonal loses one point.
There are exactly L_n such matches. At a padding boundary the opposite
arm can always be shortened until the anchor is reached.

At ties, use the three newest letters on each arm (an extra virtual
zero where needed), proposed deletion arm first. The equality pattern
indexes Q6_S or Q6_M according to the last backward operation. Use M
initially. The complementary probabilities under arm exchange are
checked on all 4096 words, so each input carries unit mass. Read the
history forward, trimming all singles after the last match. Each
retained single has a known successor type. For a fixed retained history
the omitted backward prefixes have total probability at most one since
they stop upon the first match or at the anchor.

The graph stores positions newest first on each arm. At score k put
S_0=k and subtract each stored drop bit in turn. S_(r+1) lower-bounds
the score just before stored position r against the opposite prefix.
At the anchor the two drops on each arm are both one. Crossing an
appended opposite letter a through depth d starts with T_d=S_d and uses

    T_r = max(S_r, T_(r+1), S_(r+1) + [letter_r = a]).

These are valid witnesses by ignoring a, ignoring intervening positions,
or matching a. The successive differences remain bits. For a single,
a gain contradicts preservation of k. Otherwise prepend a zero drop
to the growing arm and update the crossed arm. A zero newest crossed
drop proves the alternative deletion also preserves k, so the tie charge
is valid. Charge one for undetected ties. If the combined initial
zero-drop runs cover all letters, any later proposed forced match could
already match its letter on one side at score k, contradicting forcedness.
For a match, both off-diagonal crossings must have zero gain. Prepend
one on both arms and retain the crossed bounds by ignoring the added
same-side letter.

Old suffixes can be forgotten. Removing an internal position beyond
the latest two combines adjacent drops only when their sum is a bit,
leaving retained cumulative drops unchanged. The graph uses these
projections, common alphabet permutations and arm exchanges. Each
operation and letter keeps its own slot even for repeated destinations.
The lift tracks the physical third letters separately through the same
permutation and exchange, shifting the old second letter on each
appended arm. Thus projection cannot change a charged context. Starting
at the padded anchor, each retained history has a graph path with
charges at least its probability. Local crossing and projection checks,
the reachable lift and the integer inequalities are rebuilt on every run.

## From path weights to the constant

For any fixed remaining length, the sums of path weights starting
with S and M and ending in a match are bounded by rho K u and rho K w,
where K=1/((1-rho) min(u+w)) over real states. This follows by induction
using 1+rho K(u+w)<=K(u+w) to allow termination at a match. The root
weight is therefore bounded independently of length. From the anchor,
operation and letter slots determine the physical prefixes, tracking
swaps. For each omitted suffix of length b, summing its prices over
all completions costs at most (4 max c)^b<=1. The empty path also
obeys this bound. Summing over at most 2n+1 lengths and cancelling
uniform word probabilities gives E[A^L_n product(4c)] = O(n+1),
with one factor per input letter.

Jensen's inequality for log, followed by division by n and passage
to the limit, gives gamma_4 <= sum_r f_r log(1/(4c_r))/(128 log A).
Here f_r counts four-letter words of pattern r among 256 possibilities.
Each arm has n-3 interior contexts and only bounded padding effects.
The rational log bounds use 24 terms of 2 atanh(z) after power-of-two
reduction to [1,2], with z=(x-1)/(x+1) and tail at most
2 z^49/(49(1-z²)). The final quotient rounds strictly upwards.
Matching equal symbols at identical positions gives the lower bound 1/4.

## Claimed interval and reproduction

The certified claim is [1/4, 0.6726184]. In the initial one-core,
2 GiB Docker run with Python 3.12 and NumPy 2.2.6, the 13,088,530-state
lift and 56 proposal iterations completed in 468 seconds. The exact
verified row caps were RS = 500000223045258661/500000000 and
RM = 1000000071659593171/1000000000. The emitted endpoint was
1681545798987/2500000000000 = 0.6726183195948. The slightly looser
claimed endpoint leaves room for platform-dependent proposal rounding.

This improves both #1238 (0.6726194724) and the later independently
retuned [#1262](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1262)
(0.6726192557). This contribution uses #1238's original prices and
tie probabilities. It does not use #1262's retuned parameters.
All exact inequalities must be re-established on each replay.
Run with assertions enabled and only the repository's pinned dependencies
using tools/biology_run.sh. The expected runtime is under 600 seconds
on a comparable core. The computation improves an upper bound on the
four-letter Chvatal-Sankoff constant.

The official Docker replay on 22 December 2026 reproduced that exact
endpoint in 246 seconds. The repository's exact rational target check
also passed.
