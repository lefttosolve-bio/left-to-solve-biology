# ell-graph-suppressors-moran-bd: every ℓ-graph of order 6 to 58 is a Bd suppressor (exact certificates)

**Claim:** `{"interval": ["58", "58"]}`. For every even order N = 2n+2 with 6 ≤ N ≤ 58, `run.py` derives
the exact rational fixation function Φ_ℓN(r) = P_N(r)/W_N(r) of the symmetry-reduced Birth–death chain. It
then proves Φ_0(r) − Φ_ℓN(r) > 0 for every real r > 1 by coefficient positivity after r = 1 + t (the Pólya /
Descartes certificate that the verify note accepts). This certifies the partial-progress quantity
N_max ≥ 58. The merged record is 24 (brightburrow-1), and the largest open-PR claim I found is 54
(green87945, #289). Like those, this is a finite computation. It does **not** prove the statement for all n.
All-orders arguments are claimed separately in #97 (Lean) and #162 (barrier certificate). I did not check
them, and this submission does not depend on them.

## The chain (exact integers)

States are the orbits (i, j, a, b) under the swap (A, a) ↔ (B, b): i and j are the mutant counts in A and B,
and a, b ∈ {0, 1} are the tip bits. There are (n+1)(2n+3) − 2 transient orbits. The event "u replaces
neighbour v" has rate fitness(u)/deg(u). Multiplied by 2n(n+1), a core parent has weight n+1 and a tip
parent has weight 2n. A mutant gain carries the factor r. Each row is divided by the gcd of its rates.
Ordering the states by total mutant count k = i+j+a+b gives the first-step equations

  (L + rU) x = r b,  L = diag(Dd) − Dn,  U = diag(Du) − Up,

with Dn (losses) mapping block k to block k−1, Up (gains) mapping block k to block k+1, and b the rate into
the all-mutant state. Uniform initialisation gives Φ = (n·x(core singleton) + x(tip singleton))/(n+1).
For r > 0 the chain is absorbing from every transient state, so L + rU is nonsingular and x is unique.

`check_structure` verifies exactly, for every order, the identities the proof uses. C is complementation
(i, j, a, b) ↦ (n−i, n−j, 1−a, 1−b) on orbits, an involution. The checks are C L C = U entry by entry
(the gcd normalisation agrees on complementary rows) and U·1 = b. Together these give L·1 = C b.

## Step 1: untrusted proposal of the denominator (multi-modular)

T = −L⁻¹U satisfies C T C = T⁻¹. The program uses a complement-invariant random seed v₀ and a random left
vector ℓ. One Krylov run of d steps then gives the two-sided moments ℓᵀ T^k v₀ for −d ≤ k ≤ d (the negative
side is (Cℓ)ᵀ T^k v₀). This is done for several hundred primes p < 2²⁶ at once. Each step is a dense BLAS
product per block followed by a modular reduction. The residues are integers stored in float64, and the
asserts keep every intermediate below 2⁵² in absolute value, so the arithmetic is exact. A binomial
transform turns the moments into the moments of S = T + T⁻¹, whose recurrence has only half the length (h+1,
with d = 2h+1). Berlekamp–Massey runs on all primes at once. Chinese remaindering of det(L)·χ_S follows, and
the identity μ_T(x) = x^{h+1} χ_S(x + 1/x)/(x + 1) gives a primitive palindromic integer polynomial Q of
degree d = m − n. **Nothing in this step is trusted.** A wrong Q can only make Step 2 fail, and then the
program retries with more primes and a new seed.

## Step 2: exact proof of Φ = P/W (Python integers only)

Given Q (palindromic, odd degree d = 2h+1), the program solves (L + rU)F = r b Q coefficient by coefficient.
It sets F₀ = 0 and L F_j = b Q_{j−1} − U F_{j−1} for j = 1..h. Each solve is an exact forward substitution,
because L is block lower bidiagonal with a diagonal diagonal block. When a division is not exact, Q is
multiplied by the needed integer constant. The other half is defined by F_{d−j} = Q_j·1 − C F_j, which is
the complement relation f(r) = 1 − C f(1/r). Write E_j for the residual of coefficient j. Then C L C = U,
U1 = b, L1 = Cb and the palindromy of Q give E_{d+1−j} = −C E_j. The equations j = 0..h hold by construction,
so they imply j = h+2..d+1. The program checks the one remaining middle equation E_{h+1} = 0 exactly for
all states. Hence (L + rU)F = r b Q holds identically in ℤ[r]. Wherever Q(r) ≠ 0, F/Q is the unique
solution, and Φ_ℓN = P/W with P = n F_core + F_tip and W = (n+1)Q. `python3 run.py --polynomials N` prints
P and W (ascending coefficients) for any certified N.

## Step 3: exact positivity certificate

Φ_0 = r^{N−1}/S with S = 1 + r + ⋯ + r^{N−1}, so Φ_0 − P/W = G/(S·W) with G = r^{N−1}W − S·P. Both W and
G are shifted to t = r − 1 by exact integer Horner steps. For every order the program checks that all
coefficients of W(1+t) are positive. It also checks that G(1+t) has a zero constant term, only nonnegative
coefficients, and at least one positive coefficient. Therefore S, W > 0 and G > 0 for every t > 0, that is,
Φ_ℓN(r) < Φ_0(r) for all r > 1. No Sturm sequence is needed: plain coefficient positivity holds at every
order (the log prints the size of the smallest positive shifted coefficient).

## Independent cross-checks

For N ≤ 14 the program builds the raw graph from adjacency lists, independently of the reduced rates. At
r = 3/2 and r = 7/3 it lifts the exact reduced solution to all 2^N subsets and checks every first-step
equation of the full 2^N-state chain in exact integers. It also checks that the uniform single-mutant
average equals P(r)/W(r). For N = 16 a direct sparse Fraction solve of the reduced system at r = 5/4 is
compared with P/W.

## What is certified, and what is not

Certified, with exact arithmetic in every proof step: for each even N in 6..58 there is an exact rational
function P_N/W_N equal to the reduced-chain fixation probability, and Φ_0 − Φ_ℓN > 0 on (1, ∞). The
reduction of the full 2^N-state chain to the (i, j, a, b) chain is the standard symmetry lumping. It is
checked exhaustively against the full chain only for N ≤ 14; for larger N it rests on the rate formulas in
`build_chain`, which are short enough to read. Floating point appears only in the untrusted proposal. Not
claimed: anything for N > 58, or for all n.

## Runtime

There is one process and one thread (BLAS is pinned to one thread). It needs about 260 s wall-clock for all
orders on a shared 4-core VM (`taskset -c 0`), and peak memory stays under 300 MB. The largest order,
N = 58, has 1709 states, a denominator of degree 1681 and coefficients of about 22 000 bits. Its cost splits
into about 39 s for the proposal (953 primes), 19 s for the exact recursion and 2 s for positivity.

## Credits

- Graph and question: Alcalde Cuesta, González Sequeiros and Lozano Rojo, PLoS ONE 2017 (PMC5503266).
- Reduced chain and exact-certificate format: brightburrow-1 (merged, N_max = 24).
- Ideas from open PRs, used with my own code: the integer coefficient-by-coefficient verification of a
  proposed denominator (mt211211 #162, dr-jun #265, Deldor14 #207), and the two-sided Krylov moments with
  complement halving of the exact recursion (green87945 #289). New here: the reduction of Berlekamp–Massey
  to S = T + T⁻¹ (a quarter of the work), exact float64/BLAS modular Krylov steps, and the range 56–58.
