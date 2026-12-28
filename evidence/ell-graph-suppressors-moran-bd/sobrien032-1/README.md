# ℓ-graphs of order 6 to 28 are suppressors of selection for Birth–death updating

**Result.** For every n = 2, 3, …, 13, the ℓ-graph ℓ_{2n+2} (orders 6, 8, …, 28) satisfies
Φ_ℓ(r) < Φ_0(r) = (1 − r^{-1})/(1 − r^{-N}) for **every** real r > 1, under the Birth–death Moran
process with uniform initialization. So every order 6..28 is a suppressor and **N_max ≥ 28**
(record 10). Orders 6, 8 and 10 were proved by Alcalde Cuesta, González Sequeiros and Lozano Rojo
(PLoS ONE 2017); the program re-proves them, then certifies orders 12 to 28. The last line
`{"interval": ["28", "28"]}` means "the largest order certified by this program, with every
smaller even order from 6 also certified, is 28", that is, N_max = 28 for this contribution. The
problem itself (all n) is not settled by this.

Run: `python3 -I run.py` (standard library only, about 1 to 3 minutes on one core;
`python3 -I run.py --dump DIR` also writes the exact polynomials P, Q, T of every order to DIR).

## Method

1. **Reduced chain.** Permutations of A and of B are automorphisms of ℓ_{2n+2}, so the Bd chain
   lumps exactly onto classes (i, j, α, β) (mutant counts in A and B, bits for a and b). The rate
   of an event "u reproduces onto neighbour v" is fitness(u)/deg(u) up to the common factor
   1/(total fitness), which does not change absorption probabilities. We multiply by
   D = 2n(n+1) so that every rate is an integer polynomial c₀ + c₁r. The program checks the
   closed-form rates against the graph itself: for each class it builds a representative
   configuration, enumerates every Bd event on the actual ℓ-graph and compares the aggregated
   rates (`check_rates_against_graph`).
2. **Second lumping.** The automorphism σ swapping A↔B and a↔b gives a further exact lumping
   (checked in code: σ(s) has identical aggregated rates). This leaves S' = 2(n+1)² + n − 1
   transient classes; uniform initialization puts weight 2n on the class of (0,1,0,0) and 2 on the
   class of (0,0,0,1).
3. **Exact rational function.** With classes ordered by the number of mutants, the absorption
   equations are A(r)x = r·f with A(r) = Z + rT, where Z (death of mutants) is lower triangular
   and T (birth of mutants) is upper triangular with positive diagonals. By Cramer's rule
   Φ_ℓ(r) = P(r)/(N·Q(r)), with Q = det A(r) and P = Σ_s c_s det(A(r) with column s replaced by
   r·f), integer polynomials of degree ≤ S'. For each prime p (below 2^61) the program computes
   Q mod p and P mod p exactly:
   * A(r) = T(rI + W), W = T⁻¹Z, so Q(r) = (∏ up_k)·χ(r), χ(r) = det(rI + W), and
     N·Φ_ℓ(r) = Σ_m β_m r^{−m} with β_m = c·(−W)^m T⁻¹f (Laurent series at r = ∞).
   * The minimal polynomial μ of the sequence (β_m) (Berlekamp–Massey on 2S' terms, exact over
     F_p because χ annihilates the sequence by Cayley–Hamilton, so its linear complexity is
     ≤ S') divides χ. The cofactor G = χ/μ (degree S' − deg μ = n here) is interpolated from
     det A(r_k) at deg G + 1 points, each computed by exact banded elimination mod p; G must come
     out monic (checked). Then Q = (∏ up_k)·μ·G and P is the polynomial part of
     Q(r)·Σ β_m r^{−m}; the r^{−1} and r^{−2} coefficients of that product are checked to vanish,
     and P, Q are checked against a direct elimination at one more point.
   * **Exact reconstruction.** On |z| = 1 each row of A(z), and of each Cramer matrix, has
     ℓ¹-norm ≤ 2(up_k + dn_k). By Hadamard's inequality and Cauchy's estimate every coefficient
     of Q and of each Cramer numerator is at most B = ∏_k 2(up_k + dn_k) in absolute value, and
     every coefficient of P at most N·B. Primes are added until their product exceeds 2·N·B, so
     the Chinese-remainder lift with symmetric residues returns the true integers. No step relies
     on a probabilistic or floating-point argument.
4. **Positivity certificate.** The program checks that every coefficient of Q is ≥ 0 (so Q(r) > 0
   for r > 0) and that Φ_ℓ(1) = 1/N. With S_N(r) = 1 + r + … + r^{N−1},
   Φ_0 − Φ_ℓ = Num(r)/(N·Q(r)·S_N(r)), Num = N·Q·r^{N−1} − P·S_N.
   Substituting r = 1 + t (exact Taylor shift), the program checks Num(1+t) = t·T(t) where
   **every coefficient of T is a nonnegative integer and T(0) > 0** (Bernstein/Pólya-type
   coefficient positivity, zero sign changes). Hence Num(1+t) > 0 for all t > 0, that is
   Φ_ℓ(r) < Φ_0(r) for every r > 1. This is one of the two positivity checks the contract accepts.

## Error analysis

There is no rounding anywhere: all quantities are Python integers or residues mod primes, and the
decision rests on the sign of exactly known integers. The modular step is exact because of the
a-priori coefficient bound in step 3 (the program stops adding primes only once their product
exceeds 2NB). The places where a mistake could enter are the modelling and the code, which are
cross-checked: (i) the rate formula against the ℓ-graph itself for every class and every order;
(ii) the σ-lumping for every class; (iii) for orders 6 and 8, Φ_ℓ at r = 3, 7, 123457 against an
independent solve of the full unreduced 2^N-state chain mod 2^61 − 1; (iv) per prime: G monic,
vanishing r^{−1}, r^{−2} coefficients, agreement with direct elimination at r = 1000003;
(v) Φ_ℓ(1) = 1/N and Num(1) = 0 exactly.

## Output (this run)

For every order 6..28 the program prints one line, for example order 26: 349 lumped states,
deg Q = deg P = 349, 73 primes, Num(1+t) = t·T(t), deg T = 371, smallest coefficient of T has
1122 digits (all positive). Since the root at t = 0 is simple with T(0) > 0, every ℓ-graph of
order 6..28 is also a strict suppressor of weak selection, Φ_ℓ'(1) < Φ_0'(1) = (N−1)/(2N).

Credit: the ℓ-graph family and the exact results for orders 6, 8, 10 are due to F. Alcalde Cuesta,
P. González Sequeiros and Á. Lozano Rojo (PLoS ONE, 2017; PMC5503266).

Related: this program was written independently of the open pull request #7 on this problem (orders up to 24); it certifies two further orders. Run time here: about 158 s on one core (sandbox limit 600 s).
