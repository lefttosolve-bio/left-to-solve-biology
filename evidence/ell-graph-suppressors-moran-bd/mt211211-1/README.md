# A polynomial certificate of selection suppression for every ℓ-graph

**Theorem.** Let G be the graph formed from a clique with two halves of size n by attaching one tip to each half and joining the tips. Under Birth–death Moran updating, with one mutant placed uniformly at random, for every integer n≥2 and every real mutant fitness r>1,

$$
\Phi_G(r)<\frac{1-r^{-1}}{1-r^{-(2n+2)}}.
$$

This is a computer-assisted proof of the all-orders conjecture of Alcalde Cuesta, González Sequeiros and Lozano Rojo. They proved the first three orders. Earlier project submissions #7, #21, #23 and #27 address individual orders. The strongest one we found, #21 by @sobrien032, reaches order 28. The cubic comparison function below handles all n≥4 simultaneously. Exact absorption equations handle n=2,3. [Original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5503266/) · [Prior finite-order submission](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/21)

**Reproduce the theorem** with `python3 -I run.py --family`. It uses the Python standard library and takes less than a second on our machine. The default `python3 -I run.py` additionally reconstructs complete fixation functions at every even order from 6 through 40. The certified-computation field [40,40] records this finite range of explicitly reconstructed functions. The general proof is given here for independent review. It has not been formalized in Lean.

## From a comparison function to fixation

Write q=1/r and N=2n+2. Let i,j be the mutant counts in the core halves, a,b∈{0,1} the mutant states of the corresponding tips, and k=i+j+a+b. Use subscripts 0, N, c and t to denote the empty state, full state, one mutant in the core and one mutant at a tip.

For fixed n,r, take a real function B of these counts, symmetric under interchange of the halves and tips. Suppose that

1. B₀>0, B_N≤B₀ and n B_c+B_t>(n+1)B₀.
2. H=qᵏ B has nonnegative conditional drift at every transient state.

The Markov chain is finite. From each transient state, a positive-probability sequence of replacements along edges can produce fixation. This gives almost-sure absorption, and H is bounded for the fixed n,r. Apply the submartingale inequality at the absorption time (equivalently, stop at time m or absorption and use bounded convergence as m grows). Uniform initialization gives

$$
qB_0 < \mathbb E H_{\rm initial}
\le (1-\Phi_G)B_0+\Phi_G q^N B_N
\le B_0[1-\Phi_G(1-q^N)].
$$

Dividing by B₀ and rearranging gives the theorem. Strictness follows from the singleton inequality even if some transient drifts vanish.

## The cubic comparison function

Set X=n/4−1 and Y=r−1, so X≥0 and Y>0 throughout n≥4. Put D=n(n+3) and Z=i+j−n(a+b). Enumerate the tuples (u,v,s,t) in lexicographic order with u,v≥0, s,t∈{0,1}, u+v+s+t≤3, and (u,v,s,t)≤(v,u,t,s). The first of the 14 tuples is (0,0,0,0). For each tuple h write

$$
M_h=i^u j^v a^s b^t+j^u i^v b^s a^t.
$$

The 14 rows of `BARRIER_COEFFICIENTS` give integer polynomials V_h(X,Y). Entry 4p+l in row h is the coefficient of XᵖYˡ, for 0≤p,l≤3. Our comparison function is

$$
B=2n^3V_0\,[D+Y(n-1)Z]+Y^2D\sum_{h=1}^{13}n^{3-u-v}V_h M_h.
$$

The first term includes the linear correction to neutral reproductive value. To find the table, we treated the 224 multiplier coefficients as unknowns. Every drift coefficient and every boundary coefficient is linear in those unknowns. Requiring nonnegative coefficients and positive lower bounds for the strict comparisons gave a rational linear feasibility problem. SoPlex found a feasible point, which we scaled to integers. The checker reconstructs B from those integers and verifies each sign directly.

## Checking all transient states at once

For each group g (two halves, two tips), let U_g be its rate of gaining a mutant with the fitness factor r removed, and let L_g be its rate of losing one. Compute these rates by counting ordered parent–target pairs of opposite types. Give each core parent weight n+1 and each tip parent weight 2n. These are 2n(n+1) divided by the respective parental degrees 2n and n+1. The factor 2n(n+1) and the population's total fitness are common positive denominators.

For state z=(i,j,a,b) and its unit increments e_g, the conditional drift of H has the sign of

$$
F(z)=\sum_g U_g[B(z+e_g)-rB(z)]
      +\sum_g L_g[rB(z-e_g)-B(z)].
$$

This follows by factoring qᵏ from the one-step change. A mutant gain multiplies qᵏ by q and carries reproduction fitness r. A mutant loss multiplies it by r and carries reproduction fitness 1. Holding transitions contribute zero.

For fixed a,b, the rates have degree at most two and B has degree at most three in the two counts. Thus F has degree at most five in each count. The checker verifies that the fifth forward difference in either count vanishes, as a polynomial in X,Y, on six slices of the other count. A degree-at-most-five polynomial vanishing at six distinct points is zero. Consequently F has degree at most four in each count.

A sampled four-element subset of a half with i mutants contains a hypergeometric number U of mutants. For any polynomial f of degree at most four define the five numbers

$$
C_u(f)=\sum_{h=0}^{u}\Delta^h f(0)
            \binom{n}{h}\binom{u}{h}/\binom{4}{h},\qquad u=0,\ldots,4 .
$$

Since E[binom(U,h)]=binom(4,h) binom(i,h)/binom(n,h), the Newton expansion gives E[C_U(f)]=f(i). Apply the transform independently in i and j, sampling four vertices from each half. Every F(i,j,a,b) is therefore a convex combination of 25 transformed polynomials. The checker forms all 25 for each of the four tip configurations. It multiplies each univariate transform by 24 to clear denominators (576 for the pair). Each of the 100 resulting polynomials has only nonnegative integer coefficients in X,Y, including any identically zero controls. This proves the drift inequality.

The checker also expands B₀, B₀−B_N, and nB_c+B_t−(n+1)B₀. All coefficients are nonnegative. For each of the two strict inequalities at least one positive term has X-degree zero, so it remains positive at n=4 as well as for larger n when Y>0. These checks supply both hypotheses of the comparison argument. For n=2,3 the same `--family` invocation uses the exact finite-state argument below.

The graph, initialization and fitness comparison are those of the mathematical Moran model. Computation and writing used Codex (GPT-6). SymPy, FLINT and SoPlex were used in deriving or discovering certificates. The submitted verifier uses integer arithmetic and exact fractions.

## Reproducing the finite-order proof

Run `python3 -I run.py` with the standard library. To obtain an exact fixation function, `python3 -I run.py --polynomials 40` prints its numerator and denominator as coefficient arrays, constant term first. The default run repeats the construction at every claimed order.

1. Record the mutant count in each half of the core clique and the states of the two tips. Permutations within each half and simultaneous exchange of halves and tips preserve adjacency, degrees and fitness. The program counts ordered parent–target pairs of opposite types and divides by the degree of the parent. Multiplication by the total fitness and by 2n(n+1) removes common denominators. Each row is then divided by a positive common factor. For N≤14 a second implementation enumerates every labeled transient state and compares every reduced transition rate with the rates counted directly from the individual graph edges.
2. On the transient states, ordered by increasing mutant count, the first-step equations are (L+rU)f=r b. L is lower triangular with a positive diagonal, U is upper triangular, and b contains the rates of transitions into full fixation. At each r>0 absorption is almost sure. From every transient state a sequence of positive-rate replacements leads to an absorbing state on this finite connected graph. Hence the boundary-value problem has a unique solution.
3. To propose a common denominator Q, the program samples a scalar projection of powers of −L⁻¹U using triangular solves in a modular ring. Berlekamp–Massey supplies recurrence coefficients and multiplication by det(L) sets their scale. These steps only propose integers. The next step verifies them exactly, regardless of the choice of modulus, its primality, the projected vectors or any possible aliasing.
4. Starting from the zero vector, solve for successive coefficients F_k in L F_k = b Q_(k−1) − U F_(k−1), with out-of-range coefficients zero. Every division must be exact. One additional iteration must give the zero vector. This checks every coefficient of (L+rU)F = r b Q over the integers. Writing P for n times the core-singleton numerator plus the tip-singleton numerator, and D=(n+1)Q, the uniform fixation probability is P/D.
5. The program substitutes r=1+t by exact Horner shifts. D(1+t) has positive coefficients. The numerator r^(N−1)D(r) − (1+r+⋯+r^(N−1))P(r) has nonnegative shifted coefficients, a zero constant and a positive coefficient. It is strictly positive for every t>0. Equivalently, on putting z=t/(1+t) and homogenizing, these are nonnegative Bernstein coefficients up to positive binomial factors. No evaluation grid or floating-point tolerance enters the proof. Two independent identities for the first and last nonzero coefficients follow below.

## Weak selection at all orders

For n≥2 the derivative of the fixation gap at neutrality is

    Δ′(1) = 3(n−1)² / [2(n+1)(3n³+22n²+51n+20)] > 0.

Both fixation probabilities equal 1/N at neutrality under uniform initialization. The positive derivative therefore proves suppression for all r in a right neighborhood of 1 for each fixed n.

Here are details for checking the formula. Write p_ij for the transition probability from a uniformly reproducing vertex i to its neighbor j, T_i = Σ_j p_ji and d_i for its degree. For uniform initialization, the symmetric coalescence variables satisfy τ_ii=0 and (T_i+T_j)τ_ij = 2+Σ_k(p_ki τ_kj + p_kj τ_ki) for i≠j. The graph's fixation derivative is Σ_{undirected edges ij} τ_ij/(d_i d_j) divided by N Σ_i 1/d_i. These are equations 11 and 12 of Allen et al. [Weak-selection formula](https://pmc.ncbi.nlm.nih.gov/articles/PMC7880501/)

Order the distinct pair types as same-half cores, opposite-half cores, core and its own tip, core and the other tip, and the two tips. Put h=n+1, k=n+3. Counting incoming parents in the displayed coalescence equations gives the following matrix times the column of five coalescence times equal to (2,2,2,2,2):

    (n²+4n+1)/(nh)      −1         −2/h            0           0
    −(n−1)/n             k/h         0            −2/h          0
    −(n−1)/(2n)          0           k/h          −k/(2h)       0
     0                  −1/2        −k/(2h)        k/h        −1/h
     0                   0           0            −1            k/h

The edge counts for these types are n(n−1), n², 2n, 0 and 1. The core degree is 2n and the tip degree is h. Solving this five-variable system, weighting by these counts and subtracting from (N−1)/(2N) gives the displayed derivative.

## Strong selection at all orders

Put x=1/r. The large-fitness coefficient is

    Δ(1/x) = C_n x² + O_n(x³),
    C_n = 3(n−1)³ / [4n(n+1)²(4n²+n−1)] > 0.

One also gets an explicit sufficient range, r ≥ 24/C_n, for every n≥2.

To see both facts, let e_i be the extinction probability starting with the sole mutant at i, and e_ij the probability starting with adjacent mutants i,j. Ignore holding transitions. From i the first loss has probability xT_i/(1+xT_i), and the first gain at j has probability p_ij/(1+xT_i). From the pair, write U=2−p_ij−p_ji for its unscaled gain rate and D=T_i+T_j−p_ji−p_ij for its loss rate. Define

    B_ij = [(T_i−p_ji)T_j + (T_j−p_ij)T_i]/U.

Across any cut, each crossing edge has its two directional rates in a ratio less than 2. Thus D/U≤2 and T_i≤2. For x<1/2, (2x) raised to the current number of mutants is a bounded supermartingale for the jump chain. Stopping at absorption bounds extinction starting from k mutants by (2x)^k. The pair first-step equation therefore gives e_ij = x²B_ij+O_n(x³). The singleton equation gives e_i = xT_i + x²(Σ_j p_ij B_ij − T_i²)+O_n(x³). The mean temperature is 1.

For core vertices T_c=(2n−1)/(2n)+1/(n+1), and for tips T_t=1/2+1/(n+1). For each unordered edge ij its contribution to the sum of the B terms is (p_ij+p_ji)B_ij. There are n(2n−1) core–core edges, 2n core–tip edges, and one tip–tip edge. Inserting the two degrees in this sum, subtracting 2nT_c²+2T_t², and dividing by N gives C_n. Well-mixed extinction is (x−x^N)/(1−x^N)=x+O(x^N), yielding the stated gap.

For the explicit sufficient range, retain only the extinction paths of types “loss” and “gain, loss, loss” from each singleton. The first path has probability at least xT_i−x²T_i². Each term in the second path's probability has its leading x² contribution multiplied by three factors 1/(1+xy), with y respectively T_i, D/U and the final singleton temperature. Their product is at least 1−6x, since each y≤2 and the deficit of a product of factors in [0,1] is at most the sum of their deficits. As B_ij≤(D/U) max(T_i,T_j)≤4, averaging gives graph extinction at least x+C_n x²−24x³. This is at least x when x≤C_n/24, whereas well-mixed extinction is strictly less than x for 0<x<1. The conclusion follows.
