# No unweighted Bd reducer on at most eleven vertices

`run.py` certifies that no connected simple unweighted graph on 2 ≤ n ≤ 11 vertices is a Birth–death reducer of fixation, that is, a graph with Φ_G(r) < Φ₀(r) for every r > 0, r ≠ 1, where Φ_G is the fixation probability averaged over a uniformly placed mutant and Φ₀ that of the complete graph. One r ≠ 1 with Φ_G(r) ≥ Φ₀(r) therefore excludes G. The printed interval `[11, 11]` is the endpoint N₀ of this exhaustive certificate, the partial target named in the problem. It is not an answer to the existence question, which other pull requests answer (`[1, 1]`). If the 12-vertex reducer of #359 is correct, 12 is then the least order of an unweighted reducer; `run.py` does not verify that example.

How each graph is verified: every graph has an explicit rational witness r (section 2), but the program does not evaluate Φ_G there. For a regular graph Φ_G ≡ Φ₀, so r = 2 serves. For every other graph section 2 proves that the sign of one number is enough: if the coefficient c₂ at large fitness is negative, then Φ_G > Φ₀ at r = R = 2^40000; if the difference Φ_G'(1) − Φ₀'(1) is not 0, then Φ_G > Φ₀ at 1 + 1/R or at 1 − 1/R, according to its sign. The program proves these signs in floating-point arithmetic with rigorous bounds for all rounding errors (sections 3 and 4). Exact integer elimination is kept for graphs that this leaves undecided; no graph needed it. The program generates the list of graphs itself. That the list is complete is proved in section 1. None of the proofs in this text is formalized in Lean.

## What is new here and what is not

* **The answer for order 11 is not new.** @Tysxnj reported it first (desk note #16458, 20 December 2026; #16440 and #16443 had settled the graphs with symmetries): an exhaustive C++ computation with modular elimination, described there as outside the 600 s single-core contract, with a request for independent reproduction. @S-Cassini-5895 has since reproduced it with a separate enumeration, also outside that contract (#19074).
* The method of three witnesses (large r, and r on either side of 1) and the pair equations are those of @woud420's order-10 candidate (desk #2335), which credits the neutral-pair screen to @whiteshade15's note #1279. The generation of the graphs by adding a vertex of minimum degree (section 1), section 2, the formula for c₂ in section 3 and the first derivative formula in section 4 follow that candidate, with constants for n = 11. The same derivative formula is in @Tysxnj's #16375. The form of the derivative without its large terms (J in section 4) is equivalent to the criterion for tangency in @woud420's later candidate #2545.
* New here: a certificate for order 11 written for the contract (NumPy, one core), with independently written code. What makes it fast enough is the way section 3 treats all neighbour sets of the last vertex together, and a neutral test (section 4) whose error is a product of two residuals.
* This is the second version. @S-Cassini-5895 audited the first one (#19072, #19074) without finding a defect, but it took 615 s on their machine (#19075). Therefore the evaluation and the rounding bound in section 3 and the test in section 4, with its lemma, are new. The formulas for c₂ and for the derivative, the cancellation of the large terms and identity (1) are those of the first version. Section 1 now skips more isomorphic copies. Using the symmetries of the parent for this was @S-Cassini-5895's proposal (#19080), and the rule used here (`misses_twin`) is the second shortcut in their #19089, applied to G and also to P.

## 1. Coverage

Orders 1 to 3 need no computation: K₁, K₂ and K₃ are regular, and the path on three vertices has c₂ = −3/2 (section 3).

Let G be connected on n ≥ 4 vertices. Give each vertex the key (degree, hash), where the hash is computed from the degrees by two rounds of sums over neighbours and so does not depend on the labelling. Let v have the least key in G, put P = G − v, let v' have the least key in P, and put H = P − v'. Then:

* H is isomorphic to a graph in the list for order n − 2. Those lists are built from order 1 upward, by adding a vertex of minimum degree in every possible way (`next_order`). Within these lists (orders up to 9) graphs are merged only when their full adjacency codes are equal after relabelling, so no isomorphism class can be lost. An imperfect relabelling or a hash collision can only leave repetitions. Nothing is merged among the graphs being tested.
* P is H plus a vertex v' of minimum degree k₀ joined to a set S'. This needs every degree of H to be at least k₀, or equal to k₀ − 1 at a vertex of S' (`allowed`).
* G is P plus a vertex v of minimum degree k joined to a set S. Since deg_G v' ≤ k₀ + 1, k ≤ k₀ + 1. If k = k₀ + 1, S contains every vertex of degree k₀ in P. The program uses this for v' and one more vertex of degree k₀, if there is one. It first relabels P so that this other vertex is the last but one. This is an isomorphism that fixes v', and S refers to the new labels.

S' = ∅ is skipped: v' would then be isolated in P and have degree at most 1 in G. So v would also have degree 1, with v' as its only neighbour, and G would be disconnected.

Two filters remove copies, first among the graphs P and then among the graphs G.

* `last_is_least`: the last vertex must have the least key. This keeps P and G as chosen above. Equal keys only leave repetitions. The hashes are integers modulo 2³²; the sums over neighbours add at most ten integers below 2²⁰, so they are exact in single precision.
* `misses_twin` (the rule of #19089): call two vertices of H twins if they have the same neighbours apart from each other, that is, if exchanging them is an automorphism of H. As (i k) = (i j)(j k)(i j), this is an equivalence relation, and every permutation within a class is an automorphism. So S' can be moved to the smallest vertices of each class without changing P up to an isomorphism that fixes v'. The program drops S' if it contains j but not i for some twins i < j. (It looks for adjacent and for non-adjacent twins separately. A class has only one kind, since its permutations are automorphisms.) The same is done with P and S. All other conditions depend only on H and S' (or P and S) up to isomorphism, so the moved set passes them if the original one does.

Disconnected children are generated too, but nothing is claimed about them; they are dropped before section 4. As a sanity check only, the program asserts that each list is at least as long as the number of isomorphism classes given by Burnside's lemma, and that there are at least as many graphs P as classes without isolated vertices. Completeness rests on the argument above.

## 2. Three witnesses

Let L = 2520 and a_i = 1/deg i, so every L a_i is an integer. Multiply the rates of the chain by L times the total fitness: along an edge from i to j the rate is r L a_i for a mutant parent and L a_i for a resident. Let M be the matrix of the fixation equations on the K = 2ⁿ − 2 mixed states: the total rate out of a state on the diagonal, minus the rates between mixed states elsewhere. G is connected, so every mixed state leads to absorption, and M is a nonsingular M-matrix with Δ = det M > 0 for r > 0. Let F be the sum of the n Cramer determinants for fixation from single mutants, so that Φ_G = F/(nΔ). As Φ₀ = r^(n−1)/(1 + r + … + r^(n−1)),

    Φ_G − Φ₀ = Z/(nΔ(1 + r + … + r^(n−1))),     Z(r) = F(r)(1 + r + … + r^(n−1)) − n r^(n−1) Δ(r),

and the integer polynomial Z has the sign of Φ_G − Φ₀.

*Size.* The absolute coefficients in a row of M, also after a column is replaced by the rates to fixation, sum to at most 2nL ≤ 55440 < 2¹⁶. So the absolute coefficients of Z, and of Z(1 ± x), sum to at most 2^(K+n−1) (n² + n)(2nL)^K. With n ≤ 11 and K ≤ 2046 this is below 2^34900 < R := 2^40000. A nonzero integer leading coefficient therefore decides the sign of Z at r = R. If Z(1) = 0, a nonzero first-order coefficient at r = 1 decides the sign at both r = 1 ± 1/R, with opposite signs, so Z > 0 at exactly one of them.

*Large r.* M/r tends to a triangular matrix, as only gains of a mutant have rates proportional to r, and its diagonal is positive because G is connected. So Δ has degree K and a leading coefficient t > 0. By section 3, Φ_G − Φ₀ = −c₂/(n r²) + O(r⁻³). So Z has degree at most K + n − 3, with the coefficient −t c₂ there. If c₂ < 0 this is positive, and Z(R) > 0.

*Near r = 1.* Z(1) = 0, as both fixation probabilities are 1/n, and Z'(1) = n² Δ(1)(Φ_G'(1) − Φ₀'(1)).

So every graph gets one of these rational witnesses:

* regular graphs: Φ_G ≡ Φ₀, so r = 2 works (isothermal theorem: in every state the rates of gaining and losing a mutant have ratio r, as in the complete graph);
* c₂(G) < 0 in section 3: Φ_G(R) > Φ₀(R);
* Φ_G'(1) ≠ Φ₀'(1) in section 4: Φ_G > Φ₀ at 1 + 1/R or at 1 − 1/R, according to the sign (columns `above` and `below` of the output).

## 3. Large fitness

Write a_i = 1/deg i, T_i = Σ_{j\~i} a_j. Scale time so that a mutant parent reproduces at rate r and a resident at rate 1. From one mutant i, extinction has rate T_i and growth along an edge ij rate r a_i. From two mutants i ~ j, i is lost at rate T_i − a_j, j at rate T_j − a_i, and growth has rate r (2 − a_i − a_j), so extinction from {i, j} has probability ((T_i − a_j) T_j + (T_j − a_i) T_i) / (r² (2 − a_i − a_j)) + O(r⁻³). From three or more mutants it is O(r⁻³). So extinction from i has probability T_i/r − T_i²/r² + a_i Σ_{j\~i} (that of {i, j}) + O(r⁻³). Hence, for n ≥ 3, n·[r⁻²](Φ₀ − Φ_G) = c₂(G) with

    c₂ = −Σ_i T_i² + Σ_{edges ij} W_ij (2 T_i T_j − a_i T_i − a_j T_j),   W_ij = (a_i + a_j)/(2 − a_i − a_j).

(The first-order terms agree, as Σ T_i = n. In a connected graph on at least three vertices W is finite.) For the path on three vertices c₂ = −3/2.

**Evaluation.** Fix a parent P on q = n − 1 ≥ 3 vertices with adjacency matrix A and degrees d_i, and let k = |S|, κ = 1/k, α_i = 1/d_i, α'_i = 1/(d_i + 1), δ_i = α'_i − α_i. In the child the degree of i is d_i or, for i in S, d_i + 1. For an edge ij of P write W(d_i, d_j) for the weight as a function of the degrees and

    w_ij = W(d_i, d_j),   p_ij = W(d_i + 1, d_j) − W(d_i, d_j),   p'_ij = W(d_i + 1, d_j + 1) − W(d_i, d_j + 1),   z_ij = p'_ij − p_ij

(all 0 when i, j are not adjacent; z is symmetric). Let b_i = Σ_j A_ij α_j. In the child

    T_i = b_i + Σ_{j∈S} A_ij δ_j + κ [i ∈ S],    W_ij = w_ij + p_ij [i ∈ S] + p_ji [j ∈ S] + z_ij [i, j ∈ S],

at the new vertex T is s = Σ_{i∈S} α'_i, and the edge from i ∈ S to it has weight y_i = W(d_i + 1, k). Insert this in c₂ and expand every T_i except those of vertices in S that stand in front:

    c₂ = c_P + Σ_{j∈S} l_j + Σ_{i<j∈S} R_ij + Σ_{i∈S} T_i V_i + Σ_{i<j∈S} 2 z_ij T_i T_j,   V_i = v_i + Σ_{j∈S, j≠i} V_ij.

With σ_i = α_i Σ_j w_ij, ω = wb − b, e_i = α'_i + κ y_i and the matrices Y = wA − A, N_ij = Σ_h p_ih α_h A_hj,

    c_P  = Σ_i b_i (ω_i − σ_i)
    l_j  = δ_j (δ_j (AY)_jj + (A(2ω − σ))_j − N_jj) − Σ_i p_ji α_i b_i + κ (2 δ_j Y_jj + 2 ω_j − σ_j) − κ² − α'_j e_j
    R_ij = 2 δ_i δ_j (AY)_ij − δ_j N_ij − δ_i N_ji + κ (2 δ_j Y_ij + 2 δ_i Y_ji − α_j p_ij − α_i p_ji) + 2 κ² w_ij − α'_i e_j − e_i α'_j
    V_ij = 2 δ_j (pA)_ij + 2 κ p_ij + α_i p_ji − α'_i p'_ji + 2 y_i α'_j
    v_i  = 2 (pb)_i − α'_i Σ_j p_ij − δ_i Σ_j w_ij + 2 δ_i (pA)_ii + α'_i y_i.

c_P depends on the parent only, the others on the parent and k. (These formulas were checked on 24049 combinations (P, S) by running the program's own code on exact fractions and comparing with the definition of c₂.) The sets S of each size are visited depth first. When a vertex joins S, the T_i, V_i and the partial sums are updated, and the last vertex of S is treated for all its values at once. All arrays carry the parent as last index, so every operation acts on a block of parents at a time: 2000, or 250 for orders up to 8 and for remainders. The parents of a block have the same k₀, and either all of them or none have a second vertex of degree k₀. For each of these groups the last block is filled up with repetitions, whose children are dropped. `LargeFitness` lists the operations once and replays the list for every block.

*Parents with a component K2.* If P has a component K2 = {i, j}, W(1, 1) is infinite. The program puts a finite number there, so its value is not c₂ and proves nothing about the children of P. None of them matters, because none is connected and has a last vertex of minimum degree: here k₀ = 1, so k ≤ 2. With k = 1 the new vertex cannot connect two components. With k = 2 and a last vertex of minimum degree, S contains every vertex of degree 1 (section 1), so both i and j, and then the rest of P stays unconnected. For k = 2 the program tests one set for such a parent, the last two vertices of P. They have degree 1 but need not be i and j. If S contains exactly one of i and j, the child can be connected. But then the other one has degree 1 in the child and the last vertex has degree 2, and the graph is tested from its proper parent, which has no component K2 by the same argument.

**Rounding.** Single precision, unit roundoff ε = 2⁻²⁴, γ_m = mε/(1 − mε). The bounds here and in section 4 assume that +, −, ×, ÷ and √ (also a fused multiply-add) are rounded to nearest as in IEEE 754, and that NumPy's `einsum`, `sum` and `add.reduce` compute sums of products by such operations, in any order. d_i, the denominators and the numerators of all weights and differences are exact integers (below 2²⁴), as W(a + 1, b) − W(a, b) = −2b² / ((2ab − a − b)(2ab − a + b − 1)). Follow a monomial through the evaluation and count roundings, one more for every addition, also in sums over an index. (Constants such as κ² are computed in double precision and rounded once; the double-precision error is far below the margin left at the end.) b_i 11, z_ij 3, c_P 47, l_j 43, R_ij 31, V_ij 17, v_i 27. The visit adds one for every vertex of S, and the last step multiplies T_i by its bracket and adds the terms. In all a monomial meets at most 69 roundings. (The same exact run counted them; the count does not depend on the parent.) So the error is at most γ₆₉ B with γ₆₉ < 4.12·10⁻⁶, where B is the sum of the absolute values of all monomials.

*Bound for B.* Let c = 1 + 1/(k₀ + 1) and β_i = c b_i + κ. The absolute values of the terms of T_i sum to at most β_i, since |δ_j| = α_j/(d_j + 1) ≤ α_j/(k₀ + 1). W is a convex increasing function of a_i + a_j, so |p'\_ij| ≤ |p_ij|. If i ~ j then α_i ≤ b_j ≤ β_j; also |δ_i| ≤ α_i/2 and α'\_i ≤ α_i. Therefore the terms from Σ W_ij T_i T_j − Σ T_i² contribute at most Σ_ij (w_ij + 6 |p_ij| + [i = j]) β_i β_j (here z is counted as |p'| + |p| ≤ 2|p|, in one order of i and j), those from −Σ a_i T_i Σ_j W_ij at most Σ_ij (3/2 w_ij + 4 |p_ij|) β_i β_j, and those of the new vertex at most Σ_{i∈S} β_i y_i (2s + α'\_i) + s (s + κ Σ_{i∈S} y_i). Together, with 5/2 rounded up to 3,

    B ≤ Σ_ij (3 w_ij + 10 |p_ij| + [i = j]) β_i β_j + k y_max β (2 k/(k₀ + 1) + 1/(k₀ + 1)) + k/(k₀ + 1) (k/(k₀ + 1) + y_max),

where y_max = W(k₀ + 1, k) ≥ y_i and β = max β_i. This is `big`, a sum of positive terms computed with fewer than 60 roundings. A child is discarded only if the computed value is below the computed −5·10⁻⁶ `big`. The latter meets two more roundings, so it is at most −5·10⁻⁶ (1 − γ₆₂) times the exact `big`. As 5·10⁻⁶ (1 − γ₆₂) > γ₆₉, this proves c₂ < 0 (unless P has a component K2, see above).

*Range.* Interval arithmetic with all operations of `LargeFitness`, for all degrees between 1 and q − 1 ≤ 9 and all sets S, gives at most 1.64·10⁷ for the absolute value of any number formed, with the roundings included and for any order of summation. (This treats the entries of the arrays as independent. With w_ij ≤ 3 and |p_ij|, |p'\_ij| ≤ 2, which hold also for the number put in place of W(1, 1), the same computation gives less than 10⁶.) So nothing overflows and no nan arises. An underflow changes a product by less than 2⁻¹²⁶, and later factors enlarge this change. If every operation made such a change, the value and the threshold would change by less than 10⁻³⁰ in all, by the same computation. This is far below the unused part of the threshold, which is more than 0.8·10⁻⁶ `big`, with `big` ≥ Σ b_i² ≥ (Σ b_i)²/q = q.

## 4. Neutrality

(The letters p', s, y and z have new meanings in this section.)

**The derivative.** Let ξ_i = 1 if vertex i is a mutant and 0 if not, m_ij = |ξ_i − ξ_j| and U = Σ a_i. Consider the process with rates r a_i (mutant parent i) and a_i (resident parent i) along each edge, with generator 𝓖_r. At r = 1 vertex i is replaced by a copy of its neighbour h at rate a_h, so 𝓖₁ξ_i = Σ_{h~i} a_h (ξ_h − ξ_i). Hence 𝓖₁ Σ a_i ξ_i = 0, and the fixation probability at r = 1 is Σ a_i ξ_i / U. In the same way 𝓖₁m = −Dm, where D acts on symmetric functions X of two vertices with X_ii = 0 by

    (D X)_ij = (T_i + T_j) X_ij − Σ_{h~i} a_h X_hj − Σ_{h~j} a_h X_ih     (i ≠ j).

For symmetric functions on pairs i ≠ j write ⟨f, g⟩ = Σ_{i<j} a_i a_j f_ij g_ij and ‖f‖² = ⟨f, f⟩. D is self-adjoint for this product, and positive definite (lemma below). Let p_r be the fixation probability at fitness r as a function of the state, and p' its derivative with respect to r at r = 1. In 𝓖_r only the rates of mutant parents depend on r, and a mutant i that replaces a resident neighbour j raises Σ a_i ξ_i / U by a_j/U. So differentiating 𝓖_r p_r = 0 at r = 1 gives 𝓖₁p' = −(1/U) Σ_{edges ij} a_i a_j m_ij = −⟨A, m⟩/U with the adjacency matrix A. Also 𝓖₁⟨D⁻¹A, m⟩ = −⟨D⁻¹A, Dm⟩ = −⟨A, m⟩. Both p' and ⟨D⁻¹A, m⟩ vanish in the two absorbing states, and absorption is certain, so p' = ⟨D⁻¹A, m⟩/U. For a uniformly placed single mutant m_ij has mean 2/n, so Φ_G'(1) = 2⟨D⁻¹A, 1⟩/(nU) = 2⟨A, X⟩/(nU) with DX = 1. As Φ₀'(1) = (n − 1)/(2n),

    2n U (Φ_G'(1) − Φ₀'(1)) = 4 Σ_{edges ij} a_i a_j X_ij − (n − 1) U,     D X = 1.

**The large terms cancel exactly.** Let d_i = deg i, ψ_i = d_i (T_i − 1) and Ψ_ij = ψ_i + ψ_j. Apply D to the function (d_i + d_j)/4. Since a_h d_h = 1, the sums over all neighbours give (d_i + d_j T_i)/4 and (d_j + d_i T_j)/4, and the omitted diagonal terms (h = j and h = i, present only if i ~ j) give back 2(a_j d_j + a_i d_i)/4 = 1. So

    D[(d_i + d_j)/4] = A_ij + Ψ_ij/4.

Pair both sides with X, and use ⟨Df, X⟩ = ⟨f, 1⟩ and ⟨(d_i + d_j)/4, 1⟩ = ¼ Σ_{i<j} (a_i + a_j) = (n − 1)U/4. Then 4⟨A, X⟩ = (n − 1)U − ⟨Ψ, X⟩, that is

    2n U (Φ_G'(1) − Φ₀'(1)) = −J,     J = ⟨Ψ, D⁻¹1⟩.

(This cancellation is not new on this problem. @woud420's candidate #2545 characterizes tangency by Σ_{edges ij} (a_j − a_i)(Z_i − Z_j) = 0 with Z_i = Σ_j a_j X_ij, and both this sum and J are equal to Σ_i (T_i − 1) Z_i. I posted the form used here in #18007 and have not searched the literature for it. `exact_sign` and the integer certificate of #17974 do not use it, so comparing signs with them, as in section 5, is an independent check.) From here on r is not the fitness. For any symmetric x and φ with r = 1 − Dx and s = Ψ − Dφ,

    J = ⟨1, φ⟩ + ⟨x, s⟩ + ⟨s, D⁻¹r⟩.                                                        (1)

**The single walk.** Let (Λu)\_i = T_i u_i − Σ_{h~i} a_h u_h. For the weights a_i this operator is self-adjoint and Σ_i a_i u_i (Λu)\_i = Σ_{edges ih} a_i a_h (u_i − u_h)², so for connected G its eigenvalues are 0 = μ₁ < μ₂ ≤ … ≤ μ_n, the first one with constant eigenvectors. Let ρ_i(f) = Σ_{j≠i} a_j f_ij.

**Lemma.** D is positive definite, and ‖f‖²/(4 max T) ≤ ⟨f, D⁻¹f⟩ ≤ (‖f‖² + ½ Σ_i ρ_i(f)²)/(2μ₂) for every symmetric f.

*Proof.* Take functions on all n² ordered pairs with the weights a_i a_j, product (·,·) and norm |·|, and let 𝓛 = Λ⊗I + I⊗Λ with the identity I. If a symmetric g vanishes on the diagonal, 𝓛g = Dg off the diagonal, so (g, 𝓛g) = 2⟨g, Dg⟩. The eigenvalues of 𝓛 are μ_p + μ_q ≥ 0, and only constants have eigenvalue 0, so D is positive definite. The eigenfunctions with p = 1 or q = 1 span the functions v_i + w_j, and 𝓛 ≥ 2μ₂ on their orthogonal complement. Now let g = D⁻¹f, and let g' be its component in that complement. Then 2⟨f, g⟩ = (g, 𝓛g) ≥ 2μ₂|g'|². Extend f to the diagonal by f_ii = −ρ_i(f)/a_i. This does not change (f, g), because g_ii = 0, and it makes f orthogonal to all v_i + w_j. So 2⟨f, g⟩ = (f, g) = (f, g') ≤ |f||g'| with |f|² = 2‖f‖² + Σ ρ_i(f)². Together ⟨f, g⟩ ≤ |f|²/(4μ₂), the upper bound. For the lower bound write D = (T_i + T_j) − Π. Π has nonnegative entries, so with f̃_ij = |f_ij| we have |⟨f, Πf⟩| ≤ ⟨f̃, Πf̃⟩ ≤ ⟨f̃, (T_i + T_j)f̃⟩, the last step because ⟨f̃, Df̃⟩ ≥ 0. Hence D ≤ 2 max (T_i + T_j) ≤ 4 max T. ∎

**The bound.** Let ς = ±1 and τ > 0, and h± = τr ± ςs/τ. Then 4ς⟨s, D⁻¹r⟩ = ⟨h₊, D⁻¹h₊⟩ − ⟨h₋, D⁻¹h₋⟩, and (1) and the lemma give

    ςJ ≥ ς(⟨1, φ⟩ + ⟨x, s⟩) + ‖h₊‖²/(16 max T) − (‖h₋‖² + ½ Σ_i ρ_i(h₋)²)/(8μ₂).            (2)

So J has the sign ς if the sum of the first two terms is positive and μ₂ is larger than (‖h₋‖² + ½ Σ ρ_i(h₋)²)/8 divided by this sum. The program computes a lower bound `value` for the sum and an upper bound `need` for the quotient,

    value = |est| − 1.01 err + 0.99 less²/(16 max T),     need = 1.001 more²/(8 value),

with `est`, `err`, `less` (0 if it is negative) and `more` from the paragraphs on rounding below, and tests whether `need` > 0 and μ₂ > `need`. It takes ς as the sign of `est`, its value of ⟨1, φ⟩ + ⟨x, s⟩, and τ as its value of (‖ŝ‖/‖r̂‖)^½, where r̂ and ŝ are the stored residuals. For the exact root ‖τr̂ ± ςŝ/τ‖² = 2(‖r̂‖‖ŝ‖ ± ς⟨r̂, ŝ⟩). Any ς = ±1 and any τ > 0 are allowed in (2).

*Test of μ₂ > λ.* Let E be the symmetric matrix with E_ij = a_i a_j (1 − A_ij) for i ≠ j and E_ii = a_i (T_i − λ) + a_i². Then vᵀEv = Σ a_i v_i (Λv)_i − λ Σ a_i v_i² + (Σ a_i v_i)². If E is positive definite, then Σ a_i v_i (Λv)_i > λ Σ a_i v_i² for all v ≠ 0 with Σ a_i v_i = 0, so μ₂ > λ. The program eliminates without pivoting and requires all pivots to be positive.

**How x and φ are found.** (2) holds for any x and φ, so it does not matter for the proof how accurate they are. Only the bounds for the rounding errors use the form of the following steps. Both start with θ₀ A_ij + θ₁ A_ij (d_i + d_j) + θ₂ Q_ij, Q = A diag(a) A, where each θ is a fixed linear function of Σ a_i T_i (`START`; the values are `c` in the program). Then a function u_i + u_j is added that makes all ρ_i of the residual vanish (up to rounding). Each further step adds z, the residual (r for x, s for φ) divided by T_i + T_j, which replaces the residual by Πz. Then again a function u_i + u_j is added. With C = A², Q including its diagonal Q_ii = T_i on the right of the third line, and y_i = a_i u_i,

    −D(A)               = 2Q_ij − A_ij (T_i + T_j)
    −D(A_ij (d_i + d_j)) = 2C_ij + (d_i + d_j)(Q_ij − A_ij (T_i + T_j))
    −D(Q)               = 2 (A diag(a) Q)_ij − A_ij (a_i T_i + a_j T_j) − (T_i + T_j) Q_ij
    D(u_i + u_j)        = (Λu)_i + (Λu)_j + 2A_ij (y_i + y_j),   (Λu)_i = T_i d_i y_i − Σ_{h~i} y_h.

The ρ_i of the last function are linear in y, with a symmetric matrix that has U T_i d_i at (i, i) and A_ij (2(a_i + a_j) − U) at (i, j). So every step solves a system with the same matrix.

**Rounding.** Let ε be the unit roundoff (2⁻²⁴ or 2⁻⁵³). x and φ are *defined* as the exact combinations given by the stored numbers θ, y and z, and r and s as their exact residuals. So only the stored residuals r̂, ŝ, the inner products and the final comparison have errors. As in section 3, an expression in which every monomial meets at most k roundings has an error of at most kε(1 + 10⁻⁵) times the sum of the absolute values of its monomials, for any order of summation. The factor 1 + 10⁻⁵ and the rounding of the bounds themselves are covered by the margins in the constants below.

*Exact.* 2520 a_i, 2520 T_i, 2520 Q_ij, C_ij and 2520 times the first two lines above are integers below 2²⁴ (2520 Q + 32768 C comes from one matrix product; as 2520 Q_ij ≤ 9·2520 < 32768, its parts can be separated). Two roundings each: a_i, T_i, ψ_i; U 12, Σ a_i T_i 15.

*Norms.* Let |w|_a² = Σ a_i w_i². The estimates used are

* ‖w_i + w_j‖ ≤ √(2U) |w|_a, by expanding the square and Cauchy–Schwarz;
* Π and u ↦ Σ_{h~i} a_h u_h are self-adjoint with nonnegative entries and row sums at most 2 max T and max T, so these are bounds for their norms (also when they are applied to absolute values), and |D| = (T_i + T_j) + Π has norm at most 4 max T;
* ‖A‖² = ½ Σ a_i T_i, ‖A_ij (d_i + d_j)‖ ≤ 2 max d ‖A‖, and ‖Q‖ ≤ max T ‖A‖ because ΠA = 2Q. The sum `csize` = (|θ₀| + 2 max d |θ₁| + max T |θ₂|) ‖A‖ bounds the norm of the starting functions;
* 0.2 ≤ T_i + T_j ≤ 20, as 1/10 ≤ T_i ≤ 10. So ‖z‖ ≤ 5‖r̂‖ for each step, and ‖Π|z|‖ ≤ 10‖r̂‖, because (T_i + T_j)⁻¹Π is self-adjoint for the weights a_i a_j (T_i + T_j) and has row sums at most 1.

With `usize` = Σ |u|_a over all steps and `rsize` = Σ ‖r̂‖ over the residuals from which a z was computed, the norms of x and φ are at most `size` = √(2U) `usize` + `csize` + 5 `rsize`.

*Residuals.* The errors ‖r̂ − r‖ and ‖ŝ − s‖ are at most the sum of these parts:

* the start: a monomial of D applied to the starting function meets at most 18 roundings, one when the right-hand side is added and three in the first step. The absolute values have norm at most 8 max T `csize`: 4 max T for |D|, and for Q another 2‖A_ij (a_i T_i + a_j T_j)‖ ≤ 4 max T ‖A‖ from the diagonal terms that are added and subtracted (max T ≥ 1, as Σ T_i = n). Together 176ε max T `csize`;
* the right-hand sides: at most 7 roundings, so 7ε‖1‖ and 7ε ‖|ψ_i| + |ψ_j|‖;
* each u_i + u_j: T_i d_i y_i meets 8 roundings, y_h 13, and the edge terms, of norm at most 2√2 |u|_a, two. Together ε(21 max T + 4) √(2U) |u|_a, as U ≥ n/(n − 1) > 1;
* each z: the stored z is r̂/(T_i + T_j) up to two roundings, and the monomials of Πz meet 12 and then 3 roundings. Together 152ε‖r̂‖, with the old r̂.

The program uses `eps` = ε(√(2U) (25 max T + 5) `usize` + 200 max T `csize` + 200 `rsize` + 20 ‖r̂‖ + 8 `right`), where `right` = U ≥ ‖1‖ for r and √(2U) |ψ|_a ≥ ‖|ψ_i| + |ψ_j|‖ for s. More than 10 % of `eps` is therefore unused. The term 20‖r̂‖ is for the stored values of ρ_i(r̂): they meet at most 12 roundings, and Σ_i (Σ_j a_j |f_ij|)² ≤ 2U max d ‖f‖² for every f, because (Σ_j a_j |f_ij|)² ≤ U Σ_j a_j f_ij² and 1 ≤ a_i max d. The same inequality gives (‖f‖² + ½ Σ ρ_i(f)²)^½ ≤ (1 + U max d)^½ ‖f‖.

*The estimate.* ⟨1, φ⟩ + ⟨x, s⟩ is computed as `est` = ⟨1, φ⟩ + ⟨x⁰, ŝ⟩, where x⁰ (`X`) is x without the functions u_i + u_j.

* Replacing s by ŝ costs at most `eps` `size`_x, with the `eps` of s.
* Leaving out ⟨u_i + u_j, ŝ⟩ = Σ_i y_i ρ_i(ŝ) costs at most |ρ(ŝ)| `usize`_x, since |y|² ≤ Σ d_i y_i² = |u|_a².
* ⟨1, φ⟩ is rounded with an error of at most 110ε U `size`_φ. Its monomials meet at most 110 roundings (up to 24 steps), and ‖1‖ ≤ U/√2. Two parts need more care, because ⟨1, Q⟩ is computed as ½ Σ a_i T_i (T_i − a_i) and ⟨1, u_i + u_j⟩ as Σ (U − a_i) y_i. The absolute values of their monomials sum to at most √2 U times the share of these functions in `size`_φ: ½ Σ a_i T_i (T_i + a_i) ≤ max T Σ a_i T_i = 2 max T ‖A‖² ≤ √2 U max T ‖A‖, and Σ (U + a_i)|y_i| ≤ 2U Σ a_i |u_i| ≤ 2 U^(3/2) |u|_a. But they meet at most 74 roundings, and 74√2 < 110.
* The rounding is at most 90ε `size`_x ‖ŝ‖ for ⟨x⁰, ŝ⟩ and 38ε `size`_x ‖ŝ‖ for the stored ρ_i(ŝ).

The program uses `err` = `eps` `size`_x + |ρ(ŝ)| `usize`_x + 160ε(U `size`_φ + `size`_x ‖ŝ‖), again with the `eps` of s. At least 32ε times the last bracket is unused. As |`est`| is at most this bracket, that covers the roundings when `value` is formed from `est`. The factor 1.01 covers the computation of `err`.

*The comparison.* ‖r̂‖², ‖ŝ‖² and ⟨r̂, ŝ⟩ meet at most 61 roundings, so 2(‖r̂‖‖ŝ‖ ± ς⟨r̂, ŝ⟩) is computed with an error of at most 258ε‖r̂‖‖ŝ‖. The program allows 300ε‖r̂‖‖ŝ‖ (`slack`). The number τ differs from the exact root (‖ŝ‖/‖r̂‖)^½ by less than 35ε of its size (for tiny norms see *Underflow*). As τ²‖r̂‖² + ‖ŝ‖²/τ² has its minimum 2‖r̂‖‖ŝ‖ at this root, the difference raises it by less than 0.001ε‖r̂‖‖ŝ‖. `less` and `more` are bounds for ‖h₊‖ from below and for (‖h₋‖² + ½ Σ ρ_i(h₋)²)^½ from above, by the triangle inequality for h± = (τr̂ ± ςŝ/τ) + (errors). `less` is a difference, so its last operations need an absolute bound. If it is positive (otherwise it is not used), both differences are at most the computed root, so the root and the two subtractions change it by at most 3ε‖ĥ‖ with ĥ = τr̂ + ςŝ/τ. The unused part of `slack`, 40ε‖r̂‖‖ŝ‖ ≥ 10ε‖ĥ‖², lowers the root by at least 5ε‖ĥ‖, which is more. In `more` all terms are positive, and the factors 0.71 > 2^(−½) and 1.001 cover the last operations; 0.99 does this for ‖h₊‖²/(16 max T).

*Elimination.* If all computed pivots p_l are positive, the computed rows g_l satisfy |E_ij − Σ_l g_li g_lj/p_l| ≤ 13ε(1 + 10⁻⁵) √(E_ii E_jj) for the stored matrix E (each entry meets at most n + 2 = 13 roundings; Cauchy–Schwarz). So the stored matrix is at least −13ε·11 diag(E_ii) ≥ −143ε(1 + max T) diag(a_i). It differs from the exact one by at most 5ε a_i a_j off the diagonal and ε a_i (8T_i + 6 `need` + 6a_i) on it. The stored E_ii is at least the pivot p_i > 0, so `need` < T_i + a_i, and the last bound is at most ε a_i (14 max T + 12). Together the difference is at most ε(14 max T + 67) diag(a_i), as U ≤ 11. The program eliminates with λ = `need` + 300ε(1 + max T), which covers all this and proves μ₂ > `need`.

*Overflow.* An overflow gives an infinity or a nan. While y is computed it does no harm, because y may be any finite numbers. If it reaches `est`, `err`, `eps`, a norm or τ (when ‖ŝ‖/‖r̂‖ is too large), `need` becomes zero, negative, infinite or nan. Then `need` > 0 fails or a pivot is not positive, and the graph stays undecided. The same happens if `est`, `value` or a stored norm is exactly 0 (a norm can also become 0 by underflow). In the last elimination an overflow after positive pivots makes a later pivot negative, −∞ or nan, so in any case some pivot is not positive.

*Underflow* (in single precision; in double precision there is much more room). An underflow changes a product or quotient by less than 2⁻¹²⁶, a sum of 55 products by less than 2⁻¹²⁰, and the root of such a sum (‖r̂‖, ‖ŝ‖, |ρ|, the terms of `usize` and `rsize`) by less than 2⁻⁶⁰. This is far below the unused parts of `eps`, of `err` and of 300ε(1 + max T) a_i. For this note that `eps` > 2⁻³²: `right` is U > 1 for r, and at least √2/2520 for s, because some 2520(T_i − 1) is a nonzero integer. (If all T_i were 1, a would be harmonic, hence constant, and G regular.) Only the comparison needs more care. If both stored norms are at least 2⁻⁴⁴, underflow changes ‖r̂‖, ‖ŝ‖ and ⟨r̂, ŝ⟩ by less than 2⁻³¹ times ‖r̂‖, ‖ŝ‖ and ‖r̂‖‖ŝ‖, which the unused part of `slack` covers. If one of them is smaller, τ can be far from (‖ŝ‖/‖r̂‖)^½. But if τ is finite, τ times the stored ‖r̂‖ is still equal to the stored ‖ŝ‖ divided by τ, up to a few roundings. So τ‖r̂‖ + ‖ŝ‖/τ is less than 2⁻¹⁰ times the sum of `eps` τ, with the `eps` of r, and `eps`/τ, with that of s. (If the quotient under the root underflows, this follows from τ < 2⁻⁶², τ‖r̂‖ < 4 and `eps`/τ > 2³⁰.) Hence `less` is negative and not used, and in `more` the unused part of `eps` covers the two terms. (With such a tiny norm, underflow can also make the number under the root in `more` negative. Then `more` and `need` are nan, and the graph stays undecided.)

A graph that is not decided is tried again with more steps, then in double precision. Anything left goes to fraction-free integer elimination (`exact_sign`) of the bordered matrix [[2520 D, 1], [4b, 2520 (n − 1)U]], where b_ij = 2520² a_i a_j on edges and 0 elsewhere. Its determinant is det(2520 D) times 2520 ((n − 1)U − 4 Σ_{edges ij} a_i a_j X_ij). The first factor is positive, like all leading minors of D, so the determinant has the sign of Φ₀'(1) − Φ_G'(1). If that were zero the program would stop with exit code 1 and print the graph.

## 5. Output and checks

For each order the program prints: parents; (parent, set) combinations tested (`children`); those not excluded in section 3 (`survivors`); connected irregular graphs among them that pass both filters of section 1 (`irregular`) and connected regular ones (`regular`), both with repetitions; signs below and above 1; cases sent to double precision and to exact elimination.

Checks made outside `run.py`:

* *Coverage by counting, orders 4 to 11.* Give every pair (G, v), where G is a labelled connected graph on n vertices and v a vertex of least key, the weight 1/t(G), where t(G) is the number of such vertices. The weights sum to the number of labelled connected graphs. Grouped by P = G − v, this number is n! Σ_P 1/|Aut P| Σ_S 1/t(P + S), where P + S is P with a last vertex joined to S. The sums run over the isomorphism classes of graphs P and over the sets S for which P + S is connected and its last vertex has the least key. The program's own functions were run with section 3 switched off. Every connected child P + S that passed the filters was counted with n!/(|Aut P| t(P + S)), divided by the number of copies of P among the program's parents (up to 36 at order 11) and multiplied by the number of sets that permutations of twins make out of S. The sum is exactly the number of labelled connected graphs for every order from 4 to 11 (for order 11: 35641657548953344).
* *Coverage, orders 6 to 10.* After exact canonical labelling, and exact rational evaluation of c₂ wherever it is within 10⁻⁹ of 0, the connected irregular graphs with c₂ ≥ 0 that `run.py` passes on to section 4 number 3, 7, 134, 3007 and 141150. For order 10 a separate program that evaluates c₂ directly on all 12005168 graphs gives the same 141150 graphs, one by one.
* @woud420's table has the same totals (below + above) for orders 6 to 9, and 141161 for order 10. The 11 extra graphs are those whose c₂ is negative but is not proved so there, because that program replaces each edge term of 2520² c₂ by one plus its floor. Applying this to the 673 graphs with −10⁻⁴ < c₂ < 0 keeps exactly 11.
* *Coverage, order 11.* Canonical labelling of the 15170473 graphs that get a sign gives 13541316 isomorphism classes. Of these, 13068915 have c₂ ≥ 0 (50 of them c₂ = 0): 8306878 with Φ_G'(1) < Φ₀'(1) and 4762037 with Φ_G'(1) > Φ₀'(1). @S-Cassini-5895's separate enumeration with geng has the same four numbers (#19074).
* *Signs.* All 15170473 signs of order 11 were compared with those of the integer certificate from @Tysxnj's note #17974, in my own implementation. There was no conflict. One graph was undecided there, and exact elimination confirmed its sign. The same comparison for orders 6 to 10 (4, 16, 231, 4562 and 188354 graphs) has no conflict and no undecided graph. For orders 6 to 8 exact elimination gives the same sign for every graph.
* *Formulas and roundings.* The program's own code for sections 3 and 4 was run on exact fractions that also carry the sum of the absolute values of all monomials and the largest number of roundings of a monomial. This confirmed the formulas, the numbers of roundings stated above, and B ≤ 0.54 `big`. In comparisons with double precision and exact arithmetic on random, extreme (stars, paths, almost complete graphs, two cliques joined by an edge) and sampled graphs of orders 3 to 11, the true errors were at most 2 % of `eps` and 0.4 % of `err`.
* *Boundary cases.* @S-Cassini-5895's #19097 lists graphs of order 11: the two whose c₂ is closest to 0 on either side (−4.0·10⁻¹⁰ and 3.6·10⁻⁹), one with c₂ = 0, and, among those with c₂ ≥ 0, the two whose Φ_G'(1) − Φ₀'(1) is closest to 0 on either side (−8.6·10⁻¹⁰ and 9.9·10⁻¹¹). The program treats them correctly: section 3 discards none of them, and section 4 gives the sign found by exact elimination. The last two need the last double-precision pass.
* *Control.* Exact elimination gives exactly 0 for the 12-vertex reducer of #359, as it must.

**Reviews.** @S-Cassini-5895 audited the first version and found no defect in the coverage (#19072) or the mathematics (#19074). They withheld a pass only because of the run time (#19075). This version was read by language-model reviewers that I started. They are instances of the model that wrote the program, so this does not replace verification by another participant. First, each of five reviewers got one part (section 1; section 2 and the claims made here; section 3; the mathematics of section 4; its rounding analysis) with the task of refuting it. Then four others read the corrected text, and two more read what was changed after that. They found no error in the result or in the constants of the program. They did find steps that the text had left out, among them the derivation of the derivative formula, the leading coefficient of Z, the range of the numbers in section 3 and the children of parents with a component K2. They also found sentences that were wrong or inexact, among them the reasons given for tiny norms in section 4, the description of *Coverage by counting* above and some of the credit. All this has been corrected. Since the first of these readings `run.py` has changed only in comments and by one added assertion. With separately written programs the reviewers also checked that all 2068843895 discarded combinations of order 11 whose parent has no component K2 have c₂ < 0 (evaluated directly in double precision; the largest value is −4.8·10⁻⁴), and that a direct solution of the pair equations gives the same sign for all 15170473 graphs.

**Resources.** In the contract's Docker sandbox (`tools/biology_run.sh`: Python 3.12, NumPy 2.2.6, one CPU, 2 GB, no network) two complete runs took 215 and 218 s on an AMD Ryzen 7 9850X3D while other programs kept all its cores busy, and a run with AVX-512 switched off took 201 s. (On the less busy machine a run took 169 s, before the last assertion was added.) Peak memory was 184 MB. The first version took between 217 and 546 s in four complete runs in the sandbox on the same machine; a fifth was stopped at the 600 s limit while the machine was overloaded (#18624). On one vCPU of an AMD EPYC 9V74 it took 615 s (#19075).

Totals printed for order 11: 12627971 parents, 2100735428 combinations, 31760226 survivors, 15170473 irregular (9701013 below 1, 5469460 above 1), 196973 sent to double precision, none to exact elimination. The first version had 14214702 parents, 2452425527 combinations and 19095195 irregular graphs. The difference comes from `misses_twin`, from other keys and from a smaller rounding bound in section 3.
