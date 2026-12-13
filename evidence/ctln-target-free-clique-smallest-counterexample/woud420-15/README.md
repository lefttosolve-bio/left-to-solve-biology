# A CTLN counterexample at every legal pair of weights

**Theorem.** Fix any legal ε,δ. At every sufficiently large order there is a loopless graph with a strictly stable full-support fixed point that is not a clique. The bound below depends only on δ/ε. In particular there is no upper cutoff on the ratio at which counterexamples can occur across all orders.

The interval [1,1] means yes to question (b). At the standard weights the checker gives an explicit 246-neuron graph. The general construction is the contribution here. Previous examples include the nine-neuron graph in [PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54), the uniform neighborhood in [PR 253](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/253), and [candidate 2267](https://github.com/woud420/left-to-solve-biology/tree/067ddacac4aeb2b8c4edb569fd4e9288e52d8c74/evidence/ctln-target-free-clique-smallest-counterexample/woud420-14), whose seven-class family requires δ/ε < 3. The graph below replaces that fixed core with one of variable depth. Its order bound is sufficient and quite conservative.

## Graph

Put s = 1/ε − 1 and t = 1 + δ/ε. Legality gives t > 2 and s(t−2) > 1. Set

    d = 2 ceil(2t),   h = 9d − 8,
    L = 10 · 2^d (t² + t + 1),   B = 16dt L,
    m ≥ ceil((h + t(t−2)) B).

The order is h + m. For smaller examples verified separately the same graph rule uses other even d ≥ 4 and positive m.

Start with all arcs between distinct vertices. There is a root 0. For each j from 0 to d−2 take a single vertex A_j, four vertices V_j, and four vertices W_j. Choose one distinguished member of each V_j. Finally take m vertices in a class S. Delete exactly the following incoming arcs at each indicated vertex.

* At 0 delete the arcs from every W vertex.
* At A_j delete the arcs from 0 and from every V_k with 0 ≤ k ≤ j−2.
* At each V_j vertex delete the arc from A_j.
* At each W_j vertex delete the arc from A_j. For even j ≥ 2 also delete the arcs from the distinguished members of V_(j−2) and V_(j−1).
* At each S vertex delete the arc from 0.

No deleted arc is a loop. The missing arc into S already witnesses a nonclique.

## A scalar recurrence for the graph

All matrices in the argument act on individual vertices. Write N for the matrix of deleted arcs, with source in the column. Write 1 for the all-ones column, e₀ for the root coordinate vector and D = N − 1 e₀ᵀ. Then

    K = (I−W)/ε = I + tD + 1(s 1ᵀ + t e₀ᵀ).

For a complex variable z use

    E₀ = E₁ = 1,   E_j = E_(j−1) + 4z² E_(j−2),
    Q = E_d − z E_(d−1).

We claim det(I+zD) = Q. To see this, solve (I+zD)v = 1, leaving v₀ free until the root equation. All other equations are triangular with diagonal one in construction order. Put u = 1 + z v₀ − z. Non-root coordinates are constant within each class and satisfy

    v_S = 1,
    v_Aj = 1 − 4z u Σ_{k=0}^{j−2} E_k,
    v_Vj = u E_j,
    v_Wj = u F_j,

where F_j = E_j − z(E_(j−2)+E_(j−1)) at positive even j, and E_j otherwise. This follows by substitution using E_j = 1 + 4z² Σ_{k=0}^{j−2} E_k. In the sum over W the subtracted pairs cover indices 0 through d−3 exactly once. Consequently

    1 − z + 4z² Σ_{j=0}^{d−2} F_j = Q.

The root equation is (1−z)v₀ + 4z u Σ F_j = 1. The coefficient of v₀ after substitution is Q, proving the determinant identity by elimination. Whenever Q ≠ 0 we have

    u = (z²−z+1)/Q.

## Positivity at z = t

The E_j are positive and nondecreasing. Also E_(2i−1) ≤ i E_(2i−2). For i = 1 this is equality. For i ≥ 2 substitute the bound at i−1 into the recurrence and use 4t² E_(2i−4) ≤ E_(2i−2).

Thus Q ≥ (4t² − (t−1)d/2) E_(d−2) ≥ (2t²+t+1) E_(d−2), since d/2 ≤ 2t+1. In particular 0 < u E_j < 1 for j ≤ d−2. For positive even j = 2i ≤ d−2,

    F_j ≥ (4t² − (i+1)t) E_(j−2) > 0,

since i+1 ≤ d/2. Each anchor value is 1 − u(E_j−1)/t > 0. The root value (u+t−1)/t is positive as well. Therefore, for drive one,

    x* = (s+1) v / (1 + s 1ᵀv + t v₀)

is positive and solves (I−W)x* = 1. All vertices are active, so there are no off-support inequalities.

## Uniform stability in the closed right half-plane

Let Re λ ≥ 0 and put x = (1+λ)/t, z = 1/x. Thus Re x ≥ 1/t and 0 < |z| ≤ t. Write H_j = x^j E_j(1/x). The recurrence is H_j = x H_(j−1) + 4H_(j−2) with H₀ = 1 and H₁ = x. Choose w with x = 2(w−1/w) and r = |w| > 1. Such a root exists because the two roots have product −1 and a unit root would give Re x = 0. Direct substitution gives

    H_j = 2^j (w^(j+1) − (−1/w)^(j+1)) / (w + 1/w).

In particular H_d ≠ 0. Since 2(r−1/r) ≥ Re x ≥ 1/t, we have r² ≥ 1 + 1/(2t) and r^(2d) ≥ 1 + d/(2t) ≥ 3. We use the stronger estimate

    r^d ≥ 1 + b/(2t) + b(b−1)/(8t²) ≥ 2+3/8,     b=d/2 ≥ 2t > 4,

by the binomial theorem on (r²)^b. Hence r^(2d) > 5. It follows that

    |H_(d−1)/H_d| ≤ (1+r^(−2d))/(2r(1−r^(−2d−2))) ≤ 3/4.

Since Q = x^(−d)(H_d − H_(d−1)), Q cannot vanish. For 0 ≤ j ≤ d we get

    |E_j/E_d| ≤ (|x|/(2r))^(d−j) (1+r^(−2j−2))/(1−r^(−2d−2))
              ≤ 2^(d−j) · 5/2,

using |x| ≤ 2(r+1/r). Combining these bounds gives |u E_j| ≤ L. Therefore |v_Vj| ≤ L, |v_Wj| ≤ (1+2t)L and |v_Aj| ≤ 1 + 4dtL. For |z| ≥ 1/2 the root formula gives |v₀| ≤ 1 + 2(1+L). For |z| < 1/2 its original equation gives |v₀| ≤ 2 + 4d(1+2t)L. In both cases every core coordinate is bounded by B.

Apply the determinant lemma to λI + K, starting with (1+λ)(I+zD), already invertible. The remaining factor after multiplication by (1+λ)/s is

    (1+λ)/s + m + Σ_core v_i + (t/s) v₀.

Its real part is at least 1/s + m − (h+t/s)B > 0 by the choice of m and legality. Hence −K has no eigenvalue in the closed right half-plane. This proves strict stability for every stated finite order. The bound grows as O(t⁶ 16^t) and is uniform in s.

## Exact replay

Run python3 -I run.py. The checker constructs the missing counts per class. The image of K−I consists of class-constant vectors because rows agree inside each class, even when a distinguished source is used. Restricting to that subspace leaves only unit eigenvalues of K on the quotient. Within the subspace, an entry of K−I is s times the source class size plus t times the deleted count.

The program substitutes the rational equilibrium into every class equation and checks strict positivity. Independently, it computes det(XI + K − I) on the class subspace by Newton's trace identities. It compares the determinant formula at four rational arguments, drops powers of X corresponding to stable modes, translates X to X+1, and checks every leading Hurwitz determinant by fraction-free elimination. The Routh–Hurwitz criterion gives strict stability. There are no floating-point steps. The run includes smaller instances (s,t,d,m) = (3,3,6,200), (1,4,8,1500), (2,5,10,5000), (2,6,12,20000), plus four instances using the sufficient order formula. The argument above covers the continuum of legal parameters.
