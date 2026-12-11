# Three minimal nonclique CTLN topologies

Across the entire legal parameter region, exactly three nonisomorphic six-vertex digraphs admit a linearly stable positive full-support equilibrium and are noncliques. No smaller nonclique does. This is an exact integer and rational computation. The claim interval refers to the global minimum order. The standard parameter pair has a separate minimum.

Encode missing arcs into vertex \(i\) by the bits of row \(i\), with bit \(j\) representing the absent arc \(j\mathbin{\to}i\), and all diagonal bits zero.

| Missing-arc rows | Legal \(\varepsilon\) | Legal \(\delta\) |
|---|---:|---:|
| (8, 8, 24, 48, 33, 22), Geneson | 1/41 | 16/615 |
| (8, 8, 24, 48, 34, 22) | 1/41 | 16/615 |
| (8, 12, 24, 48, 33, 21) | 15/511 | 480/15841 |

The checker verifies stability, positivity and nonzero principal determinants and Cramer numerators at all three rational witnesses. It checks every nonempty induced subset for the latter two properties. [Geneson's example](https://arxiv.org/abs/2607.21396) · [Earlier exact five-vertex exclusion, PR #63](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/63)

The first two digraphs have identical characteristic and permission polynomials, so they have the same full-support stability region. For the third, put \(w=\delta/\varepsilon-1\). It has a positive stable full-support equilibrium at every legal pair with \(0<w<w_*\), where \(w_*\) is the unique positive root of
\[
1-10w-23w^2-19w^3-7w^4-w^5=0.
\]
The checker brackets \(w_*\) between 0.08302480385504 and 0.08302480385505. The polynomial is strictly decreasing on the positive axis and is one of the equilibrium numerators. On \(0\le w\le0.084\) all other permission conditions and all stability conditions are strictly positive for every legal value of the second parameter. The checker proves this by viewing them as polynomials in the nonnegative second parameter, with every coefficient strictly positive in the Bernstein basis over that finite \(w\) interval. Thus the third digraph's phase boundary in the legal region is a loss of strict positivity.

## Completeness

Every stable nonclique support restricts to a positive stable full-support equilibrium on its induced graph. A clique with an outside target cannot support a fixed point, because the target receives strictly positive net drive. A minimal counterexample can therefore be sought among nonclique full-support graphs.

At each order, the checker covers every labelled graph of order one smaller by explicitly marking all relabelings of each representative in a binary array indexed by the off-diagonal adjacency word. It then tries both independent sets of incident arcs of a new vertex. Deleting a vertex from any target graph yields one of the marked smaller orbits, so at least one extension represents each isomorphism class. The surviving rows are canonically relabeled using the pair of in-degree and out-degree as the primary vertex order and exhausting permutations within each tied class. The three positive results remain distinct after canonicalization.

## Exact tests

For the nonedge matrix \(N\) and all-ones matrix \({\bf J}\), set
\[
K=I+\beta N+\tau{\bf J},\qquad
\beta=1+\delta/\varepsilon=2+w,\quad
\tau=(1-\varepsilon)/\varepsilon=(1+r)/w.
\]
The legal domain is exactly \(w>0,\ r>0\). The active Jacobian is \(-\varepsilon K\). If \(Kx=\mathbf1/\varepsilon\) with \(x>0\), then \((I+\beta N)x=(1/\varepsilon-\tau\sum_i x_i)\mathbf1\). The scalar on the right is positive because \(I+\beta N\) is nonnegative with positive diagonal. A vertex with zero missing in-degree and positive missing out-degree is impossible. Its own coordinate equals that scalar, so it sends more than the scalar into a receiving row.

Write \(s,b\) for the counts of unordered pairs with one and two missing arcs, respectively. The second coefficient of \(\det(zI+K)\) is
\[
\binom n2(1+2\tau)-\beta\tau(s+2b)-\beta^2 b.
\]
Hurwitz stability requires this to be positive. Since \(1/\tau < \beta-2\), it follows that \(s+2b<\binom n2\).

Cramer's rule makes each equilibrium numerator a coordinate of \(\operatorname{adj}(I+\beta N)\mathbf1\). The \(\tau\) contribution to a Cramer determinant vanishes because it can be subtracted using the replaced column. Stability gives a positive denominator, so every numerator must be positive. The Faddeev–LeVerrier matrices of \(N\) give these polynomials and the characteristic coefficients of \(N\). The determinant identity for a rank-one update then gives the coefficients \(P_k\) of \(w\det(zI+K)\) as polynomials in \(w,r\), with \(P_0=w>0\).

The first screen uses fixed-width NumPy integers for matrices of order at most six. The entries of the \(k\)th Faddeev–LeVerrier coefficient matrix are sums of \(k\)-minors of a zero-one matrix. A determinant of a \(k\)-minor has magnitude at most \(k!\), with at most \(\binom{6}{k}\) summands in an entry. This keeps all matrix products and the shifted Bernstein basis calculation within their integer types. The subdivisions and the subsequent arithmetic use Python integers.

The remaining necessary conditions are positivity of the characteristic coefficients and leading Hurwitz determinants. For orders five and six an additional condition comes from the Hermite–Biehler theorem. The even and odd parts have distinct negative roots as polynomials in \(z^2\). Their quadratic and cubic discriminants are positive. A cubic with three distinct negative roots also satisfies the two strict Newton inequalities used by the checker.

Use \(x=w/(1+w)\), \(y=r/(1+r)\) to cover the positive quadrant by the interior of a unit square. Multiplying by the appropriate powers of \(1-x,1-y\) leaves the signs unchanged and gives a polynomial on that square. Integer Bernstein coefficients are obtained by dividing each original monomial coefficient by the relevant binomial coefficients and clearing positive denominators. Powers of \(w\) and \(r\) common to a polynomial can be discarded first. If every coefficient of one necessary polynomial is nonpositive, the entire box is excluded. Integer de Casteljau subdivision covers the remaining boxes. A graph that reaches the bound on subdivision without exclusion causes the program to fail. The three witnesses are checked separately by the sufficient Hurwitz conditions and exact principal determinant and Cramer signs.

Run `python3 -I run.py` with NumPy. The output lists the surviving and excluded counts by order, the three witnesses and the rational isolation of the third phase boundary, then prints `{"interval":["6","6"]}`.

## One legal parameter pair for every order from six

For every integer \(n\ge6\), some \(n\)-vertex CTLN at the same rational pair
\[
(\varepsilon,\delta)=(1/43,\;85/3569)
\]
is globally nondegenerate and has a positive linearly stable full-support equilibrium on a nonclique. The proof uses exact integer arithmetic. At order six it uses Geneson's topology. [Geneson's example](https://arxiv.org/abs/2607.21396)

The nonedge row words for orders six and seven are, respectively,
\[
(8,8,24,48,33,22),\qquad (0,16,16,48,96,66,44).
\]
Bit \(j\) in row \(i\) denotes the absent arc \(j\to i\). For order \(n\ge8\), take the eight-class matrix with row words
\[
(64,128,32,32,96,192,132,88).
\]
Let \(n=6+2k+r\) for \(k\ge1\) and \(r\in\{0,1\}\). Use class sizes \((k+r,k,1,1,1,1,1,1)\). Inside any class all distinct vertices are mutually adjacent. Between classes each arc is present or absent according to the given nonedge matrix.

### Stability and permission

Set \(s=(1-\varepsilon)/\varepsilon=42\), \(t=1+\delta/\varepsilon=168/83\), and \(D=83\). Legality follows from \((t-2)s=84/83>1\). The active equilibrium matrix divided by \(\varepsilon\) is \(I+s{\bf J}+tN\). Its within-class differences have eigenvalue one. On class-constant vectors, the rescaled quotient has entries
\[
A_{ij}=D\delta_{ij}+(Ds+DtN_{ij})w_j,
\]
where \(w_j\) is the size of class \(j\) and \(\delta_{ij}\) is the Kronecker delta. The active vector field's eigenvalues are those of these blocks multiplied by negative factors. Thus positive stability of \(A\) is sufficient. A positive solution of \(Ax=\mathbf1\) lifts to a full-support equilibrium after positive rescaling.

For each remainder \(r\), the change in the quotient with respect to \(k\) has rank one. Both varying columns of \(N\) are zero, and the coefficient in each of those columns is \(Ds\,\mathbf1\). Multilinearity gives characteristic coefficients affine in \(k\). The \(j\)th leading Hurwitz determinant is a polynomial of degree at most \(j\). Cramer's numerators are constant in \(k\), since in the determinant with one column replaced by \(\mathbf1\), any remaining variation is a multiple of that replacement column.

The checker computes each leading Hurwitz determinant by integer elimination and the first \(j+1\) forward coefficients from the finite differences at \(k=1\). All are strictly positive. The binomial coefficients in the Newton expansion are nonnegative for every integer \(k\ge1\), so all Hurwitz determinants are strictly positive on both remainder classes. The Cramer numerators and the characteristic constant give positive coordinates. The checks for orders six and seven use the same criterion on their full matrices. Since the finite list of tested coefficients is strictly positive and the degree bounds hold for nearby parameters, the full-support stability and positivity also hold on one open neighborhood of this pair for all orders simultaneously.

### Global nondegeneracy

In the full matrix \(D(I+s{\bf J}+tN)\), \(D\) is odd and \(Ds,Dt\) are even. The matrix reduces to the identity modulo two, as does every principal matrix. Replacing one column by ones leaves determinant one modulo two. Therefore every principal determinant and every Cramer numerator is nonzero at the displayed rational pair, at every order in the construction.

The sandbox checker replays this construction before emitting the final claim.

## Complete parameter region for the two shared-polynomial topologies

Let \(w=\delta/\varepsilon-1,\ r=w(1/\varepsilon-1)-1\), so a pair is legal when \(w,r>0\). The first two topologies are stable and strictly positive for all \(r>0\) when \(0<w\le w_0\), where \(w_0\in[0.12716136779761,0.12716136779767]\). For \(w_0<w<w_1\), they are stable and strictly positive exactly when \(r>R(w)\). Here \(R(w)\) is the unique positive \(r\)-root of the fifth leading Hurwitz determinant, and \(w_1\in[0.16635502784912,0.16635502784917]\). The boundary is strictly increasing from zero to infinity. At \(w\ge w_1\), neither topology is stable and positive for a legal \(r\). The third topology is confined to \(w<0.08302480385505<w_0\). With the complete graph classification, this is the exact region where the minimum is six.

The exact Sturm checker isolates each Hurwitz coefficient's root and checks their order. The fifth determinant has one coefficient sign change in the transition strip. The third and fourth leading Hurwitz determinants remain positive above its zero curve. The checker proves their signs at the curve via their Sylvester resultants with the fifth determinant. It reconstructs each resultant over integer polynomials by Bareiss elimination, multiplies the supplied factors and certifies their nonvanishing in the entire transition strip by Sturm variations. Beyond the upper endpoint, a nonpositive fifth or fourth determinant excludes the entire remaining permission interval. The decreasing coefficient signs in the transition imply the monotonicity of \(R\).

## A region with exact minimum seven

Append a sink with missing incoming mask \(8\) and no missing outgoing arcs to each of the two six-vertex graphs with shared polynomials. The extensions have identical permission and stability polynomials. They work at every legal \(r>0\) for \(0<w\le a_0\), with \(a_0\) enclosed in [0.21251428231713,0.21251428231718]. For \(a_0<w<a_1\), they work exactly when \(r>S(w)\), where \(S(w)\) is the unique positive root of the sixth leading Hurwitz determinant and increases strictly from zero to infinity. The endpoint \(a_1\) is enclosed in [0.27474704986889,0.27474704986895]. Exact coefficient root ordering and the Sylvester resultants with the fourth and fifth determinants verify this phase boundary. This proves the minimum is seven wherever these witnesses work and the six-neuron phase test above excludes order six. In particular every legal \(r>0\) works when \(w_1\le w\le a_0\).

At every pair where these seven-neuron witnesses work, there is a stable positive nonclique at every order \(n\ge7\). Keep the original six vertices and add \(m=n-6\) sinks. For \(m=1,2,3,4\), give all sinks missing incoming mask \(8\). For \(m=b+5k\) with \(b\in\{5,6,7,8,9\}\), give \(1+k\) sinks mask \(24\) and the rest mask \(8\). The sum of the sink coordinates defines a seventh quotient coordinate and within-sink differences have scaled eigenvalue one. Only one quotient row varies with \(k\), so each \(j\)th leading Hurwitz determinant has degree at most \(j\). Forward differences and exact Bernstein inequalities certify them over \(0<w\le 0.25,\ r>0\) and over \(0.127\le w\le0.27475,\ r\ge1\) for every order from eight. At \(w=1/4\) the seven-neuron boundary is already above \(r=1\), so these regions cover the whole seven-witness region. The same construction works at every order from eight throughout \(0.1663\le w\le0.32,\ r\ge50\).

The proof concerns these two seven-vertex graphs and the explicit larger witnesses. The exact exclusion through six is the part checked by a complete topology census.

## The minimum on the entire region below the cubic permission ceiling

A different seven-neuron graph (8, 21, 24, 48, 33, 6, 8) works at every legal \(r>0\) throughout \(0<w<\omega\), where \(\omega\in[0.32471795724472,0.32471795724477]\) is the unique positive root of \(1-2w-3w^2-w^3=0\). Its third equilibrium numerator is the product of that cubic and \(w^2+4w+5\). Exact Sturm tests give strictly positive signs for all other permission and stability conditions through the ceiling. Thus the minimum is six exactly in the six-vertex region above, and seven at every other legal pair below \(\omega\).

At every legal pair with \(0<w<\omega\), one can also realize a stable positive nonclique at every order \(n\ge7\). Use the core (8, 21, 24, 48, 33, 6), and give the single additional sink mask \(8\). For two sinks use masks \(6,8\), and for three use \(8,32,32\). For \(m=n-6\ge4\), use \(\lfloor(4m+4)/9\rfloor\) sinks with mask \(8\) and the rest with mask \(6\). Their individual equilibrium numerators have the same cubic permission ceiling. The quotient on the core and the sum of the sink coordinates changes in one row on each residue class modulo nine. The forward-difference Hurwitz proof certifies all nine tails and each of the finite cases. This result strengthens the portion of the legal quadrant covered by the previous seven-neuron constructions.
