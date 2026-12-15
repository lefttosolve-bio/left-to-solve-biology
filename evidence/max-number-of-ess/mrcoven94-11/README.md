# 1,285 certified ESSs for 18 strategies

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), the interval encloses the maximum over symmetric rational payoff matrices of order 18.

$$1285 \le U_{18} \le 20046.$$

The lower endpoint improves the catalog's 1,164 by 121 and [woud420's candidate 2593](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5)'s 1,267 by 18. The upper endpoint uses triangle exclusion and a count of families of complementary sets. Sperner alone gives 48,620. The exact maximum and the asymptotic growth rate remain open.

## How I found the matrix

I used the matrix and support list for 18 strategies in candidate 2593 as a starting point and followed its simplex section method. The new list keeps 1,203 supports, removes 64 and adds 82. All have size eight. With bit zero representing the first strategy, the following seven-element masks specify the changes.

    148582 214100 214114 50254 201892 49806 50289
    214177 83121 49841 70822 83030 37990 37542

For each mask H, toggle membership of every eight-element superset of H in the list. The checker embeds the resulting list and the new matrix in full.

For discovery I initialized a seven-row constraint matrix G from the negative eigenspace of the starting matrix and a reward R from its positive part. I moved selected seven-column submatrices of G across singularity by changing their smallest singular component. I then varied G and R together. For C equal to G with a row of ones inserted first, the numerical search solved $C_S x=e_1$ and $C_S^T y=R_{SS}x$ on each proposed support. It penalized small or negative coordinates of x and small or negative gaps $C_j^T y-R_{jS}x$ outside S. The final integer matrix comes from rounding $10^6(R-10^7G^TG)$. The search and its numerical accuracy play no role in either proof.

## Exact lower bound

Run `python -I run.py` with Python 3.12. The verifier needs only the standard library. It checks symmetry, mask range, cardinality, distinctness and every pair for containment. It solves each face separately.

For support S let b be its last index and E have columns $e_i-e_b$ for the remaining indices. Write $x=e_b+Eu$. The stationary equations become

$$Hu=E^TAe_b,\qquad H=-E^TAE.$$

Fraction-free elimination on the augmented system uses the Bareiss identity. At each step the updated entries are bordered minors, obtained by dividing the cross product by the previous leading determinant, initially one. Every division is checked. All leading determinants are strictly positive, so H is positive definite by Sylvester's criterion. This proves uniqueness and strict negative curvature on the face tangent space.

With $D=\det H>0$, integer back substitution recovers $Du$ and hence $z=Dx$. The code checks $\sum z_i=D$, positivity exactly on S, zero elsewhere, equal active entries of Az and strictly lower entries everywhere else. Thus the exact equilibrium is $z/D$ with common payoff $(Az)_b/D$.

On the face, strict concavity gives strict local maximality. For a nearby point with outside mass t, write it as $(1-t)p+tq$ with p on the face and q supported outside. At zero the derivative in t is $2(q^TAp-p^TAp)$, uniformly negative for p close to x by the strict gaps and finiteness. The quadratic coefficient is uniformly bounded. Hence small positive t strictly lowers the payoff from its value at p. No boundary ties or rounding tolerances enter this certificate.

## Upper bound for every symmetric game

Consider all strict local maxima, allowing inactive ties. A maximum in the relative interior of a face forces negative definiteness on its tangent space. Otherwise restriction to some line through the maximum is flat or curves upward. Strict concavity on that face rules out another local maximum anywhere on it. In particular the supports are an antichain and each occurs at most once. A full support gives a count of one, so assume every support is proper.

### Triangle exclusion

For every set T, at most two supports can be obtained by deleting one element from T. Here is a direct proof for symmetric matrices.

Write $Q(d)=d^TAd$. Between two distinct strict local maxima x and y, the restriction to their segment has strict maxima at both ends. This forces $Q(y-x)>0$. Suppose three such points lie on three different facets of the simplex on T, each with its full facet support. On the sum-zero space over T, Q is negative definite on a codimension-one subspace by the first facet. It has a positive direction by the segment argument. After a linear coordinate change it therefore has the form $s^2-\lVert u\rVert^2$.

Use one common origin in the affine span and order the three points by s. Their s coordinates are distinct. From the middle point take the two displacements to the others. Their s components have opposite signs and each has magnitude greater than the norm of its u component. Both displacements are positive in the original coordinate missing from the middle support. Scale each by a positive factor to make that coordinate one. Subtracting the scaled displacements now gives a vector tangent to the middle facet. Its Q is positive by the triangle inequality, contradicting negative definiteness there.

### Counting complements

Put $N=18$. Take the complements of the supports in the full ground set. These form an antichain of nonempty sets of size at most $N-1$. By triangle exclusion, for any P there are at most two members of the form $P\cup\{i\}$ with i outside P. Both properties persist when we keep only members containing a fixed P and delete P from them, or restrict the available elements.

The recursion works with p fixed elements already deleted, m available elements and nonempty residual sets of size $s<N-p$. Give each such set weight

$$W(p,s)=N!\,s!/(p+s)!.$$

At the root every weight is $N!$. The identities
$W(p,s)=s W(p+1,s-1)$ and
$W(p,s)=2\binom{s}{2} W(p+2,s-2)$
allow counting a set through all its elements or all its unordered pairs, respectively, when the residual size stays positive.

Let U and B denote the bounds computed by `unrestricted` and `no_singles`. In U there are at most two singleton members. If there are t, their elements cannot occur in any other member by the antichain property. Maximize $tW(p,1)+B(p,m-t)$ over the allowed t.

In B the two-element members form a simple graph of maximum degree two by triangle exclusion. Every larger member is an independent set of this graph. For a fixed graph count its edges with weight $W(p,2)$ each. Bound the total weight of larger members in two ways.

1. For each vertex i, keep larger members containing i and delete i. No neighbor of i can remain and each residual set has size at least two. Sum $B(p+1,m-1-\deg i)$ over vertices.
2. For each nonedge ij, keep larger members containing both ends and delete both. Neither their endpoints nor any neighbor of either endpoint can remain. Sum $2U(p+2,m-2-|N(i)\cup N(j)|)$ over nonedges, where $N(i)$ is the neighbor set.

The weight identities give full coverage in each sum. Use the smaller bound, add the edge contribution and maximize over graphs. The recursion returns zero when the minimum size cannot occur. These operations give upper bounds by induction on the number of available elements.

Every component is a path, an isolated vertex or a cycle of length at least three. `components` enumerates every partition of m into component sizes and all valid path or cycle choices. `profiles` merges only cases with identical edge count, degree histogram and nonedge histogram by neighbor union size. Those data determine both sums. At the root the computed bound divided by $18!$ is $1102569/55$. Taking its floor gives 20,046. All weights and intermediate calculations in the program are integers.

## Credits and scope

The historical context includes Maynard Smith & Price (1973) on evolutionary stability, Vickers & Cannings (1988) on ESS patterns, Bomze (1992) on ESS detection, and Broom, Cannings & Vickers (1993) on the number of local maxima of a constrained quadratic form. The finite benchmark comes from [Bomze, Schachinger & Ullrich (2018)](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf). The direct starting data and section search idea are due to woud420 as linked above, including the earlier grid work credited there.

I checked the claims and READMEs of the following open contributions in [lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology). The growth-rate intervals concern a different quantity from this finite count.

- jaykobdetar contributed [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- mrcoven94 contributed [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).
