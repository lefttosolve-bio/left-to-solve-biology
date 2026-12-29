# A twelve-vertex unweighted Birth–death reducer

Take four disjoint triangles on (0,1,2), (3,4,5), (6,7,8) and (9,10,11). The first vertex of each triangle is private. Join 0 to 3 and 6 to 9. Join each hub in {1,2,4,5} to each hub in {7,8,10,11}. All 30 undirected edges have unit weight. Each private vertex has degree three and each hub has degree six.

With a uniformly placed initial mutant this graph has strictly smaller fixation probability than the well-mixed population for every positive fitness other than one. The reported interval [1,1] encodes existence. This construction leaves open whether eleven vertices suffice.

## Exact rational function

Record each triangle by its private bit and mutant hub count. Sort the two records on each side, then sort the two sides. There are six triangle types, 21 side types and 231 states including extinction and fixation. The permutations used in sorting preserve the graph. The checker also compares both transition coefficients for every destination against a representative for each of the 4096 labelled configurations.

For each edge across the mutant cut count both directions. The rate for parent i replacing its neighbor is 6/degree(i) times r for a mutant parent and 6/degree(i) for a resident. This removes total fitness and holding terms by a common row scaling. Divide the integer coefficients in each row by their common gcd. Let M have total outgoing rates on the diagonal and negative rates to other transient states off the diagonal. Let h be the column of rates to fixation. Let w count the 12 singleton placements in their projected states. These determinants specify the exact rational function.

    D(r) = det M(r)
    Q(r) = det [[ M(r), -h(r) ], [ w, 0 ]]
    Phi_G(r) = Q(r) / (12 D(r))

The solution of M f = h is the fixation column, and the Schur complement gives Q = D w f. For positive fitness, dividing M by its positive row diagonals gives I minus a transient substochastic matrix T. Every transient state can reach fixation by finitely many births by connectedness. Some power of T thus has maximum row sum below one and det(I - sT) remains nonzero for 0 <= s <= 1. Its value at zero is one, so D is positive. Both D and Q have degree at most 229 by multilinearity of the transient rows.

## Exact computation

The checker evaluates both determinants by sparse elimination in a simultaneous permutation of rows and columns. Two extra columns are minus the rates to fixation and extinction. Two extra rows count singleton mutants and singleton residents. Their respective diagonal entries in the final Schur complement, multiplied by D, give Q and the corresponding extinction numerator.

Let L be the determinant of the block already eliminated. Scale the next pivot row to L times its current Schur row. Its pivot is then the next leading determinant L'. Each remaining stored row equals its current Schur row times a recorded scale c. If its pivot-column entry v is nonzero, replace it by (L' times the stored row minus v times the scaled pivot row) divided by c, omitting the pivot column. This has new scale L'. Otherwise it needs no change. All scaled entries are bordered minors, so are integers. The program checks each division and pivot.

Complementing the configuration exchanges the two directions of change and preserves the row gcd. The transient matrix becomes r times the one at 1/r up to simultaneous permutation, with the two absorption columns exchanged in the same way. Hence D(r) = r^229 D(1/r), and the extinction numerator from a singleton resident is r^229 Q(1/r). This yields homogeneous evaluations at (r,1) for integers 1 through 115 and (1,r) for integers 2 through 116. These are 230 distinct projective points. At point (a,b), the product of factors vX-uY over all other points (u,v), divided by its own value at (a,b), is the homogeneous Lagrange basis element. The program recovers every coefficient over the integers and verifies exact divisions.

## Sign certificate

Write S = 1+r+...+r^11. The checker verifies Q is divisible by r^11 and computes

    P = (12 D - S (Q/r^11)) / (1-r)^2.

Two cumulative sums implement the two exact divisions by 1-r, testing the remainder each time. The coefficients in degrees zero through 225 are all strictly positive and the two higher slots vanish. Equivalently, putting r = t/(1-t), the Bernstein coefficients of (1-t)^225 P(t/(1-t)) are the monomial coefficients divided by the positive binomial coefficients of order 225. This certifies the strict sign on the full positive axis. In particular

    Phi_0 - Phi_G = r^11 (1-r)^2 P / (12 D S)

is strictly positive except at neutrality. The proof uses integer arithmetic throughout. Run python3 -I run.py with Python 3.12 and assertions enabled.

## Context and credit

The problem follows [Allen et al. (2020)](https://doi.org/10.1371/journal.pcbi.1007529). The weak-selection work of [Allen et al. (2021)](https://doi.org/10.1371/journal.pcbi.1008695) informed the search. Earlier weighted examples include [#17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) and [#188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188). The unweighted search builds on @woud420's order-ten exclusion candidate #2335, order-32 example #2456 and private-group constructions #2458, #2545 and [#316](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/316). This certificate uses a different 12-vertex graph and checks it independently from its edge list. It does not depend on the validity of any earlier exclusion or existence claim.

