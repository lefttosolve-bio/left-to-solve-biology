# Exactly two clique weights reduce fixation on this six-vertex graph

Take two nonadjacent vertices A and four vertices B spanning a clique. Join each A to every B by an edge of weight 1. Give all six edges inside B the same weight w > 0. Under Birth–death updating, with one mutant placed uniformly, this graph strictly reduces fixation relative to the well-mixed population for **every positive fitness r other than 1 if and only if w = 2 or w = 14/27**. For the second graph, multiplying all weights by 27 gives integer weights 27 and 14.

Either graph answers the existence question. The submitted interval [1,1] encodes “yes” as in the earlier four-vertex examples. PR #17 established weighted existence and PR #164 gave a minimum-order result and a classification on four vertices. Here the new result is a complete classification for this six-vertex family. [Original problem](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) · [PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) · [PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164)

## Exact fixation function

Let i and j count mutants in A and B. There are 13 transient pairs, ordered lexicographically. The absorbing pairs (0,0) and (2,4) have fixation probabilities 0 and 1. The weighted degrees are 4 for A and 2+3w for B. Omit self-replacements and cancel the common total-fitness denominator from the first-step equations. Multiplying the rates by 4(2+3w) gives the following four entries in row (i,j).

| Destination | Scaled rate |
| --- | --- |
| (i+1,j) | 4r(2−i)j |
| (i,j+1) | r(4−j)[(2+3w)i+4wj] |
| (i−1,j) | 4i(4−j) |
| (i,j−1) | j[(2+3w)(2−i)+4w(4−j)] |

For rational w = u/v the program multiplies all entries by v to keep them integral at integer r. It checks the quotient directly by enumerating directed replacements in all 64 labelled configurations. At w = 1 and 2 the checks at r = 1 and 2 determine the scaled rates identically, since they are affine separately in w and r. It repeats the check at the second witness 14/27.

Form M with total exit rate on the diagonal and negative transient rates off the diagonal, and let h consist of the rates to full fixation. Set D = det M and let Dₐ and Dᵦ be the determinants with h substituted for the columns (1,0) and (0,1), respectively. The exact rational function is

    Φ(r) = S(r)/(6D(r)),       S(r) = 2Dₐ(r) + 4Dᵦ(r).

The program prints numerator and denominator coefficients in ascending powers for each of the two witnesses. Connectedness and positive rates for r>0 give a positive-probability path to absorption from each transient state. The finite chain therefore has a unique absorption solution. The code computes these determinants by fraction-free integer elimination and reconstructs the polynomials at 14 distinct integers. The determinant size bounds the degree by 13, so the reconstruction is an identity. Sampling at r=0 is only polynomial evaluation and needs no probabilistic interpretation.

## Why the list is complete

Write G = Φ₀−Φ, where Φ₀ = r⁵/(1+r+r²+r³+r⁴+r⁵). At neutrality Φ₀(1) = Φ(1) = 1/6. If G is positive on both sides of 1, then G′(1)=0. With the common real-parameter scaling of the table and with primes denoting fitness derivatives, the neutral derivative has numerator

    12 D(1,w) G′(1,w) = 5 D(1,w) + 2[D′(1,w) − S′(1,w)].

This polynomial in w also has degree at most 13, as does the neutral identity S(1,w)−D(1,w). The program reconstructs them from 14 integer weights, checks the neutral identity and exactly divides the derivative numerator by (w−2)(3w−2)(27w−14). All nonzero coefficients of the remaining polynomial have the same sign, so it has no positive real zero. At the third root w=2/3 the degrees are equal. Across every mutant/resident cut the forward and reverse sums of edge weights coincide, giving the usual up-to-down ratio r and hence Φ=Φ₀. This proves necessity for all real w>0.

## Why both candidates work for every fitness

For each candidate, D has nonnegative coefficients and is positive for r>0. Form the exact gap numerator 6r⁵D − (1+r+⋯+r⁵)S. Divide twice by r−1 with zero remainder and call the resulting polynomial Q of degree at most d. On 0<r<1 use r=t/(1+t) with t>0, and on r>1 use r=1+t. The program expands (1+t)ᵈQ(t/(1+t)) and Q(1+t). In both expansions every coefficient is nonnegative and at least one is positive. This establishes the strict inequalities on both open intervals, including arbitrarily near neutrality. The transformed coefficients also give Bernstein positivity certificates after homogenization.

Reproduce with Python 3.12 by running `python3 -I run.py`. The computation uses only integers and rational numbers from the standard library. It includes no random or floating-point tests.
