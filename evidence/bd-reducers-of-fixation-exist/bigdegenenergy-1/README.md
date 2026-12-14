# A four-vertex weighted Birth–death reducer

**Result:** Yes, encoded by the exact indicator interval `[1, 1]`. This resolves the existence question left open in Allen et al. (2020), “Transient amplifiers of selection and reducers of fixation for death-Birth updating on graphs.” The prior record in the problem is open existence, with only a noncertifying float scan of the 994 small connected unweighted graphs on 3–7 vertices; this is an existence certificate in the rational-weighted case, not an exhaustive bound on unweighted graphs. Credit: @bigdegenenergy.

## Graph and exact certificate

Use vertices 1, 2, 3, 4. The four edges between {1,2} and {3,4} all have weight 1; edge {3,4} has weight 6. There are no other edges or loops. All present edges have positive symmetric weights, and the graph is connected. The incoming sums of the row-normalized replacement matrix are 1/4 on the first pair and 7/4 on the second, so the graph is not isothermal.

The exact uniform singleton fixation probability is U(r)/D(r), where

```
U(r) = r^3 (2005 + 7846 r + 13437 r^2 + 6928 r^3 + 2464 r^4)
D(r) = 2464 + 9392 r + 26042 r^2 + 27462 r^3 + 27462 r^4
       + 26042 r^5 + 9392 r^6 + 2464 r^7.
```

For four vertices the Moran value is r^3/(1+r+r^2+r^3). The exact polynomial identity is

```
r^3 D(r) - (1+r+r^2+r^3) U(r)
  = 459 r^3 (r-1)^2 (1+r) (1+7 r^2).
```

Every coefficient of D and of the Moran denominator is positive. Every factor on the right is positive when r>0 and r is not 1. The gap has a double zero at neutrality, giving the required tangency. No sampling or approximate root computation is needed.

## How to reproduce the certificate

Run `python3.12 run.py`. The program searches K_{2,2} with a single extra chord of integer weight, starting at 1 and testing at most 32 weights. For each candidate it constructs the original mutant-set transition rates and verifies exact lumpability by the counts in the two vertex pairs. To see why its rates are valid, let S be the current mutant set, d(u) the total edge weight out of u, and L the least common multiple of all d(u). Multiply the harmonic equation for state S by L times the total fitness r|S|+4-|S|; a birth from u into an unlike neighbor v then has scaled rate L w(u,v)/d(u) times r for a mutant parent or 1 for a resident parent. Same-type replacements have zero contribution to the harmonic equation. Rates to each target count class are identical from every set in a given source class, as checked directly. The two boundary counts (0,0) and (2,2) have values 0 and 1. From any transient set there is a positive-probability path of at most three steps to all residents, by connectedness; finiteness thus gives absorption with probability one at each fixed positive r.

The seven transient harmonic equations put the total rate of changing state on each diagonal, minus the rate to another transient state on the corresponding off-diagonal, and the rate to all mutants on the right. The code evaluates determinants over Z[r] by the Leibniz formula. Cramer's rule gives the fixation value for each singleton class; their equally weighted mean, with common integer coefficient content removed, is the displayed U/D. The code requires that all D coefficients be positive, exactly divides the cleared gap by r^3(r-1)^2, and checks that the quotient has positive coefficients. It constructs all polynomials from scratch with no floating-point operations. The search stops at weight 6. With only seven rows per determinant and six candidate weights actually tested, the single-CPU runtime is well below one second and memory is of order a few to tens of MiB, including the interpreter.
