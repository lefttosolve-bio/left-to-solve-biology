# Two continuation types for the four-letter Chvátal–Sankoff upper bound

We consider two independent strings of independent uniform letters from an alphabet of size four. Only the upper bound changes. Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6.

## Attribution and scope

We use [Smart-turtle’s #1083](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1083) at 4b1c308728eb28e1c3dd06e0575b9ddd58b3c592 for profile construction, tie detection, path counting and logarithm enclosures. The profile cover and inherited lower certificate follow [mrcoven94 #634](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/634), building on #602, #516 and #412. The earlier version of this contribution used a single price per tie pattern. Here the deletion law depends also on the preceding operation in backward time. The graph is unchanged. The transfer operator now has two components per profile.

## Backward sampling

Use the padded exact LCS table as in #1083. Delete a score-preserving single symbol whenever possible. If neither single preserves the score, take the forced match. At a tie use context S after a single deletion and M after a match, initially M. Read the latest two letters of the proposed deletion arm and the latest two of the opposite arm, newest first on each. Rename symbols by order of appearance. The table gives probabilities in thousandths.

| Pattern | Exchanged pattern | S | M |
|---|---|---:|---:|
| 0001 | 0100 | 999 | 999 |
| 0010 | 0111 | 990 | 10 |
| 0012 | 0122 | 990 | 10 |
| 0112 | 0120 | 990 | 990 |

Use the complementary probability for the exchanged pattern and 500 otherwise. Both tables are checked under all label permutations and arm exchange. For every fixed backward history the next probabilities sum to one, so induction gives unit mass for every input. A missed tie is charged one. A discounted single requires the same proof of a true tie as in #1083. The last two physical letters on each arm survive every projection, and operation type is invariant under swaps. No orientation information from a projected destination is needed.

## Transfer and boundary

Reverse the path and remove terminal singles. Unless empty, the retained path ends in a match. In backward time this resets the context for every retained deletion, independently of the removed suffix. The discarded histories up to that first forced match have total probability at most one for each input. The retained path determines the consumed prefixes as in #1083.

Index rows by profile i and first forward operation type T. For edge e from i to j, let w_e(U) be its cost given that the next forward operation has type U. Singles cost the triple price times the deletion charge, matches cost the tilt times both triple prices. Define

    (Bv)_T(i) = sum over type-T edges e from i to j of
                 [w_e(S) v_S(j) + w_e(M) v_M(j)].

Every letter and operation slot is counted, even with duplicate destinations. To start at length one, set g_S(i)=0 and g_M(i) equal to the sum of outgoing match prices. Then B^(r−1)g counts retained paths of length r ≥ 1, by conditioning on the next edge. This avoids imposing a fictitious terminal match on a profile with no available match.

The verifier requires v ≥ 0 and v_S(i)+v_M(i)>0 at every real profile. It checks Bv ≤ v, with zero weighted row sum wherever a component vanishes. An available match has positive cost independent of context and leads to a profile with positive component sum. Thus v_M(i)=0 implies g_M(i)=0. Finiteness gives g ≤ C v for some C, and monotonicity bounds every length uniformly. Empty paths contribute separately.

## Integer check

At scale D=10⁹, the two tables use upward integer rounding checked against exact fractions. The final pass checks the sum of at most twelve edge contributions per profile, each bounded by the largest integer price times the component sum cap 2³¹. This fits signed 64-bit arithmetic. Only the final vectors matter. For positive components use the maximum R of one plus the integer quotient of row sum by component. Zero components are checked separately. Scale the original triple prices by D/R and the original tilt by R/D, multiplying every edge by D/R. This gives the required vector inequality.

For the resulting prices c and tilt A, the verifier checks A>1 and 4 max c ≤ 1. Each missing suffix of length b costs at most (4 max c)^b after summation. The path argument of #1083 bounds the expectation of A raised to the LCS length times the product of 4c over all symbols by a constant times 2n+1. Taking logarithms by Jensen and using triple frequencies (1,3,3,3,6)/16 gives

    8 γ₄ log A ≤ Σ fᵣ log(1/(4cᵣ)),    f = (1,3,3,3,6).

The inherited rational logarithm bounds give a strict outward upper endpoint.

## Result

On the same 11,800,000 profiles as the previous version, the two-component check gave R = 999895035 and an upper endpoint of 0.6727656583 in 303 seconds on one Docker CPU. The previous single-component run gave 0.6727865982. The filed ceiling 0.672766 allows a small margin for differences between builds. The inherited lower bound 309/500 is unchanged.
