# Exact minimum for a 100-leaf tanglegram

The interval is for this matching's minimum. It implies gamma(100) >= 2318. This is a separate finite example of the construction in #2136. No finite calculation verifies the asymptotic proof. Compare #384, #1378, #1421, #1941 and the sign reductions of Czabarka, Liu and Szekely (arXiv:2307.04309) and biology PRs #128 and #129.

Both trees use the same Newick string. Left leaf i matches right leaf MATCH[i], indexed from zero. Each pair of edges contributes +1 for agreement of reference orders and -1 otherwise to the edge joining its two lowest common ancestors. Only flipping one of these ancestors negates its sign.

To maximize agreements minus disagreements, eliminate a minimum-degree sign, summing the factors containing it and taking the better of its two choices for each assignment to its surviving neighbors. Other factors are independent of that sign. This preserves the maximum by induction. Table masks use the first variable as low bit. The largest neighborhood has size 15.

Back substitution attains the maximum 314 over 424 nonzero weights. A direct count of inversions confirms (4950 - 314)/2 = 2318 crossings. All arithmetic uses Python integers. There is no rounding tolerance.
