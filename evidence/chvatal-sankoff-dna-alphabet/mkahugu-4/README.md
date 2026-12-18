# A revised tie rule for the four-symbol Chvátal–Sankoff upper bound

For independent strings with independent uniform letters, this contribution concerns the upper endpoint only. The lower certificate 309/500 is inherited and is weaker than other proposed lower bounds.

## Provenance

I adapted [Smart-turtle's #1083](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/4b1c308728eb28e1c3dd06e0575b9ddd58b3c592/evidence/chvatal-sankoff-dna-alphabet/Smart-turtle-1/README.md), including the 11,800,000-state graph, tie detector, 44 refinement steps and integer verifier. The profile cover and lower certificate follow [mrcoven94 #634](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/2e7cd151b147556b85d1e4abd542f1b96f1b981a/evidence/chvatal-sankoff-dna-alphabet/mrcoven94-4/README.md), building on #602, #516 and #412. The change is a choice of probabilities in the existing proof.

## Why the revised probabilities work

Backtrack the exact longest common subsequence table after common 00 padding. When either of the two single deletions preserves the score, use a preserving deletion. With no such deletion a match is forced. When both preserve the score, read the newest two letters of the proposed deletion arm followed by the newest two of the opposite arm, newest first on each. Rename symbols in order of appearance. The probabilities for 0001 and 0100 are 990/1000 and 10/1000. For 0112 and 0120 they are 685/1000 and 315/1000. Keep 0010 and 0111 at 490/1000 and 510/1000. All other patterns receive 1/2.

Exchanging arms pairs the probabilities to sum to one. Relabeling preserves them. Thus every input still distributes exactly unit mass among histories. The checker tests all 256 tuples under all 24 permutations. As in #1083, only a proved tie receives a discounted charge. The two newest letters on each side survive projection, and undetected ties are conservatively charged one. The graph and its edge multiplicities are unchanged by this choice.

## Verification

Run `python3 -I run.py` with NumPy 2.2.6. For scale D = 10⁹ the verifier checks the integer ceiling of each rational edge price and every weighted row sum sᵢ against a positive vector v. The strict row multiplier R is the maximum of 1 + floor(sᵢ/vᵢ). The 12-term sum is checked to fit in signed 64 bits. Rescale triple prices by D/R and tilt by R/D, so both singles and matches scale by D/R. The resulting matrix obeys Bv < v.

The path-weight argument of #1083 then bounds the exponential moment by a constant times 2n+1. Taking logarithms and applying Jensen gives 8γ₄ log A ≤ Σ fᵣ log(1/(4cᵣ)) for the rescaled tilt A and triple prices c, with f = (1,3,3,3,6). The unchanged rational logarithm enclosure takes the upper numerator and lower denominator and rounds strictly upward. Each run must independently meet the filed ceiling.

## Result

The local one-core Docker run took 237 seconds and gave R = 999914332, with upper endpoint 3363932991/5000000000 (0.6727865982). The filed ceiling 1681967/2500000 (0.6727868) allows small differences in graph selection across builds. It is below both the reported run (0.672792857) and the submitted ceiling (0.6727935) of #1083.
