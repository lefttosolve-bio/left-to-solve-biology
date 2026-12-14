# An optimal DNA forward scheme for (5,6)

The minimum density for five consecutive 6-mers is **35747/131072**. The scheme samples with this density on the four-letter alphabet A, C, G, T. Its 1,143,904 charged contexts attain the lower bound among all 4,194,304 eleven-letter words.

## Scheme

Take any ten-letter window. Let its least letter under A < C < G < T be a. Make a ten-bit word that is 1 at each occurrence of a and 0 elsewhere. Read it left to right as a binary integer and use that index in the 1,024-digit `BINARY` string in `run.py`. The digit gives the offset of the selected 6-mer in the DNA window.

The seed was found by local search on binary necklaces followed by exact constraint search over their admissible offset patterns. We required the mask with a single 1 at the first position to return 0, and the mask with a single 1 at the last position to return 4. These choices let the scheme change its least letter at the one window on a circle that omits a unique minimum. The incoming offset there is 0 and the following offset is 4, so any offset at the intervening window is forward and both transitions are charged. On a nonconstant eleven-letter circle where the least letter occurs twice or more, all windows use the same marked circular word. Its period is eleven because eleven is prime.

## Exact check

Run `time python3.12 -I run.py`. The program generates and range-checks all 1,048,576 offsets. Every base-four integer from 0 through 4,194,303 represents one fixed-length context, including words with leading A's. The quotient by four indexes its prefix and the remainder modulo the number of windows indexes its suffix. The verifier stops if the prefix offset exceeds one plus the suffix offset. It counts a charge exactly when these quantities differ.

Each uncharged step lowers the offset by one, so at most four consecutive steps can be uncharged. A period-eleven necklace needs at least three charged steps, and a constant context charges its self-loop. There are four constant necklaces and (4^11 − 4)/11 = 381,300 of period eleven. The verifier recomputes the lower-bound numerator as 4 + 3 × 381,300 = 1,143,904 and checks equality. The resulting fraction uses integer arithmetic throughout. Both endpoints are exact, with zero rounding error.

The lower bound is due to Kille, Groot Koerkamp, McAdams, Liu and Treangen, *A near-tight lower bound on the density of forward sampling schemes*, Bioinformatics 41(1), btae736.
