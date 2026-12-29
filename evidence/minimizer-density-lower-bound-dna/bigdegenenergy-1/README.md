# Exact optimal DNA forward scheme for (w,k) = (3,4)

`run.py` constructs the lookup table from scratch. Call `build_scheme()` to obtain all 4,096 entries in lexicographic order, with A,C,G,T represented by 0,1,2,3. No supplied table or target density is embedded in the program.

### Construction

First enumerate the length-seven binary rotation orbits and the legal length-seven cyclic lists of offsets with exactly three charges. For each nonconstant orbit, the successive length-six prefixes must have offsets given by one of those lists. Search over the 64 window offsets by deleting values that have no support in an orbit, and branch in a fixed order when propagation stops. Require the offsets of `100000` and `000001` to be 0 and 2 respectively. The constant orbits impose no constraints: each has one charge for any offset. The search finds a binary seed with these properties.

To add a symbol, project it to 0 except on windows made entirely of 0 and the new symbol. On those windows instead apply the binary seed, identifying the new symbol with 1. To see the effect on a length-seven rotation orbit, count the symbols outside the pair. If there are none, the binary seed handles the orbit. If there are at least two, every window uses the projected scheme. The projection is then nonconstant, so both rotation lengths are seven (as seven is prime). If there is exactly one outside symbol B, just one window can change its offset. Its preceding and following windows project to `B00000` and `00000B`, with offsets 0 and 2. Both affected edges remain forward and charged regardless of the changed offset. The endpoint offsets for every nonzero B also persist after the lift: for an old B this is by projection, and for the new B it follows from the binary seed. Apply the lift twice to reach the DNA alphabet.

### Exact certificate and comparison

The verifier in `run.py` checks all 16,384 contexts, using integer quotient and remainder to index their prefix and suffix. It counts exactly 7,024 charged contexts. On any rotation orbit with p distinct words, successive uncharged transitions drop the offset by one, so there are at most two in a row. Hence there are at least ceil(p/3) charges. Here there are four singleton orbits and (4^7 - 4)/7 length-seven orbits. This gives the published Kille et al. lower bound 7,024/16,384 = 439/1024, attained exactly by the constructed scheme.

The record advanced is the stated DNA baseline, which documents no exact attainment at (3,4). The question supplies no exact incumbent density for GreedyMini at this pair; 439/1024 is the lower bound, not a previously realized density to beat. For an exact numerical comparison, the program also checks the leftmost t=1 mod-minimizer: it has density 1909/4096, strictly higher by 153/4096. This comparison is to that specified reference rule, not an attribution of the same number to GreedyMini.

The search is only on the binary windows; the DNA construction and check are small enumerations. All computations use standard-library Python, exact integers and exact fractions; expected runtime is below one second on one CPU. Credit to @bigdegenenergy for the challenge.
