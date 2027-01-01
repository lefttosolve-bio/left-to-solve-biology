# A 12-variable and-net with an attractive cycle and no local negative cycle

The answer is **no**. The map below has an attractive cycle of length 24.
The certified quantity is the truth value of the universal implication,
with zero for false and one for true. Thus the exact interval is [0, 0].

## The map and the orbit

Coordinates are numbered from 1 through 12. Each row specifies a conjunction.
The variables in the positive column must equal 1 and those in the negative
column must equal 0 for that output to be 1.

| Output | Positive inputs | Negative inputs |
| --- | --- | --- |
| 1 | 8 | 9 |
| 2 | 6 | 1, 5 |
| 3 | 2 | 4 |
| 4 | none | 2, 3 |
| 5 | 4 | 2, 12 |
| 6 | none | 5, 7 |
| 7 | 5 | 6 |
| 8 | 11 | 7, 10 |
| 9 | none | 1, 8 |
| 10 | 9 | 3, 8 |
| 11 | none | 10, 12 |
| 12 | 10 | 11 |

Read the states left to right across each line, with coordinate 1 on the
left in each state. After the last state, return to the first.

```
011001010010  111001010010  101001010010  100001010010
100101010010  100111010010  100110010010  100110110010
100110100010  000110100010  000110101010  000110101110
000110101100  000110101101  000100101101  000100001101
000101001101  010101001101  010001001101  011001001101
011001001001  011001001000  011001001010  011001011010
```

Evaluating the conjunctions gives the next listed state at every step.
The unique unstable coordinates in order are

```
1 2 3 4 5 6 7 8 1 9 10 11 12 5 7 6 2 4 3 10 12 11 8 9
```

In particular, each state has exactly one outgoing asynchronous arc.
The cycle is not antipodal in the sense of repeating a permutation of all
12 coordinates twice. For example, flips 1 and 13 are different.

## Why no local negative cycle is possible

An arc from j to i is present at a state exactly when j occurs in row i
and every other literal of that row is satisfied. Its sign is the sign of
the literal for j.

Split the vertices into A = {2, 3, 4, 5, 6, 7} and
B = {1, 8, 9, 10, 11, 12}. The only arcs from B to A are
1 → 2 and 12 → 5. The only arcs from A to B are 3 → 10 and 7 → 8.
A directed cycle meeting both groups would need an arc in each direction
at the same state. The following table excludes all four combinations.
Here a vertex with no incoming arc cannot belong to the cycle.

| Arc required | Values forced by its other literals | Consequence |
| --- | --- | --- |
| 1 → 2 | x5 = 0, x6 = 1 | Neither input to row 7 can affect it, ruling out 7 → 8 on the cycle. |
| 3 → 10 | x8 = 0, x9 = 1 | Neither input to row 1 can affect it, ruling out 1 → 2 on the cycle. |
| 12 → 5 | x2 = 0, x4 = 1 | Neither input to row 3 can affect it, ruling out 3 → 10 on the cycle. |
| 7 → 8 | x10 = 0, x11 = 1 | Neither input to row 12 can affect it, ruling out 12 → 5 on the cycle. |

Indeed, each affected two-input row has both literals false. Flipping
just one input leaves the other false. This proves that every local
directed cycle lies entirely in A or entirely in B.

Colour {1, 2, 3, 6, 8, 11} with 0 and {4, 5, 7, 9, 10, 12} with 1.
The map table shows that within either group all positive arcs join equal
colours and all negative arcs join different colours. A cycle returns to its
starting colour, so the number of negative arcs is even.

## Reproducing the certificate

Run `python3 -I run.py` with Python 3.10 or later. No packages are needed.
The program checks that the signed input lists define an and-net and that
all 24 states are distinct. It checks both the exact image and the Hamming
distance for each step, including the closing step.

Independently of the argument about A and B, the verifier constructs
all 4,096 local graphs from single-bit differences of the truth table.
It counts 45,056 arcs over all states. For each arc j → i it tests whether
i reaches j by computing transitive closure. Exactly those arcs with a
return path are internal to a strongly connected component. It verifies
the colour rule above on every such arc. This covers every directed cycle,
including any self-loop. A failed check raises an exception before the
program can print the claim.
