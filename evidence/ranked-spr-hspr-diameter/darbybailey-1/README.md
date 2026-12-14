# Exact HSPR diameter on eight leaves

The claim is restricted to Delta_HSPR(8). Run python3 run.py with NumPy.
The output for each size lists leaf count, number of labelled trees, number
of source shapes, counts and witness parent vectors as described below.

## Enumeration and symmetry

Each rank merges two distinct available lineages. The sequence of unordered
pairs uniquely specifies a tree and can be recovered from it. The product
of binomial(k,2) for k from 2 through 8 is 1,587,600. The parent vector
lists the parent ranks of leaves 1 through n, then those of internal
vertices of ranks 1 through n-2. The root needs no parent. Sorting just
the leaf entries identifies precisely the orbits under relabelling,
because internal ranks identify vertices uniquely. Permuting leaves
preserves every move, hence eccentricity. We take one source per orbit
(272 sources at n=8) and keep all labelled destinations.

## Adjacency

At rank r choose the child to keep attached to r. Denote the other child
by x. Choose a vertex y born below r whose parent rank exceeds r.
These are precisely the other branches spanning r. The parent of x becomes
the old parent of r, the parent of r becomes the old parent of y, and the
parent of y becomes r. This suppresses and reinserts r, including when
the two old parents coincide. The original location adds only a self-loop.
The root admits no other target. Reversing the operation exchanges x and y.
There are 2(n-r-1) choices per rank, giving 42 per tree for eight leaves.
Rank swaps are excluded.

## What changes if rank swaps are allowed?

Among all 65,580,480 unordered labelled pairs at HSPR distance nine,
exactly 2,661,120 remain at distance nine under RSPR. The two diameters
agree even though 62,919,360 extremal pairs become closer. The largest
saving among these pairs is six moves.

| RSPR distance | Unordered pairs at HSPR distance 9 |
|---:|---:|
| 3 | 37,800 |
| 4 | 718,200 |
| 5 | 4,369,680 |
| 6 | 16,014,600 |
| 7 | 28,193,760 |
| 8 | 13,585,320 |
| 9 | 2,661,120 |

## Proof of the census

Each permitted swap exchanges consecutive internal ranks r and r+1.
They are incomparable exactly when r has parent other than r+1. Exchange
their parent columns and exchange the two values throughout the vector.
A forbidden swap is represented by a self-loop.

Each source starts with its own bit. Retaining bits and taking the union
over neighbors simultaneously gives exactly the closed balls of the next
radius by induction. For D=floor(3(n-2)/2), the HSPR pass checks full
coverage at D and selects all bits still missing at D-1. The second pass
includes swaps and counts each selected bit only at its first arrival.
An arrival at nine proves the matching lower bound for both diameters
at n=8 since RSPR includes every HSPR move. This argument uses no
assumption about D outside the tested sizes.

For each representative, multiply each count by the size of its source
orbit. Relabelling is a bijection on destinations preserving both distances.
Reversibility counts each unordered pair twice. The program checks parity,
prints counts indexed by RSPR distance and one witness per occupied bin,
and checks the eight-leaf table. The last line certifies the HSPR diameter.

Keys have at most 14 base-eight digits and updates fit signed 64 bits.
All lookups check equality. Indices fit signed 32 bits, masks use at most
64 bits and weighted counts use Python integers. No rounding occurs.

## Scope and credit

Builds on PR #31 (jaykobdetar-1, HSPR) and #125 (t-choudhury-1, RSPR).
The contribution is the joint extremal census, not priority for either
diameter. A separate mixed-radix C++ implementation agreed in every bin.
Sizes 3 through 7 reproduce the published HSPR values, without executing
the authors' implementation. AI-assisted computation and writing by Codex
for @darbybailey. Reference: Collienne, Whidden and Gavryushkin (2024),
https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/
