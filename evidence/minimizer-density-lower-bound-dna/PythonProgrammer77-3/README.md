# Width 8 and k = 17 on four symbols

The explicit forward rule in `run.py` charges exactly **180,144,025,360,144** of the $4^{25}$ contexts. Its density is

$$
\frac{11259001585009}{70368744177664}.
$$

This is an **upper bound** on the unrestricted minimum. It is exactly optimal in the class described below. The number of extra charged contexts, 40,265,280, was already reported on the [problem desk](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna), including note 21392. The contributions here are a sharp lower bound allowing variable outputs even on repeating projections, a classification of the possible sets of offsets on a tight circle, and an equivalence for extending binary rules by changing only 5-periodic windows. The computation supplies the binary witness used in both proofs.

Run `python3 -I run.py` with assertions enabled. The code uses only the standard library and exact integers. Its last line encloses the density of the explicit rule in a point interval. The unrestricted existence question remains open.

## Which rules have the sharp lower bound?

Choose any partition of the four letters into two nonempty groups. Project each letter to its group bit. Call a 25-letter circle exceptional if its least period is 25 and its projection has least period 5. For an exceptional circle write $a_i$ for the offset at the cut starting at $i$, reading 24 consecutive letters. Form the five sets

$$
S_r=\{a_{r+5t}:0\le t<5\},\qquad 0\le r<5.
$$

For instance, a rule that makes **at most two different choices in at least one of the five sets** on each exceptional circle has the stated lower bound. Both the two choices and the selected residue may vary from circle to circle. Choices at the other cuts can depend on the entire visible word. This includes any rule using a binary mask and one further bit of information on the repeating projections.

The following wider class has the same exact minimum. A rule belongs to the class if some fixed partition works and, for every exceptional circle, at least one of the following holds. Digits in a string denote a set of offsets.

1. At least one $S_r$ contains none of the following nine sets as a subset.
   `025 035 136 146 247 257 0145 1256 2367`.
2. All five sets have size at most three, and their tuple is not a cyclic rotation of either row below.

```
035 247 136 025 146
035 247 136 257 146
```

There is no restriction on other circles beyond being a forward rule. In particular, this lower bound permits arbitrary dependence on the letters on all circles whose binary projection has least period 25.

## Why every exceptional circle in this class costs at least five

Use the necklace argument of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). Consecutive absolute advances $1+a_{i+1}-a_i$ lie between zero and eight. A positive advance costs one charge. On an orbit of least period $p$ the advances sum to $p$, requiring at least $\lceil p/8\rceil$ charges per orbit. Periods 1, 5 and 25 give the total lower bound

$$
B(s)=s+(s^5-s)/5+4(s^{25}-s^5)/25
$$

over $s$ letters. Equality requires equality on every orbit.

For a tight primitive circle and any fixed residue, read its five successive offsets $x_0,\ldots,x_4$ at intervals of five positions. Each of the five disjoint arcs advances $D_i=5+x_{i+1}-x_i$ with indices cyclic. Thus all $D_i$ are nonnegative and $\sum_i\lceil D_i/8\rceil=4$, since the sum of the advances is 25. This gives an elementary obstruction for two values. For one value all arcs cost at least one. For two values at distance other than five, every feasible arc again costs at least one. At distance five, each zero arc is balanced by a reverse arc of advance ten costing at least two. So the total is at least five.

For the full classification, `check_phases` enumerates all $8^5$ five-tuples. Exactly 75 distinct sets survive this arc test and the nine displayed above are their inclusion-minimal members. The program also independently generates the actual tight offset circles. Rotate to start just after a charge. At offset $x$ the only free next value is $x-1$ when positive $x$ permits it. A charged step can reach every value from $x$ to 7. Retain one charge for the closing edge and prune a prefix only when the remaining advance exceeds eight times the remaining number of charges. There are 3,432 rooted lists. Their individual residue sets are exactly the 75 above. Among lists with all five sizes at most three, the two displayed rows and their rotations are the complete list of joint possibilities. This proves both exclusions.

For group sizes $a,b$, the count of exceptional words is

$$
(a^5+b^5)^5-a^{25}-b^{25}-((a+b)^5-a^5-b^5).
$$

Each residue class of positions uses a single group. Subtract the two constant projections, then subtract the true period-five words with nonconstant projection. Divide by 25 to count the orbits forced to spend at least one extra charge. The result is 703,120,080 for the 1+3 split and 40,265,280 for 2+2. Therefore the claimed class costs at least $B(4)+40,265,280$.

## A rule attaining the class minimum

Encode the letters A,C,G,T by 0,1,2,3. Write each as a high and low bit. On a window of length 24, read each bit plane as an integer with its first bit most significant. If the high plane is nonconstant, index the byte table $F$ by that plane. Otherwise use the low plane. This is `f(window)`.

The compressed table has $2^{24}$ bytes after decoding. The verifier checks its range, both singleton boundaries, forwardness and the exact charge count on every binary orbit. In particular, whenever one bit differs from the other 23 at position $i$, its offset is $i\bmod 8$. For a nonconstant high circle every cut uses the high table, except possibly the cut omitting the sole minority bit. The preceding cut then has offset 0 and the next cut has offset 7. Both incident advances are positive for *every* offset at the exceptional cut. Using the low table there preserves forwardness and the count. A constant high circle uses the low table throughout.

For each of the $2^{25}$ low strings, nonconstant high circles therefore contribute $B(2)-2$ charges. The two constant high circles contribute $2B(2)$ in total. This gives

$$
2^{25}(B(2)-2)+2B(2)=B(4)+40,265,280.
$$

On each exceptional circle the high plane alone determines the decision and all five sets are singletons. Hence the rule belongs to the class, proving sharpness.

## An equivalent binary problem for a more general repair

Fix a balanced split. Allow arbitrary use of both bit planes precisely on windows where the high plane is 5-periodic (including constant). On all other windows the output depends only on the high plane. **An everywhere tight rule of this form exists if and only if** there is a tight binary table $G$ satisfying the following pins.

Take any 5-periodic circular binary word of length 25 and flip one bit. On every visible 24-bit window containing the flipped site at index $i$, require $G=i\bmod 8$. This applies to all 32 underlying circular words, with repetitions of their rotations allowed.

**Necessity.** Restrict the four-letter rule to one representative per group to obtain $G$. This restriction is tight orbit by orbit since it preserves least periods. Fix any high circle of period dividing five. There is a low circle making the full word primitive. The two-value obstruction above shows that every phase of this high circle realizes at least three possible outputs, over choices of the low bits. Flip one high bit. Exactly the cut omitting that bit still sees a 5-periodic high window. Indeed the other 24 windows have one discrepancy among at least four visible positions of the same residue. At the exceptional cut at least three offsets remain possible by varying the low bits, while all other outputs are fixed. At most two values make either incident advance zero. Choose a value making both positive. Their sum is at most nine. The other two charges must thus each advance eight and the incident sum must be nine. So the offsets immediately before and after the omitted cut are 0 and 7. Every other edge, advancing zero or eight, decrements the offset by one modulo eight. This forces exactly the stated pins.

**Sufficiency.** Use $G$ on ordinary high windows. On a 5-periodic high window use $F$ on its low plane, except when the high plane is nonconstant and the low plane constant, in which case use $G$ on the high plane. A high circle of least period 25 with a 5-periodic window is a one-bit flip of a periodic circle. The pins guarantee that changing its single exceptional output preserves both charges, as in the construction above. On a constant high circle use $F$ throughout. On a nonconstant periodic high circle, a nonconstant low circle has the same least period as the combined word (5 or 25). If one low cut is constant, the singleton pins of $F$ protect both incident edges. If the entire low circle is constant, $G$ supplies the one charge per five distinct rotations. This covers all cases.

The verified $F$ provides the low-plane rule here. The stronger pins on $G$ remain a separate feasibility problem. Searches that failed to extend them are not used as evidence of impossibility.

## Construction and credit

The binary search used a return-order seed and local cyclic dynamic programming. It alternated projecting each orbit to a feasible offset list and penalizing disagreements between copies of a shared window. Both singleton polarities were imposed. Only the final bytes enter the certificate. No randomized or floating-point decision enters the verifier.

This builds on [bjquinn's return-order and mask notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip), [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46), [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), [#1173](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1173), [#1353](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1353), [#1477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1477), desk notes 14226 and 21392 (brownjasonlee's periodic refinement), and PythonProgrammer77-2 (desk 22779). Computation and proof written with OpenAI Codex, gpt-6.3-astra.
