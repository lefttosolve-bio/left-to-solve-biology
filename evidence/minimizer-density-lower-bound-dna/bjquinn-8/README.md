# Exact forward sampling for DNA at (15,16)

Choose one of the 15 overlapping 16-mers in a 30-letter window. The rule in [run.py](run.py) never moves backwards. It makes exactly **446,292,195,331,682,704** moves over the 4,611,686,018,427,387,904 length-31 DNA strings. Under the uniform model its density is

$$
d(f)=\frac{446292195331682704}{4^{31}}
=\frac{27893262208230169}{288230376151711744}=g_4(15,16).
$$

This establishes equality at this pair, subject to independent review. It makes no claim of general attainment or performance on real genomes. This is a computer-assisted candidate for the [certified DNA problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). The construction continues the minimum-mask approach from [PR #46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46), [PR #407](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/407) and team note #6565 on the preceding width. OpenAI Codex (GPT-6) assisted with the search, proof and writing.

## Replay and scope

Run `python -I -B run.py` in this directory. Only the standard library is needed. The function `f(window)` uses the embedded table. All arithmetic is integral until the final rational reduction. The result is a point interval with zero numerical error. The selection table is the witness and can be checked without trusting the search that produced it.

The verification contract describes enumerating all 4³¹ contexts. This program uses exact enumeration by equivalence classes, with two reductions that the reviewer should check. First, a binary mask with a known multiplicity represents many DNA strings. Second, the computation merges partial masks with identical remaining lookup subtrees. Neither reduction samples the inputs.

## The rule and why two symbols suffice

In a window of 30 letters, let the smallest letter in A, C, G, T order have bit zero at every occurrence. Give every other letter bit one. Use the 30 bits as an integer index, with the first letter at bit zero. The table returns the starting offset of a 16-letter sample, from 0 to 14. The offset is zero-based.

On an input of length 31, take a mask using the minimum over all 31 letters. Let the prefix and suffix offsets in this mask be x and y. The check proves that 1+y−x is nonnegative for every mask. A positive value counts as one move. These offsets equal the two actual choices when both windows contain the global minimum.

If only the first letter realizes the minimum, x is 0 by an explicit endpoint check. Any actual suffix offset gives a positive advance. If only the last letter realizes it, y is 14 by the other endpoint check. Every actual prefix offset gives a positive advance. This proves that direction and the move count transfer to DNA, even if one window has a new minimum.

## Enumerating the masks with a shared tree

The table is a binary tree with equal subtrees shared. Its leaves are offsets. A block of height h has length 2^h and splits into its two equal halves. The embedded data are base64 and zlib. The first layer stores blocks of 64 bytes. Each later layer stores child indices in byte planes, all left children first and then all right children, low bytes first. The decoder checks all ranges and constructs the lower layers of the tree from the blocks of 64. The final layer has one root. Reading a word backwards follows the tree from its most significant index bit.

Write a binary context as a U b where U has length 29. The joint traversal keeps a prefix node with a still undecided and two suffix nodes with b fixed to 0 and 1. For each successive bit of U, read backwards, split all three nodes along the same branch. If two partial inputs reach the same triple of nodes then their possible remaining offsets are identical. Add their multiplicities. At the end test all four endpoint pairs. Thus all 2³¹ contexts enter the check, including the two constants.

For each triple, a polynomial counts partial strings by their number of ones. A zero branch preserves the polynomial and a one branch multiplies it by its variable. Python stores these polynomials evaluated at 2³². Every coefficient is nonnegative and at most 2³¹, so the additions and shifts are exact with no carry between coefficients. The program checks that the total polynomial is (1+X)³¹.

## From the histogram to the exact optimum

A mask with r ones and at least one zero has multiplicity

$$
M_r=\sum_{b=0}^3 b^r
$$

with 0⁰ = 1. Choose the minimum, which has b larger letters, then independently assign one of those letters to each one-bit. The all-one mask has multiplicity zero because a minimum must exist. The program checks that these multiplicities account for all 4³¹ contexts and weights the charged histogram by them.

On a circle the advances sum to the period, by cancellation of the offsets. Since 31 is prime, every nonconstant length-31 string has 31 rotations. Each advance is at most 15, so at least three of those rotations must pay. Each constant string pays once. Thus the [Kille et al. lower bound](https://doi.org/10.1093/bioinformatics/btae736) on the number of charged contexts is

$$
4+3(4^{31}-4)/31=446292195331682704.
$$

The program checks this equality directly. It also checks that the two constant binary masks each pay once and that the count at every intermediate weight r is exactly $3\binom{31}{r}/31$. Each such weight is a disjoint union of 31-element rotation classes. Since every class costs at least three, the count proves that **every nonconstant binary circle costs exactly three**. The endpoint argument transfers each charge bit to the corresponding DNA context. This gives a second explanation of the equality.

The proof holds for one deterministic forward scheme. It does not require the more restrictive property of minimizing a fixed ordering of the 16-mers.
