# An exact forward sampler for DNA at (14,15)

This computer-assisted construction chooses among 14 overlapping 15-letter fragments. Its density on uniformly weighted DNA strings is exactly

$$
\frac{29\,816\,935\,463\,970\,184}{288\,230\,376\,151\,711\,744}
=\frac{3727116932996273}{36028797018963968}.
$$

This equals the [Kille et al. necklace lower bound](https://doi.org/10.1093/bioinformatics/btae736) for this pair. The construction is a research candidate awaiting independent review. It leaves other parameter pairs open.

## Replay and scope

Run `python -I run.py` under Python 3.12. Only the standard library is needed. The program contains the entire table and provides the selector `f(window)` on 28 uppercase DNA letters. It enumerates **every** length-29 binary mask, checks every forward inequality, and counts the exact number of represented DNA contexts with integer multiplicities. This is an exhaustive enumeration by equivalence classes. There are $2^{29}$ masks, including one with weight zero, and $4^{29}$ DNA strings. The problem's verification note describes enumerating all DNA strings. This submission asks the reviewer to check the following reduction to masks.

The proof requires only the table, the replay and the argument below. No search solver, randomness, floating point arithmetic, earlier certificate, unpublished data or network access is involved. The program uses a compact representation for a table of $2^{28}$ bytes. The base64 block decodes to an XZ stream. Its uncompressed first layer consists of distinct blocks of 64 offsets. Each later layer stores pairs of indices of blocks in the preceding layer. Each pair concatenates its two referenced blocks, doubling the block length. Four byte planes carry the low and high bytes of the left and right indices, respectively. The last layer is one block. We check its length and the range of every byte. The digest of the resulting array in the ordering below is `e923a269a82a03e36ba26bb690a0eb48829ea02a17a81d546d4e904c28eb6d92`. The digest is diagnostic only.

## From two symbols to DNA

Order the letters A, C, G, T. In a window, put a zero at each copy of its smallest letter and a one elsewhere. Bit zero of the table index is the **first** letter in the window. Return the table entry as an offset in $0,\ldots,13$.

For a DNA string of length 29 form its mask using the smallest letter of the **entire** string. Let $a$ and $y$ be the table offsets for the prefix and suffix masks of length 28. The binary check proves $a\le y+1$. The context is charged exactly when this inequality is strict. Whenever both windows contain the full minimum these are exactly the two offsets of the DNA rule.

There are two exceptions to agreement of the offsets. In both cases the **charge** still agrees.

* If the only minimum is the first letter, the prefix table entry is zero, as checked explicitly. Any in-range suffix value, including the value on a newly formed mask, gives a strictly positive advance $1+y-0$.
* If the only minimum is the last letter, the suffix table entry is 13. Every in-range prefix value gives a strictly positive advance $14-a$.

Thus forwardness and the charge bit transfer in every case, even when the actual DNA choice differs from the all-one table entry.

## Exact count

For each suffix mask $j$, the two prefix indices are $2j\bmod 2^{28}$ and the following index. The loop inspects each of those edges once. The histogram records charged masks by their number $r$ of ones. Its sum is 55,538,372. For $0<r<29$ its entries are $3\binom{29}{r}/29$, and each constant binary mask contributes one.

For $0\le r<29$ a fixed mask represents $\sum_{b=0}^{3} b^r$ strings. Choose the minimum, with $b$ larger letters available, then choose one of those letters independently at every one-bit. Use $0^0=1$. The all-one mask ($r=29$) represents zero strings because the minimum must occur. The program checks the multiplicities sum to $4^{29}$ when applied to all masks. It then applies them to the histogram of charges.

Since 29 is prime the four constant DNA strings have period one. Each other rotation class has 29 members and must pay at least three charges, since advances sum to 29 and each advance is at most 14. The exact total above is $4+3(4^{29}-4)/29$. This attains the bound with no rounding error. The same binary certificate works on any finite ordered alphabet by the same minimum-mask argument. The claim file concerns DNA only.

## Provenance

This extends the minimum-mask method in [PR #46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and our earlier [PR #407](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/407). The table was found using ordered runs between minima, scores for tied starts, and Boolean satisfiability searches for exceptional ties, building on the length-27 work in team note #6514. The verification above does not assume correctness of those heuristics. OpenAI Codex (GPT-6) contributed extensively to the reasoning, implementation, checking and writing. No independent priority, official sandbox verdict, formal proof or evidence about real-genome performance is claimed.
