# Optimal forward sampling for eight consecutive 9-mers

For a uniform independent four-letter source, the scheme in `run.py` has
exact density **378967703/2147483648**. It changes position on
**3,031,741,624 of 17,179,869,184** contexts. This attains the necklace
lower bound at $(w,k)=(8,9)$, one case of Conjecture 1 in
[Kille et al.](https://doi.org/10.1093/bioinformatics/btae736).
The claim concerns a forward scheme. It does not require a fixed ordering
of 9-mers or imply a performance guarantee on nonuniform sequences.

## The function

Take a window of 16 letters over $A<C<G<T$. Put a one at **every**
occurrence of its least letter and a zero elsewhere. Read the resulting
bits as an unsigned integer, first position most significant. Return the
digit at that index in `TABLE`, starting at index zero. The digit gives
the starting offset of the selected 9-mer. For example, the masks
`1000000000000000` and `0000000000000001` return 0 and 7 respectively.
The table has 65,536 entries in the range 0 through 7. Its zero entry
is used only in the auxiliary binary calculation.

## Why this is optimal

For a length-17 context let $a$ and $b$ be the offsets for its first and
last 16 letters. The absolute position moves by $J=1+b-a$. A forward
scheme requires $J\geq 0$, and a context is charged precisely when
$J\ne 0$.

Partition contexts by rotation. Since 17 is prime, every nonconstant
class has size 17. Going once around it, the offset differences telescope,
so the jumps sum to 17. Each jump is at most 8. Thus at least three
contexts in the class must be charged. Each constant class has one context
with jump 1. For alphabet size $q$ the lower bound on the count is

$$q+3(q^{17}-q)/17.$$

At $q=4$ this gives four constants and 1,010,580,540 nonconstant classes,
hence the count in the claim.

**Finite binary certificate.** First use the table on raw bits, without
applying the least-letter transformation. For each integer $0\leq x<2^{17}$,
`check_binary()` tests the jump
$1+T[x\bmod 2^{16}]-T[\lfloor x/2\rfloor]$ for nonnegativity and counts
nonzero jumps. It finds 23,132 charged contexts, exactly
$2+3\cdot 7710$. Since every class satisfies the lower bound separately,
every nonconstant binary class has exactly three charges. The checker also
tests the two singleton entries given above.

**Passing to any finite ordered alphabet.** On a nonconstant circle of
17 letters, mark all occurrences of the least letter on the entire circle.
This gives a nonconstant binary circle. If there are at least two marks,
every 16-letter window contains one. Its local mask agrees with the
restriction of the circular mask, so all jumps agree with the binary ones.

With just one mark there is a single window missing it. Only this window
can have a different offset from the binary computation. The preceding
window starts with the unique mark and has offset 0. The following window
ends with it and has offset 7. For **any** offset $t$ at the exceptional
window, the two incident jumps are $1+t$ and $8-t$, both positive. This
holds both for the binary zero mask and for the actual local mask. All
other jumps agree. Hence the scheme is forward and has exactly three
charges in every nonconstant class. Constant contexts have jump 1 as
required. This argument also proves the same fixed-parameter result for
other alphabet sizes.

## Direct four-letter verification

Run `python -I run.py` with Python 3.12 and NumPy 2.2.6. No files or
random seeds are needed. The last line gives the exact rational interval
for comparison with `claim.json`.

As a second check, `check_all()` tests all $4^{17}$ contexts directly.
It caches a window's offset by the minimum and mask of its left eight
letters and the full right eight letters. When the two half minima tie,
both masks contribute. For each 9-letter head H, the columns enumerate
all 8-letter tails B. The first window splits as H[:8] and H[8:] + B[:7].
The next splits as H[1:] and B. Each pair (H,B) occurs once, including
leading zeroes. Every signed byte subtraction is in the range -6 to 8.
Any negative jump fails the run. Nonzero jumps are counted using integer
arithmetic and compared to the bound before the fraction is reduced.

## Construction and credit

A weighted reinsertion search on binary 9-mer orders supplied a starting
point. We then allowed general forward offsets. For each nonconstant
17-cycle we considered sequences with three charges and a decrement of
one on each uncharged step. We repaired inconsistencies between cycles
that assigned different values to the same 16-bit window, using local
search with restarts. The resulting table is the certificate. Checking
it is independent of reproducing the search.

The least-letter construction and singleton argument build on
[sobrien032-5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46).
Related search ideas appear in
[sobrien032-6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/83)
and [sobrien032-8](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/107).
The table for (8,9) was generated here. Left to Solve desk note #3945
helped identify previously covered cases.
