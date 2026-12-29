# Exact forward sampling for five consecutive 26-mers on DNA

**Result.** For $(w,k)=(5,26)$ over four letters the minimum density is
$1041348455773926304/4^{31}=32542139242935197/144115188075855872$.
This establishes one parameter pair. Run `python run.py` with Python 3.12, NumPy and assertions enabled. The output is a point interval.

## The lower bound and a binary certificate

Use the circular argument of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). A window chooses an offset in $\{0,1,2,3,4\}$. A forward step from offset $a$ to $b$ satisfies $a\le b+1$, with a charge if $a\le b$. On an uncharged step the offset drops by exactly one. Five consecutive uncharged steps are impossible. Thus in a rotation orbit of length $p$ there are at least $\lceil p/5\rceil$ charges, by counting the $p$ cyclic intervals of length five with multiplicities. The prime $31$ gives four constant orbits of length one and $(4^{31}-4)/31$ orbits of length 31. This proves the lower bound $4+7(4^{31}-4)/31$ on the number of charged contexts.

Order the alphabet $A<C<G<T$. In each 30-letter window mark every position whose letter equals the window minimum. Number bits from the low end, so that the first position contributes $2^0$. For mask $u$ choose offset $F[u]$. The dummy entry at index zero is never queried by the scheme.

## Recovering the offsets

The two byte strings are Base85-encoded XZ data. The first gives a bitmap, with the low bit first in each byte. Reverse the high 10 bits of each 30-bit index to get the usual order. A set bit prescribes offset 4. The second stream selects among alternatives when filling the remaining offsets. The function is the deterministic output of `unpack`. Its hash is checked before the mathematical tests, which cover all binary masks independently of the recovery procedure.

Here is the idea of the encoding. On a charged step the increment $1+b-a$ is in $[1,5]$. Otherwise the increment is zero. In an optimal nonconstant binary orbit the seven positive increments sum to 31. Their deficits from five sum to four. At least three increments equal five and thus end at offset 4.

Look at two consecutive occurrences of offset 4 in the orbit. If the gap has $n$ steps and $c$ charges, the increments in the gap sum to $n$. So $5c-4\le n\le 5c$, giving $c=\lceil n/5\rceil$. Only the last increment can equal five, hence $n\le4c+1$ and $c\le5$, so $n\le21$.

Read the bitmap on both completions of each window. Start all remaining entries at zero. For a gap of length $n>6$, at each of steps $5,9,13,\ldots<n$ take the maximum with the least nonnegative residue of $n-2$ modulo 4. Propagate forward inequalities. For each gap with the wrong charge count, enumerate forward paths between the two 4s with no interior 4 and with $\lceil n/5\rceil$ charges. Keep paths dominating the current values and take their pointwise minimum. When this minimum fails the charge test, consume a hint in order of increasing 31-bit start word within the round. For length 11 the hint specifies the offset at step 5. For length 12 it specifies whether the step-5 offset is 3. For length 16 the two bits specify whether the offsets at steps 5 and 9 are 3, in that order. Take the minimum again within the indicated class.

Combine simultaneous increases of the same entry by maximum, propagate the forward inequalities, and revisit gaps touching changed entries. All recovered values are stored by the 30-bit index. The decoder has explicit round limits and consistency checks. Its use here needs no guarantee of success for other inputs.

## Why the finite check covers DNA

For a 31-letter context let $x$ be the mask of its minimum and set $H=2^{30}$. Normally the two windows have masks $u=x\bmod H$ and $v=\lfloor x/2\rfloor$. There are two exceptions.

* If $x=1$, the first offset is $F[1]=0$. Any possible offset in the second window gives a forward, charged step.
* If $x=H$, the second offset is $F[H/2]=4$. Any first offset gives a forward, charged step.

Thus in both cases using the dummy entry in the missing window gives the correct charge and forwardness. The program checks the two pins. The mask $x=0$ represents no context and is omitted from the DNA count.

The verifier takes all $2^{31}$ binary masks in blocks. Each successive pair of first-window indices $2j,2j+1$ in a block shares one second-window index. The code compares both first offsets to this same second offset. Values lie in $[0,4]$, so adding one in unsigned bytes is exact. For each number $r$ of marked positions, `histogram` counts the charged masks of weight $r$, using the low 20 bits and the fixed high bits in each block. All additions to the final sums use Python integers.

For $1\le r\le31$, one such mask represents
$\sum_{q=0}^{3}q^{31-r}$ DNA contexts. For each possible minimum there are $q$ strictly larger letters to use freely at the unmarked positions. We count $0^0=1$. The resulting number of charged DNA contexts equals the lower bound above.

As a second justification, the binary charge count including the dummy loop is $2+7(2^{31}-2)/31$. Thus every nonconstant binary orbit has exactly seven charges. Every nonconstant DNA context also has a nonconstant mask. Both orbits have length 31, and projection of the context onto its minimum mask commutes with rotation. The two exceptional cases above preserve the charge. Consequently all these DNA orbits attain their individual lower bounds. Constant contexts always charge.

## Discovery and credit

Smart-turtle with OpenAI Codex. I used minimum masks from [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs from [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), and an ordering adapted from [bjquinn's research notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip). Related work on composite lengths includes [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) and my [earlier width-four certificate](https://github.com/Smart-turtle/left-to-solve-biology/tree/d24e6246bcdbec11e57c1d8464b39f555ab6a2d8/evidence/minimizer-density-lower-bound-dna/Smart-turtle-5).

I used my [length-31 construction for width three](https://github.com/Smart-turtle/left-to-solve-biology/tree/820ae322f2ebfcb4ff20efb9b4e7dafabbd828b0/evidence/minimizer-density-lower-bound-dna/Smart-turtle-9) for comparison. The initial ordering here left 88,116 nonconstant binary orbits with too many charges. During search I temporarily let the two completions of each window use different offsets. For each orbit I optimized seven descending runs with lengths at most five by dynamic programming over the cumulative deficit from maximal length. I used local updates and graph cuts to combine whole orbit assignments. After all disagreements vanished, I restored individual entries and adjacent pairs to their original offsets whenever the orbit conditions permitted. From the resulting positions of offset 4 and 351,231 hints, the decoder builds another optimal table. Its values can differ from the one found during search. The final certificate only uses the single common table recovered by the program.
