# Optimal forward sampling for three consecutive DNA 16-mers

This is a local certificate for $(w,k)=(3,16)$ in the
[Left to Solve problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna).
It attains the [Kille et al. lower bound](https://doi.org/10.1093/bioinformatics/btae736).
No priority or independent verification is claimed.

An 18-letter window has three possible starting positions for a 16-letter
sample. When the window shifts, the chosen absolute position can stay
put or move forward. Over all $4^{19}=274,877,906,944$ equally likely
one-step contexts, this rule moves exactly **101,270,807,824** times.
The optimal density is **6329425489/17179869184**. This is an exact
uniform-source result. Memory use, sensitivity to mutations and performance
on real genomes would need separate measurements.

## Reproduce

Run `python -I run.py` with Python 3.10 or later. The standard library
suffices. All offsets are embedded in [run.py](run.py). The final line
agrees with [claim.json](claim.json). Calling `f(window)` on a string of
18 uppercase DNA letters returns the zero-based answer. For example,
a single A surrounded by C letters at index 7 gives offset 1, so the
sample starts at the second letter.

## Construction and proof

For each visible letter, write 0 if it equals the smallest visible
letter under A < C < G < T, and write 1 otherwise. Read these 18 bits
as an integer, first bit most significant. Use the byte at that index
in the embedded table. Its 262,144 decoded bytes have SHA-256

`091240b528d03ed63e2e0c28389a66a50e97f1970ee6ec048257d167e9946f0c`.

The table was found by starting with a forward rule and changing the
permitted transitions of 644 cyclic classes. The search is unnecessary
for verification. The argument using positions of the least letter
builds on the [width-six submission](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46).

For a 19-letter word let $x,y$ be the offsets on its prefix and suffix
of length 18. The advance is $1+y-x$. The script checks every binary
word, verifying offsets in range, no negative advances and 193,160
positive advances. It also checks the offset $j\bmod 3$ for every mask
with a single zero at index $j$.

For DNA, fix the positions of the smallest letter in the entire word.
At least one position is marked by 0. If both windows contain a 0, both
offsets are directly given by the corresponding binary windows.
If the prefix has no 0, the only 0 is last, so $y=2$ and the advance
is positive for any prefix offset. If the suffix has no 0, then
$x=0$ and again the advance is positive. This covers every change in the
identity of the smallest visible letter.

For a full mask containing $r$ ones there are
$\sum_{b=0}^3 b^r$ compatible DNA words, with $0^0=1$. Indeed there are
$b$ choices above the minimum at each of the $r$ other positions when
$b$ letters are greater than that minimum. The script sums these integer
multiplicities and the positive-advance multiplicities separately.
The totals are the two counts above.

On a circular word of least period $p$, advances telescope to $p$ in
one period and each is at most 3. Hence at least $\lceil p/3\rceil$
of them must be positive. Since 19 is prime there are four constant
words of period one and $(4^{19}-4)/19$ rotation classes of period 19.
The lower bound in counts is therefore

$$4+7(4^{19}-4)/19=101,270,807,824.$$

The exact count matches. Moreover the same table works on **any finite
ordered alphabet**. On a nonconstant circle the global minimum mask is
nonconstant and hence also has period 19. The binary total already
attains its lower bound, so every such mask has exactly seven changes.
The two hidden-minimum cases above preserve the charge status. On
constant words there is one positive advance per least period.
