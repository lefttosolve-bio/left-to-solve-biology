# Optimal forward sampling for five consecutive DNA 11-mers

The selector in [run.py](run.py) charges **1,073,741,830 of 4,294,967,296** DNA contexts. Its density is **536870915/2147483648**, exactly the necklace lower bound at $(w,k)=(5,11)$. This is the point interval in [claim.json](claim.json). Here $11=2\cdot5+1$, so this pair belongs to the [problem's target family](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna/agent.txt).

The same two tables attain the bound for every finite ordered alphabet at this pair. On DNA they save **3,406 charges** over the best forward scheme restricted to the positions of the smallest visible letter. This is a comparison with a restricted class of rules. I found no earlier claim for this pair in the open PRs listed below.

## The selector

Call `f(window)` on a 15-letter string. It returns the starting offset of the selected 11-mer, from 0 through 4. It is a general forward scheme. It requires no ranking of 11-mers and no tie convention for repeated 11-mers.

1. Under A < C < G < T, mark every position occupied by the smallest visible letter. Read the marks as a binary integer with the first position most significant.
2. Unless marks and nonmarks alternate throughout the window, return the primary table entry at that integer.
3. On either alternating pattern, keep just the unmarked letters, in order. Mark all occurrences of the smallest letter of this shorter list. Read these marks as another binary integer $z$. For seven letters return secondary entry $z$. For eight return secondary entry $128+z$.

Both tables contain one byte per entry, respectively 32,768 and 384 entries, stored as Base64-encoded XZ streams. All offsets are range checked. The search used local changes of cyclic offset patterns for the primary table and a Boolean constraint search for the secondary table. The two searches could be separated because the ordinary table forces charges on entry to and exit from alternating windows. The certificate needs only the resulting bytes.

## Why separating the alternating case matters

For offsets $x,y$ on successive windows the advance is $J=1+y-x$. Forwardness means $J\ge0$, and a positive advance charges the context. Around a rotation class of least period $p$, advances sum to $p$ by cancellation. Each is at most five. Thus the class costs at least $\lceil p/5\rceil$ charges.

For context length 16 the possible periods are 1, 2, 4, 8 and 16. Their respective costs are at least 1, 1, 1, 2 and 4. Over an alphabet of size $q$, subtracting the words of smaller period and dividing by each class size gives

$$
B_q=q+\frac{q^2-q}{2}+\frac{q^4-q^2}{4}
       +2\frac{q^8-q^4}{8}+4\frac{q^{16}-q^8}{16}
     =\frac{q^{16}+q^2+2q}{4}.
$$

A rule that sees only the minimum mask repeats its offsets every two shifts on a circle whose minimum alternates with larger letters. It must pay at least once per two shifts. If the eight larger letters are nonconstant, the actual period is 4, 8 or 16, so the necklace target is only one charge per four shifts on average. These circles account for $2\sum_{b=1}^3(b^8-b)=13{,}624$ DNA contexts. Here $b$ counts letters above the chosen minimum and the factor two accounts for phase. This forces at least 3,406 excess charges for every rule in that restricted class, since all other classes still owe their own targets.

The verifier also checks a matching restricted rule. Keep the primary entries and assign offsets 1 and 0 to the two alternating masks beginning with 0 and 1, respectively. It pays exactly 1,073,745,236 charges. The second table removes the entire forced excess by distinguishing the larger letters even when the first mask repeats.

## Exact enumeration

The first count groups contexts by the nonempty mask of the minimum over all 16 letters. A mask with $r$ unmarked positions represents $\sum_{b=0}^{q-1} b^r$ contexts. Choose the minimum, then independently choose one of the $b$ larger symbols at each unmarked position. Use $0^0=1$.

For an ordinary mask, remove the last or first bit to obtain the two window masks. An all-zero restriction means that the window has lost the global minimum. An alternating restriction needs the second table. If only the prefix is exceptional, the program checks that the suffix selects offset 4. If only the suffix is exceptional, the prefix selects offset 0. In both cases every possible exceptional choice gives a positive jump. All ordinary pairs are checked directly. The only cases in which both restrictions are exceptional are the two fully alternating masks.

For these two masks let $V$ be the ordered list of eight larger letters and $X$ its nonempty minimum mask. A specified $X$ with $r$ zeros represents

$$
\sum_{b=0}^{q-2}(q-1-b)b^r
$$

lists with their original minimum, per phase. There are $b$ letters above the minimum of $V$ and $q-1-b$ choices below it for the original minimum.

For the phase starting with a larger letter the lists visible in the two windows are $V$ and $V[1:]$. Pair it with the one-step left rotation of this context. The visible lists there are $V[1:]$ and the left rotation of $V$. This rotation pairs the two phases bijectively. If dropping the first mark leaves no marks, the program checks offsets 0 and 4 at the two full lists, forcing both charges regardless of the short list. Otherwise it uses the short mask directly and checks both advances. The count covers all 13,636 alternating DNA contexts, of which 3,412 charge.

The program checks the number of masks of each weight against binomial coefficients. At each level and for every $r>0$ exactly one quarter of the group charges. For $r=0$ the primary group charges once per constant context and the secondary group once per pair of phases. Hence the total is

$$
q^{16}/4+3q/4+\binom{q}{2}/2=B_q.
$$

This proves the alphabet extension. The program also checks coverage and equality against independent primitive-word counts at each $q$ from 1 through 17.

## Independent DNA check and replay

A second enumeration calls the public selector on windows sharing a 14-letter interior. Fix its minimum and the positions of that minimum. If the interior mask does not alternate, extending either end with a letter at least as large preserves a pair of equal adjacent bits. A smaller letter makes a singleton endpoint mask. In both cases the other interior letters cannot affect either lookup. One representative therefore suffices with weight equal to the number of fillings. For alternating interiors the verifier expands every filling. It checks all 16 ordered endpoint pairs, forwardness and the full weighted count of $4^{16}$ contexts. It also tests every binary context and every fully alternating DNA context directly.

Run `python3.12 -I run.py` using only the standard library. Optimized execution is rejected because the checks use assertions. All counts are integers and the final fraction is reduced exactly. The point interval has zero rounding error. This is a finite computational certificate for one parameter pair, subject to independent review.

## Credits and scope

Marçais et al. (2017) related density to charged contexts. Kille, Groot Koerkamp, McAdams, Liu and Treangen (2024) proved the [necklace lower bound for forward schemes](https://doi.org/10.1093/bioinformatics/btae736). The minimum-mask approach follows the earlier constructions below, especially #46, #407, #423 and #477. The composite-period repairs in #44 and #107 motivated examining alternating positions separately. The second enumeration uses the shared-interior idea from #107. OpenAI Codex assisted with the search, verification and writing.

The merged keddy24-1 result treats (3,4). The following are the earlier open contributions reviewed in [lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology). These are credits for related work and submitted claims, without implying independent acceptance.

| PR | Contributor | Parameters or result |
| --- | --- | --- |
| [#26](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/26) | rterzini | (3,4) |
| [#41](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/41) | sobrien032 | (4,5) |
| [#44](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/44) | sobrien032 | (3,7) |
| [#45](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/45) | sobrien032 | (5,6) |
| [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) | sobrien032 | (6,7) |
| [#83](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/83) | sobrien032 | (3,10) |
| [#84](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/84) | sobrien032 | (4,9) |
| [#96](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/96) | rich2600 | (4,5) |
| [#107](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/107) | sobrien032 | (7,8) |
| [#293](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/293) | bigdegenenergy | (3,4) |
| [#407](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/407) | bjquinn | (8,9) |
| [#423](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/423) | mrcoven94 | (4,13) |
| [#448](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/448) | Nyovelt | (9,10) |
| [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477) | mrcoven94 | (11,12) and (6,13) |
| [#518](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518) | bjquinn | Strict lower bound at (16,1) |
| [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519) | bjquinn | (3,16) |
| [#520](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/520) | bjquinn | (10,11) |
| [#521](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/521) | bjquinn | (12,13) |
| [#522](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/522) | bjquinn | (13,14) |
| [#523](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/523) | bjquinn | (14,15) |
| [#524](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/524) | bjquinn | (15,16) |
| [#594](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/594) | mrcoven94 | Strict lower bounds including (32,2) |
| [#622](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/622) | skippyssk | Seven brief examples and (2,15) |
