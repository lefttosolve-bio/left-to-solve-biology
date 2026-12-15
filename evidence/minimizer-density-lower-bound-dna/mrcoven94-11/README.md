# Exact forward sampling on thirteen DNA bases

The selector in [run.py](run.py) charges **38,347,930 of 268,435,456** contexts. This equals the lower bound for every forward selector at $(w,k)=(13,1)$. The [point interval](claim.json) is

$$
d^*(13,1)=d(f)=g_4(13,1)=\frac{19173965}{134217728}.
$$

This pair satisfies $w\ge 3$ and $k\equiv1\pmod w$ in the [problem statement](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna/agent.txt). The [authors' baseline](https://github.com/treangenlab/sampling-scheme-analysis/tree/0552731d615e9d8349cbf7ce6df1467646a847b0/fwd/dens) has DNA entries for $k=1$ at widths 2 through 6. Of the 30 related open PRs through #884, none claims this pair. The width-13 result in #522 has $k=14$. Independent review is pending.

## Why the other letters matter

Mark the occurrences of the smallest letter in each window. In the circular word `ACACACACACACAG`, the window masks alternate between two values, yet the word has fourteen distinct rotations. Any rule using only the mask would repeat its offsets every two steps. The two advances in each such block sum to two, so a forward rule would charge at least seven times. The class minimum is two.

Here is what the supplied rule does on distinct rotations, starting with the displayed word. The last advance includes the return to the start.

| Circular word | Selected offsets | Advances |
| --- | --- | --- |
| `ACACACACACACAC` | `2 1` | `0 2` |
| `ACACACACACACAG` | `2 1 12 11 10 9 8 7 6 7 6 5 4 3` | `0 12 0 0 0 0 0 0 2 0 0 0 0 0` |

## The selector

Call `f(window)` on thirteen uppercase DNA letters. The answer is an offset from 0 through 12, counted from the left. The rule has no state.

1. Use the order A, C, G, T. Read the minimum marks as a binary integer, leftmost bit most significant. This selects one of 8,191 rows.
2. In 7,979 rows the offset is fixed. The other 212 rows specify up to seven unmarked positions. Read those letters in the listed order. Encode each by its zero-based rank among letters strictly larger than the minimum. For example, if C is the minimum then G gives 0 and T gives 1.
3. Read these digits as a ternary integer, first digit most significant, and return the offset at that index in the row. The empty digit sequence gives index zero.

The script contains the rows in increasing mask order, compressed with zlib and encoded in Base64. After decoding, each row has one byte for the number $r$ of queried positions, then $r$ position bytes and $3^r$ offset bytes. The verifier checks every position, every offset and the end of the stream. Every offset points to a marked site.

## Lower bound without restrictions on the rule

For a length-14 context let $x$ and $y$ be the offsets on its prefix and suffix of length 13. The absolute advance is $J=1+y-x$. Forwardness gives $J\ge0$, the offset range gives $J\le13$, and the context charges exactly when $J>0$.

On a class of least circular period $p$, the suffix window at each rotation is the next prefix window. The offsets cancel when summed around these $p$ distinct rotations, so the advances sum to $p$. At least $\lceil p/13\rceil$ rotations must charge. This argument allows the selector to choose any site in a window.

For each divisor $p$ of 14, exactly $4^p$ contexts have period dividing $p$. Subtract the counts at proper divisors to find the number of contexts of least period $p$, then divide by $p$ to count classes.

| Least period | Contexts | Classes | Minimum per class | Required charges |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 4 | 4 | 1 | 4 |
| 2 | 12 | 6 | 1 | 6 |
| 7 | 16,380 | 2,340 | 1 | 2,340 |
| 14 | 268,419,060 | 19,172,790 | 2 | 38,345,580 |
| Total | 268,435,456 | 19,175,140 | | 38,347,930 |

## Exact verification by counting fillings

Run `python3.12 -I run.py`. The script uses only the standard library and rejects optimized execution so assertions stay active. It visits all 16,383 nonempty masks of the **context** minimum. Dropping the last bit gives the prefix restriction and dropping the first bit gives the suffix restriction.

If a restriction is empty, the unique minimum is at one end. When it leaves, $x=0$ and $J=1+y$. When it enters, $y=12$ and $J=13-x$. The verifier checks every possible offset of the window missing the minimum. Every filling charges.

Otherwise the two restrictions are the actual window masks. Take the union of their queried positions in context coordinates, shifting suffix positions by one. For a minimum with $b$ larger letters and a mask with $z$ zeros, let $u$ be the size of that union. The verifier tries every assignment of the $u$ letters from the $b$ choices. It constructs a representative by filling the remaining zeros with the first larger letter, then calls `f` on both windows and checks $0\le J\le13$.

Changing any of the other $z-u$ letters among the larger letters leaves both masks and both ternary indices unchanged. Thus each test counts exactly $b^{z-u}$ contexts. The union ensures that a letter read twice has the same value in both windows. If $b=0$, only the all-marked mask is possible, with one empty assignment.

The script checks coverage against $\sum_{b=0}^3 b^z$ for each mask with both restrictions nonempty. It makes 359,403 representative tests in this case. Including the two endpoint masks gives $4^{14}$ contexts in total. All counts are integers. The script requires zero excess over the independently computed lower bound before printing the reduced fraction twice. Since no class can fall below its minimum, equality in total implies equality on every class.

## Finding the rows

I started with a binary refinement from the earlier width-13 search in the work leading to #884. It distinguished two kinds of unmarked letters near alternating masks. There were 227 masks where the binary choices affected the output. I expanded those masks to three possible letters at each queried site and initially grouped the letters according to whether they were the smallest queried letter.

I used PySAT with CaDiCaL to choose among the offsets used in each original row. For failing circles I added forwardness constraints and limited the number of selected absolute sites modulo the period to one for proper periods or two for period fourteen. I repeated the search until the tested circles passed, then removed queries whose digits never changed an offset. The resulting table has 87,071 offset bytes. The verifier uses the final table directly and relies on no search assumptions or solver output about correctness.

## Credits

The lower bound is due to [Kille et al. (2024), A near-tight lower bound on the density of forward sampling schemes](https://doi.org/10.1093/bioinformatics/btae736). Marçais et al. (2017) related density to charged contexts. The minimum-mask approach draws on #46, #407, #423, #477 and #524. OpenAI Codex assisted with the construction, verification and writing.

- [#884 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/884) at (11,1) used run comparisons to distinguish identical masks. Its verification and the accompanying width-13 search informed this construction.
- [#868 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/868) at (7,1) used comparisons between unmarked letters two positions apart.
- [#865 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/865) at (8,1) used block comparisons to resolve repeating masks.
- [#864 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/864) at (9,1) refined the alternating masks.
- [#861 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/861) at (10,1) verified all DNA rotations.
- [#856 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/856) at (12,1) used threshold constraints and counted fillings of a minimum mask.
- [#841 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) at (5,11) isolated the alternating case.

The merged keddy24-1 result concerns (3,4). The remaining 23 related open PRs are credited below. Listing a PR does not imply acceptance.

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
| [#622](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/622) | skippyssk | Seven brief examples, (6,1) and (2,15) |
