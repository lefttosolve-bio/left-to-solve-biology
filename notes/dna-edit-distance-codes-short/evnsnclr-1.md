# The exact value of E₄(6,4)

**Theorem.** A set of length-six words over a four-symbol alphabet with pairwise unit-cost Levenshtein distance at least four has at most 30 members. Abraham Yeung’s 30-word construction attains the bound. Thus **E₄(6,4) = 30**.

This computer-assisted proof excludes every possible 31-word code. Any larger code would contain one. The upper bound uses exhaustive integer searches and makes no symmetry assumption about the code. The accompanying source is part of the proof. This is a computational result for independent review, without a Lean formalization or a hosted certification.

## 1. The lower bound

Write A, C, G, T for 0, 1, 2, 3. The following list is Yeung’s published construction [1, 2], with only the alphabet changed.

```text
AAATTT  AACACC  AATCGG  ACTGCA  AGAGAG  AGCCTA
ATGGTC  ATTAAT  CAGTAC  CCACAA  CCCGGG  CCGATT
CGGCCG  CGTTGA  CTAAGC  CTCTCT  GAAGGA  GACCAT
GCGCGC  GGATCC  GGGAAA  GGTGTT  GTACTG  TATATA
TCAACG  TCCTTC  TGCAGT  TTCGAA  TTGTGG  TTTCCC
```

The program `witness.py` checks the transcription against the published SHA-256, checks distinctness and length, and computes all 435 distances. Exactly 312 pairs have distance four, 78 have distance five and 45 have distance six.

## 2. Exact compatibility

Join two words by an edge when their distance is at least four. A code is a clique in this graph of 4,096 vertices. We use the ordinary edit-distance recurrence. For prefixes of lengths i and j, take the minimum of the two shorter-prefix gap costs plus one and the diagonal cost plus the indicator that the last symbols differ. The boundary cost against an empty prefix is the other prefix’s length.

There is also a direct test. A path of cost at most three between equal-length words either uses at most three substitutions, or uses one deletion and one insertion with at most one substitution. Consequently two words are compatible exactly when their Hamming distance is at least four and **every** pair of one-symbol deletions, one from each word, has Hamming distance at least two. The converse follows by aligning the shortened words and reinstating the two gaps.

The program `audit.cpp` checks both implementations of the direct test against the recurrence on all 8,386,560 unordered pairs of distinct words, in both orders, and all 4,096 self pairs.

---

# The first-letter restriction

## 3. A large code must balance both endpoints

**Lemma.** In a 31-word code, every symbol occurs at most eight times in the first position and at most eight times in the last position.

Group words by first symbol. For any common first symbol a, the edit distance between ax and ay equals that between x and y. In the prefix recurrence starting from the left, matching the two initial symbols gives the latter distance. Dropping one of them cannot do better by the triangle inequality. Reversal gives the analogous fact for a common last symbol.

**Enumerating nine suffixes.** Suppose a group has at least nine words. Its five-symbol suffixes contain a nine-clique. In `imbalance.cpp`, enumerate these cliques up to simultaneous alphabet permutations and simultaneous suffix reversal. Encode each suffix as an integer, sort the nine integers, and retain the lexicographically smallest list among the 48 images. There are **58,427** representatives.

The minimum integer of a canonical list is the minimum over its own orbit. No member can have an orbit minimum below that first integer. These necessary conditions justify the early filtering in `getroots`. The later canonical test compares complete lists. Suffix reversal alone need not preserve compatibility across different first-letter groups. For this reason the search restores **both** suffix orientations before trying the 12 ordered pairs of distinct initial symbols. Global alphabet permutations preserve every distance.

**Bounding the largest group.** For each representative, intersect the neighborhoods of its nine vertices. The search for three pairwise adjacent vertices in that intersection finds none. A 12-word group would contain such a triple, so the largest group has size at most 11.

If its size is nine, the remaining 22 words force another group of size at least eight. If it has size ten or eleven, at least 20 words remain, forcing another group of size at least seven. Thus it suffices to start with two groups contributing 9 + 8 or 10 + 7 words. The program tries every compatible tenth suffix when the latter case applies.

| Words selected | Compatible 17-word starts | Completions to 31 |
|---|---:|---:|
| Nine and eight | 138,913 | 0 |
| Ten and seven | 67,826 | 0 |

For each start, the program searches all vertices compatible with those 17 words, including words in the two groups already used. The largest pool has 99 vertices. No 14-clique in any pool completes a code. The coloring argument in Section 4 justifies this step. Reversing all six positions proves the assertion for last symbols. This proves the lemma.

---

# The endpoint matrix

## 4. Why the clique searches are exhaustive

At each step the candidate set contains all eligible neighbors of the words selected so far. To choose another word, branch over candidates in a fixed order, exclude previously tried alternatives, and intersect with the chosen word’s neighborhood. Every completion has a first selected vertex in this order. Iterating this rule covers each possible subset.

To seek m more vertices, one may first form m − 1 disjoint independent sets greedily. No clique uses two vertices of a single such set. Every m-clique therefore meets the leftover set. Branch on its first leftover vertex, **keeping the colored vertices available as neighbors**. If nothing is left over, the node closes. The alternative implementation in `complete` orders the vertices by color. Each initial segment needs at most the number of colors it contains, so the same bound applies while branching backwards.

## 5. Reducing the endpoint counts to three cases

Let M(a,b) count the words that begin in a and end in b. Each of the four rows and four columns sums to at most eight by the lemma. Their respective totals are 31, so each direction has three full lines of size eight and one short line of size seven. A cell has at most four words. Two words in it already agree in two positions and must differ in every interior position.

**Case H.** Some full row and full column intersect in three or four words. Section 7 handles both sizes.

Otherwise every entry of the three-by-three full-row, full-column block is at most two. Write z for its total deficit from 18. The three full rows contain 24 words, so these rows contribute 6 + z words to the short column. Its remaining entry, at the intersection of the two short lines, is 1 − z. Nonnegativity forces z to be zero or one.

**Case B.** If z = 0, every cell contains two words except the short-row, short-column cell, which contains one.

**Case X.** If z = 1, the full block has one singleton at (r,s). Write p for the short row and q for the short column. The row and column sums force triples at (r,q) and (p,s), an empty cell at (p,q), and pairs everywhere else.

The independent script `partition.py` counts 2,848,624 labelled integer matrices satisfying the size and margin constraints. Cases B and X account for 16 and 144 respectively. Case H accounts for the remaining 2,848,464. Permuting rows and columns separately here merely displays counts. The searches on words use only simultaneous symbol permutations and reversal.

---

# Completing pairs and triples

## 6. Joining the two lines through a cell

Choose a cell and its complete list of k words, called the seed. Enumerate the remaining words of its row and column separately, subject to all within-line distances. For each possible additional row word, start with a bit for every column completion. Clear a bit if the column completion contains any word incompatible with that row word. Intersect these bitsets over the additional row words. Each surviving bit gives a compatible union of the two lines, and every such union survives. The k common words were already tested on both sides.

**Case B — one singleton.** At least two alphabet symbols have both a full row and a full column. Relabel one of them 0. The cell (0,0) contains a pair. In `balanced.cpp`, take one pair from each orbit under the permutations fixing 0 and optional reversal. There are 660 representatives. The six other words on each of the two lines must form three pairs, one pair per remaining cell.

Each compatible union has 14 words. Two of rows 1, 2, 3 are full. Try their indices in increasing order, hence (1,2), (1,3) or (2,3). Each needs three further pairs because it already has two words in column 0. The enumeration finds 102,273 ways to add the first such row, counting visits. None adds a second to reach 26 words. This excludes Case B.

**Case X — two triples.** In the notation of Section 5, rename r to 0. Rename q to 1 if it differs from r. Thus the triple (r,q) has labels (0,b) with b equal to 0 or 1. Use only permutations fixing both labels to reduce the seeds. Reversal would exchange the short and full directions here, so this step omits it.

The program `exceptional.cpp` tries all three possibilities for s among columns other than b, and all three for p among nonzero rows. The remaining row-0 counts are 2, 2, 1. Column b needs two additional pairs and nothing in row p. Each compatible union has 12 words. Both other full rows need three more pairs, so enumerate them in whichever order gives the smaller candidate set first.

Only four visits reach 24 words. Each needs a triple at (p,s) in the short row. Even before demanding compatibility within the triple, the available word counts are 1, 1, 0 and 1. The source checks for the triple and both other pairs. The separate program `check_partials.py` verifies the obstruction using the four recorded partial codes and the ordinary distance recurrence. This excludes Case X.

| Surviving branch | Short row p | Column s | Available words | Required |
|---|---:|---:|---:|---:|
| 1 | 1 | 0 | 1 | 3 |
| 2 | 1 | 0 | 1 | 3 |
| 3 | 1 | 3 | 0 | 3 |
| 4 | 1 | 3 | 1 | 3 |

---

# The remaining intersections

## 7. A full row and column share at least three words

In Case H choose any such intersection. Relabel its endpoints (0,b), where b is 0 for equal endpoints and 1 otherwise. The cell size k is three or four. Enumerate all k-cliques in that cell. For each list, try the simultaneous permutations fixing 0 and b, and each of these followed by reversal and the swap of 0 with b. If b = 0 the swap is the identity. These transformations preserve the chosen cell and map full lines to full lines.

The search keeps the lexicographically least sorted seed in each orbit. Each possible solution has an image with this representative. **Only the choice of representative is restricted.** The remaining words need not be invariant under any transformation. Independent enumeration on strings in `seeds.py` reproduces every seed count below.

| Cell size | Endpoint relation | Raw seeds | Representatives |
|---|---|---:|---:|
| 3 | Equal | 18,976 | 1,662 |
| 3 | Different | 18,976 | 4,838 |
| 4 | Equal | 1,672 | 169 |
| 4 | Different | 1,672 | 447 |

The program `heavy.cpp` extends each seed by exactly 8 − k words outside its cell on each line. The bitset join of Section 6 leaves 16 − k distinct words. For each of the other nine cells it intersects all compatibility masks of this union. Any future word lies in one of these nine cells.

**Completing the remaining lines.** The search chooses either rows or columns and stays in that direction. Of the three remaining lines, two must be full. Therefore *any two* contain at least one full line. Try each of two selected lines as full. With one full line added, try each of the other two as the second full line. Complete the last line to seven. If a line already has t words, this means searching its eligible vertices for a clique of size 8 − t or 7 − t. The ordering scores affect efficiency only.

Each clique search uses Section 4 and retains all neighbors consistent with earlier choices. It is safe to omit further tests of the perpendicular line totals, since doing so only enlarges the search. All four runs finish without a 31-word code.

**Conclusion.** Section 3 forces the endpoint margins. Section 5 lists every possible case, and Sections 6 and 7 exclude all of them. No 31-word code exists. The witness in Section 1 proves the matching lower bound. Hence **E₄(6,4) = 30**.

---

# Reproduction record

## 8. Enumeration totals

A join is a compatible choice of a row completion and a column completion through a representative seed. These are visits, and a partial code can be reached more than once. In the table, b specifies whether the initial and final symbols of the chosen cell agree (0) or differ (1).

| Case | b | Seeds | Compatible joins | Size 31 |
|---|---:|---:|---:|---:|
| B | 0 | 660 | 1,007,344,973 | 0 |
| X | 0 | 3,199 | 504,398,995 | 0 |
| X | 1 | 9,520 | 1,418,476,610 | 0 |
| H, k = 3 | 0 | 1,662 | 163,416,151 | 0 |
| H, k = 3 | 1 | 4,838 | 450,278,413 | 0 |
| H, k = 4 | 0 | 169 | 502,315 | 0 |
| H, k = 4 | 1 | 447 | 997,071 | 0 |
| Total |  | 20,495 | 3,545,414,528 | 0 |

## 9. How to reproduce the computation

From the extracted source directory, use Python 3.9 or later and a 64-bit GNU C++17 toolchain with libstdc++. The local computation used GCC 14.2 on Linux. No network, external solver or input files are needed. For eight available CPU cores, run the following command.

```sh
python3 -I verify.py -j 8
```

The driver builds fresh executables, checks the witness, audits all distance predicates, checks the matrix partition and seed orbits, and repeats the search in 16 work units. Each search covers a complete range of seed indices without gaps or overlaps. Different searches may revisit the same code. Every executable must finish successfully before the driver prints the exact interval [30, 30]. With `--quick`, the driver skips the upper-bound searches and reports only preliminary checks.

Search decisions use exact integer arithmetic. Timing data are informational. Confidence rests on the proofs of coverage, the source and its execution. The accompanying logs are checkpoints for comparison. The native computation requires a separate human review under the current Left to Solve infrastructure.

## References

[1] Abraham Yeung, [Coding Agents for Coding Theory](https://arxiv.org/abs/2609.39081), 2026. The appendix gives the 30-word code.

[2] Abraham Yeung, [Bounds on edit-metric codes](https://abrahamyeung.com/edit-codes/), December 5, 2026. The reported interval was 30–32. [Original witness](https://abrahamyeung.com/edit-codes/codes/edit4_n6_d4_size30.txt).

[3] Sheridan Houghten, [Optimal Quaternary Edit-Metric Codes](https://cosc.brocku.ca/~shoughten/quaternaryedit.html). The table credits the prior upper bound of 32 to Ashlock and Houghten.

[4] Left to Solve, [Quaternary edit-distance codes](https://lefttosolve.com/biology/p/dna-edit-distance-codes-short/agent.txt). Problem definition and verification contract.


---

## Appendix A. Native verification for human review

The problem ID is `dna-edit-distance-codes-short`. The contribution is the unrestricted upper bound of 30. The lower-bound witness is Abraham Yeung’s. The AI-assisted search, proof and verifier were developed in ChatGPT with GPT-6 and parallel research agents. They use no external solver, network service, trusted search result or floating-point bound. The published construction is checked separately and is never a restriction on the upper-bound searches.

This standalone note provides a complete native replay for maintainers. The implementation uses C++17 with a Python driver and requires more than the hosted Python-only budget on one core. It should be reviewed as a note. It makes no claim of passing that hosted runner. The local driver reports an exact interval only after completing every search.

### Extraction

Save the raw Markdown as `note.md`. In the same working directory, save the following program as `extract.py`. It checks each source against the listed digest and creates a fresh directory. Alternatively, copy the ten named code blocks into individual files. Inspect the source before compiling.

```python
"""Extract the source files from the standalone note to a new directory."""
import sys, re
from pathlib import Path
from hashlib import sha256
note = Path(sys.argv[1]).read_text(encoding='utf-8')
dest = Path(sys.argv[2])
files = re.findall(r'^### File `([a-z_]+\.(?:py|cpp))`\n\nSHA-256 `([0-9a-f]{64})`\n\n```(?:python|cpp)\n(.*?)^```$', note, re.M | re.S)
if len(files)!=10 or len({n for n,_,_ in files})!=10:
    raise ValueError('Expected ten different sources')
dest.mkdir(exist_ok=False)
for name, digest, body in files:
    data=body.encode('utf-8')
    if sha256(data).hexdigest()!=digest:
        raise ValueError(name)
    (dest/name).write_bytes(data)
print('Verified and extracted ten source files.')
```

Run the following commands on a 64-bit Linux host with Python 3 and GNU g++.

```sh
python3 -I extract.py note.md source
cd source
python3 -I verify.py -j 8
```

### Search log

The following transcript records a complete local replay. The runtime depends on the machine. Each inclusive range is assigned once per family. The words “crosses” and “joins” both count compatible unions of the selected row and column. In the last search family, depth counts are visits immediately after completing a line, including the initial pair of lines. The source regenerates the result without using this transcript.

```text
{"d": 4, "distances": {"4": 312, "5": 78, "6": 45}, "n": 6, "size": 30, "source_sha256": "fc6fb24268384a77f148646c7760bb3049b57258d28386310f392f89675a270f", "words": ["AAATTT", "AACACC", "AATCGG", "ACTGCA", "AGAGAG", "AGCCTA", "ATGGTC", "ATTAAT", "CAGTAC", "CCACAA", "CCCGGG", "CCGATT", "CGGCCG", "CGTTGA", "CTAAGC", "CTCTCT", "GAAGGA", "GACCAT", "GCGCGC", "GGATCC", "GGGAAA", "GGTGTT", "GTACTG", "TATATA", "TCAACG", "TCCTTC", "TGCAGT", "TTCGAA", "TTGTGG", "TTTCCC"]}
cap two 1 with short lines fixed, 16 with arbitrary labels
exceptional 9 with short lines fixed, 144 with arbitrary labels
heavy maximum 3 25059 with short lines fixed, 400944 with arbitrary labels
heavy maximum 4 152970 with short lines fixed, 2447520 with arbitrary labels
Total labelled endpoint matrices: 2848624
cap-two 2 0 raw 7476 classes 660
exceptional 3 0 raw 18976 classes 3199
heavy 3 0 raw 18976 classes 1662
heavy 4 0 raw 1672 classes 169
exceptional 3 1 raw 18976 classes 9520
heavy 3 1 raw 18976 classes 4838
heavy 4 1 raw 1672 classes 447
short row 1 singleton column 0 possible words 1 possible triples 0
short row 1 singleton column 0 possible words 1 possible triples 0
short row 1 singleton column 3 possible words 0 possible triples 0
short row 1 singleton column 3 possible words 1 possible triples 0
distance 0 count 4096
distance 1 count 36864
distance 2 count 355494
distance 3 count 1602378
distance 4 count 3272994
distance 5 count 2560482
distance 6 count 558348
PASS all three predicates agree
START imbalance
START balanced 1 330
START balanced 331 660
START exceptional 0 1 3199
START exceptional 1 7201 9520
START exceptional 1 4801 7200
START exceptional 1 1 2500
START exceptional 1 2501 4800
DONE exceptional 1 7201 9520 
Total seeds 9520 checked 2320 rows 6251495 cols 2210592 crosses 135052343 next_full 146254 two_full 2 final_pairs 0 seconds 27.1717
No size 31 exceptional solution for b=1 in seeds 7201..9520
START heavy 3 0 1 800
DONE exceptional 1 4801 7200 
Total seeds 9520 checked 2400 rows 6438263 cols 5708288 crosses 411066440 next_full 303543 two_full 0 final_pairs 0 seconds 68.8363
No size 31 exceptional solution for b=1 in seeds 4801..7200
START heavy 3 0 801 1662
DONE balanced 331 660 
seed 660 count 330 rows 5963994 cols 8831732 crosses 286396828 next_full 30775 two_full 0 final_pairs 0 seconds 66.9586
No solution of size 31 in endpoint cap-two case, seeds 331..660
START heavy 3 1 1 800
DONE exceptional 0 1 3199 
Total seeds 3199 checked 3199 rows 8966768 cols 6550752 crosses 504398995 next_full 347280 two_full 0 final_pairs 0 seconds 82.502
No size 31 exceptional solution for b=0 in seeds 1..3199
START heavy 3 1 801 1800
DONE exceptional 1 1 2500 
Total seeds 9520 checked 2500 rows 8479228 cols 6105022 crosses 528232286 next_full 351810 two_full 2 final_pairs 0 seconds 86.1577
No size 31 exceptional solution for b=1 in seeds 1..2500
START heavy 3 1 1801 3200
DONE exceptional 1 2501 4800 
Total seeds 9520 checked 2300 rows 5356456 cols 5362786 crosses 344125541 next_full 257015 two_full 0 final_pairs 0 seconds 60.0446
No size 31 exceptional solution for b=1 in seeds 2501..4800
START heavy 3 1 3201 4838
DONE heavy 3 0 801 1662 
k 3 b 0 cores 18976 canonical 1662 range 801 1662
checked 862 rows 1765936 columns 2897267 crosses 68338605
depths 13=68338605 17=16718 18=124846 19=84089 20=1405
PASS no extension to 31
START heavy 4 0 1 169
DONE heavy 4 0 1 169 
k 4 b 0 cores 1672 canonical 169 range 1 169
checked 169 rows 23989 columns 22068 crosses 502315
depths 12=502315 16=74 17=13679 18=26811 19=1678 20=52
PASS no extension to 31
START heavy 4 1 1 447
DONE heavy 4 1 1 447 
k 4 b 1 cores 1672 canonical 447 range 1 447
checked 447 rows 62534 columns 55153 crosses 997071
depths 12=997071 16=67 17=23339 18=56680 19=8638 20=274 24=10 25=8
PASS no extension to 31
DONE imbalance 
9-block representatives 58427
extra singles 1250, extra pairs 62, extra triples 0
(9,8) 138913, (10,7) 67826
largest residual 99, completion calls 206756
PASS: no 31-word code has nine words with the same first letter.
DONE heavy 3 1 801 1800 
k 3 b 1 cores 18976 canonical 4838 range 801 1800
checked 1000 rows 3072939 columns 3708931 crosses 97982527
depths 13=97982527 17=934 18=95773 19=102352 20=1545 21=4 24=3
PASS no extension to 31
DONE heavy 3 0 1 800 
k 3 b 0 cores 18976 canonical 1662 range 1 800
checked 800 rows 2498430 columns 3157807 crosses 95077546
depths 13=95077546 17=2642 18=78209 19=82898 20=942 21=2 24=4
PASS no extension to 31
DONE heavy 3 1 1 800 
k 3 b 1 cores 18976 canonical 4838 range 1 800
checked 800 rows 3951960 columns 2894462 crosses 136369597
depths 13=136369597 17=3244 18=113594 19=140977 20=2371 21=20 24=4
PASS no extension to 31
DONE heavy 3 1 1801 3200 
k 3 b 1 cores 18976 canonical 4838 range 1801 3200
checked 1400 rows 3515620 columns 4855303 crosses 119928586
depths 13=119928586 17=14661 18=170398 19=147462 20=2293 21=4 24=4
PASS no extension to 31
DONE balanced 1 330 
seed 330 count 330 rows 8890233 cols 15534742 crosses 720948145 next_full 71498 two_full 0 final_pairs 0 seconds 160.417
No solution of size 31 in endpoint cap-two case, seeds 1..330
DONE heavy 3 1 3201 4838 
k 3 b 1 cores 18976 canonical 4838 range 3201 4838
checked 1638 rows 2883647 columns 5165627 crosses 95997703
depths 13=95997703 17=8119 18=143583 19=129800 20=2695 21=12
PASS no extension to 31
All 16 native searches passed in 317.7 s.
{"interval": ["30", "30"]}
```

## Appendix B. Source files

### File `verify.py`

SHA-256 `f443daaab9ba6da47919366a7f0751fb4d7d8bfc79f261e876557a9f87fd330e`

```python
#!/usr/bin/env python3
"""Offline native replay of the E4(6,4) proof. Python 3.9+ and GCC 12+.

No logs or prebuilt binaries are needed. A successful run always recomputes
every case. --quick only audits the metric, partition, seeds and witness.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
# Ranges are inclusive. Each list gives the inclusive last index of a part.
# The compiled programs enumerate the representatives themselves.
RANGES = [
    ("balanced", (), [330, 660]),
    ("exceptional", (0,), [3199]),
    ("exceptional", (1,), [2500, 4800, 7200, 9520]),
    ("heavy", (3, 0), [800, 1662]),
    ("heavy", (3, 1), [800, 1800, 3200, 4838]),
    ("heavy", (4, 0), [169]),
    ("heavy", (4, 1), [447]),
]

def tasks():
    yield ('imbalance', ())
    for name, head, ends in RANGES:
        lo = 1
        for hi in ends:
            if hi < lo:
                raise ValueError('invalid partition')
            yield name, (*head, lo, hi)
            lo = hi + 1

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-j', '--jobs', type=int, default=1, help='number of parallel local checks')
    parser.add_argument('--quick', action='store_true')
    parser.add_argument('--compiler', default='g++')
    parser.add_argument('--portable', action='store_true', help='omit -march=native')
    opt = parser.parse_args()
    started = time.monotonic()
    if opt.jobs < 1:
        parser.error('jobs must be positive')
    for script in ('witness.py','partition.py','seeds.py','check_partials.py'):
        subprocess.run([sys.executable, '-I', str(ROOT/script)], check=True)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        def compile_one(name):
            flags = ['-std=c++17','-O3','-Wall','-Wextra']
            if not opt.portable:
                flags.append('-march=native')
            subprocess.run([opt.compiler, *flags, str(ROOT/(name+'.cpp')), '-o', str(tmp/name)], check=True)
        def run_one(name, args):
            label = ' '.join([name, *map(str,args)])
            print('START', label, flush=True)
            cmd = [str(tmp/name), *map(str,args)]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode:
                raise RuntimeError(f'{label} returned {r.returncode}\n{r.stdout}\n{r.stderr}')
            lines = r.stdout.splitlines()
            if name == 'heavy':
                k,b,lo,hi=args
                total = next(ends[-1] for n,h,ends in RANGES if n==name and h==(k,b))
                expected = f'canonical {total} range {lo} {hi}'
                if (expected not in lines[0] or not lines[1].startswith(f'checked {hi-lo+1} ')
                        or lines[-1]!='PASS no extension to 31'):
                    raise ValueError(r.stdout)
            elif name == 'imbalance':
                if not lines[-1].startswith('PASS:') or lines[0]!='9-block representatives 58427':
                    raise ValueError(r.stdout)
            else:
                lo,hi=args[-2:]
                if not lines[-1].startswith('No ') or not lines[-1].endswith(f'seeds {lo}..{hi}'):
                    raise ValueError(r.stdout)
            print('DONE', label, '\n'+'\n'.join(lines[-(5 if name=='imbalance' else 4 if name=='heavy' else 2):]), flush=True)
            return label
        compile_one('audit')
        subprocess.run([str(tmp/'audit')], check=True)
        if opt.quick:
            print('Quick checks passed. The upper-bound searches were skipped.')
            return
        work=list(tasks())
        with ThreadPoolExecutor(max_workers=opt.jobs) as pool:
            list(pool.map(compile_one, ('heavy','balanced','exceptional','imbalance')))
            jobs=[pool.submit(run_one,n,args) for n,args in work]
            completed=[f.result() for f in as_completed(jobs)]
        if len(set(completed))!=len(work):
            raise ValueError('incomplete replay')
    print(f'All {len(work)} native searches passed in {time.monotonic()-started:.1f} s.',flush=True)
    print(json.dumps({'interval':['30','30']}))

if __name__=='__main__':
    main()
```

### File `witness.py`

SHA-256 `fc0649501396d6e90e40e8a9bdfed8dd41489243b10867dca2f65b325065222b`

```python
"""Yeung's lower bound, transcribed in base four. Exact unit-cost distances."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json

BASE4 = """
000333 001011 003122 013210 020202 021130
032231 033003 102301 110100 111222 112033
122112 123320 130021 131313 200220 201103
212121 220311 222000 223233 230132 303030
310012 311331 321023 331200 332322 333111
""".split()

def distance(s, t):
    row = list(range(len(t) + 1))
    for i, a in enumerate(s, 1):
        prev, row = row, [i]
        for j, b in enumerate(t, 1):
            row.append(min(prev[j] + 1, row[-1] + 1, prev[j-1] + (a != b)))
    return row[-1]

def main():
    raw = ("\n".join(sorted(BASE4)) + "\n").encode("ascii")
    digest = sha256(raw).hexdigest()
    if digest != "fc6fb24268384a77f148646c7760bb3049b57258d28386310f392f89675a270f":
        raise ValueError("Transcription differs from Yeung's published list")
    words = [w.translate(str.maketrans("0123", "ACGT")) for w in BASE4]
    if len(set(words)) != len(words) or len(words) != 30:
        raise ValueError("Size or duplicate error")
    if any(len(w) != 6 or set(w) - set("ACGT") for w in words):
        raise ValueError("Invalid word")
    hist = Counter(distance(a, b) for a, b in combinations(words, 2))
    if min(hist) != 4 or sum(hist.values()) != 435:
        raise ValueError(hist)
    print(json.dumps(dict(n=6, d=4, size=len(words), words=words, distances=hist,
                          source_sha256=digest), sort_keys=True))

if __name__ == "__main__":
    main()
```

### File `partition.py`

SHA-256 `0bd068be50f6062ec4a7fef3bc60a701177cbcab40fce7f7e0a8d7b08d4d65b5`

```python
"""Check all possible ordered endpoint counts after the imbalance reduction.

This is a redundant verification of the combinatorial case split. A matrix
need not be realizable by actual words to be counted. The script uses only the
Python standard library. It does not need any search logs.
"""
from collections import Counter
from itertools import product


def main():
    # 31 = 8+8+8+7 with individual row and column sums at most eight.
    # Permute the named rows and columns of the count matrix independently
    # to place the two deficient lines last. This is only an accounting
    # device, never an assumed isometry on words.
    rows = [r for r in product(range(5), repeat=4) if sum(r) == 8]
    counts = Counter()
    for a, b, c in product(rows, repeat=3):
        tail = tuple(t - x - y - z for t,x,y,z in zip((8,8,8,7),a,b,c))
        if min(tail) < 0 or max(tail) > 4:
            continue
        matrix = (a, b, c, tail)
        heavy = max(x for row in (a,b,c) for x in row[:3])
        if heavy >= 3:
            counts['heavy maximum ' + str(heavy)] += 1
        elif max(map(max, matrix)) <= 2:
            if matrix != ((2,2,2,2), (2,2,2,2), (2,2,2,2), (2,2,2,1)):
                raise ArithmeticError(matrix)
            counts['cap two'] += 1
        else:
            holes = [(i,j) for i in range(3) for j in range(3)
                     if matrix[i][j] != 2]
            if len(holes) != 1:
                raise ArithmeticError(matrix)
            r, s = holes[0]
            expected = [[2] * 4 for _ in range(4)]
            expected[r][s] = 1
            expected[r][3] = expected[3][s] = 3
            expected[3][3] = 0
            if matrix != tuple(map(tuple, expected)):
                raise ArithmeticError(matrix)
            counts['exceptional'] += 1
    for key, n in sorted(counts.items()):
        print(key, n, "with short lines fixed,", 16*n, "with arbitrary labels")
    print("Total labelled endpoint matrices:", 16*sum(counts.values()))


if __name__ == "__main__":
    main()
```

### File `seeds.py`

SHA-256 `e3e6f68416a6a76b59fa7a9087bd692dbc4d1d4815c9e01d5cab55dc25c40548`

```python
"""Independent census of endpoint-cell seeds, using Python 3 and no dependencies.

A seed consists of words sharing both endpoints. This checks the counts of
the cases at the top of the search only. The remaining search is separate.
"""
from itertools import permutations, product

alphabet = "0123"
words = tuple(map("".join, product(alphabet, repeat=4)))


def distance(a, b):
    row = list(range(len(b) + 1))
    for x in a:
        nxt = [row[0] + 1]
        for j, y in enumerate(b):
            nxt.append(min(nxt[-1] + 1, row[j + 1] + 1, row[j] + (x != y)))
        row = nxt
    return row[-1]


def seeds(b):
    cell = ["0" + w + b for w in words]
    later = {}
    for i, x in enumerate(cell):
        later[x] = {y for y in cell[i+1:] if distance(x, y) >= 4}
    for x in cell:
        for y in later[x]:
            yield (x, y)
            for z in later[x] & later[y]:
                yield (x, y, z)
                for u in later[x] & later[y] & later[z]:
                    yield (x, y, z, u)


def group(b, allow_reversal):
    for p in permutations(alphabet):
        for rev in range(1 + int(allow_reversal)):
            # First form the complete action on words, then keep only maps
            # preserving the anchor cell as a set.
            table = str.maketrans(alphabet, "".join(p))
            step = -1 if rev else 1
            if ("0" + b)[::step].translate(table) == "0" + b:
                yield table, step


def count(choices, transformations):
    unseen = set(choices)
    n = 0
    while unseen:
        seed = next(iter(unseen))
        for table, step in transformations:
            image = tuple(sorted(w[::step].translate(table) for w in seed))
            if image not in choices:
                raise ArithmeticError(image)
            unseen.discard(image)
        n += 1
    return n


for b in "01":
    options = {2: set(), 3: set(), 4: set()}
    for s in seeds(b):
        options[len(s)].add(s)
    for k in (2, 3, 4):
        if k == 2 and b == "1":
            continue
        choices = options[k]
        if k == 3:
            n = count(choices, tuple(group(b, False)))
            print("exceptional", k, b, "raw", len(choices), "classes", n)
        n = count(choices, tuple(group(b, True)))
        print("cap-two" if k == 2 else "heavy", k, b,
              "raw", len(choices), "classes", n)
```

### File `check_partials.py`

SHA-256 `7b0af4c6e66229f588cc7bfe1a99196f6afaf6505866f5cb907d3dfd88f09fc5`

```python
from itertools import combinations, product
from collections import Counter

def digits(w):
    return tuple((w >> (2 * k)) & 3 for k in reversed(range(6)))

def distance(s,t):
    d=list(range(7))
    for i,x in enumerate(s,1):
        new=[i]
        for j,y in enumerate(t,1):
            new.append(min(d[j]+1,new[-1]+1,d[j-1]+(x!=y)))
        d=new
    return d[-1]

# The only 24-word branches recorded in the exceptional search.
# These can be printed for comparison by inserting a loop over code[0..23]
# immediately before close_exception(6-r-s,v[4]%4) in exceptional.cpp.
partials = [
    [37, 381, 705, 82, 950, 143, 875, 248, 2537, 2645, 3461, 3897, 3242, 3570, 3191, 3987, 3072, 3416, 2371, 2815, 2462, 2570, 2356, 2720],
    [37, 381, 705, 82, 950, 143, 875, 248, 2537, 2645, 3461, 3897, 3242, 3570, 3191, 3987, 3072, 3416, 2371, 3071, 2462, 2570, 2356, 2720],
    [329, 685, 1013, 40, 404, 318, 730, 483, 2061, 2645, 3641, 3937, 3094, 3498, 3260, 3328, 3447, 4043, 2256, 2412, 2502, 2594, 2815, 2983],
    [329, 685, 1013, 40, 404, 318, 730, 483, 2061, 2645, 3641, 3937, 3094, 3498, 3328, 4028, 3447, 4043, 2502, 2594, 2815, 2983, 2256, 2412],
]
for sequence in partials:
    words=[digits(w) for w in sequence]
    assert len(words)==24 and min(distance(x,y) for x,y in combinations(words,2))>=4
    first=Counter(w[0] for w in words)
    last=Counter(w[-1] for w in words)
    p,=[i for i in range(4) if first[i]==0]
    s,=[i for i in range(4) if last[i]==5]
    choices=[w for w in product(range(4), repeat=6)
             if w[0]==p and w[-1]==s and all(distance(w,v)>=4 for v in words)]
    triples=[t for t in combinations(choices,3) if all(distance(x,y)>=4 for x,y in combinations(t,2))]
    print('short row',p,'singleton column',s,'possible words',len(choices),'possible triples',len(triples))
    assert not triples
```

### File `audit.cpp`

SHA-256 `ff1618725ef7745566f65db42855ccd62c66230482a507b00ae780d81cc0ff52`

```cpp
// Check the exact predicates used by all three search programs against
// Wagner-Fischer on every input, including self pairs and both orders.
#include <bits/stdc++.h>
#define DISTANCE_AUDIT
#define EXCEPTIONAL_CASE
namespace line_check {
#include "balanced.cpp"
}
namespace first_check {
#include "imbalance.cpp"
}
namespace core_check {
#include "heavy.cpp"
}
int flip(int x) {
  int y=0;
  for(int i=0;i<6;i++){y=4*y+x%4; x/=4;}
  return y;
}
int main() {
  unsigned hist[7]{};
  for (int x=0;x<4096;x++) {
    if (line_check::word(line_check::cellof(x),line_check::middle(x))!=x ||
        core_check::wordof(core_check::loc(x),core_check::mid(x))!=x ||
        flip(flip(x))!=x) return 1;
    for (int y=0;y<=x;y++) {
      int d=core_check::edit(x,y);
      bool compatible=d>=4;
      if (line_check::compatible(x,y)!=compatible ||
          line_check::compatible(y,x)!=compatible ||
          first_check::ok(flip(x),flip(y))!=compatible ||
          first_check::ok(flip(y),flip(x))!=compatible) {
        std::cerr<<"distance discrepancy "<<x<<" "<<y<<std::endl;
        return 2;
      }
      hist[d]++;
    }
  }
  for (int i=0;i<=6;i++)std::cout<<"distance "<<i<<" count "<<hist[i]<<"\n";
  std::cout<<"PASS all three predicates agree\n";
}
```

### File `imbalance.cpp`

SHA-256 `fb79c2a71f1df81d25f9be134dbd454c89359bbe4ace9719a921292c3e95a651`

```cpp
// Exhaustive check: every length-6, edit-distance-4 code with >=31 words
// uses each first letter at most 8 times. Reversal gives the last letter.
// Build: g++ -O3 -std=c++17 -march=native imbalance.cpp -o imbalance
// Option on AVX-512 hardware: -mprefer-vector-width=512
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr int N = 1024;
constexpr int T = 31;

// Symbol i occupies bits 2*i and 2*i+1. The first symbol is the
// least significant digit. Prefix a and suffix v form the integer 4*v+a.
int ham(int x, int y) {
  int z = x ^ y;
  return __builtin_popcount((z | (z >> 1)) & 0x555);
}
int drop(int x, int i) { return (x & ((1 << (2 * i)) - 1)) | ((x >> (2 * i + 2)) << (2 * i)); }
// An edit script of length <=3 on equal lengths is substitutions only,
// or one gap on each side plus at most one substitution.
bool ok(int x, int y) {
  if (ham(x, y) < 4)
    return false;
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++)
      if (ham(drop(x, i), drop(y, j)) < 2)
        return false;
  return true;
}
struct alignas(64) Set {
  U x[16];
  Set operator&(const Set &y) const {
    Set z;
    for (int i = 0; i < 16; i++)
      z.x[i] = x[i] & y.x[i];
    return z;
  }
  Set operator-(const Set &y) const {
    Set z;
    for (int i = 0; i < 16; i++)
      z.x[i] = x[i] & ~y.x[i];
    return z;
  }
  int count() const {
    int total = 0;
    for (U v : x)
      total += __builtin_popcountll(v);
    return total;
  }
  void add(int v) { x[v / 64] |= U(1) << (v % 64); }
  void del(int v) { x[v / 64] &= ~(U(1) << (v % 64)); }
  int next(int i = 0) const {
    for (; i < 16; i++)
      if (x[i])
        return 64 * i + __builtin_ctzll(x[i]);
    return -1;
  }
};
Set all, G[N], between[4][4][N];
int image[48][N], least[N], idx[N], word[N];
void prepare() {
  array<int, 4> p = {0, 1, 2, 3};
  int g = 0;
  do {
    for (int rev = 0; rev < 2; rev++, g++)
      for (int i = 0; i < N; i++) {
        int z = 0;
        for (int j = 0; j < 5; j++)
          z |= p[(i >> (2 * j)) & 3] << (2 * (rev ? 4 - j : j));
        image[g][i] = z;
      }
  } while (next_permutation(p.begin(), p.end()));
  vector<pair<int, int>> ds;
  for (int i = 0; i < N; i++) {
    all.add(i);
    least[i] = N;
    for (g = 0; g < 48; g++)
      least[i] = min(least[i], image[g][i]);
    int degree = 0;
    for (int j = 0; j < N; j++)
      degree += ok(4 * i, 4 * j);
    ds.emplace_back(-degree, i);
  }
  // The vertex order is used for greedy coloring only.
  sort(ds.begin(), ds.end());
  for (int i = 0; i < N; i++)
    word[i] = ds[i].second, idx[word[i]] = i;
  for (int a = 0; a < 4; a++)
    for (int b = 0; b < 4; b++)
      for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
          if (ok(a + 4 * word[i], b + 4 * word[j]))
            between[a][b][i].add(j);
  // A common first letter cancels, so within-block edges are independent of a.
  for (int i = 0; i < N; i++)
    G[i] = between[0][0][i];
  for (int a = 1; a < 4; a++)
    for (int i = 0; i < N; i++)
      for (int j = 0; j < 16; j++)
        if (G[i].x[j] != between[a][a][i].x[j])
          abort();
}

// Every 9-set is represented once by its least sorted image among
// the 48 suffix isometries. No symmetry is assumed of the solution.
using Root = array<int, 9>;
vector<Root> roots;
Root path;
void record() {
  Root a;
  for (int i = 0; i < 9; i++)
    a[i] = word[path[i]];
  sort(a.begin(), a.end());
  for (int g = 1; g < 48; g++) {
    Root b;
    for (int i = 0; i < 9; i++)
      b[i] = image[g][a[i]];
    sort(b.begin(), b.end());
    if (b < a)
      return;
  }
  roots.push_back(a);
}
// Remove k-1 independent color classes from p. Every k-clique in p
// uses a remaining vertex. In the caller, branch only on those remaining,
// but permit all neighbors in p that were not previously branched on.
inline Set branches(Set p, int k) {
  for (int l = 1; l < k; l++) {
    Set t = p;
    int v = t.next();
    if (v < 0)
      return p;
    do {
      t.del(v);
      p.del(v);
      t = t - G[v];
      v = t.next(v / 64);
    } while (v >= 0);
  }
  return p;
}
void firstblock(int d, Set p) {
  if (p.count() + d < 9)
    return;
  Set c = branches(p, 9 - d);
  for (int v = c.next(); v >= 0; v = c.next(v / 64)) {
    c.del(v);
    p.del(v);
    path[d] = v;
    if (d == 8)
      record();
    else
      firstblock(d + 1, p & G[v]);
  }
}
void getroots() {
  // Every lexicographically least representative has minimum i equal
  // to the minimum of its orbit, and all other orbit minima >= i.
  for (int i = 0; i < N; i++)
    if (least[i] == i) {
      Set c = {};
      for (int j = i + 1; j < N; j++)
        if (least[j] >= i)
          c.add(idx[j]);
      path[0] = idx[i];
      firstblock(1, c & G[idx[i]]);
    }
}
int x[32], pref[32];
uint64_t count98, count107, extcalls, extra10, extra11;
int maxrem = 0;
// Enumerate any completions of a fixed 17-clique, allowing every letter.
// For speed, color the remaining induced graph by independent sets.
void complete(int d, int *cand, int m) {
  extcalls++;
  if (d == T) {
    cout << "COUNTEREXAMPLE";
    for (int j = 0; j < T; j++) {
      int v = pref[j] + 4 * word[x[j]];
      cout << ' ';
      for (int i = 0; i < 6; i++) {
        cout << (v & 3);
        v >>= 2;
      }
    }
    cout << endl;
    exit(1);
  }
  if (m + d < T)
    return;
  int order[4096], bound[4096], newcand[4096], num = 0, col = 0;
  while (m > 0) {
    ++col;
    int q = num, s = 0;
    for (int i = 0; i < m; i++) {
      int v = cand[i];
      bool independent = true;
      for (int j = q; j < num; j++)
        if (ok(v, order[j])) {
          independent = false;
          break;
        }
      if (!independent)
        cand[s++] = v;
      else {
        order[num] = v;
        bound[num++] = col;
      }
    }
    m = s;
  }
  while (num-- > 0) {
    if (d + bound[num] < T)
      return;
    int v = order[num], s = 0;
    x[d] = idx[v / 4];
    pref[d] = v % 4;
    for (int j = 0; j < num; j++)
      if (ok(v, order[j]))
        newcand[s++] = order[j];
    complete(d + 1, newcand, s);
  }
}
// intersect all neighborhoods separately for each possible first symbol
void check17() {
  int cand[4096], m = 0;
  for (int b = 0; b < 4; b++) {
    Set p = all;
    for (int i = 0; i < 17; i++)
      p = p & between[pref[i]][b][x[i]];
    for (int v = p.next(); v >= 0; v = p.next(v / 64)) {
      p.del(v);
      cand[m++] = 4 * word[v] + b;
    }
  }
  maxrem = max(maxrem, m);
  complete(17, cand, m);
}
// first is the number of already selected words in the largest block.
// This recursion stops as soon as the first two blocks contain 17 words.
template <int first> void secondblock(int d, Set p) {
  if (p.count() + d < 17)
    return;
  Set c = branches(p, 17 - d);
  for (int v = c.next(); v >= 0; v = c.next(v / 64)) {
    c.del(v);
    p.del(v);
    x[d] = v;
    if (d == 16) {
      if (first == 9)
        count98++;
      else
        count107++;
      check17();
    } else
      secondblock<first>(d + 1, p & G[v]);
  }
}
void explore(const Root &r, int rev) {
  for (int t = 0; t < 9; t++)
    x[t] = idx[image[rev][r[t]]];
  Set extras = all;
  for (int i = 0; i < 9; i++)
    extras = extras & G[x[i]];
  // No first-letter block can have 12 words: explicitly reject a
  // triangle of 3 extra vertices in the common neighborhood of a 9-block.
  for (Set e = extras;;) {
    int u = e.next();
    if (u < 0)
      break;
    e.del(u);
    extra10++;
    for (Set f = e & G[u];;) {
      int v = f.next();
      if (v < 0)
        break;
      f.del(v);
      extra11++;
      if ((f & G[v]).next() >= 0) {
        cerr << "12-block found" << endl;
        exit(2);
      }
    }
  }
  // Given at least 31 words and maximum first-letter multiplicity M >= 9,
  // M = 9 requires a second block of at least 8 among the other 22 words.
  // M = 10 or 11 requires a second block of at least 7 among at least 20 others.
  // In either case 17 selected words leave an unrestricted extension.
  for (int a = 0; a < 4; a++)
    for (int b = 0; b < 4; b++)
      if (a != b) {
        for (int j = 0; j < 17; j++)
          pref[j] = (j < 9 ? a : b);
        Set p = all;
        for (int i = 0; i < 9; i++)
          p = p & between[a][b][x[i]];
        secondblock<9>(9, p);
        pref[9] = a;
        for (Set e = extras;;) {
          int u = e.next();
          if (u < 0)
            break;
          e.del(u);
          x[9] = u;
          secondblock<10>(10, p & between[a][b][u]);
        }
      }
}
#ifndef DISTANCE_AUDIT
int main() {
  prepare();
  getroots();
  cout << "9-block representatives " << roots.size() << endl;
  int r = 0;
  // Undo suffix reversal, and try every pair of distinct first letters.
  // Any simultaneous alphabet permutation of suffixes and prefixes
  // preserves edit distance, so no further relabelings are needed.
  for (const Root &root : roots) {
    explore(root, 0);
    explore(root, 1);
    if (++r % 5000 == 0)
      cerr << r << " roots, " << count98 << " (9,8), " << count107 << " (10,7), " << maxrem
           << " max residual, " << double(clock()) / CLOCKS_PER_SEC << " CPU s" << endl;
  }
  cout << "extra singles " << extra10 << ", extra pairs " << extra11 << ", extra triples 0\n"
       << "(9,8) " << count98 << ", (10,7) " << count107 << "\n"
       << "largest residual " << maxrem << ", completion calls " << extcalls << "\n"
       << "PASS: no 31-word code has nine words with the same first letter.\n";
  cerr << double(clock()) / CLOCKS_PER_SEC << " CPU s" << endl;
}
#endif
```

### File `balanced.cpp`

SHA-256 `f74f23be5a7d7aadd5e7dd610edc42811c4ee1ee60fe515c20813e9d848eb2ba`

```cpp
// Endpoint case: each of the 16 ordered endpoint pairs occurs at most twice.
// A 31-word code leaves a single deficient cell. Pick an alphabet letter
// whose row and column are both full, and rename it 0. A 32-word code
// with this cap would give the same structure after removing any word.
// g++ -std=c++17 -O3 -march=native balanced.cpp -o balanced
// ./balanced [first_seed [last_seed [target=31]]]   (inclusive, seeds 1..660)
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <vector>
using namespace std;
using U = uint64_t;

// Words have six two-bit digits, most significant first. A cell is 4*first+last.
int word(int cell, int mid) { return (cell / 4) * 1024 + 4 * mid + cell % 4; }
int cellof(int w) { return (w / 1024) * 4 + w % 4; }
int middle(int w) { return (w / 4) % 256; }

int ham(int x, int y) {
  unsigned z = x ^ y;
  return __builtin_popcount((z | (z >> 1)) & 0x555);
}
int drop(int x, int i) {
  int lo = (1 << (2 * i)) - 1;
  return (x & lo) | ((x >> 2) & ~lo);
}
bool compatible(int x, int y) {
  // Paths of cost <=3 use either just substitutions or a deletion,
  // an insertion and at most one substitution.
  if (ham(x, y) < 4)
    return false;
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++)
      if (ham(drop(x, i), drop(y, j)) < 2)
        return false;
  return true;
}

struct alignas(32) Mask {
  U a[4]{};
  void put(int i) { a[i / 64] |= U(1) << (i % 64); }
  bool has(int i) const { return (a[i / 64] >> (i % 64)) & 1; }
  int size() const {
    int n = 0;
    for (U v : a)
      n += __builtin_popcountll(v);
    return n;
  }
  Mask operator&(const Mask &b) const {
    Mask c;
    for (int i = 0; i < 4; i++)
      c.a[i] = a[i] & b.a[i];
    return c;
  }
};
Mask allowed[16][4096]; // masks of compatible middle strings, indexed by cell and word
// Enumerate all unordered compatible pairs in a mask of a cell.
template <class F> inline void pairs(int c, const Mask &p, F emit) {
  for (int i = 0; i < 4; i++)
    for (U b = p.a[i]; b; b &= b - 1) {
      int x = word(c, 64 * i + __builtin_ctzll(b));
      Mask q = p & allowed[c][x];
      q.a[i] &= b; // no smaller bit, and x itself is incompatible with x
      for (int j = i; j < 4; j++)
        for (U d = q.a[j]; d; d &= d - 1)
          emit(x, word(c, 64 * j + __builtin_ctzll(d)));
    }
}
using Pair = array<int, 2>;
using Wing = array<int, 6>;
vector<Wing> wings(int step, int x, int y) {
  // step=1 gives the remaining six words of row 0. step=4 gives column 0.
  int c = step, d = 2 * step, e = 3 * step;
  Mask p = allowed[c][x] & allowed[c][y], q = allowed[d][x] & allowed[d][y],
       r = allowed[e][x] & allowed[e][y];
  vector<Wing> v;
  pairs(c, p, [&](int a, int b) {
    pairs(d, q & allowed[d][a] & allowed[d][b], [&](int g, int h) {
      pairs(e, r & allowed[e][a] & allowed[e][b] & allowed[e][g] & allowed[e][h],
            [&](int u, int w) { v.push_back({a, b, g, h, u, w}); });
    });
  });
  return v;
}
bool canonical(int x, int y) {
  // Alphabet permutations fixing 0, optionally followed by reversal.
  Pair original = {x, y};
  array<int, 4> p = {0, 1, 2, 3};
  do {
    for (int rev = 0; rev < 2; rev++) {
      Pair mapped{};
      for (int k = 0; k < 2; k++)
        for (int i = 0; i < 6; i++) {
          int a = (original[k] >> (2 * i)) & 3;
          mapped[k] |= p[a] << (2 * (rev ? 5 - i : i));
        }
      if (mapped[0] > mapped[1])
        swap(mapped[0], mapped[1]);
      if (mapped < original)
        return false;
    }
  } while (next_permutation(p.begin() + 1, p.end()));
  return true;
}

U seeds = 0, rows = 0, cols = 0, crosses = 0, firstfull = 0, secondfull = 0, extensions = 0;
int code[32], target = 31;
Mask remaining(int c, int n) {
  Mask p = allowed[c][code[0]];
  for (int i = 1; i < n; i++)
    p = p & allowed[c][code[i]];
  return p;
}
void success() {
  cout << "Found a code of size " << target << " (base-4 words as integers):";
  for (int i = 0; i < target; i++)
    cout << " " << code[i];
  cout << endl;
  exit(2);
}
void last_row(int r) {
  // The final row must contain either (2,2,1) or (2,2,2) in its last cells.
  Mask m[3];
  for (int i = 0; i < 3; i++)
    m[i] = remaining(4 * r + i + 1, 26);
  for (int k = 0; k < (target == 31 ? 3 : 1); k++) {
    int i = (k + 1) % 3, j = (k + 2) % 3;
    int c = 4 * r + i + 1, d = 4 * r + j + 1, e = 4 * r + k + 1;
    pairs(c, m[i], [&](int a, int b) {
      pairs(d, m[j] & allowed[d][a] & allowed[d][b], [&](int g, int h) {
        extensions++;
        code[26] = a;
        code[27] = b;
        code[28] = g;
        code[29] = h;
        Mask z = m[k] & allowed[e][a] & allowed[e][b] & allowed[e][g] & allowed[e][h];
        if (target == 31) {
          for (int t = 0; t < 256; t++)
            if (z.has(t)) {
              code[30] = word(e, t);
              success();
            }
        } else
          pairs(e, z, [](int u, int v) {
            code[30] = u;
            code[31] = v;
            success();
          });
      });
    });
  }
}
template <class F> inline void full_row(int r, int n, Mask p, Mask q, Mask s, F emit) {
  int c = 4 * r + 1, d = c + 1, e = d + 1;
  int x = p.size(), y = q.size(), z = s.size();
  if (min({x, y, z}) < 2)
    return;
  if (y < x) {
    swap(x, y);
    swap(p, q);
    swap(c, d);
  }
  if (z < y) {
    swap(y, z);
    swap(q, s);
    swap(d, e);
  }
  if (y < x) {
    swap(x, y);
    swap(p, q);
    swap(c, d);
  }
  pairs(c, p, [&](int a, int b) {
    pairs(d, q & allowed[d][a] & allowed[d][b], [&](int g, int h) {
      pairs(e, s & allowed[e][a] & allowed[e][b] & allowed[e][g] & allowed[e][h],
            [&](int u, int v) {
              code[n] = a;
              code[n + 1] = b;
              code[n + 2] = g;
              code[n + 3] = h;
              code[n + 4] = u;
              code[n + 5] = v;
              emit();
            });
    });
  });
}
void complete(int r) {
  // r is the first of the two rows that are full (r=1 or 2).
  // If row 1 is the deficient row, r=2 and row 3 must be full.
  firstfull++;
  for (int j = r + 1; j <= 3; j++) {
    if (target == 32 && j == 3)
      break;
    full_row(j, 20, remaining(4 * j + 1, 20), remaining(4 * j + 2, 20), remaining(4 * j + 3, 20),
             [&]() {
               secondfull++;
               last_row(6 - r - j);
             });
  }
}
using Future = array<Mask, 6>;
Future future(const Wing &w, int x, int y) {
  Future f;
  for (int i = 0; i < 6; i++) {
    int c = 5 + i + i / 3;
    Mask p = allowed[c][x] & allowed[c][y];
    for (int z : w)
      p = p & allowed[c][z];
    f[i] = p;
  }
  return f;
}
void check(int x, int y) {
  code[0] = x;
  code[1] = y;
  vector<Wing> a = wings(1, x, y), b = wings(4, x, y);
  rows += a.size();
  cols += b.size();
  if (a.empty() || b.empty())
    return;
  // A bitset for each possible row word records the column wings it allows.
  // Construct from posting lists for individual column words.
  size_t len = (b.size() + 63) / 64;
  vector<vector<U>> contains(4096), permitted(1024);
  vector<int> active;
  vector<Future> next(b.size());
  for (size_t i = 0; i < b.size(); i++) {
    next[i] = future(b[i], x, y);
    for (int z : b[i]) {
      if (contains[z].empty()) {
        contains[z].resize(len);
        active.push_back(z);
      }
      contains[z][i / 64] |= U(1) << (i % 64);
    }
  }
  for (const Wing &v : a)
    for (int z : v)
      if (permitted[z].empty()) {
        auto &p = permitted[z];
        p.resize(len, ~U(0));
        if (b.size() % 64)
          p.back() = (U(1) << (b.size() % 64)) - 1;
        for (int w : active)
          if (!allowed[cellof(w)][z].has(middle(w))) {
            const U *q = contains[w].data();
            for (size_t i = 0; i < len; i++)
              p[i] &= ~q[i];
          }
      }
  vector<U> hit(len);
  for (const Wing &v : a) {
    const U *p[6];
    for (int k = 0; k < 6; k++)
      p[k] = permitted[v[k]].data();
    for (size_t i = 0; i < len; i++)
      hit[i] = p[0][i] & p[1][i] & p[2][i] & p[3][i] & p[4][i] & p[5][i];
    copy(v.begin(), v.end(), code + 2);
    Future f = future(v, x, y);
    for (size_t i = 0; i < len; i++)
      for (U h = hit[i]; h; h &= h - 1) {
        size_t j = 64 * i + __builtin_ctzll(h);
        crosses++;
        const Future &g = next[j];
        for (int r = 1; r <= (target == 31 ? 2 : 1); r++) {
          int k = 3 * (r - 1);
          full_row(r, 14, f[k] & g[k], f[k + 1] & g[k + 1], f[k + 2] & g[k + 2], [&]() {
            copy(b[j].begin(), b[j].end(), code + 8);
            complete(r);
          });
        }
      }
  }
}
#ifndef EXCEPTIONAL_CASE
int main(int argc, char **argv) {
  int lo = argc > 1 ? atoi(argv[1]) : 1, hi = argc > 2 ? atoi(argv[2]) : 660;
  if (argc > 3)
    target = atoi(argv[3]);
  if (lo < 1 || hi > 660 || lo > hi || (target != 31 && target != 32))
    return 3;
  for (int x = 0; x < 4096; x++)
    for (int y = 0; y < 4096; y++)
      if (compatible(x, y))
        allowed[cellof(y)][x].put(middle(y));
  Mask all;
  for (int i = 0; i < 256; i++)
    all.put(i);
  int id = 0;
  pairs(0, all, [&](int x, int y) {
    if (!canonical(x, y))
      return;
    id++;
    if (id < lo || id > hi)
      return;
    seeds++;
    check(x, y);
    if (seeds % 20 == 0 || id == hi)
      cout << "seed " << id << " count " << seeds << " rows " << rows << " cols " << cols
           << " crosses " << crosses << " next_full " << firstfull << " two_full " << secondfull
           << " final_pairs " << extensions << " seconds " << double(clock()) / CLOCKS_PER_SEC
           << endl;
  });
  if (id != 660 || seeds != U(hi - lo + 1))
    return 4;
  cout << "No solution of size " << target << " in endpoint cap-two case, seeds " << lo << ".."
       << hi << endl;
}

#endif
```

### File `exceptional.cpp`

SHA-256 `da36bd33916f6b2e542f4252fd0a827daaa5d1cfe7fbdc0e7eabce1c7804d606`

```cpp
// The endpoint matrix, up to row and column order, is
//     3 2 2 1
//     2 2 2 2
//     2 2 2 2
//     0 2 2 3
// Only simultaneous alphabet permutations are used in symmetry reduction.
// Give the first row label 0. Its tripled column is b=0 or b=1.
// Explore all other labels for the singleton column and the short row.
// Run both b values unless a smaller interval is being checked.
// g++ -O3 -march=native -std=c++17 exceptional.cpp -o exceptional
// ./exceptional b [first [last]]   b=0 or 1, inclusive range
#define EXCEPTIONAL_CASE
#include "balanced.cpp"

int pivot_col;
array<int, 3> rest;
using Triple = array<int, 3>;
using Left = array<int, 5>;
using Right = array<int, 4>;
bool canonical3(Triple orig) {
  array<int, 4> p = {0, 1, 2, 3};
  do {
    if (p[pivot_col] != pivot_col)
      continue;
    Triple w{};
    for (int j = 0; j < 3; j++)
      for (int i = 0; i < 6; i++)
        w[j] |= p[(orig[j] >> (2 * i)) & 3] << (2 * i);
    sort(w.begin(), w.end());
    if (w < orig)
      return false;
  } while (next_permutation(p.begin() + 1, p.end()));
  return true;
}
template <class F> inline void triples(int c, Mask p, F emit) {
  pairs(c, p, [&](int a, int b) {
    Mask v = p & allowed[c][a] & allowed[c][b];
    int j = middle(b) / 64;
    v.a[j] &= ~U(0) << (middle(b) % 64);
    for (; j < 4; j++)
      for (U t = v.a[j]; t; t &= t - 1)
        emit(a, b, word(c, 64 * j + __builtin_ctzll(t)));
  });
}

template <class F> inline void extend(int row, int n, Mask p, Mask q, Mask s, F emit) {
  int c = 4 * row + rest[0], d = 4 * row + rest[1], e = 4 * row + rest[2];
  int x = p.size(), y = q.size(), z = s.size();
  if (min({x, y, z}) < 2)
    return;
  if (y < x) {
    swap(x, y);
    swap(p, q);
    swap(c, d);
  }
  if (z < y) {
    swap(y, z);
    swap(q, s);
    swap(d, e);
  }
  if (y < x) {
    swap(x, y);
    swap(p, q);
    swap(c, d);
  }
  pairs(c, p, [&](int a, int b) {
    pairs(d, q & allowed[d][a] & allowed[d][b], [&](int g, int h) {
      pairs(e, s & allowed[e][a] & allowed[e][b] & allowed[e][g] & allowed[e][h],
            [&](int u, int v) {
              code[n] = a;
              code[n + 1] = b;
              code[n + 2] = g;
              code[n + 3] = h;
              code[n + 4] = u;
              code[n + 5] = v;
              emit();
            });
    });
  });
}

void close_exception(int shortrow, int lonecol) {
  // short row has pattern (3,2,2,0), triple in the column of row 0's singleton.
  int c = 4 * shortrow + lonecol, d = -1, e = -1;
  for (int j : rest)
    if (j != lonecol) {
      if (d == -1)
        d = 4 * shortrow + j;
      else
        e = 4 * shortrow + j;
    }
  Mask p = remaining(c, 24), q = remaining(d, 24), s = remaining(e, 24);
  triples(c, p, [&](int a, int b, int t) {
    pairs(d, q & allowed[d][a] & allowed[d][b] & allowed[d][t], [&](int g, int h) {
      extensions++;
      pairs(e, s & allowed[e][a] & allowed[e][b] & allowed[e][t] & allowed[e][g] & allowed[e][h],
            [&](int u, int v) {
              code[24] = a;
              code[25] = b;
              code[26] = t;
              code[27] = g;
              code[28] = h;
              code[29] = u;
              code[30] = v;
              success();
            });
    });
  });
}
using Nine = array<Mask, 9>;
template <size_t K> Nine ahead(const array<int, K> &w) {
  Nine a;
  for (int r = 1; r <= 3; r++)
    for (int j = 0; j < 3; j++) {
      int c = 4 * r + rest[j];
      Mask p = allowed[c][code[0]] & allowed[c][code[1]] & allowed[c][code[2]];
      for (int t : w)
        p = p & allowed[c][t];
      a[3 * (r - 1) + j] = p;
    }
  return a;
}
void check3(int x, int y, int z) {
  code[0] = x;
  code[1] = y;
  code[2] = z;
  vector<Left> a;
  vector<Right> b;
  for (int j = 0; j < 3; j++) {
    int c = rest[(j + 1) % 3], d = rest[(j + 2) % 3], e = rest[j];
    Mask p = remaining(c, 3), q = remaining(d, 3), s = remaining(e, 3);
    pairs(c, p, [&](int u, int v) {
      pairs(d, q & allowed[d][u] & allowed[d][v], [&](int g, int h) {
        Mask f = s & allowed[e][u] & allowed[e][v] & allowed[e][g] & allowed[e][h];
        for (int i = 0; i < 4; i++)
          for (U m = f.a[i]; m; m &= m - 1)
            a.push_back({u, v, g, h, word(e, 64 * i + __builtin_ctzll(m))});
      });
    });
    c = 4 * ((j + 1) % 3 + 1) + pivot_col;
    d = 4 * ((j + 2) % 3 + 1) + pivot_col;
    p = remaining(c, 3);
    q = remaining(d, 3);
    pairs(c, p, [&](int u, int v) {
      pairs(d, q & allowed[d][u] & allowed[d][v], [&](int g, int h) { b.push_back({u, v, g, h}); });
    });
  }
  rows += a.size();
  cols += b.size();
  if (a.empty() || b.empty())
    return;
  size_t len = (b.size() + 63) / 64;
  vector<vector<U>> contains(4096), permitted(1024);
  vector<int> active;
  vector<Nine> next(b.size());
  for (size_t i = 0; i < b.size(); i++) {
    next[i] = ahead(b[i]);
    for (int w : b[i]) {
      if (contains[w].empty()) {
        contains[w].resize(len);
        active.push_back(w);
      }
      contains[w][i / 64] |= U(1) << (i % 64);
    }
  }
  for (const Left &v : a)
    for (int w : v)
      if (permitted[w].empty()) {
        auto &p = permitted[w];
        p.resize(len, ~U(0));
        if (b.size() % 64)
          p.back() = (U(1) << (b.size() % 64)) - 1;
        for (int t : active)
          if (!allowed[cellof(t)][w].has(middle(t))) {
            const U *q = contains[t].data();
            for (size_t i = 0; i < len; i++)
              p[i] &= ~q[i];
          }
      }
  vector<U> hit(len);
  for (const Left &v : a) {
    const U *p[5];
    for (int k = 0; k < 5; k++)
      p[k] = permitted[v[k]].data();
    for (size_t i = 0; i < len; i++)
      hit[i] = p[0][i] & p[1][i] & p[2][i] & p[3][i] & p[4][i];
    copy(v.begin(), v.end(), code + 3);
    Nine f = ahead(v);
    for (size_t i = 0; i < len; i++)
      for (U h = hit[i]; h; h &= h - 1) {
        size_t j = i * 64 + __builtin_ctzll(h);
        crosses++;
        int r = b[j][0] / 1024, s = b[j][2] / 1024;
        int k = 3 * (r - 1), l = 3 * (s - 1);
        const Nine &g = next[j];
        Mask u = f[k] & g[k], w = f[k + 1] & g[k + 1], t = f[k + 2] & g[k + 2];
        Mask m = f[l] & g[l], n = f[l + 1] & g[l + 1], o = f[l + 2] & g[l + 2];
        if (min({u.size(), w.size(), t.size(), m.size(), n.size(), o.size()}) < 2)
          continue;
        if (u.size() * w.size() * t.size() > m.size() * n.size() * o.size()) {
          swap(r, s);
          swap(u, m);
          swap(w, n);
          swap(t, o);
        }
        extend(r, 12, u, w, t, [&]() {
          firstfull++;
          copy(b[j].begin(), b[j].end(), code + 8);
          extend(s, 18, remaining(4 * s + rest[0], 18), remaining(4 * s + rest[1], 18),
                 remaining(4 * s + rest[2], 18), [&]() {
                   secondfull++;
                   close_exception(6 - r - s, v[4] % 4);
                 });
        });
      }
  }
}
int main(int argc, char **argv) {
  if (argc < 2)
    return 3;
  pivot_col = atoi(argv[1]);
  if (pivot_col < 0 || pivot_col > 1)
    return 3;
  for (int i = 0, j = 0; i < 4; i++)
    if (i != pivot_col)
      rest[j++] = i;
  int count = pivot_col == 0 ? 3199 : 9520;
  int lo = argc > 2 ? atoi(argv[2]) : 1, hi = argc > 3 ? atoi(argv[3]) : count;
  if (lo < 1 || hi > count || lo > hi)
    return 3;
  for (int x = 0; x < 4096; x++)
    for (int y = 0; y < 4096; y++)
      if (compatible(x, y))
        allowed[cellof(y)][x].put(middle(y));
  Mask all;
  for (int i = 0; i < 256; i++)
    all.put(i);
  int id = 0;
  triples(pivot_col, all, [&](int x, int y, int z) {
    if (!canonical3({x, y, z}))
      return;
    id++;
    if (id < lo || id > hi)
      return;
    seeds++;
    check3(x, y, z);
    if (seeds % 100 == 0 || id == hi)
      cout << "seed " << id << " count " << seeds << " rows " << rows << " cols " << cols
           << " crosses " << crosses << " next_full " << firstfull << " two_full " << secondfull
           << " final_pairs " << extensions << " seconds " << double(clock()) / CLOCKS_PER_SEC
           << endl;
  });
  if (id != count || seeds != U(hi - lo + 1))
    return 4;
  cout << "Total seeds " << id << " checked " << seeds << " rows " << rows << " cols " << cols
       << " crosses " << crosses << " next_full " << firstfull << " two_full " << secondfull
       << " final_pairs " << extensions << " seconds " << double(clock()) / CLOCKS_PER_SEC << endl;
  cout << "No size 31 exceptional solution for b=" << pivot_col << " in seeds " << lo << ".."
       << min(hi, id) << endl;
}
```

### File `heavy.cpp`

SHA-256 `586c233d89de08b075748363575b06437cb5b23f6eb8742ec915125fe64d438a`

```cpp
// Heavy intersection of a full first-letter row and a full last-letter column.
// GNU C++17 with 64-bit libstdc++. Arguments: k b [first_seed last_seed].
// k is the intersection size (3 or 4). Its endpoints are 0 and b (0 or 1).
// Bits are zero-based. A cell contains all 256 choices for the four interior
// digits.
#include <bits/stdc++.h>
using namespace std;
constexpr int N = 4096;
bitset<N> A[N]; // A[i][j] means conflict, including equality.
string strw(int x) {
  string s;
  for (int k = 0; k < 6; k++)
    s = "ACGT"[x & 3] + s, x >>= 2;
  return s;
}
int edit(int x, int y) {
  int a[6], b[6], v[7][7];
  for (int i = 5; i >= 0; i--) {
    a[i] = x % 4;
    x /= 4;
    b[i] = y % 4;
    y /= 4;
  }
  for (int i = 0; i <= 6; i++)
    v[i][0] = v[0][i] = i;
  for (int i = 1; i <= 6; i++)
    for (int j = 1; j <= 6; j++)
      v[i][j] = min({1 + v[i - 1][j], 1 + v[i][j - 1],
                     v[i - 1][j - 1] + (a[i - 1] != b[j - 1])});
  return v[6][6];
}
using u = uint64_t;
struct alignas(32) B {
  u w[4]{};
  void add(int i) { w[i / 64] |= 1ull << (i % 64); }
  void del(int i) { w[i / 64] ^= 1ull << (i % 64); }
  B operator&(const B &x) const {
    B b;
    for (int i = 0; i < 4; i++)
      b.w[i] = w[i] & x.w[i];
    return b;
  }
  int cnt() const {
    int c = 0;
    for (int i = 0; i < 4; i++)
      c += __builtin_popcountll(w[i]);
    return c;
  }
  int first() const {
    for (int i = 0; i < 4; i++)
      if (w[i])
        return i * 64 + __builtin_ctzll(w[i]);
    return 256;
  }
};
B G[4096][16];
int wordof(int b, int m) { return (b >> 2) * 1024 + 4 * m + b % 4; }
int mid(int w) { return w / 4 % 256; }
int loc(int w) { return w / 1024 * 4 + w % 4; }
int k, b;
int x[40];
long long c = 0;
vector<vector<int>> autoG;

void gen() {
  for (int i = 0; i < N; ++i)
    for (int j = 0; j <= i; ++j)
      A[i][j] = A[j][i] = (edit(i, j) < 4);
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      if (!A[i][j])
        G[i][loc(j)].add(mid(j));
  array<int, 4> p = {0, 1, 2, 3};
  do {
    if (p[0] == 0 && p[b] == b) {
      vector<int> v;
      for (int i = 0; i < 256; i++) {
        int y = 0;
        for (int j = 3; j >= 0; j--)
          y = 4 * y + p[(i >> (2 * j)) & 3];
        v.push_back(y);
      }
      autoG.push_back(v);
    }
  } while (next_permutation(p.begin(), p.end()));
}
vector<array<int, 4>> core;
// Enumerate each clique of size k inside cell (0,b). At a leaf, retain
// the lexicographically first representative under permitted relabelings,
// and reversal combined with transposing the two endpoint labels.
void generate(int d, B p) {
  if (d < 0 || d > 4)
    abort();
  if (d == k) {
    c++;
    array<int, 4> orig{};
    for (int i = 0; i < d; i++)
      orig[i] = mid(x[i]);
    for (auto &v : autoG) {
      array<int, 4> y{};
      for (int i = 0; i < d; i++)
        y[i] = v[orig[i]];
      for (int i = 1; i < d; i++)
        for (int j = i; j > 0 && y[j] < y[j - 1]; j--)
          swap(y[j], y[j - 1]);
      if (y < orig)
        return;
    }
    for (auto &v : autoG) {
      array<int, 4> y{};
      for (int i = 0; i < d; i++) {
        int a = v[orig[i]], r = 0;
        for (int j = 0; j < 4; j++) {
          int z = a & 3;
          if (z == b)
            z = 0;
          else if (z == 0)
            z = b;
          r = r * 4 + z;
          a >>= 2;
        }
        y[i] = r;
      }
      for (int i = 1; i < d; i++)
        for (int j = i; j > 0 && y[j] < y[j - 1]; j--)
          swap(y[j], y[j - 1]);
      if (y < orig)
        return;
    }
    core.push_back(orig);
    return;
  }
  for (int i = p.first(); i < 256; i = p.first()) {
    p.del(i);
    x[d] = wordof(b, i);
    generate(d + 1, p & G[x[d]][b]);
  }
}
using V = bitset<256>;
V adj[4096], avC;
B av[16];
long long numR, numCol, numC, endCt[40];
int ids[1024], ix[1024];

void save(int d) {
  cout << "solution " << d << " ";
  for (int i = 0; i < d; i++)
    cout << strw(x[i]) << " ";
  cout << endl;
  exit(1);
}
void stage(int d, int mask, bool isrow, int full);

using U = bitset<1024>;
U nbm[2][1024]; // compatibility within a row (0) or column (1)
int cvt[2][4][1024];
U combine(const B *q) {
  U u;
  static_assert(sizeof(U) == sizeof(B) * 4 && is_trivially_copyable<U>::value &&
                is_trivially_copyable<B>::value);
  memcpy((void *)&u, q, sizeof(u));
  return u;
}
// Remove at most m-1 independent sets in the compatibility graph.
// An m-clique uses a leftover vertex. Enumerate its first such vertex.
// The recursion retains earlier color classes as possible neighbors.
void color(U p, int m, int d, int mask, int full, bool row, int l) {

  U left = p;
  for (int colors = 1; colors < m; colors++) {
    U v = left;
    for (int i = v._Find_first(); i < 1024; i = v._Find_next(i)) {
      left.reset(i);
      v &= ~nbm[!row][i];
    }
    if (left.none())
      return;
  }
  for (int i = left._Find_first(); i < 1024; i = left._Find_next(i)) {
    x[d] = cvt[row][l][i];
    if (m == 1)
      stage(d + 1, mask, row, full);
    else
      color(p & nbm[!row][i], m - 1, d + 1, mask, full, row, l);
    p.reset(i);
  }
}
// Use one graph for all four choices of a shared endpoint. Check that
// this shortcut and the block-to-bitset conversion agree on every index.
void initcm() {
  for (int i = 0; i < 1024; i++) {
    B test[4];
    test[i / 256].add(i % 256);
    U v = combine(test);
    if (v.count() != 1 || !v.test(i))
      abort();
  }
  for (int r = 0; r < 4; r++)
    for (int j = 0; j < 4; j++)
      for (int i = 0; i < 256; i++) {
        int w = wordof(4 * r + j, i);
        cvt[1][r][256 * j + i] = w;
        cvt[0][j][256 * r + i] = w;
      }
  for (int i = 0; i < 1024; i++)
    for (int j = 0; j < 1024; j++)
      if (!A[cvt[1][0][i]][cvt[1][0][j]])
        nbm[0][i].set(j);
  for (int j = 0; j < 1024; j++) {
    U t;
    for (int i = 0; i < 1024; i++)
      if (!A[cvt[0][0][i]][cvt[0][0][j]])
        t.set(i);
    nbm[1][j] = t;
  }
  for (int r = 0; r < 2; r++)
    for (int q = 0; q < 4; q++)
      for (int i = 0; i < 1024; i++)
        for (int j = 0; j < 1024; j++) {
          if (nbm[!r][i][j] == A[cvt[r][q][i]][cvt[r][q][j]])
            abort();
        }
}
struct Wing {
  array<int, 5> ww{};
  int counts[4]{};
  B avail[16];
};
vector<Wing> first, second;
Wing *F, *S;
// At the initial cross choose a direction, then keep that direction.
// Of the remaining three parallel lines, two are full. Try both of the
// two least expensive lines as the next full line. After one success,
// try either of the two remaining lines as full, then the last as short.
// The scores affect ordering only. No score is used to exclude a clique.
template <bool root> void st(int d, int mask, bool isrow, int full) {
  endCt[d]++;
  if (d >= 31)
    save(d);
  int row[4] = {}, col[4] = {}, srow[4] = {}, scol[4] = {};
  if constexpr (root) {
    for (int i = 0; i < 4; i++)
      row[i] = S->counts[i], col[i] = F->counts[i];
  } else
    for (int i = 0; i < d; i++)
      row[x[i] / 1024]++, col[x[i] & 3]++;
  B p[16];
  for (int r = 1; r <= 3; r++)
    for (int j = 0; j < 4; j++)
      if (j != b) {
        int a = 4 * r + j;
        B t = F->avail[a] & S->avail[a];
        if constexpr (!root)
          for (int i = 16 - k; i < d; i++)
            t = t & G[x[i]][a];
        p[a] = t;
        int count = t.cnt();
        srow[r] += count;
        scol[j] += count;
      }
  int rc[4], cc[4];
  for (int i = 0; i < 4; i++) {
    rc[i] = srow[i] * (3 + row[i]);
    cc[i] = scol[i] * (3 + col[i]);
  }
  rc[0] = cc[b] = 99999999;
  int r1 = 0, r2 = 0, c1 = b, c2 = b;
  for (int r = 0; r < 4; r++)
    if (root || ((mask >> r) & 1)) {
      if (rc[r] < rc[r1])
        r2 = r1, r1 = r;
      else if (rc[r] < rc[r2])
        r2 = r;
      if (cc[r] < cc[c1])
        c2 = c1, c1 = r;
      else if (cc[r] < cc[c2])
        c2 = r;
    }
  bool twice = (full < __builtin_popcount(mask) && full > 0);
  if constexpr (root) {
    twice = true;
    isrow = (twice ? rc[r1] + rc[r2] : rc[r1]) <=
            (twice ? cc[c1] + cc[c2] : cc[c1]);
    mask = isrow ? 14 : 15 ^ (1 << b);
  }
  for (int turn = 0; turn < 1 + twice; turn++) {
    int u = isrow ? (turn ? r2 : r1) : (turn ? c2 : c1);
    int need = (full ? 8 : 7) - (isrow ? row[u] : col[u]);
    int z[3], l = 0;
    for (int j = 0; j < 4; j++)
      if (isrow ? j != b : j > 0)
        z[l++] = isrow ? 4 * u + j : 4 * j + u;
    if (need <= 0)
      abort();
    int n = isrow ? srow[u] : scol[u];
    if (n < need)
      continue;

    B q[4];
    for (int j = 0; j < 3; j++)
      q[isrow ? z[j] % 4 : z[j] / 4] = p[z[j]];
    color(combine(q), need, d, mask ^ (1 << u), max(0, full - 1), isrow, u);
  }
}
void stage(int d, int mask, bool isrow, int full) {
  {
    for (int i = 0; i < 8 - k; i++)
      x[k + i] = F->ww[i], x[8 + i] = S->ww[i];
  }
  st<false>(d, mask, isrow, full);
}

// All extensions by m=8-k vertices inside one line, excluding the
// anchor cell. adj[w] contains only later compatible local indices.
template <int m, bool row> void wings(V pool) {
  int d = 8 - m;

  auto &out = row ? first : second;
  for (int i = pool._Find_first(); i < 256; i = pool._Find_next(i)) {
    x[d] = row ? ix[i] : ids[i];
    if constexpr (m == 1) {
      Wing &v = out.emplace_back();
      for (int j = k; j < 8; j++) {
        int a = x[j];
        v.ww[j - k] = a;
        v.counts[row ? a % 4 : a / 1024]++;
      }
      for (int r = 1; r < 4; r++)
        for (int j = 0; j < 4; j++)
          if (j != b) {
            int z = r * 4 + j;
            B p = av[z];
            for (int i = k; i < 8; i++)
              p = p & G[x[i]][z];
            v.avail[z] = p;
          }
    } else {
      V t = pool & adj[x[d]];
      if (t.count() >= m - 1)
        wings<m - 1, row>(t);
    }
  }
}
// For each row word remove all column extensions containing a conflict.
// Intersect the resulting sets over every word of a row extension.
void cross(int rc, int cc) {
  numCol += second.size();
  numR += first.size();
  if (first.empty() || second.empty())
    return;
  size_t n = (second.size() + 63) / 64;
  vector<u> revs(n * cc, 0), can(n * rc, ~0ull);
  int inv[4096];
  for (int j = 0; j < cc; j++)
    inv[ids[j]] = j;
  for (int j = 0; j < rc; j++)
    inv[ix[j]] = j;
  for (size_t j = 0; j < second.size(); j++)
    for (int i = 0; i < 8 - k; i++)
      revs[n * inv[second[j].ww[i]] + j / 64] |= 1ull << (j % 64);
  for (int i = 0; i < rc; i++) {
    u *p = &can[n * i];
    if (second.size() % 64)
      p[n - 1] = (1ull << (second.size() % 64)) - 1;
    for (int j = 0; j < cc; j++)
      if (A[ix[i]][ids[j]]) {
        u *v = &revs[n * j];
        for (size_t l = 0; l < n; l++)
          p[l] &= ~v[l];
      }
  }
  for (auto &f : first) {
    F = &f;
    const u *a[5];
    for (int i = 0; i < 8 - k; i++)
      a[i] = &can[n * inv[f.ww[i]]];
    if (k == 4)
      a[4] = a[3];
    for (size_t l = 0; l < n; l++) {
      u t = a[0][l] & a[1][l] & a[2][l] & a[3][l] & a[4][l];
      for (; t; t &= t - 1) {
        numC++;
        S = &second[l * 64 + __builtin_ctzll(t)];
        st<true>(16 - k, 14, true, 2);
      }
    }
  }
}
#ifndef DISTANCE_AUDIT
int main(int argc, char **argv) {
  if (argc != 3 && argc != 5)
    return 2;
  k = atoi(argv[1]);
  b = atoi(argv[2]);
  if ((k != 3 && k != 4) || (b != 0 && b != 1))
    return 2;
  gen();
  initcm();
  B full;
  for (u &w : full.w)
    w = ~0ull;
  generate(0, full);
  const int lo = argc == 5 ? atoi(argv[3]) : 1,
            hi = argc == 5 ? atoi(argv[4]) : (int)core.size();
  if (lo < 1 || hi < lo || hi > (int)core.size())
    return 2;
  cout << "k " << k << " b " << b << " cores " << c << " canonical "
       << core.size() << " range " << lo << " " << hi << endl;
  int processed = 0;
  int ii = 0;
  for (auto &co : core) {
    ii++;
    if (ii < lo)
      continue;
    if (ii > hi)
      break;
    processed++;
    for (int z = 0; z < 16; z++)
      av[z] = full;
    for (int i = 0; i < k; i++) {
      x[i] = wordof(b, co[i]);
      for (int z = 0; z < 16; z++)
        av[z] = av[z] & G[x[i]][z];
    }
    int rc = 0, cc = 0;
    for (int i = 0; i < 4; i++) {
      if (i != b) {
        B p = av[i];
        for (int j = p.first(); j < 256; j = p.first())
          ix[rc++] = wordof(i, j), p.del(j);
      }
      if (i) {
        B p = av[i * 4 + b];
        for (int j = p.first(); j < 256; j = p.first())
          ids[cc++] = wordof(i * 4 + b, j), p.del(j);
      }
    }
    if (rc > 256 || cc > 256) {
      cout << "large " << rc << " " << cc << endl;
      abort();
    }
    V row;
    avC.reset();
    for (int i = 0; i < cc; i++) {
      avC.set(i);
      V a;
      for (int j = i + 1; j < cc; j++)
        if (!A[ids[i]][ids[j]])
          a.set(j);
      adj[ids[i]] = a;
    }
    for (int i = 0; i < rc; i++) {
      row.set(i);
      V a;
      for (int j = i + 1; j < rc; j++)
        if (!A[ix[i]][ix[j]])
          a.set(j);

      adj[ix[i]] = a;
    }
    first.clear();
    second.clear();
    if (k == 3) {
      wings<5, true>(row);
      wings<5, false>(avC);
    } else {
      wings<4, true>(row);
      wings<4, false>(avC);
    }
    cross(rc, cc);
    if (ii % 100 == 0)
      cerr << ii << " " << numC << " " << double(clock()) / CLOCKS_PER_SEC
           << endl;
  }
  if (processed != hi - lo + 1 || endCt[16 - k] != numC)
    abort();
  cout << "checked " << processed << " rows " << numR << " columns " << numCol
       << " crosses " << numC << endl;
  cout << "depths";
  for (int i = 0; i <= 31; i++)
    if (endCt[i])
      cout << " " << i << "=" << endCt[i];
  cout << endl;
  cout << "PASS no extension to 31" << endl;
  cerr << double(clock()) / CLOCKS_PER_SEC << " CPU seconds" << endl;
}
#endif
```
