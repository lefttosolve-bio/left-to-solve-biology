# 30,780 reverse-complement constant-GC DNA words at (18, 8, 9)

$$
30{,}780 \le A_4^{\mathrm{GC,RC}}(18, 8, 9) \le 347{,}378
$$

Every word in the constructed code $C$ has length $n = 18$ over $\{A, C, G, T\}$ and exactly $w = 9$ letters in $\{C, G\}$. The doubled set $C \cup \mathrm{rc}(C)$ consists of $61{,}560$ distinct words with pairwise Hamming distance at least $d = 8$, where $\mathrm{rc}$ denotes Watson-Crick reverse complement ($A \leftrightarrow T$, $C \leftrightarrow G$, reversed). Combining this lower bound with the already-merged LP dual upper bound $223{,}419$ from `evidence/dna-codes-constant-gc-content/mrcoven94-8/` ([#598](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598)) narrows the known interval for $A_4^{\mathrm{GC,RC}}(18, 8, 9)$ from $[25{,}740,\; 223{,}419]$ to $[30{,}780,\; 223{,}419]$. The exact maximum remains open.

| Comparison for reverse-complement cell $(18, 8, 9)$ | Previous lower bound | Extra words | Gain |
| --- | ---: | ---: | ---: |
| [Gaborit-King (June 23, 2010)](https://rambutan.umassmed.edu/king/dnacodes.html), second table | 10,496 | +20,284 | +193.3% |
| [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021), Table 8 | 10,908 | +19,872 | +182.2% |
| Merged `mrcoven94-8` ([#598](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598)) | 25,740 | +5,040 | +19.6% |

Percentages are rounded to one decimal place. There are zero competing open pull requests on `lefttosolve-bio/left-to-solve-biology` for `GCRC(18, 8, 9)`, and [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) covers only lengths $n \le 16$.

## Reproduction and decoding

Run `python3 -I run.py > result.txt` with Python 3.12 (standard library only; no files read, no floating-point arithmetic, and optimized mode `-O` / `-OO` is rejected with exit code 1). Line 1 is a JSON certificate containing the parameters, layer counts, self-mate distance histogram, SHA-256 hash of the sorted representatives, and all $30{,}780$ representatives encoded losslessly as 18 `base64(zlib(ASCII column))` streams. Line 2 matches `claim.json`:

```json
{"interval": ["30780", "347378"]}
```

To recover all $30{,}780$ representatives in sorted order:

```python
import base64, hashlib, json, zlib

with open("result.txt", encoding="utf-8") as f:
    rec, claim = map(json.loads, f)
cols = [zlib.decompress(base64.b64decode(c, validate=True)) for c in rec["words"]]
words = [bytes(row).decode("ascii") for row in zip(*cols, strict=True)]
assert len(words) == 30780
assert hashlib.sha256("\n".join(words).encode("ascii")).hexdigest() == rec["words_sha256"]
```

Measured single-process execution (`python3 -I run.py`): **2.10 s** wall time, **41,184 KiB** peak RSS, **106,094 bytes** stdout (well below the 600 s, 2 GiB, and 1,000,000-byte sandbox limits). Both `python3 -O run.py` and `python3 -OO run.py` exit with status 1 and empty stdout. The SHA-256 of the newline-joined sorted representatives is `b1f4513e3ca0d95fa341fadd0e7569cc5a4b23bdf26db3c303c29abfe9e8cc5d`.

## Construction: ten-key nonlinear two-symbol center substitution on $S_{18}$

Start from Grassl's extremal Hermitian self-dual $[18, 9, 8]_4$ linear code $S_{18}$ ([codetables.de](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9)), identifying $\mathbb{F}_4 = \{0, 1, u, u+1\}$ ($u^2 = u+1$, XOR addition) with $0, 1, 2, 3 = A, T, C, G$. The verifier enumerates all $4^9 = 262{,}144$ codewords and checks directly that $S_{18}$ has minimum weight $8$, even total GC weight on every codeword, contains the constant vector $2^{18}$, and is preserved by the outer-16 coordinate reversal `flip18` fixing middle indices $(8, 9)$.

Define the fixed-point-free involution $T(x) = \mathrm{flip}_{18}(x) \oplus 2^{18}$ on $S_{18}$ (which toggles both middle digits by XOR 2). Before mapping digits to letters, XOR the first 8 outer digits (indices $0 \dots 7$) by $3$ while leaving indices $10 \dots 17$ unchanged. Because $3 \oplus 2 = 1$ (exact Watson-Crick complement $A \leftrightarrow T$, $C \leftrightarrow G$), $T$ now acts as exact Watson-Crick reverse complement on the 16 outer letters and preserves the transformed outer-16 GC count $g_{\mathrm{out}}$.

Replacing the middle digits $(a, b) = (x_8, x_9)$ by a 2-letter center block across three outer layers $g_{\mathrm{out}} \in \{7, 8, 9\}$ gives five representative keys and five disjoint reverse-complement mates $(g_{\mathrm{out}}, a \oplus 2, b \oplus 2) \mapsto \mathrm{rc}(\text{tag})$:

| $g_{\mathrm{out}}$ | Center GC weight | Representative key $(g_{\mathrm{out}}, a, b) \to \text{tag}$ | Mate key $(g_{\mathrm{out}}, a \oplus 2, b \oplus 2) \to \mathrm{rc}(\text{tag})$ | Representatives |
| ---: | ---: | --- | --- | ---: |
| 9 | 0 | $(9, 1, 2) \to \text{AA}$ | $(9, 3, 0) \to \text{TT}$ | 5,720 |
| 8 | 1 | $(8, 1, 1) \to \text{AC}$ | $(8, 3, 3) \to \text{GT}$ | 6,470 |
| 8 | 1 | $(8, 1, 0) \to \text{TC}$ | $(8, 3, 2) \to \text{GA}$ | 6,400 |
| 8 | 1 | $(8, 0, 0) \to \text{TG}$ | $(8, 2, 2) \to \text{CA}$ | 6,470 |
| 7 | 2 | $(7, 1, 2) \to \text{CC}$ | $(7, 3, 0) \to \text{GG}$ | 5,720 |

All $10 \times 10 = 100$ ordered pairs of keys satisfy $d_H(\mathrm{tag}_1, \mathrm{tag}_2) \ge [a_1 \ne a_2] + [b_1 \ne b_2]$ even across different $g_{\mathrm{out}}$ layers, so every parent distance $\ge 8$ in $S_{18}$ is preserved or increased across all $61{,}560$ words ($30{,}780$ representatives).

## Exhaustive verification on the emitted letters

Independently of the algebraic construction, `verify_emitted_code()` checks all $61{,}560$ emitted 18-letter ASCII strings in $C \cup \mathrm{rc}(C)$ directly:

1. Exact length $18$, alphabet $\{A, C, G, T\}$, exact GC weight $9$, pairwise distinctness, and exact Watson-Crick $\mathrm{rc}$ involution pairing.
2. Self-mate distance histogram $\{8: 920,\; 10: 2060,\; 12: 6168,\; 14: 7872,\; 16: 10752,\; 18: 3008\}$ (minimum self-mate distance $8$).
3. **All $\binom{61{,}560}{2} = 1{,}894{,}786{,}020$ unordered pairs** of $C \cup \mathrm{rc}(C)$ are checked exhaustively via a pure-integer three-bit-plane Hamming-distance-8 accumulator.

## Self-contained upper endpoint

To keep `run.py` completely original and self-contained without copying external numerical LP weights, `upper_bound_gcrc()` proves $A_4^{\mathrm{GC,RC}}(18, 8, 9) \le 347{,}378$ from scratch via [King (EJC 2003, Theorem 2)](https://arxiv.org/abs/math/0306197) constant-GC shortening, exact integer Cauchy-Schwarz Plotkin bounds ($A_4^{\mathrm{GC}}(18, 8, 9) \le 694{,}756$), and the doubling inequality $2|C| \le A_4^{\mathrm{GC}}(18, 8, 9)$. This is not claimed as a new upper bound; merged `mrcoven94-8` ([#598](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598)) already established the tighter LP dual upper bound $223{,}419$.

## Related work and overlap check

- Merged `evidence/dna-codes-constant-gc-content/mrcoven94-8/` ([#598](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598)) achieved $25{,}740 \le A_4^{\mathrm{GC,RC}}(18, 8, 9) \le 223{,}419$ using a single middle layer ($g_{\mathrm{out}} = 8$) of $S_{18}$. Extending to three layers ($g_{\mathrm{out}} \in \{7, 8, 9\}$) with the ten-key nonlinear middle-pair substitution under $T(x) = \mathrm{flip}_{18}(x) \oplus 2^{18}$ gains $+5{,}040$ representatives ($+19.6\%$).
- Checked all open pull requests on `lefttosolve-bio/left-to-solve-biology` through `#1597`; none claims `GCRC(18, 8, 9)`.
