# 61,646 reverse-complement constant-GC DNA words at (18, 7, 9)

$$
61{,}646 \le A_4^{\mathrm{GC,RC}}(18, 7, 9) \le 1{,}771{,}492
$$

Every word in the constructed code $C$ has length $n = 18$ over $\{A, C, G, T\}$ and exactly $w = 9$ letters in $\{C, G\}$. The doubled set $C \cup \mathrm{rc}(C)$ consists of $123{,}292$ distinct words with pairwise Hamming distance at least $d = 7$, where $\mathrm{rc}$ denotes Watson-Crick reverse complement ($A \leftrightarrow T$, $C \leftrightarrow G$, reversed). Combining this lower bound with the LP dual upper bound $722{,}517$ in open PR [#672](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672) narrows the known interval for $A_4^{\mathrm{GC,RC}}(18, 7, 9)$ to $[61{,}646,\; 722{,}517]$. The exact maximum remains open.

| Comparison for reverse-complement cell $(18, 7, 9)$ | Previous lower bound | Extra words | Gain |
| --- | ---: | ---: | ---: |
| [Gaborit-King (June 23, 2010)](https://rambutan.umassmed.edu/king/dnacodes.html), second table | 41,784 | +19,862 | +47.5% |
| [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021), Table 8 | 43,632 | +18,014 | +41.3% |
| Open PR [#672](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672) (`mrcoven94`) | 57,138 | +4,508 | +7.9% |

Percentages are rounded to one decimal place. There is no merged entry for `GCRC(18, 7, 9)` on `main`, and [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) covers only lengths $n \le 16$.

## Reproduction and decoding

Run `python3 -I run.py > result.txt` with Python 3.12 (standard library only; no files read, no floating-point arithmetic, and optimized mode `-O` / `-OO` is rejected with exit code 1). Line 1 is a JSON certificate containing the parameters, extra-pair counts, self-mate distance histogram, SHA-256 hash of the sorted representatives, and all $61{,}646$ representatives encoded losslessly as 18 `base64(zlib(ASCII column))` streams. Line 2 matches `claim.json`:

```json
{"interval": ["61646", "1771492"]}
```

To recover all $61{,}646$ representatives in sorted order:

```python
import base64, hashlib, json, zlib

with open("result.txt", encoding="utf-8") as f:
    rec, claim = map(json.loads, f)
cols = [zlib.decompress(base64.b64decode(c, validate=True)) for c in rec["words"]]
words = [bytes(row).decode("ascii") for row in zip(*cols, strict=True)]
assert len(words) == 61646
assert hashlib.sha256("\n".join(words).encode("ascii")).hexdigest() == rec["words_sha256"]
```

Measured single-process execution (`python3 -I run.py`): **8.31 s** wall time, **104,736 KiB** peak RSS, **258,297 bytes** stdout (well below the 600 s, 2 GiB, and 1,000,000-byte sandbox limits). Both `python3 -O run.py` and `python3 -OO run.py` exit with status 1 and empty stdout. The SHA-256 of the newline-joined sorted representatives is `855ad49c79c233dd193e43f3b5d718685ce5390bd0227d5fb7f242a3372ba6f8`.

## Construction: oriented self-RC tags and conflict-graph augmentation on $S_{18}$

Start from Grassl's extremal Hermitian self-dual $[18, 9, 8]_4$ linear code $S_{18}$ ([codetables.de](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9)) with outer-16 reversal involution `flip18` fixing middle indices $(8, 9)$ and no translation ($T = \mathrm{flip}_{18}$). Omit fixed points ($x = \mathrm{flip}_{18}(x)$). Scale the outer 16 digits symmetrically by the field squares of `Y = 11211321` (mirrored on indices $10 \dots 17$), complement the right half (indices $10 \dots 17$), and toggle the GC class via XOR 2 at positions $(7, 10)$. Under this map, $\mathrm{flip}_{18}$ acts as exact Watson-Crick reverse complement on the 16 outer letters and enriches outer GC weight $g_{\mathrm{out}} = 8$.

Retain the first middle digit $a = x_8 \in \{0, 1, 2, 3\}$ and discard $b = x_9$ (losing at most 1 unit of Hamming distance from $d_{\min}(S_{18}) = 8$, leaving $d \ge 7$). Assign 2-letter center tags across $g_{\mathrm{out}} \in \{7, 8, 9\}$ (using $\mathrm{rc}(\text{tag})$ for each $\mathrm{flip}_{18}$-mate):

- $g_{\mathrm{out}} = 8$: $a = 0, 1, 2, 3 \mapsto \text{AC}, \text{TC}, \text{AG}, \text{TG}$ ($4 \times 6{,}648 = 26{,}592$ base representatives).
- $g_{\mathrm{out}} = 7$: $a = 0, 1, 2 \mapsto \text{CG}, \text{GC}, \text{CC}$ ($3 \times 5{,}720 = 17{,}160$ base representatives).
- $g_{\mathrm{out}} = 9$: $a = 0, 1, 2 \mapsto \text{AT}, \text{TA}, \text{AA}$ ($3 \times 5{,}720 = 17{,}160$ base representatives).

Because $\text{CG}, \text{GC}, \text{AT}, \text{TA}$ are Watson-Crick palindromes and every pair of distinct retained labels receives disjoint tag sets across all layers, this base construction already achieves $60{,}912$ representatives ($+3{,}774$ above open PR #672) with no search.

To add extra pairs, allow $a = 3$ in layers $g_{\mathrm{out}} \in \{7, 9\}$ to share the oriented tag of $a = 2$ ($\text{CC}/\text{GG}$ at $g = 7$, $\text{AA}/\text{TT}$ at $g = 9$). Only collisions with $a = 2$ at outer distance $6$ can violate $d \ge 7$; these arise solely from the $168$ weight-8 codewords in $S_{18}$ with $\Delta a = 1$ and $\Delta b \ne 0$. Orienting base pairs away from selected extras via an ascending-conflict-degree independent-set selection adds $367$ extra pairs at $g_{\mathrm{out}} = 7$, and translation by the $\mathrm{flip}_{18}$-fixed $S_{18}$ codeword `Z_SHIFT = 61897479835` (which toggles all 16 outer GC classes while fixing $a$) carries the identical $367$ extra pairs to $g_{\mathrm{out}} = 9$, totaling $60{,}912 + 734 = 61{,}646$ representatives.

## Exhaustive verification on the emitted letters

Independently of the algebraic construction, `verify_emitted_code()` checks all $123{,}292$ emitted 18-letter ASCII strings in $C \cup \mathrm{rc}(C)$ directly:

1. Exact length $18$, alphabet $\{A, C, G, T\}$, exact GC weight $9$, pairwise distinctness, and exact Watson-Crick $\mathrm{rc}$ involution pairing.
2. Self-mate distance histogram $\{8: 2144,\; 10: 6326,\; 12: 14720,\; 14: 23616,\; 16: 6016,\; 18: 8824\}$ (minimum self-mate distance $8 \ge 7$), plus distance-7 witness pair (`AAAAAAATCCCCCCGCAG` vs `AAAAAAGGCCAAGGGGAG`).
3. **All $\binom{123{,}292}{2} = 7{,}600{,}396{,}986$ unordered pairs** of $C \cup \mathrm{rc}(C)$ are checked exhaustively via a pure-integer three-bit-plane Hamming-distance-7 accumulator.

## Self-contained upper endpoint

`upper_bound_gcrc()` proves $A_4^{\mathrm{GC,RC}}(18, 7, 9) \le 1{,}771{,}492$ from scratch via [King (EJC 2003, Theorem 2)](https://arxiv.org/abs/math/0306197) constant-GC shortening, exact integer Cauchy-Schwarz Plotkin bounds ($A_4^{\mathrm{GC}}(18, 7, 9) \le 3{,}542{,}984$), and $2|C| \le A_4^{\mathrm{GC}}(18, 7, 9)$. This is not claimed as a new upper bound; open PR [#672](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672) gives the tighter LP dual upper bound $722{,}517$.

## Related work and overlap check

- Open PR [#672](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672) (`mrcoven94`) claims $57{,}138 \le A_4^{\mathrm{GC,RC}}(18, 7, 9) \le 722{,}517$. This submission supersedes its lower bound by $+4{,}508$ representatives ($+7.9\%$).
- Checked all open pull requests on `lefttosolve-bio/left-to-solve-biology` through `#1598` and all merged evidence on `main`; no other submission claims $A_4^{\mathrm{GC,RC}}(18, 7, 9) > 57{,}138$.
