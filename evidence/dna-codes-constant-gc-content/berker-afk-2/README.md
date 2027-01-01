# 20,780 reverse-complement constant-GC DNA words at (20, 9, 10)

$$
20{,}780 \le A_4^{\mathrm{GC,RC}}(20, 9, 10) \le 1{,}101{,}416
$$

Every word in the constructed code $C$ has length $n = 20$ over $\{A, C, G, T\}$ and exactly $w = 10$ letters in $\{C, G\}$. The doubled set $C \cup \mathrm{rc}(C)$ consists of $41{,}560$ distinct words with pairwise Hamming distance at least $d = 9$, where $\mathrm{rc}$ denotes Watson-Crick reverse complement ($A \leftrightarrow T$, $C \leftrightarrow G$, reversed). Combining this lower bound with the LP dual upper bound $597{,}158$ reported in open PR [#681](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/681) narrows the known interval for $A_4^{\mathrm{GC,RC}}(20, 9, 10)$ to $[20{,}780,\; 597{,}158]$. The exact maximum remains open.

| Comparison for reverse-complement cell $(20, 9, 10)$ | Previous lower bound | Extra words | Gain |
| --- | ---: | ---: | ---: |
| [Gaborit-King (June 23, 2010)](https://rambutan.umassmed.edu/king/dnacodes.html), second table | 11,452 | +9,328 | +81.5% |
| [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021), Table 8 | 11,452 | +9,328 | +81.5% |
| Open PR [#681](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/681) (`mrcoven94`) | 12,108 | +8,672 | +71.6% |

Percentages are rounded to one decimal place. There is no merged entry for $(20, 9, 10)$ on `main`, and [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) covers only lengths $n \le 16$.

## Reproduction and decoding

Run `python3 -I run.py > result.txt` with Python 3.12 (standard library only; no files read, no floating-point arithmetic, and optimized mode `-O` / `-OO` is rejected with exit code 1). Line 1 is a JSON certificate containing the parameters, difference-coset counts, self-mate distance histogram, SHA-256 hash of the sorted representatives, and all $20{,}780$ representatives encoded losslessly as 20 `base64(zlib(ASCII column))` streams. Line 2 matches `claim.json`:

```json
{"interval": ["20780", "1101416"]}
```

To recover all $20{,}780$ representatives in sorted order:

```python
import base64, hashlib, json, zlib

with open("result.txt", encoding="utf-8") as f:
    rec, claim = map(json.loads, f)
cols = [zlib.decompress(base64.b64decode(c, validate=True)) for c in rec["words"]]
words = [bytes(row).decode("ascii") for row in zip(*cols, strict=True)]
assert len(words) == 20780
assert hashlib.sha256("\n".join(words).encode("ascii")).hexdigest() == rec["words_sha256"]
```

Measured single-process execution (`python3 -I run.py`): **1.46 s** wall time, **26,332 KiB** peak RSS, **122,688 bytes** stdout (well below the 600 s, 2 GiB, and 1,000,000-byte sandbox limits). Both `python3 -O run.py` and `python3 -OO run.py` exit with status 1 and empty stdout. The SHA-256 of the newline-joined sorted representatives is `4b18110541576759db0691016bcf3eab1134547067a88711b189ff569a073ae0`.

## Construction: $\pi$-symmetric diameter-3 anticode in extended $QR(29)$

Start from the Hermitian self-dual extended quaternary quadratic residue code $C_{\mathrm{QR}} = QR(29)$ of parameters $[30, 15, 12]_4$ over $\mathbb{F}_4 = \{0, 1, u, u+1\}$ ($u^2 = u + 1$, XOR addition), indexed by $\mathbb{P}^1(\mathbb{F}_{29}) = \{0, 1, \dots, 28, \infty\}$. Since $-1 = 12^2$ is a quadratic residue modulo $29$, the pure coordinate permutation $\pi(x) = -x \pmod{29}$ ($\pi(0) = 0$, $\pi(\infty) = \infty$) lies in $PSL_2(29)$ and preserves $C_{\mathrm{QR}}$ without coordinate scaling or conjugation. It fixes $0$ and $\infty$ and pairs the remaining 28 coordinates into 14 orbits $\{i, 29 - i\}$ ($1 \le i \le 14$).

Choose the 10 deleted coordinates $D = \{\infty, 0\} \cup \bigcup_{i \in \{1, 2, 8, 12\}} \{i, 29 - i\}$ and order the 20 kept coordinates $K = \mathbb{P}^1(\mathbb{F}_{29}) \setminus D$ palindromically as $(3, 4, 5, 6, 7, 9, 10, 11, 13, 14, 15, 16, 18, 19, 20, 22, 23, 24, 25, 26)$, so $\pi$ acts on $K$ as exact string reversal $j \leftrightarrow 19 - j$. Restricting $C_{\mathrm{QR}}$ to codewords whose projection onto $D$ lies in the $\pi$-invariant Ahlswede-Khachatrian diameter-3 ball $B = \mathbb{F}_4 \times B_1(9)$ (free coordinate at $0$, Hamming weight $\le 1$ on the 9 remaining deleted positions) produces a union $S_9$ of $112$ cosets of the 5-dimensional shortened subcode $C_0$ ($|S_9| = 112 \times 1024 = 114{,}688$), with minimum distance $d_{\min}(S_9) \ge 12 - 3 = 9$.

Scaling $K$ symmetrically by `SC_LEFT = (1, 3, 2, 3, 1, 3, 2, 1, 2, 1)` (mirrored on the right half), which equals $v_0^{-1}$ for a palindromic full-weight-20 codeword $v_0 \in C_0$:

1. Maps $v_0 \mapsto 1^{20} \in C'_0$, ensuring Watson-Crick reverse complement $\mathrm{rc}(x) = \pi(x) \oplus 1^{20}$ preserves $S'_9$ under $(0, 1, 2, 3) \mapsto (A, T, C, G)$.
2. By Hermitian self-duality $\langle c, v_0 \rangle_H = 0$, forces $\sum_{j=0}^{19} c'_j = 0$ in $\mathbb{F}_4$ for all $114{,}688$ words, so every word has even GC weight (doubling the GC-10 slice density).
3. Translating the GC bit-plane by the palindromic mask on symmetric pairs $\{0, 2, 4\}$ (positions $\{0, 2, 4, 15, 17, 19\}$) preserves Hamming distance and $\mathrm{rc}$-invariance while yielding $41{,}616$ words of GC weight 10. Removing the $56$ $\mathrm{rc}$-fixed points leaves $41{,}560$ words, or $20{,}780$ canonical reverse-complement representatives (nearly reaching half of the ordinary `GC(20, 9, 10)` code of $41{,}896$ words in open PR [#758](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/758)).

## Exhaustive verification on the emitted letters

`run.py` performs two independent exact-integer verifications:

1. **Zero-assumption difference-coset certification:** Enumerates all $1{,}407$ nonzero difference cosets in $L - L$ over $C'_0$ ($1{,}441{,}791$ nonzero difference vectors) using transposed 1,024-bit integer planes and a 5-bit parallel adder, proving $d_{\min}(C'_0) = 12$ and $d_{\min}(S'_9) = 9$ ($8{,}328$ weight-9 differences; zero differences of weight $\le 8$).
2. **Direct exhaustive verification on all $41{,}560$ emitted DNA strings:** Independently checks length 20, alphabet $\{A, C, G, T\}$, exact GC weight 10, exact Watson-Crick $\mathrm{rc}$ closure, pairwise distinctness, self-mate distance histogram $\{10: 1824,\; 12: 880,\; 14: 8152,\; 16: 2160,\; 18: 7224,\; 20: 540\}$ (minimum self-mate distance $10 \ge 9$), distance-9 witness pair (`AAAAAACGCGTCTGACGAGG` vs `AAAAAAGGGGCCAAGGGATC`), and **all $\binom{41{,}560}{2} = 863{,}596{,}020$ unordered pairs** of $C \cup \mathrm{rc}(C)$ via an exact four-bit-plane mismatch accumulator.

## Self-contained upper endpoint

To keep `run.py` completely original and self-contained without copying external numerical LP weights, `upper_bound_gcrc()` proves $A_4^{\mathrm{GC,RC}}(20, 9, 10) \le 1{,}101{,}416$ from scratch via [King (EJC 2003, Theorem 2)](https://arxiv.org/abs/math/0306197) constant-GC shortening, exact integer Cauchy-Schwarz Plotkin bounds ($A_4^{\mathrm{GC}}(20, 9, 10) \le 2{,}202{,}832$), and the doubling inequality $2|C| \le A_4^{\mathrm{GC}}(20, 9, 10)$. This is not claimed as a new upper bound; open PR [#681](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/681) gives the tighter LP dual upper bound $597{,}158$.

## Related work and overlap check

- Open PR [#681](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/681) (`mrcoven94`) claims $12{,}108 \le A_4^{\mathrm{GC,RC}}(20, 9, 10) \le 597{,}158$. This submission supersedes its lower bound by $+8{,}672$ words ($+71.6\%$).
- Open PR [#758](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/758) (`mrcoven94`) uses an asymmetric 112-coset $QR(29)$ anticode for the ordinary cell $A_4^{\mathrm{GC}}(20, 9, 10) \ge 41{,}896$ without the reverse-complement constraint.
- Checked all open pull requests on `lefttosolve-bio/left-to-solve-biology` through `#1596` and all merged evidence on `main`; no other submission claims $A_4^{\mathrm{GC,RC}}(20, 9, 10) > 12{,}108$.
