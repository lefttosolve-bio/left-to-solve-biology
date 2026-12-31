# 91 reverse-complement constant-GC DNA pairs at $(17, 11, 8)$

$$
\boxed{91 \le A_4^{\mathrm{GC,RC}}(17, 11, 8) \le 450}
$$

This submission improves a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(17, 11, 8)$ of length $n = 17$, minimum Hamming distance $d = 11$, and constant GC content $w = 8$ ($\lfloor n / 2 \rfloor$)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 11$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 11$ for every $x \in C$).

The explicit lower-bound witness contains **$91$ sorted canonical 17-letter DNA representatives** ($182$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $8$, zero self-RC fixed points, minimum self-RC distance $11$ across all $91$ pairs (`11: 2`, `13: 57`, `15: 9`, `17: 23`), exact center-position balance `{'A': 68, 'C': 23, 'G': 23, 'T': 68}`, palindromic per-position GC counts `[86, 86, 87, 90, 88, 88, 91, 89, 46, 89, 91, 88, 88, 90, 87, 86, 86]`, and minimum pairwise Hamming distance $11$ across all $\binom{182}{2} = 16{,}471$ unordered pairs in $C \cup \mathrm{rc}(C)$. It is **100% ambient-maximal** across all $1{,}593{,}180{,}160$ distinct RC pairs ($3{,}186{,}360{,}320$ DNA words) in $S(17, 8)$, achieving a **$+33.82\%$ breakthrough** (`+23` RC pairs) over Aboluion–Smith–Perkins (2012, Table 8: `68`) and a **$+46.77\%$ breakthrough** (`+29` RC pairs) over Gaborit–King (2010) and Limbachiya–Rao–Gupta (2016, Table XII: `62`), with **zero open PRs on reverse-complement $A_4^{\mathrm{GC,RC}}(17, 11, 8)$**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(17, 11, 8)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 62 | +29 | +46.7742% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 62 | +29 | +46.7742% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 68 | +23 | +33.8235% |
| [`owhs/DNA_GC_codes_2026` (Oct 2026, lengths 7–16 only)](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) | — | — | no $n = 17$ entry |

The upper bound **$A_4^{\mathrm{GC,RC}}(17, 11, 8) \le 450$** is certified by a **19-term pure-integer PSD + degree-3 occupancy dual refutation of $m = 902$ on $S(17, 8)$** followed by disjoint-union RC halving ($\lfloor 901 / 2 \rfloor = 450$), cutting **$-2$ RC pairs** (`-3` ordinary words) strictly below the raw $S(17, 8)$ Delsarte LP ceiling ($\lfloor 904 / 2 \rfloor = 452$) and matching sibling `#744`'s ordinary ceiling $\lfloor 901 / 2 \rfloor = 450$. The exact value of $A_4^{\mathrm{GC,RC}}(17, 11, 8)$ remains open.

---

## Scope, uniqueness, and cell selection

All open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#993` (`167` open DNA-GC PRs, including `#984` on $A_4^{\mathrm{GC,RC}}(13, 8, 6)$ and `#979` on $A_4^{\mathrm{GC,RC}}(12, 9, 6)$) were audited live. While sibling PR `#744 (mrcoven94-62)` covers ordinary constant-GC $A_4^{\mathrm{GC}}(17, 11, 8)$ (`[198, 901]`, without reverse-complement) and `#943 (mrcoven94-154)` covers $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ (`[42, 112]`), **zero open PRs** claim reverse-complement $A_4^{\mathrm{GC,RC}}(17, 11, 8)$. In `owhs/DNA_GC_codes_2026` (`39` entries across lengths $7$–$16$), length $17$ does not appear.

---

## Lower-bound construction: Algebraic $Q_{16}$ ovoid core + ambient SA extension + fluid Metropolis relaxation

### 1. Algebraic seed core: 72 RC pairs (`144` words) from an elliptic-quadric $[16, 4, 11]_4$ subcode
On the affine plane $\mathrm{AG}(2, 4) = \mathbb{F}_4^2$ with $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ ($\omega^2 + \omega + 1 = 0$), pair the $16$ outer coordinates into $8$ parabolic mirror pairs $\{(a, b), (a + 1, b)\}$ for $b \in \mathbb{F}_4$, $a \in \{0, \omega\}$. Inside the quaternary Reed–Muller code $\mathrm{RM}_4(2, 2) = [16, 6, 8]_4$, the $256$-word punctured elliptic-quadric ovoid subcode
$$
Q_{16} = \bigl\{\, c_0 + c_1 a + c_2 b + c_3(\omega a^2 + ab + b^2) : c_0, c_1, c_2, c_3 \in \mathbb{F}_4 \,\bigr\}
$$
has exact Hamming weight enumerator $A_0 = 1$, $A_{11} = 144$, $A_{12} = 60$, $A_{15} = 48$, $A_{16} = 3$ (a $[16, 4, 11]_4$ code obtained by 1-point puncturing of the ovoid $Q^-(3, 4) = [17, 4, 12]_4$). Mapping each mirror pair $i \in \{0, \dots, 7\}$ via the alternating balanced symbol bijections `CORE_R_MAP6 = (3, 3, 0, 0, 3, 3, 0, 0)` (with `SYM6[0] = (A, T, C, G)` and `SYM6[3] = (C, A, G, T)`) and complementing the right-half low bits makes outer-16 reverse-complement act algebraically as $a \mapsto a + 1$. This partitions $Q_{16}$ into $16$ fixed words ($c_3 = 0, c_1 = 0$) and $120$ non-fixed RC pairs (all with outer-16 self-RC distance in $\{12, 16\}$). Exactly **$72$ of those $120$ RC pairs** carry outer-16 GC weight in $\{7, 8\}$; center-lifting at position $8$ (`C`/`G` for $\mathrm{gc}_{16} = 7$, `A`/`T` for $\mathrm{gc}_{16} = 8$) yields **$72$ valid RC pairs** (`+5.88%` over ASP `68`, `+16.13%` over GK/LRG `62`), reconstructed and certified directly inside `run.py`.

### 2. Ambient SA extension ($72 \to 88$), fluid Metropolis relaxation ($88 \to 91$), and 100% ambient maximality
Starting from the $72$-pair algebraic $Q_{16}$ core:
1. **Ambient $S(17, 8)$ SA extension** adjoined $16$ additional mutually compatible RC pairs to reach **$88$ RC pairs** (`+29.41%` over ASP `68`, `+41.94%` over GK/LRG `62`).
2. **Simultaneous fluid Metropolis relaxation** in $S(17, 8)$—minimizing squared distance deficits below $11$ across all pairs while allowing non-conflicting neighbors to diffuse—climbed monotonically $88 \to 89 \to 90 \to 91$ canonical RC pairs (**$182$ distinct 17-letter DNA words**), retaining $39$ exact canonical orbits of the $72$-pair algebraic $Q_{16}$ core.
3. **100% exhaustive ambient maximality**: an independent C++20 bitset scan (`11.00 s`, exit `0`) over all $12{,}190$ canonical weight-$8$ GC masks covering all $\binom{17}{8} 2^{16} = 1{,}593{,}180{,}160$ distinct RC pairs ($3{,}186{,}360{,}320$ DNA words) in $S(17, 8)$ verified that **zero** compatible RC pairs can be adjoined to our $91$-pair code.

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{182}{2} = 16{,}471$ unordered pairs in $C \cup \mathrm{rc}(C)$, all $91$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{91}{2} = 4{,}095$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{91}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–10 | 0 | 0 | 0 | 0 |
| 11 | 2 | 952 | 842 | 3,590 |
| 12 | 0 | 1,578 | 1,453 | 6,062 |
| 13 | 57 | 807 | 744 | 3,159 |
| 14 | 0 | 104 | 100 | 408 |
| 15 | 9 | 277 | 380 | 1,323 |
| 16 | 0 | 343 | 512 | 1,710 |
| 17 | 23 | 34 | 64 | 219 |
| **Total** | **91** | **4,095** | **4,095** | **16,471** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`, independently matched by `shasum -a 256`):
- $91$ sorted canonical representatives: `5d9db79f314962d699be24ed7dd0eee3351f7f7a9076232ed9300c089c566d5b`
- $182$ sorted words of $C \cup \mathrm{rc}(C)$: `914f0a9b5968cbd6f4d93b9c91162063ff021c166e7e8ad77dee1fa7c45e0366`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(17, 11, 8) \le 450$

Suppose an ordinary constant-GC code $B \subseteq S(17, 8)$ has size $m = 902$ and minimum Hamming distance $d \ge 11$. For any ordered pair $(x, y) \in B \times B$, let $r$ be the number of GC positions of $x$ that are AT in $y$ (so $u = 8 - r$ shared GC positions and $v = 9 - r$ shared AT positions), and let $j \le u$, $t \le v$ count letter mismatches on the shared GC and shared AT positions, respectively; then $d_H(x, y) = 2r + j + t$. Across all $330$ association-scheme triples $(r, j, t)$ of $S(17, 8)$, exactly $174$ admissible off-diagonal triples satisfy $2r + j + t \ge 11$.

Consider the exact integer dual kernel $F(r, j, t)$ combining **15 positive-semidefinite Johnson–Hamming Gram modes** $(a, b, \ell)$ (all degree $a + b + \ell \le 3$) and **4 degree-3 exact-letter/class occupancy cells** $(a, b, c, d)$ with coprime strictly positive integer weights ($\gcd = 1$):
- **PSD kernels** ($K_a^{(u)}(j) K_b^{(v)}(t) \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u-a)_{\ell-i} (v-b)_{\ell-i} (r)_i^2$): for every $(a, b, \ell)$, $\sum_{x, y \in B} P_{a, b, \ell}(s(x, y)) = 2^{-\ell} \|\sum_{x \in B} \Phi_{a, b, \ell}(x)\|_2^2 \ge 0$ (Gram matrix of signed GC/AT feature vectors with $\ell$ ordered cross-class pairs).
- **Occupancy kernels** ($\binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}$): counts shared placements into $N_{\mathrm{cell}} = \binom{17}{a}\binom{17-a}{b}\binom{17-a-b}{c}\binom{17-a-b-c}{d} 2^{a+b}$ disjoint buckets, where each word contributes $\binom{8}{a}\binom{9}{b}\binom{8-a}{c}\binom{9-b}{d}$ hits. By discrete convexity of $z \mapsto z^2$ on integers summing to $H = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$), the collision sum satisfies $\sum_k c_k^2 \ge (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$:

| Occupancy cell $(a, b, c, d)$ | Integer weight | Buckets $N_{\mathrm{cell}}$ | Total hits ($m = 902$) | Exact collision LB |
| --- | ---: | ---: | ---: | ---: |
| $(0, 3, 0, 0)$ | 3,487,614 | 5,440 | 75,768 | 1,055,656 |
| $(1, 2, 0, 0)$ | 41,205 | 16,320 | 259,776 | 4,136,256 |
| $(2, 0, 1, 0)$ | 73,035 | 8,160 | 151,536 | 2,816,112 |
| $(3, 0, 0, 0)$ | 5,258,491 | 5,440 | 50,512 | 470,128 |

Evaluating $F$ exactly over the diagonal $(0, 0, 0)$ and all $174$ admissible off-diagonal states $(r, j, t)$ with $2r + j + t \ge 11$ yields:
- $F(0, 0, 0) = 2{,}030{,}313{,}136$,
- $T_{\max} = \max_{2r + j + t \ge 11} F(r, j, t) = 5{,}780{,}870$ (attained uniquely at $(r, j, t) = (1, 7, 2)$).

Therefore any $902$-word code in $S(17, 8)$ with $d \ge 11$ would have to satisfy
$$
6{,}529{,}993{,}670{,}032 \;\le\; \sum_{x, y \in B} F\bigl(s(x, y)\bigr) \;\le\; 902 \cdot 2{,}030{,}313{,}136 + 902 \cdot 901 \cdot 5{,}780{,}870 = 6{,}529{,}467{,}059{,}412,
$$
a strict integer contradiction of margin **$+526{,}610{,}620 > 0$**. Thus $A_4^{\mathrm{GC}}(17, 11, 8) \le 901$. Finally, for any reverse-complement code $C$ of $K$ pairs at $(17, 11, 8)$, $d_H(x, \mathrm{rc}(x)) \ge 11 > 0$ ensures $C$ and $\mathrm{rc}(C)$ are disjoint, so $C \cup \mathrm{rc}(C)$ is a valid ordinary $S(17, 8)$ code of size $2K$ at $d \ge 11$; hence $2K \le 901 \implies K \le \lfloor 901 / 2 \rfloor = 450$ ($-2$ RC pairs below raw $S(17, 8)$ Delsarte LP $\lfloor 904 / 2 \rfloor = 452$).

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings under `-W error`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $91$ sorted canonical 17-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus the verified $72$-pair algebraic $Q_{16}$ seed core, distance histograms, SHA-256 digests, and the complete 19-term upper-bound certificate. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["91", "450"]}
```

### Independent verification snippet
```python
import hashlib, json

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["91", "450"]}'
rep = json.loads(lines[0])
reps = rep["lower_bound_certificate"]["words"]
assert len(reps) == 91 and reps == sorted(reps)

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
full = sorted(set(reps) | {rc(w) for w in reps})
assert len(full) == 182
assert all(len(w) == 17 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 8 for w in full)
assert all(w < rc(w) and sum(a != b for a, b in zip(w, rc(w))) >= 11 for w in reps)
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(182) for j in range(i + 1, 182)) == 11
assert hashlib.sha256(("\n".join(reps) + "\n").encode()).hexdigest() == "5d9db79f314962d699be24ed7dd0eee3351f7f7a9076232ed9300c089c566d5b"
assert hashlib.sha256(("\n".join(full) + "\n").encode()).hexdigest() == "914f0a9b5968cbd6f4d93b9c91162063ff021c166e7e8ad77dee1fa7c45e0366"

ub = rep["upper_bound_certificate"]
assert ub["lhs_upper_bound"] == 6529467059412 < 6529993670032 == ub["rhs_lower_bound"]
assert ub["certified_gc_upper"] == 901 and ub["certified_rc_upper"] == 450
print("Verified 91 <= A_4^{GC,RC}(17, 11, 8) <= 450")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `1.597 s` (Run 1) and `0.989 s` (Run 2); in-container Python 3.12.16 runtime `0.2254 s` (`0.1908 s` user, `0.0499 s` sys; `<= 10 s`).
- **Peak RSS**: `16,892 KiB` (`16.50 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `4,119` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs (SHA-256 `276341a119ba72a1a5253e22e920314afa6b9a12927ff0dbe3c24db9f400ceea`), final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness audit (`91` reps, `182` closure words, `16,471` pairs, `min_d = 11`), exhaustive C++20 ambient maximality audit across all `1,593,180,160` RC pairs (`3,186,360,320` words) of $S(17, 8)$ (`0` survivors, `11.00 s`, exit `0`), external `shasum -a 256` digest match, static Python AST audit (`0` floats/complex, `0` `ast.Div`, only `{functools, hashlib, json, math}`), explicit Gram-matrix PSD identity check on $S(7, 3)$ (`40` modes $\times$ `40` states $= 1{,}600$ exact checks), independent zero-formula-reuse polynomial/factorial UB re-derivation on all `330` states (`174` admissible) of $S(17, 8)$, programmatic README numeric cross-check, and verbatim README snippet execution under `-I -W error`.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it complements sibling ordinary constant-GC PR `#744 (mrcoven94-62, A_4^{GC}(17, 11, 8) = [198, 901])` and neighboring length-$17$ RC PR `#943 (mrcoven94-154, A_4^{GC,RC}(17, 12, 8) = [42, 112])`, as well as prior `dna-codes-constant-gc-content` submissions (`#984 (mrcoven94-158)`, `#979 (mrcoven94-157)`, `#956 (mrcoven94-156)`, `#949 (mrcoven94-155)`, `#936 (mrcoven94-153)`, `#916 (mrcoven94-152)`, `#900 (mrcoven94-151)`, `#894 (mrcoven94-150)`, `#646 (mrcoven94-16)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`).
