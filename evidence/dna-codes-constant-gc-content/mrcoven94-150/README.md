# 54 reverse-complement constant-GC DNA pairs at $(20, 14, 10)$

$$
\boxed{54 \le A_4^{\mathrm{GC,RC}}(20, 14, 10) \le 184}
$$

This submission improves a **single untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(20, 14, 10)$ of length $n = 20$, minimum Hamming distance $d = 14$, and constant GC content $w = 10$ (50% GC)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 14$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 14$ for every $x \in C$).

The explicit witness contains **$54$ sorted canonical 20-letter DNA representatives** ($108$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $10$, minimum self-RC distance $14$ across all $54$ pairs $(x, \mathrm{rc}(x))$, and minimum pairwise Hamming distance $14$ across all $\binom{108}{2} = 5{,}778$ unordered pairs in $C \cup \mathrm{rc}(C)$ (with every distance even, in $\{14, 16, 18, 20\}$). It achieves a **$+63.64\%$ breakthrough** over every published benchmark while matching the $108$-word size of the open ordinary constant-GC PR `#766` **with full reverse-complement closure**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(20, 14, 10)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`33 v`) | 33 | +21 | +63.6364% |
| [Aboluion–Smith–Perkins (2012), Tables 8–9](https://doi.org/10.1016/j.disc.2011.11.021) | 33 | +21 | +63.6364% |
| [Limbachiya–Rao–Gupta (2016), Table XIII](https://arxiv.org/pdf/1607.00266) | 33 | +21 | +63.6364% |
| Halved [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) ordinary GC ($\lfloor 69 / 2 \rfloor$) | 34 | +20 | +58.8235% |

For comparison, open ordinary constant-GC PR `#766 (mrcoven94-79)` achieves $108 \le A_4^{\mathrm{GC}}(20, 14, 10) \le 368$ without a reverse-complement constraint; our reverse-complement closure $C \cup \mathrm{rc}(C)$ matches all $2 \times 54 = 108$ words while additionally satisfying $d_H(x, \mathrm{rc}(y)) \ge 14$ for every $x, y \in C$.

The upper bound **$A_4^{\mathrm{GC,RC}}(20, 14, 10) \le 184$** follows from the disjoint-union lifting $C \mapsto C \cup \mathrm{rc}(C)$ ($|C \cup \mathrm{rc}(C)| = 2|C|$) combined with an exact pure-integer association-scheme PSD ($10$ symmetrized / $16$ unsymmetrized terms) + occupancy ($2$ symmetrized / $4$ unsymmetrized cells) dual refutation of $m = 369$ on $S(20, 10)$ at $d = 14$. This certifies $A_4^{\mathrm{GC}}(20, 14, 10) \le 368$ and hence $A_4^{\mathrm{GC,RC}}(20, 14, 10) \le \lfloor 368 / 2 \rfloor = 184$, cutting **$-2$ RC pairs** (`-4` words) below raw $S(20, 10)$ Delsarte LP ($\lfloor 372.0736 / 2 \rfloor = 186$), **$-24$ RC pairs** below 1-step GC Johnson lifting from $S(19, 9)$ ($\lfloor 4 \times 104 / 2 \rfloor = 208$), and **$-18$ RC pairs** below 2-step GC Johnson lifting via $S(18, 8)$ ($\lfloor 4 \times 101 / 2 \rfloor = 202$). The exact value of $A_4^{\mathrm{GC,RC}}(20, 14, 10)$ remains open.

---

## Scope, uniqueness, and cell selection

All open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#890 (mrcoven94-149)` (including `#871 (mrcoven94-145)` on ordinary $A_4^{\mathrm{GC}}(20, 12, 10)$ and `#766 (mrcoven94-79)` on ordinary $A_4^{\mathrm{GC}}(20, 14, 10)$) were audited on December 15, 2026. Zero open PRs claim reverse-complement $A_4^{\mathrm{GC,RC}}(20, 14, 10)$. All 39 entries of [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) have length $n \le 16$.

At length $n = 20, w = 10$, reverse-complement cells $d \in \{5, 6, 7, 8, 9, 10, 11, 12\}$ are already covered by open PRs (`#650`, `#792`, `#677`, `#672`, `#714`, `#701`, `#729`, `#740`). Among the remaining untouched RC cells across $n \in \{12, \dots, 20\}$, $A_4^{\mathrm{GC,RC}}(20, 14, 10)$ delivered our largest verified percentage breakthrough (`+63.64%`, ahead of `+32.47%` at RC $(20, 13, 10)$ via `(RM(1,4) + ab) x A2_swap` $\to 102$ pairs and `+45.45%` at RC $(20, 14, 10)$ via shortened Golay $[20, 7, 8]_2 \to 48$ pairs), while fitting all $54$ representatives verbatim in `3,352 B` of stdout and certifying every pair directly in `< 0.1 s` of Python execution inside Docker.

---

## Lower-bound construction: Bit-reversal-invariant $(20, 2^7, 14)_4$ additive code over $\mathrm{RM}(1, 4) \times A_{2,\mathrm{swap}}$

### 1. Encoding and reverse-complement symmetry
Encode each DNA base by two bits $(g, t) \in \mathbb{F}_2^2$ via `00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`. Then:
- GC weight is simply $\operatorname{wt}_2(g)$.
- Reverse complement acts as $\mathrm{rc}(g, t) = (\mathrm{rev}(g), \mathrm{rev}(t) \oplus \mathbf{1}^{20})$, where $\mathrm{rev}$ reverses coordinates $i \leftrightarrow 19 - i$.
- Quaternary Hamming distance between $(g_1, t_1)$ and $(g_2, t_2)$ is $\operatorname{wt}_2\big((g_1 \oplus g_2) \mid (t_1 \oplus t_2)\big)$.

For a binary-additive parent code $W_7 = \{(g, f(g)) : g \in W_g\} \subset \mathbb{F}_2^{20} \times \mathbb{F}_2^{20}$ with $f$ linear and $\mathrm{rev}$-equivariant ($f(\mathrm{rev}(g)) = \mathrm{rev}(f(g))$):
- Avoiding a symmetric $t$-kernel $K_1 = \{0, \mathbf{1}^{20}\}$ removes the $d_{\min}(W_g) \ge 2d - n = 8$ obstruction.
- Minimizing the symmetric quotient dimension $p = \dim(V_{\mathrm{sym}} / \operatorname{Im}(I + \mathrm{rev}))$ eliminates the half-length symmetric Plotkin barrier ($p = 3$ stalls at violation $2$; $p = 1, q = 3$ solves cleanly to zero violations).

### 2. Prescribing $W_g = \mathrm{RM}(1, 4) \times A_{2,\mathrm{swap}}$ ($p = 1, q = 3$)
Partition the $20$ coordinates into $16$ outer coordinates $\{0,\dots,7\} \cup \{12,\dots,19\}$ and $4$ inner coordinates $\{8, 9, 10, 11\}$:
- **Outer 16 bits**: Index bits $0..7$ by $(0, b, c, d) \in \mathbb{F}_2^4$ and bits $19..12$ by its image under the fixed-point-free affine involution $T(a, b, c, d) = (a \oplus 1, b, d, c)$. Under $\mathrm{rev}$, first-order Reed–Muller $\mathrm{RM}(1, 4) = [16, 5, 8]_2$ decomposes into $1$ symmetric generator `mb = 0x0f0f0` and $2$ swapped pairs (`ma = 0x000ff` $\leftrightarrow$ `0xff000`, `mc = 0x550cc` $\leftrightarrow$ `0x330aa`), with weight distribution $A_0 = 1, A_8 = 30, A_{16} = 1$.
- **Inner 4 bits**: $A_{2,\mathrm{swap}} = \langle \{8, 9\}, \{10, 11\} \rangle$ contributes $1$ swapped pair (`0x00300` $\leftrightarrow$ `0x00c00`). Shifting by the $\mathrm{rev}$-symmetric vector `sg = (1 << 9) | (1 << 10) = 0x00600` puts all $4$ inner vectors at GC weight $2$ ($\{9,10\}, \{8,10\}, \{9,11\}, \{8,11\}$), concentrating $30 \times 4 = 120$ of the $128$ coset words ($93.75\%$) at GC weight $10$.

The entire $\mathrm{rev}$-equivariant linear map $f: W_g \to \mathbb{F}_2^{20}$ is specified by **four 20-bit integers**:
- Symmetric generator image (`rev20(f_sym) == f_sym`): `f_sym = 0xbb0dd`
- Swapped-pair generator images: `f_pair = (0xe85b5, 0x23754, 0xefcc8)`
- Coset shift: `sg = 0x00600` (`rev20(sg) == sg`), `st = 0xffc00` (`rev20(st) ^ 0xfffff == st`).

Every structural invariant below is directly certified from first principles in `run.py`:
- **Parent $(20, 2^7, 14)_4$ all-even weight enumerator** ($128$ codewords, $\mathrm{rev}$-invariant):
  $$
  A_0 = 1,\quad A_{14} = 76,\quad A_{16} = 33,\quad A_{18} = 16,\quad A_{20} = 2.
  $$
- **Shifted coset GC-weight distribution** on `(sg, st) + W_7`:
  $$
  \text{GC } 2: 4,\quad \text{GC } 10: 120,\quad \text{GC } 18: 4.
  $$
- **Reverse-complement closure and self-RC exclusion**: All $120$ GC-weight-10 words are closed under $\mathrm{rc}$; exactly $12$ satisfy $w = \mathrm{rc}(w)$ and are excluded, leaving $108$ distinct words that partition into **$54$ reverse-complement pairs** ($w < \mathrm{rc}(w)$).

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{108}{2} = 5{,}778$ unordered pairs in $C \cup \mathrm{rc}(C)$ and all $54$ self-RC pairs $(w, \mathrm{rc}(w))$ (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{54}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–13 | 0 | 0 | 0 | 0 |
| 14 | 24 | 872 | 832 | 3,432 |
| 15 | 0 | 0 | 0 | 0 |
| 16 | 6 | 380 | 372 | 1,510 |
| 17 | 0 | 0 | 0 | 0 |
| 18 | 8 | 152 | 208 | 728 |
| 19 | 0 | 0 | 0 | 0 |
| 20 | 16 | 27 | 19 | 108 |
| **Total** | **54** | **1,431** | **1,431** | **5,778** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`):
- $54$ sorted canonical representatives: `17546c41b96689dfc0d8abc3f1bec69ac5c13b65ca00c0d33719c85f475ec98c`
- $108$ sorted words of $C \cup \mathrm{rc}(C)$: `d52f037d8b7e3aed06041ab54e005caad62fdb3058bfeb9f52bef9d42d13ee33`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(20, 14, 10) \le 184$

Any reverse-complement constant-GC DNA code $C$ of size $K$ at $(20, 14, 10)$ has $d_H(x, \mathrm{rc}(x)) \ge 14 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $C \cup \mathrm{rc}(C)$ is an ordinary constant-GC code in $S(20, 10)$ of size $2K$ and minimum Hamming distance $\ge 14$ (since $\mathrm{rc}$ is a GC-preserving Hamming isometry). Thus $2 A_4^{\mathrm{GC,RC}}(20, 14, 10) \le A_4^{\mathrm{GC}}(20, 14, 10)$.

On the constant-GC association scheme $S(20, 10)$, every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r$ counts GC-to-AT switches, $j$ counts mismatches on the $u = 10 - r$ shared GC positions, and $t$ counts mismatches on the $v = 10 - r$ shared AT positions, with $d_H(x, y) = 2r + j + t$. For any code $C' \subseteq S(20, 10)$ of size $m$ and minimum distance $\ge 14$:
1. **Association-scheme PSD kernels**: For each $(a, b, \ell) \neq (0, 0, 0)$ with $0 \le a, b \le 10$ and $0 \le \ell \le \min(10 - a, 10 - b)$,
   $$
   K^{\mathrm{PSD}}_{a,b,\ell}(r, j, t) =
   \mathbf{1}_{a \le u,\; b \le v}\;
   K_a^{(u)}(j)\, K_b^{(v)}(t)\,
   \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i}\, (v - b)_{\ell - i}\, (r)_i^2
   $$
   satisfies $\sum_{x, y \in C'} K^{\mathrm{PSD}}_{a,b,\ell}(x, y) \ge 0$.
2. **Occupancy-cell discrete convexity**: For each cell signature $(a, b, c, d)$ fixing $a$ exact GC letters, $b$ exact AT letters, $c$ additional shared GC positions, and $d$ additional shared AT positions,
   $$
   K^{\mathrm{cell}}_{a,b,c,d}(r, j, t) =
   \mathbf{1}_{a \le u,\; b \le v}
   \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}
   $$
   satisfies $\sum_{x, y \in C'} K^{\mathrm{cell}}_{a,b,c,d}(x, y) = \sum_\gamma n_\gamma^2 \ge H_{a,b,c,d}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$, where $N_{\mathrm{cell}} = \binom{20}{a}\binom{20-a}{b}\binom{20-a-b}{c}\binom{20-a-b-c}{d} 2^{a+b}$ and $m \binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d} = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$).

Combining **$10$ symmetrized ($16$ unsymmetrized) positive integer PSD weights** (`PSD_SYM`, max weight $40{,}466{,}721$) and **$2$ symmetrized ($4$ unsymmetrized) positive integer occupancy-cell weights** (`CELL_SYM`: `(3,0,0,0)`, `(0,3,0,0)`, `(2,0,1,0)`, `(0,2,0,1)`, max weight $64{,}746{,}754$), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision integer arithmetic over all **$218$ unsymmetrized admissible triples** $(r, j, t)$ with $2r + j + t \ge 14$, and verifies PSD nonnegativity and occupancy convexity empirically across all $108^2 = 11{,}664$ ordered pairs of $C \cup \mathrm{rc}(C)$. For $m = 369$:
- Diagonal value $S_0 = F(0, 0, 0) = 51{,}839{,}901{,}890$
- Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 14} F(r, j, t) = 172{,}105{,}629$
- Guaranteed integer occupancy floor $H = 42{,}517{,}736{,}675{,}520$
- Upper cap $\mathrm{cap} = m S_0 + m(m - 1) U = 42{,}499{,}491{,}370{,}578$
- Exact positive contradiction gap:
  $$
  H - \mathrm{cap} = 18{,}245{,}304{,}942 > 0.
  $$

Hence no code of size $m = 369$ (and therefore no code of size $\ge 369$) exists in $S(20, 10)$ at $d = 14$, certifying $A_4^{\mathrm{GC}}(20, 14, 10) \le 368$ and therefore $A_4^{\mathrm{GC,RC}}(20, 14, 10) \le \lfloor 368 / 2 \rfloor = 184$.

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $54$ sorted canonical 20-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus all distance histograms and the exact upper-bound dual proof. Line 2 matches `claim.json` byte-for-byte.

Quick standalone verification snippet on stdout:
```python
import hashlib, json

with open("result.txt") as f:
    rec = json.loads(f.readline())
    claim = json.loads(f.readline())

comp = str.maketrans("ACGT", "TGCA")
rc = lambda w: w[::-1].translate(comp)
lb = rec["lower_bound_certificate"]
reps = lb["words"]
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC_RC", 20, 14, 10)
assert len(reps) == rec["lower_bound"] == 54
assert all(len(w) == 20 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 10 and w < rc(w) for w in reps)
assert all(reps[i] < reps[i + 1] for i in range(len(reps) - 1))
assert hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
full = sorted(reps + [rc(w) for w in reps])
assert len(set(full)) == 108
assert min(sum(a != b for a, b in zip(w, rc(w))) for w in reps) == 14
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(108) for j in range(i + 1, 108)) == 14
assert claim == {"interval": ["54", "184"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`0.939 s` / `0.424 s`** (in-container Python 3.12 `getrusage`: **`0.0569 s`** wall, `0.0676 s` user, `0.0229 s` sys), stdout **`3,352 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,272 KiB` (`16.87 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float`/`ctypes`/`eval`/`exec` references, imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_20_14_10_rc.cpp`)**: parsed ONLY Docker Run 1 stdout line 1 (`words`), verified all `54` strictly sorted distinct 20-char `{A, C, G, T}` representatives with exact GC weight `10` and `w < rc(w)`, reconstructed all `108` words of $C \cup \mathrm{rc}(C)$, and brute-forced all `54` self-RC distances and all `5,778` unordered pairs character-by-character (`min_full = 14`, `min_self = 14`, matching `self_hist`, `full_hist`, `rep_rep_hist`, and `rep_rc_other_hist` bit-for-bit).
- **Independent polynomial-Krawtchouk + Hahn-contrast exact-integer UB audit**: parsed ONLY `PSD_SYM` and `CELL_SYM` from `run.py` AST plus Docker stdout line 1, evaluated $K_a^{(u)}(j)$ via explicit polynomial multiplication $[z^a](1 - z)^j (1 + z)^{u - j}$ and contrast via factorial-binomial Hahn form (with explicit Hahn orthogonality verification across all active $(a, b, \ell_1 \neq \ell_2)$), matching `checked_triples = 218`, `diag`, `max_off`, `cap`, `floor`, and `gap = 18,245,304,942 > 0` bit-for-bit.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification conventions established across:
- **Prior Left to Solve Biology PRs**: `#890 (mrcoven94-149)`, `#880 (mrcoven94-148)`, `#878 (mrcoven94-147)`, `#872 (mrcoven94-146)`, `#871 (mrcoven94-145, A_4^GC(20, 12, 10))`, `#869 (mrcoven94-144)`, `#862 (mrcoven94-143)`, `#860 (mrcoven94-142, A_4^GC(20, 10, 10))`, `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`, `#852 (mrcoven94-139, A_4^GC(20, 11, 10))`, `#849 (mrcoven94-138)`, `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830`, `#829 (mrcoven94-126, A_4^GC(20, 8, 10))`, `#799 (mrcoven94-102, A_4^GC(20, 13, 10))`, `#792 (mrcoven94-98, A_4^{GC,RC}(20, 6, 10))`, `#774 (mrcoven94-85, A_4^GC(20, 15, 10))`, `#766 (mrcoven94-79, A_4^GC(20, 14, 10))`, `#758 (mrcoven94-72, A_4^GC(20, 9, 10))`, `#740 (mrcoven94-59, A_4^{GC,RC}(20, 12, 10))`, `#729 (mrcoven94-52, A_4^{GC,RC}(20, 11, 10))`, `#714 (A_4^{GC,RC}(20, 9, 10))`, `#701 (mrcoven94-33, A_4^{GC,RC}(20, 10, 10))`, `#677 (mrcoven94-29, A_4^{GC,RC}(20, 7, 10))`, `#672 (A_4^{GC,RC}(20, 8, 10))`, `#650 (mrcoven94-18, A_4^{GC,RC}(20, 5, 10))`, `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, `#443 (Nyovelt-1)`, and `#421 (mrcoven94-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes* (June 23, 2010 update, second table: $A_4^{\mathrm{GC,RC}}(20, 14, 10) \ge 33$; first table: $A_4^{\mathrm{GC}}(20, 14, 10) \ge 69$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075 (Tables 8–9: $A_4^{\mathrm{GC,RC}}(20, 14, 10) \ge 33$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, Table XIII (`33` at RC $(20, 14, 10)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, lengths $n \le 16$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`codetables.de`).
