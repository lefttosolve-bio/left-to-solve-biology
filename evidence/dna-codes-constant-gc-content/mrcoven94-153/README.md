# 45 reverse-complement constant-GC DNA pairs at $(15, 10, 7)$

$$
\boxed{45 \le A_4^{\mathrm{GC,RC}}(15, 10, 7) \le 178}
$$

This submission improves a **single untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(15, 10, 7)$ of length $n = 15$, minimum Hamming distance $d = 10$, and constant GC content $w = 7$ ($\lfloor n / 2 \rfloor$)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 10$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 10$ for every $x \in C$).

The explicit witness contains **$45$ sorted canonical 15-letter DNA representatives** ($90$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $7$, zero self-RC fixed points, minimum self-RC distance $11$ (every self-RC distance lies strictly in $\{11, 13\}$, exceeding $d = 10$), and minimum pairwise Hamming distance $10$ across all $\binom{90}{2} = 4{,}005$ unordered pairs in $C \cup \mathrm{rc}(C)$. It achieves a **$+21.62\%$ breakthrough** (`+8` reverse-complement pairs) over every published benchmark, and is exhaustively certified across all $105{,}431{,}040$ RC pairs ($210{,}862{,}080$ words) of $S(15, 7)$ to be **100% maximal under inclusion, 1-exchange-optimal, and 2-exchange-optimal**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(15, 10, 7)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`37 v`) | 37 | +8 | +21.6216% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 37 | +8 | +21.6216% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 37 | +8 | +21.6216% |

The upper bound **$A_4^{\mathrm{GC,RC}}(15, 10, 7) \le 178$** follows from disjoint-union RC lifting $C \mapsto C \cup \mathrm{rc}(C)$ ($|C \cup \mathrm{rc}(C)| = 2|C|$) combined with an exact pure-integer association-scheme PSD ($16$ positive terms) + occupancy ($3$ positive cells: `(0, 3, 0, 0)`, `(2, 1, 0, 0)`, and `(3, 0, 0, 0)`) dual refutation of $m = 358$ directly on $S(15, 7)$ at $d = 10$ over all $120$ admissible $(r, j, t)$ triples with $2r + j + t \ge 10$. This certifies $A_4^{\mathrm{GC}}(15, 10, 7) \le 357$ and hence $A_4^{\mathrm{GC,RC}}(15, 10, 7) \le \lfloor 357 / 2 \rfloor = 178$—cutting **$-5$ RC pairs** (`-9` ordinary words) below the raw $S(15, 7)$ Delsarte LP bound ($\lfloor 366.1594 / 2 \rfloor = 183$), beating 1-step GC Johnson ($\lfloor 30 \times 107 / 14 \rfloor = 229$) and 1-step AT Johnson ($\lfloor 30 \times 136 / 16 \rfloor = 255$), and matching halved open ordinary PR `#776 (mrcoven94-86)` ($\lfloor 357 / 2 \rfloor = 178$). The exact value of $A_4^{\mathrm{GC,RC}}(15, 10, 7)$ remains open.

---

## Scope, uniqueness, and cell selection

All $161$ open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#916 (mrcoven94-152)` were audited on December 15, 2026. At length $n = 15, w = 7$, reverse-complement cells $d \in \{3, 4, 5, 6, 7, 8, 9\}$ are covered by `#705`, `#727`, `#702`, `#720`, `#803`, `#738`, and `#916`, while ordinary constant-GC cells $d \in \{3, 5, 6, 9, 10, 12\}$ are covered by `#791`, `#785`, `#750`, `#770`, `#776`, and `#480`/`#371`. Zero open PRs claim reverse-complement $A_4^{\mathrm{GC,RC}}(15, 10, 7)$. In [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json), the sole length-15 entry is `GCRC_n15_d8` (`0` entries at $(15, 10, 7)$). In Mikhail Levit's transcription comparison of [Gaborit–King (2010)](https://rambutan.umassmed.edu/king/dnacodes.html) against [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021), the only length-15 increases are at $d = 6$ ($6{,}634 \to 6{,}648$) and $d = 8$ ($347 \to 410$), leaving $(15, 10, 7)$ unchanged at $37$ across GK (2010), ASP (2012), and Limbachiya–Rao–Gupta (2016, Table XII).

---

## Lower-bound construction: $C_2$-equivariant additive $(15, 2^7, 10)_4$ core (44 pairs) + 1 exhaustive non-additive RC pair

### 1. $C_2 = \langle T \rangle$ mirror-equivariant additive core and zero-fixed-point RC closure
Encode each base by two bits $(g, t) \in \mathbb{F}_2^2$ via `00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`, so GC weight is $\operatorname{wt}_2(g)$, reverse complement acts as $\mathrm{rc}(g, t) = (\mathrm{rev}(g), \mathrm{rev}(t) \oplus \mathbf{1}^{15})$, and quaternary Hamming distance is $\operatorname{wt}_2((g_1 \oplus g_2) \mid (t_1 \oplus t_2))$.

On the 7-bit message space $\mathbb{F}_2^7$, define the symmetric involution $T \in \mathrm{GL}(7, 2)$ ($T^2 = I$, $T^\top = T$) swapping the three bit pairs $(b_0, b_1)$, $(b_2, b_3)$, and $(b_4, b_5)$ while fixing the top bit $b_6$. Fix the shift $c = 64 = e_6 \in \mathrm{Fix}(T) \setminus \mathrm{Im}(I + T)$. Specifying $8$ coordinate planes $(g_i, t_i) \in \mathbb{F}_2^7 \times \mathbb{F}_2^7$ for $i \in \{0, \dots, 7\}$ (with $T(g_7) = g_7$, $T(t_7) = t_7$, $\langle c, g_7 \rangle = 0$, $\langle c, t_7 \rangle = 1$) and mirroring $g_{14 - i} = T(g_i)$, $t_{14 - i} = T(t_i)$ for $0 \le i \le 6$, together with offsets $\mathrm{og} = \texttt{0x6cd0}$ ($\mathrm{og}_i \oplus \mathrm{og}_{14 - i} = \langle c, g_i \rangle$) and $\mathrm{ot} = \texttt{0x7900}$ ($\mathrm{ot}_i \oplus \mathrm{ot}_{14 - i} = \langle c, t_i \rangle \oplus 1$), yields the exact algebraic identity
$$
\mathrm{rc}\big(w(m)\big) = w\big(T(m) \oplus c\big) \qquad \forall m \in \mathbb{F}_2^7.
$$
Because every vector in $\mathrm{Im}(I + T)$ has bit $6$ equal to $0$, $(I + T)(m) = c$ has **no solution** in $\mathbb{F}_2^7$; hence every parent codeword has zero self-RC fixed points and self-RC distance $\operatorname{wt}_4(m \oplus T(m) \oplus c) \ge 10$ automatically.

### 2. Compact 8-plane core specification + exact 45th RC pair
Expanded coordinate columns (`g_col`, `t_col`) and bit offsets (`og`, `ot`) from the 8 generator planes `PG_HALF_AND_MID = (70, 110, 14, 122, 24, 50, 97, 60)` and `PT_HALF_AND_MID = (33, 34, 57, 37, 66, 120, 16, 64)`:
```text
g_col = [70, 110, 14, 122, 24,  50, 97, 60, 82,  49, 36, 117, 13, 93, 73]
t_col = [33,  34, 57,  37, 66, 120, 16, 64, 32, 116, 65,  26, 54, 17, 18]
og    = [ 0,   0,  0,   0,  1,   0,  1,  1,  0,   0,  1,   1,  0,  1,  1]  (0x6cd0)
ot    = [ 0,   0,  0,   0,  0,   0,  0,  0,  1,   0,  0,   1,  1,  1,  1]  (0x7900)
```

Every structural invariant below is directly certified from first principles in `run.py`:
- **Zero total GC column sum**: $\bigoplus_{i=0}^{14} g_i = 0$ with $\operatorname{wt}_2(\mathrm{og}) = 7 \equiv 1 \pmod 2$, locking **all $128$ parent codewords to odd GC weight**.
- **Rank-6 GC projection with symmetric weight-11 pure-low kernel**: $\dim(W_g) = 6$ ($64$ distinct GC masks) with 1-dimensional symmetric pure-low kernel $K_t = \langle (0, \texttt{0x75d7}) \rangle$ (message $m = 124$, symmetric 11-bit support $\{0, 1, 2, 4, 6, 7, 8, 10, 12, 13, 14\}$), concentrating **$88 / 128 = 68.75\%$** of the parent code at GC weight $7$ ($3.5\times$ the binomial layer density $\binom{15}{7} / 2^{15} = 19.64\%$):
  $$
  \text{GC } 1: 2,\quad \text{GC } 5: 10,\quad \text{GC } 7: 88,\quad \text{GC } 9: 14,\quad \text{GC } 11: 8,\quad \text{GC } 13: 6.
  $$
- **Parent $(15, 2^7, 10)_4$ weight enumerator** ($128$ codewords, exact $d_{\min} = 10$):
  $$
  A_0 = 1,\; A_{10} = 53,\; A_{11} = 18,\; A_{12} = 31,\; A_{13} = 12,\; A_{14} = 11,\; A_{15} = 2.
  $$
- **Exact universe-scanned augmentation ($44 \to 45$ RC pairs)**: All $88$ GC-weight-7 additive words partition cleanly into $44$ canonical RC pairs (`self_rc_excluded_count = 0`). An exhaustive scan across all $105{,}431{,}040$ RC pairs ($210{,}862{,}080$ words) of $S(15, 7)$ found exactly $2$ compatible outside RC pairs (mutually conflicting); adjoining the canonical pair `(5812, 1970)` = `{ATCAGGAGTGGACAA, TTGTCCACTCCTGAT}` ($d_H(w, \mathrm{rc}(w)) = 13$) yields **$45$ canonical RC pairs ($90$ words)**.
- **Exhaustive maximality and 1-/2-exchange optimality**: An independent C++20 exhaustive scan across all $105{,}431{,}040$ RC pairs ($83{,}053{,}440$ with self-RC distance $\ge 10$) of $S(15, 7)$ confirmed **`0` outside RC pairs with `0` conflicts, `8` with `1` conflict (`0` 1-for-2 exchanges), and `44` with `2` conflicts (`0` 2-for-3 exchanges)**, certifying that the 45-pair code is maximal under inclusion, 1-exchange-optimal, and 2-exchange-optimal.

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{90}{2} = 4{,}005$ unordered pairs in $C \cup \mathrm{rc}(C)$, all $45$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{45}{2} = 990$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{45}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–9 | 0 | 0 | 0 | 0 |
| 10 | 0 | 463 | 384 | 1,694 |
| 11 | 23 | 136 | 157 | 609 |
| 12 | 0 | 205 | 254 | 918 |
| 13 | 22 | 78 | 94 | 366 |
| 14 | 0 | 88 | 80 | 336 |
| 15 | 0 | 20 | 21 | 82 |
| **Total** | **45** | **990** | **990** | **4,005** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`):
- $45$ sorted canonical representatives: `f07ab9f7a1224c27fec3a3418d646934a3b36260c83ce5bbac8f53a746a4014d`
- $90$ sorted words of $C \cup \mathrm{rc}(C)$: `16ed0ee080463b52b82f19f46778cd6f1fbe3277b477a1893fbf5f0e37054a0a`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(15, 10, 7) \le 178$

1. **Disjoint-union RC halving**: Any reverse-complement constant-GC DNA code $C$ of size $K$ at $(15, 10, 7)$ has $d_H(x, \mathrm{rc}(x)) \ge 10 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $C' = C \cup \mathrm{rc}(C)$ is an ordinary constant-GC code in $S(15, 7)$ of size $2K$ and minimum Hamming distance $\ge 10$. Thus $2\, A_4^{\mathrm{GC,RC}}(15, 10, 7) \le A_4^{\mathrm{GC}}(15, 10, 7)$.
2. **Exact pure-integer PSD + occupancy dual refutation on $S(15, 7)$ at $d = 10$**: On the constant-GC association scheme $S(15, 7)$, every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r \in \{0, \dots, 7\}$ counts GC-to-AT switches, $j \in \{0, \dots, u\}$ counts mismatches on the $u = 7 - r$ shared GC positions, and $t \in \{0, \dots, v\}$ counts mismatches on the $v = 8 - r$ shared AT positions, with $d_H(x, y) = 2r + j + t$. For any code $C' \subseteq S(15, 7)$ of size $m$ and minimum distance $\ge 10$:
   - **Association-scheme PSD kernels**: For each $(a, b, \ell) \neq (0, 0, 0)$ with $0 \le a \le 7$, $0 \le b \le 8$, and $0 \le \ell \le \min(7 - a, 8 - b)$,
     $$
     K^{\mathrm{PSD}}_{a,b,\ell}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}\;
     K_a^{(u)}(j)\, K_b^{(v)}(t)\,
     \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i}\, (v - b)_{\ell - i}\, (r)_i^2
     $$
     satisfies $\sum_{x, y \in C'} K^{\mathrm{PSD}}_{a,b,\ell}(x, y) \ge 0$ (an explicit Gram matrix inner product over signed $\ell$-tuples of disjoint oriented coordinate pairs).
   - **Occupancy-cell discrete convexity**: For each cell signature $(a, b, c, d)$ fixing $a$ exact GC letters, $b$ exact AT letters, $c$ additional shared GC positions, and $d$ additional shared AT positions,
     $$
     K^{\mathrm{cell}}_{a,b,c,d}(r, j, t) =
     \mathbf{1}_{a \le u,\; b \le v}
     \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}
     $$
     satisfies $\sum_{x, y \in C'} K^{\mathrm{cell}}_{a,b,c,d}(x, y) = \sum_\gamma n_\gamma^2 \ge H_{a,b,c,d}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$, where $N_{\mathrm{cell}} = \binom{15}{a}\binom{15-a}{b}\binom{15-a-b}{c}\binom{15-a-b-c}{d} 2^{a+b}$ and $m \binom{7}{a}\binom{8}{b}\binom{7-a}{c}\binom{8-b}{d} = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$).

Combining **$16$ positive integer PSD weights** (`PSD_TERMS`, max weight $73{,}478{,}378$) and **$3$ positive integer occupancy-cell weights** (`CELL_TERMS`: `(0, 3, 0, 0)` with weight $231{,}854{,}994$, `(2, 1, 0, 0)` with weight $56{,}079{,}817$, and `(3, 0, 0, 0)` with weight $231{,}854{,}994$), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision integer arithmetic over all **$120$ admissible triples** $(r, j, t)$ with $2r + j + t \ge 10$, and additionally verifies PSD nonnegativity ($2{,}520{,}873{,}305{,}240 \ge 0$) and occupancy convexity ($5{,}047{,}488{,}122{,}180 \ge 3{,}867{,}083{,}679{,}900$) empirically on our $90$-word closure $C \cup \mathrm{rc}(C)$. For $m = 358$:
- Diagonal value $S_0 = F(0, 0, 0) = 70{,}560{,}022{,}596$
- Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 10} F(r, j, t) = 230{,}677{,}132$ (attained at $(r, j, t) = (0, 7, 7)$)
- Guaranteed integer occupancy floor $H = 54{,}750{,}289{,}758{,}780$
- Upper cap $\mathrm{cap} = m S_0 + m(m - 1) U = 54{,}742{,}409{,}621{,}760$
- Exact positive contradiction gap:
  $$
  H - \mathrm{cap} = 7{,}880{,}137{,}020 > 0.
  $$

Hence no code of size $m = 358$ (and therefore no code of size $\ge 358$) exists in $S(15, 7)$ at $d = 10$, certifying $A_4^{\mathrm{GC}}(15, 10, 7) \le 357$ and $A_4^{\mathrm{GC,RC}}(15, 10, 7) \le \lfloor 357 / 2 \rfloor = 178$.

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`, `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $45$ sorted canonical 15-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus all distance histograms and the exact upper-bound dual proof. Line 2 matches `claim.json` byte-for-byte.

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
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC_RC", 15, 10, 7)
assert len(reps) == rec["lower_bound"] == 45
assert all(len(w) == 15 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 7 and w < rc(w) for w in reps)
assert all(reps[i] < reps[i + 1] for i in range(len(reps) - 1))
assert hashlib.sha256(("\n".join(reps) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
full = sorted(reps + [rc(w) for w in reps])
assert len(set(full)) == 90
assert hashlib.sha256(("\n".join(full) + "\n").encode("ascii")).hexdigest() == lb["full_90_sorted_sha256"]
assert min(sum(a != b for a, b in zip(w, rc(w))) for w in reps) == 11
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(90) for j in range(i + 1, 90)) == 10
assert claim == {"interval": ["45", "178"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`0.6110 s` / `0.4122 s`** (in-container Python 3.12 `getrusage`: **`0.0693 s`** wall, `0.0430 s` user, `0.0042 s` sys), stdout **`3,238 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,408 KiB` (`17.00 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float`/`ctypes`/`eval`/`exec` references, `0` warnings (`-W error`), imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_15_10_7_rc.cpp`)**: parsed ONLY Docker Run 1 stdout line 1 (`words`), verified all `45` strictly sorted distinct 15-char `{A, C, G, T}` representatives with exact GC weight `7` and `w < rc(w)`, reconstructed all `90` words of $C \cup \mathrm{rc}(C)$, brute-forced all `45` self-RC distances and all `4,005` unordered pairs character-by-character (`min_full = 10`, `min_self = 11`, matching `self_rc`, `rep_rep`, `rep_rc_other`, and `full` histograms and `shasum -a 256` digests bit-for-bit), and exhaustively scanned all `105,431,040` RC pairs of $S(15, 7)$ (`k0 = 0`, `k1 = 8`, `k2 = 44`, `1-for-2 = 0`, `2-for-3 = 0`).
- **Independent polynomial-Krawtchouk + Gram-matrix PSD exact-integer UB audit (`audit_ub_15_10_7.py`)**: parsed ONLY `PSD_TERMS` and `CELL_TERMS` from `run.py` AST plus Docker Run 1 stdout line 1, verified the explicit signed-pair Gram-matrix PSD identity across all `40` `(a, b, ell)` modes on $S(7, 3)$, evaluated $K_a^{(u)}(j)$ via explicit polynomial multiplication $[z^a](1 - z)^j (1 + z)^{u - j}$ and contrast via factorial-binomial Hahn form, matching `checked_triples = 120`, `max_off_state = [0, 7, 7]`, `diag`, `max_off`, `cap`, `floor`, `gap = 7,880,137,020 > 0`, $A_4^{\mathrm{GC}}(15, 10, 7) \le 357$, and $\lfloor 357 / 2 \rfloor = 178$ bit-for-bit.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification conventions established across:
- **Prior Left to Solve Biology PRs**: `#916 (mrcoven94-152, A_4^{GC,RC}(15, 9, 7))`, `#900 (mrcoven94-151, A_4^{GC,RC}(20, 13, 10))`, `#894 (mrcoven94-150, A_4^{GC,RC}(20, 14, 10))`, `#890 (mrcoven94-149)`, `#880 (mrcoven94-148)`, `#878 (mrcoven94-147)`, `#872 (mrcoven94-146)`, `#871 (mrcoven94-145)`, `#869 (mrcoven94-144)`, `#862 (mrcoven94-143)`, `#860 (mrcoven94-142)`, `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`, `#852 (mrcoven94-139)`, `#849 (mrcoven94-138)`, `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830`, `#829 (mrcoven94-126)`, `#803 (mrcoven94-106, A_4^{GC,RC}(15, 7, 7))`, `#799 (mrcoven94-102)`, `#796 (mrcoven94-100)`, `#791 (mrcoven94-97, A_4^GC(15, 3, 7))`, `#785 (mrcoven94-93, A_4^GC(15, 5, 7))`, `#776 (mrcoven94-86, A_4^GC(15, 10, 7))`, `#770 (mrcoven94-82, A_4^GC(15, 9, 7))`, `#750 (mrcoven94-67, A_4^GC(15, 6, 7))`, `#738 (mrcoven94-57, A_4^{GC,RC}(15, 8, 7))`, `#727 (mrcoven94-50, A_4^{GC,RC}(15, 4, 7))`, `#720 (mrcoven94-46, A_4^{GC,RC}(15, 6, 7))`, `#705 (mrcoven94-36, A_4^{GC,RC}(15, 3, 7))`, `#702 (mrcoven94-34, A_4^{GC,RC}(15, 5, 7))`, `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#480 (faisven22-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes* (June 23, 2010 update, second table: $A_4^{\mathrm{GC,RC}}(15, 10, 7) \ge 37$; first table: $A_4^{\mathrm{GC}}(15, 10, 7) \ge 124$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075 (Table 8: $A_4^{\mathrm{GC,RC}}(15, 10, 7) \ge 37$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, Table XII (`37` at RC $(15, 10, 7)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, single length-15 record `GCRC_n15_d8`).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`codetables.de`).
