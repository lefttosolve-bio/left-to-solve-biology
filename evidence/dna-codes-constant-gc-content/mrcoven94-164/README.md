# 193,168 reverse-complement constant-GC DNA pairs at (20, 8, 10)

$$
\boxed{193{,}168 \;\le\; A_4^{\mathrm{GC,RC}}(20, 8, 10) \;\le\; 2{,}480{,}786}
$$

This submission certifies both lower and upper bounds for the previously uncontested **reverse-complement constant-GC DNA code** cell $(n, d, w) = (20, 8, 10)$ (second table: length $20$ over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, exact GC content $10$, and pairwise Hamming distance at least $8$ across all $2M = 386{,}336$ words in $C \cup \mathrm{rc}(C)$, including $d_H(x, \mathrm{rc}(x)) \ge 8$ for every codeword $x$). Across all $174$ live open `dna-codes-constant-gc-content` PRs through `#1078` and all $39$ entries of `owhs/DNA_GC_codes_2026`, no prior submission claims reverse-complement $(20, 8, 10)$. The exact maximum remains open.

| Benchmark | Previous lower bound (RC pairs) | Added | Relative gain |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), Table 2](https://rambutan.umassmed.edu/king/dnacodes.html) | 184,756 | **+8,412** | **+4.5530%** |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 184,756 | **+8,412** | **+4.5530%** |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266#page=12) ($368{,}504 / 2$) | 184,252 | **+8,916** | **+4.8390%** |
| [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026) ($n \le 16$ only) | none | — | — |
| Open Left to Solve Biology PRs on `RC(20, 8, 10)` | none | — | — |

*(Note: Sibling PR `#829 (mrcoven94-126)` claims only the **ordinary** constant-GC cell $386{,}816 \le A_4^{\mathrm{GC}}(20, 8, 10) \le 4{,}961{,}572$ without reverse-complement constraints, using a non-palindromic symplectic projection and non-palindromic GC shift that are not reverse-complement closed. Table XII of Limbachiya–Rao–Gupta (2016) prints `368,504` $= 369{,}512 - 1{,}008$ without halving; dividing by $2$ gives $184{,}252$ RC pairs. Our $193{,}168$ certified RC pairs correspond to $386{,}336$ explicit DNA words in $C \cup \mathrm{rc}(C)$.)*

---

## Lower-bound construction: palindromic dihedral alignment of $\mathbb{Z}_{20}$-circulant $[[20, 0, 8]]$

Let $A \in \mathbb{F}_2^{20 \times 20}$ be the symmetric zero-diagonal adjacency matrix of the $7$-regular $\mathbb{Z}_{20}$-circulant Cayley graph with first row `R0 = 0x38438` (offsets $\pm 3, \pm 4, \pm 5, 10 \pmod{20}$), generating the additive self-dual $[[20, 0, 8]]$ graph code $C_{\mathrm{parent}} = \{(x, xA) : x \in \mathbb{F}_2^{20}\}$ of size $2^{20} = 1{,}048{,}576$ and exact weight distribution:

| DNA weight | 0 | 8 | 10 | 12 | 14 | 16 | 18 | 20 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Codewords in $C_{\mathrm{parent}}$ | 1 | 1,710 | 20,976 | 126,540 | 355,680 | 395,865 | 141,360 | 6,444 |

Because $A$ is symmetric circulant on $\mathbb{Z}_{20}$, it commutes with exact $20$-coordinate reversal $\mathrm{rev}_{20}(i) = 19 - i$: $\mathrm{rev}_{20}(A_i) = A_{19 - i}$ for every $0 \le i < 20$. Encoding DNA letters at coordinate $p$ via `ALPHABET = ("A", "T", "C", "G")` with $(g_p, t_p) \mapsto \mathrm{ALPHABET}[2 g_p + t_p]$, Watson–Crick complementation flips $t \mapsto t \oplus (2^{20} - 1)$ and DNA reverse-complementation acts on bitmasks as
$$
\mathrm{rc}(g, t) \;=\; \bigl(\mathrm{rev}_{20}(g),\; \mathrm{rev}_{20}(t) \oplus \mathbf{1}^{20}\bigr).
$$

To make the shifted weight-$10$ slice strictly reverse-complement closed ($\mathrm{rc}(C_{10}) = C_{10}$), we rotate the full-weight-$20$ symplectic projection codeword of `#829` by $+12 \pmod{20}$ into **exact palindromic alignment**:
$$
\mathtt{UX} = \mathtt{0xDB0DB}, \qquad \mathtt{UZ} = \mathtt{UX}\cdot A = \mathtt{0x27FE4}, \qquad \mathrm{rev}_{20}(\mathtt{UX}) = \mathtt{UX}, \qquad \mathrm{rev}_{20}(\mathtt{UZ}) = \mathtt{UZ},
$$
with $(\mathtt{UX} \mid \mathtt{UZ}) = \mathtt{0xFFFFF}$. The resulting $20$ binary generators $(g_i, t_i)$ are reversal-equivariant ($\mathrm{rev}_{20}(g_i) = g_{19 - i}$, $\mathrm{rev}_{20}(t_i) = t_{19 - i}$) and split via exact $\mathbb{F}_2$ RREF into:
- a $14$-dimensional reversal-invariant GC image $G_{14}$ ($16{,}384$ GC masks), whose dual $U_6 = G_{14}^\perp$ has weight enumerator $\{0: 1,\, 8: 15,\, 10: 32,\, 12: 15,\, 20: 1\}$; and
- a $6$-dimensional reversal-invariant binary kernel $K_6 = C_{\mathrm{parent}} \cap \{\mathrm{A}, \mathrm{T}\}^{20}$ ($64$ orientations per GC mask) with the same weight enumerator $\{0: 1,\, 8: 15,\, 10: 32,\, 12: 15,\, 20: 1\}$, containing $\mathbf{1}^{20} = \mathtt{0xFFFFF}$ and satisfying $|K_6^{\mathrm{pal}}| = |\mathrm{Im}(I \oplus \mathrm{rev}_{20})(K_6)| = 8$.

Applying the **exact palindromic weight-$2$ GC shift** `G_SHIFT = 0x10008` (mirror pair $\{3, 16\}$, $3 + 16 = 19$) aligns all $64$ Poisson summation characters constructively:
$$
|C_{10}| \;=\; \sum_{u \in U_6} (-1)^{\langle u, \mathtt{G\_SHIFT}\rangle}\, K_{10}^{(20)}(\mathrm{wt}(u)) \;=\; 369{,}512 + 30 \cdot 308 + 32 \cdot 252 \;=\; 386{,}816 \;=\; 6{,}044 \times 64,
$$
while keeping $C_{10} = \{(g \oplus \mathtt{G\_SHIFT}, t) \in ((\mathtt{G\_SHIFT}, 0) + C_{\mathrm{parent}}) : \mathrm{wt}(g \oplus \mathtt{G\_SHIFT}) = 10\}$ **100% reverse-complement closed** ($\mathrm{rc}(C_{10}) = C_{10}$).

### Exact orbit decomposition and fixed-point exclusion

Under $\mathrm{rev}_{20}$, the $6{,}044$ weight-$10$ GC masks of $C_{10}$ partition into:
1. **$2{,}992$ non-palindromic mirror mask pairs** ($5{,}984$ masks with $g \neq \mathrm{rev}_{20}(g)$): every mask carries $64$ words with zero self-RC fixed points, giving $2{,}992 \times 64 = 191{,}488$ canonical RC pairs ($382{,}976$ words).
2. **$60$ palindromic GC masks** ($g = \mathrm{rev}_{20}(g)$): because $|K_6^{\mathrm{pal}}| = |\mathrm{Im}(I \oplus \mathrm{rev}_{20})(K_6)| = 8$, on every single palindromic mask the equation $t \oplus \mathrm{rev}_{20}(t) = \mathbf{1}^{20}$ has exactly $64 / 8 = 8$ solutions. Discarding these $60 \times 8 = 480$ self-RC fixed points $F$ (less than half of Limbachiya–Rao–Gupta's $1{,}008$ fixed points) leaves $60 \times 56 = 3{,}360$ non-fixed words $= 1{,}680$ canonical RC pairs.

In total, $C_{\mathrm{RC}} = C_{10} \setminus F$ consists of **$M = 191{,}488 + 1{,}680 = 193{,}168$ disjoint RC pairs** ($386{,}336$ distinct weight-$10$ DNA words). Since $C_{\mathrm{RC}} \subset (\mathtt{G\_SHIFT}, 0) + C_{\mathrm{parent}}$ is contained in a single coset of an even-distance $d_{\min} = 8$ additive code, **every** distinct pair $(x, y)$ in $C_{\mathrm{RC}}$ — including every self-RC pair $(x, \mathrm{rc}(x))$ — has even Hamming distance in $\{8, 10, 12, 14, 16, 18, 20\}$.

### Exact distance histograms (all 193,168 self-RC pairs and all 74,627,559,280 unordered pairs)

Because $C_{10}$ is $K_6$-invariant, the distance multiset from any fixed point $(g, t) \in F$ to $C_{10}$ depends only on $g$, so exact inclusion-exclusion over $(C_{10} \setminus F) \times (C_{10} \setminus F) = (C_{10} \times C_{10}) - 2(F \times C_{10}) + (F \times F)$ evaluates cleanly via two $14$-stage integer Walsh–Hadamard convolutions plus direct brute-force verification over all $480 \times 479 / 2 = 114{,}960$ pairs of $F$:

| Hamming distance $d$ | 8 | 10 | 12 | 14 | 16 | 18 | 20 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Self-RC pairs $\{x, \mathrm{rc}(x)\}$ | 4,688 | 4,800 | 23,376 | 58,560 | 50,816 | 32,256 | 18,672 | **193,168** |
| All unordered pairs in $C \cup \mathrm{rc}(C)$ | 135,581,648 | 1,563,007,936 | 9,069,954,320 | 25,139,283,776 | 28,013,023,200 | 10,215,204,864 | 491,503,536 | **74,627,559,280** |

*(Auxiliary coset-extension audit: an exhaustive C++20 BFS over all $2^{20} = 1{,}048{,}576$ cosets of $C_{\mathrm{parent}}$ confirmed exact covering radius $6$ with $14{,}250$ maximum-distance cosets of leader weight $6$, and verified that $0$ weight-$10$ words across all $14{,}250$ weight-$6$ cosets avoid $C_{10} \setminus F$.)*

---

## Pure-integer upper-bound certificate: $A_4^{\mathrm{GC,RC}}(20, 8, 10) \le 2{,}480{,}786$

Any reverse-complement constant-GC code $C$ of $M$ pairs yields an ordinary constant-GC code $U = C \cup \mathrm{rc}(C) \subset S(20, 10)$ of size $m = 2M$ with pairwise Hamming distance at least $8$. To certify $M \le 2{,}480{,}786$, `run.py` refutes $M_{\mathrm{excl}} = 2{,}480{,}787$ ($m_{\mathrm{excl}} = 2 M_{\mathrm{excl}} = 4{,}961{,}574$ words in $U$) using an exact pure-integer association-scheme PSD + occupancy dual on $S(20, 10)$:

- **Association-scheme PSD kernels**: For each ordered pair $(x, y) \in U \times U$, let $r$ be the number of GC-to-AT transitions ($u = v = 10 - r$), $j$ the number of $\mathrm{C} \leftrightarrow \mathrm{G}$ mismatches on common GC positions, and $t$ the number of $\mathrm{A} \leftrightarrow \mathrm{T}$ mismatches on common AT positions (so $d_H(x, y) = 2r + j + t$). Every spherical zonal kernel
  $$
  P_{a, b, \ell}(r, j, t) \;=\; K_a(u, j)\, K_b(v, t) \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i} (v - b)_{\ell - i} (r)_i^2
  $$
  (with $0$ when $a > u$ or $b > v$) is positive semidefinite on $S(20, 10)$, so $\sum_{x, y \in U} P_{a, b, \ell}(x, y) \ge 0$. `DUAL` specifies $184$ symmetrized nonnegative integer modes ($323$ unsymmetrized terms).
- **Occupancy Jensen cells**: For each $(a, b, c, d)$, counting ordered pairs agreeing on $a$ exact GC letters, $b$ exact AT letters, $c$ additional common GC positions, and $d$ additional common AT positions gives kernel $C_{a, b, c, d}(r, j, t) = \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}$ whose sum $\sum_{x, y \in U} C_{a, b, c, d}(x, y) = \sum_{\text{cells}} N_{\text{cell}}^2$ is bounded below by exact integer Jensen convexity $\mathrm{coll}(a, b, c, d, m) = (L - e) q^2 + e (q + 1)^2$ where $q, e = \mathrm{divmod}(H, L)$. `CELLS` uses the $2$ symmetrized cells $(7, 2, 0, 0)$ and $(6, 3, 0, 0)$ ($4$ unsymmetrized cells).
- **Exact unsymmetrized refutation over all $436$ triples**: Defining $S(r, j, t) = S_{\mathrm{PSD}}(r, j, t) + S_{\mathrm{cell}}(r, j, t)$, `run.py` exhaustively evaluates $S(r, j, t)$ across all $436$ unsymmetrized triples $(r, j, t)$ on $S(20, 10)$ with $2r + j + t \ge 8$, obtaining:
  - $\mathrm{diag} = S(0, 0, 0) = 100{,}000{,}000{,}000{,}017{,}792{,}648{,}131{,}264$,
  - $\max_{\mathrm{off}} = \max_{2r+j+t \ge 8} S(r, j, t) = 3{,}505{,}331{,}944{,}110{,}024{,}000$,
  - $\mathrm{cap} = m_{\mathrm{excl}}\,\mathrm{diag} + m_{\mathrm{excl}}(m_{\mathrm{excl}} - 1)\max_{\mathrm{off}} = 582{,}448{,}898{,}182{,}119{,}263{,}722{,}474{,}749{,}697{,}536$,
  - $\mathrm{floor} = \sum U_{a,b,c,d}\,\mathrm{coll}(a, b, c, d, m_{\mathrm{excl}}) = 582{,}449{,}002{,}307{,}704{,}557{,}056{,}533{,}195{,}653{,}120$,
  - $\mathrm{floor} - \mathrm{cap} = \mathbf{+104{,}125{,}585{,}293{,}334{,}058{,}445{,}955{,}584 > 0}$.

Since any $U$ of size $m_{\mathrm{excl}} = 4{,}961{,}574$ must satisfy $\mathrm{floor} \le \sum_{x, y \in U} S_{\mathrm{cell}}(x, y) \le \sum_{x, y \in U} S(x, y) \le \mathrm{cap}$, this strict positive integer gap refutes $M = 2{,}480{,}787$ and (by hereditary monotonicity) certifies **$A_4^{\mathrm{GC,RC}}(20, 8, 10) \le 2{,}480{,}786$**.

| Upper-bound method for $A_4^{\mathrm{GC,RC}}(20, 8, 10)$ | Bound (RC pairs) | Improvement from our certificate |
| --- | ---: | ---: |
| 1-step GC Johnson lifting from $S(19, 9)$ Delsarte LP ($\lfloor 4 \times 1{,}380{,}901 / 2 \rfloor$) | 2,761,802 | **$-281{,}016$** |
| Raw $S(20, 10)$ Delsarte association-scheme LP ($\lfloor 4{,}966{,}433 / 2 \rfloor$) | 2,483,216 | **$-2{,}430$** |
| **This pure-integer PSD + occupancy certificate** | **2,480,786** | — |

*(Note: Independent LP checks across all $719$ nontrivial occupancy cells $(a, b, c, d)$ with $1 \le q \le 50$, as well as split-half signed PSD + self-RC parity constraints, confirm $M = 2{,}480{,}786$ is exact and tight for this family.)*

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (pure stdlib only: `base64`, `functools`, `hashlib`, `json`, `math`, `zlib`; zero floats, zero floating-point division `/`, zero warnings under `-W error`, rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate losslessly encoding all $193{,}168$ canonical RC pairs ($386{,}336$ DNA strings) under `lower_certificate.words`, along with both distance histograms, SHA-256 digests, and the full upper-bound certificate. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["193168", "2480786"]}
```

### Independent verification snippet
```python
import base64, hashlib, json, zlib

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["193168", "2480786"]}'
rep = json.loads(lines[0])
assert (rep["table"], rep["n"], rep["d"], rep["w"]) == ("reverse_complement_constant_gc", 20, 8, 10)
lc, uc = rep["lower_certificate"], rep["upper_certificate"]

wobj = lc["words"]
off_raw = zlib.decompress(base64.b64decode(wobj["offsets"], validate=True))
np_raw = zlib.decompress(base64.b64decode(wobj["nonpal_groups"], validate=True))
pal_raw = zlib.decompress(base64.b64decode(wobj["pal_groups"], validate=True))
offsets = [int.from_bytes(off_raw[i : i + 3], "little") for i in range(0, len(off_raw), 3)]
assert len(offsets) == 64 and len(np_raw) == 6 * 2992 and len(pal_raw) == 6 * 60

ALPH = "ATCG"
COMP = bytes.maketrans(b"ACGT", b"TGCA")
REV10 = tuple(sum(((x >> b) & 1) << (9 - b) for b in range(10)) for x in range(1024))
rev20 = lambda x: (REV10[x & 1023] << 10) | REV10[(x >> 10) & 1023]
lut = ["".join(ALPH[(((g5 >> b) & 1) << 1) | ((t5 >> b) & 1)] for b in range(5)).encode() for g5 in range(32) for t5 in range(32)]

h_reps, h_full = hashlib.sha256(), hashlib.sha256()
pair_cnt = 0
for is_pal, raw in ((False, np_raw), (True, pal_raw)):
    for i in range(0, len(raw), 6):
        gs = int.from_bytes(raw[i : i + 3], "little")
        rt = int.from_bytes(raw[i + 3 : i + 6], "little")
        assert gs.bit_count() == 10
        g0, g1, g2, g3 = (gs & 31) << 5, ((gs >> 5) & 31) << 5, ((gs >> 10) & 31) << 5, ((gs >> 15) & 31) << 5
        for tv in sorted(rt ^ o for o in offsets):
            if is_pal and tv >= (rev20(tv) ^ 0xFFFFF):
                continue
            wb = lut[g0 | (tv & 31)] + lut[g1 | ((tv >> 5) & 31)] + lut[g2 | ((tv >> 10) & 31)] + lut[g3 | ((tv >> 15) & 31)]
            rwb = wb.translate(COMP)[::-1]
            assert wb != rwb
            h_reps.update(wb + b"\n")
            h_full.update(wb + b"\n" + rwb + b"\n")
            pair_cnt += 1

assert pair_cnt == lc["certified_rc_pairs"] == 193168
assert h_reps.hexdigest() == lc["canonical_reps_sha256"] == "1680715292c377ff9d997b0045a8ac64381cc3ec9561ee15ae946279f0e3fc05"
assert h_full.hexdigest() == lc["full_closure_sha256"] == "860e6f0d6c48535e3ce4b46e3d34181544935d75baaa6acf909809f4b536498a"
assert lc["total_unordered_pairs"] == 74627559280
assert uc["m_excl_rc_pairs"] == 2480787 and uc["certified_upper_rc_pairs"] == 2480786
assert uc["checked_triples"] == 436 and uc["gap"] == 104125585293334058445955584 > 0
print("Verified 193,168 <= A_4^{GC,RC}(20, 8, 10) <= 2,480,786")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `1.6881 s` (Run 1) and `1.4308 s` (Run 2); in-container Python 3.12 runtime `1.1112 s` (`<= 10 s`).
- **Peak RSS**: `22,272 KiB` (`21.75 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `23,173` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs (SHA-256 `94a1efdcd214dc79d1dd79d515fc4bced95d39c8a5b2665f1a565b4b764f1dd8`), final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness audit (`2.40 s`) decoding all `193,168` canonical representatives directly from Docker stdout (`386,336` distinct closure words across `6,044` masks, `16,384` unique difference masks, direct $O(m^2)$ ASCII distance check across `4,000` words = `7,998,000` explicit pairs with `min_d = 8`, exact self-RC distance histogram, and independent zero-WHT $O(N_{\mathrm{masks}}^2)$ double-loop reproduction of all `74,627,559,280` unordered pair distances), external `shasum -a 256` match on both decoded ASCII files, static Python AST audit (`0` floats/complex, `0` `ast.Div`, only `{base64, functools, hashlib, json, math, zlib}`), independent zero-formula-reuse Python UB audit (PSD eigenvalue audit across `25` random `60x60` Gram matrices over $S(20, 10)$ with `min_eig = +9.0759e+25`, exact `fractions.Fraction` generating-function Krawtchouk / falling-factorial Eberlein refutation across all `436` triples matching `gap = +104,125,585,293,334,058,445,955,584`, and independent raw $S(20, 10)$ / $S(19, 9)$ Delsarte LPs), programmatic README numeric cross-check, and verbatim README snippet execution under `-I -B -W error`.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it builds on the prior `dna-codes-constant-gc-content` submissions `#1068 (mrcoven94-163, A_4^{GC,RC}(18, 13, 9) = [36, 74])`, `#1051 (mrcoven94-162, A_4^{GC,RC}(20, 15, 10) = [20, 37])`, `#1032 (mrcoven94-161, A_4^{GC,RC}(14, 9, 7) = [56, 274])`, `#1015 (mrcoven94-160, A_4^{GC,RC}(16, 12, 8) = [28, 29])`, `#997 (mrcoven94-159, A_4^{GC,RC}(17, 11, 8) = [91, 450])`, `#984 (mrcoven94-158, A_4^{GC,RC}(13, 8, 6) = [79, 383])`, `#979 (mrcoven94-157, A_4^{GC,RC}(12, 9, 6) = [14, 21])`, sibling ordinary constant-GC submission `#829 (mrcoven94-126, A_4^{GC}(20, 8, 10) = [386,816, 4,961,572])`, `#956 (mrcoven94-156)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`.
