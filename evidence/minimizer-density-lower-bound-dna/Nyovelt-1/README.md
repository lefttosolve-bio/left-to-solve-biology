# Exact optimal DNA forward sampling scheme for $(w, k) = (9, 10)$

For the [DNA minimizer density problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna) over the four-letter DNA alphabet $\Sigma = \{A, C, G, T\}$ ($\sigma = 4$) with window size $w = 9$ and $k$-mer length $k = 10$ (prime context length $p = w + k = 19$), `run.py` constructs and independently verifies an explicit $(9, 10)$-forward sampling scheme $f : \Sigma^{18} \to \{0, \dots, 8\}$ that charges exactly **43,401,774,784 of 274,877,906,944** contexts.

Its exact density is

$$
d(f) = \frac{43{,}401{,}774{,}784}{4^{19}} = \frac{678{,}152{,}731}{4{,}294{,}967{,}296} \approx 0.15789473688,
$$

attaining the exact necklace lower bound $g_4(9, 10) = 4^{-19}\bigl(4 + 3(4^{19} - 4)/19\bigr)$ of [Kille et al. (2024)](https://doi.org/10.1093/bioinformatics/btae736) and certifying a new prime context length $w + k = 19$ beyond the prior $w + k = 17$ schemes in `#407` (`bjquinn-1`, $(8, 9)$) and `#423` (`mrcoven94-1`, $(4, 13)$).

## The sampling rule

Given an 18-letter DNA window $u \in \{A, C, G, T\}^{18}$ ordered by $A < C < G < T$, form its 18-bit least-letter indicator mask $M(u) \in \{1, \dots, 2^{18} - 1\}$ by placing a `1` at every position equal to $\min(u)$ and `0` elsewhere (most significant bit at index `0`). The scheme returns `TABLE[M(u)]` in $\{0, \dots, 8\}$ as the zero-based starting offset of the sampled 10-mer.

The lookup table has $2^{18} = 262{,}144$ unsigned bytes in `{0, ..., 8}` (stored inside `run.py` via LZMA + Base85, 15,635 bytes; SHA-256 of decompressed bytes: `8d8c5e4bd105e1b6a527b3ba4a7b3937e15ad0fe2bfd09f486d11a1e2a767c2f`). In particular, `TABLE[1 << 17] = 0` (unique least letter at index 0) and `TABLE[1] = 8` (unique least letter at index 17). Entry `0` is used only in the auxiliary binary verification.

## Proof of forwardness and exact optimality

For any 19-letter context $x$ with 18-letter prefix $u$ and suffix $v$, the absolute sampled position shifts by $J(x) = 1 + f(v) - f(u)$. A scheme is forward iff $J(x) \ge 0$ for all $x$, and $x$ is charged iff $J(x) > 0$.

1. **Necklace lower bound.** Since $p = 19$ is prime, every nonconstant rotation class of length 19 has 19 distinct contexts. Around each class, the offset differences telescope so $\sum J(x) = 19$. Because $J(x) \le w = 9$, at least $\lceil 19 / 9 \rceil = 3$ contexts per nonconstant class must be charged, while each of the $q$ constant contexts has $J = 1$. Hence any $q$-ary $(9, 10)$-forward scheme has at least $q + 3(q^{19} - q)/19$ charged contexts.
2. **Exact binary certificate (`check_binary`).** Applied directly to all $2^{19} = 524{,}288$ binary 19-contexts, `run.py` verifies $J(x) \ge 0$ everywhere, exact total binary charges $2 + 3 \cdot 27{,}594 = 82{,}784$, and independently traverses all $27{,}594$ nonconstant binary 19-rotation classes to verify that every class has jump sum 19 and **exact charge count 3**.
3. **Lifting from binary to $\Sigma = \{A, C, G, T\}$.** On any nonconstant DNA circle of length 19, let $m$ be its globally least letter and mark all occurrences of $m$ by `1` to obtain a nonconstant binary circle. If $m$ occurs at least twice, every 18-letter window contains $m$, so its local least-letter mask coincides with the circular binary mask and all 19 jumps match the binary circle (forward, 3 charges). If $m$ occurs once, exactly one 18-letter window misses $m$: the preceding window has mask `1 << 17` (offset `0`) and the following window has mask `1` (offset `8`). For **any** offset $t \in \{0, \dots, 8\}$ on the exceptional window, the two incident jumps are $1 + t \in \{1, \dots, 9\}$ and $9 - t \in \{1, \dots, 9\}$, both strictly positive, matching the binary zero-mask entry and preserving forwardness and exact charge count 3.

## Independent direct DNA verification (`dna_exact_histogram`)

Independently of the lifting proof, `run.py` directly partitions all $4^{19} = 274{,}877{,}906{,}944$ DNA 19-contexts as $a \cdot M \cdot b$ ($a, b \in \{0,1,2,3\}$, $M \in \{0,1,2,3\}^{17}$), grouping middles by their minimum letter $m = \min(M)$ and nonempty 17-bit mask $B$ of occurrences of $m$, with exact multiplicity $(3 - m)^{17 - \mathrm{popcount}(B)}$. For every group and all 16 endpoint pairs $(a, b)$, `run.py` evaluates the exact jump $J = 1 + \mathrm{TABLE}[v] - \mathrm{TABLE}[u]$, asserts $0 \le J \le 9$, and accumulates the exact integer jump histogram:

| Jump | DNA contexts |
| ---: | ---: |
| 0 | 231,476,132,160 |
| 1 | 1,918,879,772 |
| 2 | 1,913,150,184 |
| 3 | 2,052,601,698 |
| 4 | 3,686,565,866 |
| 5 | 5,273,468,120 |
| 6 | 6,160,652,952 |
| 7 | 5,760,319,286 |
| 8 | 5,150,067,222 |
| 9 | 11,486,069,684 |

`run.py` also self-tests this grouping against brute-force enumeration of all $4^7 = 16{,}384$ DNA 7-mers, verifies $\sum_j c_j = 4^{19}$, $\sum_j j c_j = 4^{19}$, and exact rational density `Fraction(43401774784, 4**19) == Fraction(678152731, 4294967296)` using pure Python integer and `Fraction` arithmetic in ~1 second.

## Discovery method

The binary table was discovered offline using an event-driven WalkSAT / clause-weighting local search over the 27,594 nonconstant 19-cycles, where each cycle update solves an exact 19-step cyclic dynamic program enforcing forwardness and exactly 3 charges per cycle, initialized from an anti-lexicographic 10-mer order (`kmer ^ 512`). The search reached zero inter-cycle conflicts in 24.6 seconds. Verification in `run.py` is completely self-contained and independent of the search.
