# 386,816 ordinary constant-GC words at (20, 8, 10)

$$
386{,}816 \le A_4^{\mathrm{GC}}(20, 8, 10) \le 4{,}961{,}572.
$$

Each codeword has length 20 over `{A, C, G, T}` and contains exactly ten GC
letters (`C` or `G`), with pairwise Hamming distance at least 8 (in fact all
pairwise distances are even, in $\{8, 10, 12, 14, 16, 18, 20\}$) across all
$\binom{386{,}816}{2} = 74{,}813{,}115{,}520$ unordered pairs. This submission
claims **only** the previously untouched ordinary constant-GC cell
$(20, 8, 10)$ (first table, no reverse-complement constraint; zero open PRs on
either ordinary or reverse-complement $(20, 8, 10)$), improving every published
benchmark by **+17,304 words (+4.6829%)** over Gaborit–King (2010) / SAMP (2011)
/ doubled Aboluion–Smith–Perkins (2012) ($369{,}512$) and by **+18,312 words
(+4.9693%)** over Limbachiya–Rao–Gupta (2016, Table XII) ($368{,}504$), while
pairing it with an exact pure-integer PSD + occupancy dual upper bound that
cuts **$-4{,}861$ words** below the raw $S(20, 10)$ Delsarte association-scheme
LP ceiling ($4{,}966{,}433 \to 4{,}961{,}572$) and **$-562{,}032$ words** below
1-step GC Johnson lifting from $S(19, 9)$ ($4 \times 1{,}380{,}901 =
5{,}523{,}604$). The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (`369512 x`, incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 369,512 | +17,304 | +4.6829% |
| Doubled [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) & [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) ($2 \times 184{,}756$) | 369,512 | +17,304 | +4.6829% |
| [Limbachiya–Rao–Gupta (2016), *The Art of DNA Strings*, Table XII](https://arxiv.org/pdf/1607.00266#page=12) ($369{,}512 - 1{,}008$) | 368,504 | +18,312 | +4.9693% |
| Open Left to Solve Biology PRs on $(20, 8, 10)$ (ordinary or RC) | none | — | — |

*(Note on Table XII of Limbachiya–Rao–Gupta 2016: the entry `368,504` in the
$(20, 8, 10)$ column equals $369{,}512 - 1{,}008$, i.e., the ordinary
$[20, 10, 8]_4$ constant-GC count minus its self-reverse-complement fixed
points without halving. Our ordinary constant-GC code of size $386{,}816$
strictly exceeds both $369{,}512$ and $368{,}504$.)*

## Reproduce and decode all 386,816 explicit words

Run `python -I run.py > result.txt` under Python 3.12. The verifier takes no
external inputs, rejects `-O`/`-OO` (`if not __debug__: raise SystemExit(1)`),
and uses pure Python 3.12 standard-library exact integer arithmetic (`base64`,
`functools`, `hashlib`, `json`, `math`, `zlib`) with zero floating-point
operations or true divisions (`/`). Its final line matches `claim.json`
byte-for-byte:

```json
{"interval": ["386816", "4961572"]}
```

Its first JSON line contains the complete construction parameters, exact parent
codeweight enumerator, exact unordered pairwise distance histogram across all
$74{,}813{,}115{,}520$ pairs, exact integer upper-bound refutation witness,
SHA-256 digest of all $386{,}816$ canonical 20-character ASCII DNA strings, and
the lossless dictionary-compressed explicit list (`6,044` weight-10 GC-mask /
canonical-root pairs × `64` shared kernel offsets, `41,752` base64 characters
total). The following standalone snippet decodes all $386{,}816$ explicit DNA
strings directly from `result.txt` and verifies the SHA-256 digest:

```python
import base64
import hashlib
import json
import zlib

ALPHA = "ATCG"

def decode_all(record):
    w = record["lower_certificate"]["words"]
    off_raw = zlib.decompress(base64.b64decode(w["offsets"], validate=True))
    grp_raw = zlib.decompress(base64.b64decode(w["groups"], validate=True))
    offsets = [int.from_bytes(off_raw[i : i + 3], "little") for i in range(0, len(off_raw), 3)]
    assert len(offsets) == 64 and len(grp_raw) == 6 * 6044
    for i in range(0, len(grp_raw), 6):
        g = int.from_bytes(grp_raw[i : i + 3], "little")
        root = int.from_bytes(grp_raw[i + 3 : i + 6], "little")
        for t in sorted(root ^ off for off in offsets):
            yield "".join(ALPHA[(((g >> j) & 1) << 1) | ((t >> j) & 1)] for j in range(20))

with open("result.txt") as f:
    rec = json.loads(f.readline())
    claim = json.loads(f.readline())

h = hashlib.sha256()
count = 0
for word in decode_all(rec):
    h.update(word.encode("ascii"))
    count += 1
assert count == 386816
assert h.hexdigest() == rec["lower_certificate"]["words_sha256"]
assert claim == {"interval": ["386816", "4961572"]}
```

### Official offline Docker and independent C++20 verification

With **only** `run.py` mounted read-only in the official offline container
(`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g
--memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m
--cap-drop ALL --security-opt no-new-privileges`, `timeout -k 5 600 python -I run.py`):
- **Run 1**: exit `0`, container wall `1.932 s`, stdout `42,993 B` (`< 950,000 B`), stderr `0 B`.
- **Run 2**: exit `0`, container wall `1.760 s`, stdout `42,993 B` (byte-identical to Run 1), stderr `0 B`, final line identical to `claim.json`.
- **Inner process `getrusage`**: `0.7766 s` wall (`0.5821 s` user CPU, `0.0090 s` sys CPU), peak RSS **`21,348 KiB` (`20.85 MiB`**, well below `120 MiB`).
- **`-O` and `-OO`**: both exit `1` with `0 B` stdout and `0 B` stderr.
- **Static AST audit**: `0` float/complex constants, `0` `ast.Div` (`/`) nodes, `0` `float`/`complex` references, stdlib imports `['base64', 'functools', 'hashlib', 'json', 'math', 'zlib']` only.
- **Independent zero-assumption C++20 audit (`audit_d8_386816.cpp`)**: parsed **only** Docker stdout line 1, independently decompressed and materialized all `386,816` 20-character ASCII DNA strings (verifying length 20, `{A, C, G, T}`, exact GC weight 10, exact uniqueness, exact Watson–Crick closure, and bit-for-bit SHA-256 `79886e5cb264b5aa8bd6561cb2d78e4e362fdff0fd8abe2028393037f9b765dd`), verified that the 64 decoded offsets form a closed XOR group, performed an exhaustive direct $O(6{,}044^2 \times 64) = 1{,}168{,}764{,}544$ popcount pairwise recount covering all $74{,}813{,}115{,}520$ unordered pairs without relying on `R0` or FWHT (confirming `min_d = 8` and matching every histogram bucket bit-for-bit), and independently recomputed the 36-digit `__int128` PSD + occupancy dual refutation across all 436 triples (`2.80 s` total).

## Lower-bound construction and constructive Poisson interference

### 1. $\mathbb{Z}_{20}$-circulant self-dual $[[20, 0, 8]]$ graph code

Every $\mathbb{F}_4$-linear $[20, 10, 8]_4$ code such as extended $\mathrm{QR}(19)$
achieves at most $369{,}512 = 2\binom{20}{10}$ constant-GC weight-10 words
because its GC-projection dual $U = G(C)^\perp$ is limited to $\{0, 1^{20}\}$
($\dim U = 1$). Breaking $\mathbb{F}_4$-linearity while preserving full parent
cardinality $2^{20} = 1{,}048{,}576$ and minimum distance $d = 8$ unlocks
higher-dimensional binary GC duals $U \subset \mathbb{F}_2^{20}$.

Consider the $\mathbb{F}_2$-additive trace-self-dual $[[20, 0, 8]]$ graph code
$$
C = \bigl\{\, (x,\; xA) : x \in \mathbb{F}_2^{20} \,\bigr\} \subset \mathbb{F}_2^{20} \times \mathbb{F}_2^{20} \cong \mathbb{F}_4^{20},
$$
where $A$ is the $20 \times 20$ symmetric zero-diagonal $\mathbb{Z}_{20}$-circulant
adjacency matrix whose first row is the single 20-bit constant
`R0 = 0x38438` (7-regular Cayley graph on $\mathbb{Z}_{20}$ with generator set
$\{\pm 3, \pm 4, \pm 5, 10\} \bmod 20$). Under the DNA Hamming weight
$\mathrm{wt}_{\mathrm{DNA}}(x, z) = \mathrm{popcount}(x \mid z)$, exhaustive
enumeration of all $2^{20} = 1{,}048{,}576$ codewords in `run.py` certifies that
$C$ is an even-weight code with minimum distance **8** and exact weight
enumerator:

| Parent weight $w$ | 0 | 8 | 10 | 12 | 14 | 16 | 18 | 20 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Count in $C$ | 1 | 1,710 | 20,976 | 126,540 | 355,680 | 395,865 | 141,360 | 6,444 |

### 2. Symplectic GC projection and 100% constructive Poisson summation

Because $C = C^\perp$ is trace-self-dual, every full-weight-20 codeword
$(u_x, u_z) \in C$ ($u_x \mid u_z = 1^{20}$, $u_z = u_x A$) defines a
coordinate-wise bijective DNA encoding $(x, z) \mapsto (g, t)$ preserving
Hamming weight identically at every coordinate $j \in \{0, \dots, 19\}$:
$$
g_j = (u_{x,j} \land z_j) \oplus (u_{z,j} \land x_j), \qquad
t_j = (u_{x,j} \land x_j) \oplus ((1 - u_{x,j}) \land z_j),
$$
mapping $(g_j, t_j) \in \{(0,0), (0,1), (1,0), (1,1)\}$ to `A, T, C, G`.
Because $\sum_j g_j = \langle u_x, z\rangle \oplus \langle u_z, x\rangle = 0$
for all $(x, z) \in C$, the all-ones vector $1^{20}$ automatically belongs to
$U = G(C)^\perp$.

Selecting the weight-20 codeword `UX = 0x0DBDB`, `UZ = 0xFE427` splits $C$ into:
- A 14-dimensional GC-mask image $G(C) \subset \mathbb{F}_2^{20}$ ($2^{14} = 16{,}384$ masks) whose dual $U_6 = G(C)^\perp$ is a $[20, 6, 8]_2$ binary code with weight enumerator $\{0: 1,\; 8: 15,\; 10: 32,\; 12: 15,\; 20: 1\}$.
- A 6-dimensional binary kernel $K_6 = C \cap \{\mathrm{A}, \mathrm{T}\}^{20}$ ($64$ offsets per GC mask) with the exact same weight enumerator $\{0: 1,\; 8: 15,\; 10: 32,\; 12: 15,\; 20: 1\}$. Since $1^{20} = \text{0xFFFFF} \in K_6$, every shifted slice of $C$ is closed under Watson–Crick complementation (`A <-> T`, `C <-> G`).

By Poisson summation over $U_6$ for any GC shift $s \in \mathbb{F}_2^{20}$, the
number of constant-GC weight-10 words in $(s, 0) + C$ is
$$
|C_{10}(s)| = \sum_{u \in U_6} (-1)^{\langle u, s\rangle}\, K_{10}^{(20)}(\mathrm{wt}(u)),
$$
where $K_{10}^{(20)}(0) = K_{10}^{(20)}(20) = +184{,}756$,
$K_{10}^{(20)}(8) = K_{10}^{(20)}(12) = +308$, and
$K_{10}^{(20)}(10) = -252$. Applying the weight-2 GC shift
`G_SHIFT = 0x18000` (flipping only coordinates $\{15, 16\}$) satisfies
$\langle u, s\rangle = 0$ on all 32 vectors of weight $\in \{0, 8, 12, 20\}$
and $\langle u, s\rangle = 1$ on all 32 vectors of weight 10, achieving **100%
constructive interference across all 64 characters**:
$$
|C_{10}(\text{0x18000})|
= 2 \cdot 184{,}756 + 30 \cdot 308 + 32 \cdot 252
= 369{,}512 + 9{,}240 + 8{,}064
= 386{,}816 = 6{,}044 \times 64.
$$
*(Across exhaustive scans of 1,020+ distinct $[[20, 0, 8]]$ self-dual graph
codes spanning $\mathbb{Z}_{20}$-circulants, bordered $\mathbb{Z}_{19}$
circulants, 2-block $\mathbb{Z}_{10}$ circulants with all diagonal bits,
$V_4 \times \mathbb{Z}_5$ block-circulants, and $D_{10}$ Hankel 2-block
circulants, $386{,}816$ is the exact maximum realized count.)*

### 3. Exhaustive pairwise distance certification

Because $C_{10} \subset (\text{0x18000}, 0) + C$ and $C$ is closed under XOR,
every pair of distinct codewords $x, y \in C_{10}$ satisfies
$x \oplus y \in C \setminus \{0\}$, so certifying $\min_{c \in C \setminus \{0\}}
\mathrm{wt}_{\mathrm{DNA}}(c) = 8$ over all $1{,}048{,}575$ nonzero codewords
of $C$ exhaustively proves $d_H(x, y) \ge 8$ across all
$74{,}813{,}115{,}520$ unordered pairs. Combining the exact 14-stage integer
Walsh–Hadamard convolution of the weight-10 mask indicator on $G(C)$ with the
64-way parallel weight counts of $C$ (and independently cross-checking every
bucket by direct $O(6{,}044^2 \times 64)$ C++20 recount on the decoded strings)
yields the exact unordered pairwise distance distribution:

| Hamming distance $d$ | 8 | 10 | 12 | 14 | 16 | 18 | 20 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Unordered pairs in $C_{10}$ | 135,914,880 | 1,566,891,008 | 9,092,484,480 | 25,201,827,840 | 28,082,691,840 | 10,240,588,800 | 492,716,672 | 74,813,115,520 |

## Upper-bound proof: $A_4^{\mathrm{GC}}(20, 8, 10) \le 4{,}961{,}572$

For any two words $x, y \in S(20, 10)$, let $r \in \{0, \dots, 10\}$ be the
number of GC–AT mismatches (equal to the number of AT–GC mismatches),
$u = 10 - r$ the number of shared GC positions with $j \in \{0, \dots, u\}$
`C/G` mismatches, and $v = 10 - r$ the number of shared AT positions with
$t \in \{0, \dots, v\}$ `A/T` mismatches. Then $d_H(x, y) = 2r + j + t$, and
there are exactly **436** valid unsymmetrized triples $(r, j, t)$ with
$2r + j + t \ge 8$.

- **Association-scheme PSD zonal kernels** (`325` unsymmetrized positive integer terms expanded from the GC/AT-symmetrized table `DUAL`):
  $$
  P_{a, b, \ell}(r, j, t)
  = K_a(u, j)\,K_b(v, t)\,\sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i}
    (u - a)_{\ell - i}\,(v - b)_{\ell - i}\,(r)_i^2,
  $$
  where $K_a(u, j) = \sum_{i=0}^a (-1)^i \binom{j}{i}\binom{u - j}{a - i}$ is
  the binary Krawtchouk polynomial and $(m)_k = m!/(m - k)!$. For every code
  $C' \subseteq S(20, 10)$, $\sum_{x, y \in C'} P_{a, b, \ell}(r, j, t) \ge 0$.
- **Discrete occupancy cells** (`4` unsymmetrized positive integer terms from the two GC/AT-symmetric pairs `(6, 3, 0, 0)` / `(3, 6, 0, 0)` and `(7, 2, 0, 0)` / `(2, 7, 0, 0)`):
  Fixing an exact `{C, G}` assignment on $a$ coordinates and an exact `{A, T}`
  assignment on $b$ disjoint coordinates yields $L = \binom{20}{a}\binom{20-a}{b}
  2^{a+b}$ cells. Each word in a hypothetical code of size $m = 4{,}961{,}573$
  hits $\binom{10}{a}\binom{10}{b}$ cells ($Q = m \binom{10}{a}\binom{10}{b}$
  total hits). Writing $Q = qL + e$ with $0 \le e < L$ gives the exact
  discrete Cauchy–Schwarz lower bound $\sum_\gamma n_\gamma^2 \ge
  (L - e) q^2 + e (q + 1)^2$:

| Cell $(a, b, c, d)$ (each pair symmetric) | Weight $w$ | Cells $L$ | Total hits $Q$ ($m = 4{,}961{,}573$) | $q$ | $e$ | Min $\sum n_\gamma^2$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `(6, 3, 0, 0)` & `(3, 6, 0, 0)` | `119919342350934067904512` | `7,223,623,680` | `125,031,639,600` | `17` | `2,230,037,040` | `2,165,678,539,920` |
| `(7, 2, 0, 0)` & `(2, 7, 0, 0)` | `117347292451126401531904` | `3,095,838,720` | `26,792,494,200` | `8` | `2,025,784,440` | `232,572,013,560` |

Combining all 325 PSD terms and 4 occupancy terms into the exact integer score
function $S(r, j, t)$ at $m_{\mathrm{excl}} = 4{,}961{,}573$:
- Diagonal value: $S(0, 0, 0) = 26{,}607{,}024{,}280{,}898{,}681{,}182{,}600{,}988{,}672 > 0$.
- Maximum off-diagonal value over all 436 triples $(r, j, t)$ with $2r + j + t \ge 8$:
  $M_{\mathrm{off}} = 932{,}873{,}276{,}040{,}849{,}626{,}112$.
- Exact upper bound on $\sum_{x, y \in C'} S(r(x,y), j(x,y), t(x,y))$:
  $$
  \mathrm{cap} = m_{\mathrm{excl}} S(0, 0, 0) + m_{\mathrm{excl}}(m_{\mathrm{excl}} - 1) M_{\mathrm{off}}
  = 154{,}977{,}422{,}853{,}873{,}485{,}444{,}112{,}918{,}744{,}905{,}728.
  $$
- Exact discrete occupancy lower bound:
  $$
  \mathrm{floor} = \sum w_{\mathrm{cell}} \cdot \bigl((L - e) q^2 + e (q + 1)^2\bigr)
  = 154{,}977{,}423{,}057{,}752{,}915{,}545{,}231{,}633{,}290{,}362{,}880.
  $$

Since $\mathrm{floor} - \mathrm{cap} = 203{,}879{,}430{,}101{,}118{,}714{,}545{,}457{,}152 > 0$,
no constant-GC code of size $4{,}961{,}573$ can exist in $S(20, 10)$ at minimum
distance 8, certifying $A_4^{\mathrm{GC}}(20, 8, 10) \le 4{,}961{,}572$
($-4{,}861$ below the raw $S(20, 10)$ Delsarte LP $4{,}966{,}433$ and
$-562{,}032$ below 1-step GC Johnson lifting $5{,}523{,}604$). Inside `run.py`,
both the PSD nonnegativity and occupancy lower bound are also empirically
cross-checked on a 128-word subset of our actual emitted DNA strings.

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification
conventions established across:
- **Prior Left to Solve Biology PRs**: `#827 (mrcoven94-125)`, `#826 (mrcoven94-124)`,
  `#824 (mrcoven94-123)`, `#823 (mrcoven94-122)`, `#822 (mrcoven94-121)`,
  `#821 (mrcoven94-120)`, `#820 (mrcoven94-119)`, `#819 (mrcoven94-118)`,
  `#818 (mrcoven94-117)`, `#817 (mrcoven94-116)`, `#812 (mrcoven94-115)`,
  `#811 (mrcoven94-114)`, `#810 (mrcoven94-113)`, `#809 (mrcoven94-112)`,
  `#808 (mrcoven94-111)`, `#807 (mrcoven94-110)`, `#806 (mrcoven94-109)`,
  `#805 (mrcoven94-108)`, `#804 (mrcoven94-107)`, `#803 (mrcoven94-106)`,
  `#802 (mrcoven94-105)`, `#801 (mrcoven94-104)`, `#800 (mrcoven94-103)`,
  `#799 (mrcoven94-102, A_4^GC(20, 13, 10))`, `#797 (mrcoven94-101)`,
  `#796 (mrcoven94-100)`, `#793 (mrcoven94-99)`, `#792 (mrcoven94-98, A_4^{GC,RC}(20, 6, 10))`,
  `#791 (mrcoven94-97)`, `#790 (mrcoven94-96)`, `#789 (mrcoven94-95)`,
  `#788 (mrcoven94-94)`, `#785 (mrcoven94-93)`, `#784 (mrcoven94-92)`,
  `#783 (mrcoven94-91)`, `#782 (mrcoven94-90)`, `#780 (mrcoven94-89)`,
  `#779 (mrcoven94-88)`, `#777 (mrcoven94-87)`, `#776 (mrcoven94-86)`,
  `#774 (mrcoven94-85, A_4^GC(20, 15, 10))`, `#773 (mrcoven94-84)`,
  `#772 (mrcoven94-83)`, `#770 (mrcoven94-82)`, `#768 (mrcoven94-81)`,
  `#767 (mrcoven94-80)`, `#766 (mrcoven94-79, A_4^GC(20, 14, 10))`,
  `#765 (mrcoven94-78)`, `#764 (mrcoven94-77)`, `#763 (mrcoven94-76)`,
  `#762 (mrcoven94-75)`, `#760 (mrcoven94-74)`, `#759 (mrcoven94-73)`,
  `#758 (mrcoven94-72, A_4^GC(20, 9, 10))`, `#756 (mrcoven94-71)`,
  `#754 (mrcoven94-70)`, `#753 (mrcoven94-69)`, `#751 (mrcoven94-68)`,
  `#750 (mrcoven94-67)`, `#749 (mrcoven94-66)`, `#747 (mrcoven94-65)`,
  `#746 (mrcoven94-64)`, `#745 (mrcoven94-63)`, `#744 (mrcoven94-62)`,
  `#742 (mrcoven94-61)`, `#741 (mrcoven94-60)`, `#740 (mrcoven94-59)`,
  `#739 (mrcoven94-58)`, `#738 (mrcoven94-57)`, `#734 (mrcoven94-56)`,
  `#733 (mrcoven94-55)`, `#732 (mrcoven94-54)`, `#731 (mrcoven94-53)`,
  `#729 (mrcoven94-52)`, `#728 (mrcoven94-51)`, `#727 (mrcoven94-50)`,
  `#725 (mrcoven94-49)`, `#724 (mrcoven94-48)`, `#721 (mrcoven94-47)`,
  `#720 (mrcoven94-46)`, `#719 (mrcoven94-45)`, `#718 (mrcoven94-44)`,
  `#717 (mrcoven94-43)`, `#716 (mrcoven94-42)`, `#715 (mrcoven94-41)`,
  `#714 (mrcoven94-40)`, `#713 (mrcoven94-39)`, `#712 (mrcoven94-38)`,
  `#707 (mrcoven94-37)`, `#705 (mrcoven94-36)`, `#704 (mrcoven94-35)`,
  `#702 (mrcoven94-34)`, `#701 (mrcoven94-33)`, `#686 (mrcoven94-32)`,
  `#681 (mrcoven94-31)`, `#680 (mrcoven94-30)`, `#677 (mrcoven94-29)`,
  `#675 (mrcoven94-28)`, `#674 (mrcoven94-27)`, `#672 (mrcoven94-26)`,
  `#668 (mrcoven94-25)`, `#667 (mrcoven94-24)`, `#664 (mrcoven94-23)`,
  `#662 (mrcoven94-22)`, `#659 (mrcoven94-21)`, `#656 (mrcoven94-20)`,
  `#652 (mrcoven94-19)`, `#650 (mrcoven94-18)`, `#647 (mrcoven94-17)`,
  `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`,
  `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`,
  `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`,
  `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`,
  `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#475 (mrcoven94-2)`,
  `#421 (mrcoven94-1)`, `#552 (marko-vasic-1)`, and `#443 (Nyovelt-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes*
    (June 23, 2010 update, first table: $A_4^{\mathrm{GC}}(20, 8, 10) \ge 369{,}512$;
    second table: $A_4^{\mathrm{GC,RC}}(20, 8, 10) \ge 184{,}756$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011),
    *Linear and nonlinear constructions of DNA codes with Hamming distance $d$
    and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear
    constructions of DNA codes with Hamming distance $d$, constant GC-content
    and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075
    (Table 8: $A_4^{\mathrm{GC,RC}}(20, 8, 10) \ge 184{,}756$, doubled $= 369{,}512$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings:
    Sixteen Years of DNA Coding Theory*, Table XII (`368,504` at $(20, 8, 10)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, zero entries at $(20, 8, 10)$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*
    (`codetables.de`, $[[20, 0, 8]]$ self-dual additive codes).
