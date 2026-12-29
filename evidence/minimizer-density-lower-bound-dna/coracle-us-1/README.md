# Exact DNA forward sampling at $(w, k) = (3, 19)$

For three consecutive $19$-mers over the four-letter DNA alphabet $\Sigma = \{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$ ($19 = 6 \cdot 3 + 1$, $n = w + k = 22$), the forward selector `f(window)` in [run.py](run.py) charges **6,397,158,561,610 of the 17,592,186,044,416** length-$22$ contexts. Its exact density is

$$
d(f) \;=\; g_4(3, 19) \;=\; \frac{6\,397\,158\,561\,610}{4^{22}} \;=\; \frac{3198579280805}{8796093022208},
$$

attaining the necklace lower bound of [Kille et al. (2024)](https://doi.org/10.1093/bioinformatics/btae736) with **zero excess charges**. This establishes the parameter pair $(w, k) = (3, 19)$ for the [DNA forward-sampling problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna); the same two embedded tables also attain $g_q(3, 19)$ over every finite ordered alphabet of size $q \ge 1$.

## Reproduce

Run with Python 3.10+ (standard library only, assertions required):

```sh
python3 -I run.py
```

The script verifies the SHA-256 checksums and ranges of both decompressed tables, runs two independent exact proofs of the DNA charge count (a direct $20$-letter shared-interior partition over all $4^{22}$ DNA contexts with zero rotation-orbit assumptions, and an exact minimum-mask polynomial census across $q = 1, \dots, 23$), checks concrete circular orbits across all divisor periods, and prints the point interval in [claim.json](claim.json) on its final line.

| Table | Decompressed bytes | Alphabet | SHA-256 |
| --- | ---: | --- | --- |
| `PRIMARY` | 2,097,152 | $\{0, 1, 2\}$ | `9b5854f3b510a71cbf15f8e24e417839d49712f5912bdcc0dcc880db9babac8f` |
| `B10` | 1,024 | $\{0, 1, 2\}$ | `9f0cf7cb658f4006b95bc0225d7eb67b9efe9a2725a53e0286bb0980a93ac656` |

## 1. Necklace lower bound and divisor structure at $n = 22$

For a length-$22$ context $S$ with prefix window $U = S[0..21)$ and suffix window $V = S[1..22)$, the selected $19$-mer advances by $J = 1 + f(V) - f(U)$. Forwardness requires $J \ge 0$, range $\{0, 1, 2\}$ enforces $J \le 3$, and $S$ is charged if and only if $J > 0$. Around a circular rotation class of least period $p \mid 22$, the advances sum to $p$, so at least $\lceil p / 3 \rceil$ rotations must be charged.

| Least period $p$ | Primitive DNA words $P_4(p)$ | Rotation classes $P_4(p)/p$ | Required charges $\lceil p/3\rceil$ |
| ---: | ---: | ---: | ---: |
| 1 | 4 | 4 | 1 |
| 2 | 12 | 6 | 1 |
| 11 | 4,194,300 | 381,300 | 4 |
| 22 | 17,592,181,849,900 | 799,644,629,540 | 8 |

Summing $(P_4(p)/p)\lceil p/3\rceil$ gives $4 + 6 + 4 \cdot 381\,300 + 8 \cdot 799\,644\,629\,540 = 6\,397\,158\,561\,610$.

Crucially, because $(22/11)\lceil 11/3\rceil = 2 \cdot 4 = 8 = \lceil 22/3\rceil$, a primary minimum-letter mask of period $11$ concealing a full-period-$22$ DNA word incurs **zero excess charges**. Only period-$2$ alternating masks have $(22/2)\lceil 2/3\rceil = 11 > 8$. Furthermore, at width $w = 3$ and even $n = 22$, every tight $22$-circle has total jump slack $3\lceil 22/3\rceil - 22 = 2$; symmetric boundary pins (`0` entering and `2` leaving both alternating masks) exhaust that slack on neighboring four-zero cycles, so we include one stateless following-window override at mask `FOLLOW_U = 1398100`.

## 2. The selector `f(window)`

Order the alphabet ($\mathrm{A} < \mathrm{C} < \mathrm{G} < \mathrm{T}$ on DNA). Given a $21$-letter window $w_0 \cdots w_{20}$ with minimum letter $m = \min_i w_i$, form the $21$-bit MSB-first primary mask

$$
u \;=\; \sum_{i=0}^{20} [w_i = m]\,2^{20-i} \;\in\; \{1, \dots, 2^{21}-1\}.
$$

For any $10$-tuple $t = (t_0, \dots, t_9)$, let $\operatorname{sec}_{10}(t) = \mathrm{B10}\!\left[\sum_{j=0}^{9}[t_j = \min t]\,2^{9-j}\right] \in \{0, 1, 2\}$. Set $\mathrm{ALT\_A} = (2^{21}-1)/3 = 699\,050 = (01)^{10}0_2$, $\mathrm{ALT\_B} = 2\,\mathrm{ALT\_A} + 1 = 1\,398\,101 = (10)^{10}1_2$, and $\mathrm{FOLLOW\_U} = \mathrm{ALT\_B} - 1 = 1\,398\,100 = (10)^{10}0_2$. Then `f(window)` returns:

1. If $u = \mathrm{ALT\_B}$: $\operatorname{sec}_{10}(w_1, w_3, \dots, w_{19})$.
2. If $u = \mathrm{ALT\_A}$: $[\operatorname{sec}_{10}(w_0, w_2, \dots, w_{18}) \ne 1] + [\operatorname{sec}_{10}(w_2, w_4, \dots, w_{20}) = 1]$.
3. If $u = \mathrm{FOLLOW\_U}$: $[\operatorname{sec}_{10}(w_1, w_3, \dots, w_{19}) = 1]$.
4. Otherwise: $\mathrm{PRIMARY}[u]$.

Because `B10` avoids consecutive $1 \to 1$ transitions across all $11$-bit secondary masks and satisfies $\mathrm{B10}[512] = \mathrm{B10}[1] = 2 \ne 1$, the `ALT_A` output equals $2$ if and only if $\operatorname{sec}_{10}$ on its last ten even sites $(w_2, w_4, \dots, w_{20})$ equals $1$. Whenever a window with mask `FOLLOW_U` immediately follows `ALT_A` (on the one-flip alternating orbit $W_0$), its ten odd sites $(w'_1, w'_3, \dots, w'_{19})$ are literally those same ten letters, so `FOLLOW_U` reconstructs $[f(\text{prev}) = 2] \in \{0, 1\}$ statelessly from the current window alone. With $\mathrm{PRIMARY}[\mathrm{ALT\_A} \gg 1] = 1$, the two transitions $\mathrm{ALT\_A}\gg 1 \to \mathrm{ALT\_A} \to \mathrm{FOLLOW\_U}$ pay $[1 \le A] + [A \le [A = 2]] = 1$ charge in total for every $A \in \{0, 1, 2\}$, freeing one unit of slack on $W_0$ so $\mathrm{PRIMARY}[699\,048] = \mathrm{PRIMARY}[699\,049] = 2$.

## 3. Two independent exact verifications

1. **Direct $20$-letter shared-interior DNA jump histogram (`check_dna_interior_histogram`):** Write every $22$-letter DNA context uniquely as $c_L M c_R$ with $M \in \Sigma^{20}$. Outside the three $20$-bit interior minimum masks $B \in \{\mathrm{ALT\_A},\; \mathrm{ALT\_A}\gg 1,\; (\mathrm{ALT\_A}\gg 1)-1\}$, neither window can ever hit $\{\mathrm{ALT\_A}, \mathrm{ALT\_B}, \mathrm{FOLLOW\_U}\}$ (asserted explicitly for all $1\,048\,572$ remaining masks, covering $1\,099\,511\,328\,432$ interiors), so the jump depends solely on $B$ and the endpoint order categories relative to $\min M$. All $299\,344$ DNA interiors belonging to the three special masks ($1\,099\,511\,328\,432 + 299\,344 = 4^{20}$) are evaluated individually with weight $1$ by calling `f` directly across all $16$ endpoint pairs $(c_L, c_R)$. This yields the exact DNA jump distribution:

   | Jump $J$ | DNA contexts |
   | ---: | ---: |
   | 0 | 11,195,027,482,806 |
   | 1 | 379,309,746,442 |
   | 2 | 840,670,147,530 |
   | 3 | 5,177,178,667,638 |

   The verifier checks $\sum_J \mathrm{hist}[J] = 4^{22}$, $\sum_J J\,\mathrm{hist}[J] = 4^{22}$, and $\sum_{J \ge 1} \mathrm{hist}[J] = 6\,397\,158\,561\,610$.

2. **Universal-$q$ polynomial census (`check_universal_alphabet_census`):** Partitioning all $q^{22}$ contexts by their $22$-bit global minimum mask (and the two alternating masks by their $11$-bit secondary minimum mask, pairing the two single-secondary-minimum transitions $x = 1$ and $x = 1024$ incident to the same $10$-tuple where charges sum identically to $2+0 = 1+1 = 2$ for every $t \in \{0, 1, 2\}$) expresses total contexts and total charges as degree-$22$ polynomials in $q$. Checking equality with $\sum_{p \mid 22} (P_q(p)/p)\lceil p/3\rceil$ at $23$ distinct integers $q = 1, \dots, 23$ establishes exact attainment for every finite ordered alphabet $q \ge 1$.

## Discovery and attribution

The $1\,024$-byte secondary table `B10` was found with PySAT (CaDiCaL), and the $2\,097\,152$-byte primary table `PRIMARY` was found offline in C++20 by optimizing eight descending cyclic runs per $22$-circle from a leading-bit-flipped $19$-mer tie-breaking prior with 82 forced boundary-circle pins and Dinic `s-t` min-cut orbit recombination. Neither solver is used or trusted during verification.

The necklace lower bound and Conjecture 1 are due to [Kille, Groot Koerkamp, McAdams, Liu, and Treangen (2024)](https://doi.org/10.1093/bioinformatics/btae736) (building on forward sampling in [Marçais et al., 2017](https://doi.org/10.1093/bioinformatics/btx235)). Our certificate builds on the primary minimum-mask and weighted shared-interior framework in [#41–#107](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/107) (`sobrien032`), cyclic-run DP and the single-table lift criterion in [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477) (`mrcoven94-2`), two-level alternating tables in [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) (`mrcoven94-4`), min-cut orbit recombination in [#1173](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1173) (`Smart-turtle-10`), and the width-$3$ following-window reconstruction idea introduced for $(3, 13)$ in [#1353](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1353) (`brownjasonlee-1`). Developed by Jon McBee (`coracle-us`) with Google Antigravity.
