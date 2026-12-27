# Certified Upper Bound: random-rna-max-base-pairs-constant <= 40593/100000

- **Claim**: $\beta \le \frac{40593}{100000} = 0.40593$ (`claim.json`: `{"interval": ["0", "40593/100000"]}`)
- **Builds-on**: `#444` (`Nyovelt-1`), `#303` (`pankajarm-1`), `#64` (`kernl-1`), `#18` (`andreasfp96-stack-1`)

## 1. Canonical Optimal Structures and Exclusion Grammar

Over $\Sigma = \{A, C, G, U\}$ encoded as $\{0, 1, 2, 3\}$ (`0=A`, `1=C`, `2=G`, `3=U`), the valid Watson-Crick + GU wobble pairs are `{(0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2)}` = `{A-U, U-A, C-G, G-C, G-U, U-G}`, with minimum hairpin span $j - i \ge 4$. Among all maximum-cardinality non-crossing matchings $M$ on $x \in \Sigma^n$, define the canonical matching $M^*(x)$ by maximizing the tuple

$$(|M|,\; -\sum_{(i,j)\in M} (i+j),\; \sum_{(i,j)\in M} (j-i),\; \mathrm{pairs}(M))$$

lexicographically (leftmost outer-pairing preference with tightest earliest-index tie-breaking). Every canonical $M^*(x)$ satisfies all structural exclusion rules checked by `direct_rules_ok`:

1. **`S` (Saturation)**: In any loop, two unpaired positions $k < l$ with $l - k \ge 4$ cannot satisfy $P(x_k, x_l)$: adding $(k, l)$ preserves non-crossingness and increases $|M|$ by $+1$.
2. **`OP` (Opening-to-unpaired)**: Inside an enclosing pair $(p, q)$, no unpaired $k$ directly inside $(p, q)$ with $k - p \ge 4$ can satisfy $P(x_p, x_k)$: replacing $(p, q)$ by $(p, k)$ is non-crossing, keeps $|M|$ unchanged, and changes $\sum(i+j)$ by $k - q < 0$.
3. **`WL`, `XC`, `XL` (Left-unpaired $u < c$ vs child $(c, d)$ in the same loop)**:
   - `WL`: $\neg P(x_u, x_d)$, otherwise replacing $(c, d)$ by $(u, d)$ encloses everything inside $(c, d)$ (span $d - u > d - c \ge 4$), keeps $|M|$ unchanged, and changes $\sum(i+j)$ by $u - c < 0$.
   - `XC`: if $c - u \ge 4$, $\neg P(x_u, x_c)$, otherwise replacing $(c, d)$ by $(u, c)$ (which intersects $(c, d)$'s interior trivially because nothing inside $(c, d)$ matches outside $(c, d)$) keeps $|M|$ unchanged and changes $\sum(i+j)$ by $u - d < 0$.
   - `XL`: for any unpaired $k$ directly inside $(c, d)$, if $k - u \ge 4$, $\neg P(x_u, x_k)$, otherwise replacing $(c, d)$ by $(u, k)$ keeps $|M|$ unchanged (every child inside $(c, d)$ sits strictly inside $(c, d)$ with no edges crossing $k$, so it sits either strictly inside $(u, k)$ or in $(k, d)$ outside $(u, k)$) and changes $\sum(i+j)$ by $(u - c) + (k - d) < 0$.
4. **`EX` (Exchangeable sibling pairs)**: Sibling children $(a_1, b_1), (a_2, b_2)$ with $a_1 < b_1 < a_2 < b_2$ and $a_2 - b_1 \ge 4$ cannot satisfy both $P(x_{a_1}, x_{b_2})$ and $P(x_{b_1}, x_{a_2})$: replacing $\{(a_1, b_1), (a_2, b_2)\}$ by $\{(a_1, b_2), (b_1, a_2)\}$ is non-crossing, preserves $|M|$ and $\sum(i+j)$, and increases $\sum(j-i)$ by $2(a_2 - b_1) > 0$.
5. **Left-Reducible Freeing Lemma (`REC-LR`) and consequences (`OP-LR`, `AUG-R`, `SH-SIB`, `SH-SIB-IN`)**:
   - Define `lr(a, b)` recursively: `True` iff either some unpaired $k$ directly inside $(a, b)$ satisfies $b - k \ge 4$ and $P(x_k, x_b)$, or some direct child $(a', b')$ of $(a, b)$ has `lr(a', b') = True` and $P(x_{a'}, x_b)$.
   - **Lemma**: Whenever `lr(a, b)` holds, there exist a witness index $k \in (a, b)$ and a non-crossing matching on $[a+1, b]$ (leaving $a$ unpaired) having the **same cardinality** as $M^* \cap [a, b]$ whose endpoint-sum delta relative to $M^* \cap [a, b]$ is exactly $+(k - a)$. *Proof by structural induction*: in the base case (direct unpaired witness $k$), replacing $(a, b)$ with $(k, b)$ gives delta $(k+b)-(a+b) = k-a$. In the inductive step via child $(a', b')$ with witness $k \in (a', b')$, freeing $a'$ inside $[a'+1, b']$ gives internal delta $+(k - a')$ while replacing $(a, b)$ by $(a', b)$ gives $(a'+b)-(a+b) = a'-a$; their sum telescopes to $(k - a') + (a' - a) = k - a$, and $(a', b)$ strictly encloses all retained pairs in $[a'+1, b']$ as well as any sibling pairs inside $(a, b)$ after $b'$.
   - Consequences:
     - **`OP-LR`**: Inside $(p, q)$, a child $(a, b)$ with `lr(a, b)` and $a - p \ge 4$ forbids $P(x_p, x_a)$. Freeing $a$ on $[a+1, b]$ and replacing $(p, q)$ by $(p, a)$ is non-crossing, preserves $|M^*|$, and has total endpoint-sum delta $(k - a) + (p + a) - (p + q) = k - q < 0$.
     - **`AUG-R`**: A child $(a_1, b_1)$ with `lr(a_1, b_1)` and a later unpaired $v > b_1$ in the same loop forbid $P(x_{a_1}, x_v)$: freeing $a_1$ on $[a_1+1, b_1]$ and adding $(a_1, v)$ enclosing $[a_1+1, b_1]$ keeps non-crossingness and increases $|M|$ by $+1$.
     - **`SH-SIB` / `SH-SIB-IN`**: Given `lr(a_1, b_1)` (with witness $k \in (a_1, b_1)$) and a later sibling $(a_2, b_2)$ ($b_1 < a_2 < b_2$), freeing $a_1$ and replacing $(a_2, b_2)$ by $(a_1, b_2)$, $(a_1, a_2)$, or $(a_1, m)$ (for unpaired $m \in (a_2, b_2)$) is non-crossing, preserves $|M^*|$, and changes $\sum(i+j)$ by $k - a_2 < 0$, $k - b_2 < 0$, or $(k - a_2) + (m - b_2) < 0$, forbidding $P(x_{a_1}, x_{b_2})$, $P(x_{a_1}, x_{a_2})$, and $P(x_{a_1}, x_m)$.
6. **`SL-ANY` (Arbitrary-depth stacked helix shift)**: Let $(c, d)$ be a child and $u < c$ an eligible earlier position in the same loop (either unpaired $u$, or the opener $a_1$ of an `lr(a_1, b_1)` sibling with $b_1 < c$ and witness $w \in (a_1, b_1)$). Suppose $M^*$ contains a stacked helix $(c+t, d-t)$ for $0 \le t \le k-1$ ($k \ge 2$) such that $d - k$ is unpaired directly inside $(c+k-1, d-k+1)$, $P(x_{c+t}, x_{d-2-t})$ holds for $0 \le t \le k-2$, and $P(x_u, x_{d-1})$. Replacing the $k$ helix pairs by $(u, d-1)$ and $(c+t, d-2-t)$ for $0 \le t \le k-2$ (after freeing $u$ on $[a_1+1, b_1]$ if $u = a_1$) keeps every span $\ge 4$ (innermost shifted span $(d-k) - (c+k-2) = (d-k+1) - (c+k-1) \ge 4$), preserves non-crossingness and $|M^*|$, and changes $\sum(i+j)$ by $(u - c) - (2k - 1) < 0$ (or $(w - c) - (2k - 1) < 0$ when $u = a_1$, since $w < b_1 < c$).
7. **`S-GC-OPEN` & `S-GC-UNP` (Grandparent-coupled pair replacement)**: Let $(p, q)$ be a pair, let $u < p$ be an unpaired base or the opener $a_1$ of an `lr(a_1, b_1)` sibling ($b_1 < p$, witness $w \in (a_1, b_1)$) in the parent loop of $(p, q)$, and let $(a, b)$ be a direct child of $(p, q)$ with $P(x_u, x_b)$. Then $p$ cannot pair with $a$ (if $a - p \ge 4$) or with any unpaired $k$ directly inside $(a, b)$ (if $k - p \ge 4$). Indeed, deleting $(p, q)$ and $(a, b)$, freeing $u$ on $[a_1+1, b_1]$ if $u = a_1$, and adding $(u, b)$ together with $(p, a)$ (respectively $(p, k)$) is non-crossing because $u < p < a < k < b < q$, so $(u, b)$ encloses both the freed subtree (if any) and $(p, a)$ / $(p, k)$ while leaving subtrees in $(p, a)$ / $(a, k)$ / $(k, b)$ nested; it preserves $|M^*|$ and changes $\sum(i+j)$ by $u - q < 0$ (or $w - q < 0$) for $(p, a)$, and $(u - a) + (k - q) < 0$ (or $(w - a) + (k - q) < 0$) for $(p, k)$.

The exact context-free loop automaton encoding these constraints has `193,313` reachable states.

## 2. Exact Pairing-Graph Symmetry Quotient (`XOR-1`)

The involution $\phi: \{0,1,2,3\} \to \{0,1,2,3\}$ given by $\phi(y) = y \oplus 1$ swaps $0 \leftrightarrow 1$ ($A \leftrightarrow C$) and $2 \leftrightarrow 3$ ($G \leftrightarrow U$). This is the nontrivial graph automorphism of the Watson-Crick + GU wobble pairing graph ($A\!-\!U \leftrightarrow C\!-\!G$ and $G\!-\!U \leftrightarrow U\!-\!G$), preserves minimum span $j-i \ge 4$, leaves canonical position-tuple tie-breakers unchanged, and commutes with every transition of the loop automaton. Taking the canonical minimum between each raw state and its $\phi$-image reduces the reachable state space from `193,313` to `96,657` exact states while preserving the generating function identically.

## 3. Positive Dinucleotide Tilt and Exact Rational Supersolution

We weight every sequence $x \in \Sigma^n$ by a first-order dinucleotide tilt
$$W_n(x) = \prod_{i=1}^{n-1} \frac{\mathrm{RN}[x_{i-1}][x_i]}{\mathrm{RD}}, \qquad \mathrm{RD} = 10000,$$
where $\mathrm{RN}$ satisfies the $\phi$-invariance $\mathrm{RN}[p][y] = \mathrm{RN}[p \oplus 1][y \oplus 1]$ and
$$\prod_{p=0}^{3}\prod_{y=0}^{3} \mathrm{RN}[p][y] \ge \mathrm{RD}^{16}.$$
Because i.i.d. uniform bases visit all $16$ adjacent nucleotide transitions asymptotically equally often with probability $1$ by the strong law of large numbers, $\liminf_{n \to \infty} \frac{1}{n} \log W_n(X) \ge \frac{1}{16}\sum_{p,y} \log \frac{\mathrm{RN}[p][y]}{\mathrm{RD}} \ge 0$ almost surely. Hence, for any $\epsilon > 0$, $\mathbb{P}(W_n(X) \ge e^{-\epsilon n}) \to 1$.

Setting
$$U = 74, \qquad z = \frac{174271}{1000000}, \qquad q = \frac{40593}{100000},$$
we verify numerically using floating-point Kleene iteration and then **certify in exact arbitrary-precision Python integer arithmetic** (`verify_exact_integer`) at $S = 2^{48}$ scaling that $Y \in \mathbb{Z}_{\ge 0}^{96657 \times 4}$ with $Y_{0,0} > 0$ satisfies every state inequality $F(Y) \le Y$ over denominator $D = 16 \cdot \mathrm{RD} \cdot \mathrm{ZD}^2 \cdot S$. Thus the expected weighted canonical partition sum $\mathbb{E}[W_n(X) u^{|M^*(X)|}]$ grows at most as $O(z^{-n})$ at $u = U$. Since $U^q z > 1$ (checked exactly as $74^{40593} \cdot 174271^{100000} > 1000000^{100000}$), Markov's inequality implies $\mathbb{P}(|M^*(X)| \ge q n) \to 0$ exponentially, establishing $\beta \le \frac{40593}{100000} = 0.40593$.

## 4. Reproducibility and Self-Tests

Running `python3 -I run.py` verifies:
1. Pairing-graph involution invariance and product bound $\prod \mathrm{RN} \ge \mathrm{RD}^{16}$, plus exact $74^{40593} \cdot 174271^{100000} > 1000000^{100000}$.
2. Floating-point Kleene fixed-point computation (`96,657` states) and exact integer supersolution verification $F(Y) \le Y$.
3. Exact Nussinov DP (`canonical_nussinov`) on 350 seeded random sequences ($6 \le n \le 28$), confirming every canonical structure passes both `direct_rules_ok` and `trace_aut`.
4. Exact equivalence `direct_rules_ok == trace_aut` on 1,500 seeded non-crossing random / perturbed structures ($6 \le n \le 18$).
5. Exact `Fraction` power-series match between brute-force $4^n$-sequence enumeration of `direct_rules_ok` and the `XOR-1`-reduced automaton recurrence for all $1 \le n \le 6$ at $u = 3$.
