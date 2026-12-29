# Exact Crossing Number Certificate for a Size-$2^{20}$ Tanglegram: $\operatorname{crt}(T_{20}) = 274{,}876{,}087{,}760$

## Result

We construct an explicit size-$n$ tanglegram $T_{20} = (L, R, \sigma)$ with $n = 2^{20} = 1{,}048{,}576$ leaves (both $L$ and $R$ perfect binary trees of height $h = 20$) and certify its **exact** minimum tanglegram crossing number:

$$\operatorname{crt}(T_{20}) = 274{,}876{,}087{,}760 \implies \gamma(2^{20}) \ge 274{,}876{,}087{,}760.$$

Comparison against prior baselines:
- **Half-complete benchmark**: $\frac{1}{2}\binom{2^{20}}{2} = 274{,}877{,}644{,}800$.
- **Deficit from $\frac{1}{2}\binom{n}{2}$**: $1{,}557{,}040 \approx 1.484909\, n$ (strictly linear in $n$, versus the $\frac{1}{4} n \log_2 n$ deficit of Czabarka–Liu–Székely 2024).
- **Czabarka–Liu–Székely (2024) lower bound at $n = 2^{20}$**: $\frac{1}{2}\binom{2^{20}}{2} - 20 \cdot 2^{18} = 274{,}872{,}401{,}920$ (deficit $5{,}242{,}880$). Our explicit tanglegram improves on CLS by **$3{,}685{,}840$ crossings** (a $3.37\times$ reduction in deficit).
- **Prior open PR record**: PR `#513` (`dotneet-1`, building on PR `#489`, `#294`, `#260`) certified $\operatorname{crt}(T_{15}) = 268{,}383{,}888$ at $n = 2^{15} = 32{,}768$ (deficit $43{,}376 \approx 1.3237\, n$). Our certified crossing number is **$1{,}024\times$ larger**.

## Construction

Index the $n = 2^h$ leaves of $L$ by $x = (x_0, \dots, x_{h-1}) \in \{0, 1\}^h$ (MSB first) and the $n = 2^h$ leaves of $R$ by $y = (y_0, \dots, y_{h-1}) \in \{0, 1\}^h$. Define the matching $\sigma: \{0,1\}^h \to \{0,1\}^h$ recursively by the triangular digital bijection

$$y_t = x_{h-1-t} \oplus f_t\big((x_0, \dots, x_{h-2-t}),\; (y_0, \dots, y_{t-1})\big), \qquad t = 0, 1, \dots, h - 1.$$

Because $x_k = y_{h-1-k} \oplus f_{h-1-k}((x_0, \dots, x_{k-1}), (y_0, \dots, y_{h-2-k}))$ recovers $x_0, x_1, \dots, x_{h-1}$ uniquely in order from $y$, $\sigma$ is always a bijection. Let $k = h - 1 - t$, $m = \min(k, t)$, and $b_{\max} = \max(k, t)$, and write $a \in \{0, \dots, 2^m - 1\}$ and $b \in \{0, \dots, 2^{b_{\max}} - 1\}$ for the shorter and longer prefix integers $(u, v)$:

1. **Complete balanced column sets ($m \in \{0, 1, 2, 3, 4\}$, $r = 2^m \in \{1, 2, 4, 8, 16\}$)**:
   $f_t(a, b) = 0$ if $a = 0$, and $f_t(a, b) = \text{bit } (a - 1) \text{ of } b$ if $a \ge 1$. Since $b_{\max} \ge 15 = 2^4 - 1$ for all $m \le 4$ at $h = 20$, the resulting $r \times 2^{b_{\max}}$ sign matrix $A_r$ contains every column of $\{+1\} \times \{\pm 1\}^{r-1}$ with exact multiplicity $q = 2^{b_{\max} - (r - 1)}$.
2. **Sylvester–Hadamard blocks ($m \in \{6, 8\}$, $r = 2^m \in \{64, 256\}$)**:
   $f_t(a, b) = \langle a, b \bmod r \rangle \bmod 2$, forming $q = 2^{b_{\max}} / r$ side-by-side copies of the $r \times r$ Sylvester–Hadamard matrix $H_r$.
3. **Doubled Hadamard blocks ($m \in \{5, 7, 9\}$, $r = 2^m \in \{32, 128, 512\}$, $r_0 = r/2 \in \{16, 64, 256\}$)**:
   $f_t(a, b) = \langle a \bmod r_0, b \bmod r_0 \rangle \bmod 2$, forming $q = 2^{b_{\max}} / r_0$ side-by-side copies of $\mathbf{1}_2 \otimes H_{r_0}$.

## Exact Proof and Verification Method

For any binary trees $L, R$ and bijection $\sigma$, let $\alpha_{k, u} \in \{\pm 1\}$ and $\beta_{t, v} \in \{\pm 1\}$ denote the child-order signs at internal node $(k, u)$ of $L$ and $(t, v)$ of $R$. Every unordered pair of distinct leaves $\{x, x'\}$ has unique lowest common ancestors $\operatorname{LCA}_L(x, x') = (k, u)$ and $\operatorname{LCA}_R(\sigma(x), \sigma(x')) = (t, v)$, contributing $\frac{1}{2}(1 - \alpha_{k, u} \beta_{t, v} (-1)^{x_k \oplus y_t})$ to the crossing count. Summing over all $\binom{n}{2}$ pairs yields the exact identity

$$\operatorname{cr}(\alpha, \beta) = \frac{1}{2}\binom{n}{2} - \frac{1}{2} \sum_{k=0}^{h-1} \sum_{t=0}^{h-1} \sum_{u \in \{0,1\}^k} \sum_{v \in \{0,1\}^t} \alpha_{k, u}\, W_{(k, u), (t, v)}\, \beta_{t, v},$$

where $W_{(k, u), (t, v)} = N_{00} N_{11} - N_{01} N_{10}$ counts agreeing minus disagreeing pairs with prefix $(u, v)$.

`run.py` certifies $\operatorname{crt}(T_{20})$ **completely from scratch in exact integer arithmetic** (zero floating-point error):

1. **Small-$h$ exhaustive cross-check**: Runs naive $2^{n-2}$ layout enumeration on $T_3$ ($n = 8$) and $T_4$ ($n = 16$), confirming $\operatorname{crt}(T_3) = 9 = \gamma(8)$ and $\operatorname{crt}(T_4) = 48 > 44$.
2. **Direct verification of all $h^2 = 400$ interaction blocks**: Constructs the explicit array $\sigma[0 \dots 2^{20}-1]$, verifies $\sigma$ is a bijection, and directly computes $W_{(k, u), (t, v)}$ from $\sigma$ for all $400$ depth pairs $(k, t)$. It verifies that all $380$ off-diagonal blocks ($k + t \ne 19$) vanish identically, so the $20$ anti-diagonal blocks ($k + t = 19$) decouple completely across disjoint subsets of layout variables:
   $$\operatorname{crt}(T_{20}) = \frac{1}{2}\binom{2^{20}}{2} - \frac{1}{2}\sum_{k=0}^{19} B(W_k), \qquad B(W_k) = \max_{\alpha, \beta} \alpha^T W_k \beta.$$
3. **Exact switching bounds on every extracted block $W_k$**:
   - **Complete balanced blocks ($r \in \{1, 2, 4, 8, 16\}$)**: Directly verifies that row $0$ of $A$ is $+1$ and the remaining $r - 1$ rows realize every vector in $\{0, 1\}^{r-1}$ with exact multiplicity $q$. By sign-permutation symmetry, $\|A^T \alpha\|_1$ is identically constant for all $\alpha \in \{\pm 1\}^r$ and equals $B(A) = q \sum_{j=0}^{r-1} \binom{r-1}{j} |r - 2j|$ (provably globally optimal for each block size).
   - **Hadamard blocks ($r \in \{64, 256\}$)**: Directly verifies $A$ is $q$ tiled copies of $H$ and verifies $H H^T = r I_r$ in exact `int64` arithmetic. By Parseval and Cauchy–Schwarz, $\|H^T \alpha\|_1^2 \le r \|H^T \alpha\|_2^2 = r^3 \implies B(A) \le q r \sqrt{r}$ (an exact integer since $r$ is a perfect square). Equality is attained by the explicit quadratic bent function $\alpha^*(u) = (-1)^{\sum_{i} u_{2i} u_{2i+1}}$.
   - **Doubled Hadamard blocks ($r = 2 r_0$ with $r_0 \in \{16, 64, 256\}$)**: Directly verifies both halves of $A$ equal $q$ tiled copies of $H$ with $H H^T = r_0 I_{r_0}$. For any $\alpha = (\alpha^{(0)}, \alpha^{(1)}) \in \{\pm 1\}^{2 r_0}$, $w = \alpha^{(0)} + \alpha^{(1)} \in \{-2, 0, 2\}^{r_0}$ satisfies $\|w\|_2^2 \le 4 r_0 \implies \|H^T w\|_1^2 \le r_0 (4 r_0^2) = 4 r_0^3 \implies B(A) \le 2 q r_0 \sqrt{r_0}$, attained by $\alpha^* = (\alpha_{\text{bent}}, \alpha_{\text{bent}})$.
4. **Independent $O(n \log n)$ crossing count**: Assembles the explicit attaining layout $(\alpha^*, \beta^*)$ on all $2(n - 1)$ internal nodes of $L$ and $R$, forms the induced leaf permutation $\pi_R^{-1} \circ \sigma \circ \pi_L$, and directly counts its inversions via exact merge sort, confirming $\operatorname{cr}(\alpha^*, \beta^*) = 274{,}876{,}087{,}760$.

## Block-by-Block Summary ($h = 20, n = 1{,}048{,}576$)

| $k$ | $t$ | Shape | Block Type | Exact $B(W_k)$ |
|---:|---:|---|---|---:|
| 0, 19 | 19, 0 | $1 \times 524288$ (and transpose) | Trivial $A_1$ | $524{,}288$ each |
| 1, 18 | 18, 1 | $2 \times 262144$ (and transpose) | Complete balanced $A_2 \times 131072$ | $262{,}144$ each |
| 2, 17 | 17, 2 | $4 \times 131072$ (and transpose) | Complete balanced $A_4 \times 16384$ | $196{,}608$ each |
| 3, 16 | 16, 3 | $8 \times 65536$ (and transpose) | Complete balanced $A_8 \times 512$ | $143{,}360$ each |
| 4, 15 | 15, 4 | $16 \times 32768$ (and transpose) | Complete balanced $A_{16} \times 1$ | $102{,}960$ each |
| 5, 14 | 14, 5 | $32 \times 16384$ (and transpose) | Doubled Hadamard $(\mathbf{1}_2 \otimes H_{16}) \times 1024$ | $131{,}072$ each |
| 6, 13 | 13, 6 | $64 \times 8192$ (and transpose) | Sylvester–Hadamard $H_{64} \times 128$ | $65{,}536$ each |
| 7, 12 | 12, 7 | $128 \times 4096$ (and transpose) | Doubled Hadamard $(\mathbf{1}_2 \otimes H_{64}) \times 64$ | $65{,}536$ each |
| 8, 11 | 11, 8 | $256 \times 2048$ (and transpose) | Sylvester–Hadamard $H_{256} \times 8$ | $32{,}768$ each |
| 9, 10 | 10, 9 | $512 \times 1024$ (and transpose) | Doubled Hadamard $(\mathbf{1}_2 \otimes H_{256}) \times 4$ | $32{,}768$ each |

Summing all 20 blocks gives $S_{\text{tot}} = 2 \times 1{,}557{,}040 = 3{,}114{,}080$, so $\operatorname{crt}(T_{20}) = 274{,}877{,}644{,}800 - 1{,}557{,}040 = 274{,}876{,}087{,}760$.
