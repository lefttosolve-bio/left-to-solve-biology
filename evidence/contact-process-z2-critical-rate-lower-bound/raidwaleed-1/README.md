# Certified lower bound for `contact-process-z2-critical-rate-lower-bound`

## Claim
$$\lambda_c(\mathbb{Z}^2) \in \left[\frac{1947}{5000},\; 2\right] \qquad \left(\frac{1947}{5000} = \frac{3894}{10000} = 0.3894\right).$$

This strictly improves the merged certified lower bound $389/1000 = 0.389$ (`SpicyTrading-1`) by $+0.0004$.

## Proof Method (Exact Integer Invariant-Measure Linear Form)
Let $\mu$ be any probability measure on $\{0, 1\}^{\mathbb{Z}^2}$ invariant for the contact process on $\mathbb{Z}^2$ at rate $\lambda^* = P/Q$ (recovery rate $1$, infection rate $\lambda^*$ per infected nearest neighbor) and invariant under lattice translations and the $8$-element symmetry group $D_4$. For any finite set $A \subset \mathbb{Z}^2$, set
$$u[A] = \mu(\text{at least one site of } A \text{ is infected}), \qquad u[\emptyset] = 0, \qquad \rho = u[\{(0,0)\}].$$
By translation and $D_4$ invariance, $u[A]$ depends only on the canonical orbit `canon(A)`.

1. **Generator stationarity:** For any finite non-empty $B \subset \mathbb{Z}^2$ and test function $h_B(\eta) = \mathbf{1}[\eta \cap B \neq \emptyset]$, $\int L h_B \, d\mu = 0$ yields
   $$H_B := Q \sum_{x \in B} (u[B \setminus \{x\}] - u[B]) + P \sum_{x \in B} \sum_{\substack{y \sim x \\ y \notin B}} (u[B \cup \{y\}] - u[B]) = 0.$$
2. **Inclusion-exclusion positivity:** For finite disjoint $A, T$ with $T \neq \emptyset$,
   $$g_{A,T} := \mu(\text{all } A \text{ healthy and all } T \text{ infected}) = \sum_{R \subseteq T} (-1)^{|R|+1} u[A \cup R] \ge 0.$$
3. **Union bound:** $0 \le u[A] \le |A|\,\rho$ for every finite $A$.
4. **Exact certificate:** The script `run.py` stores integers $f_B$ (for non-empty $B \subseteq S = \{0,1,2,3\}^2$) and strictly positive integers $a_k > 0$ (for disjoint $A_k, T_k$ inside the two symmetry-distinct boundary windows $S \cup \{(-1,0)\}$ and $S \cup \{(-1,1)\}$, with $T_k \neq \emptyset$). It expands
   $$s = \sum_B f_B H_B + \sum_k a_k g_{A_k, T_k} = \sum_c s_c u[c]$$
   in exact Python integer arithmetic and verifies
   $$\Gamma := s_{\text{single}} + \sum_{c \neq \text{single},\; s_c > 0} s_c |c| < 0.$$
   Since $0 \le s \le \Gamma \rho$ and $\Gamma < 0$, this forces $\rho = 0$. Applying this to the upper invariant measure (which is translation- and $D_4$-invariant) and invoking self-duality of the contact process (Liggett 1985, Ch. VI), the process started from a single infected site dies out at $\lambda^* = P/Q$, proving $\lambda_c(\mathbb{Z}^2) \ge P/Q$.
   The upper endpoint $2$ is the classical Holley–Liggett (1978) bound $\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z}) \le 2$.

## How the Certificate Was Found
The certificate was discovered via a truncated $4\times 4$ union linear program (`UnionModel`: all subsets of the $3\times 4$ block $\cup$ all subsets of $4\times 4$ of size $\le 6$ — `14,493` symmetry classes, `1,211` generator equations, seeded with the $3\times 4$ active inequalities and solved with HiGHS IPM), then rounded to exact integers (`1,197` nonzero equations `F_DATA` on $S = \{0,1,2,3\}^2$, `24,738` strictly positive inclusion-exclusion rows `G_DATA` across the two symmetry-distinct $4\times 4$ boundary windows, yielding exact $\Gamma = -812{,}664{,}946 < 0$). The search code is not part of the proof; `run.py` verifies the certificate from scratch using pure Python 3.12 stdlib integer arithmetic (zero floating point, zero `assert` statements).

## Verification
- Run: `python3 -B run.py` (prints `{"interval": ["1947/5000", "2"]}` in $\sim 2\text{ s}$, `144 KB`).
- Dump decoded certificate JSON: `python3 -B run.py --dump`.
