# Exact determination: $A_4^{\mathrm{GC,RC}}(16, 13, 8) = 5$

This contribution closes the open reverse-complement cell $(n, d, w) = (16, 13, 8)$ in the [Gaborit–King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html), where the entry is listed as `5m` without an optimality mark (neither King's Johnson/Plotkin bounds nor Delsarte linear programming on the constant-GC association scheme rule out $6$ words; both yield an upper bound of $6$).

We prove the exact value
$$A_4^{\mathrm{GC,RC}}(16, 13, 8) = 5,$$
and in fact the stronger unconstrained reverse-complement upper bound $A_4^{\mathrm{RC}}(16, 13) \le 5$, outputting the exact certified interval `["5", "5"]`.

## 1. Lower bound: $A_4^{\mathrm{GC,RC}}(16, 13, 8) \ge 5$

An explicit $5$-word code over $\{A, C, G, T\}^{16}$ is embedded in `run.py`:

```text
CACAACCAGCTCTACT
TCGTCACTGTCATCTC
ACCCCCAGACATGTTA
AGGGTTTAGACCGGAA
CTAGGACGAAGGAAAC
```

`run.py` checks in exact integer arithmetic that:
- all $5$ words have length $16$, use only `{A, C, G, T}`, and have exact GC-content $8$;
- adjoining the $5$ Watson–Crick reverse complements yields $10$ distinct words whose $\binom{10}{2} = 45$ unordered pairs all have Hamming distance $\ge 13$ (covering pairwise distances $d_H(x, y) \ge 13$ and reverse-complement distances $d_H(x, \overline{y}^{\,R}) \ge 13$ including $x = y$).

## 2. Upper bound: $A_4^{\mathrm{GC,RC}}(16, 13, 8) \le A_4^{\mathrm{RC}}(16, 13) \le 5$

Suppose for contradiction that there exists a reverse-complement code $C = \{x_1, \dots, x_6\} \subseteq \{A, C, G, T\}^{16}$ of size $M = 6$ with minimum Hamming distance $d \ge 13$ (even ignoring GC-content). Let $y_i = \overline{x_i}^{\,R}$ and $D = C \cup \overline{C}^{\,R} = \{x_1, y_1, \dots, x_6, y_6\}$. Because $d_H(x_i, y_j) \ge 13 > 0$, $C$ and $\overline{C}^{\,R}$ are disjoint, so $|D| = 12$, and every pair of distinct words in $D$ agrees in at most $16 - 13 = 3$ positions.

### Step 2.1. Plotkin and mate-parity equality (`192 == 192`)

Let $A(u, v) = 16 - d_H(u, v)$ be the number of agreeing coordinates. For each mate pair $(x_i, y_i)$ and each mirror pair of indices $\{p, 15 - p\}$ ($0 \le p \le 7$), Watson–Crick complementation $\overline{\cdot}$ is an involution, so
$$(x_i)_p = (y_i)_p \iff (x_i)_p = \overline{(x_i)_{15 - p}} \iff (x_i)_{15 - p} = \overline{(x_i)_p} = (y_i)_{15 - p}.$$
Thus each mirror pair contributes $0$ or $2$ agreements to $A(x_i, y_i)$, so $A(x_i, y_i)$ is even. Since $A(x_i, y_i) \le 3$, we have $A(x_i, y_i) \le 2$ for every $i \in \{1, \dots, 6\}$. Summing over all $\binom{12}{2} = 66$ unordered pairs in $D$ ($6$ mate pairs and $60$ non-mate pairs) gives
$$\sum_{\{u, v\} \subset D} A(u, v) \le 6 \cdot 2 + 60 \cdot 3 = 192.$$

On the other hand, in any single column $j \in \{0, \dots, 15\}$, let $(n_{j,A}, n_{j,C}, n_{j,G}, n_{j,T})$ be the four letter counts among the $12$ words of $D$ (summing to $12$). Exhaustive enumeration of all $\binom{15}{3} = 455$ weak compositions of $12$ into $4$ parts in `run.py` certifies that
$$\sum_{L \in \{A, C, G, T\}} \binom{n_{j,L}}{2} \ge 12,$$
with **unique** minimizer $(n_{j,A}, n_{j,C}, n_{j,G}, n_{j,T}) = (3, 3, 3, 3)$. Summing over all $16$ columns gives $\sum_{\{u,v\} \subset D} A(u, v) \ge 16 \cdot 12 = 192$.

Therefore equality holds in every inequality simultaneously:
1. Every column $j \in \{0, \dots, 15\}$ of $D$ has exact histogram $(3, 3, 3, 3)$.
2. Every mate pair satisfies $A(x_i, y_i) = 2$.
3. Every non-mate pair satisfies $A(x_i, x_j) = 3$ and $A(x_i, y_j) = 3$ for all $i \ne j$.

### Step 2.2. Mod-8 antisymmetric orthogonal-vector contradiction

For each $i \in \{1, \dots, 6\}$ and mirror pair $p \in \{0, \dots, 7\}$, put $a_{i,p} = (x_i)_p$ and $c_{i,p} = (y_i)_p = \overline{(x_i)_{15 - p}}$, and define the integer vector $W_i \in \mathbb{Z}^{8 \times 4} = \mathbb{Z}^{32}$ by
$$W_i(p, L) = [a_{i,p} = L] - [c_{i,p} = L] \in \{-1, 0, 1\}.$$
Because complementation is bijective and involutive, for every mirror pair $p$ and all $i, j \in \{1, \dots, 6\}$,
$$\sum_{L \in \{A, C, G, T\}} W_i(p, L)\, W_j(p, L) = \bigl([(x_i)_p = (x_j)_p] + [(x_i)_{15-p} = (x_j)_{15-p}]\bigr) - \bigl([(x_i)_p = (y_j)_p] + [(x_i)_{15-p} = (y_j)_{15-p}]\bigr).$$
(This finite identity is also checked exhaustively over all $4^4 = 256$ quadruples in `run.py`.) Summing over $p = 0, \dots, 7$ yields
$$W_i \cdot W_j = A(x_i, x_j) - A(x_i, y_j) = \begin{cases} 16 - 2 = 14 & \text{if } i = j, \\ 3 - 3 = 0 & \text{if } i \ne j. \end{cases}$$
Consequently, the $6$ vectors $W_1, \dots, W_6$ are pairwise orthogonal in $\mathbb{Z}^{32}$, so
$$\left\|\sum_{i=1}^6 W_i\right\|^2 = \sum_{i=1}^6 W_i \cdot W_i + \sum_{i \ne j} W_i \cdot W_j = 6 \cdot 14 + 0 = 84 \equiv 4 \pmod 8.$$

On the other hand, for every coordinate $(p, L) \in \{0, \dots, 7\} \times \{A, C, G, T\}$,
$$S(p, L) := \sum_{i=1}^6 W_i(p, L) = \sum_{i=1}^6 \bigl([a_{i,p} = L] - [c_{i,p} = L]\bigr) \equiv \sum_{i=1}^6 \bigl([a_{i,p} = L] + [c_{i,p} = L]\bigr) = n_{p, L} = 3 \equiv 1 \pmod 2.$$
Every entry $S(p, L)$ is an odd integer, so $S(p, L)^2 \equiv 1 \pmod 8$. Summing over all $8 \times 4 = 32$ coordinates gives
$$\left\|\sum_{i=1}^6 W_i\right\|^2 = \sum_{p=0}^7 \sum_{L \in \{A, C, G, T\}} S(p, L)^2 \equiv 32 \cdot 1 \equiv 0 \pmod 8,$$
contradicting $84 \equiv 4 \pmod 8$.

Hence $A_4^{\mathrm{GC,RC}}(16, 13, 8) \le A_4^{\mathrm{RC}}(16, 13) \le 5$, which combined with the explicit $5$-word witness establishes $A_4^{\mathrm{GC,RC}}(16, 13, 8) = 5$.

## Error Analysis & Reproducibility

Every calculation in `run.py` uses exact Python arbitrary-precision integers (zero floating-point operations, zero external data, deterministic execution in $< 0.1$ s on a single core).

## References

- O. D. King, *Bounds for DNA codes with constant GC-content*, Electron. J. Combin. 10 (2003), R33, arXiv:math/0306197.
- P. Gaborit and O. D. King, *Linear constructions for DNA codes*, Theor. Comput. Sci. 334 (2005), 99–113; tables at https://rambutan.umassmed.edu/king/dnacodes.html.
