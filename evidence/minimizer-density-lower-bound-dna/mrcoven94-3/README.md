# Strict DNA lower bound at $(32, 2)$ and all multiples $(16t, t)$ for $t \ge 2$

For every integer $t \ge 2$, let $n = 17t$ and $\lceil n/2 \rceil \le w \le 16t$, with $k = n - w$.
Every forward sampling scheme on the 4-letter DNA alphabet must charge at least

$$
B_4(n, w) + 6 \cdot 4^{t-1}
$$

contexts out of $4^n$, where $B_4(n, w) = 4^n g_4(w, k)$ is the necklace lower bound of
[Kille et al. (2024)](https://doi.org/10.1093/bioinformatics/btae736).
In particular, exact attainment of the necklace lower bound $g_4(w, k)$ is **impossible** across this entire infinite family of parameters with $k \ge 2$:

| $(w, k)$ | Necklace count $B_4(n, w)$ | Forced extra charges | Strict lower bound |
| --- | ---: | ---: | ---: |
| $(32, 2)$ | 17,361,641,481,138,401,530 | 24 | 17,361,641,481,138,401,554 |
| $(48, 3)$ | 198,847,152,976,977,161,019,427,559,084 | 96 | 198,847,152,976,977,161,019,427,559,180 |
| $(64, 4)$ | 2,562,126,056,816,477,842,547,761,750,074,995,353,060 | 384 | 2,562,126,056,816,477,842,547,761,750,074,995,353,444 |

The exact rational interval in `claim.json`,

```json
{"interval": ["8680820740569200777/147573952589676412928", "1"]}
```

records the certified strict density lower bound for $(w, k) = (32, 2)$:
$17{,}361{,}641{,}481{,}138{,}401{,}554 / 4^{34} = 8{,}680{,}820{,}740{,}569{,}200{,}777 / 147{,}573{,}952{,}589{,}676{,}412{,}928 > g_4(32, 2)$.
Note that these pairs satisfy $2 \le k \le w$, so they lie outside Conjecture 1 ($k \equiv 1 \pmod w$); the exact minimum density at $(32, 2)$ remains open.

This theorem builds directly on the $(16, 1)$ binary obstruction of
[#518, bjquinn-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518)
and replays its entire 0–1 RUP contradiction proof completely self-contained inside `run.py`.
The new step is a general dilation-and-coarse-graining reduction that lifts the binary $(16, 1)$ obstruction to every window width $\lceil 17t/2 \rceil \le w \le 16t$ ($t \ge 2$) and counts $\binom{4}{2} 4^{t-1} = 6 \cdot 4^{t-1}$ pairwise-disjoint DNA necklace classes, each forced to pay at least one extra charge above its necklace target. No structural assumption on the DNA rule (such as binary lifting or minimizer order) is needed.

## 1. Dilation reduction: why spacing the variable letters works

Write a cyclic context of length $n = 17t$ with one letter hidden at position $h$. A forward scheme sees the $n - 1 = w + k - 1$ letters from $h+1$ through $h+n-1$ and returns an offset $x_h \in \{0, \dots, w-1\}$. Its next absolute advance is $1 + x_{h+1} - x_h \in [0, w]$, and a context is charged iff this advance is strictly positive. Over a primitive rotation class of least period $p \mid n$, the advances telescope to $p$, so each class pays at least $\lceil p/w \rceil$ times. Summing over all primitive divisors $p \mid n$ gives the necklace bound $B_4(n, w)$.

Fix an unordered pair of distinct DNA letters $\{u, v\} \subset \{\text{A}, \text{C}, \text{G}, \text{T}\}$ (ordered alphabetically) and any fixed spacer string $D \in \{\text{A}, \text{C}, \text{G}, \text{T}\}^{t-1}$ of length $t - 1$. Encode any nonconstant 17-bit cyclic word $(s_0, \dots, s_{16}) \in \{0, 1\}^{17}$ by replacing bit $s_i$ with $a_i \in \{u, v\}$ and interleaving $D$:

$$
a_0 D\; a_1 D\; \cdots\; a_{16} D.
$$

Exactly one residue class modulo $t$ is nonconstant (since $D$ is fixed identically in every block and $(s_i)$ is nonconstant). Any rotational symmetry of this length-$17t$ circle must preserve the unique nonconstant residue class modulo $t$, so the shift is a multiple of $t$. Since 17 is prime and $(s_i)$ is nonconstant, no nontrivial multiple of $t$ fixes it; hence the circle has full least period $n = 17t$, and since $w \ge \lceil n/2 \rceil$, its necklace target is $\lceil n/w \rceil = 2$.

Now hide variable site $a_i$. The visible window of length $17t - 1$ consists of $D$ followed by the 16 remaining variable letters in cyclic order, each followed by $D$. For fixed $\{u, v\}$ and $D$, this visible window depends only on the 16 visible bits. Given any 4-letter forward scheme $f$, let $x_i \in \{0, \dots, w-1\}$ be its offset at this hole, and define the coarse-grained binary offset

$$
b_i = \lfloor x_i / t \rfloor \in \{0, \dots, 15\}
$$

(valid since $w \le 16t$). This induces a well-defined function on all 16-bit binary windows (including constant windows, since the visible window may have all 16 visible bits equal when the hidden bit differs).

Between two successive variable holes $a_i$ and $a_{i+1}$, the $t$ consecutive DNA steps have individual advances $1 + x^{(r+1)} - x^{(r)} \ge 0$ whose sum telescopes to

$$
J = t + x_{i+1} - x_i \ge 0.
$$

Hence $x_{i+1} \ge x_i - t$, which implies $b_{i+1} = \lfloor x_{i+1}/t \rfloor \ge \lfloor x_i/t \rfloor - 1 = b_i - 1$, so the induced binary advance $1 + b_{i+1} - b_i$ lies in $[0, 16]$ (the induced binary rule is forward at $(16, 1)$!). Moreover, if $J = 0$, then $x_{i+1} = x_i - t$, so $b_{i+1} = b_i - 1$ and the binary advance also vanishes. Equivalently, **every positive binary advance requires at least one positive DNA advance inside its own disjoint block of $t$ DNA steps**. `run.py` exhaustively verifies both inequalities over every valid pair $(x, y)$ for $t \in \{2, 3, 4\}$.

By the $(16, 1)$ binary obstruction below, every binary forward rule charges at least 3 times on some nonconstant length-17 binary circle. The corresponding dilated DNA circle therefore pays at least 3 charges—at least 1 charge strictly above its necklace target of 2. Finally, from any such dilated DNA rotation class, one uniquely recovers:
1. the unique nonconstant residue class modulo $t$,
2. the unordered pair $\{u, v\}$ appearing in that residue class, and
3. the spacer string $D$ read immediately after any site of that residue class.

Thus the $\binom{4}{2} 4^{t-1} = 6 \cdot 4^{t-1}$ choices of $(\{u, v\}, D)$ produce pairwise-disjoint families of length-$17t$ DNA necklace classes, each forced to pay at least 1 excess charge above its target. Adding these disjoint excesses to the necklace lower bound on all remaining classes yields $\ge B_4(n, w) + 6 \cdot 4^{t-1}$.

## 2. Binary $(16, 1)$ obstruction and self-contained RUP verification

The binary lemma from `#518` states that no binary forward rule at $(16, 1)$ can pay at most 2 charges on every nonconstant length-17 circle. Suppose for contradiction that every nonconstant circle pays exactly 2 charges. Since each advance is at most 16, a positive advance changes the selected absolute site modulo 17, so two charges on a closed 17-circle visit exactly two selected sites; whenever one is hidden, the other must be selected.

Using threshold variables $Z(u, j) \equiv [b(u) \ge j]$ ($1 \le j \le 15$, numbered $15u + j$) and site-selection variables $R_p$ (numbered $15 \cdot 2^{16} + X_p$ for pointed circle $X_p$), `inequalities()` generates all 8,781,704 necessary 0–1 linear disjunctions (threshold monotonicity, forwardness $Z(U_h, j+1) \implies Z(U_{h+1}, j)$, and the two-site implications). Embedded directly in `run.py` as compressed Base85/XZ streams are:
- `MASK_B85`: selects the 156,360 clauses used in the proof (dropping clauses only weakens the system; SHA-256 `9f286b5f4ac5766ce6523980957b1f50e7b41b76a01c8af2ac019d000508d7aa`).
- `PROOF_B85`: the reverse unit propagation (RUP) clause derivation ending in contradiction.

`contradiction(mask, proof)` verifies every single derived clause by pure integer watched-literal RUP propagation with zero external SAT solver dependencies.

## 3. Reproduction and credits

Run `python3 -I run.py` on Python 3.12 (standard library only, pure exact integer arithmetic, zero floats, `-O`/`-OO` rejected). The program independently replays the full RUP contradiction, checks the dilation inequalities for $t \in \{2, 3, 4\}$, verifies the exact necklace counts and excesses, and emits the reduced rational interval `{"interval": ["8680820740569200777/147573952589676412928", "1"]}` for $(32, 2)$.

Credits:
- Kille, Groot Koerkamp, McAdams, Liu, and Treangen (2024) for the necklace lower bound $g_4(w, k)$.
- [#518, bjquinn-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518) (commit `35fbcea2df232e981750e2eef93984af98b49af1`) for the $(16, 1)$ binary obstruction and embedded `MASK`/`PROOF` streams replayed inside `run.py`.
- Prior DNA minimizer contributions on this problem: [#46, sobrien032-5](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46), [#407, bjquinn-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/407), [#423, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/423), [#477, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), [#523, bjquinn-7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/523), and [#524, bjquinn-8](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/524).
