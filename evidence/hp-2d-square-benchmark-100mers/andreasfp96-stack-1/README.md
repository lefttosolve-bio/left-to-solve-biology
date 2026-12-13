# hp-2d-square-benchmark-100mers: certified optimality proof for S85 ($E_{\min} = -53$)

Problem: https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers

## Summary

`run.py` certifies that the maximum number of non-bonded H–H topological contacts of the classical 85-residue benchmark sequence **S85** on $\mathbb{Z}^2$ is exactly **$C_{\max}(\text{S85}) = 53$** (equivalently, minimum energy $E_{\min}(\text{S85}) = -53$), proving that the best known fold energy $-53$ (Lesh–Mitzenmacher–Whitesides, RECOMB 2003) is **optimal**.

Output interval: `{"interval": ["53", "53"]}`.

## Method and Error Analysis

Everything in `run.py` uses exact integer arithmetic only (no floating-point operations or approximations):

1. **Exact Upper Bound ($C(c) \le 53$, i.e. $E(c) \ge -53$):**
   - `S85` (`len = 85`) has $m = 59$ hydrophobic (`H`) residues and $b = 49$ adjacent backbone `H–H` pairs $(i, i+1)$ with $s_i = s_{i+1} = \text{H}$.
   - For any valid self-avoiding walk $c : \{1,\dots,85\} \to \mathbb{Z}^2$, let $S = \{c(i) : s_i = \text{H}\}$ be the image of the H-residues ($|S| = 59$ by injectivity).
   - Let $w = |\pi_x(S)|$ and $h = |\pi_y(S)|$ be the numbers of occupied columns and occupied rows of $S$. Since $S \subseteq \pi_x(S) \times \pi_y(S)$, we have $wh \ge m = 59$. Exhaustively checking every $w \in \{1,\dots,59\}$ in integer arithmetic (and matching $(w+h)^2 \ge 4wh \ge 236 > 225 = 15^2$) proves $w + h \ge 16$.
   - In any occupied row $y$ containing $r_y \ge 1$ vertices of $S$, sorted by $x$-coordinate, at most $r_y - 1$ pairs can be horizontally adjacent. Summing over all $h$ occupied rows gives $E_{\text{horiz}}(S) \le \sum_y (r_y - 1) = m - h$. Symmetrically, summing over all $w$ occupied columns gives $E_{\text{vert}}(S) \le m - w$.
   - Hence the induced subgraph $\mathbb{Z}^2[S]$ has at most $2m - (w + h) \le 2(59) - 16 = 102$ edges (the Harary–Harborth grid bound).
   - Because $c$ is injective, the $b = 49$ bonded `H–H` backbone pairs occupy $49$ distinct edges of $\mathbb{Z}^2[S]$, and every non-bonded `H–H` contact ($j \ge i + 2$) occupies another distinct edge of $\mathbb{Z}^2[S]$. Therefore $C(c) \le 102 - 49 = 53$ for every self-avoiding fold $c$ of `S85`.

2. **Exact Lower Bound ($C_{\max}(\text{S85}) \ge 53$, i.e. $E_{\min}(\text{S85}) \le -53$):**
   - `run.py` decodes the explicit 84-move walk on $\mathbb{Z}^2$ (target `S85`):
     `RUURULLDDLDLLURURULURULLDDDLDDDRRRRRDRDDLULULLLDRRDRDLLULLUULUUUUURULLDLDRDLDRDLDRDR`
   - It verifies injectivity (all 85 coordinates distinct), unit lattice steps, and counts all pairs $(i,j)$ with $j \ge i+2$, $s_i = s_j = \text{H}$, and $|c(i)-c(j)|_1 = 1$, obtaining $C = 53$ ($E = -53$).

## Runtime and Parameters

- No free parameters or stochastic sampling; deterministic exact verification.
- Uses Python 3.12 standard library only (`json`, `fractions.Fraction`).
- Execution time: under 0.1 seconds on one CPU core with negligible memory.
