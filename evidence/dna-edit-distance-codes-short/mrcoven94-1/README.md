# Quaternary codes of minimum edit distance three

The claimed interval is **120 ≤ E₄(6,3) ≤ 172**. The same program also
proves **364 ≤ E₄(7,3) ≤ 585**. The final JSON line and claim.json refer
only to length six. The upper bounds improve 176 and 614 in
[Abraham Yeung's table](https://abrahamyeung.com/edit-codes/) dated
5 December 2026. Neither interval is claimed to be exact.

The upper bounds hold even for minimum Hamming distance three. Substituting
the differing symbols is one way to edit a word into another of the same
length. Thus every code of minimum edit distance three satisfies the Hamming
condition. It suffices to exclude sizes 173 and 586, since a larger code
would contain a subset of the forbidden size.

## A sum of squares with a known total

Identify the four symbols with two-bit vectors. On one symbol use the four
sign functions $x \mapsto (-1)^{u\cdot x}$ for two-bit vectors $u$, with
the dot product taken modulo two. On words take products of these functions,
one per position. A product's support is the set of positions with nonzero
$u$. For a code $C$ of size $M$ define

$$
B_A = \sum_{\chi\,\text{of support }A}
         \left(\sum_{x\in C}\chi(x)\right)^2,
\qquad B_j^* = \sum_{|A|=j} B_A .
$$

For two symbols, summing the products of their signs over the three
nonconstant functions gives 3 for equal symbols and −1 otherwise.
Expanding the squares therefore gives

$$
B_j^* = \sum_{x,y\in C} K_j(d_H(x,y)),\qquad
K_j(d) = [z^j](1+3z)^{n-d}(1-z)^d .
$$

Use the following weights, indexed from zero. The program evaluates
$P(d)=\sum_j w_j K_j(d)$ exactly and checks constancy for $3\le d\le n$.

| n | weights | P(0) | P(3) through P(n) |
|---|---|---:|---:|
| 6 | 0, 6, 3, 1, 0, 0, 1 | 1782 | −10 |
| 7 | 0, 10, 6, 3, 1, 0, 0, 1 | 9201 | −15 |

There are $M$ diagonal and $M(M-1)$ off-diagonal ordered pairs. For odd
$M$, each of the $3^n$ full-support sign sums is odd, so its square is
at least one. With $k=n-3$ this yields

$$
\sum_{j=1}^k w_j B_j^* \le L =
M P(0)+M(M-1)P(3)-3^n(M\bmod 2).
$$

## Integer projection counts

For a set $S$ of $k$ positions, let $c_z$ count codewords projecting to
pattern $z$ there. Summing products of signs over all four functions per
position gives four for equal symbols and zero otherwise. Removing the
constant term gives

$$
V_S=\sum_{\varnothing\ne A\subseteq S}B_A
=4^k\sum_z c_z^2-M^2\ge v=r(4^k-r),\qquad r=M\bmod 4^k .
$$

Indeed, for any integers of fixed sum, a transfer from a larger entry to
one at least two smaller decreases the sum of squares. The minimum has all
entries equal up to one. This argument also applies to signed counts below.

Put $h_j=w_j/\binom{n-j}{k-j}$ and
$H_S=\sum_{\varnothing\ne A\subseteq S} h_{|A|}B_A$.
Each support occurs in exactly the denominator's number of sets, so
$\sum_S H_S\le L$.

For **length six** and $M=173$, the rates are $3/5,3/4,1$ and $v=855$.
The twenty triples require $\sum_S H_S\ge20(3/5)855=10260$.
The budget is only $9997$. This proves the first upper bound.

## Length seven

Now $M=586$, $k=4$, $v=13468$, $L=249636$ and the rates are
$1/2,3/5,3/4,1$. At position $i$ let its four counts be $m_a$. For the
six unordered pairs of symbols write $d_{ab}=m_a-m_b$ and
$r_{ab}=d_{ab}\bmod64$ in the range 0 through 63. Define

$$
e_i=B_{\{i\}}=\sum_{a<b} d_{ab}^2,\qquad
f_i=\sum_{a<b} r_{ab}(64-r_{ab}).
$$

The first equality with the sum of squares follows from
$4\sum_a m_a^2-M^2$. Swapping a difference's sign leaves both terms
unchanged.

For every four-set $S$ containing $i$, write $c_{az}$ for the counts
with symbol $a$ at $i$ and pattern $z$ on the other three positions.
Apply the projection identity on $S$ and subtract the identity on
$S\setminus\{i\}$. The result is

$$
\sum_{i\in A\subseteq S}B_A
=64\sum_{a<b}\sum_z(c_{az}-c_{bz})^2\ge e_i+f_i .
$$

For each pair, the 64 signed differences sum to $d_{ab}$, so the last
inequality is precisely the integer balancing argument. Consequently the
energy from supports of size at least two containing $i$ within $S$ is
at least $f_i$.

Write $a_S=\sum_{i\in S}e_i$, $T=\sum_i e_i$ and $F=\sum_i f_i$.
Two consequences of the rates are

$$
H_S\ge \tfrac35 v-\tfrac1{10}a_S,\qquad
H_S\ge \tfrac12 v+\tfrac1{20}\sum_{i\in S}f_i .
$$

The first uses $h_j\ge3/5$ for $j\ge2$. The second uses
$h_j-1/2\ge j/20$ for $j\ge2$, since such a support is counted $j$
times when summing the difference inequalities. Each position belongs
to 20 of the 35 four-sets. Summing gives

$$
T\ge T_0=(35(3/5)v-L)/2=16596,\qquad
F\le F_0=L-35v/2=13946 .
$$

### Restricting individual positions and pairs

Let $D_S=H_S-(3v/5-a_S/10)$. These numbers are nonnegative and
$\sum_S D_S\le2(T-T_0)$. Also for every $i\in S$,

$$
D_S\ge \tfrac35(a_S+f_i-v),
$$

because $H_S\ge a_S/2+3f_i/5$. Thus we can sum this lower bound over
any subfamily and compare with the full excess budget.

* Among the 20 sets containing $i$, the mean of $a_S$ is $(T+e_i)/2$.
  Hence $6(T+e_i+2f_i-2v)\le2(T-T_0)$, implying
  $e_i+2f_i\le2v-T_0$.
* Among the 10 sets containing both $i,j$, each other position occurs
  four times. The mean is $(2T+3e_i+3e_j)/5$. Use the larger of the
  two $f$ values. Then
  $6((2T+3e_i+3e_j)/5+\max(f_i,f_j)-v)\le2(T-T_0)$.
  Since $12/5>2$ and $T\ge T_0$, necessarily
  $2T_0+3(e_i+e_j)+5\max(f_i,f_j)\le5v$.

Fixing one symbol and dropping that position gives a length-six Hamming
code of minimum distance at least three, so each count is at most 172.
The program enumerates every sorted quadruple summing to 586 under this
cap. Sorting merely names the counts in increasing order. The individual
inequality leaves 518 distinct pairs $(e_i,f_i)$.

Some position must satisfy $f_i T_0\le e_i F_0$, by summing over all
positions. For each such profile the program tests all 518 profiles for
a second position using the pair inequality. The maximum allowed energy
applies separately to every one of the other six positions.

| e at chosen position | f | maximum other e | upper bound on T |
|---:|---:|---:|---:|
| 4036 | 3132 | 2028 | 16204 |
| 4332 | 2964 | 2028 | 16500 |

Both totals are below 16596. This excludes size 586.

## Reproduction and lower endpoints

Run `python3 -I run.py` with Python 3.12. The program uses standard-library
integers and exact fractions throughout. No rounding, optimizer output,
external data or search heuristics enter the proof. Failed checks raise
exceptions even under optimized Python.

The embedded [120-word code](https://abrahamyeung.com/edit-codes/codes/edit4_n6_d3_size120.txt)
and [364-word code](https://abrahamyeung.com/edit-codes/codes/edit4_n7_d3_size364.txt)
are Abraham Yeung's published constructions with 0123 relabeled ACGT.
The program checks cardinality, uniqueness, alphabet and length, then
computes every pair's unit-cost Levenshtein distance by the prefix
recurrence, taking the minimum over insertion, deletion and match or
substitution. The empty-prefix costs are the other prefix's length.
Both lists and their minimum distances are printed before the final claim.
