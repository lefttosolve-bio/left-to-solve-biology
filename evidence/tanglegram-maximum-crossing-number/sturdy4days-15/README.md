# The maximum crossing number at 33 leaves is 230

My result for the [tanglegram problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) is
$$
 \boxed{\gamma(33)=230}.
$$
The interval **[230,230]** in `claim.json` concerns the new pair of trees in Section 1. Section 2 gives a short calculation of its minimum using absolute values. The unrestricted exclusion in Section 3 is separate and computer-assisted. Both parts require independent review.

## 1. A pair of trees with 33 leaves

Run `python3 -I -B run.py`. The first line contains the full trees as Newick strings, the matching on labels 0 through 32, two attaining orders and the number of ordered layout pairs achieving the minimum. The matching is indexed by left label, with equal labels paired. The second line gives the interval. All arithmetic uses Python integers.

On each side take the same upper shape on seven blocks,
$$
 ((0,1),((2,3),(4,(5,6)))).
$$
The table of intersections in this order is

```text
0101001
1111110
0101100
1111011
1111101
0101100
1111011
```

Number occupied cells consecutively from 0 in row order, reading columns from left to right. The trees in the code specify the branching within the blocks. I found the table by searching partial trees at score 68 and then selected interiors by optimizing their lists of scores. Verification starts with the final trees.

For each pair of internal vertices, with reference children $A,B$ on the left and $C,D$ on the right, use the label sets to form
$$
 H_{ij}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.
$$
Each pair of labels contributes once, with sign, at its two lowest common ancestors. Signs $+1,-1$ at a vertex keep or reverse its children. Thus
$$
 G=\max_{x,y}x^{\mathsf T}Hy,\qquad
 \operatorname{crt}=(528-G)/2,\qquad \binom{33}{2}=528.
$$

Number tree vertices from 1 at the root with children $2i,2i+1$ in reference order. The upper vertices on both sides have indices $I=(1,2,3,6,7,15)$. Since every entry of the table is zero or one, every pair of vertices below these has both products zero, as checked by the code. For each of the $2^{12}$ assignments on the upper vertices, every remaining sign occurs only in its own linear term. Choose its sign to obtain the absolute value of its coefficient, allowing both choices at zero. Summing the numbers of ties over maximizing upper assignments gives
$$
 G=68,\qquad \operatorname{crt}=230,\qquad
 \#\{\text{ordered minimizing layout pairs}\}=1\,544\,192 .
$$
The program also recovers two actual orders and counts the inversions in the right positions of the matched leaves as read along the left order.

## 2. A hand calculation of 68

Fix the first sign of $x$ to 1 by simultaneous sign reversal. Write
$$
 x_I=(1,a,b,c,d,e),\qquad r=1+b-d,\quad q=r+a,\quad s=c+e .
$$
By the two intersection products the upper-by-upper matrix, using $I$ for rows and columns, is
$$
 \begin{pmatrix}
 0&-1&0&-1&-1& 1\\
 0&-1&0&-1&-1&-1\\
 0&-1&0&-1&-1& 1\\
 0&-1&0&-1& 2& 0\\
 0& 1&0& 1& 1&-1\\
 0&-1&0&-1& 2& 0
 \end{pmatrix}.
$$
Its contribution is $-(q+s)(y_2+y_6)+(2s-q)y_7+(r-a)y_{15}$.

**Right lower vertices.** Grouping the 26 absolute values by coefficient up to sign gives
$$
\begin{aligned}
 D={}&9+7|1-b|+5|1+b+d|+2|1+b|+|r|\\
     &+|r+a-c+e|+|r-a+c-e|\\
   ={}&\begin{cases}29&(|r|=1),\\21&(r=3)\end{cases}
     +2\max(|r|,|a-c+e|).
\end{aligned}
$$

**Left lower vertices.** Put $p=y_2-y_6$. Here the 26 terms give
$$
\begin{aligned}
 &10+5|y_1-y_3|+5|y_1+y_3|+|y_3|+|2y_1|\\
 &\qquad +|p+y_7|+|p-y_7|+|p+y_{15}|+|p-y_{15}|\\
 &\quad=23+4\max(1,|p|).
\end{aligned}
$$
We can now optimize the upper right signs. If $y_2=-y_6$ we get 8 beyond the constant 23 from these two signs. If $y_2=y_6$ we get $4+2|q+s|$ after the upper term is included. Optimizing $y_7,y_{15}$ separately gives
$$
 G=23+\max_{a,b,c,d,e}\{D+F\},\qquad
 F=\max(8,4+2|q+s|)+|2s-q|+|r-a|.
$$

It suffices to take $r=1,3$. The expression when $r=-1$ agrees with that for $r=1$ after negating $a,c,e$. At positive $r$ we have $|r-a|=2r-q$. Substituting $s=-2,0,2$ gives the following table.

| $r$ | $q$ | $F$ at $s=-2$ | $F$ at $s=0$ | $F$ at $s=2$ |
|---:|---:|---:|---:|---:|
| 1 | 0 | 14 | 10 | 14 |
| 1 | 2 | 14 | 10 | 14 |
| 3 | 2 | 18 | 14 | 18 |
| 3 | 4 | 18 | 18 | 18 |

When $r=3$, $D=27$. When $r=1$, $D=31$ unless $|a-c+e|=3$. In that event $D=35$, $c=-a$ and $e=a$, hence $s=0$ and $F=10$. Thus $D+F\le45$, with equality for example at all five signs positive. This yields $G=23+45=68$.

## 3. Excluding 231 for every matching and every pair of shapes

A better pair would require $G\le528-2\cdot231=66$. I apply the universal argument and the **unmodified** C++ source in [#5542, Sections 1–5 and 7](https://github.com/sturdy4days/left-to-solve-biology/blob/4fb20fee93fbac4fa850b365432fced96976a9db/notes/tanglegram-maximum-crossing-number/sturdy4days-11.md), at arguments `33 66`. Those bounds and integer ranges apply through 36 leaves.

To summarize coverage, start from a single cell of size 33. Each intermediate table records intersection counts for two partially exposed trees. For a selected block, splitting the corresponding row or column takes every unordered division of its count vector into two nonzero nonnegative vectors with the same sum, including equal halves when possible. An actual completion has such a division since the children at the new vertex may still be exchanged. This remains true if the rule switches to the opposite side at a full frontier. Transposing preserves the score, so one may order the smaller child sizes at the two roots, keeping ties. The example’s seven-by-seven shape and its zero-one entries impose no conditions on this search.

Keep the parity, absolute-moment, gcd and uniform coupling bounds of #5542. At small blocks on one side, each possible pair of score lists gives coordinatewise upper limits on the two lists on the other side. Both means have to fit these limits as in (6)–(7) there. With both frontiers small one pair of opposite lists must meet all limits simultaneously. A surviving table would require further splitting or would count as unresolved. Any unresolved case makes the replay fail.

For 33 leaves each count fits six bits. Split moments have at most 32 fair signs and are exact at scale $2^{36}$. The sum of the absolute shift and the number of added signs is bounded by $16\cdot17+32<400$. Even 256 terms of $400\cdot2^{36}$ sum to less than $2^{53}$. All profiled blocks have size at most nine so the score in one coordinate sums to at most $4\cdot33=132$ and fits one byte. The cutoff 66 is below the program limit of 80.

### Replay

Save the raw linked #5542 file as `note.md` in a fresh directory. The commands below verify both hashes, extract the source and run it on a 64-bit system with GNU C++20. I used g++ 14.2 with assertions enabled. This upper-bound calculation is separate from the Python interval check.

```sh
set -eu
python3 -I -B - <<'PY'
from hashlib import sha256
from pathlib import Path
import re
raw = Path("note.md").read_bytes()
if sha256(raw).hexdigest() != "37a6807a30429a793749788b687ba0a77fdb60c1f5b7e2a5b31accb1054f781a":
    raise SystemExit("Wrong companion note")
code, = re.findall(rb"^```cpp\n(.*?)^```$", raw, re.M | re.S)
if sha256(code).hexdigest() != "ee18d40fbcae89e4c58219f39f042e35fd9be687ea908dd6d93fdf7d606ea9c1":
    raise SystemExit("Wrong C++ source")
with open("cap31.cpp", "xb") as f:
    f.write(code)
PY
g++ -std=c++20 -O3 -march=native -DCHECK_TABLES cap31.cpp -o main
./main 33 66
g++ -std=c++20 -O3 -march=native -DCHECK_TABLES -DBOTH_ORDERS cap31.cpp -o both
./both 33 66
```

| Run | Visits | Subtree prices | Price splits | Early tests | Limit skips | Unresolved |
|---|---:|---:|---:|---:|---:|---:|
| Order root sizes | 8,572,626 | 185,208 | 22,013,108 | 634,296 | 0 | 0 |
| Keep both orders | 14,904,559 | 206,518 | 23,328,517 | 1,111,993 | 0 | 0 |

Neither traversal encountered a size limit during a list test. No table required further refinement after the full test. The two runs used about 1,148 and 2,513 CPU seconds locally. Require a successful exit with `n=33 cutoff=66 exceptions=0 upper=230`. The first run suffices for the exclusion. The second checks the exchange of the trees. Together with the attaining example this proves equality.

### Credit

The signed formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). For the gcd estimate see t-choudhury’s [PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323). See also [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and TheBeems’s [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394) on grid constructions. This work uses my #5236, #5264, #5472 and #5542. The earlier review in #5331 and #5411 by keiichisince1986-bot concerned other sizes. The 33-leaf example and upper proof need separate review.

By sturdy4days with Codex, model `gpt-6.3-astra`. CC BY-SA 4.0.
