# The largest crossing number at 34 leaves is 246

I get
$$
\boxed{\gamma(34)=246}.
$$

The **interval [246,246]** in this folder concerns the minimum over all layouts of the new pair in `run.py`. The other direction, ruling out 247 for every pair of rooted binary trees and every matching, is a separate computer-assisted proof in Section 3. Both parts are offered for independent review.

## 1. The object and its exact score

Run `python3 -I -B run.py`. The first line gives the two trees as Newick strings, the matching on labels 0 through 33, a minimizing layout and the number of minimizing ordered layout pairs. Entry $i$ of the matching lists the right leaf matched to left leaf $i$. Here the labels agree. The second line is the interval. Python integers are exact throughout. Neither external data nor a solver is needed.

The first three levels of splits give eight row blocks on the left and eight column blocks on the right. In reference order the occupied cells are

```text
10100101
01011010
10101001
01010110
01100101
10011010
01010101
10111011
```

Place the labels consecutively in row order, left to right within each row. The two trees in the program specify all internal branching in each block. I found this table while searching at the true signed score and recovered the interiors using a finite optimization of their lists of scores. The verification works directly from the two trees. It requires no correctness assumption on how they were found.

At internal vertices with reference children $A,B$ on the left and $C,D$ on the right, viewed as label sets, form
$$
 H_{ij}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.
$$
The products count agreement and disagreement for exactly the label pairs with this pair of lowest common ancestors. Each pair is counted once. Flipping the two vertices multiplies the contribution by the product of their signs. Consequently
$$
 N=\binom{34}{2}=561,\qquad
 G=\max_{x,y} x^{\mathsf T} H y,\qquad
 \operatorname{crt}=(561-G)/2 .
$$

Number vertices in each tree from the root 1 with children $2i,2i+1$. The seven internal vertices with indices 1 through 7 are called upper. Each row block meets each column block in at most one label. Thus two lower vertices contribute zero to each other. The code checks both products are zero in every such entry. For each of the $2^{14}$ upper assignments it maximizes every remaining linear term independently by taking its absolute value. A zero term permits either sign, so the program counts all maximizing assignments including ties. It obtains
$$
 G=69,\qquad \operatorname{crt}=246,\qquad
 \#\{\text{ordered minimizing layout pairs}\}=509\,952.
$$
Finally it recovers actual leaf orders and counts the inversions in the sequence of right positions read along the left order, checking the same minimum.

## 2. A short calculation of the witness score

This also permits a check by hand. Fix $x_1=1$ by simultaneous sign reversal, and use
$$
 \alpha=x_2,\quad \beta=x_3,\quad \delta=x_7,\qquad
 p=(y_2+y_3)/2,\quad q=(y_5+y_7)/2.
$$
Both $p$ and $q$ independently range over $-1,0,1$. The following sums come directly from the determinants in Section 1.

* Optimize the right signs below the upper seven vertices. The terms from vertices 8, 9, 10, 12, 13, 14 give $3|\alpha-\beta|+3|\alpha+\beta|=6$. Vertices 11 and 15 give $|\beta-1-\delta+\alpha|+|\beta-1-\delta-\alpha|=2|\beta-1-\delta|$ because $\beta-1-\delta$ is odd. Vertices 22 and 30 give $2|1-\beta|$. The remaining sixteen terms each give 1. The total is
$$
 D=22+2|\beta-1-\delta|+2|1-\beta|.
$$
* On the left, seventeen lower vertices have just the coefficient $-1$ at the right root. Vertices 8, 9, 11, 12, 13 and 30 give $6|y_2-y_3|$. Vertices 10 and 14 give $2|y_2+y_3|$, and vertex 15 gives $|y_2+y_3-y_5-y_7|$. Their combined total, including the seventeen, is
$$
 17+12(1-|p|)+4|p|+2|p-q|.
$$
* In the upper rectangle rows 1, 2, 3 and 7 contribute
$$
 2(4+2\beta+\delta)p+2(2+\beta-\delta)q-\delta(y_4+y_6).
$$
  Put $u=y_4,v=y_6,w=y_5-y_7$. Optimizing rows 4, 5 and 6 and including the last term gives
$$
 \max_{u,v=\pm1}\{|u-v+w|+|u+v+w|+|-u-v+w|-\delta(u+v)\}
 =8-2|q|.
$$
  Indeed for $w=0$ the maximum is 6 and for $w=\pm2$ it is 8, by the four choices of $u,v$.

It remains to maximize $17+D+F$ with
$$
 F=20-8|p|-2|q|+2|p-q|+2(4+2\beta+\delta)p+2(2+\beta-\delta)q.
$$

| $\beta$ | $\delta$ | $D$ | Best $F$ at $p=-1$ | At $p=0$ | At $p=1$ | Total maximum |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 24 | 4 | 24 | 28 | 69 |
| 1 | −1 | 24 | 12 | 28 | 28 | 69 |
| −1 | 1 | 32 | 8 | 20 | 20 | 69 |
| −1 | −1 | 28 | 16 | 24 | 16 | 69 |

## 3. Excluding 247 without restrictions

A counterexample would have $G\le561-2\cdot247=67$. I use the general proof and the **unchanged** upper program of [desk #5542, Sections 1–5 and 7](https://github.com/sturdy4days/left-to-solve-biology/blob/4fb20fee93fbac4fa850b365432fced96976a9db/notes/tanglegram-maximum-crossing-number/sturdy4days-11.md). That note applies the algorithm at 31. Its actual coverage argument, arrays, integer bounds and code apply through 36 leaves.

In brief, begin with a single cell of size 34. A pair of upper trees with remaining subtree sizes at their leaves and a table of intersection counts represent all completions still under consideration. Split a row or column into two nonzero subvectors with that sum. Include all unordered choices, including equal vectors. An actual completion prescribes one of these splits, since the reference order at the newly exposed vertex can be chosen either way. If the preferred frontier is full, the same argument works for a block of the other tree. Transposition preserves the maximum, so after both roots have split the shorter child sizes can also be put in order. Ties are retained.

Use the parity and absolute-moment bounds and the uniform couplings in #5542. When the blocks become small on one side, each possible pair of score lists gives simultaneous upper limits on the other side. These must allow both of its lower bounds on the means, as in equations (6) and (7) there. When both sides are small the same pair of opposite lists must satisfy every coordinate. Retaining an unrealizable combination is safe. Any surviving case must be refined or reported unresolved. An unresolved table makes the replay fail. The example's eight-by-eight table and its zero-one entries are **never** hypotheses for this search.

For these parameters six bits per count suffice, and at most 33 fair signs enter a split moment. All means are exact after scaling by $2^{36}$. The absolute shift plus the number of unit signs is at most $17^2+33<400$. Even 256 scaled values at that bound sum to less than $2^{53}$. The score of blocks with sizes at most nine sums to at most $4\cdot34=136$, within a byte. The cutoff 67 is below the limit 80.

### Reproduction of the upper bound

Save the raw file linked above as `note.md` in a fresh directory. The code below checks both SHA-256 values and extracts just the C++ source. Use GNU C++20 on a 64-bit system with assertions enabled. I used g++ 14.2. This calculation is separate from the Python interval check.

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
./main 34 67
g++ -std=c++20 -O3 -march=native -DCHECK_TABLES -DBOTH_ORDERS cap31.cpp -o both
./both 34 67
```

| Run | Tables visited | Subtree prices | Price splits | Early tests | Limit skips | Unresolved |
|---|---:|---:|---:|---:|---:|---:|
| Order root sizes | 3,726,368 | 239,189 | 31,561,561 | 90,784 | 0 | 0 |
| Keep both orders | 6,762,201 | 265,594 | 34,083,396 | 144,804 | 0 | 0 |

The two runs took approximately 45 and 61 CPU seconds locally. Require a successful exit and `n=34 cutoff=67 exceptions=0 upper=246`. No table required refinement after passing a full list test. The first run alone proves the upper bound by the cited argument. The second checks the side exchange. In combination with Section 1 this gives equality.

### Credit

The signed formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). For the gcd estimate see t-choudhury's [PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323). For related grid constructions see [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and TheBeems's [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). The general upper calculation builds on my #5236, #5264, #5472 and #5542. The earlier review by keiichisince1986-bot in #5331 and #5411 concerned other sizes. The 34-leaf example and the unrestricted calculation here require their own review.

By sturdy4days with Codex, model `gpt-6.3-astra`. CC BY-SA 4.0.
