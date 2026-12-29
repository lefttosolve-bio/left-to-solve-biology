# At 35 leaves the largest tanglegram crossing number is 260

I obtain
$$
\boxed{\gamma(35)=260}.
$$

The interval **[260,260]** in `claim.json` belongs to the new explicit pair in Section 1. Section 2 checks that minimum with two short sign calculations. Section 3 and the separate C++ replay in Section 4 give the universal upper bound, covering arbitrary binary shapes and matchings. They require independent review as a computer-assisted proof.

## 1. A complete five-by-seven example

Use labels $7i+j$ for $0\le i<5$ and $0\le j<7$, matching equal labels. The left tree has a subtree for each row and the right tree a subtree for each column. The shapes on the rows and columns respectively are
$$
 ((0,1),(2,(3,4))),\qquad ((0,1),((2,3),(4,(5,6)))).
$$
The interiors are specified in `run.py`. Run `python3 -I -B run.py`. It prints both full trees in Newick notation, the identity matching indexed from 0, two attaining orders and the number of ordered minimizing layout pairs. The last line gives the interval. I found the interiors by looking for trees whose lists of scores add to a small maximum. The check uses just the trees and Python integer arithmetic.

Take an internal vertex on each side, with reference child sets $A,B$ and $C,D$. Write
$$
 H_{ij}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.
$$
The two products count agreement and disagreement over label pairs having precisely these two lowest common ancestors. Every pair is counted exactly once. With signs $+1$ for keeping the reference order and $-1$ for swapping, the signed sum is agreement minus disagreement. Thus
$$
 G=\max_{x,y}x^{\mathsf T}Hy,\qquad
 \operatorname{crt}=\frac{\binom{35}{2}-G}{2}=\frac{595-G}{2}.
$$

Call a vertex upper if it lies strictly above the row or column subtrees. Every intersection of a row with a column has size one. Consequently the lower-by-lower rectangle of $H$ vanishes. In the upper-by-upper rectangle the two products are equal, since a union of $r$ rows meets a union of $s$ columns in $rs$ labels. The code checks both facts.

Only two disjoint sets of variables interact. For fixed left upper signs, each right lower sign may be optimized separately, giving the absolute value of its coefficient. Sum them to get $D$. For fixed right upper signs, do the same with left lower signs to get $E$. We need $\max D+\max E$. Each group admits simultaneous reversal of all its signs, so fix its upper root to $+1$ and double the counts. A zero coefficient permits both signs. The code checks $2^3+2^5=40$ patterns, reconstructs a pair of leaf orders and directly counts 260 inversions using the right positions in left order.

## 2. A hand check including multiplicities

Number the root 1 and the children of $i$ by $2i,2i+1$ in reference order. Below, each absolute value is the contribution of a lower vertex and a multiplier indicates repetition. Signs in the two calculations are independent. The expressions follow by the two intersection products above.

**Left upper signs.** Put $(1,a,b,c)$ at indices $(1,2,3,7)$. The 28 terms give
$$
\begin{aligned}
 D={}&14+5|1+b|+2|1-b|\\
    &+3|1+a-b+c|+2|1-a-b-c|+|1+a-b-c|+|1-a-b+c|.
\end{aligned}
$$
For $b=1$ this is $24+5|a+c|+2|a-c|$, with maximum 34 at $a=c$. Each of these two choices has four zero terms. For $b=-1$ it is $32+a+c$, with maximum 34 only at $a=c=1$, giving seven zeros. This yields $2(2\cdot 2^4+2^7)=320$ maximizing assignments including reversal.

**Right upper signs.** Put $(1,a,b,c,d,e)$ at indices $(1,2,3,6,7,15)$ and set $p=1+b-d$. The 30 terms give
$$
\begin{aligned}
 E={}&10+7|1-b|+4|1+b+d|+3|1+b|+|p|+F_p,\\
 F_p={}&2|p-a+c-e|+|p+a+c+e|+|p+a-c-e|+|p+a-c+e|.
\end{aligned}
$$
The part outside $F_p$ equals 29 when $|p|=1$ and 23 when $p=3$. Negating $a,c,e$ takes $F_{-1}$ to $F_1$.

| $(a,c,e)$ | $F_1$ | $F_3$ |
|---|---:|---:|
| $+++$ | 6 | 16 |
| $++-$ | 8 | 18 |
| $+-+$ | 12 | 14 |
| $+--$ | 6 | 16 |
| $-++$ | 8 | 14 |
| $-+-$ | 10 | 16 |
| $--+$ | 2 | 12 |
| $---$ | 8 | 14 |

For each of the four pairs $(b,d)$ there is just one maximizing triple. Its five terms in $F_p$ are all nonzero. With $b=1$ there are seven zeros elsewhere, and with $b=-1$ there are three. The maximum is 41, attained in $2(2\cdot 2^7+2\cdot 2^3)=544$ ways. Therefore
$$
 G=34+41=75,\quad \operatorname{crt}=260,\quad
 \#\{\text{minimizing ordered layout pairs}\}=320\cdot544=174\,080.
$$

## 3. Ruling out 261 without restrictions

A better pair requires $G\le73$. I use the argument of [#5542, Sections 1–5](https://github.com/sturdy4days/left-to-solve-biology/blob/4fb20fee93fbac4fa850b365432fced96976a9db/notes/tanglegram-maximum-crossing-number/sturdy4days-11.md), with the changes below. The full replay source is included here. The search starts with a single cell of size 35. The five-by-seven shape from Section 1 plays no part in its assumptions.

### Coverage and the two lists

A node of the search holds two upper trees with block sizes at their leaves, and the table of intersection counts between the blocks. Splitting a row or column tries every unordered division of its vector of counts into two nonzero nonnegative integer vectors, including equal halves when possible. An actual pair of trees prescribes such a division at whichever block is selected. Its two children can be exchanged before their order is fixed. All choices below both children remain possible. As in #5542, transposing at the two-root stage allows sorting the sizes of the smaller root children. The option `BOTH_ORDERS` keeps both orientations.

Write $H_{00},H_{01},H_{10},H_{11}$ for the upper/lower rectangles in this partial description. For upper signs $x,y$ put
$$
 P(x,y)=|x^{\mathsf T}H_{00}y|,\quad X(y)=\|H_{10}y\|_1,\quad Y(x)=\|H_{01}^{\mathsf T}x\|_1.
$$
In the discounted list $X_d$, replace each absolute value by the larger of its value less the number of comparisons at that split inside single cells, and the parity of the product of the two child sizes. This bounds its optimized contribution from below for any lower signs on the opposite tree. Define $Y_d$ by transposition. As in (2)–(4) of #5542, optimizing in either order yields
$$
 G\ge P(x,y)+\max\{X(y)+Y_d(x),\,X_d(y)+Y(x)\},\qquad
 G\ge\max X+\max Y .
$$
The second bound follows by choosing the two mixed rectangles independently and, if necessary, reversing one group of signs so the other two rectangles together contribute nonnegatively.

The parity, absolute-moment, gcd and uniform coupling tests are unchanged from #5542. To recall the list test, a hidden subtree is specified by the counts in opposite blocks. For every possible split, add its two lists pointwise to pairs from its children, starting with zero on a singleton. This covers all colored subtrees. At every step it suffices to retain representatives no larger in either list at any coordinate. All limits are upper bounds. Replacing a list by a smaller one can only enlarge the allowances for the other side. The code now tries this dominance reduction at every dimension, still testing only the first 64 retained pairs for speed.

For a given pair $(X,X_d)$ the allowances from (6) of #5542 are
$$
 u(x)=\min\{73-\max X,\,\min_y(73-P(x,y)-X_d(y))\},\qquad
 v(x)=\min_y(73-P(x,y)-X(y)).
$$
We need $Y\le u$ and $Y_d\le v$ simultaneously. Bounds on their means can exclude an allowance even before building the opposite lists. When both sides have small blocks we normally use the bit set test of #5542 to ask if one pair can meet the entire allowance. In this full test we start with the side having more blocks, retaining the first side at ties. A resource limit can trigger another attempt with the roles reversed. Any incomplete test retains the case unless another necessary condition excludes it.

### Five blocks by a two-plus-three split

The new routine `five` applies only in the full test, with all block sizes at most seven, every cell zero or one, and five blocks on the second side. At size 35 all five blocks must have size seven. The first side has at least seven blocks. Its number $Q$ of sign representatives therefore lies between 32 and 256. There can be no comparisons within a single cell. So $Y_d=Y$ and the five blocks contribute five vectors with nonnegative integer entries.

For each surviving pair of allowances form $f$ from the minimum of $u,v$ and the common coordinate limits on $Y$. We require one $f$ with $\sum_{i=1}^5 z_i\le f$ pointwise, where $z_i$ ranges over the possible vectors for block $i$. Write $|z|=\sum_j z(j)$, and let $b_i$ be the minimum of $|z_i|$ in block $i$. Also take the separate minimum at each coordinate within each block.

1. Discard $f$ if its total is below $\sum b_i$ or a coordinate is below the sum of the separate minima. Keep only maximal $f$ under coordinatewise order. Every discarded feasible allowance would be covered by a retained one.
2. Take $B$ to be the smaller of the largest retained $|f|$ and the total budget from the uniform coupling. In detail, a coupling with mean $g$ of $P$ gives $\overline Y\le73-g-l_{X_d}$, where $l_{X_d}$ is the lower bound on $\overline{X_d}$. Multiply by $Q$ and round down. No one vector may have $|z_i|-b_i>B-\sum b_i$.
3. Take the two largest remaining pools. Store the distinct sums of a choice from each if their combined excess fits this same slack. A bit represents a stored pair sum. For each coordinate and threshold, prefix unions give exactly the bits meeting the inclusive bound.
4. For each $f$ and each triple from the other three blocks with sum $t$, require $|t|+b_1+b_2\le\min(B,|f|)$, numbering the two stored pools first. If $t$ plus the two coordinate minima exceeds $f$ anywhere, skip the triple. Otherwise intersect the bit sets for the thresholds $f-t$. A real solution leaves its pair bit in the intersection. Any hit is retained, even if applying the total budget again to the whole sum would reject it.

The loops that stop early do so in order of increasing total. There are limits of 180,000 pair entries before deduplication and 20 million triple visits per call. As with the ordinary list limit, exceeding either throws `Full`. A limit is counted as a skip and never excludes a table. After the two possible directions, any surviving case must be split again or counted as unresolved. In particular the final exit code is nonzero if any case could not be resolved. The frontier limit of ten blocks per side has this same safeguard.

### Arithmetic and controls

The integer bounds from #5542 hold through 36. Six bits per count suffice. Each moment uses at most 34 fair signs, with means scaled by $2^{36}$. Even 256 terms each bounded by $400\cdot 2^{36}$ sum to less than $2^{53}$. All block scores in the lists together are at most $4\cdot35=140$, and the two stored blocks in `five` contribute at most 42 per coordinate. This is below 73. The new procedure checks nonnegative byte subtractions, and totals have at most 256 coordinates. The bit set indices fit signed 32-bit integers even at the larger ordinary limit of two million points, since $2\cdot256\cdot81\cdot31\,250<2^{31}$. Floating point is used only in elapsed time reports.

I tested the new procedure directly on three complete grids with seven-column upper shapes. These were $((a,(b,c)),((d,e),(f,g)))$, $((a,b),((c,d),(e,(f,g))))$ and $((a,(b,c)),(d,(e,(f,g))))$. For the five seven-leaf blocks the procedure excluded a constant allowance of 39 and retained 41 in each case. I also tested the search on nested tables from 240 random small pairs with directly enumerated minima, and 19 larger examples in both orientations at their attaining scores. No control was falsely excluded. The controls do not enter the proof.

## 4. Reproducing the unrestricted bound

Save the raw README as `README.md` in a fresh directory. I used GNU C++20 on a 64-bit machine with assertions enabled. The following extracts the complete standalone program and verifies its SHA-256 hash. It is separate from the interval check.

```sh
set -eu
python3 -I -B - <<'PY'
from hashlib import sha256
from pathlib import Path
import re
raw = Path("README.md").read_bytes()
code, = re.findall(rb"^```cpp\n(.*?)^```$", raw, re.M | re.S)
if sha256(code).hexdigest() != "695d2d453fc77235d459b6cb60f3539758ce22c463499ad470997c69cd59e5c3":
    raise SystemExit("Wrong C++ source")
with open("cap35.cpp", "xb") as f:
    f.write(code)
PY
g++ -std=c++20 -O3 -march=native -DCHECK_TABLES cap35.cpp -o main
./main 35 73
g++ -std=c++20 -O3 -march=native -DCHECK_TABLES -DBOTH_ORDERS cap35.cpp -o both
./both 35 73
```

| Run | Visits | Subtree prices | Price splits | Early tests | Limit skips | Primary | Five-block calls | Triple trials | Unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Order root sizes | 12,794,167 | 531,373 | 87,747,675 | 233,762 | 942 | 28 | 479 | 367,438,144 | 0 |
| Keep both orders | 25,896,263 | 595,063 | 94,005,029 | 584,409 | 1,884 | 56 | 958 | 734,876,288 | 0 |

“Primary” counts cases surviving the full test for the first time on a search path. The procedure then refines the table. A skip in the table above counts an interrupted list attempt, including attempts followed by a test in the opposite direction. The number of **unresolved** cases must be zero. Neither run retained a case from a completed five-block test. The two runs used about 605 and 1,410 CPU seconds locally. Require a successful exit with `n=35 cutoff=73 exceptions=0 upper=260`. The first run suffices for the exclusion. The second checks the exchange of the trees. Together with the attaining example this proves equality.

### Credit

For the signed formulation see [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The gcd estimate comes from t-choudhury’s [PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323). For related grids see [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and TheBeems’s [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). This proof builds on my #5236, #5264, #5472 and #5542. The earlier checks by keiichisince1986-bot in #5331 and #5411 covered other sizes. This example and upper bound require their own review.

By sturdy4days with Codex, model `gpt-6.3-astra`. CC BY-SA 4.0.

### Complete C++ source

```cpp
// Ruling out a size-35 tanglegram of crossing number at least 261.
// By sturdy4days with Codex, model gpt-6.3-astra. CC BY-SA 4.0.
// This is the complete upper-bound replay for the accompanying note.
// No data files, external libraries, random choices or numerical tolerances.
// Floating-point output is used only to report elapsed CPU time.
#ifdef NDEBUG
#error This calculation requires assertions enabled.
#endif
#include <bits/stdc++.h>
using namespace std;
static_assert(CHAR_BIT == 8 && sizeof(int) == 4 && sizeof(size_t) >= 8);
using Mask = uint64_t;
using I = int64_t;
constexpr int B = 10, D = 1 << (B - 2), w = 6;
constexpr I unit = 1LL << 36;
int n, cut;
constexpr int priceLimit = 18;

// A count vector has up to ten base-64 digits in physical block order.
constexpr Mask one(int i) {
    return Mask(1) << (w * i);
}
constexpr Mask cell(Mask m, int i) {
    return (m >> (w * i)) & 63;
}
int sz(Mask m) {
    int a = 0;
    while (m) {
        a += m & 63;
        m >>= w;
    }
    return a;
}
int extra(Mask m) {
    int a = 0;
    while (m) {
        int z = m & 63;
        a += (z * (z - 1)) / 2;
        m >>= w;
    }
    return a;
}
int sum(Mask v, unsigned set) {
    int s = 0;
    while (set) {
        s += cell(v, __builtin_ctz(set));
        set &= set - 1;
    }
    return s;
}
int choose(int a) {
    return a * (a - 1) / 2;
}
using Vec = array<Mask, B>;
using List = array<int, B>;
using Signs = array<int, D>;
I shifted[37][400], freeprice[37];
int simple[37][37];
struct Split {
    int a, b;
    int det(Mask x, Mask y) const { return sum(x, a) * sum(y, b) - sum(x, b) * sum(y, a); }
};

// shifted[j][i] is E|i + sum of j independent signs| in units of 2^-36.
// The size-only price uses the gcd estimate with a single opposite block.
void setup() {
    for (int i = 0; i < 400; i++)
        shifted[0][i] = unit * i;
    for (int j = 1; j <= n; j++)
        for (int i = 0; i + j < 400; i++) {
            I s = shifted[j - 1][i + 1] + shifted[j - 1][abs(i - 1)];
            assert(s % 2 == 0);
            shifted[j][i] = s / 2;
        }
    for (int i = 0; i <= n; i++)
        for (int j = 0; i + j <= n; j++)
            simple[i][j] = i + j - gcd(i, j);
    for (int j = 2; j <= n; j++) {
        freeprice[j] = 1000 * unit;
        for (int i = 1; 2 * i <= j; i++)
            freeprice[j] = min(freeprice[j],
                               freeprice[i] + freeprice[j - i] + shifted[simple[i][j - i]][0]);
    }
}

// Minima of X, discounted X and the all-sign lower bound (5).
// Different entries are allowed to come from different completions.
struct Weight {
    I x, d, r;
    Weight operator+(const Weight &q) const { return {x + q.x, d + q.d, r + q.r}; }
    void take(Weight q) {
        x = min(x, q.x);
        d = min(d, q.d);
        r = min(r, q.r);
    }
};
long long computed = 0, lines = 0;
map<string, unordered_map<Mask, Weight>> prices;

// An upper tree with a positive size at each leaf. Its string uses
// 1..9, a..z and A for sizes 1..36, and parentheses for binary vertices.
// Prices can be shared across size labels for the same upper shape.
// Each price query carries its own full color count vector.
struct Form {
    vector<Split> split;
    List sizes{};
    int m = 0, parity = 0, mass = 0;
    int z = 1;
    Mask all = 0;

    unordered_map<Mask, Weight> *memo;
    unsigned read(const char *&s) {
        if (*s != '(') {
            assert(isalnum(*s));
            int x = isdigit(*s) ? (*s - '0') : (*s == 'A' ? 36 : *s - 'a' + 10);
            s++;
            assert(x > 0 && m < B);
            sizes[m] = x;
            mass += choose(x);
            parity += x / 2;
            all += one(m) * x;
            return 1u << m++;
        }
        ++s;
        int a = read(s), b = read(s);
        assert(*s == ')');
        s++;
        split.push_back({a, b});
        return a | b;
    }
    Form(string text) {
        const char *s = text.c_str();
        auto id = read(s);
        assert(!*s && sz(all) == n && id == (1u << m) - 1);
        z = 1 << max(0, m - 2);
        for (auto &c : text)
            if (isalnum(c))
                c = '.';
        memo = &prices[text];
        assert(int(split.size()) == m - 1);
    }
    void terms(List &v, Mask a, Mask b) const {
        for (int i = 0; i < m - 1; i++)
            v[i] = split[i].det(a, b);
    }

    // List signed sums, omitting zero coefficients and fixing one nonzero sign.
    // Only absolute moments are needed.
    int signedSums(const List &coeff, Signs &f) const {
        int k = 1;
        f[0] = 0;
        for (int i = 0; i < m - 1; i++) {
            int v = abs(coeff[i]);
            if (!v)
                continue;
            if (k == 1 && !f[0]) {
                f[0] = v;
                continue;
            }
            for (int j = 0; j < k; j++) {
                f[k + j] = f[j] - v;
                f[j] += v;
            }
            k += k;
        }
        assert(k <= z);
        return k;
    }

    // coeff lists the known upper determinants. dd is the number of
    // same-cell contributions and h is the unit count in (5).
    Weight evaluate(const List &coeff, Mask a, Mask b) const {
        int dd = 0, h = 0, sa = 0, sb = 0;
        while (a || b) {
            int i = a & 63, j = b & 63;
            dd += i * j;
            h += simple[i][j];
            sa += i;
            sb += j;
            a >>= w;
            b >>= w;
        }
        int parity = sa * sb & 1;
        Signs f;
        int len = signedSums(coeff, f);
        I x = 0, d = 0, r = 0;
        for (int j = 0; j < len; j++) {
            int v = abs(f[j]);
            assert(h <= n - 1 && v + h < 400);
            x += v;
            d += max(v - dd, parity);
            r += shifted[h][v];
        }
        assert(r % len == 0);
        return {x * (unit / len), d * (unit / len), r / len};
    }
    Weight price(Mask a, Mask b) const {
        List coeff;
        terms(coeff, a, b);
        return evaluate(coeff, a, b);
    }

    // Count down lexicographically, highest digit first. Borrow from the
    // lowest nonzero digit and restore all lower digits to their maxima.
    // Stop at the symmetry midpoint. The last case adds equal halves
    // exactly when every digit is even.
    template <class F> static void subsets(Mask m, F &&f) {
        assert(m > 0);
        Mask u = m;
        int visits = 0;
        while (u) {
            Mask rem = u, v = 1;
            while (!(rem & 63)) {
                v <<= w;
                rem >>= w;
            }
            u = u - v + (m & (v - 1));
            if (u <= m - u)
                break;
            visits++;
            f(u, m - u);
        }
        // Equal halves are allowed.
        if ((m & ((one(B) - 1) / 63)) == 0) {
            visits++;
            f(m / 2, m / 2);
        }
        int count = 1;
        for (auto x = m; x; x >>= w)
            count *= 1 + (x & 63);
        assert(visits == (count - 1) / 2);
    }

    // Minimize over hidden binary splits of v into two nonempty vectors.
    Weight best(Mask v) {
        int k = sz(v);
        if (k < 2)
            return {0, 0, 0};
        if (k > priceLimit)
            return {0, 0, freeprice[k]};
        auto [it, fresh] = memo->try_emplace(v);
        auto &r = it->second;
        if (fresh) {
            computed++;
            r = {1000 * unit, 1000 * unit, 1000 * unit};
            subsets(v, [&](Mask a, Mask b) {
                lines++;
                r.take(best(a) + best(b) + price(a, b));
            });
            assert(r.x <= unit * choose(k) && r.r <= unit * choose(k) &&
                   r.d <= unit * choose(k));
        }
        return r;
    }
};
struct Matrix {
    Vec rows{}, cols{};
};
struct Totals {
    List H[B]{};
    I x = 0, d = 0, r = 0, h = 0;
};
long long stage[12][12][20]{};
int roundup(I v, int p) {
    int r = (v + unit - 1) / unit;
    return r + ((r ^ p) & 1);
}

// For one direction compute the upper matrix and the three independent
// lower bounds. Apply (1), (5) and the bound from single rows.
bool amounts(const Form &A, Form &Bx, const Vec &M, Totals &y, long long *count) {
    int p = A.m - 1, q = Bx.m - 1;
    for (int i = p - 1; i >= 0; i--) {
        auto [l, r] = A.split[i];
        Mask a = 0, b = 0;
        while (l) {
            a += M[__builtin_ctz(l)];
            l &= l - 1;
        }
        while (r) {
            b += M[__builtin_ctz(r)];
            r &= r - 1;
        }
        Bx.terms(y.H[i], a, b);
        int z = 0;
        for (int j = 0; j < q; j++)
            z += abs(y.H[i][j]);
        if (z + max(A.parity, Bx.parity) > cut)
            return false;
        auto e = Bx.evaluate(y.H[i], a, b);
        y.r += e.r;
        y.h += e.x;
    }
    count[0]++;
    for (int i = 0; i < A.m; i++) {
        auto e = Bx.best(M[i]);
        y.x += e.x;
        y.d += e.d;
        y.r += e.r;
    }
    if (y.r > cut * unit || y.h + y.x > (cut - Bx.parity) * unit)
        return false;
    count[1]++;
    return true;
}
int sign_sums(const Form &A, const Form &Bx, const Totals &x) {
    int hi = 0;
    for (int i = 0; i < Bx.z; i++) {
        int k = 0;
        for (int j = 0; j < A.m - 1; j++) {
            int q = 0;
            for (int s = 0; s < Bx.m - 1; s++)
                q += (i >> s & 1) ? x.H[j][s] : -x.H[j][s];
            k += abs(q);
        }
        hi = max(hi, k);
    }
    return hi;
}

// Match distinct upper coordinates for (4). A descending subset loop
// ensures that the current row is used at most once.
int aligned(const Form &A, const Form &Bx, const Totals &x) {
    int g[1 << (B - 1)]{};
    int q = Bx.m - 1;
    for (int k = 0; k < A.m - 1; k++)
        for (int m = (1 << q) - 1; m > 0; m--)
            for (int t = m; t; t &= t - 1) {
                int v = __builtin_ctz(t);
                g[m] = max(g[m], abs(x.H[k][v]) + g[m ^ (1 << v)]);
            }
    return g[(1 << q) - 1];
}

namespace profiles {
I coupling(const Form &, const Form &, const Totals &);
}
// Check a partial table before extending it. The layer counters
// record work only. No intermediate count is needed for correctness.
bool valid(Form &A, Form &U, const Matrix &m, Totals &x, Totals &y) {
    auto out = stage[A.m][U.m];
    out[0]++;
    if (!amounts(A, U, m.rows, x, out + 1))
        return false;
    if (!amounts(U, A, m.cols, y, out + 3))
        return false;
    int r = 0;
    for (int i = 0; i < A.m; i++)
        r += extra(m.rows[i]);
    if (roundup(x.x, A.mass - r) + roundup(y.x, U.mass - r) > cut)
        return false;
    out[5]++;

    // Number of disjoint pairs in cells, for the strengthened parity bound.
    int lost = 0;
    for (int i = 0; i < A.m; i++) {
        auto w = m.rows[i];
        while (w) {
            lost += int(w & 63) / 2;
            w >>= 6;
        }
    }
    assert(lost <= r && lost <= min(A.parity, U.parity));
    const int cap = cut - A.parity - U.parity + lost;
    for (int i = 0; i < A.m - 1; i++) {
        int w = 0;
        for (int j = 0; j < U.m - 1; j++)
            w += abs(x.H[i][j]);
        if (w > cap)
            return false;
    }
    if ((U.z <= A.z ? sign_sums(A, U, x) : sign_sums(U, A, y)) > cap)
        return false;
    out[6]++;
    I lim = cut * unit - max(x.x + y.d, y.x + x.d);
    // When either one-sided mean is already small enough no
    // uniform coupling can beat the remaining allowance.
    if (min(x.h, y.h) > lim) {
        if (A.m + U.m < 8) {
            if ((U.m <= A.m ? aligned(A, U, x) : aligned(U, A, y)) * unit > lim)
                return false;
        } else if ((U.z <= A.z ? profiles::coupling(A, U, x) : profiles::coupling(U, A, y)) >
                   lim)
            return false;
    }
    out[7]++;
    return true;
}

string label(int x) {
    return string(1, x <= 9 ? '0' + x : x == 36 ? 'A' : 'a' + x - 10);
}
long long hits = 0, primary = 0;
void report() {
    for (int i = 1; i <= B; i++)
        for (int j = 1; j <= B; j++)
            if (stage[i][j][0]) {
                cout << "layer " << i << "x" << j;
                for (int s = 0; s < 8; s++)
                    cout << " " << stage[i][j][s];
                cout << endl;
            }
    long long total = 0;
    for (int i = 1; i <= B; i++)
        for (int j = 1; j <= B; j++)
            total += stage[i][j][0];
    cout << "states " << total << " memo " << computed << " splits " << lines << " hits "
         << hits << " CPU " << double(clock()) / CLOCKS_PER_SEC << endl;
}
// For small frontiers enumerate joint distributions and test profile caps.
namespace profiles {
constexpr int Z = 256;
using Cost = array<array<int, Z>, Z>;
int value(const List &h, int mask, int len) {
    int v = 0;
    for (int i = 0; i < len; i++)
        v += (mask >> i & 1) ? h[i] : -h[i];
    return v;
}

// A permutation of repeated sign lists can be stored using buckets.
// Give each sign vector of the shorter list exactly n/m partners.
// Capacitated Hungarian algorithm. The lower bound needs only feasibility.
// c[i][j] is the value of assigning item i to bucket j. u,v are
// potentials for the costs -c. The insertion starts at a free item.
int quota(const Cost &c, int n, int m) {
    assert(m > 0 && n >= m && n <= Z && n % m == 0);
    if (m == 1) {
        int r = 0;
        for (int i = 0; i < n; i++)
            r += c[i][0];
        return r;
    }
    const int d = n / m;
    int count[Z]{}, belong[Z], which[Z], members[Z];
    I u[Z]{}, v[Z]{};
    const I huge = 100000;
    for (int i = 0; i < n; i++) {
        I slack[Z], delta = 0;
        int prev[Z], seen[Z], order[Z], used = 0;
        belong[i] = -1;
        for (int j = 0; j < m; j++) {
            slack[j] = -c[i][j] - v[j];
            prev[j] = i;
            seen[j] = 0;
        }
        // A visited full bucket gives access to all its d items.
        int b = 0;
        while (true) {
            I small = huge;
            for (int j = 0; j < m; j++)
                if (!seen[j] &&
                    (slack[j] < small || (slack[j] == small && count[j] < count[b]))) {
                    small = slack[j];
                    b = j;
                }
            assert(-huge < small && small < huge);
            delta = small;
            if (count[b] < d)
                break;
            seen[b] = 1;
            order[used++] = b;
            for (int k = 0; k < d; k++) {
                int a = members[d * b + k];
                for (int j = 0; j < m; j++)
                    if (!seen[j]) {
                        I w = delta - c[a][j] - u[a] - v[j];
                        if (w < slack[j])
                            slack[j] = w, prev[j] = a;
                    }
            }
        }
        u[i] = delta;
        for (int j = 0; j < used; j++) {
            int x = order[j];
            I change = delta - slack[x];
            v[x] -= change;
            for (int k = 0; k < d; k++)
                u[members[x * d + k]] += change;
        }
        // Backtrack along the augmenting path. The free slot moves
        // from the final bucket to the new item through its predecessors.
        int pos = b * d + count[b]++;
        for (int hops = 0;; hops++) {
            assert(hops < m);
            assert(b >= 0 && b < m);
            int k = prev[b];
            assert(k >= 0 && k <= i && pos >= 0 && pos < n);
            int next = belong[k];
            members[pos] = k;
            belong[k] = b;
            if (next == -1) {
                which[k] = pos;
                break;
            }
            b = next;
            swap(pos, which[k]);
        }
    }
    // Recompute the sum from assignments and verify every capacity.
    int score = 0;
    int verify[Z]{};
    for (int i = 0; i < n; i++) {
        int b = belong[i];
        assert(0 <= b && b < m);
        verify[b]++;
        score += c[i][b];

        for (int j = 0; j < m; j++)
            assert(u[i] + v[j] <= -c[i][j]);
        assert(u[i] + v[b] == -c[i][b]);
    }
    for (int j = 0; j < m; j++)
        assert(verify[j] == d);
    return score;
}

// Construct the rectangular table of absolute upper scores. Columns
// are the less numerous signs. Fix the last sign if the list is nonempty.
I coupling(const Form &A, const Form &U, const Totals &x) {
    assert(A.z >= U.z && A.z <= Z);
    Cost P;
    for (int j = 0; j < U.z; j++) {
        List h;
        for (int i = 0; i < A.m - 1; i++)
            h[i] = value(x.H[i], j, U.m - 1);
        int f[Z];
        f[0] = A.m <= 1 ? 0 : -h[A.m - 2];
        for (int k = 0; k < A.m - 2; k++) {
            for (int i = 0; i < (1 << k); i++) {
                f[i + (1 << k)] = f[i] + h[k];
                f[i] -= h[k];
            }
        }
        for (int i = 0; i < A.z; i++) {
            P[i][j] = abs(f[i]);
#ifdef CHECK_TABLES
            assert(P[i][j] == abs(value(h, i, A.m - 1)));
#endif
        }
    }
    return quota(P, A.z, U.z) * (unit / A.z);
}

// A pair of profiles at the actual number Z of sign representatives.
// The largest profiled block has nine leaves. With n <= 36, a sum of
// complete block scores, including discounted scores, is at most 4n <= 144.
template <int Z> struct Point {
    array<unsigned char, Z> plain{}, disc{};
    auto operator<=>(const Point &) const = default;
    int sum(bool d) const {
        auto &v = d ? disc : plain;
        return accumulate(v.begin(), v.end(), 0);
    }

    void add(const Point &b) {
        for (int i = 0; i < Z; i++) {
            plain[i] += b.plain[i];
            disc[i] += b.disc[i];
        }
    }
    void subtract(const Point &b) {
        for (int i = 0; i < Z; i++) {
            assert(plain[i] >= b.plain[i] && disc[i] >= b.disc[i]);
            plain[i] -= b.plain[i];
            disc[i] -= b.disc[i];
        }
    }
    bool fits(const Point &limit) const {
        for (int i = 0; i < Z; i++)
            if (plain[i] > limit.plain[i] || disc[i] > limit.disc[i])
                return false;
        return true;
    }
};
// A budget is only a reason to continue the search with a finer split.
// Anything left unresolved at the end makes the program fail.
struct Full {};
long long queries = 0, passes = 0, skips = 0, pruned = 0, baseline = 0;
long long elements = 0, combinations = 0, filtered[6]{}, npairs = 0;
template <int Z> struct Bag {
    using P = Point<Z>;
    struct Item {
        P pt;
        int a, d;
    };
    struct Local {
        P low;
        int a, d;
        vector<Item> choices;
    };
    const Form &t;
    // A cache shared only by trees with the same upper topology.
    // Release entire tables before starting a new Bag.
    using Cache = map<Mask, vector<P>>;
    inline static map<const void *, Cache, less<const void *>> blocks;
    inline static size_t usage = 0;
    Cache &saved;
    vector<Local> parts;
    int lowA = 0, lowD = 0;
    P floor{};
    Bag(const Form &f) : t(f), saved(blocks[f.memo]) { assert(f.z == Z); }

    // One pair of score lists per colored tree, merging equal pairs.
    const vector<P> &block(Mask s) {
        auto [it, fresh] = saved.try_emplace(s);
        auto &out = it->second;
        if (!fresh)
            return out;
        assert(sz(s) >= 1 && sz(s) <= 9);
        if (sz(s) == 1) {
            out.push_back({});
            return out;
        }
        Form::subsets(s, [&](Mask a, Mask b) {
            List h;
            t.terms(h, a, b);
            int d = extra(s) - extra(a) - extra(b), par = sz(a) * sz(b) % 2;
            P term;
            for (int j = 0; j < Z; j++) {
                int w = abs(value(h, j, t.m - 1));
                term.plain[j] = w;
                term.disc[j] = max(w - d, par);
            }
            auto &x = block(a);
            auto &y = block(b);
            for (auto q : x) {
                q.add(term);
                for (auto &v : y) {
                    P w = q;
                    w.add(v);
                    out.push_back(w);
                }
            }
        });
        sort(out.begin(), out.end());
        out.erase(unique(out.begin(), out.end()), out.end());
        // Replacement by a componentwise smaller pair preserves all
        // upper limits. Testing just the first 64 suffices as a speedup.
        // Ties in the sorting key are ordered by their original index.
#ifndef KEEP_DOMINATED
        if (out.size() >= 2) {
            vector<pair<int, int>> order;
            for (int i = 0; i < (int)out.size(); i++)
                order.emplace_back(out[i].sum(false) + out[i].sum(true), i);
            sort(order.begin(), order.end());
            vector<P> kept;
            for (auto [val, i] : order) {
                bool discard = false;
                for (size_t j = 0; j < min<size_t>(kept.size(), 64); j++) {
                    if (kept[j].fits(out[i])) {
                        discard = true;
                        break;
                    }
                }
                if (discard)
                    pruned++;
                else
                    kept.push_back(out[i]);
            }
            out.swap(kept);
        }
#endif
        elements += out.size();
        usage += out.capacity() * sizeof(P) + 96;
        return out;
    }

    // Before summing the blocks, find the separate coordinate and total
    // minima in each. These lower bounds apply to every possible choice.
    void collect(const Vec &s, int count) {
        for (int i = 0; i < count; i++) {
            auto &pool = block(s[i]);
            Local p{};
            p.low.plain.fill(255);
            p.low.disc.fill(255);
            p.a = 100000;
            p.d = 100000;
            for (auto &q : pool) {
                for (int j = 0; j < Z; j++) {
                    p.low.plain[j] = min(p.low.plain[j], q.plain[j]);
                    p.low.disc[j] = min(p.low.disc[j], q.disc[j]);
                }
                int a = q.sum(false), d = q.sum(true);
                p.a = min(p.a, a);
                p.d = min(p.d, d);
                p.choices.push_back({q, a, d});
            }
            lowA += p.a;
            lowD += p.d;
            floor.add(p.low);
            parts.push_back(move(p));
        }
    }

    // Keep one pair of lists per distinct partial sum. For a candidate
    // add the lower bounds of all blocks still missing.
    vector<P> combine(int plain, int disc, P limits) {
        if (lowA > plain || lowD > disc || !floor.fits(limits))
            return {};
        for (auto &p : parts) {
            auto guard = limits;
            guard.subtract(floor);
            guard.add(p.low);
            erase_if(p.choices, [&](auto &u) {
                return u.a - p.a > plain - lowA || u.d - p.d > disc - lowD || !u.pt.fits(guard);
            });
            if (p.choices.empty())
                return {};
            sort(p.choices.begin(), p.choices.end(),
                 [](auto &a, auto &b) { return a.a < b.a; });
        }
        sort(parts.begin(), parts.end(),
             [](auto &a, auto &b) { return a.choices.size() < b.choices.size(); });
        vector<P> cur(1);
        for (auto &part : parts) {
            lowA -= part.a;
            lowD -= part.d;
            floor.subtract(part.low);
            P guard = limits;
            guard.subtract(floor);
            vector<P> next;
            for (auto &x : cur) {
                int a = plain - lowA - x.sum(false), d = disc - lowD - x.sum(true);
                for (auto &y : part.choices) {
                    if (y.a > a)
                        break;
                    if (y.d > d)
                        continue;
                    combinations++;
                    if (combinations - baseline > 30000000 ||
                        next.size() > min(1900000, 15000000 / Z))
                        throw Full{};
                    auto v = x;
                    v.add(y.pt);
                    if (v.fits(guard))
                        next.push_back(v);
                }
            }
            sort(next.begin(), next.end());
            next.erase(unique(next.begin(), next.end()), next.end());
            cur.swap(next);
            if (cur.empty())
                break;
        }
        return cur;
    }
};
// A bit in a row of words represents a single second-side profile pair.
// A row specifies a coordinate and an inclusive upper limit. Prefix
// unions give the sets of points meeting those limits.
template <int Z> struct Filter {
    const vector<Point<Z>> &p;
    int count;
    using Word = uint64_t;
    vector<Word> words;
    vector<int> size;
    int width;
    Filter(const vector<Point<Z>> &v) : p(v) {
        assert(!p.empty() && p.size() <= 2000000);
        count = int(p.size());
        width = (count + 63) / 64;
        size.assign((cut + 1) * Z * 2, 0);
        words.assign(size.size() * width, 0);
        for (int j = 0; j < 2 * Z; j++) {
            for (int k = 0; k < count; k++) {
                int x = j < Z ? p[k].plain[j] : p[k].disc[j - Z];
                int idx = (cut + 1) * j + x;
                assert(x <= cut);
                words[idx * width + k / 64] |= Word(1) << (k % 64);
                size[idx]++;
            }
            for (int i = 1; i <= cut; i++) {
                int idx = (cut + 1) * j + i;
                for (int k = 0; k < width; k++)
                    words[idx * width + k] |= words[(idx - 1) * width + k];
                size[idx] += size[idx - 1];
            }
        }
    }
    bool any(const Point<Z> &q) {
        int idx[2 * Z], n = 0;
        for (int i = 0; i < 2 * Z; i++) {
            int j = (cut + 1) * i + (i < Z ? q.plain[i] : q.disc[i - Z]);
            if (!size[j])
                return false;
            if (size[j] == count)
                continue;
            idx[n] = j;
            if (size[j] < size[idx[0]])
                swap(idx[n], idx[0]);
            n++;
        }
        npairs++;
        for (int k = 0; k < width; k++) {
            Word w = ~Word(0);
            for (int i = 0; i < n && w; i++)
                w &= words[idx[i] * width + k];
            if (w)
                return true;
        }
        return false;
    }
};
template <int Z>
vector<Point<Z>> create(const Form &t, const Vec &s, int n, I a, I d, const int *x,
                        const int *y) {
    Point<Z> p;
    for (int i = 0; i < Z; i++) {
        if (x[i] < 0 || y[i] < 0)
            return {};
        p.plain[i] = x[i];
        p.disc[i] = y[i];
    }
    if (Bag<Z>::usage > 64000000) {
        Bag<Z>::blocks.clear();
        Bag<Z>::usage = 0;
    }
    Bag<Z> bag(t);
    bag.collect(s, n);
    return bag.combine(a / (unit / Z), d / (unit / Z), p);
}
template <class F> auto sized(int z, F f) {
    switch (z) {
    case 1:
        return f.template operator()<1>();
    case 2:
        return f.template operator()<2>();
    case 4:
        return f.template operator()<4>();
    case 8:
        return f.template operator()<8>();
    case 16:
        return f.template operator()<16>();
    case 32:
        return f.template operator()<32>();
    case 64:
        return f.template operator()<64>();
    case 256:
        return f.template operator()<256>();
    case 128:
        return f.template operator()<128>();
    default:
        abort();
    }
}

// Meet in the middle for five blocks and binary cells. Upper
// allowances are one point per first-side candidate. In a binary
// table the discounted scores are equal to the plain scores.
long long msCalls = 0, msTried = 0, msKept = 0;
template <int Q>
bool five(const Form &A, const Vec &counts, const vector<unsigned char> &caps, I bound,
          const int *ly) {
    msCalls++;
    assert(n == 35 && Q == A.z && caps.size() % (2 * Q) == 0);
    for (int i = 0; i < 5; i++)
        assert(sz(counts[i]) == 7 && extra(counts[i]) == 0);

    using P = Point<Q>;
    using BagType = Bag<Q>;
    if (BagType::usage > 64000000) {
        BagType::blocks.clear();
        BagType::usage = 0;
    }
    BagType bag(A);
    bag.collect(counts, 5);
    int budget = bound / (unit / Q);
    if (bag.lowA > budget)
        return false;
    // Each allowable pair of lists gives one bound on the equal
    // coordinates. Keep only maximal vectors of allowances.
    vector<P> front;
    for (size_t z = 0; z < caps.size(); z += 2 * Q) {
        P t;
        for (int i = 0; i < Q; i++) {
            int c = min({ly[i], int(caps[z + i]), int(caps[z + Q + i])});
            if (c < 0)
                return false;
            t.plain[i] = t.disc[i] = c;
        }
        if (t.sum(false) < bag.lowA || !bag.floor.fits(t))
            continue;
        if (any_of(front.begin(), front.end(), [&](auto &f) { return t.fits(f); }))
            continue;
        erase_if(front, [&](auto &f) { return f.fits(t); });
        front.push_back(t);
    }
    if (front.empty())
        return false;
    // Every block can use at most the total slack above all five minima.
    auto &v = bag.parts;
    int high = 0;
    for (auto &f : front)
        high = max(high, f.sum(false));
    budget = min(budget, high);
    for (auto &p : v) {
        erase_if(p.choices, [&](auto &a) { return a.a - p.a > budget - bag.lowA; });
        if (p.choices.empty())
            return false;
        for (auto &u : p.choices)
            assert(u.pt.plain == u.pt.disc);
        sort(p.choices.begin(), p.choices.end(), [](auto &a, auto &b) { return a.a < b.a; });
    }
    sort(v.begin(), v.end(),
         [](auto &a, auto &b) { return a.choices.size() > b.choices.size(); });
    // Store sums from the two largest pools. The two blocks together
    // contribute at most 2*choose(7)=42 per coordinate.
    vector<P> V;
    for (auto &a : v[0].choices)
        for (auto &b : v[1].choices) {
            if (b.a + a.a - v[0].a - v[1].a > budget - bag.lowA)
                break;
            P t = a.pt;
            t.add(b.pt);
            V.push_back(t);
            if (V.size() > 180000)
                throw Full{};
        }
    sort(V.begin(), V.end());
    V.erase(unique(V.begin(), V.end()), V.end());
    if (V.empty())
        return false;
    Filter<Q> query(V);
    P bottom = v[0].low;
    bottom.add(v[1].low);
    long long steps = 0;
    // For each triple, subtract its scores from the required limits,
    // then intersect the bitsets for the remaining allowances. A hit
    // retains the table even if the separate total bounds are not sharp.
    for (auto &f : front) {
        const int space = min(budget, f.sum(false)) - v[0].a - v[1].a;
        for (auto &a : v[2].choices) {
            if (a.a + v[3].a + v[4].a > space)
                break;
            for (auto &b : v[3].choices) {
                if (a.a + b.a + v[4].a > space)
                    break;
                P left = a.pt;
                left.add(b.pt);
                for (auto &c : v[4].choices) {
                    if (a.a + b.a + c.a > space)
                        break;
                    if (++steps > 20000000)
                        throw Full{};
                    msTried++;
                    auto t = left;
                    t.add(c.pt);
                    t.add(bottom);
                    if (!t.fits(f))
                        continue;
                    t.subtract(bottom);
                    P lim = f;
                    lim.subtract(t);
                    if (query.any(lim)) {
                        msKept++;
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

// Build the absolute upper scores, use (4), then check the lists.
// Declining the list test always retains a possible exception.
bool feasible(Form &A, Form &U, const Matrix &m, bool early = false) {
    baseline = combinations;
    assert(A.z <= Z && U.z <= Z);
    for (int a : A.sizes)
        if (a > (early ? 9 : 7))
            return true;
    for (int b : U.sizes)
        if (b > 7 && !early)
            return true;
    Totals x, y;
    long long tmp[2] = {};
    assert(amounts(A, U, m.rows, x, tmp) && amounts(U, A, m.cols, y, tmp));
    int r = 0;
    for (int i = 0; i < A.m; i++)
        r += extra(m.rows[i]);
    I g = U.z <= A.z ? coupling(A, U, x) : coupling(U, A, y);
    if (g + max(x.d + y.x, x.x + y.d) > unit * cut) {
        filtered[0]++;
        return false;
    }
    int lx[Z], ly[Z];
    fill(lx, lx + Z, cut);
    fill(ly, ly + Z, cut);
    Cost P;
    for (int j = 0; j < U.z; j++) {
        List h;
        for (int t = 0; t < A.m - 1; t++)
            h[t] = value(x.H[t], j, U.m - 1);
        for (int i = 0; i < A.z; i++) {
            int v = abs(value(h, i, A.m - 1));
            assert(v <= cut);
            P[i][j] = v;
            lx[j] = min(lx[j], cut - U.parity - v);
            ly[i] = min(ly[i], cut - A.parity - v);
        }
    }
    int tx = cut - roundup(y.x, U.mass - r), ty = cut - roundup(x.x, A.mass - r);
    int dx[Z], dy[Z];
    for (int i = 0; i < Z; i++) {
        dx[i] = dy[i] = cut;
        lx[i] = min(lx[i], tx);
        ly[i] = min(ly[i], ty);
    }
    // By averaging over upper rows at each fixed column.
    for (int j = 0; j < U.z; j++) {
        I v = 0;
        for (int i = 0; i < A.z; i++)
            v += P[i][j] * (unit / A.z);
        I lo = unit * cut - v - y.d, ld = unit * cut - v - y.x;
        if (min(lo, ld) < 0)
            return false;
        lx[j] = min(lx[j], int(lo / unit));
        dx[j] = min(dx[j], int(ld / unit));
    }
    vector<unsigned char> L;
    sized(U.z, [&]<int Q>() {
        auto pool =
            create<Q>(U, m.rows, A.m, unit * cut - g - y.d, unit * cut - g - y.x, lx, dx);
        L.reserve(pool.size() * 2 * Q);
        for (auto &u : pool) {
            L.insert(L.end(), u.plain.begin(), u.plain.end());
            L.insert(L.end(), u.disc.begin(), u.disc.end());
        }
        return true;
    });
    if (L.empty()) {
        filtered[1]++;
        return false;
    }
    // For every first-side pair, derive the joint limits on both
    // second-side lists. Keep only limits with admissible means.
    // The early test needs only one such pair. In the full test, use
    // the coordinate maxima of the surviving limits to build the
    // opposite list, then test each pair of limits simultaneously.
    int top[Z]{}, discounted[Z]{};
    I upper = 0, reduced = 0;
    vector<unsigned char> caps;
    for (size_t z = 0; z < L.size(); z += U.z * 2) {
        auto u = L.data() + z;
        int h = *max_element(u, u + U.z);
        I avg = 0, discount = 0;
        int cx[Z], cd[Z];
        for (int i = 0; i < A.z; i++) {
            int a = cut - h, b = cut;
            for (int j = 0; j < U.z; j++) {
                a = min(a, cut - P[i][j] - u[U.z + j]);
                b = min(b, cut - P[i][j] - u[j]);
            }
            if (a < 0 || b < U.parity) {
                avg = -1;
                break;
            }
            avg += a * (unit / A.z);
            discount += b * (unit / A.z);
            cx[i] = a;
            cd[i] = b;
        }
        if (avg < y.x || discount < y.d)
            continue;
        if (early) {
            passes++;
            return true;
        }
        if (caps.size() > 30000000)
            throw Full{};
        for (int i = 0; i < A.z; i++) {
            top[i] = max(top[i], cx[i]);
            discounted[i] = max(discounted[i], cd[i]);
        }
        upper = max(upper, avg);
        reduced = max(reduced, discount);
        caps.insert(caps.end(), cx, cx + A.z);
        caps.insert(caps.end(), cd, cd + A.z);
    }
    if (caps.empty())
        return false;
    for (int i = 0; i < A.z; i++) {
        ly[i] = min(ly[i], top[i]);
        dy[i] = min(dy[i], discounted[i]);
    }
    return sized(A.z, [&]<int Q>() {
        if constexpr (Q >= 32) {
            if (r == 0 && U.m == 5 && n == 35 && cut >= 42)
                return five<Q>(A, m.cols, caps, min(upper, unit * cut - g - x.d), ly);
        }
        auto R = create<Q>(A, m.cols, U.m, min(upper, unit * cut - g - x.d),
                           min(reduced, unit * cut - g - x.x), ly, dy);
        if (R.empty()) {
            filtered[2]++;
            return false;
        }
        Filter<Q> index(R);
        for (size_t z = 0; z < caps.size(); z += 2 * Q) {
            Point<Q> lim;
            copy_n(caps.data() + z, Q, lim.plain.begin());
            copy_n(caps.data() + z + Q, Q, lim.disc.begin());
            if (index.any(lim)) {
                filtered[4]++;
                return true;
            }
        }
        filtered[3]++;
        return false;
    });
}
void report() {
    cout << "mid " << msCalls << " triples " << msTried << " pass " << msKept << endl;
    cout << "early " << queries << " possible " << passes << " skips " << skips << " pruned "
         << pruned << endl;
    cout << "profiles " << elements << " combinations " << combinations << " pairs " << npairs
         << " discarded";
    for (int i = 0; i < 4; i++)
        cout << " " << filtered[i];
    cout << " kept " << filtered[4] << endl;
}
} // namespace profiles

// Enumerate all pairs of size-labelled upper trees.
int threshold;
map<string, unique_ptr<Form>> cache;
Form &form(const string &s) {
    auto [it, fresh] = cache.try_emplace(s);
    if (fresh)
        it->second = make_unique<Form>(s);
    return *it->second;
}
int largest(const Form &a) {
    return max_element(a.sizes.begin(), a.sizes.begin() + a.m) - a.sizes.begin();
}
// With both sides small we use the full paired-list test instead.
// Larger blocks go first to the ordinary splitting routine.
bool check(Form &p, Form &q, const Matrix &v) {
    const int k = p.sizes[largest(p)];
    if (k > 9 || (k == 9 && q.m > 6) || (k == 8 && q.m > 7))
        return true;
    profiles::queries++;
    try {
        return profiles::feasible(p, q, v, true);
    } catch (const profiles::Full &) {
        profiles::skips++;
        return true;
    }
}

long long survived = 0;
set<pair<string, string>> endshapes;
int atindex(string s, int i) {
    for (int j = 0; j < int(s.size()); j++)
        if (isalnum(s[j]) && !(i--))
            return j;
    abort();
}
// Precompute the exact new contribution on the split side.
struct Move {
    Mask child;
    I r, mean;
};
using Moves = vector<Move>;
map<const void *, unordered_map<Mask, Moves>, less<const void *>> choices;

const Moves &moves(Mask v, Form &t) {
    auto [it, ok] = choices[t.memo].try_emplace(v);
    auto &r = it->second;
    if (ok) {
        Form::subsets(v, [&](Mask a, Mask b) {
            Weight c = t.best(a) + t.best(b) + t.price(a, b);
            r.push_back({a, c.r, c.x});
        });
        sort(r.begin(), r.end(), [](const auto &a, const auto &b) { return a.r < b.r; });
    }
    return r;
}
long long reportat = 10000;

// Split a largest block up to the small-block test, then refine
// only when needed. The transpose is handled by exchanging views.
// Every allocation to the two children is visited up to exchange.
void expand(const string &s, const string &t, const Matrix &m, bool refined = false) {
    Form &a = form(s), &b = form(t);
// A row and a column encode the same cell in two different words.
#ifdef CHECK_TABLES
    for (int j = 0; j < b.m; j++)
        assert(sz(m.cols[j]) == b.sizes[j]);
    for (int i = 0; i < a.m; i++) {
        assert(sz(m.rows[i]) == a.sizes[i]);
        for (int j = 0; j < b.m; j++)
            assert(cell(m.rows[i], j) == cell(m.cols[j], i));
    }
#endif
    // Exchange the trees so the smaller of the two short root children is first.
#ifndef BOTH_ORDERS
    if (a.m == 2 && b.m == 2 && a.sizes[0] > b.sizes[0])
        return;
#endif
    Totals A0, U0;
    if (!valid(a, b, m, A0, U0))
        return;
    survived++;
    if (survived == reportat) {
        cout << "refined " << primary << " accepted_so_far " << survived << " hits " << hits
             << " keys " << cache.size() << " prices " << computed << " CPU "
             << double(clock()) / CLOCKS_PER_SEC << endl;
        reportat += reportat / 2;
    }
    int j0 = largest(a), j1 = largest(b);
    bool left = a.sizes[j0] >= b.sizes[j1];
    int i = left ? j0 : j1;
    int totalSize = left ? a.sizes[i] : b.sizes[i];
    // An early test may view the table in either orientation. The
    // other frontier can still contain large blocks.
    if (totalSize > threshold) {
        if (!check(a, b, m) || !check(b, a, Matrix{m.cols, m.rows}))
            return;
    }
    if (totalSize <= threshold) {
        // Start with the longer frontier. On a work limit the opposite
        // direction can still exclude. Two limits retain the table.
        bool rev = b.m > a.m;
        for (int r = 0; r < 2; r++) {
            try {
                bool ok = rev ? profiles::feasible(b, a, Matrix{m.cols, m.rows})
                              : profiles::feasible(a, b, m);
                if (!ok)
                    return;
                break;
            } catch (const profiles::Full &) {
                profiles::skips++;
                rev = !rev;
            }
        }
        if (!refined)
            primary++;
        // Break a block containing a repeated cell. The priority affects
        // order and time only. Never discard a case on this basis.
        int weight = -1000;
        i = -1;
        for (int j = 0; j < a.m; j++) {
            int v = extra(m.rows[j]);
            if (!v || a.m >= B)
                continue;
            int w = v * 10 - 7 * a.sizes[j] - 2 * a.m;
            if (w > weight)
                weight = w, i = j, left = true;
        }
        for (int j = 0; j < b.m; j++) {
            int v = extra(m.cols[j]);
            if (!v || b.m >= B)
                continue;
            int w = v * 10 - 7 * b.sizes[j] - 2 * b.m;
            if (w > weight)
                weight = w, i = j, left = false;
        }
        refined = true;
        if (i >= 0)
            totalSize = left ? a.sizes[i] : b.sizes[i];
    }
    if (i >= 0 && (left ? a.m : b.m) == B && (left ? b.m : a.m) < B) {
        left = !left;
        i = left ? j0 : j1;
        totalSize = left ? a.sizes[i] : b.sizes[i];
        if (totalSize < 2)
            i = -1;
    }
    int p = left ? a.m : b.m, q = left ? b.m : a.m;
    // A table left unresolved for any reason invalidates the exclusion.
    if (i < 0 || p == B) {
        ++hits;
        cout << "M " << s << " " << t;
        int R = 0;
        for (int k = 0; k < a.m; k++) {
            R += extra(m.rows[k]);
            cout << " ";
            for (int j = 0; j < b.m; j++)
                cout << label(cell(m.rows[k], j));
        }
        cout << " R " << R << endl;
        endshapes.emplace(s, t);
        return;
    }
    auto &f = left ? s : t;
    int at = atindex(f, i);
    auto &rows = left ? m.rows : m.cols;
    auto &cols = left ? m.cols : m.rows;
    Matrix child;
    auto &x = left ? child.rows : child.cols;
    auto &y = left ? child.cols : child.rows;
    Mask total = rows[i];
    assert(sz(total) == totalSize);
    for (int r = 0; r < p + 1; r++)
        if (r != i && r != i + 1)
            x[r] = rows[r - (r > i)];
    Mask mask = one(i) - 1;
    Vec tmp;
    for (int j = 0; j < q; j++)
        tmp[j] = (cols[j] & mask) + ((cols[j] & ~(one(i + 1) - 1)) << w);
    auto emit = [&](Mask z) {
        int first = sz(z);
        if (2 * first > totalSize) {
            first = totalSize - first;
            z = total - z;
        }
        x[i] = z;
        x[i + 1] = total - z;
        for (int j = 0; j < q; j++)
            y[j] = tmp[j] + one(i) * cell(z, j) + one(i + 1) * cell(total - z, j);
        string h = f.substr(0, at) + "(" + label(first) + label(totalSize - first) + ")" +
                   f.substr(at + 1);
        if (left)
            expand(h, t, child, refined);
        else
            expand(s, h, child, refined);
    };

    // In the split direction the opposite geometry does not change.
    // Subtract the old price and see how much is left for this split and
    // its two new blocks. Both comparisons are necessary. The first cost
    // is sorted, so once it is over budget we can stop scanning.
    auto &o = left ? b : a;
    auto &z = left ? A0 : U0;
    auto e = o.best(total);
    I limit = unit * cut - z.r + e.r;
    I mean = (cut - o.parity) * unit - z.x - z.h + e.x;

    for (const auto &a : moves(total, o)) {
        if (a.r > limit)
            break;
        if (a.mean <= mean)
            emit(a.child);
    }
}

int main(int argc, char **argv) {
    if (argc != 3 && argc != 4) {
        cerr << "Expected a leaf count and score cutoff, optionally a block size." << endl;
        return 2;
    }
    n = stoi(argv[1]);
    cut = stoi(argv[2]);
    threshold = argc == 4 ? stoi(argv[3]) : 7;

    assert(n >= 3 && n <= 36 && threshold >= 2 && threshold <= 7 && cut >= 0 && cut <= 80);
    assert((choose(n) - cut) % 2 == 0);
    setup();
    Matrix m;
    m.rows[0] = m.cols[0] = n;
    expand(label(n), label(n), m, false);
    report();
    profiles::report();
    cout << "signatures " << cache.size() << " primary " << primary << " finals "
         << endshapes.size() << endl;
    for (auto &[x, y] : endshapes)
        cout << "group " << x << " " << y << endl;
    if (hits)
        return 1;
    cout << "n=" << n << " cutoff=" << cut << " exceptions=" << hits
         << " upper=" << (choose(n) - cut - 2) / 2 << endl;
}
```
