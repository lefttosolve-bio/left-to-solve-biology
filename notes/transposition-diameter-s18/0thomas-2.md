# Eleven adjacent block exchanges suffice for twenty letters

**0thomas with OpenAI Codex · 13 December 2026.** Supplemental computational argument for the [Left to Solve transposition question](https://lefttosolve.com/biology/p/transposition-diameter-s18), building on [PR 410](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/410) and the [independent 18-letter replay](https://github.com/0thomas/left-to-solve-biology/blob/79d8d8464b80f40b2b6e9ae55480dc43cee4ee6d/notes/transposition-diameter-s18/0thomas-1.md). Offered for independent review.

## 1. Result and consequences

Let $TD(m)$ be the largest minimum number of exchanges of adjacent nonempty blocks needed to sort a permutation of $m$ letters. This computation gives

$$
 TD(20)=11.
$$

It therefore excludes $m=20$ as a source of a permutation beating the general lower bound $\lfloor(m+1)/2\rfloor+1$. The upper proof uses the earlier independently replayed bounds $TD(16)\le9$ and $TD(18)\le10$. No lower bound from a failed search enters this argument.

Two consequences follow using published results. The insertion bound $TD(m)\le TD(m-1)+1$ gives $TD(21)\le12$. The recurrence of Eriksson et al., $TD(m)\le TD(m-3)+2$ for $m\ge9$, gives $TD(23)\le13$. The lower bound of Elias and Hartman for odd $m\ge13$ matches both, so

$$
 TD(21)=12,\qquad TD(23)=13 .
$$

Starting the same recurrence at 18, 19 and 20 with upper bounds 10, 11 and 11 gives a **single bound in all three residue classes**,

$$
 TD(m)\le\left\lfloor\frac{2m-5}{3}\right\rfloor\qquad (m\ge18).
$$

For 19 one may use insertion from 18 or the result of Silva et al. In particular 22 is the first remaining size at which the secondary lower-bound improvement could occur. The argument here leaves $TD(22)\in\{12,13\}$. For the published results used in these deductions see [Eriksson et al., Discrete Mathematics 241 (2001), pp. 289–300](https://www.math.kth.se/math/GRU/2007.2008/SF2708/mtrl/sabh.pdf) and [Silva et al., arXiv:2609.17493v3, pp. 2 and 23](https://arxiv.org/pdf/2609.17493v3#page=2).

## 2. A matching lower bound

The reverse word on twenty letters has 19 descents. Every first move decreases this count by one. Every final move to identity also decreases it by one since the inverse of an exchange is an exchange, and an exchange on identity creates exactly one descent. An intermediate step decreases the count by at most two. If all three changed adjacencies $(a,b),(c,d),(e,f)$ were descents and their replacements $(a,d),(e,b),(c,f)$ ascents, then $a<d<c<f<e<b<a$. At the ends there are fewer affected adjacencies. This is the descent argument of Eriksson et al., Lemma 4.1 and Theorem 4.2.

Thus $k$ moves would have to satisfy $19\le2+2(k-2)$ and $k\ge11$. With a leading zero and positions numbered from zero, a triple $1\le i<j<k\le21$ exchanges the half-open slices $[i,j)$ and $[j,k)$. Here is one eleven-move solution for the reverse word.

$$
 \begin{aligned}
 &(1,3,12),\ (2,11,21),\ (1,11,13),\ (2,12,14),\ (3,13,15),\\
 &(4,14,16),\ (5,15,17),\ (6,15,18),\ (8,17,19),\ (9,18,20),\ (6,7,8).
 \end{aligned}
$$

The script `lower20.py` checks all 1,330 possible boundary triples at both endpoints and replays these moves. The reverse word also appears as the sole representative for $M=2$ in the upper-bound computation.

## 3. What can be removed before the search

Let $N=21$ and prepend 0 to a twenty-letter permutation. Put the resulting word on a directed circle with positions $0,\ldots,N-1$. Write $p$ for the position-to-label permutation, $S(x)=x+1$ modulo $N$ for the current successor, $F=p^{-1}Sp$ for the desired successor, and $G=S^{-1}F$. A fixed point of $G$ is a correct adjacency, called a bond.

A move cuts immediately after three positions $x,y,z$ in clockwise order. Each receives the old successor of the next cut. With $T=(x\ y\ z)$ the current successor becomes $ST$, and the discrepancy on the same vertices becomes $T^{-1}G$. Starting the triple at its smallest cut position gives a legal exchange of two adjacent blocks in the zero-anchored word. This description persists under further moves, using the new circular order.

A bond can be contracted and the resulting sorting sequence lifted while keeping that pair together. Any selected proper subset of the bonds can be contracted this way, reanchoring the circle if necessary. Also $TD(m)\le TD(m-1)+1$ by deleting a letter, carrying it with its predecessor through the shorter sorting path and moving it to its final position at the end. Thus a word with any bond needs at most $TD(19)\le11$ moves. A move making two bonds, or two moves making four, also suffice by $1+TD(18)\le11$ and $2+TD(16)\le11$.

**One move.** A clockwise triple of distinct positions $x,Gx,G^2x$ gives a cut fixing the first two. No such triple is possible in a counterexample. Inversion preserves distance since it reverses and inverts a factorization into exchanges. Write all differences below as residues in $[0,N-1]$, and put

$$
 r(x)=x-Gx,\qquad s(x)=p(Gx)-p(x).
$$

The discrepancy of the inverse word is $pG^{-1}p^{-1}$, so inversion interchanges the lists $r,s$ with cycle directions reversed. A zero is a bond and a unit $r$ would give $F(x)=x$, which is impossible. The same applies to $s$ by inversion. The triple condition in the two orders reads

$$
 r(x)+r(Gx)\le N,\qquad s(x)+s(Gx)\le N.
$$

Equality occurs for a two-cycle. Thus every step is in $[2,N-2]$.

**Two moves.** Apply these tests in both orders. If $G$ has transpositions $(a\ c),(b\ d)$ with $a,b,c,d$ clockwise, the first cut $(a\ b\ c)$ fixes $c$ and leaves the cycle $(a\ b\ d)$. From $a$ the new order encounters $c,b,d$, so the second cut $(a\ b\ d)$ is legal and fixes the other three.

For a three-cycle with vertices $a,b,c$ clockwise, the cycle must be $(a\ c\ b)$ by the one-move test. The three open gaps between them are nonempty since a unit backward step is impossible. If some external edge $x\mapsto y$ of $G$ goes from one gap to the next clockwise gap, choose $z$ in the third. Cutting $(x\ y\ z)$ fixes $x$ and reverses the relative order of the three marked vertices without touching their discrepancy cycle. The second cut $(a\ c\ b)$ now fixes all three.

**Symmetries and choice of root.** Changing the anchor while subtracting its label and reversing both cyclic orders preserve the move set. Together with inversion they give at most $4N=84$ images. These are all the compositions, since inversion exchanges the orders and takes reanchoring to reanchoring at the corresponding label. Compare them lexicographically, including ties.

Let $q=p^{-1}$. In any potentially hard class choose $q$ to be its least image, so that $p$ is its inverse. Every image must survive all the preceding tests. Reanchoring $p$ at each position realizes every $r$ value at zero. Inverting first does the same for $s$. Since $q(1)=N+1-r(0)$ when $r(0)\ge2$, minimality forces $r(0)=M$, the maximum over both lists for $p$. No uniqueness of a maximizing root is assumed.

## 4. Two enumerations of the remaining words

For each $2\le M\le19$ enumerate $q(0)=0,\ q(1)=22-M$, then $q(t)$ in order of increasing label $t$. At $x=q(t)$ choose $y=Gx$. This forces $q(t+1)=y+1$ modulo 21. It must be an unvisited position except on closure, when it must be zero.

For $M\le14$ run one piece per $M$. For $15\le M\le18$ use one per possible second label $q(2)\in\{1,\ldots,20\}$. For $M=19$ fix both $q(2)$ and $q(3)$ in that range. Inconsistent prefixes give empty pieces. There are $13+80+400=493$ disjoint pieces. Descending $M$, then ascending fixed entries and ascending choices within each piece give strict lexicographic order globally.

**First enumeration.** The program `roots.cpp` stores masks of permitted outgoing discrepancy edges. Each unused row permits only backward steps from 2 through $M$. A chosen target is removed everywhere, and any neighboring incoming or outgoing step must meet the adjacent $r$ sum. The implementation removes conflicting entries. An empty unused row precludes completion.

For a target assigned in the future, its label must occur within $M$ steps of the source. When that deadline is reached the branch dies if it is still unseen. For a target of earlier label $u=p(y)<t$, the step is $s(x)=N+u-t$, so $u\le t+M-N$. The predecessor $a=G^{-1}x$ must already be ranked, since a future predecessor would violate its adjacent $s$ sum. The remaining condition on it is $u\le p(a)$. The outgoing adjacent sum requires $u<p(Gy)\le t$. A mask records earlier vertices whose successor was ranked after them and by the current step. The predecessor of the current position is added before testing candidates. On complete words all the step conditions are asserted again. The two-move tests and symmetry comparison are then applied.

**Second enumeration.** The separate program `dual.cpp` stores the partial path through positions and its inverse. It tests the possible next position directly, instead of propagating sets of targets for unused rows. Let $p(x+1)=j$ in cyclic notation. If $x+1$ is assigned and $j>0$, then $G^{-1}x=q(j-1)$. Otherwise the predecessor has yet to be processed. An incoming step gives an immediate bound on $r(x)$, and for an earlier target the program tests both adjacent sums explicitly with the ranks available. A pair of successive forward steps automatically has sum below 21, since the rank difference telescopes. Future targets have the same maximum-step deadline as in the first enumeration. This covers all necessary cases.

The second code computes the inverse discrepancy by conjugation and reversal, detects crossings by tracking chord endpoints, and examines triples by their open arcs. It tests minimality by looking only at starting edges whose forward jump equals $q(1)$ in either order. The maximum-step bound excludes smaller jumps. Every tie is compared in both directions. Each accepted word must equal the corresponding 21 bytes from the first enumeration, with simultaneous end of file.

The two programs explored 136,210,536,547 and 196,729,614,982 recursive calls respectively. They agreed for every piece on the rooted count, the count after both two-move tests and every canonical word. The shared mathematical reductions remain part of the proof to be reviewed.

## 5. Sorting and replay

The path generator searches for exchanges creating two or three bonds. It also permits a limited number of single-bond steps and, in a later search tier, an initial setup move. On reaching at most ten circular blocks it lifts a breadth-first path on at most nine letters. The search found 298,911,505 paths in its first tier, 630,430 in its second, and required no third tier. These search shortcuts are immaterial to correctness because every path is replayed from its starting permutation all the way to identity.

Each input record is a 21-byte word including the leading zero. Each path is a 16-byte little-endian integer. Its low 121 bits hold eleven consecutive 11-bit digits starting with the least significant digit. A digit below 1,330 is the zero-based lexicographic index of a triple $1\le i<j<k\le21$. The sentinel 2,047 begins padding, and all later digits must be padding. The top seven bits must vanish.

The standalone `verify20.cpp` checks lengths, permutations, strict ordering, cut codes, padding, a final identity word and exact end of both streams. Each move constructs the four slices in the specified order. It reads no search tables. `audit.py` also checks all boundaries between pieces, aggregate counts and hashes. The 299,541,935 paths contain **3,241,100,477 literal exchanges** with the following lengths.

| Moves | 9 | 10 | 11 |
|---|---:|---:|---:|
| Number of paths | 42,192 | 53,776,424 | 245,723,319 |

These are witness lengths, with no assertion of minimality except for the reverse word. A separate Python sample replay of 4,540 records passed. The verifier rejected 15 defective inputs testing coverage, truncation, duplicate or invalid labels, counts, padding, illegal codes and incorrect paths.

The reductions cover every word outside this list by induction or symmetry. The complete checked paths therefore imply the upper bound. Section 2 gives the lower bound.

## 6. Reproduction counts

Here “rooted” counts maximum-rooted words passing the one-move tests, “retained” counts those surviving the two-move tests, and “classes” counts the lexicographically least representatives.

| $M$ | Pieces | Rooted | Retained | Classes | Swaps |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 1 | 11 |
| 3 | 1 | 0 | 0 | 0 | 0 |
| 4 | 1 | 0 | 0 | 0 | 0 |
| 5 | 1 | 0 | 0 | 0 | 0 |
| 6 | 1 | 0 | 0 | 0 | 0 |
| 7 | 1 | 620 | 620 | 54 | 579 |
| 8 | 1 | 2,053 | 2,051 | 368 | 3,977 |
| 9 | 1 | 15,493 | 14,658 | 2,256 | 24,382 |
| 10 | 1 | 698,822 | 354,254 | 35,670 | 384,248 |
| 11 | 1 | 3,718,075 | 1,812,965 | 335,191 | 3,611,979 |
| 12 | 1 | 18,457,388 | 8,058,296 | 1,568,707 | 16,917,765 |
| 13 | 1 | 45,995,154 | 17,660,440 | 4,747,471 | 51,285,730 |
| 14 | 1 | 130,882,625 | 40,843,643 | 12,105,264 | 130,916,990 |
| 15 | 20 | 275,539,606 | 72,179,927 | 23,907,626 | 258,599,098 |
| 16 | 20 | 535,672,942 | 110,730,701 | 40,148,037 | 434,630,809 |
| 17 | 20 | 812,987,097 | 74,868,881 | 30,472,690 | 330,214,426 |
| 18 | 20 | 1,037,130,613 | 115,482,835 | 42,431,615 | 458,940,390 |
| 19 | 400 | 5,282,060,090 | 453,705,872 | 143,786,985 | 1,555,570,093 |
| **Total** | **493** | **8,143,160,579** | **895,715,144** | **299,541,935** | **3,241,100,477** |
The 21-byte word records concatenated in descending $M$ and ascending prefix order have SHA-256 digest

`df17c79f3d021733b800e10a9ceadde4862378390386a2f8d38431e116c2441d`

The corresponding concatenated 16-byte path records have SHA-256 digest

`3936bd402d6a3ff68b8da17acd9c025e478cfa978123b9a5f4790594155c6508`

The canonical JSON manifest has SHA-256 digest

`061bf28ce9a652900ef3c5e1d39da1ca75a83cbf71d076702e58354856b49b92`

The digests support reproducibility. The proof of the bound uses the reductions, the exhaustive traversals and a complete path for each surviving class.

## 7. Scope and attribution

This extends the earlier 18-letter audit and uses its two circular orders, reductions and maximum-step rooting. The 18-letter starting point is [PR 410](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/410), integrated by theopavlove from [MoistGavin's candidate 3702](https://github.com/MoistGavin/left-to-solve-biology/commit/a2db4097a66fccd7a398404ab4a834a9d146450a), and [Darby Bailey's earlier work](https://github.com/darbybailey/left-to-solve-biology/tree/d409219022647bff005e1be144aead0231a7c8db/notes/transposition-diameter-s18/darbybailey-diameter). The earlier desk trail includes #458, #1748, #2222, #2273, #3660, #3678, #3702, #4853 and our review #5930. This computation uses new code and adapts code from [our 18-letter audit](https://github.com/0thomas/left-to-solve-biology/blob/79d8d8464b80f40b2b6e9ae55480dc43cee4ee6d/notes/transposition-diameter-s18/0thomas-1.md), including that audit's argument for the reductions.

This is a supplementary C++ and Python computation beyond the original 18-letter contract. It requires separate review and exceeds that contract's single sandbox run. We make no priority claim.


## 8. Source-only reproduction

Save each code block below under the indicated name in a new directory. On a 64-bit Linux system with Bash, g++ supporting C++17, GNU coreutils and Python 3.10 or later, run `JOBS=4 bash research20.sh`. With less parallelism adjust JOBS as needed. Allow about 12 GB of disk and several CPU hours. This regenerates every word and path locally without any network dependency. The two enumerations here took about 5,537 and 4,330 CPU seconds, plus the time for path construction, replay and checksums. The manifest excludes timing data. Both enumerations check all 493 pieces, including empty ones.

The earlier 18-letter source note linked in Section 7 provides the induction base. Running its independent replay and passing the resulting directory to `python3 -I smaller.py DIRECTORY` also compares the direct rank enumeration against the entire sorted input list at each of sizes 10, 12, 14, 16 and 18. These comparisons passed for all five sizes.

### `research20.sh`

```bash
#!/usr/bin/env bash
# Run in a new directory containing only the sources from this note.
set -euo pipefail
export LC_ALL=C
unset PYTHONOPTIMIZE
workers="${JOBS:-1}"
for name in roots solve20 verify20 dual; do
    g++ -std=c++17 -O3 -march=native -Wall -Wextra "$name.cpp" -o "$name"
done
python3 -I lower20.py
python3 -u enumerate.py --jobs "$workers"
python3 -u batches.py --jobs "$workers"
python3 -u audit.py
sha256sum --check <<'DIGEST'
061bf28ce9a652900ef3c5e1d39da1ca75a83cbf71d076702e58354856b49b92  manifest.json
DIGEST
python3 regression.py
python3 -u dual.py --jobs "$workers"
```

### `lower20.py`

```python
"""Extremal endpoints for the descent proof and an explicit eleven-move path."""

from itertools import combinations

if not __debug__:
    raise RuntimeError("Enable assertions")


def apply(p, cut):
    i, j, k = cut
    assert 1 <= i < j < k <= 21
    return p[:i] + p[j:k] + p[i:j] + p[k:]


def desc(p):
    return sum(a > b for a, b in zip(p, p[1:]))


goal = tuple(range(21))
reverse = (0,) + goal[:0:-1]
choices = list(combinations(range(1, 22), 3))
assert len(choices) == 1330 and desc(reverse) == 19
assert {desc(apply(reverse, c)) for c in choices} == {18}
assert {desc(apply(goal, c)) for c in choices} == {1}
# For a length k >= 2 path the descent drop is at most 1+2(k-2)+1.
assert 19 > 1 + 2 * (10 - 2) + 1
path = [
    (1, 3, 12),
    (2, 11, 21),
    (1, 11, 13),
    (2, 12, 14),
    (3, 13, 15),
    (4, 14, 16),
    (5, 15, 17),
    (6, 15, 18),
    (8, 17, 19),
    (9, 18, 20),
    (6, 7, 8),
]
p = reverse
for i, c in enumerate(path, 1):
    p = apply(p, c)
    print(i, c, p[1:], desc(p))
assert p == goal and len(path) == 11
print("Verified exact distance 11 for the reverse permutation of twenty letters.")
```

### `compare.hpp`

```cpp
#pragma once
#include <fstream>
#include <string>
#include <iostream>

Word invert(const Word &w) {
  Word a{};
  for (int i = 0; i < n; ++i)
    a[w[i]] = i;
  return a;
}
Word cover(const Word &w) {
  Word a{};
  for (int i = 0; i < n; ++i)
    a[w[i]] = dist(w[nextpos(i)], 1);
  return a;
}
// Simultaneous reversal, change of root, inverse. Evaluate the complete
// words lexicographically, without a specialized tie or minimum-step test.
Word canonical(const Word &a, const Word &b) {
  Word best = a;
  for (const Word *w : {&a, &b})
    for (int i = 0; i < n; ++i)
      for (int s : {1, -1}) {
        for (int k = 1; k < n; ++k) {
          int t = dist(n + s * ((*w)[(i + n + s * k) % n] - (*w)[i]), 0);
          if (t > best[k])
            break;
          if (t < best[k]) {
            for (; k < n; ++k)
              best[k] = dist(n + s * ((*w)[(i + n + s * k) % n] - (*w)[i]), 0);
            break;
          }
        }
      }
  return best;
}
// Independently test complete permutations only. A 2-cycle cannot cross
// another 2-cycle. A 3-cycle cannot have a disjoint G edge to the next gap.
bool retained(const Word &d) {
  for (int x = 0; x < n; x++) {
    int y = d[x];
    if (y < x)
      continue;
    int z = d[y];
    if (z == x) {
      for (int k = x + 1; k < y; k++)
        if (d[d[k]] == k && (d[k] < x || d[k] > y))
          return false;
    } else if (z > x && d[z] == x) {
      if (z < y)
        swap(z, y);
      auto gap = [&](int w) { return w < x || w > z ? 0 : (w < y ? 1 : 2); };
      for (int k = 0; k < n; k++) {
        if (k != x && k != y && k != z && gap(d[k]) == (gap(k) + 1) % 3)
          return false;
      }
    }
  }
  return true;
}
void save(vector<Word> &words, const string &path) {
  sort(words.begin(), words.end());
  words.erase(unique(words.begin(), words.end()), words.end());
  ofstream out(path, ios::binary);
  if (!out)
    abort();
  static_assert(sizeof(Word) == n);
  out.write(reinterpret_cast<const char *>(words.data()), words.size() * n);
  out.close();
  if (!out)
    abort();
  cout << "unique " << words.size() << " at " << path << endl;
}
```

### `roots.cpp`

```cpp
#include <array>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <ctime>
#include <cstring>
#include <cassert>
#include <vector>
#include <numeric>
using namespace std;

#ifndef SIZE
#define SIZE 21
#endif
constexpr int n = SIZE;
static_assert(4 <= n && n < 32);
#ifdef NDEBUG
#error "Run the audit with assertions enabled"
#endif
using Mask = uint32_t;
using Word = array<uint8_t, n>;
constexpr Mask bit(int x) { return Mask(1) << x; }
constexpr int dist(int x, int y) { return (x - y + n) % n; }
constexpr Mask all = bit(n) - 1;
constexpr int nextpos(int x) { return (x + 1) % n; }
struct alignas(64) Domains {
  Mask d[32];
};
Domains keep[n][n];
int limit;
int second, third;
FILE *dest;
unsigned long long accepted = 0;
Word last = {};
Word q, p, g, pred;
Mask rankThrough[n + 1];
unsigned long long nodes[n + 1], leaves;
void preprocess() {
  for (int x = 0; x < n; x++)
    for (int y = 0; y < n; y++) {
      int r = dist(x, y);
      for (int z = 0; z < 32; z++) {
        Mask mask = ~bit(y);
        if (z < n) {
          if (dist(z, x) + r > n)
            mask &= ~bit(x);
          if (z == y)
            for (int w = 0; w < n; w++)
              if (dist(y, w) + r > n)
                mask &= ~bit(w);
        }
        keep[x][y].d[z] = mask;
      }
    }
}

#include "compare.hpp"

unsigned long long restricted = 0;
void completed() {
  int mx = 0;
  for (int i = 0; i < n; i++) {
    int j = g[i], k = g[j];
    assert(q[p[i]] == i && (g[i] + 1) % n == q[(p[i] + 1) % n]);
    int r = dist(i, j), s = dist(p[j], p[i]);
    assert(r >= 2 && s >= 2 && r + dist(j, k) <= n && s + dist(p[k], p[j]) <= n);
    mx = max(mx, max(r, s));
  }
  assert(mx == limit && dist(0, g[0]) == limit);
  leaves++;
  if (retained(g) && retained(cover(p))) {
    ++restricted;
    // q[1]=n+1-r(0). Among all roots and both orders the smallest
    // possible first nonzero label is n+1-limit. Thus the globally least
    // representation occurs as q for at least one of the maximum roots.
    if (canonical(q, p) == q) {
      assert(q > last);
      last = q;
      ++accepted;
      if (fwrite(q.data(), 1, n, dest) != n)
        abort();
    }
  }
}

// p[q[t]]=t, G(q[t])=q[t+1]-1 (cyclic indices).
// free consists of the positions not yet ranked. An earlier target y is ready
// once its G successor, of higher rank than y itself, has been visited.
void walk(int t, Mask free, Mask ready, const Domains &D) {
  ++nodes[t];
  int x = q[t], a = pred[x];
  if (t >= limit && (free & bit(g[q[t - limit]])))
    return;
  Mask cand = D.d[x] & (t == n - 1 ? bit(n - 1) : free >> 1);
  if (a < n) {
    ready |= bit(a);
    // p(y) <= p(a), and the reverse gap p(y)+n-t <= limit.
    int end = min(int(p[a]), t + limit - n);
    cand &= free | (end >= 0 ? ready & rankThrough[end] : 0);
  } else
    cand &= free;
  if (t == 0)
    cand &= bit(n - limit);
  if (t == 1 && second)
    cand &= bit(second - 1);
  if (t == 2 && third)
    cand &= bit(third - 1);
  while (cand) {
    int y = __builtin_ctz(cand);
    cand &= cand - 1;
    g[x] = y;
    if (t == n - 1) {
      completed();
      break;
    }
    int v = y + 1;
    Domains E;
    for (int u = 0; u < 32; u++)
      E.d[u] = D.d[u] & keep[x][y].d[u];
    E.d[x] = bit(n); // assigned rows only keep a non-target sentinel
    unsigned empty = 0;
    for (int u = 0; u < 32; u++)
      empty |= (E.d[u] == 0);
    if (empty)
      continue;
    pred[y] = x;
    p[v] = t + 1;
    q[t + 1] = v;
    rankThrough[t + 1] = rankThrough[t] | bit(v);
    walk(t + 1, free ^ bit(v), ready, E);
    pred[y] = n;
  }
}

int main(int argc, char **argv) {
  if (argc != 5)
    return 2;
  limit = atoi(argv[1]);
  second = atoi(argv[2]);
  third = atoi(argv[3]);
  assert(limit >= 2 && limit <= n - 2 && second >= 0 && second < n && third >= 0 &&
         third < n);
  dest = fopen(argv[4], "wb");
  if (!dest)
    return 2;
  preprocess();
  Domains D = {};
  leaves = 0;
  memset(nodes, 0, sizeof(nodes));
  for (int x = 0; x < n; x++)
    for (int y = 0; y < n; y++)
      if (2 <= dist(x, y) && dist(x, y) <= limit)
        D.d[x] |= bit(y);
  for (int x = n; x < 32; x++)
    D.d[x] = bit(n);
  p[0] = q[0] = 0;
  rankThrough[0] = 1;
  pred.fill(n);
  walk(0, all - 1, 0, D);
  if (fclose(dest))
    abort();
  printf("%d %d %d %llu %llu %llu %llu %.3f\n", limit, second, third, leaves, restricted,
         accepted, accumulate(nodes, nodes + n, 0ull), double(clock()) / CLOCKS_PER_SEC);
  return 0;
}
```

### `enumerate.py`

```python
"""Enumerate all possible canonical S20 inputs in disjoint lexicographic chunks."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import argparse, subprocess, hashlib, sys


def partitions():
    for m in range(19, 1, -1):
        for j in range(1, 21) if m >= 15 else [0]:
            for k in range(1, 21) if m == 19 else [0]:
                yield (m, j, k)


def name(t):
    return "-".join("%02d" % i for i in t)


def run(t):
    part = Path("parts") / name(t)
    info = part.with_suffix(".txt")
    dest = part.with_suffix(".bin")
    tmp = part.with_suffix(".tmp")
    if info.exists() and dest.exists():
        vals = info.read_text().split()
        assert (
            list(map(int, vals[:3])) == list(t)
            and int(vals[5]) * 21 == dest.stat().st_size
        )
        assert vals[-1] == filehash(dest)
        return vals
    vals = subprocess.check_output(
        ["./roots", *map(str, t), str(tmp)], text=True
    ).split()
    assert (
        len(vals) == 8
        and list(map(int, vals[:3])) == list(t)
        and int(vals[5]) * 21 == tmp.stat().st_size
    )
    vals.append(filehash(tmp))
    tmp.replace(dest)
    info.write_text(" ".join(vals) + "\n")
    print(" ".join(vals), flush=True)
    return vals


def filehash(f):
    h = hashlib.sha256()
    with f.open("rb") as src:
        for buf in iter(lambda: src.read(1024 * 1024), b""):
            h.update(buf)
    return h.hexdigest()


if __name__ == "__main__":
    start = monotonic()
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    Path("parts").mkdir(exist_ok=True)
    chunks = list(partitions())
    # Start with small maxima, then interleave the more costly rooted trees.
    order = sorted(
        chunks, key=lambda z: (z[0] > 11, (z[0] * 277 + z[1] * 59 + z[2] * 37) % 487, z)
    )
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(run, order))
    print(
        "total",
        len(results),
        [sum(int(r[i]) for r in results) for i in (3, 4, 5, 6)],
        round(sum(float(r[7]) for r in results), 3),
        "CPU seconds",
        round(monotonic() - start, 3),
        "wall seconds",
    )
    rows = {tuple(map(int, r[:3])): " ".join(r) for r in results}
    Path("enumeration.txt").write_text("".join(rows[t] + "\n" for t in chunks))
```

### `solver.hpp`

```cpp
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;

#ifndef SIZE
#define SIZE 21
#endif
constexpr int n = SIZE;
static_assert(n == 21);
constexpr int cap = (n + 1) / 2;
constexpr int letters = n * (n - 1) * (n - 2) / 6;
using Word = array<uint8_t, n>;
constexpr int nextpos(int x) { return (x + 1) % n; }
constexpr int dist(int x, int y) { return (x - y + n) % n; }
#include "compare.hpp"
using Cut = array<int, 3>;
using Path = vector<Cut>;
using Entry = array<uint8_t, 16>;
Word identity;
int code[n + 1][n + 1][n + 1];
int factorial[10];
struct Parent {
  Cut back;
  int distance = -1;
};
vector<Parent> table[10];

void require(bool valid, const char *message) {
  if (!valid) {
    cerr << message << endl;
    exit(1);
  }
}
bool valid(Cut cut) {
  auto [i, j, k] = cut;
  return 1 <= i && i < j && j < k && k <= n;
}
Cut inverseCut(Cut cut) {
  auto [i, j, k] = cut;
  return {i, i + k - j, k};
}
void applyCut(Word &a, Cut cut) {
  require(valid(cut), "bad cut");
  rotate(a.begin() + cut[0], a.begin() + cut[1], a.begin() + cut[2]);
}
int indexOf(const Word &a, int m) {
  int rank = 0;
  unsigned used = 1;
  for (int i = 1; i <= m; i++) {
    unsigned bit = 1u << a[i];
    rank = rank * (m - i + 1) + a[i] - __builtin_popcount(used & (bit - 1));
    used |= bit;
  }
  return rank;
}
// Full breadth-first tables only through S9. Parent edges point toward identity.
void prepare() {
  iota(identity.begin(), identity.end(), 0);
  int id = 0;
  for (int i = 1; i < n; i++)
    for (int j = i + 1; j < n; j++)
      for (int k = j + 1; k <= n; k++)
        code[i][j][k] = id++;
  require(id == letters, "cut alphabet");
  factorial[0] = 1;
  for (int m = 1; m <= 9; m++) {
    factorial[m] = factorial[m - 1] * m;
    auto &data = table[m];
    data.resize(factorial[m]);
    vector<Word> bfs = {identity};
    data[0].distance = 0;
    for (size_t t = 0; t < bfs.size(); t++) {
      Word x = bfs[t];
      int d = data[indexOf(x, m)].distance;
      for (int i = 1; i <= m; i++)
        for (int j = i + 1; j <= m; j++)
          for (int k = j + 1; k <= m + 1; k++) {
            Word a = x;
            Cut cut = {i, j, k};
            applyCut(a, cut);
            auto &v = data[indexOf(a, m)];
            if (v.distance < 0) {
              v = {inverseCut(cut), d + 1};
              bfs.push_back(a);
            }
          }
    }
    require(bfs.size() == data.size(), "small table incomplete");
    cout << "S" << m << " table " << bfs.size() << " diameter "
         << data[indexOf(bfs.back(), m)].distance << endl;
  }
}
int boundaries(const Word &a, int *ends) {
  int count = 0;
  for (int i = 0; i < n; i++)
    if (nextpos(a[i]) != a[nextpos(i)])
      ends[count++] = i;
  return count;
}
// A run that crosses zero has fixed beginning and end fragments in the linear
// representation. Number all runs by their last label relative to the first
// end seen. An exchange of later runs cannot split this distinguished run.
bool finishSmall(Word a, int count, const int *ends, Path &path) {
  const int m = count - 1;
  unsigned endLabels = 0;
  for (int i = 0; i < count; i++)
    endLabels |= 1u << a[ends[i]];
  Word smaller = identity;
  int root = a[ends[0]];
  for (int i = 0; i < count; i++) {
    int label = a[ends[i]];
    smaller[i] = (__builtin_popcount(endLabels & ((1u << label) - 1)) -
                  __builtin_popcount(endLabels & ((1u << root) - 1)) + count) %
                 count;
  }
  int left = table[m][indexOf(smaller, m)].distance;
  if (path.size() + left > cap)
    return false;
  while (left--) {
    auto cut = table[m][indexOf(smaller, m)].back;
    applyCut(smaller, cut);
    int index = 0, which = 0;
    Cut lifted{};
    for (int t = 0; t < n && which < 3; t++) {
      if (endLabels & (1u << a[t])) {
        index++;
        if (index == cut[which])
          lifted[which++] = t + 1;
      }
    }
    require(which == 3, "lift failed");
    applyCut(a, lifted);
    path.push_back(lifted);
  }
  require(a == identity, "bad lift");
  return true;
}
Entry encode(const Path &path) {
  // Eleven 11-bit digits. The high seven bits must vanish.
  Entry out{};
  for (int m = 0; m < 11; m++) {
    unsigned digit = 2047;
    if (m < int(path.size())) {
      auto [i, j, k] = path[m];
      digit = code[i][j][k];
    }
    for (int r = 0; r < 11; ++r) {
      int t = m * 11 + r;
      out[t / 8] |= ((digit >> r) & 1) << (t % 8);
    }
  }
  return out;
}
```

### `solve20.cpp`

```cpp
// Standalone path generation. No data or code from a candidate is needed.
#include "solver.hpp"

unsigned long long calls = 0;
bool search(const Word &a, Path &path, int slack, int budget) {
  if (++calls > static_cast<unsigned long long>(budget))
    return false;
  int ends[n];
  int m = boundaries(a, ends);
  if (m == 0)
    return true;
  if (m <= 10)
    return finishSmall(a, m, ends, path);
  if (3 * (cap - int(path.size())) < m)
    return false;
  Word q = invert(a), g;
  for (int i = 0; i < n; ++i)
    g[i] = dist(q[nextpos(a[i])], 1);
  // A directed G path x,y,z clockwise creates two bonds. With a single
  // correct reconnection, x -> y, use any third boundary after y before x.
  auto step = [&](int x, int y, int z, int remaining) {
    Cut cut = {x + 1, y + 1, z + 1};
    sort(cut.begin(), cut.end());
    Word b = a;
    applyCut(b, cut);
    path.push_back(cut);
    if (search(b, path, remaining, budget))
      return true;
    path.pop_back();
    return false;
  };
  for (int i = 0; i < m; i++) {
    int x = ends[i], y = g[x], z = g[y];
    if (dist(z, x) > dist(y, x) && step(x, y, z, slack))
      return true;
  }
  if (slack > 0) {
    for (int i = 0; i < m; i++) {
      int x = ends[i], y = g[x];
      for (int z = nextpos(y); z != x; z = nextpos(z)) {
        if (g[z] != z && g[y] != z && g[z] != x && step(x, y, z, slack - 1))
          return true;
      }
    }
  }
  if (slack >= 2 && path.empty()) {
    for (int i = 0; i < m; i++)
      for (int j = i + 1; j < m; j++)
        for (int k = j + 1; k < m; k++) {
          int x = ends[i], y = ends[j], z = ends[k];
          if (g[x] != y && g[y] != z && g[z] != x && step(x, y, z, slack - 2))
            return true;
        }
  }
  return false;
}
// Read any number of disjoint tasks, with one shared small BFS.
int main() {
  static_assert(sizeof(Word) == 21 && sizeof(Entry) == 16);
  prepare();
  cout << "ready" << endl;
  string src, dst;
  unsigned long long expected;
  Path path;
  path.reserve(11);
  while (cin >> src >> dst >> expected) {
    ifstream f(src, ios::binary);
    ofstream out(dst, ios::binary);
    require(bool(f) && bool(out), "input or output unavailable");
    Word a;
    unsigned long long total = 0, hist[12] = {}, tiers[6] = {}, nodes = 0, records = 0,
                       fail = 0;
    while (f.read((char *)a.data(), n)) {
      unsigned mask = 0;
      for (int l : a) {
        require(l < n, "out of range");
        mask |= 1u << l;
      }
      require(mask == (1u << n) - 1 && a[0] == 0, "word");
      bool solved = false;
      for (int s = 1; s <= 3; s++) {
        calls = 0;
        path.clear();
        solved = search(a, path, s, 1000000);
        nodes += calls;
        if (solved) {
          tiers[s]++;
          break;
        }
      }
      if (!solved) {
        ++fail;
        cerr << "Unsolved " << src << " " << records;
        for (int x : a)
          cerr << " " << x;
        cerr << endl;
        path.clear();
      } else {
        require(path.size() <= cap, "long solution");
        Word test = a;
        for (auto c : path)
          applyCut(test, c);
        require(test == identity, "bad path");
      }
      Entry entry = encode(path);
      out.write((char *)entry.data(), sizeof(Entry));
      total += path.size();
      hist[path.size()]++;
      records++;
    }
    out.close();
    require(bool(out) && f.eof() && f.gcount() == 0 && records == expected, "coverage");
    cout << "result " << src << " " << records << " " << fail << " " << total << " " << nodes;
    for (int i = 1; i <= 3; i++)
      cout << " " << tiers[i];
    for (int i = 0; i <= 11; i++)
      cout << " " << hist[i];
    cout << endl;
  }
}
```

### `verify20.cpp`

```cpp
// Standalone literal-move checker. Reads only the independently enumerated
// sorted words and the packed certificate. No path search or diameter tables.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <cstdlib>

#ifndef SIZE
#define SIZE 21
#endif
constexpr int n = SIZE;
static_assert(n == 21);
constexpr int letters = n * (n - 1) * (n - 2) / 6;
static int row;
void check(bool good, const char *why) {
  if (!good) {
    std::cerr << "Rejected at index " << row << " (" << why << ")\n";
    std::exit(1);
  }
}
int main(int argc, char **argv) {
  check(argc == 4, "usage: verify words.bin proof.td count");
  std::ifstream input(argv[1], std::ios::binary), proof(argv[2], std::ios::binary);
  check(bool(input) && bool(proof), "cannot open file");
  struct Triple {
    int i, j, k;
  };
  std::vector<Triple> cuts;
  for (int i = 1; i <= n - 2; i++)
    for (int j = i + 1; j <= n - 1; j++)
      for (int k = j + 1; k <= n; k++)
        cuts.push_back({i, j, k});
  check(cuts.size() == letters, "cut alphabet");
  using Permutation = std::array<uint8_t, n>;
  Permutation last{};
  uint64_t swaps = 0;
  unsigned histogram[12] = {};
  int count = std::stoi(argv[3]);
  check(count >= 0, "size");
  for (row = 0; row < count; row++) {
    Permutation word;
    uint8_t bytes[16];
    check(bool(input.read((char *)word.data(), n)), "word truncated");
    check(bool(proof.read((char *)bytes, 16)), "proof truncated");
    check(word[0] == 0 && word > last, "order or root");
    last = word;
    unsigned present = 0;
    for (int label : word) {
      check(label < n, "label");
      present |= 1u << label;
    }
    check(present == (1u << n) - 1, "repeated label");
    check(bytes[15] < 2, "record high bits");
    int steps = 0;
    bool end = false;
    for (int m = 0; m < 11; ++m) {
      int digit = 0;
      for (int r = 10; r >= 0; --r) {
        int bit = 11 * m + r;
        digit = 2 * digit + ((bytes[bit / 8] >> (bit % 8)) & 1);
      }
      if (digit == 2047) {
        end = true;
        continue;
      }
      check(!end && digit < letters, "move code or padding");
      Triple t = cuts[digit];
      // Concatenate four slices, exchanging the two middle blocks.
      Permutation sorted;
      int out = 0;
      for (int i = 0; i < t.i; i++)
        sorted[out++] = word[i];
      for (int i = t.j; i < t.k; i++)
        sorted[out++] = word[i];
      for (int i = t.i; i < t.j; i++)
        sorted[out++] = word[i];
      for (int i = t.k; i < n; i++)
        sorted[out++] = word[i];
      word = sorted;
      steps++;
    }
    for (int i = 0; i < n; i++)
      check(word[i] == i, "not the identity");
    check(steps <= (n + 1) / 2, "too many swaps");
    histogram[steps]++;
    swaps += steps;
  }
  check(input.peek() == EOF && input.eof() && !input.bad(), "unused words or read error");
  check(proof.peek() == EOF && proof.eof() && !proof.bad(),
        "unused proof data or read error");
  std::cout << "Verified " << row << " complete solutions using " << swaps
            << " literal block exchanges\n";
  for (int i = 0; i <= 11; i++)
    if (histogram[i])
      std::cout << i << " moves: " << histogram[i] << "\n";
}
```

### `prove.py`

```python
"""Produce all sorting paths, then check every path using the separate verifier."""

from pathlib import Path
import json
import argparse
import subprocess
import time
from enumerate import partitions, name, filehash


def header(t):
    line = Path("parts", name(t) + ".txt").read_text().split()
    if not (len(line) == 9 and list(map(int, line[:3])) == list(t)):
        raise ValueError(f"bad metadata for {t}")
    src = Path("parts", name(t) + ".bin")
    count = int(line[5])
    if src.stat().st_size != count * 21 or filehash(src) != line[-1]:
        raise ValueError(src)
    return src, count, line[-1]


def verify(src, path, count):
    if path.stat().st_size != 16 * count:
        raise ValueError("proof length")
    out = subprocess.check_output(
        ["./verify20", str(src), str(path), str(count)], text=True
    ).splitlines()
    items = out[0].split()
    if items[0] != "Verified" or int(items[1]) != count:
        raise ValueError("verifier result")
    histogram = [0] * 12
    for line in out[1:]:
        num, _, amt = line.split()
        histogram[int(num)] = int(amt)
    if sum(histogram) != count or sum(i * h for i, h in enumerate(histogram)) != int(
        items[5]
    ):
        raise ValueError("inconsistent counts")
    return histogram


def run(chunks):
    started = time.monotonic()
    with Path("unsolved.log").open("a") as errors, subprocess.Popen(
        ["./solve20"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=errors,
        text=True,
    ) as engine:
        while True:
            text = engine.stdout.readline()
            if not text:
                raise RuntimeError("no engine")
            if text.strip() == "ready":
                break
        total = bad = 0
        for t in chunks:
            key = name(t)
            p = Path("proofs", key + ".td")
            part = p.with_suffix(".tmp")
            report = p.with_suffix(".json")
            src, count, digest = header(t)
            if report.exists() and p.exists():
                old = json.loads(report.read_text())
                if (
                    old["key"] != key
                    or old["classes"] != count
                    or old["input"] != digest
                    or old["proof"] != filehash(p)
                ):
                    raise ValueError("state mismatch " + key)
                continue
            engine.stdin.write(f"{src} {part} {count}\n")
            engine.stdin.flush()
            words = engine.stdout.readline().strip().split()
            if (
                len(words) != 21
                or words[:2] != ["result", str(src)]
                or int(words[2]) != count
            ):
                raise RuntimeError(f"abort at {key}: {words}")
            fail, swaps, nodes, *rest = map(int, words[3:])
            if fail:
                print("UNSOLVED", key, fail, flush=True)
                bad += fail
                continue
            histogram = verify(src, part, count)
            if histogram != rest[3:]:
                raise ValueError("inconsistent generator output")
            data = {
                "key": key,
                "classes": count,
                "input": digest,
                "proof": filehash(part),
                "swaps": swaps,
                "histogram": histogram,
                "search_nodes": nodes,
                "tiers": rest[:3],
            }
            part.replace(p)
            report.write_text(json.dumps(data, sort_keys=True) + "\n")
            total += count
            print(
                "verified",
                key,
                count,
                swaps,
                total,
                round(time.monotonic() - started, 2),
                flush=True,
            )
        engine.stdin.close()
        if engine.wait() != 0:
            raise ValueError("generator error")
        print("newly verified", total, "unsolved", bad, flush=True)
        if bad:
            raise SystemExit(2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ready", action="store_true", help="Only completed enumeration pieces"
    )
    args = parser.parse_args()
    Path("proofs").mkdir(exist_ok=True)
    chunks = [
        t
        for t in partitions()
        if not args.ready
        or (
            Path("parts", name(t) + ".txt").exists()
            and not Path("proofs", name(t) + ".json").exists()
        )
    ]
    print("chunks", len(chunks), flush=True)
    if chunks:
        run(chunks)
```

### `batches.py`

```python
"""Assign disjoint chunks to independent processes and replay their sorting paths."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from prove import name, partitions, run


def schedule(chunks, workers):
    if workers < 1:
        raise ValueError("use at least one worker")
    tasks = [[] for _ in range(workers)]
    loads = [0] * workers
    rows = []
    for t in chunks:
        src = Path("parts", name(t) + ".txt")
        count = int(src.read_text().split()[5])
        rows.append((count, t))
    for count, t in sorted(rows, reverse=True):
        j = min(range(workers), key=lambda j: (loads[j], len(tasks[j]), j))
        tasks[j].append(t)
        loads[j] += count
    print("Batches", list(map(len, tasks)), loads, flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(run, [batch for batch in tasks if batch]))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    Path("proofs").mkdir(exist_ok=True)
    schedule(list(partitions()), args.jobs)
```

### `audit.py`

```python
"""Verify the S20 shards, counts, ordering, literal paths, endpoints and digests."""

import argparse
import hashlib
import json
from pathlib import Path
from enumerate import name, partitions
from prove import verify


def require(test, detail):
    if not test:
        raise ValueError(detail)


def digest(path, cumulative):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(2**20), b""):
            cumulative.update(buf)
            h.update(buf)
    return h.hexdigest()


def validate(replay=True):
    rows = []
    previous = bytes(21)
    total_hist = [0] * 12
    total_tiers = [0] * 3
    combined_words = hashlib.sha256()
    combined_paths = hashlib.sha256()
    chunks = list(partitions())
    require(len(chunks) == len(set(chunks)) == 493, "partition size")
    for t in chunks:
        key = name(t)
        words = Path("parts", key + ".bin")
        proof = Path("proofs", key + ".td")
        meta = words.with_suffix(".txt").read_text().split()
        c = json.loads(proof.with_suffix(".json").read_text())
        require(
            len(meta) == 9 and tuple(map(int, meta[:3])) == t, "incorrect chunk " + key
        )
        rooted, survivors, count, nodes = map(int, meta[3:7])
        require(nodes >= rooted >= survivors >= count >= 0, "incorrect counts " + key)
        require(c["key"] == key and c["classes"] == count, "proof mismatch " + key)
        require(
            words.stat().st_size == 21 * count and proof.stat().st_size == 16 * count,
            "file sizes " + key,
        )
        if count:
            with words.open("rb") as f:
                lo = f.read(21)
                f.seek(-21, 2)
                hi = f.read(21)
            for record in [lo, hi]:
                require(
                    record[0] == 0
                    and record[1] == 22 - t[0]
                    and (t[1] == 0 or record[2] == t[1])
                    and (t[2] == 0 or record[3] == t[2]),
                    "wrong prefix " + key,
                )
            require(previous < lo <= hi, "global lexicographic order " + key)
            previous = hi
        require(
            digest(words, combined_words) == meta[8] == c["input"],
            "input digest " + key,
        )
        require(digest(proof, combined_paths) == c["proof"], "path digest " + key)
        if replay:
            require(verify(words, proof, count) == c["histogram"], "path replay " + key)
        hist = c["histogram"]
        tiers = c["tiers"]
        require(
            len(hist) == 12
            and len(tiers) == 3
            and min(hist + tiers) >= 0
            and sum(hist) == sum(tiers) == count
            and sum(i * v for i, v in enumerate(hist)) == c["swaps"],
            "histogram consistency " + key,
        )
        for i, k in enumerate(hist):
            total_hist[i] += k
        for i, k in enumerate(tiers):
            total_tiers[i] += k
        rows.append(dict(c, rooted=rooted, survivors=survivors, nodes=nodes))
    fields = ("nodes", "rooted", "survivors", "classes", "swaps", "search_nodes")
    totals = {k: sum(row[k] for row in rows) for k in fields}
    totals.update(
        histogram=total_hist,
        tiers=total_tiers,
        input_sha256=combined_words.hexdigest(),
        proof_sha256=combined_paths.hexdigest(),
    )
    print("M partitions rooted survivors classes swaps")
    for m in range(2, 20):
        group = [r for r in rows if int(r["key"][:2]) == m]
        print(m, len(group), *(sum(o[k] for o in group) for k in fields[1:5]))
    print(json.dumps(totals, sort_keys=True, indent=2))
    report = {"totals": totals, "shards": rows}
    content = json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n"
    print("Manifest SHA-256", hashlib.sha256(content.encode("utf-8")).hexdigest())
    return content


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--compare", type=Path)
    p.add_argument("--manifest", type=Path, default=Path("manifest.json"))
    p.add_argument(
        "--summary-only",
        action="store_true",
        help="Skip replay if paths were already checked",
    )
    args = p.parse_args()
    if args.summary_only:
        print("Digest and bookkeeping audit only. Literal replay disabled.")
    result = validate(not args.summary_only)
    if args.compare:
        require(args.compare.read_text() == result, "manifest differs")
    args.manifest.write_text(result)
    if not args.summary_only:
        print("Full replay passed.")
```

### `regression.py`

```python
"""Mutation tests for the path checker and a pure Python sample replay."""

from itertools import combinations
from pathlib import Path
import tempfile, subprocess
from enumerate import name, partitions

cuts = list(combinations(range(1, 22), 3))
if not __debug__:
    raise RuntimeError("Enable assertions")


def decode(word, record):
    assert len(word) == 21 and word[0] == 0 and sorted(word) == list(range(21))
    assert len(record) == 16
    code = int.from_bytes(record, "little")
    assert code < 2**121
    moves = []
    end = False
    for _ in range(11):
        t = code & 2047
        code >>= 11
        if t == 2047:
            end = True
            continue
        assert t < 1330 and not end
        i, j, k = cuts[t]
        moves.append((i, j, k))
        word = word[:i] + word[j:k] + word[i:j] + word[k:]
    assert word == bytes(range(21))
    return moves


def mutations():
    source = Path("parts/02-00-00.bin").read_bytes()
    record = Path("proofs/02-00-00.td").read_bytes()
    assert source == bytes([0] + list(range(20, 0, -1)))
    solution = decode(source, record)
    print("Reverse word", list(source))
    print("Eleven moves", solution)
    assert len(solution) == 11
    number = int.from_bytes(record, "little")

    def altered(n):
        return n.to_bytes(16, "little")

    with tempfile.TemporaryDirectory() as out:
        a, b = Path(out, "in"), Path(out, "out")

        def check(w, c, rows=1, good=False):
            a.write_bytes(w)
            b.write_bytes(c)
            r = subprocess.run(
                ["./verify20", str(a), str(b), str(rows)],
                capture_output=True,
                text=True,
            )
            assert r.returncode == (0 if good else 1)
            if not good:
                assert "Rejected" in r.stderr

        check(source, record, good=True)
        for w in [
            source[:-1],
            source + b"\0",
            bytes([1]) + source[1:],
            source[:2] + source[1:20],
            source[:-1] + bytes([21]),
        ]:
            check(w, record)
        for code in [
            record[:-1],
            record + b"\0",
            altered(number | (1 << 121)),
            altered(number | (1 << 127)),
            altered((number >> 11 << 11) + 1330),
            altered(number | 2047),
            altered(number ^ (1 << 110)),
            altered((1 << 121) - 1),
        ]:
            check(source, code)
        check(source * 2, record * 2, 2)
        check(source, record, 2)
        print("Rejected 15 corrupt coverage, count or path inputs.")


def sample():
    count = 0
    kept = None
    for t in partitions():
        key = name(t)
        words = Path("parts", key + ".bin")
        proof = Path("proofs", key + ".td")
        length = words.stat().st_size // 21
        assert (
            words.stat().st_size == 21 * length and proof.stat().st_size == 16 * length
        )
        if not length:
            continue
        with words.open("rb") as src, proof.open("rb") as cert:
            for index in sorted({i * (length - 1) // 16 for i in range(17)}):
                src.seek(21 * index)
                cert.seek(16 * index)
                word = src.read(21)
                assert word[1] == 22 - t[0]
                if t[1]:
                    assert word[2] == t[1]
                if t[2]:
                    assert word[3] == t[2]
                if kept is not None:
                    assert kept < word
                kept = word
                decode(word, cert.read(16))
                count += 1
    print(
        "Python replay of",
        count,
        "evenly spaced records from all nonempty pieces passed.",
    )


if __name__ == "__main__":
    mutations()
    sample()
```

### `dual.cpp`

```cpp
// An alternative class enumeration. No solver, bit-domain table or
// implementation of the other enumeration is used here.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <string>
using namespace std;

#ifndef SIZE
#define SIZE 21
#endif
#ifdef NDEBUG
#error Run with assertions
#endif
constexpr int n = SIZE;
static_assert(6 <= n && n <= 25);
using mask = uint32_t;
using Order = array<int, n>;
constexpr int bit(int x) { return 1u << x; }
constexpr int cycle(int x) { return x < 0 ? x + n : x >= n ? x - n : x; }
constexpr int delta(int a, int b) { return cycle(a - b); }
constexpr mask full = (1u << n) - 1;
constexpr int next(int a) { return cycle(a + 1); }
constexpr int prior(int a) { return cycle(a - 1); }
Order perm, rankof, edge;
int M, second, third;
unsigned long long roots = 0, passed = 0, classes = 0, nodes = 0;
FILE *expect = nullptr;
mask options[n][n + 1];

// Test the two obstructions by classifying short cycles once, using gap
// intervals from each possible starting vertex. No sorted triple convention.
bool small_cycles(const Order &c) {
  mask arcs = 0;
  for (int a = 0; a < n; a++) {
    int b = c[a];
    if (a >= b)
      continue;
    int j = c[b];
    if (a == j) {
      mask chord = bit(a) | bit(b);
      // A bit for any endpoint strictly between a and b. Crossings are
      // tested by whether its other endpoint lies in the same interval.
      mask interior = arcs & (bit(b) - bit(a + 1));
      while (interior) {
        int w = __builtin_ctz(interior);
        if (c[w] <= a || c[w] >= b)
          return false;
        interior &= interior - 1;
      }
      arcs |= chord;
    } else if (j > a && c[j] == a) {
      // In increasing order the three positions are a,j,b. If c carries
      // any external vertex to the next open arc, this class is removed.
      assert(j < b);
      for (int w = 0; w < n; w++) {
        if (w == a || w == b || w == j)
          continue;
        int x = w, y = c[w];
        if (a < x && x < j) {
          if (j < y && y < b)
            return false;
        } else if (j < x && x < b) {
          if (y < a || y > b)
            return false;
        } else if (a < y && y < j)
          return false;
      }
    }
  }
  return true;
}

// The lexicographic first difference of two rooted words can be read from
// their gaps, adding the previous tied value before comparing modulo n.
bool least(const Order &a) {
  for (int i = 0; i < n; ++i) {
    int jump = delta(a[next(i)], a[i]);
    if (jump > perm[1])
      continue;
    assert(jump == perm[1]);
    for (int dir : {1, -1}) {
      int start = dir == 1 ? i : next(i), j = next(i);
      if (dir == -1)
        j = i;
      for (int k = 2; k < n; ++k) {
        j = cycle(j + dir);
        int val = cycle(dir * (a[j] - a[start]));
        if (val != perm[k]) {
          if (val < perm[k])
            return false;
          break;
        }
      }
    }
  }
  return true;
}
void finish() {
  ++roots;
  if (!small_cycles(edge))
    return;
  Order other;
  for (int t = 0; t < n; ++t)
    other[rankof[edge[t]]] = rankof[t];
  if (!small_cycles(other))
    return;
  ++passed;
  if (!least(perm) || !least(rankof))
    return;
  ++classes;
  if (expect) {
    array<unsigned char, n> ref;
    if (fread(ref.data(), 1, n, expect) != n ||
        !equal(perm.begin(), perm.end(), ref.begin())) {
      fprintf(stderr, "mismatch at %llu\n", classes);
      abort();
    }
  }
}

// At depth t, perm[0..t] is the path in increasing label order through
// positions, rankof is its partial inverse (unvisited entries equal n).
void build(int t, mask unused) {
  ++nodes;
  int x = perm[t], xprime = rankof[next(x)];
  if (t >= M && rankof[edge[perm[t - M]]] == n)
    return;
  // A predecessor is fixed exactly when x+1 is already on the path away
  // from its root. If so its index in the path is xprime-1.
  int a = (xprime == 0 || xprime == n) ? -1 : xprime - 1;
  int bound = a < 0 ? M : min(M, n - delta(perm[a], x));
  mask choices = options[x][bound] & (unused ? unused : 1u);
  if (t == 0)
    choices &= bit(n + 1 - M);
  else if (t == 1 && second)
    choices &= bit(second);
  else if (t == 2 && third)
    choices &= bit(third);
  while (choices) {
    int u = __builtin_ctz(choices);
    choices &= choices - 1;
    int y = prior(u), j = rankof[y];
    if (j < n) {
      // Earlier endpoint. Two independent adjacent-sum constraints are
      // checked directly on the ranks and on the two position gaps.
      if (j > a || n + j - t > M)
        continue;
      int z = edge[y];
      if (!(j < rankof[z] && rankof[z] <= t))
        continue;
      if (delta(x, y) + delta(y, z) > n)
        continue;
    }
    edge[x] = y;
    if (t == n - 1) {
      finish();
      return;
    }
    perm[t + 1] = u;
    rankof[u] = t + 1;
    build(t + 1, unused - bit(u));
    rankof[u] = n;
  }
}
int main(int argc, char **argv) {
  if (argc != 4 && argc != 5)
    return 2;
  M = atoi(argv[1]);
  second = atoi(argv[2]);
  third = atoi(argv[3]);
  assert(2 <= M && M <= n - 2 && 0 <= second && second < n && 0 <= third && third < n);
  if (argc == 5) {
    expect = fopen(argv[4], "rb");
    assert(expect);
  }
  for (int x = 0; x < n; x++)
    for (int bound = 0; bound <= n; bound++)
      for (int u = 0; u < n; u++) {
        int r = delta(x, prior(u));
        if (2 <= r && r <= bound)
          options[x][bound] |= bit(u);
      }
  rankof.fill(n);
  rankof[0] = 0;
  perm[0] = 0;
  build(0, full - 1);
  if (expect) {
    assert(fgetc(expect) == EOF && feof(expect) && !ferror(expect));
    assert(fclose(expect) == 0);
  }
  printf("%d %d %d %llu %llu %llu %llu %.3f\n", M, second, third, roots, passed, classes,
         nodes, double(clock()) / CLOCKS_PER_SEC);
}
```

### `dual.py`

```python
"""Second exhaustive enumeration with direct successor and rank constraints."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import subprocess
from time import monotonic


def path(t):
    return Path("parts", "%02d-%02d-%02d" % t)


def read(t):
    data = path(t).with_suffix(".txt").read_text().split()
    if tuple(map(int, data[:3])) != t or len(data) != 9:
        raise ValueError(f"bad input header {t}")
    return data


def verify(t):
    data = read(t)
    word_path = path(t).with_suffix(".bin")
    check = subprocess.check_output(
        ["./dual", *map(str, t), str(word_path)], text=True
    ).split()
    if len(check) != 8 or check[:6] != data[:6]:
        raise ValueError(f"mismatch {t} {data} {check}")
    print(*check, flush=True)
    return check


def chunks():
    yield from ((m, 0, 0) for m in range(2, 15))
    yield from ((m, x, 0) for m, x in product(range(15, 19), range(1, 21)))
    yield from product([19], range(1, 21), range(1, 21))


if __name__ == "__main__":
    start = monotonic()
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    ordered = sorted(chunks(), key=lambda t: -int(read(t)[6]))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(verify, ordered))
    print(
        "Matched",
        len(results),
        [sum(int(r[i]) for r in results) for i in [3, 4, 5, 6]],
        round(sum(float(r[7]) for r in results), 3),
        "CPU seconds",
        round(monotonic() - start, 3),
        "wall seconds",
    )
```

### `smaller.py`

```python
"""Optional comparison against the five sorted input streams of the S18 replay."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile
import subprocess
import sys


def require(test, detail):
    if not test:
        raise ValueError(detail)


def compare(m, counts, base):
    n = m + 1
    program = Path(__file__).with_name("dual.cpp")
    with tempfile.TemporaryDirectory() as dest:
        exe = Path(dest, "dual")
        subprocess.run(
            [
                "g++",
                "-O3",
                "-march=native",
                "-std=c++17",
                "-DSIZE=" + str(n),
                str(program),
                "-o",
                str(exe),
            ],
            check=True,
        )
        words = base / ("S" + str(m)) / "expected.bin"
        require(words.stat().st_size == n * counts[2], m)

        def run(limit):
            path = Path(dest, str(limit) + ".bin")
            result = subprocess.check_output(
                [str(exe), str(limit), "0", "0", str(path)], text=True
            )
            data = result.split()
            require(
                int(data[0]) == limit and int(data[5]) * n == path.stat().st_size, m
            )
            return list(map(int, data[3:6]))

        with words.open("rb") as src:
            w = src.read(n)
            for limit in range(n - 2, 1, -1):
                with Path(dest, str(limit) + ".bin").open("wb") as out:
                    while w and w[1] == n + 1 - limit:
                        out.write(w)
                        w = src.read(n)
            require(not w, "wrong prefix")
        with ThreadPoolExecutor(max_workers=4) as pool:
            rows = list(pool.map(run, range(2, n - 1)))
        got = tuple(map(sum, zip(*rows)))
        require(got == counts, (m, got, counts))
        print("Matched S" + str(m), *got, flush=True)


if __name__ == "__main__":
    for m, counts in [
        (10, (259, 45, 18)),
        (12, (3770, 775, 245)),
        (14, (107648, 14264, 4102)),
        (16, (3376035, 423554, 129650)),
        (18, (150796378, 17134265, 5451411)),
    ]:
        compare(m, counts, Path(sys.argv[1]))
```
