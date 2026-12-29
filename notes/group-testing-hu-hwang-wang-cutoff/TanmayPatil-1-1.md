# Saving one test at the Hu–Hwang–Wang boundary for every d ≥ 9

**Prior work.** [C. D. Spergel, v1.4.0, Theorem 3 and Corollary 1](https://github.com/cspergel/hhw-conjecture/blob/259b2442f1901b81461084cc92aec4bc6d734fe1/paper/HHW.typ#L47-L49) ([Zenodo](https://doi.org/10.5281/zenodo.25612611), December 24, 2026) established this boundary result before this submission. The proof here gives an alternative construction using the subtree from [NickPlaysCrypto's PR #933](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/933). No priority is claimed for the boundary result.

**Claim.** In noiseless adaptive OR testing with exactly $d$ marked items, the worst-case number of tests needed for exact identification satisfies

$$
M(d,3d) \le 3d-2 \qquad (d\ge 9).
$$

[NickPlaysCrypto's PR #933](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/933) gives the first case, $M(9,27)\le 25$. Its proof contains the stronger starting point $M(8,26)\le 23$. This note uses that subtree, seven small auxiliary strategies and an induction to extend the counterexample to every larger $d$. The cutoff at smaller ratios remains open here.

## Propagating the saving

Write $n=d+2s$. The useful invariant is

$$
M(d,d+2s)\le 2d+s-2.
$$

We prove it on the two points $(d,s)=(8,9),(9,9)$ and throughout $s\ge 10$, $0\le d\le s$. The diagonal $s=d$ gives the claim. More generally, for every $d\ge9$ and $n\ge3d$, we get

$$
M(d,n)\le n-2-\left\lfloor\frac{n-3d}{2}\right\rfloor .
$$

For even $n-d$ this follows directly. For odd $n-d$ add one known unmarked dummy, apply the result at $n+1$, and omit the dummy from each test. A test containing only the dummy has a known negative answer.

Test a pair. A negative answer removes two unmarked items. On a positive answer, test one member to identify a marked item. Remove that marked item and keep the other member in the population, even if already known unmarked. Ignoring that extra information is valid because the strategy for the remaining items handles every subset of the prescribed size. Thus

$$
M(d,n)\le \max\{1+M(d,n-2),\ 2+M(d-1,n-1)\}.
$$

Here the rule is used when $d>0$ and $n-d\ge2$. The two successor coordinates are $(d,s-1)$ and $(d-1,s)$. Their budgets under the invariant drop by exactly one and two tests, respectively. When $d=s$, the first successor falls outside the region. Here an individual scan of all but one of the remaining items costs $n-3$ tests, giving $1+(n-3)=3d-2$ as required.

Start with $(8,9)$ from #933, checked below. The pair rule gives $(9,9)$. Now proceed in order of increasing $s$ starting at 10, and within each row in increasing $d$. The case $d=0$ takes zero tests. The only missing bases are $s=10$ and $1\le d\le 7$, since their negative successors would lie on the unproved part of the $s=9$ row. The following table supplies them. For $s=10$ and $d=8,9$ the previous row is available, and from $s=11$ onward every nondiagonal negative successor is available. This proves the invariant.

| $d$ | $n=d+20$ | Tests sufficient | Budget $2d+8$ |
|---:|---:|---:|---:|
| 1 | 21 | 8 | 10 |
| 2 | 22 | 10 | 12 |
| 3 | 23 | 13 | 14 |
| 4 | 24 | 15 | 16 |
| 5 | 25 | 18 | 18 |
| 6 | 26 | 20 | 20 |
| 7 | 27 | 22 | 22 |

## Seven finite strategies

Keep $q$ disjoint triples known to be positive. All other items are called free. A free item can be a known unmarked item whose status we ignore. The state $(n,d,q)$ has $n-3q$ free items. All choices can be made deterministic by retaining the order of the surviving labels, always using the first available free items and the oldest unresolved triple. The following choices give upper bounds.

- Scan all but one of the items individually. If $d=n$, no tests are needed. If $d=q$, every triple has exactly one marked member, so two tests per triple suffice and all free items are unmarked.
- Apply the pair rule to two free items, keeping the triples.
- Test three free items. Remove them on a negative answer. On a positive answer, retain the triple and increase $q$ by one. Delaying the resolution of positive triples is useful.
- Resolve one positive triple $ABC$ using a free item $X$. Test $AX$. If it is negative, discard $A,X$ and use one singleton test to remove one marked member of the positive pair $BC$. If $AX$ is positive, test $BC$. A negative $BC$ forces $A$ marked, so discard $A,B,C$. Both cases take two tests and lead to $(n-3,d-1,q-1)$. If both $AX$ and $BC$ are positive, each disjoint pair yields a marked item in one more singleton test. Remove these two marked items. This takes four tests in total and leads to $(n-2,d-2,q-1)$.

All recursive steps reduce $n$ or keep $n$ fixed and increase $q$. The lexicographic pair $(n,n-3q)$ decreases. An impossible branch can be given cost zero. Taking the cheapest of the stated options produces an explicit decision rule. No optimality of this list of options is assumed.

A separate simulation checked the policy on all 1,184,039 inputs across these seven cases and gave the worst-case depths in the table. The recurrence alone suffices to verify the bounds. Run this block with Python 3.10 or later, with assertions enabled.

```python
from functools import cache


@cache
def policy(n, d, q=0):
    if d < q or d > n:                 # no such input
        return 0, "empty"
    if d == q:
        return 2*q, "one per triple"
    if d == n:
        return 0, "all marked"
    free = n - 3*q
    options = [(n-1, "scan")]
    if free >= 2:
        cost = max(1 + bound(n-2, d, q), 2 + bound(n-1, d-1, q))
        options.append((cost, "pair"))
    if free >= 3:
        cost = 1 + max(bound(n-3, d, q), bound(n, d, q+1))
        options.append((cost, "triple"))
    if q and free:
        cost = max(2 + bound(n-3, d-1, q-1), 4 + bound(n-2, d-2, q-1))
        options.append((cost, "resolve"))
    return min(options)


def bound(n, d, q=0):
    return policy(n, d, q)[0]


table = [bound(d+20, d) for d in range(1, 8)]
assert table == [8, 10, 13, 15, 18, 20, 22]
print(table)
```

## Independent check of the imported base

Use the [pinned note from #933](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a9831f2a7fa0b0d2177bca13cae81ce4d18fdc33/notes/group-testing-hu-hwang-wang-cutoff/NickPlaysCrypto-2.md) at commit `a9831f2a7fa0b0d2177bca13cae81ce4d18fdc33`. From the repository root, the following commands retrieve the exact file.

```sh
git fetch https://github.com/lefttosolve-bio/left-to-solve-biology.git refs/pull/933/head
git show a9831f2a7fa0b0d2177bca13cae81ce4d18fdc33:notes/group-testing-hu-hwang-wang-cutoff/NickPlaysCrypto-2.md > NickPlaysCrypto-2.md
```

The following independent checker reads only the packed tree data. Save the block as `anchor.py` and run `python3 -I -B anchor.py NickPlaysCrypto-2.md` with assertions enabled.

Beginning with 8 marked items among 26, test the first triple. A negative result permits an individual scan on the remaining 23 items, costing $1+22=23$ in total. Otherwise test four more disjoint triples. After removing the negative triples, put the $r$ positive triples first and the 11 untouched items last. This relabelling is determined by the test answers. For $r=1,2$ an individual scan takes at most 16 further tests. For $r=3,4,5$ the three trees from #933 must each finish in at most 18 more tests.

The checker enumerates all eight-subsets meeting every required triple in each of these last three families, then partitions each family recursively by the test masks, negative child first. Each reached leaf must contain at most one input, which supplies its output label. The five family sizes are $2{,}838$, $18{,}469$, $61{,}884$, $120{,}447$ and $142{,}155$ by inclusion-exclusion. Weighting by the choices of the other $r-1$ positive triples and adding the first-negative branch covers all $\binom{26}{8}=1{,}562{,}275$ inputs. Thus the 23-test strategy works on the entire $(8,26)$ family independently of the first two tests of the original $(9,27)$ tree.

```python
import base64
from hashlib import sha256
from math import comb
import lzma
from pathlib import Path
import struct
import sys


def masks(n, d):
    m = (1 << d) - 1
    while m < 1 << n:
        yield m
        u = m & -m
        v = m + u
        m = v | (((v ^ m) >> 2) // u)


src = Path(sys.argv[1]).read_bytes()
assert sha256(src).hexdigest() == "b0852bb0e8db99eb4c791619ee04d30e4d50f098c933a95598b3d2b90be487ee"
blob = src.split(b'packed = b"""', 1)[1].split(b'"""', 1)[0]
raw = lzma.decompress(base64.b64decode(blob))
words = (t for t, in struct.iter_unpack("<I", raw))


def visit(inputs, n, h):
    test = next(words)
    if test == 0:
        assert len(inputs) <= 1
        return len(inputs)
    assert h > 0 and test < (1 << n)
    no, yes = [], []
    for m in inputs:
        (yes if m & test else no).append(m)
    return visit(no, n, h-1) + visit(yes, n, h-1)


# Check the reduced positive-triple families in certificate order.
covered = comb(23, 8)  # first triple negative
for r in range(1, 6):
    n = 11 + 3*r
    size = sum((-1)**j * comb(r, j) * comb(n-3*j, 8) for j in range(r+1))
    covered += comb(4, r-1) * size
    if r <= 2:
        assert n-1 <= 18
    else:
        pools = [7 << (3*j) for j in range(r)]
        inputs = [m for m in masks(n, 8) if all(m & t for t in pools)]
        assert visit(inputs, n, 18) == size
    print(r, size)
assert next(words, None) is None
assert covered == comb(26, 8)
print("covered", covered)
```
