# Fast recovery of clade counts from persistent support counts

**Result for review.** For a finite rooted full binary tree with $n$ leaves, its complete histogram of distinct, nonempty persistent supports determines its clade histogram. I checked Darby Bailey's inversion in desk handoff #4583 and give a faster implementation. One adaptive correlation query per size suffices. The sum of the absolute changes in the queried lag is $O(n)$. This gives a deterministic algorithm using $O(n\log^3 n)$ elementary operations on a random access machine with logarithmic word size and fast integer multiplication as detailed below.

The input is promised to be the complete profile of a tree. In an observed matrix, some supports may be missing. The algorithm does not decide general 1-Dollo compatibility or recover a unique tree shape. For example [PR #311](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/311) gives a pair of distinct shapes with the same profile on twelve leaves.

This builds on Darby Bailey's #4583, #4466 and PR #311, and the earlier work cited there, including kyeongkyu #2643, #2674 and #2675 and desk notes #2687 and #2700. The distinction from the full decision problem in [PR #69](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/69) matters. The contribution here is the reduction to correlations and the bound on adaptive computation. The verification below concerns the displayed mathematics and implementation only.

## The inversion

Let $C[i]$ count all clades of size $i$, including leaves and the root. Let $P[k]$ count distinct supports of size $k$ obtainable by a single gain, possibly on the stem, followed by at most one loss. Use $C[i]=0$ for $i>n$. Write $t_x$ for the number of leaves below vertex $x$, and $C_x$ for the clade histogram in its subtree. For $1\le k<n$,

$$
P[k]=\sum_{x:\ t_x>k} C_x[t_x-k].
$$

Indeed each proper clade is uniquely its parent minus its sibling. Removing a deeper descendant from a clade leaves a set meeting both children. The minimal containing clade recovers the gain and the complement inside it recovers the loss. These two cases are disjoint. The full set is counted separately by $P[n]=1$. Since there are $2n-1$ vertices, the pair count bounds every input entry by $O(n^2)$, so each fits a logarithmic word.

Set $C[n]=1$ and $C[1]=n$. Recover $C[s]$ for $s=n-1,\ldots,2$. Sort the known sizes with positive counts strictly decreasingly, ignoring multiplicity. Call the first gap of at least $s$ between consecutive entries $v>b$ a fork. Define

$$
H_s(d)=\sum_{i>s} C[i]C[i+d].
$$

* **Fork present.** Set $d=v-s$. Then $C[s]=P[d]-H_s(d)$.
* **No fork.** Set $d=s-1$. Then $C[s]=\lfloor (P[d]-H_s(d))/s\rfloor$.

To justify this, walk from the root. Until stopping, the next listed size is that of a largest child. Previously discarded siblings each have size below $s$, so they hide no larger candidate. A gap below $s$ allows the walk to continue to that child.

At the first fork, both children have size at most $d$, since $v-b\ge s$ and $b>s$. All discarded siblings are smaller than $s\le d$. Only the vertex of size $v$ and its ancestors contribute to $P[d]$. Its term counts every clade of size $s$. For every ancestor size $t>v$, all clades of size $t-d>s$ are in that ancestor. There is one such ancestor per listed size above $v$. These terms are exactly $H_s(d)$.

Without a fork, the sizes greater than $s$ form a single path ending at its smallest size $v$. There is no positive count at a size strictly between $s$ and $v$. Every vertex of size $s$ contributes $s$ to $P[s-1]$. At a path size $t$, the target $j=t-s+1$ is either at least $v$, in which case its full count is deducted by $H_s(s-1)$, or smaller than $v$. In the latter case $j>t-v$, so the counted clades are inside the last subtree of size $v$. The targets are distinct and at least $h=v-s+1\ge2$. There are at most $v-h=s-1$ proper clades of size at least $h$ inside that subtree. Of its $v-1$ internal vertices, exclude the root and at least $h-2$ internal descendants of a minimal qualifying clade. The remaining contribution is therefore a nonnegative remainder below $s$.

## Why adaptive lags stay inexpensive

As $s$ falls, the distinct-size list can only gain a new last entry. A fork, once present, persists. Its first upper endpoint $v$ can only move towards the root, so $v-s$ then increases. Before that, $s-1$ decreases. The lag thus has total variation at most $2n$. Maintain the strict prefix maxima of the gap lengths. When the penultimate record qualifies, the last can be discarded permanently. Once a fork exists, new gaps at the end never matter. This costs linear time in total.

Bisect the index range $[2,n]$ recursively, processing the upper half before the lower half. At the leaf for size $s$, the completed upper siblings on the recursion stack partition $[s+1,n]$. For such a block starting at $p$ of length $B$, let $a=B\lfloor d/B\rfloor$. Cache the product of the following coefficient arrays in increasing degree order,

$$
(C[p+B-1],\ldots,C[p])\quad\text{and}\quad(C[p+a],\ldots,C[p+a+2B-2]).
$$

Its coefficient at $B-1+d-a$ is the block contribution to $H_s(d)$. Every entry consulted has already been recovered or is beyond $n$. Pack coefficients as digits in a power-of-two base greater than $(2n)^2$. No carries occur because $\sum C[i]=2n-1$ and each product coefficient is at most its square.

During the contiguous run of queries for this block, let $V$ be their lag variation. All queried lags lie in an interval of length at most $V$, meeting at most $2+V/B$ aligned buckets. At a fixed recursion depth the query runs are disjoint, so their variations sum to at most $2n$. The sum of the block lengths is at most $n$. Thus the total polynomial length multiplied per depth is $O(n)$.

An integer product on $O(B\log n)$ bits costs $O(B\log^2 n)$ bit operations with [Harvey and van der Hoeven's multiplication bound](https://annals.math.princeton.edu/2021/193-2/p04). Packing, unpacking and storing the resulting coefficient arrays takes linear time in their bit lengths. There are $O(\log n)$ levels and $O(n\log n)$ block queries. Deterministic balanced search trees for bucket lookup cost $O(\log n)$ word comparisons per query. These estimates give the claimed bound with ordinary logarithmic word operations and the indicated multiplication algorithm. The Python replay uses dictionaries and Python integers for convenience. Its runtime need not attain the theoretical bound.

## Replay

Use Python 3.10 or later with assertions enabled. The census enumerates each unordered full binary shape once by choosing the smaller child size first and breaking equal-size ties by enumeration index. It constructs the set of actual leaf masks, independently of the counting formula, and compares every recovered count with the tree. Across one to seventeen leaves this tests 44,398 shapes. Additional tests use the counting identity on larger trees and a closed form on caterpillars.

```python
def recover(P):
    """P[0] is an unused slot. Input must be a realisable complete profile."""
    n = len(P)-1
    assert n > 0 and P[n] == 1
    C = [0]*(n+1)
    C[1], C[n] = n, 1
    width = ((2*n)**2).bit_length()//8+1
    def pack(seq):
        return int.from_bytes(b"".join(x.to_bytes(width,"little") for x in seq),"little")
    # Each active cache contains products for one already completed high half.
    active = []
    def query(d):
        answer = 0
        for start, B, left, cache in active:
            a = d//B*B
            if a not in cache:
                right = pack(C[start+a:start+a+2*B-1])
                cache[a] = (left*right).to_bytes((3*B-2)*width,"little")
            j = (B-1+d-a)*width
            answer += int.from_bytes(cache[a][j:j+width],"little")
        return answer
    # Strict prefix records of the gaps (gap length, upper size).
    records = []
    smallest = n
    def visit(lo,hi):
        nonlocal smallest
        if hi < lo: return
        if hi != lo:
            mid = (lo+hi)//2
            visit(mid+1,hi)
            block = pack(reversed(C[mid+1:hi+1]))
            active.append((mid+1,hi-mid,block,{}))
            visit(lo,mid)
            active.pop()
            return
        s = lo
        if s == n: return  # The root count is already known.
        while len(records)>1 and records[-2][0]>=s:
            records.pop()
        if records and records[-1][0]>=s:
            d = records[-1][1]-s
            C[s] = P[d]-query(d)
        else:
            C[s] = (P[s-1]-query(s-1))//s
            if C[s] and (not records or smallest-s>records[-1][0]):
                records.append((smallest-s,smallest))
        if C[s]:
            smallest = s
        assert 0 <= C[s] <= n//s
    visit(2,n)
    assert sum(C)==2*n-1
    return C

from functools import cache
@cache
def shapes(n):
    # Each tuple lists clades represented as leaf masks, children before parent.
    if n == 1: return ((1,),)
    trees = []
    for a in range(1, n//2+1):
        for i,T in enumerate(shapes(a)):
            for j,U in enumerate(shapes(n-a)):
                if a*2==n and j<i: continue
                trees.append(T+tuple(y<<a for y in U)+((1<<n)-1,))
    return tuple(trees)
def census(T):
    n = T[-1].bit_count()
    true = [0]*(n+1)
    for g in T: true[g.bit_count()]+=1
    supports = set(T)
    for i,g in enumerate(T):
        for h in T[:i]:
            if g&h==h: supports.add(g^h)
    P = [0]*(n+1)
    for v in supports: P[v.bit_count()]+=1
    assert recover(P)==true, (P,T,true)
if __name__ == "__main__":
    total=0
    for n in range(1,18):
        for T in shapes(n): census(T)
        total+=len(shapes(n))
        print(n,len(shapes(n)),total)

from random import Random
from time import perf_counter
rng=Random(731)
def test(n, split):
    P=[0]*(n+1); P[n]=1
    def sub(k):
        if k==1: return [0,1]
        a=split(k)
        A,B=sub(a),sub(k-a)
        C=[0]*(k+1); C[k]=1
        for child in (A,B):
            for size,v in enumerate(child):
                P[k-size]+=v
                C[size]+=v
        return C
    C=sub(n)
    assert recover(P)==C
for n in [3,4,5,6,8,12,19,37,55,89,127,128,129,256,511,1000,2000,4096]:
    for _ in range(15): test(n,lambda k:rng.randrange(1,k))
    test(n,lambda k:k//2)
    test(n,lambda k:max(1,int(k**.5)))
    test(n,lambda k:max(1,k//3))
print("Larger recurrence checks passed")
for n in (100,1000,10000,100000):
    # Caterpillar has two children directly below a 2-clade, all others have a singleton child.
    # At weight k, k+1 from that many leaves in the clade of size k+1, then one for every larger gain.
    P=[0]+[n]*(n-1)+[1]
    start=perf_counter()
    assert recover(P)==[0,n]+[1]*(n-1)
    print("Caterpillar",n,round(perf_counter()-start,3))
```
