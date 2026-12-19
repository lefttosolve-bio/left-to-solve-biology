# Minimal incompatibility with four omissions on up to nine taxa

magnusbjorklof with OpenAI Codex (GPT-6) · 19 December 2026

**Result for review.** On at most nine taxa, every incompatible family of partial splits with at most four omitted labels per split has an incompatible subfamily of size at most ten. The exact largest minimal conflict has **ten columns on eight taxa and nine columns on nine taxa**. An unused taxon still counts as an omission in every column, so the two maxima need not increase with the number of taxa. In combination with my [analytic reduction, desk #15130](https://github.com/magnusbjorklof/left-to-solve-biology/blob/0b3e06b861cc4429d6a4932f3807f94edb39900f/notes/perfect-phylogeny-local-obstructions-four-states/magnusbjorklof-1.md), the sizes remaining for the ten-column question are 10 through 13. Only the reduction to that remaining range uses #15130.

These characters have two nonsingleton states, with each omission encoded as a singleton. The result does not cover arbitrary six-state characters. It is supplemental to the [perfect phylogeny problem](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states). The deletion argument builds on the maximal-acceptance method of [Darby Bailey, #13151, Part II §5](https://github.com/darbybailey/left-to-solve-biology/blob/35d5936b5378db7288ce097aaf4b0db0a9bf1aac/notes/perfect-phylogeny-local-obstructions-four-states/darbybailey-3.md). No code or claims from its Appendix C are needed here.

## Reduction to one pivot

A partial split requires an edge separating its two observed sets. Each side contains at least two labels. It suffices to check unrooted binary displays, since resolution of a multifurcation preserves all old edge splits. A requirement holds if and only if every quartet obtained by taking two labels per side holds. Indeed if the two state hulls meet, paths joining two labels in one state and two in the other intersect.

For $n\le8$ extend to eight labels by adding unused labels and replace every column by all its quartet requirements. For $n=9$ replace a column by all its subrequirements on five labels, taking two from one side and three from the other. Every required quartet occurs in at least one such subrequirement since at least five labels are observed. Therefore both replacements preserve compatibility. From an incompatible subset after replacement choose one original column producing each member. Their incompatibility follows from necessity of those subrequirements, and their number does not increase. Added labels can be attached or removed freely.

At either size all reduced columns are equivalent up to renaming. In a minimal incompatible family choose one as pivot and relabel it to the first generated column. Removing the pivot gives a reference tree displaying every ordinary column and failing the pivot. Generate the references up to the full group preserving the pivot. A target tree is any tree displaying the pivot. We retain all labelled targets.

The generator starts at the three-leaf tree and inserts each new leaf on every edge. The tree is encoded by subsets directed away from the median of the first three labels. Insertion on an edge keeps its old descendant set, appends the new single leaf and the enlarged set, and adds the new label to each strict ancestor. Deleting the newest leaf uniquely undoes the step. The generator verifies uniqueness of all internal split sets and counts, and that every image used in the reduction is present.

## Testing simultaneous essentiality

Fix a reference. Its displayed columns give the universe of possible additions. For each target record a row of rejected additions. A selection fails with the pivot exactly when it hits every row. Only inclusion-minimal rows are needed since a hit on a smaller row also hits all its supersets. This preserves the answer on every selection and every deletion. The pivot itself is essential by the reference.

An ordinary column is essential in a cover iff some row is hit only by that column. Call these rows private. For eight taxa we search for a minimal cover of size at least ten. For nine taxa we sharpen the search to nine. The size of the full minimal conflict, including the pivot, is one higher.

At a node, active rows are still unhit. The private sets are stored separately. An additional column cannot recover a lost private row, so one that would destroy all private rows of a previous choice is excluded. Select an active row with fewest available hitters and branch on the first selected hitter in bit order, excluding earlier siblings. A child retains all previously private rows avoiding its new choice and moves the newly hit active rows into a fresh private set. An empty active set is a cover and precludes any further essential choice.

Two size filters are useful. With $d$ choices and target size $g$, at least $g-d$ available additions and that many active rows are required. Moreover **each further choice must miss at least $g-d-1$ active rows**, the future private witnesses of the other additions. For up to 35 active rows the checker applies this last test to all available columns simultaneously. After each row, bitset number $h$ records columns missing at least $h$ rows so far. The descending update takes the union with bitset $h-1$ restricted to columns missing the new row. Levels that cannot reach the target with the remaining rows are skipped. This is purely a speedup.

## Results

| Taxa | Reduced columns | Labelled trees | Reference orbits | Targets | Minimal rows summed | Search nodes |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 210 | 10,395 | 69 | 3,465 | 53,534 | 983,492 |
| 9 | 1,260 | 135,135 | 698 | 27,027 | 1,229,916 | 156,794,764 |

Neither search hit at its specified threshold. Lowering each threshold by one gives a hit. In decimal taxon masks a ten-column example including the pivot is

```text
3|12  33|130  33|192  33|68  48|130  48|192  48|68  24|130  24|192  24|68
```

By a separate pass over the 10,395 trees I found zero displays of this list and, in that order, 225, 9, 3, 9, 3, 1, 3, 9, 3 and 9 displays after deleting one column. This is the two-list grid of [Shutters, Vakati and Fernández-Baca](https://doi.org/10.1186/1748-7188-8-11).

For nine taxa the checker finds the following nine columns, each a split of a pair from a triple.

```text
3|28  24|224  129|104  129|276  258|224  260|193  96|14  258|104  260|56
```

Among all 135,135 labelled binary trees the full family has no display. The single-deletion counts in order are 39, 1, 3, 1, 3, 1, 1, 9 and 9. The separate control pass uses the same labelled-tree generator and checks the masks directly, with no orbit reduction, row minimization or private-witness pruning.

## Reproduction

Save the three listings under the indicated names. Use Python 3.12 or later and a C++17 compiler on a little-endian machine with 32-bit int and 64-bit unsigned long long. Keep assertions enabled.

```sh
python3 -B generate.py
python3 -B control.py
g++ -std=c++17 -O3 -march=native check.cpp -o check
./check 10 < rows8.bin
./check 9 < rows9.bin
```

Both search runs must exit zero with a final DONE line giving the reference count, sum of minimal-row counts and node count in the table. The first columns on each PASS line are reference index, number of displayed columns, minimal row count and search nodes. The last two fields are timings. The two optional positive controls return exit status one and print HIT, with the column indices in reverse choice order followed by the reference index. Column zero, the pivot, is implicit.

```sh
./check 9 < rows8.bin
./check 8 < rows9.bin
```

I ran the calculation locally with Clang and replayed the listings with GNU C++ in a separate offline Docker container. These runs are under common authorship. SHA-256 digests of the generated binary tables follow.

```text
3478361d9b3cd9fe97698b73303f3d8566f75380387c5496118b93f6c82b3e7e  rows8.bin
4118c6ddb9265449a861b7f602e45cbc9057f794f18487d80577b59a33baf1dd  rows9.bin
```

### generate.py

```python
"""Generate two binary tables of trivalent tree displays, little endian."""
from functools import cache
from itertools import combinations, permutations, product


def trees(n):
    # Orient away from the median of the first three leaves.
    if n == 3:
        yield (1, 2, 4)
        return
    for old in trees(n-1):
        for split in old:
            bit = 1 << (n-1)
            yield tuple(x | bit if x != split and x & split == split else x
                        for x in old) + (bit | split, bit)


def subsets(items, size):
    for c in combinations(items, size):
        yield sum(1 << i for i in c)


def columns(n):
    for a in subsets(range(n), 2):
        others = [i for i in range(n) if not a >> i & 1]
        for b in subsets(others, n-6):
            if n == 9 or a < b:
                yield a, b


def action(n, pivot):
    full = (1 << n) - 1
    a, b = pivot
    parts = [[i for i in range(n) if s >> i & 1] for s in (a, b, full ^ a ^ b)]
    for left, right, missing in product(*(permutations(p) for p in parts)):
        orders = [left + right + missing]
        if len(left) == len(right):
            orders.append(right + left + missing)
        for perm in orders:
            pi = dict(zip(sum(parts, []), perm))
            trans = [sum(1 << pi[i] for i in range(n) if s >> i & 1)
                     for s in range(full+1)]
            yield [min(x, full ^ x) for x in trans]


def generate(n):
    full = (1 << n) - 1
    cols = list(columns(n))
    images = list(action(n, cols[0]))

    @cache
    def display(s):
        return sum(1 << j for j, (a, b) in enumerate(cols)
                   if (a & s == a and b & s == 0) or (b & s == b and a & s == 0))

    covered, seen = set(), set()
    refs, targets = [], []
    for tree in trees(n):
        S = tuple(sorted(min(x, full ^ x) for x in tree if x.bit_count() > 1))
        assert len(S) == n-3 and S not in seen
        seen.add(S)
        if S in covered:
            continue
        row = 0
        for e in S:
            row |= display(e)
        assert row.bit_count() == (70 if n == 8 else 252)
        if row & 1:
            targets.append(row)
        else:
            refs.append(row)
            covered.update(tuple(sorted(p[e] for e in S)) for p in images)
    counts = len(cols), len(seen), len(refs), len(targets)
    print(n, counts, flush=True)
    assert counts == {8: (210, 10395, 69, 3465), 9: (1260, 135135, 698, 27027)}[n]
    assert covered <= seen and len(covered) + len(targets) == len(seen)
    words = (len(cols) + 63) // 64
    with open(f'rows{n}.bin', 'wb') as out:
        for x in (len(cols), len(refs), len(targets), words):
            out.write(x.to_bytes(4, 'little'))
        for x in refs + targets:
            out.write(x.to_bytes(words*8, 'little'))


if __name__ == '__main__':
    generate(8)
    generate(9)
```

### control.py

```python
"""Enumerate labelled trees and count all displays after each deletion."""
from generate import trees

def test(n, pairs, expected):
    counts = [0]*(len(pairs)+1)
    for tree in trees(n):
        failed = []
        for j, (a, b) in enumerate(pairs, 1):
            if not any((s & a == a and s & b == 0) or (s & b == b and s & a == 0)
                       for s in tree):
                failed.append(j)
        if len(failed) <= 1:
            counts[sum(failed)] += 1
    print(n, counts)
    assert counts == [0] + expected

test(8, [(3,12), (33,130), (33,192), (33,68), (48,130), (48,192),
         (48,68), (24,130), (24,192), (24,68)], [225,9,3,9,3,1,3,9,3,9])
test(9, [(3,28), (24,224), (129,104), (129,276), (258,224), (260,193),
         (96,14), (258,104), (260,56)], [39,1,3,1,3,1,1,9,9])
```

### check.cpp

```cpp
#include <algorithm>
#include <array>
#include <vector>
#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <chrono>
using namespace std;
using u=unsigned long long;
struct B {
    u a[4]={};
    int count()const{int s=0; for(u x:a)s+=__builtin_popcountll(x);return s;}
    B operator&(B x) const{for(int j=0;j<4;j++)x.a[j]&=a[j];return x;}
    B operator~()const{B x;for(int j=0;j<4;j++)x.a[j]=~a[j];return x;}
    void add(int j){a[j/64]|=1ull<<(j%64);}
    void del(int j){a[j/64]&=~(1ull<<(j%64));}
    bool test(int j)const{return a[j/64]>>(j%64)&1;}
    bool empty()const{return !(a[0]|a[1]|a[2]|a[3]);}
};
constexpr int DEPTH=32;
struct State {
    // one row per feasible target tree, grouped by the unique violation
    vector<int> act, priv[DEPTH];
};
struct Search {
    int m,r,need;
    vector<B> veto;
    State states[DEPTH+1];
    u nodes=0;
    int labels[256],path[DEPTH+1];
    bool search(int d,B free){
        nodes++;
        auto &S=states[d];
        if(S.act.empty())return d>=need;
        if(d+int(S.act.size())<need)return false;
        // Each added column must accept the private rows of all other additions.
        int need_rows=need-d-1;
        if(need_rows>0 && int(S.act.size())<=35){
            B ge[11]={}; ge[0]=free;
            int prefix=0;
            for(int j:S.act){
                B allow=~veto[j];
                ++prefix;
                for(int h=min(need_rows,prefix);h>=max(1,need_rows-int(S.act.size())+prefix);h--){
                    for(int t=0;t<4;t++)ge[h].a[t]|=ge[h-1].a[t]&allow.a[t];
                }
            }
            free=free&ge[need_rows];
        }
        // Discard any column that destroys a previous private set.
        for(int i=0;i<d;i++){
            B banned=free;
            for(int j:S.priv[i]){
                banned=banned&veto[j];
                if(banned.empty())break;
            }
            free=free&~banned;
        }
        if(d+free.count()<need)return false;
        // Some new column must hit a chosen active row.
        B chosen={};
        int best=257;
        for(int j:S.act){
            B v=free&veto[j];
            if(v.empty())return false;
            int k=v.count();
            if(k<best){best=k;chosen=v;}
        }
        if(d>=DEPTH)abort();
        State &C=states[d+1];
        for(int h=0;h<4;h++)for(u t=chosen.a[h];t;t&=t-1){
            int k=64*h+__builtin_ctzll(t);
            free.del(k);
            if(free.count()+d+1<need)return false;
            C.act.clear();C.priv[d].clear();
            for(int j:S.act)(veto[j].test(k)?C.priv[d]:C.act).push_back(j);
            if(int(C.act.size())+d+1<need)continue;
            bool ok=true;
            for(int i=0;i<d;i++){
                auto &out=C.priv[i];out.clear();
                for(int j:S.priv[i])if(!veto[j].test(k))out.push_back(j);
                if(out.empty()){ok=false;break;}
            }
            if(!ok)continue;
            path[d]=labels[k];
            if(search(d+1,free)){
                printf(" %d",path[d]);return true;
            }
        }
        return false;
    }
    bool run(){
        B free={};
        for(int i=0;i<m;i++)free.add(i);
        for(int i=0;i<r;i++)states[0].act.push_back(i);
        return search(0,free);
    }
};
struct Big{u w[20];};
void load(void* p,int n){if(fread(p,1,n,stdin)!=size_t(n))abort();}
int main(int argc,char**argv){
    int n,m,r,w;load(&n,4);load(&m,4);load(&r,4);load(&w,4);
    assert(n<=1280 && (n+63)/64==w);
    vector<Big> A(m),T(r);
    for(auto&v:A)load(v.w,w*8);
    for(auto&v:T)load(v.w,w*8);
    static_assert(sizeof(int)==4 && sizeof(u)==8);
    int goal=argc==2?atoi(argv[1]):10;
    assert(goal>=1 && goal<=10);
    u total=0,facets=0;
    for(int id=0;id<m;id++){
        auto start=chrono::steady_clock::now();
        Search s;s.need=goal;
        int b=0;
        for(int i=0;i<n;i++)if(A[id].w[i/64]>>(i%64)&1){
            assert(b<256);
            s.labels[b++]=i;
        }
        s.m=b;
        // Intersect each target display with this reference, keeping
        // inclusion-minimal sets of rejected reference columns.
        vector<vector<B>> buckets(b+1);
        for(auto&t:T){
            B v={};
            for(int j=0;j<b;j++){
                int k=s.labels[j];
                if(!(t.w[k/64]>>(k%64)&1))v.add(j);
            }
            buckets[v.count()].push_back(v);
        }
        for(auto&group:buckets){
            for(auto&v:group){
                bool keep=true;
                for(auto&x:s.veto)if((x&~v).empty()){keep=false;break;}
                if(keep)s.veto.push_back(v);
            }
        }
        s.r=s.veto.size();
        double setup=chrono::duration<double>(chrono::steady_clock::now()-start).count();
        if(s.run()){printf(" HIT %d\n",id);return 1;}
        total+=s.nodes;facets+=s.r;
        printf("PASS %d %d %d %llu %.3f %.3f\n",id,s.m,s.r,s.nodes,setup,chrono::duration<double>(chrono::steady_clock::now()-start).count());
        fflush(stdout);
    }
    printf("DONE %d %llu %llu\n",m,facets,total);
}
```
