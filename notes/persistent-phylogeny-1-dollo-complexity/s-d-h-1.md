# How many rows witness a failure of 1-Dollo compatibility?

A supplementary result for [persistent phylogeny](https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity). The question here is how much of a contradictory input one has to keep to explain the contradiction.

**Result.** For every $k \ge 3$ there is an incompatible matrix with $k$ columns and $k+3$ rows that becomes compatible on deleting **any** row or column. For $k=3,4,5$ the bound is sharp. At these widths every incompatible matrix contains an incompatible restriction to at most $k+3$ rows. Whether this upper bound continues to hold at larger widths is left open here.

For example, with five columns, checking every seven-row restriction can miss a contradiction. Checking every eight-row restriction suffices for inputs with at least eight rows. The eight rows below give a tight example.

```text
10000
01000
11000
10100
10010
11110
01001
11101
```

The construction below proves the lower bound from width five onward. Two exhaustive computations establish the finite results. They also give the full list of **220** critical patterns through five columns, up to row and column permutations. The programs generate the list in about 3.3 KB of text. No patient data are involved. The unrestricted computational complexity classification and its Lean verification are outside this claim.

## Conventions and prior work

Use the complete rectangular matrices with at least one row from [mt211211's proposed statement, PR 69](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/69). A rooted tree starts at zero. Each column is gained exactly once and lost at most once globally. The leaves have precisely the observed row states. Edges may carry several changes or none.

A clade consists of the leaves below one vertex. A nonempty column support is a clade minus an optional contained clade, representing its gain and loss. Conversely any such representations on one tree work simultaneously. Allow a stem above the tree for full gains. An empty column can be gained on a new stem edge and lost on the next. Refine forks to binary without destroying clades. Restricting to a nonempty row subset preserves compatibility by intersecting all clades with that subset. Duplicate observations can be attached as identical leaves and a zero observation as an extra root child.

A **row-minimal** negative instance becomes feasible on deleting any one row. Call it **critical** if removing any one column also suffices. Neither kind needs repeated or zero rows. Critical patterns cannot repeat a column. No column is complemented in this count.

This builds on [mt211211's fork test, PR 262](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/262), [zxcipo753's forcing rule, PR 340](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/340) and [j-a-martins's census in PR 537](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/537). PR 537 gives the three-column case, a cycle construction with equally many rows and columns, and a census through six **rows**. Fixing the number of **columns** instead covers all row counts. The results agree on the overlap. No priority claim is intended.

## A family with three more rows than columns

For $t \ge 0$ use four ordinary columns A, B, C, D. The table lists the ones in those columns.

| Row | Ordinary ones |
|---|---|
| a | A |
| b | B |
| c | AB |
| d | AC |
| e | AD |
| f | ABCD |
| p | B |
| each of $z_1,\ldots,z_t$ | AB |
| q | ABC |

Add one column per edge of the path $p,z_1,\ldots,z_t,q$, supported on its two endpoints. Thus $k=t+5$ and there are $t+8$ rows. At $t=0$ this gives the example above, with the sole path column E.

### Incompatibility

We use the following fork criterion from PR 262. A support passes a binary fork with child clades X and Y if it misses their union, lies entirely in one child, or fills at least one child. Passing every fork is equivalent to being displayable. Indeed, inside a gain the zeros form one loss clade, and above the gain the positives are confined to one child. Conversely, take the smallest clade containing the positives. If its zeros are nonempty, their smallest containing clade must consist entirely of zeros. Otherwise both children of the latter clade have zeros, a positive occurs below it, and either the positives extend outside it or, at the gain itself, meet both children. This violates the test.

**Connected unions.** If two displayed supports intersect, their union is displayed on the same tree. At a fork where neither child is full in the union, each support meeting the fork must be confined to one child. By intersection both then lie in that same child. This proves the criterion for the union. Iterating along the path displays its entire vertex set, so deleting the internal path rows would display the base column E on the eight remaining rows. It suffices to rule out the base case.

The five supports are A = acdefq, B = bcfpq, C = dfq, D = ef and E = pq. Their intersection graph is connected and they cover the leaves. Their gain clades are nested or disjoint, so one maximal gain contains all five supports. Hence some gain spans all leaves. The complement of that column’s support is a required loss clade $F$.

If a required clade $H$ crosses a support $S$ (nonempty intersection and both differences nonempty), the gain must contain $H$ and the loss must lie inside $H$. Thus $H \cup S$ and $H \setminus S$ are required clades. Write these operations as +S and −S, applied from left to right starting at F. In every possible case the two final clades cross, which a tree forbids.

| Spanning gain | F | First forced clade | Second forced clade |
|---|---|---|---|
| A | bp | +E+C+B = bcdfpq | +E+C+D = bdefpq |
| B | ade | −C = ae | −D = ad |
| C | abcep | −B = ae | −D = abcp |
| D | abcdpq | −B = ad | −C = abcp |
| E | abcdef | −B = ade | −C = abce |

### Why every deletion repairs the instance

Use $(X,Y)$ for a fork and $[T,s_1,\ldots,s_j]$ for successive attachments on top of $T$, starting with $(T,s_1)$. An empty list leaves $T$ unchanged. Define

- $L=[(b,p),z_1,\ldots,z_t]$,
- $R=[(((d,e),f),q),z_t,\ldots,z_1]$.

Each line below gives a tree for the indicated deletion. Only one of L and R is used in each line.

| Delete | Tree |
|---|---|
| row a | (b,(c,(R,p))) |
| row b | (a,(c,(R,p))) |
| row c | (a,[L,q,d,f,e]) |
| row d | (a,[L,q,f,e,c]) |
| row e | (a,(((L,q),(d,f)),c)) |
| row f | (a,[L,q,d,c,e]) |
| column A | (a,(b,(c,(R,p)))) |
| column B | (a,[L,q,d,f,e,c]) |
| column C | (a,((L,q),(c,((d,e),f)))) |
| column D | (a,((((L,q),(d,f)),c),e)) |

For deletion of path edge number $j$, indexed from zero, use $(a,(L',(c,R')))$, where the appended lists in L and R are respectively $z_1,\ldots,z_j$ and $z_t,\ldots,z_{j+1}$. Deleting any path vertex now follows by deleting an incident edge first, restricting away that vertex, and restoring the missing column as a singleton.

Here is a finite way to check the templates for **all** lengths.

1. Every retained path edge joins consecutive leaves on one of the displayed chains. The clade just after the second attachment minus the clade just before the first gives their pair.
2. For an ordinary column, all appended z leaves have a common bit. If it is one, each new fork fills its leaf child. If it is zero, every fork after the first has a zero on both sides, and the presence of positives below and outside is independent of how many more zeros were appended. The fork test is therefore identical at all these later forks. At forks elsewhere, repeating that same bit on the chain cannot change whether a side is full or has a positive once at least one copy is present.
3. It suffices to check lengths 0, 1, 2 independently on each chain. The short replay below verifies these trees directly by clade differences, including all nine pairs of truncated chain lengths. It also checks longer instances as controls.

This proves criticality for every $k \ge 5$. For widths three and four the census below supplies critical examples of sizes six and seven.

## A census through five columns

Use a set of distinct nonzero row words with **labelled** coordinates. The empty set here represents an observation of zero alone. Deleting a column can produce repeated or zero words, which may again be suppressed. The final column in this table also identifies column permutations. Every omitted size has zero row-minimal failures.

| Columns | Rows | Row-minimal failures | Critical | Critical up to both permutations |
|---:|---:|---:|---:|---:|
| 3 | 6 | 1 | 1 | 1 |
| 4 | 4 | 3 | 3 | 1 |
| 4 | 5 | 31 | 31 | 4 |
| 4 | 6 | 341 | 155 | 13 |
| 4 | 7 | 120 | 120 | 7 |
| 5 | 4 | 210 | 0 | 0 |
| 5 | 5 | 5,694 | 1,764 | 22 |
| 5 | 6 | 49,470 | 9,180 | 95 |
| 5 | 7 | 22,950 | 6,210 | 68 |
| 5 | 8 | 870 | 870 | 9 |

At width at most two the chain 00 → 10 → 11 → 01 already covers all observations. For larger widths considered here, take any incompatible instance and delete rows while retaining incompatibility. The largest row-minimal failure at its width gives the asserted upper bound. If columns may also be deleted, every negative instance through width five contains one of the 220 critical patterns. Conversely compatibility is hereditary under both operations. The 7 + 68 + 9 = 84 patterns with more than six rows are outside the row range of PR 537.

### First enumeration by events

The first program builds the complete Boolean table of compatibility. At width five it tests the entire universe of $2^{31}$ sets of nonzero words. Each event adds one edge from any previously seen word, either gaining a globally unused bit or losing an active bit whose loss is unspent. The state records the seen words and the spent losses. Their union of active coordinates determines all gains so far. There are at most $2k$ steps.

These transitions are exact. Subdivide simultaneous changes, then read parents before children. An edge producing an already seen word may be skipped. It cannot be a fresh gain, and any later edge from that word can use its earlier occurrence. Skipping such a loss leaves an extra option without invalidating the simulated continuation. Conversely every generated state comes from a tree, since a transition simply adds a child to an existing vertex. After all gains, record all subsets of observed words. To justify taking subsets, attach unchanged leaves at the selected vertices, prune unused branches, and realize any newly absent columns on the stem. The zero word is always available. A lookup of each one-row deletion and then each one-column projection tests minimality.

### Separate enumeration by trees

The audit starts with the empty set of nonzero words. It grows one row at a time, retaining representatives of the feasible families at each size. For every extension it canonicalizes the coordinate order anew and tests feasibility by the binary fork criterion. For a proposed fork with children X,Y, a column needs a full child if it meets the fork and either occurs outside it or meets both children. The recursion fixes the lowest indexed leaf on one side and considers every nonempty subset of the other leaves as the opposite side. Memoization uses the subset under the current fork, with the full observation list fixed.

Every feasible family and every row-minimal failure is reached, since each has a feasible predecessor and we try every extra word after relabelling that predecessor. The first empty feasible level ends the search. The audit recomputes each deletion directly, retaining repeated and zero rows after erasing a column. It reads no data from the event program. At width five both programs find 3,779,990 feasible families including the empty set, and give the same canonical critical catalogue.

### Replay

Save the three fenced source blocks under their indicated names. Use Python 3 with assertions enabled and a C++17 compiler supporting the GCC/Clang bit-count builtins. The largest packed table uses 256 MiB. Both computations are deterministic and use only integer operations. The catalogue lines give width, row count, orbit size under column permutations and the smallest decimal family mask in that orbit. Bit $r-1$ indicates nonzero row $r$, read with column A as the low bit. For example the width-four mask 1498 gives rows 2, 4, 5, 7, 8, 9 and 11.

```sh
python3 -I family.py
c++ -std=c++17 -O3 census.cpp -o census
c++ -std=c++17 -O3 audit.cpp -o audit
./census > events.txt
LC_ALL=C sort -k1,1n -k2,2n -k4,4n events.txt > catalogue.txt
./audit > trees.txt
cmp catalogue.txt trees.txt
wc -l catalogue.txt
```

Expected output is 220 lines with SHA-256 `e08f91e63ba14e040b422994c38ba6d5ee17c39387960624c30d3fc6f6285830` (LF line endings). Extra counts go to standard error. These computations support a research note for human review. The two implementations are cross-checks by the same author.

### family.py

```python
def family(t):
    # A, B, C, D occupy bits 0..3. Path edges start at bit 4.
    return [1, 2, 3, 5, 9, 15, 18] + [3 | (48 << i) for i in range(t)] + [7 | (16 << t)]

def verify(t, omit=None, erase=None, cut=None):
    labels = list("abcdefp") + list(range(t)) + ["q"]
    data = dict(zip(labels, family(t)))
    if omit is not None:
        del data[omit]
    if erase is not None:
        for key in data:
            data[key] &= ~(1 << erase)
    def comb(tree, leaves):
        for leaf in leaves:
            tree = (tree, leaf)
        return tree
    if cut is None:
        L = comb(("b","p"), range(t))
        R = comb(((("d","e"),"f"),"q"), reversed(range(t)))
        top = {
            "a": ("b", ("c", (R, "p"))),
            "b": ("a", ("c", (R, "p"))),
            "c": ("a", comb(L, "qdfe")),
            "d": ("a", comb(L, "qfec")),
            "e": ("a", (((L,"q"),("d","f")),"c")),
            "f": ("a", comb(L, "qdce")),
            0: ("a", ("b", ("c", (R,"p")))),
            1: ("a", comb(L, "qdfec")),
            2: ("a", ((L,"q"), ("c",(("d","e"),"f")))),
            3: ("a", ((((L,"q"),("d","f")),"c"),"e"))
        }[omit if omit is not None else erase]
    else:
        L = comb(("b","p"), range(cut))
        R = comb(((("d","e"),"f"),"q"), reversed(range(cut,t)))
        top = ("a", (L, ("c", R)))
    clades = []
    def visit(tree):
        if isinstance(tree, tuple):
            a, b = map(visit, tree)
            assert not a & b
            part = a | b
        else:
            part = {tree}
        clades.append(part)
        return part
    assert visit(top) == set(data)
    legal = {frozenset(g - l) for g in clades for l in clades+[set()] if l <= g}
    for i in range(5+t):
        support = frozenset(r for r in data if data[r] & (1<<i))
        assert support in legal, (t,omit,erase,cut,support)

for t in range(12):
    for name in "abcdef":
        verify(t,omit=name)
    for j in range(4):
        verify(t,erase=j)
    for j in range(t+1):
        verify(t,erase=4+j,cut=j)
print("All deletion templates passed for t = 0,...,11")
```

### census.cpp

```cpp
#include <algorithm>
#include <utility>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <unordered_set>
#include <vector>
using namespace std;
using U = uint32_t;
using V = uint64_t;
int low(U t) { return __builtin_ctz(t); }
int sizeOf(U t) { return __builtin_popcount(t); }
U bit(int i) { return U(1) << i; }

// Bit r-1 in a family indicates presence of nonzero row r.
struct Table {
    vector<V> bits;
    Table(int k) : bits(((V(1) << (bit(k)-1)) + 63) / 64) {}
    bool has(U x) const { return (bits[x/64] >> (x%64)) & 1; }
    void put(U x) { bits[x/64] |= V(1) << (x%64); }
};
Table build(int k) {
    Table yes(k);
    // Low half: labels including 0. High half: spent losses.
    unordered_set<V> states{1}, next;
    for (int depth=0; depth<=2*k; ++depth) {
        for (V v : states) {
            U seen=U(v), lost=U(v>>32), gained=0;
            for (U a=seen; a; a&=a-1) gained |= low(a);
            // All nonzero observation subsets of this event tree.
            if (gained == bit(k)-1) {
                U mask=seen>>1;
                for (U x=mask; x; x=(x-1)&mask) yes.put(x);
                yes.put(0);
            }
            // Add one edge below a vertex with row r.
            for (U a=seen; a; a&=a-1) {
                U r=low(a), choices=((bit(k)-1)^gained) | (r & ~lost);
                for (U y=choices; y; y&=y-1) {
                    U b=y & -y, dst=bit(r^b);
                    if (!(seen & dst))
                        next.insert(v | dst | (V(r&b)<<32));
                }
            }
        }
        states.swap(next);
        next.clear();
    }
    return yes;
}

// Delete bit j of every row. Zero rows and duplicate rows disappear.
U project(U x,int j) {
    U y=0;
    for (;x; x&=x-1) {
        U r=low(x)+1;
        U t=(r&(bit(j)-1)) | ((r>>(j+1))<<j);
        if (t) y |= bit(t-1);
    }
    return y;
}

vector<vector<U>> permutations(int k) {
    vector<vector<U>> maps;
    vector<int> p(k);
    iota(p.begin(),p.end(),0);
    do {
        vector<U> m;
        for (U r=1; r<bit(k); ++r) {
            U s=0;
            for (int i=0; i<k; ++i) if (r & bit(i)) s|=bit(p[i]);
            m.push_back(bit(s-1));
        }
        maps.push_back(m);
    } while(next_permutation(p.begin(),p.end()));
    return maps;
}
set<U> orbit(U x,const vector<vector<U>>& maps) {
    set<U> a;
    for (const auto& p:maps) {
        U y=0;
        for (U r=x;r;r&=r-1) y|=p[low(r)];
        a.insert(y);
    }
    return a;
}
int main() {
    Table prev=build(2);
    for(int k=3;k<=5;++k) {
        auto maps=permutations(k);
        Table yes=build(k);
        map<int,int> total, maxima, minimal, critical, orbits;
        U limit=bit(bit(k)-1);
        for (U x=0;x<limit;++x) {
            if (yes.has(x)) {
                ++total[sizeOf(x)];
                U y=(limit-1)^x;
                while(y && !yes.has(x|(y&-y))) y&=y-1;
                if (!y) ++maxima[sizeOf(x)];
                continue;
            }
            // Each single-row deletion must be feasible.
            U y=x;
            while(y && yes.has(x^(y&-y))) y&=y-1;
            if (y) continue;
            ++minimal[sizeOf(x)];
            bool ok=true;
            for(int j=0;j<k;++j) if (!prev.has(project(x,j))) ok=false;
            if (!ok) continue;
            ++critical[sizeOf(x)];
            auto a=orbit(x,maps);
            if (*a.begin()==x) {
                ++orbits[sizeOf(x)];
                cout<<k<<" "<<sizeOf(x)<<" "<<a.size()<<" "<<x<<"\n";
            }
        }
        cerr<<"k "<<k<<" : rows yes maximal_yes minimal_no critical orbits\n";
        for(int m=0;m<=2*k+1;m++) cerr<<m<<" "<<total[m]<<" "<<maxima[m]<<" "<<minimal[m]<<" "<<critical[m]<<" "<<orbits[m]<<"\n";
        prev=std::move(yes);
    }
}
```

### audit.cpp

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Family = uint64_t; // bit r for row r (one-based)
using Rows = vector<int>;
Rows unpack(Family f) {
    Rows rows;
    for(int r=1;r<=31;r++) if(f & (1ULL<<r)) rows.push_back(r);
    return rows;
}

struct Fork {
    // Subsets of the current row list, distinct from family masks.
    int full;
    vector<int> any, every, memo;
    explicit Fork(const Rows &rows) : full((1<<rows.size())-1),
        any(full+1), every(full+1,31), memo(full+1,-1) {
        for(int x=1;x<=full;x++) {
            int i=__builtin_ctz(x), y=x^(1<<i);
            any[x]=any[y]|rows[i];
            every[x]=every[y]&rows[i];
        }
    }
    bool solve(int x) {
        if (!(x&(x-1))) return true;
        if (memo[x]!=-1) return memo[x];
        // Keep the lowest leaf on side b to avoid swapping children.
        int rest=x&(x-1);
        for (int a=rest; a; a=(a-1)&rest) {
            int b=x^a;
            // Columns meeting this fork and extending outside or into both sides.
            int test=any[x] & (any[full^x] | (any[a]&any[b]));
            if ((test & ~(every[a]|every[b]))==0 && solve(a) && solve(b)) {
                memo[x]=1;
                return true;
            }
        }
        memo[x]=0;
        return false;
    }
    bool yes() { return solve(full); }
};
bool columnMinimal(const Rows& rows, int k) {
    for (int j=0;j<k;j++) {
        Rows erased=rows;
        for (int& r:erased) r &= ~(1<<j);
        if(!Fork(erased).yes()) return false;
    }
    return true;
}

int main() {
    for (int k=3;k<=5;k++) {
        vector<int> p(k);
        iota(p.begin(),p.end(),0);
        vector<vector<Family>> images;
        do {
            vector<Family> rowImages(1<<k);
            for (int x=1;x<(1<<k);x++) {
                int y=0;
                for (int i=0;i<k;i++) y=2*y+((x>>p[i])&1);
                rowImages[x]=1ULL<<y;
            }
            images.push_back(rowImages);
        } while(next_permutation(p.begin(),p.end()));
        auto image=[](const Rows& rows,const vector<Family>& a) {
            Family y=0;
            for(int r:rows) y|=a[r];
            return y;
        };
        // Keep only the previous level of feasible representatives.
        set<Family> good{0};
        for (int m=1;!good.empty();m++) {
            set<Family> candidates,next;
            for(Family x:good) for(int r=1;r<(1<<k);r++) {
                if(x & (1ULL<<r)) continue;
                Family y=x|(1ULL<<r);
                Rows rows=unpack(y);
                for (const auto& a:images) y=min(y,image(rows,a));
                candidates.insert(y);
            }
            int count=0, minimal=0, critical=0;
            for(Family x:candidates) {
                Rows rows=unpack(x);
                set<Family> orbit;
                for(const auto& a:images) orbit.insert(image(rows,a));
                assert(*orbit.begin()==x);
                if (Fork(rows).yes()) {
                    next.insert(x);
                    count+=orbit.size();
                    continue;
                }
                bool rowMinimal=true;
                for(int j=0;j<m;j++) {
                    Rows smaller=rows;
                    smaller.erase(smaller.begin()+j);
                    if(!Fork(smaller).yes()) { rowMinimal=false; break; }
                }
                if(!rowMinimal) continue;
                minimal+=orbit.size();
                if(!columnMinimal(rows,k)) continue;
                critical+=orbit.size();
                cout<<k<<" "<<m<<" "<<orbit.size()<<" "<<(x>>1)<<"\n";
            }
            // Columns, rows, feasible, row-minimal NO, critical.
            cerr<<k<<" "<<m<<" "<<count<<" "<<minimal<<" "<<critical<<"\n";
            good.swap(next);
        }
    }
}
```
