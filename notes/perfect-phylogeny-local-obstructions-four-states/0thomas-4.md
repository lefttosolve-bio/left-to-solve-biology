# An alternate eight-leaf check and the grid classification

**Companion note for review.** 0thomas with OpenAI Codex (gpt-6), December 2026.

This checks the finite input E of the accompanying four-state proof by a different algorithm. It also gives a computer-assisted derivation of the classification proposed by [Lane Watkins, revision 6, Part B](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1). All characters are complete. An obstruction is a minimally incompatible family under column deletion. State names are independent in each column.

**Claim.** Every five-column obstruction on at most four states per column is the six-taxon grid with positive row multiplicities, up to permutations of taxa, columns and state names. The grid appears in §8 of the accompanying proof. In particular every column uses all four states.

The classification uses two small C++17 programs. Neither is required by the Python certificate. The first uses a parsimony score in place of state hulls. Its enumeration of minimal failures starts with the empty transversal and adds one constraint at a time. The second runs over patterns of singleton states. No file input or third-party library is needed. Use a compiler supporting the GNU integer bit operations and keep assertions enabled.

## 1. At most eight taxa

Pad smaller inputs with copies of existing rows. This preserves feasibility in both directions for every subfamily. In the first program generate partitions of eight taxa by introducing colours in order of first occurrence. Generate all unrooted binary trees by successive insertion on every edge starting from a three-leaf star. Removing the last leaf and suppressing its neighbour reverses this uniquely. This gives 2,795 columns and 10,395 labelled trees.

**Tree test.** Subdivide the edge of taxon zero and root there. Compute the minimum number of state changes. At each subtree keep the minimum and the set of root states achieving it. At a leaf this is zero and its prescribed colour. With a fixed parent colour a child's contribution, including the edge, is the minimum if that colour is in its set and one more otherwise. This follows by using a minimizing child colour and observing that any nonminimum costs at least one more. Thus the parent combines the two child scores by addition, keeping the intersection if nonempty, or adding one and keeping the union if disjoint. A state extension with $d$ changes has $d+1$ monochromatic components. Consequently the minimum equals the observed arity minus one exactly for a display. Subdividing the edge does not change the minimum.

**All obstructions.** Choose any column as pivot. Every obstruction has a reference tree displaying its other columns and rejecting the pivot. Use one reference tree for each unlabelled shape by minimizing a sorted parenthesis expression over all internal roots. Equal expressions induce a shape isomorphism by matching child expressions. Relabelling the entire input lets us use the chosen representative. There are four shapes. For each, consider all 2,550 rejected labelled pivots and all 245 displayed companions without quotienting by automorphisms.

For every tree displaying a pivot make a row of all companions it rejects. We need an inclusion-minimal set of companions hitting every such row. This is equivalent to an obstruction with the designated pivot since the reference tree witnesses deletion of the pivot. As usual, equal rows and supersets of other rows can be dropped without changing the set of hitting sets.

The minimal transversals of the empty collection consist just of the empty set. When inserting another row retain transversals that meet it. For each that misses, try adding each entry of the new row individually. Check minimality by deleting each old member in turn. This rule is exhaustive since any minimal new transversal contains an old minimal one, and can require at most one further member. The added member is uniquely determined as the sole hit on the new row. The count below sums over reference shapes and labelled pivots and distinguishes labelled sets of companions. It is not a count up to isomorphism.

| Columns including pivot | Outputs |
|---:|---:|
| 2 | 707,908 |
| 3 | 4,767,404 |
| 4 | 2,760,956 |
| 5 | 1,382 |
| 6 or more | 0 |

For each size-five output verify all arities and identify equal rows. Check all permutations of the six remaining rows until the sorted lists of paired states match the grid. In the row order $A_1,A_2,A_3,B_1,B_2,B_3$, read a subset as the sum of its leaf bits starting at bit zero. The list is $(3,24),(3,48),(6,24),(6,48),(9,36)$. The four reference shapes contribute 464, 362, 292 and 264 grid matches. This verifies E and the claimed classification on at most eight taxa.

## 2. Passing from a small restriction to the full input

Suppose a five-column obstruction has any incompatible restriction to at most eight rows. It is still column-minimal on that restriction, so the first check identifies the grid. Keep one of each grid row. Any additional row type would give a seven-row obstruction with seven distinct rows, excluded by the same check. Thus this case already has the desired form.

Otherwise take a row-minimal incompatible restriction. All proper subfamilies remain compatible. The singleton coverage argument in §2 of the accompanying proof applies. To recall it, if $y$ were never singleton, the graph on the other taxa linking equal values different from the one at $y$ would be connected by row minimality. It would disconnect on removing any column, by considering the two branches beyond the neighbour of $y$ in a displaying tree. Contracting the cliques of any one column of arity $r$ leaves $r-1+|D|-1$ vertices where $D$ is the class of $y$. Its spanning tree must use the four remaining colours. Hence $|D|\ge7-r\ge3$. Deleting a leaf of an original spanning tree would preserve connectivity and the nonsingleton condition, a contradiction.

No column can have fewer than two nonsingleton states. Thus each supplies at most two singleton occurrences, giving at most ten taxa in all. We need only nine and ten. All five columns have arity four by the arity lemma in §2 of the accompanying proof, which uses E but does not use this classification. For completeness, if there were an exceptional obstruction with a deficient column, minimize its rows and then total arity. By E and coverage it would have exactly nine taxa. There is only one possible deficiency, two blocks and a single private gap. At least one of the two ways to place this gap is globally unblocked since two blockers and the pivot alone would otherwise fail. The private-gap gluing of §2 makes that placement possible in every deletion retaining the column. Merging accordingly preserves failure and all proper tests, reducing arity.

## 3. The last three patterns

A gap set lists the taxa in singleton states of a column. Write sets as binary masks and number taxa from zero. The only possibilities up to permutations are

| Taxa | Gap sets in the five columns | Reason |
|---:|---|---|
| 9 | 3, 5, 24, 96, 384 | Five pairs with one repeated taxon |
| 9 | 1, 6, 24, 96, 384 | One singleton and four disjoint pairs |
| 10 | 3, 12, 48, 192, 768 | Five disjoint pairs |

Indeed nine or ten singleton occurrences are necessary and at most ten are possible. Enumerate partitions on the remaining leaves with every class of size at least two, using two blocks when there are two gaps and three blocks when there is one. Reduce only the first column by permutations fixing its gaps pointwise and preserving the multiset of the other gap sets. Any accompanying permutation of those other four columns is allowed since they range over all possibilities.

**Exact decision test.** In a display grow the nonsingleton state hulls of one column to cover the tree, allowing gaps to be absorbed. Contract the resulting connected regions to a tree on blocks. Two blocks give one split with the two gaps assigned arbitrarily. Three blocks give a path, thus the two splits isolating its end blocks after the single gap is assigned. Try all four or nine options respectively. Conversely such splits separate every pair of original block hulls. Restoring singleton leaves poses no additional constraint.

A family of full splits has a common tree if and only if every pair has at least one of the four side intersections empty. Necessity follows by cutting two edges. For sufficiency orient all splits away from a fixed taxon. The chosen sides are disjoint or nested. Include all singleton leaves and the entire set and attach each smaller set to its smallest strict superset. This realizes every split.

Precompute which options can coexist for each pair of columns and choose an option per column by backtracking. The program discards incompatible pairs and incompatible proper prefixes. A full tuple is counted only after these filters. If it fails, retest each deletion using the original options. Omitting the last column was already tested on the prefix.

| Taxa and pattern | First-column representatives | Full tests | Incompatible | Minimal |
|---|---:|---:|---:|---:|
| 9, repeated taxon | 7 | 1,124,137 | 298,151 | 0 |
| 9, one single gap | 10 | 654,367 | 226,719 | 0 |
| 10, five pairs | 7 | 6,385,636 | 1,083,519 | 0 |

The same search on the five gap sets of the known six-taxon grid gives 102 full tests, 56 failures and two minimal failures. This control is sensitive to propagating exclusions incorrectly between deletions. In the grid the four placements of the end-pair column are blocked by four different companions. A placement excluded by a companion may be needed when that companion is omitted.

This excludes all remaining row-minimal exceptions. Conversely the grid is minimal by the direct displays and incompatibility argument in §8 of the main proof, and repeated rows preserve every compatibility test. This completes the proposed classification.

## 4. Reproduction

Save each listing below by its heading. Compile and run them separately.

```sh
g++ -std=c++17 -O3 eight_second.cpp -o eight_second
./eight_second
g++ -std=c++17 -O3 grid_large.cpp -o grid_large
./grid_large
```

### eight_second.cpp

SHA-256 `abbd76a717c560366fb2513efa9f38fbf130311015fb4340a5e66808295a1596`

```cpp
// Second finite check for the four-state argument. C++17, with assertions.
// All labelled pivots, one reference per *uncoloured* tree shape.
// The display test uses parsimony. The obstruction test uses incremental
// minimal transversals, with no minimum-pivot restriction or symmetries
// among companions. No external files or libraries are required.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Enable assertions for this check
#endif
using namespace std;
constexpr int N=8, M=2795, R=245;
using Word=array<int,N>;
using Edge=pair<int,int>;
using Tree=vector<Edge>;
using Children=array<Edge,N-1>;
using Mask=bitset<R>;

vector<Word> words;
vector<int> arity;
vector<Children> orders;
map<string,int> representatives;
vector<bitset<M>> shown;

void generate(Word w,int pos=0,int used=0){
    if(pos==N){
        words.push_back(w);
        arity.push_back(used);
        return;
    }
    for(int col=0;col<4 && col<=used;col++){
        w[pos]=1<<col;
        generate(w,pos+1,max(used,col+1));
    }
}

// Insert leaves successively into each edge. To evaluate the parsimony
// score, temporarily subdivide the edge incident with leaf zero.
void build(const Tree &edges,int next=3){
    if(next<N){
        for(int i=0;i<int(edges.size());i++){
            Tree e=edges;
            auto [u,v]=e[i];
            int t=N+next-2;
            e[i]={u,t};
            e.push_back({t,v});
            e.push_back({next,t});
            build(e,next+1);
        }
        return;
    }
    array<vector<int>,2*N-2> nbr;
    for(auto [u,v]:edges){
        nbr[u].push_back(v);
        nbr[v].push_back(u);
    }
    // A minimum over root choices gives a key for the unrooted shape.
    auto name=[&](auto &self,int v,int parent)->string{
        vector<string> sub;
        for(int u:nbr[v]) if(u!=parent) sub.push_back(self(self,u,v));
        sort(sub.begin(),sub.end());
        return accumulate(sub.begin(),sub.end(),string("("))+")";
    };
    string key="Z";
    for(int u=N;u<2*N-2;u++)key=min(key,name(name,u,-1));
    representatives.emplace(key,orders.size());
    Children order{};
    int index=0;
    auto visit=[&](auto &self,int v,int parent)->int{
        if(v<N)return v;
        vector<int> child;
        for(int u:nbr[v]) if(u!=parent)child.push_back(self(self,u,v));
        assert(child.size()==2);
        order[index]={child[0],child[1]};
        return N+index++;
    };
    int last=visit(visit,nbr[0].at(0),0);
    assert(index==N-2);
    order[index]={0,last};
    orders.push_back(order);
}

// Fitch's recurrence: each nonempty intersection keeps the current score,
// an empty one costs one change and replaces the set by its union.
int length(const Children &order,const Word &word){
    int state[2*N-1];
    copy(word.begin(),word.end(),state);
    int score=0, at=N;
    for(auto [p,q]:order){
        int a=state[p],b=state[q];
        int c=a&b;
        if(!c)++score;
        state[at++]=c?c:(a|b);
    }
    return score;
}

bool subset(const Mask &a,const Mask &b){return (a & ~b).none();}
vector<Mask> small_rows(vector<Mask>& rows){
    sort(rows.begin(),rows.end(),[](const Mask&x,const Mask&y){
        return x.count()<y.count();
    });
    vector<Mask> result;
    for(const Mask &r:rows){
        bool skip=false;
        for(const Mask &earlier:result)
            if(subset(earlier,r)){skip=true;break;}
        if(!skip) result.push_back(r);
    }
    return result;
}

// Start from the empty transversal. On adding a row, keep each transversal
// meeting it. Otherwise try adjoining each of its entries. Test minimality
// directly by deletion of each old entry (the new one is necessary).
vector<Mask> transversals(const vector<Mask>& rows){
    vector<Mask> old(1);
    for(int j=0;j<int(rows.size());j++){
        vector<Mask> now;
        for(const auto &a:old){
            if((a&rows[j]).any()){now.push_back(a);continue;}
            for(int i=0;i<R;i++)if(rows[j][i]){
                Mask b=a;
                b.set(i);
                bool minimal=true;
                for(int u=0;u<R;u++)if(a[u]){
                    b.reset(u);
                    bool missed=false;
                    for(int t=0;t<j;t++)
                        if((b&rows[t]).none()){missed=true;break;}
                    b.set(u);
                    if(!missed){minimal=false;break;}
                }
                if(minimal) now.push_back(b);
            }
        }
        old.swap(now);
    }
    return old;
}


// Test identification with the six-taxon grid after removing duplicates.
// A two-element state is represented by its two leaf bits.
bool grid(const vector<int> &family){
    vector<int> unique;
    for(int x=0;x<N;x++){
        bool duplicate=false;
        for(int y:unique){
            bool agree=true;
            for(int c:family)if(words[c][x]!=words[c][y])agree=false;
            duplicate |= agree;
        }
        if(!duplicate)unique.push_back(x);
    }
    if(unique.size()!=6)return false;
    vector<Edge> required={{3,24},{3,48},{6,24},{6,48},{9,36}};
    do{
        vector<Edge> found;
        for(int c:family){
            array<int,4> blocks{};
            for(int j=0;j<6;j++){
                int colour=words[c][unique[j]];
                for(int s=0;s<4;s++)if((1<<s)==colour)blocks[s]|=1<<j;
            }
            vector<int> pairs;
            for(int b:blocks)if(b&(b-1))pairs.push_back(b);
            if(pairs.size()!=2)return false;
            found.push_back(minmax(pairs[0],pairs[1]));
        }
        sort(found.begin(),found.end());
        if(found==required)return true;
    }while(next_permutation(unique.begin(),unique.end()));
    return false;
}

int main(){
    generate({});
    build({{0,N},{1,N},{2,N}});
    assert(words.size()==M && orders.size()==10395 && representatives.size()==4);
    vector<vector<int>> displaying(M);
    shown.resize(orders.size());
    for(int t=0;t<int(orders.size());t++){
        for(int c=0;c<M;c++){
            int score=length(orders[t],words[c]);
            assert(score>=arity[c]-1);
            if(score==arity[c]-1){
                displaying[c].push_back(t);
                shown[t].set(c);
            }
        }
        assert(shown[t].count()==R);
    }
    long long cases=0,counts[6]={};
    for(auto [name,ref]:representatives){
        vector<int> companion;
        for(int c=0;c<M;c++)if(shown[ref][c])companion.push_back(c);
        vector<Mask> rejected(shown.size());
        for(int t=0;t<int(shown.size());t++)
            for(int j=0;j<R;j++)rejected[t][j]=!shown[t][companion[j]];
        long long start=counts[5];
        for(int p=0;p<M;p++)if(!shown[ref][p]){
            ++cases;
            assert(!displaying[p].empty());
            vector<Mask> rows;
            for(int t:displaying[p])rows.push_back(rejected[t]);
            auto minrows=small_rows(rows);
            assert(!minrows.empty() && minrows.front().any());
            auto family=transversals(minrows);
            for(const Mask &set:family){
                int size=1+int(set.count());
                assert(size>=2 && size<=5);
                counts[size]++;
                if(size==5){
                    assert(arity[p]==4);
                    vector<int> chosen{p};
                    for(int j=0;j<R;j++) if(set[j]){
                        assert(arity[companion[j]]==4);
                        chosen.push_back(companion[j]);
                    }
                    assert(grid(chosen));
                }
            }
        }
        cout<<"Shape "<<name<<"  five-column cases "<<counts[5]-start<<endl;
    }
    assert(cases==10200 && counts[5]==1382);
    assert(counts[2]==707908 && counts[3]==4767404 && counts[4]==2760956);
    cout<<"Reference pairs "<<cases<<endl;
    for(int j=2;j<=5;j++)cout<<"Size "<<j<<"  "<<counts[j]<<endl;
}
```

### grid_large.cpp

SHA-256 `ae468a13dd87773df7ab0d7d340f4f15d08991328e6018ddb51d153ed244d29b`

```cpp
// Five-column four-state obstructions on nine or ten taxa with gap coverage.
// Exhaust all gap patterns and all remaining partitions. C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Enable assertions for this check
#endif
using namespace std;
using Blocks=vector<int>;
using Options=vector<Blocks>;
using Arc=array<int,9>;
using Pattern=array<int,5>;
int full;
vector<Options> options;
vector<vector<Arc>> allowed;
array<vector<int>,5> domain;
Pattern tuple_id;
long long visits[6], no_display, obstruct;

// Assign every gap to a block and choose a tree on the resulting two or
// three blocks. Store one side of each of the one or two required splits.
Options complete(const Blocks &b,int gaps){
    Options o;
    if(b.size()==2){
        for(int x=gaps;;x=(x-1)&gaps){
            o.push_back({x|b[0]});
            if(!x)break;
        }
    }else{
        assert(b.size()==3 && __builtin_popcount(gaps)==1);
        for(int dest=0;dest<3;dest++){
            Blocks r=b;r[dest]|=gaps;
            for(int center=0;center<3;center++)
                o.push_back({r[(center+1)%3], r[(center+2)%3]});
        }
    }
    return o;
}

bool together(const Blocks &a,const Blocks &b){
    for(int u:a) for(int v:b)
        if((u&v) && (u&~v) && (v&~u) && (full&~u&~v))return false;
    return true;
}

void generate(vector<Blocks> &out,Blocks &b,int left,int limit){
    if(!left){
        if(int(b.size())==limit && all_of(b.begin(),b.end(),
                [](int s){return bool(s&(s-1));}))out.push_back(b);
        return;
    }
    int t=left&-left;
    for(int i=0;i<int(b.size());i++){
        b[i]|=t;generate(out,b,left^t,limit);b[i]^=t;
    }
    if(int(b.size())<limit){
        b.push_back(t);generate(out,b,left^t,limit);b.pop_back();
    }
}

using Perm=vector<int>;
int apply_perm(int s,const Perm &p){
    int r=0;
    for(;s;s&=s-1)r |= 1<<p[__builtin_ctz(s)];
    return r;
}

// Fix the first gap set and permute the last four as a set. No reduction
// of the later partitions is needed. A permutation need only act on the
// taxa outside the first gap set.
vector<Perm> symmetries(int n,Pattern gap){
    vector<Perm> ans;
    sort(gap.begin()+1,gap.end());
    Perm perm(n);iota(perm.begin(),perm.end(),0);
    vector<int> free;
    for(int j=0;j<n;j++)if(!(gap[0]>>j&1))free.push_back(j);
    auto src=free;
    do{
        for(int j=0;j<int(src.size());j++) perm[src[j]]=free[j];
        Pattern im=gap;
        for(int j=1;j<5;j++)im[j]=apply_perm(gap[j],perm);
        sort(im.begin()+1,im.end());
        if(im==gap)ans.push_back(perm);
    }while(next_permutation(free.begin(),free.end()));
    return ans;
}

bool canonical(Blocks b,const vector<Perm> &group){
    sort(b.begin(),b.end());
    for(const Perm &p:group){
        Blocks r=b;
        for(auto &s:r)s=apply_perm(s,p);
        sort(r.begin(),r.end());
        if(r<b)return false;
    }
    return true;
}

// The bit set at i contains all options still allowed for column i.
// The zero in an initial mask denotes an omitted column.
bool compatible(Pattern masks){
    int j=0;
    while(j<5 && !masks[j]) j++;
    if(j==5)return true;
    int x=tuple_id[j], avail=masks[j];
    masks[j]=0;
    for(int a=avail;a;a&=a-1){
        int u=__builtin_ctz(a);
        Pattern rest=masks;
        bool ok=true;
        for(int h=j+1;h<5;h++) if(rest[h]){
            rest[h]&=allowed[x][tuple_id[h]][u];
            if(!rest[h]){ok=false;break;}
        }
        if(ok && compatible(rest))return true;
    }
    return false;
}

void visit(int at,Pattern masks){
    ++visits[at];
    if(at==5){
        if(compatible(masks))return;
        ++no_display;
        // Deleting the last column was already tested on the prefix.
        for(int h=0;h<4;h++){
            Pattern kept=masks;kept[h]=0;
            if(!compatible(kept))return;
        }
        ++obstruct;

        return;
    }
    for(int c:domain[at]){
        Pattern next=masks;
        tuple_id[at]=c;
        next[at]=(1<<options[c].size())-1;
        bool ok=true;
        // A failing pair cannot be part of a minimal five-column
        // obstruction. Never retain this pruning in a deletion test.
        for(int j=0;j<at;j++){
            const Arc &row=allowed[tuple_id[j]][c];
            if(all_of(row.begin(),row.end(),[](int m){return !m;})){
                ok=false;break;
            }
        }
        if(ok && (at==4 || compatible(next)))visit(at+1,next);
    }
}

void solve(int n,Pattern gap){
    full=(1<<n)-1;
    auto group=symmetries(n,gap);
    options.clear();
    cout<<"n "<<n<<" group "<<group.size()<<" domains";
    for(int j=0;j<5;j++){
        domain[j].clear();
        Blocks b;
        vector<Blocks> ways;
        generate(ways,b,full^gap[j],4-__builtin_popcount(gap[j]));
        for(auto &way:ways)if(j || canonical(way,group)){
            domain[j].push_back(int(options.size()));
            options.push_back(complete(way,gap[j]));
        }
        cout<<" "<<domain[j].size();
    }
    cout<<endl;
    int m=options.size();
    allowed.assign(m,vector<Arc>(m));
    for(int x=0;x<m;x++)for(int y=x+1;y<m;y++)
        for(int j=0;j<int(options[x].size());j++)
            for(int k=0;k<int(options[y].size());k++)
                if(together(options[x][j],options[y][k]))
                    allowed[x][y][j]|=1<<k;
    fill(visits,visits+6,0);
    no_display=obstruct=0;
    visit(0,{});
    cout<<"Prefixes and final tests";
    for(auto count:visits)cout<<" "<<count;
    cout<<"  incompatible "<<no_display<<"  minimal "<<obstruct<<endl;
    assert(no_display>0 && (n==6 ? obstruct>0 : obstruct==0));
}

int main(){
    // Control with the gap sets of the known lower-bound grid.
    solve(6,{18,36,12,33,9});
    solve(9,{3,5,24,96,384});
    solve(9,{1,6,24,96,384});
    solve(10,{3,12,48,192,768});
}
```
