# Sparse AND-nets, periods and unary chains beyond the first binary example

Supplementary combinatorics for [this question](https://lefttosolve.com/biology/p/and-net-attractive-cycle-local-negative-cycle). The original implication already has a negative answer, with an example in [PR 56](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/56). [PR 318](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/318) studies minimal unrestricted dimension. [PR 1214](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1214), desk #15695, proposes exponentially long periods under maximum input and output degrees four. The sparse classification by @0thomas in [PR 1237](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1237), desk #15559, gives minimum dimension 16 under the two-input restriction, including the 16-binary-row case with arbitrary unary chains. Here I extend the classification, period and counting results. The computations below are stand-alone. They use the starting convention and mandatory-arc idea of #15559.

## Results

Use finite Boolean maps whose rows are conjunctions of at most two distinct literals with distinct underlying variables. A local graph at a Boolean state has an arc for a nonzero one-bit finite difference. The sign is positive for an unnegated input and negative for a negated input. An attractive cycle is a simple cycle of single-coordinate updates with exactly one bit disagreeing with its row at every visited state.

Require no negative directed cycle in any local graph. First suppose every coordinate moves on an attractive cycle. Call a row with two inputs binary. Write $b$ for the number of binary rows, $r$ for the number of unary rows, $N=b+r$. Counts up to isomorphism identify coordinate permutations, preserving arc signs. A flip of coordinates is used internally in the enumeration and does not define isomorphism here.

**Period and coalescence theorem.** If $b\le18$ then necessarily $b=16,17$ or $18$. Every moving variable rises once and falls once on the cycle. The least period is $2N$. In particular any longer period under the input bound requires at least 19 binary rows after freezing constant coordinates. Existence of a longer period in this class is left open.

There is also a reset property. Write down the unique update at each step of the orbit starting at any specified phase. From an arbitrary initial state attempt those updates in order twice, skipping any update already satisfied. All states finish at the specified phase. Thus $4N$ attempts suffice and the cycle is the only terminal strongly connected component. Even the undelayed cores need more than one traversal for this reset test.

**Core and counting theorem.** In the all-moving binary case $r=0$ the following are counts of signed graph isomorphism classes. The final three columns split by maximum output degree.

| $b$ | All | Trivial group | Group of order 2 | Group of order 4 | Degree 3 | Degree 4 | Degree 5 |
|---:|---:|---:|---:|---:|---:|---:|---:|
|16|1|0|0|1|1|0|0|
|17|11|11|0|0|9|2|0|
|18|317|304|13|0|199|115|3|

Let $F_b(z)=\sum_{r\ge0}c_{b,r}z^r$ count all-moving signed isomorphism classes with $b$ binary rows and $r$ unary rows. For $x=2z$ and $y=2z^2$ the two new series are
$
F_{17}(z)=\frac{11}{(1-x)^{17}}+\frac{10x}{(1-x)^{18}},
$
$
F_{18}(z)=\frac{621}{2(1-x)^{18}}+\frac{568x}{(1-x)^{19}}+
\frac{262x^2}{(1-x)^{20}}+\frac{13}{2(1-y)^9}+\frac{6y}{(1-y)^{10}}.
$
For labelled networks, omit the terms involving $y$ and multiply the coefficient of $z^r$ by $(b+r)!$. The unlabelled totals at $r=0,1,2$ are respectively $11,394,7452$ for $b=17$ and $317,12314,256727$ for $b=18$, with commas separating the three counts in each list.

For the period assertion only, coordinates constant along an orbit may be frozen first. Substitute their values, remove them, and simplify the rows. On moving coordinates neither constant value is possible for a row. The local graphs of the simplified map occur as induced subgraphs, and the moving cycle retains its length. In that more general setting $b,N$ refer to the simplified map.

## Why unary contraction suffices

There are no self-inputs in an all-moving instance. A positive one prevents rises. A negative one is a local negative loop by satisfying any other literal. If $w$ copies or inverts $v$, temporarily complement $w$ if needed so that it copies $v$, changing downstream signs accordingly. This is conjugation by a bit flip. It preserves all cycle signs, changing signs at the two incident arcs, and keeps these rows within the allowed form.

When $v$ flips, the copy was equal and now has to flip immediately afterwards. These are all changes of $w$. No other row can read both $v$ and $w$. Opposite requirements would be incompatible except when the copy must flip, so that other row could never cause a rise. Equal requirements would give a second unstable bit when $v$ leaves the required value. Thus deleting $w$ and replacing it by $v$ preserves every binary row as binary. Every local cycle of the shortened map lifts with the same sign by taking $w=v$ and, when necessary, replacing an arc by its two-step path through the copy. Keep just the synchronized orbit states. Projection is injective there and collapses each two-step update to the flip of $v$. All remaining steps are unchanged. This also rules out creating a self-input.

A moving bit cannot have two unary children. A closed loop of unary rows would contract to a self-loop, which is impossible. Repeated contraction therefore leaves a binary core, with one chain of unary children, possibly empty, after each core vertex. In the original graph a compulsory transition from core $i$ to core $j$ (successive letters in the reduced event word) must feed the row of $j$ from the terminal vertex of $i$'s chain. Only its last flip makes $j$ unstable. Each expanded traversal replaces a core flip by the root update and outward propagation along the whole chain.

## A first-rise search of all moving cycles on at most 18 coordinates

Here are details of the finite search, including why unsuccessful branches may be dropped.

Let $v_t$ be the cyclic sequence of flipped variables of a simple attractive orbit. The smallest positive gap $d$ between repeated occurrences of one variable is at least two. Consecutive labels $j,i$ require an arc $j\to i$ active at the transition. Its sign is the product of the directions of the two flips. Some marker $[v_t=v_{t+d}]$ is one. They cannot all be one. Indeed in that case a block of $d$ different labels would repeat, and its directed cycle has negative sign because the next occurrence of its first bit flips in the opposite direction. Every other moving literal guarding one of those arcs changes value between two successive uses, so none can occur. This would be an everywhere local unary negative cycle.

Start at a lexicographically maximal rotation of the marker list and rename labels by first appearance. The initial events are $0,1,\ldots,d-1,0$. The preceding label lies outside this list by minimality of $d$ and the zero immediately before the first marker. In particular $d$ is less than the number of moving variables. To prune marker prefixes the program retains a lag for which the suffix so far agrees with the prefix. A larger next suffix marker would violate maximality. On a smaller one start a new comparison at the end. It is sufficient that this test never rejects a maximal rotation.

Conjugate by the orbit state just before event zero, making that state zero. In these coordinates every row is an equality test on one or two input bits, possibly negated at its output. The relative row at vertex zero is NOR on $d-1$ and some as yet unseen predecessor. It is one at the all-zero vector and zero at the neighbor with only that predecessor set. Its first return to zero is caused by $d-1$. Both inputs are therefore required, and both incident arcs are negative. This gives exactly the first-row mask used in the search.

Every later new label $i$ appears first as a rise. Record its predecessor $p$ and the state $y$ just before that rise. For any candidate second input $k$, write $P=[z_p=y_p]$ and $E=[z_k=y_k]$ for the current relative state $z$. The row must have one of the two forms
$$
P\land E,\qquad P\lor\neg E.
$$
Indeed switching $p$ alone brought the output from zero to one, fixing the side requirement as $y_k$ and leaving only the output polarity undetermined. A unary row is $P$ and uses a dummy always-matched side in the first mask. The program stores the available $k$ separately for each form in two machine words. On creating a row, test against every earlier state where its output had to be zero. For the first form each earlier state with $P=1$ needs a differing $k$. For the second every earlier state needs $P=0$ and an agreeing $k$.

At each step, partition each known row's candidates into those making it stay or flip. If two must flip the prefix fails. If just one must flip it is the only choice. Otherwise try each possible flip and also the next new label, if available. Enforce the initial gap pattern, exclude recently used labels, and disallow repeated states except return to zero. The depth limit in the listing aborts the entire computation on overflow. No result relies on truncating a branch. As in #15559, an incomplete prefix is allowed to use guards from the full budget, including labels as yet unseen. The later independent fit uses precisely the labels that actually occur.

### Mandatory arcs and guard conflicts

An input arc is active exactly when the other literal holds. The primary predecessor $p$ is always a forced arc with fixed sign. Its possible guards are the two masks' union with values taken from $y$. A dummy side demands nothing. If the domain consists of a single binary row, also add the compulsory side arc guarded by the primary value in that form. Enumerate directed simple cycles of compulsory arcs from their least label. Except for vertex zero, a primary arc comes from a smaller label, so a different minimum must receive a compulsory side arc from a larger label.

On a negative cycle, inconsistent guard requirements must be possible. If the union of all possible guards has no conflict, reject. If there is only one possible conflict variable and just one row can demand one of the two values, that row must demand that guard value, so restrict its domain. A conflict between two fixed guards already blocks the cycle. More than one possible conflict stops this particular pruning test, leaving the prefix for later checking. A snapshot before restriction is a relaxation, so reusing it for that pass is safe. The only required direction here is that a realizable prefix survives.

### A second row fit and signed graph classification

Rotate each closed word in all ways with relabeling to a canonical word. The Python fit is independent of the prefix domains. It computes the full time trace of each relative bit by accumulating parity of its earlier occurrences. The desired output pattern is that trace with its event positions toggled. Try each pair of distinct other inputs and all four literal signs, matching the pattern or its complement. The latter choice means the corresponding origin bit is one. Exhaustively combine row options with a smallest-domain order. An already chosen negative cycle with jointly satisfiable guards cannot be repaired by assigning other rows. This gives the pruning test in this second fit.

Translate literal signs back by complementing each input according to its origin. Minimize over rotations giving the canonical word. A separate signed-graph isomorphism check forgets the marked word. It refines colors using the multiset of signed outgoing and incoming neighbor colors. Within equal signatures it backtracks all color-compatible permutations checking each arc as soon as both endpoints have images. The check verifies distinctness of the listed cores and computes their full groups.

## Counting unary extensions

Fix a core and its orbit. Assign each outgoing edge from $i$ a depth in $\{0,\ldots,r_i\}$ on the length-$r_i$ chain rooted at $i$. Depth zero means the root. All compulsory transitions use depth $r_i$. Choose the $r_i$ unary input signs freely and adjust each downstream literal so that on synchronized states the induced rule is the required core rule.

These choices always give the expanded attractive orbit before local signs are checked. Indeed during the expansion of one root flip no other root changes. A row reading that root on a noncompulsory arc has unchanged output at the two ends of the expansion, so its other literal blocks both possible input values throughout. A compulsory successor sees the change only at the end. Thus exactly the next prescribed update is enabled. Each core variable rises once per traversal in our tables, so an earlier return would give a shorter deterministic loop repeated an integral number of times and contradict that rise count.

To check signs, normalize the unary signs to copies by coordinate complementation along the chains. A simple directed cycle in the extension projects to a simple directed cycle of the same sign in the core. The reason is that entering a unary chain is possible only from its root, and leaving goes directly to another root. Conversely any core cycle has one lift using its selected depths. A static negative cycle is inactive at every Boolean state if and only if some two of its guard literals require opposite values at **the same depth** of the same chain. This equivalence uses all assignments, including ones inconsistent with the copy rules. Each negative cycle therefore imposes a disjunction of depth equalities. The conjunction of these conditions is exact.

For each root, partition the outgoing noncompulsory arcs together with a distinguished terminal symbol by equal depths. Only the resulting partition matters. If a source has $p_i$ nonterminal classes, the number of assignments of distinct depths to those classes is $(r_i)_{p_i}$, the falling factorial. For example a single available tap yields $r_i+1$ choices including the terminal. The program first fixes terminal requirements imposed by single equalities, then enumerates the remaining partitions in order of first occurrence.

For a core with automorphism group of size $g$, use Burnside on this extension data. An automorphism of order $k$ has only cycles of length $k$ on roots, as the program checks directly. For an invariant family of partitions choose one root per group-element cycle. Depths, lengths and unary signs on this representative force the choices throughout that cycle, with no stabilizer remaining at that root. Its generating series in the total number of added vertices is
$$
\sum_{a\ge0}(a)_{p_i}(2z^k)^a
=\frac{p_i!\,(2z^k)^{p_i}}{(1-2z^k)^{p_i+1}}.
$$
Every graph isomorphism descends to a signed isomorphism of the contracted cores. Conversely an automorphism preserving ordered chain data lifts uniquely. The program sums the numerator factors $\prod p_i!$ grouped by $b,g,k,p=\sum p_i$ over representatives. A row $(b,g,k,p,V)$ contributes
$$
\frac{V}{g}\frac{(2z^k)^p}{(1-2z^k)^{b/k+p}}
$$
to the generating function for unlabelled extensions of all cores of order $b$. For labelled networks retain just identity terms ($k=1$) and multiply the coefficient of $z^r$ by $(b+r)!$. This follows by orbit-stabilizer because an automorphism of a decorated graph is the stabilizer of the decoration inside the core group.

## Independent sign checks and reset schedules

The direct script uses a bit for each of the $2^b$ possible core states. It evaluates the actual row conjunctions, takes literal finite differences on every coordinate, and computes a signed Warshall closure separately in parallel on those states. A negative diagonal bit would be a local negative closed walk and thus contain a negative cycle. The script also matches the required sole enabled updates and checks that the resulting orbit states are distinct. Reverse breadth-first expansion uses actual single-bit updates and computes the maximum shortest asynchronous distance to the orbit.

For the reset test an attempted update at a stable coordinate does nothing. A whole block updates a root, then its chain from the root out. After this block every copy of that root is aligned with its new value. Before its first block, allow arbitrary initial values at each distinct tap used by a queried row. Equal taps must read equal values. The script enumerates these initial values in parallel for each cyclic starting position of the core word and each admissible partition. At an update, the inputs are the current root values if those roots have had a block, otherwise the specified initial taps. Once every updated value table is constant and every root has had a block, the whole expanded state is independent of its starting state. This criterion applies to all chain lengths and signs, since complementing a unary coordinate conjugates each attempted update. Determinism carries equality through subsequent attempts.

The maximum numbers of complete blocks required over every pattern and starting root are $48,54,71$ for $b=16,17,18$. In every case this is at most $4b-1$. Two expanded traversals from an arbitrary position contain at least $4b-1$ whole consecutive blocks, since only an initial suffix and a final prefix of the same block may be incomplete. The initial suffix leads to some state covered by the all-state test. The complete blocks merge all states and a final prefix preserves equality. Starting at the chosen orbit phase itself returns there, which identifies the common endpoint. Every terminal component must therefore contain that phase. The minimum coalescence times of the undelayed cores, also over all starting roots, exceed $2b$ even when the initial tap symbols are just root values. The table in the reset test gives a lower bound on these core minima by including the pattern with only terminals.

## Reproduction and checks

The C++17 executable is a one-thread enumeration. The remaining programs use Python 3.12 standard library only. Save the five listings under their indicated filenames. The final listing imports two of the earlier listings. Run in a clean directory. No data download or solver is needed.

The argument 1 in the trace command keeps unary possibilities while generating the prefixes, reproducing the 16-coordinate baseline. The independent fit needs only binary cores because of the preceding contraction proof.

```sh
c++ -O3 -std=c++17 trace.cpp -o trace
./trace 18 1 > traces.txt 2> trace.log
python3 -B -I fit.py traces.txt > cores.jsonl
python3 -B -I count.py cores.jsonl
python3 -B -I direct.py cores.jsonl
python3 -B tapsim.py cores.jsonl
```

The last command uses only local trusted copies of count.py and direct.py. The output of fit.py stores a canonical event word and the list of signed cores on that word. Each input is a zero-based label followed by one for a positive input or zero for a negated input. A full one-thread trace run on the author's shared machine took about 643 seconds. This is a supplemental classification with a C++ enumeration, independent of the original yes/no computation. It makes no new claim under the certified counterexample contract.

| Dimension budget | Recursive visits | Closed words | Rotation classes |
|---:|---:|---:|---:|
|16|3,691,801|14|8|
|17|26,295,326|289|169|
|18|200,368,248|4,352|2,560|

For the smaller budgets replace 18 by 16 or 17. At 18 the deepest visit has a prefix of 47 events or fewer, far below the abort guard. The independent full-word fit gives the following results. The two 40-event classes illustrate why a surviving prefix search alone is insufficient.

| Moving labels | Word length | Rotation classes | Binary assignments | Orbits after rotation |
|---:|---:|---:|---:|---:|
|16|32|8|1|1|
|17|34|161|11|11|
|18|36|2,389|344|317|
|18|40|2|0|0|

The signed isomorphism check gives the table at the start. The extension totals for the two new dimensions, in the order $(b,g,k,p,V)$, are

    17 1 1 0 11
    17 1 1 1 10
    18 1 1 0 304
    18 1 1 1 556
    18 1 1 2 255
    18 2 1 0 13
    18 2 1 1 24
    18 2 1 2 14
    18 2 2 0 13
    18 2 2 1 12

Every direct state-space check returns full reachability. The maximum shortest distance to the orbit is 8 for the 16-bit core and all 11 of the 17-bit cores. At 18 bits it is 8 for 121 cores and 9 for 196. The reset output shows, for each $b$, the number of good partitions over the core representatives, the smallest and largest of their best rotation times and the overall worst rotation time, in blocks.

    16 1 41 41 48
    17 21 35 43 54
    18 1144 37 47 71

The SHA-256 checksums for the 18-coordinate run with LF line endings are

    a0534084e625b2852afa9e4c550510e1313553a362895ffcc9bed2d83d319ef1  traces.txt
    2a2c914449248ff3c412358f3bb4277b322f41b22b1a4696cc911cbf766eb5e2  cores.jsonl

The results are finite computations and a mathematical extension to unary chains. They have not been checked in Lean.

### trace.cpp

```cpp
// Independent relative-coordinate trace generator.
// The shortest-gap marker and obligatory-arc conflict filters follow
// @0thomas' classification in desk #15559, integrated in PR #1237.
// The two masks below use the predecessor at the first rise of each variable.
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using Bits=unsigned;
constexpr int Max=30, Depth=4096;
int n,d;
inline Bits bit(int i){return 1u<<i;}
inline int first(Bits x){return __builtin_ctz(x);}
struct Domain{Bits a,b;}; // uncomplemented, complemented
struct Arc{int parent;bool neg;Bits hi,lo;};
struct Node{Arc arc[2];int count;bool fixed;};
struct Bind{int p;Bits at;}; // first predecessor and state on first rise
struct Step{int i;Bits hi,lo;};
Node graph[Max];Bind binders[Max];
Bits full,mask,states[Depth];unsigned char word[Depth],markers[Depth];
bool allowUnary;int deepest=0;
unsigned long long calls,closed;
vector<bool> seen;
Step path[Max+2];Domain* filterDomain;
inline bool reduce(int length,Bits c){
 int plus=-1,minus=-1;
 for(int u=0;u<length;++u){
  if(path[u].hi&c)plus=(plus==-1?path[u].i:-2);
  if(path[u].lo&c)minus=(minus==-1?path[u].i:-2);
 }
 for(int pass=0;pass<2;pass++){
  int j=pass?minus:plus;
  if(j<0)continue;
  auto& dom=filterDomain[j];
  int p=binders[j].p;
  if(bit(p)!=c){dom.a&=c;dom.b&=c;}
  else{
   bool e=bool(binders[j].at&c);
   if(e==bool(pass))dom.a=0;else dom.b=0;
  }
  if(!(dom.a|dom.b))return true;
 }
 return false;
}
bool walk(int root,int v,Bits used,bool odd,Bits hi,Bits lo,Bits fixedhi,Bits fixedlo,int len){
 const auto& a=graph[v];
 for(int i=0;i<a.count;i++){
  auto e=a.arc[i];
  int w=e.parent;
  if(w<root)continue;
  if(a.fixed&&((fixedlo&e.hi)||(fixedhi&e.lo)))continue;
  Bits H=hi|e.hi,L=lo|e.lo,conflict=H&L;
  if(conflict&(conflict-1))continue;
  path[len]={v,e.hi,e.lo};
  if(w==root){
   if(odd!=e.neg&&(!conflict||reduce(len+1,conflict)))return true;
  }else if(!(used&bit(w))){
   if(walk(root,w,used|bit(w),odd^e.neg,H,L,
          a.fixed?(fixedhi|e.hi):fixedhi,a.fixed?(fixedlo|e.lo):fixedlo,len+1))return true;
  }
 }
 return false;
}
bool reject(int m,Domain g[]){
 filterDomain=g;
 Bits roots=1;
 for(int i=0;i<m;i++){
  auto& a=graph[i];
  auto [p,y]=binders[i];
  auto [A,B]=g[i];
  Bits w=A|B;
  a.arc[0]={p,!(y&bit(p)),w&y,w&(~y)&full};
  a.fixed=!(w&(w-1))&&!(A&B);
  a.count=1;
  if(a.fixed&&(w&full)){
   int j=first(w);bool neg=bool(w&y)==bool(B);
   bool pin=bool(y&bit(p))!=bool(B);
   a.arc[1]={j,neg,pin?bit(p):0,pin?0:bit(p)};
   a.count=2;
   // All primary arcs except the first point from a smaller label to a larger one.
   if(j>i)roots|=bit(i);
  }
 }
 for(int i=m;i<n;i++)graph[i].count=0;
 // A cycle has a smallest label. Its incoming arc must start at a larger one.
 while(roots){
  int i=first(roots);roots&=roots-1;
  if(walk(i,i,bit(i),false,0,0,0,0,0))return true;
 }
 return false;
}
void visit(int t,int m,Bits z,Bits recent,int lag,Domain g[]){
 ++calls;
 if(t>=Depth-1){fprintf(stderr,"Depth overflow\n");exit(51);}
 deepest=max(deepest,t);
 states[t]=z;
 Domain stay[Max],child[Max];
 int force=-1;Bits choices=0;
 for(int i=0;i<m;i++){
  auto [p,y]=binders[i];
  Bits eq=~(z^y);
  bool high=eq&bit(p),old=z&bit(i);
  Bits a=high?eq:0,b=high?mask:~eq;
  if(!old){a=~a;b=~b;}
  stay[i]={g[i].a&a,g[i].b&b};
  if(!(stay[i].a|stay[i].b)){
   if(force!=-1)return;
   force=i;
  }
  if((g[i].a^stay[i].a)|(g[i].b^stay[i].b))choices|=bit(i);
 }
 if(t<d){if(force!=-1)return;choices=bit(m);}
 else if(t==d){if(force>0)return;choices=1;}
 else{
  if(force!=-1)choices=bit(force);
  else if(m<n)choices|=bit(m);
  choices&=~recent;
 }
 for(;choices;choices&=choices-1){
  int i=first(choices);
  int lag2=lag;
  if(t>d){
   bool marker=word[t-d]==i,prev=markers[t-d-lag];
   if(marker&&!prev)continue;
   if(!marker&&prev)lag2=t-d+1;
  }
  Bits next=z^bit(i);
  if(next&&seen[next])continue;
  copy(stay,stay+m,child);
  if(i==m){
   if(!i){
    binders[0]={d-1,0};
    child[0]={full&~(bit(d)-1),0};
   }else{
    int p=word[t-1];binders[i]={p,z};
    Bits a=mask&~(bit(i)|bit(p)),b=a&full;
    for(int k=0;k<t;k++){
     Bits diff=states[k]^z;
     if(diff&bit(p))b&=~diff;
     else{a&=diff;b=0;}
    }
    child[i]={a,b};
   }
  }else child[i]={g[i].a^stay[i].a,g[i].b^stay[i].b};
  if(!(child[i].a|child[i].b))continue;
  int mm=m+(i==m);
  if(t>=d&&reject(mm,child))continue;
  word[t]=i;
  if(!next){
   ++closed;
   printf("%d %d %d",d,mm,t+1);for(int j=0;j<=t;j++)printf(" %d",word[j]);puts("");
  }else{
   seen[next]=true;
   if(t>=d)markers[t-d]=word[t-d]==i;
   Bits r=recent|bit(i);
   if(t>=d-1)r&=~bit(word[t-d+1]);
   visit(t+1,mm,next,r,lag2,child);
   seen[next]=false;
  }
 }
}
int main(int argc,char**argv){
 if(argc<2)return 2;
 n=atoi(argv[1]);if(n<3||n>=Max)return 3;
 allowUnary=argc>2?atoi(argv[2]):1;
 full=bit(n)-1;mask=full|(allowUnary?bit(n):0);
 seen.resize(bit(n));
 Domain empty[Max]={};
 int lo=argc>3?atoi(argv[3]):2,hi=argc>4?atoi(argv[4]):n-1;
 auto start=chrono::steady_clock::now();
 unsigned long long sum=0,num=0;
 for(d=lo;d<=hi;d++){
  calls=closed=deepest=0;
  visit(0,0,0,0,1,empty);
  sum+=calls;num+=closed;fflush(stdout);
  fprintf(stderr,"n=%d gap=%d prefixes=%llu closures=%llu depth=%d time=%.3f\n",n,d,calls,closed,deepest,chrono::duration<double>(chrono::steady_clock::now()-start).count());
 }
 fprintf(stderr,"TOTAL n=%d gaps=%d..%d prefixes=%llu closures=%llu\n",n,lo,hi,sum,num);
}
```

### fit.py

```python
"""Refit binary equations to complete traces. No reuse of incremental first-rise domains."""
import itertools as it,collections,sys,time,json
def digits(w):
    rename={}
    return tuple(rename.setdefault(z,len(rename)) for z in w)
def shifts(w):
    for i in range(len(w)): yield w[i:]+w[:i]
def canonical(w):return min(map(digits,shifts(w)))
def rows(w):
    n=1+max(w)
    state=[0]*n
    events=[0]*n
    for i,t in enumerate(w):events[t]|=1<<i
    for j in range(n):
        v=events[j]<<1
        x=v;r=0
        while x:
            u=x&-x;r^=-u;x-=u
        state[j]=r
    allbits=(1<<len(w))-1
    assert all(0<=x<=allbits for x in state)
    options=[]
    for j in range(n):
        want=state[j]^events[j];opts=[]
        for a,b in it.combinations([v for v in range(n) if v!=j],2):
            for x,y in it.product(range(2),repeat=2):
                g=(state[a] if x else allbits^state[a])&(state[b] if y else allbits^state[b])
                if g==want or g==allbits^want:
                    c=int(g!=want)
                    opts.append((a,b,x,y,c))
        options.append(opts)
    return options
def arc(row):
    a,b,x,y,c=row
    return ((a,x==c,y<<b,(1-y)<<b),(b,y==c,x<<a,(1-x)<<a))
def no_bad(arr,r):
    def walk(i,vis,par,pos,neg):
        for j,s,h,l in arr[i]:
            if h&neg or l&pos:continue
            if j==r:
                if s!=par:return False
            elif arr[j] and not vis>>j&1 and not walk(j,vis|1<<j,par^s,pos|h,neg|l):return False
        return True
    return walk(r,1<<r,0,0,0)
def solutions(w,opts):
    n=len(opts)
    adj=[None]*n;cur=[None]*n
    # Recompute filtered domains against the current partial graph.
    def rec(left):
        if not left:
            yield tuple(cur);return
        best=None;filtered={}
        for r,dom in left.items():
            ok=[]
            for row in dom:
                adj[r]=arc(row)
                if no_bad(adj,r):ok.append(row)
            adj[r]=None
            if not ok:return
            filtered[r]=ok
            if best is None or len(ok)<len(filtered[best]):best=r
        for row in filtered.pop(best):
            adj[best]=arc(row);cur[best]=row
            yield from rec(filtered)
        adj[best]=None;cur[best]=None
    yield from rec(dict(enumerate(opts)))
def physical(rule):
    origin=[r[-1] for r in rule]
    return tuple(tuple(sorted((a,int(x^origin[a])) for a,x in [(i,u),(j,v)])) for i,j,u,v,_ in rule)
def reprpair(w,rule):
    net=physical(rule)
    def enc(v):
        names=list(dict.fromkeys(v));pi={i:j for j,i in enumerate(names)}
        return tuple(tuple(sorted((pi[a],x) for a,x in net[i])) for i in names)
    return min(enc(v) for v in shifts(w) if digits(v)==w)
def record(W):
    words=collections.Counter(canonical(w) for w in W)
    passes=collections.Counter()
    for k,w in enumerate(sorted(words)):
        opts=rows(w)
        if not all(opts):continue
        n=len(opts);passes[n,len(w),'words']+=1
        sols=list(solutions(w,opts)); reps=set(reprpair(w,r) for r in sols)
        passes[n,len(w),'rows']+=len(sols)
        passes[n,len(w),'orbits']+=len(reps)
        if reps:
            yield w,sorted(reps)
    print('classes',len(words),'passing counters',sorted(passes.items()),file=sys.stderr,flush=True)
if __name__=='__main__':
    W=[tuple(map(int,s.split()[3:])) for s in open(sys.argv[1])]
    for w,sols in record(W):
        print(json.dumps([w,sols],separators=(',',':')),flush=True)
```

### count.py

```python
"""Signed isomorphism, dependence on unary tap locations and fixed counts."""
import collections,itertools,json,math,sys
def signed_cycles(net):
 out=[[] for _ in net]
 for i,row in enumerate(net):
  for a in range(2):
   src,positive=row[a]
   guard,req=row[1-a]
   out[src].append((i,positive,guard,req))
 def go(start,seen,current,neg,conditions):
  for v,p,g,q in out[current]:
   if v<start:continue
   nxt=conditions+[(g,q,v)]
   if v==start:
    if neg==p:yield nxt
   elif not seen>>v&1:yield from go(start,seen|1<<v,v,neg^(1-p),nxt)
 for i in range(len(net)):yield from go(i,1<<i,i,0,[])
def restrictions(w,net):
 mandatory=set(zip(w,w[1:]+w[:1]))
 edges={(a,j) for j,row in enumerate(net) for a,b in row}
 assert mandatory<=edges
 opt=sorted(edges-mandatory)
 constraints=set()
 for cond in signed_cycles(net):
  terms=set()
  for (g,x,v),(h,y,u) in itertools.combinations(cond,2):
   if g==h and x!=y:
    a=(g,v) if (g,v) in opt else None
    b=(g,u) if (g,u) in opt else None
    terms.add((a,b))
  assert terms
  if (None,None) not in terms:constraints.add(frozenset(terms))
 return opt,constraints
def reindex(net,pi):
    out=[None]*len(net)
    for v,row in enumerate(net):
        out[pi[v]]=tuple(sorted((pi[j],s) for j,s in row))
    return tuple(out)
def fingerprint(net):
    col=[0]*len(net)
    for _ in range(len(net)):
        label=[(col[j],tuple(sorted((col[v],x) for v,x in row)),tuple(sorted((col[i],x) for i,other in enumerate(net) for v,x in other if v==j))) for j,row in enumerate(net)]
        col=[sorted(set(label)).index(u) for u in label]
    return tuple(sorted(label)),col
def maps(left,right,A,B):
    n=len(left); permutation=[-1]*n
    def rec(i,seen):
        if i==n:
            yield tuple(permutation)
            return
        for j in range(n):
            if seen>>j&1 or A[i]!=B[j]:continue
            permutation[i]=j
            if all(all((permutation[x],s) in right[permutation[h]] for x,s in left[h] if x<=i) for h in range(i+1)):
                yield from rec(i+1,seen|1<<j)
    yield from rec(0,0)
def good_patterns(w,net):
    optional,clauses=restrictions(w,net)
    must={q for c in clauses if len(c)==1 for t in c if None in t for q in t if q}
    opt=sorted(set(optional)-must)
    counts=[0]*len(net);choice={None:0}
    def rec(i):
        if i==len(opt):
            if all(any(choice.get(a,0)==choice.get(b,0) for a,b in C) for C in clauses):
                yield choice.copy(),tuple(counts)
            return
        v=opt[i];j=v[0]
        old=counts[j]
        for pos in range(old+2):
            choice[v]=pos
            counts[j]=max(old,pos)
            yield from rec(i+1)
        counts[j]=old
    yield from rec(0)
def invariant(pi,choice):
    def rot(edge):
        return None if edge is None else (pi[edge[0]],pi[edge[1]])
    return all((choice[a]==choice[b])==(choice[rot(a)]==choice[rot(b)]) for a in choice for b in choice
               if not a or not b or a[0]==b[0])
def analyse(file):
    index=collections.defaultdict(list)
    totals=collections.Counter()
    acc=collections.Counter()
    for line in open(file):
        w,nets=json.loads(line)
        for raw in nets:
            net=tuple(tuple(tuple(p) for p in row) for row in raw)
            n=len(net);assert len(w)==2*n
            key,col=fingerprint(net)
            for other,ocol in index[key]:
                assert next(maps(net,other,col,ocol),None) is None
            index[key].append((net,col))
            group=list(maps(net,net,col,col))
            size=len(group); assert size>0
            degrees=collections.Counter(i for row in net for i,s in row)
            totals[n,size,max(degrees.values())]+=1
            good=list(good_patterns(w,net));assert good
            for pi in group:
                assert [pi[i] for i in w] in [w[j:]+w[:j] for j in range(len(w))]
                seen=set();reps=[];cycles=set()
                for i in range(n):
                    if i in seen:continue
                    reps.append(i)
                    j=i;k=0
                    while j not in seen:seen.add(j);j=pi[j];k+=1
                    cycles.add(k)
                assert len(cycles)==1
                k=next(iter(cycles))
                for choice,counts in good:
                    if not invariant(pi,choice):continue
                    total=sum(counts[j] for j in reps)
                    factor=math.prod(math.factorial(counts[j]) for j in reps)
                    acc[n,size,k,total]+=factor
    print('Core counts by n, group order, max output degree')
    for k,v in sorted(totals.items()):print(*k,v)
    print('Extension terms by n, group order, order of element, sum of nonterminal classes')
    for k,v in sorted(acc.items()):print(*k,v)
if __name__=='__main__':analyse(sys.argv[1])
```

### direct.py

```python
"""All-state direct Boolean verification by bit-parallel finite differences."""
import collections,functools,json,sys
@functools.lru_cache(None)
def masks(n):
    allstates=(1<<(1<<n))-1
    ones=[(allstates//((1<<(1<<j))+1))<<(1<<j) for j in range(n)]
    return allstates,ones
def direct(w,net,local=True):
    n=len(net)
    full,ones=masks(n)
    def flip(mask,j):
        e=1<<j
        return (mask&ones[j])>>e | ((mask<<e)&ones[j])
    output=[];unstable=[]; signs=[[[0,0] for _ in net] for _ in net]
    for j,row in enumerate(net):
        g=full
        for inp,b in row:g&=ones[inp] if b else full^ones[inp]
        output.append(g);unstable.append(g^ones[j])
        if local:
            for k in range(n):
                h=g^flip(g,k);opposite=g^ones[k]
                signs[k][j]=[h&~opposite,h&opposite]
    if local:
        for k in range(n):
            into=[(j,*signs[j][k]) for j in range(n) if any(signs[j][k])]
            out=[(j,*signs[k][j]) for j in range(n) if any(signs[k][j])]
            for u,a,b in into:
                for v,c,d in out:
                    signs[u][v][0]|=a&c | b&d
                    signs[u][v][1]|=a&d | b&c
        assert not any(signs[j][j][1] for j in range(n))
    mask=0
    for i in w:
        if not mask>>i&1:
            mask|=1<<i
    assert mask==(1<<n)-1
    # Find starting states realizing every specified sole update in exact order.
    possible=full
    for i in reversed(w):
        possible=flip(possible,i)
        for j,h in enumerate(unstable):
            possible &= h if i==j else ~h
    assert possible.bit_count()==1
    start=(possible&-possible).bit_length()-1
    z=start;reach=0
    for i in w:
        assert not (reach>>z&1)
        reach|=1<<z;z^=1<<i
    assert z==start
    step=0
    while reach!=full:
        more=reach
        for j,u in enumerate(unstable):more |= u&flip(reach,j)
        if more==reach:return ('partial',reach.bit_count(),step)
        reach=more;step+=1
    return ('all',1<<n,step)
if __name__=='__main__':
 stats=collections.Counter()
 for line in open(sys.argv[1]):
    w,nets=json.loads(line)
    for net in nets:
        stats[direct(w,net,local=len(sys.argv)<3)]+=1
 print(sorted(stats.items()))
```

### tapsim.py

```python
"""Coalescence on every allowed tap partition, from each cyclic starting block."""
from direct import masks
from count import good_patterns
import sys,json,collections
def sync(net,w,choice):
    n=len(net);times=[]
    for r in range(len(w)):
        seq=w[r:]+w[:r]
        gaps=set();seen=set()
        for j in seq:
            for i,x in net[j]:
                if i not in seen:gaps.add((i,choice.get((i,j),0)))
            seen.add(j)
        m=len(gaps)
        assert m<=22
        full,init=masks(m)
        initial=dict(zip(sorted(gaps),init));A=[None]*n
        for step,j in enumerate(seq*4,1):
            val=full
            for i,x in net[j]:
                a=A[i] if A[i] is not None else initial[(i,choice.get((i,j),0))]
                val &= a if x else full^a
            A[j]=val
            if all(z==0 or z==full for z in A):
                times.append(step);break
        else:times.append(len(w)*4+1)
    return times
if __name__=='__main__':
    c=collections.Counter()
    for l in open(sys.argv[1]):
        w,nets=json.loads(l)
        for net in nets:
            for choice,counts in good_patterns(w,net):
                t=sync(net,w,choice)
                c[len(net),min(t),max(t)]+=1
    for n in sorted(set(q[0] for q in c)):
        rows=[q for q in c if q[0]==n]
        print(n,sum(c[q] for q in rows),min(q[1] for q in rows),max(q[1] for q in rows),max(q[2] for q in rows))
```
