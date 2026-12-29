# Tanglegram crossing bounds at 17, 19, 20 and 21 leaves

Let γ(n) be the maximum tanglegram crossing number among rooted binary tanglegrams on n leaves. This note proves the following intervals. None is an exact value.

| Leaves | Verified lower | Verified upper |
|---|---:|---:|
| 17 | 51 | 55 |
| 19 | 67 | 71 |
| 20 | 78 | 80 |
| 21 | 83 | 89 |

Contributor: [@t-choudhury](https://github.com/t-choudhury). AI assistance was used in discovery, proof development, checking and writing. The explicit 17- and 20-leaf witnesses reproduce [ttoino’s #119](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/119) and [jaykobdetar’s #52](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/52), respectively. The 19-leaf witness grafts one leaf to the 18-leaf example of [chambersmason in #95](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/95). The 21-leaf witness adds one leaf to #52’s 20-leaf example and takes one rooted nearest-neighbour interchange. [Theopavlove’s #114](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/114) independently supplies a 79-crossing witness at 21 leaves.

## Upper bounds

The signed-agreement setup is from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). A crossing number k corresponds to maximised signed agreement C(n,2)−2k. To prove the upper endpoints, exclude agreement at most 24, 27, 28, and 30, respectively. The calculation uses the determinant, weighted-common-cherry and exact-column arguments of [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128) and [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), but does not assume their numerical conclusions.

In the first independent screen for each direction, a child split with total red and blue weights r and b has absolute determinant mass at least r+b−gcd(r,b). This follows by summing the split inequalities g_left+g_right−g_parent over the other tree; each leaf contributes its original weight. Common sibling pairs are contracted to weight two and contribute one separately. If either side of a split consists only of weight-two leaves, it contributes a factor of two to a divisor d of every determinant coefficient. With z independent unit entries from opposite exclusive cherries optimised instead of randomised, the column contributes at least z+d·w(ceil((r+b−gcd(r,b)−z)/d)); w(k) is the expected absolute sum of k fair signs. This is the convex-chord bound for replacing a coefficient by independent equal-size signs. Exclusive cherry rows each have just one unit entry and use light endpoints, so z=0 when d>1. Minimise the sum over common-cherry masks and exclusive-row assignments. Allowing endpoint reuse across columns only relaxes the problem, so both directional scores remain rigorous necessary conditions.

The compiled shape sieve passes exactly 14, 6, 12 and 122 pairs with zero common cherries, and just 21 ordinary pairs with one common cherry, all at n=21. No pair survives with more common cherries at these cutoffs. For the zero-common cases, the second sieve computes the exact least determinant mass for a colour split on the actual opposite shape, by distributing the red and blue totals recursively among its children. It leaves 8, 3, 3 and 9 pairs. The final sieve computes the exact attainable absolute coefficient multisets within each column, recording how many unit entries come from optimisable opposite cherry rows. This makes its expectation exact within the independently relaxed column. All zero-common pairs fail. For n=21’s one-common case, all possible common-mask contractions yield 366 coloured pairings. The same exact column sieve, with leaf weights one and two, excludes every coloured pairing. No state-count guard triggered. No leaf-matching enumeration is needed for these upper bounds.

## Lower bounds and replay

The attached four labelled tree pairs are checked in both orientations by a full exact signed-matrix Gray-code enumeration. For each left sign pattern, the right signs are chosen optimally per column. Complementing all left signs leaves the absolute column sums unchanged, so one sign may be fixed. The calculation also checks the published eight-leaf control of 9. Both new witnesses were first found with a faster solver and then verified without that solver’s reductions.

Extract the files below into a new directory and run `bash run.sh`, using Python 3.12 and a C++20 compiler. The running script compares expected shape, pair, zero-guard and witness totals. It ran network-isolated. This is a human-review analysis note, not a claim of hosted-checker acceptance.

```python
import pathlib, re
text = pathlib.Path("note.md").read_text()
for name, body in re.findall(r"<!-- source: ([a-z0-9_.-]+) -->\n```[^\n]*\n(.*?)\n```", text, re.S):
    pathlib.Path(name).write_text(body + "\n")
```

<!-- source: run.sh -->
```bash
#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
${CXX:-g++} -O3 -std=c++20 grouped-fast.cc -o grouped-fast
pids=""
for spec in '17 24 14 8' '19 27 6 3' '20 28 12 3' '21 30 122 9'; do
 (
  set -- $spec; n=$1; cut=$2; pairs=$3; residual=$4
  ./grouped-fast "$n" "$cut" >"compiled-$n.log"
  python3 -I coupled-s0-fast.py "$n" "$cut" >"coupled$n.log"
  python3 -I column-exact.py "$n" "$cut" >"column-exact$n.log"
  grep -Fx "$n $cut $pairs $residual" "coupled$n.log"
  grep -Fx 'retained 0' "column-exact$n.log"
 ) &
 pids="$pids $!"
done
for p in $pids; do wait "$p";done
grep -Fx 'pairs [14, 0, 0, 0, 0, 0, 0, 0, 0]' compiled-17.log
grep -Fx 'pairs [6, 0, 0, 0, 0, 0, 0, 0, 0, 0]' compiled-19.log
grep -Fx 'pairs [12, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]' compiled-20.log
grep -Fx 'scope 24 24631 5848' compiled-17.log
grep -Fx 'scope 27 127912 18916' compiled-19.log
grep -Fx 'scope 28 293547 24658' compiled-20.log
grep -Fx 'scope 30 676157 66264' compiled-21.log
grep -Fx 'pairs [122, 21, 0, 0, 0, 0, 0, 0, 0, 0, 0]' compiled-21.log
python3 -I column-exact-s1-fast.py 21 30 >s1-21-pairs 2>s1-21-summary
grep -Fx 'summary 21 30 21 366 0 0' s1-21-summary
test ! -s s1-21-pairs
python3 -I verify-witnesses.py >witnesses.log
diff -u <(printf '%s\n' '17 51 51' '19 67 67' '20 78 78' '21 83 83') witnesses.log
cat witnesses.log
```

<!-- source: grouped-fast.cc -->
```cpp
#include<bits/stdc++.h>
using namespace std;
using I=long long;
constexpr int M=24,K=12;
const I inf=I(1)<<55;
int N; I D;
array<I,M+1> W{};
using Shapes=vector<pair<string,I>>;
array<Shapes,M+1> S;
struct Node{int r,b;unsigned rm,bm;};
struct Desc{
 const string &s; int i=0,C=0;vector<Node>T;
 pair<int,unsigned> rec(){
  char ch=s[i++];if(ch=='x')return {1,0};
  assert(ch=='(');
  auto [r,rm]=rec();auto [b,bm]=rec();assert(s[i++]==')');
  if(r==1&&b==1)return{2,1U<<C++};
  T.push_back({r,b,rm,bm});return{r+b,rm|bm};
 }
};
using Row=array<I,K+1>;using Grid=array<Row,K+1>;
Grid solve(const string&s,unsigned& C,int cap){
 Desc d{s};auto [n,m]=d.rec();
 assert(n==N&&m==(1U<<d.C)-1&&d.i==(int)s.size());
 C=d.C;Grid out;for(auto&t:out)t.fill(inf);
 for(unsigned mask=0;mask<=m;mask++){
  const int common=popcount(mask),kmax=N/2-common;
  Row f;f.fill(inf);f[0]=0;
  for(auto [r,b,rm,bm]:d.T){
   const int rl=r-2*popcount(rm&mask),bl=b-2*popcount(bm&mask);
   const int cap0=min(rl,bl),c=r+b-gcd(r,b),unit=(rl==0?2:1)*(bl==0?2:1);
   Row t;t.fill(inf);
   for(int z=0;z<=min(cap0,kmax);z++){
    I q=z*D+unit*W[(c-z+unit-1)/unit];
    for(int j=z;j<=kmax;j++)t[j]=min(t[j],f[j-z]+q);
   }
   f=t;
  }
  for(int j=0;j<=kmax;j++)out[common][j]=min(out[common][j],f[j]+C*D);
 }
 return out;
}
int main(int argc,char**argv){
 assert(argc>=3);N=stoi(argv[1]);assert(2<=N&&N<=M);D=I(1)<<N;
 map<int,I> dist{{0,1}};
 for(int k=0;k<=N;k++){
  for(auto [s,c]:dist)W[k]+=abs(s)*c*(I(1)<<(N-k));
  map<int,I> nx;for(auto [s,c]:dist){nx[s+1]+=c;nx[s-1]+=c;}dist.swap(nx);
 }
 S[1]={{"x",0}};
 for(int n=2;n<=N;n++)for(int a=1;a<=n/2;a++){
  int b=n-a;I w=W[n-gcd(a,b)];
  for(size_t i=0;i<S[a].size();i++)
   for(size_t j=a==b?i:0;j<S[b].size();j++)
    S[n].push_back({"("+S[a][i].first+S[b][j].first+")",S[a][i].second+S[b][j].second+w});
 }
 for(int ac=2;ac<argc;ac++){
  const int cap=stoi(argv[ac]);
  array<vector<Grid>,K+1> G;
  unsigned count=0;
  for(const auto&[s,v]:S[N])if(v<=D*cap){
   unsigned C;auto grid=solve(s,C,cap);G[C].push_back(move(grid));++count;
  }
  cout<<"scope "<<cap<<" "<<S[N].size()<<" "<<count<<endl;
  array<I,K+1> minv,pairs{};minv.fill(inf);
  for(int L=0;L<=N/2;L++)for(int R=L;R<=N/2;R++){
   if(G[L].empty()||G[R].empty())continue;
   for(int j=0;j<=L;j++){
    I a=inf,b=inf,c=0,d=0;
    for(auto& t:G[L]){I v=t[j][R-j];a=min(a,v);c+=v<=cap*D;}
    for(auto& t:G[R]){I v=t[j][L-j];b=min(b,v);d+=v<=cap*D;}
    minv[j]=min(minv[j],max(a,b));pairs[j]+=(L==R?c*(c+1)/2:c*d);
   }
  }
  cout<<"minimum/256 [";
  for(int j=0;j<=N/2;j++){if(j)cout<<", ";if(minv[j]>=inf)cout<<"None";else cout<<minv[j]/(D/256);}
  cout<<"]\npairs [";
  for(int j=0;j<=N/2;j++){if(j)cout<<", ";cout<<pairs[j];}
  cout<<"]"<<endl;
 }
}
```

<!-- source: grouped.py -->
```python
from itertools import combinations_with_replacement,product
from math import gcd
import sys
N=int(sys.argv.pop(1)); D=1<<N; W=[]
dist={0:1}
for k in range(N+1):
 W.append(sum(abs(s)*c for s,c in dist.items())<<(N-k))
 more={}
 for s,v in dist.items():
  more[s-1]=more.get(s-1,0)+v
  more[s+1]=more.get(s+1,0)+v
 dist=more
S=[{}, {"x":0}]
for n in range(2,N+1):
 a={}
 for r in range(1,n//2+1):
  b=n-r
  P=combinations_with_replacement(S[r],2) if r==b else product(S[r],S[b])
  for l,t in P:a["("+l+t+")"]=S[r][l]+S[b][t]+W[n-gcd(r,b)]
 S.append(a)
def tree(s):
 c=iter(s);j=0
 def rec():
  nonlocal j
  ch=next(c)
  if ch=='x':return (1,0,())
  assert ch=='('
  ls,lc,le=rec();rs,rc,re=rec()
  assert next(c)==')'
  if ls==rs==1:
   k=j;j+=1
   return 2,1<<k,()
  return ls+rs,lc|rc,le+re+((ls,rs,lc,rc),)
 n,m,a=rec();assert n==N and next(c,None) is None and m==(1<<j)-1
 return j,a
def score(s):
 C,T=tree(s)
 K=N//2;INF=10**20
 best=[[INF]*(K+1) for _ in range(C+1)]
 for mask in range(1<<C):
  now=[0]+[INF]*K
  for r,b,rm,bm in T:
   cap=min(r-2*(rm&mask).bit_count(),b-2*(bm&mask).bit_count())
   m=r+b-gcd(r,b)
   d=(2 if r==2*(rm&mask).bit_count() else 1)*(2 if b==2*(bm&mask).bit_count() else 1)
   assert d==1 or cap==0
   fee=[z*D+d*W[(m-z+d-1)//d] for z in range(cap+1)]
   nxt=[INF]*(K+1)
   for prior,x in enumerate(now):
    if x==INF:continue
    for z,y in enumerate(fee[:K-prior+1]):
     if x+y<nxt[prior+z]:nxt[prior+z]=x+y
   now=nxt
  j=mask.bit_count()
  for k,v in enumerate(now):
   best[j][k]=min(best[j][k],v+C*D)
 return C,best
for cutoff in map(int,sys.argv[1:] or ['21']):
 filtered=[(s,c) for s,c in S[N].items() if c<=cutoff*D]
 print('scope',cutoff,len(S[N]),len(filtered),flush=True)

 G={}
 K=N//2
 for s,_ in filtered:
  C,tab=score(s)
  G.setdefault(C,[]).append(tab)
 count=[0]*(K+1); mn=[10**20]*(K+1)
 for L,v in sorted(G.items()):
  for R,u in sorted(G.items()):
   if L>R:continue
   for j in range(min(L,R)+1):
    a=[t[j][R-j] for t in v]; b=[t[j][L-j] for t in u]
    assert a and b
    mn[j]=min(mn[j],max(min(a),min(b)))
    aa=sum(x<=cutoff*D for x in a);bb=sum(x<=cutoff*D for x in b)
    count[j]+=aa*bb if L!=R else aa*(aa+1)//2
 print('minimum/256',[v//(D//256) if v<10**19 else None for v in mn],flush=True)
 print('pairs',count,flush=True)
```

<!-- source: coupled-s0-fast.py -->
```python
from functools import cache
from math import inf
from collections import defaultdict
import sys
code=open('grouped.py').read().split('for cutoff in map')[0]
exec(code.replace('for mask in range(1<<C):','for mask in [0]:'))
cutoff=int(sys.argv[1])
@cache
def parse_shape(s):
 if s=='x':return s
 depth=0
 for i,ch in enumerate(s[1:],1):
  depth+=(ch=='(')-(ch==')')
  if depth==0:
   return parse_shape(s[1:i+1]),parse_shape(s[i+1:-1])
 raise ValueError(s)
@cache
def size(t):
 return 1 if t=='x' else sum(map(size,t))
@cache
def mass(t,r,b):
 if r+b>size(t):return inf
 if t=='x' or r*b==0:return 0
 L,R=t
 vals=[]
 for x in range(max(0,r-size(R)),min(r,size(L))+1):
  for y in range(max(0,r+b-size(R)-x,b-size(R)+r-x),min(b,size(L)-x)+1):
   v=mass(L,x,y)+mass(R,r-x,b-y)+abs(x*(b-y)-y*(r-x))
   vals.append(v)
 return min(vals,default=inf)
def bound(t,other):
 c,T=tree(t);d=tree(other)[0]
 K=N//2;f=[0]+[inf]*K;U=parse_shape(other)
 for r,b,_,_ in T:
  m=mass(U,r,b)
  assert r+b-gcd(r,b)<=m<=r*b
  f=[min(f[j-z]+z*D+W[min(N,m-z)] for z in range(min(j,r,b)+1)) for j in range(K+1)]
 return c*D+f[d]
G=defaultdict(list)
for shape,v in S[N].items():
 if v<=cutoff*D:
  c,d=score(shape)
  G[c].append((shape,d[0]))
count=0;left=[]
for a,L in sorted(G.items()):
 for b,R in sorted(G.items()):
  if a>b:continue
  A=[s for s,d in L if d[b]<=cutoff*D];B=[s for s,d in R if d[a]<=cutoff*D]
  for i,s in enumerate(A):
   for t in (B[i:] if a==b else B):
    count+=1
    x,y=bound(s,t),bound(t,s)
    if max(x,y)<=cutoff*D:left.append((s,t,x//(D//256),y//(D//256)))
print(N,cutoff,count,len(left))
for q in left:print(*q)
```

<!-- source: column-exact.py -->
```python
from functools import cache
from math import inf
import pathlib,sys
N,cutoff=map(int,sys.argv[1:]);D=1<<N
K=N//2
def parse_shape(s):
 if s=='x':return s
 depth=0
 for i,ch in enumerate(s[1:],1):
  depth+=(ch=='(')-(ch==')')
  if depth==0:return parse_shape(s[1:i+1]),parse_shape(s[i+1:-1])
 raise ValueError(s)
@cache
def size(t):return 1 if t=='x' else sum(map(size,t))
@cache
def v(t,r,b):
 if r>b:return v(t,b,r)
 if r+b>size(t):return frozenset()
 if r==0 or t=='x':return frozenset({((),0)})
 l,q=t
 if size(t)==2:
  assert r==b==1
  return frozenset({((),1)})
 S=set()
 for x in range(max(0,r-size(q)),min(r,size(l))+1):
  for y in range(max(0,r+b-size(q)-x),min(b,size(l)-x)+1):
   e=abs(x*b-y*r)
   for a,i in v(l,x,y):
    for c,j in v(q,r-x,b-y):
     S.add((tuple(sorted(a+c+((e,) if e else ()))),i+j))
   if len(S)>250000:raise OverflowError('not certified')
 return frozenset(S)
@cache
def mean(a,k):
 s={0:1}
 for h in a+(1,)*k:
  b={}
  for t,m in s.items():
   b[t-h]=b.get(t-h,0)+m
   b[t+h]=b.get(t+h,0)+m
  s=b
 return sum(abs(x)*y for x,y in s.items())<<(N-len(a)-k)
@cache
def col(t,r,b):
 best=[inf]*(K+1)
 for a,k in v(t,r,b):
  for z in range(k+1):
   best[z]=min(best[z],z*D+mean(a,k-z))
 return best
def split(t):
 if t=='x':return 0,[]
 l,r=t
 if l==r=='x':return 1,[]
 c1,a=split(l);c2,b=split(r)
 return c1+c2,a+b+[(size(l),size(r))]
def bound(R,L):
 C,S=split(R);E,_=split(L)
 f=[0]+[inf]*K
 for r,b in S:
  y=col(L,r,b)
  f=[min(f[j-z]+y[z] for z in range(j+1)) for j in range(K+1)]
 return C*D+f[E]
path=pathlib.Path(__file__).with_name('coupled'+str(N)+'.log')
count=0
for line in path.read_text().splitlines()[1:]:
 l,r,*_=line.split()
 try:
  a,b=bound(parse_shape(l),parse_shape(r)),bound(parse_shape(r),parse_shape(l))
  survive=max(a,b)<=cutoff*D
  count+=survive
  print(l,r,'PASS' if survive else 'excl',a/(D/256),b/(D/256),flush=True)
 except OverflowError as e:
  count+=1
  print(l,r,'guard',str(e),flush=True)
print('retained',count)
```

<!-- source: column-exact-s1-fast.py -->
```python
from functools import cache
from math import inf
import pathlib,sys
N,cutoff=map(int,sys.argv[1:]);D=1<<N
K=N//2
def parse_shape(s):
 if s in ('x','h'):return s
 depth=0
 for i,ch in enumerate(s[1:],1):
  depth+=(ch=='(')-(ch==')')
  if depth==0:return parse_shape(s[1:i+1]),parse_shape(s[i+1:-1])
 raise ValueError(s)
@cache
def size(t):return 1 if t=='x' else 2 if t=='h' else sum(map(size,t))
@cache
def states(t,r,b):
 if r>b:return states(t,b,r)
 if r+b>size(t):return frozenset()
 if isinstance(t,str):return frozenset({((),0)}) if not r and b in (0,size(t)) else frozenset()
 if r==0:
  h=heavies(t);l=size(t)-2*h
  return frozenset({((),0)}) if any(0<=b-2*i<=l for i in range(h+1)) else frozenset()
 l,q=t
 if size(t)==2:
  assert r==b==1
  return frozenset({((),1)})
 S=set()
 for x in range(max(0,r-size(q)),min(r,size(l))+1):
  for y in range(max(0,r+b-size(q)-x),min(b,size(l)-x)+1):
   e=abs(x*b-y*r)
   for a,i in states(l,x,y):
    for c,j in states(q,r-x,b-y):
     S.add((tuple(sorted(a+c+((e,) if e else ()))),i+j))
   if len(S)>250000:raise OverflowError('not certified')
 return frozenset(S)
@cache
def mean(a,k):
 s={0:1}
 for h in a+(1,)*k:
  b={}
  for t,m in s.items():
   b[t-h]=b.get(t-h,0)+m
   b[t+h]=b.get(t+h,0)+m
  s=b
 return sum(abs(x)*y for x,y in s.items())<<(N-len(a)-k)
@cache
def col(t,r,b):
 best=[inf]*(K+1)
 for a,k in states(t,r,b):
  for z in range(k+1):
   best[z]=min(best[z],z*D+mean(a,k-z))
 return best
def split(t):
 if isinstance(t,str):return 0,[]
 l,r=t
 if l==r=='x':return 1,[]
 c1,a=split(l);c2,b=split(r)
 return c1+c2,a+b+[(size(l),size(r))]
def bound(R,L):
 C,S=split(R);E,_=split(L)
 f=[0]+[inf]*K
 for r,b in S:
  y=col(L,r,b)
  f=[min(f[j-z]+y[z] for z in range(j+1)) for j in range(K+1)]
 return C*D+f[E]+D

@cache
def heavies(t):
 if isinstance(t,str):return int(t=='h')
 return sum(map(heavies,t))
def col_shape(t):
 if isinstance(t,str):return t
 return '('+''.join(sorted(map(col_shape,t)))+')'
def variants(s):
 def f(t):
  if isinstance(t,str):return set()
  l,r=t
  if l==r=='x':return {'h'}
  return {(a,r) for a in f(l)}|{(l,b) for b in f(r)}
 return sorted({col_shape(t) for t in f(parse_shape(s))})
argv=sys.argv[:];sys.argv=['dummy',str(N)]
code=pathlib.Path(__file__).with_name('grouped.py').read_text().split('for cutoff in map')[0]
exec(code.replace('for mask in range(1<<C):', 'for mask in [1<<z for z in range(C)]:'));sys.argv=argv
from collections import defaultdict
G=defaultdict(list)
for shape,y in S[N].items():
 if y<=cutoff*D:
  a,b=score(shape)
  G[a].append((shape,b[1]))
pairs=0;tried=0;kept=set();guard=0
for a,L in sorted(G.items()):
 for b,R in sorted(G.items()):
  if a>b:continue
  A=[s for s,d in L if d[b-1]<=cutoff*D]; B=[s for s,d in R if d[a-1]<=cutoff*D]
  for i,l in enumerate(A):
   for r in (B[i:] if a==b else B):
    pairs+=1
    for u in variants(l):
     for w in variants(r):
      tried+=1
      try:
       aa,bb=parse_shape(u),parse_shape(w)
       v1,v2=bound(aa,bb),bound(bb,aa)
      except OverflowError:
       guard+=1;kept.add(tuple(sorted((u,w))));continue
      if max(v1,v2)<=cutoff*D:kept.add(tuple(sorted((u,w))))
for a,b in sorted(kept):print(a,b)
print('summary',N,cutoff,pairs,tried,len(kept),guard,file=sys.stderr)
```

<!-- source: witness.py -->
```python
from ast import literal_eval
from itertools import combinations
L18='(((6,(12,11)),((16,9),10)),(((14,(17,3)),(0,(1,2))),((15,(13,4)),((5,7),8))))'
R18='(((((6,13),2),(3,(10,8))),((7,(11,14)),((0,9),15))),((4,(16,17)),((5,12),1)))'
L8='(((4,1),(7,6)),((5,2),(0,3)))'
R8='(((5,1),(0,6)),((4,3),(7,2)))'
def pair_map(s,n):
 nxt=0
 data={}
 def visit(t):
  nonlocal nxt
  if isinstance(t,int): return [t]
  a,b=(visit(u) for u in t);row=nxt;nxt+=1
  for x in a:
   for y in b:
    data[min(x,y),max(x,y)]=(row,1 if x<y else -1)
  return a+b
 assert sorted(visit(literal_eval(s)))==list(range(n))
 assert nxt==n-1 and set(data)==set(combinations(range(n),2))
 return data
def check(l,r,n):
 A=[[0]*(n-1) for _ in range(n-1)]
 B=pair_map(r,n)
 for p,(i,x) in pair_map(l,n).items():
  j,y=B[p]
  A[i][j]+=x*y
 b=[sum(c) for c in zip(*A)]
 best=sum(map(abs,b))
 prev=0
 for t in range(1,1<<(n-2)):
  g=t^(t>>1);i=(g^prev).bit_length()-1
  change=2 if g&(1<<i) else -2
  for j,v in enumerate(A[i]):b[j]-=change*v
  best=max(best,sum(map(abs,b)))
  prev=g
 assert (n*(n-1)//2-best)%2==0
 return (n*(n-1)//2-best)//2
for n,l,r,k in [(8,L8,R8,9),(18,L18,R18,62)]:
 x,y=check(l,r,n),check(r,l,n);assert x==y==k
 print(n,x,y)
```

<!-- source: verify-witnesses.py -->
```python
from pathlib import Path
exec(Path('witness.py').read_text().split('for n,l,r,k in ')[0])
assert check(L8,R8,8)==check(R8,L8,8)==9
for ln in Path('witnesses.txt').read_text().splitlines():
 n,k,l,r=ln.split();n,k=int(n),int(k)
 result=check(l,r,n),check(r,l,n)
 assert result==(k,k)
 print(n,*result)
```

<!-- source: witnesses.txt -->
```text
17 51 ((((0,1),(2,3)),((4,5),(9,12))),(((8,10),(6,11)),((7,13),(14,(15,16))))) ((((4,10),(16,1)),((3,6),(9,7))),(((11,0),(14,5)),((12,15),(8,(2,13)))))
19 67 (((6,(12,11)),((16,9),10)),(((14,(17,3)),(0,(1,2))),((15,(13,(4,18))),((5,7),8)))) (((((6,13),2),(3,(10,8))),((7,((11,18),14)),((0,9),15))),((4,(16,17)),((5,12),1)))
20 78 ((((6,2),(15,9)),(((18,7),(17,16)),((5,4),(13,0)))),(((3,14),(1,19)),((12,11),(8,10)))) (((((2,19),7),(12,13)),((3,5),(16,(9,10)))),(((1,18),(6,(4,8))),(((14,15),0),(11,17))))
21 83 ((((6,2),(15,9)),(((18,(7,20)),(17,16)),((5,4),(13,0)))),(((3,14),(1,19)),((12,11),(8,10)))) (((((2,19),7),(12,13)),((3,5),(16,(9,10)))),(((1,18),(6,(4,8))),(((14,20),15),(0,(11,17)))))
```
