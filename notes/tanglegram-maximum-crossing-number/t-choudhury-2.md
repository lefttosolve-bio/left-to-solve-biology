# The 16-leaf tanglegram maximum is 48

The maximum crossing number is **48 for 16 leaves**. As a separate consequence of the same shape bound, the maximum for 18 leaves is **62, 63, or 64**. No exact value is claimed for 18 leaves.

Contributor: [@t-choudhury](https://github.com/t-choudhury). AI assistance was used for discovery, proof development, verification and writing. The 16-leaf lower witness is from jeremyfo in [PR #16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/16); the 18-leaf lower witness is from chambersmason in [PR #95](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/95). The determinant/cherry bound in [PR #128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128) is the starting point, but neither result here needs its separate 9- or 10-leaf calculations.

## Signed agreement and the weighted bound

Use the signed matrix of [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309): a pair of labels enters the matrix at its left and right lowest common ancestors, with sign given by whether the two fixed leaf orders agree. With row and column flips, maximising signed agreement is equivalent to minimising crossings. For each fixed choice of row signs the best column signs can be chosen separately, giving the sum of absolute column sums. For 16 leaves, a crossing number of 49 or more would force maximised signed agreement at most 22; for 18 leaves, 65 or more would force it at most 23.

Contract every common cherry to a leaf of weight two and leave the other leaves at weight one. A common cherry is a pair of sibling leaves on both sides under the matching. Its own pair contributes one to optimised agreement and none to crossings; every other pair contributes the product of its contracted leaf weights. Fix a right split of total child weights r and b and mark its two child sets in two colours. Each entry of that column is the signed determinant of the two colour-count vectors at the corresponding left split. The sum of their absolute values is at least c = r+b−gcd(r,b). To see this, suppress branches containing neither colour. If a split has child gcds g₁ and g₂ and parent gcd g, its absolute determinant is at least g₁+g₂−g: parallel vectors give equality with zero, and a nonzero determinant is a multiple of g₁g₂ ≥ g₁+g₂−1. Sum over the tree. The gcds of the weighted terminal count vectors sum to r+b.

Let d be the product of a factor two for each right child set consisting entirely of heavy leaves. Each signed coefficient is divisible by d, since every contributing pair has a weight product divisible by d. Given all other summands, the graph of the absolute value lies below the chord joining the two outcomes of a signed coefficient. Thus replacing a coefficient of magnitude jd by j independent signed coefficients of magnitude d cannot increase the expectation. If w(k) is the expected absolute sum of k independent unit signs, the column therefore contributes at least d·w(ceil(c/d)); w is nondecreasing by Jensen's inequality.

A left cherry not common to both sides gives a row with one unit entry, in a noncherry right column of the original tree. Optimise each such row after randomising the noncherry rows, aligning it with the rest of its column. With z such rows assigned to a split, the guaranteed remaining absolute coefficient mass is at least c−z; the lower bound is z+d·w(ceil((c−z)/d)). These left cherries use distinct light endpoints on each side of that split, so z is at most the smaller light count, and z=0 if d>1. Every right cherry, including a contracted common cherry, contributes one. For each possible mask of common cherries, a short exact dynamic program assigns all opposite exclusive cherry rows to allowable columns, relaxing the reuse of endpoints across columns. The maximised agreement is at least each directional bound. For fixed original cherry counts and a fixed common count, the two scores depend on their own shape separately; that permits an exact grouped count of the pairs passing both tests.

## Exact upper bound for 16 leaves

1. The unweighted determinant screen leaves **2,371 of 10,905** ordinary shapes at cutoff 22. The weighted common-cherry test leaves 26 unordered shape pairs with no common cherries and six with one; it excludes every case with two or more.
2. In the zero-common case, keep the actual opposite tree shape when computing the minimum determinant mass for a column. Recursively distribute the two colour totals between its child subtrees and add the absolute determinant at that split. This reduces the 26 pairs to seven.
3. For the remaining pairs, strengthen each column test by computing the full attainable multisets of absolute noncherry coefficients, with the count of exclusive cherry rows that are unit entries in that column. For given colour totals, recursively combine the two child multisets and insert the parent determinant. Compute the exact expectation by summing over signed outcomes; for each possible z remove z available unit cherry rows and add z to the score. This independently relaxes the colour placements at different columns, so it cannot exclude a real pair that meets the cutoff. For one common cherry, additionally enumerate each possible contracted coloured shape on both sides. The exact column test leaves **two uncoloured pairs** and **four coloured pairs**. No state-count guard triggered.
4. Enumerate matchings of these six pairs, respecting weights. A lexicographically least matching under the left and right child-swap automorphisms must order the first labels of equal-shape right child blocks increasingly. For a left equal-shape split, the first occurrence in the right label sequence of any label from the split must come from its lower-labelled left child. A violation of either rule is reduced by the corresponding automorphism. Enforce both prefix rules and reject any matching creating an additional common light cherry. This may visit multiple representatives of an orbit, but cannot omit an orbit. It visits exactly **15,939,042 candidates**. Every candidate yields an explicit layout costing at most 48 according to an independent literal recount from its leaf order. The signed search fixes a single row sign, since negating every row sign leaves the sum of absolute column sums unchanged.
5. Re-evaluating the published 48-crossing witness in both orientations gives exactly 48. The same separate calculation gives 9 for the eight-leaf control. Thus the upper bound is sharp.

For 18 leaves the weighted screen alone completes the upper bound: **640 of 56,011** ordinary shapes survive the first filter at agreement cutoff 23, but none of their pairs survive the weighted test. The minima over shape pairs for common counts 0 through 9 are **6165, 6293, 6421, 6549, 6677, 6805, 6933, 7220, 8054, 11008**, in units of 1/256. They all exceed 23. The separate check of PR #95's witness gives exactly 62 in both orientations.

## Reproducible appendix

Extract the files below into a new directory, then run `bash run.sh` for the sixteen-leaf result, and `python3 -I grouped.py 18 23` plus `python3 -I witness18.py` for the eighteen-leaf interval. Only standard-library Python and a C++20 compiler are needed. The exact replay ran network-isolated. The earlier PRs are credited for the lower witnesses; this is a human-review note, not a claim of hosted-checker acceptance.

```python
import pathlib, re
note = pathlib.Path("note.md").read_text()
for name, body in re.findall(r"<!-- source: ([a-z0-9_.-]+) -->\n```[^\n]*\n(.*?)\n```", note, re.S):
    pathlib.Path(name).write_text(body + "\n")
```

<!-- source: run.sh -->
```bash
#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -I grouped.py 16 22 >grouped16.log
grep -Fx 'scope 22 10905 2371' grouped16.log
grep -Fx 'pairs [26, 6, 0, 0, 0, 0, 0, 0, 0]' grouped16.log
python3 -I coupled.py 16 22 >coupled16.log
grep -Fx '16 22 26 7' coupled16.log
python3 -I column-exact.py 16 22 >column-exact16.log
grep -Fx 'retained 2' column-exact16.log
awk '$3=="PASS" {print $1, $2}' column-exact16.log >s0-16-pairs
[[ "$(wc -l <s0-16-pairs)" == 2 ]]
python3 -I column-exact-s1.py 16 22 >s1-16-pairs 2>s1-16-summary
grep -Fx 'summary 16 22 6 31 4 0' s1-16-summary
[[ "$(wc -l <s1-16-pairs)" == 4 ]]
${CXX:-g++} -O3 -std=c++20 prefix-weighted.cc -o prefix-weighted
./prefix-weighted 16 24 0 <s0-16-pairs >prefix-s0-16.log & p0=$!
./prefix-weighted 15 23 1 <s1-16-pairs >prefix-s1-16.log & p1=$!
python3 -I witness.py >witness.log & p2=$!
wait "$p0"; wait "$p1"; wait "$p2"
diff -u <(printf '%s\n' 'RESULT 0 59073054 5202531 0' 'RESULT 1 3893304 345196 0') prefix-s0-16.log
diff -u <(printf '%s\n' 'RESULT 0 18496063 1763163 0' 'RESULT 1 24880860 3059820 0' 'RESULT 2 44183408 5477158 0' 'RESULT 3 1064028 91174 0') prefix-s1-16.log
diff -u <(printf '%s\n' '8 9 9' '16 48 48') witness.log
cat prefix-s0-16.log prefix-s1-16.log witness.log
echo 'Exact maximum 48.'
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

<!-- source: coupled.py -->
```python
from functools import cache
from math import inf
from collections import defaultdict
import sys
code=open('grouped.py').read().split('for cutoff in map')[0]
exec(code)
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

<!-- source: column-exact-s1.py -->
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
exec(code);sys.argv=argv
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

<!-- source: prefix-weighted.cc -->
```cpp
#include <bits/stdc++.h>
using namespace std;
using P=array<int,18>;int N0,H0,goal0,tot0;
struct N{int a,b,l=-1,r=-1,row=-1;};
struct T{vector<N>v;vector<array<int,3>>sym;vector<pair<int,int>>ch;int lca[18][18]{},w[18]{};int i=0,leaf=0,j=0;
 int parse(const string&s){int id=v.size(),a=leaf;v.emplace_back();char c=s[i++];if(c!='('){assert(c=='h'||c=='l');w[a]=c=='h'?2:1;v[id]={a,++leaf};return id;}int row=j++,ix=i;int x=parse(s),iy=i;int y=parse(s);
 if(s.substr(ix,iy-ix)==s.substr(iy,i-iy))sym.push_back({a,v[y].a,leaf});
 if(leaf-a==2&&w[a]==1&&w[a+1]==1)ch.emplace_back(a,a+1);
 assert(s[i++]==')');v[id]={a,leaf,x,y,row};for(int p=v[x].a;p<v[x].b;p++)for(int q=v[y].a;q<v[y].b;q++)lca[p][q]=lca[q][p]=row;return id;}
 T(const string&s){parse(s);assert(leaf==N0&&j==N0-1&&i==(int)s.size()&&count(w,w+N0,2)==H0);}
};
int literal(const T&L,const T&R,const P&right,int mask){
 int loc[18],p=0;auto l=[&](auto&& self,int j)->void{auto&u=L.v[j];if(u.l<0){loc[u.a]=p++;return;}if(mask>>u.row&1){self(self,u.r);self(self,u.l);}else{self(self,u.l);self(self,u.r);}};l(l,0);
 auto r=[&](auto&&self,int j)->int{auto&u=R.v[j];if(u.l<0)return 0;int h=R.v[u.r].a,x=0,y=0;for(int a=u.a;a<h;a++)for(int b=h;b<u.b;b++){int z=R.w[a]*R.w[b];y+=z;x+=(loc[right[a]]>loc[right[b]])*z;}
 return min(x,y-x)+self(self,u.l)+self(self,u.r);};return r(r,0);
}
pair<int,int> calc(const T&L,const T&R,const P&p,int goal){int loc[18];for(int i=0;i<N0;i++)loc[p[i]]=i;int a[17][17]{},v[17]{};for(int i=0;i<N0;i++)for(int j=i+1;j<N0;j++){int k=R.lca[loc[i]][loc[j]],sgn=loc[i]<loc[j]?1:-1,up=sgn*L.w[i]*L.w[j];a[L.lca[i][j]][k]+=up;v[k]+=up;}
 int e=0;for(int x:v)e+=abs(x);int best=e,wm=0;if(e>=goal)return {e,0};
 int m=0;for(int i=1;i<(1<<(N0-2));i++){int j=__builtin_ctz((unsigned)i),d=(m>>j&1)?2:-2;m^=1<<j;for(int k=0;k<N0-1;k++)if(a[j][k]){e-=abs(v[k]);v[k]+=d*a[j][k];e+=abs(v[k]);}
 if(e>best){best=e;wm=m;}if(e>=goal)return {e,m};}
 return {best,wm};
}

int main(int argc,char**argv){
 assert(argc==4);N0=stoi(argv[1]);int goal=stoi(argv[2]);H0=stoi(argv[3]);tot0=(N0+H0)*(N0+H0-1)/2-H0;
 assert(N0>=4&&N0<=18);
 string a,b;int id=0;
 while(cin>>a>>b){
  replace(a.begin(),a.end(),'x','l');replace(b.begin(),b.end(),'x','l'); T L(a),R(b);P p{};
  int rm[18]{},ch[18]{},n=0;unsigned c[18]{},forbid[18]{};
  fill(rm,rm+18,-1);fill(ch,ch+18,-1);
  for(auto [u,v,w]:R.sym){assert(rm[v]<0);rm[v]=u;}
  for(auto [u,v]:R.ch)ch[v]=u;
  for(auto [u,v]:L.ch){c[u]=1U<<v;c[v]=1U<<u;}
  vector<pair<unsigned,unsigned>> groups;
  for(auto [u,v,w]:L.sym){unsigned m=((1U<<w)-1)^((1U<<u)-1),half=((1U<<w)-1)^((1U<<v)-1);groups.emplace_back(m,half);}
  vector<int> src(1U<<N0,-1);
  const unsigned all=(1U<<N0)-1;
  long long nodes=0,ready=0,win=0;
  auto rec=[&](auto&& self,int j,unsigned used)->void{
   ++nodes;
   if(j==N0){
    ++ready;
    auto [v,w]=calc(L,R,p,goal);
    int cost=literal(L,R,p,w);assert((v%2)==(tot0%2)&&cost==(tot0-v)/2);
    if(v<goal){++win;cout<<"WITNESS "<<id<<" "<<cost;for(int i=0;i<N0;i++)cout<<" "<<p[i];cout<<endl;}
    return;
   }
   unsigned possible=all^used;
   for(int i=0;i<N0;i++)if(L.w[i]!=R.w[j])possible&=~(1U<<i);
   if(rm[j]>=0)possible &= ~((1U<<(p[rm[j]]+1))-1);
   if(ch[j]>=0)possible &= ~c[p[ch[j]]];
   for(auto [m,h]:groups)if(!(used&m))possible &= ~h;
   while(possible){unsigned i=__builtin_ctz(possible),bit=1U<<i;possible^=bit;p[j]=i;self(self,j+1,used|bit);}
  };
  rec(rec,0,0);
  cout<<"RESULT "<<id++<<" "<<nodes<<" "<<ready<<" "<<win<<endl;
 }
}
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

def balanced(labels):
 if len(labels)==1:return labels[0]
 i=len(labels)//2
 return balanced(labels[:i]),balanced(labels[i:])
p=[8,2,6,13,1,14,5,11,12,0,9,4,3,10,15,7]
l16=str(balanced(list(range(16))))
r16=str(balanced(p))
for n,l,r,k in [(8,L8,R8,9),(16,l16,r16,48)]:
 x,y=check(l,r,n),check(r,l,n);assert x==y==k
 print(n,x,y)
```

<!-- source: witness18.py -->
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
