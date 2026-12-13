# Universal upper bounds for tanglegrams on 22–25 leaves

The largest tanglegram crossing number \(\gamma(n)\) is at most **99, 109, 121 and 132** for \(n=22,23,24,25\), respectively. The contribution here is the universal **upper bounds only**. No exact maximum or stronger lower witness is claimed.

| Leaves | Previously reported upper bound in #135 | Upper bound proved here | Lower witness already reported publicly | Combined bounds |
| ---: | ---: | ---: | --- | --- |
| 22 | 102 | 99 | 93, [#135](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/135) | [93, 99] |
| 23 | 112 | 109 | 100, [#135](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/135) | [100, 109] |
| 24 | 124 | 121 | 118, [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) | [118, 121] |
| 25 | 134 | 132 | 126, [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) | [126, 132] |

The witness pairs in the earlier private 22-, 23- and 24-leaf notes are literally identical on both sides to RiverMint78's displays in #135 (scores 93, 100 and 111). This note contains none of those witnesses. The private 25-leaf graft gives 118, below RiverMint78's 119 and darbybailey's 126 in #256; it is omitted. #256 also improves the 24-leaf witness to 118. These lower endpoints are attributed to the open public PRs, not presented as merged or accepted results, and the upper certificate does not depend on them.

## Proof of the upper endpoints

Use the signed-ancestor matrix of [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). Given the two tree shapes and a matching, write \(A\) for the maximum signed agreement over layout choices. The optimal number of crossings is \((\binom n2-A)/2\). To exclude a crossing number just above each asserted upper bound, it suffices to exclude \(A\le31,33,32,34\) at sizes 22, 23, 24, 25, respectively.

Here is the weighted determinant and common-cherry sieve used in [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129) and [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), specialised to these sizes. At each right split transfer two colours to the matching leaves of the opposite tree. Each term in that signed column is a determinant of two child colour-count vectors. If their coordinate gcds are \(g_1,g_2\), and the combined gcd is \(g\), its absolute value is at least \(g_1+g_2-g\): parallel vectors give zero on both sides, and nonparallel vectors give at least \(g_1g_2\ge g_1+g_2-1\) with \(g\ge1\). This telescopes to \(r+b-\gcd(r,b)\) absolute column mass for colours of total weights \(r,b\).

Contract every common cherry to a weight-two leaf. Each original right cherry contributes exactly one to maximised agreement: its right flip independently chooses the sign of its unique pair, including the common-cherry pair. Each opposite exclusive cherry contributes one unit entry in precisely one right noncherry column; its left sign can be optimised after setting other left signs, because it affects that column only. For a right split of colour totals \(r,b\), let \(z\) be the number of these units allocated to this column, and let \(d\) be two for each child side consisting entirely of weight-two leaves (multiply the factors). All determinant weights in that column are divisible by \(d\); an allocated exclusive cherry uses two light endpoints, so \(z=0\) if \(d>1\). Exposing independent fair signs on the other left flips and then optimising right flips gives a column expectation at least

\[
z+d\,w\!\left(\left\lceil\frac{r+b-\gcd(r,b)-z}{d}\right\rceil\right),
\qquad
w(k)=\mathbb{E}\left|\sum_{i=1}^k\varepsilon_i\right|.
\]

Indeed convexity lets one replace each integer-multiple coefficient by independent fair signs of weight \(d\), only decreasing the absolute-sum expectation; \(w(k)\) is nondecreasing by conditional Jensen. The combined prediction is a lower bound on maximum signed agreement because some sign assignment attains at least its expectation.

Generate every unordered rooted binary shape by its two child sizes and child shapes, using a triangular product for equal sizes. First apply the unweighted column bound; then enumerate the common-cherry masks. For each fixed number of common cherries and of opposite exclusive cherries, a dynamic program minimises the sum of column bounds over every allocation of the exclusive rows, limited by each split's light child capacities. Allowing endpoint reuse **between** different columns is a relaxation: every real matching yields a feasible allocation. Group shapes by ordinary cherry count and check both orientations against the same agreement cutoff. Each candidate pair must pass the two directional screens with the same feasible common count. It suffices to keep, for each group and count triple, its minimum and the number of passing shapes; the forward directional score only depends on the first shape and the other shape's cherry count (and the chosen common count), and conversely for the backward score. The result excludes every group pair without enumerating leaf matchings.

| Leaves | Agreement cutoff | Ordinary shapes | Shapes after unweighted screen | Compatible shape pairs |
| ---: | ---: | ---: | ---: | ---: |
| 22 | 31 | 1,563,372 | 71,451 | 0 |
| 23 | 33 | 3,626,149 | 190,468 | 0 |
| 24 | 32 | 8,436,379 | 17,914 | 0 |
| 25 | 34 | 19,680,277 | 41,967 | 0 |

Both integer implementations scale \(w(k)\) exactly by \(2^n\). The first stores shapes as parenthesis strings; the second uses a fixed-length preorder marker sequence encoded in a 64-bit integer, aggregates final-size shape groups on generation, and avoids storing the final-size trees. Every computed intermediate fits the stated sizes and uses no floating point.

## One-command local replay

From the repository root, run the block below with Python 3 and a C++20 compiler available. The harness extracts the two exact source blocks, compiles and runs them sequentially in a temporary directory, verifies shape counts and all zero compatibility buckets, and outputs the four proved upper bounds. It uses no downloads. The underlying source runs were replayed locally with networking disabled. This is a **note for human review**, not a hosted verification or a claim that the single-core 10-minute Python evidence sandbox ran it. In particular the compiler and Python child processes used in this human-review replay are outside the standard `run.py` contract; there is no checked 10-minute hosted-runtime guarantee.

```sh
python3 -I - notes/tanglegram-maximum-crossing-number/t-choudhury-4.md <<'PY'
from ast import literal_eval
from pathlib import Path
import os, re, subprocess, sys, tempfile

note = Path(sys.argv[1]).read_text(encoding="utf-8")
sources = dict(re.findall(r"<!-- source: ([a-z0-9_.-]+) -->\n```cpp\n(.*?)\n```", note, re.S))
names = ("grouped-fast.cc", "aggregate.cc")
assert set(sources) == set(names)
cases = ((22,31,1563372,71451,99), (23,33,3626149,190468,109),
         (24,32,8436379,17914,121), (25,34,19680277,41967,132))
with tempfile.TemporaryDirectory(prefix="tanglegram-upper-") as directory:
    d = Path(directory)
    for name in names:
        (d/name).write_text(sources[name]+"\n", encoding="utf-8")
        subprocess.run([os.environ.get("CXX", "g++"), "-O3", "-std=c++20",
                        str(d/name), "-o", str(d/Path(name).stem)], check=True)
    for n, cap, shapes, unweighted, upper in cases:
        exe = "grouped-fast" if n <= 23 else "aggregate"
        lines = subprocess.run([str(d/exe), str(n), str(cap)], check=True,
                               capture_output=True, text=True).stdout.splitlines()
        assert lines[0] == f"scope {cap} {shapes} {unweighted}", lines
        pairs = [s[6:] for s in lines if s.startswith("pairs ")]
        assert len(pairs) == 1 and literal_eval(pairs[0]) == [0]*(n//2+1), lines
        assert n*(n-1)//2 - 2*(upper+1) == cap
        print(f"{n}: gamma <= {upper}")
PY
```

## Exact replay source: 22–23 leaves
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

## Exact replay source: 24–25 leaves
<!-- source: aggregate.cc -->
```cpp
#include<bits/stdc++.h>
using namespace std;
using I=long long;
constexpr int M=29,K=14;
const I inf=I(1)<<55;
int N; I D;
array<I,M+1> W{};
using Shapes=vector<pair<uint64_t,I>>;
array<Shapes,M+1> S;
struct Node{int r,b;unsigned rm,bm;};
struct Desc{
 const uint64_t s; int i=0,C=0;vector<Node>T;
 pair<int,unsigned> rec(){
  if(((s>>i++)&1)==0)return {1,0};
  auto [r,rm]=rec();auto [b,bm]=rec();
  if(r==1&&b==1)return{2,1U<<C++};
  T.push_back({r,b,rm,bm});return{r+b,rm|bm};
 }
};
using Row=array<I,K+1>;using Grid=array<Row,K+1>;
Grid solve(uint64_t s,unsigned& C,int cap){
 Desc d{s};auto [n,m]=d.rec();
 assert(n==N&&m==(1U<<d.C)-1&&d.i==2*N-1);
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
 const int cap=stoi(argv[2]); assert(argc==3); assert(N>=10);
 array<Grid,K+1> G,H; for(auto& g:G)for(auto& row:g)row.fill(inf);for(auto& g:H)for(auto& row:g)row.fill(0);
 size_t count=0, total=0;
 S[1]={{0,0}};
 for(int n=2;n<=N;n++)for(int a=1;a<=n/2;a++){
  int b=n-a;I w=W[n-gcd(a,b)];
  for(size_t i=0;i<S[a].size();i++)
   for(size_t j=a==b?i:0;j<S[b].size();j++){
    I score=S[a][i].second+S[b][j].second+w;
    uint64_t tree=1|(S[a][i].first<<1)|(S[b][j].first<<(2*a));
    if(n<N){S[n].emplace_back(tree,score);continue;}
    ++total;
    if(score>D*cap)continue;
    unsigned C;const auto g=solve(tree,C,cap);++count;
    for(int j=0;j<=int(C);j++)for(int k=0;k<=N/2-j;k++){
      G[C][j][k]=min(G[C][j][k],g[j][k]);
      H[C][j][k]+=g[j][k]<=cap*D;
    }
   }
 }
 cout<<"scope "<<cap<<" "<<total<<" "<<count<<endl;
 array<I,K+1> minv,pairs{};minv.fill(inf);
 for(int L=0;L<=N/2;L++)for(int R=L;R<=N/2;R++)for(int j=0;j<=L;j++){
   I a=G[L][j][R-j], b=G[R][j][L-j],c=H[L][j][R-j],d=H[R][j][L-j];
   minv[j]=min(minv[j],max(a,b));pairs[j]+=(L==R?c*(c+1)/2:c*d);
 }
 cout<<"minimum/256 [";
 for(int j=0;j<=N/2;j++){if(j)cout<<", ";if(minv[j]>=inf)cout<<"None";else cout<<minv[j]/(D/256);}
 cout<<"]\npairs [";
 for(int j=0;j<=N/2;j++){if(j)cout<<", ";cout<<pairs[j];}
 cout<<"]"<<endl;
}
```

Contributor: [@t-choudhury](https://github.com/t-choudhury). AI assistance was used for the analysis, checks and writing. The note and embedded replay sources are offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
