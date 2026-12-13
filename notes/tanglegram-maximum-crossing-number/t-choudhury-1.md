# Exact 9- and 10-leaf tanglegram maxima and an upper bound for 16 leaves

The maximum tanglegram crossing number is **11 at nine leaves** and **15 at ten leaves**. At sixteen leaves, it is **at most 49**; together with the 48-crossing witness from [PR #16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/16), this leaves 48 or 49. This note does not claim an exact sixteen-leaf maximum.

Contributor: [@t-choudhury](https://github.com/t-choudhury). AI assistance in discovery, proof development, independent checking and writing is disclosed. This is a human-review computation and analysis note, not a hosted-checker acceptance or Lean proof.

## A shape-based reduction

A rooted binary tanglegram joins equal-sized leaf sets by a matching. Fix child orders in both trees; let A[u,v] count agreeing minus disagreeing pairs with lowest common ancestors u,v. With child-flip signs x,y, the crossing count is (choose(n,2) − xᵀAy)/2. For fixed x, optimising the right signs separately gives agreement Σᵥ |Σᵤ A[u,v] x[u]|. This signed matrix is the setup of [Czabarka, Liu and Székely, equation (5)](https://arxiv.org/abs/2307.04309).

Consider a right vertex whose child leaf sets have sizes r,b. Mark them red and blue, and ignore other leaves. For a left split the coefficient in this column is, up to sign, the determinant of the two child count vectors. Restricting to the marked leaves only removes zero entries. If the two vectors have gcds g₁,g₂ and their sum has gcd g, the determinant magnitude is at least g₁+g₂−g. Parallel vectors give equality with zero; a nonzero determinant is a multiple of g₁g₂, which is at least g₁+g₂−1. Telescoping through the restricted left tree proves that the column's total absolute coefficient is at least r+b−gcd(r,b).

Write w(k) for the expected absolute sum of k independent fair signs. Given the other summands, the absolute-value function lies below its chord on the interval swept by a coefficient of magnitude k. Replacing that signed coefficient by k independent unit signs cannot increase the expectation: the original distribution is at the chord endpoints and both distributions have mean zero. Also w is nondecreasing by Jensen. Thus the expected optimised agreement for this column is at least w(r+b−gcd(r,b)). Summing gives a lower bound on maximum agreement depending only on the right shape; the same argument applies to the left. The replay enumerates unlabelled rooted binary shapes exactly and uses dyadic weights: w(k) = k·choose(2j,j)/2^(2j), where j is floor(k/2).

A second bound uses sibling pairs (cherries). Every right cherry column contributes exactly one after optimising its sign. A left cherry not common to both trees has just one unit entry, in a noncherry right column. After randomising the remaining left signs, choose every such cherry-row sign to align with the rest of its column. With j such unit contributions at a split, the determinant and convexity argument gives j+w(r+b−gcd(r,b)−j). The endpoints of the exclusive left cherries are disjoint and avoid the endpoints of common cherries. An exact tree DP minimises the shape bound, charging each internal choice against the child endpoints still available. This relaxation is a necessary condition, not a construction.

## Replays and witnesses

- **Nine leaves.** A crossing number of at least 12 forces maximum agreement at most 12. This leaves 41 of 46 shapes on each side. Fix the left labels and enumerate right labels modulo the right equal-child swaps. The 29,897,910 matchings agree with a separate automorphism-count computation, and every one has a verified layout of cost at most 11. An exact witness uses `((x(xx))((x(xx))(x(xx))))` on both sides, with left labels in ascending order and right labels `6 1 4 8 5 0 3 7 2`. A literal check of all 65,536 layout pairs gives minimum 11.
- **Ten leaves.** A crossing number of at least 16 forces agreement at most 13, leaving 59 of 98 shapes on each side before the cherry bound. For a fixed number of common cherries, contract them to weight-two leaves and leave other leaves at weight one. Crossing weights are products of weights. Exhaust the colour-preserving label matchings in the admissible shape pairs, modulo safe necessary symmetry filters. All 1,043,538 tested representatives have a verified layout costing at most 15. The lower witness has left shape `(((xx)(x(xx)))((xx)(x(xx))))`, right shape `(((xx)(xx))((xx)((xx)(xx))))`, right labels `3 5 9 0 2 8 4 6 7 1` and ascending left labels. Independent enumeration of all 262,144 layout pairs gives minimum 15.
- **Sixteen leaves.** A crossing number of at least 50 forces agreement at most 20. The same argument leaves 197 shapes before the common-cherry tests. Zero, one or two common cherries are excluded by the DP; seven or eight contract to at most nine leaves and can be expanded from an 11-crossing layout at cost at most 44. For three through six common cherries the exact counts of qualifying unordered coloured shape pairs are 34, 1,712, 13,411 and 21,078. The replay tests 108,180,719 matchings across these cases, finding a verified layout of cost at most 49 in each.

For clarity about the symmetry filters: choose the lexicographically least right label sequence within each orbit under the left and right rooted-tree automorphisms. For a right vertex with equal-shape children, its first label must be smaller in the left child than in the right child. For such a left vertex, the first place in the right sequence occupied by a label from either child must contain one in the lower-label child. Violating either property is directly improved by the corresponding child swap. A sequence satisfying both conditions need not represent a unique orbit; these filters cannot lose an orbit. Light cherries common to both contracted sides are excluded in a fixed common-cherry count because they belong to a different count. Every accepted exclusion computes a constructive layout via signed agreement and independently confirms its cost using literal child-block inversions.

## Self-contained executable appendix

Each block starts with `<!-- file: relative/path -->`. The short Python extraction recipe below writes only the embedded appendix to a new local directory. Choose an empty directory, run the extraction, then run `sh n16/n16-upper49-run.sh` (which includes the nine-leaf check) and `sh n10/n10-run.sh`. This was tested without network using Python 3.12 and a C++20 compiler. The source includes upfront exact assertions and summary equality checks. No downloaded dependency is required.

```python
import pathlib, re, sys
source = pathlib.Path(sys.argv[1]).read_text()
out = pathlib.Path(sys.argv[2])
out.mkdir()
for name, body in re.findall(
    r"<!-- file: ([a-zA-Z0-9_./-]+) -->\n\x60{3}[^\n]*\n(.*?)\n\x60{3}",
    source, re.S,
):
    path = pathlib.PurePosixPath(name)
    assert not path.is_absolute() and ".." not in path.parts
    target = out.joinpath(*path.parts)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(body + "\n")
```

<!-- file: n16/n9-run.sh -->
```sh
#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -I common-cherry.py
c++ -std=c++20 -O3 n9-orbits.cc -o n9-orbits
./n9-orbits 14 1 <n9-12-shapes >n9-14-orbits.log
python3 -I n9-independent.py
```

<!-- file: n16/n9-shapes -->
```text
6
(x(((xx)(xx))((xx)(xx))))
((x(xx))((xx)(x(x(xx)))))
((x(xx))((xx)((xx)(xx))))
((x(xx))((x(xx))(x(xx))))
(((xx)(xx))(x((xx)(xx))))
(((xx)(xx))((xx)(x(xx))))
```

<!-- file: n16/n9-12-shapes -->
```text
41
(x(x(x((xx)((xx)(xx))))))
(x(x(x((x(xx))(x(xx))))))
(x(x((xx)(x((xx)(xx))))))
(x(x((xx)((xx)(x(xx))))))
(x(x((x(xx))(x(x(xx))))))
(x(x((x(xx))((xx)(xx)))))
(x((xx)(x(x(x(x(xx)))))))
(x((xx)(x(x((xx)(xx))))))
(x((xx)(x((xx)(x(xx))))))
(x((xx)((xx)(x(x(xx))))))
(x((xx)((xx)((xx)(xx)))))
(x((xx)((x(xx))(x(xx)))))
(x((x(xx))(x(x(x(xx))))))
(x((x(xx))(x((xx)(xx)))))
(x((x(xx))((xx)(x(xx)))))
(x((x(x(xx)))(x(x(xx)))))
(x((x(x(xx)))((xx)(xx))))
(x(((xx)(xx))((xx)(xx))))
((xx)(x(x(x(x(x(xx)))))))
((xx)(x(x(x((xx)(xx))))))
((xx)(x(x((xx)(x(xx))))))
((xx)(x((xx)(x(x(xx))))))
((xx)(x((xx)((xx)(xx)))))
((xx)(x((x(xx))(x(xx)))))
((xx)((xx)(x(x(x(xx))))))
((xx)((xx)(x((xx)(xx)))))
((xx)((xx)((xx)(x(xx)))))
((xx)((x(xx))(x(x(xx)))))
((xx)((x(xx))((xx)(xx))))
((x(xx))(x(x(x(x(xx))))))
((x(xx))(x(x((xx)(xx)))))
((x(xx))(x((xx)(x(xx)))))
((x(xx))((xx)(x(x(xx)))))
((x(xx))((xx)((xx)(xx))))
((x(xx))((x(xx))(x(xx))))
((x(x(xx)))(x(x(x(xx)))))
((x(x(xx)))(x((xx)(xx))))
((x(x(xx)))((xx)(x(xx))))
(((xx)(xx))(x(x(x(xx)))))
(((xx)(xx))(x((xx)(xx))))
(((xx)(xx))((xx)(x(xx))))
```

<!-- file: n16/common-cherry.py -->
```python
from math import gcd,comb
from itertools import product,combinations_with_replacement
D=1<<16
w=[0]+[D*k*comb(2*(k//2),k//2)//(1<<(2*(k//2))) for k in range(1,17)]
S=[[],[("x",0)]]
for n in range(2,17):
    out=[]
    for a in range(1,n//2+1):
        b=n-a;t=w[n-gcd(a,b)]
        P=combinations_with_replacement(S[a],2) if a==b else product(S[a],S[b])
        out.extend(("("+s+q+")",x+y+t) for (s,x),(q,y) in P)
    S.append(out)
def evaluate(shape):
    chars=iter(shape)
    noncherry=[]
    n_cherries=0
    def walk():
        nonlocal n_cherries
        c=next(chars)
        if c=='x':return 1,0
        assert c=='('
        a,m=walk();b,q=walk()
        assert next(chars)==')'
        if a+b==2:
            n_cherries+=1
            return 2,1<<(n_cherries-1)
        noncherry.append((a,m,b,q))
        return a+b,m|q
    assert walk()[0]==16 and next(chars,None) is None
    C=n_cherries
    infinity=10**20
    lower=[[infinity]*9 for _ in range(C+1)]
    for m in range(1<<C):
        s=m.bit_count()
        f=[0]+[infinity]*8
        for a,A,b,B in noncherry:
            cap=min(a-2*(A&m).bit_count(),b-2*(B&m).bit_count())
            c=a+b-gcd(a,b)
            f=[min(f[j-k]+k*D+w[c-k] for k in range(min(j,cap)+1)) for j in range(9)]
        for j in range(9):lower[s][j]=min(lower[s][j],f[j]+C*D)
    return C,lower
sh=[(t,evaluate(t)) for t,c in S[16] if c<=20*D]
assert len(sh)==197
paired=[0]*9; brute=[]
for i,(a,(ca,da)) in enumerate(sh):
    for b,(cb,db) in sh[i:]:
        for s in range(min(ca,cb)+1):
            if max(da[s][cb-s],db[s][ca-s])<=20*D:
                paired[s]+=1
                if s==3:brute.append((a,b))
assert paired==[0,0,0,6,150,1702,6273,3274,78]
assert [t for t,c in S[9] if c<=10*D]==open("n9-shapes").read().splitlines()[1:]
assert [t for t,c in S[9] if c<=12*D]==open("n9-12-shapes").read().splitlines()[1:]
print(len(sh),paired)
```

<!-- file: n16/n9-orbits.cc -->
```cpp
#include <bits/stdc++.h>
using namespace std;
using P=array<int,9>;
struct N{int a,b,l=-1,r=-1,row=-1;};
struct T{vector<N>v;vector<pair<int,int>>sym;int lca[9][9]{};int i=0,leaf=0,j=0;
 int parse(const string&s){int id=v.size(),a=leaf;v.emplace_back();if(s[i++]=='x'){v[id]={a,++leaf};return id;}int row=j++;int ix=i;int x=parse(s);int iy=i;int y=parse(s); if(s.substr(ix,iy-ix)==s.substr(iy,i-iy))sym.push_back({v[x].a,v[y].a});assert(s[i++]==')');v[id]={a,leaf,x,y,row};for(int p=v[x].a;p<v[x].b;p++)for(int q=v[y].a;q<v[y].b;q++)lca[p][q]=lca[q][p]=row;return id;}
 T(const string&s){parse(s);assert(leaf==9&&j==8&&i==(int)s.size());}
};
int literal(const T&L,const T&R,const P&right,int mask){
 int loc[9],p=0;auto l=[&](auto&& self,int j)->void{auto&u=L.v[j];if(u.l<0){loc[u.a]=p++;return;}if(mask>>u.row&1){self(self,u.r);self(self,u.l);}else{self(self,u.l);self(self,u.r);}};l(l,0);
 auto r=[&](auto&&self,int j)->int{auto&u=R.v[j];if(u.l<0)return 0;int h=R.v[u.r].a,x=0;for(int a=u.a;a<h;a++)for(int b=h;b<u.b;b++)x+=loc[right[a]]>loc[right[b]];
 return min(x,(h-u.a)*(u.b-h)-x)+self(self,u.l)+self(self,u.r);};return r(r,0);
}
pair<int,int> calc(const T&L,const T&R,const P&p,int goal){int loc[9];for(int i=0;i<9;i++)loc[p[i]]=i;int a[8][8]{},v[8]{};for(int i=0;i<9;i++)for(int j=i+1;j<9;j++){int k=R.lca[loc[i]][loc[j]],sgn=loc[i]<loc[j]?1:-1;a[L.lca[i][j]][k]+=sgn;v[k]+=sgn;}
 int e=0;for(int x:v)e+=abs(x);int best=e,wm=0;if(e>=goal)return {e,0};
 int m=0;for(int i=1;i<128;i++){int j=__builtin_ctz((unsigned)i),d=(m>>j&1)?2:-2;m^=1<<j;for(int k=0;k<8;k++)if(a[j][k]){e-=abs(v[k]);v[k]+=d*a[j][k];e+=abs(v[k]);}
 if(e>best){best=e;wm=m;}if(e>=goal)return {e,m};}
 return {best,wm};
}
int main(int argc,char**argv){assert(argc==3);size_t n=0;cin>>n;assert(n>0);vector<T>ts;for(size_t i=0;i<n;i++){string s;cin>>s;ts.emplace_back(s);}int goal=stoi(argv[1]), printmax=stoi(argv[2]);long long tries=0,surv=0;int b=100;for(size_t t=0;t<n;t++)for(size_t u=t;u<n;u++){
 P p;iota(p.begin(),p.end(),0);long long pair=0;int best=100;
 do{bool ok=true;for(auto [a,b]:ts[u].sym)if(p[a]>p[b]){ok=false;break;}if(!ok)continue;auto [val,w]=calc(ts[t],ts[u],p,goal);int c=literal(ts[t],ts[u],p,w);assert(c==(36-val)/2 && val%2==0);tries++;
 if(val<goal){++surv;++pair;best=min(best,val);if(b>val){b=val;if(printmax){cout<<"witness "<<t<<' '<<u<<' '<<val<<' '<<w;for(int i:p)cout<<' '<<i;cout<<'\n';}}}
 }while(next_permutation(p.begin(),p.end()));
 cout<<"pair "<<t<<' '<<u<<' '<<pair<<' '<<best<<'\n';
 }cout<<"total "<<tries<<" survivors "<<surv<<" minimum "<<b<<'\n';
}
```

<!-- file: n16/n9-independent.py -->
```python
from pathlib import Path
from math import factorial
D=Path("n9-12-shapes").read_text().splitlines()
assert int(D[0])==len(D)-1==41
def parse(s,order):
    it=iter(order);ch=iter(s)
    def read():
        c=next(ch)
        if c=='x':return next(it)
        assert c=='(';a,b=read(),read();assert next(ch)==')'
        return a,b
    return read()
def sym(s):
    ch=iter(s)
    def p():
        c=next(ch)
        if c=='x':return 'x',0
        assert c=='(';a,x=p();b,y=p();assert next(ch)==')'
        return '('+a+b+')',x+y+(a==b)
    return p()[1]
lines=Path("n9-14-orbits.log").read_text().splitlines()
C=sum((j+1)*factorial(9)//(1<<sym(s)) for j,s in enumerate(D[1:]))
assert C==29897910 and lines[-1]==f'total {C} survivors 0 minimum 100'
assert len(lines)==862
assert [l.split()[:3] for l in lines[:-1]]==[['pair',str(i),str(j)] for i in range(41) for j in range(i,41)]
assert all(l.endswith(' 0 100') for l in lines[:-1])
S='((x(xx))((x(xx))(x(xx))))'
R=[6,1,4,8,5,0,3,7,2]
def layouts(t):
    if isinstance(t,int):return [(t,)]
    a,b=map(layouts,t);return [z for x in a for y in b for z in [x+y,y+x]]
L=layouts(parse(S,range(9))); RR=layouts(parse(S,R))
assert len(L)==len(RR)==256
def mask(x):
    pos={i:j for j,i in enumerate(x)}
    return sum(1<<q for q,(i,j) in enumerate((i,j) for i in range(9) for j in range(i+1,9)) if pos[i]>pos[j])
mm,nn=map(lambda z:list(map(mask,z)),(L,RR))
small=min((a^b).bit_count() for a in mm for b in nn)
assert small==11
print(f'{C} upper-bound matchings, exact 11-crossing witness by 65536 literal layout pairs')
```

<!-- file: n16/contracted-pairs.py -->
```python
from math import gcd,comb
from itertools import combinations_with_replacement,product
from pathlib import Path
from sys import argv
D=65536
w=[0]+[D*k*comb(2*(k//2),k//2)//(1<<(2*(k//2))) for k in range(1,17)]
S=[[],[("x",0)]]
for n in range(2,17):
    out=[]
    for a in range(1,n//2+1):
        b=n-a;t=w[n-gcd(a,b)]
        P=combinations_with_replacement(S[a],2) if a==b else product(S[a],S[b])
        out.extend(("("+s+q+")",x+y+t) for (s,x),(q,y) in P)
    S.append(out)
def evaluate(src):
    chars=iter(src)
    cherries=0
    def r():
        nonlocal cherries
        c=next(chars)
        if c=='x':return 1,0,None
        assert c=='(';a,b=r(),r();assert next(chars)==')'
        n=a[0]+b[0]
        if n==2:
            cherries+=1
            return n,1<<(cherries-1),None
        return n,a[1]|b[1],(a,b)
    T=r()
    assert next(chars,None) is None
    ret=[{} for _ in range(cherries+1)];inf=10**30
    for m in range(1<<cherries):
        s=m.bit_count()
        if s<3 or s>6:continue
        def f(tree):
            n,M,children=tree
            av=n-2*(M&m).bit_count()
            if children is None:return av,[0],("l" if n==1 else ("h" if M&m else "(ll)"))
            a,b=children
            p,A,x=f(a);q,B,y=f(b);t=n-gcd(a[0],b[0])
            z=[inf]*(1+av//2)
            for u,g in enumerate(A):
                for v,h in enumerate(B):
                    for j in range(min(p-2*u,q-2*v)+1):
                        idx=u+v+j
                        z[idx]=min(z[idx],g+h+j*D+w[t-j])
            return av,z,"("+min(x,y)+max(x,y)+")"
        _,z,key=f(T)
        options=ret[s]
        a=[cherries*D+x for x in z]
        if key in options:assert options[key]==a
        options[key]=a
    return cherries,ret
aa=[evaluate(s) for s,x in S[16] if x<=20*D]
assert len(aa)==197
expected=[34,1712,13411,21078]
for s in range(3,7):
    out=set()
    for i,(a,A) in enumerate(aa):
        if a<s:continue
        for b,B in aa[i:]:
            if b<s:continue
            for k,f in A[s].items():
                if len(f)<=b-s or f[b-s]>20*D:continue
                for l,g in B[s].items():
                    if len(g)<=a-s or g[a-s]>20*D:continue
                    out.add((min(k,l),max(k,l)))
    assert len(out)==expected[s-3]
    want=str(len(out))+'\n'+'\n'.join('\n'.join(v) for v in sorted(out))+'\n'
    p=Path(f's{s}-pairs')
    if argv[1:]==['write']:p.write_text(want)
    else:assert p.read_text()==want
    print(s,len(out))
```

<!-- file: n16/verify-contracted-logs.py -->
```python
from pathlib import Path
from math import factorial
E={3:(34,740275200,60215400,9252609,7861738),4:(1712,1656668160,233981055,43493286,38482206),5:(13411,1158710400,226764225,50839075,46344662),6:(21078,364227840,70372665,16341805,15492113)}
for s in range(3,7):
    logs=sorted(Path('.').glob(f'all{s}.*.log'))
    total=int(Path(f's{s}-pairs').read_text().splitlines()[0])
    rows=[]
    assert logs
    for f in logs:
        for l in f.read_text().splitlines():
            z=l.split()
            assert len(z)==7 and z[0]=='P',(f,z)
            rows.append(list(map(int,z[1:])))
    assert sorted(v[0] for v in rows)==list(range(total)),s
    assert all(v[1]==factorial(s)*factorial(16-2*s) and v[1]>=v[2]>=v[3]>=v[4] and v[5]==0 for v in rows)
    receipt=(total,*(sum(v[i] for v in rows) for i in range(1,5)))
    assert receipt==E[s]
    print(s,*receipt)
```

<!-- file: n16/n16-upper49-run.sh -->
```sh
#!/bin/sh
set -eu
cd "$(dirname "$0")"
sh n9-run.sh
python3 -I contracted-pairs.py write
c++ -std=c++20 -O3 weighted-contracted.cc -o weighted-contracted
rm -f all[3-6].[0-4].log
for s in 3 4 5 6; do
 n="$(sed -n '1p' "s$s-pairs")"
 pids=""
 for i in 0 1 2; do
  lo=$((n*i/3)); hi=$((n*(i+1)/3))
  ./weighted-contracted "$lo" "$hi" "$s" <"s$s-pairs" >"all$s.$i.log" &
  pids="$pids $!"
 done
 for p in $pids; do wait "$p"; done
done
python3 -I verify-contracted-logs.py
```

<!-- file: n16/weighted-contracted.cc -->
```cpp
#include <bits/stdc++.h>
using namespace std;
using P=array<int,13>;int N0,H0,goal0,tot0;
struct N{int a,b,l=-1,r=-1,row=-1;};
struct T{vector<N>v;vector<array<int,3>>sym;vector<pair<int,int>>ch;int lca[13][13]{},w[13]{};int i=0,leaf=0,j=0;
 int parse(const string&s){int id=v.size(),a=leaf;v.emplace_back();char c=s[i++];if(c!='('){assert(c=='h'||c=='l');w[a]=c=='h'?2:1;v[id]={a,++leaf};return id;}int row=j++,ix=i;int x=parse(s),iy=i;int y=parse(s);
 if(s.substr(ix,iy-ix)==s.substr(iy,i-iy))sym.push_back({a,v[y].a,leaf});
 if(leaf-a==2&&w[a]==1&&w[a+1]==1)ch.emplace_back(a,a+1);
 assert(s[i++]==')');v[id]={a,leaf,x,y,row};for(int p=v[x].a;p<v[x].b;p++)for(int q=v[y].a;q<v[y].b;q++)lca[p][q]=lca[q][p]=row;return id;}
 T(const string&s){parse(s);assert(leaf==N0&&j==N0-1&&i==(int)s.size()&&count(w,w+N0,2)==H0);}
};
int literal(const T&L,const T&R,const P&right,int mask){
 int loc[13],p=0;auto l=[&](auto&& self,int j)->void{auto&u=L.v[j];if(u.l<0){loc[u.a]=p++;return;}if(mask>>u.row&1){self(self,u.r);self(self,u.l);}else{self(self,u.l);self(self,u.r);}};l(l,0);
 auto r=[&](auto&&self,int j)->int{auto&u=R.v[j];if(u.l<0)return 0;int h=R.v[u.r].a,x=0,y=0;for(int a=u.a;a<h;a++)for(int b=h;b<u.b;b++){int z=R.w[a]*R.w[b];y+=z;x+=(loc[right[a]]>loc[right[b]])*z;}
 return min(x,y-x)+self(self,u.l)+self(self,u.r);};return r(r,0);
}
pair<int,int> calc(const T&L,const T&R,const P&p,int goal){int loc[13];for(int i=0;i<N0;i++)loc[p[i]]=i;int a[12][12]{},v[12]{};for(int i=0;i<N0;i++)for(int j=i+1;j<N0;j++){int k=R.lca[loc[i]][loc[j]],sgn=loc[i]<loc[j]?1:-1,up=sgn*L.w[i]*L.w[j];a[L.lca[i][j]][k]+=up;v[k]+=up;}
 int e=0;for(int x:v)e+=abs(x);int best=e,wm=0;if(e>=goal)return {e,0};
 int m=0;for(int i=1;i<(1<<(N0-2));i++){int j=__builtin_ctz((unsigned)i),d=(m>>j&1)?2:-2;m^=1<<j;for(int k=0;k<12;k++)if(a[j][k]){e-=abs(v[k]);v[k]+=d*a[j][k];e+=abs(v[k]);}
 if(e>best){best=e;wm=m;}if(e>=goal)return {e,m};}
 return {best,wm};
}
int main(int argc,char**argv){assert(argc==4);int lo=stoi(argv[1]),hi=stoi(argv[2]),n;H0=stoi(argv[3]);assert(H0>=3&&H0<=6);N0=16-H0;tot0=120-H0;int goal=tot0-98;cin>>n;assert(n>0&&hi<=n);int all=0;
for(int id=0;id<n;id++){
 string a,b;cin>>a>>b;if(id<lo||id>=hi)continue;T L(a),R(b);
 vector<int> LH,LL,RH,RL;for(int i=0;i<N0;i++){(L.w[i]==2?LH:LL).push_back(i);(R.w[i]==2?RH:RL).push_back(i);}
 bool lc[13][13]{};for(auto [a,b]:L.ch)lc[a][b]=lc[b][a]=true;
 P p{};long long raw=0,rc=0,lc0=0,s3=0,win=0;
 do{for(int i=0;i<H0;i++)p[RH[i]]=LH[i];
  do{for(int i=0;i<N0-H0;i++)p[RL[i]]=LL[i];raw++;
   bool ok=true;for(auto [a,b,c]:R.sym)if(p[a]>p[b]){ok=false;break;}if(!ok)continue;rc++;
   for(auto [a,b,c]:L.sym){int v=0;for(int i=0;i<N0;i++)if(int x=p[i];a<=x&&x<c){v=x;break;}if(v>=b){ok=false;break;}}if(!ok)continue;lc0++;
   for(auto [a,b]:R.ch)if(lc[p[a]][p[b]]){ok=false;break;}if(!ok)continue;s3++;
   auto [v,w]=calc(L,R,p,goal);int c=literal(L,R,p,w);assert(c==(tot0-v)/2&&(v%2)==(tot0%2));
   if(v<goal){win++;cout<<"WITNESS "<<id<<' '<<c<<' '<<a<<' '<<b;for(int i=0;i<N0;i++)cout<<' '<<p[i];cout<<endl;}
  }while(next_permutation(LL.begin(),LL.end()));
 }while(next_permutation(LH.begin(),LH.end()));
 long long expected=1;for(int i=2;i<=H0;i++)expected*=i;for(int i=2;i<=N0-H0;i++)expected*=i;assert(raw==expected&&rc*(1LL<<R.sym.size())==raw);cout<<"P "<<id<<' '<<raw<<' '<<rc<<' '<<lc0<<' '<<s3<<' '<<win<<endl;all++;
}
assert(all==hi-lo);}
```

<!-- file: n10/n10-run.sh -->
```sh
#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -I n10-pairs.py write
c++ -std=c++20 -O3 weighted10.cc -o weighted10
for s in 0 1 2 3 4 5;do
 n=$(sed -n '1p' "s$s-pairs")
 ./weighted10 0 "$n" "$s" <"s$s-pairs" >"bound15.$s.log"
done
python3 -I independent10.py
```

<!-- file: n10/n10-pairs.py -->
```python
from math import gcd,comb
from itertools import combinations_with_replacement,product
from pathlib import Path
from sys import argv
D=65536
w=[0]+[D*k*comb(2*(k//2),k//2)//(1<<(2*(k//2))) for k in range(1,11)]
S=[[],[("x",0)]]
for n in range(2,11):
    out=[]
    for a in range(1,n//2+1):
        b=n-a;t=w[n-gcd(a,b)]
        P=combinations_with_replacement(S[a],2) if a==b else product(S[a],S[b])
        out.extend(("("+s+q+")",x+y+t) for (s,x),(q,y) in P)
    S.append(out)
def evaluate(src):
    chars=iter(src)
    cherries=0
    def r():
        nonlocal cherries
        c=next(chars)
        if c=='x':return 1,0,None
        assert c=='(';a,b=r(),r();assert next(chars)==')'
        n=a[0]+b[0]
        if n==2:
            cherries+=1
            return n,1<<(cherries-1),None
        return n,a[1]|b[1],(a,b)
    T=r()
    assert next(chars,None) is None
    ret=[{} for _ in range(cherries+1)];inf=10**30
    for m in range(1<<cherries):
        s=m.bit_count()
        if s<0 or s>5:continue
        def f(tree):
            n,M,children=tree
            av=n-2*(M&m).bit_count()
            if children is None:return av,[0],("l" if n==1 else ("h" if M&m else "(ll)"))
            a,b=children
            p,A,x=f(a);q,B,y=f(b);t=n-gcd(a[0],b[0])
            z=[inf]*(1+av//2)
            for u,g in enumerate(A):
                for v,h in enumerate(B):
                    for j in range(min(p-2*u,q-2*v)+1):
                        idx=u+v+j
                        z[idx]=min(z[idx],g+h+j*D+w[t-j])
            return av,z,"("+min(x,y)+max(x,y)+")"
        _,z,key=f(T)
        options=ret[s]
        a=[cherries*D+x for x in z]
        if key in options:assert options[key]==a
        options[key]=a
    return cherries,ret
aa=[evaluate(s) for s,x in S[10] if x<=13*D]
assert len(aa)==59
expected=[5,289,2739,3832,604,6]
for s in range(6):
    out=set()
    for i,(a,A) in enumerate(aa):
        if a<s:continue
        for b,B in aa[i:]:
            if b<s:continue
            for k,f in A[s].items():
                if len(f)<=b-s or f[b-s]>13*D:continue
                for l,g in B[s].items():
                    if len(g)<=a-s or g[a-s]>13*D:continue
                    out.add((min(k,l),max(k,l)))
    assert len(out)==expected[s]
    want=str(len(out))+'\n'+'\n'.join('\n'.join(v) for v in sorted(out))+'\n'
    p=Path(f's{s}-pairs')
    if argv[1:]==['write']:p.write_text(want)
    else:assert p.read_text()==want
    print(s,len(out))
```

<!-- file: n10/weighted10.cc -->
```cpp
#include <bits/stdc++.h>
using namespace std;
using P=array<int,13>;int N0,H0,goal0,tot0;
struct N{int a,b,l=-1,r=-1,row=-1;};
struct T{vector<N>v;vector<array<int,3>>sym;vector<pair<int,int>>ch;int lca[13][13]{},w[13]{};int i=0,leaf=0,j=0;
 int parse(const string&s){int id=v.size(),a=leaf;v.emplace_back();char c=s[i++];if(c!='('){assert(c=='h'||c=='l');w[a]=c=='h'?2:1;v[id]={a,++leaf};return id;}int row=j++,ix=i;int x=parse(s),iy=i;int y=parse(s);
 if(s.substr(ix,iy-ix)==s.substr(iy,i-iy))sym.push_back({a,v[y].a,leaf});
 if(leaf-a==2&&w[a]==1&&w[a+1]==1)ch.emplace_back(a,a+1);
 assert(s[i++]==')');v[id]={a,leaf,x,y,row};for(int p=v[x].a;p<v[x].b;p++)for(int q=v[y].a;q<v[y].b;q++)lca[p][q]=lca[q][p]=row;return id;}
 T(const string&s){parse(s);assert(leaf==N0&&j==N0-1&&i==(int)s.size()&&count(w,w+N0,2)==H0);}
};
int literal(const T&L,const T&R,const P&right,int mask){
 int loc[13],p=0;auto l=[&](auto&& self,int j)->void{auto&u=L.v[j];if(u.l<0){loc[u.a]=p++;return;}if(mask>>u.row&1){self(self,u.r);self(self,u.l);}else{self(self,u.l);self(self,u.r);}};l(l,0);
 auto r=[&](auto&&self,int j)->int{auto&u=R.v[j];if(u.l<0)return 0;int h=R.v[u.r].a,x=0,y=0;for(int a=u.a;a<h;a++)for(int b=h;b<u.b;b++){int z=R.w[a]*R.w[b];y+=z;x+=(loc[right[a]]>loc[right[b]])*z;}
 return min(x,y-x)+self(self,u.l)+self(self,u.r);};return r(r,0);
}
pair<int,int> calc(const T&L,const T&R,const P&p,int goal){int loc[13];for(int i=0;i<N0;i++)loc[p[i]]=i;int a[12][12]{},v[12]{};for(int i=0;i<N0;i++)for(int j=i+1;j<N0;j++){int k=R.lca[loc[i]][loc[j]],sgn=loc[i]<loc[j]?1:-1,up=sgn*L.w[i]*L.w[j];a[L.lca[i][j]][k]+=up;v[k]+=up;}
 int e=0;for(int x:v)e+=abs(x);int best=e,wm=0;if(e>=goal)return {e,0};
 int m=0;for(int i=1;i<(1<<(N0-2));i++){int j=__builtin_ctz((unsigned)i),d=(m>>j&1)?2:-2;m^=1<<j;for(int k=0;k<12;k++)if(a[j][k]){e-=abs(v[k]);v[k]+=d*a[j][k];e+=abs(v[k]);}
 if(e>best){best=e;wm=m;}if(e>=goal)return {e,m};}
 return {best,wm};
}
int main(int argc,char**argv){assert(argc==4);int lo=stoi(argv[1]),hi=stoi(argv[2]),n;H0=stoi(argv[3]);assert(H0>=0&&H0<=5);N0=10-H0;tot0=45-H0;int goal=tot0-30;cin>>n;assert(n>0&&hi<=n);int all=0;
for(int id=0;id<n;id++){
 string a,b;cin>>a>>b;if(id<lo||id>=hi)continue;T L(a),R(b);
 vector<int> LH,LL,RH,RL;for(int i=0;i<N0;i++){(L.w[i]==2?LH:LL).push_back(i);(R.w[i]==2?RH:RL).push_back(i);}
 bool lc[13][13]{};for(auto [a,b]:L.ch)lc[a][b]=lc[b][a]=true;
 P p{};long long raw=0,rc=0,lc0=0,s3=0,win=0;
 do{for(int i=0;i<H0;i++)p[RH[i]]=LH[i];
  do{for(int i=0;i<N0-H0;i++)p[RL[i]]=LL[i];raw++;
   bool ok=true;for(auto [a,b,c]:R.sym)if(p[a]>p[b]){ok=false;break;}if(!ok)continue;rc++;
   for(auto [a,b,c]:L.sym){int v=0;for(int i=0;i<N0;i++)if(int x=p[i];a<=x&&x<c){v=x;break;}if(v>=b){ok=false;break;}}if(!ok)continue;lc0++;
   for(auto [a,b]:R.ch)if(lc[p[a]][p[b]]){ok=false;break;}if(!ok)continue;s3++;
   auto [v,w]=calc(L,R,p,goal);int c=literal(L,R,p,w);assert(c==(tot0-v)/2&&(v%2)==(tot0%2));
   if(v<goal){win++;cout<<"WITNESS "<<id<<' '<<c<<' '<<a<<' '<<b;for(int i=0;i<N0;i++)cout<<' '<<p[i];cout<<endl;}
  }while(next_permutation(LL.begin(),LL.end()));
 }while(next_permutation(LH.begin(),LH.end()));
 long long expected=1;for(int i=2;i<=H0;i++)expected*=i;for(int i=2;i<=N0-H0;i++)expected*=i;assert(raw==expected&&rc*(1LL<<R.sym.size())==raw);cout<<"P "<<id<<' '<<raw<<' '<<rc<<' '<<lc0<<' '<<s3<<' '<<win<<endl;all++;
}
assert(all==hi-lo);}
```

<!-- file: n10/independent10.py -->
```python
from pathlib import Path
from math import factorial
x='(((xx)(x(xx)))((xx)(x(xx))))'
y='(((xx)(xx))((xx)((xx)(xx))))'
R=[3,5,9,0,2,8,4,6,7,1]
def orders(shape,lab):
    c=iter(shape);q=iter(lab)
    def visit():
        a=next(c)
        if a=='x':return [(next(q),)]
        assert a=='(';l,r=visit(),visit();assert next(c)==')'
        return [z for x in l for y in r for z in (x+y,y+x)]
    a=visit();assert next(c,None) is None and next(q,None) is None
    return a
def b(a):
    p={i:j for j,i in enumerate(a)}
    return sum(1<<k for k,(i,j) in enumerate((i,j)for i in range(10)for j in range(i+1,10))if p[i]>p[j])
a,c=list(map(b,orders(x,range(10)))),list(map(b,orders(y,R)))
assert len(a)==len(c)==512 and min((i^j).bit_count() for i in a for j in c)==15
print('Exact 15-crossing witness verified across 262144 literal layout pairs.')
totals=[]
for s in range(6):
    P=int(Path(f's{s}-pairs').read_text().splitlines()[0]); rows=[t.split() for t in Path(f'bound15.{s}.log').read_text().splitlines()]
    assert len(rows)==P and all(len(z)==7 and z[0]=='P' for z in rows)
    v=[list(map(int,q[1:])) for q in rows]
    assert sorted(z[0] for z in v)==list(range(P))
    assert all(a==factorial(s)*factorial(10-2*s) and a>=b>=c>=d and r==0 for _,a,b,c,d,r in v)
    totals.append(sum(z[4] for z in v))
print('Exact upper-bound checked representative counts:',totals,sum(totals))
```

<!-- end of executable appendix -->
