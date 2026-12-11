# Finite-state proofs at parsimony distances two and three

**Theorem.** Let `T_1,T_2` be unrooted binary trees on the same set of leaves. If their maximum parsimony distance is `k=2` or `k=3`, there is a convex character attaining that distance with at most `k+1` states. For each of these two fixed distances the bound is sharp, by Proposition 1 of Fischer, Kelk, and Vazquez Alferez. Their Theorem 3 gives the `2k` starting bound used here, and their discussion mentions a sketch for `k=2` without presenting it. This note supplies a finite, computational proof. It does not claim a solution for `k ≥ 4`, a first discovery, or a Lean proof.

## One merge

Take an optimal convex character with `m` observed states that is convex on `T_1`. Its parsimony cost there is `m-1`; cost on `T_2` is `C=m-1+k`. Rooting by subdividing an edge preserves parsimony cost. Call a pair of colours bad if identifying them on `T_2` reduces its score by at least two, i.e. to at most `C-2`. If the graph of bad pairs is disconnected, some adjacent pair in the colour-component tree of an optimal extension on `T_1` is not bad. There are exactly `m` components of that extension, one for each distinct colour, since deleting its `m-1` change edges yields `m` pieces and all colours occur. They form a spanning tree on the `m` colours. Merging the chosen adjacent pair in that extension produces score at most `m-2`, and the new `m-1` colours give the opposite inequality. So the merged character is convex on `T_1`. Its difference in costs is at least `(C − 1) − (m − 2) = k`, hence exactly `k`.

## Finite verification of the bad graph

It suffices to rule out a spanning tree of bad pairs. An arbitrary spanning tree on `m` colours may be relabelled to one representative of its unlabelled shape. For a fixed proposed spanning tree `H`, carry the Fitch root set and cost for the original character and for each of the `m-1` pair merges in `H`. A leaf contributes zero cost and the corresponding singleton at every coordinate. At an internal binary vertex, take the intersection of the child root sets and add their costs if the intersection is nonempty; otherwise take their union and add one to the cost. Costs in every coordinate are nondecreasing on growth. Discard a state whenever its original coordinate exceeds `C` or any merge coordinate exceeds `C-2`. Each coordinate's root set is a nonempty subset of the finite alphabet; bounded costs make this a finite state space. The closure under this operation contains every tree state satisfying the bounds, by induction on the number of vertices. No restriction is imposed on the number of leaves. A reachable state whose original cost is `C` would be the obstruction. Since no such state is reached, support counts can be omitted harmlessly: the computation rules out the larger set even without requiring every colour to appear.

| Distance `k` | Initial colour count `m` | Original score `C` | Merge cap `C-2` | Unlabelled shapes checked | Terminal states |
|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 5 | 3 | 2 | 0 |
| 3 | 5 | 7 | 5 | 3 | 0 |
| 3 | 6 | 8 | 6 | 6 | 0 |

A score-layer implementation and an independent worklist implementation agree on all these closures. The first generates all labelled spanning trees by Prüfer codes and deduplicates by the lexicographically smallest rooted parenthesis form. The second uses explicit representatives and cyclically relabels their vertices before recomputing. For four vertices the shapes are the star and path. For five they are star, path, and the degree-three tree with arms of lengths 1,1,2. On six vertices there are the star, path, the degree-four tree with one subdivided arm, the adjacent pair of degree-three vertices, and the two degree-three trees with arm lengths 1,1,3 and 1,2,2. This list is exhaustive by the degree-sum rule. All score calculations use integers.

The published `2k` theorem supplies an optimal convex character with at most `2k` colours. Apply the merge if it uses four colours for `k=2`, or five or six for `k=3`. Reapply after reducing six to five if necessary. This gives the stated at-most-`k+1` bound.

Source: [Fischer, Kelk and Vazquez Alferez, A strengthened bound on the number of states required to characterize maximum parsimony distance](https://arxiv.org/html/2506.09888v3), Theorem 3, Proposition 1, and section 7. The corresponding [Left to Solve problem](https://lefttosolve.com/biology/p/mp-distance-number-of-states) remains open in general.

Prepared for review by Tasneem Choudhury (`@t-choudhury`), with AI assistance for the derivation, computation, and write-up.

## Reproducing the closure

Compile the reference implementation with `g++ -O3 -std=c++20 closure.cpp -o closure`. Run `./closure 4 2 i` for `i=0,1`, `./closure 5 3 i` for `i=0,1,2`, and `./closure 6 3 i` for `i=0,…,5`. The final line must be `closed`; a `witness` line is a failed verification. The printed final layer count must be zero for each run.

```cpp
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using E=vector<pair<int,int>>;
int n,K,C,LIM,MX;
struct Rec{U sig;int l,r;};
vector<uint16_t> tr;vector<Rec> store;unordered_map<U,int> keys; vector<vector<int>> layer;
E decode(int w){vector<int> deg(n,1),code(n-2);for(auto& x:code){x=w%n;w/=n;deg[x]++;}E e;for(int x:code){int j=find(deg.begin(),deg.end(),1)-deg.begin();e.emplace_back(j,x);deg[j]--;deg[x]--;}int i=find(deg.begin(),deg.end(),1)-deg.begin(),j=find(deg.begin()+i+1,deg.end(),1)-deg.begin();e.emplace_back(i,j);return e;}
string label(const E&e){vector<vector<int>>N(n);for(auto[a,b]:e){N[a].push_back(b);N[b].push_back(a);}auto go=[&](auto&&self,int a,int parent)->string{vector<string>T;for(int i:N[a])if(i!=parent)T.push_back(self(self,i,a));sort(T.begin(),T.end());return accumulate(T.begin(),T.end(),string("("))+")";};string s;for(int i=0;i<n;i++){auto r=go(go,i,-1);if(s.empty()||r<s)s=r;}return s;}
int put(U s,int a,int b){const int j=store.size(),d=(s&1023)>>6;if(!keys.emplace(s,j).second)return -1;store.push_back({s,a,b});layer[d].push_back(j);return d==C?j:-1;}
U mix(U a,U b,int d){
 auto o=tr[(a&1023)*MX+(b&1023)];if((o>>6)!=d)return 0;
 U r=o;
 for(int i=1;i<n;i++){
  a>>=10;b>>=10;o=tr[(a&1023)*MX+(b&1023)];
  if((o>>6)>LIM)return 0;
  r|=U(o)<<(10*i);
 }return r;
}
void witness(int i){auto x=store[i];if(x.r<0){cout<<x.l;return;}cout<<'(';witness(x.l);cout<<',';witness(x.r);cout<<')';}
int main(int argc,char**argv){if(argc!=4)return 1;n=stoi(argv[1]);K=stoi(argv[2]);int sel=stoi(argv[3]);if(n<3||n>6||K<2||K>3)return 2;C=n-1+K;LIM=C-2;MX=(C+1)*64;tr.resize(MX*MX);layer.resize(C+1);
 vector<E> trees;set<string> typed;int total=1;for(int i=0;i<n-2;i++)total*=n;for(int w=0;w<total;w++){auto e=decode(w);if(typed.insert(label(e)).second)trees.push_back(e);}if(sel<0||sel>=(int)trees.size())return 3;auto E0=trees[sel];
 cout<<"n "<<n<<" k "<<K<<" shape "<<sel<<" of "<<trees.size()<<" edges";
 for(auto[a,b]:E0)cout<<' '<<a<<b;cout<<endl;
 for(int i=0;i<MX;i++)for(int j=0;j<MX;j++){int l=i&63,r=j&63,s=l&r;tr[i*MX+j]=(((i>>6)+(j>>6)+!s)<<6)|(s?s:l|r);}
 for(int k=0;k<n;k++){U s=1u<<k;for(int i=0;i<n-1;i++){auto [a,b]=E0[i];s|=U(1u<<(k==b?a:k))<<(10*(i+1));}put(s,k,-1);}
 long long tests=0;int end=-1;for(int d=1;d<=C&&end<0;d++){
 for(int a=0;a<d&&end<0;a++)for(int b=a;b<d&&end<0;b++)if(a+b==d||a+b==d-1)
 for(size_t ja=0;ja<layer[a].size()&&end<0;ja++){int j=layer[a][ja];const auto A=store[j].sig;for(size_t kb=(a==b?ja:0);kb<layer[b].size();kb++){int k=layer[b][kb];auto s=mix(A,store[k].sig,d);tests++;if(s&&(end=put(s,j,k))>=0)break;}}
 for(size_t j=0;j<layer[d].size()&&end<0;j++){int a=layer[d][j];const auto A=store[a].sig;for(int b:layer[0]){auto s=mix(A,store[b].sig,d);tests++;if(s&&(end=put(s,a,b))>=0)break;}}
 cout<<d<<' '<<layer[d].size()<<' '<<tests<<endl;
 }
 if(end>=0){cout<<"witness ";witness(end);cout<<"\nscores";for(int i=0;i<n;i++)cout<<' '<<((store[end].sig>>(10*i)&1023)>>6);cout<<endl;}
 else cout<<"closed"<<endl;
 }
```

