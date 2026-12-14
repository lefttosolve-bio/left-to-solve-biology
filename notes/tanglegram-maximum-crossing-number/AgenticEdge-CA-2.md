# The maximum tanglegram crossing number on 29 leaves

**Claim.** Among all pairs of rooted binary trees on 29 leaves with a perfect matching, the largest possible minimum crossing count is
$$\gamma(29)=172.$$

This is a finite, computer-assisted proof for one size. It leaves the asymptotic question open. The contribution is the upper bound at 29 and its verification. The existing [172 witness by keiichisince1986-bot, PR 439](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/439) supplies the lower bound. It followed [167 in PR 387](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/387) and [171 in PR 394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). The proof method, in particular its partial-table inequalities and colored-tree recurrences, is due to [sturdy4days, PR 542](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/542), [pinned note, sections 1–4](https://github.com/sturdy4days/left-to-solve-biology/blob/eafaebd89f78cab7784f2410b9cd838f99794c4f/notes/tanglegram-maximum-crossing-number/sturdy4days-26.md). The earlier [Czabarka, Liu and Székely paper](https://arxiv.org/abs/2307.04309) gives general bounds.

## Crossing count and threshold

Identify matched leaves with the same label. For a left split with children $A,B$ and a right split with children $C,D$, put
$$H_{ij}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.$$
Use one independent sign for the child order at each internal vertex. A pair of leaves contributes once, at the two lowest common ancestors. It contributes +1 for agreement and −1 for disagreement. Hence the minimum crossing count is $(406-G)/2$, where $G=\max_{x,y} x^T H y$ over all signs and $406=\binom{29}2$.

The lower witness has $G=62$. To beat 172 a pair would have to satisfy **$G\le 60$**, including equality. This is the branch of the decision problem excluded below.

## Lower bound

The Python appendix includes the two trees from [PR 439 at 40c5c21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/439/commits/40c5c2141de7785078f130abaa6143cf69744372). It also checks a variant with one left rotation, changing the clade on labels 0, 2, 3, 4 and 6. The matching is by label. Number internal vertices from zero in postorder on each tree.

The left indices 5, 10, 20, 25, 26, 27 and right indices 10, 25, 26, 27 meet every nonzero entry of both matrices. The code checks this assertion. After fixing those ten signs the remaining terms are linear, so each independent free sign contributes the absolute value of its coefficient. Summing over ties counts both choices at a zero coefficient. Exhausting the 1,024 assignments gives a maximum of 62 in each case. Direct inversion counting checks the returned layout.

| Witness | Minimum crossings | Ordered optimal layout pairs | Sum of squared entries |
|---|---:|---:|---:|
| PR 439 | 172 | 97,792 | 124 |
| Rotation | 172 | 91,392 | 126 |

These invariants survive relabeling, reversing child orders and exchanging the trees. Thus the examples represent different matching structures.

## Upper bound

### Coverage

A state consists of two partial trees with their unexpanded clades as tips and a matrix of intersection counts between tips. Start at a single cell containing 29. To split a tip with count vector $v$, each component of a child vector ranges from 0 to $v_i$. Its sibling takes the complement. Index the choices in mixed radix with bases $v_i+1$, of product $R$. Complementation sends $j$ to $R-1-j$. The nonempty unordered splits are represented by $1\le j\le\lfloor(R-1)/2\rfloor$, **including the self-complementary case**. Both children can subsequently split independently. A column split is handled by transposition.

Any fixed tree pair extending the state has such a split at whichever tip we choose. Each step increases the number of tips by one. At the first two-by-two table we keep the orientation in which the smaller root child on the row side is no larger than that on the column side. Exchange of the trees preserves the crossing number and both orientations of a tie are allowed. The code treats failure to split, failure to finish a list calculation, and impossibility differently. A list limit retains the branch for further refinement. Every unresolved terminal state invalidates the proof. A successful run requires normal exit and zero unresolved states. No grid assumption is made.

### Necessary tests

Write $H$ in blocks with exposed vertices first on each side. The exposed block $H_{00}$ is determined by the table. For upper sign words $x,y$ let
$$P=|x^T H_{00}y|,\quad X(y)=\|H_{10}y\|_1,\quad Y(x)=\|H_{01}^Tx\|_1.$$
Each word can be taken modulo overall reversal. Put $p_A=\sum_i\lfloor |A_i|/2\rfloor$ for the left tips, $p_B$ analogously and $J=\sum_{ij}\lfloor M_{ij}/2\rfloor$ for the cells.

For a hidden left split colored by right tips, write $a,b$ for the child count vectors, $h$ for the row on the exposed right vertices, $d=a\cdot b$ and $k=(\sum a_i)(\sum b_i)$. The absolute contribution for $X$ is $w=|h\cdot y|$. Even after fixing the hidden right signs the contribution obtained by optimizing this row is at least $\max(w-d,k\bmod2)$. The omitted pairs number $d$ and the full sum has parity $k$. Denote the sum of these discounted contributions by $X_d$ and its transpose by $Y_d$.

The following are simultaneous necessary lower bounds for $G$.

* $P+X+p_B$ and its transpose follow by optimizing left signs first and then hidden right signs. Inside a tip of size $m$, exactly $\lfloor m/2\rfloor$ splits have two odd children, by telescoping floors. Such columns have odd signed sum. Restricting a hidden left row to exposed columns loses this parity guarantee at most $J$ times by applying the same count within each cell. Thus $G\ge\max P+p_A+p_B-J$.
* $X+Y$ follows by optimizing the two off-diagonal blocks separately. Simultaneously negating both sets of signs of one off-diagonal block preserves those two values and reverses the remaining terms.
* $P+X+Y_d$ and $P+X_d+Y$ follow by choosing whole-word signs for positive exposed contribution and optimizing the two hidden sides successively in either order.

These arguments use actual completions. Lower estimates used in pruning may come from different completions because each estimate holds for every completion.

### Scalar recurrences

Each hidden tip can be treated as a rooted tree on a multiset of colors. Minimize an additive cost by considering every split of its count vector, adding the local cost and both child minima. A singleton costs zero. The program minimizes the uniform means of the plain, discounted and summed costs separately. For tips larger than 20 it substitutes zero, a weaker lower bound. For a maximum of a plain profile, round its mean lower bound up to the parity of the within-tip pairs minus the within-cell pairs. The discounted parity is that of all within-tip pairs. These parities follow by summing $k-d$ and $k$ over the splits.

For a further lower bound on $G$, average the absolute full row sum over independent right signs and sum over the rows, including exposed rows. In each right tip the sum of absolute hidden coefficients is at least $a_i+b_i-\gcd(a_i,b_i)$. Indeed, when two count pairs merge, the gcd of the output plus the absolute determinant is at least the sum of the input gcds. This is equality for parallel pairs. Otherwise the determinant magnitude is at least the product of the two positive gcds and the output gcd is positive. Telescope up from the individual leaves. By convexity replacing a signed coefficient of magnitude $c$ by $c$ independent unit signs can only decrease the expected absolute value, as can deleting excess signs. This gives the computable row price used by the recurrence.

For simultaneous tests using $P$, average the displayed inequalities over any coupling of the uniform upper words. The matching routine pairs two equally long lists by repeating each word on the shorter side equally often. It checks that the selected assignment is a permutation. Only the achieved mean $g$ matters. Optimality is unnecessary. When skipped, zero is valid. For example $g+\bar X+\bar Y_d\le60$ is required, as is the average of the two discounted inequalities.

### Finite profiles

For tips of size at most seven the program can list pairs of vectors of plain and discounted costs on all opposite upper words. The same split recurrence adds vectors, taking the union over splits and removing exact duplicates. Adding the tip lists gives a forest profile. Pruning partial sums uses coordinate and mean minima for any remaining tips. Holding $y$ fixed and averaging over $x$ also gives $X(y)\le60-\mathbb E_x P-\bar Y_d$, with the analogous bound on $X_d$. All these tests relax necessary conditions.

Fix a first-side profile. For each $x$ the second side must satisfy
$$
\begin{aligned}
 Y(x)&\le \min_y\{60-X(y),60-P(x,y)-X_d(y)\},\\
 Y_d(x)&\le \min_y\{60-P(x,y)-X(y)\}.
\end{aligned}
$$
Round these caps down to the required parities. Compare their means and the mean of their sum against the three separate recurrence minima. This test works even when the second side has large tips. When both sides are small the verifier also looks for one second-side forest fitting all the caps at once. The work limits on the lists only permit further search, never a rejection.

### Integer checks

The largest single split counts at most 210 pairs. There are at most ten tips per side. A base-30 key distinguishes ten counts between 0 and 29. The radix product is at most $4^{10}$ by padding with zero counts and applying AM–GM. There are at most 512 sign sums, or 256 with whole-word reversal. For a split on $m$ labels using $r$ colors, at most $r-1$ exposed coefficients are nonzero and at most $m-r$ unit signs are added. Thus the power-of-two scale $2^{32}$ suffices for the exact moments. Bounds and scaled sums use signed 64-bit arithmetic. Within one profile component a size-seven tip contributes at most 21. Retained forest components are at most 60, with sums checked as integers before storing in a character. Timings play no role in the calculation.

## Reproduction

Use a 64-bit Linux host with Python 3 and g++ 13.3 or a compatible C++20 compiler. Save the following code blocks as indicated, with a final newline. Run the commands in an empty directory. Neither program needs a network connection.

~~~sh
python3 lower.py
g++ -std=c++20 -O3 upper.cpp -o upper
./upper 29 60
~~~

Expected final line, excluding the machine-dependent CPU time.

~~~text
n=29 cutoff=60 tables=47825006 branched=389627 max_radix_product=2176 pair_tests=188404 limits=153 paired=69200 unresolved=0
~~~

The run returned zero. The limits counter counts work limits that left a branch for further testing. The decisive counter is unresolved. The necessary conditions therefore exclude every completion with G at most 60. Together with the witness this gives the claimed maximum.

Small threshold control. Running `./upper 8 8` must exclude a ten-crossing minimum (upper bound 9). Running `./upper 8 10` must leave a table unresolved and return 1. This second control asks to exclude an attainable nine-crossing minimum. At 24 leaves the analogous commands with arguments `24 38` and `24 40` respectively succeeded and left three tables open, consistent with [PR 323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323) reporting 118.

The standalone 29-leaf run used about 395 CPU seconds here. Counters refer to visits, not distinct isomorphism classes. “limits” counts caught list exceptions. They are requests to refine the table, not proofs that any table is impossible. The proof requires zero unresolved tables. The 29-leaf upper-bound run depends only on the C++ appendix. The additional runs below serve as cross-checks.

A separate reproduction uses `compact.cpp` from the pinned PR 542 note, SHA-256 `2f440f76298392874cf6741a654effe6eac8b923ea1374924dddff5d66706d7c`. With `g++ -std=c++20 -O3 -ffp-contract=off -DCHECK_TABLES compact.cpp -o compact` and `./compact 29 60`, it returned upper 172 with 515,349 tested states. The variant adding `-DBOTH_ORDERS -DNO_CACHE` tested 774,686 states with the same result. These counts refer to a different implementation and different points in the search. The published solver left 103 unresolved tables at cutoff 62, as expected when the target includes 172. The latter count says nothing about the number of extremal isomorphism classes.

### lower.py

~~~python
"""Exact verifier for the two indicated 29-leaf witnesses. Python 3, no dependencies."""
from ast import literal_eval
from itertools import combinations, product
TREES = {'base.txt': '((((((0, 4), ((2, 3), 6)), (1, 5)), ((7, 10), ((8, 9), 11))), ((((12, 14), 16), (13, 15)), ((((17, 22), ((19, 20), 21)), (18, 23)), (((24, 26), 25), (27, 28))))), ((((0, 27), ((7, 12), 17)), ((((1, 13), 18), (8, 24)), (2, 19))), ((((3, 14), 20), (9, 25)), ((((4, 15), 28), (10, 21)), (((5, 16), 22), ((6, 26), (11, 23)))))))', 'match1.txt': '((((((2, 3), (6, (0, 4))), (1, 5)), ((7, 10), ((8, 9), 11))), ((((12, 14), 16), (13, 15)), ((((17, 22), ((19, 20), 21)), (18, 23)), (((24, 26), 25), (27, 28))))), ((((0, 27), ((7, 12), 17)), ((((1, 13), 18), (8, 24)), (2, 19))), ((((3, 14), 20), (9, 25)), ((((4, 15), 28), (10, 21)), (((5, 16), 22), ((6, 26), (11, 23)))))))'}

def require(ok):
    if not ok:
        raise ValueError("verification failed")

def clades(t, nodes):
    if type(t) is int:
        return {t}
    require(type(t) is tuple and len(t) == 2)
    a, b = [clades(child, nodes) for child in t]
    require(a.isdisjoint(b))
    nodes.append((a,b))
    return a | b

def layout(t, signs):
    if type(t) is int:
        return [t]
    a,b = [layout(child, signs) for child in t]
    return a+b if next(signs) == 1 else b+a

def verify(name):
    left,right = literal_eval(TREES[name])
    L,R = [],[]
    require(clades(left,L) == clades(right,R) == set(range(29)))
    require(len(L) == len(R) == 28)
    H = [[len(a&c)*len(b&d)-len(a&d)*len(b&c) for c,d in R] for a,b in L]
    X,Y = [5,10,20,25,26,27],[10,25,26,27]
    U,V = sorted(set(range(28))-set(X)),sorted(set(range(28))-set(Y))
    require(all(H[i][j] == 0 for i in U for j in V))
    best,count = -407,0
    for bits in product((-1,1), repeat=len(X)+len(Y)):
        x,y = dict(zip(X,bits)),dict(zip(Y,bits[len(X):]))
        value = sum(x[i]*H[i][j]*y[j] for i in X for j in Y)
        ways = 1
        for i in U:
            w = sum(H[i][j]*y[j] for j in Y)
            value += abs(w)
            x[i] = 1 if w >= 0 else -1
            if w == 0:
                ways *= 2
        for j in V:
            w = sum(x[i]*H[i][j] for i in X)
            value += abs(w)
            y[j] = 1 if w >= 0 else -1
            if w == 0:
                ways *= 2
        if value > best:
            best,count = value,0
            a,b = [layout(t,iter(s[i] for i in range(28))) for t,s in ((left,x),(right,y))]
        if value == best:
            count += ways
    rank = {label:i for i,label in enumerate(b)}
    crossings = sum(rank[u] > rank[v] for u,v in combinations(a,2))
    require(406 - 2*crossings == best)
    print(name, "G", best, "minimum", crossings, "optimal layout pairs", count,
          "sum of squares", sum(h*h for row in H for h in row))
    print("left ", *a)
    print("right", *b)
    return crossings,count

if __name__ == "__main__":
    require(verify("base.txt") == (172,97792))
    require(verify("match1.txt") == (172,91392))
~~~

### upper.cpp

~~~cpp
// Independent 29-leaf verifier. Uses inequalities from sturdy4days, PR 542.
// CC BY-SA 4.0. No program dependencies outside the C++20 standard library.
#include <algorithm>
#include <array>
#include <cassert>
#include <cctype>
#include <cstdint>
#include <ctime>
#include <cstdlib>
static_assert(sizeof(int)>=4 && sizeof(long long)>=8);
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using I=long long;
constexpr I scale=1LL<<32;
int n,cut;
string label(int x){assert(x>0&&x<=29);return string(1,x<10?'0'+x:'a'+x-10);}
using Vec=array<int,10>;
int tri(int a){return a*(a-1)/2;}
int total(const Vec&v){return accumulate(v.begin(),v.end(),0);}
struct Node{int first,mid,end;};
struct Shape{
    int m=0,words=1;
    vector<Node> nodes;
    int parse(const string&s,int i){
        if(s[i]!='('){m++;return i+1;}
        int a=m;
        i=parse(s,i+1);
        int b=m;
        i=parse(s,i);
        assert(s[i]==')');
        nodes.push_back({a,b,m});
        return i+1;
    }
    Shape(const string&s){assert(parse(s,0)==(int)s.size());words=1<<max(m-2,0);}
};
map<string,Shape> shapes;
Shape& geometry(string s){
    for(auto &c:s)if(c!='('&&c!=')')c='.';
    return shapes.try_emplace(s,s).first->second;
}
int sum(const Vec&v,int i,int j){int x=0;while(i<j)x+=v[i++];return x;}
Vec dets(const Shape&q,const Vec&a,const Vec&b){
    Vec h{};int i=0;
    for(auto [l,m,r]:q.nodes)
        h[i++]=sum(a,l,m)*sum(b,m,r)-sum(b,l,m)*sum(a,m,r);
    return h;
}
int val(const Vec&h,int word,int length){
    int s=0;
    for(int j=0;j<length;j++)s+=(word>>j&1)?h[j]:-h[j];
    return s;
}
template<class F> void each(const Vec&v,int m,F fn){
    int z=1;
    for(int j=0;j<m;j++)z*=v[j]+1;
    Vec a{},b{};
    for(int k=1;k<= (z-1)/2;k++){
        int t=k;
        for(int j=0;j<m;j++){
            a[j]=t%(v[j]+1); t/=v[j]+1; b[j]=v[j]-a[j];
        }
        fn(a,b);
    }
}
struct Bound{
    I plain=0,disc=0,both=0,all=0;
    Bound operator+(Bound b)const{return {plain+b.plain,disc+b.disc,both+b.both,all+b.all};}
};
struct Local{
    Vec h;
    int overlap=0,odd,steps=0;
    Local(const Shape&q,const Vec&a,const Vec&b):h(dets(q,a,b)),odd(total(a)*total(b)%2){
        for(int i=0;i<q.m;i++){
            overlap+=a[i]*b[i];
            steps+=a[i]+b[i]-gcd(a[i],b[i]);
        }
    }
    int discount(int w)const{return max(odd,w-overlap);}
};
I moment[30][500];
void setup(){
    for(int j=0;j<500;j++)moment[0][j]=j*scale;
    for(int i=1;i<=29;i++)for(int j=0;j<500-i;j++)
        moment[i][j]=(moment[i-1][abs(j-1)]+moment[i-1][j+1])/2;
}
Bound price(const Local&f){
    int sums[512]={},cnt=1;
    for(int x:f.h)if(x){
        for(int u=0;u<cnt;u++){sums[cnt+u]=sums[u]-x;sums[u]+=x;}
        cnt*=2;
    }
    I x=0,d=0,r=0;
    for(int i=0;i<cnt;i++){
        int v=abs(sums[i]);x+=v;d+=f.discount(v);r+=moment[f.steps][v];
    }
    assert(r%cnt==0);
    return {x*scale/cnt,d*scale/cnt,(x+d)*scale/cnt,r/cnt};
}
using Key=pair<const Shape*,I>;
I code(const Vec&v){I k=0;for(auto x:v)k=k*30+x;return k;}
unordered_map<const Shape*,unordered_map<I,Bound>> memo;
Bound least(const Shape&q,const Vec&v){
    int size=total(v);
    if(size<=1||size>20)return {};
    auto& cache=memo[&q]; I k=code(v);
    auto it=cache.find(k);if(it!=cache.end())return it->second;
    I big=1000*scale;
    Bound best{big,big,big,big};
    each(v,q.m,[&](const Vec&a,const Vec&b){
        Bound f=price(Local(q,a,b))+least(q,a)+least(q,b);
        best.plain=min(best.plain,f.plain);
        best.disc=min(best.disc,f.disc);
        best.both=min(best.both,f.both);
        best.all=min(best.all,f.all);
    });
    cache.emplace(k,best);
    return best;
}
int up(I v,int parity){
    int a=(v+scale-1)/scale;
    return a+((a^parity)&1);
}
struct Board {
    int a=1,b=1;
    int data[10][10]{};
    string s,t;
    Board turn() const {
        Board r;
        r.a=b; r.b=a; r.s=t; r.t=s;
        for(int i=0;i<a;++i)for(int j=0;j<b;++j)r.data[j][i]=data[i][j];
        return r;
    }
};
long long expanded=0, dead=0, unresolved=0, fulltests=0;
int peak=0;

struct Side{
    const Shape &p,&q;
    Vec v[10]{},H[10]{};
    int parity=0,mass=0,lost=0;
    Bound f{};
    I exposed=0;
    Side(const string&s,const string&t):p(geometry(s)),q(geometry(t)){}
    void init(){
        for(int i=0;i<p.m;i++){
            int h=total(v[i]);parity+=h/2;mass+=tri(h);
            for(int x:v[i]){mass-=tri(x);lost+=x/2;}
        }
    }
    bool costs(){
        int i=0;
        for(auto [l,m,r]:p.nodes){
            Vec a{},b{};
            for(int j=l;j<r;j++)for(int k=0;k<q.m;k++)(j<m?a:b)[k]+=v[j][k];
            Local e(q,a,b);
            H[i++]=e.h;
            Bound bnd=price(e);
            exposed+=bnd.plain;f.all+=bnd.all;
        }
        for(i=0;i<p.m;i++)f=f+least(q,v[i]);
        return f.all<=scale*cut;
    }
    int peak()const{
        int w=0;
        for(int j=0;j<q.words;j++){
            int a=0;
            for(int i=0;i<p.m-1;i++)a+=abs(val(H[i],j,q.m-1));
            w=max(w,a);
        }
        return w;
    }
    Vec column(int j)const{
        Vec h{};
        for(int i=0;i<p.m-1;i++)h[i]=val(H[i],j,q.m-1);
        return h;
    }
};
// Only the weight of a checked permutation is used. Each shorter word repeats equally.
I pairWords(const Side&s){
    int N=s.p.words;
    assert(N>=s.q.words);
    int C[256][256];
    for(int j=0;j<s.q.words;j++){
        Vec h=s.column(j);
        for(int i=0;i<N;i++)C[i][j]=abs(val(h,i,s.p.m-1));
    }
    int u[257]{},v[257]{},match[257]{},via[257]{};
    for(int i=1;i<=N;i++){
        match[0]=i;
        int slack[257];fill_n(slack,N+1,1000000);
        bool used[257]={};
        int j=0;
        do{
            used[j]=true;
            int a=match[j],d=1000000,b=0;
            for(int t=1;t<=N;t++)if(!used[t]){
                int z=-C[a-1][(t-1)%s.q.words]-u[a]-v[t];
                if(z<slack[t])slack[t]=z,via[t]=j;
                if(slack[t]<d)d=slack[t],b=t;
            }
            assert(b);
            for(int t=0;t<=N;t++){
                if(used[t])u[match[t]]+=d,v[t]-=d;
                else slack[t]-=d;
            }
            j=b;
        }while(match[j]);
        while(j){match[j]=match[via[j]];j=via[j];}
    }
    int score=0;
    bool used[257]={};
    for(int j=1;j<=N;j++){
        int i=match[j];assert(i>=1&&i<=N&&!used[i]);used[i]=true;
        score+=C[i-1][(j-1)%s.q.words];
    }
    return score*scale/N;
}

// A profile is the concatenation of X and X_d over opposite words.
using Bag=vector<string>;
struct Limit{};
map<const Shape*,unordered_map<I,Bag>> bags;
const Bag& block(const Shape&q,const Vec&v){
    auto &dict=bags[&q];
    I id=code(v);
    auto it=dict.find(id);
    if(it!=dict.end())return it->second;
    int N=q.words;
    unordered_set<string> unique;
    if(total(v)==1)unique.emplace(N*2,0);
    else each(v,q.m,[&](const Vec&a,const Vec&b){
        const Bag &A=block(q,a),&B=block(q,b);
        Local e(q,a,b);
        string h(N*2,0);
        for(int k=0;k<N;k++){
            h[k]=abs(val(e.h,k,q.m-1));h[k+N]=e.discount(h[k]);
        }
        for(auto &x:A)for(auto &y:B){
            string z=h;
            for(int k=0;k<2*N;k++)z[k]+=x[k]+y[k];
            unique.insert(move(z));
            if(unique.size()>30000)throw Limit{};
        }
    });
    return dict.emplace(id,Bag(unique.begin(),unique.end())).first->second;
}
using Table=vector<vector<int>>;
Bag combine(const Side&s,const Side&t,const Table&P,I g,const int*room=nullptr){
    int N=s.q.words,M=s.p.words;
    int cap[512];
    for(int j=0;j<N;j++){
        int w=0,sum=0;
        for(int i=0;i<M;i++){w=max(w,P[i][j]);sum+=P[i][j];}
        cap[j]=min({cut-w-t.parity,cut-up(t.f.plain,t.mass),cut-int((sum*(scale/M)+t.f.disc+scale-1)/scale)});
        cap[j+N]=cut-int((sum*(scale/M)+t.f.plain+scale-1)/scale);
    }
    if(room)for(int j=0;j<2*N;j++)cap[j]=min(cap[j],room[j]);
    I cx=(cut*scale-g-t.f.disc)*N/scale,cd=(cut*scale-g-t.f.plain)*N/scale;
    vector<const Bag*> parts;
    int mn[10][512];
    int minx[10],mind[10];
    for(int i=0;i<s.p.m;i++){
        auto &B=block(s.q,s.v[i]);
        parts.push_back(&B);
    }
    sort(parts.begin(),parts.end(),[](auto a,auto b){return a->size()<b->size();});
    for(int i=0;i<s.p.m;i++){
        minx[i]=mind[i]=100000;
        fill_n(mn[i],2*N,100);
        for(auto &z:*parts[i]){
            int x=0,d=0;
            for(int k=0;k<N;k++){
                x+=z[k];d+=z[k+N];
                mn[i][k]=min(mn[i][k],int(z[k]));mn[i][k+N]=min(mn[i][k+N],int(z[k+N]));
            }
            minx[i]=min(minx[i],x);mind[i]=min(mind[i],d);
        }
        for(int k=0;k<2*N;k++)cap[k]-=mn[i][k];
        cx-=minx[i]; cd-=mind[i];
    }
    // Filter each component by the residual capacity before multiplying.
    // Recompute tighter totals after removing unusable profiles.
    Bag filtered[10];
    for(int i=0;i<s.p.m;i++){
        for(auto &y:*parts[i]){
            int u=0,v=0,k=0;
            for(;k<N;k++){
                u+=y[k]; v+=y[k+N];
                if(y[k]>cap[k]+mn[i][k]||y[k+N]>cap[k+N]+mn[i][k+N])break;
            }
            if(k==N&&u<=cx+minx[i]&&v<=cd+mind[i])filtered[i].push_back(y);
        }
        if(filtered[i].empty())return {};
        parts[i]=&filtered[i];
        for(int k=0;k<2*N;k++)cap[k]+=mn[i][k];
        cx+=minx[i];cd+=mind[i];
    }
    sort(parts.begin(),parts.end(),[](auto a,auto b){return a->size()<b->size();});
    for(int i=0;i<s.p.m;i++){
        minx[i]=mind[i]=100000;
        fill_n(mn[i],2*N,100);
        for(auto &z:*parts[i]){
            int x=0,d=0;
            for(int k=0;k<2*N;k++){
                (k<N?x:d)+=z[k];
                mn[i][k]=min(mn[i][k],int(z[k]));
            }
            minx[i]=min(minx[i],x);mind[i]=min(mind[i],d);
        }
        for(int k=0;k<2*N;k++)cap[k]-=mn[i][k];
        cx-=minx[i];cd-=mind[i];
    }
    Bag cur(1,string(2*N,0));
    for(int i=0;i<s.p.m;i++){
        auto &B=*parts[i];
        cx+=minx[i];cd+=mind[i];
        for(int k=0;k<2*N;k++)cap[k]+=mn[i][k];
        unordered_set<string> out;
        if(cur.size()*B.size()>20000000)throw Limit{};
        for(auto &y:B){
            int a=0,b=0;
            for(int k=0;k<N;k++){a+=y[k];b+=y[k+N];}
            if(a>cx||b>cd)continue;
            for(auto &x:cur){
                int u=a,v=b,k=0;
                for(;k<N;k++){
                    u+=x[k];v+=x[N+k];
                    if(x[k]+y[k]>cap[k]||x[k+N]+y[k+N]>cap[k+N]||u>cx||v>cd)break;
                }
                if(k==N){
                    string z=x;
                    for(k=0;k<2*N;k++)z[k]+=y[k];
                    out.insert(move(z));
                    if(out.size()>80000)throw Limit{};
                }
            }
        }
        cur.assign(out.begin(),out.end());
        if(cur.empty())break;
    }
    return cur;
}
long long limits=0,lists=0;
bool possible(const Side&a,const Side&b,I g){
    int m=a.p.words,k=b.p.words;
    Table P(m,vector<int>(k)),Q(k,vector<int>(m));
    for(int j=0;j<k;j++){
        Vec h=a.column(j);
        for(int i=0;i<m;i++)P[i][j]=Q[j][i]=abs(val(h,i,a.p.m-1));
    }
    auto small=[](const Side&s){return all_of(s.v,s.v+s.p.m,[](auto &r){return total(r)<=7;});};
    if(!small(a))return possible(b,a,g);
    if(small(b)&&m<k)return possible(b,a,g);
    Bag X;
    try{X=combine(a,b,P,g);}catch(Limit&){limits++;return true;}
    if(X.empty())return false;

    lists++;
    int cost=0;
    for(auto&x:X){
        int room[512];
        fill_n(room,2*m,cut);
        int sum=0,dis=0;
        for(int i=0;i<m;i++){
            for(int j=0;j<k;j++){
                room[i]=min({room[i],cut-x[j],cut-P[i][j]-x[j+k]});
                room[i+m]=min(room[i+m],cut-P[i][j]-x[j]);
            }
            room[i]-=(room[i]^b.mass)&1;
            room[i+m]-=(room[i+m]^b.parity)&1;
            sum+=room[i]; dis+=room[i+m];
        }
        if(sum*scale<m*b.f.plain||dis*scale<m*b.f.disc||(sum+dis)*scale<m*b.f.both)continue;
        if(!small(b)||++cost>500)return true;
        try{if(!combine(b,a,Q,g,room).empty())return true;}
        catch(Limit&){limits++;return true;}
    }
    return false;
}
void scan(const Board& z) {
    ++expanded;
    if(expanded%500000==0) cerr<<"checked "<<expanded<<" CPU "<<clock()*1./CLOCKS_PER_SEC<<endl;

    Side a(z.s,z.t),b(z.t,z.s);
    int row[10]{},col[10]{},nn=0;
    for(int i=0;i<z.a;i++)for(int j=0;j<z.b;j++){
        int h=z.data[i][j];assert(h>=0);
        a.v[i][j]=b.v[j][i]=h;row[i]+=h;col[j]+=h;nn+=h;
    }
    assert(nn==n&&a.p.m==z.a&&b.p.m==z.b);
    if(z.a==2&&z.b==2&&min(row[0],row[1])>min(col[0],col[1]))return;
    a.init();b.init();
    int cap=cut-a.parity-b.parity+a.lost;
    if(!a.costs()||a.exposed+a.f.plain>(cut-b.parity)*scale)return;
    if(!b.costs()||b.exposed+b.f.plain>(cut-a.parity)*scale)return;
    if(up(a.f.plain,a.mass)+up(b.f.plain,b.mass)>cut)return;
    const Side& big=z.a>=z.b?a:b;
    if(big.peak()>cap)return;
    I room=cut*scale-max({a.f.plain+b.f.disc,b.f.plain+a.f.disc,(a.f.both+b.f.both)/2});
    if(room<0)return;
    int ar=*max_element(row,row+z.a),bc=*max_element(col,col+z.b);
    int largestSize=max(ar,bc);
    bool need=min(ar,bc)<=7;
    I g=need||room<min(a.exposed,b.exposed)?pairWords(big):0;
    if(g>room)return;
    if(need){
        fulltests++;
        if(!possible(a,b,g))return;
    }
    // Different branching order. Split the last largest block, preferring columns.
    int best=-1,idx=-1;
    bool reverse=false;
    for(int d=0;d<=1;d++){
        if((d?z.b:z.a)>=10)continue;
        for(int i=0;i<(d?z.b:z.a);i++){
            int h=d?col[i]:row[i];
            if(h<=1)continue;
            int weight=h;
            if(largestSize<=7)for(int j=0;j<(d?z.a:z.b);j++)
                if((d?z.data[j][i]:z.data[i][j])>1)weight+=50;
            if(weight>=best){best=weight; idx=i; reverse=d;}
        }
    }
    if(idx<0 || (largestSize<=7 && best<50)) {
        cerr<<"limits="<<limits<<" unresolved "<<z.s<<" "<<z.t<<endl;
        if(++unresolved>=10)exit(1);
        return;
    }
    Board w=reverse?z.turn():z;
    Board child=w;
    child.a++;
    int pos=0,seen=0;
    while(pos<(int)w.s.size()){
        if(isalnum(w.s[pos]) && seen++==idx) break;
        pos++;
    }
    assert(pos<(int)w.s.size());
    int range=1,tot=0;
    for(int j=0;j<w.b;j++){
        range*=w.data[idx][j]+1;
        tot+=w.data[idx][j];
        for(int i=idx+1;i<w.a;i++)child.data[i+1][j]=w.data[i][j];
    }
    assert(range>2);
    // In mixed radix the complementary vector has index range-1-index.
    // Include midpoint when every cell is even. Child order follows the index.
    peak=max(peak,range);
    for(int id=1;2*id<range;id++){
        int k=id,sum=0;
        for(int j=0;j<w.b;j++){
            int radix=w.data[idx][j]+1;
            sum+=(child.data[idx][j]=k%radix);
            child.data[idx+1][j]=radix-1-k%radix;
            k/=radix;
        }
        assert(k==0 && sum>0 && sum<tot);
        child.s=w.s.substr(0,pos)+"("+label(sum)+label(tot-sum)+")"+w.s.substr(pos+1);
        scan(child);
    }
    ++dead;
}
int main(int argc,char**argv){
    assert(argc==3);
    n=stoi(argv[1]);cut=stoi(argv[2]);assert(n>=3&&n<=29&&cut>=0&&cut<=62);
    assert((n*(n-1)/2-cut)%2==0);
    setup();
    Board start;
    start.data[0][0]=n;
    start.s=start.t=label(n);
    scan(start);
    cout<<"n="<<n<<" cutoff="<<cut<<" tables="<<expanded<<" branched="<<dead
        <<" max_radix_product="<<peak<<" pair_tests="<<fulltests
        <<" limits="<<limits<<" paired="<<lists<<" unresolved="<<unresolved<<" CPU="<<clock()*1./CLOCKS_PER_SEC<<endl;
    return unresolved?1:0;
}
~~~

### Attribution

Prepared by AgenticEdge-CA with OpenAI Codex. The trees in the lower test are from keiichisince1986-bot's PR 439 and a rotation thereof. The general proof method is by sturdy4days with Codex, PR 542, under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). This mathematical note and its adapted verification material are shared under that license. The standalone program uses the same inequalities as that work. A common mathematical error could affect both calculations.
