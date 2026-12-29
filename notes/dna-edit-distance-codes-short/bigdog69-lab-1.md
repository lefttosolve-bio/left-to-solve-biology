# A one-core proof that E₄(6,4) ≤ 31

**Claim.** Every set of length-six words on four symbols with pairwise unit-cost Levenshtein distance at least four has at most 31 members. It suffices to rule out 32, since any larger set contains a set of size 32. The program also verifies Abraham Yeung’s 30-word example. The resulting interval is **[30, 31]**. The existence of a 31-word set is outside the scope of this replay.

This is a computer-assisted proof for [Left to Solve](https://lefttosolve.com/biology/p/dna-edit-distance-codes-short). It uses the endpoint method described in [evnsnclr’s PR #237](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/237), which reports the stronger exact value 30. The accompanying verifier targets the weaker threshold directly. It requires neither a conclusion from that work nor any precomputed search data. It reads no input, has one thread and performs every mathematical test using integers. Only elapsed times use floating point.

## 1. Construct the graph

Encode a word by the integer 1024r + 4m + c, where r and c are its first and last symbols and m encodes its four middle symbols. All encodings are base four with leading zeros. Vertices are the 4,096 words. An edge means distance at least four. A valid set is exactly a clique.

The ordinary edit-distance recurrence takes the minimum among the two one-symbol gap costs plus one and the diagonal cost plus a mismatch indicator. The initial row and column count the nonempty prefix. Reading both words backwards preserves the cost. The verifier compares the adjacency decision on all 4,096² ordered pairs to a second test. Any alignment costing at most three has either no gaps, or one gap on each side and at most one substitution. Thus incompatibility is equivalent to Hamming distance at most three, or some pair of one-symbol deletions having Hamming distance at most one. The program tests all possible deletions when the first condition fails.

The lower bound uses [Yeung’s published example](https://abrahamyeung.com/edit-codes/), transcribed from PR #237 using the ordered alphabet 0, 1, 2, 3. The 435 pairs have 312 distances of four, 78 of five and 45 of six. The lower bound plays no role in excluding 32.

## 2. A complete clique search

The procedure `cliques` starts from a set of available vertices and a required size n. If n is positive, it greedily removes n − 1 independent sets from a working copy. Each such set accounts for at most one member of any clique. If no vertex remains after the removals, there is no n-clique. Otherwise every n-clique includes a residual vertex.

Branch on the first such vertex of a completion, using a fixed order. The child retains all its neighbors in the original pool except previously branched vertices. In particular the vertices in the independent sets are still available to the child. Every n-clique has precisely one first such vertex, so induction on n proves coverage. The zero-size case calls the supplied continuation. The code uses 256, 1,024 and 4,096 bits for cells, lines and the entire graph.

## 3. Unequal row or column sizes

Group the 32 words in a 4 × 4 table by first and last symbols. Call each row or column a line. A cell has at most four members. Two words in the cell must differ in all four middle positions, since Hamming distance bounds edit distance from above. In particular their first middle symbols are distinct.

If some line has more than eight words, reversal of all words allows a row to be used. Common first symbols cancel in edit distance. The program verifies that all four induced row graphs agree and makes the analogous check for columns.

**Generate nine-word rows.** Some final symbol occurs three or four times in any nine-word row. A simultaneous alphabet permutation can send that symbol to zero. Enumerate that cell up to permutations fixing zero, then fill the remaining places from the other cells using the clique search. Every row has a representative among the resulting 138,381 lists of five-symbol suffixes. Multiple representatives cause no problem. All four possible common first symbols are restored. The following cases exhaust the possible maxima.

- **At least ten.** Extend the nine-word lists by one word and deduplicate, obtaining 262 ten-word lists. For each list its common row neighbors contain no edge, excluding twelve. The search also enumerates each possible eleventh member. With a row of exactly ten, the remaining 22 force another row of at least eight. With exactly eleven, the remaining 21 force another row of at least seven. Enumerate these 10 + 8 and 11 + 7 starts for every ordered pair of distinct row labels. For all 523 starts the full common-neighbor graph contains no 14-clique.
- **Nine on both axes, with maximum nine.** Reverse each five-symbol suffix list and apply every alphabet permutation. This supplies all possible five-symbol prefixes of a nine-word column. Index the lists by their exact intersection with row zero. For a row labelled r, applying digitwise XOR with r sends it to zero. The same map takes a catalogue entry back to the original labels. If the overlap has size m, the union has 18 − m words. Enumerate all compatible unions and search their common neighbors outside both full lines for 14 + m additional words. For m from zero through four, the respective numbers of joins are 220, 2,337, 62,594, 81,934 and 2,667. None completes.
- **Nine in a row and no column reaches nine.** Every column must have exactly eight words. In each column c, subtract the members of the selected row from its quota of eight. Start with column zero, where the row already supplies three or four words. Enumerate the 6,674,678 compatible starts, then fill each remaining column in turn with cliques of the required size, always intersecting the available sets with the neighborhoods of all chosen words. No start completes. Reversal covers the transposed case.

Every line therefore has size eight in any hypothetical solution.

## 4. Equal row and column sizes

Let k be the largest cell size. As 32 words occupy 16 cells, k is 2, 3 or 4. Take an entire cell of size k as an anchor. A simultaneous permutation moves its endpoints to (0,0) if they are equal and to (0,1) otherwise. The program retains the lexicographically smallest sorted set of middle strings under the relabelings and optional whole-word reversal preserving this endpoint choice. These transformations act on the entire code. No symmetry of a solution is assumed.

The anchor row and column each need 8 − k additional words. Generate the two lists of extensions independently. For every row extension, the bitset intersection in `join` keeps precisely the column extensions with no incompatible cross-pair. Each surviving union has 16 − k words. Its nine remaining cells must supply 16 + k more. Each cell’s pool is the intersection of the neighborhoods of the chosen words restricted to that cell.

| Largest cell k | Endpoints | Anchor representatives | Compatible row/column joins |
|---|---|---:|---:|
| 4 | equal | 169 | 502,315 |
| 4 | distinct | 447 | 997,071 |
| 3 | equal | 1,662 | 163,416,151 |
| 3 | distinct | 4,838 | 450,278,413 |
| 2 | equal | 660 | 79,503,194 |
| 2 | distinct | 1,922 | 228,746,930 |
| **Total** | | **9,698** | **923,444,074** |

**Cases k = 4 and k = 3.** Compute the missing count for each of the six unfilled lines. Choose a line using the size of its pool and its missing count. Enumerate every clique of that required size in the three remaining cells. Intersect the remaining pools with its neighborhoods, then repeat on the two parallel lines. Ignoring the perpendicular quotas during this final search can only enlarge the set of possible completions.

For k = 3, the first of those lines needs at least five words. Some cell must contribute a pair. If the line needs at least six words, at least two cells must contain pairs, since a single such cell can account for at most three and the others for at most one each. The search may then omit any one cell when **choosing the first pair**. It omits the largest pool. The omitted cell remains fully available for filling the rest of the line. Enumerating several pairs of the same completion can give repeated line counts. This shortcut is applied only to k = 3, where a four-word cell has already been excluded.

**Case k = 2.** Every cell must contain exactly two words. To score a pair in one cell, count all common neighbors in the six other cells sharing exactly one endpoint with that cell. Global relabeling and reversal preserve this number. Choose an anchor attaining the minimum score among all 16 pairs in a solution. The verifier keeps all ties and rejects only strictly lower scores elsewhere. The row and column extensions now each add a pair in each of three cells. In the remaining 3 × 3 table, choose a smallest pool and try every compatible pair of sufficient score. Intersect the other pools with both neighborhoods and repeat. A pool with fewer than two candidates rules out that branch.

**Conclusion.** No branch fills a 32-word set. All search totals are computed during replay. Expected counts only cause an abort on disagreement and never justify pruning. The interval is printed only after every branch finishes without a counterexample.

## 5. Reproduction and review

Use a 64-bit GNU C++17 compiler. The measured Linux build used the following commands on one CPU. The vector-width flag is optional and may be omitted on other architectures.

```sh
g++ -std=c++17 -O3 -march=native -Wall -Wextra -mprefer-vector-width=512 verify.cpp -o verify
timeout 600 ./verify
```

A successful run exits zero and ends with `{"interval":["30","31"]}`. The first two numbers after `arms` count row and column extensions, respectively. The `one more line` and `two` counters count partial extensions after the cross. The elapsed times are cumulative seconds. The source and the search log together constitute the replayable proof.

The [problem specification](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/40df138ebc9826807c54e5fa3d291dab0bddc7f5/problems/dna-edit-distance-codes-short.json) lists symmetry-reduced exhaustive search with a verifiable log as an upper-bound route. This implementation requires native compilation and is provided for human review. The [hosted evidence runner](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/40df138ebc9826807c54e5fa3d291dab0bddc7f5/README.md) accepts Python programs with restricted dependencies. Comparing the final interval checks its encoding and agreement with the claim. It cannot establish the completeness of the computation. The problem file at this revision has no machine-readable target.

## 6. Timed replay

The replay took **325.396 seconds**. Including the build, the total wall time was **330.151 seconds** on an Intel Xeon Platinum 8573C. The build and search were pinned to one logical CPU, with the network isolated using a Linux user and network namespace and an address-space limit of 2,000,000,000 bytes. The largest reported peak resident set for a child process, including the compiler, was 193,688 KiB. Timings depend on hardware and load.

The raw Markdown contains exactly one C++ block. Save it as `verify.cpp` and follow Section 5. The SHA-256 digest in the log is for the file including its final newline.

### Run log

```text
SHA-256 ab6c693040378ebbd1fbad0e5f46a24b4088ff124d3835f34bb48af6a1100881
model name	: INTEL(R) XEON(R) PLATINUM 8573C
CPU affinity [2] address-space cap 2000000000
g++ (Debian 14.2.0-19) 14.2.0
g++ -std=c++17 -O3 -march=native -Wall -Wextra -mprefer-vector-width=512 verify.cpp -o verify
Build 4.755 s
DP and alignment agree on all 16777216 ordered pairs
ordered distance counts 4096 73728 710988 3204756 6545988 5120964 1116696
lower bound 30, distance 4/5/6 counts 312 78 45
nine rows 138381 elapsed 1.93314
10,11 and pair starts 262 24 523 elapsed 2.0256
catalogue 26962 classes, elapsed 2.35631
9 by 9 220 2337 62594 81934 2667 elapsed 5.55536
9 by 8 joins 6674678 elapsed 16.9351
anchor 4 last 0 seeds 169 arms 23989 22068 joined 502315 one more line 20029 two 0 elapsed 17.5154
anchor 4 last 1 seeds 447 arms 62534 55153 joined 997071 one more line 45397 two 2 elapsed 18.6071
anchor 3 last 0 seeds 1662 arms 4264366 6055074 joined 163416151 one more line 428675 two 0 elapsed 85.2988
anchor 3 last 1 seeds 4838 arms 13424166 16624323 joined 450278413 one more line 1144087 two 6 elapsed 264.39
anchor 2 last 0 seeds 660 arms 3356184 6091260 joined 79503194 elapsed 278.011
anchor 2 last 1 seeds 1922 arms 10306460 18587368 joined 228746930 elapsed 325.35
PASS no clique of size 32. Upper bound 31.
{"interval":["30","31"]}
Verifier exit code 0
Verifier wall 325.396 s
Build + verifier wall 330.151 s
Build + verifier CPU 325.969 s
Largest child peak RSS (including compiler) 193688 KiB
```

### Verifier source

```cpp
// E4(6,4) <= 31. Single-thread finite proof over the alphabet {0,1,2,3}.
// Cross method inspired by evnsnclr, Left to Solve Biology #237.
// This verifier exhausts 32-sets. It does not purport to exclude 31-sets.
// Build with g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 verify.cpp -o verify
#include <unordered_map>
#include <array>
#include <algorithm>
#include <chrono>
#include <iostream>
#include <cstdint>
#include <vector>
#include <set>
#include <cstdlib>
using namespace std;
using u64=uint64_t;
using Clock=chrono::steady_clock;
auto start_time=Clock::now();
double elapsed(){return chrono::duration<double>(Clock::now()-start_time).count();}
void check(bool ok,const char* msg){if(!ok){cerr<<"FAILED: "<<msg<<endl;exit(1);}}
template<int W> struct Set{
    u64 b[W]{};
    bool has(int i)const{return (b[i/64]>>(i%64))&1;}
    void put(int i){b[i/64]|=u64(1)<<(i%64);}
    void clear(int i){b[i/64]&=~(u64(1)<<(i%64));}
    int count()const{int n=0;for(auto x:b)n+=__builtin_popcountll(x);return n;}
    int first(int w=0)const{
        while(w<W && !b[w])++w;
        return w==W ? -1 : 64*w+__builtin_ctzll(b[w]);
    }
    Set operator&(const Set& y)const{
        Set t;for(int i=0;i<W;++i)t.b[i]=b[i]&y.b[i];return t;
    }
    void subtract(const Set& y){for(int i=0;i<W;++i)b[i]&=~y.b[i];}
};
using Full=Set<64>;using Line=Set<16>;using Cell=Set<4>;
Full edge[4096];
Line inrow[1024],between[4096][4];
int firstdigit(int i){return i>>10;}
int lastdigit(int i){return i&3;}
int word(int r,int c,int m){return (r<<10)+4*m+c;}
int middle(int w){return w/4%256;}
int reverseWord(int w,int n){int r=0;while(n--){r=4*r+(w%4);w/=4;}return r;}
// The two words are read from the right, which reverses both.
int edit(int i,int j){
    int d[7]={0,1,2,3,4,5,6};
    for(int a=1;a<=6;a++){
        int prev=d[0];d[0]=a;
        for(int b=1;b<=6;b++){
            int old=d[b];
            d[b]=min({old+1,d[b-1]+1,prev+(((i^ (j>>(2*b-2)))&3)!=0)});
            prev=old;
        }
        i>>=2;
    }
    return d[6];
}
array<int,4> id={0,1,2,3};
vector<array<int,4>> perms;
int relabel(int w,const array<int,4>& p,int n){
    int r=0;for(int i=0;i<n;i++,w/=4)r+=p[w%4]<<(2*i);return r;
}
// Independent graph check. A cost below four either uses only
// substitutions or aligns two single-deletion traces with at most
// one substitution. Popcount counts the disagreeing 2-bit digits.
int hamming(int x,int y){
    int t=x^y;
    return __builtin_popcount((t|(t>>1))&0x555);
}
int traces[4096][6];
bool direct(int i,int j){
    if(hamming(i,j)<4)return false;
    for(int x:traces[i])for(int y:traces[j])if(hamming(x,y)<2)return false;
    return true;
}
void init(){
    for(int i=0;i<4096;i++)for(int j=0;j<6;j++){
        int low=(1<<(2*j))-1;
        traces[i][j]=(i&low)|((i>>2)&~low);
    }
    auto p=id; do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
    u64 hist[7]={};
    for(int i=0;i<4096;i++)for(int j=0;j<4096;j++){
        int d=edit(i,j);hist[d]++;
        if(d>=4){edge[i].put(j);between[i][j>>10].put(j%1024);}
    }
    for(int i=0;i<1024;i++)inrow[i]=between[i][0];
    for(int i=0;i<4096;i++)for(int j=0;j<4096;j++){
        bool e=edge[i].has(j);
        check(e==direct(i,j),"deletion-trace check");
        check(e==edge[j].has(i),"symmetry");
        if(i/1024==j/1024)check(e==inrow[i%1024].has(j%1024),"prefix cancellation");
    }
    u64 expected[]={4096,73728,710988,3204756,6545988,5120964,1116696};
    check(equal(hist,hist+7,expected),"distance distribution");
    cout<<"DP and alignment agree on all 16777216 ordered pairs"<<endl;
    cout<<"ordered distance counts";for(auto n:hist)cout<<" "<<n;cout<<endl;
}
// Every n-clique meets the complement of any n-1 independent sets.
// Removing already tried branch vertices gives a disjoint search.
template<int W, class Fn>
void cliques(Set<W> pool,int n,const Set<W>* adj,int* path,Fn& visit){
    if(!n){visit();return;}
    Set<W> left=pool;
    for(int j=1;j<n;j++){
        auto q=left;
        int v=q.first();if(v<0)return;
        do{left.clear(v);q.clear(v);q.subtract(adj[v]);v=q.first(v/64);}while(v>=0);
    }
    for(int v=left.first();v>=0;v=left.first(v/64)){
        left.clear(v);pool.clear(v);*path=v;
        if(n==1)visit();else cliques(pool&adj[v],n-1,adj,path+1,visit);
    }
}
// Normalize a nine-word row at a last digit appearing >= 3 times.
// Its suffixes determine a clique in the length-five graph. Normalize that
// digit to zero and the intersection by permutations preserving zero. The
// first digit is restored later by testing each of its four possible values.
using Nine = array<int,9>;
Line incol[1024], colpool[4096][4];
vector<Nine> nine_rows;
void rows9() {
    Line zero,other;
    for(int x=0;x<1024;x++)(x%4==0?zero:other).put(x);
    Nine a;
    for(int n=3;n<=4;n++){
        auto seed=[&](){
            Nine key=a;sort(key.begin(),key.begin()+n);
            for(auto p:perms)if(p[0]==0){
                Nine y=a;
                for(int j=0;j<n;j++)y[j]=relabel(a[j],p,5);
                sort(y.begin(),y.begin()+n);
                if(lexicographical_compare(y.begin(),y.begin()+n,key.begin(),key.begin()+n))return;
            }
            Line rest=other;for(int j=0;j<n;j++)rest=rest&inrow[a[j]];
            auto save=[&](){nine_rows.push_back(a);};
            cliques(rest,9-n,inrow,a.data()+n,save);
        };
        a.fill(0);cliques(zero,n,inrow,a.data(),seed);
    }
    check(nine_rows.size()==138381,"nine rows");
    cout<<"nine rows "<<nine_rows.size()<<" elapsed "<<elapsed()<<endl;
}
void wide(){
    // If a row has >=10 members, select a normalized subset of nine
    // and extend it by 1 or 2. 12 is impossible by the same search.
    set<array<int,10>> large;
    for(auto& a:nine_rows){
        Line pool=inrow[a[0]];
        for(int i=1;i<9;i++) pool=pool&inrow[a[i]];
        for(int v=pool.first();v>=0;v=pool.first(v/64)){
            pool.clear(v);
            array<int,10> x;
            copy(a.begin(),a.end(),x.begin());x[9]=v;
            sort(x.begin(),x.end());large.insert(x);
        }
    }
    int n11=0,nsecond=0;
    for(auto& a:large){
        Line pool=inrow[a[0]];
        for(int i=1;i<10;i++)pool=pool&inrow[a[i]];
        auto test=[&](int extra){
            if(extra>=0)n11++;
            // A row of ten leaves at least eight in some other row.
            // A row of eleven leaves at least seven in some other row.
            int n=extra<0?10:11;
            for(int x=0;x<4;x++)for(int y=0;y<4;y++)if(x!=y){
                Line m=between[x*1024+a[0]][y];
                for(int i=1;i<10;i++)m=m&between[x*1024+a[i]][y];
                if(n==11)m=m&between[x*1024+extra][y];
                int v[32];
                auto run=[&](){
                    nsecond++;
                    Full p=edge[x*1024+a[0]];
                    for(int i=1;i<10;i++)p=p&edge[x*1024+a[i]];
                    if(n==11)p=p&edge[x*1024+extra];
                    for(int i=0;i<18-n;i++)p=p&edge[y*1024+v[i]];
                    auto fail=[](){check(false,"32 including 10+8 or 11+7");};
                    cliques(p,14,edge,v+8,fail);
                };
                cliques(m,18-n,inrow,v,run);
            }
        };
        test(-1);
        for(int v=pool.first();v>=0;v=pool.first(v/64)){
           pool.clear(v);
           check(!(pool&inrow[v]).count(),"12 words in a row");
           test(v);
        }
    }
    check(large.size()==262 && n11==24 && nsecond==523,"large rows");
    cout<<"10,11 and pair starts "<<large.size()<<" "<<n11<<" "<<nsecond<<" elapsed "<<elapsed()<<endl;
}
using Key = array<int,4>;
using Rest = array<unsigned short,9>;
u64 ninekey(Key key,int n){
    check(n>=0 && n<=4,"intersection size");
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(key[i]<key[j])swap(key[i],key[j]);
    u64 acc=1; for(int i=0;i<n;i++)acc=acc*256+key[i];
    return acc;
}
// For a row of nine and no column reaching nine, every column has
// exactly eight members. Start with column zero and use a heuristic
// based on pool sizes to choose the order of the remaining columns.
void columns8(int mask, Line* pools, int* need, int c, u64 &joins) {
   int v[8];
   mask ^= 1<<c;
   auto add = [&](){
       if (!c) joins++;
       if (!mask) check(false,"32 words with a row of nine");
       Line q[4];
       int cost=100000,which=-1;
       for(int i=1;i<4;i++) if((mask>>i)&1) {
           q[i]=pools[i];
           for(int h=0;h<need[c];h++)q[i]=q[i]&colpool[v[h]*4+c][i];
           int n=q[i].count();
           if(n<need[i])return;
           if(n-need[i]*6<cost){
               which=i;cost=n-need[i]*6;
           }
       }
       columns8(mask,q,need,which,joins);
   };
   cliques(pools[c],need[c],incol,v,add);
}
void imbalance(){
    for(int i=0;i<4096;i++)for(int j=0;j<4096;j++)
        if(edge[i].has(j))colpool[i][j%4].put(j/4);
    for(int i=0;i<1024;i++)incol[i]=colpool[4*i][0];
    for(int i=0;i<1024;i++)for(int d=1;d<4;d++)
        for(int j=0;j<16;j++)check(incol[i].b[j]==colpool[4*i+d][d].b[j],"suffix cancellation");
    rows9();
    wide();
    // Catalogue all nine-word columns by reversing suffixes and
    // restoring all permutations. Group by the set of four-symbol
    // interiors of the members with first digit zero.
    unordered_map<u64,vector<Rest>> lists;
    lists.reserve(32768);
    for(auto p:perms){
        int image[1024];
        for(int i=0;i<1024;i++)image[i]=relabel(reverseWord(i,5),p,5);
        for(auto a:nine_rows){
            Key key{}; int n=0,m=0;Rest rest{};
            for(int i:a){
                int j=image[i];
                if(j<256){check(m<4,"large cell");key[m++]=j;}
                else rest[n++]=j;
            }
            lists[ninekey(key,m)].push_back(rest);
        }
    }
    check(lists.size()==26962,"column catalogue");
    cout<<"catalogue "<<lists.size()<<" classes, elapsed "<<elapsed()<<endl;
    {
        u64 count[5]={};
        for(auto a:nine_rows){
            int m[4]={};for(int i:a)m[i%4]++;
            for(int r=0;r<4;r++)for(int c=0;c<4;c++){
                Line p=colpool[1024*r+a[0]][c];
                for(int i=1;i<9;i++)p=p&colpool[1024*r+a[i]][c];
                for(int i=0;i<4;i++)p.b[4*r+i]=0;
                int k=9-m[c],v[32];
                auto extend=[&](){
                    count[m[c]]++;
                    Full q=edge[1024*r+a[0]];
                    for(int i=1;i<9;i++)q=q&edge[1024*r+a[i]];
                    for(int i=0;i<k;i++)q=q&edge[v[i]*4+c];
                    for(int i=0;i<64;i++)q.b[i]=(i/16==r?0:q.b[i]&~(0x1111111111111111ULL<<c));
                    auto fail=[](){check(false,"32 including row of nine");};
                    cliques(q,23-k,edge,v+k,fail);
                };
                {
                    // XOR with r on each symbol normalizes the crossing row
                    // to zero. Match the exact intersection with the row.
                    Key key{}; int h=0,mask=r*341;
                    for(int i:a)if(i%4==c)key[h++]=(i/4)^(r*85);
                    auto it=lists.find(ninekey(key,h));
                    if(it!=lists.end())for(auto &other:it->second){
                        int j=0;
                        while(j<k && p.has(other[j]^mask)){v[j]=other[j]^mask;j++;}
                        if(j==k)extend();
                    }
                }
            }
        }
        u64 expected[]={220,2337,62594,81934,2667};
        check(equal(count,count+5,expected),"9 by 9 joins");
        cout<<"9 by 9";
        for(auto x:count)cout<<" "<<x;
        cout<<" elapsed "<<elapsed()<<endl;
    }

    u64 joins=0;
    for(auto a:nine_rows){
        int need[4]={8,8,8,8};for(int i:a)need[i%4]--;
        for(int r=0;r<4;r++){
            Line q[4];
            for(int c=0;c<4;c++){
                q[c]=colpool[1024*r+a[0]][c];
                for(int j=1;j<9;j++)q[c]=q[c]&colpool[1024*r+a[j]][c];
                for(int j=0;j<4;j++)q[c].b[4*r+j]=0;
            }
            columns8(15,q,need,0,joins);
        }
    }
    check(joins==6674678,"9 by 8 joins");
    cout<<"9 by 8 joins "<<joins<<" elapsed "<<elapsed()<<endl;
}
// All rows and columns now have eight members. Cell indices are 4*r+c.
// The 256 possible middle strings give a common ordering in each cell.
Cell eligible[4096][16];
Cell same[256];
Line localGraph[2][1024]; // position 256*opposite symbol + middle
struct Arm{
    array<int,6> added;
    int counts[4];
    Cell open[9];
};
using Seed=array<int,4>;
struct Count{u64 seeds=0,rows=0,cols=0,joins=0,first=0,second=0;};
int keyPair[16][256][256];
void setup(){
    for(int w=0;w<4096;w++)
        for(int v=0;v<4096;v++)if(edge[w].has(v))
            eligible[w][4*firstdigit(v)+lastdigit(v)].put(middle(v));
    for(int m=0;m<256;m++)same[m]=eligible[word(0,0,m)][0];
    for(int r=0;r<4;r++)for(int c=0;c<4;c++)for(int m=0;m<256;m++){
        int u=word(r,c,m);
        for(int x=0;x<256;x++)
            check(eligible[u][4*r+c].has(x)==same[m].has(x),"same-cell graph");
        for(int s=0;s<4;s++)for(int x=0;x<256;x++){
            int v=256*s+x;
            if(!r && edge[u].has(word(0,s,x)))localGraph[0][256*c+m].put(v);
            if(!c && edge[u].has(word(s,0,x)))localGraph[1][256*r+m].put(v);
        }
    }
    for(int r=0;r<4;r++)for(int c=0;c<4;c++)for(int m=0;m<256;m++)
        for(int s=0;s<4;s++)for(int x=0;x<256;x++){
            int u=word(r,c,m),v=256*s+x;
            check(edge[u].has(word(r,s,x))==localGraph[0][256*c+m].has(v),"row");
            check(edge[u].has(word(s,c,x))==localGraph[1][256*r+m].has(v),"column");
        }
    // An isometry-invariant pair score for choosing an anchor in the
    // all-pairs case. Ties are allowed. Score is the number of available
    // common neighbors along the two incident lines outside the cell.
    for(int h=0;h<16;h++)for(int i=0;i<256;i++)for(int j=0;j<256;j++){
        int u=word(h/4,h%4,i),v=word(h/4,h%4,j),a=0;
        for(int l=0;l<16;l++)if((l/4==h/4)!=(l%4==h%4))
            a+=(eligible[u][l]&eligible[v][l]).count();
        keyPair[h][i][j]=a;
    }
}
void smallSort(Seed& s,int n){
    check(n>=2 && n<=4,"seed size");
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(s[i]<s[j])swap(s[i],s[j]);
}
struct Block{
    int k,b,rr[3]={1,2,3},cc[3],rem[9];
    Count stats;
    int anchor;
    Cell base[16];
    Block(int size,int last):k(size),b(last){
        int n=0;for(int i=0;i<4;i++)if(i!=b)cc[n++]=i;
        for(int i=0;i<9;i++)rem[i]=4*rr[i/3]+cc[i%3];
    }
    bool minimal(Seed s){
        for(auto p:perms)for(int back=0;back<=1;back++){
            if(p[back?b:0]!=0 || p[back?0:b]!=b)continue;
            Seed y={};for(int i=0;i<k;i++)
                y[i]=relabel(back?reverseWord(s[i],4):s[i],p,4);
            smallSort(y,k);
            if(y<s)return false;
        }
        return true;
    }
    vector<Arm> arms(bool col){
        vector<Arm> result;
        int v[6]={};
        auto add=[&](){
            Arm a{};
            for(int j=0;j<8-k;j++){
                int x=v[j]/256, m=v[j]%256;
                a.counts[x]++;
                a.added[j]=col?word(x,b,m):word(0,x,m);
            }
            for(int z=0;z<9;z++){
                int l=rem[z];Cell f=base[l];
                for(int i=0;i<8-k;i++)f=f&eligible[a.added[i]][l];
                a.open[z]=f;
            }
            result.push_back(a);
        };
        Line p;
        for(int j=0;j<3;j++){
            int x=col?rr[j]:cc[j];
            auto f=base[col?4*x+b:x];
            for(int i=0;i<4;i++)p.b[4*x+i]=f.b[i];
        }
        if(k>2)cliques(p,8-k,localGraph[col],v,add);
        else{
            // Two per cell. Extend by a pair in each of three cells.
            auto next=[&](auto&& self,int j,Line avail)->void{
                if(j==3){add();return;}
                int x=col?rr[j]:cc[j],h=col?4*x+b:x;
                Cell f;
                for(int t=0;t<4;t++)f.b[t]=avail.b[4*x+t];
                for(int u=f.first();u>=0;u=f.first(u/64)){
                    f.clear(u);Cell g=f&same[u];
                    for(int w=g.first();w>=0;w=g.first(w/64)){
                        g.clear(w);
                        if(keyPair[h][u][w]<anchor)continue;
                        int y=v[j*2]=x*256+u,z=v[j*2+1]=x*256+w;
                        self(self,j+1,avail&localGraph[col][y]&localGraph[col][z]);
                    }
                }
            };
            next(next,0,p);
        }
        return result;
    }
    // Exact local clique extension. A solution must fill every remaining
    // line. We may choose the one with the cheapest search, then continue
    // with lines parallel to it. Ignoring perpendicular quotas is safe.
    void complete(Cell* cells,const int* req,int dir,int todo,int which){
        int s=which,need=req[s];
        Line pool;
        for(int j=0;j<3;j++){
            int x=dir?rr[j]:cc[j],l=dir?3*j+s:3*s+j;
            for(int h=0;h<4;h++)pool.b[x*4+h]=cells[l].b[h];
        }
        int v[8];todo^=1<<s;
        auto more=[&](){
            if(todo==0)check(false,"32 words with equal margins");
            if(__builtin_popcount(todo)==2)stats.first++;else stats.second++;
            Cell child[9];int best=100000,pick=-1;
            for(int a=0;a<3;a++)if((todo>>a)&1){
                int n=0;
                for(int j=0;j<3;j++){
                    int l=dir?3*j+a:3*a+j;
                    Cell f=cells[l];
                    for(int i=0;i<need;i++){
                        int x=v[i]/256,m=v[i]%256;
                        int y=dir?word(x,cc[s],m):word(rr[s],x,m);
                        f=f&eligible[y][rem[l]];
                    }
                    child[l]=f;n+=f.count();
                }
                if(n<req[a])return;
                if(n*(12-req[a])<best){best=n*(12-req[a]);pick=a;}
            }
            complete(child,req,dir,todo,pick);
        };
        if(k!=3 || need<=3 || __builtin_popcount(todo)<2){
            cliques(pool,need,localGraph[dir],v,more);return;
        }
        // With >=4 remaining words and 3 remaining cells, at least
        // one cell must have a pair. If 6+ words are needed, then
        // at least two cells have pairs (otherwise there are at most
        // 3+1+1 words). In this case we can ignore the largest cell
        // when picking a pair. This enumeration may repeat a line.
        const Line* G=localGraph[dir];
        int omit=-1;
        if(need>=6){
            int large=0;
            for(int i=0;i<3;i++){
                int l=dir?3*i+s:3*s+i;
                int cnt=cells[l].count();
                if(cnt>large){omit=i;large=cnt;}
            }
        }
        for(int i=0;i<3;i++){
            if(omit==i)continue;
            int x=dir?rr[i]:cc[i],l=dir?3*i+s:3*s+i;
            Cell f=cells[l];
            for(int j=0;j<4;j++)while(f.b[j]){
                int a=64*j+__builtin_ctzll(f.b[j]); f.b[j]&=f.b[j]-1;
                Cell g=f&same[a];
                for(int u=j;u<4;u++)while(g.b[u]){
                    int b=64*u+__builtin_ctzll(g.b[u]);g.b[u]&=g.b[u]-1;
                    v[0]=x*256+a;v[1]=x*256+b;
                    auto next=pool&G[v[0]]&G[v[1]];
                    if(next.count()>=need-2)
                        cliques(next,need-2,G,v+2,more);
                }
            }
        }
    }
    // If every cell needs exactly two words, try an unordered pair
    // in a smallest cell, updating each remaining pool before recursing.
    void pairs(const Cell* p,unsigned mask,int s){
        Cell f=p[s];
        mask ^= 1u<<s;
        for(int u=f.first();u>=0;u=f.first(u/64)){
            f.clear(u);
            Cell g=same[u]&f;
            for(int v=g.first();v>=0;v=g.first(v/64)){
                g.clear(v);
                int h=rem[s];
                if(keyPair[h][u][v]<anchor)continue;
                if(!mask)check(false,"32 words with two in every cell");
                int a=word(h/4,h%4,u),b2=word(h/4,h%4,v);
                Cell child[9];int best=257,pick=-1;
                for(unsigned t=mask;t;t&=t-1){
                    int i=__builtin_ctz(t);
                    child[i]=p[i]&eligible[a][rem[i]]&eligible[b2][rem[i]];
                    int n=child[i].count();
                    if(n<2){pick=-1;break;}
                    if(n<best){best=n;pick=i;}
                }
                if(pick>=0)pairs(child,mask,pick);
            }
        }
    }
    void finish(const Arm& row,const Arm& col){
        stats.joins++;
        Cell p[9];
        if(k==2){
            int best=257,pick=-1;
            for(int i=0;i<9;i++){
                p[i]=row.open[i]&col.open[i];int n=p[i].count();
                if(n<2)return;
                if(n<best){best=n;pick=i;}
            }
            pairs(p,511,pick);return;
        }
        int nr[3]={},nc[3]={};
        for(int i=0;i<9;i++){
            p[i]=row.open[i]&col.open[i];int n=p[i].count();
            nr[i/3]+=n;nc[i%3]+=n;
        }
        int best=100000,which=-1,dir=-1,need[2][3];
        for(int i=0;i<3;i++){
            need[0][i]=8-col.counts[rr[i]];need[1][i]=8-row.counts[cc[i]];
            for(int d=0;d<2;d++){
                int n=d?nc[i]:nr[i];
                if(n<need[d][i])return;
                int cost=n*(12-need[d][i]);
                if(cost<best){best=cost;which=i;dir=d;}
            }
        }
        complete(p,need[dir],dir,7,which);
    }
    void join(Seed s){
        smallSort(s,k);
        if(!minimal(s))return;
        stats.seeds++;
        anchor=keyPair[b][s[0]][s[1]];
        for(int j=0;j<16;j++){
            Cell f=eligible[word(0,b,s[0])][j];
            for(int l=1;l<k;l++)f=f&eligible[word(0,b,s[l])][j];
            base[j]=f;
        }
        auto R=arms(false);auto C=arms(true);
        stats.rows+=R.size();stats.cols+=C.size();
        if(R.empty()||C.empty())return;
        // Transpose incidence, then subtract every conflicting column arm.
        size_t w=(C.size()+63)/64;int n=8-k;
        vector<u64> incidence(1024*w),ok(1024*w);
        for(size_t i=0;i<C.size();i++)for(int j=0;j<n;j++)
            incidence[(C[i].added[j]>>2)*w+i/64]|=u64(1)<<(i%64);
        bool seen[1024]={};
        for(auto& r:R){
            const u64* p[6];
            for(int j=0;j<n;j++){
                int u=r.added[j];u64* out=ok.data()+u*w;
                if(!seen[u]){
                    seen[u]=true;fill(out,out+w,~u64(0));
                    if(C.size()%64)out[w-1]=(u64(1)<<(C.size()%64))-1;
                    for(int t=1;t<4;t++){
                        int l=4*t+b;Cell f=base[l];f.subtract(eligible[u][l]);
                        for(int m=f.first();m>=0;m=f.first(m/64)){
                            f.clear(m);auto q=incidence.data()+(t*256+m)*w;
                            for(size_t a=0;a<w;a++)out[a]&=~q[a];
                        }
                    }
                }
                p[j]=out;
            }
            for(int j=n;j<6;j++)p[j]=p[0];
            for(size_t a=0;a<w;a++){
                u64 bits=p[0][a]&p[1][a]&p[2][a]&p[3][a]&p[4][a]&p[5][a];
                for(;bits;bits&=bits-1)finish(r,C[a*64+__builtin_ctzll(bits)]);
            }
        }
    }
    void run(){
        Cell all;for(auto &x:all.b)x=~u64(0);
        Seed s={};auto step=[&](){join(s);};
        cliques(all,k,same,s.data(),step);
        constexpr u64 seeds[3][2]={{660,1922},{1662,4838},{169,447}};
        constexpr u64 joins[3][2]={{79503194,228746930},{163416151,450278413},{502315,997071}};
        check(stats.seeds==seeds[k-2][b],"anchor orbit count");
        check(stats.joins==joins[k-2][b],"balanced cross count");
        cout<<"anchor "<<k<<" last "<<b<<" seeds "<<stats.seeds<<" arms "<<stats.rows<<" "<<stats.cols
            <<" joined "<<stats.joins;
        if(k>2)cout<<" one more line "<<stats.first<<" two "<<stats.second;
        cout<<" elapsed "<<elapsed()<<endl;
    }
};
// Yeung's known lower bound, as reproduced in the note in PR #237.
// Lexicographic order of the four symbols, encoded in base four.
void lower(){
    constexpr int w[]={ 63, 69, 218, 484, 546, 604, 941, 963, 1201, 1296, 1386, 1423, 1686, 1784, 1801,
                       1911, 2088, 2131, 2457, 2613, 2688, 2799, 2846, 3276, 3334, 3453, 3659, 3936, 4026, 4053 };
    static_assert(sizeof(w)/sizeof(int)==30);
    int hist[7]={};
    for(int i=0;i<30;i++){
        check(w[i]>=0 && w[i]<4096,"witness range");
        for(int j=0;j<i;j++){
            int d=edit(w[i],w[j]);
            check(d>=4,"witness distance");hist[d]++;
        }
    }
    cout<<"lower bound 30, distance 4/5/6 counts "<<hist[4]<<" "<<hist[5]<<" "<<hist[6]<<endl;
}
int main(){
    init();lower();setup();
    imbalance();
    for(int k:{4,3,2})for(int b:{0,1})Block(k,b).run();
    cout<<"PASS no clique of size 32. Upper bound 31."<<endl;
    cout<<R"({"interval":["30","31"]})"<<endl;
}
```
