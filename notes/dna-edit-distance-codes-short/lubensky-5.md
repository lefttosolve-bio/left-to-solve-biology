# A first-letter bound for quaternary edit codes of length six

**Every quaternary code of length six with minimum Levenshtein distance at least three has at most 160 words.** This improves the upper endpoint 170 in [PR #558](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/558). The lower endpoint remains [Yeung's 120](https://abrahamyeung.com/edit-codes/). The exact maximum is open.

The proof reduces the problem to two exclusions at length five. Both use a weaker condition between parts than the full edit constraint. The complete verifier below implements a deterministic exhaustive search with integer arithmetic. This standalone note is for human review.

## Reduction to length five

Use the alphabet 0,1,2,3. Each insertion, deletion and substitution costs one. Partition a hypothetical code of size 161 by first letter. Remove the common initial letter within each part. Prefixing both words with the same letter preserves every edit script on their tails, so the four resulting codes have minimum edit distance at least three. Across different parts the tails must have Hamming distance at least two. Otherwise substituting the initial letter and at most one more letter suffices.

Call two length-five edit codes a pair if all their cross Hamming distances are at least two. Three finite claims suffice.

1. Every length-five code of minimum edit distance three has at most 44 words.
2. There is no pair of sizes 41 and 40.
3. There is no pair of sizes 44 and 39.

Write the part sizes as a ≥ b ≥ c ≥ d. Then a ≥ 41. If a ≤ 43, we have b ≥ 40 since 43 + 3·39 = 160. Taking subsets in the two largest parts contradicts claim 2. If a = 44, then b ≥ 39 since 44 + 3·38 = 158. This contradicts claim 3. Claim 1 covers all possibilities for a. A larger code would contain a subset of size 161.

## Exhaustive search

The verifier first lists every length-five code U of size 41 up to a common permutation of the four letters and optional reversal. These 48 maps preserve edit distance and Hamming distance. Applying the same map to both shorter codes preserves the test for a partner. No invariance of either code is required. The argument uses reversal only after passing to the weaker condition on pairs of tails.

### Testing pairs of words

For two words of the same length, distance below three means either Hamming distance below three or a common word after deleting one letter of each. In at most two operations, a length change has to be paired with the opposite change. An inserted letter that is immediately removed leaves the word unchanged. Otherwise the surviving letters give a common deletion. Conversely both tests produce scripts of cost at most two. This explains `good` in the source.

### Listing the first code

In a length-five code, call the set with initial letter q row q. All its four-letter tails are mutually compatible after cancelling the same letter. A row has at most 16 members because two tails agreeing on any two fixed positions would give two five-letter words differing in at most two positions. A largest row in U has size k from 11 to 16. Rename that letter to 0 and keep one sorted representative under the six permutations fixing 0.

For a fixed row the mask stores the possible tails in sixteen cells indexed by the last two letters. The other two letters choose the bit inside the cell. At most one entry per cell can be chosen. The number of distinct pairs in one other pair of positions is also an upper bound. In the source the four tail letters occur in reverse order in the table, so this second projection takes the first and third table digits.

The routine `choices` selects a nonempty cell, giving priority to cells with a single entry. It tries every entry in the cell with the remaining choices restricted to compatible tails. Then it skips that cell entirely. Skipping stops once fewer cells than required remain. Thus every valid row is visited. The optional AVX2 instructions operate on the sixteen unsigned 16-bit cells. They implement the two counting tests and the priority rule. A scalar implementation is included.

After the initial row, assign the remaining rows fixed indices in order of decreasing pool size. Process rows by decreasing number of selected words, breaking ties by decreasing index. If r rows remain and their sizes must sum to s, the next size is at least the ceiling of s/r. It cannot exceed the previous size. A tie is forbidden when it violates the index ordering. If the next size equals s/r exactly, all remaining rows must have that same size, so the highest remaining index comes first. The initial row is exempted from this tie rule. Each chosen word restricts all remaining rows by intersection with its compatibility masks. The search tries all possible next rows and keeps the lexicographically least image of each completed code under the 48 maps.

### Extensions and partner tests

* For claim 1, intersect the compatibility masks of the 41 words in U. Enumerate triples of mutually compatible extra words from this pool in increasing pool order. For each triple, require the set of possible later extensions to be empty. Every 45-word code contains a 41-word subset, and its four extras in pool order would violate this check. Store all 44-word codes reached, again up to the 48 maps.
* For claim 2, start with all 1,024 possible words and remove those at Hamming distance zero or one from any word of U. The removed balls are disjoint because U has minimum Hamming distance at least three. Each contains 16 words. The remaining pool has exactly 368 elements. Search for a 40-word edit code in this pool. This time the row order is fixed using the entire available pool, and the same tie rule applies to all four rows. The choice of first letter is unrestricted by symmetry. A single success would abort the verifier.
* For claim 3, repeat the partner test on all 44-word representatives, searching for 39 words among the 320 remaining words. This list of representatives is exhaustive because every 44-word code contains a 41-word subset. Mapping the subset to a representative also maps the three extra words into the corresponding extension pool.

## Reproduction

Save the C++ block below as `verify.cpp`. On a 64-bit Linux system with GCC supporting C++20 and OpenMP, run

```sh
g++ -std=c++20 -O3 -march=native -fopenmp verify.cpp -o verify
./verify 8 41 11 16 40 codes41.txt
sha256sum codes41.txt codes41.txt.max
```

The first argument selects the number of threads. The default without arguments is a complete single-thread search with no output file. The remaining numeric arguments in this command select the first code size, the inclusive range of largest row sizes and the second code size. The last argument requests sorted files of representatives. The verifier needs no download, external solver, precomputed input or random choices.

| Largest row | Possible rows | After fixing 0 and permuting the other letters | Completions before final deduplication | Classes within this row size |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 12 | 2 | 35 | 35 |
| 15 | 192 | 32 | 2,718 | 2,718 |
| 14 | 1,680 | 280 | 21,146 | 20,949 |
| 13 | 18,096 | 3,020 | 292,441 | 213,874 |
| 12 | 737,622 | 122,941 | 1,256,548 | 893,059 |
| 11 | 17,669,880 | 2,944,980 | 2,321,931 | 1,010,355 |

The row totals overlap because reversal may change the largest initial-letter class. The union gives **1,375,734 classes**. The totals in the third and fourth columns are 3,071,255 and 3,894,819. For the partner searches on 41-word representatives, 26,231,793 first rows and 328 pairs of rows meet their respective size requirements. None can be continued to a third row of the required size. In the 44-word test no second row survives. The selected output below omits the elapsed times.

```text
total 3071255 344770151 19585556 3894819 classes 1375734
partners 1375734 size 40 26231793 328 0 0 classes 0
size44 classes 55
partners 55 size 39 2835 0 0 0 classes 0
E4(5,3) <= 44
E4(6,3) <= 160
```

The files use sorted five-digit words separated by single spaces, sorted lines and an LF after every line. SHA-256 digests allow comparison of runs. The search establishes the exclusions directly.

```text
d740616d8670baaf1cd91b470a84fe48dd56bebc2441fbfd2ea19a70a1031bf2  codes41.txt
3740a699b7eb684085f9a2c45a95b7c80ae189061a9ce5532e283db670c5edae  codes41.txt.max
```

The complete search took 1,079.76 seconds with eight OpenMP threads on a Ryzen 9 6900HS laptop shared with other active searches. Runtime depends on hardware and load.

### A quicker proof of 164

Running `./verify 8 42 11 16 41 codes42.txt` instead gives **68,876 classes** of 42-word codes and excludes a pair of sizes 42 and 41. This proves an upper bound of 164 by itself. A code of size 165 has a ≥ 42 and b ≥ 41 since 44 + 3·40 = 164. The same extension test rules out 45 at length five. The SHA-256 digest of `codes42.txt` is `aec0d82eeb30df41a876d1eba030455b1efeaa910e1d2aafa8327480cc5e788e`.

## Additional result at length five

The same enumeration gives **55 equivalence classes of optimal 44-word codes** at length five, or **2,268 labeled codes**. There are 3 orbits of size 12, 11 of size 24 and 41 of size 48. The equivalence group is the same group of 48 maps used for U. The known optimum itself is due to Houghten.

The optional Python program at the end uses `codes41.txt` from the native verifier. It computes distances by the ordinary insertion, deletion and substitution recurrence on prefixes. For each U it finds all words individually compatible with U and then all compatible triples among them. It checks that no such triple admits a fourth extra word and expands the resulting codes under all 48 maps. An additional count weights each U by its orbit size, equal to 48 divided by the number of maps fixing U. Each labeled code of size m occurs once per 41-word subset. Dividing by the binomial coefficient C(m,41) gives the labeled count. Save the Python block as `recheck41.py` and run `python3 -I -S -B recheck41.py codes41.txt`.

The labeled counts obtained by the optional program are as follows.

| Words per code | Labeled codes |
| ---: | ---: |
| 41 | 66,028,320 |
| 42 | 3,291,328 |
| 43 | 118,192 |
| 44 | 2,268 |

Of the 1,375,734 classes with 41 words, 1,375,446 have trivial stabilizer and 288 have stabilizer of order two. Exactly 123,343 have no additional compatible word. The optional program checks the extension census using the native output. Exhaustiveness of the initial list and the tests on partner codes come from the native search.

## Context and credit

[Houghten's table](https://cosc.brocku.ca/~shoughten/quaternaryedit.html) records the exact value 44 at length five and the resulting upper bound 176 at length six. [Yeung's table](https://abrahamyeung.com/edit-codes/) lists 120 to 176. The earlier contributions [#459](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/459), [#470](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/470) and [#558](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/558) improve the upper endpoint via Hamming bounds. The row argument here uses the edit condition inside each of the two shorter codes. [#237](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/237) uses endpoint classes and a native replay for the distance-four problem. OpenAI Codex developed the search and prepared this note and its verification programs.

## Complete verifier

```cpp
// Exact finite search on words over {0,1,2,3}. C++20 with OpenMP.
// No external data or solver. AVX2 only accelerates 16-bit cell counts.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif

using namespace std;
using Count = uint64_t;
using Code = vector<uint16_t>;
using Clock = chrono::steady_clock;
const auto epoch = Clock::now();
static double seconds() { return chrono::duration<double>(Clock::now()-epoch).count(); }
static void require(bool test, const char* message) {
    if (!test) throw runtime_error(message);
}

// A 16 by 16 table of possible four-letter tails, indexed by two pairs.
// The least significant base-4 digit of the tail is its last letter.
struct alignas(32) Mask {
    uint16_t cell[16]{};
    void add(int v) { cell[v/16] |= 1u << (v%16); }
    int size() const {
        int n=0;
        for (auto v:cell) n+=popcount(v);
        return n;
    }
    Mask operator&(const Mask& b) const {
        Mask c;
        for (int i=0;i<16;++i) c.cell[i]=cell[i]&b.cell[i];
        return c;
    }
    // Even bit 2*i represents cell i. Only one entry per nonempty
    // cell can be chosen because the row letter and two digits agree.
    unsigned occupied(unsigned& single) const {
#ifdef __AVX2__
        __m256i v;
        memcpy(&v,cell,32);
        auto empty=[](__m256i w) {
            return unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi16(w,_mm256_setzero_si256())));
        };
        unsigned a=~empty(v)&0x55555555u;
        single=a & empty(_mm256_and_si256(v,_mm256_sub_epi16(v,_mm256_set1_epi16(1))));
        return a;
#else
        unsigned a=0;
        single=0;
        for (int i=0;i<16;++i) if (cell[i]) {
            a|=1u<<(2*i);
            if (has_single_bit(cell[i])) single|=1u<<(2*i);
        }
        return a;
#endif
    }
    // Count distinct pairs made of the first and third table digits.
    int projection() const {
#ifdef __AVX2__
        __m256i v;
        memcpy(&v,cell,32);
        // OR all four cells with the same first digit. Keep bit zero
        // in each nonempty nibble. Spread to the four bits of the nibble.
        v=_mm256_or_si256(v,_mm256_srli_epi64(v,32));
        v=_mm256_or_si256(v,_mm256_srli_epi64(v,16));
        v=_mm256_or_si256(v,_mm256_srli_epi64(v,1));
        v=_mm256_or_si256(v,_mm256_srli_epi64(v,2));
        v=_mm256_and_si256(v,_mm256_set1_epi64x(0x1111));
        v=_mm256_mullo_epi16(v,_mm256_set1_epi16(15));
        return popcount(unsigned(_mm256_movemask_epi8(v)))+
               popcount(unsigned(_mm256_movemask_epi8(_mm256_slli_epi64(v,4))));
#else
        int n=0;
        for (int a=0;a<16;a+=4) {
            unsigned h=cell[a]|cell[a+1]|cell[a+2]|cell[a+3];
            for (int b=0;b<16;b+=4) n+=bool(h&(15u<<b));
        }
        return n;
#endif
    }
};
using Pool = array<Mask,4>;
static Pool whole, compatible[1024], far2[1024];
static int image[48][1024], rename_tail[6][256];
static int physical[256], address[256];

static int omit(int x, int j) {
    int m=(1<<(2*j))-1;
    return (x&m) | ((x>>2)&~m);
}
static int hamming(int a,int b) {
    unsigned x=a^b;
    return popcount((x|(x>>1))&0x155u);
}
static bool good(int a,int b) {
    if (hamming(a,b)<3) return false;
    for (int i=0;i<5;++i) for (int j=0;j<5;++j)
        if (omit(a,i)==omit(b,j)) return false;
    return true;
}
static void initialize() {
    // Enumerate by last letters first. The proof is independent of this order.
    for (int v=0;v<256;++v) {
        int t=0;
        for (int j=0;j<4;++j) t=4*t+((v>>(2*j))&3);
        physical[v]=t;
        address[t]=v;
        for (Mask& p:whole) p.add(v);
    }
    for (int x=0;x<1024;++x) for (int y=0;y<1024;++y) {
        if (good(x,y)) compatible[x][y/256].add(address[y%256]);
        if (hamming(x,y)>=2) far2[x][y/256].add(address[y%256]);
    }
    array<int,4> pi={0,1,2,3};
    int u=0;
    do {
        for (int x=0;x<1024;++x) {
            int a=0,b=0;
            for (int j=0;j<5;++j) {
                int t=pi[(x>>(2*j))&3];
                a|=t<<(2*j);
                b=4*b+t;
            }
            image[2*u][x]=a;
            image[2*u+1][x]=b;
            if (pi[0]==0 && x<256) rename_tail[u][x]=a;
        }
        ++u;
    } while (next_permutation(pi.begin(),pi.end()));
    require(u==24,"alphabet group");
}
static Code canonical(const Code& words) {
    // At the least bit at which two incidence vectors differ,
    // the set containing that point comes first in lexicographic order.
    array<uint64_t,16> key{};
    bool unset=true;
    for (const auto& map:image) {
        array<uint64_t,16> candidate{};
        for (int v:words) {
            unsigned w=map[v];
            candidate[w/64] |= uint64_t(1)<<(w%64);
        }
        if (unset) {key=candidate; unset=false; continue;}
        for (int j=0;j<16;++j) if (uint64_t t=key[j]^candidate[j]) {
            if (candidate[j]&(t&-t)) key=candidate;
            break;
        }
    }
    Code best;
    best.reserve(words.size());
    for (int j=0;j<16;++j)
        for (uint64_t v=key[j];v;v&=v-1) best.push_back(64*j+countr_zero(v));
    return best;
}
static void validate(const Code& a,int size) {
    require(int(a.size())==size,"wrong size");
    for (int i=0;i<size;++i) {
        require(a[i]<1024,"word range");
        for (int j=0;j<i;++j) {
            int v=address[a[j]%256];
            require((compatible[a[i]][a[j]/256].cell[v/16]>>(v%16))&1,"edit distance");
        }
    }
}
using Row=array<uint8_t,16>;

// Select need more entries. Try singleton cells first. In each branch choose
// one entry of the current cell, then skip the entire cell for later branches.
template<class Callback>
static void choices(Mask p,int need,Row& row,Callback& visit) {
    if (need==0) { visit(row); return; }
    unsigned single;
    unsigned cells=p.occupied(single);
    int surplus=popcount(cells)-need;
    if (surplus<0 || p.projection()<need) return;
    for (;surplus>=0;--surplus) {
        unsigned i=countr_zero(single ? single : cells)/2;
        cells ^= 1u<<(2*i);
        single &= cells;
        unsigned options=p.cell[i];
        p.cell[i]=0;
        for (;options;options&=options-1) {
            int tail=physical[16*i+countr_zero(options)];
            row[need-1]=uint8_t(tail);
            // Common initial letters may be cancelled.
            if (need==1) visit(row);
            else choices(p&compatible[tail][0],need-1,row,visit);
        }
    }
}

// Fix any largest initial-letter class and rename that letter to zero.
// In its S3 orbit keep the lexicographically least sorted list.
static bool representative(const Row& r,int k) {
    auto less=[](const Mask& a,const Mask& b) {
        for (int j=0;j<16;++j) {
            unsigned x=a.cell[j]^b.cell[j];
            if (x) return bool(a.cell[j]&(x&-x));
        }
        return false;
    };
    Mask a;
    for (int i=0;i<k;++i) a.add(r[i]);
    for (int t=1;t<6;++t) {
        Mask b;
        for (int i=0;i<k;++i) b.add(rename_tail[t][r[i]]);
        if (less(b,a)) return false;
    }
    return true;
}

// For each unfinished letter take its remaining sets of tails. Process
// rows by decreasing size, resolving ties by decreasing index in a fixed row order.
struct Search {
    int target;
    Count calls[4]{};
    uint16_t chosen[64]{};
    int order[4]={0,1,2,3};
    set<Code> answers;
    bool reject;
    explicit Search(int n,bool must_be_empty=false):target(n),reject(must_be_empty) {}

    void order_rows(const Pool& p,int begin) {
        iota(order,order+4,0);
        // Among ties try the row with the smallest pool first.
        for (int i=begin;i<4;i++) for (int j=i+1;j<4;j++)
            if (p[order[i]].size()<p[order[j]].size()) swap(order[i],order[j]);
    }
    void descend(const Pool& p,unsigned rows,int left,int cap,int previous) {
        if (!rows) {
            require(left==0,"unfinished");
            Code w(chosen,chosen+target);
            validate(w,target);
            require(!reject,"a second row group is possible");
            answers.insert(canonical(w));
            return;
        }
        int r=popcount(rows);
        for (int q=3;q>=0;--q) if (rows&(1u<<q)) {
            int hi=min(left,cap-(q>previous));
            unsigned future=rows^(1u<<q);
            int lo=(left+r-1)/r;
            for (int k=lo;k<=hi;++k) {
                if (r*k==left && (future>>(q+1))) continue;
                Row row{};
                auto accept=[&](const Row& a) {
                    ++calls[4-r];
                    Pool next=p;
                    for (int i=0;i<k;++i) {
                        int w=256*order[q]+a[i];
                        chosen[target-left+i]=w;
                        for (unsigned f=future;f;f&=f-1) {
                            int j=order[countr_zero(f)];
                            next[j]=next[j]&compatible[w][j];
                        }
                    }
                    descend(next,future,left-k,k,q);
                };
                choices(p[order[q]],k,row,accept);
            }
        }
    }
    void start(const Row& root,int k) {
        Pool p=whole;
        ++calls[0];
        for (int i=0;i<k;++i) {
            chosen[i]=root[i];
            for (int q=1;q<=3;++q) p[q]=p[q]&compatible[root[i]][q];
        }
        order_rows(p,1);
        descend(p,14u,target-k,k,4);
    }
};
static void combine(Search& a,const Search& b) {
    for (int j=0;j<4;++j) a.calls[j]+=b.calls[j];
    a.answers.insert(b.answers.begin(),b.answers.end());
}
static void stats(const Search& s) {
    for (Count n:s.calls) cout<<n<<" ";
    cout<<"classes "<<s.answers.size()<<" time "<<seconds()<<endl;
}
static void enumerate5(Search& all,int k,int threads) {
    vector<Row> roots;
    Row row{};
    Count raw=0;
    auto save=[&](const Row& a) {
        ++raw;
        if (representative(a,k)) roots.push_back(a);
    };
    choices(whole[0],k,row,save);
    cout<<"size "<<all.target<<" first "<<k<<" raw "<<raw<<" roots "<<roots.size()<<" time "<<seconds()<<endl;
    Search block(all.target);
    #pragma omp parallel num_threads(threads)
    {
        Search local(all.target);
        #pragma omp for schedule(dynamic,32)
        for (int i=0;i<int(roots.size());++i) local.start(roots[i],k);
        #pragma omp critical
        combine(block,local);
    }
    stats(block);
    combine(all,block);
}

static void check_extensions(const Code& u,int upper,set<Code>& top) {
    Pool p=whole;
    for (int w:u) for (int q=0;q<4;++q) p[q]=p[q]&compatible[w][q];
    Code possible;
    for (int q=0;q<4;++q) for (int j=0;j<16;++j)
        for (unsigned x=p[q].cell[j];x;x&=x-1)
            possible.push_back(256*q+physical[16*j+countr_zero(x)]);
    // No set of upper+1-|u| mutually compatible extra words may remain.
    Code current=u;
    auto test=[&](auto& self,const Code& candidates,int need)->void {
        require(need>0,"too many extensions");
        if (need==1) {
            require(candidates.empty(),"too many extensions");
            top.insert(canonical(current));
            return;
        }
        for (int i=0;i+need-1<=int(candidates.size());++i) {
            Code next;
            for (int j=i+1;j<int(candidates.size());++j)
                if (good(candidates[i],candidates[j])) next.push_back(candidates[j]);
            current.push_back(candidates[i]);
            self(self,next,need-1);
            current.pop_back();
        }
    };
    test(test,possible,upper+1-int(u.size()));
}
static void partner(const set<Code>& representatives,int goal,int threads,set<Code>& top) {
    vector<Code> classes(representatives.begin(),representatives.end());
    Search total(goal,true);
    #pragma omp parallel num_threads(threads)
    {
        Search inner(goal,true);
        set<Code> maxima;
        #pragma omp for schedule(dynamic,8)
        for (int i=0;i<int(classes.size());++i) {
            const Code& u=classes[i];
            check_extensions(u,44,maxima);
            Pool p=whole;
            for (int w:u) for (int j=0;j<4;++j) p[j]=p[j]&far2[w][j];
            int count=0;
            for (auto v:p) count+=v.size();
            require(count==1024-16*int(u.size()),"volume");
            inner.order_rows(p,0);
            inner.descend(p,15u,goal,16,4);
        }
        #pragma omp critical
        {
            combine(total,inner);
            top.insert(maxima.begin(),maxima.end());
        }
    }
    cout<<"partners "<<classes.size()<<" size "<<goal<<" ";
    stats(total);
}
static void write(const string& path,const set<Code>& s) {
    ofstream out(path);
    for (const Code& c:s) {
        for (size_t j=0;j<c.size();++j) {
            if (j) out<<" ";
            for (int d=4;d>=0;--d) out<<((c[j]>>(2*d))&3);
        }
        out<<"\n";
    }
    out.close();
    require(bool(out),"write failed");
}
int main(int argc,char** argv) {
    int threads=argc>1 ? stoi(argv[1]) : 1;
    int target=argc>2 ? stoi(argv[2]) : 41;
    int kmin=argc>3 ? stoi(argv[3]) : (target+3)/4;
    int kmax=argc>4 ? stoi(argv[4]) : 16;
    int goal=argc>5 ? stoi(argv[5]) : 40;
    require(threads>=1 && threads<=64 && target>=40 && target<=44,"arguments");
    require(kmin>=(target+3)/4 && kmin<=kmax && kmax<=16 && goal>=0 && goal<=64,"range");
    initialize();
    Search all(target);
    for (int k=kmax;k>=kmin;--k) enumerate5(all,k,threads);
    cout<<"total ";
    stats(all);
    if (argc>6) write(argv[6],all.answers);
    set<Code> top;
    if (goal) {
        partner(all.answers,goal,threads,top);
        cout<<"size44 classes "<<top.size()<<endl;
        if (argc>6) write(string(argv[6])+".max",top);
    }
    bool sharpen = goal==40 && target==41;
    if (sharpen) {
        set<Code> checked;
        partner(top,39,threads,checked);
        require(checked==top,"size 44 census");
    }
    if (kmin==(target+3)/4 && kmax==16 && goal>0) {
        cout<<"E4(5,3) <= 44\n";
        cout<<"E4(6,3) <= "<<max(4*(target-1),44+3*(goal-1)-int(sharpen))<<endl;
    }
}
```

## Optional extension census

```python
"""Recount extensions of all length-five codes with 41 words. Standard library only."""
import hashlib
import itertools
from collections import Counter
from math import comb
import sys

def require(test):
    if not test:
        raise ValueError("check failed")

def indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low

def distance(x, y):
    row = list(range(6))
    for i, a in enumerate(x, 1):
        next_row = [i]
        for j, b in enumerate(y, 1):
            next_row.append(min(row[j] + 1, next_row[-1] + 1, row[j-1] + (a != b)))
        row = next_row
    return row[5]

alpha = "0123"
words = ["".join(w) for w in itertools.product(alpha, repeat=5)]
idx = {s:i for i,s in enumerate(words)}
all_bits = (1 << len(words)) - 1
allow = [all_bits] * len(words)
for i, x in enumerate(words):
    allow[i] ^= 1 << i
    for j in range(i):
        if distance(x, words[j]) < 3:
            allow[i] ^= 1 << j
            allow[j] ^= 1 << i

actions = []
for p in itertools.permutations(alpha):
    tr = str.maketrans(alpha, "".join(p))
    for step in (1, -1):
        actions.append(tuple(idx[w.translate(tr)[::step]] for w in words))

sizes, labeled, extend, stabilizers = Counter(), Counter(), Counter(), Counter()
images = set()
total = 0
digest = hashlib.sha256()
previous = ()
with open(sys.argv[1], "rb") as f:
    for line in f:
        digest.update(line)
        u = tuple(idx[w] for w in line.decode("ascii").split())
        require(len(u) == 41 and previous < u and u == tuple(sorted(u)))
        previous = u
        free = all_bits
        for i in u:
            require((free >> i) & 1)
            free &= allow[i]
        total += 1
        members = set(u)
        fixed = sum(all(h[v] in members for v in u) for h in actions)
        require(fixed and 48 % fixed == 0)
        stabilizers[fixed] += 1
        weight = 48 // fixed
        labeled[41] += weight
        extend[free.bit_count()] += 1
        for i in indices(free):
            labeled[42] += weight
            free ^= 1 << i
            two = free & allow[i]
            for j in indices(two):
                labeled[43] += weight
                two ^= 1 << j
                three = two & allow[j]
                for k in indices(three):
                    labeled[44] += weight
                    require(not (three & allow[k]))
                    t = tuple(sorted(u + (i,j,k)))
                    if t not in images:
                        orbit = {tuple(sorted(h[v] for v in t)) for h in actions}
                        sizes[len(orbit)] += 1
                        images.update(orbit)
require(digest.hexdigest() == "d740616d8670baaf1cd91b470a84fe48dd56bebc2441fbfd2ea19a70a1031bf2")
require(sizes == {12:3, 24:11, 48:41} and len(images) == 2268 and total == 1375734)
for n in range(41, 45):
    require(labeled[n] % comb(n, 41) == 0)
    labeled[n] //= comb(n, 41)
require(labeled[42] == 3291328 and labeled[44] == len(images))
print("41 classes", total, "stabilizers", sorted(stabilizers.items()))
print("additional candidates", sorted(extend.items()))
print("labeled", sorted(labeled.items()))
print("44 classes", sum(sizes.values()), "orbit sizes", sorted(sizes.items()))
```
