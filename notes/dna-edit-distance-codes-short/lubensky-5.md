# A first-letter bound for quaternary edit codes of length six

**Every quaternary code of length six and minimum Levenshtein distance at least three has at most 154 words.** This improves the bounds [155](https://github.com/lubensky/left-to-solve-biology/blob/e6297e97d00411e35f48b42ef6cf9c5c828c4638/notes/dna-edit-distance-codes-short/lubensky-5.md), [156](https://github.com/lubensky/left-to-solve-biology/blob/31516befd5b984220a7c0214d5892b013a08788b/notes/dna-edit-distance-codes-short/lubensky-5.md) and 160 in earlier versions of this note and 170 in [PR #558](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/558). A [120-word construction](https://abrahamyeung.com/edit-codes/) is known. The exact maximum remains open.

The proof below reduces the question to five finite exclusions for words of length five. The program performs a deterministic search using integer arithmetic, with no external data, solver or random choices. The note is for human review.

## Reduction

Write the alphabet as 0,1,2,3. Each insertion, deletion and substitution has cost one. Split a code according to the first letter. Remove the common first letter in each part. An edit script on the tails still works after adjoining the common letter. Hence each part has minimum edit distance at least three. Tails from different parts must have Hamming distance at least two, since otherwise changing the first letter and at most one other would suffice.

Call two codes of length five and minimum edit distance at least three compatible if all their cross Hamming distances are at least two. The verifier establishes five statements.

1. There is no code of size 45.
2. There is no compatible pair of sizes 44 and 37.
3. There is no compatible pair of sizes 41 and 38.
4. There is no compatible pair of sizes 40 and 39.
5. There are no three pairwise compatible codes of size 39.

Let a ≥ b ≥ c ≥ d be the four part sizes. By the first exclusion, a ≤ 44. Taking subsets if necessary, the next three exclusions give the first three rows of the table. If a ≤ 39, a total of at least 155 would require at least three parts of size 39. The fifth exclusion rules this out.

| Largest part | Bound on the total |
| --- | ---: |
| 44 | 44 + 3·36 = 152 |
| 41 through 43 | 43 + 3·37 = 154 |
| 40 | 40 + 3·38 = 154 |
| At most 39 | 2·39 + 2·38 = 154 |

## Enumeration

### Distances

At equal lengths, an edit script of cost at most two either changes at most two positions or uses an insertion and a deletion. In the latter case the words have a common one-deletion subsequence, including when the inserted letter was deleted again. Both criteria give edit scripts of cost at most two. The function `good` tests the complementary condition. The search precomputes this compatibility relation and a separate relation for Hamming distance at least two.

### The first code

For a length-five code U of size n let k be the largest of the eight counts obtained by specifying either its first or last letter. The maximum is at least ⌈n/4⌉. It is at most 16 since any three specified positions distinguish the words. A row is the set of words with a common first letter.

Simultaneously relabeling the alphabet and optionally reversing all length-five words preserves both tests. Choose the lexicographically least sorted image of U among the images with k words in the row starting with 0. This set of images is nonempty by definition of k. We may apply the same map to both members of a pair because we have already passed to the weaker cross Hamming condition on their tails. Neither code has to be symmetric.

The program lists all possible first rows of size k. It keeps the least row under the six permutations fixing 0. The representative chosen above must pass this test since the row is first in the sorted list. At a full code, `least_image` rejects a last-letter count greater than k. It compares with every image whose initial 0 row has k words. Testing the least differing bit of the membership vectors implements comparison of sorted lists of equal size.

For n = 40 and k = 10 all eight counts equal ten. Every image has a full initial 0 row. If the smallest word in the chosen first row is m, no word of the code can have any image less than m. The tables in `limits` implement this necessary restriction. This special restriction applies only to the first code.

### Choosing rows

When a word is placed, intersect each later row with the set of words compatible with it. For the rows still to be assigned fix a priority order once, determined by their initial available sizes. Fill them in nonincreasing order of final size and break ties by decreasing priority index. Each assignment has one such order. If r rows remain with L positions to fill, and h remaining rows have higher index than the row proposed next, those h must be strictly smaller. A size s for the next row must satisfy L ≤ r·s − h. It must not exceed the previous row size, with a decrease of at least one if the proposed index exceeds the previous one. These are precisely the range restrictions in `descend`. The branch for size zero also covers empty final rows.

Within a row only four letters vary. Any two of these four positions uniquely identify a chosen word in that row. The 256 available tails use 16 cells for the first two table digits, each with a 16-bit mask for the other two. Thus the number of occupied cells bounds the possible row size. The number of distinct pairs in the first and third table digits gives another bound. The table order reverses the four tail digits for storage. The functions `occupied` and `projection` have equivalent scalar and AVX2 versions.

The functions `choices` and `interval` process one cell at a time, trying singleton cells first. Each branch picks one of its available words and restricts the rest by the within-row compatibility table. The loop also skips the cell entirely, until too few cells would remain. A common prefix can be dropped when testing the distance within a row. To see equality, a shortest edit alignment of two strings starting with the same letter may match these letters first, by the usual edit-distance recurrence and the triangle inequality. Hence one common within-row table suffices. The interval traversal reports every allowed size as it is reached.

### The second code

For each representative U the program removes the Hamming balls of radius one around its words from all 1,024 possible words. These balls have size 16 and are disjoint because U has Hamming distance at least three. The program checks that exactly 1,024 − 16n words remain. In the three ordinary pair exclusions the second search allows every row up to size 16. There is no further normalization of this second code. Finding a pair reports the words and stops with an error.

### The case of three parts of size 39

Suppose three pairwise compatible parts of size 39 exist. For each choose a map giving the least image defined above, breaking ties arbitrarily. Record whether the map reverses the words. Among the three parts, two choices agree on reversal. Denote these parts by U and V in order of increasing k. Break ties at k = 10 by placing the smaller first word of the chosen images first. Remaining ties can be resolved arbitrarily. Transform **both parts by the same map**, the one chosen for U.

The transformed V has a largest initial row of size k(V), since its own chosen map agrees on reversal and relabeling preserves row sizes. The first row filled for V is a largest row. There are three cases.

* If k(U) = k(V) = 10, both parts have counts 10, 10, 10 and 9 at each end. Use a row cap of 10 and the extra filter below.
* If k(U) = 10 and k(V) ≥ 11, require a first row of size at least 11 for V, with cap 16. The minimum word of V is unrestricted. This is the additional case needed to improve the bound from 155 to 154.
* If k(U) ≥ 11, require a first row of size at least k(U) for V, with cap 16.

In each case the selected pair occurs in the search if the three parts exist. The exclusion at this stage concerns three parts. It does not assert that every pair of size-39 parts is impossible.

For a first part with k = 10 the following filter applies to U. It also applies to V when both maxima equal 10. Let m be the first word of the chosen image of U. In each part subject to the filter every word in an initial row of size 10 must have all alphabet images at least m. Otherwise there would be an eligible image with that row first and first word less than m. For the same reason a word whose reversal can be relabeled below m must end in the unique last-letter class of size 9. Such words must all have the same last letter. The filter enforces these necessary conditions when a row is forced to have size 10 or the last letter of the smaller class has been determined. A build with `-DDIRECT155` omits this extra filter. The first eight blocks for k = 10, containing 3,592 initial rows, gave the same 27 first-code classes and the same two check sums with and without the filter.

## Reproduction

Save the complete source below as `verify.cpp`. With a C++20 compiler supporting OpenMP, run the following commands. The first numeric argument is the number of threads. Omit the second argument to run all stages in sequence.

```sh
g++ -std=c++20 -O3 -march=native -fopenmp verify.cpp -o verify
./verify 8 45
./verify 8 44
./verify 8 41
./verify 8 40
./verify 8 39
```

The last stage takes by far the most time. Each block processes a distinct residue class of first-row indices. The thread count changes only the schedule. Diagnostic check values use unsigned 64-bit arithmetic with wraparound and play no role in the exclusions.

The optional arguments after the stage specify the inclusive range of k. For example, `./verify 8 39 10 10` covers the k = 10 part of stage 39. A partial computation is labeled as such. For an exclusion all k in its range must be covered.

| Largest row k | Initial rows modulo permutations fixing 0 | Classes of size 45 | Classes of size 44 | Classes of size 41 | Classes of size 40 | Classes of size 39 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 2 | 0 | 0 | 35 | 1,012 | 15,560 |
| 15 | 32 | 0 | 0 | 2,718 | 48,063 | 593,471 |
| 14 | 280 | 0 | 0 | 20,949 | 399,656 | 5,327,381 |
| 13 | 3,020 | 0 | 14 | 213,860 | 2,878,782 | 33,336,113 |
| 12 | 122,941 | 0 | 37 | 789,477 | 11,088,772 | 135,218,366 |
| 11 | 2,944,980 | — | 4 | 348,695 | 8,310,839 | 158,929,393 |
| 10 | 29,378,596 | — | — | — | 57,398 | 7,515,448 |
| **Total classes** | | **0** | **55** | **1,375,734** | **22,784,522** | **340,935,732** |

A dash means k is below ⌈n/4⌉. For every representative of size 44, 41, 40 or 39 we completed the appropriate partner search. The following counts are visits to completed rows of the second code at successive levels, including visits on different branches that may give the same row.

| Sizes | First row | Second row | Third row | Fourth row |
| --- | ---: | ---: | ---: | ---: |
| 44 and 37 | 3,477 | 0 | 0 | 0 |
| 41 and 38 | 261,463,933 | 93,697 | 0 | 0 |
| 40 and 39 | 2,414,591,670 | 119,839 | 0 | 0 |
| Three parts of 39, selected pair | 10,741,545,011 | 238,608 | 0 | 0 |

For size 39 the two partner searches at k = 10 use the same 7,515,448 first-code representatives. The second case above contributes 59,574,985 first rows and 9,554 second rows. The last line adds these visits to those from the other cases, counting the first-code representatives only once.

| First size | First additive check | Second additive check |
| ---: | ---: | ---: |
| 44 | 9587866335588736190 | 5170864745705996594 |
| 41 | 10511938160206308269 | 14445667293164232855 |
| 40 | 2388412042534313213 | 11622260469343434551 |
| 39 | 17623449463335019877 | 18251137370564797151 |

I ran the long calculations in separate jobs with resumable blocks. Stages 40 and 39 each process 32,449,851 possible initial rows. I checked all 195,868 block headers and checksums, including 65,536 extra blocks for the mixed case. In each of these blocks the first-code counts and both check values agree with the corresponding equal-maximum block. Some blocks were evaluated with a batched implementation. It groups queries with matching compatibility masks, tracks which queries allow each partial assignment, and returns separate counts for every block. On a test set of 17 blocks for k = 11 and 12, all twelve counters per block agreed with the single-query implementation. The standalone program below needs no intermediate files and checks one query at a time. The [previous note for 160](https://github.com/lubensky/left-to-solve-biology/blob/2329c369aad8ec52b75ca13439be65fce760692d/notes/dna-edit-distance-codes-short/lubensky-5.md) gives a shorter calculation.

OpenAI Codex developed the search and prepared this note. All comparisons in the proof are exact. The SHA-256 of the UTF-8 C++ source including its final newline is `4c6a63883f545c05ce63334b5c49cb45bc4b09f83868e5a0341b594b73222f1a`.

## Complete verifier

```cpp
// Necessary condition for three groups of 39 words. C++20 with OpenMP.
// Pick a canonical orientation for each group separately. Two choices
// agree on reversal. Take the smaller maximum k first, breaking ties
// for two small groups by the canonical minimum word. Then apply one
// common map to both groups. If k=10, test both a small partner and
// a partner with an initial row of size at least eleven. For k>=11,
// the partner has an initial row of size at least k.
// Successful termination of stage 39 excludes three size-39 groups.
// No external data or solver. The final answer is independent of root and row order.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#include <sstream>
#include <atomic>
#include <ctime>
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


// Enumerate once for a range of row sizes. Once at least lo entries
// are present, invoke visit for each new entry, up to and including hi.
template<class Callback>
static void interval(Mask p,int lo,int hi,int count,Row& row,Callback& visit){
    int need=max(1,lo-count);
    unsigned single;
    unsigned cells=p.occupied(single);
    int surplus=popcount(cells)-need;
    if(surplus<0 || (need>1 && p.projection()<need))return;
    for(;surplus>=0;--surplus){
        unsigned i=countr_zero(single?single:cells)/2;
        cells ^= 1u<<(2*i);
        single &= cells;
        unsigned options=p.cell[i];
        p.cell[i]=0;
        for(;options;options&=options-1){
            int tail=physical[16*i+countr_zero(options)];
            row[count]=uint8_t(tail);
            if(count+1>=lo)visit(row,count+1);
            if(count+1<hi)interval(p&compatible[tail][0],lo,hi,count+1,row,visit);
        }
    }
}

// To avoid a global table of codes, accept only the least image among
// those whose first row attains the largest row size over BOTH ends.
// The first pass of the search already chooses a least row under S3.
static bool least_image(const uint16_t *u,int n,int k){
    int count[2][4]{};
    array<uint64_t,16> key{};
    for(int i=0;i<n;++i){
        unsigned v=u[i];key[v/64]|=uint64_t(1)<<(v%64);
        ++count[0][v/256];
        if(++count[1][v%4]>k)return false;
    }
    for(int j=1;j<48;++j){
        int q=0;
        while(image[j][q*341]!=0)++q; // qqqqq maps to 00000
        if(count[j%2][q]!=k)continue;
        array<uint64_t,16> alt{};
        for(int i=0;i<n;++i){
            unsigned w=image[j][u[i]];
            alt[w/64]|=uint64_t(1)<<(w%64);
        }
        for(int l=0;l<16;++l)if(uint64_t diff=key[l]^alt[l]){
            if(alt[l]&(diff&-diff))return false;
            break;
        }
    }
    return true;
}
static Pool minimum_word[256];
static unsigned rank_word[1024], rank_end[1024];
static Pool prefix_ok[256], suffix_ok[256][4];
static void limits(){
    // For 40 words and largest row 10 at both ends, ALL eight rows
    // have size 10. Every image has a full first row. No individual
    // word in any image may precede the first word of the chosen row.
    for(int w=0;w<1024;++w){
        unsigned best=1024;
        for(const auto& a:image)best=min(best,unsigned(a[w]));
        require(best<256,"normalization");
        rank_word[w]=best;
        unsigned l=1024,r=1024;
        for(int p=0;p<48;p+=2){
            l=min(l,unsigned(image[p][w]));
            r=min(r,unsigned(image[p+1][w]));
        }
        require(min(l,r)==best && max(l,r)<256,"direction");
        rank_end[w]=r;
        for(unsigned i=0;i<=l;++i)prefix_ok[i][w/256].add(address[w%256]);
        for(unsigned i=0;i<256;++i)for(int e=0;e<4;++e)
            if(r>=i || w%4==e)suffix_ok[i][e][w/256].add(address[w%256]);
        for(unsigned i=0;i<=best;++i)minimum_word[i][w/256].add(address[w%256]);
    }
}
struct Work {
    int target;
    int kmax=0, minimum=0;
    bool partner=false;
    Count calls[4]{};
    uint16_t chosen[64]{};
    int order[4]={0,1,2,3};
    explicit Work(int n):target(n){}
    void order_rows(const Pool& p,int begin){
        iota(order,order+4,0);
        for(int i=begin;i<4;i++)for(int j=i+1;j<4;j++)
            if(p[order[i]].size()<p[order[j]].size())swap(order[i],order[j]);
    }
    template<class Accept>
    void descend(const Pool& p,unsigned rows,int left,int cap,int previous,Accept& finish){
        if(!rows){require(left==0,"unfinished");finish(chosen);return;}
        int r=popcount(rows);
#ifndef DIRECT155
        int rare=-1;
        if(kmax==10 && target==39 && minimum>0){
            // Counts at each end are 10,10,10,9. A word which would
            // precede the chosen minimum upon reversing must end in
            // the unique class of size nine. This also applies to the
            // second small group, by the choice of the first minimum.
            int freq[4]={};
            for(int j=0;j<target-left;++j){
                int w=chosen[j], e=w%4;
                if(++freq[e]>10)return;
                if(rank_end[w]<unsigned(minimum)){
                    if(rare>=0 && e!=rare)return;
                    rare=e;
                }
            }
            if(rare>=0 && freq[rare]>9)return;
        }
#endif
        for(int q=3;q>=0;--q)if(rows&(1u<<q)){
            int hi=min(left,cap-(q>previous));
            unsigned future=rows^(1u<<q);
            // Among the other rows, every higher index must be smaller
            // than the row just chosen. Ties use descending row indices.
            int lo=(left+popcount(future>>(q+1))+r-1)/r;
            if(partner && r==4)lo=max(lo,kmax);
            if(lo>hi)continue;
            Mask options=p[order[q]];
#ifndef DIRECT155
            // A word in a ten-row can be used as first word after
            // renaming. All four initial rows have size at most ten.
            if(kmax==10 && target==39 && minimum>0){
                if(lo==10)options=options&prefix_ok[minimum][order[q]];
                if(rare>=0)options=options&suffix_ok[minimum][rare][order[q]];
            }
#endif
            Row row{};
            auto accept=[&](const Row& a,int k){
                ++calls[4-r];
                Pool next=p;
                for(int i=0;i<k;++i){
                    int w=256*order[q]+a[i];
                    chosen[target-left+i]=w;
                    for(unsigned f=future;f;f&=f-1){
                        int j=order[countr_zero(f)];
                        next[j]=next[j]&compatible[w][j];
                    }
                }
                descend(next,future,left-k,k,q,finish);
            };
            // A final empty row can occur when the first three suffice.
            if(lo==0)accept(row,0);
            if(hi>0)interval(options,max(1,lo),hi,0,row,accept);
        }
    }
    template<class Accept>
    void start(const Row& root,int k,Accept& finish){
        ++calls[0];
        Pool p=whole;
        kmax=k;
        minimum=*min_element(root.begin(),root.begin()+k);
        if(target==4*k){
            unsigned v=*min_element(root.begin(),root.begin()+k);
            for(int i=0;i<k;++i)if(rank_word[root[i]]<v)return;
            p=minimum_word[v];
        }
        for(int i=0;i<k;++i){
            chosen[i]=root[i];
            for(int q=1;q<=3;++q)p[q]=p[q]&compatible[root[i]][q];
        }
        order_rows(p,1);
        descend(p,14u,target-k,k,4,finish);
    }
};

// Diagnostics are additive over disjoint blocks. The last two counters
// are inexpensive check values for comparing runs, never a pruning test.
struct Totals {
    array<Count,12> c{};
    Totals& operator+=(const Totals& s){
        for(int i=0;i<12;++i)c[i]+=s.c[i];
        return *this;
    }
    void summarize()const{
        cout<<"rows"; for(int i=0;i<4;i++)cout<<" "<<c[i];
        cout<<" classes "<<c[4]<<" next";for(int i=5;i<9;i++)cout<<" "<<c[i];
        cout<<" tests "<<c[9]<<" check "<<c[10]<<" "<<c[11];
        cout<<" time "<<seconds()<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
};
static void one(const vector<Row>& roots,int n,int k,int goal,int blocks,int b,Totals& out){
    Work first(n),second(goal),third(goal);
    auto finish=[&](const uint16_t *u){
        if(!least_image(u,n,k))return;
        ++out.c[4];
        Code code(u,u+n);
        validate(code,n);
        Pool p=whole;
        Count sum=0,square=0;
        for(int w:code){
            for(int j=0;j<4;++j)p[j]=p[j]&far2[w][j];
            Count v=Count(w)+1;
            sum+=v*v*v;
            square+=v*v;
        }
        out.c[10]+=sum*square;
        out.c[11]+=sum*sum;
        int volume=0;for(const auto& row:p)volume+=row.size();
        require(volume==1024-16*n,"volume");
        if(!goal)return;
        ++out.c[9];
        second.order_rows(p,0);
        auto pair_found=[&](const uint16_t *v){
            validate(Code(v,v+goal),goal);
            for(int i:code)for(int j=0;j<goal;++j)require(hamming(i,v[j])>=2,"pair");
            #pragma omp critical(rejected)
            {
                cerr<<"PAIR "<<n<<" "<<goal<<" "<<k<<" "<<b<<endl;
                for(int i:code)cerr<<i<<" ";
                cerr<<endl;for(int j=0;j<goal;++j)cerr<<v[j]<<" ";
                cerr<<endl;
            }
            throw runtime_error("a partner exists");
        };
        if(n==39){
            second.partner=true;
            second.kmax=k;
            second.minimum=first.minimum;
            second.descend(p,15u,goal,k==10?10:16,4,pair_found);
            if(k==10){
                // No relation between canonical minimum words is required
                // for a large partner of the small first code.
                third.order_rows(p,0);
                third.partner=true;
                third.kmax=11;
                third.minimum=0;
                third.descend(p,15u,goal,16,4,pair_found);
            }
        }else{
            second.descend(p,15u,goal,16,4,pair_found);
        }
    };
    for(int j=b;j<int(roots.size());j+=blocks)first.start(roots[j],k,finish);
    for(int i=0;i<4;i++){out.c[i]=first.calls[i];out.c[5+i]=second.calls[i]+third.calls[i];}
    require(out.c[0]==(roots.size()+blocks-1-b)/blocks,"incomplete block");
    require(out.c[9]==(goal?out.c[4]:0) && !out.c[8],"second search");
}
static Totals run(int n,int k,int goal,int threads){
    vector<Row> roots;
    Row row{};
    Count raw=0;
    auto save=[&](const Row& a){
        ++raw;
        if(representative(a,k))roots.push_back(a);
    };
    choices(whole[0],k,row,save);
    int blocks=min(k==12 ? 32768 : 8192,int(roots.size()));
    cout<<"N="<<n<<" K="<<k<<" goal="<<goal<<" rows="<<raw
        <<" roots="<<roots.size()<<" blocks="<<blocks<<endl;
    Totals all;
    int seen=0;
    #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
    for(int b=0;b<blocks;++b){
        Totals t;
        one(roots,n,k,goal,blocks,b,t);
        #pragma omp critical(totals)
        {
            all+=t;
            ++seen;
            if(seen%1024==0 || seen==blocks){
                cout<<"k="<<k<<" done="<<seen<<"/"<<blocks<<" ";
                all.summarize();
            }
        }
    }
    require(seen==blocks && all.c[0]==roots.size(),"missing work");
    return all;
}

static void check(int n,int target,int threads,int low,int high){
    if(low==0)low=(n+3)/4;
    require(low>=(n+3)/4 && low<=high && high<=16,"row range");
    Totals sum;
    for(int k=high;k>=low;--k)sum+=run(n,k,target,threads);
    cout<<"total n="<<n<<" goal="<<target<<" ";
    sum.summarize();
    if(low!=(n+3)/4||high!=16){
        cout<<"Partial row range checked"<<endl;
        return;
    }
    if(!target){
        require(sum.c[4]==0,"unexpected code");
        cout<<"No code of size "<<n<<endl;
    }else{
        require(sum.c[4]>0 && sum.c[4]==sum.c[9],"missing partners");
        if(n==39)cout<<"No three groups of size 39"<<endl;
        else cout<<"No pair "<<n<<" + "<<target<<endl;
    }
}

int main(int argc,char** argv){
    require(argc<=3 || argc==5,"Usage: verify [threads [stage [low high]]]");
    int t=argc>1?stoi(argv[1]):1;
    int stage=argc>2?stoi(argv[2]):0;
    int low=argc==5?stoi(argv[3]):0,high=argc==5?stoi(argv[4]):16;
    require(1<=t && t<=256,"thread count");
    require(stage==0||stage==45||stage==44||stage==41||stage==40||stage==39,"stage");
    require(argc!=5||(stage!=0&&low>0),"select one stage for a partial range");
    initialize();
    limits();
    if(!stage||stage==45)check(45,0,t,low,high);
    if(!stage||stage==44)check(44,37,t,low,high);
    if(!stage||stage==41)check(41,38,t,low,high);
    if(!stage||stage==40)check(40,39,t,low,high);
    if(!stage||stage==39)check(39,39,t,low,high);
    if(!stage)cout<<"All five exclusions verified."<<endl;
    return 0;
}
```
