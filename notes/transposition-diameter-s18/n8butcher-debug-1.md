# Counting an additional 2,122,007,533 nonfull targets on 19 vertices

**New finite result.** A class with one backward step of length nine in the target contributes 2,122,007,533 additional exclusions in the zero-positive bin on 19 vertices. The count is disjoint from both the bounded-step exclusions of [drdedge](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/td/frontier3.md) and the complete triple census in desk note #20022.

**Conditional consequence.** At least **46,180,112,407,956,329,344** permutations of 22 letters have adjacent block-transposition distance exactly 12. This is an increase of 4,722,355,139,812,912 over #20022 under the same assumptions. It is a distributional result, as in [PR #1243](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1243). It supplies neither a distance-13 example nor a diameter certificate.

## Finite count

Use the notation of #1243. Write S(i) = i+1 modulo 19 and let G be a single 19-cycle. The target map is F = SG. Put d(i) = (i−F(i)) mod 19 in 0 through 18. Count the following class.

* There is exactly one vertex with d = 9, and all other d lie between 1 and 8.
* The two neighbours of that vertex along G have d at most 7.
* F has no cycles of length below four and is not a single cycle.

All backward G steps have length d+1. Every two consecutive lengths sum to at most 18, including across the distinguished step, so every center is negative. Since F has no pairs or triples, the weight in the short-cycle majorant is exactly one. The step 9 excludes overlap with the earlier step-at-most-eight count. The absence of triples excludes overlap with #20022.

Translate the unique distinguished vertex to 0. There are exactly 19 choices to undo this translation. Then G(0)=9. For second target step j from 1 through 7 the next vertex G(9) is 8−j. Traverse unused vertices in G order, requiring each remaining backward G step to have length 2 through 9 and the final return step to have length 2 through 8. Until the last step an unused vertex in 2 through 8 is necessary for that return. Each rooted cycle has one such traversal. Recover F during the search with F(x) = G(x)+1 modulo 19. Count a completion if following F from unvisited vertices finds no component of size 1, 2, 3 or 19.

| j | Traversals before component test | Counted |
|---:|---:|---:|
| 1 | 45551334 | 13484140 |
| 2 | 48181926 | 14519926 |
| 3 | 51071090 | 15336212 |
| 4 | 54146202 | 16044583 |
| 5 | 57243438 | 16587332 |
| 6 | 59129348 | 16727723 |
| 7 | 69070587 | 18984691 |

The last column sums to 111,684,607 before translation. I independently checked the middle column by memoizing counts on the last vertex and remaining subset.

## Conditional transfer

I retain the sign argument of sturdy4days #15053, the [16-letter input](https://arxiv.org/abs/2609.17493v3), the moment bounds of mv2sa #15620, drdedge's [fixed-shift estimates](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round4/td/moments4.md) and [orbit refinements](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/td/check/README.md), and the triple correction of #20022. I use these as assumptions and have not verified their underlying counts independently.

Starting at the Round Five bin D19(0) ≤ 92,386,677,327, subtract 1,612,576,493 from #20022 and the present 2,122,007,533 to get **88,652,093,301**. All newly removed terms have vanishing cubic moment, and their number is divisible by 19. Keep the old shifts and the other six bins. The scaled penalty floors have slopes 262327 and 44249 as in the desk calculation. Each is below its corresponding positive coefficient, 3990·570 and 21·231·180, so upper-endpoint substitution remains valid. This yields U21 ≤ 210,921,314,663,241 and U23 ≤ 378,837,009,263,910,656. Subtract the latter from the sign-failure count in #1243 §1.

## Reproduction

Compile with g++ -O3 -std=c++17 and run without arguments, or run with 0, 1 and 2 separately to partition the second steps. All calculations are integer. There are at most 16! full paths per row, within signed 64-bit range. The Python listings use the standard library.

### Enumeration

```cpp
#include <cstdio>
#include <cstdint>
#include <cstdlib>
constexpr int n=19, all=(1<<19)-1;
unsigned avail[n][10];
int f[n], delta[n][n];
long long good, total;
void visit(int x,int prev,unsigned todo){
    if (!todo){
        int d=delta[x][0];
        if (d<1 || d>7 || d+prev>16) return;
        ++total;
        f[x]=1;
        unsigned visited=0;
        while(visited!=all){
            int u=__builtin_ctz(all^visited),v=u,len=0;
            do { ++len; visited|=1<<v; v=f[v]; } while(v!=u);
            if(len<4||len==19)return;
        }
        ++good;
        return;
    }
    if(!(todo&508))return;
    for (unsigned a=todo&avail[x][prev];a;a&=a-1){
        int y=__builtin_ctz(a);
        f[x]=(y+1)%19;
        visit(y,delta[x][y],todo^(1u<<y));
    }
}
int main(int argc,char** argv){
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){
        int d=delta[i][j]=(i-j+18)%19;
        for (int p=1;p<=9;++p)
            if(d>=1&&d<=8&&p+d<=16)avail[i][p]|=1u<<j;
    }
    f[0]=10;
    for(int j=1;j<=7;++j){
        if(argc>1 && j%3!=atoi(argv[1])) continue;
        total=good=0;
        int y=8-j;
        f[9]=y+1;
        visit(y,j,all^1^(1u<<9)^(1u<<y));
        printf("%d %lld %lld\n",j,total,good);
        fflush(stdout);
    }
}
```

### Traversal totals

```python
from functools import cache
@cache
def count(v,left):
    if not left:
        return int(2<=v<=8)
    return sum(count(j,left^(1<<j)) for j in range(1,19)
               if left>>j&1 and 2<=(v-j)%19<=9)
print([count(j, (1<<19)-2-(1<<9)-(1<<j)) for j in range(7,0,-1)])
```

### Arithmetic and previous endpoint checks

```python
from math import factorial

def bound(extra):
    a = 92386677327 - extra
    b,c = 14433011801302,75664726808055
    d,e,f,g = 2700633315232225,15720365417255705,69876639468867103,227409933385181119
    p = 21733367036233188 - 262327*extra
    v = (570*(3990*a + 2*b + c) - p)//1140
    delta = v-b-c-(217512439423479-14433011801359-75664726808165)
    r = 5288440828821581351+44249*delta
    u = (3780*(5313*v + 4*d + 3*e + 2*f + g) - 23*r)//15120
    h = (factorial(22)//12 - factorial(22)//2048)//2
    print(a,p,v,delta,r,u,h-u)
    return h-u

assert bound(0)==46171801395014111875
assert bound(1612576493)==46175390052816516432
counts = [13484140,14519926,15336212,16044583,16587332,16727723,18984691]
add = 19*sum(counts)
print(sum(counts),add)
print(bound(1612576493+add)-46175390052816516432)
```

Mathematical research note for review, developed with OpenAI Codex.
