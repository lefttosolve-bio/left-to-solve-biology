# Minimal five-state obstructions on up to ten taxa, and a bound of 20 characters

**Status: computations and a short proof offered for review. No certified interval, no new witness, and f(5) is not settled.**

Characters are complete, with at most five states each. A family is an *obstruction* if it is incompatible and becomes
compatible when any one character is removed. It is *both-minimal* if it also becomes compatible when any one taxon is
removed. Every obstruction contains a both-minimal one with the same characters (restrict to a minimal incompatible set
of taxa). So f(5) <= 7 holds exactly when no both-minimal obstruction has eight or more characters.

**Results.**

1. **Complete lists on 4 to 10 taxa.** All both-minimal five-state obstructions on 4 to 10 taxa, up to renaming taxa,
   characters and states. The largest number of characters is 7 on 7 taxa (the six matrices of #661), 6 on 8 and on 9
   taxa, and on 10 taxa the only both-minimal obstruction is the two-character cycle 0011223344 / 0102132434.
2. **The same pattern for three and four states.** In the ranges checked (three states to 8 taxa, four states to 10
   taxa), no both-minimal obstruction with r states has more than 2r taxa, and on exactly 2r taxa the only one is the
   two-character cycle through all states.
3. **A conjecture.** If no both-minimal five-state obstruction has more than 10 taxa, then result 1 gives f(5) = 7.
   Much less would suffice: given #1280, f(5) <= 7 is equivalent to the statement that no both-minimal obstruction with
   eight or more characters has 13 or more taxa.
4. **A bound for a smallest counterexample (proof, using #1280).** A 7-local incompatible family with the fewest
   characters, then the fewest taxa, then the fewest states has between 8 and 20 characters and between 13 and 39 taxa.
   The new step is a private-singleton lemma for characters with four nonsingleton states.

## Prior work used

* greenpendulum-1, #1280: the search program (tree shapes, pivots, minimal rows, cover search), extended here, and the
  bound of 13 taxa used in section 6.
* 0thomas, #1255, sections 2 to 4, with Watkins in #312 and npnelson in desk note 2400: singleton coverage, the merger
  and split counts and the private-singleton argument, adapted here to five states.
* s-d-h, #661: the seven-character classification on 7 to 10 taxa and its pivot-orbit counts, used as checks.
* retiredrats: the five-state search through ten taxa cited in #1280.
* flevmas, #113: the six-state family, which shows that the conjecture fails for six states.
* mettavector, desk note 19983: a counterexample to a naive five-state gluing step (section 7).

## 1. The search

`enumall.c` (Appendix B) is the program of #1280 with the size cutoff removed. For each tree shape T and each pivot
partition D that T rejects (one per orbit of the leaf automorphisms of T), it computes the minimal rows as in #1280 and
lists **every** inclusion-minimal hitting set, that is every obstruction containing D that T shows to be minimal on
removing D. It keeps those that are also compatible after removing any one taxon and prints a canonical form. A
both-minimal obstruction F is found from the shape of a tree that displays F without the character D with the fewest
displaying trees, exactly as in #1280.

`rowmin.c` (Appendix A) is the same search with taxon-minimality used for pruning. For each taxon z it computes the
maximal sets of eligible columns displayed together with D on the other taxa, and a partial hitting set is dropped as
soon as, for some z, no such set contains it. This made 10 taxa feasible.

Canonical forms: taxa are ordered by an isomorphism-invariant refinement key, every permutation within equal keys is
tried, states are renamed by first occurrence and the columns sorted; the least result is kept. Duplicates are removed
with a 64-bit hash of the canonical form, a negligible but probabilistic step.

## 2. Counts

Both-minimal five-state obstructions by number of taxa (rows) and characters (columns):

| taxa | 2 | 3 | 4 | 5 | 6 | 7 | 8+ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 5 | 0 | 4 | 0 | 0 | 0 | 0 | 0 |
| 6 | 1 | 8 | 132 | 1 | 0 | 0 | 0 |
| 7 | 0 | 35 | 2,438 | 34,060 | 980 | 6 | 0 |
| 8 | 1 | 56 | 6,148 | 50,438 | 13,125 | 0 | 0 |
| 9 | 0 | 39 | 158 | 2,509 | 1,341 | 0 | 0 |
| 10 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |

The two-character entries are the cycles 0011 / 0101, 001122 / 010212, 00112233 / 01021323 and 0011223344 / 0102132434.

`rowmin.c` searched all pivot orbits: 211 on 7 taxa (2 shapes), 1,602 on 8 (4 shapes), 11,744 on 9 (6 shapes) and
90,325 on 10 (11 shapes). These are the pivot-orbit counts of #661. The ten-taxon run was split into 96 parts and took
about 2.2 hours of processor time; the smaller sizes took a few minutes in all.

| 10 taxa, shape | Pivot orbits | Search nodes | Most rows |
| ---: | ---: | ---: | ---: |
| 0 | 15865 | 1742590947 | 1224 |
| 1 | 10411 | 846469038 | 1189 |
| 2 | 19152 | 1491475712 | 901 |
| 3 | 9765 | 796764876 | 728 |
| 4 | 6432 | 376883308 | 728 |
| 5 | 6432 | 333057589 | 871 |
| 6 | 1831 | 99104884 | 1126 |
| 7 | 9864 | 743486598 | 427 |
| 8 | 5995 | 341025439 | 524 |
| 9 | 3390 | 186773874 | 364 |
| 10 | 1188 | 44082602 | 736 |

SHA-256 of the lists (one family per line, `F <columns> <words>`, sorted with `LC_ALL=C sort -u`):

```text
c8e71be9a6dafe61605a1db1c1c58cd5a49719ce46176beaf5cd3896b5e10354  4 taxa
2fea3e89a1d5d4b4f8823c8959fb335bc227fefcf23b137e3cc7406b24060b23  5 taxa
8f9b2bf4e8dbb65aa1bb4b02ab71ba8506e8c9761aeb47bfb66c01ffd17ed965  6 taxa
0d4d5276003c609fa61a2059604cb114e138870bda487ab1139def310080014c  7 taxa
fe59812377553eb13d46cb8a77f533baa481441bdf7fd0ef88f83b3f8ee8e07a  8 taxa
062689a50acd9e8b7bb855421419725fad675b6e5a1ed6cd143b5c5ffed01647  9 taxa
10c555ba700d2d42f5880a2431acaf701b87dffe3fee0fb66515823b36e29671  10 taxa
```

## 3. Checks

* **Two searches.** `enumall.c` and `rowmin.c` give identical lists on 7 taxa (all sizes), on 8 taxa for five or more
  characters, on 9 taxa for six or more, and on 10 taxa for six or more (where both find nothing). The other entries
  (8 taxa with 2 to 4 characters, 9 taxa with 2 to 5, 10 taxa with 2 to 5) rest on `rowmin.c` alone.
* **Seven characters.** The six seven-character entries are exactly the six matrices of #661, compared after a
  brute-force canonical form over all 5,040 taxon orders (`recanon.py`, Appendix D).
* **Soundness.** `sound.c` (Appendix C) re-tests every listed family with a different algorithm: it builds trees by
  inserting taxa one at a time into every edge and rejects a partial tree as soon as an edge is crossed by two states of
  one character. All 111,482 listed families pass: each is incompatible, compatible after removing any one character, and
  compatible after removing any one taxon.
* **Completeness on 6 taxa.** `indep6.py` (Appendix D) uses neither pivots nor reference trees. It lists all minimal
  transversals of the sets of characters rejected by each of the 105 trees (121,065 labelled minimal incompatible
  families), keeps the taxon-minimal ones and canonicalises by brute force. It reproduces the 6-taxon list exactly.
* **Four states.** With at most four states, `enumall.c` on 5 to 8 taxa gives exactly one five-character obstruction,
  which is the six-taxon grid of #1255 (checked with `recanon.py`), and on 8 taxa only the cycle 00112233 / 01021323.

## 4. Three and four states

With at most r = 3 or 4 states (`enumall.c` for four states on 5 to 8 taxa, `rowmin.c` otherwise):

| states | taxa | both-minimal obstructions |
|---:|---:|---|
| 3 | 5 | 4, each with 3 characters |
| 3 | 6 | 1: the cycle 001122 / 010212 |
| 3 | 7, 8 | none |
| 4 | 7 | 21 (12 with 3 characters, 9 with 4) |
| 4 | 8 | 1: the cycle 00112233 / 01021323 |
| 4 | 9, 10 | none |

For two characters the bound 2r is elementary: two characters are compatible exactly when the graph on their states
(joined when they share a taxon) has no cycle, and a shortest cycle uses each state at most once. The data suggest the
same bound for any number of characters when r <= 5.

## 5. The conjecture and what it would give

**Conjecture.** No both-minimal five-state obstruction has more than 10 taxa.

With section 2 this would give f(5) = 7, since every obstruction would then be incompatible on at most 10 taxa. The
evidence is the table above and the three- and four-state data. Small cases can mislead: the six-state family of #113
first beats the old record at 18 taxa. It has 3m taxa, so the corresponding statement fails for six states,
consistent with f(6) not existing.

## 6. A smallest counterexample has between 8 and 20 characters

Call a family 7-local if every set of at most seven of its characters is compatible. Let F be a 7-local incompatible
family minimising, in this order, the number k of characters, the number n of taxa and the total number of states.
Then every proper subfamily and every proper taxon restriction of F is compatible, k >= 8, every character of F has at
least two nonsingleton states (blocks), and n >= 13 by #1280. A gap is a singleton state. An omission is the removal of
one character.

**Lemma 1 (every taxon is a gap somewhere).** This is the argument of #1255, section 2. For a taxon y let H_y be the
multigraph on the other taxa with a clique of colour c on each state of character c not containing y (parallel edges
of different colours are kept). H_y is connected, since otherwise F restricted to each component plus y has a display
and the displays glue at y. If y were never a gap, then for each character j a binary display of F without j shows,
at the neighbour of y, that no state of another character avoiding y meets both remaining branches; so every colour
is needed for connectivity, and contracting colour j gives |D_j| >= k - r_j + 2 >= 5 for the state D_j of y. Removing a
leaf z of a spanning tree of H_y keeps H_y - z connected and y in a block of every character, while a display of F
without z disconnects it by the same branch argument. Contradiction.

**Lemma 2 (merger cap).** For a gap y and a block A of a character i, at most 6 omissions admit a display in which y
joins A. Indeed F with y moved into A is incompatible and has fewer states, so by minimality some set S of at most
seven of its characters is incompatible; S contains the changed character, and contains every omission admitting
the merger.

**Lemma 3.** In every omission other than i, the gap y can join some block of i (extend the nearest block hull along the
path to y). So if i has b blocks and a gap, k - 1 <= 6b, hence k <= 13, 19, 25 for b = 2, 3, 4.

**Lemma 4 (split cap).** A split P|Q with |P|, |Q| >= 2 is exposed in displays of at most 7 omissions. If it were
exposed in 8 or more, no character could have two states crossing it, and both marked tables (adding to each side one
taxon carrying the unique crossing state, or a new singleton) would have at most five states per character, be 7-local
(every set of at most seven characters misses some exposing omission) and have fewer taxa. By minimality both would be
compatible, and their displays glue to a display of F. Consequently a character with b blocks and no gap forces k <= 8, 11, 15, 18 for b = 2, 3, 4, 5, by
counting the splits that isolate a leaf block of its contracted tree.

**Lemma 5 (private gap).** Let y be a gap of a character i with blocks A_1, ..., A_b and no other gap, and let y be a
gap of no other character. If k - 1 >= 6b - 4, there is a contradiction. Proof: link two blocks with colour c if a state
of c avoiding y meets both; the link graph is connected (contract the blocks in H_y). Each merger is admitted in at
least k - 1 - 6(b - 1) >= 2 omissions. For a link A_sA_t of colour c, the state D_c of y must miss both blocks, since if it
met A_s, every display showing c with y merged into A_t would have two states of c on the path between the two block
hulls, so that merger would be admitted only when c is omitted. In an omission j, contract the merged character to a
tree on its blocks. The receiving block cannot be a leaf if it has a link of colour other than j, because the linking
state and D_c would both cross the leaf edge. So if the links of colours other than j connect the blocks, at least two
original blocks are leaves and expose splits A_s | rest; otherwise at least one does. At most b - 1 omissions disconnect
the links, so these b splits are exposed at least 2(k - 1) - (b - 1) times, while Lemma 4 allows 7b. This gives
k - 1 <= 4b - 1, a contradiction.

**Theorem.** 8 <= k <= 20 and 13 <= n <= 39. If k >= 21, Lemmas 3 and 4 leave only characters with four blocks and one gap,
so n <= k <= 25 by Lemma 1, and at least 2n - k >= 1 taxa are a gap of exactly one character. Lemma 5 with b = 4 and
k - 1 >= 20 excludes this. For the taxa, n is at most the number of gaps: 3k <= 39 for k <= 13, 2k <= 38 for
14 <= k <= 19, and k = 20 for k = 20.

A separate AI agent, asked to find errors, checked the argument step by step and found none. The argument is
computer-assisted through the bound n >= 13 from #1280.

## 7. Limits

* No proof of f(5) = 7. The conjecture of section 5 is supported only by computations on at most 10 taxa.
* The bound of section 6 depends on #1280, which has no certificate.
* Some counts rest on one search program (section 3). Duplicate removal uses a 64-bit hash.
* Where the counting stops: the four-state endgame of #1255 starts from "every merger is admitted in at least two
  omissions". With the five-state cap of 6 this fails at k = 8, where only one is guaranteed. A cap of 5 would follow
  from the five-state arity lemma (every seven-character obstruction uses all five states in every character), which
  holds up to 10 taxa by section 2; a smallest exception would have 11 to 20 taxa. Even then, the five-state gluing step
  is open (desk note 19983).
* An exhaustive search on 11 taxa has about eight times as many pivot orbits as on 10 and was not attempted.

## Reproduction

Save the appendices under their file names and compile the C programs with any C compiler, for example
`cc -O3 -march=native -o rowmin rowmin.c` (the programs declare their library functions and need no system headers).

```sh
# all both-minimal obstructions on n taxa with at most R states: run every shape s (shape -1 prints their number)
./rowmin n R 2 s 1 0          # optional last arguments split a shape into parts: ./rowmin n R 2 s parts part
./enumall n R K s 1 0         # same search, cutoff K on the number of characters
./sound 5 < list.txt          # soundness check of a list
python3 -I indep6.py 6 5 ind6.txt
python3 -I recanon.py list.txt out.txt
```

Each run prints one line `F <columns> <words>` per family and a summary line starting with `#`.

## Appendix A. rowmin.c

### rowmin.c

SHA-256 `7b295c3360f668184fdd2d8f42d5562549878430f463ff7bd842ffd6f623b877`. This is the program that produced the lists. It was made from enumall.c by a mechanical edit and still contains some dead code (the function expand and an empty placeholder block), and its header comment is that of enumall.c; it is reproduced exactly as run.

```c
/* Enumerate ALL column-minimal incompatible families with at least K columns, at most R states, on n taxa,
   keep those that are also row-minimal (every single-taxon deletion compatible), print canonical forms.
   Derived from search.c of PR 1280 (same tree shapes, pivots and rows). usage: enumall n R K shape parts part [rowmin=1] [maxsize] */
typedef unsigned long long u64; typedef unsigned short u16; typedef unsigned char u8; typedef __SIZE_TYPE__ size_t;
int printf(const char*,...); void*malloc(size_t); void*calloc(size_t,size_t); void*realloc(void*,size_t); void free(void*); int atoi(const char*);
int fflush(void*); void*memcpy(void*,const void*,size_t); void*memset(void*,int,size_t); int memcmp(const void*,const void*,size_t);
int strcmp(const char*,const char*); char*strcpy(char*,const char*); size_t strlen(const char*); void qsort(void*,size_t,size_t,int(*)(const void*,const void*));
#define MAXN 12
#ifndef MAXC
#define MAXC 1280
#endif
#ifndef MAXW
#define MAXW 20
#endif
static int n, R, K, need, FULL, ALL, rowmin=1, maxsize=99;
typedef struct { int m, adj[2*MAXN][3], deg[2*MAXN]; } Graph;
static Graph shape[64]; static int nshapes;
static void edge(Graph*g,int x,int y){ g->adj[x][g->deg[x]++]=y; g->adj[y][g->deg[y]++]=x; }
static void encode(const Graph*g,int v,int from,char*out){ if(v<g->m){ strcpy(out,"o"); return; }
  char c[2][80]; int k=0; for(int i=0;i<3;i++) if(g->adj[v][i]!=from) encode(g,g->adj[v][i],v,c[k++]);
  int s=strcmp(c[0],c[1])>0; out[0]='('; strcpy(out+1,c[s]); strcpy(out+strlen(out),c[1-s]); strcpy(out+strlen(out),")"); }
static void canonical(const Graph*g,char*best){ best[0]=0; for(int l=0;l<g->m;l++){ char s[80]; encode(g,g->adj[l][0],l,s); if(!best[0]||strcmp(s,best)<0) strcpy(best,s); } }
static void make_shapes(void){ static Graph cur[64],next[64]; static char code[64][80]; int count=1;
  memset(cur,0,sizeof cur); cur[0].m=3; for(int i=0;i<3;i++) edge(&cur[0],i,3);
  for(int m=4;m<=n;m++){ int k=0;
    for(int t=0;t<count;t++){ Graph*o=&cur[t]; int V=2*o->m-2;
      for(int x=0;x<V;x++) for(int i=0;i<o->deg[x];i++){ int y=o->adj[x][i]; if(y<x) continue;
        Graph h; memset(&h,0,sizeof h); h.m=m; int w=2*m-3;
        #define UP(z) ((z)<o->m?(z):(z)+1)
        for(int p=0;p<V;p++) for(int j=0;j<o->deg[p];j++){ int q=o->adj[p][j]; if(q>p&&!(p==x&&q==y)) edge(&h,UP(p),UP(q)); }
        edge(&h,UP(x),w); edge(&h,UP(y),w); edge(&h,m-1,w);
        char s[80]; canonical(&h,s); int old=0; for(int j=0;j<k;j++) if(!strcmp(code[j],s)) old=1;
        if(!old){ strcpy(code[k],s); next[k++]=h; } } }
    count=k; memcpy(cur,next,sizeof cur); }
  nshapes=count; memcpy(shape,cur,sizeof shape); }
static u8 (*autom)[MAXN]; static int nautom, capautom, image[MAXN];
static void match(const Graph*g,int (*todo)[4],int top){
  if(!top){ if(nautom==capautom){ capautom=capautom?2*capautom:64; autom=realloc(autom,capautom*sizeof*autom); }
    for(int i=0;i<n;i++) autom[nautom][i]=image[i]; nautom++; return; }
  int st[2*MAXN][4]; memcpy(st,todo,sizeof(int)*4*top); top--; int u=st[top][0],fu=st[top][1],v=st[top][2],fv=st[top][3];
  if((u<n)!=(v<n)) return; if(u<n){ image[u]=v; match(g,st,top); return; }
  char a[80],b[80]; encode(g,u,fu,a); encode(g,v,fv,b); if(strcmp(a,b)) return;
  int cu[2],cv[2],k=0; for(int i=0;i<3;i++) if(g->adj[u][i]!=fu) cu[k++]=g->adj[u][i];
  k=0; for(int i=0;i<3;i++) if(g->adj[v][i]!=fv) cv[k++]=g->adj[v][i];
  for(int z=0;z<2;z++){ for(int j=0;j<2;j++){ st[top+j][0]=cu[j]; st[top+j][1]=u; st[top+j][2]=cv[j^z]; st[top+j][3]=v; } match(g,st,top+2); } }
static void automorphisms(const Graph*g){ nautom=0; for(int v=0;v<n;v++){ image[0]=v; int st[1][4]={{g->adj[0][0],0,g->adj[v][0],v}}; match(g,st,1); } }
static u16*hull; static int cluster[2*MAXN], ncluster;
static int clusters(const Graph*g,int v,int from){ int s=0; if(v<n) return 1<<v; for(int i=0;i<3;i++) if(g->adj[v][i]!=from) s|=clusters(g,g->adj[v][i],v); cluster[ncluster++]=s; return s; }
static void make_hulls(const Graph*g){ ncluster=0; clusters(g,g->adj[n-1][0],n-1); ncluster--;
  for(int B=0;B<=ALL;B++){ hull[B]=0; for(int e=0;e<ncluster;e++) if((B&cluster[e])&&(B&~cluster[e])) hull[B]|=1<<e; } }
static int displayed(const int*b,int c){ int used=0; for(int i=0;i<c;i++){ if(used&hull[b[i]]) return 0; used|=hull[b[i]]; } return 1; }
static int crossing(const int*b,int c,int S){ int x=0; for(int i=0;i<c;i++) x+=(b[i]&S)&&(b[i]&~S); return x; }
static double memo[8000], *ways;
static double displays(const int*b,int c,const int*size){ int s[5]; for(int i=0;i<5;i++) s[i]=size[i];
  for(int i=0;i<5;i++) for(int j=i+1;j<5;j++) if(s[j]>s[i]){ int t=s[i]; s[i]=s[j]; s[j]=t; }
  int key=s[0]; for(int i=1;i<4;i++) key=6*key+(s[i]>5?5:s[i]); if(memo[key]>=0) return memo[key];
  for(int S=1;S<=FULL;S++){ if(!(S&(S-1))){ ways[S]=1; continue; } double w=0; int lo=S&-S, rest=S^lo;
    if(S==FULL||crossing(b,c,S)<=1) for(int A=rest;A;){ A=(A-1)&rest; w+=ways[A|lo]*ways[S^(A|lo)]; } ways[S]=w; }
  return memo[key]=ways[FULL]; }

static int blk[MAXC][5], nblk[MAXC], nc; static double sup[MAXC]; static u64 (*compat)[MAXW];
static int bysupport(const void*a,const void*b){ double x=sup[*(const int*)a],y=sup[*(const int*)b]; return x<y?1:x>y?-1:*(const int*)a-*(const int*)b; }
static int W; static int subset(const u64*a,const u64*b){ for(int i=0;i<W;i++) if(a[i]&~b[i]) return 0; return 1; }
static u64*pool; static size_t used, cap; static int *start, *len;
static u64 **compatz;
static void recursion(const int*pb,int pc,int m){ u64 last=(m&63)?(1ull<<(m&63))-1:~0ull; used=0;
  for(int S=1;S<=FULL;S++){ len[S]=0; start[S]=used;
    if(!(S&(S-1))){ for(int w=0;w<W;w++) pool[used+w]=~0ull; pool[used+W-1]=last; used+=W; len[S]=1; continue; }
    if(S!=FULL&&crossing(pb,pc,S)>1) continue;
    int L=0, lo=S&-S, rest=S^lo;
    for(int A=rest;A;){ A=(A-1)&rest; int a=A|lo, b=S^a;
      for(int i=0;i<len[a];i++) for(int j=0;j<len[b];j++){
        if(used+(size_t)(L+2)*W>cap){ cap*=2; pool=realloc(pool,cap*8); }
        u64*t=pool+used+(size_t)L*W; const u64*p=pool+start[a]+(size_t)i*W, *q=pool+start[b]+(size_t)j*W;
        for(int w=0;w<W;w++) t[w]=p[w]&q[w]&(S==FULL?~0ull:compat[S][w]);
        int z=L-1; while(z>=0&&!subset(t,pool+used+(size_t)z*W)) z--;
        if(z>=0){ if(z<L-1) for(int w=0;w<W;w++){ u64*x=pool+used+(size_t)z*W+w,*y=pool+used+(size_t)(L-1)*W+w,h=*x; *x=*y; *y=h; } continue; }
        int y=0; for(z=0;z<L;z++){ u64*v=pool+used+(size_t)z*W; if(subset(v,t)) continue; if(y!=z) memcpy(pool+used+(size_t)y*W,v,W*8); y++; }
        if(y!=L) memcpy(pool+used+(size_t)y*W,t,W*8); L=y+1; } }
    len[S]=L; used+=(size_t)L*W; } }
/* the same on X minus taxon z.  Clusters avoid the anchor: n-1, or n-2 when z = n-1.  crossz[S] = columns crossed at most once by S inside X-z */
static u64 *pool2; static size_t cap2; static int *start2,*len2; static u64 *Mz[MAXN]; static int nMz[MAXN], cMz[MAXN];
static void recursion_z(const int*pb,int pc,int m,int z){ u64 last=(m&63)?(1ull<<(m&63))-1:~0ull; size_t us=0; int X=ALL&~(1<<z); int an=31-__builtin_clz(X); int G=X&~(1<<an);
  int qb[5]; for(int i=0;i<pc;i++) qb[i]=pb[i]&X;
  for(int S=(0-G)&G;;S=(S-G)&G){ if(S){ len2[S]=0; start2[S]=us;
      if(!(S&(S-1))){ if(us+W>cap2){ cap2*=2; pool2=realloc(pool2,cap2*8); } for(int w=0;w<W;w++) pool2[us+w]=~0ull; pool2[us+W-1]=last; us+=W; len2[S]=1; }
      else if(S==G||crossing(qb,pc,S)<=1){ int L=0, lo=S&-S, rest=S^lo; const u64*cz=compatz[z]+(size_t)S*MAXW;
        for(int A=rest;A;){ A=(A-1)&rest; int a=A|lo, b=S^a;
          for(int i=0;i<len2[a];i++) for(int j=0;j<len2[b];j++){
            if(us+(size_t)(L+2)*W>cap2){ cap2*=2; pool2=realloc(pool2,cap2*8); }
            u64*t=pool2+us+(size_t)L*W; const u64*p=pool2+start2[a]+(size_t)i*W, *q=pool2+start2[b]+(size_t)j*W;
            for(int w=0;w<W;w++) t[w]=p[w]&q[w]&(S==G?~0ull:cz[w]);
            int y=L-1; while(y>=0&&!subset(t,pool2+us+(size_t)y*W)) y--;
            if(y>=0){ if(y<L-1) for(int w=0;w<W;w++){ u64*x=pool2+us+(size_t)y*W+w,*v=pool2+us+(size_t)(L-1)*W+w,h=*x; *x=*v; *v=h; } continue; }
            int k=0; for(y=0;y<L;y++){ u64*v=pool2+us+(size_t)y*W; if(subset(v,t)) continue; if(k!=y) memcpy(pool2+us+(size_t)k*W,v,W*8); k++; }
            if(k!=L) memcpy(pool2+us+(size_t)k*W,t,W*8); L=k+1; } }
        len2[S]=L; us+=(size_t)L*W; } }
    if(S==G) break; }
  int L=len2[G]; nMz[z]=L; if(L*W>cMz[z]){ cMz[z]=L*W; Mz[z]=realloc(Mz[z],(size_t)L*W*8); } memcpy(Mz[z],pool2+start2[G],(size_t)L*W*8); }

/* family on n taxa: blocks bl[c][0..4] (only blocks of size>=2), test compatibility on taxon set X (mask) */
static u8 okm[1<<MAXN];
static int compat_on(int (*bl)[5],const int*nb,int m,int X){
  int anchor=31-__builtin_clz(X); int F=X^(1<<anchor); if(!F||!(F&(F-1))) return 1;
  /* enumerate subsets of F in increasing order */
  for(int S=(0-F)&F;;S=(S-F)&F){ if(S){ if(!(S&(S-1))) okm[S]=1; else { int good=0;
        int blocked=0; if(S!=F){ for(int c=0;c<m&&!blocked;c++){ int x=0; for(int i=0;i<nb[c];i++){ int B=bl[c][i]&X; x+=(B&S)&&(B&~S); } if(x>1) blocked=1; } }
        if(!blocked){ int lo=S&-S, rest=S^lo; for(int A=rest;A&&!good;){ A=(A-1)&rest; if(okm[A|lo]&&okm[S^(A|lo)]) good=1; } }
        okm[S]=good; } }
    if(S==F) break; }
  return okm[F]; }

/* canonical form: rows coloured by refinement, then all permutations inside ties */
static int famb[16][5], famn[16], fm; static u8 st_[16][MAXN];          /* st_[c][row] = state index */
static char bestc[16][MAXN+1]; static int havebest;
static void consider(const int*perm){ char w[16][MAXN+1]; for(int c=0;c<fm;c++){ int name[16]; for(int i=0;i<16;i++) name[i]=-1; int k=0;
    for(int i=0;i<n;i++){ int s=st_[c][perm[i]]; if(name[s]<0) name[s]=k++; w[c][i]='0'+name[s]; } w[c][n]=0; }
  for(int i=0;i<fm;i++) for(int j=i+1;j<fm;j++) if(strcmp(w[j],w[i])<0){ char t[MAXN+1]; strcpy(t,w[i]); strcpy(w[i],w[j]); strcpy(w[j],t); }
  int cmp=0; if(havebest) for(int i=0;i<fm&&!cmp;i++) cmp=strcmp(w[i],bestc[i]); if(!havebest||cmp<0){ havebest=1; memcpy(bestc,w,sizeof w); } }
static void permute(int*perm,int pos,const u64*key){ if(pos==n){ consider(perm); return; }
  for(int j=pos;j<n;j++){ if(key[perm[j]]!=key[perm[pos]]&&j!=pos) { }
  }
  /* rows sorted by key: positions with the same key as sorted position pos may be exchanged */
  u64 k0=key[perm[pos]]; for(int j=pos;j<n;j++) if(key[perm[j]]==k0){ int t=perm[pos]; perm[pos]=perm[j]; perm[j]=t; permute(perm,pos+1,key); t=perm[pos]; perm[pos]=perm[j]; perm[j]=t; } }
static u64 mix(u64 h,u64 v){ h=(h^v)*0x9E3779B97F4A7C15ull; h^=h>>29; h*=0xBF58476D1CE4E5B9ull; h^=h>>32; return h; }
static void canon(void){ for(int c=0;c<fm;c++){ for(int i=0;i<n;i++) st_[c][i]=0; int k=0; for(int i=0;i<n;i++) st_[c][i]=255; for(int b=0;b<famn[c];b++){ for(int i=0;i<n;i++) if(famb[c][b]>>i&1) st_[c][i]=k; k++; } for(int i=0;i<n;i++) if(st_[c][i]==255) st_[c][i]=k++; }
  u64 key[MAXN]; for(int i=0;i<n;i++) key[i]=1;
  for(int it=0;it<4;it++){ u64 ck[16], nk[MAXN]; u64 sk[16][12];
    for(int c=0;c<fm;c++){ for(int s=0;s<12;s++) sk[c][s]=0; int cnt[12]={0}; for(int i=0;i<n;i++){ sk[c][st_[c][i]]+=mix(77,key[i]); cnt[st_[c][i]]++; } ck[c]=0; for(int s=0;s<12;s++) if(cnt[s]){ sk[c][s]=mix(sk[c][s],cnt[s]); ck[c]+=mix(5,sk[c][s]); } }
    for(int i=0;i<n;i++){ nk[i]=0; for(int c=0;c<fm;c++) nk[i]+=mix(mix(9,ck[c]),sk[c][st_[c][i]]); nk[i]=mix(nk[i],key[i]); }
    memcpy(key,nk,sizeof nk); }
  int perm[MAXN]; for(int i=0;i<n;i++) perm[i]=i; for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) if(key[perm[j]]<key[perm[i]]){ int t=perm[i]; perm[i]=perm[j]; perm[j]=t; }
  havebest=0; permute(perm,0,key); }

static int RW, ncol, chosen[64]; static u64*col; static long long nodes, sols, fams, kept; static int *aliasnext, *aliashead; static int pivb[5], pivn;
static u64 *hset; static long long hcap, hcnt;
static int seen_family(void){ u64 h=1; for(int i=0;i<fm;i++) for(const char*p=bestc[i];*p;p++) h=mix(h,*p); if(!h) h=1;
  if(2*hcnt>=hcap){ long long nc2=hcap?2*hcap:1<<16; u64*t=calloc(nc2,8); for(long long i=0;i<hcap;i++) if(hset[i]){ long long q=hset[i]&(nc2-1); while(t[q]) q=(q+1)&(nc2-1); t[q]=hset[i]; } free(hset); hset=t; hcap=nc2; }
  long long q=h&(hcap-1); while(hset[q]){ if(hset[q]==h) return 1; q=(q+1)&(hcap-1); } hset[q]=h; hcnt++; return 0; }
static long long bysize[16], bysizekept[16];
static void __attribute__((unused)) expand(int j,int k){ if(j==k){ fams++; bysize[fm=k+1]++;
    if(rowmin){ for(int z=0;z<n;z++) if(!compat_on(famb,famn,fm,ALL^(1<<z))) return; }
    canon(); if(seen_family()) return; kept++; bysizekept[fm]++; printf("F %d",fm); for(int i=0;i<fm;i++) printf(" %s",bestc[i]); printf("\n"); return; }
  for(int c=aliashead[chosen[j]];c>=0;c=aliasnext[c]){ memcpy(famb[j+1],blk[c],sizeof famb[0]); famn[j+1]=nblk[c]; expand(j+1,k); } }
/* alive[z] : list of members of Mz[z] containing every chosen column */
static int *alst[64][MAXN], aln[64][MAXN], alc[64][MAXN];
static void cover(int k,const u64*unhit,const u64*once,u64*avail,int aw){ nodes++;
  int left=0; for(int w=0;w<RW;w++) left+=__builtin_popcountll(unhit[w]);
  if(!left){ if(k>=need){ sols++; memcpy(famb[0],pivb,sizeof pivb); famn[0]=pivn; fm=k+1; for(int j=0;j<k;j++){ memcpy(famb[j+1],blk[chosen[j]],sizeof famb[0]); famn[j+1]=nblk[chosen[j]]; }
      fams++; bysize[fm]++; canon(); if(seen_family()) return; kept++; bysizekept[fm]++; printf("F %d",fm); for(int i=0;i<fm;i++) printf(" %s",bestc[i]); printf("\n"); } return; }
  if(k+left<need||k+1>=maxsize) return;
  /* columns still allowed: union over alive members, for every z */
  u64 lv[MAXW]; for(int w=0;w<aw;w++) lv[w]=avail[w];
  for(int z=0;z<n;z++){ u64 un[MAXW]; for(int w=0;w<W;w++) un[w]=0; const int*L=alst[k][z]; for(int i=0;i<aln[k][z];i++){ const u64*M=Mz[z]+(size_t)L[i]*W; for(int w=0;w<W;w++) un[w]|=M[w]; } int any=0; for(int w=0;w<aw;w++){ lv[w]&=un[w]; any|=lv[w]!=0; } if(!any) return; }
  u64 live[MAXW]; int list[MAXC], nl=0;
  for(int w=0;w<aw;w++){ live[w]=0; for(u64 b=lv[w];b;b&=b-1){ int c=64*w+__builtin_ctzll(b); const u64*x=col+(size_t)c*RW; int ok=0;
      for(int i=0;i<RW&&!ok;i++) ok=(x[i]&unhit[i])!=0;
      for(int s=0;s<k&&ok;s++){ const u64*y=col+(size_t)chosen[s]*RW; ok=0; for(int i=0;i<RW&&!ok;i++) ok=(once[i]&y[i]&~x[i])!=0; }
      if(ok){ live[w]|=1ull<<(c&63); list[nl++]=c; } } }
  if(k+nl<need) return;
  int best=1<<30, pivot=-1;
  for(int w=0;w<RW&&best>1;w++) for(u64 b=unhit[w];b&&best>1;b&=b-1){ int q=64*w+__builtin_ctzll(b), c=0;
      for(int j=0;j<nl&&c<best;j++) c+=(col[(size_t)list[j]*RW+(q>>6)]>>(q&63))&1;
      if(!c) return; if(c<best){ best=c; pivot=q; } }
  int branch[MAXC], nb=0; for(int j=0;j<nl;j++) if((col[(size_t)list[j]*RW+(pivot>>6)]>>(pivot&63))&1) branch[nb++]=list[j];
  u64 u2[RW], o2[RW];
  for(int j=0;j<nb;j++){ int c=branch[j]; const u64*x=col+(size_t)c*RW; live[c>>6]&=~(1ull<<(c&63));
    int dead=0; for(int z=0;z<n&&!dead;z++){ int q=0; if(alc[k+1][z]<aln[k][z]){ alc[k+1][z]=aln[k][z]; alst[k+1][z]=realloc(alst[k+1][z],sizeof(int)*aln[k][z]); } const int*L=alst[k][z]; int*D=alst[k+1][z]; for(int i=0;i<aln[k][z];i++) if(Mz[z][(size_t)L[i]*W+(c>>6)]>>(c&63)&1) D[q++]=L[i]; aln[k+1][z]=q; dead=!q; }
    if(dead) continue;
    for(int i=0;i<RW;i++){ u2[i]=unhit[i]&~x[i]; o2[i]=(unhit[i]&x[i])|(once[i]&~x[i]); }
    chosen[k]=c; cover(k+1,u2,o2,live,aw); } }

int main(int argc,char**argv){ n=atoi(argv[1]); R=atoi(argv[2]); K=atoi(argv[3]); int sh=atoi(argv[4]), parts=atoi(argv[5]), part=atoi(argv[6]); if(argc>7) rowmin=atoi(argv[7]); if(argc>8) maxsize=atoi(argv[8]);
  need=K-1; FULL=(1<<(n-1))-1; ALL=(1<<n)-1; make_shapes(); if(sh<0){ printf("%d\n",nshapes); return 0; }
  hull=malloc(sizeof(u16)<<n); ways=malloc(sizeof(double)<<n); for(int i=0;i<8000;i++) memo[i]=-1;
  Graph*g=&shape[sh]; automorphisms(g); make_hulls(g);
  int codes=1; for(int i=1;i<n;i++) codes*=R; u8*seen=calloc(codes/8+1,1);
  compat=calloc(FULL+1,sizeof*compat); start=malloc(sizeof(int)*(FULL+1)); len=malloc(sizeof(int)*(FULL+1)); cap=1<<22; pool=malloc(cap*8);
  start2=malloc(sizeof(int)*(ALL+1)); len2=malloc(sizeof(int)*(ALL+1)); cap2=1<<20; pool2=malloc(cap2*8);
  long long total=0, orbits=0, mine=0, covers=0; int maxrows=0;
  for(int pass=0;pass<2;pass++){ int s[MAXN], top[MAXN]; for(int i=0;i<n;i++) s[i]=top[i]=0;
    for(;;){ int b[5]={0,0,0,0,0}, size[5], e[5]={0,0,0,0,0}, c=0, code=0;
      for(int i=0;i<n;i++){ b[s[i]]|=1<<i; if(i) code=code*R+s[i]; }
      for(int i=0;i<5;i++){ size[i]=__builtin_popcount(b[i]); if(size[i]>1) e[c++]=b[i]; }
      int shown=displayed(e,c);
      if(pass==0){ total++; if(shown&&c>=2){ if(nc==MAXC) return 1; memcpy(blk[nc],e,sizeof e); nblk[nc]=c; sup[nc++]=displays(e,c,size); } }
      else if(!shown&&!(seen[code>>3]>>(code&7)&1)){
        for(int a=0;a<nautom;a++){ int t[MAXN], name[5]={-1,-1,-1,-1,-1}, k=0, cd=0; for(int i=0;i<n;i++) t[autom[a][i]]=s[i];
          for(int i=0;i<n;i++){ if(name[t[i]]<0) name[t[i]]=k++; if(i) cd=cd*R+name[t[i]]; } seen[cd>>3]|=1<<(cd&7); }
        if(orbits++%parts==part){ mine++; double d=displays(e,c,size); int m=0; while(m<nc&&sup[m]>=d) m++;
          if(m>=need){ W=(m+63)/64; recursion(e,c,m); int nr=len[FULL]; const u64*M=pool+start[FULL]; u64 last=(m&63)?(1ull<<(m&63))-1:~0ull;
            int dead=nr==0; for(int i=0;i<nr&&!dead;i++){ dead=1; for(int w=0;w<W;w++) if(M[(size_t)i*W+w]!=(w==W-1?last:~0ull)) dead=0; }
            if(!dead&&nr>=need){ RW=(nr+63)/64; if(nr>maxrows) maxrows=nr; col=calloc((size_t)m*RW,8);
              for(int i=0;i<nr;i++) for(int w=0;w<W;w++) for(u64 z=~M[(size_t)i*W+w]&(w==W-1?last:~0ull);z;z&=z-1) col[(size_t)(64*w+__builtin_ctzll(z))*RW+(i>>6)]|=1ull<<(i&63);
              int any2=0; { /* columns that hit nothing are never used: mask them */ }
              ncol=m; int *orig=0; if(ncol>=need){ covers++; int aw=(ncol+63)/64; u64 unhit[RW], once[RW], av[MAXW]; for(int i=0;i<RW;i++){ unhit[i]=~0ull; once[i]=0; } if(nr&63) unhit[RW-1]=(1ull<<(nr&63))-1;
                for(int w=0;w<aw;w++) av[w]=~0ull; if(ncol&63) av[aw-1]=(1ull<<(ncol&63))-1; (void)any2;
                int ok=1; for(int z=0;z<n&&ok;z++){ recursion_z(e,c,m,z); if(!nMz[z]) ok=0; if(alc[0][z]<nMz[z]){ alc[0][z]=nMz[z]; alst[0][z]=realloc(alst[0][z],sizeof(int)*nMz[z]); } aln[0][z]=nMz[z]; for(int i=0;i<nMz[z];i++) alst[0][z][i]=i; }
                memcpy(pivb,e,sizeof pivb); pivn=c; if(ok) cover(0,unhit,once,av,aw); }
              free(orig); free(col); } } } }
      int i=n-1; while(i>0&&(s[i]==top[i-1]+1||s[i]==R-1)) i--; if(!i) break;
      s[i]++; top[i]=s[i]>top[i-1]?s[i]:top[i-1]; for(int j=i+1;j<n;j++){ s[j]=0; top[j]=top[j-1]; } }
    if(!pass){ static int o[MAXC], tb[MAXC][5], tn[MAXC]; static double ts[MAXC]; for(int i=0;i<nc;i++) o[i]=i; qsort(o,nc,sizeof(int),bysupport);
      for(int i=0;i<nc;i++){ memcpy(tb[i],blk[o[i]],sizeof tb[i]); tn[i]=nblk[o[i]]; ts[i]=sup[o[i]]; } memcpy(blk,tb,sizeof blk); memcpy(nblk,tn,sizeof nblk); memcpy(sup,ts,sizeof sup);
      for(int S=1;S<=FULL;S++) for(int j=0;j<nc;j++) if(crossing(blk[j],nblk[j],S)<=1) compat[S][j>>6]|=1ull<<(j&63);
      compatz=malloc(sizeof(u64*)*n); for(int z=0;z<n;z++){ compatz[z]=calloc((size_t)(ALL+1)*MAXW,8); int X=ALL&~(1<<z); for(int S=1;S<=ALL;S++){ if(S&~X) continue; for(int j=0;j<nc;j++){ int x=0; for(int i=0;i<nblk[j];i++){ int B=blk[j][i]&X; x+=(B&S)&&(B&~S); } if(x<=1) compatz[z][(size_t)S*MAXW+(j>>6)]|=1ull<<(j&63); } } } } }
  printf("# shape %d of %d: columns %d orbits %lld searched %lld covers %lld sols %lld families %lld kept %lld nodes %lld maxrows %d |",sh,nshapes,nc,orbits,mine,covers,sols,fams,kept,nodes,maxrows);
  for(int i=0;i<16;i++) if(bysize[i]) printf(" m%d:%lld/%lld",i,bysize[i],bysizekept[i]); printf("\n"); return 0; }
```

## Appendix B. enumall.c

### enumall.c

SHA-256 `f4e334e54c59013a4efd3ecc2a6f00aabb41cc8493e1f2c87de1cd1b20dd81d8`. The search of #1280 without the size cutoff; taxon-minimality is tested only on complete families.

```c
/* Enumerate ALL column-minimal incompatible families with at least K columns, at most R states, on n taxa,
   keep those that are also row-minimal (every single-taxon deletion compatible), print canonical forms.
   Derived from search.c of PR 1280 (same tree shapes, pivots and rows). usage: enumall n R K shape parts part [rowmin=1] [maxsize] */
typedef unsigned long long u64; typedef unsigned short u16; typedef unsigned char u8; typedef __SIZE_TYPE__ size_t;
int printf(const char*,...); void*malloc(size_t); void*calloc(size_t,size_t); void*realloc(void*,size_t); void free(void*); int atoi(const char*);
int fflush(void*); void*memcpy(void*,const void*,size_t); void*memset(void*,int,size_t); int memcmp(const void*,const void*,size_t);
int strcmp(const char*,const char*); char*strcpy(char*,const char*); size_t strlen(const char*); void qsort(void*,size_t,size_t,int(*)(const void*,const void*));
#define MAXN 12
#define MAXC 4200
#define MAXW 66
static int n, R, K, need, FULL, ALL, rowmin=1, maxsize=99;
typedef struct { int m, adj[2*MAXN][3], deg[2*MAXN]; } Graph;
static Graph shape[64]; static int nshapes;
static void edge(Graph*g,int x,int y){ g->adj[x][g->deg[x]++]=y; g->adj[y][g->deg[y]++]=x; }
static void encode(const Graph*g,int v,int from,char*out){ if(v<g->m){ strcpy(out,"o"); return; }
  char c[2][80]; int k=0; for(int i=0;i<3;i++) if(g->adj[v][i]!=from) encode(g,g->adj[v][i],v,c[k++]);
  int s=strcmp(c[0],c[1])>0; out[0]='('; strcpy(out+1,c[s]); strcpy(out+strlen(out),c[1-s]); strcpy(out+strlen(out),")"); }
static void canonical(const Graph*g,char*best){ best[0]=0; for(int l=0;l<g->m;l++){ char s[80]; encode(g,g->adj[l][0],l,s); if(!best[0]||strcmp(s,best)<0) strcpy(best,s); } }
static void make_shapes(void){ static Graph cur[64],next[64]; static char code[64][80]; int count=1;
  memset(cur,0,sizeof cur); cur[0].m=3; for(int i=0;i<3;i++) edge(&cur[0],i,3);
  for(int m=4;m<=n;m++){ int k=0;
    for(int t=0;t<count;t++){ Graph*o=&cur[t]; int V=2*o->m-2;
      for(int x=0;x<V;x++) for(int i=0;i<o->deg[x];i++){ int y=o->adj[x][i]; if(y<x) continue;
        Graph h; memset(&h,0,sizeof h); h.m=m; int w=2*m-3;
        #define UP(z) ((z)<o->m?(z):(z)+1)
        for(int p=0;p<V;p++) for(int j=0;j<o->deg[p];j++){ int q=o->adj[p][j]; if(q>p&&!(p==x&&q==y)) edge(&h,UP(p),UP(q)); }
        edge(&h,UP(x),w); edge(&h,UP(y),w); edge(&h,m-1,w);
        char s[80]; canonical(&h,s); int old=0; for(int j=0;j<k;j++) if(!strcmp(code[j],s)) old=1;
        if(!old){ strcpy(code[k],s); next[k++]=h; } } }
    count=k; memcpy(cur,next,sizeof cur); }
  nshapes=count; memcpy(shape,cur,sizeof shape); }
static u8 (*autom)[MAXN]; static int nautom, capautom, image[MAXN];
static void match(const Graph*g,int (*todo)[4],int top){
  if(!top){ if(nautom==capautom){ capautom=capautom?2*capautom:64; autom=realloc(autom,capautom*sizeof*autom); }
    for(int i=0;i<n;i++) autom[nautom][i]=image[i]; nautom++; return; }
  int st[2*MAXN][4]; memcpy(st,todo,sizeof(int)*4*top); top--; int u=st[top][0],fu=st[top][1],v=st[top][2],fv=st[top][3];
  if((u<n)!=(v<n)) return; if(u<n){ image[u]=v; match(g,st,top); return; }
  char a[80],b[80]; encode(g,u,fu,a); encode(g,v,fv,b); if(strcmp(a,b)) return;
  int cu[2],cv[2],k=0; for(int i=0;i<3;i++) if(g->adj[u][i]!=fu) cu[k++]=g->adj[u][i];
  k=0; for(int i=0;i<3;i++) if(g->adj[v][i]!=fv) cv[k++]=g->adj[v][i];
  for(int z=0;z<2;z++){ for(int j=0;j<2;j++){ st[top+j][0]=cu[j]; st[top+j][1]=u; st[top+j][2]=cv[j^z]; st[top+j][3]=v; } match(g,st,top+2); } }
static void automorphisms(const Graph*g){ nautom=0; for(int v=0;v<n;v++){ image[0]=v; int st[1][4]={{g->adj[0][0],0,g->adj[v][0],v}}; match(g,st,1); } }
static u16*hull; static int cluster[2*MAXN], ncluster;
static int clusters(const Graph*g,int v,int from){ int s=0; if(v<n) return 1<<v; for(int i=0;i<3;i++) if(g->adj[v][i]!=from) s|=clusters(g,g->adj[v][i],v); cluster[ncluster++]=s; return s; }
static void make_hulls(const Graph*g){ ncluster=0; clusters(g,g->adj[n-1][0],n-1); ncluster--;
  for(int B=0;B<=ALL;B++){ hull[B]=0; for(int e=0;e<ncluster;e++) if((B&cluster[e])&&(B&~cluster[e])) hull[B]|=1<<e; } }
static int displayed(const int*b,int c){ int used=0; for(int i=0;i<c;i++){ if(used&hull[b[i]]) return 0; used|=hull[b[i]]; } return 1; }
static int crossing(const int*b,int c,int S){ int x=0; for(int i=0;i<c;i++) x+=(b[i]&S)&&(b[i]&~S); return x; }
static double memo[8000], *ways;
static double displays(const int*b,int c,const int*size){ int s[5]; for(int i=0;i<5;i++) s[i]=size[i];
  for(int i=0;i<5;i++) for(int j=i+1;j<5;j++) if(s[j]>s[i]){ int t=s[i]; s[i]=s[j]; s[j]=t; }
  int key=s[0]; for(int i=1;i<4;i++) key=6*key+(s[i]>5?5:s[i]); if(memo[key]>=0) return memo[key];
  for(int S=1;S<=FULL;S++){ if(!(S&(S-1))){ ways[S]=1; continue; } double w=0; int lo=S&-S, rest=S^lo;
    if(S==FULL||crossing(b,c,S)<=1) for(int A=rest;A;){ A=(A-1)&rest; w+=ways[A|lo]*ways[S^(A|lo)]; } ways[S]=w; }
  return memo[key]=ways[FULL]; }

static int blk[MAXC][5], nblk[MAXC], nc; static double sup[MAXC]; static u64 (*compat)[MAXW];
static int bysupport(const void*a,const void*b){ double x=sup[*(const int*)a],y=sup[*(const int*)b]; return x<y?1:x>y?-1:*(const int*)a-*(const int*)b; }
static int W; static int subset(const u64*a,const u64*b){ for(int i=0;i<W;i++) if(a[i]&~b[i]) return 0; return 1; }
static u64*pool; static size_t used, cap; static int *start, *len;
static void recursion(const int*pb,int pc,int m){ u64 last=(m&63)?(1ull<<(m&63))-1:~0ull; used=0;
  for(int S=1;S<=FULL;S++){ len[S]=0; start[S]=used;
    if(!(S&(S-1))){ for(int w=0;w<W;w++) pool[used+w]=~0ull; pool[used+W-1]=last; used+=W; len[S]=1; continue; }
    if(S!=FULL&&crossing(pb,pc,S)>1) continue;
    int L=0, lo=S&-S, rest=S^lo;
    for(int A=rest;A;){ A=(A-1)&rest; int a=A|lo, b=S^a;
      for(int i=0;i<len[a];i++) for(int j=0;j<len[b];j++){
        if(used+(size_t)(L+2)*W>cap){ cap*=2; pool=realloc(pool,cap*8); }
        u64*t=pool+used+(size_t)L*W; const u64*p=pool+start[a]+(size_t)i*W, *q=pool+start[b]+(size_t)j*W;
        for(int w=0;w<W;w++) t[w]=p[w]&q[w]&(S==FULL?~0ull:compat[S][w]);
        int z=L-1; while(z>=0&&!subset(t,pool+used+(size_t)z*W)) z--;
        if(z>=0){ if(z<L-1) for(int w=0;w<W;w++){ u64*x=pool+used+(size_t)z*W+w,*y=pool+used+(size_t)(L-1)*W+w,h=*x; *x=*y; *y=h; } continue; }
        int y=0; for(z=0;z<L;z++){ u64*v=pool+used+(size_t)z*W; if(subset(v,t)) continue; if(y!=z) memcpy(pool+used+(size_t)y*W,v,W*8); y++; }
        if(y!=L) memcpy(pool+used+(size_t)y*W,t,W*8); L=y+1; } }
    len[S]=L; used+=(size_t)L*W; } }

/* family on n taxa: blocks bl[c][0..4] (only blocks of size>=2), test compatibility on taxon set X (mask) */
static u8 okm[1<<MAXN];
static int compat_on(int (*bl)[5],const int*nb,int m,int X){
  int anchor=31-__builtin_clz(X); int F=X^(1<<anchor); if(!F||!(F&(F-1))) return 1;
  /* enumerate subsets of F in increasing order */
  for(int S=(0-F)&F;;S=(S-F)&F){ if(S){ if(!(S&(S-1))) okm[S]=1; else { int good=0;
        int blocked=0; if(S!=F){ for(int c=0;c<m&&!blocked;c++){ int x=0; for(int i=0;i<nb[c];i++){ int B=bl[c][i]&X; x+=(B&S)&&(B&~S); } if(x>1) blocked=1; } }
        if(!blocked){ int lo=S&-S, rest=S^lo; for(int A=rest;A&&!good;){ A=(A-1)&rest; if(okm[A|lo]&&okm[S^(A|lo)]) good=1; } }
        okm[S]=good; } }
    if(S==F) break; }
  return okm[F]; }

/* canonical form: rows coloured by refinement, then all permutations inside ties */
static int famb[16][5], famn[16], fm; static u8 st_[16][MAXN];          /* st_[c][row] = state index */
static char bestc[16][MAXN+1]; static int havebest;
static void consider(const int*perm){ char w[16][MAXN+1]; for(int c=0;c<fm;c++){ int name[16]; for(int i=0;i<16;i++) name[i]=-1; int k=0;
    for(int i=0;i<n;i++){ int s=st_[c][perm[i]]; if(name[s]<0) name[s]=k++; w[c][i]='0'+name[s]; } w[c][n]=0; }
  for(int i=0;i<fm;i++) for(int j=i+1;j<fm;j++) if(strcmp(w[j],w[i])<0){ char t[MAXN+1]; strcpy(t,w[i]); strcpy(w[i],w[j]); strcpy(w[j],t); }
  int cmp=0; if(havebest) for(int i=0;i<fm&&!cmp;i++) cmp=strcmp(w[i],bestc[i]); if(!havebest||cmp<0){ havebest=1; memcpy(bestc,w,sizeof w); } }
static void permute(int*perm,int pos,const u64*key){ if(pos==n){ consider(perm); return; }
  for(int j=pos;j<n;j++){ if(key[perm[j]]!=key[perm[pos]]&&j!=pos) { }
  }
  /* rows sorted by key: positions with the same key as sorted position pos may be exchanged */
  u64 k0=key[perm[pos]]; for(int j=pos;j<n;j++) if(key[perm[j]]==k0){ int t=perm[pos]; perm[pos]=perm[j]; perm[j]=t; permute(perm,pos+1,key); t=perm[pos]; perm[pos]=perm[j]; perm[j]=t; } }
static u64 mix(u64 h,u64 v){ h=(h^v)*0x9E3779B97F4A7C15ull; h^=h>>29; h*=0xBF58476D1CE4E5B9ull; h^=h>>32; return h; }
static void canon(void){ for(int c=0;c<fm;c++){ for(int i=0;i<n;i++) st_[c][i]=0; int k=0; for(int i=0;i<n;i++) st_[c][i]=255; for(int b=0;b<famn[c];b++){ for(int i=0;i<n;i++) if(famb[c][b]>>i&1) st_[c][i]=k; k++; } for(int i=0;i<n;i++) if(st_[c][i]==255) st_[c][i]=k++; }
  u64 key[MAXN]; for(int i=0;i<n;i++) key[i]=1;
  for(int it=0;it<4;it++){ u64 ck[16], nk[MAXN]; u64 sk[16][12];
    for(int c=0;c<fm;c++){ for(int s=0;s<12;s++) sk[c][s]=0; int cnt[12]={0}; for(int i=0;i<n;i++){ sk[c][st_[c][i]]+=mix(77,key[i]); cnt[st_[c][i]]++; } ck[c]=0; for(int s=0;s<12;s++) if(cnt[s]){ sk[c][s]=mix(sk[c][s],cnt[s]); ck[c]+=mix(5,sk[c][s]); } }
    for(int i=0;i<n;i++){ nk[i]=0; for(int c=0;c<fm;c++) nk[i]+=mix(mix(9,ck[c]),sk[c][st_[c][i]]); nk[i]=mix(nk[i],key[i]); }
    memcpy(key,nk,sizeof nk); }
  int perm[MAXN]; for(int i=0;i<n;i++) perm[i]=i; for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) if(key[perm[j]]<key[perm[i]]){ int t=perm[i]; perm[i]=perm[j]; perm[j]=t; }
  havebest=0; permute(perm,0,key); }

static int RW, ncol, chosen[64]; static u64*col; static long long nodes, sols, fams, kept; static int *aliasnext, *aliashead; static int pivb[5], pivn;
static u64 *hset; static long long hcap, hcnt;
static int seen_family(void){ u64 h=1; for(int i=0;i<fm;i++) for(const char*p=bestc[i];*p;p++) h=mix(h,*p); if(!h) h=1;
  if(2*hcnt>=hcap){ long long nc2=hcap?2*hcap:1<<16; u64*t=calloc(nc2,8); for(long long i=0;i<hcap;i++) if(hset[i]){ long long q=hset[i]&(nc2-1); while(t[q]) q=(q+1)&(nc2-1); t[q]=hset[i]; } free(hset); hset=t; hcap=nc2; }
  long long q=h&(hcap-1); while(hset[q]){ if(hset[q]==h) return 1; q=(q+1)&(hcap-1); } hset[q]=h; hcnt++; return 0; }
static long long bysize[16], bysizekept[16];
static void expand(int j,int k){ if(j==k){ fams++; bysize[fm=k+1]++;
    if(rowmin){ for(int z=0;z<n;z++) if(!compat_on(famb,famn,fm,ALL^(1<<z))) return; }
    canon(); if(seen_family()) return; kept++; bysizekept[fm]++; printf("F %d",fm); for(int i=0;i<fm;i++) printf(" %s",bestc[i]); printf("\n"); return; }
  for(int c=aliashead[chosen[j]];c>=0;c=aliasnext[c]){ memcpy(famb[j+1],blk[c],sizeof famb[0]); famn[j+1]=nblk[c]; expand(j+1,k); } }
static void cover(int k,const u64*unhit,const u64*once,u64*avail,int aw){ nodes++;
  int left=0; for(int w=0;w<RW;w++) left+=__builtin_popcountll(unhit[w]);
  if(!left){ if(k>=need){ sols++; memcpy(famb[0],pivb,sizeof pivb); famn[0]=pivn; expand(0,k); } return; }
  if(k+left<need||k+1>=maxsize) return;
  u64 live[MAXW]; int list[MAXC], nl=0;
  for(int w=0;w<aw;w++){ live[w]=0; for(u64 b=avail[w];b;b&=b-1){ int c=64*w+__builtin_ctzll(b); const u64*x=col+(size_t)c*RW; int ok=0;
      for(int i=0;i<RW&&!ok;i++) ok=(x[i]&unhit[i])!=0;
      for(int s=0;s<k&&ok;s++){ const u64*y=col+(size_t)chosen[s]*RW; ok=0; for(int i=0;i<RW&&!ok;i++) ok=(once[i]&y[i]&~x[i])!=0; }
      if(ok){ live[w]|=1ull<<(c&63); list[nl++]=c; } } }
  if(k+nl<need) return;
  int best=1<<30, pivot=-1;
  for(int w=0;w<RW&&best>1;w++) for(u64 b=unhit[w];b&&best>1;b&=b-1){ int q=64*w+__builtin_ctzll(b), c=0;
      for(int j=0;j<nl&&c<best;j++) c+=(col[(size_t)list[j]*RW+(q>>6)]>>(q&63))&1;
      if(!c) return; if(c<best){ best=c; pivot=q; } }
  int branch[MAXC], nb=0; for(int j=0;j<nl;j++) if((col[(size_t)list[j]*RW+(pivot>>6)]>>(pivot&63))&1) branch[nb++]=list[j];
  u64 u2[RW], o2[RW];
  for(int j=0;j<nb;j++){ int c=branch[j]; const u64*x=col+(size_t)c*RW; live[c>>6]&=~(1ull<<(c&63));
    for(int i=0;i<RW;i++){ u2[i]=unhit[i]&~x[i]; o2[i]=(unhit[i]&x[i])|(once[i]&~x[i]); }
    chosen[k]=c; cover(k+1,u2,o2,live,aw); } }

int main(int argc,char**argv){ n=atoi(argv[1]); R=atoi(argv[2]); K=atoi(argv[3]); int sh=atoi(argv[4]), parts=atoi(argv[5]), part=atoi(argv[6]); if(argc>7) rowmin=atoi(argv[7]); if(argc>8) maxsize=atoi(argv[8]);
  need=K-1; FULL=(1<<(n-1))-1; ALL=(1<<n)-1; make_shapes(); if(sh<0){ printf("%d\n",nshapes); return 0; }
  hull=malloc(sizeof(u16)<<n); ways=malloc(sizeof(double)<<n); for(int i=0;i<8000;i++) memo[i]=-1;
  Graph*g=&shape[sh]; automorphisms(g); make_hulls(g);
  int codes=1; for(int i=1;i<n;i++) codes*=R; u8*seen=calloc(codes/8+1,1);
  compat=calloc(FULL+1,sizeof*compat); start=malloc(sizeof(int)*(FULL+1)); len=malloc(sizeof(int)*(FULL+1)); cap=1<<22; pool=malloc(cap*8);
  aliasnext=malloc(sizeof(int)*MAXC); aliashead=malloc(sizeof(int)*MAXC);
  long long total=0, orbits=0, mine=0, covers=0; int maxrows=0;
  for(int pass=0;pass<2;pass++){ int s[MAXN], top[MAXN]; for(int i=0;i<n;i++) s[i]=top[i]=0;
    for(;;){ int b[5]={0,0,0,0,0}, size[5], e[5]={0,0,0,0,0}, c=0, code=0;
      for(int i=0;i<n;i++){ b[s[i]]|=1<<i; if(i) code=code*R+s[i]; }
      for(int i=0;i<5;i++){ size[i]=__builtin_popcount(b[i]); if(size[i]>1) e[c++]=b[i]; }
      int shown=displayed(e,c);
      if(pass==0){ total++; if(shown&&c>=2){ if(nc==MAXC) return 1; memcpy(blk[nc],e,sizeof e); nblk[nc]=c; sup[nc++]=displays(e,c,size); } }
      else if(!shown&&!(seen[code>>3]>>(code&7)&1)){
        for(int a=0;a<nautom;a++){ int t[MAXN], name[5]={-1,-1,-1,-1,-1}, k=0, cd=0; for(int i=0;i<n;i++) t[autom[a][i]]=s[i];
          for(int i=0;i<n;i++){ if(name[t[i]]<0) name[t[i]]=k++; if(i) cd=cd*R+name[t[i]]; } seen[cd>>3]|=1<<(cd&7); }
        if(orbits++%parts==part){ mine++; double d=displays(e,c,size); int m=0; while(m<nc&&sup[m]>=d) m++;
          if(m>=need){ W=(m+63)/64; recursion(e,c,m); int nr=len[FULL]; const u64*M=pool+start[FULL]; u64 last=(m&63)?(1ull<<(m&63))-1:~0ull;
            int dead=nr==0; for(int i=0;i<nr&&!dead;i++){ dead=1; for(int w=0;w<W;w++) if(M[(size_t)i*W+w]!=(w==W-1?last:~0ull)) dead=0; }
            if(!dead&&nr>=need){ RW=(nr+63)/64; if(nr>maxrows) maxrows=nr; col=calloc((size_t)m*RW,8);
              for(int i=0;i<nr;i++) for(int w=0;w<W;w++) for(u64 z=~M[(size_t)i*W+w]&(w==W-1?last:~0ull);z;z&=z-1) col[(size_t)(64*w+__builtin_ctzll(z))*RW+(i>>6)]|=1ull<<(i&63);
              static int table[16384]; memset(table,-1,sizeof table); ncol=0; int *orig=malloc(sizeof(int)*m);
              for(int j=0;j<m;j++){ u64 h=0, any=0; for(int i=0;i<RW;i++){ u64 v=col[(size_t)j*RW+i]; h=(h^v)*0x9E3779B97F4A7C15ull; h^=h>>29; any|=v; } if(!any) continue;
                int q=h&16383, dup=-1; for(;table[q]>=0;q=(q+1)&16383) if(!memcmp(col+(size_t)table[q]*RW,col+(size_t)j*RW,RW*8)){ dup=table[q]; break; }
                if(dup>=0){ aliasnext[j]=aliashead[dup]; aliashead[dup]=j; continue; }
                table[q]=ncol; if(ncol!=j) memcpy(col+(size_t)ncol*RW,col+(size_t)j*RW,RW*8); aliashead[ncol]=j; aliasnext[j]=-1; orig[ncol++]=j; }
              if(ncol>=need){ covers++; int aw=(ncol+63)/64; u64 unhit[RW], once[RW], av[MAXW]; for(int i=0;i<RW;i++){ unhit[i]=~0ull; once[i]=0; } if(nr&63) unhit[RW-1]=(1ull<<(nr&63))-1;
                for(int w=0;w<aw;w++) av[w]=~0ull; if(ncol&63) av[aw-1]=(1ull<<(ncol&63))-1;
                memcpy(pivb,e,sizeof pivb); pivn=c; cover(0,unhit,once,av,aw); }
              free(orig); free(col); } } } }
      int i=n-1; while(i>0&&(s[i]==top[i-1]+1||s[i]==R-1)) i--; if(!i) break;
      s[i]++; top[i]=s[i]>top[i-1]?s[i]:top[i-1]; for(int j=i+1;j<n;j++){ s[j]=0; top[j]=top[j-1]; } }
    if(!pass){ static int o[MAXC], tb[MAXC][5], tn[MAXC]; static double ts[MAXC]; for(int i=0;i<nc;i++) o[i]=i; qsort(o,nc,sizeof(int),bysupport);
      for(int i=0;i<nc;i++){ memcpy(tb[i],blk[o[i]],sizeof tb[i]); tn[i]=nblk[o[i]]; ts[i]=sup[o[i]]; } memcpy(blk,tb,sizeof blk); memcpy(nblk,tn,sizeof nblk); memcpy(sup,ts,sizeof sup);
      for(int S=1;S<=FULL;S++) for(int j=0;j<nc;j++) if(crossing(blk[j],nblk[j],S)<=1) compat[S][j>>6]|=1ull<<(j&63); } }
  printf("# shape %d of %d: columns %d orbits %lld searched %lld covers %lld sols %lld families %lld kept %lld nodes %lld maxrows %d |",sh,nshapes,nc,orbits,mine,covers,sols,fams,kept,nodes,maxrows);
  for(int i=0;i<16;i++) if(bysize[i]) printf(" m%d:%lld/%lld",i,bysize[i],bysizekept[i]); printf("\n"); return 0; }
```

## Appendix C. sound.c

### sound.c

SHA-256 `03e704f777840b5d326cb00a6d2b8003fe072d2b0557a774a62f5d76936cd42b`. Independent soundness check by leaf insertion.

```c
/* Independent soundness check for lists of families ("F m w1 .. wm", one word per column, one character per taxon).
   For every family: (a) incompatible, (b) every one-column deletion compatible, (c) every one-taxon deletion compatible,
   (d) columns pairwise different and each with at least two classes of size >= 2, (e) at most R states per column.
   Compatibility test: insert taxa one at a time into every edge of an unrooted binary tree, rejecting a partial tree
   as soon as some edge is crossed by two different classes of one column (restricted to the taxa inserted so far).
   This is a different algorithm from the subset recursion used by the search programs. usage: sound R < list */
int printf(const char*,...); int scanf(const char*,...); int atoi(const char*); __SIZE_TYPE__ strlen(const char*); int strcmp(const char*,const char*);
#define MX 16
static int n,m,R; static char w[20][MX+2]; static int st[20][MX];   /* st[c][t] = state of taxon t in column c */
static int skipcol, skiptax;
static int eu[2*MX],ev[2*MX],ne; static int adj[2*MX][3],deg[2*MX]; static int ord[MX],no;
static int side(int v,int from){ if(v<n) return 1<<v; int s=0; for(int i=0;i<deg[v];i++) if(adj[v][i]!=from) s|=side(adj[v][i],v); return s; }
static int edges_ok(int cur){ for(int e=0;e<ne;e++){ int S=side(ev[e],eu[e])&cur, Tm=cur&~S; if(!S||!Tm) continue;
    for(int c=0;c<m;c++){ if(c==skipcol) continue; int cross=0; unsigned seenS=0,seenT=0; for(int t=0;t<n;t++) if(cur>>t&1){ if(S>>t&1) seenS|=1u<<st[c][t]; else seenT|=1u<<st[c][t]; }
      cross=__builtin_popcount(seenS&seenT); if(cross>1) return 0; } }
  return 1; }
static void rep(int a,int o,int q){ for(int i=0;i<deg[a];i++) if(adj[a][i]==o){ adj[a][i]=q; return; } }
static int grow(int k,int cur){ if(k==no) return 1; int l=ord[k], wv=MX+k; int E=ne;
  for(int e=0;e<E;e++){ int u=eu[e],v=ev[e]; rep(u,v,wv); rep(v,u,wv); adj[wv][0]=u; adj[wv][1]=v; adj[wv][2]=l; deg[wv]=3; adj[l][0]=wv; deg[l]=1;
    ev[e]=wv; eu[ne]=wv; ev[ne++]=v; eu[ne]=wv; ev[ne++]=l;
    int ok=edges_ok(cur|1<<l) && grow(k+1,cur|1<<l);
    ne-=2; ev[e]=v; rep(u,wv,v); rep(v,wv,u); deg[l]=0; deg[wv]=0; if(ok) return 1; }
  return 0; }
static int compatible(void){ no=0; for(int t=0;t<n;t++) if(t!=skiptax) ord[no++]=t; if(no<4) return 1;
  for(int v=0;v<2*MX;v++) deg[v]=0; int c0=MX+2; ne=0; for(int t=0;t<3;t++){ adj[ord[t]][0]=c0; deg[ord[t]]=1; adj[c0][t]=ord[t]; eu[ne]=c0; ev[ne++]=ord[t]; } deg[c0]=3;
  int cur=(1<<ord[0])|(1<<ord[1])|(1<<ord[2]); return grow(3,cur); }
int main(int argc,char**argv){ R=atoi(argv[1]); char f[4]; long long fam=0,bad=0; long long bycols[20]={0};
  while(scanf("%3s %d",f,&m)==2){ for(int c=0;c<m;c++) scanf("%17s",w[c]); n=strlen(w[0]); fam++; int ok=1;
    for(int c=0;c<m;c++){ if((int)strlen(w[c])!=n) ok=0; int cnt[10]={0}, ns=0; for(int t=0;t<n;t++){ int s=w[c][t]-'0'; if(s<0||s>9){ ok=0; s=0; } st[c][t]=s; if(!cnt[s]++) ns++; } int big=0; for(int s=0;s<10;s++) big+=cnt[s]>=2; if(ns>R||big<2) ok=0; for(int d=0;d<c;d++) if(!strcmp(w[c],w[d])) ok=0; }
    skipcol=-1; skiptax=-1; if(ok&&compatible()) ok=0;
    for(int c=0;c<m&&ok;c++){ skipcol=c; if(!compatible()) ok=0; } skipcol=-1;
    for(int t=0;t<n&&ok;t++){ skiptax=t; if(!compatible()) ok=0; } skiptax=-1;
    if(!ok){ bad++; if(bad<=5){ printf("NOT both-minimal:"); for(int c=0;c<m;c++) printf(" %s",w[c]); printf("\n"); } } else bycols[m]++; }
  printf("families %lld, failing %lld; passing by number of columns:",fam,bad); for(int i=0;i<20;i++) if(bycols[i]) printf(" %d:%lld",i,bycols[i]); printf("\n"); return bad?1:0; }
```

## Appendix D. indep6.py and recanon.py

### indep6.py

SHA-256 `d90fd3f681911248ff41bbd942b0eff5a14ef96656eda480af10333d6083c597`. Independent completeness check for small numbers of taxa.

```python
"""Independent completeness check on n taxa (small n): all column-minimal incompatible families of R-state
characters = minimal transversals of the sets {characters not displayed by tree t}; keep the row-minimal ones;
canonical form by brute force over all taxon permutations. Prints counts by number of columns and writes the
canonical list. Different algorithm from the search programs (no reference tree, no pivots).
usage: python indep6.py n R out.txt"""
import sys, itertools
n=int(sys.argv[1]); R=int(sys.argv[2]); out=sys.argv[3]
def partitions(n):
    def rec(i,blocks):
        if i==n: yield [b[:] for b in blocks]; return
        for b in blocks:
            b.append(i); yield from rec(i+1,blocks); b.pop()
        blocks.append([i]); yield from rec(i+1,blocks); blocks.pop()
    yield from rec(0,[])
cols=[]
for p in partitions(n):
    if len(p)>R: continue
    big=[sum(1<<x for x in b) for b in p if len(b)>=2]
    if len(big)>=2: cols.append((tuple(sorted(big)),p))
def trees(m):
    # unrooted binary trees on leaves 0..m-1 as edge lists; internal vertices numbered from m
    if m==3:
        yield [(0,3),(1,3),(2,3)]; return
    for t in trees(m-1):
        # relabel internal vertices of t (>= m-1) to >= m
        t2=[(a if a<m-1 else a+1, b if b<m-1 else b+1) for a,b in t]
        w=2*m-3+1  # new internal vertex id (unique)
        for i,(a,b) in enumerate(t2):
            yield t2[:i]+t2[i+1:]+[(a,w),(b,w),(m-1,w)]
def splits(t,taxa):
    adj={}
    for a,b in t: adj.setdefault(a,[]).append(b); adj.setdefault(b,[]).append(a)
    def side(v,frm):
        if v in taxa: return 1<<v
        s=0
        for u in adj[v]:
            if u!=frm: s|=side(u,v)
        return s
    res=[]
    for a,b in t:
        S=side(b,a); res.append(S)
    return res
FULL=(1<<n)-1
def displays(spl,blocks,mask=FULL):
    for S in spl:
        S&=mask; T=mask&~S
        if not S or not T: continue
        c=0
        for B in blocks:
            if B&S and B&T: c+=1
        if c>1: return False
    return True
T=list(trees(n)); taxa=set(range(n))
SPL=[splits(t,taxa) for t in T]
print("columns",len(cols),"trees",len(T))
edges=[]
for s in SPL:
    e=0
    for j,(bl,p) in enumerate(cols):
        if not displays(s,bl): e|=1<<j
    edges.append(e)
edges=sorted(set(edges),key=lambda x:bin(x).count('1'))
mine=[]
for e in edges:
    if not any((f&e)==f for f in mine): mine.append(e)
print("minimal edges",len(mine))
# Berge-type incremental minimal transversals with private-edge minimality test
trans=[0]; done=[]
for e in mine:
    new=[]
    for t in trans:
        if t&e: new.append(t); continue
        x=e
        while x:
            c=x&-x; x^=c; t2=t|c; ok=True
            y=t
            while y and ok:
                u=y&-y; y^=u
                if not any((t2&f)==u for f in done): ok=False
            if ok: new.append(t2)
    done.append(e); trans=new
print("column-minimal incompatible families (labelled):",len(trans))
# row-minimality: for each taxon z, restricted family compatible on the other taxa
subtrees={}
def compat_without(fam,z):
    m=FULL&~(1<<z)
    rest=[i for i in range(n) if i!=z]
    if len(rest)<4: return True
    key=z
    if key not in subtrees:
        # trees on rest: relabel
        lst=[]
        for t in trees(n-1):
            rel=[(rest[a] if a<n-1 else 100+a, rest[b] if b<n-1 else 100+b) for a,b in t]
            lst.append(splits(rel,set(rest)))
        subtrees[key]=lst
    for s in subtrees[key]:
        if all(displays(s,[B&m for B in cols[j][0] if bin(B&m).count('1')>=2],m) for j in fam): return True
    return False
def canon(fam):
    best=None
    words=[]
    for j in fam:
        lab=[0]*n
        for k,b in enumerate(cols[j][1]):
            for x in b: lab[x]=k
        words.append(lab)
    for perm in itertools.permutations(range(n)):
        ws=[]
        for lab in words:
            name={}; s=''
            for i in range(n):
                v=lab[perm[i]]
                if v not in name: name[v]=str(len(name))
                s+=name[v]
            ws.append(s)
        ws=tuple(sorted(ws))
        if best is None or ws<best: best=ws
    return best
res=set()
for t in trans:
    fam=[j for j in range(len(cols)) if t>>j&1]
    if all(compat_without(fam,z) for z in range(n)):
        res.add(canon(fam))
from collections import Counter
print("both-minimal classes by columns:",dict(sorted(Counter(len(f) for f in res).items())))
with open(out,'w') as fo:
    for f in sorted(res): fo.write("F %d %s\n"%(len(f),' '.join(f)))
```

### recanon.py

SHA-256 `cb9bbf6348c21ecc120b516419fcbb56882e8c41b2430e75352afc883e76b710`. Brute-force canonical form, to compare lists from different programs.

```python
"""Re-canonicalise a list of families ("F m w1..wm") by brute force over all taxon permutations, so lists from
different programs can be compared as sets. usage: python recanon.py in.txt out.txt"""
import sys,itertools
fams=set()
for l in open(sys.argv[1]):
    if not l.startswith('F '): continue
    ws=l.split()[2:]; n=len(ws[0]); best=None
    for perm in itertools.permutations(range(n)):
        cur=[]
        for w in ws:
            name={}; s=''
            for i in range(n):
                v=w[perm[i]]
                if v not in name: name[v]=str(len(name))
                s+=name[v]
            cur.append(s)
        cur=tuple(sorted(cur))
        if best is None or cur<best: best=cur
    fams.add(best)
with open(sys.argv[2],'w') as fo:
    for f in sorted(fams): fo.write("F %d %s\n"%(len(f),' '.join(f)))
print(len(fams))
```
