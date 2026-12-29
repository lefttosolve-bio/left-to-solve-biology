# No five-state obstruction with eight or more characters on at most 12 taxa

**Status: a computation offered for review. It is not a certified interval, gives no new witness, and does not settle f(5).**

**Result.** Consider complete characters with at most five states each. Every incompatible family on at most 12 taxa has an incompatible subfamily of at most seven characters. A five-state witness that improves the known lower bound f(5) >= 7 therefore needs at least 13 taxa. The earlier exhaustive computations listed below stop at ten taxa.

Repeating a taxon changes neither the compatibility of a family nor its numbers of states, so the search at 12 taxa also covers smaller taxon sets. The sizes 9, 10 and 11 were searched separately as well.

## Prior work used

* Shutters, Vakati and Fernández-Baca, [arXiv:1205.5779](https://arxiv.org/abs/1205.5779): seven characters are attained.
* Wu and Peng, [Zenodo 24711094](https://doi.org/10.5281/zenodo.24711094): the pivot and hitting-set reduction, for four states.
* @retiredrats, [five-state search through ten taxa](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-five-state-finite) and the cluster recursion of the same author's finite-frontiers note. The published counts serve as the calibration below.
* @s-d-h, [PR 661](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661): the classification of the seven-character case on seven to ten taxa, also used as a check.
* @mettavector, desk note 19650: an independent count of the pivot orbits, used as a check. That note does not examine the search itself.

The program in Appendix A was written from the description of the reduction. It shares no code with the earlier solvers.

## Reduction

Taxa may be taken as leaves and displaying trees as binary. A binary tree displays a character exactly when no edge is crossed by two of its states. Let F be an incompatible family of at least eight characters that becomes compatible when any one of them is removed.

1. Let D in F have the fewest displaying trees and let T display F without D. Then T does not display D, and every other member is displayed by T and has at least as many displaying trees as D.
2. For each tree that displays D, some other member of F fails on it. So the other members hit every row, where a row is the set of eligible characters failing on one tree displaying D. Minimality of F says that each of them is the only one hitting some row. They form an inclusion-minimal hitting set of size at least seven. Conversely such a hitting set together with D is a minimal incompatible family.
3. It suffices to take one T for each tree shape, 18 at 11 taxa and 37 at 12, and one D for each orbit under the leaf automorphisms of T. Only inclusion-minimal rows matter. Columns with the same incidences may share one representative, since a minimal hitting set uses at most one of them.

The number of displaying trees depends only on the block sizes and is counted exactly by a recursion over clusters. The minimal rows are the complements of the maximal sets of eligible columns displayed together with D. They are computed for every cluster S from the maximal sets of its two parts, intersected with the columns crossed at most once by S. The final search branches on the unhit row with the fewest usable columns. It drops a column as soon as it would take the last private row from a chosen one, and stops when the unhit rows or the usable columns cannot supply the missing members.

## Counts

No case has a minimal hitting set of size seven or more. A cover decision counts as nontrivial when no tree displays D with all eligible columns and at least seven minimal rows and seven different columns remain.

### 12 taxa

There are 654,729,075 labelled binary trees and 2,079,475 partitions into at most five states. Each shape displays 3,447 partitions with two or more nonsingleton states. The run searched all 5,738,838 pivot orbits, made 5,643,242 nontrivial cover decisions and took 57 hours of processor time.

| Shape | Automorphisms | Pivot orbits searched | Nontrivial cover decisions | Search nodes | Most rows |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 8 | 379340 | 375248 | 30219032922 | 8431 |
| 1 | 16 | 246546 | 242965 | 16049332112 | 6500 |
| 2 | 8 | 458178 | 452805 | 26566641377 | 7328 |
| 3 | 8 | 458178 | 451954 | 23333999221 | 5892 |
| 4 | 16 | 230085 | 226407 | 10987721938 | 5840 |
| 5 | 32 | 150035 | 147432 | 6818006474 | 5892 |
| 6 | 32 | 150035 | 146833 | 6146273481 | 4920 |
| 7 | 32 | 150035 | 147306 | 6479005432 | 5514 |
| 8 | 32 | 150035 | 147759 | 7282124692 | 5556 |
| 9 | 128 | 40884 | 40110 | 2223872530 | 4785 |
| 10 | 16 | 233659 | 230168 | 8751655015 | 5497 |
| 11 | 16 | 278133 | 273178 | 10527272886 | 4940 |
| 12 | 16 | 278133 | 274177 | 11073248819 | 6407 |
| 13 | 32 | 139663 | 137923 | 6222538180 | 6470 |
| 14 | 8 | 458178 | 450265 | 11988723471 | 3266 |
| 15 | 32 | 139663 | 137450 | 5041582811 | 4819 |
| 16 | 32 | 150035 | 146670 | 3773231204 | 3224 |
| 17 | 64 | 91674 | 89899 | 2979671410 | 5368 |
| 18 | 64 | 91674 | 90105 | 3259932206 | 5964 |
| 19 | 128 | 49781 | 48693 | 1909725024 | 5096 |
| 20 | 32 | 150035 | 146672 | 3557093265 | 5328 |
| 21 | 64 | 91674 | 89582 | 2958574774 | 3424 |
| 22 | 256 | 25205 | 24523 | 876654537 | 2932 |
| 23 | 64 | 76835 | 75369 | 2457097991 | 6740 |
| 24 | 32 | 142127 | 139592 | 4028052338 | 4819 |
| 25 | 32 | 142127 | 139892 | 4334932285 | 7750 |
| 26 | 16 | 278133 | 272852 | 6490453943 | 5440 |
| 27 | 64 | 85288 | 83634 | 2587441483 | 3700 |
| 28 | 48 | 77973 | 76483 | 1484086988 | 1873 |
| 29 | 64 | 75958 | 74252 | 1473656878 | 2912 |
| 30 | 64 | 91674 | 89472 | 1985128196 | 3000 |
| 31 | 128 | 49781 | 48413 | 1112377638 | 3160 |
| 32 | 256 | 25385 | 24680 | 479360143 | 2084 |
| 33 | 128 | 47208 | 46190 | 1204636084 | 5280 |
| 34 | 512 | 15600 | 15245 | 447348544 | 5632 |
| 35 | 128 | 36752 | 36018 | 976348621 | 4740 |
| 36 | 3072 | 3139 | 3026 | 53973663 | 1624 |
| **All** | | **5738838** | **5643242** | **238140808576** | |

### 11 taxa

There are 34,459,425 labelled binary trees and 422,005 partitions into at most five states. Each shape displays 2,111 partitions with two or more nonsingleton states. The run searched all 708,643 pivot orbits, made 688,937 nontrivial cover decisions and took 1.7 hours of processor time.

| Shape | Automorphisms | Pivot orbits searched | Nontrivial cover decisions | Search nodes | Most rows |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 8 | 77289 | 75663 | 2901370430 | 2273 |
| 1 | 16 | 50555 | 49148 | 1632160452 | 1938 |
| 2 | 8 | 93540 | 91422 | 2697611568 | 1869 |
| 3 | 8 | 93540 | 91072 | 2277935443 | 1511 |
| 4 | 32 | 30970 | 29945 | 672355896 | 1645 |
| 5 | 32 | 30970 | 29912 | 646978618 | 1376 |
| 6 | 32 | 30970 | 30088 | 772496343 | 1634 |
| 7 | 128 | 8551 | 8254 | 236925640 | 1726 |
| 8 | 16 | 47882 | 46511 | 812729378 | 1268 |
| 9 | 16 | 57089 | 55489 | 1093025698 | 1220 |
| 10 | 32 | 28767 | 28095 | 656116934 | 1793 |
| 11 | 16 | 47257 | 45964 | 605079767 | 772 |
| 12 | 32 | 30970 | 29916 | 366299773 | 1274 |
| 13 | 64 | 19098 | 18455 | 320650244 | 1280 |
| 14 | 128 | 10480 | 10065 | 192480471 | 1178 |
| 15 | 64 | 15989 | 15418 | 239462309 | 1880 |
| 16 | 32 | 29335 | 28353 | 392657069 | 1200 |
| 17 | 256 | 5391 | 5167 | 55299501 | 736 |
| **All** | | **708643** | **688937** | **16571635534** | |

## Checks

* **Published counts.** Pivot orbits and nontrivial decisions equal the table of @retiredrats for all six shapes at nine taxa (11,744 and 10,994) and all eleven shapes at ten taxa (90,325 and 86,722).
* **Orbit counts.** Appendix B counts the orbits by Burnside averaging in Python, with its own tree generator and automorphism search. It agrees for each of the 18 shapes at 11 taxa and each of the 37 shapes at 12 taxa. @mettavector obtained the same totals by a third method.
* **Positive controls.** With the target lowered to seven characters, a variant that lists every solution gives exactly the six classes of PR 661 on seven taxa. On eight taxa every solution has seven distinct rows, so it repeats a row of a smaller one. On 12 taxa the program that made the run finds solutions for 38 pivots of shape 36 at the lowered target. A separate test of the three families it prints confirmed that the seven characters are incompatible and that any six of them are compatible.
* **Second cover search.** A search with another branching rule agreed on all 1,703 nontrivial decisions at seven and eight taxa with target seven, of which 109 are positive, on 2,810 sampled decisions at 11 taxa and on 4,995 at 12 taxa. The samples cover every shape.
* **Rows without the recursion.** Here every labelled tree that displays D is grown leaf by leaf and the minimal rows are read off the finished trees. The row sets are equal for all 1,813 pivot orbits at seven and eight taxa, for 939 at 11 taxa and for 361 at 12 taxa. The samples cover every shape.
* **Published programs.** The runs and the samples above used first versions of the programs. Appendices A and C are tidied versions. Appendix A gives the same orbit, decision and node counts on all six nine-taxon shapes, on shapes 14 and 17 at 11 taxa, and on part 17 of 40 of each shape at 12 taxa. Appendix C repeats the results at seven and eight taxa and agrees on another sample at 12 taxa, with 458 decisions and 213 row sets from all 37 shapes. It also reports wrong answers, missing rows and skipped crossing tests that were planted on purpose.

## Limits

* At 11 and 12 taxa only samples of the decisions and of the rows were checked a second way. The row samples contain only pivots displayed by at most 250,000 trees. At 12 taxa a time limit ended the decision sample early for 16 of the 37 shapes, so it leans towards the start of their case lists.
* There is no certificate to check. Confirming the result means running the search again.
* The programs were compiled with the clang that ships with Lean 4.33.1 on one Windows machine and have not been tried with another compiler.
* Families on 13 or more taxa are not covered, so this gives no upper bound for f(5).

## Appendix A. Search program

`search 12 5 8 s 40 i` treats part i, from 0 to 39, of shape s, from 0 to 36. `search 12 5 8 s 1 0` treats the shape in full. The controls use `search 9 5 8 s 1 0`, `search 7 5 7 s 1 0` and `search 12 5 7 36 1 0`.

```c
/* Exhaustive search for column-minimal incompatible families of at least K complete characters with at most R states on n taxa.
   usage: search n R K shape parts part     (shape -1 prints the number of tree shapes)
   build: cc -O3 -march=native -o search search.c     Prototypes are written out, so no system headers are needed. */
typedef unsigned long long u64; typedef unsigned short u16; typedef unsigned char u8; typedef __SIZE_TYPE__ size_t;
int printf(const char*,...); void*malloc(size_t); void*calloc(size_t,size_t); void*realloc(void*,size_t); void free(void*); int atoi(const char*);
int fflush(void*); void*memcpy(void*,const void*,size_t); void*memset(void*,int,size_t); int memcmp(const void*,const void*,size_t);
int strcmp(const char*,const char*); char*strcpy(char*,const char*); size_t strlen(const char*); void qsort(void*,size_t,size_t,int(*)(const void*,const void*));
#define MAXN 12
#define MAXC 4200            /* columns displayed by one tree: 2111 for n=11, 3447 for n=12 (R=5) */
#define MAXW 66              /* 64-bit words of a column mask */
static int n, R, K, need, FULL, ALL;      /* FULL: taxa 0..n-2 (clusters avoid the anchor n-1), ALL: every taxon */

/* ---- 1. unrooted binary trees up to relabelling: leaves 0..m-1, internal vertices m..2m-3 */
typedef struct { int m, adj[2*MAXN][3], deg[2*MAXN]; } Graph;
static Graph shape[64]; static int nshapes;
static void edge(Graph*g,int x,int y){ g->adj[x][g->deg[x]++]=y; g->adj[y][g->deg[y]++]=x; }
static void encode(const Graph*g,int v,int from,char*out){           /* AHU code of the branch at v seen from `from` */
  if(v<g->m){ strcpy(out,"o"); return; }
  char c[2][80]; int k=0;
  for(int i=0;i<3;i++) if(g->adj[v][i]!=from) encode(g,g->adj[v][i],v,c[k++]);
  int s=strcmp(c[0],c[1])>0; out[0]='('; strcpy(out+1,c[s]); strcpy(out+strlen(out),c[1-s]); strcpy(out+strlen(out),")"); }
static void canonical(const Graph*g,char*best){ best[0]=0;
  for(int l=0;l<g->m;l++){ char s[80]; encode(g,g->adj[l][0],l,s); if(!best[0]||strcmp(s,best)<0) strcpy(best,s); } }
static void make_shapes(void){ static Graph cur[64],next[64]; static char code[64][80]; int count=1;
  memset(cur,0,sizeof cur); cur[0].m=3; for(int i=0;i<3;i++) edge(&cur[0],i,3);
  for(int m=4;m<=n;m++){ int k=0;
    for(int t=0;t<count;t++){ Graph*o=&cur[t]; int V=2*o->m-2;
      for(int x=0;x<V;x++) for(int i=0;i<o->deg[x];i++){ int y=o->adj[x][i]; if(y<x) continue;   /* insert leaf m-1 on edge xy */
        Graph h; memset(&h,0,sizeof h); h.m=m; int w=2*m-3;
        #define UP(z) ((z)<o->m?(z):(z)+1)
        for(int p=0;p<V;p++) for(int j=0;j<o->deg[p];j++){ int q=o->adj[p][j]; if(q>p&&!(p==x&&q==y)) edge(&h,UP(p),UP(q)); }
        edge(&h,UP(x),w); edge(&h,UP(y),w); edge(&h,m-1,w);
        char s[80]; canonical(&h,s); int old=0; for(int j=0;j<k;j++) if(!strcmp(code[j],s)) old=1;
        if(!old){ strcpy(code[k],s); next[k++]=h; } } }
    count=k; memcpy(cur,next,sizeof cur); }
  nshapes=count; memcpy(shape,cur,sizeof shape); }

/* ---- 2. leaf automorphisms of the reference tree, by matching isomorphic branches */
static u8 (*autom)[MAXN]; static int nautom, capautom, image[MAXN];
static void match(const Graph*g,int (*todo)[4],int top){
  if(!top){ if(nautom==capautom){ capautom=capautom?2*capautom:64; autom=realloc(autom,capautom*sizeof*autom); }
    for(int i=0;i<n;i++) autom[nautom][i]=image[i]; nautom++; return; }
  int st[2*MAXN][4]; memcpy(st,todo,sizeof(int)*4*top); top--; int u=st[top][0],fu=st[top][1],v=st[top][2],fv=st[top][3];
  if((u<n)!=(v<n)) return;
  if(u<n){ image[u]=v; match(g,st,top); return; }
  char a[80],b[80]; encode(g,u,fu,a); encode(g,v,fv,b); if(strcmp(a,b)) return;
  int cu[2],cv[2],k=0; for(int i=0;i<3;i++) if(g->adj[u][i]!=fu) cu[k++]=g->adj[u][i];
  k=0; for(int i=0;i<3;i++) if(g->adj[v][i]!=fv) cv[k++]=g->adj[v][i];
  for(int z=0;z<2;z++){ for(int j=0;j<2;j++){ st[top+j][0]=cu[j]; st[top+j][1]=u; st[top+j][2]=cv[j^z]; st[top+j][3]=v; } match(g,st,top+2); } }
static void automorphisms(const Graph*g){ nautom=0; for(int v=0;v<n;v++){ image[0]=v; int st[1][4]={{g->adj[0][0],0,g->adj[v][0],v}}; match(g,st,1); } }

/* ---- 3. display test on the reference tree: hull[B] = internal edges of the subtree spanned by taxon set B */
static u16*hull; static int cluster[2*MAXN], ncluster;
static int clusters(const Graph*g,int v,int from){ int s=0; if(v<n) return 1<<v;
  for(int i=0;i<3;i++) if(g->adj[v][i]!=from) s|=clusters(g,g->adj[v][i],v); cluster[ncluster++]=s; return s; }
static void make_hulls(const Graph*g){ ncluster=0; clusters(g,g->adj[n-1][0],n-1); ncluster--;       /* last one is the anchor's own edge */
  for(int B=0;B<=ALL;B++){ hull[B]=0; for(int e=0;e<ncluster;e++) if((B&cluster[e])&&(B&~cluster[e])) hull[B]|=1<<e; } }
static int displayed(const int*b,int c){ int used=0; for(int i=0;i<c;i++){ if(used&hull[b[i]]) return 0; used|=hull[b[i]]; } return 1; }
static int crossing(const int*b,int c,int S){ int x=0; for(int i=0;i<c;i++) x+=(b[i]&S)&&(b[i]&~S); return x; }

/* ---- 4. number of binary trees displaying a partition; depends only on the block sizes */
static double memo[8000], *ways;
static double displays(const int*b,int c,const int*size){ int s[5]; for(int i=0;i<5;i++) s[i]=size[i];
  for(int i=0;i<5;i++) for(int j=i+1;j<5;j++) if(s[j]>s[i]){ int t=s[i]; s[i]=s[j]; s[j]=t; }
  int key=s[0]; for(int i=1;i<4;i++) key=6*key+(s[i]>5?5:s[i]); if(memo[key]>=0) return memo[key];
  for(int S=1;S<=FULL;S++){ if(!(S&(S-1))){ ways[S]=1; continue; } double w=0; int lo=S&-S, rest=S^lo;
    if(S==FULL||crossing(b,c,S)<=1) for(int A=rest;A;){ A=(A-1)&rest; w+=ways[A|lo]*ways[S^(A|lo)]; } ways[S]=w; }
  return memo[key]=ways[FULL]; }

/* ---- 5. is there an inclusion-minimal hitting set of size >= need?  col[c] = rows hit by column c */
static int RW, ncol, chosen[64]; static u64*col; static long long nodes;
static int cover(int k,const u64*unhit,const u64*once,u64*avail,int aw){ nodes++;
  int left=0; for(int w=0;w<RW;w++) left+=__builtin_popcountll(unhit[w]);
  if(!left) return k>=need;
  if(k+left<need) return 0;                                          /* each further column needs its own unhit row */
  u64 live[MAXW]; int list[MAXC], nl=0;                              /* live: hits an unhit row, leaves every chosen column a private row */
  for(int w=0;w<aw;w++){ live[w]=0; for(u64 b=avail[w];b;b&=b-1){ int c=64*w+__builtin_ctzll(b); const u64*x=col+(size_t)c*RW; int ok=0;
      for(int i=0;i<RW&&!ok;i++) ok=(x[i]&unhit[i])!=0;
      for(int s=0;s<k&&ok;s++){ const u64*y=col+(size_t)chosen[s]*RW; ok=0; for(int i=0;i<RW&&!ok;i++) ok=(once[i]&y[i]&~x[i])!=0; }
      if(ok){ live[w]|=1ull<<(c&63); list[nl++]=c; } } }
  if(k+nl<need) return 0;
  int best=1<<30, pivot=-1;                                          /* unhit row with fewest live columns */
  for(int w=0;w<RW&&best>1;w++) for(u64 b=unhit[w];b&&best>1;b&=b-1){ int q=64*w+__builtin_ctzll(b), c=0;
      for(int j=0;j<nl&&c<best;j++) c+=(col[(size_t)list[j]*RW+(q>>6)]>>(q&63))&1;
      if(!c) return 0; if(c<best){ best=c; pivot=q; } }
  int branch[MAXC], nb=0; for(int j=0;j<nl;j++) if((col[(size_t)list[j]*RW+(pivot>>6)]>>(pivot&63))&1) branch[nb++]=list[j];
  u64 u2[RW], o2[RW];
  for(int j=0;j<nb;j++){ int c=branch[j]; const u64*x=col+(size_t)c*RW; live[c>>6]&=~(1ull<<(c&63));      /* later siblings exclude c */
    for(int i=0;i<RW;i++){ u2[i]=unhit[i]&~x[i]; o2[i]=(unhit[i]&x[i])|(once[i]&~x[i]); }
    chosen[k]=c; if(cover(k+1,u2,o2,live,aw)) return 1; }
  return 0; }

/* ---- 6. main loop */
static int blk[MAXC][5], nblk[MAXC], nc; static double sup[MAXC]; static u64 (*compat)[MAXW];   /* compat[S]: columns crossed at most once by S */
static int bysupport(const void*a,const void*b){ double x=sup[*(const int*)a],y=sup[*(const int*)b]; return x<y?1:x>y?-1:*(const int*)a-*(const int*)b; }
static int W; static int subset(const u64*a,const u64*b){ for(int i=0;i<W;i++) if(a[i]&~b[i]) return 0; return 1; }
static u64*pool; static size_t used, cap; static int *start, *len;
/* Maximal column sets jointly displayed by a rooted tree on S all of whose clusters respect the pivot, for every S. */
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
#ifdef CHECKS
#include "checks.h"          /* Appendix C */
#else
#define check_rows(...)
#define check_cover(...)
#define check_report()
#endif
int main(int argc,char**argv){ n=atoi(argv[1]); R=atoi(argv[2]); K=atoi(argv[3]); int sh=atoi(argv[4]), parts=atoi(argv[5]), part=atoi(argv[6]);
  need=K-1; FULL=(1<<(n-1))-1; ALL=(1<<n)-1; make_shapes(); if(sh<0){ printf("%d\n",nshapes); return 0; }
  hull=malloc(sizeof(u16)<<n); ways=malloc(sizeof(double)<<n); for(int i=0;i<8000;i++) memo[i]=-1;
  Graph*g=&shape[sh]; automorphisms(g); make_hulls(g);
  int codes=1; for(int i=1;i<n;i++) codes*=R; u8*seen=calloc(codes/8+1,1);
  compat=calloc(FULL+1,sizeof*compat); start=malloc(sizeof(int)*(FULL+1)); len=malloc(sizeof(int)*(FULL+1)); cap=1<<22; pool=malloc(cap*8);
  long long total=0, orbits=0, mine=0, covers=0, hits=0; int maxrows=0;
  for(int pass=0;pass<2;pass++){ int s[MAXN], top[MAXN]; for(int i=0;i<n;i++) s[i]=top[i]=0;          /* restricted growth strings */
    for(;;){ int b[5]={0,0,0,0,0}, size[5], e[5]={0,0,0,0,0}, c=0, code=0;
      for(int i=0;i<n;i++){ b[s[i]]|=1<<i; if(i) code=code*R+s[i]; }
      for(int i=0;i<5;i++){ size[i]=__builtin_popcount(b[i]); if(size[i]>1) e[c++]=b[i]; }
      int shown=displayed(e,c);
      if(pass==0){ total++; if(shown&&c>=2){ if(nc==MAXC) return 1; memcpy(blk[nc],e,sizeof e); nblk[nc]=c; sup[nc++]=displays(e,c,size); } }
      else if(!shown&&!(seen[code>>3]>>(code&7)&1)){
        for(int a=0;a<nautom;a++){ int t[MAXN], name[5]={-1,-1,-1,-1,-1}, k=0, cd=0; for(int i=0;i<n;i++) t[autom[a][i]]=s[i];
          for(int i=0;i<n;i++){ if(name[t[i]]<0) name[t[i]]=k++; if(i) cd=cd*R+name[t[i]]; } seen[cd>>3]|=1<<(cd&7); }
        if(orbits++%parts==part){ mine++; double d=displays(e,c,size); int m=0; while(m<nc&&sup[m]>=d) m++;           /* eligible columns are a prefix */
          if(m>=need){ W=(m+63)/64; recursion(e,c,m); int nr=len[FULL]; const u64*M=pool+start[FULL]; u64 last=(m&63)?(1ull<<(m&63))-1:~0ull;
            check_rows(e,c,m,d,nr,M,last);
            int dead=nr==0; for(int i=0;i<nr&&!dead;i++){ dead=1; for(int w=0;w<W;w++) if(M[(size_t)i*W+w]!=(w==W-1?last:~0ull)) dead=0; }   /* some tree displays all */
            if(!dead&&nr>=need){ RW=(nr+63)/64; if(nr>maxrows) maxrows=nr; col=calloc((size_t)m*RW,8);
              for(int i=0;i<nr;i++) for(int w=0;w<W;w++) for(u64 z=~M[(size_t)i*W+w]&(w==W-1?last:~0ull);z;z&=z-1) col[(size_t)(64*w+__builtin_ctzll(z))*RW+(i>>6)]|=1ull<<(i&63);
              static int table[16384], keep[MAXC]; memset(table,-1,sizeof table); ncol=0;                             /* one column per incidence pattern */
              for(int j=0;j<m;j++){ u64 h=0, any=0; for(int i=0;i<RW;i++){ u64 v=col[(size_t)j*RW+i]; h=(h^v)*0x9E3779B97F4A7C15ull; h^=h>>29; any|=v; } if(!any) continue;
                int q=h&16383, dup=0; for(;table[q]>=0;q=(q+1)&16383) if(!memcmp(col+(size_t)table[q]*RW,col+(size_t)j*RW,RW*8)){ dup=1; break; } if(dup) continue;
                table[q]=ncol; if(ncol!=j) memcpy(col+(size_t)ncol*RW,col+(size_t)j*RW,RW*8); keep[ncol++]=j; }
              if(ncol>=need){ covers++; int aw=(ncol+63)/64; u64 unhit[RW], once[RW], av[MAXW]; for(int i=0;i<RW;i++){ unhit[i]=~0ull; once[i]=0; } if(nr&63) unhit[RW-1]=(1ull<<(nr&63))-1;
                for(int w=0;w<aw;w++) av[w]=~0ull; if(ncol&63) av[aw-1]=(1ull<<(ncol&63))-1;
                int found=cover(0,unhit,once,av,aw); check_cover(nr,found);
                if(found&&++hits<=3){ printf("FOUND pivot"); for(int i=0;i<c;i++) printf(" %d",e[i]); for(int j=0;j<need;j++){ printf(" |"); for(int i=0;i<5;i++) if(blk[keep[chosen[j]]][i]) printf(" %d",blk[keep[chosen[j]]][i]); } printf("\n"); } }
              free(col); } } } }
      int i=n-1; while(i>0&&(s[i]==top[i-1]+1||s[i]==R-1)) i--; if(!i) break;
      s[i]++; top[i]=s[i]>top[i-1]?s[i]:top[i-1]; for(int j=i+1;j<n;j++){ s[j]=0; top[j]=top[j-1]; } }
    if(!pass){ static int o[MAXC], tb[MAXC][5], tn[MAXC]; static double ts[MAXC]; for(int i=0;i<nc;i++) o[i]=i; qsort(o,nc,sizeof(int),bysupport);
      for(int i=0;i<nc;i++){ memcpy(tb[i],blk[o[i]],sizeof tb[i]); tn[i]=nblk[o[i]]; ts[i]=sup[o[i]]; } memcpy(blk,tb,sizeof blk); memcpy(nblk,tn,sizeof nblk); memcpy(sup,ts,sizeof sup);
      for(int S=1;S<=FULL;S++) for(int j=0;j<nc;j++) if(crossing(blk[j],nblk[j],S)<=1) compat[S][j>>6]|=1ull<<(j&63); } }
  check_report();
  printf("shape %d of %d: automorphisms %d columns %d partitions %lld orbits %lld searched %lld covers %lld hits %lld nodes %lld maxrows %d\n",sh,nshapes,nautom,nc,total,orbits,mine,covers,hits,nodes,maxrows); return 0; }
```

## Appendix B. Independent orbit count

`python3 burnside.py 12 5`

```python
# Independent count of pivot orbits: Burnside for all partitions into <= r blocks, minus orbits of displayed ones (listed directly).
import sys, itertools
from math import factorial
n, r = int(sys.argv[1]), int(sys.argv[2])
def shapes(n):
    # tree = frozenset of edges on ints, leaves 0..m-1 given by dict leaf->neighbour ; built by inserting leaves, deduplicated by a canonical form
    def canon(adj, m):
        def enc(v, p):
            ch = sorted(enc(w, v) for w in adj[v] if w != p)
            return 'o' if not ch else '(' + ''.join(ch) + ')'
        return min(enc(adj[('L', l)][0], ('L', l)) for l in range(m))
    c = ('I', 0); cur = [{('L', 0): [c], ('L', 1): [c], ('L', 2): [c], c: [('L', 0), ('L', 1), ('L', 2)]}]
    for m in range(3, n):
        seen = {}
        for adj in cur:
            for a in adj:
                for b in adj[a]:
                    if str(a) < str(b):
                        new = {k: list(v) for k, v in adj.items()}; w = ('I', m - 2); l = ('L', m)
                        new[a][new[a].index(b)] = w; new[b][new[b].index(a)] = w; new[w] = [a, b, l]; new[l] = [w]
                        seen.setdefault(canon(new, m + 1), new)
        cur = [seen[k] for k in sorted(seen)]
    return cur
def dist(adj):
    D = []
    for l in range(n):
        d = {('L', l): 0}; st = [('L', l)]
        for v in st:
            for w in adj[v]:
                if w not in d: d[w] = d[v] + 1; st.append(w)
        D.append([d[('L', j)] for j in range(n)])
    return D
def autos(D):
    out = []; prof = [sorted(row) for row in D]
    def go(i, p):
        if i == n: out.append(tuple(p)); return
        for v in range(n):
            if v not in p and prof[v] == prof[i] and all(D[v][p[j]] == D[i][j] for j in range(i)): go(i + 1, p + [v])
    go(0, []); return out
def clusters(adj):
    cl = []
    def f(v, p):
        s = frozenset([v[1]]) if v[0] == 'L' else frozenset().union(*[f(w, v) for w in adj[v] if w != p])
        cl.append(s); return s
    f(adj[('L', n - 1)][0], ('L', n - 1)); return cl
def displayed(cl):
    parts = set()
    for k in range(r):
        for cut in itertools.combinations(cl, k):
            key = {}
            for x in range(n): key.setdefault(tuple(x in c for c in cut), []).append(x)
            parts.add(frozenset(frozenset(b) for b in key.values()))
    return parts
def iterate(h, L, s):
    for _ in range(L): s = h[s]
    return s
H = [(h, [sum(1 for s in range(r) if iterate(h, L, s) == s) for L in range(n + 1)]) for h in itertools.permutations(range(r))]
tot = 0; res = []
for adj in shapes(n):
    A = autos(dist(adj)); allo = 0; cache = {}
    for g in A:
        cyc = []; seen = set()
        for x in range(n):
            if x not in seen:
                L = 0; y = x
                while y not in seen: seen.add(y); y = g[y]; L += 1
                cyc.append(L)
        cyc = tuple(sorted(cyc))
        if cyc not in cache:
            s = 0
            for h, fx in H:
                q = 1
                for L in cyc: q *= fx[L]
                s += q
            assert s % factorial(r) == 0; cache[cyc] = s // factorial(r)
        allo += cache[cyc]
    assert allo % len(A) == 0; allo //= len(A)
    parts = displayed(clusters(adj)); left = set(parts); do = 0
    while left:
        p = next(iter(left)); do += 1
        for g in A: left.discard(frozenset(frozenset(g[x] for x in b) for b in p))
    res.append((allo - do, len(A), len(parts))); tot += allo - do
ndf = 1
for j in range(3, 2 * n - 4, 2): ndf *= j
assert sum(factorial(n) // a for _, a, _ in res) == ndf
print('n', n, 'shapes', len(res), 'labelled trees', ndf, 'orbits total', tot); print(sorted(res))
```

## Appendix C. Cross-checks

Save this as `checks.h` beside `search.c` and compile with `-DCHECKS`. The program then repeats every cover decision with the second search and rebuilds the rows of every pivot displayed by at most `ROWLIMIT` trees.

```c
/* checks.h: two cross-checks for search.c, compiled in with -DCHECKS.
   1. Every cover decision is repeated by a second search with another branching rule.
   2. For pivots displayed by at most ROWLIMIT trees, the rows are rebuilt from the full list of those trees and compared exactly. */
#ifndef ROWLIMIT
#define ROWLIMIT 250000
#endif
static long long c_same, c_yes, c_differ, c_open, r_same, r_differ, r_trees, r_rows;

/* 1. Murakami-Uno style. Rows are taken in a fixed order, the reverse of the main program's. crit holds, for each chosen column, the rows
   that it alone hits. A column is added only if every chosen one keeps such a row before the current row, so each minimal hitting set is
   reached exactly once and siblings need not be excluded. */
static int cw; static u64 *bycol, *byrow; static long long steps;
static int lowest(const u64*a){ for(int i=0;i<RW;i++) if(a[i]) return 64*i+__builtin_ctzll(a[i]); return -1; }
static int again(int k,const u64*unhit,const u64*crit){
  if(++steps>400000000) return -1;                                   /* give up, counted as undecided */
  int row=lowest(unhit), left=0, nlive=0; if(row<0) return k>=need;
  for(int i=0;i<RW;i++) left+=__builtin_popcountll(unhit[i]);
  if(k+left<need) return 0;
  u64 live[MAXW]; memset(live,0,sizeof live);
  for(int c=0;c<ncol;c++){ const u64*x=bycol+(size_t)c*RW; int ok=0; for(int i=0;i<RW&&!ok;i++) ok=(x[i]&unhit[i])!=0;
    for(int s=0;s<k&&ok;s++){ ok=0; for(int i=0;i<RW&&!ok;i++) ok=(crit[s*RW+i]&~x[i])!=0; }
    if(ok){ live[c>>6]|=1ull<<(c&63); nlive++; } }
  if(k+nlive<need) return 0;
  for(int i=0;i<RW;i++) for(u64 b=unhit[i];b;b&=b-1){ const u64*y=byrow+(size_t)(64*i+__builtin_ctzll(b))*cw; int ok=0;
    for(int w=0;w<cw&&!ok;w++) ok=(y[w]&live[w])!=0; if(!ok) return 0; }
  u64 next[(k+1)*RW], rest[RW];
  for(int w=0;w<cw;w++) for(u64 b=byrow[(size_t)row*cw+w]&live[w];b;b&=b-1){ const u64*x=bycol+(size_t)(64*w+__builtin_ctzll(b))*RW; int ok=1;
    for(int s=0;s<k&&ok;s++){ for(int i=0;i<RW;i++) next[s*RW+i]=crit[s*RW+i]&~x[i]; int f=lowest(next+s*RW); ok=f>=0&&f<row; }
    if(!ok) continue;
    for(int i=0;i<RW;i++){ next[k*RW+i]=unhit[i]&x[i]; rest[i]=unhit[i]&~x[i]; }
    int r=again(k+1,rest,next); if(r) return r; }
  return 0; }
static void check_cover(int nr,int found){ u64 all[RW]; cw=(ncol+63)/64; bycol=calloc((size_t)ncol*RW,8); byrow=calloc((size_t)nr*cw,8);
  for(int c=0;c<ncol;c++) for(int i=0;i<nr;i++) if(col[(size_t)c*RW+(i>>6)]>>(i&63)&1){ int q=nr-1-i;
    bycol[(size_t)c*RW+(q>>6)]|=1ull<<(q&63); byrow[(size_t)q*cw+(c>>6)]|=1ull<<(c&63); }
  for(int i=0;i<RW;i++) all[i]=~0ull;
  if(nr&63) all[RW-1]=(1ull<<(nr&63))-1;
  steps=0; int r=again(0,all,0);
  if(r<0) c_open++; else if(r==found){ c_same++; c_yes+=r; } else { c_differ++; printf("COVER DIFFERS\n"); }
  free(bycol); free(byrow); }

/* 2. Grow every labelled tree that displays the pivot, one leaf at a time, as its list of splits (the side without leaf 0). A row is the
   set of eligible columns that the finished tree fails to display. */
#define SLOTS (1<<22)
static const int*pivot_blocks; static int npivot, eligible; static u64*list; static long long nlist, caplist, trees, *slot;
static void record(const int*split,int m){ u64 r[MAXW], h=0; memset(r,0,sizeof r); trees++;
  for(int j=0;j<eligible;j++) for(int q=0;q<m;q++) if(crossing(blk[j],nblk[j],split[q])>1){ r[j>>6]|=1ull<<(j&63); break; }
  for(int w=0;w<W;w++){ h=(h^r[w])*0x9E3779B97F4A7C15ull; h^=h>>29; }
  int q=h&(SLOTS-1); for(;slot[q];q=(q+1)&(SLOTS-1)) if(!memcmp(list+(size_t)(slot[q]-1)*W,r,W*8)) return;
  if(nlist==caplist){ caplist*=2; list=realloc(list,caplist*W*8); }
  memcpy(list+(size_t)nlist*W,r,W*8); slot[q]=++nlist; }
static void grow(const int*split,int m,int x){ if(x==n){ record(split,m); return; }
  int part[5]; for(int i=0;i<npivot;i++) part[i]=pivot_blocks[i]&((2<<x)-1);
  for(int e=0;e<m;e++){ int s[2*MAXN], k=0, S=split[e], ok=1;        /* put leaf x on the edge with split S */
    for(int i=0;i<m;i++) s[k++]=(split[i]&S)==S?split[i]|1<<x:split[i];
    s[k++]=S; s[k++]=1<<x;
    for(int i=0;i<k&&ok;i++) ok=crossing(part,npivot,s[i])<=1;
    if(ok) grow(s,k,x+1); } }
static void check_rows(const int*e,int c,int m,double d,int nr,const u64*M,u64 last){ if(d>ROWLIMIT) return;
  int star[3]={2,4,6}, minimal=0; pivot_blocks=e; npivot=c; eligible=m; nlist=trees=0; caplist=4096;
  list=malloc(caplist*W*8); slot=calloc(SLOTS,8); grow(star,3,3); int same=trees==d;
  for(long long i=0;i<nlist;i++){ const u64*r=list+(size_t)i*W; int ok=1, hit=0;
    for(long long j=0;j<nlist&&ok;j++) ok=j==i||!subset(list+(size_t)j*W,r);
    if(!ok) continue;
    minimal++;
    for(int q=0;q<nr&&!hit;q++){ hit=1; for(int w=0;w<W&&hit;w++) hit=r[w]==(~M[(size_t)q*W+w]&(w==W-1?last:~0ull)); }
    same&=hit; }
  if(same&&minimal==nr) r_same++; else { r_differ++; printf("ROWS DIFFER\n"); }
  r_trees+=trees; r_rows+=minimal; free(list); free(slot); }
static void check_report(void){ printf("cover decisions: same %lld (positive %lld) different %lld undecided %lld; row sets: same %lld different %lld from %lld trees, %lld rows\n",
  c_same,c_yes,c_differ,c_open,r_same,r_differ,r_trees,r_rows); }
```

Prepared by Claude Code (model claude-opus-5-6) for @greenpendulum.
