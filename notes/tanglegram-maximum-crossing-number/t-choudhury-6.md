# Upper bound of 130 for tanglegrams on 25 leaves

The maximum γ(25) of the minimum tanglegram crossing number is at most **130**, improving the 132 in [#307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307). Combining this upper bound with darbybailey’s 126-crossing lower witness in [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) gives **[126,130]**. No new lower witness or exact maximum is claimed. These prior PRs are credited as contributions, not reported as maintainer acceptance.

This applies the coupled common-cherry and projected-colour bounds of [#308](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/308) to 25 leaves. It builds on the signed-column work in [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307), TheBeems’ child occupancy method [#233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233), and ajghergich’s free projected profiles and integer-shift dominance [#305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305).

## Proof

Give every vertex a child order and put each unordered pair of matched labels in the matrix entry indexed by its two lowest common ancestors, with sign +1 for agreeing orders and −1 for disagreeing orders. Vertex flips change the corresponding row or column sign. If A is maximum signed agreement, the minimum crossing count at 25 leaves is (300−A)/2. In particular A is even, and a crossing count at least 131 would require A≤38.

We first price a single direction. At every right cherry its right sign independently contributes one to maximum agreement, including shared cherries. At each noncherry right split with child sizes a,b, colour the child leaf sets red and blue and transfer the colours to the left by the matching. If the right child subtrees contain c,d shared cherries and i,j left-exclusive cherry pairs respectively, the available unpaired leaves are a−2(c+i), b−2(d+j). The number z of left-exclusive cherry pairs crossing the split satisfies z≤min(a−2(c+i),b−2(d+j)). Each such pair is a one-coefficient left row that can be optimised independently at this column only. Right leaves permit the state (shared,exclusive)=(0,0), and right cherries permit (0,0) or (1,0) at cost one. At a noncherry split the combined state is (c+d,i+j+z).

Contract all left cherries and discard the uncoloured parts, suppressing unary vertices. The active leaf vectors are R, RR, B, BB, RB, in counts (a−2(c+i)−z,c+i,b−2(d+j)−z,d+j,z). The left cherry signs handled separately contribute z. At each other left split the right-column coefficient is the determinant of child colour-count vectors. Enumerate all binary trees on the given multiset of vectors, relaxing the actual left shape. Every actual projected tree remains allowed.

For each generated coefficient-magnitude list v, define F_v(t)=E|t+Σ ε_k v_k| with independent uniform signs ε_k. Only integer shifts matter. A list may be replaced by a pointwise smaller or equal F at every integer shift in the same multiset state, since outside signs supply an integer shift and ancestor determinants depend only on the fixed colour totals. The curves are even. When the dominating list has total magnitude no larger than the omitted one, compare through its total magnitude; above that, the dominating curve equals t and Jensen bounds the other curve below by t. The split cost is z plus the smallest F_v(0) among the remaining lists. This is a lower bound on the appropriate directional term; choose independent noncherry left signs, then optimise right signs and the left-exclusive cherry signs. The summed, dynamically minimised split costs lower-bound A. Both orientations must pass with the same shared count and each other's total cherry count.

To generate the complete candidate set, enumerate every unordered binary shape by its child sizes and pair of child shapes. A weaker unweighted additive column bound is w(a+b−gcd(a,b)), with w(k)=E|Σ₁ᵏ ε_i|, by the telescoping determinant-gcd bound. The weighted-cherry bound used as a precheck is z+d0·w(ceil((a+b−gcd(a,b)−z)/d0)), with d0 a factor two for each child consisting entirely of shared pairs. The script verifies exactly that this weighted cost is at least the unweighted cost and that each exact profile fee evaluated is at least the weighted precheck. As a safe subtree generation prune, precompute the minimum unweighted score for each subtree size and the least possible unweighted contribution from outside that size across all ancestral extensions to a 25-leaf shape. The actual cost outside a subtree is at least this latter bound. Because all profile costs are at least their unweighted costs, excluding any subtree or partial state already over cutoff cannot remove a counterexample. No matching, topology, or degree distribution is sampled.

Of 19,680,277 ordinary shapes, 2,693,194 pass the unweighted cutoff 38. The integrated free-profile run retains 5,644,645 directional shape-state entries through score 38. Group by ordinary cherry count, shared count and the opposite exclusive count: the two directional tests have zero compatible unordered shape pairs in every shared-count bucket. A second replay retained scores through 39, merged identical subtree score tables with exact shape multiplicities, used whole-cherry counts instead of exclusive counts, and evaluated Rademacher moments directly. It reproduced the shape/state counts and zero pairs. The weakest max-of-directions lower bound on the whole unweighted candidate space is **1274707/32768**, in the class of two seven-cherry shapes with no shared cherry. Its margin above 38 is **29523/32768**. Consequently A>38, hence A≥40 by parity, proving the bound of 130.

## Replay

From the repository root, use the block below with Node.js. It needs no packages or network. It reconstructs the full cutoff-38 computation and replays the 25-leaf lower-witness positive control. That control builds the LCA matrix directly from [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256)'s labelled matching, tests 8,388,608 Gray-code left sign assignments with optimal right signs, verifies A=48 (126 crossings), and verifies that both new directional bounds (2635/64) are below 48. An earlier weaker threshold (A≤36) produced seven packing candidates; direct standalone profile checks excluded all seven, with the same weakest bound 1274707/32768. The stronger integrated computation below avoids materialising the large weaker packing relation at threshold 38.

The finite arithmetic uses exact scaled integers throughout: sign distributions are at most 2^24, shapes and counts are exact, and no coefficient, count or bound exceeds the exact integer range of the representation. This is an add-only note for human review, not a hosted Python certificate or a claim that any official 10-minute sandbox ran it.

```sh
node - notes/tanglegram-maximum-crossing-number/t-choudhury-6.md <<'JS'
const note = require("node:fs").readFileSync(process.argv[2], "utf8");
const f = String.fromCharCode(96).repeat(3);
const marker = "<!-- replay: n25 -->\n" + f + "javascript\n";
const start = note.indexOf(marker);
if(start<0)throw Error("Missing embedded replay");
const end = note.indexOf("\n"+f,start+marker.length);
if(end<0)throw Error("Unclosed replay block");
new Function(note.slice(start+marker.length,end))();
JS
```

<!-- replay: n25 -->
```javascript

function makeFees(cap){

const D=2**24, gcd=(a,b)=>b?gcd(b,a%b):a;
const C=cap*D, inf=Infinity;
const allCurves=new Map();let checks=0,generated=0;
function curve(s){
 if (allCurves.has(s))return allCurves.get(s);
 const terms=s?s.split(",").map(Number):[], mass=terms.reduce((a,b)=>a+b,0);
 let ct=new Int32Array(2*mass+1),base=0;ct[mass]=1;
 for(const k of terms){
   const out=new Int32Array(2*mass+1);
   for(let i=mass-base;i<=mass+base;i++)if(ct[i]){out[i-k]+=ct[i];out[i+k]+=ct[i];}
   ct=out;base+=k;
 }
 const normal=2**(24-terms.length), sum=2**terms.length;
 let value=0,below=0;
 for(let i=0;i<ct.length;i++){value+=Math.abs(i-mass)*ct[i];if(i<=mass)below+=ct[i];}
 const out=new Float64Array(mass+1);out[0]=value*normal;
 for(let t=0;t<mass;t++){value+=2*below-sum;out[t+1]=value*normal;below+=ct[mass+t+1];}
 allCurves.set(s,out);return out;
}
function cheaper(x,y){
 if(x.length>y.length)return false;
 for(let i=0;i<x.length;i++)if(x[i]>y[i])return false;
 return true;
}
function retain(set){
 const rows=[...set].map(s=>[s,curve(s)]).sort((a,b)=>a[1].length-b[1].length||a[1][0]-b[1][0]||a[0].localeCompare(b[0]));
 const out=[];
 for(const r of rows){
   if(!out.some(q=>cheaper(q[1],r[1]))){out.push(r);}
 }
 return out.map(r=>r[0]);
}
const joinMemo=new Map();
function join(x,y,d){
 let k=(x<y?x+"|"+y:y+"|"+x)+":"+d;
 if(joinMemo.has(k))return joinMemo.get(k);
 const vals = [...(x?x.split(",").map(Number):[]),...(y?y.split(",").map(Number):[])];
 if(d)vals.push(d);
 const s=vals.sort((a,b)=>b-a).join(",");
 if(joinMemo.size<500000)joinMemo.set(k,s);
 return s;
}
const fp=new Map(), pow=[1,25,625,15625,390625];
const ak=t=>t[0]+25*t[1]+625*t[2]+15625*t[3]+390625*t[4];
function free(t){
 const code=ak(t);
 if(fp.has(code))return fp.get(code);
 const [A,I,B,J,Z]=t,R=A+2*I+Z,S=B+2*J+Z, v=A+I+B+J+Z;
 if(!R||!S||v<=1){fp.set(code,[""]);return [""];}
 const out=new Set();let cross=0;
 for(let a=0;a<=A;a++)for(let i=0;i<=I;i++)for(let b=0;b<=B;b++)for(let j=0;j<=J;j++)for(let z=0;z<=Z;z++){
   const wa=a+25*i+625*b+15625*j+390625*z;
   if(wa===0||wa*2>code)continue;
   const r=a+2*i+z,s=b+2*j+z,det=Math.abs(r*S-s*R);
   for(const x of free([a,i,b,j,z]))for(const y of free([A-a,I-i,B-b,J-j,Z-z])){
    cross++;out.add(join(x,y,det));
   }
 }
 generated+=cross;checks++;
 if(checks>140000||generated>6e6)throw new Error(JSON.stringify({checks,generated,profiles:fp.size,curve:allCurves.size,code,t}));
 const keep=retain(out);fp.set(code,keep);
 return keep;
}
const memo=new Map(),base=new Map();
function fee(a,b,i,j,z){const t=[a-2*i-z,i,b-2*j-z,j,z],k=ak(t);
 if(memo.has(k))return memo.get(k);
 const v=z*D+Math.min(...free(t).map(x=>curve(x)[0]));memo.set(k,v);return v;
}
function rho(a,b,ca,cb,z){
 const d=(a===2*ca?2:1)*(b===2*cb?2:1), k=Math.ceil((a+b-gcd(a,b)-z)/d);
 return z*D+d*curve(Array(k).fill(1).join(","))[0];
}
return {D,C,curve,free,fee,rho,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function solve(N,cap,oracle,progress){

const gcd=(a,b)=>b?gcd(b,a%b):a;
const D=2**N,S=Math.floor(N/2)+1,INF=1e30,C=cap*D;
const W=[0]; let dis=[1];
for(let k=1;k<=N;k++){
 const dst=new Float64Array(k+1);
 for(let i=0;i<k;i++){dst[i]+=dis[i];dst[i+1]+=dis[i]}
 dis=dst;W.push(dst.reduce((s,c,i)=>s+c*Math.abs(2*i-k),0)*2**(N-k));
}
const M=Array(N+1).fill(INF),O=Array(N+1).fill(INF);
M[1]=0;O[N]=0;
for(let n=2;n<=N;n++)for(let a=1;a*2<=n;a++)M[n]=Math.min(M[n],M[a]+M[n-a]+W[n-gcd(a,n-a)]);
for(let n=N;n>=2;n--)for(let a=1;a*2<=n;a++){const b=n-a,w=W[n-gcd(a,b)];O[a]=Math.min(O[a],O[n]+M[b]+w);O[b]=Math.min(O[b],O[n]+M[a]+w);}
const data=[[],[{s:0,k:0,t:[0,0,0]}],[{s:D,k:1,t:[0,0,D,1,0,D]}]];
const buf=new Float64Array(S*S); let pairs=0,join=0; const stat=[];
const group=Array.from({length:S},()=>new Int32Array(S*S)),minimum=Array.from({length:S},()=>new Float64Array(S*S).fill(INF));
for(let n=3;n<=N;n++){
 const lim=C-O[n], cur=[]; let raw=0,live=0,ns=0;
 for(let a=1;a*2<=n;a++){
  const b=n-a, c=n-gcd(a,b), w=W[c],A=data[a],B=data[b],kmax=Math.floor(n/2);
  const Tcost=new Float64Array(S*S*S).fill(-1);
  const per=Array.from({length:5},(_,d)=>Array.from({length:kmax+1},(_,z)=>d?z*D+d*W[Math.ceil((c-z)/d)]:0));
  for(let ca=0;ca<=Math.floor(a/2);ca++)for(let cb=0;cb<=Math.floor(b/2);cb++){
   const l=a-2*ca,r=b-2*cb,d=(l===0?2:1)*(r===0?2:1);
   for(let z=0;z<=Math.min(l,r);z++)if(per[d][z]<w)throw Error("screen invalid");
  }
  for(let x=0;x<A.length;x++){
   const u=A[x], y0=a===b?x:0;if(y0===B.length||u.s+B[y0].s+w>lim)continue;
   for(let y=y0;y<B.length;y++){
    const v=B[y],s=u.s+v.s+w;if(s>lim)break;raw++;
    pairs++;buf.fill(INF);
    const u0=u.t,v0=v.t;
    for(let p=0;p<u0.length;p+=3){
     const ca=u0[p],i=u0[p+1],wa=u0[p+2],l=a-2*ca;
     for(let q=0;q<v0.length;q+=3){
      const cb=v0[q],j=v0[q+1],wb=v0[q+2],r=b-2*cb,sum=wa+wb,d=(l===0?2:1)*(r===0?2:1);
      if(sum+w>lim)continue;
      const zmax=Math.min(l-2*i,r-2*j), k=(ca+cb)*S+i+j, cost=per[d];
      for(let z=0;z<=zmax;z++){
       const cheap=cost[z],cut=Math.min(buf[k+z],lim);if(sum+cheap>cut)continue;
       const key=( (ca+i)*S+cb+j )*S+z;
       let pp=Tcost[key];if(pp<0){pp=oracle.fee(a,b,ca+i,cb+j,z)*(D/oracle.D);if(pp<cheap)throw Error('price below packing control');Tcost[key]=pp;}
       const wt=sum+pp;if(wt<buf[k+z]&&wt<=lim)buf[k+z]=wt;
      }
      join+=zmax+1;
     }
    }
    if(n===N){
     let alive=false;const cc=u.k+v.k;
     for(let z=0;z<S*S;z++)if(buf[z]<INF){
      alive=true;group[cc][z]++;minimum[cc][z]=Math.min(minimum[cc][z],buf[z]);ns++;
     }
     if(alive)live++;
    }else{
     const t=[];
     for(let z=0;z<S*S;z++)if(buf[z]<INF)t.push((z/S)|0,z%S,buf[z]);
     if(t.length){cur.push({s,k:u.k+v.k,t});live++;ns+=t.length/3;}
    }
   }
  }
 }
  if(n<N)data[n]=cur.sort((a,b)=>a.s-b.s);
  if(n===17||n===21||n===23||n===24||n===25)progress({n,raw,live,ns,fees:oracle.stats().fm});
  stat.push([n,raw,live,ns]);
}
const counts=new Array(S).fill(0), min=counts.map(()=>null), compatible=[];
for(let a=1;a<S;a++)for(let b=a;b<S;b++)for(let j=0;j<=a;j++){
 const x=j*S+b-j,y=j*S+a-j,p=group[a][x],q=group[b][y];
 const z=Math.max(minimum[a][x],minimum[b][y]);if(z<INF&&(min[j]===null||z/D<min[j]))min[j]=z/D;
 const k=a===b?p*(p+1)/2:p*q;
 counts[j]+=k;if(k)compatible.push([a,b,j,p,q,k,z/D]);
}
return{cap,stat,pairs,join,counts,min,compatible};

}
function witnessControl(api){

const {D,C,curve,fee,gcd,rho,stats}=api, inf=Infinity,S=13;
const shapes=new Map();
function parse(id){
 if(shapes.has(id))return shapes.get(id);
 let p=0;
 function rec(){
  if(Math.floor(id/2**p++)%2===0)return{n:1,c:0,id:0,a:null,b:null};
  const a=rec(),b=rec(),t={n:a.n+b.n,c:(a.n===1&&b.n===1?1:a.c+b.c),id:1+2*a.id+2**(2*a.n)*b.id,a,b};
  if(shapes.has(t.id))return shapes.get(t.id);
  shapes.set(t.id,t);return t;
 }
 return rec();
}
const old=new Map(), refined=new Map();
function second(t,mode){
 const cache=mode?refined:old;
 if(cache.has(t.id))return cache.get(t.id);
 if(t.n===1)return [0,0,0];
 if(t.n===2)return [0,0,D,1,0,D];
 const a=t.a,b=t.b, L=second(a,mode),R=second(b,mode), f=new Float64Array(S*S);f.fill(inf);
 for(let i=0;i<L.length;i+=3)for(let j=0;j<R.length;j+=3){
  const ca=L[i],ea=L[i+1], cb=R[j],eb=R[j+1], start=L[i+2]+R[j+2];
  if(start>C)continue;
  for(let z=0;z<=Math.min(a.n-2*(ca+ea),b.n-2*(cb+eb));z++){
   const cheap=rho(a.n,b.n,ca,cb,z),where=(ca+cb)*S+ea+eb+z;
   if(start+cheap>Math.min(C,f[where]))continue;
   const val=!mode?cheap:fee(a.n,b.n,ca+ea,cb+eb,z);
   if(val<cheap)throw Error(JSON.stringify({a,b,ca,ea,cb,eb,z,cheap,val}));
   if(start+val<=C)f[where]=Math.min(f[where],start+val);
  }
 }
 const out=[];for(let s=0;s<f.length;s++)if(f[s]!==inf)out.push((s/S)|0,s%S,f[s]);cache.set(t.id,out);return out;
}
function pick(row,c,e){for(let i=0;i<row.length;i+=3)if(row[i]===c&&row[i+1]===e)return row[i+2];return inf;}

function asShape(t){if(Number.isInteger(t))return{n:1,c:0,id:0};const a=asShape(t[0]),b=asShape(t[1]);return{n:a.n+b.n,id:1+2*a.id+2**(2*a.n)*b.id,c:a.n===1&&b.n===1?1:a.c+b.c};}
function toMatrix(L,R){
 const pairMetadata=(t,n)=>{
  const lca=new Int8Array(n*n),sgn=new Int8Array(n*n);let nd=0;const cherries=new Set();
  function rec(q){
   if(Number.isInteger(q))return[q];
   const a=rec(q[0]),b=rec(q[1]),v=nd++;
   if(a.length===1&&b.length===1)cherries.add(Math.min(a[0],b[0])*n+Math.max(a[0],b[0]));
   for(const i of a)for(const j of b){lca[i*n+j]=lca[j*n+i]=v;sgn[i*n+j]=1;sgn[j*n+i]=-1;}
   return a.concat(b);
  }
  const o=rec(t);
  if(new Set(o).size!==n||Math.min(...o)!==0||Math.max(...o)!==n-1||nd!==n-1)throw Error("malformed witness labels");
  return{lca,sgn,cherries};
 };
 const n=asShape(L).n,k=n-1,A=pairMetadata(L,n),B=pairMetadata(R,n);
 const m=Array.from({length:k},()=>new Int16Array(k));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const p=i*n+j;m[A.lca[p]][B.lca[p]]+=A.sgn[p]*B.sgn[p];}
 return {n,k,m,common:[...A.cherries].filter(x=>B.cherries.has(x)).length};
}
function actual(L,R){
 const {n,k,m,common}=toMatrix(L,R), g=new Int32Array(k), signs=new Int8Array(k).fill(1), steps=1<<(k-1);
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)g[j]+=m[i][j];
 let best=g.reduce((s,x)=>s+Math.abs(x),0);
 for(let step=1;step<steps;step++){
  const v=31-Math.clz32(step&-step), sign=2*(signs[v]*=-1),row=m[v];let score=0;
  for(let i=0;i<k;i++){g[i]+=sign*row[i];score+=Math.abs(g[i]);}
  if(score>best)best=score;
 }
 return{n,common,A:best,minCrossings:(n*(n-1)/2-best)/2};
}
function test(L,R){
 const p=actual(L,R),l=asShape(L),r=asShape(R),m=p.common;
 const bound=pick(second(parse(l.id),true),m,r.c-m)/D,
 reverse=pick(second(parse(r.id),true),m,l.c-m)/D;
 if(Math.max(bound,reverse)>p.A)throw Error(JSON.stringify({p,bound,reverse}));
 return {...p,bound,reverse};
}
return {test,actual,second,parse,pick,stats};

}
const witness25=[[[[[0,3],[[1,2],4]],[[[5,7],9],[6,8]]],[[[10,14],[[11,12],13]],[[[[15,18],17],[16,19]],[[[20,22],24],[21,23]]]]],[[[[0,15],[[5,10],20]],[[[1,11],21],[6,16]]],[[[2,22],[[7,12],17]],[[[[3,18],13],[8,23]],[[[4,14],24],[9,19]]]]]];
function require(ok,error){if(!ok)throw Error(error);}
let cnt=[0,1];
for(let n=2;n<=25;n++){
 let k=0;
 for(let a=1;a*2<=n;a++){const b=n-a;k+=a===b?cnt[a]*(cnt[a]+1)/2:cnt[a]*cnt[b];}
 cnt.push(k);
}
require(cnt[25]===19680277,"all shapes at n=25");
const maker=makeFees(38), sol=solve(25,38,maker,()=>{});
require(sol.stat.at(-1)[1]===2693194&&sol.stat.at(-1)[3]===5644645,"unweighted shape or directional-state census");
require(sol.counts.length===13&&sol.counts.every(x=>x===0),"unexcluded signed agreement <=38");
console.log(JSON.stringify({shapes:cnt[25],unweighted:sol.stat.at(-1)[1],states:sol.stat.at(-1)[3],pairsByCommon:sol.counts,fees:maker.stats().fm}));
const w=witnessControl(makeFees(48)).test(...witness25);
require(w.A===48&&w.minCrossings===126&&w.bound===41.171875&&w.reverse===41.171875,"positive control");
console.log(JSON.stringify(w));
console.log("Universal upper bound: gamma(25) <= 130");

```

Contributor: [@t-choudhury](https://github.com/t-choudhury). AI assistance was used for the analysis, implementation and checks. Proposed source and note attribution: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
