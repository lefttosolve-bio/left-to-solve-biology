# Exact maximum crossing number for 24-leaf tanglegrams

**Result.** Every tanglegram with 24 leaves can be drawn with at most 118 crossings. Darby Bailey's independently checked 118-crossing example in [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) attains this upper bound, so **γ(24) = 118**. The new contribution is the universal upper bound. It improves the 120 in [#308](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/308). No new lower witness, result at another order, or hosted checker acceptance is claimed.

Contributed by @t-choudhury with OpenAI Codex / Astra assistance. This note and its original embedded replay are offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The #256 witness is credited separately. This is a finite proof with an exact runnable check, submitted as a note for human review.

## 1. Signed agreement and the exhaustive first screen

Take the rooted full binary trees without left/right order, label the matching, and choose an initial child order solely for the signed matrix. For each unordered leaf pair put a ±1 in the entry for the two lowest common ancestors, according to whether the initial orders agree. These are summed per entry. Flipping a vertex changes the sign of its row or column. If the maximum signed sum is A, minimum crossings are (276−A)/2. Every signed sum is even; it suffices to rule out A≤38.

In a right subtree split with `a` red leaves and `b` blue leaves, the corresponding column coefficients at left nodes are the signed determinants of the two child colour counts. Removing uncoloured leaves and suppressing unary nodes preserves those coefficients. For any two child vectors, the absolute determinant plus the gcd of the summed coordinates is at least the sum of the two child gcds: for collinear vectors the gcds add, and otherwise the determinant magnitude is at least the product of the positive gcds, with `g1*g2 + 1 >= g1+g2`. Telescoping gives total absolute coefficient mass at least `a+b−gcd(a,b)`. The expected absolute signed sum of that many unit terms is a lower bound on the column expectation: splitting an integer weight into independent unit terms cannot increase the expectation conditional on the other signs, since their signed sum is symmetric and bounded by the weight. The unit moment is nondecreasing in the number of terms.

Sum the lower column expectations, optimising the right signs after sampling the left signs. The result is no larger than A. The corresponding unweighted tree-size recurrence computes the cheapest possible contribution outside any proper subtree. It only discards a subtree if this outside bound plus its own bound exceeds 38. At each size, unordered equal child groups are counted with repetition. Thus the initial size-24 census includes every ordinary tree shape that could occur at the cutoff, and counts 2,692,465 shapes.

The stronger directional calculation counts ordinary cherries at both ends and common cherries at the same matching. A cherry's single signed contribution can be made +1 independently by its own sign; a common cherry contributes once, not twice. For a noncherry column, contract opposite cherries, omit wholly absent leaves and suppress unary nodes. Keep counts of the red and blue singletons, same-colour original cherries, and split red–blue cherries (five token types: R, RR, B, BB, RB). Split opposite cherries contribute 1 each independently. Other coefficients are determinants in the projected tree. Free projection prices enumerate all admissible multiset bipartitions, retaining exact shifted absolute expectations. A curve is discarded only if another curve of the same state is no larger at every integer shift; once its radius is passed it equals the shift, and every competing curve is bounded below by that shift. Convolution by any independent symmetric displacement preserves this dominance. The subtree dynamic program adds the two child prices and the split price; its state records whole opposite cherries and the common count. Any actual matching induces admissible states in each direction.

Intersect the two directional tests by both ordinary-cherry counts and the same common count. Exactly 394,995 unordered shape-pair/count candidates remain, all common-free. The common-positive buckets are checked rather than ruled out by assumption.

## 2. Conditioned projections narrow the common-free front

| Necessary filter | Remaining shape pairs |
| --- | ---: |
| Free profiles, both directions | 394,995 |
| Opposite one-layer root signature | 363,503 |
| Opposite two-layer root signature | 118,097 |
| Actual opposite shape at the root | 200 |
| Actual opposite shape at every column | 54 |
| Joint marked red/blue projections | 7 |
| Paired-pivot conditional projections | 2 |

The root signatures fix child size and cherry counts for the first one or two layers. Each possible actual colour allocation descends through its signature, so conditioning excludes only impossible fees, without requiring its unknown descendant geometry. Compress equal free-price tables with exact multiplicities and retain their own signature histograms. The reciprocal tests count ordinary products for disjoint directional pools and upper-triangular products for identical pools. The actual-root pass retains the exact current child-cost phenotype and evaluates the opposite whole shape in each direction. It reproduces 118,097 candidates before testing, then lists all 2,939 disjoint sub-bins. Of these, the 99 nonempty sub-bins give precisely 200 canonical pair identities, with multiplicity and uniqueness checked at reconstruction.

At the next gate, the exact opposite shape is used for each column's possible red/blue/outside colourings. The ternary allocations are checked in two ways: splitting a multiset of nine singleton and cherry colour classes, and recursively distributing red/blue masses and three prescribed cherry counts. They agree on all 400 directional scores/capped exclusions. The 54 surviving pairs are those passing in both directions. Both implementations relax consistency across columns until the marked-projection gate. That gate retains the two projected trees and their marked original cherries together at each split, and only matches compatible states; it forbids a surviving original mark at a right cherry, because the case is common-free. Compare both directions. The paired-pivot gate conditions the relevant signs jointly, retains Pareto vectors on the shared conditioned coordinates, and applies a scalar free-price lower bound to their **average**, not to any individual coordinate. Every hypothetical matching remains in some tested state through these gates.

## 3. The two terminal shapes

Shape identifiers are preorder words with the root at the low bit, 1 for an internal node and 0 for a leaf. The final unordered pairs are:

- A: (21058867373647, 22757272806703).
- B: (21058881474127, 21107199861967).

**Pair B.** Both shapes have 12 original cherries, and their roots split 12+12. Track the presence of a whole original opposite cherry in either half as a violation. The complete marked-projection test at cutoff 40 has no candidate in either of the two violating directional classes. Therefore any counterexample at cutoff 38 must split every cherry across the opposite root in both directions. Contract the original cherries. The four root quadrants are then four independent six-leaf bijections. The 24 original cherry contributions optimise separately, and any coefficient involving a macro root vanishes because child counts balance across it. The residual 2×2 array of 5×5 signed blocks has target at most 14. Fix one global sign, optimise the six-leaf slab profiles on the same 512 shared sign choices, and deduplicate only equal ordered profiles. In one slab the six-leaf bijection is normalised under both terminal automorphism groups; in the next, only the still-free right group is used, leaving the two other bijections arbitrary. Rejecting a slab with peak above 14 is safe because the other slab is nonnegative, and a pair with mean above 14 is impossible at this cutoff. Of 421,120 profile pairs, the 64,512 not rejected by the mean are checked at all 512 common sign choices. The smallest folded maximum is 16. A second bitset join without the left double-coset normalisation gives no compatible pair; literal full-matrix controls agree. Thus B has no counterexample.

**Pair A.** The left tree has three balanced blocks of eight leaves, while the right tree has eight triples arranged in a balanced macro-tree. Mark a violation if a triple fails to send exactly one leaf to the left root's 8-leaf child. The minimum directional bound in the violating class is 38.90625, so the first block must receive one leaf per triple. The second and third blocks are **not** assumed to split every remaining pair. After swapping only equivalent cherry children and macro subtrees, the complete enumeration allows each triple to give the second block zero, one, or two leaves, giving 14,095 canonical patterns. Because the matching is common-free, peel off 20 independent original cherry terms. The remaining signed matrix is 11×15, with two top left rows fixed by the pattern. Fix their signs to (+,+) or (+,−). The sum of expected absolute column values in either case is at most the residual maximum, which would have to be at most 18.

Root shifts alone exclude 13,417 patterns. For each block, enumerate common-free perfect matchings on its eight positions to bound the remaining column contributions by their parity: a symmetric integer disturbance of fixed parity has expected absolute shifted value at least that of 0 for even parity or a fair ±1 for odd parity. Independence between the three blocks permits sequential replacement. This removes 51 more. In the remaining 627 patterns each block has exactly 315 possible fillings before the common-cherry exclusion (105 perfect matchings into four cherries, three ways to group the cherries into two quartets). Calculate their actual block coefficients and join exact conditional means at both root sign settings. This leaves five patterns and one unsigned combination each; keep all physical fillings for every surviving unsigned profile.

Restore the actual signed rows of those fillings on the unchanged global right column order. Deduplicate only by changing individual left row signs or permuting the three left variables within a block; the maximum over all left signs is unchanged. There are 24 resulting profiles in each block for each of five patterns. Every one of the 69,120 combinations has a checked sign witness of folded value at least 20 (including both fixed-root possibilities in the exact maximum when needed). Every attaining minimum is checked by enumerating the full 1,024 sign choices after the common sign gauge. Five literal tight drawings reproduce A=40 in both directions. Thus A is also impossible at A≤38.

No shape pair survives. Even parity forces A≥40 for every matching, and the separately credited witness attains A=40. This gives γ(24)=118.

## Credits and replay

The signed-matrix approach follows [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The finite agreement and cherry arguments build on [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), [#307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) and [#308](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/308); child occupancy on TheBeems's [#233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233); free projection curves and shift dominance on ajghergich's [#305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305); and consistent projected trees on woud420's [#310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310) and [#313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/313). The matching in #256 is Darby Bailey's. The replay uses an original implementation of these bounds and the new two-case closure.

Run from a checkout with Node.js, no packages or network. The check rebuilds the census, replays every gate, passes newly generated ledgers into subsequent gates, runs literal positive and small exhaustive controls, and independently checks the final lower witness. The complete stitched run took about four minutes in isolated V8; timings vary. All counted prices are scaled exact integers; a guard or interface mismatch fails rather than granting an exclusion. Expected terminal fields: `counterexamples:0`, `witnessAgreement:40`, `maximumCrossings:118`.

```sh
node - notes/tanglegram-maximum-crossing-number/t-choudhury-7.md <<'JS'
const {readFileSync}=require("node:fs");
const note=readFileSync(process.argv[2],"utf8"), stages={};
const fence=String.fromCharCode(96).repeat(3);
const head="<!-- stage: ";
for(const line of note.split("\n")) {
 if(!line.startsWith(head)) continue;
 const name=line.slice(head.length,-4);
 const h=line+"\n"+fence+"javascript\n", a=note.indexOf(h)+h.length, b=note.indexOf("\n"+fence,a);
 if(a<h.length||b<0||stages[name])throw Error("cannot read stage "+name);
 stages[name]=note.slice(a,b);
}
const expect=(v,m)=>{if(!v)throw Error(m)};
function run(stage,code=stages[stage],input=null,extra=[],raw=false){
 expect(typeof code==="string","missing stage "+stage);
 const logs=[];
 const source=(mod)=>{expect(mod==="node:fs"&&input!==null,"unexpected module "+mod);
 return {readFileSync(name,enc){expect(name==="previous.json"&&enc==="utf8","unexpected input");return input;}}};
 new Function("process","console","require",code)({argv:["node",stage,input===null?extra[0]:"previous.json",...extra]},{log:x=>logs.push(x)},source);
 return raw?logs:logs.map(JSON.parse);
}
function codeLine(stage,pattern,replacer,code=stages[stage]){
 expect(pattern.test(code),"cannot locate interface "+stage);
 return code.replace(pattern,replacer);
}
const pkey=x=>[Math.min(x.l,x.r),Math.max(x.l,x.r),x.j??0].join(",");
const keys=x=>JSON.stringify(x.map(pkey).sort());
const end=stages.signature.indexOf("\n}",stages.signature.indexOf("return {D,C,curve,free,fee,rho,join,retain,ak,stats"))+2;
expect(end>1,"fee source missing");
const [base]=run("base",stages.signature.slice(0,end)+"\n"+stages.base+"\nconsole.log(JSON.stringify(census38(fees(38),()=>{},()=>{})));");
expect(base.raw===2692465&&base.active.length===24&&base.cases[0]===394995&&base.cases.slice(1).every(x=>x===0),"initial census");
const [one,oneControl]=run("signature");expect(one.pairs===363503&&one.bins===247&&oneControl.exactWitnessAgreement===40,"first signature");
const [two,twoControl]=run("depth2");expect(two.before===one.pairs&&two.remaining===118097&&two.coverage===one.bins&&twoControl.witnessAgreement===40,"second signature");
const root=run("root");
expect(root[0].full.completed===2939&&root[0].full.before===two.remaining&&root[0].full.remaining===200,"actual opposite root");
const [pairs]=run("capture",stages.capture,root.map(x=>JSON.stringify(x)).join("\n"));
expect(pairs.pairs.length===200,"canonical residual ids");
const [columns]=run("columns",stages.columns,JSON.stringify(pairs));
expect(columns.pairs.length===54&&columns.allDirections.length===200,"exact fixed all-column");
const s=codeLine("marked",/^const ledger=\[.*\];$/m,()=> "const ledger="+JSON.stringify(columns.pairs)+";");
const [markedControl,marked]=run("marked",s);
expect(markedControl.witnessAgreement===40&&!marked.stop&&marked.tested===54&&marked.live.length===7,"joint projections");
const pairIn=marked.live.map(x=>({...x,leftProjection:x.forward,rightProjection:x.reverse}));
const ss=codeLine("pivot",/input=\[\{.*\}\];$/m,()=> "input="+JSON.stringify(pairIn)+";");
const [pivot]=run("pivot",ss);
expect(!pivot.stop&&pivot.rows.length===7&&keys(pivot.rows)===keys(marked.live)&&pivot.live.length===2,"paired pivot");
expect(keys(pivot.live)===keys([{l:21058867373647,r:22757272806703},{l:21058881474127,r:21107199861967}]),"terminal shapes");
const [forced]=run("forcing");expect(!forced.stop&&forced.completed.map(x=>x.forced).join()==="true,false,true,true","shape forcing");
const [b]=run("B");expect(b.survivors===0&&b.nLow===64512&&b.checked===33030144&&b.hist[16]>0,"B exact exclusion");
const [occ]=run("aOccupancy");
expect(!occ.guard&&occ.done===14095&&occ.live===627,"occupation coverage");
const choices=run("aOccupancy",stages.aOccupancy,null,["--ledger"],true).join("\n").trim().split("\n");
expect(choices.length===627&&new Set(choices).size===627,"occupation ledger");
const blockCode=codeLine("aBlocks",/^const r=pass\(literal\(API\(40\)\),\[.*?\](,\[\[0,16,18,1,8,10,2,9,17.*)$/m,(_m,tail)=>"const r=pass(literal(API(40)),"+JSON.stringify(choices)+tail);
const [blk]=run("aBlocks",blockCode);
expect(!blk.guard&&blk.out.length===5,"five occupation configurations");
const distinct=blk.out.map(x=>({g:x.g,accepted:x.accepted}));
const signedCode=codeLine("aSigned",/^const Q=normalize\(H,\[.*\]\);$/m,()=> "const Q=normalize(H,"+JSON.stringify(distinct)+");");
const [a]=run("aSigned",signedCode);
expect(!a.guard&&a.checked===69120&&a.ledger.length===5&&a.ledger.every(x=>x.floor===20&&!x.survivors.length&&x.tight.allSigns)&&a.referenceA===40,"A exact exclusion");
console.log(JSON.stringify({n:24,initial:base.cases,signature:one.pairs,depth2:two.remaining,root:pairs.pairs.length,allColumns:columns.pairs.length,marked:marked.live.length,pivots:pivot.live.length,forcedA:choices.length,terminalAProfiles:a.checked,terminalBProfiles:b.nLow,counterexamples:0,witnessAgreement:a.referenceA,maximumCrossings:(276-a.referenceA)/2}));
JS
```

<!-- stage: base -->
```javascript
function census38(svc,status,budget){

const nMax=24,S=13,D=svc.D,U=38*D,K=38*D,inf=1e100;
function gcd(a,b){while(b){const r=a%b;a=b;b=r;}return a;}
const W=Array.from({length:nMax},(_,k)=>svc.curve(Array(k).fill(1).join(","))[0]);
const low=Array(nMax+1).fill(inf),out=Array(nMax+1).fill(inf);
low[1]=0;out[nMax]=0;
for(let n=2;n<=nMax;n++)for(let l=1;l<n;l++)low[n]=Math.min(low[n],low[l]+low[n-l]+W[n-gcd(l,n-l)]);
for(let x=nMax;x>=2;x--)for(let l=1;l<x;l++){
 const r=x-l;out[l]=Math.min(out[l],out[x]+low[r]+W[x-gcd(l,r)]);
}
const F=[[],[{s:0,k:0,t:[0,0,0],mult:1}],[{s:D,k:1,t:[0,0,D,1,1,D],mult:1}]];
const group=Array.from({length:S},()=>new Float64Array(S*S));
const minima=Array.from({length:S},()=>new Float64Array(S*S).fill(inf));
const bucketLogs=[];let roots=0,joins=0,markers=0; const P=new Float64Array(S*S);
for(let n=3;n<=nMax;n++){
 const g=new Map(), tLim=U-out[n], win=K-out[n];
 let raw=0,alive=0, statesAt38=0;
 for(let l=1;2*l<=n;l++){
  const r=n-l, W0=W[n-gcd(l,r)], A=F[l], B=F[r], cost=new Float64Array(S*S*S).fill(-1);
  const fee=(x,y,z)=>{
   const key=(x*S+y)*S+z;if(cost[key]<0)cost[key]=svc.fee(l,r,x,y,z);
   if(cost[key]<W0)throw Error("profile floor");
   return cost[key];
  };
  for(let a=0;a<A.length;a++){
   const first=l===r?a:0;if(A[a].s+B[first].s+W0>tLim)break;
   for(let b=first;b<B.length;b++){
   const X=A[a],Y=B[b], s=X.s+Y.s+W0;if(s>tLim)break;
   const mult=l===r&&a===b?X.mult*(X.mult+1)/2:X.mult*Y.mult, k=X.k+Y.k;
   raw+=mult;if(n===nMax&&++roots%20000===0)budget({n,rootPhenotypes:roots,rawSoFar:raw,directionalSoFar:statesAt38,joins,profileFees:svc.stats().fm});
   P.fill(inf);
   for(let i=0;i<X.t.length;i+=3)for(let j=0;j<Y.t.length;j+=3){
    const c=X.t[i]+Y.t[j], x=X.t[i+1],y=Y.t[j+1],sum=X.t[i+2]+Y.t[j+2];if(sum+W0>win)continue;
    for(let z=0;z<=Math.min(l-2*x,r-2*y);z++){
     joins++;const pos=c*S+x+y+z;if(sum+W0>Math.min(win,P[pos]))continue;
     const val=sum+fee(x,y,z);if(val<=win&&val<P[pos])P[pos]=val;
    }
   }
   const t=[];
   for(let p=0;p<S*S;p++)if(P[p]<inf){
    if(n===nMax){minima[k][p]=Math.min(minima[k][p],P[p]);if(P[p]<=U){group[k][p]+=mult;statesAt38+=mult;}}
    else t.push(Math.floor(p/S),p%S,P[p]);
   }
   if(n<nMax&&t.length){
    alive+=mult;
    const key=k+"|"+s+"|"+t.join(",");
    if(g.has(key))g.get(key).mult+=mult;else g.set(key,{k,s,t,mult});
   }
  }
 }
 }
 if(n<nMax)F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
 if(n===nMax)markers=statesAt38;
 bucketLogs.push({n,raw,alive,groups:g.size,statesAt38});
 if(n===18||n>=22){status(bucketLogs.at(-1));budget({...bucketLogs.at(-1),rootPhenotypes:roots,joins});}
}
const cases=Array(S).fill(0), best=[], active=[];let lb=inf;
for(let a=1;a<S;a++)for(let b=a;b<S;b++)for(let c=0;c<=a;c++){
 const x=c*S+b,y=c*S+a,p=group[a][x],q=group[b][y];
 const num=a===b?p*(p+1)/2:p*q;cases[c]+=num;if(num)active.push([a,b,c,p,q,num]);
 const w=Math.max(minima[a][x],minima[b][y]);
 if(w<lb){lb=w;best.length=0;}if(w===lb&&w<inf)best.push([a,b,c,minima[a][x]/D,minima[b][y]/D]);
}
return {cases,best,active,low:lb>=inf?null:lb/D, raw:bucketLogs.at(-1).raw,states:markers,roots,joins,bucketLogs,stats:svc.stats()};

}
```

<!-- stage: signature -->
```javascript

function fees(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function run(api,active,save,progress){

const N=24,C=38*api.D,D=api.D,S=13,Inf=Infinity,t0=Date.now();
const K=[new Set(),new Set([0]),new Set([1])], W=Array.from({length:N},(_,k)=>api.curve(Array(k).fill(1).join(","))[0]);
const low=Array(N+1).fill(Inf),out=Array(N+1).fill(Inf);low[1]=0;out[N]=0;
function gcd(a,b){while(b){const x=a%b;a=b;b=x;}return a;}
const sigs=[],byK=Array.from({length:S},()=>[]),id=new Map();
function sigKey(a,b,x,y){if(a===b&&x>y){const q=x;x=y;y=q;}return [a,b,x,y].join(",");}
for(let n=2;n<=N;n++){
 if(n>=3)K[n]=new Set();
 for(let a=1;2*a<=n;a++){const b=n-a,w=W[n-gcd(a,b)];low[n]=Math.min(low[n],low[a]+low[b]+w);
  if(n>=3)for(const x of K[a])for(const y of K[b])K[n].add(x+y);
 }
}
for(let n=N;n>=2;n--)for(let a=1;a<n;a++)out[a]=Math.min(out[a],out[n]+low[n-a]+W[n-gcd(a,n-a)]);
for(let a=1;2*a<=N;a++)for(const x of K[a])for(const y of K[N-a]){
 if(a*2===N&&x>y)continue;
 const s={a,b:N-a,x,y,k:x+y,idx:sigs.length};
 id.set(sigKey(a,N-a,x,y),s.idx);sigs.push(s);byK[x+y].push(s);
}
let normalFees=0,signatureFees=0,sigTests=0,signatureTemplates=0,rootGen=0,rawRoot=0,cacheChecks=0,templates=0,eligible=0;
const feeMemo=new Map(),fb=new Map(), checkpointRows=[];
function budget(state){
 const r={ms:Date.now()-t0,rootGen,rawRoot,normalFees,signatureFees,sigTests,signatureTemplates,cacheChecks,templates,eligible,state,checkpointRows};
 save(r);
 if(r.ms>87000||signatureFees>44000||sigTests>800000||rootGen>1000000)throw Error("guard: "+JSON.stringify(r));
}
function ordinary(a,b,i,j,z){
 const key=((((a*25+b)*S+i)*S+j)*S+z);
 if(!fb.has(key)){normalFees++;fb.set(key,api.fee(a,b,i,j,z));}
 return fb.get(key);
}
function rootCore(s,a,b,i,j,z){
 const R=a-2*i-z,B=b-2*j-z,slots=s.a-2*s.x;
 let best=Inf;
 for(let p=0;p<=i;p++)for(let q=0;q<=j;q++){
  const w=s.x-p-q;if(w<0||w>z)continue;
  for(let r=Math.max(0,slots-B);r<=Math.min(slots,R);r++){
   const u=slots-r,A=[r,p,u,q,w],B1=[R-r,i-p,B-u,j-q,z-w];
   const rr=r+2*p+w,bb=u+2*q+w,d=Math.abs(rr*b-bb*a);
   signatureTemplates++;
   for(const x of api.free(A))for(const y of api.free(B1))best=Math.min(best,z*D+api.curve(api.join(x,y,d))[0]);
  }
 }
 return best;
}
function signature(s,a,b,i,j,z,lower){
 const key=((((a*S+i)*S+j)*S+z)*sigs.length+s.idx);
 if(!feeMemo.has(key)){
  const p=rootCore(s,a,b,i,j,z);
  if(!(p>=lower&&Number.isFinite(p)))throw Error("signature price floor or coverage");
  feeMemo.set(key,p);
  if(++signatureFees%1000===0)budget("signature price");
 }
 return feeMemo.get(key);
}
const A=Array.from({length:S},()=>Array(S).fill(false)),old=Array.from({length:S},()=>new Float64Array(S));
for(const [a,b,c,p,q,n]of active){if(c||!p||!q||!n)throw Error("expected nonzero no-common class");A[a][b]=A[b][a]=true;}
const G=Array.from({length:sigs.length},()=>new Float64Array(sigs.length));
const F=[null,[{s:0,k:0,m:1,t:[0,0]}],[{s:D,k:1,m:1,t:[0,D]}]];
const V=new Float64Array(S);
for(let n=3;n<N;n++){
 const g=new Map(), lim=C-out[n];let raw=0;
 for(let a=1;2*a<=n;a++){
  const b=n-a,w=W[n-gcd(a,b)],L=F[a],R=F[b];
  for(let p=0;p<L.length;p++){
   const first=a===b?p:0;if(L[p].s+R[first].s+w>lim)break;
   for(let q=first;q<R.length;q++){
    const x=L[p],y=R[q],s=x.s+y.s+w;if(s>lim)break;
    const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m, k=x.k+y.k;raw+=mult;V.fill(Inf);
    for(let i=0;i<x.t.length;i+=2)for(let j=0;j<y.t.length;j+=2){
     const u=x.t[i],v=y.t[j],st=x.t[i+1]+y.t[j+1];
     if(st+w>lim)continue;
     for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){
      const s=st+ordinary(a,b,u,v,z), idx=u+v+z;if(s<=lim&&s<V[idx])V[idx]=s;
     }
    }
    const t=[];for(let i=0;i<S;i++)if(V[i]!==Inf)t.push(i,V[i]);
    if(!t.length)throw Error("all-zero state lost");
    const key=k+"|"+s+"|"+t.join(",");
    if(g.has(key))g.get(key).m+=mult;else g.set(key,{k,s,t,m:mult});
   }
  }
 }
 F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
 const row=[n,raw,F[n].length];checkpointRows.push(row);
 if(n>=20){progress(row);budget("subtrees");}
}
for(let a=1;2*a<=N;a++){
 const b=N-a,w=W[N-gcd(a,b)],L=F[a],R=F[b];
 for(let p=0;p<L.length;p++){
  const first=a===b?p:0;if(L[p].s+R[first].s+w>C)break;
  for(let q=first;q<R.length;q++){
   const x=L[p],y=R[q];if(x.s+y.s+w>C)break;
   const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m, k=x.k+y.k;rawRoot+=mult;rootGen++;
   if(rootGen%15000===0)budget("root");
   if(!A[k].some(Boolean))continue;
   const states=Array(S).fill(null);let some=false;
   for(let u=0;u<x.t.length;u+=2)for(let v=0;v<y.t.length;v+=2){
    const i=x.t[u],j=y.t[v],st=x.t[u+1]+y.t[v+1];
    if(st+w>C)continue;
    for(let z=0;z<=Math.min(a-2*i,b-2*j);z++){
     const opp=i+j+z;if(!A[k][opp])continue;
     const l=ordinary(a,b,i,j,z);if(st+l>C)continue;
     (states[opp]??(states[opp]=[])).push([st,i,j,z,l]);templates++;some=true;
    }
   }
   if(!some)continue;eligible++;
   const self=id.get(sigKey(a,b,x.k,y.k));
   if(self===undefined)throw Error("missing signature id");
   for(let q=1;q<S;q++)if(states[q]){
    old[k][q]+=mult;const rows=states[q];
    rows.sort((a,b)=>a[0]+a[4]-b[0]-b[4]);
    for(const sig of byK[q]){
     sigTests++;
     for(const [st,i,j,z,lower]of rows){
      cacheChecks++;
      if(st+signature(sig,a,b,i,j,z,lower)<=C){G[self][sig.idx]+=mult;break;}
     }
    }
   }
  }
 }
 progress({a,rawRoot,rootGen,signatureFees,sigTests});
}
budget("complete");
if(rawRoot!==2692465)throw Error("raw shape census");
for(const [a,b,c,p,q]of active)if(old[a][b]!==p||old[b][a]!==q)throw Error(JSON.stringify({a,b,p,q,seen:[old[a][b],old[b][a]]}));
const classes=new Map(),binInfo=[];let pairs=0,bins=0,dirArcs=0,maxPairBin=0;
for(let x=0;x<sigs.length;x++)for(let y=x;y<sigs.length;y++){
 const p=G[x][y],q=G[y][x];if(!p||!q)continue;
 const n=x===y?p*(p+1)/2:p*q, aa=Math.min(sigs[x].k,sigs[y].k),bb=Math.max(sigs[x].k,sigs[y].k),k=aa+","+bb;
 const r=classes.get(k)??[0,0];r[0]+=n;r[1]++;classes.set(k,r);
 pairs+=n;bins++;dirArcs+=p+(x===y?0:q);maxPairBin=Math.max(maxPairBin,n);binInfo.push([x,y,p,q,n]);
}
return{pairs,bins,dirArcs,maxPairBin,classes:[...classes],binInfo,sigs,rootGen,rawRoot,normalFees,signatureFees,sigTests,signatureTemplates,templates,eligible,cacheChecks,ms:Date.now()-t0,coverage:true};

}
function smallAndPositive(api,w){

const D=api.D,Inf=Infinity;let signatureTemplates=0;
function rootCore(s,a,b,i,j,z){
 const R=a-2*i-z,B=b-2*j-z,slots=s.a-2*s.x;
 let best=Inf;
 for(let p=0;p<=i;p++)for(let q=0;q<=j;q++){
  const w=s.x-p-q;if(w<0||w>z)continue;
  for(let r=Math.max(0,slots-B);r<=Math.min(slots,R);r++){
   const u=slots-r,A=[r,p,u,q,w],B1=[R-r,i-p,B-u,j-q,z-w];
   const rr=r+2*p+w,bb=u+2*q+w,d=Math.abs(rr*b-bb*a);
   signatureTemplates++;
   for(const x of api.free(A))for(const y of api.free(B1))best=Math.min(best,z*D+api.curve(api.join(x,y,d))[0]);
  }
 }
 return best;
}
function info(t){
 if(t===null||Number.isInteger(t))return {n:1,k:0};
 const a=info(t[0]),b=info(t[1]);return {a,b,n:a.n+b.n,k:a.n+b.n===2?1:a.k+b.k};
}
const sig=t=>({a:t.a.n,b:t.b.n,x:t.a.k,y:t.b.k});
const gen=[[],[null]], small={shapes:0,colourings:0,minima:0,equalities:0,strictRelaxations:0};
let strongest=null;
for(let n=2;n<=7;n++){
 gen[n]=[];
 for(let a=1;a*2<=n;a++){const b=n-a;for(let i=0;i<gen[a].length;i++)for(let j=a===b?i:0;j<gen[b].length;j++)gen[n].push([gen[a][i],gen[b][j]]);}
 if(n===2)continue;
 for(const shape of gen[n]){
  const T=info(shape), S=sig(T), fn=new Map();
  for(let mask=1;mask<(1<<n)-1;mask++){
   let at=0,rr=0,bb=0,mixed=0;const terms=[];
   function walk(t){
    if(t.n===1){const r=mask>>at++&1;return [r,1-r];}
    if(t.n===2){const r=(mask>>at&1)+(mask>>(at+1)&1);at+=2;if(r===2)rr++;else if(r===0)bb++;else mixed++;return[r,2-r];}
    const [a,b]=walk(t.a),[c,d]=walk(t.b),z=a*d-b*c;if(z)terms.push(z);
    return[a+c,b+d];
   }
   const [a,b]=walk(T);let sum=0;
   for(let w=0;w<(1<<terms.length);w++){let z=0;for(let i=0;i<terms.length;i++)z+=terms[i]*(w>>i&1?1:-1);sum+=Math.abs(z);}
   const v=mixed*D+sum*(D/(1<<terms.length)),key=[a,b,rr,bb,mixed].join(",");
   if(v<(fn.get(key)??Infinity))fn.set(key,v);small.colourings++;
  }
  for(const [k,exact]of fn){
   const [a,b,i,j,z]=k.split(",").map(Number),p=api.fee(a,b,i,j,z),q=rootCore(S,a,b,i,j,z);
   if(!(p<=q&&q<=exact))throw Error(JSON.stringify({S,a,b,i,j,z,p,q,exact}));
   small.minima++;if(q===exact)small.equalities++;else small.strictRelaxations++;
   if(!strongest||q-p>strongest.gain)strongest={S,a,b,i,j,z,gain:q-p,direct:exact/D,signature:q/D,free:p/D};
  }
  small.shapes++;
 }
}
const cap=40*D;
const M=new Map();
function state(t){
 if(t.n<=2)return new Map([[0,(t.n-1)*D]]);
 const key=JSON.stringify(t);if(M.has(key))return M.get(key);
 const A=t.a,B=t.b,p=state(A),q=state(B),v=new Map();
 for(const [i,x]of p)for(const [j,y]of q)for(let z=0;z<=Math.min(A.n-2*i,B.n-2*j);z++){
  const d=x+y+api.fee(A.n,B.n,i,j,z),k=i+j+z;if(d<=cap&&d<(v.get(k)??Infinity))v.set(k,d);
 }
 M.set(key,v);return v;
}
function checkBound(L,R){
 const A=R.a,B=R.b,p=state(A),q=state(B),s=sig(L);let m=Infinity,f=Infinity;
 for(const [i,x]of p)for(const [j,y]of q){const z=L.k-i-j;if(z<0||z>Math.min(A.n-2*i,B.n-2*j))continue;
  f=Math.min(f,x+y+api.fee(A.n,B.n,i,j,z));
  m=Math.min(m,x+y+rootCore(s,A.n,B.n,i,j,z));
 }
 if(!(f<=m&&m<=cap))throw Error("positive failed");
 return {free:f/D,signature:m/D,leftSignature:s};
}
const positive=[checkBound(info(w[0]),info(w[1])),checkBound(info(w[1]),info(w[0]))];
return {small,strongest:{...strongest,gain:strongest.gain/D},positive,signatureTemplates};

}
function literal(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return {check};
}
const W=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]], active=[[4,4,0,1,1,1],[5,5,0,16,16,136],[5,6,0,2,632,1264],[6,6,0,124,124,7750],[6,7,0,12,1903,22836],[6,8,0,5,9403,47015],[7,7,0,274,274,37675],[7,8,0,55,1521,83655],[7,9,0,2,3600,7200],[8,8,0,468,468,109746],[8,9,0,49,1064,52136],[8,10,0,10,1121,11210],[8,11,0,1,463,463],[8,12,0,1,47,47],[9,9,0,114,114,6555],[9,10,0,36,160,5760],[9,11,0,1,94,94],[9,12,0,1,14,14],[10,10,0,50,50,1275],[10,11,0,3,37,111],[10,12,0,3,8,24],[11,11,0,4,4,10],[11,12,0,4,3,12],[12,12,0,3,3,6]];
if(process.argv[2]!=="--controls-only"){
 const r=run(fees(38),active,()=>{},()=>{});
 if(!r.coverage||r.pairs!==363503||r.bins!==247||r.rawRoot!==2692465||r.signatureFees!==8763||r.maxPairBin!==49141)throw Error("root signature census changed");
 console.log(JSON.stringify({pairs:r.pairs,bins:r.bins,classes:r.classes,rawRoot:r.rawRoot,rootGen:r.rootGen,maximumBin:r.maxPairBin,signatureFees:r.signatureFees,ms:r.ms}));
}
const a=fees(40),r=smallAndPositive(a,W),p=literal(a).check(W[0],W[1],24);
if(r.small.shapes!==23||r.small.colourings!==1882||r.small.minima!==350||r.small.strictRelaxations!==100||p.exact!==40||r.positive[0].signature!==37.75||r.positive[1].signature!==34.875)throw Error("root signature controls changed");
console.log(JSON.stringify({small:r.small,strongest:r.strongest,positive:r.positive,exactWitnessAgreement:p.exact}));
```

<!-- stage: depth2 -->
```javascript

function fees(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function library(api){

const D=api.D,Inf=Infinity;let splitTemplates=0,deepTemplates=0,deepFees=0,profileStates=0,joinPairs=0;
const childCache=new Map(), scalar=new Map(), depth=new Map();
function idSig(s){return [s.a,s.b,s.x,s.y].join(",");}
function canonicalSig(a,b,x,y){if(a===b&&x>y){const q=x;x=y;y=q;}return {a,b,x,y};}
function childId(s){return idSig(s);}
function orderedPair(s,t){return childId(s)<=childId(t)?[s,t]:[t,s];}
function deepKey(s,t){return [childId(s),childId(t)].join("|");}
function sigK(s){return s.a+s.b===2?1:s.x+s.y;}
function totals(p){return[p[0]+2*p[1]+p[4],p[2]+2*p[3]+p[4]];}
function partitions(v,childN,childK,visit){
 const[R,I,B,J,Z]=v, slots=childN-2*childK,[ar,ab]=totals(v);
 for(let p=0;p<=I;p++)for(let q=0;q<=J;q++){
  const z=childK-p-q;if(z<0||z>Z)continue;
  for(let r=Math.max(0,slots-B);r<=Math.min(slots,R);r++){
   const u=slots-r,A=[r,p,u,q,z],B1=[R-r,I-p,B-u,J-q,Z-z],rr=r+2*p+z,bb=u+2*q+z;
   visit(A,B1,Math.abs(rr*ab-bb*ar));
  }
 }
}
function profile(s,v){
 if(s.a===0||s.a+s.b===2)return [""];
 const key=childId(s)+"/"+api.ak(v);if(childCache.has(key))return childCache.get(key);
 const [a,b]=totals(v);if(!a||!b)return [""];
 const out=new Set();
 partitions(v,s.a,s.x,(A,B,d)=>{
  for(const x of api.free(A))for(const y of api.free(B)){out.add(api.join(x,y,d));joinPairs++;}
 });
 if(!out.size)throw Error("invalid second-level child assignment");
 const z=api.retain(out);childCache.set(key,z);profileStates++;return z;
}
function oneFee(S,a,b,i,j,z){
 const key=idSig(S)+"/"+[a,b,i,j,z].join(",");
 if(scalar.has(key))return scalar.get(key);
 const v=[a-2*i-z,i,b-2*j-z,j,z];let m=Inf;
 partitions(v,S.a,S.x,(A,B,d)=>{
  splitTemplates++;
  for(const x of api.free(A))for(const y of api.free(B))m=Math.min(m,z*D+api.curve(api.join(x,y,d))[0]);
 });
 if(!Number.isFinite(m))throw Error("one-level assignment unexpectedly empty");
 scalar.set(key,m);return m;
}
function twoFee(s,t,a,b,i,j,z){
 const key=deepKey(s,t)+"/"+[a,b,i,j,z].join(",");
 if(depth.has(key))return depth.get(key);
 const v=[a-2*i-z,i,b-2*j-z,j,z];let m=Inf;
 partitions(v,s.a+s.b,sigK(s),(A,B,d)=>{
  deepTemplates++;for(const x of profile(s,A))for(const y of profile(t,B))m=Math.min(m,z*D+api.curve(api.join(x,y,d))[0]);
 });
 if(!Number.isFinite(m)||m<oneFee({a:s.a+s.b,b:t.a+t.b,x:sigK(s),y:sigK(t)},a,b,i,j,z))throw Error("second-level fee floor or coverage");
 deepFees++;depth.set(key,m);return m;
}
function run(){
 const N=24,C=38*D,S=13,t0=Date.now(),W=Array.from({length:N},(_,k)=>api.curve(Array(k).fill(1).join(","))[0]),V=new Float64Array(S);
 const low=Array(N+1).fill(Inf),out=Array(N+1).fill(Inf);low[1]=0;out[N]=0;
 function gcd(a,b){while(b){const c=a%b;a=b;b=c;}return a;}
 for(let n=2;n<=N;n++)for(let a=1;2*a<=n;a++)low[n]=Math.min(low[n],low[a]+low[n-a]+W[n-gcd(a,n-a)]);
 for(let n=N;n>=2;n--)for(let a=1;a<n;a++)out[a]=Math.min(out[a],out[n]+low[n-a]+W[n-gcd(a,n-a)]);
 const F=[null,[{s:0,k:0,m:1,t:[0,0]}],[{s:D,k:1,m:1,t:[0,D]}]],feeMemo=new Map();
 function ordinary(a,b,i,j,z){
  const key=((((a*25+b)*S+i)*S+j)*S+z);
  if(!feeMemo.has(key))feeMemo.set(key,api.fee(a,b,i,j,z));
  return feeMemo.get(key);
 }
 function guard(s){
  if(Date.now()-t0>57000||depth.size>14500||joinPairs>1500000||profileStates>40000)throw Error("bounded depth-two guard: "+s+" "+JSON.stringify({ms:Date.now()-t0,deepFees,joinPairs,profileStates}));
 }
 let proper=0;
 for(let n=3;n<=12;n++){
  let raw=0;const lim=C-out[n],g=new Map();
  for(let a=1;2*a<=n;a++){
   const b=n-a,w=W[n-gcd(a,b)],A=F[a],B=F[b];
   for(let i=0;i<A.length;i++){
    const first=a===b?i:0;if(A[i].s+B[first].s+w>lim)break;
    for(let j=first;j<B.length;j++){
     const x=A[i],y=B[j],s=x.s+y.s+w;if(s>lim)break;
     const k=x.k+y.k,m=a===b&&i===j?x.m*(x.m+1)/2:x.m*y.m;raw+=m;
     V.fill(Inf);
     for(let p=0;p<x.t.length;p+=2)for(let q=0;q<y.t.length;q+=2){
      const u=x.t[p],v=y.t[q],st=x.t[p+1]+y.t[q+1];if(st+w>lim)continue;
      for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){const h=st+ordinary(a,b,u,v,z),k=u+v+z;if(h<=lim&&h<V[k])V[k]=h;}
     }
     const t=[];for(let u=0;u<S;u++)if(V[u]!==Inf)t.push(u,V[u]);
     const sig=n===12?canonicalSig(a,b,x.k,y.k):null, key=k+"|"+s+"|"+t.join(",")+"|"+(sig?idSig(sig):"");
     if(g.has(key))g.get(key).m+=m;else g.set(key,{k,s,t,m,sig});
    }
   }
  }
  F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
  proper+=F[n].length;
  guard("proper");
 }
 const mid=F[12].filter(x=>x.k===4),oldSig={a:12,b:12,x:4,y:4},rootFeeW=W[12],P=[],unique=new Map();
 let raw=0,rawPh=0,old=0,tests=0;
 for(let i=0;i<mid.length;i++){
  const X=mid[i];if(X.s+X.s+rootFeeW>C)break;
  for(let j=i;j<mid.length;j++){
   const Y=mid[j];if(X.s+Y.s+rootFeeW>C)break;
   rawPh++;const mult=i===j?X.m*(X.m+1)/2:X.m*Y.m;raw+=mult;
   const states=[];
   for(let p=0;p<X.t.length;p+=2)for(let q=0;q<Y.t.length;q+=2){
    const i=X.t[p],j=Y.t[q],z=8-i-j;if(z<0||z>Math.min(12-2*i,12-2*j))continue;
    const sum=X.t[p+1]+Y.t[q+1];
    if(sum+ordinary(12,12,i,j,z)>C)continue;
    if(sum+oneFee(oldSig,12,12,i,j,z)>C)continue;
    states.push([sum,i,j,z]);
   }
   if(!states.length)continue;
   old+=mult;
   const [s,t]=orderedPair(X.sig,Y.sig),key=deepKey(s,t);
   if(!unique.has(key))unique.set(key,{idx:unique.size,s,t,key,m:0});
   const rec=unique.get(key);rec.m+=mult;
   P.push({rec,states,mult});
  }
 }
 if(old!==313||old*(old+1)/2!==49141)throw Error(JSON.stringify({old,raw,rawPh,proper,mid:mid.length,error:"old bin not reproduced"}));
 const records=[...unique.values()],G=Array.from({length:records.length},()=>new Float64Array(records.length));
 for(const p of P){
  for(const q of records){
   tests++;
   for(const [st,i,j,z]of p.states)if(st+twoFee(q.s,q.t,12,12,i,j,z)<=C){G[p.rec.idx][q.idx]+=p.mult;break;}
  }
  guard("root");
 }
 let pairs=0,bins=0,maxBin=0;const h=[];
 for(let i=0;i<records.length;i++)for(let j=i;j<records.length;j++){
  const p=G[i][j],q=G[j][i];if(!p||!q)continue;
  const n=i===j?p*(p+1)/2:p*q;pairs+=n;bins++;maxBin=Math.max(maxBin,n);h.push([i,j,p,q,n]);
 }
 return {raw,rawPh,proper,mid:mid.length,old,oldPairs:old*(old+1)/2,passingPhenotypes:P.length,records,tests,pairs,bins,maxBin,h,fees:stats(),ms:Date.now()-t0};
}
function stats(){return {splitTemplates,deepTemplates,deepFees,profileStates,joinPairs,ordinaryFree:api.stats()};}
return{canonicalSig,oneFee,twoFee,run,stats,orderedPair};

}
function screen(api,deep,sigs,expected,save,note){

const N=24,S=13,D=api.D,C=38*D,Inf=Infinity,t0=Date.now();
function gcd(a,b){while(b){const x=a%b;a=b;b=x;}return a;}
const W=Array.from({length:N},(_,k)=>api.curve(Array(k).fill(1).join(","))[0]);
const low=Array(N+1).fill(Inf),out=Array(N+1).fill(Inf);low[1]=0;out[N]=0;
for(let n=2;n<=N;n++)for(let a=1;2*a<=n;a++)low[n]=Math.min(low[n],low[a]+low[n-a]+W[n-gcd(a,n-a)]);
for(let n=N;n>=2;n--)for(let a=1;a<n;a++)out[a]=Math.min(out[a],out[n]+low[n-a]+W[n-gcd(a,n-a)]);
const adjacent=Array.from({length:sigs.length},()=>[]), need=Array.from({length:N},()=>Array(S).fill(false));
for(const [x,y]of expected){
 adjacent[x].push(y);if(x!==y)adjacent[y].push(x);
 for(const id of [x,y]){const s=sigs[id];need[s.a][s.x]=need[s.b][s.y]=true;}
}
const sigId=new Map(sigs.map((s,i)=>[[s.a,s.b,s.x,s.y].join(","),i]));
function kSig(s){return [s.a,s.b,s.x,s.y].join(",");}
function topSig(a,b,x,y){return deep.canonicalSig(a,b,x,y);}
const leaf={a:0,b:1,x:0,y:0},cherry={a:1,b:1,x:0,y:0};
const F=[null,[{s:0,k:0,m:1,t:[0,0],h:new Map([[kSig(leaf),[leaf,1]]])}],
 [{s:D,k:1,m:1,t:[0,D],h:new Map([[kSig(cherry),[cherry,1]]])}]];
const ordinaryCache=new Map(),V=new Float64Array(S),proper=[];
let histCells=2,rootPhenotypes=0,raw=0,dirRecords=0,dirMemberships=0,materialisedVariants=0,depthTests=0,variantUpdates=0,complete=false,lastBin=null;
let tally=[],excluded=0,coveredPre=0,coveredPost=0;
function budget(place){
 const d=deep.stats(),ms=Date.now()-t0;
 const state={place,ms,histCells,proper,raw,rootPhenotypes,dirRecords,dirMemberships,materialisedVariants,depthTests,variantUpdates,complete,lastBin,tally,excluded,coveredPre,coveredPost,conservativeRemaining:363503-excluded,fees:d};
 save(state);
 if(ms>87000||histCells>425000||dirRecords>45137||materialisedVariants>120000||depthTests>380000||variantUpdates>1500000||d.deepFees>52000||d.profileStates>90000||d.joinPairs>3000000)throw Error("bounded guard: "+place);
}
function ordinary(a,b,i,j,z){
 const k=((((a*25+b)*S+i)*S+j)*S+z);
 if(!ordinaryCache.has(k))ordinaryCache.set(k,api.fee(a,b,i,j,z));
 return ordinaryCache.get(k);
}
for(let n=3;n<N;n++){
 const lim=C-out[n],g=new Map();let raw=0;
 for(let a=1;2*a<=n;a++){
  const b=n-a,w=W[n-gcd(a,b)],L=F[a],R=F[b];
  for(let p=0;p<L.length;p++){
   const first=a===b?p:0;if(L[p].s+R[first].s+w>lim)break;
   for(let q=first;q<R.length;q++){
    const x=L[p],y=R[q],s=x.s+y.s+w;if(s>lim)break;
    const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m,k=x.k+y.k;raw+=mult;V.fill(Inf);
    for(let i=0;i<x.t.length;i+=2)for(let j=0;j<y.t.length;j+=2){
     const u=x.t[i],v=y.t[j],st=x.t[i+1]+y.t[j+1];
     if(st+w>lim)continue;
     for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){
      const t=st+ordinary(a,b,u,v,z),h=u+v+z;if(t<=lim&&t<V[h])V[h]=t;
     }
    }
    const t=[];for(let i=0;i<S;i++)if(V[i]!==Inf)t.push(i,V[i]);
    if(!t.length)throw Error("lost zero-state profile");
    const key=k+"|"+s+"|"+t.join(",");let e=g.get(key);
    if(!e){e={k,s,t,m:0,h:need[n][k]?new Map():null};g.set(key,e);}
    e.m+=mult;
    if(e.h){
     const sig=topSig(a,b,x.k,y.k),id=kSig(sig),old=e.h.get(id);
     if(old)old[1]+=mult;else{e.h.set(id,[sig,mult]);histCells++;}
    }
   }
  }
 }
 F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
 for(const p of F[n])if(p.h&&[...p.h.values()].reduce((s,[_,x])=>s+x,0)!==p.m)throw Error("child signature partition");
 proper.push([n,raw,F[n].length,histCells]);
 if(n>=18){note(proper.at(-1));budget("proper");}
}
const registry=[],rid=new Map(),buf=Array.from({length:sigs.length},()=>new Map());
function register(s,t){
 const [a,b]=deep.orderedPair(s,t),key=kSig(a)+"|"+kSig(b);
 if(rid.has(key))return rid.get(key);
 const id=registry.length;registry.push({a,b,key,id});rid.set(key,id);return id;
}
function variants(x,y,same){
 if(!x.h||!y.h)throw Error("baseline child lacks signature histogram");
 const A=[...x.h.values()],B=same?A:[...y.h.values()],m=new Map();
 for(let i=0;i<A.length;i++)for(let j=same?i:0;j<B.length;j++){
  const [s,p]=A[i],[t,q]=B[j],k=register(s,t),v=same&&i===j?p*(p+1)/2:p*q;
  m.set(k,(m.get(k)??0)+v);
 }
 return [...m];
}
for(let a=1;2*a<=N;a++){
 const b=N-a,w=W[N-gcd(a,b)],L=F[a],R=F[b];
 for(let p=0;p<L.length;p++){
  const first=a===b?p:0;if(L[p].s+R[first].s+w>C)break;
  for(let q=first;q<R.length;q++){
   const x=L[p],y=R[q];if(x.s+y.s+w>C)break;
   const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m;raw+=mult;rootPhenotypes++;
   if(rootPhenotypes%16000===0)budget("root provenance");
   const own=sigId.get(kSig(topSig(a,b,x.k,y.k))), neighbors=adjacent[own];
   if(!neighbors.length)continue;
   const eligible=Array(S).fill(false);
   for(const id of neighbors)eligible[sigs[id].k]=true;
   const rows=Array(S).fill(null);
   for(let i=0;i<x.t.length;i+=2)for(let j=0;j<y.t.length;j+=2){
    const u=x.t[i],v=y.t[j],st=x.t[i+1]+y.t[j+1];if(st+w>C)continue;
    for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){
     const k=u+v+z;if(!eligible[k]||st+ordinary(a,b,u,v,z)>C)continue;
     (rows[k]??(rows[k]=[])).push([st,u,v,z]);
    }
   }
   let vv=null;
   for(const other of neighbors){
    const s=sigs[other], row=rows[s.k];if(!row)continue;
    const good=row.filter(([st,i,j,z])=>st+deep.oneFee(s,a,b,i,j,z)<=C);
    if(!good.length)continue;
    if(!vv){vv=variants(x,y,a===b&&p===q);materialisedVariants+=vv.length;
     if(vv.reduce((v,[_,c])=>v+c,0)!==mult)throw Error("bad exact root variant weights");
    }
    const d=buf[own].get(other)??{recs:[],pool:new Set(),n:0};buf[own].set(other,d);
    d.recs.push({a,b,row:good,vv});
    for(const [i,m]of vv)d.pool.add(i);
    d.n+=mult;dirRecords++;dirMemberships+=mult;
   }
  }
 }
 if(a>=8){note({a,rootPhenotypes,dirs:dirRecords,membership:dirMemberships});budget("root split");}
}
if(raw!==2692465||dirMemberships!==45137)throw Error("whole-front old shape or directed-member census");
for(const [x,y,p,q]of expected)if(buf[x].get(y)?.n!==p||buf[y].get(x)?.n!==q)throw Error(JSON.stringify({error:"old unmasked bin",x,y,p,q,found:[buf[x].get(y)?.n,buf[y].get(x)?.n]}));
complete=true;
const ordered=expected.slice().sort((a,b)=>b[4]-a[4]),est=ordered.reduce((s,[x,y])=>{
 const L=buf[x].get(y),R=buf[y].get(x);
 return s+L.recs.length*R.pool.size+(x===y?0:R.recs.length*L.pool.size);
},0);
note({baseline:true,directedPools:expected.length,workEstimate:est,histCells,rootPhenotypes,dirRecords,dirMemberships,depthSignatures:registry.length,materialisedVariants});
budget("baseline complete");
const MOD=8192;
if(registry.length>=MOD)throw Error("signature index bound exceeded");
function evaluate(A,B){
 const values=new Map();
 for(const v of A.recs)for(const target of B.pool){
  depthTests++;if(depthTests%2000===0)budget("directional deep evaluation");
  const o=registry[target];let ok=false;
  for(const [st,i,j,z]of v.row){
   if(st+deep.twoFee(o.a,o.b,v.a,v.b,i,j,z)<=C){ok=true;break;}
  }
  if(ok)for(const [self,m]of v.vv){
   const k=self*MOD+target;values.set(k,(values.get(k)??0)+m);variantUpdates++;
  }
 }
 return values;
}
let stop=null;
for(const [x,y,p,q,pre]of ordered){
 lastBin=[x,y,pre];
 try{
  budget("begin bin");
  const l=buf[x].get(y),r=buf[y].get(x),L=evaluate(l,r),R=x===y?L:evaluate(r,l);
  let after=0,bins=0,max=0;
  for(const [id,n]of L){
   const a=Math.floor(id/MOD),b=id%MOD;if(x===y&&b<a)continue;
   const q=R.get(b*MOD+a)??0;if(!q)continue;
   const k=x===y&&a===b?n*(n+1)/2:n*q;
   after+=k;max=Math.max(max,k);bins++;
  }
  if(after>pre)throw Error("more pairs after refinement");
  tally.push({x,y,pre,after,bins,max,first:[l.recs.length,l.pool.size],second:[r.recs.length,r.pool.size]});
  excluded+=pre-after;coveredPre+=pre;coveredPost+=after;
  if(tally.length<=5||tally.length%25===0)note({tested:tally.length,tally:tally.at(-1),remainingBound:363503-excluded});
  budget("completed bin");
 }catch(e){if(!String(e.message).startsWith("bounded guard"))throw e;stop=e.message;break;}
}
return {complete,stop,tally,excluded,coveredPre,coveredPost,remainingUpper:363503-excluded,depthTests,est,rootPhenotypes,histCells,pools:registry.length,dirRecords,dirMemberships,materialisedVariants,variantUpdates,fees:deep.stats(),ms:Date.now()-t0};

}
function matched(api,deep,literal,w){

const D=api.D;
function info(x){
 if(x===null||Number.isInteger(x))return {n:1,k:0,sig:{a:0,b:1,x:0,y:0}};
 let a=info(x[0]),b=info(x[1]);if(a.n>b.n||a.n===b.n&&a.k>b.k){const q=a;a=b;b=q;}
 const k=a.n+b.n===2?1:a.k+b.k;
 return{a,b,n:a.n+b.n,k,sig:{a:a.n,b:b.n,x:a.k,y:b.k}};
}
const all=[[],[null]], result={shapes:0,colourings:0,templates:0,depthImproves:0,exactMatches:0},C=40*D;
let strongest=null;
for(let n=2;n<=8;n++){
 all[n]=[];
 for(let a=1;a*2<=n;a++){const b=n-a;for(let i=0;i<all[a].length;i++)for(let j=a===b?i:0;j<all[b].length;j++)all[n].push([all[a][i],all[b][j]]);}
 if(n<=2)continue;
 for(const shape of all[n]){
  const t=info(shape), P=new Map();
  const [s,u]=deep.orderedPair(t.a.sig,t.b.sig);
  for(let w=1;w<(1<<n)-1;w++){
   let q=0,i=0,j=0,z=0;const terms=[];
   function walk(T){
    if(T.n===1){const r=w>>q++&1;return[r,1-r];}
    if(T.n===2){const r=(w>>q&1)+(w>>(q+1)&1);q+=2;if(r===2)i++;else if(r===0)j++;else z++;return[r,2-r];}
    const[a,b]=walk(T.a),[c,d]=walk(T.b),v=a*d-b*c;if(v)terms.push(v);return[a+c,b+d];
   }
   const[a,b]=walk(t),key=[a,b,i,j,z].join(",");
   let sum=0;
   for(let y=0;y<1<<terms.length;y++)sum+=Math.abs(terms.reduce((s,k,h)=>s+k*(y>>h&1?1:-1),0));
   const v=z*D+sum*D/(1<<terms.length);
   if(v<(P.get(key)??Infinity))P.set(key,v);result.colourings++;
  }
  for(const [k,v]of P){
   const [a,b,i,j,z]=k.split(",").map(Number),x=deep.oneFee(t.sig,a,b,i,j,z),y=deep.twoFee(s,u,a,b,i,j,z);
   if(!(x<=y&&y<=v))throw Error(JSON.stringify({t,s,u,k,x,y,v}));
   result.templates++;if(x<y)result.depthImproves++;if(y===v)result.exactMatches++;
   const g=(y-x)/D;if(!strongest||g>strongest.gain)strongest={n,a,b,i,j,z,one:x/D,two:y/D,fixed:v/D,gain:g};
  }
  result.shapes++;
 }
}
const cache=new Map();
function free(t){
 if(t.n<=2)return new Map([[0,(t.n-1)*D]]);
 const k=JSON.stringify(t);if(cache.has(k))return cache.get(k);
 const a=t.a,b=t.b,x=free(a),y=free(b),r=new Map();
 for(const[i,u]of x)for(const[j,v]of y)for(let z=0;z<=Math.min(a.n-2*i,b.n-2*j);z++){
  const p=u+v+api.fee(a.n,b.n,i,j,z),q=i+j+z;if(p<=C&&p<(r.get(q)??Infinity))r.set(q,p);
 }
 cache.set(k,r);return r;
}
function bound(L,R){
 let one=Infinity,two=Infinity;
 const [s,t]=deep.orderedPair(L.a.sig,L.b.sig),a=R.a.n,b=R.b.n;
 for(const[i,x]of free(R.a))for(const[j,y]of free(R.b)){
  const z=L.k-i-j;if(z<0||z>Math.min(a-2*i,b-2*j))continue;
  one=Math.min(one,x+y+deep.oneFee(L.sig,a,b,i,j,z));
  two=Math.min(two,x+y+deep.twoFee(s,t,a,b,i,j,z));
 }
 if(!(one<=two&&two<=C))throw Error("lost the n24 positive witness");
 return {one:one/D,two:two/D};
}
const L=info(w[0]),R=info(w[1]),exact=literal.check(w[0],w[1],24);
if(exact.exact!==40||exact.common!==0)throw Error("n24 witness changed");
return {small:result,strongest,positive:[bound(L,R),bound(R,L)],witnessAgreement:exact.exact,witnessCrossing:(276-exact.exact)/2};

}
function matrixControls(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return {check};
}
function histTest(){

const B=[[],[null]];
function info(s){
 if(s===null)return {n:1,k:0,key:"0,1,0,0"};
 let a=info(s[0]),b=info(s[1]);if(a.n>b.n||a.n===b.n&&a.k>b.k){const p=a;a=b;b=p;}
 return {a,b,n:a.n+b.n,k:a.n+b.n===2?1:a.k+b.k,key:[a.n,b.n,a.k,b.k].join(",")};
}
function deepKey(p,q){return p<q?p+"|"+q:q+"|"+p;}
let shapes=0, groups=0, cells=0,cases=[];const hist=[[],[new Map([["0,1,0,0",1]])]];
for(let n=2;n<=10;n++){
 const roots=[];
 for(let a=1;2*a<=n;a++){const b=n-a;for(let i=0;i<B[a].length;i++)for(let j=a===b?i:0;j<B[b].length;j++)roots.push([B[a][i],B[b][j]]);}
 B.push(roots);
 let A=new Map(),h=Array(n+1).fill(null),V=new Map();
 for(const t of roots){
  const U=info(t),{a,b}=U,
    key=deepKey(a.key,b.key), group=A.get(U.key)??new Map();
  group.set(key,(group.get(key)??0)+1);A.set(U.key,group);
  const p=h[U.k]??(h[U.k]=new Map());p.set(U.key,(p.get(U.key)??0)+1);shapes++;
 }
 hist[n]=h;
 for(let a=1;2*a<=n;a++)for(let p=0;p<hist[a].length;p++)for(let q=0;q<hist[n-a].length;q++){
  const b=n-a;if(a===b&&p>q)continue;
  const X=hist[a][p],Y=hist[b][q];if(!X||!Y)continue;
  const s=[a,b,p,q].join(","),g=A.get(s),v=V.get(s)??new Map();
  const L=[...X],same=a===b&&p===q,R=same?L:[...Y];
  for(let i=0;i<L.length;i++)for(let j=same?i:0;j<R.length;j++){
   const [l,u]=L[i],[r,w]=R[j],m=deepKey(l,r),wt=same&&i===j?u*(u+1)/2:u*w;
   v.set(m,(v.get(m)??0)+wt);
  }
  V.set(s,v);
  if(!g)throw Error("new unexpected ordinary signature");
 }
 if(V.size!==A.size)throw Error("missing literal ordinary-signature group");
 for(const [s,m]of V){
  const g=A.get(s);if(g.size!==m.size)throw Error("variant cell counts differ");
  for(const [t,c]of m)if(g.get(t)!==c)throw Error("wrong exact depth variant multiplicity");
  groups++;cells+=m.size;
 }
 cases.push([n,roots.length,V.size]);
}
return {shapes,groups,cells,cases};

}
const sigs=[[1,23,0,1],[1,23,0,2],[1,23,0,3],[1,23,0,4],[1,23,0,5],[1,23,0,6],[1,23,0,7],[1,23,0,8],[1,23,0,9],[1,23,0,10],[1,23,0,11],[2,22,1,1],[2,22,1,2],[2,22,1,3],[2,22,1,4],[2,22,1,5],[2,22,1,6],[2,22,1,7],[2,22,1,8],[2,22,1,9],[2,22,1,10],[2,22,1,11],[3,21,1,1],[3,21,1,2],[3,21,1,3],[3,21,1,4],[3,21,1,5],[3,21,1,6],[3,21,1,7],[3,21,1,8],[3,21,1,9],[3,21,1,10],[4,20,1,1],[4,20,1,2],[4,20,1,3],[4,20,1,4],[4,20,1,5],[4,20,1,6],[4,20,1,7],[4,20,1,8],[4,20,1,9],[4,20,1,10],[4,20,2,1],[4,20,2,2],[4,20,2,3],[4,20,2,4],[4,20,2,5],[4,20,2,6],[4,20,2,7],[4,20,2,8],[4,20,2,9],[4,20,2,10],[5,19,1,1],[5,19,1,2],[5,19,1,3],[5,19,1,4],[5,19,1,5],[5,19,1,6],[5,19,1,7],[5,19,1,8],[5,19,1,9],[5,19,2,1],[5,19,2,2],[5,19,2,3],[5,19,2,4],[5,19,2,5],[5,19,2,6],[5,19,2,7],[5,19,2,8],[5,19,2,9],[6,18,1,1],[6,18,1,2],[6,18,1,3],[6,18,1,4],[6,18,1,5],[6,18,1,6],[6,18,1,7],[6,18,1,8],[6,18,1,9],[6,18,2,1],[6,18,2,2],[6,18,2,3],[6,18,2,4],[6,18,2,5],[6,18,2,6],[6,18,2,7],[6,18,2,8],[6,18,2,9],[6,18,3,1],[6,18,3,2],[6,18,3,3],[6,18,3,4],[6,18,3,5],[6,18,3,6],[6,18,3,7],[6,18,3,8],[6,18,3,9],[7,17,1,1],[7,17,1,2],[7,17,1,3],[7,17,1,4],[7,17,1,5],[7,17,1,6],[7,17,1,7],[7,17,1,8],[7,17,2,1],[7,17,2,2],[7,17,2,3],[7,17,2,4],[7,17,2,5],[7,17,2,6],[7,17,2,7],[7,17,2,8],[7,17,3,1],[7,17,3,2],[7,17,3,3],[7,17,3,4],[7,17,3,5],[7,17,3,6],[7,17,3,7],[7,17,3,8],[8,16,1,1],[8,16,1,2],[8,16,1,3],[8,16,1,4],[8,16,1,5],[8,16,1,6],[8,16,1,7],[8,16,1,8],[8,16,2,1],[8,16,2,2],[8,16,2,3],[8,16,2,4],[8,16,2,5],[8,16,2,6],[8,16,2,7],[8,16,2,8],[8,16,3,1],[8,16,3,2],[8,16,3,3],[8,16,3,4],[8,16,3,5],[8,16,3,6],[8,16,3,7],[8,16,3,8],[8,16,4,1],[8,16,4,2],[8,16,4,3],[8,16,4,4],[8,16,4,5],[8,16,4,6],[8,16,4,7],[8,16,4,8],[9,15,1,1],[9,15,1,2],[9,15,1,3],[9,15,1,4],[9,15,1,5],[9,15,1,6],[9,15,1,7],[9,15,2,1],[9,15,2,2],[9,15,2,3],[9,15,2,4],[9,15,2,5],[9,15,2,6],[9,15,2,7],[9,15,3,1],[9,15,3,2],[9,15,3,3],[9,15,3,4],[9,15,3,5],[9,15,3,6],[9,15,3,7],[9,15,4,1],[9,15,4,2],[9,15,4,3],[9,15,4,4],[9,15,4,5],[9,15,4,6],[9,15,4,7],[10,14,1,1],[10,14,1,2],[10,14,1,3],[10,14,1,4],[10,14,1,5],[10,14,1,6],[10,14,1,7],[10,14,2,1],[10,14,2,2],[10,14,2,3],[10,14,2,4],[10,14,2,5],[10,14,2,6],[10,14,2,7],[10,14,3,1],[10,14,3,2],[10,14,3,3],[10,14,3,4],[10,14,3,5],[10,14,3,6],[10,14,3,7],[10,14,4,1],[10,14,4,2],[10,14,4,3],[10,14,4,4],[10,14,4,5],[10,14,4,6],[10,14,4,7],[10,14,5,1],[10,14,5,2],[10,14,5,3],[10,14,5,4],[10,14,5,5],[10,14,5,6],[10,14,5,7],[11,13,1,1],[11,13,1,2],[11,13,1,3],[11,13,1,4],[11,13,1,5],[11,13,1,6],[11,13,2,1],[11,13,2,2],[11,13,2,3],[11,13,2,4],[11,13,2,5],[11,13,2,6],[11,13,3,1],[11,13,3,2],[11,13,3,3],[11,13,3,4],[11,13,3,5],[11,13,3,6],[11,13,4,1],[11,13,4,2],[11,13,4,3],[11,13,4,4],[11,13,4,5],[11,13,4,6],[11,13,5,1],[11,13,5,2],[11,13,5,3],[11,13,5,4],[11,13,5,5],[11,13,5,6],[12,12,1,1],[12,12,1,2],[12,12,1,3],[12,12,1,4],[12,12,1,5],[12,12,1,6],[12,12,2,2],[12,12,2,3],[12,12,2,4],[12,12,2,5],[12,12,2,6],[12,12,3,3],[12,12,3,4],[12,12,3,5],[12,12,3,6],[12,12,4,4],[12,12,4,5],[12,12,4,6],[12,12,5,5],[12,12,5,6],[12,12,6,6]].map(([a,b,x,y],idx)=>({a,b,x,y,k:x+y,idx}));
const expected=[[28,132,3,1,3],[36,253,8,2,16],[37,254,12,2,24],[37,257,12,7,84],[38,254,76,1,76],[38,257,76,3,228],[39,258,5,2,10],[45,253,1,2,2],[46,254,3,2,6],[46,257,3,7,21],[47,254,49,1,49],[47,257,49,3,147],[48,258,8,2,16],[49,261,1,10,10],[50,261,1,1,1],[51,261,3,1,3],[74,132,1,29,29],[74,253,19,2,38],[74,257,1,65,65],[75,132,30,3,90],[75,133,2,32,64],[75,140,2,16,32],[75,254,18,2,36],[75,257,30,7,210],[75,258,2,213,426],[76,254,40,1,40],[76,257,102,3,306],[76,258,3,49,147],[77,258,4,2,8],[82,132,2,29,58],[82,253,32,2,64],[82,257,2,65,130],[83,132,145,3,435],[83,133,6,32,192],[83,140,6,16,96],[83,254,79,2,158],[83,255,2,4,8],[83,257,145,7,1015],[83,258,6,213,1278],[84,132,1180,1,1180],[84,133,89,3,267],[84,134,2,29,58],[84,140,89,2,178],[84,141,2,29,58],[84,148,2,6,12],[84,254,591,1,591],[84,255,46,1,46],[84,256,2,2,4],[84,257,1180,3,3540],[84,258,89,49,4361],[84,259,2,85,170],[84,261,2,313,626],[85,258,224,2,448],[85,259,8,6,48],[85,261,8,43,344],[86,261,15,10,150],[87,261,6,1,6],[91,132,2,1,2],[91,257,2,7,14],[92,254,57,1,57],[92,255,2,1,2],[92,257,104,3,312],[92,258,6,49,294],[93,258,60,2,120],[93,259,2,6,12],[93,261,2,43,86],[94,261,8,10,80],[95,261,14,1,14],[96,261,5,1,5],[124,253,1,13,13],[125,253,3,2,6],[126,254,4,2,8],[126,257,4,7,28],[127,254,7,1,7],[127,257,7,3,21],[128,258,1,2,2],[131,253,2,13,26],[132,164,3,21,63],[132,169,29,1,29],[132,170,3,44,132],[132,171,1,518,518],[132,176,1,1,1],[132,253,135,2,270],[132,254,29,22,638],[132,255,1,35,35],[132,257,29,65,1885],[132,258,3,1027,3081],[132,261,1,2743,2743],[133,170,32,1,32],[133,171,3,62,186],[133,254,337,2,674],[133,255,3,4,12],[133,257,337,7,2359],[133,258,32,213,6816],[133,261,3,766,2298],[134,171,29,2,58],[134,254,929,1,929],[134,255,30,1,30],[134,257,929,3,2787],[134,258,126,49,6174],[134,259,2,85,170],[134,261,29,313,9077],[135,258,152,2,304],[135,259,5,6,30],[135,261,43,43,1849],[136,261,22,10,220],[136,262,1,34,34],[139,253,6,2,12],[140,170,16,1,16],[140,171,2,62,124],[140,254,138,2,276],[140,255,2,4,8],[140,257,138,7,966],[140,258,16,213,3408],[140,261,2,766,1532],[141,171,29,2,58],[141,254,1302,1,1302],[141,255,31,1,31],[141,257,1302,3,3906],[141,258,157,49,7693],[141,259,1,85,85],[141,261,29,313,9077],[142,258,595,2,1190],[142,259,15,6,90],[142,261,142,43,6106],[143,261,163,10,1630],[143,262,1,34,34],[144,261,52,1,52],[144,262,4,1,4],[147,254,3,2,6],[147,257,3,7,21],[148,254,156,1,156],[148,255,6,1,6],[148,257,156,3,468],[148,258,19,49,931],[148,259,1,85,85],[148,261,6,313,1878],[149,258,240,2,480],[149,259,6,6,36],[149,261,55,43,2365],[150,261,187,10,1870],[150,262,2,34,68],[151,261,145,1,145],[151,262,4,1,4],[152,261,20,1,20],[152,262,4,1,4],[152,263,1,2,2],[152,264,1,1,1],[191,253,30,2,60],[191,254,4,22,88],[191,257,4,65,260],[192,254,22,2,44],[192,257,22,7,154],[193,254,40,1,40],[193,255,2,1,2],[193,257,40,3,120],[193,258,2,49,98],[194,258,1,2,2],[197,253,12,2,24],[198,254,65,2,130],[198,257,65,7,455],[199,254,371,1,371],[199,255,11,1,11],[199,257,371,3,1113],[199,258,11,49,539],[200,258,45,2,90],[200,259,1,6,6],[200,261,1,43,43],[201,261,1,10,10],[204,254,2,2,4],[204,257,2,7,14],[205,254,272,1,272],[205,255,16,1,16],[205,257,272,3,816],[205,258,16,49,784],[206,258,116,2,232],[206,259,1,6,6],[206,261,1,43,43],[207,261,14,10,140],[208,261,8,1,8],[211,254,4,1,4],[211,257,4,3,12],[212,258,8,2,16],[213,261,2,10,20],[214,261,8,1,8],[215,261,2,1,2],[252,252,1,1,1],[253,253,13,13,91],[253,254,2,93,186],[253,257,2,228,456],[254,254,22,22,253],[254,255,2,35,70],[254,256,1,15,15],[254,257,22,65,1430],[254,258,2,1027,2054],[254,259,1,1154,1154],[254,261,1,2743,2743],[255,255,4,4,10],[255,256,1,2,2],[255,257,35,7,245],[255,258,4,213,852],[255,259,1,261,261],[255,261,1,766,766],[256,256,2,2,3],[256,257,15,3,45],[256,258,2,49,98],[256,259,2,85,170],[256,261,2,313,626],[257,257,65,65,2145],[257,258,7,1027,7189],[257,259,3,1154,3462],[257,261,3,2743,8229],[258,258,213,213,22791],[258,259,49,261,12789],[258,260,2,97,194],[258,261,49,766,37534],[258,262,2,1727,3454],[259,259,85,85,3655],[259,260,6,46,276],[259,261,85,313,26605],[259,262,6,759,4554],[260,260,5,5,15],[260,261,46,43,1978],[260,262,5,109,545],[260,263,2,70,140],[260,264,2,86,172],[261,261,313,313,49141],[261,262,43,759,32637],[261,263,10,239,2390],[261,264,10,456,4560],[261,265,1,216,216],[261,266,1,17,17],[262,262,109,109,5995],[262,263,34,70,2380],[262,264,34,86,2924],[262,265,1,86,86],[262,266,1,10,10],[263,263,23,23,276],[263,264,23,27,621],[263,265,2,37,74],[263,266,2,7,14],[264,264,27,27,378],[264,265,1,37,37],[264,266,1,7,7],[265,265,4,4,10],[265,266,4,3,12],[266,266,3,3,6]];
const w=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]];
if(process.argv[2]!=="--controls-only"){
 const a=fees(38),deep=library(a);let checkpoint;
 try{
  const r=screen(a,deep,sigs,expected,x=>{checkpoint=x;},()=>{});
  if(r.stop){console.log(JSON.stringify({boundedPartial:r}));}
  else{
   if(!r.complete||r.tally.length!==247||r.coveredPre!==363503||r.remainingUpper!==118097||r.tally[0].pre!==49141||r.tally[0].after!==14028||r.depthTests!==78138)throw Error("whole-front census changed");
   console.log(JSON.stringify({coverage:r.tally.length,before:r.coveredPre,remaining:r.remainingUpper,tests:r.depthTests,largest:r.tally.slice().sort((a,b)=>b.after-a.after).slice(0,5),ms:r.ms}));
  }
 }catch(e){if(!String(e.message).startsWith("bounded guard"))throw e;console.log(JSON.stringify({checkpoint,boundedBeforeFullScreen:true}));}
}
const a=fees(40),c=matched(a,library(a),matrixControls(a),w),h=histTest();
if(c.small.shapes!==46||c.small.colourings!==7724||c.small.templates!==955||c.witnessAgreement!==40||c.positive[0].two!==37.75||c.positive[1].two!==34.875||h.shapes!==191||h.groups!==64||h.cells!==118)throw Error("matched controls changed");
console.log(JSON.stringify({hist:h,positive:c.positive,small:c.small,witnessAgreement:c.witnessAgreement}));
```

<!-- stage: root -->
```javascript

function fee(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function projected(api){

const D=api.D,Inf=Infinity;let splitTemplates=0,deepTemplates=0,deepFees=0,profileStates=0,joinPairs=0;
const childCache=new Map(), scalar=new Map(), depth=new Map();
function idSig(s){return [s.a,s.b,s.x,s.y].join(",");}
function canonicalSig(a,b,x,y){if(a===b&&x>y){const q=x;x=y;y=q;}return {a,b,x,y};}
function childId(s){return idSig(s);}
function orderedPair(s,t){return childId(s)<=childId(t)?[s,t]:[t,s];}
function deepKey(s,t){return [childId(s),childId(t)].join("|");}
function sigK(s){return s.a+s.b===2?1:s.x+s.y;}
function totals(p){return[p[0]+2*p[1]+p[4],p[2]+2*p[3]+p[4]];}
function partitions(v,childN,childK,visit){
 const[R,I,B,J,Z]=v, slots=childN-2*childK,[ar,ab]=totals(v);
 for(let p=0;p<=I;p++)for(let q=0;q<=J;q++){
  const z=childK-p-q;if(z<0||z>Z)continue;
  for(let r=Math.max(0,slots-B);r<=Math.min(slots,R);r++){
   const u=slots-r,A=[r,p,u,q,z],B1=[R-r,I-p,B-u,J-q,Z-z],rr=r+2*p+z,bb=u+2*q+z;
   visit(A,B1,Math.abs(rr*ab-bb*ar));
  }
 }
}
function profile(s,v){
 if(s.a===0||s.a+s.b===2)return [""];
 const key=childId(s)+"/"+api.ak(v);if(childCache.has(key))return childCache.get(key);
 const [a,b]=totals(v);if(!a||!b)return [""];
 const out=new Set();
 partitions(v,s.a,s.x,(A,B,d)=>{
  for(const x of api.free(A))for(const y of api.free(B)){out.add(api.join(x,y,d));joinPairs++;}
 });
 if(!out.size)throw Error("invalid second-level child assignment");
 const z=api.retain(out);childCache.set(key,z);profileStates++;return z;
}
function oneFee(S,a,b,i,j,z){
 const key=idSig(S)+"/"+[a,b,i,j,z].join(",");
 if(scalar.has(key))return scalar.get(key);
 const v=[a-2*i-z,i,b-2*j-z,j,z];let m=Inf;
 partitions(v,S.a,S.x,(A,B,d)=>{
  splitTemplates++;
  for(const x of api.free(A))for(const y of api.free(B))m=Math.min(m,z*D+api.curve(api.join(x,y,d))[0]);
 });
 if(!Number.isFinite(m))throw Error("one-level assignment unexpectedly empty");
 scalar.set(key,m);return m;
}
function twoFee(s,t,a,b,i,j,z){
 const key=deepKey(s,t)+"/"+[a,b,i,j,z].join(",");
 if(depth.has(key))return depth.get(key);
 const v=[a-2*i-z,i,b-2*j-z,j,z];let m=Inf;
 partitions(v,s.a+s.b,sigK(s),(A,B,d)=>{
  deepTemplates++;for(const x of profile(s,A))for(const y of profile(t,B))m=Math.min(m,z*D+api.curve(api.join(x,y,d))[0]);
 });
 if(!Number.isFinite(m)||m<oneFee({a:s.a+s.b,b:t.a+t.b,x:sigK(s),y:sigK(t)},a,b,i,j,z))throw Error("second-level fee floor or coverage");
 deepFees++;depth.set(key,m);return m;
}
function run(){
 const N=24,C=38*D,S=13,t0=Date.now(),W=Array.from({length:N},(_,k)=>api.curve(Array(k).fill(1).join(","))[0]),V=new Float64Array(S);
 const low=Array(N+1).fill(Inf),out=Array(N+1).fill(Inf);low[1]=0;out[N]=0;
 function gcd(a,b){while(b){const c=a%b;a=b;b=c;}return a;}
 for(let n=2;n<=N;n++)for(let a=1;2*a<=n;a++)low[n]=Math.min(low[n],low[a]+low[n-a]+W[n-gcd(a,n-a)]);
 for(let n=N;n>=2;n--)for(let a=1;a<n;a++)out[a]=Math.min(out[a],out[n]+low[n-a]+W[n-gcd(a,n-a)]);
 const F=[null,[{s:0,k:0,m:1,t:[0,0]}],[{s:D,k:1,m:1,t:[0,D]}]],feeMemo=new Map();
 function ordinary(a,b,i,j,z){
  const key=((((a*25+b)*S+i)*S+j)*S+z);
  if(!feeMemo.has(key))feeMemo.set(key,api.fee(a,b,i,j,z));
  return feeMemo.get(key);
 }
 function guard(s){
  if(Date.now()-t0>57000||depth.size>14500||joinPairs>1500000||profileStates>40000)throw Error("bounded depth-two guard: "+s+" "+JSON.stringify({ms:Date.now()-t0,deepFees,joinPairs,profileStates}));
 }
 let proper=0;
 for(let n=3;n<=12;n++){
  let raw=0;const lim=C-out[n],g=new Map();
  for(let a=1;2*a<=n;a++){
   const b=n-a,w=W[n-gcd(a,b)],A=F[a],B=F[b];
   for(let i=0;i<A.length;i++){
    const first=a===b?i:0;if(A[i].s+B[first].s+w>lim)break;
    for(let j=first;j<B.length;j++){
     const x=A[i],y=B[j],s=x.s+y.s+w;if(s>lim)break;
     const k=x.k+y.k,m=a===b&&i===j?x.m*(x.m+1)/2:x.m*y.m;raw+=m;
     V.fill(Inf);
     for(let p=0;p<x.t.length;p+=2)for(let q=0;q<y.t.length;q+=2){
      const u=x.t[p],v=y.t[q],st=x.t[p+1]+y.t[q+1];if(st+w>lim)continue;
      for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){const h=st+ordinary(a,b,u,v,z),k=u+v+z;if(h<=lim&&h<V[k])V[k]=h;}
     }
     const t=[];for(let u=0;u<S;u++)if(V[u]!==Inf)t.push(u,V[u]);
     const sig=n===12?canonicalSig(a,b,x.k,y.k):null, key=k+"|"+s+"|"+t.join(",")+"|"+(sig?idSig(sig):"");
     if(g.has(key))g.get(key).m+=m;else g.set(key,{k,s,t,m,sig});
    }
   }
  }
  F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
  proper+=F[n].length;
  guard("proper");
 }
 const mid=F[12].filter(x=>x.k===4),oldSig={a:12,b:12,x:4,y:4},rootFeeW=W[12],P=[],unique=new Map();
 let raw=0,rawPh=0,old=0,tests=0;
 for(let i=0;i<mid.length;i++){
  const X=mid[i];if(X.s+X.s+rootFeeW>C)break;
  for(let j=i;j<mid.length;j++){
   const Y=mid[j];if(X.s+Y.s+rootFeeW>C)break;
   rawPh++;const mult=i===j?X.m*(X.m+1)/2:X.m*Y.m;raw+=mult;
   const states=[];
   for(let p=0;p<X.t.length;p+=2)for(let q=0;q<Y.t.length;q+=2){
    const i=X.t[p],j=Y.t[q],z=8-i-j;if(z<0||z>Math.min(12-2*i,12-2*j))continue;
    const sum=X.t[p+1]+Y.t[q+1];
    if(sum+ordinary(12,12,i,j,z)>C)continue;
    if(sum+oneFee(oldSig,12,12,i,j,z)>C)continue;
    states.push([sum,i,j,z]);
   }
   if(!states.length)continue;
   old+=mult;
   const [s,t]=orderedPair(X.sig,Y.sig),key=deepKey(s,t);
   if(!unique.has(key))unique.set(key,{idx:unique.size,s,t,key,m:0});
   const rec=unique.get(key);rec.m+=mult;
   P.push({rec,states,mult});
  }
 }
 if(old!==313||old*(old+1)/2!==49141)throw Error(JSON.stringify({old,raw,rawPh,proper,mid:mid.length,error:"old bin not reproduced"}));
 const records=[...unique.values()],G=Array.from({length:records.length},()=>new Float64Array(records.length));
 for(const p of P){
  for(const q of records){
   tests++;
   for(const [st,i,j,z]of p.states)if(st+twoFee(q.s,q.t,12,12,i,j,z)<=C){G[p.rec.idx][q.idx]+=p.mult;break;}
  }
  guard("root");
 }
 let pairs=0,bins=0,maxBin=0;const h=[];
 for(let i=0;i<records.length;i++)for(let j=i;j<records.length;j++){
  const p=G[i][j],q=G[j][i];if(!p||!q)continue;
  const n=i===j?p*(p+1)/2:p*q;pairs+=n;bins++;maxBin=Math.max(maxBin,n);h.push([i,j,p,q,n]);
 }
 return {raw,rawPh,proper,mid:mid.length,old,oldPairs:old*(old+1)/2,passingPhenotypes:P.length,records,tests,pairs,bins,maxBin,h,fees:stats(),ms:Date.now()-t0};
}
function stats(){return {splitTemplates,deepTemplates,deepFees,profileStates,joinPairs,ordinaryFree:api.stats()};}
return{canonicalSig,oneFee,twoFee,run,stats,orderedPair};

}
function shapeInfo(api){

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
function exactProfile(api,shape){

const {D,C,curve,fee,join,retain,ak}=api,F=new Map();
let calls=0,joins=0;
const vecs=[[1,0],[2,0],[0,1],[0,2],[1,1]];
const totals=([x,y,u,v,z])=>[x+2*y+z,u+2*v+z];
function compatible(t,[x,y,u,v,z]){return y+v+z===t.c&&x+u===t.n-2*t.c;}
function fixed(t,v){
 if(!compatible(t,v))return [];
 if(t.n<=2)return [""];
 const key=t.id+"|"+ak(v);
 if(F.has(key))return F.get(key);
 const [X,Y,U,V,Z]=v,[r,b]=totals(v),a=t.a,d=t.b,values=new Set();
 for(let x=0;x<=X;x++)for(let y=0;y<=Y;y++)for(let u=0;u<=U;u++)for(let w=0;w<=V;w++)for(let z=0;z<=Z;z++){
  const p=[x,y,u,w,z], q=[X-x,Y-y,U-u,V-w,Z-z];
  if(!compatible(a,p)||!compatible(d,q)||a.id===d.id&&ak(p)>ak(q))continue;
  const [h,j]=totals(p), det=Math.abs(h*b-j*r);
  for(const l of fixed(a,p))for(const m of fixed(d,q)){values.add(join(l,m,det));joins++;}
 }
 const q=retain(values);F.set(key,q);calls++;return q;
}
function rootBound(left,right,common){
 const a=right.a,b=right.b, L=shape.second(a,true),R=shape.second(b,true);
 let best=Infinity,oldBest=Infinity,used=0,strict=0;
 for(let x=0;x<L.length;x+=3)for(let y=0;y<R.length;y+=3){
  const c=L[x],e=L[x+1],d=R[y],g=R[y+1];
  if(c+d!==common)continue;
  const i=c+e,j=d+g,z=left.c-i-j;
  if(z<0||z>Math.min(a.n-2*i,b.n-2*j))continue;
  const old=fee(a.n,b.n,i,j,z),rootMin=L[x+2]+R[y+2];
  oldBest=Math.min(oldBest,rootMin+old);
  if(rootMin+old>C)continue;
  const v=[a.n-2*i-z,i,b.n-2*j-z,j,z],w=z*D+Math.min(...fixed(left,v).map(p=>curve(p)[0]));
  if(w<old)throw Error("not a strengthening");
  used++;if(w>old)strict++;
  best=Math.min(best,rootMin+w);
 }
 return {score:best/D,old:oldBest/D,used,strict};
}
function asShape(x){if(Number.isInteger(x))return{n:1,id:0};const a=asShape(x[0]),b=asShape(x[1]);return{n:a.n+b.n,id:1+2*a.id+2**(2*a.n)*b.id};}
function exactSmall(t){
 const all=new Map();
 for(let mask=0;mask<2**t.n;mask++){
  const v=Array(5).fill(0),det=[];let i=0;
  function visit(q){
   if(q.n===1){const r=mask>>i++&1;v[r?0:2]++;return[r,1-r];}
   if(q.n===2){const r=(mask>>i&1)+(mask>>(i+1)&1);i+=2;v[r===2?1:r===1?4:3]++;return[r,2-r];}
   const [a,b]=visit(q.a),[c,d]=visit(q.b),m=Math.abs(a*d-b*c);if(m)det.push(m);return[a+c,b+d];
  }
  visit(t);
  let sc=0;for(let k=0;k<(1<<det.length);k++)sc+=Math.abs(det.reduce((s,v,j)=>s+((k>>j&1)?v:-v),0));
  sc*=2**(24-det.length);
  const key=ak(v), row=all.get(key);if(!row||row[0]>sc)all.set(key,[sc,v]);
 }
 for(const [c,v]of all.values())if(c!==Math.min(...fixed(t,v).map(x=>curve(x)[0])))throw Error("literal fixed-profile mismatch");
 return all.size;
}


return {rootBound,fixed,exactSmall,stats:()=>({calls,joins,fees:api.stats()})};
}
function run(api,deep,shape,fixed,sigs,expected,save,note){

const N=24,S=13,D=api.D,C=38*D,Inf=Infinity,t0=Date.now();
function gcd(a,b){while(b){const x=a%b;a=b;b=x;}return a;}
const W=Array.from({length:N},(_,k)=>api.curve(Array(k).fill(1).join(","))[0]);
const low=Array(N+1).fill(Inf),out=Array(N+1).fill(Inf);low[1]=0;out[N]=0;
for(let n=2;n<=N;n++)for(let a=1;2*a<=n;a++)low[n]=Math.min(low[n],low[a]+low[n-a]+W[n-gcd(a,n-a)]);
for(let n=N;n>=2;n--)for(let a=1;a<n;a++)out[a]=Math.min(out[a],out[n]+low[n-a]+W[n-gcd(a,n-a)]);
const adjacent=Array.from({length:sigs.length},()=>[]), need=Array.from({length:N},()=>Array(S).fill(false));
for(const [x,y]of expected){
 adjacent[x].push(y);if(x!==y)adjacent[y].push(x);
 for(const id of [x,y]){const s=sigs[id];need[s.a][s.x]=need[s.b][s.y]=true;}
}
const sigId=new Map(sigs.map((s,i)=>[[s.a,s.b,s.x,s.y].join(","),i]));
function kSig(s){return [s.a,s.b,s.x,s.y].join(",");}
function topSig(a,b,x,y){return deep.canonicalSig(a,b,x,y);}
const leaf={a:0,b:1,x:0,y:0},cherry={a:1,b:1,x:0,y:0};
const F=[null,[{s:0,k:0,m:1,t:[0,0],h:new Map([[kSig(leaf),[leaf,1]]])}],
 [{s:D,k:1,m:1,t:[0,D],h:new Map([[kSig(cherry),[cherry,1]]])}]];
const ordinaryCache=new Map(),V=new Float64Array(S),proper=[];
let partCount=0,histCells=2,rootPhenotypes=0,raw=0,dirRecords=0,dirMemberships=0,materialisedVariants=0,depthTests=0,variantUpdates=0,complete=false,lastBin=null;
let tally=[],excluded=0,coveredPre=0,coveredPost=0,rootTally=[],exactExcluded=0,exactCovered=0,expandedCodes=0,rootFeeTests=0,rootPredicates=0,feeCacheSize=0,subBin=null;
function budget(place){
 const d=deep.stats(),ms=Date.now()-t0;
 const state={place,ms,partCount,rootTally,exactExcluded,exactCovered,expandedCodes,rootFeeTests,rootPredicates,feeCacheSize,subBin,histCells,proper,raw,rootPhenotypes,dirRecords,dirMemberships,materialisedVariants,depthTests,variantUpdates,complete,lastBin,tally,excluded,coveredPre,coveredPost,conservativeRemaining:363503-excluded-exactExcluded,fees:d,fixed:fixed.stats()};
 save(state);
 if(ms>87000||partCount>590000||expandedCodes>180000||rootFeeTests>400000||rootPredicates>400000||feeCacheSize>165000||fixed.stats().calls>60000||fixed.stats().joins>1900000||histCells>425000||dirRecords>45137||materialisedVariants>120000||depthTests>380000||variantUpdates>1500000||d.deepFees>52000||d.profileStates>90000||d.joinPairs>3000000)throw Error("bounded guard: "+place);
}
function ordinary(a,b,i,j,z){
 const k=((((a*25+b)*S+i)*S+j)*S+z);
 if(!ordinaryCache.has(k))ordinaryCache.set(k,api.fee(a,b,i,j,z));
 return ordinaryCache.get(k);
}
for(let n=3;n<N;n++){
 const lim=C-out[n],g=new Map();let raw=0;
 for(let a=1;2*a<=n;a++){
  const b=n-a,w=W[n-gcd(a,b)],L=F[a],R=F[b];
  for(let p=0;p<L.length;p++){
   const first=a===b?p:0;if(L[p].s+R[first].s+w>lim)break;
   for(let q=first;q<R.length;q++){
    const x=L[p],y=R[q],s=x.s+y.s+w;if(s>lim)break;
    const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m,k=x.k+y.k;raw+=mult;V.fill(Inf);
    for(let i=0;i<x.t.length;i+=2)for(let j=0;j<y.t.length;j+=2){
     const u=x.t[i],v=y.t[j],st=x.t[i+1]+y.t[j+1];
     if(st+w>lim)continue;
     for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){
      const t=st+ordinary(a,b,u,v,z),h=u+v+z;if(t<=lim&&t<V[h])V[h]=t;
     }
    }
    const t=[];for(let i=0;i<S;i++)if(V[i]!==Inf)t.push(i,V[i]);
    if(!t.length)throw Error("lost zero-state profile");
    const key=k+"|"+s+"|"+t.join(",");let e=g.get(key);
    if(!e){e={k,s,t,m:0,h:need[n][k]?new Map():null,parts:[]};g.set(key,e);}
    e.m+=mult; e.parts.push(a,p,q); partCount++;
    if(e.h){
     const sig=topSig(a,b,x.k,y.k),id=kSig(sig),old=e.h.get(id);
     if(old)old[1]+=mult;else{e.h.set(id,[sig,mult]);histCells++;}
    }
   }
  }
 }
 F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
 for(const p of F[n])if(p.h&&[...p.h.values()].reduce((s,[_,x])=>s+x,0)!==p.m)throw Error("child signature partition");
 proper.push([n,raw,F[n].length,histCells]);
 if(n>=18){note(proper.at(-1));budget("proper");}
}
const registry=[],rid=new Map(),buf=Array.from({length:sigs.length},()=>new Map());
function register(s,t){
 const [a,b]=deep.orderedPair(s,t),key=kSig(a)+"|"+kSig(b);
 if(rid.has(key))return rid.get(key);
 const id=registry.length;registry.push({a,b,key,id});rid.set(key,id);return id;
}
function variants(x,y,same){
 if(!x.h||!y.h)throw Error("baseline child lacks signature histogram");
 const A=[...x.h.values()],B=same?A:[...y.h.values()],m=new Map();
 for(let i=0;i<A.length;i++)for(let j=same?i:0;j<B.length;j++){
  const [s,p]=A[i],[t,q]=B[j],k=register(s,t),v=same&&i===j?p*(p+1)/2:p*q;
  m.set(k,(m.get(k)??0)+v);
 }
 return [...m];
}
for(let a=1;2*a<=N;a++){
 const b=N-a,w=W[N-gcd(a,b)],L=F[a],R=F[b];
 for(let p=0;p<L.length;p++){
  const first=a===b?p:0;if(L[p].s+R[first].s+w>C)break;
  for(let q=first;q<R.length;q++){
   const x=L[p],y=R[q];if(x.s+y.s+w>C)break;
   const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m;raw+=mult;rootPhenotypes++;
   if(rootPhenotypes%16000===0)budget("root provenance");
   const own=sigId.get(kSig(topSig(a,b,x.k,y.k))), neighbors=adjacent[own];
   if(!neighbors.length)continue;
   const eligible=Array(S).fill(false);
   for(const id of neighbors)eligible[sigs[id].k]=true;
   const rows=Array(S).fill(null);
   for(let i=0;i<x.t.length;i+=2)for(let j=0;j<y.t.length;j+=2){
    const u=x.t[i],v=y.t[j],st=x.t[i+1]+y.t[j+1];if(st+w>C)continue;
    for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){
     const k=u+v+z;if(!eligible[k]||st+ordinary(a,b,u,v,z)>C)continue;
     (rows[k]??(rows[k]=[])).push([st,u,v,z]);
    }
   }
   let vv=null;
   for(const other of neighbors){
    const s=sigs[other], row=rows[s.k];if(!row)continue;
    const good=row.filter(([st,i,j,z])=>st+deep.oneFee(s,a,b,i,j,z)<=C);
    if(!good.length)continue;
    if(!vv){vv=variants(x,y,a===b&&p===q);materialisedVariants+=vv.length;
     if(vv.reduce((v,[_,c])=>v+c,0)!==mult)throw Error("bad exact root variant weights");
    }
    const d=buf[own].get(other)??{recs:[],pool:new Set(),n:0};buf[own].set(other,d);
    d.recs.push({a,b,p,q,id:dirRecords,row:good,vv,m:mult,same:a===b&&p===q});
    for(const [i,m]of vv)d.pool.add(i);
    d.n+=mult;dirRecords++;dirMemberships+=mult;
   }
  }
 }
 if(a>=8){note({a,rootPhenotypes,dirs:dirRecords,membership:dirMemberships});budget("root split");}
}
if(raw!==2692465||dirMemberships!==45137)throw Error("whole-front old shape or directed-member census");
for(const [x,y,p,q]of expected)if(buf[x].get(y)?.n!==p||buf[y].get(x)?.n!==q)throw Error(JSON.stringify({error:"old unmasked bin",x,y,p,q,found:[buf[x].get(y)?.n,buf[y].get(x)?.n]}));
complete=true;
const ordered=expected.slice().sort((a,b)=>b[4]-a[4]),est=ordered.reduce((s,[x,y])=>{
 const L=buf[x].get(y),R=buf[y].get(x);
 return s+L.recs.length*R.pool.size+(x===y?0:R.recs.length*L.pool.size);
},0);
note({baseline:true,directedPools:expected.length,workEstimate:est,histCells,rootPhenotypes,dirRecords,dirMemberships,depthSignatures:registry.length,materialisedVariants});
budget("baseline complete");
const MOD=8192;
if(registry.length>=MOD)throw Error("signature index bound exceeded");
function evaluate(A,B){
 const values=new Map();
 for(const v of A.recs)for(const target of B.pool){
  depthTests++;if(depthTests%2000===0)budget("directional deep evaluation");
  const o=registry[target];let ok=false;
  for(const [st,i,j,z]of v.row){
   if(st+deep.twoFee(o.a,o.b,v.a,v.b,i,j,z)<=C){ok=true;break;}
  }
  if(ok)for(const [self,m]of v.vv){
   const k=self*MOD+target, e=values.get(k)??{n:0,g:[]};e.n+=m;e.g.push([v,m]);values.set(k,e);variantUpdates++;
  }
 }
 return values;
}
let stop=null; const jobs=[];
for(const [x,y,p,q,pre]of ordered){
 lastBin=[x,y,pre];
 try{
  budget("begin bin");
  const l=buf[x].get(y),r=buf[y].get(x),L=evaluate(l,r),R=x===y?L:evaluate(r,l);
  let after=0,bins=0,max=0;
  for(const [id,l]of L){
   const a=Math.floor(id/MOD),b=id%MOD;if(x===y&&b<a)continue;
   const r=R.get(b*MOD+a);if(!r)continue;
   const n=l.n,q=r.n,k=x===y&&a===b?n*(n+1)/2:n*q;
   after+=k;max=Math.max(max,k);bins++;jobs.push({x,y,a,b,l,r,pre:k,diag:x===y&&a===b});
  }
  if(after>pre)throw Error("more pairs after refinement");
  tally.push({x,y,pre,after,bins,max,first:[l.recs.length,l.pool.size],second:[r.recs.length,r.pool.size]});
  excluded+=pre-after;coveredPre+=pre;coveredPost+=after;
  if(tally.length<=5||tally.length%25===0)note({tested:tally.length,tally:tally.at(-1),remainingBound:363503-excluded});
  budget("completed bin");
 }catch(e){if(!String(e.message).startsWith("bounded guard"))throw e;stop=e.message;break;}
}

if(tally.length!==247||coveredPost!==118097||coveredPre!==363503||jobs.reduce((s,v)=>s+v.pre,0)!==118097)throw Error("depth-two screen not completely anchored");
jobs.sort((a,b)=>b.pre-a.pre||a.x-b.x||a.y-b.y||a.a-b.a||a.b-b.b);
function encode(a,b,l,r){if(l===r&&a>b){const z=a;a=b;b=z;}return 1+2*a+2**(2*l)*b;}
const subMemo=new Map(),rootMemo=new Map();
function expand(n,i,which=null){
 if(n===1)return [0];if(n===2)return[1];
 const u=F[n][i],key=[n,i,which??""].join("|");
 if(subMemo.has(key))return subMemo.get(key);
 const out=[];
 for(let h=0;h<u.parts.length;h+=3){
  const a=u.parts[h],b=n-a,p=u.parts[h+1],q=u.parts[h+2],X=F[a][p],Y=F[b][q];
  if(which!==null&&kSig(topSig(a,b,X.k,Y.k))!==which)continue;
  const L=expand(a,p),R=expand(b,q),same=a===b&&p===q;
  for(let x=0;x<L.length;x++)for(let y=same?x:0;y<R.length;y++)out.push(encode(L[x],R[y],a,b));
 }
 const want=which===null?u.m:(u.h?.get(which)?.[1]??0);
 if(out.length!==want||new Set(out).size!==out.length)throw Error("proper phenotype expansion mismatch");
 subMemo.set(key,out);expandedCodes+=out.length;if(expandedCodes%5000<out.length)budget("shape expansion");
 return out;
}
function rootShapes(u,ds,expected){
 const key=[u.a,u.b,u.p,u.q,ds].join(",");
 if(rootMemo.has(key)){const n=rootMemo.get(key);if(n.length!==expected)throw Error("cached membership size");return n;}
 const t=registry[ds],a=u.a,b=u.b,p=u.p,q=u.q,X=F[a][p],Y=F[b][q],s=kSig(t.a),r=kSig(t.b),combinations=[[s,r]];
 if(s!==r&&!u.same)combinations.push([r,s]);
 const answer=[];
 for(const [s,r]of combinations){
  if(!X.h.has(s)||!Y.h.has(r))continue;
  const L=expand(a,p,s),R=expand(b,q,r),same=u.same&&s===r;
  for(let i=0;i<L.length;i++)for(let j=same?i:0;j<R.length;j++)answer.push(encode(L[i],R[j],a,b));
 }
 if(answer.length!==expected||new Set(answer).size!==answer.length)throw Error(JSON.stringify({error:"actual root variant provenance",key,ds,expected,seen:answer.length}));
 rootMemo.set(key,answer);expandedCodes+=answer.length;return answer;
}
const feeCache=new Map(),predicateCache=new Map();
function actualFee(code,a,b,i,j,z){
 let m=feeCache.get(code);if(!m){m=new Map();feeCache.set(code,m);}
 const k=(((a*S+i)*S+j)*S+z);
 if(m.has(k))return m.get(k);
 const T=shape.parse(code);
 if(T.n!==24||T.c!==i+j+z)throw Error("opposite shape/template mismatch");
 const v=[a-2*i-z,i,b-2*j-z,j,z];
 const f=z*D+Math.min(...fixed.fixed(T,v).map(x=>api.curve(x)[0]));
 const sig=topSig(T.a.n,T.b.n,T.a.c,T.b.c);
 if(!(f>=deep.oneFee(sig,a,b,i,j,z)&&Number.isFinite(f)))throw Error("exact shape floor/coverage");
 m.set(k,f);feeCacheSize++;if(++rootFeeTests%1000===0)budget("exact fee");
 return f;
}
function predicate(opposite,u){
 let p=predicateCache.get(opposite);if(!p){p=new Map();predicateCache.set(opposite,p);}
 if(p.has(u.id))return p.get(u.id);
 const ok=u.row.some(([st,i,j,z])=>st+actualFee(opposite,u.a,u.b,i,j,z)<=C);
 p.set(u.id,ok);if(++rootPredicates%3000===0)budget("root predicate");
 return ok;
}
function tryOne(L,R,job){
 const [l,m]=L,[r,n]=R;
 if(m<=n){
  const prev=rootShapes(l,job.a,m);let a=0;
  for(const code of prev)if(predicate(code,r))a++;
  if(!a)return 0;
  if(job.diag&&l===r)return a*(a+1)/2;
  let b=0;for(const code of rootShapes(r,job.b,n))if(predicate(code,l))b++;
  return a*b;
 }
 let b=0;for(const code of rootShapes(r,job.b,n))if(predicate(code,l))b++;
 if(!b)return 0;
 let a=0;for(const code of rootShapes(l,job.a,m))if(predicate(code,r))a++;
 return a*b;
}
let prodStop=null,groupJoins=0;
note({depthComplete:true,subBins:jobs.length,necessary:118097,provenanceParts:partCount});
for(const k of jobs){
 subBin=[k.x,k.y,k.a,k.b,k.pre];
 try{
  budget("begin exact-root sub-bin");
  let now=0;const L=k.l.g,R=k.r.g;
  for(let i=0;i<L.length;i++)for(let j=k.diag?i:0;j<R.length;j++){
   groupJoins++;now+=tryOne(L[i],R[j],k);
  }
  if(now>k.pre)throw Error("exact root added candidates");
  rootTally.push({x:k.x,y:k.y,a:k.a,b:k.b,pre:k.pre,post:now});
  exactExcluded+=k.pre-now;exactCovered+=k.pre;
  if(rootTally.length<=4||rootTally.length%100===0)note({rootCompleted:rootTally.length,latest:rootTally.at(-1),remaining:118097-exactExcluded});
  budget("complete exact-root sub-bin");
 }catch(e){if(!String(e.message).startsWith("bounded guard"))throw e;prodStop=e.message;break;}
}
return{depthComplete:true,depthBins:tally.length,depthPre:coveredPre,depthRemaining:coveredPost,jobCount:jobs.length,rootCompleted:rootTally.length,rootTally,rootCheckedBefore:exactCovered,rootExcluded:exactExcluded,rootRemainingUpper:118097-exactExcluded,prodStop,partCount,groupJoins,rootFeeTests,rootPredicates,feeCacheSize,distinctOppositeShapes:feeCache.size,expandedCodes,provenanceCaches:[subMemo.size,rootMemo.size],fixed:fixed.stats(),depth:deep.stats(),ms:Date.now()-t0};

}
function literal(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return {check};
}
const sigs=[[1,23,0,1],[1,23,0,2],[1,23,0,3],[1,23,0,4],[1,23,0,5],[1,23,0,6],[1,23,0,7],[1,23,0,8],[1,23,0,9],[1,23,0,10],[1,23,0,11],[2,22,1,1],[2,22,1,2],[2,22,1,3],[2,22,1,4],[2,22,1,5],[2,22,1,6],[2,22,1,7],[2,22,1,8],[2,22,1,9],[2,22,1,10],[2,22,1,11],[3,21,1,1],[3,21,1,2],[3,21,1,3],[3,21,1,4],[3,21,1,5],[3,21,1,6],[3,21,1,7],[3,21,1,8],[3,21,1,9],[3,21,1,10],[4,20,1,1],[4,20,1,2],[4,20,1,3],[4,20,1,4],[4,20,1,5],[4,20,1,6],[4,20,1,7],[4,20,1,8],[4,20,1,9],[4,20,1,10],[4,20,2,1],[4,20,2,2],[4,20,2,3],[4,20,2,4],[4,20,2,5],[4,20,2,6],[4,20,2,7],[4,20,2,8],[4,20,2,9],[4,20,2,10],[5,19,1,1],[5,19,1,2],[5,19,1,3],[5,19,1,4],[5,19,1,5],[5,19,1,6],[5,19,1,7],[5,19,1,8],[5,19,1,9],[5,19,2,1],[5,19,2,2],[5,19,2,3],[5,19,2,4],[5,19,2,5],[5,19,2,6],[5,19,2,7],[5,19,2,8],[5,19,2,9],[6,18,1,1],[6,18,1,2],[6,18,1,3],[6,18,1,4],[6,18,1,5],[6,18,1,6],[6,18,1,7],[6,18,1,8],[6,18,1,9],[6,18,2,1],[6,18,2,2],[6,18,2,3],[6,18,2,4],[6,18,2,5],[6,18,2,6],[6,18,2,7],[6,18,2,8],[6,18,2,9],[6,18,3,1],[6,18,3,2],[6,18,3,3],[6,18,3,4],[6,18,3,5],[6,18,3,6],[6,18,3,7],[6,18,3,8],[6,18,3,9],[7,17,1,1],[7,17,1,2],[7,17,1,3],[7,17,1,4],[7,17,1,5],[7,17,1,6],[7,17,1,7],[7,17,1,8],[7,17,2,1],[7,17,2,2],[7,17,2,3],[7,17,2,4],[7,17,2,5],[7,17,2,6],[7,17,2,7],[7,17,2,8],[7,17,3,1],[7,17,3,2],[7,17,3,3],[7,17,3,4],[7,17,3,5],[7,17,3,6],[7,17,3,7],[7,17,3,8],[8,16,1,1],[8,16,1,2],[8,16,1,3],[8,16,1,4],[8,16,1,5],[8,16,1,6],[8,16,1,7],[8,16,1,8],[8,16,2,1],[8,16,2,2],[8,16,2,3],[8,16,2,4],[8,16,2,5],[8,16,2,6],[8,16,2,7],[8,16,2,8],[8,16,3,1],[8,16,3,2],[8,16,3,3],[8,16,3,4],[8,16,3,5],[8,16,3,6],[8,16,3,7],[8,16,3,8],[8,16,4,1],[8,16,4,2],[8,16,4,3],[8,16,4,4],[8,16,4,5],[8,16,4,6],[8,16,4,7],[8,16,4,8],[9,15,1,1],[9,15,1,2],[9,15,1,3],[9,15,1,4],[9,15,1,5],[9,15,1,6],[9,15,1,7],[9,15,2,1],[9,15,2,2],[9,15,2,3],[9,15,2,4],[9,15,2,5],[9,15,2,6],[9,15,2,7],[9,15,3,1],[9,15,3,2],[9,15,3,3],[9,15,3,4],[9,15,3,5],[9,15,3,6],[9,15,3,7],[9,15,4,1],[9,15,4,2],[9,15,4,3],[9,15,4,4],[9,15,4,5],[9,15,4,6],[9,15,4,7],[10,14,1,1],[10,14,1,2],[10,14,1,3],[10,14,1,4],[10,14,1,5],[10,14,1,6],[10,14,1,7],[10,14,2,1],[10,14,2,2],[10,14,2,3],[10,14,2,4],[10,14,2,5],[10,14,2,6],[10,14,2,7],[10,14,3,1],[10,14,3,2],[10,14,3,3],[10,14,3,4],[10,14,3,5],[10,14,3,6],[10,14,3,7],[10,14,4,1],[10,14,4,2],[10,14,4,3],[10,14,4,4],[10,14,4,5],[10,14,4,6],[10,14,4,7],[10,14,5,1],[10,14,5,2],[10,14,5,3],[10,14,5,4],[10,14,5,5],[10,14,5,6],[10,14,5,7],[11,13,1,1],[11,13,1,2],[11,13,1,3],[11,13,1,4],[11,13,1,5],[11,13,1,6],[11,13,2,1],[11,13,2,2],[11,13,2,3],[11,13,2,4],[11,13,2,5],[11,13,2,6],[11,13,3,1],[11,13,3,2],[11,13,3,3],[11,13,3,4],[11,13,3,5],[11,13,3,6],[11,13,4,1],[11,13,4,2],[11,13,4,3],[11,13,4,4],[11,13,4,5],[11,13,4,6],[11,13,5,1],[11,13,5,2],[11,13,5,3],[11,13,5,4],[11,13,5,5],[11,13,5,6],[12,12,1,1],[12,12,1,2],[12,12,1,3],[12,12,1,4],[12,12,1,5],[12,12,1,6],[12,12,2,2],[12,12,2,3],[12,12,2,4],[12,12,2,5],[12,12,2,6],[12,12,3,3],[12,12,3,4],[12,12,3,5],[12,12,3,6],[12,12,4,4],[12,12,4,5],[12,12,4,6],[12,12,5,5],[12,12,5,6],[12,12,6,6]].map(([a,b,x,y],idx)=>({a,b,x,y,k:x+y,idx}));
const expected=[[28,132,3,1,3],[36,253,8,2,16],[37,254,12,2,24],[37,257,12,7,84],[38,254,76,1,76],[38,257,76,3,228],[39,258,5,2,10],[45,253,1,2,2],[46,254,3,2,6],[46,257,3,7,21],[47,254,49,1,49],[47,257,49,3,147],[48,258,8,2,16],[49,261,1,10,10],[50,261,1,1,1],[51,261,3,1,3],[74,132,1,29,29],[74,253,19,2,38],[74,257,1,65,65],[75,132,30,3,90],[75,133,2,32,64],[75,140,2,16,32],[75,254,18,2,36],[75,257,30,7,210],[75,258,2,213,426],[76,254,40,1,40],[76,257,102,3,306],[76,258,3,49,147],[77,258,4,2,8],[82,132,2,29,58],[82,253,32,2,64],[82,257,2,65,130],[83,132,145,3,435],[83,133,6,32,192],[83,140,6,16,96],[83,254,79,2,158],[83,255,2,4,8],[83,257,145,7,1015],[83,258,6,213,1278],[84,132,1180,1,1180],[84,133,89,3,267],[84,134,2,29,58],[84,140,89,2,178],[84,141,2,29,58],[84,148,2,6,12],[84,254,591,1,591],[84,255,46,1,46],[84,256,2,2,4],[84,257,1180,3,3540],[84,258,89,49,4361],[84,259,2,85,170],[84,261,2,313,626],[85,258,224,2,448],[85,259,8,6,48],[85,261,8,43,344],[86,261,15,10,150],[87,261,6,1,6],[91,132,2,1,2],[91,257,2,7,14],[92,254,57,1,57],[92,255,2,1,2],[92,257,104,3,312],[92,258,6,49,294],[93,258,60,2,120],[93,259,2,6,12],[93,261,2,43,86],[94,261,8,10,80],[95,261,14,1,14],[96,261,5,1,5],[124,253,1,13,13],[125,253,3,2,6],[126,254,4,2,8],[126,257,4,7,28],[127,254,7,1,7],[127,257,7,3,21],[128,258,1,2,2],[131,253,2,13,26],[132,164,3,21,63],[132,169,29,1,29],[132,170,3,44,132],[132,171,1,518,518],[132,176,1,1,1],[132,253,135,2,270],[132,254,29,22,638],[132,255,1,35,35],[132,257,29,65,1885],[132,258,3,1027,3081],[132,261,1,2743,2743],[133,170,32,1,32],[133,171,3,62,186],[133,254,337,2,674],[133,255,3,4,12],[133,257,337,7,2359],[133,258,32,213,6816],[133,261,3,766,2298],[134,171,29,2,58],[134,254,929,1,929],[134,255,30,1,30],[134,257,929,3,2787],[134,258,126,49,6174],[134,259,2,85,170],[134,261,29,313,9077],[135,258,152,2,304],[135,259,5,6,30],[135,261,43,43,1849],[136,261,22,10,220],[136,262,1,34,34],[139,253,6,2,12],[140,170,16,1,16],[140,171,2,62,124],[140,254,138,2,276],[140,255,2,4,8],[140,257,138,7,966],[140,258,16,213,3408],[140,261,2,766,1532],[141,171,29,2,58],[141,254,1302,1,1302],[141,255,31,1,31],[141,257,1302,3,3906],[141,258,157,49,7693],[141,259,1,85,85],[141,261,29,313,9077],[142,258,595,2,1190],[142,259,15,6,90],[142,261,142,43,6106],[143,261,163,10,1630],[143,262,1,34,34],[144,261,52,1,52],[144,262,4,1,4],[147,254,3,2,6],[147,257,3,7,21],[148,254,156,1,156],[148,255,6,1,6],[148,257,156,3,468],[148,258,19,49,931],[148,259,1,85,85],[148,261,6,313,1878],[149,258,240,2,480],[149,259,6,6,36],[149,261,55,43,2365],[150,261,187,10,1870],[150,262,2,34,68],[151,261,145,1,145],[151,262,4,1,4],[152,261,20,1,20],[152,262,4,1,4],[152,263,1,2,2],[152,264,1,1,1],[191,253,30,2,60],[191,254,4,22,88],[191,257,4,65,260],[192,254,22,2,44],[192,257,22,7,154],[193,254,40,1,40],[193,255,2,1,2],[193,257,40,3,120],[193,258,2,49,98],[194,258,1,2,2],[197,253,12,2,24],[198,254,65,2,130],[198,257,65,7,455],[199,254,371,1,371],[199,255,11,1,11],[199,257,371,3,1113],[199,258,11,49,539],[200,258,45,2,90],[200,259,1,6,6],[200,261,1,43,43],[201,261,1,10,10],[204,254,2,2,4],[204,257,2,7,14],[205,254,272,1,272],[205,255,16,1,16],[205,257,272,3,816],[205,258,16,49,784],[206,258,116,2,232],[206,259,1,6,6],[206,261,1,43,43],[207,261,14,10,140],[208,261,8,1,8],[211,254,4,1,4],[211,257,4,3,12],[212,258,8,2,16],[213,261,2,10,20],[214,261,8,1,8],[215,261,2,1,2],[252,252,1,1,1],[253,253,13,13,91],[253,254,2,93,186],[253,257,2,228,456],[254,254,22,22,253],[254,255,2,35,70],[254,256,1,15,15],[254,257,22,65,1430],[254,258,2,1027,2054],[254,259,1,1154,1154],[254,261,1,2743,2743],[255,255,4,4,10],[255,256,1,2,2],[255,257,35,7,245],[255,258,4,213,852],[255,259,1,261,261],[255,261,1,766,766],[256,256,2,2,3],[256,257,15,3,45],[256,258,2,49,98],[256,259,2,85,170],[256,261,2,313,626],[257,257,65,65,2145],[257,258,7,1027,7189],[257,259,3,1154,3462],[257,261,3,2743,8229],[258,258,213,213,22791],[258,259,49,261,12789],[258,260,2,97,194],[258,261,49,766,37534],[258,262,2,1727,3454],[259,259,85,85,3655],[259,260,6,46,276],[259,261,85,313,26605],[259,262,6,759,4554],[260,260,5,5,15],[260,261,46,43,1978],[260,262,5,109,545],[260,263,2,70,140],[260,264,2,86,172],[261,261,313,313,49141],[261,262,43,759,32637],[261,263,10,239,2390],[261,264,10,456,4560],[261,265,1,216,216],[261,266,1,17,17],[262,262,109,109,5995],[262,263,34,70,2380],[262,264,34,86,2924],[262,265,1,86,86],[262,266,1,10,10],[263,263,23,23,276],[263,264,23,27,621],[263,265,2,37,74],[263,266,2,7,14],[264,264,27,27,378],[264,265,1,37,37],[264,266,1,7,7],[265,265,4,4,10],[265,266,4,3,12],[266,266,3,3,6]], witness=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]];
if(process.argv[2]!=="--controls-only"){
 const a=fee(38),g=shapeInfo(a),p=exactProfile(a,g);let cp=null;
 try{
  const r=run(a,projected(a),g,p,sigs,expected,z=>{cp=z;},()=>{});
  if(!r.prodStop&&(r.rootCompleted!==2939||r.rootCheckedBefore!==118097||r.rootRemainingUpper!==200||r.rootTally.filter(z=>z.post).length!==99))throw Error("full root screen changed");
  if(r.prodStop) console.log(JSON.stringify({partial:r,conservativeCount:r.rootRemainingUpper}));
  else console.log(JSON.stringify({full:{completed:r.rootCompleted,before:r.rootCheckedBefore,remaining:r.rootRemainingUpper,records:r.rootPredicates,ms:r.ms},rootTally:r.rootTally}));
 }catch(e){if(!String(e.message).startsWith("bounded guard"))throw e;console.log(JSON.stringify({boundedPrepass:cp}));}
}
const a=fee(40),v=literal(a).check(witness[0],witness[1],24),h=shapeInfo(a),f=exactProfile(a,h);
function code(t){if(Number.isInteger(t))return[1,0];const [a,x]=code(t[0]),[b,y]=code(t[1]);return[a+b,1+2*x+2**(2*a)*y];}
const [L,R]=witness.map(t=>h.parse(code(t)[1])),bounds=[f.rootBound(L,R,0).score,f.rootBound(R,L,0).score];
if(v.exact!==40||v.common!==0||Math.min(...bounds)!==34.875||Math.max(...bounds)!==37.75)throw Error("n24 witness positive");
console.log(JSON.stringify({positive:{A:v.exact,crossing:118,bounds}}));
```

<!-- stage: marked -->
```javascript

function fee(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function model(api,cap,work){

const D=api.D,C=cap*D,Inf=Infinity;
const nodes=[{n:0,c:0},{n:1,c:0},{n:2,c:1,a:1,b:1,mark:true}],types=new Map(), shapes=new Map();
const cm=new Map(),dm=new Map(),cmChoices=new Map(),fm=new Map();
let input=0,profiles=0,combinations=0,cells=0,attempts=0,visited=0,skip=0,rr=0;
function stats(){return{input,profiles,combinations,cells,attempts,visited,skip,rr,nodes:nodes.length,colors:cm.size,choiceStates:cmChoices.size,score:dm.size,free:fm.size,api:api.stats()};}
function capcheck(where){
 if(nodes.length>110000||cm.size>45000||cells>195000||combinations>4900000||profiles>300000||attempts>1400000||rr>180000)throw Error("guard "+where);
 work(where,stats());
}
function join(a,b){
 if(!a||!b)return a||b;if(a>b){const q=a;a=b;b=q;}
 const p=a*262144+b;if(types.has(p))return types.get(p);
 const q=nodes.length;nodes.push({a,b,n:nodes[a].n+nodes[b].n,c:nodes[a].c+nodes[b].c});types.set(p,q);return q;
}
function decode(bits,marked){
 const key=bits+"|"+(+marked);if(shapes.has(key))return shapes.get(key);
 let p=0;
 function rec(){
  if(!(Math.floor(bits/(2**p++))%2))return 1;
  const a=rec(),b=rec();return marked&&a===1&&b===1?2:join(a,b);
 }
 const t=rec();if(t===0)throw Error("decoded empty root");shapes.set(key,t);return t;
}
function valid(t,r,i,j){
 if(r<0||r>t.n||i<0||j<0)return false;
 const z=t.c-i-j;return z>=0&&r-2*i-z>=0&&t.n-r-2*j-z>=0;
}
function lex(r,i,j,s,u,v){return r-s||i-u||j-v;}
const JS=262144;
function colors(t,r,i,j){
 const T=nodes[t];
 if(!valid(T,r,i,j))return [];
 if(r===0)return [[0,t,[""]]];
 if(r===T.n)return [[t,0,[""]]];
 if(t===2)return [[1,1,[""]]];
 const k=(((t*26+r)*13+i)*13+j);
 if(cm.has(k))return cm.get(k);
 const a=T.a,b=T.b,A=nodes[a],B=nodes[b],o=new Map();
 for(let p=Math.max(0,r-B.n);p<=Math.min(A.n,r);p++){
  const q=r-p,d=Math.abs(p*T.n-r*A.n);
  for(let u=Math.max(0,i-B.c);u<=Math.min(A.c,i);u++)for(let v=Math.max(0,j-B.c);v<=Math.min(A.c-u,j);v++){
   const uu=i-u,vv=j-v;
   if(!valid(A,p,u,v)||!valid(B,q,uu,vv)||a===b&&lex(p,u,v,q,uu,vv)>0)continue;
   const X=colors(a,p,u,v),Y=colors(b,q,uu,vv);
   for(const [l,m,Z]of X)for(const [p,q,W]of Y){
    const U=join(l,p),V=join(m,q),key=U*JS+V, vs=o.get(key)??new Set();
    for(const z of Z)for(const w of W){
     const s=api.join(z,w,d);
     if(api.curve(s)[0]<=C)vs.add(s);
     if(++combinations%7000===0)capcheck("colour-list products");
    }
    if(vs.size)o.set(key,vs);
   }
  }
 }
 const out=[];
 for(const [key,row]of o){
  const z=api.retain(row);
  if(z.length)out.push([Math.floor(key/JS),key%JS,z]);
  profiles+=z.length;
 }
 cells+=out.length;cm.set(k,out);input++;if(input%500===0)capcheck("colour states");return out;
}
function choices(t,r,i,j){
 const k=(((t*26+r)*13+i)*13+j);
 if(cmChoices.has(k))return cmChoices.get(k);
 const z=(nodes[t].c-i-j)*D,out=colors(t,r,i,j).map(([l,m,v])=>[l,m,z+Math.min(...v.map(s=>api.curve(s)[0]))]).filter(x=>x[2]<=C).sort((a,b)=>a[2]-b[2]);
 cmChoices.set(k,out);return out;
}
function free(u){
 const U=nodes[u];if(U.n<2)return [0];if(U.n===2)return [D];
 if(fm.has(u))return fm.get(u);
 const a=nodes[U.a].n,b=nodes[U.b].n,L=free(U.a),R=free(U.b),cost=new Float64Array(Math.floor(U.n/2)+1).fill(Inf);
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(L[i]+R[j]>C)continue;
  for(let z=0;z<=Math.min(a-2*i,b-2*j);z++){
   const h=i+j+z,v=L[i]+R[j]+api.fee(a,b,i,j,z);if(v<=C&&v<cost[h])cost[h]=v;
  }
 }
 fm.set(u,cost);return cost;
}
function score(t,u){
 const T=nodes[t],U=nodes[u];
 if(T.n!==U.n)throw Error("subtree mass");
 if(U.n===1)return 0;if(U.n===2)return T.c===0?D:Inf;
 const key=t*JS+u;if(dm.has(key))return dm.get(key);
 if((free(u)[T.c]??Inf)>C){dm.set(key,Inf);skip++;return Inf;}
 const a=nodes[U.a].n,b=nodes[U.b].n,L=free(U.a),R=free(U.b),comb=[];
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(!valid(T,a,i,j))continue;
  const base=L[i]+R[j],z=T.c-i-j;if(base>C)continue;
  const lb=base+api.fee(a,b,i,j,z);if(lb<=C)comb.push([i,j,base,lb]);
 }
 comb.sort((a,b)=>a[3]-b[3]);let best=Inf;
 for(const [i,j,base,lb]of comb){
  if(lb>=best||lb>C)break;
  for(const [l,r,w]of choices(t,a,i,j)){
   if(w+base>=best||w+base>C)break;
   if(++attempts%2000===0)capcheck("subtree transitions");
   const d1=score(l,U.a);
   if(d1+w+(R[j]??Inf)>=best||d1+w+(R[j]??Inf)>C)continue;
   const d2=score(r,U.b),v=d1+d2+w;
   if(v<=C&&v<best)best=v;
  }
 }
 dm.set(key,best);visited++;if(visited%400===0)capcheck("joint states");return best;
}
function scoreWords(l,r){return score(decode(l,true),decode(r,false))/D;}
function certificate(L,R){
 const list=t=>Number.isInteger(t)?[t]:list(t[0]).concat(list(t[1]));
 function projection(t,S){
  if(Number.isInteger(t))return S.has(t)?1:0;
  if(Number.isInteger(t[0])&&Number.isInteger(t[1]))return S.has(t[0])?(S.has(t[1])?2:1):(S.has(t[1])?1:0);
  return join(projection(t[0],S),projection(t[1],S));
 }
 function walk(U){
  const A=list(U);if(A.length===1)return 0;
  const T=projection(L,new Set(A));if(A.length!==nodes[T].n)throw Error("projection certificate leaves");
  if(A.length===2){if(nodes[T].c)throw Error("positive contains a common cherry");return D;}
  const X=list(U[0]),Y=list(U[1]),i=projection(L,new Set(X)),j=projection(L,new Set(Y)),n=nodes[i].c,m=nodes[j].c;
  if(!valid(nodes[T],X.length,n,m))throw Error("missing witness occupation");
  const fee=choices(T,X.length,n,m).find(z=>z[0]===i&&z[1]===j)?.[2];
  if(fee===undefined)throw Error("actual positive projected pair not admitted");
  rr++;return fee+walk(U[0])+walk(U[1]);
 }
 return walk(R)/D;
}
return {scoreWords,decode,certificate,stats,unmarkedCherry:()=>join(1,1),node:id=>nodes[id]};

}
function matrix(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return {check,layout,label,perms};
}
const witness=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]];
const ledger=[{"l":22758145221935,"r":23275122403927,"j":0,"left":37.75,"right":37.9765625,"bin":[133,261,370,903,200],"live":true},{"l":22758145221935,"r":23275138132327,"j":0,"left":37.75,"right":37.9765625,"bin":[140,261,335,903,100],"live":true},{"l":22757272806703,"r":23257890630231,"j":0,"left":36.375,"right":37.9375,"bin":[135,261,364,897,255],"live":true},{"l":22757272806703,"r":23257957739087,"j":0,"left":36.375,"right":37.9375,"bin":[142,261,244,897,391],"live":true},{"l":22757272806703,"r":23275070499407,"j":0,"left":36.375,"right":37.9375,"bin":[142,261,243,897,153],"live":true},{"l":22757272806703,"r":23275137607247,"j":0,"left":36.375,"right":37.9375,"bin":[149,261,193,897,408],"live":true},{"l":22758145222039,"r":23275138132567,"j":0,"left":37.875,"right":37.91015625,"bin":[132,261,378,1045,97],"live":true},{"l":22757272810135,"r":23257895348823,"j":0,"left":37.5625,"right":37.890625,"bin":[84,134,67,366,9],"live":true},{"l":22757272810135,"r":23257945680471,"j":0,"left":37.5625,"right":37.890625,"bin":[84,134,67,366,9],"live":true},{"l":22757272810135,"r":23275075217999,"j":0,"left":37.5625,"right":37.890625,"bin":[84,141,67,248,10],"live":true},{"l":22757272810135,"r":23275125549647,"j":0,"left":37.5625,"right":37.890625,"bin":[84,141,67,248,10],"live":true},{"l":22757272810135,"r":23275137607319,"j":0,"left":37.5625,"right":37.890625,"bin":[84,141,67,423,4],"live":true},{"l":22757272810135,"r":23275137608087,"j":0,"left":37.5625,"right":37.890625,"bin":[84,141,67,423,4],"live":true},{"l":21058867373647,"r":22756467500239,"j":0,"left":37.75,"right":37.875,"bin":[152,264,186,868,1],"live":true},{"l":21058867373647,"r":22757272609999,"j":0,"left":37.75,"right":37.875,"bin":[152,263,186,840,1],"live":true},{"l":22757272806703,"r":23275138132567,"j":0,"left":37.875,"right":35.2890625,"bin":[132,261,378,897,55],"live":true},{"l":22757272810135,"r":23275138132567,"j":0,"left":37.875,"right":35.2890625,"bin":[84,132,67,378,194],"live":true},{"l":22758131593879,"r":23275138132567,"j":0,"left":37.875,"right":37.3515625,"bin":[84,132,70,378,119],"live":true},{"l":22758145221935,"r":23275138132567,"j":0,"left":37.875,"right":36.25,"bin":[132,261,378,903,193],"live":true},{"l":22758145225367,"r":23275138132567,"j":0,"left":37.875,"right":36.25,"bin":[84,132,67,378,194],"live":true},{"l":22757272806703,"r":23257942534743,"j":0,"left":37.25,"right":37.796875,"bin":[134,261,366,897,387],"live":true},{"l":22757272806703,"r":23275122403919,"j":0,"left":37.25,"right":37.796875,"bin":[141,261,248,897,430],"live":true},{"l":22757272806703,"r":23275137608039,"j":0,"left":37.25,"right":37.796875,"bin":[141,261,327,897,258],"live":true},{"l":21058867373647,"r":22757272806607,"j":0,"left":37.75,"right":36.65625,"bin":[152,262,186,869,2],"live":true},{"l":21058867373647,"r":22757272806703,"j":0,"left":37.75,"right":34.875,"bin":[152,261,186,897,3],"live":true},{"l":21058881474127,"r":21107199861967,"j":0,"left":37.75,"right":37.375,"bin":[266,266,807,838,1],"live":true},{"l":21058881529423,"r":22757272806703,"j":0,"left":37.75,"right":36.9375,"bin":[152,261,190,897,5],"live":true},{"l":22757272806703,"r":23275072072279,"j":0,"left":37.75,"right":37.375,"bin":[134,261,365,897,215],"live":true},{"l":22757272806703,"r":23275122403927,"j":0,"left":37.75,"right":37.16015625,"bin":[133,261,370,897,98],"live":true},{"l":22757272806703,"r":23275137608295,"j":0,"left":37.75,"right":37.375,"bin":[141,261,327,897,258],"live":true},{"l":22757272806703,"r":23275138131559,"j":0,"left":37.75,"right":37.375,"bin":[148,261,309,897,43],"live":true},{"l":22757272806703,"r":23275138132327,"j":0,"left":37.75,"right":37.16015625,"bin":[140,261,335,897,49],"live":true},{"l":22757272806703,"r":23309497346647,"j":0,"left":37.75,"right":37.375,"bin":[134,261,366,897,387],"live":true},{"l":22757272806703,"r":23309497870927,"j":0,"left":37.75,"right":37.375,"bin":[141,261,248,897,430],"live":true},{"l":23257957739095,"r":23307028620591,"j":0,"left":37.75,"right":37.75,"bin":[134,261,366,897,387],"live":true},{"l":23275070499415,"r":23307028620591,"j":0,"left":37.75,"right":37.75,"bin":[134,261,365,897,215],"live":true},{"l":23275137608271,"r":23307028620591,"j":0,"left":37.75,"right":37.75,"bin":[141,261,248,897,430],"live":true},{"l":23275138131535,"r":23307028620591,"j":0,"left":37.75,"right":37.75,"bin":[148,261,201,897,172],"live":true},{"l":22757272810135,"r":23257957739095,"j":0,"left":36.875,"right":37.5078125,"bin":[84,134,67,366,9],"live":true},{"l":22757272810135,"r":23275070499415,"j":0,"left":36.875,"right":37.5078125,"bin":[84,134,67,365,5],"live":true},{"l":22757272810135,"r":23275137608271,"j":0,"left":36.875,"right":37.5078125,"bin":[84,141,67,248,10],"live":true},{"l":22757272810135,"r":23275138131535,"j":0,"left":36.875,"right":37.5078125,"bin":[84,148,67,201,4],"live":true},{"l":22758145221935,"r":23275137608279,"j":0,"left":37.375,"right":37.46875,"bin":[133,261,370,903,200],"live":true},{"l":22758145221935,"r":23275138132559,"j":0,"left":37.375,"right":37.46875,"bin":[140,261,256,903,100],"live":true},{"l":22758145225367,"r":23275137608279,"j":0,"left":37.375,"right":37.46875,"bin":[84,133,67,370,48],"live":true},{"l":22758145225367,"r":23275138132559,"j":0,"left":37.375,"right":37.46875,"bin":[84,140,67,256,24],"live":true},{"l":22757272806703,"r":23275137608279,"j":0,"left":37.375,"right":36.78125,"bin":[133,261,370,897,98],"live":true},{"l":22757272806703,"r":23275138132559,"j":0,"left":37.375,"right":36.78125,"bin":[140,261,256,897,49],"live":true},{"l":22757272810135,"r":23275137608279,"j":0,"left":37.375,"right":36.53515625,"bin":[84,133,67,370,48],"live":true},{"l":22757272810135,"r":23275138132559,"j":0,"left":37.375,"right":36.53515625,"bin":[84,140,67,256,24],"live":true},{"l":22757272806703,"r":23257957739095,"j":0,"left":36.875,"right":37.25,"bin":[134,261,366,897,387],"live":true},{"l":22757272806703,"r":23275070499415,"j":0,"left":36.875,"right":37.25,"bin":[134,261,365,897,215],"live":true},{"l":22757272806703,"r":23275137608271,"j":0,"left":36.875,"right":37.25,"bin":[141,261,248,897,430],"live":true},{"l":22757272806703,"r":23275138131535,"j":0,"left":36.875,"right":37.25,"bin":[148,261,201,897,172],"live":true}];
function enc(z){if(z===null||Number.isInteger(z))return[1,0];const [a,x]=enc(z[0]),[b,y]=enc(z[1]);return[a+b,1+2*x+2**(2*a)*y];}
const t=Date.now(),a=fee(40),H=matrix(a);
function limit(where){if(Date.now()-t>71500)throw Error("guard wall time: "+where);}
const P=model(a,40,limit),B=[[],[null]], small={shapePairs:0,matchings:0,noCommon:0,states:0};
function direct(M,C){const total=1<<M.length,m=M[0]?.length??0;let score=0;
 for(let k=0;k<total;k++){let p=C;for(let j=0;j<m;j++){let v=0;for(let i=0;i<M.length;i++)v+=M[i][j]*(k>>i&1?1:-1);p+=Math.abs(v);}score+=p;}return score/total;}
for(let n=2;n<=6;n++){
 const S=[];for(let a=1;2*a<=n;a++){const b=n-a;for(let x=0;x<B[a].length;x++)for(let y=a===b?x:0;y<B[b].length;y++)S.push([B[a][x],B[b][y]]);}B.push(S);
 const I=[...Array(n).keys()], K=H.perms(n);
 for(let a=0;a<S.length;a++)for(let b=a;b<S.length;b++){
  const left=H.label(S[a],I),[p,l]=enc(S[a]),[q,r]=enc(S[b]);let dL=Infinity,dR=Infinity;
  for(const z of K){const y=H.label(S[b],z),m=H.layout(left,y,n);small.matchings++;if(m.common)continue;
   dL=Math.min(dL,direct(m.M,m.C));dR=Math.min(dR,direct(m.T,m.C));small.noCommon++;}
  if(P.scoreWords(l,r)!==dL||P.scoreWords(r,l)!==dR)throw Error("literal control mismatch");
  small.shapePairs++;small.states+=2;
 }
}
const actual=H.check(witness[0],witness[1],24),positive=[P.certificate(witness[0],witness[1]),P.certificate(witness[1],witness[0])];
if(small.shapePairs!==32||small.matchings!==15920||small.noCommon!==12084||actual.exact!==40||actual.common!==0||positive[0]!==37.75||positive[1]!==34.875||P.node(P.unmarkedCherry()).c)throw Error("matched controls changed");
console.log(JSON.stringify({small,positive,witnessAgreement:actual.exact}));
if(process.argv[2]!=="--controls-only"){
 const b=fee(38),Q=model(b,38,limit),rows=[];let stop=null;
 try{
  for(const x of ledger){
   limit("next shape pair");
   const first=x.left>=x.right;let l=null,r=null;
   if(first){l=Q.scoreWords(x.l,x.r);if(l<=38)r=Q.scoreWords(x.r,x.l);}
   else{r=Q.scoreWords(x.r,x.l);if(r<=38)l=Q.scoreWords(x.l,x.r);}
   rows.push({l:x.l,r:x.r,forward:l,reverse:r,live:Math.max(l??-Infinity,r??-Infinity)<=38});
  }
 }catch(e){if(!String(e.message).startsWith("guard "))throw e;stop=e.message;}
 const live=rows.filter(r=>r.live);
 if(!stop&&(rows.length!==54||live.length!==7))throw Error("screen changed");
 console.log(JSON.stringify({tested:rows.length,live,closed:rows.length-live.length,unprocessed:ledger.slice(rows.length),stop,stats:Q.stats()}));
}
```

<!-- stage: pivot -->
```javascript

function makeAPI(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function makePlain(api,cap,work){

const D=api.D,C=cap*D,Inf=Infinity;
const nodes=[{n:0,c:0},{n:1,c:0},{n:2,c:1,a:1,b:1,mark:true}],types=new Map(), shapes=new Map();
const cm=new Map(),dm=new Map(),cmChoices=new Map(),fm=new Map();
let input=0,profiles=0,combinations=0,cells=0,attempts=0,visited=0,skip=0,rr=0;
function stats(){return{input,profiles,combinations,cells,attempts,visited,skip,rr,nodes:nodes.length,colors:cm.size,choiceStates:cmChoices.size,score:dm.size,free:fm.size,api:api.stats()};}
function capcheck(where){
 if(nodes.length>110000||cm.size>45000||cells>195000||combinations>4900000||profiles>300000||attempts>1400000||rr>180000)throw Error("guard "+where);
 work(where,stats());
}
function join(a,b){
 if(!a||!b)return a||b;if(a>b){const q=a;a=b;b=q;}
 const p=a*262144+b;if(types.has(p))return types.get(p);
 const q=nodes.length;nodes.push({a,b,n:nodes[a].n+nodes[b].n,c:nodes[a].c+nodes[b].c});types.set(p,q);return q;
}
function decode(bits,marked){
 const key=bits+"|"+(+marked);if(shapes.has(key))return shapes.get(key);
 let p=0;
 function rec(){
  if(!(Math.floor(bits/(2**p++))%2))return 1;
  const a=rec(),b=rec();return marked&&a===1&&b===1?2:join(a,b);
 }
 const t=rec();if(t===0)throw Error("decoded empty root");shapes.set(key,t);return t;
}
function valid(t,r,i,j){
 if(r<0||r>t.n||i<0||j<0)return false;
 const z=t.c-i-j;return z>=0&&r-2*i-z>=0&&t.n-r-2*j-z>=0;
}
function lex(r,i,j,s,u,v){return r-s||i-u||j-v;}
const JS=262144;
function colors(t,r,i,j){
 const T=nodes[t];
 if(!valid(T,r,i,j))return [];
 if(r===0)return [[0,t,[""]]];
 if(r===T.n)return [[t,0,[""]]];
 if(t===2)return [[1,1,[""]]];
 const k=(((t*26+r)*13+i)*13+j);
 if(cm.has(k))return cm.get(k);
 const a=T.a,b=T.b,A=nodes[a],B=nodes[b],o=new Map();
 for(let p=Math.max(0,r-B.n);p<=Math.min(A.n,r);p++){
  const q=r-p,d=Math.abs(p*T.n-r*A.n);
  for(let u=Math.max(0,i-B.c);u<=Math.min(A.c,i);u++)for(let v=Math.max(0,j-B.c);v<=Math.min(A.c-u,j);v++){
   const uu=i-u,vv=j-v;
   if(!valid(A,p,u,v)||!valid(B,q,uu,vv)||a===b&&lex(p,u,v,q,uu,vv)>0)continue;
   const X=colors(a,p,u,v),Y=colors(b,q,uu,vv);
   for(const [l,m,Z]of X)for(const [p,q,W]of Y){
    const U=join(l,p),V=join(m,q),key=U*JS+V, vs=o.get(key)??new Set();
    for(const z of Z)for(const w of W){
     const s=api.join(z,w,d);
     if(api.curve(s)[0]<=C)vs.add(s);
     if(++combinations%7000===0)capcheck("colour-list products");
    }
    if(vs.size)o.set(key,vs);
   }
  }
 }
 const out=[];
 for(const [key,row]of o){
  const z=api.retain(row);
  if(z.length)out.push([Math.floor(key/JS),key%JS,z]);
  profiles+=z.length;
 }
 cells+=out.length;cm.set(k,out);input++;if(input%500===0)capcheck("colour states");return out;
}
function choices(t,r,i,j){
 const k=(((t*26+r)*13+i)*13+j);
 if(cmChoices.has(k))return cmChoices.get(k);
 const z=(nodes[t].c-i-j)*D,out=colors(t,r,i,j).map(([l,m,v])=>[l,m,z+Math.min(...v.map(s=>api.curve(s)[0]))]).filter(x=>x[2]<=C).sort((a,b)=>a[2]-b[2]);
 cmChoices.set(k,out);return out;
}
function free(u){
 const U=nodes[u];if(U.n<2)return [0];if(U.n===2)return [D];
 if(fm.has(u))return fm.get(u);
 const a=nodes[U.a].n,b=nodes[U.b].n,L=free(U.a),R=free(U.b),cost=new Float64Array(Math.floor(U.n/2)+1).fill(Inf);
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(L[i]+R[j]>C)continue;
  for(let z=0;z<=Math.min(a-2*i,b-2*j);z++){
   const h=i+j+z,v=L[i]+R[j]+api.fee(a,b,i,j,z);if(v<=C&&v<cost[h])cost[h]=v;
  }
 }
 fm.set(u,cost);return cost;
}
function score(t,u){
 const T=nodes[t],U=nodes[u];
 if(T.n!==U.n)throw Error("subtree mass");
 if(U.n===1)return 0;if(U.n===2)return T.c===0?D:Inf;
 const key=t*JS+u;if(dm.has(key))return dm.get(key);
 if((free(u)[T.c]??Inf)>C){dm.set(key,Inf);skip++;return Inf;}
 const a=nodes[U.a].n,b=nodes[U.b].n,L=free(U.a),R=free(U.b),comb=[];
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(!valid(T,a,i,j))continue;
  const base=L[i]+R[j],z=T.c-i-j;if(base>C)continue;
  const lb=base+api.fee(a,b,i,j,z);if(lb<=C)comb.push([i,j,base,lb]);
 }
 comb.sort((a,b)=>a[3]-b[3]);let best=Inf;
 for(const [i,j,base,lb]of comb){
  if(lb>=best||lb>C)break;
  for(const [l,r,w]of choices(t,a,i,j)){
   if(w+base>=best||w+base>C)break;
   if(++attempts%2000===0)capcheck("subtree transitions");
   const d1=score(l,U.a);
   if(d1+w+(R[j]??Inf)>=best||d1+w+(R[j]??Inf)>C)continue;
   const d2=score(r,U.b),v=d1+d2+w;
   if(v<=C&&v<best)best=v;
  }
 }
 dm.set(key,best);visited++;if(visited%400===0)capcheck("joint states");return best;
}
function scoreWords(l,r){return score(decode(l,true),decode(r,false))/D;}
function certificate(L,R){
 const list=t=>Number.isInteger(t)?[t]:list(t[0]).concat(list(t[1]));
 function projection(t,S){
  if(Number.isInteger(t))return S.has(t)?1:0;
  if(Number.isInteger(t[0])&&Number.isInteger(t[1]))return S.has(t[0])?(S.has(t[1])?2:1):(S.has(t[1])?1:0);
  return join(projection(t[0],S),projection(t[1],S));
 }
 function walk(U){
  const A=list(U);if(A.length===1)return 0;
  const T=projection(L,new Set(A));if(A.length!==nodes[T].n)throw Error("projection certificate leaves");
  if(A.length===2){if(nodes[T].c)throw Error("positive contains a common cherry");return D;}
  const X=list(U[0]),Y=list(U[1]),i=projection(L,new Set(X)),j=projection(L,new Set(Y)),n=nodes[i].c,m=nodes[j].c;
  if(!valid(nodes[T],X.length,n,m))throw Error("missing witness occupation");
  const fee=choices(T,X.length,n,m).find(z=>z[0]===i&&z[1]===j)?.[2];
  if(fee===undefined)throw Error("actual positive projected pair not admitted");
  rr++;return fee+walk(U[0])+walk(U[1]);
 }
 return walk(R)/D;
}
return {scoreWords,decode,certificate,stats,score,choices,join,free,unmarkedCherry:()=>join(1,1),node:id=>nodes[id]};

}
function makePair(api,cap,plain,work){

const D=api.D,C=cap*D,Inf=Infinity,T=[{n:0,c:0,m:0,S:0},{n:1,c:0,m:0,S:1},{n:2,c:1,m:0,S:2,a:1,b:1,tag:0}],keys=new Map(),colMemo=new Map(),feeMemo=new Map(),tab=new Map();
let input=0,colourProducts=0,points=0,localVectors=0,fused=0,certSteps=0,maxWidth=0;
function stats(){return{input,colourProducts,points,localVectors,fused,certSteps,maxWidth,taggedNodes:T.length,colStates:colMemo.size,priceStates:feeMemo.size,paretoStates:tab.size,plain:plain.stats()};}
function budget(s){
 if(colourProducts>2350000||points>260000||fused>650000||colMemo.size>23000||T.length>75000||tab.size>18000)throw Error("guard paired frontier "+s);
 work(s,stats());
}
function join(a,b,z=0){
 if(!a||!b)return a||b;if(!z&&a>b){const q=a;a=b;b=q;}
 const k=[a,b,z].join(",");
 if(keys.has(k))return keys.get(k);
 const l=T[a],r=T[b],id=T.length;
 T.push({a,b,tag:z,n:l.n+r.n,c:l.c+r.c,m:l.m|r.m|z,S:plain.join(l.S,r.S)});keys.set(k,id);return id;
}
function parse(word,u,v){
 let i=0,j=0;
 function r(){
  if(!(Math.floor(word/2**i++)%2))return 1;
  const a=r(),b=r(),k=j++;
  if(a===1&&b===1){if(k===u||k===v)throw Error("pivot was an original cherry");return 2;}
  return join(a,b,k===u?1:k===v?2:0);
 }
 const t=r();if(T[t].m!==3)throw Error("missing pivot mark");return t;
}
function valid(T,r,i,j){
 const z=T.c-i-j;return r>=0&&r<=T.n&&i>=0&&j>=0&&z>=0&&r-2*i-z>=0&&T.n-r-2*j-z>=0;
}
function lex(r,i,j,s,u,v){return r-s||i-u||j-v;}
function colours(t,r,i,j){
 const A=T[t];
 if(!valid(A,r,i,j))return[];
 if(r===0)return[[0,t,0,0,[""]]];
 if(r===A.n)return[[t,0,0,0,[""]]];
 if(t===2)return[[1,1,0,0,[""]]];
 const key=(((t*26+r)*13+i)*13+j);
 if(colMemo.has(key))return colMemo.get(key);
 const a=A.a,b=A.b,X=T[a],Y=T[b],res=new Map();
 for(let p=Math.max(0,r-Y.n);p<=Math.min(r,X.n);p++){
  const q=r-p,d=p*Y.n-q*X.n;
  for(let x=Math.max(0,i-Y.c);x<=Math.min(i,X.c);x++)for(let y=Math.max(0,j-Y.c);y<=Math.min(X.c-x,j);y++){
   const u=i-x,v=j-y;
   if(!valid(X,p,x,y)||!valid(Y,q,u,v)||!A.tag&&a===b&&lex(p,x,y,q,u,v)>0)continue;
   const P=colours(a,p,x,y),Q=colours(b,q,u,v);
   for(const[I,J,al,be,L]of P)for(const[K,M,ga,de,R]of Q){
    const s=join(I,K,A.tag), t=join(J,M,A.tag),a1=al+ga+(A.tag===1?d:0),b1=be+de+(A.tag===2?d:0),k=[s,t,a1,b1].join("|");
    const row=res.get(k)??{s,t,a1,b1,set:new Set()};
    for(const x of L)for(const y of R){
     const c=api.join(x,y,A.tag?0:Math.abs(d));
     if(api.curve(c)[0]<=C)row.set.add(c);
     if(++colourProducts%6500===0)budget("tagged colour products");
    }
    if(row.set.size)res.set(k,row);
   }
  }
 }
 const out=[];
 for(const {s,t,a1,b1,set}of res.values()){
  const p=api.retain(set);
  if(p.length){out.push([s,t,a1,b1,p]);points+=p.length;}
 }
 colMemo.set(key,out);if(++input%300===0)budget("tagged colour states");return out;
}
function value(list,x){
 x=Math.abs(x);const c=api.curve(list);return x<c.length?c[x]:x*D;
}
function pareto(v){
 v.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let y=Inf;
 return v.filter(x=>{if(x[1]>=y)return false;y=x[1];return true;});
}
function price(t,r,i,j){
 const key=(((t*26+r)*13+i)*13+j);
 if(feeMemo.has(key))return feeMemo.get(key);
 const m=new Map(),z=(T[t].c-i-j)*D;
 for(const[l,k,a,b,S]of colours(t,r,i,j)){
  const id=l+"|"+k, row=m.get(id)??{l,k,p:[]};
  for(const v of S){
   const x=z+value(v,a+b),y=z+value(v,a-b);
   if(x<=C&&y<=C)row.p.push([x,y]);
   localVectors++;
  }
  if(row.p.length)m.set(id,row);
 }
 const out=[...m.values()].map(q=>({...q,p:pareto(q.p)}));
 feeMemo.set(key,out);return out;
}
function residual(t,u){
 const A=T[t],U=plain.node(u);
 if(A.n!==U.n)throw Error("tagged mass");
 const lower=plain.score(A.S,u);if(lower>C)return[];
 if(A.m!==3)return [[lower,lower]];
 if(U.n<=2)throw Error("both pivots cannot survive in a two-leaf projection");
 const key=t*262144+u;if(tab.has(key))return tab.get(key);
 const a=plain.node(U.a).n,b=plain.node(U.b).n,L=plain.free(U.a),R=plain.free(U.b),vec=[];
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(!valid(A,a,i,j))continue;
  const z=A.c-i-j,base=L[i]+R[j],lb=base+api.fee(a,b,i,j,z);
  if(lb>C)continue;
  for(const {l,k,p}of price(t,a,i,j)){
   const d1=plain.score(T[l].S,U.a),d2=plain.score(T[k].S,U.b);
   if(d1+d2>C)continue;
   const cols=p.filter(([x,y])=>x+y+2*(d1+d2)<=2*C);
   if(!cols.length)continue;
   const X=residual(l,U.a);if(!X.length)continue;
   const Y=residual(k,U.b);if(!Y.length)continue;
   for(const [v,w]of cols)for(const [x,y]of X)for(const [a,b]of Y){
    const m=v+x+a,n=w+y+b;if(m<=C&&n<=C)vec.push([m,n]);
    if(++fused%4000===0)budget("paired DP merges");
   }
  }
 }
 const out=pareto(vec);maxWidth=Math.max(maxWidth,out.length);tab.set(key,out);return out;
}
function rank(word){
 let p=0;const rows=[];
 function rec(){
  if(!(Math.floor(word/2**p++)%2))return 1;
  const a=rec(),b=rec();rows.push({a,b,id:rows.length,k:a+b,w:a*b});return a+b;
 }
 rec();const picks=rows.filter(x=>x.k>2).sort((a,b)=>b.w-a.w||b.k-a.k||a.id-b.id),out=[];
 for(let i=0;i<Math.min(4,picks.length);i++)for(let j=i+1;j<Math.min(4,picks.length);j++)out.push({i:picks[i].id,j:picks[j].id,w:picks[i].w*picks[j].w});
 return out.sort((a,b)=>b.w-a.w).map(x=>[x.i,x.j]);
}
function solve(l,r,u,v){
 const T0=parse(l,u,v),U=plain.decode(r,false),f=residual(T0,U);
 return {min:Math.min(...f.map(x=>Math.max(...x)))/D,front:f.map(x=>x.map(y=>y/D))};
}
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);x=(x+(x>>>4))&0x0f0f0f0f;return(x*0x01010101)>>>24;}
function certificate(L,R,u,v){
 let rows=[];
 function flags(t){
  if(Number.isInteger(t))return 1<<t;
  const a=flags(t[0]),b=flags(t[1]);rows.push([a,b,pop(a|b)===2]);return a|b;
 }
 flags(L);
 function project(t,m){
  let k=0;
  function r(x){
   if(Number.isInteger(x))return (m>>x&1)?1:0;
   const a=r(x[0]),b=r(x[1]),p=k++;
   if(Number.isInteger(x[0])&&Number.isInteger(x[1])&&a&&b)return 2;
   return join(a,b,p===u?1:p===v?2:0);
  }
  return r(t);
 }
 function scope(t){return Number.isInteger(t)?1<<t:scope(t[0])|scope(t[1]);}
 function calc(R){
  if(Number.isInteger(R))return [0,0];
  const a=scope(R[0]),b=scope(R[1]),t=project(L,a|b),I=project(L,a),J=project(L,b);
  if(pop(a|b)===2){if(T[t].c)throw Error("positive common cherry");return [D,D];}
  const col=rows.map(([p,q])=>pop(p&a)*pop(q&b)-pop(p&b)*pop(q&a));let z=0;const terms=[];
  for(let i=0;i<col.length;i++)if(rows[i][2])z+=Math.abs(col[i]);else if(i!==u&&i!==v&&col[i])terms.push(Math.abs(col[i]));
  const list=terms.sort((a,b)=>b-a).join(","),p=z*D+value(list,col[u]+col[v]),q=z*D+value(list,col[u]-col[v]);
  const match=price(t,pop(a),T[I].c,T[J].c).find(x=>x.l===I&&x.k===J)?.p.find(x=>x[0]<=p&&x[1]<=q);
  if(!match)throw Error("actual pivot positive colour state lost");
  certSteps++;const X=calc(R[0]),Y=calc(R[1]);
  return[match[0]+X[0]+Y[0],match[1]+X[1]+Y[1]];
 }
 return calc(R).map(x=>x/D);
}
return {solve,rank,stats,certificate};

}
function makeLiteral(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return {check,layout,label,perms,costs,metadata};
}
function main(makeAPI,makePlain,makePair,makeLiteral,save,log,W,input,only){

const t0=Date.now(),rows=[];let phase="controls",stop=null,query=null;
function checker(where,stats){save({phase,where,stats,query,rows,elapsed:Date.now()-t0});if(Date.now()-t0>73500)throw Error("guard wall time");}
function make(cap){const api=makeAPI(cap),plain=makePlain(api,cap,checker),pair=makePair(api,cap,plain,checker),L=makeLiteral(api);return{api,pair,L};}
function encode(t){if(t===null||Number.isInteger(t))return [1,0];const[a,x]=encode(t[0]),[b,y]=encode(t[1]);return[a+b,1+2*x+2**(2*a)*y];}
const h=make(40),S=[[],[null]],small={pairs:0,checks:0,bijections:0,positives:0};
for(let n=2;n<=6;n++){S[n]=[];for(let a=1;a*2<=n;a++){const b=n-a;for(let i=0;i<S[a].length;i++)for(let j=a===b?i:0;j<S[b].length;j++)S[n].push([S[a][i],S[b][j]]);}}
for(const [n,a,b]of [[5,1,2],[5,0,1],[6,0,5],[6,2,4],[6,4,5]]){
 const u=S[n][a],v=S[n][b],L=h.L.label(u,[...Array(n).keys()]),l=encode(u)[1],r=encode(v)[1],p=h.pair.rank(l).slice(0,3),slots=h.L.metadata(L,n).ch.flatMap((s,i)=>s?[]:[i]);
 const want=p.map(()=>Infinity),maps=h.L.perms(n);
 for(const x of maps){small.bijections++;const Q=h.L.label(v,x),M=h.L.layout(L,Q,n);if(M.common)continue;small.positives++;

  const sum=p.map(()=>[0,0]),k=1<<M.M.length;
  for(let j=0;j<k;j++){
   let s=M.C;
   for(let c=0;c<(M.M[0]?.length??0);c++){let v=0;for(let q=0;q<M.M.length;q++)v+=M.M[q][c]*(j>>q&1?1:-1);s+=Math.abs(v);}
   for(let i=0;i<p.length;i++){
    const u=slots.indexOf(p[i][0]),v=slots.indexOf(p[i][1]);
    if(u<0||v<0)throw Error("literal pivot index");
    sum[i][(j>>u&1)===(j>>v&1)?0:1]+=s;
   }
  }
  for(let i=0;i<p.length;i++)want[i]=Math.min(want[i],2*Math.max(...sum[i])/k);

 }
 for(let i=0;i<p.length;i++){const [a,b]=p[i],got=h.pair.solve(l,r,a,b).min;if(got!==want[i])throw Error(JSON.stringify({error:"literal pivot cutoff",n,p,got,want}));small.checks++;}
 small.pairs++;
}
const lit=h.L.check(W[0],W[1],24),chosen=lit.bestPivots.map((r,i)=>{const meta=h.L.metadata(W[i],24),ids=meta.ch.flatMap((x,j)=>x?[]:[j]),[a,b]=r[0];return[ids[a],ids[b]];});
const w0=h.pair.certificate(W[0],W[1],...chosen[0]),w1=h.pair.certificate(W[1],W[0],...chosen[1]);
if(lit.exact!==40||Math.max(...w0,...w1)>40||small.pairs!==5||small.checks<9)throw Error("matched pivot controls");
const controls={small,witnessA:lit.exact,positive:[w0,w1],pivots:chosen,ms:Date.now()-t0,stats:h.pair.stats()};log({controls});
if(only)return{controls};
phase="open seven";
const J=make(38),v=input.slice().sort((a,b)=>Math.max(b.leftProjection,b.rightProjection)-Math.max(a.leftProjection,a.rightProjection));
const t1=Date.now();
try{
 for(const k of v){
  const first=k.leftProjection>=k.rightProjection,d=first?[[k.l,k.r],[k.r,k.l]]:[[k.r,k.l],[k.l,k.r]],tests=[];let closed=false;
  for(let s=0;s<d.length&&!closed;s++){
   const [l,r]=d[s],pairs=J.pair.rank(l).slice(0,s===0?6:3);
   for(const[u,w]of pairs){
    query=[l,r,u,w];checker("before chosen pivot pair",J.pair.stats());
    const t=Date.now(),f=J.pair.solve(l,r,u,w);tests.push({side:l===k.l?"normal":"reversed",u,w,min:f.min,width:f.front.length,ms:Date.now()-t});
    if(f.min>38){closed=true;break;}
   }
  }
  rows.push({l:k.l,r:k.r,closed,tests});log(rows.at(-1));
 }
}catch(e){if(!String(e.message).startsWith("guard "))throw e;stop=e.message;}
const seen=new Set(rows.map(r=>r.l+","+r.r));
return {rows,closed:rows.filter(x=>x.closed).length,live:rows.filter(x=>!x.closed),unprocessed:v.filter(x=>!seen.has(x.l+","+x.r)),stop,query,controls,stats:J.pair.stats(),mainMS:Date.now()-t1,total:Date.now()-t0};

}
const W=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]], input=[{"l":22757272806703,"r":23257890630231,"j":0,"left":36.375,"right":37.9375,"bin":[135,261,364,897,255],"live":true,"leftProjection":37.875,"rightProjection":37.9375,"liveProjection":true,"ms":2820},{"l":22757272806703,"r":23257957739087,"j":0,"left":36.375,"right":37.9375,"bin":[142,261,244,897,391],"live":true,"leftProjection":37.875,"rightProjection":37.9375,"liveProjection":true,"ms":4},{"l":22757272806703,"r":23275070499407,"j":0,"left":36.375,"right":37.9375,"bin":[142,261,243,897,153],"live":true,"leftProjection":37.875,"rightProjection":37.9375,"liveProjection":true,"ms":2},{"l":22757272806703,"r":23275137607247,"j":0,"left":36.375,"right":37.9375,"bin":[149,261,193,897,408],"live":true,"leftProjection":37.875,"rightProjection":37.9375,"liveProjection":true,"ms":4},{"l":22757272810135,"r":23275138132567,"j":0,"left":37.875,"right":35.2890625,"bin":[84,132,67,378,194],"live":true,"leftProjection":37.875,"rightProjection":35.2890625,"liveProjection":true,"ms":2},{"l":21058867373647,"r":22757272806703,"j":0,"left":37.75,"right":34.875,"bin":[152,261,186,897,3],"live":true,"leftProjection":37.75,"rightProjection":34.875,"liveProjection":true,"ms":0},{"l":21058881474127,"r":21107199861967,"j":0,"left":37.75,"right":37.375,"bin":[266,266,807,838,1],"live":true,"leftProjection":37.75,"rightProjection":37.375,"liveProjection":true,"ms":1}];
const p=main(makeAPI,makePlain,makePair,makeLiteral,()=>{},()=>{},W,input,process.argv[2]==="--controls-only");
if(p.controls.small.checks!==11||p.controls.witnessA!==40||p.stop===null&&(p.closed!==5||p.live.length!==2))throw Error("saved paired-pivot replay changed");
console.log(JSON.stringify(p));
```

<!-- stage: forcing -->
```javascript
function F0(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function F1(api,cap,work){

const D=api.D,C=cap*D,Inf=Infinity;
const nodes=[{n:0,c:0},{n:1,c:0},{n:2,c:1,a:1,b:1,mark:true}],types=new Map(), shapes=new Map();
const cm=new Map(),dm=new Map(),cmChoices=new Map(),fm=new Map();
let input=0,profiles=0,combinations=0,cells=0,attempts=0,visited=0,skip=0,rr=0;
function stats(){return{input,profiles,combinations,cells,attempts,visited,skip,rr,nodes:nodes.length,colors:cm.size,choiceStates:cmChoices.size,score:dm.size,free:fm.size,api:api.stats()};}
function capcheck(where){
 if(nodes.length>110000||cm.size>45000||cells>195000||combinations>4900000||profiles>300000||attempts>1400000||rr>180000)throw Error("guard "+where);
 work(where,stats());
}
function join(a,b){
 if(!a||!b)return a||b;if(a>b){const q=a;a=b;b=q;}
 const p=a*262144+b;if(types.has(p))return types.get(p);
 const q=nodes.length;nodes.push({a,b,n:nodes[a].n+nodes[b].n,c:nodes[a].c+nodes[b].c});types.set(p,q);return q;
}
function decode(bits,marked){
 const key=bits+"|"+(+marked);if(shapes.has(key))return shapes.get(key);
 let p=0;
 function rec(){
  if(!(Math.floor(bits/(2**p++))%2))return 1;
  const a=rec(),b=rec();return marked&&a===1&&b===1?2:join(a,b);
 }
 const t=rec();if(t===0)throw Error("decoded empty root");shapes.set(key,t);return t;
}
function valid(t,r,i,j){
 if(r<0||r>t.n||i<0||j<0)return false;
 const z=t.c-i-j;return z>=0&&r-2*i-z>=0&&t.n-r-2*j-z>=0;
}
function lex(r,i,j,s,u,v){return r-s||i-u||j-v;}
const JS=262144;
function colors(t,r,i,j){
 const T=nodes[t];
 if(!valid(T,r,i,j))return [];
 if(r===0)return [[0,t,[""]]];
 if(r===T.n)return [[t,0,[""]]];
 if(t===2)return [[1,1,[""]]];
 const k=(((t*26+r)*13+i)*13+j);
 if(cm.has(k))return cm.get(k);
 const a=T.a,b=T.b,A=nodes[a],B=nodes[b],o=new Map();
 for(let p=Math.max(0,r-B.n);p<=Math.min(A.n,r);p++){
  const q=r-p,d=Math.abs(p*T.n-r*A.n);
  for(let u=Math.max(0,i-B.c);u<=Math.min(A.c,i);u++)for(let v=Math.max(0,j-B.c);v<=Math.min(A.c-u,j);v++){
   const uu=i-u,vv=j-v;
   if(!valid(A,p,u,v)||!valid(B,q,uu,vv)||a===b&&lex(p,u,v,q,uu,vv)>0)continue;
   const X=colors(a,p,u,v),Y=colors(b,q,uu,vv);
   for(const [l,m,Z]of X)for(const [p,q,W]of Y){
    const U=join(l,p),V=join(m,q),key=U*JS+V, vs=o.get(key)??new Set();
    for(const z of Z)for(const w of W){
     const s=api.join(z,w,d);
     if(api.curve(s)[0]<=C)vs.add(s);
     if(++combinations%7000===0)capcheck("colour-list products");
    }
    if(vs.size)o.set(key,vs);
   }
  }
 }
 const out=[];
 for(const [key,row]of o){
  const z=api.retain(row);
  if(z.length)out.push([Math.floor(key/JS),key%JS,z]);
  profiles+=z.length;
 }
 cells+=out.length;cm.set(k,out);input++;if(input%500===0)capcheck("colour states");return out;
}
function choices(t,r,i,j){
 const k=(((t*26+r)*13+i)*13+j);
 if(cmChoices.has(k))return cmChoices.get(k);
 const z=(nodes[t].c-i-j)*D,out=colors(t,r,i,j).map(([l,m,v])=>[l,m,z+Math.min(...v.map(s=>api.curve(s)[0]))]).filter(x=>x[2]<=C).sort((a,b)=>a[2]-b[2]);
 cmChoices.set(k,out);return out;
}
function free(u){
 const U=nodes[u];if(U.n<2)return [0];if(U.n===2)return [D];
 if(fm.has(u))return fm.get(u);
 const a=nodes[U.a].n,b=nodes[U.b].n,L=free(U.a),R=free(U.b),cost=new Float64Array(Math.floor(U.n/2)+1).fill(Inf);
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(L[i]+R[j]>C)continue;
  for(let z=0;z<=Math.min(a-2*i,b-2*j);z++){
   const h=i+j+z,v=L[i]+R[j]+api.fee(a,b,i,j,z);if(v<=C&&v<cost[h])cost[h]=v;
  }
 }
 fm.set(u,cost);return cost;
}
function score(t,u){
 const T=nodes[t],U=nodes[u];
 if(T.n!==U.n)throw Error("subtree mass");
 if(U.n===1)return 0;if(U.n===2)return T.c===0?D:Inf;
 const key=t*JS+u;if(dm.has(key))return dm.get(key);
 if((free(u)[T.c]??Inf)>C){dm.set(key,Inf);skip++;return Inf;}
 const a=nodes[U.a].n,b=nodes[U.b].n,L=free(U.a),R=free(U.b),comb=[];
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(!valid(T,a,i,j))continue;
  const base=L[i]+R[j],z=T.c-i-j;if(base>C)continue;
  const lb=base+api.fee(a,b,i,j,z);if(lb<=C)comb.push([i,j,base,lb]);
 }
 comb.sort((a,b)=>a[3]-b[3]);let best=Inf;
 for(const [i,j,base,lb]of comb){
  if(lb>=best||lb>C)break;
  for(const [l,r,w]of choices(t,a,i,j)){
   if(w+base>=best||w+base>C)break;
   if(++attempts%2000===0)capcheck("subtree transitions");
   const d1=score(l,U.a);
   if(d1+w+(R[j]??Inf)>=best||d1+w+(R[j]??Inf)>C)continue;
   const d2=score(r,U.b),v=d1+d2+w;
   if(v<=C&&v<best)best=v;
  }
 }
 dm.set(key,best);visited++;if(visited%400===0)capcheck("joint states");return best;
}
function scoreWords(l,r){return score(decode(l,true),decode(r,false))/D;}
function certificate(L,R){
 const list=t=>Number.isInteger(t)?[t]:list(t[0]).concat(list(t[1]));
 function projection(t,S){
  if(Number.isInteger(t))return S.has(t)?1:0;
  if(Number.isInteger(t[0])&&Number.isInteger(t[1]))return S.has(t[0])?(S.has(t[1])?2:1):(S.has(t[1])?1:0);
  return join(projection(t[0],S),projection(t[1],S));
 }
 function walk(U){
  const A=list(U);if(A.length===1)return 0;
  const T=projection(L,new Set(A));if(A.length!==nodes[T].n)throw Error("projection certificate leaves");
  if(A.length===2){if(nodes[T].c)throw Error("positive contains a common cherry");return D;}
  const X=list(U[0]),Y=list(U[1]),i=projection(L,new Set(X)),j=projection(L,new Set(Y)),n=nodes[i].c,m=nodes[j].c;
  if(!valid(nodes[T],X.length,n,m))throw Error("missing witness occupation");
  const fee=choices(T,X.length,n,m).find(z=>z[0]===i&&z[1]===j)?.[2];
  if(fee===undefined)throw Error("actual positive projected pair not admitted");
  rr++;return fee+walk(U[0])+walk(U[1]);
 }
 return walk(R)/D;
}
return {scoreWords,decode,certificate,stats,score,choices,join,free,unmarkedCherry:()=>join(1,1),node:id=>nodes[id]};

}
function F2(api,cap,plain,work){

const D=api.D,C=cap*D,Inf=Infinity,zMemo=new Map(),cm=new Map(),feeMemo=new Map(),U=262144;
let products=0,profiles=0,coords=0,costStates=0,transitions=0;
function stat(){return{products,profiles,coords,costStates,transitions,colStates:cm.size,feeStates:feeMemo.size,plain:plain.stats()};}
function guard(where){if(products>875000||profiles>165000||cm.size>15000||transitions>150000)throw Error("guard structural colour states");work(where,stat());}
function countSize(t,k){
 if(!t)return 0;const q=t*26+k;if(zMemo.has(q))return zMemo.get(q);
 const T=plain.node(t);let p=+(T.n===k);
 if(T.n>1)p+=countSize(T.a,k)+countSize(T.b,k);
 zMemo.set(q,p);return p;
}
function valid(T,r,i,j){const z=T.c-i-j;return r>=0&&r<=T.n&&i>=0&&j>=0&&z>=0&&r-2*i-z>=0&&T.n-r-2*j-z>=0;}
function lex(a,b,c,d,e,f){return a-d||b-e||c-f;}
function colours(t,r,i,j,k,h){
 const T=plain.node(t);if(!valid(T,r,i,j))return [];
 if(r===0)return[[0,t,!!countSize(t,k)&&h!==0,[""]]];
 if(r===T.n)return[[t,0,!!countSize(t,k)&&h!==k,[""]]];
 const bad=T.n===k&&r!==h;
 if(t===2)return[[1,1,bad,[""]]];
 const id=[t,r,i,j,k,h].join("|");if(cm.has(id))return cm.get(id);
 const a=T.a,b=T.b,L=plain.node(a),R=plain.node(b),res=new Map();
 for(let p=Math.max(0,r-R.n);p<=Math.min(r,L.n);p++){
  const q=r-p,d=Math.abs(p*R.n-q*L.n);
  for(let u=Math.max(0,i-R.c);u<=Math.min(i,L.c);u++)for(let v=Math.max(0,j-R.c);v<=Math.min(j,L.c-u);v++){
   const x=i-u,y=j-v;
   if(!valid(L,p,u,v)||!valid(R,q,x,y)||a===b&&lex(p,u,v,q,x,y)>0)continue;
   for(const[I,J,K,P]of colours(a,p,u,v,k,h))for(const[X,Y,Z,Q]of colours(b,q,x,y,k,h)){
    const l=plain.join(I,X),r=plain.join(J,Y),err=bad||K||Z,key=(l*U+r)*2+ +err;
    const row=res.get(key)??{l,r,err,set:new Set()};
    for(const u of P)for(const v of Q){
     const t=api.join(u,v,d);if(api.curve(t)[0]<=C)row.set.add(t);
     if(++products%4000===0)guard("flagged colour products");
    }
    if(row.set.size)res.set(key,row);
   }
  }
 }
 const out=[];
 for(const {l,r,err,set}of res.values()){
  const R=api.retain(set);if(R.length){out.push([l,r,err,R]);profiles+=R.length;}
 }
 cm.set(id,out);if(cm.size%200===0)guard("flagged colour states");return out;
}
function feeRows(t,r,i,j,k,h){
 const id=[t,r,i,j,k,h].join("|");if(feeMemo.has(id))return feeMemo.get(id);
 const arr=colours(t,r,i,j,k,h).map(([l,r,bad,lists])=>[l,r,bad,(plain.node(t).c-i-j)*D+Math.min(...lists.map(x=>api.curve(x)[0]))]);
 feeMemo.set(id,arr);return arr;
}
function orient(u){
 const {a,b}=plain.node(u);return plain.node(a).n<=plain.node(b).n?[a,b]:[b,a];
}
function marked(T,U){
 let best=Inf;
 const [a,b]=orient(U),A=plain.node(a).n,B=plain.node(b).n,L=plain.free(a),R=plain.free(b),c=plain.node(T).c;
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(i+j===0||!valid(plain.node(T),A,i,j))continue;
  if(L[i]+R[j]+api.fee(A,B,i,j,c-i-j)>Math.min(C,best))continue;
  for(const [l,r,fee]of plain.choices(T,A,i,j)){
   if(fee+L[i]+R[j]>Math.min(C,best))continue;
   best=Math.min(best,fee+plain.score(l,a)+plain.score(r,b));transitions++;
  }
 }
 return best/D;
}
function flagged(T,U,k,h){
 let best=Inf;
 const [a,b]=orient(U),A=plain.node(a).n,B=plain.node(b).n,L=plain.free(a),R=plain.free(b),c=plain.node(T).c;
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(!valid(plain.node(T),A,i,j)||L[i]+R[j]+api.fee(A,B,i,j,c-i-j)>Math.min(C,best))continue;
  for(const [l,r,bad,fee]of feeRows(T,A,i,j,k,h)){
   if(!bad||fee+L[i]+R[j]>Math.min(C,best))continue;
   best=Math.min(best,fee+plain.score(l,a)+plain.score(r,b));transitions++;
  }
 }
 return best;
}
function second(T,U){
 const [a,b]=orient(U),A=plain.node(a).n,B=plain.node(b).n,L=plain.free(a),R=plain.free(b),c=plain.node(T).c,seen=new Map();let best=Inf,passes=0;
 for(let i=0;i<L.length;i++)for(let j=0;j<R.length;j++){
  if(!valid(plain.node(T),A,i,j)||L[i]+R[j]+api.fee(A,B,i,j,c-i-j)>Math.min(C,best))continue;
  for(const [l,r,bad,fee]of feeRows(T,A,i,j,3,1)){
   if(bad||fee+L[i]+R[j]>Math.min(C,best))continue;
   if(countSize(r,2)!==8)throw Error("expected eight surviving pairs, observed "+countSize(r,2));
   passes++;
   const x=plain.score(l,a);if(fee+x+R[j]>Math.min(C,best))continue;
   if(!seen.has(r))seen.set(r,flagged(r,b,2,1));
   best=Math.min(best,fee+x+seen.get(r));transitions++;
  }
 }
 return {bound:best/D,validFirstChoices:passes,secondProjectedStates:seen.size};
}
function encode(t){if(Number.isInteger(t)||t===null)return[1,0];const[a,x]=encode(t[0]),[b,y]=encode(t[1]);return[a+b,1+2*x+2**(2*a)*y];}
function project(T,m){
 if(Number.isInteger(T))return m.has(T)?1:0;
 const a=project(T[0],m),b=project(T[1],m);
 if(Number.isInteger(T[0])&&Number.isInteger(T[1])&&a&&b)return 2;
 return plain.join(a,b);
}
const labels=t=>Number.isInteger(t)?[t]:labels(t[0]).concat(labels(t[1]));
function member(T,a,b,k,h,bad){
 const A=new Set(labels(a)),B=new Set(labels(b)),I=project(T,A),J=project(T,B),P=project(T,new Set([...A,...B]));
 const cc=feeRows(P,A.size,plain.node(I).c,plain.node(J).c,k,h).filter(row=>row[0]===I&&row[1]===J&&row[2]===bad);
 if(!cc.length)throw Error("actual literal flagged projection not retained");
 return Math.min(...cc.map(row=>row[3]))/D;
}
return {encode,flagged,second,marked,orient,countSize,member,stat};

}
function F3(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return{check,layout,label,metadata};
}
function F4(makeAPI,makePlain,makeForce,makeLiteral,save,log,W,input,only){

const t0=Date.now();let phase="controls";const completed=[],data=[];
function check(where,stats){save({phase,where,stats,completed,data,elapsed:Date.now()-t0});if(Date.now()-t0>71000)throw Error("guard wall time");}
const a=makeAPI(40),P=makePlain(a,40,check),Q=makeForce(a,40,P,check),H=makeLiteral(a);
function raw(word){
 let j=0;function rec(){if(!(Math.floor(word/2**j++)%2))return null;return[rec(),rec()];}return rec();
}
const p=input[0],q=input[1];
const g=H.label(raw(p.l),[...Array(24).keys()]);
const grouped=[[8,10],[9,11],[12,14],[13,15],[16,18],[17,19],[20,22],[21,23]];
const firstGoodSecondBad=grouped.flatMap(([x,y],i)=>[i,x,y]),firstBad=firstGoodSecondBad.slice();[firstBad[0],firstBad[4]]=[firstBad[4],firstBad[0]];
const grid=[...Array(8).keys()].flatMap(i=>[i,8+i,16+i]);
function triples(t){
 if(Number.isInteger(t))return[];
 function leaves(s){return Number.isInteger(s)?[s]:leaves(s[0]).concat(leaves(s[1]));}
 const x=leaves(t);return x.length===3?[x]:triples(t[0]).concat(triples(t[1]));
}
function status(t){
 const b=triples(t).map(s=>[0,0,0].map((_,k)=>s.filter(x=>x>=8*k&&x<8*(k+1)).length));
 return {firstBad:b.some(x=>x[0]!==1),laterBad:b.some(x=>x[1]!==1||x[2]!==1)};
}
for(const [x,f,s]of [[firstBad,true,true],[firstGoodSecondBad,false,true],[grid,false,false]]){
 const R=H.label(raw(p.r),x),v=status(R),m=H.layout(g,R,24);
 if(v.firstBad!==f||v.laterBad!==s||m.common)throw Error("triplet violation control");
 const base=Q.member(R,g[0],g[1],3,1,f);
 // The second cut only makes sense after the first condition has passed.
 const second=f?null:Q.member(R,g[1][0],g[1][1],2,1,s);
 // Save the matched structural label class; not a search witness.
 data.push({type:"triples",firstBad:f,secondBad:s,firstFee:base,secondFee:second,common:m.common});
}
const L=H.label(raw(q.l),[...Array(24).keys()]);
function paired(t){if(Number.isInteger(t))return[];if(Number.isInteger(t[0])&&Number.isInteger(t[1]))return[t];return paired(t[0]).concat(paired(t[1]));}
function leafs(t){return Number.isInteger(t)?[t]:leafs(t[0]).concat(leafs(t[1]));}
function contained(X,R){
 const s=new Set(leafs(X[0]));return paired(R).filter(([a,b])=>s.has(a)===s.has(b)).length;
}
let seed=0x125e105d;function rand(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%n;}
let bad=null;
for(let k=0;k<24&&!bad;k++){
 const p=[...Array(24).keys()];for(let i=23;i>0;i--){const j=rand(i+1);[p[i],p[j]]=[p[j],p[i]];}
 const R=H.label(raw(q.r),p),m=H.layout(L,R,24),a=contained(L,R),b=contained(R,L);
 if(m.common===0&&a>0&&b>0)bad={a,b};
}
const good=[0,1].flatMap(r=>[0,1,2,3,4,5].flatMap(i=>[2*i+r,12+2*i+r])),G=H.label(raw(q.r),good);
if(!bad||contained(L,G)!==0||contained(G,L)!==0||H.layout(L,G,24).common!==0)throw Error("root-crossing controls");
data.push({type:"noncrossing",negativeCounts:[bad.a,bad.b],allCrossingCounts:[0,0]});
const positive=H.check(W[0],W[1],24);if(positive.exact!==40||positive.common!==0)throw Error("literal #256 positive");
log({controls:data,witnessA:positive.exact});
if(only)return {controls:data,witnessA:positive.exact};
const t=Date.now();let stop=null;
try{
 phase="triple grid first";
 const T=P.decode(p.r,true),U=P.decode(p.l,false);
 if(Q.countSize(T,3)!==8||P.node(Q.orient(U)[0]).n!==8||P.node(Q.orient(U)[1]).n!==16)throw Error("incorrect structural hypothesis");

 const first=Q.flagged(T,U,3,1)/a.D;
 completed.push({pattern:"triple first block",violatingMinimumThrough40:first,forced:first>38});log(completed.at(-1));
 if(first>38){
  phase="triple grid second";
  const v=Q.second(T,U);
  completed.push({pattern:"triple second/third blocks given first",...v,forced:v.bound>38});log(completed.at(-1));
 }
 phase="every cherry crosses, both directions";
 for(const [l,r]of [[q.l,q.r],[q.r,q.l]]){
  const u=P.decode(r,false),t=P.decode(l,true);
  if(P.node(t).c!==12||P.node(Q.orient(u)[0]).n!==12)throw Error("wrong all-cherry root shapes");
  const v=Q.marked(t,u);
  completed.push({pattern:"some original opposite cherry does not cross root",l,r,violatingMinimumThrough40:v,forced:v>38});log(completed.at(-1));
 }
}catch(e){if(!String(e.message).startsWith("guard "))throw e;stop=e.message;}
return {completed,data,stop,stats:Q.stat(),witnessA:positive.exact,mainMS:Date.now()-t,total:Date.now()-t0};

}
const V=F4(F0,F1,F2,F3,()=>{},()=>{},[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]],[{"l":21058867373647,"r":22757272806703},{"l":21058881474127,"r":21107199861967}],false);
if(V.stop||V.completed.map(x=>x.forced).join()!=="true,false,true,true"||V.completed[0].violatingMinimumThrough40!==38.90625||V.completed[1].bound!==36.75||V.completed[1].secondProjectedStates!==21||V.completed.slice(2).some(x=>x.violatingMinimumThrough40!==Infinity)||V.witnessA!==40)throw Error("receipt mismatch");
console.log(JSON.stringify(V));
```

<!-- stage: B -->
```javascript
function literalLib(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return{check,layout,label,metadata,literal};}
function B(shape,H,witness){

const I=[0,1,2,3,4,5], N=512, LIM=14;
function raw(word){let j=0;const rec=()=>Math.floor(word/2**j++)%2?[rec(),rec()]:null;return rec();}
function contract(t){if(t===null)return t;return t[0]===null&&t[1]===null?null:t.map(contract);}
function orders(t,k=0){
 if(t===null)return[[k]];
 const A=orders(t[0],k),B=orders(t[1],k+A[0].length);
 const aa=A.flatMap(a=>B.map(b=>a.concat(b)));
 if(JSON.stringify(t[0])===JSON.stringify(t[1]))aa.push(...A.flatMap(a=>B.map(b=>b.concat(a))));
 return aa;
}
function perms(a){
 if(a.length<2)return[a];const out=[];
 a.forEach((v,i)=>{for(const x of perms(a.filter((_,k)=>k!==i)))out.push([v,...x]);});
 return out;
}
const key=p=>p.join(""), PS=perms(I), id=new Map(PS.map((p,i)=>[key(p),i]));
const comp=(g,p)=>p.map(x=>g[x]);
const index=p=>id.get(key(p));
function path(t){
 let node=0,leaf=0,D=new Int8Array(36),S=new Int8Array(36);
 function walk(x){
  if(x===null)return[leaf++];
  const i=node++,a=walk(x[0]),b=walk(x[1]);
  for(const x of a)for(const y of b){D[x*6+y]=D[y*6+x]=i;S[x*6+y]=1;S[y*6+x]=-1;}
  return a.concat(b);
 }
 walk(t);return[D,S];
}
const V=shape.map(word=>contract(raw(word)));const [l,r]=V.map(t=>t[0]);
if(V.some(t=>JSON.stringify(t[0])!==JSON.stringify(t[1])))throw Error("inconsistent identical halves");
const GL=orders(l),GR=orders(r), [ld,ls]=path(l),[rd,rs]=path(r);
const W=PS.map(p=>{
 const C=new Int8Array(25);for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  const x=i*6+j,y=p[i]*6+p[j];
  C[5*ld[x]+rd[y]]+=ls[x]*rs[y];
 }
 const A=new Int8Array(32*5);
 for(let x=0;x<32;x++)for(let j=0;j<5;j++){
  let s=0;for(let i=0;i<5;i++)s+=C[5*i+j]*(x&(1<<i)?-1:1);A[5*x+j]=s;
 }
 return A;
});
function rightOrbit(p){return GR.map(g=>index(comp(g,p)));}
function left(p,g){return g.map(x=>p[x]);}
const reps=[],anchors=[];
for(let i=0;i<PS.length;i++){
 const p=PS[i],rp=rightOrbit(p);
 if(i===Math.min(...rp))reps.push(i);
 const orb=GL.flatMap(h=>rightOrbit(left(p,h)));
 if(i===Math.min(...orb))anchors.push(i);
}
function slab(i,j){
 const A=W[i],B=W[j],o=new Uint8Array(N);let max=0,sum=0,u=0;
 for(let a=0;a<80;a+=5)for(let b=0;b<160;b+=5){
  const v=Math.abs(A[a]+B[b])+Math.abs(A[a+1]+B[b+1])+Math.abs(A[a+2]+B[b+2])+Math.abs(A[a+3]+B[b+3])+Math.abs(A[a+4]+B[b+4]);
  o[u++]=v;if(v>max)max=v;sum+=v;
 }
 return {o,max,sum,i,j};
}
function profileKey(p){return String.fromCharCode(...p.o);}
const stats={roots:V,orders:[GL.length,GR.length],normalizedSlab0:anchors.length,normalizedSlab1:reps.length,counts:[],knownSmall:null};
const S=[[],[]],at=Date.now();
const modes=[anchors,reps];
for(let k=0;k<modes.length;k++){
 const keep=new Map();let tried=0,maxPass=0, hist={};
 for(const i of modes[k])for(let j=0;j<PS.length;j++){
  const z=slab(i,j);tried++;hist[z.max]=(hist[z.max]??0)+1;
  if(z.max<=LIM){maxPass++;keep.set(profileKey(z),z);}
  if(tried%2048===0&&Date.now()-at>90000)throw Error("profile benchmark guarded");
 }
 S[k]=[...keep.values()];
 stats.counts.push({tried,maxPass,uniqueProfiles:S[k].length,minimumSum:Math.min(...S[k].map(z=>z.sum)),peakHist:hist,ms:Date.now()-at});
}
stats.estCartesian=S[0].length*S[1].length;
stats.averages=[...new Set(S[0].flatMap(z=>[z.sum]))].sort((a,b)=>a-b).slice(0,20);

function literalControl(indices){
 const [i,j,k,m]=indices,P=[[PS[i],PS[k]],[PS[j],PS[m]]], q=[];
 for(let b=0;b<2;b++)for(let z=0;z<6;z++)for(let a=0;a<2;a++){
  const h=P[a][b].indexOf(z);q.push(2*(6*a+h)+b);
 }
 const L=H.label(raw(shape[0]),[...Array(24).keys()]),R=H.label(raw(shape[1]),q),A=H.layout(L,R,24);
 const f=slab(i,j),g=slab(k,m),p=f.o.map((x,k)=>x+g.o[k]);
 const expected=Math.max(...p)+24,mean=(f.sum+g.sum)/512+24, result=H.literal(A.M,A.C);
 const swapped=H.literal(A.T,A.C);
 if(A.common||A.C!==24||A.M.at(-1).some(x=>x!==0)||A.T.at(-1).some(x=>x!==0)||expected!==result.actual||expected!==swapped.actual||mean!==result.mean/2**24)throw Error("mismatch chord geometry");
 return {indices,A:result.actual,mean,common:A.common,labels:q};
}
const lo=S.map(x=>x.filter(z=>z.sum===3520));
const controls=[[0,0,0,0],[7,913%720,339,471],[194,643,213,657],[281,481,670,719]].map(literalControl);

const hist={};let meanExcluded=0,nLow=0,survivors=0,checked=0,tight=null;
for(const a of S[0])for(const b of S[1]){
 if(a.sum+b.sum>14*512){meanExcluded++;continue;}
 nLow++;let best=0;
 for(let i=0;i<512;i++){best=Math.max(best,a.o[i]+b.o[i]);checked++;}
 hist[best]=(hist[best]??0)+1;
 if(best<=14)survivors++;if(best===16&&!tight)tight=[a.i,a.j,b.i,b.j];
}
const P=lo[1],words=(P.length+31)>>5;
if(P.length%32)throw Error("mask guard: pad final word");
const F=Array.from({length:512*8},()=>new Uint32Array(words));
for(let p=0;p<P.length;p++)for(let s=0;s<512;s++)for(let q=P[p].o[s]>>1;q<8;q++)F[8*s+q][p>>5]|=1<<(p&31);
let vetoed=0,bitSteps=0;
for(const a of P){
 const bits=new Uint32Array(words).fill(0xffffffff);
 for(let s=0;s<512;s++){
  const q=(14-a.o[s])>>1;if(q<0){bits.fill(0);break;}
  const C=F[8*s+q];let u=0;
  for(let j=0;j<words;j++)u|=(bits[j]&=C[j]);
  bitSteps++;if(!u)break;
 }
 if(bits.every(x=>x===0))vetoed++;
}
const tightControl=literalControl(tight),control256=H.check(witness[0],witness[1],24);
if(controls.map(x=>x.A).join()!=="84,60,40,64"||stats.counts.map(x=>x.uniqueProfiles).join()!=="280,1504"||meanExcluded!==356608||nLow!==64512||checked!==33030144||survivors||tightControl.A!==40||control256.exact!==40||vetoed!==576||bitSteps!==71501)throw Error("literal/closure receipt mismatch");
return {stats,controls,tightControl,control256:control256.exact,hist,meanExcluded,nLow,survivors,checked,independentJoin:{vetoed,bitSteps,slabProfiles:P.length}};
}
const R=B([21058881474127,21107199861967],literalLib((function(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

})(40)),[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]]);
console.log(JSON.stringify(R));
```

<!-- stage: aOccupancy -->
```javascript
function makeAPI(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};
}
function literal(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return{check,layout,label,metadata,literal};}
function pass(H,witness){

const begin=Date.now(), lim=72;
const weights=[0,1,2,0,1,1,2], atoms=[[0,2,2],[0,1,2],[0,1,1],[2,0,2],[1,0,2],[2,0,1],[1,0,1]];
const marks=[0,1,2,3,4,5,6].map(i=>[String(i),weights[i]]);
function gen(a){
 const out=[];for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++)out.push([a[i][0]+a[j][0],a[i][1]+a[j][1]]);
 return out;
}
const g1=gen(marks),g2=gen(g1),G=gen(g2).filter(x=>x[1]===8).map(x=>x[0]);
if(g1.length!==28||g2.length!==406||G.length!==14095||new Set(G).size!==G.length)throw Error("occupation orbit count");
function raw(word){let j=0;const rec=()=>Math.floor(word/2**j++)%2?[rec(),rec()]:null;return rec();}
const refs=[21058867373647,22757272806703];
const label=H.label, R=raw(refs[1]), Right=H.metadata(label(R,[...Array(24).keys()]),24);
const rid=[],id=Right.ch.map(x=>x?-1:rid.push(0)-1);
if(rid.length!==15)throw Error("incorrect right shape");
const tshort=new Uint16Array(24*24),tid=new Int8Array(24*24);
for(let i=0;i<24;i++)for(let j=i+1;j<24;j++){const k=id[Right.lca[24*i+j]];tid[24*i+j]=k;tshort[24*i+j]=k===-1?0:1<<k;}
function match(a){
 if(!a.length)return[[]];
 const o=[];for(let i=1;i<a.length;i++)for(const b of match(a.filter((_,k)=>k!==0&&k!==i)))o.push([a[0],a[i],...b]);
 return o;
}
const K=match([0,1,2,3,4,5,6,7]);
if(K.length!==105||new Set(K.map(x=>x.join(""))).size!==105)throw Error("bad matching enumeration");
const Npop=new Uint8Array(1<<15);for(let i=1;i<Npop.length;i++)Npop[i]=Npop[i>>>1]+(i&1);
function roots(c){
 const top=new Int8Array(15),mid=new Int8Array(15),P=[[],[],[]];
 for(let i=0;i<24;i++){
  P[c[i]].push(i);
  for(let j=i+1;j<24;j++){
   const a=c[i],b=c[j],s=24*i+j,k=tid[s];
   if(a===b||k===-1)continue;
   (a===0||b===0?top:mid)[k]+=(a<b?1:-1)*Right.sgn[s];
  }
 }
 return {top,mid,P};
}
function masks(top,mid,s){
 let base=0,z=0,o=0,t=0;
 for(let j=0;j<15;j++){
  const v=Math.abs(top[j]+s*mid[j]);base+=v;
  if(v===0)z|=1<<j;if(v===1)o|=1<<j;if(v===2)t|=1<<j;
 }
 return [4*base,z,o,t];
}
function cost(m,a,b,c){
 const [base,z,o,t]=m, x=a|b|c,y=(a&b)|(a&c)|(b&c),w=a&b&c;
 return base+4*Npop[z&x]+2*Npop[z&w]+2*Npop[o&y]+Npop[t&w];
}
function parities(P){
 let all=0;
 const tab=[];
 for(let a=0;a<8;a++)for(let b=a+1;b<8;b++){
  const q=tshort[24*P[a]+P[b]];tab[8*a+b]=q;all^=q;
 }
 const S=new Set();
 outer:for(const m of K){
  let q=all;
  for(let i=0;i<8;i+=2){const t=tab[8*m[i]+m[i+1]];if(!t)continue outer;q^=t;}
  S.add(q);
 }
 return [...S];
}
const cols=s=>Array.from(s,k=>atoms[+k]).flat();
function symbolic(t,shift){
 let z=0;for(let bits=0;bits<1<<t;bits++){
  let k=shift;for(let i=0;i<t;i++)k+=(bits>>i&1)?1:-1;
  z+=Math.abs(k);
 }
 return z/(1<<t);
}
for(let n=0;n<4;n++)for(let s=-9;s<=9;s++){
 const m=masks([s,...new Array(14).fill(99)],new Array(15).fill(0),1),c=cost(m,n>0?1:0,n>1?1:0,n>2?1:0)/4-14*99;
 if(c!==symbolic(n,s))throw Error("parity expectation mismatch");
}
function control(X){
 const L=H.label(raw(refs[0]),[...Array(24).keys()]),r=H.label(R,X),m=H.layout(L,r,24),colour=X.map(x=>Math.floor(x/8)),root=roots(colour);
 if(m.common||m.C!==20||m.M.length!==11||m.M[0].length!==15)throw Error("control scope");
 if(root.top.some((v,j)=>v!==m.M[10][j])||root.mid.some((v,j)=>v!==m.M[9][j]))throw Error("literal signed root mismatch");
 const PR=root.P.map((p,k)=>{
  let q=0;for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
   const a=p[i],b=p[j];if((X[a]^1)!==X[b])q^=tshort[24*a+b];
  }
  if(!parities(p).includes(q))throw Error("actual left matching not present");
  for(let j=0;j<15;j++){let z=0;for(let h=0;h<3;h++)z+=m.M[3*k+h][j];if(((q>>j)&1)!==(z&1))throw Error("three-row parity wrong");}
  return q;
 });
 const e=[1,-1].map(s=>{
  const lower=cost(masks(root.top,root.mid,s),...PR)/4;
  let exact=0;
  for(let bits=0;bits<512;bits++)for(let j=0;j<15;j++){
   let c=root.top[j]+s*root.mid[j];
   for(let i=0;i<9;i++)c+=m.M[i][j]*(bits>>i&1?1:-1);
   exact+=Math.abs(c);
  }
  exact/=512;if(lower>exact)throw Error("parity lower bound unsound");return {lower,exact};
 });
 return {labels:X,means:e,exactAgreement:H.literal(m.M,m.C).actual};
}
const grouped=[[8,10],[9,11],[12,14],[13,15],[16,18],[17,19],[20,22],[21,23]];
const controls=[grouped.flatMap(([x,y],i)=>[i,x,y]),[...Array(8).keys()].flatMap(i=>[i,8+i,16+i])].map(control);
const wc=H.check(witness[0],witness[1],24);if(wc.exact!==40||wc.common)throw Error("exact #256 control");
const hist={},cuts=[],live=[],conditionalSamples={};let done=0,loops=0,matchingStates=0,guard=null;
const exc={root:0,noMatching:0,parity:0};
for(const g of G){
 try{
  if((done&255)===0&&(Date.now()-begin>70000||loops>4e7))throw Error("guard allocation/time");
  const {top,mid,P}=roots(cols(g)),m=masks(top,mid,1),n=masks(top,mid,-1),base=Math.max(m[0],n[0])/4;
  hist[base]=(hist[base]??0)+1;
  if(base>18){exc.root++;cuts.push([g,"root",base]);done++;continue;}
  const A=P.map(parities).sort((a,b)=>a.length-b.length);
  matchingStates+=A.reduce((s,z)=>s+z.length,0);
  if(A[0].length===0){exc.noMatching++;cuts.push([g,"matching",null]);done++;continue;}
  let viable=null;
  outer:for(const a of A[0]){
   if(cost(m,a,0,0)>lim||cost(n,a,0,0)>lim)continue;
   for(const b of A[1]){
    if(cost(m,a,b,0)>lim||cost(n,a,b,0)>lim)continue;
    for(const c of A[2]){
     loops++;
     const r=cost(m,a,b,c),s=cost(n,a,b,c);
     if(r<=lim&&s<=lim){viable=[r/4,s/4];break outer;}
     if((loops&65535)===0&&(Date.now()-begin>70000||loops>4e7))throw Error("guard projection products");
    }
   }
  }
  if(viable){live.push(g);const q=viable.join("|");conditionalSamples[q]=(conditionalSamples[q]??0)+1;}
  else {exc.parity++;cuts.push([g,"parity",null]);}
  done++;
 }catch(e){if(!e.message.startsWith("guard "))throw e;guard=e.message;break;}
}

function occupancyControl(g){
 const {P,top,mid}=roots(cols(g)),U=P.map(parities),m=masks(top,mid,1),n=masks(top,mid,-1);
 let pick=null;
 outer:for(const a of U[0])for(const b of U[1])for(const c of U[2])if(cost(m,a,b,c)<=lim&&cost(n,a,b,c)<=lim){pick=[a,b,c];break outer;}
 if(!pick)throw Error("known surviving pattern lost parity support");
 const X=Array(24).fill(-1);
 for(let k=0;k<3;k++){
  const p=P[k];let all=0;
  for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)all^=tshort[24*p[i]+p[j]];
  const w=K.find(q=>{
   let par=all;for(let i=0;i<8;i+=2){const t=tshort[24*p[q[i]]+p[q[i+1]]];if(!t)return false;par^=t;}
   return par===pick[k];
  });
  if(!w)throw Error("matched parity not convertible to cherries");
  for(let j=0;j<8;j++)X[p[w[j]]]=8*k+j;
 }
 const x=control(X);
 if(x.means.some(q=>q.lower>18))throw Error("support did not survive literal parity test");
 return {g,conditionalBounds:x.means,agreement:x.exactAgreement,labels:x.labels};
}
const unbalancedMatched=occupancyControl("02114455");
const balancedMatched=occupancyControl("11111111");

return {unbalancedMatched,balancedMatched,coverage:G.length,done,loops,matchingStates,hist,exc,live,cuts,conditionalSamples,controls,control256:wc.exact,guard,ms:Date.now()-begin};
}
const r=pass(literal(makeAPI(40)),[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]]);
if(r.guard||r.coverage!==14095||r.done!==14095||r.exc.root!==13417||r.exc.parity!==51||r.exc.noMatching!==0||r.live.length!==627||r.control256!==40||r.unbalancedMatched.g!=="02114455")throw Error("receipt mismatch");
if(typeof process!=="undefined"&&process.argv.includes("--ledger"))console.log(r.live.join("\n"));else console.log(JSON.stringify({...r,live:r.live.length,cuts:r.cuts.length}));
```

<!-- stage: aBlocks -->
```javascript
function API(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};
}
function literal(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return{check,layout,label,metadata,literal};}
function pass(H,selected,literalLabels){

const start=Date.now();
function raw(word){let j=0;const rec=()=>Math.floor(word/2**j++)%2?[rec(),rec()]:null;return rec();}
const [LW,RW]=[21058867373647,22757272806703], rhs=raw(RW), I=[...Array(24).keys()];
const R=H.metadata(H.label(rhs,I),24), D=[];const order=R.ch.map(x=>x?-1:D.push(0)-1);
const Q=R.lca.map(x=>order[x]), S=R.sgn;
const atoms=[[0,2,2],[0,1,2],[0,1,1],[2,0,2],[1,0,2],[2,0,1],[1,0,1]];
const patterns=[[0,1,2,3],[0,2,1,3],[0,3,1,2]];
function match(xs){
 if(xs.length===0)return[[]];return xs.slice(1).flatMap((y,i)=>match(xs.filter((x,j)=>j!==0&&j!==i+1)).map(p=>[[xs[0],y],...p]));
}
const M=match([0,1,2,3,4,5,6,7]), W=15;
function roots(c){
 const a=new Int8Array(W),b=new Int8Array(W),P=[[],[],[]];
 for(let i=0;i<24;i++){
  P[c[i]].push(i);
  for(let j=i+1;j<24;j++){
   const q=Q[24*i+j],u=c[i],v=c[j];if(q<0||u===v)continue;
   (u===0||v===0?a:b)[q]+=(u<v?1:-1)*S[24*i+j];
  }
 }
 return {P,top:a,mid:b,plus:a.map((v,j)=>Math.abs(v+b[j])),minus:a.map((v,j)=>Math.abs(v-b[j]))};
}
function add(target,A,B){
 for(const i of A)for(const j of B){
  const q=Q[24*i+j];if(q>=0)target[q]+=S[24*i+j];
 }
}
const CV=new Map();
function prepare(u,v,w){
 const A=[Math.abs(u),Math.abs(v),Math.abs(w)].sort((a,b)=>b-a), key=(A[0]<<8)|(A[1]<<4)|A[2];
 let c=CV.get(key);
 if(!c){const [x,y,z]=A;const d=[Math.abs(x+y+z),Math.abs(x+y-z),Math.abs(x-y+z),Math.abs(x-y-z)];c=Array.from({length:3},(_,k)=>{
  const sh=k===0?[0,0,0,0]:k===1?[-1,-1,1,1]:[-2,0,0,2];
  return Uint16Array.from({length:32},(_,s)=>d.reduce((m,p)=>m+sh.reduce((n,q)=>n+Math.max(Math.abs(s+q),p),0),0));
 });CV.set(key,c);}
 return [key,c];
}
function assignments(P,G){
 const acc=new Map(),a=new Int8Array(W),b=new Int8Array(W),c=new Int8Array(W);
 for(const X of M){
  const t=X.map(x=>x.map(i=>P[i]));if(t.some(([i,j])=>Q[24*i+j]<0))continue;
  for(const [i,j,k,l]of patterns){
   a.fill(0);b.fill(0);c.fill(0);add(a,t[i],t[j]);add(b,t[k],t[l]);add(c,t[i].concat(t[j]),t[k].concat(t[l]));
   let plus=0,minus=0;const ids=[],C=[];
   for(let h=0;h<W;h++){
    const [key,cv]=prepare(a[h],b[h],c[h]);ids.push(key);C.push(cv);plus+=cv[0][G.plus[h]];minus+=cv[0][G.minus[h]];
   }
   if(plus<=18*16&&minus<=18*16){
    const key=ids.join(","), z=acc.get(key)??{ids,C,plus,minus,fills:[]};
    z.fills.push(t[i].concat(t[j],t[k],t[l]));acc.set(key,z);
   }
  }
 }
 return [...acc.values()];
}
function step(g){
 const G=roots([...g].flatMap(x=>atoms[+x])), A=G.P.map(p=>assignments(p,G)), sizes=A.map(x=>x.length);
 return {g,G,A,sizes};
}

const cache=new Map(); let combos=0,conv=0;
function digits(x){return [x>>8,x>>4&15,x&15];}
function joined(a,b,c,s){
 const d=[a,b,c].sort((u,v)=>u-v),key=d.join(",")+"|"+s;
 if(cache.has(key))return cache.get(key);
 let q=Int32Array.from([1]),F=0;
 for(const x of d.flatMap(digits))if(x){
  const v=new Int32Array(q.length+2*x);
  for(let i=0;i<q.length;i++)if(q[i]){v[i]+=q[i];v[i+2*x]+=q[i];}
  q=v;F+=x;
 }
 let z=0,k=0;for(let i=0;i<q.length;i++)if(q[i]){z+=Math.abs(s+i-F)*q[i];k+=q[i];}
 z*=512/k;cache.set(key,z);conv++;return z;
}
function direct(LB){
 const left=H.label(raw(LW),I),right=H.label(rhs,LB);
 const c=LB.map(i=>Math.floor(i/8)),G=roots(c), m=H.layout(left,right,24);
 if(m.common||m.C!==20)throw Error("literal not common-free");
 const v=[[],[],[]];
 for(let j=0;j<W;j++)for(let k=0;k<3;k++)v[k].push(prepare(m.M[3*k][j],m.M[3*k+1][j],m.M[3*k+2][j])[0]);
 const means=[G.plus,G.minus].map(s=>s.reduce((r,x,j)=>r+joined(v[0][j],v[1][j],v[2][j],x),0)/512);
 const exact=[1,-1].map(s=>{
  let z=0;for(let i=0;i<512;i++)for(let j=0;j<W;j++){
   let q=m.M[10][j]+s*m.M[9][j];
   for(let h=0;h<9;h++)q+=m.M[h][j]*(i>>h&1?1:-1);
   z+=Math.abs(q);
  }
  return z/512;
 });
 if(means.join()!==exact.join())throw Error("literal column convolution mismatch");
 return {labels:LB,conditionalMeans:means,agreement:H.literal(m.M,m.C).actual};
}
function fullCheck(x){
 if(x.sizes.includes(0))return {g:x.g,outcome:"single",sizes:x.sizes};
 const {G,A}=x;
 let min=Infinity,best=null,total=0,count=0;const accepted=[];
 for(const u of A[0])for(const v of A[1])for(const w of A[2]){
  let a=0,b=0;for(let j=0;j<W;j++){a+=joined(u.ids[j],v.ids[j],w.ids[j],G.plus[j]);b+=joined(u.ids[j],v.ids[j],w.ids[j],G.minus[j]);}
  total++;combos++;const z=Math.max(a,b);
  if(z<min){min=z;best=[a/512,b/512];} if(z<=18*512){count++;accepted.push([u.fills,v.fills,w.fills]);}
 }
 return {g:x.g,outcome:count?"live":"joint",sizes:x.sizes,total,minimum:min/512,best,count,accepted};
}
const n0=joined(0,0,0,0),n1=joined(256,256,256,0),n2=joined(256,256,256,2);
if(n0!==0||n1!==768||n2!==1152)throw Error("synthetic shifted three-block expectations");
const out=[];let guard=null;
for(const g of selected){
 if(Date.now()-start>73000||combos>2e6){guard="guard joint phase";break;}
 out.push(fullCheck(step(g)));
}
const explicit=literalLabels.map(direct);
return {out,ms:Date.now()-start,curveKinds:CV.size,conv,combos,explicit,guard};
}
const r=pass(literal(API(40)),["02114455","02114545","02141455","02141545","02144455","02144545","02144555","02151445","02151544","02154445","02154455","02154545","02364455","02364545","02441155","02441455","02441515","02441545","02441555","02443655","02444455","02444545","02444555","02445555","02451145","02451415","02451445","02451455","02451544","02451545","02453645","02454445","02454455","02454545","02454555","02551144","02551414","02551444","02551445","02551544","02553644","02554444","02554445","02554455","02554545","06064455","06064545","06111145","06111415","06111445","06111455","06111544","06111545","06114445","06114455","06114545","06114555","06141115","06141145","06141155","06141415","06141445","06141455","06141515","06141544","06141545","06141555","06144445","06144455","06144545","06144555","06145555","06151114","06151144","06151145","06151414","06151415","06151444","06151445","06151455","06151544","06151545","06154444","06154445","06154455","06154545","06154555","06234455","06234545","06364455","06364545","06440655","06441115","06441145","06441155","06441415","06441445","06441455","06441515","06441544","06441545","06441555","06442355","06443655","06444445","06444455","06444545","06444555","06445555","06450645","06451111","06451114","06451115","06451144","06451145","06451155","06451414","06451415","06451444","06451445","06451455","06451515","06451544","06451545","06451555","06452345","06453645","06454444","06454445","06454455","06454545","06454555","06455555","06551114","06551144","06551145","06551414","06551415","06551444","06551445","06551455","06551544","06551545","06552344","06553644","06554444","06554445","06554455","06554545","06554555","11111111","11111114","11111115","11111136","11111144","11111145","11111155","11111414","11111415","11111436","11111444","11111445","11111455","11111515","11111536","11111544","11111545","11111555","11112345","11113644","11113645","11113655","11114444","11114445","11114455","11114545","11114555","11115555","11141114","11141115","11141136","11141144","11141145","11141155","11141414","11141415","11141436","11141444","11141445","11141455","11141515","11141523","11141536","11141544","11141545","11141555","11142345","11142355","11143644","11143645","11143655","11144444","11144445","11144455","11144545","11144555","11145555","11151115","11151136","11151144","11151145","11151155","11151414","11151415","11151423","11151436","11151444","11151445","11151455","11151515","11151536","11151544","11151545","11151555","11152344","11152345","11153644","11153645","11153655","11154444","11154445","11154455","11154545","11154555","11155555","11231145","11231415","11231445","11231455","11231544","11231545","11234445","11234455","11234545","11234555","11361144","11361145","11361155","11361414","11361415","11361444","11361445","11361455","11361515","11361544","11361545","11361555","11363645","11364444","11364445","11364455","11364545","11364555","11365555","11441144","11441145","11441155","11441414","11441415","11441436","11441444","11441445","11441455","11441515","11441523","11441536","11441544","11441545","11441555","11442345","11442355","11443644","11443645","11443655","11444444","11444445","11444455","11444545","11444555","11445555","11451145","11451155","11451414","11451415","11451423","11451436","11451444","11451445","11451455","11451515","11451523","11451536","11451544","11451545","11451555","11452344","11452345","11452355","11453636","11453644","11453645","11453655","11454444","11454445","11454455","11454545","11454555","11455555","11551155","11551414","11551415","11551423","11551436","11551444","11551445","11551455","11551515","11551536","11551544","11551545","11551555","11552344","11552345","11553644","11553645","11553655","11554444","11554445","11554455","11554545","11554555","11555555","14141414","14141415","14141436","14141444","14141445","14141455","14141515","14141523","14141536","14141544","14141545","14141555","14142345","14142355","14143644","14143645","14143655","14144444","14144445","14144455","14144545","14144555","14145555","14151415","14151423","14151436","14151444","14151445","14151455","14151515","14151523","14151536","14151544","14151545","14151555","14152344","14152345","14152355","14153636","14153644","14153645","14153655","14154444","14154445","14154455","14154545","14154555","14155555","14231445","14231455","14231515","14231544","14231545","14231555","14234445","14234455","14234545","14234555","14235555","14361444","14361445","14361455","14361515","14361536","14361544","14361545","14361555","14363645","14363655","14364444","14364445","14364455","14364545","14364555","14365555","14441444","14441445","14441455","14441515","14441523","14441536","14441544","14441545","14441555","14442345","14442355","14443644","14443645","14443655","14444444","14444445","14444455","14444545","14444555","14445555","14451445","14451455","14451515","14451523","14451536","14451544","14451545","14451555","14452344","14452345","14452355","14453636","14453644","14453645","14453655","14454444","14454445","14454455","14454545","14454555","14455555","14551455","14551515","14551523","14551536","14551544","14551545","14551555","14552344","14552345","14552355","14553636","14553644","14553645","14553655","14554444","14554445","14554455","14554545","14554555","14555555","15151515","15151536","15151544","15151545","15151555","15152344","15152345","15153644","15153645","15153655","15154444","15154445","15154455","15154545","15154555","15155555","15231544","15231545","15234444","15234445","15234455","15234545","15234555","15361544","15361545","15361555","15363644","15363645","15364444","15364445","15364455","15364545","15364555","15365555","15441544","15441545","15441555","15442344","15442345","15442355","15443636","15443644","15443645","15443655","15444444","15444445","15444455","15444545","15444555","15445555","15451545","15451555","15452344","15452345","15452355","15453636","15453644","15453645","15453655","15454444","15454445","15454455","15454545","15454555","15455555","15551555","15552344","15552345","15553644","15553645","15553655","15554444","15554445","15554455","15554545","15554555","15555555","23234455","23234545","23364455","23364545","23442355","23443655","23444445","23444455","23444545","23444555","23445555","23452345","23453645","23454444","23454445","23454455","23454545","23454555","23455555","23553644","23554444","23554445","23554455","23554545","23554555","36364445","36364455","36364545","36364555","36443645","36443655","36444444","36444445","36444455","36444545","36444555","36445555","36453645","36453655","36454444","36454445","36454455","36454545","36454555","36455555","36554444","36554445","36554455","36554545","36554555","36555555","44444444","44444445","44444455","44444545","44444555","44445555","44454445","44454455","44454545","44454555","44455555","44554455","44554545","44554555","44555555","45454545","45454555","45455555","45554555","45555555","55555555"],[[0,16,18,1,8,10,2,9,17,3,11,19,12,4,20,13,5,21,22,6,14,23,7,15],[0,8,16,1,9,17,2,10,18,3,11,19,4,12,20,5,13,21,6,14,22,7,15,23]]);
const live=r.out.filter(x=>x.outcome==="live");if(r.guard||r.out.length!==627||r.out.filter(x=>x.outcome==="single").length!==492||r.out.filter(x=>x.outcome==="joint").length!==130||r.combos!==2090||live.map(x=>x.g).join()!=="44445555,44454555,44554455,44554545,45454545"||live.some(v=>v.count!==1||v.minimum!==17.75||v.accepted[0].some(a=>a.length!==32)))throw Error("receipt mismatch");
console.log(JSON.stringify({...r,out:r.out.filter(x=>x.outcome==="live")}));
```

<!-- stage: aSigned -->
```javascript
function api(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};
}
function literal(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return{check,layout,label,metadata,literal};}
function normalize(H,input){

const start=Date.now(), W=15;
function raw(word){let j=0;const rec=()=>Math.floor(word/2**j++)%2?[rec(),rec()]:null;return rec();}
const words=[21058867373647,22757272806703], [L,R]=words.map(raw), I=[...Array(24).keys()];
const MR=H.metadata(H.label(R,I),24),D=[];const ir=MR.ch.map(x=>x?-1:D.push(0)-1);
const Q=MR.lca.map(x=>ir[x]), S=MR.sgn;
const atoms=[[0,2,2],[0,1,2],[0,1,1],[2,0,2],[1,0,2],[2,0,1],[1,0,1]];
function rootRows(g){
 const a=new Int8Array(W),b=new Int8Array(W),c=[...g].flatMap(x=>atoms[+x]);
 for(let i=0;i<24;i++)for(let j=i+1;j<24;j++){
  const q=Q[24*i+j],u=c[i],v=c[j];if(q<0||u===v)continue;
  (u===0||v===0?a:b)[q]+=(u<v?1:-1)*S[24*i+j];
 }
 return {a,b,c};
}
function row(A,B){
 const out=new Int8Array(W);
 for(const i of A)for(const j of B){const t=24*i+j,q=Q[t];if(q>=0)out[q]+=S[t];}
 return out;
}
function three(p){
 return [row(p.slice(0,2),p.slice(2,4)),row(p.slice(4,6),p.slice(6,8)),row(p.slice(0,4),p.slice(4,8))];
}
function canon(rows){
 const out=rows.map(a=>a.find(x=>x!==0)<0?a.map(x=>-x):a);
 out.sort((a,b)=>{for(let i=0;i<W;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;});
 return out;
}
function indexBlock(fills,c,k){
 const out=new Map();
 for(const p of fills){
  if(p.length!==8||new Set(p).size!==8||p.some(x=>c[x]!==k))throw Error("invalid retained filling");
  const a=canon(three(p)),id=a.map(x=>x.join(",")).join("|"), z=out.get(id);
  if(z)z.multiplicity++;
  else out.set(id,{a,p,multiplicity:1});
 }
 return [...out.values()];
}
const groups=input.map(v=>{
 if(v.accepted.length!==1)throw Error("not one unsigned support tuple");
 const {a,b,c}=rootRows(v.g), P=v.accepted[0].map((p,k)=>indexBlock(p,c,k));
 return {g:v.g,a,b,P};
});
const sizes=groups.map(({g,P})=>({g,sizes:P.map(a=>a.length),product:P.reduce((xs,q)=>xs*q.length,1)}));
return {groups,sizes,ms:Date.now()-start};
}
function join(groups,limit){

function dotTerms(Z){
 return Int8Array.from({length:8*15},(_,i)=>{
  const m=Math.floor(i/15),j=i%15;
  return Z[0][j]*(m&1?1:-1)+Z[1][j]*(m&2?1:-1)+Z[2][j]*(m&4?1:-1);
 });
}
const T=groups.map(g=>({...g,P:g.P.map(p=>p.map(x=>({...x,signs:dotTerms(x.a)})))}));
let coordinates=0;
function maximise({a,b},x,y,z,cut=Infinity){
 let max=-1,hit=null;
 const u=x.signs,v=y.signs,w=z.signs;
 const bridge=new Int16Array(15);
 for(let k=0;k<2;k++)for(let i=0;i<120;i+=15)for(let j=0;j<120;j+=15){
  for(let t=0;t<15;t++)bridge[t]=a[t]+(k?b[t]:-b[t])+u[i+t]+v[j+t];
  for(let h=0;h<120;h+=15){
   let val=0;for(let t=0;t<15;t++)val+=Math.abs(bridge[t]+w[h+t]);
   coordinates++;
   if(val>max){max=val;hit=[k,i/15,j/15,h/15];}
   if(max>=cut)return{max,hit,early:true};
  }
 }
 return {max,hit,early:false};
}
function originalLabels(x,y,z){
 const out=new Array(24);[x,y,z].forEach(({p},k)=>p.forEach((j,i)=>{out[j]=8*k+i;}));
 if(!out.every((v,i)=>Number.isInteger(v)))throw Error("missing reconstructed label");
 return out;
}
function signCertificate(g,x,y,z,M){
 const [r,u,v,w]=M.hit, picks=[u,v,w];
 const R=new Int8Array(15), X=[];
 [x,y,z].forEach((p,i)=>{for(let k=0;k<3;k++)X.push(picks[i]>>k&1?1:-1);});X.push(r?1:-1,1);
 const leftRows=[...x.a,...y.a,...z.a,g.b,g.a];
 for(let j=0;j<15;j++){
  let b=0;for(let i=0;i<11;i++)b+=leftRows[i][j]*X[i];
  R[j]=b<0?-1:1;
 }
 let val=0;
 for(let i=0;i<11;i++){
  let s=0;for(let j=0;j<15;j++)s+=leftRows[i][j]*R[j];val+=X[i]*s;
 }
 if(val!==M.max)throw Error("unsigned/transposed certificate mismatch");
 return {left:X,right:Array.from(R),folded:val};
}
const started=Date.now(), ledger=[];let guard=null,checked=0;
outer:for(const g of T){
 const out={g:g.g,n:0,floor:Infinity,tight:null,histWitness:{},survivors:[]};
 for(const a of g.P[0])for(const b of g.P[1])for(const c of g.P[2]){
  if((checked&255)===0&&Date.now()-started>70000){guard="guard signed enumeration";ledger.push(out);break outer;}
  const initial=Number.isFinite(out.floor)?out.floor:Infinity;
  const m=maximise(g,a,b,c,initial);
  if(m.max<out.floor){out.floor=m.max;out.tight={layout:originalLabels(a,b,c),certificate:signCertificate(g,a,b,c,m),allSigns:!m.early};}
  const val=signCertificate(g,a,b,c,m).folded;
  out.histWitness[val]=(out.histWitness[val]??0)+1;
  if(val<=18)out.survivors.push({max:val,layout:originalLabels(a,b,c),fullyScored:!m.early});
  checked++;out.n++;
  if(checked>=limit){ledger.push(out);break outer;}
 }
 ledger.push(out);
}
return {ledger,checked,coordinatedSigns:coordinates,guard,ms:Date.now()-started};
}

function raw(word){let j=0;const rec=()=>Math.floor(word/2**j++)%2?[rec(),rec()]:null;return rec();}
const H=literal(api(40));
const Q=normalize(H,[{"g":"44445555","accepted":[[[[1,13,7,19,4,16,10,22],[1,13,10,22,4,16,7,19],[1,13,7,22,4,16,10,19],[1,13,10,19,4,16,7,22],[1,13,10,22,4,19,7,16],[1,13,7,22,4,19,10,16],[1,13,10,19,4,22,7,16],[1,13,7,19,4,22,10,16],[1,16,7,19,4,13,10,22],[1,16,10,22,4,13,7,19],[1,16,7,22,4,13,10,19],[1,16,10,19,4,13,7,22],[1,16,10,22,4,19,7,13],[1,16,7,22,4,19,10,13],[1,16,10,19,4,22,7,13],[1,16,7,19,4,22,10,13],[1,19,7,16,4,13,10,22],[1,19,10,16,4,13,7,22],[1,19,7,13,4,16,10,22],[1,19,10,13,4,16,7,22],[1,19,7,13,4,22,10,16],[1,19,10,16,4,22,7,13],[1,19,7,16,4,22,10,13],[1,19,10,13,4,22,7,16],[1,22,7,16,4,13,10,19],[1,22,10,16,4,13,7,19],[1,22,7,13,4,16,10,19],[1,22,10,13,4,16,7,19],[1,22,7,13,4,19,10,16],[1,22,10,16,4,19,7,13],[1,22,7,16,4,19,10,13],[1,22,10,13,4,19,7,16]],[[0,14,6,20,3,17,9,23],[0,14,9,23,3,17,6,20],[0,14,6,23,3,17,9,20],[0,14,9,20,3,17,6,23],[0,14,9,23,3,20,6,17],[0,14,6,23,3,20,9,17],[0,14,9,20,3,23,6,17],[0,14,6,20,3,23,9,17],[0,17,6,20,3,14,9,23],[0,17,9,23,3,14,6,20],[0,17,6,23,3,14,9,20],[0,17,9,20,3,14,6,23],[0,17,9,23,3,20,6,14],[0,17,6,23,3,20,9,14],[0,17,9,20,3,23,6,14],[0,17,6,20,3,23,9,14],[0,20,6,17,3,14,9,23],[0,20,9,17,3,14,6,23],[0,20,6,14,3,17,9,23],[0,20,9,14,3,17,6,23],[0,20,6,14,3,23,9,17],[0,20,9,17,3,23,6,14],[0,20,6,17,3,23,9,14],[0,20,9,14,3,23,6,17],[0,23,6,17,3,14,9,20],[0,23,9,17,3,14,6,20],[0,23,6,14,3,17,9,20],[0,23,9,14,3,17,6,20],[0,23,6,14,3,20,9,17],[0,23,9,17,3,20,6,14],[0,23,6,17,3,20,9,14],[0,23,9,14,3,20,6,17]],[[2,12,8,18,5,15,11,21],[2,12,11,21,5,15,8,18],[2,12,8,21,5,15,11,18],[2,12,11,18,5,15,8,21],[2,12,11,21,5,18,8,15],[2,12,8,21,5,18,11,15],[2,12,11,18,5,21,8,15],[2,12,8,18,5,21,11,15],[2,15,8,18,5,12,11,21],[2,15,11,21,5,12,8,18],[2,15,8,21,5,12,11,18],[2,15,11,18,5,12,8,21],[2,15,11,21,5,18,8,12],[2,15,8,21,5,18,11,12],[2,15,11,18,5,21,8,12],[2,15,8,18,5,21,11,12],[2,18,8,15,5,12,11,21],[2,18,11,15,5,12,8,21],[2,18,8,12,5,15,11,21],[2,18,11,12,5,15,8,21],[2,18,8,12,5,21,11,15],[2,18,11,15,5,21,8,12],[2,18,8,15,5,21,11,12],[2,18,11,12,5,21,8,15],[2,21,8,15,5,12,11,18],[2,21,11,15,5,12,8,18],[2,21,8,12,5,15,11,18],[2,21,11,12,5,15,8,18],[2,21,8,12,5,18,11,15],[2,21,11,15,5,18,8,12],[2,21,8,15,5,18,11,12],[2,21,11,12,5,18,8,15]]]]},{"g":"44454555","accepted":[[[[1,13,7,19,4,16,10,22],[1,13,10,22,4,16,7,19],[1,13,7,22,4,16,10,19],[1,13,10,19,4,16,7,22],[1,13,10,22,4,19,7,16],[1,13,7,22,4,19,10,16],[1,13,10,19,4,22,7,16],[1,13,7,19,4,22,10,16],[1,16,7,19,4,13,10,22],[1,16,10,22,4,13,7,19],[1,16,7,22,4,13,10,19],[1,16,10,19,4,13,7,22],[1,16,10,22,4,19,7,13],[1,16,7,22,4,19,10,13],[1,16,10,19,4,22,7,13],[1,16,7,19,4,22,10,13],[1,19,7,16,4,13,10,22],[1,19,10,16,4,13,7,22],[1,19,7,13,4,16,10,22],[1,19,10,13,4,16,7,22],[1,19,7,13,4,22,10,16],[1,19,10,16,4,22,7,13],[1,19,7,16,4,22,10,13],[1,19,10,13,4,22,7,16],[1,22,7,16,4,13,10,19],[1,22,10,16,4,13,7,19],[1,22,7,13,4,16,10,19],[1,22,10,13,4,16,7,19],[1,22,7,13,4,19,10,16],[1,22,10,16,4,19,7,13],[1,22,7,16,4,19,10,13],[1,22,10,13,4,19,7,16]],[[0,12,6,20,3,17,11,23],[0,12,11,23,3,17,6,20],[0,12,6,23,3,17,11,20],[0,12,11,20,3,17,6,23],[0,12,11,23,3,20,6,17],[0,12,6,23,3,20,11,17],[0,12,11,20,3,23,6,17],[0,12,6,20,3,23,11,17],[0,17,6,20,3,12,11,23],[0,17,11,23,3,12,6,20],[0,17,6,23,3,12,11,20],[0,17,11,20,3,12,6,23],[0,17,11,23,3,20,6,12],[0,17,6,23,3,20,11,12],[0,17,11,20,3,23,6,12],[0,17,6,20,3,23,11,12],[0,20,6,17,3,12,11,23],[0,20,11,17,3,12,6,23],[0,20,6,12,3,17,11,23],[0,20,11,12,3,17,6,23],[0,20,6,12,3,23,11,17],[0,20,11,17,3,23,6,12],[0,20,6,17,3,23,11,12],[0,20,11,12,3,23,6,17],[0,23,6,17,3,12,11,20],[0,23,11,17,3,12,6,20],[0,23,6,12,3,17,11,20],[0,23,11,12,3,17,6,20],[0,23,6,12,3,20,11,17],[0,23,11,17,3,20,6,12],[0,23,6,17,3,20,11,12],[0,23,11,12,3,20,6,17]],[[2,14,8,18,5,15,9,21],[2,14,9,21,5,15,8,18],[2,14,8,21,5,15,9,18],[2,14,9,18,5,15,8,21],[2,14,9,21,5,18,8,15],[2,14,8,21,5,18,9,15],[2,14,9,18,5,21,8,15],[2,14,8,18,5,21,9,15],[2,15,8,18,5,14,9,21],[2,15,9,21,5,14,8,18],[2,15,8,21,5,14,9,18],[2,15,9,18,5,14,8,21],[2,15,9,21,5,18,8,14],[2,15,8,21,5,18,9,14],[2,15,9,18,5,21,8,14],[2,15,8,18,5,21,9,14],[2,18,8,15,5,14,9,21],[2,18,9,15,5,14,8,21],[2,18,8,14,5,15,9,21],[2,18,9,14,5,15,8,21],[2,18,8,14,5,21,9,15],[2,18,9,15,5,21,8,14],[2,18,8,15,5,21,9,14],[2,18,9,14,5,21,8,15],[2,21,8,15,5,14,9,18],[2,21,9,15,5,14,8,18],[2,21,8,14,5,15,9,18],[2,21,9,14,5,15,8,18],[2,21,8,14,5,18,9,15],[2,21,9,15,5,18,8,14],[2,21,8,15,5,18,9,14],[2,21,9,14,5,18,8,15]]]]},{"g":"44554455","accepted":[[[[1,13,7,19,4,16,10,22],[1,13,10,22,4,16,7,19],[1,13,7,22,4,16,10,19],[1,13,10,19,4,16,7,22],[1,13,10,22,4,19,7,16],[1,13,7,22,4,19,10,16],[1,13,10,19,4,22,7,16],[1,13,7,19,4,22,10,16],[1,16,7,19,4,13,10,22],[1,16,10,22,4,13,7,19],[1,16,7,22,4,13,10,19],[1,16,10,19,4,13,7,22],[1,16,10,22,4,19,7,13],[1,16,7,22,4,19,10,13],[1,16,10,19,4,22,7,13],[1,16,7,19,4,22,10,13],[1,19,7,16,4,13,10,22],[1,19,10,16,4,13,7,22],[1,19,7,13,4,16,10,22],[1,19,10,13,4,16,7,22],[1,19,7,13,4,22,10,16],[1,19,10,16,4,22,7,13],[1,19,7,16,4,22,10,13],[1,19,10,13,4,22,7,16],[1,22,7,16,4,13,10,19],[1,22,10,16,4,13,7,19],[1,22,7,13,4,16,10,19],[1,22,10,13,4,16,7,19],[1,22,7,13,4,19,10,16],[1,22,10,16,4,19,7,13],[1,22,7,16,4,19,10,13],[1,22,10,13,4,19,7,16]],[[0,12,8,20,3,15,11,23],[0,12,11,23,3,15,8,20],[0,12,8,23,3,15,11,20],[0,12,11,20,3,15,8,23],[0,12,11,23,3,20,8,15],[0,12,8,23,3,20,11,15],[0,12,11,20,3,23,8,15],[0,12,8,20,3,23,11,15],[0,15,8,20,3,12,11,23],[0,15,11,23,3,12,8,20],[0,15,8,23,3,12,11,20],[0,15,11,20,3,12,8,23],[0,15,11,23,3,20,8,12],[0,15,8,23,3,20,11,12],[0,15,11,20,3,23,8,12],[0,15,8,20,3,23,11,12],[0,20,8,15,3,12,11,23],[0,20,11,15,3,12,8,23],[0,20,8,12,3,15,11,23],[0,20,11,12,3,15,8,23],[0,20,8,12,3,23,11,15],[0,20,11,15,3,23,8,12],[0,20,8,15,3,23,11,12],[0,20,11,12,3,23,8,15],[0,23,8,15,3,12,11,20],[0,23,11,15,3,12,8,20],[0,23,8,12,3,15,11,20],[0,23,11,12,3,15,8,20],[0,23,8,12,3,20,11,15],[0,23,11,15,3,20,8,12],[0,23,8,15,3,20,11,12],[0,23,11,12,3,20,8,15]],[[2,14,6,18,5,17,9,21],[2,14,9,21,5,17,6,18],[2,14,6,21,5,17,9,18],[2,14,9,18,5,17,6,21],[2,14,9,21,5,18,6,17],[2,14,6,21,5,18,9,17],[2,14,9,18,5,21,6,17],[2,14,6,18,5,21,9,17],[2,17,6,18,5,14,9,21],[2,17,9,21,5,14,6,18],[2,17,6,21,5,14,9,18],[2,17,9,18,5,14,6,21],[2,17,9,21,5,18,6,14],[2,17,6,21,5,18,9,14],[2,17,9,18,5,21,6,14],[2,17,6,18,5,21,9,14],[2,18,6,17,5,14,9,21],[2,18,9,17,5,14,6,21],[2,18,6,14,5,17,9,21],[2,18,9,14,5,17,6,21],[2,18,6,14,5,21,9,17],[2,18,9,17,5,21,6,14],[2,18,6,17,5,21,9,14],[2,18,9,14,5,21,6,17],[2,21,6,17,5,14,9,18],[2,21,9,17,5,14,6,18],[2,21,6,14,5,17,9,18],[2,21,9,14,5,17,6,18],[2,21,6,14,5,18,9,17],[2,21,9,17,5,18,6,14],[2,21,6,17,5,18,9,14],[2,21,9,14,5,18,6,17]]]]},{"g":"44554545","accepted":[[[[1,13,7,19,4,16,10,22],[1,13,10,22,4,16,7,19],[1,13,7,22,4,16,10,19],[1,13,10,19,4,16,7,22],[1,13,10,22,4,19,7,16],[1,13,7,22,4,19,10,16],[1,13,10,19,4,22,7,16],[1,13,7,19,4,22,10,16],[1,16,7,19,4,13,10,22],[1,16,10,22,4,13,7,19],[1,16,7,22,4,13,10,19],[1,16,10,19,4,13,7,22],[1,16,10,22,4,19,7,13],[1,16,7,22,4,19,10,13],[1,16,10,19,4,22,7,13],[1,16,7,19,4,22,10,13],[1,19,7,16,4,13,10,22],[1,19,10,16,4,13,7,22],[1,19,7,13,4,16,10,22],[1,19,10,13,4,16,7,22],[1,19,7,13,4,22,10,16],[1,19,10,16,4,22,7,13],[1,19,7,16,4,22,10,13],[1,19,10,13,4,22,7,16],[1,22,7,16,4,13,10,19],[1,22,10,16,4,13,7,19],[1,22,7,13,4,16,10,19],[1,22,10,13,4,16,7,19],[1,22,7,13,4,19,10,16],[1,22,10,16,4,19,7,13],[1,22,7,16,4,19,10,13],[1,22,10,13,4,19,7,16]],[[0,12,8,18,3,17,11,23],[0,12,11,23,3,17,8,18],[0,12,8,23,3,17,11,18],[0,12,11,18,3,17,8,23],[0,12,11,23,3,18,8,17],[0,12,8,23,3,18,11,17],[0,12,11,18,3,23,8,17],[0,12,8,18,3,23,11,17],[0,17,8,18,3,12,11,23],[0,17,11,23,3,12,8,18],[0,17,8,23,3,12,11,18],[0,17,11,18,3,12,8,23],[0,17,11,23,3,18,8,12],[0,17,8,23,3,18,11,12],[0,17,11,18,3,23,8,12],[0,17,8,18,3,23,11,12],[0,18,8,17,3,12,11,23],[0,18,11,17,3,12,8,23],[0,18,8,12,3,17,11,23],[0,18,11,12,3,17,8,23],[0,18,8,12,3,23,11,17],[0,18,11,17,3,23,8,12],[0,18,8,17,3,23,11,12],[0,18,11,12,3,23,8,17],[0,23,8,17,3,12,11,18],[0,23,11,17,3,12,8,18],[0,23,8,12,3,17,11,18],[0,23,11,12,3,17,8,18],[0,23,8,12,3,18,11,17],[0,23,11,17,3,18,8,12],[0,23,8,17,3,18,11,12],[0,23,11,12,3,18,8,17]],[[2,14,6,20,5,15,9,21],[2,14,9,21,5,15,6,20],[2,14,6,21,5,15,9,20],[2,14,9,20,5,15,6,21],[2,14,9,21,5,20,6,15],[2,14,6,21,5,20,9,15],[2,14,9,20,5,21,6,15],[2,14,6,20,5,21,9,15],[2,15,6,20,5,14,9,21],[2,15,9,21,5,14,6,20],[2,15,6,21,5,14,9,20],[2,15,9,20,5,14,6,21],[2,15,9,21,5,20,6,14],[2,15,6,21,5,20,9,14],[2,15,9,20,5,21,6,14],[2,15,6,20,5,21,9,14],[2,20,6,15,5,14,9,21],[2,20,9,15,5,14,6,21],[2,20,6,14,5,15,9,21],[2,20,9,14,5,15,6,21],[2,20,6,14,5,21,9,15],[2,20,9,15,5,21,6,14],[2,20,6,15,5,21,9,14],[2,20,9,14,5,21,6,15],[2,21,6,15,5,14,9,20],[2,21,9,15,5,14,6,20],[2,21,6,14,5,15,9,20],[2,21,9,14,5,15,6,20],[2,21,6,14,5,20,9,15],[2,21,9,15,5,20,6,14],[2,21,6,15,5,20,9,14],[2,21,9,14,5,20,6,15]]]]},{"g":"45454545","accepted":[[[[1,13,7,19,4,16,10,22],[1,13,10,22,4,16,7,19],[1,13,7,22,4,16,10,19],[1,13,10,19,4,16,7,22],[1,13,10,22,4,19,7,16],[1,13,7,22,4,19,10,16],[1,13,10,19,4,22,7,16],[1,13,7,19,4,22,10,16],[1,16,7,19,4,13,10,22],[1,16,10,22,4,13,7,19],[1,16,7,22,4,13,10,19],[1,16,10,19,4,13,7,22],[1,16,10,22,4,19,7,13],[1,16,7,22,4,19,10,13],[1,16,10,19,4,22,7,13],[1,16,7,19,4,22,10,13],[1,19,7,16,4,13,10,22],[1,19,10,16,4,13,7,22],[1,19,7,13,4,16,10,22],[1,19,10,13,4,16,7,22],[1,19,7,13,4,22,10,16],[1,19,10,16,4,22,7,13],[1,19,7,16,4,22,10,13],[1,19,10,13,4,22,7,16],[1,22,7,16,4,13,10,19],[1,22,10,16,4,13,7,19],[1,22,7,13,4,16,10,19],[1,22,10,13,4,16,7,19],[1,22,7,13,4,19,10,16],[1,22,10,16,4,19,7,13],[1,22,7,16,4,19,10,13],[1,22,10,13,4,19,7,16]],[[0,12,6,18,5,17,11,23],[0,12,11,23,5,17,6,18],[0,12,6,23,5,17,11,18],[0,12,11,18,5,17,6,23],[0,12,11,23,5,18,6,17],[0,12,6,23,5,18,11,17],[0,12,11,18,5,23,6,17],[0,12,6,18,5,23,11,17],[0,17,6,18,5,12,11,23],[0,17,11,23,5,12,6,18],[0,17,6,23,5,12,11,18],[0,17,11,18,5,12,6,23],[0,17,11,23,5,18,6,12],[0,17,6,23,5,18,11,12],[0,17,11,18,5,23,6,12],[0,17,6,18,5,23,11,12],[0,18,6,17,5,12,11,23],[0,18,11,17,5,12,6,23],[0,18,6,12,5,17,11,23],[0,18,11,12,5,17,6,23],[0,18,6,12,5,23,11,17],[0,18,11,17,5,23,6,12],[0,18,6,17,5,23,11,12],[0,18,11,12,5,23,6,17],[0,23,6,17,5,12,11,18],[0,23,11,17,5,12,6,18],[0,23,6,12,5,17,11,18],[0,23,11,12,5,17,6,18],[0,23,6,12,5,18,11,17],[0,23,11,17,5,18,6,12],[0,23,6,17,5,18,11,12],[0,23,11,12,5,18,6,17]],[[2,14,8,20,3,15,9,21],[2,14,9,21,3,15,8,20],[2,14,8,21,3,15,9,20],[2,14,9,20,3,15,8,21],[2,14,9,21,3,20,8,15],[2,14,8,21,3,20,9,15],[2,14,9,20,3,21,8,15],[2,14,8,20,3,21,9,15],[2,15,8,20,3,14,9,21],[2,15,9,21,3,14,8,20],[2,15,8,21,3,14,9,20],[2,15,9,20,3,14,8,21],[2,15,9,21,3,20,8,14],[2,15,8,21,3,20,9,14],[2,15,9,20,3,21,8,14],[2,15,8,20,3,21,9,14],[2,20,8,15,3,14,9,21],[2,20,9,15,3,14,8,21],[2,20,8,14,3,15,9,21],[2,20,9,14,3,15,8,21],[2,20,8,14,3,21,9,15],[2,20,9,15,3,21,8,14],[2,20,8,15,3,21,9,14],[2,20,9,14,3,21,8,15],[2,21,8,15,3,14,9,20],[2,21,9,15,3,14,8,20],[2,21,8,14,3,15,9,20],[2,21,9,14,3,15,8,20],[2,21,8,14,3,20,9,15],[2,21,9,15,3,20,8,14],[2,21,8,15,3,20,9,14],[2,21,9,14,3,20,8,15]]]]}]);
if(Q.sizes.length!==5||Q.sizes.some(z=>z.product!==13824||z.sizes.join()!=="24,24,24")||Q.groups.some(z=>z.P.some(p=>p.reduce((a,b)=>a+b.multiplicity,0)!==32)))throw Error("wrong quotient index");
const J=join(Q.groups,Infinity);
if(J.guard||J.checked!==69120||J.coordinatedSigns!==99850||J.ledger.some(x=>x.n!==13824||x.floor!==20||x.survivors.length||!x.tight.allSigns))throw Error("exact signed replay mismatch");
const L=H.label(raw(21058867373647),[...Array(24).keys()]),R=raw(22757272806703);
const inputs=J.ledger.map(x=>[x.g,x.tight.layout,20+x.floor]).concat([["imbalanced",[0,16,18,1,8,10,2,9,17,3,11,19,12,4,20,13,5,21,22,6,14,23,7,15],102],["gridded",[0,8,16,1,9,17,2,10,18,3,11,19,4,12,20,5,13,21,6,14,22,7,15,23],108]]);
const literalControls=inputs.map(([g,layout,expected])=>{
 const M=H.layout(L,H.label(R,layout),24),a=H.literal(M.M,M.C),b=H.literal(M.T,M.C);
 if(M.common||M.C!==20||a.actual!==expected||b.actual!==expected)throw Error("literal proof mismatch");
 return {g,layout,expected,left:a.actual,right:b.actual};
});
const [P,S]=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]],reference=H.check(P,S,24);
if(reference.exact!==40||reference.common!==0)throw Error("external positive witness mismatch");
console.log(JSON.stringify({...J,literalControls,referenceA:reference.exact}));
```

<!-- stage: capture -->
```javascript

function sha(s){
 const bytes=Array.from(s,x=>x.charCodeAt(0));if(bytes.some(x=>x>=128))throw Error("ASCII only");
 const len=bytes.length*8;bytes.push(128);
 while(bytes.length%64!==56)bytes.push(0);
 for(let i=7;i>=0;i--)bytes.push(Math.floor(len/2**(8*i))%256);
 const constants=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const H=new Uint32Array([0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]), w=new Uint32Array(64);
 const rot=(x,n)=>(x>>>n)|(x<<(32-n));
 for(let start=0;start<bytes.length;start+=64){
  for(let j=0;j<16;j++){const k=start+4*j;w[j]=(bytes[k]<<24)|(bytes[k+1]<<16)|(bytes[k+2]<<8)|bytes[k+3];}
  for(let j=16;j<64;j++){const a=w[j-15],b=w[j-2];w[j]=w[j-16]+(rot(a,7)^rot(a,18)^(a>>>3))+w[j-7]+(rot(b,17)^rot(b,19)^(b>>>10));}
  let[a,b,c,d,e,f,g,h]=H;
  for(let j=0;j<64;j++){
   const t1=(h+(rot(e,6)^rot(e,11)^rot(e,25))+((e&f)^(~e&g))+constants[j]+w[j])|0,
         t2=((rot(a,2)^rot(a,13)^rot(a,22))+((a&b)^(a&c)^(b&c)))|0;
   h=g;g=f;f=e;e=(d+t1)|0;d=c;c=b;b=a;a=(t1+t2)|0;
  }
  const q=[a,b,c,d,e,f,g,h];for(let j=0;j<8;j++)H[j]+=q[j];
 }
 return Array.from(H,x=>x.toString(16).padStart(8,"0")).join("");
}
function csv(rows){
 const order=(a,b)=>{for(let i=0;i<a.length;i++){const x=a[i],y=b[i];if(x===y)continue;if(x==="-")return -1;if(y==="-")return 1;return x-y;}return 0;};
 return rows.slice().sort(order).map(v=>v.join(",")).join("\n")+"\n";
}
function identities(a){return a.map(x=>[x.l,x.r,x.j,...x.bin]);}
function prices(a){return a.map(x=>[x.l,x.r,x.j,x.left===null?"-":x.left*2**24,x.right===null?"-":x.right*2**24,...x.bin]);}


function fee(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}
function projected(api){

const D=api.D,Inf=Infinity;let splitTemplates=0,deepTemplates=0,deepFees=0,profileStates=0,joinPairs=0;
const childCache=new Map(), scalar=new Map(), depth=new Map();
function idSig(s){return [s.a,s.b,s.x,s.y].join(",");}
function canonicalSig(a,b,x,y){if(a===b&&x>y){const q=x;x=y;y=q;}return {a,b,x,y};}
function childId(s){return idSig(s);}
function orderedPair(s,t){return childId(s)<=childId(t)?[s,t]:[t,s];}
function deepKey(s,t){return [childId(s),childId(t)].join("|");}
function sigK(s){return s.a+s.b===2?1:s.x+s.y;}
function totals(p){return[p[0]+2*p[1]+p[4],p[2]+2*p[3]+p[4]];}
function partitions(v,childN,childK,visit){
 const[R,I,B,J,Z]=v, slots=childN-2*childK,[ar,ab]=totals(v);
 for(let p=0;p<=I;p++)for(let q=0;q<=J;q++){
  const z=childK-p-q;if(z<0||z>Z)continue;
  for(let r=Math.max(0,slots-B);r<=Math.min(slots,R);r++){
   const u=slots-r,A=[r,p,u,q,z],B1=[R-r,I-p,B-u,J-q,Z-z],rr=r+2*p+z,bb=u+2*q+z;
   visit(A,B1,Math.abs(rr*ab-bb*ar));
  }
 }
}
function profile(s,v){
 if(s.a===0||s.a+s.b===2)return [""];
 const key=childId(s)+"/"+api.ak(v);if(childCache.has(key))return childCache.get(key);
 const [a,b]=totals(v);if(!a||!b)return [""];
 const out=new Set();
 partitions(v,s.a,s.x,(A,B,d)=>{
  for(const x of api.free(A))for(const y of api.free(B)){out.add(api.join(x,y,d));joinPairs++;}
 });
 if(!out.size)throw Error("invalid second-level child assignment");
 const z=api.retain(out);childCache.set(key,z);profileStates++;return z;
}
function oneFee(S,a,b,i,j,z){
 const key=idSig(S)+"/"+[a,b,i,j,z].join(",");
 if(scalar.has(key))return scalar.get(key);
 const v=[a-2*i-z,i,b-2*j-z,j,z];let m=Inf;
 partitions(v,S.a,S.x,(A,B,d)=>{
  splitTemplates++;
  for(const x of api.free(A))for(const y of api.free(B))m=Math.min(m,z*D+api.curve(api.join(x,y,d))[0]);
 });
 if(!Number.isFinite(m))throw Error("one-level assignment unexpectedly empty");
 scalar.set(key,m);return m;
}
function twoFee(s,t,a,b,i,j,z){
 const key=deepKey(s,t)+"/"+[a,b,i,j,z].join(",");
 if(depth.has(key))return depth.get(key);
 const v=[a-2*i-z,i,b-2*j-z,j,z];let m=Inf;
 partitions(v,s.a+s.b,sigK(s),(A,B,d)=>{
  deepTemplates++;for(const x of profile(s,A))for(const y of profile(t,B))m=Math.min(m,z*D+api.curve(api.join(x,y,d))[0]);
 });
 if(!Number.isFinite(m)||m<oneFee({a:s.a+s.b,b:t.a+t.b,x:sigK(s),y:sigK(t)},a,b,i,j,z))throw Error("second-level fee floor or coverage");
 deepFees++;depth.set(key,m);return m;
}
function run(){
 const N=24,C=38*D,S=13,t0=Date.now(),W=Array.from({length:N},(_,k)=>api.curve(Array(k).fill(1).join(","))[0]),V=new Float64Array(S);
 const low=Array(N+1).fill(Inf),out=Array(N+1).fill(Inf);low[1]=0;out[N]=0;
 function gcd(a,b){while(b){const c=a%b;a=b;b=c;}return a;}
 for(let n=2;n<=N;n++)for(let a=1;2*a<=n;a++)low[n]=Math.min(low[n],low[a]+low[n-a]+W[n-gcd(a,n-a)]);
 for(let n=N;n>=2;n--)for(let a=1;a<n;a++)out[a]=Math.min(out[a],out[n]+low[n-a]+W[n-gcd(a,n-a)]);
 const F=[null,[{s:0,k:0,m:1,t:[0,0]}],[{s:D,k:1,m:1,t:[0,D]}]],feeMemo=new Map();
 function ordinary(a,b,i,j,z){
  const key=((((a*25+b)*S+i)*S+j)*S+z);
  if(!feeMemo.has(key))feeMemo.set(key,api.fee(a,b,i,j,z));
  return feeMemo.get(key);
 }
 function guard(s){
  if(Date.now()-t0>57000||depth.size>14500||joinPairs>1500000||profileStates>40000)throw Error("bounded depth-two guard: "+s+" "+JSON.stringify({ms:Date.now()-t0,deepFees,joinPairs,profileStates}));
 }
 let proper=0;
 for(let n=3;n<=12;n++){
  let raw=0;const lim=C-out[n],g=new Map();
  for(let a=1;2*a<=n;a++){
   const b=n-a,w=W[n-gcd(a,b)],A=F[a],B=F[b];
   for(let i=0;i<A.length;i++){
    const first=a===b?i:0;if(A[i].s+B[first].s+w>lim)break;
    for(let j=first;j<B.length;j++){
     const x=A[i],y=B[j],s=x.s+y.s+w;if(s>lim)break;
     const k=x.k+y.k,m=a===b&&i===j?x.m*(x.m+1)/2:x.m*y.m;raw+=m;
     V.fill(Inf);
     for(let p=0;p<x.t.length;p+=2)for(let q=0;q<y.t.length;q+=2){
      const u=x.t[p],v=y.t[q],st=x.t[p+1]+y.t[q+1];if(st+w>lim)continue;
      for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){const h=st+ordinary(a,b,u,v,z),k=u+v+z;if(h<=lim&&h<V[k])V[k]=h;}
     }
     const t=[];for(let u=0;u<S;u++)if(V[u]!==Inf)t.push(u,V[u]);
     const sig=n===12?canonicalSig(a,b,x.k,y.k):null, key=k+"|"+s+"|"+t.join(",")+"|"+(sig?idSig(sig):"");
     if(g.has(key))g.get(key).m+=m;else g.set(key,{k,s,t,m,sig});
    }
   }
  }
  F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
  proper+=F[n].length;
  guard("proper");
 }
 const mid=F[12].filter(x=>x.k===4),oldSig={a:12,b:12,x:4,y:4},rootFeeW=W[12],P=[],unique=new Map();
 let raw=0,rawPh=0,old=0,tests=0;
 for(let i=0;i<mid.length;i++){
  const X=mid[i];if(X.s+X.s+rootFeeW>C)break;
  for(let j=i;j<mid.length;j++){
   const Y=mid[j];if(X.s+Y.s+rootFeeW>C)break;
   rawPh++;const mult=i===j?X.m*(X.m+1)/2:X.m*Y.m;raw+=mult;
   const states=[];
   for(let p=0;p<X.t.length;p+=2)for(let q=0;q<Y.t.length;q+=2){
    const i=X.t[p],j=Y.t[q],z=8-i-j;if(z<0||z>Math.min(12-2*i,12-2*j))continue;
    const sum=X.t[p+1]+Y.t[q+1];
    if(sum+ordinary(12,12,i,j,z)>C)continue;
    if(sum+oneFee(oldSig,12,12,i,j,z)>C)continue;
    states.push([sum,i,j,z]);
   }
   if(!states.length)continue;
   old+=mult;
   const [s,t]=orderedPair(X.sig,Y.sig),key=deepKey(s,t);
   if(!unique.has(key))unique.set(key,{idx:unique.size,s,t,key,m:0});
   const rec=unique.get(key);rec.m+=mult;
   P.push({rec,states,mult});
  }
 }
 if(old!==313||old*(old+1)/2!==49141)throw Error(JSON.stringify({old,raw,rawPh,proper,mid:mid.length,error:"old bin not reproduced"}));
 const records=[...unique.values()],G=Array.from({length:records.length},()=>new Float64Array(records.length));
 for(const p of P){
  for(const q of records){
   tests++;
   for(const [st,i,j,z]of p.states)if(st+twoFee(q.s,q.t,12,12,i,j,z)<=C){G[p.rec.idx][q.idx]+=p.mult;break;}
  }
  guard("root");
 }
 let pairs=0,bins=0,maxBin=0;const h=[];
 for(let i=0;i<records.length;i++)for(let j=i;j<records.length;j++){
  const p=G[i][j],q=G[j][i];if(!p||!q)continue;
  const n=i===j?p*(p+1)/2:p*q;pairs+=n;bins++;maxBin=Math.max(maxBin,n);h.push([i,j,p,q,n]);
 }
 return {raw,rawPh,proper,mid:mid.length,old,oldPairs:old*(old+1)/2,passingPhenotypes:P.length,records,tests,pairs,bins,maxBin,h,fees:stats(),ms:Date.now()-t0};
}
function stats(){return {splitTemplates,deepTemplates,deepFees,profileStates,joinPairs,ordinaryFree:api.stats()};}
return{canonicalSig,oneFee,twoFee,run,stats,orderedPair};

}
function shapeInfo(api){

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
function exactProfile(api,shape){

const {D,C,curve,fee,join,retain,ak}=api,F=new Map();
let calls=0,joins=0;
const vecs=[[1,0],[2,0],[0,1],[0,2],[1,1]];
const totals=([x,y,u,v,z])=>[x+2*y+z,u+2*v+z];
function compatible(t,[x,y,u,v,z]){return y+v+z===t.c&&x+u===t.n-2*t.c;}
function fixed(t,v){
 if(!compatible(t,v))return [];
 if(t.n<=2)return [""];
 const key=t.id+"|"+ak(v);
 if(F.has(key))return F.get(key);
 const [X,Y,U,V,Z]=v,[r,b]=totals(v),a=t.a,d=t.b,values=new Set();
 for(let x=0;x<=X;x++)for(let y=0;y<=Y;y++)for(let u=0;u<=U;u++)for(let w=0;w<=V;w++)for(let z=0;z<=Z;z++){
  const p=[x,y,u,w,z], q=[X-x,Y-y,U-u,V-w,Z-z];
  if(!compatible(a,p)||!compatible(d,q)||a.id===d.id&&ak(p)>ak(q))continue;
  const [h,j]=totals(p), det=Math.abs(h*b-j*r);
  for(const l of fixed(a,p))for(const m of fixed(d,q)){values.add(join(l,m,det));joins++;}
 }
 const q=retain(values);F.set(key,q);calls++;return q;
}
function rootBound(left,right,common){
 const a=right.a,b=right.b, L=shape.second(a,true),R=shape.second(b,true);
 let best=Infinity,oldBest=Infinity,used=0,strict=0;
 for(let x=0;x<L.length;x+=3)for(let y=0;y<R.length;y+=3){
  const c=L[x],e=L[x+1],d=R[y],g=R[y+1];
  if(c+d!==common)continue;
  const i=c+e,j=d+g,z=left.c-i-j;
  if(z<0||z>Math.min(a.n-2*i,b.n-2*j))continue;
  const old=fee(a.n,b.n,i,j,z),rootMin=L[x+2]+R[y+2];
  oldBest=Math.min(oldBest,rootMin+old);
  if(rootMin+old>C)continue;
  const v=[a.n-2*i-z,i,b.n-2*j-z,j,z],w=z*D+Math.min(...fixed(left,v).map(p=>curve(p)[0]));
  if(w<old)throw Error("not a strengthening");
  used++;if(w>old)strict++;
  best=Math.min(best,rootMin+w);
 }
 return {score:best/D,old:oldBest/D,used,strict};
}
function asShape(x){if(Number.isInteger(x))return{n:1,id:0};const a=asShape(x[0]),b=asShape(x[1]);return{n:a.n+b.n,id:1+2*a.id+2**(2*a.n)*b.id};}
function exactSmall(t){
 const all=new Map();
 for(let mask=0;mask<2**t.n;mask++){
  const v=Array(5).fill(0),det=[];let i=0;
  function visit(q){
   if(q.n===1){const r=mask>>i++&1;v[r?0:2]++;return[r,1-r];}
   if(q.n===2){const r=(mask>>i&1)+(mask>>(i+1)&1);i+=2;v[r===2?1:r===1?4:3]++;return[r,2-r];}
   const [a,b]=visit(q.a),[c,d]=visit(q.b),m=Math.abs(a*d-b*c);if(m)det.push(m);return[a+c,b+d];
  }
  visit(t);
  let sc=0;for(let k=0;k<(1<<det.length);k++)sc+=Math.abs(det.reduce((s,v,j)=>s+((k>>j&1)?v:-v),0));
  sc*=2**(24-det.length);
  const key=ak(v), row=all.get(key);if(!row||row[0]>sc)all.set(key,[sc,v]);
 }
 for(const [c,v]of all.values())if(c!==Math.min(...fixed(t,v).map(x=>curve(x)[0])))throw Error("literal fixed-profile mismatch");
 return all.size;
}


return {rootBound,fixed,exactSmall,stats:()=>({calls,joins,fees:api.stats()})};
}
function run(api,deep,shape,fixed,sigs,expected,save,note,live){

const N=24,S=13,D=api.D,C=38*D,Inf=Infinity,t0=Date.now();
function gcd(a,b){while(b){const x=a%b;a=b;b=x;}return a;}
const W=Array.from({length:N},(_,k)=>api.curve(Array(k).fill(1).join(","))[0]);
const low=Array(N+1).fill(Inf),out=Array(N+1).fill(Inf);low[1]=0;out[N]=0;
for(let n=2;n<=N;n++)for(let a=1;2*a<=n;a++)low[n]=Math.min(low[n],low[a]+low[n-a]+W[n-gcd(a,n-a)]);
for(let n=N;n>=2;n--)for(let a=1;a<n;a++)out[a]=Math.min(out[a],out[n]+low[n-a]+W[n-gcd(a,n-a)]);
const adjacent=Array.from({length:sigs.length},()=>[]), need=Array.from({length:N},()=>Array(S).fill(false));
for(const [x,y]of expected){
 adjacent[x].push(y);if(x!==y)adjacent[y].push(x);
 for(const id of [x,y]){const s=sigs[id];need[s.a][s.x]=need[s.b][s.y]=true;}
}
const sigId=new Map(sigs.map((s,i)=>[[s.a,s.b,s.x,s.y].join(","),i]));
function kSig(s){return [s.a,s.b,s.x,s.y].join(",");}
function topSig(a,b,x,y){return deep.canonicalSig(a,b,x,y);}
const leaf={a:0,b:1,x:0,y:0},cherry={a:1,b:1,x:0,y:0};
const F=[null,[{s:0,k:0,m:1,t:[0,0],h:new Map([[kSig(leaf),[leaf,1]]])}],
 [{s:D,k:1,m:1,t:[0,D],h:new Map([[kSig(cherry),[cherry,1]]])}]];
const ordinaryCache=new Map(),V=new Float64Array(S),proper=[];
let partCount=0,histCells=2,rootPhenotypes=0,raw=0,dirRecords=0,dirMemberships=0,materialisedVariants=0,depthTests=0,variantUpdates=0,complete=false,lastBin=null;
let tally=[],excluded=0,coveredPre=0,coveredPost=0,rootTally=[],exactExcluded=0,exactCovered=0,expandedCodes=0,rootFeeTests=0,rootPredicates=0,feeCacheSize=0,subBin=null;
function budget(place){
 const d=deep.stats(),ms=Date.now()-t0;
 const state={place,ms,partCount,rootTally,exactExcluded,exactCovered,expandedCodes,rootFeeTests,rootPredicates,feeCacheSize,subBin,histCells,proper,raw,rootPhenotypes,dirRecords,dirMemberships,materialisedVariants,depthTests,variantUpdates,complete,lastBin,tally,excluded,coveredPre,coveredPost,conservativeRemaining:363503-excluded-exactExcluded,fees:d,fixed:fixed.stats()};
 save(state);
 if(ms>87000||partCount>590000||expandedCodes>180000||rootFeeTests>400000||rootPredicates>400000||feeCacheSize>165000||fixed.stats().calls>60000||fixed.stats().joins>1900000||histCells>425000||dirRecords>45137||materialisedVariants>120000||depthTests>380000||variantUpdates>1500000||d.deepFees>52000||d.profileStates>90000||d.joinPairs>3000000)throw Error("bounded guard: "+place);
}
function ordinary(a,b,i,j,z){
 const k=((((a*25+b)*S+i)*S+j)*S+z);
 if(!ordinaryCache.has(k))ordinaryCache.set(k,api.fee(a,b,i,j,z));
 return ordinaryCache.get(k);
}
for(let n=3;n<N;n++){
 const lim=C-out[n],g=new Map();let raw=0;
 for(let a=1;2*a<=n;a++){
  const b=n-a,w=W[n-gcd(a,b)],L=F[a],R=F[b];
  for(let p=0;p<L.length;p++){
   const first=a===b?p:0;if(L[p].s+R[first].s+w>lim)break;
   for(let q=first;q<R.length;q++){
    const x=L[p],y=R[q],s=x.s+y.s+w;if(s>lim)break;
    const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m,k=x.k+y.k;raw+=mult;V.fill(Inf);
    for(let i=0;i<x.t.length;i+=2)for(let j=0;j<y.t.length;j+=2){
     const u=x.t[i],v=y.t[j],st=x.t[i+1]+y.t[j+1];
     if(st+w>lim)continue;
     for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){
      const t=st+ordinary(a,b,u,v,z),h=u+v+z;if(t<=lim&&t<V[h])V[h]=t;
     }
    }
    const t=[];for(let i=0;i<S;i++)if(V[i]!==Inf)t.push(i,V[i]);
    if(!t.length)throw Error("lost zero-state profile");
    const key=k+"|"+s+"|"+t.join(",");let e=g.get(key);
    if(!e){e={k,s,t,m:0,h:need[n][k]?new Map():null,parts:[]};g.set(key,e);}
    e.m+=mult; e.parts.push(a,p,q); partCount++;
    if(e.h){
     const sig=topSig(a,b,x.k,y.k),id=kSig(sig),old=e.h.get(id);
     if(old)old[1]+=mult;else{e.h.set(id,[sig,mult]);histCells++;}
    }
   }
  }
 }
 F[n]=[...g.values()].sort((a,b)=>a.s-b.s);
 for(const p of F[n])if(p.h&&[...p.h.values()].reduce((s,[_,x])=>s+x,0)!==p.m)throw Error("child signature partition");
 proper.push([n,raw,F[n].length,histCells]);
 if(n>=18){note(proper.at(-1));budget("proper");}
}
const registry=[],rid=new Map(),buf=Array.from({length:sigs.length},()=>new Map());
function register(s,t){
 const [a,b]=deep.orderedPair(s,t),key=kSig(a)+"|"+kSig(b);
 if(rid.has(key))return rid.get(key);
 const id=registry.length;registry.push({a,b,key,id});rid.set(key,id);return id;
}
function variants(x,y,same){
 if(!x.h||!y.h)throw Error("baseline child lacks signature histogram");
 const A=[...x.h.values()],B=same?A:[...y.h.values()],m=new Map();
 for(let i=0;i<A.length;i++)for(let j=same?i:0;j<B.length;j++){
  const [s,p]=A[i],[t,q]=B[j],k=register(s,t),v=same&&i===j?p*(p+1)/2:p*q;
  m.set(k,(m.get(k)??0)+v);
 }
 return [...m];
}
for(let a=1;2*a<=N;a++){
 const b=N-a,w=W[N-gcd(a,b)],L=F[a],R=F[b];
 for(let p=0;p<L.length;p++){
  const first=a===b?p:0;if(L[p].s+R[first].s+w>C)break;
  for(let q=first;q<R.length;q++){
   const x=L[p],y=R[q];if(x.s+y.s+w>C)break;
   const mult=a===b&&p===q?x.m*(x.m+1)/2:x.m*y.m;raw+=mult;rootPhenotypes++;
   if(rootPhenotypes%16000===0)budget("root provenance");
   const own=sigId.get(kSig(topSig(a,b,x.k,y.k))), neighbors=adjacent[own];
   if(!neighbors.length)continue;
   const eligible=Array(S).fill(false);
   for(const id of neighbors)eligible[sigs[id].k]=true;
   const rows=Array(S).fill(null);
   for(let i=0;i<x.t.length;i+=2)for(let j=0;j<y.t.length;j+=2){
    const u=x.t[i],v=y.t[j],st=x.t[i+1]+y.t[j+1];if(st+w>C)continue;
    for(let z=0;z<=Math.min(a-2*u,b-2*v);z++){
     const k=u+v+z;if(!eligible[k]||st+ordinary(a,b,u,v,z)>C)continue;
     (rows[k]??(rows[k]=[])).push([st,u,v,z]);
    }
   }
   let vv=null;
   for(const other of neighbors){
    const s=sigs[other], row=rows[s.k];if(!row)continue;
    const good=row.filter(([st,i,j,z])=>st+deep.oneFee(s,a,b,i,j,z)<=C);
    if(!good.length)continue;
    if(!vv){vv=variants(x,y,a===b&&p===q);materialisedVariants+=vv.length;
     if(vv.reduce((v,[_,c])=>v+c,0)!==mult)throw Error("bad exact root variant weights");
    }
    const d=buf[own].get(other)??{recs:[],pool:new Set(),n:0};buf[own].set(other,d);
    d.recs.push({a,b,p,q,id:dirRecords,row:good,vv,m:mult,same:a===b&&p===q});
    for(const [i,m]of vv)d.pool.add(i);
    d.n+=mult;dirRecords++;dirMemberships+=mult;
   }
  }
 }
 if(a>=8){note({a,rootPhenotypes,dirs:dirRecords,membership:dirMemberships});budget("root split");}
}
if(raw!==2692465||dirMemberships!==45137)throw Error("whole-front old shape or directed-member census");
for(const [x,y,p,q]of expected)if(buf[x].get(y)?.n!==p||buf[y].get(x)?.n!==q)throw Error(JSON.stringify({error:"old unmasked bin",x,y,p,q,found:[buf[x].get(y)?.n,buf[y].get(x)?.n]}));
complete=true;
const subKey = (x,y,a,b)=>[x,y,a,b].join(",");
const target=new Map(live.map((v)=>[subKey(...v),v]));
if(target.size!==99||live.reduce((s,v)=>s+v[5],0)!==200)throw Error("bad live-bin input");
const parents=new Set(live.map(v=>v.slice(0,2).join(",")));
const ordered=expected.filter(v=>parents.has(v.slice(0,2).join(","))).sort((a,b)=>b[4]-a[4]),est=ordered.reduce((s,[x,y])=>{
 const L=buf[x].get(y),R=buf[y].get(x);
 return s+L.recs.length*R.pool.size+(x===y?0:R.recs.length*L.pool.size);
},0);
note({baseline:true,directedPools:expected.length,workEstimate:est,histCells,rootPhenotypes,dirRecords,dirMemberships,depthSignatures:registry.length,materialisedVariants});
budget("baseline complete");
const MOD=8192;
if(registry.length>=MOD)throw Error("signature index bound exceeded");
function evaluate(A,B){
 const values=new Map();
 for(const v of A.recs)for(const target of B.pool){
  depthTests++;if(depthTests%2000===0)budget("directional deep evaluation");
  const o=registry[target];let ok=false;
  for(const [st,i,j,z]of v.row){
   if(st+deep.twoFee(o.a,o.b,v.a,v.b,i,j,z)<=C){ok=true;break;}
  }
  if(ok)for(const [self,m]of v.vv){
   const k=self*MOD+target, e=values.get(k)??{n:0,g:[]};e.n+=m;e.g.push([v,m]);values.set(k,e);variantUpdates++;
  }
 }
 return values;
}
let stop=null; const jobs=[];
for(const [x,y,p,q,pre]of ordered){
 lastBin=[x,y,pre];
 try{
  budget("begin bin");
  const l=buf[x].get(y),r=buf[y].get(x),L=evaluate(l,r),R=x===y?L:evaluate(r,l);
  let after=0,bins=0,max=0;
  for(const [id,l]of L){
   const a=Math.floor(id/MOD),b=id%MOD;if(x===y&&b<a)continue;
   const r=R.get(b*MOD+a);if(!r)continue;
   const n=l.n,q=r.n,k=x===y&&a===b?n*(n+1)/2:n*q;
   after+=k;max=Math.max(max,k);bins++;
   const key=subKey(x,y,a,b);
   if(target.has(key)){
    if(target.get(key)[4]!==k)throw Error("live predecessor bin mass mismatch "+key);
    jobs.push({x,y,a,b,l,r,pre:k,diag:x===y&&a===b});
   }
  }
  if(after>pre)throw Error("more pairs after refinement");
  tally.push({x,y,pre,after,bins,max,first:[l.recs.length,l.pool.size],second:[r.recs.length,r.pool.size]});
  excluded+=pre-after;coveredPre+=pre;coveredPost+=after;
  if(tally.length<=5||tally.length%25===0)note({tested:tally.length,tally:tally.at(-1),remainingBound:363503-excluded});
  budget("completed bin");
 }catch(e){if(!String(e.message).startsWith("bounded guard"))throw e;stop=e.message;break;}
}

if(tally.length!==parents.size||tally.length!==24||jobs.length!==99||jobs.reduce((s,v)=>s+v.pre,0)!==5858)throw Error("scoped preceding census mismatch");
jobs.sort((a,b)=>b.pre-a.pre||a.x-b.x||a.y-b.y||a.a-b.a||a.b-b.b);
function encode(a,b,l,r){if(l===r&&a>b){const z=a;a=b;b=z;}return 1+2*a+2**(2*l)*b;}
const subMemo=new Map(),rootMemo=new Map();
function expand(n,i,which=null){
 if(n===1)return [0];if(n===2)return[1];
 const u=F[n][i],key=[n,i,which??""].join("|");
 if(subMemo.has(key))return subMemo.get(key);
 const out=[];
 for(let h=0;h<u.parts.length;h+=3){
  const a=u.parts[h],b=n-a,p=u.parts[h+1],q=u.parts[h+2],X=F[a][p],Y=F[b][q];
  if(which!==null&&kSig(topSig(a,b,X.k,Y.k))!==which)continue;
  const L=expand(a,p),R=expand(b,q),same=a===b&&p===q;
  for(let x=0;x<L.length;x++)for(let y=same?x:0;y<R.length;y++)out.push(encode(L[x],R[y],a,b));
 }
 const want=which===null?u.m:(u.h?.get(which)?.[1]??0);
 if(out.length!==want||new Set(out).size!==out.length)throw Error("proper phenotype expansion mismatch");
 subMemo.set(key,out);expandedCodes+=out.length;if(expandedCodes%5000<out.length)budget("shape expansion");
 return out;
}
function rootShapes(u,ds,expected){
 const key=[u.a,u.b,u.p,u.q,ds].join(",");
 if(rootMemo.has(key)){const n=rootMemo.get(key);if(n.length!==expected)throw Error("cached membership size");return n;}
 const t=registry[ds],a=u.a,b=u.b,p=u.p,q=u.q,X=F[a][p],Y=F[b][q],s=kSig(t.a),r=kSig(t.b),combinations=[[s,r]];
 if(s!==r&&!u.same)combinations.push([r,s]);
 const answer=[];
 for(const [s,r]of combinations){
  if(!X.h.has(s)||!Y.h.has(r))continue;
  const L=expand(a,p,s),R=expand(b,q,r),same=u.same&&s===r;
  for(let i=0;i<L.length;i++)for(let j=same?i:0;j<R.length;j++)answer.push(encode(L[i],R[j],a,b));
 }
 if(answer.length!==expected||new Set(answer).size!==answer.length)throw Error(JSON.stringify({error:"actual root variant provenance",key,ds,expected,seen:answer.length}));
 rootMemo.set(key,answer);expandedCodes+=answer.length;return answer;
}
const feeCache=new Map(),predicateCache=new Map();
function actualFee(code,a,b,i,j,z){
 let m=feeCache.get(code);if(!m){m=new Map();feeCache.set(code,m);}
 const k=(((a*S+i)*S+j)*S+z);
 if(m.has(k))return m.get(k);
 const T=shape.parse(code);
 if(T.n!==24||T.c!==i+j+z)throw Error("opposite shape/template mismatch");
 const v=[a-2*i-z,i,b-2*j-z,j,z];
 const f=z*D+Math.min(...fixed.fixed(T,v).map(x=>api.curve(x)[0]));
 const sig=topSig(T.a.n,T.b.n,T.a.c,T.b.c);
 if(!(f>=deep.oneFee(sig,a,b,i,j,z)&&Number.isFinite(f)))throw Error("exact shape floor/coverage");
 m.set(k,f);feeCacheSize++;if(++rootFeeTests%1000===0)budget("exact fee");
 return f;
}
function predicate(opposite,u){
 let p=predicateCache.get(opposite);if(!p){p=new Map();predicateCache.set(opposite,p);}
 if(p.has(u.id))return p.get(u.id);
 const ok=u.row.some(([st,i,j,z])=>st+actualFee(opposite,u.a,u.b,i,j,z)<=C);
 p.set(u.id,ok);if(++rootPredicates%3000===0)budget("root predicate");
 return ok;
}

const pairList=[], seen=new Set(), sections=[];
let groupJoins=0;
for(const k of jobs){
 const view=[k.x,k.y,k.a,k.b,k.pre],key=subKey(...view),before=pairList.length;
 subBin=view;
 budget("begin scoped exact capture");
 for(let i=0;i<k.l.g.length;i++)for(let j=k.diag?i:0;j<k.r.g.length;j++){
  groupJoins++;
  const [u,n]=k.l.g[i],[v,m]=k.r.g[j];
  const X=rootShapes(u,k.a,n).filter(c=>predicate(c,v));
  if(!X.length)continue;
  const same=k.diag&&u===v,Y=same?X:rootShapes(v,k.b,m).filter(c=>predicate(c,u));
  for(let p=0;p<X.length;p++)for(let q=same?p:0;q<Y.length;q++){
   const l=Math.min(X[p],Y[q]),r=Math.max(X[p],Y[q]),ids=l+"|"+r;
   if(seen.has(ids))throw Error("overlapping canonical pairs "+ids);
   seen.add(ids);pairList.push({l,r,j:0,bin:view});
  }
 }
 const post=pairList.length-before;
 if(post!==target.get(key)[5])throw Error("live exact count mismatch "+key);
 sections.push([...view,post]);budget("complete scoped exact capture");
}
if(pairList.length!==200||seen.size!==200||new Set(pairList.flatMap(v=>[v.l,v.r])).size!==124)throw Error("scoped canonical pair census");
return {sections,pairs:pairList,parentBins:tally.length,groupJoins,rootFeeTests,rootPredicates,ms:Date.now()-t0};
}
function literal(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return {check};
}
const sigs=[[1,23,0,1],[1,23,0,2],[1,23,0,3],[1,23,0,4],[1,23,0,5],[1,23,0,6],[1,23,0,7],[1,23,0,8],[1,23,0,9],[1,23,0,10],[1,23,0,11],[2,22,1,1],[2,22,1,2],[2,22,1,3],[2,22,1,4],[2,22,1,5],[2,22,1,6],[2,22,1,7],[2,22,1,8],[2,22,1,9],[2,22,1,10],[2,22,1,11],[3,21,1,1],[3,21,1,2],[3,21,1,3],[3,21,1,4],[3,21,1,5],[3,21,1,6],[3,21,1,7],[3,21,1,8],[3,21,1,9],[3,21,1,10],[4,20,1,1],[4,20,1,2],[4,20,1,3],[4,20,1,4],[4,20,1,5],[4,20,1,6],[4,20,1,7],[4,20,1,8],[4,20,1,9],[4,20,1,10],[4,20,2,1],[4,20,2,2],[4,20,2,3],[4,20,2,4],[4,20,2,5],[4,20,2,6],[4,20,2,7],[4,20,2,8],[4,20,2,9],[4,20,2,10],[5,19,1,1],[5,19,1,2],[5,19,1,3],[5,19,1,4],[5,19,1,5],[5,19,1,6],[5,19,1,7],[5,19,1,8],[5,19,1,9],[5,19,2,1],[5,19,2,2],[5,19,2,3],[5,19,2,4],[5,19,2,5],[5,19,2,6],[5,19,2,7],[5,19,2,8],[5,19,2,9],[6,18,1,1],[6,18,1,2],[6,18,1,3],[6,18,1,4],[6,18,1,5],[6,18,1,6],[6,18,1,7],[6,18,1,8],[6,18,1,9],[6,18,2,1],[6,18,2,2],[6,18,2,3],[6,18,2,4],[6,18,2,5],[6,18,2,6],[6,18,2,7],[6,18,2,8],[6,18,2,9],[6,18,3,1],[6,18,3,2],[6,18,3,3],[6,18,3,4],[6,18,3,5],[6,18,3,6],[6,18,3,7],[6,18,3,8],[6,18,3,9],[7,17,1,1],[7,17,1,2],[7,17,1,3],[7,17,1,4],[7,17,1,5],[7,17,1,6],[7,17,1,7],[7,17,1,8],[7,17,2,1],[7,17,2,2],[7,17,2,3],[7,17,2,4],[7,17,2,5],[7,17,2,6],[7,17,2,7],[7,17,2,8],[7,17,3,1],[7,17,3,2],[7,17,3,3],[7,17,3,4],[7,17,3,5],[7,17,3,6],[7,17,3,7],[7,17,3,8],[8,16,1,1],[8,16,1,2],[8,16,1,3],[8,16,1,4],[8,16,1,5],[8,16,1,6],[8,16,1,7],[8,16,1,8],[8,16,2,1],[8,16,2,2],[8,16,2,3],[8,16,2,4],[8,16,2,5],[8,16,2,6],[8,16,2,7],[8,16,2,8],[8,16,3,1],[8,16,3,2],[8,16,3,3],[8,16,3,4],[8,16,3,5],[8,16,3,6],[8,16,3,7],[8,16,3,8],[8,16,4,1],[8,16,4,2],[8,16,4,3],[8,16,4,4],[8,16,4,5],[8,16,4,6],[8,16,4,7],[8,16,4,8],[9,15,1,1],[9,15,1,2],[9,15,1,3],[9,15,1,4],[9,15,1,5],[9,15,1,6],[9,15,1,7],[9,15,2,1],[9,15,2,2],[9,15,2,3],[9,15,2,4],[9,15,2,5],[9,15,2,6],[9,15,2,7],[9,15,3,1],[9,15,3,2],[9,15,3,3],[9,15,3,4],[9,15,3,5],[9,15,3,6],[9,15,3,7],[9,15,4,1],[9,15,4,2],[9,15,4,3],[9,15,4,4],[9,15,4,5],[9,15,4,6],[9,15,4,7],[10,14,1,1],[10,14,1,2],[10,14,1,3],[10,14,1,4],[10,14,1,5],[10,14,1,6],[10,14,1,7],[10,14,2,1],[10,14,2,2],[10,14,2,3],[10,14,2,4],[10,14,2,5],[10,14,2,6],[10,14,2,7],[10,14,3,1],[10,14,3,2],[10,14,3,3],[10,14,3,4],[10,14,3,5],[10,14,3,6],[10,14,3,7],[10,14,4,1],[10,14,4,2],[10,14,4,3],[10,14,4,4],[10,14,4,5],[10,14,4,6],[10,14,4,7],[10,14,5,1],[10,14,5,2],[10,14,5,3],[10,14,5,4],[10,14,5,5],[10,14,5,6],[10,14,5,7],[11,13,1,1],[11,13,1,2],[11,13,1,3],[11,13,1,4],[11,13,1,5],[11,13,1,6],[11,13,2,1],[11,13,2,2],[11,13,2,3],[11,13,2,4],[11,13,2,5],[11,13,2,6],[11,13,3,1],[11,13,3,2],[11,13,3,3],[11,13,3,4],[11,13,3,5],[11,13,3,6],[11,13,4,1],[11,13,4,2],[11,13,4,3],[11,13,4,4],[11,13,4,5],[11,13,4,6],[11,13,5,1],[11,13,5,2],[11,13,5,3],[11,13,5,4],[11,13,5,5],[11,13,5,6],[12,12,1,1],[12,12,1,2],[12,12,1,3],[12,12,1,4],[12,12,1,5],[12,12,1,6],[12,12,2,2],[12,12,2,3],[12,12,2,4],[12,12,2,5],[12,12,2,6],[12,12,3,3],[12,12,3,4],[12,12,3,5],[12,12,3,6],[12,12,4,4],[12,12,4,5],[12,12,4,6],[12,12,5,5],[12,12,5,6],[12,12,6,6]].map(([a,b,x,y],idx)=>({a,b,x,y,k:x+y,idx}));
const expected=[[28,132,3,1,3],[36,253,8,2,16],[37,254,12,2,24],[37,257,12,7,84],[38,254,76,1,76],[38,257,76,3,228],[39,258,5,2,10],[45,253,1,2,2],[46,254,3,2,6],[46,257,3,7,21],[47,254,49,1,49],[47,257,49,3,147],[48,258,8,2,16],[49,261,1,10,10],[50,261,1,1,1],[51,261,3,1,3],[74,132,1,29,29],[74,253,19,2,38],[74,257,1,65,65],[75,132,30,3,90],[75,133,2,32,64],[75,140,2,16,32],[75,254,18,2,36],[75,257,30,7,210],[75,258,2,213,426],[76,254,40,1,40],[76,257,102,3,306],[76,258,3,49,147],[77,258,4,2,8],[82,132,2,29,58],[82,253,32,2,64],[82,257,2,65,130],[83,132,145,3,435],[83,133,6,32,192],[83,140,6,16,96],[83,254,79,2,158],[83,255,2,4,8],[83,257,145,7,1015],[83,258,6,213,1278],[84,132,1180,1,1180],[84,133,89,3,267],[84,134,2,29,58],[84,140,89,2,178],[84,141,2,29,58],[84,148,2,6,12],[84,254,591,1,591],[84,255,46,1,46],[84,256,2,2,4],[84,257,1180,3,3540],[84,258,89,49,4361],[84,259,2,85,170],[84,261,2,313,626],[85,258,224,2,448],[85,259,8,6,48],[85,261,8,43,344],[86,261,15,10,150],[87,261,6,1,6],[91,132,2,1,2],[91,257,2,7,14],[92,254,57,1,57],[92,255,2,1,2],[92,257,104,3,312],[92,258,6,49,294],[93,258,60,2,120],[93,259,2,6,12],[93,261,2,43,86],[94,261,8,10,80],[95,261,14,1,14],[96,261,5,1,5],[124,253,1,13,13],[125,253,3,2,6],[126,254,4,2,8],[126,257,4,7,28],[127,254,7,1,7],[127,257,7,3,21],[128,258,1,2,2],[131,253,2,13,26],[132,164,3,21,63],[132,169,29,1,29],[132,170,3,44,132],[132,171,1,518,518],[132,176,1,1,1],[132,253,135,2,270],[132,254,29,22,638],[132,255,1,35,35],[132,257,29,65,1885],[132,258,3,1027,3081],[132,261,1,2743,2743],[133,170,32,1,32],[133,171,3,62,186],[133,254,337,2,674],[133,255,3,4,12],[133,257,337,7,2359],[133,258,32,213,6816],[133,261,3,766,2298],[134,171,29,2,58],[134,254,929,1,929],[134,255,30,1,30],[134,257,929,3,2787],[134,258,126,49,6174],[134,259,2,85,170],[134,261,29,313,9077],[135,258,152,2,304],[135,259,5,6,30],[135,261,43,43,1849],[136,261,22,10,220],[136,262,1,34,34],[139,253,6,2,12],[140,170,16,1,16],[140,171,2,62,124],[140,254,138,2,276],[140,255,2,4,8],[140,257,138,7,966],[140,258,16,213,3408],[140,261,2,766,1532],[141,171,29,2,58],[141,254,1302,1,1302],[141,255,31,1,31],[141,257,1302,3,3906],[141,258,157,49,7693],[141,259,1,85,85],[141,261,29,313,9077],[142,258,595,2,1190],[142,259,15,6,90],[142,261,142,43,6106],[143,261,163,10,1630],[143,262,1,34,34],[144,261,52,1,52],[144,262,4,1,4],[147,254,3,2,6],[147,257,3,7,21],[148,254,156,1,156],[148,255,6,1,6],[148,257,156,3,468],[148,258,19,49,931],[148,259,1,85,85],[148,261,6,313,1878],[149,258,240,2,480],[149,259,6,6,36],[149,261,55,43,2365],[150,261,187,10,1870],[150,262,2,34,68],[151,261,145,1,145],[151,262,4,1,4],[152,261,20,1,20],[152,262,4,1,4],[152,263,1,2,2],[152,264,1,1,1],[191,253,30,2,60],[191,254,4,22,88],[191,257,4,65,260],[192,254,22,2,44],[192,257,22,7,154],[193,254,40,1,40],[193,255,2,1,2],[193,257,40,3,120],[193,258,2,49,98],[194,258,1,2,2],[197,253,12,2,24],[198,254,65,2,130],[198,257,65,7,455],[199,254,371,1,371],[199,255,11,1,11],[199,257,371,3,1113],[199,258,11,49,539],[200,258,45,2,90],[200,259,1,6,6],[200,261,1,43,43],[201,261,1,10,10],[204,254,2,2,4],[204,257,2,7,14],[205,254,272,1,272],[205,255,16,1,16],[205,257,272,3,816],[205,258,16,49,784],[206,258,116,2,232],[206,259,1,6,6],[206,261,1,43,43],[207,261,14,10,140],[208,261,8,1,8],[211,254,4,1,4],[211,257,4,3,12],[212,258,8,2,16],[213,261,2,10,20],[214,261,8,1,8],[215,261,2,1,2],[252,252,1,1,1],[253,253,13,13,91],[253,254,2,93,186],[253,257,2,228,456],[254,254,22,22,253],[254,255,2,35,70],[254,256,1,15,15],[254,257,22,65,1430],[254,258,2,1027,2054],[254,259,1,1154,1154],[254,261,1,2743,2743],[255,255,4,4,10],[255,256,1,2,2],[255,257,35,7,245],[255,258,4,213,852],[255,259,1,261,261],[255,261,1,766,766],[256,256,2,2,3],[256,257,15,3,45],[256,258,2,49,98],[256,259,2,85,170],[256,261,2,313,626],[257,257,65,65,2145],[257,258,7,1027,7189],[257,259,3,1154,3462],[257,261,3,2743,8229],[258,258,213,213,22791],[258,259,49,261,12789],[258,260,2,97,194],[258,261,49,766,37534],[258,262,2,1727,3454],[259,259,85,85,3655],[259,260,6,46,276],[259,261,85,313,26605],[259,262,6,759,4554],[260,260,5,5,15],[260,261,46,43,1978],[260,262,5,109,545],[260,263,2,70,140],[260,264,2,86,172],[261,261,313,313,49141],[261,262,43,759,32637],[261,263,10,239,2390],[261,264,10,456,4560],[261,265,1,216,216],[261,266,1,17,17],[262,262,109,109,5995],[262,263,34,70,2380],[262,264,34,86,2924],[262,265,1,86,86],[262,266,1,10,10],[263,263,23,23,276],[263,264,23,27,621],[263,265,2,37,74],[263,266,2,7,14],[264,264,27,27,378],[264,265,1,37,37],[264,266,1,7,7],[265,265,4,4,10],[265,266,4,3,12],[266,266,3,3,6]], witness=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]];

const frozen=[[141,261,248,897,430,4],[149,261,193,897,408,2],[142,261,244,897,391,2],[134,261,366,897,387,4],[142,261,323,897,357,1],[141,261,327,897,258,2],[135,261,364,897,255,3],[134,261,365,897,215,3],[133,261,370,903,200,4],[84,132,67,378,194,2],[132,261,378,903,193,1],[148,261,201,897,172,2],[142,261,322,897,170,1],[142,261,243,897,153,2],[142,261,247,897,153,3],[149,261,196,897,153,3],[84,132,70,378,119,1],[140,261,256,903,100,3],[140,261,335,903,100,1],[133,261,370,897,98,4],[132,261,378,1045,97,1],[134,261,369,897,86,1],[141,261,251,897,86,1],[135,261,368,897,85,3],[142,261,250,897,85,3],[149,261,301,897,85,1],[132,261,378,897,55,1],[133,261,373,897,49,1],[140,261,256,897,49,3],[140,261,335,897,49,1],[84,133,67,370,48,9],[134,261,372,897,43,1],[148,261,309,897,43,1],[84,132,93,378,40,3],[84,133,70,370,40,4],[83,133,89,370,39,1],[135,261,371,897,34,2],[149,261,212,897,34,1],[83,133,84,370,26,1],[84,140,67,256,24,8],[84,140,70,256,20,3],[83,140,89,256,15,1],[83,133,86,370,13,1],[83,140,84,256,10,1],[84,133,117,370,10,2],[84,140,117,256,10,2],[84,141,67,248,10,6],[84,141,70,248,10,6],[84,133,119,370,9,1],[84,134,67,366,9,4],[84,134,70,366,9,4],[84,140,119,256,9,1],[84,133,145,370,6,1],[84,140,145,256,6,1],[75,133,167,370,5,1],[75,133,170,370,5,1],[83,140,86,256,5,1],[84,134,67,365,5,3],[84,134,70,365,5,3],[152,261,190,897,5,5],[84,133,93,370,4,2],[84,133,147,370,4,1],[84,140,147,256,4,1],[84,141,67,423,4,2],[84,141,70,423,4,2],[84,148,67,201,4,3],[84,148,70,201,4,3],[152,261,186,897,3,3],[152,261,197,897,3,3],[152,261,294,897,3,3],[152,261,298,897,3,3],[75,140,167,256,2,1],[75,140,170,256,2,1],[84,134,67,470,2,1],[84,134,67,499,2,1],[84,134,67,500,2,1],[84,134,70,470,2,1],[84,134,70,499,2,1],[84,134,70,500,2,1],[84,140,93,256,2,2],[152,261,305,897,2,2],[152,262,186,869,2,2],[84,134,67,469,1,1],[84,134,70,469,1,1],[84,140,67,335,1,1],[84,140,70,335,1,1],[84,141,67,455,1,1],[84,141,70,455,1,1],[152,261,207,897,1,1],[152,262,190,869,1,1],[152,262,294,869,1,1],[152,263,186,840,1,1],[152,264,186,868,1,1],[266,266,807,807,1,1],[266,266,807,808,1,1],[266,266,807,838,1,1],[266,266,808,808,1,1],[266,266,808,838,1,1],[266,266,838,838,1,1]];
const h={"rootLedger2939":{"count":2939,"bytes":61323,"hash":"18862f5b8b4ad3b01d3b4f59bc5ab7fc0b037796c02ac45c39cd672119651f7a"},"rootLive99":{"count":99,"bytes":1962,"hash":"9b297d2e5b61a2f00485f5dc97c7c77f59340fb713ed87a5216cb2f9c66e6143"},"rootPairs200":{"count":200,"bytes":9972,"hash":"9e619cef87f7207f2f267f2fca13364d0759853617cbc6394e665e6ee9d5ed3f"},"allColumnLive54":{"count":54,"bytes":3815,"hash":"d14ecb5a4e7bf756202f97a67c926c2375a4cfb98129c04a3cfb8de804238068"}};
let input=frozen;
if(process.argv[2]){
 const fs=require("node:fs"),text=fs.readFileSync(process.argv[2],"utf8").trim();
 let parsed;
 try{parsed=JSON.parse(text);}catch{parsed=text.split("\n").filter(x=>x.trim()).map(x=>JSON.parse(x)).find(x=>x.rootTally);}
 const data=Array.isArray(parsed)?parsed:parsed?.rootTally;
 if(!Array.isArray(data))throw Error("missing checkpoint rows");
 const tuples=data.map(x=>Array.isArray(x)?x:[x.x,x.y,x.a,x.b,x.pre,x.post]);
 if(tuples.length===2939&&sha(csv(tuples))!==h.rootLedger2939.hash)throw Error("full root ledger hash mismatch");
 if(tuples.length!==2939&&tuples.length!==99)throw Error("unexpected checkpoint scope");
 input=tuples.filter(x=>x[5]>0);
}
if(sha(csv(input))!==h.rootLive99.hash)throw Error("99-bin interface hash mismatch");
const A=fee(38),s=shapeInfo(A),f=exactProfile(A,s);
const result=run(A,projected(A),s,f,sigs,expected,()=>{},()=>{},input);
const idHash=sha(csv(identities(result.pairs)));
if(idHash!==h.rootPairs200.hash)throw Error("200 shape IDs interface hash mismatch");
console.log(JSON.stringify({...result,idHash}));
```

<!-- stage: columns -->
```javascript

const fs=require("node:fs"), manifests={"rootLedger2939":{"count":2939,"bytes":61323,"hash":"18862f5b8b4ad3b01d3b4f59bc5ab7fc0b037796c02ac45c39cd672119651f7a"},"rootLive99":{"count":99,"bytes":1962,"hash":"9b297d2e5b61a2f00485f5dc97c7c77f59340fb713ed87a5216cb2f9c66e6143"},"rootPairs200":{"count":200,"bytes":9972,"hash":"9e619cef87f7207f2f267f2fca13364d0759853617cbc6394e665e6ee9d5ed3f"},"allColumnLive54":{"count":54,"bytes":3815,"hash":"d14ecb5a4e7bf756202f97a67c926c2375a4cfb98129c04a3cfb8de804238068"},"allColumnAll200":{"count":200,"directions":400,"bytes":12444,"hash":"9e7064f270adb4f22501aa9c0b3cab1bfe06f86da200d21b0b50ea689b0ea2d9"}};

function fee(cap){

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
return {D,C,curve,free,fee,rho,join,retain,ak,stats:()=>({checks,generated,fpc:fp.size,curve:allCurves.size,fm:memo.size})};

}

function literal(api){

const D=api.D;
function metadata(t,N){
 const lca=new Int8Array(N*N),sgn=new Int8Array(N*N),ch=[],lef=[],rig=[];
 function rec(t){
  if(Number.isInteger(t))return[t];
  const a=rec(t[0]),b=rec(t[1]),v=ch.length;ch.push(a.length===1&&b.length===1);lef.push(a.length);rig.push(b.length);
  for(const i of a)for(const j of b){lca[i*N+j]=lca[j*N+i]=v;sgn[i*N+j]=1;sgn[j*N+i]=-1;}
  return a.concat(b);
 }
 const u=rec(t);if(u.length!==N||new Set(u).size!==N||Math.min(...u)!==0||Math.max(...u)!==N-1)throw Error("labels");
 return{lca,sgn,ch,lef,rig};
}
function layout(L,R,N){
 const l=metadata(L,N),r=metadata(R,N),m=Array.from({length:N-1},()=>new Int8Array(N-1));
 let common=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const k=i*N+j,u=l.lca[k],v=r.lca[k];m[u][v]+=l.sgn[k]*r.sgn[k];if(l.ch[u]&&r.ch[v])common++;
 }
 const rightRootPartial=m.reduce((s,a)=>s+Math.abs(a[N-2]),0)+Math.floor(r.lef.at(-1)/2)+Math.floor(r.rig.at(-1)/2);
 const leftRootPartial=m[N-2].reduce((s,a)=>s+Math.abs(a),0)+Math.floor(l.lef.at(-1)/2)+Math.floor(l.rig.at(-1)/2);
 const ci=l.ch.reduce((s,x)=>s+ +x,0)+r.ch.reduce((s,x)=>s+ +x,0)-common;
 const M=m.filter((_,i)=>!l.ch[i]).map(a=>[...a].filter((_,j)=>!r.ch[j]));
 const T=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 return{C:ci,M,T,common,rightRootPartial,leftRootPartial};
}
function moment(terms,t){
 const p=terms.filter(n=>n!==0).map(x=>Math.abs(x)).sort((a,b)=>b-a).join(","),v=api.curve(p);t=Math.abs(t);
 return t<v.length?v[t]:D*t;
}
function costs(M,C){
 const m=M.length;
 const cols=M[0]?.map((_,j)=>M.map(x=>x[j]))??[];
 let average=cols.reduce((s,c)=>s+moment(c,0),C*D), choices=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let plus=C*D,minus=C*D;
  for(const c of cols){
   const t=c.filter((_,k)=>k!==i&&k!==j);
   plus+=moment(t,c[i]+c[j]);minus+=moment(t,c[i]-c[j]);
  }
  if(plus+minus!==2*average)throw Error("splitting identity");
  choices.push({i,j,plus,minus,conditioned:Math.max(plus,minus)});
 }
 return {average,choices,best:Math.max(average,...choices.map(x=>x.conditioned))};
}
function literal(M,C){
 const n=M.length, arr=[],L=M[0]?.length??0, S=1<<n, pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,0,0]);
 let mean=0,actual=0;
 for(let m=0;m<S;m++){
  let t=C;
  for(let j=0;j<L;j++){
   let s=0;for(let i=0;i<n;i++)s+=M[i][j]*(m>>i&1?1:-1);t+=Math.abs(s);
  }
  if(t>actual)actual=t;mean+=t;
  for(const p of pairs)p[(m>>p[0]&1)===(m>>p[1]&1)?2:3]+=t;
 }
 return{actual,mean:mean*D/S,pairs:pairs.map(([i,j,p,q])=>[i,j,2*p*D/S,2*q*D/S])};
}
function check(L,R,N){
 const x=layout(L,R,N),a=costs(x.M,x.C),b=costs(x.T,x.C),e=literal(x.M,x.C),f=literal(x.T,x.C);
 if(e.actual!==f.actual||a.average!==e.mean||b.average!==f.mean||a.best>e.actual*D||b.best>f.actual*D)throw Error("literal baseline or bound mismatch");
 for(const [vals,literalVals,M]of [[a.choices,e.pairs,x.M],[b.choices,f.pairs,x.T]])for(let v=0;v<vals.length;v++){
  const {i,j,plus,minus}=vals[v],tar=literalVals[v];
  if(i!==tar[0]||j!==tar[1]||plus!==tar[2]||minus!==tar[3])throw Error("literal pair comparison");
  if(N<=7){
   const flip=M.map((u,k)=>k===i?u.map(z=>-z):u),v2=costs(flip,x.C).choices[v];
   if(v2.plus!==minus||v2.minus!==plus)throw Error("row-rotation gauge");
  }
 }
 return {n:N,common:x.common,constant:x.C,cached:[a.average/D,b.average/D],newBound:[a.best/D,b.best/D],exact:e.actual,rootOnly:[x.rightRootPartial,x.leftRootPartial],bestPivots:[a,b].map(y=>y.choices.filter(z=>z.conditioned===y.best).slice(0,2).map(({i,j,plus,minus})=>[i,j,plus/D,minus/D]))};
}
function shape(n){
 const A=[[],[null]];
 for(let k=2;k<=n;k++){
  A[k]=[];
  for(let a=1;a*2<=k;a++){const b=k-a;for(let i=0;i<A[a].length;i++)for(let j=a===b?i:0;j<A[b].length;j++)A[k].push([A[a][i],A[b][j]]);}
 }
 return A[n];
}
function label(t,z){let j=0;function rec(u){return u===null?z[j++]:[rec(u[0]),rec(u[1])];}return rec(t);}
function perms(n){const a=[...Array(n).keys()],v=[];function rec(k){if(k===n){v.push([...a]);return;}for(let j=k;j<n;j++){[a[k],a[j]]=[a[j],a[k]];rec(k+1);[a[k],a[j]]=[a[j],a[k]];}}rec(0);return v;}

return {check};
}

function sha(s){
 const bytes=Array.from(s,x=>x.charCodeAt(0));if(bytes.some(x=>x>=128))throw Error("ASCII only");
 const len=bytes.length*8;bytes.push(128);
 while(bytes.length%64!==56)bytes.push(0);
 for(let i=7;i>=0;i--)bytes.push(Math.floor(len/2**(8*i))%256);
 const constants=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const H=new Uint32Array([0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]), w=new Uint32Array(64);
 const rot=(x,n)=>(x>>>n)|(x<<(32-n));
 for(let start=0;start<bytes.length;start+=64){
  for(let j=0;j<16;j++){const k=start+4*j;w[j]=(bytes[k]<<24)|(bytes[k+1]<<16)|(bytes[k+2]<<8)|bytes[k+3];}
  for(let j=16;j<64;j++){const a=w[j-15],b=w[j-2];w[j]=w[j-16]+(rot(a,7)^rot(a,18)^(a>>>3))+w[j-7]+(rot(b,17)^rot(b,19)^(b>>>10));}
  let[a,b,c,d,e,f,g,h]=H;
  for(let j=0;j<64;j++){
   const t1=(h+(rot(e,6)^rot(e,11)^rot(e,25))+((e&f)^(~e&g))+constants[j]+w[j])|0,
         t2=((rot(a,2)^rot(a,13)^rot(a,22))+((a&b)^(a&c)^(b&c)))|0;
   h=g;g=f;f=e;e=(d+t1)|0;d=c;c=b;b=a;a=(t1+t2)|0;
  }
  const q=[a,b,c,d,e,f,g,h];for(let j=0;j<8;j++)H[j]+=q[j];
 }
 return Array.from(H,x=>x.toString(16).padStart(8,"0")).join("");
}
function csv(rows){
 const order=(a,b)=>{for(let i=0;i<a.length;i++){const x=a[i],y=b[i];if(x===y)continue;if(x==="-")return -1;if(y==="-")return 1;return x-y;}return 0;};
 return rows.slice().sort(order).map(v=>v.join(",")).join("\n")+"\n";
}
function identities(a){return a.map(x=>[x.l,x.r,x.j,...x.bin]);}
function prices(a){return a.map(x=>[x.l,x.r,x.j,x.left===null?"-":x.left*2**24,x.right===null?"-":x.right*2**24,...x.bin]);}

function column(api,mode,cap){

const started=Date.now(), D=api.D, C=cap*D, Inf=Infinity;
const altCurves=new Map(), profiles=new Map(), structural=new Map(), allQueries=new Map(), rMemo=new Map(), fallbackByN=new Map();
let generated=0,transitions=0,profileCalls=0;
function budget(){if(Date.now()-started>70000||generated>13000000||profiles.size>170000)throw Error("all-column guard");}
function moment(q) {
 if(mode==="type")return api.curve(q);
 if(altCurves.has(q))return altCurves.get(q);
 const a=q?q.split(",").map(Number):[], total=a.reduce((s,x)=>s+x,0), u=new Int32Array(2*total+1);
 let count=1,cur=new Int32Array(1).fill(1),radius=0;
 for(const x of a){
  const next=new Int32Array(cur.length+2*x);
  for(let i=0;i<cur.length;i++)if(cur[i]){next[i]+=cur[i];next[i+2*x]+=cur[i];}
  cur=next;radius+=x;count*=2;
 }
 u[0]=cur[radius];
 for(let i=1;i<=radius;i++)u[i]=cur[radius+i]+cur[radius-i];
 const o=new Float64Array(radius+1),step=D/count;
 let outside=0,inside=0;
 for(let i=0;i<=radius;i++)outside+=i*u[i];
 for(let i=0;i<=radius;i++){
  inside+=u[i];outside-=i*u[i];o[i]=(i*inside+outside)*step;
 }
 altCurves.set(q,o);return o;
}
function keep(all){
 if(mode==="type")return api.retain(all);
 const rows=[...all].map(x=>[x,moment(x)]).sort((a,b)=>a[1].length-b[1].length||a[1][0]-b[1][0]||a[0].localeCompare(b[0]));
 const ans=[];
 outer:for(const q of rows){
  for(const p of ans){
   if(p[1].length>q[1].length)continue;
   let i=0;while(i<p[1].length&&p[1][i]<=q[1][i])i++;
   if(i===p[1].length)continue outer;
  }
  ans.push(q);
 }
 return ans.map(x=>x[0]);
}
function join(a,b,d){
 if(mode==="type")return api.join(a,b,d);
 const u=[...a?a.split(","):[],...b?b.split(","):[],...d?[String(d)]:[]];
 return u.sort((x,y)=>+y-+x).join(",");
}
function split(t,k,X,Y,d,out){
 for(const a of X)for(const b of Y){
  const q=join(a,b,d);out.add(q);
  if(++generated%8192===0)budget();
 }
}
function permit(t,r,b,i,j,z){
 return r>=2*i+z&&b>=2*j+z&&r+b<=t.n&&i>=0&&j>=0&&z>=0&&i+j+z<=t.c&&r+b-i-j-z<=t.n-t.c;
}
function cp(t,r,b,i,j,z){
 if(!permit(t,r,b,i,j,z))return [];
 if(t.n<=2)return [""];
 if(r===0||b===0){ // Nonempty legal occupancies on a side have zero determinant profile.
  return [""];
 }
 const key=[t.id,r,b,i,j,z].join("|");if(profiles.has(key))return profiles.get(key);
 const A=t.a,B=t.b,out=new Set();
 for(let a=Math.max(0,r-B.n);a<=Math.min(A.n,r);a++)for(let b0=Math.max(0,b-B.n);b0<=Math.min(A.n-a,b);b0++){
  const q=r-a,p=b-b0;if(q+p>B.n)continue;
  const det=Math.abs(a*p-b0*q);
  for(let i0=Math.max(0,i-B.c);i0<=Math.min(i,A.c,a>>1);i0++)for(let j0=Math.max(0,j-B.c);j0<=Math.min(j,A.c-i0,b0>>1);j0++)
   for(let k=Math.max(0,z-B.c);k<=Math.min(z,A.c-i0-j0,a-2*i0,b0-2*j0);k++){
    if(!permit(A,a,b0,i0,j0,k)||!permit(B,q,p,i-i0,j-j0,z-k))continue;
    if(A.id===B.id&&(a-q||b0-p||i0-(i-i0)||j0-(j-j0)||k-(z-k))>0)continue;
    split(t,key,cp(A,a,b0,i0,j0,k),cp(B,q,p,i-i0,j-j0,z-k),det,out);
   }
 }
 const v=keep(out);profiles.set(key,v);profileCalls++;if((profileCalls&2047)===0)budget();return v;
}
function mass(v){return[v[0]+2*v[3]+v[5]+v[6],v[1]+2*v[4]+v[5]+v[7]];}
function vd(t,v){
 const N=t.n-2*t.c,K=t.c;
 if(v[0]+v[1]+v[2]!==N||v[3]+v[4]+v[5]+v[6]+v[7]+v[8]!==K)return [];
 const [r,b]=mass(v);if(t.n<=2||!r||!b)return [""];
 const key=t.id+"|"+v.join(",");if(structural.has(key))return structural.get(key);
 const A=t.a,B=t.b,na=A.n-2*A.c,ca=A.c,dv=new Array(9), rw=new Array(9),out=new Set();
 for(let x=Math.max(0,na-v[1]-v[2]);x<=Math.min(v[0],na);x++)for(let y=Math.max(0,na-x-v[2]);y<=Math.min(v[1],na-x);y++){
  dv[0]=x;dv[1]=y;dv[2]=na-x-y;
  function visit(k,todo){
   if(k===8){if(todo>v[8])return;dv[8]=todo;
    for(let k=0;k<9;k++)rw[k]=v[k]-dv[k];
    if(A.id===B.id){let q=0;for(let j=0;!q&&j<9;j++)q=dv[j]-rw[j];if(q>0)return;}
    const [a0,b0]=mass(dv),det=Math.abs(a0*b-b0*r);
    split(t,key,vd(A,dv.slice()),vd(B,rw.slice()),det,out);return;
   }
   let right=0;for(let j=k+1;j<9;j++)right+=v[j];
   for(let z=Math.max(0,todo-right);z<=Math.min(v[k],todo);z++){dv[k]=z;visit(k+1,todo-z);}
  }
  visit(3,ca);
 }
 const ans=keep(out);structural.set(key,ans);profileCalls++;if((profileCalls&2047)===0)budget();return ans;
}
function fixed(t,r,b,i,j,z){
 const key=[t.id,r,b,i,j,z].join("|");if(allQueries.has(key))return allQueries.get(key);
 let best=Inf;
 if(mode==="count"){for(const q of cp(t,r,b,i,j,z))best=Math.min(best,moment(q)[0]);}
 else {
  if(!permit(t,r,b,i,j,z))return Inf;
  const singles=t.n-2*t.c,cc=t.c-i-j-z,cr=r-2*i-z,cb=b-2*j-z;
  for(let x=Math.max(0,cr-singles);x<=Math.min(cr,cc);x++)for(let y=Math.max(0,cb-(singles-(cr-x)));y<=Math.min(cb,cc-x);y++){
   const v=[cr-x,cb-y,singles-cr+x-cb+y,i,j,z,x,y,cc-x-y];
   for(const a of vd(t,v))best=Math.min(best,moment(a)[0]);
  }
 }
 const ans=best+z*D;
 allQueries.set(key,ans);return ans;
}
function bound(L,R){
 const key=L.id+"|"+R.id;if(rMemo.has(key))return rMemo.get(key);
 if(R.n===1)return [0,0];
 if(R.n===2)return [0,D];
 const A=R.a,B=R.b,P=bound(L,A),Q=bound(L,B),f=new Float64Array(L.c+1).fill(Inf);
 for(let r=0;r<P.length;r+=2)for(let b=0;b<Q.length;b+=2){
  const i=P[r],j=Q[b],st=P[r+1]+Q[b+1];if(st>C)continue;
  for(let z=0;z<=Math.min(L.c-i-j,A.n-2*i,B.n-2*j);z++){
   const k=i+j+z,limit=Math.min(C,f[k]);
   if(st+api.fee(A.n,B.n,i,j,z)>limit)continue;
   const exact=st+fixed(L,A.n,B.n,i,j,z);
   if(exact<=limit)f[k]=exact;
   if(++transitions%1024===0)budget();
  }
 }
 const out=[];for(let i=0;i<f.length;i++)if(Number.isFinite(f[i]))out.push(i,f[i]);rMemo.set(key,out);return out;
}
function price(L,R){
 const row=bound(L,R);
 for(let i=0;i<row.length;i+=2)if(row[i]===L.c)return row[i+1]/D;
 return null;
}
function oracle(t){
 const result=new Map(), C=[0,1,2];
 for(let h=0;h<3**t.n;h++){
  let n=h,r=0,b=0,i=0,j=0,z=0,det=[];
  function visit(t){
   if(t.n===1){const c=n%3;n=Math.floor(n/3);return[+(c===0),+(c===1)];}
   const [a,b]=visit(t.a),[c,d]=visit(t.b);
   if(t.n===2){i+=a+c===2;j+=b+d===2;z+=a+c===1&&b+d===1;}
   else {const x=Math.abs(a*d-b*c);if(x)det.push(x);}
   return[a+c,b+d];
  }
  [r,b]=visit(t);
  let sum=0;for(let s=0;s<2**det.length;s++)sum+=Math.abs(det.reduce((p,v,i)=>p+(s>>i&1?v:-v),0));
  const v=sum*D/2**det.length+z*D,key=[r,b,i,j,z].join(",");if(v<(result.get(key)??Inf))result.set(key,v);
 }
 for(const [p,v]of result)if(v!==fixed(t,...p.split(",").map(Number)))throw Error("ternary oracle mismatch "+t.id+" "+p);
 return result.size;
}
return {price,oracle,stats:()=>({mode,profiles:profiles.size,types:structural.size,altCurves:altCurves.size,allQueries:allQueries.size,generated,profileCalls,transitions,ms:Date.now()-started})};

}
const cache=new Map();
function parse(id){
 if(cache.has(id))return cache.get(id);
 let p=0;function walk(){
  if(!(Math.floor(id/2**p++)%2))return {n:1,c:0,id:0};
  const a=walk(),b=walk();return {a,b,n:a.n+b.n,c:a.n===1&&b.n===1?1:a.c+b.c,id:1+2*a.id+2**(2*a.n)*b.id};
 }
 const t=walk();if(t.id!==id||p!==2*t.n-1)throw Error("invalid tree shape word");
 cache.set(id,t);return t;
}
const raw=fs.readFileSync(process.argv[2],"utf8").trim(), parsed=JSON.parse(raw), pairs=parsed.pairs??parsed;
if(!Array.isArray(pairs)||pairs.length!==200||sha(csv(identities(pairs)))!==manifests.rootPairs200.hash||pairs.some(x=>x.j!==0))throw Error("wrong 200-pair interface");
const options=process.argv.slice(3),modes=options.length?options:["count","type"];
if(modes.some(x=>!["count","type"].includes(x)))throw Error("unknown mode");
const samples=[[],[[1,0]]];for(let n=2;n<=8;n++){const o=[];for(let i=1;2*i<=n;i++)for(const [a,x]of samples[i])for(const [b,y]of samples[n-i])if(i!==n-i||x<=y)o.push([n,1+2*x+2**(2*i)*y]);samples[n]=o;}
const small=samples.slice(2,8).flat().concat(samples[8].slice(0,1)), witness=[[[[[0,7],[2,5]],[[1,6],[3,4]]],[[[[8,15],[11,12]],[[9,13],[10,14]]],[[[16,21],[19,22]],[[17,20],[18,23]]]]],[[[[[0,8],16],[[1,17],9]],[[[2,10],18],[[3,19],11]]],[[[[4,20],12],[[5,13],21]],[[[6,14],22],[[7,23],15]]]]];
const pLiteral=literal(fee(40)).check(witness[0],witness[1],24);
if(pLiteral.exact!==40||pLiteral.common!==0)throw Error("exact reference positive mismatch");
function word(t){if(Number.isInteger(t))return[1,0];const [a,x]=word(t[0]),[b,y]=word(t[1]);return[a+b,1+2*x+2**(2*a)*y];}
const checkWitness=witness.map(x=>parse(word(x)[1]));
let out=null, all=null, directionsHash=null,liveHash=null; const receipts=[];
for(const mode of modes){
 const P=column(fee(38),mode,38),controls=P.price(checkWitness[0],checkWitness[1]),reverse=P.price(checkWitness[1],checkWitness[0]);
 if(controls!==37.75||reverse!==34.875)throw Error("all-column reference fixture mismatch");
 const result=pairs.map(x=>({...x,left:P.price(parse(x.l),parse(x.r)),right:P.price(parse(x.r),parse(x.l))}));
 const sizes=small.map(([n,q])=>[n,q,P.oracle(parse(q))]);
 const live=result.filter(x=>x.left!==null&&x.right!==null);
 directionsHash=sha(csv(prices(result)));liveHash=sha(csv(prices(live)));
 if(live.length!==54||directionsHash!==manifests.allColumnAll200.hash||liveHash!==manifests.allColumnLive54.hash||sizes.reduce((s,x)=>s+x[2],0)!==2064)throw Error("all-column interface hash or oracle mismatch");
 if(all&&JSON.stringify(all)!==JSON.stringify(result))throw Error("directions differ between implementations");
 out=live;all=result;receipts.push({mode,stats:P.stats(),oracleShapes:sizes.length,oracleColourings:sizes.reduce((s,x)=>s+3**x[0],0),oracleMinima:sizes.reduce((s,x)=>s+x[2],0),reference:[pLiteral.exact,controls,reverse]});
}
console.log(JSON.stringify({pairs:out,allDirections:all,directionsHash,liveHash,receipts}));
```
