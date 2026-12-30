# Finite thresholds for individual optimality in adaptive OR trees

Exactly $d$ of $n$ labels are marked. An adaptive query asks whether a subset meets the marked set. Let $M(d,n)$ be the least worst-case height of a deterministic tree recovering that set.

**Conditional result for review.** For integers $d<n$ and each row below, $d\ge d_0$ and $n\le cd$ imply $M(d,n)=n-1$. The first three ranges include $M(75,219)=218$, $M(100,293)=292$ and $M(200,588)=587$. These statements concern the strict side of the cutoff. At equality $n=3d$, [NickPlaysCrypto #933](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/933) already gave a counterexample.

| $c$ | $d_0$ here | Earlier sufficient start at this ratio in #15323 |
|---:|---:|---:|
| 2.92 | 51 (63 without the last corollary) | |
| 2.93 | 86 | 143 |
| 2.94 | 167 | |
| 2.95 | 261 | 281 |
| 2.96 | 501 | 526 |
| 2.967 | 1122 | 1152 |
| 2.967275 | 1162 | 1192 |
| 2.97 | 2034 | 2101 |
| 2.972 | 4072 | 4143 |
| 2.973 | 7445 | 7556 |
| 2.974 | 30039 | 30424 |
| 2.9742 | 65001 | 65776 |

The improvement comes from a lower bound for the maximum atom valid from variance 16, combined with an explicit split at 111 isolated triples. Many triples have a lower guaranteed weight but consume less variance. We charge that variance saving even in the unbounded range. The final check propagates rational ratios by a whole period of the floor function. I claim neither sharp thresholds nor a Lean formalization.

## Dependencies

I assume the mathematical inputs below, including their stated dependencies.

* [S, sturdy4days #14953](https://github.com/sturdy4days/left-to-solve-biology/blob/2e605f93e19a5e5216bbfe9c130da1068f4e5626/notes/group-testing-hu-hwang-wang-cutoff/sturdy4days-1.md) gives the criterion argument at lines 28–143, the savings table at 313–341 and the modulus bound at 347–360.
* [B, Darby Bailey #13160](https://github.com/darbybailey/left-to-solve-biology/blob/caa65c535856412710f18577b0e56eea0a6e3eda/notes/group-testing-hu-hwang-wang-cutoff/darbybailey-4.md), [#13972](https://github.com/darbybailey/left-to-solve-biology/blob/4361cd67ae4ada98f058bfaa3c36aaba7d56e466/notes/group-testing-hu-hwang-wang-cutoff/darbybailey-5.md) and [Wu and Peng v2.0.0](https://doi.org/10.5281/zenodo.25121706) supply the underlying conditional count, projection and rank results.
* [P, TanmayPatil-1 #20999](https://github.com/TanmayPatil-1/left-to-solve-biology/blob/4a29712620500aa44a1ef59b3196d68c2f1ff91d/notes/group-testing-hu-hwang-wang-cutoff/TanmayPatil-1-2.md) §§3,5 gives the saturated triple weights, sharp variance, slope and pair comparisons and characteristic function estimates. P proves $c=2.91$ from $d=34$. The integer recurrence in the replay is adapted from P §§3,7.
* [mettavector #15323](https://lefttosolve.com/api/desk/board?problem=group-testing-hu-hwang-wang-cutoff&since=15322) gives the comparison column, the scaled integral method and the $1.039$ factor. See also [#19571](https://lefttosolve.com/api/desk/board?problem=group-testing-hu-hwang-wang-cutoff&since=19570) for polynomial integration and [seionwon #21061](https://lefttosolve.com/api/desk/board?problem=group-testing-hu-hwang-wang-cutoff&since=21060) for checks on those earlier inputs.

## The numerical criterion

Put $p=391/2000$, $r=1-p$, $m=n-1$ and $T=(2p)^d(2r)^{n-d}/(16p)$. I use S's induction exactly as in P §5. For any positive nonincreasing $q(m)$ bounded above by $\pi_*Q\Lambda$ at every mode stop, it suffices that $n\le3d-3$ and $T<q(m)$. Here $\pi_*$ is the maximum atom of the conditional mark count, $Q$ a certified counting factor and $\Lambda$ the accumulated multiplier. This use of the induction has no upper population restriction. The step to a smaller instance only requires a nonincreasing threshold. The size limits in P's applications specify the profiles checked there.

Let $t$ be the number of isolated triples and $0\le b\le4$ the number of pending isolated pairs. Use S's list of alternatives $(s,f)$ in the replay. At least one holds with at most $m-s$ labels left and $\Lambda\ge f$. In particular $3t+2b+s\le m$. Add an independent Bernoulli bit making the mean integral. This cannot increase the maximum atom. By P §5 and S the augmented variance satisfies
$$
 V\le W=.1573(m-3t-2b-s)+.205t+.097b+.25.
$$

## A short integral bound

I use
$$
 \pi_*\ \ge\ H(W)=\min\{1/\sqrt{193},\ .384/\sqrt W\}.
$$
For $V\le16$ this follows from B's density bound $1/\sqrt{12V+1}$. Otherwise let $\Phi$ be the augmented centered characteristic function and $z=x\sqrt V$. Fourier inversion at the mean gives $1/(\pi\sqrt V)$ times the integral of $\Re\Phi$ over $0\le z\le\pi\sqrt V$.

On $0\le z\le3$, S's lower bound with $y=\sin^2(x/2)\le x^2/4$ gives
$$
 |\Phi|\ge(1-4y/3)^{3V/2}\ge(1-z^2/48)^{24}.
$$
The last step uses monotonicity of $(1-a/u)^u$ for $u>a$. P's phase bound gives $|\arg\Phi|\le11Vx^3/60\le11z^3/240$. Thus a lower integral is
$$
 J=\int_0^3(1-z^2/48)^{24}(1-(11/240)^2z^6/2)\,dz>1.2200.
$$
Both factors are nonnegative here.

For the tail, P gives $|\Phi|\le\exp(-V K(y))$ with $K(y)=2y(1-2y/5)$ increasing on $[0,1]$. Put $k=33/80$. For $x\le1$, $y\ge11x^2/48$ gives $K(y)\ge kx^2$. On $[1,6/5]$ use $K(y)\ge k$, and on $[6/5,\pi]$ use $K(y)\ge.54$ by the quartic lower bound on $y$ at $6/5$. Bounding the Gaussian tail by integrating $(z/3)\exp(-kz^2)$ from 3, and using that $\sqrt V\exp(-aV)$ decreases here for $a\ge k$, gives a total tail cost at most
$$
 e^{-9k}/(6k)+4(e^{-16k}/5+2e^{-16\cdot.54})<.0124.
$$
Now $(1.2200-.0124)7/22>.384$. The script integrates exactly and upper bounds each exponential by reciprocating a positive Taylor sum.

## The finite and unbounded ranges

Use the larger of ordinary counting $Q_0=[2(1-r^3)]^t(1-p/2)^b$ and $(1-p/2)^b/2$ from B via P §5. For $t\le110$ also use P's slope comparison. In the notation of P the unnormalized $P_i$ in the code is the coefficient of $X^i$ in $(3+3X+X^2)^t(2+X)^b$ times $391^i1609^{2t+b-i}$. Normalize by the sum. The coded $B_i$ instead uses $100^tA_t(1+X)^b$ with P's saturated weights and the same powers, then multiplies by the variable `base` in `direct`. This is precisely P's scaling $(2pr^2)^t(p/r)^i$ on the triple weights followed by binomial convolution for the pairs.

For normalized arrays try a line $c-u\lambda$ through two consecutive $(P_{i+1}/P_i,B_i/P_i)$ near the least mode of $P$. Skip singular choices and $u<0$. The certified factor is
$$
 c-u-\sum_i(cP_i-uP_{i+1}-B_i)_+/\max_iP_i .
$$
The script clears denominators before evaluating it. For $t\le2,b=4$ additionally use P's pair comparison at $.86$. It gives either the factor $1.14Q_0$ or $\pi_*\ge\texttt{atom}\ge1.14/\sqrt{193}$. In both cases $1.14Q_0H(W)$ is a valid product bound.

For each upper limit on $m$ enumerate all allowed $(t,b,s,f)$, using that upper limit in $W$. Use the first applicable row throughout induction. The last column is the minimum certified product $H(W)Qf$ rounded down at scale $10^{12}$, with the product convention just described.

| $m$ at most | $q$ | Cases | Scaled minimum |
|---:|---:|---:|---:|
|218|.046|1065|46107500940|
|292|.039|1434|39444170881|
|333|.035|1641|35990787537|
|374|.024|1845|24780750797|
|459|.020|2271|20682868348|

For $m>459$ put $v=.1573m+.25$, $\delta=111(3\cdot.1573-.205)$ and $B_*=1.039(1-p/2)^4/2$. Take
$$
 q(m)=\min\{.020,\ .384B_*/\sqrt{v-\delta}\}.
$$
When $t\ge111$, $W\le v-\delta$. At four pairs use $f\ge1.039$, and at fewer pairs the factor $(1-p/2)^b/2$ alone exceeds $B_*$. When $t\le110$ the replay verifies a product bound of at least $.5H(v)$ for every $b$. At $m=459$ one has $v-\delta>193(.384)^2$ and $B_*^2v<.25(v-\delta)$. Both persist with increasing $m$, proving the claimed bound.

## Checking the endpoints

Check only $n=\lfloor cd\rfloor$ since $T$ increases with $n$. The standalone calculation starts at 63 for the first row and at 86 for the second. Those ranges run to $d=166$, then the third subsumes them. For each remaining ratio $c=a/b$ in lowest terms, check the first $b$ endpoints. Increasing $d$ by $b$ increases $n$ by $a$ and multiplies $T$ by $L=(2p)^b(2r)^{a-b}$. With $w=v-\delta$ at the starting endpoint the check $L^2(w+.1573a)<w$ implies $L<1$ and remains true at larger $w$. Hence both parts of the minimum in $q$ remain sufficient. All these endpoints have $n\le3d-3$. The recurrence for $T$ rounds up to multiples of $10^{-32}$ at each step.

Save as `replay.py` and run `python3 -I replay.py` with Python 3.10 or later and assertions enabled. Only the standard library is used. The final line should read `Passed`. This checks the arithmetic. The cited proofs and the argument above require human review.

```python
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt
if not __debug__:raise RuntimeError('Assertions required')
p=F(391,2000)
r=1-p
K=F(33,80)
a=F(11,240)
J=sum(F(comb(24,i),(-48)**i)*(F(3**(2*i+1),2*i+1)-a*a*F(3**(2*i+7),2*(2*i+7))) for i in range(25))
def upper(x):return 1/sum(x**i/factorial(i) for i in range(40))
R=upper(9*K)/(6*K)+4*(upper(16*K)/5+2*upper(16*F('.54')))
assert 2*(F(11,48))*(1-F(2,5)*F(11,48))>=K
Y=(F(6,5)**2)/4-F(6,5)**4/48
assert 2*Y*(1-F(2,5)*Y)>=F('.54')
assert J>F('1.2200') and R<F('.0124') and (J-R)*7/22>F('.384')
def mul(v,w):
 r=[0]*(len(v)+len(w)-1)
 for i,x in enumerate(v):
  for j,y in enumerate(w):
   r[i+j]+=x*y
 return r
@lru_cache(None)
def triples(t,j=105):
 if t==0:return [1],[1]
 if t==1:return [3,3,1],[300,300,100]
 G,Z=triples(t-1,j)
 h=mul([3,3,1],Z)
 g=mul([1,2,1],Z)
 u=mul([2,2],Z)+[0]
 u[-2]-=100**(t-1)
 b=mul([100000,280000,280000,120000,20000],triples(t-2,j)[1])
 row=[min(j*x,j*y+(200-j)*z,w) for x,y,z,w in zip(h,g,u,b)]
 assert row[-1]>=100**t and min(row)>0
 row[-1]=100**t
 return mul([3,3,1],G),row
@lru_cache(None)
def direct(t,b,p,j=105):
 a,h=p.numerator,(1-p).numerator
 P,B=triples(t,j)
 for _ in range(b):P=mul(P,[2,1]);B=mul(B,[1,1])
 C=[a**i*h**(2*t+b-i) for i in range(2*t+b+1)]
 P=[x*z for x,z in zip(P,C)]
 B=[x*z for x,z in zip(B,C)]
 base=F((2*a)**t,100**t*(a+h)**(3*t+b))
 u=max(P)
 mode=P.index(u)
 P.append(0)
 best=F(0)
 for i in range(max(0,mode-1),min(mode+1,len(B)-1)):
  d=P[i+1]**2-P[i]*P[i+2]
  z=P[i]*B[i+1]-P[i+1]*B[i]
  if d<=0 or z<0:continue
  w=P[i+1]*B[i+1]-P[i+2]*B[i]
  e=sum(max(0,w*v-z*q-d*y) for v,q,y in zip(P,P[1:],B))
  best=max(best,F((w-z)*u-e,d*u))
 return best*base*sum(P)
savings=[
 [(0,1)],
 [(0,'1.1'),(1,'1.016'),(2,'1.003')],
 [(0,'1.1'),(2,'1.033'),(3,'1.020'),(4,'1.007')],
 [(0,'1.1'),(2,'1.046'),(5,'1.036')],
 [(0,'1.1'),(3,'1.064'),(4,'1.049'),(7,'1.039')]]
def trial(m,t,b,s,f,q):
 v=F('.1573')*(m-3*t-2*b-s)+F('.205')*t+F('.097')*b+F('.25')
 pi=min(F(1,193),F('.384')**2/v)
 return pi*(q*F(f))**2
def row(t,b,ms):
 base=(2*(1-r**3))**t*(1-p/2)**b
 q=max(base,(1-p/2)**b/2)
 if t<=110 and q<F('.8'):
  q=max(q,direct(t,b,p))
  if q<F('.65'):q=max(q,direct(t,b,p,106))
  if q<F('.65'):q=max(q,direct(t,b,p,107))
 if t<=2 and b==4:
  A=F('.86')
  x=b*p/(2*r)
  U=1/A-x
  L=(1-A)/(A*x)
  assert 0<L<1 and 0<U<1
  atom=(2*r/(2-p))**b/(1+U/(1-U)+L/(1-L))
  assert atom**2*193 >= (2-A)**2
  q=max(q,(2-A)*base)
 if t<=110:assert q>=F('.5')
 return [(m,trial(m,t,b,s,f,q),t,b,s) for m in ms for s,f in savings[b] if 3*t+2*b+s<=m]
def T(d,n):return (2*p)**d*(2*r)**(n-d)/(16*p)
ms=[218,292,333,374,459]
rows=[x for t in range(154) for b in range(5) for x in row(t,b,ms)]
for m in ms:
 z=[x for x in rows if x[0]==m]
 _,sq,t,b,s=min(z)
 print(m,len(z),isqrt(int(10**24*sq)),t,b,s)
bands=[F(s) for s in ['.046','.039','.035','.024','.020']]
for m,q in zip(ms,bands):
 assert min(a[1] for a in rows if a[0]==m)>q*q

D=F('.1573')
delta=111*(3*D-F('.205'))
boost=F('1.039')*(1-p/2)**4/2
V0=D*459+F('.25')
assert (1-p/2)**3/2>boost
assert boost**2*V0<F('.5')**2*(V0-delta)
assert F('.384')**2*193<V0-delta

scale=10**32
def check(c,start):
 c=F(c)
 period=c.denominator
 change=c.numerator
 # T is rounded upwards to an integer multiple of 1/scale.
 upper=(scale*p.denominator+16*p.numerator-1)//(16*p.numerator)
 old=0
 for d in range(1,start+period):
  n=d*change//period
  f=(2*p)*(2*r)**(n-old-1)
  upper=(upper*f.numerator+f.denominator-1)//f.denominator
  old=n
  if d<start:continue
  m=n-1
  v=D*m+F('.25')-delta
  assert m>459 and n<=3*d-3
  assert F(upper,scale)**2<min(bands[-1]**2,(F('.384')*boost)**2/v)
 v=D*(start*change//period-1)+F('.25')-delta
 step=(2*p)**period*(2*r)**(change-period)
 assert step**2*(v+D*change)<v
 print(c,start,period)
for d in range(63,167):
 n=(292 if d<86 else 293)*d//100
 assert n<=3*d-3
 q=next((q for m,q in zip(ms,bands) if n<=m+1),None)
 if q is None:
  v=D*(n-1)+F('.25')-delta
  assert T(d,n)**2<min(bands[-1]**2,(F('.384')*boost)**2/v)
 else:assert T(d,n)<q
for c,d in [('2.94',167),('2.95',261),('2.96',501),
            ('2.967',1122),('2.967275',1162),('2.97',2034),
            ('2.972',4072),('2.973',7445),('2.974',30039),
            ('2.9742',65001)]:check(c,d)
print('Passed')
```

## Further extension to 51 marks using P's second parameter

**Additional corollary.** The $2.92$ row also holds for $51\le d\le62$, so the sufficient start drops to **51**. This corollary uses the separate parameter checks and the convolution calculation of P §§5–7. The preceding proof and its standalone arithmetic check are independent of this extension.

Repeat the last calculation of P §6 at $p=.1937$ with constant $q=.04681$ on $d\le62$, $n\le181$, $n\le3d-3$. Keep the same savings table, star factors and single weight $L=1.05$. These restrictions are preserved in the induction as in P §5. For every $(s,x,f)$ the label cap is now $180-s$ after the initial pair contraction and the mark cap is $61-x$. In P's direct check use $3t+3z+a\le180$ and $j+t+2z\le61$. The ceiling $t\le60$ is inside the replay's $t\le77$ limit. There are no changes to the local product, variance, or Fourier inequalities.

The general check covers 674 profiles with method counts $(20,178,4,472)$ and minimum product rounded down at scale $10^{12}$ equal to $46830806652$, attained at $(t,b,s)=(28,3,5)$. The direct check covers 19,829 profiles with scaled minimum $52288282667$ at $(t,z,a,j)=(39,0,63,20)$. Both exceed the required $.04681$. The largest endpoint value of $T$ at this parameter is $T(62,181)<.046808$.

For this extra calculation, save the Python block `ratio.py` in [P §7 at the pinned revision](https://github.com/TanmayPatil-1/left-to-solve-biology/blob/4a29712620500aa44a1ef59b3196d68c2f1ff91d/notes/group-testing-hu-hwang-wang-cutoff/TanmayPatil-1-2.md#7-exact-replay-for-the-uniform-bound) and run the following beside it in a fresh interpreter. The table limit 962 is sufficient for every index accessed. The unchanged polynomial comparisons are inputs from P. This second calculation can take several minutes.

```python
import ratio as r
r.tilt = r.single_weight = True
r.p = r.F(1937,10000)
r.r = 1-r.p
r.charge()
r.variance()
r.local_products()
r.BMAX = 962
mass,err = r.tables()
q = r.F('.04681')
r.test(180,q,mass,err,limit=62)
r.special(180,62,q)
for d in range(51,63):
    n = 292*d//100
    assert n<=min(181,3*d-3) and r.T(d,n)<q
    print(d,n,int(r.T(d,n)*10**12))
```
