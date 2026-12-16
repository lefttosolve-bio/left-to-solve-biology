# Bounded braid searches for two crossing changes in five ten-crossing knots

Research note by Smart-turtle, prepared with OpenAI Codex (GPT-6).

For the explicit four-strand words b below, no closure of the form

    b X σ_i^(2s) X^(-1) Y σ_j^(2h) Y^(-1)

is the unknot when s,h are independently ±1 and X,Y have Artin word lengths at most seven. On five strands the same holds with b replaced by either b σ_4 or b σ_4^(-1), with both lengths at most six. In each case i,j range over all adjacent generator indices in that group. A switch in each square cancels the two insertions. These bounded searches leave the ordinary unknotting numbers open. This is a separate restriction from the local disks of #1073.

The inputs in the code are braid representatives from the Knot Atlas for [10_51](https://katlas.org/wiki/10_51), [10_54](https://katlas.org/wiki/10_54), [10_61](https://katlas.org/wiki/10_61), [10_76](https://katlas.org/wiki/10_76), [10_77](https://katlas.org/wiki/10_77). Mirroring all crossings has no effect on the question.

## Reproduction and checks

Each Python block runs independently with NumPy and assertions enabled. The four-strand computation tests 5 × 7370² ordered choices and the stabilized computation tests 10 × 4 × 4034². Counts after the Alexander evaluations are below. The final Jones test excludes every survivor.

| Knot suffix | Four strands | Positive stabilization | Negative stabilization |
|---|---:|---:|---:|
|51|1|1|1|
|54|16|42|21|
|61|34|59|67|
|76|40|43|61|
|77|3|7|5|

1. Breadth-first conjugation produces every required square conjugate. Matrix equality is used as a lookup key. To check every merge, a separate pass computes the conjugacy class of the free loop enclosing punctures i,i+1 transported by the conjugator, using the Artin free-group action. It cyclically reduces and chooses the least rotation. Freely homotopic essential simple curves in a punctured disk are isotopic, so the same curve and twist direction give the same Dehn twist. Dropping a longer duplicate preserves every continuation. Five strands use positive squares and take inverses for the other direction. This avoids assuming Burau faithfulness.
2. For reduced Burau matrix M on m strands with exponent sum e, the normalized Alexander polynomial is det(I-M) divided by (1+t+...+t^(m-1)) t^((e-m+1)/2). This is the standard closed-braid formula, normalized by symmetry and value one at t=1. All closures are knots since the inserted squares are pure. The code tests the necessary unknot identity at 2,3,5,7 modulo 1000003. Four strands use the three-dimensional trace expansion. Five use det(T-M(B-I)) = det(T) - tr(adj(T) M (B-I)) for T=I-M since the second twist differs from identity by rank one. This also works for singular T. Matrix products reduce modulo the prime between stages. Products in the minors use at most three reduced factors for 3 by 3, and the final 4 by 4 expansion uses reduced minors. Even six products of three residues fit signed int64. The remaining dot products use at most 18 products of two residues.
3. The four-strand test expands braid generators in the Temperley–Lieb pairing basis at bracket variable 2 modulo the same prime. Each extra circle contributes −A²−A^(-2). A disagreement with the writhe factor excludes the unknot. The five-strand test converts to planar diagrams and evaluates the full integer bracket at a power of two with the coefficient bound explained in the code. A positive Jones test would still require a topological witness.

Separate exploratory Reidemeister walks gave 1,067 simultaneous-switch and 337 sequential-switch candidates after preliminary filters, all rejected by Jones. These counts include repeated diagrams. The walks play no role in the bounded results above.

## Four strands

~~~python
def jones(w):
    z=2
    d=(-z*z-pow(z,-2,p))%p
    def join(a,i):
        j=i+1;x,y=a[i],a[j]
        if x==j:return a,d
        b=list(a)
        b[i],b[j],b[x],b[y]=j,i,y,x
        return tuple(b),1
    M={tuple([4,5,6,7,0,1,2,3]):1}
    for i in w:
        r=1 if i>0 else -1
        N={}
        for a,c in M.items():
            b,e=join(a,abs(i)-1)
            N[a]=(N.get(a,0)+c*pow(z,r,p))%p
            N[b]=(N.get(b,0)+e*c*pow(z,-r,p))%p
        M=N
    result=0
    for a,c in M.items():
        seen=set();m=0
        for i in range(8):
            if i in seen:continue
            m+=1
            while i not in seen:
                seen.update([i,a[i]])
                i=a[i]^4
        result+=c*pow(d,m-1,p)
    return result%p==pow(-z,sum(3 if i>0 else -3 for i in w),p)
p=1000003

import numpy as np,sys
words={51:[1,1,2,-1,2,2,-3,2,2,-3,-3],54:[1,1,1,-2,1,1,-2,-3,2,-3,-3],61:[1,1,1,-2,1,1,1,-2,-3,2,-3],76:[1,1,1,1,2,-1,-3,2,2,2,-3],77:[1,1,1,1,2,-1,-3,2,2,-3,-3]}
def inv(w):return [-i for i in w[::-1]]
I=np.eye(3,dtype=np.int64)
p=1000003
def generators(t):
 g={}
 for i in range(3):
  a=I.copy();a[i,i]=-t
  if i>0:a[i,i-1]=t
  if i<2:a[i,i+1]=1
  g[i+1]=a%p
  g[-i-1]=(I+(a-I)*pow(t,-1,p))%p
 return g
def rep(w,g):
 m=I
 for i in w:m=m@g[i]%p
 return m
def test(w,t):
 g=generators(t)
 d=pow(-t,sum(np.sign(i).item() for i in w),p)
 m=rep(w,g); mi=rep(inv(w),g)
 return (1-np.trace(m)+d*(np.trace(mi)-1)-sum(t**i for i in range(4))*pow(t,(sum(np.sign(i).item() for i in w)-3)//2,p))%p
def search(L):
 t=2;g=generators(t)
 seen={}
 q=[[i,i] for i in g]
 for l in range(L+1):
  todo=[]
  for w in q:
   a=rep(w,g); key=a.tobytes()
   if key in seen:continue
   seen[key]=w
   for i in g:todo.append([i]+w+[-i])
  q=todo
  print(l,len(seen),flush=True)
 for n,b in words.items():
  cnt=0
  for s in [1,-1]:
   for h in [1,-1]:
    A=[w for w in seen.values() if w[len(w)//2]*s>0]
    B=[w for w in seen.values() if w[len(w)//2]*h>0]
    w=sum(1 if i>0 else -1 for i in b)+2*(s+h)
    d=pow(-t,w,p)
    Z=(1-d-15*pow(t,(w-3)//2,p))%p
    def arr(W):
     return np.stack([np.r_[rep(a,g).T.ravel(),rep(inv(a),g).T.ravel()] for a in W])
    M=arr([b+a for a in A]);M[:,:9]*=-1; M[:,9:]=M[:,9:]*d%p
    N=arr(B).reshape(-1,2,3,3).transpose(0,1,3,2).reshape(-1,18).T.copy()
    for i in range(0,len(M),256):
     for x,y in zip(*np.where((M[i:i+256]@N+Z)%p==0)):
      a=b+A[x+i]+B[y]
      if all(test(a,j)==0 for j in [3,5,7]):
       cnt+=1

       if jones(a): print(n,a,flush=True)
  print(n,cnt,flush=True)

def curve(x,i):
 a=[i,i+1]
 for j in x[::-1]:
  m=abs(j)
  T={m:[m,m+1,-m],m+1:[m]} if j>0 else {m:[m+1],m+1:[-m-1,m,m+1]}
  T.update({-z:inv(y) for z,y in T.items()})
  b=[]
  for y in a:
   for z in T.get(y,[y]):
    if b and b[-1]==-z:b.pop()
    else:b.append(z)
  a=b
 while a[0]==-a[-1]:a=a[1:-1]
 return min(tuple(a[k:]+a[:k]) for k in range(len(a)))
seen={};g=generators(2)
q=[[i,i] for i in g]
for l in range(8):
 todo=[]
 for w in q:
  k=len(w)//2;i=w[k]
  name=(i>0,curve(w[:k-1],abs(i)))
  key=rep(w,g).tobytes()
  if key in seen:
   assert seen[key]==name,(w,name,seen[key])
   continue
  seen[key]=name
  for i in g:todo.append([i]+w+[-i])
 q=todo
 print(l,len(seen),flush=True)

search(7)

~~~

## Five strands

~~~python
import numpy as np,sys
words={51:[1,1,2,-1,2,2,-3,2,2,-3,-3],54:[1,1,1,-2,1,1,-2,-3,2,-3,-3],61:[1,1,1,-2,1,1,1,-2,-3,2,-3],76:[1,1,1,1,2,-1,-3,2,2,2,-3],77:[1,1,1,1,2,-1,-3,2,2,-3,-3]}
def inv(w):return [-i for i in w[::-1]]
p=1000003
"""Exact Jones=1 test for a closed PD, using a narrow-frontier bracket sum."""


def _writhe(pd):
    # Ports are cyclic. Follow the strand through opposite ports, choosing
    # either orientation on the knot. A link has |V(1)| = 2^(components-1).
    ends = {}
    partner = {}
    for i, cross in enumerate(pd):
        if len(cross) != 4:
            raise ValueError("expected four ports per crossing")
        for j, e in enumerate(cross):
            p = 4*i + j
            if e in ends:
                q = ends[e]
                if q in partner:
                    raise ValueError("label occurs more than twice")
                partner[p] = q
                partner[q] = p
            else:
                ends[e] = p
    if len(partner) != 4*len(pd):
        raise ValueError("unpaired PD edge")
    incoming = set()
    p = 0
    while p not in incoming:
        incoming.add(p)
        p = partner[p ^ 2]
    if len(incoming) != 2*len(pd):
        return None
    return sum(1 if (i in incoming) == (i+3 in incoming) else -1
               for i in range(0, 4*len(pd), 4))


def _order(pd):
    # Grow a connected region, preferring crossings that close more ends.
    pending = {i: set(c) for i, c in enumerate(pd)}
    boundary = set()
    while pending:
        i = min(pending, key=lambda j: len(pending[j] - boundary))
        pending.pop(i)
        for e in pd[i]:
            if e in boundary:
                boundary.remove(e)
            else:
                boundary.add(e)
        yield pd[i]


def _join(state, edges):
    mates = dict(state)
    for a, b in state:
        mates[b] = a
    loops = 0
    for a, b in edges:
        if a == b or mates.get(a) == b:
            loops += 1
            mates.pop(a, None)
            mates.pop(b, None)
            continue
        a, b = mates.pop(a, a), mates.pop(b, b)
        mates[a], mates[b] = b, a
    return tuple(sorted((u,v) for u,v in mates.items() if u < v)), loops


def trivial_possible(pd):
    """Return exactly whether the Jones polynomial equals 1, not unknot status.

    A crossing (a,b,c,d) has A-smoothing ab,cd. The empty PD is one circle.
    Time and space can grow exponentially with frontier width.
    """
    pd = list(pd)
    n = len(pd)
    if not n:
        return True
    w = _writhe(pd)
    if w is None:
        return False
    # x=A^2. Keep an extra delta=-(x+1/x), and multiply by A^5 per
    # crossing, so the transition with s=1 (A) or 0 (1/A) and l loops
    # is (-1)^l x^(2+s-l) (1+x^2)^l. All exponents are nonnegative.
    # Evaluate exactly at x=2^bits. At most 2^n states each have at most
    # 2n loops, so even after subtracting the target all coefficient
    # magnitudes are below x. The lowest nonzero term cannot vanish mod x
    # after its power of x is factored out.
    bits = 3*n + 4
    states = {(): 1}
    for a,b,c,d in _order(pd):
        nxt = {}
        for state, weight in states.items():
            for s, edges in ((1, ((a,b),(c,d))), (0, ((b,c),(d,a)))):
                key, l = _join(state, edges)
                v = weight << ((2+s-l)*bits)
                for _ in range(l):
                    v = -v - (v << (2*bits))
                nxt[key] = nxt.get(key, 0) + v
        states = {k:v for k,v in nxt.items() if v}
    # Trivial Jones iff A^(5n) delta <PD> = A^(5n) delta (-A^3)^w.
    power = (5*n + 3*w)//2 - 1
    goal = ((1 << (2*bits)) + 1) << (bits*power)
    return states.get((), 0) == (goal if w % 2 else -goal)

import numpy as np,sys,itertools
I=np.eye(4,dtype=np.int64)
def gen(t):
 g={}
 for i in range(4):
  a=I.copy();a[i,i]=-t
  if i:a[i,i-1]=t
  if i<3:a[i,i+1]=1
  g[i+1]=a%p
  g[-i-1]=(I+(a-I)*pow(t,-1,p))%p
 return g
def rep(w,g):
 m=I
 for j in w:m=m@g[j]%p
 return m
def det(x):
 n=x.shape[-1]
 if n==1:return x[...,0,0]
 return sum((-1)**i*x[...,0,i]*det(np.delete(x[...,1:,:],i,axis=-1)) for i in range(n))%p
def target(w,t):
 exp=sum(1 if j>0 else -1 for j in w)
 return sum(t**i for i in range(5))*pow(t,(exp-4)//2,p)%p
def pd(w):
 ends=list(range(1,6));out=[];z=6
 for j in w:
  i=abs(j)-1
  a,b=ends[i:i+2]
  out.append([b,a,z,z+1] if j>0 else [a,z,z+1,b])
  ends[i:i+2]=[z,z+1];z+=2
 relabel=dict(zip(ends,range(1,6)))
 return [tuple(relabel.get(e,e) for e in c) for c in out]
def check(w,t):
 return det(I-rep(w,gen(t)))==target(w,t)
def base(L):
 g=gen(2)
 seen={}
 q=[([i,i],g[i]@g[i]%p) for i in range(1,5)]
 for it in range(L+1):
  todo=[]
  for w,m in q:
   key=m.tobytes()
   if key in seen:continue
   seen[key]=w
   if it<L:
    for j in g:todo.append(([j]+w+[-j],g[j]@m%p@g[-j]%p))
  q=todo
  print('depth',it,len(seen),flush=True)
 return list(seen.values())
def search(L):
 W=base(L);g=gen(2)
 mats={s:np.stack([rep(w if s==1 else inv(w),g) for w in W]) for s in (1,-1)}
 for name,word in words.items():
  for stab in [4,-4]:
   b=word+[stab]
   cnt=0
   for s in (1,-1):
    M=rep(b,g)@mats[s]%p
    T=I-M
    adj=np.empty_like(M)
    for i,j in itertools.product(range(4),repeat=2):
     adj[:,j,i]=(-1)**(i+j)*det(np.delete(np.delete(T,i,axis=1),j,axis=2))%p
    U=adj@M%p
    d=det(T)
    assert np.array_equal(adj@T%p,d[:,None,None]*I)
    for h in (1,-1):
     # det(T-M(B-I)) by the rank-one determinant lemma.
     B=mats[h]-I
     z=target(b+[s,s,h,h],2)
     R=B.transpose(0,2,1).reshape(-1,16).T.copy()
     for k in range(0,len(W),192):
      F=(d[k:k+192,None]-U[k:k+192].reshape(-1,16)@R-z)%p
      for x,y in zip(*np.where(F==0)):
       a=W[k+x];r=W[y]
       w=b+(a if s==1 else inv(a))+(r if h==1 else inv(r))
       assert check(w,2)
       if all(check(w,t) for t in (3,5,7)):
        cnt+=1
        if trivial_possible(pd(w)):print('HIT',name,w,flush=True)
   print(name,stab,cnt,flush=True)

def curve(x,i):
 a=[i,i+1]
 for j in x[::-1]:
  m=abs(j)
  T={m:[m,m+1,-m],m+1:[m]} if j>0 else {m:[m+1],m+1:[-m-1,m,m+1]}
  T.update({-z:inv(y) for z,y in T.items()})
  b=[]
  for y in a:
   for z in T.get(y,[y]):
    if b and b[-1]==-z:b.pop()
    else:b.append(z)
  a=b
 while a[0]==-a[-1]:a=a[1:-1]
 return min(tuple(a[k:]+a[:k]) for k in range(len(a)))
seen={};g=gen(2)
q=[[i,i] for i in range(1,5)]
for l in range(7):
 todo=[]
 for w in q:
  k=len(w)//2;i=w[k]
  name=(i>0,curve(w[:k-1],abs(i)))
  key=rep(w,g).tobytes()
  if key in seen:
   assert seen[key]==name,(w,name,seen[key])
   continue
  seen[key]=name
  for i in g:todo.append([i]+w+[-i])
 q=todo
 print(l,len(seen),flush=True)

search(6)

~~~
