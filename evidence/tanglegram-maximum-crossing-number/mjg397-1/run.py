from functools import lru_cache
@lru_cache(None)
def trees(n):
 if n==1:return ('x',)
 return tuple((a,b) for k in range(1,n//2+1) for i,a in enumerate(trees(k)) for j,b in enumerate(trees(n-k)) if k!=n-k or i<=j)
@lru_cache(None)
def size(t): return 1 if t=='x' else size(t[0])+size(t[1])
def show(t): return 'x' if t=='x' else '('+show(t[0])+','+show(t[1])+')'
@lru_cache(None)
def dp(t,p):
 if t=='x':return {(1,0,0):0,(0,1,0):0,(0,0,1):0,(0,0,0):0}
 a,b=t; al,bl=size(a),size(b); ans={}
 for (r,s,v),x0 in dp(a,p).items():
  u=al-r-s-v
  for (R,S,V),y0 in dp(b,p).items():
   U=bl-R-S-V
   if p==0: x,y,z=abs((r+s)*(V+U)-(R+S)*(v+u)),abs(r*S-R*s),abs(v*U-V*u)
   else: x,y,z=abs(r*(S+V+U)-R*(s+v+u)),abs(s*(V+U)-S*(v+u)),abs(v*U-V*u)
   q=(r+R,s+S,v+V)
   w=x0+y0+max(2*x,2*y,2*z,x+y+z)
   if w<ans.get(q,999):ans[q]=w
 return ans
def odd(a,b):return (a%2)*(b%2)
@lru_cache(None)
def patterns(t):
 a,b=t;x,y=size(a),size(b);o=odd(x,y);out=[]
 if a!='x' and b!='x':
  r,s,u,v=(*map(size,a),*map(size,b))
  out.append((0,(r,s,u),2*(6-o-odd(r,s)-odd(u,v))))
 for a,b in (t,t[::-1]):
  if b=='x':continue
  for c,d in (b,b[::-1]):
   if d=='x':continue
   r,s,u,v=size(a),size(c),size(d[0]),size(d[1])
   out.append((1,(r,s,u),2*(6-o-odd(s,u+v)-odd(u,v))))
 return out
def score(a,b):return max((dp(a,p)[q]+c for p,q,c in patterns(b)),default=0)

from functools import cache
from itertools import product
from ast import literal_eval

@cache
def size(t): return 1 if t=='x' else sum(map(size,t))
@cache
def prefixes(t,k):
 if k==0:return (size(t),)
 if t=='x':return ()
 return tuple((a,b) for i in range(k) for a in prefixes(t[0],i) for b in prefixes(t[1],k-1-i))
def flatten(p):
 if isinstance(p,int):return [p]
 return flatten(p[0])+flatten(p[1])
def splits(p,off=0):
 if isinstance(p,int):return [],off+1
 a,m=splits(p[0],off);b,e=splits(p[1],m)
 return a+b+[(off,m,e)],e
# exact average times 2^(k-1); cap each color at its final multiplicity
@cache
def bound(t,p):
 caps=tuple(flatten(p)); nodes,k=splits(p); h=len(nodes); signs=list(product((-1,1),repeat=h-1))
 @cache
 def weight(a,b):
  x=[]
  for l,m,r in nodes:
   x.append(sum(a[l:m])*sum(b[m:r])-sum(b[l:m])*sum(a[m:r]))
  return sum(abs(x[0]+sum(s*v for s,v in zip(sig,x[1:]))) for sig in signs)
 @cache
 def dp(t):
  if t=='x':return {tuple(int(i==j) for i in range(k)):0 for j in range(k)}
  ans={}
  for a,u in dp(t[0]).items():
   for b,v in dp(t[1]).items():
    c=tuple(x+y for x,y in zip(a,b))
    if any(x>y for x,y in zip(c,caps)):continue
    w=u+v+weight(a,b)
    if w<ans.get(c,10**9):ans[c]=w
  return ans
 odd=sum((sum(caps[l:m])%2)*(sum(caps[m:r])%2) for l,m,r in nodes)
 d=len(signs);return dp(t)[caps]+d*(6-odd),d

import json

def orders(t, labels):
    if t == 'x': return [tuple(labels)]
    m=size(t[0]); a=orders(t[0],labels[:m]); b=orders(t[1],labels[m:])
    return [p for x in a for y in b for p in (x+y,y+x)]

def inversion_mask(order):
    rank={x:i for i,x in enumerate(order)}
    return sum(1<<k for k,(i,j) in enumerate((i,j) for i in range(12) for j in range(i+1,12)) if rank[i]>rank[j])

def main():
    T=trees(12); assert len(T)==451 and len(set(T))==451
    survivors=[]; count=0
    for i,a in enumerate(T):
        for b in T[i:]:
            count+=1
            if max(score(a,b),score(b,a))<=32: survivors.append((a,b))
    assert count==101926 and len(survivors)==3
    print('three-column survivors',len(survivors),flush=True)
    for a,b in survivors:
        passed=False
        for h in (4,5):
            vals=[(bound(t,p),p) for t,s in ((a,b),(b,a)) for p in sorted(set(prefixes(s,h)),key=repr)]
            (v,d),p=max(vals,key=lambda v:v[0]); print('prefix',h,'bound',v,d,'pattern',p,flush=True)
            if v>16*d:
                passed=True;break
        assert passed,(a,b)
    a=literal_eval('(((x,(x,x)),(x,(x,x))),(((x,x),x),(x,(x,x))))'.replace('x',"'x'"))
    b=literal_eval('(((x,x),(x,x)),(((x,x),(x,x)),((x,x),(x,x))))'.replace('x',"'x'"))
    p=(1,6,4,10,2,11,3,8,9,0,7,5)
    assert sorted(p)==list(range(12))
    A=list(map(inversion_mask,orders(a,tuple(range(12))))); B=list(map(inversion_mask,orders(b,p)))
    assert len(A)==len(B)==2048 and len(set(A))==len(set(B))==2048
    m=min((x^y).bit_count() for x in A for y in B)
    assert m==24
    print('witness',m,len(A)*len(B),flush=True)
    print(json.dumps({'interval':['24','24']}))
if __name__=='__main__':main()
