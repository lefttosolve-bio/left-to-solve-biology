"""Forward sampling with w=10, k=11. See the accompanying transition proof."""
from fractions import Fraction
import json

def require(condition,witness):
    if not condition: raise ValueError(witness)

def weight(q,d):
    if q==3:
        return {3:1,5:-1,7:-1,9:-21,11:1,13:1,15:-1}.get(d,0)
    b=21-d
    if d==q or (d>10 and 2*q<b<3*q) or (q+d>10 and 3*q<b<4*q):
        return -1
    return 21

def key(a):
    return (len(a),a)

def choose(u):
    low=min(u)
    starts=[i for i,c in enumerate(u) if c==low]
    words=[u[x:y] for x,y in zip(starts,starts[1:]+[20])]
    A=max(words,key=key)
    m=len(A)
    options=[]
    for i,a in enumerate(words):
        if a!=A:continue
        b=''
        for j in range(i-1,-1,-1):
            if words[j]==A or len(b)+len(words[j])>(3 if m==2 else m):break
            b+=words[j]
        rank=key(b) if m!=2 else (3 if len(b)==3 and b[-1]!=low else 2*len(b))
        options.append((rank,starts[i],len(b)))
    top=max(r for r,x,L in options)
    J=[(x,m+L) for r,x,L in options if r==top]
    x,q=J[0]
    best=h=0
    prev=x
    for y,_ in J[1:]:
        h+=weight(q,y-prev)
        prev=y
        if h>best:best,x=h,y
    delta=0
    if x>=10:
        largest=''
        for j,c in zip(starts,words):
            z=10-x+j
            if j<x and 0<=z<len(c) and key(c)>key(largest):
                delta,largest=z,c
    return x%10+delta

def f(window):
    require(len(window)==20 and set(window)<=set("ACGT"),"expected 20 DNA letters")
    return choose(window)

def gaps(q,D):
    W=[weight(q,d) for d in D]
    k=len(D)
    keep=[]
    for i in range(k):
        if sum(W)>0:
            ok=all(sum((W+W)[i+k-j:i+k])>0 for j in range(1,k))
        else:
            ok=all(sum((W+W)[i:i+j])<=0 for j in range(1,k))
        if ok:keep.append(sum(D[:i]))
    require(keep,D)
    return sum((b-a+9)//10 for a,b in zip(keep,keep[1:]+[keep[0]+21]))

def lists(q,left):
    if not left:yield ()
    for d in range(q,left+1):
        if q==3 and d%2==0 or q==4 and d==5:continue
        for tail in lists(q,left-d):yield (d,)+tail

def spacing_checks():
    count=0
    for q in range(3,8):
        for D in lists(q,21):
            if len(D)<3:continue
            require(gaps(q,D)==(7 if D==(3,)*7 else 3),(q,D))
            count+=1
    require(count==154,count)
    print("ordered spacing lists",count,flush=True)

def binary_checks():
    a=[0]*22
    def gen(i,p):
        if i>21:
            if 21%p:return 0
            s=''.join(map(str,a[1:]))*2
            V=[choose(s[j:j+20]) for j in range(p)]
            D=[1+y-x for x,y in zip(V,V[1:]+V[:1])]
            require(min(V)>=0 and max(V)<10 and min(D)>=0 and
                    sum(d>0 for d in D)==(p+9)//10,(s,V))
            return 1
        a[i]=a[i-p]
        count=gen(i+1,p)
        if a[i-p]==0:
            a[i]=1
            count+=gen(i+1,i)
        return count
    total=gen(1,1)
    require(total==99880,total)
    print("binary classes",total,flush=True)

if __name__=="__main__":
    spacing_checks()
    binary_checks()
    primitive={}
    for p in (1,3,7,21):
        primitive[p]=4**p-sum(t for j,t in primitive.items() if p%j==0)
        require(primitive[p]%p==0,p)
    target=sum((t//p)*((p+9)//10) for p,t in primitive.items())
    print('DNA',target,4**21)
    endpoint=str(Fraction(target,4**21))
    print(json.dumps({"interval":[endpoint,endpoint]}))
