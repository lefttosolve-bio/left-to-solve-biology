"""Independent exact full-state replay. Oldest digit is least significant."""
import json
import numpy as np

def check(p=344600):
    n=4096
    s=n//4
    scale=10**6
    ids=np.arange(n)
    front=ids%4
    back=ids//s
    five=np.abs(front-(ids//256)%4)==1
    six=(np.abs(front-back)==1)|(np.abs((ids//4)%4-back)==1)
    v=np.zeros((n,n),dtype=np.int32)
    for iteration in range(1,61):
        # Swapping left and right preserves every action. Derive either
        # one-sided marginal from the same table after checking this symmetry.
        if not np.array_equal(v,v.T):raise AssertionError('swap symmetry')
        one=v.reshape(4,s,n).sum(0,dtype=np.int64)
        paired=one.reshape(s,4,s).sum(1)//16+scale-2*p
        one=one//4-p
        reset=v.sum(0,dtype=np.int64)//n+scale-6*p
        keep=np.array([v[d::4].sum(0,dtype=np.int64)//s+scale-5*p for d in range(4)])
        # For option (2,6), keep site one and expose five new sites.
        # After their identities are known, take at most one extra short arc.
        gains={}
        for length in (2,3,4):
            count=4**length
            gains[length]=v.reshape(count,n//count,n).sum(0,dtype=np.int64)//count+scale-length*p
        recover=np.zeros((4,n),dtype=np.int64)
        for start in range(0,n,64):
            a=ids[start:start+64]
            post=v[a].astype(np.int64)
            for length,gain in gains.items():
                allowed=np.abs(front[a]-((a//(4**(length-1)))%4))==1
                np.maximum(post,gain[a//(4**length)],where=allowed[:,None],out=post)
            for d in range(4):
                recover[d]+=post[a%4==d].sum(0,dtype=np.int64)
        recover=recover//s+scale-5*p
        second_last=np.abs((ids//4)%4-back)==1
        nxt=np.empty_like(v)
        minimum=2**31
        for start in range(0,n,64):
            a=ids[start:start+64]
            tmp=np.maximum(one[a//4],one[:,a].T[:,ids//4])
            match=np.abs(front[a,None]-front)==1
            np.maximum(tmp,paired[a[:,None]//4,ids//4],where=match,out=tmp)
            np.maximum(tmp,reset,where=six[a,None],out=tmp)
            np.maximum(tmp,reset[a,None],where=six,out=tmp)
            np.maximum(tmp,keep[back[a]],where=five[a,None],out=tmp)
            np.maximum(tmp,keep[back[:,None],a].T,where=five,out=tmp)
            np.maximum(tmp,recover[front[a]],where=second_last[a,None],out=tmp)
            np.maximum(tmp,recover[front[:,None],a].T,where=second_last,out=tmp)
            if np.abs(tmp).max()>2*iteration*scale:raise AssertionError('overflow')
            minimum=min(minimum,int((tmp-v[a]).min()))
            nxt[a]=tmp
        if minimum>=0:
            if not np.array_equal(nxt,nxt[::-1,::-1]):raise AssertionError('alphabet reflection')
            return dict(states=n*n,numerator=p,scale=scale,iteration=iteration,minimum_slack=minimum)
        v=nxt
    raise ValueError('unclosed')

"""Exact finite certificate for a weighted count of canonical noncrossing matchings."""
from fractions import Fraction as Q
from itertools import product

def transfer(r,z,x):
    w=[r,1,1,r]
    gap=[z*sum(w[k] for k in range(4) if all(abs(j-k)!=1 for j in range(4) if m>>j&1))/4 for m in range(16)]
    h=[1/(1-a) for a in gap]
    u=sum(w)/4
    transitions=[[] for _ in range(16)]
    for i,j in product(range(4),repeat=2):
        if abs(i-j)!=1:continue
        for suffix in range(16):
            m=suffix|(1<<j)
            # Read opening-gap dots from nearest to farthest from the opener.
            nonpeak=1+gap[m]*(1+gap[m]*(1+gap[m]*h[m|(1<<i)]))
            peak=0
            for a,b,c in product(range(4),repeat=3):
                m1=m|(1<<c);m2=m1|(1<<b);m3=m2|(1<<a)
                g=1+gap[m1]*(1+gap[m2]*(1+gap[m3]*h[m3|(1<<i)]))
                peak+=z**3*w[a]*w[b]*w[c]*g/64
            factor=z*z*w[i]*w[j]*h[1<<i]*(x*nonpeak+peak)/16
            transitions[m|(1<<i)].append((suffix,factor))
    return transitions

def forest_sum(transitions,t):
    f=[1]
    for mask,choices in enumerate(transitions[1:],1):
        diagonal=sum(c for s,c in choices if s==mask)*t
        if diagonal>=1:return None
        numerator=sum(c*f[s] for s,c in choices if s!=mask)*t
        f.append(numerator/(1-diagonal))
    return sum(f[1:])


settings={'r': '61033/20000', 'z': '53857/625000', 'x': '750679/10000000', 't': '1036423/10000', 'q': '1466/3593'}

if __name__=='__main__':
    cert=check()
    r,z,x,t,q=(Q(settings[k]) for k in ('r','z','x','t','q'))
    v=forest_sum(transfer(r,z,x),t)
    if not (r>1 and 0<z*(r+1)/2<1 and t>1 and v is not None and 0<v<x and
            t**(2*q.numerator)*(z*z*r)**q.denominator>1):
        raise ValueError('forest certificate')
    print(json.dumps({'interval':[str(Q(cert['numerator'],cert['scale'])),str(q)]}))
