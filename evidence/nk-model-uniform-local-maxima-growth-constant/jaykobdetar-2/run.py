"""Exact certificate for the uniform K=2 adjacent NK growth constant."""
import json
from fractions import Fraction as F
from math import comb, factorial, lcm
from collections import defaultdict
from functools import lru_cache
def nonzero(p):
    return {ij:a for ij,a in p.items() if a}

def plus(p,q,sgn=1):
    out=defaultdict(F,p)
    for ij,a in q.items(): out[ij]+=sgn*a
    return nonzero(out)

@lru_cache(None)
def pow_sub(c,n):
    return tuple(comb(n,k)*c**(n-k)*(-1)**k for k in range(n+1))

def shift_input(p):
    # Given p(x+y,y), convert to p(y+z,z) as polynomial y^i z^j.
    out=defaultdict(F)
    for (i,j),a in p.items():
        for k in range(i+1):out[k,j+i-k]+=a*comb(i,k)
    return nonzero(out)

def kernel(last):
    # 6 * K_last(t,z); last=1 or 2.
    out=defaultdict(int)
    for c,f in zip(range(last+1),[1,-3,3]):
        for r in range(4):
            for k in range(4-r):
                out[k,r]+=f*comb(3,r)*comb(3-r,k)*(-c)**(3-r-k)
    return [(k,r,w) for (k,r),w in out.items() if w]

def integrate(p,last,partial=False):
    out=defaultdict(F)
    for (i,j),a in p.items():
        for k,r,w in kernel(last):
            deg=j+r+1
            z=a*F(w,6*deg)
            if partial:
                for l,w2 in enumerate(pow_sub(1,deg)):
                    out[k,i+l]+=z*w2
            else:out[k,i]+=z
    return nonzero(out)

def end_correction(p,c):
    out=defaultdict(F)
    sgn=-1 if c==1 else 1
    for (i,j),a in p.items():
        z=a*F(3*sgn,(j+1)*(j+2)*(j+3)*(j+4))
        for k,w in enumerate(pow_sub(c,j+4)):
            out[k,i]+=z*w
    return nonzero(out)

def T(p,q):
    p=shift_input(p)
    q=shift_input(q)
    b=plus(p,q)
    below_b=integrate(q,1,True)
    g0=plus(plus(integrate(b,1),end_correction(p,1)),below_b,-1)
    g1=plus(plus(integrate(b,2),end_correction(b,2)),below_b,-1)
    return g0,plus(g1,g0,-1)

def eval_(p,t,y):
    return sum(a*t**i*y**j for (i,j),a in p.items())

def require(test, label):
    if not test:
        raise ArithmeticError(label)

def as_int(p):
    den=lcm(*(a.denominator for a in p.values()))
    return {ij:a.numerator*(den//a.denominator) for ij,a in p.items()}

def square_map(p,upper):
    """On lower triangle y=t*u; on upper t=2-s and y=1-s*u."""
    if not upper:
        return {(i+j,j):a for (i,j),a in p.items()}
    out=defaultdict(int)
    for (i,j),a in p.items():
        for k,b in enumerate(pow_sub(2,i)):
            z=a*b
            for l,c in enumerate(pow_sub(1,j)):
                out[k+l,l]+=z*c
    return nonzero(out)

def bernstein_positive(p):
    n=max(i for i,j in p)
    m=max(j for i,j in p)
    def weights(n):
        f=[factorial(i) for i in range(n+1)]
        return [[f[k]//f[k-j]*f[n-j] for j in range(k+1)] for k in range(n+1)]
    A=weights(n)
    B=weights(m)
    # Multiply each tensor Bernstein coefficient by n! m! for integer arithmetic.
    temp=[[sum(p.get((j,y),0)*v for j,v in enumerate(row)) for y in range(m+1)] for row in A]
    return all(sum(row[j]*v for j,v in enumerate(col))>0 for row in temp for col in B)

def positive(p,q):
    for upper in (False,True):
        expr=plus(p,q) if upper else p
        require(bernstein_positive(square_map(as_int(expr),upper)),f'nonpositive coefficient upper={upper}')

def sub_scaled(p,r,c):
    return plus({ij:c*a for ij,a in p.items()},r,-1)

def ref_integral(p,q,x,y):
    """Independent direct pointwise integration of the two piecewise polynomials."""
    t=x+y
    knots=sorted({F(0),F(1)} | {z for z in [1-y,1-t,2-t] if 0<z<1})
    hv=[]
    for g in (p,plus(p,q)):
        h=defaultdict(F)
        for (i,j),a in g.items():
            for k in range(i+1):
                h[j+k]+=a*comb(i,k)*y**(i-k)
        hv.append(nonzero(h))
    out=F(0)
    for l,u in zip(knots,knots[1:]):
        m=(l+u)/2
        h=hv[int(y+m>=1)]
        integ=[(u**(k+1)-l**(k+1))/(k+1) for k in range(max(h)+4)]
        for i,c in enumerate([1,-3,3]):
            if t+m<=i:
                continue
            for k in range(4):
                d=F(c*comb(3,k),6)*(t-i)**(3-k)
                out+=sum(a*d*integ[j+k] for j,a in h.items())
    return out

def ref_eval(p,q,x,y):
    t=x+y
    h=plus(p,q) if t>=1 else p
    return sum(a*t**i*y**j for (i,j),a in h.items())

def audit_T(p,q,r,s):
    for x,y in [(0,0),(1,1),(F(1,2),F(1,2)),(F(1,5),F(2,7)),
                (F(3,4),F(4,5)),(F(9,11),F(2,7)),(F(5,8),F(3,8))]:
        x,y=F(x),F(y)
        require(ref_integral(p,q,x,y)==ref_eval(r,s,x,y),'independent kernel integration')

def run(lo=F(6224356,10**7),hi=F(6224365,10**7)):
    p,q={(0,0):F(1)},{}
    for i in range(15):
        r,s=T(p,q)
        if i==0:
            audit_T(p,q,r,s)
            require(ref_eval(r,s,0,0)==F(1,24) and ref_eval(r,s,1,1)==F(23,24),"endpoint controls")
        p,q=r,s
    r,s=T(p,q)
    audit_T(p,q,r,s)
    require(hi-lo<=F(1,10**6),'claim width')
    positive(p,q)
    positive(sub_scaled(p,r,hi),sub_scaled(q,s,hi))
    positive(sub_scaled(r,p,1/lo),sub_scaled(s,q,1/lo))
    print(json.dumps({'interval':[str(lo),str(hi)]}))

if __name__=='__main__':
    run()
