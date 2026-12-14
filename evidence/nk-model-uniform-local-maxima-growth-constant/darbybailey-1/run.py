"""Exact bivariate collocation certificate for the adjacent uniform K=2 NK model."""
import json
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, lcm


def indices(d):
    return [(i,j) for i in range(d+1) for j in range(d+1-i)]

@lru_cache(None)
def falling_coeff(n):
    coeff=[1]
    for i in range(n):
        coeff=[-i*coeff[0]]+[a-i*b for a,b in zip(coeff,coeff[1:])]+[coeff[-1]]
    return coeff

def interpolate(values,d):
    """Return integer monomial coefficients of d! times the grid interpolant."""
    f=dict(zip(indices(d),values,strict=True))
    basis={}
    for i in range(d+1):
        g=f.copy()
        for j in range(d+1-i):
            basis[i,j]=g[0,0]
            g={p:g[p[0],p[1]+1]-v for p,v in g.items() if sum(p)<d-i-j}
        f={p:f[p[0]+1,p[1]]-v for p,v in f.items() if sum(p)<d-i}
    mon={p:0 for p in indices(d)}
    fact=factorial(d)
    for (a,b),v in basis.items():
        v*=fact//(factorial(a)*factorial(b))
        for i,u in enumerate(falling_coeff(a)):
            for j,w in enumerate(falling_coeff(b)):
                mon[i,j]+=v*u*w*d**(i+j)
    return mon

def bernstein(mon,d):
    """Integer Bernstein coefficients times d!, on the unit simplex."""
    nums=[]
    fact=factorial(d)
    for i,j in indices(d):
        nums.append(sum(c*comb(i,a)*factorial(a)*comb(j,b)*factorial(b)*factorial(d-a-b)
                        for (a,b),c in mon.items() if a<=i and b<=j))
    return nums

def integ(h,d,g):
    """Return integer grid Th. Denominator is 6*g**(d+4)*lcm(1..d+4)."""
    den=lcm(*range(1,d+5))
    polys=[]
    for b in range(g+1):
        pair=[]
        for side in range(2):
            first=g-b if side else b
            coeff=[0]*(d+1)
            for (i,j),c in h[side].items():coeff[j]+=c*first**i*g**(d-i-j)
            pair.append(coeff)
        polys.append(pair)
    @lru_cache(None)
    def moments(b,side,lo,hi):
        coeff=polys[b][side]
        return [sum(c*(hi**(j+k+1)-lo**(j+k+1))*(den//(j+k+1)) for j,c in enumerate(coeff)) for k in range(4)]
    def cell(a,b):
        val=0
        for side in range(2):
            sign=1 if not side else -1
            M=a+b+side*g
            # For the upper triangle use w=g-gz; the other coordinate is g-b.
            maxw=g-b if not side else b
            for t,weight in enumerate((1,-3,3)):
                s=M-t*g
                lo=max(0,-s) if sign==1 else 0
                hi=maxw if sign==1 else min(maxw,s)
                if hi<=lo:continue
                ms=moments(b,side,lo,hi)
                val+=weight*sum(comb(3,k)*s**(3-k)*sign**k*ms[k] for k in range(4))
        return val
    lower=[cell(a,b) for a,b in indices(g)]
    upper=[cell(g-a,g-b) for a,b in indices(g)]
    return [lower,upper],6*g**(d+4)*den

def candidate(d,iters):
    grid=[[10**40]*len(indices(d)) for _ in range(2)]
    for _ in range(iters):
        h=[interpolate(v,d) for v in grid]
        image,_=integ(h,d,d)
        norm=image[1][0]
        grid=[[x*10**40//norm for x in side] for side in image]
    h=[interpolate(v,d) for v in grid]
    return h

def certify(h,d):
    degree=d+4
    image,den=integ(h,d,degree)
    lo=None;hi=None
    for side in range(2):
        imon=interpolate(image[side],degree)
        bs=bernstein(imon,degree)
        hs=bernstein(h[side],degree)
        if min(hs)<=0:raise ValueError('positive h failed')
        for b,a in zip(bs,hs):
            r=Fraction(b,a*den*factorial(degree))
            lo=r if lo is None or r<lo else lo
            hi=r if hi is None or r>hi else hi
    return lo,hi

def outward(lo,hi,scale):
    return [Fraction((lo.numerator*scale)//lo.denominator,scale),
            Fraction(-((-hi.numerator*scale)//hi.denominator),scale)]

def main():
    degree=24
    h=candidate(degree,45)
    bounds=outward(*certify(h,degree),10**21)
    expected=[Fraction(622436055683209265924,10**21),Fraction(622436055683209265926,10**21)]
    if bounds!=expected:raise ArithmeticError("enclosure differs")
    print(json.dumps({"interval":[str(v) for v in bounds]}))
if __name__=="__main__":main()
