"""Uniform adjacent NK, K=2. Integer triangular polynomial transfer."""
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from math import comb, factorial, lcm
import json


@cache
def alternating(n):
    return [(-1)**k * comb(n, k) for k in range(n+1)]


def local(side, other, upper, den):
    # Local coordinates X,Y, z on this side, 1-z on the other side.
    # First integrate z^k h(Y,z) on 0..1-Y and on its complement.
    moments = [defaultdict(int) for _ in range(4)]
    for k, row in enumerate(moments):
        for (i,j), c in side.items():
            n = j+k+1
            v = c * (den//n)
            for a, w in enumerate(alternating(n)):
                row[i+a] += v*w
        for (i,j), c in other.items():
            for b, t in enumerate(alternating(k)):
                n = j+b+1
                v = c*t*(den//n)
                for a,w in enumerate(alternating(i)):
                    row[n+a] += v*w

    # Full cubic continuation, in powers of X+Y and z.
    result = defaultdict(int)
    sign, offset = (-1,3) if upper else (1,0)
    for k,row in enumerate(moments):
        for b in range(4-k):
            t = 3-k-b
            v = (comb(3,k)*comb(3-k,b)*sign**(k+b)
                 * (offset**t-3*(offset-1)**t))
            for a in range(b+1):
                w = v*comb(b,a)
                for e,u in row.items():
                    result[a,e+b-a] += w*u

    # Restore the missing truncated cubic on 0..1-X-Y.
    # First collect powers Y^i*(X+Y)^b, then split (X+Y)^b.
    tmp = defaultdict(int)
    for (i,j), c in side.items():
        v = (3 if upper else -3)*c*(den//(4*comb(j+4,4)))
        for b,w in enumerate(alternating(j+4)):
            tmp[i,b] += v*w
    for (i,b), u in tmp.items():
        for a in range(b+1):
            result[a,i+b-a] += u*comb(b,a)
    return dict(result)


def transfer(h,d):
    den = lcm(*range(1,d+5), *(4*comb(j+4,4) for j in range(d+1)))
    return [local(h[s],h[1-s],s,den) for s in range(2)], 6*den


@cache
def falling(n):
    if n == 0:
        return [1]
    a = falling(n-1)
    return [x-(n-1)*y for x,y in zip([0]+a,a+[0])]


def project(row,d):
    # Subtract polynomials vanishing at all points of the degree-d
    # triangular grid. Round only in candidate construction.
    for n in range(d+4,d,-1):
        for a in range(n+1):
            b = n-a
            t = row.pop((a,b),0)
            if not t:
                continue
            for i,x in enumerate(falling(a)):
                if not x:
                    continue
                for j,y in enumerate(falling(b)):
                    if y and i+j<n:
                        row[i,j] = row.get((i,j),0)-t*x*y//d**(n-i-j)


def trial(d, rounds, digits):
    scale = 10**digits
    h = [{(0,0):scale} for _ in range(2)]
    for _ in range(rounds):
        v,_ = transfer(h,d)
        for row in v: project(row,d)
        pivot = v[1][0,0]
        h = [{k:(x*scale+pivot//2)//pivot for k,x in row.items()
              if sum(k)<=d} for row in v]
    return h


def bernstein(row,d):
    # d! times the Bernstein coefficients via two binomial transforms.
    temp = defaultdict(int)
    for (a,b), c in row.items():
        x = c*factorial(a)*factorial(b)*factorial(d-a-b)
        for i in range(a,d-b+1):
            temp[i,b] += x*comb(i,a)
    result = defaultdict(int)
    for (i,b), x in temp.items():
        for j in range(b,d-i+1):
            result[i,j] += x*comb(j,b)
    return result


def bounds(h, v, d, den):
    low, high = [], []
    for side, image in zip(h,v):
        b = bernstein(side,d+4)
        w = bernstein(image,d+4)
        assert len(b)==(d+5)*(d+6)//2 and min(b.values())>0
        ratios = [Q(w[k],x*den) for k,x in b.items()]
        low.append(min(ratios))
        high.append(max(ratios))
    return min(low),max(high)



def pairing(a,b,d,swap=False):
    """Integral of a(x,y)b(x,y), optionally swapping inputs of a."""
    f = [factorial(i) for i in range(2*d+3)]
    weights = [[f[i]*f[j]*(f[-1]//f[i+j+2])
                for j in range(2*d-i+1)] for i in range(2*d+1)]
    total = 0
    for p,q in zip(a,b):
        for (i,j), x in p.items():
            if swap:
                i,j = j,i
            total += x*sum(y*weights[i+k][j+l] for (k,l),y in q.items())
    return Q(total,f[-1])


def hs_square():
    # 15120 times the integrals of F(i+u+x)^2 in x for i=0,1.
    first = [60,420,1260,2100,1470,-252,-840,180]
    second = [4398,10080,5040,-5040,-2310,1512,420,-180]
    z = sum(Q(x*y,i+j+2) for i,x in enumerate(first) for j,y in enumerate(first))
    z += sum(Q(x*y,(i+j+1)*(i+j+2)) for i,x in enumerate(second) for j,y in enumerate(second))
    return z/15120**2


def sharpen(h,v,d,den):
    m,M = bounds(h,v,d,den)
    a, c = Q(62243,100000), Q(132,1000)
    hs = hs_square()
    assert hs == Q(109424921,653837184)
    assert a < m <= M < 1 and hs-a**4 < c**2
    B = pairing(h,h,d+4)
    D = pairing(h,h,d+4,True)
    R = pairing(h,v,d+4,True)/(den*D)
    assert D>0 and m<=R<=M and 1+R < 7*(R**2-c)
    u = R.denominator
    w = [{k:u*x-den*R.numerator*p.get(k,0) for k,x in q.items()}
         for p,q in zip(h,v)]
    assert all(p.keys()<=q.keys() for p,q in zip(h,v))
    W = pairing(w,w,d+4)/(den*u)**2
    assert W>=0 and 56**2*B*W<D**2
    return R-8*W/D, R+8*W/D


def show(lo,hi,n):
    t = 10**n
    return [f"0.{z:0{n}d}" for z in [lo*t//1,-(-hi*t//1)]]


def combine(x,y,a,b):
    return [{k:a*r.get(k,0)+b*s.get(k,0) for k in r.keys()|s.keys()} for r,s in zip(x,y)]


def inner(p,q):
    return pairing(p[0],q[0],max(p[2],q[2])) / (p[1]*q[1])


def step(p):
    v,g=transfer(p[0],p[2])
    return v,p[1]*g,p[2]+4


def reflect(p):
    return [{(j,i):x for (i,j),x in r.items()} for r in p[0]],p[1],p[2]


def gram(cols):
    return [[inner(x,y) for y in cols] for x in cols]


def trprod(M,N):
    return sum(M[i][j]*N[j][i] for i in range(3) for j in range(3))


def inv3(M):
    def minor(i,j):
        a,b=(j+1)%3,(j+2)%3
        c,d=(i+1)%3,(i+2)%3
        return M[a][c]*M[b][d]-M[a][d]*M[b][c]
    adj=[[minor(i,j) for j in range(3)] for i in range(3)]
    det=sum(M[0][j]*adj[j][0] for j in range(3))
    assert det>0
    return [[a/det for a in row] for row in adj]


def modes():
    # Real and imaginary parts of the candidate complex eigenvector.
    scale=10**15
    x,y=-47799128135385,176602847112780
    l=622436055683209
    h=trial(16,56,80)
    f=trial(16,28,80)
    g=trial(16,32,80)
    t=pairing(h,f,16,True)/pairing(h,g,16,True)
    u=combine(f,g,10**70,-round(t*10**70))
    v,k=transfer(u,16)
    a=combine(v,u,scale,-x*k)
    b=[{key:c*y*k for key,c in row.items()} for row in u]
    V=[(h,10**80,16),(a,k*scale*10**134,20),(b,k*scale*10**134,20)]
    G=gram(V)
    inv=inv3(G)
    tv=[step(p) for p in V]
    adj=[reflect(step(step(reflect(p)))) for p in V]
    L=[[l,0,0],[0,x,-y],[0,y,x]]
    error=Q(0)
    for (r,den,d),row in zip(tv,L):
        z=den*scale
        residual=[{key:c*scale for key,c in p.items()} for p in r]
        for (f,w,_),m in zip(V,row):
            if m:
                residual=combine(residual,f,w,-m*z//scale)
                z*=w
        error+=pairing(residual,residual,d)/z**2
    B=gram(adj)
    tail=hs_square()-trprod(inv,B)
    trace=lambda M:sum(M[i][i] for i in range(3))
    # Strict inequalities pass to the midpoint grids for all sufficiently large n.
    assert trace(G)<Q(11,10)**2 and trace(inv)<Q(41,10)**2
    assert G[1][1]+G[2][2]>Q(9,10)**2
    assert 0<=tail<Q(11,1000)**2 and 0<=error<Q(1,10**28)
    return Q(l,scale),Q(x,scale),Q(y,scale)


def finite(lo,hi):
    c,x,y=modes()
    # Contours of radius 0.009 around c^2 and the conjugate pair (x +/- iy)^2.
    r=Q(9,1000)
    assert Q(62,100)<c<Q(63,100)
    assert x<0<y and Q(33,1000)<x*x+y*y<Q(34,1000)
    assert -4*x*y>3*r
    assert hs_square()<Q(41,100)**2
    assert Q(11,10)*Q(41,10)/r<600
    assert Q(33,1000)-r-Q(11,1000)>Q(1,80)
    M=21000
    assert 600+80+Q(41,100)*600*80<M
    eta=Q(1,10**13)
    assert (1+Q(63,100))*Q(41,10)*Q(1,10**14)<eta
    assert eta*M<1 and r*eta*M*M/(1-eta*M)<Q(1,2000000)
    assert r*M/(1-eta*M)<190
    eps=Q(4,10**12)
    assert 190*Q(15,10**15)<eps*(1-Q(1,2000000))*Q(9,10)
    assert lo<c+eps and c-eps<hi and c-eps<lo<hi<c+eps
    assert abs(hi**2-c**2)<r and abs(lo**2-c**2)<r
    # Error for all modes except the top three.
    q=Q(169,1000)
    assert Q(11,1000)+3*Q(1,2000000)*Q(41,100)<(q*lo)**2
    u=Q(294,1000)
    assert (q*hi+eps)**2<x*x+y*y<(u*lo-eps)**2
    cut=Q(333,1000)
    assert 2*u**6+q**6<cut**6
    assert 1<1/(4*hi**3)<1/(4*lo**3)<1+cut**3
    # |gamma/lambda - (x+iy)/c| < 10^-10 by the quotient rule.
    gap=Q(1,10**10)
    assert eps/lo+Q(19,100)*eps/(lo*c)<gap
    a,b=Q(1),Q(0)
    for n in range(1,6):
        a,b=(a*x-b*y)/c,(a*y+b*x)/c
        pad=2*n*gap+q**n
        if n==4:
            assert abs(2*a)+pad<cut**4
        if n==5:
            assert -Q(338,1000)**5<2*a-pad<2*a+pad<-cut**5


def main():
    if not __debug__:
        raise ArithmeticError("run with assertions enabled")
    d=48
    h=trial(d,125,155)
    image,den=transfer(h,d)
    lo,hi=sharpen(h,image,d,den)
    assert 0<lo<hi<1 and hi-lo<Q(3,10**117)
    finite(lo,hi)
    print(json.dumps({"interval": show(lo,hi,130)}))


if __name__=="__main__":
    main()
