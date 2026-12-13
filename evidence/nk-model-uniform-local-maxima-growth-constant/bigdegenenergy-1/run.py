"""One formal interval (uniform K=1) and two supplementary enclosures."""
import os
for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[var] = '1'
import sys
import json
from math import comb, factorial, prod, isqrt, lcm
from fractions import Fraction as Q
import numpy as np


def log(*args):
    print(*args, file=sys.stderr, flush=True)


def roundout(lo, hi, places):
    assert lo <= hi and isinstance(lo, Q) and isinstance(hi, Q)
    scale = 10**places
    L, U = int((lo*scale)//1), -int((-hi*scale)//1)
    def fmt(n):
        assert n >= 0
        return f'{n//scale}.{n%scale:0{places}d}'
    return [fmt(L), fmt(U)]


def uniform1():
    def T(p):
        q = [Q(0)]*(len(p)+3)
        for j, a in enumerate(p):
            q[0] += a/(2*(j+3))
            q[1] += a/(j+2)
            q[2] += a/(2*(j+1))
            for k in range(j+1):
                q[k+3] -= a*(2*(-1)**k*comb(j,k))/((k+1)*(k+2)*(k+3))
        return q
    def inner(p,q):
        return sum(a*b/(i+j+1) for i,a in enumerate(p) for j,b in enumerate(q))
    def bern(p,n):
        return [sum(p[j]*Q(comb(i,j),comb(n,j)) for j in range(min(i+1,len(p)))) for i in range(n+1)]
    h = [Q(1)]
    for _ in range(16):
        h = T(h)
    t = T(h)
    H, B = bern(h,len(t)-1), bern(t,len(t)-1)
    assert min(H)>0
    return roundout(inner(h,t)/inner(h,h), max(b/a for a,b in zip(H,B)), 16)


def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for rest in compositions(n-i,k-1):
                yield (i,)+rest


def uniform2(n):
    s3 = list(compositions(n,3))
    d3 = list(compositions(n+4,3))
    si = {p:i for i,p in enumerate(s3)}
    di = {p:i for i,p in enumerate(d3)}
    N, M = len(si), len(di)
    # Integer matrices; degree elevation E/ed, transfer A/ad.
    E = [[0]*N for _ in d3]
    for p in s3:
        for b in compositions(4,3):
            g = tuple(i+j for i,j in zip(p,b))
            E[di[g]][si[p]] = prod(comb(i,j) for i,j in zip(g,b))
    ed = comb(n+4,4)
    ad = 6*(n+4)*comb(n+3,3)
    A = [[0]*(2*N) for _ in range(2*M)]
    b4 = list(compositions(3,4))
    mid = (1,2,4,5)
    for i,j,u,v in compositions(n,4):
        cols = (si[j,u,i+v], si[i,j+u,v], si[i+j,v,u])
        for bi,bj,bu,bv in b4:
            I,J,U,V = i+bi,j+bj,u+bu,v+bv
            w = comb(I,bi)*comb(J,bj)*comb(U,bu)*comb(V,bv)
            P = U+V+1
            rows = (di[I,J,P], di[P,I,J], di[I,P,J])
            ks = (int(bv==0), mid[bu], mid[bi+bu])
            for k,(row,col,val) in enumerate(zip(rows,cols,ks)):
                off = N if k==2 else 0
                A[row][col+off] += w*val
                A[M+row][col+N-off] += w*(6-val)
    # Untrusted candidate via degree reduction in coefficient space.
    # No numpy integer arithmetic anywhere in the validation.
    Ef = np.array(E, dtype=float)/ed
    Af = np.array(A, dtype=float)/ad
    P = np.linalg.lstsq(Ef, np.concatenate([Af[:M], Af[M:]], axis=1), rcond=None)[0]
    G = np.concatenate([P[:,:2*N], P[:,2*N:]], axis=0)
    guess = np.ones(2*N)
    for _ in range(50):
        guess = G @ guess
        guess /= max(guess)
    h = [round(float(x)*10**13) for x in guess]
    assert min(h)>0
    def mv(row,x):
        return sum(a*b for a,b in zip(row,x))
    elevated = [mv(r,h[d:d+N]) for d in (0,N) for r in E]
    assert min(elevated)>0
    ratios = [Q(ed*mv(r,h),ad*b) for r,b in zip(A,elevated)]
    return roundout(min(ratios),max(ratios),9)


def normalizing_constant():
    # Machin's identity. Truncated alternating arctangent series.
    def atan(q):
        n=16
        a=sum(Q((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n))
        return a, a+Q(1,(2*n+1)*q**(2*n+1))
    a,b = atan(5)
    c,d = atan(239)
    plo,phi = 16*a-4*d,16*b-4*c
    scale=10**14
    L=isqrt(int(scale**2//(2*phi)))
    U=1+isqrt(int(scale**2//(2*plo)))
    return Q(L,scale),Q(U,scale)


def gaussian1():
    D = 54
    cl,cu = normalizing_constant()
    err = Q(1,2**(D//2))
    def rows(c):
        a = []
        for i in range(D+1):
            row=[]
            for j in range(D+1):
                k=i+j
                if k==0:
                    e=Q(1,2)
                elif k%2:
                    e=c*prod(range(1,k,2))/(2**k*factorial(j))
                else:
                    e=Q(0)
                row.append(e)
            a.append(row)
        return a
    L,U = rows(cl),rows(cu)
    den=lcm(*(v.denominator for r in L+U for v in r))
    def sparse(A):
        return [[(j,int(den*v)) for j,v in enumerate(row) if v] for row in A]
    B,C=sparse(L),sparse(U)
    def mv(B,h):
        return [sum(a*h[j] for j,a in r) for r in B]
    h=[1]+[0]*D
    for _ in range(40):
        w=mv(B,h)
        # Projective rescaling. Rounded candidate only, then checked exactly.
        h=[(v*10**30)//w[0] for v in w]
    assert min(h)>0
    lo=min(Q(t,den*s) for t,s in zip(mv(B,h),h))
    hi=max(Q(t,den*s) for t,s in zip(mv(C,h),h))
    return roundout(lo-err,hi+err,9)


def main():
    formal=uniform1()
    assert Q('0.571455') < Q(formal[0]) <= Q(formal[1]) < Q('0.609273')
    assert Q(formal[1])-Q(formal[0]) <= Q(1,10**12)
    log('uniform K=1:', formal)
    for n in (12,16,20):
        k2 = uniform2(n)
        log('uniform K=2, degree', n, ':', k2)
        if Q(k2[1])-Q(k2[0]) <= Q(1,10**6):
            break
    else:
        raise ArithmeticError('increase candidate degree')
    g=gaussian1()
    assert Q(g[1])-Q(g[0]) <= Q(1,10**6)
    log('Gaussian K=1:',g)
    print(json.dumps({'interval':formal}))


if __name__=='__main__':
    main()
