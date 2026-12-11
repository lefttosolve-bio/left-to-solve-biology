"""Exact independent verifier for a symmetric zero-diagonal integer matrix."""
from fractions import Fraction as F
from itertools import combinations
import sys

def assess(a,s):
    """Return exact maximizer and payoff, or None if certificate tests fail."""
    r=s[-1]; t=s[:-1]; k=len(t); n=len(a)
    h=[[F(a[i][r]+a[j][r]-a[i][j]) for j in t]+[F(a[i][r])] for i in t]
    for i in range(k):
        if h[i][i]<=0: return None
        for j in range(i+1,k):
            q=h[j][i]/h[i][i]
            if q:
                for l in range(i+1,k+1): h[j][l]-=q*h[i][l]
    x=[F(0)]*k
    for i in range(k-1,-1,-1):
        x[i]=(h[i][k]-sum(h[i][j]*x[j] for j in range(i+1,k)))/h[i][i]
    x.append(1-sum(x))
    if min(x)<=0: return None
    p=[sum(a[i][j]*v for j,v in zip(s,x)) for i in range(n)]
    v=p[r]
    assert all(p[i]==v for i in s)
    if any(w>=v for i,w in enumerate(p) if i not in s): return None
    return x,v


from itertools import combinations_with_replacement
from math import factorial, prod
from collections import Counter
import json

def rook(r,c,high,low):
    return [[0 if i==j else low if i%r==j%r or i//r==j//r else high
             for j in range(r*c)] for i in range(r*c)]

def check(r,c,high,low):
    A=rook(r,c,high,low)
    single=[1<<i for i in range(r)]
    pairs=[i|j for i,j in combinations(single,2)]
    weights=Counter(); supported=0
    for graph in combinations(pairs,r-1):
        seen=1
        for _ in range(r):
            for edge in graph:
                if seen&edge: seen|=edge
        if seen!=(1<<r)-1: continue
        for leaves in combinations_with_replacement(single,c-r+1):
            columns=tuple(sorted(graph+leaves))
            S=tuple(j*r+i for j,u in enumerate(columns) for i in range(r) if (u>>i)&1)
            if assess(A,S) is None: continue
            supported+=1
            degrees=tuple(sorted(sum((u>>i)&1 for u in columns) for i in range(r)))
            weight=factorial(c)//prod(factorial(v) for v in Counter(columns).values())
            weights[degrees]+=weight
    return supported, weights

def main():
    # Published-size control: this regenerates all 15,120 accepted supports.
    assert check(3,8,1000,490)==(3,{(3,3,4):15120})
    # Above the h=2l threshold the empirical tree mechanism must fail.
    assert check(4,7,1000,501)==(0,{})
    types, counts=check(4,7,1000,490)
    assert types==16 and counts=={(2,2,2,4):20160,(2,2,3,3):60480}
    N=sum(counts.values()); n=28
    assert N**24>15120**n
    # On the last line the interval encloses the rate of this witness, not gamma.
    lo,hi="1.49704187012","1.49704187013"
    assert F(lo)**n <= N <= F(hi)**n
    assert F(lo)**24>15120
    print(f"dimension={n}; distinct certified supports={N}; beta^dimension={N}")
    print(json.dumps({"interval":[lo,hi]}))

if __name__=="__main__": main()
