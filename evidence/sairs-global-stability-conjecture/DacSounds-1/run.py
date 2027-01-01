"""Exact interval certificate. All rates are in the same time unit."""
from fractions import Fraction as Q

from math import prod
import json

names = "mu nu gamma alpha deltaA deltaI betaA betaI".split()
box = [(10,14),(1,3),(1,3),(1,3),(1,2),(1,2),(28,36),(28,36)]
weight = Q(1,10)

def check(B):
    m,n,g,a,u,v,b,j = [Q(x) for x,y in B]
    M,N,G,A,U,V,H,J = [Q(y) for x,y in B]
    k,K = m+a+u,M+A+U
    l,L = m+v,M+V
    s,S = k/(H+A*J/l), K/(b+a*j/L)
    # c = k/(alpha + betaA*l/betaI)
    c,C = k/(A+H*L/j), K/(a+b*l/J)
    gap = (m+g)*(1-S)-N*S
    if min(b-V,gap) <= 0:
        return None
    # A* = gap_exact / (k + gamma*(1+alpha/l))
    x,X = gap/(K+G*(1+A/l)), ((M+G)*(1-s)-n*s)/(k+g*(1+a/L))
    y,Y = a*x/L,A*X/l
    r,R = (u*x+v*y+n*s)/(M+G),(U*X+V*Y+N*S)/(m+g)
    # f is affine on [0,1] with endpoints betaA and l/S*
    diff = max(H-j,J-b)
    D = (H*max(V-u,U-v)+A*diff)/k
    f,F = min(b,l/S), min(max(H,L/s),H+D)
    t = min(X+C*Y, (M+G)*(1-s)/(s*f))
    cross = G*diff*max(1,1/c)/f + (S+G*max(1,1/c)/f)*D*t + weight*F
    margin = 4*(m+n+g)*weight*(l+a*c)-cross**2
    if margin <= 0:
        return None
    return (s,S,x,X,y,Y,r,R,margin)

def prove(B,depth=0):
    result = check(B)
    if result:
        yield result
        return
    if depth >= 16:
        raise ArithmeticError(B)
    i = [6,7,0,3,4,5,2,1][depth%8]
    x,y = B[i]
    z = (Q(x)+y)/2
    for pair in [(x,z),(z,y)]:
        yield from prove(B[:i]+[pair]+B[i+1:],depth+1)

rows = list(prove(box))
bounds = [str((min if i%2==0 else max)(col)) for i,col in enumerate(zip(*rows))]
print(json.dumps(dict(box=dict(zip(names,box)), leaves=len(rows),
    unique="S fixed by infection balance, I/A by progression, A by S balance, R by recovery balance",
    equilibrium={key:bounds[2*i:2*i+2] for i,key in enumerate("SAIR")},
    lyapunov="(S-S*)^2/2 + C0*(T-T*-T*log(T/T*)) + weight*(p-p*)^2/2",
    weight=str(weight), determinant_times_four_lower=bounds[-1])))
print(json.dumps({"interval":[str(prod(y-x for x,y in box))]*2}))
