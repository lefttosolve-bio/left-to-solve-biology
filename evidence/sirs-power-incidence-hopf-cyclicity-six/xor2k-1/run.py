"""Exact exclusion of five simultaneous focus conditions."""
import sys
import json
from fractions import Fraction
from math import gcd, lcm, comb
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

# Sparse polynomials and exponential generating series.
class P(dict):

    def __init__(s, x):
        if isinstance(x, int):
            x = {(0,) * 4: x} if x else {}
        super().__init__(x)

    def __add__(s, x):
        d = s.copy()
        for k, v in P(x).items():
            d[k] = d.get(k, 0) + v
            if not d[k]:
                del d[k]
        return P(d)
    __radd__ = __add__

    def __neg__(s):
        return P({k: -v for k, v in s.items()})

    def __sub__(s, x):
        return s + -x

    def __rsub__(s, x):
        return x + -s

    def __mul__(s, x):
        d = {}
        for (a, b, c, e), v in P(x).items():
            for (i, j, k, l), u in s.items():
                t = (a + i, b + j, c + k, e + l)
                d[t] = d.get(t, 0) + v * u
        return P({k: v for k, v in d.items() if v})
    __rmul__ = __mul__
P.__pow__ = lambda s, n: s * s ** (n - 1) if n else P(1)
R, v, T, w = [P({tuple((int(i == j) for j in range(4))): 1}) for i in range(4)]
A = T
X = w
B0 = v
T = R + B0 * X
w = 1 + R * A + X * (1 + B0)
v = R * A * B0
e = 1 - R
H = [1, -R]
E = [1]
F = [0, 0, 1, 1 - 3 * R + T]
G = [0, 0]
B = [0]
a = w - 2 * R
b = v + R * (w - R)
for i in range(1, 11):
    E.append(E[-1] * e)
    H.append(a * H[-1] + b * H[-2])
    if i >= 3:
        F.append((e + a) * F[-1] + (b - e * a) * F[-2] - e * b * F[-3])
    B.append((R + v + R * T) * E[i - 1] + T * H[i])
    G.append(sum((comb(i, j) * B[j] * H[i - j] for j in range(1, i + 1))) - (R + v) * F[i + 1])
assert not any(G[:4])
gs = []
Q = F[:]
for m in range(2, 6):
    Q = [sum((comb(i, j) * Q[i - j] * F[j] for j in range(2, i - 2 * m + 3))) for i in range(12)]
    G = [x * Q[2 * m] for x in G]
    for i in range(2 * m + 1, 12):
        G[i] = G[i] - P({k: t // Q[2 * m] for k, t in (G[2 * m] * Q[i]).items()})
        assert all((t % Q[2 * m] == 0 for t in (G[2 * m] * Q[i]).values()))
    g = G[2 * m + 1]
    gs.append(g)
R, B, A, z = [P({tuple((int(i == j) for j in range(4))): 1}) for i in range(4)]

def norm(g):
    d = gcd(*g.values())
    return P({k: t // d for k, t in g.items()})
U = []
V = []
for m, g in enumerate(gs, 2):
    g = norm(g)
    assert all((a >= 1 and d <= 2 * m - 1 and (b or (a >= 2 and c == d == 0)) for a, b, c, d in g))
    U.append(P({(a - 2, 0, 0, 0): t for (a, b, c, d), t in g.items() if not b}))
    V.append(P({(a - 1, b - 1, c, 2 * m - 1 - d): t for (a, b, c, d), t in g.items() if b}))
W = [norm(U[0] * V[i] - U[i] * V[0] * z ** (2 * i)) for i in range(1, 4)]
g = R * z * z * z * U[0] + B * V[0]
assert U[0] == 4 + 2 * R - 2 * R * R

unit=(0,1)
half=Fraction(1,2)
def bern(f,box):
    """Integer Bernstein coefficients times a common positive scale."""
    degrees=list(map(max,zip(*f)))
    assert min(map(min,zip(*f)))>=0
    data=np.zeros(tuple(d+1 for d in degrees),dtype=object)
    for k,t in f.items():
        data[k]=t
    for i,(l,r) in enumerate(box):
        l,r=Fraction(l),Fraction(r)
        d=degrees[i]
        rows=[[sum(comb(j,h)*l**(j-h)*(r-l)**h*Fraction(comb(k,h),comb(d,h))
                   for h in range(min(k,j)+1)) for j in range(d+1)] for k in range(d+1)]
        den=lcm(*(x.denominator for row in rows for x in row))
        matrix=np.array([[int(x*den) for x in row] for row in rows],dtype=object)
        data=np.tensordot(data,matrix.T,axes=(0,0))
    return data

# Bounds on X and B. In H0 the last coordinate is X, in J it is h.
H0=P({(a,b,c,3-d):t for (a,b,c,d),t in g.items()})
reverse=P({(a,3-b,c,d):t for (a,b,c,d),t in g.items()})
assert bern(reverse,[unit]*3+[(0,2)]).min()>0
def positive_inside(f,box):
    co=bern(f,box)
    assert co.min()>=0 and co.max()>0
for poly in (H0,P({(a,3-b,c,d):t for (a,b,c,d),t in H0.items()})):
    small=bern(poly,[unit]*3+[(0,half)])
    assert small.min()>=0 and small[:,-1,:,0].max()>0
J=P({(a+d-1,b-d+2,c,d):t*(-1)**d for (a,b,c,d),t in H0.items()})
reverse=P({(a,4-b,c,d):t for (a,b,c,d),t in J.items()})
assert bern(reverse,[unit,unit,(half,1),unit]).min()>0
lower=P({})
for (a,b,c,d),t in J.items():
    if t>0 and b<2:
        continue
    j=min(a,d) if t<0 else 0
    assert 0<=j<=2
    lower+=P({(a-j,b+j-2,c,d-j):t*16**(2-j)})
three=Fraction(3,4)
positive_inside(lower,[unit,unit,(half,1),(0,three)])
positive_inside(lower,[unit,unit,(three,1),(three,1)])
assert bern(lower,[unit,unit,(three,1),(three,1)])[:,:,:,0].max()>0

# Exact Taylor exclusion near the exceptional corner.
from fractions import Fraction as Q
def trans(f):
    for i, (l, r) in enumerate([(Q(1, 3), 1), (Q(1, 3), 1), (1, -1), (-1, -1)]):
        h = {}
        for k, t in f.items():
            for j in range(k[i] + 1):
                a = k[:i] + (j,) + k[i + 1:]
                h[a] = h.get(a, 0) + t * comb(k[i], j) * l ** (k[i] - j) * r ** j
        f = P({k: t for k, t in h.items() if t})
    return f
D = list(map(trans, [g, *W]))
for k in [(0, 1, 0, 0), (0, 0, 1, 0)]:
    p = D.pop(0)
    p = P({j: Q(t, p[k]) for j, t in p.items()})
    D = [f - P({j: t * f.get(k, 0) for j, t in p.items()}) for f in D] + [p]

def shift(f):
    h = {}
    for (a, b, c, d), t in f.items():
        for j in range(b + 1):
            k = (a + b - j, j, c, d)
            h[k] = h.get(k, 0) + t * comb(b, j)
    return P({k: t for k, t in h.items() if t})
C = (1 - A) * (1 + A * B) * R * z - (R * z - B) * A * (1 - R)
L = list(map(shift, D)) + [shift(trans(P({(a, b, c, d): t * (-1) ** d for (a, b, c, d), t in C.items()})))]

def scale(f, q):
    return P({j: t * q for j, t in f.items() if t * q})

def lin(f):
    return [f.get(tuple((int(j == i) for j in range(4))), 0) for i in range(4)]
p, q, h = L[2:]
h = h - scale(p, Q(2, 3))

assert all(not f.get((0,)*4) for f in L)
assert lin(p)==[0,1,0,-Q(1,3)] and lin(q)==[0,0,1,-2]
assert lin(h)==[0,0,Q(4,9),0] and not any(lin(L[0]))
delta=Q(1,2048)
def bd(f,m):
    return sum(abs(t)*delta**(sum(j)-1)*m**sum(j[1:])
               for j,t in f.items() if sum(j)>=2)
m=Q(1)
for _ in range(10):
    c=bd(h,m)*Q(9,4)
    d=(c+bd(q,m))/2
    new=max(c,d,bd(p,m)+d/3)
    m=Q(1+(new*100000).__floor__(),100000)
assert m<1
lead=abs(L[0][2,0,0,0])
assert bd(L[0],m)<2*delta*lead
print("Boundary excluded",file=sys.stderr)

# Subdivision with floor-rounded integer Bernstein coefficients.
def initial(f,box):
    data=bern(f,box)
    peak=max(abs(data.min()),abs(data.max()))
    return ((data*(1<<61))//peak).astype(np.int64)

def split(f,i):
    a=np.moveaxis(f,i,0)
    if len(a)==1:
        return f,f
    b=a.copy()
    c=a.copy()
    for j in range(1,len(a)):
        a=(a[:-1]+a[1:])>>1
        b[j]=a[0]
        c[-1-j]=a[-1]
    return np.moveaxis(b,0,i),np.moveaxis(c,0,i)

target=(11,8,9,9)
cache={}
def elevate(f):
    for d in target:
        n=f.shape[0]-1
        assert n<=d
        if n==d:
            f=np.moveaxis(f,0,-1)
            continue
        if (d,n) not in cache:
            rows=[[comb(n,j)*comb(d-n,i-j) if i>=j else 0
                   for j in range(n+1)] for i in range(d+1)]
            cache[d,n]=np.array(rows,dtype=np.int64)
        f=np.tensordot(f,cache[d,n].T,axes=(0,0))//np.array([comb(d,i) for i in range(d+1)])
    return f

mat=np.array([[1 if j>>i&1 else -1 for i in range(4)] for j in range(16)])
def separate(F,err):
    # Heuristic direction. Only the subsequent integer test certifies a sign.
    corners=np.array([f[::f.shape[0]-1,::f.shape[1]-1,::f.shape[2]-1,::f.shape[3]-1].flatten()
                      for f in F],dtype=float)
    try:
        jac=corners@mat
        y=np.linalg.solve(jac.T,np.sign(np.linalg.solve(jac,corners.sum(1))))
    except np.linalg.LinAlgError:
        return False
    if not min(y@corners)>0:
        return False
    shifts=[max(0,int(np.max(abs(f))).bit_length()-39) for f in F]
    y=y*np.exp2(shifts)
    weights=[round(float(t)) for t in (y/max(abs(y)))*(1<<20)]
    assert max(map(abs,weights))<=1<<20
    h=0
    margin=0
    for f,s,t in zip(F,shifts,weights):
        if t:
            h=h+t*elevate(f>>s)
            margin+=abs(t)*((err>>s)+6)
    return min(weights)<max(weights) and np.min(h)>margin

def test(fs,box,negative=False):
    assert all(all(0<=n<=11 for k in f for n in k) for f in fs)
    stack=[([initial(f,box) for f in fs],box,0)]
    count=0
    while stack:
        F,b,depth=stack.pop()
        count+=1
        if negative and all(abs(x-p)<=delta/2 for p,j in zip([Q(1,3),Q(1,3),1,1],b) for x in j):
            continue
        err=1+11*depth
        if any(f.min()>0 for f in F) or any(f.max() < -err for f in F[2:]):
            continue
        if depth>=8 and separate(F[2:],err):
            continue
        assert depth<110 and count<100000,(count,b,depth)
        scores=sum(np.array([np.max(abs(f.take(-1,axis=j)-f.take(0,axis=j)))
                             for j in range(4)])/(float(f.max()-f.min())+1) for f in F[2:])
        i=int(np.argmax(scores))
        l,r=b[i]
        mid=Q(l+r)/2
        for ff,interval in zip(zip(*(split(f,i) for f in F)),[(l,mid),(mid,r)]):
            stack.append((ff,b[:i]+[interval]+b[i+1:],depth+1))
    print("Covered",box,"in",count,"nodes",file=sys.stderr)

test([V[0],P(-1),g,*W],[unit]*3+[(0,2)])
def neg(f):
    return P({(a,b,c,d):t*(-1)**d for (a,b,c,d),t in f.items()})
fs=[z*z*U[0]+neg(-V[0]),C,neg(g),*map(neg,W)]
for interval in [(0,Q(5,4)),(Q(5,4),2),(2,4),(4,16)]:
    test(fs,[unit,unit,(half,1),interval],True)
# Existence and full rank for order five.
A0=Q(103,250)
point=list(map(Q,["0.02656055495623989036518642388078801910675",
                  "0.00635024413206397364494499672116611180653",
                  "0.46022442842459403968456352337417771472912"]))
r0,b0,z0=point
eps=Q(1,10**24)
box=[(x-eps,x+eps) for x in point]
box.insert(2,(A0,A0))
assert all(0<l<=r<1 for l,r in box)
ml=(1-r0-eps)/((r0+eps)*(1-A0))
mu=(1-r0+eps)/((r0-eps)*(1-A0))
nl=(1-A0)/A0+(1+A0*(b0-eps))/(A0*(r0+eps+(b0+eps)/(z0-eps)))
nu=(1-A0)/A0+(1+A0*(b0+eps))/(A0*(r0-eps+(b0-eps)/(z0+eps)))
assert 0<nl<=nu<ml<=mu<nl+1
def derivative(f,i):
    return P({k[:i]+(k[i]-1,)+k[i+1:]:v*k[i] for k,v in f.items() if k[i]})
def center(f):
    return sum(t*r0**i*b0**j*A0**k*z0**l for (i,j,k,l),t in f.items())
system=[g,W[0],W[1]]
axes=[0,1,3]
jac=[[center(derivative(f,i)) for i in axes] for f in system]
for i,axis in enumerate(axes):
    # Cofactor column of jac.
    y=[jac[j][(i+1)%3] for j in range(3)]
    u=[jac[j][(i+2)%3] for j in range(3)]
    weights=[y[j-2]*u[j-1]-u[j-2]*y[j-1] for j in range(3)]
    den=lcm(*(x.denominator for x in weights))
    f=sum(int(x*den)*v for x,v in zip(weights,system))
    if center(derivative(f,axis))<0:
        f=-f
    # Certify diagonal dominance via directional derivatives.
    deriv=[derivative(f,j) for j in axes]
    for s in (-1,1):
        for t in (-1,1):
            assert bern(deriv[i]+s*deriv[i-1]+t*deriv[i-2],box).min()>0
    for side in (-1,1):
        face=box.copy()
        face[axis]=(point[i]+side*eps,)*2
        assert bern(side*f,face).min()>0
assert bern(-W[2],box).min()>0
print("Order five and unfolding verified",file=sys.stderr)
order=2+len(system)
print(json.dumps({"interval":[str(order)]*2}))
