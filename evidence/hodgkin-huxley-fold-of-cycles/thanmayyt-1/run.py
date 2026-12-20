"""Local certificate for the 1952 space-clamped equations. Standard library only."""
from fractions import Fraction as F
from math import factorial
import json
if not __debug__:
    raise RuntimeError("This proof requires assertions enabled")

BITS = 224
S = 1 << BITS
N = 40
def fix(s):
    return int(F(s)*S)

def up(a,b=S):
    assert b > 0
    return -(-a//b)

def conv(a,b,k):
    return sum(a[i]*b[k-i] for i in range(k+1))

def product(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c

class P:
    """Polynomial plus uniform error on [0,1], all entries scaled by S."""
    def __init__(self,c,r=0):
        self.c=c if isinstance(c,list) else [c]
        self.r=r
        self.a=sum(map(abs,self.c))
        assert r>=0
    def mag(self):
        return self.a+self.r
    def end(self):
        return P(sum(self.c),self.r)
    def inflate(self,r):
        return P(self.c,self.r+r)
    def __neg__(self):
        return P([-x for x in self.c],self.r)
    def __add__(self,b):
        if isinstance(b,int):
            b=P(b*S)
        if len(b.c)>len(self.c):
            return b+self
        c=self.c.copy()
        for i,x in enumerate(b.c):
            c[i]+=x
        return P(c,self.r+b.r)
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return -self+b
    def __mul__(self,b):
        if isinstance(b,int):
            return P([x*b for x in self.c],self.r*abs(b))
        if len(b.c)>len(self.c):
            return b*self
        c=([x*b.c[0] for x in self.c] if len(b.c)==1 else product(self.c,b.c))
        r=self.a*b.r+self.r*b.mag()+sum(map(abs,c[N+1:]))
        c=c[:N+1]
        return P([x>>BITS for x in c],up(r)+len(c))
    __rmul__=__mul__
    def __truediv__(self,b):
        if isinstance(b,int):
            assert b>0
            return P([x//b for x in self.c],up(self.r,b)+len(self.c))
        return self*b.inv()
    def inv(self):
        a=self.c
        low=2*abs(a[0])-self.mag()
        assert low>0, ('denominator',low/S,a[0]/S)
        q=[S*S//a[0]]
        for k in range(1,N+1 if len(a)>1 else 1):
            q.append(-sum(a[i]*q[k-i] for i in range(1,k+1))//a[0])
        b=P(q)
        return b.inflate(up((1-b*self).mag()*S,low))
    def der(self):
        assert self.r==0
        return P([i*x for i,x in enumerate(self.c) if i] or [0])
    def __repr__(self):
        # Outward decimal endpoints, even when the radius is below
        # the rounding unit of the displayed midpoint.
        assert len(self.c)==1
        scale=10**18
        lo=(self.c[0]-self.r)*scale//S
        hi=up((self.c[0]+self.r)*scale)
        def decimal(a):
            i,j=divmod(abs(a),scale)
            return ('-' if a<0 else '')+f'{i}.{j:018d}'
        return '['+decimal(lo)+', '+decimal(hi)+']'

def exp0(z):
    # Taylor series for exp(z/64), followed by six squarings.
    assert abs(z)<=16*S
    w=P(z)/64
    b=P(S)
    for k in range(44,0,-1):
        b=1+w*b/k
    b=b.inflate(up(2*S,4**45*factorial(45)))
    for _ in range(6):
        b=b*b
    return b

def exponential(z):
    base=exp0(z.c[0])
    if len(z.c)==1:
        assert z.r<S//2
        return base.inflate(up(2*z.r*base.mag()))
    t=P(z.c).der()
    assert t.a+z.r<S
    y=[base.c[0]]
    for k in range(N):
        y.append(conv(t.c,y,k)//((k+1)*S))
    b=P(y)
    # Defect in b'=t*b, then perturbation of the argument.
    d=base.r+(b.der()-t*b).mag()
    return b.inflate(3*d+up(3*z.r*base.mag()))

def exprel(z,j):
    # Integral of s^j exp(s*z) on the unit interval, near zero.
    assert z.mag()<=2*S
    L=80
    powers=[P(S),z]
    for k in range(2,10):
        powers.append(powers[-1]*z)
    b=P(0)
    for start in range(72,-1,-9):
        b=b*powers[9]+sum(P(S//(factorial(i)*(i+j+1)),1)*powers[i-start]
                           for i in range(start,start+9))
    return b.inflate(up(8*S*2**(L+1),factorial(L+1)))

def trap(z):
    # z/expm1(z) and its first two derivatives with respect to z
    if abs(z.c[0])<S:
        a=exprel(z,0).inv()
        b=exprel(z,1)
        return a,-a*a*b,a*a*(2*a*b*b-exprel(z,2))
    e=exponential(z)
    a=(e-1).inv()
    b=-a*a*e
    return z*a,a+z*b,2*b+z*b*(1-2*e*a)

def rates(u):
    m,mp,mpp=trap((25-u)/10)
    n,np,npp=trap((10-u)/10)
    b=4*exponential(-u/18)
    a=7*exponential(-u/20)/100
    g=(1+exponential((30-u)/10)).inv()
    gp=g*(1-g)/10
    d=exponential(-u/80)/8
    return [((m,-mp/10,mpp/100),(b,-b/18,b/324)),
            ((a,-a/20,a/400),(g,gp,gp*(1-2*g)/10)),
            ((n/10,-np/100,npp/1000),(d,-d/80,d/6400))]

def field(X,J):
    u,m,h,n=X
    m2=m*m
    m3=m2*m
    n2=n*n
    n3=n2*n
    n4=n3*n
    p=115-u
    q=12+u
    f=[J+120*m3*h*p-36*n4*q+3*(P(10613*S)/1000-u)/10]
    A=[[-120*m3*h-36*n4-P(3*S)/10,360*m2*h*p,120*m3*p,-144*n3*q]]
    H=[{(0,1):-360*m2*h,(0,2):-120*m3,(0,3):-144*n3,
        (1,1):720*m*h*p,(1,2):360*m2*p,(3,3):-432*n2*q}]
    for i,(a,b) in enumerate(rates(u),1):
        v=[a[k]-(a[k]+b[k])*X[i] for k in range(3)]
        f.append(v[0])
        row=[v[1],P(0),P(0),P(0)]
        row[i]=-a[0]-b[0]
        A.append(row)
        H.append({(0,0):v[2],(0,i):-a[1]-b[1]})
    return f,A,H

# Approximation only. All coefficients are checked by independent residuals.
def path(x,J,dt):
    u,m,h,n=X=[[a] for a in x]
    m2,m3,n2,n4,na,p,q=[],[],[],[],[],[],[]
    def mul(a,b,c,k):
        c.append(conv(a,b,k)>>BITS)
        return c[k]
    def expseries(offset,scale):
        z=[exp0((offset*S-u[0])//scale).c[0]]
        def step(k):
            if k:
                z.append(-sum(i*u[i]*z[k-i] for i in range(1,k+1))//(scale*S*k))
            return z[k]
        return step
    def alpha(offset):
        z0=(offset*S-u[0])//10
        if abs(z0)>=S:
            e=expseries(offset,10)
            a=[]
            def step(k):
                a.append(e(k)-(S if k==0 else 0))
                return a
            return step,False
        # Taylor coefficients of exprel(z0+v) in v, then compose.
        coeff=[]
        for j in range(N):
            b=0
            for i in range(70,-1,-1):
                b=S//(i+j+1)+z0*b//((i+1)*S)
            coeff.append(b//factorial(j))
        v=[0]
        powers=[[0]*N for _ in range(N)]
        a=[coeff[0]]
        def step(k):
            if k:
                v.append(-u[k]//10)
                powers[1][k]=v[k]
                for j in range(2,k+1):
                    powers[j][k]=sum(v[i]*powers[j-1][k-i] for i in range(1,k-j+2))>>BITS
                a.append(sum(coeff[j]*powers[j][k] for j in range(1,k+1))>>BITS)
            return a
        return step,True
    def ratio(offset):
        step,near=alpha(offset)
        b=[]
        def value(k):
            a=step(k)
            num=(0 if k else S) if near else ((offset*S if not k else 0)-u[k])//10
            b.append((num*S-sum(a[i]*b[k-i] for i in range(1,k+1)))//a[0])
            return b[k]
        return value
    am,an=ratio(25),ratio(10)
    bm,ah,bh,bn=[expseries(*args) for args in [(0,18),(0,20),(30,10),(0,80)]]
    den,g,sm,sh,sn=[],[],[],[],[]
    for k in range(N):
        mul(m,m,m2,k)
        mul(m2,m,m3,k)
        mul(m3,h,na,k)
        mul(n,n,n2,k)
        mul(n2,n2,n4,k)
        p.append((115*S if not k else 0)-u[k])
        q.append((12*S if not k else 0)+u[k])
        du=(J+31839*S//10000 if not k else 0)-3*u[k]//10+(
            (120*conv(na,p,k)-36*conv(n4,q,k))>>BITS)
        ma,ha,nn=am(k),7*ah(k)//100,an(k)//10
        den.append(bh(k)+(S if not k else 0))
        g.append(((S*S if not k else 0)-sum(den[i]*g[k-i] for i in range(1,k+1)))//den[0])
        sm.append(ma+4*bm(k))
        sh.append(ha+g[k])
        sn.append(nn+bn(k)//8)
        for c,d in zip(X,[du,ma-(conv(sm,m,k)>>BITS),ha-(conv(sh,h,k)>>BITS),nn-(conv(sn,n,k)>>BITS)]):
            c.append(d*dt//((k+1)*S))
    return list(map(P,X))

def dot(a,b):
    assert len(a)==len(b)
    return sum((x*y for x,y in zip(a,b)),P(0))
def transpose(A):
    return list(zip(*A))
def mm(A,B):
    cols=transpose(B)
    return [[dot(a,b) for b in cols] for a in A]
def mv(A,b):
    return [dot(a,b) for a in A]
def eye(n):
    return [[P(S*int(i==j)) for j in range(n)] for i in range(n)]
def plus(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def mag(A):
    return [[a.mag() for a in row] for row in A]
def major(A,B):
    return [[up(sum(x*y for x,y in zip(a,b))) for b in zip(*B)] for a in A]
def bound_exp(A):
    # Nonnegative matrix bound by exp(A/2^k) <= I + A/2^k + ... .
    k=0
    M=max(map(sum,A))
    while M*2>S<<k:
        k+=1
    B=[[up(x,1<<k) for x in a] for a in A]
    T=[[S*int(i==j) for j in range(4)] for i in range(4)]
    E=T
    for i in range(1,19):
        T=[[up(x,i) for x in a] for a in major(T,B)]
        E=[[x+y for x,y in zip(a,b)] for a,b in zip(E,T)]
    tail=up(2*S,(1<<19)*factorial(19))
    E=[[x+tail for x in a] for a in E]
    for _ in range(k):
        E=major(E,E)
    return E

def linear(A,C,identity):
    # Y'=A Y+C on [0,1].  C has five columns (four states and current).
    Y=[[[S*int(identity and i==j)] for j in range(5)] for i in range(4)]
    for i,row in enumerate(C):
        for j,z in enumerate(row):
            Y[i][j].extend([x*S for x in z.c[:N]]+[0]*(N-len(z.c)))
    for k in range(N):
        for i,row in enumerate(A):
            for l,z in enumerate(row):
                if not z.a:
                    continue
                a=z.c[:k+1][::-1]
                for j,v in enumerate(Y[l]):
                    Y[i][j][k+1]+=sum(x*y for x,y in zip(a,v))
            for v in Y[i]:
                v[k+1]//=S*(k+1)
    assert all(len(c)==N+1 and c[0]==S*int(identity and i==j)
               for i,row in enumerate(Y) for j,c in enumerate(row))
    Y=[[P(c) for c in row] for row in Y]
    D=plus(mm(A,Y),C)
    defect=[[(z.der()-b).mag() for z,b in zip(row,r)] for row,r in zip(Y,D)]
    return Y,defect

def mixed(H,w):
    B=[[P(0) for j in range(4)] for i in range(4)]
    for i,h in enumerate(H):
        for (j,k),a in h.items():
            B[i][j]+=a*w[k]
            if k!=j:
                B[i][k]+=a*w[j]
    return B

def compose(new,old):
    L,Q,C=new
    M,R,D=old
    return mm(L,M),plus(mm(Q,M),mm(L,R)),mm(C,D)

class Chain:
    def __init__(self):
        self.blocks=[]
    def add(self,z):
        level=0
        while self.blocks and self.blocks[-1][0]==level:
            z=compose(z,self.blocks.pop()[1])
            level+=1
        self.blocks.append((level,z))
    def total(self):
        z=self.blocks[0][1]
        for _,b in self.blocks[1:]:
            z=compose(b,z)
        return z

def enlarge(A,r):
    return [[z.inflate(e) for z,e in zip(row,b)] for row,b in zip(A,r)]

def step(X,J,dt,w,small,big):
    f,A,H=field(X,P(J))
    h=P(dt)
    A=[[h*a for a in row] for row in A]
    H=[{k:h*v for k,v in row.items()} for row in H]
    # Each third derivative is bounded by 10^9 on the real tube.
    H=[{k:v.inflate(up(4*big*10**9*dt)) for k,v in row.items()} for row in H]
    def pert(r):
        # Each state deviation ranges independently in [-r,r]/S.
        # A point vector would allow invalid cancellation across columns.
        bound=mag(mixed(H,[P(0,r) for _ in range(4)]))
        # Independent componentwise lower requirement on the majorant.
        for i,row in enumerate(H):
            for j in range(4):
                total=sum(a.mag() for pair,a in row.items() if j in pair)
                assert bound[i][j]*S>=r*total
        return bound
    DA=pert(big)
    E=bound_exp(mag(enlarge(A,DA)))
    defect=[[(b.der()-h*a).mag()] for b,a in zip(X,f)]
    err=major(E,defect)
    C=[[P(0)]*4+[P(dt*int(i==0))] for i in range(4)]
    Y,D=linear(A,C,True)
    def response(delta):
        R=major(delta,mag(Y))
        return major(E,[[a+b for a,b in zip(u,v)] for u,v in zip(D,R)])
    L=enlarge(Y,response(DA))
    center=enlarge(Y,response(pert(small)))
    B=mixed(H,mv(L,w))
    Z,D=linear(A,mm(B,L),False)
    R=major(DA,mag(Z))
    Q=enlarge(Z,major(E,[[a+b for a,b in zip(u,v)] for u,v in zip(D,R)]))
    def end(M):
        return [[z.end() for z in row] for row in M]
    return (end(L)+[eye(5)[4]],end(Q)+[[P(0)]*5],
            [row+[P(0,e[0])] for row,e in zip(end(center),err)]+eye(6)[4:]),E,defect

def system(X,J,L,Q,d,initial):
    f,A,_=field(X,J)
    w=mv(L[:4],d)
    F0=[x-y for x,y in zip(X,initial)]
    G=[a+b for a,b in zip(w,f)]
    R=plus(Q[:4],mm(A,L[:4]))
    R[0][4]+=1
    col=mv(A,G)
    col[0]+=d[4]  # extra current slope for the continuation test
    M=plus(L[:4],[[-z for z in row] for row in eye(5)[:4]])
    return F0+[a-b for a,b in zip(G,d)],[M[i][1:]+[f[i]]+[P(0)]*3 for i in range(4)]+[
        R[i][1:]+[col[i]]+M[i][1:4] for i in range(4)]

def inverse(M):
    n=len(M)
    B=[[F(x.c[0],S) for x in a]+[F(i==j) for j in range(n)] for i,a in enumerate(M)]
    for i in range(n):
        k=max(range(i,n),key=lambda j:abs(B[j][i]))
        B[i],B[k]=B[k],B[i]
        B[i]=[x/B[i][i] for x in B[i]]
        for j in range(n):
            if j!=i:
                B[j]=[x-B[j][i]*y for x,y in zip(B[j],B[i])]
    return [[P(int(x*S)) for x in a[n:]] for a in B]

def contract(M,f):
    R=inverse(M)
    B=plus(eye(len(M)),[[-z for z in row] for row in mm(R,M)])
    return mv(R,f),max(map(sum,mag(B)))

def spectrum(L,f):
    U=[[L[i][j]-f[i]*L[0][j]/f[0] for j in range(1,4)] for i in range(1,4)]
    tr=sum(U[i][i] for i in range(3))
    v=mm(U,U)
    t=tr-1
    p=(t*t+1-sum(v[i][i] for i in range(3)))/2
    print('remaining sum, product',t,p)
    assert t.mag()+p.mag()<S

def tube(X,x,dt,J,small,big,w,chain,r):
    assert len(X)==len(x)==4
    assert all(p.c[0]==a and p.r==0 for p,a in zip(X,x))
    b,E,defect=step(X,J,dt,w,small,big)
    if chain.blocks:
        L,Q,C=chain.total()
        errors=[row[5].mag() for row in C[:4]]
        spread=[up(sum(a.mag() for a in row[1:])*r) for row in L[:4]]
    else:
        errors=[0]*4
        spread=[0,r,r,r]
    for limit,rad,extra in [(small,errors,0),(big,[a+b for a,b in zip(errors,spread)],up(dt*r))]:
        y=[[e+z[0]+(extra if i==0 else 0)] for i,(e,z) in enumerate(zip(rad,defect))]
        worst=max(a[0] for a in major(E,y))
        assert worst<limit,('tube',x[0]/S,worst/S,limit/S)
    assert X[0].a+big<150*S
    assert all(z.a+big<2*S for z in X[1:])
    chain.add(b)
    return X

def advance_time(X,J,L,Q,d,r):
    # Time shift at fixed parameters, up to r in either direction.
    a=10**6*r
    b=10**12*r
    c=10**21*r
    Y=[z.inflate(a) for z in X]
    U=[[z.inflate(b) for z in row] for row in L[:4]]+[L[4]]
    V=[[z.inflate(c) for z in row] for row in Q[:4]]+[Q[4]]
    f,A,H=field(Y,J)
    DU=mm(A,U[:4])
    DU[0][4]+=1
    DV=plus(mm(A,V[:4]),mm(mixed(H,mv(U,d)),U[:4]))
    assert max(z.mag() for z in f)*r<a*S
    assert max(map(max,mag(DU)))*r<b*S
    assert max(map(max,mag(DV)))*r<c*S
    return Y,U,V

def chart(M,fc,db,r):
    """Validate (y,J,y_T,J_T) uniformly for fixed T in the whole range."""
    K=[row[:4] for row in M[:4]]
    D=[row[:4]+K[i%4] if i>=4 else row[:4]+[P(0)]*4
       for i,row in enumerate(M)]
    # Keep the time displacement correlated when applying preconditioning.
    R=inverse(D)
    tcol=mv(R,[row[4] for row in M])
    shift=mv(R,fc)
    E=plus(eye(8),[[-a for a in row] for row in mm(R,D)])
    row_sum=max(map(sum,mag(E)))
    bound=max(a.mag()*S+r*b.mag() for a,b in zip(shift,tcol))+row_sum*r
    print('uniform chart inclusion ratio',bound/(S*r))
    assert bound<S*r
    # The last four equations differentiate the first four. Solve once
    # more to bound the second time derivative everywhere on this chart.
    force=mv([row[:5] for row in M[4:]],db[1:]+[P(S)])
    k,e=contract(K,[-a for a in force])
    assert e<S
    curvature=k[3].inflate(up(e*max(a.mag() for a in k),S-e))
    assert curvature.c[0]-curvature.r>S//11
    return curvature

def prove(seed,scale):
    z=list(map(fix,seed))
    x=[50*S]+z[:3]
    J,T=z[3:5]
    assert 6*S<J<7*S and 19*S<T<20*S and len(z)==8 and S>10**40
    r=S//10**29
    small=S//10**36
    big=S//10**23
    d=list(map(P,[0]+z[5:]+[0]))
    db=[d[0]]+[a.inflate(r) for a in d[1:4]]+[P(0,r)]
    initial=list(map(P,x))
    chain=Chain()
    t=i=0
    rising=False
    w=db
    while t<T:
        f,A,_=field(list(map(P,x)),P(J))
        speed=abs(f[0].c[0])
        rate=max(abs(A[j][j].c[0]) for j in range(4))
        dt=min(T-t,int(scale*min(S//5,6*S*S//(5*rate),2*S*S//(speed+S))))
        assert dt>0
        while True:
            X=path(x,J,dt)
            if X[0].a-abs(x[0])<3*S and max(abs(b.c[-1]) for b in X)<S//10**49:
                break
            dt=dt*4//5
            assert dt>0
        X=tube(X,x,dt,J,small,big,w,chain,r)
        if 2*t<=T+r and abs(x[0]-50*S)<=X[0].a-abs(x[0])+big:
            v=field([a.inflate(big) for a in X],P(J,r))[0][0]
            assert abs(v.c[0])>v.mag()-abs(v.c[0])
            assert t==0 or v.c[0]<0 or rising
            rising=v.c[0]>0
        else:
            rising=False
        t+=dt
        x=[a.end().c[0] for a in X]
        L,Q,C=chain.total()
        w=mv(L,db)
        i+=1
        if i%100==0: print(i,t/S,C[0][5].r/S,L[0][1].r/S,flush=True)
    xc=[P(a,row[5].mag()) for a,row in zip(x,C)]
    fc,_=system(xc,P(J),[row[:5] for row in C],Q,d,initial)
    X=[a.inflate(up(sum(b.mag() for b in row[1:])*r)) for a,row in zip(xc,L)]
    Y,U,V=advance_time(X,P(J,r),L,Q,db,r)
    _,M=system(Y,P(J,r),U,V,db,initial)
    delta,q=contract(M,fc)
    print('steps',i,'residual',fc,'correction',delta,'contraction',q/S,flush=True)
    assert max(a.mag() for a in delta)*S+q*r<r*S//8
    curvature=chart(M,fc,db,r)
    f=field(Y,P(J,r))[0]
    assert f[0].c[0]>f[0].r
    spectrum(U,f)
    print('current curvature',curvature)
    assert curvature.c[0]>curvature.r
    normal_form(U,f,db[1:4],curvature)
    return F(J-r,S),F(J+r,S)

def positive(z):
    return z.c[0]>z.r

def rest():
    # A stable equilibrium for every current in a neighborhood of the fold.
    current=P(6260321*S,1000*S)/1000000
    def equilibrium(u):
        gates=[a[0]/(a[0]+b[0]) for a,b in rates(u)]
        return field([u]+gates,current)[:2]
    lo,hi=3881,3885
    assert positive(equilibrium(P(lo*S)/1000)[0][0])
    assert positive(-equilibrium(P(hi*S)/1000)[0][0])
    _,A=equilibrium(P((lo+hi)*S,(hi-lo)*S)/2000)
    def poly(indices):
        p=[P(S)]
        for j in indices:
            p=[x-y*A[j][j] for x,y in zip(p+[P(0)],[P(0)]+p)]
        return p
    c=poly(range(4))
    for j in range(1,4):
        for k,z in enumerate(poly([l for l in range(1,4) if l!=j])):
            c[k+2]-=A[0][j]*A[j][0]*z
    _,a,b,g,d=c
    h=a*b-g
    print('rest Hurwitz',a,h,h*g-a*a*d,d)
    assert all(positive(z) for z in (a,h,h*g-a*a*d,d))

def normal_form(L,f,v,curvature):
    W=[[L[i][j]-f[i]*L[0][j]/f[0]-int(i==j)
        for i in range(1,4)] for j in range(1,5)]
    a,b=W[:2]
    l=[a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]
    beta=dot(l,W[3])/dot(l,v)
    alpha=-beta*curvature/2
    print('quadratic and current coefficients',alpha,beta)
    assert positive(alpha) and positive(-beta)

SEED = (
    '0.504213528832068647334092973379903285620565908802636958450022',
    '0.287760894725578985191355540175962907271257761868956418780362',
    '0.484077947442343409300807328579763628830490153690286954941597',
    '6.26032127451372257217447626552849356827957595803744429021589',
    '19.8952407125219306254497932363610202677928528925743439686991',
    '0.0143093934104116693971886922811742935382324935503422238675486',
    '-0.0216205630237793421675270600081837517965990545338209185517403',
    '0.0124596778945306614256932372751150484980782268850952103508349',
)

if __name__=='__main__':
    rest()
    lo,hi=prove(SEED,F(38,100))
    den=10**28
    a,b=lo*den,hi*den
    ans=[str(F(a.numerator//a.denominator,den)),str(F(up(b.numerator,b.denominator),den))]
    assert F('6.2594')<F(ans[0])<=lo<hi<=F(ans[1])<F('6.2613')
    print(json.dumps({'interval':ans}))
