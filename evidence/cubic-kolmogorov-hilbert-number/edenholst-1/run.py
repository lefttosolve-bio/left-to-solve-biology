"""Ten separated cycles in a cubic Kolmogorov field, uniformly in ten coefficients.

The geometry and Newton seed come from mrcoven94 (#482, following #429).
Decimal is used only to propose trial polynomials. Acceptance uses exact integers
and fractions. See README.md for the two return-map arguments.
"""
from decimal import Decimal as D, getcontext
from math import comb, lcm
from fractions import Fraction as Q
import json
getcontext().prec=100

def add(out, row, scale=1, shift=0):
    for i,x in enumerate(row):
        out[shift+i]+=scale*x

def mul(A,B):
    r=[0]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        if x: add(r,B,x,i)
    return r

def parts(params):
    """Homogeneous terms of degrees 2 and 3 in (X,Y), by ascending Y power."""
    a,b,mu,p,q,r,s,t,u=params
    y=[a/b,1/b]
    def per(m,n,A,B,C):
        linear=[m+n*y[0],n*y[1]]
        quad=[A+B*y[0],B*y[1],0]
        add(quad,mul(y,y),C)
        return linear,quad
    P,H=per(a+mu,-b,p,q,r)
    W,J=per((1+a*a)/b,mu-a,s,t,u)
    F2=H[:]
    add(F2,P)
    F3=H+[0]
    G2=J[:]
    add(G2,mul(y,W))
    G3=mul(y,J)
    def mix(F,G):return [b*g-a*f for f,g in zip(F,G)]
    return [(F2,mix(F2,G2)),(F3,mix(F3,G3))]

def solve_rotation(d,rhs):
    # (-Y d_X + X d_Y) h = rhs + 2 L (X^2+Y^2)^(d/2), L=0 in odd degree.
    base=[0, rhs[0]]
    response=[int(d%2), 0 if d%2 else D(2)]
    for i in range(1,d):
        base.append((rhs[i]+(d-i+1)*base[i-1])/(i+1))
        v=2*comb(d//2,i//2) if d%2==0 and i%2==0 else 0
        response.append((D(v)+(d-i+1)*response[i-1])/(i+1))
    value=-(base[d-1]+rhs[d])/(response[d-1]+(2 if d%2==0 else 0))
    return [a+value*b for a,b in zip(base,response)],value

def lie(V,F,G):
    d=len(V)-1
    result=mul([(d-i)*x for i,x in enumerate(V[:-1])],F)
    add(result,mul([i*x for i,x in enumerate(V) if i],G))
    return result

def jets(params,N):
    """Suggest V and a scalar drift polynomial in V. No accuracy assumption."""
    field=parts(params)
    V={2:[D(1),D(0),D(1)]}
    L=[params[2]]
    # P[k,j] is homogeneous component j of V^k.
    P={}
    for d in range(3,N+1):
        rhs=[D(0)]*(d+1)
        for e,(F,G) in enumerate(field,1):
            if d-e>=2: add(rhs,lie(V[d-e],F,G),-1)
        n=d-2
        if n>=2:P[1,n]=V[n]
        for k in range(1,min(15,n//2)+1):
            if k>1:
                P[k,n]=row=[D(0)]*(n+1)
                for i in range(2,n-2*(k-1)+1):
                    add(row,mul(V[i],P[k-1,n-i]))
            if 2*k<n:
                add(rhs,P[k,n],2*L[k])
                add(rhs,P[k,n],2*L[k],2)
        V[d],v=solve_rotation(d,rhs)
        # Correct the trial polynomial once for the small linear dilation.
        add(rhs,V[d],-d*params[2])
        V[d],v=solve_rotation(d,rhs)
        if d%2==0:L.append(v)
    return V,L


if not __debug__: raise RuntimeError("Enable assertions")
nums = (
    159761518703304089175257212579293052451175022308678315122,
    771648150814419976382995014547056933268079223326208774683,
    415,
    -306944841950293167455359996609002921845267285451446958934,
    2901884527142584998639979711510237506118128683125361450555,
    -600918741244802355222637738328507325222465937438487027946,
    -2992718264903706790264773017902748975793797124732530788604,
    907152704447509699330023248918612774574262885998479771321,
    1341649533857248863305297816403714411285203334372582737569
)
params = [Q(t,10**57) for t in nums]
mu = params[2]
z0 = (1+params[0]**2)/params[1]
z1 = Q(1329004341908962650333230720974397624096133085705310227510,10**57)
rho = Q(1,4*10**57)
dz = abs(z1-z0)
assert dz < Q(1,2*10**57)
S = 10**90
N = 54

def norm(a):
    return sum(map(abs,a))

def residual():
    V,L=jets([D(t)/10**57 for t in nums],N)
    V={d:[round(x*S) for x in v] for d,v in V.items()}
    L=[round(x*S) for x in L[:16]]
    ff=parts(params)
    den=lcm(*(x.denominator for pair in ff for row in pair for x in row),mu.denominator)
    fields=[tuple([int(x*den) for x in row] for row in pair) for pair in ff]
    z=N-2
    # Compare dV/dt with 2 r^2 Q(V), retaining the whole residual.
    # e[d] starts with the exact Lie derivative, scaled by den*S.
    e={d:[0]*(d+1) for d in range(2,N+3)}
    for d in V:
        add(e[d],V[d],d*int(mu*den))
        add(e[d],lie(V[d],[0,-den],[den,0]))
        for i,(F,G) in enumerate(fields,1):
            add(e[d+i],lie(V[d],F,G))
    E=S**15
    for row in e.values():
        for i in range(len(row)): row[i]*=E
    power={0:[1]}
    major=[1]
    sizes=[0,0]+[norm(V[d]) for d in V]
    tail={}
    # power retains all degrees through z. major includes every degree,
    # including the tail, using coefficient 1-norms for V's components.
    for k,l in enumerate(L):
        if k:
            major=mul(major,sizes)
            tmp={}
            for d,A in power.items():
                for j in range(2,min(N,z-d)+1):
                    add(tmp.setdefault(d+j,[0]*(d+j+1)),mul(A,V[j]))
            power=tmp
        factor=2*den*l*S**(15-k)
        for d,A in power.items():
            add(e[d+2],A,-factor)
            add(e[d+2],A,-factor,2)
        for j in range(z+1,len(major)):
            tail[j]=tail.get(j,0)+abs(factor)*major[j]
    err=[tail.get(i,0)+norm(e.get(i+2,[])) for i in range(15*N+1)]
    return V,[Q(t,S) for t in L],ff,err,2*den*S**16

def ray(V,lo,hi,s,sign):
    """A rational point just inside the desired V-level on Y=0, X>0."""
    for _ in range(80):
        mid=(lo+hi)/2
        diff=sum(v[0]*mid**d for d,v in V.items())/(s*S)-1
        if Q(19,1000)<sign*diff<Q(1,50):
            return mid
        if diff < sign*Q(39,2000):
            lo=mid
        else:
            hi=mid
    raise AssertionError("section")

def local():
    V,L,fields,E,den=residual()
    assert mu > 0 and params[1]>0
    prev=0
    count=0
    for i in range(9):
        r=Q(1,5000)*Q(3,2)**i
        s=r*r
        R=r*Q(26,25)
        eps=sum(Q(norm(v),S)*R**(d-2) for d,v in V.items() if d>2)
        deps=sum(Q(d*norm(v),S)*R**(d-2) for d,v in V.items() if d>2)
        angle=sum((norm(F)+norm(G))*R**j for j,(F,G) in enumerate(fields,1))
        delta=Q(1,50)
        left,right=s*(1-delta),s*(1+delta)
        # use integer evaluation at a rational argument
        a,b=R.numerator,R.denominator
        m=len(E)-1
        tail=[c*a**j*b**(m-j) for j,c in enumerate(E)]
        bound=Q(sum(tail),den*b**m)
        deriv=Q(sum(j*c for j,c in enumerate(tail)),den*b**m)
        # Uniform changes in all linear and quadratic per-capita coefficients.
        alpha,beta=params[:2]
        K=max(1,(1+abs(alpha))/beta)
        change=rho*(1+K+R*(1+K+K*K))
        B=(1+abs(alpha))*(1+R)*change+beta*(1+K*R)*(change+dz)
        angle+=B
        d2=sum(Q(d*(d-2)*norm(v),S)*R**(d-2) for d,v in V.items() if d>2)
        bound+=B*(2+deps)/2
        deriv+=B*(2*(2+deps)+d2)/2
        shift=[sum(L[j]*comb(j,k)*s**j for j in range(k,len(L))) for k in range(len(L))]
        val=[abs(x)*delta**j for j,x in enumerate(shift)]
        gap=val[1]-(sum(val)-val[1])-bound
        slope=abs(shift[1])-sum(j*val[j] for j in range(2,len(L)))/delta
        jump=slope*(2-deps)*(1-delta)/(1+eps)
        cost=deriv+(2+2*angle/(1-angle))*(sum(val)+bound)
        lo=r*Q(24,25)
        assert prev < lo < R and R < Q(6,1000)
        prev=R
        assert eps<Q(1,20) and deps<Q(13,100) and angle<Q(3,50)
        assert (1+eps)*lo**2 < left < right < (1-eps)*R**2
        assert R*max(1,(1+abs(params[0]))/params[1]) < Q(1,100)
        inner=ray(V,lo,R,s,-1)
        outer=ray(V,lo,R,s,1)
        assert lo<inner<outer<R
        assert (-1)**(i+1)*shift[1]>0
        assert 4*gap>val[1]>0 and jump>10*cost>0
        print("shell",i+1,"gap percent >=",int(100*gap/val[1]),"slope ratio >=",int(jump/cost))
        print("  X interval",str(inner),str(outer))
        count+=1
    return count

class I:
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, y):
        if isinstance(y,I):
            return I(self.lo+y.lo,self.hi+y.hi)
        return I(self.lo+y,self.hi+y)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,y):
        return self + (-y)

    def __rsub__(self,y):
        return -self + y

    def __mul__(self,y):
        if isinstance(y,I):
            vals = (self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        else:
            vals = (self.lo*y,self.hi*y)
        return I(min(vals),max(vals))

    __rmul__ = __mul__

    def __abs__(self):
        return max(-self.lo,self.hi)

    def inv(self):
        assert self.lo>0
        return I(Q(1,self.hi),Q(1,self.lo))



M=96
T=10**30
a,b,mu,p,q,r,s,t,u=params
z=(1+a*a)/b
central=(mu+a,-b,p,q,r,z,mu-a,s,t,u)
den0=lcm(*(x.denominator for x in central))
cf=[int(x*den0) for x in central]

def turn(x,y,k):
    for _ in range(k):
        x,y=y,[-c for c in x]
    return x,y

def rhs(R,H,A,B):
    # Position is (36/25,49/50) + (R/T)*(A,B)/H.
    C=[h*T for h in H]
    X=mul(A,R)
    Y=mul(B,R)
    add(X,H,11*T//25)
    add(Y,H,-T//50)
    mon=(mul(X,C),mul(Y,C),mul(X,X),mul(X,Y),mul(Y,Y))
    def component(P,c):
        f=[0]*len(mon[2])
        for h,j in zip(c,mon): add(f,j,h)
        g=P[:]
        add(g,C)
        return mul(g,f)
    F=component(X,cf[:5])
    G=component(Y,cf[5:])
    U=mul(F,A)
    add(U,mul(G,B))
    V=mul(F,B)
    add(V,mul(G,A),-1)
    return [2*M*x for x in mul(R,U)],mul(H,V)

def arc(start,H,A,B,sign):
    """Construct and check one polynomial comparison arc, on 0 <= w <= 1."""
    R=[start]
    for i in range(9):
        num,den=rhs(R,H,A,B)
        term=num[i]-sum(j*R[j]*den[i-j+1] for j in range(1,i+1))
        assert den[0]>0
        R.append(term//((i+1)*den[0])+(sign*T//10**10 if i==0 else 0))
    # Recompute the complete residual, independent of the trial procedure.
    num,den=rhs(R,H,A,B)
    res=mul([i*v for i,v in enumerate(R) if i],den)
    add(res,num,-1)
    # Uniform perturbation of the exact polynomial barrier inequality.
    dR=sum(i*abs(x) for i,x in enumerate(R))
    allowance=(dR*2*M*M+2*M*norm(R))*den0*(2*M*M*T)**3*(4*M*M)*10*(rho+dz)
    assert sign*res[0] > norm(res[1:])+allowance
    return R

def value(poly,w):
    out=0
    for v in reversed(poly):out=w*out+v
    return out

def wedge(k,j,L,U,part,parts):
    """Bound orientation and integrated divergence throughout a tube slice."""
    h=I(Q(part,parts),Q(part+1,parts))
    lo,hi=value(L,h),value(U,h)
    assert lo.lo>0 and hi.hi<T*Q(3,10) and value([x-y for x,y in zip(U,L)],h).lo>0
    radius=I(Q(lo.lo,T),Q(hi.hi,T))
    v=(h+j)*Q(1,M)
    X,Y=1-v*v,-2*v
    for _ in range(k): X,Y=Y,-X
    fac=radius*(1+v*v).inv()
    x,y=Q(11,25)+fac*X,-Q(1,50)+fac*Y
    f=(1+x)*((mu+a)*x-b*y+p*x*x+q*x*y+r*y*y)
    g=(1+y)*(z*x+(mu-a)*y+s*x*x+t*x*y+u*y*y)
    D0=Y*f-X*g
    trace=(1+x)*(mu+a+2*p*x+q*y)+(1+y)*(mu-a+t*x+2*u*y)
    D0+=I(-40*(rho+dz),40*(rho+dz))
    trace+=I(-16*(rho+dz),16*(rho+dz))
    dt=Q(2,M)*radius*D0.inv()
    return ((trace*dt).lo*10**12)//parts

def outer():
    startL,startU=23950*T//100000,23964*T//100000
    lo,hi=startL,startU
    total=0
    for k in range(4):
        for j in range(M):
            H=[M*M+j*j,2*j,1]
            A,B=turn([M*M-j*j,-2*j,-1],[-2*M*j,-2*M,0],k)
            L=arc(lo,H,A,B,1)
            U=arc(hi,H,A,B,-1)
            for part in range(4):
                total+=wedge(k,j,L,U,part,4)
            lo,hi=sum(L),sum(U)
    print("outer inward and outward margins x 10^9 >=", (startL-lo)*10**9//T,
          (hi-startU)*10**9//T,"log multiplier x 10^6 >=",total//10**6)
    assert 0<lo<startL<startU<hi
    assert total>26*10**10
    return 1


if __name__=="__main__":
    count=local()+outer()
    assert count==10
    print(json.dumps({"interval":[str(count)]*2}))
