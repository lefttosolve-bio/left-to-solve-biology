"""Local fold certificate for hodgkin-huxley-fold-of-cycles.
Read README.md for the analytic estimates linking the checks.
Python 3.12, standard library only. No external data.
"""
# Candidate generation only. Decimal and the shooting seeds are untrusted.
from decimal import Decimal as D, getcontext
import json
import math
from fractions import Fraction as F

getcontext().prec=153
Q=1<<460

def show(x):return D(x)/Q
def dot(x,y,k):
    return sum(a*b for a,b in zip(x,y[k::-1]))
def parts():
    t=0
    # Unnormalized integer weights.
    for end,step in [(7000,200),(8800,100),(9400,50),(9700,25),(9900,20),(10600,10),(11800,20),(12700,15),(13400,35),(15000,100),(19600,200),(19895,148)]:
        while t<end:
            yield min(step,end-t)
            t+=step
def path(seed,T,N):
    U,M,H,B,J=[0,*seed]
    for dt in parts():
        d=T*dt//19895
        u,m,h,n=[U],[M],[H],[B]
        w=[0]
        E=[ [int((show(U-c*Q)/r).exp()*Q)] for c,r in [(25,-10),(0,-18),(0,-20),(0,-80)] ]
        E1,E2,E3,E4=E
        # exp((30-u)/10) and exp((10-u)/10) from exp((25-u)/10)
        c1=int(D('-1.5').exp()*Q); c2=int(D('.5').exp()*Q)
        am,bh,an=[],[],[]
        mm,mh,m3h,nn,n4=[],[],[],[],[]
        for k in range(N):
            if k:
                for e,r in zip(E,(-10,-18,-20,-80)):
                    e.append(dot(w[1:],e,k-1)//(r*k*Q))
            def divrate(z,ex,scale,fac):
                return ((z*Q - dot(fac,ex,k)*scale//Q)//(ex[0]*scale//Q-Q))
            am.append(divrate(((25*Q if not k else 0)-u[k])//10,E1,Q,am))
            an.append(divrate(((10*Q if not k else 0)-u[k])//100,E1,c1,an))
            bh.append(((Q*Q if not k else 0)-dot(bh,E1,k)*c2//Q)//(E1[0]*c2//Q+Q))
            mm.append(dot(m,m,k)//Q)
            mh.append(dot(m,h,k)//Q)
            m3h.append(dot(mm,mh,k)//Q)
            nn.append(dot(n,n,k)//Q)
            n4.append(dot(nn,nn,k)//Q)
            du=(J+31839*Q//10000 if not k else 0)-3*u[k]//10-120*(dot(m3h,u,k)//Q-115*m3h[k])-36*(dot(n4,u,k)//Q+12*n4[k])
            dm=am[k]-(dot(am,m,k)+4*dot(E2,m,k))//Q
            dh=7*(E3[k]-dot(E3,h,k)//Q)//100-dot(bh,h,k)//Q
            dn=an[k]-dot(an,n,k)//Q-dot(E4,n,k)//(8*Q)
            for x,r in zip((u,m,h,n),(du,dm,dh,dn)):
                x.append(r*d//((k+1)*Q))
            w.append((k+1)*u[-1])
        yield d,[u,m,h,n]
        U,M,H,B=map(sum,(u,m,h,n))
# Three shooting samples in fixed point units of 1/Q.
q = [150753818290462895080494701001848360617230125287387807572625105398642084204406201410441805033713106577818279299792059045063175110764305311, 1442782026862627821095841706865269477061759362726555933666516840995738405233026992666452399427702391707542459374808753520603827657345407888, 1121433978693567454013075263539299171602336747471013960463776280911080448348379996549575916715879309989286774415056174219953744690551435708, 18637799132562235148894517441357728777870108460168792178645486342564227568032348100607713587470131510571679080031061066040303056528666069054]
t = 59230746128562016753980911612402684639226829827282829943441566363800605594277081464028278465737197760899404896336041582698618901038473091134
r = [150753818290462895080494701593081524980232175695814682735460836521472418914260924071807867656469117285112306528162081077180223665481876475, 1442782026862627821095841041687480150288633516688616700276343824928658070040557577349380955950171561498047267668182793742660621932713103344, 1121433978693567454013075256329875981494384666718172439124758263875482185440214490759089993569635079723021676347521353371363537111929727161, 18637799132562235148894517441357728777870108461587863619910033088144387594551258610650146919859430790390772524645425549429786322425658580712]
s = [150753818290462895080494700410615196254228074878513784099611014587476301034677023614639370771105646644719514484619744289000945164818998271, 1442782026862627821095842372043058803834885208703081316474537843742641296994347911908724092819348167867173808701477408006220141916361761176, 1121433978693567454013075270748722361710288828249437717467695774299000376790708073675573731926081194426761741197046203926126265062008732169, 18637799132562235148894517441357728777870108461587777303299807585396615214550428095110087521114461845986610682575461104772280894473536582587]
H = 297713141471480582369003031710926657271251501337525477491298385584389852411247789394407854372357556453688328849926626

# All polynomial coefficients and norm errors are integers in units 1/S.
# The error is an l1 power series bound on the closed unit disk.
S=1<<288
N=80

def require(ok, *info):
    if not ok:
        raise ArithmeticError(info)

def ceildiv(x,y):
    return -(-x//y)

def norm(a):
    return sum(map(abs,a))

def product(a,b):
    # Ordinary (untruncated) convolution.
    if len(a)>len(b):
        a,b=b,a
    if len(a)==1:
        return [a[0]*v for v in b]
    return [sum(i*j for i,j in zip(a[max(0,k-len(b)+1):], b[min(k,len(b)-1)::-1])) for k in range(len(a)+len(b)-1)]

class P:
    def __init__(self,a,e=0):
        self.a=a
        self.e=e
    def size(self):
        return norm(self.a)+self.e
    def __neg__(self):
        return P([-x for x in self.a],self.e)
    def __add__(self,b):
        if isinstance(b,int):
            return P([self.a[0]+b*S]+self.a[1:],self.e)
        a,c=self.a,b.a
        return P([x+y for x,y in zip(a,c)]+a[len(c):]+c[len(a):],self.e+b.e)
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return -self+b
    def __mul__(self,b):
        if isinstance(b,int):
            return P([x*b for x in self.a],self.e*abs(b))
        c=product(self.a,b.a)
        err=self.e*b.size()+b.e*norm(self.a)+norm(c[N+1:])
        return P([v//S for v in c[:N+1]],ceildiv(err,S)+min(N+1,len(c)))
    __rmul__=__mul__
    def __truediv__(self,b):
        if isinstance(b,int):
            return P([v//b for v in self.a],ceildiv(self.e,abs(b))+len(self.a))
        # The residual and a Neumann bound certify this quotient.
        lower=abs(b.a[0])-norm(b.a[1:])-b.e
        require(lower>0,'quotient',b.a[0]/S,lower/S)
        q=[]
        for i in range(N+1):
            num=(self.a[i] if i<len(self.a) else 0)*S
            q.append((num-sum(x*y for x,y in zip(b.a[1:i+1],reversed(q))))//b.a[0])
        return P(q,ceildiv((self-P(q)*b).size()*S,lower))

one=P([S])
def exponential(x):
    # The scalar seed is certified by a finite series, using |x0|<=10.
    z=x.a[0]
    require(abs(z)<=10*S and x.e< S//100 and norm(x.a[1:])<S)
    v=S
    for k in range(180,0,-1):
        v=S+z*v//(k*S)
    # error <= e^10 ulps for all roundings + e^10 10^181/181! < 1 ulp for tail
    a=[v]
    dx=[k*y for k,y in enumerate(x.a) if k]
    for k in range(1,N+1):
        a.append(sum(i*j for i,j in zip(dx,reversed(a)))//(k*S))
    # Low coefficients of a' - x'a are smaller than k ulps by construction.
    tail=product(dx,a)[N:] if dx else []
    err=9*(30000+N*(N+1)//2+ceildiv(norm(tail),S))
    # variation of x due to input remainder
    return P(a,err+ceildiv(2*x.e*(norm(a)+err),S))

def rel(z,deriv):
    # (exp(z)-1)/z, analytically continued, and derivative wrt z
    if abs(z.a[0])>norm(z.a[1:])+z.e+S//20:
        E=exponential(z)
        g=(E-1)/z
        return g,(E-g)/z if deriv else None
    require(z.size()<=S,'rel',z.size()/S)
    g,dg=one,one
    for k in range(75,0,-1):
        if deriv:
            dg=(g+z*dg)/ (k+1) if k<75 else g/(k+1)
        g=1+z*g/(k+1)
    g.e+=1
    # When the derivative was skipped, dg still aliases the shared unit.
    if not deriv:
        return g,None
    dg.e+=1
    return g,dg

def field(x,j,deriv):
    u,m,h,n=x
    gm,dm=rel((25-u)/10,deriv)
    gn,dn=rel((10-u)/10,deriv)
    am=one/gm
    an=one/(10*gn)
    bm=4*exponential(-u/18)
    ah=7*exponential(-u/20)/100
    bh=one/(1+exponential((30-u)/10))
    bn=exponential(-u/80)/8
    m2,n2=m*m,n*n
    na=120*m2*m*h
    pot=36*n2*n2
    f=[j-na*(u-115)-pot*(u+12)-3*u/10+31839*one/10000,
       am*(1-m)-bm*m,ah*(1-h)-bh*h,an*(1-n)-bn*n]
    if not deriv:
        return f,None
    zero=P([0])
    # Jacobian for scaled variables u/100, m,h,n,J. Last row is zero.
    return f,[
        [-na-pot-3*one/10,360*m2*h*(115-u)/100,120*m2*m*(115-u)/100,-144*n2*n*(u+12)/100,one/100],
        [10*dm*am*am*(1-m)+100*bm*m/18,-am-bm,zero,zero,zero],
        [-5*ah*(1-h)-10*bh*(1-bh)*h,zero,-ah-bh,zero,zero],
        [100*dn*an*an*(1-n)+100*bn*n/80,zero,zero,-an-bn,zero]]


def pol(y):
    return P([v*S//Q for v in y],len(y))
# Enclose the transition matrix on a step by an approximate polynomial
# with a certified defect. Coordinates are (u/100, m,h,n,J).
W=1<<120
def identity(n):
    return [[W*int(i==j) for j in range(n)] for i in range(n)]
def variation(A,d):
    K=32
    B=[]
    for row in A:
        entries=[]
        for j,b in enumerate(row):
            if not b.size():
                continue
            v=pol([d])*b
            coef=[x*W//S for x in v.a[:K]]
            tail=ceildiv((norm(v.a[K:])+v.e)*W,S)+len(coef)
            entries.append((j,coef,tail))
        B.append(entries)
    L=max(sum(norm(c)+tail for j,c,tail in row) for row in B)
    require(L<=10*W,'local norm',L/W)
    growth=3**ceildiv(L,W)
    Y=[[ [x] for x in row] for row in identity(5)]
    for y in Y[4]: y.extend([0]*K)
    for k in range(K):
        for i,row in enumerate(B):
            for l in range(5):
                z=sum(sum(a*b for a,b in zip(c[:k+1],Y[j][l][k::-1])) for j,c,e in row)
                Y[i][l].append(z//((k+1)*W))
    maxerr=0
    for i,row in enumerate(B):
        err=0
        for j,c,e in row:
            for y in Y[j]:
                # count coefficient tail of truncated product, degrees >=K
                err+=e*norm(y)+sum(abs(a)*norm(y[K-k:]) for k,a in enumerate(c))
        maxerr=max(maxerr,ceildiv(err,W)+5*K*(K+1)//2)
    return [[sum(y) for y in row] for row in Y],growth,growth*maxerr

def multiply(a,b):
    cols=list(zip(*b))
    return [[sum(x*y for x,y in zip(r,c))//W for c in cols] for r in a]
def minus(a,b):
    return [[x-y for x,y in zip(u,v)] for u,v in zip(a,b)]
def mnorm(a):
    return max(map(norm,a))
def inverse(A):
    n=len(A)
    M=[[F(x,W) for x in row+r] for row,r in zip(A,identity(n))]
    for i in range(n):
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(n):
            if i!=j:
                M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
    return [[int(x*W) for x in row[n:]] for row in M]

def det(a):
    """Exact determinant on integer entries, dimension at most four."""
    if len(a)==1:
        return a[0][0]
    return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in a[1:]])
               for i,x in enumerate(a[0]))

def orientation(C):
    # C/W is the boundary impulse response at the first node. It
    # approximates the inverse of the frozen bordered shooting matrix.
    require(det(C)>0, 'border orientation')
    # inverse() supplies a proposal. Check the product including rounding.
    R=inverse(C)
    require(mnorm(R)<50*W)
    require(2*(mnorm(minus(multiply(R,C),identity(4)))+4)<W)
    require(100*501*F(1,10**18)<1)

def bounds(mats):
    I=identity(4)
    zero=[[0]*4 for _ in range(4)]
    count=len(mats)
    # Compute the final effect of each step impulse and an approximate
    # inverse of the bordered shooting derivative.
    R=identity(5)
    back=[]
    for A in reversed(mats):
        back.append([r[:4] for r in R[:4]])
        R=multiply(R,A)
    B=inverse([r[1:] for r in minus(R,identity(5))[:4]])
    bp=bi=br=0
    for k in range(-1,count):
        # k=-1 designates a boundary impulse, or an initial one in the IVP.
        init=multiply(B,I if k==-1 else minus(zero,back[count-1-k]))
        Y=[[0]*4]+init
        U=I if k==-1 else zero
        target=minus(Y[:4],minus(zero,I)) if k==-1 else Y[:4]
        bp=max(bp,mnorm(Y))
        bi=max(bi,mnorm(U))
        for i,A in enumerate(mats):
            Y=multiply(A[:4],Y)+[init[-1]]
            U=multiply([r[:4] for r in A[:4]],U)
            if i==k:
                Y=minus(Y[:4],minus(zero,I))+[init[-1]]
                U=minus(U,minus(zero,I))
            bp=max(bp,mnorm(Y))
            bi=max(bi,mnorm(U))
            if k==-1:
                require(mnorm(U)<9000*W)
        require(mnorm(U)<160*W)
        br=max(br,mnorm(minus(Y[:4],target)))
        if k==-1:
            orientation(init)
            mon=U

    require(bp<500*W and bi<20000*W and br*10**29<W)
    check_monodromy(mon)

def check_sample(X,J,d,central):
    f,A=field(list(map(pol,X)),pol([J]),central)
    for u,v in zip(X,f):
        # d = floor(Q dt T/19895). pol([d]) includes one ulp of S,
        # which also covers the exact step since S divides Q.
        defect=pol([k*y for k,y in enumerate(u) if k])-pol([d])*v
        require(defect.size()*10**75<S,'ODE residual')
    return A

def geometry(k,X):
    u=X[0]
    require(-15*Q<u[0]-norm(u[1:]) and u[0]+norm(u[1:])<100*Q)
    require(all(norm(y)<Q for y in X[1:]))
    # Rule out an earlier upward crossing. First and last steps
    # point up. Any other step near zero must point down or stay away.
    tail=sum(i*abs(x) for i,x in enumerate(u) if i>1)
    if k in (0,337):
        require(10*(u[1]-tail)>Q)
    elif abs(u[0])<=norm(u[1:])+Q//100:
        require(10*(u[1]+tail)<-Q or
                u[0]>Q//100 and u[1]>tail)

def interpolation(x,y,z,scale):
    a=norm([v-w for v,w in zip(y,z)])
    b=norm([v+w-2*u for u,v,w in zip(x,y,z)])
    require(5*a<=12*H*scale and Q*b<=4*H*H*scale)

def check_monodromy(M):
    # Two eigenvalues equal 1 by the fold argument. Bound sum and
    # product of the remaining two by trace and trace of the square.
    tr=sum(M[i][i] for i in range(4))
    tr2=sum(M[i][j]*M[j][i] for i in range(4) for j in range(4))
    sigma=tr-2*W
    twice_prod=tr*tr-tr2-2*W*W-4*sigma*W
    require(mnorm(M)<80*W and abs(sigma)*100<2*W and
            abs(twice_prod)*100<2*W*W,'spectrum')

def low(p):
    return p.a[0]-norm(p.a[1:])-p.e

def gates(u):
    am=one/rel((25-u)/10,False)[0]
    ah=7*exponential(-u/20)/100
    an=one/(10*rel((10-u)/10,False)[0])
    return [am/(am+4*exponential(-u/18)),
            ah/(ah+one/(1+exponential((30-u)/10))),
            an/(an+exponential(-u/80)/8)]

def test_rest(blocks=4):
    # Voltage in [3,5] mV covers the equilibrium for J in [6,6.5].
    for u,j,sign in [(3*one,6*one,1),(5*one,13*one/2,-1)]:
        rhs,_=field([u,*gates(u)],j,False)
        require(low(rhs[0]*sign)>0,'rest bracket')
    for k in range(blocks):
        u=3*one+(one*(2*k+1)+P([0,S]))/blocks
        _,A=field([u,*gates(u)],6*one,True)
        # det(z I - A) for the four-dimensional, fixed-current arrowhead.
        a,b,c,d=[-A[i][i] for i in range(4)]
        x,y,z=[A[0][i]*A[i][0] for i in range(1,4)]
        a1=a+b+c+d
        a2=a*(b+c+d)+b*(c+d)+c*d-x-y-z
        a3=a*(b*(c+d)+c*d)+b*c*d-x*(c+d)-y*(b+d)-z*(b+c)
        a4=a*b*c*d-x*c*d-y*b*d-z*b*c
        h2=a1*a2-a3
        h3=h2*a3-a1*a1*a4
        require(all(low(v)>0 for v in [a1,h2,h3,a4]),'rest Hurwitz',k)

def branch_checks(h,a,b):
    """Extra local consequences of the estimates in conclusion()."""
    center=F(t,Q)
    # The minimum lies within h/8 of the central period. Both half
    # intervals reach at least 10^(-47) above the minimum.
    m=F(8,100)-b
    require(m>0 and a<m*h/8)
    require(m*(3*h/8)**2/2>F(1,10**47))
    # Both numerator and denominator are positive for the frequency bounds.
    require(F(50263,1000)<1000/(center+h/2)
            <1000/(center-h/2)<F(50264,1000),'frequency')
    # Bounds for the section's cubic on the entire real period interval.
    delta=F(1,10**5)
    sigma=F(2,100)+4*delta
    p=F(1,100)+(5*4*delta+4*161*delta)/2+8*delta
    require(sigma<F(21,1000) and p<F(14,1000))
    require(center-h/2>19)
    require(sum(F(57,10)**k/math.factorial(k) for k in range(16))>200)
    require(sigma/4+(sigma+p)/2+F(1,200)<F(1,8))

def conclusion():
    # Exact scalar estimates in README.md. The disk radius is h in ms.
    h=F(H,Q)
    eps=F(1,10**50)
    du=F(1,10**15)
    require(F(6,5)*h+2*h*h+eps<F(13,10**23))
    require(4*400*2500*F(13,10**23)+20000*h/19<du)
    # Residual apart from the quadratic interpolation, per unit base time.
    remainder=500*(100*h)**3/(1-100*h)
    require(5*remainder+4*F(1,10**75)*110<F(26,10**58))
    K=27*(501*163+1)
    require(K*du<F(1,2))
    require(K*(F(26,10**58)+du*eps)+27*501*4*F(1,10**65)<eps)
    # Cauchy estimates and reduced Krawczyk inclusion.
    slope=F(abs(r[-1]-s[-1]),2*H)
    a=slope+eps/h
    b=8*eps/(h*h)
    require(10*a+max(1-10*(F(8,100)-b),10*(F(1,10)+b)-1)*h/2<h/2)
    # The initial value variational problem and its endpoint.
    require(27*(9001+20001*163*du*250000)<250000)
    impulse_error=338*(F(4,W)+20000*F(1,10**26))+F(1,10**29)
    require(impulse_error<F(1,10**18) and 161*impulse_error<F(1,10**16))
    require(F(1,10**16)+161*163*du*250000<F(1,10**5))
    branch_checks(h,a,b)
    # At the central node the interpolation error vanishes. The residual
    # estimates and contraction there yield a much smaller pointwise error.
    center_error=(K*110*F(1,10**75)+27*501*F(1,10**65))/(1-K*du)
    curvature=F(8,100)-b
    require(0<center_error<eps and curvature>0)
    # Strong convexity bounds the possible loss at the minimum by
    # max_s a|s| - curvature*s^2/2. All arithmetic here is rational.
    j0=F(q[-1],Q)
    loss=a*a/(2*curvature)
    scale=10**56
    lo=math.floor((j0-center_error-loss)*scale)
    hi=math.ceil((j0+center_error)*scale)
    require(6*scale<lo<hi<65*scale//10)
    return [f"{x//scale}.{x%scale:056d}" for x in (lo,hi)]

def certify():
    require(99*Q<10**24*H<=100*Q and 19895*Q<1000*t<19896*Q)
    require(6*Q<q[-1]<7*Q)
    require(abs(r[-1]-s[-1])*10**26<2*H)
    require(8*H**2<100*Q*(r[-1]+s[-1]-2*q[-1])<10*H**2)
    interpolation(q[-1:],r[-1:],s[-1:],1)
    test_rest()
    mats=[]
    sizes=list(parts())
    require(len(sizes)==338 and sum(sizes)==19895 and min(sizes)>=10 and max(sizes)<=200)
    trajectories=[path(a,T,N) for a,T in [(q,t),(r,t+H),(s,t-H)]]
    total=0
    previous=None
    for k,group in enumerate(zip(*trajectories,strict=True)):
        if previous is not None:
            require(previous==[[a[0] for a in X] for _,X in group])
        previous=[[sum(a) for a in X] for _,X in group]
        for (d,x),seed,T in zip(group,(q,r,s),(t,t+H,t-H)):
            require(d==T*sizes[k]//19895)
            if k==0:
                require([u[0] for u in x]==[0,*seed[:3]])
        (d,x),(dp,y),(dm,z)=group
        geometry(k,x)
        for i,triple in enumerate(zip(x,y,z)):
            interpolation(*triple,100 if i==0 else 1)
        A=check_sample(x,q[-1],d,True)
        check_sample(y,r[-1],dp,False)
        check_sample(z,s[-1],dm,False)
        M,g,e=variation(A,d)
        require(g<=27 and e*10**26<W)
        mats.append(M)
        total+=g*(d+1)
    require(len(mats)==338 and total<163*Q)
    for X,seed in zip((x,y,z),(q,r,s)):
        require(max(abs(sum(a)-v) for a,v in zip(X,[0,*seed]))*10**65<Q)
    bounds(mats)
    print(json.dumps({"interval":conclusion()}))

if __name__=='__main__':
    certify()
