"""Hodgkin-Huxley fold and charge splitting at E_L = 10.613 mV.
See README.md for the analytic argument. No external data or libraries.
"""
import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import factorial

def check(condition, *detail):
    if not condition:
        raise ArithmeticError(detail)

# Each sample has m,h,n,J at u=40 rising, with fixed period T.
T0 = F("19.89524071252193062544979323636102026779285289283256930218816067358899854582014120207330546064344226817013")
STARTS = [
    (F("0.426327569899182125383845252564605993634611669200120357280133387286766667679809232427617742076267871155709"),
     F("0.304799525364289910321269626166252273753636292553590512152455365411314221168191073604289470954745155415367"),
     F("0.472970852195862338905345742341166812956565339514769623940061671821064457362285512422438932596269994048143"),
     F("6.260321274513722572174476265528493568279575958036240027635624396173595688123611525971281287857383136096908")),
    (F("0.426327569899182125383845252564729603563723354769144810213011414877254912636787338657589470108229610710204"),
     F("0.304799525364289910321269626166032968080748617716503367505704264937495413875863933350280288955720075509251"),
     F("0.472970852195862338905345742341288847591000907902199557604146132015331834064317584391225805504760651261027"),
     F("6.260321274513722572174476265528493568279575958036240027635629162601694715689540356694280974625382400734835")),
    (F("0.426327569899182125383845252564482383705499983631095904347255754808463182627080565872777853451523695327496"),
     F("0.304799525364289910321269626166471579426523967390677656799205989853342594731477964205039051094370277682346"),
     F("0.472970852195862338905345742341044778322129771127339690275977493179247265748111684504604411888893801211173"),
     F("6.260321274513722572174476265528493568279575958036240027635629162601694715689540356694281006516827052215961")),
]

R = F(1, 10**29)
S = 10**110
N = 92

def mesh():
    # Units proportional to time, with extra resolution during the spike.
    t = 0
    for end, step in [(245,7),(600,10),(1700,20),(2400,14),(3000,20),
                      (3600,30),(5000,70),(17300,150),(18900,80),
                      (19400,40),(19650,25),(19895,7)]:
        while t < end:
            h = min(step,end-t)
            yield F(h,19895)
            t += h

def conv(x,y,k):
    return sum(a*b for a,b in zip(x, y[k::-1]))

def propose(start, current, duration):
    """Untrusted Taylor predictor. Return a polynomial in local time on [0,1]."""
    # Extra digits when generating the coefficients of a removable quotient.
    dist = min(abs(start[0]-c*S) for c in (10,25))
    precision = 132 if dist > 3*S else 320
    scale = 10**precision
    u,m,h,n = state = [[x*(scale//S)] for x in start]
    a,b,c,d,e,f = [[],[],[],[],[],[]]
    offsets = ((25,10),(0,18),(0,20),(30,10),(10,10),(0,80))
    with localcontext() as ctx:
        ctx.prec = precision+8
        exps = [[int(scale*((Decimal(z)-Decimal(u[0])/scale)/w).exp())]
                for z,w in offsets]
    du = []
    m2,m3,m3h,n2,n4 = [],[],[],[],[]
    for k in range(N):
        one = scale if k == 0 else 0
        if k:
            du.append(-k*u[k])
            for (_,w),exp in zip(offsets,exps):
                exp.append(conv(du,exp,k-1)//(w*k*scale))
        for j,lhs,rhs,sign in [(0,a,(25*one-u[k])//10,-1),
                               (3,d,one,1),(4,e,(10*one-u[k])//100,-1)]:
            exp = exps[j]
            lhs.append((rhs*scale-conv(lhs,exp,k))//(exp[0]+sign*scale))
        b.append(4*exps[1][k])
        c.append(7*exps[2][k]//100)
        f.append(exps[5][k]//8)
        for p,x,y in [(m2,m,m),(m3,m2,m),(m3h,m3,h),(n2,n,n),(n4,n2,n2)]:
            p.append(conv(x,y,k)//scale)
        sodium = 120*(115*m3h[k]-conv(m3h,u,k)//scale)
        potassium = 36*(12*n4[k]+conv(n4,u,k)//scale)
        rhs = [sodium-potassium-3*u[k]//10+int((current+F(31839,10000))*one)]
        for gate,alpha,beta in [(m,a,b),(h,c,d),(n,e,f)]:
            rhs.append(alpha[k]-(conv(gate,alpha,k)+conv(gate,beta,k))//scale)
        for row,value in zip(state,rhs):
            row.append(value*duration.numerator//((k+1)*duration.denominator))
    return [[v//(scale//S) for v in row] for row in state]

def up(x,y):
    return -(-x//y)

def size(x):
    return sum(map(abs,x))

class Ball:
    """Polynomial center and l1 error on |s| <= 1, both scaled by S."""
    def __init__(self,p,r=0):
        self.p = p
        self.r = r
        self.norm = size(p)+r

    def __neg__(self):
        return Ball([-x for x in self.p], self.r)

    def __add__(self,b):
        if isinstance(b,Ball):
            return Ball([x+y for x,y in zip(self.p,b.p)],self.r+b.r)
        a = self.p.copy()
        a[0] += int(S*b)
        return Ball(a,self.r+(S*b != int(S*b)))

    __radd__ = __add__

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return (-self)+b

    def __mul__(self,b):
        if not isinstance(b,Ball):
            if isinstance(b,int):
                return Ball([b*x for x in self.p],self.r*abs(b))
            a,d = b.numerator,b.denominator
            return Ball([x*a//d for x in self.p],up(self.r*abs(a),d)+N+1)
        # After the retained convolution, charge a triangle bound for all
        # discarded pairs. Also cover every product involving an input error.
        p,q = self.p,b.p
        v = [conv(p,q,k)//S for k in range(N+1)]
        e = self.r*b.norm+b.r*(self.norm-self.r)
        tail = 0
        for i in range(1,N+1):
            tail += abs(q[-i])
            e += abs(p[i])*tail
        return Ball(v,up(e,S)+N+1)

    __rmul__ = __mul__

    def divide(self,num):
        lower = 2*abs(self.p[0])-self.norm
        check(lower>0, 'divisor',lower)
        z = [num.p[0]*S//self.p[0]]
        a = self.p[1:]
        for k in range(N):
            z.append((num.p[k+1]*S-conv(z,a,k))//self.p[0])
        return Ball(z,up((self*Ball(z)-num).norm*S,lower))

    def reciprocal(self):
        return self.divide(Ball([S]+[0]*N))

    def integral(self):
        return sum(x//(k+1) for k,x in enumerate(self.p)),self.r+N+1

def exp_ball(z):
    # Constant term by Horner. The rest by a differential residual.
    a = z.p[0]
    check(abs(a)<=10*S and z.r*2<S)
    v = S
    for i in range(210,0,-1):
        v = S+v*a//(i*S)
    p = [v]
    dz = [(i+1)*x for i,x in enumerate(z.p[1:])]+[0]
    for i in range(N):
        p.append(conv(dz,p,i)//((i+1)*S))
    dp = [(i+1)*x for i,x in enumerate(p[1:])]+[0]
    defect = (Ball(dp)-Ball(p)*Ball(dz)).norm
    growth = 3**up(size(z.p[1:]),S)
    err = growth*(defect+3**10+1)
    return Ball(p,err+up(2*z.r*(size(p)+err),S))

def phi(z,grad):
    """Return 1/g and its derivative in z, g = integral_0^1 exp(sz) ds."""
    e = exp_ball(z)
    den = e-1
    if 2*abs(den.p[0])-den.norm > S//1000:
        w = den.divide(z)
        return w, den.divide(1-e*w) if grad else None
    else:
        check(z.norm<=2*S,'near singularity')
        # g = sum z^k/(k+1)!, g' = sum (k+1) z^k/(k+2)!
        def series(j):
            v = Ball([0]*(N+1),1)
            for k in range(100,-1,-1):
                v = z*v+F(1+j*k,factorial(k+1+j))
            return v
        g = series(0)
        if grad:
            gp = series(1)
    w = g.reciprocal()
    return w, -gp*w*w if grad else None

def rates_at(u,grad):
    a,da = phi((25-u)*F(1,10),grad)
    e,de = phi((10-u)*F(1,10),grad)
    b = 4*exp_ball(u*F(-1,18))
    c = F(7,100)*exp_ball(u*F(-1,20))
    d = (1+exp_ball((30-u)*F(1,10))).reciprocal()
    f = exp_ball(u*F(-1,80))*F(1,8)
    e = e*F(1,10)
    return a,b,c,d,e,f,da,de

def model(state,current,grad):
    u,m,h,n = state
    a,b,c,d,e,f,da,de = rates_at(u,grad)
    m2,n2 = m*m,n*n
    na,k = 120*m2*m*h,36*n2*n2
    q1,q2,q3 = na*(115-u),k*(12+u),(u-F(10613,1000))*F(3,10)
    rhs = [q1-q2-q3+current,a-(a+b)*m,c-(c+d)*h,e-(e+f)*n]
    jac = None
    if grad:
        # Variations in (u/100,m,h,n,J), current constant.
        jac = [[-na-k-F(3,10), 360*m2*h*(115-u)*F(1,100),
                120*m2*m*(115-u)*F(1,100),-144*n2*n*(12+u)*F(1,100),
                Ball([S//100]+[0]*N)],
               [-10*da*(1-m)+F(50,9)*b*m,-a-b,None,None,None],
               [-5*c*(1-h)-10*d*(1-d)*h,None,-c-d,None,None],
               [-de*(1-n)+F(5,4)*f*n,None,None,-e-f,None]]
    return rhs,(q1,q2,q3),jac

def slab(state,current,dt,grad):
    rhs,charges,jac = model([Ball(row) for row in state],current,grad)
    for row,rate in zip(state,rhs):
        lhs = Ball([j*row[j] for j in range(1,N+1)]+[0])
        check((lhs-dt*rate).norm <= S//10**87,'ODE defect',(lhs-dt*rate).norm)
    iq = []
    for q in charges:
        value,err = (q*dt).integral()
        check(err <= S//10**84,'charge quadrature')
        iq.append(value)
    return iq,jac

# A validated linear time step along the central polynomial.
W = 10**42
L = 40
I5 = [[W*int(i==j) for j in range(5)] for i in range(5)]

def transition(jac,dt):
    """Approximate the homogeneous propagator, checking its differential defect."""
    a = []
    for row in jac:
        r = []
        for j,x in enumerate(row):
            if x is None:
                continue
            v = dt*x
            coeff = [k*W//S for k in v.p[:L+1]]
            err = L+1+up((v.r+size(v.p[L+1:]))*W,S)
            r.append((j,coeff,err))
        check(sum(size(c)+e for _,c,e in r) <= 3*W,'local growth')
        a.append(r)
    M = []
    for unit in I5:
        y = [[v] for v in unit]
        y[4] += [0]*L
        for k in range(L):
            vals = [sum(conv(y[j],c,k) for j,c,_ in row)//((k+1)*W) for row in a]
            for poly,v in zip(y,vals):
                poly.append(v)
        # Degrees < L: each division costs <1 unit before differentiation.
        # Degrees >= L: account for every omitted pair in A(s)Y(s).
        for row in a:
            rem = W*L*(L+1)//2
            for j,c,e in row:
                rem += e*size(y[j])
                tail = 0
                for k,ck in enumerate(c):
                    tail += abs(y[j][L-k])
                    rem += abs(ck)*tail
            check(rem*27*5*10**26 <= W*W,'propagator defect',rem)
        M.append(list(map(sum,y)))
    return list(zip(*M))

def multiply(a,b):
    cols = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col))//W for col in cols] for row in a]

def norm(a):
    return max(map(size,a))

def det(a):
    if not a:
        return 1
    return sum((-1)**j*v*det([row[:j]+row[j+1:] for row in a[1:]])
               for j,v in enumerate(a[0]))

def inverse(a):
    d = det(a)
    check(d>0,'orientation')
    return [[F((-1)**(i+j)*det([row[:i]+row[i+1:] for row in a[:j]+a[j+1:]]),d)*W
             for j in range(4)] for i in range(4)]

def linear_bounds(mats):
    # All forward products, including the identity. Each product is
    # accumulated from its own initial time to handle strong contraction.
    check(len(mats)<=450)
    suffix = [I5]
    peak = W
    for i in range(len(mats)-1,-1,-1):
        z = I5
        for a in mats[i:]:
            z = multiply(a,z)
            peak = max(peak,norm(z))
        suffix.append(z)
    B = [[z[i][j]-I5[i][j] for j in range(1,5)] for i in range(4)]
    check(peak<=12000*W)
    inv = inverse(B)
    check(norm(inv)<6)
    # Build a right inverse for the periodic recurrence, one unit impulse
    # per mesh node (including the terminal boundary condition).
    start = [[0]*4]+[[-int(W*v) for v in row] for row in inv]
    green = 0
    for j,tail in enumerate(reversed(suffix[:-1]),1):
        y0 = multiply(start,[row[:4] for row in tail[:4]])
        y = y0
        green = max(green,norm(y))
        for k,a in enumerate(mats,1):
            y = multiply(a,y)
            if k==j:
                for l in range(4):
                    y[l][l] += W
            green = max(green,norm(y))
        check(norm([[a-b for a,b in zip(r,s)] for r,s in zip(y,y0)])*10**23<W)
    print('node response upper bound',up(green,W),flush=True)
    check(green < 1000*W)
    m = [[F(v,W) for v in row[:4]] for row in z[:4]]
    t = sum(m[i][i] for i in range(4))
    u = sum(m[i][j]*m[j][i] for i in range(4) for j in range(4))
    check(norm(m)<130 and abs(t-2)<F(1,10**9) and abs((t*t-u)/2-1-2*(t-2))<F(1,10**9))

def geometry(idx,rows,count):
    # Enclose the entire central trajectory, including both endpoints.
    u = rows[0]
    check(-14*S < u[0]-size(u[1:]) and u[0]+size(u[1:]) < 99*S)
    check(all(size(row)<S for row in rows[1:]))
    if idx==0 or idx==count-1 or abs(2*u[0]+u[1]-80*S)<=abs(u[1])+2*size(u[2:])+S//50:
        sign = 1 if idx in (0,count-1) else -1
        check(sign*u[1] > sum(k*abs(v) for k,v in enumerate(u[2:],2))+S//100,
              'section crossing',idx,u[0])

def sample_paths():
    parts = list(mesh())
    check(sum(parts)==1 and 19<T0<20)
    periods = (T0,T0+R,T0-R)
    currents = [x[3] for x in STARTS]
    check(all(6<x<F(13,2) for x in currents))
    initial = [[40*S]+[int(v*S) for v in x[:3]] for x in STARTS]
    coords = initial
    totals = [[0]*3 for _ in STARTS]
    mats = []
    for i,part in enumerate(parts):
        dt = part*T0
        check(F(1,1000)<dt<1)
        samples = []
        for j,(x,J,T) in enumerate(zip(coords,currents,periods)):
            state = propose(x,J,part*T)
            q,jac = slab(state,J,part*T,j==0)
            if j==0:
                geometry(i,state,len(parts))
                mats.append(transition(jac,dt))
            samples.append(state)
            totals[j] = [a+b for a,b in zip(totals[j],q)]
        for scale,(a,b,c) in zip((100,1,1,1),zip(*samples)):
            check(size([v-w for v,w in zip(b,c)]) <= 2*R*scale*S*2,'linear',i)
            check(size([v+w-2*u for u,v,w in zip(a,b,c)]) <= 2*R*R*scale*S*10,'quadratic',i)
        coords = [list(map(sum,s)) for s in samples]
    for x,y in zip(coords,initial):
        check(max(abs(a-b) for a,b in zip(x,y))<=S//10**93,'boundary')
    print('validated slabs',len(parts),flush=True)
    linear_bounds(mats)
    return [[F(x,S) for x in row] for row in totals]

def quadratic(v0,plus,minus):
    return v0,(plus-minus)/(2*R),(plus+minus-2*v0)/(2*R**2)

def rest():
    # One resting equilibrium for every current between 6.2603 and 6.2604.
    def lower(x):
        return x.p[0]-(x.norm-abs(x.p[0]))
    def at(center,tolerance,J):
        u = Ball([center*S//10000,tolerance*S//10000]+[0]*(N-1))
        a,b,c,d,e,f,_,_ = rates_at(u,False)
        gates = [r*(r+s).reciprocal() for r,s in [(a,b),(c,d),(e,f)]]
        rhs,_,jac = model([u]+gates,J,True)
        return rhs[0],jac
    check(lower(at(38828,0,F('6.2603'))[0])>0)
    check(lower(-at(38832,0,F('6.2604'))[0])>0)
    _,A = at(38830,2,0)
    p,q,r,s = [-row[i] for i,row in enumerate(A)]
    x,y,z = [A[i][0]*A[0][i] for i in range(1,4)]
    a1 = p+q+r+s
    a2 = p*q+r*s+(p+q)*(r+s)-x-y-z
    a3 = p*q*(r+s)+r*s*(p+q)-x*(r+s)-y*(q+s)-z*(q+r)
    a4 = p*q*r*s-x*r*s-y*q*s-z*q*r
    h2 = a1*a2-a3
    check(all(lower(v)>0 for v in (a1,h2,h2*a3-a1*a1*a4,a4)),'resting stability')

def enclosure(charges):
    # Uniform constants proved in README.md. The three interpolation nodes
    # include zero, where a much smaller residual can be used.
    K = 15_000_000
    B = 28_000
    eta = F(1,10**21)
    eps = F(5,10**70)
    J,s,c = quadratic(*(q[3] for q in STARTS))
    check(abs(s)<F(1,10**59) and 0<c<1)
    z = R*200
    tail = 5*z**3/(1-z)
    residual = F(4,10**84)+500*tail
    check(K*(residual+eta*eps)+B*F(4,10**93)<eps and K*eta<F(1,2))
    a = abs(s)+eps/R
    low,high = 2*c-8*eps/R**2,2*c+8*eps/R**2
    check(F('0.0953285619')<low<high<F('0.0953285621'))
    check(10*a+max(abs(1-10*low),abs(1-10*high))*R/2<R/2)
    shift = a/low
    check(shift<F(1,10**39) and low*(R/2-shift)**2/2>F(1,10**60))
    err0 = (K*F(1,10**84)+B*F(1,10**93))/(1-K*eta)
    left,right = J-err0-a*a/(2*low),J+err0
    check(6<left<right<F(13,2))

    # Q(T) is integrated over a complete orbit, including the changing
    # integration time. Test the leading sqrt(J-J*) terms by squaring.
    eq = 10**9*eps+10**6*tail+F(4*450,10**84)
    check(eq<F(1,10**60))
    targets = [
        ('Na inward','1197.495594724956','-19.748714073602','90.4570246','90.4570249'),
        ('K outward','1340.646688745283','-12.453953788537','57.0440991','57.0440994'),
        ('leak outward','-18.600495326154','-1.034439010552','4.7381452','4.7381453')]
    for samples,(name,value,deriv,lo,hi) in zip(zip(*charges),targets):
        q,b,d = quadratic(*samples)
        qerr = eq+shift*(abs(b)+abs(d)*shift)
        berr = 2*eq/R+2*abs(d)*shift
        check(abs(q-F(value))+qerr<F(1,10**12),name,'charge')
        check(abs(b-F(deriv))+berr<F(1,10**12),name,'slope')
        check(b+berr<0 and 0<F(lo)<F(hi))
        check(F(lo)**2*high < 2*(b+berr)**2 and 2*(b-berr)**2 < F(hi)**2*low)
        print(name, 'charge',value,'dQ/dT',deriv,'stable branch coefficient',lo,hi)
    for row,dt,x in zip(charges,(T0,T0+R,T0-R),STARTS):
        check(abs(row[1]+row[2]-row[0]-x[3]*dt)<F(1,10**80),'charge balance')
    grid = 10**76
    def decimal_out(x):
        return str(x//grid)+'.'+str(x%grid).zfill(76)
    return [decimal_out(int(grid*left)),decimal_out(-((-grid*right)//1))]

if __name__ == '__main__':
    rest()
    print(json.dumps({'interval':enclosure(sample_paths())}))
