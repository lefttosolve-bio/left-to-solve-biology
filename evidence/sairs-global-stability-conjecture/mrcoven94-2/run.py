"""Exact SAIRS certificate for mrcoven94-2. Mathematical details in README.md."""
import json
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

if not __debug__:
    raise SystemExit("Optimization disabled for this verifier. Remove -O or -OO.")


# Coordinate order: mu, nu, gamma, alpha, delta_A, delta_I, beta_A, beta_I.
def box(*args):
    return tuple(tuple(map(F, s.split())) for s in args)


BOXES = {
    "Harbor": box("70 140", "31 49", "30 50", "340 850",
                  "1 30", "350 550", "551 720", "800 950"),
    "Broad": box("1 12", "1 20", "32 45", "360 1000",
                 "1 55", "500 600", "610 850", "830 1000"),
    "Upper": box("1 20", "2 25", "46 60", "500 1000",
                 "5 100", "500 700", "710 940", "900 1000"),
    "Unequal": box("1 5", "1 25", "30 40", "320 1000",
                   "1 60", "400 510", "520 1000", "1010 1700"),
    "Large": box("5 70", "5 130", "185 300", "2500 5000",
                 "5 600", "2900 3800", "3900 5000", "4700 6500"),
    "UpperDA": box("1 2", "1 6", "22 24", "500 2000",
                   "2300 3000", "200 250", "260 500", "4500 5500"),
    "HighQ": box("1 20", "100 180", "10 40", "600 1000",
                 "1 15", "450 650", "660 1000", "16000 200000"),
    "LowQ": box("1 5", "1 3", "10 20", "50 120",
                "140 200", "370 490", "500 700", "1 10"),
    "Core100": box("1 2", "1 2", "4 6", "50 100",
                   "1 9", "50 65", "66 90", "92 100"),
    "FastA": box("1 4", "1 6", "18 25", "2000 5000",
                 "1 30", "200 300", "310 750", "850 1500"),
    "Near": box("1/10000000000000 101/1000000000000000", "1/1000000 10000001/10000000000000", "1/1000000 10000001/10000000000000", "1 10000001/10000000",
                "1/20 500001/10000000", "2 20000001/10000000", "2050001/1000000 20500011/10000000", "1/10 1000001/10000000"),
    "Deep": box("1/1000000000000 1/10000000000", "1/1000000000000 1/10000000000", "1/1000000000 1/10000000", "10 100",
                "1/10000000000 1/100", "1 2", "3 6", "8 11"),
    "Witness": box("1/10000000 1/100000", "1/10000000 1/100000", "1/200 1/50", "9/10 6/5",
                   "1/10000 1/100", "9/10 6/5", "3/2 3", "7 10"),
    "Vaccination": box("1 60", "270 450", "10 120", "1800 5000",
                       "1 40", "1200 2600", "2800 5600", "160000 500000"),
}


# Old finite regions from mrcoven94-1, for comparisons only.
Z = "1/10000000000 "
SLOW = Z+"1/100000"
TINY = Z+"1/100000000"
PR442 = {
    "Core": box(Z+"12", Z+"12", "2 30", Z+"1/4", Z+"1/4", "1/2 1", "100 12000", Z+"8192"),
    "Turnover": box("10 12", Z+"12", "2 20", Z+"1/25", Z+"1/25", "1/10 1/5", "50 100", Z+"8192"),
    "Fast": box(Z+"1", Z+"1", "24 60", "110 120", Z+"50", "1/10 3", "512 1024", "2048 8192"),
    "Middle": box("1/100 2", "1/100 2", "5 12", "1 6", Z+"3", "1/2 3", "4 16", "128 512"),
    "Edge": box(Z+"1/1000", Z+"1/1000", "2 8", "1/2 2", Z+"1", "1/2 1", "101/100 2", "16 1000"),
    "Threshold": box("1 1000001/1000000", Z+"1/1000000", Z+"1/1000000", "1/4 250001/1000000",
                     "1/4 250001/1000000", "1 11/10", "150001/100000 75001/50000", Z+"1/100000"),
    "Vaccination": box("1/1000 1/100", "2 12", "1/100 1/10", "1/2 6", "1/100 2",
                       "1/10 1", "2 10", "16384 65536"),
    "Gap": box(SLOW,SLOW,"1/1000000 1/100000","1/2 1","9/10 6/5","9/10 6/5","13/10 4","128 512"),
    "Deep": box(TINY,TINY,TINY,"1/2 1","9/10 6/5","9/10 6/5","13/10 4","1024 65536"),
    "Wide": box(Z+"1/10000", Z+"1/10000", "1/100000 1/500", "1/2 1",
                "9/10 6/5","9/10 6/5","13/10 4","512 65536"),
    "SmallDA": box(Z+"1/200", Z+"1/200", "1/200 1/20", "1/2 10",Z+"4/5","4/5 6/5","121/100 10","256 65536"),
    "Slow": box(Z+"1/200", Z+"1/200", "1/500 1/20", "1/2 10","4/5 6/5","4/5 6/5","121/100 10","256 65536"),
}


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


# Adapted via mrcoven94-1 (#442) from ryouiki-1 (#3288). No evaluation at test points.
class Poly:
    """Sparse polynomial over Q. A monomial is a sorted tuple of variable names."""

    def __init__(self, terms):
        self.terms = {m: c for m, c in terms.items() if c}

    @staticmethod
    def coerce(v):
        if isinstance(v, Poly):
            return v
        if not isinstance(v, (int, F)):
            raise TypeError(v)
        return Poly({(): F(v)})

    def __add__(self, other):
        out = self.terms.copy()
        for m, c in self.coerce(other).terms.items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for (m, c), (n, d) in product(self.terms.items(), self.coerce(other).terms.items()):
            k = tuple(sorted(m + n))
            out[k] = out.get(k, 0) + c * d
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError(n)
        result = self.coerce(1)
        for _ in range(n):
            result *= self
        return result


def variables(names):
    return [Poly({(name,): F(1)}) for name in names.split()]


def check(label, lhs, rhs):
    diff = Poly.coerce(lhs) - rhs
    if diff.terms:
        raise ArithmeticError((label, diff.terms))
    print("ok", label)


def model():
    S,A,I,R,u,n,g,x,y,z,p,q = variables("S A I R mu nu g alpha da di p q")
    a,b,m = x+y+u,z+u,u+n+g
    lam = p*A+q*I
    ds = u+g*R-(u+n+lam)*S
    da,di,dr = lam*S-a*A,x*A-b*I,y*A+z*I+n*S-(u+g)*R
    check("total", ds+da+di+dr, u*(1-S-A-I-R))
    check("reduction", ds-g*(S+A+I+R-1), u+g-m*S-lam*S-g*(A+I))
    check("equilibrium A pivot", b*da, (S*(p*b+q*x)-a*b)*A-q*S*di)
    check("equilibrium S pivot", b*(ds+da-g*(S+A+I+R-1)),
          b*(u+g-m*S)-(b*(a+g)+g*x)*A+g*di)
    den = p*b+q*x
    check("S* monotone in mu", (a+b)*den-p*a*b, p*b*b+q*x*(a+b))
    check("coordinate margin", m*(a+g+b)-b*(a+g)-g*x,
          u*u+n*(z+2*u+g)+g*(g+2*u)+g*y+(x+y)*(n-z))
    # At equilibrium t = p S*, kappa = q S*/b, a = t + alpha kappa.
    L,kap,T = variables("lambdaStar kappa T")
    t = a-x*kap
    ell = b+x*kap
    C,D = a+b+g,b*(a+g)+x*g
    # det(T Id - J) by expansion down the first column.
    det = (T+m+L)*((T+x*kap)*(T+b)-kap*b*x)+L*((t+g)*(T+b)+(kap*b+g)*x)
    c1,c2,c3 = m+ell+L,m*ell+C*L,D*L
    check("endemic polynomial", det, T**3+c1*T*T+c2*T+c3)
    rh = c1*c2-c3
    check("Routh Hurwitz", rh, (m+ell)*m*ell+C*L**2
          +L*(m*ell+(u+n+x*kap)*C+b*b+g*(y+u+b+g)))
    for i,P in enumerate((c1,c2,c3,rh)):
        require(P.terms and min(P.terms.values())>0, ("positive coefficients",i))
    require(len(rh.terms)==52, "determinant term count")
    check("force transformation", x*lam, p*di+(p*b+x*q)*I)
    check("acceleration", x*da-b*di, S*x*lam-(a+b)*di-a*b*I)
    check("susceptible transformation", x*(ds-g*(S+A+I+R-1)),
          x*(u+g-m*S)-S*x*lam-g*(di+(b+x)*I))


def storage():
    # j = 1/h, X = p h (S-S*), r = v/I. H = 1+r/h.
    a,b,g,k,j,r,X,I = variables("a b g k j r X I")
    ell,H = a+b-a*b*j,1+j*r
    v = I*r
    vd = I*((X+a*b)*H-(a+b)*r-a*b)
    check("velocity", vd, I*H*X-ell*v)
    check("log growth", vd-r*v, I*(H*X-r*(r+ell)))
    check("entry barrier", H*X-r*(r+ell), (X+a*b)*H-(r+a)*(r+b))
    D,J = a*b+g*k,g*(1-k*j)
    check("feedback", (X+a*b)*H+g*(r+k), D*H+J*r+X*H)
    # Multiply first two storage derivatives by (p h)^2 w. invE = 1/E.
    invE,P,L,d = variables("invE ph L alphaM")
    w = 1+invE*X
    dsP = d*(L-X)-P*I*((X+a*b)*H+g*(r+k))
    check("susceptible and linear terms", X*dsP+P*w*D*(vd+ell*v),
          d*(L-X)*X-P*I*((1-D*invE)*H*X**2+J*r*X))
    check("kinetic quotient rule", 2*v*vd*(v+ell*I)-v*v*(vd+ell*v),
          I**3*(H*r*(r+2*ell)*X-2*ell*r*r*(r+ell)))
    # f(X) = X(1-X/L)/(1+X/E). Independent variables from here.
    T,iL = variables("T invL")
    fnum = lambda t: t*(1-iL*t)
    W = 1+invE*T
    fp = (1-2*iL*T)*W-invE*fnum(T)
    check("supporting tangent", fnum(T)*W*w+fp*(X-T)*w-fnum(X)*W*W,
          (iL+invE)*(X-T)**2)
    # T = r (r+ell)/H. Multiply [ell*r*(1+T/E)-fnum(T)] by H^2.
    N = r*(r+ell)
    check("angular gap", ell*r*H*(H+invE*N)-N*(H-iL*N),
          r*r*(H*(invE*ell*(r+ell)-(1-j*ell))+iL*(r+ell)**2))
    n,M = variables("n M")
    ell = M+n*(1-M*j)
    check("threshold factor", ell*(ell-n)-2*M*n*(1-j*ell),
          (1-n*j)*M*(M-n+n*M*j))
    check("ell upper", 1-j*ell, (1-j*M)*(1-j*n))
    check("ratio lower", r+ell-M*H, (r+n)*(1-M*j))
    check("ratio vs ell", r+ell-ell*H, r*(1-j*ell))
    check("ell vs b", a+b-a*b*j, b+a*(1-b*j))
    check("feedback offset", (b+a*(1-b*j))**2-4*a*b*(1-b*j),
          (b-a*(1-b*j))**2)


def sign_cases():
    r,l,X,w = variables("r l X w")
    # Decompose the kinetic and feedback terms after clearing (l+r)^2.
    H,g,E,J,c = variables("H g E J c")
    d = l+r
    K = c*l*H*r*(r+2*l)*X
    check("kinetic positive X split", (E+X)*K,
          2*E*c*l*H*r*d*X-E*c*l*H*r*r*X+c*l*H*X*X*(d*d-l*l))
    check("kinetic negative X split", w*K,
          2*c*w*l*H*r*d*X-c*w*l*H*r*r*X)
    check("feedback split", -J*r*X*d, -J*l*r*X-J*r*r*X)
    n,M,h,k = variables("n M h k")
    check("adverse feedback coefficient", h*M-(k-h)**2,
          M*(h-M)+(M-k+h)*(M+k-h))
    check("weight coefficient", M*n-g*k, M*n-2*M*g+g*(2*M-k))
    # Identities used for r>=0 and for r<0, respectively.
    check("positive saturation", (r+l)**2-r*(r+2*l), l*l)
    check("linear split", r*(r+l), l*r+r*r)
    check("negative split", r*(r+2*l), 2*r*(r+l)-r*r)
    check("weight bound", 9*w-2*(1+w)**2, (2*w-1)*(2-w))
    u,v,A,B,C = variables("u v A B C")
    check("square completion", 4*A*(A*u*u-B*u*v+C*v*v),
          (2*A*u-B*v)**2+(4*A*C-B*B)*v*v)
    # Bound -Q below by A u^2 - B u v + C v^2.
    # Each row gives A_lower, (B^2/g)_upper, (C/g)_lower.
    # Last row is divided by w in both B^2/g and C/g.
    t = F(1,8)  # gamma / min(a,b)
    base = F(1,2)-t
    rows = [(base-t/2,4*t,1), (base,t,F(1,4)), (base,F(9,2)*t,F(1,2))]
    for A,B2,C in rows:
        require(A>0 and 4*A*C>B2, ("discriminant",A,B2,C))


# Equilibrium enclosure adapted from #442 and #3288.
def equilibrium(B):
    u,n,g,x,y,z,p,q = B
    S = [(a+d+m)*(e+m)/(P*(e+m)+Q*a)
         for m,a,d,e,P,Q in product(u,x,y,z,p,q)]
    s0,s1 = min(S),max(S)
    require(0 < s0 <= s1 < 1, "S* range")
    gap = (u[0]+g[0])*(1-s1)-n[1]*s1
    require(gap > 0, ("R0 check", gap))
    hi = (u[1]+g[1])*(1-s0)-n[0]*s0
    r0,r1 = x[0]/(z[1]+u[1]), x[1]/(z[0]+u[0])
    a0 = gap/(x[1]+y[1]+u[1]+g[1]*(1+r1))
    a1 = min(1-s0,hi/(x[0]+y[0]+u[0]+g[0]*(1+r0)))
    i0,i1 = r0*a0,min(1-s0,r1*a1, (u[1]+g[1])/z[0])
    R = ((y[0]*a0+z[0]*i0+n[0]*s0)/(u[1]+g[1]), 1-s0)
    eq = ((s0,s1), (a0,a1), (i0,i1), R)
    pivots = (z[0]+u[0], p[0]*(z[0]+u[0])+q[0]*x[0],
              x[0]+y[0]+u[0]+g[0]*(1+r0), u[0]+g[0])
    require(min(pivots)>0 and all(0<lo<=hi<1 for lo,hi in eq), "equilibrium")
    lower = (u[0]+g[0])/((u[0]+g[0]+n[1])*s1)
    require(lower > 1, "R0")
    return eq,lower,pivots


def exclusions(B,S):
    u,n,g,x,y,z,p,q = B
    # Exact maximum of m C - D. Increasing in mu, nu, gamma, then multiaffine.
    U,N,G = u[1],n[1],g[1]
    kinetic = max(U**2+N*(Z+2*U+G)+G*(G+2*U)+G*Y+(X+Y)*(N-Z)
                  for X,Y,Z in product(x,y,z))
    require(kinetic<0, ("#442 kinetic",kinetic))
    c = g[0]/(u[1]+g[0]*(1-S))
    M = max(y[0],z[0])-N
    K = U+G+min(y[1],z[1])
    single = {"nu above minimum":n[0]-min(y[1],z[1])}
    if M>0:
        single["second test reversed after squaring"] = 16*c**4*M**4*S-9*K**4
    double = {"S above quarter":S-F(1,4),
              "gain reversed after squaring":2500*c**4*S-169,
              "negative m plus twice u":n[0]-U-G-2*y[1]}
    failures = {"kinetic":-kinetic}
    for label,tests in (("scalar",single),("two_variable",double)):
        failures[label] = {key:v for key,v in tests.items() if v>0}
        require(failures[label], ("#442",label,tests))
    return failures


def volume(B,cap=None):
    return prod(max(0,(hi if cap is None else min(hi,cap))-lo) for lo,hi in B)


def certify(name,B):
    require(len(B)==8 and all(0<lo<hi for lo,hi in B), name)
    u,n,g,x,y,z,p,q = B
    gap = z[0]-y[1]+min(X*(q[0]/p[1]-1) for X in x)
    gamma = u[0]+min(x[0]+y[0],z[0])-8*g[1]
    require(min(p[0]-z[1],gap,gamma)>0, ("theorem hypotheses",name))
    eq,lower,pivots = equilibrium(B)
    upper = (u[1]+g[1])/((u[1]+g[1]+n[0])*eq[0][0])
    require(upper>=lower>1, name)
    if name=="Near":
        require(upper<F(1000001,1000000), "threshold")
    if name=="Witness":
        point = map(F,"1/1000000 1/1000000 1/100 1 1/1000 1 2 8".split())
        require(all(lo<t<hi for (lo,hi),t in zip(B,point,strict=True)), "witness")
    print(json.dumps(dict(name=name,box=B,volume=volume(B),R0=(lower,upper),
                          equilibrium_SAIR=eq,pivots_lower=pivots,h_minus_a=gap,
                          p_minus_deltaI=p[0]-z[1],min_ab_minus_8g=gamma,
                          excluded_442=exclusions(B,eq[0][0])),default=str))


def main():
    model()
    storage()
    sign_cases()
    require(len(BOXES)==14, "box count")
    for name,B in BOXES.items():
        certify(name,B)
    for (name,B),(other,T) in combinations(BOXES.items(),2):
        require(any(a[1]<=b[0] or b[1]<=a[0] for a,b in zip(B,T)), (name,other))
    def total(cap=None):
        return sum(volume(B,cap) for B in BOXES.values())
    v100,v1000,V = total(100),total(1000),total()
    for name in ("Gap","Deep","Wide","SmallDA","Slow"):
        u,n,g,x,y,z,p,q = PR442[name]
        require(u[0]+min(x[0]+y[0],z[0])>8*g[1], ("old slow bound", name))
        require(z[0]-y[1]+min(X*(q[0]/p[1]-1) for X in x)>0, name)
        equilibrium(PR442[name])
    old = [sum(volume(B,cap) for B in PR442.values()) for cap in (100,1000,None)]
    prior = old[2]
    require(prior==F(176494936182655082843903657658713769917139993686908009996234119999,
                     10**54), "old volume")
    require(old[0]<346 and old[1]<119000000, "old cube bounds")
    print(json.dumps({"PR442_cube100_cube1000_total":old},default=str))
    require(V>10**12*prior and v1000>10**4*prior and v100>10**6, "volume")
    require(volume(BOXES["Large"])>10**18, "balanced volume")
    print(json.dumps({"cube100":v100,"cube1000":v1000,"total":V},default=str))
    require(len(str(V))<=400, "endpoint length")
    print(json.dumps({"interval":[str(V)]*2}))


if __name__=="__main__":
    main()
