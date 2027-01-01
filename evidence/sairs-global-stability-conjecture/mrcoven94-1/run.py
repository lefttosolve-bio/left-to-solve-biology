"""Exact SAIRS certificates on the strict a<h side. See README.md."""
import json
from fractions import Fraction as F
from itertools import product, combinations
from math import prod


def box(*args):
    return tuple(tuple(map(F, s.split())) for s in args)


Z = "1/10000000000 "
SLOW = Z+"1/100000"
TINY = Z+"1/100000000"
BOXES = {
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


# Adapted from ryouiki-1 (#3288). No evaluation at test points.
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

    def dt(self, flow):
        """Differentiate along flow, keeping every unspecified variable fixed."""
        result = self.coerce(0)
        for m, c in self.terms.items():
            for j, name in enumerate(m):
                if name in flow:
                    result += Poly({m[:j] + m[j+1:]: c}) * flow[name]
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
    check("kinetic parameter margin", m*(a+g+b)-b*(a+g)-g*x,
          u*u+n*(a+b+g)+g*g+g*(y+2*u)-(x+y)*z)
    check("force lower derivative", p*da+q*di+b*lam, p*S*lam+(p*(b-a)+q*x)*A)
    # Stars enter through t=p S*, k=q S*/b; a=t+alpha*k.
    s,t,k = variables("s t k")
    adot = s*lam+t*A+k*b*I-(t+x*k)*A
    check("W derivative", adot+k*di, s*lam)
    check("v derivative", x*adot-b*di, x*s*lam-(b+x*k)*di)


def kinetic():
    s,z,v,a,b,m,g,x,lam,l,ld = variables("s z v a b m g alpha lam l ld")
    C,D = a+b+g,b*(a+g)+x*g
    j = C-m
    U = -x*s-v
    vd = x*s*lam-l*v
    # alpha(s+y)'=-m alpha s-(a+g)(v+bz)-g alpha z.
    ud = m*x*s+(a+g)*(v+b*z)+g*x*z+b*v
    check("U dynamics", ud, -m*U+j*v+D*z)
    check("feedback", vd, -lam*U-(lam+l)*v)
    ell = D-m*j
    check("filter derivative times m", m*ud-D*v, -m*(m*U-D*z)-ell*v)
    check("kinetic derivative times 2 lambda squared",
          2*v*vd*lam-v*v*ld, -2*lam**2*(U+v)*v-(2*l*lam+ld)*v*v)
    check("damping sign", 2*l*lam+ld-b*lam, 2*(l-b)*lam+(ld+b*lam))
    # Independent coordinates from here on. B times twice the potential times m.
    f,U,D,C = variables("f U D C")
    ell = D-m*(C-m)
    B = 2*m*m-ell
    check("B gap", B-m*m, m*C-D)
    Q = B*D*z*z+m*m*f*f
    qdot = Q.dt({"z": m*v, "f": -m*m*f-ell*v})
    check("kinetic squares times 2 B m squared",
          2*B*m*(m*f+D*z+m*v)*v-qdot,
          2*m*m*((B-m*m)*v*v+m*m*(f+v)**2))
    ud = -m*f+(C-m)*v
    vd = -lam*U-(lam+l)*v
    perturb = (U*v).dt({"U": ud, "v": vd})
    upper2 = -lam**2*U**2+m*lam*(f+v)**2+((2*C+m)*lam+(lam+l)**2)*v*v
    check("strict perturbation squares", upper2-2*lam*perturb,
          (lam*U+(lam+l)*v)**2+m*lam*(f+2*v)**2)
    w = variables("w")[0]
    check("energy cross bound", 2*f*f+2*w*w+v*v+2*(f+w)*v,
          (f-w)**2+(f+w+v)**2)


def entropy():
    # Divide all fluxes by U*. x=S/S*, y=A/A*, z=I/I*, r=U/U*.
    x,y,z,r,e,d = variables("x y z r e d")
    # d=p A* S*/U*, e=q I* S*/U*. Clear x y z.
    ds = r-x*(1-d-e+d*y+e*z)
    da = x*(d*y+e*z)-(d+e)*y
    ki = e*(y-z)
    direct = (x-1)*y*z*ds+(y-1)*x*z*da+(z-1)*x*y*ki
    check("three entropies", direct,
          (1-e)*(1+r)*x*y*z-(1-e)*(r+x*x)*y*z+
          e*((2+r)*x*y*z-r*y*z-x*x*z*z-x*y*y))
    t = variables("t")[0]
    def flux(r):
        return (1-e)*((1+r)*x*t-r*t-x*x*t)+e*((2+r)*x*t-r*t-x*x*t*t-x)
    check("t substitution", flux(r)*y*y,
          direct + (t*y-z)*((1+r+e)*x*y-r*y-(1-e)*x*x*y-e*x*x*(t*y+z)))
    check("affine split", 3*flux(r), flux(1)+2*flux((3*r-1)*F(1,2)))
    check("opposed signs", flux(r)-flux(1), (r-1)*(x-1)*t)
    check("unit loss", -flux(1), (1-e)*(x-1)**2*t+e*(t+x*x*t*t+x-3*x*t))
    a,b,c = variables("a b c")
    check("AM GM for cubes", 2*(a**3+b**3+c**3-3*a*b*c),
          (a+b+c)*((a-b)**2+(b-c)**2+(c-a)**2))
    check("cube envelope", 2*(a**3-1)**2-(2+a**3-3*a),
          (a-1)**2*a*(2*a**3+4*a**2+6*a+3))
    check("pair square", a*a+b*b-2*a*b, (a-b)**2)
    check("root loss", 1+2*a**3-3*a*a, (a-1)**2*(2*a+1))
    check("root below one", 4*(2*a+1)-3*a*a*(1+a)**2,
          (1-a)*(3*a**3+9*a**2+12*a+4))
    check("root above one", 4*a*(2*a+1)-3*(a+1)**2, (a-1)*(5*a+3))
    check("ratio comparison", (1+a*a)**2-a**3, 1+a*a+a*a*(a*a-a+1))
    check("positive factor", 4*(a*a-a+1), (2*a-1)**2+3)
    check("direct loss dominates", (a*a-1)**2-(1+2*a**3-3*a*a),
          a*a*(a-1)**2)
    A,I,da,di = variables("As Is da di")
    check("recovery residual", (A+I*t)*(da*A*(y-1)+di*I*(t*y-1))
          -(da*A+di*I*t)*(A*(y-1)+I*(t*y-1)), (di-da)*A*I*(t-1))
    K,c,M,Z = variables("K c M Z")
    for i,j in [(1, F(1,4)), (4, F(3,4))]:
        check("feedback square", i*K*K*(i*c*c+j*Z*Z)-4*i*K*M*c*Z,
              (i*K*c-2*M*Z)**2+(i*j*K*K-4*M*M)*Z*Z)


def recovery_gain():
    a,e,k,m,u,f,x,y,s = variables("a e k m u f x y s")
    # u=delta_A-nu, d=m+u, k=alpha+b, f=delta_I-delta_A.
    d = m+u
    C,D,V = d+k,d*k+a*f,u*k+a*f
    E = V-u*m
    check("filter determinant", D-V, m*k)
    check("frequency margin", C*C-2*D-u*u, m*(m+2*u)+k*k-2*a*f)
    da,di,mu,nu,g = variables("da di mu nu gamma")
    check("nonnegative frequency terms", (a+di+mu)**2-2*a*(di-da),
          a*a+(di+mu)**2+2*a*(mu+da))
    check("d squared gap", (mu+g+da)**2-(da-nu)**2, (mu+g+nu)*(mu+g+2*da-nu))
    check("positive numerator", (da-nu)*(a+di+mu)+a*(di-da),
          a*(di-nu)+(da-nu)*(di+mu))
    check("change of variables", -d*x+f*a*y-u*s-u*(-x-k*y-s),
          -m*(x-u*y)+E*y)
    # x=r, y=(I-I*)/alpha. Regular coordinates X=q and Y=q'.
    X,Y,H = variables("X Y H")
    r,z = -u*Y-V*X, -Y-m*X
    check("reconstruction", r-u*z, -E*X)
    check("scalar equation", -H-m*Y+r+k*z+s, s-H-C*Y-D*X)
    Q = C*Y*Y+2*D*X*Y+(C*D-u*V)*X*X
    check("gain identity", (H+C*Y+D*X)**2-r*r-Q.dt({"X":Y,"Y":H}),
          H*H+(C*C-2*D-u*u)*Y*Y+(D*D-V*V)*X*X)
    check("gain determinant", 2*(C*(C*D-u*V)-D*D),
          D*(C*C-2*D-u*u)+D*(C-u)**2+2*C*u*(D-V))
    # For either sign replace u,V by |u|,|V| for the determinant bound.
    L = u+k
    check("singular denominator", D-m*L, E)
    check("singular gap", L*L-u*u, k*(2*u+k))
    P = variables("P")[0]
    check("singular gain", s*s-(x+u*y)**2-
          (P*x*x+L*y*y).dt({"x":-m*x,"y":-x-L*y-s}),
          (s+L*y)**2+(L*L-u*u)*y*y+2*k*x*y+(2*m*P-1)*x*x)
    T = variables("T")[0]
    check("singular square", T*T*y*y+2*k*T*x*y+(T+k*k)*x*x,
          (T*y+k*x)**2+T*x*x)
    def psi(v):
        return (1-e)*(1+v-v*y-s)+e*(2+v-v*y-s*z-x)
    check("one fifth split", 5*psi(r), psi(1)+4*psi((5*r-1)*F(1,4)))
    check("large S square", 25*x*x-10*x*y+y*y, (5*x-y)**2)


def obstruction_identities():
    s,y,r,h,b,n,m,Q,P,z,alpha,g = variables("s y r h b n m Q P z alpha g")
    # z=r*y, I'=0. n=a+g. Q is the mixed entry of the quadratic.
    U = s+y
    J = U+Q*z
    check("quadratic gradient", (U**2+2*Q*U*z+P*z*z).dt({"s": -m*s-n*y-g*z, "z": alpha*y-b*z}),
          2*J*(-m*s-n*y-g*z)+2*(Q*U+P*z)*(alpha*y-b*z))
    N,L,C = n+g*r,1+Q*r,variables("C")[0]
    check("proportional rays", (s+y+Q*r*y)*(m*s+n*y+g*r*y)-C*s*y,
          m*s*s+(N+m*L-C)*s*y+N*L*y*y)
    t,k,T = variables("t k theta")
    check("ray X ratio", (1+T*r*t)-t*(1+T*r), 1-t)
    check("ray W ratio", (1+k*r*t)-t*(1+k*r), 1-t)
    check("X angular bound", (1-t)*(1+T*r*t)-t*T*r*(1-t), 1-t)
    c1,c2,c3,p,A = variables("c1 c2 c3 p As")
    # A here denotes A*. Along (A_cur,I_cur)=eps*(1,r*t),
    # X_cur=(1+T*r*t)*eps, W_cur=(1+k*r*t)*eps. Clear denominators.
    X,W=(1+T*r)*A,(1+k*r)*A
    Xt,Wt=1+T*r*t,1+k*r*t
    eps=variables("eps")[0]
    lhs = (c1*(eps*Xt-X)*(p*s*Xt+(T-k)*b*r*(1-t))*Wt*t
           +c2*(eps*r*t-r*A)*b*(1-t)*Xt*Wt
           +c3*(eps*Wt-W)*p*s*Xt*Xt*t)
    limit = (-s*A*(p*c1*(1+T*r)*Wt+p*c3*(1+k*r)*Xt)*Xt*t
             -b*r*(1-t)*(c1*(T-k)*X*Wt*t+c2*A*Xt*Wt))
    check("angular limit", lhs-limit, eps*Xt*Wt*(
        (c1+c3)*p*s*Xt*t+b*r*(1-t)*t*(c1*(T-k)+c2)))
    # Other approach: A_current=0, I_current=eps, s=0, clear theta.
    face = c1*(T*eps-X)*(k-T)*b+c2*T*(eps-r*A)*(-b)
    check("face entropy cost", face-b*(c1*X*(T-k)+c2*T*r*A),
          eps*T*b*(c1*(k-T)-c2))
    check("nearby ray", m*(40*y)**2+(N+m*L-C)*(40*y)*y+N*L*y*y,
          40*y*y*(N+N*L*F(1,40)+m*(L+40)-C))
    check("face ray", m*(100*A)**2-(N+m*L-C)*100*A*A+N*L*A*A,
          100*A*A*(100*m-N-m*L+C+N*L*F(1,100)))
    check("monotone W factor", (1+h)*(1+k*t)-(1+k)*(1+h*t), (h-k)*(1-t))
    check("offset #3288", k*b+g-k*(T+g), k*(b-T-g)+g)
    check("D #3288 scaled", alpha*(k*(k*b+g))+b*(k*b+g+k*(T+g)),
          alpha*k*k*b+alpha*k*g+b*k*(b+T+g)+b*g)


# Endemic equilibrium bounds adapted from #3288, including the corner rule.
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


def root_up(v,k):
    # Rational upper dyadic approximation, certified by powering back.
    require(0 < v <= 1, "root domain")
    d = 2**32
    lo,hi = 0,d
    while hi-lo>1:
        mid = (hi+lo)//2
        if F(mid,d)**k >= v:
            hi = mid
        else:
            lo = mid
    w = F(hi,d)
    require(w**k >= v, "root")
    return w


def vg(B,eq):
    u,n,g,x,y,z,p,q = B
    S,A,I = (pair[1] for pair in eq[:3])
    R = 1-S-A-I
    require(R>0 and n[1]<=min(y[0],z[0]), "VG domain")
    c = 1/R
    e = (1-c*(1+n[1]/(u[0]+g[0]))*S)/(1+p[1]*(z[1]+u[1])/(q[0]*x[0]))
    require(0<e<=1, "symptomatic share")
    J = max(y[1]-z[0],z[1]-y[0])*max(A,I)
    M = max(y[1],z[1])-n[0]
    K = u[0]+g[0]+min(y[0],z[0])
    # J/sqrt(e) <= J*root_up(e,2)/e.
    H = J*root_up(e,2)/e
    margin1 = K*K-16*c*c*H*H
    margin2 = 3*K*K-4*c*c*(M*root_up(S,4)+H)**2
    require(min(margin1,margin2)>0, ("VG", margin1,margin2))
    return dict(method="VG plus recovery square", R_lower=R, e_lower=e,
                K_lower=K, margins=(margin1,margin2))


def gain_box(B,eq):
    u,n,g,x,y,z,p,q = B
    S,A,I = (pair[1] for pair in eq[:3])
    R = 1-S-A-I
    require(R>0 and S<=F(1,4), "gain domain")
    # V >= 0, d^2-u_shift^2 >= 0 here (u_shift=delta_A-nu).
    V = x[0]*(z[0]-n[1])+min((da-n[1])*(di+mu)
                               for da,di,mu in product(y,z,u))
    require(z[0]>n[1] and V>=0 and g[0]+u[0]+2*y[0]>=n[1], "gain signs")
    margin = 13*R**2-50*root_up(S,2)
    require(margin>0, "recovery gain margin")
    return dict(method="VG plus two-variable recovery storage", R_lower=R,
                V_lower=V, margin=margin)


def kinetic_box(B):
    u,n,g,x,y,z,p,q = B
    # Combine nu with the negative term before enclosing.
    lo = u[0]**2+n[0]*(z[0]+2*u[0]+g[0])+g[0]*(g[0]+2*u[0])
    lo += min(g[0]*da+(al+da)*(n[0]-z[1]) for al,da in product(x,y))
    require(lo>0, ("kinetic",lo))
    return dict(method="kinetic plus strict cross term", mC_minus_D_lower=lo)


def comparisons(name,B,eq):
    u,n,g,x,y,z,p,q = B
    A = eq[1][1]
    a0,a1 = x[0]+y[0]+u[0],x[1]+y[1]+u[1]
    b0,b1 = z[0]+u[0],z[1]+u[1]
    m0,m1 = u[0]+n[0]+g[0],u[1]+n[1]+g[1]
    R = (1+(y[1]+u[1])/x[0])*p[1]/q[0]  # a/h upper
    require(R<1,"small ratio")
    out = dict(a_over_h_upper=R, theta_lower=q[0]/p[1])
    if name=="Vaccination":
        xi = b1*R+g[1]
        require(m0*((1-R)/(1+R))**2>4*xi,"#3288 first term")
        out["exclusion"] = "#3288 first term"
        return out
    G = g[1]/b0
    require(y[0]+u[0]>=b1*p[1]/q[0] and a0>b1*R and R+G<1, "k,J")
    margin = (1-R-G)**2-4*m1*((1+G)/b0+(1+2*G+R)/(a0-b1*R))
    require(margin>0, "#3288 second term")
    out["second_term_excess_scaled"] = margin
    require(u[1]*150<z[0], "#201")
    if name!="Slow":
        L = 1+(a1+g[1])/b0
        C = 1+L/40+(40+L)*m1/a0
        X = p[1]*A*L/((1-R)*b0)
        t = F(1,8)
        H = 1/(1+x[0]*q[0]/(p[1]*b1))
        f = (H+t)*(1+a1/b0)/(1+t*(a1/b0)*(1-H))
        d = 100
        require(eq[0][1]+d*A<1, "interior approach")
        bound = L/(d*t)+m1*d/a0+X+f*C
        require(bound<1, ("mixed obstruction",bound))
        out["mixed_family_necessary_one_bounded_above_by"] = bound
    return out


# Prior finite sets for comparison only. #218 uses enclosing A and B.
REFERENCE = {
    "3288_A": box("1/20 1/5", "1/20 1/5", "3/20 3/5", "1/4 1", "3/20 3/5", "3/20 3/5", "3 64", "1 8"),
    "3288_B": box("1/500 3/200", "1/500 3/200", "7/200 3/20", "1/5 2/5", "3/40 3/20", "3/20 3/10", "3/5 64", "7/20 7/5"),
    "3288_C": box("1/20 4/5", "1/20 4/5", "3/5 3", "1/4 2", "3/20 6/5", "3/10 6/5", "12 64", "1/1000 32"),
    "3288_D": box("1/1000 1", "1/1000 1/100", "1/100 3", "1/100 10", "6/5 3", "1/100 1", "32 64", "1/1000 32"),
    "3288_N": box("1/20 1/5", "1/20 1/10", "3/10 3/2", "1/4 1/2", "3/20 3/5", "3/20 3/5", "3/2 3", "1/2 4"),
    "3288_P": box("1 21/20", "1/100 1/20", "1/10 3/10", "1/10 3/20", "1 21/20", "2 21/10", "12/5 64", "1/1000 4"),
    "3288_S": box("1/20 1/5", "1/20 1/5", "3/10 3/2", "1/4 1", "3/20 3/5", "3/20 3/5", "3/2 3", "4 8"),
    "3288_T": box("1/20 2/5", "1/20 2/5", "3/5 3", "1/4 1", "3/20 3/5", "3/20 3/5", "3 12", "1 16"),
    "3288_Z": box("49/100 51/100", "1/1000 1/10", "1/100000000 1/10", "1/1000 1/10", "49/100 51/100", "49/100 51/100", "199/100 64", "1/100000000 1"),
    "201_P": box("1 21/20", "1/100 1/20", "1/10 3/10", "1/10 3/20", "1 21/20", "2 21/10", "12/5 6", "1/10 1"),
    "201_B0": box("3/400 3/200", "3/400 3/200", "7/200 7/100", "1/5 2/5", "3/40 3/20", "3/20 3/10", "3/5 6/5", "7/20 7/10"),
    "201_B1": box("1/500 3/400", "1/500 3/200", "7/200 3/20", "1/5 2/5", "3/40 3/20", "3/20 3/10", "3/5 3", "7/20 7/5"),
    "201_A": box("1/20 1/5", "1/20 1/5", "3/20 3/5", "1/4 1", "3/20 3/5", "3/20 3/5", "3 12", "1 4"),
    "201_N": box("1/20 1/5", "1/20 1/10", "3/10 3/2", "1/4 1/2", "3/20 3/5", "3/20 3/5", "3/2 3", "1/2 4"),
    "201_S": box("1/20 1/5", "1/20 1/5", "3/10 3/2", "1/4 1", "3/20 3/5", "3/20 3/5", "3/2 3", "4 16"),
    "201_E": box("1/20 1/5", "1/20 1/5", "3/20 3/5", "1/4 1", "3/20 3/5", "3/20 3/5", "3 12", "4 16"),
    "201_D": box("1/20 2/5", "1/20 2/5", "3/5 3", "1/4 1", "3/20 3/5", "3/20 3/5", "3 12", "1 16"),
    "201_C": box("1/20 4/5", "1/20 4/5", "3/5 3", "1/4 2", "3/20 6/5", "3/10 6/5", "12 36", "2 16"),
    "389_Figure5": box("1/100000 1/10000", "9/1000 11/1000", "9/1000 11/1000", "3/50 1", "1/8 7/50", "7/50 3/20", "9/10 1", "1/2 51/100"),
    "389_Slow": box("1/1000000 1/1000", "1/1000000 1/1000", "1/1000 1", "1/100 2", "1/10 1", "1/100 1/10", "7 100", "1/1000 7"),
    "389_Fast": box("1/1000000 1", "1/1000000 1", "1 5", "1/100 1", "3 5", "1/10 1", "16 32", "32 48"),
    "33": box("1 21/20", "1/100 1/50", "1/10 3/20", "1/10 3/20", "1 21/20", "2 21/10", "12/5 13/5", "1/10 3/20"),
    "200": box("49/100 51/100", "1/1000 11/10000", "1/100000000 1/10", "1/1000 1/10", "49/100 51/100", "49/100 51/100", "199/100 201/100", "1/2 1"),
    "218_A": box("1/20 1/5", "1/20 1/5", "3/20 3/5", "1/4 1", "3/20 3/5", "3/20 3/5", "3 12", "1 4"),
    "218_B": box("3/400 3/200", "3/400 3/200", "7/200 7/100", "1/5 2/5", "3/40 3/20", "3/20 3/10", "3/5 6/5", "7/20 7/10"),
}


def coverage():
    # Supersets of the finite comparison sets in log2 ratio coordinates.
    # Groups: small boxes; #3288 D; #389 Slow; #389 Fast.
    envelopes = [
        ((-14,-10,-26,-10,-4,0,-26), (2,2,5,3,3,9,7)),
        ((-10,-10,-7,-7,0,5,-10), (7,0,9,10,9,13,12)),
        ((-17,-17,-7,-4,0,6,-7), (-3,-3,7,8,7,14,10)),
        ((-20,-20,0,-7,1,4,5), (4,4,6,4,6,9,9)),
    ]
    upper = sum(prod(b-a for a,b in zip(lo,hi)) for lo,hi in envelopes)
    def ratios(B):
        return [(lo/B[5][1],hi/B[5][0]) for i,(lo,hi) in enumerate(B) if i!=5]
    spans = [(min(i[0] for i in col),max(i[1] for i in col))
             for col in zip(*(ratios(B) for B in BOXES.values()))]
    # Individual extrema of the prior finite families rounded outwards.
    old = box("1/1000000 100", "1/1000000 10", "1/100000000 300",
              "1/1000 1000", "1/10 300", "8/7 10000", "1/100000000 3200")
    groups = {"3288_D":1, "389_Slow":2, "389_Fast":3}
    for key,B in REFERENCE.items():
        require(len(B)==8 and all(0<lo<hi for lo,hi in B), key)
        lo,hi = envelopes[groups.get(key,0)]
        for (v,w),(c,d),j,k in zip(ratios(B),old,lo,hi):
            require(c<=v<w<=d and F(2)**j<=v<w<=F(2)**k, ("prior data",key,v,w))
    require(all(a<c<d<b for (a,b),(c,d) in zip(spans,old)), "ratio extrema")
    core = BOXES["Core"]
    require(core[5][0]<=1<=core[5][1], "slice")
    powers = (36,36,3,31,31,6,46)
    require(all(hi>=lo*2**j for (lo,hi),j in zip(core[:5]+core[6:],powers)), "log widths")
    require(prod(powers)>upper, "projected log volume")
    print(json.dumps(dict(ratio_ranges=spans, log2_slice_lower=prod(powers),
                          prior_union_upper=upper),default=str))


def main():
    model()
    kinetic()
    entropy()
    recovery_gain()
    obstruction_identities()
    for B,T in combinations(BOXES.values(),2):
        require(any(a[1]<=b[0] or b[1]<=a[0] for a,b in zip(B,T)), "overlap")
    total = F(0)
    for name,B in BOXES.items():
        require(len(B)==8 and all(0<lo<hi for lo,hi in B), "box")
        u,n,g,x,y,z,p,q = B
        require(F(1,10)<=z[0]<z[1]<=3 and p[0]>z[1], "challenge")
        gap = z[0]-y[1]+min(al*(q[0]/p[1]-1) for al in x)
        require(gap>0, "not strictly a<h")
        eq,lower,pivots = equilibrium(B)
        recover = name in ("Gap","Wide","Deep","Slow")
        if recover:
            cert = vg(B,eq)
            cert["also"] = gain_box(B,eq)
        elif name=="SmallDA":
            cert = gain_box(B,eq)
        else:
            cert = kinetic_box(B)
        if recover or name=="Vaccination":
            cert.update(comparisons(name,B,eq))
        vol = prod(hi-lo for lo,hi in B)
        total += vol
        print(json.dumps(dict(name=name, box=B, volume=vol, R0_lower=lower,
                              h_minus_a_lower=gap, unique_pivots_lower=pivots,
                              equilibrium_SAIR=eq, certificate=cert),default=str))
    coverage()
    prior_upper = sum(prod(hi-lo for lo,hi in B) for B in REFERENCE.values())
    require(total>50000 and total>prior_upper,"volume")
    print(json.dumps({"interval":[str(total)]*2}))


if __name__=="__main__":
    main()
