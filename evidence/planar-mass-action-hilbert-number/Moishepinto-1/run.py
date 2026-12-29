"""Tree on ten complexes. Exact return-map barriers for a box of rate constants.

The only inputs are the explicit integers below. All bounds are rational.
See README.md for the reduction to polynomial inequalities.
"""
from fractions import Fraction as Q
from math import comb, lcm
import json

SCALE = 10**100
WIDTH = Q(1,10**100)
CENTER = (
    11956397366222529836273623326412105870997199518534398083626083350366152787906569079582071967645921947,
    10623462487078434585024007477389038352985920520808435608057268819169846722023250119916459428360305765,
)
MATRIX = (
    8572965649053466934041566289304050702711773137047956772312416617107434684108292676542258130215412308,
    -442880000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000,
    -5014889703037373955234928734417020668491061846164734927030229574275892363052116803614138257694707626,
    16913715000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000,
)
PAIRS = (
    ((0, 0), (0, 1),
     17865455808213036054594600673264190359565168074190905221088690860373616954330649823277329776159441101,
     65327393571979867071926536766160573320475456431993064441459998196557558043872517585577027878893158750),
    ((0, 0), (1, 0),
     118219949150043433244233514547101953674703325535879698566993662900725617400177691465445356383097243,
     12852173859268378551540981232713346137156396747754395656479234660615263230068641055206844862311803061),
    ((0, 0), (1, 1),
     118219949150043433244233514547101953674703325535879698566993662900725617400177691465445356383097243,
     24200324906555958535380698051606086744831470642092275039864630365917276396019293633218292204983987294),
    ((0, 2), (0, 3),
     74322823469546930827120613534143263161735338732837991900422402879838550213105075665353710736667143188,
     995990669498748602023620597101616321026950198477548660917863234271797753627391559713347370508661717),
    ((0, 3), (1, 2),
     13965620132194316713681411707092354763499161177876648309316030019021064938995147127770288449939515171,
     279602000754416446404694649383705593970020624362920193443499203112197081674337395479902232011610272),
    ((1, 1), (2, 1),
     242207207889752134431640998924431614473458777689063998311632921386265964554861892495507916875354724,
     36668226075694878786616187305590259951529366072002628180003020833207068368656242611694390034201082804),
    ((1, 2), (2, 0),
     2153447865163590911445453708821490971450011880099640587301365074447057431618974991614897588442304380,
     10507545475557280607024572025904470619225890754149812799639012626122240382731613323721985420359502192),
    ((2, 0), (3, 0),
     62505561136677994935825111841001488140414462009606678701994262817911428108779589387589456853017696256,
     439552696491791827614724309686345072524303874761366654790504799900092191527393327735473212787589509),
    ((2, 1), (3, 0),
     6275062894848254096490890947505848240009673972412219175659279921173821610051143172140365660915845727,
     664807794203642095885346746752031350331366828544040273182964177496402896438820478257225408021675949),
)
BASE = Q("0.0001")
STEP = Q("1.32")
ETA = Q("0.01")
TOL = Q("0.0051")
GAP = Q("0.013")
R = Q("0.0029")

# Fixed point grid for constructing test polynomials. All residuals are retained.
B = 10**200
K = 58


def need(condition, why):
    if not condition:
        raise ArithmeticError(why)


def multiply(p, q):
    ans = {}
    for (a, b), u in p.items():
        for (c, d), v in q.items():
            j = (a+c, b+d)
            ans[j] = ans.get(j, 0) + u*v
    return ans


def field():
    """Return nominal coefficient rows and their absolute errors, in units of 1/B."""
    V = {(i, j) for i in range(4) for j in range(4-i)}
    graph = {v: set() for v in V}
    edges = []
    for p, q, n, m in PAIRS:
        need(p in V and q in V and p != q and q not in graph[p], "invalid pair")
        for src, dst, value in ((p, q, n), (q, p, m)):
            need(type(value) is int and Q(value, SCALE) > WIDTH, "nonpositive rate")
            edges.append((src, dst, Q(value, SCALE)))
            graph[src].add(dst)
    need(max(map(len, graph.values())) == 3, "branching degree")
    need(len(edges) == 2*(len(V)-1) == 18, "wrong edge count")
    for start in V:
        seen = {start}
        for _ in range(len(V)):
            seen |= {w for v in seen for w in graph[v]}
        need(seen == V, "missing directed path")

    # z = center + U w with w=(X,Y), U=T^(-1).
    center = [Q(n, SCALE) for n in CENTER]
    a, b, c, d = [Q(n, SCALE) for n in MATRIX]
    det = a*d - b*c
    need(det != 0, "singular change")
    T = ((a,b), (c,d))
    U = ((d/det, -b/det), (-c/det, a/det))
    linear = []
    for s, (x,y) in zip(center,U):
        need(s > R*(abs(x)+abs(y)), "leaves the positive quadrant")
        linear.append({(0,0):s, (1,0):x, (0,1):y})
    mon = {}
    for i,j in V:
        poly = {(0,0):Q(1)}
        for factor in [linear[0]]*i + [linear[1]]*j:
            poly = multiply(poly, factor)
        mon[i,j] = poly

    F, E = [], []
    for tx,ty in T:
        coef = {v: Q(0) for v in V}
        rad = coef.copy()
        for p,q,rate in edges:
            step = tx*(q[0]-p[0]) + ty*(q[1]-p[1])
            for v, value in mon[p].items():
                basis = step*value
                coef[v] += rate*basis
                rad[v] += WIDTH*abs(basis)
        approx = {v:round(B*coef[v]) for v in V}
        # Two units cover rounding the nominal coefficient and flooring the radius.
        err = {v:2 + (B*rad[v].numerator)//rad[v].denominator for v in V}
        for v in V:
            need(abs(B*coef[v]-approx[v])+B*rad[v] <= err[v], "field enclosure")
        F.append([[approx[k-j,j] for j in range(k+1)] for k in range(4)])
        E.append([[err[k-j,j] for j in range(k+1)] for k in range(4)])
    return F, E


def derivative(h, f, g):
    """Coefficients of grad(h).(f,g) for homogeneous rows, in product units."""
    d = len(h)-1
    out = [0]*(d+len(f)-1)
    for j,u in enumerate(h):
        for k,(p,q) in enumerate(zip(f,g)):
            if j < d:
                out[j+k] += u*(d-j)*p
            if j:
                out[j+k-1] += u*j*q
    return out


def divrow(f, g):
    d = len(f)-1
    return [(d-j)*f[j] + (j+1)*g[j+1] for j in range(d)]


def rotator(target):
    """Approximate the solution of angular differentiation, modulo radial terms.

    The last equation in even degree determines the radial correction.
    This is only a recipe. No accuracy of the recipe is assumed.
    """
    n = len(target)-1
    target = list(map(Q,target))
    h = [Q(0)]*(n+1)
    r = Q(0)
    if n % 2 == 0:
        x = y = Q(0)
        for j in range(0,n+1,2):
            x = (target[j]+(n+1-j)*x)/(j+1)
            y = (comb(n//2,j//2)+(n+1-j)*y)/(j+1)
        r = x/y
        for j in range(1,n,2):
            h[j+1] = (target[j]+(n+1-j)*h[j-1])/(j+1)
    else:
        for j in range(n,0,-2):
            h[j-1] = (((j+1)*h[j+1] if j<n else 0)-target[j])/(n-j+1)
    for j in range(0,n,2):
        h[j+1] = (target[j]+((n+1-j)*h[j-1] if j else 0)-r*comb(n//2,j//2))/(j+1)
    need(all(type(t) is Q for t in h), "non-rational coefficient")
    return [round(t/B) for t in h]


def build(F, volume):
    f,g = F
    H = {} if volume else {2:[B//2,0,B//2]}
    for d in range(1 if volume else 3,K+1):
        y = [0]*(d+1)
        if volume and d<=2:
            y = [B*v for v in divrow(f[d+1],g[d+1])]
        for k in (2,3):
            if d+1-k in H:
                z = derivative(H[d+1-k], f[k], g[k])
                y = [u+v for u,v in zip(y,z)]
        H[d] = rotator([-t for t in y])
    return H


def test_polynomial(H, F, E, volume):
    """Enclose the full Lie derivative, adding divergence when requested.

    The result is a pair of integer polynomials L and e in r. The tested
    expression times B^2 lies between L(r)-e(r) and L(r)+e(r).
    """
    A = [[0]*(n+1) for n in range(K+3)]
    err = [0]*len(A)
    f,g = F
    u,v = E
    if volume:
        for k in range(1,4):
            A[k-1] = [B*w for w in divrow(f[k],g[k])]
            err[k-1] += B*sum(divrow(u[k],v[k]))
    for d,h in H.items():
        for k in range(4):   # Includes the nonzero constant and all tail terms.
            n = d+k-1
            delta = derivative(h,f[k],g[k])
            A[n] = [x+y for x,y in zip(A[n],delta)]
            err[n] += sum(derivative(list(map(abs,h)),u[k],v[k]))
    L = [0]*len(A)
    for n,row in enumerate(A):
        if n%2 == 0:
            L[n] = row[0]
            for j in range(n//2+1):
                row[2*j] -= L[n]*comb(n//2,j)
        err[n] += sum(map(abs,row))
    return L,err


def positive(C, a, b, name):
    """Descartes test on [a,b] by t -> (a+bt)/(1+t). No sampling."""
    need(0 <= a < b, "bad interval")
    D = lcm(a.denominator, b.denominator)
    u,v = int(a*D),int(b*D)
    # q(t) = D^N (1+t)^N C((u+v*t)/(D*(1+t))).
    q = [C[-1]]
    powD = 1
    for j,c in enumerate(reversed(C[:-1]),1):
        powD *= D
        row = [0]*(j+1)
        for k,z in enumerate(q):
            row[k] += u*z
            row[k+1] += v*z
        if c:
            c *= powD
            for k in range(j+1):
                row[k] += c*comb(j,k)
        q = row
    need(min(q)>0, ("Descartes",name,a,b))
    # Bernstein lower bound on the signed expression, after division by B^2.
    n = len(C)-1
    need(all(z*10**102 > B**2 * D**n * comb(n,j) for j,z in enumerate(q)),
         ("uniform margin",name))
    return 1


def signed(poly, direction, a, b, name):
    L,err = poly
    return positive([direction*x-y for x,y in zip(L,err)],a,b,name)


def main():
    F,E = field()
    H = build(F,False)
    V = build(F,True)
    need(H[2]==[B//2,0,B//2], "leading form")
    P = test_polynomial(H,F,E,False)
    D = test_polynomial(V,F,E,True)
    # At all 0<r<=R, |2H/r^2-1| and |(w.grad H)/r^2-1| are at most eta.
    # By Cauchy-Schwarz, |H_3| <= 1.1 r^3. Higher rows use l1 bounds.
    need(sum(Q(u*u,comb(3,j)) for j,u in enumerate(H[3])) < (Q(11,10)*B)**2, "cubic norm")
    need(Q(33,10)*B*R + sum(d*sum(map(abs,h))*R**(d-2) for d,h in H.items() if d>3) < B*ETA,
         "radial comparison")
    need(0 < BASE < R and STEP>1 and WIDTH>0, "parameters")
    need(0 < ETA < 1 and 0 < TOL < GAP < 1, "geometry parameters")
    need((1+ETA)*(1-TOL)**2 < 1 < (1-ETA)*(1+TOL)**2, "level collars")

    # Angular velocity stays above 1/2 for r_min <= r <= R.
    cap = BASE/5
    rmin = cap*(1-TOL)
    loss = 0
    for i in (0,1):
        for k in range(4):
            row = F[i][k][:]
            if k==1:
                row[1-i] -= (2*i-1)*B
            norm = sum(map(abs,row))+sum(E[i][k])
            loss += norm*(R**(k-1) if k else 1/rmin)
    need(2*loss < B, "angular velocity")
    # A contraction for the equilibrium in the central region.
    # Use the sum of absolute Jacobian entries as a Euclidean norm bound.
    jac_error = 0
    origin = 0
    for i in (0,1):
        origin += abs(F[i][0][0]) + E[i][0][0]
        for k in (1,2,3):
            row = F[i][k][:]
            if k==1:
                row[1-i] -= (2*i-1)*B
            jac_error += k*R**(k-1)*(sum(map(abs,row))+sum(E[i][k]))
    need(4*jac_error < B and 4*origin < rmin*B, "equilibrium contraction")

    need(0<rmin<R and rmin<cap, "core radius")
    count_D = signed(D,-1,Q(0),cap*(1+TOL),"core")
    count_P = 0
    previous = cap
    direction = -1
    cycles = 0
    for i in range(13):
        mid = BASE * STEP**i
        inner,outer = mid*(1-GAP),mid*(1+GAP)
        need(previous*(1+TOL) < inner*(1-TOL), "unordered annuli")
        need(inner*(1+TOL) < outer*(1-TOL) < outer*(1+TOL) < R, "bad annulus")
        # P has one strict sign in the closed gap up to the inner level.
        count_P += signed(P,direction,previous*(1-TOL),inner*(1+TOL),("gap",i))
        direction *= -1
        # D has that of the next gap on the entire closed annulus.
        count_D += signed(D,direction,inner*(1-TOL),outer*(1+TOL),("band",i))
        previous = outer
        cycles += 1
    count_P += signed(P,direction,previous*(1-TOL),R,"outer gap")
    print("10 complexes, 9 reversible pairs, 18 independently varying rates")
    print("positive interval certificates", count_P, "for drift and",count_D,"for divergence")
    print("absolute sign margins exceed 10^-102 throughout the rate box")
    print("one stable focus in the disk")
    print("cycles in disk",cycles,"attracting",cycles//2,"repelling",(cycles+1)//2)
    print(json.dumps({"interval":[str(cycles),str(cycles)]}))


if __name__ == "__main__":
    main()
