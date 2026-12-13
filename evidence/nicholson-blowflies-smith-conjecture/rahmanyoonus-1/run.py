"""Nicholson part (b). All decisions use integers with directed rounding.

See README.md for the published criteria, notation and reproducible box list.
Use --boxes to stream integer coordinates on the common grid 1/D.
"""
import json
import sys
from fractions import Fraction as F
from math import factorial, isqrt


def require(condition, diagnostic):
    if not condition:
        raise ArithmeticError(diagnostic)


def ceil(n, d):
    return -((-n)//d)


D = 10**48
PI = 3141592653589793238462643383279502884197169399375  # lower, scaled by D


def constants():
    def atan_inv(n, length):
        return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(length))
    lower = 16*atan_inv(5, 40) - 4*atan_inv(239, 13)
    upper = 16*atan_inv(5, 41) - 4*atan_inv(239, 12)
    require(PI < lower*D < upper*D < PI+1, "Machin bounds")
    # log 2 = 2 atanh(1/3)
    terms = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(54))
    return int((terms + F(3, 3**109))*D) + 1


def polynomial(coeff, x, upper=False):
    # Coefficients in descending order, x nonnegative.
    y = 0
    bias = D-1 if upper else 0
    for b in coeff:
        y = b + (x*y+bias)//D
    return y


LOG2 = constants()
LOG = [2*D//(2*i+1) for i in reversed(range(40))]
ATAN = [ceil((-1)**i*D, 2*i+1) for i in reversed(range(35))]
TAN_LO = [(-1)**i*D//factorial(i+2) for i in reversed(range(32))]
TAN_HI = [ceil((-1)**i*D, factorial(i+2)) for i in reversed(range(31))]


def bottom(c):
    # Upper bound for -log L(c). Compute log(1+y) as 2 atanh(y/(2+y)).
    q = (c-D)*D
    v = D*q//(2*(D*D+c*c)+q)
    g = c*v*polynomial(LOG[-16:], v*v//D)//(D*D)
    require(0 < g < D, "log domain")
    b = D.bit_length() - g.bit_length()
    if g << b < D:
        b += 1
    z = g << b
    require(D <= z < 2*D, "binary normalization")
    w = D*(z-D)//(z+D)
    return b*LOG2 - w*polynomial(LOG, w*w//D)//D + 1


def top(k):
    # Strict lower bound for acos(-1/k)/sqrt(k^2-1).
    require(D < k < 4*D, "sector range")
    a = isqrt(k*k-D*D)+1
    t = D*(k-D)//(k+D)
    return PI*D//a - ceil(2*D*polynomial(ATAN,t,True), k+D) - 1


def tangent(u):
    # Enclose (exp(-u)-1+u)/u^2 and invert for the point of contact.
    require(0 < u < D, "contact range")
    lo = polynomial(TAN_LO, u)
    hi = polynomial(TAN_HI, u, True)
    c = D*D//hi-D
    C = ceil(D*D, lo)-D
    require(D < c <= C and C-D < u < c, "tangency")
    k = ceil((C-u)*D**3, (D-u)*D**2 + u*u*lo)
    require(c <= k, "sector")
    return c, k


JOIN = 158*D//100


def inner(n=120000):
    # Close to c=1 a fifth-power mesh resolves the integrable singularity.
    left = None
    for i in range(1, n+1):
        c, k = tangent(818*D*i**5//(1000*n**5))
        right = min(JOIN, c)
        if left is not None:
            yield left, right, bottom(left), top(k)
        if right == JOIN:
            return
        left = right
    raise ArithmeticError("incomplete tangent grid")


# On the outer region use amplitudes in units of 1/S.
S, BASE, E = 10**9, 100000, 10**24


def exp_table(step, length):
    q = F(step, S)
    partial = sum(q**i/factorial(i) for i in range(10))
    lo = int(E*partial)
    hi = int(E*(partial + 2*q**10/factorial(10)))+1
    low, high = [E], [E]
    for _ in range(1, length):
        low.append(low[-1]*lo//E)
        high.append(ceil(high[-1]*hi, E))
    return low, high


# exp(z/S) lies between the products of the two lower / upper table
# entries, divided by E^2. z is nonnegative throughout.
COARSE_LO, COARSE_HI = exp_table(BASE, 20*S//BASE+1)
FINE_LO, FINE_HI = exp_table(1, BASE)
EE = E*E


def exp_hi(z):
    i, j = divmod(z, BASE)
    return COARSE_HI[i]*FINE_HI[j]


def gain(c, z, side, upper):
    # side = +1 gives B(z), -1 gives A(z).
    i, j = divmod(z, BASE)
    e = COARSE_HI[i]*FINE_HI[j] if upper else COARSE_LO[i]*FINE_LO[j]
    K = S+c
    if side > 0:
        t = (K-z)*e
        return (ceil(t, EE) if upper else t//EE)-K
    t = (K+z)*EE
    return K-(t//e if upper else ceil(t,e))


def tighten(c0, c1, theta, side, current, donor, bins):
    # Bracket the magnitude p one delay before an extremal value.
    low, cap = 0, donor
    while cap-low > 1:
        q = (low+cap)//2
        if gain(c0,q,side,False) >= current:
            cap = q
        else:
            low = q
    # Interval propagation over the preceding delay and a left sum.
    b = gain(c1,donor,side,True)
    cut = max(theta, ceil(S*(cap+b), donor+b))
    total = 0
    for j in range(bins):
        r = cut*bins+(S-cut)*j
        z = min(donor, ceil(S*bins*(cap+b), r)-b)
        total += gain(c1,z,side,True)
    integral = ceil((cut-theta)*b*bins + (S-cut)*total, S*bins)

    # Any split q works. Balance the two upper bounds by bisection.
    left, right = 0, cap
    while right-left > 1:
        q = (left+right)//2
        if gain(c1,q,side,True)*S + theta*q >= S*integral:
            right = q
        else:
            left = q
    return min(current, max(gain(c1,right,side,True), integral-theta*right//S))


def sector(c0,c1,tau,bins=128,rounds=160):
    theta = S*EE//exp_hi(tau)
    require(0 < theta < 3*S//4 and S < c0 < c1, "outer domain")
    M = ceil((S-theta)*(ceil(S*exp_hi(c1),EE)-c1-S), S)
    m = ceil((S-theta)*gain(c1,M,-1,True), S)
    require(0 < m < c0 and 0 < M < 20*S, ("initial bounds",c0,m,M))
    for _ in range(rounds):
        m = tighten(c0,c1,theta,-1,m,M,bins)
        M = tighten(c0,c1,theta,1,M,m,bins)
        require(m > 0 and M > 0, "positive amplitudes")
    m += 1
    require(m < c0, "decreasing branch")
    k = ceil(D*gain(c1,m,1,True), m)
    i,j = divmod(m,BASE)
    require(c1*(D//S) <= k and (c1-m)*COARSE_LO[i]*FINE_LO[j]*D >= k*S*EE,
            ("sector endpoint",c0,m,k))
    return k

# Heights in millionths at right endpoints 1.58, 1.62, ..., 3.18.
# These are proposals only. Each individual box is checked at its own top.
HEIGHTS = (
    132300, 98900, 77700, 62200, 50800, 42200, 35500, 30150, 25870,
    22360, 19460, 17040, 15000, 13260, 11770, 10480, 9360, 8380, 7520,
    6760, 6080, 5480, 4940, 4460, 4020, 3630, 3280, 2960, 2670, 2400,
    2160, 1940, 1740, 1550, 1380, 1220, 1080, 945, 820, 710, 605,
)


def outer():
    for i in range(800):
        c0 = 158*S//100 + i*S//500
        c1 = c0 + S//500
        j,r = divmod(i,20)
        height = ((19-r)*HEIGHTS[j] + (r+1)*HEIGHTS[j+1])*50
        low = ceil(bottom(c0*(D//S))*S, D)
        high = low+height
        k = sector(c0,c1,high)
        require(high*(D//S) <= top(k), ("frequency bound",c1,high,top(k)*S//D))
        yield tuple(z*(D//S) for z in (c0,c1,low,high))

# Compact Popov check in the angle and normalized frequency coordinates.
R = 10**14


class Band:
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return Band(self.lo+other.lo, self.hi+other.hi)

    def __neg__(self):
        return Band(-self.hi,-self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        a,b,c,d = self.lo,self.hi,other.lo,other.hi
        ends = (a*c,a*d,b*c,b*d)
        return Band(min(ends)//R, ceil(max(ends),R))

    def __truediv__(self, other):
        require(self.lo >= 0 and other.lo > 0, "division")
        return Band(R*self.lo//other.hi, ceil(R*self.hi,other.lo))


def trig(t):
    # Centre Taylor polynomials of degree 32, enlarged by a Lipschitz radius.
    x = (t.lo+t.hi)//2
    require(0 <= x <= 4*R, "trig range")
    v = R
    cs = sn = 0
    for j in range(33):
        term = v if j%4 < 2 else -v
        if j%2:
            sn += term
        else:
            cs += term
        v = (x*v)//(R*(j+1))
    # In grid units the jth positive term has error <= sum 4^i/i! < 81.
    err = t.hi-x + 33*81 + ceil(R*4**33, factorial(33))
    return Band(sn-err,sn+err),Band(cs-err,cs+err)


def frequency():
    pi = Band(PI*R//D, ceil((PI+1)*R,D))
    one = Band(R,R)
    two = one+one
    four = two+two
    require(trig(Band(135*R//100,135*R//100))[1].hi*4 < R, "angle")
    require(trig(Band(19*R//10,19*R//10))[1].hi*4 < -R, "T(4)")
    for i in range(270):
        angle = Band(i*R//200,(i+1)*R//200)
        theta = pi-angle
        s,d = trig(angle)
        s.lo = max(0,s.lo)
        den = theta+s*d
        ratio = s/den
        require(36*(R*R-ratio.hi**2)>25*R*R, "tail")
        J = s*s
        B = J*ratio
        V = -(theta*ratio)
        for j in range(120):
            y = Band(j*R//100,(j+1)*R//100)
            sn,cs = trig(theta*y)
            C = d+B*y*y
            if j < 80:
                test = d*d+J*y*y+C*cs+V*y*sn
            else:
                test = (two*J + (two*B+two*V*theta-C*theta*theta)*cs
                        - (four*B*theta+V*theta*theta)*y*sn)
            require(test.lo > 0, ("frequency cell", i, j, test.lo))


def main():
    # Inner eventual lower bound 9/20 and correct feedback sign there.
    require(100*exp_hi(158*S//100) < 486*EE, "e^1.58")
    require(9*exp_hi(7*S//10) < 20*EE, "e^0.70")
    require(9*sum(F(31,20)**i/factorial(i) for i in range(5)) > 40, "f(9/20)")
    frequency()
    beyond = count = 0
    last = D
    total = 0
    for name, group in (("inner", inner()), ("outer", outer())):
        area = 0
        for n,(a,b,lo,hi) in enumerate(group,1):
            require(D < a < b and last <= a and D//2 < lo < hi, "rectangle")
            if "--boxes" in sys.argv:
                print(a,b,lo,hi)
            area += (b-a)*(hi-lo)
            if 1000*a >= 1772*D:
                beyond += (b-a)*(hi-lo)
                count += 1
            last = b
        print(name,n,"boxes, area",F(area,D*D),flush=True)
        total += area
    require(last == 318*D//100, "right endpoint")
    print("c >= 1.772", count, "boxes, area", F(beyond,D*D))
    print(json.dumps({"interval": [str(F(total,D*D))]*2}))


if __name__ == "__main__":
    main()
