"""Wilhelm–Heinrich, uniqueness on the explicit union in README.md.

Rational checks in A-D, F, H, I, N, R, S, U and the harmonic extension.
Binary64 enclosures with explicit allowances in E, O, P, Q and the section extension.
The analytic reduction, including Smith's theorem, needs human review.
"""
import json
from fractions import Fraction as F
from math import factorial, isqrt


def check_identity():
    # Integer coefficients suffice after multiplication by 12*w**2.
    # A key lists the powers of u, y, z, w, delta, in that order.
    class Poly(dict):
        def __add__(self, other):
            out = Poly(self)
            for key, c in as_poly(other).items():
                out[key] = out.get(key, 0) + c
            return out

        __radd__ = __add__

        def __sub__(self, other):
            return self + (-1)*other

        def __mul__(self, other):
            out = Poly()
            for left, a in self.items():
                for right, b in as_poly(other).items():
                    key = tuple(x+y for x, y in zip(left, right))
                    out[key] = out.get(key, 0) + a*b
            return out

        __rmul__ = __mul__

        def __pow__(self, n):
            out = as_poly(1)
            for _ in range(n):
                out = out * self
            return out

        def diff(self, i):
            out = Poly()
            for k, c in self.items():
                if k[i]:
                    out[k[:i] + (k[i]-1,) + k[i+1:]] = k[i]*c
            return out

    def as_poly(c):
        return Poly({(0,)*5: c}) if isinstance(c, int) else c

    u, y, z, w, d = [Poly({(0,)*i + (1,) + (0,)*(4-i): 1}) for i in range(5)]
    p, E = w*w, u*u + y*y
    H = 1 + 4*p
    g = (1+2*p)*u*u + 2*w*u*y + 2*p*y*y
    # B = 12*w*P.  D(B) is w times its angular-time derivative.
    B = (-12*w*g*z + 3*(1+2*p)*u**4 - 6*p*y**4
         + 3*w*(u**3*y-u*y**3) + 6*p*E**2 + 4*d*u*u*y - 8*w*d*u**3)

    def D(A):
        return (w*y*A.diff(0) + w*(z-u)*A.diff(1)
                + (u*y-z+w*u*z-d*u)*A.diff(2))

    DB = D(B)
    lhs = (12*H+4*d)*w*z*u*u
    rhs = (3*p*E**2 + (9+24*p)*p*E*u*z + 24*w*p*z*z*(u+2*w*y)
           - (8+24*p)*w*d*u*E + DB)
    if any((lhs-rhs).values()):
        raise ArithmeticError("angular polynomial identity failed")

    r, t = 3*u*y*y-u**3, 3*y*u*u-y**3
    lhs = 8*w*u*u*(y+w*z)**2
    rhs = w*(E**2+(r+4*w*t)*z+8*p*u*u*z*z) + D(u**3*y-u*y**3+w*E**2)
    if any((lhs-rhs).values()) or any((r*r+t*t-E**3).values()):
        raise ArithmeticError("triple-angle identity failed")

    # A3. Clear denominators for the symbol and its tangent at 1.
    lam = u
    den = 1 + 2*p*(1+lam) + p*p*(lam-1)**2
    num = lam + p*(lam-1)**2
    Z = 1+p*(lam-1)
    require(not any((den-Z*Z-4*p).values()))
    require(not any((num.diff(0)*den-num*den.diff(0)
                     - (1+(-5)*p*p+2*p*(1+2*p)*lam+p*p*lam**2)).values()))
    require(not any(((4+p)*den-4*(1+p*lam)**2-p*(p*lam-3-p)**2).values()))
    require(not any((num*H**2-den*(H+(1+2*p)*(lam-1))
                     +p*(lam-1)**2*((1+2*p)*Z-p*(5+12*p))).values()))

    # B5. In (q, q', q''+q) = (u,y,z), a total derivative has zero mean.
    lhs = u**3*z + 2*u*y*z
    rhs3 = ((2+(-1)*d)*u**4 + w*(u**4*z + 9*u*u*y*z
                            + 6*y*y*z + 6*u*(z-u)*z))
    primitive15 = (-30*w*u*y*z - 10*d*u**3 + 10*u**3*y
                   + u**5 - 5*w*u**3*z)
    require(not any((w*(15*lhs - 5*rhs3) - D(primitive15)).values()))
    residual = (1+d)*y*y*z + u*u*y*z - w*(u*y*y*z + 2*y*(z-u)*z)
    primitive12 = -12*w*y*y*z + 4*d*y**3 + 6*u*u*y*y + 3*u**4
    require(not any((12*w*residual - D(primitive12)).values()))

    # Part R. Exact polynomial identities used for the chord gap,
    # the L9 weight and a shorter coefficient bound below gain 3.
    x, l, r, p, d = u, y, z, w, d
    P = (1+x)*(x*x+x+p)
    S = 1+p+2*(l+r)+l*l+l*r+r*r
    A = p-l*r*(2+l+r)
    require(not any((A+S*x-P-(x-l)*(r-x)*(2+l+r+x)).values()))
    s, k = 1+x, d**2+d+p
    den = s**2+d*s+k
    num = 3*d*s**2+(8*k+d**2)*s+3*d*k
    require(not any((P-(1+d)*k-(x-d)*den).values()))
    require(not any((2*(d*s+2*k)*den.diff(0)-d*den-num).values()))
    # Scale the sum of squares by 6144 and use z=8s-7.
    Z = 8*s-7
    lhs = 6144*(2*s**4)-(384*Z)*(3*s**2+15*s+1)
    rhs = (3*Z**4+66*Z*(Z-4)**2+384*(Z-4)**2
           +48*(Z-2)**2+6*Z**2+18*Z+867)
    require(not any((lhs-rhs).values()))


def require(ok):
    if not ok:
        raise ArithmeticError("a uniform bound failed")


_SCALE = 10**12


def up(x):
    return F(-((-x * _SCALE) // 1), _SCALE)


def root(x):
    require(x >= 0)
    return F(isqrt((x * _SCALE**2) // 1) + 1, _SCALE)


def strip(lo, w):
    # Entire closed omega slab, restricted to omega > 0.
    t, p = lo*lo, w*w
    H = 1 + 4*p
    eps = 1 / (5 + 32*t)
    m = 1 + p*eps
    denom = 2 - (p + m*(m+1))/(t+6)
    require(denom > 0)
    pM = m * (p + m*(m+1)) / denom
    K = 2 - 2*p
    B = 2*pM / (1 - 2*p)
    J2 = pM - t
    wf = root(J2)
    f = None
    ell = root((H + 2*J2) / K)
    L = up((ell + root(ell*ell + 4*B)) / 2)
    nu = F(0)
    R = None

    for _ in range(44):
        # Fourier estimate, with the previous lower bound on nu.
        require(0 <= nu <= 1 and K >= F(3, 2))
        ratio = (nu + t*(1-nu)**2) / (1 + 2*p*(1+nu) + p*p*(1-nu)**2)
        for n in (1, 2, 4, 8, 16, 32):
            mass = nu*(n+1)**2 - 1
            if mass > 0:
                rhs = root(1/K) + p*root(2*eps*n/(1+2*t))
                L = min(L, up(rhs * root(nu*n*(n+2) / (ratio*mass))))
        if nu > 0:
            # All frequencies
            C0 = (1+2*p)**2/(4*(5+12*t)*(1+4*t)**2)
            gap = 1/H-C0*f*f
            if gap > 0:
                rhs = root(1/K)+root((1+p/4)*F(22,7)*eps*w**3*root(1/nu))
                L = min(L, up(rhs*root(1/gap)))
        if 4*nu > 1:
            # First harmonic of r squared, with centered r bound from (A4)
            Dmin = 1 + 2*t*(1+nu)
            sup_r = R + p*p*eps
            alpha2 = 8*eps*p*p*(4 + 9*p/4)/(Dmin*K*K)
            tmp = root(1/K + alpha2) + sup_r*p*root(2*eps/Dmin)/K
            L = min(L, up(tmp*root(3*nu/(ratio*(4*nu-1)))))
        a = up(L*root(eps))
        speed = 1 - w*eps/2 - a*(root(1/(1+t))/2 + 3*w*wf/(4*(1+t)))
        if speed > 0:
            nu = max(nu, -up(-speed**2))
        if nu > F(1, 4) and f is not None:
            nu = max(nu, 1 - up(f*f / (4*nu-1)))
        require(0 < nu <= 1)
        share = min(1, (1-nu)/(4*nu-1)) if 4*nu > 1 else 1
        D = 1 + t*nu*(4 - 3*share)
        T = up(F(44, 7)*root(1/nu))
        C = up(T*root(F(1, 12)))
        x = up(a*root(1+wf*wf))
        rdot = w*x/(3*K-4)
        R = up(min(C*rdot, root(T*p*root(eps/K)*rdot)))
        K = max(K, 2-R)
        basic = up(C*a*root((1+wf*wf)/D))
        f = basic if f is None else min(f, basic)
        # Refine the energy estimate.
        Q = 2 + T*f
        if 4*nu > 1:
            Q = min(Q, up((root(2) + 8*root(nu/3)*f/(4*nu-1))**2))
        S = T*f/2
        H2 = min(4+S*S, 2*Q)
        W = (H2 + root(1+16*p)*f*root(Q*H2))/8 + p*Q*f*f
        G = root(W/D)
        f = min(f, up(a*G))
        wf = min(wf, up(w*f))
    k = F(3, 4) + 2*p
    D1 = min(S*S/4 + k*S*root(Q)*f,
             (1+root(1+4*nu*k*k))/(2*nu)*Q*f*f)
    rhs = (L**2*(1+D1+2*w*root(H*Q)*f*G)
           + (F(2, 3)+2*p)*w*root(eps)*S*L)
    return up(rhs/(1+4*t))


def check_strip():
    bins = 128
    bound = max(strip(F(i, 2*bins), F(i+1, 2*bins)) for i in range(bins))
    require(bound <= F("0.944406456211") < 1)
    return bound


def check_wedge():
    # Terminating decimals denote exact rationals.
    w, delta = F(1, 40), F(1, 10**4)
    p, m = w*w, 1 + delta
    K = 2 - 2*p
    require(K >= F(3, 2))
    require(m*(p+m*(m+1)) < F('2.01'))

    def bound_L(L, pM):
        # (1): B <= 4 pM and J^2 <= pM.
        require(L*L > 4*pM)
        require((L*L - 4*pM)**2 * K > (1 + 4*p + 2*pM)*L*L)

    bound_L(F(4), F('2.01'))

    # (2): log(40) < 4, log(2) < 1, log(3) < 6/5.
    for z, limit in [(4, 40), (1, 2), (F(6, 5), 3)]:
        require(sum(F(z)**k / factorial(k) for k in range(12)) > limit)
    require(w * (1 + 2*4 + 1) <= F(1, 4))
    require(F(44, 7) + 4*F(6, 5) + F(2, 4) < 12)

    def period(u):
        return 12*w + 8*u

    def improve(L, u, pM, newL):
        # (3), then (4), then (1).
        require(u**3 > 3*period(u)*(m+u)*(1+p)*delta*L*L)
        require(2*m*p+(1+p)*u*u+2*period(u)*delta*L*L < pM)
        bound_L(newL, pM)

    improve(4, F('0.24'), F('0.067'), F('1.1'))
    improve(F('1.1'), F('0.07'), F('0.0064'), F('0.75'))
    u, pM = F('0.05'), F('0.0039')
    L, wa = F('0.733'), F('0.00733')
    improve(F('0.75'), u, pM, L)
    require(wa*wa >= delta*L*L)
    require(3*12*(m+u)*(1+p) < F('6.3')**2)
    require(F('1.002')**2 >= max(1+pM, 1+p, m))
    require(36*F('1.002')*(F('1.002')+w) < F('6.3')**2)
    # At q extrema: |x| <= (m+1+u) u and U <= 2.4 u^2.
    require(m + 1 + u <= F('2.06'))
    require(F('2.06')**2 < 2*(1 - F('2.06')*u)*F('2.4'))
    require(F('2.4') + F('2.06') + F('0.5') <= 5)
    require(F('1.001')**2 >= m)

    def profile(R, N0, Y, xi, N, e, nextR):
        u = wa*R
        require((1+p)*R*R + 2*period(u) <= N0*N0)
        require((wa*N0)**2 + w*wa*(F('1.001')*N0+w*R) < Y)
        require(min(period(u), period(u)*(delta+3*u)+(2*u/3+2*Y)*R**2) < xi)
        require((1+p)*R*R + 2*xi <= N*N)
        t = wa*N
        require(N*(t/2+2*delta*(t+w*F('1.001'))
                   +2*u*(t+2*w*F('1.001'))) < e)
        require(F('1.733')**2 > 3)
        require((F('1.733')*(1+e)+e)**2+2*xi < nextR**2*(1-11*p))

    rows = [
        '6.3 6.41 0.0035 0.67 6.41 0.21 2.7',
        '2.7 2.87 0.001 0.14 2.76 0.036 2',
        '2 2.2 0.00068 0.064 2.04 0.020 1.85',
        '1.85 2.06 0.00062 0.052 1.88 0.017 1.82',
        '1.82 2.04 0.00062 0.05 1.85 0.016 1.82']
    for row in rows:
        R, N0, Y, xi, N, e, nextR = map(F, row.split())
        profile(R, N0, Y, xi, N, e, nextR)
    u = R*wa
    require(11*p*R*R + 2*xi + 4*e*R + 2*e*e < F('0.241'))
    g4 = (9*(1+e)**4 + 6*F('0.241')*(1+e)**2)/5
    g = F('1.222')
    kurt = F('2.35')
    require(g4 < g**4 and (g+e)**4 < kurt)

    t1, t2, t3, t4 = map(F, ('0.070', '0.045', '0.022', '0.091'))
    d = R/(1-u)
    require(wa*R*(kurt+4*R**2)/3 < t1)
    require((3-2/m)*wa*R**2*d < t2)
    require(2*(Y*R*d + 2*Y*d*d + 2*p*R*d) < t3)
    require(2*wa*R*d*d < t4)
    require(u < F('0.014'))
    upper = F(2, 3)*kurt + t1 + t2 + t3 + t4
    lower = (1-F('0.014'))/L**2
    require(upper < lower)
    return lower, upper


# Part C. A bound for every cycle at gain at least seven.
def exp_bounds(x):
    # Truncate at 48, bound terms from degree 49 by a geometric series.
    require(0 <= x < 50)
    term = total = F(1)
    for j in range(1, 49):
        term = term * x / j
        total += term
    return total, total + (term*x/49) / (1 - x/F(50))


def neg_exp(x):
    lower, upper = exp_bounds(x)
    return 1/upper, 1/lower


def _decay(t):
    # Degree 9 is a lower Taylor bound at t/32, then square 5 times.
    require(0 <= t <= 32)
    x = F(1)
    for k in range(9,0,-1):
        x = 1 - x*t/(32*k)
    require(x>0)
    for _ in range(5):
        x = F((x*x*10**10)//1,10**10)
    return x


def slope_bound(A,L,b):
    """If P >= A, gain >= L and mu <= b, lower bound 1+m."""
    A,L,b=map(F,(A,L,b))
    require(L>=6 and F(2,5)<=A<1 and 0<b<=1)
    require(A*L>=3 and 4*L*L*A*(1-A)>=b)
    r = (2+(1+b)/(A*L))/8
    R = (1-r)*A*A
    require((F(1,2)-r/3)*A**3 > (1-A/2)/(L*L))
    c = (F(1,2)-r/3)*A**3 + (1+b)*A*A/(2*L) + b*(1-A/2)/(L*L)
    require((1+L*R)**2*2*R > F(22,7)*(A*A+2*(1-A/2)/L)**2)
    z = (1+b)/2
    tau = (1-b)**2/24
    total = _decay(F(1)) + (1+L*R)*_decay(z)*(1+tau)
    for i in range(20):
        low, high = F(i,4), F(i+1,4)
        # Moments of s^k and (1-s/L)*s^k on [low, high].
        I = [(high**k-low**k)/k for k in range(1,6)]
        W = [I[k]-I[k+1]/L for k in range(4)]
        exponent = (z*(W[0]-W[1]/L) + R*W[2]/2 + c*W[3]/6)/W[0]
        total += L*c*W[0]*(1+tau*(1-high/L)**2)*_decay(exponent)
    return F((total*10**5)//1,10**5)


def force_slope(N, L, u, b, A, Z):
    # Given n >= N, lambda >= L, u <= mu <= b, force P > A.
    require(N > 1 and L >= 7 and 0 <= u < b <= 1 and 0 < A < 1)
    D = L*((F('0.75') - F('0.121')*b)*N-F('0.75')) - F('1.444')
    h = min(D, F(10))
    require(h >= 1)

    def decay_lower(z):
        return neg_exp(z)[0] if z < 32 else F(0)

    def g_lower(z):
        first = 1-neg_exp(z)[1]
        if u == 0:
            return first
        return first + u/(1-u)*(first-u*(1-decay_lower(z/u)))

    def H_upper(z):
        e = neg_exp(z)[1]
        return (1+z)*e if b == 1 else (e-b*decay_lower(z/b))/(1-b)

    require(Z >= 2 and N*(H_upper(Z) + neg_exp(h)[1]) < 1-A)
    require(L*(N*g_lower(Z)-Z)+u*(D-h) >= 0)


def check_slope(L):
    require(L == 7 and 1-2/L > F(70, 100))
    require(4*exp_bounds(F(1))[0]-5*exp_bounds(F(1, 2))[1]-2 > F('0.629'))
    require(exp_bounds(F('0.694'))[0] > 2)
    # Rows in increasing mu, columns for the four successive slopes.
    # Each integer is 100 times the time witness Z in (R).
    witnesses = [
        (334, 433, 526, 591),
        (350, 454, 551, 619),
        (363, 472, 573, 643),
        (377, 488, 592, 665),
        (392, 503, 610, 684),
        (406, 517, 627, 703),
        (421, 529, 643, 720),
        (435, 545, 658, 737),
        (451, 561, 672, 753),
        (467, 578, 686, 770),
    ]
    targets = [82, 91, 96, 98]
    require(len(witnesses) == 10)
    for i, row in enumerate(witnesses):
        u, b = F(i, 10), F(i+1, 10)
        A = F(70, 100)
        for target, z in zip(targets, row, strict=True):
            N = slope_bound(A, L, b)
            A = F(target, 100)
            force_slope(N, L, u, b, A, F(z, 100))
        require(A == F(98, 100))


def check_pulse():
    def exp_lower(x):
        require(x > 0)
        term = total = F(1)
        for k in range(1, 41):
            term = term*x/k
            total += term
        return total

    # Entry and tail constants
    require(F(1, 50) + F(1, 81) < F(1, 30))
    require(F(8, 7)*F(1, 7)*F(1, 50) < F(1, 100))
    require(exp_bounds(F(1))[1] < 3)
    require(exp_bounds(F(1, 2))[1] < F(7, 4))
    require(exp_lower(F(63, 10)) > 500 > 7**3)
    require(10*49*(F(1, 45000) + F(1, 10**5)) < F(1, 50))
    require(2 + F(5, 7) < 3 < F(63, 10))

    require(exp_lower(F(7, 10)) > 2)

    # Integer enclosures on a grid of spacing 1/D. Endpoints of
    # the 78 parameter rectangles and all initial vectors are exact.
    D, n = 588*10**14, 500
    require(D % (84*50) == 0 and D % 49 == 0)

    def up(x, y):
        require(y > 0)
        return -((-x)//y)

    def push(vec, z, a0):
        # Ignore diagonal losses first. The resolvent bounds
        # components throughout the step, then restore one loss.
        r, s, t = vec
        require(0 <= z < n**3*D)
        r = up((n*n*r+n*s+t)*n*D, n**3*D-z)
        t_top = t+up(z*r, n*D)
        s += up(t_top, n)
        t = up(t*n*D, n*D+a0)+up(z*r, n*D)
        return r, s, t

    # Upper bound for u at successive earlier mesh points
    rise = [D//100]
    for _ in range(7*n):
        rise.append(up(rise[-1]*10*n, 10*n+9))
    for i in range(12):
        a0, a = i*D//84, (i+1)*D//84
        start = [(D, 0, 0), (0, D//7, 0), (0, 0, D//49)]
        for z in rise[-2::-1]:
            start = [push(vec, z, a0) for vec in start]
        for j in range(i+1):
            b0, b = j*D//84, (j+1)*D//84
            # Lowercase and uppercase give lower and upper endpoints.
            u = U = D//100
            v = D*u//(D+a)
            w = D*v//(D+b)
            V = b//50 + up(U*D, 9*D//10+a0)
            W = D//50 + up(U*D**2, (9*D//10+a0)*(9*D//10+b0))
            vectors = start
            area = 0
            for _ in range(12*n):
                require(0 <= u <= U and 0 <= v <= V and 0 <= w <= W)
                # Bounds over the whole next step
                Umax = up(U*n, n-1)
                Vmax = V+up(Umax, n)
                Wmax = W+up(Vmax, n)
                umin = u-up(u*Wmax, n*D)
                vmin = v-up(a*v, n*D)
                wmin = w-up(b*w, n*D)
                require(umin >= 0 and Wmax < n*D)
                area += umin
                vectors = [push(vec, Umax, a0) for vec in vectors]
                # Endpoint enclosures by variation of constants
                u = u + u*(D-Wmax)//(n*D)
                U = up(U*n*D, n*D-D+wmin)
                v = (n*v+umin)*(n*D-a)//(n*n*D)
                V = up(V*n*D, n*D+a0)+up(Umax, n)
                w = (n*w+vmin)*(n*D-b)//(n*n*D)
                W = up(W*n*D, n*D+b0)+up(Vmax, n)
            require(area > D*n and 2*w > 7*D and U < D//10**5)
            B = F(10) if b >= a0 else F(10*a0, 10*a0-9*b)
            F0 = F(area, D*n)
            R0 = F(D, 7*a)
            budget = F(63, 10)*F0*R0-F(1, 50)-F(7, 10)
            exp_min = exp_lower(budget)
            for r, s, t in vectors:
                cost = F(r+B*(7*s+49*t), D)
                require(cost*R0**3 < exp_min)


def check_boxes():
    def width(p):
        return p/(5+32*p)

    require(width(F(1, 1600)) == F(1, 8032) > F(1, 10000))
    require(width(F(1, 4)) == F(1, 52))
    a, b = F('0.491'), F('0.493')
    require(0 < a <= b and 2*b < 1)
    require(1/(2*a)-1 <= width(a*a/(2*b)**2))
    a, b, c, d = map(F, ('0.00000025', '0.0000005', '0.999996', '0.999997'))
    require(0 < a <= b and 0 < c <= d and b+d < 1)
    require(b*d/(a+c)**2 <= F(1, 1600) and 1/(a+c)-1 <= F(1, 10000))
    a, b = F(1, 10), F(1, 7)
    require(0 < a <= b and 1/b >= 7)
    # K = 2/(u3+u5), ratio min/max >= a/b on each square.
    for a, b, low, high in [
            (F(38, 100), F(40, 100), 2+F(1, 32), F(11, 4)),
            (F(24, 100), F(26, 100), F(11, 4), F(45, 4))]:
        require(0 < a < b and a/b >= F(1, 2) and low <= 1/b < 1/a <= high)
    # A nonsquare box including the formerly open 1:2 case, k/S = 2.
    a, b, c, d = F(1, 6), F(1, 5), F(3, 10), F(1, 3)
    require(0 < a < b < c < d and a/d == F(1, 2))
    require(F(11, 4) <= 2/(b+d) < 2/(a+c) <= F(45, 4))
    require(1/(a+d) == 2)


def check_harmonic():
    # Part D. Scale both frequency and logarithmic derivative by sqrt(c).
    D, r0 = F(3, 4), F(4, 5)
    require(r0**2 <= F(16, 25))
    require(F(16, 25)/(10+16*F(16, 25)) >= F(1, 32))
    scale = 10**12

    def fl(x):
        return (x*scale)//1

    def sqrt_down(x):
        require(x >= 0)
        return F(isqrt((scale**2*x)//1), scale)

    def root(x):
        return sqrt_down(x)+F(1, scale)

    def grid():
        # Cosine and sine of the first two harmonics, scaled by 10^12.
        c = F(0)
        for _ in range(5):
            c = sqrt_down((1+c)/2)
        s = sqrt_down(1-c*c)
        require(F('0.04') < s < F('0.1'))
        x, y = scale, 0
        for _ in range(128):
            yield x, y, (x*x-y*y)//scale, (2*x*y)//scale
            x, y = (c*x-s*y)//1, (s*x+c*y)//1

    def cubic(A, B, C, low, end=0):
        # Aq - Bq^2 - Cq^3 for q>=-low/10, q<=-end/10 if end>0.
        require(C > 0)

        def val(n):
            return -((n*(100*A+n*(10*B-n*C)))//(1000*scale))

        top = max(val(low), val(end)) if end else val(low)
        disc = B*B+3*A*C
        if disc <= 0:
            return top
        h = isqrt(disc)+1
        if 10*(h-B) < -3*low*C or (end and 10*(h-1-B) > -3*end*C):
            return top
        return max(top, -((3*B*disc-B**3-2*h*disc)//(27*C*C*scale)))

    def upper(A, B, C, low, penalty):
        if penalty == 0:
            return cubic(A, B, C, low)
        # Subtract penalty*max(0,-q-3/10)^2
        require(penalty % (100*scale) == 0)
        return max(cubic(A, B, C, 3),
                   cubic(A-3*penalty//5, B+penalty, C, low, 3)
                   -9*penalty//(100*scale))

    def phase(lo, hi, low, z0, data):
        g, a1 = F(data[-2], 100000), F(data[-1], 100000)
        a, b = data[:-2:2], data[1:-2:2]
        for k, bound in enumerate((2, 3, 9)):
            require(sum((abs(u)+abs(v))*j**k for j, (u, v) in enumerate(zip(a, b), 1)) < 100000*bound)
        require(0 < lo <= hi <= 1 and hi*(100+low*low) <= 20*low)
        require(0 < g and 0 < a1)
        delta = F('.0007')
        penalty = -5*scale**2//2 if low == 6 else 0
        for i in range(-256, 257):
            t = F(i, 256)
            for sign in (1, -1):
                x, y = sign*(1-t*t)/(1+t*t), sign*2*t/(1+t*t)
                u, v, J = F(1), F(0), F(1)
                for m, n in zip(a, b):
                    u, v = u*x-v*y, u*y+v*x
                    J += (m*u+n*v)/100000
                B = 4*g+J*F(3, 2)*(1+x)-delta
                for p in (lo, hi):
                    A = a1-J*((1+x)/p+F(3, 2)*y)
                    for r in (lo, hi):
                        # A rounds up and B,C down. Allow 2 units for Q < 0.
                        S = upper((1+fl(A))*scale, fl(B)*scale, fl(g*r)*scale, low, penalty)
                        require(J-g*D-z0-delta > F(S+2, scale))

    def check(l, u, p, q, low, z0):
        m, r, dv, dr = (l+u)/2, (p+q)/2, (u-l)/2, (q-p)/2
        t, z = l*l, u*u

        def symbol(j):
            x, y = r*(1-j*j*m*m), 2*j*m
            return x/(x*x+y*y), -y/(x*x+y*y)

        e, f = symbol(1)
        e, f = (2+D)*e, -(m+(2+D)*f)
        turn = max(0, F('.65')*(F('.92')-m))
        mult = F(11, 5) if low == 6 and m < F('.596') else F(0)
        if mult:
            turn = F('.21')
        e, f = e+turn*f, f-turn*e
        den = root(e*e+f*f)
        e, f = e/den, f/den
        require(e >= 0 and f >= 0 and e*e+f*f <= 1)
        n = e*p*(1-z)/(p*p*(1-z)**2+4*z)
        n += f*min(2*l/(q*q*(1-t)**2+4*t), 2*u/(q*q*(1-z)**2+4*z))

        def c(j):
            return 4*q*q+((2*j+1)**2*t*t*q*q+4*t)/((j*j*t-1)*((j+1)**2*t-1))

        G = (1-t)/(p*p*(1-t)**2+4*t)
        g2 = (4*t-1)/(q*q*(4*z-1)**2+16*z)
        R = max(2*q+F('.07')+4*(m-F('.62'))**2, 2*q+F('.08')+F('1.6')*(m-F('.7')),
                2*q+F('.24')+3*(m-F('.8')), F('.54')/root(G))
        if l < F('.61'):
            gap = max(0, F('.6')-l)
            R = max(R, 2*q+F('.079')+F('1.6')*gap+43*gap**2)
        T = (R+sqrt_down(R*R-c(8)))/2
        require(T*(R-T) >= c(8)/4)
        for j in range(7, 1, -1):
            require(T > 0)
            T = R-c(j)/(4*T)
        require(T > 0)

        h = max(0, min(1, max(F('3.31')-F('3.87')*m, F('2.71')-3*m)))
        x, y = symbol(2)
        X, Y = symbol(-1)
        x, y = x+X, y+Y
        delta = 3*dr/(16*t)+dv*(2*root(1+z)/(p*p*(1-t)**2+4*t)
                                +4*root(1+4*z)/(p*p*(4*t-1)**2+16*t))
        a = R*G+((1-h)*root(x*x+y*y)+delta)**2/(4*T*g2)
        b = max(0, F('1.07')-F('1.22')*m)
        if mult:
            b = F('.39')-(m-F('.58'))
        v, w = -h*(e*x-f*y), -h*(f*x+e*y)
        A, B = root(a*a+b*b), root(v*v+w*w)
        H = max(n, F('2.19')-F('1.9')*m) if m < F('.96') else min(F('.4'), 8*root(G))
        m1 = F('1.25')-F('3.6')*(m-F('.62')) if m < F('.82') else max(0, F('3.4')-F('3.5')*m)
        m1 = min(m1, F('2.8')*a*a/H)
        if mult:
            H = F('1.08')-F('3.3')*(m-F('.58'))
            m1 = F('1.86')-8*(m-F('.58'))
        require(0 < H <= 2 and 0 <= m1 <= 5*H and A <= 2 and B <= 2)

        def coefs(i, j, t):
            x = r*(1-t*t)+4/r
            return [fl(k) for k in (i*x-4*j*t, j*x+4*i*t, 4*i-F(3, 2)*j*r*t,
                                    4*j+F(3, 2)*i*r*t, r*i, r*j)]

        U, V, L, M, J, K = coefs(a, b, m)
        U2, V2, L2, M2, J2, K2 = coefs(v, w, 2*m)
        u0, l0, j0 = [fl(k)*scale for k in (m1, 4*H, r*H)]
        S = 0
        penalty = fl(mult*F(5, 2))*scale
        for x, y, t1, t2 in rows:
            lin = U*x+V*y+U2*t1+V2*t2-u0
            quad = l0-L*x-M*y-L2*t1-M2*t2
            cub = j0-J*x-K*y-J2*t1-K2*t2
            S += upper(lin, quad, cub, low, penalty)
        S = F(S, len(rows)*scale)
        # Interpolation in angle, coefficient rounding and box variation.
        rms = root(D/3)
        err = F('0.00032')*((7*A+40*B)*rms+(F('1.5')*A+8*B)*D)+F(1, 10**8)
        err += dv*((5*A+12*B)*rms+(A/2+B)*D)
        err += dr*((F('6.25')*A+F('9.25')*B)*rms+(A/2+B)*D+(A+B+H)*D/r0)
        err += mult*(u-z0)
        return 2*n-u*f+(n-H)*(D if n <= H else F(1, 32)) > S+err+F(1, 100000)

    def cover(l, u, p, q, low, z0, depth):
        if check(l, u, p, q, low, z0):
            return 1
        require(depth < 5)
        m, r = (l+u)/2, (p+q)/2
        return sum(cover(a, b, c, d, low, z0, depth+1)
                   for a, b in ((l, m), (m, u)) for c, d in ((p, r), (r, q)))

    rows = list(grid())
    require(all(x*x+y*y <= scale**2 and a*a+b*b <= scale**2 for x, y, a, b in rows))
    prev, count = 80, 0
    # r endpoints / 100, lower bound -low/10 on Q, frequency / 10000,
    # then the successive (cos, sin) pairs, g and a1, all scaled by 100000.
    for first, last, low, freq, data in (
            (80, 82, 6, 5695,
             [-26995, -18021, 4889, 28995, -2279, -12103, -4003, 3730,
              3716, -2582, -1491, 604, 1026, 581, -688, -345,
              175, 102, 20285, 136322]),
            (82, 86, 6, 5720,
             [-26214, -18285, 3928, 28555, -1741, -11790, -4017, 3432,
              3668, -2211, -1476, 462, 943, 591, -573, -356,
              120, 143, 20353, 133449]),
            (86, 94, 10, 5760,
             [-23770, -18146, 1727, 26777, -598, -10531, -3858, 2543,
              3322, -1337, -1274, 149, 661, 629, -339, -355,
              46, 144, 21751, 129269]),
            (94, 100, 10, 6000,
             [-19625, -10733, -2448, 27576, -1956, -12352, -2563, 1296,
              4044, -771, -1392, 961, 17446, 105586])):
        require(first == prev < last and low in (6, 10) and 5000 < freq < 10000)
        z0 = F(freq, 10000)
        phase(F(first, 100), F(last, 100), low, z0, data)
        for i in range(first, last):
            for j in range(freq, 10000, 20):
                count += cover(F(j, 10000), F(min(j+20, 10000), 10000),
                               F(i, 100), F(i+1, 100), low, z0, 0)
        prev = last
    require(prev == 100 and count == 7568)



def check_sections():
    # Binary64 with analytical error allowances as given in E7.
    import numpy as np
    require(np.finfo(np.float64).eps == 2.0**-52)
    mx, mn = np.maximum, np.minimum
    eps = 1e-10
    ex = {}
    for i in range(-4, 193):
        v = 1.
        for j in range(28, 0, -1):
            v = 1+v*i/(64*j)
        ex[i] = v
    em, em2 = ex[-2]+eps, ex[-4]+eps

    def back(K, V, R, top, e, f):
        X, Y, Z = 1/64, R/64, V/32
        ok = R >= 0
        for j in range(192):
            if top:
                a = (ex[j+1]+eps)*Z/2-(K+1)/64+eps
                J = np.where(a >= 1, 21., mn(21., X*(1+a+a*a)+eps))
                C = mx(X, J)
                Y = mx(0., Y-(4*C+mx(e*(Z-4*C), f*(Z-4*C)))/128-eps)
                Z = Z-Y/32+eps
                ok &= Z >= 0
                Z = mx(Z, 0.)
            else:
                Z0 = mx(0., Z-Y/32-eps)
                a = (ex[j]-eps)*Z0/2-(K+1)/64-eps
                J = mn(21., mx(0., X*(1+a)-eps))
                C = mn(X, J)
                Y = Y-(4*C+mn(e*(Z0-4*C), f*(Z0-4*C)))/128+eps
                ok &= Y >= 0
                Y = mx(Y, 0.)
                Z = Z0
            X = J
        return ok

    def limits(l, u, b, c, e, f):
        lo, hi = 0*l, 2+0*l
        for _ in range(9):
            m = (lo+hi)/2
            ok = back(u, b, m, False, e, f)
            lo, hi = np.where(ok, lo, m), np.where(ok, m, hi)
        y = lo
        lo, hi = 0*l, 2+0*l
        for _ in range(9):
            m = (lo+hi)/2
            ok = back(l, c, m, True, e, f)
            lo, hi = np.where(ok, m, lo), np.where(ok, hi, m)
        return y, hi

    def comp(M, N, P, x, e, f):
        m, n, p = M, N, P
        for j in range(1, 6):
            v = (m+n)/(32*j)
            w = (n+4*p+mx(e*(m-4*p), f*(m-4*p)))/(32*j)
            m, n, p = v, w, x*m/j
            M, N, P = M+m, N+n, P+p
        h = mx(m, mx(n/8, p/16))*.12
        M, N, P = (M+h)*em2+eps, (N+8*h)*em2+eps, (P+16*h)*em2+eps
        return M, N, P, mx(M, mx(N, 4*P))

    def rad(X):
        return abs(X[1])+abs(X[2])+abs(X[3])+abs(X[4])

    def norm(X):
        return abs(X[0])+rad(X)

    def excl(U, B, b, l, e, f):
        d, g, v = mx(0., l-b), 1-e, mx(U, f*b)
        t, w = (b-v)*d, v-f*b
        r = mx(0., 2*g-t-w)
        good = (mx(v, B)+2*g/((1+d)*(1+d))+1e-7 < b) | (r*r+1e-7 < 4*t*w)
        return (mx(U, B)+1e-7 < b) & ((b >= 2) | ((d > 0) & good))

    kernels = []
    ep = 1.
    for k in range(1, 513):
        ep *= em
        s = k/32
        kernels.append(tuple(max(0., 1-ep*factor-1e-8) for factor in (
            1., 1+s, 1+s+s*s/2, 1+s+s*s/2+s*s*s/6)))

    def tail(L, dL, U, B, ry, rv, rq, b, l, e, f, last, Q, V, Y, M, N, P):
        active = b >= 0
        good = b < 0
        for k, (ia, ib, ic, id_) in enumerate(kernels, 1):
            a, r = 32*(ia+e*ic), 64*(ib+e*id_)
            z = Q[0]+k*L-a*V[0]-r*Y[0]+a*rv+r*ry+rq+1e-7
            for i in range(1, 5):
                z += abs(Q[i]+(k*dL if i == 1 else 0)-a*V[i]-r*Y[i])
            h = mx(-128., mn(z, 0.))/128
            v = 1+h*(1+h*(1+h*(1+h/4)/3)/2)
            for _ in range(7):
                v = v*v
            x = v/64+eps
            w, last = mx(x, last), x
            active &= ((128+k)**2*(1-e) < 40425) | (w < 1/64)
            w = mn(w, 1/64)
            F0 = 128*w*(1-e)+f*mx(2., mx(U, B))
            B = (B+U/32)*em+(1-(em-2*eps)*33/32)*F0+1e-8
            U = U*em+(1-(em-2*eps))*F0+1e-8
            M, N, P, G = comp(M, N, P, w, e, f)
            active &= (G < 16) & (mx(U, B) < 512) & (mn(U, B) >= 0)
            good |= active & ((G < 1/64) | excl(U, B, b, l, e, f))
            active &= ~good
            if not active.any():
                break
        return good

    def pulse(l, u, b, c, y, z, e, f):
        zero = 0*l
        X = np.array([zero+1/64, zero, zero, zero, zero])
        Y = np.array([(y+z)/128, zero, zero, (z-y)/128, zero])
        V = np.array([(b+c)/64, zero, (c-b)/64, zero, zero])
        Q = X*0
        L, dL, E, A, g = (l+u)/64, (u-l)/64, (e+f)/2, (f-e)/2, 1-e
        rx = ry = rv = rq = zero
        M = N = zero+1/64
        P = zero+1/256
        crossed, good, active = l < 0, l < 0, l >= 0
        for k in range(400):
            W = -V
            W[0] += L
            W[1] += dL
            xa, wa = rad(X), rad(W)
            loss = sx = sw = 0.
            xs, ws = [norm(X)], [norm(W)]
            sa, sb, sc = xs[0], ws[0], norm(Y)
            active &= (sa <= 11) & (sb <= 11) & (sc <= 11)
            Xs, Ws = [X], [W]
            xp, yp, vp = X, Y, V
            xh, yh, vh = X, Y, V
            for i in range(5):
                j = i+1
                t = 0.
                for a in range(j):
                    m, n = Xs[a], Ws[i-a]
                    prod = m*n[0]+m[0]*n
                    prod[0] = m[0]*n[0]
                    t = t+prod
                Q += Ws[i]/j
                J = vp-4*xp
                loss = loss+rad(J)
                h = 4*xp-2*yp+E*J
                h[4] += A*J[0]
                xp, yp, vp = t/j, h/(64*j), (2*yp-vp)/(32*j)
                Xs.append(xp)
                Ws.append(-vp)
                xh, yh, vh = xh+xp, yh+yp, vh+vp
                xa, wa = xa+rad(xp), wa+rad(vp)
                xs.append(norm(xp))
                ws.append(norm(vp))
                sa, sb, sc = sa+xs[j], sb+ws[j], sc+norm(yp)
                active &= (sa <= 11) & (sb <= 11) & (sc <= 11)
                if i > 0:
                    sx, sw = sx+xs[j], sw+ws[j]
            oldY, oldV = Y[0]+rad(Y), V[0]+rad(V)
            X, Y, V = xh, yh, vh
            xm = mx(xs[0], norm(X))+sx+eps
            wm = mx(W[0], L-V[0])+wa+sw+eps
            r, dx = 0., xa*wa+eps
            for j in range(6):
                r = r+ws[5-j]
                dx = dx+xs[j]*r/6
            dy = A*loss/64+(4*xs[5]+2*norm(yp)+f*(ws[5]+4*xs[5]))/384+eps
            dv = (2*norm(yp)+ws[5])/192+eps
            active &= (dx < 1) & (dy < .05) & (dv < .05) & (xm < 10)
            y1 = (ry+dy+f*(rv+dv)/64)*2048/2047+eps
            v1 = rv+dv+y1/16+eps
            den = 1-mx(0., wm+v1+g*(rx+.25)/255)-g*xm/255
            active &= den > .2
            tx = (rx+dx+xm*v1)/mx(.2, den)+eps
            active &= tx < rx+.25
            ty = y1+g*tx*16/255+eps
            tv = rv+dv+ty/16+eps
            den = 1-wm-tv
            active &= den > .2
            den = mx(.2, den)
            rx = rx/den+(dx+xm*tv)/mn(1., den)+eps
            ry = ry*32/33+dy+g*tx/16+f*tv/64+eps
            rv = rv*32/33+dv+ty/16+eps
            rq = rq+tv+ws[5]/6+eps
            active &= (mx(rx, mx(ry, rv)) < 1) & (xm+tx+eps < 10)
            M, N, P, G = comp(M, N, P, xm+tx+eps, e, f)
            active &= G < 16
            xx = X[0]+rad(X)+rx+eps
            U = (Y[0]+rad(Y)+ry)*64+eps
            B = (V[0]+rad(V)+rv)*32+eps
            if k >= 200:
                yu = oldY+ty+g*(xm+tx)/16+f*14/64+eps
                active &= (((k+1)**2*(1-e) < 40425) | (xm+tx+eps < 1/64)
                           | (yu+eps < y/64) | (oldV+tv+yu/16+eps < b/32))
            crossed |= xx < 1/64
            good |= active & (((xx < 1/64) & ((G < 1/64) | excl(U, B, b, l, e, f)))
                              | (crossed & (X[0]-rad(X)-rx > 1/64+eps)))
            active &= ~good
            if k == 127:
                use = active & (l >= 3.5) & (xx < 1/64) & (V[0]-rad(V)-rv > U/32+eps)
                if use.any():
                    args = (L, dL, U, B, ry, rv, rq, b, l, e, f, xx, Q, V, Y, M, N, P)
                    good[use] = tail(*(v[..., use] for v in args))
                    active &= ~use
            if not active.any():
                break
            # Mask boxes requiring bisection and those already finished.
            for v in (X, Y, V, rx, ry, rv, M, N, P):
                v[..., ~active] = 0.
        return good

    def section(i, j, o, p):
        todo = np.array([(n/8, (n+1)/8, h/8, (h+1)/8, 0., 2.,
                          a/128, min(p, a+4)/128)
                         for n in range(i, j) for a in range(o, p, 4)
                         for h in range(n+1)], dtype=np.float64).T.copy()
        count = 0
        for depth in range(19):
            l, u, b, c, y, z, e, f = todo
            keep = ((b < u) & (c*(u*u+2*u+1-e)+1e-7 >= 2*(1-f))
                    & (z*(u+1)+1e-7 >= 2*(1-f)))
            todo = np.ascontiguousarray(todo[:, keep])
            l, u, b, c, y, z, e, f = todo
            if depth % 2 == 0:
                low, high = limits(l, u, b, c, e, f)
                todo[4], todo[5] = mx(y, low), mn(z, high)
                todo = np.ascontiguousarray(todo[:, todo[4] <= todo[5]])
            if todo.shape[1] == 0:
                return count
            good = np.concatenate([pulse(*batch) for batch in np.array_split(
                todo, (todo.shape[1]+3999)//4000, axis=1)])
            count += int(good.sum())
            if good.all():
                return count
            left = todo[:, ~good].copy()
            right = left.copy()
            l, u, b, c, y, z, e, f = left
            which = np.argmax(np.array([c-b, u-l, (f-e)*2.5, (z-y)*.85]), axis=0)
            for case, row in enumerate((2, 0, 6, 4)):
                where = which == case
                mid = (left[row, where]+left[row+1, where])/2
                left[row+1, where] = mid
                right[row, where] = mid
            todo = np.hstack((left, right))
        raise ArithmeticError("unresolved section box")

    require(F(47, 128) >= F(9, 25) == F((4-1)**2, (4+1)**2))
    require(7*(1+F(3, 5)) <= F(45, 4))
    require(F(45, 4)*(1+F(45, 4))**2*F(128, 81) < 21*128)
    covered = 0
    for i, j, o, p in [(22, 28, 0, 14), (22, 28, 14, 30), (22, 28, 30, 42),
                       (22, 28, 42, 47), (28, 36, 0, 47), (36, 48, 0, 47),
                       (48, 90, 0, 47)]:
        require(covered == (i-22)*47+(j-i)*o and 22 <= i < j <= 90 and 0 <= o < p <= 47)
        covered += (j-i)*(p-o)
        require(section(i, j, o, p) > 0)
    require(covered == (90-22)*47)


def check_extreme():
    # Part F. The table, final contradiction and a rational parameter box.
    mu = F(1, 10**18)
    for a, X, L, c in [(42, 12400, 687, 31), (26, 4110, 896, 53),
                        (20, 2314, 942, 59)]:
        a, X, L, c = F(a, 100), F(X, 100000), F(L, 1000), F(c, 100)
        require(a*a*(F(5001, 10000)+a/3)/(1-a*a/2) < X)
        require(1-X > (L+F(2001, 1000)*X+F(1, 10**12))**2)
        require(F(6659, 10000)*L*L > c)
    require(F(31, 100)*F(26, 100)**2 > F(1, 50)+2*mu)
    require(F(53, 100)*F(1, 5)**2 > F(1, 50)+2*mu)
    require(F(59-58, 100)*F(1, 100)**2 > 2*mu)
    a, b, c, d = F(1, 10**20), F(2, 10**20), F(981, 1000), F(99, 100)
    require(0 < a <= b < c <= d and b/c <= mu and 1/d > 1+mu and 1/c-1 <= F(1, 50))
    # A new nonsquare box including the corner ratio 1:4 with K = 4.
    a, b, c, d = F(1, 10), F(3, 25), F(9, 25), F(2, 5)
    require(0 < a < b < c < d and a/d == F(1, 4))
    require(F(11, 4) <= 2/(b+d) < 2/(a+c) <= F(45, 4) and 2/(a+d) == 4)


def check_mass():
    # Part H. All units below, including mesh times, are integer multiples of 1/Q.
    Q = 10**15
    mu = Q//10**7
    start, outer, inner, eta = (r*Q//10**5 for r in (1, 1, 25, 13))

    def exp_down(t):
        require(t >= 0)
        z = Q
        for k in range(48, 0, -1):
            z = Q+t*z//(Q*k)
        return z

    def certify(Al, Au, g):
        h = Q >> g
        require(2**g*h == Q and h%2 == 0)
        beta = -(-h*Au//(Q-mu))
        require(0 < beta < Q)
        L = C = J = Q
        X = B = t = lo = 0
        Y = D = start
        while t < 15*Q:
            # X,B are the two lower endpoints and Y,D the upper endpoints.
            if lo == 0:
                xl = X+h*min(0, Q-t-h-start)//Q
                if t >= Q and xl <= start:
                    lo = t
                else:
                    s = Al*max(0, xl)//Q
                    rn, rd = max(0, 2*s-h), 2*s+h
                    if B >= s:
                        bn = s+(B-s)*rn//rd
                    else:
                        bn = s+(B-s)*s//(s+h)
                    X += h*(Q-t-h//2-start+min(B, bn))//Q
                    B = bn
                    # Upper bounds on L,C,J via continuous comparison.
                    top = -(-Q*J//(Q-beta))
                    cn = top-(top-C)*rn//rd
                    ln = cn-(cn-L)*rn//rd
                    J -= -beta*ln//Q
                    C, L = min(J, cn), min(J, ln)
            u = -(-Au*(Y+h)//Q)
            if D >= u:
                dn = u-((u-D)*u//(u+h))
            else:
                dn = u-((u-D)*max(0, 2*u-h)//(2*u+h))
            Y -= -h*(Q-t-h//2+inner+max(D, dn))//Q
            D = dn
            t += h
            if Y < 0:
                break
        require(Y < 0 and 0 < lo < t)
        # Upper bound on log J by bisection using a lower bound on exp.
        l, r = 0, 20*Q
        while r-l > 1:
            u = (l+r)//2
            if exp_down(u) >= J:
                r = u
            else:
                l = u
        require(exp_down(r) >= J)
        m = r-(-Au*(t-lo+outer)//(Q-mu))
        d = lo+(-(Q+eta)*m//Q)
        require(d > 0)
        q = -(-eta*(Q+eta)*m*m//(Q**2*d))
        require(exp_down(m-q)*d > Q*d+m*lo)
        return t//h

    end, boxes, steps = Q//5, 0, 0
    for stop, count, g in [(22,60,11),(25,45,11),(28,25,10),(40,85,10),
                           (70,70,9),(120,35,8),(240,45,7),(450,66,7),(700,140,8)]:
        begin = end
        for i in range(1,count+1):
            Al = end
            end = begin+(stop*(Q//100)-begin)*i//count
            require(Al < end)
            steps += certify(Al, end, g)
            boxes += 1
    require(end == 7*Q and boxes == 571 and steps == 1241231)


def check_small_peak():
    # Part I. All comparisons, including both bracket tests, are rational.
    mu = F(1, 10**7)
    a0, a1, a2 = F(12, 1000), F(1, 10), F(1, 5)
    lam, V = F(1201, 1000), F(154, 100)
    require(1+mu+a2 < lam and (1+a2)*(a2+mu)*lam < F(29, 100))
    require(sum(F(17**i, factorial(i)) for i in range(40)) > 1/mu)
    require(lam*mu*(1+a2+F(3, 2)*17) < 33*mu)
    coeff, err = F(579, 1000), 34*mu
    require((F(1, 2)+a2/3)/(1-a2**2/2) < coeff and 33*mu/(1-a2**2/2) < err)
    peak, b = F(232, 10000), F(33, 100)
    require(coeff*a2*a2+err < peak and peak/(1+mu-a2) < F(29, 1000))
    require(1-F(29, 1000)**2 > F(999, 1000))
    require(coeff*a0*a0+err < F(999, 1000)/10000)
    require(b > peak and 4*peak < (b-peak)**2 and lam+b < V)
    require((1+a2)*lam < V and F(1, 4)-lam*mu/(2*a0) > F(21, 100))
    require(F(1, 4)/(1+a2/(2*(1-b))) > F(21, 100))
    require(F(21, 100)/(1+a2)-V*mu/a0**2 > F(17, 100) > F(1, 6))
    require(3*a0*a0/(8*V*mu) > 30 and 2**30 > V*10**6)
    for low, high, X, delta, J, B in [(a0, a1, 58, 604, 1043, 985),
                                      (a1, a2, 232, 580, 1001, 941)]:
        X, delta, J, B = F(X, 10000), F(delta, 1000), F(J, 1000), F(B, 1000)
        require(coeff*high**2+err < X)
        require(coeff+err/low**2 < F(999, 1000)*delta)
        require(1+mu+mu*V*(4*17+6+4)/(2*low**2) < (1-10*mu)*J)
        R = X/(1-mu)
        require(1-X > (B+R+(mu+R)/(1-mu))**2)
        require(delta+2*mu/low**2 < F(1999, 1000)*B**2/(3*J))
    # Independent closed boxes in (kappa_3/k,kappa_5/k).
    l, u, v, w = F(1, 10**9), F(2, 10**9), F(49, 100), F(51, 100)
    require(0 < l < u < v < w and u/v <= mu and u+w < 1)
    l, u, v, w = F(1, 16), F(1, 12), F(5, 12), F(7, 16)
    require(0 < l < u < v < w and l/w == F(1, 7) and u/v == F(1, 5))
    require(u+w < 1 and 2/(l+w) == 4 and 2/(u+v) == 4)


def check_harmonic_extension():
    # New harmonic band. Scale both frequency and logarithmic derivative by sqrt(c).
    D, r0 = F(1, 2), F(33, 50)
    require(r0**2 <= F(7, 16))
    require(F(7, 16)/(10+16*F(7, 16)) >= F(1, 40))
    scale = 10**12

    def fl(x):
        return (x*scale)//1

    def sqrt_down(x):
        require(x >= 0)
        return F(isqrt((scale**2*x)//1), scale)

    def root(x):
        return sqrt_down(x)+F(1, scale)

    def grid():
        # Cosine and sine of the first two harmonics, scaled by 10^12.
        c = F(0)
        for _ in range(5):
            c = sqrt_down((1+c)/2)
        s = sqrt_down(1-c*c)
        require(F('0.04') < s < F('0.1'))
        x, y = scale, 0
        for _ in range(128):
            yield x, y, (x*x-y*y)//scale, (2*x*y)//scale
            x, y = (c*x-s*y)//1, (s*x+c*y)//1

    def cubic(A, B, C, low):
        # Aq - Bq^2 - Cq^3 for q>=-low/10.
        require(C > 0)

        def val(n):
            return -((n*(100*A+n*(10*B-n*C)))//(1000*scale))

        top = val(low)
        disc = B*B+3*A*C
        if disc <= 0:
            return top
        h = isqrt(disc)+1
        if 10*(h-B) < -3*low*C:
            return top
        return max(top, -((3*B*disc-B**3-2*h*disc)//(27*C*C*scale)))

    def phase(lo, hi, low, z0, data):
        g, a1 = F(data[-2], 100000), F(data[-1], 100000)
        a, b = data[:-2:2], data[1:-2:2]
        for k, bound in enumerate((2, 3, 9)):
            require(sum((abs(u)+abs(v))*j**k for j, (u, v) in enumerate(zip(a, b), 1)) < 100000*bound)
        require(0 < lo <= hi <= 1 and hi*(100+low*low) <= 20*low)
        require(0 < g and 0 < a1)
        delta = F('.001')
        for i in range(-256, 257):
            t = F(i, 256)
            for sign in (1, -1):
                x, y = sign*(1-t*t)/(1+t*t), sign*2*t/(1+t*t)
                u, v, J = F(1), F(0), F(1)
                for m, n in zip(a, b):
                    u, v = u*x-v*y, u*y+v*x
                    J += (m*u+n*v)/100000
                B = 4*g+J*F(3, 2)*(1+x)-delta
                for p in (lo, hi):
                    A = a1-J*((1+x)/p+F(3, 2)*y)
                    for r in (lo, hi):
                        # A rounds up and B,C down. Allow 2 units for Q < 0.
                        S = cubic((1+fl(A))*scale, fl(B)*scale, fl(g*r)*scale, low)
                        require(J-g*D-z0-delta > F(S+2, scale))

    def check(l, u, p, q, low):
        m, r, dv, dr = (l+u)/2, (p+q)/2, (u-l)/2, (q-p)/2
        t, z = l*l, u*u

        def symbol(j):
            x, y = r*(1-j*j*m*m), 2*j*m
            return x/(x*x+y*y), -y/(x*x+y*y)

        e, f = symbol(1)
        e, f = (2+D)*e, -(m+(2+D)*f)
        turn = max(0, F('.65')*(F('.92')-m))
        if m < F('.78'):
            turn = F('.12')-F('.38')*(m-F('.6'))
        e, f = e+turn*f, f-turn*e
        den = root(e*e+f*f)
        e, f = e/den, f/den
        require(e >= 0 and f >= 0 and e*e+f*f <= 1)
        n = e*p*(1-z)/(p*p*(1-z)**2+4*z)
        n += f*min(2*l/(q*q*(1-t)**2+4*t), 2*u/(q*q*(1-z)**2+4*z))

        def c(j):
            return 4*q*q+((2*j+1)**2*t*t*q*q+4*t)/((j*j*t-1)*((j+1)**2*t-1))

        G = (1-t)/(p*p*(1-t)**2+4*t)
        g2 = (4*t-1)/(q*q*(4*z-1)**2+16*z)
        R = max(2*q+F('.07')+4*(m-F('.62'))**2, 2*q+F('.08')+F('1.6')*(m-F('.7')),
                2*q+F('.24')+3*(m-F('.8')), F('.54')/root(G))
        if l < F('.61'):
            gap = max(0, F('.6')-l)
            R = max(R, 2*q+F('.079')+F('1.6')*gap+43*gap**2)
        if m < F('.65'):
            gap = max(0, F('.62')-l)
            R = max(R, 2*q+F('.078')+F('1.9')*gap+15*gap**2)
        T = (R+sqrt_down(R*R-c(8)))/2
        require(T*(R-T) >= c(8)/4)
        for j in range(7, 1, -1):
            require(T > 0)
            T = R-c(j)/(4*T)
        require(T > 0)

        h = max(0, min(1, max(F('3.31')-F('3.87')*m, F('2.71')-3*m)))
        if m < F('.78'):
            h = min(1, 1-F('3.33')*(m-F('.62')))
        require(0 <= h <= 1)
        x, y = symbol(2)
        X, Y = symbol(-1)
        x, y = x+X, y+Y
        delta = 3*dr/(16*t)+dv*(2*root(1+z)/(p*p*(1-t)**2+4*t)
                                +4*root(1+4*z)/(p*p*(4*t-1)**2+16*t))
        a = R*G+((1-h)*root(x*x+y*y)+delta)**2/(4*T*g2)
        b = max(0, F('1.07')-F('1.22')*m)
        if m < F('.78'):
            b = F('.24')-F('1.25')*(m-F('.58'))+F('.25')*(r-F('.67'))
        v, w = -h*(e*x-f*y), -h*(f*x+e*y)
        A, B = root(a*a+b*b), root(v*v+w*w)
        H = max(n, F('2.19')-F('1.9')*m) if m < F('.96') else min(F('.4'), 8*root(G))
        m1 = F('1.25')-F('3.6')*(m-F('.62')) if m < F('.82') else max(0, F('3.4')-F('3.5')*m)
        m1 = min(m1, F('2.8')*a*a/H)
        if m < F('.78'):
            H = F('1.45')-F('3.6')*(m-F('.6'))-F('.65')*(r-F('.66'))
            m1 = F('1.025')-F('3.7')*(m-F('.6'))
        require(0 < H <= 2 and 0 <= m1 <= 5*H and A <= 2 and B <= 2)

        def coefs(i, j, t):
            x = r*(1-t*t)+4/r
            return [fl(k) for k in (i*x-4*j*t, j*x+4*i*t, 4*i-F(3, 2)*j*r*t,
                                    4*j+F(3, 2)*i*r*t, r*i, r*j)]

        U, V, L, M, J, K = coefs(a, b, m)
        U2, V2, L2, M2, J2, K2 = coefs(v, w, 2*m)
        u0, l0, j0 = [fl(k)*scale for k in (m1, 4*H, r*H)]
        S = 0
        for x, y, t1, t2 in rows:
            lin = U*x+V*y+U2*t1+V2*t2-u0
            quad = l0-L*x-M*y-L2*t1-M2*t2
            cub = j0-J*x-K*y-J2*t1-K2*t2
            S += cubic(lin, quad, cub, low)
        S = F(S, len(rows)*scale)
        # Interpolation in angle, coefficient rounding and box variation.
        rms = root(D/3)
        err = F('0.00032')*((8*A+44*B)*rms+(F('1.5')*A+8*B)*D)+F(1, 10**8)
        err += dv*((5*A+12*B)*rms+(A/2+B)*D)
        err += dr*((F('9.2')*A+F('12.2')*B)*rms+(A/2+B)*D+(A+B+H)*D/r0)
        return 2*n-u*f+(n-H)*(D if n <= H else F(1, 40)) > S+err+F(1, 100000)

    def cover(l, u, p, q, low, depth):
        if check(l, u, p, q, low):
            return 1
        require(depth < 5)
        m, r = (l+u)/2, (p+q)/2
        return sum(cover(a, b, c, d, low, depth+1)
                   for a, b in ((l, m), (m, u)) for c, d in ((p, r), (r, q)))

    rows = list(grid())
    require(all(x*x+y*y <= scale**2 and a*a+b*b <= scale**2 for x, y, a, b in rows))
    prev, count = 66, 0
    for first, last, low, freq, data in (
            (66, 68, 5, 5810, [-24557, -15638, 6813, 27376, -3438, -8339, -4490, 3135, 2118, -3067, -658, -196, 1299, 350, -198, 61, -11, 391, 29981, 166257]),
            (68, 72, 5, 5850, [-23445, -15533, 5488, 27023, -2988, -8223, -4403, 2659, 2405, -2647, -528, -160, 1106, 547, -219, 37, -90, 308, 29701, 160652]),
            (72, 80, 5, 5960, [-21315, -14774, 3111, 27124, -2742, -8162, -4431, 1717, 2778, -2288, -400, -58, 912, 803, -289, -2, -180, 246, 28030, 148402]),
            ):
        require(first == prev < last and low == 5 and 5000 < freq < 10000)
        z0 = F(freq, 10000)
        phase(F(first, 100), F(last, 100), low, z0, data)
        for i in range(first, last):
            for j in range(freq, 10000, 20):
                count += cover(F(j, 10000), F(min(j+20, 10000), 10000),
                               F(i, 100), F(i+1, 100), low, 0)
        prev = last
    require(prev == 80 and count == 3030)


def check_sections_extension():
    # New section band. See the additional allowances after E7.
    import numpy as np
    require(np.finfo(np.float64).eps == 2.0**-52)
    mx, mn = np.maximum, np.minimum
    eps = 1e-10
    ex = {}
    for i in range(-4, 193):
        v = 1.
        for j in range(28, 0, -1):
            v = 1+v*i/(64*j)
        ex[i] = v
    em, em2 = ex[-2]+eps, ex[-4]+eps

    def back(K, V, R, top, e, f):
        X, Y, Z = 1/64, R/64, V/32
        ok = R >= 0
        for j in range(192):
            if top:
                a = (ex[j+1]+eps)*Z/2-(K+1)/64+eps
                J = np.where(a >= 1, 40., mn(40., X*(1+a+a*a)+eps))
                C = mx(X, J)
                Y = mx(0., Y-(4*C+mx(e*(Z-4*C), f*(Z-4*C)))/128-eps)
                Z = Z-Y/32+eps
                ok &= Z >= 0
                Z = mx(Z, 0.)
            else:
                Z0 = mx(0., Z-Y/32-eps)
                a = (ex[j]-eps)*Z0/2-(K+1)/64-eps
                J = mn(40., mx(0., X*(1+a)-eps))
                C = mn(X, J)
                Y = Y-(4*C+mn(e*(Z0-4*C), f*(Z0-4*C)))/128+eps
                ok &= Y >= 0
                Y = mx(Y, 0.)
                Z = Z0
            X = J
        return ok

    def limits(l, u, b, c, e, f):
        lo, hi = 0*l, 2+0*l
        for _ in range(9):
            m = (lo+hi)/2
            ok = back(u, b, m, False, e, f)
            lo, hi = np.where(ok, lo, m), np.where(ok, m, hi)
        y = lo
        lo, hi = 0*l, 2+0*l
        for _ in range(9):
            m = (lo+hi)/2
            ok = back(l, c, m, True, e, f)
            lo, hi = np.where(ok, m, lo), np.where(ok, hi, m)
        return y, hi

    def comp(M, N, P, x, e, f):
        m, n, p = M, N, P
        for j in range(1, 6):
            v = (m+n)/(32*j)
            w = (n+8*p+mx(e*(m-8*p), f*(m-8*p)))/(32*j)
            m, n, p = v, w, x*m/j
            M, N, P = M+m, N+n, P+p
        h = mx(m, mx(n/8, p/16))*.12
        M, N, P = (M+h)*em2+eps, (N+8*h)*em2+eps, (P+16*h)*em2+eps
        return M, N, P, mx(M, mx(N, 8*P))

    def rad(X):
        return abs(X[1])+abs(X[2])+abs(X[3])+abs(X[4])

    def norm(X):
        return abs(X[0])+rad(X)

    def excl(U, B, b, l, e, f):
        d, g, v = mx(0., l-b), 1-e, mx(U, f*b)
        t, w = (b-v)*d, v-f*b
        r = mx(0., 2*g-t-w)
        good = (mx(v, B)+2*g/((1+d)*(1+d))+1e-7 < b) | (r*r+1e-7 < 4*t*w)
        return (mx(U, B)+1e-7 < b) & ((b >= 2) | ((d > 0) & good))

    kernels = []
    ep = 1.
    for k in range(1, 897):
        ep *= em
        s = k/32
        integ = [max(0., 1-ep-1e-8)]
        term = series = 1.
        for j in range(1, 8):
            term *= s/j
            series += term
            integ.append(max(0., 1-ep*series-1e-8))
        kernels.append(integ)

    def tail(L, dL, U, B, ry, rv, rq, b, l, e, f, last, Q, V, Y, M, N, P):
        active = b >= 0
        good = b < 0
        for k, (ia, ib, ic, id_, ie, ig, ih, ii) in enumerate(kernels, 1):
            a, r = 32*(ia+e*(ic+e*(ie+e*ih))), 64*(ib+e*(id_+e*(ig+e*ii)))
            z = Q[0]+k*L-a*V[0]-r*Y[0]+a*rv+r*ry+rq+1e-7
            for i in range(1, 5):
                z += abs(Q[i]+(k*dL if i == 1 else 0)-a*V[i]-r*Y[i])
            h = mx(-128., mn(z, 0.))/128
            v = 1+h*(1+h*(1+h*(1+h/4)/3)/2)
            for _ in range(7):
                v = v*v
            x = v/128+eps
            w, last = mx(x, last), x
            active &= ((128+k)**2*(1-e) < 40425) | (w < 1/128)
            w = mn(w, 1/128)
            F0 = 256*w*(1-e)+f*mx(2., mx(U, B))
            B = (B+U/32)*em+(1-(em-2*eps)*33/32)*F0+1e-8
            U = U*em+(1-(em-2*eps))*F0+1e-8
            M, N, P, G = comp(M, N, P, w, e, f)
            active &= (G < 32) & (mx(U, B) < 512) & (mn(U, B) >= 0)
            good |= active & ((G < 1/64) | excl(U, B, b, l, e, f))
            active &= ~good
            if not active.any():
                break
        return good

    def pulse(l, u, b, c, y, z, e, f):
        zero = 0*l
        X = np.array([zero+1/128, zero, zero, zero, zero])
        Y = np.array([(y+z)/128, zero, zero, (z-y)/128, zero])
        V = np.array([(b+c)/64, zero, (c-b)/64, zero, zero])
        Q = X*0
        L, dL, E, A, g = (l+u)/64, (u-l)/64, (e+f)/2, (f-e)/2, 1-e
        rx = ry = rv = rq = zero
        M = N = zero+1/64
        P = zero+1/512
        crossed, good, active = l < 0, l < 0, l >= 0
        indices = np.arange(l.size)
        done = l < 0
        for k in range(640):
            W = -V
            W[0] += L
            W[1] += dL
            xa, wa = rad(X), rad(W)
            loss = sx = sw = 0.
            xs, ws = [norm(X)], [norm(W)]
            sa, sb, sc = xs[0], ws[0], norm(Y)
            active &= (sa <= 11) & (sb <= 11) & (sc <= 11)
            Xs, Ws = [X], [W]
            xp, yp, vp = X, Y, V
            xh, yh, vh = X, Y, V
            for i in range(5):
                j = i+1
                t = 0.
                for a in range(j):
                    m, n = Xs[a], Ws[i-a]
                    prod = m*n[0]+m[0]*n
                    prod[0] = m[0]*n[0]
                    t = t+prod
                Q += Ws[i]/j
                J = vp-8*xp
                loss = loss+rad(J)
                h = 8*xp-2*yp+E*J
                h[4] += A*J[0]
                xp, yp, vp = t/j, h/(64*j), (2*yp-vp)/(32*j)
                Xs.append(xp)
                Ws.append(-vp)
                xh, yh, vh = xh+xp, yh+yp, vh+vp
                xa, wa = xa+rad(xp), wa+rad(vp)
                xs.append(norm(xp))
                ws.append(norm(vp))
                sa, sb, sc = sa+xs[j], sb+ws[j], sc+norm(yp)
                active &= (sa <= 11) & (sb <= 11) & (sc <= 11)
                if i > 0:
                    sx, sw = sx+xs[j], sw+ws[j]
            oldY, oldV = Y[0]+rad(Y), V[0]+rad(V)
            X, Y, V = xh, yh, vh
            xm = mx(xs[0], norm(X))+sx+eps
            wm = mx(W[0], L-V[0])+wa+sw+eps
            r, dx = 0., xa*wa+eps
            for j in range(6):
                r = r+ws[5-j]
                dx = dx+xs[j]*r/6
            dy = A*loss/64+(8*xs[5]+2*norm(yp)+f*(ws[5]+8*xs[5]))/384+eps
            dv = (2*norm(yp)+ws[5])/192+eps
            active &= (dx < 1) & (dy < .05) & (dv < .05) & (xm < 10)
            y1 = (ry+dy+f*(rv+dv)/64)*1024/1023+eps
            v1 = rv+dv+y1/16+eps
            den = 1-mx(0., wm+v1+2*g*(rx+.25)/255)-2*g*xm/255
            active &= den > .2
            tx = (rx+dx+xm*v1)/mx(.2, den)+eps
            active &= tx < rx+.25
            ty = y1+g*tx*32/255+eps
            tv = rv+dv+ty/16+eps
            den = 1-wm-tv
            active &= den > .2
            den = mx(.2, den)
            rx = rx/den+(dx+xm*tv)/mn(1., den)+eps
            ry = ry*32/33+dy+g*tx/8+f*tv/64+eps
            rv = rv*32/33+dv+ty/16+eps
            rq = rq+tv+ws[5]/6+eps
            active &= (mx(rx, mx(ry, rv)) < 1) & (xm+tx+eps < 10)
            M, N, P, G = comp(M, N, P, xm+tx+eps, e, f)
            active &= G < 32
            xx = X[0]+rad(X)+rx+eps
            U = (Y[0]+rad(Y)+ry)*64+eps
            B = (V[0]+rad(V)+rv)*32+eps
            if k >= 200:
                yu = oldY+ty+g*(xm+tx)/8+f*14/64+eps
                active &= (((k+1)**2*(1-e) < 40425) | (xm+tx+eps < 1/128)
                           | (yu+eps < y/64) | (oldV+tv+yu/16+eps < b/32))
            crossed |= xx < 1/128
            good |= active & (((xx < 1/128) & ((G < 1/64) | excl(U, B, b, l, e, f)))
                              | (crossed & (X[0]-rad(X)-rx > 1/128+eps)))
            active &= ~good
            if k == 127:
                use = active & (l >= 3.625) & (xx < 1/128) & (V[0]-rad(V)-rv > U/32+eps)
                if use.any():
                    args = (L, dL, U, B, ry, rv, rq, b, l, e, f, xx, Q, V, Y, M, N, P)
                    good[use] = tail(*(v[..., use] for v in args))
                    active &= ~use
            if not active.any():
                break
            if k % 16 == 15 and 4*active.sum() < 3*active.size:
                done[indices] = good
                indices = indices[active]
                args = (X, Y, V, Q, L, dL, E, A, g, rx, ry, rv, rq, M, N, P, b, l, y, e, f, crossed, good)
                (X, Y, V, Q, L, dL, E, A, g, rx, ry, rv, rq, M, N, P, b, l, y, e, f, crossed, good) = (
                    np.ascontiguousarray(v[..., active]) for v in args)
                active = l >= 0
            else:
                # Retire boxes that require bisection or are already finished.
                for v in (X, Y, V, rx, ry, rv, M, N, P):
                    v[..., ~active] = 0.
        done[indices] = good
        return done

    def section(i, j, o, p):
        todo = np.array([(n/8, (n+1)/8, h/8, (h+1)/8, 0., 2.,
                          a/128, min(p, a+4)/128)
                         for n in range(i, j) for a in range(o, p, 4)
                         for h in range(n+1)], dtype=np.float64).T.copy()
        count = 0
        for depth in range(19):
            l, u, b, c, y, z, e, f = todo
            keep = ((b < u) & (c*(u*u+2*u+1-e)+1e-7 >= 2*(1-f))
                    & (z*(u+1)+1e-7 >= 2*(1-f)))
            todo = np.ascontiguousarray(todo[:, keep])
            l, u, b, c, y, z, e, f = todo
            if depth % 2 == 0:
                low, high = limits(l, u, b, c, e, f)
                todo[4], todo[5] = mx(y, low), mn(z, high)
                todo = np.ascontiguousarray(todo[:, todo[4] <= todo[5]])
            if todo.shape[1] == 0:
                return count
            good = np.concatenate([pulse(*batch) for batch in np.array_split(
                todo, (todo.shape[1]+3999)//4000, axis=1)])
            count += int(good.sum())
            if good.all():
                return count
            left = todo[:, ~good].copy()
            right = left.copy()
            l, u, b, c, y, z, e, f = left
            which = np.argmax(np.array([c-b, u-l, (f-e)*2.5, (z-y)*.85]), axis=0)
            for case, row in enumerate((2, 0, 6, 4)):
                where = which == case
                mid = (left[row, where]+left[row+1, where])/2
                left[row+1, where] = mid
                right[row, where] = mid
            todo = np.hstack((left, right))
        raise ArithmeticError("unresolved section box")


    require(F(46, 128) <= F(9, 25) and F(72, 128) == F((7-1)**2, (7+1)**2))
    require(7*(1+F(3, 4)) == F(49, 4))
    require(F(49, 4)*(1+F(49, 4))**2*F(16, 7) < 40*128)
    # A closed box containing (1/16, 7/16) at K=4 and ratio 1:7.
    a, b, c, d = F(1, 16), F(3, 40), F(2, 5), F(7, 16)
    require(0 < a < b < c < d and a/d == F(1, 7) and b/c < F(1, 4))
    require(F(5, 2) <= 2/(b+d) < 2/(a+c) <= F(49, 4) and 2/(a+d) == 4)
    cuts = (20, 23, 29, 40, 56, 98)
    require(cuts[0] == 8*F(5, 2) and cuts[-1] == 8*F(49, 4))
    for i, j in zip(cuts, cuts[1:]):
        require(i < j and section(i, j, 46, 72) > 0)


def check_mass_loss():
    Q = 10**15
    mu, c = F(1, 10000), F(1001, 1000)
    cQ2 = 1001*Q**2//1000

    def ceil(v):
        return -((-Q*v)//1)

    def log_hi(v):
        def test(t):
            x = Q
            for j in range(48, 0, -1):
                x = Q+t*x//(Q*j)
            return x >= Q*v
        l, u = 0, 20*Q
        require(test(u))
        while u-l > 1:
            m = (l+u)//2
            if test(m):
                u = m
            else:
                l = m
        return F(u, Q)

    def verify(i, j, g):
        a, b, h = F(i, Q), F(j, Q), Q >> g
        require(i < j and h%2 == 0 and (h << g) == Q)
        cap = 4 if b <= 1 else 15
        beta = ceil(h*a/Q)
        require(0 < beta < Q)
        y = ceil(mu*c/a)
        x = ceil(mu*c*(1+b)/a**2)
        e = ceil(mu/a**2*(F('1.01')*log_hi(1+2500*b*b) + (F('1.01')+2*b)*F('.14')))
        switched = False
        L = C = Z = Q
        X = B = t = low = peak = 0
        Y, D = x, y
        while t < cap*Q:
            peak = max(peak, Y+h)
            xl = X+h*min(0, Q-t-h-y)//Q
            if not switched and 4*t >= Q:
                if 2*(t-D-e) >= 3*Q:
                    switched = True
                    e += ceil(2*mu*(c+b*cap)/a**2)
                else:
                    require(low == 0 and xl > 0)
                    e += -(-h*(cQ2+j*(t+h))*Q//(10000*i*i*xl))
            if low == 0:
                if t >= Q and xl <= x:
                    low = t
                else:
                    s = i*max(0, xl)//Q
                    rn, rd = max(0, 2*s-h), 2*s+h
                    bn = s+((B-s)*rn//rd if B>=s else (B-s)*s//(s+h))
                    X += h*(Q-t-h//2-y+min(B, bn))//Q
                    B = bn
                    top = -(-Q*Z//(Q-beta))
                    cn = top-(top-C)*rn//rd
                    ln = cn-(cn-L)*rn//rd
                    Z -= -beta*ln//Q
                    C, L = min(Z, cn), min(Z, ln)
            v = -(-j*(Y+h)//Q)
            dn = v-((v-D)*v//(v+h) if D>=v else (v-D)*max(0,2*v-h)//(2*v+h))
            Y -= -h*(Q-t-h//2+e+max(D,dn))//Q
            D = dn
            t += h
            if Y < 0:
                break
        require(Y < 0 and switched and 0 < low < t)
        loss = a*low/Q-log_hi(F(Z,Q))
        outer = mu*((1+b)*c+c+2*b)/(F('.7')*a**2)
        mass = b*(F(t,Q)+outer)/F('.999999')
        den = 1/(1-mu)-loss/mass
        require(loss > 0 and den > 0)
        z = 1/den-1-mu
        require(z > 0)
        if z <= b:
            require(min(z*(1+z)+z*z/2, b*(1+b)*(1+z-b)+b*b/2) > b*b*peak/Q)
        return t//h

    start, boxes, steps = Q//10, 0, 0
    for end, n, g in [(11,14,11),(13,14,10),(16,14,9),(25,24,8),(50,30,8),
                       (100,30,8),(150,25,8),(200,25,8),(250,25,8),(300,26,8),
                       (400,40,8),(550,31,8),(700,18,8)]:
        begin = start
        for k in range(1, n+1):
            stop = begin+(end*(Q//100)-begin)*k//n
            steps += verify(start, stop, g)
            boxes += 1
            start = stop
    require(start == 7*Q and boxes == 316 and steps == 445626)


def check_weighted_peak():
    # Rational constants in N, including the two sign intervals and the B5 estimate.
    mu, top = F(1, 10000), F('.1')
    a0, Z, r = F('.005'), F('.064'), F('1.129')
    X, u, d, L = top*Z, F('.113'), F('.0072'), F('.73')

    def exp_down(t):
        v = F(1)
        for j in range(40, 0, -1):
            v = 1+t*v/j
        return v

    require(exp_down(F('.7')) > 2)
    for t in (0, 1):
        require(F('.995')*(1+t) > (1+a0)*(F('.125')+F('1.006')*(F('.5')+F('1.2')*t)))
    l = F('1.101')
    for a, h in ((a0, F('1.3')), (top, F('4.3'))):
        require(exp_down(h)*9*mu/10 > Z*a)
        require(Z*a/(1+a) > a*a/2+l*mu*(1+h))
    require(Z/F('1.02')**2 > F('.02')+l*mu/a0 and l*mu < F('.02')**2)
    require(1+2*Z+mu/(2*(1-top)) < r and r*top < u and X/(1-top) < d)
    require((1+mu)*(F('.12')+8*(u+X)) < F('1.076'))
    m = 1+d
    width = (top+u+X/(1-mu)+F('1.076')*(d+2*mu+u/2))/(1-mu)
    require(width < F('.29') and (1+width+width**2/(2*(1-width/3))) < F('1.35'))
    require((L*L-2*X)**2*(2-2*mu) > (1+4*mu+2*X)*L*L and L*L > 2*X)

    h, w, M = F('.87'), F('.295'), F('1.35')
    require(F(1,3)-w > (M-1)*F(2,3)*w*F('.544') and F('.544')**2 > w)
    require(1-h > (M-1)*h*F('.418')*(1-h/25) and F('.418')**2 > h/5)
    t = r*r
    b = (t-1)*(5*t-h)/(t-w)
    require((5+h+b)**2 < 20*F('2.08')*(h+b*w))
    k = F('.38')
    f, n = k/(1-u), k/(1-u)**2
    z = (X+2*mu)*f+2*X*n
    e = u*d+u*u*(1+5*k+4*f)
    v = max(r*F('.04')*f, m*r*mu/(F('.04')*w)+z)
    require(z < F('.0091') and e < F('.060') and v < F('.020'))
    require(3*k > m+e+3*v)
    rhs = F(2,3)+e/3+(3-2/m)*v+2*z+2*(v+(u*u+X/2)*n)
    require((1-u)/L**2 > F('2.08')*rhs)
    # A closed box in the newly covered rate region.
    l, u, v, w = F(1,25000), F(1,20000), F(1,2), F(3,5)
    require(0 < l < u < v < w and u+w < 1 and u/v == mu)


def check_gain_pulse(medium):
    # High-gain pulse in the time of Sections O and P. All initial boxes are dyadic.
    # Box in O. Gain m >= 33/8, 7 < R < 10000, lambda < 7.
    lo, hi, low, high = F(1, 72), F(1, 60), F(1, 5), F(2, 9)
    require(0 < lo < hi < low < high and hi+high < F(8, 33))
    require(low > 7*hi and high < 10000*lo and low > F(1, 7))
    # The second box in P has 3 < m < 33/8 and 7 < R < 10000.
    lo, hi, low, high = F(1, 40), F(1, 36), F(1, 4), F(3, 10)
    require(0 < lo < hi < low < high and F(8, 33) < lo+low < hi+high < F(1, 3))
    require(low > 7*hi and high < 10000*lo)
    import numpy as np
    require(np.finfo(np.float64).eps == 2.0**-52)
    mx, mn = np.maximum, np.minimum
    h, eps, pad = 1/32, 1e-11, 1e-9

    def pulse(a, A, b, B, v, V, w, W):
        d = a-B
        x, X = 0*a+.01-eps, 0*a+.01+eps
        l, n, p, area = 0*a+1.043, 0*a+.023, 0*a+.0153, 0*a
        wb = w.copy()
        if medium:
            x, X = 0*a+.02-eps, 0*a+.02+eps
            l, n, p = 0*a+1.061, 0*a+.039, 0*a+.028
        idx = np.arange(len(a))
        result = a < 0
        for i in range(576):
            xu = X/(1-h)+eps
            vu = V+h*xu+eps
            wu = W+h*vu+eps
            live = (xu < 6) & (vu < 8) & (wu < 19) & (mx(l, mx(n, p)) < 1000)
            if not live.all():
                if not live.any():
                    return result
                xs = (idx, wb, a, A, b, B, d, x, X, v, V, w, W, xu, vu, wu, l, n, p, area)
                (idx, wb, a, A, b, B, d, x, X, v, V, w, W, xu, vu, wu, l, n, p, area) = (
                    z[live] for z in xs)
            xl = mx(0., x*(1-h*wu)-eps)
            vl = mx(0., v*(1-h*A)-eps)
            wl = mx(0., w*(1-h*B)-eps)
            v1, v2 = xl-A*vu, xu-a*vl
            w1, w2 = vl-B*wu, vu-b*wl
            x1, x2 = xl-wu*xu, xu-wl*xl
            t, r = h*(1-W-h*w2/2), h*(1-w-h*w1/2)
            area = area+h*mx(xl, x+h*x1/2)-eps
            wn = mx(0., w+h*(v-B*w)+h*h/2*(v1-mx(b*w2, B*w2))-eps)
            Wn = W+h*(V-b*W)+h*h/2*(v2-mn(b*w1, B*w1))+eps
            v, V = (mx(0., v+h*(x-A*v)+h*h/2*(x1-mx(a*v2, A*v2))-eps),
                    V+h*(X-a*V)+h*h/2*(x2-mn(a*v1, A*v1))+eps)
            w, W = wn, Wn
            x, X = (mx(0., x*(1+t*(1+t*(.5+t/6)))-eps),
                    X*(1+r*(1+r*(.5+r*(1/6+r/24))))+xu*h**5/100+eps)
            if medium and i == 383:
                # A bound below the required minimum rules out a periodic return.
                good = w < 0
                for j in range(12, 41):
                    t0 = j/8
                    lower = 1.
                    for j0 in range(26, 0, -1):
                        lower = 1+lower*t0/j0
                    decay = 1/lower+eps
                    rate = (w*(1-decay)+v/(A-b)*(1-decay-B/a))/t0
                    g = mn(w, rate)-1-1e-8
                    top = (W+V/d)*decay+X/(d*mx(g, .001))
                    good |= (g > .001) & (top+.02/(.6*(.6+a))+.0001 < wb)
                result[idx[good]] = True
            # Positive comparison for the shifted system on minors.
            L = (l+h*n+h*h*p)/(1-h**3*xu)+pad
            P = p+h*xu*L+pad
            N = n+h*P+pad
            l, n, p = l+h*N+pad, n/(1+d*h)+h*P+pad, p/(1+a*h)+h*xu*L+pad
        z = .97*area/A-.001
        lower = 1.
        for j in range(28, 0, -1):
            lower = 1+lower*z/j
        tail = ((X < 5e-6) & (w > 1.9) & (wb < 14/64) if medium
                else (X < 2e-6) & (w > 2))
        result[idx] |= (tail & (area > 2*A) & (z < 30)
                        & ((l+n/d+p/(a*d))*(1+1e-8) < lower))
        return result

    if medium:
        rates = [108/512, 171/512, 0., 22/512, 14/1024, 40/1024]
        bands, limit, level, speed = 24, .33334, .02, .6
    else:
        rates = [73/512, 125/512, 0., 1/32, 1/128, 21/1024]
        bands, limit, level, speed = 17, .24243, .01, .7
    cells = np.array([rates+[i/64, (i+1)/64] for i in range(bands)], dtype=np.float64).T.copy()
    for depth in range(35):
        a, A, b, B, v, V, w, W = cells
        keep = ((a+b <= limit) & (A >= 7*b)
                & (w <= A+B+level/(speed*(speed+a))+.0001)
                & (v <= B*(A+B)+level/(speed+a)+.0001))
        cells = np.ascontiguousarray(cells[:, keep])
        if not cells.shape[1]:
            return
        good = pulse(*cells)
        if good.all():
            return
        left = cells[:, ~good].copy()
        right = left.copy()
        a, A, b, B, v, V, w, W = left
        which = np.argmax(np.array([3*(A-a), 8*(B-b), 4*(V-v), W-w]), axis=0)
        for case, row in enumerate((0, 2, 4, 6)):
            where = which == case
            mid = (left[row, where]+left[row+1, where])/2
            left[row+1, where], right[row, where] = mid, mid
        cells = np.hstack((left, right))
    raise ArithmeticError("unresolved high-gain pulse box")


def check_gain_two():
    # Part Q. A closed box with 2 <= m <= 12/5 and 7 < R < 10000.
    lo, hi, low, high = F(1,24), F(1,20), F(3,8), F(9,20)
    require(0 < lo < hi < low < high and F(1,3) < lo+low < hi+high == F(1,2))
    require(low > 7*hi and high < 10000*lo)
    require(18*F(1,64) < F(7,24) and F(1,2)/8 == F(1,16))
    import numpy as np
    require(np.finfo(np.float64).eps == 2.0**-52)
    mx, mn = np.maximum, np.minimum
    u, dt, K, eps = 1/32, 1/4, 6, 1e-9

    def rad(x):
        return abs(x[1])+abs(x[2])+abs(x[3])+abs(x[4])

    def mag(x):
        return abs(x[0])+rad(x)

    def up(x):
        return x[0]+rad(x)

    def down(x):
        return x[0]-rad(x)

    def poly(t):
        y = 1.
        for i in range(26, 0, -1):
            y = 1+y*t/i
        return y

    def dec(t):
        return 1/poly(mn(32., mx(0., t)))+eps

    def limits(a, A, b, B, w, W):
        minimum = w-u/((1-W+a)*(1-W+b))-eps
        v = u/(1+A-minimum)-eps
        d = a-B
        V = W*d/(poly(18*d)-1)
        for i in range(73):
            z = i/4
            t = (1+a)*z-W*(poly(B*z)-1+eps)/B
            V += u*(.125 if i in (0, 72) else .25)*dec(t-eps)
        return minimum, v, V+eps

    def pulse(a, A, b, B, w, W):
        minimum, v, V = limits(a, A, b, B, w, W)
        c, C, f, H, d = (A+a)/2, (A-a)/2, (B+b)/2, (B-b)/2, a-B
        k = mx(.42, 1-W*1.83)
        l = 1/(1-u/(k*(k+a)*(k+d)))+eps
        n, p = l*u/((k+a)*(k+d))+eps, l*u/(k+a)+eps
        x, y, z, q, area = np.zeros((5, 5, len(a)))
        x[0], y[0], y[3] = u, (V+v)/2, (V-v)/2
        z[0], z[4] = (W+w)/2, (W-w)/2
        ex = ey = ez = eq = eF = eps
        for _ in range(56):
            xs, ys, zs = [x], [y], [z]
            for i in range(K):
                s = dt/(i+1)
                r = xs[i].copy()
                for j in range(i+1):
                    r -= xs[j]*zs[i-j][0]
                    r[1:] -= xs[j][0]*zs[i-j][1:]
                t = xs[i]-c*ys[i]
                t[1] -= C*ys[i][0]
                j = ys[i]-f*zs[i]
                j[2] -= H*zs[i][0]
                xs.append(s*r)
                ys.append(s*t)
                zs.append(s*j)
            x, y, z = sum(xs), sum(ys), sum(zs)
            out = dt*sum(xs[j]/(j+1) for j in range(K+1))
            area += out
            q[0] += dt
            q -= dt*sum(zs[j]/(j+1) for j in range(K+1))
            rx, ry, rz = [list(map(rad, s)) for s in (xs, ys, zs)]
            ax = [abs(s[0])+r for s, r in zip(xs, rx)]
            ay = [abs(s[0])+r for s, r in zip(ys, ry)]
            az = [abs(s[0])+r for s, r in zip(zs, rz)]
            require(((sum(ax) < 4) & (sum(ay) < 4) & (sum(az) < 10)).all())
            M = mx(ax[0], mag(x))+sum(ax[2:])+eps
            U = 1-mn(down(zs[0]), down(z))+sum(az[2:])+eps
            tail = ax[K]+sum(ax[j]*sum(az[K-j:]) for j in range(K+1))
            Sx = dt*(sum(rx)*sum(rz)+tail/(K+1))+eps
            Sy = dt*(C*sum(ry)+(ax[K]+A*ay[K])/(K+1))+eps
            Sz = dt*(H*sum(rz)+(ay[K]+B*az[K])/(K+1))+eps
            y0 = ey+Sy+eps
            z0 = ez+Sz+dt*y0+eps
            ztop = z0+dt**2*(ex+.1)+eps
            den = 1-dt*mx(0., U+ztop)-dt**3*M-eps
            require((den > .2).all())
            tx = (ex+Sx+dt*M*z0)/den+eps
            ty = y0+dt*tx+eps
            tz = ez+Sz+dt*ty+eps
            d0 = 1-dt*(U+tz)-eps
            require(((tx+eps < ex+.1) & (d0 > .2)).all())
            ex = ex/d0+(Sx+dt*M*tz)/mn(1., d0)+eps
            ey = ey/(1+dt*a)+Sy+dt*tx+eps
            ez = ez/(1+dt*b)+Sz+dt*ty+eps
            eq += dt*tz+eps
            eF += dt*tx+eps
            require(((ex < 1) & (ey < 1) & (ez < 1)).all())
            f0 = up(out)+dt*tx+eps
            j1 = dt**2*sum(xs[j]/((j+1)*(j+2)) for j in range(K+1))
            J = up(j1)+dt**2*tx/2+eps
            j = mx(0., down(j1)-dt**2*tx/2-eps)
            require(((f0 >= 0) & (f0 < 2) & (J < 2) & (j <= J)).all())
            L = (l+dt*n+dt**2*p/2)/(1-dt**2*f0/2)+eps
            require(((L < 500) & (n < 500) & (p < 500)).all())
            l, n, p = (l+dt*(1-d*dt/2+(d*dt)**2/6)*n+dt**2*p/2+L*dt*J/2+eps,
                       (1-d*dt+(d*dt)**2/2)*(n+dt*p)+L*J+eps,
                       (1-a*dt+(a*dt)**2/2)*p+l*(f0-a*(1-a*dt/2)*j)
                       +(n+dt*(p+L*f0)/2)*(dt*f0-j)+eps)
        low = down(z)-ez+mx(0., down(y)-ey)/(A-b)-eps
        high = up(z)+ez+(up(y)+ey)/d+eps
        Q = up(q)+eq+(up(y)+ey)/(d*a)+eps
        require(((low > 0) & (high < 20) & (abs(Q) < 100)).all())
        excluded = a < 0
        for j in range(40, 134):
            t = j/32
            E, R = dec(t), dec(t/2)
            g1 = low*(1-R)/(t/2)-1-eps
            g2 = 1-high*(R-E+2*eps)/(t/2)-eps
            left = E*u*dec(-Q)/(d*mx(.01, g1-B))
            rhs = t-low*(1-E)+eps
            qt = Q+rhs/np.where(rhs >= 0, mx(b, 1/65536), B)+eps
            h2 = mx(.01, g2)
            right = u*dec(-qt)/((h2+a)*(h2+b))
            valid = ((g1 > B+.01) & (g2 > .01) & (qt < 0) & (Q < 0)
                     & ((rhs < 0) | (b >= 1/65536)))
            excluded |= valid & (minimum > high*E+left+right+1e-6)
        loss = u*(dec((.6-.83*W)/B)+dec(7+.08/B))/(d*a*B)+eps
        F = (down(area)-eF+u*.999)/A-eps
        bound = (1-loss)*F-u*dec(7)/(.32*a*d)-1e-5
        stable = ((bound > 0) & (bound < 20) & (F > 2)
                  & (up(q)+eq+eps < -7) & (W < .31) & (down(z)-ez-eps > 1.7)
                  & ((l+n/d+p/(d*a))*(1+1e-6) < poly(mx(0, bound))))
        return excluded, stable

    cells = np.array([[i/64, (i+1)/64, j/256, (j+1)/256, k/64, (k+1)/64]
                      for i in range(18, 32) for j in range(16) for k in range(38)]).T
    for depth in range(10):
        a, A, b, B, w, W = cells
        minimum, v, V = limits(*cells)
        keep = ((a+b <= .5) & (3*(A+B) >= 1) & (A >= 7*b) & (minimum <= A+B) & (v <= V))
        cells = np.ascontiguousarray(cells[:, keep])
        if not cells.shape[1]:
            return
        excluded, stable = pulse(*cells)
        good = excluded | stable
        if good.all():
            return
        left = cells[:, ~good].copy()
        right = left.copy()
        a, A, b, B, w, W = left
        which = np.argmax(np.array([1.5*(A-a), 7*(B-b), W-w]), axis=0)
        for case, row in enumerate((0, 2, 4)):
            where = which == case
            mid = (left[row, where]+left[row+1, where])/2
            left[row+1, where], right[row, where] = mid, mid
        cells = np.hstack((left, right))
    raise ArithmeticError("unresolved gain-two box")


def check_chord():
    """Integer/rational coefficient test for the shifted chord."""
    class Poly(dict):
        def __add__(self, other):
            out = Poly(self)
            for key, c in poly(other).items():
                out[key] = out.get(key, 0) + c
            return out

        __radd__ = __add__

        def __sub__(self, other):
            return self + (-1)*other

        def __mul__(self, other):
            out = Poly()
            for k, a in self.items():
                if a:
                    for j, b in poly(other).items():
                        key = tuple(x+y for x, y in zip(k, j))
                        out[key] = out.get(key, 0) + a*b
            return out

        __rmul__ = __mul__

        def __pow__(self, n):
            out = poly(1)
            for _ in range(n):
                out = out*self
            return out

    def poly(c):
        return c if isinstance(c, Poly) else Poly({(0,)*5: c})

    vs = [Poly({(0,)*i + (1,) + (0,)*(4-i): 1}) for i in range(5)]
    l, r, q, b, m = vs
    x, p = F(3, 2), b - b*b
    y, z, t = l+x, r+x, q+x
    h, j = p+F(7, 4), p*(m+F(1, 2))+F(3, 8)
    S = 2+l+r

    def N(u):
        return j*(y*u+z*u+y*z)-h*y*z*u

    P = p*(m-1)*((S+q)*y*y*z*z*t*t+x*x*N(t)) + l*r*(S*x*x*N(t)-(S+q)*t*t*N(x))
    top = m+F(1, 8)-b
    rows = [(-1*b, 0, 3), (0, top, 3), (-1*b, top, 3), (0, F(1, 2), 8), (x, 7, 6)]
    for i, (lo, hi, n) in enumerate(rows):
        u = vs[i]
        coeffs = [Poly() for _ in range(n+1)]
        for k, c in P.items():
            if c:
                require(k[i] <= n)
                coeffs[k[i]][k[:i]+(0,)+k[i+1:]] = c
        P = sum(c*(lo+u*hi)**j*(1+u)**(n-j) for j, c in enumerate(coeffs))
    terms = [(k, c) for k, c in P.items() if c]
    require(len(terms) == 3584)
    require(all(c > 0 and k[3] > 0 and all(a <= row[2] for a, row in zip(k, rows))
               for k, c in terms))


def check_weighted_pulse():
    """Exact rational comparisons for the analytical large-gain route U."""
    def lower(x):
        return (neg_exp(-x) if x < 0 else exp_bounds(x))[0]

    def upper(x):
        return (neg_exp(-x) if x < 0 else exp_bounds(x))[1]

    # U3. The crest barrier and the two implications for the preceding minimum.
    for row in ("9/11 .483 .223 5.8 5.6 .90", ".90 .587 .297 6.8 6.7 .95",
                ".95 .655 .350 0 0 0"):
        A, R, C, K, Z, target = map(F, row.split())
        gamma = (2+2/(11*A))/8
        require(A*11 >= 3 and 4*121*A*(1-A) >= 1 and A >= F(2, 5))
        require((1-gamma)*A**2 >= R and (F(1, 2)-gamma/3)*A**3 >= C)
        if K:
            B = R+2*C*F(9, 11)*lower(-(2*R+C)/3)
            require(lower(-1)+(1+11*B)*lower(F(-1, 2)) > K)
            require(11*(F('.629')*K/2-F('.75'))-F('1.444') > 10)
            require(K*(1-(Z+2)*upper(-Z)) > Z)
            require(Z >= 2 and 2*K/3*(1+Z)*upper(-Z)+K*upper(-10) < 1-target)

    # U4. Height and mass, using the final row.
    def prim(t):
        return -R*t**3/6-C*t**4/24

    require(lower(F(-4, 11))*(1+4*R) > F('2.4'))
    require(C*sum(lower(prim(i+1)-prim(i)) for i in range(3)) > F('.457'))
    require(R+F('.457') > F('1.11'))
    require(A*(1-gamma) > F('.68') and lower(F('4.4')*F('.68')) > 19)
    require(F('.1')*F(12, 11)**2 < F('.12'))
    require(F('.1')*(F('.1')+F(1, 11))+F('.1')*F(12, 121) < F('.03'))
    require(F('.03')+F('.495')+F('.405')*(F(2, 11)+1/(121*F('.34'))) < F('.65'))

    # U5. Exponential tails and moments. Check (1-gamma)^(-1/gamma) < 3.25
    # at the upper bound gamma=137/500 by clearing the rational exponent.
    require(gamma < F('.274') and F(500, 363)**500 < F('3.25')**137)
    require(F('1.3')-F('.1')*(upper(F('1.3'))-1) > F('1.033') > F('1.3')*F('.79'))
    require(lower(F('-1.1'))*(1+11*R) > F('2.4'))
    require(F('.12')*upper(-11*F('1.033')) < F('.01')/11**3)
    require(F('.65')*upper(F('2.8')-11*F('1.54')) < F('.01')/11**3)
    z = F('.6')
    e = upper(F('1.5')*z)
    require(F('3.25') < lower(F('.79')*F('1.5')))
    require(F('.65')*((e-1)/z+e/(F('.79')-z)+1/z) < F('11.1'))
    require(F('.65')*(1/z+4*upper(z*z/F('.7'))+upper(-F('2.8')+4*z)/(F('1.4')-z)) < 6)

    # U6. Kernel, norm and the two endpoints of the log inequality.
    require(2*upper(-2)/z**2 < F('.76'))
    require(F('.76')*F('11.1')*6 < 51 and F(1, 121)+upper(-1)/F('.76') < 1)
    for mu, gap in ((0, F(2)), (1, F('.6'))):
        t = (F('.9')*11-F('.76'))*(F('1.11')+A*(1+mu)/11)
        require(lower(t-gap)*(1-F('.9')*mu) > 52*121)


if __name__ == "__main__":
    check_identity()
    check_strip()
    check_wedge()
    check_slope(F(7))
    check_pulse()
    check_boxes()
    check_harmonic()
    check_sections()
    check_extreme()
    check_mass()
    check_small_peak()
    check_harmonic_extension()
    check_sections_extension()
    check_mass_loss()
    check_weighted_peak()
    check_gain_pulse(False)
    check_gain_pulse(True)
    check_gain_two()
    check_chord()
    check_weighted_pulse()
    print(json.dumps({"interval": ["1", "1"]}))
