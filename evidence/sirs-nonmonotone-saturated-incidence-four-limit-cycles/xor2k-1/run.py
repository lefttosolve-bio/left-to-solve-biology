"""Exact certificate for the weak-focus bound and a sharp rational example."""

import json
from fractions import Fraction as Q


def check(condition):
    if not condition:
        raise ArithmeticError("certificate check failed")


# Sparse multivariate polynomials over Q. A monomial is a sorted string
# of variable letters, with repetitions for powers and "" for 1.
class Poly(dict):
    @staticmethod
    def lift(x):
        if isinstance(x, Poly):
            return x
        check(isinstance(x, (int, Q)))
        return Poly({"": Q(x)}) if x else Poly()

    def accumulate(self, monomial, value):
        value += self.get(monomial, 0)
        if value:
            self[monomial] = value
        else:
            self.pop(monomial, None)

    def __add__(self, other):
        result = Poly(self)
        for key, value in self.lift(other).items():
            result.accumulate(key, value)
        return result

    __radd__ = __add__

    def __mul__(self, other):
        other = self.lift(other)
        result = Poly()
        for a, x in self.items():
            for b, y in other.items():
                result.accumulate("".join(sorted(a + b)), x * y)
        return result

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)


def variables(letters):
    return [Poly({letter: Q(1)}) for letter in letters]


def obstructions(u, v, w, n, P):
    # Divide (n + P*x) by D and D by (1+x), keeping degrees 0..5.
    D = [1, u, v, w, 0, 0]
    numerator = [n, P, 0, 0, 0, 0]
    R, T = [], []
    for j in range(6):
        R.append(numerator[j] - sum(D[i]*R[j-i] for i in range(1, j+1)))
        T.append(D[j] - (T[j-1] if j else 0))

    # G' = 2*x*T, G(0) = 0. Remove constant, G and G^2 terms.
    G = [0, 0] + [Q(2, j)*T[j-2] for j in range(2, 6)]
    G2 = [sum(G[i]*G[j-i] for i in range(j+1)) for j in range(6)]
    R[0] -= n
    for basis, degree in ((G, 2), (G2, 4)):
        coeff = R[degree]
        R = [r - coeff*b for r, b in zip(R, basis)]
    check(all(not R[j] for j in (0, 2, 4)))
    return R[1], R[3], R[5]


def universal_bound():
    a, p, t, x, P, c, u, v, w, n = variables("aptxPcuvwn")
    # On the trace-zero locus, verify (1+x)*f/h and D_3.
    lam = Poly({"l": Q(1)})
    amp = (1+2*lam)*a
    check((-1+2*lam*a*x)*(1+x)+(1-p*x+a*x*x)
          == x*(amp-(1+p+a)+amp*x))
    check((1+t*x)*(1-p*x+a*x*x) ==
          1+(t-p)*x+(a-t*p)*x*x+t*a*x*x*x)
    e1 = obstructions(u, v, w, P-c, P)[0]
    check(e1 == P-u*(P-c))

    # When e1=0, P=n*u and c=n*(u-1). Both are positive.
    # This proves n != 0 and u*(u-1)>0 without choosing a sign for n.
    check((n*u)*(n*(u-1)) == n*n*(u*(u-1)))
    e1, e3, e5 = obstructions(u, v, w, n, n*u)
    check(not e1)
    check(e3 == n*(Q(1, 3)*(5*u-2)*v-w))
    # e3=0 implies v != 0 since w=t*a>0.
    # The remainder after removing a multiple of e3 is then nonzero.
    remainder = e5 - Q(1, 15)*(35*u*u-20*u-36*v)*e3
    check(remainder == -Q(2, 45)*n*v*(u-1)*(35*u*(u-1)+6))
    return 5  # degree of the last odd coefficient of R needed


def sharp_example():
    # Physical parameters with I*=1 and d+delta=1.
    b, d, k = Q(36654, 845), Q(41, 65), Q(4693, 26010)
    delta, mu = Q(24, 65), Q(140, 13)
    alpha, beta = Q(5, 1734), -Q(262, 2601)
    check(min(b, d, k, delta, mu, alpha) > 0 and beta*beta < 4*alpha)
    S, I, R = Q(57), Q(1), Q(140, 13)
    den = 1+beta*I+alpha*I*I
    infection = k*I*S/den
    check(b-d*S-infection+delta*R == 0)
    check(infection-(d+mu)*I == 0 and mu*I-(d+delta)*R == 0)
    h, lam, r = (d+delta)*den/(k*I), (d+mu)/(d+delta), mu/(d+delta)
    a, p, c = alpha*I*I/den, -(beta*I+2*alpha*I*I)/den, 1/den
    m, B = r-h, lam*h*a
    check(m > 0 and 1+h-lam*h*p == 0 and c == 1+p+a)
    check(I == d+delta == 1 and S == lam*h and b == d*(1+r+lam*h))
    check((k, alpha, beta) == (1/(h*c), a/c, -(p+2*a)/c))
    t, P = B/m, (1+2*lam)*a
    check((h, lam, p, t, a) == (5, Q(57, 5), Q(2, 19), Q(3, 95), Q(15, 4693)))
    u, v, w = t-p, a-t*p, t*a
    e1, e3, e5 = obstructions(u, v, w, P-c, P)
    check(e1 == e3 == 0 and e5 == Q(54891504, 993844236125))

    # Triangular Jacobian of trace condition, e1 and e3/n at the point.
    pivots = (1-lam*p, 2*a*(1-u), (5*u-2)/3-t)
    check(all(pivots))
    return next(j for j, value in enumerate((e1, e3, e5), 1) if value)


if __name__ == "__main__":
    upper = (universal_bound()+1)//2
    lower = sharp_example()
    check(lower == upper)
    print(json.dumps({"interval": [str(lower), str(upper)]}))
