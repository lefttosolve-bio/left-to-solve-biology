"""SAIRS stability certificate. Fractions for bounds, integer polynomials for identities."""
import json
from fractions import Fraction as Q
from itertools import combinations
from math import prod


NAMES = "mu nu gamma alpha delta_A delta_I beta_A beta_I".split()
BOXES = {
    "Figure5": "1/100000:1/10000 9/1000:11/1000 9/1000:11/1000 3/50:1 1/8:7/50 7/50:3/20 9/10:1 1/2:51/100",
    "Slow": "1/1000000:1/1000 1/1000000:1/1000 1/1000:1 1/100:2 1/10:1 1/100:1/10 7:100 1/1000:7",
    "Fast": "1/1000000:1 1/1000000:1 1:5 1/100:1 3:5 1/10:1 16:32 32:48",
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


class Poly(dict):
    """Sparse Z[variables], keyed by sorted tuples of variable names."""
    def __init__(self, arg):
        if isinstance(arg, str):
            arg = {(arg,): 1}
        if isinstance(arg, int):
            arg = {(): arg}
        super().__init__((k, v) for k, v in arg.items() if v)

    def __add__(self, other):
        terms = dict(self)
        for k, v in Poly(other).items():
            terms[k] = terms.get(k, 0) + v
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        terms = {}
        other = Poly(other)
        for k, v in self.items():
            for l, w in other.items():
                key = tuple(sorted(k + l))
                terms[key] = terms.get(key, 0) + v*w
        return Poly(terms)

    __rmul__ = __mul__


def identities():
    # Independent symbols. No evaluation at sample points.
    a, b, g, h, m, e, p = map(Poly, "a b g h m e p".split())
    s, y, w, Ae, r = map(Poly, "s y w Ae r".split())
    c, n = h*e, a+g
    L, J = b+c, n+b-m
    U, V, C, D = n+b, m+L, b*n+g*h, m*L
    K, B = (n-m)*(b-m)+g*h, U*V-C-D
    require(B == b*b+(m-g)*(a-c)+g*(a-h)+g*m+c*(a+b), "B")
    require((U+V)*(U*D+V*C)-(C+D)*(C+D) ==
            (C+D)*B+U*U*D+V*V*C, "storage determinant")

    # f=A+eI, I*=r A*, f*=(1+er)A*. The cross term holds for any r.
    A, I = Ae+y, r*Ae+h*w
    f, fe = A+e*I, (1+e*r)*Ae
    d = I-r*A
    require(r*Ae*f-fe*I == -Ae*d, "entropy cross term")
    require(f-fe == y+c*w, "force deviation")
    # Clear b in d=I-rA, using r=h/b. Verify the force derivative.
    bd = b*h*w-h*y
    require(bd == -h*(y-b*w), "I derivative")
    # A'=p s f+q S* d, I'=-b d, q S*=e a b/L.
    require(L*p*s*f+e*a*bd-e*L*bd == L*p*s*f+e*(a-L)*bd,
            "force derivative times L")
    wp = y-b*w
    x = s+y+(n-m)*w
    xp = -m*s-n*y-g*h*w+(n-m)*wp
    require(xp == -m*x-K*w, "linear filter")
    xpp = -m*xp-K*wp
    require(xpp+U*xp+C*x == K*s, "susceptible equation")
    require(xpp+V*xp+D*x == -K*(f-fe), "force equation")
    require(C == K+m*J, "exceptional branch")
    require(s == x-wp-J*w and f-fe == wp+L*w, "reconstruction")

    X, Y, Z, P = map(Poly, "X Y Z P".split())
    derivative = (U+V)*Y*Z+(C+D)*(Y*Y+X*Z)+(U*D+V*C)*X*Y
    require((Z+U*Y+C*X)*(Z+V*Y+D*X)-derivative ==
            Z*Z+B*Y*Y+C*D*X*X, "generic dissipation")
    derivative0 = (J+L)*w*wp+m*x*w-x*wp-m*P*x*x
    require(-s*(f-fe)-derivative0 ==
            wp*wp+J*L*w*w-(m+L)*x*w+m*P*x*x, "K=0 dissipation")


def as_pair(lo, hi):
    require(0 < lo <= hi, "positive interval")
    return [str(lo), str(hi)]


def certify(label, box):
    require(len(box) == 8 and all(0 < l < u for l, u in box), "box")
    (u, U), (v, V), (g, G), (h, H), (t, T), (d, D), (p, P), (q, R) = box
    require(p > D, "beta_A > delta_I")
    # Lower bound for a-L after cancellation of mu.
    gap = t-D+min(z*(1-R/p) for z in (h, H))
    require(gap >= 0, "entropy weight")
    b0, b1 = d+u, D+U
    # S* is monotone in each other coordinate and fractional linear in alpha.
    sl = min((z+t+u)/(P+z*R/b0) for z in (h, H))
    su = max((z+T+U)/(p+z*q/b1) for z in (h, H))
    s0l, s0u = (u+g)/(u+g+V), (U+G)/(U+G+v)
    require(s0l > su, "R0 > 1")
    # K=0: J=C/m, P=1/(J+L)+(m+L)^2/(2mJL). Bounds on both determinants.
    m0, m1 = u+g+v, U+G+V
    l0, l1 = b0+h*q/P, b1+H*R/p
    j0, j1 = (b0*(h+t+u+g)+g*h)/m1, (b1*(H+T+U+G)+G*H)/m0
    storage0 = (j0+l0)*(m0+l0)**2/(2*m1*j1*l1)
    loss0 = m0*j0*l0/(j1+l1)+(m0+l0)**2/4
    require(min(j0, storage0, loss0) > 0, "exceptional positivity")
    # A* = m(S0-S*) / [a + gamma(1+alpha/b)].
    al = (u+g+v)*(s0l-su)/(H+T+U+G*(1+H/b0))
    au = min(Q(1), (U+G+V)*(s0u-sl)/(h+t+u+g*(1+h/b1)))
    il, iu = h*al/b1, min(Q(1), H*au/b0)
    rl = (t*al+d*il+v*sl)/(G+U)
    ru = min(Q(1), (T*au+D*iu+V*su)/(g+u))
    volume = prod(high-low for low, high in box)
    print(json.dumps({
        "name": label, "volume": str(volume),
        "rates": dict(zip(NAMES, (as_pair(*pair) for pair in box))),
        "R0": as_pair(s0l/su, s0u/sl),
        "unique_endemic": {"S": as_pair(sl, su), "A": as_pair(al, au),
                           "I": as_pair(il, iu), "R": as_pair(rl, ru)},
        "successive_linear_pivots_lower": [str(b0), str(p+h*q/b1),
                                           str(h+t+u+g*(1+h/b1))],
        "certificate": {"a_minus_L_lower": str(gap),
                        "eta_lower": str(q*gap/(P*(b1+H*R/p))),
                        "B_lower": str(b0*b0), "K_nonzero_det_lower":
                        str((b0*(h+t+u+g)+(u+v+g)*b0)*b0*b0),
                        "K_zero_J_lower": str(j0),
                        "K_zero_storage_det_lower": str(storage0),
                        "K_zero_loss_det_lower": str(loss0)},
    }, sort_keys=True))
    return volume


def main():
    identities()
    boxes = {k: [tuple(map(Q, z.split(":"))) for z in row.split()]
             for k, row in BOXES.items()}
    for a, b in combinations(boxes.values(), 2):
        require(any(u <= x or y <= l for (l, u), (x, y) in zip(a, b)),
                "interiors intersect")
    total = sum(certify(k, b) for k, b in boxes.items())
    print(json.dumps({"interval": as_pair(total, total)}))


if __name__ == "__main__":
    main()
