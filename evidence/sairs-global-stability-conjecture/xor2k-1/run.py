"""Exact SAIRS certificate. One stdout claim, one detailed stderr witness."""
import json
import sys
from fractions import Fraction as Q
from math import isqrt, prod

NAMES = "beta_A beta_I alpha delta_A delta_I mu nu gamma".split()
# Each row gives the two endpoints of each interval in NAMES order.
ROWS = [
    "86 1000  .001 49   .001 .5    1 8   1 8   .000001 1    .5 1   .125 1",
    "32 80    80 896    .0001 .015 1 4   1 4   .000001 1    .5 1   .25 1",
    "1 1.2    2.231 2.6 .9 1       .9 1  .9 1  .1 .2        .2 .3  .9 1",
    "13 32    .01 2.5   .5 2       1 2   1 2   .000001 .01  .5 1   .5 1",
    "12 100   .01 2     .1 1       1 4   1 4   .000001 .01  .01 .02 .02 .025",
]


def require(test, message):
    if not test:
        raise ArithmeticError(message)


class Poly(dict):
    """Sparse rational polynomials for the identities, with sorted monomials."""
    def __add__(self, other):
        out = Poly(self)
        for key, val in poly(other).items():
            out[key] = out.get(key, 0) + val
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = Poly()
        for a, va in self.items():
            for b, vb in poly(other).items():
                key = tuple(sorted(a+b))
                out[key] = out.get(key, 0) + va*vb
                if not out[key]:
                    del out[key]
        return out

    __rmul__ = __mul__


def poly(x):
    return x if isinstance(x, Poly) else Poly({(): Q(x)} if x else {})


def variables(names):
    return (Poly({(name,): Q(1)}) for name in names.split())


def identities():
    # Clear x*u*v after dividing the entropy derivative by S*.
    x, u, v, F, H, U, z = variables("x u v F H U z")
    ds = -U*(x-1)-x*(F*(u-1)+H*(v-1))+z
    da = x*(F*u+H*v)-(F+H)*u
    lhs = (x-1)*u*v*ds + x*(u-1)*v*da + x*u*(v-1)*H*(u-v)
    rhs = (-(U+z)*(x-1)*(x-1)*u*v + z*(x-1)*x*u*v
           - H*x*(x*v*v+u*u-(x+1)*u*v))
    require(lhs == rhs, "entropy identity")
    a, b = variables("a b")
    require(a*a*v*v+u*u-(a*a+1)*u*v ==
            (a*v-u)*(a*v-u)-(a-1)*(a-1)*u*v, "ratio square")
    require((1+b)*(1+b)-(1+a)*(1+a) == (b-a)*(2+a+b), "root bound")

    # Multiply the remaining derivative (including gamma*s*r) by 4J/p.
    s, r, i, n, g, D, J, L = variables("s r i n g deltaA J L")
    for e in (0, 1):
        f = (1-2*e)*L
        k = D-e*J*L
        dr = (n-D)*s-(g+D)*r+f*i
        lhs = 4*J*(k*s*r+r*dr)-4*L*i*(J*(s+r)+i)
        w = 2*i+J*(s+2*e*r)
        rhs = J*J*L*s*s-L*w*w+4*J*(n*s*r-(g+k)*r*r)
        require(lhs == rhs, "infected square")
        t = 2*(g+k)*r-n*s
        require(4*(g+k)*(n*s*r-(g+k)*r*r) == n*n*s*s-t*t,
                "recovered square")


def parse(row):
    ends = list(map(Q, row.split()))
    require(len(ends) == 2 * len(NAMES), "dimension")
    box = tuple(zip(ends[::2], ends[1::2]))
    require(all(0 < l < u for l, u in box), "degenerate interval")
    require(box[0][0] >= box[4][1], "beta_A below delta_I")
    return box


def root_down(x):
    scale = 10**6
    v = isqrt(x.numerator * scale**2 // x.denominator)
    require(v*v <= x*scale**2 < (v+1)**2, "root rounding")
    return Q(v, scale)


def bounds(box):
    # Lowercase endpoints are lower, uppercase endpoints are upper.
    (a, A), (b, B), (c, C), (u, U), (v, V), (w, W), (n, N), (y, Y) = box
    g, G = y+w, Y+W
    d, D = v+w, V+W
    h, H = c+u+w, C+U+W

    # S* is fractional linear in alpha. Optimize it at both endpoints.
    sl = min((z+u+w)/(A+z*B/d) for z in (c, C))
    su = max((z+U+W)/(a+z*b/D) for z in (c, C))
    rl, ru = g/((g+N)*su), G/((G+n)*sl)
    # Optional tighter R0 endpoints when R0 decreases in mu.
    if N*H <= g*(g+n):
        rl = (y+W)/((y+W+N)*su)
        ru = (Y+w)/((Y+w+n)*sl)
    require(0 < sl <= su and 0 < rl <= ru, "equilibrium bounds")
    if rl <= 1:
        return None

    # Use the exact surplus g*(1-1/R0) to avoid cancellation near threshold.
    t, T = c/D, C/d
    al = g*(1-1/rl)/(H+Y*(1+T))
    au = G*(1-1/ru)/(h+y*(1+t))
    il, iu = t*al, T*au
    xl = (u*al+v*il+n*sl)/G
    xu = (U*au+V*iu+N*su)/g
    eq = [(sl, su), (al, au), (il, iu), (xl, xu)]
    eq = [(l, min(r, 1-sum(j for j, _ in eq)+l)) for l, r in eq]
    require(all(0 < l <= r < 1 for l, r in eq), "endemic enclosure")

    # Absorbing set and state-independent bounds after completing squares.
    m = Q(99, 100)*min(n, u, v)
    rho = m/(m+G)
    ell = root_down(sl/(1-rho))
    theta = C*B/(d*a+C*B)
    Z = theta*(1-1/ru)*H/(H+y*(1+t))/(1+ell)**2
    require(0 < Z < 1 and 0 < m < min(n, u, v), "state reduction")
    damping = (w+m)*(1-Z)-Y*Z
    delta = min(u, v)
    L = max(V-u, U-v)
    # Bound delta * J * |f| / k. J*|f| alone can exceed alpha.
    scaled = min(C, C*L/(C+d))
    # Use monotonicity of gamma/(gamma+mu+k) in the second term.
    loss = Y*(scaled+N*N/(Y+w+delta))/(4*delta)
    margin = damping-loss
    if margin <= 0:
        return None
    return dict(R0=[rl, ru], equilibrium=dict(zip("SAIR", eq)),
                pivots_lower=[d, a+c*b/D, h+y*(1+t), g],
                m=m, rho_lower=rho, ell=ell, Z_upper=Z,
                k_lower=delta, scaled_JL_upper=scaled, damping_lower=damping,
                loss_upper=loss, margin=margin)


def cover(box, depth=0):
    witness = bounds(box)
    if witness is not None:
        return [dict(box=dict(zip(NAMES, box)), **witness)]
    require(depth < 12, ("inconclusive", box))
    axis = (6, 7, 2, 0, 1, 3, 4, 5)[depth % 8]
    l, r = box[axis]
    mid = (l+r)/2
    return [leaf for part in ((l, mid), (mid, r))
            for leaf in cover(box[:axis]+(part,)+box[axis+1:], depth+1)]


def extensions():
    # Additional sufficient conditions, conditional on R0>1. See README.
    out = []
    for c, ratio in [(Q(1, 2), Q(4, 7)), (Q(3, 200), Q(28))]:
        z = c*ratio/(1+c*ratio)
        def lower(n):
            return Q(99, 100)*n*(1-z)-z-c/4-n*n/8
        minimum = min(lower(Q(1, 2)), lower(Q(1)))
        require(minimum > 0, "extension")
        out.append(dict(alpha_upper=c, beta_ratio_upper=ratio, margin=minimum))
    return out


def main():
    identities()
    boxes = list(map(parse, ROWS))
    volume = Q(0)
    reports = []
    for j, box in enumerate(boxes):
        for other in boxes[:j]:
            require(any(r <= x or z <= l for (l, r), (x, z) in zip(box, other)),
                    "overlapping interiors")
        size = prod(r-l for l, r in box)
        leaves = cover(box)
        require(sum(prod(r-l for l, r in leaf["box"].values())
                    for leaf in leaves) == size, "partition volume")
        require(all(leaf["margin"] > Q(1, 5000) for leaf in leaves),
                "common margin")
        reports.append(dict(box=dict(zip(NAMES, box)), volume=size, leaves=leaves))
        volume += size
    detail = dict(
        definitions="d=delta_I+mu, g=gamma+mu, h=alpha+delta_A+mu, "
                    "s=S-S*, i=I-I*, r=R-R*, R>=m/(m+g)",
        equilibrium="I*=alpha A*/d, S*=h/(beta_A+alpha beta_I/d), "
                    "A*=g(1-1/R0)/(h+gamma(1+alpha/d)), "
                    "R*=(delta_A A*+delta_I I*+nu S*)/g",
        uniqueness="Positive lower pivots d, effective transmission, "
                   "endemic A denominator, g in each leaf",
        lyapunov="S* [D(S,S*)+D(A,A*)+S* beta_I/d D(I,I*)] "
                 "+ p/2 [r^2 + L/alpha i^2]",
        weights="D(x,z)=x-z-z log(x/z), f=delta_I-delta_A, L=abs(f), "
                "J=alpha/(alpha+d), k=delta_A-J max(-f,0), p=gamma/k",
        derivative="V' <= -margin s^2 - p(g+k)(r-nu s/(2(g+k)))^2 "
                   "- p L/J (i+J(s/2+1_{f<0}r))^2 "
                   "- S* H (sqrt(x t)-1/sqrt(t))^2, "
                   "x=S/S*, t=I A*/(I* A), H=S* beta_I I*",
        extensions_if_R0_gt_1=dict(delta_min="1", nu=["1/2", "1"],
                                   gamma_max="1", cases=extensions()),
        regions=reports)
    print(json.dumps(detail, default=str), file=sys.stderr)
    print(json.dumps({"interval": [str(volume), str(volume)]}))


if __name__ == "__main__":
    main()
