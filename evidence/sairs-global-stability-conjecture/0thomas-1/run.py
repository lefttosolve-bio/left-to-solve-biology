"""SAIRS Lyapunov certificate. All interval endpoints and coefficients are exact."""
import json
from fractions import Fraction as F
from itertools import combinations
from math import prod


def check(value, label):
    if not value:
        raise ArithmeticError(label)


# A tiny integer polynomial ring for checking the two energy identities.
# A monomial is a sorted tuple of variable names, () denotes 1.
class Poly(dict):
    @staticmethod
    def cast(v):
        return v if isinstance(v, Poly) else Poly({(): v}) if v else Poly()

    def __add__(self, value):
        out = Poly(self)
        for key, n in Poly.cast(value).items():
            out[key] = out.get(key, 0) + n
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __mul__(self, value):
        out = Poly()
        for i, a in self.items():
            for j, b in Poly.cast(value).items():
                out = out + Poly({tuple(sorted(i+j)): a*b})
        return out

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, value):
        return self + (-value)

    def __rsub__(self, value):
        return (-self) + value


def identities():
    u, w, e, eta, B, d, A, c = [Poly({(s,): 1}) for s in "uwehBdAc"]
    z, Y, q = w-e, 1+w, 1-B
    # In the derivative use U'/m = -(u+w-Be), Y' ell/L = u(Y-Ae), Z'/ell = e.
    raw = (u+eta*w)*(u+w-B*e)*Y - c*w*u*(Y-A*e) - eta*B*z*e*Y
    # c=d0, d*Y=c*(Y-Ae). Separate d as a symbol in the second identity.
    Q = (u+eta*w)*(u+w-B*e) - d*w*u - eta*B*z*e
    check(raw == Q*Y + w*u*(d*Y-c*(Y-A*e)), "derivative reduction")
    linear = 2*eta*(e-w)-u
    squares = ((4*eta-B)*u*u + 4*eta*eta*q*w*w
               + 4*eta*(q+eta-d)*u*w + B*linear*linear)
    check(4*eta*Q == squares, "completion of squares")
    check((q+eta)*(q+eta) == q*q+2*q*eta+eta*eta, "discriminant")


NAMES = "mu nu gamma alpha delta_A delta_I beta_A beta_I".split()
tiny = F(1, 10**8)
edge = F(1152, 91)
boxes = {
    "central": [("1/1000","1/10"), ("1/10","1/5"), (5,6), (9,10),
                ("1/50","1/10"), (9,10), (64,96), (16,56)],
    "separated": [("1/1000",1), ("1/1000",50), (4,100), (1,8),
                  ("1/100",2), (20,100), (1024,100000), ("1/1000",1000)],
    "near_one": [(i, i+tiny) for i in [1,1,6,10,1,11]]
                + [(edge+100*tiny, edge+200*tiny), (edge/10, edge/10+tiny)],
}
boxes = {name: [(F(x), F(y)) for x, y in box] for name, box in boxes.items()}


def prove(name, rates):
    check(all(0 < x < y for x, y in rates), "positive widths and rates")
    (mu, nu, g, a0, da, di, p, r), (MU, NU, G, A0, DA, DI, P, R) = zip(*rates)
    check(p > DI and p > R, "strict beta_A inequalities")
    a, a_hi = a0+da+mu, A0+DA+MU
    b, b_hi = di+mu, DI+MU
    m, m_hi = mu+nu+g, MU+NU+G
    M, M_hi, n, n_hi = max(a,b), max(a_hi,b_hi), min(a,b), min(a_hi,b_hi)
    # h-b = alpha beta_I/beta_A. For h-a use cancellation of mu.
    step = A0*R/p
    lower_gap = min(a0*r/P, di-DA-A0*(1-r/P))
    check(lower_gap > 0, "h > max(a,b)")
    # k-h is positive because beta_I < beta_A. Thus M < h < k.
    # R0 = S0 * (beta_A + alpha beta_I/b)/a
    S0 = (mu+g)/(mu+g+NU)
    S0_hi = (MU+G)/(MU+G+nu)
    S, S_hi = a/(P+A0*R/b), a_hi/(p+a0*r/b_hi)
    R0, R0_hi = S0/S_hi, S0_hi/S
    check(R0 > 1, "endemic equilibrium exists")
    # Positive denominators. A* = m (S0-S*) / [a+g (1+alpha/b)].
    den, den_hi = a+g*(1+a0/b_hi), a_hi+G*(1+A0/b)
    a_star = m*(S0-S_hi)/den_hi
    A_star = m_hi*(S0_hi-S)/den
    i_star, I_star = a0*a_star/b_hi, A0*A_star/b
    r_star = (da*a_star+di*i_star+nu*S)/(G+MU)
    R_star = (DA*A_star+DI*I_star+NU*S_hi)/(g+mu)
    equilibrium = [(S,S_hi), (a_star,A_star), (i_star,I_star), (r_star,R_star)]
    equilibrium = [(x,min(y,F(1))) for x,y in equilibrium]
    check(all(0 < x <= y <= 1 for x,y in equilibrium), "equilibrium enclosure")

    # The parameter-only test in the proof. All three are UPPER bounds.
    t = step/(2*M+step)
    B_over_eta = n_hi*step/((M+step)*m) + A0/M
    spread = 4 + n_hi/m + (MU+NU)/g
    slack = 4 - B_over_eta - t*t*spread
    check(slack > 0, "strict quadratic dissipation")
    hard = name in ("central", "near_one")
    if hard:
        check(11*g*n > 4*M_hi*M_hi, "large gamma subcase")
        check(m_hi*(a_hi+b_hi+G) < a*b+g*(a0+b), "m C < D")
    if name == "near_one":
        check(R0_hi < 1+F(1, 10**6), "upper threshold proximity")

    volume = prod(y-x for x,y in rates)
    report = {
        "name": name, "rates": dict(zip(NAMES, rates)), "R0": [R0,R0_hi],
        "equilibrium": dict(zip("SAIR", equilibrium)),
        "unique_by_positive_divisors": {"b":b, "m":m, "gamma+mu":g+mu,
                                         "effective_beta":p+a0*r/b_hi, "A_divisor":den},
        "lyapunov": {"h_minus_M_lower":lower_gap, "t_upper":t,
                       "B_over_eta_upper":B_over_eta, "spread_upper":spread,
                       "normalized_discriminant_slack_lower":slack},
        "in_large_gamma_subcase":hard if hard else "not tested",
        "volume":volume,
    }
    print(json.dumps(report, default=str, sort_keys=True))
    return volume


def main():
    identities()
    for x, y in combinations(boxes.values(), 2):
        check(any(hi < lo2 or hi2 < lo for (lo,hi),(lo2,hi2) in zip(x,y)), "disjoint boxes")
    total = sum(prove(name, rates) for name, rates in boxes.items())
    print(json.dumps({"interval": [str(total), str(total)]}))


if __name__ == "__main__":
    main()
