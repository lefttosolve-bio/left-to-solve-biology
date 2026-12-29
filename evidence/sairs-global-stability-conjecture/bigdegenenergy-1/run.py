#!/usr/bin/env python3
"""Exact interval and Young-inequality checks for the SAIRS box certificate."""
import json
import sys
from fractions import Fraction as Q
from math import prod


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


class IV:
    """Closed intervals with exact rational endpoints (no floats)."""
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        require(self.lo <= self.hi, 'reversed interval')

    @staticmethod
    def coerce(v):
        return v if isinstance(v, IV) else IV(v)

    def __add__(self, v):
        v = self.coerce(v)
        return IV(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __sub__(self, v):
        v = self.coerce(v)
        return IV(self.lo - v.hi, self.hi - v.lo)

    def __rsub__(self, v):
        return self.coerce(v) - self

    def __mul__(self, v):
        v = self.coerce(v)
        ends = [x*y for x in (self.lo, self.hi) for y in (v.lo, v.hi)]
        return IV(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = self.coerce(v)
        require(v.lo > 0 or v.hi < 0, 'division interval contains zero')
        return self * IV(1/v.hi, 1/v.lo)

    def abs_upper(self):
        return max(abs(self.lo), abs(self.hi))

    def endpoints(self):
        return [str(self.lo), str(self.hi)]


def report(label, value):
    print(label, json.dumps(value, sort_keys=True), file=sys.stderr)


def main():
    box = {name: IV(*bounds) for name, bounds in {
        'beta_A': ('199/100', '201/100'),
        'beta_I': ('1/100000000', '2/100000000'),
        'gamma': ('1/100000000', '2/100000000'),
        'alpha': ('9/1000', '11/1000'),
        'delta_A': ('49/100', '51/100'),
        'delta_I': ('49/100', '51/100'),
        'mu': ('49/100', '51/100'),
        'nu': ('1/1000', '11/10000'),
    }.items()}
    require(all(0 < b.lo < b.hi for b in box.values()), 'not a positive full box')
    report('parameter box', {name: b.endpoints() for name, b in box.items()})
    p, q, g, alpha, da, di, mu, nu = (
        box[name] for name in ('beta_A', 'beta_I', 'gamma', 'alpha',
                               'delta_A', 'delta_I', 'mu', 'nu'))
    require(p.lo > di.hi, 'not outside beta_A < delta_I')
    sigma, eta = Q(1, 10), Q(1, 1000)
    require(0 < sigma < 1 and 0 < eta < 1, 'bad certificate constants')
    m = mu + nu + g
    k = alpha + da + mu
    ell = di + mu
    r = alpha / ell
    h = p + q*r
    d = k + g*(1+r)
    require(min(ell.lo, h.lo, d.lo) > 0, 'endemic linear solve not unique')
    s = k / h
    a = (mu + g - m*s) / d
    i = r*a
    rho = 1 - s - a - i
    require(s.lo > sigma and all(0 < b.lo <= b.hi < 1 for b in (s, a, i, rho)),
            'endemic point not enclosed in interior of certificate domain')
    rzero = (g + mu) / (m*s)
    require(rzero.lo > Q(9, 5), 'R0 bound failed')
    report('endemic enclosures (unique by positive ell, h, d)',
           {name: b.endpoints() for name, b in
            zip(('S', 'A', 'I', 'R', 'R0'), (s, a, i, rho, rzero))})

    # S' >= drift > 0 whenever S <= sigma, throughout the simplex.
    force = IV(0, max(p.hi, q.hi))
    drift = mu.lo - sigma*(force.hi + mu.hi + nu.hi)
    require(drift > 0, 'S floor is not absorbing')
    report('absorbing S floor, minimum drift below it, entry time bound',
           [str(sigma), str(drift), str(sigma/drift)])

    # See the exact entropy identity in README. Drop its AM-GM term and
    # the nonpositive term -p*a*x^2/S. Bound all other coefficients here.
    S = IV(sigma, 1)
    Fe = h*a
    weight = (q*s)/ell
    require(weight.lo > 0, 'entropy weight not positive')
    report('Lyapunov eta and I-entropy weight enclosure', [str(eta), weight.endpoints()])
    diag = [(m/S - eta*force).lo, (eta*(p*S+g)).lo, (eta*ell).lo]
    mixed = [(g/S + eta*(m+Fe+q*s*r)).hi,
             (g/S + eta*q*s).hi,
             (eta*(alpha-q*S-g)).abs_upper()]
    require(all(b >= 0 for b in mixed), 'mixed coefficient bound negative')
    # For each pair absorb B|uv| with U*u^2+W*v^2, using 4UW >= B^2.
    allocations = [(0, 1, Q(17, 1000), Q(1, 10000)),
                   (0, 2, Q(1, 1000), Q(1, 10000000)),
                   (1, 2, Q(1, 20000), Q(9, 10000000))]
    remaining = diag.copy()
    for b, (j, k_idx, U, W) in zip(mixed, allocations, strict=True):
        require(U > 0 and W > 0 and 4*U*W >= b*b, 'Young inequality failed')
        remaining[j] -= U
        remaining[k_idx] -= W
    conservative = (Q(47, 100), Q(49, 1000000), Q(979, 1000000))
    require(all(c >= target > 0 for c, target in zip(remaining, conservative, strict=True)),
            'strict Lyapunov dissipation failed')
    report('Young certificate', {'diagonal_lower_bounds': list(map(str, diag)),
           'mixed_upper_bounds_xy_xz_yz': list(map(str, mixed)),
           'pair_allocations': [[j,k_idx,str(U),str(W)] for j,k_idx,U,W in allocations],
           'dissipation_lower_bounds': list(map(str, remaining))})

    volume = prod(b.hi - b.lo for b in box.values())
    require(volume > 0, 'no positive-volume improvement')
    print(json.dumps({'interval': [str(volume), str(volume)]}))


if __name__ == '__main__':
    main()
