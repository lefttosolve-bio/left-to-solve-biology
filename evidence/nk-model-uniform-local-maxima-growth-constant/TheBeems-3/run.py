"""Uniform K=1 only. Exact untruncated Bernstein power iteration."""
import json
from fractions import Fraction as F


def image(a):
    """Coefficients of 2(d+1)(d+2)(d+3) T h at degree d+3."""
    value = sum((i + 1) * (i + 2) * x for i, x in enumerate(a))
    slope = 2 * sum((i + 1) * x for i, x in enumerate(a))
    second = 2 * sum(a)
    b = []
    for x in reversed(a):
        b.append(value)
        value += slope
        slope += second
        second -= 4 * x
    b.extend((value, value + slope, value + 2 * slope + second))
    return b


def elevate(a):
    """Multiply by the new degree as well as raising the degree by one."""
    n = len(a)
    return [i * x + (n - i) * y
            for i, (x, y) in enumerate(zip([0] + a, a + [0]))]


def enclosure(steps, places):
    a = [1]
    for _ in range(steps):
        a = image(a)
    b = image(a)
    c = [2 * x for x in elevate(elevate(elevate(a)))]
    if len(b) != len(c) or min(a) <= 0 or min(c) <= 0 or min(b) <= 0:
        raise ArithmeticError("invalid witness")
    scale = 10 ** places
    lo = min((scale * x) // y for x, y in zip(b, c))
    hi = max((scale * x + y - 1) // y for x, y in zip(b, c))
    if not (0 < lo < hi < scale and hi - lo == 1):
        raise ArithmeticError("insufficient precision")
    return [f".{v:0{places}d}" for v in (lo, hi)]



def moments(n):
    a = [1]
    den = 1
    ms = []
    for _ in range(n):
        d = len(a) - 1
        ms.append(F(sum(a), (d + 1) * den))
        a = image(a)
        den *= 2 * (d + 1) * (d + 2) * (d + 3)
    return ms


def probe(ms, k, roots):
    p = [F(1)]
    for r in roots:
        p = [x - r * y for x, y in zip([0] + p, p + [0])]
    def moment(j):
        return sum(x * y * ms[2*k + i + l + j]
                   for i, x in enumerate(p) for l, y in enumerate(p))
    norm = moment(0)
    if norm <= 0:
        raise ArithmeticError("vanishing test")
    center = moment(1) / norm
    return center, moment(2) / norm - center**2


def finite_ring_checks():
    ms = moments(110)
    roots = []
    for k, sign, places in ((52, 1, 30), (44, -1, 30), (35, 1, 20)):
        a, residual_sq = probe(ms, k, roots)
        if not 0 <= residual_sq < F(1, 10**(2*places)):
            raise ArithmeticError("spectral residual")
        radius = F(1, 10**places)
        center = sign * a
        lo = (center - radius) * 10**places // 1
        hi = -((-(center + radius)) * 10**places // 1)
        print("mode", sign, lo, hi, "denominator", 10**places)
        roots.append(F(a * 10**95 // 1, 10**95))
        if k == 52:
            if not F(57166, 100000) < center - radius < center + radius < F(57168, 100000):
                raise ArithmeticError("first mode")
        elif k == 44:
            if not F(8014, 100000) < center - radius < center + radius < F(8015, 100000):
                raise ArithmeticError("second mode")
        elif not F(992, 100000) < center - radius < center + radius < F(993, 100000):
            raise ArithmeticError("third mode")
    if not F(1, 3) - sum((abs(x) - F(2, 10**20))**2 for x in roots) < F(282, 100000)**2:
        raise ArithmeticError("remaining spectrum")


if __name__ == "__main__":
    finite_ring_checks()
    print(json.dumps({"interval": enclosure(540, 399)}))

