"""Exact-enclosure certificate for the fold in the 1952 Hodgkin–Huxley model."""
from fractions import Fraction
import io
import json
import math
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


# Interval
def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = self.lo if hi is None else np.asarray(hi, dtype=np.float64)

    def __add__(self, other):
        b = interval(other)
        return Interval(down(self.lo + b.lo), up(self.hi + b.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        b = interval(other)
        a0b0 = self.lo * b.lo
        a0b1 = self.lo * b.hi
        a1b0 = self.hi * b.lo
        a1b1 = self.hi * b.hi
        return Interval(
            down(np.minimum(np.minimum(a0b0, a0b1), np.minimum(a1b0, a1b1))),
            up(np.maximum(np.maximum(a0b0, a0b1), np.maximum(a1b0, a1b1))),
        )

    __rmul__ = __mul__

    def reciprocal(self):
        if np.any((self.lo <= 0) & (self.hi >= 0)):
            raise ArithmeticError("division by an interval containing zero")
        return Interval(down(1 / self.hi), up(1 / self.lo))

    def __truediv__(self, other):
        return self * interval(other).reciprocal()

    def __getitem__(self, key):
        return Interval(self.lo[key], self.hi[key])

    def magnitude(self):
        return np.maximum(-self.lo, self.hi)

    def center(self):
        return (self.lo + self.hi) * 0.5

    def strict_contains(self, other):
        return (other.lo > self.lo) & (other.hi < self.hi)

    def finite(self):
        return np.all(np.isfinite(self.lo) & np.isfinite(self.hi) & (self.lo <= self.hi))


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def q(numerator, denominator=1):
    if int(float(numerator)) != numerator or int(float(denominator)) != denominator:
        raise ArithmeticError("rational constants must start from exact integer operands")
    return Interval(numerator) / denominator


def stack(xs, axis=0):
    return Interval(
        np.stack([x.lo for x in xs], axis=axis),
        np.stack([x.hi for x in xs], axis=axis),
    )


def _directed_sum(xs, axis, rounding):
    values = np.moveaxis(xs, axis, -1)
    if values.shape[-1] == 0:
        return np.zeros(values.shape[:-1])
    while values.shape[-1] > 1:
        pairs = values.shape[-1] // 2
        summed = rounding(values[..., :2*pairs:2] + values[..., 1:2*pairs:2])
        if values.shape[-1] % 2:
            values = np.concatenate((summed, values[..., -1:]), axis=-1)
        else:
            values = summed
    return values[..., 0]


def sum_upper(xs, axis=-1):
    return _directed_sum(xs, axis, up)


def sum_interval(a, axis=-1):
    return Interval(_directed_sum(a.lo, axis, down), _directed_sum(a.hi, axis, up))


def exp_thin(x):
    """exp at point arrays. Halving gives an argument of magnitude at most one."""
    divisions = max(0, math.ceil(math.log2(max(1.0, np.max(np.abs(x))))))
    if divisions > 18:
        raise ArithmeticError("exponential exceeds the implemented range")
    z = Interval(x) / (1 << divisions)
    if np.any(z.magnitude() > 1 + 2**-20):
        raise ArithmeticError("bad exp scaling")
    # For |z| <= 1 + 2^-20, the Taylor error after degree 19 is < 4/20!.
    terms = THIN_EXP_COEFFS
    result = terms[-1]
    for coeff in reversed(terms[:-1]):
        result = coeff + z * result
    result = result + EXP_TAIL
    for _ in range(divisions):
        result *= result
    return result


def exp(x):
    x = interval(x)
    low = exp_thin(x.lo)
    high = exp_thin(x.hi)
    return Interval(low.lo, high.hi)


def exprel_coefficients(x, order):
    """The coefficients E^(j)(x)/j! are increasing for all real x."""
    endpoint = np.concatenate((x.lo, x.hi), axis=0)
    near = np.abs(endpoint) < 1
    far_argument = Interval(np.where(near, 1, endpoint))
    near_argument = Interval(np.where(near, endpoint, 0))
    efar = exp(far_argument)
    previous = (efar - 1) / far_argument
    out = []
    for k in range(order + 1):
        if k:
            previous = (efar * THIN_EXP_COEFFS[k] - previous) / far_argument
        # E^(k)(x)/k! = sum_l (x^l / (l! k! (k+l+1))).
        coeffs = REL_COEFFS[k]
        value = coeffs[-1]
        for coeff in reversed(coeffs[:-1]):
            value = coeff + near_argument * value
        value += EXP_TAIL * THIN_EXP_COEFFS[k]
        mid = len(x.lo)
        out.append(Interval(
            np.where(near, value.lo, previous.lo)[:mid],
            np.where(near, value.hi, previous.hi)[mid:],
        ))
    return out


# These factorials are represented exactly up to 22!, and the value 20!
# is an exact binary64 integer. Every reciprocal is rounded outward.
THIN_EXP_COEFFS = tuple(q(1, math.factorial(k)) for k in range(23))
EXP_RADIUS = q(4, math.factorial(20)).hi
EXP_TAIL = Interval(-EXP_RADIUS, EXP_RADIUS)
REL_COEFFS = tuple(
    tuple(THIN_EXP_COEFFS[k] * THIN_EXP_COEFFS[l] / (k + l + 1) for l in range(23))
    for k in range(23)
)


# Taylor
class Jet:
    """Value, period tangent, full initial derivative, and mixed derivative."""
    __slots__ = ("x", "u", "dx", "du")

    def __init__(self, x, u=0, dx=0, du=0):
        self.x, self.u, self.dx, self.du = map(interval, (x, u, dx, du))

    def __add__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.x + other, self.u, self.dx, self.du)
        return Jet(self.x + other.x, self.u + other.u, self.dx + other.dx, self.du + other.du)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, -self.u, -self.dx, -self.du)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.x * other, self.u * other, self.dx * other, self.du * other)
        return Jet(
            self.x * other.x,
            self.x * other.u + self.u * other.x,
            self.x * other.dx + self.dx * other.x,
            self.x * other.du + self.u * other.dx + self.dx * other.u + self.du * other.x,
        )

    __rmul__ = __mul__

    def lift(self, value, first, second):
        return Jet(value, first * self.u, first * self.dx,
                   first * self.du + second * self.u * self.dx)

    def recip(self):
        inverse = self.x.reciprocal()
        inv2 = inverse * inverse
        return self.lift(inverse, -inv2, 2 * inv2 * inverse)

    def __truediv__(self, other):
        return self * (other.recip() if isinstance(other, Jet) else interval(other).reciprocal())


class Series:
    """A lazy power series whose nodes cache every calculated coefficient."""

    def __init__(self, coefficient=None, initials=()):
        self.coefficient = coefficient
        self.values = list(initials)

    def __getitem__(self, k):
        while k >= len(self.values):
            self.values.append(self.coefficient(len(self.values)))
        return self.values[k]

    def append(self, value):
        self.values.append(value)

    def __add__(self, other):
        if isinstance(other, Series):
            return Series(lambda k: self[k] + other[k])
        return Series(lambda k: self[k] + other if k == 0 else self[k])

    __radd__ = __add__

    def __neg__(self):
        return Series(lambda k: -self[k])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Series):
            return Series(lambda k: sum(self[j] * other[k-j] for j in range(k+1)))
        return Series(lambda k: self[k] * other)

    __rmul__ = __mul__

    def recip(self):
        zero = self[0].recip()
        out = Series(lambda k: -(sum(self[j] * out[k-j] for j in range(1, k+1)) * zero),
                     [zero])
        return out

    def exp(self):
        c0 = exp(self[0].x)
        out = Series(
            lambda k: sum(self[j] * out[k-j] * j for j in range(1, k+1)) / k,
            [self[0].lift(c0, c0, c0)],
        )
        return out

    def exprel(self, order):
        initial = self[0]
        ranges = exprel_coefficients(initial.x, order + 2)
        seq = [initial.lift(ranges[k], (k+1)*ranges[k+1], ((k+1)*(k+2))*ranges[k+2])
               for k in range(order+1)]
        if not order:
            return Series(initials=[seq[0]])
        powers = [None, self]
        for j in range(2, order+1):
            source = powers[-1]
            def term(k, source=source, j=j):
                return sum(self[i] * source[k-i] for i in range(1, k-j+2))
            powers.append(Series(lambda k, r=term, j=j: r(k) if k >= j else Jet(0)))
        return Series(lambda k: sum(powers[j][k] * seq[j] for j in range(1, k+1)), [seq[0]])


def units(index, columns, box):
    out = np.zeros((len(box.lo), columns))
    out[:, index] = 1
    return out


def series(box, order):
    """Expects columns (u/100,m,n,h,u_T/100,m_T,n_T,h_T,J,T)."""
    if box.lo.shape[1] != 10:
        raise ValueError("expected ten coordinates")
    dimensions = box.lo.shape[1]
    states = [
        Series(initials=[Jet(box[:, i:i+1], box[:, i+4:i+5],
                             units(i, dimensions, box), units(i+4, dimensions, box))])
        for i in range(4)
    ]
    a, m, n, h = states
    J = Jet(box[:, 8:9], dx=units(8, dimensions, box))
    ratio = Jet(box[:, 9:10], 1, units(9, dimensions, box)) / 20
    u = a * 100
    an = ((10 - u) * q(1, 10)).exprel(order).recip() * q(1, 10)
    am = ((25 - u) * q(1, 10)).exprel(order).recip()
    bn = (u * q(-1, 80)).exp() * q(1, 8)
    bm = (u * q(-1, 18)).exp() * 4
    ah = (u * q(-1, 20)).exp() * q(7, 100)
    bh = (((30 - u) * q(1, 10)).exp() + 1).recip()
    m2, n2 = m*m, n*n
    u_rhs = (-(m2*m*h*(u-115)*120) - n2*n2*(u+12)*36 - (u-q(10613, 1000))*q(3, 10) + J)
    rhs = [
        u_rhs * q(1, 100) * ratio,
        (am - (am+bm)*m) * ratio,
        (an - (an+bn)*n) * ratio,
        (ah - (ah+bh)*h) * ratio,
    ]
    for k in range(order):
        for state, field in zip(states, rhs):
            state.append(field[k] / (k+1))
    values = []
    derivatives = []
    for k in range(order+1):
        jet = [state[k] for state in states]
        values.append(stack([v.x[:, 0] for v in jet] + [v.u[:, 0] for v in jet], axis=1))
        derivatives.append(stack([v.dx for v in jet] + [v.du for v in jet], axis=1))
    return values, derivatives


# Taylor Step
def inflate(x, relative, padding):
    width = up(x.hi - x.lo)
    extra = up(up(width * relative) + padding)
    return Interval(down(x.lo - extra), up(x.hi + extra))


def horner(coeffs, h):
    result = coeffs[-1]
    for term in reversed(coeffs[:-1]):
        result = result * h + term
    return result


def hull(a, b):
    return Interval(np.minimum(a.lo, b.lo), np.maximum(a.hi, b.hi))


def power(h, degree):
    product = Interval(np.ones_like(h.lo))
    for _ in range(degree):
        product *= h
    return product


def validate_step(x, steps, order, *, print_widths=False):
    h = Interval(steps[:, None])
    times = Interval(np.zeros_like(h.lo), h.hi)
    end_multiplier = power(h, order+1)
    range_multiplier = power(times, order+1)
    coefficients, derivative = series(x, order)
    base = horner(coefficients, times)
    rough = inflate(base, 0.25, 2**-24)
    for _ in range(4):
        y = Interval(
            np.column_stack((rough.lo, x.lo[:, 8:])),
            np.column_stack((rough.hi, x.hi[:, 8:])),
        )
        coarse_coefficients, coarse_derivatives = series(y, order+1)
        enclosure = base + range_multiplier * coarse_coefficients[-1]
        if not enclosure.finite():
            raise ArithmeticError("nonfinite enclosure")
        if np.all(rough.strict_contains(enclosure)):
            break
        failing = np.flatnonzero(~np.all(rough.strict_contains(enclosure), axis=1))
        if print_widths:
            print("rough enclosure failed at", failing.tolist(), flush=True)
        rough = inflate(hull(rough, enclosure), 0.125, 2**-24)
    else:
        raise ArithmeticError("could not enclose a time segment")

    result = horner(coefficients, h) + end_multiplier * coarse_coefficients[-1]
    norm = np.max(sum_upper(coarse_derivatives[1].magnitude(), axis=2), axis=1)
    flow_bound = exp(Interval(norm) * Interval(steps)).hi
    remainder_norm = sum_upper(coarse_derivatives[-1].magnitude(), axis=2)
    remainder = up(up(end_multiplier.hi * remainder_norm) * flow_bound[:, None])
    derivative_enclosure = horner(derivative, Interval(steps[:, None, None]))
    derivative_enclosure = derivative_enclosure + Interval(-remainder[:, :, None], remainder[:, :, None])
    if not result.finite() or not derivative_enclosure.finite():
        raise ArithmeticError("nonfinite Taylor flow")
    if print_widths:
        print("Taylor value remainder", np.max((end_multiplier * coarse_coefficients[-1]).magnitude()))
        print("Taylor derivative remainder", np.max(remainder))
        print("Largest rough state width", np.max(rough.hi - rough.lo))
    return result, derivative_enclosure, rough, coarse_coefficients[1]


# Shooting
def as_box(center, amount):
    return Interval(down(center - amount), up(center + amount))


def matmul(a, b):
    return sum_interval(a[..., :, :, None] * b[..., None, :, :], axis=-2)


def matvec(a, b):
    return sum_interval(a * b[..., None, :], axis=-1)


class CyclicPreconditioner:
    """Produce exact binary64 rows of an approximate inverse, one node at a time."""

    def __init__(self, a, b, fixed):
        self.a, self.b = a, b
        self.m, self.d, _ = a.shape
        self.fixed = list(fixed)
        self.free = [j for j in range(self.d) if j not in self.fixed]
        self.width = self.d*self.m
        self.unit = np.eye(self.d)
        self.start = self.unit.copy()
        self.start[:, self.fixed] = 0
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            sensitivity, residual = self.advance(sensitivity, residual, j)
        self.root = np.linalg.solve(sensitivity - self.start, -residual)

    def zero(self):
        return np.zeros((self.d, self.width))

    def advance(self, sensitivity, residual, j):
        sensitivity = self.a[j] @ sensitivity
        sensitivity[:, self.fixed] += self.b[j]
        residual = self.a[j] @ residual
        residual[:, self.d*j:self.d*(j+1)] -= self.unit
        return sensitivity, residual

    def blocks(self):
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            rows = sensitivity @ self.root + residual
            if j == 0:
                rows[self.fixed] = self.root[self.fixed]
            yield rows
            sensitivity, residual = self.advance(sensitivity, residual, j)

    def solve(self, rhs):
        return np.concatenate([rows @ rhs.ravel() for rows in self.blocks()])


def inverse_errors(preconditioner, a, b, values, *, report=False):
    """Enclose R*values and bound ||I-R*D|| with no unvalidated matrix products."""
    m, d = preconditioner.m, preconditioner.d
    fixed = preconditioner.fixed
    contractions = []
    residuals = []
    for i, rows in enumerate(preconditioner.blocks()):
        r = Interval(rows.reshape(d, m, d).transpose(1, 0, 2))
        target = sum_interval(matvec(r, values), axis=0)
        residuals.append(target)

        shift = Interval(np.roll(r.lo, 1, axis=0))
        product = matmul(r, a) - shift
        parameter_columns = sum_interval(matmul(r, b), axis=0)
        error_lo = product.lo.copy()
        error_hi = product.hi.copy()
        error_lo[0][:, fixed] = parameter_columns.lo
        error_hi[0][:, fixed] = parameter_columns.hi
        error_lo[i] = down(error_lo[i] - preconditioner.unit)
        error_hi[i] = up(error_hi[i] - preconditioner.unit)
        abs_error = Interval(error_lo, error_hi).magnitude()
        contractions.extend(sum_upper(sum_upper(abs_error, axis=2), axis=0))
    return max(contractions), Interval(
        np.stack([x.lo for x in residuals]), np.stack([x.hi for x in residuals])
    )


def fold_enclosure(data, radius, order):
    center = data[:, :10]
    steps = data[:, -1]
    radii = np.full_like(center, radius)
    # The phase equation fixes the section voltage, and its derivative is zero.
    radii[0, [0, 4]] = 0
    box = as_box(center, radii)
    box.lo[0, [0, 4]] = center[0, [0, 4]]
    box.hi[0, [0, 4]] = center[0, [0, 4]]
    print("computing thin center residual", flush=True)
    middle_flow, thin_derivative, _, _ = validate_step(Interval(center), steps, order, print_widths=True)
    residual = middle_flow - np.roll(center[:, :8], -1, axis=0)
    print("computing interval box derivative", flush=True)
    _, derivative, ranges, velocities = validate_step(box, steps, order, print_widths=True)
    a, b = derivative[:, :, :8], derivative[:, :, 8:]
    preconditioner = CyclicPreconditioner(thin_derivative[:, :, :8].center(),
                                         thin_derivative[:, :, 8:].center(), [0, 4])
    bound, applied_residual = inverse_errors(preconditioner, a, b, residual)
    correction = np.max(applied_residual.magnitude())
    contraction_test = up(correction + up(radius*bound))
    print("max residual", np.max(residual.magnitude()), "preconditioned", correction,
          "contraction", bound, "total radius", contraction_test, "box radius", radius, flush=True)
    if not (bound < 1 and contraction_test < radius):
        raise ArithmeticError("the shooting Krawczyk inclusion did not close")
    displacement = (Interval(correction) / (1-Interval(bound))).hi
    current_error = up(applied_residual[0, 0].magnitude() + up(bound*displacement))
    current = Interval(center[0, 8]) + Interval(-current_error, current_error)
    print("sharpened current enclosure", current.lo, current.hi, flush=True)
    return box, derivative, ranges, velocities, current


# Fold Checks
def fold_curvature(box, derivative):
    a, b = derivative[:, :4, :4], derivative[:, :4, 8:9]
    second = matvec(derivative[:, 4:8, :4], box[:, 4:8]) + derivative[:, 4:8, 9]
    rhs = -second
    preconditioner = CyclicPreconditioner(a.center(), b.center(), [0])
    approx = preconditioner.solve(rhs.center()).reshape(-1, 4)
    nodes = approx.copy()
    nodes[0, 0] = 0
    residual = rhs - (
        matvec(a, Interval(nodes)) + b[:, :, 0] * approx[0, 0]
        - np.roll(nodes, -1, axis=0)
    )
    contraction, errors = inverse_errors(preconditioner, a, b, residual)
    if contraction >= 1:
        raise ArithmeticError("could not validate the branch Jacobian")
    maximum_error = (Interval(np.max(errors.magnitude())) / (1-Interval(contraction))).hi
    current_curvature = Interval(approx[0, 0]) + Interval(-maximum_error, maximum_error)
    print("branch Jacobian contraction", contraction, "J curvature", current_curvature.lo,
          current_curvature.hi, flush=True)
    if current_curvature.lo <= 0:
        raise ArithmeticError("the test did not establish positive current curvature")


def prove_least_period(box, ranges, velocities):
    section_voltage = box.lo[0, 0]
    section_possible = (ranges.lo[:, 0] <= section_voltage) & (ranges.hi[:, 0] >= section_voltage)
    up_possible = section_possible & (velocities.lo[:, 0] > 0)
    down_possible = section_possible & (velocities.hi[:, 0] < 0)
    print("possible crossings (up, down)", np.flatnonzero(up_possible).tolist(),
          np.flatnonzero(down_possible).tolist(), flush=True)
    if not up_possible[0] or not up_possible[-1] or np.any(section_possible & ~(up_possible | down_possible)):
        raise ArithmeticError("unclassified or nontransverse section crossing")
    if np.count_nonzero(up_possible & ~np.roll(up_possible, 1)) != 1:
        raise ArithmeticError("could not separate the single upward-crossing arc")


def monodromy_enclosure(step_matrices):
    """Validate the entire forward linear solve without interval wrapping."""
    center = step_matrices.center()
    points = [np.eye(4)]
    for step in center:
        points.append(step @ points[-1])
    points = np.array(points)
    residual = matmul(step_matrices, Interval(points[:-1])) - points[1:]
    weights = np.zeros((len(center), 4, 4))
    worst_contraction = worst_residual = 0.0
    for i, step in enumerate(center):
        weights[:i] = step @ weights[:i]
        weights[i] = np.eye(4)
        action = sum_interval(matmul(Interval(weights[:i+1]), residual[:i+1]), axis=0)
        worst_residual = max(worst_residual, np.max(action.magnitude()))
        product_error = Interval(weights[:i]) - matmul(
            Interval(weights[1:i+1]), step_matrices[1:i+1]
        )
        row_error = sum_upper(sum_upper(product_error.magnitude(), axis=2), axis=0)
        worst_contraction = max(worst_contraction, np.max(row_error))
    if worst_contraction >= 1:
        raise ArithmeticError("could not enclose the periodic variational solve")
    error = (Interval(worst_residual) / (1-Interval(worst_contraction))).hi
    print("variational preconditioner contraction", worst_contraction,
          "uniform error", error, flush=True)
    final_error = Interval(-error, error) * Interval(row_error[:, None])
    return Interval(points[-1]) + action + final_error


def verify_other_multipliers(derivative, initial_velocity):
    monodromy = monodromy_enclosure(derivative[:, :4, :4])
    print("monodromy width", np.max(monodromy.hi-monodromy.lo), flush=True)
    slope = initial_velocity[1:4] / initial_velocity[0]
    section = monodromy[1:4, 1:4] - slope[:, None] * monodromy[0:1, 1:4]
    trace = sum(section[j, j] for j in range(3))
    second = sum(section[i, i] * section[j, j] - section[i, j] * section[j, i]
                 for i in range(3) for j in range(i+1, 3))
    linear = trace - 1
    constant = second - linear
    if not (linear.finite() and constant.finite()):
        raise ArithmeticError("nonfinite multiplier bounds")
    total = up(linear.magnitude() + constant.magnitude())
    print("other multiplier quadratic: |linear| + |constant| <=", total, flush=True)
    if total >= 1:
        raise ArithmeticError("could not exclude other multipliers outside the unit disk")

# Untrusted centers, encoded as integer multiples of 2^-52.
SEED = """
900719925474099 1156170640783593 2012521940233590 1579988675927728 0 37698690382539 52786068202769 -100950084952024
905156552971004 1160306392290426 2013295193271154 1578624185726174 -221282024697 37599256315994 52772289464514 -100902409223794
909656251472734 1164494975038090 2014074980038975 1577247809857513 -444661626958 37499421811382 52758378658521 -100853995952349
914220230217968 1168737320231053 2014861408249418 1575859341784543 -670177846982 37399183726065 52744334841288 -100804832830067
918849726444874 1173034378904846 2015654587928802 1574458570494855 -897870737040 37298538796368 52730157042343 -100754907264009
923546006113494 1177387122394714 2016454631476925 1573045280398948 -1127781391445 37197483632203 52715844263283 -100704206370319
928310364646740 1181796542815049 2017261653728280 1571619251226796 -1359951977479 37096014711462 52701395476772 -100652716968679
933144127690380 1186263653549744 2018075772015010 1570180257922951 -1594425767265 36994128374173 52686809625509 -100600425576837
938048651892334 1190789489753626 2018897106231647 1568728070540259 -1831247170652 36891820816410 52672085621165 -100547318405244
943025325701656 1195375108865072 2019725778901700 1567262454132282 -2070461769108 36789088083941 52657222343270 -100493381351797
948075570187508 1200021591129955 2020561915246118 1565783168644557 -2312116350670 36685926065611 52642218638074 -100438599996746
953200839878446 1204730040137011 2021405643253699 1564289968804795 -2556258945979 36582330486457 52627073317363 -100382959597776
958402623622345 1209501583364723 2022257093753493 1562782604012190 -2802938865419 36478296900524 52611785157234 -100326445085298
963682445467216 1214337372739799 2023116400489244 1561260818225981 -3052206737401 36373820683396 52596352896830 -100269041057996
969041865563202 1219238585207308 2023983700195939 1559724349853472 -3304114547820 36268897024413 52580775237031 -100210731778651
974482481086000 1224206423312501 2024859132678504 1558172931637695 -3558715680713 36163520918582 52565050839101 -100151501170310
980005927181907 1229242115794346 2025742840892714 1556606290544972 -3816064960149 36057687158152 52549178323290 -100091332812810
985613877934694 1234346918190754 2026634971028363 1555024147652609 -4076218693387 35951390323854 52533156267388 -100030209939753
991308047354455 1239522113455468 2027535672594766 1553426218037032 -4339234715324 35844624775807 52516983205232 -99968115435946
997090190388549 1244769012586552 2028445098508626 1551812210662661 -4605172434269 35737384644046 52500657625163 -99905031835385
1002962103954708 1250088955266358 2029363405184345 1550181828271892 -4874092879080 35629663818706 52484177968431 -99840941319854
1008925627996329 1255483310512858 2030290752626829 1548534767276554 -5146058747671 35521455939813 52467542627552 -99775825718194
1014982646559945 1260953477342134 2031227304526833 1546870717651290 -5421134456946 35412754386699 52450749944608 -99709666506321
1021135088894760 1266500885441823 2032173228358922 1545189362829307 -5699386194170 35303552267019 52433798209494 -99642444808085
1027384930574120 1272126995855227 2033128695482092 1543490379601025 -5980881969807 35193842405369 52416685658110 -99574141397049
1033734194638693 1277833301675759 2034093881243102 1541773438016178 -6265691671852 35083617331488 52399410470497 -99504736699283
1040184952761037 1283621328751343 2035068965082594 1540038201289986 -6553887121689 34972869268046 52381970768908 -99434210797278
1046739326431202 1289492636398303 2036054130644026 1538284325714068 -6845542131480 34861590118011 52364364615833 -99362543435091
1053399488162836 1295448818124219 2037049565885491 1536511460572822 -7140732563120 34749771451576 52346590011952 -99289714024840
1060167662719244 1301491502359148 2038055463194466 1534719248066070 -7439536388771 34637404492667 52328644894031 -99215701654659
1067046128358657 1307622353194511 2039072019505540 1532907323238833 -7742033752988 34524480105003 52310527132759 -99140485098278
1074037218097896 1313843071128884 2040099436421164 1531075313919171 -8048307036450 34410988777727 52292234530515 -99064042826340
1081143320993447 1320155393819785 2041137920335469 1529222840665098 -8358440921303 34296920610596 52273764819081 -98986353019630
1088366883438820 1326561096840493 2042187682561196 1527349516721670 -8672522458119 34182265298737 52255115657281 -98907393584366
1095710410476895 1333061994440769 2043248939459766 1525454947989439 -8990641134467 34067012116978 52236284628561 -98827142169735
1103176467125790 1339659940310262 2044321912574522 1523538733005525 -9312888945091 33951149903754 52217269238502 -98745576187842
1110767679716560 1346356828343199 2045406828767184 1521600462938712 -9639360463686 33834667044606 52198066912270 -98662672836281
1118486737240860 1353154593402868 2046503920357513 1519639721600010 -9970152916233 33717551455275 52178674991995 -98578409123521
1126336392706440 1360055212084168 2047613425266220 1517656085470290 -10305366255891 33599790564430 52159090734093 -98492761897316
1134319464498096 1367060703472387 2048735587161121 1515649123746670 -10645103239382 33481371296027 52139311306514 -98405707876379
1142438837741438 1374173129896148 2049870655606528 1513618398409474 -10989469504846 33362280051342 52119333785932 -98317223685533
1150697465666529 1381394597672266 2051018886215882 1511563464311685 -11338573651084 33242502690701 52099155154874 -98227285894589
1159098370968112 1388727257840023 2052180540807595 1509483869292953 -11692527318134 33122024514951 52078772298778 -98135871061209
1167644647158835 1396173306882176 2053355887564081 1507379154320342 -12051445269086 33000830246709 52058182002996 -98042955777991
1176339459911460 1403734987429695 2054545201193923 1505248853658133 -12415445473040 32878904011435 52037380949743 -97948516724071
1185186048385664 1411414588946998 2055748763097131 1503092495069111 -12784649189092 32756229318408 52016365714980 -97852530721475
1194187726534603 1419214448394161 2056966861533411 1500909600049950 -13159181051195 32632789041634 51995132765252 -97754974796520
1203347884385916 1427136950862210 2058199791793362 1498699684103368 -13539169153761 32508565400801 51973678454468 -97655826246534
1212669989291363 1435184530177339 2059447856372498 1496462257049936 -13924745137807 32383539942336 51951999020645 -97555062712152
1222157587138717 1443359669469475 2060711365147969 1494196823382473 -14316044277435 32257693520672 51930090582597 -97452662255472
1231814303518971 1451664901700258 2061990635557831 1491902882666162 -14713205566422 32131006279828 51907949136597 -97348603444320
1241643844841259 1460102810145076 2063285992782711 1489579929987557 -15116371804650 32003457635426 51885570553007 -97242865442885
1251649999387232 1468676028823369 2064597769929658 1487227456455821 -15525689684061 31875026257273 51862950572870 -97135428108938
1261836638295894 1477387242870922 2065926308217966 1484844949759589 -15941309873811 31745690052662 51840084804503 -97026272097858
1272207716469120 1486239188847404 2067271957166720 1482431894782939 -16363387104234 31615426150543 51816968720064 -96915378973647
1282767273387254 1495234654971846 2068635074783782 1479987774284002 -16792080249176 31484210886763 51793597652127 -96802731327071
1293519433823290 1504376481278214 2070016027755901 1477512069639784 -17227552406239 31352019790562 51769966790260 -96688312901057
1304468408443160 1513667559682640 2071415191639589 1475004261660763 -17669970974364 31218827572546 51746071177622 -96572108723371
1315618494278702 1523110833953220 2072832951052370 1472463831478796 -18119507728182 31084608114375 51721905707599 -96454105246611
1326974075058706 1532709299572667 2074269699863971 1469890261511821 -18576338888441 30949334460432 51697465120472 -96334290495423
1338539621382368 1542466003483388 2075725841386957 1467283036508676 -19040645187772 30812978811759 51672744000155 -96212654220804
1350319690718197 1552384043703825 2077201788566290 1464641644677259 -19512611930960 30675512522555 51647736771000 -96089188061255
1362318927210143 1562466568804159 2078697964167217 1461965578898960 -19992429048802 30536906099594 51622437694699 -95963885710446
1374542061271332 1572716777228649 2080214800960835 1459254338032077 -20480291144534 30397129204904 51596840867291 -95836743090948
1386993908944310 1583137916451080 2081752741906641 1456507428306505 -20976397531695 30256150662109 51570940216306 -95707758533461
1399679371005174 1593733281948914 2083312240331289 1453724364811614 -21480952262182 30113938466850 51544729498062 -95576932960820
1412603431787317 1604506215980873 2084893760102705 1450904673078668 -21994164143127 29970459801734 51518202295132 -95444270075920
1425771157698800 1615460106151734 2086497775798661 1448047890758537 -22516246741062 29825681056287 51491352014024 -95309776552548
1439187695405535 1626598383747228 2088124772868806 1445153569394766 -23047418371730 29679567852423 51464171883087 -95173462227911
1452858269650586 1637924521820943 2089775247789080 1442221276291217 -23587902073684 29532085075972 51436654950680 -95035340295490
1466788180677877 1649442033014191 2091449708207349 1439250596472617 -24137925563679 29383196914831 51408794083641 -94895427496648
1480982801226516 1661154467088805 2093148673079021 1436241134735272 -24697721171641 29232866904339 51380581966077 -94753744309218
1495447573059809 1673065408151894 2094872672791268 1433192517784105 -25267525752824 29081057980516 51352011098527 -94610315131100
1510188002990723 1685178471550595 2096622249274430 1430104396450876 -25847580574501 28927732541799 51323073797535 -94465168456692
1525209658363299 1697497300413940 2098397956099032 1426976447987101 -26438131174352 28772852519975 51293762195671 -94318337043781
1540518161947060 1710025561818063 2100200358556751 1423808378423687 -27039427187423 28616379460997 51264068242049 -94169858068313
1556119186199034 1722766942550084 2102030033723560 1420599924987746 -27651722138289 28458274616405 51233983703396 -94019773264318
1572018446845495 1735725144445259 2103887570503146 1417350858565355 -28275273194781 28298499046078 51203500165716 -93868129046060
1588221695732987 1748903879271232 2105773569648590 1414060986197331 -28910340879343 28137013733048 51172609036611 -93714976609384
1604734712895658 1762306863132660 2107688643760167 1410730153593278 -29557188733797 27973779711112 51141301548316 -93560372009117
1621563297783380 1775937810368954 2109633417256986 1407358247647347 -30216082932998 27808758205959 51109568761513 -93404376209314
1638713259592667 1789800426917586 2111608526320094 1403945198937358 -30887291842549 27641910790505 51077401569981 -93247055103142
1656190406639955 1803898403115218 2113614618804486 1400490984187121 -31571085515458 27473199555119 51044790706163 -93088479499217
1674000534714555 1818235405908997 2115652354117380 1396995628670112 -32267735122306 27302587293345 51011726747721 -92928725071336
1692149414346434 1832815070450609 2117722403059963 1393459208531053 -32977512309238 27130037703689 50978200125140 -92767872268713
1710642776922101 1847640991046291 2119825447629670 1389881853000516 -33700688477802 26955515607952 50944201130492 -92606006184068
1729486299580277 1862716711436844 2121962180779967 1386263746476439 -34437533980445 26778987186492 50909719927406 -92443216377290
1748685588817772 1878045714382948 2124133306134462 1382605130445500 -35188317225280 26600420230698 50874746562357 -92279596652758
1768246162735256 1893631410532704 2126339537652040 1378906305216618 -35953303683586 26419784412786 50839270977353 -92115244788975
1788173431852343 1909477126550376 2128581599239664 1375167631438587 -36732754793425 26237051572906 50803283024109 -91950262219693
1808472678421918 1925586092487910 2130860224309304 1371389531373976 -37526926752773 26052196023326 50766772479806 -91784753666443
1829149034174807 1941961428383846 2133176155275458 1367572489901996 -38336069195620 25865194869265 50729729064518 -91618826723070
1850207456428112 1958606130077942 2135530142989590 1363717055224152 -39160423744726 25676028345693 50692142460413 -91452591393739
1871652702493741 1975523054234117 2137922946107798 1359823839248088 -40000222435029 25484680169147 50654002332821 -91286159586687
1893489302328154 1992714902569269 2140355330387987 1355893517627216 -40855686002179 25291137903319 50615298353238 -91119644566929
1915721529370212 2010184205291221 2142828067912798 1351926829436430 -41727022031301 25095393336826 50576020224393 -90953160372024
1938353369521505 2027933303755460 2145341936234596 1347924576467494 -42614422961953 24897442871243 50536157707426 -90786821195891
1961388488232784 2045964332357509 2147897717438866 1343887622131486 -43518063946220 24697287917073 50495700651272 -90620740746553
1984830195671322 2064279199685818 2150496197122435 1339816889959986 -44438100558185 24494935294946 50454639024325 -90455031584487
2008681409957452 2082879568968802 2153138163283122 1335713361701417 -45374666354513 24290397638925 50412962948427 -90289804448976
2032944618474228 2101766837859324 2155824405117541 1331578075014076 -46327870287598 24083693798337 50370662735244 -90125167580466
2057621837272498 2120942117610318 2158555711724065 1327412120762719 -47297793974802 23874849234162 50327728925051 -89961226047412
2082714568614592 2140406211706404 2161332870708204 1323216639931152 -48284488829588 23663896405528 50284152327953 -89798081086391
2108223756723722 2160159594028294 2164156666688026 1318992820168862 -49287973062929 23450875141490 50239924067527 -89635829464410
2134149741832922 2180202386639298 2167027879697629 1314741891995263 -50308228566270 23235832992843 50195035626861 -89474562872256
2160492212657212 2200534337296349 2169947283487202 1310465124690471 -51345197690435 23018825558380 50149478896938 -89314367357497
2187250157445444 2221154796801527 2172915643718699 1306163821906538 -52398779938287 22799916779676 50103246227282 -89155322805270
2214421813804186 2242062696323861 2175933716056835 1301839317037622 -53468828592566 22579179198258 50056330478749 -88997502474320
2242004617524640 2263256524835170 2179002244155797 1297492968391549 -54555147304189 22356694168804 50008725078309 -88840972594943
2269995150684950 2284734306817562 2182121957542856 1293126154208531 -55657486670246 22132552021996 49960424075640 -88685792034454
2298389089343978 2306493580413806 2185293569400934 1288740267575286 -56775540835049 21906852170585 49911422201295 -88532012034653
2327181151188208 2328531376204764 2188517774253141 1284336711284518 -57908944151698 21679703152462 49861714926164 -88379676024521
2356365043540530 2350844196810316 2191795245553335 1279916892690440 -59057267945720 21451222604706 49811298521933 -88228819510018
2385933412187380 2373427997521218 2195126633187853 1275482218610904 -60220017426269 21221537163045 49760170122143 -88079470041507
2415877791528510 2396278168178962 2198512560894772 1271034090325614 -61396628794119 20990782281672 49708327783460 -87931647257937
2446188556600426 2419389516528568 2201953623608272 1266573898717946 -62586466599031 20759101969083 49655770546674 -87785363005585
2476854877569349 2442756253274989 2205450384737033 1262103019605100 -63788821402021 20526648436413 49602498496921 -87640621527898
2507864677331228 2466371979077143 2209003373386888 1257622809297749 -65002907800356 20293581655744 49548512822566 -87497419721833
2539204592893513 2490229673714220 2212613081539388 1253134600426138 -66227862874754 20060068826979 49493815872138 -87355747455043
2570859941244890 2514321687656479 2216279961199312 1248639698064829 -67462745119008 19826283753064 49438411208662 -87215587937441
2602814690443410 2538639736267098 2220004421525542 1244139376183054 -68706533912084 19592406124730 49382303660704 -87076918139958
2635051436668968 2563174896852416 2223786825961137 1239634874442222 -69958129591421 19358620717266 49325499369403 -86939709252831
2667551387991599 2587917608765102 2227627489379706 1235127395356416 -71216354183692 19125116503346 49268005830728 -86803927175468
2700294355600888 2612857676748106 2231526675266503 1230618101826105 -72479952845467 18892085687337 49209831932197 -86669533029785
2733258753222889 2637984277686872 2235484592953773 1226108115049712 -73747596061071 18659722668044 49150987983270 -86536483689026
2766421605417924 2663285970912988 2239501394930949 1221598512812361 -75017882638339 18428222938184 49091485738614 -86404732314271
2799758565404682 2688750712174664 2243577174251162 1217090328146098 -76289343534965 18197781930252 49031338413479 -86274228891244
2833243942992293 2714365871358010 2247711962056233 1212584548351310 -77560446538697 17968593819625 48970560690408 -86144920760537
2866850743122328 2740118254008618 2251905725242807 1208082114364946 -78829601813880 17740850296824 48909168716566 -86016753134985
2900550715426648 2765994126665674 2256158364292540 1203583920457598 -80095168314806 17514739321709 48847180091001 -85889669598632
2934314415095429 2791979245981188 2260469711289241 1199090814238494 -81355461053230 17290443873105 48784613841220 -85763612582465
2968111275223008 2818058891555528 2264839528145576 1194603596945073 -82608759193378 17068140707780 48721490388535 -85638523812914
3001909690659049 2844217902377900 2269267505061341 1190123023992027 -83853314933097 16847999142961 48657831501742 -85514344729870
3035677113240450 2870440716717286 2273753259234414 1185649805753438 -85087363114748 16630179876549 48593660238762 -85391016871795
3069380158117863 2896711415266554 2278296333844217 1181184608551024 -86309131494308 16414833858943 48529000876044 -85268482226237
3102984720722340 2923013767300460 2282896197325986 1176728055821294 -87516851582313 16202101229935 48463878825618 -85146683544779
3136456103745566 2949331279568150 2287552242952220 1172280729434774 -88708769956106 15992110333384 48398320539857 -85025564622116
3169759153334961 2975647247603004 2292263788735489 1167843171141148 -89883159929702 15784976821498 48332353404156 -84905070539521
3202858403536364 3001944809098215 2297030077664220 1163415884115240 -91038333455860 15580802859436 48266005617881 -84785147873519
3235718227855978 3028206998965878 2301850278280364 1158999334580128 -92172653125022 15379676439665 48199306064143 -84665744870998
3268302996663804 3054416805671412 2306723485604740 1154593953485261 -93284544117960 15181670814094 48132284169076 -84546811592368
3300577239026822 3080557228414183 2311648722412666 1150200138219214 -94372505963600 14986844050491 48064969751508 -84428300024676
3332505807445432 3106611334709946 2316624940859106 1145818254338602 -95435123950784 14795238718046 47997392864050 -84310164166794
3364054043874646 3132562317921390 2321651024449014 1141448637296599 -96471080042901 14606881705306 47929583626784 -84192360088966
3395187945345009 3158393554279944 2326725790345086 1137091594156482 -97479163147479 14421784171969 47861572054905 -84074845969074
3425874327459857 3184088658945262 2331847992001552 1132747405277550 -98458278598949 14239941634356 47793387881745 -83957582108036
3456080984036840 3209631540658356 2337016322109191 1128416325962651 -99407456721963 14061334182660 47725060378774 -83840530926723
3485776841183672 3235006454560124 2342229415833451 1124098588058352 -100325860354556 13885926826491 47656618174225 -83723656946742
3514932104151100 3260198052768730 2347485854324384 1119794401500465 -101212791224994 13713669963629 47588089072056 -83606926757330
3543518395389270 3285191432336510 2352784168474273 1115503955799219 -102067695093000 13544499965486 47519499873021 -83490308970501
3571508882345760 3309972180239370 2358122842896204 1111227421459807 -102890165584795 13378339871405 47450876199606 -83373774166450
3598878393682094 3334526415088290 2363500320094657 1106964951335303 -103679946671666 13215100182733 47382242326584 -83257294831072
3625603522747708 3358840825292986 2368915004797314 1102716681910121 -104436933763042 13054679746549 47313621018881 -83140845287275
3651662717332407 3382902703451064 2374365268415898 1098482734513180 -105161173406821 12896966718035 47245033378394 -83024401621636
3677036354916294 3406699976781554 2379849453602864 1094263216460804 -105852861611506 12741839589777 47176498701263 -82907941607767
3701706802845390 3430221233468414 2385365878870270 1090058222130126 -106512340825888 12589168275727 47108034347009 -82791444627582
3725658463076995 3453455744826838 2390912843237089 1085867833964395 -107140095632321 12438815237265 47039655620771 -82674891591537
3748877801356523 3476393483252052 2396488630871592 1081692123412044 -107736747228320 12290636638588 46971375669730 -82558264858742
3771353360902178 3499025135955874 2402091515696326 1077531151801814 -108303046788160 12144483518760 46903205394606 -82441548157704
3793075760881108 3521342114540124 2407719765924374 1073384971156511 -108839867810791 12000202967912 46835153376928 -82324726508368
3814037680156207 3543336560497094 2413371648497240 1069253624948198 -109348197572597 11857639295543 46767225822576 -82207786145942
3834233826962992 3565001346765282 2419045433396650 1065137148797757 -109829127813073 11716635179365 46699426521882 -82090714446969
3853660895337676 3586330075503036 2424739397804752 1061035571121878 -110283844788240 11577032783898 46631756826371 -81973499857944
3872317509258244 3607317072273014 2430451830089751 1056948913730528 -110713618830605 11438674838807 46564215642034 -81856131826731
3890204155578106 3627957376856530 2436181033596590 1052877192377956 -111119793555678 11301405667946 46496799438817 -81738600736956
3907323106925578 3648246730938390 2441925330225160 1048820417270257 -111503774853682 11165072161092 46429502275836 -81620897845482
3923678335811508 3668181562919978 2447683063781354 1044778593532431 -111867019801215 11029524681434 46362315841676 -81503015223032
3939275421231951 3687758970130892 2453452603089221 1040751721637757 -112211025621612 10894617903049 46295229508945 -81384945697963
3954121449073627 3706976698717716 2459232344855339 1036739797802241 -112537318814745 10760211573721 46228230402177 -81266682803185
3968224907628170 3725833121492547 2465020716279383 1032742814346706 -112847444567414 10626171199636 46161303478019 -81148220726155
3981595579498664 3744327214024082 2470816177407556 1028760760029008 -113142956544595 10492368649626 46094431616571 -81029554261884
3994244431140611 3762458529250602 2476617223228164 1024793620348696 -113425407149906 10358682677691 46027595722687 -80910678768860
4006183501221686 3780227170887614 2482422385511000 1020841377826303 -113696338331196 10224999363623 45960774835975 -80791590127768
4017425788912806 3797633765893368 2488230234394451 1016904012259311 -113957272994273 10091212472468 45893946248224 -80672284702906
4027985143139910 3814679436243620 2494039379726222 1012981500956701 -114209707074958 9957223734495 45827085626980 -80552759306156
4037876153733808 3831365770253060 2499848472165364 1009073818953854 -114455102306980 9822943048098 45760167143982 -80433011163391
4047114045317294 3847694793665338 2505656204054853 1005180939209452 -114694879711071 9688288608774 45693163607238 -80313037883178
4055714574666594 3863668940716906 2511461310075244 1001302832785887 -114930413819074 9553186967934 45626046595502 -80192837427657
4063693932180668 3879291025362316 2517262567691052 997439469014601 -115163027636231 9417573025766 45558786594030 -80072408085461
4071068647988674 3894564212830588 2523058797402314 993590815647616 -115393988335003 9281389962798 45491353130517 -79951748446544
4077855503125066 3909491991664108 2528848862814468 989756838996475 -115624503665150 9144589115100 45423714910201 -79830857378813
4084071446104716 3924078146373334 2534631670540076 985937504059646 -115855719057106 9007129798257 45355839949205 -79709734006425
4089733515138559 3938326730822970 2540406169946173 982132774639418 -116088715389250 8868979085402 45287695705276 -79588377689653
4094858766144458 3952242042448046 2546171352761096 978342613449178 -116324507384252 8730111544592 45219249205154 -79466788006209
4099464206629108 3965828597381980 2551926252554544 974566982211918 -116564042595403 8590508940822 45150467167906 -79344964733908
4103566735445458 3979091106563165 2557669944104377 970805841750719 -116808200940570 8450159907846 45081316123652 -79222907834611
4107183088366414 3992034452872116 2563401542663351 967059152071922 -117057794739143 8309059594843 45011762527187 -79100617439309
4110329789359967 4004663669337766 2569120203138478 963326872441611 -117313569205970 8167209292756 44941772866089 -78978093834314
4113023107402930 4016983918439150 2574825119195206 959608961455981 -117576203355696 8024616044889 44871313763014 -78855337448432
4115279018630286 4029000472517545 2580515522297988 955905377106134 -117846311271091 7881292246110 44800352071901 -78732348841076
4117113173584274 4040718695304076 2586190680698142 952216076837754 -118124443689762 7737255234664 44728854967948 -78609128691231
4118540869301334 4052144024558870 2591849898379239 948541017606130 -118411089864934 7592526880348 44656790031234 -78485677787218
4119577025955548 4063281955810026 2597492513969482 944880155926895 -118706679657809 7447133172431 44584125323956 -78361997017190
4120236167763548 4074138027173883 2603117899629876 941233447922857 -119011585821106 7301103810411 44510829461290 -78238087360301
4120532407847554 4084717805232253 2608725459926180 937600849367251 -119326126435852 7154471800376 44436871675957 -78113949878512
4120479436749674 4095026871937498 2614314630691966 933982315723700 -119650567466069 7007273059385 44362221876575 -77989585708966
4120090514291128 4105070812512268 2619884877889352 930377802183175 -119985125398786 6859546030023 44286850699971 -77864996056904
4119378464474284 4114855204307576 2625435696473323 926787263698178 -120329969939630 6711331306951 44210729557623 -77740182189073
4118355673132558 4124385606580414 2630966609264844 923210655014400 -120685226737098 6562671276997 44133830676440 -77615145427590
4117034088042964 4133667551150272 2636477165837394 919647930700038 -121050980111450 6413609774067 44056127134107 -77489887144228
4115425221227823 4142706533892731 2641966941420895 916099045172974 -121427275766898 6264191749911 43977592889256 -77364408755088
4113540153185432 4151508007027592 2647435535826488 912563952725975 -121814123468482 6114462961527 43898202806711 -77238711715639
4111389538804022 4160077372158702 2652882572395062 909042607550082 -122211499667520 5964469675788 43817932678082 -77112797516081
4108983614728569 4168419974022842 2658307696971974 905534963756319 -122619350061948 5814258391674 43736759237997 -76986667677021
4106332207965804 4176541094905458 2663710576909932 902040975395861 -123037592080137 5663875580321 43654660176224 -76860323745432
4103444745528788 4184445949681812 2669090900101622 898560596478778 -123466117278809 5513367442929 43571614146002 -76733767290875
4100330264938312 4192139681443101 2674448374043302 895093780991461 -123904793647650 5362779686435 43487600768820 -76606999901962
4096997425414138 4199627357668288 2679782724930191 891640482912836 -124353467814924 5212157316753 43402600635938 -76480023183049
4093454519604416 4206913966903716 2685093696784286 888200656229448 -124811967149986 5061544449234 43316595306920 -76352838751134
4089709485716360 4214004415914052 2690381050614870 884774254949511 -125280101759993 4910984135948 43229567305410 -76225448232948
4085769919925492 4220903527269612 2695644563611804 881361233115996 -125757666379372 4760518209294 43141500112441 -76097853262226
4081643088954108 4227616037336785 2700884028371481 877961544818820 -126244442151688 4610187141379 43052378157473 -75970055477145
4077335942722369 4234146594639816 2706099252155118 874575144206218 -126740198304522 4460029918561 42962186807415 -75842056517915
4072855126987190 4240499758563964 2711290056178943 871201985495344 -127244693718757 4310083930501 42870912353849 -75713858024514
4068206995895206 4246679998371618 2716456274935678 867842022982157 -127757678394392 4160384873057 42778541998635 -75585461634555
4063397624386218 4252691692504638 2721597755546631 864495211050660 -128278894815558 4010966664306 42685063838117 -75456868981274
4058432820392942 4258539128147758 2726714357143600 861161504181513 -128808079217872 3861861372990 42590466846098 -75328081691638
4053318136791394 4264226501029494 2731805950279753 857840856960084 -129344962761666 3713099158653 42494740855753 -75199101384559
4048058883064090 4269757915438470 2736872416368552 854533224083973 -129889272614879 3564708222763 42397876540638 -75069929669201
4042660136645198 4275137384434576 2741913647149778 851238560370035 -130440732949638 3416714770089 42299865394941 -74940568143386
4037126753923140 4280368830235775 2746929544181676 847956820760959 -130999065856682 3269142979644 42200699713110 -74811018392084
4031463380881790 4285456084762702 2751920018358206 844687960331412 -131563992181874 3122014984483 42100372568977 -74681281985987
4025674463366377 4290402890324518 2756884989450406 841431934293791 -132135232289069 2975350859699 41998877794499 -74551360480148
4019764256964679 4295212900430660 2761824385670826 838188698003605 -132712506753616 2829168617957 41896209958211 -74421255412702
4013736836497949 4299889680714321 2766738143260070 834958206964520 -133295536990689 2683484211938 41792364343490 -74290968303643
4007596105119374 4304436709954563 2771626206094390 831740416833072 -133884045822608 2538311543079 41687336926711 -74160500653672
4001345803020802 4308857381184996 2776488525313414 828535283423102 -134477757989156 2393662476043 41581124355379 -74029853943086
3994989515750980 4313155002877932 2781325058967002 825342762709894 -135076400604820 2249546858352 41473723926297 -73899029630740
3988530682150606 4317332800193818 2786135771680325 822162810834069 -135679703566700 2105972544662 41365133563838 -73768029153044
3981972601911354 4321393916286598 2790920634336244 818995384105231 -136287399916716 1962945425177 41255351798370 -73636853923011
3975318442767410 4325341413656458 2795679623774116 815840439005395 -136899226161544 1820469457745 41144377744886 -73505505329354
3968571247329299 4329178275542134 2800412722504184 812697932192202 -137514922553569 1678546703166 41032211081889 -73373984735613
3961733939570732 4332907407345644 2805119918436722 809567820501939 -138134233335957 1537177363324 40918852030547 -73242293479335
3954809330979866 4336531638082956 2809801204625172 806450060952381 -138756906954780 1396359821730 40804301334175 -73110432871273
3947800126387010 4340053721854698 2814456579022496 803344610745462 -139382696240960 1256090686129 40688560238057 -72978404194634
3940708929481068 4343476339331538 2819086044250052 800251427269787 -140011358564614 1116364832817 40571630469632 -72846208704350
3933538248027354 4346802099249396 2823689607378292 797170468103000 -140642655964231 977175452372 40453514219075 -72713847626383
3926290498799414 4350033539910114 2828267279718638 794101691014014 -141276355252940 838514096490 40334214120269 -72581322157050
3918968012237556 4353173130683612 2832819076625914 791045053965111 -141912228103980 700370725668 40213733232202 -72448633462391
3911573036846682 4356223273508019 2837345017310736 788000515113924 -142550051117319 562733757489 40092075020787 -72315782677538
3904107743345810 4359186304384560 2841845124661322 784968032815314 -143189605869239 425590115277 39969243341112 -72182770906134
3896574228581516 4362064494864373 2846319425074166 781947565623132 -143830678946564 288925276918 39845242420132 -72049599219748
3888974519217159 4364860053524707 2850767948293102 778939072291890 -144473061967071 152723323666 39720076839805 -71916268657331
3881310575209496 4367575127432270 2855190727256258 775942511778349 -145116551587505 16966988749 39593751520666 -71782780224679
3873584293083904 4370211803591712 2859587797950473 772957843243011 -145760949500507 -118362294358 39466271705852 -71649134893922
3865797509019044 4372772110377498 2863959199272748 769985026051538 -146406062421653 -253284344155 39337642945559 -71515333603024
3857952001751422 4375258018947648 2868304972898325 767024019776102 -147051702067698 -387820183929 39207871081952 -71381377255302
3850049495309872 4377671444637990 2872625163155031 764074784196659 -147697685127017 -521991995298 39076962234494 -71247266718962
3842091661589574 4380014248335781 2876919816903528 761137279302166 -148343833223181 -655823072555 38944922785726 -71113002826648
3834080122774804 4382288237831709 2881188983423130 758211465291734 -148989972872459 -789337777910 38811759367453 -70978586375006
3826016453619186 4384495169149440 2885432714302893 755297302575732 -149635935436037 -922561497711 38677478847363 -70844018124257
3817902183591790 4386636747852000 2889651063337656 752394751776833 -150281557067615 -1055520599691 38542088316052 -70709298797786
3809738798897053 4388714630324432 2893844086428782 749503773731015 -150926678657009 -1188242391305 38405595074457 -70574429081745
3801527744376016 4390730425032256 2898011841489327 746624329488518 -151571145770314 -1320755079209 38268006621688 -70439409624661
3793270425296078 4392685693755368 2902154388353386 743756380314759 -152214808587131 -1453087729898 38129330643246 -70304241037059
3784968209036012 4394581952797130 2906271788689410 740899887691204 -152857521835318 -1585270231557 37989574999626 -70168923891092
3776622426672644 4396420674168443 2910364105917246 738054813316213 -153499144723665 -1717333257131 37848747715291 -70033458720186
3768234374475260 4398203286746719 2914431405128732 735221119105840 -154139540872859 -1849308228636 37706856968016 -69897846018688
3759805315313437 4399931177409688 2918473753011628 732398767194611 -154778578245070 -1981227282729 37563911078581 -69762086241523
3751336479983689 4401605692144086 2922491217776722 729587719936268 -155416129072448 -2113123237529 37419918500816 -69626179803868
3742829068459982 4403228137129272 2926483869087938 726787939904482 -156052069784792 -2245029560707 37274887811986 -69490127080821
3734284251072906 4404799779795925 2930451777995296 723999389893552 -156686280936613 -2376980338829 37128827703503 -69353928407089
3725703169621985 4406321849859969 2934395016870560 721222032919068 -157318647133819 -2509010247949 36981746971963 -69217584076673
3717086938425334 4407795540331936 2938313659345452 718455832218557 -157949056960173 -2641154525455 36833654510491 -69081094342574
3708436645310635 4409222008502012 2942207780252300 715700751252109 -158577402903713 -2773448943129 36684559300401 -68944459416490
3699753352551144 4410602376901032 2946077455566987 712956753702982 -159203581283251 -2905929781431 36534470403141 -68807679468530
3691038097750214 4411937734237717 2949922762354100 710223803478190 -159827492175096 -3038633804979 36383396952534 -68670754626934
3682291894677618 4413229136312477 2953743778714162 707501864709075 -160449039340093 -3171598239195 36231348147296 -68533684977792
3673515734060710 4414477606908119 2957540583732846 704790901751859 -161068130151080 -3304860748120 36078333243830 -68396470564778
3664710584333325 4415684138657806 2961313257432088 702090879188184 -161684675520845 -3438459413346 35924361549278 -68259111388883
3655877392345093 4416849693890650 2965061880722994 699401761825643 -162298589830649 -3572432714062 35769442414839 -68121607408160
3647017084033678 4417975205455309 2968786535360461 696723514698288 -162909790859383 -3706819508182 35613585229328 -67983958537466
3638130565062316 4419061577521993 2972487303899445 694056103067134 -163518199713404 -3841659014518 35456799412985 -67846164648222
3629218721424832 4420109686363266 2976164269652783 691399492420649 -164123740757100 -3976990795992 35299094411514 -67708225568163
3620282420020224 4421120381114054 2979817516650514 688753648475232 -164726341544218 -4112854743835 35140479690352 -67570141081107
3611322509198722 4422094484511288 2983447129600621 686118537175686 -165325932749985 -4249291062768 34980964729163 -67431910926725
3602339819281126 4423032793613557 2987053193851146 683494124695674 -165922448104051 -4386340257109 34820559016540 -67293534800309
3593335163053116 4423936080501238 2990635795353605 680880377438169 -166515824324277 -4524043117811 34659272044924 -67155012352559
3584309336236107 4424805092957473 2994195020627652 678277262035902 -167106001051374 -4662440710370 34497113305716 -67016343189360
3575263117936111 4425640555130452 2997730956726950 675684745351795 -167692920784423 -4801574363596 34334092284600 -66877526871581
3566197271071984 4426443168177384 3001243691206182 673102794479384 -168276528817264 -4941485659203 34170218457037 -66738562914860
3557112542784348 4427213610890596 3004733312089174 670531376743245 -168856773175788 -5082216422205 34005501283960 -66599450789412
3548009664826374 4427952540306166 3008199907838064 667970459699404 -169433604556109 -5223808712073 33839950207643 -66460189919832
3538889353937566 4428660592295482 3011643567323504 665420011135744 -170006976263644 -5366304814640 33673574647739 -66320779684903
3529752312201562 4429338382140163 3015064379795823 662879999072408 -170576844153074 -5509747234716 33506383997493 -66181219417417
3520599227388960 4429986505090722 3018462434857144 660350391762189 -171143166569222 -5654178689388 33338387620115 -66041508403994
3511430773286059 4430605536909368 3021837822434398 657831157690924 -171705904288803 -5799642101984 33169594845313 -65901645884906
3502247610010370 4431196034397346 3025190632753205 655322265577874 -172265020463077 -5946180596665 33000014965976 -65761631053916
3493050384313706 4431758535907207 3028520956312610 652823684376102 -172820480561391 -6093837493631 32829657235010 -65621463058108
3483839729873576 4432293561840361 3031828883860608 650335383272846 -173372252315592 -6242656304903 32658530862314 -65481140997738
3474616267573580 4432801615130320 3035114506370469 647857331689887 -173920305665321 -6392680730665 32486645011903 -65340663926077
3465380605773463 4433283181711982 3038377915017796 645389499283909 -174464612704184 -6543954656147 32314008799153 -65200030849269
3456133340569420 4433738730977310 3041619201158323 642931855946857 -175005147626770 -6696522149001 32140631288192 -65059240726191
3446875056045223 4434168716217782 3044838456306416 640484371806290 -175541886676543 -6850427457187 31966521489410 -64918292468320
3437606324514690 4434573575053942 3048035772114242 638047017225726 -176074808094571 -7005715007307 31791688357088 -64777184939608
3428327706755997 4434953729852404 3051211240351600 635619762804983 -176603892069100 -7162429403390 31616140787158 -64635916956357
3419039752238295 4435309588130628 3054364952886390 633202579380522 -177129120685966 -7320615426102 31439887615068 -64494487287108
3409742999341042 4435641542949828 3057497001665689 630795438025770 -177650477879827 -7480318032354 31262937613764 -64352894652534
3400437975566473 4435949973296289 3060607478697420 628398310051454 -178167949386219 -7641582355298 31085299491776 -64211137725334
3391125197745570 4436235244451446 3063696476032608 626011167005916 -178681522694423 -7804453704686 30906981891415 -64069215130146
3381805172237892 4436497708351006 3066764085748179 623633980675437 -179191187001128 -7968977567571 30727993387065 -63927125443454
3372478395125577 4436737703933430 3069810399930306 621266723084541 -179696933164901 -8135199609341 30548342483577 -63784867193509
3363145352401835 4436955557478056 3072835510658282 618909366496303 -180198753661434 -8303165675067 30368037614753 -63642438860261
3353806520154212 4437151582933153 3075839509988892 616561883412648 -180696642539581 -8472921791132 30187087141932 -63499838875286
3344462364742896 4437326082234190 3078822489941286 614224246574648 -181190595378156 -8644514167158 30005499352654 -63357065621737
3335113342974304 4437479345612590 3081784542482328 611896428962805 -181680609243509 -8817989198177 29823282459413 -63214117434287
3325759902270200 4437611651895234 3084725759512402 609578403797337 -182166682647848 -8993393467066 29640444598498 -63070992599094
3316402480832540 4437723268794970 3087646232851680 607270144538453 -182648815508322 -9170773747202 29456993828907 -62927689353763
3307041507804276 4437814453192401 3090546054226820 604971624886621 -183127009106836 -9350177005352 29272938131345 -62784205887326
3297677403426278 4437885451409168 3093425315258087 602682818782831 -183601266050611 -9531650404756 29088285407291 -62640540340222
3288310579190582 4437936499472992 3096284107446900 600403700408852 -184071590233469 -9715241308413 28903043478143 -62496690804293
3278941437990110 4437967823374710 3099122522163762 598134244187479 -184537986797840 -9900997282547 28717220084430 -62352655322787
3269570374265030 4437979639317506 3101940650636599 595874424782776 -185000462097484 -10088966100241 28530822885091 -62208431890367
3260197774145888 4437972153958606 3104738583939460 593624217100308 -185459023660924 -10279195745232 28343859456821 -62064018453136
3250824015593676 4437945564643602 3107516412981604 591383596287369 -185913680155578 -10471734415856 28156337293481 -61919412908665
3241449468536932 4437900059633665 3110274228496931 589152537733196 -186364441352586 -10666630529126 27968263805561 -61774613106038
3232074495006012 4437835818325806 3113012121033775 586931017069184 -186811318092329 -10863932724939 27779646319716 -61629616845903
3222699449264643 4437753011466429 3115730180945025 584719010169080 -187254322250626 -11063689870408 27590492078344 -61484421880534
3213324677938858 4437651801358334 3118428498378586 582516493149180 -187693466705612 -11265951064291 27400808239225 -61339025913906
3203950520143418 4437532342061387 3121107163268154 580323442368506 -188128765305284 -11470765641530 27210601875213 -61193426601780
3194577307605798 4437394779587016 3123766265324317 578139834428986 -188560232835711 -11678183177877 27019879973980 -61047621551800
3185205364787860 4437239252086738 3126405894025942 575965646175607 -188987884989900 -11888253494607 26828649437801 -60901608323598
3175835009005238 4437065890034871 3129026138611876 573800854696574 -189411738337320 -12101026663303 26636917083392 -60755384428921
3166466550544570 4436874816405612 3131627088072929 571645437323450 -189831810294069 -12316553010714 26444689641795 -60608947331759
3157100292778606 4436666146844636 3134208831144138 569499371631285 -190248119093680 -12534883123670 26251973758299 -60462294448493
3147736532279282 4436439989835386 3136771456297308 567362635438733 -190660683758566 -12756067854057 26058775992410 -60315423148049
3138375558928814 4436196446860204 3139315051733817 565235206808165 -191069524072098 -12980158323835 25865102817854 -60168330752080
3129017656028870 4435935612556458 3141839705377683 563117064045756 -191474660551294 -13207205930101 25670960622625 -60021014535140
3119663100407887 4435657574867808 3144345504868886 561008185701575 -191876114420146 -13437262350192 25476355709064 -59873471724893
3110312162526566 4435362415190748 3146832537556932 558908550569645 -192273907583546 -13670379546809 25281294293978 -59725699502318
3100965106581616 4435050208516588 3149300890494667 556818137688007 -192668062601830 -13906609773175 25085782508790 -59577695001948
3091622190607771 4434721023568974 3151750650432309 554736926338754 -193058602665920 -14146005578210 24889826399718 -59429455312101
3082283666578150 4434374922937112 3154181903811726 552664896048065 -193445551573070 -14388619811721 24693431927996 -59280977475151
3072949780502972 4434011963204792 3156594736760924 550602026586211 -193828933703203 -14634505629600 24496604970113 -59132258487792
3063620772526680 4433632195075371 3158989235088758 548548297967555 -194208773995840 -14883716499036 24299351318081 -58983295301333
3054296877023521 4433235663492794 3161365484279852 546503690450532 -194585097927609 -15136306203717 24101676679742 -58834084822003
3044978322691588 4432822407758810 3163723569489722 544468184537615 -194957931490345 -15392328849041 23903586679084 -58684623911275
3035665332645379 4432392461646464 3166063575540105 542441760975262 -195327301169752 -15651838867312 23705086856595 -58534909386205
3026358124506897 4431945853509992 3168385586914474 540424400753847 -195693233924648 -15914891022931 23506182669629 -58384938019787
3017056910495318 4431482606391234 3170689687753757 538416085107572 -196055757166772 -16181540417570 23306879492805 -58234706541332
3007761897515253 4431002738122634 3172975961852224 536416795514363 -196414898741157 -16451842495337 23107182618419 -58084211636855
2998473287243628 4430506261426976 3175244492653569 534426513695746 -196770686907057 -16725853047904 22907097256879 -57933449949493
2989191276215222 4429993184013908 3177495363247158 532445221616700 -197123150319441 -17003628219635 22706628537155 -57782418079928
2979916055906852 4429463508673388 3179728656364454 530472901485501 -197472318011021 -17285224512664 22505781507255 -57631112586839
2970647812820270 4428917233366112 3181944454375602 528509535753530 -197818219374849 -17570698791964 22304561134706 -57479529987370
2961386728563752 4428354351311034 3184142839286186 526555107115074 -198160884147438 -17860108290371 22102972307061 -57327666757615
2952132979932418 4427774851070058 3186323892734132 524609598507096 -198500342392438 -18153510613582 21901019832415 -57175519333131
2942886738987312 4427178716629992 3188487695986772 522672993108989 -198836624484847 -18450963745108 21698708439935 -57023084109460
2933648173133224 4426565927481828 3190634329938061 520745274342306 -199169761095747 -18752526051203 21496042780404 -56870357442681
2924417445195310 4425936458697462 3192763875105926 518826425870460 -199499783177584 -19058256285733 21293027426778 -56717335649981
2915194713494496 4425290281003883 3194876411629771 516916431598413 -199826721949968 -19368213595018 21089666874748 -56564015010244
2905980131921698 4424627360854960 3196972019268115 515015275672328 -200150608886001 -19682457522623 20885965543320 -56410391764664
2896773850010855 4423947660500856 3199050777396360 513122942479204 -200471475699127 -20001048014100 20681927775399 -56256462117382
2887576013010812 4423251138055158 3201112765004695 511239416646482 -200789354330499 -20324045421689 20477557838381 -56102222236141
2878386761956036 4422537747559803 3203158060696123 509364683041626 -201104276936868 -20651510508962 20272859924757 -55947668252969
2869206233736204 4421807439047834 3205186742684616 507498726771675 -201416275878983 -20983504455417 20067838152719 -55792796264879
2860034561164652 4421060158604089 3207198888793383 505641533182771 -201725383710504 -21320088861028 19862496566771 -55637602334597
2850871873045708 4420295848423854 3209194576453264 503793087859657 -202031633167424 -21661325750728 19656839138352 -55482082491312
2841718294240918 4419514446869564 3211173882701230 501953376625146 -202335057158005 -22007277578847 19450869766458 -55326232731447
2832573945734170 4418715888525593 3213136884178990 500122385539559 -202635688753205 -22358007233488 19244592278266 -55170049019462
2823438944695722 4417900104251204 3215083657131722 498300100900139 -202933561177632 -22713578040852 19038010429766 -55013527288670
2814313404545151 4417067021231708 3217014277406886 496486509240428 -203228707800973 -23074053769499 18831127906391 -54856663442089
2805197435013227 4416216563027887 3218928820453153 494681597329618 -203521162129948 -23439498634554 18623948323653 -54699453353309
2796091142202716 4415348649623734 3220827361319425 492885352171863 -203810957800746 -23809977301855 18416475227774 -54541892867391
2786994628648122 4414463197472561 3222709974653956 491097761005568 -204098128571968 -24185554892034 18208712096321 -54383977801790
2777907993374372 4413560119541522 3224576734703556 489318811302638 -204382708318058 -24566296984548 18000662338840 -54225703947299
2768831331954462 4412639325354606 3226427715312896 487548490767694 -204664731023237 -24952269621646 17792329297490 -54067067069022
2759764736566042 4411700721034136 3228262989923889 485786787337260 -204944230775924 -25343539312265 17583716247671 -53908062907376
2750708296046980 4410744209340828 3230082631575162 484033689178908 -205221241763652 -25740173035884 17374826398652 -53748687179111
2741662095949885 4409769689712449 3231886712901607 482289184690373 -205495798268477 -26142238246300 17165662894201 -53588935578363
2732626218595606 4408777058301122 3233675306134008 480553262498627 -205767934662872 -26549802875351 16956228813200 -53428803777729
2723600743125700 4407766208009302 3235448483098752 478825911458922 -206037685406116 -26962935336581 16746527170268 -53268287429370
2714585745553894 4406737028524500 3237206315217606 477107120653791 -206305085041168 -27381704528836 16536560916369 -53107382166140
2705581298816516 4405689406352740 3238948873507566 475396879392013 -206570168192035 -27806179839807 16326332939425 -52946083602738
2696587472821922 4404623224850844 3240676228580784 473695177207539 -206832969561616 -28236431149512 16115846064908 -52784387336894
2687604334498922 4403538364257530 3242388450644549 472002003858382 -207093523930046 -28672528833718 15905103056445 -52622288950571
2678631947844184 4402434701723406 3244085609501340 470317349325460 -207351866153521 -29114543767307 15694106616399 -52459784011199
2669670373968646 4401312111339844 3245767774548938 468641203811407 -207608031163601 -29562547327579 15482859386450 -52296868072938
2660719671142927 4400170464166818 3247435014780606 466973557739341 -207862053967014 -30016611397513 15271363948169 -52133536677957
2651779894841738 4399009628259696 3249087398785306 465314401751586 -208113969645935 -30476808368956 15059622823577 -51969785357749
2642851097787298 4397829468695042 3250724994748002 463663726708360 -208363813358746 -30943211145768 14847638475705 -51805609634466
2633933329991754 4396629847595452 3252347870449984 462021523686415 -208611620341297 -31415893146919 14635413309130 -51641005022278
2625026638798618 4395410624153448 3253956093269270 460387783977639 -208857425908632 -31894928309524 14422949670517 -51475967028762
2616131068923198 4394171654654461 3255549730181040 458762499087607 -209101265457211 -32380391091841 14210249849136 -51310491156309
2607246662492060 4392912792498941 3257128847758126 457145660734102 -209343174467614 -32872356476215 13997316077377 -51144572903566
2598373459081477 4391633888223598 3258693512171544 455537260845576 -209583188507726 -33370899971981 13784150531249 -50978207766888
2589511495754920 4390334789521822 3260243789191067 453937291559583 -209821343236404 -33876097618323 13570755330866 -50811391241823
2580660807099536 4389015341263291 3261779744185849 452345745221152 -210057674407635 -34388025987097 13357132540927 -50644118824621
2571821425261661 4387675385512802 3263301442125074 450762614381126 -210292217875167 -34906762185613 13143284171171 -50476386013758
2562993379981337 4386314761548339 3264808947578657 449187891794454 -210525009597627 -35432383859383 12929212176830 -50308188311486
2554176698625847 4384933305878408 3266302324717968 447621570418430 -210756085644123 -35964969194840 12714918459059 -50139521225409
2545371406222268 4383530852258652 3267781637316602 446063643410900 -210985482200325 -36504596922029 12500404865361 -49970380270071
2536577525489038 4382107231707774 3269246948751171 444514104128405 -211213235575024 -37051346317274 12285673189984 -49800760968570
2527795076866541 4380662272522788 3270698322002134 442972946124298 -211439382207181 -37605297205818 12070725174312 -49630658854188
2519024078546708 4379195800293610 3272135819654650 441440163146795 -211663958673445 -38166529964456 11855562507241 -49460069472044
2510264546501630 4377707637917006 3273559503899465 439915749136997 -211887001696160 -38735125524145 11640186825528 -49288988380758
2501516494511194 4376197605609942 3274969436533815 438399698226853 -212108548151842 -39311165372615 11424599714137 -49117411154138
2492779934189726 4374665520922302 3276365678962362 436892004737081 -212328635080139 -39894731556965 11208802706554 -48945333382879
2484054875011658 4373111198749042 3277748292198146 435392663175045 -212547299693269 -40485906686271 10992797285096 -48772750676276
2475341324336198 4371534451341764 3279117336863560 433901668232580 -212764579385926 -41084773934188 10776584881192 -48599658663954
2466639287431030 4369935088319736 3280472873191346 432419014783778 -212980511745667 -41691417041574 10560166875656 -48426052997609
2457948767495011 4368312916680367 3281814961025599 430944697882718 -213195134563769 -42305920319121 10343544598925 -48251929352759
2449269765679894 4366667740809162 3283143659822804 429478712761159 -213408485846557 -42928368650010 10126719331297 -48077283430505
2440602281111052 4364999362489150 3284459028652867 428021054826181 -213620603827199 -43558847492601 9909692303134 -47902110959303
2431946310907222 4363307580909816 3285761126200177 426571719657785 -213831526977975 -44197442883146 9692464695049 -47726407696742
2423301850199262 4361592192675544 3287050010764666 425130703006446 -214041294023004 -44844241438550 9475037638077 -47550169431328
2414668892147900 4359852991813572 3288325740262886 423698000790616 -214249943951434 -45499330359179 9257412213817 -47373391984269
2406047427960524 4358089769781482 3289588372229092 422273609094196 -214457516031096 -46162797431720 9039589454560 -47196071211272
2397437446906950 4356302315474225 3290837963816335 420857524163944 -214664049822617 -46834731032104 8821570343389 -47018203004330
2388838936334216 4354490415230698 3292074571797554 419449742406863 -214869585193977 -47515220128498 8603355814260 -46839783293516
2380251881680380 4352653852839878 3293298252566678 418050260387525 -215074162335525 -48204354284377 8384946752060 -46660808048773
2371676266487324 4350792409546514 3294509062139732 416659074825366 -215277821775445 -48902223661679 8166343992642 -46481273281698
2363112072412569 4348905864056399 3295707056155939 415276182591936 -215480604395656 -49608919024057 7947548322834 -46301175047325
2354559279240089 4346993992541216 3296892289878823 413901580708108 -215682551448157 -50324531740230 7728560480429 -46120509445892
2346017864890138 4345056568642965 3298064818197316 412535266341246 -215883704571807 -51049153787450 7509381154148 -45939272624609
2337487805428084 4343093363477987 3299224695626860 411177236802337 -216084105809533 -51782877755091 7290010983579 -45757460779404
2328969075072240 4341104145640574 3300371976310498 409827489543084 -216283797625968 -52525796848367 7070450559089 -45575070156663
2320461646200714 4339088681206183 3301506714019973 408486022152960 -216482822925497 -53278004892194 6850700421718 -45392097054947
2311965489357252 4337046733734250 3302628962156812 407152832356232 -216681225070733 -54039596335204 6630761063039 -45208537826698
2303480573256100 4334978064270604 3303738773753404 405827918008942 -216879047901388 -54810666253919 6410632924998 -45024388879920
2295006864785865 4332882431349500 3304836201474068 404511277095864 -217076335753551 -55591310357103 6190316399727 -44839646679836
2286544329012385 4330759590995244 3305921297616114 403202907727425 -217273133479363 -56381624990296 5969811829331 -44654307750526
2278092929180609 4328609296723442 3306994114110894 401902808136590 -217469486467075 -57181707140549 5749119505645 -44468368676530
2269652626715487 4326431299541854 3308054702524834 400610976675730 -217665440661488 -57991654441363 5528239669971 -44281826104425
2261223381221870 4324225347950852 3309103114060457 399327411813452 -217861042584769 -58811565177853 5307172512782 -44094676744373
2252805150483418 4321991187943500 3310139399557394 398052112131409 -218056339357626 -59641538292142 5085918173402 -43906917371625
2244397890460535 4319728563005234 3311163609493375 396785076321081 -218251378720840 -60481673389010 4864476739658 -43718544827997
2236001555287298 4317437214113146 3312175793985200 395526303180542 -218446209057149 -61332070741793 4642848247505 -43529556023296
2227616097267426 4315116879734883 3313176002789699 394275791611196 -218640879413462 -62192831298562 4421032680624 -43339947936714
2219241466869256 4312767295827130 3314164285304673 393033540614502 -218835439523403 -63064056688589 4199029969985 -43149717618170
2210877612719744 4310388195833711 3315140690569806 391799549288679 -219029939830178 -63945849229111 3976839993397 -42958862189601
2202524481597493 4307979310683262 3316105267267566 390573816825399 -219224431509735 -64838311932418 3754462575012 -42767378846212
2194182018424814 4305540368786509 3317058063724074 389356342506462 -219418966494238 -65741548513260 3531897484816 -42575264857661
2185850166258811 4303071096033118 3317999127909960 388147125700472 -219613597495808 -66655663396614 3309144438082 -42382517569197
2177528866281508 4300571215788124 3318928507441187 386946165859488 -219808378030549 -67580761725800 3086203094796 -42189134402734
2169218057789018 4298040448887938 3319846249579852 385753462515687 -220003362442826 -68516949370980 2863073059062 -41995112857860
2160917678179750 4295478513635906 3320752401234960 384569015278015 -220198605929795 -69464332938051 2639753878465 -41800450512794
2152627662941675 4292885125797426 3321647008963176 383392823828833 -220394164566165 -70423019777939 2416245043420 -41605145025259
2144347945638640 4290259998594618 3322530118969536 382224887920575 -220590095329184 -71393117996328 2192545986481 -41409194133296
2136078457895746 4287602842700524 3323401777108148 381065207372407 -220786456123828 -72374736463821 1968656081626 -41212595656002
2127819129383794 4284913366232844 3324262028882844 379913782066886 -220983305808185 -73367984826566 1744574643517 -41015347494193
2119569887802800 4282191274747186 3325110919447810 378770611946641 -221180704219017 -74372973517353 1520300926724 -40817447630984
2111330658864593 4279436271229820 3325948493608188 377635697011054 -221378712197482 -75389813767201 1295834124923 -40618894132299
2103101366274500 4276648056089938 3326774795820641 376509037312971 -221577391615011 -76418617617465 1071173370074 -40419685147283
2094881931712123 4273826327151394 3327589870193878 375390632955415 -221776805399306 -77459497932453 846317731556 -40219818908638
2086672274811223 4270970779643916 3328393760489158 374280484088337 -221977017560460 -78512568412603 621266215287 -40019293732867
2078472313138710 4268081106193774 3329186510120752 373178590905378 -222178093217178 -79577943608208 396017762808 -39818108020426
2070281962172756 4265156996813910 3329968162156366 372084953640666 -222380098623068 -80655738933732 170571250345 -39616260255785
2062101135280038 4262198138893476 3330738759317534 370999572565643 -222583101193013 -81746070682719 -55074512161 -39413749007386
2053929743692114 4259204217186818 3331498343979969 369922447985922 -222787169529572 -82849056043310 -280920782052 -39210572927511
2045767696480958 4256174913801836 3332246958173882 368853580238189 -222992373449423 -83964813114404 -506968884969 -39006730752042
2037614900533641 4253109908187753 3332984643584253 367792969687134 -223198784009811 -85093460922464 -733220215907 -38802221300123
2029471260526202 4250008877122244 3333711441551074 366740616722437 -223406473534984 -86235119438990 -959676240286 -38597043473713
2021336678896680 4246871494697922 3334427393069540 365696521755793 -223615515642606 -87389909598682 -1186338495056 -38391196257035
2013211055817356 4243697432308167 3335132538790214 364660685217991 -223825985270122 -88557953318307 -1413208589823 -38184678715912
2005094289166194 4240486358632272 3335826919019134 363633107556045 -224037958701057 -89739373516283 -1640288207998 -37977489996997
1996986274497511 4237237939619892 3336510573717895 362613789230385 -224251513591221 -90934294133009 -1867579107977 -37769629326883
1988886905011865 4233951838474774 3337183542503676 361602730712103 -224466728994819 -92142840151942 -2095083124344 -37561096011108
1980796071525210 4230627715637766 3337845864649231 360599932480269 -224683685390422 -93365137621462 -2322802169091 -37351889433034
1972713662437295 4227265228769058 3338497579082838 359605395019309 -224902464706801 -94601313677511 -2550738232869 -37142009052618
1964639563699355 4223864032729654 3339138724388200 358619118816458 -225123150348576 -95851496567050 -2778893386260 -36931454405057
1956573658781082 4220423779562062 3339769338804303 357641104359283 -225345827221693 -97115815672340 -3007269781068 -36720225099316
1948515828636916 4216944118470152 3340389460225232 356671352133286 -225570581758672 -98394401536053 -3235869651636 -36508320816537
1940465951671652 4213424695798199 3340999126199942 355709862619587 -225797501943630 -99687385887248 -3464695316179 -36295741308322
1932423903705394 4209865155009056 3341598373931980 354756636292694 -226026677337047 -100994901668215 -3693749178141 -36082486394898
1924389557937866 4206265136661465 3342187240279172 353811673618353 -226258199100245 -102317083062200 -3923033727572 -35868555963156
1916362784912104 4202624278386454 3342765761753244 352874975051500 -226492160019580 -103654065522035 -4152551542518 -35653949964566
1908343452477538 4198942214862832 3343333974519426 351946541034299 -226728654530295 -105005985799678 -4382305290437 -35438668412970
1900331425752500 4195218577791727 3343891914395982 351026371994277 -226967778740033 -106372981976682 -4612297729626 -35222711382251
1892326567086149 4191452995870171 3344439616853714 350114468342566 -227209630451980 -107755193495598 -4842531710667 -35006079003873
1884328736019873 4187645094763692 3344977117015404 349210830472247 -227454309187611 -109152761192341 -5073010177889 -34788771464305
1876337789248146 4183794497077900 3345504449655230 348315458756795 -227701916209015 -110565827329502 -5303736170841 -34570789002312
1868353580578893 4179900822329040 3346021649198107 347428353548642 -227952554540781 -111994535630644 -5534712825784 -34352131906131
1860375960893371 4175963686913486 3346528749719012 346549515177852 -228206328991419 -113439031315580 -5765943377191 -34132800510520
1852404778105588 4171982704076168 3347025784942237 345678943950904 -228463346174281 -114899461136633 -5997431159262 -33912795193682
1844439877121287 4167957483877882 3347512788240615 344816640149610 -228723714527969 -116375973415907 -6229179607445 -33692116374076
1836481099796514 4163887633161494 3347989792634684 343962604030137 -228987544336202 -117868718083554 -6461192259973 -33470764507099
1828528284895798 4159772755516980 3348456830791816 343116835822164 -229254947747110 -119377846717055 -6693472759404 -33248740081653
1820581268049962 4155612451245304 3348913935025296 342279335728171 -229526038791936 -120903512581520 -6926024854168 -33026043616598
1812639881713600 4151406317321110 3349361137293350 341450103922842 -229800933403111 -122445870671000 -7158852400128 -32802675657082
1804703955122230 4147153947354179 3349798469198137 340629140552620 -230079749431682 -124005077750830 -7391959362132 -32578636770759
1796773314249162 4142854931549668 3350225961984689 339816445735377 -230362606664066 -125581292400984 -7625349815584 -32353927543900
1788847781762106 4138508856667074 3350643646539806 339012019560242 -230649626838091 -127174675060456 -7859027948002 -32128548577381
1780927176979536 4134115305977925 3351051553390910 338215862087550 -230940933658305 -128785388072663 -8092998060591 -31902500482576
1773011315826856 4129673859222162 3351449712704850 337427973348945 -231236652810521 -130413595731858 -8327264569804 -31675783877137
1765100010792378 4125184092563192 3351838154286667 336648353347621 -231536911975564 -132059464330556 -8561832008907 -31448399380664
1757193070883162 4120645578541602 3352216907578312 335877002058709 -231841840842196 -133723162207966 -8796705029540 -31220347610289
1749290301580719 4116057886027504 3352586001657326 335113919429817 -232151571119172 -135404859799409 -9031888403271 -30991629176143
1741391504796640 4111420580171480 3352945465235472 334359105381708 -232466236546414 -137104729686729 -9267387023147 -30762244676743
1733496478828160 4106733222354148 3353295326657329 333612559809142 -232785972905254 -138822946649670 -9503205905229 -30532194694273
1725605018313694 4101995370134274 3353635613898844 332874282581859 -233110918027712 -140559687718205 -9739350190128 -30301479789780
1717716914188382 4097206577195456 3353966354565842 332144273545723 -233441211804782 -142315132225813 -9975825144521 -30070100498288
1709831953639677 4092366393291350 3354287575892502 331422532524016 -233776996193674 -144089461863666 -10212636162658 -29838057323811
1701949920062999 4087474364189410 3354599304739786 330709059318892 -234118415223988 -145882860735719 -10449788767849 -29605350734309
1694070593017510 4082530031613146 3354901567593836 330003853712984 -234465615002765 -147695515414666 -10687288613941 -29371981156539
1686193748182028 4077532933182861 3355194390564332 329306915471175 -234818743718382 -149527614998750 -10925141486771 -29137948970858
1678319157311127 4072482602354892 3355477799382818 328618244342517 -235177951643245 -151379351169379 -11163353305598 -28903254505932
1670446588191457 4067378568359292 3355751819400982 327937840062320 -235543391135228 -153250918249532 -11401930124515 -28667898033395
1662575804598332 4062220356135992 3356016475588918 327265702354395 -235915216637818 -155142513262903 -11640878133832 -28431879762430
1654706566252609 4057007486269395 3356271792533344 326601830933460 -236293584678913 -157054335993759 -11880203661438 -28195199834300
1646838628777924 4051739474921420 3356517794435788 325946225507703 -236678653868214 -158986589047453 -12119913174124 -27957858316816
1638971743658305 4046415833762970 3356754505110754 325298885781507 -237070584893168 -160939477911562 -12360013278884 -27719855198753
1631105658196218 4041036069903840 3356981947983844 324659811458338 -237469540513392 -162913211017586 -12600510724175 -27481190384213
1623240115471096 4035599685821030 3357200146089870 324029002243791 -237875685553528 -164907999803159 -12841412401146 -27241863686948
1615374854298385 4030106179285506 3357409122070924 323406457848796 -238289186894450 -166924058774714 -13082725344819 -27001874824634
1607509609189171 4024555043287362 3357608898174434 322792177992985 -238710213462780 -168961605570543 -13324456735241 -26761223413108
1599644110310423 4018945765959424 3357799496251192 322186162408220 -239138936218616 -171020861024171 -13566613898581 -26519908960568
1591778083445918 4013277830499272 3357980937753362 321588410842276 -239575528141419 -173102049227986 -13809204308182 -26277930861741
1583911249957896 4007550715089716 3358153243732466 320998923062687 -240020164213972 -175205397597046 -14052235585569 -26035288392021
1576043326749502 4001763892817704 3358316434837362 320417698860749 -240473021404322 -177331136932964 -14295715501396 -25791980701579
1568174026228071 3995916831591697 3358470531312190 319844738055676 -240934278645641 -179479501487806 -14539651976344 -25548006809458
1560303056269321 3990008994057520 3358615552994316 319280040498917 -241404116813890 -181650729027893 -14784053081955 -25303365597633
1552430120182514 3984039837512706 3358751519312266 318723606078625 -241882718703208 -183845060897410 -15028927041403 -25058055805072
1544554916676652 3978008813819349 3358878449283636 318175434724282 -242370268998917 -186062742081711 -15274282230206 -24812076021769
1536677139827776 3971915369315498 3358996361513010 317635526411476 -242866954248042 -188304021270219 -15520127176864 -24565424682769
1528796479047430 3965758944725120 3359105274189866 317103881166830 -243372962827233 -190569150918785 -15766470563421 -24318100062191
1520912619052388 3959538975066656 3359205205086476 316580499073078 -243888484907966 -192858387311384 -16013321225959 -24070100267235
1513025239835685 3953254889560210 3359296171555810 316065380274297 -244413712418917 -195171990621017 -16260688155004 -23821423232190
1505134016639066 3946906111533415 3359378190529442 315558524981284 -244948839005354 -197510224969667 -16508580495854 -23572066712441
1497238619926912 3940492058326002 3359451278515462 315059933477074 -245494059985435 -199873358487157 -16757007548814 -23322028278469
1489338715361747 3934012141193150 3359515451596387 314569606122608 -246049572303250 -202261663368749 -17005978769338 -23071305309865
1481433963781405 3927465765207636 3359570725427096 314087543362549 -246615574478474 -204675415931314 -17255503768082 -22819894989332
1473524021177954 3920852329160869 3359617115232766 313613745731225 -247192266552448 -207114896667892 -17505592310844 -22567794296706
1465608538678488 3914171225462860 3359654635806835 313148213858730 -247779850030548 -209580390300440 -17756254318407 -22315000002971
1457687162527866 3907421840041191 3359683301508974 312690948477150 -248378527820651 -212072185830577 -18007499866266 -22061508664289
1449759534073533 3900603552239075 3359703126263091 312241950426935 -248988504167517 -214590576588101 -18259339184241 -21807316616031
1441825289752518 3893715734712568 3359714123555361 311801220663399 -249609984582893 -217135860277064 -18511782655970 -21552419966821
1433884061080732 3886757753327036 3359716306432279 311368760263360 -250243175771148 -219708339019139 -18764840818268 -21296814592586
1425935474644690 3879728967052956 3359709687498754 310944570431913 -250888285550205 -222308319394061 -19018524360365 -21040496130610
1417979152095786 3872628727861169 3359694278916240 310528652509328 -251545522767575 -224936112476843 -19272844122996 -20783459973601
1410014710147260 3865456380617678 3359670092400904 310121007978080 -252215097211233 -227592033871501 -19527811097350 -20525701263767
1402041760573979 3858211262978118 3359637139221844 309721638470013 -252897219515116 -230276403740986 -19783436423874 -20267214886888
1394059910215213 3850892705282018 3359595430199363 309330545773622 -253592101058970 -232989546833009 -20039731390908 -20007995466404
1386068760980525 3843500030446987 3359544975703282 308947731841466 -254299953862293 -235731792501427 -20296707433171 -19748037357501
1378067909858960 3836032553862972 3359485785651329 308573198797702 -255020990472082 -238503474722839 -20554376130062 -19487334641203
1370056948931688 3828489583286740 3359417869507583 308206948945743 -255755423844105 -241304932108032 -20812749203797 -19225881118460
1362035465388292 3820870418736736 3359341236280990 307848984776042 -256503467217390 -244136507907881 -21071838517350 -18963670304239
1354003041546859 3813174352388506 3359255894523954 307499308973987 -257265333981606 -246998550013292 -21331656072206 -18700695421606
1345959254878098 3805400668470862 3359161852331004 307157924427926 -258041237537021 -249891410948775 -21592214005916 -18436949395808
1337903678033661 3797548643162972 3359059117337557 306824834237306 -258831391146673 -252815447859177 -21853524589439 -18172424848338
1329835878878892 3789617544492618 3358947696718755 306500041720932 -259636007780416 -255771022489108 -22115600224263 -17907114090992
1321755420530213 3781606632235796 3358827597188416 306183550425340 -260455299950449 -258758501154559 -22378453439314 -17641009119907
1313661861397380 3773515157817942 3358698824998080 305875364133293 -261289479537949 -261778254706184 -22642096887612 -17374101609584
1305554755230854 3765342364216986 3358561385936162 305575486872391 -262138757610408 -264830658483700 -22906543342698 -17106382906877
1297433651174524 3757087485868537 3358415285327232 305283922923796 -263003344229245 -267916092260807 -23171805694793 -16837844024967
1289298093824050 3748749748573458 3358260528031404 305000676831078 -263883448247259 -271034940180044 -23437896946708 -16568475637291
1281147623291099 3740328369408128 3358097118443870 304725753409172 -264779277095486 -274187590676912 -23704830209466 -16298268071445
1272981775273751 3731822556637702 3357925060494561 304459157753460 -265691036558974 -277374436392617 -23972618697648 -16027211303037
1264800081133368 3723231509632720 3357744357647956 304200895248959 -266618930541002 -280595874074703 -24241275724440 -15755294949500
1256602067978243 3714554418789383 3357555012903048 303950971579640 -267563160815248 -283852304464856 -24510814696373 -15482508263844
1248387258754342 3705790465453885 3357357028793466 303709392737851 -268523926765375 -287144132173088 -24781249107743 -15208840128364
1240155172343467 3696938821851192 3357150407387772 303476165033876 -269501425111517 -290471765537494 -25052592534709 -14934279048275
1231905323669194 3687998651018670 3356935150289930 303251295105596 -270495849623099 -293835616468722 -25324858629037 -14658813145284
1223637223810945 3678969106744995 3356711258639970 303034789928290 -271507390817442 -297236100278274 -25598061111497 -14382430151088
1215350380126559 3669849333514814 3356478733114838 302826656824541 -272536235643556 -300673635489692 -25872213764890 -14105117400796
1207044296383763 3660638466459624 3356237573929468 302626903474283 -273582567150528 -304148643631654 -26147330426695 -13826861826265
1198718472900939 3651335631315388 3355987780838055 302435537924959 -274646564139885 -307661549011958 -26423424981322 -13547649949344
1190372406697601 3641939944387406 3355729353135560 302252568601819 -275728400801311 -311212778471320 -26700511351956 -13267467875033
1182005591655025 3632450512523028 3355462289659454 302078004318341 -276828246331057 -314802761115867 -26978603491977 -12986301284533
1173617518687481 3622866433092770 3355186588791710 301911854286782 -277946264532400 -318431928027163 -27257715375954 -12704135428196
1165207675924519 3613186793980474 3354902248461047 301754128128874 -279082613397466 -322100711948537 -27537860990176 -12420955118370
1156775548904809 3603410673583156 3354609266145454 301604835886640 -280237444669728 -325809546946453 -27819054322723 -12136744722124
1148320620782019 3593537140821227 3354307638874986 301463988033361 -281410903386492 -329558868045580 -28101309353059 -11851488153861
1139842372543256 3583565255159812 3353997363234864 301331595484685 -282603127400651 -333349110836193 -28384640041126 -11565168867814
1131340283240591 3573494066641904 3353678435368878 301207669609866 -283814246880986 -337180711052456 -28669060315926 -11277769850411
1122813830236226 3563322615934173 3353350850983106 301092222243171 -285044383790298 -341054104120093 -28954584063578 -10989273612524
1114262489461862 3553049934386222 3353014605349971 300985265695412 -286293651340625 -344969724671879 -29241225114835 -10699662181590
1105685735692857 3542675044104194 3352669693312644 300886812765652 -287562153424810 -348928006029341 -29528997232034 -10408917093600
1097083042837756 3532196958039611 3352316109289808 300796876753054 -288849984023683 -352929379648985 -29817914095479 -10117019384971
1088453884243839 3521614680094419 3351953847280791 300715471468884 -290157226588109 -356974274531300 -30107989289233 -9823949584287
1079797733019284 3510927205243212 3351582900871098 300642611248687 -291483953395168 -361063116590720 -30399236286296 -9529687703923
1071114062372620 3500133519673696 3351203263238339 300578310964613 -292830224877739 -365196327984702 -30691668433165 -9234213231551
1062402345970123 3489232600946473 3350814927158582 300522586037913 -294196088926747 -369374326399935 -30985298933759 -8937505121528
1053662058311835 3478223418175264 3350417885013138 300475452451604 -295581580165381 -373597524293721 -31280140832677 -8639541786190
1044892675126900 3467104932228794 3350012128795801 300436926763297 -296986719194579 -377866328088424 -31576206997798 -8340301087044
1036093673788935 3455876095955530 3349597650120551 300407026118199 -298411511809096 -382181137316879 -31873510102187 -8039760325873
1027264533752144 3444535854432595 3349174440229745 300385768262287 -299855948183516 -386542343716543 -32172062605297 -7737896235775
1018404737008914 3433083145240186 3348742490002807 300373171555651 -301320002027587 -390950330270141 -32471876733466 -7434684972146
1009513768569651 3421516898762886 3348301789965437 300369254986016 -302803629710277 -395405470190488 -32772964459670 -7130102103616
1000591116965594 3409836038519340 3347852330299355 300374038182428 -304306769352033 -399908125847089 -33075337482539 -6824122602978
991636274775381 3398039481521793 3347394100852600 300387541429118 -305829339884719 -404458647632102 -33379007204611 -6516720838116
982648739176144 3386126138667056 3346927091150396 300409785679535 -307371240078816 -409057372763161 -33683984709820 -6207870562965
973628012519895 3374094915160546 3346451290406616 300440792570544 -308932347537481 -413704624020519 -33990280740194 -5897544908540
964573602936008 3361944710975066 3345966687535838 300480584436792 -310512517657175 -418400708415932 -34297905671769 -5585716374055
955485024960550 3349674421346084 3345473271166044 300529184325235 -312111582554618 -423145915790653 -34606869489688 -5272356818176
946361800193265 3337282937305326 3344971029651957 300586616009814 -313729349959927 -427940517339885 -34917181762501 -4957437450454
937203457982989 3324769146254547 3344459951089031 300652904006286 -315365602075906 -432784764061000 -35228851615635 -4640928822979
928009536142243 3312131932581410 3343940023328139 300728073587193 -317020094403526 -437678885122818 -35541887704041 -4322800822304
918779581691792 3299370178319478 3343411233990950 300812150796963 -318692554533808 -442623086153243 -35856298184017 -4003022661703
909513151635907 3286482763854367 3342873570486030 300905162467131 -320382680906402 -447617547442537 -36172090684185 -3681562873818
900209813769053 3273468568678174 3342327020025674 301007136231667 -322090141535327 -452662422059521 -36489272275648 -3358389303766
890869147514729 3260326472194362 3341771569643503 301118100542401 -323814572702492 -457757833878045 -36807849441301 -3033469102774
881490744797123 3247055354575327 3341207206212828 301238084684517 -325555577619782 -462903875511078 -37127828044321 -2706768722431
872074210946254 3233654097674939 3340633916465802 301367118792115 -327312725060690 -468100606149842 -37449213295825 -2378253909628
862619165637202 3220121585998398 3340051687013392 301505233863802 -329085547962658 -473348049305479 -37772009721711 -2047889702304
853125243864009 3206456707731791 3339460504366166 301652461778299 -330873542001539 -478646190450845 -38096221128701 -1715640426063
843592096948781 3192658355833805 3338860354955930 301808835310033 -332676164139801 -483994974560117 -38421850569573 -1381469691804
834019393586449 3178725429192055 3338251225158220 301974388144687 -334492831150363 -489394303544068 -38748900307635 -1045340394461
824406820925623 3164656833846568 3337633101315666 302149154894677 -336322918118205 -494844033578994 -39077371780424 -707214712976
814754085685863 3150451484282970 3337005969762252 302333171114512 -338165756922223 -500343972327504 -39407265562682 -367054111651
805060915311643 3136108304797947 3336369816848470 302526473316006 -340020634700059 -505893876049572 -39738581328617 -24819343000
795327059163194 3121626230939597 3335724628967398 302729098983299 -341886792299013 -511493446602542 -40071317813488 319529547730
785552289744300 3107004211025278 3335070392581699 302941086587629 -343763422716471 -517142328329023 -40405472774551 666033216220
775736403967060 3092241207739568 3334407094251559 303162475601822 -345649669533648 -522840104831992 -40741042951392 1014733010763
765879224453448 3077336199814943 3333734720663576 303393306514420 -347544625346866 -528586295636751 -41078024025707 1365670961771
755980600873474 3062288183797776 3333053258660606 303633620843412 -349447330200975 -534380352739823 -41416410580565 1718889768940
746040411319510 3047096175902210 3332362695272561 303883461149486 -351356770029975 -540221657045325 -41756196059214 2074432785867
736058563716291 3031759213954432 3331663017748194 304142871048734 -353271875110344 -546109514689875 -42097372723484 2432344001914
726034997265890 3016276359429799 3330954213587834 304411895224736 -355191518533066 -552043153257651 -42439931611849 2792668021111
715969683926811 3000646699585221 3330236270577110 304690579439952 -357114514700835 -558021717887846 -42783862497224 3155450037866
705862629926173 2984869349689084 3329509176821638 304978970546309 -359039617857443 -564044267277452 -43129153844568 3520735809255
695713877303742 2968943455350908 3328772920782685 305277116494924 -360965520656882 -570109769583029 -43475792768368 3888571623651
685523505486394 2952868194952791 3328027491313786 305585066344830 -362890852780245 -576217098225972 -43823764990102 4259004265445
675291632891321 2936642782184552 3327272877698330 305902870270633 -364814179609072 -582365027606608 -44173054795760 4632080975599
665018418556111 2920266468684285 3326509069688091 306230579568955 -366734000964374 -588552228733471 -44523644993536 5007849407774
654704063793540 2903738546785860 3325736057542686 306568246663579 -368648749921144 -594777264775076 -44875516871790 5386357579764
644348813868682 2887058352374657 3324953832069958 306915925109142 -370556791708765 -601038586542647 -45228650157387 5767653819958
633952959695630 2870225267852570 3324162384667262 307273669593265 -372456422708319 -607334527913413 -45583022974539 6151786708566
623516839550885 2853238725213018 3323361707363621 307641535936972 -374345869558400 -613663301205366 -45938611804278 6538805013319
613040840800086 2836098209226386 3322551792862741 308019581093261 -376223288381626 -620022992515685 -46295391444680 6928757619368
602525401634523 2818803260735951 3321732634586849 308407863143665 -378086764144626 -626411557036460 -46653334971988 7321693453107
591971012813463 2801353480063962 3320904226721322 308806441292660 -379934310164846 -632826814362856 -47012413702779 7717661399645
581378219408041 2783748530527094 3320066564260072 309215375859748 -381763867778056 -639266443810400 -47372597157320 8116710213651
570747622542053 2765988142060029 3319219643051646 309634728269042 -383573306180972 -645727979759760 -47733853024278 8518888423314
560079881124678 2748072114945415 3318363459846002 310064561036192 -385360422463859 -652208807049053 -48096147126945 8924244227165
549375713569738 2730000323647864 3317498012341896 310504937752452 -387122941848441 -658706156435559 -48459443391145 9332825383515
538635899495737 2711772720749072 3316623299234852 310955923065722 -388858518146824 -665217100150515 -48823703815003 9744679092297
527861281400539 2693389340980472 3315739320265640 311417582658359 -390564734457427 -671738547572579 -49188888440755 10159851869081
517052766304139 2674850305349163 3314846076269199 311889983221568 -392239104114202 -678267241047505 -49554955328789 10578389411103
506211327352583 2656155825352086 3313943569223958 312373192426190 -393879071905562 -684799751883508 -49921860534091 11000336455136
495338005375720 2637306207272638 3313031802301458 312867278889657 -395482015579510 -691332476553822 -50289558085319 11425736627064
484433910391037 2618301856553074 3312110779916220 313372312138944 -397045247651416 -697861633139926 -50657999966670 11854632283086
473500223045492 2599143282235192 3311180507775766 313888362569297 -398566017530752 -704383258050898 -51027136102768 12287064342465
462538195986830 2579831101460795 3310240992930714 314415501398549 -400041513982772 -710893203056308 -51396914346756 12723072111825
451549155155556 2560366044022538 3309292243824858 314953800616804 -401468867940736 -717387132671955 -51767280471808 13162693101009
440534500988346 2540748956954682 3308334270345130 315503332931323 -402845155683644 -723860521939561 -52138178166257 13605962830587
429495709523382 2520980809152267 3307367083871352 316064171706391 -404167402393713 -730308654643253 -52509549032549 14052914631154
418434333397789 2501062696006100 3306390697325670 316636390897998 -405432586106894 -736726622007233 -52881332590223 14503579434599
407352002727078 2480995844039852 3305405125221565 317220064983146 -406637642068579 -743109321920458 -53253466283115 14957985557619
396250425856279 2460781615534401 3304410383712322 317815268883620 -407779467505313 -749451458735359 -53625885490986 15416158477802
385131389972234 2440421513123408 3303406490638840 318422077884055 -408854926821784 -755747543688592 -53998523545766 15878120602691
373996761566403 2419917184342908 3302393465576671 319040567544171 -409860857230584 -761991895992571 -54371311752594 16343891032301
362848486737426 2399270426116558 3301371329882144 319670813605028 -410794074820218 -768178644646862 -54744179415845 16813485315668
351688591322639 2378483189156964 3300340106737466 320312891889200 -411651381064612 -774301731018623 -55117053870301 17286915202070
340519180847798 2357557582262380 3299299821194640 320966878194780 -412429569774870 -780354912240888 -55489860517633 17764188387674
329342440284350 2336495876486906 3298250500218104 321632848183128 -413125434491318 -786331765476744 -55862522868345 18245308258434
318160633603740 2315300509161250 3297192172725904 322310877260342 -413735776310893 -792225693096163 -56234962589318 18730273630172
306976103118560 2293974087740018 3296124869629298 323001040452400 -414257412141765 -798029928810493 -56607099557058 19219078486868
295791268600600 2272519393450564 3295048623870632 323703412274016 -414687183373614 -803737544807286 -56978851916787 19711711718286
284608626166392 2250939384717486 3293963470459346 324418066591224 -415021964948388 -809341459925198 -57350136147433 20208156858141
273430746921272 2229237200336048 3292869446505964 325145076477774 -415258674812504 -814834448905165 -57720867132605 20708391824133
262260275353693 2207416162367135 3291766591253920 325884514065458 -415394283727450 -820209152749833 -58090958237608 21212388661259
251099927472201 2185479778725726 3290654946109082 326636450388495 -415425825411600 -825458090218339 -58460321392504 21720113289880
239952488678348 2163431745434484 3289534554666822 327400955222177 -415350406981757 -830573670477955 -58828867181245 22231525260156
228820811369766 2141275948513750 3288405462736490 328178096916001 -415165219658561 -835548206927809 -59196504936839 22746577514475
217707812268656 2119016465479185 3287267718363148 328967942221558 -414867549695534 -840373932202869 -59563142842516 23265216159648
206616469472145 2096657566418360 3286121371846436 329770556115494 -414454789487066 -845043014358705 -59928688038796 23787380250632
195549819222196 2074203714617947 3284966475756422 330586001617912 -413924448806319 -849547574229108 -60293046736383 24313001587651
184510952394160 2051659566713700 3283803084946308 331414339606619 -413274166119755 -853879703939614 -60656124334717 24842004528602
173503010704501 2029029972336185 3282631256561866 332255628627681 -412501719920903 -858031486550324 -61017825546045 25374305818651
162529182639813 2006319973226289 3281451050047498 333109924702780 -411605040022073 -861995016791179 -61378054524791 25909814438963
151592699110892 1983534801795828 3280262527148776 333977281133939 -410582218739166 -865762422842150 -61736715002004 26448431476489
140696828837323 1960679879110162 3279065751911389 334857748306192 -409431521901460 -869325889099697 -62093710424615 26990050016706
129844873469893 1937760812271600 3277860790676371 335751373488868 -408151399615416 -872677679859453 -62448944099201 27534555061188
119040162459907 1914783391184526 3276647712071542 336658200636149 -406740496709216 -875810163833451 -62802319339925 28081823471805
108286047686443 1891753584685608 3275426586999070 337578270187648 -405197662782931 -878715839408572 -63153739620287 28631723943280
97585897854428 1868677536025210 3274197488619090 338511618869762 -403521961788007 -881387360541282 -63503108728275 29184117005736
86943092678359 1845561557689079 3272960492329326 339458279498606 -401712681059250 -883817563172323 -63850330924501 29738855058713
76361016868392 1822412125552688 3271715675740662 340418280785359 -399769339722661 -885999492034038 -64195311102832 30295782438049
65843053937384 1799235872364132 3270463118648640 341391647144879 -397691696403426 -887926427712532 -64537954953049 30854735516777
55392579849293 1776039580555199 3269202903000858 342378398508476 -395479756160128 -889591913817114 -64878169124989 31415542841082
45012956531085 1752830174384245 3267935112860274 343378550141729 -393133776573824 -890989784100604 -65215861393624 31978025302083
34707525271961 1729614711418630 3266659834364409 344392112468272 -390654272924086 -892114189366280 -65550940824517 32541996344036
24479600035240 1706400373368755 3265377155680496 345419090900447 -388042022388366 -892959623990649 -65883317939031 33107262209277
14332460709647 1683194456290205 3264087166956598 346459485677753 -385298067206232 -893520951886048 -66212904878705 33673622219972
4269346327990 1660004360174937 3262789960268752 347513291713978 -382423716755958 -893793431723413 -66539615568147 34240869096475
-5706551717704 1636837577957031 3261485629564236 348580498453924 -379420548497739 -893772741233592 -66863365875806 34808789311813
-15592096434664 1613701683963007 3260174270601008 349661089740564 -376290407745333 -893455000405386 -67184073771980 35377163481507
-25384211930862 1590604321841186 3258855980883454 350755043693493 -373035406236119 -892836793400217 -67501659483392 35945766787669
-35079890028474 1567553192008912 3257530859594560 351862332599442 -369657919478392 -891915189006986 -67816045643699 36514369435992
-44676196758078 1544556038660656 3256199007524624 352982922815634 -366160582864054 -890687759466366 -68127157439261 37082737143984
-54170278702402 1521620636384006 3254860526996692 354116774686662 -362546286544636 -889152597501486 -68434922749560 37650631658474
-63559369158740 1498754776434252 3253515521788860 355263842475532 -358818169078622 -887308331401616 -68739272281617 38217811300165
-72840794089723 1475966252721745 3252164097053638 356424074309459 -354979609868365 -885154138017198 -69040139697824 38784031532737
-82011977832947 1453262847569199 3250806359234562 357597412140891 -351034220415138 -882689753537986 -69337461736596 39349045553738
-91070448541050 1430652317298857 3249442415980276 358783791724217 -346985834431184 -879915481941432 -69631178325300 39912604904307
-100013843325172 1408142377711617 3248072376056291 359983142608474 -342838496857599 -876832201015230 -69921232684941 40474460094531
-108839913076295 1385740689521994 3246696349254660 361195388146330 -338596451846643 -873441365876286 -70207571426120 41034361241085
-117546526940767 1363454843814085 3245314446301810 362420445519495 -334264129776241 -869745009927852 -70490144635842 41592058713661
-126131676428355 1341292347584404 3243926778764780 363658225780636 -329846133373080 -865745743217013 -70768905954760 42147303786553
-134593479133360 1319260609437692 3242533458956136 364908633911779 -325347223028581 -861446748175952 -71043812644539 42699849291721
-142930182051736 1297366925501447 3241134599837793 366171568899087 -320772301399078 -856851772752011 -71314825645030 43249450269577
-151140164479666 1275618465624026 3239730314924064 367446923823784 -316126397387637 -851965120953406 -71581909621040 43795864613761
-159221940481740 1254022259919719 3238320718184158 368734585968941 -311414649610058 -846791640859117 -71845032998509 44338853706183
-167174160919590 1232585185722242 3236905923944432 370034436941723 -306642289451592 -841336710162746 -72104167989988 44878183038683
-174995615034698 1211313955005566 3235486046790666 371346352810605 -301814623823760 -835606219340715 -72359290609358 45413622817769
-182685231581893 1190215102328041 3234061201470622 372670204256992 -296937017732391 -829606552554770 -72610380675801 45944948549024
-190242079512962 1169294973352344 3232631502797164 374005856740598 -292014876768452 -823344566417141 -72857421807087 46471941597941
-197665368212582 1148559713989876 3231197065552209 375353170677851 -287053629632608 -816827566763600 -73100401402301 46994389724164
-204954447291585 1128015260214058 3229758004391762 376712001632537 -282058710802600 -810063283594914 -73339310614211 47512087586324
-212108805945247 1107667328582374 3228314433752284 378082200517823 -277035543449599 -803059844360533 -73574144311494 48024837214922
-219128071886864 1087521407502193 3226866467758638 379463613808755 -271989522705673 -795825745769752 -73804901031149 48532448450991
-226012009869356 1067582749270347 3225414220133860 380856083764267 -266925999379554 -788369824324794 -74031582921416 49034739348560
-232760519809874 1047856362911233 3223957804110952 382259448657709 -261850264211980 -780701225777312 -74254195675626 49531536539241
-239373634534563 1028347007832870 3222497332346924 383673543014869 -256767532755248 -772829373714589 -74472748457395 50022675557592
-245851517162490 1009059188314987 3221032916839279 385098197858431 -251682930954238 -764763937484262 -74687253817676 50508001126232
-252194458149497 989997148837868 3219564668845126 386533240957814 -246601481498261 -756514799666688 -74897727604155 50987367399976
-258402872014208 971164870255352 3218092698803072 387978497083324 -241528091004684 -748092023302230 -75104188863564 51460638168643
-264477293769692 952566066810259 3216617116258078 389433788263534 -236467538086616 -739505819076842 -75306659737472 51927687018424
-270418375085317 934204183985446 3215138029789375 390898934044860 -231424462347992 -730766512663444 -75505165352152 52388397452088
-276226880204106 916082397178956 3213655546941605 392373751752269 -226403354340451 -721884512408959 -75699733703142 52842662968516
-281903681641527 898203611187115 3212169774159250 393858056750121 -221408546507403 -712870277547584 -75890395535110 53290387102400
-287449755691918 880570460475225 3210680816724470 395351662702144 -216444205131893 -703734287110175 -76077184217664 53731483425154
-292866177768936 863185310211518 3209188778698400 396854381829606 -211514323296282 -694487009687659 -76260135617728 54165875508334
-298154117606288 846050258036479 3207693762865972 398366025166774 -206622714853549 -685138874193407 -76439287969110 54593496851107
-303314834344729 829167136536366 3206195870684305 399886402812790 -201773009402184 -675700241755696 -76614681739887 55014290773451
-308349671530819 812537516386945 3204695202234674 401415324179175 -196968648249318 -666181378856975 -76786359498199 55428210276977
-313260052052326 796162710130963 3203191856178080 402952598232186 -192212881339979 -656592431821831 -76954365777052 55835217875391
-318047473034294 780043776550808 3201685929714414 404498033729347 -187508765124164 -646943402740550 -77118746938697 56235285396719
-322713500718921 764181525596129 3200177518545188 406051439449497 -182859161327868 -637244126900126 -77279551039128 56628393759528
-327259765351275 748576523824885 3198666716839807 407612624415795 -178266736589358 -627504251779739 -77436827693217 57014532725439
-331687956091739 733229100315341 3197153617205350 409181398111157 -173733962917707 -617733217653184 -77590627940995 57393700630242
-335999815974803 718139353006007 3195638310659771 410757570685670 -169263118927124 -607940239826722 -77741004115519 57765904096001
-340197136932518 703307155420238 3194120886608495 412340953155594 -164856291797667 -598134292527371 -77888009712775 58131157726463
-344281754899522 688732163732370 3192601432824298 413931357593619 -160515379910776 -588324094443962 -78031699264006 58489483788129
-348255545015164 674413824132627 3191080035430412 415528597310105 -156242096106393 -578518095911415 -78172128210832 58840911879262
-352120416936800 660351380448732 3189556778886742 417132487025086 -152037971507487 -568724467717635 -78309352783492 59185478589055
-355878310276897 646543881983104 3188031745979106 418742843030886 -147904359857330 -558951091502449 -78443429882506 59523227149146
-359531190175167 632990191525666 3186505017811400 420359483345233 -143842442314969 -549205551708853 -78574416964020 59854207079521
-363081043015509 619688993503662 3184976673800554 421982227854823 -139853232654892 -539495129038825 -78702371929051 60178473830810
-366529872296189 606638802231414 3183446791674178 423610898449325 -135937582817871 -529826795358879 -78827353016847 60496088424840
-369879694660315 593837970224652 3181915447470792 425245319145857 -132096188761361 -520207209994484 -78949418702506 60807117095203
-373132536092388 581284696545835 3180382715542482 426885316204021 -128329596559523 -510642717347396 -79068627598996 61111630929489
-376290428285479 568977035148802 3178848668559896 428530718231613 -124638208704952 -501139345765860 -79185038363671 61409705514702
-379355405182372 556912903193068 3177313377519430 430181356281154 -121022290566444 -491702807594402 -79298709609369 61701420587260
-382329499692949 545090089300114 3175776911752492 431837063937427 -117481976959555 -482338500327622 -79409699820117 61986859688839
-385214740589020 533506261726065 3174239338936710 433497677396236 -114017278789313 -473051508790872 -79518067271487 62266109829219
-388013149576845 522158976427254 3172700725108964 435163035534622 -110628089727152 -463846608269917 -79623869955588 62539261157149
-390726738546708 511045684997186 3171161134680114 436832979972794 -107314192886899 -454728268511621 -79727165510672 62806406640123
-393357506998081 500163742455520 3169620630451314 438507355128041 -104075267467489 -445700658518238 -79828011155314 63067641753863
-395907439638177 489510414871629 3168079273631765 440186008260945 -100910895332898 -436767652059004 -79926463627096 63323064182162
-398378504151014 479082886807312 3166537123857830 441868789514171 -97820567502580 -427932833824342 -80022579125735 63572773527657
-400772649133541 468878268565069 3164994239213357 443555551944164 -94803690528481 -419199506150027 -80116413260534 63816871033979
-403091802194825 458893603230240 3163450676251122 445246151546080 -91859592737377 -410570696241093 -80208021002082 64055459319636
-405337868213864 449125873496997 3161906490015280 446940447272268 -88987530319887 -402049163827973 -80297456638060 64288642123902
-407512727751183 439572008269887 3160361734064718 448638301044648 -86186693250028 -393637409190370 -80384773733044 64516524064876
-409618235609066 430228889034176 3158816460497209 450339577761298 -83456211021566 -385337681487530 -80470025092164 64739210409826
-411656219534980 421093355989745 3157270719974270 452044145297613 -80795158189666 -377151987336934 -80553262728476 64956806857828
-413628479062558 412162213944670 3155724561746638 453751874502327 -78202559708500 -369082099586880 -80634537833905 65169419334677
-415536784484324 403432237965928 3154178033680272 455462639188761 -75677396057432 -361129566231922 -80713900753609 65377153799954
-417382875950242 394900178785849 3152631182282798 457176316121584 -73218608150290 -353295719423697 -80791400963605 65580116066105
-419168462686101 386562767964070 3151084052730312 458892784999428 -70825102023908 -345581684533180 -80867087051508 65778411629327
-420895222325696 378416722805740 3149536688894484 460611928433647 -68495753303716 -337988389223919 -80941006700228 65972145512018
-422564800350800 370458751037657 3147989133369866 462333631923518 -66229411445569 -330516572499239 -81013206674461 66161422116505
-424178809632934 362685555244843 3146441427501365 464057783828179 -64024903754294 -323166793689740 -81083732809830 66346345089749
-425738830071014 355093837070819 3144893611411793 465784275335586 -61881039180617 -315939441350685 -81152630004519 66527017198677
-427246408319064 347680301185509 3143345724029460 467513000428740 -59796611899124 -308834742041971 -81219942213243 66703540215787
-428703057598267 340441659025279 3141797803115733 469243855849460 -57770404670858 -301852768966415 -81285712443413 66876014814654
-430110257587782 333374632310136 3140249885292532 470976741059943 -55801191994906 -294993450444902 -81349982753361 67044540474930
-431469454388904 326475956343561 3138702006069699 472711558202342 -53887743054049 -288256578209686 -81412794252456 67209215396451
-432782060557292 319742383100809 3137154199872200 474448212056588 -52028824460113 -281641815499667 -81474187103007 67370136422043
-434049455198192 313170684111842 3135606500067140 476186609996679 -50223202805120 -275148704943881 -81534200523800 67527398968606
-435272984119734 306757653145303 3134058938990516 477926661945617 -48469647024790 -268776676221677 -81592872795148 67681096966075
-436453960039600 300500108700153 3132511547973722 479668280329213 -46766930581189 -262525053490145 -81650241265335 67831322803837
-437593662840550 294394896311734 3130964357369732 481411380028903 -45113833471626 -256393062571291 -81706342358329 67978167284210
-438693339870479 288438890679144 3129417396578970 483155878333782 -43509144071008 -250379837893232 -81761211582661 68121719582573
-439754206282904 282628997620874 3127870694074812 484901694891982 -41951660815034 -244484429181324 -81814883541350 68262067213760
-440777445413953 276962155865667 3126324277428724 486648751661564 -40440193731607 -238705807896627 -81867391942791 68399296004323
-441764209192164 271435338685591 3124778173335004 488396972861050 -38973565827887 -233042873420446 -81918769612486 68533490070307
-442715618577565 266045555378254 3123232407635112 490146284919729 -37550614340355 -227494458984947 -81969048505547 68664731800151
-443632764026731 260789852605045 3121687005341570 491896616427848 -36170191855177 -222059337350909 -82018259719872 68793101842383
-444516705980686 255665315592178 3120141990661439 493647898086813 -34831167306048 -216736226234660 -82066433509912 68918679097751
-445368475372732 250669069201252 3118597387019328 495400062659482 -33532426856566 -211523793487135 -82113599300968 69041540715483
-446189074153428 245798278875857 3117053217079964 497153044920658 -32272874674014 -206420662028731 -82159785703916 69161762093338
-446979475830175 241050151470672 3115509502770288 498906781607863 -31051433601230 -201425414544308 -82205020530329 69279416881169
-447740626018984 236421935969311 3113966265301090 500661211372466 -29867045733078 -196536597943266 -82249330807897 69394576987701
-448473443006196 231910924097025 3112423525188158 502416274731239 -28718672903779 -191752727590110 -82292742796117 69507312590251
-449178818318088 227514450834177 3110881302272965 504171914018410 -27605297091169 -187072291311332 -82335282002175 69617692147133
-449857617296425 223229894836253 3109339615742876 505928073338258 -26525920743679 -182493753184774 -82376973196984 69725782412500
-450510679678197 219054678765962 3107798484150872 507684698518316 -25479567035641 -178015557117915 -82417840431327 69831648453392
-451138820177881 214986269542785 3106257925434802 509441737063215 -24465280056232 -173636130221748 -82457907052050 69935353668771
-451742829070750 211022178515158 3104717956936162 511199138109219 -23482124937163 -169353885987054 -82497195718294 70036959810331
-452323472775820 207159961560269 3103178595418404 512956852379480 -22529187923952 -165167227270004 -82535728417693 70136527004891
-452881494437192 203397219116230 3101639857084768 514714832140047 -21605576395381 -161074549094091 -82573526482534 70234113778194
-453417614502638 199731596151235 3100101757595662 516473031156658 -20710418835513 -157074241275425 -82610610605833 70329777079931
-453932531298383 196160782074080 3098564312085574 518231404652329 -19842864762400 -153164690878379 -82647000857306 70423572309834
-454426921599142 192682510590241 3097027535179536 519989909265769 -19002084617363 -149344284508608 -82682716699201 70515553344696
-454901441192575 189294559507529 3095491441009142 521748503010629 -18187269618542 -145611410450309 -82717777001987 70605772566163
-455356725437386 185994750495127 3093956043228113 523507145235600 -17397631582169 -141964460654586 -82752200059853 70694280889191
-455793389814390 182780948799668 3092421355027449 525265796585373 -16632402714792 -138401832585597 -82786003606026 70781127791022
-456212030469969 179651062921792 3090887389150132 527024418962451 -15890835379526 -134921930931093 -82819204827868 70866361340598
-456613224751356 176603044256484 3089354157905426 528782975489844 -15172201839144 -131523169183770 -82851820381763 70950028228282
-456997531733321 173634886700299 3087821673182755 530541430474623 -14475793978691 -128203971099733 -82883866407754 71032173795816
-457365492735826 170744626228435 3086289946465185 532299749372344 -13800923010090 -124962772040170 -82915358543940 71112842066415
-457717631832347 167930340444434 3084758988842504 534057898752343 -13146919161042 -121798020202200 -82946311940620 71192075774921
-458054456348537 165190148105169 3083228811023920 535815846263887 -12513131350370 -118708177744624 -82976741274164 71269916397951
-458376457351024 162522208623592 3081699423350374 537573560603187 -11898926851792 -115691721814188 -83006660760624 71346404183965
-458684110126132 159924721551593 3080170835806492 539331011481254 -11303690947948 -112747145477709 -83036084169059 71421578183201
-458977874648385 157395926045194 3078643058032166 541088169592600 -10726826576394 -109872958565269 -83065024834591 71495476277416
-459258196038679 154934100314147 3077116099333782 542845006584770 -10167753969117 -107067688429472 -83093495671170 71568135209389
-459525505012043 152537561057888 3075589968695116 544601495028688 -9625910287007 -104329880625571 -83121509184058 71639590612145
-459780218314951 150204662889685 3074064674787874 546357608389823 -9100749250615 -101658099517068 -83149077482025 71709877037855
-460022739152160 147933797750697 3072540225981920 548113321000139 -8591740768390 -99050928811219 -83176212289262 71779027986375
-460253457603101 145723394315542 3071016630355176 549868608030841 -8098370563514 -96506972028671 -83202924956999 71847075933407
-460472751027836 143571917390889 3069493895703220 551623445465877 -7620139800327 -94024852911280 -83229226474850 71914052358235
-460680984462658 141477867308461 3067972029548568 553377810076211 -7156564711260 -91603215771988 -83255127481860 71979987771031
-460878511005407 139439779313762 3066451039149672 555131679394827 -6707176225105 -89240725790437 -83280638277282 72044911739701
-461065672190581 137456222951742 3064930931509630 556885031692463 -6271519597356 -86936069257846 -83305768831066 72108852916250
-461242798354372 135525801450526 3063411713384618 558637845954058 -5849154043311 -84687953774500 -83330528794075 72171839062663
-461410208989738 133647151104256 3061893391292042 560390101855895 -5439652374519 -82495108403038 -83354927508024 72233897076280
-461568213091650 131818940656017 3060375971518444 562141779743423 -5042600639112 -80356283780568 -83378974015157 72295053014663
-461717109492660 130039870681731 3058859460127138 563892860609745 -4657597766504 -78270252192484 -83402677067644 72355332119933
-461857187188943 128308672975869 3057343862965606 565643326074760 -4284255216871 -76235807610716 -83426045136729 72414758842591
-461988725656985 126624109939714 3055829185672650 567393158364938 -3922196635781 -74251765698996 -83449086421615 72473356864809
-462111995161073 124984973972899 3054315433685314 569142340293704 -3571057514292 -72316963787584 -83471808858095 72531149123179
-462227257051782 123390086868845 3052802612245577 570890855242443 -3230484854799 -70430260819784 -83494220126937 72588157830942
-462334764055613 121838299214685 3051290726406828 572638687142078 -2900136842862 -68590537272419 -83516327662023 72644404499672
-462434760556000 120328489796222 3049779781040128 574385820455229 -2579682525209 -66796695052351 -83538138658249 72699909960443
-462527482865840 118859565008392 3048269780840262 576132240158922 -2268801494088 -65047657370987 -83559660079197 72754694384452
-462613159491763 117430458271672 3046760730331598 577877931727850 -1967183578084 -63342368598617 -83580898664570 72808777303134
-462692011390311 116040129454839 3045252633873748 579622881118157 -1674528539524 -61679794100312 -83601860937411 72862177627745
-462764252216235 114687564304429 3043745495667044 581367074751731 -1390545778531 -60058920055022 -83622553211100 72914913668435
-462830088563092 113371773881217 3042239319757828 583110499501002 -1114954043781 -58478753259400 -83642981596136 72967003152815
-462889720196338 112091794003994 3040734110043570 584853142674223 -847481150010 -56938320917802 -83663152006719 73018463244022
-462943340279104 110846684700904 3039229870277815 586594992001220 -587863702258 -55436670419816 -83683070167121 73069310558288
-462991135590855 109635529668545 3037726604074964 588336035619603 -335846826872 -53972869106591 -83702741617861 73119561182019
-463033286739104 108457435739036 3036224314914896 590076262061415 -91183909213 -52546004027156 -83722171721695 73169230688409
-463069968364389 107311532355209 3034723006147439 591815660240218 146363661933 -51155181685849 -83741365669406 73218334153567
-463101349338677 106196971054055 3033222680996684 593554219438592 377026743323 -49799527781894 -83760328485426 73266886172198
-463127592957391 105112924958552 3031723342565162 595291929296044 601028679646 -48478186942117 -83779065033266 73314900872820
-463148857125236 104058588277967 3030224993837877 597028779797304 818585539405 -47190322447690 -83797580020788 73362391932547
-463165294535999 103033175816687 3028727637686206 598764761261011 1029906344378 -45935115955779 -83815878005296 73409372591434
-463177052846495 102035922491658 3027231276871666 600499864328759 1235193292750 -44711767216869 -83833963398474 73455855666399
-463184274844844 101066082858447 3025735914049556 602234079954506 1434641975997 -43519493788521 -83851840471163 73501853564732
-463187098613222 100122930645966 3024241551772478 603967399394334 1628441589637 -42357530746233 -83869513357977 73547378297193
-463185657685275 99205758299849 3022748192493736 605699814196537 1816775137942 -41225130392058 -83886986061786 73592441490724
-463180081198343 98313876534479 3021255838570626 607431316192038 1999819632739 -40121561961559 -83904262458036 73637054400769
-463170494040652 97446613893653 3019764492267612 609161897485125 2177746286394 -39046111329659 -83921346298940 73681227923217
-463157016993634 96603316319842 3018274155759390 610891550444487 2350720699106 -37998080715888 -83938241217530 73724972605982
-463139766869520 95783346732007 3016784831133866 612620267694551 2518903040633 -36976788389500 -83954950731577 73768298660227
-463118856644360 94986084611928 3015296520395012 614348042107096 2682448226565 -35981568374892 -83971478247382 73811215971230
-463094395586600 94210925598968 3013809225465641 616074866793160 2841506089274 -35011770157724 -83987827063441 73853734108926
-463066489381368 93457281093223 3012322948190087 617800735095197 2996221543653 -34066758392103 -84004000373996 73895862338109
-463035240250605 92724577866968 3010837690336788 619525640579506 3146734747778 -33145912609179 -84020001272462 73937609628314
-463000747069161 92012257684321 3009353453600788 621249577028907 3293181258615 -32248626927448 -84035832754745 73978984663395
-462963105477001 91319776929043 3007870239606154 622972538435660 3435692182892 -31374309765049 -84051497722451 74019995850791
-462922407987634 90646606240369 3006388049908310 624694518994617 3574394323264 -30522383554316 -84066998985987 74060651330505
-462878744092893 89992230156780 3004906885996292 626415513096606 3709410319888 -29692284458809 -84082339267561 74100958983790
-462832200364188 89356146767616 3003426749294936 628135515322032 3840858787533 -28883462093046 -84097521204082 74140926441565
-462782860550333 88737867372412 3001947641166978 629854520434689 3968854448352 -28095379245117 -84112547349962 74180561092558
-462730805672080 88136916147861 3000469562915091 631572523375781 4093508260411 -27327511602358 -84127420179831 74219870091182
-462676114113452 87552829822286 2998992515783861 633289519258138 4214927542131 -26579347480233 -84142142091153 74258860365171
-462618861709983 86985157357506 2997516500961682 635005503360629 4333216092714 -25850387554572 -84156715406763 74297538622955
-462559121833975 86433459637978 2996041519582598 636720471122760 4448474308707 -25140144597264 -84171142377315 74335911360807
-462496965476864 85897309167107 2994567572728082 638434418139444 4560799296784 -24448143215543 -84185425183652 74373984869751
-462432461328796 85376289770591 2993094661428750 640147340155957 4670284982882 -23773919594927 -84199565939090 74411765242251
-462365675855504 84869996306685 2991622786666022 641859233063052 4777022217773 -23117021245917 -84213566691638 74449258378682
-462296673372567 84378034383273 2990151949373732 643570092892241 4881098879203 -22477006754504 -84227429426130 74486469993585
-462225516117166 83900020081607 2988682150439669 645279915811231 4982599970677 -21853445536556 -84241156066296 74523405621726
-462152264317386 83435579686609 2987213390707088 646988698119514 5081607717017 -21245917596128 -84254748476761 74560070623950
-462076976259173 82984349423604 2985745670976151 648696436244100 5178201656759 -20654013287721 -84268208464977 74596470192847
-461999708351018 82545975201358 2984278992005331 650403126735398 5272458731526 -20077333082543 -84281537783086 74632609358231
-461920515186435 82120112361317 2982813354512766 652108766263225 5364453372429 -19515487338767 -84294738129732 74668492992442
-461839449604325 81706425432899 2981348759177570 653813351612956 5454257583620 -18968096075820 -84307811151800 74704125815471
-461756562747285 81304587894745 2979885206641095 655516879681797 5541941023072 -18434788752697 -84320758446107 74739512399915
-461671904117932 80914281941789 2978422697508158 657219347475183 5627571080674 -17915204050300 -84333581561029 74774657175778
-461585521633322 80535198258038 2976961232348221 658920752103294 5711212953733 -17408989657808 -84346281998076 74809564435102
-461497461677513 80167035794941 2975500811696539 660621090777692 5792929719950 -16915802063055 -84358861213422 74844238336452
-461407769152345 79809501555228 2974041436055262 662320360808056 5872782407975 -16435306346900 -84371320619367 74878682909257
-461316487526497 79462310382107 2972583105894507 664018559599047 5950830065593 -15967175981577 -84383661585770 74912902057997
-461223658882879 79125184753703 2971125821653388 665715684647253 6027129825636 -15511092632995 -84395885441419 74946899566265
-461129323964409 78797854582616 2969669583741018 667411733538250 6101736969689 -15066745966955 -84407993475361 74980679100681
-461033522218246 78480057020508 2968214392537480 669106703943759 6174704989653 -14633833459261 -84419986938191 75014244214691
-460936291838520 78171536267583 2966760248394754 670800593618887 6246085647256 -14212060209681 -84431867043292 75047598352228
-460837669807606 77872043386871 2965307151637626 672493400399474 6315929031553 -13801138759729 -84443634968037 75080744851264
-460737691936014 77581336123194 2963855102564558 674185122199513 6384283614500 -13400788914222 -84455291854950 75113686947231
-460636392900912 77299178726716 2962404101448542 675875757008666 6451196304665 -13010737566564 -84466838812828 75146427776342
-460533806283358 77025341780977 2960954148537905 677565302889855 6516712499120 -12630718527724 -84478276917830 75178970378797
-460429964604261 76759602035293 2959505244057112 679253757976933 6580876133600 -12260472358858 -84489607214522 75211317701877
-460324899359138 76501742241433 2958057388207525 680941120472438 6643729730959 -11899746207516 -84500830716890 75243472602950
-460218641051688 76251550994480 2956610581168141 682627388645411 6705314448010 -11548293647404 -84511948409329 75275437852362
-460111219226230 76008822577754 2955164823096313 684312560829293 6765670120774 -11205874521626 -84522961247581 75307216136244
-460002662499057 75773356811729 2953720114128438 685996635419888 6824835308206 -10872254789382 -84533870159659 75338810059222
-459892998588723 75544958906831 2952276454380628 687679610873394 6882847334455 -10547206376042 -84544676046729 75370222147037
-459782254345309 75323439320035 2950833843949361 689361485704494 6939742329691 -10230507026565 -84555379783969 75401454849078
-459670455778712 75108613615164 2949392282912101 691042258484518 6995555269556 -9921940162195 -84565982221398 75432510540836
-459557628085975 74900302326800 2947951771327910 692721927839656 7050320013292 -9621294740383 -84576484184676 75463391526270
-459443795677694 74698330827734 2946512309238034 694400492449238 7104069340573 -9328365117887 -84586886475879 75494100040103
-459328982203551 74502529199844 2945073896666469 696077951044060 7156834987104 -9042950916982 -84597189874247 75524638250035
-459213210576976 74312732108345 2943636533620509 697754302404771 7208647679015 -8764856894739 -84607395136911 75555008258885
-459096502998990 74128778679308 2942200220091282 699429545360318 7259537166098 -8493892815307 -84617502999592 75585212106669
-458978880981245 73950512380379 2940764956054258 701103678786425 7309532253921 -8229873325147 -84627514177279 75615251772600
-458860365368294 73777780904611 2939330741469756 702776701604138 7358660834864 -7972617831168 -84637429364882 75645129177028
-458740976359116 73610436057346 2937897576283414 704448612778411 7406949918105 -7721950381697 -84647249237868 75674846183312
-458620733527921 73448333646048 2936465460426664 706119411316733 7454425658600 -7477699550243 -84656974452876 75704404599639
-458499655844258 73291333373042 2935034393817180 707789096267806 7501113385086 -7239698321992 -84666605648303 75733806180773
-458377761692458 73139298731064 2933604376359312 709457666720265 7547037627139 -7007783982983 -84676143444883 75763052629751
-458255068890422 72992096901559 2932175407944516 711125121801435 7592222141328 -6781798011905 -84685588446239 75792145599526
-458131594707786 72849598655660 2930747488451755 712791460676135 7636689936481 -6561585974473 -84694941239422 75821086694553
-458007355883486 72711678257784 2929320617747898 714456682545512 7680463298111 -6346997420323 -84704202395426 75849877472322
-457882368642731 72578213371763 2927894795688105 716120786645921 7723563812016 -6137885782371 -84713372469692 75878519444844
-457756648713418 72449084969466 2926470022116196 717783772247832 7766012387085 -5934108278594 -84722452002592 75907014080086
-457630211342002 72324177241836 2925046296865010 719445638654786 7807829277343 -5735525816177 -84731441519903 75935362803362
-457503071308840 72203377512280 2923623619756756 721106385202364 7849034103257 -5542002897973 -84740341533256 75963566998674
-457375242943024 72086576152365 2922201990603344 722766011257210 7889645872322 -5353407531231 -84749152540578 75991628010015
-457246740136728 71973666499739 2920781409206718 724424516216074 7929682998965 -5169611138542 -84757875026518 76019547142623
-457117576359079 71864544778245 2919361875359164 726081899504884 7969163323773 -4990488470955 -84766509462856 76047325664200
-456987764669572 71759110020149 2917943388843623 727738160577854 8008104132092 -4815917523215 -84775056308906 76074964806087
-456857317731036 71657263990445 2916525949433982 729393298916618 8046522171988 -4645779451074 -84783516011894 76102465764406
-456726247822186 71558911113174 2915109556895361 731047314029389 8084433671620 -4479958490632 -84791889007339 76129829701157
-456594566849751 71463958399702 2913694210984395 732700205450148 8121854356028 -4318341879668 -84800175719407 76157057745289
-456462286360206 71372315378921 2912279911449498 734351972737859 8158799463361 -4160819780900 -84808376561264 76184150993727
-456329417551126 71283894029305 2910866658031124 736002615475706 8195283760566 -4007285207149 -84816491935413 76211110512371
-456195971282155 71198608712785 2909454450462022 737652133270357 8231321558551 -3857633948352 -84824522234021 76237937337066
-456061958085630 71116376110392 2908043288467476 739300525751247 8266926726849 -3711764500385 -84832467839233 76264632474529
-455927388176849 71037115159618 2906633171765549 740947792569891 8302112707787 -3569577995657 -84840329123484 76291196903260
-455792271464005 70960746993462 2905224100067302 742593933399213 8336892530194 -3430978135432 -84848106449788 76317631574411
-455656617557797 70887194881099 2903816073077024 744238947932894 8371278822641 -3295871123834 -84855800172034 76343937412640
-455520435780727 70816384170143 2902409090492444 745882835884750 8405283826254 -3164165603508 -84863410635254 76370115316925
-455383735176099 70748242230465 2901003152004938 747525596988119 8438919407096 -3035772592887 -84870938175899 76396166161357
-455246524516716 70682698399506 2899598257299737 749167230995276 8472197068140 -2910605425030 -84878383122097 76422090795913
-455108812313303 70619683929069 2898194406056114 750807737676856 8505127960848 -2788579687999 -84885745793906 76447890047193
-454970606822655 70559131933533 2896791597947580 752447116821310 8537722896362 -2669613166735 -84893026503554 76473564719145
-454831916055520 70500977339468 2895389832642065 754085368234362 8569992356336 -2553625786393 -84900225555683 76499115593755
-454692747784226 70445156836589 2893989109802096 755722491738491 8601946503394 -2440539557111 -84907343247567 76524543431727
-454553109550062 70391608830051 2892589429084971 757358487172435 8633595191264 -2330278520169 -84914379869346 76549848973132
-454413008670428 70340273394005 2891190790142924 758993354390697 8664947974559 -2222768695513 -84921335704229 76575032938040
-454272452245740 70291092226423 2889793192623288 760627093263075 8696014118250 -2117938030606 -84928211028709 76600096027131
-454131447166127 70244008605132 2888396636168654 762259703674208 8726802606821 -2015716350572 -84935006112761 76625038922288
-453990000117905 70198967345027 2887001120417018 763891185523128 8757322153124 -1916035309610 -84941721220037 76649862287172
-453848117589846 70155914756452 2885606645001934 765521538722835 8787581206945 -1818828343640 -84948356608056 76674566767772
-453705805879243 70114798604690 2884213209552653 767150763199881 8817587963294 -1724030624153 -84954912528386 76699152992946
-453563071097787 70075568070553 2882820813694264 768778858893964 8847350370409 -1631579013235 -84961389226819 76723621574940
-453419919177247 70038173712034 2881429457047828 770405825757539 8876876137520 -1541412019741 -84967786943546 76747973109894
-453276355874978 70002567426991 2880039139230506 772031663755440 8906172742336 -1453469756579 -84974105913318 76772208178326
-453132386779246 69968702416846 2878649859855687 773656372864513 8935247438310 -1367693899098 -84980346365614 76796327345607
-452988017314389 69936533151258 2877261618533112 775279953073260 8964107261647 -1284027644523 -84986508524789 76820331162417
-452843252745806 69906015333754 2875874414868990 776902404381494 8992759038103 -1202415672443 -84992592610229 76844220165191
-452698098184800 69877105868284 2874488248466112 778523726800006 9021209389546 -1122804106300 -84998598836498 76867994876544
-452552558593254 69849762826691 2873103118923969 780143920350240 9049464740315 -1045140475870 -85004527413477 76891655805691
-452406638788167 69823945417050 2871719025838851 781762985063979 9077531323367 -969373680706 -85010378546502 76915203448846
-452260343446043 69799613952867 2870335968803960 783380920983043 9105415186230 -895453954517 -85016152436499 76938638289613
-452113677107146 69776729823113 2868953947409505 784997728158989 9133122196758 -823332830463 -85021849280111 76961960799366
-451966644179612 69755255463068 2867572961242807 786613406652831 9160658048701 -752963107344 -85027469269820 76985171437612
-451819248943440 69735154325955 2866193009888390 788227956534757 9188028267100 -684298816658 -85033012594074 77008270652347
-451671495554354 69716390855341 2864814092928078 789841377883865 9215238213499 -617295190503 -85038479437402 77031258880397
-451523388047542 69698930458283 2863436209941076 791453670787898 9242293090998 -551908630313 -85043869980523 77054136547756
-451374930341278 69682739479208 2862059360504072 793064835342993 9269197949139 -488096676396 -85049184400462 77076904069903
-451226126240437 69667785174496 2860683544191308 794674871653436 9295957688633 -425817978252 -85054422870656 77099561852118
-451076979439887 69654035687750 2859308760574668 796283779831425 9322577065941 -365032265673 -85059585561054 77122110289780
-450927493527788 69641460025742 2857935009223758 797891559996836 9349060697703 -305700320571 -85064672638220 77144549768668
-450777671988782 69630028035006 2856562289705984 799498212277002 9375413065024 -247783949546 -85069684265429 77166880665237
-450627518207080 69619710379068 2855190601586623 801103736806496 9401638517631 -191245957158 -85074620602763 77189103346898
-450477035469462 69610478516295 2853819944428900 802708133726921 9427741277889 -136050119897 -85079481807198 77211218172284
-450326226968174 69602304678338 2852450317794054 804311403186703 9453725444691 -82161160813 -85084268032700 77233225491508
-450175095803743 69595161849167 2851081721241413 805913545340895 9479594997223 -29544724820 -85088979430302 77255125646415
-450023644987699 69589023744675 2849714154328454 807514560350986 9505353798617 21832645373 -85093616148195 77276918970823
-449871877445216 69583864792825 2848347616610872 809114448384712 9531005599473 72003532699 -85098178331803 77298605790759
-449719796017672 69579660114351 2846982107642640 810713209615877 9556554041283 120999668571 -85102666123865 77320186424690
-449567403465122 69576385503969 2845617626976070 812310844224178 9582002659740 168851955116 -85107079664508 77341661183740
-449414702468711 69574017412106 2844254174161872 813907352395034 9607354887940 215590486842 -85111419091323 77363030371908
-449261695632991 69572532927123 2842891748749212 815502734319419 9632614059491 261244571737 -85115684539436 77384294286272
-449108385488189 69571909758019 2841530350285770 817096990193707 9657783411511 305842751823 -85119876141574 77405453217196
-448954774492386 69572126217606 2840169978317786 818690120219510 9682866087545 349412823170 -85123994028138 77426507448521
-448800865033646 69573161206139 2838810632390120 820282124603532 9707865140381 391981855399 -85128038327262 77447457257756
-448646659432063 69574994195395 2837452312046300 821873003557421 9732783534780 433576210669 -85132009164880 77468302916262
-448492159941762 69577605213179 2836095016828570 823462757297626 9757624150119 474221562176 -85135906664786 77489044689428
-448337368752825 69580974828251 2834738746277940 825051386045262 9782389782954 513942912165 -85139730948694 77509682836848
-448182287993168 69585084135668 2833383499934230 826638890025972 9807083149498 552764609479 -85143482136294 77530217612485
-448026919730354 69589914742520 2832029277336120 828225269469800 9831706888028 590710366649 -85147160345311 77550649264834
-447871265973358 69595448754047 2830676078021184 829810524611064 9856263561206 627803276536 -85150765691555 77570978037080
-447715328674268 69601668760150 2829323901525946 831394655688236 9880755658340 664065828539 -85154298288976 77591204167251
-447559109729947 69608557822249 2827972747385906 832977662943819 9905185597567 699519924391 -85157758249718 77611327888366
-447402610983635 69616099460512 2826622615135596 834559546624233 9929555727964 734186893525 -85161145684162 77631349428579
-447245834226506 69624277641426 2825273504308604 836140306979706 9953868331606 768087508057 -85164460700979 77651269011316
-447088781199178 69633076765699 2823925414437622 837719944264162 9978125625549 801241997367 -85167703407176 77671086855416
-446931453593178 69642481656508 2822578345054478 839298458735116 10002329763753 833670062303 -85170873908139 77690803175253
-446773853052362 69652477548046 2821232295690172 840875850653574 10026482838950 865390889013 -85173972307680 77710418180874
-446615981174292 69663050074393 2819887265874914 842452120283930 10050586884451 896423162423 -85176998708076 77729932078114
-446457839511573 69674185258686 2818543255138152 844027267893872 10074643875894 926785079349 -85179953210114 77749345068718
-446299429573146 69685869502581 2817200263008608 845601293754287 10098655732947 956494361279 -85182835913130 77768657350461
-446140752825551 69698089576007 2815858289014310 847174198139172 10122624320949 985568266818 -85185646915046 77787869117256
-445981810694142 69710832607191 2814517332682618 848745981325540 10146551452504 1014023603804 -85188386312410 77806980559263
-445822604564270 69724086072959 2813177393540264 850316643593343 10170438889026 1041876741110 -85191054200432 77825991863002
-445663135782434 69737837789296 2811838471113368 851886185225379 10194288342241 1069143620138 -85193650673022 77844903211446
-445503405657393 69752075902172 2810500564927476 853454606507218 10218101475630 1095839766013 -85196175822819 77863714784130
-445343415461247 69766788878604 2809163674507584 855021907727122 10241879905846 1121980298483 -85198629741231 77882426757242
-445183166430485 69781965497969 2807827799378164 856588089175965 10265625204069 1147579942531 -85201012518462 77901039303720
-445022659767003 69797594843556 2806492939063189 858153151147162 10289338897335 1172653038716 -85203324243549 77919552593343
-444861896639092 69813666294335 2805159093086162 859717093936597 10313022469813 1197213553239 -85205565004389 77937966792817
-444700878182395 69830169516963 2803826260970136 861279917842552 10336677364050 1221275087747 -85207734887768 77956282065865
-444539605500837 69847094457999 2802494442237738 862841623165640 10360304982176 1244850888878 -85209833979397 77974498573310
-444378079667528 69864431336336 2801163636411198 864402210208735 10383906687071 1267953857562 -85211862363930 77992616473152
-444216301725639 69882170635830 2799833843012360 865961679276915 10407483803499 1290596558069 -85213820124999 78010635920652
-444054272689252 69900303098138 2798505061562718 867520030677392 10431037619204 1312791226833 -85215707345239 78028557068404
-443891993544186 69918819715750 2797177291583422 869077264719458 10454569385979 1334549781031 -85217524106312 78046380066413
-443729465248795 69937711725199 2795850532595310 870633381714420 10478080320694 1355883826949 -85219270488932 78064105062164
-443566688734751 69956970600473 2794524784118922 872188381975548 10501571606301 1376804668123 -85220946572893 78081732200694
-443403664907792 69976588046589 2793200045674524 873742265818016 10525044392803 1397323313264 -85222552437087 78099261624658
-443240394648462 69996555993355 2791876316782121 875295033558850 10548499798197 1417450483987 -85224088159533 78116693474395
-443076878812818 70016866589291 2790553596961478 876846685516875 10571938909390 1437196622320 -85225553817395 78134027887996
-442913118233120 70037512195720 2789231885732138 878397222012663 10595362783079 1456571898034 -85226949487004 78151265001361
-442749113718506 70058485381021 2787911182613440 879946643368484 10618772446617 1475586215770 -85228275243882 78168404948262
-442584866055640 70079778915035 2786591487124533 881494949908260 10642168898845 1494249221983 -85229531162761 78185447860399
-442420376009347 70101385763622 2785272798784396 883042141957512 10665553110896 1512570311699 -85230717317600 78202393867463
-442255644323222 70123299083368 2783955117111850 884588219843324 10688926026988 1530558635105 -85231833781609 78219243097184
-442090671720233 70145512216436 2782638441625576 886133183894289 10712288565177 1548223103959 -85232880627266 78235995675389
-441925458903297 70168018685555 2781322771844127 887677034440473 10735641618101 1565572397829 -85233857926334 78252651726054
-441760006555839 70190812189147 2780008107285948 889219771813370 10758986053694 1582614970179 -85234765749879 78269211371352
-441594315342347 70213886596581 2778694447469384 890761396345862 10782322715881 1599359054285 -85235604168290 78285674731705
-441428385908894 70237235943563 2777381791912696 892301908372179 10805652425254 1615812669002 -85236373251292 78302041925832
-441262218883658 70260854427648 2776070140134076 893841308227863 10828975979726 1631983624377 -85237073067966 78318313070792
-441095814877423 70284736403873 2774759491651657 895379596249727 10852294155163 1647879527117 -85237703686760 78334488282034
-440929174484062 70308876380504 2773449845983529 896916772775822 10875607706006 1663507785909 -85238265175510 78350567673436
-440762298281013 70333269014912 2772141202647747 898452838145400 10898917365864 1678875616611 -85238757601450 78366551357351
-440595186829737 70357909109545 2770833561162346 899987792698880 10922223848097 1693990047293 -85239181031232 78382439444647
-440427840676163 70382791608019 2769526921045353 901521636777814 10945527846378 1708857923154 -85239535530934 78398232044748
-440260260351120 70407911591312 2768221281814794 903054370724856 10968830035240 1723485911311 -85239821166079 78413929265672
-440092446370764 70433264274062 2766916642988708 904585994883732 10992131070608 1737880505459 -85240038001643 78429531214069
-439924399236980 70458845000962 2765613004085162 906116509599204 11015431590312 1752048030410 -85240186102076 78445037995260
-439756119437783 70484649243261 2764310364622249 907645915217045 11038732214588 1765994646510 -85240265531304 78460449713271
-439587607447704 70510672595348 2763008724118112 909174212084008 11062033546565 1779726353947 -85240276352753 78475766470866
-439418863728166 70536910771438 2761708082090944 910701400547800 11085336172731 1793248996941 -85240218629351 78490988369586
-439249888727846 70563359602347 2760408438059002 912227480957050 11108640663396 1806568267824 -85240092423545 78506115509777
-439080682883033 70590015032346 2759109791540613 913752453661287 11131947573133 1819689711014 -85239897797312 78521147990625
-436342307494068 71041685359284 2738466716453324 938001657369240 11505584886415 2006735430430 -85227527506611 78748870899840
-433546285223414 71532736790718 2718076914475100 961968842034403 11881681518694 2161837398981 -85197893615338 78952750213376
-430693515650977 72054782105365 2697938430667238 985655502473125 12261369545437 2296881606202 -85151213886989 79133107684434
-427784578083192 72602476351429 2678049327385745 1009063155217276 12645355271659 2419694210043 -85087691157671 79290233449962
-424819851366541 73172447116708 2658407687191877 1032193329467082 13034062689443 2535440541985 -85007517332529 79424396889895
-421799592348621 73762603067317 2639011614607284 1055047561240645 13427725590107 2647540380870 -84910876072630 79535853742146
-418723987827604 74371686400795 2619859237108474 1077627389603186 13826447297597 2758267137678 -84797944637244 79624850811007
-415593189331049 74998982742583 2600948705615022 1099934354259904 14230239788531 2869140410032 -84668895176263 79691629112713
-412407336660727 75644132786941 2582278194637164 1121969994048879 14639049568165 2981183383305 -84523895661332 79736425995603
-409166574012282 76307009770374 2563845902191614 1143735846031031 15052774961963 3095091767576 -84363110577518 79759476580410
-405871061135817 76987639598393 2545650049557826 1165233444977273 15471277796635 3211344782836 -84186701454871 79761014744900
-402520981148254 77686148647012 2527688880923094 1186464323119844 15894391385779 3330278145195 -83994827292027 79741273799723
-399116546058669 78402729547287 2509960662949162 1207430010078500 16321926064426 3452132111197 -83787644906391 79700486952496
-395658000711406 79137618673403 2492463684282700 1228132032901106 16753673087775 3577083132060 -83565309233938 79638887624828
-392145625618757 79891081259663 2475196255025028 1248571916177373 17189407432752 3705264724076 -83327973594098 79556709665811
-388579739001375 80663401498326 2458156706171847 1268751182197381 17628889861055 3836781234239 -83075789930158 79454187491555
-384960698252538 81454875894517 2441343389030552 1288671351135262 18071868484294 3971716918179 -82808909032269 79331556171042
-381288900974063 82265808754150 2424754674620562 1308333941244420 18518079993775 4110141920302 -82527480747836 79189051472376
-377564785685620 83096509070545 2408388953060634 1327740469054746 18967250665444 4252116203330 -82231654182554 79026909879300
-373788832277993 83947288329116 2392244632946100 1346892449565208 19419097215532 4397692117994 -81921577894278 78845368585016
-369961562259470 84818458914960 2376320140718259 1365791396427170 19873327558813 4546916069191 -81597400081172 78644665468391
-366083538829951 85710332916245 2360613920027704 1384438822115274 20329641505184 4699829580605 -81259268765093 78425039056317
-362155366807303 86623221187077 2345124431092966 1402836238083730 20787731419219 4856469958057 -80907331970767 78186728475055
-358177692423472 87557432579942 2329850150055684 1420985154906634 21247282859639 5016870684663 -80541737901111 77929973392746
-354151203003113 88513273288382 2314789568333322 1438887082401469 21707975210243 5181061636490 -80162635108803 77655013954854
-350076626534109 89491046260663 2299941191970332 1456543529735396 22169482310119 5349069177998 -79770172664139 77362090713955
-345954731137083 90491050658574 2285303540988637 1473956005514237 22631473088191 5520916177079 -79364500319062 77051444555077
-341786324439422 91513581344283 2270875148738200 1491126017854304 23093612205302 5696621966546 -78945768667210 76723316617631
-337572252858269 92558928384133 2256654561248474 1508055074437439 23555560705600 5876202270332 -78514129299759 76377948214856
-333313400796244 93627376562164 2242640336581477 1524744682549752 24016976677984 6059669106918 -78069734956807 76015580751592
-329010689753203 94719204898844 2228831044187253 1541196349104700 24477515927643 6247030678699 -77612739674004 75636455641134
-324665077357087 95834686172284 2215225264262467 1557411580651214 24936832657123 6438291253423 -77143298924118 75240814221870
-320277556316781 96974086440476 2201821587112896 1573391883367698 25394580155977 6633451042158 -76661569753207 74828897674325
-315849153299858 98137664563930 2188618612520591 1589138763042749 25850411497711 6832506077082 -76167710911053 74400946939213
-311380927738100 99325671728707 2175614949116481 1604653725043512 26303980242519 7035448091614 -75661882975509 73957202637032
-306873970563791 100538350970290 2162809213759222 1619938274272636 26754941144088 7242264404915 -75144248470400 73497904989713
-302329402879810 101775936699025 2150200030921091 1634993915114780 27202950858637 7452937812409 -74614971976617 73023293744772
-297748374566750 103038654228144 2137786032081742 1649822151373683 27647668654238 7667446483761 -74074220236051 72533608102373
-293132062830361 104326719305505 2125565855130651 1664424486200776 28088757118385 7885763869550 -73522162248006 72029086645678
-288481670692766 105640337650398 2113538143779095 1678802422016340 28525882861719 8107858617800 -72958969357738 71509967274783
-283798425431061 106979704496802 2101701546982497 1692957460424188 28958717215776 8333694501394 -72384815336789 70976487144530
-279083576967013 108345004144628 2090054718374000 1706891102120838 29386936922609 8563230357374 -71799876454770 70428882606397
-274338396211720 109736409520524 2078596315710122 1720604846800119 29810224814120 8796420039018 -71204331542282 69867389154639
-269564173369222 111154081749868 2067325000329349 1734100193054114 30228270478934 9033212381578 -70598362044672 69292241376813
-264762216203151 112598169741650 2056239436624516 1747378638271316 30640770914668 9273551182477 -69982152066327 68703672908733
-259933848270648 114068809787939 2045338291529842 1760441678532820 31047431163479 9517375196704 -69355888405260 68101916393895
-255080407127831 115566125179668 2034620234023449 1773290808507346 31447964928799 9764618148116 -68719760577722 67487203447330
-250203242511206 117090225840486 2024083934646204 1785927521345795 31842095171210 10015208757248 -68073960832636 66859764623807
-245303714499484 118641207980403 2013728065037710 1798353308576037 32229554681477 10269070786196 -67418684155668 66219829390271
-240383191660323 120219153770948 2003551297490243 1810569659998520 32610086628805 10526123101039 -66754128262751 65567626102337
-235443049186540 121824131043543 1993552304521416 1822578063583264 32983445082470 10786279752200 -66080493582958 64903381984643
-230484667026408 123456193012751 1983729758466338 1834380005368712 33349395505054 11049450073037 -65397983230619 64227323114791
-225509428012632 125115378025999 1974082331089981 1845976969362860 33707715215582 11315538796879 -64706802966620 63539674410622
-220518715994623 126801709341332 1964608693220472 1857370437447018 34058193820992 11584446192614 -64007161148866 62840659620487
-215513913978663 128515194934680 1955307514403956 1868561889282472 34400633614441 11856068218825 -63299268671936 62130501316175
-210496402280541 130255827338023 1946177462581659 1879552802220277 34734849939077 12130296696375 -62583338895973 61409420888135
-205467556695181 132023583509759 1937217203789732 1890344651214305 35060671516031 12407019499209 -61859587564922 60677638542599
-200428746687733 133818424738470 1928425401882400 1900938908737652 35377940735493 12686120763055 -61128232714260 59935373300212
-195381333610529 135640296581169 1919800718278910 1911337044702410 35686513909896 12967481111550 -60389494568409 59182842995742
-190326668950213 137489128836971 1911341811734689 1921540526382750 35986261488342 13250977899230 -59643595428049 58420264278470
-185266092609236 139364835557017 1903047338137104 1931550818341246 36277068231572 13536485470696 -58890759547636 57647852612825
-180200931225830 141267315091310 1894915950326115 1941369382358246 36558833346925 13823875435144 -58131213003419 56865822278859
-175132496536386 143196450173007 1886946297940085 1950997677364116 36831470582894 14113016955331 -57365183552341 56074386372148
-170062083784063 145152108040500 1879137027286918 1960437159374083 37094908283024 14403777049955 -56592900482215 55273756802741
-164990970177262 147134140597509 1871486781240659 1969689281425401 37349089399103 14696020908304 -55814594453640 54464144292754
-159920413401437 149142384611189 1863994199163576 1978755493516500 37593971463717 14989612215923 -55030497334135 53645758372285
-154851650187531 151176661948122 1856657916853733 1987637242547759 37829526522438 15284413489981 -54240842025018 52818807373298
-149785894940107 153236779847858 1849476566517938 1996335972263517 38055741026077 15580286422900 -53445862281600 51983498421191
-144724338428049 155322531233500 1842448776769898 2004853123194925 38272615683593 15877092232752 -52645792527283 51140037423762
-139668146540479 157433695058653 1835573172653357 2013190132603199 38480165276430 16174692018857 -51840867662194 50288629057369
-134618459110296 159570036689876 1828848375689887 2021348434422863 38678418435204 16472947120964 -51031322867000 49429476750049
-129576388807519 161731308323605 1822273003950961 2029329459204534 38867417379848 16771719480328 -50217393402600 48562782661474
-124543020104330 163917249436337 1815845672153839 2037134634056828 39047217624446 17070872001006 -49399314406368 47688747659605
-119519408313510 166127587266703 1809564991780751 2044765382586951 39217887648173 17370268909624 -48577320685684 46807571293980
-114506578701629 168362037327913 1803429571220774 2052223124839574 39379508533888 17669776111901 -47751646509468 45919451765586
-109505525678153 170620303948877 1797438015933750 2059509277233585 39532173576056 17969261544206 -46922525398463 45024585893354
-104517212061299 172902080842200 1791588928635507 2066625252496346 39675987859828 18268595518434 -46090189914997 44123169077282
-99542568421249 175207051697082 1785880909503620 2073572459595114 39811067813200 18567651058539 -45254871452979 43215395258327
-94582492501003 177534890795072 1780312556402842 2080352303665296 39937540734304 18866304227095 -44416800028856 42301456875141
-89637848714940 179885263646484 1774882465129326 2086966185935246 40055544295956 19164434440321 -43576204074262 41381544817869
-84709467724839 182257827645212 1769589229672688 2093415503647366 40165226029702 19461924770078 -42733310231086 40455848379165
-79798146092852 184652232739604 1764431442494916 2099701649975290 40266742791638 19758662231424 -41888343149640 39524555202695
-74904646010698 187068122116969 1759407694825085 2105826013936960 40360260212368 20054538054412 -41041525290628 38587851229366
-70029695104031 189505132899256 1754516576968832 2111789980303492 40445952133474 20349447938923 -40193076731553 37645920641584
-65173986310739 191962896847429 1749756678631454 2117594929503706 40524000032946 20643292291431 -39343214978208 36698945805855
-60338177831665 194441041071996 1745126589253529 2123242237524299 40594592441981 20935976442726 -38492154781823 35747107214050
-55522893152041 196939188747199 1740624898357902 2128733275805639 40657924355591 21227410845749 -37640107962456 34790583423700
-50728721131662 199456959826349 1736250195906867 2134069411133218 40714196639444 21517511252814 -36787283239133 33829550997672
-45956216161694 201993971755845 1732001072668371 2139252005524852 40763615435304 21806198871653 -35933886067237 32864184443594
-41205898385752 204549840185430 1727876120590062 2144282416113733 40806391567425 22093400499832 -35080118483570 31894656153422
-36478253982769 207124179672331 1723873933179992 2149161995027510 40842739952166 22379048637257 -34226178959512 30921136343497
-31773735508977 209716604376960 1719993105892809 2153892089263572 40872879013041 22663081576599 -33372262262607 29943792995497
-27092762296199 212326728747984 1716232236520252 2158474040560783 40897030103311 22945443471632 -32518559326912 28962791798627
-22435720903529 214954168194621 1712589925584820 2162909185267922 40915416938170 23226084383609 -31665257132337 27978296093421
-17802965619362 217598539744163 1709064776735465 2167198854209118 40928265038404 23504960305923 -30812538593226 26990466817497
-13194819010638 220259462682823 1705655397144198 2171344372546613 40935801187365 23782033167436 -29960582456321 25999462453592
-8611572516115 222936559178146 1702360397902544 2175347059641182 40938252902905 24057270814992 -29109563208243 25005438980203
-4053487080403 225629454881326 1699178394416776 2179208228910577 40935847925830 24330646975717 -28259650992559 24008549825115
479206174522 228337779507963 1696108006800929 2182929187686386 40928813726279 24602141199842 -27411011536475 23008945822087
4986305243647 231061167395878 1693147860266607 2186511237069683 40917377029295 24871738784865 -26563806087124 22006775170959
9467636502411 233799258038798 1690296585508662 2189955671785899 40901763360700 25139430681970 -25718191357414 21002183401377
13923053942648 236551696594867 1687552819085846 2193263780039302 40882196614248 25405213385674 -24874319481330 19995313340357
18352438384289 239318134369061 1684915203795592 2196436843367512 40858898640896 25669088807780 -24032337978554 18986305083837
22755696666027 242098229268776 1682382389042150 2199476136496480 40832088860833 25931064136718 -23192389728238 17975295972369
27132760818159 244891646231997 1679953031197310 2202382927196328 40801983898837 26191151683464 -22354612951738 16962420571058
31483587220696 247698057627592 1677625793953034 2205158476138456 40768797243317 26449368715198 -21519141204052 15947810653838
35808155749783 250517143627431 1675399348665360 2207804036754350 40732738929292 26705737277936 -20686103373723 14931595192138
40106468915369 253348592550194 1673272374688986 2210320855096435 40694015245427 26960284009354 -19855623690913 13913900347979
44378550992969 256192101176822 1671243559702013 2212710169701388 40652828465097 27213039943057 -19027821743337 12894849471491
48624447152240 259047375037741 1669311600020348 2214973211456255 40609376601338 27464040305490 -18202812499730 11874563102852
52844222584991 261914128672098 1667475200901369 2217111203467719 40563853185424 27713324306736 -17380706340506 10853158978590
57037961635115 264792085859356 1665733076836458 2219125360934850 40516447068717 27960934926370 -16561609095247 9830752042191
61205766932792 267680979823727 1664083951832095 2221016891025638 40467342247293 28206918695541 -15745622086649 8807454458929
65347758535194 270580553412003 1662526559679230 2222786992757589 40416717708812 28451325476390 -14932842180556 7783375634809
69464073075778 273490559245464 1661059644210726 2224436856882662 40364747300968 28694208239892 -14123361841683 6758622239510
73554862924111 276410759846607 1659681959546696 2225967665776758 40311599620808 28935622843145 -13317269194663 5733298233186
77620295358038 279340927741525 1658392270327602 2227380593333993 40257437924121 29175627807071 -12514648089998 4707504896973
81660551749851 282280845538850 1657189351935038 2228676804865942 40202420054076 29414284095448 -11715578174559 3681340867055
85675826767990 285230305986197 1656071990700166 2229857457006003 40146698388185 29651654896123 -10920134966229 2654902172098
89666327595665 288189112005153 1655038984099790 2230923697619039 40090419802679 29887805405176 -10128389932315 1628282273890
93632273167638 291157076705843 1654089140940125 2231876665716389 40033725653328 30122802614779 -9340410571367 601572110992
97573893426292 294134023382183 1653221281528320 2232717491376357 39976751771699 30356715105369 -8556260498022 -425139854785
101491428597973 297119785488936 1652434237831867 2233447295670228 39919628475863 30589612842737 -7775999530542 -1451767589276
105385128490457 300114206601722 1651726853626009 2234067190593858 39862480594516 30821566980535 -6999683780681 -2478227434405
109255251812298 303117140361134 1651097984629349 2234578279004856 39805427503500 31052649668647 -6227365745577 -3504438054406
113102065514664 306128450402138 1650546498627837 2234981654565347 39748583173710 31282933867801 -5459094401326 -4530320379967
116925844156192 309148010269912 1650071275587362 2235278401690295 39692056229356 31512493170731 -4694915297959 -5555797550531
120726869291267 312175703323306 1649671207755209 2235469595501338 39635950015606 31741401630136 -3934870655524 -6580794854899
124505428882031 315211422627067 1649345199750626 2235556301786062 39580362674604 31969733593632 -3178999461002 -7605239670351
128261816734359 318255070833987 1649092168644811 2235539576962636 39525387228933 32197563545807 -2427337565810 -8629061400422
131996331957925 321306560058086 1648911044030596 2235420468049700 39471111671554 32424965957469 -1679917783640 -9652191411538
135709278450421 324365811739951 1648800768082167 2235200012641384 39417619061344 32652015142092 -936769988424 -10674562968631
139400964405919 327432756505311 1648760295605136 2234879238887330 39364987623345 32878785119443 -197921212206 -11696111169913
143071701847294 330507334017892 1648788594077310 2234459165477549 39313290852876 33105349486297 536604257254 -12716772880939
146721806182565 333589492827610 1648884643680507 2233940801631976 39262597622708 33331781294130 1266784779332 -13736486668079
150351595784983 336679190215071 1649047437323776 2233325147094510 39212972292519 33558152933630 1992601263995 -14755192731543
153961391596605 339776392033365 1649275980658385 2232613192131384 39164474819893 33784536025820 2714037076003 -15772832838044
157551516755111 342881072548097 1649569292084949 2231805917533641 39117160872162 34011001319567 3431077939984 -16789350253220
161122296243533 345993214276543 1649926402753066 2230904294623509 39071081938408 34237618595213 4143711846499 -17804689673888
164674056562575 349112807826826 1650346356553842 2229909285264469 39026285441016 34464456574040 4851928959180 -18818797160215
168207125425173 352239851737954 1650828210105682 2228821841874762 38982814846156 34691582833248 5555721523030 -19831620067872
171721831472920 355374352321522 1651371032733719 2227642907444116 38940709772635 34919063726111 6255083773954 -20843106980225
175218504013987 358516323505895 1651973906443272 2226373415553444 38900006098590 35146964306955 6950011849576 -21853207640604
178697472782149 361665786683615 1652635925887700 2225014290397242 38860736065514 35375348260571 7640503701371 -22861872884684
182159067716556 364822770562775 1653356198331038 2223566446808457 38822928379132 35604277835684 8326559008157 -23869054573003
185603618761860 367987311023089 1654133843605784 2222030790285519 38786608306695 35833813782058 9008179090952 -24874705523626
189031455688348 371159450977350 1654967994066214 2220408217021296 38751797770244 36064015290826 9685366829207 -25878779444940
192442907931745 374339240238966 1655857794537608 2218699613933667 38718515435469 36294939937604 10358126578408 -26881230868591
195838304452363 377526735396248 1656802402261738 2216905858697427 38686776795755 36526643627954 11026464089026 -27882015082525
199217973613308 380721999694118 1657800986839006 2215027819777240 38656594251065 36759180544740 11690386426791 -28881088064092
202582243077493 383925102923903 1658852730167586 2213066356461307 38627977181311 36992603096917 12349901894256 -29878406413191
205931439723235 387136121321870 1659956826379952 2211022318895468 38600932013865 37226961869276 13005019953603 -30873927285369
209265889578262 390355137477190 1661112481777140 2208896548117382 38575462284892 37462305572678 13655751150627 -31867608324837
212585917772010 393582240249998 1662318914761118 2206689876090478 38551568694177 37698680994276 14302107039846 -32859407597303
215891848506125 396817524700254 1663575355765642 2204403125737312 38529249153142 37936132947238 14944100110660 -33849283522534
219184005043179 400061092028138 1664881047185935 2202037110971986 38508498825719 38174704219452 15581743714467 -34837194806564
222462709713637 403313049526704 1666235243307593 2199592636731252 38489310161775 38414435520712 16215051992663 -35823100373410
225728283941217 406573510547625 1667637210235062 2197070499003912 38471672922767 38655365427839 16844039805410 -36806959296196
228981048286841 409842594480816 1669086225820078 2194471484858116 38455574199298 38897530327204 17468722661083 -37788730727528
232221322511479 413120426748862 1670581579590458 2191796372466134 38440998420225 39140964354096 18089116646266 -38768373828992
235449425658277 416407138817176 1672122572679603 2189045931126154 38427927352978 39385699328362 18705238356180 -39745847699598
238665676154452 419702868220924 1673708517757156 2186220921280640 38416340094721 39631764685730 19317104825414 -40721111303006
241870391933587 423007758609815 1675338738961184 2183322094530757 38406213053950 39879187404203 19924733458817 -41694123393342
245063890579034 426321959811952 1677012571832331 2180350193646331 38397519922132 40127991924902 20528141962403 -42664842439412
248246489489307 429645627918068 1678729363250377 2177305952570794 38390231634938 40378200066684 21127348274109 -43633226547083
251418506066484 432978925387559 1680488471373648 2174190096420506 38384316322595 40629830933880 21722370494244 -44599233379613
254580257928798 436322021177898 1682289265581777 2171003341477822 38379739248867 40882900816413 22313226815455 -45562820075684
257732063148778 439675090899140 1684131126422291 2167746395177221 38376462738108 41137423081570 22899935452011 -46523943164859
260874240518499 443038316995431 1686013445561579 2164419956083740 38374446089815 41393408056636 23482514568228 -47482558480200
264007109843724 446411888955603 1687935625740786 2161024713862943 38373645480049 41650862901580 24060982205811 -48438621067731
267130992268944 449796003555181 1689897080737237 2157561349241532 38374013849054 41909791470913 24635356209905 -49392085092435
270246210635607 453190865132350 1691897235332032 2154030533957683 38375500774329 42170194163827 25205654153618 -50342903740436
273353089876104 456596685900728 1693935525284491 2150432930700080 38378052328385 42432067761630 25771893260774 -51291029117006
276451957446414 460013686302090 1696011397314193 2146769193034538 38381610920312 42695405251485 26334090326643 -52236412140006
279543143800667 463442095402520 1698124309091397 2143039965316998 38386115120270 42960195635345 26892261636358 -53179002428343
282626982911273 466882151335875 1700273729236719 2139245882591584 38391499465878 43226423722976 27446422880763 -54118748185005
285703812838730 470334101798877 1702459137330996 2135387570472245 38397694249465 43494069907823 27996589069357 -55055596074209
288773976355705 473798204602598 1704680023936352 2131465645006410 38404625285014 43763109924457 28542774440023 -55989491092147
291837821630529 477274728285699 1706935890629597 2127480712518892 38412213653578 44033514586231 29084992365216 -56920376430801
294895702975868 480763952795333 1709226250049168 2123433369434118 38420375425820 44305249501684 29623255254226 -57848193334270
297947981669035 484266170242359 1711550625956950 2119324202074548 38429021360261 44578274768171 30157574451153 -58772880946980
300995026851138 487781685738224 1713908553316463 2115153786432962 38438056575705 44852544641073 30687960128188 -59694376153153
304037216513174 491310818321766 1716299578389016 2110922687915988 38447380196180 45128007176847 31214421173763 -60612613406834
307074938578094 494853901985133 1718723258849640 2106631461056037 38456884966646 45404603848087 31736965075144 -61527524551750
310108592088986 498411286809098 1721179163924751 2102280649188440 38466456837587 45682269128631 32255597794958 -62439038630228
313138588514734 501983340219276 1723666874553752 2097870784090286 38475974516463 45960930046650 32770323641178 -63347081680326
316165353185866 505570448376098 1726185983576979 2093402385577038 38485308983885 46240505703526 33281145130019 -64251576520323
319189326874894 509173017712981 1728736095952693 2088875961052588 38494322972213 46520906756209 33788062841187 -65152442519614
322210967537134 512791476638820 1731316829006092 2084292005007917 38502870404156 46802034860605 34291075264886 -66049595355026
325230752230035 516426277422961 1733927812713676 2079650998462973 38510795788771 47083782073420 34790178639958 -66942946751494
328249179231214 520077898282974 1736568690026664 2074953408345782 38517933572139 47366030209760 35285366782493 -67832404205992
331266770377953 523746845698129 1739239117237577 2070199686802081 38524107439793 47648650153638 35776630904226 -68717870693529
334284073653759 527433656974266 1741938764394607 2065390270428015 38529129567860 47931501118418 36263959419974 -69599244353953
337301666050843 531138903089043 1744667315768915 2060525579417527 38532799819662 48214429854094 36747337743369 -70476418158250
340320156741040 534863191850176 1747424470380616 2055606016615094 38534904884400 48497269798180 37226748070061 -71349279552928
343340190591909 538607171403496 1750209942589890 2050631966463325 38535217354349 48779840166861 37702169147588 -72217710081027
346362452069512 542371534132369 1753023462760480 2045603793833668 38533494736847 49061944982953 38173576031004 -73081584978182
349387669574815 546157020995477 1755864778003656 2040521842727027 38529478397191 49343372037147 38640939823388 -73940772742129
352416620266904 549964426356117 1758733653011813 2035386434829459 38522892428403 49623891778903 39104227400281 -74795134673914
355450135433287 553794603363240 1761629870991930 2030197867906244 38513442443704 49903256133345 39563401117089 -75644524389039
358489106475750 557648469952576 1764553234710482 2024956414015529 38500814287363 50181197240470 40018418498448 -76488787296644
361534491589559 561527015545403 1767503567662834 2019662317520328 38484672659525 50457426113024 40469231908552 -77327760044776
364587323224596 565431308533216 1770480715381856 2014315792874907 38464659650473 50731631209416 40915788201388 -78161269929708
367648716429364 569362504648746 1773484546902395 2008917022158467 38440393179766 51003476918231 41358028349856 -78989134267188
370719878193110 573321856337910 1776514956400490 2003466152325415 38411465335576 51272601950996 41795887052722 -79811159723435
373802117917840 577310723263504 1779571865028666 1997963292137447 38377440609613 51538617640193 42229292318370 -80627141603608
376896859171083 581330584090279 1782655222971611 1992408508737899 38337854022981 51801106139795 42658165024351 -81436863095439
380005652892483 585383049722805 1785765011749810 1986801823823428 38292209138412 52059618526084 43082418451758 -82240094465631
383130192253089 589469878192813 1788901246802561 1981143209361812 38239975954402 52313672797057 43501957793510 -83036592206599
386272329396273 593592991422098 1792063980386214 1975432582797432 38180588676945 52562751769466 43916679635716 -83826098131054
389434094324346 597754494121350 1795253304828576 1969669801677655 38113443364721 52806300873339 44326471411390 -84608338411937
392617716236067 601956695125324 1798469356186338 1963854657623632 38037895443858 53043725844953 44731210825925 -85383022565134
395825647668558 606202131511670 1801712318359253 1957986869557753 37953257088650 53274390320396 45130765253879 -86149842372424
399060591853978 610493595905843 1804982427722783 1952066076086886 37858794464899 53497613333394 45524991106888 -86908470742074
402325533768482 614834167439373 1808279978350266 1946091826925165 37753724832875 53712666722776 45913733172691 -87658560504478
405623775430486 619227246905391 1811605327906556 1940063573222132 37637213507172 53918772456967 46296823925640 -88399743140243
408958976099710 623676596746038 1814958904307882 1933980656640910 37508370670964 54115099885250 46674082809351 -89131627438075
412335198141070 628186386614157 1818341213257749 1927842297006178 37366248042308 54300762928175 47045315492637 -89853798079780
415756959452134 632761245380196 1821752846786446 1921647578312307 37209835390065 54474817222586 47410313100309 -90565814149606
419229293514431 637406320608864 1825194492942766 1915395432847067 37038056896689 54636257240121 47768851421053 -91267207564989
422757818323680 642127346714592 1828666946811542 1909084623144742 36849767364326 54784013401973 48120690095213 -91957481425543
426348815689475 646930723227034 1832171123060338 1902713721432788 36643748259324 54916949216968 48465571786095 -92636108276733
430009322681098 651823604866680 1835708070254341 1896281086176525 36418703587975 55033858474819 48803221339275 -93302528284089
433747237345074 656814005457111 1839278987221229 1889784835254490 36173255592906 55133462531647 49133344935358 -93956147312989
437571441247803 661910918098607 1842885241799504 1883222815210112 35905940254462 55214407730570 49455629242735 -94596334907772
441491941923120 667124454515792 1846528392366287 1876592565919597 35615202574206 55275263006270 49769740578128 -95222422162205
445520038956277 672466007092563 1850210212616784 1869891279886722 35299391607457 55314517729025 50075324084037 -95833699470827
449668518246195 677948437850637 1853932720160734 1863115755216531 34956755197654 55330579850485 50372002933717 -96429414147270
453951880001396 683586299551941 1857698209615721 1856262341123980 34585434345983 55321774420594 50659377575872 -97008767890833
458386607299665 689396095260201 1861509291018718 1849326874590239 34183457123316 55286342552188 50937025033038 -97570914076087
462991483654137 695396584149199 1865368934553223 1842304606475390 33748731995835 55222440916843 51204498269361 -98114954831217
467787970081534 701609143181674 1869280522809285 1835190115014040 33279040387658 55128141862230 51461325645402 -98639937858624
472800654798854 708058196619539 1873247912070546 1827977204136722 32772028239126 55001434247235 51707010479429 -99144852934489
478057792068632 714771728318662 1877275504472984 1820658783443514 32225196232550 54840225095997 51941030736480 -99628628001219
483591951122723 721781895619698 1881368333327160 1813226725864796 31635888240483 54642342175259 52162838868025 -100090124735459
489440801867747 729125768656266 1885532164470176 1805671698019920 31001277394262 54405537600404 52371861826318 -100528133431654
495648071693233 736846225455031 1889773617257274 1797982956948244 30318348958070 54127492573318 52567501278067 -100941366982361
502264717839226 744993041841566 1894100309773741 1790148105128178 29583878905221 53805823348702 52749134041608 -101328453655339
509350373384170 753624226648525 1898521034125879 1782152793363505 28794406699563 53438088513087 52916112769703 -101687928254539
516975143341618 762807668116059 1903045969368038 1773980357981920 27946200243363 53021797640615 53067766895549 -102018221094015
525221852559556 772623178197449 1907686941901035 1765611374542330 27035210202633 52554421358489 53203403851217 -102317643990411
534188881945894 783165049919278 1912457746265494 1757023104424718 26057009870788 52033402808561 53322310553518 -102584372161160
543993778195524 794545282168192 1917374543485607 1748188802602360 25006715246896 51456170422664 53423755129026 -102816420456460
554777890932075 806897680947155 1922456359985576 1739076843560190 23878877880753 50820151826564 53506988812448 -103011611683577
555488135293396 807705491956633 1922779945671246 1738497304636913 23805677194398 50778390252047 53511568899573 -103022533733554
556202907361741 808517761217096 1923104268558612 1737916526499935 23732148236708 50736388418640 53516074683145 -103033301859975
556922253845597 809334532447942 1923429334714785 1737334498985755 23658289386802 50694145705001 53520505974708 -103043915435572
557646222039761 810155849895352 1923755150273679 1736751211815400 23584099009700 50651661490257 53524862585608 -103054373828527
558374859834213 810981758339909 1924081721436897 1736166654592822 23509575456101 50608935154020 53529144326996 -103064676402399
559108215723152 811812303104360 1924409054474640 1735580816803267 23434717062145 50565966076395 53533351009831 -103074822516059
559846338814190 812647530061490 1924737155726633 1734993687811616 23359522149181 50522753638003 53537482444877 -103084811523614
560589278837716 813487485642152 1925066031603055 1734405256860698 23283989023527 50479297219988 53541538442710 -103094642774342
561337086156421 814332216843418 1925395688585496 1733815513069578 23208115976219 50435596204033 53545518813715 -103104315612614
562089811775002 815181771236881 1925726133227925 1733224445431809 23131901282765 50391649972374 53549423368088 -103113829377822
562847507350037 816036196977098 1926057372157671 1732632042813660 23055343202885 50347457907814 53553251915841 -103123183404298
563610225200043 816895542810174 1926389412076426 1732038293952309 22978439980253 50303019393737 53557004266796 -103132377021241
564378018315714 817759858082504 1926722259761256 1731443187454009 22901189842227 50258333814119 53560680230595 -103141409552634
565150940370350 818629192749657 1927055922065642 1730846711792220 22823590999578 50213400553546 53564279616693 -103150280317166
565929045730469 819503597385423 1927390405920524 1730248855305708 22745641646215 50168218997222 53567802234365 -103158988628142
566712389466620 820383123191014 1927725718335370 1729649606196614 22667339958897 50122788530987 53571247892702 -103167533793408
567501027364398 821267822004428 1928061866399262 1729048952528486 22588684096945 50077108541326 53574616400618 -103175915115253
568295015935651 822157746309978 1928398857282001 1728446882224277 22509672201947 50031178415386 53577907566844 -103184131890331
569094412429904 823052949247985 1928736698235227 1727843383064311 22430302397459 49984997540986 53581121199936 -103192183409563
569899274845995 823953484624646 1929075396593562 1727238442684211 22350572788691 49938565306631 53584257108268 -103200068958046
570709661943917 824859406922079 1929414959775766 1726632048572788 22270481462199 49891881101523 53587315100039 -103207787814963
571525633256894 825770771308540 1929755395285923 1726024188069899 22190026485559 49844944315577 53590294983272 -103215339253480
572347249103673 826687633648826 1930096710714637 1725414848364259 22109205907045 49797754339430 53593196565812 -103222722540652
573174570601055 827610050514861 1930438913740252 1724804016491220 22028017755289 49750310564453 53596019655330 -103229936937320
574007659676649 828538079196479 1930782012130094 1724191679330512 21946460038943 49702612382767 53598764059320 -103236981698009
574846579081883 829471777712388 1931126013741736 1723577823603931 21864530746330 49654659187248 53601429585102 -103243856070822
575691392405246 830411204821343 1931470926524276 1722962435873005 21782227845087 49606450371545 53604016039822 -103250559297334
576542164085788 831356420033510 1931816758519650 1722345502536601 21699549281803 49557985330089 53606523230450 -103257090612480
577398959426879 832307483622048 1932163517863954 1721727009828495 21616492981644 49509263458103 53608950963780 -103263449244445
578261844610223 833264456634889 1932511212788802 1721106943814901 21533056847981 49460284151613 53611299046435 -103269634414546
579130886710147 834227400906738 1932859851622696 1720485290391951 21449238761995 49411046807461 53613567284860 -103275645337120
580006153708157 835196379071292 1933209442792428 1719862035283128 21365036582286 49361550823313 53615755485325 -103281481219397
580887714507781 836171454573679 1933559994824502 1719237164036656 21280448144471 49311795597670 53617863453925 -103287141261383
581775638949692 837152691683130 1933911516346585 1718610662022839 21195471260764 49261780529880 53619890996579 -103292624655735
582669997827127 838140155505877 1934264016088978 1717982514431355 21110103719563 49211505020142 53621837919028 -103297930587626
583570862901602 839133911998296 1934617502886118 1717352706268491 21024343285016 49160968469522 53623704026835 -103303058234622
584478306918936 840134027980287 1934971985678102 1716721222354338 20938187696579 49110170279957 53625489125387 -103308006766545
585392403625580 841140571148904 1935327473512244 1716088047319925 20851634668570 49059109854267 53627193019889 -103312775345335
586313227785278 842153610092237 1935683975544657 1715453165604307 20764681889711 49007786596161 53628815515365 -103317363124909
587240855196038 843173214303555 1936041501041855 1714816561451589 20677327022655 48956199910246 53630356416658 -103321769251022
588175362707450 844199454195709 1936400059382400 1714178218907904 20589567703509 48904349202034 53631815528426 -103325992861118
589116828238342 845232401115809 1936759660058564 1713538121818328 20501401541346 48852233877952 53633192655142 -103330033084178
590065330794776 846272127360171 1937120312678032 1712896253823737 20412826117703 48799853345343 53634487601094 -103333889040573
591020950488413 847318706189553 1937482026965624 1712252598357608 20323838986069 48747207012479 53635700170377 -103337559841898
591983768555238 848372211844667 1937844812765061 1711607138642754 20234437671364 48694294288562 53636830166897 -103341044590821
592953867374656 849432719561996 1938208680040751 1710959857688001 20144619669406 48641114583734 53637877394366 -103344342380914
593931330488968 850500305589906 1938573638879619 1710310738284802 20054382446363 48587667309077 53638841656299 -103347452296486
594916242623248 851575047205059 1938939699492961 1709659763003779 19963723438195 48533951876622 53639722756014 -103350373412410
595908689705607 852657022729150 1939306872218337 1709006914191206 19872640050089 48479967699349 53640520496625 -103353104793952
596908758887870 853746311545957 1939675167521499 1708352173965419 19781129655868 48425714191196 53641234681041 -103355645496584
597916538566674 854842994118715 1940044595998351 1707695524213163 19689189597402 48371190767055 53641865111965 -103357994565809
598932118404988 855947152007833 1940415168376951 1707036946585857 19596817183996 48316396842781 53642411591884 -103360151036964
599955589354079 857058867888943 1940786895519543 1706376422495797 19504009691769 48261331835190 53642873923074 -103362113935032
600987043675910 858178225571306 1941159788424634 1705713933112278 19410764363014 48205995162061 53643251907586 -103363882274447
602026574966016 859305310016566 1941533858229106 1705049459357642 19317078405552 48150386242136 53643545347252 -103365455058887
603074278176832 860440207357877 1941909116210367 1704382981903249 19222948992062 48094504495122 53643754043670 -103366831281070
604130249641510 861583004919397 1942285573788544 1703714481165364 19128373259402 48038349341687 53643877798209 -103368009922544
605194587098226 862733791236163 1942663242528719 1703043937300970 19033348307915 47981920203462 53643916411996 -103368989953468
606267389714984 863892656074359 1943042134143203 1702371330203488 18937871200712 47925216503033 53643869685916 -103369770332392
607348758114938 865059690451977 1943422260493858 1701696639498422 18841938962950 47868237663947 53643737420603 -103370350006030
608438794402245 866234986659889 1943803633594460 1701019844538908 18745548581085 47810983110698 53643519416436 -103370727909028
609537602188450 867418638283333 1944186265613108 1700340924401174 18648697002106 47753452268729 53643215473530 -103370902963725
610645286619424 868610740223824 1944570168874680 1699659857879920 18551381132765 47695644564424 53642825391732 -103370874079911
611761954402873 869811388721502 1944955355863334 1698976623483588 18453597838772 47637559425102 53642348970616 -103370640154576
612887713836415 871020681377924 1945341839225065 1698291199429543 18355343943981 47579196279009 53641786009468 -103370200071658
614022674836260 872238717179306 1945729631770295 1697603563639164 18256616229561 47520554555307 53641136307287 -103369552701775
615166948966490 873465596520241 1946118746476534 1696913693732822 18157411433136 47461633684070 53640399662770 -103368696901966
616320649468963 874701421227882 1946509196491078 1696221567024756 18057726247916 47402433096270 53639575874309 -103367631515407
617483891293850 875946294586620 1946900995133764 1695527160517859 17957557321800 47342952223764 53638664739978 -103366355371140
618656791130832 877200321363250 1947294155899782 1694830450898333 17856901256466 47283190499284 53637666057525 -103364867283774
619839467440949 878463607832660 1947688692462539 1694131414530254 17755754606430 47223147356420 53636579624366 -103363166053202
621032040489151 879736261804026 1948084618676581 1693430027450011 17654113878091 47162822229608 53635405237566 -103361250464287
622234632377536 881018392647554 1948481948580570 1692726265360634 17551975528753 47102214554108 53634142693837 -103359119286562
623447367079310 882310111321756 1948880696400328 1692020103626003 17449335965615 47041323765994 53632791789524 -103356771273907
624670370473484 883611530401291 1949280876551930 1691311517264938 17346191544751 46980149302127 53631352320592 -103354205164226
625903770380320 884922764105373 1949682503644870 1690600480945156 17242538570052 46918690600137 53629824082614 -103351419679112
627147696597555 886243928326767 1950085592485286 1689886968977113 17138373292157 46856947098401 53628206870761 -103348413523511
628402280937407 887575140661378 1950490158079244 1689170955307701 17033691907342 46794918236018 53626500479785 -103345185385362
629667657264400 888916520438457 1950896215636104 1688452413513826 16928490556400 46732603452786 53624704704010 -103341733935251
630943961534016 890268188751432 1951303780571934 1687731316795835 16822765323480 46670002189171 53622819337311 -103338057826030
632231331832197 891630268489372 1951712868513014 1687007637970816 16716512234906 46607113886279 53620844173107 -103334155692452
633529908415721 893002884369124 1952123495299394 1686281349465738 16609727257964 46543937985826 53618779004339 -103330026150776
634839833753474 894386162968103 1952535676988536 1685552423310462 16502406299663 46480473930105 53616623623456 -103325667798376
636161252568638 895780232757781 1952949429859025 1684820831130580 16394545205463 46416721161951 53614377822398 -103321079213332
637494311881816 897185224137877 1953364770414363 1684086544140120 16286139757971 46352679124702 53612041392581 -103316258954016
638839161055123 898601269471267 1953781715386834 1683349533134076 16177185675612 46288347262165 53609614124874 -103311205558663
640195951837269 900028503119632 1954200281741453 1682609768480782 16067678611260 46223725018569 53607095809583 -103305917544932
641564838409649 901467061479859 1954620486679996 1681867220114117 15957614150838 46158811838524 53604486236429 -103300393409461
642945977433473 902917083021221 1955042347645118 1681121857525541 15846987811885 46093607166976 53601785194532 -103294631627404
644339528097966 904378708323344 1955465882324552 1680373649755954 15735795042088 46028110449155 53598992472384 -103288630651958
645745652169655 905852080114987 1955891108655400 1679622565387372 15624031217775 45962321130529 53596107857830 -103282388913881
647164514042783 907337343313651 1956318044828511 1678868572534422 15511691642372 45896238656744 53593131138043 -103275904820991
648596280790863 908834645066043 1956746709292960 1678111638835652 15398771544825 45829862473572 53590062099504 -103269176757660
650041122219420 910344134789406 1957177120760607 1677351731444630 15285266077976 45763192026851 53586900527971 -103262203084291
651499210919943 911865964213746 1957609298210772 1676588817020867 15171170316904 45696226762418 53583646208458 -103254982136778
652970722325066 913400287424968 1958043260894994 1675822861720516 15056479257223 45628966126049 53580298925205 -103247512225960
654455834765038 914947260908956 1958479028341902 1675053831186871 14941187813336 45561409563384 53576858461651 -103239791637051
655954729525484 916507043596608 1958916620362188 1674281690540652 14825290816648 45493556519859 53573324600408 -103231818629066
657467590906522 918079796909849 1959356057053684 1673506404370062 14708783013730 45425406440629 53569697123226 -103223591434223
658994606283239 919665684808662 1959797358806556 1672727936720625 14591659064438 45356958770484 53565975810963 -103215108257333
660535966167589 921264873839146 1960240546308606 1671946251084789 14473913539987 45288212953771 53562160443556 -103206367275173
662091864271736 922877533182624 1960685640550689 1671161310391287 14355540920973 45219168434301 53558250799983 -103197366635845
663662497572886 924503834705850 1961132662832256 1670373076994263 14236535595344 45149824655262 53554246658229 -103188104458115
665248066379636 926143953012311 1961581634767009 1669581512662134 14116891856320 45080181059118 53550147795254 -103178578830736
666848774399902 927798065494677 1962032578288688 1668786578566207 13996603900262 45010237087509 53545953986948 -103168787811753
668464828810444 929466352388412 1962485515656982 1667988235269023 13875665824484 44939992181147 53541665008098 -103158729427788
670096440328044 931148996826585 1962940469463576 1667186442712435 13754071625004 44869445779707 53537280632346 -103148401673308
671743823282382 932846184895901 1963397462638328 1666381160205403 13631815194247 44798597321704 53532800632147 -103137802509873
673407195690647 934558105693992 1963856518455583 1665572346411507 13508890318678 44727446244380 53528224778722 -103126929865365
675086779333934 936284951387991 1964317660540638 1664759959336162 13385290676383 44655991983573 53523552842020 -103115781633191
676782799835481 938026917274433 1964780912876340 1663943956313540 13261009834574 44584233973584 53518784590666 -103104355671473
678495486740775 939784201840500 1965246299809847 1663124293993172 13136041247044 44512171647043 53513919791913 -103092649802208
680225073599611 941557006826661 1965713846059525 1662300928326238 13010378251543 44439804434758 53508958211594 -103080661810413
681971798050122 943345537290729 1966183576722021 1661473814551534 12884014067089 44367131765569 53503899614067 -103068389443240
683735901904851 945150001673379 1966655517279480 1660642907181097 12756941791212 44294153066185 53498743762166 -103055830409071
685517631238928 946970611865159 1967129693606944 1659808159985491 12629154397115 44220867761026 53493490417139 -103042982376589
687317236480386 948807583275037 1967606131979906 1658969525978737 12500644730771 44147275272040 53488139338594 -103029842973821
689134972502693 950661134900520 1968084859082046 1658126957402885 12371405507935 44073375018533 53482690284437 -103016409787157
690971098719560 952531489399381 1968565902013149 1657280405712207 12241429311078 43999166416974 53477143010813 -103002680360343
692825879182072 954418873163045 1969049288297197 1656429821557010 12110708586239 43924648880800 53471497272037 -102988652193444
694699582678220 956323516391669 1969535045890662 1655575154767062 11979235639791 43849821820212 53465752820532 -102974322741780
696592482834902 958245653170962 1970023203190980 1654716354334603 11847002635123 43774684641958 53459909406753 -102959689414832
698504858222441 960185521550788 1970513789045236 1653853368396952 11714001589231 43699236749111 53453966779126 -102944749575125
700436992461718 962143363625598 1971006832759042 1652986144218680 11580224369212 43623477540834 53447924683961 -102929500537065
702389174333962 964119425616744 1971502364105637 1652114628173353 11445662688668 43547406412136 53441782865386 -102913939565762
704361697893298 966113957956716 1972000413335191 1651238765724820 11310308104011 43471022753617 53435541065262 -102898063875808
706354862582108 968127215375348 1972501011184340 1650358501408040 11174152010664 43394325951201 53429199023100 -102881870630026
708368973349299 970159456988068 1973004188885941 1649473778809440 11037185639160 43317315385860 53422756475978 -102865356938186
710404340771545 972210946386203 1973509978179064 1648584540546777 10899400051133 43239990433324 53416213158451 -102848519855682
712461281177598 974281951729440 1974018411319228 1647690728248508 10760786135198 43162350463774 53409568802459 -102831356382175
714540116775745 976372745840462 1974529521088876 1646792282532640 10621334602716 43084394841533 53402823137234 -102813863460199
716641175784504 978483606301833 1975043340808109 1645889142985055 10481035983447 43006122924731 53395975889199 -102796037973726
718764792566642 980614815555186 1975559904345679 1644981248137291 10339880621067 42927534064961 53389026781868 -102777876746692
720911307766629 982766661002780 1976079246130251 1644068535443762 10197858668582 42848627606923 53381975535738 -102759376541487
723081068451586 984939435111475 1976601401161936 1643150941258416 10054960083592 42769402888047 53374821868183 -102740534057396
725274428255873 987133435519203 1977126405024115 1642228400810786 9911174623435 42689859238102 53367565493339 -102721345929000
727491747529374 989348965143990 1977654293895544 1641300848181458 9766491840188 42609995978786 53360206121987 -102701808724534
729733393489619 991586332295598 1978185104562766 1640368216276900 9620901075533 42529812423303 53352743461430 -102681918944201
731999740377829 993845850789863 1978718874432828 1639430436803660 9474391455466 42449307875916 53345177215369 -102661673018431
734291169619004 996127840065785 1979255641546310 1638487440241910 9326951884868 42368481631485 53337507083774 -102641067306105
736608069986165 998432625305456 1979795444590689 1637539155818316 9178571041916 42287332974978 53329732762745 -102620098092717
738950837768874 1000760537556898 1980338322914022 1636585511478209 9029237372328 42205861180972 53321853944376 -102598761588494
741319876946142 1003111913859875 1980884316538990 1635626433857054 8878939083456 42124065513118 53313870316607 -102577053926459
743715599363860 1005487097374778 1981433466177281 1634661848251184 8727664138196 42041945223597 53305781563078 -102554971160446
746138424916876 1007886437514645 1981985813244348 1633691678587788 8575400248730 41959499552541 53297587362971 -102532509263054
748588781735854 1010310290080409 1982541399874529 1632715847394123 8422134870086 41876727727434 53289287390848 -102509664123546
751067106379040 1012759017399455 1983100268936566 1631734275765942 8267855193508 41793628962487 53280881316489 -102486431545700
753573844029094 1015232988467576 1983662464049508 1630746883335102 8112548139636 41710202457984 53272368804716 -102462807245583
756109448695114 1017732579094410 1984228029599026 1629753588236346 7956200351488 41626447399598 53263749515212 -102438786849281
758674383420005 1020258172052464 1984797010754144 1628754307073220 7798798187232 41542362957682 53255023102344 -102414365890558
761269120493357 1022810157229798 1985369453484412 1627748954883122 7640327712747 41457948286524 53246189214964 -102389539808453
763894141669967 1025388931786488 1985945404577503 1626737445101436 7480774693975 41373202523573 53237247496211 -102364303944812
766549938394183 1027994900314949 1986524911657288 1625719689524746 7320124589032 41288124788625 53228197583311 -102338653541754
769237012030235 1030628475004228 1987108023202363 1624695598273106 7158362540093 41202714182983 53219039107358 -102312583739067
771955874098710 1033290075808376 1987694788565071 1623665079751316 6995473365043 41116969788572 53209771693096 -102286089571538
774707046519365 1035980130618985 1988285257991018 1622628040609221 6831441548867 41030890667017 53200394958693 -102259165966201
777491061860437 1038699075442029 1988879482639098 1621584385700960 6666251234794 40944475858685 53190908515498 -102231807739527
780308463594657 1041447354579095 1989477514602052 1620534018043181 6499886215169 40857724381675 53181311967802 -102204009594526
783159806362144 1044225420813131 1990079406927562 1619476838772161 6332329922058 40770635230777 53171604912582 -102175766117779
786045656240375 1047033735598826 1990685213639913 1618412747099834 6163565417563 40683207376371 53161786939237 -102147071776391
788966591021438 1049872769257745 1991294989762221 1617341640268670 5993575383856 40595439763290 53151857629317 -102117920914865
791923200496772 1052743001178339 1991908791339260 1616263413505402 5822342112903 40507331309623 53141816556240 -102088307751892
794916086749603 1055644920020951 1992526675460892 1615177959973555 5649847495882 40418880905474 53131663285002 -102058226377062
797945864455299 1058579023927958 1993148700286137 1614085170724762 5476073012278 40330087411656 53121397371871 -102027670747491
801013161189860 1061545820739173 1993774925067875 1612984934648822 5300999718648 40240949658339 53111018364075 -101996634684357
804118617746780 1064545828212644 1994405410178221 1611877138422491 5124608237044 40151466443627 53100525799478 -101965111869359
807262888462507 1067579574250988 1995040217134590 1610761666456952 4946878743082 40061636532082 53089919206242 -101933095841077
810446641550751 1070647597133397 1995679408626456 1609638400843960 4767790953648 39971458653175 53079198102479 -101900579991253
813670559445888 1073750445753464 1996323048542852 1608507221300610 4587324114220 39880931499673 53068361995892 -101867557560972
816935339155694 1076888679862976 1996971202000606 1607368005112716 4405456985815 39790053725954 53057410383398 -101834021636762
820241692623699 1080062870321819 1997623935373356 1606220627076753 4222167831518 39698823946246 53046342750740 -101799965146592
823590347101403 1083273599354150 1998281316321361 1605064959440351 4037434402606 39607240732789 53035158572091 -101765380855783
826982045530632 1086521460810994 1998943413822117 1603900871841295 3851233924244 39515302613916 53023857309632 -101730261362826
830417546936318 1089807060439411 1999610298201832 1602728231245016 3663543080728 39423008072049 53012438413125 -101694599095102
833897626829986 1093131016158424 2000282041167757 1601546901880530 3474338000286 39330355541602 53000901319467 -101658386304512
837423077624230 1096493958341826 2000958715841416 1600356745174812 3283594239394 39237343406804 52989245452226 -101621615063008
840994709058488 1099896530108082 2001640396792752 1599157619685560 3091286766607 39143969999407 52977470221162 -101584277258041
844613348636410 1103339387617454 2002327160075227 1597949381032339 2897389945897 39050233596309 52965575021734 -101546364587901
848279842075137 1106823200376544 2003019083261890 1596731881826069 2701877519455 38956132417063 52953559234583 -101507868556979
851995053766800 1110348651550423 2003716245482458 1595504971596836 2504722589967 38861664621278 52941422225004 -101468780470928
855759867252560 1113916438282514 2004418727461430 1594268496719999 2305897602335 38766828305906 52929163342390 -101429091431741
859575185709527 1117527272022420 2005126611557260 1593022300340582 2105374324821 38671621502409 52916781919664 -101388792332740
863441932450882 1121181878861860 2005839981802643 1591766222295911 1903123829603 38576042173800 52904277272686 -101347873853479
867361051439537 1124880999878917 2006558923945916 1590500099036510 1699116472725 38480088211556 52891648699645 -101306326454567
871333507815697 1128625391490753 2007283525493636 1589223763545206 1493321873410 38383757432388 52878895480417 -101264140372416
875360288438644 1132415825814994 2008013875754348 1587937045254453 1285708892727 38287047574884 52866016875915 -101221305613908
879442402443126 1136253091039961 2008750065883592 1586639769961868 1076245611592 38189956295983 52853012127403 -101177811951002
883580881810682 1140137991803935 2009492188930181 1585331759743952 864899308071 38092481167318 52839880455795 -101133648915273
887776781956293 1144071349583636 2010240339883785 1584012832868026 651636433969 37994619671377 52826621060924 -101088805792397
892031182330690 1148054003092101 2010994615723866 1582682803702348 436422590692 37896369197514 52813233120784 -101043271616585
896345187038716 1152086808686147 2011755115469992 1581341482624457 219222504334 37797727037773 52799715790751 -100997035164981
"""
CURRENT = float.fromhex("0x1.90a91a901f593p+2")
PERIOD = float.fromhex("0x1.3e52e7ece546ap+4")

def certify():
    np.seterr(over="raise", divide="raise", invalid="raise", under="ignore")
    if np.finfo(np.float64).nmant != 52 or np.nextafter(0.0, 1.0) == 0:
        raise ArithmeticError("the certificate requires IEEE binary64 with subnormals")
    nodes = np.loadtxt(io.StringIO(SEED), dtype=np.int64)
    if np.any(np.abs(nodes) >= 2**53) or nodes.shape != (1460, 8):
        raise ValueError("bad dyadic seed dimensions or magnitude")
    nodes = np.ldexp(nodes.astype(np.float64), -52)
    durations = np.r_[np.full(1024, 1/256), np.full(244, 1/16), np.full(192, 1/256)]
    if sum(map(Fraction.from_float, durations)) != 20:
        raise ValueError("the normalized shooting times must sum to 20")
    if not (nodes[0, 0] > 0 and nodes[0, 4] == 0):
        raise ValueError("the seed must fix the voltage phase and its tangent")
    data = np.column_stack((nodes, np.full(len(nodes), CURRENT),
                            np.full(len(nodes), PERIOD), durations))
    box, derivative, ranges, velocities, current = fold_enclosure(data, 2**-34, 16)
    fold_curvature(box, derivative)
    prove_least_period(box, ranges, velocities)
    velocity = series(box[:1], 1)[0][1][0]
    verify_other_multipliers(derivative, velocity)
    answer = ["6.26032127450", "6.26032127453"]
    exact_lo, exact_hi = map(Fraction, answer)
    if not (6 < exact_lo <= Fraction.from_float(float(current.lo))
            <= Fraction.from_float(float(current.hi)) <= exact_hi < Fraction(13, 2)):
        raise ArithmeticError("the validated root is outside the requested current interval")
    print(json.dumps({"interval": answer}))


def certify_global_equilibrium():
    """Exact-field interval certificate for the resting Hodgkin–Huxley Hopf point."""
    from dataclasses import dataclass
    from itertools import product
    import json
    import math

    import numpy as np


    def down(x):
        return np.nextafter(x, -np.inf)


    def up(x):
        return np.nextafter(x, np.inf)


    class Interval:
        __slots__ = ("lo", "hi")

        def __init__(self, lo, hi=None):
            self.lo = np.asarray(lo, dtype=np.float64)
            self.hi = self.lo if hi is None else np.asarray(hi, dtype=np.float64)

        def __add__(self, other):
            b = interval(other)
            return Interval(down(self.lo + b.lo), up(self.hi + b.hi))

        __radd__ = __add__

        def __neg__(self):
            return Interval(-self.hi, -self.lo)

        def __sub__(self, other):
            return self + -interval(other)

        def __rsub__(self, other):
            return interval(other) + -self

        def __mul__(self, other):
            b = interval(other)
            a0b0 = self.lo * b.lo
            a0b1 = self.lo * b.hi
            a1b0 = self.hi * b.lo
            a1b1 = self.hi * b.hi
            return Interval(
                down(np.minimum(np.minimum(a0b0, a0b1), np.minimum(a1b0, a1b1))),
                up(np.maximum(np.maximum(a0b0, a0b1), np.maximum(a1b0, a1b1))),
            )

        __rmul__ = __mul__

        def reciprocal(self):
            if np.any((self.lo <= 0) & (self.hi >= 0)):
                raise ArithmeticError("division by an interval containing zero")
            return Interval(down(1 / self.hi), up(1 / self.lo))

        def __truediv__(self, other):
            return self * interval(other).reciprocal()

        def __getitem__(self, key):
            return Interval(self.lo[key], self.hi[key])

        def magnitude(self):
            return np.maximum(-self.lo, self.hi)

        def center(self):
            return (self.lo + self.hi) * 0.5

        def strict_contains(self, other):
            return (other.lo > self.lo) & (other.hi < self.hi)

        def finite(self):
            return np.all(np.isfinite(self.lo) & np.isfinite(self.hi) & (self.lo <= self.hi))


    def interval(x):
        return x if isinstance(x, Interval) else Interval(x)


    def q(numerator, denominator=1):
        if int(float(numerator)) != numerator or int(float(denominator)) != denominator:
            raise ArithmeticError("rational constants must start from exact integer operands")
        return Interval(numerator) / denominator


    def exp_thin(x):
        """exp at point arrays. Halving gives an argument of magnitude at most one."""
        divisions = max(0, math.ceil(math.log2(max(1.0, np.max(np.abs(x))))))
        if divisions > 18:
            raise ArithmeticError("exponential exceeds the implemented range")
        z = Interval(x) / (1 << divisions)
        if np.any(z.magnitude() > 1 + 2**-20):
            raise ArithmeticError("bad exp scaling")
        # For |z| <= 1 + 2^-20, the Taylor error after degree 19 is < 4/20!.
        terms = THIN_EXP_COEFFS
        result = terms[-1]
        for coeff in reversed(terms[:-1]):
            result = coeff + z * result
        result = result + EXP_TAIL
        for _ in range(divisions):
            result *= result
        return result


    def exp(x):
        x = interval(x)
        low = exp_thin(x.lo)
        high = exp_thin(x.hi)
        return Interval(low.lo, high.hi)


    def exprel_coefficients(x, order):
        """The coefficients E^(j)(x)/j! are increasing for all real x."""
        endpoint = np.concatenate((x.lo, x.hi), axis=0)
        near = np.abs(endpoint) < 1
        far_argument = Interval(np.where(near, 1, endpoint))
        near_argument = Interval(np.where(near, endpoint, 0))
        efar = exp(far_argument)
        previous = (efar - 1) / far_argument
        out = []
        for k in range(order + 1):
            if k:
                previous = (efar * THIN_EXP_COEFFS[k] - previous) / far_argument
            # E^(k)(x)/k! = sum_l (x^l / (l! k! (k+l+1))).
            coeffs = REL_COEFFS[k]
            value = coeffs[-1]
            for coeff in reversed(coeffs[:-1]):
                value = coeff + near_argument * value
            value += EXP_TAIL * THIN_EXP_COEFFS[k]
            mid = len(x.lo)
            out.append(Interval(
                np.where(near, value.lo, previous.lo)[:mid],
                np.where(near, value.hi, previous.hi)[mid:],
            ))
        return out


    # These factorials are represented exactly up to 22!, and the value 20!
    # is an exact binary64 integer. Every reciprocal is rounded outward.
    THIN_EXP_COEFFS = tuple(q(1, math.factorial(k)) for k in range(23))
    EXP_RADIUS = q(4, math.factorial(20)).hi
    EXP_TAIL = Interval(-EXP_RADIUS, EXP_RADIUS)
    REL_COEFFS = tuple(
        tuple(THIN_EXP_COEFFS[k] * THIN_EXP_COEFFS[l] / (k + l + 1) for l in range(23))
        for k in range(23)
    )


    class Jet:
        __slots__=("x","dx")

        def __init__(self,x,dx=0):
            self.x,self.dx=interval(x),interval(dx)

        def __add__(self,other):
            if not isinstance(other,Jet):
                return Jet(self.x+other,self.dx)
            return Jet(self.x+other.x,self.dx+other.dx)

        __radd__=__add__

        def __neg__(self):
            return Jet(-self.x,-self.dx)

        def __sub__(self,other):
            return self+-other

        def __rsub__(self,other):
            return -self+other

        def __mul__(self,other):
            if not isinstance(other,Jet):
                return Jet(self.x*other,self.dx*other)
            return Jet(self.x*other.x,self.x*other.dx+self.dx*other.x)

        __rmul__=__mul__

        def lift(self,value,first):
            return Jet(value,first*self.dx)

        def recip(self):
            inv=self.x.reciprocal()
            return self.lift(inv,-inv*inv)

        def __truediv__(self,other):
            return self*(other.recip() if isinstance(other,Jet) else interval(other).reciprocal())


    class Series:
        """A lazy power series whose nodes cache every calculated coefficient."""

        def __init__(self, coefficient=None, initials=()):
            self.coefficient = coefficient
            self.values = list(initials)

        def __getitem__(self, k):
            while k >= len(self.values):
                self.values.append(self.coefficient(len(self.values)))
            return self.values[k]

        def append(self, value):
            self.values.append(value)

        def __add__(self, other):
            if isinstance(other, Series):
                return Series(lambda k: self[k] + other[k])
            return Series(lambda k: self[k] + other if k == 0 else self[k])

        __radd__ = __add__

        def __neg__(self):
            return Series(lambda k: -self[k])

        def __sub__(self, other):
            return self + (-other)

        def __rsub__(self, other):
            return -self + other

        def __mul__(self, other):
            if isinstance(other, Series):
                return Series(lambda k: sum(self[j] * other[k-j] for j in range(k+1)))
            return Series(lambda k: self[k] * other)

        __rmul__ = __mul__

        def recip(self):
            zero = self[0].recip()
            out = Series(lambda k: -(sum(self[j] * out[k-j] for j in range(1, k+1)) * zero),
                         [zero])
            return out

        def exp(self):
            c0 = exp(self[0].x)
            out = Series(
                lambda k: sum(self[j] * out[k-j] * j for j in range(1, k+1)) / k,
                [self[0].lift(c0, c0)],
            )
            return out

        def exprel(self, order):
            initial = self[0]
            ranges = exprel_coefficients(initial.x, order + 1)
            seq = [initial.lift(ranges[k], (k+1)*ranges[k+1])
                   for k in range(order+1)]
            if not order:
                return Series(initials=[seq[0]])
            powers = [None, self]
            for j in range(2, order+1):
                source = powers[-1]
                def term(k, source=source, j=j):
                    return sum(self[i] * source[k-i] for i in range(1, k-j+2))
                powers.append(Series(lambda k, r=term, j=j: r(k) if k >= j else Jet(0)))
            return Series(lambda k: sum(powers[j][k] * seq[j] for j in range(1, k+1)), [seq[0]])


    def psi_series(series,order):
        first=series[0].x
        if np.all((first.lo >= .5) | (first.hi <= -.5)):
            return series*(series.exp()-1).recip()
        return series.exprel(order).recip()




    @dataclass
    class Equilibrium:
        voltage: Series
        current: Series
        gates: list
        alpha: list
        total: list
        voltage_gradient: list
        gate_gradients: list
        characteristic: tuple
        second_hurwitz: Series
        third_hurwitz: Series


    def thin(value):
        return Interval(np.full(1,float(value)))


    def coefficient(series,k=0):
        return series[k].x[:,0]


    def derivative(series):
        return Series(lambda k: (k+1)*series[k+1])


    def model(u,order):
        u = Series(initials=[Jet(u[:,None]), Jet(np.ones_like(u.lo)[:,None])]
                            +[Jet(np.zeros_like(u.lo)[:,None]) for _ in range(order+1)])
        alpha = [psi_series((25-u)*q(1,10),order),
                 psi_series((10-u)*q(1,10),order)*q(1,10),
                 (u*q(-1,20)).exp()*q(7,100)]
        beta = [(u*q(-1,18)).exp()*4,
                (u*q(-1,80)).exp()*q(1,8),
                (((30-u)*q(1,10)).exp()+1).recip()]
        total = [a+b for a,b in zip(alpha,beta)]
        gates = [a*d.recip() for a,d in zip(alpha,total)]
        m,n,h = gates
        m2 = m*m
        m3 = m2*m
        n3 = n*n*n
        n4 = n3*n
        current = 120*m3*h*(u-115)+36*n4*(u+12)+(u-q(10613,1000))*q(3,10)
        voltage = [-120*m3*h-36*n4-q(3,10), -360*m2*h*(u-115),
                   -144*n3*(u+12), -120*m3*(u-115)]
        slopes = [derivative(a)-derivative(rate)*gate for a,rate,gate in zip(alpha,total,gates)]
        rates = total
        sigma1 = sum(rates)
        sigma2 = rates[0]*rates[1]+rates[1]*rates[2]+rates[2]*rates[0]
        sigma3 = rates[0]*rates[1]*rates[2]
        products = [voltage[i+1]*slopes[i] for i in range(3)]
        c1 = sigma1-voltage[0]
        c2 = sigma2-voltage[0]*sigma1-sum(products)
        c3 = sigma3-voltage[0]*sigma2-sum(products[i]*(rates[(i+1)%3]+rates[(i+2)%3]) for i in range(3))
        c4 = -voltage[0]*sigma3-sum(products[i]*rates[(i+1)%3]*rates[(i+2)%3] for i in range(3))
        d2 = c1*c2-c3
        d3 = d2*c3-c1*c1*c4
        return Equilibrium(u,current,gates,alpha,total,voltage,slopes,(c1,c2,c3,c4),d2,d3)


    class Complex:
        def __init__(self,re=0,im=0):
            self.re,self.im=interval(re),interval(im)

        def __add__(self,other):
            b=complex_interval(other)
            return Complex(self.re+b.re,self.im+b.im)

        __radd__=__add__

        def __neg__(self):
            return Complex(-self.re,-self.im)

        def __sub__(self,other):
            return self+-complex_interval(other)

        def __rsub__(self,other):
            return -self+other

        def __mul__(self,other):
            b=complex_interval(other)
            return Complex(self.re*b.re-self.im*b.im,self.re*b.im+self.im*b.re)

        __rmul__=__mul__

        def conjugate(self):
            return Complex(self.re,-self.im)

        def __truediv__(self,other):
            b=complex_interval(other)
            x=self*b.conjugate()
            denominator=square(b.re)+square(b.im)
            return Complex(x.re/denominator,x.im/denominator)


    def complex_interval(value):
        return value if isinstance(value,Complex) else Complex(value)


    def square(value):
        a,b=value.lo,value.hi
        low = np.where((a<=0)&(b>=0),0,np.maximum(0,down(np.minimum(a*a,b*b))))
        return Interval(low,up(np.maximum(a*a,b*b)))


    def sqrt(value):
        assert np.all(value.lo>0)
        lo,hi=down(np.sqrt(value.lo)),up(np.sqrt(value.hi))
        for _ in range(8):
            s,t=up(lo*lo)<=value.lo,down(hi*hi)>=value.hi
            if np.all(s&t):
                return Interval(lo,hi)
            lo=np.where(s,lo,down(lo))
            hi=np.where(t,hi,up(hi))
        raise ArithmeticError("square-root enclosure failed")


    MONOMIALS=(((-120),(1,3,0,1)),(13800,(0,3,0,1)),(-36,(1,0,4,0)),(-432,(0,0,4,0)))


    def voltage_partial(state, indices):
        result=0
        for amp,powers in MONOMIALS:
            remaining=list(powers)
            coefficient=amp
            for i in indices:
                coefficient*=remaining[i]
                remaining[i]-=1
            if not coefficient or min(remaining)<0:
                continue
            term=interval(coefficient)
            for coordinate,count in zip(state,remaining):
                for _ in range(count):
                    term*=coordinate
            result+=term
        return result


    def lyapunov(data):
        c1,_,c3,_=map(coefficient,data.characteristic)
        omega=sqrt(c3/c1)
        z=Complex(0,omega)
        voltage=coefficient(data.voltage)
        gates=list(map(coefficient,data.gates))
        state=[voltage,*gates]
        row=[Complex(coefficient(gradient)) for gradient in data.voltage_gradient]
        slope=[Complex(coefficient(gradient)) for gradient in data.gate_gradients]
        total=[Complex(coefficient(rate)) for rate in data.total]
        right=[Complex(1),*[s/(z+r) for s,r in zip(slope,total)]]
        left=[Complex(1),*[g/(z+r) for g,r in zip(row[1:],total)]]
        normalizer=sum(a*b for a,b in zip(left,right))

        def solve(s,rhs):
            inv=[Complex(1)/(s+r) for r in total]
            y=(rhs[0]+sum(a*v*y for a,v,y in zip(row[1:],inv,rhs[1:])))/(
                s-row[0]-sum(a*v*k for a,v,k in zip(row[1:],inv,slope)))
            return [y,*[scale*(b+gradient*y) for scale,b,gradient in zip(inv,rhs[1:],slope)]]

        def form(vectors):
            degree=len(vectors)
            voltage=0
            for indices in product(range(4),repeat=degree):
                partial=voltage_partial(state,indices)
                value=Complex(partial)
                for vector,index in zip(vectors,indices):
                    value*=vector[index]
                voltage+=value
            other=[]
            factor=2 if degree==2 else 6
            gate_factor=1 if degree==2 else 2
            for i,(alpha,rate,gate) in enumerate(zip(data.alpha,data.total,gates),1):
                from_voltage=Complex(factor*(coefficient(alpha,degree)-coefficient(rate,degree)*gate))
                for vec in vectors:
                    from_voltage*=vec[0]
                mixed=Complex(0)
                for select in range(degree):
                    term=Complex(1)
                    for v,vec in enumerate(vectors):
                        term*=vec[i] if v==select else vec[0]
                    mixed+=term
                other.append(from_voltage-mixed*(gate_factor*coefficient(rate,degree-1)))
            return [voltage,*other]

        conjugate=[v.conjugate() for v in right]
        zero_response=solve(Complex(0),form([right,conjugate]))
        double_response=solve(z*2,form([right,right]))
        cubic=form([right,right,conjugate])
        first=form([right,zero_response])
        second=form([conjugate,double_response])
        combination=[a+2*b+c for a,b,c in zip(cubic,first,second)]
        l1=(sum(a*b for a,b in zip(left,combination))/normalizer).re/(2*omega)
        return omega,l1


    def endpoints(value):
        return [float(np.min(value.lo)),float(np.max(value.hi))]


    def enclosure(left,right):
        return Interval(np.array([left]),np.array([right]))


    """Certify the global equilibrium branch and both of its Hopf bifurcations."""
    from fractions import Fraction as F
    from math import factorial
    import json

    import numpy as np



    def exponential_lower(x):
        return sum(x**j/factorial(j) for j in range(12))


    def tail_bounds():
        y = F(40)
        z_m, z_n = (25+y)/10, (10+y)/10
        sodium_gate = z_m / (2*exponential_lower(z_m+y/18))
        potassium_gate = F(8,5)*z_n / exponential_lower(z_n+y/80)
        left_feedback = 56*(y+115)*sodium_gate**3 + F(81,5)*(y-12)*potassium_gate**4
        right_feedback = F(252,5)/exponential_lower(F(27,4))
        assert 1/(y+115)+3/(y+25) < F(7,15)
        assert 1/(y-12)+4/(y+10) < F(9,20)
        assert left_feedback < F(1,1000) and right_feedback < F(62,1000)
        return [str(left_feedback),str(right_feedback)]


    def validated_mesh(a,b):
        # Consecutive floating-point endpoints define a cover of the exact interval.
        grid = np.linspace(a,b,int((b-a)*512)+2)
        if grid[0] != a or grid[-1] != b or not np.all(np.diff(grid)>0):
            raise ArithmeticError("invalid mesh")
        return model(Interval(grid[:-1],grid[1:]),2)


    def require_positive(series):
        values = coefficient(series)
        if not values.finite() or not np.all(values.lo>0):
            raise ArithmeticError(f"positive sign failed: {endpoints(values)}")
        return float(values.lo.min())


    def require_negative(series):
        values = coefficient(series)
        if not values.finite() or not np.all(values.hi<0):
            raise ArithmeticError(f"negative sign failed: {endpoints(values)}")
        return float(values.hi.max())


    def certify_band(a,b,regime):
        data=validated_mesh(a,b)
        slope=coefficient(data.current,1)
        assert slope.finite() and np.all(slope.lo>0)
        for k in (0,2,3):
            require_positive(data.characteristic[k])
        if regime != "unstable":
            require_positive(data.characteristic[1])
            require_positive(data.second_hurwitz)
        certificate={"voltage_band": [a,b], "J_prime_min": float(slope.lo.min()), "regime": regime}
        if regime == "stable":
            certificate["min_D3"]=require_positive(data.third_hurwitz)
        elif regime == "unstable":
            certificate["max_D3"]=require_negative(data.third_hurwitz)
        else:
            slope_D3=coefficient(data.third_hurwitz,1)
            if regime == "Hopf increasing" and np.all(slope_D3.lo>0):
                certificate["min_D3_prime"]=float(slope_D3.lo.min())
            elif regime == "Hopf decreasing" and np.all(slope_D3.hi<0):
                certificate["max_D3_prime"]=float(slope_D3.hi.max())
            else:
                raise ArithmeticError(f"Hopf transversality failed across [{a}, {b}]")
        return certificate


    def sign_at(x):
        result=coefficient(model(thin(x),1).third_hurwitz)
        if result.lo[0]>0:
            return 1
        if result.hi[0]<0:
            return -1
        return 0


    def bracket_hopf(left,right,first_sign):
        assert sign_at(left)==first_sign and sign_at(right)==-first_sign
        for _ in range(50):
            mid=(left+right)/2
            sign=sign_at(mid)
            if sign==first_sign:
                left=mid
            elif sign==-first_sign:
                right=mid
            else:
                break
        assert 0<right-left<2**-30
        data=model(enclosure(left,right),3)
        omega,L1=lyapunov(data)
        assert first_sign*L1.lo[0]>0 and first_sign*L1.hi[0]>0
        current = endpoints(coefficient(data.current))
        expected = ("9.775437994","9.775437997") if first_sign==1 else ("154.522433664","154.522433668")
        expected_lo, expected_hi = map(F,expected)
        assert expected_lo < F.from_float(current[0]) <= F.from_float(current[1]) < expected_hi
        return {
            "voltage": [left,right],
            "current": current,
            "angular_frequency": endpoints(omega),
            "first_lyapunov": endpoints(L1),
            "voltage_derivative_D3": endpoints(coefficient(data.third_hurwitz,1)),
            "current_derivative": endpoints(coefficient(data.current,1)),
        }


    def main():
        if not __debug__:
            raise RuntimeError("run with Python assertions enabled")
        print(json.dumps({"tail_positive_feedback_bounds": tail_bounds()}))
        bands=[(-40,5.25,"stable"),(5.25,5.5,"Hopf decreasing"),
               (5.5,21.75,"unstable"),(21.75,22.25,"Hopf increasing"),(22.25,115,"stable")]
        certificates=[certify_band(*band) for band in bands]
        for record in certificates:
            print(json.dumps(record))
        print(json.dumps({"lower_hopf":bracket_hopf(5.25,5.5,1)}))
        print(json.dumps({"upper_hopf":bracket_hopf(21.75,22.25,-1)}))



    main()



import base64
import lzma
from itertools import combinations, permutations


class PeriodicJet:
    __slots__=("x","dx")

    def __init__(self,x,dx=0):
        self.x,self.dx=interval(x),interval(dx)

    def __add__(self,other):
        if not isinstance(other,PeriodicJet):
            return PeriodicJet(self.x+other,self.dx)
        return PeriodicJet(self.x+other.x,self.dx+other.dx)

    __radd__=__add__

    def __neg__(self):
        return PeriodicJet(-self.x,-self.dx)

    def __sub__(self,other):
        return self+-other

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        if not isinstance(other,PeriodicJet):
            return PeriodicJet(self.x*other,self.dx*other)
        return PeriodicJet(self.x*other.x,self.x*other.dx+self.dx*other.x)

    __rmul__=__mul__

    def lift(self,value,first):
        return PeriodicJet(value,first*self.dx)

    def recip(self):
        inv=self.x.reciprocal()
        return self.lift(inv,-inv*inv)

    def __truediv__(self,other):
        return self*(other.recip() if isinstance(other,PeriodicJet) else interval(other).reciprocal())


class PeriodicSeries:
    """A lazy power series whose nodes cache every calculated coefficient."""

    def __init__(self, coefficient=None, initials=()):
        self.coefficient = coefficient
        self.values = list(initials)

    def __getitem__(self, k):
        while k >= len(self.values):
            self.values.append(self.coefficient(len(self.values)))
        return self.values[k]

    def append(self, value):
        self.values.append(value)

    def __add__(self, other):
        if isinstance(other, PeriodicSeries):
            return PeriodicSeries(lambda k: self[k] + other[k])
        return PeriodicSeries(lambda k: self[k] + other if k == 0 else self[k])

    __radd__ = __add__

    def __neg__(self):
        return PeriodicSeries(lambda k: -self[k])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, PeriodicSeries):
            return PeriodicSeries(lambda k: sum(self[j] * other[k-j] for j in range(k+1)))
        return PeriodicSeries(lambda k: self[k] * other)

    __rmul__ = __mul__

    def recip(self):
        zero = self[0].recip()
        out = PeriodicSeries(lambda k: -(sum(self[j] * out[k-j] for j in range(1, k+1)) * zero),
                     [zero])
        return out

    def exp(self):
        c0 = exp(self[0].x)
        out = PeriodicSeries(
            lambda k: sum(self[j] * out[k-j] * j for j in range(1, k+1)) / k,
            [self[0].lift(c0, c0)],
        )
        return out

    def exprel(self, order):
        initial = self[0]
        ranges = exprel_coefficients(initial.x, order + 1)
        seq = [initial.lift(ranges[k], (k+1)*ranges[k+1])
               for k in range(order+1)]
        if not order:
            return PeriodicSeries(initials=[seq[0]])
        powers = [None, self]
        for j in range(2, order+1):
            source = powers[-1]
            def term(k, source=source, j=j):
                return sum(self[i] * source[k-i] for i in range(1, k-j+2))
            powers.append(PeriodicSeries(lambda k, r=term, j=j: r(k) if k >= j else PeriodicJet(0)))
        return PeriodicSeries(lambda k: sum(powers[j][k] * seq[j] for j in range(1, k+1)), [seq[0]])


def periodic_psi_series(periodic_series,order):
    first=periodic_series[0].x
    if np.all((first.lo >= .5) | (first.hi <= -.5)):
        return periodic_series*(periodic_series.exp()-1).recip()
    return periodic_series.exprel(order).recip()


def periodic_series(box, order, direction=None):
    n = len(box.lo)
    if direction is None:
        initial_derivative = np.eye(6)
        data = [PeriodicJet(box[:, i:i+1], np.broadcast_to(initial_derivative[i], (n, 6)))
                for i in range(6)]
    else:
        data = [PeriodicJet(box[:, i:i+1], direction[:, i:i+1]) for i in range(6)]
    states=[PeriodicSeries(initials=[jet]) for jet in data[:4]]
    volts,m,ngate,hgate=states
    current=PeriodicSeries(initials=[data[4]],coefficient=lambda k: PeriodicJet(0))
    period=PeriodicSeries(initials=[data[5]],coefficient=lambda k: PeriodicJet(0))
    u=volts*100
    am=periodic_psi_series((25-u)*q(1,10),order)
    an=periodic_psi_series((10-u)*q(1,10),order)*q(1,10)
    bm=(u*q(-1,18)).exp()*4
    bn=(u*q(-1,80)).exp()*q(1,8)
    ah=(u*q(-1,20)).exp()*q(7,100)
    bh=(((30-u)*q(1,10)).exp()+1).recip()
    effective=current+q(31839,10000)
    m2,n2=m*m,ngate*ngate
    voltage=(-(m2*m*hgate*(u-115)*120)-n2*n2*(u+12)*36-u*q(3,10)+effective)*q(1,100)
    rhs=[field*period for field in [voltage,am-(am+bm)*m,an-(an+bn)*ngate,ah-(ah+bh)*hgate]]
    for k in range(order):
        for state, field in zip(states,rhs):
            state.append(field[k]/(k+1))
    values=[]
    variational=[]
    for k in range(order+1):
        jet=[state[k] for state in states]
        values.append(stack([a.x[:,0] for a in jet],axis=1))
        variational.append(stack([a.dx for a in jet],axis=1))
    return values,variational


def periodic_step(x, steps, order, *, print_widths=False, direction=None):
    h = Interval(steps[:, None])
    times = Interval(np.zeros_like(h.lo), h.hi)
    end_multiplier = power(h, order+1)
    range_multiplier = power(times, order+1)
    coefficients, derivative = periodic_series(x, order, direction)
    base = horner(coefficients, times)
    rough = inflate(base, 0.25, 2**-24)
    for _ in range(4):
        y = Interval(
            np.column_stack((rough.lo, x.lo[:, 4:])),
            np.column_stack((rough.hi, x.hi[:, 4:])),
        )
        coarse_coefficients, coarse_derivatives = periodic_series(y, order+1)
        enclosure = base + range_multiplier * coarse_coefficients[-1]
        if not enclosure.finite():
            raise ArithmeticError("nonfinite enclosure")
        if np.all(rough.strict_contains(enclosure)):
            break
        failing = np.flatnonzero(~np.all(rough.strict_contains(enclosure), axis=1))
        if print_widths:
            print("rough enclosure failed at", failing.tolist(), flush=True)
        rough = inflate(hull(rough, enclosure), 0.125, 2**-24)
    else:
        raise ArithmeticError("could not enclose a time segment")

    result = horner(coefficients, h) + end_multiplier * coarse_coefficients[-1]
    norm = np.max(sum_upper(coarse_derivatives[1].magnitude(), axis=2), axis=1)
    flow_bound = exp(Interval(norm) * Interval(steps)).hi
    remainder_norm = sum_upper(coarse_derivatives[-1].magnitude(), axis=2)
    remainder = up(up(end_multiplier.hi * remainder_norm) * flow_bound[:, None])
    if direction is not None:
        extent = np.max(direction.magnitude(), axis=1)
        remainder = up(remainder * extent[:, None])
    derivative_enclosure = horner(derivative, Interval(steps[:, None, None]))
    derivative_enclosure = derivative_enclosure + Interval(-remainder[:, :, None], remainder[:, :, None])
    if not result.finite() or not derivative_enclosure.finite():
        raise ArithmeticError("nonfinite Taylor flow")
    if print_widths:
        print("Taylor value remainder", np.max((end_multiplier * coarse_coefficients[-1]).magnitude()))
        print("Taylor derivative remainder", np.max(remainder))
        print("Largest rough state width", np.max(rough.hi - rough.lo))
    return result, derivative_enclosure, rough, coarse_coefficients[1]


def periodic_augmented_series(box, order):
    """Expects columns (u/100,m,n,h,u_T/100,m_T,n_T,h_T,J,T,J_T)."""
    if box.lo.shape[1] != 11:
        raise ValueError("expected eleven coordinates")
    dimensions = box.lo.shape[1]
    states = [
        Series(initials=[Jet(box[:, i:i+1], box[:, i+4:i+5],
                             units(i, dimensions, box), units(i+4, dimensions, box))])
        for i in range(4)
    ]
    a, m, n, h = states
    J = Jet(box[:, 8:9], box[:, 10:11], units(8, dimensions, box), units(10, dimensions, box))
    ratio = Jet(box[:, 9:10], 1, units(9, dimensions, box)) / 20
    u = a * 100
    an = ((10 - u) * q(1, 10)).exprel(order).recip() * q(1, 10)
    am = ((25 - u) * q(1, 10)).exprel(order).recip()
    bn = (u * q(-1, 80)).exp() * q(1, 8)
    bm = (u * q(-1, 18)).exp() * 4
    ah = (u * q(-1, 20)).exp() * q(7, 100)
    bh = (((30 - u) * q(1, 10)).exp() + 1).recip()
    m2, n2 = m*m, n*n
    u_rhs = (-(m2*m*h*(u-115)*120) - n2*n2*(u+12)*36 - (u-q(10613, 1000))*q(3, 10) + J)
    rhs = [
        u_rhs * q(1, 100) * ratio,
        (am - (am+bm)*m) * ratio,
        (an - (an+bn)*n) * ratio,
        (ah - (ah+bh)*h) * ratio,
    ]
    for k in range(order):
        for state, field in zip(states, rhs):
            state.append(field[k] / (k+1))
    values = []
    derivatives = []
    for k in range(order+1):
        jet = [state[k] for state in states]
        values.append(stack([v.x[:, 0] for v in jet] + [v.u[:, 0] for v in jet], axis=1))
        derivatives.append(stack([v.dx for v in jet] + [v.du for v in jet], axis=1))
    return values, derivatives


def intermediate_inverse_errors(preconditioner, a, b, values, *, report=False):
    """Enclose R*values and bound ||I-R*D|| with no unvalidated matrix products."""
    m, d = preconditioner.m, preconditioner.d
    fixed = preconditioner.fixed
    contractions = []
    residuals = []
    for i, rows in enumerate(preconditioner.blocks()):
        r = Interval(rows.reshape(d, m, d).transpose(1, 0, 2))
        target = sum_interval(matvec(r, values), axis=0)
        residuals.append(target)

        if not target.finite():
            raise ArithmeticError("nonfinite preconditioned defect")
        shift = Interval(np.roll(r.lo, 1, axis=0))
        product = matmul(r, a) - shift
        parameter_columns = sum_interval(matmul(r, b), axis=0)
        error_lo = product.lo.copy()
        error_hi = product.hi.copy()
        error_lo[0][:, fixed] = parameter_columns.lo
        error_hi[0][:, fixed] = parameter_columns.hi
        error_lo[i] = down(error_lo[i] - preconditioner.unit)
        error_hi[i] = up(error_hi[i] - preconditioner.unit)
        remainder = Interval(error_lo,error_hi)
        if not remainder.finite():
            raise ArithmeticError("nonfinite preconditioned derivative")
        abs_error = remainder.magnitude()
        contractions.extend(sum_upper(sum_upper(abs_error, axis=2), axis=0))
    applied = Interval(np.stack([x.lo for x in residuals]), np.stack([x.hi for x in residuals]))
    if report:
        return max(contractions), applied, contractions[0]
    return max(contractions), applied


def periodic_augmented_step(x, steps, order, *, print_widths=False):
    h = Interval(steps[:, None])
    times = Interval(np.zeros_like(h.lo), h.hi)
    end_multiplier = power(h, order+1)
    range_multiplier = power(times, order+1)
    coefficients, derivative = periodic_augmented_series(x, order)
    base = horner(coefficients, times)
    rough = inflate(base, 0.25, 2**-24)
    for _ in range(4):
        y = Interval(
            np.column_stack((rough.lo, x.lo[:, 8:])),
            np.column_stack((rough.hi, x.hi[:, 8:])),
        )
        coarse_coefficients, coarse_derivatives = periodic_augmented_series(y, order+1)
        enclosure = base + range_multiplier * coarse_coefficients[-1]
        if not enclosure.finite():
            raise ArithmeticError("nonfinite enclosure")
        if np.all(rough.strict_contains(enclosure)):
            break
        failing = np.flatnonzero(~np.all(rough.strict_contains(enclosure), axis=1))
        if print_widths:
            print("rough enclosure failed at", failing.tolist(), flush=True)
        rough = inflate(hull(rough, enclosure), 0.125, 2**-24)
    else:
        raise ArithmeticError("could not enclose a time segment")

    result = horner(coefficients, h) + end_multiplier * coarse_coefficients[-1]
    norm = np.max(sum_upper(coarse_derivatives[1].magnitude(), axis=2), axis=1)
    flow_bound = exp(Interval(norm) * Interval(steps)).hi
    remainder_norm = sum_upper(coarse_derivatives[-1].magnitude(), axis=2)
    remainder = up(up(end_multiplier.hi * remainder_norm) * flow_bound[:, None])
    derivative_enclosure = horner(derivative, Interval(steps[:, None, None]))
    derivative_enclosure = derivative_enclosure + Interval(-remainder[:, :, None], remainder[:, :, None])
    if not result.finite() or not derivative_enclosure.finite():
        raise ArithmeticError("nonfinite Taylor flow")
    if print_widths:
        print("Taylor value remainder", np.max((end_multiplier * coarse_coefficients[-1]).magnitude()))
        print("Taylor derivative remainder", np.max(remainder))
        print("Largest rough state width", np.max(rough.hi - rough.lo))
    return result, derivative_enclosure, rough, coarse_coefficients[1]


def periodic_signed_perm(perm):
    return (-1)**sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])


def exact_period_interval(left,right):
    left,right=Fraction(left),Fraction(right)
    a,b=q(left.numerator,left.denominator),q(right.numerator,right.denominator)
    return Interval(a.lo,b.hi)


def constrain(data, fixed_period, phase):
    data.lo[0, 0] = data.hi[0, 0] = phase
    data.lo[:, 5] = fixed_period.lo
    data.hi[:, 5] = fixed_period.hi
    return data


def periodic_monodromy(step_matrices):
    """Validate the entire forward linear solve without interval wrapping."""
    center = step_matrices.center()
    dimension = step_matrices.lo.shape[-1]
    points = [np.eye(dimension)]
    for step in center:
        points.append(step @ points[-1])
    points = np.array(points)
    residual = matmul(step_matrices, Interval(points[:-1])) - points[1:]
    weights = np.zeros((len(center), dimension, dimension))
    errors_lo = np.empty_like(weights)
    errors_hi = np.empty_like(weights)
    for i, step in enumerate(center):
        weights[:i] = step @ weights[:i]
        weights[i] = np.eye(dimension)
        action = sum_interval(matmul(Interval(weights[:i+1]), residual[:i+1]), axis=0)
        product_error = Interval(weights[:i]) - matmul(
            Interval(weights[1:i+1]), step_matrices[1:i+1]
        )
        # The linear system for the variational error is strictly causal.
        # Propagating componentwise error bounds requires no norm contraction.
        earlier = Interval(errors_lo[:i], errors_hi[:i])
        error = action - sum_interval(matmul(product_error, earlier), axis=0)
        if not error.finite():
            raise ArithmeticError("nonfinite variational error recurrence")
        errors_lo[i], errors_hi[i] = error.lo, error.hi
    return Interval(points[-1]) + error


def exterior_third_trace(matrices):
    triples=list(combinations(range(4),3))
    lo,hi=np.empty_like(matrices.lo),np.empty_like(matrices.hi)
    for i,rows in enumerate(triples):
        for j,cols in enumerate(triples):
            det=sum(
                periodic_signed_perm(p)*matrices[:,rows[0],cols[p[0]]] *
                matrices[:,rows[1],cols[p[1]]] * matrices[:,rows[2],cols[p[2]]]
                for p in permutations(range(3))
            )
            lo[:,i,j],hi[:,i,j]=det.lo,det.hi
    product=periodic_monodromy(Interval(lo,hi))
    return sum(product[i,i] for i in range(4))


class PeriodicCyclicPreconditioner:
    """Produce exact binary64 rows of an approximate inverse, one node at a time."""

    def __init__(self, a, b, fixed):
        self.a, self.b = a, b
        self.m, self.d, _ = a.shape
        self.fixed = list(fixed)
        self.free = [j for j in range(self.d) if j not in self.fixed]
        self.width = self.d*self.m
        self.unit = np.eye(self.d)
        self.start = self.unit.copy()
        self.start[:, self.fixed] = 0
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            sensitivity, residual = self.advance(sensitivity, residual, j)
        self.root = np.linalg.solve(sensitivity - self.start, -residual)

    def zero(self):
        return np.zeros((self.d, self.width))

    def advance(self, sensitivity, residual, j):
        sensitivity = self.a[j] @ sensitivity
        sensitivity[:, self.fixed] += self.b[j]
        with np.errstate(all="ignore"):
            residual = self.a[j] @ residual
        residual[:, self.d*j:self.d*(j+1)] -= self.unit
        return sensitivity, residual

    def blocks(self):
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            with np.errstate(all="ignore"):
                rows = sensitivity @ self.root + residual
            if not np.all(np.isfinite(rows)):
                raise ArithmeticError("nonfinite proposed preconditioner rows")
            if j == 0:
                rows[self.fixed] = self.root[self.fixed]
            yield rows
            sensitivity, residual = self.advance(sensitivity, residual, j)

    def solve(self, rhs):
        return np.concatenate([rows @ rhs.ravel() for rows in self.blocks()])


def augmented_derivative(period,tube,tangent,steps,order,scale,errors,
                         uniform_tangent_error,contraction):
    tangent_slack = up(contraction * uniform_tangent_error)
    tangent_box = errors + Interval(-tangent_slack, tangent_slack)
    orbit_tangent = Interval(tangent[:, :4]) + tangent_box
    orbit_tangent.lo[0, 0] = orbit_tangent.hi[0, 0] = 0
    current_tangent = Interval(tangent[0, 4]) + scale*tangent_box[0, 0]
    physical_period = period * 20
    m = len(steps)
    augmented = Interval(
        np.column_stack((tube.lo[:, :4], orbit_tangent.lo, tube.lo[:, 4],
                         np.full(m, physical_period.lo), np.full(m, current_tangent.lo))),
        np.column_stack((tube.hi[:, :4], orbit_tangent.hi, tube.hi[:, 4],
                         np.full(m, physical_period.hi), np.full(m, current_tangent.hi))),
    )
    _, derivative, _, _ = periodic_augmented_step(augmented, steps, order)
    return orbit_tangent,current_tangent,derivative


def intermediate_curvature(anchor, period, data, tube, tangent, steps,
                                  radius, order, scale, slope, errors,
                                  uniform_tangent_error, contraction, orientation,
                                  preconditioner, jac_nodes, jac_current, curvature_sign):
    if orientation != 1 or anchor is not None:
        raise ArithmeticError("unexpected orientation or anchor for the intermediate fold")
    orbit_tangent, current_tangent, derivative = augmented_derivative(
        period,tube,tangent,steps,order,scale,errors,uniform_tangent_error,contraction)
    second = (matvec(derivative[:, 4:8, :4], orbit_tangent) +
              derivative[:, 4:8, 8] * current_tangent + derivative[:, 4:8, 9])
    rhs = -second
    approximate = preconditioner.solve(rhs.center()).reshape(-1, 4)
    nodes = approximate.copy()
    nodes[0, 0] = 0
    residual = rhs - (
        matvec(jac_nodes, Interval(nodes)) + jac_current[:, :, 0]*approximate[0, 0] -
        np.roll(nodes, -1, axis=0)
    )
    _, error, row = intermediate_inverse_errors(preconditioner, jac_nodes, jac_current, residual, report=True)
    uniform = (Interval(np.max(error.magnitude())) / (1 - Interval(contraction))).hi
    slack = up(row * uniform)
    curvature = scale * (Interval(approximate[0, 0]) + error[0, 0] + Interval(-slack, slack))
    if not curvature.finite() or (curvature_sign * curvature).lo <= 0:
        raise ArithmeticError(f"strict convexity not verified: [{curvature.lo}, {curvature.hi}]")
    return [float(curvature.lo), float(curvature.hi)]


def intermediate_check(low, high, data, tangent, steps, radius, order, scale, *, anchor=None, convex=False, test_multiplier=None, curvature_sign=1):
    if scale <= 0 or scale & (scale - 1):
        raise ValueError("current scale must be a positive power of two")
    period = exact_period_interval(Fraction(low) / 20, Fraction(high) / 20)
    delta = period - Interval(data[0, 5])
    slope = Interval(tangent) * 20
    slope.lo[:, 5] = slope.hi[:, 5] = 1
    slim = Interval(data)
    center_flow, center_deriv, _, _ = periodic_step(slim, steps, order)
    radii = np.full(data.shape[-1], radius)
    radii[4] *= scale
    phase = data[0, 0]
    tube = constrain(as_box(data, radii) + slope * delta, period, phase)
    period_direction = Interval(tangent.copy(), tangent.copy())
    period_direction.lo[:, 5] = q(1, 20).lo
    period_direction.hi[:, 5] = q(1, 20).hi
    _, deriv, ranges, velocities = periodic_step(tube, steps, order)
    _, full_directional, _, _ = periodic_step(tube, steps, order, direction=period_direction)
    curve = constrain(slim + slope * delta, period, phase)
    _, curve_directional, _, _ = periodic_step(curve, steps, order, direction=slope)
    preconditioner = PeriodicCyclicPreconditioner(
        center_deriv[:, :, :4].center(), (center_deriv[:, :, 4:5] * scale).center(), [0],
    )
    jac_nodes = hull(deriv[:, :, :4], Interval(preconditioner.a))
    jac_current = hull(deriv[:, :, 4:5] * scale, Interval(preconditioner.b))
    residual0 = center_flow - np.roll(data[:, :4], -1, axis=0)
    next_slope = Interval(np.roll(slope.lo[:, :4], -1, axis=0),
                          np.roll(slope.hi[:, :4], -1, axis=0))
    residual_slope = curve_directional[:, :, 0] - next_slope
    residual = residual0 + residual_slope * delta
    krawczyk_norm, applied, enclosure_row = intermediate_inverse_errors(
        preconditioner, jac_nodes, jac_current, residual, report=True,
    )
    correction = float(up(np.max(applied.magnitude()) + up(radius * krawczyk_norm)))
    if not np.isfinite(correction) or not np.isfinite(krawczyk_norm) or correction >= radius or krawczyk_norm >= 1:
        raise ArithmeticError(f"period-family inclusion failed: {correction:.6g} versus {radius:.6g}; norm {krawczyk_norm:.6g}")
    inverse_row = next(preconditioner.blocks())[0].reshape(-1, 4)
    slope_mismatch = Interval(np.roll(tangent[:, :4], -1, axis=0)) - full_directional[:, :, 0]
    _, derivative_error, current_row = intermediate_inverse_errors(
        preconditioner, jac_nodes, jac_current, slope_mismatch, report=True,
    )
    uniform_error = (Interval(np.max(derivative_error.magnitude())) /
                     (1 - Interval(krawczyk_norm))).hi
    signed_radius = up(current_row * uniform_error)
    current_slope = Interval(tangent[0, 4]) + scale * (
        derivative_error[0, 0] + Interval(-signed_radius, signed_radius)
    )
    orientation = intermediate_orientation(preconditioner)
    # Eliminating the intermediate nodes gives the fixed-time border with
    # parameter column first. Cramer's rule gives sign p(1)=sign(J' det S).
    phase_velocity = periodic_series(tube[:1],1)[0][1][0,0]
    if phase_velocity.lo <= 0 or orientation != 1:
        raise ArithmeticError("incorrect signed orientation on the intermediate branch")
    if not np.all((tube.lo[0,1:4]>0)&(tube.hi[0,1:4]<1)):
        raise ArithmeticError("initial gate values leave the invariant open cube")
    determinant = exp(-q(3,10)*period*20).hi
    quadratic = exterior_third_trace(deriv[:,:,:4]) - Interval(0,determinant)
    if quadratic.lo <= 1+2*determinant:
        raise ArithmeticError(f"could not isolate the simple neutral and other multipliers: {quadratic.lo}")
    possible = np.all((ranges.lo <= tube.hi[0,:4]) & (ranges.hi >= tube.lo[0,:4]),axis=1)
    if not possible[0] or not possible[-1] or np.any(velocities.lo[possible,0]<=0):
        raise ArithmeticError("could not certify positive section velocity near a possible first return")
    if np.count_nonzero(possible & ~np.roll(possible,1))!=1:
        raise ArithmeticError("could not rule out an earlier return to the initial state")
    margins = {"b": [float(quadratic.lo), float(quadratic.hi)],
               "minus_c_upper": float(determinant),
               "possible_return_segments": np.flatnonzero(possible).tolist(),
               "voltage_enclosure_mV": [float(down(100*np.min(ranges.lo[:,0]))),
                                        float(up(100*np.max(ranges.hi[:,0])))]}
    orbit_displacement = min(radius, (Interval(np.max(applied.magnitude())) /
                                      (1 - Interval(krawczyk_norm))).hi)
    endpoint_error = up(orbit_displacement * enclosure_row)

    def endpoint(total_period, refine=False):
        k = exact_period_interval(Fraction(total_period) / 20, Fraction(total_period) / 20)
        dx = k - Interval(data[0, 5])
        if refine:
            at_end = constrain(slim + slope * dx, k, phase)
            end_flow, _, _, _ = periodic_step(at_end, steps, order)
            next_lo = np.roll(at_end.lo[:, :4], -1, axis=0)
            next_hi = np.roll(at_end.hi[:, :4], -1, axis=0)
            residual_at_endpoint = end_flow - Interval(next_lo, next_hi)
        else:
            residual_at_endpoint = residual0 + residual_slope * dx
        preconditioned_j = sum_interval(
            sum_interval(Interval(inverse_row) * residual_at_endpoint, axis=1),
        )
        current = Interval(data[0, 4]) + slope[0, 4] * dx
        current = current + (Interval(-endpoint_error, endpoint_error) - preconditioned_j) * scale
        return [float(current.lo), float(current.hi)]

    current_left = endpoint(low)
    current_right = endpoint(high)
    guaranteed = current_left[0] - current_right[1]
    predicted = (float(Fraction(high) - Fraction(low))) * abs(tangent[0, 4])
    if convex or guaranteed < 0.8 * predicted:
        current_left, current_right = endpoint(low, True), endpoint(high, True)
    curvature = None
    if convex:
        curvature = intermediate_curvature(
            anchor, period, data, tube, tangent, steps, radius, order, scale,
            slope, derivative_error, uniform_error, krawczyk_norm,
            orientation, preconditioner, jac_nodes, jac_current, curvature_sign,
        )
    return {
        "curvature": curvature, "orbit_displacement": float(orbit_displacement),
        "period_interval": [str(low), str(high)],
        "left_current": current_left, "right_current": current_right,
        "current_slope": [float(current_slope.lo), float(current_slope.hi)],
        "inclusion_radius": radius, "inclusion_error": correction,
        "krawczyk_norm": float(krawczyk_norm), "schur_margins": margins,
        "orientation": orientation,
    }


INTERMEDIATE_JOBS = [('334271/20000', '167137/10000', 2e-07, True), ('1671367/100000', '835691/50000', 2e-07, True), ('1671379/100000', '835697/50000', 2e-07, True), ('1671391/100000', '334281/20000', 2e-07, True), ('334271/20000', '334271/20000', 4e-09, False), ('334281/20000', '334281/20000', 4e-09, False)]


INTERMEDIATE_SEEDS = (
    '{Wp48S^xk9=GL@E0stWa761SMbT8$j<G{bZm|Xxgum>aLrH~|6Ap5mz<s{6MUFHHfEVIP>)G6kTz9PW7n%_RXWBQ$k@;k_V;'
    'rQ(HXeaAG_votZXtyq9<&4ZRMQtlP-+~gRjFtCXEw;ax{BotXe>dWqYRNlF^q{(9d&Z>#FCm<KAK04GCoGc-'
    'KfivIF*qrXS4wmbE=O->awFQclH%JGi(F(j{X!m#<W2kPw3(f4$zrDtgV|FUg{*T#@&5d{_w!k>j^*3nI_e-fP*TC5AN_5gg'
    'kJf|cps#d&wmgCt4msnHF^>fkGzRkf6-`-S2m}01k3ubf9ur8=<34|Y|BOYysqyyjp-$yFzBkVVMt`e6dk<a(PuV2`WkE-'
    '$HUZ1E1Y3AM<K6?pl+^z0?)zyP@R~7<QWp(?)PTKRD^*oet-PQYfsq9LCfR`*LZ<zqq^pJR@e%&Tw#kWqywqunDi<w6-'
    'i;l>&JHG%SdpT#?tSCC0S}jpJ5q6?!^s2BuKy{siQ_r7c<|cBFc-+3_PL8G?(jP1(QsUT-'
    'y4{8v&l3+KS#7>_XRJvkiJ>#~$x1-'
    'UzL92&xsOjaJh)g=HDwEOsRSgo&HF_wNXx>h4IzozC2|S%E8ixoty$QC^Zs6i6#lPLo&aVLE>FV$id^TMT5Muxzgzv{JiNsb'
    '1$r_Xmml`+6XtWMZJI6NUQ6cw*gczIl>5My<+F`lajL@8BL?Hq5e2h}V20u<yvB1P=ua86z|DyN=q`<k-'
    'Vwn=04{m?ikeTL=okL#vTh-'
    'TvM@0!XHZ;X4>o+I@VLFr|)vQ_5aoMbXn~-(CSBxw<9u<VPcP_lQwi755QaX<1ySygl8&4$)#}Zj_PKLg5QtpmsiV*$zv-je'
    '6AP6}n!w70i>f5R)r<*=ZULMYxkM-'
    'B{Mr$!8+iKUdj&2A2AdxX^?05xZ$JDGsy>(3e{}!GmZrZcVC3(RP6x+kE@;of;ECjQ)8d+Kd7xXNqXU>SN@OH3x@Na9c?0`*'
    'YA3Rgf&_A&K47P9Cj8ZSt1%HpWlqDHdQqq9QqdZ`ERJO5Xldyr@k<l0glTOkD1LUZ!rEpb#5A)$=wv2XPJLV<8j@SO=}Z(@#'
    '#t-gc!ML7MS0^d-3YqKgb1(GZJl^$ah>FE6;dgaL%z>-6#$$y{Tf)kZxie2ls=tP7=>CD6C-'
    '?SPK(dJP_f+KkjqD~5=$&luV^>rA!DJnla?q>$Wl`W>%1%_n4m7>|~K>nz#v)R$nL+k7h})9xttB(z*?B4UwPfd&;!?k+q+f'
    'U&eB$E8SjNf!N4eah_JNp~i`!k>#j6d?C^yoE)-'
    'jUjgCLEbj5qcb=1s2)A$syI&Ebj=?EwFaph%NW|kETdN0)&@9@c1d?3dM$bx{pi`|i0RXkQmSxH9PfzIv5f41r6t9nC{W}kb'
    'kWJy!U+{8r(<`h)5jMA+}4ss@7eDg?L2`*+~B9}&W%8TsqqU!(?ph}_X4|?KFe3*G6C9V&c>{&wQwtsOM_l?3E_iBX$%<jNi'
    '*V=)|tD%EC`Y;l6bJRhaL}YD6{I&6O1o7l&As=lyCl_Zo)I!@74drMj1+fj(%dbid}!&dMMCr_;@=p+sK9RB5*onZsvMm5u|'
    'ZDli|4z%#sPGOetkqQ_={pGNu0-ogx4xDdyz-5R;;w^!Olj9-'
    'FQEPgOU!UF*A3*L=LoQkgO6#BYgsgO~Ov<&g^CiL&1MJ|L6}CE#zg+)+qwKwb3}JJjDIiNx{Cfaz0+b|@TpaJ@h}$IvmFLR2'
    'sh@ajqmoJ>uD^{RHViK7k;M>tHNsCNRE`KY_J=1+0GmWi!qD6}_n=2hH-=NA1nys38Z=en?_Y*M+3@-'
    'z!hRsPtdm!jzR>j8$r$d7Rzd%gs(*bK}V@YUHGNboK;7f#MQd@K>8jgiA@$Jl6rsAOEz9U}{@@$^l$A5n&z;;S;A?2W=D-'
    'D)Je0Baj5(FrGc8*^nJzM#TnZ-GZD7ggJgfySdRprs1jM(y&WN!_P+tTAq_kmjhomJaBGiWPOsepm6XiXBfN?D*1SKqe7Of)'
    '4Z2(-'
    'BnJms($<2XRU*j7?{BGW5T)GM`z*oGNU!4oxyD!NrbMZS56`t79%Y+Zj`L<EQYhon61yasRN&h_^rAhBjN%$s@D<KJtEJf0a'
    '+jHD<59e-L1FWMh(|19s{3_57woioY@LXG-<)W4=|~_5Oorr}5j9ROl(8_(C#8{NJd#-9)1-'
    'v8n0+NPX2s4ZNt&0YO{X0^nk55mRUPK6?!>GA7a-p>jSY4GoYTSn-'
    'VKeqrnKffxCalq9C=RKP%BKLv_BWS9m`kHQ->#E{W*-atidE3^vH4PQQ-qp))(t0lL}_fJ6^n_<3a3J?k|!6&S*5uSQU<y-'
    'V$s(73yok2_bQx$7<Vwb3EXMyw}odD<1REt!Dmhg&5@1O>UHzmJEgh%Wv9Tb1#N%4{tskFLg#`7#q2RUCbAKq@*#6VRoyu(8'
    'VTf}ox%f55~&u;j?Fnf+?M+AXGbenas__gR0X!k~(__SZ?nxXKwc__+6-3&+VrQv{MN&$qrcimW|Uj-wjr4{5<JvXO_zoq<b'
    'v3*Lqk)eFOyKIU#L=8601Iy5|KiiAmhpIj~eLLF!7a&sKP!BM=gsOy*#Y%M0q#Y-<T}gSJVzHRfNg(wP(liro*D^@7x-'
    'FjZ<7-lBL{dWwfl>J!qX0^rwFfSYw271T_t}-'
    'ci%LV{Byg@Ae8Dr^!pG$dv%1#RigOb*nT_iBizPV>Uex2g`s<t|%8ca;CG%4By#Te`(<-'
    'j={(gZtWoV%UUK{d1x6nR*Z?=N!4W$w(`1oBF(?|VlL5U4hgkyaY?p}U&KxZ_Wls%52N)lM5PN#ONJTk$-'
    '{(@hq4GBMX=TtxAZO}bSj^On(+d3t@KMG~ko2npD&<_%(KvsNoUuwLWVXDUj$$fjCpJ44%X1$JOj(%X^qh?f<`85sCvy=dKj'
    'k4Okq?~kF{SfZG)D=6|7(84)u#om;<5ICWAUJL|KD*ik#w5oFM+7!1vDcnuIz@@zQIhIB!VzPsVJXHA@r3*Bv125Jkx#b0-'
    'j5qHs7h&@$oirU=wIuH43!q6Uyg6mK{va|#;I&;N>|A!d%F}m5}(~=_w=U>jYMp04l{65{_Y+W<?bT+Er;GKdYB)QBk&tu(z'
    'xb+wo7XJwbWOgK$a5e?PhAACO=eghaYD{THH9tf#vw-fEwkS(C3fvQ;Cxchq_Q6R;{s9;n;xYf*Cb^{fX)Cf@N7Gd-'
    '59eE{gdjqFJ4<q+YQoV)B^QXQOCiR;OL{TU9H;B_o;#lX>@)@eU}!o-k#eyYoxhjHf(Ua(?(~fC-a+qJ-MR*whv&7Zse?{7`'
    'bf(PcSqQDP(3-UoU^5-%yOOR=H?^n83*=$-'
    '5P1wfJ0X)W&NLBiSQvlwZXboOxJ4^)5mW#dJV=#Jjz>y>cAdiWmJ&Alq^H{JU?Y?9!SR-AMyq-'
    '<uExaSuhy?JC5v*?)xCD82m>A0h1i6o?(;b8aqxIB1J{7~l^bBFPlJMcRY&|}-LtQiU0F{M_P@yF}T$W*Pp03?z-'
    '${U8P$upuv`*Fn!Zd@U02BYh7)tX%r|DcXIj&zJT^xZeoyQKfM@UQGFv#13%4VLm^)Bnf45#MX~(W1iH|1r?-'
    'HI|Wu>k|CFk<+|LKuOu2b}nXyymt@g$UcFa2om!DU~4>_aPA9!(nVPW6nm2xb{r<Q^S~fHj70pkj5gqs|21_HNZ2w6-'
    'C}^V_**S>@*Ga7<+Y_J^sD$c7;y%iDn<6(S^jatKaeh~M{vRbU2I_Y7_B~`3J;>}FpHYhy6?Q@NyfrQO7d&>t4=PzA|ij>0G'
    'UY)Cc7<B#bPDHG#s$@&b3IFVX@<BWuaB^D>~v7@0>LDx(B3o1oc~aG}{6h2}bUbgTQL*^E!*zukp6ZsB!db{_r1H0%{UbSER'
    'F7GN>odDcZy-'
    '^vb8kTC7wvfw*}^JS+Drv=Ij9RheY|BTt6kbQxiF(Clt9+Wo=+=RB`1$jJjMXBKfa%v7_EGp<p(Y_f7@C4`I$FZ52Zeqv_L4'
    'iqc+vbAa<sI8jbS){0(VR+GSlp;5dvMt$H&6VI#^+8WRcW0=UgEl&-'
    '{0N}V<^83oS4E7eu1U^caHb}R6I@Sr_JQkX@;E>La{h4soS!q7R%TTY=a<Ho)(MVqliRmaM(@~ok4q700PC=Epu{gB*M-Us-'
    ')lC0UyPefp<GD)rk4S!!pj!NBB|o}3u2LX-'
    '1&rd%Pt9&7H&+{RAbK)`=J2HtLMz8GP*m2ojknrH#cMFP_KtwX;^)>ou54$rdKh7HmFxL#ICljUXr$~YIl)4yf=#xioSW3?&'
    '0svQ?Q4q-'
    'H49m$SQT5+c4>RBtGXJYxhKgAf=IDJFmsC5SgSa^iY^x7o1@#yyx9K5BSapARFC97EJS&3K1so?gjS3*rBbHX|`SQiW>A|*t'
    'JN@Li3GtA<Hh$MQo2FWA+v|WmatOLOQXBsq9ly1qq-^xSjLlX&r}-M!xqR&M>y#<Y}@1)17-'
    'EDe6`G9@b+i$~uFMU=>V)7UcJGfM9xs59N?!*!^|NYiA87tUpzTbNzuyj2CRObuvd>Mr!FE-'
    'o30mph9@PJ#Zf&?V8D{5|j#lYsOX=k_P)Fj(hrJR#H!80`Uk6#NB}x5%DYuq~1_*YjO_-'
    'N?UKCncBM7h*4I;#2@W?B#!Mk#IrXlEo3zF32TXHLs&P21mqTp3CrK_*CidO&a~_>ykUsg(%4hbd^Ah5Rlq{QwKXMn>m~^b^'
    '{ULBn1~7Rx8O(pkwP<?p}`0<RSS_0%4wEvPd1YN#-KZ$sW9L)#F*dH3jz^mBAsC=dlQO?fT^jTVd|-'
    'yM5E`{<``GXbFP{E2vSW&>*3TnHB!lZA#EO-dgM9bF8O~6v5?;@7&PU<6o7Wt$cDqF+jACf_O~yGWt!M<%o-'
    'VrV$p;i>_ZqCG-0)bJ5IucqCUIK-}RTA5>A{<lPS^>FhA0SdU5NW$>PV8y<S)av!**znQ&YkldLiy-'
    'I)SU0=R95(=Vyz781zu?p%dp^`A@QBPcN<eJ-M~5xxk-'
    'Y@iIIWM{NY&>F!a{V<yz*}c1CXKcdEn=$F}*j{mSK__+GwllQ!6j^86$y2CJzKq8gKQ-uWlqVx2*?VIfPtXl$!Pl?W!!EzJR'
    'z!#z<&-h0;1C^hc*s3yC*Fv)DClt8Xh4z^xlj#7g}%S~Q<W|m?|u}|t9@A3b6h9BKrMo)C__*R6Am%8La_w;3}&-'
    '0%3%CSskeH+`GvxG0e#&cY$02CojpE~ylM-Iq9zHdbn>z$+=4jCnLvXQQm)bm@90jh6l_UoDeesM>jIpeFt^0YA?}I$4+Uj3'
    'CUDo(#HU^0j)4fsJT?+ZaSO@temEvCk3NGmPtPzgSNeu0Vy?+m)%q48<qU=f@avT6I)Rq@_l<S4IJlL8oBZv+Pt^ZNdNvB*d'
    'v_{az?DAV5bJd=*T6ZQDUO>J<w0^}I+KR+dEgYZEzwKOZzxDGAn&6Oa-q;sYt)z#)-'
    '!BYx3@z<HWQ%h5dSMJT_Vo#av{zuU+KWD(qg1!E4?zfNIik?`9K5y)U1vd_E$7370IYH!vI?`B8p{)dIedviuj5!Hzqa0_z|'
    'aEjOqC10A#^^@&3l+GvVEZyVei#wbeo*jn;zX;m%uMuAqI43y97eF1YpQ13xQ@pyF4wKZmW9B;;43z7h2Q*<~Y7DzB#gt83k'
    'u-Pb*|u@eV}%emf`pgw5L<A6KwGq+_=OG+zY$l3a9*_(3dMmsVek-Nz~XYNI*Ul^~t670n+r{~deQ;R|-'
    'E|Bby_y3SAO*A1nU-'
    'a0D)A#)iW2EV}(7KR?G}+f32N;^5Rb`rjrsN>*`Nt_wKbM{dCxGR!gpXI(mH}G&x&>w54~Fg2U*KtVbztfGp_}c8I-'
    '9A(ExZM9V1T*a=j}XVI#5}3fwxTRbp|78$l+7pZlY?##k)pkW>9!i&(Iv!qu;mVID7FYj;Q(<jvJt0?mM22xmk-'
    'p%^Jqm{d;*X9is{xHtUvMW^D&lIpLR$L^N%5t}FR4@oNZmvE(D^trYfD7lj%=Xhz`w7>CzR6x7h6Em&Q$`GY_sodgMCZLdnK'
    'd?{b5>ep!;rttKm`AWoAb3d#YPF+mAK(~~)WA#%U(hi?*lw<+84s3h{@@0BQMe0e#JTJ>8ss#Iuv{&Y=mBjROfL3gc4b~uP8'
    '@(hMP%oOR)ATd=$1L)1%Mk$UQqP-'
    'K(Y4bRzoJ3WtFUE2rx)p_LlZ5+k&t0OWy*;AyoJ9#yW2*F6dDiL8ZD#Mxc3R16`M_B$ix6>NB57xWAnrs7tMEfh2b|`lt9yY'
    '1{5j>Kp^_e6QYLV<KX1$LM;Ys?tdOA?CD+kY!Z$F!m*jdcPs32_kfVX&M1UiZ}(gFbG+MvkeXq+e+e$o*6H5y-'
    '#czFvM6uzn}AYBoMo@2XG(YG%M1vwtmQ$qk5f7h)=mcuzF<|pr9F5P0c`EFZjJMr%1X$S73=0D){utJ93MVOy<MOcI(h!iF<'
    's#ySxf-'
    '&;*e~IBN9T^xlV=5!hhs7ZU*q^$<zB8clI*pi#ck*!<NT^9wnxS00ya|z9Shi1qtq;(<=8IJYHGTX|}4kDZqlq0!J)wbS_VH'
    'bf(darCaoAjK;z?OGrZI`HXZM#!d3FyvO5#XWme0e}Jn_QPQ4vrZUA6RlzT2riteA`ULaj)plp#+N7&{mg%?_1ST^UHiQ5)a'
    '5g=X-@ar1mwm2Y^(wbF^9k?nEE~NK5{BfGF=Tp;-'
    'PDY@4TZPX>NjvhRFbIc`PB)0h;A$>@LkvNf_u<KKS~uzYvNnNlSl&+Pg77abmr5a1nd8bKB%~uok|1chK4E29FNHA5t`{|)a'
    ';Y_dh8}CwohFX{jgam(2xy@&W$eHgU5`hY@zoSlumMXU)5}~QCiPMCoQUOKp%VEQ9{NQq#(OF{Ui3mFFo#)Tt0B)TImXxtCD'
    'FEw<pG)J41L@XKzx2+V|9Csk|^>bh+VJod7#vgFt{$BNNiS6>4uO-'
    'j$S9Wv?i2%TX6yseplAd^NObMG_8f9q6HhgSfeHVN?+DGyw=8!iS6~<9)xbs|T_lB32wUKee5tuTm5h=3_+wR)QM}YE7urSJ'
    'WDZEMMzU%z3LqG@XzJsWgy0_At1BD!D$uj|PpmR(7#LPdG8D*mu-gAH7_R=xfI?^)Y((J|zQl12WMBJ$PVWBymZ)ZNsXx7eO'
    'rT#@%-'
    'GAmrg9eCQi6s^7^pEBvWA?gXC0d;=7miVA=_g^B6;XGXje;lF?`###Es0vDjs9=yR|8X;JQA9WQ{cn_kYuO5w8f?*DCnHrD_'
    '$%JPKn!UEzA|2dK#OY7%!cGp<1d6LbBub^08yTB3t(I|M>R~|q7yZgC)yO94ntlG?WkIvjOVKK|3*2t3bY^<Pt<RY=exThXt'
    '$v}##*pCf^l6)67<ttO=}C24@%1PkwCWa{EuuwB{8>h0`<)LIy;!OUH|Syc8M7-'
    ';mmKNoz<H?&23sW~l)3KBMg@5tdUtexI}BKxeQ3lTt0s`WYvin)YiM?pPC`>>FpcpkET3UNbJ<;GE`T@7C1Oh1EGpplhAG@l'
    'ed0?<wK_CfdrvDF?bfmyKZcOhg%o&9PCW5QX;A`TG3W?^U5>c4kB_mDavd1FZxqAzx_T&LW%&j?1lx~wOq4Agb@y3!YeC$cm'
    'vY8b0t%fUyHP8fxLN5)J}ehpv@?px@3W0{?o2JXRu7{XQP}I^hcJla3BSv;+Pr>6<Eq1jDbB3aT&25EEfP($u(hbHdxB%%iV'
    'TF6-'
    '!E9=F%~%0!cl~te(WzPLicE;xu{NtGX+ej0E|TJIFTXjyRz%+E^tI}EQUpK8iTjQj=1lTEzm8bxlUVla%x!I0DtE>a{5Abrw'
    'C}dwwBp!xnC>tnfZe4GAS}iqR?xyl<K~(xra$qw^pbt8S095-O4Kf74nJo5=KM&&({vo9$^JGY-'
    '8tQDwk2w%EjK8#*jGTDv&Kwq4D^DH8uqa5@UuC5TC0{@8ThF`p;*Q*RGM!!6ca+ep1xElIsp9$%Fw5-NLEg>a2x`mTiX-'
    '6gxVOvMLU+WI(99w|gLMzpIf3|J1}@)PG%*Af`K#xNOmpD}0-'
    'Xh;iYO{0s{F7I{Hnm$Nl*1A(Urs(SH#KvKOvl2CWv_P0MqqFX{>ZEpz%p|H|tenX1J0H^K89!*$7Wv#Jj$g`7AMCjyopo_@l'
    'R2XppE%*n0x2~Dy&qV*yer{1ZKFBQ!zmNi()xs3Hz68>y+R!&ban=0w2QLEC(>K9Ibx{4q0W|!c($e(tHRPfjVU0qN&Oe?##'
    'FAmFLM&H=92DK;n{B$dX7gpF3|%KQ>V6z+C2eN)?rwABn?ZnzzGOV&mb?><=>1RN=NMVfqg#7mWons=(MQ5_<D!IphMg%yj@'
    'MmU0PDj|hyNZApc`{Yoc$;`F>PY5(G#%?521uXjrj{ztuc&SOXilT13jAAZ9t>VmSqN-BHH!tx#VhcMkj#e<^7tEGo?aC%ON'
    'kkq$%&aZF6An1I<-'
    'lUWYS++mT%XiR{{0<$;R$5#y*S@(Jz2CoG$$E4Icm0|~8$Q58f2uT(&AmTz=h7Xw;u7Qynz(wgm4BdfD!(^ysumojjDAY9j$'
    '3V?S6`G@)|KoY#Uw!C*jJRs<vamKTY4s)6Bx&%lC{rc4wM1m^(jn$=G(}1rXL*X*E=<t5d$<JmKd#_Zi<=5g#=DskR9Qpu#o'
    'qQ;6ej#r5exg2q_Mh?FY(=anOqjr0uieGq?JY35A(rw6ZiYiS;`-'
    '9)e7T&?((oKsM$1rDR<5z6jH<CUzjcCl+GNsQ<azeM^VR?WYg9WhqDqo1SM=ksNRUmIBi8&KF2m4fW%}|YE((LfS{ug8U+e4'
    'NCARJnBsm^G2ASzfNp#(;R4gR`j8+IOpGSdMjH%i1hm(Ze?@SjX(v;sM4-'
    'gF+?9ii9D=`bksw~<lhteurABQmul{S{I(f+^d?uF2~FS|lZ1YdXwTTWqS;z{=`Z6%F_w+fgJ{Bflzv+Vu;-'
    'P>J?8VtXU+$?9T4gED17bHtR?WB?xj&qXb7>;-'
    'pg{e~<)KjdU(Y(GAecS?Si=%H<w(!ignroy)r1L$mo<ynBk5MOLkv$kp!b61>MGnF%nR(trB5BgKaj9<>NE|^A)R%WMfYGQD'
    'aVE~-'
    '0Yi&MUA6(yw;Uu_a5$^5+MH=2CPfEf9s3Xc<T${JK%}J4LO4?y<_mmADjV#Bk5G+bPIh$)ORVrS(|_i|ly=abu^E$zGwYdWL'
    'v`<}X-(&3;_(vd`Y)H00n0ZC2gBj2E?DC|aKX`(<$Q5e-`Zn;0M#T(lB(VoXS9s|lB(iYEsmD?l7uQ0IH6_GTfqj~K-'
    ')+FDM_Y36nwUc!hZ>nY7%I23ahWiXK;`NevQG-'
    '0jCJ*qK3YV=?;MwipU$HY0pF9tX@muw_$x0Q}cd~w5!?TO5YrykFgX$LIDehY)U~HKIp^wJq(BdzIv^);MYCp1a=3wM#uM63'
    'S4Ofo5w~!q`L$L6>W=;wRu$I2mhIG_ig~kx#}A#T;{-PJ5mY7yF%jLDP)#M(DDfu)iJ_+p^MJOdFQmq3~|-e@A+c!Si2E+-'
    'k2zWxlpquh=}H};cFAosU`Rd4gR5|eKx`4QMBgEdH=m#w)MygUz7-'
    '7XpEKthOaHP9D&%%7g<VsU)S5E!@o9$bkpPMC9zNi1K*{1F=Eg+%}~$oC`B7o!4La3K|c&!1dn18Vk|S%8@87YEiC@2E{?fj'
    '%g2_)ZRYgxQ%QmO79K+4lRj(_mFXOV$%ddYAq<5J#w8yIav4;lB#*V#Z}W0gA_*Ww5&vf%&6+^)0lG%G_Hh1-'
    'F6%zF!vcd(2kbLAWR>zMLPg!7*@A4|%)9vO%_FS%hP{I&$>1%nnbULS!B}3SP@J-'
    'T0L;BTx}s}bWFYQJVS1(Qbs@00G&<QOC!r~x;CXmyhGETsY=MaL!24K7-5I-'
    '4C8vyL{gc7%ZPbQTHr43*`GqPM)E*WDS0i@6ue_l$1@fwLiDJu;C4ZFsD%xjwDg3&i-4Pg&#;MW-'
    '?N10z*a*zsAR<A2e`VLEO!gJGM?<UI+M<{wg?N|IoK09w_RY(Zh)pqzGE9t9S5E2(pWt~E4oj<UT#Ip=Qzor9(&E1xI0IxvS'
    '<2$FWzmOO9d&O$-v2%6xbx1egDMLo$r2epeG23z)#~voLWD;9N0FrjPEw4@=($b@Bo<@Sx=r8|9zJ5eb1m*4{F;W+Cy_#-'
    'BO&8rViN;o`I`=&6zN$_@-#eip;1d7V464v6KxGCr5PnV)D0^u36I##*3N8wdZQ@34Y9LD{L7>qrPqb!l5|NFjD<-'
    'fKkfl0j)t}#^)2F6wt;H5z~}jx@>{x1r{8pwiE`lK`oXi(h<mJLPKfvm-|jM1NSu&MAEu#6=xpgsf@`c#;9-J$c~4NQGa-cJ'
    'NSdeUw9BLM{?LCS3DX%?n4#Zr5l#?`ys%Jswquq2XM{>a6A)gYK1|4t#FH8BRrQ%sh9aC!8?1gtWE1BsQoZiLEKI;{y?y8zj'
    'eyRNP=v}en`*VpQ&7BRckXmNSf2-'
    'DwL`(<OC8gG=$HR;Y5%S|e$E;wkO4)oaS7pb)mx^BWv79Tu{>i*5)rVlMyqNVPoUfI`<Kn?eC1)3YL{L`Xj$yF9%b=SMmDTj'
    '+%LwHQf*2RwVvh$tF$~0_j)jWmH99m!_f}x^HbH;zx-'
    '%e=`57aFqZg>1m<R~6auQLrG0qW^bK8vZk0t`;&B~Gd+UR`$u((Y9aOBKKG6f+=kU#q^;P9zj?9k#MVH)4-'
    'HkNuPbwt6LClLRxo8yr*_!oQXTHUT#bHG3$p<gIQ*JtR&Gzi_Wxv7>Xwq;H;PkzYz_H8E$D`<<IK)oOZ$XhzInY*-'
    'C6p~hg~Gq2-2u$lH2m3^wZ#q9CRpjA?78(@xj!Bsru0X*7`Abp+qb+?_<wohnvEM=iZQDSu7tQMCJ5O^u_cO@BtP6!H-'
    '_Vkw`cgyOP*a%WWdvOCa#eni-1K8`*~G-+wmesFrFVY<unJB_HtDVH9sHV{=N((CC2wfcChbX<8WqRfPklnTx-'
    '7neyKbG&m?A8)n#AGfa&%e1e}o?%Ux34GGFp<JHc%ZYOPdbe_uF>)OFDd7heSb&g#L%?l;DZ%E~UH`$6sfW!efbh%*M7WOh9'
    'x4BpMfw)0pc^(@w2m)pWkqCfEH`~DMKQRV00*0*L(3nZb5FMsLX;|dH>Pd1_LYiXOYmNcet7;!#QKl&hlJBa9N$d*uCt!<e-'
    '6*VJ`q%>>}0xxV)-WX#PpP<49fax6|nn-'
    '%iLkAp*@)Ln$fsrYpRc{;IE9X&r(KTZkwk+iYr6)(9agNr&cg1F_tG;(+?+K=|l4H+i6{e#+vGL%}4)}uIZhW&{nQ5X5UoXd'
    '0RZeYDjx?3{f_&d4rkf{-KkTnIQ`q+AP7EvqKinTz-'
    'N`B&&hL^Gkmi__NACzuA(Se)4tYeju=#!0#^e`U{8XrlG3@RQTv>uX5d=xS1>;j&>X-'
    'b5o>VK~?FN+uzACm1N)@T7H1S#*t+o$sjFqsPq1sXY@v^a_noH2?i?PBTc0V6e6<P($Ts9izr`4`H@xB;dz*85`=NooPCUL_'
    '{4g^47n0#>4XS-C?ONVKTmXq8;`-1P0@!~MyOSGqM)-'
    'SY${>L7#zYDJk4j{_&&Dd#Afd~t42bJIhMS9ukBkKvLV){<OA@L?DlLG?^BsZ5kW0n14_M6$z2IB2c^7oyrt7u7IE`oY{@Xs'
    '8Bx8P+|OF<uHSXmv2o5$_WcC;_zSIYtLVkegT<bU^iK=+2=AyJY5q<Htl*BKh^VJ!9ph1gX2)^#~d=t0LkCb3Zn!8&g10_a>'
    'auUm<M$zY#>(TPODw*8;1fnpDs6*43MGo0eWrQ2b5-'
    'A(LWRhDjqHW^UhM)Df>++^R4Kg^*>k1+`RtTzm4q=g!XK0+m)CJrZkBt5DLfJO<7I)}c+m%2fm;n|+|x{7o5vYiLr8#?F{9y'
    '2^&#1Y7WWM^ftX<ZKWY<1EIPCoRe&Ja(Z6|H2&VwL4F;2WgI?R>0Ee_B|Sb;axDFp|^OyIvw!ht{sRUsbbYEFj%pCiBwSv%i'
    'i=YwfQV2t$!EnOBhoecY7_fEp)tH~x@P+9A|OFTH?=119Gd(lRpUYFK<iE$Hh1g&lFavR*Qqd7wd%B+j9UM}k{WUgG|2Nkjv'
    'O9ir!fsT%B9ZT;eF6AHg66ZFAzEoz-yvbBOQBB1vSK3rP}hiKpkq=Zpsg7_gGgVyqb-2>WWx<T;o?yu4`Bbt+sF`(y-'
    'g~Zn<dM3ErGI|98q{qu%@LAb2@DdhkuR9w=tzEM4C0lX{+|8uPW#zVT0@1A&c8-'
    '?c8s|blND(XxG*MLo8^ZC7<gnTN`pJQB2d6)#R+XK~CMtiHf?PWOHjTVGON%QoIn;K7Y(w{K83EFo0;L5gO_}4~VVy%f%kMq'
    'azZG#DcW|#mlE<O!yCU{7+VTT!g*T6;78QpDsVjY6#?P|wbb2mjtQ&W?-4DmoS+Y6GnD7A-'
    'l?uFA<sZ_M1WUlBR(on&lK)&Vq^D2|GkcH*m6!XU>hh7bhd2ReKXo!@^cz_eLEnf;4>@isePnjr7m+cu{Yty$WA~yBEjr_5l'
    '86{!j=-R+M?vee=4OJvVZw8&XA-B``Y#mtde_R`Ms(T1D!bPs#J!<G>g0hT36xA0m(y-'
    'UuB9C@Oi^ay9oC7C`U&eA%juvv?(@T&Q7A1oaO9a_2$r_tPF-{-'
    'd8XhDq}#{UUrN}&ek?gjb`(AYwiG@|;a5N+k3Z!z0?0B^h&oa*dnI(;aKSjyrr(s!gkCLE?3~Hn9kS{Z_VJ#C2s;zI7iLI;V'
    '*9v$tC%Rx3zZ!wBlmM18&5;q*2R!~W(?h%D?S4_>}L(s!7B)7(cno1Rr{7`RzwB1{YCCgR0S$FAI|Ji=~jY<zvDC_K}a=pKS'
    '31^Ee2`0(7TF?=OfKh;Ybh&4E2_D)3$b$RN0BlsUsJhRb2Wqs@hNr$3@m3ziCs{4^g$BI7LgMI;y#o;9h?XOhRe>b_5L#y1-'
    's2TneP%NNF%4+Rgp{$5_Xl8RjPaUD7lQtm|t_xo`LVGidLg_aL_$v!1r_<V9qe;6uv>=!b~me4mZH^?!|Jj*l&CaO@+wU|ut'
    '6h>9aJ_TN=6zpEt<>5_SE`QlqgkjyqmUjR&As3vuk##;N)kIgR{Wz@4TC!6m*+J6GM-SK&-'
    'wjT3&MI<dBA^E0%WNH48QzHNF-'
    '5H<gpNi~1k@$Y@Ih2~`!O7%!+ANRfZ&l%1W55bbZm%NoBrAb#pQs#2K}Zsgk!WJL+>ZU{0_ZFz9HSk^6)8!X=W*{NnU%oTkH'
    '+l{)+ma1&2u_9mvGp}g2wJXa`4GuI|2Dcn&zT3msF%I@8KC&xv;$CnF1d%nXJQeKmwxdvFv@OPyqit5{pFbG9(CnMa*}X>t9'
    'Cja{IO%yEsLdrURt{4rS08{+GfMu!ux`4I~{wIlzBv(l1|V;Zu30uCODIcDBRY1MF<Bhbh7{(ZeSK%u&5~3fd(E*-'
    'NxD7rEmC5@XL7pzA@j<WIySAvqTl44Dxaild664mps*+i<ep3o*`LZSGbPg3|Qz*}=ZrJs#8}9UfGS<WU#40VNMHj2LahO8K'
    '-6UHCkL`r(zU@B)rx`ix{2Te6S1xGdd@*tIG*(Vlv=biK?6sjs;)@Z7dj4L-cPpq-'
    '8VA^v<?s0Eg4g5~Qukb!BEXw2E`wUqe$k<wq$*IqEb6=*~3M?$POStcn#XFc;v?~{HAY!z~PaWM^oJx#0I00-'
    'dPR+9gl|KO6WVGl~IC1$V?@%q?mv)eN&A79-qUkJV-bTC^Xc!DK}AT)Si(hN$A3hlncA_5cx&W5&ygvok`Fp~Q+9OAKmgTr_'
    'c7JV9w{S<#&?0(^OZet~^ew5lVQs;bVCn&-wtPuBJ?-h4cvU}4M*Bh2lm`x|qnmI{%#!_BqZ{T-'
    '938{m_*3Grng<;bWnqF?5;N!le?;slXtIvE|oZQC7p&JeOJwxL4FlGlW^!i764XsFp1HTp2YuMjebTcf+SdeqP5a?+)xZ$1a'
    'vX6T4K%=je0<p0I-I+D``M4R61-'
    '$Sn?%FzIf)|_lm}1SP>1cA_f=<6yBPGy0R;Ee7j9zyf^V+XYP*b*(ldyy|2_L8xfXuQv&4gRE18?T%Cne`gID+JzVR`MSfmg'
    'qj?Jq$Ibr2dV8qSRg<zqK{!>x!YbF>`@Xpevs!3x^{Q1X6aQeL+%)T8XoMW-+hlCgwy;-DAZT|8zSHx86zh*!khMKy6e-'
    '~izH0Bh5}=oEFf!w_bLJD)<Raoi5NjHW36FqVVi(jBy;QBAmIr{!$dFx0@Evm%El9mDL&vNlx`dR4vW0Cxz3-VG1QqL4;-'
    '`4M<3X9Np0G;w4N;3dEc(4v~GXB(YWxXlkoy}aIxJfQF)=4;QbKJ|?aOQSP-rI@CUT^mskOvR8P>F+No%+MC6RCaiWdowx?v'
    '$+O1)Mf1)MeRywY7Cm${8pGu@@m?N06^x4etg$Lg@9KLwQ?=)fNn6XgXdpF>>sx80Wcv+t2ZWw9V=#HpO(#+;^KpeE=_Lm4p'
    'sLLWrH5VnCZj&?VJ%<&K(e3o*N|T&t@PV7tBiq2`g!_%d`!XR&70EGd}%}QR#NmuM8AFA}n}6bqeGD3i<}IF&*Ca)95k6$u$'
    '%7vpRJ^b{JNestlvVMM%V(PdXZ<(>Q3L$dz{Vyw#UP;21DzxH>nf9^zt4L;LO(XuCjMw_XT8X)~L&>tz>~$lnJWoLX(Sb9?R'
    'Y-*n=hpK=DKOriZFx8;mqrXWJHI&@Hp1j5gck##%Pmqw~P-8O-'
    'yk`!8LBjD_8ZoV>P<;57c2ut6K)AYM0nr;LLIJE;Nf<wq5*$UL<Oae31f1xS;k<YbRgSlqrYBy;Y;s5TcQZK-XBj0yeIQ@%F'
    '*1V_p8XmGfS8<5!!$h!3TJzpTPt+BAz^_DDJZX}NNFw3o<+5j&1ckdz?r_r*$F5IzG!)Uc7KKZIx2MhKpP_LbtHIRgs^I!IH'
    'r_7C$=w-@Zna%8WGeg{rh-'
    'C4q02tumh}$$*5{*<o#|~KQHP7js&&#RQ8{3l=7YX;i)rPVJC=x<DDf6?p79xO5|?;;5~#ACKH|G-'
    'ZN45`*q8!WuLup?=REKCTMGDlgEzPhcQ0gZ2h^beQU34GMg|?vYG=nT+Rk1@oEL=96Hv94(yHjqLgVF%5zs}agqV|HYjzpgO'
    'G^a9o6-9kEN-ASaILVIh{BP)T|8<oPtiXPg9AYJNE~5DD=jFZv#n-'
    'Dn|1Gp!}#xsYk`AIg91lx?aO!z%I7(_^pd?yjK=V~aSzV*cor*G0W<?qi6(*F>NEweJln`c$E2WOLzZ6?&bbkTY*2imQ0qAh'
    ';D9W1x|Ry1*U1RIqajeMZl3%KC-'
    'C$HU`Cb64S8_VO`Ut%G;SmT$S@&{C8=zWdYf?l;(^XI@}wNZ<hp4d?DlOWnn;&F$7;<|&q%k?17gZxZq9HZGnLG2&%*9Q1@3'
    'j1T&aiLAA*yk=vEMNuHs?x7}PA8*Atk$=f<~bInHF_IExo1Tnc>LnL=b+fq7l6Md22O;0%uR4g5B+r^~5Kpcr!^y4nv(UpZA'
    'UwdJ~{A+~VAT0y>S5I5{K=yuq1_$C9l?8I~bF~AA6BSYhb{m!Dp_tuYGYVNSbIH=|Ylabl4K}(g$i3#wzeLTv;N$5$T?Q^}z'
    '^&Pgmk=k>E^{%K_wHd>kE7$bnsS~8(S1Vzd-1@4`sI58Xr<Jh1L6S~-zU9c-'
    'OQ|K52h(W}#~JfsN=qH=&I*PIAQGM)fxfb%MVAR~r<PLp0bQ)*vx}515I*rG*A=G7_5biSYp*x}efZR~JTE_qAeDG#pjwxQz'
    'wX!02@*GYN>8ug+yvD?YeA3)DQ7kk+Ziq)FaK|P@JWx)Ws)-'
    'tB^N+Zj7Y<huSdTQ4(Gz$Syw)PAuMd6sA(fU`)sm`sP?x3AVyEhweYYgSsAfXQiRa1syH*|h7_J>&7UnBrM(=n5|8y$_+}>f'
    'wdNUD)Cv#KF)X?+O8|<_9lR%6Dwq)!Pa*{ZGWx>6po1L133Durs5X{7gqV0aG#>9Utam2&@lBhAzJU>=ha(*ZC@1v~UT4X3v'
    's}8gK2uMsn=N19gzm?;6#e~-@=29AmnWZx6-3NN&`sS97T;Q*unTWIhA~j@C&I7uR~emJ@|jYdsHBz^?C-38ys-oU0vjW}^U'
    'TH!ah!w+zc}efh2B2d$e|;vf4v0!zlmd4NMOTrz4=Py{h&c>%+!o4m(yAr=EevPa0xux^0mvHST`u*b|<#|KAu2~ZGfSg_EC'
    '2{p&S{|0&BvMCf~4N{2W37$o|+ItoRg=I-+s5uJr8$U6+2G^+s_h*ra57@!tRjv#2G`W}@`gk=D%{^+rsiS$wu)KTj-'
    '99Gxp{y~7YmEv=cVUphZG3*<#m3;cE0d9xiVZ1$df;r?`yHUV$)v5K$lSpfbn+^w$P*#Y-'
    '1dd^P&^Zfs~<s4dQ)KKrgaI`mR1_v&{WAYbhHC$5Rr?qS1f#rPSgVoFrQ98x&)N4Cd*RJX62JR|Rl2p?QYn%Gy)0D3wm`f{b'
    'pa|mtVjofxJ?&M4q9Ike8M&fw(7Q2<o?Yp?Jtaqh=Z>|fDa0bBr6#MHBZ91E{C@9e^EBTSz$fK%;+=HNw-ME-LOWsQQrGR9%'
    'PT|NxlIwC$iKO$ZsP@AZdmi`PicLIr)ESY3BAe_;Wg`!=c?$DO?J+cSBHm?C(ILad!Fip<X!7keAqt;<D0B>Ouu3}=B$PBw{'
    '2plUwlp|28nU7#WsV(SB8OPZi6b0{+26Lod_x8$oo?;?}WOJGIrFzC}Fm|#S%*U$hxEEHpYP$Pk;l8r+{ylkq+Eu17R;XvSi'
    'a04xAWqI<iDt|Lg?$k{zn?C{i)3K{&ndEv|LWWGRpVb(ID(9m3wIj_4>Caj9v&hnUel`v1tiW;A4Fs<z9bz1xvJM!q}2)BZv'
    '{fde<EX*&s?MUDoQ&QIkzox2}O#S@bj4JWjQ5F?t~4=287XAj2^n$}$|5|`8b^Q65qH3chTMq=tx|Llbrtwg`+tw7VcYrVVG'
    '4raK5g?|Rt?I$tR3p`H#ysx@gOzG1bV59%#ozSgs&I?F>Bp$xh8o*ejR&9ftj|Cnfx91W-'
    'jbXTU?&@<BDW6Ci{2mXH9q?~zBvsX!D}w#OCAucjrN+tQ#=Z1}9M+95OyIE{c?4F|!?wX|yMyyXRGPtDXi35gyl_8hCgd}u)'
    'E9x0*r5^}(4O9)ufI}tMO>3RdK$%GM4I>;uy+1%K!oB_{_<#V3IGUcpK~zjC4y`TK&C0fGyhraE?vIRWJt|v7mKfNDVK5FDM'
    'LC#dsz1-_*TU;F+A%=`hdT0G%ypY^6(}u%SgN$TE}3!3hloWTBYKH(9}erh9{O%H6%-'
    'ic|EzuVBb!O%bxp7OE6N4Ht55Ns`9sCsr$dz?(`3SZB_{cP((q{Hu?<X9F9sI!N5ujAs(j~q`SAp{&|XKF`pm(b4BvX;M_B5'
    'Xv0h_Eu+6$EXu8zGIvGFDo8srBQ4u4<#1q-JAd$jZCrtZfDr^X`R{lchft>jl1h@#`ij^1&FO=nj-'
    'C4&vQ`NuuQjBRu!kw>DtutfetLXN>M~Cy;*1(A0l$xp>=oxwEwb{^Zj8o_x8$eo{7xTEIhjOiZXAHS7Yia-nVKuOR;>d7E$6'
    'f!22ycz!B*n_!w`2i89Ub_)i{>y*KO>o8bzrIQuO10gtIKZmby_7lJjaVI4Y2MvU`(zzN_vgpRgHW421ul64nX;?UjwtoIp}'
    'Jg=>wi+#T#2n{Zwj&7G7JatrUG7`?C)Zq3$l0#C8P`QvvKYFn$5oa{OEq_X3oYbV-'
    '9!Hy24N2Yeupt}13Z>$}Y%I%|8PLfWcVXm{7!x~fQ-lJcN%e`YG4|y|)h0Y11;PE%dJ6|0y4%2<WrQLo6*OebAVRLVa998*w'
    '=css{22GaS1|2>&LA0I1M4bqQ7l+R1vsDCXc^$=B80hBqG}o63cq(b(3Ibk_hmZ?^VO=oLk6qg`OClI&Z@6~Pxp;1t!A4~qM'
    'Yme6#zE>#uZ%%u)qa*z{2ho=WK|~5JJuZ?*1n^uSWaymlL~wDYdFUDeMNVwWk$%<@+9Ot7D~-'
    'a6EaM%*e||AK6H8c2VPld4}4DpHA8+9*`3bKN}qv5nrbMO`{k0!kW8vK{ggKPv^pMwp*?vIh%W?46@LFy8O#AfPgQtgN_I`W'
    '*4`Uo%4#Hynvk$Fu(0wD+F4Zb(ZDS9f1PwpOz1Mcf~XV|^(K=Zka=(TbGTMqyRP1WIqaM$l$&NYMhG}Ft3@USsW#$22bJd<!'
    '1g-rTm{RIbP}_Qm@@b0WC(1-rf0-CWQsCsB2(P6LR2$Xd*4}&dzD$m0Qa1A)3)dNa&-'
    'd@ZnCnDzR6|9IGADf@aOtP{R?ZVBsdtV%zZc08oc<T&FJJ)f35{Y$mAG=g47q{RB*%bf?q&3CLxxh9vgn-'
    '8C2LH!}faHz<wPwe=pRESR39#U$h`QfYcCZyDDOjHzH^fRCt@}Q3>&U7?DuIXIxb9k=H?Xu702GKWuCR;0T?EVcwkX^Yra<4'
    '!LwROw+v_+PAF-Mcl_316W7Fi!L2+)FQ!e$1-{NTT2fP3>;&e5aXes9FAQjrOyVt??$U&e@2-'
    'rKz<#p>OvzRz@H>tFxoV@2&A@}fxxfGFXi7~tz*o@(`y#KgIqyrwDDMgVA$@4Y#VsOz2;$inh!tUqTM1K-'
    '7;w;B;L9!_Oq1bU0q?H&x1XAU@&{oZd=d-!{s}vyDt-'
    'Ya+oz;9RG3LaFX$*?A;7u*$xjK&HT08uXzgX_iI0MRMSP4ci1|CWEO|CVRe%(LAy4XY<3DaA%PLys&q%afzd-_La+U!(&o6L'
    'Ma6|vVjU5&sxoxb8H;q~=cwE}NbrR|LF1q?4grVuOu7Xa4U%M<eW<&$kz=|urXIEdZzTKJ*6@J)%?w%$0gz*JEAwifOsfHE@'
    '0WH*+2uc#ne5Jjo<f{R&0$OB)XKv2BNhl6#6NUfQG`%PTP4No3He?!cRw(rR%ovz+3cqX#g%Hl+cBTJ2$`?0x-}C6`>B6_q-'
    'JjFMkjb1!ypERYH+>%MF`PA>P>uBS~kMFMi&S>5`OGxn*;aJlymgv>M6SFrJevIM4KRAdUCstN1vf`&$h{sP3IF40?_?mCF4'
    ';|i)M+5rW<)CBUGy<^x03Qo&cbH_HO2GV}~Q%AZY+8see#%l)G;rK=2XEUkWofxJ?=2<wZ)M6!mmS-'
    'ZMr@8Fr5U4RGT2EB6QZS3+#9yjUQVQ{jhXG(W;70vv=Z14IxsRVXf6Q#{PyEQ&%p#$GA!GThD#Jy84H$(Q9*NsT-aSu~v?Ca'
    '&<)i#T3;Ch)IPjKA#h?a#Zc1{u3-'
    'DR@(r0>6mHpZR|Fp2Oym2BXUwCDlx<f|?}M?JoXhovh`E3!XKBuJ^5;+Aa)@?RduI<94KNTzK0*tampmiTTID0<OU8T=aRFm'
    'O;FDGc<%6P6*0ZrBn?{?Cw#i4&N}?&w|iRMt0%!aulDsZgxbmINlf*)ww5!{~LeVs=*D>7~@dy*&pS&mPENXdLdtETjZ6E;)'
    '&as8(zFx7wH8BUB=M+F)aao_GSK2-T_oLzU1B`{lF6eoueUXXZ6g#f#a;|N;Kj#a-d;-'
    'm=~^Pc$&0l9baAYGvRQiu9p=qAevwW9^nL56;U+>eB!>hF)!n7iS#7le{YrfIxQp?${EJw9lP&Jn1Ms}gVH_LvoQCQR8ne><'
    'edYUr?zHX{zczy>Myg=Ax_UG+5O~|wNWV`IQ3w^RR{f&OaH^&A&5pT-'
    'K;?|JbNb=#l&G&KJHCzB|e$*&X&AfiH>C?G>9zxrc8r`KiwhO6@OZpuOb^#K>-v+{#0-'
    'gSth8Wtt{H~J6;9@=so4A#b4K3WWgnEx%GxgNNxOEP6A&7=82v&@}d@ZL9pt%TeAJKV;fa7IDF9*-'
    '3;1cS;BlfDP+p^xf2Ce#TZ5ce>ks72Dk1n0pIG`XGb5hWB^e74<#Auyy)a>rk@E-'
    '`R8EI9!XHZj2!9i@jHqLU<h3XOo7845Ra8{eDCihhJuD}FkkgZNc!eq#&+e;^(cVeRXTnuW!&NSmy7H1lijGLFJLXlZ#~~}C'
    '~;*R5&=&I$9;~gI7bvM`83^5I07Gay>?)F_IGgQgV?e~s1eL_t{L5$yzSa{(`xtRF}!zG;}Eq`>9U%f$1kpFd|6uu<DIKfYL'
    '60<N64~REpdLXSO7RDL*25I-'
    'qmIp$xT_6`YKu{xD2jFkXY~W017Gkvu*#l22Po4yE@$x>L%$Mp8ZH5`*+|0Hv;S#WzTcwIsOOqJ0D#L(bvito(YAPzoBkpVm'
    'N~fv!6PE7Ppyeuj61)VYdFVk!v8D05?7D0FEwmcO%6X-'
    '$*9zA6qTaBam!=+;f_KNb_y&M;BEX>d_nWD~jGQx<x~k{&k{AjfvLdpLH1Lc#it2p=J?3?m+fLF3$tH_!@}IOd^hOT=frS)7'
    'oH*&B2t4?HZW5N5x-YTW;u5ZdKQYdxbvmtaqfvR3*CqPxw0jE7+T4aL~lVY9ij!w~W!4mJN-&^e)gw5&QHS{5*wtD2~I^-'
    'YTB&g9fKz*xTT&lA05B`cVT&m)aXj#x>#a9`qQLM01ODP#4ArDQU%P!hu)2xzdFC?^gy~?fw}X6HofEPz(TNVnzVKjm{%ska'
    'nB+ne|Bx9;0b;7bJ!TGK#k0!E{?0i%?nX!SzT}jJqu!+{evDs5V&Lo~KEvt%^N~4tu0+^cllZOCEG|R~lSwxu{m$Q(Gd}D!S'
    '_6N;Y*QNy9aCVSnX5S-'
    'Qpx8z$$iSVjfe`=b}iHof!JqIzHXjmV}W09C$JDZ17*n)`xgNwjsGqEO||nN1C6ufO`Q1rjt;xiWJJ9kya$-'
    'C3S^FOVcnbBUIwHGVA)^V&y<k%HYt=6Hgmf8GNtUIj0IX4Q&FFdBXdXx#P133Bs4f0tK0f_9SBn9yyduua>R#IC3;G=QFtfA'
    ')>oRfp;O+?G0Z8g;#e1D4)OyJ0*ev7UetBo0)oxagNElDYSTK_6|$A1=fUr!w({H*9x0?MV+}5_X-'
    '7O!!KGMy!X$$^Wvme8sLf;r_Zg6*lp?og8hxAIhf!V;6;Mcih?I`7dRCPE>%5{g^YjK}6_YjMjq(BjT7Om3A)wATRLNpWFN<'
    'EwdgEhfSJ~$g!pQ-Uq+(o3?8-ZE1_sQv;DXqC7W}4K&!CT@GZ>^M*!uSXmUsA-'
    'P7XM0HP!A*QYRF6s82m{Q30!#6Mo%?MPh9H68gM{AKEp{pkbp>qQ+P3pqt*>IcN2%h#%QkOD07Ur>z-'
    'i4COvIHD%y!g}AH92g888+0CU`E3Y3Vx=RS?weB5oI{%=p;7X041gfUBR0uM9q(*`C|InPi;7|IdCl?HjLmrS=bSx56yw86L'
    'tIoHFVVL81J6y*c5FPm~!NvRl4tUTy)mcc4Mkkm0tghFPM|vtXrmc>&-eQ^!Ag!0`$F}<-'
    '+x3SjumOurMuka~^;TA7puye_|I*s>!ZR5pNI@3NI27-'
    'fbCDV}QhJGxFI(9<l1jo=evm^d3E5PE2Y2HsNm?*sP1jZ}=FrGFR+VoNJ*ou&PA!gytZA+bHNg+Lm@WyQ!iQP`hcqKTR&jk)'
    'BLWP5uT*_p>(pr&aU60eqLJV;@pP6^V;z?1RiyNN=7J37||q92n!fyH1w+sad^RMm5<+5)KlSJxf&2q@ka=9L5=-'
    'rGISd8ui6vPQ{H~Ay}P9zBb`??ngGB0^s`ky#ecPqz#EZB2N6Uxp<89rn^GH@cIh_E-'
    'z5Wen~|D2*xMjV#IZ9|I^o)j<6hL8GlJ0+kOQ&jOX<52FhoPd@4DP2BtDUZ2l~^rLpBq3o)mIY|fc-'
    '5Hs<>F_#k*ht6~=2svhZnqNj^WgAp-ytCpQolKLmVH<SuWy7W?^(LJ0qok2S>Y1T@mTa{~mZy^%;dV)Ftdm>rCsIr$s+98sM'
    'SJ#2{ExUag0CM$88O*vo_O!#-)_;H(qLFmyP7*kE$@4l*=-'
    '~5)h?Iar=&EOKAhs*amDk@Ko?fm!>L6y6(;!5Uj}%)&t@a~YVa#X(0HV&$GwWVjq29FO<OMHaG5ElmCj=4wI7QH_c%8ttSCv'
    'co7@~|Oq^sQST)x-'
    'gCSN5=zvIxS&9gxZ<b_y?XNeo)@=&ty<1?bnamjBz3&|o*b(5T9Gso+GmHjY&aixK>B@Cwp$RDAfh@{>M3oWBO@crHejjMN9'
    'jQv2oFYSNikH#JA~sa5dT)#XjwW59&?TneJP=bQRtN9*^9bS-1w@H&dKC+-'
    '{|K`}#_c+_z7{^V0<@AW`~_D(?M;Mm%s!n!E9>*dH!onS!uAdg-YNX9;pAEp-'
    '<nZ9ICedC#|*^xU^D+(m&zDf#M~X7|7t+gI6VHtxgpIayHY5v;A2sCL268Y@$`>$=&Q^4=4uGXd#z~B%yJ$VnUx2;3%Uuebx'
    'gXz&HkUzXPHfBwJjGA`t`Chdo7OgGQ<_W0khBNGv@o=RANppM*8g?iH#3fN?|z*`GSjXDgobi8OShtr0pCKpY~Le|49I1E{^'
    '$Gu-0Ox02uq?U0f^uXz(yoMaZx3U(br$bs+@SvfFgkyQiQDOH`~h$65&C*unV}+QZ1+Hka5rBHhlE>9{a)bO=dIsUZ>t-'
    'r%!q^^%ru9IX}6(WKhPlNp7r${d~)j3&b3I=;Iv$PaScnTjVsrvYhx=iB~}fU@I`uu_W5QhD7O=A=r;@Ft5wiBBSmp0cxAb8'
    '}j1km*>NBQ3<8fG&AybbDa(>zNZmeYU@p!5;Y(Zm;ML69Q9=h_+9}T}|XP`N4IHi1(z0)yllDaLN!BV)?nJvgEiV#idt=zHO'
    '-ty_SOWIJ-#l7pz3)Np3{zW?>SG7bt6<>A*5Lpj7<i6}^g6D!T7pHopY)>5z<(iqI;RzF{oOa-'
    '!T&1~V$phx|)~I(MX1|NK;Ol7^gYA(RfT^cGK(xQHcrprK;kF@EU;q~eJV>$&=ibCeT4y4po#txJzptW3VEWK>Iry-'
    '@hj0dIoRM-bj{=88&!u`JyEspXZ4_HNonp(z)_T56R(rZS&73VgsuhRz}TzCFi4O89X9<0IRDNnWY23;Goq@nmn5^~xv4*X`'
    'wSQQt&iL(!oMM}tMZOTgCq8xp4VD>*#sV+P^}BmR`BV(RQouAn5)30-'
    '&q(_Ykkh!<n}qJ`76C2nTobk77Zw#^IBau3b5Ljzx-nTnW~mlmUBTx<N9%k|CjX~*1^)N_=7^rESgQ8dgXZs6zZ*oM(3i~JF'
    '|-'
    'VsD6&;>mB4C;F!6(&mfcdDAQLdM+*;4)N(XvW0I>Wk8i%F`!d<=GV0gPCO7WVmeu2*H8V4xE3FT!4(uyfS%f&6fgtsDhrMF`'
    'f&R8NhKbj^u+B6QK`blz%alkU9n46Y{iyYe|RZj)e~4oWC=(==VzZ|B!0(&^8-'
    'EZ<t1Qanc!LIoUO*)a625h&?bohS*c+LVccTv$%rp+hD$own`!>(T(HLbu8?7U6c-'
    '?b<|qia<x9PWNA9F%@@Q$KfiJsJ$sp{)SBtbkvHB6I!LAYY($3kQ|a~XdwKtasHDXToCB<T;^@hGRAs|MO-'
    '$Z0`jO**{lhS!VVP||$mE)!&$BVZy!@bO<%plEoPSkM(DY>~pwaJPO`~oy1w;w%Y<Yi<;!Fh*ou}9k*g9kfAE&MFgP=`a_Bh'
    'qS!m;sI_77;C2mE_rmKZ(D#gQ<7@;GiR_iX3ZuD%v_1Ieo)=v?mIjMQXl6<6|Sg1gf_>&P39o!E$5l^S*0p)Y{3`|w`(z}T3'
    '}&n_kQ=VrX<`Xa5k)tVKta325@(@yaD`+c2xBSZ#P&w4Q8SVExR-!xSugcL)Xv5(T~a)*_F%G{OoC^BVMy-T?+dC{_h`Lx1-'
    '5<u(3y9rq*I9z6VtQ`;}@3&jIxW?D3p8wjc+D=gBS7EN33!Ew$G2!=OU~E__bOrNH1r;(Ab(zzp@{UK6?9^Z>Zv68_{=E_VZ'
    '{B=0y;pW;xE=d0V>WD<OraMI1@a6F$!zWCBuP5+9%7d!+z&I+dB|Fb#|20h4g;}Xe&xwmzyi%+9zuc=@b=9{CoKqcbU>E3Zb'
    '1S#1qPd2?=f#25L@Wi093WxP%cb3h7eb6zQJ=lJ+BAz5YbEu<nJmvSAmK{kc#%MwO_A{cc=(W;sRq62=Ae<O1|b0!l4K&8^)'
    '*nzC^0mHCUJ-VNuSF*?_&?ccFS~phZZ%u771yMrarmzPm05?0kvKO<}kleZD^wq@$O_$37YOt$xD8*eg_7jt`o8=@rv1tGf~'
    '^zSQ=@U~r))gqKc{8!9ZB>-'
    'O(!&0jc@MMv`k6ebJ8QBJS%t1CO5I`E?6ysdO8uu}@mu=^qZKRLVw_Q3@DYDWI*m#4d1g&g5xmJn1dn_)cah|^nf1VM`wwht'
    ';nrnjO)lwy@ukV~gVA4nyss@67iNtd@;(8Ss4vm6?-s0HO8qK_3J&65IYLA$a?ufCsr0g^j1L~<yNy-'
    'S03MZXpPJc<99T%i>7r3kLw8)l|`Kh7LtL8jB)pp^x7++s`E&1EBwz$zw4@ew+g3a=^bgSHf(`c9E$%qCM@Ybe7ZAX_>Ejd;'
    'uGGpZAS0Z*gIW6hFKPui|Vr{98)QhcJZ`+bdT2()UvXl$VTte{#W0Df7+D{3!j3|0FCYKOTYM$7J<LW9$IrSL;|GMp5iMu4O'
    'dX%4p^wz_jaJ=%f}kD;O~*igXj`AkR9G%t)<oTf4qO{3ZjQyf+;CMApQbn>d9evhgiu_0s;49G3Y@;J2w^;!+-'
    'Y7F%X#mc>|fGQ9bO7|+de><)30Gr@mcWnVx(RqcDf+O55FJC*%iTJ_}WFz>TgtRLvpz%P$NGD8q#a13sx<}?EX-mgU%>dfp5'
    '}kiMJmT0rSkf=eJU~2(nr(F?wN+q)hArW3a=2c3HLT*;gmZ9gN)1ibWW?Ch>~42vUq#RD;JNSt`dI2LwPQt^iUCkD<q8pgh)'
    'jY!%LX6yrirT?<<^sN>uDyxsj6=4(Ysfw)xaWIcLFhms_g|hp~%plYLCbnMJmR%)#>YS3lgOcRZWCCJs!}X|BMhyQIuxDIGg'
    'Flg=FbmDI6Db@p>p;oig>1qtkZ$@@Mee#rr?l6FfgDQbCKSOnV);8?)8jku4dys2jtV<Py1${SY&}1thz9Q<y_Me@Ihk_)U*'
    'us`C_19ly}(WaU*oa02Cv<X*TEbt4k<hURHG3q_zzS#D(iF+P^WAkC2yTtyP5TGSmuj+XZWVg@S+X~(n+JU$-'
    'rWGqa2UHJ?VLR$+zZDt;i@Ii1gLa6d0)iGb=`>^bF0`SX~0Ck|g)`l1Ctc(sb<%mMaeanEwd{#5rV8YXmL+Y05$s*{0+PGKv'
    'bJ5{J2<BRwo|@=x>4^zhY>t5(6k}8c5(1KJ%+?IiIxA3R_CE3#y4((O`AwXKi9s)z?KNneTl7+)D(?=BbfceHNaQ-'
    ';^~Q@$_7b&)`r<6ofXFQmdfg_$N>BJT%@29qD$>(W^sB|M4GqIMk8mKQlgxCj0<&Yg0sRyn5Q4~5*>Kc>541vC+bTt&5}=BK'
    'i<|kuB>o8bZo<e;3fPKHeNY-;D^*3Y<SeZT4UE2=fru%hE=76d_HNK5-'
    'v{ee|1}2qXm*&=vV1}JU<Gw+Va6zfS@)wVy0F*E=!82jyf5dc%iarDAZnqXE;xGVGZ$3Bt~dD$4o`SnnK3IOwjfNgNEBp{Dr'
    '6w@#1p!W{%Jr0H#GN5UrQ|3@dLcK1kml=GpzZ9h#%xr=+<u3wr*=;*Zo#vRoT-'
    'j!$sb~YE|qAh2iJ=REr>7G*yZV$u(>(=xvvSDMV0suRmhv(6YY&`_|N(6$Q`=_M;lM^Vu_)D<DHKG|9RW@^C&H<z1=ZGOokb'
    'L-`3iwz<H{AYRt4Kw5pvzp@Q$%=1sK+rsmL-'
    'S)|2C{Xkal2VHc_QHIi*THPH7yN?xR&~p|_7lRG*{HfCXByr6=CHW(Y+$V@sRy#bfKjoQ*Z7q3OY0r&M{oSD?RmYF$xsFt-'
    '5eoAgwQ|!G_Z(d6bP$29C-np8*UD03LeJ+Z<w@CxX>$s(uTVX2T)qU|8*|Kq=<50OL>%mE>X+kWU`$odw;av;`7R?8Jq(r)-'
    'jjF1DF(|SfCN9LANFoEz#PjovL@@&kZjmpCTTR7nxmr*q9Ew1_UMr2y%KmJ9+{)3-'
    'u{h+5Fv|@+k5iS=>c9U{h+~ldloixF@tsab%{Qqc+XvA!Z2_)|aXvxQ^6dl6e{+5HwPvj(0bzE=FzX3rH7=uaLwuqaKHvuca'
    'U)Qc-QgA&;s1eE1|r)}Avxd4C3^C_3DI;ym!{W)INUz0oYT9XCd%cqCJ%H()xzF9Mc3Cxz5NR06q|^N`L;PZt$`KB5~?RwSk'
    '`<y5$NPI=nsc!mp1&lyN~Z?r4S<oLI8=TGWMKzJl-da$)=ZwU^B|B23X9opLb5WOln;FN6kmNF+D7OYRAXAf{D+C>cD*U|eO'
    'WY&6ek80jKzx&i@u+wSSoC@l3t^LWnoWBr)a4-'
    '(X9B?e2f%iKPgP3eK(+`Wo>P2}Q%*=j&oyHc2AY*8t#CNhNaAuGRtr$eUUI;9CV<R|uJXzmGYov0GC^(CrzhGLn^J9QZ5!#6'
    '1TWMUR%;y@-x3VWrr=nr|ilVGEFJLdBHMAgMNCj5rXc0W3kv9NY1-'
    ';BVWZ?A9VR~VFXAYF`juPFE)97IiH7;HyT2WTo=5Nx`$MPldqP;QPuCgM$s7_h%F$6}zhCq&D8mK^xN1qoTz1I0AmuHfDvy*'
    'GNicDidf|KMUl;>K(Y~v=&%jz?Pc_S0Jg!=r^z@>|3=|{T{5e2fN-y5;!ma-'
    '`*FYH{Z%jY>Du?=qW4|M~WWU3Ml@)C;U6_lD9efm611*2bo9NgRqipQPFL-'
    '}hoUaoUvKQ_dT+q=3Kx``p|ixbmR;G1Sudn}3DMt4i57~1AV+P(@rh<u<^h&rE<?hKoQ%uk_h$eErd@F$BA`O=g{cpR{yTx*'
    'rwR6IM*2w5y)7m-'
    '#{91_7L=BU=;OmqzIX<oZ%(QOL|z(!s#YlgDlF=IECBo>#zMu4{Y{9gs+@X~+Bj*sS_M8I7GR#pA{;a_Xq;o!xMG^8Wf=i@&'
    'MZ~hO+qARlV_hWk3uIb1Pc)%X2i*BUFIEM!fx3~Rw&A(XOCiPQIzPj)BzR^R^`YPo8UX<mevf9|agVB35^WelGu{;>fBVJL9'
    'VG{{zsUBO=)z<+F*dt2^^Wat1j<mU!&XF8Ew9E!l^Wx8dghgAian!)>!PtzDd!hHOb_yJL5&T(y(zlpL7j)nGUU4T;|GrITb'
    '1l+*0D$jUJMQ|ngs%P&qRTKZ=<osU_kUqAQBcfPecGN0;5xtU6D<sVyFX~Uwvu9TT4(C?t@m9svEDU#on|gz(?zS1HA14xQI'
    'TQ*b``&ULebAZpcjN3&3Hl5tL@5N(n|&-'
    'mb#N_RYX%@tu(7@Y#_sH8_QEhKh41(>i}Lk>k(}(3>RjYWz<T1*)13mAaW=7T7e<a|HrY){Or6zjTfi3_3mK%W;L=7=cjQaX'
    '44w;?+D?7v@^wgr!I0M@#p?YbZ|;Vi$;x~3?jbtNc7xof=eM9Yp%|MrU=XqhAS=|<FFJJ#nhB&4kx@+TNT=q<WSk8la?GC9V'
    'N#K_rxxmq9wULr2F>D+!&u$k&yC8&kjmwbDUVRAZTXsu%ro2;v;>TD5MLKW+!q{LzrJ&31LR=S;bx^Yy~R+)hYpsgeq)FWXk'
    'E^Fv)9BMCGy8Fwr*?!x21hpfLt9qp767IV335<~gCKfvw8zdt##h@XrQ60x6TRa)FCj$k|9d+|?-'
    '9p``QxB&Ita;jrr3*%N1K12=Jz8vijkLIH-?gGQVKbvVh$qnwXAFqH*4dq9U(Hcy|=LQz)Yrdy=-'
    'VUk&OES>P9jwwQ6pF3*cHZpzLXUi-'
    '=tWnmOyoS#^#2p^XpZ}R9MkV|3R+_NH1@~3z>>Jc8B8v}#N}$F09+<wBtB$3lxk#f6P$&GR-'
    '%58~2_u)bCV=ZUW#oHq56zy8f@NOeW=7dwD+qj5<sn-`2sVb*M9m|k{GnhD#v8^l5%P-'
    '=t!St9exL=H#EGmf=m3m%&Ey3;$OHsazh9=E3ozx}PGliB-DqP#U+9ffii1??D~EXr#4{uD?)7o$NOfMp<yuaA^(FZpiiD*x'
    'd>RyJ&)D6r7KC<gD^E9X9uuj%()qu#CYdAm{mqoH4kwJ%b|*JC%I13IG<WsymYt-@Z-5-'
    'm!yNE2MfsUqv4;XBv&}3c2Heo1`<-Cy96d&I5K~LF4v=vwXl?Q^?QvMLLw-'
    '1D1?Jo_zAS4KFzi4rP0H3Q6KB5E?O{dgkzUv6$g94B0ad3k(?wyd|Aa4aC!CE{bvaUOt$3_7j2IR^R0EB*YQ|V5_Y#y>4E&0'
    '-zjNtUmJ(~PnPcKWtDjZ$$Qm?YSGUDOuIp;fIy#An451VjtW%L72mVyl*`;^ix8}Wr7`M9E5=s#AL>`tClD`_o{G>s5S?sKc'
    'm}vu%1`lu>wO+r@lt&UmSc$0v$iv@T7PJvvM_ZTo<Z*g?5?Q_M{O^YpXl}euli=gM|H^*+(574enCig;;HaJnxIhm=h2jzt%'
    'l?lHFBRyVzboB!C8!7*0^Eaxn<0@(9J=_$g3C1^xkfnoWE_sW9q|AQ2O$oFvGK@VzkO?~FllzEF90WgtERO%+^#oZg*dCC2T'
    'Bm3M6}OL13;*x!yLthtuT0)xiEOf7NmIfxHjYS`z{$xVr8fcwu3m3nbT%HaRHjTVabK$`VDsi>2B!BPs=_7s8`PH>>p|JSj-'
    '?+IGIHPDmD01x_p9FRd`4%==qGkAr+Lus*wWXW1ds~F3LV8sbDtJ6Jy^Di|e&yC2g_+QBg?UfKO*2W;(kJho7N6i}3gF`V^u'
    'Cqs!Tk{PhP_A!cJ|)%a|AMUN6c{3@73Lb=3E22?FU>w_&ap4<z-(rywJOD9>3t6oUpVDW?z3IEY9ZdoKH%>HqwSt=dj-'
    '1Jm<6f!)P^*T;*^RktpOb(`R;<309KEd-KT%9>iU}1kE5oCF2t)dI-<azb9Fc7-&VgqX%#V7)c{g%Z^9Q~Z&4D$h-'
    'TZ>gZZ{o8CmPyh&c#w}2#jdg2mwwAn^2_bMp+DCH;k+jQQVGpOego|r2ut=)v-'
    'Hrl_nXY@EX}d^N=dW3B3d0XJ^{kx6IbHc_l!$S`P<SYCtWx>vpMUBe%|4$`DRqPLUd{+>lX2Vm!+|nq6h!zgu0d4G%4L%9=3'
    '!LOM$6}cqJ{wrks~U#z@)51AKLQvpOsB_c1h3u>`PNxr<>8w_81Pn1a)j>UWH+W;S{tln#SgL73_2T`V})%AV^doKd@=%3AJ'
    '7fsT8w4?r=<{DR@m#Z-iUS!mTz<C=F6=|)4=EosCPe=kh-'
    '#g#^hR_)9nJW%NBZh=&t(hO^iOhs52v$I=!F#v}V4m6<kT~pp!lm0gh62*J7t8YK;M>N>qb9NI>vJsW9oXbYAvIs-Hr^-'
    'UP)LJzWo|TUC$L{>`feB{&+Odr~^Z3W3UL-1vH3r*e&XqFTW1pXL2tmO0c1p=_`DWTIIM;vAVN!(t0voijk3(D=`t-'
    'Sq+)k3(plC23o)yQ<9}=f<%>ZbBDL#uP7zN$d9(_wt$-'
    'xQzvZymjtp~`_Gr|zzQ%C5X&5{g&zUnWIUe7Ly6hQdBa%^CdDk~bz#leY@K7c^bsn^Qci%m&v!a&WGsR8tdUn7Mv(aJK+KM&'
    '(WZP5R7$6lq585=QlTVR))LAQref$wwiTXX>mdX}1b|84#^|Ius^zjd}61JsxyQLX(?Fo6FB7=>kkV%PH~XMiHRY<M?~S^(s'
    'WqZZiAZGp6Pk@%-'
    'GpEkmXz=Ze%6_850F+#ll74fzzGQ0s=43da$MSI|tqaWerd_q9(YsXom<k_R*%d)O<Dj;w@llD}Wp78T#58-'
    '}@`+xo=r3^rrr%e?|GF*G#kc_F9Fj3z7FPo(QS<0UqdDWOY^KZN)E%Ft@EwpDVNq?t7wmkc2d^RoZa>UdLMOu?60|+6aW|l)'
    'Fx$iU>;=`x}m6{2iczn96qim4Mo@kv1oPI_T%hzm=mw-PW`0+(G>t(uHNJkesEai9sEKAj`S{?qPa#~#m2s3rSnW~wA$)Cys'
    ')4d>wp+g6+edOKhbTf%yxDWJW;rXAieH0wxzwo%~%G774#-G50$0>40DC6H4b#ZJ+5?zBO6|s-'
    '6r;sQgr+}`$lVP`$3;t&V&@Rkd=7c~cauA$XH*+?RoQGTxK_-RVX6tT)hkHf)BRJLl_u$y3XX~AlIyrsvV7bHVPLzi%+Eh2s'
    'm$k{z7Gd%;d{eMWyDEmM+HS@SOC8SR|8#!gHxt<%BQlZrTCB5|27LbrxN%|1%}RB-'
    'g%xM^$b4u3lv*ia%zx7PVy*%zDtF?adZ6rO6f^j~V+U2oWcz9rK}%*+8hBG8Xg_BnBq_j1EtBjJ6NYt_m)}UF{)tPXQOhA7h'
    'q~tDEr&2UEjZFR)D~mfgw^$Cib6;8g$I&O`QcJ?sRaDgroThl3e8R}`xBPOwLJ3=X9FV63MnW479?_JltJi`^B4d7nW$Hg4P'
    'ER8{T6*yg*PLj{Uoj&0au&3+7tT-hTq&_!393I*p>BQC2Q?xBk0@Cb3y~@!X1<$TP&|ms)Q^~Yl0adJ?|?lwH7F|X!tpJg*b'
    'CfIsKW;9{%g8OFnI9e@r{y7;~3og;3gyX!WNK4N{_dcnrD?25f3?^Sz{k5=JiH0>P3iUFhy_$e=h!Osv}MefTT4`Q{YZf;7r'
    'W!W=2_L@=;>)^_xUXU9gC8ARF;SRh1L%||n}*>&c^8JDdH28m)u-'
    '@QW|uSN11i5jx$7dpF&p1*i>p(4Z%L+G3JIYFcMZs%_cAy|&diP{2cAKrm{Nr0#$2{xjO72X&?m4emKhi2PYH15V?X=L4a9{'
    '>@0tc^r3%;wF>x|p>VX9+m2`F$Kv6&H{wJ+!!I4rXFh&@ZCZ^;|?7)ZM6{FmPo7dgTC-4ko&a8K^nNdy@2~Q{~)o;#b~MNz-'
    'Dw#u>^pjY=9;kTxNTKmBXVojRzLRLY%5xUy2L#SAZ(gMY1|3W2Eq-~&*w7rc>vY@STVRtMk1cjq6_bv3{#em`u_`-'
    'DZ}4d0R@EgOc5vigqC!6-RPF<IJU{({&!+xW6u%kwC<XDI960RrKWnIhVm2W>!29@r-i7&BDs-'
    's3e{ZC@A<Y`;|@aWB4x!aoxeqv{M}gMkGg1nOw#zr(s%f2u`S<4{hg%`8ih3PKg}(7X8gzJ?Hiz`j5ID^4xdNlX^@=Nae4B='
    'K^DXlrx8>SzLNAm&K#>|P6`daEp;d0Ge+#bxKC(=%rAHh~w~9#WEzvnpCa4_fMSJh4pAoec4b*c$!hO0UFP$*IUtqj`(8H(Z'
    'TIsCBtF$86Wrt>lSO@PhQEqo4y7YDezRB-'
    'g>^EyfQrsD{mH`6}W0pM0!_Yu@cSDPrQz^Qj{mO!&s<$B2`fEUg2`F$b*jX76N;OkG!Zy5ian*Co)6W!tmZb^|TIChW{&0(q'
    'C=DLC<$LOni73|V-+IfPK|-DujbSujc!9HpenBfT}Y<^1~(os*X4N@L?%FCKkXJRir-'
    'S!b*b(F{5azb_=vM1g(aJ|oh*+WkIa@x6CMIK91}ZEfr5O;_t2>AB2`>XPvIG-zznm(Vn^2kzwXG^I!+zg22d`w>eL<R_I5R'
    'Q{ry^HlukRYescym~eZ-1Qie3F~+1c_h{(*h*YE(g%w?)^h^0b*{{jXF-'
    '8re5`x6)tMkHHU!F3aeVS<pYr|tS3QohA3BY%26KsU88M?L(Um7FQ8nS$jI|~=D4UPRxJ)!yGF^|(MOCI;?7SPEr4cc3CIu}'
    'sYY4v93SVdkaxwJ5V;M%Gxb5G}g5ssuS!lyCA|un~`{L@#6mKs&ofz~Y7JD&t4!b{f$s4!Os_V3GZ(>)={}fipryT)*#N47|'
    '@`x}9A17I5-XOu+biUWuA`{TyK5k;IdyAFbh>#ZoJe;V%a*(pUQx%OyDqj6*gt-'
    'ZJn`T4EPg9r%{m1H!EJ4PWKi4(6w*Q$LCI2|t({3JYe&{mhCu&p;2&5ku{o3~Rda9%`aw|+)oQPXow-Kxl&MCZzc3AJODITI'
    '0dNxM{ey>kDQd(0*mA8Us{wij7l$G;EG5(GV(Thda2s&%w_`e{z0=`d?CKCaX^vKRAL(j_@8?#)*A*0&KchIGa{8R+8opvIB'
    'QmY{8a;P-1vwT~~W2rtY+z=gk&A{bBMvC#fWaVZU4_-jI!&u&WUemZ%)O@&2=s=plv59jbg0MUl-'
    '<T*JcIp>pX}KhxyAau&N(D|UkS4KtZu?K;tZO9u1g5VN%cfiaHz@8&>7KFgzRt_V_@My?m}zl3wZ84b`vm^GPu3l=6h-'
    'lM%4UD=NW&;{_b~pVZbboemb(Af@K;|E5AV`ygG{A2F=!)0;vN#<eSp~k9IPpsWoQxpOn*9CM*^ZbEg{mr+<Sw<3_2QZxr=Z'
    'B4inyLeab4^;Fxu-9;Bpy&HFuZf=7vXHZGG|$FMM{?t5W&{=<n(ZVB*&l6ypQ=Ni5-'
    'XZ&S~E>#P!PeErne5)uguK$00Ui!;BTMqFwW1>(El>>nlZ{=QU`m*3$WfL8Gr$eZu5JfKI7Pg&Rv121<j<LpuNVmm?#7feWe'
    '2nx=ppI?oUtTAv7x%P6c&WBZ-&CuK$IuiAyRl#LhOEFNzZ3Y<(-QqJx+1j@s(Vqo;+aF!Vy5;WU=^(#m@M<5T-'
    'MI`E9+Q#{x*L^J8NXJ;qoS|=rKYfjQs*ik0*U;^xTm0NG%{b(thr!h4L?~+q3M&W2lFlSKWMZhtH5iTS0!A6FkZ{L7AvrJK~'
    'r;`0Fk29+56!VVp`55lyb^=>wVb>>=uYYPNG2R!vnGCT^Wcg+alZ-'
    '%QskvNG7Ja&J972c4wdd*ZF{zxFPT1$DGkHo`fiO7vXlGC1`aV3s=6{prGhnJSD;)Sa@YU)3Q?3pMK4F^x7e=snY9Gl%sBXr'
    'L_;0FBNjwCxB_9c8pWLRoAPQo7PHZU*(LSB}as7G_Wwy}Rp;3mNcG|F<hrHxUYw_UFS*W9s#dX0r9Ep*6Y3Z=IdNH9o;(Cni'
    '<O9d#Z}q;~nFiylW@NB^s5X=qKk^e5&l-'
    'ft?(PXB{pCJGB?578!ZW4<B^3>`Q7CNE>@3$Q@ga@)^b1^P`mSP`ffxW+oePeeA@6KyfyWx_tQWGjH0mb4$_Zt+$o<7s{JjM'
    'CCCK$+3!7^vb!BQXYc=RsSpvpXd%z>05}{oW22Y>t?C9RZ5}r_lK4MALhE)X$nbwUvo&h98i9N2XeoMCIv}Yi>R<7XBL^z3m'
    '(WjD)x|Fb|?>rM7;c<mLM;@kd&nU}@R?dtXE+&+7(nomgta_!K{5<7JmJPTj=zjjJeCMgo0`DF#)3I-'
    'NfFR?zpRe(#wB$BzturMvs54Tu(fI(dQ!A;<D%UtlE<Z^>inPM{OM>9B^!lq<|(-plj##*Xv2)jx5_-?N8q;-'
    '%1K1sbD(J$`<b<;h)aQ(Mq}lg@pbEsV}?Vf#a{p_+t@^R_Bm2@|z!ABM#FOT@*sO~FefvQ$sp#BO1bW&I*oi^<XYYa{TaoVT'
    'sHr$2nHq?#1jPO^h&>JRFxA-`Kpc)AN1S@Uo1`xpCJlJ?>4aH-rZ<k8~H86oipjzeSN=?&CN`cEC;>_%kPtKT;EMgpd9MS!?'
    '(N<C6ZTDvHHJ@hG=a`-'
    '~hyhs25ZRWK)3TPPGk)K@qM48f$#wR%H?#=qK>?fzEwiVSc6StJK#R9r9KH$x}#N7Q!252CSKynj?x~#dPBY;5>pA;$quJAP'
    '(k9_DWa=V=Is^6!X3vGu;eqciavVdQ=B;5q)Kzn{LRs)9=<FMd@g0%xR@(TPad%7Z=j-'
    'z|}G&b8U=}Hpk73wMh(BZ<>6|70tCU$Ujljs9x9Yb7A$!GBDFK!@IUe&vG9wf)H4BkPCQwl%Of-'
    'S))LFbLuF?<1i_*FKb4?H{SdKj@6p?r@ai6P8tc<EWu#c6K5*LoTCC&R^CVa<t%F)*?w1~8W=iF=r!R%Z<jnkobPx_rHscRU'
    '1NZXM`{WJ>WNtiUmOoyD+%`gU96>G^l|E^=rNFL}&L6<8LSs1dF!TNFzv2s_u?c}1F9GG%v4`!lI+>m(Cnqkg^_W$YD~&q?*'
    'CQ=PTwY6>O;`~VU|I_Ko)oPV?rL{ZTxrXx!s67drlAOR_hO{Ge`CSrMj;*>{3L(+mo;b#6cD@VA6+LpNJhx{=AvGG3)O_M>G'
    'U?Iru(F2<%)-cM>w`zHuG{&Ka@r|)sV_LR-Gd5CvVkQ6{K9GoH=l1G1*&OVRtAqvi5D=v~M&sXE<sU~1{SUmohxk#Z?;nEie'
    '!=(wpovI?K+Tl8KuQS8caF)=Dc_7_k`3%75H$t$A=nv~N*rVd%CV5vUBQBB3c;_nn1E&U^ROHv35GNZPhy2W6auyN1*xPX5E'
    '(7iak53bJolD=%Fu2qJY1l!^794RA#E1UU*jHQ<iN%>k#y@sFPd=iX<(I2e=fVkWReA0P2Ulg%j${Wp3UnSlHJg_Q^~<dvU2'
    '3FfFHmrLHNu8d0=;B8Ou^0S0ib)lMzfs^fdNgu4&Zw@{l#EJWGjrmv%dA1E{QQK^|iO@k?M)MF}c<nj$Msc@CU%MS^kJydsy'
    'Q#yL)#Ymj`PIZS_WJbQ^@FIM>~%gOn;EO^x#<tYmQ(mn9U*l-'
    'Ai`x!RF+vp9&;o_Hvckec5yVEWT^z690+v@BWx|h7;zIe<;@sHXpsv`6$%24H{lMi4(D>X=|vGfp)04?c}wP}t;<tlPk5pCI'
    'Z5(M`Tno#*VjqEAQ31Y<5zRjCTM2`Ium3XZsc;QeUs22mOQm|m53EY(L+4+4cApHSx^t|>pAN1Ac4*vpy9IO0%gfW>)VhHuK'
    'cpD*Rcf948FGBPju<hnDjXCV`ce~G+m$g^i?*WWB4&ajpW`<fpOmL8Z%3OrQd|rrwr41n1AbDj+6)V5W7Z2Ov!~L>tGp9Bk9'
    'EP`j3kkJXe4}Z6iJs72n6c@ZjE+q%l02xo0oLe^W~_De5AcHRZ$Ueq{Jnu@uXoVJ_)HLMU(5_=h2PTsnQ_hFd70zL0o9gbL9'
    'lG?(*1^2#gC&#7f;04K<)fS?#Fo$VhbSabjLf^)-'
    'u<bw1b^TQADD=qi24(i3TWngESk2luBA)Vr@EywVk7ti?jv32gn96_g0j*F%(yapnhcQkQsiGe&V6wc~3NqY8U%zwxqQ--'
    '&8hC71xKs*2Dx3-'
    ')+zqk7YIKRJ(PyI;q%rN(H@21!~Imp<97`8sV<boALEEmgX6VBm|_5$ILf#KALr8xTu#)<eczNIv}LxNsh!FY^XGxcI62N$E'
    '65=&E1CdeK6V!0!)^QmBcm6tyq<@3+v}&3esGk`ZHNhQXc9<rf~LNVE4!h4TPB>%6v(X=AkR%F+McuZ5`qByvgn$7ZbIn0i`'
    ';~q3;Imbb>8Y+j8j<^ums`EEP&S+grIcz>RbHZ`x$d5>|H_G;L2)vBfne6=M0bD96eaD7gipYS6pGihN}`056cKVPSSnrIyt'
    'FN4rfsCAY0n-v)fxbqxvNa2*RNbjF9;e2KYyp9EM7tX7ZQ*QHZiO?*OJb)xftm~cH%svH7OrbT6zulag6g+d9(Hz-'
    '>bD~pv*^4q$}qL*K+UHO`eu>Zme#{l^~hFwzyofkNkkJkH%^g;!BfBY|)_eXf97?D_JI&!#&<%YC3^>_5>XU#n#)3*(im%6M'
    '<+cd7X{n@AJOl4?BT;$oBUctbO!BbEAV`Xb@ds=JL@0gn==aHux1?jfl2Edv2cR&pPC)CrL<`i7J;YG{u6%*?wLtq6KZM1kk'
    'JFYS7bq&_}q8qTH6+1giBFr;b7PHy&@S8$xVN@FH%e3|&*Y~FiNWVB+cl537A%NuDs#cklBkpDu)PZGP0Rm28Jr2k<g`hOsx'
    'AVQq))ao;tyJu(1$*)Z3d0ty9>#8k*(v6gzjt#VP#o3?L#(N<kqzXe@cggLK4_%7^IPM*8tg%G{N8}1rwcOpa`_Fi{chtOcV'
    'QTl6hjA=H}BW1h_fO3C$q8|^kuzxcrP1@hJDmHu+6sk1LaC0Z#>hjMV%~PPl;of46hd}xzDMK&3cmR?bR!F$%#^4VeFvh(|T'
    'VDOo3Q5vbsiSRSkUpfUP%#Jn%)Ak?*JX&THR=#8wT`B79x%C;%})m)lEW!GaxWsv944cY600Ep6?LxmK*<vCu+y6oJq0wnq<'
    '{#dWwzzQT0YY3as!><pdm_jzh69f<8f(gL)xhhc?~?!p^g@iEXbkuj9=B&T;cH{9R33<MInd}>X&d>sNQ>h|e{qAJO;s4@Fr'
    'hx^q@SusvY(~W6pfmi9Ge*XNGsAg!@jsl$x6LFcT(7RLtJ*s2Am7Y7r-JF8-'
    'SW+FDlqMz2lM??(BqY6<V9f;IA*X@xZij@2xH2G0j`7MX5lJdZyN{+h=cdT_>JkNmZ)Z4h&sbOrmaJcnS6nZCnnicr9-'
    'H|x%4hnN$-'
    '6lfskv=YT6Q^q+7;9s8wN{v4pdM9*aJN{Y15{hLd_&5YIv?q&jE%WH>@D1Z?EY?!AwKP#}@*GHuzbccD_@k&e_2*pDFi$VI`'
    'm`T_Wt3`85gd6B#FM#USrAF4T?}9xL%A5`5EAO|tuUiDQ%;ZhN>o=iz8hI=6r8ZP7<w&i)Fz#E9bA#zu4b_Ff2BA*M}=c8p0'
    '$g9s`g5#|yX3Pfwm@b37Iz&fp>n%Z=6kgyvwGcx`+16~6Oz?)Ec8Oh1!kmVJ6QfokNRuPkP=iy<$|KvLk!op1BE1Vfy2VUo<'
    'v}{td*oVRk%-'
    'TpY&$5s#gt6HR!fu2SrdFOCk7lvhXqX+0d~hUta(N_htAK~g>8j5bt3G+Vep5Eb<;CoPr;Ok6GxWrG6}PSK^=)`8uFhpy%<j'
    'XoS(ft}rPMJ7(Tf@q7EU}AUtx7zHu+0+SA-d<Os)EMwqXmh&I^9a9-v-'
    'OH{Q8z2#dUu>pB>f75`SfE51QnB5Lc1zMkLb*USKpsIQiY;eyhg6#|)jxOrTh!%5~eKyK5GOC#;49iQvKkr*t>T~>>>KdAPA'
    '<y-22c#Q(+0w-~7@U+2~v9Nl&NAP0Dj34Vrah;B`gSj_DH1fnz^&GMBozNYiyq-vWawxQLwx=R2h;caS{it6SKG!r5RPtdBx'
    '=q&~F<0fWv>2k2m^~^m+!wqy%w&nedUsmw9FqVpkczC2^PplPeYUGW3cgC$0NxDmABMx=(pfaM*c+Y=<I<Y(-Xn`<c%-'
    'N?a5s!`2-eNw|9z+Aa{cA|v?1?r)1Fr02D6(@#t_BdcNMuRL-'
    'T%f?c{2^HQdQi1nWsXt#IJ?NGq7$BU|ZDE^{w$0W@RGN<<!dMsJ?<tK8atqfY3bRzvzjzqh)Q0gsfFN^Y6rPgl&<QqYAO2~L'
    'I#Pv*?=?70pY!oR%eon06n-*f$eF0$HO$+ej{%ndd0<G9J<-'
    'sYf02FyrH*JFWeP`zy0@@6l3DZr<`9+qPbRo$yDlqkHtKz(Gfpvt9=Zqp~*86Srp|2?WRZxRyUN_!g`Hj~l}6fP`b{jdq|a}'
    'hkB$SyPgD4?ihcqKS$u-)&Sh<;LD*YNiU${1h0_QkL(KPo)#9f}pxoH>V}wO%!1#IkPz5#}~j<CektmcF0r={L`H=-'
    'R~Z5>I?A9>EPOIZ$6n0qXlwvz<3|OYzh3L|2GycQ9D#D5eb4tv<d5+!pBy<1UNa;Awbfz_mo?J85k`clX-'
    '@Ts5P2%ikk6<#9qL1<w11Ka!g1t@7URsuJL~!+i|K{iJ0^j_ri%IVTz!*01L6uWyBL97Hly22b?|ZPk7&cuPXv-nel8v%Am8'
    '=h!YOrFx2(D~zWhB_L5&-lX|f&nlI~RBZt&WI==yY&%G+4mAA3`tpuoBaAw)Si8O0?Wq&DU)D+>-'
    ';%R|0AH{_R~EFqp@S8uW)r;Lps~7O8n4Yk;S@}HyAe@5M|4b};q5KuQa*Qcz4Zl@V>X8*Q#{i0S7b)^kOnin5N1*@Xh8OTSd'
    '9(Ano(^u%l9#Gyl8_w73Ee7V5~wI{J_8%rzmdRu4P&<s{L3ja_noGV=<w8(P&N0a0M*C>~fL<Fqb+9MzbPMYd|1DiLpE8q7>'
    'OZS=b5N;IMS8PdJ+MoPsKZpnHl0FR?R|@Dyj<NnQL(j7CGn@hpCHMc5mmX4e5Ch91D>#8c-OdtSp&vU-'
    'aVob4Irm$H`cR#iX$vgfP>@uIh}hsutN{jFp2e2;&RVr-VMIcvCdZ@-g?I!;vLb-$&;SdDay9P-'
    '_a$%X@*8OY{F5y3PxlOhDG#XF(jf@Gs<*-Ux5<}@SKacIMz^Chd5Os8VZ06O!h4U1|U9YKvCo`jR^mz)6hwiG`;oj~Ckt-qY'
    'eS*n4aG;Q?#^6m|@cH7c`J*a~cyujH_Gk3{|lh$X`srp~k8P-'
    '+z{v{4t2YwwbIBhd%s+Od;?a7zesU|Qy?Hk>~IkY`nyjE|{EXkn#*ckn!d;xsX{o#0S+8P`NlU{}r0Sx;kFBOHe9@h_86qZ4'
    'c#emJ0Z|=P|ni00^J}Ce4!iXpfo_k07>Z|4M+$eOpC#WS>r_sM+vC;PN7K<akfN9Qj%0UEwmYe=sXHsMCtQ{z01QSy&lrogF'
    'TYT(`?m~k{*DXJR>z!&EWexDRcsb{Xv6l5t_Q^m&!%0@Pa*deMVC@k4Ek|q>L5SHtX=50`M+Z%_DpmT1$b~cT({j(Ug~ZFLg'
    'oW$<L}hBuK@_TM7fgLoUqt8b4hX!zpKz>lqs)hc`bGv17$TBqG+}Z<-7)ZrHS*l#h4r;$>YMq2VD0er(b(&d-'
    'wjaqiw{R+!Bc2nqUL~Y;*`2D4<4_SFv*L63FmN)!EL)m)Jkb_;k6B`Np*r-ghcw&07<-'
    '4?I=SGA&~Av9<atQQ8HY=c8<tg@#@eXnwcIxa6Pju$K`)`g`XESXes$xPe*APH9FmCuG`~wSCJw8Spf$Omp6U(4V1K=!Z0)V'
    'RkNmS7Kzt{OCp-9a9er+nY90}{ki)>p=VfO-VG15OT19F8Ko~zlT+53;VVCwb(uG<ruDs7;a{+F5O#MbCZIG1;b@L(M#|QY^'
    'S+*#9k!3@55L2!-'
    'P1EpIxA7h7dMtHg(ataA0k!eel=0V_ljbC(P$s*LaF@LT~iSLk5*6jS9p$2FzwVm5;{aHpn5kbFxf2yXoLAc@oNU#8>BvKIm'
    'CHuDhyjej$}5w&V7PGLp>qIWyOTXvix~WtS~EePERMKm{Mid6MDH&eIKFj=MMGEeH%L+JiD-'
    'w1vfdYB@hjELzB@i?1u!FfGF48-&S}UZUI0yF>Y23j~G8Zg(tFi85aU_0~`jN+(aOa+o7g!_i#eRO2el~*F-'
    '8mNvPZ}k%ur%_c{Z?PyyP{!bBOQ#b8FJTU<KZRRn;HNSIz2_1X&HwQBh~SL{u{S=$2rDYL(len%=qv$38flnwsDKf@wh>M?^'
    'tH3B`HSe7MJ@%GHX41Wdyl-'
    '<Zu=sl1kThe|T#!+lk{wI;iVKbdPa&rn?F}&}ZB_LCI387#5KQ&k~6n7`OF_i;k+p>NfTe0x{4b{%Y0)FJ}&Uxxi>t(CgM@w'
    '2QoGM=pP-%H7PH|Cw&oH<A)+2cFMJHn6uViIv6Md{0Tu&$XAxU_}n18;Bb=3DaQLTx-'
    'x{IcgnCO&TqT3SQWT9|P$%>Lta;V}?23s6N^?0R79oQMTU_SX6pki)m#=-bzTOi3E7G2xsMpfX8-'
    'v|zpz)f?BNVb7%2`NPnx#c;{TFv=xz}Ciibqq@d)fvp#f2@Uz#ToUv7xf8oBqpRJs}}kQod=#pID@}-'
    'PdGdA%%!s=k=ezU?}rjmTj8)%9PeMh1M9IPI@#q!8wVpWAqu{|PcWJ<oeaqYNcW-'
    'x+I5^)U9P?Ui!LCKXeCM5#1zsb2~D8zkpMbZ(E5TTCl^68fTS)45sum-'
    '42F*;A7D%_qm(E}Rag+|c5=<sln=cQ;efs&`_bGbMR`CRHV*9Z!uIwk4q5)Heq8$mg|UQ1G%Z$Fa=#JShXh6Ze`|cz^ls)`4'
    'JZr~=NAdUV3JO#sfeKd&31D^K~EM^%{o-Y(!)g^(o^Q11*9M;J~38u>yDzvGYgLT(N}7&9cm0qn{7flrU-HoXYNvrsO7h?@v'
    'm;y_AN`WgZDkBocR3#q2_G=#0owTUbI4MrF>z>eFvc*sbM|)6Au&dOPBY;e&E7zm;o{w@~<t`<6T#2(DBg%VF)q@Nfpl1zo='
    'IzRt7e=&Uz<pR~$G=!K0Yo>iO}gl9WwMc)$j&FP?me^KQVe>bY-O*7&kH@vP49W1e?)=*&-'
    'O)`IWDILKWUtFB1obxsZF$U9u>Q#NSQ9b*pW*7ms%Jt_6rb2_y#Bn&Clx_nH&m^SKRsknI|=m1TZ06xkaYhNXS4F+$QUkUoA'
    'thXi9w9hoc2UD}Rrn=wL4J|j=jnHoTd@rqoLmyEUf(VJ<UcWV`+bPYAV8FSfa)1Z`5SRDQ6I4Ld_Ax3^$D>opxXK!w6`89cC'
    '-XeIjfW_nT6QT_mDATbWb~dEsxojNWd56v1ezG_VKzSA?jhETF0JvH->i*b_>!fdwDZ2$2Nxx=K6@<Be_NrTPwLa-GIgD=HL'
    '7OjL+|48JWIn~S?T_DHu^7fU<;?g-#-M)=BH(4{NOj(S5}zNMFjemcyd+r3*pp=-'
    'DEPjDN$p@{Pq6r<#%a7{>J3q3{VUsZHXZ`f=0-'
    'Vfi;`959pkuAuqRg0v3_+F2`w0I<A+p)s=}GH`^M}`114vfC0h^Rb!>3A)#H?+gxAg5SZP*1{P+lj*>1ca@<$#T<LI!NsP`X'
    '^7&_QYa|nmq<Jf23uoTT@6f}edMGkVToD<Q{OfBQ8?fP4m{*{rRB?lh{M9DXimF4b$h?@)gLuBVXlIEtl})+lpGEPUkU!J8l'
    ';|%qkeX`V0$=so*8GDPNO)TfhnXvA-OvsWgb!i)O7nt~Gt+CTtBa?=!EF^OiMMtkz(%}h%dLj!$(>F<84dSzstQ5I=4q`Bzy'
    'Iv>BcCVcm*xUJn1PmLkLksTpS_XqGRrIT*tL^&UZ!X;xOt1`E8=1!a_`1QDxN_15E}zRE9RG%syGV8ATxYP6Y3&@eF{pDh3#'
    'CdX>moGEdmQw!L5?s(8TV^@!8@I6EthxE7csG`AiQk$Z^;=DUtLzo`eIsRYiUo31ifhK>=0Vp48*VKcuEb(#p$SbIZ%%3<;<'
    '!)TL2(;+d6JH1+@;ZX^VI?2w(YXk7zI^R5Pe#>Wa{?G?5C2W&X)`yU+#>YVsSX!q0GrWPb5C$M(8p!hFMT&E~phq*O>5pgqU'
    'gCeamVoctT%1#zyR)M^rX;j$?<xXYRy(~*Pu;=^wxaIa<fnhMJo!f(HH2&FPWuj$@{vre4ma1qCM=D|dMTuW(1id|c_RBWd5'
    'JwL5U%`FHT}f-'
    'Y`!~|mG<MA@zJ;r4%l20R?5#oPph?W^R|#R2V6DH%)6ZpdBH2bd#!HN`0(*l2KaAQUGORThH0elE)LNZ{1BB-'
    'cQw&Tycyj*_r_|YB^WgYfNF~hdYP+C6G=7<k7@)-=ufnmihh-sy*L5b)6i&Dv7!JVb=j>u~+9hNiywC6MmC9Lo%<gTDW^-'
    '$~;jV_wzRPRSa>)!zrA7w*RnWw|Aj!o%IC3g7V2(pJf|&NTY%rl6XcOJ{Y8FZc_<GON+xt?S`1eoL@zRw|K;V#tS`#}$Eq@m'
    'u!kwU`$K}xQG3O}c(5E-'
    'hq4_ZdB!bM&B^9o5AVIJhc(zuIFDRCa5dg%IL*q!0kUYjAA@z;~zeaR)_4DL^0f2SL&b;gPYt`0@F))PlSr72@-'
    'j|2qu@C3FqUD5$!1xhnVnt0RFuo-RAx(KBGw>xoL~)+nern^N5(L&!4+$A5r1TscKx2}QHA1}hy$}wPj8Kml8|p_w5FEqcK*'
    '`nR45TYzKanCPhY(bfEuS8KJu31}io|eF%a43`XR2Oyr4-'
    'H(Yx<q;?@*I@pZ$4R)k^3>Q7hR!GOc)?JCXgZvgP>?JmV>BoHmlG@-e8XCdHWqE1Fu-'
    '8gQ?ov8_0d`d`vyJ$V^#j|IIQXEBkC?^-N-`}3wZ?K{J^kQ)BgkR&gtQ~WjS#GQm@G!elw!UgWDY0$>x+p^xuwoHG0d*oY&-'
    'E7WpQ|S9e8e9?XV#jD@6Q*Nc%7`T@NhoSHS#B5FhUz{)2kU$lv~aX80)kUAaXCuw0m}028fVqKe0{k;+T;BDy<V+wQUhkzV@'
    '%P5<Wieahey_eaxqhH+KRand#-'
    'T8q5oI9jyDba6VjMWSe4g*qL!27A?bw5kQrlpa3oBT!GVJ1)WFji?WrF|R=xUpjZw3o;}ZMmqsuZShY^QbnaVu*_ox(pmI*m'
    'ud67T(5$9zo;fHMEr!LH~@PAyx_DMKPFg%!_BG3u_SkkGTMY)k{g{MOLt5~2YNQ+F1YktvcZD$d)yQ_W^hVXf~Md!m%3{4)K'
    '+@zaW0I8OF;DVy2$2-zB*#CWXN4<5#VFLP@1to8QY_6D31ftqYIrhLVIe$b3-'
    'JHmPP%N~eGZKfW_{;6EFrl(^m7(n3Uo>efcejp@dt>~#%QnO8n|FxBCs}vgYm{pIIETJ3*h!rvGJHYv%@aZuDaT7#r_xS>^B'
    '3pwqBpaG8ycmRJ?>IgOT`BEAvSK(FSaDh{ltTe3J*d*wEmBLS7}<mbF|*{Jfo9gq)q<QIS?^<R_pZ_8~Ufe{3${BkJmsUXdf'
    '?2(|-M0=Up&d?W-Va3Z_Xr%-'
    '(_OX#H9GpOlyv6|b(;s!_L_DSHv6lAsW0)y!ntlZ;8Hjli2|M%^_$n4b*;tp_+fu@1OZ2>e~nUBEI9rj6f7fL*+J16*S-'
    'ZH9ep80yFTORAbu;nc>$0jqhuMnB7sc?>JHLX)TYC390=z(PV8EvNTmOi94F2@hWu7AF<CvDm(U1ynd?st9a%*j$(+>zl~D='
    '%+U@!W`u#4d6tn_G|2)!?flM<{sX%L@VRlp$*|lpS89ZJH|igaz9E83qJgUjiwR6$|vcSVz<)<7Of5Whu@;li7<X0ys&A-'
    'lh+B^me?EpyVEP`=U+5(lf4hr$gEZK@w-'
    'hPzE+pZPLjk`_TR@_Qxyu_jb#uq=%Zv`+w;`j9CZK+ZyvixwRSPQI2k_#@hV_}r7+c-v=f8d*A2TLZNIli9L-'
    '!Mc6YQRa0G5|vL(5g4#^1K-'
    'Lj)c^e&A08beU)kTpp0_c<d_Z*aGD7_iuw`A<FZKSMZf<Ukdwnp>4c?w=mBb)<hqHGd`7g@Y?CZnE`AcQ8P1VcS3^T!ChdER'
    '0er=4(Jtho2~s&cgR>OzSZ1SLgovVt4EhTa?lojxV@weNrDIG0T0BB+6Ys)idP{p>xXa&!H9sugkglErlfY0j3Rf(T9B@`_r'
    ')yJF=Q`-Gn?6ky{~lgNgMj_Lfgb^{iFc&mv`<WG5WbQ5(xYB8uS2<eM6b(8;AQg=#ayvfbj?W-'
    'BNFCfZT16frv|QcUU3PLj_Up|1*;=IV)(_`K0IcE@NnoMVk>!9fdxnM=tP1hiP=RP+)Ky6a^IAl46>_x$LauzL2?aKzK7u31'
    'p^%KZV(x<Y;HNcz{`Hmsu0sgJ?Pr7`V*lB@IXqONk6OUV_Y2!v(He`ceNxqCn>F$YxfkWxcRN>zs0>4A5A{e({U<M#Q}%fc0'
    '4*ry~=x}BSqca}Mh0(5kBMsn~ukgZYy-j2EtDnntbz%H%s1r?}#$E$^|ZB!};cYs7jqhd9yxgyhy;?WHp5D*t?3MsO9umhL-'
    'i49gO^+$1`rR=P2V1)yBaT{fN<BYp;=D%}&Q-PO>Aq=!xghb7-62!j810Gy%Le9^RB*)_QmWYcE;0@E-'
    'S33+oH6fr+;h9=sRRlO>3GV(bx>@MF&c!j=Kl==kLl&Qi&GC6>JKGqnm+s$&XW39NoG`3PZ`d&=0QW=*ee_(6ggrjFd3OS!D'
    '(zH1)c3<Iv-'
    'Q<$fKhJ{vbozZ7;fSm`!!~Z!gN+>ej0zX<7cXpCcDPdv}G5%wt)Ys9^%zYa$<Hhd(mO^r)AqBX$M||Ys<`87OFc>jiYMLLB9'
    'k~DIO`$w;TzcgfM9+jeFNMDkD5`RBKHOHuOnZ<b7P07~=sO%WUF*=CLn}*%x}`N^Cotwi?+632I1$tpBkKH%+k7-'
    'X#RNO1OYl+#(K+VyFWaJorQa_kc%kkn-'
    '+)4F72MQu_m|3s)Ze76~45+lUK_)fo4cN^b+#!wK434GYW84jeh?G1Z0(wzMnApOdy@zN*u|rl$+_B7=Dj*~8zx&)dbN@(EV'
    '@%y)_qhFZ2B6{^mT4<|pskW(L~S0dihGuLj3a;@Zf!;U-~gg=E*IekH3^i!_hK8*QVu#(py-'
    'o*&sxTZgUuiygWDGP|fJ>(?b#R-j+Rqz;6q1rbL-RlQ%g9Lxd<TO8!$POeFqTerhpFfVLHxyEr_JX$KQUl20bGfD6b)-'
    '!R^VmRco&HHuQj9D}m)U{L+)kRP$c2`WU{KfFQB7)WeDPrKOVMmfGx$dqvV*m19`i$8W*(ho2G@^1`TmL58E>{g-'
    'Wzs=1;=aX1}i!0yJ<I=!dt?5m{g^RnCA7LcwPccKJP(54`I(dM%)C>hrI|3lLW<Z@>(e4PeVpFh~NU^nvDNuy^;x+3T1T9zt'
    'IbO2WtA|*u};WUC+1*#{Nz&h|IT)654f-acRScs<-'
    'f8_E7+jTTwj#qG~Am+Q>8K{DvNiB{Ck@l1w~zV8JdrLWq#w7rMpZ=>qTAhr26nm7#363Iw^Khu8IcjGU_@8%((CGSam;#Tk-'
    '8Qfwn3E`F)aQ+)11JAp<HTurKg=)M<myWf<7e(!|JLV}$pt4QCN)Hp#42E_dHjmzFd@vmDs3Q=^V8v`67*UP8bcqn(q_$?Qz'
    '^y+<pmFp6h#iuYa;#Bj@ovT<gWznE{eEQqzZT>svH;F$$oEYjuK-ahb)2IVjoei7u%l2<`U2F?ojx7ZN8er|gkUyM`vfjf2b'
    'c>8Jy@p@{fnxq^K=S>kiNkFbNG}<*>;sa))%~zMCWiZeK_Kx;=eDO*0RWTU^fUu~KG9wB_tN?U3TpJ)b}8RO7OHpfu#B<2b7'
    'K>6D{S<Wus8^;Xd5j@Ikpp$&c<DK*(W&d@N7kKtwTa?5@d@lWpB$x?ye|T;b#TLkH;cp5NmrE$1D&`zwc1mvHQXSF+IdmF>$'
    '|TcLPYC^snj(DpGDbJA=vc;w;JjRyK9kAN#!R>M$@A9Oun@4^Z;m_C83#@-'
    'GEVkFZp*t7$yOYc<chnOwk!q=RVD)hUr*qVr(tZMW;yu%*ij5@=o5?a<478*Cnb?3-'
    'Bel+3)>%Aw8ySlR8yXw%9>(bXJxY~^@;@lj|fBaNMp*R3PsBO_WQCO1_+AQ#|0EAerQO_bhmGv@C|qj2z0&wf|KL!Oi#P5~n'
    'C)BCH$sqs?pvud6{?9R;q#*k+Z`7iLhpjYxmEX!;ACCZk&ivKfIpf)Xo=c(?(D^?hDyjGQ_KFb*Na*J7;jwotgFMmh~f;OV8'
    'NVs4v&WW@%Waf#^mqggw%Eg`vt3*=JIz`O5M*Cr#(%-'
    'oe@`rECBr#;<9FdsvLe0r7Ty2cqbCshYgnUKuL5&FP<IO6{gF~5$QN^hvk%}x4c;7f6fR+1gsaHM&=9`CuK4hw#!()md?JzT'
    '*mVZ&_?Dj7CnxZ@);ya17yE!W@1T6oqUF-'
    '?fy0Wph{P{qPVdyZfLVo|oQQyXpH=LGvKVPW+ks}^T58X2x^dEfo;4su%mhO>QIhv>RuNpu$wA2AhVvG;ursB&vx2z_a*>Kr'
    '$@HBzT&bGV4t%{5DmZW)~oLX+eda{GXb`pP~-bMESTqG)~Kp<oxAKcN?k5^1{XssVwa8vZa-'
    'w{NxA8GQpl1pZ?NN>>c)F=5=$9gd-Y_ZlFJwUXSqQ6<^6;vF*VE_U{(TUtn%a1SM^}vp6m`F82`DrQIw;TycSlgjf(MTD7hp'
    '}C(U!3Ly>}@E#2EOPDNc5R|_^lhTA+tXP8#UQ5qIc<5=k5AtmmYcRQKLl@oe{zKlKH})2JdYY94R+?NGT+^Cqp;UwO)W-'
    'YcsnkE)%2Qw4WepT~QvmRVpaohp!lT<>q0yQuFcv6l7Y608!;>db+)#efAdW8qh^3|LmXVJ}gNPb(f+Y`tqs-EpKv}#m8wGE'
    '?EtPA;1F$%n33l%AXj`!YAnh(FT!)n6MZj+)WB}e$rO4CStzh?=hJi{fSqROsB_eurerQwAu5@8!+#k%2GUO_we5XCyuUj4m'
    '0kqol<<R3nF5hg^X6lJwlu)Ho>H`zBi}wU?kO-'
    '0hx`1d#4@`;sTafG!9F%mq$1}V1ikB{u+^CENIFS>r0B7t0MTcPcU2DKuI>?p^mhP4SEWAzlH*4v1uAIF!pftBm_&)mg}A^-'
    'UmrisoqZtGht%=EOf6N-sTz@ZMHUC`7H(+SM0Vlh;}2ft=wh-MJo78|3v}6$F04|OpQM~=g?nFQeEU8<)cY%PS6!Sf{ThHQf'
    '`MhyB!WW3kAQr-'
    '`VMgqhP?oYpXcDW=*p6;>4F8yg&^FHVtrA^g7a7FR}4G#9Ohc*6~jT7Z`e~QFw$GzA%~{mCLiCUoi_N9$A9<K!Q+d<v5kciM'
    'LD2M5h2$n1w=QOI@z8-l)WlHFa4K7a5l+aX-'
    '#e0n9h}S@q@gTO_aqXL_^D(ezr#y~Z3ugc4jCVc9(BX0B6aL*W)#u_=Hz{7G4tx3;FDLO1Bi--)d-'
    'DVhH4g&PM$P!9JA?Y$J!PH7^k2@B*}51{hca6}k;BXa6_BZ9!cLnUaljtzMH)pJ`%y`oT_YNXO*V((MQWpxA(|57Oz5uGE72'
    'p<%A0U|!#e%o^7ZqNi4^n9J_E`a<?e~nv^P4Z}WNI3bLWVo0iP0L#{7ha^&L&_=BTA(B9qC<f;yoavws!&Iu<R-'
    'j)<JJ)F(SHFZHLuKk><i-$yv@+^2-S6M<+C6F`#N_OI>mXEgKPCzPPB7C*hT4HSAF+GAHXt-ySpi$qV2nr!e0w`*+u{{OhvW'
    'w@|1)Xd4T0R!|ozrA8h=osm`hN_D#}9V#5+veB^8!CK7(PfWy2(>-'
    '!=g<)KC8pM`K|YYw6NFa|DLatx(U&6Gf)PDzply7;9k<Mhy&?^8RbRhUWnvvcQ6vo$D5H4nX3Z%IH@q71n1)|~JzRNMq@_UT'
    '^B&^9VYtY^$`V1}i5?+PqQbrE*0TsqAH)QS^NHei1u3O(9F+zR38fJ3qc;%D_t-Jg-'
    '?Dj|8bIrDI?iDxU5cRJR>N&MxUN?*ZFS7B%8LX@}<GHOI=EK>60+|%#&OM`nJs+s)RH5i+&p1lVMd=dU8IEXS0M~sEIpT@v3'
    'HA8Bw$L1)Ru{?Z%iQ^J>BD~)MU#zeo!1{3U(0fCU*LG0MBWeQTnQR1rPon|!*Tspc0lPKdapAd%)?3QecJ}}~hl!Q;2&P9}p'
    '&^i`>47iQl(z~LNs^|${QmA1t#{2T{~65-'
    '97raodF!%qFTW;is(*K?Jd@O`IHoe9354zV0K&Fuy1Ht#ObRX}Jf$ZkYi>G%+RgEtl1@7@#+pBx(}ETIx^B><`eV(ZE+Luic'
    '*MKG#6hcfMcC>WLUk+8dgK6?!ak=B;C)jHhC7p>iahS5L(IcBRR&bY*Ga(Zm!bu&q;CVnk7sJawpBnAy@@(wc(qWtsbs01Y('
    '$1F3(rC1{mf>*-sgYb@tmN@gMJIc2p>@9tKEay1ZTG0mbnZ8RJp-'
    'C90Cu;#Q5QSC1||7J9OW+&Y<Tz|8%?rQvxS@?WDgY5zP4**Z1+`0q48}1Lue}4n<}c`?~+&i-'
    'M5CLJY%!@@THySRB}tF|JWDxaQ{fXdKT(g_Yy~8m}m9p5Pd6{(C<{;zTR19_tJmX3|>JS=3l-'
    'o?px71^<2FrFZT5MtFW}Hm8B1m|vx8{iCt@_f_|w4TT=NG(@12h6lcW1;PGxe)>73M-'
    '5A|<7)4}7HfDVvp9HP`DOQ?uMu|Ch$a8crLJb?DBo_213=?%$Fq1o9|UN@XxnA5h>Kt+It80b13ShkXR!CH<7H8h9UZVYM<L'
    'n64_LybW!@J#%S*n$oi8b~YIhg4D<__K<5qT=ce=tl|7Vd|Wo}+-'
    'yD3tNvrq~Tnw`!QKT7K#R8HT@&H_T<6<nqgH9GO_XllUgyXTs$rd?8);(222oST|A&hqg!xEL!TIy*1ny?MaLvY;%7>0+C<O'
    'U_cGBr>=Fig8H*+V?n&7SDgk_n|Rmf^j-'
    'b)`;u=*z%~yIT`_BRp3p&TsAuUn2SLz_Jh!F_MfabEy<~I94$(I<eZnV&)aQ@Gl8S=9)9*klTN|{PFivoBz~l=o2-'
    'f=SgkvxwGO6|lMO5M$5BykN7_r_)PArXJo;GgSegl#^_|dzIQKa<a4ldJ#N0p$RSQfdoUxfiW@7H3uF`bJ{*sxme`5p2td+U'
    '}D{gy^6tbjs>NPy4cXK9h9stXb=Kg@@Cse}}7FqM7F(Sg+$0rm=9mi!DlEtc8A0rW-jUU_JJEkfqO76Jq<;Lt#bN_3RgU;2u'
    'iqSVJikjq$I$K2Rn_6A!`rD%lpmP1^w_kYD$vUQT2bTcfx{m^4h^7(2nU2aUQTN_RH)N*t{(MjO?p2V0t6ww!W2sUpo&zmJm'
    'DyOR&zgF)y(xSc^sOOuY%bWni-'
    '|%NBhYY{GZI1u^{kLgrdveDKzDyfP78oUR!T3x;%EDfx=>C8Q%>qlE$Wr8PNI82Pl|AJ#%7O7I=)L@7CYH^P3g`BJi9LMUX|'
    '=l8Y6h=PG`#?1-'
    '12Ff=LQ?DhN%%v<aD@$WWqt`6;a0LSkGDUt~~JOTwo$vTQaW3$~rO%=Y3(bWWcva1Q$OpTTWP(?2+m`5D0i`MEPc+!s|8g{y'
    'sB5&Ml#?{zbJY=@Vdi>F8&eTUcNuswwW<eP=24A;b1)bBa^fH(gZH@8rvYuvbmGfT9Y@XrAw`$9RCFC`rE23iG`PTaFII`bR'
    'S3S{B(sE2*dypXaQv<|6iyJ2M2!|vNgm7U$7<bfA@1<mhDj&82Iw%R+Ni6)v4w<pt2F5oEXTur%^U#_H4mWxDu?^sAUSv#*K'
    'afCMJbpTFkJ|;>`1R)EVSK+q<;1&{edFT^!2ChL-xp{vu+Hq3aqkJihH~v_G3^|b14WZIeD$<mUc5^a<HDZ{e%_mp%QG8=(5'
    '3k}A2jm|X7i&d+v}%Pz)_TnFINZyE!WbWuR^pDe6;)~P@tW>xrF5(x(Vr2k7G(yuTj{3%8RXG;dd4O%{V}Uv^NIknJR&BNLl'
    '?k4A7J28$~qK^P?aP_e#3%d`0Nl%)#u?bl5Te4*LAMl!uqIV4QN&IKrzi`CFYpjk}OMx@l3|B{fna{DutRB?%~dfz4xY@Dx+'
    'l$d|!LG7zeW2Ks~cE12+;|L{97!kPpb)32!tsuQC3w8~@5+6&@=ECF}w%=;Et&guUg0;gC$`uvp>{d$N%R)G4xt@iH7#XFRw'
    'oY)~i1v~wyHIwG~3ck;N0a{ZNEl9a#IJ4`4FGHk!A(>|(bMY_j4oR*PY+XG1p!4XTA6D%5FXtc9sl_HcRM?)X_o&03|niR-I'
    'PFAafoBx`2<bVJxzMv+cMjS=`EuKD9Rs*)*{<#HkwcjfsjIWB^S&+xrlH(1_aPd6zjWz%Wwv|Jc$uFzsEO!qMA4B)3tM{@*2'
    'nNm$C;%1%_y9i7e>#j-h0dxQ8Wo@-'
    'f><Oio0xfsn=XkaW@*Ki7F<;9Kx?)H3*EGUl8ADr_EIAGbJgtj78j~JnSL<xi$EQ`skb#qda$Otx|v-'
    'YfS^(1&wA?F@3v;rZ1v1Gn(^9{8uRz0)u`4tFU}Knt}p_9Ov^JSNhwhdy_`Qe?u#i@g(Bb0Y`_6m&(`01<A1w&i{P8#B|G+C'
    'iTs>Jig!jg?-y#ugDF(I#-'
    'a6`830k!3vX)jTV|*?|D>dOygt2Y@wSC=L9LjdDtFD@RS=)7PQb(^7;BNL#m=E<{rEP?16_9xa!x$_$F-'
    '(I<!@AV+!P5BEND412+g?XL&_2S6l+iX4O&99*_GeZhC&52Dz4X>bpetz1~(}c;QcU$>$&1iajaP-'
    'ET{I<XlFA&Yby%Xg?l#I#qNR`3J$c7jXX#%sASD-ug~MtR|Brb`myvz&kD7YyiErJ(|^A|S#AW{t2N-'
    '^jnzr{PaC~_=687SvH9p&z5@-RF06EHYL>jnSf1VliQA91#TYCbu4J0{znRo+0MJMFgC3%-'
    ';8U8fv;02^m_O+wObU!gn@(Mqm(@UT^`<kXL+1?tEP`C82oG3v(xbXAXe;_I{60fv-OWRiw0Q=EXWBrrWh(g<s;KxG0;h9q5'
    '4koqr6IH+()G;Y(#s>Y3i?Kb6c71$wz2jw_(;=*()<Lg)sC_=d2X%pwZ=o2IMqtsygHmQ5dLImVXN&Pnul)^zI&dy;7n$y_2'
    'V&VvzPyCh|HF`5NI{z_0;8iitOc8s20*uW9N$;43sE~J}SX*vkrSnI(D@s?Tj^2LL;HYr{TssL>ee#!Ml#!r<7mvDV&@_1!L'
    '>;41dh;ExrJ}r8ADsmDVMCWOV&Y2gySgrjOsw%0vu(e3JjN?10vxBmj#=F6d^eEELDZd?JS-cIQUhsFkaXIZ9VwXwYqN6nws'
    'L0D@EK0e^$ez(P-'
    '`89ZS2qD$b}IH`9GO(~v0f8LhBzHWJxdzzWOD82Aq<9z9gxOxUcbMSKH`u=_|!t>J5bs@h~#LOXudK*+vcvODT*M&_<EToU5'
    'tC9pRkUB{XTo}|HQnjT&iiu2#OE{#S60)?4rRLh?%Ha9Mo3mF<3d1LFL=M^p9n1To@=^6`>%ux2dUaZ&ig(h(oLAKI<E(8>_'
    'C$~$J6wUrdugb|%r~x`k@axel}c~i#($}<PHvp0W=LoUmObr?7Ou-ygVo|FTyEW3;c`4+abCSO))$Iu6E>B=CJC+m^%q%+Q<'
    'ShIRZ+#%=!SgFEU$O#kw(NkeD4;N=#ZzDHUTp+ps5Q)TIsLWd?O9W(TT#_Pp;^yj3<9kTxEh}W~U<F{ZXAC<|q~D88PCnR$}'
    '&TODH{0{9M__aOL#?zw>?qsWcC&l`Xb-Wz#aJK((oo1;c8(F%W2uAqlRbAUC!8YcZEGIovOZ(PAnx9+ihOqf=0p;E*nX4?G-'
    'Q>ZUj#pSmf!;neC0a2gj;TW~~Jv!q>AWe~vS!iT!5iQh{Yj>3MI3nw*cmG~I=)SWvahY-'
    'dDrx^WqV6?Ci9sm$LV%IOD1zXNT-E~=^Gefknfy--MX$(EY(L?Lij>|UU_Q53hoa?rxb7DcrGKs>dIdvyqBEz=5AZe&qe^g}'
    'Y_<?;Rgfx^v45n2|1uLDQeHa+Rn%M{SmMK8@SnDRoEzd`ZnZhSI>31zD5Kgh+Lts4P)7Fs%T{vQ^#|l6biR1<{FaDLn?xw`F'
    '`g{LxD$!Vm4vP13WsyP5t&M06DvVD^*m!Ejl}+vi#dt#DsuNun!X~x|r_kJb&SyNu(L_Emi~)e{nH6x^rpF~q>+C@UMtR8iJ'
    'i36v=WX|6dA?sX1LQlY)oU{jv3TP#P-i-yK*Gm3E?_`~uz=XcZ7Aurb7gm552+ndoVDlV?k7_Y_-O_1SU7$tthmfy#UqY)w8'
    '$e7Erm)b;=m=OFOQzxQeSu*mMm;VC6?gC)mn^~d`C?%c<4mGV829GxyaO6%VZK0aj$dVt4d9}7kidc73@YnkKw9%SP5F;?Kh'
    'aE=ONYKcsdTWx(K1yW~o(=f!k<`ucF1_Q%}hDbBxYg-~DB%XNue}h?^?9-'
    '09?s!UNZjCU?vvxj9;kx{zk4$VIOCpjIwae((v0(~`Z$t$vhN2?VhMtDQu%Z^UmUTuuDH+ppq&fg~!K8X|3siynNHdi9tHDg'
    'h||fVAuchT6)moA?yr_=%~SENabfeciw!gjo=>F7{(+#aA|}J6c48p3U~n8fA5n%%fn}>)<QrOCfJ1EcXl(i4wxuo}+QrQ7t'
    '3P)W2O0Zc=_Jv>A9;XM+9rbo<V1Yuuo@ji7rk)MV?SXy#C1hz>Scl1gnw)jd)ur2UCuB&XX--I4Sa>6CF(5;^?yfQ{=()<#2'
    'faKrdn4-6=QezZAfQ2ZI=Z=C|DSZ(hA=j*YWu=%ity4vG9u&-L==M67D4j&Mn4h%TRtO|7;G7uxo`cP96ZpBj!aowZmXx=k-'
    'E*WDx7$&*;GJN@(nf*H|m-{fDn8{TtYK40kj(VzUh<MVW3wk^UmbJ=B?F!MOCGgE6T3uX&zUlWnAt|+o6wf-'
    'r$<+o3?E0)N_rkBhGi3gA3jfj1u803ZmY#d!)3tJ^P7Tydmb#&532-'
    'D80|G}XKt6s~qL&o8QO#Ge`nif&D3m>jEYwQ^2SW{Q@}XAl*kauZ9dQ_z-xYU54hcL`DZHj))<R>STV?kQxnTA2+bZY2(NNQ'
    'Yqk&E`vFQVq55E;Ft#oDon2EaUVhRV9EV*27?+v_WrPa-'
    '8<1kkU9m*49H~gE3+12ImoD_n{;#bdZ>g!oVB2))HIU0@h`h;QSD5x<0&Q|slH74kI_1hlsKC2T>5rqwB&<ytW$iBgl>|AOv'
    'M-'
    'c{yFy2R}_zCVh2%FvD0Tma5n>OEHbACPJ!JK%q<(3U|to%^E0)jlRztpsB|1OF=@&I6^NcEGbxz~6`3%NBiM@vM`GR4u(abb'
    '&$T9Ynr2OSN!Gctt*z?2H)0xxpx=9HK^9j1v&5pk(F-'
    'a!R85xZMwJ+ZVaC!gz>+M*;$G?^Rz+r`vEW9`ObaU)khLDm(xlAfta^Hr|dbnH`;F|=4@r=#<esp5$8y_p%DKZ$R8buN4!hE'
    'TpWP97pL-snLWvr9#=Z{mjl$)d~y#`7Y*@_fQ%5dx@*$@RXCDu?P1Ij$<_F=B~2se-CZ^8fWK3QUl9W^f)b+j{(1ySZ<_Ac='
    'WF0Ttr>R$s6to{bH%S9@NaNY*>G@1|iaSuKOv1^b<}3W2pC<M<jPt4#kwf>YZ33BMK<8J%Z<`snZp-'
    't`RhZ4>ghv6(EN=kMfvb<s|R_=>RWko-;I^jMt13?L|!HOH_1oq5=1RAe_oxlzgJ^4#5m`c{c6#8>IjzVN-'
    '()a(@#1uT72v4Qs5Kcl+C1n55W?pt5#Z`EEJ_mCEH_nmZyzTNhs^wg_S;9B0D^PU+~D~Vxl8<F}1Wh>w~2a-'
    '{@+JFvUEcQ!}JN?+6JCv4)5HIZsr|#L1X+9tqGb978V><lbE@KKWV3bpe+?1c=W8|DFXw~>If^J%)(Ap1{kR@r?OS~JSDB0r'
    '`AS8vfIcC%<ZyXsArEMHNgd+X0>Dcxs){l>jLXaE-0XVnxv7pG!i}QDl+T0!G=sQj;qdgv?Isf=|-'
    'cZueAdYJ0oChVvOAbUOGcWDmj*B%}AmeE|q30^^M+PB}Ryjk`fI-qyiA#aNjTfxkS7N<pzU$)b(LyQ97yTiCs1j4|bSx%Ss>'
    'OL%+vJxnh@~HIc3^A6vBvqxTttyjyr3!12O-'
    'Tt22V)@Ss{2YfJu=T2Q3hg=LHPm>V>+f5!WYE*QLb~uMGWU1nP%QSi%aiLe9^LMO!b>8}&?_7GO~D)o)XSo;bBPUQb;{+E^H'
    '|l(Bmmr)(=H@r@Pk>eI@riTMG~Mhsfy$@DZmK04vM6c@xK%=>;Xr07<6m4?|y?3Yh}J8vkO4y1-'
    'aQB4&!MxR))jz$BCHFcK|YSV>bXT!uYZ@)z7yarxbz;2knnXRn7j$6c(o?L3L?d)D67sGyf0Y2fas2PLD0Vo^g1mYCeyhx(I'
    '^SpwGmq$KF?yS+19?|Ch@c*RyHo}+f?ZC|qQVnTp|Jhug-'
    'U9S=AU)3QZXgMcirq&k&k;gdEMGoj6h@U7=PHB}9+|Jz+uePU`|%s4q8nM1q;RTRe`?cv0gZXSn!Ot-'
    'n&myV*|!cEbutdr99Fx5sINkA)7mSIdu_k82Nlb13at$Br606E_44OYs3Ato5~;M9Q2a5@uJ{3HRWJOqu`8E}B4Qht>-'
    'mqtdbknIwO@%2W%_o4|3q(#d9)sr{k{PU62{nhM!7`?&%$?8uq@0Xv_)mjXFjtEoBVU>#I^&t(oYYUPt}UCRlL&gOy*MKWip'
    'bbxin%#6$QUf>m}0f8u8pc0EGqmW?vDSI!!Yko?!o***9tM=a`6S0A+N<l<q{HgCE+sGt+Z1zzCH_j;mSZE+5%mD@E3R+YzR'
    'VP_szJW_B-'
    '=0CvEgs0xbhzEqJqk?((X(gB!2vw4QmHFAje3jp^XS(Hw<k#*_Vz9{V8CEvY5%X!6N5cfrCb5mSJ0tSI)=3=xIv^C~Jp8_|%'
    'Db2S+7$;xtaeYhW4F_=i9DQEw(|EgF5=ZaowF6|Q0x$04UUXyysxSXp5@l~-'
    'x~pF`p+%L6siz`)?XjQF^o1HN0xXSu%ahM~Lx_@KD_l_tW^H`gKL_7w3xVq~)w`L1aWkaFn-'
    '%=(K)Mszo5mAUly8*L1foanP?aiKUGDg4UGd%+vy~ebi&}W=q+d!S#G3;#_h4J%Eh)QmEDvpyYG<=dIGHj07L%C1kXLg9BzP'
    'bah^Ug~p_1E&X^Su{fPqL7oq+oe2L|Ztu{O{e*UNAQX5Do2E1OIm=Kdtu06~U#mka_7PX@Ep5|=?(A1meAYJuQkDzPOG#TWD'
    '8(1d@-`A7R{Em=O(a2d^sdy0GGv@2u`f9eASLTYR|MkRUw;hmS1W~M50*WhHKFSb8+c!-'
    '7@6+7A1LojQ`^I%)|yUqiaCyGhK=A=jSEls<}2;P{mrnQZckalqFVhX?l$TKk5CNC;H5Nv%PtvAZ((2bXk672W+DL;>J#UMQ'
    'lHz52TKsH2u$4}(iV4ci~i741&%@(R9_z?}0%}w+^yF<rf7mHUCW(GpuviUjE;yMjP?@HwOBc83M)f;HDKE@$55et6jG8Voa'
    'M$xyUO*i3kSz}0Fnh7n38R^B2t9>=b5wJI<gGB#}9ykAWojiFyq%hNrw&;sg(Ohq3SWp9l%htErj5t&LB;sL?nS&zTp$~)~&'
    'K1JHRgKOv;X(#M#jhQJs&j~SHjXCUxlhv;rxo1#ffoLVsi_kn!)h*csymRU2~UQ8B14s7O$C%#Tvqman_o3!)Wpdkyq*iahV'
    '{#I^6t7ryR--f_TedxY*;(1@|^~g;z!q^N+}PW#)7PR`Ly_5Fg_d7^;Lg3b%0Yl^78wZ;-K_Pcm!}OSF-'
    ';;c(I)K)Jad)$W5S)1I=?0z7DlSy~52h96WY0m^xMj)nBGXisVm&q@#EzG<iHc`;L)ZE%Vr*XLgwuL9P}oq=xqS#c4d|qsuv'
    '|^~za%&31PRLQrSh=tUUUSP9b|TS1DACf1I$3`3Xg$kBy**BC<5dLFYKb^T>ziYb{4R-'
    'M2*96gXspQBAtrx(fbi`{b*S_Ynuh_Q<Ys08I|{LyDo6rjOpWlHf}^!<D=ays=XH48lt#w0Z3kJ>u(ktGW@9ZiJ@FIb31xv`'
    '86hJw%Z=9|mu6`8)zxy_+3Y&-N%pKKr1_6a1MrZ_?H!l4u&-'
    '0_zj>WXU!;U;Yrs4f&<n6C`VR?@V29M+x}HBMj5@j!YUaM7~l6=NPUXHl0dZF+|Y*T@f%^0B2>TKm+-Yy&!9%lD-VqC-'
    'v7gVUx{DX|u-5sIhi?FR|TY^v~K)p(tP0*fE?f-'
    '}AK=R~sL5`j~UQ79ga3}Bff`)v(<yy8(yI}Mh_+>ihJ=LB6qMHAIRyo9MbNx?j<2m7Jj0mc<`5N~cEszGg^;X{YDF?-'
    'QGJo}se?)5th72}9oOYv)EWg~Y;z5rUn@ejslYxV)?N|NB<SMZ|y7(ZddyDF%il>;aV=*{mGnappsXq&dfkUkf%7Jdk50u6y'
    '^lb}j1v^T%1*{i)#i7?eV=%&p$JutEh5h0R$40EbhbQ8W<kn6ix;@D-'
    '_4z!1D4k?OJsn^T{)1Y$a3>S??EDlU_yYbD=y8!KJWbz8l*SoB1uqeLZh9A&T?zo&QR?~t14d*p?hXu+(QhpzmO{heDR>hHQ'
    'yx=r`&sL1W|1m~%IzvBhH_|7`BnYc8+7YM)8SLn$z#~EuG+<d*j4B1?!+3-7s?y|_Z?}Z=Jh^f-'
    'G!7!?J&;$;q?iQvH77(StQZ~~q`Cepg4`Z#^NMr$(&dtl&RoO&SPlq<fA)4})$HGbe~3Gb=@tdmSMqDc2_fNog)djf;s(|Va'
    'X+d*m|11_%S*no!-C6BsE%V-=<tAc5o9W>hu*b^CW-'
    'i9Tw&WB!wDaX488gQQ=eH$j#raihWuVVgK?6CXPzcQoe0h<>I9W&9kg5&L*RMU`7Na<+4}muoc!@X{aaO@MmyT)`w5HhHyBo'
    'n{iAelq9r#|{{n3c%Zx!J_W}$173*TEkZtNWBqlWkZ=9B}+)NZ@r3jN`<UViQgWSfR`J6qAi28os`4wb1slVYHKaa4`5%tNF'
    'H~qfK6-)7PzdGbX<n{zQ#e|W~RYHgZK~8a(jG<kybhM{pb>($6&(2z@sFk1|mYDGt-R_ba2M`QSOC<BcgKH4;Rjn`nM0jc3_'
    '*YKz!xN~Qprk8*2vbrJ8|4T|a;0ciBLu;+Rqy){r(MdmZNZ{gYu`xbL`XF!AJLZlx5v{&IzRAKAf!$ELCnbefZC-)U$;}y-'
    'v=Sou<1JUS#-46@o04mQ92H}EnxD8GCh-Gt(O{v5Ks|;@?{q-6t)hsq}mI)YcF!QGvXlmH-'
    '`tq>8qL<dJ|tc#B#f2)giD?5JsBlQZ`J=rNq*YZENbT_>l5u!=X<$lmeg#ge@>AS3#dP7oCBHJ1iI3gT{9=ExzUh#NlqPwDT'
    '{EMm)BPGNb{B;$C?PpB3w4QfKj%UjG%MMoo~O(pki}dXM@!?BH=BiAhXAE=B_2*dm@~U{QrDbJQ$`Pqb#Kvd@d_*5|A9CC?_'
    'QdT=ZFEr#7jXQi>NaW}ufFWhO#Ez#?rfpIN=TMyh+{jxPzD6^<_m0p<|UUl9u1SxvsJwbuJ%fdhGqkR=yo&3#EdfX;xE<{pH'
    '-s)2?aKpC6+4CTDh}X_viCEvhO)sJO#n-J{Y}u~&Yu#79pvVK0YG1pn)hpqy_J>aEN(-{WRK8p#pEw)c<06hCwXs-'
    '>q_DQ35KS_<^hVdT49&rY3V8Znr4!|knIq|%e6LkYh~zb$>`F#H!#6BP=pNh$Ubi5)_I6GI@MJ5yr@RdVtD2#jr-CN^BaoAb'
    'Z1>tih3?UVG;}0!jui9b=Tv}IkP1Sx)%%f|wAJHEwjkDd^y=Zy975@B`-'
    'jEJ_e|?Kem_3km3?4?Z_7O#AV8+A_rW=JokFWmIrQjnAB{}3Ig4ojfpmY5kylK|u+-'
    '9wNNvtYzM#n^J7}Qm#;MwCNs!o#b?u5-;26Dc3H(B|W>TZhmr7J?vmLTWU6KPZ6v*}18zDlgq<te&?*^uhVs`|2qa;@o+J3-'
    'c`%@1E*>}skM%-DiVtImL5_!0=9Ne{x;+>KtZ#nRfSmk%#9tM=o)Z98Yv_JTt!uJ-'
    '&?eNm`rF@~NmX+WcRvDiLMMzjML>%$%;N{%h7>zR3h;GUv=r|ybYm0<zOu^PaS>iyYp?Fuf6nWlmhu5>w-'
    '@yfJxW)HSxI6U>zJjLbYHA+0Z5P~-a`s2TCE=`{a7HZ~h&=aMRVHwbm8`3JjJ7|iV-'
    '{5D7vT2gh4`n79JM4+tCa|N>qEyiQdyeSdCn4^S4Be?;*7BIb{{x;(lBpd?VOY*t^HhARt`w>+ox*a>0B&%fAIu+46Wu;VyE'
    ';FDb3E&95BkWmoJJin#GQn?~xpP@A&{!2GT9>rMQ`Vub)gazLdbvm#u$3-'
    'g4|K(@5E2bIx|}ZR3gro{CNH4{CLM@UHrDl|JEIijZs!6Dat|RC8`s%UL%?$an%Dm(+kXVm779RL^whg2$02AzfqBs96+*dS'
    'Lz)DL@$ZuGGNCq+mJU;(t($8UcUoxI@anOey^s9&%tjcA~q<;}g#_1^<$B$>}niYs$ogy7ned9p4qxEqJl7v~XlWg`blm_jZ'
    'UoJfypDVbMVh-'
    'l<glrYiPcrgb&u+DoHSu?`EYrPYKn2u4GFJho_WW`>6vketIs8d?2Cga>JbAhV>I<I7A<W$t>g9Cc{m0O8j-'
    'Qw>R|_Csw3{?VuP7v_Bv@Rb_AWBcX_z4PeQG8q_*n@vxrKhC%4?45CJ&8CCNLBm!oH3&e9;%u?B)fB1Xo$tADrMU9lGM&MBr'
    '6_%Kdz8*c+Wy=n>#l4}h+S5FmUIuEwnwUO<E^?Ptj$+mEfC#nz=7x=^A}KvUq8{-)&Wp_bgo5Q)jTw}7L)ZOI(<s<37w?+7-'
    'dG`c0xvRZg{NGLh$3qyzX?YjRG^lEmJ-Tza7V^0RwquYg*`xg{JoJX3#D(ICk@ig{hB>UaaR!wuMHupG4h3$<7R^Bl+GKU4}'
    'Cc<yGZT&Lll}g8!_AiU1siAB(4Tt|EHWYFvF+B<)M)W7l8!<r|fc%<e+;qf+vL<xTpE3xK9UIAeHauoww&L+*n<9E*V&oD*C'
    'TE#+4tkE)zjelP`V-0D?q+Ksx8I7$N9?7cc%R%Op4D-5=C=CxGkc?PN(ocbBO_9Pn3p79!!g4FrM3LL(TaPJDHLV-'
    '#7N2`w8Fh@*#Ix*E&f+Qt1s*}Hv-B-Cb7WE_PU~MaCDP%=IUWhxkihcwE{x~UI=KUrz@0g*TyT47gUejz0k&dg!TAnk7{_%u'
    'sbbfp(B;oV01bqnc@H@}WC@srqqiS^Jf&*H~r>O6Mb%CjG|1brt&-'
    'WT@3YwjQzm6>7ff3H=7mu$Sy7Td}#2=O+pe$V^;(tNwE~vIx=gXBzEQe9*zluLL#R_Db=VuW?%b=)p6^S&$;*93X@0Y@Sf91'
    'XVe%$5hR{`=`t?{lhtEQMkkXbsW$GmRYJR;`Qoq+>IG}F@SI3EL7f@S+7+BIZZreJC1I<iwUg{s~LiL*w;_unLudG0>!FQE|'
    'CULKCM+p4pIB7O$Wm#1Xv`=x4y&;ESd5`VRNt_GiI5h|{VWwRkl-'
    '(o)=%~vryx5}kA2MeD`lsL~0`;8*9jjFbZBG^8Pa2m`pe9p220D2CkZceM!`T2B1;%J2{7fyC>f%QrQYKaWWf*)P0Wz#Z-'
    '&iJr+_ilp%R5Tc=DLwOZ8Vc<u%F-ImqY@XrmV?9;`;+xoSlZ|Oatkv0a}-74mE7oZu3}G@nviT<#qim784JwsD+a#Fzlx~-'
    'WR)uSAo%%9k+nV7@TOiOh6bNgcps|`2_NG@MyL?DMQa58@5zcL0rkop9Ctc;M~Yt*P6zr3bP&E}wSYLoKUmu_Z4I}2tS}++*'
    '#&Yp_^wF<ze_dCi11=#GcQ-'
    '<a3*!<)4C}s{%w4WW%Bgo7GICCv0JVoC0K)TP7W;;9tWYEiw+IAx}s4EjLq>SS=h?f*B{b}6k_)DOQ60;2Zl4EAX!fo6+>R$'
    '%Zgf`ER$H?fW2aBMD7Mm{e($UZ1QGSueS09rQ(Ek6fAF)#oZpag+Pswe>!@-5HDM@Ej-'
    'c4cK|_hwT`mwO6E%zG##9|JIXxM_IqzMkKyFE0f*Zv<`K0>n0t=7CmCT^JmhsJl_k}JhWR$(MC_GbOV2f8p429S8Z9rnI<uS'
    'lc4=`E^)})vB&F6Yg^Z$$-ZM{}T^cg)KGz@s(8>N{j<2yC8(E+SHdr1_enhTAKy*lnvt;8K+%-'
    'OaH(p)aky!_ghuogO=t#iGk29suiO<%FqrHB<v+!l}^UD$RTb_0G>F4J%+TOA%DH=A~yGHwwrX+E5Hmv*#Oz%SCFnU2@GW^`'
    'NX^cBq>l{K}MaN~K)`E*Nfw|y}s5hGw+2<MKbWFUBj~SlGW@nub_A;OyBBOlx4A<})O*Ev4PVWQ91_`8a6%REI`QE31xqSGS'
    'x=UWSBq-CAyN^Sjn`gosSutl^A&9I~YB&QG)eY8Xd_b@wk@$U{lLpFvUM&Z(1?2DiqOe7Ce<UF(-EMwcu-T_HA`N3<d-'
    'c(jTthaTis$U?-9LdMHG-@l9C5=S3{R>L%;pYRMk*h`*78{m`n!sS_UKc9Kz$kp)}StrZhaINlRL?mpcobz?-'
    '5fm>Kjm?nFcJXoE1hfAQj3`*f}%Xv=Kc2EbnqZ=Qb?&&`Ocd1LblL>vb8I+sA>|lHr6;&%k#nJ;!jWn}D^7zzD-SU&Ch#oU{'
    'En8K3I_E=C1bl@sw#JxYH^(8VA|+rIuDqtQj}s@`ArM>c@L`$MwD<1uIyLvp%}W?YJ+r)py=aRMj90GZ95$LSd|_6Z*HT`z|'
    '4mbcEy1CQ?>Ee_y6cf_WN2q|XXB+t}aU`Cw#)Cb`kVUAWb0E4EhJl`at9MGZ(KK={d*pJ2)6o5{cwmUMMw@j7A36V3}wh%h{'
    'UlKx`sq-'
    'MWNOp4BUIvtBehTmmacuTUS-e1V7&4w}!u8_LDI!GxMMtf`B94M-7bT!GfH6{RFg!<Agyz=5_ZD>|PYL`9HAhnqRWGw-oDzU'
    '+snt+0L&iJ{+%raWVOlR!r-mMxjF<9-'
    'PJ)5rvWm#vA{q9=*e1?$oe*Z3Ea8D1o^4{^6*uRf1p^fnex|5rFM<Jyg({@R<9eX_AQH;L<v@*^z<P>;j#EdWSojI9MzKzS2'
    'Gpb{!1q3AdM4O((v?fJTh4o<f(ORyfz~+k?u}7Sg6>>Zt>Yx^Ua>9?#~g*sxNV2ud{hLMANOMXo%IgGO^Du<728o<ANmHpZ}'
    '1fQuTHfrD$pMm`RKfn%|}2I`JWh~!v5}NI?eVIiA9*}OeWhsI<?lz-'
    'd8F3kfAbUNZTg=te;X8E?L?1NjDzw;`c3{s2nP#F%qnm7O`XtQ`peT$>tL@kWAmMnKW*^>P5I;hxBhNDMmt?#(xib%A!cZWk'
    'af<85`u(3Y-'
    'o6b}ss>d8*kM15prk5v@RG$lDG2zDJ>YqQ^s{IkTXng#I0IHrVBre+j~0?}8Sl7zwgzWy?~6t42Zqj3G7#$H`W3-'
    'knbQuA_>?(s!?i32O%iQ@$4Cv?PJO`z-'
    '3PlAu|w88l)@GVeWPC#$KA_iM%_e#4iA7GrzX>2*KT%kk7Z7Dtfuyr#62LgnAmM%|^%0m?R;g0+$Cb|46P41ncRe?jf`p@Lk'
    'e>y!0uu;gJ1Uq$oz61M2h|L(33YNn}VRUV9Q@UvhCVib8cbX|>mH&El>fx$-_xSjiUdodQvy&mX-dNFl1mw#+FTv7W0@?91j'
    '6kPx#5KKgS*`;ie`0Uubq2&=dc82iQ+00Uh+J(=dyP7K)J`<wHCb+3iOB5l6{>7QvLq;;1q>Oi3BDB(jb5gC>T!v9^24(@!@'
    'GhS_Ig~Xcgb}cL`5ejDbN!{AA>4vj$#Tp8*U3WpVVcxWvgLbu1ph|}!h6a9t(!GsKIN-'
    'h=`dkdAp_@R#|_I%2#FeW$$DZyBtM9gdx8l1cRb=w<Z&1U{fh_Lg(ef}0uTs<x^8t0=u<H0oCNyr?1uO^Y7`>uvzC8FQH0EF'
    '0TBL8W;HwtU;-'
    'G~+!^1=VjdYNlW&xeCyoMETTI&b)Ld3Y{*~rwnpy~h^%6<w5~t`O<{8^FJgknVYnJ>A5C~kvclFRPJ>{`<oU#CR(5*A5OvmT'
    '@SDw0V1d+gwBN15D7cZ5%0<Pv8FJYU)#SUYe6vRDWQ~t)l&<bPHA{1Ee-'
    'E4g65hq$JMJ(Nc8x<vPwV+cWG8p)cmc<=vMr|$jS+Z#{y(-Tgh?yT(qg;k}>A2IO;vXK@7_60it-80V;Hd?UVOqTQ-eoDM8<'
    'u~fudM?OcBB(Td=X)?(Yr+s*n~E6{V^kP!A|>#yzW1khJN|~^Gs@BChqn|HOri=&}UVm6K;DZr;xQ@jy0r0jY>j7Ey+N4uvN'
    '?{Vle$<Fe9cG7>aCRrh?TRJMiRcZki#0_%1<Hs=<)${eDU?N^-'
    'iz9yE7{=w2sx=Z*{>PMUsL2QBxpM;`MuNeScKL|ng+7Z1q5JEwODNy|M<x&8)8?@KnkLAY12{BMdAD-*-GCCuuT+}^-'
    '0Ew1Et{NWh*d(ylIQMU(maN_K{5ypLLJj<*IT(p!-'
    '3LA@#=AfnQ{!JfImnawv<%;`~Zo^spJOK}Q=re~{kskF|gi(NbMgVQ)a@dFpEuviWqCX4${pAJwt$GpiP+QHi8_c;WHg+td_'
    '}dkPHIIlPVq&D!%Ldsds>G!PJQXTW_=4m~sMe&KDARd+MBMvxPqfsFw<I7C1(OROf!)j|l(X$@-<FT%GIW=`7F}+J(-'
    '5*YY%zGD3u>O+fM|NGia$|AG=;*U!j=eB*;jJDdQS{aurG;Ryuv<$fr~Z0Cv29I(OaJVpximaFass^xLq-nl+(hZYd-BTj8-'
    'FWhsjHpB#(n(iZt=FUV&3GpEXwI!%?QI4B@cEo|)>d+ktH$Y@81tl!k3L#KA`VThW&t6=%b|QpUIc_g=X3XFrJieaDVawXfr'
    'M!dt!cl&U5|@k8po>(r|1%s*$#5GDdKEGeiO`{M@oJC|UNw-'
    'w&c$s_BTsM^Gox%VnRN=|LAMb*yhhRFNHaAy+OCm+lgWhe(SsHcSy7<LCb$*ub=A`b)l)9KzduuahQab%+?WRDZibh_TZySO'
    '!iITsY|+CS<=Qm})<gM7C7U!OfsE80M$)$sZ(Z~1gKwCURvK58HR8rf&<fuK9cbWDernCZO%UrTYojYl8hxrxuDl0`;qf`Gg'
    '5QB1)ZhuNl6pxOO9<1#3H*nljjP%I(aN-s9lv|5H_x4cfJ9_P2L=m6&uLy?*+HBY!0dS+WWh-'
    'W?U_nprs<@{LX2mrV}wc)9YT6mOd1Ok%v|GlUgUwqGb>h1fi*_y}CR@^Fv4%=1`U4;Wfqgf(W4h`V02P%7K)oT6>u?k}l2k-'
    'kmC|1HOL;fw1@FAs#U3~;3itRGmIsV>wQ4!I^^fPXUG;(ohuO%N~Kf>!1XL?$g9R(HNb1=jS(WW<%A?Hc4rt8qSL`f6cOB@#'
    '0Dc7m{XWq&!-'
    '*6jKzR3X%kRZ=9L>)SJHsC5|a@xH9BGEidldB1NisSH$#*{60xwhD4^3*&o2SKRLr6VWK7rm2BSQ}q<d^>FOP>2l331Hkbv{'
    '>w-'
    'hh^JnQx`M|MzaGQC~k^q6|%dAHHKORlpS3M!NTM1m9C(14cQA+oF^IuN1jU;7fV}0YA^L{I*07`0Ln|nz`Ff1NFT>1tqrQv2'
    'eR_>sR*-~P{%gzwJ)`X?*FCxuCd&wB-#J~adtrxoTfKK00Ff90>FU}0{bg_vBYQl0ssI200dcD'
)


UPPER_JOBS = [('20707/1000', '414143/20000', 2e-07, True), ('258839/12500', '2070727/100000', 2e-07, True), ('517681/25000', '2070739/100000', 2e-07, True), ('129421/6250', '2070751/100000', 2e-07, True), ('517687/25000', '51769/2500', 2e-07, True), ('20707/1000', '20707/1000', 5e-09, False), ('51769/2500', '51769/2500', 5e-09, False)]


UPPER_SEEDS = (
    '{Wp48S^xk9=GL@E0stWa761SMbT8$j<Y3>{n_U1WqgXFikmcg`lfz%14sdeNdTm4T!9A#lRN4W{8y^O{J+VljqXK;Q{}6EC;'
    'v8cEgp5AkF=K8lqGLPLqJvi?mU?PJQ(H`m$;?#7{Rblq{|y4P{~R8z+^NSZw%kBn#MM|%Q8lF>s(TBPF7+X6%X5hB*r6I+M<'
    'TE)*L#2TscZj`4!sF<BOswug2Gyje#EaGRT@3lIpg+)0BB2gm5CBPg5$>7L*>C}3QLEt=RXT0Cr}4UU*$_VfHsF|6~~>x*mq'
    'b>OSuyrQDD5nAkunn9=fwgRQr=d^K(?&Q~e81FJvWdqb?yCLfl(Ue-DRqBk6r|(AI-'
    '?m`qd#8yp2;o}drYuBNyu;ZXJZguF@95Af}RrAH2~J?8cA+jTGErX@BX_pZW=0kA>tURPNcCGtPVnq*gA%cKYUtshed*09l<'
    '83&L;kHx_DE64jHcG8QFd-'
    '=Vq|9V|(b38V}gn<6bbW6hq7jv*#({!(5)sz$XS50^ZT~1c|^SiC9Ywi={yqFuDH<xMmD+`0`{hBQR+WWqoc>saugr1yG$93'
    'r1oRAQQ(|*F<@G8pn?4Z*sWC7VbX}vWe&v{JWUWS>X-%J%sC16zhTx6unFb-Fr(L-'
    '4eO4RY7V20M8KSGuHPV64_B*LVGF+VB53T_jA(^VI5DxA!p15`mLdM_W3t%LtZ4}yQ;B^}CWe);1U$Kjthut!y_of)m@=E14'
    'drMipo>$E@_`02<_N=uv5Y9fbo?<Eq-'
    'M!<G?`f6m9eDT)pw7G(U^MHL7lorPQt^&>q+u~L{eCEA+HRFhN{_qg45){5@N<F}cq=36qo`ZK|{BD{(*FO?cw=WbVj5#WPP'
    '%~oWBs`n&b|R>SDvTu-8dxchD?O0s+j%2&T{E31^@u_S*8d&dH8qXPJm>_%9Jy+I+r)-'
    '`aK%9e*h3_CMJJ=$_KbNQv82SRx|R=&7>HSQ)qAx{0EcEhqE>VX48<fC<kW)6luExLc0-'
    'LnzYMiv;x+EVQ~*lhzFM?$Nu1v*<oryT(wsq9dkT}AVqdQv5y=YSEe{;Cn0nzqhg8Km8urF-up;=t75D5*iP7G-'
    'Ualr)MTKNU1a}n`(c)T}wq{S2G&R$$u(CRGhBQz9vYojhtCrGqKaoS5_onhYspVN8^}Yc!scZ~@<AL{(iS19XRT>ME=p2bvP'
    '$D0$T1GK6R5^l76{K$JM3Sk3a)<EN(EqPD3~!k8Xvxf3R7do<yaDN+5!d=Dq0QbHve#shbpWat>A4Ih)(CvXMMXdI*;LchV('
    '=ou?RD{}sxeJV>4u|lob#k844Y|8$7o^@WRH;g+F8LVFKPsds=<u%xSx|4yr2bAhqdea5)P>cCBO`y${vy*WwvB(2P$w=vDn'
    '1-EJb(q(GBHv{41wkDT@P^tKsHtFk24kXpsxgi1P?>9n6W#F~edo^n-z>dVy%<jIt}lST46D%Vc~YVAE49OXD+#yVehAJ%-'
    '1<(BuN`IX}j+a+iSvZdoLXfv!kX1jp2#WEl*eQCy75V9HJ3%k79sf`<rRO&Gb<IzB9_mt8(c7O{`krKaw+&h!#!o+ahN$+Tc'
    'thb``U0De?qYlnOC+mTwUAwoR5zI$IcmnmBVeC*!n2m~zOTbqs$<GN)}pAT~6&7+r*&D7&Jj*#!;sPXKt_KJCH7$oQwb9*<c'
    'm{|oj;=aXhJZEWS5-FFmQaKDt?(j4PJ^%cBA||GP<Ef>wK$ZND^BHzbqyMaQ>tD9HV3-'
    'nt%5(jq9`ojH1Ec%5C+=}v#Mm@v9YeDzhphdM<NE1_qSD>=;xN8DrL2qT)D^&khI)HiZUusD0b-+~7_^FGhyDR1+&lTz_y-'
    '9{vA)P$<XbN{t)o2yp({-75D3fZzYuS-srU^N(-'
    'kESn&sF=l5pX*FQ%S3K>GI4${%+6&V1<OPs%Z6yIPCNI#0Q4o$U7)Mg>##?1b_>?K^mTm|IW+qABVFiqJH*R!OCvkskYZIYt'
    'X5%p%*DI8?lg$C61OJoHCvQtPaaf9Covp~Q}Hmf3L=G2v7*Eq%&)##)-'
    'jh&fVl^gEEe6c#a(wdq`m@Y>lP95*h~LJj`EGPCN1jbJ2U7<aBw+Ay%96En?9@gY<N6<RA#$3BfJ%z~%%&3B=xn<tr-'
    '<b}pee=s%~BaM^*Hb-YSUBkXql3;6W^SbXFMdHUhwHstqxY*qoP;j*dXnh8q%eAo;4;;j!jZ{muwD{4zYe5dojv7N_7Y35=H'
    '{``cufE#)4`?u+hse}o1LZe+>^Y<=`D19RAMic8@4rs)nLCclKQ*pxUCK%LOmA^7>0YV|Ioft8WRG)N)Xt5UHXKqYFkAf=aY'
    'I@jS!APIo6!9q9)T#;J=dw}8nu*%Ntz)Y=PM*LS?8>O*xA@HzOtg*r6e}skN0BynLK8YFHUI(hH#>Rv~WJ~WtF~OcpMuc6Xf'
    'h=dXmA+TE=)#v8oCzgN<#!rO*u4?bz|~Ng6ybaw`MB3Bx%52FzY;JX;9mo6LaLtp}fZ-_fe_CN!=D6xi#94z0=gu&0piBppa'
    '3anyUCVZ;+6n}%;g%0+r?dH-8<`ygulsD@8`izh(HV~zXeLz-U3cBA9!hrTk00e?JaaL%C-'
    'E(xyp_A<8E<`6JwzsaD#djo~d@jZQV_gtAzIiY&VD0O^M>3mxAtR|K~ApU?6Is>-'
    'BAGu9}*^s7rW_NJ_9Rq<E^Zak4oVeQMYtlx{nKp1>H*s2~L}d>~b&Fj9jeJOux7@|E@?Rr#4fGd_ilDo2M|X7Yb;6*}hSd%A'
    'E&2~_5y4jhi#>(f+Gf&azi)XQu(z<Luy_R<sYfHyB+`%Ju22jX5^1Aa@C5Q=O*`k?eY&hr0Q)*wehg1-#&d-'
    'zjPz?nx6EwB=u#-'
    '4W5GVC+`=gbeGRc!ZO{WBy4GIjQP1}4b^!ftthC>b*iB7~UX;v6VK|A>3TaOy6?`O=!wR?#{BeIeH+T=%^LOe+3*Mh5RC$z5'
    'Q8^k!*U{0z@}l$5^lRl4)f*;x<JHp`-'
    '$%=}d|%bdMo3SETh9o+b}XhO=F3MLzil^T^l@M?f0H40>Tn9Sj@|dg969i${dy|!5}Z$4s~LXH1A5)~FXAA~taXudxGH!=h~'
    '6j|opDH&gur^ar$S7vHmPZ(?yAW`G-'
    'ibnRuCy{V3^5^#kv<InEreuI!h4m(Q|saHV$7g*<Ls~>z5UJ>I3E7<nd808H*oY;O<q?VeZgQ!MW<b@8t>syTDg`#gUO;pCP'
    'oeq15sQM^L-GoZsc?VUIz-eTM*VG`vJ=LNaTv=C5V?29+ZZ*@g>T`zg=F{>5XNN2sD$G~IN&YQjVnBFKny^%Gtm<db(sb;uY'
    'e5B#e*s!Sobk^K7UAk%ou#Y|ABE$<?FlTR0YFNq<{e3I7ZbTUiNmLjSjPGhTX=j#lb0+l4k?M%=h({XJnl{$1=W-'
    'A6fc!6^?o)$Ykd^>*O7SUt?bC)FSQ@&nmy1{F^WSZRWlD(J1(+(?CsU=>RekC&SP&3D~Ze}K+o72x(#IlwnRGndr2mnQmA09'
    'Lzgm5_%*#r-'
    'y`?QOUlSj;+yQA+!z~>EUI@@09+b3VYmqH6ntSN0|SeRreVe=uKn^R;B)@QgsdD0+{Q8OT!2*=fGoUR=np*5d|a-'
    'aW8@@15=6lBd_?<7QvB6fheWyiCW3O&Uv7UR-gY$N)HW?tJdO#O`L7gs8P*KNcE;lh($LQd*gLO;ZB@Ed_yjHoz24K|`yqT9'
    'Qx(W!h*`v5<I5Zs(>B@#b`!@yTqAhbYwW&=i&b^#7SHIHJpw!X<r^iXVoX*Dr$@0Y2^z}Tc(@E8GL>Yv5~7?5Af@h}5gj@8A'
    'kY!_Z!dpJKJP!Evg>Dd#i@%Q2*bH)y;p~CZ}NgnTif(<Xf<tGy<DHk>^6Z{ZMk8QNIBqIt#%;Y;t7%o{>D98qzA?r`>hL8q@'
    'S|U@ru!H3lzl;g@BI&GU1R(K!V9-'
    'v1`cqwubq0R{w+1p{DxA+JR7V@@!#XLvvovZp<L~H2|7q#hYjLC$+>3s^i+Y0kh^RPChbSMcypn6>e6s-'
    '%XS!z7laoX)cpTXMN3+i+NCZ&e#h{Noos1&g;(4mUy)yd^jjm2yVCa2jGZ09;AN=uIU@ylVQOmRua9%o6w(!Vi{gGHFeUR2>'
    'aI0hD-H57G;-'
    'Q8IJl<UdAP(=iBJDnudC2(qD1}7|Jj)JoXcf%&K=K2U8HVNVD1s+LQ#m{^g0R|dg>vU?Mr`w05pq1<YCoNKYrw#mB&Osb4J='
    'YH(Zq00&5Lt8lv}#QS5%_Ux&Ak~3@J02!K+6tk{&2N)MTEWtHsWuN||Uuh@Sd5(m$p^yQrvm)%s+edxWrKP7Z;ryhs1XI%>M'
    'buILFQkqf5xeR7?FYkynHi+=j80L<Ki+CW{9ephrk)|ZcR<J%B!#tnkkT|_`CgA+49_zJUv%bs%S8N2G-'
    'iFCtKz0cJd0q*^DbJqnAE0>ei>=1mRJ)9_j+s{4m4kiw|Q;MN&Y_OtvY&v6|Q$R}D+1`$T53D9Y5LsIcl3?(6662CQQEx<Ma'
    '!;fx!FY0gr8{Om8IFK~3JLKB-'
    '8tFx`?l*<e;$%$nO!8`y!ad>@y*P}x+Bn5QSOaEe4eFm)uVEVV&QNt^h&!){x`5o7!7<t?0`$MUB)=r6%xYix~tysFjdTCcn'
    'L|Zr{BS<%fkP{CK8Tw1aIr9)Z-SPj>kC#v)Zoj-aKPk-`O7?$aya+D3&wSZeI5-'
    'bY7{^gz=7et(8A5V+UW{7TT2|jE}a93jT{OiFZ$aBT47-'
    'xkVA}D6}0wP|Pn)DPqd{si&mNV}QvvId#vlqBbPmzmybnWz<m7C(^Avu#P$k&6r0ib(}W*)<NU}1Zcgjp*>04ZLq{MC7xqdn'
    'yi&PIeW$Hp1$eD6nzXfscnVG^!RFz&z1d{kU@FbOgf(n4=9^kZ%#KuyC8?+2jwjNfAG?WcxU_h`IXA-zoOAFM+>Sx(3J0}9`'
    '0aHN+xkw=vywo?PJ~bZX0)+K1b*Bb&?QZBk4~z(6^yUTd6Yn=Er!+(1*UV#E1~*=wljOrdsZ<YH|uUMvhow-'
    '#*p17H?OA#vJ^wUwgU&p?^U;w%k!7X1=$x9Z?Cd)?RFZ1L)5FCSEi1C~PK4W87Uaffmbs&P*97hDbxy29OOrP0wG23bjVOHl'
    'TsmoQzX##k4UvD_=W$2@bej1M(M5)vnuUvtR0p2?>G49d3+^Jk(oiDd+JBIJ<(-'
    'd|{25RfY@=M+n%>?2+eyunT@)8c+Ctcjgj+bK9k1k&TDbW2J`#0tPNlmFwS^>eyaY-'
    'r6tjHB)9@7K(~twZlH;HOq)+(X`&waaq%}TMBwe*zA_-xwvQmV1J2c`vC6*;ZwQD{!Pw%_@zcGFnmCFM=T@i4oKEYIa>?iM('
    '9@(CvDg6(wY)lQLvg442dp#;#HQ4lkoeS#$=4o-3##$F#Fh2?KU~P7ht^EHVN-_VCvN;_@Z0hhHV294!Bn2e3=4y>f5=8KI?'
    'oAPHQB?8b%IKN-'
    'W#o*~MwwUF+&W#W@KVoGwC`%*>ao<Yba9KMPiX)aH}*yn20QEbDx3?Y$d4d_i||kRcmP8$+u>4RztqP;pb2dTBC>x{Mi&$<o'
    'pm2r2hMVKvzbN2gV1ISFhoDM3RIc39i=qZjTy!yQD4Y^lztdWi;kYumG3i@oc1Mz`yH^2}pB#Qmd#p;9adCY_kg@9exc`D;8'
    'Zg5@etTxZlj33<+HaeFu^f7jOK44T^VMokb-3fo>+V7`*Q-'
    '4{uHekCCcUuMJ~On)e{0U4sislscbOju)GP69wb2fI8o&k0)M)oCb$^k;uo3#qz~BsC9_L;`5p*5OaTY7m~mP%&`|ZA8c|g8'
    'EUJg+bVey6Tw1gUC(k=4g?twdvdo5$+NKo5sWhbT=slb(M(SW;bwWk15a#VkMY0*bTSmeysnL0X48Zh+r}K1<Jmer^Noi;^-'
    'Gf49+l?(>S_~v|@cqlvcj;kXq<I8gjSu!D>5xqzSa=rsTX2KwDrnO|i-'
    'v!9$gW{0ahuRQHO`^YHBsY(;69E79s4^zKR;Z{O(+_5@S{abmaKR0}mn#vu`TyzA<vEpTPq6OCA+`MS?1*y5C%wD0LF1b^GQ'
    '2GpUwFv#7QKP{-5*tvp0?-'
    'M=SfvG4s%{4S^+VZzPd?NVfOxkWuw;yP835ywJ`g&V!6>jZi4f=Ox%{Y^`>UezvM))PW^}m;9>rhmvRi{mX#xX`)5o-'
    '=NMCD=*r#S`T!}-6Wz=Y5RS(q5cCru5Am_wZd+1jhT{pt$&NT$W+^yKrMngx#vEAuBOxS~-'
    'gVCxX90iLmKo?`+)h8Y$a@E;Fb8uFp7xvKV$j<U3t>U>P|3NZC~iIE<mc+k$=blKP&o2sey35BKEi6sT~qOLuR!uRs5WLFg6'
    'Mau8|8pAO?C*wZL)1tAi9$ke)LBe%KDMn5c)9)FB_6U09!chfy^5WY8(0UI=`4mlSH;PbG8v?RZSlIq_?Nd<sWagCT3?4R;2'
    '^>zD7$w^cSQ|vjAUhMVTv#o>ocUNrQ8wl$`uLmMx}^$C4i#%E>h+tHg%D;>CLt|Ru2(3lmS-__PM1=hR0WfRoE9ieVhDkn2<'
    '1t&{n6-^6R$}-Llx;$S^%5)8vNC2UT2}cRF6wg;x{y?9sR%)A4FT)(HHN-G(Fi4sD*-'
    '<*rAzw$Ht=gjpYVaWmQ1loXgsTXB=h%XdIa4@mID8f%oCBU7WH-cz&*KeLsrUzumEIv`M>Ot$XTR3IM3{KCc_}#B3o^+iG;s'
    'UZZ<M2u`f<s}dw{tgT7Fg@0J{W<~#O5Wq*h-'
    '}~S*{2S}%maOK<%lfgJy2a<XiyK4V(<hiMuC=P+j^rw0^t`aXuunnoELr!)>W+r(^Ahfs6e9}u)cGpHDkdB}hm?SZSh&EIfF'
    '3;^2qhZe{OS!GHd=AR&RBo)GP4%jXzLPz^+*I%GsU@Rs5d~5y;IHT*pn<ul96%RxXEO|=PS6jw^%dta$8j`&n%YRfm{H=M^x'
    '#gWo2d<Sz=O+4Cnr$VKQ!j<4P>0p<pJpEKZ5uTWT<d%nW;DHf_R2M}?1HEUu}z(nN)QoO5A*0R<|t;6u+>bB3zs!5*TBYUb&'
    '0`cgII#Z-`YVTpx9?Rn|^IwY=Gq8UAlL}VjQ)-A|t-'
    'Mh!5By!Dx*C5@Ir~tW=*p_#Iu4FDkCTK;4bbpa;rW)6U<N8~uV4iR*+A7t$l1J#(39rk%UMc3pNt2?>NId?kd9KRP20R-'
    'x2X8dROx&cinn!_edD(nx{LUmRc*zZ0B5l||V!1d<cI{-'
    'b{dn}yJja}T1j1=sT0n)CQt?AF7=WIybTN!1_MNU_3^nyE`@qH+YFYK1xdthudSNPNm9++oQDsY6mbYzBogdxA+RFV)6OPPX'
    '&*H|ycW0IAD~|cm&I}`e{E&?1QqUG{jHkL0W)EQjy9rqc51-'
    '&*26^7wnL?>7`;x>M{1qM7Ngu$7TJOsY!en+ORiLPPYoc;X%DpMrF>s<4WiF=ZU%NU0=3vSl+@sSIXZgB;pdrN&ga*>dTk-'
    'C2*|9ueg+RR-5R-L)lI^t$9ZwPOknRunRmD>0<jsw+%uy$w`f?#BqCsDLOx2|R%dr~YF?Tiyi+u-'
    'GKLw@vm$!+d;du#s{Sq@daExdrzri82#<Hv@A+OcxH-'
    '^(+^WhvSi#YLzG9fT~V=*F#r@%sYu118Zz*|q)nk6#No69fQDV6^ZcTJ>xFau8s_mb07G?YUl<#?w`;Z#}I-'
    'ANwNm|TN<H*3h^E|?ep35%BYf~FV2*(97D`(HZeSP^=P1R}0cflR+U9*KnIm^wV$3XA~kG<sf)o6a-9N9=-}-'
    '>8?~|HsCV2&OHEfshn7<bPnqca_{BZGE!K)ltk_IDsdu_s>^!r_uC6N+P2-'
    'IhHtzA7;C|fc#vdWY5|^dzh_N0V&VyVF%_7y`tyKouX5mH<y$1Znw_$YtSFj>z5@;df5;p$}j)`x%2At3d#<81{QZW=@}P1I'
    '(4k8t?toq4b1!{;mC^>cMjQRyhP}J+Eg=?7^@Ipk6eW)U-^5K%pA_*Keu>c0*`Y+<<a62bPKvr9^fspbiysv`KzT-'
    '`_UHkrte4{WQn1+H5nVTy<TI2h&!8^g2~1avka2_Pfex|U}CAzMz$6=#~*&=TTa?^d2Ae#Wc+GTkIvTy*?wt0Yyb~{G@}2|-'
    'UKRkbT$@8tHy?>lZ@c@j(~EHn~RhifI?}~cuF<NoIWKms6;7Uq4oaWG6u91d#g+C!eTEBb4}{8iBE!bSgUp|m||HBO^3XE{0'
    'E3BXw5P&XOD!FLZ@e_L8PC8X-+dpe<eWf09M~f=}QoB5`ap>H6q~OEUytez-fVKcp7~GK9uROBPq%&M*sPXg;dDyfd^`bH&s'
    'KKWGEC<Us1tpoVZ-'
    'v+OQHR<<mstMz!>Mu@|B)p4upTZ4j2Qy8~t_OaE0qy<BuTRaZWv1#7rLCwd;VMS$EBx&4tEvWC83z7AHJ+mU@IOWrRUj6`|x'
    'vr2C~Q7RdbJ0a<vTuh-rtJ>eJj6&NXJmy~P5EIO492k>r&MYT$WVM}%P+QuLKaeYYp;ZBOT1X+$oirpqNilq6@`IM7-IDy4-'
    'v7hqYE|FapYja*(u9XU3mg~lkH0lh=ZnxSn~K{CJPzATn+6LJ9ob9yH0Mjup5BOU5K`;K5M7|5flwrf@~ck_<)jQnY5f9nMA'
    '&+NIen%ag@aF<9#BmYHK@subcYz%#rYcSjQFkvukTG>-'
    'fexV$WyNDwaod<b^#Tdg<641mu!R_aqg4rue|K_oADzp)MU(S9o?zBbSM&hIx%{Nr8-'
    '%FO&ER?zSrJztm0cU<V|crVfhyPG9N!4(zJ;_N@g7GLf03pI?+V=0=kVJaIfQ?Rhg|@%WGs~kS+W*))CrYnM(?FRgIKvip!p'
    '>ij03sJp?n9U%T?WLy|Rj)5gjVoBZ`&KY<7pE&>f;;9|G*;h9d`8+Ot|l!b109s&ZOoi_JCYcnw{VjX2)nz11g=@#(g98#!M'
    ')$)w$+^ltrr4Aq*WoM6^OD1PZP{}jc{LlrZAEz;a%obtu-'
    '=}+Q_&^KG8b7I@^BRkYvy7w}7Zw^K`vq8OBHgf89<T5)$%rtBX8qXk6O{N}*bp>s=~>cB+8_O-'
    'Ux?;3RNxIj8%plFn~TX(AUDEU#>q@HTBtVXVw_IqX&At!vfarw+b_=-v%dXuHXd-go~FUCtd7dhlz79++8~G+Z^LIF7?&rIW'
    'u`S!@10l<L1E-Y3vUyItc{CKQFA~!5;YG|#Ir26vF(nnvf;M+D$FhbzR_G=F#-'
    '8oUxO<Uwo=#Ju;&3TWbK$}i|rGtyx|iu&{2uJQE|2f%^*JeTeFiB5@$hqiGe3h4MUIcDwH$oY^sLgz8*ZvDKXO434Iqe0bK&'
    'R&Pwjlb3;d}EcB<YXEgFPopswpw<65I8@S~cmu2MSUkfp3jiv;O-q2%z^wL&CrQZYyR$ovkHD-'
    '?!QOF^og|%2sWW0epD2;hAK>c;eAR}H+cw(MFMo+_(k6UZ_US>1i9Fn-'
    'v?d>)>dMFdR0UwF$Gd3i)gCE5UqGuG_<}Y&7|6RB+f3Qys%f@$@$@5i?VphT(z0D4s*tH@Ak*4a1v|c_%hVDxVWo<kE3_ewd'
    '(Utl_tofi|;YZ-qPiy$Ay?g2@(%Qs9Pdhx$LdpB7R9UWz@?_}qhQnLZxJUDk`X>kS=FZOHi<Vz2UxQ@h#3)4vQC<U=+579f='
    '+@*>ugB9q(p%n?IbC5%$>~Qm;W7^Ql?lX^1(@&D-'
    'V)h%l!SJcQal4ZRr7HghPz=YTq+ukolvw&#kspxhSZEf9;3CTn>uu;1Uo#jcDPh9B1%d#_YIBwTsgIs7#%(@hPnK<tR1C%2q'
    'xzxXNcLsP7ub_t2!tB)(qsYGg||r|MEeZemzaBWu2yLj;`}enXqaj2e17ycUXpHUY0!lp%Y?aa9U$EEHx0DNvhY!Q^lZve)5'
    ';Fj#$|5K>Fy&L%cbM9Lp8<T-s^vEW)@AXCt~&0&FV6u4oUpUV%-'
    'XGbaRr42XB4s>MpS_+N<InnVgd4!D;((9P%^Fow%>uVl96Dm?P<__JA_PnZrfNP!|TE36q}BQmjK5V{(ptZJa+w3ErzbRdQ`'
    '7A%v`W_F)87(=^3Epi&UNuO22E?l0VIxjouDUvezZO;d$Ze{IW>=FHTKB>9YhmZ~5Xt*V17{q%Yz_pQ~%poV$p>AIfzRxH{y'
    ')$%{QF5BI%f;#D8zQkQ?>gPBdxD9!Rw``~7gDmw43KOx4D6(QmE$E6a3ehf9YDp9{h{zNww!M>lZ8hpxN#QoA)T;kDFE#Sz0'
    '`AZ$diN;FFhph*qx<f567-5YaC_^Xq{G^LIgrF+ouYu1HBqbZ6E?gN+Ut8QeL04-Ga5cIU-v`j-'
    'sb!1~J=G0}W&cIu{(!jh!)k4r{d?D1X6Jx>jljtLLL+ze625xV@ZH`BL?73aR-'
    'q!msC4$14J`zSsv>V0(Wro97_FhS_EkRvrfdVwQC0zjS8+V!WXPW=3hFf}i2jnqa(=D##X8O@uo!$VzQx*oCY5QFsL2`LQ`g'
    '?QcHKo{A8M_yiitt2?azt(>)Qrr(*dE<=Kj8sexnQPInpqvaRJmR=pN5Qq03#STLxDFYvE<4eweG26o9;LXMt_VU<K45yY1K'
    'w{1LYWT0U18|m66g3nMUlgNxVJt$}6-'
    'eerQwxIrgpuL(`rS1}WbW}&e#0+~bZo#LJGN%F6y&!2rE{5V^<1}DwZKI}Ao=5ehkIzBqivpFG}4nNq<`G~bbDQ6n`^N<NkK'
    't{Igd19@%B>*S$={Aq9HuQld!{aQz<Ot0KhzK=T$l&-'
    '4w%CH)6<F3XaFy2J6<{xr|uj2F?p4YKOf+aU?}m=EWX_!L?5q?+@i5II9(PwSidyZ^euy$^T~v+XJ~=W6850p|5x7JSKDrp1'
    'y=OH`B&2FZT<Q)SK9UOnNyw6S5Idx7nqFx+HTYV33}=^Zm_`;L*yyZ%1t;%z!s>AkmV4t)ua|w78RQ+;8<I`9eV{6PCH%s(('
    'xaLiMCk&9ixxx$Xzny7&ACL(j1T8BS5h&)m!STV}emhWQGD@}IWiEoWqPtRWgXSqSS5#AFDSk<@w&5cg%LAbE?VfplcqYIAU'
    'wHz|j4WQNj|i)rz&I_M{~1GvJJf{Uqa3f@O9d;ou3?U{W?82Dj7;*UTZJPf0XUYN4f9?Uu2-'
    '19E{hc>F_Go|H)BXepK`mgdcM)}KD!xsW7cKKlH9n1R!U%~T7!K-FB63@2(JDtH|zGH7~V<V(op@5xU^*pEoy8}(h$Gk-'
    '0<tqyUoPcXE*SInU6WYK5Mpx>y?U?maT!HJ6T$w*#{f$rh5^|2MdH$^RHUd5SNe8X?xet>3_UbUvg9>z;$j0rur;1%)Jj}HU'
    '_Fy(^@louJUMupQ3gV7RQA#BcY&b-'
    '`tcGmw)t_0;PRaV68$@~>ov|zr{(F^;$s(#J8Lk`IpX!`)#1xOs3?4k81PL@D3Fh%e!{|Qn+Z*OD?5Ut)@rc8wduR=~+&{rb'
    '`Vm)q7xheU{XFBWEpKD{yO^crh3)~)ZvxBpHa!`3-yttsz{=Kv72~>aHpk&V-*cRbbn^^q^4`E&t~v+!`*fG!YN37E-'
    '*21S%&$|NDV6&%-'
    'hu9En2ypj%Pp{zjI3Cla(89^9h*fn;$vv}dDO{yVEc``xy_s`M;z4eVMbT2a3C;q`=n!40@yl=(&Q6e72qTZWbmkbj-'
    '*!VTd$}-;MPcMC4E?_i{zW3M{vxBTYE1&NV++vy*fdO-ygDNlw4K$7Y4&3YJpIH6#SxEGKnX(0l}=m2R{%xa<y|kRMTahnVA'
    'JqneNZe!7_=HoeffIBycN%%nqpCkAbMD+^I%=)#R^NVNMOCTXvX=x+$3-#$(LrZ2sdTb!D?lPvA*UZsq&q1-k68r-'
    '>`Ku1P<GwsWWVw60fOY@kmpm1M@`A>7#`>X}y5zgr*UNg^+8qcgrWydTYuR(AWgfIu(O2v=%&U#xLY_|5xa^L}Fbh7nIMfqy'
    'sng471$#5rvY+`$6oQ03+o_qDRb30#WksOZx^$atJcXk{m=8t)f#aAV5r#;q5<>`(#pGJE(jMxI_lR6|Rds<CgplM?`EYA2&'
    '%v%37~Px6=Oec__11j#n?O&*Mr%1syxbFGaj>3lrjEKa^qgn)H$pA0RA`Xe9{TKr|LteF_V@~)D)P|}syZT+c{F`d6#31^Te'
    'B8|G=PFJIv;<@pR<9ZXmK6)V~aJ4lPwX`V7ekw3~LAYzu8uUG6+us<!plm?vM+{6u?1H<!<tK$6hbY>kbiDDZEYRGZ6+SHDz'
    '{KLddXYH5Buvkp3Zl>Ca(hb*{r-'
    'vba{ODgN$n~e^Gz!_%;x9stNtWez0UQL2|m<RW<b<+i)Q1U$Jn?s1DX@?Cc^H;1hr%`G42A?UdvVi`=#(MVZVV=KEj|Nim0`'
    '%&#OIRnK8teQ8lyO&t@X<e06%8GpA(uC>hxf5zQvo#&OwAY2FTB8KMHkcEFhJG-Dgse`iQ$*R1?dTOA8pZwvxH(|(d?Ov)kX'
    '#N3D>&dOr?I-g>}T3<0c=@)N4_S*fb1^xtpr`(m0vHAhEOcmeHoy|VZ$o0#-'
    'lEa4;(a7D}`=OT)DTgxFmGPzaG}g8_#W@P>(0QX^k31wh#_k6Sf9VA^tC-1&%Ku;zYJVBM7W7@>!qT2)SES)V-'
    '89S<xlGhvb6i~Jtnc=xHm_An`ega2%FtfW*i31tpaA>IQ22Z1G5OEn@2WX>ekjy6z_8ocFIFPHP47VX54(R)ONNIbo^eQk1c'
    's$`HZ+l@ads2Yh%1)UVonzjbi?Prs|$wt65KJe8YK&3KqSKOiot-'
    '2cg9<urv7vj=8>C=qyumSR$XpUy~CDy+m$hUORT`s#~Oo;YW?+9y5uv!kXoprMz~bg0Q9D+7pWf1uDAvNH4F0-'
    'zd+Y5gRs2MiAm-mo6mJbFmw=j-tHB`i-wPywAvU)TJSMUBS6&{FUFuA1KHF)y(mkM<N%7;_k%W1=OO`8Ae-'
    'S_>Np}>)ZfFzd)ptoYkZS`+XPt}n0?D@7!ObA`OOJ-'
    'L-z60aH0!&agrCppnoRa&C{ldfXIOd7_+BiB-L6q?qfa@HiEv5I7yi~IR-hgwzkkG`zrT|x_m1KS!m!VjrKRHo>?He7d*L@!'
    '!@jum`Q23AQrFY&LqVM!ux>9Q6H+Sl_>y7$c=|4?G4cbwTfgkM&`SFB%v5O`<o14AyB|E;xdSTBC+<zV?m9TTg2ffi8{s3_Y'
    'qWc^cIh9!w~B~s~)|OCgxji#RQ*xacg^`)0as|FU@KWiLVm7Ua9xsE$~?1u~U(fIxW1Rk(V=AGjNC<Kie4jtp)l=_Ea+AK!K'
    '*_;NY{*vHRo`tn~u^?*|g_<`@op+DdyNl{S3Bl40$oLH#QJtEgt3C>X(>4_z22!>vlN;A^OraGlzY$F+l5c`han1%+SM9ldA'
    'BWgav1yvo1%!7iZnSSJak&8N{=QJf#)huZ`T!-y?nOLG7~P<)`m=8~0e&NGL>7tqw2Dzn!14Ia$hfWmy_-VlR0c?%Sm=4lr>'
    '*zsh$h1M$7Mx(VaR<lCV)KKip=tcpUCnWpW92&d`55jR_rkEi=<Fh+Jx8N2csL3&>|Mn<v>tevGNM8SS@(*(?TgdLwylBx6$'
    'S)8>M#bc4zRT$OS-2#}f1|M4Dv$h{xBo(@Ui*Azi;kSn;!gG_z$q9#L{0h}-'
    'ybuYsGPTb`#N|iLh$s4ZQ)wtwB@kL04rw<QP4~Emt>l68=jK%+LETY@UVkBp1rnphc~~e(a_<#51P6*U6Wpg*K-'
    'iy>Ji>3>H7^ezWC+L<vl_{tks2{$;YWQrbi)L3o%CfE&a<CA?8u%g%|SavezF}S{2XE;!ZC@P&$pHpWi~KS^0oy{#fMqGweq'
    'HC*R~qTq8Sm_T*P%(7;ad0~1%|(U>v}wraBB@*;Tu3a6jrwIjtgvkF02THwo(rW20hWM_kh;bWGVbwDdq=9?WQcAS0Og*tEq'
    'Sqzk(9fE)6_%rc{K5iC4tr2FHH1&u}fL-Bd=eVb&Z=-'
    'OrZ3+FWDUZ)<1)jl8`Quv6?qdIy_}MEiKF%N<n7CGdE(B7v)h^PTH7)+_DfVd6wdYmhcySVSA^0n&<(g0fU!#U3CIf^X6aIb'
    'CXopHbc>`p?LgRF}SZ0pj+M6+0VGw8ipxozWv)?k)Sf*W1Q7MHB!5u{_1`43Z<N`tdWMqTzhAw2=v&k?<Ub{TVfn93@CkNTp'
    'odNhtcIA(FM{j<7Ksj`h;iCcUhg`D`Tx+B|Wh<lz*VQ>^gMd!fam!vnVQO3cZ8xbuwYYd`>GbLYJ|&6uwKhjAru#pf*!zC@r'
    'c9RW#~r`Mbr-rYiz$c^Tap|b;-D0}{|#(~`BULZB^-'
    '<ne$<8N!Vlbv1BDRe{?B^B&bdin%9b@?_E=kHEyTSPlcp__F_Xo>?0M8Yl*rjg>m6liCLSm9qAQ4<rmDSv;KNe?QF)Oo?#)_'
    'yPgkQw%xvFX!1B4sK@=z$a~|xr;hua!n2vk=^)B;-'
    'YVRQq^k(N^kCqFts$pqC8E7mJg!VsRLJ)N|Auv@fy<3fR;rj1)d6mwl7McM>j~-}(WFfZ?tM3zzS0?SkBrQx2j-'
    'V<v<eWWn1e6T!tx=#hv&CTH^dv)(+(2Che`gZboo5HW+nyg|vd*+1+RY6Rsh?0M0P5hRLsz(TkRq|Bxqg%FYQ<okk+l%R()S'
    '88D(J2cf1jMI>TISv(u6!pCSlT>XaCYqa%6vkaS_;tZ*`=PM_gP)olvNkauXs~Ja<u_Z90aB=%&l}`O}}FaZ{kbE#NzsMzfl'
    'Z<!}LHFe$KxLNo7uU1M{fKHo^<FeopFh@E{4TdlaWteFA!V^xAT_ed{S|4G=djbdYUFr`)Obl!_xLyCp|^It6HHOz>7LQD$A'
    'F9?hGvnz<W5$AW`d^ZJ{HbnkvA8&I?4uiE|Sc^UMkm|S-'
    'gw>2f!v4X^7u3zKaV}aI%Yrr;X27%*_x~MQ9f&E2Nk6gh5X!yS?U!5V!obpkwIFmLu#1!lRSq<8xn?_zU9e~)wn!!mKMlX+4'
    'dR6*U6y#H7E*t*aqejZtp6~nFeK*LKPyNfyGj&RWKJV=58%p`AbLqN%^n@n>{1DA+Nwo?Jd$7%X)Z;xT)%$}WT;FsZXzc9d)'
    'BepR`&D|3v|Bs#4n?7cItN?)x<o}AT*oRg8Z=<y*@90gx{elUVhgaNW05c<9Md{Y^A*wpVvu)JFezXbfVpmVTh)t-'
    'A1lDZFYySe{n)*Q^OZV*+U}lMp4R4Qt?q`1eWEZ@wg4U_U1Jr@kgO`w)cZPh{rm^ypsZ=tXQCR>)AkQB@4>E^*5BC$(J8_HW'
    'Ox%!ziuEx|pNXhpGaQRD{vA64GjG`!$v4qWDFQe&V_Xq1dVXZ}Mh??(rN89A{WBjJWLejY?8iSvzb<3rtp8pXN>ltWk>H7ej'
    'w7aK39C_Vr(M*u0#e(f3!v1wO=TXu%VLV6}VB<>p@33`iZ0z1sc(TKa>8e3feVBea6^0Z%dfCF>U%oulOG@R(m;5`JJ-'
    'H&ef`5x<=lwHR<pF!%#zMDQ#o_0hFjqpG|corjpIiWV#V@V9ST`^#&Xd~xfW?wv9Tl7L_KA5vI^6nOPX4vto|3}9fh(LR1cy'
    ';1&_FDJvJTowC3y7atNXf~S#6XwYz74^1=t}1$`^}??1fwmP^%<aeb1?TFrSj_<Ldg3yyNN2P}Q*kox3O|(Zf19=Yq|mN`Hd'
    '%DPQGp2Rb#ROpD`ndVm22&=(Vx;+=kATJ)>3wXw7se2f~?y!#yt<QcD1eWDZO$*Eb1bAc#GS(!I!2GJxq&+BX3j0;LvQq4{C'
    '!+p8#z92)Xx^XxC~wmF2)rD67*g=hGgS!!G)=&p};jivs#uTq%`P`9JJ}SIhfiriv3Tx3rxc+ZOnbPJ_A_;vKKnU{H_5>Xq>'
    'lheDe>75Forata`&h>YD^TVwi-'
    'Y6zITn4i_A5E(1yUPjL78#xB?8*qSrt`Rr6Yf<3r7IHdCl$(=qWbPYd(Mq%)Nf5RYPl&@PCC(6D;&l-z=uFlzjN-'
    'q5D+Yl2m@}@q1)$MM#pRS{CY<CRxTUJ|>Y#=C5_)9$aD>0TJk$(?vv>%;9^(8qZZ{*<f@4(Vcz-'
    '12lR6{~=dCbq0&}~hPYo}r-'
    'r!1BiyS;e{hy;Uy6OIPO`{v5!d)jkpkpRK+JtwdMs9$Xn4Uy$kLZC*fWD<HWK$DjzTL0a4DUS)(lag%@6~eXwzt_t0IuCM`B'
    'N5p8%+&U;#Goc=gN7nW6I$Dr$lRV(`a16tEaoqb*>D}*lPK#{-5>hsKv<(!F^_--P$0F&2M8-'
    'F0J~rk|><J_xp(MH+RgGo_)UjZ3p%?Wr!dBt0+Sv5d)6&mru2#UW=Q=9ixH}UP)rp$8hWdXrkH*)nATon2ZU$q|peAKb0sN('
    'w0XW*)l%%e9GMxF#$$H{~jsT$^-v}g-1}bt9N?!QO;uXrK|NL0R#aKbM`c-!-'
    '*8O9$++|f)PeVwZ@+kx{koXgEXc^Uc$4D{##VUu7T~@;BE}YtL@3>*5tzv1<pY!r|3qih~l5LyZU?w1^HO()4aZV3e#LSFzL'
    'VT%?N$Pe-eH^$iZOWPfmZ}f~-&$B^>tZ9;zaP)jSNWozWhBM$e~-Q#q{-;xq2AQk|vSG^gHzEvx}-'
    '%h%v$m`VeCa$8}F^_S5h(;II)zz?7V6Wff{w5<27TE%{Pwm?+Qky;pbTAA3`Jb3$n5Ci9?>3NNd5g5EMXrp3ZE7|(KW#=}S<'
    'cykW>1GORQs5ym0Qr&ys3rl;lE!?lwPU4F(8xa7#--4SMuCOM$FBKAeRV*DGge@JW1wWALQ3(_jI{iEO;Jas-'
    'p2k_eL2=l!&ix~Qrl@igT~x5iE8VtQf*=|6l0Y_!%A7kWS&7PHoo`N0?+pg)3Tq){a+g0!>g-'
    '?6<5)v^P~Tj1g$>~EQk5c()9mwv2}d~Q~h`E?z7j}p7@lZlU+8OfC_ju(Zd285^3S2(WC$)eM}%ZPiats|9W<sDDEgM!XWpF'
    'o-'
    'W=zslKNFW<Ow=p(PU3ln<f9WfWj}Xjr|HPgJ^0F(sNx2KP0#q@NezjbROfO8_M|6LogtZp9#psQV#wa!g0J?<nwRCQXuB=9Y'
    '{tf40_xEn+Q-'
    '2qmLiVV%wMS1J|>3Gc>h6lVpb6cNFNwPJQW*bgSW{up&AXx=*l)f{^lx5*i3w86%PFYU4N|6uqcFLIga0U8WOpxkm_C4|+gG'
    'Tf{RIA-H=)i>a9YuHGVR$A5^IaWQM9>V-l_iTM=r-'
    ')O`gC8e9{@I8SEw#!PorNb&z{^1rrYgd*27%2}iMvV9*iP^bnB<n6$Zm|pYvTGJIZAp(Za)XeX9f4ZLc!uDSnuc!$EywsxE!'
    '5NKe;g`Eqi$0`=C$vx}0}mA)8Atj^50(R`YKIxeT1{4tP-g+B9X-LU{T|7;K>Fp5j<e1T79ED6CDx;X=-W2B#U3EvwP-lxmz'
    'pxm#!54h85MJ-))HjfsC!E9otuRvyp;BoPo<;(q*J(}xTW4)gQf$x%zhu~t}NO-=B*{ZN($=X<f=ik2kg9&SGW85-'
    'nN{;Mvh`GYa6#TTa+O4glbh~Ky&ee##W)K)U_{`_65sJ<$~tJ%mrMBz+@=#Gr%`=_tC2NT%YZbW)+qV42qm2^Hlh}+$!Z^Gy'
    '8^>ih_v45;Wk_a!$!ERFcn#d1-NPlAT<d9@^hXUA?#7@mhwS!%5(H^dpV4neo=!K{H<HAXQ-Vgyy+wJ^p$?!wY6}+Qaa^e6A'
    '?1;qo>n}~-'
    'Wkn=4e_!zz_r){+e3+YTz!4;`S~zw64JUs`0;;e!DaF|aF3|6jhr@V>7q%z^6^mz%iZEYnR=zMLDRihq&JcQP>Jh;Td4-'
    '`uOw57;j4u-A=r*UmJLhX^(0tNLWB(ANc%Cd6UDW`wH0g~*S#KU;zXKq>hU^No%g*-'
    'aN&`it^W;ciX+l{K&oWv9W$YUor(Qmg&NDOZbG1}+=j7hoF}eEx#IA|jW{hu?u{HKCm%w#AwS7Guow9a*hP`vZe4%1)1+dp)'
    'N694QU7J-6-<2P7EQAzKt{l`~DrOjx#%Yk0y_@|wES?)^!VNr{R$BqJuSllg0~8fd+ZQrCoBTPcEojX&F+%u!-'
    'JH16IOnYS0uVQ)xtyErX`S>fS9`9~+h?Rv;MdB6m>SK#o;^WCsjaos_taH%@$=qv8`i@h&Z-'
    'L6gGw$z{0R2A5o|r4ZoIilMFq(O528{c3k`gSX$qQvwah5kR%7J3noYA<hLBG#)u(7LvwfGIAmlQj@|WNEZz*H8QgL$yJ8N5'
    'a)OR_vNv=}OpY@!9g|idf`>6mzgv)&(Bg{4QUSJXh#=9=QQ$0Nyv%Qaj7pD0+W!Gq!n;xXs=@FG#T=OnthG)84zmLyG6j7HJ'
    '1>b5Kg!*6JhTp!jCuF{;aGa8y0i#sgF=2D9!DVP`ehx}rT8riIYAQgW^84?1`PQQP&Ed#katDS`zs{bTEeEXq1j%XJJ7H6%d'
    'saz|`f87Ko=mO7uf3!aCJKDcoJz|mRhq^(n^<{*I*PuwZ}-'
    '+Fc!!fVh9k9*1+slIZJd`6u3*nZnQWZ}m=wY6w9|`qabwklTiqUJ%^R*I073)Hk{e;e4INZvt_t(ph<Wy$TqsD?e8vxPMd`Y'
    'R7x~fs(pp=%tFyOH#A)kTRR4m(v3Q}qGmd>rX|!==(>Q*en}HsvVxxk}ByOT(3OhLg)Tw((@>WcbgO%!YKrb$F21(gR5n8JH'
    'j#DH%L6B|?sk)Zgr}UDhOUTLQM%C8=FU?ge;XkOd)C=TD2hGW0W&R_ajZ+5xuD-'
    'z6*k11+98eVlfVvGdHw0ND<ZX&INxZ{#vd6p)Omq_(6X(`Eo0Y~89i~pjb0x-'
    '{#J!vCNy@z10S289EJr;Xq7ygN`66L1jX4BFnN}I`y4n_8XzHTDOC+t<fYZbUKMa{G3j{q<(4b^P6-'
    'QE4tb~=3Gn#_59|2$XhmzhWbXh7yHO%BtFx=(!G2-8<{BYtpO0+moNF`Dvqi`p={=N9&03J9kHj5u;@o~m}-s;IV-gXF&*A3'
    'TmY@SY>*9L)j_5DZJJ(0z*V8CmFCm8DRi%CGzvJIT%35M>{^jW}D5G)J(8z(a5t39aO1mP-'
    '{7m08L_G!XZ$BPyK{)qn11bndSl|2ummnx^W->_)+)Y(K6);vcYaM}|d{@^oJ=_xZCg}z-'
    'O@RuPgZ*2Wkz=A9@B+!$1#zT*u+y$(%xOb}M>eJ6Cvm1|8ctvgmmN`VM4K3>W<W4D{%@(9pdT+;ff1<>b0Lf&E)O!RgQll(('
    'JGYW4=nN6Ac`?&#vD*{~8RA?pUuDQM!9@)fKJeLOSUr5vtl1F4C@1Dx88yrp)LojTDDqTK-'
    '~{3CA32nt%EC18?yu{rH3*K6GSycfU7Wzo-2Bv8B_E6ZO$2!5sl8R5U<v0EYLOL2-'
    '!W~7ImR8uTLCE!O|(k!idQFxCRE=5RK~E)XE@GgF!RgN{|<_X*hSs)XQ$*Gx@F?P)EFfoR>NN`T@Vz`KZ-'
    'l#K*Y)k{f;n_LJOxZU^ji((D;#XGy_guLaxY;&wFn_#qVN1`lFe8ZY_k8IAV$h1p*7VUBSuB{&_W&pr&$hm)A{kU_1%=$Y}7'
    'oNx&~HaC0h^s{^pG(QN(@n;Y?>upe=d^fjF({heMPwg3Ky48pWt@fj8874EI9Uzcm##B~^bt)OGO91AT!)32#!X-'
    'xpG{!T!ZOet!YE+#m!^T+328Wu#G$Vlr)rdH{#@>?Nu$r?FI2`lXfp-Pvz@82c)Sq}9^A@7?Qv)X~79WSy3kqTVV1a@^GbDF'
    '}88$gQ%9t*8G*?CgKPy>5OL1KoMzPFd{AUfP&f;LnI!o=YYYXq3<h#IB)vpk?^t#vC>MF)%75$LjVGkw0a9Win7qWt#CBYou'
    'iEmKPZy)ZfBeaC=W*u?&rp;uka*Mjzbhws{Bt~t@@*Bv$x)@cH~CWh(hi>kgc<6vgn$Iu$lqz}%P>pRfbRbYdr<*m+!o7kPz'
    '+UD6Ws0!U>0{<|XVThDNp@rJXYK{=Ni(@3o$c*B(cqzLX83GVATd&_60eAeX3}INY<Q-=e0AaPlrDp%`9dF-'
    ')Hehz)zzzA|Mjns;o2NY0*k&}Q^?V{yhUO<!afsX^Qw9+Z?P6s@iz)hRx#ARxy_V>6ap`%RCwUn1O}Tpp{og}h<{R+~2CGgg'
    'G07ua`HPI^61%tx!iPC$T&3pnRR{(j>JC;A4#u;8JW28vi6orF@&K})2Aw*;?p7`%QJ)kMe^M_El61QEuKE%j(o`hf6~I4q4'
    '7<}f-O9v*29<Tzox6$-'
    '{=gd9pb}3z@s>}@?nMGIxIqf20)CmmZhTna{0`Dr5Mai`4o8gn!t*1wpkcU?p_!~8JYxC8xGP!8eg*Q5VS4XPWRexSwdvxdc'
    '#A4%5WoV75(-'
    'J)wgwp9bK%|`TjpiftZR1HZfcfv*u>xzV{<g?F5B@@{YPlpN$U#W!`x<*GT4=wZNB(*xQ}Y;0#|dN96AdZ9SXE#C9&luEvn$'
    '-5A%{A6Ew4>BD<weM_>$qaJoTjBIcUPuhfcB&2xCZ;&|#ynZ6gAd*on=H;(|}Lfks&4Q1exW^Tq>j^8Csw~Q@9Z`Dn5a_J*#'
    '?tLqSYcR8rLdlvfxi7OTh6-`D^e3F24oGRl$b1?~1wvl)+Wl|QX>P)p$tF(u(fS$W^2OZ)*dR%kd<*ElJa0QIP-hG%*b>K^{'
    '`XbvJfsbkf5{73<p(!m(k?NFMvY(A3aW=m9=!Ql9V(%WxP$AXX%FtVML1+RR!XE4-'
    'E`f#R~X#SAOk||m;O6`Ebu=m;`cYZ=y&Mc9Q@x@HI5_p(Ga1SoH7K|kTj__ALB>Ty9d)RI0+NK@SqdTs#@*jl~>2n2yMK3HU'
    'lvF2ow8;&^w)jCMGQIEKx^oidrHLiWs8?Qz=ZX4vu4T!WC>Ae+q!?d(R61>Lr3ZJOK+jHg}glfwR$3_L{U)MhUSUyh)L*7#M'
    '%{1}ep%G%fc#tr7H}VeBt3OqRcJOs)WXY^fnuOs7pgl*6TGGg!`8-*C9X&Hr5-'
    '5#EQpSl^So`WZ}wpSLz&S?2JijVX>w6{4;QFQ9R=eNCzi3%F_-'
    'mOqL|EPQzBm%qdEg-g3)EyhMS@ifcTM`>4e%3vxQ6XqE5-={t6xV(2OS#W=8cMX0Bwk{vPcqu*2h9!KS7xS^NFXFbt9RtY-U'
    'yJ`s*bHJX?~QV0uc}^m9CKz{B6-'
    'eS%K!?FB4C&R;Lqk7B=!r!;wakor={}6J2bqNAm4F%={ME!&&Ji(Y7>uj(OGACFLD5~uG5f64Vl1$q<(-'
    'a#(=|p)TE_QPNqu^2nm!l#yq4zvJk>RFBnB*!G5U2%x**novHmE2XDw)G21pV*jBC@jMi}hBxCdI;WKktzdPkpTZS_YXu@1|'
    ')m<I+Y?tw202t17U&0^FtR5fgKb-'
    'G|P8M7r`nz28;9NB9d&Dq|O^9&|rL+VPeg%f{ElK)5W5IaNdd|UhJy?JJ3e(q{FDri#rJ<#{bom3I&<a)d4erGq7wm36x9Bz'
    '%DBAM??p!`=PY~5SeDff#rzL`?=@@*Kukf`AFINL1xlrrN-oj^M-'
    '{>JMD)kg6Wa4orv`G<mPC%zyRl>!X*h9hDUkQJ?Fg#h3x=j^7G1wytzX(lXg3KkjV>3DIu`xLPgQmp5)9}+lc@rJ5Nj{y%Mf'
    'NUJ${H7z?LSZb2f%7Z%AghzX}39<S)ADDsANu`O2?&YW-ie(j13AcwmOm5P#^e{iJoN}Akuf^FSNEqk9ov~1=74J`9rS)8dt'
    '--1QYY4WvjP1{O4uzL75>5(o@(j8(H`A-t&G`1<XQneSBm(*)Is0^pj>dG7-'
    'd<Ls+3wYX_j9v_&#+WG{Pd{YXve=YY{^Pd8=~GyM(u7!RnVOCVG(iw~3N6OUq8IA2V=2+j%2*><2`M7L{{F`G4rKdc~NJVr^'
    'wN1I@ctjIZtxRelnp`0%lOq<h@+(5syt>XRmv0sdrybf9#$HY)u*)i{QGRiDs#SHk-'
    'b8@bpUpqd7lO=t|=iy|Dy1;u|U*}~4(=b9)3r;r<%3Ca=6FNAxDfhz5^=~Hp7LYI=G;#NIJ!{wBVo+)Uh(6WfGFsj8L{V4XO'
    'T|Dv*5AjT$71z!JYCf2t71oK{QWyxeRBU<p01!=iIh9V4Rl0nS_9U8miA=4%0K4(u|;_Ak=H|0`+L*XOU>2_KH!g9WJH&Rp7'
    '_Am3E2t~(nTT8JvM5JZQpV2kXDLZ3&qu{R_w6SGa^QHwuso8);L_h7{G}e-GH3BBOnjNl(m1AFofY<DBULID+o-'
    'OvuXZX0Os)d$A<htzW1WL{yzU-xLZsC1T1D%ErB6O{dQFCW#;^v-'
    '+l#ONAK>rsI@STF}V1(A?m@(pA^#)lycMjnTN4Zcs?}VvH85l$RYvg_2{4UY*aXPshEc?)gsPD>C~yjnjs!nMDZRGUAG?462'
    '1*P17Ig~f=HJQj+W2~+d<_L4b&-z^1b{_vgbU-'
    '0r2wy%yB(Xc8Ul{UTa!u=QP~_@I)&fEm~*!Op+fP)ZYCE4`5Hyoq!q39zyJ`J%|0cy<apDSF>Y^;ikNOHQYJB76fQZJ$dIOV'
    '}hU!1K>VCjEcC(cQkG|Di252#@p&>?|(bJl<OyIHLI(gxu3LKJ8AlheO-w&BA)yh-'
    '3Dr(JxUX%7hYgIK~2vjIAThvbP(Q}zdN{xg19Z1HzPZ%p>>%BU5?n1FGnC%u#%fLlczEvC$Q19imSFl3G<?P>Ij$2!Q^&Js)'
    'fp=crFa=uv0B(XP%wA1i=fvW4Ps783w8@VH7PC3*gY8zIFwLp0)nZoscluL=?n$m1IsjGAB)`vFuu1)0_HQsMN!;e=m)&Bv4'
    '|SyzPrAedFBOFpD5~rT-^=TbCvV5@jvp!S|aYU<~><p!e2w2u(4?B73J1X4O-'
    '==Lv=b#qH%^MqU8u3?+)crkN%s(2|D?{5fB^+8w9tyF4DF-'
    ')U$Dtc|u)%a=fgP*bi#pW_af$I=+?7`1V9XtZF|{WUjf(qE^9$bj|U>K;Yy(1S++&^mEy%Jdx$K6K-'
    'zkn(fZVXsYc@d@rGN%x)@KOS`6m#KkM#Cv{2cFXTsE9gq!*N^&TKn3k$U|dvVN7tj?GKhf|iibB6kwZp9oUH+Q1{vZ&=;pX)'
    'iH4hqsGP*b*ODC0c8b%FW{q$&Pl*0qQ3k4THoj+3L3tzYgM;G2A0s3YpksS^ykZP@f{Kk!dctXo?@N_s$J>1oGly(Mn5UgX2'
    '@=rjF}6#po2zanYLCK^Xeuzpo|hU9%3zV9Ge}?_5G=is%qhHl8(!K_01+y#Ew9i`k?D*u4ZRFUkbqaTNBZr1u<-'
    'Y5q$^06DaA=Fe=k78eV*)bdnOo5!|LQm3_nwgwa@I`nniDi5<<dDIh-pg(Ax#@DvPDl;ZCF($uTI^gZRrJ$Ut@?R%yhQYU|n'
    'b>eQn_RRZm#m-b~AjB8745pdF+i&7-yR6TWrd335(gKGNAawIxmfI~UWeW-'
    'yMj8>R6J^#}HY(ytHMa%jBmi5eTsk(A)253kkK$M!uf>mQZH;?$nO-^MBR(UK-imp!gR=}#E&0-'
    'XDC4`D#EvA41Ewm_u&$kADYR%E0<Gl>|I14^8)8Il)hswkXE{WV~YCy?xuI4ZzBET9$a&rJWvhV>wNcn~dwoo(XTP6#MR;-'
    'khQIOWcCLNauR3VHw`NGnz*>oTkTGTthY*zqRe;ryOCg1I%aNaAJH77o1#WfWU<~$g`cMIMx7p3^mndmcyEqa<k9cNe5pS%s'
    'ET{scHmXSAMj3#ED=wqhr+#EbOc#1s;MAGqp66t>|ppG$g4W)jb=31m=F;DXxS~D*{!0?C;`_8<F+9wCpx%Nw)F8--4f!-'
    '0BC9(vlW(MWA*tcsk*m;FgfOOL&4O-'
    '`9_1cpia)3ue`;8D*$ds~e*Ap8ZG#nErY~~)k;STd4f2zGb>4@lRV7>^F$Q;mcEYt)QRe@yBEV}Je=%-'
    'J+2l*0a!2tWAMoC^PQw6}KabK?3pj*v1(%on*)PWV5o4(Mb?pFV9rB*+AuAKXBa*)yJM{RQ@TTfGrA8>X93jxsIq+E--'
    '+|3D$(L+*AXYadQ%aw41)NjkwuZr1#b6qyHs|`PeuCF7+f#ECM3vGGVl{OaNVy;2WM>y-KgptUjlLkr0Ua1}-'
    'BXG*pT(>}pm7x|^uw6stn1rh;AlT1BwR!d9hZfOs@G(X);zj9n+f9BodA#x!su6jRD?aGzZt7rT)$8l=^hdu|Ax4szWA(FeG'
    'Np-'
    '|Q=X@9aaM|}b~oLJ>lzOAPEvpN^AJs*yYfXk9O<UvmR8~}t=XHn_c<xQ_%>A@)aVssB;PA@U_12cjf(RrJlWf$cu93qdy&Ic'
    'JA@{4Z-'
    'lUheCZ2bB7mqW%b#J@G>;(h#eh*<v)+pX0|c?5NYLtNR1lLHV?WdPqw2N>nI9f8*n$8hj)Jw+Su)`6+QP}hSbh|^mGq+10o&'
    '!`eS`Eak2csb)*;t~If(8`(-'
    'sxueZbuhotu^QaS90%G?!zE@4b^5|G+@&y<A8HX_q|CNvbcpJ`znv`bajSLR*wr*Nymqq0&Zp!)$?8q~tD;7KEHRY5dFpT^m'
    '}p@sI&@r2QNJx?%L9Z@)HPIX=K*aB7};LADkQE;b6H-'
    'Mdl0q%i#gzD}oz9#rW3ko{&7o?N3;BoRx+{|k01CcMit_)BUei5*OAsY6Qe%J8Rs#Z<39g~JoMRuCJn^U;Vib+Iu0u91^$#Z'
    '6D#xumkubLLZUOn*DPRftr#t@P(rKi*>JHDC)C5Ut8!iS%y7^de&mo#Pk>I8;ewcj6iZ%jmfTJ|t)i00SRn2?9qTU+F&7S`q'
    '&%F~+SM+-'
    '#KNm&XIpy1($S8(IKaxo_o=qt!HE?Ap~MK`eQGzXUDUOdYeL8qBO2Z*}@%TN!{#+1XLDYVWI{&Y{9gS>y4;53McV6<fN(K@f'
    '@qO#>h!wxu?W61!d!Ob4t0#0%B^_@{Viy3q=MIcWz!o>B|-!u@yr0P|s)jOpv);Sus-'
    '0)>dCtmIXKUNVFUcN1R^B<Fzf#>}~HPU>t)e7{~%p(POZh$7d5*u&G?E+K_aZUicDg|0{eemps>vz`ni>bg0J=Y%p`5d}MN7'
    'F!W|V@!CHmV2d)X7-ix%$ml-c#jE@*5UYlCP06wk%3?foKCi<TqbZM<Fid>^hK-d*;%cD86SHC>Zp5P-'
    'q)O&w1C~;`BU+jC3(kY5Ch_D48*#5H<UV&J>HOR(Y7hO0F6Z0BtQ=rxW}0aX<#h80)*tHGF*=V5+go5Usvp<pn<)1+28MY)3'
    '{B@zWQ1>LA&zqT(W1*SzlMAh`9x&qFi$sdEhCsIf-Nwh<fz)OT)7A1c7q(=GwbB+%t&!nHg6>FG>cJa&uiUOQ*l8D<BcWzSo'
    'w%H%OxG$j_13t(P7!3oN;W{)Xo$HhduJdJTDr;nyesXfalaf1DWjUA6J{Ug09YUCPSq1xr;&PpB+B45jcK>ag&8^|WT_Ca)o'
    '<dR0ozI3rF7cc{dpqj;h@-'
    '5n42TrH;3_aY~GKo6%s#DB4aCcAZpzbRBNEW!sAHN&;c7I*?M64w1HZ>POJuh>>Bv;F*lGe7`>e#cT1P=Cf;$hIgj-'
    '@6JeoU2}Vk0iz#KF`xF2Q+BmRND`w?;_*{M%(`^a+~-'
    'Hi{@yx;m9CX#MKsjV=QK3;4X51m$6x$1I4X0vmhSNbNUp!zmFz5G`~Lkj97XNW0|u@#J?Ke@3X2?UbvYMu+J;>BE~&h44~~;'
    'pDr#I-'
    'k}z;1rjitq>vWilSS7VRxv>sw?`k3vr0(Fu$H9GaFz;6(jF~NU*&mb1eRHT3@YdOPi&B>o|U8%zULv5Klh^Hyg?lUYS1-'
    'Xm>|46XP{+AV3NWtMY|t%$=xq|dP|_GR5XdIMp2e)&@ALHfhwfu`#YOOiia<7OrT#$V$JVkM;%@f1vD0NWL>Ad|Ex$!R40R('
    'Ch;gRSFQf$g#hdXb1$d4f``<H*2i(jR&#EHGajHFI>hbWGnQB!l!(Y<IjI)?jU8mRw@nDnQWh~xrFxwAE!)xgA2;GzSZ4HpV'
    'r1&-w8MQmBGBb-LmYCnU_*bDcE3PpIWodgbQs>)Ga|~ix5U<Y(M{Ji_(`U0zCX^lOk)0yr<L?WO}f65q%Q<QQBu$#*`j5Q9c'
    'ifREJfk%2d42v9G*71EOzbfB>ZK>F=IVldk3@ADxlV-'
    ')fsWHX|2%)??lY5pFU2Xh#roRhW|D<pU6~k@n<29C@c(?9gFiOg9^~EWsd~p0Ao4Vnr{<%YFR>%Fak2H<!hfB+3Eh8M(?+o^'
    'Wm(Wk&fJka4Ny25Z5Vb!Ijxuk)L_@G2}DL>4GU4FbnSA{3!5$a3Y-'
    'QkR^4SR5?Wb$1>!od`m^N73hbbIYbb6P3>C(A{fVNZZP4($qUjjhV+4S6C<SN#pq@Vu9$;FztZef3r)m&MlvK^kUW=ox4k`='
    'Z5kDsf{08Wuwt0=3*ACSB0x%Okx%(Fpd8OaTgO!wt#hKMD;vVk4^p9VZ3eyJ3B`EEY+$Zqp7pi6W;FKFb`RS7R6YOHwxTsbn'
    '3kF^(sjy2#Jl`fHa<qpHm@vk{SW4cGzTzD%j0@|KbwUqC0*O69?7^zz!gWZdhS&2u|j*QT|!i}(Ek*2P|qlpaf-'
    '?!lipwD8ABJjd%jc&(g#qEYTZXRBOCbA3XElGh25oW*Mg<%cXNZqp`aG9E^tTvKcg|buaiD9H(TDYWWVTF^pnlGY=87WWCBf'
    '7=V5HFtx-z1ZG-jl8ajqj^$x1?Oi@Y~<0?{0#(yv(O=wb(zl)xViH}<FOb4@nsR}8Q7FwVbyYwCbY_Di?6a<v`P(c}Lk(3@>'
    'A(ngLDc}+z6~7cMoBnPMZ3sPowK<JpqB>!k0Q^mFzz{Itr8=V?V_bQu+?M5>%#Z9>#3~d69o_=VP&)&hSBUAJl4fy<a-'
    'DdF&g);B=Lxt}{tya7hqrbk4kpvK^0NAFA%e{WzR`3untLa4v;~+Uv{Van*8XlN|L+G^!R8`0e!<~uOv$J~AM4<Nb}}2OmJU'
    'XfN?}33mRha4L7x_>q{;$2synJqmS0W8IMHj|+tqK92))SlRKd-'
    '6CksWvqac2ym;I9GOhwlK>H5|JIfuzpQ);Y8{lN;qP5a6okK67V+lVGK^u`mRBaQgm{uJDY@953qV7Wy=-*6WI!_~e-`{%u-'
    'i-'
    '10$Yd2)9#vhd{HNOv@`yUg9h*Qhdn{+Qn!L)<6Nxq$(`HiR_I;yC+cv&<uAV3ci=b$K1v_Pns6S6GV>3Sw0`vamAa>E(7;Dr'
    '*@p1s5ESkrxsbg~WrOj$rj;n;A7wAX<-)_Fpo9>uitXr6Zst-vwtn?CIRny;DK{&h7Nk8iZZA_t~GasT2cGWbYXk*D)3W-'
    '7c!AecY{FofM>4R-9Qx<54=-'
    '}JgSqF9@~Vzd>ZCW&*hr*3qqo{NgyMY4B;SqE~)A0nPiAV`117`K)?Sro3xuW`7VkvO4fg(*296Xm&ydQ#NN%Y$FFZ`~N@oV'
    '&*n<p1b4#j8=Dq01Az4oab&@#=3vn%r->9vWD_5Qt40)u!>qQu3vf+eoK63ItZhT`;JsQBTFsjCVR+PC%d{L*iW#aH?-'
    '|xG{N}2bM*}-'
    'R=xJThKeWIw}vrUToQRw>z~GY5jR?ICInbRaBV%@_xE;FblFU(tx`9{OX;vqA*S#Bwc2ShY{Cc9x|xvsGLgC;EK)Z42I_=nS'
    '+h<F%-q|W*i=(%r}GjxFN9tAYr36z7;|Zu@P`PkNvHf0$a+N4x8`SK{M!6eHbFJ;zqrot^=X3v}S;oY?}U-'
    '_i^A^dQS{rQ$pbcqX=(4&N*|4nE%4(_TWw>q;oaivVG0ss9<1@{}nhSvS=`WU<+lY+e}&c@PuHlTPzwc*I^O(VtchJe?!@lD'
    'oFJH<P+B~;nVR~@rV)<EeGLam&=<2<>{1(gQWLJCB9Wz-'
    ')_#2m28P}uROadoJ&hknr&!I`>)yO2@s+h+TD(4r{2uO_}W8Odair(A|kPhmDy92;Pyb;yjkJ;P{(!vHxqvy0S-'
    'H!jHqa6=Jr8uIG&^EY|5`5@$O;>d7{cYjd%Zjg2Uf!kz}f#X?TMd`Es+<Ju%q+!CVL2(6M%Q+66u9@Si-'
    '%sEwQ=CR61c)Z}L6xbD53qOKPZh8az*Rs>DX2l4laMa2mcJ8}XqA+yK*6l5oHzQ)Fufe?;^1ZOG=Ivw>flM<H3ryIfWuuR5~'
    'Y5zHyA14c?1TK#s7j>&&Ie-9It3VZ!Bt(5qG~5QD6bw4-pCW~&9^DlvRj>M({O41K{S3FZbBQ)MSO=Wkq_|soa`F`Eq}WU-'
    '?J{uF`g)m9LmHYkKc-`2=*vSsWi~CST%h7ktEEvX;U5X!bbHsYYCg5$$g7HN5`PDk4hK-'
    'cQIFlNQ@6&xyEZTR`O$040H-yOOD#a<dK;M1D>fcomsN(Dgnp+jOqd6>hAF4|9vXuAp_pEu3&j{A2bZ~7l|EnkO-EZWwRIdN'
    '9of6P?dVP=d4vwk!Vmru@{iVv4F43;op?=MiM!t&k}7CU4w?<r(K;Blr(4Zh6~8U{?u5?e<((TkEeDT$jPR$y=lW)$mV9=GI'
    '1N~MEDdcGJFntO7;8GyIS?iz^MGEus-J701>n+rr0{U|j~M&R7l+$s2!Mz}Y^JE*-'
    'Q&zlgzl(6z@_{sGynG1u>;xqP%tY6uVrb(UvB|{;^I?sM7rAwz~HytopsYmWr>8N^`-'
    'BznJf8NQQmuIu21;u;g`Q<7TeEd8d(b86EFC#(UyGR<F&9L_##e4;7j2=TrY*<;-'
    '&*>aM)z8PJKWjF1QRp^kHE2Wfx5tj6juRjV2sqBnHD3JO?2W{4PS>VjX8OC!%|NC8KgJqXQ&(?96)+O|M06eZFy{AS2h@NT^'
    'KP9WlfLX7z5kUAGGEr9i<?ZHVt;Du{VlS*%e9Xw_1`UNlP$etr%kdw`8_vyYPJBtP>(6~dKJ<@|aSEg6!txZ38DA{>IP9bwZ'
    '!$Y~}-2xDi3ymrc{NKX5bE3@Vf@K3a;hzsW_NJ$pWfq)|Uf?X3f6!Kf_`tt<D)W6U;X-'
    'j(*@2MNYjZqSyMtX9Q4kWp9kpra&mzRpkxfgs18pCisM0UPxc-&yVX<+o4>e#QFER2-R&>pPd4z<6J&p0=-'
    'ke|`&tz868oX29%c+|;!FhnBo+&|L+Md>%YCF@_4$5_6w^`+rzRzpH#5nuQ(GECSJyk9i~8R$?E3#WLm&NWub)1r9yga@I@B'
    '2pwUUdm2iW4AylKu<&3QHLaWbkzx<KX(f*2z({?01>Fob~y5>9y)IKJ$jVR7uW;({D3;zL|LbWLQ7H%kE)-'
    'U<J@DB(PBg+r*d*%P&;iPp7HBq2=3`~%PzF#X0KJ(nsZ$OXK|KGr_by2wC?8TfutVVJmWtCrq)Y>j^sJVL2%XM@A)$;4$CR)'
    'W_wuUFi*%M!FI2CXsXN_ejpXk<)9>s`aD}n&f%oiVsLCmd{iL~p1bAlLAI)RHI8fr1o-'
    '*{GJEwegC1NRB(t`#`VHW}2|SiRukpz%6@7tl-WxdRadLP9*5fkTgY>aoe1k{V>7v+PTEB=8+yVRgsk2h1evC$<3XaF6m0BR'
    '_6!IMS)=y0*IJVTi8oorm<sSYmEb*Iu(t&;ez??)b-?(?R^f~V_f4OpO)8N&b`qu2!`)w1kwjg()3S5-'
    'U>meE^!<N}ypEyrPdhGIou^?e6{*YH}tX^R1t;p|;#wE58V5e7N?^sDI1<uV8M2oo(4CvmCU|QObXc#%>ORL;3H-'
    '%ai!t?MPl|B#dAKmNf+yvSbn5<*6W!KpX40p3WjkxOQSuO8j+O+UjS_&LJ45C1=mVCg-nHV>&jSr;#eU#DKP0`0fe^|y{rj+'
    'y|7tCvSPh?Kcy!4w?^ThDg%yp@Sz?+Uw3l-'
    'Qu7(AN?9$Bbd(|GEjwo;O7VcV1iYw#k>W4CfBA_*+B8jO$Xhr?R`)X1RSgB9!DWvRIrR4-'
    'yBW&jFKFyc5}*GYghO<*%7_gSvSL!U0-'
    'gw1%W725$!bO`R+U+`Res@ZNst<L+v^Zv%@)OJmdTnrs7$Zm?t1?$R^lnR5T&}3~%_SIsBOkianw){r~<QOLXEmju;Kw`nar'
    'CB|2jhH<{8?K0959OI(IJ@!A5rNNPH8d(HV|fy$h)(OY27GeA1G!Y{kt^0nf7L~}=0H<}D$+`xkVY;&+8Ns~MIx=&UCqt(c9'
    '2^&yO!Z-&!|i#DqWqQ8UU|Ls&6JLxdUq-#k9#FRVN@xyX$ZQY0~#;@xU7-'
    'AuC@emxl)G`OrErK|EU?A7a?2V6$Pevx1Z=7t1D4VMtsxsYUfCY12Og6uVX@sbVN>-'
    'S^GzU1=*_(RqYzXslam1=c#ym)ZNyGl7?5p;LLm8<EQ#bnxgh+w*hPa8=87yjDSx42@^}`g4c{kwhC_6U?LmYh{oi-'
    '|{nwNm3hdKUKF?XX12&J}_m>`&2-1yV%&1i{9+W@P_3c0(vnjVLA-'
    'CoVlH~jj8OoaaL?@CXFv(!uFiN&r!|HH1ql6J`h5$+Yy`ccJ~+x?ApgQ+)(!{Bw*+9UO8yeah^AWdU{`R_NQ;crN-ZD@=5U9'
    'W0f{)FL;xA?iN2k<k4kf^fI^<3Z!N~igyAHOd|-'
    'z_}ff6as>Eztj9~EEPtowek|T;vOH#Tc4@t^7HCZJ>LTKqnO7_F;ULBy;O!%Sl480e_W1Mvws&49J_anAlz5hinF~WCg{ti`'
    'j|)l(*0jw}S8hPS0Jzg*_hh3?+`8PgTc)9<feHQ7xUQ~%KnqB}1jE8k=*_w~Q>o3I^`~<i?xsjwBO3TXVGv4Asf?KU7u*D1H'
    '!2pn%BKp<`Yg`rq3<x}lkB{U22uCG)R=3tSRk49`YX1jwoqTNqUV`AKet}zhiE7kjQxD8vi8}6nkHYeSKYh5%OcbxX;}KSpv'
    '30X8S+MW{xO8~xMO~d5z)RUOTkP969nj*pX<g7t&aEy4fGWEVtEmT#pX4a(m11?BLTnS@?~|8|K)8xO#&ZE1RDw8nxDY$SXd'
    'V^f$BaH>eiZfzYg(%jqW&pkrGL@dvTy$Vj3LI(R{F7pd_N$^VzqLRjt;w*hL^K^5TP0r%1l5O?($y-'
    '5RP(7LX~2=8=hwl!O@9c3HQq8rsLS4RZB0sfa@sjjy7)%6OQH-EugxigLbaXR0vds~#^C(#j-'
    'uCw*(deJlgg^!H#^vO85W(JAjSg+Mvmcrrdv6-1-'
    'iO=!qU<l+FF4mOmLFsgXCXK8J!(VWh*nK#h;6;1c65e%K_EAS9yp{EwexEOJzA9J_oyXd8-'
    '1Hn`%Y9$zWn+Bh|@@k9=p3WY<lF*)V0&Z0=%WoM%cKaShS_#X8;!N(9pLgmBk;>qL#Q_ti>HZk}pmOFegHlSxS0fgY=|ZXY$'
    'P<y126Zypvp2<8A-8ci0brmI^y}N20RreMsKirp-pU8CzKelM)RWK3*a~g^+GObQ@fAkj?I|E#+J~{Cv)v|<>uZ?wzGB}bqm'
    'qL_2N^I%2r+*&DT=|TE^(3EKOy$XkxmtrWmw0raMMj~dOk8<+F~5#gN^*FVLJV4rAX~D3q0g}HK7#S46qTwglJpR=ai`p=wm'
    'I?Gjuy9+Dq4kiq%cch@*|~;*Se|#oDS$jNO=tOPu$fd606kS$Gy}sDa{PXA&h<`Gfo@jN*`oD)QDGQ7~hc5+}>@Ot)3N$8vG'
    '%jys{fAEK$FincIdIft08k!&{8dZe~{5~-'
    '*9QGW&_>?cBy9pO?^H0IF*9&t;o7yu41+8+pxr4A5m&>7W7NF4(zCHHg0%qPUA*!N~A7Zgf6W`h7q!jUC8K5|w-'
    'pFQHYtld3x(-F<j{Y-5+_z8yXwdag8!)wY2?fB(b>1!@(uUpKw_$?`oz;RP8M8Sz<YqMh~$ZgBoYn!02eZ=a|MW$~$?(5-'
    '5d}q-LT=rEk33-C@(5iP-PI1z`%^mqXjSR-mX2wJ0q5SFA8FqX6ZEEoS`F2U<-'
    '6uXF1}@8kU`~~oPeYKbG&Pp4vmu*@69dL*sE|qVk_*|j)_t>m(shX1MAn7QHUCDs;!#*ZyuL8v4%x)N%43FUE`;k~twR-'
    'B<{7w;9bzepftS4XnTvWaN=mQFRim5lqnJT3Vk&SnwX8A;g(H6a=uE7dY-'
    'y<wrJ+l!%bi9@pNW7h+X4|<Z3vLWZoN=uh>N#B9uLy6=H;F$66aqsjkXDy3;Hg;ENCi{b2odv$d8+UO<B<rVLziC<B*WmCty'
    'YGJ}=@IVd_3VZzx-j{H9fod~-I4o!#51TWiw-P@BJg?o~xgrLD#&sTAG73Ij;;kLLgwUW7Gxr^s9E6h5*L-'
    'p;3c@PVKE9sQx3L%iZT1$fDp*zrEE3r@k*|0f>|1~Y}-$Rnh0ZxI}Nzys*i9pxbjdN84oVQ~HBEFC^BY;1Og<_if{LC6_x3-'
    ')jFRm~coML-K}0uG-OEJ^?4s4dpwauH~>zXK#zo$mQ6zJ}wVd7?^Jcmr%a&L|qMhy=4;-'
    'f^zyk=fGd{qvZ%hynDAB9{#_48H%b8Lg@VtEreKnvzw3desk1&5sNeeydOE4*4!<my+5>LLoFP-?*F#au_hi$(-'
    '?o7o&L~tr!l^kqDSv)CaJ^Qb||3Rj0-'
    'UgwH%LhaH!brX|x?koUaV*_$Q%e)*%L^5@ifgXL21rnRCx>{<(bZJz#Jcmr>XtZY~E$0vUOH(THd1~{FjPVT*dQaQ`hiyE$o'
    'fI+bBDlF#JS(-'
    'FfNQuNA;iTD9YJo=wg72<;+f3t+AV7VB4}QcN^FcqYq`hmQL9Xa+dqs+qvRzg<w7PKO#Q8yiBzvB4*XdGg>YWa2Q{pga%6EL'
    'RZ4zGT-<`|CPnk-zl+8Uff`fmI(JJ`G2%YPGJmbI0>YrXB3V(!c@2BX(4%x;U@|5^QvXejJ7kA;Lrux4Dx4BeswX{hL1K<eh'
    'Ahp1OFERujDZT0Y&*j|20y_&gw!&i5{@ofx4Jr2ysnLxb4#<6NhtT@yt?WxvNCjdh)N76o1SWx=pqn;UnyciR0@<BPM@FhPn'
    'HyAx{k?v$-V>EMUkeU&GnR<!u$Kv;9hucnZy8pXBr!_bjztU5gI87&ZaA7KT3ASXQsUZ@H-'
    'Wsoe0L(*`$D@f(w~1arr&u8S!*HGb@^`X)yH!;>TS*lm|g4~c>olnHiY`|_Y(hLS7gZ1rk(!@2m?WThrdMLrqy`yu*6nZx5G'
    '@&LWL=YR>3!w>yYPLkX_AJO6BM;3tQA2`2=T1IL`uGhT0)>IYFjWF;*g(LfI~_AO=EfmTZuX=k;p9&VwB`<cK=$<B5&_rr$z'
    'lm8{>&hT_hB(-^EF(9fdo&vKwJ_?-~kX<}cl<r%w-l-P)Scv8EHqvFQHNHny@E-'
    '!oHfYsyb^aTN|%n4frlr^`fcW_Qty;vynUi!utT-'
    'x0y9d;bZ`=mi%CicdzE7(Pp+0UtvnRU*HPK&_+1qf%tYrsk5zH!=@B2=3-'
    '^3PvmkiAckDWdbHi{E?`+>zAa&wpFviJkRhU(S1@A4=N5M`JLXdsRu)5_n@9n2uRkC?*r+!R(A^VVzz=YQL2H#DzH;f7zjAo'
    '3&%9tl)<J2kz)D^8=`r&g7&}yw{+%L!N+EtNQbV%A0t4MItz@ve7S4`AUI9IECEyRswexhja6R7d?qiIw4)Xgy?`9vM4Q!o1'
    'm8F1dxajwhC1yx4S=e6ObD}2I*&1sk&`^jM{&Y)sp-'
    'YJE;6Uw_ta+?fD6NU_}N2J<YK3FXWzcD**-XH&k#QJgudcfQxv~&Mjnw!*bRp#{^$`+Cy1htQ-fm!uVyB3T@!uy*V~2o^;9M'
    'p;yrW%&v3Zf?v0llZ)@!F(jx7vX|77F*oX#gZ@wF{5uTbm3mFA29zyC>q5_^h`7{X+)fl!oT4CN?x-'
    'xED8MBdE0=#d9}{)lrZ6{qX1iGYF5l*j#Cv4g7gfNZshhKVi#mei5v@pyV8>`<)Y;0MB7%~MnHI=9^p?Or1U}fQ%`ar>Smke'
    'RIafUjQC@qCUGEN&BW8Yx+b~I<aHK%C;;k`>XzQ)M8tT?+`j{sRRj0x!(xhPP;6;;`OrJQZ(cIE4bI1N8-'
    '7?Z_*=nnZvo7X&TE}@tY&hW?6rbm@+(8<W@&V8AE5=#8og&l0f)<XeDdQ97{5{mHq!=vOzyC%<*ubm!dY%oH(>}J&QUO&-'
    'IREoxq&1mF2A#^~zhj2JlxK*0{w#d07tzZX<KTodzXFYOT#x>l@4)l%&<-'
    't8f0!L6pg%zg&PKajhls8z>8_CvhPNk(X~Vm;t<C~jh3zV5mgnn_Ph9n0cjHsY&k=5y{BS{KGo=4P=IND*rij`cwEzIRY0>%'
    '>QdMT@wCOR`l6piSE_f!%4CT9?LHO%p?7w|<&xiJG*EJ6|kJ33(7Eo`}jc3u$E_FKIT`kZa0QNSS13NOtZ!;4b*_9-'
    'cKLCg{5OCPZmIkBdk#9aV8(+k3bH(3Yc5K8&a8a;t2@JO`ZKzi&c5G~1h8Tb6TP-'
    '}nWrg8*BL+9Q8+kZp^Du~HGdb**z)PbtF)*N43!5-'
    '26VQd;H6pfbtU80(Y*t6o;i~9XUGTzaPGY7;V?0lgS5#h|VbnjRGzCZ9F1d8IX(LEGE<-'
    'M+#C~J5OpC7=G`KBP7xT?(byxCHpsq5cwuVV%XV2rSJ#_c{<hFFJr`~4lT8!31#)Zm$YxrhhWgX+n#tdY9SRu%6AgL*e-'
    '+z5%gpw11FEUUB%CRGR`*saYY&*Z$dFmvHz!Id_Rx28Eb)KQj49!dClvuC>O_iR{D7WytYD&~Lh}V9`f=|mxS#F`>7l8J|!K'
    '7}!5jILT*&-'
    'JF#SAp`0YT`@{0U7NVxy&0bymBR*fwZN&rO=JjD~lvy#k`}|1?Ukgjj=rdbgvWx6rzH>G0a2plL(F2L<#g%bN65;jSbq4i`T'
    'zrD_EwI}Ldjd`JaBYR_ZL>^b?|TI?>B-b#ie*F(Hd@K@WEf^-'
    '1l6?E{03Ii%<Y`BWnAm}+**ep_^FOl`P|NRf!#jpHS*O?w9M>wBoehS88L39+c@!Ys5yLp3*Ry;uW$fwf}TRx&Q?yl!jRjjO'
    'WS|?Ppoi8#=d2S9b1Imak0_?U&wlqcH$5uK^2a0(J#6eIXH#XCPJaIK>D0%fA9;D_a!2d6ftJ@M@ejo)6A@dh79m4lI$Ww+L'
    '<u!g^L4_df)y?NZeUz1V+EX|Vr)F>1HJTZsy-uubn+OCFQGt@2z^9;I#9jz3^n124B5gDje?;*uqbs}%wRrw{0^ZNtW293!>'
    '#!Wqs0kZ%3EafCOtDfL3*ksO{Uqie87Uzc+J-'
    'gHSoLuab731!{c2Es4Dnr#DR*dh69z)|+~V@<BdI9qa0x+(%gC*CmuHX*T(|P_@)fc<#<y}?3m2NY=Pf<UxHrV_NsN9SlPbZ'
    '}XGvN9TsZ8IdVfnI&hJoWlfDcc=SfjKt-UrBJb;|Db9s2`?$X1RfO&u8OKnyL5nca7br;cnzxzt>+o6Nqb$d>;HAE6HsT}Z)'
    '`8cE1e)5y{v)@~Xb^;9bnf)pZZ`8vp{K#>o-&6;obw_qb_n<7X(3hjgAz1Q^{v#WV7WiHqy+9qim*89F0|7b1#W@M-'
    '4XCuBUlGjUiT{~r&21<`nlP=&^;$UaP+22F!fWE0#5NZ9ik8}w+rV=Wf9I`z5beOz$lRz;a)CWMmX;uPA}QK~?#emw(amcio'
    'MV2giO2+AG8xzDuEZmlr2Q0D)9^x60coMrXaec$(ht3pj!fSy*u(2ieG#{!<MDFU3Kyn@!<^Ck-IbPCaORYjAC?$$gT3>tS1'
    '#TEFlsZ3Oh87C(u{XJl49wNIm%#PmfgEdFcU<0b9Tx_M5k!d*byXjx?OxB+%-3{Pt%L?aOp6BfS5j}^w-D7Gr55Yf9dI$-'
    'ZjIwW9%{x4VHs~mUihjBui>PaU0&rlk#E=Z4&ApTWpAWhS@Hxms0K$Ejl)pcT*u#B!5N8>JZ#K7K}`i(d|otJ&U<LYWZeK?#'
    '3}!>G_9?{U<?5`b?&16Ald-eJ?`V=94K`lrkWcb@$TBtoO%(CPcZGphl+^&$H@%2^1j^CIM625V^<YsaFk3?J@Gc#ciI)NMs'
    '=p!TW7YGBPn9;7T#Q6wSDQ<aVOPa#&g7>RQAW8rlK(%0Ed7k$sW)gH5)s&wzCC5tM&U2R;C87Utaooa#KVzXkXi&F(cj7MXU'
    '7TGQRgd~E%p0|2+C;HTY^m9|>QG~>J!?@h$2hZw8;ZMV-WKs;RYxv~x-4-'
    'I7YCQ%GLj5nUJEk>~0439*3Y@3~T&dXsi)n^Gm11|M2GTI0P#CB|F{n<sHHz%b;x`B$DCxl~s@oAdMCgA9fO^+2`WNsk4!Ju'
    'x%aDF|mT3&E?l2WP6yCnR<F~m&Y6_gBBO{x3M#rqd_PuSLw+!RQ}VRF{>>WDB;zfRo|e)7Huc+~IgIV&&~z_>Ax4X!;%wU)>'
    'YQ=K$86|-DCY`JvN;cxAAO4_rjo{_rJ+-'
    'NdX4K0a*&b^6Kl~JacKEvC;5b)<2$h7U4S%^IZ7Gb*xq}7z}yEInoEm97|?(#~BHrfQ3ck!hS*c9!sC;R9LDD7qlDZLSc-km'
    '*>p;jggqN3ultQr?cHb_zyak;v>o$&d4P>a063oFt4$vXQ<j&RMM8Uuh-a@CElWvaiz7KxV-'
    '^etJ1j3!fwLqjESvoD;NH<u|k%BLaZ8_u~#gTfb5HAf(G-'
    'vRN2UlWhVlX{MBVZuFp?CB|rK3m)2Hp<1$djGK2oQ4b8A(f=p?G#<GUn#XFSFVun`(20i`z$n4k`9N7u2n$aNCy+y?{{s5!p'
    'QiHEt4Zf!CexZ^NjE7gBoQVargb=7qSlWCr@o+wH6v=mu^)DL-'
    ')Qb=?JN`Dkc%q7*VrV%}X*Q2&kA{Fsz7K1~vSubQXVl!IEHVJ0Te7-'
    '6v)A0ILYgr*9f?bi8yGpKbI#I^^kw(2_k(!OrbDC!Lhy8U+n=%(WNDRaZ`gTR*fyr5IS&21YS^5)<-'
    'G>sxAFIn|V0AhNeXkKk^>LNx&mmaDlykyZtNpIt(14wL3ua}yKUX~~)ux1H2S+<ppzXs1oe=tQ`-'
    'vI0V3^Om>Vo%X^U;0@q*H0eF<<|~0B8M$Smi6dC1yk>GAYL)k_cYmCxE=fdTOc1<52H@6`cMN^@APj=u%HK=fJkIG*C=61Js'
    '*_B;?mFk9eo0b!?;otB%(gjXh)*Qzcx<xOq6W-'
    'wbODLu4>TTWNTX{N`We}JFr~HDY1Bl00!j`^Twiss{4$wwkipHGUR6xKjR`MGW--WQttsT5M56>)dS7gbF{#!e@a_r`uIGAu'
    'zKJ>{#EL`v2g+=%4e={FYN9mNzag~hSK~fZg8eqSiYOkt?Mix#Q)mv~6S!a6{C}>hv3cgH=AURgTLE|h)O8L29yqX-'
    ';=CmtRhWQAqI6PK!*v;SUC7Ht;kGSOo7JG3)tpOvs-'
    'W9MQ((HtQc4i~#BeM{K86<qRuXK%;jMm+D>qq8FslUA!wW@Z6NdFW7FOmM1sj*b6nSwDM#b=h1TkT={$*#iC($u<t#G`?SIn'
    '@Y74fq;*^-'
    'foHfr9$(;|)A5Gk7wQD8DOI}|fp?7u%G3AXa)g4t)S<lD)3$iJ{5H5P4NZ|bcr2`JaOx;B2h?Z9rk6KF?I)+YW)qSQ!1CX(E'
    'CX>M~iomxzC1MaA}+0JtjE<AP6XPja08W;bh;Vs9tNj`n;2n-'
    '>YBd~Pa_YAgJG#qF00%{8Im;JcTkX;hiIWL9?0Hf#eAiSrXp|uOH!I4<a1)S`zFhx2+zDBaMUFUK2G6ZBb9H6#R`{?Eo{Uhi'
    '{8Iy?aJ9|Qx748GxnIg6Mq_-i(zo1oB``uf`VS9l@#Uy64&G_!Wzm*|yrUwc&TOz2>xq+LcvxpC*oGqR@yhnrK1Pm-'
    '$|8XUcqj5*j9bE<!sNUb;CyN@Q5>?*eUx59t`VcLAV|`3G%K_K6w=ozD%+rYOeuSpzSY_?{D{H?Xp9|FOuRe-'
    '*KrMa=JDG)=Cuq>ZdF7yq@z<R^-'
    'i9h{w6Z25vJp?(RNpDo^m!doRf`oG$;2a?JX(wPC@!uWyFs3s;Rjk;t}i;YgZF>0IRa%yYqQb4{xGI<7qMubNCzZEjDx=oSp'
    'Dx;L@$JE539=MGR@zyKa3|aq1E+$Ge9nRjDm59I6i|pmdIY*Ur}@G@xOvxdu^O7{blGKTS36@nStu7N^Kx87m2A;i~sbm2MP'
    'snSMATvxg^Ogcp^<8{B^+QIr~xYAdT~ZXZA{+W?oat%_)D;lnjXXqxERiSpGn6fdqbXS5Ke^TT{oaih{7$@uSjJR7%g&MY13'
    'S1$m07(*gk3P}gSwMm!i`-'
    'I9C?zovxcsQ*2`9r}|CR%j<*<JpRHMX;N|JxsGL1T;+}QZ6%;D^N0RYkI~;bAm@cj$f+lC&&={yIW@M|H@b;0tJ+G^J_DTH9'
    'B(1lAf74&@^bOaXDk^snv9&HIuFgSFA3fK<xJ=BRR0ADP}pCe&&4E8Td-'
    '27nF|hMLzNkg~W>K`)dSQui2(jfqd9jJPCc>TIw(QpMK(e2dbfZiT1J@+a?L9!B*3>@#oD3IU-'
    'g)yselpWne2I{Av@vOLrWB<J`ck&VRd7H=}OhHU~=XHuTPNWwehMHlK0C^}@np1y0DsV+?$oJZb!h#wjjUrt73*i@ZPs6gPU'
    '^`0EBEo8`aJu`wD~8<;2M{usGMc3Wd#_?_Mv*NmG!u+cEF?Zt!CZTcJ|-'
    's~**mH}CGrO!N`XRZhi&!!|n#n3cJnuEp!dYfxz*g`(*=VkK1`bln{En<Viq+$HK$7Zby<+0(#XAdu-W)<2g!)+wN-XD`0@Q'
    'O>1pdN-'
    's9(eftDeQODeBY?L2nv{q?33&69Lz`q++N}4PR@fP<DUqBLn!B~zUYhKDHOv|@9h(QPxNMenVEyCVazVwT{niAq7?t(AkqQ('
    't3bBVX;OrdsaLMgnHc8z<)mAopM$0gvzpHZbIwr>$|NrfDi-6XM73ZH!-'
    'Ou5{7KgJw<^e1>J#3+j#{rOBSBPuz)!=H!QicZkmjrGRel*X8Qpw%D;%)YNUSa}cwKMiIoj^vN+UVOHbi0=2W%+`>sEW4Pi}'
    'WpuD_6bgG=RdMuYgH*b<{F2LqSPqg&yUBD%IGEFhg@b=CIeEW?oq#o9?qih%5wjK@CAM9!dDY_vN*c{Kh6xgRX1o;|UQBR{|'
    'J_5R4_DFk~s(l&%ZjO-PX!R=paOi;j9&g_#d9M?QlCKQHVX)3=%om=(zg@~s-wIW!N$*mK@_ipzJ7BC$Ck_$z1%$AM9YtH-'
    'z4qn?H1Jr*d<Xc{k9OaMP#lpRC)^C~zW<Xy%VbO<zN+7<Jh4(_y(Q!5{yRj@AoQ&157NXr_H%7|t-'
    'M8vhN1tu=ii475cx;RP<+#m7bJIeqC-'
    '5)VbcpECxIb~K&p^yXN@!u&51k?a<pa8lo4fHYJ`Pz%vJ5SETBJY@Q=miDB8gNleEuY3jm^hPO(uDs9@$!hwO<N0vY(8OD`p'
    'Vd(tiodsDh0X)zQL2t=t+yq8mvO1BOSae}9!4NJm{DItjh#kZ}XaFvHxS?)Ihga!ht$%nt-QvO_?oiCVAgUDRLi$asH?D>;e'
    'L_xpwpq>7}paZFtp$J^0j=GG__mqT*t$ZaNv)qMOj9~TEvYD%YdhtGNu5-'
    'TP11pk$>YY%LXg_K)la<7jIj4>)rTeI_fONC11zEm)7H-*>Z@W-'
    '9;jWM{8$KWY2zV=?Uxuk)6$Lbx*xrblh&)<rZZ8qE>6?|PID5Z>bL6>37so>->4~^-'
    'Hre9~Bns6<r;Ad%n7S^~SYIm^qMU7trhEB~;l&+)7wb2F98`v$wGKT?|jbMBjvLBr2JY%(6Kd9yf9;-'
    'MIlep+7ME6}~ZWu7zeYB&VG&Fupc3BABYrPUE>u8k>FO<>fcmthUE&`<vIo&(@OQyZS;J#~yJKN{J;gD&{C7;GiY|2Gt&$y+'
    'lfDXjYIL^$&R}8+B>WRy{aV8h&AoU$`<8JlrZfYGQ)qF}SbQ2pq#EVsSRqL#1TF1ci5*BT!a%&Xr8?-'
    'lKOAV!ElX_7<Nd!|;fvMI(7mA+yWUH5PGB3Aj4R&mYr<qQ;7(GA+owmE!-bLoLcESRC?S9?5o|hrl{4GDX_d6Jfe7d-'
    'cGxTVg;8&Mr;(BV-YwDOMp!B*XqRMqvU_uP;zWXGYnLsvR`PmChCt@QQ9=(F!CfwuMD4XLO+9}f~1&eVY@Guh?(?cuZUy-'
    '=?OM%qBNgE^&Hie$(3{^W-'
    'oYf~Ll#aiROM6zox%W$UwotZ}lNBH7LeysJ%)1%}bGG_#t}}uzGIM4xCzRhBMP}^b{V&=Qdc$?L_w_KAzA#hT*MVQL=y6~__'
    'WxcVrPz7#Z>Z|x+?nxf^o6T#h#YGUmEt<~{z{D~4Y6BcAjo-'
    'A%Ue%W#R5;YJUd55=EUXoc}cs&gEUBr567(UzSFoZeJ7+K0A53C1(P3AqTJ&iu>&>zx!o}Vi{t;$8X_!njTKUz?+)anOcmyW'
    'g(|gMv@I4E!!Ojf^dmrbkJ*ky&Yu=KY9<?dp;lL>4)fL(zFz^tmjEAkpJa6U>%zZKr>*|>T{z*RX}(%QZ>X93uTox1Z9ay49'
    '&fk(m4u~I`&)iji!@zgY&t6W?0wWmvsfI=I;DCu)sNqp0sn1v+BtN|-'
    '>98h=hD}fwDzea8+r}PExa0$zlZ<~7AP8YUy*lm`$com5mjcc*^BIq7K;T=DP*M7=*-'
    '(rVIij`*frpP(qPL{AM>z%0u;8!ixSb8!?cHx`Q9`{;t*~eR<2S@*5=e&-'
    '~vz7cws&Od!bQ*H<m#IUt)r}A3L4DT?L0Ptcw%EGqTCL%kmM(D-'
    'XXtL1&@`o<a`77QFkt4s(#*w)@!wqj(J1@?4Xgp~ra?l3KxFQD)K_CjVH_32H87Lf*6y@Z)3)OH$vBW}Yoz+NTANzdr)%q5j'
    '#9d<%fw+6m~x3@NokWC;O5`KaD8#9rSfi-xg0bS}pb94Cff7<Z$=QxIvLs|<Q%T2_#auV!+ka7b$~su2l`n?#FlLwV-'
    '6<_vNNzTSC>u_ayeJHbqzQ90D%Ezz(cD#-jwEg#w@E7^v;{G8us=pXfewf{P4U}+Nc4bIRMr8>btDn|`FWBh?-'
    '((R%I#1S^Yw<!z8Wp)iJR(#vZ7>H8z{efA|+PvgP$6QYY>!E^w;cn=ZY)Y<;qI7xmtH~(n6sdB52QyQ+3>1(vp?$REV>g0qq'
    '%AN{MH>%O<z_aoT_~;YPc?k~Ur)&b`|ByPzE$2gC#d;qXG+2C7rmGoOkBDThzDQsnV%WrxUg5*+bt+K?1!_u(zl<WPa{t~8b'
    'xMAnuOrT#mD#n{lmnD`nR`9>!6U_XgB%`DV}BVn0uzK7+NsZlFEp&j`-'
    'gkW+N~4TnuKrQVL#6!L0Fi(#`WKkR@=Sld!NLA5CaZyB*!V-'
    'hdD?dxb~p49THLS<!0n3A<6$y8cw?f@}MA&4c5IfGTS}e%1x6;1&(33qVD=-l0#xd4w5SNdZ-yh?77AFXe58(HyyEc<*F>*~'
    'tSe=AtE$(PDsUc$6IK@^VRs;>iowUlI0Ec^Cz0Cj|5Pr~2}t+C!q#ifCCva?`^a|6o68v8)`C+fGZ*XtG_*sUT<yg%G#nIDT'
    '<6R_*f}GKBg^_sk_mqFBccfudJMpOu`I1XL~y>%D`NnM0@=`Um&z!U*{HtM9}OuppAEkqM%{G&-'
    '^)Vh2M%#;qb=8!)7d`82PfL&mjvD(rwUg(v!CnxlH0IV=Q&XfN(2fW%Yv(i>T!_IKT<&}0xeP%SMbUGPR3JmI#*e%lT)@X~N'
    '6GgV8<nQ!#zA^Vnz0`E3REs>>RhWAvwW*u=EJ@<GcSq^tF)6Z6H6g)XYg32ta&%@WhQQ5Ncb@mn7&X7YuY?oaWn6wRNQ6~PM'
    'h*$i*S+RB46+&|>+wuQ#IR)E?)cnS+;YTa_;FoD#csy5xQ@w<>xZorAd4%v}>Yfa4GWne6?tJwGQX;Ie>+sHXMzgVm8+!L6t'
    '2VK|_#Q-T2cD=2$Wtl-zWULqOLvBG|DxQJtD-vAe!35@hq85Q>UR?3WEN^ID|~;rfR^!rbk)lra~-'
    'x@rDhIZ;7Cs*#^e96ocTd)z)YDo(-SS=$B04`QoF;;PH}n-'
    'hoksM0>9!q<v@Lo9us4O?8J*0VI)g58|4xP=LlyG{noqbv+W@1!z3iZL7WjqoHG7BFexcLv}~EgF1*Gm;=W|YL24QUf_$^g9'
    '>_riwR*rz?FqWCFq^$`;v3O_svaF`qzv}MIEb_Q>r2u-?arII3`u&l_L7600y%~K+ol^eck{L--UtmcGg?dF+;#Jjq-'
    '|eBF~<wK<;0k%XQht^DCS@&tHETVWM0Hk2IwVhVRzak*Ar=X^V5Mj<qUC=u1V5S$<#~-'
    '9I3!SdE2}pY`GMS@3Wx6*zB2qbFxp!?aA5)7gkP}-'
    'xTQ$2bq)R+#u|no))e{SVsmY`qA682)C@tN>ed_V@i7ctlmEM2)kJxgqs<2wZ;S>2E}7b6A7J$GVfAq?#GIE>A*?HD8uaD&8'
    '(OzwIjXNjb<ao5Q>2WQ55M=RE%1HBHUj~IW@=GnteiUSVK|UX7BZ>r~w=ny28}v1$=r2)8goodaJmPnV!TAm`?#`luYrUIB5'
    '4j2n`AN$Zkj8(41(YnG{Rrss_Tv&x<!6E(D_R+q%*(3cpdjBUAhjZtBQS#AWd44|;?ERUF>7RMdV}17QLf@$M(zv={%A(jfI'
    ';;jQwehxe`DL{|?hEC|Zpa5jeBl6nZthCdc1@<%M)*xU-~n{!tDv-kcD)B`anR?C!sm^ow;I8AzX|Dcx2`MPHg6#HqK$6;%S'
    '8YBJSj`bBP6HBOT2}XWa^I+W{tj}j3py*G@ATknV+l7#F`d-'
    '9H$VPXv1|Wu>s(7<QXmxd(d9q$UjuzV+ZfySfCMgV7pWVpvSZ&4eM;(QeU!h0&5kTncD48R7tepxr<YKKfW>A1`TY7s@eAMM'
    '51RF3<@!7ju<<kz}d`{G{+)=w|K1`z&s=wh}<z?5JCMQ9(r2{)3qk>KNDZ^U(tdMLpXnujZWqRGe`Yqsh%G6u|0h80BlCO~U'
    '0HRXQ5<m>KYpCE>iB7fc3d!zGQ>i2>KBDed?{AQ&XenH7&aQYE$7>;^Wn1bvn)<6iU5PbSIa^N%yD$_V3z%?6e$?}U$RFWN-'
    '4UKHUoN(;OxOv+5PB{{9z|iu9A}j8g}OrnE>uRYsaxq(G1*dRN38*l=^CWclA_XW`#ZB4IrKk6p<mIzEYbu{Ia5jpGYzwZAP'
    'ZoM%m^_tf@kY%6$}$8E)ewJZSS&>nXa1w`J~L9Ma{HRncLQ;ycX~AcjcxC$-'
    'IcR$MxSIE9rh#Ujbwvye&|CQy!WV<W>vzXhTqR%}}?J2o!{C95jKCCzT@R3^f~FR2w_g7uKNC#|3v8&DI0eF@z~RrM6s3xdS'
    'WFwI2c4I{yf^pBYa?Er(n!>h@4McpCLa1JMdYW#V#Q91;=Y<wwSB1gxi<*e`Ddaqzy!wv_?CISfmsj;LVqcJ$tjZ{S9Q=ff&'
    '55!J%;1(vbs(X|^{v<a+roDOxZY%0BS*u9)-'
    '2iiJ7I>Ps@lJXgt3ljs+INJGml=(UwIj2mNc8vX`a=ct?i<r*0gy4AD3w<x4K3oBQdrH%R5sV+3Uww8(Qf<{=Cn?B^VLFZ<_'
    'YS)MQGH(tefBXMQoi5~D~#x#Z3UE_?CEr;bDPglKT`xhqfkxO(~mIws%=zcnXFND`zcX_O`JNCJ8sq#K`$PL<$glXgWSkW^c'
    'gCGQ;wuP2Q)d!N>V^lTAy$rT0|qmW-nDM+^Qj0wz$Z>cx^^kjsVPzf4{#`p);3qrb7eFga!>vP+`7N(o_EstFl4IE!$4X`-'
    '0Tj+EFy~af0#EsiX_EFxki<f(Wl~NUk3#EmqlsKYg;bKU6RYR>6msi4ZF-FY2BmR<!>%iKyZJ(%$lDWRe~FpoLZE$zo=BVy('
    '9hHfkH3zfF2g(UwRbmNqfqx*hh@l`ovLkW?fARLun@>Gh1y8k;g5P6J3SGlaT*cxH)jDhO2u$m1nS7i6b&Cg-T3-'
    '}?OKAM`nZy-A?#=TzJ^E#*FN-z7BZ02+Y2I+cm-ba_X<acnn8%Fux8UJY|i{YXH|=)KzA7g+l=1dGBP-^*y-'
    '2t<lQsDNi=9s0v9Ppw*=xLEmJ844~%`1TT*y({3kHG=Jsa!sO-'
    'n>R^=O#<!?7&t$4$(0PAfs|i=w1S@DtnRJx<PX65dapcLw$W3-<=|2SfPAYkI%m1jdx@gqjz>p?x#=-;&)pRgAM-'
    ';SBZCNjXDP>%WAl8rXdYY5&|N7{Gtlrb{;AkL3@SiSJqF(xaQ_<CJe819P%b$&PN4a*YPsjP+P@)t#5x^NO@yE`q2XvR!tV9'
    'Cxr)Fr+I2YIxdO5j3tUu!dPKNibKm;&&>o)~U?va#8QV1-+P|C@BjA~I#fR?xP)3w4<LJ-'
    '~6K}dDG%1eSXmAp|?)zy_a`v$<wd;ZLgEA%h*b`jmi|{6}w-K&;z8}$r+iLVS#hs5LvclEU0A$4iRZ8}6$;DF)0Z1>-'
    'dc~tis3EDG9rCcfb5xBxzRMSbb|u~uKyz63a?!z{yS7bQ6)!$KfZ2*#y|^3dt8i6m4)^OqPQZ^W1fMBUDmjX8rl>kDuV93`N'
    't*`Xl1pT7zSXv7)4r4a2~<HOlz}qr7YmqFr8;Hj`A6pANN192S*;}i(bf(@lVn+QHaVB?U}zLZ);pkuVbQzEGvn>_8Oh&F&m'
    '4)KT=#U#07eW+-<4*qXVt1Fv4!dMvb+0UWVigeOpZjun5iWNuFz6m$z=kOfShmYB;9ejBjr5Zy`i>-'
    'UA9?Zm$F``H=rDJ5kjR&g!cdG>_?rgMO6@oabK!5CS(OKhMnmyl6TEi=-'
    '^=FO<0J~)<~<3J5Y4hMCdtp!45oF+)K5u4jPYPocn(xFk@-'
    '%mGdI>jlk8#HE(;5hi=)N6y*aQ=HZ|bl@upU>%tHLvA$ufn9Pg_iI{QmfjX7+ybMQD94~J}{h6!mgVF~$-'
    '^^GA@H+>ujF3j?A`@6Nfb)sEMWM)*Guf3qu!;hE(uY^wZkj9D5}I&*8fqbTO=@0<R|ibqn%%H|HxP#gk+72}+HycPZT4CCci'
    'inYV5*t7+-eKr2^;&0P%k<nSxSx7&6lgc!lgG|7pN<K_hb6KLd;7@0SeUOMH7Bpn`q0elPO5oaVEX0LDDH~-'
    'yzoThE;XVkS)YMzLsy7rb672<s(^H?sdQGk{|sX?eF}=B9(j?<Xn5eS@!q{iiBv%eg@Bo9h|DhZXD9ey3?>90{Rsb=MZ2bXM'
    'cjf$i;sYWG4R#pk*&F6!uSU5*k!{(Y2$HjKr<FUYt(A1i~XXQl_SIOy4f`V#gG;TkE2nqoOB9^~<Z5Da+2VvU>T^o6P^Xf54'
    '$rgyn7aRqDEU5&O7e`C5!5AIUENb06m?Lg4=8vI6BDn`WcEmm`qDdGcut{z89x4{w}hZQT67ajxicfQ3o^n|wd){cZGQ?r?2'
    '%8|A$;bsX$O^f_~lqIa0h#N)V97C=XCPa?LvqP&3J>X{4(;&EQL1ZWmpmZRnmKga+&iofW#ZWUE41U9_EtlIlPpnt;=>y1is'
    '_>eqy98Nv7gIg$vkS0&uK>sJrr?;EOgl64(GRkG-CLq?VR;`mP#wH*T5<fMAzbhMP%nPnxOy3?3X-'
    'MDgEaTKHh7<db3$mDmaoL0X)w-xs6E=oL<^c4mPyPe6u7H*=Ibm~8b<<Ubp|gK{laMM58g?*OQX-'
    '<czAd81@69cQ4&nnBfE^}Hq8$_1P(iB<KG(4>KWNA<TPm&CHB)6Pf)UC0&O6jQBH_=%z?z63fd*iIVEiKBn>L09@~oAJ+>V}'
    '2itU(C$Lfw4OhyOOyJE}T(F;H(+vp*>Y!EQ0O6C800-'
    'H&fXl0#hDznp3kvt*d&rexwP?TC{4=eWPPvVG2dwvBZN%{51HJQH`mg4I_)}+lk|7cw6$p#8MjJ8=f>Za|46maU1l1%eE$1w'
    '@<3C&B!=MAF{I%HCwXJ_$*{{aTkyP^Y07R-4E>A(bQ!LugqGt`S_0-z#2t^@qE4hkNc3_iI(JgKhD<K@FD(V;@(mjs-'
    '|=4avvev73SytZEl2}JU;&TLa`taeAyW5<IL$;cIs-*BvB^w?;~rl}!81ME2lZ(=pc#IbettGcx{7K7+#hgbU2D-'
    'nfCpQ1C@1JZSvP!MFz$5`kBbuzRHcf3SoNyyxJTSSG}1<_HE0D*bZ*DQGRv4F!ql9(+45O^qW<9|;#CH6I(veSJL=BDo-zeQ'
    'O8KJ0)Nlef_cMCZAvIZNy+s_qu5BhtsvDpRnZ1OT&BI9Y<PanEz|a4{)}5X8mt#fDMyX$e%|k(^L+>ykZ%zBRji>ROsZ+fW3'
    '<CGkz-5NAjgp-'
    'x`kv<RnM!sgBo0;F;*VCwqnT<hA)_@o=qxdFf1EhC0#vX^jH?(FMBZrOYWt$(trkz5Ot7r<^S$+a%H7M4RDGddGDn6<AQjeZ'
    'j54eD%rQR$!A{0{~7I&*SH=x|soJ4c6Dn@b$2FoD7=@Kbx`sSWllYJ{|^%ajGBWwMfAns-IM8|U(Y;K&)d%HJIGDy*R>SB&a'
    '(>p5aD+kH#gc}0J}q?AYB<C)ur?L-'
    '|_;>(|4vuTuqOY&MieVf!ziRMDU%M)2*_d@kpaVi7Lmc!%qh1MaIg@zM&GrXTzzRBLYjFr?L?uBhp12L-'
    'mR7TOCH~xJb`DC&JiFcNKe1XwuVGY!yElfJo<j`IAeM_Ad3w3Q=*jFBE79<}#aC7h=dviPBR~=V7FtmHlicN<tBl06@MS{#0'
    '>pK~{vG)AXcS>_Q$-'
    'wbsE%*F$6_Pc8)^>2#AqsKE2;hr|v6Be<j61LzYYxEcAr<V{Ee_%jMpFWO#C$>XC`j@_(*yi36E0IHRXo(FBkr!KmD0oxoI6'
    'dVp0oySv~)z`3r=nm@zoyb>&8`#dlse~Khv)rkfY!w2%Z+M8~>nnhnJATayhFz+4X?B3A&9a+yd}l$Ip2C5CNYpcm!@cx-'
    '?L#+ocA>d{KPquSO|%Iu%g~47ipDEv3+Vo)oyv?^LC*tG~xh=<j+AgbH2{fHT)^qZef^I9it;-'
    '}CA$J>_0mAnMP~7u;brg?3__j_y60H;w=HjdtPNQPX@e=J=_;Sui0LQ(fxlMk8FalP~e`M-'
    'iVmrgD5}@?vF@u2|pQKeAt5NpO}qe(~EV!CsaZXR51f_95USW3;3z2M2X~50KYPLJsv;(Y_wCb%#>UWX#-'
    'H;BMCi7GAgZ|8HJs=5`!psMAnURIWe#LPH*CG?pV!5wqk@C$3W8MdzA%m<i%kD1TWt?{pNni%YX^J=I@xXvwHc4WQ{e4<ux~'
    'a;o)LGqTVhsO;`EhWxS+HNdZs5YY=XQx%=rSD3zdcB0ed{i4@^1nY6~;^90|PuxpXHlcEF&nzWkk@M*NE*1_fbIz~7MwSaqJ'
    '#kz%W*iw8_r;MVq!<@*{2G}#q@TSymn#ENGSys9kD>@`gq~=)x+U5Ep}v2%`|>uneGlL3xWN2=#Z9myV7#jyDq}R#nw%;U(>'
    '2q-#ma)~MkGv<@9(BRkKtR`$Ukyt61;wMP<27+>}=@4p0z&itmTYl`Tupp3z_qj`@>ER8mWKZq4<9R%5qh)B-'
    '=BM#vFu8FNnhQo{M;7r^THbVC2wKkacYgZWH}&)n43xL31KeLSHWNW^wia1eL6ukoB%OIEw4PxCWczO1jYjdRWwejC@?Y5Do'
    '@ep4}&Q^06WL7{v{&W+DbxX_3R1t|eeiPQBQ`-'
    '(nhfA7AC=bz!EH<O&&npR^!Dc%KMk*6HA{nu|E|>iZg6?ZDH?%*}zG!(@|Fak0(~^*f%UJI3qol66bno%&WskUJr{S<4x9+$'
    '9$QUXVht0N_JuC8gC0%-=OA>=UK5n}Y8Vv(_I=_=ss-'
    '>r`I>&e*ze<HlrGZ``1TWCe#%)jS@wQDqvH|1=;(4BAjjB7U#wA?l*D>DiLKf@tM}7*YVm^l632@Hu$FV$|I3gF6Cgr^C*+a'
    'j`9P*dK|Si;D<;3lTg#9PerhrDKJD{2jR<9SXLvK;?*yZBXW>>fAR(W68&fsZ0qeebx%kIAGpK>QUo+s8*orA0z&be5=Yki$'
    '{4+?k_A4qaW4b>o>1k`}20MZ2Ms#X>R44`2ysRO~{Ow4~@iCpp(L6<aXI^lNm^uUdTl0U*M&YwUkd<L+XNUMDSISbmC#tYev'
    'Fg`O7F2C501(9=U&C`M%KY!P{;opMTfI412sCJNXhWh|koW8Ryr7Cwd<g55GdP49q=Jhu&WA<fSc|Q||664JWQg#S9}}uks$'
    'S5)s7Lv+tBb-ls&=UCDz?u#87{tDo2$E`t|Ms6Ul6N6MPm&$L;{jS@mdT@_jg3O_%s#56T}nd6J1dqExcP7-z^X;-'
    '1kSf4ikp64I7R~ypXPq|+m@pz}S72(a;N3D%gd%8k?{5sGZrq~Gk4V$Ftr7>RK0~WngrbnK5LHawh1|4~blfQXE&cN1RU|U6'
    '&g9JL%W6=UER3y?*)g+S*BO6P*FJ%+1=cc_=i9$j2d@9U%ll-*x89mGRh)=Y2J+EbafDZNeN35bGmAx4#s-'
    'p@WH#V6If!RFaX!{O&d9j7ryXR79;`77H<@;utP*0wAv`-'
    'cN$caqE2GWg{ABQ_R>M%K5z#1fkUR>UU&MyDWg0XJ|Tn{hwJ&+)2_h4;+jgbfE9LZ#$XQTWV<7C|*Z1a&3;#VVtWDLI^NDJp'
    '?u<~8lEQh=qJqGHKUvS+89b)qMD2%%Ru}@hwS^-2<^W1Cch%4N5@3_H865UR;>Kpk7$D|2ndpRKIe~;98YQS0-'
    'p2sb|r#IcwnKT_|tnI1;#xV_Pfom1ueipCt1bY1``sCOxbo0PIxQ#P7I1w2_jj4#OA*h#tKxaVC%QZd};S)?DQ6-'
    'g1Bs_#FUfB01ot<~4Q_;WSr7@Eukkz7`pQWrv@TV#;`BI${SYIKTLrM_K1ifeE0a=Xzw-'
    'mA^VNShEwFGo}7{`dJ3_io+>8El)TD%qd4R=s$m+y?b5xUQYm*FKKf%Pf)?Gp1(K?)IYZub6ocZbya-RYQAKWcKE8HFj0gn='
    '9_Uh$^@GHvkbH(_K-2s(fP>5|1?0%1@nvu53Ur_r6aJ(B=Ig6r4m2$fsJ7Yd`r2h(@NqezZ0W01rMh7@FJ^4S>-yRV_{$t-'
    'pDR)3WLo!I>M1_47$T75eW;Ba2sD63t`aCTpE;tN>r<{qRRZG}~mr&5EZP6V#zFDnLfvo~!tFh5o8Q_RXE?YvdsOUm2Kb<k|'
    'h8tIchtYT$$)AZQ~&-%>}L#pHA5X@*T-'
    '{SN&>{z^rmh_8EYVMl;L_2D}dERkzvEsP8Az2SS`>R)`7h35G4n>yx$r(h(J{wpP#x6hl<i$$NJ5q_vb{I@f+!<Ik^N}JNK*'
    'U7>(I8YK{5K73n@>nW-yg4K?QkTByO5{#0zB}J2$Qgy5|&^0<E@W8v3O0<?3`xiT%ew-KzxiWy;^H}^vY?w2%U25J9*2LKpm'
    'C$2(Fg8ktFH-^yJKV<a3y<P!OWwdZ-{X)??fUsbyz|E*--{SLr~SBRda>-'
    'jXkOUJIi)Uy^Z`DvU6R41oMQK!ZWenrNfKtcoizxm;|~`a_dE`br9)!LyutMc97+0#O77lnAEploajEOF)`(O{x+^FcDjWQn'
    'UE&vfFeA?YGh<pT40BoDzoy1gc50nah}VMzsqFGAnSzkB@QC@CWO*F)W?lF#gxkf!;>GxA!_n2WFmb+q^$4=n%Jq>Y;^lwfS'
    '5*^w=jbov7;TWq>!0WJ%nej;8|G$KIV;ysaED9s#l0>$ix~Sepee)s`z;D>=+zWG~<O=SEa|EDkO_=fO+4l09f^?|)8gn~C<'
    'Ed2zD!?cj&oXkw-ABWk32U~{!d4{x{zoj^>rg@7S~fGY#;(Nz8IJMR5L$-'
    'V@o^v#UzqNpH#b}566s6;GtjjvRAeiW5DAJ)^hUPFGj{cVD(r|B{g*BihV^PZIwKr(h+Y&NQx@IT6ZE>FD3yOksp>|VqqtU!'
    '_2kL5~{hRWcyz!$6S6kh1w+|kKo^j`sh)4YoXqzm3*1XuHv&t~e7os+`TzoOLg?P4$a_E<ITo<M~|#&zb~wFKZIkt2y{Rv^N'
    'E?r_0}Ll(mxg+ude_$3ug$5PJVsfr4QoW$SwJ^b91aZ}+@zazw2aUx*~Q~iIsWm+qk8$z^!1~{-7$7y48{EX%m`<-'
    'My<l<ESg<pC0S<u4_Xq$TkP)m7Vmt!L-?jI20yZDfH%txs51}-7KqtvCAWB)E1a?^P3Vym&@<X#l8C~usjBm>sdCP-zPJPNx'
    '#YVB6HMQmrS2`cw;p7b2Y39lIH811Uj4?4gP$CEu#JOvo$6}V<%+Q7(z%hx>VO!lnwfU^|3il1^AT+XELI&<Gu&U`bnLJdz$'
    '#B6nxa3ORMVuit94>J(1tpHxrvMe>z3QNb8hklydY&<oRu`t@>{Z!QySS5IXvg4UlXJ`255Km34tDFw8Io>B*JGy;63VSzB9'
    'et$)Aga6~AP->%Ts-@hISR{+TpJtb^%dKAK=<ymrcW^ym-'
    '0?LjIpUT2aP_w#RqIA8bJsIs~ZFJu_}(1CEvd9MjaO#PCQd{*5y~>HZ(Yi&MvFZ;Dj=@wj2wvyUuZqaYZucwSMaxHBKx51Bg'
    'JbNOluBgpUa395Or9D$dn&xR{iwT8SLqqwKbJzqDcuKe?MnzwYtGlE-'
    'nDMysIL(Bm@YP!rKY*}rOphW@B{d9TIV6b?7R%w?Bty|LYFNIbL7$#P$OF0@syM<q+N#rU@Ortz-DU2k}b)h+oZFcpcjWE<N'
    '^BvH=NGm?r&g59D%z<hkspG!19nI(naQT8;_Klj=5bAmu^NEI2kBz$BALpzP`58^k26PWd49*2FT{Bm-eut+Xk<-'
    'eF9?2|@<_}L;;<-i+iy47nj2S*iGid1pSlK+RR$Smdr&gWu1&*0NsY}hdg?y-'
    '@2>_G^8sRiDgk>f7E2XpnWzlBo+qEi_V&%`XyE8W2L$Uxxp;-6-0IgK5^J8@}APZ+=CbT%94YWYO9mB$-d;VPD-gqZ@3$sZ{'
    '`04oJ!m|g3w(U8OdxwQNNrRe!Oo|d(K9g+r2^`A7Lfx363TdUwlg6XbOBz``~G%xe`d#m!BlX9b<Krw=Fl?$Dz!*Ewm)|LMr'
    '_uhHYA&^df*TIMA`N*<Bc~CfJr=k8{_ne9^Tyn^ImS9x6VczpxM4;By8j$`7N-'
    'C0EIa)W&UYasaF_Rpaody(*W~N4l$b<$#{-'
    '%SA2*8knCh>!Ph(QZy7Hx|eTYn>Dzr##jy8dx>C)cNxXZ2_WIkXV`G(|MOyk3c)fnHU}1^{!uvf(}j+L?KMi{12;JN_d5TFg'
    '~680HS-j*r#fQ@EGk4fV`jthyGHJUk}o)v=T9)+R2?-X%bB)+yo3NsoD$k5WTuL@lf-'
    'x(bu;K^Bo)>HeP3Du(m>@$$X&eDt2P*mU5fudTOQcf6n~s5e+Y=FkS_CY4#VUXTBiGlacu!7L-'
    '6b65lRb&jd8Yz0t%e$oy3!+MA}a%@Bt67wal0Xf~HswaBA_zWq6`Z9PFU}|M5a_-5OrozLkbzK1uj2n=(=)Mx^y;#7>q-'
    '8NCL?GQXVp#N%RGsZ{J2*!nrbiiJGpWfGXpCD^HjHd-$IPth-~U)CA&(DHmrm=Uyh6r570|uQ78uO{!(-'
    'Y6J%oPZEVRMskUxWl-W!v%LtM!4;V;4()3ivx^-s3@-mW=-QKuRQclfxiA&cG<|6i@-'
    '>^N;0HshuMQXyY=;kPpdpp#C6_kzzuebcPd!D5pv%$b<)2i~ZX=_RuC>Efh^D`sCM<8rI|GhFbc@A-'
    'p``n26iX?V`rjwtYIA0U`!FPYyKaULJty}Sw6jl5+t@Wy|c>v@o*`L^T#U!EAg1t!6?QTP>Ay>KB9Vrnd;AS&h#75_v>m6zW'
    ';Sq@Ed6iY)r9^bjbOFga?P;^;d+4Dos!m<HGJ)KyoQyI&%Lk`+K)C6hJj@7GEC&@5C)c<s5Y1U$Mpk*P$HeK&PXr!^p{IHD('
    '{_>Y<8&cPG7-'
    '$9&Rv7Z7RsenuV&Y)c0bjq0{)IuS0sa(9n?CzTHh1@9Fsd<CRFs*61^<2o1>kzl_=+OK!a#}t15bI7|MQxf=F$&8GfN@J*ff'
    'V6nVZODU7!j(XhW6`i@a*wime5phAxWRp2Sbybi=LXzW2$}o%PD61g&-'
    '0^hroA^bxD>XF45>ZRO`n7jetfap{Ajsnu~aIeo>Dfq)ONGaXsUEB}8zA)kgBmE2JY$<o!xm~o&5^+m#IV1;6RfgG2#e(IZr'
    'xiO+*>L8zn2wSH_(8)@GrePs=2Yky$<QE?1f+WOymX)^d$Gbd%|D<f2vJ63SSg(YN|L)@&E#`$5r=1XtbcEdw<_RI59^kO8S'
    'u{!)jcvFDG5vR3*oat;Ud=|>UkRlE6yqGKhhBmQ5RAd)$d!|UY7DWDWt6XLrToG7<g_g^uYFWy*r7rE=U^|7EL;ycuEu28xm'
    'l*hcr}#7fH)<Ia{o}+E@f_=VwJc!t)-'
    'vBOxdq2edE`hA*uSY#L!Mi#@A0fWrCxDo|)l^F|ZHI^q(P!0?EWkcYJw9syf?Q#UO}-VFEiG@SHW&4f?-'
    'C^QTnD4v5dFMlu|V*~&evePYm7ZL1|VhOR0mLS972JA9z#!ZqAE`t{u(t8Z352fmnD1*X6Mod-'
    'ClQMEz(SZ=~&%&xlNXI_uxudL8-yPvEGX!W1dUtfV<zW-rF{Cv6m7gE9oR{;azD>PGJtwIokz;je)(;Fvzsw0A$ifogI)HQC'
    '_Ah}o8c9f~By?>Fn@F$>k&b^CB`Le&%YdEXWSAT#J4s(2jRj=Bx10%=+@3OoAx=jX5O&NK+{E)i5#v5vDZgd^vq3m%FwgE%S'
    'v$r)+_e1tB{nk4Xbl;pOWO|1@c^Vc_Cyg+cIYKVkW}9b6G4M`l{ABLm!EJOn>#L@jdZpZCA=l_aZc~f??v=bLxY?u%6_kDl@'
    'cBDk(D4mw6|KO54VpurfbBNY$GyPgOMgHFK7D3(Nseje6E`N?jhZLrg;<PE%*+_0d<VX}^Y9c<=4a@v%pe=;QCagsbv1x|_J'
    'nT51k1PK-'
    '@V+E)l&E<NY5?l4*AoVu#Sp}HYYKP35|E)RN8Uu3XlgZ6hNcplP7h@HuRPxgyZppim_Nj@=1*g@)zQ<&(`Ey%Z|qfH^ymmZV'
    '))r`uF#t@nV^vZ@blQOfeg;uDXG@E1CJ~T00eg?K!SWXb6n7mMyP<2Ld1${(786k1Og30KeUA_(PROl*#l;++C`HubJ|QXVr'
    'L;^koAw>)679GUKdJwQu5!@4dP~59yg`vuxhLSZg9=zR|T~rpo5R!8jz8QP>IOMCVA4K=|{dL{qka7*!~zq|25jA<QojY~6I'
    '{xqlRut&{~x>eOZ<EjyywaN{MCEw;>qxolt69<jabtq<|r{~<;a_PP*oR+x?NK&QMdptZI)H3js+7zQm=2$A!cVNinHyrpxK'
    'V<JFtKsx%AL#_RQSHPZ&Y&u+Yxm5`grR}LAxogHvqvtXi1Po}g^SGh%XC#OQs|kBx08v}+h{IOsFW)a!^6m-@40xm?CM%T3-'
    '4SPKRJh1tY&GAu-'
    '4kf&S_UMDzE}xR<p`tx7H#Y<!ZvfvRZTpUDi6wm@aE5B%GmC~+jS^_SW`RFx7LHnLTo8;RxFaL&=7H(9^&^gto^kQW??TDf='
    '-xU;MGddPppEX{;hfnh@wh_X!qV6>%6|<TB~!({tUQ3_SC4#-'
    'xX{wg>ePO&9LTY+1v{$FCnSu@R2bGHH9r5v^C=qNj?^q8meM>Yn7*N9USh*3BMyf=-Dcu5-'
    '2f*#Y_1uho+XMnR+4>#TUziEymP|IYT7;yu-V+(wVA23RVaOQ)z3s=z;rUX%U#uv}xgE-'
    'K|?jM^E)^kp7nricI(9yk?Y5#<MC;vS)emDiY?!5|zlKtQM9Or5I|z@`m(%@6<s&$U_5U9_dUzxa%2N6pJ*JwzmLzlQx?r+z'
    '|HNdVysZLr${$vx{5sF+swCth0G5_!7ps?l?8$ke)$?pwlq0Yxg|9F{z?9EwOj;=s%%*5{0tSil`?T=w>J4CA^v$Ta`6?U^o'
    'oK1vkaxfO*%nYCERIMv*x0R5949s@8Y1EEe8h7~1+#79S)4{5@}hX(I;J{No-'
    'U5kQv`!*8X}S8R#w)=)jEOisjeB$OV(rAcyv9$bKgnpgE_#l-}IhByyLJeSWwVi}eRdt=FemWmp_;6JT-'
    'v{n(TTk$%s_mIX~i=X%qK)XM{3A90PGtnjd4eS*74<hp^<^poFD+C{aeuF~A(=cQhiMQJ1x^VbbJCM}fq9O5eyl`o@_q?u79'
    '%XAHqU_%DFU)QX&NYy4$rrr!t&yP?H^2tjjr;Uno#0F$p|!@g_b)y=FI!EYgv;3Mf=LlS`}=waAK*cM6D_(D8^+Up?a$bCkP'
    'MGJwI(&kp{b_<WC`QYuS}ut7-6O57r|9^YWD+F^WgYx4_2W}Y$Im?#ZMD8ku|d*-t#`--L-'
    '$g9@wMXEw<RKf2of{0A}u!2shRkzVdvC@F<q``=?Rey}~s{%qCGVuzDg{0T#CJDAjLD#J2$@cc)n;OS}e~VVp?cL>me!bf!3'
    'r8-<l-'
    'xGWsS8)B`TbNcRVuhc+0khewq!Cgcb#b~{+rcoIyL`w+#b2k%V_sWnZxX*By;?uUZ^Gl6>;1LJz3^dBQyQ~ML(+Ap|JetM4T'
    'z|%CpF6aL2#RGoa9}3*)uqP9D#|#(#PsJbfPae1N>d_tqzVRJ+gjgNf(&ihHpdYV0F(0#z+hcOMH63$c@7+)(8gF{r}&1O6?'
    'bk#a&dAPSCAR4d%E$YAqAYOC?@|&Lsy6~NFSN7ME;N?;OEaHjwm<0&J&@+$N>;|NN{hTbes<%qiesrvqN6hlbp)Sq|ZTTDtL'
    '1&rFoAz19r>uo28p(8)A`I*jQD{I-M|)E0e-'
    'uj20?G6YZLXc0QT5NXLiyv$??yKaQxvE;xn=ZOV8E%?9F<slqS5ApJMx5ksho)A}w@MFx1wz9wnQV7(ta=PB*NO1A-'
    'H{Al1ISsz7{HiFHSiU^3_rd00S$`$rxC`e^CsQ^MCAK2;7S-'
    'XG>7#?w>>$TM~eX+QF*D+Q_PDqj<dq&^M&=b<esU6_F!WiT1Z3)B=chx90=EI$IBYnXS>C&|zmVL6u=cZR?h{@WXVaYKVnwj'
    'hnqq^IOcYVci`^^}x^0oH_IAJfrEs*>Z878<ngjSo*=-{P+(peVRQ&7Rq&>-'
    '$oSpyT<uF+TCK9ONXx$O1Mf^>8Ob~b}y?Ev=#1+a}ohttA^Z7@*JvJCoS+k}lFMg#=1vMJ{me`Ekoh|SA3w!eImTPjQq)Dd4'
    'Bddu%pr;N`IvNtC(KrLl58Xa4oF*U#OT&)$0BKcpi{&6|1hFiV=iDBaS0(43Spo)?%m6@uOgmJKYnbPlxMfkr6cniGUb$d`G'
    'r^zKePk=Z`FkvX>t`a};I=p)L+mUKX4N;|R3zrUUzev1W1x@IdM!8SplO?}i1N-'
    'SKhC5E(p%uh@emt;TXqsA_do@})n8Z>uuA5Hff{D!pyTtxl$ZchCq+aWM#sRYVhyva!5Qt?W<VGjFROT%^m5Gq>whA%K+@;E'
    'fZF_vd=GOZPE;prwf;^(@L}(+z>LmwMit-uR#tu-rlgEsr#pDi?2pYfKFGoVGqwG;zvY>pu#JJJLmU&lytYOwBDbFh44*#uC'
    '&<eq<Dto12o+vuf{;vF>&dBv#Ce_j%%r;f0<1H2~NAN!E-688z5J32KI=B`j`|uN%;`rH`D&e5-'
    '@~5MZhyliniSb_%P&jqq9J~<`=^g@5K`$V~kx*yQgpt!7@2zXpoEe#w+Xcoqsy2}lz^a5tIy9kJaKZ18%;hd6eesxm^|s=U#'
    'v>!*P1*{UBl?~}x)Ugh6jPISN>JV|wI!uZYQ5&hyc_tsWaV9&XskNeKKZ$@T*=7WLoeUbjv@^OwdZBo?zRugUf_?L?Q6=jo9'
    '-=LVyZFI5v9aZXneiwZk2s7r)Gc0?LEt%z;Yr$2z`=9ZjC7tR}2mWt&+CaOIr(1$h-xLH=DM3Te1S6nK~@rrrZ4fQg-'
    '>mFO7wacmV|-4%25_yq>PKh}_|%m}K-'
    'PRWegLts5qnd4fcPrwEv7D#?{5h7SNSdqVkpfj%*u;JON1jN6Zf2}sp$%tCW(zT#RE!vP;`#F8TNKV5N8{sew<JD~o53zO4V'
    'd7&j!k;d=g|J?#Km6}+{AA9x5!*(FN_k#6lD;nqo41eWhd}*S1Y3pv_Z;5{eOHBGxJZ^AJ?B&1?v#+lKQ?>PZy1wA(9d60zM'
    '+WkkJNt;zb^vAyv&>Bu{2#;B=#E=>Fp$aEar%P0jn;h#eTNibn*-'
    '*)ppfv0V9a&p!HVz@_XV&MLGA%HgRoed@r)8;yC{kc0c*oW+sZ7yoj8-'
    'q*Os{!kcNmCGV<MP*!YkX6y(+HlbgBeUKyd=$uytpzb*_e$h+5)p;0uLbB<L%*CM9QV9}4xhGVDC{qtC}culf`N_ZxRkAiFx'
    'B#T<p8j2Q%5pZkOWVn{g#{1O!drye(wv&<L688K{R;CN&ImeTLaxRCD>f+4tx4g)rXJ==nrGGc`ft2N#;3t_~5&J3iRPVcqQ'
    'iZl!HG2bcvF!jO0n5qfxLVgyiYiqE99Si0oiv3x{~DiStpC*#7fEhADa8P1w5$AaTd$WrxhhC1DXdYvrnG7Fhfr`kwc#TAv{'
    ')ua04(uAIN>y6>Bjhc6Z4~G{h_7&RL+-%QeBU=cz7$8QI?<%HX}PJtfL|nA2oj{-'
    'Ss(YseYp)v8`DHk1m+zB$tBaZsL6Z)!riv$9~bSK?(nifO~@fGi!I|-L$$NBe{hw83gLT*$xA}lw3~c_ME~hx-'
    'P4vFO)c&CFizrl!}7GOo8dsjnlca(4h2u@I=29yV7FGRS=CQ?HL%o4=wmC7Q4@EKh$7syVP}*k=|<k_1(bCHb~T)qY`Pl0ZS'
    'Z2Seov8KOI$koo1sW2U$c%_bv;rXwWt9&{DC&10UCGgD^#!P#>4N3Pi;Q$uy}_ggp=5f~fgG!3YB)NbKAHqE}a;TO@2|HqU&'
    'z$?MM-)=QDml^IuU3VBs~P2w90>DcQ2ZcqWOB0FE=EqmtWd=h=%qKI^FbPpi|-'
    'qV<OPN$(vSdS1o>FMt7_hUDIbMTHvj%DJ(-X?e(2=a06>dE{ty`BG|HJAjexQveP@P0t+|LCQonuwb2JVU}<93F_z$Q-'
    'p}gyYGt@+f7|I7LT#q<hBA|0qDAlt{=F`M+O;6SeRM8n$Zu8gd_pwxD1Ldc8nA4^;dYbc+7c4xkQZdW7}dc!B_vd3o~d_k-'
    '(Qcb4Z1Lb@THY1L;<yhi8q8o<YFTR@{7`7Vt1thE9=-z?g5yak_6<5z-5uR!a3I*aQaxLkk*6Te82&j!I26wImn-aPA2s!T{'
    'MCNG2K-Z#Dr%+|n1mauDm0Jc<WbR^QY<?59t7`~@$<no~L2#TOkL3oTPo6Q5}c-'
    '3f@GQ;vSb%Krk$rN=&Y(PU&d({koEGPEzun~~kaL4d3{hV@E7MZJGKAnp#>lQ;7KicgYf($TnR&fGjJt-'
    '10_J=37H_miT464~^DzvwfxU+Yr!QSCN)k{^wV4qO3uof<uzqyx`Q+dJN2fCCkB<~@%eiatA1Krq)e7|s*LPx7T=Y#5U+FFz'
    'ai9a^DVCs}&46vejv|I2u;dX%~%8Ff<Ne&GGr2&@#{oAfvjogjgBI!-'
    'VyU;&0_%1W)x4f`5A4$<{lm)Pv$xXEQ!aJR8MNv_VJK<TYZJ%q;Q>A5-&E<)yiJ;Y9zJVUD)kHj*Q-'
    'sqQC*l%;a&*_8#ceAy_shwMy(*Cck?)m^YW~xyr}8}{R;FJLy&<1ppNH+_?5h~f!3Bkz^B2>q!GYB^C31`6*C%25t4Izxxx6'
    'j=h*D?$TJIXSM1Yz$kVHRL-%KKVp*e$MD>+!=TcuUPs|-'
    '@q2wToY#ypNFhtwv^yzvv&$yM}4ggvgirfIj5Aa+D9;BCLWZ$t@dpqVn{X=vPXx`3%tI0j%1$@$uA@w&@Nur%uqf(*H=rhzA'
    '1v8b2056b}q5Sw(ZErg0dVT(Nxap2~Pj<InBbkF%Oqy!obrCzz$jc#JP@s%gA`77QBtpilm-_e$}Oa%fCqVBPEe*i%Nu~h{q'
    'izIQZoFL<UQ~p?+skNO|87GJn3h4;eV1;~Zd+Ez2nR)W=u`mB?6(gV<a=vGG7-'
    'k4n5iE1b3a;=yy+<|xi)9k1G0KHnBz0V5b91LAmlVLeBK<U@*WjA>hUT9{>HCne%o!_OcLU(hxvhglq~XcfK;sGU>Fa}#HhH'
    '$h)ey$3yil%WBSoiI7><zf0RqixcqlYk;#`Dq*Lz42)j_}o5Vq}Mz1t<1iWcewHV)$LV%>G9W*j@H2XC-'
    '<Mv{Chsvj6@1nqiwc>pR4C(#b0)+Fr?b4U(-6h8|$Ox-'
    'd2T+{>;A(C$mu#S0Woh1Du)XwDy7jzpfsnHbAp8K0dN8JE4xZ3(RP3%C<p^j!3Th~L`yrZ&-'
    '`G&z0G1$M#Fu?2V>JRXHVP#2P2-t`-'
    'aXoQKzLSX;Q6>6T>9<tcYIeBM=RI$J8|*AaDK|2NTvw@HkvG}Xa}?U2oo4<|dikxee8o4+{F)<z(Z-'
    '8Xz_<N4lrZ|`w@Gtp8%VwAVi5hY(oyi#iXMR<+sQ7Uj?aAhM5Ahls}v?RA!OtLHd={JB~7>ND1ZdSYXfxZwVwM^f>NZ?M64K'
    'hVgpgc{?jTw1cAwKlbm3x%GX{&QADN@Hi`))32^KSscG<4`A}Bh!ppKnu-MJRiIHpRB3OYzvL>hWS8}b+CiEj4!}6_gTuy5-'
    '|JBrjAZB&FHGlu8q|RA{G~$p*u4<J3qiiG+Qy@IMauifkR0#<-'
    'Ah626nIMJGj((t&OaO1uMc@7ZFqm}17lP~8CJo}%&M@jmR59q1A**rzhXh3uyu`+oSaH!%YE%>hb-'
    '|T)O~Vw*L$6a1u#zMn%6k|S=Mr81pby#RZf)vgh{S|a;WrfRyB0~crKK0HfKfLCozl3o3fw`={taKJdS4vUjzJX}mzQ9a)SA'
    '9KOV**mOJHCy7s;RpNbX=4QW?&wG6ekU6i{qApaH&(Xo0;=+N7XrV_~Ux`jj`;-'
    'kuM2Pdid>Lm3ugHi%vu#aLgM81$dSWw<(CCQ^R4)+-'
    'JZB^cU~r|eX5J!(&~b9q(<Rk2=b4I5W1lS`)}%crkO0v9O*ef96t9z5T!Mn2|!;*oz@P(7E(F&8%^*`{$b3^c{sIxYu}EhHX'
    'tMOBa;HI`s+?9)O#ADV^Fa#a<dySGDzy%;U=_$kH3j0P_Fj7WofjnY%Bh~Nr+9^vEz1V|>E*l(h@=Jl_T8^s2oHTn&#;`}Q='
    '^%98d{BbDNk^kp_x@x*h!EnbC=$8!GNH!mSoK>W%;q`NC>uf&*3@?dFX%@dRh8gJ!>mUS7_J%)WY%&9NA4}C<2$JUgQtAmH6'
    'm?(^SG12<<@#vxHwP~4Eho=>ojAGi-{_-'
    'tESq~mDl<S(w!o;Zpic|lG@PnjQ?39oF9FM(7ch=zbBuReoCkivQ)$0<drHxk*<`R*^6~b&hk8?F@DEF3AaV({%Kf>?X_^V9'
    'o!PS!F+a717FC=6qJU5i68J})?R7guI{0vnXvn~}XC<|QqDB8!qJdh#@lV)OZp3_HHebY7Sk6%_we^OBvI40T$4G!AuG&7N?'
    '%CSI5AHv*1m}}iV+<>5fZN#eY+l|o^&P%K!QQ+?>axbIyc-FC6E(mdM@E)iSHV*dllg=w7km5Ch{_EJNPd<E1)y?M7C}DCD+'
    'dq)dfH@$lDd>&gbxS@@TzjQ_@%=0vY!{uen53c-'
    'QH*fn^E>$A_raebf+`h{N;|F>K3|M{hGDSr>g`<72aPT7(ktKf=6_`N41meji>Dj<?t|Yzb<3yQ>>)uCjdZ!YGQ!S%i6riW;'
    'G{pos|K-5%^1cdVGzH9rvO6T^XE<XPV**>UsEOQEywR_6>IxY>E*!SkqNN$r-7-#~DllKJ;lA8Z!cSF4$a0S!Ljq-oL-MB$S'
    '$eWE{KXnNYaNNvF+rVkz{9cp?L&EJiC23h?$j6Kgb~UvS(GBaXY6#9PG4!IV8y)`1v1=yk~)h&;(D4g+yOtK;oVNWE@Fg&oC'
    '&wQ$>luz5q@^uip#5uNZp?K&!t9%O6iZmty;LB>ck%=2S9+D~WZd>-'
    '02R&IJ>SwaYKFUGEc9F>3M&ToJXf6oA(I&2QY<Y4b@Z9K7?{s}A7VD8qY0aT$PD*W6bw;79~h=0lA;r>YSpG#(&7mXj8hos?'
    '<K%@GgOfdK!SC;o!1$)D!IuR_SjwE;WRhStNYbjUPq<nCD;Z$^K#Z8@=9`wVJGdtR3bMHO%9XdE}y2eNeFK~ZBrp2;)`@|S;'
    '07McZ84I<;Ge$ekD$3X+Gl!mP&*w2Op!gUr{5d-Ag=0v(vKO93j0W-'
    'ChSm+bKv12Ls$=We8JRbpq^POu>{l#%J&$+Gc+F&%p(6l6KY<XUlUjkh7#SXHslHP#e}>B^3oltJr^h~!=OYsTut(@64G1Rz'
    '_&z!Eoc&aFz<=jUjDA<=z+ll@v=<LcG1d}t1jRvL9v9qXaBA~=Uk&D(x9>ElS|Tqam3DByb1rX+Or*&C{X8vl#I^46CH3ShX'
    '!x7S!=O?Iq6#y1<vIaAeu0D2oo41}+=b56>L|4>WZ)Eub~CWl$ycmRe+NdBcu;8t^_<r2&y2cv3=ug>aez_RQZ@%Bh*)|Zjj'
    'V;Z>N+<yx!*`dqE(9F1H*Qqbs4%%5*cC{Socs(Nr$oZOT7eV_M;7Ih5O5c&k7a>@Agg3wCXeSShe;u!##u~O{*Hcc9mHCYN*'
    'yJI0<W@bcA@NNtMjN2LVu4&tg=-9yg@9$2v2WO7mmA->V7afh5Roz<;l2bzK@-MfH5*-z~m$uA8B8ZBYrAj-'
    'V+^v0efyh7>Wfl-v%vtcQv~!_-'
    'H&Ps)BH4+miCPc%nl5Uo@+(2*ng&!6N<f7pmdN561PB*;2?m7@(fL4R+5&=$t~+1KT88(v4538!o;1sxdb_whPFglRP61==t'
    '6hT;r*ffVQAe@}2T2L~8Kf$AjgwJ1h`hA9<iIdzyti)iZqXTM(UIx7f{oXA_y$m3g6KxDI*qNsUS2uS%PDCaNZimZ!zXet-w'
    'P6b{{eAD@3Q^LmHUAqi{sd_w2c=-'
    '(JS0o~pi_P!G9>O%=*u(hjWl0n7OtdtxJXxo<7sW)V?fTG8pOW=5tcA>(mr_CS&%=3f0t9};LfNDY3AoH>#CPFx20D68-'
    '8@|CbqBrXL!e%XrUi&PedF1Sg__|MXf~s{?cx6#fICQfAQt!GF?Xt7T9!~ANeB3P-FE-W?)9=Ym-SptDzlMD8{HfYaNoru+I'
    '{{o`B4eq+r4=~@=X*EzatN2uaZYbP5uSfX4b*G{+`g<?gGDOQI{L!Ii;>dI{90p!?|n*JP8d>CBOT%>wxZuJL3jXZbN#xWT#'
    'uV5zRBBNip%*n$!v%eg)`QdnVnN+`|8?l!Nd{;a(t6Is$$wj*@soQ_RMf;f@bu)Hq{!(7)&_8IA-GI@x9YC;E;}Q0UWdTXQp'
    'TgJi;+x%`CWl23Gk!toS@nf9Jkjq>AsTqDe1;B)_lR%9O%<k`#uF<k+&@NRtPd&TtYY>=s5;XfT4u4u~tWmPUEK&=liSia!4'
    'I%3y(y*kb<P962jaAf_#3;$t)Tcj0OXP&4&KSzTs$~Ef~VV|<S9?mC%GEeHZH6XEjJRoUu11>PgD%BttS{^C(L<eub!CNX}9'
    'Y+)NNoYYVZhKno0$Xf@ygeG_D7>!w3AZSah3B%KGB-EdI1Hx=%N=Vwnxg8!1+XP!fqxl{XJ7*ef0JIg=ySDV*d${I_U4(zv}'
    '8kLB#;u-#y5yl1WT#8jj~eCmkD|JRB>*F<rkk-U=|YAv+0m&@fx@AV7Xgn2hy+KJnOX{^a-PPM)T$uS=>@1j-'
    'f>)eCX~55BZ_+JI`DoQPOzqLxnu^H)%WX)iD9i+lS4iM7S4CQ=(*>F@PWQ$6%3Ell((?Whx-jcw^V7zV@f;B*w{kc<!+Bh;*'
    'A4RlS6m#jVdmUTvE2T87P}dU);^Cteth*qIMs6Dv__c-+(!eBo;lk(;-'
    '(8*`5G?<u#hCeda^7AGahHT16{)%a|S<6Oud`V58RaHn!l!PMsg<q^B5Z42KF<jSEYYEy`KDR7omuD;--'
    'eYF6SQJEES&X(%3G2G4(4;#C5XqfB-^W<kZN(i-'
    '_;wHrF!X9rt{e$x}uNwQSy7x+u)lh2t^qvHJJQz$An%<!D(8r)#RHqXIM++*Z)bEU}?P&q>O}QBsQ<VYimT|xHtH1{u4>hcm'
    'qCi3exliXpLB|CG{a>n$_?Q3Glw{~avf9=?Y;Fr=IBCTb#zRUv*r|A%7R_{ELvf@2gYq+I(l5?|ONTbi{8|@bD=isB0LMB7O'
    '@6eYtLcTOz`E2M^j2&Hr#&Wp3{m$ycv06dX2fgxUn4u&sK%X#C!XSDqU*+J_b9Qy`8;C{-'
    'IJ@H*1@wx?~ov*1vu129m7Y;sFQ!ZFPwh@2{|n&9ODykyy}T@%&qxx%MsS1y)LdWY+I;i9ip4u1xtwKMTXbTFJToK(ZkSQ(-'
    'DcNZj{f$#_##$)BOZ;B-'
    'kbX2^Z!ElK+_FFaSVqQG&SO@)vHT737k`A_21vh@??;q|}M#6s8P2U(c;!6os8=@x&KrK33FKt`(?}B6O~|<+S=8MZm?Ya0|'
    '#-0)Ds9stFX>tHeEqkbAk?{&^k8cO=rN!xw2V1$QD2pgQhYy_8<<RgP&A&E+vRD7T7FaE*HjqgkZL?n-'
    'u;=|WT2RwwbZ74+_mcsemVAm#sIdcW_o?gsW*zW37AA+z#&h^2nW7GDB2W2z&STXzJ#F$Oh@*+cDk+rYO6=iV~8fEtIXV~5$'
    'FDny=$#W}6?XInJ<CL}Spk4tb!b1c7+m75g;{({0R=xoO?vvglF4JfH3JixE}I31$AG>FxM4<YTYn>nY8`!0GdD`oYG)b#he'
    'V2=cB*DJ8U=l*ll_irKT<nb6HjSY(sldE)nTj0W8DI=lpQnaEN@CQD@Vf>Y|$wlV+(y4RQU9R}cFxge~dw>kMI#Dz5m@=_l-'
    'F&e!?qXZ|!-D_w%7T((Qw3qLmz-SAq9~&aqvkAQPEf6*MEfJLjulp=H`}JhH)Ns3yq`@qGcVl|wJO#<sEyu>?7^ViP`Lktb~'
    'LiUwVAyiuUM4Fz<@;6>EaH7vW@8JwKQFWgh%v#S*iI;R(-UF6JILvy-BJJm`tI?D}NHlTylI(MhXZc$FK$TRKFglO`W38&xY'
    'n9Xax8DKRYSVa0X+L?Y$@ZqSdKE){o*CEZmEFi8E?GL2nb>^kW6gy?wToR~QYPZp?g(M?$WF(A3I=jN!0ZCE=p{gGk4E1#~{'
    'F6VPtt(C_(k9Gp=|EqIS)GrO4G`hp-NoPwfyoMFIT7kbjpXHV^mR8CZCI2W4SD>viDoP6#$8^m2QkXvk3G}b<SC!y}j0*Er{'
    'bYWY62nfRp0IHdX^ztbFe7wOKg*G3{=bACdp+7_s#uhYi3LM?hPpl2BGv#8>W)da{|3~(%l5kvWfp`e6`{azU+pWXC8Dnr;_'
    'p%WFHFH==7b1oJTs|E>z-'
    '=X@Df0B5q=`(b@{Lv85nU!E)|9UQjoc+n_PjY&)~q4zzuuSfSw<@gf*z~vA@RD+acq%exF57h0~!y)^a)|e8X;hs0yk?+0d9'
    '{Pb#Y2iE*cp&f>KZ7-HCCg9V$MAOm}gX-BeTy2gANAt^&?!>XyBfY2Sid?|n&BU}zx;J&Ux!6#Unuc9;H}rt!Uh_sSw#?Tbp'
    't#Kv}@QXXud(0}F)KNet`L~enq6=1l5;ULZiG_<WACMgyz;>>Tn@t8$kbqq0o%iOLcltJfW$gXng)Ml`Y8uA?XD|v^+=IyBg'
    'lbgfYIZ*-'
    'zux_iqX$xe_gt1bnYpgIP+pQQLqq#37{xe+x?)AnnQfV^jM?4o9UJ6pkN#BC<S~8E?eV(@c)y1&2EhJDrNLhT=dMA}XS&98*'
    '-jn-'
    '*cTdHsORV$kqOxn3cstLM5)%@tzJ|G=e{WMrsM_m;5m>5l!c3vdL4g6A9M^^*i;UsqN~R4Kv41Dux{Z@r2J(h`_Y_ywd(#Nw'
    '+&|wn{la~)em_ocf-'
    'o;+o5It0$AZ~&tJ;^s(3M1^!Kas&#z>jbqCRPm<0<pYcig1mT)hicT)9pjwJn{CtjXaM#@=AO$8mxafJ+;xJ6)LDX1b{M6sC'
    '<{&~1&^nFX@DsnY?SZzrZ8E%8ykG>X;I-'
    'L}_acB&TWGHqb<2tnB$GGa}_MN)_E_94>jhVho6*IDj;%)p<m%r6;P5;<6p&9jHB{1JQkoyTQnAFxdv>z>d)K<tYi$RJ3N$<'
    'h5O577}^6AzB=+1mW;sfyk-JR8rW&jYp?x&Km?HSzVMR?hbdke+fV2yvfY$0>Y(o|c$Mu%a-'
    'mBkuGBo1lJXTN>Pp6O~2K6r5XcihHk|F$#v6wcqw>2zmOMpl7Cn6mE+ASUbfK-lGBvIkj*_wew%@Vh*RAYVlxGmp_Nn@P?Gn'
    'xRctSfkN9eQ_ZX3uVHxRz)*?-'
    'C&w6n^^tj4WT#Jh?wO`8+#COEBU>95tlJW?7Y~u&3FK{em0G1Z^5~eS7^(OG70j#^oOf0%$T2TsG8TVDpJS|E_^oO<0`#<)|'
    'C(P=mbaC|b%vxBi;Ark>KJE$);GY|%PidwzQ^MA<0Q309Lxq@ZsFg7!KRd(v#Mkjd72wif*XA73g>J$XxM6$A*F@6qIFsatK'
    'EMKMAuCx-=U@@U<rDhb97OvdIqfh2X(kzi%x1>J;Wk*>!dW^hL?73KQr_Z((o(y)6VtWc-$F6;xp*3Bk?Od=^vMNQ-'
    '6{9bcI8uPpuTY&h$9Me6$AXDyneAwTZJfj&cJ)6$l8w+EiwY=~LZqc-'
    '_FTZPFmZ!K2a71WIaKG%-s!p)m3WHIQ0XO0MrbKy$+Eh-fqhW9PzPyb!z>GjMPL&dR5U`m=^xfDrU1Z__^vZb`O~4{_)W_o0'
    'm+k~SCwX9XllA=>VjE~B%1!;W`krl2V_ad*ApJJ!;R=C!9FQ~Gn%y17c0H9ZO!Hoz6ak6g6gz`{w|9AQ1-'
    '83Ov9+|#rF%GF$KTS_%z?RUx?m9E7ojO1~duVY~oUokm}6t+Urz+hN!9f}bCG#(8u6ruN%g#F(QeXW9>&{Sb*e{o)+UQc^)H'
    'J`WxlDWl1$PFuw8?y+WX4lm<@B8ni^VH#RvZfz+VDkLs^$4dx0eFG=`8rxwjyt=O9^S-'
    'jB?>x{bbC?2dyk)T<;0Xlgb4>6S;aj&Z9!V2H#lUlpP+f?<GUSRi|dyzXtXhrN9o(?4jbgZifm97TY})|yDJ9>rT=<%I`|XX'
    'AvZD$%AxjCVhSvI-'
    '~qXe$lWtpF7qbG!~9oCka5EBLwT{oecb(8P;jyV5<?NyBoDF?{JsC!&kcZ5p6+^HAk89nri$>>5XK5B8hi^)vzA)ZSQak1IT'
    'avy4Zh55ka8`r{{lGX+MRssEkSAEYg5Tn$^M&S`jNR5Brfgn8&vk5+j!gCPn_y<$)m-j;UFj-'
    'v;>ynq(MAhpEe}l$tZIJvcw*3EpCj#bS~Zf9D~foRNhL!%WvGBK3as0g#*(0#a90MOFA-'
    '+JJzq3>gpd34`c<9C)cFbgzeP`2K;WO+ZdLlma7913}A%|m(IbV;gTjNKDq3M2k@{och>1Y%9+L+jCd>xdBto3csDaXr+0$U'
    ';DeM*iD$6wO_bw4T&*U5^3)lQHyzA-U(QVeo%*a{$1P7)ZXy}G?S?{`_LcBo;rPM6RF!es`Gi4sRz(hSp4$-'
    'yy`4=SbX&trk;JZVoWLAqK9HY|UR`wY1(4N1(QXvh?tKA|9Nr%$0C>*}Fj>fsl2OB$C0CN6gNqro8;F2BhLvsysE+!iL&JF;'
    '52o#=&%}@3-'
    'LwKzywC+NkqG$hFS<*o)6rv;dUK`UcBnD71)bZV(vyaB++rKOj2}zmeO192s6I2sc4On7L_jb9z~B){VkIYGs=5k!@GI-'
    '1OFtE+e4ChB40I)4hV{BcOZW8?ETW_jHtE1Gh`%jNSj1g$l%Ypnd;G6QR38&weVfQNfaIitoK6p|Zq0P9Z35XPqoVIoB}j&G'
    'd<T}bg$aBRr;s|G7;*Gz6T5YEhfQtjKT~7pay(#row7c>j`ql*Y7V52qG5zOx{_%V&q=?hdCGo1{i;+~H1$wBXnBR_9CT__j'
    'YD5DLTQ)Sx9r3ejL1kvUs5QQKqo~r+lsV(OUeB1|5{D!Q=~4gmnEBSpXxk39}ohJN~)jTS=w{2lssb`y7*;J^`1nf-'
    'd|}qw%7{;mO0!}32rM*!UqM_>-+CKyseYC5ZT%u5^|99GO>Y?TCmYJY1H=k<VDvOTPcCz-'
    'Z0Zj?u684V<vd411Q^ZEj8;aD_eFrx;?87<==3`Z2#N7?>i}4pJFyX0dM8{9fIx`=c>Oqzph0>OxL5(9lJ+&&!KyIW)^Xtf`'
    'UHoqKFm<dIx@%3N_vo+;&BF|9?D7%(@xgQ_G+bd_+8!nEW!o^J3&7yxVGeo5Rk5jA3b!{m43}ps7@@fMQ=|Mi#30-'
    '6H4Ln!7O{LDmh?Nv12U*ahW$V_HW~d=YtXxFx)g$@dC7NpusvA<<D&BqQb?!eD8}?gro&e;UNvJmEwqJmqwe+=~IodNBfKQZ'
    'qtSm}KBEdnB2Plin8CO>Vrs{q=1;)>(u8xndqXZWQi;sztmS6N*f!7g<ufAW>jKyaEv`rVSac7XZHh+zA-oxSjVOvO)XRXSa'
    '%X{`HQDj<#Km_9f@x68usI+UKehB3nT~c(hR7P3_VB3_!f(l0+=&&?Lmpyi^+L-QRE_&_YSdbeCn?!@?n{gOXSPUM*2zgI-B'
    'BWm5(bmZVHfSKl8)iLsYt`;5gSqjFRU3vd)+ypJNL9Fzh#hM{&=hr|DdQnJT*IZhZJrr%uOj!*n6p75`ihZTQJurg9k%OhjV'
    '&5739&|+myS(Obd!BK!m=9XGJ?^>>2KB$m@kz|XmdeeY~YOWNU6jyc~UH70lC(j)H05{my2LHwxL1pg>BPnpBg=XsaazGSVn'
    '|E*R95F)PK*VH9f+}0mms~+vYp&j#6FuZ8h*a;(Bc^_c+4{11Hr8Tm*KG6wbiVaws(uokEcp*hnlUwh+!b3e<!Mzpw&{`70-'
    'kSY*VBUC^l-NYfoej*me^gq-E%u=b~l+$Q6&k_ot-SBK(2}`zcFX;Xqazw_5a&q`zq-Qjhdyz(Hj~J`H7o$VEb(<=J#zV>3@'
    '5PF8<b-`Lqdg%_8bezM-'
    'p^(+_gIrR|DfrVDtFP7VSs70~mP_|~CO$tr8ufT7ebxa|W+G|&3=Kqm&y%y1wcS=+ztZpN2NC0XYyeUc5aani^_WHSwO358!'
    '(4!`m9-'
    '=r4KTsrwGlAqJPRTP}Q+SOCgm9kZycvlBMq5w3Ac2U^ChMEk>31=ld#S<RJE2LO4K8s_$>>b7_1i0K1Z9${o$DK0XTak&8t^'
    'b}jFSuCGP1ZchM&xDGVE)A<1>cT#85IwJb*=mK;F+U|%C4*2xo3jcGU~LN2mj^OS2SRm+=`xfIhzV%#_wU7a~HQm*1_6RK17'
    '=IdcWoU&UlTj;rhjL#^qMzJ#fw&p`KUrf?HI`O5(M5!MMj}Lae@$v;XcfRhDpGREW{ZqiKfC*|lX1K4?Q6l&HgXf7D#N6vO>'
    'aDvl6=54)rjw}vTv6kr$Tt|wOW*_7r~ens3~7%i@se>8Pi=l)W%*M$QvZqb&65sg8Cq(64{@qxH?vp~&v1x6s(oRwO6YG=b`'
    '_E<56IM`5j=4Gq9na)A<e<gvt5!F<4ZKUvA9D4&_)yDm-'
    'f`N>XJ?<6SezZ4}@ngHu!eeM<D>j%S+F;(>9+CVEjD~Hoq3siTLevm<-'
    'y|`DcRyR!Rw;LLiJ<R#BpXyPk^b2%KKxEDTne(y_4Va=AU{7oK#Nx6q)vfUNWXt-Gl8H&q;(8V#XrEvuljc){W(xM3-'
    '9@RELbmQDAug2a{#>`;R&ahP_!M5!iKcVm@BvhQ@Z){<#p@hm1I?m(i*<k6KBqRgjaJ9B#P$g`Q;FUbFd31x`A;un|pBy_fO'
    'I+1Yu07do9?)f3RHorYj<0Zf{uHC~dxqoGYP7=F^!cUp10EAku8@Q(2xr<j6e>^1!3~0c+CDGuzoHlkQm|L$lwqf(?I4AMR+'
    'P+cd3sRj(Xq)<f@~+BAV!Rge$!-'
    '<m>9fm#cF;2UfdEIKAxRrEg}MMnfu<6xmmj<YY;i`d#jB56>NSdvo6Au>Abf^Ldrs=O9rpBZ$9y{kE}aANALn%gDtP|ko6jz'
    '}v|_9LOF>I$@qBs!<K%8FF^T<g<aAw8CL>iVo!8-'
    '`YuPNWb=9_Av#h~fo7Pg`Vb$QLUBoq(#(S1lGS0U&&O#4hCh=pg!>%@WF~-'
    'sTv&*))W3KF<)KxtwX!rdN$&#7b9GT*5us3{dv&jd1eKsh!xwND*Iq2A39~Yn^**Q6{niFDsg1W#I9$+Ltpyzyy(X$<?)y-'
    'qShFnBhAw6dy{;!7}@O;(iC#!{b0E-'
    'NpFlSTSsNw7LX;5uKO#!zHWW%|TsA5nJvfPm2dL0oE1xo<rm9Ps>Yj89lIdTHv?4EGt?4hQd}jn|7k`^}HBkvjVs?fi>ate$'
    'Kl0V9=>AfLu^}jh6wX@uNkcK<G#^W<DbC*z3Q=)bf(8F~-'
    'h+vBOY;Bl5tIzTn1cohxg&^yJHdm5?sEF9xuiQ2+YbeOalGx3$O+Zu+@*nCj%ykOgw;MyftQw}1w3X%)m_boDwhi<igINfLr'
    '$5IY2*KqEIR?S+-ti;H_W{*>4S&LES$jz`4cPjtr$?&7DTbI1;hJl1T*&Ui3es22Xz)PA?}3=Idc?V=ohFF-'
    '<AK}LSxH&w9Z&+Z|NN-c51(8o)6)o%XP7GssWBRasZR?Ms&O{`bw=dj&{ZN0P9EDG`t(jM9LQdR<c%n%x-'
    'IG?KQm4uSk0I^xsM@l8(GJH_HG^f8>tIom6Q~4PAq#}g1EczLpedy;!a10P>dRUKk-_w~`F_FR7R4BQ4cn5%Jakvijj1zQP@'
    'EqsdZ)bf-;XhqH8zScKS|{RXjZATyZbxL#_;P&&pj6Z>L%4s=jN@==zS4!$d?wP`|KSRq5?r5yc_i-'
    '$n@Spt!ev6YqJk=GVwDk-'
    '$rYSP?Y@vKXLr)!$B1b#3S)5`75jYpc}i;+93B_KtA$x!+l`w!sIYx3Ny!1b%r9Z%iNB+8zv@3z^>3E8^oSbK-'
    'XIy0O3gaau<>tC3W2_(Gq%`$IgAr=Wq^FcU=FVh>`Us*-Zo(BncNQM(>Lh@iyE-xT#nparezDViu$b<4c0}q3^mT(;!t=f)u'
    'P;%z5uHNBf|r`n|;7YTC;YFJk})O&LMU%*nncoKHRGC6FnU}^}#ClbC5O1BZFNr3_!MYUNLw-'
    'j9C}jUo_NzZe@FXsMADtaj;O7-)^~4ZhSYAu@X4aCYE+<0xuP7LzmkXwVRO{)-'
    'nPeFPkObDr4RdK5qPZJSa!fXT<noh6}Q|>OISO5N8kG5bg8NPw`5d`*FM@K;gn#=YPIbl46h0v4c@NI%#O+tNd@{W2ortL#V'
    'WBKjuH|!O1h>-yAF1e<rUOTBYeO*<!`7eyl3_&OdTDiWyY-Io-jp!_unGCMXLotMW>n0=o`Q-'
    '=q3yiWhf<(XkY&=^=C5Hth#Hv8N1K66u!ecVV178aZ%D%u-'
    'zR4ApwMBaASF_8>Bu;&nJX+h9J9TUh?GDtTelhm~=Q_b{~C>qi+|th~*DrQ6pAotPrrq5Jx+sm!UC9+?^fG$FDL!tnVsP`;8'
    '>-8{OVD-'
    '63_v)OKWcixBMUUh^LzmDhY?d|Y8k^04h6^q)r@NQkZj>X597?xq09<P#;VU_|4yzvG*wzrKz5X1eutD44S4Md%);)|<Z;pP'
    '5p)Ir;uF@QTcUUi*?!X4rv@DRx@Wcg9gC*n?zC`RG=)G<XYBkmMNN<`Gk7qPl-'
    'd2<IOwSbp9xk9%((XK9JYuvzGTy|UC^W(^=Oz9C|k6LP*k5@ROMS=7qDh==)(*pd)<P@D%w^s-'
    'AVO8)!NJ%}3%csrS<A2^RXZo`}(`@kXcbxW$+gjbW^Z>CZEprDje2E@-'
    'n#1^eTVe;_oDMP_PxF$jAdhO!2`rseh(BNXPBD<aGZ)5&o)7UsBeCb;;nYc!$=F(d9*3h6D|)=MgULlEOl(|(g;qsY+0Z!uf'
    ')l2bIUcm~CV^Y(8)8^NHHtb9t|`spm-*fL(O!y-'
    'iOY_Y94fjA@xEmIG!#Q&KAg6oMKjkUJ|FUGWSiDSi$4#Slw&~o5itFs?52v)GV^r*dx<b7p#W*v^-'
    '&?wbD%n?X`jK4ob5p`tH@46o3jp61qz~Wb*SeM%tEk1w?G^Gqj+Q_<(<Zp0cJ<jU*|mpq9!Q%o#1&`Z_1)cU%Lx>^AlgyKu0'
    '{YH3IS@lCFE)Pn>3IfIOdaJ1Ic732P<h9ZOxt%X#B-'
    'h6`ivwv{5J7em2+PrGT*zwJF=2X5f>c&JyHIY?)DAPEF0^W~p)MS|R7fLeDfg2W#(=IB(5)mFWf4V$1fhy!IL74^c!!%w!Ec'
    'ozP>M4pxlot0PY>}tQNoP~}(Q{-%)isqbl!8hF`!lwHN+N=)Gs9}-'
    '3$V~VqULxUl+05H^ksi)cRsBHvv<w>aX!o<p%3v@8l6rI=LhvK3`*D%jCF=m4Y$#+6j=ceqCUkp%(J9oK(^f2uaT)Z}mZ3cV'
    'K)9RI=dy?ftTEx}|K}?ldCzEi<IC<LIHFH;{I4SJm}2;LL?0}Mq<N7xqQf?|<N-'
    '<wYksz;HmFH1HZT+$VpplD6WeoWk+r5%m+VA9qj`H{Gl8JmE*em|co5(wApigX2pyLR#YqdE00FnH1K`0CgcU1KvBYQl0ssI'
    '200dcD'
)


def intermediate_orientation(predictor):
    n=predictor.d
    original=[[int(x) for x in row] for row in predictor.start]
    product=[row[:] for row in original]
    denominator_bits=0
    for A,B in zip(predictor.a,predictor.b):
        entries=[float(v).as_integer_ratio() for v in np.r_[A.ravel(),B.ravel()]]
        bits=max(y.bit_length()-1 for _,y in entries)
        whole=[x << (bits-(y.bit_length()-1)) for x,y in entries]
        rows=[whole[n*i:n*(i+1)] for i in range(n)]
        forcing=whole[n*n:]
        product=[[sum(row[k]*product[k][j] for k in range(n)) +
                  ((forcing[i] << denominator_bits) if j==predictor.fixed[0] else 0)
                  for j in range(n)] for i,row in enumerate(rows)]
        denominator_bits += bits
    bordered=[[a-(b << denominator_bits) for a,b in zip(row,initial)]
              for row,initial in zip(product,original)]
    determinant=sum(periodic_signed_perm(order)*math.prod(bordered[i][j] for i,j in enumerate(order))
                    for order in permutations(range(n)))
    if determinant==0:
        raise ArithmeticError("singular exact reference shooting orientation")
    return 1 if determinant>0 else -1


def verify_additional_fold(label, seed_text, jobs, curvature_sign, current_claim, period_claim):
    seed_bytes=lzma.decompress(base64.b85decode(seed_text))
    count=len(jobs)
    header_length=count*4*8
    parameters=np.frombuffer(seed_bytes[:header_length],dtype="<f8").reshape(count,2,1,2)
    byte_planes=np.frombuffer(seed_bytes[header_length:],dtype=np.uint8).reshape(8,-1)
    values=byte_planes.T.copy().view("<i8").reshape(count,2,4,640)
    for _ in range(3):
        values=np.cumsum(values,axis=-1,dtype=np.int64)
    input_data=np.empty((count,2,640,6))
    input_data[:,:,:,:4]=np.ldexp(values.transpose(0,1,3,2).astype(np.float64),-46)
    input_data[:,:,:,4:]=parameters
    input_data[:,0,0,0]=.053458
    if not np.all(np.isfinite(input_data)):
        raise ArithmeticError("nonfinite intermediate-fold seed")
    grid=np.arange(0,20+1/32,1/32)
    steps=np.diff(grid)
    if sum(map(Fraction.from_float,steps))!=20:
        raise ArithmeticError("shooting steps did not cover the intermediate period")
    scale=16
    results=[]
    for (lo,hi,rad,curv),(data,tangent) in zip(jobs,input_data):
        if data[0,0]!=.053458 or tangent[0,0]!=0:
            raise ArithmeticError("intermediate voltage phase was not fixed")
        result=intermediate_check(Fraction(lo),Fraction(hi),data,tangent,steps,rad,16,scale,
                                  convex=curv,curvature_sign=curvature_sign)
        results.append((result,data,tangent))
    pieces=results[:-2]
    left,right=results[-2:]
    for earlier,later in zip(pieces,pieces[1:]):
        a,b=earlier[0]["period_interval"]
        c,d=later[0]["period_interval"]
        a,b,c,d=map(Fraction,(a,b,c,d))
        if not a<c<b<d:
            raise ArithmeticError("the intermediate period tubes do not overlap")
        intermediate_overlap(later,earlier,(b+c)/2)
    lo=Fraction(left[0]["period_interval"][0])
    hi=Fraction(right[0]["period_interval"][1])
    intermediate_overlap(pieces[0],left,lo)
    intermediate_overlap(pieces[-1],right,hi)
    if (lo,hi)!=tuple(map(Fraction,period_claim)):
        raise ArithmeticError(f"{label} period bracket does not match the claim")
    slopes_left,slopes_right=left[0]["current_slope"],right[0]["current_slope"]
    bounds=[piece[0]["curvature"] for piece in pieces]
    if curvature_sign>0:
        if not slopes_left[1]<0<slopes_right[0] or min(x[0] for x in bounds)<=0:
            raise ArithmeticError("could not verify a strictly convex current minimum")
        rise=Fraction(max(x[1] for x in bounds))*(hi-lo)**2/2
        lower=Fraction(left[0]["left_current"][0])-rise
        upper=Fraction(min(left[0]["left_current"][1],right[0]["right_current"][1]))
    else:
        if not slopes_right[1]<0<slopes_left[0] or max(x[1] for x in bounds)>=0:
            raise ArithmeticError("could not verify a strictly concave current maximum")
        rise=Fraction(-min(x[0] for x in bounds))*(hi-lo)**2/2
        lower=Fraction(max(left[0]["left_current"][0],right[0]["right_current"][0]))
        upper=Fraction(left[0]["left_current"][1])+rise
    claim_lo,claim_hi=map(Fraction,current_claim)
    if not claim_lo <= lower <= upper <= claim_hi:
        raise ArithmeticError(f"computed {label} fold missed its claimed enclosure")
    print(json.dumps({f"{label}_fold_current":current_claim,
                      f"{label}_fold_least_period":period_claim,
                      "two_unstable_branches": True}),flush=True)


def verify_intermediate():
    verify_additional_fold("intermediate",INTERMEDIATE_SEEDS,INTERMEDIATE_JOBS,1,
                           ["7.84234711629","7.84234712125"],["16.71355","16.71405"])


def verify_upper_switchback():
    verify_additional_fold("upper_switchback",UPPER_SEEDS,UPPER_JOBS,-1,
                           ["7.91778549324","7.91778550006"],["20.7070","20.7076"])


def intermediate_predict(data,tangent,period):
    normalized=exact_period_interval(period/20,period/20)
    return Interval(data)+Interval(tangent)*20*(normalized-Interval(data[0,5]))


def intermediate_overlap(following,prior,period):
    bb,b,bt=following
    aa,a,at=prior
    diff=intermediate_predict(b,bt,period)-intermediate_predict(a,at,period)
    gap=max(np.max(diff[:,:4].magnitude()),float((diff[0,4]/16).magnitude()))
    if up(gap+aa["orbit_displacement"])>=bb["inclusion_radius"]:
        raise ArithmeticError("the validated root did not lie in both intermediate-fold tubes")



if __name__ == "__main__":
    import sys

    verify_intermediate()
    verify_upper_switchback()
    if "--additional-only" not in sys.argv:
        certify_global_equilibrium()
        certify()
