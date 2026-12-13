"""Pure-Python outward-rounded IEEE-754 interval arithmetic."""

import math


def _dn(x: float) -> float:
    return math.nextafter(x, -math.inf)


def _up(x: float) -> float:
    return math.nextafter(x, math.inf)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: float, hi: float | None = None):
        if hi is None:
            hi = lo
        self.lo = float(lo)
        self.hi = float(hi)

    @staticmethod
    def hull(a: "Iv", b: "Iv") -> "Iv":
        return Iv(min(a.lo, b.lo), max(a.hi, b.hi))

    def mid(self) -> float:
        return 0.5 * (self.lo + self.hi)

    def rad(self) -> float:
        return _up(0.5 * _up(self.hi - self.lo))

    def subset_int(self, other: "Iv") -> bool:
        return other.lo < self.lo and self.hi < other.hi

    def __add__(self, other) -> "Iv":
        if not isinstance(other, Iv):
            other = Iv(other)
        return Iv(_dn(self.lo + other.lo), _up(self.hi + other.hi))

    def __radd__(self, other) -> "Iv":
        return self.__add__(other)

    def __sub__(self, other) -> "Iv":
        if not isinstance(other, Iv):
            other = Iv(other)
        return Iv(_dn(self.lo - other.hi), _up(self.hi - other.lo))

    def __rsub__(self, other) -> "Iv":
        if not isinstance(other, Iv):
            other = Iv(other)
        return other.__sub__(self)

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __mul__(self, other) -> "Iv":
        if not isinstance(other, Iv):
            other = Iv(other)
        p = (self.lo * other.lo, self.lo * other.hi, self.hi * other.lo, self.hi * other.hi)
        return Iv(_dn(min(p)), _up(max(p)))

    def __rmul__(self, other) -> "Iv":
        return self.__mul__(other)

    def __truediv__(self, other) -> "Iv":
        if not isinstance(other, Iv):
            other = Iv(other)
        if other.lo <= 0.0 <= other.hi:
            raise ZeroDivisionError("Interval division by zero")
        inv = Iv(_dn(1.0 / other.hi), _up(1.0 / other.lo))
        return self * inv

    def __rtruediv__(self, other) -> "Iv":
        return Iv(other).__truediv__(self)

    def __pow__(self, n: int) -> "Iv":
        if n == 0:
            return Iv(1.0)
        if n == 1:
            return self
        if n % 2 == 0:
            if self.lo >= 0:
                return Iv(_dn(self.lo ** n), _up(self.hi ** n))
            if self.hi <= 0:
                return Iv(_dn(self.hi ** n), _up(self.lo ** n))
            m = max(-self.lo, self.hi)
            return Iv(0.0, _up(m ** n))
        return Iv(_dn(self.lo ** n), _up(self.hi ** n))

    def exp(self) -> "Iv":
        # 2 ulps outward rounding for transcendental exp
        lo = _dn(_dn(math.exp(self.lo)))
        hi = _up(_up(math.exp(self.hi)))
        return Iv(max(0.0, lo), hi)

    def __repr__(self) -> str:
        return f"[{self.lo:.16g}, {self.hi:.16g}]"
