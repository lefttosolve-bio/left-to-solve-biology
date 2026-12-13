"""Exact tests of the CTLN construction, including rational stability certificates."""

from fractions import Fraction as F
from math import ceil, comb
import json


def graph(d, m):
    """One row per class. A row records how many arcs from each class are absent."""
    assert d >= 4 and d % 2 == 0 and m >= 1
    sizes, rows = [1], [{}]

    def add(size, sources):
        sizes.append(size)
        rows.append(sources)
        return len(rows) - 1

    base, top = [], []
    for j in range(d - 1):
        anchor = add(1, {0: 1} | {base[k]: 4 for k in range(j - 1)})
        base.append(add(4, {anchor: 1}))
        omitted = {anchor: 1}
        if j >= 2 and j % 2 == 0:
            omitted.update({base[j - 2]: 1, base[j - 1]: 1})
        top.append(add(4, omitted))
    rows[0] = {i: 4 for i in top}
    add(m, {0: 1})
    assert sum(sizes) == 9 * d - 8 + m
    assert rows[0] and all(
        i != j and 1 <= c <= sizes[j] and j != len(rows) - 1
        for i, row in enumerate(rows) for j, c in row.items()
    )
    return sizes, rows


def recurrence(d, z):
    e = [1, 1]
    for j in range(2, d + 1):
        e.append(e[j - 1] + 4 * z * z * e[j - 2])
    q = e[d] - z * e[d - 1]
    u = (z * z - z + 1) / q
    v = [(u + z - 1) / z]
    for j in range(d - 1):
        base = u * e[j]
        top = base
        if j >= 2 and j % 2 == 0:
            top -= z * u * (e[j - 2] + e[j - 1])
        v.extend([1 - 4 * z * u * sum(e[k] for k in range(j - 1)), base, top])
    return q, v + [F(1)]


def hurwitz(co):
    """Each Bareiss pivot is the next leading principal determinant."""
    n = len(co) - 1
    a = [[co[k] if 0 <= (k := 2*j + 1 - i) <= n else 0
          for j in range(n)] for i in range(n)]
    last = 1
    for i in range(n):
        pivot = a[i][i]
        assert pivot > 0
        for k in range(i + 1, n):
            for j in range(i + 1, n):
                a[k][j], r = divmod(pivot * a[k][j] - a[i][j] * a[k][i], last)
                assert r == 0
        last = pivot


def char_coefficients(sizes, rows, s, t):
    """Descending coefficients of det(XI+B) by the trace identities."""
    n = len(rows)
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    co, traces = [1], [None]
    for k in range(1, n + 1):
        shared = [s * sum(c * u for c, u in zip(col, sizes)) for col in zip(*power)]
        new = []
        for row in rows:
            out = shared[:]
            for h, count in row.items():
                out = [a + t * count * b for a, b in zip(out, power[h])]
            new.append(out)
        power = new
        traces.append(sum(power[i][i] for i in range(n)))
        v, r = divmod(sum((-1)**(j - 1) * co[k - j] * traces[j]
                          for j in range(1, k + 1)), k)
        assert not r
        co.append(v)
    return co


def verify(d, m, s, t):
    assert t > 2 and s * (t - 2) > 1
    sizes, rows = graph(d, m)
    n = len(rows)
    _, v = recurrence(d, F(t))
    scale = F(s + 1) / (1 + s * sum(a * b for a, b in zip(sizes, v)) + t * v[0])
    activity = [scale * y for y in v]
    assert min(activity) > 0
    total = s * sum(c * y for c, y in zip(sizes, activity))
    for y, row in zip(activity, rows):
        assert y + total + t * sum(c * activity[j] for j, c in row.items()) == s + 1

    co = char_coefficients(sizes, rows, s, t)
    # Cross-check the resolvent against the independent matrix calculation.
    for z in (F(1, 10), F(3, 2), F(t), F(-2)):
        q, v = recurrence(d, z)
        assert all(y + z * (sum(c * v[j] for j, c in row.items()) - v[0]) == 1
                   for y, row in zip(v, rows))
        mass = sum(a * b for a, b in zip(sizes, v))
        assert sum(c * (z / t)**j for j, c in enumerate(co)) == q * (
            1 + z * (v[0] + F(s, t) * mass)
        )

    # Each trailing zero removes a stable factor (X+1) after translation.
    while not co[-1]:
        co.pop()
    r = len(co) - 1
    assert r == d + 1
    shifted = [sum(co[i] * comb(r - i, j - i) for i in range(j + 1))
               for j in range(r + 1)]
    hurwitz(shifted)
    print(f"s={s} t={t} d={d} m={m} n={sum(sizes)} positive, {r} Hurwitz minors")


def sufficient(t):
    d = 2 * ceil(2 * t)
    h = 9 * d - 8
    bound = 16 * d * t * 10 * 2**d * (t*t + t + 1)
    return d, ceil((h + t * (t - 2)) * bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for case in [(6, 200, 3, 3), (8, 1500, 1, 4), (10, 5000, 2, 5),
                 (12, 20000, 2, 6)]:
        verify(*case)
    for t in (3, 5, 8, 12):
        verify(*sufficient(t), 3, t)
    print(json.dumps({"interval": ["1", "1"]}))
