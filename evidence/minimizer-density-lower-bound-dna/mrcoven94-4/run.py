"""Two levels of minimum masks for optimal forward sampling."""

if not __debug__:
    raise SystemExit(1)

import base64
import json
import lzma
from fractions import Fraction
from math import comb


def minimum_mask(word):
    low = min(word)
    x = 0
    for letter in word:
        x = 2 * x + (letter == low)
    return x


def alternating_windows(n):
    a = ((1 << (n - 1)) - 1) // 3
    return a, 2 * a + 1


def f(window):
    """Return a zero-based offset. DNA input is a string over A,C,G,T."""
    n = len(window) + 1
    w, primary, secondary = SCHEMES[n]
    x = minimum_mask(window)
    if x not in alternating_windows(n):
        return primary[x]
    # Keep the letters strictly above the minimum, in their original order.
    others = window[::2] if x & 1 == 0 else window[1::2]
    start = (1 << (n // 2 - 1)) if len(others) == n // 2 else 0
    return secondary[start + minimum_mask(others)]


def necklace_count(q, n, w):
    primitive = {}
    bound = 0
    for p in range(1, n + 1):
        if n % p == 0:
            primitive[p] = q**p - sum(primitive[d] for d in primitive if p % d == 0)
            classes, remainder = divmod(primitive[p], p)
            assert remainder == 0
            bound += classes * ((p + w - 1) // w)
    return bound


def census(n, w, primary, secondary):
    # Count masks by the number of unmarked positions, separately at each level.
    h = n // 2
    size = 1 << (n - 1)
    mid = 1 << (h - 1)
    assert len(primary) == size and len(secondary) == 3 * mid
    assert max(primary) < w and max(secondary) < w
    a, b = alternating_windows(n)
    unknown = (0, a, b)
    seen = [0] * n
    paid = [0] * n
    for x in range(1, 2 * size):
        u, v = x >> 1, x & (size - 1)
        if u in unknown:
            if v in unknown:
                assert (u, v) in ((a, b), (b, a))
                continue
            # Any prefix offset works when the suffix is at the right edge.
            assert primary[v] == w - 1
            charge = 1
        elif v in unknown:
            assert primary[u] == 0
            charge = 1
        else:
            jump = 1 + primary[v] - primary[u]
            assert jump >= 0
            charge = int(jump > 0)
        r = n - x.bit_count()
        seen[r] += 1
        paid[r] += charge
    assert seen == [comb(n, r) - 2 * (r == h) for r in range(n)]

    # A full alternating context has h letters larger than its minimum.
    # For each secondary mask, handle both possible starting parities.
    seen2 = [0] * h
    paid2 = [0] * h
    for x in range(1, 2 * mid):
        left = secondary[mid + x]
        short = x & (mid - 1)
        # First parity starts with a larger letter and loses it.
        # Second parity starts with a minimum and gains a larger letter.
        # Reindex the latter by rotating the larger-letter list left.
        rotated = 2 * short + (x >> (h - 1))
        right = secondary[mid + rotated]
        if short == 0:
            assert left == 0 and right == w - 1
            charges = 2
        else:
            y = secondary[short]
            assert left <= 1 + y and y <= 1 + right
            charges = int(left <= y) + int(y <= right)
        r = h - x.bit_count()
        seen2[r] += 2
        paid2[r] += charges
    assert seen2 == [2 * comb(h, r) for r in range(h)]
    return seen, paid, seen2, paid2


def check_interiors():
    """Independent DNA enumeration using the 14 shared letters."""
    from itertools import product

    alphabet = "ACGT"
    covered = charged = 0
    for i, letter in enumerate(alphabet):
        higher = alphabet[i + 1:]
        for bits in range(1, 1 << 14):
            free = 14 - bits.bit_count()
            weight = len(higher)**free
            if weight == 0:
                continue
            pattern = format(bits, "014b")
            # An alternating 15-letter mask requires an alternating interior.
            if pattern in ("01" * 7, "10" * 7):
                fillings = product(higher, repeat=free)
                weight = 1
            else:
                fillings = [(higher[:1],) * free]
            for filling in fillings:
                values = iter(filling)
                interior = "".join(letter if bit == "1" else next(values)
                                   for bit in pattern)
                before = [f(a + interior) for a in alphabet]
                after = [f(interior + a) for a in alphabet]
                assert max(before) <= 1 + min(after)
                charged += weight * sum(x <= y for x in before for y in after)
                covered += 16 * weight
    assert covered == 4**16
    return charged


def direct_checks(n, w):
    from itertools import product

    # Test the public selector, including changes of the visible minimum.
    # Also check every binary context directly.
    assert n == 16 and w == 5
    charged = 0
    for word in product("AC", repeat=n):
        jump = 1 + f(word[1:]) - f(word[:-1])
        assert 0 <= jump <= w
        charged += jump > 0
    assert charged == necklace_count(2, n, w)

    # Direct DNA census on the entire exceptional part, including both phases.
    h = n // 2
    direct = 0
    count = 0
    for i, lower in enumerate("ACG"):
        for larger in product("ACGT"[i + 1:], repeat=h):
            one = "".join(lower + x for x in larger)
            for word in (one, one[1:] + lower):
                jump = 1 + f(word[1:]) - f(word[:-1])
                assert 0 <= jump <= w
                direct += jump > 0
                count += 1
    assert count == 2 * sum(b**h for b in range(1, 4))
    return direct


def comparator(primary):
    # Use only the positions of the least letter, including on alternating
    # windows. Count every nonempty full mask with its DNA multiplicity.
    a, b = alternating_windows(16)
    base = bytearray(primary)
    base[a], base[b] = 1, 0
    assert base[1] == 4 and base[1 << 14] == 0
    covered = charged = 0
    for mask in range(1, 1 << 16):
        u = mask >> 1
        v = mask & 32767
        # Zero index is a placeholder. Either adjacent singleton forces
        # a positive jump independently of that missing window's choice.
        jump = 1 + base[v] - base[u]
        assert 0 <= jump <= 5
        multiplicity = sum(t**(16 - mask.bit_count()) for t in range(4))
        covered += multiplicity
        if jump:
            charged += multiplicity
    assert covered == 4**16
    return charged


def verify(n, w, primary, secondary):
    seen, paid, seen2, paid2 = census(n, w, primary, secondary)
    # Every nonconstant mask weight group has exactly one charge per four
    # contexts. The two constant groups account for q and C(q,2) choices.
    assert (paid[0], seen[0], paid2[0], seen2[0]) == (1, 1, 1, 2)
    assert all(4 * p == t for p, t in zip(paid[1:], seen[1:], strict=True))
    assert all(4 * p == t for p, t in zip(paid2[1:], seen2[1:], strict=True))

    # Check the counting identities at n+1 distinct alphabet sizes as well.
    for q in range(1, n + 2):
        mult = [sum(b**r for b in range(q)) for r in range(n)]
        mult2 = [sum((q - 1 - b) * b**r for b in range(q - 1))
                 for r in range(n // 2)]

        def total(first, second):
            return (sum(a * b for a, b in zip(first, mult, strict=True))
                    + sum(a * b for a, b in zip(second, mult2, strict=True)))

        assert total(seen, seen2) == q**n
        charges = total(paid, paid2)
        assert charges == necklace_count(q, n, w)
        assert 4 * charges == q**n + q**2 + 2*q
        if q == 4:
            assert direct_checks(n, w) == sum(paid2[i] * mult2[i] for i in range(n // 2))
            assert charges == check_interiors()
            baseline = comparator(primary)
            assert baseline == total(paid, [t // 2 for t in seen2])
            assert baseline - charges == sum(b**8 - b for b in range(4)) // 2 == 3406
            print("Minimum-mask-only optimum", baseline, "charges")
            dna = Fraction(charges, q**n)
            print("w", w, "k", n - w, "charged", charges, "of", q**n, "density", dna)
    return str(dna)


def decode(data):
    return lzma.decompress(base64.b64decode(data, validate=True))


SCHEMES = {
    16: (5, decode(
        b"/Td6WFoAAATm1rRGAgAhARYAAAB0L+Wj4H//B+FdAAABNJdNj2hL9naAiLvUvGQYnZLb2d7CJC7/MyS8xeC6Kw4MUqzd7DzT"
        b"vrOjvsjH0alqkIQ0VEtdlQQW4s2C9cqtpndufqrTpX7KtlKGJ5JitQbnDp834ORS5zgVmeChuJSFNTGtfxjPucNWyGwFncej"
        b"qASsF5434DRO3a2ZHkp96GYx4AhA9Rc0i4TkjlReCyXWI7I/kvgBImNpzTzW8NautPwP32+yyFvyGi3LFot/1QLpop+GYsgQ"
        b"hesWqGBa8L9Qi7nptXnGM+IOUaMsxYbs9aiadEakb1Km6sY0ftge0XgL+S2KYgZFIwJ6c1uazVSrBYNIzRYMaSe06AGmkNgX"
        b"f377flvT+9R02P+4cBIoxSA9vLnhLlrsYJLmWcfCOyuODpqfuNmgrXIhhBdS15Dj/gWr0LiihB97T0ZRHYFzAC6E7yqS8JJM"
        b"tSxuHr6/ltuqy5rIaJ4+SxsISkmSPf+s0nZWm/D3agvWWhrzWifMIgYg+YQfs2L2cDT1Qc5mZHfDzyeR9qpkIcM8Zs0arxKJ"
        b"eyNrNfKOKaGOfz6IXQhi8KvVjIw7hYCWO6OfrIxRxAYEa+4SNKQrbNvtsKvQP3OUW8Y3PgTZh4sqoBQYFcbN3SJnSHuOmviz"
        b"iHgNXRF62TIGz/YWxojwU9wcpYJPJ3p88mvEiBHuMtL8GFsQU10/UqhmUrZQy4r0NlLvXh06heUPaY2XEu41NY3wM5scNcPc"
        b"3WMaB4XvIuCLl2dzxToMUCIf43k8lWI6arN1We14/Li6KYvN3nc5k8f8a4TzgwC95ZHVwSv3EdMQsFL0nlY5gu312Pj1ALmh"
        b"yHvFN9u5AC9UMOUwnWRogKGRMnzYPZHU2y7wt5U0P09FwvibEy09BW5EZXYwZ3Yf/eW5QHTUiv/No97NoQHRXS5MgDoej55V"
        b"Yw8QaQacrqGstIzanObYbetdTc5naBnW2LXsry4jgWiWxZk2v3yEb9LD0QI6A/zMdAORKmy2378s5T6iA2lJy2+KBy8jugDT"
        b"t8LjLGxIB7oRXV6Ta6xY9g8obVm6UVx9xmUYvJmZfultvfpuqJp7lLl/pFFi3NhZgpg8ctmMAVsyAWN3AtivyX9QdCZ3UWNU"
        b"vHe6fByqCiBBEgJ8SRzMncmYl/eOyZM36aVHGHeRMI++uShN11AFF1mSSrghUuTQeWix0MyKBnmbI2McwksVAdWUAJo5D/fB"
        b"fH0mfbTc93eghwKfaweBeBlrjZKHhIu73uO6yTSYcBEwW7w1EPl6fokdpJMZhHCmBIGmnLu9DxG4u+Cgc629dmHfKrW86Z+t"
        b"c0q1V0C8MFZPiTNjo4QOsdnCOml2rTagr+lctBi6amfl1Vj9NU/2+V/g/8idqxspErnE93+wzZcE+oxw+Q9TDZsnqDM2W27a"
        b"FhLuEYBelkbOdExYgWLSys+FwIjxq+ko/M1f8+AqPBNQSjgV3Pr3uLGni4JyykTYmxRsNPqHvu/31acDs/83K19xLdiLLHtB"
        b"S4eUlbiFxI6JtFHAvuHIpSL0ql7v/cggqUfreV8nYDtDvU66SO/qmakh5GhJTzTYG1Z1KenaPzLqke0Um/j9b8sQWAC2dRqy"
        b"mtYTCMtKMUoe4fxABwJHqoaooaClEvH4O7UZqIB8JqUaXxaD925T0U2/5guSZO3p8KGyRT8m/5RspNdfnMZWM7kb7GBwK/RC"
        b"CQ1BiNGUKPqUutyafTFdz3O7yVvKj4UZoKSqAyud/zTrQN7it0+ovM4JKpuOYHa6XWYEqR7QU1ty0Et/Nb8bNy3JVVV8hNt4"
        b"OvjPDjnflFt9e7/uMBWNeKr94Ap5z1up1Xj2sKQd+2GMvv9msD/FLIv80CGeDD3E0rA4PGXwMbgyvcajNHQABwgtSgT1jnw9"
        b"Khz69+CrhLnTUZn0njFSjDZUsf2uRZSvj07wmekc8CV63faapFK2GtdQZrr8AvB2Iy+ttObLyQZVvtRmuPmXzCZC9/rv3Jbz"
        b"dpZnZibdbtcDFuMRKI3FliuvZwiUqrQt7kf2R/S0Cb0yIvrPAibRBL6qOCAWKcsT3nCLSSj7mN+hUzvWXtByzsPQhZlNvOh7"
        b"+UCxwbKo4vU5/hMFFDyYhKyZhO2+Zemeu1wWIH6KYmvXpDEQKzIP1fA0obPV8lNMou+Bqj4XHzBbu0JXO4+rzWoT9blU1x8E"
        b"s907pbS38O15oTNQ1QvjnPDA8yO0I9vvKYj6Fq8aDI5/1wLoMyiB7O4eaq0Cwuu1rrTHbcXu/TD6NcszmZqTyES5diUnUu8b"
        b"+1hNsJkYCOFd84QGUfTMuyUv9I7oQBibKGI7KlB1czaILpAaKjKZ9ldh/VojDWQ5+l9j6vc78+5iqA1Q7vK6Y1gt8Tau2IDN"
        b"bz0lkgU9Uyxy9fE1ydbmpngXrt7FLVVmdBvLKrvGZGBfgS5sFZj0KaUrJMu3drxGTuInuci6SeanP6emIksTeZQ89cH6K0p1"
        b"pSiemu+4Ih5TJmHpi8RWmsA2JvOAL+ArZXkao3CgSb3pocwL3tGAvZj+7kPkhG96XnQXRNjLKV/T5p5ufxE91RIO7Fse3i24"
        b"hGhTm56UPMPI5wJmHhxFj8eAiayvx/ZzplTsG3fP0ZnzX3LW1dRFyMy9OLciBztEiKXcVQ02scy5dy3ggWWHjAi2wkZM7ge5"
        b"PHu/+c6q6HmFKZ1oznV9SRtNGXQtqQuHQyVpLsc12AAAAAAAc+TNruozk1YAAf0PgIACAPKGU9axxGf7AgAAAAAEWVo="
    ), decode(
        b"/Td6WFoAAATm1rRGAgAhARYAAAB0L+Wj4AF/AHhdAAIA1R2nNJ3HHEy+O68bSEfzBVkAbRcm0Bq9ZgW77TkRl/WF724yVxCW"
        b"HYnCGDQpkaH9DrA8N3XT7/t0+jB6hjxB/rOJVhxLwN6L2akpb0615zlqDWn5DoqEcgpq1hYua9R6HbqcpzyNDQyHfnGcNDjC"
        b"XAbK/0fcAAA3Bgsc/S7/agABlAGAAwAAWqHdl7HEZ/sCAAAAAARZWg=="
    )),
}


if __name__ == "__main__":
    results = {n: verify(n, *data) for n, data in SCHEMES.items()}
    value = results[16]
    print(json.dumps({"interval": [value, value]}))
