"""Trusted checker for minimizer-density-lower-bound-dna (tools/biology_verify.py): re-derives the exact density of a
(w,k)-forward scheme over {A,C,G,T} from its full lookup table.

object.json: {"w": w, "k": k, "f": "0120..."}
  "f" has 4^(w+k-1) digits, each in 0..w-1: digit number r is f(window), where the window's letters, read with
  A=0, C=1, G=2, T=3 and the first letter most significant, spell r in base 4. Every context S of length w+k
  (u = its first w+k-1 letters, v = its last w+k-1) must satisfy f(u) <= f(v) + 1 (forward); S is charged when
  f(u) != f(v) + 1. The density is (#charged) / 4^(w+k), an exact rational.
Cell: "(w,k)"; value: the density. Only k = 1 mod w and w >= 2, with w+k <= 10 here (the table must fit object.json);
larger cells: a maintainer.
"""
from fractions import Fraction

OBJECT = '{"w": w, "k": k, "f": "4^(w+k-1) digits 0..w-1, windows in base-4 order A<C<G<T"}'
SIDE = "exact"   # the derived density is the scheme's exact value
MAX_WK = 10


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def derive(o):
    if not isinstance(o, dict) or set(o) != {"w", "k", "f"}:
        raise Refused("expected exactly the keys w, k, f")
    w, k = o["w"], o["k"]
    for name, v in (("w", w), ("k", k)):
        if not isinstance(v, int) or isinstance(v, bool) or v < 1:
            raise Refused(f'"{name}" must be a positive integer')
    if w < 2 or k % w != 1 % w:
        raise Refused(f"need w >= 2, k = 1 mod w and w + k <= {MAX_WK} (larger cells: a maintainer)")
    if w + k > MAX_WK:
        raise Beyond(f"need w + k <= {MAX_WK}: larger cells are not decided here (a maintainer decides)")
    f = o["f"]
    L = 4 ** (w + k - 1)
    if not isinstance(f, str) or len(f) != L:
        raise Refused(f'"f" must be a string of exactly 4^{w + k - 1} = {L} digits')
    if set(f) - set("0123456789"[:w]):
        raise Refused(f'every digit of "f" is in 0..{w - 1}')
    t = f.encode()                  # byte values 48 + f(window)
    charged = 0
    for u in range(L):
        fu = t[u]
        base = (u * 4) % L          # v = the last w+k-1 letters of S = u followed by one letter
        for a in range(4):
            fv = t[base + a]
            if fu > fv + 1:
                raise Refused(f"not forward: f(u) = {fu - 48} > f(v) + 1 = {fv - 47} at windows u = {u}, v = {base + a} (base-4 indices)")
            if fu != fv + 1:
                charged += 1
    return f"({w},{k})", Fraction(charged, 4 ** (w + k))
