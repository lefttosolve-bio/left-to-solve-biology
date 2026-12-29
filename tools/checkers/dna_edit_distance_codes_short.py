"""Trusted checker for dna-edit-distance-codes-short (tools/biology_verify.py): re-derives the size of a DNA code with
minimum Levenshtein distance d, and its cell, from the codewords alone.

object.json: {"n": n, "d": d, "words": ["ACGTAC", ...]}
  every word has length n over A, C, G, T; no duplicates; every pair at Levenshtein (unit-cost insertion, deletion,
  substitution) distance >= d, computed by dynamic programming.
Cell: "E(n,d)"; value: the number of words.
"""

OBJECT = '{"n": n, "d": d, "words": [codewords over ACGT]}'
MAX_N, MAX_WORDS = 10, 2000


SIDE = "lower"   # the object shows the quantity is at least its value


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def lev(a, b, cap):
    """Levenshtein distance, stopping early once every entry of a row reaches cap."""
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        if min(cur) >= cap:
            return cap
        prev = cur
    return prev[-1]


def derive(o):
    if not isinstance(o, dict) or set(o) != {"n", "d", "words"}:
        raise Refused("expected exactly the keys n, d, words")
    n, d = o["n"], o["d"]
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise Refused(f'"n" must be an integer from 1 to {MAX_N}')
    if n > MAX_N:
        raise Beyond(f'"n" must be an integer from 1 to {MAX_N}' + " (not decided here: a maintainer decides)")
    if not isinstance(d, int) or isinstance(d, bool) or not 1 <= d <= n:
        raise Refused(f'"d" must be an integer from 1 to {n}')
    words = o["words"]
    if not isinstance(words, list) or not words:
        raise Refused(f'"words" must be a list of 1 to {MAX_WORDS} codewords')
    if len(words) > MAX_WORDS:
        raise Beyond(f'"words" must be a list of 1 to {MAX_WORDS} codewords' + " (not decided here: a maintainer decides)")
    for x in words:
        if not isinstance(x, str) or len(x) != n or set(x) - set("ACGT"):
            raise Refused(f"every word is {n} letters over A, C, G, T: {str(x)[:40]!r} is not")
    if len(set(words)) != len(words):
        raise Refused("duplicate codewords")
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            if lev(words[i], words[j], d) < d:
                raise Refused(f"{words[i]} and {words[j]} are at edit distance {lev(words[i], words[j], n + 1)} < {d}")
    return f"E({n},{d})", len(words)
