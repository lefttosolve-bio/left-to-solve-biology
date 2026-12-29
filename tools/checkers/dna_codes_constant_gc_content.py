"""Trusted checker for dna-codes-constant-gc-content (tools/biology_verify.py): re-derives the size of a constant-GC
DNA code and its table cell from the codewords alone.

object.json: {"table": "GC" | "GCRC", "n": n, "d": d, "w": w, "words": ["ACGT...", ...]}
  every word has length n over A, C, G, T with exactly w letters in {C, G}; no duplicates; pairwise Hamming distance
  >= d; for "GCRC" also d_H(x, revcomp(y)) >= d for all x, y, x = y included.
Cell: "GC(n,d,w)" or "GCRC(n,d,w)"; value: the number of words.
"""

OBJECT = '{"table": "GC" or "GCRC", "n": n, "d": d, "w": w, "words": [codewords over ACGT]}'
MAX_N, MAX_WORDS = 16, 4096
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
BITS = {"A": 0, "C": 1, "G": 2, "T": 3}


SIDE = "lower"   # the object shows the quantity is at least its value


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def small_int(o, k, lo, hi):
    v = o.get(k)
    if not isinstance(v, int) or isinstance(v, bool) or not lo <= v <= hi:
        raise Refused(f'"{k}" must be an integer from {lo} to {hi}')
    return v


def pack(word):
    """Two bit planes, so that the Hamming distance is popcount(x0 ^ y0 | x1 ^ y1)."""
    lo = hi = 0
    for i, ch in enumerate(word):
        b = BITS[ch]
        lo |= (b & 1) << i
        hi |= (b >> 1) << i
    return lo, hi


def dist(a, b):
    return bin((a[0] ^ b[0]) | (a[1] ^ b[1])).count("1")


def derive(o):
    if not isinstance(o, dict) or set(o) != {"table", "n", "d", "w", "words"}:
        raise Refused("expected exactly the keys table, n, d, w, words")
    table = o["table"]
    if table not in ("GC", "GCRC"):
        raise Refused('"table" must be "GC" or "GCRC"')
    n = o.get("n")
    if isinstance(n, int) and not isinstance(n, bool) and n > MAX_N:
        raise Beyond(f"n = {n}: this checker takes word lengths up to {MAX_N} (longer: not decided here, a maintainer decides)")
    n = small_int(o, "n", 1, MAX_N)
    d = small_int(o, "d", 1, n)
    w = small_int(o, "w", 0, n)
    words = o["words"]
    if not isinstance(words, list) or not words:
        raise Refused(f'"words" must be a list of 1 to {MAX_WORDS} codewords')
    if len(words) > MAX_WORDS:
        raise Beyond(f'"words" must be a list of 1 to {MAX_WORDS} codewords' + " (not decided here: a maintainer decides)")
    for x in words:
        if not isinstance(x, str) or len(x) != n or set(x) - set("ACGT"):
            raise Refused(f"every word is {n} letters over A, C, G, T: {str(x)[:40]!r} is not")
        if sum(ch in "CG" for ch in x) != w:
            raise Refused(f"{x} does not have exactly {w} letters C or G")
    if len(set(words)) != len(words):
        raise Refused("duplicate codewords")
    packed = [pack(x) for x in words]
    for i in range(len(packed)):
        a = packed[i]
        for j in range(i + 1, len(packed)):
            if dist(a, packed[j]) < d:
                raise Refused(f"{words[i]} and {words[j]} are at Hamming distance {dist(a, packed[j])} < {d}")
    if table == "GCRC":
        rc = [pack("".join(COMP[ch] for ch in reversed(x))) for x in words]
        for i, a in enumerate(packed):
            for j, b in enumerate(rc):
                if dist(a, b) < d:
                    raise Refused(f"{words[i]} and the reverse complement of {words[j]} are at distance {dist(a, b)} < {d}")
    return f"{table}({n},{d},{w})", len(words)
