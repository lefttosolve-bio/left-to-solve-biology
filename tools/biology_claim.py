#!/usr/bin/env python3
"""Compare a program's output with its claim (biology contributions, evidence/<id>/<login>-<n>/claim.json).

    python3 -I tools/biology_claim.py claim.json output.txt [problems/<id>.json]

The last non-empty line of output.txt must be JSON. Two kinds of claim:

1. certified   {"interval": ["lo", "hi"]}
   The output must be {"interval": ["lo", "hi"]} (or ["lo", "hi"]) and lie inside the claimed interval. Every endpoint
   is a JSON string, "p/q" or a decimal such as "0.3183" or "1e-3", parsed exactly with fractions.Fraction and compared
   in exact rational arithmetic. JSON numbers are refused, so no floating-point value is trusted anywhere.
   Prints "certified: ...".
2. reproducible {"result": <value>, "tolerance": "<relative tolerance>"}
   Numbers must agree within the relative tolerance (a decimal string, at most 0.1; default "1e-9"), everything else
   exactly; lists and objects element by element. Prints "reproduced". This shows that the run is reproducible, not
   that its result is correct.

Target (certified only, when the problem file is given; the problem file must come from the base branch, never from the
pull request). Containment alone shows only that the run agrees with its own claim: a program printing ["1/2", "1/2"]
with the claim ["0", "1"] passes it. So the claimed enclosure is also compared with the problem's machine-readable
"target" (problems/<id>.json, written by a maintainer):
    {"known": ["lo" | null, "hi" | null],        rigorous bounds already published (optional)
     "estimate": ["a", "b"],                     where well-established numerics put the value (optional, generous)
     "beat": {"lower": "a", "upper": "b"},       the claim establishes the target if lo > a, or hi < b
     "inside": ["a", "b"]}                       ... or if a < lo and hi < b (an isolating enclosure)
A problem with several records (one per table cell, sequence, n...) has {"cells": {"<cell>": <target as above>, ...}}
instead, and its claims say which record they are for: {"interval": [...], "cell": "<cell>"}. A claim without a cell
is refused with the exact line to add; a claim for a cell the problem does not list needs a maintainer (exit 3).
The claimed [lo, hi] must meet the known bounds (else it contradicts a published rigorous result), must meet the
estimate range (a claim that excludes it is for a maintainer), and must establish at least one of beat/inside. These are
necessary conditions only: a program that hardcodes a plausible interval still passes, so run.py is read by a person. A problem
without a "target" cannot be checked by machine: the claim then gets exit status 3 (needs a maintainer), never 0.

Exit status 0 when the claim holds (and establishes the target), 1 when it does not, 3 when the run agrees with the
claim but the problem has no machine-readable target (a maintainer decides). Ported from the site's tools/physics_claim.py (lefttosolve2/open-math-agents), unchanged in substance.
"""
import json
import math
import re
import sys
from fractions import Fraction

EXACT = re.compile(r"[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?(/\d+)?")


class Refused(Exception):
    pass


def exact(x, where):
    if not isinstance(x, str):
        raise Refused(f"{where} endpoint {json.dumps(x)} is not a string; give exact endpoints as \"p/q\" or decimal strings (floats are not trusted)")
    s = x.strip()
    if not EXACT.fullmatch(s) or len(s) > 400:
        raise Refused(f"{where} endpoint {json.dumps(x)[:60]} is not an exact rational (\"p/q\" or a decimal)")
    if "/" in s and re.search(r"[.eE]", s.split("/")[0]):
        raise Refused(f"{where} endpoint {json.dumps(x)} mixes a decimal and a fraction")
    try:
        exp = re.search(r"[eE]([+-]?\d+)", s)
        if exp and abs(int(exp.group(1))) > 1000:
            raise Refused(f"{where} endpoint {json.dumps(x)} has an exponent beyond ±1000")
        return Fraction(s)
    except (ValueError, ZeroDivisionError):
        raise Refused(f"{where} endpoint {json.dumps(x)} is not an exact rational")


def interval(v, where):
    if isinstance(v, dict):
        v = v.get("interval")
    if not (isinstance(v, list) and len(v) == 2):
        raise Refused(f"{where} must be an interval [lo, hi]")
    lo, hi = exact(v[0], where), exact(v[1], where)
    if lo > hi:
        raise Refused(f"{where} interval has lo > hi")
    return lo, hi


def tolerance(claim):
    t = claim.get("tolerance", "1e-9")
    if not isinstance(t, str):
        raise Refused("tolerance must be a decimal string such as \"1e-9\"")
    f = exact(t, "tolerance")
    if not (0 < f <= Fraction(1, 10)):
        raise Refused("tolerance must be positive and at most 0.1")
    return float(f)


def same(a, b, tol):
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        try:
            if not (math.isfinite(a) and math.isfinite(b)):
                return False
            return math.isclose(a, b, rel_tol=tol, abs_tol=tol * 1e-3)
        except OverflowError:  # an integer beyond the float range: only an exactly equal one matches
            return a == b
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k], tol) for k in a)
    return a == b


def no_constant(c):
    raise Refused(f"{c} in the output (NaN and Infinity are not numbers here)")


def compare(claim, output_text):
    """(ok, message). claim: the parsed claim.json; output_text: the program's standard output."""
    try:
        if not isinstance(claim, dict) or not (("interval" in claim) ^ ("result" in claim)):
            raise Refused('the claim must be {"interval": [lo, hi]} or {"result": ..., "tolerance": "..."}')
        lines = [l for l in output_text.splitlines() if l.strip()]
        if not lines:
            return False, "no output"
        try:
            got = json.loads(lines[-1], parse_constant=no_constant)
        except Refused:
            raise
        except Exception:
            return False, "the last line of output is not JSON"
        if "interval" in claim:
            if set(claim) - {"interval", "cell"}:
                raise Refused("a certified claim has only the keys \"interval\" and \"cell\"")
            cell_of(claim)
            clo, chi = interval(claim["interval"], "claimed")
            glo, ghi = interval(got, "output")
            show = lambda a, b: f"[{a}, {b}]"
            if clo <= glo and ghi <= chi:
                return True, f"certified: the run's interval {show(glo, ghi)} lies inside the claimed {show(clo, chi)} (exact rational comparison)"
            return False, f"not contained: the run's interval {show(glo, ghi)} is not inside the claimed {show(clo, chi)}"
        if set(claim) - {"result", "tolerance"}:
            raise Refused("a reproducible claim has only the keys \"result\" and \"tolerance\"")
        tol = tolerance(claim)
        if same(claim["result"], got, tol):
            return True, "reproduced"
        return False, f"mismatch: claimed {json.dumps(claim['result'])[:200]}, got {json.dumps(got)[:200]}"
    except Refused as e:
        return False, f"refused: {e}"


TARGET_KEYS = {"known", "estimate", "beat", "inside"}
CELL_RE = re.compile(r"[A-Za-z0-9_.,=+()-]{1,64}")


def cell_of(claim):
    """The claim's "cell" (None when absent); raises Refused when it is not a short plain name."""
    c = claim.get("cell") if isinstance(claim, dict) else None
    if c is None:
        return None
    if not isinstance(c, str) or not CELL_RE.fullmatch(c):
        raise Refused('"cell" must be a short name such as "GC(10,6,5)" (letters, digits, and _ . , = + ( ) -)')
    return c


def parse_cells(t):
    """{cell: parsed target} for a target with "cells" (raises Refused); None for a plain target."""
    if not (isinstance(t, dict) and "cells" in t):
        return None
    cells = t["cells"]
    if set(t) != {"cells"} or not isinstance(cells, dict) or not cells:
        raise Refused('target.cells must be the only key, a non-empty object {"<cell>": <target>}')
    out = {}
    for k, v in cells.items():
        if not isinstance(k, str) or not CELL_RE.fullmatch(k):
            raise Refused(f"target.cells: {json.dumps(k)[:40]} is not a cell name")
        out[k] = parse_target(v)
    return out


def parse_target(t):
    """Validate a problem's "target" (raises Refused): returns (known_lo, known_hi, estimate, beat_lo, beat_hi, inside)
    with None for what is absent. Used by tools/biology_check.py too."""
    if isinstance(t, dict) and "cells" in t:
        parse_cells(t)
        return None, None, None, None, None, None
    if not isinstance(t, dict) or not t or set(t) - TARGET_KEYS:
        raise Refused(f"target must be an object with keys among {sorted(TARGET_KEYS)}")
    klo = khi = est = blo = bhi = inside = None
    if "known" in t:
        k = t["known"]
        if not (isinstance(k, list) and len(k) == 2) or k == [None, None]:
            raise Refused("target.known must be [lo, hi] with null for an unknown side")
        klo = None if k[0] is None else exact(k[0], "target.known")
        khi = None if k[1] is None else exact(k[1], "target.known")
        if klo is not None and khi is not None and klo > khi:
            raise Refused("target.known has lo > hi")
    if "estimate" in t:
        est = interval(t["estimate"], "target.estimate")
    if "beat" in t:
        b = t["beat"]
        if not isinstance(b, dict) or not b or set(b) - {"lower", "upper"}:
            raise Refused('target.beat must be {"lower": "a"} and/or {"upper": "b"}')
        blo = exact(b["lower"], "target.beat") if "lower" in b else None
        bhi = exact(b["upper"], "target.beat") if "upper" in b else None
    if "inside" in t:
        inside = interval(t["inside"], "target.inside")
    if blo is None and bhi is None and inside is None:
        raise Refused("target needs beat or inside: what a claim must establish")
    if est is not None and ((klo is not None and est[1] < klo) or (khi is not None and est[0] > khi)):
        raise Refused("target.estimate lies outside target.known")
    return klo, khi, est, blo, bhi, inside


def against_target(claim, problem):
    """(code, message) for a certified claim and its problem (base branch): 0 the claim establishes the target,
    1 it contradicts the published rigorous bounds, 3 a maintainer decides: the problem has no machine-readable target, or
    the claim does not establish it or misses the established numerics (never red for that)."""
    try:
        if not isinstance(problem, dict):
            raise Refused("the problem file is not a JSON object")
        if "target" not in problem:
            return 3, (f"needs review: problems/{problem.get('id', '?')}.json states no machine-readable target, so nothing "
                       "here checks that the claim answers the problem; a maintainer decides")
        cells = parse_cells(problem["target"])
        clo, chi = interval(claim.get("interval") if isinstance(claim, dict) else None, "claimed")
        if cells is not None:
            c = cell_of(claim)
            names = sorted(cells)
            if c is None:
                # not red: work sent before cells existed is a maintainer's call, with what to add to be checked
                return 3, ("needs review: this problem has one record per cell, and the claim does not say which one. To be "
                           f'checked automatically, add "cell": "<cell>" to claim.json, with <cell> one of {", ".join(names)} '
                           f'(e.g. {{"interval": ["{clo}", "{chi}"], "cell": "{names[0]}"}}), and object.json, the object '
                           "itself (its format is in the problem's quantity); otherwise a maintainer decides")
            if c not in cells:
                return 3, (f"needs review: cell {c} has no machine-readable target in problems/{problem.get('id', '?')}.json "
                           f"(listed: {', '.join(names)}); a maintainer decides")
            klo, khi, est, blo, bhi, inside = cells[c]
        else:
            klo, khi, est, blo, bhi, inside = parse_target(problem["target"])
        if (klo is not None and chi < klo) or (khi is not None and clo > khi):
            return 1, (f"refused: the claimed [{clo}, {chi}] contradicts the published rigorous bounds "
                       f"[{klo if klo is not None else '-inf'}, {khi if khi is not None else '+inf'}]")
        if est is not None and (chi < est[0] or clo > est[1]):
            return 3, (f"needs review: the claimed [{clo}, {chi}] misses the range [{est[0]}, {est[1]}] that established "
                       "numerics give; a maintainer must look")
        hits = []
        if blo is not None and clo > blo:
            hits.append(f"lower bound {clo} > {blo}")
        if bhi is not None and chi < bhi:
            hits.append(f"upper bound {chi} < {bhi}")
        if inside is not None and inside[0] < clo and chi < inside[1]:
            hits.append(f"enclosure inside ({inside[0]}, {inside[1]})")
        if not hits:
            want = []
            if blo is not None:
                want.append(f"lo > {blo}")
            if bhi is not None:
                want.append(f"hi < {bhi}")
            if inside is not None:
                want.append(f"{inside[0]} < lo and hi < {inside[1]}")
            return 3, (f"needs review: target not established: the claimed [{clo}, {chi}] does not give " + " or ".join(want)
                       + "; the run agrees with the claim, a maintainer decides whether it answers the problem")
        return 0, "target established: " + "; ".join(hits)
    except Refused as e:
        return 1, f"refused: {e}"


def main(argv):
    if len(argv) not in (2, 3):
        print("usage: python3 -I tools/biology_claim.py claim.json output.txt [problems/<id>.json]")
        return 2
    try:
        claim = json.load(open(argv[0], encoding="utf-8"))
    except Exception as e:
        print(f"refused: claim.json is not valid JSON ({e})")
        return 1
    out = open(argv[1], encoding="utf-8", errors="replace").read()
    good, msg = compare(claim, out)
    print(msg)
    if not good:
        return 1
    if len(argv) == 3 and isinstance(claim, dict) and "interval" in claim:
        try:
            problem = json.load(open(argv[2], encoding="utf-8"))
        except Exception as e:
            print(f"refused: the problem file is not valid JSON ({e})")
            return 1
        if not isinstance(problem, dict) or problem.get("verify") == "certified":
            code, msg = against_target(claim, problem)
            print(msg)
            return code
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
