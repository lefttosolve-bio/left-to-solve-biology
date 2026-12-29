#!/usr/bin/env python3
"""Re-derive a certified result from its object with a trusted checker (tools/checkers/<id>.py, from the base branch).

    python3 -I tools/biology_verify.py evidence/<id>/<login>-<n> problems/<id>.json

biology_run.sh only shows that run.py prints what claim.json says. For a problem with a checker on main, this reads the
submitted object (object.json in the evidence folder: plain JSON, at most 500 KB, never code), recomputes the number and
its cell from that object alone, and requires: the derived value lies inside the claimed interval, the claim's cell (if
any) is the derived cell, and the derived value establishes the problem's target (tools/biology_claim.py). run.py is
not used here.

Exit status 0 when verified (check.yml then records "checked": true), 1 when the object or the claim is wrong (the object
fails its checks, or gives a value outside the claim or another cell), 3 when nothing is checked here and a maintainer
decides: no checker for the problem, no object.json, a cell with no listed record, a claim without its cell, a claim
that is not exactly the value the object gives (lo = hi = value), a claim on the side the checker cannot bound (an
upper bound when its object can only show a lower one, or the reverse), a claim that would not establish the target even
if its object were right, an object.json over 500 KB, an object larger than the checker takes or past its search budget
(the checker's Beyond), a checker that stops on an error, or a value that does not establish the target (equal to the
record, say). check.yml runs this under a time limit and treats running out of time as 3.
Invited work is never red here for what the checker cannot decide. Only exit 0 can merge without a maintainer
(BIOLOGY_CERTIFIED_REVIEW=checked), and then only while the value still beats what main holds (beats_main: when the ticket
is written and again when the writer merges).
"""
import importlib.util
import json
import os
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import biology_claim  # noqa: E402

MAX_OBJECT = 500_000
ID_RE = re.compile(r"^[a-z0-9][a-z0-9-]{4,70}$")


class Refused(Exception):
    pass


class TooDeep(Exception):
    """An input that is not read here (nested too deeply): exit 3, never red."""


def checker_for(pid):
    p = os.path.join(HERE, "checkers", pid.replace("-", "_") + ".py")
    if not ID_RE.fullmatch(pid) or not os.path.isfile(p):
        return None
    spec = importlib.util.spec_from_file_location("checker_" + pid.replace("-", "_"), p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_json(path, what):
    if os.path.islink(path) or not os.path.isfile(path):
        raise Refused(f"{what} is missing (or a link)")
    if os.path.getsize(path) > MAX_OBJECT:
        raise Refused(f"{what} is larger than {MAX_OBJECT // 1000} KB")
    try:
        return json.load(open(path, encoding="utf-8"), parse_constant=biology_claim.no_constant)
    except biology_claim.Refused as e:
        raise Refused(f"{what}: {e}")
    except (json.JSONDecodeError, UnicodeDecodeError) as e:
        raise Refused(f"{what} is not valid JSON ({e})")
    except (RecursionError, MemoryError, ValueError) as e:   # valid JSON that Python does not read here (nested too deeply, a
        # number of more than 4300 digits): not decided
        raise TooDeep(f"{what} is nested too deeply or holds a number too long to read here ({type(e).__name__})")


def target_for(problem, cell):
    """The target that applies to `cell` (the problem's, or the cell's own), or None."""
    t = problem.get("target") if isinstance(problem, dict) else None
    if not isinstance(t, dict):
        return None
    if "cells" in t:
        c = t["cells"].get(cell) if isinstance(t.get("cells"), dict) and cell is not None else None
        return c if isinstance(c, dict) else None
    return t


def claim_sides(claim_lo, claim_hi, t):
    """The sides on which the claimed interval beats the target's beat values: a subset of {"lower", "upper"}."""
    beat = (t or {}).get("beat") or {}
    out = set()
    for side, end in (("lower", claim_lo), ("upper", claim_hi)):
        try:
            b = biology_claim.exact(beat[side], "target") if side in beat else None
        except Exception:
            b = None
        if b is not None and (end > b if side == "lower" else end < b):
            out.add(side)
    return out


def base_paths(pid):
    """The four files a checked verdict depends on (base_files hashes them)."""
    return [f"problems/{pid}.json", f"tools/checkers/{pid.replace('-', '_')}.py", "tools/biology_verify.py", "tools/biology_claim.py"]


def base_files(root, pid):
    """sha256 of the files a checked verdict depends on, in the tree at `root`: the problem, its checker, this verifier and
    biology_claim.py. automerge.yml accepts a checked verdict only while main still has the same four files."""
    import hashlib
    out = {}
    for p in base_paths(pid):
        try:
            out[p] = hashlib.sha256(open(os.path.join(root, p), "rb").read()).hexdigest()
        except OSError:
            out[p] = None
    return out


def verify(folder, problem, out=None):
    """(code, message). Exit codes as in the module docstring. When the object is verified (0) and `out` is given, writes
    {"value", "cell", "side"} there (the evidence job copies it into the verdict, the writer compares it with main)."""
    pid = problem.get("id", "") if isinstance(problem, dict) else ""
    mod = checker_for(pid)
    if mod is None:
        return 3, f"no trusted checker for {pid or '?'} (tools/checkers/): nothing re-derived"
    howto = (f'To be checked automatically, add object.json (the object itself, {mod.OBJECT}) next to claim.json and claim '
             f'exactly the value it gives{", with its cell" if "cells" in (problem.get("target") or {}) else ""}; '
             "otherwise a maintainer decides")
    try:
        claim = read_json(os.path.join(folder, "claim.json"), "claim.json")
        if not isinstance(claim, dict) or "interval" not in claim:
            raise Refused('claim.json is not a certified claim {"interval": [...]}')
        opath = os.path.join(folder, "object.json")
        if not os.path.lexists(opath):
            return 3, f"needs review: no object.json, so {pid}'s checker re-derived nothing. {howto}."
        clo, chi = biology_claim.interval(claim["interval"], "claimed")
        ccell = biology_claim.cell_of(claim)
        cells = (problem.get("target") or {}).get("cells")
        # only a claim of exactly one value ([v, v]) is checked here: any other claim (a bound proved some other way, an
        # interval) goes to a maintainer before its object is read, so an object.json beside it is never red
        if clo != chi:
            return 3, (f'needs review: the claim [{clo}, {chi}] is not one value; to be checked automatically claim exactly '
                       f'[v, v], the value object.json gives; otherwise a maintainer decides')
        # a problem with no target left for this checker's side (none at all, like ctln now, or only the other side): nothing
        # this object could establish, so a maintainer decides and the object is never read
        if "target" not in one_side(problem, mod.SIDE):
            return 3, (f"needs review: problems/{pid}.json has no machine-readable target that {pid}'s checker can establish; "
                       "a maintainer decides")
        # a claim the checker cannot establish on its side goes to a maintainer before its object is even read (a cell
        # without a record, or a claim without a cell, is handled once the object says its cell)
        t_here = target_for(problem, ccell)
        if mod.SIDE in ("lower", "upper") and t_here is not None and (t_here.get("beat") or {}):
            sides = claim_sides(clo, chi, t_here)
            if mod.SIDE not in sides:
                other = "an upper" if mod.SIDE == "lower" else "a lower"
                return 3, (f"needs review: {pid}'s checker can only establish a {mod.SIDE} bound (its object shows the quantity is "
                           f"{'at least' if mod.SIDE == 'lower' else 'at most'} its value), and this claim does not beat the "
                           f"{mod.SIDE} record{' (it is ' + other + ' bound or an exact value)' if sides else ''}; a maintainer decides")
        # and so does any claim that would not establish its target even if the object were right (exact and inside-only
        # targets included): only a claim that would count is checked against its object
        if t_here is not None:
            would = {"interval": [str(clo), str(chi)], **({"cell": ccell} if ccell is not None else {})}
            code, why = biology_claim.against_target(would, one_side(problem, mod.SIDE))
            if code != 0:
                return 3, f"needs review: even if its object is right, this claim does not count here ({why}); a maintainer decides"
        if not os.path.islink(opath) and os.path.isfile(opath) and os.path.getsize(opath) > MAX_OBJECT:
            return 3, f"needs review: object.json is larger than {MAX_OBJECT // 1000} KB, more than is checked here; a maintainer decides"
        obj = read_json(opath, f"object.json (the object that {pid}'s checker reads: {mod.OBJECT})")
        beyond = getattr(mod, "Beyond", None)
        try:
            cell, value = mod.derive(obj)
        except Exception as e:
            if beyond is not None and isinstance(e, beyond):
                return 3, f"needs review: {pid}'s checker does not decide this object ({e}); a maintainer decides"
            if isinstance(e, mod.Refused):
                raise Refused(f"object.json: {e}")
            # anything else (a checker bug, MemoryError, RecursionError...) decides nothing about the object
            return 3, f"needs review: {pid}'s checker stopped ({type(e).__name__}) without deciding this object; a maintainer decides"
        value = Fraction(value)
        at = f"{value}{' for ' + cell if cell else ''}"
        if not (clo <= value <= chi):
            raise Refused(f"the object gives {at}, outside the claimed [{clo}, {chi}]")
        if cell is not None and ccell is not None and ccell != cell:
            raise Refused(f'the object is for cell {cell}, the claim says "{ccell}": write "cell": "{cell}"')
        if cell is not None and isinstance(cells, dict) and cell not in cells:
            return 3, (f"needs review: the object gives {at}, a cell with no listed record in problems/{pid}.json "
                       f"(listed: {', '.join(sorted(cells))}); a maintainer decides")
        if cell is not None and ccell is None and isinstance(cells, dict):
            return 3, f'needs review: the object gives {at}; this problem has one record per cell, so add "cell": "{cell}" to claim.json to be checked automatically; otherwise a maintainer decides'
        if not (clo == chi == value):
            return 3, (f'needs review: the object gives {at}, inside the claimed [{clo}, {chi}]; to be checked automatically '
                       f'claim exactly ["{value}", "{value}"]; otherwise a maintainer decides')
        derived = {"interval": [str(value), str(value)]}
        if cell is not None:
            derived["cell"] = cell
        code, msg = biology_claim.against_target(derived, one_side(problem, mod.SIDE))
        if code != 0:   # a true value that does not establish the target (equal to the record, say): never red here
            return 3, f"needs review: checker ({pid}): the object gives {at}, but {msg}; a maintainer decides"
        if out:
            with open(out, "w", encoding="utf-8") as f:
                json.dump({"value": str(value), "cell": cell, "side": mod.SIDE, "base": base_files(os.path.dirname(HERE), pid)}, f)
        return 0, f"checker ({pid}): the object gives {at}; {msg}"
    except TooDeep as e:
        return 3, f"needs review: {e}; a maintainer decides"
    except (Refused, biology_claim.Refused) as e:
        return 1, f"refused: {e}"


# ---- the best result already on main (checked when a ticket is written and again when it is merged)
class MainUnreadable(Exception):
    """main's results could not be read: a checked result is then not merged now (the caller retries or leaves it)."""


def main_claims(root, ref, pid):
    """[(cell, lo, hi)] of every claim.json under evidence/<pid>/ in `ref` of the git repository at `root`: what main
    already holds for this problem. A git read that fails raises MainUnreadable (never "nothing on main"); a claim.json on
    main that is not a readable interval is skipped (it holds no bound)."""
    import subprocess
    if not ID_RE.fullmatch(pid):
        raise MainUnreadable(f"bad problem id {pid!r}")
    ls = subprocess.run(["git", "-C", root, "ls-tree", "-r", "--name-only", ref, "--", f"evidence/{pid}/"],
                        capture_output=True, text=True, timeout=120)
    if ls.returncode != 0:
        raise MainUnreadable(f"git ls-tree {ref} failed: {ls.stderr.strip()[:200]}")
    out = []
    for name in ls.stdout.splitlines():
        if not re.fullmatch(rf"evidence/{re.escape(pid)}/[A-Za-z0-9-]+-[0-9]+/claim\.json", name):
            continue
        p = subprocess.run(["git", "-C", root, "show", f"{ref}:{name}"], capture_output=True, timeout=120)
        if p.returncode != 0:
            raise MainUnreadable(f"git show {ref}:{name} failed")
        try:
            c = json.loads(p.stdout.decode("utf-8"), parse_constant=biology_claim.no_constant)
            lo, hi = biology_claim.interval(c["interval"], "claimed")
            out.append((biology_claim.cell_of(c), lo, hi))
        except Exception:
            continue
    return out


def beats_main(value, cell, side, claims):
    """(True, "") when `value` strictly improves every claim main holds for the same cell on its side ("exact": the cell
    has no result yet), else (False, why). A claim on main without a cell counts for every cell (its cell is unknown), and
    for a result without a cell every claim on main counts."""
    value = Fraction(value)
    same = [(lo, hi) for c, lo, hi in claims if cell is None or c is None or c == cell]
    if not same:
        return True, ""
    where = f" for {cell}" if cell else ""
    if side == "lower":
        best = max(lo for lo, _ in same)
        return (value > best, f"main already has a result of at least {best}{where}")
    if side == "upper":
        best = min(hi for _, hi in same)
        return (value < best, f"main already has a result of at most {best}{where}")
    return False, f"main already has a result{where}"


def one_side(problem, side):
    """A copy of the problem whose target keeps only the beat on the side the object can bound: an object that shows
    the quantity is >= v (SIDE "lower": a code, a fold, a set of ESSs) says nothing about an upper bound, and the
    reverse for SIDE "upper" (a counterexample of size n bounds a minimum from above). "inside" is dropped too. A
    target (or cell) left with no beat is removed, so the result goes to a maintainer."""
    if side == "exact":             # the object's value is the quantity itself (e.g. a scheme's exact density)
        return problem
    if side not in ("lower", "upper"):
        raise Refused(f"the checker declares SIDE {side!r}, not lower, upper or exact")
    def cut(t):
        b = {k: v for k, v in (t.get("beat") or {}).items() if k == side}
        if not b:
            return None
        return {k: v for k, v in dict(t, beat=b).items() if k != "inside"}
    t = problem.get("target")
    if not isinstance(t, dict):
        return problem
    if "cells" in t:
        cells = {c: cut(v) for c, v in t["cells"].items() if isinstance(v, dict)}
        cells = {c: v for c, v in cells.items() if v is not None}
        new = dict(t, cells=cells) if cells else None
    else:
        new = cut(t)
    out = dict(problem)
    if new is None:
        out.pop("target", None)
    else:
        out["target"] = new
    return out


def main(argv):
    out = None
    if len(argv) == 4 and argv[2] == "--out":
        out, argv = argv[3], argv[:2]
    if len(argv) != 2:
        print("usage: python3 -I tools/biology_verify.py evidence/<id>/<login>-<n> problems/<id>.json [--out verified.json]")
        return 2
    try:
        problem = json.load(open(argv[1], encoding="utf-8"))
    except Exception as e:
        print(f"refused: the problem file is not valid JSON ({e})")
        return 1
    try:
        code, msg = verify(argv[0], problem, out)
    except Exception as e:   # (a bug here is never a red verdict on the contribution)
        code, msg = 3, f"needs review: the verifier stopped ({type(e).__name__}) without deciding; a maintainer decides"
    print(msg)
    return code


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
