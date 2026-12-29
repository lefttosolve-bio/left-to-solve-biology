#!/usr/bin/env python3
"""Tests of the trusted checkers (tools/biology_verify.py, tools/checkers/) and of the "cell" key of certified claims
(tools/biology_claim.py). Run: python3 -I tests/test_biology_verify.py      No network; nothing from a submission runs.
Every code, claim and problem here is a clearly marked EXAMPLE, not a contribution."""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import biology_check  # noqa: E402
import biology_claim as pc  # noqa: E402
import biology_evidence_check as ec  # noqa: E402
import biology_verify as bv  # noqa: E402

FAIL = 0


def ok(cond, name):
    global FAIL
    print(("ok   " if cond else "FAIL ") + name)
    FAIL += not cond


def problem(pid):
    return json.load(open(os.path.join(ROOT, "problems", f"{pid}.json"), encoding="utf-8"))


DNA = problem("dna-codes-constant-gc-content")
# EXAMPLE problem: the real dna-codes problem with a small cell that a two-word code beats
SMALL = dict(DNA, target={"cells": {"GC(4,3,2)": {"beat": {"lower": "1"}}, "GCRC(4,3,2)": {"beat": {"lower": "1"}}}})


def verify(claim, obj, prob, raw=None):
    with tempfile.TemporaryDirectory() as d:
        json.dump(claim, open(os.path.join(d, "claim.json"), "w"))
        if obj is not None or raw is not None:
            open(os.path.join(d, "object.json"), "w").write(raw if raw is not None else json.dumps(obj))
        p = os.path.join(d, "problem.json")
        json.dump(prob, open(p, "w"))
        r = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "tools", "biology_verify.py"), d, p],
                           capture_output=True, text=True)
        return r.returncode, r.stdout


CODE = {"table": "GC", "n": 4, "d": 3, "w": 2, "words": ["CCAA", "GGTT"]}   # EXAMPLE: distance 4, two C/G each
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, CODE, SMALL)
ok(rc == 0 and "the object gives 2 for GC(4,3,2)" in out and "target established" in out, "EXAMPLE valid code beating its cell: verified")
rc, out = verify({"interval": ["2", "3"], "cell": "GC(4,3,2)"}, CODE, SMALL)
ok(rc == 3 and 'claim exactly' in out, "EXAMPLE the derived value inside a wider claim: a maintainer decides (lo = hi = value to be checked)")
rc, out = verify({"interval": ["3", "3"], "cell": "GC(4,3,2)"}, CODE, SMALL)
ok(rc == 1 and "outside the claimed" in out, "EXAMPLE a claim the object does not give: refused")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,2,2)"}, CODE, SMALL)
ok(rc == 1 and 'write "cell": "GC(4,3,2)"' in out, "EXAMPLE a claim naming another cell: refused with the right cell")
rc, out = verify({"interval": ["2", "2"]}, CODE, SMALL)
ok(rc == 3 and 'add "cell": "GC(4,3,2)" to claim.json' in out, "EXAMPLE a claim without a cell: not red (a maintainer decides), told the exact line")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, dict(CODE, words=["CCAA", "CCAT"]), SMALL)
ok(rc == 1 and "Hamming distance 1 < 3" in out, "EXAMPLE two words too close: refused")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, dict(CODE, words=["CCAA", "GTTT"]), SMALL)
ok(rc == 1 and "exactly 2 letters C or G" in out, "EXAMPLE wrong GC content: refused")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, dict(CODE, words=["CCAA", "CCAA"]), SMALL)
ok(rc == 1, "EXAMPLE duplicate words: refused")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, dict(CODE, words=["CCAA", "GGTX"]), SMALL)
ok(rc == 1 and "over A, C, G, T" in out, "EXAMPLE a letter outside ACGT: refused")
# reverse complements: revcomp(CCAA) = TTGG, at distance 2 from GGTT? G G T T vs T T G G: all four differ (4)
rc, out = verify({"interval": ["2", "2"], "cell": "GCRC(4,3,2)"}, dict(CODE, table="GCRC"), SMALL)
ok(rc == 0, "EXAMPLE GCRC code whose reverse complements are far enough: verified")
rc, out = verify({"interval": ["1", "1"], "cell": "GCRC(4,3,2)"}, dict(CODE, table="GCRC", words=["ACGT"]), dict(SMALL, target={"cells": {"GCRC(4,3,2)": {"beat": {"lower": "0"}}}}))
ok(rc == 1 and "reverse complement" in out, "EXAMPLE ACGT is its own reverse complement: refused in the RC table")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, None, SMALL)
ok(rc == 3 and "no object.json" in out and "add object.json" in out, "EXAMPLE no object.json: not red (a maintainer decides), says what to add")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, None, SMALL, raw='{"table": "GC", "n": NaN}')
ok(rc == 1, "EXAMPLE NaN in object.json: refused")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, dict(CODE, extra=1), SMALL)
ok(rc == 1 and "exactly the keys" in out, "EXAMPLE unknown key in object.json: refused")
# the real problem: a cell it does not list needs a maintainer; a record cell below the record is refused
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, CODE, DNA)
ok(rc == 3 and "needs review" in out, "EXAMPLE dna-codes: a cell without a target needs a maintainer (exit 3)")
rc, out = verify({"interval": ["2", "2"]}, CODE, problem("bd-reducers-of-fixation-exist"))
ok(rc == 3 and "no trusted checker" in out, "a problem without a checker: exit 3, nothing re-derived")

# --- max-number-of-ess: EXAMPLE matrices (Motzkin-Straus with 1/2 on the diagonal: one ESS per maximal clique)
ESS = problem("max-number-of-ess")
def mm(k):
    n = 3 * k
    A = [["1/2" if i == j else (0 if i // 3 == j // 3 else 1) for j in range(n)] for i in range(n)]
    import itertools
    sup = [sum(1 << (3 * t + c[t]) for t in range(k)) for c in itertools.product(range(3), repeat=k)]
    return {"n": n, "A": A, "supports": sup}
rc, out = verify({"interval": ["9", "9"], "cell": "U(6)"}, mm(2), dict(ESS, target={"cells": {"U(6)": {"beat": {"lower": "8"}}}}))
ok(rc == 0 and "the object gives 9 for U(6)" in out, "EXAMPLE ESS: 9 certified ESSs on 6 strategies (bit masks)")
rc, out = verify({"interval": ["9", "9"], "cell": "U(6)"}, mm(2), ESS)
ok(rc == 3 and "does not beat" in out, "EXAMPLE ESS: 9 does not beat the U(6) record 9: a maintainer decides, never red")
ESS0 = dict(ESS, target={"cells": {"U(6)": {"beat": {"lower": "0"}}}})   # EXAMPLE record 0: every claim beats it, so the object is judged
o = mm(2); o["supports"] = [[0, 3], [0, 4]]
rc, out = verify({"interval": ["2", "2"], "cell": "U(6)"}, o, dict(ESS, target={"cells": {"U(6)": {"beat": {"lower": "1"}}}}))
ok(rc == 0, "EXAMPLE ESS: supports as index lists")
o = mm(2); o["supports"] = [[0, 1]]   # same triangle: A_II = [[1/2, 0], [0, 1/2]], strategy 3 earns more
rc, out = verify({"interval": ["1", "1"], "cell": "U(6)"}, o, ESS0)
ok(rc == 1 and "support [0, 1]" in out, "EXAMPLE ESS: a support that is no ESS is refused")
o = mm(2); o["supports"] = [[0]]
rc, out = verify({"interval": ["1", "1"], "cell": "U(6)"}, o, ESS0)
ok(rc == 1 and "strict complementarity" in out, "EXAMPLE ESS: a pure strategy beaten by another")
o = mm(2); o["supports"] = [9, 9]
rc, out = verify({"interval": ["2", "2"], "cell": "U(6)"}, o, ESS0)
ok(rc == 1 and "listed twice" in out, "EXAMPLE ESS: a support listed twice")
o = mm(2); o["A"][0][3] = 2
rc, out = verify({"interval": ["9", "9"], "cell": "U(6)"}, o, ESS0)
ok(rc == 1 and "not symmetric" in out, "EXAMPLE ESS: a non-symmetric matrix")
o = mm(2); o["A"][0][0] = 0.5
rc, out = verify({"interval": ["9", "9"], "cell": "U(6)"}, o, ESS0)
ok(rc == 1 and "not an integer or an exact rational" in out, "EXAMPLE ESS: a float entry is refused")
ok(biology_check.check(ESS, "max-number-of-ess.json") == [], "max-number-of-ess: its per-cell target is valid")
ok(pc.against_target({"interval": ["22579", "22579"], "cell": "U(25)"}, ESS)[0] == 0
   and pc.against_target({"interval": ["22578", "22578"], "cell": "U(25)"}, ESS)[0] == 3, "ESS: U(25) beats the growth bound from 22579 on (22579^24 > 15120^25)")
ok(22579 ** 24 > 15120 ** 25 >= 22578 ** 24, "ESS: the U(25) threshold is exact")

# --- tanglegram: EXAMPLE trees, checked against a brute force over both trees' layouts
TG = problem("tanglegram-maximum-crossing-number")
import random
sys.path.insert(0, os.path.join(ROOT, "tools", "checkers"))
import tanglegram_maximum_crossing_number as tgc  # noqa: E402
def layouts(t):
    if isinstance(t, int):
        return [[t]]
    A, B = layouts(t[0]), layouts(t[1])
    return [a + b for a in A for b in B] + [b + a for a in A for b in B]
def brute(L, R):
    best = None
    for lo in layouts(L):
        pl = {x: i for i, x in enumerate(lo)}
        for ro in layouts(R):
            pr = {x: i for i, x in enumerate(ro)}
            c = sum((pl[a] < pl[b]) != (pr[a] < pr[b]) for i, a in enumerate(lo) for b in lo[i + 1:])
            best = c if best is None else min(best, c)
    return best
def rtree(lab):
    if len(lab) == 1:
        return lab[0]
    k = random.randint(1, len(lab) - 1)
    return [rtree(lab[:k]), rtree(lab[k:])]
random.seed(7)
agree = True
for _ in range(120):
    n = random.randint(2, 7)
    lab = list(range(n)); random.shuffle(lab); L = rtree(lab); random.shuffle(lab); R = rtree(lab)
    agree &= tgc.derive({"L": L, "R": R})[1] == brute(L, R)
ok(agree, "tanglegram: the checker agrees with a brute force over both trees on 120 random EXAMPLE tanglegrams")
T4 = {"L": [[0, 1], [2, 3]], "R": [[0, 2], [1, 3]]}   # EXAMPLE: crt 1
rc, out = verify({"interval": ["1", "1"], "cell": "n=4"}, T4, dict(TG, target={"cells": {"n=4": {"beat": {"lower": "0"}}}}))
ok(rc == 0 and "the object gives 1 for n=4" in out, "EXAMPLE tanglegram of size 4 with crt 1: verified")
rc, out = verify({"interval": ["2", "2"], "cell": "n=4"}, T4, dict(TG, target={"cells": {"n=4": {"beat": {"lower": "0"}}}}))
ok(rc == 1 and "outside the claimed" in out, "EXAMPLE tanglegram: a claimed crt the trees do not have is refused")
rc, out = verify({"interval": ["1", "1"], "cell": "n=4"}, {"L": [[0, 1], [2, 2]], "R": [[0, 2], [1, 3]]}, TG)
ok(rc == 1 and "each exactly once" in out, "EXAMPLE tanglegram: a repeated leaf is refused")
rc, out = verify({"interval": ["1", "1"], "cell": "n=4"}, {"L": [[0, 1, 2], 3], "R": [[0, 2], [1, 3]]}, TG)
ok(rc == 1 and "exactly two subtrees" in out, "EXAMPLE tanglegram: a non-binary vertex is refused")
rc, out = verify({"interval": ["1", "1"], "cell": "n=4"}, T4, TG)
ok(rc == 3, "EXAMPLE tanglegram: n=4 has no listed record: a maintainer (exit 3)")
ok(biology_check.check(TG, "tanglegram-maximum-crossing-number.json") == [], "tanglegram: its per-cell target is valid")
ok(pc.against_target({"interval": ["45", "45"], "cell": "n=16"}, TG)[0] == 0 and pc.against_target({"interval": ["57", "57"], "cell": "n=16"}, TG)[0] == 1,
   "EXAMPLE tanglegram n=16: 45 beats 44; 57 contradicts the upper bound 56")

# --- dna-edit-distance-codes-short: EXAMPLE codes
DE = problem("dna-edit-distance-codes-short")
import dna_edit_distance_codes_short as dec  # noqa: E402
def lev_full(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[-1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]
random.seed(11)
agree = True
for _ in range(400):
    a = "".join(random.choice("ACGT") for _ in range(6)); b = "".join(random.choice("ACGT") for _ in range(6)); cap = random.randint(1, 6)
    agree &= min(cap, dec.lev(a, b, cap)) == min(cap, lev_full(a, b))
ok(agree, "dna-edit: the early-stopping distance agrees with the full one on 400 random EXAMPLE pairs")
W = ["AAAAAA", "CCCCCC", "GGGGGG", "TTTTTT"]   # EXAMPLE: pairwise edit distance 6
stub = dict(DE, target={"cells": {"E(6,4)": {"beat": {"lower": "3"}}}})
rc, out = verify({"interval": ["4", "4"], "cell": "E(6,4)"}, {"n": 6, "d": 4, "words": W}, stub)
ok(rc == 0, "EXAMPLE dna-edit code of 4 words, n=6, d=4: verified")
rc, out = verify({"interval": ["5", "5"], "cell": "E(6,4)"}, {"n": 6, "d": 4, "words": W + ["AAAAAC"]}, stub)
ok(rc == 1 and "edit distance 1 < 4" in out, "EXAMPLE dna-edit: two words too close are refused")
rc, out = verify({"interval": ["4", "4"], "cell": "E(6,4)"}, {"n": 6, "d": 4, "words": W[:3] + ["ACGTAN"]}, stub)
ok(rc == 1 and "over A, C, G, T" in out, "EXAMPLE dna-edit: a letter outside ACGT is refused")
ok(biology_check.check(DE, "dna-edit-distance-codes-short.json") == [], "dna-edit: its per-cell target is valid")

# --- hp-2d-square-benchmark-100mers: EXAMPLE folds; contacts checked against a count over all pairs
HP = problem("hp-2d-square-benchmark-100mers")
import hp_2d_square_benchmark_100mers as hpc  # noqa: E402
def contacts_all(seq, moves):
    pos = [(0, 0)]
    for m in moves:
        dx, dy = hpc.STEP[m]; pos.append((pos[-1][0] + dx, pos[-1][1] + dy))
    return sum(seq[i] == seq[j] == "H" and abs(pos[i][0] - pos[j][0]) + abs(pos[i][1] - pos[j][1]) == 1
               for i in range(len(pos)) for j in range(i + 2, len(pos)))
def rsaw(n):
    while True:
        pos, ms = {(0, 0)}, ""
        x = y = 0
        for _ in range(n - 1):
            opts = [m for m, (dx, dy) in hpc.STEP.items() if (x + dx, y + dy) not in pos]
            if not opts:
                break
            m = random.choice(opts); dx, dy = hpc.STEP[m]; x, y = x + dx, y + dy; pos.add((x, y)); ms += m
        if len(ms) == n - 1:
            return ms
random.seed(13)
agree, tested = True, 0
for name in ("S85", "S100a", "S100b"):
    for _ in range(30):
        ms = rsaw(len(hpc.SEQ[name]))
        agree &= hpc.derive({"sequence": name, "moves": ms}) == (name, contacts_all(hpc.SEQ[name], ms)); tested += 1
ok(agree, f"hp: the checker's contact count agrees with a count over all pairs on {tested} random EXAMPLE folds")
ms = rsaw(85); c = contacts_all(hpc.SEQ["S85"], ms)
stub = dict(HP, target={"cells": {"S85": {"beat": {"lower": str(c - 1)}}}})
rc, out = verify({"interval": [str(c), str(c)], "cell": "S85"}, {"sequence": "S85", "moves": ms}, stub)
ok(rc == 0, "EXAMPLE hp fold of S85: verified against a stub record")
rc, out = verify({"interval": [str(c), str(c)], "cell": "S100a"}, {"sequence": "S85", "moves": ms}, stub)
ok(rc == 1, "EXAMPLE hp: a claim whose cell is not the folded sequence is refused")
rc, out = verify({"interval": [str(c), str(c)], "cell": "S85"}, {"sequence": "S85", "moves": "RL" + "R" * 82}, stub)
ok(rc == 1 and "not self-avoiding" in out, "EXAMPLE hp: a walk that revisits a site is refused")
ok(biology_check.check(HP, "hp-2d-square-benchmark-100mers.json") == [], "hp: its per-cell target is valid")
ok(pc.against_target({"interval": ["49", "49"], "cell": "S100a"}, HP)[0] == 0 and pc.against_target({"interval": ["48", "48"], "cell": "S100a"}, HP)[0] != 0,
   "EXAMPLE hp S100a: 49 contacts beats 48; 48 does not")

# --- ctln: Geneson's 6-vertex counterexample (arXiv 2607.21396, nonedge matrix eq. 19) at delta = 29/25 eps
CT = problem("ctln-target-free-clique-smallest-counterexample")
import ctln_target_free_clique_smallest_counterexample as ctc  # noqa: E402
from fractions import Fraction as Fr  # noqa: E402
NON = {(5, 1), (6, 1), (6, 2), (6, 3), (1, 4), (2, 4), (5, 4), (3, 5), (4, 5), (4, 6), (5, 6)}   # source -> target
GEN = {"n": 6, "edges": [[j - 1, i - 1] for j in range(1, 7) for i in range(1, 7) if j != i and (j, i) not in NON],
       "eps": "1/1000", "delta": str(Fr(29, 25) * Fr(1, 1000)), "support": list(range(6))}
ok(ctc.derive(GEN) == (None, 6), "ctln: Geneson's published counterexample is re-derived (stable, nondegenerate, full non-clique support)")
CT6 = dict(CT, target={"known": ["5", "6"], "beat": {"upper": "6"}})   # EXAMPLE: the target main dropped (it refused real claims)
rc, out = verify({"interval": ["6", "6"]}, GEN, CT6)
ok(rc == 3, "ctln: re-submitting a 6-neuron counterexample is not progress (6 is known): a maintainer decides, never red")
ok("target" not in CT, "ctln: no target on main (24 of 24 real claims were refused by it)")
rc, out = verify({"interval": ["6", "6"]}, GEN, CT)
ok(rc == 3 and "no machine-readable target" in out, "ctln without a target: a maintainer decides, the object is not read")
rc, out = verify({"interval": ["6", "6"]}, {"not": "an object"}, CT)
ok(rc == 3, "ctln without a target: even a malformed object is not red (nothing to establish)")
stub = dict(CT, target={"beat": {"upper": "7"}})
rc, out = verify({"interval": ["6", "6"]}, GEN, stub)
ok(rc == 0, "ctln: the same object verifies against a stub record of 7")
rc, out = verify({"interval": ["6", "6"]}, dict(GEN, delta=str(Fr(1, 1000))), stub)
ok(rc == 1 and "illegal parameters" in out, "ctln: eps outside the legal range is refused")
rc, out = verify({"interval": ["2", "2"]}, {"n": 2, "edges": [], "eps": "1/4", "delta": "1/2", "support": [0]}, stub)
ok(rc == 1 and "target-free clique" in out, "EXAMPLE ctln: a stable fixed point on a target-free clique is refused (agrees with the conjecture)")
rc, out = verify({"interval": ["2", "2"]}, {"n": 2, "edges": [[0, 1]], "eps": "1/4", "delta": "1/2", "support": [0]}, stub)
ok(rc == 1 and "off-support" in out, "EXAMPLE ctln: a support whose target is active is not a fixed point")
P = lambda *roots: [c for c in __import__("functools").reduce(lambda p, r: [a - r * b for a, b in zip(p + [Fr(0)], [Fr(0)] + p)], roots, [Fr(1)])]
ok(ctc.hurwitz(P(-1, -2, -3, -4)) and not ctc.hurwitz(P(-1, -2, 5)) and not ctc.hurwitz([Fr(1), Fr(-1), Fr(1)]),
   "ctln: the Routh test accepts roots -1..-4 and rejects a positive root and a complex pair with positive real part")
ok(ctc.charpoly([[Fr(1), Fr(2)], [Fr(3), Fr(4)]]) == [1, -5, -2], "ctln: characteristic polynomial of [[1,2],[3,4]] is t^2 - 5t - 2")
ok(biology_check.check(CT, "ctln-target-free-clique-smallest-counterexample.json") == [], "ctln: its target is valid")

# --- one side only: a checked object counts only on the side it bounds
two = dict(CT, target={"known": ["5", "6"], "beat": {"lower": "5", "upper": "6"}})
rc, out = verify({"interval": ["6", "6"]}, GEN, two)
ok(rc == 3, "ctln with a two-sided target: a 6-neuron counterexample does not count as a lower bound 6 > 5 (a maintainer decides)")
ok(bv.one_side(two, "upper")["target"] == {"known": ["5", "6"], "beat": {"upper": "6"}}, "one_side keeps only the beat the object can bound")
ok("target" not in bv.one_side(dict(CT, target={"beat": {"lower": "5"}}), "upper"), "one_side: nothing left on that side: no target (a maintainer)")
rc, out = verify({"interval": ["6", "6"]}, GEN, dict(CT, target={"beat": {"lower": "5"}}))
ok(rc == 3, "ctln: a target with only the other side goes to a maintainer (exit 3)")

# --- minimizer density: exact counting, checked against the brute-force optimum for (w,k) = (2,1)
MZ = problem("minimizer-density-lower-bound-dna")
import minimizer_density_lower_bound_dna as mzc  # noqa: E402
OPT21 = "0111001100010000"   # EXAMPLE: found by trying all 2^16 tables; g_4(2,1) = (4*1 + 20*2)/64 = 11/16
ok(mzc.derive({"w": 2, "k": 1, "f": OPT21}) == ("(2,1)", Fr(11, 16)), "minimizer: an optimal (2,1) table has density g_4(2,1) = 11/16")
def mz_ok(f):
    try:
        mzc.derive({"w": 2, "k": 1, "f": f}); return True
    except mzc.Refused:
        return False
ok(all(mzc.derive({"w": 2, "k": 1, "f": f})[1] >= Fr(11, 16) for f in (format(b, "016b")[::-1] for b in range(1 << 16)) if mz_ok(f)),
   "minimizer: no forward (2,1) table beats the Kille et al. bound 11/16 (all 2^16 tables)")
rc, out = verify({"interval": ["1/2", "1/2"], "cell": "(3,1)"}, {"w": 3, "k": 1, "f": "2" + "0" * 63}, MZ)
ok(rc == 1 and "not forward" in out, "EXAMPLE minimizer: a table that breaks f(u) <= f(v) + 1 is refused")
stub = dict(MZ, target={"cells": {"(2,1)": {"inside": ["43/64", "45/64"]}}})
rc, out = verify({"interval": ["11/16", "11/16"], "cell": "(2,1)"}, {"w": 2, "k": 1, "f": OPT21}, stub)
ok(rc == 0, "EXAMPLE minimizer: the optimal (2,1) table verifies against a stub cell")
rc, out = verify({"interval": ["11/16", "11/16"], "cell": "(3,4)"}, {"w": 2, "k": 1, "f": OPT21}, stub)
ok(rc == 1, "EXAMPLE minimizer: a claim for another cell is refused")
ok(biology_check.check(MZ, "minimizer-density-lower-bound-dna.json") == [], "minimizer: its per-cell target is valid")

# --- perfect phylogeny: the exact compatibility search against known characterizations
PP = problem("perfect-phylogeny-local-obstructions-four-states")
import itertools  # noqa: E402
import perfect_phylogeny_local_obstructions_four_states as ppc  # noqa: E402
random.seed(17)
agree2 = agree3 = True
for _ in range(200):   # binary characters: compatible iff every pair passes the four-gamete test
    k = random.randint(2, 6)
    rows = list({tuple(random.randint(1, 2) for _ in range(k)) for _ in range(random.randint(3, 9))})
    pairs = all(len({(r[a], r[b]) for r in rows}) < 4 for a, b in itertools.combinations(range(k), 2))
    agree2 &= ppc.compatible(rows, list(range(k))) == pairs
for _ in range(200):   # 3-state characters: compatible iff every triple is (f(3) = 3)
    k = random.randint(4, 6)
    rows = list({tuple(random.randint(1, 3) for _ in range(k)) for _ in range(random.randint(4, 8))})
    agree3 &= ppc.compatible(rows, list(range(k))) == all(ppc.compatible(rows, list(c)) for c in itertools.combinations(range(k), 3))
ok(agree2, "perfect phylogeny: the search agrees with the four-gamete test on 200 random binary EXAMPLE matrices")
ok(agree3, "perfect phylogeny: the search agrees with f(3) = 3 (triples decide) on 200 random 3-state EXAMPLE matrices")
M4 = [[3, 4, 1, 4], [2, 2, 2, 3], [1, 2, 3, 1], [4, 3, 2, 3], [3, 1, 3, 2], [4, 3, 4, 3], [4, 3, 2, 4]]   # EXAMPLE, random search
stub = dict(PP, target={"cells": {"r=4": {"beat": {"lower": "3"}}}})
rc, out = verify({"interval": ["4", "4"], "cell": "r=4"}, {"r": 4, "matrix": M4}, stub)
ok(rc == 0, "EXAMPLE perfect phylogeny: a minimally incompatible set of 4 four-state characters verifies against a stub record")
rc, out = verify({"interval": ["4", "4"], "cell": "r=4"}, {"r": 4, "matrix": M4}, PP)
ok(rc == 3, "EXAMPLE perfect phylogeny: 4 characters do not beat the record 5: a maintainer decides, never red")
rc, out = verify({"interval": ["5", "5"], "cell": "r=4"}, {"r": 4, "matrix": [row + [row[0]] for row in M4]}, stub)
ok(rc == 1 and "not minimal" in out, "EXAMPLE perfect phylogeny: adding a fifth character keeps it incompatible without it: not minimal")
rc, out = verify({"interval": ["4", "4"], "cell": "r=4"}, {"r": 4, "matrix": [[1, 1, 1, 1], [2, 2, 2, 2]]}, stub)
ok(rc == 1 and "compatible" in out, "EXAMPLE perfect phylogeny: a compatible set is refused")
ok(biology_check.check(PP, "perfect-phylogeny-local-obstructions-four-states.json") == [], "perfect phylogeny: its per-cell target is valid")

# --- and-net: negative-cycle test against cycle enumeration; whole check on EXAMPLE nets
AN = problem("and-net-no-local-negative-cycle-no-fixed-point-min-dimension")
import and_net_no_local_negative_cycle_no_fixed_point_min_dimension as anc  # noqa: E402
def neg_brute(n, arcs):
    sign = {(j, i): s for j, i, s in arcs}
    for L in range(1, n + 1):
        for cyc in itertools.permutations(range(n), L):
            if cyc[0] == min(cyc) and all((cyc[t], cyc[(t + 1) % L]) in sign for t in range(L)):
                prod = 1
                for t in range(L):
                    prod *= sign[(cyc[t], cyc[(t + 1) % L])]
                if prod < 0:
                    return True
    return False
random.seed(19)
agree = True
for _ in range(300):
    n = random.randint(1, 5)
    arcs = list({(random.randrange(n), random.randrange(n)): random.choice((1, -1)) for _ in range(random.randint(0, 9))}.items())
    arcs = [(j, i, s) for (j, i), s in arcs]
    agree &= anc.negative_cycle(n, arcs) == neg_brute(n, arcs)
ok(agree, "and-net: the 2-colouring test agrees with enumerating every cycle on 300 random signed EXAMPLE digraphs")
AN1 = dict(AN, target={"known": ["1", "12"], "beat": {"upper": "100"}})   # EXAMPLE record 100: a claim of 1 or 2 would count, so the object is judged
rc, out = verify({"interval": ["1", "1"]}, {"n": 1, "P": [[]], "N": [[0]]}, AN1)
ok(rc == 1 and "local negative cycle" in out, "EXAMPLE and-net f(x) = not x: no fixed point but a negative loop: refused")
rc, out = verify({"interval": ["2", "2"]}, {"n": 2, "P": [[1], []], "N": [[], [0]]}, AN1)
ok(rc == 1 and "local negative cycle" in out, "EXAMPLE and-net x0' = x1, x1' = not x0: the negative 2-cycle is found")
rc, out = verify({"interval": ["1", "1"]}, {"n": 1, "P": [[0]], "N": [[]]}, AN1)
ok(rc == 1 and "fixed point" in out, "EXAMPLE and-net f(x) = x: a fixed point is refused")
ok(biology_check.check(AN, "and-net-no-local-negative-cycle-no-fixed-point-min-dimension.json") == [], "and-net: problem file still valid")
ok("beat" in bv.one_side(AN, "upper")["target"] and bv.one_side(AN, "upper")["target"]["beat"] == {"upper": "12"},
   "and-net: a checked net can only improve the upper bound 12")

# --- exit 3 (a maintainer decides, not red) for an unlisted cell; --out; beats_main and main_claims
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, CODE, dict(SMALL, target={"cells": {"GC(9,9,9)": {"beat": {"lower": "0"}}}}))
ok(rc == 3 and "no listed record" in out, "EXAMPLE a cell with no listed record: a maintainer decides (exit 3), not refused")
with tempfile.TemporaryDirectory() as tmp:
    d = os.path.join(tmp, "e")
    os.makedirs(d)
    json.dump({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, open(os.path.join(d, "claim.json"), "w"))
    json.dump(CODE, open(os.path.join(d, "object.json"), "w"))
    o = os.path.join(tmp, "verified.json")
    rc, _ = bv.verify(d, SMALL, o)
    got = json.load(open(o))
    ok(rc == 0 and {k: got[k] for k in ("value", "cell", "side")} == {"value": "2", "cell": "GC(4,3,2)", "side": "lower"}
       and got["base"] == bv.base_files(ROOT, "dna-codes-constant-gc-content") and None not in got["base"].values(),
       "--out: the re-derived value, cell and side, and the sha256 of the four files it was checked with")
    o2 = os.path.join(tmp, "none.json")
    bv.verify(d, dict(SMALL, target={"cells": {"GC(4,3,2)": {"beat": {"lower": "5"}}}}), o2)
    ok(not os.path.exists(o2), "--out: nothing written unless verified")
F = Fr
ok(bv.beats_main("3", "n=4", "lower", [("n=4", F(2), F(2)), ("n=5", F(9), F(9))])[0], "beats_main: 3 beats main's 2 in its cell (another cell ignored)")
ok(not bv.beats_main("2", "n=4", "lower", [("n=4", F(2), F(2))])[0], "beats_main: equal is not better")
ok(bv.beats_main("5", "n=4", "lower", [])[0], "beats_main: nothing on main yet")
ok(bv.beats_main("5", None, "upper", [(None, F(5), F(6))])[0] and not bv.beats_main("6", None, "upper", [(None, F(5), F(6))])[0], "beats_main: upper side compares upper ends")
ok(not bv.beats_main("439/1024", "(3,4)", "exact", [("(3,4)", F(439, 1024), F(439, 1024))])[0], "beats_main: an exact cell already solved on main")
with tempfile.TemporaryDirectory() as tmp:
    g = lambda *a: subprocess.run(["git", "-C", tmp, *a], check=True, capture_output=True)
    g("init", "-q", "-b", "main")
    for login, c in (("alice-1", {"interval": ["7", "7"], "cell": "n=4"}), ("bob-1", {"interval": ["1/2", "3"]}), ("carol-1", "not json")):
        os.makedirs(os.path.join(tmp, "evidence", "example-problem", login))
        open(os.path.join(tmp, "evidence", "example-problem", login, "claim.json"), "w").write(c if isinstance(c, str) else json.dumps(c))
    g("add", "-A"); g("-c", "user.name=t", "-c", "user.email=t@example.invalid", "commit", "-q", "-m", "x")
    ok(sorted(bv.main_claims(tmp, "HEAD", "example-problem"), key=str) == sorted([("n=4", F(7), F(7)), (None, F(1, 2), F(3))], key=str),
       "main_claims: every readable claim.json on main, with its cell (an unreadable one skipped)")
am = open(os.path.join(ROOT, ".github", "workflows", "automerge.yml"), encoding="utf-8").read()
ok("object\\.json" in am and "README.md (and object.json)" in am, "automerge.yml accepts an evidence folder with object.json")
ok("biology_verify.beats_main" in am and 't["checked"] = json.load(open("checked.json"' in am, "automerge.yml: checked mode compares with main and puts the value in the ticket")
ok("--out verified.json" in open(os.path.join(ROOT, ".github", "workflows", "check.yml"), encoding="utf-8").read(), "check.yml records the re-derived value in the verdict")

# --- the cell key in biology_claim.py (what biology_run.sh checks for every certified problem)
ok(pc.against_target({"interval": ["153", "153"], "cell": "GC(10,6,5)"}, DNA)[0] == 0, "EXAMPLE dna-codes: 153 in GC(10,6,5) establishes the target")
ok(pc.against_target({"interval": ["152", "152"], "cell": "GC(10,6,5)"}, DNA)[0] == 3, "EXAMPLE dna-codes: 152 in GC(10,6,5) does not (a maintainer decides)")
ok(pc.against_target({"interval": ["160", "160"], "cell": "GC(8,4,4)"}, DNA)[0] == 3, "EXAMPLE dna-codes: 160 is no record in GC(8,4,4) (a maintainer decides)")
code, msg = pc.against_target({"interval": ["153", "153"]}, DNA)
ok(code == 3 and 'add "cell": "<cell>" to claim.json' in msg and "GC(10,6,5)" in msg and "object.json" in msg,
   "EXAMPLE dna-codes: no cell: needs review (not red), with the cell line and object.json to add")
ok(pc.compare({"interval": ["1", "2"], "cell": "GC(10,6,5)"}, '["1", "1"]')[0], "a claim with a cell: the run's output is compared as before")
ok(not pc.compare({"interval": ["1", "2"], "cell": "bad cell!"}, '["1", "1"]')[0], "a cell name with spaces or ! is refused")
ok(not pc.compare({"interval": ["1", "2"], "other": 1}, '["1", "1"]')[0], "any other key in a certified claim is refused")
ok(biology_check.check(DNA, "dna-codes-constant-gc-content.json") == [], "dna-codes: its per-cell target is valid")
for bad, why in (({"cells": {}}, "empty cells"), ({"cells": {"a b": {"beat": {"lower": "1"}}}}, "bad cell name"),
                 ({"cells": {"X": {"beat": {"lower": 1}}}}, "float in a cell's target"),
                 ({"cells": {"X": {"beat": {"lower": "1"}}}, "beat": {"lower": "1"}}, "cells mixed with a plain target")):
    try:
        pc.parse_target(bad)
        ok(False, f"target refused: {why}")
    except pc.Refused:
        ok(True, f"target refused: {why}")

# --- the format check accepts object.json and a cell
files = [("evidence/dna-codes-constant-gc-content/someone-1/" + n, 100) for n in ("run.py", "claim.json", "README.md", "object.json")]
texts = {files[0][0]: "print('[\"2\", \"2\"]')\n", files[1][0]: json.dumps({"interval": ["2", "2"], "cell": "GC(4,3,2)"}),
         files[2][0]: "EXAMPLE " * 40, files[3][0]: json.dumps(CODE)}
errs = ec.check(files, "someone", "dna-codes-constant-gc-content", read=texts.get, problem=DNA)
ok(errs == [], f"format check: object.json and a cell are accepted ({errs})")

# --- the workflows
wf = open(os.path.join(ROOT, ".github", "workflows", "check.yml"), encoding="utf-8").read()
ok('biology_verify.py "pr/$D" "base/problems/$ID.json"' in wf, "check.yml runs the trusted checker from the base branch")
ok('"checked": checked == "true"' in wf, "check.yml records checked in the verdict")
am = open(os.path.join(ROOT, ".github", "workflows", "automerge.yml"), encoding="utf-8").read()
ok('CERTIFIED_REVIEW:-}" = checked' in am and '["checked"] is True' in am, "automerge.yml: BIOLOGY_CERTIFIED_REVIEW=checked merges only checked verdicts")


# --- round 3: invited work is never red for what the checker cannot decide
TGs = dict(TG, target={"cells": {"n=16": {"beat": {"lower": "44"}}}})
rc, out = verify({"interval": ["44", "44"], "cell": "n=16"}, {"L": [0, 1], "R": [0, 1]}, TGs)
ok(rc == 3 and "does not beat" in out, "round 3: an exact claim equal to the record (gamma(16) [44, 44]) is not red, whatever its object")
MZ = problem("minimizer-density-lower-bound-dna")
cell = next(iter(MZ["target"]["cells"]))
lowb = dict(MZ, target={"cells": {cell: {"beat": {"lower": "0", "upper": "1"}}}})
rc, out = verify({"interval": ["1/2", "1"], "cell": cell}, {"bogus": 1}, lowb)
ok(rc == 3 and "not one value" in out, "round 3: a lower-bound claim on the minimizer (an interval, not the scheme's one value) goes to a maintainer before the object is read")
DNAe = dict(DNA, target={"cells": {"GC(4,3,2)": {"beat": {"lower": "1", "upper": "9"}}}})
rc, out = verify({"interval": ["0", "5"], "cell": "GC(4,3,2)"}, {"not": "a code"}, DNAe)
ok(rc == 3 and "not one value" in out, "round 3: an upper-bound claim (E(6,4) style) on a lower-bound checker is not red, even with an object it cannot read")
big = dict(CODE, words=["A" * 4] * 5000)
rc, out = verify({"interval": ["5000", "5000"], "cell": "GC(4,3,2)"}, big, SMALL)
ok(rc == 3 and "does not decide" in out, "round 3: an object larger than the checker takes (dna-codes 4096 words) is exit 3, not red")
import importlib
for fn in sorted(os.listdir(os.path.join(ROOT, "tools", "checkers"))):
    if fn.endswith(".py") and fn != "hp_2d_square_benchmark_100mers.py":
        m = importlib.import_module(fn[:-3])
        ok(issubclass(m.Beyond, m.Refused), f"round 3: {fn} has Beyond (not decided here) as a kind of Refused")
ok(bv.beats_main("7", "n=4", "lower", [(None, F(8), F(8))]) == (False, "main already has a result of at least 8 for n=4"), "round 3: a claim on main without a cell counts for every cell")
with tempfile.TemporaryDirectory() as tmp:
    try:
        bv.main_claims(tmp, "HEAD", "dna-codes-constant-gc-content"); raised = False
    except bv.MainUnreadable:
        raised = True
    ok(raised, "round 3: a failed git read of main is MainUnreadable, never 'nothing on main'")

# --- round 3, review: never red for what is not decided, and no stale or worse merge
ok(bv.beats_main("7", None, "lower", [("n=4", F(8), F(8))]) == (False, "main already has a result of at least 8"),
   "round 3: a result without a cell is compared with every claim on main, also those that name a cell")
with tempfile.TemporaryDirectory() as tmp:
    big = os.path.join(tmp, "f"); os.makedirs(big)
    json.dump({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, open(os.path.join(big, "claim.json"), "w"))
    open(os.path.join(big, "object.json"), "w").write('{"pad": "' + "x" * 600_000 + '"}')
    rc, out = bv.verify(big, SMALL)
    ok(rc == 3 and "larger than 500 KB" in out, "round 3: an object.json over 500 KB is exit 3, not red")
mzcell = next(iter(MZ["target"]["cells"]))
rc, out = verify({"interval": ["1", "1"], "cell": mzcell}, {"bogus": 1}, MZ)
ok(rc == 3 and "does not count" in out, "round 3: an exact claim outside the minimizer's inside target goes to a maintainer before its object is read")
import types
boom = types.SimpleNamespace(OBJECT="x", SIDE="lower", Refused=type("R", (Exception,), {}), derive=lambda o: 1 // 0)
real = bv.checker_for
bv.checker_for = lambda pid: boom
try:
    with tempfile.TemporaryDirectory() as d:
        json.dump({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, open(os.path.join(d, "claim.json"), "w"))
        json.dump(CODE, open(os.path.join(d, "object.json"), "w"))
        rc, out = bv.verify(d, SMALL)
finally:
    bv.checker_for = real
ok(rc == 3 and "ZeroDivisionError" in out, "round 3: a checker that stops on an error decides nothing (exit 3), never red")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, None, SMALL, raw="[" * 200000 + "]" * 200000)
ok(rc == 3 and "too deeply" in out, "round 3: an object.json nested deeper than Python reads (under 500 KB) is exit 3, not red")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, None, SMALL, raw="{not json")
ok(rc == 1 and "not valid JSON" in out, "round 3: an object.json that is not JSON stays red")
rc, out = verify({"interval": ["2", "2"], "cell": "GC(4,3,2)"}, None, SMALL, raw='{"n": ' + "9" * 5000 + "}")
ok(rc == 3 and "too long" in out, "round 3: a number of more than 4300 digits in object.json is exit 3, not red")
import max_number_of_ess as essc, ctln_target_free_clique_smallest_counterexample as ctc
for bad, mod, name in ((10 ** 30, essc.entry, "ESS entry 10^30"), ("1" * 61, essc.entry, "ESS entry of 61 digits")):
    try:
        mod(bad); kind = None
    except essc.Beyond:
        kind = "beyond"
    except essc.Refused:
        kind = "refused"
    ok(kind == "beyond", f"round 3: {name} is beyond the checker (exit 3), not red")
try:
    ctc.rat("1" * 41, "x"); kind = None
except ctc.Beyond:
    kind = "beyond"
except ctc.Refused:
    kind = "refused"
ok(kind == "beyond", "round 3: a ctln rational of more than 40 digits is beyond the checker (exit 3), not red")


print("all ok" if not FAIL else f"{FAIL} failures")
sys.exit(1 if FAIL else 0)
