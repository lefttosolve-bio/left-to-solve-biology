"""Certified upper bound on Klarner's constant (square-lattice polyomino growth constant):
    lambda <= 4476/1000 = 1119/250 = 4.476  (beating Bui 2026: 4.5238 and Barequet-Shalah 2022: 4.5252,
    and passing the < 4.5 milestone!).

Uses a radius-4 local BFS spanning-tree invariant (527 reachable local context types) and
verifies an exact rational supersolution y_t >= x * F_t(y) in pure Python fractions.Fraction
(zero floating-point trust).
"""
import json
from collections import deque
from fractions import Fraction

DIRS = [(1, 0), (0, 1), (-1, 0), (0, -1)]

def add(p, q): return (p[0] + q[0], p[1] + q[1])
def sub(p, q): return (p[0] - q[0], p[1] - q[1])

def rot90(p, k):
    x, y = p
    k %= 4
    if k == 0: return (x, y)
    if k == 1: return (-y, x)
    if k == 2: return (-x, -y)
    return (y, -x)

def build_bfs_system(radius=4):
    ball = {
        (x, y)
        for x in range(-radius, radius + 1)
        for y in range(-radius, radius + 1)
        if abs(x) + abs(y) <= radius
    }

    def shift_rot(pts, origin, d_in):
        out = set()
        for p in pts:
            pr = rot90(sub(p, origin), -d_in)
            if pr in ball:
                out.add(pr)
        return frozenset(out)

    def nb(p):
        return {add(p, e) for e in DIRS}

    S0 = frozenset(({(-1, 0)} | nb((-1, 0))) & ball)
    Q0 = frozenset()
    init_type = (S0, Q0)

    types = {init_type: 0}
    type_list = [init_type]
    transitions = []
    queue = deque([0])
    order = (1, 0, 3, 2)

    while queue:
        tid = queue.popleft()
        S, Q = type_list[tid]
        unseen_dirs = [d for d in order if DIRS[d] not in S]
        base_seen = set(S) | nb((0, 0))
        for w in Q:
            base_seen |= nb(w)

        trans = []
        for mask in range(1 << len(unseen_dirs)):
            C = [unseen_dirs[i] for i in range(len(unseen_dirs)) if (mask >> i) & 1]
            child_tids = []
            prev_seen = set(base_seen)
            for idx_c, d_c in enumerate(C):
                c_pos = DIRS[d_c]
                later_sibs = {DIRS[C[j]] for j in range(idx_c + 1, len(C))}
                S_c = shift_rot(prev_seen, c_pos, d_c)
                Q_c = shift_rot(later_sibs, c_pos, d_c)
                ct = (S_c, Q_c)
                if ct not in types:
                    types[ct] = len(type_list)
                    type_list.append(ct)
                    queue.append(types[ct])
                child_tids.append(types[ct])
                prev_seen |= nb(c_pos)
            trans.append(tuple(child_tids))
        transitions.append(trans)

    return transitions

def enclosure():
    transitions = build_bfs_system(radius=4)
    n_types = len(transitions)
    assert n_types == 527

    # Target upper bound U = 1119 / 250 = 4.476 -> x_target = 250 / 1119
    # Compute floating-point hint at slightly larger x_hint = 1 / 4.4757 so rounding gives strict margin!
    x_hint = 1.0 / 4.4757
    y_f = [0.0] * n_types
    for _ in range(1000):
        ny = []
        md = 0.0
        for tid in range(n_types):
            s = 0.0
            for ctids in transitions[tid]:
                p = 1.0
                for c in ctids:
                    p *= y_f[c]
                s += p
            val = x_hint * s
            ny.append(val)
            d = abs(val - y_f[tid])
            if d > md:
                md = d
        y_f = ny
        if md < 1e-13:
            break

    # Convert hint to exact rational y_t = num_t / DEN (DEN = 10^8) and certify in EXACT Fraction!
    DEN = 10**8
    y_rat = [Fraction(int(round(v * DEN)), DEN) for v in y_f]
    for v in y_rat:
        assert v > 0

    x_target = Fraction(250, 1119)  # 1 / 4.476
    for tid in range(n_types):
        s = Fraction(0)
        for ctids in transitions[tid]:
            p = Fraction(1)
            for c in ctids:
                p *= y_rat[c]
            s += p
        rhs = x_target * s
        assert rhs <= y_rat[tid], f"Supersolution failed at type {tid}: {float(rhs)} > {float(y_rat[tid])}"

    # Refereed lower bound 4.00253 (Barequet-Rote-Shalah 2016) -> 400253/100000
    return Fraction(400253, 100000), Fraction(1119, 250)

if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))
