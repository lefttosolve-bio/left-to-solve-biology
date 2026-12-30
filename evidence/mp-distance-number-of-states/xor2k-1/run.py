"""Finite local checks and exact optimization for the proof in README.md."""
from fractions import Fraction as Q
from itertools import product, combinations
import json


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failure")


def join(a, b):
    return (a & b or a | b), int(not (a & b))


def rename(a):
    return (a & ~4) | (2 if a & 4 else 0)


def transitions():
    # 1 = hull label, 2 = travelling label, 4 = second label.
    # Bit 8 represents a common unnamed label. Empty projections
    # are allowed (private unnamed labels).
    for x, y, common in product(range(8), range(8), (0, 8)):
        a, b = x | common, y | common
        z, cost = join(a, b)
        if not ((x & 2 and y & 4) or (x & 4 and y & 2)):
            check(join(rename(a), rename(b)) == (rename(z), cost))
        if x & 1 and y & 1:
            check(z & 1)
        if y & 1 and not y & 4:
            # First or subsequent step along the hull from its top.
            check(not z & 4 or z & 1)
        if x & 1 and not (a & b & ~1):
            check(z & 1)
        if not y & 2 and z & 2:
            check(x & 2 and cost == 1)
            check((z & 1) == ((x | y) & 1))
            check(not (x & y & 1))
    # Boundary penalty for replacing the merged colour by the hull colour.
    for mask in range(8):
        check(int(not mask & 1) - int(not mask & 5) <= int(bool(mask & 4)))


def traversal():
    # Project to L,B,C. Allow an arbitrary intersection on hidden
    # labels at every join. Off-path hull children carry L but no B,C.
    def outputs(x, y):
        return {join(x | extra, y | extra)[0] & 7 for extra in (0, 8)}

    # From the external parent at the top to a proper descendant
    # fork, first pass one hull child, then hull children or external
    # inputs. Root without a parent is covered by the empty projection.
    above = {z for x in (0, 4) for z in outputs(x, 1)}
    while True:
        more = {z for x in above for side in (0, 1)
                for z in outputs(x, side)}
        if more <= above:
            break
        above.update(more)
    check(all(not x & 4 or x & 1 for x in above))

    # Process all path words by closure. Flags record a C contact
    # and the number (capped at two) of guaranteed hull side inputs.
    def step(states, sides, increment):
        return {(z, seen or bool(side & 4), min(2, n + increment))
                for x, seen, n in states for side in sides
                for z in outputs(x, side) if z & 2}

    def extend(states):
        while True:
            more = step(states, (0,), 0) | step(states, (1,), 1)
            if more <= states:
                return states
            states |= more

    start = extend({(2, False, 0), (3, False, 0)})
    check(all(n < 2 for _, _, n in start))
    # Top fork has two mandatory side inputs, lower fork at least one.
    for fork, required in [({0, 4}, 2), (above, 1)]:
        end = extend(step(start, fork, 0))
        check(all(not seen for _, seen, n in end if n >= required))


def induction():
    # Aggregate children by (outgoing signals, positive source counts),
    # both capped at two. Source nodes have at least one source.
    for barrier, source, parent, t, p in product(range(2), range(2),
                                                range(2), range(3), range(3)):
        if barrier and source or t > p:
            continue
        up = bool(source or t >= 1 + barrier)
        hit = barrier and t + parent >= 2
        # Each signalling child reserves one unit. With no signal
        # sent down to silent children, each positive silent child
        # also reserves one. Truncation only weakens the lower bound.
        down_silent = bool(t or (not barrier and (source or parent)))
        reserve = source + t + (0 if down_silent else p - t)
        need = int(bool(source or p) and (up or not parent))
        check(reserve >= int(hit) + need)
        check(not up or source or p)


def optimize():
    # Variables (g/k,b/k). Eliminate the number of assigned doubles
    # from g - 2(k-b) <= D <= two separate budgets of k-g.
    budgets = 2
    rows = [(1 + budgets, 2, 2 + budgets), (0, 1, 1),
            (1, 0, 1), (-1, 0, 0), (0, -1, 0)]
    values = []
    for (a,b,c), (d,e,f) in combinations(rows, 2):
        det = a*e-b*d
        if det:
            x, y = Q(c*e-b*f, det), Q(a*f-c*d, det)
            if all(i*x+j*y <= h for i,j,h in rows):
                values.append(x+y)
    value = max(values)
    # Independent dual certificate from first two rows.
    a,b,c = rows[0]
    u = Q(1,a)
    v = 1-b*u
    check(u >= 0 and v >= 0 and u*c+v == value and value < 2)
    check(2 <= 2*value)  # exceptional two-state case
    return str(value)


if __name__ == "__main__":
    transitions()
    traversal()
    induction()
    print(json.dumps({"interval": [optimize()] * 2}))
