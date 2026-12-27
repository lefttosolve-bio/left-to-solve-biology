"""An AND-net with a unique, exponentially long attractive cycle.

Positive and negative literal numbers use one-based coordinates.
The truth indicator tested by the contract is 0 for a counterexample.
"""
from collections import Counter, deque
import json


def check(test, message):
    if not test:
        raise AssertionError(message)


# Ports 1 and 2 are the held input and observed output. Only 3..12 are
# allocated on extension. Pairs in order are A, B, L, C, D in the README.
MODULE = (
    (), (-9, -10),
    (-1, -6, 7), (-1, -5, 8),
    (1, -3, 11), (1, -4, 12),
    (-5, -8), (-6, -7),
    (-8, 11, -12), (-7, -11, 12),
    (-4, -12), (-3, -11),
)
EVENTS = (
    1, -3, 5, -7, 8, -9, 2,
    -1, -5, 4, -11, 12, 10, -2,
    1, -4, 6, -8, 7, -10, 2,
    -1, -6, 3, -12, 11, 9, -2,
)


def seed():
    """The sparse member of woud420's family in PR 318, based on PR 56."""
    def v(i, j):
        return 3 * (i % 4) + 1 + j

    rows, events = [], []
    for i in range(4):
        rows.extend((
            (-v(i+2, 1), -v(i+2, 2)),
            (v(i, 0), -v(i+1, 2), -v(i+2, 1)),
            (v(i, 1), -v(i+2, 0)),
        ))
        events.extend((v(i, 0), v(i, 1), -v(i+2, 0),
                       v(i, 2), -v(i-1, 1), -v(i-1, 2)))
    return rows, events, 3


def extend(rows, events, p):
    """Read input as NOT p. Inline the output wherever the old rows read NOT p."""
    n = len(rows)
    check(events.count(p) == events.count(-p) == 1, "port frequency")
    check(all(p not in r for r in rows) and -p not in rows[p-1], "port fan-out")

    def translate(v):
        if abs(v) == 1:
            return -p * v
        check(abs(v) > 2, "output must not feed the module")
        return (n + abs(v) - 2) * (1 if v > 0 else -1)

    factors = tuple(map(translate, MODULE[1]))
    grown = [tuple(t for v in r for t in (factors if v == -p else (v,)))
             for r in rows]
    grown.extend(tuple(map(translate, r)) for r in MODULE[2:])

    start = events.index(-p)
    rotated = events[start:] + events[:start]
    word = []
    k = 0
    for event in rotated * 2:
        word.append(event)
        if abs(event) == p:
            check(translate(EVENTS[k]) == event, "input event")
            k += 1
            while abs(EVENTS[k]) != 2:
                word.append(translate(EVENTS[k]))
                k += 1
            k += 1  # The output is a formula, so its marker costs no step.
    check(k == len(EVENTS), "unconsumed port event")
    return grown, word, translate(3)


def delay(rows, events, p):
    """Copy p through a new coordinate, redirecting every use of p."""
    q = len(rows) + 1

    def redirect(v):
        return (q if v > 0 else -q) if abs(v) == p else v

    grown = [tuple(map(redirect, r)) for r in rows] + [(p,)]
    word = []
    for v in events:
        word.append(v)
        if abs(v) == p:
            word.append(redirect(v))
    return grown, word, q


def compile_map(rows):
    masks = []
    for row in rows:
        check(all(1 <= abs(v) <= len(rows) for v in row), "bad literal")
        check(len(set(map(abs, row))) == len(row), "repeated variable")
        masks.append((sum(1 << (v-1) for v in row if v > 0),
                      sum(1 << (-v-1) for v in row if v < 0)))

    def evaluate(x):
        return sum(1 << i for i, (a, b) in enumerate(masks)
                   if x & a == a and x & b == 0)

    return evaluate


def orbit(rows, events, held=False):
    evaluate = compile_map(rows)
    # On a periodic word the last event at each bit fixes the initial value.
    last = {abs(t): t > 0 for t in events}
    check(set(last) == set(range(1, len(rows)+1)), "inactive variable")
    x = sum(1 << (i-1) for i in last if last[i])
    states = []
    for event in events:
        bit = 1 << (abs(event)-1)
        check(bool(x & bit) == (event < 0), "wrong flip direction")
        y = x ^ bit
        mask = ~1 if held else -1
        check((evaluate(x) ^ y) & mask == 0, "additional or missing update")
        states.append(x)
        x = y
    check(x == states[0] and len(set(states)) == len(states), "not a simple cycle")
    return states


def reachability(rows, destinations, held=False):
    """Reverse BFS on all single-coordinate updates, freezing bit 1 if held."""
    evaluate = compile_map(rows)
    size = 1 << len(rows)
    predecessors = [[] for _ in range(size)]
    fixed = set()
    for x in range(size):
        diff = (x ^ evaluate(x)) & (~1 if held else -1)
        if not diff:
            fixed.add(x)
        while diff:
            b = diff & -diff
            predecessors[x ^ b].append(x)
            diff -= b
    check(fixed == (set(destinations) if held else set()), "unexpected fixed states")
    distance = {x: 0 for x in destinations}
    queue = deque(destinations)
    while queue:
        x = queue.popleft()
        for y in predecessors[x]:
            if y not in distance:
                distance[y] = distance[x] + 1
                queue.append(y)
    check(len(distance) == size, "state outside the backward reachable set")
    return max(distance.values())


def signed_closure(rows):
    """Bits of Python integers represent independent local graphs.

    Bit x is reserved for state x in every table. The matrix indices are
    zero-based, with row = source and column = target.
    """
    n = len(rows)
    size = 1 << n
    full = (1 << size) - 1
    truth = {}
    for j in range(n):
        width = 1 << j
        column = ((1 << width) - 1) << width
        while 2 * width < size:
            width *= 2
            column |= column << width
        truth[j+1] = column
        truth[-j-1] = full ^ column

    pos = [[0] * n for _ in rows]
    neg = [[0] * n for _ in rows]
    for i, row in enumerate(rows):
        for j in row:
            active = full
            for v in row:
                if v != j:
                    active &= truth[v]
            (pos if j > 0 else neg)[abs(j)-1][i] = active
    del truth

    # An odd diagonal entry already proves failure. Without one, passing
    # through k multiple times adds no new sign at any individual state.
    for k in range(n):
        for i in range(n):
            a, b = pos[i][k], neg[i][k]
            if not (a or b):
                continue
            for j in range(n):
                c, d = pos[k][j], neg[k][j]
                if c or d:
                    pos[i][j] |= (a & c) | (b & d)
                    neg[i][j] |= (a & d) | (b & c)
    return pos, neg


def local_test(rows, held=False):
    pos, neg = signed_closure(rows)
    n = len(rows)
    check(all(neg[i][i] == 0 for i in range(n)), "local negative closed walk")
    # In every SCC and for every root, the two root-to-member signs are disjoint.
    for i in range(n):
        for j in range(n):
            check(pos[i][j] & neg[i][j] & (pos[j][i] | neg[j][i]) == 0,
                  "SCC sign inconsistency")
    if held:
        check(neg[0][1] == 0, "negative input-to-output path")
        print("Positive input-to-output reachability in", pos[0][1].bit_count(), "states")
    print("All", 1 << n, "local graphs checked at dimension", n)


# Rotated from darbybailey's 12-letter prefix in desk note 4343.
SEED_SCHEDULE = (10, 11, 12, 4, 12, 7, 8, 9, 1, 5, 6, 2)
# Recursively insert the child schedule immediately after the only A_0 update.
MODULE_SCHEDULE = (5, 7, 4, 11, 6, 8, 3, 12, 11, 5, 7, 10, 8, 9)


def update(f, x, v):
    """An update attempt can be idle if the bit already agrees."""
    return x ^ ((f(x) ^ x) & (1 << (v - 1)))


def check_schedules(stable):
    rows, word, p = seed()
    check(p not in SEED_SCHEDULE, "seed must keep its port fixed")
    cycle = set(orbit(rows, word))
    f = compile_map(rows)
    for x in range(1 << len(rows)):
        y = x
        for v in SEED_SCHEDULE:
            y = update(f, y, v)
        check(y in cycle, "seed schedule")

    # Before A_0 is written, a child might report an arbitrary stale value
    # in place of NOT A_0. The first B_0 update is the only such read.
    f = compile_map(MODULE)
    cut = MODULE_SCHEDULE.index(3)
    check(MODULE_SCHEDULE.count(3) == 1, "one A_0 write")
    reads = [v for v in MODULE_SCHEDULE[:cut] if -3 in MODULE[v-1]]
    check(reads == [5] and MODULE_SCHEDULE[0] == 5, "stale read locations")
    check(all(3 not in row for row in MODULE), "A_0 polarity")
    internal = {x & ~2 for x in stable}
    for x in range(1 << len(MODULE)):
        for stale in (0, 1):
            # Only the value read for A_0 changes, not the actual A_0 bit.
            viewed = (x & ~4) | (stale << 2)
            y = (x & ~16) | (f(viewed) & 16)
            for v in MODULE_SCHEDULE[1:]:
                y = update(f, y, v)
            check(y & ~2 in internal, "module schedule")


def main():
    # Non-vacuous controls for a mixed-sign 2-cycle and a negative self-loop.
    check(signed_closure([(-2,), (1,)])[1][0][0] == 15, "negative 2-cycle control")
    check(signed_closure([(-1,)])[1][0][0] == 3, "negative loop control")
    check(signed_closure([(-2,), (-1,)])[1][0][0] == 0, "positive 2-cycle control")

    phases = orbit(MODULE, EVENTS, held=True)
    check(all(EVENTS[i] == (1 if i % 14 == 0 else -1)
              and EVENTS[i+6] == 2 * EVENTS[i]
              and all(abs(t) >= 3 for t in EVENTS[i+1:i+6])
              for i in range(0, 28, 7)), "phase format")
    stable = phases[::7]
    check(all((x & 1) == ((x >> 1) & 1) for x in stable), "stable port mismatch")
    check(reachability(MODULE, stable, held=True) == 8, "held distance")
    print("Held module equilibria", stable)
    local_test(MODULE, held=True)
    check_schedules(stable)
    print('Checked the seed schedule and both stale input cases of the module schedule')

    rows, events, p = seed()
    for r in range(7):
        path = orbit(rows, events)
        check(len(rows) == 12 + 10*r and len(path) == 44*(1 << r)-20, "family size")
        check(max(map(len, rows)) <= 4, "in-degree")
        uses = Counter(abs(v) for row in rows for v in row)
        check(max(uses.values()) <= 4, "out-degree")
        if r == 0:
            check(reachability(rows, path) == 6, "seed distance")
        if r == 1:
            print("22-coordinate rows", rows)
            print("68 distinct states in cyclic order", path)
        if r <= 1:
            local_test(rows)
        print("Orbit checked", len(rows), len(path))
        if r <= 2:
            padded = rows, events, 3
            for s in range(1, 10):
                padded = delay(*padded)
                extra = orbit(*padded[:2])
                check(len(extra) == (44+2*s)*(1 << r)-20, "padded period")
        rows, events, p = extend(rows, events, p)
    print(json.dumps({"interval": ["0", "0"]}))


if __name__ == "__main__":
    main()
