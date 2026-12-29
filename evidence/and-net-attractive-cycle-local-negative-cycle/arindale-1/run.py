"""Two-input AND-net counterexample. Run with Python 3.12, standard library only."""
import json
from collections import Counter


# Bits 4*i + (0,1,2,3) are (x_i, y_i, a_i, b_i), least significant bit first.
# The four groups of eight steps are rotations of the first by whole blocks.
ORBIT = (
    0x100F, 0x101F, 0x103F, 0x107F, 0x007F, 0x00FF, 0x00FD, 0x00F9,
    0x00F1, 0x01F1, 0x03F1, 0x07F1, 0x07F0, 0x0FF0, 0x0FD0, 0x0F90,
    0x0F10, 0x1F10, 0x3F10, 0x7F10, 0x7F00, 0xFF00, 0xFD00, 0xF900,
    0xF100, 0xF101, 0xF103, 0xF107, 0xF007, 0xF00F, 0xD00F, 0x900F,
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rules():
    """Each row is (positive input indices, negative input indices)."""
    rows = []
    for i in range(4):
        here, ahead, opposite = 4*i, 4*((i+1) % 4), 4*((i+2) % 4)
        rows.extend([
            ((), (opposite+2, opposite+3)),     # x
            ((here,), (ahead+3,)),             # y
            ((here+1,), (opposite+2,)),        # a
            ((here+2,), (opposite,)),          # b
        ])
    return rows


def truth_table(rows):
    n = len(rows)
    masks = []
    outgoing = Counter()
    for pos, neg in rows:
        sources = pos + neg
        require(len(sources) == len(set(sources)) == 2, "need two distinct inputs")
        require(all(0 <= j < n for j in sources), "bad input index")
        outgoing.update(sources)
        masks.append((sum(1 << j for j in pos), sum(1 << j for j in neg)))
    require(max(outgoing.values()) == 3, "unexpected maximum outdegree")
    return [sum(1 << i for i, (p, q) in enumerate(masks)
                if state & p == p and state & q == 0)
            for state in range(1 << n)]


def check_orbit(table, n):
    require(len(ORBIT) == len(set(ORBIT)) == 32, "repeated or missing state")
    flips = Counter()
    for state, target in zip(ORBIT, ORBIT[1:] + ORBIT[:1]):
        require(0 <= state < len(table), "state outside the cube")
        require(table[state] == target, f"wrong successor at {state:#06x}")
        delta = state ^ target
        require(delta.bit_count() == 1, f"not one unstable bit at {state:#06x}")
        flips[delta.bit_length() - 1] += 1
    require(all(flips[j] == 2 for j in range(n)), "not all coordinates move twice")


def local_graph(table, state, n):
    """For each input compare the outputs at bit=0 and bit=1 directly."""
    graph = [[] for _ in range(n)]
    for j in range(n):
        low, high = table[state & ~(1 << j)], table[state | (1 << j)]
        changed = low ^ high
        while changed:
            flag = changed & -changed
            changed -= flag
            # A changed output has negative sign precisely for a 1 -> 0 drop.
            graph[j].append((flag.bit_length() - 1, bool(low & flag)))
    return graph


def balanced_components(graph):
    """Compute reachability, then solve the sign constraints inside each SCC."""
    n = len(graph)
    reach = [1 << i for i in range(n)]
    for i, edges in enumerate(graph):
        for j, _ in edges:
            reach[i] |= 1 << j
    for k in range(n):
        via = 1 << k
        for i in range(n):
            if reach[i] & via:
                reach[i] |= reach[k]

    color = [None] * n
    for root in range(n):
        if color[root] is not None:
            continue
        color[root] = False
        stack = [root]
        while stack:
            i = stack.pop()
            for j, negative in graph[i]:
                if not (reach[j] & (1 << i)):  # no return path, different SCCs
                    continue
                want = color[i] ^ negative
                if color[j] is None:
                    color[j] = want
                    stack.append(j)
                elif color[j] != want:
                    return False
    return True


def controls():
    require(not balanced_components([[(0, True)]]), "missed negative loop")
    require(not balanced_components([[(1, True)], [(2, False)], [(0, False)]]),
            "missed a three-cycle with one negative arc")
    require(balanced_components([[(1, True)], [(0, True)]]), "even parity")
    require(balanced_components([[(1, False), (2, True)], [(2, False)], []]),
            "a directed acyclic graph has no cycles")
    # Two-bit signed permutation (not a candidate): f(u,v) = (not v, u).
    for state in range(4):
        graph = local_graph([1, 3, 0, 2], state, 2)
        require(graph == [[(1, False)], [(0, True)]], "incorrect difference signs")
        require(not balanced_components(graph), "missed signed permutation cycle")


def main():
    controls()
    rows = rules()
    require(len(rows) == 16, "wrong dimension")
    table = truth_table(rows)
    check_orbit(table, len(rows))
    for state, successor in enumerate(table):
        require(successor != state, f"fixed point at {state:#06x}")
        require(balanced_components(local_graph(table, state, len(rows))),
                f"unbalanced component at {state:#06x}")
    print(f"{len(ORBIT)} distinct one-flip states, two flips per coordinate")
    print(f"{len(table)} local graphs checked, no negative cycles, no fixed points")
    # Truth indicator of the universal implication. One counterexample suffices.
    print(json.dumps({"interval": ["0", "0"]}))


if __name__ == "__main__":
    main()
