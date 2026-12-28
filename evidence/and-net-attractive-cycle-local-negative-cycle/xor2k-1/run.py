"""Exact certificate for a 12-variable and-net counterexample."""

import json

# Row i gives the signed, one-based literals of f_i.
ROWS = (
    (8, -9),
    (-1, -5, 6),
    (2, -4),
    (-2, -3),
    (-2, 4, -12),
    (-5, -7),
    (5, -6),
    (-7, -10, 11),
    (-1, -8),
    (-3, -8, 9),
    (-10, -12),
    (10, -11),
)
N = len(ROWS)

# The leftmost character is x_1. Return to the first state after the last.
CYCLE = (
    "011001010010", "111001010010", "101001010010", "100001010010",
    "100101010010", "100111010010", "100110010010", "100110110010",
    "100110100010", "000110100010", "000110101010", "000110101110",
    "000110101100", "000110101101", "000100101101", "000100001101",
    "000101001101", "010101001101", "010001001101", "011001001101",
    "011001001001", "011001001000", "011001001010", "011001011010",
)

# A single colouring works on all local strongly connected components.
COLOUR = (0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1)


def require(condition, witness):
    if not condition:
        raise ValueError(witness)


def evaluate(x):
    # Integer bit j-1 represents coordinate j.
    y = 0
    for i, row in enumerate(ROWS):
        if all(((x >> (abs(a) - 1)) & 1) == (a > 0) for a in row):
            y |= 1 << i
    return y


def check_graph(x, table):
    y = table[x]
    reach = [1 << i for i in range(N)]
    arcs = []
    for j in range(N):
        changed = y ^ table[x ^ (1 << j)]
        reach[j] |= changed
        for i in range(N):
            if changed & (1 << i):
                # Both bits toggle. Their directions differ iff they start unequal.
                negative = ((x >> j) ^ (y >> i)) & 1
                arcs.append((j, i, negative))

    # Boolean transitive closure, with one bit set per reachable vertex.
    for k in range(N):
        for j in range(N):
            if reach[j] & (1 << k):
                reach[j] |= reach[k]

    for j, i, negative in arcs:
        # For j -> i the endpoints share an SCC exactly when i reaches j.
        if reach[i] & (1 << j):
            require(negative == (COLOUR[j] ^ COLOUR[i]), (x, j, i, negative))
    return len(arcs)


def main():
    require(N == len(COLOUR) == 12, "dimension")
    for row in ROWS:
        require(all(1 <= abs(a) <= N for a in row), row)
        require(len({abs(a) for a in row}) == len(row), row)
    table = [evaluate(x) for x in range(1 << N)]
    require(len(CYCLE) == len(set(CYCLE)) == 24, "cycle length or repetition")
    for s in CYCLE:
        require(len(s) == N and set(s) <= {"0", "1"}, s)
    states = [int(s[::-1], 2) for s in CYCLE]
    for x, z in zip(states, states[1:] + states[:1]):
        require((x ^ z).bit_count() == 1 and table[x] == z, (x, z, table[x]))

    total = sum(check_graph(x, table) for x in range(1 << N))
    require(total == 45056, total)
    # The universal implication has truth value zero.
    print(json.dumps({"interval": ["0", "0"]}))


if __name__ == "__main__":
    main()
