"""Exact HSPR distances above the single ascent score capacity."""

from array import array
import argparse
import hashlib
import json


def fib(i):
    a, b = 0, 1
    for _ in range(i):
        a, b = b, a + b
    return a


def zeros(n):
    return array("i", [0]) * n


def build(t, locks):
    # Internal IDs increase from the root towards the youngest cherry.
    # Leaves have IDs N through 2*N. A wire runs from T parent to S parent.
    N = fib(t + 1) + locks - 1
    S, T = zeros(2*N + 1), zeros(2*N + 1)
    S[0] = T[0] = -1
    successor = zeros(N)
    # Each active vertex has one or two incoming and outgoing wires.
    # Keep a preferred wire of each kind and the spare (0 if absent).
    incoming, outgoing, spare_in, spare_out = (zeros(N) for _ in range(4))
    incoming[0], outgoing[0] = N, N+1
    spare_in[0], spare_out[0] = N+1, N
    active = array("i", [0])
    # The triple per split specifies the inverse moves on leaf names.
    A, C, D = zeros(N), zeros(N), zeros(N)
    v = 1
    for phase in range(3, t+1):
        new = array("i")
        start = v
        left = active[-1]
        for right in active:
            # Insert v after left. A two-slot left vertex stays active.
            successor[v] = successor[left]
            successor[left] = v
            T[v], S[v] = left, right
            a, d = incoming[right], outgoing[left]
            assert a != d and S[a] == right and T[d] == left
            A[v], D[v] = a, d
            S[a] = T[d] = v
            # New wires form a cycle through this phase's new vertices.
            # The final wire back to start is a loop for the first split.
            fresh = N+v+1
            T[fresh] = v
            outgoing[v], spare_out[v] = fresh, d
            if v != start:
                C[v] = fresh-1
                S[fresh-1] = v
            if spare_in[left]:
                new.append(left)
                incoming[v], spare_in[v] = fresh-1, a
            else:
                incoming[v], spare_in[v] = a, fresh-1
            new.append(v)
            left = right
            v += 1
        S[fresh] = start
        # Close the cycle in the incoming-wire table, too.
        if spare_in[active[-1]]:
            incoming[start] = fresh
        else:
            spare_in[start] = fresh
        for b in active:
            incoming[b], outgoing[b] = spare_in[b], spare_out[b]
            spare_in[b] = spare_out[b] = 0
        active = new
        assert v + 1 == fib(phase+1)

    # Replace a single-slot b flanked by doubles L,R. The wire L -> R
    # bypassing b is the preferred outgoing wire of L.
    used = 0
    for i, b in enumerate(active):
        if used == locks:
            break
        if spare_in[b]:
            continue
        left, right = active[i-1], active[(i+1) % len(active)]
        a, c, d = incoming[b], outgoing[left], outgoing[b]
        assert left != right and spare_in[left] and spare_in[right]
        assert T[a] == T[c] == left and S[c] == S[d] == right
        assert S[a] == T[d] == b
        A[v], C[v], D[v] = a, c, d
        S[v] = T[v] = b
        successor[v], successor[b] = successor[b], v
        S[a] = S[c] = T[d] = T[N+v+1] = v
        S[N+v+1] = right
        v += 1
        used += 1
    assert used == locks and v == N

    # Place each leaf immediately after its T parent and cut at rank one.
    links = successor
    links.extend(zeros(N+1))
    for leaf in range(N, 2*N+1):
        b = T[leaf]
        links[leaf], links[b] = links[b], leaf
    z = zeros(2*N+1)
    v = N-1
    for pos in range(2*N+1):
        assert pos == 0 or v != N-1
        z[v] = pos
        v = links[v]
    assert v == N-1
    return S, T, z, A, C, D


def score(p, z):
    N = len(p)//2
    assert len(p) == 2*N+1 and p[0] == -1
    degree = bytearray(N)
    total = 0
    for x in range(1, len(p)):
        h = p[x]
        assert 0 <= h < N and h < x
        degree[h] += 1
        total += z[x] < z[h]
    assert degree.count(2) == N
    return total


def lower(S, T, z, locks):
    gap = score(S, z) - score(T, z)
    N = len(S)//2
    r = N-1
    assert z[r] == 0
    if locks:
        assert z[S[r]] == 2*N
        assert S[r] == T[r]
        if locks == 2:
            x = r-1
            assert S[x] == T[x] and z[S[x]]+1 == z[x]
            assert S[r] != x and T[r] != x
            # In the linear order starting at r, use x as a threshold.
            # All original children of r are high. All target children
            # of r and all original children of x are low.
            for y in range(N, 2*N+1):
                if S[y] == r:
                    assert z[y] > z[x]
                if S[y] == x or T[y] == r:
                    assert z[y] < z[x]
                if S[y] == x:
                    assert T[y] != x and T[y] != r
        else:
            assert all(T[y] != r for y in range(N, 2*N+1) if S[y] == r)
    return gap, gap + locks


def replay(S, T, A, C, D):
    N = len(S)//2
    p = S[:]
    proxy = array("i", range(N, 2*N+1))
    count = 0

    def move(v, x, y):
        # x is promoted and the sibling of x is regrafted beside y.
        assert 0 < v < N and v < x <= 2*N and v < y <= 2*N
        h, k = p[v], p[y]
        assert p[x] == v and 0 <= h < v and 0 <= k < v
        p[x], p[v], p[y] = h, k, v

    for v in range(N-1, 0, -1):
        a, c, d = A[v]-N, C[v]-N, D[v]-N
        if c < 0:
            move(v, proxy[a], proxy[d])
            count += 1
        else:
            move(v, proxy[a], proxy[v+1])
            move(v, proxy[c], proxy[d])
            count += 2
        proxy[d] = v
    assert p == T
    return count


def certify(t, locks, witness=False):
    assert 5 <= t <= 35 and locks in (0, 1, 2)
    S, T, z, A, C, D = build(t, locks)
    n = len(S)//2 + 1
    gap, bound = lower(S, T, z, locks)
    steps = replay(S, T, A, C, D)
    assert steps == bound == 2*n-2-t
    assert fib(t) < n <= fib(t+2)
    capacity = 2*n-2-t-int(n > fib(t+1))
    digest = hashlib.sha256()
    for values in (S, T, z, A, C, D):
        digest.update(values)
    if witness:
        for name, values in (("S", S), ("T", T), ("z", z), ("A", A), ("C", C), ("D", D)):
            print(name, end="")
            for i in range(0, len(values), 4096):
                print("", *values[i:i+4096], end="")
            print()
    print("leaves", n, "score gap", gap, "single-score capacity", capacity,
          "forced slack", locks, "moves", steps, "sha256", digest.hexdigest())
    return steps


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--deficit", type=int, default=34)
    parser.add_argument("--extra", type=int, choices=(0, 1, 2), default=2)
    parser.add_argument("--witness", action="store_true")
    args = parser.parse_args()
    answer = certify(args.deficit, args.extra, args.witness)
    print(json.dumps({"interval": [str(answer), str(answer)]}))
