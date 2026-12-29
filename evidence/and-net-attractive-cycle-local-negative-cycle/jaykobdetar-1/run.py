"""Exact checker for a counterexample in finite signed Boolean dynamics."""
import json

N = 12
CYCLE = [57, 59, 123, 115, 243, 227, 195, 199, 455, 454, 966, 902,
         774, 782, 1806, 1804, 3852, 3596, 3084, 3085, 3101, 3097,
         3129, 2105]


def pins():
    """Vertices 0..3 = x_i, 4+2i = a_i, 5+2i = b_i, subscripts mod 4."""
    literal_sets = [None] * N
    for i in range(4):
        j, k = (i + 1) % 4, (i + 2) % 4
        ak, bk = 4 + 2*k, 5 + 2*k
        literal_sets[i] = ((), (ak, bk))
        literal_sets[4 + 2*i] = ((i,), (5 + 2*j, ak, bk))
        literal_sets[5 + 2*i] = ((i, 4 + 2*i), (k, ak, bk))
    for p, m in literal_sets:
        assert len(set(p + m)) == len(p) + len(m)
        assert all(0 <= j < N for j in p + m)
    return [(sum(1 << j for j in p), sum(1 << j for j in m))
            for p, m in literal_sets]


def local_graph(f, x, n):
    """Edge j->i has bit sign 1 precisely for opposing finite differences."""
    adj = [[] for _ in range(n)]
    for j in range(n):
        flip_j = x ^ (1 << j)
        changes = f[x] ^ f[flip_j]
        while changes:
            bit = changes & -changes
            changes ^= bit
            i = bit.bit_length() - 1
            dx = (flip_j >> j & 1) - (x >> j & 1)
            df = (f[flip_j] >> i & 1) - (f[x] >> i & 1)
            assert abs(dx) == abs(df) == 1
            adj[j].append((i, int(df != dx)))
    return adj


def negative_cycle(adj):
    """A negative closed walk exists iff a negative directed simple cycle exists."""
    n = len(adj)
    for a in range(n):
        todo = [(a, 0)]
        seen = set(todo)
        while todo:
            i, p = todo.pop()
            for j, sign in adj[i]:
                q = p ^ sign
                if j == a and q:
                    return True
                key = (j, q)
                if key not in seen:
                    seen.add(key)
                    todo.append(key)
    return False


def main():
    assert negative_cycle([[(0, 1)]])
    assert negative_cycle([[(1, 1)], [(2, 0)], [(0, 0)]])
    assert not negative_cycle([[(1, 1)], [(2, 1)], [(0, 0)]])
    assert not negative_cycle([[(1, 1)], []])

    pc = pins()
    f = [sum(1 << i for i, (p, m) in enumerate(pc) if x & p == p and not x & m)
         for x in range(1 << N)]
    assert len(CYCLE) == len(set(CYCLE)) == 24
    for x, y in zip(CYCLE, CYCLE[1:] + CYCLE[:1]):
        assert 0 <= x < 1 << N
        assert (x ^ y).bit_count() == 1
        assert f[x] == y

    # Also check every state, not merely the cycle's states.
    for x in range(1 << N):
        assert not negative_cycle(local_graph(f, x, N)), x
    n_fixed = sum(x == y for x, y in enumerate(f))
    print(f"Verified attractive cycle of length {len(CYCLE)}; "
          f"no local negative cycle over {len(f)} states; fixed points: {n_fixed}")

    # Boolean indicator of the universal implication in the question:
    # 0 = false (the checked example refutes it), 1 = true.
    print(json.dumps({"interval": ["0", "0"]}))


if __name__ == "__main__":
    main()
