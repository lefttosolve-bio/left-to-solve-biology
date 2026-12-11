"""Exact HSPR distance of a thirteen-leaf pair."""
import json

# Packed bidirectional search adapted from TheBeems, biology PR #232.
# The literal path is checked independently using cluster-history moves.

def encode(clusters):
    n = len(clusters) + 1
    active = {i: 1 << i for i in range(n)}
    code = 0
    for rank, cluster in enumerate(clusters, n):
        children = [v for v, mask in active.items() if mask & cluster == mask]
        if len(children) != 2 or (active[children[0]] | active[children[1]]) != cluster:
            raise ValueError('invalid ranked tree')
        for child in children:
            code |= rank << (5 * child)
            del active[child]
        active[rank] = cluster
    if active != {2 * n - 2: (1 << n) - 1}:
        raise ValueError('invalid root cluster')
    return code


def parent_array(code, root):
    return [(code >> (5 * v)) & 31 for v in range(root)]


def moves(code, parent, low, high):
    if low > high:
        return
    children = [[] for _ in range(len(parent) + 1)]
    for v, p in enumerate(parent):
        children[p].append(v)
    for rank in range(low, high + 1):
        grafts = [v for v in range(rank) if parent[v] > rank]
        for other in children[rank]:
            promoted = code + ((parent[rank] - rank) << (5 * other))
            for graft in grafts:
                neighbor = promoted + ((parent[graft] - parent[rank]) << (5 * rank))
                neighbor += (rank - parent[graft]) << (5 * graft)
                yield neighbor, rank


def orbit_key(code, swaps):
    for a, b in swaps:
        first, second = (code >> a) & 31, (code >> b) & 31
        if first > second:
            code += ((first - second) << b) - ((first - second) << a)
    return code


def reverse_ball(source_parent, target, n, root, swaps, depth_limit):
    target = orbit_key(target, swaps)
    seen = {target: root - 1}
    layer = seen.copy()
    sizes = [1]
    for _ in range(depth_limit):
        following = {}
        for code, last in layer.items():
            parent = parent_array(code, root)
            low = n
            for i in range(root - 1, n, -1):
                if parent[i] != source_parent[i]:
                    low = i
                    break
            for neighbor, rank in moves(code, parent, low, last):
                key = orbit_key(neighbor, swaps)
                if rank > seen.get(key, -1):
                    seen[key] = rank
                    following[key] = rank
        layer = following
        sizes.append(len(seen))
    return seen, sizes


def first_intersection(source, target_clusters, reverse, n, root, swaps, depth_limit):
    if source in reverse:
        return 0, [1]
    seen = {source: n}
    layer = seen.copy()
    sizes = [1]
    for depth in range(1, depth_limit + 1):
        following = {}
        for code, last in layer.items():
            parent = parent_array(code, root)
            clusters = [1 << v for v in range(n)] + [0] * (root - n + 1)
            for v, p in enumerate(parent):
                clusters[p] |= clusters[v]
            high = n
            while high < root - 1 and clusters[high] == target_clusters[high - n]:
                high += 1
            for neighbor, rank in moves(code, parent, last, high):
                previous = seen.get(neighbor)
                if previous is None and orbit_key(neighbor, swaps) in reverse:
                    return depth, sizes
                if previous is None or rank < previous:
                    seen[neighbor] = rank
                    following[neighbor] = rank
        layer = following
        sizes.append(len(seen))
    return None, sizes


def check(source, target, forward_depth, reverse_depth):
    n = len(source) + 1
    root = 2 * n - 2
    source_code, target_code = encode(source), encode(target)
    source_parent = parent_array(source_code, root)
    swaps = [(5 * a, 5 * b) for a in range(n) for b in range(a + 1, n)
             if source_parent[a] == source_parent[b]]
    reverse, reverse_sizes = reverse_ball(source_parent, target_code, n, root, swaps, reverse_depth)
    meeting, forward_sizes = first_intersection(source_code, target, reverse, n, root, swaps,
                                               forward_depth)
    return meeting, forward_sizes, reverse_sizes


def history_from_clusters(clusters):
    active = {1 << i for i in range(len(clusters) + 1)}
    history = []
    for cluster in clusters:
        a, b = sorted(mask for mask in active if mask & cluster == mask)
        assert a | b == cluster
        active.difference_update((a, b))
        active.add(cluster)
        history.append((a, b))
    return tuple(history)


def ranked_moves(history, n, lo, hi):
    active = {1 << j for j in range(n)}
    for index, (a, b) in enumerate(history[:-1]):
        if index > hi:
            return
        if index >= lo:
            for kept, released in ((a, b), (b, a)):
                for graft in active - {a, b}:
                    remap = {a | b: released, graft: kept | graft}
                    new = [*history[:index], tuple(sorted((kept, graft)))]
                    for x, y in history[index + 1:]:
                        xx, yy = remap.get(x, x), remap.get(y, y)
                        new.append(tuple(sorted((xx, yy))))
                        remap[x | y] = xx | yy
                    yield tuple(new), index
        active.difference_update((a, b))
        active.add(a | b)


PATH = """0014 0414 0300 0003 041c 0c1c 1020 00c0 0303 1c3c 03c3 1fff
0024 0410 0300 0003 0418 0c18 1024 00c0 0303 1c3c 03c3 1fff
0021 0410 0300 0023 0418 0c18 1004 00c0 0323 1c1c 03e3 1fff
0009 0410 0300 0022 0419 0c19 1004 00c0 0322 1c1d 03e2 1fff
1008 0410 0300 0022 0411 0c11 100c 00c0 0322 1c1d 03e2 1fff
1020 0410 0300 1022 0411 0c11 000c 00c0 1322 0c1d 13e2 1fff
1020 0402 0300 1422 0011 0811 000c 00c0 1722 081d 17e2 1fff
1020 0802 0300 1420 0011 0813 000c 00c0 1720 081f 17e0 1fff
1020 0808 0300 1420 0011 0013 080c 00c0 1720 081f 17e0 1fff
1020 0808 0180 1420 0011 0013 080c 01c0 1620 081f 17e0 1fff
1020 0808 00c0 1420 0011 0013 080c 01c0 1620 081f 17e0 1fff
1020 0808 00c0 1420 0210 0003 080c 01c0 1630 080f 17f0 1fff
1020 0808 00c0 1420 0300 0003 080c 03c0 1430 080f 17f0 1fff
1020 0808 00c0 1420 0300 0003 080c 0b0c 1430 0b0f 14f0 1fff
1020 0808 00c0 1420 0300 0003 080c 081c 1c3c 0303 1cfc 1fff
1020 0808 00c0 1420 0300 0003 080c 081c 08dc 0303 1cfc 1fff
1020 0808 00c0 1420 0300 0003 080c 081c 08dc 08df 1cff 1fff"""


def main():
    if not __debug__:
        raise RuntimeError('The certificate needs assertions enabled')
    path = [tuple(int(mask, 16) for mask in row.split()) for row in PATH.splitlines()]
    n = 13
    assert len(path) == 17 and all(len(tree) == n-1 for tree in path)
    histories = [history_from_clusters(tree) for tree in path]
    for a, b in zip(histories, histories[1:]):
        assert b in {moved for moved, _ in ranked_moves(a, n, 0, n-3)}
    meeting, forward, backward = check(path[0], path[-1], 7, 8)
    assert meeting is None
    assert forward == [1, 23, 245, 2540, 24229, 198249, 1380812, 7988687]
    assert backward == [1, 7, 44, 215, 860, 3241, 13554, 66025, 322847]
    print(json.dumps({'interval': ['16', '16']}))


if __name__ == '__main__':
    main()
