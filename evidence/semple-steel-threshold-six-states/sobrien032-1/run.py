"""Construct optimal six-state characters for unrooted binary trees."""

import argparse
import base64
from collections import defaultdict
from array import array
from bisect import bisect_left
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
import json
import lzma
from math import comb
import struct
import sys
import zlib


def check(condition, message):
    if not condition:
        raise ValueError(message)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def split_sizes(n, balanced=True):
    cap = n // 2 if balanced else (n - 1) // 2
    for a in range(1, n // 3 + 1):
        for b in range(max(a, n - a - cap), (n - a) // 2 + 1):
            yield a, b, n - a - b


def small_shapes(limit):
    # A leaf is (). Internal nodes are unordered pairs in the order below.
    trees = [()]
    levels = [[], [0]]
    for n in range(2, limit + 1):
        ids = []
        for a in range(1, n // 2 + 1):
            for x in levels[a]:
                for y in levels[n - a]:
                    if x <= y:
                        ids.append(len(trees))
                        trees.append((trees[x], trees[y]))
        levels.append(ids)
    return trees, levels


def leaf_count(tree):
    return 1 if not tree else sum(leaf_count(child) for child in tree)


class Geometry:
    """A central vertex with ordered branches. Number leaves and stems in preorder."""

    def __init__(self, branches):
        self.adj = [[]]
        self.leaves = []
        self.paths = []
        self.edges = []
        self.ends = []

        def visit(tree, parent, path):
            node = len(self.adj)
            self.adj.append([parent])
            self.adj[parent].append(node)
            if tree:
                path |= 1 << len(self.edges)
                self.edges.append((parent, node))
                for child in tree:
                    visit(child, node, path)
            else:
                self.leaves.append(node)
                self.paths.append(path)

        for branch in branches:
            visit(branch, 0, 0)
            self.ends.append(len(self.leaves))

    def partitions(self, colors, k):
        check(len(colors) == len(self.edges), "wrong number of edge colours")
        cuts = [0] * k
        for i, color in enumerate(colors):
            check(0 <= color < k, "invalid edge colour")
            cuts[color] |= 1 << i
        result = []
        for cut in cuts:
            blocks = {}
            for i, path in enumerate(self.paths):
                # The deepest deleted edge on a root-to-tip path identifies its component.
                key = (path & cut).bit_length()
                blocks[key] = blocks.get(key, 0) | (1 << i)
            result.append(tuple(blocks.values()))
        return result

    def proper(self, colors, k):
        check(len(colors) == len(self.edges), "wrong colouring length")
        incident = [0] * len(self.adj)
        for (v, w), c in zip(self.edges, colors):
            check(0 <= c < k, "invalid colour")
            flag = 1 << c
            check(not (incident[v] | incident[w]) & flag, "adjacent cuts of one colour")
            incident[v] |= flag
            incident[w] |= flag


def count_displays(parts, n):
    """Count binary displays, saturating at two. Root at leaf n-1."""
    full = (1 << n) - 1
    available = [[s for s in blocks if s.bit_count() >= 2] for blocks in parts]
    layers = [[], [(1 << i, 1) for i in range(n - 1)]]
    for size in range(2, n):
        counts = {}
        for left_size in range(1, size // 2 + 1):
            right_size = size - left_size
            for left, nl in layers[left_size]:
                for right, nr in layers[right_size]:
                    if left & right or (left_size == right_size and left >= right):
                        continue
                    clade = left | right
                    if clade not in counts:
                        other = full ^ clade
                        allowed = all(sum(bool(s & clade and s & other) for s in row) <= 1
                                      for row in available)
                        counts[clade] = 0 if allowed else -1
                    if 0 <= counts[clade] < 2:
                        counts[clade] = min(2, counts[clade] + nl * nr)
        layers.append([(s, v) for s, v in counts.items() if v > 0])
    return counts.get((1 << (n - 1)) - 1, 0)


def verify_arm(tree, colors, left, right, order, k):
    if not tree:
        check(not colors and left == right == 0 and not order, "bad leaf arm")
        return (0,) * k
    # The centre is a temporary exterior leaf, at label m.
    g = Geometry([tree])
    g.proper(colors, k)
    m = len(g.leaves)
    boundary = leaf_count(tree[0])
    check(0 <= left < m and 0 <= right < m and (left < boundary) != (right < boundary),
          "the two tips must straddle the branch root")
    check(sorted(order) == [i for i in range(m) if i not in (left, right)], "bad removal order")
    root = colors[0]
    sides = [{colors[e] for e in bits(g.paths[i] & ~1)} for i in (left, right)]
    check(all(root not in side for side in sides), "blocked stem quartet")
    g.leaves.append(0)
    g.paths.append(0)
    parts = g.partitions(colors, k)
    adj = [set(ns) for ns in g.adj]
    labels = {v: 1 << i for i, v in enumerate(g.leaves)}

    def leaves_beyond(v, previous):
        if v in labels:
            return labels[v]
        return sum(leaves_beyond(w, v) for w in adj[v] if w != previous)

    for x in order:
        tip = g.leaves[x]
        parent, = adj[tip]
        a, b = adj[parent] - {tip}
        for u, opposite in ((a, b), (b, a)):
            if u in labels:
                continue
            j, l = adj[u] - {parent}
            far = leaves_beyond(opposite, parent)
            w1, w2 = leaves_beyond(j, u), leaves_beyond(l, u)
            check(any(any(s & (1 << x) and s & far and
                              any(t != s and t & w1 and t & w2 for t in row)
                          for s in row) for row in parts), "missing forcing quartet")
        adj[a].remove(parent)
        adj[b].remove(parent)
        adj[a].add(b)
        adj[b].add(a)
    return tuple(8 * colors.count(c) + 4 * (c == root) +
                 2 * (c in sides[0]) + (c in sides[1]) for c in range(k))


def permutation(xs, k):
    return sorted(xs) == list(range(k))


def permute_values(values, mapping):
    return tuple(mapping[c] for c in values)


def verify_join_profiles(profiles, maps):
    k = len(profiles[0])
    placed = []
    for profile, mapping in zip(profiles, maps):
        check(permutation(mapping, k), "bad permutation at the centre")
        ordered = [0] * k
        for local, target in enumerate(mapping):
            ordered[target] = profile[local]
        root, left, right = (sum(1 << c for c, v in enumerate(ordered) if v & flag)
                             for flag in (4, 2, 1))
        placed.append((ordered, root, left | root, right | root, root | (left & right)))
    check(all(sum(row[0][c] // 8 for row in placed) <= 5 for c in range(k)), "colour capacity")
    check(all(not placed[i][4] & placed[j][4] for i, j in ((0, 1), (0, 2), (1, 2))),
          "insufficient exterior access")
    check(any(not (placed[i][t] & (placed[(i+1)%3][1] | placed[(i+2)%3][1]))
              for i in range(3) for t in (2, 3)), "central quartet order")


@lru_cache(None)
def placements(profile):
    k = len(profile)
    seen, choices = set(), []
    for mapping in permutations(range(k)):
        ordered = [0] * k
        for i, j in enumerate(mapping):
            ordered[j] = profile[i]
        row = tuple(ordered)
        if row in seen:
            continue
        seen.add(row)
        r, x, y = (sum(1 << i for i, v in enumerate(row) if v & flag)
                   for flag in (4, 2, 1))
        load = sum((v // 8) << (5*i) for i, v in enumerate(row))
        choices.append((mapping, r, x | r, y | r, r | (x & y), load))
    return choices


@lru_cache(None)
def central_match(a, b, c):
    k = len(a)
    ident, ra, xa, ya, ma, la = placements(a)[0]
    bias = sum(10 << (5*i) for i in range(k))
    high = sum(16 << (5*i) for i in range(k))
    # With at most five cuts per arm and colour, a field plus bias is at most 25.
    cp = placements(c)
    for mbp, rb, xb, yb, mb, lb in placements(b):
        if ma & mb:
            continue
        for mcp, rc, xc, yc, mc, lc in cp:
            if mc & (ma | mb) or (la + lb + lc + bias) & high:
                continue
            if all(path & (r1 | r2) for paths, r1, r2 in
                   (((xa, ya), rb, rc), ((xb, yb), ra, rc), ((xc, yc), ra, rb))
                   for path in paths):
                continue
            ans = (ident, mbp, mcp)
            verify_join_profiles((a, b, c), ans)
            return ans
    return None


def recursive_profile(a, b, rule, k):
    ai, bi, pa, pb, root, abit, bbit, swap = rule
    check(permutation(pa, k) and permutation(pb, k) and 0 <= root < k and
          abit in (1, 2) and bbit in (1, 2) and swap in (0, 1), "invalid branch recipe")
    rows = [0] * k
    stems, paths = [], []
    for sig, mapping, selected in ((a, pa, abit), (b, pb, bbit)):
        stem = path = 0
        for local, global_color in enumerate(mapping):
            v = sig[local]
            rows[global_color] += 8 * (v // 8)
            if v & 4:
                stem |= 1 << global_color
            if v & (4 | selected):
                path |= 1 << global_color
        stems.append(stem)
        paths.append(path)
    check(not ((paths[0] | paths[1]) & (1 << root) or stems[0] & paths[1] or stems[1] & paths[0]),
          "blocked recursive quartet")
    rows[root] += 12
    first, second = paths[::-1] if swap else paths
    for c in bits(first):
        rows[c] |= 2
    for c in bits(second):
        rows[c] |= 1
    check(max(rows) // 8 <= 5, "overloaded branch")
    return tuple(rows)


class SmallPalette:
    def __init__(self, k, data):
        self.k = k
        self.menus = defaultdict(dict)
        self.transitions = {}
        self.members = defaultdict(list)
        self.bases = {}
        self.direct = {}
        self.top = {}
        if k == 4:
            arms, exceptions = data
            trees, levels = small_shapes(11)
            check(len(arms) == len(trees), "incomplete base catalogue")
            self.trees = trees
            for size, ids in enumerate(levels):
                for i in ids:
                    tag, entries = arms[i]
                    profiles, colorings = [], []
                    for text, x, y, order in entries:
                        colors = tuple(map(int, text))
                        profiles.append(verify_arm(trees[i], colors, x, y, order, k))
                        colorings.append(colors)
                    self.set_menu(size, tag, tuple(profiles))
                    self.members[size, tag].append(i)
                    self.bases[trees[i]] = (i, (size, tag), colorings)
            for ids, colors in exceptions:
                g = Geometry([trees[i] for i in ids])
                g.proper(colors, k)
                parts = g.partitions(colors, k)
                check(all(len(row) <= 6 for row in parts) and count_displays(parts, len(g.leaves)) == 1,
                      "direct witness failed")
                self.direct[tuple(ids)] = tuple(colors)
        else:
            self.set_menu(1, 0, ((0,) * k,))
            for m, layer in enumerate(data, 2):
                entries = iter(layer)
                for a in range(1, m // 2 + 1):
                    b = m - a
                    for ia, ma in sorted(self.menus[a].items()):
                        for ib, mb in sorted(self.menus[b].items()):
                            if a == b and ia > ib:
                                continue
                            tag, rules = next(entries)
                            profiles = []
                            for rule in rules:
                                i, j = rule[:2]
                                check(0 <= i < len(ma) and 0 <= j < len(mb), "absent child profile")
                                profiles.append(recursive_profile(ma[i], mb[j], rule, k))
                            self.set_menu(m, tag, tuple(profiles))
                            self.transitions[(a, ia), (b, ib)] = (tag, rules)
                check(next(entries, None) is None, "extra branch recipe")

    def set_menu(self, size, tag, profiles):
        check(profiles and self.menus[size].setdefault(tag, profiles) == profiles,
              "inconsistent branch class")

    def verify_size(self, n):
        check(all(self.menus.get(s) for s in range(1, n//2+1)), "missing rooted size")
        for sizes in split_sizes(n):
            for tags in product(*(self.menus[s] for s in sizes)):
                key = tuple(zip(sizes, tags))
                if tuple(sorted(key)) != key:
                    continue
                menus = [self.menus[s][t] for s, t in key]
                for indices in product(*(range(len(m)) for m in menus)):
                    assignment = central_match(*(m[j] for m, j in zip(menus, indices)))
                    if assignment:
                        self.top[key] = (indices, assignment)
                        break
                else:
                    check(self.k == 4 and all(tuple(sorted(ids)) in self.direct
                          for ids in product(*(self.members[q] for q in key))), "uncovered centre")

    @lru_cache(None)
    def describe(self, tree):
        if self.k == 4:
            i, tag, colorings = self.bases[tree]
            return tag, colorings, i
        if not tree:
            return (1, 0), [()], 0
        sides = [self.describe(child) for child in tree]
        swap = sides[1][0] < sides[0][0]
        a, b = sides[::-1] if swap else sides
        tag, rules = self.transitions[a[0], b[0]]
        out = []
        for i, j, pa, pb, root, *_ in rules:
            left = permute_values(a[1][i], pa)
            right = permute_values(b[1][j], pb)
            out.append((root,) + (right + left if swap else left + right))
        return (a[0][0] + b[0][0], tag), out, 0

    def color_arms(self, branches):
        arms = [self.describe(b) for b in branches]
        indices = sorted(range(3), key=lambda i: arms[i][0])
        key = tuple(arms[i][0] for i in indices)
        if key not in self.top:
            indices.sort(key=lambda i: arms[i][2])
            answer = self.direct[tuple(arms[i][2] for i in indices)]
            offset, output = 0, [()] * 3
            for i in indices:
                length = arms[i][0][0] - 1
                output[i] = answer[offset:offset + length]
                offset += length
            return sum(output, ())
        choices, maps = self.top[key]
        out = [()] * 3
        for i, choice, mapping in zip(indices, choices, maps):
            out[i] = permute_values(arms[i][1][choice], mapping)
        return sum(out, ())


@lru_cache(maxsize=16000)
def high_layouts(k, counts):
    """Deal excess units consecutively around k slots, in each possible arm order."""
    full = (1 << k) - 1
    layouts = []
    for order in permutations(range(3)):
        masks = [0] * 3
        pos = 0
        for i in order:
            run = ((1 << counts[i]) - 1) << pos
            masks[i] = (run | (run >> k)) & full
            pos = (pos + counts[i]) % k
        row = tuple(masks)
        if row not in layouts:
            layouts.append(row)
    return layouts


def distinct_slots(demands, k):
    # First try the most constrained requests. Complete a failed greedy
    # assignment by ordinary augmenting paths in the bipartite slot graph.
    requests = sorted((mask.bit_count()-count, mask, count, arm)
                      for arm, count, mask in demands if count)
    if requests and requests[0][0] < 0:
        return None
    assigned = [0] * 3
    used = 0
    for _, mask, count, arm in requests:
        options = mask & ~used
        if options.bit_count() < count:
            break
        for _ in range(count):
            bit = options & -options
            assigned[arm] |= bit
            used |= bit
            options ^= bit
    else:
        return tuple(assigned)

    options, arms = [], []
    for _, mask, count, arm in requests:
        options.extend([mask] * count)
        arms.extend([arm] * count)
    owner = [-1] * k

    def augment(i):
        nonlocal seen
        choices = options[i] & ~seen
        while choices:
            bit = choices & -choices
            j = bit.bit_length() - 1
            seen |= bit
            if owner[j] == -1 or augment(owner[j]):
                owner[j] = i
                return True
            choices &= ~seen
        return False

    for i in range(len(arms)):
        seen = 0
        if not augment(i):
            return None
    assigned = [0] * 3
    for j, i in enumerate(owner):
        if i != -1:
            assigned[arms[i]] |= 1 << j
    return tuple(assigned)


@lru_cache(maxsize=160000)
def slot_recipe(k, highs, lengths, marked_high):
    full = (1 << k) - 1
    for heavy in high_layouts(k, highs):
        demands = []
        for i in range(3):
            demands.append((i, marked_high[i], heavy[i]))
            demands.append((i, lengths[i] - marked_high[i], full ^ heavy[i]))
        marks = distinct_slots(demands, k)
        if marks is not None:
            check(not (marks[0] & marks[1] or marks[0] & marks[2] or marks[1] & marks[2])
                  and all(m.bit_count() == d and (m & h).bit_count() == u
                          for m, h, d, u in zip(marks, heavy, lengths, marked_high)),
                  "incorrect slot matching")
            return heavy, marks
    raise ValueError(("uncovered slot request", k, highs, lengths, marked_high))


@lru_cache(maxsize=80000)
def map_slots(k, old_high, old_marks, new_high, new_marks):
    # Unmarked colours with the same load are interchangeable. Preserve
    # that load and each marked colour's status when relabelling a branch.
    full = (1 << k) - 1
    mapping = [-1] * k
    for a, b in ((old_high, new_high), (full ^ old_high, full ^ new_high)):
        for x, y in ((old_marks, new_marks), (full ^ old_marks, full ^ new_marks)):
            for i, j in zip(bits(a & x), bits(b & y), strict=True):
                mapping[i] = j
    check(permutation(mapping, k), "incomplete slot permutation")
    return tuple(mapping)


class BalancedPalette:
    """Each arm offers a single distinguished tip. Its two retained paths meet only in its stem colour."""
    def __init__(self, k, largest):
        self.k = k
        # Each row is (length of distinguished path, high-load colours on
        # that path, indicator that the stem is high). A leaf has no stem.
        self.types = {1: {(0, 0, 0)}}
        self.path_types = {1: {(0, 0)}}
        self.stem_types = {1: {0}}
        for m in range(2, largest // 2 + 1):
            tags = set()
            parent_high = (1 << ((m - 1) % k)) - 1
            for a in range(1, m // 2 + 1):
                b = m - a
                highs = ((a-1) % k, (b-1) % k, 1)
                for da, ua in self.path_types[a]:
                    for db, ub in self.path_types[b]:
                        _, marks = slot_recipe(k, highs, (da, db, 1), (ua, ub, 1))
                        path = marks[2] | marks[int(db < da)]
                        tags.add((path.bit_count(), (path & parent_high).bit_count(),
                                  int(bool(marks[2] & parent_high))))
            self.types[m] = tags
            self.path_types[m] = {(d, u) for d, u, _ in tags}
            self.stem_types[m] = {s for _, _, s in tags}

    def verify_size(self, n):
        k = self.k
        for a, b, c in split_sizes(n):
            highs = ((a-1) % k, (b-1) % k, (c-1) % k)
            for d, u in self.path_types[a]:
                for rb in self.stem_types[b]:
                    for rc in self.stem_types[c]:
                        # Arm a is last in the central core. Protect its tip
                        # from both other stems and put those stems in different slots.
                        slot_recipe(k, highs, (d, int(b>1), int(c>1)), (u, rb, rc))

    @lru_cache(None)
    def describe(self, tree):
        if not tree:
            return 1, (), 0, 0, 0
        k = self.k
        children = [self.describe(t) for t in tree]
        reverse = children[1][0] < children[0][0]
        a, b = children[::-1] if reverse else children
        m = a[0] + b[0]
        hs = ((a[0]-1) % k, (b[0]-1) % k, 1)
        lengths = (a[3].bit_count(), b[3].bit_count(), 1)
        us = ((a[2] & a[3]).bit_count(), (b[2] & b[3]).bit_count(), 1)
        heavy, marks = slot_recipe(k, hs, lengths, us)
        out = []
        for child, high, mark in zip((a, b), heavy[:2], marks[:2]):
            mapping = map_slots(k, child[2], child[3], high, mark)
            out.append(permute_values(child[1], mapping))
        p = marks[2].bit_length() - 1
        colors = (p,) + sum(out[::-1] if reverse else out, ())
        path = marks[2] | marks[int(lengths[1] < lengths[0])]
        return m, colors, (1 << ((m-1) % k)) - 1, path, marks[2]

    def color_arms(self, branches):
        k = self.k
        arms = [self.describe(t) for t in branches]
        order = sorted(range(3), key=lambda i: arms[i][0])
        a, b, c = (arms[i] for i in order)
        protected = (a[3], b[4], c[4])
        hs = tuple((arm[0]-1) % k for arm in (a, b, c))
        ds = tuple(m.bit_count() for m in protected)
        us = tuple((m & arm[2]).bit_count() for arm, m in zip((a,b,c), protected))
        heavy, marks = slot_recipe(k, hs, ds, us)
        out = [()] * 3
        for i, old, new_high, new_marks in zip(order, protected, heavy, marks):
            arm = arms[i]
            mapping = map_slots(k, arm[2], old, new_high, new_marks)
            out[i] = permute_values(arm[1], mapping)
        return sum(out, ())


class Packing:
    """Degree bounds for the graph in which each required fork is a clique."""
    def __init__(self, largest):
        limit = largest // 2
        depth = [0] * (limit + 1)
        exposed = [0] * (limit + 1)
        inside = [0] * (limit + 1)
        self.bounds = [0] * (limit + 1)
        max_exposed = max_inside = 0
        for m in range(2, limit + 1):
            depth[m] = m.bit_length() - 1
            for a in range(1, m//2 + 1):
                b = m-a
                root = depth[a] + depth[b]
                left = exposed[a] + 1 + depth[b] if a > 1 else 0
                right = exposed[b] + 1 + depth[a] if b > 1 else 0
                exposed[m] = max(exposed[m], root, left)
                inside[m] = max(inside[m], root, left, right, inside[a], inside[b])
            max_exposed = max(max_exposed, exposed[m])
            max_inside = max(max_inside, inside[m])
            self.bounds[m] = max(max_inside, max_exposed + 2 * depth[m])

    def verify_size(self, n):
        check(n-3 > 5 + 9*self.bounds[n//2], "swap bound too small")

    def color_arms(self, branches):
        adj = []
        def clique(mask):
            for i in bits(mask):
                adj[i] |= mask ^ (1 << i)
        def arm(t):
            if not t:
                return 1, 0
            p = 1 << len(adj)
            adj.append(0)
            a, x = arm(t[0])
            b, y = arm(t[1])
            clique(p | x | y)
            return a + b, p | (x if a <= b else y)
        centre = 0
        for t in branches:
            centre |= arm(t)[1]
        clique(centre)
        m = len(adj)
        check(max(map(int.bit_count, adj)) <= self.bounds[(m+3)//2], "degree exceeded bound")
        full = (1 << m) - 1
        colors = [i//5 for i in range(m)]
        groups = []
        for i in range(0, m, 5):
            groups.append((31 << i) & full)
        for u, neighbors in enumerate(adj):
            old = colors[u]
            if not neighbors & groups[old]:
                continue
            forbidden = groups[old]
            for v in bits(neighbors):
                forbidden |= groups[colors[v]]
            for v in bits(groups[old] ^ (1 << u)):
                forbidden |= adj[v]
            allowed = full ^ forbidden
            check(allowed, "no improving swap")
            w = (allowed & -allowed).bit_length() - 1
            new = colors[w]
            change = (1 << u) | (1 << w)
            groups[old] ^= change
            groups[new] ^= change
            colors[u], colors[w] = new, old
        check(all(not ns & groups[colors[i]] for i, ns in enumerate(adj)), "colour conflict")
        return tuple(colors)


SMALL_LIMIT = 33
PACKING_START = 400
COMPACT_LIMIT = 902
LITERAL_LIMIT = 343
# Replaced by the packer with checked candidate data for four to six colours.
LOW_DATA = "c-pO9S&}Qct=)^i^+Aw?q*}|3-v2gUDLG*{AhQ&&9d@`&-~@u0f&BOH-@o+u_wRrId!*n0{QK|spGW&k`uvIXpQ!&Wt3T%c*YfCpC-L|E`8#R&(g)PX9Fnh}GOeHTqv+X6pYAhCPDnYGu~~kIIqUUn%Hr4Z`@39mjxB9$9y5~|n?IOoGxuLh`?cit>u2WvD{p6het!L(mnJr!54G)UV>wX~0QJG<Tn0cLEop!<mY92Z1Ay!22RDG922hBSS|UGc$4?p%pD8XJjAKX~tu^vGMhAGw89IQ%Bgq-cS|Te%uO+xGQ5HZNRQ3DczQ*fe_6cG5@q{qH6d~sMK(K?!4QF+%^*f8Ym|vJ&8cbj7TIumLkEGATYb`U+wN&mGIL>9xZeZHE_ArJNCQNQv7Uyz!9_ONUt~|~~H}*_7_B`1EWsM&KEJNRyr!EWgS?dI2?!CcW+quY;<hjxYW}GV>&Q<K$^XFOq?x&8mJ`il@p^^t3etvK3kzg^OLv<$olysQ=yBMtZ{n$RA1@?Tr?tsM)?Q=-AsA3)Cjr?+80oHc*y0d7#u;yNFDucwwNfAO6SUV|t<G)b$q#v*voRrr|{Y(GAm8{U)z&O|&$;+DW0)vgqI)E*TEvH2r(b~OzP@)#C7v1{VsHjD+B{h5e1snXD<Yi@tUIjKT>i{+`%Y*%1f&}}V^9fEWz&;@F2K0E@lP>uy5dxTDnP6L<S=4Mdz#{HiF2Xcqi5Tp-EO7){2oZ~x!Dz;v`q>s(mUmjg5zJe-0T%Iguqa^f;-u;U8n6p(AC_9|157)xby;aY8x|R5%BLc^rI(nWqngV?V1q)$WjPu2J6FS7T_*)%$bzj0XpitYt5~$nWiD&-kg6$!jGQ%Ki$y16Y*1E<8VT5JfDeOCT_%^0W*oi2589@+aY4QwZwv|M#1Hn8BEphrtD`r2StCWx`B@!8!qvI69}Ag=9xBf6+0?Z<`Lllr%-~aEiPzbi&RL?fKiAotIB=^E-BX<XBjwHNxgCCJ-|IFlXK47$0&?8u88Tu@>W;EJQCYfK0NGAd+L?~4w>e+&ZDx6!Wp|rd-lm6aT*aO}nA4nnsB8PPf1rLkgL&K4e-G8U)w}I;-jI96bIvO7-O-YR9QO_(2h~-1@8>zkD|R#wR}UfG>K8lz;Pks!{Lz9^$?I*7d*7a@=vT~+gG~zAzv9am(5X(`CgKdgw+<+orGgzmu2*azf59wgSc1dPiC-}(YnM8b$~^mc#rf9iW6oD}?{oFeL6qLLd&LG4%-LpSyZYyT#@R{JQZcJrNJ&e4m~+rlQL6O?+3ecO9Ry`@GH36QKo*B{I$69R8!d^|o0LIw+SQTo1+Q*o@q%o3#PaM)kxqtxvOGJ6yu1MB>`I5XXMgIm`#C?V@}(=Qvp2}6S^c8C?mvXGIL&v|6vV1;v%q`5Btq8s1apo%%JM`{0D0;DVxQwSG35Q#i#xmbC|-Bew6&~n(?eby<fCn8eVY)nkXqfzVoOWY3+`mGglvAPBzYZu-iL(jNcx?VyhfdrXTKOo`HCH6(-p~U)XCyAU!1ned%t9irq9oT(na%RwMw}9htHGOsMD=iT;O}ZXrAr8d&tWP?p`s2*U{y>dBu26^okv?TN0L}W~Ge50J5D3Kz`OXb2`g08M!HLv(5O_(HbeW=jsMBoOAG+mybNPJIY$C6vk!%DfN(am=hbY*Bup4$xms+K8<|OTB{UuRt&i~7`Z#T9{lHyc<BtU50?k8_@cTC@&h%_?_WoM#jnqa8sz($ksa0b)r-|sQ^f0D14~`^{LE@2c8%(IK{mZAD=p}QAd)IIrAO=+Xdx~Q{eJvJ(A2@z+>s}tOA(rW#J&^kO}OUnXp=kHK!crp_VI?$m!3}+C&&lU7$zy`h7$~ZZN=a_@^8dAK|YQP`ig{DoHU7uFgO%-ee>SeafJX9Wq(R!eKl{NzMa^QashrY4sISme=btGNW{$p=+eA2Gpssq{tc`#ee+Ls^WMt)+&ZGc0sVA0zv$$tZXWOClEVrogI-_ml;-9yCewBUpfBJ8=%nM%afs_ahe@S4go|-E`d%ib;t&Yh&mDQEdW6aC1be6&uJel7D-Pl3Zm&T?4?4NK@5lqD-+Wed;=N!oP9SuMlLr0r(AVu-obV;@>V`vP!y&9!Omm2AI7HcUh-^3no;#Dioyb3TB{zf|A{&oE+X<yq{LO>8OM93WC)od|IYc%b0@I0|d(8ZHH~#?^4og9UP10BQ=5xU`_=Imq1g;eg?&q$CLm;l1W_krXNn-e*!U-EXanQj|urISIbF`8{6o+uoms}_cdT|IpcYE_1I`WljZRY7D3BpOr`jnA(Rlnkw;t)vgl+>7n#R)eJ!p}V=2^$W9F_;U|9)S*_-h6R4&;F&QT(Az|^^+uIgXa*QSAEn1yOW_qFw{(M>JW#U_iv}+ygQbK9$RnT{L*;~)K4a~(jhzzN{xe+4w0Rw_oPF3exkDNj1FO-4?2W_KIjmB?wt-{=T2qOiPs@KG}?(vuMww=C5iUdUp7ggLp=Y06XdmTaVo4syx=LRWN=F4=O6Z^zj+9K&><`|-btJJg?5rX4F=Gi3)-EueY^qmN){!+HQgy?P{DA`a%1i&UZGD(j%%Wwh{Q<4H4DVI-N|!u9}eZE)P3G9`s?Xia)`?*Kk(vTgVDb`^v^Z(8$eTuv~{N`mE^SEpQ(F8oy}lyXn1dz8g`u!*u^+bblW$xnLCOs<*sU4UjdFTwVOfq<!iGON?y7Kr<~kp<D1#;WCNWGzzK$qaALeI6Z)2KM(tZ`y-}15K`#z*2Re?cb-ik3TPY4<V{4H|B!X@X8Qnadd)>U%tKhyv-;9mljoU$9IRt&}q-S|qy~^*TY<x4q+foEoU4EY{OeOTHa_!#IiPe<i*kdHqHqb`*fxemb8fGQP#y698a()Ay3y`jF2;H(#Jx+|xoxC-=vC!8k9loO&Dmo?1X;O1XdX+!rvb;9FnYEMam<QiXNGEZuR&$7rZzk<LA`!IY5F6jjhGL_5u;$-)Zr;z`X7&+e?LVo;H)Es7+N!HY<3P}U?kGZ?dy3>N)^IvRvd}bwQ3P}d1uc9t#ps%N?x9x|qif>1Ewt7l&`$Izr4HetQ}#G9Ny*!t#Lz>MXq-Uk5GN?&E-iG8lc7VT+d4!68i)0tEDpg)n+bh0d}Ho7vafx3KE9JT9Kz}l3^lw+hbRHG^yEkmfi%3FunzIu>Y7%EfOE^}n~CoL43-4rJ1wV@4OKO=>Z$F5PJBLt)|9lasd536^`BJ3A;8=p=x&o##~})M4MVzC#~})MY0W31ck-NBj48ZJ$-hyS#gN6`hi6j%C$yhC%HYs%=VjtM8E71__tsIB@Pbz8l}iU`?UhT%xuZ-G=^3ujE9Y;%RcckGBcuAYXeY}nmsAO^)YdET%H<Di^9f&ZBa1tei}JP<k^v{VpdUKM@DwL=^&CGjl}ayP-)s5sM;jF}aH5QPQCxQM0=w5X>#Ofo!|59D(xP$!Wg5I*-mVJ0i}qCyImCiv;Ow1|>ms3-cM(AkU4PA8yU*x}r0w*lyaY7L`RTH`W1}Y$_1)y=Uj!D-^!j(`M#b6AExdHBJR~hAAt4*3@8qd)l3iKmrQLKn#2_Y<fM<tXbZF%)y$;YL_7Fj5@{tg@ZxN?r=!K5yBmpn9;x9vmQ*%o%bW(i=E@eCy8;)D)Sv()D6|~x2om~@#0+1(?z8>ScMV&5!)14bSlCwebWqb)%FkHRw$qFRgwbx(JfB$|JgxBMzT>cKaNTyr{6<z;ZuB_8E*g=D)_YLq5<*fnr#(*LR@E-^K&}KmU|7D)xr{EKp_GAz|KC>Gz_jC=Zw}y}$!Z(KKjlq+zA*uhH*jRZz@0~?%t-M~}40_)~K_lET=;t01)JpI4#h{<(J>047{k*;z^u9GH&3pPKxRB^*(sv&-38IavUyb5hqe$;CpguW@6f!=eA_4?EoY&RHy}lgx{&L*UU7RRfM#Oj=_w&4qO*8KG<+%43<LZ&Kr9MY7qxjaSEGVqr=5Hh@tR7jM*rB-bdgOBPxc8Uie(vH#k2|otaNJFfM~V~G+f2`od*5W1^8WZMZp2@4BmR;b@t53)zvM>zB{$+Pxe<TKjrdD$#NTnFA9A-o;PtCh6!tsH-nt*vR#LZcjeC7L?)~MspIhV9?S00XTfaT-=Xn>KX58z`aqnB>7KhItg}=(x@`O~Q7qrs$1L(f1>@A#dfLub$#CQnFA$((q-k73wKV+InYltTF%~|BuG?m{T^uC7zd6AmFH%L$`DdN66=;wJ4cWQe-uWtsuZw!)%uofvAQxsJ@n{+c|QjoJsZx7;IgGg=fNUK^JXK$Nsw>R(BS*L#(_Wo|z&s}s#ES{(~8us(Ni$^`|_1&=dpNDx{RgaSreY%$CxccQd{%+icDkWc&uhZK+dffPTkC(dL=XTs?pUbah_sPL}L)Lf4S$CpkIS#I8$Ccq!ZsVNxm8Ww~;#7|-f&8Ya@g>E9N+7`jd}lu;lHqVjM_-Ag_>Dn)YY?gJ0ess*Qfn=dEDyFPk&U?Htzqx)hW*?{hdLYJj(3LrJn!OBq91X`Tf^Re9)@N6(gKpOa>SUJe%+vnk3hcP8pdA@3#oVwOX~Gk@cKz;`U{r=-rz5Q@7Sy8^@l?`ld0(S-yFoZ24%H9gEv1&tI8F<{>}FEu-A9P-ro)Txr+`p%)I`)!+xH3@hH)6U;pi4?_0x)xHtd$*QmuSy4kYE#PsV1%^iZ*e|s3;99GmOLn@XUgjAo|y?&b56DSuEM|SUjGoqh~JqOqhlAF^Q{KGK*YM8<x9!83PvZE+HiiA&fjd}vSH^HsReO>Sq;5{7Csr`xYz8Tc7>xuAwdl-K;%-|gj(=Yi6@GeJ5F}W6d{Tc7CFYx~Q4)3q;@c#M^@2~Ih{`v~<?}_&Xzut-THZJ?{Ju!c4OyA#+yJ6|U{`^0+zct2WAZ*5r7)J_Jr=-|`UaAcO5-1on)}n9LqVLwqU!aikcQ`EHoU43yt{OV3*N{Q<Vi?0=$f}lBJS`SaQvi=OvJ5}!v%MffY>dFI_72asbhYIhovZ!0O=bg(Hks2`o6PjpCUbV1q#2wc6JiysmG3rL|GvqVxpk$xU7uDO^EOUiyWMb&oY`&|ntFQP9=d)1=L3C>8_=J<JdRLp&Q@@H!8V*U*ehZBBK>H64NYifvDeX_`2%~EzHfHXuC{tuajtRE4YS$L*aBI7&N?6R0Sh!{u8-31tS<}CH3(qrwO)E%1luUBcI*~Q3j$W0+fu^JOusS@#U1BPH~HE{2{6{q6|7G;DACZ?mR?(_CZK@Y{RrK~N^6gjrW8Kax*b3N_0Nf|xk%47c2}n}4B(sEjO~jwjhfO`F5q`3DI@iwf{5ZrfvcG@&plE*W9lcl?z@dx_iSd&bC0Q)kf<5Wsmn|?9xPA23u?EL=lYIv6ip1qTK`kDEKi@&yAXG}dBfmUP8?0%vVXg|?UBTc)l+1}@6pg2p*{B7Uw2NL#)piolOs+Hx!W9y#(?c~WmXrn{OcTH;1TeQIm<;$Wx!^S%`xLedw51_D<;9=6?KrDG0k^IYh67f4H}|Jozx5Wy1J1%u}H2fXP0<n$ycc3yiOnBH6KYz>#xU43xVw++}B*!h-|5LzEg>zthtZGO6jsR+jp4tDI}&H-DWKxrQCJzkfM3_u#%hS7?!-m5jUjwOPbOJ2Za=8`M;6<PWFyF6?_y*AN?{rm7;lz#qVhk0T0O&wn*5;NyLlKe%_&I0-OO((xsQBZ7}apWCvf)e%^|Bc$ak_*dpkhyu1<GlHsBYPif3$IK7mwb*S0@jY5H#BMYds-g2H86xyGZK(ygUio@BP>wK^%U9)J(Uxdajq=0$LQj-BXJb=Blh-ls-?^)BZd&`Z3vVY6w-9N^QU;4~egC~94z4X$aN@)9wo1Qgj{o-k3aoAUJ(##WjLH2A_&)e_g7IzpXf0Z&oaK77`;DjBNFgcrt&41Vf*zcs8BZsOzD*$s6t-(21pzEj?n|B&f8v09?uV3!2<7%rn6~z;swn3PO3mYmUSr)v4h0VJ3BF*oo{2#hKc?{(x#hgt+N@vX4cBApF<vt$ksx6iT?OdgwWUE&Td`GYu+qwOnhOi{8g<{XOcv?}mjP*@`d9__rBi$ekD>or-1vp!1UkqA#YS`LuL)qqsJyc}Z8csasEjPFzv>f5<UmOU&{(xImX&(SxW_l6ixZr(BJzQ}sz_qimQOfeeWz4k)?I_6+aP9uCJ?#*JO%o4UTT_l}%RK-*6m3biJFdem3asd<^;%03-0q}6>5U6cC1JZaM#GkMs$~hNTL3#v!v7ZAyp~>o#3D(v>#m^Ggg8}ifwYuaat+8LWBKaUv()~bM^D;8XT6Y=A6D545H?#)*6W32ZDu7$oG(S|rt_Aed>HQY`k%73j%PEn`KTQN-VFV=MmxNr#W}BEXlE8b?{mC{jTbYpJp`0rovf5@T$yfK&-K9V54v6;8JfQ=Z!OoYHbuiq(RyF^&iJ#@!3P>hGQys2^7CqsLm-`Y-ieI89*22p@mr|_PJdVEu_b|rwAF%>c)^g5C+TH9z`kyHt#j<P1~M!upL_QYl=WgnbRbyKSR3<w$azVxxbfma`9f0;cfTaMnW}H5F4u*Bsq{Dhj<<T<iz?XH)@f;@6G;nsPoeT`S^C-zRF|!X*-6kOWQ_71FFTEv_ow!Yobm?RbixaM^xA7~F<-6RLy2srVs#VaHCpj8<52|?bhMd2OIyiX3~V61hO|A!^R%}Zcy*sR8f5gzq<w@i=ILm+?{nu1tK+Rn&sE^7CTs&`8xsPs;H@2Coj=Y*G&C<X5gPJwHmPqYiSJ;g@1h*{E2XW{ItcksAm4)-1_6Hpd$2khNpHty4<)u4T)Yax=2)L|`-OfaBbkF(9pwLn<x28A2WUPza+W0D(>Qw~*_JnaTHo<JTgE&+@TuQF+mb;q6w4A?Xttg|yVGnV4M~mvQw%R-Z(qHIq2LwJ;>j7k+GMP|VqryeXKE-uiby^ZRPVr&pEr4`V#H<YOpF5ib(#Wc&(OvOQS*W*v-LnG{0az3{{RmVHbt+Cw%%;=QMn{2JEM6?dXeOdDc<K0ysl!S?MkPY8k36xfjch39?Z)Rt?8G%hF83YCL_+Q^n|?kt|||S^rvv-_t?eG!Z<C|m|$ek`%}8sRs>aoJQl_4GS0P8F;1N)Q4jf7hYW)fX9BpL^5P9?=3f{M{x8{b*-KvQ5#Ph=sLb6gymNFvsaT(zcM~B=NJ_iNP_T!rvk|vA+r%;B_?_2u_a5<tVyU5jV);a~q#d&SX_MVVK3hxTLHJXS_qMl~11&xyzmnd=Zr-id=45d;(LZMeiww6=b3DuoW6FWA$i%=&+jDYW<vF0QGEV*i8+cnNj;8GJn~_g4$OXur?}&`<C`%{f=tD+1ZRuz&=7>)Qk>ljOB4ZCOug>XE_i-k?Y&-gOo*8GMY`tX0ljLYJ$W=W0d^cyyw_r)rS>4IwJ6<P{)k@}$g)Ry5N)ys_GWHEgtw`Ax5|%a@00-HkG@X2s^KjlQ<A>U2aXK|c?@jE1P;5@d0QNRZ-~kMHl#UKV8-Q@tLkjbBtX`kC`9FGIAiJ~NL!J8MCcCAeJSZ1qdCCmXBs|S7yP=iM_&S&eUnI!O*B{ox3|#Yt6V~x{IAZuFxZe(2e)zZr8T$|~`0FFeUMp66nR&-^g>v<rjv}3tck~s?SYzXLYoA{ox5Z&q%@z_=*3h-nMG51La*&ZSeKHT0HBlDcXS;Ox3roi=78dn8`}t>7q2s=PaB)*@GqqYl4<)QoYP*#+H@vy0PW96V&N{XxW@hCrFa6e1Xr~H@f4P5n0Od63ndhhtzMEdj0^b}}Hqp}C#u@og_0s0&nTNnyCkrUDnAgPK-Y3inI<;)_+0(ow>L+j!m<Qrx>f|oFcG8i|jlr)-=0ymq<%8vI-?hkN$f38O@0<@6TX~)_rmPu<n_T@^xz*o1+XzJPhIvM$`9M>8ensP9Zm#4J9LL8Uwj0fYh-t+<h#$g#Oxn9WPDUaUOHERMdyy2yI5TWU!g<cgOEV?R^R2WUbx|B<@znX@cadAQq3-cgGJ3%Wi95NoeGS>>FYwG#;TxGnEOHI2<Z+?>#@d2g=cT}l*x%5oAYfRDup~qlADY2leoKjSXB+rD?(*OKD3jHO3+A;$e`g6FylI6)7||10Lvlju&xAM}Et=Uy>-zj@d`3Qqqw_;rOEX&W8Ev9Q?L`(*M^^gRN_thAt2g60XOlcx*PIEdnI`X~g$*44n&+C7Yh=!}nERY<-?QS4{OT;CTf9~mkaJ%;PSfaZ+%m{}V3GMytc-M3Fr?mkkrWMh&#=l_dPpq1%fn!mPsw4H<cuuL7ohf^X9`N^n%r$iMSnmW*vvT~Um^k|umM(oidccNV(La?5L{hLs7<!}pt~s_&h<Ha8%Ef%J(qAlKWY24^tUy$pEq`fJa3sCoDP0tR+6|bN)Kcdi+XgDFC&T(%=2=Tqe*x_e5eG>j=usQs)=u~s?Ot}K2KT@GiP<2G?WSbcC}o6AnIy19m6gM!#ZQ(8D{NwdE7WrwspZ-tUhc^%zcxPa@1Fdb4Ik3%hFd6=ESh+D8ic>q|Ga{bx6WG=V{GPUq{g=9sGo+cZ+33D}gAb&=y(OzCMNwFG3zp4FN!Ek4YZVDY#`85^2Z}mbXma3sZ-Tv-Roc)mL_(uZa>IowqsiB<?M=VRKAJP7XLJI(5vcku$ERVv%jD_TzjW-2TVL+KsM1WtZl-<gJ2cI_MX-vKTEdSNi?<=ykB$tv#5%o$hK@^N=Phs$%!^v^hLH>v2>6*s1rvRB_Tf-ma1D%px|+xE}1~y)}7Qd$*+`tvlM(g|WyD=WQmrrd#p;H<p#WsWdby7>%~@(|$fxz$z^xI4`07XX&{;^7}M=31P*7+)tTYHtsPXUh+R4nXf>iT03ES2;#cjNcshkN)iXuqHQp+hb=tYicwg_wRS$Jy)5hZ5$(j$?E~Fl*Fm+f2|`Y*;@nG0aTSL>(bG!kkX`EnQRTqPzz<VFY<52VO5KWM9TT$^$$~aGoRbu7Fsk<5*#F|LgPOTAVi7w_FYjb>-N57d8D~b#XeFEcEMytl7zbhhSheqfX9O^#ombZbU@z^n?EBNb?lLNC=TABYRF!{>{QO~zX5^6Y2EH13%TXPixG58HwDUhlCbah*IotBFFqxD`AIjUJd&%SoKA)l~M&8DK;wIlp(%TbP=Lz_{yc<D1c2ZVxXysOG|IBJ+WOY*<-J@+*RTVt1Nc$={@1(8iMGPtuGt%rxN-*bT&{A~7ZTOJyzTi{0$l^MIs(5@FCl2+gI(RpV3+n2;;^$}For6qN`rrJjG3>peWy18FYMCG^y_a{IQ7sc`ZBg3c(+9ihlu(3EO8Bty9eD9tVFlf&jajj;eHERhE=Ku=K3_{&jTP6YlII4_(vGTTVyy?~Zq4(WEM`zyrzI@M9TK1wTdg*M>(vl`V3nP<#0cBTRrd{L)j1Scl2zU?s}3R1k}SFkgQs($O8se9p{G0#1?wP?|GEAqDgwRyrGbC7*qV?Pqhr*ipvsOcNq97Zj0N*ncy_GF(*GH}_35v%Z|fFsQ1BGysqJ-;9Qnh$?uR?T$Q&sZM<=K)W+!uY85iD@Z=#pqaVd9G>89sd?cm?w3Hczyd3H_-Jk?4jCl~n+D&LFGNZCa9$-nVXC)%9X^t?Ep7h1W7@?8%#tfRdKA1<N~3#04`r?U)?I`8V$)6zls=Kc|U^<IG2Ixm|}MYLj!F0(=E7c6_USp9;%Hpj9$H0%^4c@*@n=jdjg-A0(F$(L25oJ{x<)qV~<O68rv{BcV;N_!3RY9-|h*%jp0PQ9|@hY{t_(02yU&Z7U1lC~1Q7!6@nPgs4>)Ti*wh1*(VWTfWgY)NXqTh1UdDTDlSUiGv-HXYJW(fz+R`mfF|DN@FT^ds?OaykOZ!ZZ87c+P3`HJeLYZQRerO;)Ck%cRYy(oIL&8TC)9ai$T>OnTx>=HV->L3j3LU(M*up`SXdK6@bN$@d1@d%LQQ9Lh*wIriHu%2R!=?;GcJd8T2FABzmhQ)EPDGL6$5>jL+lotMr6C6xE*Iyh;aUBsrG4!)g}qCBvv)t@_@qHF?)Z5?OkV+U0khcepqu1^ipN%Pqo?6S2e=zG{D+sGXu*j+xU%v+9nOTnFNb4_Kvh~NPAc5bSYh(X<m&+Ogx^70YGv$me%%8H|h@uaO=YbLEsQF&9v=T=ndfui%y1HC@TzVF<0P(s#vWfD1PN(+HjxXwkId>iET`%F7N^btv*?q%m;5i&QXUXuRntTf^z-%*yg<8gAQ-xv$4E**Ns=^R|Bi)HKikn@Av&pS^^SffdHKg#pw_w!obILK!*{t8Z39Bg(x0$nJjWMtV%1HS0w>KE$9-nB7(m5B>`ZzYq_$+n}#!}RG8{=|ekb<x0~_bj_SR7O7NBD=R7vKRRgd_P0%S$Yup*fFe%T$FiNn|f23o1T}BpS`4;{6c-TiEWIVR@IoyY~`rJx*+RNb#oC>F&&Sbn(M}Hmbzsa^~p9~sK4dI$KH#q?B<}pBct3&T2_O7%LVNxEsZWmbzO@ZdzQC^f9yQwX{%k>D0w|toK_oA9b}xvNh*d7JpP8dWEIuUHbuVvbb!~HMd^?^qwN=04{)$Yvd;V=RBxc?7dc&7WzZ3(fiifc`$CV@0r(+01L_*gimg~>qxyKa(*Z#g)mhcEu5VZG^VIb|q^xk>cDvCPb;1+wWL+|lFjL~G^Bj3r9*G?CZ6D)xQbv{eb@`5yfmiXEe9y`x>jBJ>|3gG~Z)!>B`7PBes~7Ypl<~9SG2}2~8~Tzql}DNf2bD^M>=;6FIKZT<usqfX29;1G>w|2+e=tAkdZKLmF>Wif>aGs<mcGmuo+G=HZGW2}7k^s%i<1$`LEq%HIoqAxR|`%zWi|0#<rl(C08f!Np}I4e4n6v2K?ORUJPJm#rG3t9P`PF*<0O7qca#A&2JCu$IInt<G4gbte^Yr^b<Pr~<dGTtWz`*Q`jOtkkM7hL*~B0QFY(E^pX)dD_WwrD)z;jhPDHU!dcm{zyt=vw(%SLO`IUCezGtL;FDeQpeV^`I4j>9eF3UKFUB0}IT#-H9_EXmhO;0Wy<;vIxQ+zy?_CB7t*8gY|+<*@|FOrRt^5gtfVcn}DhysSz9?6az*?$32d!CFx!+jM>$J?^DfRmrO7;7op%B2)VI@w2>Lv2UZWm}w7&jU?eZN{DT>gf$0>d=A?PlVo-$izF+42bbVnn~tMt{i59%}jXxjfyZc(0i$27xirih#Ylz1QwQx69zg@Qav|K#&y(LO67H>@VhTQZ+4Su3B9L9cXCX-Iu#Rl4Z0ey_>$3iveGdqx?h$#rN<~uUib`ozP3Qw^T49J+EP?K>v$kP>^JbTzh6@quOr8!yE~tH?5i#|apziJ=MKACJ#}Qg`~kkM?2x#w-+zrlMEXHI`?c!>z_1IG&1|IIPGJ8aMxFee{#8VEAE=byW(Mx7C2VY!khjKk4A<2U$>-qLI49P4;zW*utS)nzgcSC!jl36WANvflXMGPkk>Aa$nlaz2@pt(!fp^5!?B_c@6M#=J%qdltV#Z%Ax1Hro&&CI?ljPN@G^~5Hb(OoEM%4Y_FPLN>OE`FMVU(I&=U9}9Pv`Cj!ouHvW0_T#JKpTyM-&)$pbT{IQ<i|GWEepq{S9te7n)aPJ=DK+^fBmONm1q)uW$GT`j@Tbgk57fvJtbc=py@dXf}{+zmp1IH`_g{2x~QUDsfi_O^xB{w%T{{d4P;9Dw6@b?YdO8?<7aqP(8tb51tG*YLr(&_N|%jLAP?1VB}`Qi}=v_-1_r2S+XwL=X!1&a;J=^8O*P%d`uSTjqYNkZ3~yRJL`^>t;smb4r*RbHTm`}XI$kovv76y41Q$EEAk!N)O6c8^b~NmY;azg#SJ146x9Tk7@r+Jb#FcFUIDw6C)Kfvbr<JD#?`im48;GYTXy!cGFz?VAS;8OGxz<Y=^QBnvbe@Q>ezOqe#n0A+CNnM&1P9QoRzF0S+7R+OJqLALTD#t<cQhc@*H-Wo}IB#-ayd(NoS=L<bMkFB^3eAh~|sgKdf9N+^JzwWY|s1X1%z|!gSg{^sn5jMEtvc=wceWqm;^Qw3ZZM8iw<S*=#0`?ffw+QXJn`n7>Pwe&qhy%23cJa;txC>6xM|tDy2Vga=txEWh+HtE7;ImSi4`&dYas^ABvZs4ffH_cRM32~k&aRiX}i<h~i8vawT`Uxlod9Mu_T++#aM+@pAJy2}SK5m!qsY4C$XZs@k>_qLzw?2Z!VpJ@pQEAn#GtFY|y)d)#^lkY=50$kMnLJ3Q{b4eC{9@VevMwPLOAd&VU$%=W>@08|(pch>4t19gg8u2vg2{if`p`7NVa#&b?S!7`2J@i%8m&jJmWKoQz>#P4w9-(vD^U51y^WA9%d38G438Gtc&6%-wVf>bjJ?WU^)I&@Ma~l0HlJGs6e4n0+_WRHO0ge3_F8"


def low_data():
    return json.loads(zlib.decompress(base64.b85decode(LOW_DATA)))


def small_palette(k, data):
    return SmallPalette(k, data[0] if k == 4 else data[1][k-5])


@lru_cache(None)
def rooted_count(n):
    if n == 1:
        return 1
    return sum(rooted_count(a) * rooted_count(n-a) if 2*a < n else
               comb(rooted_count(a)+1, 2) for a in range(1, n//2+1))


def repeated_sizes(sizes):
    groups = []
    for s in sizes:
        if groups and groups[-1][0] == s:
            groups[-1] = s, groups[-1][1] + 1
        else:
            groups.append((s, 1))
    return groups


def block_count(sizes):
    value = 1
    for m, t in repeated_sizes(sizes):
        value *= comb(rooted_count(m) + t - 1, t)
    return value


def unrooted_blocks(n):
    yield from split_sizes(n, balanced=False)
    if n % 2 == 0:
        yield n//2, n//2


def shape_count(n):
    return sum(block_count(sizes) for sizes in unrooted_blocks(n))


def unrank_multiset(size, count, rank):
    """Lexicographic nondecreasing tuple from range(size), via the hockey-stick sum."""
    result = []
    start = 0
    for left in range(count, 0, -1):
        total = comb(size-start+left-1, left)
        a, b = start, size
        while a+1 < b:
            mid = (a+b)//2
            before = total - comb(size-mid+left-1, left)
            if before <= rank:
                a = mid
            else:
                b = mid
        rank -= total - comb(size-a+left-1, left)
        result.append(a)
        start = a
    check(rank == 0, "invalid multiset rank")
    return result


def unrank_block(sizes, rank):
    bundles = []
    for m, t in reversed(repeated_sizes(sizes)):
        ways = rooted_count(m)
        rank, local = divmod(rank, comb(ways+t-1, t))
        indices = unrank_multiset(ways, t, local)
        bundles.append([unrank_rooted(m, i) for i in indices])
    check(rank == 0, "invalid block rank")
    return tuple(tree for bundle in reversed(bundles) for tree in bundle)


def unrank_rooted(n, rank):
    if n == 1:
        check(rank == 0, "invalid leaf rank")
        return ()
    for a in range(1, n//2+1):
        sizes = (a, n-a)
        count = block_count(sizes)
        if rank < count:
            return unrank_block(sizes, rank)
        rank -= count
    raise ValueError("invalid rooted rank")


def unrank_tree(n, rank):
    check(rank >= 0, "negative rank")
    for sizes in unrooted_blocks(n):
        count = block_count(sizes)
        if rank < count:
            tree = unrank_block(sizes, rank)
            if len(tree) == 2:
                left, right = tree
                return (*left, right)
            return tree
        rank -= count
    raise ValueError("rank past the last shape")


def named_tree(branches):
    labels = iter(range(1, sum(leaf_count(t) for t in branches)+1))
    def visit(t):
        return [visit(c) for c in t] if t else next(labels)
    return [visit(t) for t in branches]


def get_palette(n, data):
    k = (n+1)//5
    if n <= SMALL_LIMIT:
        return small_palette(k, data)
    if n < PACKING_START:
        return BalancedPalette(k, n)
    return Packing(n)


def shape_record(n, rank, palette):
    branches = unrank_tree(n, rank)
    colors = palette.color_arms(branches)
    return character_record(n, rank, branches, colors)


def character_record(n, rank, branches, colors):
    g = Geometry(branches)
    k = (n+1)//5
    g.proper(colors, k)
    rows = g.partitions(colors, k)
    check(len(colors) == n-3 and all(2 <= len(row) == colors.count(i)+1 <= 6
          for i, row in enumerate(rows)), "invalid six-state witness")
    return {"n": n, "rank": str(rank), "tree": named_tree(branches),
            "characters": [[[i+1 for i in bits(s)] for s in row] for row in rows]}


def verify_range(last, data, progress=False):
    previous = 18
    for k in range(4, (last+1)//5+1):
        lo, hi = 5*k-1, min(5*k+3, last)
        if hi < PACKING_START:
            palette = get_palette(hi, data)
        elif lo < PACKING_START:
            palette = BalancedPalette(k, PACKING_START-1)
        else:
            break
        for n in range(lo, min(hi, PACKING_START-1)+1):
            check(n == previous+1, "gap in the verified interval")
            palette.verify_size(n)
            previous = n
        if progress:
            print("verified through", previous, file=sys.stderr, flush=True)
        slot_recipe.cache_clear()
        high_layouts.cache_clear()
        central_match.cache_clear()
    if last >= PACKING_START:
        packing = Packing(last)
        for n in range(PACKING_START, last+1):
            check(n == previous+1, "gap before packing proof")
            packing.verify_size(n)
            previous = n
    check(previous == last, "incomplete certified range")
    return previous


def print_json(obj):
    print(json.dumps(obj, separators=(",", ":")), flush=True)


def binary_text(data):
    return base64.b64encode(data).decode("ascii")


def wire_packet(kind, number, records):
    raw = json.dumps(records, separators=(",", ":")).encode("ascii")
    return {kind: number, "xz85": base64.b85encode(lzma.compress(raw, preset=5)).decode("ascii")}


def numbers_bytes(values):
    seq = array("i", values)
    check(seq.itemsize == 4, "archive requires 32-bit signed integers")
    if sys.byteorder != "little":
        seq.byteswap()
    return seq.tobytes()


class RootedNumbers:
    """Zero-based IDs in the same order as small_shapes, without storing tree objects."""
    def __init__(self, limit):
        self.limit = limit
        self.start = [0,0]
        self.offset = {}
        for m in range(2,limit+1):
            self.start.append(self.start[-1]+rooted_count(m-1))
            pos = self.start[m]
            for a in range(1,m//2+1):
                b = m-a
                self.offset[a,b] = pos
                pos += block_count((a,b))

    def pair(self, a, i, b, j):
        if (a,i) > (b,j):
            a,i,b,j = b,j,a,i
        x, y = i-self.start[a], j-self.start[b]
        if a != b:
            return self.offset[a,b]+x*rooted_count(b)+y
        count = rooted_count(a)
        return self.offset[a,b]+x*(2*count-x+1)//2+y-x

    def identify(self, tree):
        if not tree:
            return 1,0
        a,i = self.identify(tree[0])
        b,j = self.identify(tree[1])
        return a+b,self.pair(a,i,b,j)


def type_number(k, depth, upper, root_high):
    return (depth*(k+1)+upper)*2 + int(root_high)


def canonical_slots(k, size, tag):
    high = (size-1)%k
    depth, upper = divmod(tag//2,k+1)
    path = (1<<upper)-1 | (((1<<(depth-upper))-1)<<high)
    stem = (1 if tag % 2 else 1<<high) if size>1 else 0
    return (1<<high)-1, path, stem


def unsigned_column(values):
    largest=max(values,default=0)
    fmt="B" if largest<256 else "H" if largest<65536 else "I"
    col=array(fmt,values)
    if sys.byteorder!="little":
        col.byteswap()
    return [fmt,binary_text(col.tobytes())]


def read_unsigned(spec):
    fmt,encoded=spec
    col=array(fmt)
    col.frombytes(base64.b64decode(encoded))
    if sys.byteorder!="little":
        col.byteswap()
    return col


def pack_rules(rules,k):
    perms,operations,menus = {},{},{}
    def intern(table,value):
        return table.setdefault(value,len(table))
    tags,menu_ids=[],[]
    for key in sorted(rules,key=lambda q:(q[0][0]+q[1][0],q)):
        tag,recipes=rules[key]
        refs=[]
        for p,i,j,pa,pb in recipes:
            op=(p,i,j,intern(perms,tuple(pa)),intern(perms,tuple(pb)))
            refs.append(intern(operations,op))
        tags.append(tag)
        menu_ids.append(intern(menus,tuple(refs)))
    permutation_bytes=b"".join(bytes(p) for p in perms)
    op_columns=[unsigned_column(v) for v in zip(*operations)]
    return [binary_text(permutation_bytes),op_columns,list(menus),
            unsigned_column(tags),unsigned_column(menu_ids)]


def unpack_rules(k,limit,data):
    ptext,op_columns,menus,tag_values,menu_values=data
    raw=base64.b64decode(ptext)
    check(len(raw)%k==0,"truncated word permutation")
    perms=[tuple(raw[j:j+k]) for j in range(0,len(raw),k)]
    ops=[(p,i,j,perms[a],perms[b]) for p,i,j,a,b in zip(*map(read_unsigned,op_columns),strict=True)]
    word_menus=[tuple(ops[i] for i in menu) for menu in menus]
    stream=iter(zip(read_unsigned(tag_values),read_unsigned(menu_values),strict=True))
    classes={1:{0}}
    rules={}
    for m in range(2,limit+1):
        classes[m]=set()
        for a in range(1,m//2+1):
            b=m-a
            for ia in sorted(classes[a]):
                for ib in sorted(classes[b]):
                    if a==b and ia>ib:
                        continue
                    tag,index=next(stream)
                    classes[m].add(tag)
                    rules[(a,ia),(b,ib)]=tag,word_menus[index]
    check(next(stream,None) is None,"unused word rules")
    return rules


def word_rules(palette, limit):
    # A dictionary entry is a straight-line word: one literal plus two
    # child words with explicitly stored character-name substitutions.
    rules = {}
    if isinstance(palette, SmallPalette):
        for key,(tag,witnesses) in palette.transitions.items():
            rules[key] = (tag, [(p,i,j,pa,pb) for i,j,pa,pb,p,*_ in witnesses])
        return rules
    k = palette.k
    tags = {m:sorted(type_number(k,*entry) for entry in rows)
            for m,rows in palette.types.items()}
    for m in range(2,limit+1):
        parent_high = (1<<((m-1)%k))-1
        for a in range(1,m//2+1):
            b = m-a
            for ta in tags[a]:
                la = canonical_slots(k,a,ta)
                for tb in tags[b]:
                    if a==b and ta>tb:
                        continue
                    lb = canonical_slots(k,b,tb)
                    hs = ((a-1)%k,(b-1)%k,1)
                    ds = (la[1].bit_count(),lb[1].bit_count(),1)
                    us = ((la[0]&la[1]).bit_count(),(lb[0]&lb[1]).bit_count(),1)
                    heavy, marks = slot_recipe(k,hs,ds,us)
                    path = marks[2] | marks[int(ds[1]<ds[0])]
                    root = marks[2].bit_length()-1
                    order = sorted(range(k),key=lambda c:(bool(parent_high&(1<<c)),
                                   bool(path&(1<<c)), c==root),reverse=True)
                    rename = [0]*k
                    for j,c in enumerate(order):
                        rename[c] = j
                    pa,pb = (permute_values(map_slots(k,l[0],l[1],h,d),rename)
                             for l,h,d in zip((la,lb),heavy,marks))
                    tag = type_number(k,path.bit_count(),(path&parent_high).bit_count(),
                                      bool(marks[2]&parent_high))
                    check(tag in tags[m], "word class outside checked induction")
                    rules[(a,ta),(b,tb)] = tag,[(rename[root],0,0,pa,pb)]
    return rules


def class_productions(rules, limit):
    counts = {(1,0):1}
    offsets = {}
    for key in sorted(rules,key=lambda q:(q[0][0]+q[1][0],q)):
        a,b = key
        size = a[0]+b[0]
        if size > limit:
            continue
        parent = size,rules[key][0]
        length = comb(counts[a]+1,2) if a==b else counts[a]*counts[b]
        start = counts.get(parent,0)
        offsets[key] = parent,start,length
        counts[parent] = start+length
    for size in range(1,limit+1):
        check(sum(v for (m,t),v in counts.items() if m==size)==rooted_count(size),
              "rooted grammar multiplicities do not sum to the shape count")
    return counts,offsets


def indexed_order(n,counts,offsets):
    # This is the row order of the dense dictionary-coded table. Thus its
    # coordinate columns can be reconstructed without duplicating them in
    # transmission. Only word selections and colour permutations are values.
    by_size = defaultdict(list)
    for key in sorted(counts):
        by_size[key[0]].append(key)
    for sizes in split_sizes(n,balanced=False):
        for key in product(*(by_size[s] for s in sizes)):
            a,b,c = key
            if a>b or b>c:
                continue
            x,y,z = counts[a],counts[b],counts[c]
            if a==b==c:
                rows = comb(x+2,3)
            elif a==b:
                rows = comb(x+1,2)*z
            elif b==c:
                rows = x*comb(y+1,2)
            else:
                rows = x*y*z
            yield key,rows,None
    if n%2==0:
        h = n//2
        for production,(parent,offset,length) in offsets.items():
            if parent[0]!=h:
                continue
            for right in by_size[h]:
                if right<parent:
                    continue
                same = int(right==parent)
                first = offset if same else 0
                span = counts[right]-first
                rows = length*span-same*comb(length,2)
                yield (*production,right),rows,(length,first,same,span)


def ranked_word(tree,rules,counts,offsets):
    if not tree:
        return (1,0),0,[()]
    children = [ranked_word(t,rules,counts,offsets) for t in tree]
    reverse = children[1][:2] < children[0][:2]
    a,b = children[::-1] if reverse else children
    ka,x,words_a = a
    kb,y,words_b = b
    parent,start,_ = offsets[ka,kb]
    index = x*counts[kb]+y if ka!=kb else x*(2*counts[ka]-x+1)//2+y-x
    words = []
    for p,i,j,pa,pb in rules[ka,kb][1]:
        left = permute_values(words_a[i],pa)
        right = permute_values(words_b[j],pb)
        words.append((p,)+(right+left if reverse else left+right))
    return parent,start+index,words


class WitnessArchive:
    """Dictionary-code literal rows of edge colours on concrete rooted shapes."""
    def __init__(self, palette, max_arm):
        self.palette = palette
        self.k = palette.k
        self.numbers = RootedNumbers(max_arm)
        self.members = defaultdict(list)
        self.catalog = defaultdict(list)
        self.keys = defaultdict(list)
        self.rules = {}
        if self.k==4:
            self.trees, levels = small_shapes(max_arm)
            for m, group in enumerate(levels):
                for i in group:
                    key, words, _ = palette.describe(self.trees[i])
                    self.members[key].append(i)
                    self.catalog[key].append(tuple(bytes(cs) for cs in words))
        else:
            self.rules = word_rules(palette,max_arm)
            self.counts,self.offsets = class_productions(self.rules,max_arm)
        for key in sorted(self.members):
            self.keys[key[0]].append(key)
        palette.describe.cache_clear()

    def dictionary(self):
        if self.rules:
            relevant={key:v for key,v in self.rules.items() if key[0][0]+key[1][0]<=self.numbers.limit}
            return wire_packet("palette",self.k,["ranked",self.numbers.limit,pack_rules(relevant,self.k)])
        records = []
        for key, ids in sorted(self.members.items()):
            # Each string contains one full preorder colour word per concrete
            # rooted shape, concatenated in the order of ids.
            columns = [binary_text(b"".join(words)) for words in zip(*self.catalog[key], strict=True)]
            consecutive = [ids[0]] + [b-a for a,b in zip(ids, ids[1:])]
            records.append([*key, consecutive, columns])
        return wire_packet("palette", self.k, ["words",self.numbers.limit,records])

    def assignment(self, key):
        if isinstance(self.palette, SmallPalette):
            return self.palette.top.get(key)
        hs = tuple((m-1) % self.k for m,tag in key)
        slots = [canonical_slots(self.k,*q) for q in key]
        selected = (slots[0][1], slots[1][2], slots[2][2])
        ds = tuple(mask.bit_count() for mask in selected)
        us = tuple((mask & s[0]).bit_count() for mask,s in zip(selected,slots))
        high, marks = slot_recipe(self.k, hs, ds, us)
        maps = [map_slots(self.k,s[0],old,h,new) for s,old,h,new in zip(slots,selected,high,marks)]
        return (0,0,0), maps

    def ordinary_runs(self, key, choices):
        # These four signed-delta columns are byte-for-byte the result of
        # visiting all dictionary triples in lexicographic order. Batch
        # identical integers within a run of consecutive third addresses.
        ab,bc = key[0]==key[1],key[1]==key[2]
        na,nb,nc = (len(self.members[q]) for q in key)
        out = bytearray()
        total = 0
        for column in range(4):
            packed = bytearray()
            value, repeat = 0, 0
            for ia in range(na):
                start = ia if ab else 0
                length = nb-start
                if column==0:
                    first,regular = int(ia>0),0
                    total += length*nc
                    if bc:
                        total -= (start+nb-1)*length//2
                elif column==1 or (column==2 and bc):
                    first,regular = start-(nb-1 if ia else 0),1
                elif column==3 and bc:
                    first,regular = (nb-1-start if ia else nc-start),-1
                else:
                    first,regular = (nc if column==3 and ia==0 else 0),0
                for next_value, count in ((first,1), (regular,length-1)):
                    if not count:
                        continue
                    if next_value != value and repeat:
                        packed.extend(struct.pack("<iq",value,repeat))
                        repeat = 0
                    value = next_value
                    repeat += count
            if repeat:
                packed.extend(struct.pack("<iq",value,repeat))
            out.extend(struct.pack("<I",len(packed)//12))
            out.extend(packed)
        return total,[key,choices,total,["repeat",binary_text(zlib.compress(out,6))]]

    @staticmethod
    def arithmetic_runs(key, choices, na, nb, nc, ab, bc):
        # The same four literal signed-delta columns. After the first
        # strip, both the leading delta and its following repeat count
        # are arithmetic progressions. Store their initial values and steps.
        def strip(axis,i):
            start = i if ab else 0
            if axis==0:
                first,regular = int(i>0),0
            elif axis==1 or (axis==2 and bc):
                first,regular = start-(nb-1 if i else 0),1
            elif axis==3 and bc:
                first,regular = (nb-1-start if i else nc-start),-1
            else:
                first,regular = (nc if axis==3 and i==0 else 0),0
            return first,regular,nb-start-1
        columns = []
        for axis in range(4):
            first,regular,amount = strip(axis,0)
            runs = [[1,first,0,regular,amount,0]]
            if na>1:
                first,regular,amount = strip(axis,1)
                following,_,next_amount = strip(axis,2)
                runs.append([na-1,first,following-first,regular,amount,next_amount-amount])
            columns.append(runs)
        if ab and bc:
            rows = comb(na+2,3)
        elif ab:
            rows = comb(na+1,2)*nc
        elif bc:
            rows = na*comb(nb+1,2)
        else:
            rows = na*nb*nc
        return rows,[key,choices,rows,["affine",columns]]

    def balanced_runs(self, key, choices):
        # The third dictionary contains rooted halves of the whole tree.
        # Its first address is exactly the rank of the combined first two
        # branches among that dictionary's sorted concrete shape IDs.
        aa, bb, cc = (self.members[q] for q in key)
        a, b = key[0][0], key[1][0]
        nums = self.numbers
        start_a, start_b = nums.start[a], nums.start[b]
        count_b, base = rooted_count(b), nums.offset[a,b]
        equal = a==b
        same = key[0]==key[1]
        cmax, nc = cc[-1], len(cc)
        ca, cb, cf, cl = (array("i") for _ in range(4))
        add_a,add_b,add_f,add_l = ca.append,cb.append,cf.append,cl.append
        last_a=last_b=last_f=last_l=total=0
        for ia,ida in enumerate(aa):
            x = ida-start_a
            origin = base + x*count_b - start_b
            if equal:
                origin -= x*(x+1)//2
            begin = ia if same else 0
            # For unequal sizes and for the y>=x part of equal sizes,
            # the rooted ID is an affine function of the second ID.
            turn = max(begin,bisect_left(bb,ida)) if equal else begin
            for ib in range(begin,turn):
                y = bb[ib]-start_b
                other = base+y*(2*count_b-y+1)//2+x-y
                if other>cmax:
                    break
                first=bisect_left(cc,other)
                length=nc-first
                add_a(ia-last_a)
                add_b(ib-last_b)
                add_f(first-last_f)
                add_l(length-last_l)
                last_a,last_b,last_f,last_l=ia,ib,first,length
                total+=length
            end = bisect_left(bb,cmax-origin+1,turn)
            for ib in range(turn,end):
                first = bisect_left(cc,origin+bb[ib])
                length=nc-first
                add_a(ia-last_a)
                add_b(ib-last_b)
                add_f(first-last_f)
                add_l(length-last_l)
                last_a,last_b,last_f,last_l=ia,ib,first,length
                total+=length
        if not total:
            return 0,None
        raw = b"".join(numbers_bytes(col) for col in (ca,cb,cf,cl))
        return total,[key,choices,total,binary_text(zlib.compress(raw,6))]

    def block(self, key, n):
        ids_a, ids_b, ids_c = [self.members[q] for q in key]
        choices = self.assignment(key)
        if choices is not None:
            if 2*key[2][0]==n:
                return self.balanced_runs(key,choices)
            return self.ordinary_runs(key,choices)
        direct = []
        balanced = 2*key[2][0] == n
        for ia,a in enumerate(ids_a):
            for ib in range(ia if key[0]==key[1] else 0, len(ids_b)):
                b = ids_b[ib]
                first = ib if key[1]==key[2] else 0
                if balanced:
                    # Choose the lexicographically first rooted half as the
                    # side containing the central vertex used for this row.
                    other = self.numbers.pair(key[0][0],a,key[1][0],b)
                    if other > ids_c[-1]:
                        break
                    first = max(first, bisect_left(ids_c,other))
                count = len(ids_c)-first
                if not count:
                    continue
                for c in ids_c[first:]:
                    cs = self.palette.color_arms((self.trees[a],self.trees[b],self.trees[c]))
                    direct.append([[a,b,c], binary_text(bytes(cs))])
        return (len(direct),["raw",direct]) if direct else (0,None)

    def emit(self, n, output):
        self.palette.verify_size(n)
        if self.k>=5:
            return self.emit_indexed(n,output)
        total, frames = 0, []
        for sizes in split_sizes(n):
            for key in product(*(self.keys[s] for s in sizes)):
                if key != tuple(sorted(key)):
                    continue
                count, block = self.block(key,n)
                if count:
                    total += count
                    frames.append(block)
                if len(frames) >= 16384:
                    output(wire_packet("blocks", n, frames))
                    frames.clear()
        if frames:
            output(wire_packet("blocks", n, frames))
        check(total == shape_count(n), "archive row count differs from independent centroid count")
        output({"rows": n, "count": str(total)})
        return total

    def emit_indexed(self,n,output):
        dictionary,operations = {},bytearray()
        columns = [array("I") for _ in range(3)]
        total=0
        def identifiers(indices, maps):
            result = []
            for idx,mapping in zip(indices,maps):
                selection = idx,tuple(mapping)
                ident = dictionary.get(selection)
                if ident is None:
                    ident = len(dictionary)
                    dictionary[selection] = ident
                    operations.extend((idx,*mapping))
                result.append(ident)
            return result

        if isinstance(self.palette, SmallPalette):
            def selections(a,b,c):
                return identifiers(*self.assignment((a,b,c)))
        else:
            # At a centre only the first arm's tip path and the other two
            # arms' stems are marked. Classes with identical high and marked
            # masks give identical maps in these roles. Intern their inputs
            # before calculating the three actual archive selections.
            descriptors, positions, paths, stems = {}, [], {}, {}
            def descriptor(high, marked):
                key = high,marked
                if key not in descriptors:
                    descriptors[key] = len(positions)
                    positions.append(key)
                return descriptors[key]
            for arm in self.counts:
                high,path,stem = canonical_slots(self.k,*arm)
                paths[arm] = descriptor(high,path)
                stems[arm] = descriptor(high,stem)

            @lru_cache(maxsize=None)
            def shared_selections(i,j,l):
                roles = positions[i],positions[j],positions[l]
                loads = tuple(high.bit_count() for high,_ in roles)
                lengths = tuple(marked.bit_count() for _,marked in roles)
                upper = tuple((high & marked).bit_count() for high,marked in roles)
                highs,marks = slot_recipe(self.k,loads,lengths,upper)
                maps = [map_slots(self.k,high,marked,h,m)
                        for (high,marked),h,m in zip(roles,highs,marks)]
                return identifiers((0,0,0),maps)
            def selections(a,b,c):
                return shared_selections(paths[a],stems[b],stems[c])

        add_a,add_b,add_c = (column.append for column in columns)
        for key,rows,_ in indexed_order(n,self.counts,self.offsets):
            ia,ib,ic = selections(*key)
            add_a(ia)
            add_b(ib)
            add_c(ic)
            total+=rows
        check(total==shape_count(n),"indexed row count differs from centroid count")
        fmt = "B" if len(dictionary)<=256 else "H" if len(dictionary)<=65536 else "I"
        encoded = []
        for source in columns:
            col = array(fmt,source)
            if sys.byteorder!="little":
                col.byteswap()
            encoded.append(binary_text(col.tobytes()))
        output(wire_packet("indexed",n,[fmt,binary_text(operations),encoded,str(total)]))
        output({"rows":n,"count":str(total)})
        return total


def literal_range(last, data, output=print_json, progress=False):
    output({"format": "semple-steel-cut-rows-v1", "first_n": 19, "last_n":last})
    for k in range(4,(last+1)//5 + 1):
        hi=min(last,5*k+3)
        palette = get_palette(hi,data)
        archive = WitnessArchive(palette, hi//2)
        output(archive.dictionary())
        for n in range(5*k-1,hi+1):
            archive.emit(n,output)
            if progress:
                print("emitted through", n, file=sys.stderr, flush=True)
        slot_recipe.cache_clear()
        high_layouts.cache_clear()
        central_match.cache_clear()
    return last


def unpack_packet(packet):
    return json.loads(lzma.decompress(base64.b85decode(packet["xz85"])))


def address_runs(block, rows):
    payload = block[3]
    if isinstance(payload,list):
        check(payload[0]=="repeat","unknown address codec")
        raw = zlib.decompress(base64.b64decode(payload[1]))
        def values(segment):
            for value, repeat in struct.iter_unpack("<iq",segment):
                check(repeat>0,"invalid integer run")
                for _ in range(repeat):
                    yield value
        columns = []
        pos = 0
        for _ in range(4):
            count, = struct.unpack_from("<I",raw,pos)
            pos += 4
            columns.append(values(memoryview(raw)[pos:pos+12*count]))
            pos += 12*count
        check(pos==len(raw),"wrong integer stream length")
    else:
        coordinates = array("i")
        coordinates.frombytes(zlib.decompress(base64.b64decode(payload)))
        if sys.byteorder != "little":
            coordinates.byteswap()
        check(len(coordinates) % 4 == 0, "truncated row addresses")
        width = len(coordinates)//4
        view = memoryview(coordinates)
        columns = [view[i*width:(i+1)*width] for i in range(4)]
    address = [0,0,0,0]
    total = 0
    for deltas in zip(*columns,strict=True):
        for axis,difference in enumerate(deltas):
            address[axis] += difference
        check(all(v >= 0 for v in address) and address[3] > 0, "invalid row run")
        total += address[3]
        yield tuple(address)
    check(total == rows, "row run length mismatch")


def affine_address(column, row, offset):
    # Prefix-sum an explicitly encoded integer column at one position.
    total = 0
    for repeats,first,step,regular,amount,change in column:
        completed = min(row,repeats)
        pairs = completed*(completed-1)//2
        total += completed*(first+regular*amount) + pairs*(step+regular*change)
        if row<repeats:
            if not 0<=offset<=amount+row*change:
                return None
            return total+first+row*step+offset*regular
        row -= repeats
    return None


def includes_row(block, target):
    payload = block[3]
    if isinstance(payload,list) and payload[0]=="affine":
        a,b,c = target
        columns = payload[1]
        begin = affine_address(columns[1],a,0)
        if begin is None:
            return False
        span = [affine_address(column,a,b-begin) for column in columns]
        return None not in span and span[:2]==[a,b] and span[2]<=c<span[2]+span[3]
    return any((a,b)==tuple(target[:2]) and c<=target[2]<c+count
               for a,b,c,count in address_runs(block,block[2]))


def indexed_blocks(packet,n,counts,offsets,ordinary_key,edge_key):
    fmt,encoded,cols,expected = unpack_packet(packet)
    k=(n+1)//5
    raw=base64.b64decode(encoded)
    check(len(raw)%(k+1)==0,"partial dictionary selection")
    selections=[raw[i:i+k+1] for i in range(0,len(raw),k+1)]
    columns=[]
    for text in cols:
        col=array(fmt)
        col.frombytes(base64.b64decode(text))
        if sys.byteorder!="little":
            col.byteswap()
        columns.append(col)
    check(len(columns)==3 and len({len(col) for col in columns})==1,"indexed columns differ in length")
    count=blocks=0
    for i,(key,rows,edge) in enumerate(indexed_order(n,counts,offsets)):
        count+=rows
        blocks+=1
        needed = ordinary_key if edge is None else edge_key
        if key!=needed:
            continue
        ops=[selections[col[i]] for col in columns]
        choices=([op[0] for op in ops],[op[1:] for op in ops])
        keys=list(map(list,key))
        if edge is None:
            na,nb,nc=(counts[q] for q in key)
            size,block=WitnessArchive.arithmetic_runs(keys,choices,na,nb,nc,key[0]==key[1],key[1]==key[2])
            check(size==rows,"incorrect rectangle size")
            yield block
        else:
            yield ["edge",keys,choices,rows,edge]
    check(count==int(expected) and blocks==len(columns[0]),"indexed table length mismatch")


def read_archived_row(n, rank, lines):
    numbers = RootedNumbers(n//2)
    target = unrank_tree(n,rank)
    target_ids = [numbers.identify(t)[1] for t in target]
    wanted = sorted(target_ids)
    locations, words_for = {}, {}
    edge_case = None

    def finish(ordered_ids, words):
        pairs = list(zip(ordered_ids,words))
        colors = []
        for i in target_ids:
            j = next(j for j,(saved,_) in enumerate(pairs) if saved==i)
            colors.extend(pairs.pop(j)[1])
        return character_record(n,rank,target,colors)

    for line in lines:
        packet = json.loads(line)
        if packet.get("palette") == (n+1)//5:
            method,limit,entries = unpack_packet(packet)
            if method == "ranked":
                rules = unpack_rules((n+1)//5,limit,entries)
                counts,offsets = class_productions(rules,n//2)
                for tree,i in zip(target,target_ids):
                    key,j,words_for[i] = ranked_word(tree,rules,counts,offsets)
                    locations[i] = key,j
                if 2*leaf_count(target[2])==n:
                    halves = ((target[0],target[1]),target[2])
                    entries = [ranked_word(t,rules,counts,offsets) for t in halves]
                    flip = entries[1][:2] < entries[0][:2]
                    p,q = entries[::-1] if flip else entries
                    children = [ranked_word(t,rules,counts,offsets) for t in halves[int(flip)]]
                    swap = children[1][:2]<children[0][:2]
                    a,b = children[::-1] if swap else children
                    prod = a[0],b[0]
                    edge_case = (list(map(list,(*prod,q[0]))),p[1]-offsets[prod][1],q[1],
                                 (a[2],b[2],q[2]),flip,swap)
            elif method == "words":
                for m,t,deltas,columns in entries:
                    key = (m,t)
                    i = 0
                    for j,delta in enumerate(deltas):
                        i += delta
                        if i in wanted:
                            locations[i] = key,j
                            words_for[i] = [base64.b64decode(v)[j*(m-1):(j+1)*(m-1)] for v in columns]
            else:
                raise ValueError("unknown word dictionary")
        if packet.get("blocks") != n and packet.get("indexed") != n:
            continue
        candidates = sorted((locations[i],i) for i in target_ids)
        keys = [list(q) for (q,_),_ in candidates]
        local = [j for (_,j),_ in candidates]
        ordered = [i for _,i in candidates]
        if "indexed" in packet:
            ordinary_key=tuple(map(tuple,keys))
            edge_key=tuple(map(tuple,edge_case[0])) if edge_case else None
            frames=indexed_blocks(packet,n,counts,offsets,ordinary_key,edge_key)
        else:
            frames=unpack_packet(packet)
        for block in frames:
            if block[0]=="edge":
                if edge_case is None or block[1]!=edge_case[0]:
                    continue
                _,i,j,menus,flip,swap = edge_case
                count,start,step,span = block[4]
                if not (0<=i<count and start+step*i<=j<start+span):
                    continue
                indices,maps = block[2]
                a,b,q = [permute_values(menu[s],p) for menu,s,p in zip(menus,indices,maps)]
                if swap:
                    a,b = b,a
                # Move the central edge back to the rooted half used by
                # the public rank. Its colour is identical at either end.
                colors = q[1:]+q[:1]+a+b if flip else a+b+q
                return character_record(n,rank,target,colors)
            if block[0] == "raw":
                for arm_ids,encoded in block[1]:
                    if sorted(arm_ids) == wanted:
                        raw = base64.b64decode(encoded)
                        offset, words = 0, []
                        for i in arm_ids:
                            length = locations[i][0][0]-1
                            words.append(raw[offset:offset+length])
                            offset += length
                        return finish(arm_ids,words)
            elif block[0] == keys:
                if includes_row(block,local):
                    indices, maps = block[1]
                    words = []
                    for i,index,mapping in zip(ordered,indices,maps):
                        words.append(permute_values(words_for[i][index],mapping))
                    return finish(ordered,words)
    raise ValueError("requested shape absent from input archive")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--shape", nargs=2, type=int, metavar=("N", "RANK"))
    mode.add_argument("--expand", type=int, metavar="N")
    mode.add_argument("--compact", type=int, nargs="?", const=COMPACT_LIMIT, metavar="N")
    mode.add_argument("--literal", type=int, metavar="N")
    mode.add_argument("--read-row", nargs=2, type=int, metavar=("N","RANK"))
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    if args.read_row:
        n,rank = args.read_row
        check(19 <= n <= LITERAL_LIMIT, "outside the literal archive")
        print_json(read_archived_row(n,rank,sys.stdin))
        return
    data = low_data()
    if args.shape or args.expand is not None:
        n = args.shape[0] if args.shape else args.expand
        check(19 <= n <= COMPACT_LIMIT, "unsupported number of leaves")
        palette = get_palette(n, data)
        palette.verify_size(n)
        ranks = [args.shape[1]] if args.shape else range(shape_count(n))
        for rank in ranks:
            print_json(shape_record(n, rank, palette))
        return
    if args.compact is None and args.literal is None:
        # Default run (the board's sandbox): verify every size 19..902 without printing a row archive,
        # since the sandbox keeps at most 1 MB of output. The literal archive stays available as --literal N.
        args.compact = COMPACT_LIMIT
    if args.compact is not None:
        check(19 <= args.compact <= COMPACT_LIMIT, "unsupported compact endpoint")
        endpoint = verify_range(args.compact, data, args.progress)
        print_json({"witnesses": "run.py --shape N RANK", "first_n": 19, "last_n": endpoint,
                    "first_rank": "0", "enumeration": "leaf centroid, lexicographic multisets"})
    else:
        last = LITERAL_LIMIT if args.literal is None else args.literal
        check(19 <= last <= LITERAL_LIMIT, "unsupported literal endpoint")
        endpoint = literal_range(last,data,progress=args.progress)
    print_json({"interval": [str(endpoint), str(endpoint)]})


if __name__ == "__main__":
    main()
