"""Exact HSPR diameter for eight leaves, using integer arithmetic throughout."""

from collections import Counter
from itertools import combinations
from math import factorial, prod
import json
import sys

import numpy as np


class RankedTrees:
    def __init__(self, leaves):
        self.leaves = leaves
        self.pairs = [list(combinations(range(size), 2))
                      for size in range(leaves, 1, -1)]
        self.radices = [len(pairs) for pairs in self.pairs]
        self.strides = [prod(self.radices[i + 1:])
                        for i in range(leaves - 1)]
        self.count = prod(self.radices)
        self.slots = [np.array(pairs) for pairs in self.pairs]
        self.remaining = [
            np.array([[j for j in range(size) if j not in pair]
                      for pair in pairs], dtype=np.intp)
            for size, pairs in zip(range(leaves, 1, -1), self.pairs)
        ]
        self.slot_index = []
        for size, pairs in zip(range(leaves, 1, -1), self.pairs):
            lookup = np.zeros((size, size), dtype=np.int32)
            for digit, (a, b) in enumerate(pairs):
                lookup[a, b] = lookup[b, a] = digit
            self.slot_index.append(lookup)
        self.bits = np.left_shift(np.int32(1), np.arange(2 * leaves - 1,
                                                        dtype=np.int32))
        self.popcount = np.array([i.bit_count() for i in range(1 << (2 * leaves - 1))],
                                 dtype=np.int8)

    def decode(self, ids, include_targets=False):
        rows = np.arange(len(ids))
        active = np.broadcast_to(np.arange(self.leaves, dtype=np.int8),
                                 (len(ids), self.leaves))
        children = np.empty((len(ids), 2 * (self.leaves - 1)), dtype=np.int8)
        targets = []
        for i, stride in enumerate(self.strides):
            digit = (ids // stride) % self.radices[i]
            children[:, 2*i:2*i+2] = active[rows[:, None], self.slots[i][digit]]
            rest = active[rows[:, None], self.remaining[i][digit]]
            if include_targets:
                targets.append(rest)
            new_active = np.empty((len(ids), rest.shape[1] + 1), dtype=np.int8)
            new_active[:, :-1] = rest
            new_active[:, -1] = self.leaves + i
            active = new_active
        return children, targets

    def encode(self, children):
        ids = np.zeros(len(children), dtype=np.int32)
        active = np.full(len(children), (1 << self.leaves) - 1, dtype=np.int32)
        for i, stride in enumerate(self.strides):
            children_bits = self.bits[children[:, 2*i:2*i+2]]
            positions = self.popcount[active[:, None] & (children_bits - 1)]
            ids += self.slot_index[i][positions[:, 0], positions[:, 1]] * stride
            active ^= children_bits[:, 0] | children_bits[:, 1] | self.bits[self.leaves + i]
        return ids

    def swap_map(self, first, all_ids):
        rename = np.arange(2 * self.leaves - 1, dtype=np.int8)
        rename[first], rename[first + 1] = first + 1, first
        image = np.empty_like(all_ids)
        for start in range(0, self.count, 32768):
            chunk = slice(start, start + 32768)
            children, _ = self.decode(all_ids[chunk])
            image[chunk] = self.encode(rename[children])
        return image

    def neighbors(self, ids):
        children, targets = self.decode(ids, include_targets=True)
        rows = np.arange(len(ids))
        # Every vertex except the root occurs once as a child.
        location = np.empty_like(children)
        location[rows[:, None], children] = np.arange(children.shape[1],
                                                      dtype=np.int8)
        for rank, options in enumerate(targets[:-1]):
            node = self.leaves + rank
            node_slot = location[:, node]
            for sibling_slot in (2*rank, 2*rank+1):
                sibling = children[:, sibling_slot]
                for target in options.T:
                    moved = children.copy()
                    moved[:, sibling_slot] = target
                    moved[rows, node_slot] = sibling
                    moved[rows, location[rows, target]] = node
                    yield self.encode(moved)

    def shape_sources(self):
        """Use identical unplaced leaves and distinctly numbered internal nodes."""
        sources = {}

        def visit(leaves_left, active, history):
            if len(history) == self.leaves - 1:
                # Assign the leaves in cherries first, so each pair is a fixed
                # transposition of two consecutive labels.
                cherries = sum(a == b == -1 for a, b in history)
                next_cherry, next_single = 0, 2 * cherries
                children = []
                for a, b in history:
                    if a == b == -1:
                        children.extend((next_cherry, next_cherry + 1))
                        next_cherry += 2
                    elif a == -1:
                        children.extend((next_single, b))
                        next_single += 1
                    else:
                        children.extend((a, b))
                sources.setdefault(cherries, []).append(children)
                return

            parent = self.leaves + len(history)
            for leaf_children in range(min(2, leaves_left) + 1):
                for internals in combinations(active, 2 - leaf_children):
                    remaining = tuple(i for i in active if i not in internals)
                    pair = (-1,) * leaf_children + internals
                    visit(leaves_left - leaf_children, remaining + (parent,),
                          history + (pair,))

        visit(self.leaves, (), ())
        return {cherries: self.encode(np.array(trees, dtype=np.int8))
                for cherries, trees in sources.items()}


def eccentricity(graph, start):
    """Layered breadth-first search; return distance and a farthest vertex."""
    size = graph.shape[1]
    seen = np.zeros(size, dtype=bool)
    seen[start] = True
    frontier = np.array([start])
    distance = 0
    visited = 1
    while visited < size:
        if len(frontier) * 8 < size:
            next_seen = seen.copy()
            next_seen[graph[:, frontier]] = True
            frontier = np.flatnonzero(next_seen & ~seen)
            seen = next_seen
        else:
            unseen = np.flatnonzero(~seen)
            remaining = unseen
            # In this branch, all neighbors are tested against the old seen set.
            # Record changes only after the entire layer is determined.
            for row in graph:
                remaining = remaining[~seen[row[remaining]]]
                if not len(remaining):
                    break
            if not len(remaining):
                return distance + 1, int(unseen[0])
            next_seen = np.ones(size, dtype=bool)
            next_seen[remaining] = False
            frontier = np.flatnonzero(next_seen & ~seen)
            seen = next_seen
        if not len(frontier):
            raise ValueError("HSPR graph was disconnected")
        distance += 1
        visited += len(frontier)
    return distance, int(frontier[0])


def reference_parent_moves(leaves, children):
    """Scalar cross-check using the parent tests in the authors' spr.c."""
    root = 2 * leaves - 2
    parents = [None] * root
    for slot, child in enumerate(children):
        parents[child] = leaves + slot // 2
    for node in range(leaves, root):
        for target in range(node):
            if parents[target] <= node:
                continue
            for sibling in children[2 * (node - leaves):2 * (node - leaves + 1)]:
                moved = parents.copy()
                moved[sibling] = parents[node]
                moved[node] = parents[target]
                moved[target] = node
                yield tuple(moved)


def check_neighbors(trees):
    if trees.leaves <= 6:
        sample = np.arange(trees.count, dtype=np.int32)
    else:
        sample = np.unique(np.concatenate((
            np.arange(0, trees.count, trees.count // 128, dtype=np.int32),
            *trees.shape_sources().values(),
        )))
    children, _ = trees.decode(sample)
    observed = [set() for _ in sample]
    for neighbor_ids in trees.neighbors(sample):
        neighbors, _ = trees.decode(neighbor_ids)
        parents = np.empty_like(neighbors)
        parents[np.arange(len(sample))[:, None], neighbors] = (
            trees.leaves + np.arange(neighbors.shape[1]) // 2
        )
        for entries, parent_row in zip(observed, parents.tolist()):
            entries.add(tuple(parent_row))
    degree = (trees.leaves - 1) * (trees.leaves - 2)
    for source, actual in zip(children.tolist(), observed):
        expected = set(reference_parent_moves(trees.leaves, source))
        if len(expected) != degree or actual != expected:
            raise ValueError(f"HSPR move generator mismatch for {source}")
    print(f"{trees.leaves} leaves: checked moves from {len(sample)} trees",
          file=sys.stderr, flush=True)


def diameter(leaves):
    trees = RankedTrees(leaves)
    check_neighbors(trees)
    sources = trees.shape_sources()
    shape_count = (1, 1, 2, 5, 16, 61, 272)[leaves - 2]
    assert sum(map(len, sources.values())) == shape_count
    assert sum(len(group) * (factorial(leaves) // (2 ** cherries))
               for cherries, group in sources.items()) == trees.count

    ids = np.arange(trees.count, dtype=np.int32)
    canonical = ids
    graph = previous_reps = previous_index = None
    results = Counter()
    best = (-1, 0, 0)
    for cherries in range(1, leaves // 2 + 1):
        # The groups grow by disjoint swaps, so canonical[swap] is the
        # minimum in the other coset of the previous group.
        swap = trees.swap_map(2 * (cherries - 1), ids)
        canonical = np.minimum(canonical, canonical[swap])
        reps = ids[canonical == ids]
        index = np.empty_like(ids)
        index[reps] = np.arange(len(reps), dtype=np.int32)
        index = index[canonical]
        degree = (leaves - 1) * (leaves - 2)
        quotient = np.empty((degree, len(reps)), dtype=np.int32)
        if graph is None:
            for start in range(0, len(reps), 8192):
                chunk = slice(start, start + 8192)
                for row, neighbor in enumerate(trees.neighbors(reps[chunk])):
                    quotient[row, chunk] = index[neighbor]
        else:
            for row in range(degree):
                quotient[row] = index[previous_reps[graph[row, previous_index[reps]]]]
        graph, previous_reps, previous_index = quotient, reps, index

        assert np.array_equal(canonical[sources[cherries]], sources[cherries])
        for source in sources[cherries]:
            distance, farthest = eccentricity(graph, index[source])
            results[distance] += 1
            if distance > best[0]:
                best = (distance, int(source), int(reps[farthest]))
        print(f"{leaves} leaves, {cherries} cherries: {len(sources[cherries])} shapes; "
              f"{len(reps)} quotient vertices", file=sys.stderr, flush=True)

    distance, first, last = best
    endpoints, _ = trees.decode(np.array([first, last], dtype=np.int32))
    print(f"{leaves} leaves, {trees.count} trees; eccentricities {dict(sorted(results.items()))}")
    print(f"Farthest pair: {endpoints.reshape(2, leaves-1, 2).tolist()}")
    return distance


def main():
    for leaves, expected in ((3, 1), (4, 3), (5, 4), (6, 6), (7, 7)):
        actual = diameter(leaves)
        if actual != expected:
            raise ValueError(f"Published {leaves}-leaf result: {expected}; got {actual}")
    actual = diameter(8)
    print(json.dumps({"interval": [str(actual), str(actual)]}))


if __name__ == "__main__":
    main()
