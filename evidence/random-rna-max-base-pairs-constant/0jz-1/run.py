"""Certified lower bound beta > 3/10 for the random-RNA base-pair constant (see README.md).

A pairing strategy reads the sequence left to right with a stack of at most K open bases and sees the next H letters
(the current one included). Its best long-run pairs per letter is the growth rate of a finite dynamic programme T.
We find a vector v by floating-point value iteration, round it to integers, and check in exact integer arithmetic
that T(v) - v >= d at every state; then E[N(X_n)] >= n*d - const for all n, hence beta >= d. Upper end: N <= n/2.
"""
import random
from fractions import Fraction
import numpy as np

K, H, ITERS, SCALE = 7, 3, 160, 1 << 20
A, C, G, U = range(4)
PAIRS = {(A, U), (U, A), (G, C), (C, G), (G, U), (U, G)}


def moves(stack, x):
    """(next stack, pairs made) for each move on letter x. A stack entry is (letter, min(j - i, 4)) for the base
    opened at position i, seen while reading position j. Moves: leave x unpaired; open x (if depth < K); close x
    against the entry at depth d if j - i >= 4 (hairpin of at least 3) and the letters pair, dropping the d - 1
    entries above it, which stay unpaired inside the new pair (so the structure stays non-crossing)."""
    aged = tuple((l, min(a + 1, 4)) for l, a in stack)
    out = [(aged, 0)]
    if len(stack) < K:
        out.append((aged + ((x, 1),), 0))
    for d in range(1, len(stack) + 1):
        l, a = stack[-d]
        if a >= 4 and (l, x) in PAIRS:
            out.append((aged[:-d], 1))
    return out


def self_test(trials=300, n=60):
    """Random walks through moves() build valid secondary structures with the right pair count."""
    rng = random.Random(1)
    for _ in range(trials):
        seq = [rng.randrange(4) for _ in range(n)]
        stack, pos, pairs = (), [], []
        for j, x in enumerate(seq):
            options = moves(stack, x)
            k = rng.randrange(len(options))
            nxt, r = options[k]
            if k == 0:
                pass
            elif len(nxt) == len(stack) + 1:
                pos.append(j)
            else:
                d = len(stack) - len(nxt)
                i = pos[-d]
                del pos[-d:]
                pairs.append((i, j))
            assert r == (len(nxt) < len(stack))  # one pair exactly when the stack shrinks
            stack = nxt
            assert all(a == min(j + 1 - p, 4) for (l, a), p in zip(stack, pos))
        used = [q for p in pairs for q in p]
        assert len(used) == len(set(used))
        for i, j in pairs:
            assert j - i - 1 >= 3 and (seq[i], seq[j]) in PAIRS
            for k, l in pairs:
                assert not (i < k < j < l)


self_test()

# Every stack reachable from the empty one.
index, configs, todo = {(): 0}, [()], [()]
while todo:
    s = todo.pop()
    for x in range(4):
        for t, _ in moves(s, x):
            if t not in index:
                index[t] = len(configs)
                configs.append(t)
                todo.append(t)
NC, W = len(configs), 4 ** H
R = W // 4
M = K + 2  # most moves at one state; missing ones repeat "leave unpaired" (same target, no pair)
tgt = np.zeros((4, M, NC), np.int64)
rew = np.zeros((4, M, NC), np.int64)
for c, s in enumerate(configs):
    for x in range(4):
        opts = moves(s, x)
        opts += [opts[0]] * (M - len(opts))
        for k, (t, r) in enumerate(opts):
            tgt[x, k, c], rew[x, k, c] = index[t], r

# A state is (stack, window): window = current letter x (top base-4 digit) and the next H-1 letters.
# T(v)(s, x.rest) = max over moves of [pairs + mean over the new letter y of v(s', rest.y)].


def apply_T(v, sum_y, reward_unit):
    nxt = sum_y(v)
    out = np.empty_like(v)
    for x in range(4):
        best = nxt[tgt[x, 0]] + reward_unit * rew[x, 0][:, None]
        for k in range(1, M):
            np.maximum(best, nxt[tgt[x, k]] + reward_unit * rew[x, k][:, None], out=best)
        out[:, x * R:(x + 1) * R] = best
    return out


v = np.zeros((NC, W))
for _ in range(ITERS):
    t = apply_T(v, lambda a: a.reshape(NC, R, 4).mean(-1), 1.0)
    v = t - t[0, 0]

# Exact check: V integer; 4*T(V/SCALE)*SCALE = max(4*SCALE*pairs + sum_y V) is computed in int64 exactly.
V = np.rint(v * SCALE).astype(np.int64)
assert np.abs(V).max() < 1 << 40
TV4 = apply_T(V, lambda a: a.reshape(NC, R, 4).sum(-1), 4 * SCALE)
gap = int((TV4 - 4 * V).min())
d = Fraction(gap, 4 * SCALE)
print(f"K={K} H={H} stacks={NC} states={NC * W} min(Tv - v) = {d} ~ {float(d):.6f}")
print('{"interval": ["%d/%d", "1/2"]}' % (d.numerator, d.denominator))
