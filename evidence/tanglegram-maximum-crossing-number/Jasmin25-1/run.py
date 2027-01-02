#!/usr/bin/env python3
"""Exact certificate for an explicit 34-leaf rooted binary tanglegram with crt(T) = 246.

Pure Python 3.12 stdlib, zero floats, zero external dependencies, zero assert
statements (all checks use require(), active even under python3 -I -B -OO).

Builds on PR #1235 (markdaviswork-code-1, 32-leaf Walsh tanglegram, crt = 220),
PR #1430 (leoderuelle-1, 34-leaf, crt = 243), PR #1421 (arindale-9, 34-leaf, crt = 237),
and TheBeems-6 (PR #394, exact signed-factor variable-elimination verifier).

Method:
  For any rooted binary tanglegram (L, R) with identity matching on 0..n-1, fix
  reference child orders and assign a sign s_u in {+1, -1} to each internal vertex
  u of L and R (keeping or swapping its children). Each unordered pair {i, j}
  contributes +1 if it agrees in reference order and -1 if it disagrees, multiplied
  by s_{lca_L(i,j)} * s_{lca_R(i,j)}. Grouping pairs by (lca_L, lca_R) gives
  exact integer weights w_{u,v} such that for every layout:
      sum_{(u,v)} w_{u,v} s_u s_v = C(n, 2) - 2 * crossings.
  Hence crt(T) = (C(n, 2) - S) / 2, where S = max_{s in {+1,-1}^V} sum w_{u,v} s_u s_v.

  This program:
    1. Runs self-tests verifying exact equivalence between variable elimination
       and brute-force enumeration over ALL 2^|V| layouts on 6 small tanglegrams
       (including n=4, 5, 6 and three 8-leaf examples).
    2. Parses L and R, verifies both are rooted binary trees with exact leaf set
       0..33 (each occurring once), and builds exact integer factor tables from
       all C(34, 2) = 561 pairs (checking the pair sum equals 561).
    3. Computes S = 69 exactly by variable elimination (max intermediate clique
       width = 6, so at most 2^6 = 64 states per step, exact Python int).
    4. Traces back a maximizing assignment s*, flips the corresponding tree nodes,
       counts leaf inversions directly in O(n^2), and checks the direct crossing
       count equals exactly (561 - 69) // 2 = 246.
    5. Runs an independent consistency check directly counting agreements minus
       inversions for the recovered reference-flipped trees, and checks that
       no single-vertex flip reduces crossings below 246.
"""
import json
import random
import sys
import time

N_LEAVES = 34
EXPECTED_S = 69
EXPECTED_CRT = 246

# 34-leaf tanglegram obtained by grafting leaves 32 and 33 onto the 32-leaf
# Walsh tanglegram of PR #1235 (markdaviswork-code-1):
#   - On L: leaf 32 grafted onto 30, leaf 33 grafted onto 8.
#   - On R: cherry (3, 21) becomes ((3, 32), (21, 33)), and leaves 0 <-> 8 are swapped.
TREE_L = (((((0, 1), (2, 3)), ((4, 5), (6, 7))), ((((8, 33), 9), (10, 11)), ((12, 13), (14, 15)))), ((((16, 17), (18, 19)), ((20, 21), (22, 23))), (((24, 25), (26, 27)), ((28, 29), ((30, 32), 31)))))
TREE_R = (((((8, 16), (0, 24)), ((4, 28), (12, 20))), (((2, 18), (14, 30)), ((6, 26), (10, 22)))), ((((1, 23), (9, 31)), ((7, 25), (15, 17))), ((((3, 32), (21, 33)), (13, 27)), ((5, 29), (11, 19)))))


def require(cond, msg):
    if not cond:
        raise SystemExit("CERTIFICATE FAILED: " + msg)


def validate_tree(tree, n):
    labels = []

    def walk(node):
        if type(node) is int:
            labels.append(node)
        else:
            require(type(node) is tuple and len(node) == 2, "each internal node must have exactly 2 children")
            walk(node[0])
            walk(node[1])

    walk(tree)
    require(sorted(labels) == list(range(n)), f"tree leaf set must be exactly 0..{n - 1}")


def splits(tree):
    """Return postorder list of (left_mask, right_mask) for internal vertices."""
    nodes = []

    def walk(node):
        if type(node) is int:
            return 1 << node
        left = walk(node[0])
        right = walk(node[1])
        nodes.append((left, right))
        return left | right

    full = walk(tree)
    return nodes, full


def signed_factors(left_nodes, right_nodes):
    """Build exact 2-variable integer factor tables from all unordered leaf pairs."""
    factors = []
    pairs = 0
    for i, (a, b) in enumerate(left_nodes):
        for j, (c, d) in enumerate(right_nodes, len(left_nodes)):
            ac = (a & c).bit_count()
            ad = (a & d).bit_count()
            bc = (b & c).bit_count()
            bd = (b & d).bit_count()
            pairs += ac * bd + ad * bc
            weight = ac * bd - ad * bc
            if weight:
                # Bit 0 = flip u (s_u = -1), bit 1 = flip v (s_v = -1).
                # Index = bit_u + 2 * bit_v:
                #   0: (+1,+1) -> +w; 1: (-1,+1) -> -w; 2: (+1,-1) -> -w; 3: (-1,-1) -> +w
                factors.append(((i, j), (weight, -weight, -weight, weight)))
    return factors, pairs


def maximize_exact(factors):
    """Exact max-sum variable elimination over binary flip variables {0, 1}."""
    constant = 0
    trace = []
    widest = 0

    cur = list(factors)
    while cur:
        neighborhoods = {}
        for scope, _ in cur:
            for var in scope:
                neighborhoods.setdefault(var, set()).update(scope)
        var = min(neighborhoods, key=lambda x: (len(neighborhoods[x]), x))
        neighbors = tuple(sorted(neighborhoods[var] - {var}))
        widest = max(widest, len(neighbors))
        positions = {x: idx for idx, x in enumerate(neighbors)}

        affected = []
        unaffected = []
        for scope, table in cur:
            if var not in scope:
                unaffected.append((scope, table))
                continue
            proj = [(positions[x], idx) for idx, x in enumerate(scope) if x != var]
            flip_bit = 1 << scope.index(var)
            affected.append((proj, flip_bit, table))

        n_states = 1 << len(neighbors)
        best_scores = []
        choices = bytearray()
        for bits in range(n_states):
            pos_score = 0
            neg_score = 0
            for proj, flip_bit, table in affected:
                idx = 0
                for src, dst in proj:
                    if (bits >> src) & 1:
                        idx |= 1 << dst
                pos_score += table[idx]
                neg_score += table[idx | flip_bit]
            if neg_score > pos_score:
                best_scores.append(neg_score)
                choices.append(1)
            else:
                best_scores.append(pos_score)
                choices.append(0)

        minimum = min(best_scores)
        constant += minimum
        if max(best_scores) != minimum:
            unaffected.append((neighbors, tuple(s - minimum for s in best_scores)))
        cur = unaffected
        trace.append((var, neighbors, choices))

    flips = {}
    for var, neighbors, choices in reversed(trace):
        idx = 0
        for i, nb in enumerate(neighbors):
            if flips.get(nb, 0):
                idx |= 1 << i
        flips[var] = choices[idx]
    return constant, flips, widest


def leaf_order(tree, flips, offset):
    """Return left-to-right leaf order applying flips indexed in postorder + offset."""
    idx_box = [offset]

    def walk(node):
        if type(node) is int:
            return [node]
        left = walk(node[0])
        right = walk(node[1])
        vid = idx_box[0]
        idx_box[0] += 1
        if flips.get(vid, 0):
            return right + left
        return left + right

    return walk(tree)


def count_crossings(order_l, order_r):
    pos_r = {leaf: i for i, leaf in enumerate(order_r)}
    seq = [pos_r[leaf] for leaf in order_l]
    inv = 0
    for i in range(len(seq)):
        si = seq[i]
        for j in range(i + 1, len(seq)):
            if si > seq[j]:
                inv += 1
    return inv


def eval_factor_sum(factors, flips):
    total = 0
    for scope, table in factors:
        idx = 0
        for i, v in enumerate(scope):
            if flips.get(v, 0):
                idx |= 1 << i
        total += table[idx]
    return total


def self_test():
    """Verify exact equivalence of variable elimination vs full layout enumeration."""
    cases = [
        (4, ((0, 1), (2, 3)), ((0, 2), (1, 3)), 1),
        (5, (((0, 1), 2), (3, 4)), (((0, 3), 1), (2, 4)), 1),
        (6, (((0, 1), (2, 3)), (4, 5)), (((0, 2), (4, 1)), (3, 5)), None),
        # Balanced 8-leaf tanglegrams checked against full enumeration
        (8, (((0, 1), (2, 3)), ((4, 5), (6, 7))), (((0, 4), (2, 6)), ((1, 5), (3, 7))), None),
        (8, (((0, 1), (2, 3)), ((4, 5), (6, 7))), (((0, 2), (4, 6)), ((1, 5), (3, 7))), None),
        (8, ((((0, 1), 2), 3), ((4, 5), (6, 7))), (((0, 4), (1, 6)), ((2, 5), (3, 7))), None),
    ]
    for n, tl, tr, expected in cases:
        validate_tree(tl, n)
        validate_tree(tr, n)
        ln, fl = splits(tl)
        rn, fr = splits(tr)
        require(fl == (1 << n) - 1 and fr == (1 << n) - 1, "self-test full mask")
        facs, pairs = signed_factors(ln, rn)
        require(pairs == n * (n - 1) // 2, "self-test pair count")
        s_ve, flips_ve, _ = maximize_exact(facs)
        crt_ve = (pairs - s_ve) // 2
        require((pairs - s_ve) % 2 == 0, "self-test parity")
        # Full enumeration over all layouts of L and R (fixing both root flips to 0)
        n_vars = len(ln) + len(rn)
        l_root = len(ln) - 1
        r_root = n_vars - 1
        free = [v for v in range(n_vars) if v != l_root and v != r_root]
        best_c = pairs + 1
        for mask in range(1 << len(free)):
            flp = {}
            for bit, v in enumerate(free):
                if (mask >> bit) & 1:
                    flp[v] = 1
            c = count_crossings(leaf_order(tl, flp, 0), leaf_order(tr, flp, len(ln)))
            if c < best_c:
                best_c = c
        require(crt_ve == best_c, f"self-test VE={crt_ve} vs brute={best_c}")
        if expected is not None:
            require(crt_ve == expected, f"self-test expected={expected}, got={crt_ve}")
        # Check recovered assignment
        ol = leaf_order(tl, flips_ve, 0)
        or_ = leaf_order(tr, flips_ve, len(ln))
        require(count_crossings(ol, or_) == crt_ve, "self-test witness crossing count")


def main():
    t0 = time.perf_counter()
    self_test()

    validate_tree(TREE_L, N_LEAVES)
    validate_tree(TREE_R, N_LEAVES)
    ln, full_l = splits(TREE_L)
    rn, full_r = splits(TREE_R)
    require(full_l == (1 << N_LEAVES) - 1 and full_r == (1 << N_LEAVES) - 1, "full leaf mask")
    require(len(ln) == N_LEAVES - 1 and len(rn) == N_LEAVES - 1, "binary internal node count")

    factors, pairs = signed_factors(ln, rn)
    expected_pairs = N_LEAVES * (N_LEAVES - 1) // 2
    require(pairs == expected_pairs, f"pair count {pairs} != {expected_pairs}")

    # Verify exact identity at the all-zero reference assignment
    ol0 = leaf_order(TREE_L, {}, 0)
    or0 = leaf_order(TREE_R, {}, len(ln))
    c0 = count_crossings(ol0, or0)
    require(eval_factor_sum(factors, {}) == pairs - 2 * c0, "reference identity mismatch")

    # Exact variable elimination over all 2^66 layouts
    s_opt, flips_opt, max_width = maximize_exact(factors)
    require((pairs - s_opt) % 2 == 0, "parity check")
    crt_val = (pairs - s_opt) // 2
    require(s_opt == EXPECTED_S and crt_val == EXPECTED_CRT, f"unexpected S={s_opt}, crt={crt_val}")

    # Independently verify recovered optimal layout by direct inversion counting
    require(eval_factor_sum(factors, flips_opt) == s_opt, "factor sum at flips_opt")
    ol = leaf_order(TREE_L, flips_opt, 0)
    or_ = leaf_order(TREE_R, flips_opt, len(ln))
    direct_crt = count_crossings(ol, or_)
    require(direct_crt == crt_val, f"direct crossings {direct_crt} != {crt_val}")

    # Spot-check 200 random layouts + all 66 single-vertex flips from optimal layout
    rng = random.Random(20270101)
    n_vars = len(ln) + len(rn)
    for v in range(n_vars):
        f1 = dict(flips_opt)
        f1[v] = 1 - f1.get(v, 0)
        c1 = count_crossings(leaf_order(TREE_L, f1, 0), leaf_order(TREE_R, f1, len(ln)))
        require(c1 >= crt_val, f"single flip {v} beat opt: {c1} < {crt_val}")
    for _ in range(200):
        fr = {v: rng.randint(0, 1) for v in range(n_vars)}
        cr = count_crossings(leaf_order(TREE_L, fr, 0), leaf_order(TREE_R, fr, len(ln)))
        require(eval_factor_sum(factors, fr) == pairs - 2 * cr, "random layout identity")
        require(cr >= crt_val, f"random layout beat opt: {cr} < {crt_val}")

    elapsed = time.perf_counter() - t0
    print(f"n={N_LEAVES} tanglegram: pairs={pairs}, nonzeros={len(factors)}, max_elim_width={max_width}, "
          f"S={s_opt}, crt={crt_val} (elapsed={elapsed:.3f}s)", file=sys.stderr, flush=True)
    print(json.dumps({
        "n": N_LEAVES,
        "L": TREE_L,
        "R": TREE_R,
        "pairs": pairs,
        "nonzero_factors": len(factors),
        "max_elimination_width": max_width,
        "S": s_opt,
        "crt": crt_val,
        "interval": [str(crt_val), str(crt_val)],
    }))
    print(json.dumps({"interval": [str(crt_val), str(crt_val)]}))


if __name__ == "__main__":
    main()
