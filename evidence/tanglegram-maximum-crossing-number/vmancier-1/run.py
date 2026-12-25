"""Certified lower bound gamma(16) >= 48 for tanglegram-maximum-crossing-number.

Beats the published lower bound gamma(16) >= 44 (Czabarka-Liu-Szekely 2024,
Electron. J. Combin. 31 P1.57) by 4 crossings.

Tanglegram T = (L, R, PERM) of size n = 16:
- L and R are both complete balanced rooted binary trees on 16 leaves (0..15).
- Matching PERM maps leaf i of L to leaf PERM[i] of R:
    PERM = [11, 5, 15, 2, 0, 9, 7, 12, 1, 14, 10, 6, 13, 4, 3, 8]

Exact verification:
For every fixed layout of L, the crossing status of any pair of matching edges
depends only on the flip at their lowest common ancestor in R, so:
    crt(T) = min over 2^(n-2) non-root flip layouts of L
             of sum over internal nodes v of R of min(x_v, a_v*b_v - x_v)
where x_v is the number of pairs (u in left(v), w in right(v)) with u appearing
before w in the L-layout, and a_v = |left(v)|, b_v = |right(v)|.

Dependencies: Python 3.12 standard library only (integer arithmetic, no floats).
Prints {"interval": ["48", "48"]} on the last line.
"""
import json

N = 16
PERM = [11, 5, 15, 2, 0, 9, 7, 12, 1, 14, 10, 6, 13, 4, 3, 8]


def balanced_tree(leaves):
    if len(leaves) == 1:
        return leaves[0]
    mid = len(leaves) // 2
    return (balanced_tree(leaves[:mid]), balanced_tree(leaves[mid:]))


def internal_masks(tree):
    """Return list of (left_mask, right_mask, a*b) for every internal node."""
    res = []

    def dfs(node):
        if isinstance(node, int):
            return 1 << node, 1
        lm, la = dfs(node[0])
        rm, ra = dfs(node[1])
        res.append((lm, rm, la * ra))
        return lm | rm, la + ra

    dfs(tree)
    return res


def exact_crt(perm):
    assert len(perm) == N and sorted(perm) == list(range(N)), "Invalid matching"
    r_tree = balanced_tree(list(range(N)))
    r_nodes = internal_masks(r_tree)
    n_r = len(r_nodes)

    # Build L internal nodes (lo, mid, hi, is_root)
    l_nodes = []

    def build(lo, hi, is_root=False):
        if hi - lo == 1:
            return
        mid = (lo + hi) // 2
        build(lo, mid, False)
        build(mid, hi, False)
        l_nodes.append((lo, mid, hi, is_root))

    build(0, N, True)

    base = [0] * n_r
    as_ = []
    bs_ = []
    for lo, mid, hi, is_root in l_nodes:
        lm = 0
        rm = 0
        for i in range(lo, mid):
            lm |= 1 << perm[i]
        for i in range(mid, hi):
            rm |= 1 << perm[i]
        av = []
        bv = []
        for l_r, r_r, _ in r_nodes:
            av.append((lm & l_r).bit_count() * (rm & r_r).bit_count())
            bv.append((lm & r_r).bit_count() * (rm & l_r).bit_count())
        if is_root:
            base = av
        else:
            as_.append(av)
            bs_.append(bv)

    n_f = len(as_)
    assert n_f == N - 2  # 14 non-root internal nodes -> 16384 layouts

    cur = list(base)
    for fi in range(n_f):
        av = as_[fi]
        for k in range(n_r):
            cur[k] += av[k]

    ab = [node[2] for node in r_nodes]
    best = sum(min(cur[k], ab[k] - cur[k]) for k in range(n_r))

    sparse_d = [
        [(k, bs_[fi][k] - as_[fi][k]) for k in range(n_r) if bs_[fi][k] != as_[fi][k]]
        for fi in range(n_f)
    ]

    prev_g = 0
    for i in range(1, 1 << n_f):
        g = i ^ (i >> 1)
        diff = g ^ prev_g
        fi = diff.bit_length() - 1
        sgn = 1 if (g & diff) else -1
        for k, d in sparse_d[fi]:
            cur[k] += sgn * d
        s = 0
        for k in range(n_r):
            x = cur[k]
            y = ab[k] - x
            s += x if x < y else y
        if s < best:
            best = s
        prev_g = g

    return best


def main():
    crt = exact_crt(PERM)
    assert crt == 48, f"Expected crt=48, got {crt}"
    print(json.dumps({"interval": [str(crt), str(crt)]}))


if __name__ == "__main__":
    main()
