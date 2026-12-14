"""Certified optimal-density forward sampling scheme for DNA k-mers.

Problem: minimizer-density-lower-bound-dna, case (w, k, sigma) = (5, 6, 4).
The scheme is a least-letter mask rule: for any 10-letter DNA window, mark
every position holding the least letter under A < C < G < T, read the ten
marks as a binary integer (first position most significant), and return
the corresponding entry of the 1024-entry table T below in {0,1,2,3,4}.
All arithmetic is exact integer arithmetic; there are no floats.

The program does not trust the search that found T.  It enumerates all
4^11 = 4,194,304 length-11 DNA contexts S, computes u = S[:10] and
v = S[1:], verifies the forward condition f(u) <= f(v) + 1 for every S,
counts a context as charged exactly when f(u) != f(v) + 1, and asserts
that the count equals the exact Kille et al. necklace bound
sum_{p | 11} M_4(p) * ceil(p / 5) = 4 + 381300 * 3 = 1,143,904.
The density is therefore 1143904 / 4^11 = 35747 / 131072 exactly.
"""
import json
from array import array
from fractions import Fraction

W, K, SIGMA = 5, 6, 4
N = W + K            # 11
L = N - 1            # 10
ALPHA = SIGMA

T = (
    "44332222111111110044004020000000444433333342333311443344314433443433333322222222224433442222222244443333224233332244334422423343"
    "22332222222222221114111111111111114133332222333311141111111111113333333322222222111433442222222214443333222233331111334422223342"
    "14332222111111111111111411111111044033330000003000000000004000003433333322222222114411442222222204403333004033000040000020400040"
    "22332222222222221111114111111111040433332222333311111144111111413433333322222222111433442222222204443333222233331111111422223341"
    "00332222111111110044000420400000004430330040333300443040304030403433333322222222224433442222222244443333224233332244334422403343"
    "22332222222222221144111111111111004433330020333311441141111111113433333322222222114433442222222244443333224033331144334422223342"
    "11112222111111111114114111111111000030030000330000403040000000003433333322222222114411412222222200443303004033330044000420003340"
    "22332222222222221111114111111111040433332222333311111111111111413433333322222222114433442222222204043303204000331111111122223340"
)
T = tuple(int(ch) for ch in T)
assert len(T) == 1 << L
assert min(T) == 0 and max(T) == W - 1


def ceil_div(a, b):
    return -((-a) // b)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(e):
    # exact Mobius function by trial division
    if e == 1:
        return 1
    p = 2
    factors = 0
    x = e
    while p * p <= x:
        if x % p == 0:
            x //= p
            factors += 1
            if x % p == 0:
                return 0
        p += 1
    if x > 1:
        factors += 1
    return -1 if factors % 2 else 1


def necklace_bound(q, w, n):
    total = 0
    for p in divisors(n):
        num = 0
        for e in divisors(p):
            num += mobius(e) * (q ** (p // e))
        assert num % p == 0
        M = num // p
        total += M * ceil_div(p, w)
    return total


def mask_table(length):
    # mask of a context: bit (length-1-i) is 1 iff position i holds the minimum letter
    mins = [0, 1, 2, 3]          # length-1 contexts, min digit
    masks = [1, 1, 1, 1]         # length-1 contexts, mask 1
    for _ in range(1, length):
        nm = []
        nk = []
        ap_m = nm.append
        ap_k = nk.append
        for idx in range(len(mins)):
            mn = mins[idx]
            shifted = masks[idx] << 1
            for d in range(ALPHA):
                if d > mn:
                    ap_m(mn)
                    ap_k(shifted)
                elif d == mn:
                    ap_m(mn)
                    ap_k(shifted | 1)
                else:
                    ap_m(d)
                    ap_k(1)
        mins, masks = nm, nk
    return masks


def binary_check():
    # The binary lift criterion: T is forward and tight on every binary class.
    assert T[1] == W - 1            # sole mark at the right end
    assert T[1 << (L - 1)] == 0     # sole mark at the left end
    charged = 0
    for word in range(1 << N):
        a = T[word >> 1]
        b = T[word & ((1 << L) - 1)]
        assert a <= b + 1
        if a != b + 1:
            charged += 1
    assert charged == necklace_bound(2, W, N) == 560
    return charged


def main():
    binary_check()
    masks = mask_table(L)
    assert len(masks) == SIGMA ** L
    # check that mask 0 never occurs for a DNA context
    assert 0 not in masks

    charged = 0
    total = SIGMA ** N
    lowmask = SIGMA ** L - 1
    for word in range(total):
        u = word >> 2
        v = word & lowmask
        a = T[masks[u]]
        b = T[masks[v]]
        if a > b + 1:
            raise AssertionError(("forward violation", word, a, b))
        if a != b + 1:
            charged += 1

    bound = necklace_bound(SIGMA, W, N)
    assert charged == bound == 1143904
    density = Fraction(charged, total)
    assert density == Fraction(35747, 131072)
    print(json.dumps({"interval": [str(density), str(density)]}))


if __name__ == "__main__":
    main()
