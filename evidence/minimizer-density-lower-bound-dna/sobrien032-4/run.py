"""Exact certificate for the four-letter forward-sampling problem at (5,6)."""

import json
from fractions import Fraction
from itertools import product

W, K, SIGMA = 5, 6, 4
# Indexed by a ten-bit word, most significant position first.
BINARY = (
    "2434243311332222004424221111111144443434113311110000400000000000"
    "3334333322332233004424222030340444443434333334331134243434342434"
    "2222223322222222111122221111222244443434113311411144244422334434"
    "3334333322332233222222222233222240442434113322332233243411332234"
    "1114111111132222111111111111111100440000111111110000400011111111"
    "3334333322332233000022222000330000043333113333331111243433332233"
    "2222223322222222111122221111222241443434111111111111244411111131"
    "3334333311332233000022221111222241442234113322330000243411112233"
    "0000203310002000000000221111111140403030000300000000400000000000"
    "3334333322332233000024202000340044443434333334330000200034002400"
    "2222223322222222111122221111222244443434113311411144244422224434"
    "3334333322332233000022222222222240442434113322332232243411112234"
    "1111111111132222111111111111111140443434111111110000400011111111"
    "3334333322332233000020202000330040443434113333330000200030002200"
    "2222223322222222000022221111222244443434111111410000200011111131"
    "3334333311332233000022221111222244442434113322330000200011112234"
)


def make_table():
    length = W + K - 1
    binary = bytes(int(digit) for digit in BINARY)
    if len(binary) != 2**length or max(binary) >= W:
        raise ValueError("invalid binary seed")
    table = bytearray()
    for word in product(range(SIGMA), repeat=length):
        least = min(word)
        mask = 0
        for letter in word:
            mask = 2 * mask + (letter == least)
        table.append(binary[mask])
    if len(table) != SIGMA**length or max(table) >= W:
        raise ValueError("invalid four-letter table")
    return table


def bound_count(n):
    # Primitive words of period p split into rotation classes of exactly p words.
    primitive = {}
    bound = 0
    for p in range(1, n + 1):
        if n % p:
            continue
        shorter = sum(count for d, count in primitive.items() if p % d == 0)
        primitive[p] = SIGMA**p - shorter
        necklaces, remainder = divmod(primitive[p], p)
        if remainder:
            raise ArithmeticError("nonintegral necklace count")
        bound += necklaces * ((p + W - 1) // W)
    return bound


def main():
    table = make_table()
    n = W + K
    windows = len(table)
    contexts = SIGMA**n
    charged = 0
    for word in range(contexts):
        # First-letter-most-significant base four, including leading A's.
        before = table[word // SIGMA]
        after = table[word % windows] + 1
        if before > after:
            raise ValueError(f"forward violation at context {word}")
        charged += before != after
    bound = bound_count(n)
    if charged != bound:
        raise ValueError(f"{charged} charged contexts, lower bound is {bound}")
    density = str(Fraction(charged, contexts))
    print(f"w={W} k={K} contexts={contexts} violations=0 charged={charged} bound={bound}")
    print(json.dumps({"interval": [density, density]}))


if __name__ == "__main__":
    main()
