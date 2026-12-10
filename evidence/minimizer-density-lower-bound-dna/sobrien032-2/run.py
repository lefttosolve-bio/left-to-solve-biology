"""Exact certificate for the four-letter forward-sampling problem at (4,5)."""

import json
from fractions import Fraction
from itertools import product

W, K, SIGMA = 4, 5, 4
# Indexed by an eight-bit word, most significant position first.
BINARY = (
    "3323112200001111333333330000000022232222222222223333333311112232"
    "1123112211111131111131331111111122232222222222223033333311112231"
    "0003112200001111303000330000223000000020220022223033033300002200"
    "1111112211111131111131331111113122232222222222220033300311112230"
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
