"""Exact four-letter forward-sampling certificate for (w,k) = (4,9)."""

import json
from fractions import Fraction
from itertools import product

W, K = 4, 9
# Binary k-mers from best to worst, first bit most significant.
ORDER = (
    324, 231, 325, 356, 126, 180, 486, 225, 321, 97, 22, 116, 436, 118, 239, 359,
    161, 320, 258, 16, 330, 244, 99, 106, 117, 497, 366, 86, 373, 510, 278, 18,
    302, 340, 166, 498, 502, 30, 369, 290, 23, 20, 114, 357, 241, 6, 246, 14,
    84, 102, 262, 182, 350, 101, 308, 327, 500, 430, 370, 422, 100, 367, 286, 362,
    245, 113, 487, 342, 257, 358, 390, 254, 341, 372, 501, 261, 303, 374, 338, 352,
    82, 70, 107, 260, 38, 242, 230, 296, 414, 382, 150, 481, 438, 31, 1, 103,
    351, 21, 224, 355, 134, 295, 326, 98, 334, 363, 288, 111, 284, 335, 470, 276,
    17, 319, 238, 52, 78, 424, 293, 410, 158, 240, 96, 270, 273, 237, 282, 274,
    56, 406, 140, 473, 298, 417, 94, 289, 494, 89, 259, 33, 268, 75, 332, 420,
    174, 294, 297, 26, 110, 292, 427, 19, 347, 309, 431, 210, 122, 299, 281, 157,
    220, 104, 408, 354, 211, 285, 493, 310, 396, 279, 322, 318, 353, 264, 446, 277,
    465, 495, 421, 54, 280, 317, 115, 275, 123, 59, 198, 376, 160, 377, 178, 291,
    91, 271, 304, 265, 39, 13, 361, 253, 81, 272, 463, 25, 434, 219, 482, 263,
    92, 34, 333, 212, 287, 87, 171, 425, 433, 217, 156, 368, 462, 343, 143, 344,
    389, 190, 256, 90, 185, 121, 457, 69, 153, 181, 403, 10, 337, 469, 496, 331,
    491, 193, 300, 400, 441, 475, 168, 468, 307, 365, 28, 413, 401, 194, 383, 478,
    467, 399, 464, 12, 172, 388, 419, 216, 226, 329, 223, 71, 76, 316, 192, 209,
    183, 146, 426, 11, 83, 177, 29, 3, 381, 229, 167, 511, 72, 112, 386, 27,
    391, 15, 135, 454, 151, 73, 428, 58, 63, 360, 47, 450, 488, 448, 200, 283,
    163, 43, 188, 227, 55, 385, 269, 208, 105, 77, 395, 243, 131, 234, 85, 378,
    65, 137, 499, 170, 236, 5, 503, 349, 432, 407, 452, 311, 471, 130, 175, 80,
    205, 232, 339, 251, 477, 144, 93, 455, 323, 415, 128, 9, 328, 440, 184, 24,
    169, 266, 472, 336, 456, 136, 152, 416, 2, 60, 147, 492, 176, 459, 235, 484,
    119, 489, 215, 409, 179, 203, 207, 149, 435, 155, 402, 252, 133, 53, 127, 444,
    443, 379, 346, 214, 108, 449, 458, 314, 508, 139, 129, 36, 429, 384, 186, 202,
    490, 145, 476, 506, 250, 141, 213, 233, 509, 411, 191, 148, 483, 154, 249, 138,
    387, 313, 74, 267, 173, 460, 204, 398, 67, 50, 507, 442, 165, 8, 248, 479,
    453, 348, 371, 42, 405, 301, 375, 95, 466, 49, 109, 40, 447, 397, 79, 48,
    164, 439, 201, 437, 423, 68, 474, 306, 418, 394, 445, 124, 195, 451, 412, 41,
    222, 197, 64, 393, 4, 57, 228, 255, 120, 199, 206, 505, 461, 404, 159, 162,
    44, 66, 364, 392, 51, 46, 312, 345, 125, 35, 187, 380, 61, 189, 196, 37,
    504, 315, 247, 45, 305, 480, 132, 7, 32, 485, 142, 221, 218, 88, 62, 0,
)


def make_binary_table():
    """Sample the leftmost best-ranked k-bit word in each binary window."""
    k_mask = (1 << K) - 1
    if sorted(ORDER) != list(range(1 << K)):
        raise ValueError("the k-mer order is not a permutation")
    rank = [0] * len(ORDER)
    for position, word in enumerate(ORDER):
        rank[word] = position

    table = bytearray()
    for mask in range(1 << (W + K - 1)):
        best_rank = len(ORDER)
        offset = 0
        for start in range(W):
            kmer = (mask >> (W - 1 - start)) & k_mask
            if rank[kmer] < best_rank:
                best_rank = rank[kmer]
                offset = start
        table.append(offset)
    if table[1 << (W + K - 2)] != 0 or table[1] != W - 1:
        raise ValueError("invalid singleton boundary offsets")
    return table


def make_dna_table(binary):
    """Expand the least-letter rule in lexicographic order, six letters at a time."""
    half_length = (W + K - 1) // 2
    halves = []
    for word in product(range(4), repeat=half_length):
        least = min(word)
        mask = 0
        for letter in word:
            mask = (mask << 1) | (letter == least)
        halves.append((least, mask))

    # Prefixes with the same least letter and mask have the same suffix block.
    blocks = {}
    for prefix in dict.fromkeys(halves):
        first_min, first_mask = prefix
        high_bits = first_mask << half_length
        block = bytearray()
        for last_min, last_mask in halves:
            if first_min < last_min:
                mask = high_bits
            elif last_min < first_min:
                mask = last_mask
            else:
                mask = high_bits | last_mask
            block.append(binary[mask])
        blocks[prefix] = bytes(block)
    return b"".join(blocks[prefix] for prefix in halves)


def bound_count(size, n):
    # Words of least period p occur in rotation classes of exactly p words.
    primitive = {}
    bound = 0
    for p in range(1, n + 1):
        if n % p:
            continue
        shorter = sum(count for d, count in primitive.items() if p % d == 0)
        primitive[p] = size**p - shorter
        necklaces, remainder = divmod(primitive[p], p)
        if remainder:
            raise ArithmeticError("nonintegral necklace count")
        bound += necklaces * ((p + W - 1) // W)
    return bound


def verify(table, size):
    n = W + K
    windows = size**(n - 1)
    contexts = size**n
    if len(table) != windows or max(table) >= W:
        raise ValueError("invalid offset table")

    charged = 0
    for word in range(contexts):
        # Fixed-length base-size words, first letter most significant.
        before = table[word // size]
        after = table[word % windows] + 1
        if before > after:
            raise ValueError(f"forward violation at base-{size} context {word}")
        charged += before != after

    bound = bound_count(size, n)
    if charged != bound:
        raise ValueError(f"{charged} charged contexts, lower bound is {bound}")
    print(f"alphabet={size} w={W} k={K} contexts={contexts} "
          f"violations=0 charged={charged} bound={bound}")
    return Fraction(charged, contexts)


def main():
    binary = make_binary_table()
    verify(binary, 2)
    density = str(verify(make_dna_table(binary), 4))
    print(json.dumps({"interval": [density, density]}))


if __name__ == "__main__":
    main()
