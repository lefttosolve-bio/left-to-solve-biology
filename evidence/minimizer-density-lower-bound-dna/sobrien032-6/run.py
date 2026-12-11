"""Exact four-letter forward-sampling certificate for (w,k) = (3,10)."""

import json
from fractions import Fraction
from itertools import product

W, K = 3, 10
# Binary k-mers from best to worst, first bit most significant.
ORDER = (
    568, 585, 487, 401, 44, 111, 124, 637, 490, 61, 8, 47, 73, 12, 314, 586,
    69, 829, 613, 457, 383, 769, 328, 525, 716, 827, 58, 320, 233, 136, 13, 461,
    645, 462, 553, 43, 235, 780, 832, 303, 797, 448, 141, 349, 841, 972, 99, 894,
    648, 875, 72, 1003, 860, 892, 647, 331, 737, 353, 785, 878, 768, 783, 42, 605,
    354, 552, 997, 106, 105, 569, 937, 480, 810, 360, 172, 41, 357, 879, 853, 745,
    614, 78, 885, 343, 103, 104, 459, 189, 845, 239, 941, 381, 463, 64, 852, 867,
    365, 445, 460, 623, 133, 773, 45, 362, 481, 811, 957, 572, 57, 877, 361, 839,
    844, 652, 377, 109, 799, 952, 610, 237, 776, 685, 815, 847, 332, 458, 1002, 992,
    812, 336, 809, 65, 485, 618, 495, 101, 887, 169, 96, 893, 429, 393, 363, 505,
    337, 352, 56, 611, 843, 334, 135, 833, 856, 909, 257, 591, 269, 519, 609, 201,
    60, 559, 713, 968, 837, 589, 140, 492, 577, 313, 204, 876, 751, 779, 110, 619,
    863, 234, 748, 620, 895, 7, 622, 63, 749, 834, 868, 329, 1006, 317, 483, 621,
    869, 107, 137, 864, 325, 953, 588, 865, 477, 321, 1004, 453, 681, 889, 888, 26,
    75, 364, 1021, 871, 524, 870, 98, 777, 828, 537, 265, 508, 400, 1020, 71, 778,
    225, 824, 861, 581, 775, 874, 175, 846, 744, 793, 684, 1023, 765, 826, 631, 335,
    697, 636, 79, 93, 750, 862, 615, 717, 782, 187, 556, 1000, 883, 97, 831, 467,
    825, 173, 1, 584, 855, 767, 330, 74, 380, 608, 205, 102, 590, 973, 857, 849,
    649, 969, 9, 59, 840, 408, 746, 784, 520, 699, 653, 533, 866, 808, 612, 341,
    327, 253, 125, 984, 478, 67, 669, 465, 469, 696, 726, 355, 813, 356, 711, 781,
    728, 1010, 76, 597, 509, 747, 517, 664, 993, 599, 359, 587, 639, 999, 319, 108,
    693, 397, 498, 527, 345, 295, 238, 873, 718, 396, 489, 312, 872, 435, 981, 700,
    1007, 493, 255, 333, 542, 629, 576, 451, 886, 511, 789, 385, 627, 835, 367, 601,
    52, 897, 46, 452, 100, 501, 958, 575, 564, 512, 538, 633, 494, 617, 884, 578,
    127, 488, 213, 998, 592, 842, 129, 916, 499, 491, 995, 305, 482, 316, 484, 437,
    436, 387, 407, 372, 222, 823, 479, 529, 221, 593, 294, 376, 536, 290, 40, 960,
    791, 574, 82, 942, 1005, 535, 919, 616, 990, 704, 891, 668, 301, 389, 251, 701,
    987, 705, 449, 521, 735, 358, 27, 756, 428, 579, 209, 366, 174, 528, 89, 455,
    1001, 686, 191, 516, 583, 425, 854, 565, 5, 526, 507, 670, 523, 421, 224, 297,
    190, 441, 77, 996, 903, 456, 427, 422, 766, 557, 706, 659, 902, 707, 183, 37,
    881, 643, 770, 573, 570, 434, 419, 346, 433, 68, 792, 95, 438, 66, 694, 284,
    230, 914, 710, 820, 974, 543, 925, 412, 666, 677, 81, 300, 447, 471, 232, 786,
    203, 506, 299, 715, 236, 1022, 764, 734, 596, 912, 721, 759, 392, 31, 985, 398,
    177, 351, 38, 227, 194, 34, 931, 679, 805, 513, 502, 216, 675, 541, 689, 117,
    384, 304, 660, 983, 595, 164, 801, 818, 217, 184, 418, 994, 33, 152, 738, 324,
    807, 148, 817, 409, 240, 252, 262, 254, 185, 454, 170, 901, 404, 310, 260, 850,
    248, 285, 702, 258, 719, 256, 287, 640, 641, 848, 814, 762, 115, 920, 22, 691,
    956, 822, 929, 350, 165, 540, 687, 250, 144, 913, 279, 30, 142, 339, 395, 417,
    163, 1015, 443, 851, 930, 1018, 278, 244, 804, 116, 594, 167, 476, 228, 624, 655,
    49, 207, 338, 563, 971, 28, 157, 342, 989, 150, 440, 922, 3, 836, 515, 218,
    322, 918, 406, 55, 270, 546, 369, 370, 323, 504, 132, 497, 54, 249, 123, 1009,
    692, 967, 534, 11, 821, 1019, 582, 247, 899, 752, 600, 91, 795, 318, 308, 598,
    149, 371, 472, 927, 580, 936, 635, 830, 771, 709, 4, 975, 731, 545, 274, 905,
    223, 714, 991, 112, 245, 954, 763, 904, 414, 947, 911, 426, 547, 88, 554, 674,
    90, 411, 147, 159, 890, 1012, 450, 206, 134, 24, 394, 266, 268, 229, 676, 531,
    725, 276, 522, 698, 988, 180, 532, 671, 979, 199, 753, 607, 882, 646, 712, 1013,
    794, 155, 708, 348, 280, 326, 166, 965, 188, 551, 626, 566, 154, 683, 158, 272,
    315, 242, 131, 10, 128, 959, 946, 926, 160, 420, 130, 924, 518, 231, 1014, 602,
    966, 682, 757, 661, 720, 468, 289, 202, 196, 976, 464, 980, 399, 949, 644, 17,
    665, 928, 432, 48, 275, 430, 819, 940, 932, 368, 544, 15, 690, 732, 555, 283,
    503, 32, 293, 431, 210, 688, 405, 729, 379, 787, 23, 85, 880, 514, 309, 423,
    311, 571, 195, 774, 273, 915, 151, 950, 898, 179, 650, 977, 25, 122, 126, 638,
    118, 415, 410, 113, 743, 390, 378, 214, 802, 375, 263, 1016, 672, 656, 632, 6,
    288, 259, 114, 197, 500, 291, 1017, 92, 271, 934, 740, 53, 758, 83, 87, 723,
    18, 281, 859, 803, 539, 1011, 651, 703, 964, 36, 761, 657, 80, 955, 561, 16,
    29, 470, 736, 724, 606, 162, 604, 755, 816, 373, 241, 119, 200, 662, 678, 560,
    168, 739, 374, 62, 754, 86, 910, 630, 264, 634, 145, 788, 2, 796, 243, 176,
    939, 192, 212, 296, 120, 562, 727, 219, 978, 306, 948, 1008, 161, 94, 403, 896,
    70, 143, 906, 382, 178, 402, 211, 907, 742, 549, 139, 558, 962, 772, 347, 35,
    938, 50, 388, 208, 444, 186, 14, 246, 473, 146, 138, 733, 642, 344, 838, 663,
    667, 858, 292, 943, 961, 20, 220, 416, 84, 261, 21, 550, 530, 439, 182, 340,
    153, 741, 156, 486, 730, 181, 466, 496, 603, 510, 198, 121, 302, 386, 51, 193,
    226, 625, 567, 39, 760, 171, 424, 695, 215, 307, 475, 982, 806, 282, 19, 548,
    722, 680, 442, 970, 658, 474, 391, 986, 286, 963, 945, 446, 935, 923, 933, 298,
    944, 800, 790, 277, 654, 798, 413, 908, 917, 673, 921, 951, 267, 900, 628, 0,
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
