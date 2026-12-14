"""mrcoven94-4. Exact height-16 and height-15 tanglegram witnesses.
Adapted from mrcoven94-3, dotneet-1 and dotneet-2 (CC BY-SA 4.0).
The H128 verifier and dual data are adapted from Maciej Nowicki and Eve,
https://doi.org/10.5281/zenodo.22017544 (CC BY 4.0). See README.md.
"""

if not __debug__:
    raise SystemExit(1)

import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import base64
import itertools
import json
import lzma
from collections import Counter, defaultdict, deque
from functools import cache, lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt
from struct import pack
import numpy as np

# Integer adaptation of Nowicki and Eve, Zenodo 22017544, rc2.
# Dual coefficients below are numerators in units of 1/384.
DUALS = [
    ([-744, 36, 36, -21, -21, -1344, -1344], [0, 0]),
    ([-756, 36, 48, -21, -24, -1344, -1152], [0, -768]),
    ([-660, 36, 0, -21, -24, -1344, -768], [0, 0]),
    ([-2148, 12, -24, -15, -18, -192, 384], [0, 0]),
    ([-2904, 12, -36, -15, -15, -192, 960], [0, 0]),
    ([-756, 48, 36, -24, -21, -1152, -1344], [-768, 0]),
    ([-768, 48, 48, -24, -24, -1152, -1152], [-768, -768]),
    ([-2160, 24, -24, -18, -18, 0, 384], [-768, 0]),
    ([-2916, 24, -36, -18, -15, 0, 960], [-768, 0]),
    ([-660, 0, 36, -24, -21, -768, -1344], [0, 0]),
    ([-2160, -24, 24, -18, -18, 384, 0], [0, -768]),
    ([-2064, -24, -24, -18, -18, 384, 384], [0, 0]),
    ([-2820, -24, -36, -18, -15, 384, 960], [0, 0]),
    ([-2148, -24, 12, -18, -15, 384, -192], [0, 0]),
    ([-2904, -36, 12, -15, -15, 960, -192], [0, 0]),
    ([-2916, -36, 24, -15, -18, 960, 0], [0, -768]),
    ([-2820, -36, -24, -15, -18, 960, 384], [0, 0]),
    ([-3576, -36, -36, -15, -15, 960, 960], [0, 0]),
    ([-2184, 24, 0, -18, -24, 0, 768], [-768, 0]),
    ([-1664, -16, 32, -20, -20, 0, -384], [0, -768]),
    ([-2088, -24, 0, -18, -24, 384, 768], [0, 0]),
    ([-2844, -36, 0, -15, -24, 960, 768], [0, 0]),
    ([-2184, 0, 24, -24, -18, 768, 0], [0, -768]),
    ([-2088, 0, -24, -24, -18, 768, 384], [0, 0]),
    ([-2844, 0, -36, -24, -15, 768, 960], [0, 0]),
    ([-672, 48, 0, -24, -24, -1152, -768], [-768, 0]),
    ([-672, 0, 48, -24, -24, -768, -1152], [0, -768]),
    ([-2112, 0, 0, -24, -24, 768, 768], [0, 0]),
]
PARAMETERS = {
    (-1, -1, 0, 0): 0,
    (-1, -1, 0, 16): 1,
    (-1, -1, 0, 24): 2,
    (-1, -1, 0, 28): 2,
    (-1, -1, 0, 32): 2,
    (-1, -1, 0, 36): 2,
    (-1, -1, 0, 40): 3,
    (-1, -1, 0, 48): 3,
    (-1, -1, 0, 64): 4,
    (-1, -1, 16, 0): 5,
    (-1, -1, 16, 16): 6,
    (-1, -1, 16, 24): 7,
    (-1, -1, 16, 28): 7,
    (-1, -1, 16, 32): 7,
    (-1, -1, 16, 36): 7,
    (-1, -1, 16, 40): 7,
    (-1, -1, 16, 48): 7,
    (-1, -1, 16, 64): 8,
    (-1, -1, 24, 0): 9,
    (-1, -1, 24, 16): 10,
    (-1, -1, 24, 24): 11,
    (-1, -1, 24, 28): 11,
    (-1, -1, 24, 32): 11,
    (-1, -1, 24, 36): 11,
    (-1, -1, 24, 40): 11,
    (-1, -1, 24, 48): 11,
    (-1, -1, 24, 64): 12,
    (-1, -1, 28, 0): 9,
    (-1, -1, 28, 16): 10,
    (-1, -1, 28, 24): 11,
    (-1, -1, 28, 28): 11,
    (-1, -1, 28, 32): 11,
    (-1, -1, 28, 36): 11,
    (-1, -1, 28, 40): 11,
    (-1, -1, 28, 48): 11,
    (-1, -1, 28, 64): 12,
    (-1, -1, 32, 0): 9,
    (-1, -1, 32, 16): 10,
    (-1, -1, 32, 24): 11,
    (-1, -1, 32, 28): 11,
    (-1, -1, 32, 32): 11,
    (-1, -1, 32, 36): 11,
    (-1, -1, 32, 40): 11,
    (-1, -1, 32, 48): 11,
    (-1, -1, 32, 64): 12,
    (-1, -1, 36, 0): 9,
    (-1, -1, 36, 16): 10,
    (-1, -1, 36, 24): 11,
    (-1, -1, 36, 28): 11,
    (-1, -1, 36, 32): 11,
    (-1, -1, 36, 36): 11,
    (-1, -1, 36, 40): 11,
    (-1, -1, 36, 48): 11,
    (-1, -1, 36, 64): 12,
    (-1, -1, 40, 0): 13,
    (-1, -1, 40, 16): 10,
    (-1, -1, 40, 24): 11,
    (-1, -1, 40, 28): 11,
    (-1, -1, 40, 32): 11,
    (-1, -1, 40, 36): 11,
    (-1, -1, 40, 40): 11,
    (-1, -1, 40, 48): 11,
    (-1, -1, 40, 64): 12,
    (-1, -1, 48, 0): 13,
    (-1, -1, 48, 16): 10,
    (-1, -1, 48, 24): 11,
    (-1, -1, 48, 28): 11,
    (-1, -1, 48, 32): 11,
    (-1, -1, 48, 36): 11,
    (-1, -1, 48, 40): 11,
    (-1, -1, 48, 48): 11,
    (-1, -1, 48, 64): 12,
    (-1, -1, 64, 0): 14,
    (-1, -1, 64, 16): 15,
    (-1, -1, 64, 24): 16,
    (-1, -1, 64, 28): 16,
    (-1, -1, 64, 32): 16,
    (-1, -1, 64, 36): 16,
    (-1, -1, 64, 40): 16,
    (-1, -1, 64, 48): 16,
    (-1, -1, 64, 64): 17,
    (-1, 1, 0, 0): 0,
    (-1, 1, 0, 16): 1,
    (-1, 1, 0, 24): 2,
    (-1, 1, 0, 28): 2,
    (-1, 1, 0, 32): 2,
    (-1, 1, 0, 36): 2,
    (-1, 1, 0, 40): 2,
    (-1, 1, 0, 48): 3,
    (-1, 1, 0, 64): 3,
    (-1, 1, 16, 0): 5,
    (-1, 1, 16, 16): 6,
    (-1, 1, 16, 28): 7,
    (-1, 1, 16, 32): 7,
    (-1, 1, 16, 36): 7,
    (-1, 1, 16, 40): 7,
    (-1, 1, 16, 48): 7,
    (-1, 1, 16, 64): 18,
    (-1, 1, 24, 0): 9,
    (-1, 1, 24, 16): 19,
    (-1, 1, 24, 24): 11,
    (-1, 1, 24, 28): 11,
    (-1, 1, 24, 32): 11,
    (-1, 1, 24, 36): 11,
    (-1, 1, 24, 40): 11,
    (-1, 1, 24, 48): 11,
    (-1, 1, 24, 64): 20,
    (-1, 1, 28, 0): 9,
    (-1, 1, 28, 16): 10,
    (-1, 1, 28, 24): 11,
    (-1, 1, 28, 28): 11,
    (-1, 1, 28, 32): 11,
    (-1, 1, 28, 36): 11,
    (-1, 1, 28, 40): 11,
    (-1, 1, 28, 48): 11,
    (-1, 1, 28, 64): 20,
    (-1, 1, 32, 0): 9,
    (-1, 1, 32, 16): 10,
    (-1, 1, 32, 24): 11,
    (-1, 1, 32, 28): 11,
    (-1, 1, 32, 32): 11,
    (-1, 1, 32, 36): 11,
    (-1, 1, 32, 40): 11,
    (-1, 1, 32, 48): 11,
    (-1, 1, 32, 64): 20,
    (-1, 1, 36, 0): 9,
    (-1, 1, 36, 16): 10,
    (-1, 1, 36, 24): 11,
    (-1, 1, 36, 28): 11,
    (-1, 1, 36, 32): 11,
    (-1, 1, 36, 36): 11,
    (-1, 1, 36, 40): 11,
    (-1, 1, 36, 48): 11,
    (-1, 1, 36, 64): 20,
    (-1, 1, 40, 0): 9,
    (-1, 1, 40, 16): 10,
    (-1, 1, 40, 24): 11,
    (-1, 1, 40, 28): 11,
    (-1, 1, 40, 32): 11,
    (-1, 1, 40, 36): 11,
    (-1, 1, 40, 40): 11,
    (-1, 1, 40, 48): 11,
    (-1, 1, 40, 64): 20,
    (-1, 1, 48, 0): 13,
    (-1, 1, 48, 16): 10,
    (-1, 1, 48, 24): 11,
    (-1, 1, 48, 28): 11,
    (-1, 1, 48, 32): 11,
    (-1, 1, 48, 36): 11,
    (-1, 1, 48, 40): 11,
    (-1, 1, 48, 48): 11,
    (-1, 1, 48, 64): 20,
    (-1, 1, 64, 0): 14,
    (-1, 1, 64, 16): 15,
    (-1, 1, 64, 24): 16,
    (-1, 1, 64, 28): 16,
    (-1, 1, 64, 32): 16,
    (-1, 1, 64, 36): 16,
    (-1, 1, 64, 40): 16,
    (-1, 1, 64, 48): 16,
    (-1, 1, 64, 64): 21,
    (1, -1, 0, 0): 0,
    (1, -1, 0, 16): 1,
    (1, -1, 0, 24): 2,
    (1, -1, 0, 28): 2,
    (1, -1, 0, 32): 2,
    (1, -1, 0, 36): 2,
    (1, -1, 0, 40): 2,
    (1, -1, 0, 48): 3,
    (1, -1, 0, 64): 4,
    (1, -1, 16, 0): 5,
    (1, -1, 16, 16): 6,
    (1, -1, 16, 24): 7,
    (1, -1, 16, 28): 7,
    (1, -1, 16, 32): 7,
    (1, -1, 16, 36): 7,
    (1, -1, 16, 40): 7,
    (1, -1, 16, 48): 7,
    (1, -1, 16, 64): 8,
    (1, -1, 24, 0): 9,
    (1, -1, 24, 24): 11,
    (1, -1, 24, 28): 11,
    (1, -1, 24, 32): 11,
    (1, -1, 24, 36): 11,
    (1, -1, 24, 40): 11,
    (1, -1, 24, 48): 11,
    (1, -1, 24, 64): 12,
    (1, -1, 28, 0): 9,
    (1, -1, 28, 16): 10,
    (1, -1, 28, 24): 11,
    (1, -1, 28, 28): 11,
    (1, -1, 28, 32): 11,
    (1, -1, 28, 36): 11,
    (1, -1, 28, 40): 11,
    (1, -1, 28, 48): 11,
    (1, -1, 28, 64): 12,
    (1, -1, 32, 0): 9,
    (1, -1, 32, 16): 10,
    (1, -1, 32, 24): 11,
    (1, -1, 32, 28): 11,
    (1, -1, 32, 32): 11,
    (1, -1, 32, 36): 11,
    (1, -1, 32, 40): 11,
    (1, -1, 32, 48): 11,
    (1, -1, 32, 64): 12,
    (1, -1, 36, 0): 9,
    (1, -1, 36, 16): 10,
    (1, -1, 36, 24): 11,
    (1, -1, 36, 28): 11,
    (1, -1, 36, 32): 11,
    (1, -1, 36, 36): 11,
    (1, -1, 36, 40): 11,
    (1, -1, 36, 48): 11,
    (1, -1, 36, 64): 12,
    (1, -1, 40, 0): 9,
    (1, -1, 40, 16): 10,
    (1, -1, 40, 24): 11,
    (1, -1, 40, 28): 11,
    (1, -1, 40, 32): 11,
    (1, -1, 40, 36): 11,
    (1, -1, 40, 40): 11,
    (1, -1, 40, 48): 11,
    (1, -1, 40, 64): 12,
    (1, -1, 48, 0): 13,
    (1, -1, 48, 16): 10,
    (1, -1, 48, 24): 11,
    (1, -1, 48, 28): 11,
    (1, -1, 48, 32): 11,
    (1, -1, 48, 36): 11,
    (1, -1, 48, 40): 11,
    (1, -1, 48, 48): 11,
    (1, -1, 48, 64): 12,
    (1, -1, 64, 0): 13,
    (1, -1, 64, 16): 22,
    (1, -1, 64, 24): 23,
    (1, -1, 64, 28): 23,
    (1, -1, 64, 32): 23,
    (1, -1, 64, 36): 23,
    (1, -1, 64, 40): 23,
    (1, -1, 64, 48): 23,
    (1, -1, 64, 64): 24,
    (1, 1, 0, 0): 0,
    (1, 1, 0, 16): 1,
    (1, 1, 0, 24): 2,
    (1, 1, 0, 28): 2,
    (1, 1, 0, 32): 2,
    (1, 1, 0, 36): 2,
    (1, 1, 0, 40): 2,
    (1, 1, 0, 48): 3,
    (1, 1, 0, 64): 3,
    (1, 1, 16, 0): 5,
    (1, 1, 16, 16): 6,
    (1, 1, 16, 24): 25,
    (1, 1, 16, 28): 7,
    (1, 1, 16, 32): 7,
    (1, 1, 16, 36): 7,
    (1, 1, 16, 40): 7,
    (1, 1, 16, 48): 7,
    (1, 1, 16, 64): 18,
    (1, 1, 24, 0): 9,
    (1, 1, 24, 16): 26,
    (1, 1, 24, 32): 11,
    (1, 1, 24, 36): 11,
    (1, 1, 24, 40): 11,
    (1, 1, 24, 48): 11,
    (1, 1, 24, 64): 20,
    (1, 1, 28, 0): 9,
    (1, 1, 28, 16): 10,
    (1, 1, 28, 28): 11,
    (1, 1, 28, 32): 11,
    (1, 1, 28, 36): 11,
    (1, 1, 28, 40): 11,
    (1, 1, 28, 48): 11,
    (1, 1, 28, 64): 20,
    (1, 1, 32, 0): 9,
    (1, 1, 32, 16): 10,
    (1, 1, 32, 24): 11,
    (1, 1, 32, 28): 11,
    (1, 1, 32, 32): 11,
    (1, 1, 32, 36): 11,
    (1, 1, 32, 40): 11,
    (1, 1, 32, 48): 11,
    (1, 1, 32, 64): 20,
    (1, 1, 36, 0): 9,
    (1, 1, 36, 16): 10,
    (1, 1, 36, 24): 11,
    (1, 1, 36, 28): 11,
    (1, 1, 36, 32): 11,
    (1, 1, 36, 36): 11,
    (1, 1, 36, 40): 11,
    (1, 1, 36, 48): 11,
    (1, 1, 36, 64): 20,
    (1, 1, 40, 0): 9,
    (1, 1, 40, 16): 10,
    (1, 1, 40, 24): 11,
    (1, 1, 40, 28): 11,
    (1, 1, 40, 32): 11,
    (1, 1, 40, 36): 11,
    (1, 1, 40, 40): 11,
    (1, 1, 40, 48): 11,
    (1, 1, 40, 64): 20,
    (1, 1, 48, 0): 13,
    (1, 1, 48, 16): 10,
    (1, 1, 48, 24): 11,
    (1, 1, 48, 28): 11,
    (1, 1, 48, 32): 11,
    (1, 1, 48, 36): 11,
    (1, 1, 48, 40): 11,
    (1, 1, 48, 48): 11,
    (1, 1, 48, 64): 20,
    (1, 1, 64, 0): 13,
    (1, 1, 64, 16): 22,
    (1, 1, 64, 24): 23,
    (1, 1, 64, 28): 23,
    (1, 1, 64, 32): 23,
    (1, 1, 64, 36): 23,
    (1, 1, 64, 40): 23,
    (1, 1, 64, 48): 23,
    (1, 1, 64, 64): 27,
}
THRESHOLDS = [
    {
        "name": "YY_r2_upper",
        "key": [1, 1, 24, 24],
        "side": 0,
        "mode": "upper",
        "target": "18",
        "y": [-1080, 12, -12, -9, -9, 0, 192],
        "lambda": [0, 0, -192],
    },
    {
        "name": "YW_Y_upper",
        "key": [1, 1, 24, 28],
        "side": 0,
        "mode": "upper",
        "target": "16",
        "y": [-1080, 12, -12, -9, -9, 0, 192],
        "lambda": [0, 0, -192],
    },
    {
        "name": "YW_W_lower",
        "key": [1, 1, 24, 28],
        "side": 1,
        "mode": "lower",
        "target": "18",
        "y": [48, 0, -24, 0, 0, 0, 192],
        "lambda": [0, 0, 0],
    },
    {
        "name": "YW_W_upper",
        "key": [1, 1, 24, 28],
        "side": 1,
        "mode": "upper",
        "target": "18",
        "y": [-1080, -12, 12, -9, -9, 192, 0],
        "lambda": [0, 0, -192],
    },
    {
        "name": "YZ_Y_upper",
        "key": [1, -1, 24, 16],
        "side": 0,
        "mode": "upper",
        "target": "16",
        "y": [-1128, 12, 12, -9, -9, 0, 0],
        "lambda": [0, -384, -192],
    },
    {
        "name": "YZ_Z_upper",
        "key": [1, -1, 24, 16],
        "side": 1,
        "mode": "upper",
        "target": "22",
        "y": [-1080, -12, 12, -9, -9, 192, 0],
        "lambda": [0, 0, -192],
    },
]
ORBIT = [
    {
        "rep_hex": "0xeeb48722114b8722",
        "orbit_size": 15360,
        "intersection_with_QY": 6,
        "lp_lower_bound": "500/3",
        "y": [
            1024,
            -1536,
            1152,
            -1536,
            0,
            0,
            24,
            16,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            24,
            16,
            24,
            16,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -8,
            0,
            0,
            8,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            8,
            0,
            8,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -8,
            0,
            -8,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -8,
            8,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            8,
            0,
            8,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            8,
            -8,
            0,
        ],
        "lambda": [
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -1024,
            0,
            0,
            0,
            0,
            0,
            -1024,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            0,
            0,
            -1024,
            0,
            0,
            -1024,
            0,
            -1536,
            0,
            0,
            0,
            -1024,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1024,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -1024,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -1024,
            0,
            0,
            -1024,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            -1024,
            0,
            -1536,
            0,
            0,
            0,
            -1024,
            0,
            0,
            -1024,
            -1536,
            0,
            0,
        ],
    },
    {
        "rep_hex": "0x333ca5559666000f",
        "orbit_size": 15360,
        "intersection_with_QY": 6,
        "lp_lower_bound": "158",
        "y": [
            576,
            -1920,
            768,
            -1536,
            0,
            0,
            0,
            0,
            30,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            6,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            6,
            0,
            0,
            0,
            -6,
            0,
            -30,
            0,
            0,
            0,
            30,
            0,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            0,
            0,
            12,
            0,
            0,
            0,
            12,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            12,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -12,
            0,
            0,
            0,
            12,
        ],
        "lambda": [
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            -768,
            -768,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            -768,
            -768,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            -768,
            -768,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -768,
            -768,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            -1536,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            -1536,
            0,
            0,
            0,
            0,
        ],
    },
]


def fwht(a):
    a = list(map(int, a))
    n = len(a)
    h = 1
    while h < n:
        for i in range(0, n, 2 * h):
            for j in range(i, i + h):
                x, y = a[j], a[j + h]
                a[j], a[j + h] = x + y, x - y
        h *= 2
    return a


def sylvester(n):
    H = [[1]]
    while len(H) < n:
        H = [row + row for row in H] + [row + [-x for x in row] for row in H]
    return H


def dotrow(row, x):
    return sum(a * b for a, b in zip(row, x))


def bbit(v):
    z = (v - 2) // 8
    return z & 1


def rr(v):
    z = (v - 2) // 8
    b = z & 1
    return (z - b) // 2


VALUES = [v for v in range(-64, 65) if v % 8 == 2]
ALLOWED6 = [0, 16, 24, 28, 32, 36, 40, 48, 64]
ALLOWED7 = {0, 32, 48, 56, 64, 72, 80, 96, 128}


def energy64(sig, p):
    if p != 32:
        d = 64 - 2 * p
        A = abs(d)
        s = 4096 // (A * A)
        h0 = (4 * sig - 24) + (d // 4)
        on = abs((4) - (A // 4))
        L = 16 * (64 - s) + (s - 1) * on * on + h0 * h0
        return L
    vals = []
    h0 = 4 * sig - 24
    for rank in (0, 2, 4, 6):
        s = 2**rank
        A = 2 ** (6 - rank // 2)
        on = abs((4) - (A // 4))
        vals.append((16 * (63 - s)) + s * on * on + h0 * h0)
    return min(vals)


# --------------------------------------------------------------------
# 1. Explicit lower bound
# --------------------------------------------------------------------
LOWER_BITS = (
    "0001001001000110001010110000110110011000000011111010101010100000"
    "1000000100011110110101001010110011001111100000011110101111010100"
)


def verify_lower():
    f = [1 if c == "1" else -1 for c in LOWER_BITS]
    assert len(f) == 128
    W = fwht(f)
    assert sum(abs(x) for x in W) == 1360
    assert sum(x * x for x in W) == 128 * 128
    assert Counter(abs(x) for x in W) == Counter({6: 40, 10: 40, 14: 36, 18: 12})
    return True


# --------------------------------------------------------------------
# 2. Small exhaustive audit of the 2-adic digit lemmas
# --------------------------------------------------------------------
def xor_support(A):
    s = 0
    for x in A:
        s ^= x
    return s


def dot2(a, x):
    return (a & x).bit_count() & 1


def anf_degree(bits, k):
    a = list(bits)
    N = 1 << k
    for j in range(k):
        for m in range(N):
            if m & (1 << j):
                a[m] ^= a[m ^ (1 << j)]
    return max((m.bit_count() for m, c in enumerate(a) if c), default=-1)


def verify_digit_lemmas_k4():
    k = 4
    N = 16
    for mask in range(1 << N):
        f = [-1 if (mask >> x) & 1 else 1 for x in range(N)]
        W = fwht(f)
        A = [x for x, v in enumerate(f) if v == -1]
        w = len(A)
        s = xor_support(A)
        if w % 2 == 0:
            signed = []
            for a, t in enumerate(W):
                assert t % 4 == 0
                assert ((abs(t) // 4) & 1) == (((w // 2) + dot2(a, s)) & 1)
                signed.append(t // 4)
            # In the p=N branch used later, the affine first bit is constantly 1.
            # Then the next bit of the signed normalized spectrum is quadratic.
            if all(v & 1 for v in signed):
                second = [((v - 1) // 2) & 1 for v in signed]
                assert anf_degree(second, k) <= 2
        else:
            # choose canonical affine sign directly from the congruence class
            # and check existence of an affine character making q=2 mod 8.
            candidates = []
            for c in (0, 1):
                q = [((-1 if (dot2(a, s) ^ c) else 1) * W[a]) for a in range(N)]
                if all(x % 8 == 2 for x in q):
                    candidates.append(q)
            assert candidates
            q = candidates[0]
            z = [(x - 2) // 8 for x in q]
            assert anf_degree([v & 1 for v in z], k) <= 2
    return True


# --------------------------------------------------------------------
# 3. Odd-weight order-128 branch
# --------------------------------------------------------------------
def slack128(z):
    return 10 * z * z + 6 * z + 14 - 3 * abs(2 + 8 * z)


def decompositions(total):
    special = [
        z
        for z in range(-16, 16)
        if z not in (-2, -1, 1) and 0 < slack128(z) <= total and abs(2 + 8 * z) <= 128
    ]
    vals = [(z, slack128(z)) for z in special]
    out = []

    def rec(i, rem, d):
        if i == len(vals):
            if rem == 0:
                out.append(dict(d))
            return
        z, s = vals[i]
        for c in range(rem // s + 1):
            if c:
                d[z] = c
            rec(i + 1, rem - c * s, d)
            d.pop(z, None)

    rec(0, total, {})
    return out


def odd128_candidates(E, S):
    Z = (S - 256) // 8
    Q = (16384 - 512 - 32 * Z) // 64
    total = (10 * Q + 6 * Z + 14 * 128) - 3 * E
    if total < 0:
        return []
    out = []
    for d in decompositions(total):
        ns = sum(d.values())
        ss = sum(z * c for z, c in d.items())
        sq = sum(z * z * c for z, c in d.items())
        rem = 128 - ns
        num = Q - sq - rem
        if num % 3:
            continue
        a = num // 3  # z=-2
        diff = Z - ss + 2 * a  # c-b
        if (rem - a + diff) % 2:
            continue
        c = (rem - a + diff) // 2  # z=+1
        b = rem - a - c  # z=-1
        if min(a, b, c) < 0:
            continue
        p = b + c + sum(ct for z, ct in d.items() if z & 1)
        if p not in ALLOWED7:
            continue
        r2 = a + b
        b0r = Counter({-1: a})
        for z, ct in d.items():
            bit = z & 1
            rv = (z - bit) // 2
            r2 += ct * rv * rv
            if not bit:
                b0r[rv] += ct
        out.append((d, (a, b, c), p, r2, b0r))
    return out


def forced128(S, p):
    sig = S // 128
    if p != 64:
        d = 128 - 2 * p
        A = abs(d)
        supp = 16384 // (A * A)
        h0 = (8 * sig - 48) + (d // 4)
        on = abs((8) - (A // 4))
        return (64 * (128 - supp)) + (supp - 1) * on * on + h0 * h0
    vals = []
    h0 = 8 * sig - 48
    for rank in (0, 2, 4, 6):
        supp = 2**rank
        A = 2 ** (7 - rank // 2)
        on = abs((8) - (A // 4))
        vals.append((64 * (127 - supp)) + supp * on * on + h0 * h0)
    return min(vals)


def odd_survivors():
    out = []
    for E in range(1364, 1449, 4):
        for S in (-128, 128):
            for item in odd128_candidates(E, S):
                if (128 * item[3]) >= forced128(S, item[2]):
                    out.append((E, S, item))
    return out


def verify_odd128():
    assert all(
        slack128(z) >= 0 and (slack128(z) == 0) == (z in (-2, -1, 1))
        for z in range(-16, 16)
    )
    surv = odd_survivors()
    signature = [
        (E, S, d, roots, p, r2, dict(b0r)) for E, S, (d, roots, p, r2, b0r) in surv
    ]
    expected = [
        (1364, -128, {0: 6, 2: 7}, (43, 24, 48), 72, 74, {-1: 43, 0: 6, 1: 7}),
        (1364, -128, {-3: 1, 0: 8, 2: 4}, (44, 18, 53), 72, 70, {-1: 44, 0: 8, 1: 4}),
        (1364, 128, {0: 10, 2: 7}, (39, 12, 60), 72, 58, {-1: 39, 0: 10, 1: 7}),
        (1368, -128, {0: 6, 2: 6}, (44, 22, 50), 72, 72, {-1: 44, 0: 6, 1: 6}),
        (1368, -128, {-3: 1, 0: 8, 2: 3}, (45, 16, 55), 72, 68, {-1: 45, 0: 8, 1: 3}),
        (1368, 128, {0: 10, 2: 6}, (40, 10, 62), 72, 56, {-1: 40, 0: 10, 1: 6}),
        (1372, -128, {0: 6, 2: 5}, (45, 20, 52), 72, 70, {-1: 45, 0: 6, 1: 5}),
        (1376, -128, {0: 6, 2: 4}, (46, 18, 54), 72, 68, {-1: 46, 0: 6, 1: 4}),
    ]
    assert signature == expected
    # rank-6 bad-frequency count and quotient contradictions
    for E, S, (d, roots, p, r2, b0r) in surv:
        base = forced128(S, p)
        m, rem = divmod(128 * r2 - base, 128)
        assert rem == 0
        if S == -128:
            if m in (0, 2):
                # m=0: T=0 cannot be 2 mod4.
                # m=2: two distinct characters have zeroes.
                continue
            if m == 4:
                assert b0r[1] > 0  # T=±2 => B=+1 pair sums -1 or -2
                continue
            if m == 6:
                # T in ±2,±6 and Parseval gives exactly four |T|=6 points.
                n6 = (64 * m - 4 * 64) // 32
                assert n6 == 4
                assert b0r[1] > n6
                continue
            raise AssertionError(("unhandled negative odd survivor", E, m))
        else:
            if m == 1:
                continue  # nonconstant character cannot be 1 mod4 everywhere
            if m == 3:
                assert b0r[1] > 0  # B=+1 pair sums are -1 or -2
                continue
            raise AssertionError(("unhandled positive odd survivor", E, m))
    return True


# --------------------------------------------------------------------
# 4. Even p=0 and p=128
# --------------------------------------------------------------------
def verify_even_p0_p128():
    # p=0: 6u <= u^2+8 on even lattice; parity gives sum u <=340.
    for u in range(0, 129, 2):
        assert 6 * u <= u * u + 8

    bounds = [
        (128 - 2**r) * 64 + 2**r * (8 - 3 * (1 << (5 - r // 2))) ** 2
        for r in (0, 2, 4, 6)
    ]
    assert bounds[-1] == 5120 and min(bounds[:-1]) > 128 * 46
    assert all((u - 1) * (u - 3) > 40 for u in range(9, 33, 2))
    # p=128: enumerate exact high-level odd-magnitude distributions.
    candidates = []
    for E in range(1368, 1409, 8):
        D = 1408 - E
        for n7 in range(D // 24 + 1):
            rem = D - 24 * n7
            if rem % 8:
                continue
            n5 = rem // 8
            total = 128 - n5 - n7
            rhs = E // 4 - 5 * n5 - 7 * n7
            if (rhs - total) % 2:
                continue
            n3 = (rhs - total) // 2
            n1 = total - n3
            if min(n1, n3) < 0:
                continue
            k2 = n1 + 4 * n5 + n7
            candidates.append((E, n1, n3, n5, n7, k2))
    survivors = [x for x in candidates if x[-1] >= 40]
    assert survivors == [
        (1368, 26, 97, 5, 0, 46),
        (1376, 24, 100, 4, 0, 40),
    ]
    # rank-6 equality at 1376 gives quotient pair sum B/2, nonintegral.
    # at 1368 exactly two bad support frequencies remain; their signed
    # character sum vanishes on half the quotient and cannot be 2 mod4.
    return True


# --------------------------------------------------------------------
# 5. Exact rational dual certificates: coarse 6-variable pair LP
# --------------------------------------------------------------------
PAIR_STATES = [(a, b) for a in VALUES for b in VALUES]


def check_dual(key, y, lam, side=None, mode=None, target=680):
    sa, sb, pa, pb = key
    assert (
        len(y) == 7 and len(lam) == 2 + (side is not None) and all(x <= 0 for x in lam)
    )
    for a, b in PAIR_STATES:
        gain = max(abs(a), abs(b))
        col = [1, a, b, a * a, b * b, bbit(a), bbit(b)]
        ucol = [-(rr(a) ** 2), -(rr(b) ** 2), -gain]
        obj = (
            -gain
            if side is None
            else (-1 if mode == "upper" else 1) * rr((a, b)[side]) ** 2
        )
        assert dotrow(y, col) + dotrow(lam, ucol[: len(lam)]) <= 384 * obj
    eq = [64, 64 * sa, 64 * sb, 4096, 4096, pa, pb]
    # Last bounds scaled by 64 to keep even half-integer energies exact.
    ub = [-energy64(sa, pa), -energy64(sb, pb), -64 * 684]
    bound = 64 * dotrow(y, eq) + dotrow(lam, ub[: len(lam)])
    assert bound >= 64 * 384 * (target if mode == "lower" else -target)


def verify_parameter_duals():
    yy, yw, yz = (1, 1, 24, 24), (1, 1, 24, 28), (1, -1, 24, 16)
    exceptions = {yy, yw, yz, (1, 1, 28, 24), (-1, 1, 16, 24)}
    assert (
        set(PARAMETERS)
        == set(product((-1, 1), (-1, 1), ALLOWED6, ALLOWED6)) - exceptions
    )
    for key, index in PARAMETERS.items():
        check_dual(key, *DUALS[index])
    required = {
        (yy, 0, "upper", 18),
        (yw, 0, "upper", 16),
        (yw, 1, "lower", 18),
        (yw, 1, "upper", 18),
        (yz, 0, "upper", 16),
        (yz, 1, "upper", 22),
    }
    for c in THRESHOLDS:
        key, side, mode, target = (
            tuple(c["key"]),
            c["side"],
            c["mode"],
            int(c["target"]),
        )
        required.remove((key, side, mode, target))
        check_dual(key, c["y"], c["lambda"], side, mode, target)
    assert not required
    assert energy64(1, 24) == 64 * 16 and energy64(-1, 16) == 64 * 22


def group_distributions(n, s, q):
    # Only used with q<=22. r outside [-4,4] is impossible.
    vals = list(range(-4, 5))
    out = []

    def rec(i, leftn, lefts, leftq, cur):
        if i == len(vals) - 1:
            r = vals[i]
            c = leftn
            if c >= 0 and c * r == lefts and c * r * r == leftq:
                d = dict(cur)
                if c:
                    d[r] = c
                out.append(d)
            return
        r = vals[i]
        mx = leftn if r == 0 else min(leftn, leftq // (r * r))
        for c in range(mx + 1):
            nq = leftq - c * r * r
            if nq < 0:
                continue
            if c:
                cur[r] = c
            rec(i + 1, leftn - c, lefts - c * r, nq, cur)
            cur.pop(r, None)

    rec(0, n, s, q, {})
    return out


def hists_for(sig, p, R):
    Z = 8 * sig - 16
    Q = 60 - Z // 2
    total_r = (Z - p) // 2
    num = Q - p - 4 * R
    if num % 4:
        return []
    s1 = num // 4
    s0 = total_r - s1
    seen = set()
    out = []
    for q1 in range(R + 1):
        for d1 in group_distributions(p, s1, q1):
            for d0 in group_distributions(64 - p, s0, R - q1):
                h = Counter()
                for r, c in d0.items():
                    h[2 + 16 * r] += c
                for r, c in d1.items():
                    h[10 + 16 * r] += c
                if any(abs(v) > 64 for v in h):
                    continue
                k = tuple(sorted(h.items()))
                if k not in seen:
                    seen.add(k)
                    out.append(dict(h))
    return out


def l1hist(h):
    return sum(abs(v) * c for v, c in h.items())


def anti_min(h1, h2):
    A = sorted([abs(v) for v, c in h1.items() for _ in range(c)])
    B = sorted([abs(v) for v, c in h2.items() for _ in range(c)], reverse=True)
    return sum(min(a, b) for a, b in zip(A, B))


def pair_upper(h1, h2):
    return l1hist(h1) + l1hist(h2) - anti_min(h1, h2)


Y = {-14: 10, -6: 6, 2: 30, 10: 18}
A = {-14: 9, -6: 8, 2: 30, 10: 16, 18: 1}
D = {-14: 8, -6: 6, -22: 1, 2: 32, 10: 17}
W = {-14: 9, -6: 9, 2: 27, 10: 19}
Z = {-14: 13, -6: 8, 2: 34, 10: 8, 18: 1}


def verify_exception_hists():
    assert hists_for(1, 24, 16) == [Y]
    hs18 = hists_for(1, 24, 18)
    assert len(hs18) == 4
    assert A in hs18 and D in hs18
    assert hists_for(1, 28, 18) == [W]
    # Type-Z L1 majorant equality states.
    for v in VALUES:
        rhs = 32 - 2 * v + v * v + 48 * bbit(v) - 32 * rr(v) ** 2
        assert 16 * abs(v) <= rhs
    zhs = [h for h in hists_for(-1, 16, 22) if l1hist(h) == 396]
    assert zhs == [Z]

    # Only Y-Y, Y-A, Y-D can exceed 680 inside the (24,24) exception.
    all24 = [Y] + hs18
    dangerous = set()
    for i, h1 in enumerate(all24):
        for j, h2 in enumerate(all24[i:], i):
            if pair_upper(h1, h2) > 680:
                dangerous.add((tuple(sorted(h1.items())), tuple(sorted(h2.items()))))
    expected = {
        (tuple(sorted(Y.items())), tuple(sorted(Y.items()))),
        (tuple(sorted(Y.items())), tuple(sorted(A.items()))),
        (tuple(sorted(Y.items())), tuple(sorted(D.items()))),
    }
    # normalize pair order for comparison
    norm = set()
    for a, b in dangerous:
        norm.add(tuple(sorted((a, b))))
    expnorm = {tuple(sorted(x)) for x in expected}
    assert norm == expnorm

    # Y-W and Y-Z have the advertised arithmetic maxima.
    assert pair_upper(Y, W) == 684
    assert l1hist(Y) == 416 and l1hist(W) == 424
    assert l1hist(Z) == 396
    assert l1hist(Y) + l1hist(Z) - 128 == 684
    return True


# --------------------------------------------------------------------
# 7. Exhaustive quadratic geometry on six variables
# --------------------------------------------------------------------
def q0u(u):
    return (((u >> 0) & 1) & ((u >> 1) & 1)) ^ (((u >> 2) & 1) & ((u >> 3) & 1))


QY = sum((1 << x) for x in range(64) if q0u(x & 15))


def rank_cols(cols, n):
    basis = [0] * n
    r = 0
    for x in cols:
        y = x
        for i in range(n - 1, -1, -1):
            if (y >> i) & 1:
                if basis[i]:
                    y ^= basis[i]
                else:
                    basis[i] = y
                    r += 1
                    break
    return r


def apply_cols(cols, x):
    y = 0
    for i, c in enumerate(cols):
        if (x >> i) & 1:
            y ^= c
    return y


def anf(bs, n=6):
    a = [(bs >> x) & 1 for x in range(1 << n)]
    for i in range(n):
        for m in range(1 << n):
            if m & (1 << i):
                a[m] ^= a[m ^ (1 << i)]
    return a


def radical(bs):
    a = anf(bs)
    rows = [0] * 6
    for i in range(6):
        for j in range(i + 1, 6):
            if a[(1 << i) | (1 << j)]:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
    return [
        x
        for x in range(64)
        if all(((rows[i] & x).bit_count() & 1) == 0 for i in range(6))
    ]


def cosets(K):
    unseen = set(range(64))
    out = []
    while unseen:
        x = min(unseen)
        C = {x ^ k for k in K}
        out.append(C)
        unseen -= C
    return out


# truth masks for all degree<=2 monomials
MON6 = []
MON6.append((1 << 64) - 1)
for i in range(6):
    MON6.append(sum(1 << x for x in range(64) if (x >> i) & 1))
for i in range(6):
    for j in range(i + 1, 6):
        MON6.append(sum(1 << x for x in range(64) if ((x >> i) & 1) and ((x >> j) & 1)))


def enumerate_relative_quadratics():
    yy = []
    yw = []
    cur = 0
    for i in range(1 << 22):
        if i:
            gray = i ^ (i >> 1)
            pg = (i - 1) ^ ((i - 1) >> 1)
            bit = (gray ^ pg).bit_length() - 1
            cur ^= MON6[bit]
        wt = cur.bit_count()
        if wt == 24 and (cur & QY).bit_count() <= 5:
            yy.append(cur)
        elif wt == 28 and (cur & QY).bit_count() <= 7:
            yw.append(cur)
    return yy, yw


def permutation_generators():
    # Generate the quotient affine-isometry group and greedily select 5 generators.
    gl4 = []
    for cols in itertools.product(range(16), repeat=4):
        if rank_cols(cols, 4) == 4:
            gl4.append(cols)
    isos = []
    for A in gl4:
        for a in range(16):
            if all(q0u(apply_cols(A, u) ^ a) == q0u(u) for u in range(16)):
                isos.append((A, a))
    assert len(isos) == 720

    def comp(p, q):
        return tuple(p[q[i]] for i in range(len(q)))

    def closure(gs, n):
        ident = tuple(range(n))
        seen = {ident}
        dq = deque([ident])
        while dq:
            x = dq.popleft()
            for g in gs:
                y = comp(g, x)
                if y not in seen:
                    seen.add(y)
                    dq.append(y)
        return seen

    qperms = [tuple(apply_cols(A, u) ^ a for u in range(16)) for A, a in isos]
    gs = []
    cl = {tuple(range(16))}
    for p in qperms:
        if p not in cl:
            gs.append(p)
            cl = closure(gs, 16)
            if len(cl) == 720:
                break
    assert len(gs) == 5
    p2iso = {tuple(apply_cols(A, u) ^ a for u in range(16)): (A, a) for A, a in isos}
    qis = [p2iso[p] for p in gs]

    gl2 = [
        cols
        for cols in itertools.product(range(4), repeat=2)
        if rank_cols(cols, 2) == 2
    ]
    p2 = [tuple(apply_cols(C, k) for k in range(4)) for C in gl2]
    gs2 = []
    cl = {tuple(range(4))}
    for p in p2:
        if p not in cl:
            gs2.append(p)
            cl = closure(gs2, 4)
            if len(cl) == 6:
                break
    assert len(gs2) == 2
    full = []
    for A, a in qis:
        full.append(
            tuple(
                (apply_cols(A, x & 15) ^ a) | (((x >> 4) & 3) << 4) for x in range(64)
            )
        )
    for pg in gs2:
        full.append(tuple((x & 15) | (pg[(x >> 4) & 3] << 4) for x in range(64)))
    for kout in range(2):
        for ui in range(4):
            full.append(
                tuple(
                    (x & 15)
                    | ((((x >> 4) & 3) ^ ((((x & 15) >> ui) & 1) << kout)) << 4)
                    for x in range(64)
                )
            )
    for kout in range(2):
        full.append(
            tuple((x & 15) | ((((x >> 4) & 3) ^ (1 << kout)) << 4) for x in range(64))
        )
    assert len(full) == 17
    return full


def permute_bs(bs, p):
    out = 0
    x = bs
    while x:
        b = x & -x
        i = b.bit_length() - 1
        out |= 1 << p[i]
        x -= b
    return out


def verify_quadratic_geometry():
    yy, yw = enumerate_relative_quadratics()
    assert len(yy) == 4407
    assert Counter((q & QY).bit_count() for q in yy) == Counter({4: 4392, 0: 15})
    assert len(yw) == 30720
    assert set((q & QY).bit_count() for q in yw) == {6}

    KY = radical(QY)
    CK = cosets(KY)
    assert len(KY) == 4
    # The rank-4 relative forms needed by Y-Y/Y-A/Y-D.
    for q in yy:
        inter = (q & QY).bit_count()
        K = radical(q)
        if inter == 0:
            assert set(K) == set(KY)
            full = sum(
                1
                for C in CK
                if not any((QY >> x) & 1 for x in C) and all((q >> x) & 1 for x in C)
            )
            assert full == 6
        else:
            full1 = sum(
                1
                for C in CK
                if not any((QY >> x) & 1 for x in C) and all((q >> x) & 1 for x in C)
            )
            CK2 = cosets(K)
            full2 = sum(
                1
                for C in CK2
                if not any((q >> x) & 1 for x in C) and all((QY >> x) & 1 for x in C)
            )
            assert full1 >= 2 and full2 >= 2

    # Y-W: two orbits under explicit stabilizer generators.
    gens = permutation_generators()
    for p in gens:
        assert sorted(p) == list(range(64)) and permute_bs(QY, p) == QY
        assert all(
            p[i ^ j] == p[i] ^ p[j] ^ p[0] for i, j in product(range(64), repeat=2)
        )
    C = set(yw)
    reps = [int(c["rep_hex"], 16) for c in ORBIT]
    sizes = [c["orbit_size"] for c in ORBIT]
    covered = set()
    for rep, want in zip(reps, sizes):
        seen = {rep}
        dq = deque([rep])
        while dq:
            b = dq.popleft()
            for p in gens:
                z = permute_bs(b, p)
                if z not in seen:
                    seen.add(z)
                    dq.append(z)
        assert len(seen) == want
        covered |= seen
    assert covered == C
    return True


# --------------------------------------------------------------------
# 8. Exact Y-W orbit LP dual verification
# --------------------------------------------------------------------
H64 = None


def build_yw_lp(rep):
    global H64
    if H64 is None:
        H64 = sylvester(64)
    b1 = [(QY >> i) & 1 for i in range(64)]
    b2 = [(rep >> i) & 1 for i in range(64)]
    # vars r1,r2,w,t1,t2, each block64
    N = 320
    c = [0] * N
    const = 0
    for i in range(64):

        def av(bit, r):
            return abs(2 + 8 * bit - 16 * r)

        m00 = min(av(b1[i], 0), av(b2[i], 0))
        const += m00
        m10 = min(av(b1[i], 1), av(b2[i], 0))
        m01 = min(av(b1[i], 0), av(b2[i], 1))
        m11 = min(av(b1[i], 1), av(b2[i], 1))
        c[i] += m10 - m00
        c[64 + i] += m01 - m00
        c[128 + i] += m11 - m10 - m01 + m00
    Aeq = []
    beq = []
    row = [0] * N
    for i in range(64):
        row[i] = 1
    Aeq.append(row)
    beq.append(16)
    row = [0] * N
    for i in range(64):
        row[i] = b1[i]
    Aeq.append(row)
    beq.append(6)
    row = [0] * N
    for i in range(64):
        row[64 + i] = 1
    Aeq.append(row)
    beq.append(18)
    row = [0] * N
    for i in range(64):
        row[64 + i] = b2[i]
    Aeq.append(row)
    beq.append(9)
    base1 = [2 + 8 * x for x in b1]
    base2 = [2 + 8 * x for x in b2]
    Hb1 = [dotrow(r, base1) for r in H64]
    Hb2 = [dotrow(r, base2) for r in H64]
    for a in range(64):
        row = [0] * N
        for i in range(64):
            row[i] = -16 * H64[a][i]
        row[192 + a] = 128
        Aeq.append(row)
        beq.append(64 - Hb1[a])
        row = [0] * N
        for i in range(64):
            row[64 + i] = -16 * H64[a][i]
        row[256 + a] = 128
        Aeq.append(row)
        beq.append(64 - Hb2[a])
    Aub = []
    bub = []
    for i in range(64):
        row = [0] * N
        row[128 + i] = 1
        row[i] = -1
        Aub.append(row)
        bub.append(0)
        row = [0] * N
        row[128 + i] = 1
        row[64 + i] = -1
        Aub.append(row)
        bub.append(0)
        row = [0] * N
        row[i] = 1
        row[64 + i] = 1
        row[128 + i] = -1
        Aub.append(row)
        bub.append(1)
    return const, c, Aeq, beq, Aub, bub


def verify_yw_duals():
    assert len(ORBIT) == 2
    bounds = []
    for C in ORBIT:
        rep = int(C["rep_hex"], 16)
        const, c, Aeq, beq, Aub, bub = build_yw_lp(rep)
        y, lam = C["y"], C["lambda"]
        assert len(y) == len(Aeq) and len(lam) == len(Aub) and all(x <= 0 for x in lam)
        residual = []
        for j in range(len(c)):
            lhs = sum(y[i] * Aeq[i][j] for i in range(len(y))) + sum(
                lam[k] * Aub[k][j] for k in range(len(lam))
            )
            residual.append(384 * c[j] - lhs)
        bound = (
            384 * const
            + sum(y[i] * beq[i] for i in range(len(y)))
            + sum(lam[k] * bub[k] for k in range(len(lam)))
            + sum(min(0, r) for r in residual)
        )
        assert bound == {"500/3": 64000, "158": 60672}[C["lp_lower_bound"]]
        bounds.append(bound)
    assert set(bounds) == {64000, 60672}
    # each coordinatewise min is 2 mod4, so its 64-term sum is a multiple of4.
    # Thus 158 -> 160 and 500/3 ->168.
    return True


# --------------------------------------------------------------------
# 9. Finish the 6-variable pair lemma by exact finite geometry
# --------------------------------------------------------------------
def verify_pair_exceptions_geometry():
    # Threshold duals force:
    # YY: each p24 marginal has 16<=r2<=18; parity excludes17.
    # YW: Y r2=16 and W r2=18.
    # YZ: Y r2=16 and Z r2=22.
    verify_parameter_duals()
    verify_exception_hists()
    verify_quadratic_geometry()
    verify_yw_duals()

    # Geometry used without LP:
    # Type Y has Q (rank4 24-set), radical K, and R a K-transversal.
    # The exhaustive geometry audit above verifies:
    #   disjoint rank4 Q' shares K and occupies 6 full K-cosets;
    #   intersection4 gives >=2 exclusive full cosets in each direction.
    # Therefore Y-Y has >=12 (inter0) or >=8 (inter4) high/high coordinates.
    # Y-A and Y-D need only one Y transversal, giving >=6.
    # These yield pair maxima <=680 from baseline min=2 and high min>=6.
    assert 416 + 416 - (128 + 4 * 8) <= 680
    assert 416 + 412 - (128 + 4 * 6) <= 680
    assert 416 + 404 - (128 + 4 * 6) <= 680

    # Y-Z: Z L1<=396 by the exact pointwise majorant checked above.
    # At a hypothetical pair value >=684, minsum must be exactly128, so
    # the rank2 quadratic 16-set QZ (an affine 4-flat) is disjoint from
    # both QY and the Y-transversal RY.  A 4-flat contained in the zero
    # level of a rank4 quadratic has direction containing its radical K;
    # hence it is four K-cosets and meets a K-transversal in four points:
    # contradiction.  The finite rank4 geometry is independently audited.
    assert 416 + 396 - 128 == 684
    return True


def sylvester_check():
    verify_lower()
    verify_digit_lemmas_k4()
    verify_odd128()
    verify_even_p0_p128()
    verify_pair_exceptions_geometry()


FULL = (1 << 32) - 1

# All lists below are construction data. The search for them is unnecessary.
P16 = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 679, 978, 633, 461, 387]
P32 = [
    0,
    1,
    2,
    4,
    8,
    16,
    32,
    64,
    128,
    256,
    45,
    116,
    147,
    429,
    71,
    479,
    480,
    444,
    285,
    54,
    248,
    451,
    235,
    65,
    314,
    245,
    226,
    442,
    404,
    90,
    139,
    303,
]
TWIST = [0, 1, 2, 4]
PERMS = [
    [
        19,
        8,
        23,
        2,
        27,
        25,
        29,
        28,
        16,
        10,
        31,
        21,
        22,
        17,
        24,
        0,
        5,
        3,
        1,
        7,
        15,
        4,
        26,
        20,
        11,
        6,
        13,
        30,
        14,
        9,
        18,
        12,
    ],
    [
        22,
        29,
        27,
        26,
        12,
        28,
        13,
        23,
        25,
        31,
        1,
        17,
        18,
        19,
        24,
        16,
        30,
        10,
        14,
        6,
        3,
        0,
        7,
        9,
        20,
        2,
        4,
        8,
        21,
        15,
        11,
        5,
    ],
    [
        20,
        1,
        19,
        26,
        8,
        30,
        27,
        28,
        14,
        10,
        22,
        25,
        17,
        24,
        29,
        4,
        7,
        0,
        21,
        11,
        3,
        5,
        2,
        23,
        9,
        18,
        16,
        31,
        12,
        15,
        6,
        13,
    ],
    [
        12,
        1,
        9,
        13,
        7,
        20,
        24,
        31,
        17,
        14,
        28,
        26,
        10,
        19,
        8,
        22,
        29,
        15,
        25,
        16,
        3,
        11,
        4,
        21,
        27,
        30,
        18,
        0,
        6,
        23,
        2,
        5,
    ],
]


def character(n, a):
    """Bits of a Walsh column, with one for a minus sign."""
    return sum(1 << i for i in range(n) if (i & a).bit_count() % 2)


def paired(n, perm, flip=0):
    """Stack two n-row Walsh blocks with both relative signs."""
    assert sorted(perm) == list(range(n))
    out = []
    for i, j in enumerate(perm):
        u, v = character(n, i) ^ flip, character(n, j) ^ flip
        x = u | (v << n)
        out.extend((x, x ^ (((1 << n) - 1) << n)))
    return out


def score(r, cols, mask):
    return sum(abs(r - 2 * (v ^ mask).bit_count()) for v in cols)


def small(r, n):
    cols = list(range(1 << (r - 1))) * ((n // (2 * r)) >> (r - 1))
    values = [score(r, cols, mask) for mask in range(1 << r)]
    assert min(values) == max(values)
    return cols, 0, values[0]


P10 = (
    0,
    1,
    2,
    4,
    8,
    16,
    32,
    64,
    128,
    256,
    512,
    905,
    492,
    442,
    248,
    203,
    534,
    552,
    688,
    879,
    141,
    162,
    387,
    212,
    759,
    993,
    65,
    767,
    106,
    346,
    922,
    916,
)


def affine(points, d):
    """Evaluate the score on all cosets by Fourier inversion."""
    r = len(points)
    assert list(points[: d + 1]) == [0] + [1 << i for i in range(d)]
    assert all(0 <= p < 1 << d for p in points)
    cols = [
        sum(((p & j).bit_count() % 2) << i for i, p in enumerate(points))
        for j in range(1 << d)
    ]
    if r == 16:
        value, mask = max((score(r, cols, x << 11), x << 11) for x in range(32))
        return cols, mask, value
    assert r == 32 and d in (9, 10)
    # Unnormalized full-cube Fourier coefficient of |r-2*weight| at weight k.
    coeff = np.array(
        [
            sum(
                (-1) ** i * comb(k, i) * comb(r - k, j) * abs(r - 2 * (i + j))
                for i in range(k + 1)
                for j in range(r - k + 1)
            )
            for k in range(r + 1)
        ],
        dtype=np.int64,
    )
    # Choose the free bits of a dual word, clear the point XOR with basis
    # positions, then set bit 0 so the whole word has even weight.
    free = r - 1 - d
    dual = np.zeros(1 << free, dtype=np.int64)
    for i, p in enumerate(points[d + 1 :]):
        bit = (1 << (i + d + 1)) | (p << 1)
        bit |= bit.bit_count() % 2
        dual[1 << i : 2 << i] = dual[: 1 << i] ^ bit
    spec = coeff[np.bitwise_count(dual)]
    for i in range(free):
        view = spec.reshape(-1, 2, 1 << i)
        a, b = view[:, 0], view[:, 1]
        diff = a - b
        a += b
        b[:] = diff
    assert np.all(spec % (1 << (r - d)) == 0)
    idx = int(spec.argmax())
    return cols, idx << (d + 1), int(spec[idx]) >> (r - d)


def walsh(n, x):
    a = [1 - 2 * (x >> j & 1) for j in range(n)]
    step = 1
    while step < n:
        for j in range(n):
            if j & step:
                continue
            u, v = a[j], a[j + step]
            a[j] = u + v
            a[j + step] = u - v
        step *= 2
    return tuple(map(abs, a))


def short_code():
    # Representatives up to complementation with XOR of the set bits zero.
    cols = []
    for x in range(0, 1 << 16, 2):
        h = 0
        for j in range(16):
            if x >> j & 1:
                h ^= j
        if not h:
            cols.append(x)
    assert len(cols) == 2048
    # Columns form a binary subspace. Check one mask from each coset.
    done = set()
    best = -1
    for i in range(1 << 16):
        if i in done:
            continue
        done.update(i ^ v for v in cols)
        b = score(16, cols, i)
        if b > best:
            best, x = b, i
    assert len(done) == 1 << 16 and best == 6440
    return cols, x, best


# Binary algebra for the 64 x 256 block. Positions in a batch always
# follow the TOP frequency, even when the even half is on the bottom.
MON = [i for i in range(32) if i.bit_count() <= 2]
Q = [sum(1 << j for j in range(32) if j & i == i) for i in MON]
H = [character(32, j) for j in range(32)]
ALL = (1 << 128) - 1
INDEX = [[i for p in PERMS for i in range(32)], sum(PERMS, [])]


def linear(cols, x):
    ans = 0
    while x:
        bit = x & -x
        ans ^= cols[bit.bit_length() - 1]
        x ^= bit
    return ans


def basis(cols):
    pivots = {}
    for i, x in enumerate(cols):
        y = 1 << i
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x, y
                break
            u, v = pivots[j]
            x, y = x ^ u, y ^ v
    return [pivots[j] for j in sorted(pivots, reverse=True)]


def reduce_word(pivots, x):
    """Return a linear remainder and a lift of the removed part."""
    y = 0
    for u, v in pivots:
        if x >> (u.bit_length() - 1) & 1:
            x, y = x ^ u, y ^ v
    return x, y


def project(x, positions):
    return sum(((x >> i) & 1) << j for j, i in enumerate(positions))


def field(x, e):
    return (x >> (32 * e)) & FULL


def repeat(q, side):
    return project(q, INDEX[side])


MAP = [repeat(q, side) for side in (0, 1) for q in Q]


def lifts(cols, size):
    pivots = basis(cols)
    assert len(pivots) == 31
    return [reduce_word(pivots, 1 << i) for i in range(size)]


@lru_cache(None)
def anchor(e):
    cols = [field(c, e) for c in MAP]
    inv = [v for _, v in lifts(cols, 32)]
    assert all(linear(cols, v) == (1 ^ (1 << i)) for i, v in enumerate(inv))
    return inv


def affine_masks():
    return [h ^ c for h in H for c in (0, FULL)]


@lru_cache(None)
def profiles(e, side):
    """All possible changes in nearest labels relative to batch e."""
    ds = [H[t ^ TWIST[e]] for t in TWIST]
    out = set()
    for f in affine_masks():
        choices = [
            (0,) if k == e else (f & d, f & (FULL ^ d)) for k, d in enumerate(ds)
        ]
        for row in product(*choices):
            out.add(
                sum(
                    project(row[k], INDEX[side][32 * k : 32 * k + 32]) << (32 * k)
                    for k in range(4)
                )
            )
    assert len(out) == 505
    return sorted(out)


@lru_cache(None)
def unchanged(e, side):
    """All sets of known even labels when e is fully divisible."""
    masks = [ALL]
    for k, t in enumerate(TWIST):
        if k == e:
            continue
        batch = FULL << (32 * k)
        d = repeat(H[t ^ TWIST[e]], side) & batch
        masks = [m ^ u for m in masks for u in (d, batch ^ d)]
    return masks


def even_even():
    for e, f in product(range(4), repeat=2):
        if e == f:
            continue  # anchor(e) already checks this rank
        for a, b in product(unchanged(e, 0), unchanged(f, 1)):
            assert len(basis([x & a & b for x in MAP])) == 31


def odd_odd():
    # If all batches have >=4 errors and the total is <=17, all have 4.
    # Otherwise try each possible anchor of weight 2.
    ball = [
        sum(1 << i for i in ix) for k in range(3) for ix in combinations(range(16), k)
    ]
    for e in range(4):
        delta = [a ^ b for a in profiles(e, 0) for b in profiles(e, 1)]
        other = [i for i in range(4) if i != e]
        images = [linear(MAP, x) for x in anchor(e)]
        pairs = [x ^ y for x, y in combinations(images, 2)]
        fours = (
            [a ^ b ^ c ^ d for a, b, c, d in combinations(images, 4)] if e == 0 else []
        )
        for k in other:
            # One of the other batches must have <=4 errors. One
            # of its two 16-bit pieces must therefore have <=2.
            for shift in (32 * k, 32 * k + 16):
                buckets = [[] for _ in range(65536)]
                for y in delta:
                    buckets[(y >> shift) & 65535].append(y)
                for x in pairs + (fours if k == other[0] else []):
                    key = (x >> shift) & 65535
                    for b in ball:
                        for y in buckets[key ^ b]:
                            assert (x ^ y).bit_count() >= 18


def mixed_without_anchor(side):
    # Before the four single twists, this even half is odd. Its
    # nearest labels survive wherever the twist gives a multiple of 8.
    for m in set(range(32)) - set(TWIST):
        for choices in product((0, FULL), repeat=4):
            mask = sum(
                field(repeat(H[t ^ m] ^ c, side), k) << (32 * k)
                for k, (t, c) in enumerate(zip(TWIST, choices))
            )
            assert mask.bit_count() == 64
            pivots = basis([x & mask for x in MAP])
            assert len(pivots) == 31
            errors = {
                reduce_word(pivots, 1 << j)[0] for j in range(128) if mask >> j & 1
            }
            assert 0 not in errors
            for d in profiles(0, 1 - side):
                rem, lift = reduce_word(pivots, d & mask)
                assert rem not in errors
                assert rem or lift == 0  # zero lift forces constant labels


def near(e, pos, shifts):
    """Yield every possible (anchor error word, projected odd change)
    with at most nine mismatches among 32+48 known positions."""
    other = [project(x, pos) for x in MAP]
    changes = sorted({project(d, pos) for d in shifts})
    yy = np.array(changes, dtype=np.int64)
    # Two or four errors at the full anchor. Its lift fixes all
    # predictions on the other 48 positions, up to the odd change.
    images = np.array([linear(other, v) for v in anchor(e)], dtype=np.int64)
    for k in (2, 4):
        sets = list(combinations(range(32), k))
        words = np.bitwise_xor.reduce(images[np.array(sets)], axis=1)
        for start in range(0, len(words), 1024):
            d = np.bitwise_count(words[start : start + 1024, None] ^ yy)
            if int(d.min()) + k <= 9:
                for i, j in zip(*np.nonzero(d <= 9 - k)):
                    yield sum(1 << t for t in sets[start + int(i)]), changes[int(j)]

    # Six or eight errors at the anchor leave at most three elsewhere.
    # Solve on those 48 positions instead. Equal remainders mean the
    # XOR is in the image. The lift determines the anchor errors.
    inv = lifts(other, 48)
    rem = [u for u, _ in inv]
    pred = [field(linear(MAP, v), e) for _, v in inv]
    by_rem = defaultdict(list)
    for y in changes:
        by_rem[linear(rem, y)].append((linear(pred, y), y))
    for t in range(4):
        for loc in combinations(range(48), t):
            u = v = 0
            for i in loc:
                u ^= rem[i]
                v ^= pred[i]
            for a, y in by_rem.get(u, ()):
                k = (v ^ a).bit_count()
                if k in (6, 8) and k + t <= 9:
                    yield v ^ a, y


def span(words):
    out = [0]
    for v in words:
        out.extend([x ^ v for x in out])
    return out


MOMENTS = [sum(((q >> i) & 1) << j for j, q in enumerate(Q)) for i in range(32)]
PIVOTS = basis(MOMENTS)
KERNEL = np.array(span(Q), dtype=np.int64)


@lru_cache(None)
def from_label(label, odd):
    """All 32-sign inputs with W = 8*label + (2 if odd else 0) mod 16."""
    residues = [8 * ((label >> j) & 1) + 2 * odd for j in range(32)]
    coeff = residues.copy()
    for step in (1, 2, 4, 8, 16):
        for j in range(32):
            if j & step:
                coeff[j] -= coeff[j ^ step]
    target = 0
    for i, m in enumerate(MON):
        scale = (-2) ** (1 + m.bit_count())
        assert coeff[m] % scale == 0
        target |= ((coeff[m] // scale) & 1) << i
    rem, x = reduce_word(PIVOTS, target)
    assert rem == 0
    masks = KERNEL ^ x
    for h, r in zip(H, residues):
        values = 32 - 2 * np.bitwise_count(masks ^ h).astype(np.int64)
        masks = masks[(values - r) % 16 == 0]
    return masks


def magnitudes(masks, e, side):
    cols = [
        H[j] ^ (1 << TWIST[e]) ^ (1 << TWIST[i // 32])
        for i, j in enumerate(INDEX[side])
    ]
    d = np.bitwise_count(masks[:, None] ^ np.array(cols, dtype=np.int64))
    return np.abs(32 - 2 * d.astype(np.int64))


def bits(x):
    return np.array([(x >> i) & 1 for i in range(128)], dtype=np.int64)


def finish_mixed(e, side, known, error, delta):
    # MAP acts on the top label and the complement of the bottom label.
    w = linear(anchor(e), error)
    a, b = linear(Q, w & 65535), FULL ^ linear(Q, w >> 16)
    if side:
        a, b = b, a
    tests = 0
    for a, b in ((a, b), (FULL ^ a, FULL ^ b)):
        even = from_label(a, False)
        u = magnitudes(even, e, side)
        u = u[np.all((u % 8 == 0) == bits(known), axis=1)]
        if not len(u):
            continue
        odd_labels = repeat(b, 1 - side) ^ delta
        # If the even coordinate targets 0 or 8 respectively, the odd
        # target has label 1 or 0. A wrong odd label costs 32 extra.
        label = bits(odd_labels)
        cost = np.minimum(u * u + 32 * (1 - label), (u - 8) ** 2 + 32 * label)
        u = u[cost.sum(axis=1) < 1088]  # odd baseline contributes another 512
        if not len(u):
            continue
        # Multiplying a normalized spectrum by a character translates
        # the input. Global negation does not affect any magnitudes.
        normalized = from_label(b, True).tolist()
        for t in range(32):
            masks = np.array(
                [project(x, [i ^ t for i in range(32)]) for x in normalized],
                dtype=np.int64,
            )
            v = magnitudes(masks, e, 1 - side)
            nearest = ((v + 4) // 8) & 1
            v = v[np.all(nearest == label, axis=1)]
            tests += len(u) * len(v)
            for row in u:
                assert np.all(2 * np.maximum(row, v).sum(axis=1) <= 1848)
    return tests


def mixed():
    cases = [0] * 10
    tests = 0
    for side in (0, 1):
        mixed_without_anchor(side)
        for e in range(4):
            shifts = profiles(e, 1 - side)
            for mask in unchanged(e, side):
                pos = [i for i in range(128) if i // 32 != e and mask >> i & 1]
                assert len(pos) == 48
                for error, change in near(e, pos, shifts):
                    for delta in shifts:
                        if project(delta, pos) == change:
                            w = linear(MAP, linear(anchor(e), error))
                            assert field(w, e) == error
                            cases[((w ^ delta) & mask).bit_count()] += 1
                            tests += finish_mixed(e, side, mask, error, delta)
    assert cases == [0] * 7 + [1, 21, 79] and tests == 692


def block64():
    cols = []
    for e, p in enumerate(PERMS):
        cols.extend(paired(32, p, 1 << TWIST[e]))
        anchor(e)
    assert TWIST == [0, 1, 2, 4]
    assert len(PIVOTS) == len(basis(Q)) == len(Q) == 16
    assert all(linear(MOMENTS, q) == 0 for q in Q)
    even_even()
    odd_odd()
    mixed()
    z = sum(1 << i for i in range(32) if ((i & 3) == 3) != ((i & 12) == 12))
    return cols, (z ^ 1) | ((z ^ 2) << 32), 1848


# Height 16. The graph uses the same new labeling on its two sides.
def walsh_lists():
    # Orbit reduction adapted from dotneet-2. Only the sorted lists are needed.
    free = [j for j in range(16) if j.bit_count() >= 2]
    lib = set()
    for s in range(1 << len(free)):
        v = walsh(16, sum(1 << j for i, j in enumerate(free) if (s >> i) & 1))
        lib.update(tuple(v[i ^ t] for i in range(16)) for t in range(16))
    assert len(lib) == 2261
    perms = [tuple(i ^ (1 << j) for i in range(16)) for j in range(4)]
    perms.extend(
        tuple(i ^ (((i >> k) & 1) << j) for i in range(16))
        for j, k in product(range(4), repeat=2)
        if j != k
    )
    left = set(lib)
    lists = set()
    while left:
        x = left.pop()
        todo = [x]
        while todo:
            row = todo.pop()
            for p in perms:
                z = tuple(row[i] for i in p)
                assert z in lib
                if z in left:
                    left.remove(z)
                    todo.append(z)
        for y in lib:
            a = [i + j for i, j in zip(x, y)]
            b = [abs(i - j) for i, j in zip(x, y)]
            lists.add(tuple(sorted(a + b, reverse=True)))
    assert len(lists) == 40
    return sorted(lists)


def gf8(a, b):
    value = 0
    while b:
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
        if a & 8:
            a ^= 11
    return value


def graph():
    # The first fiber exchanges 0 with 1 and 2 with 3.
    def shift(i):
        return (i & 3) ^ int(i < 4)

    T = np.array(
        [
            [int(shift(i) ^ shift(j) == (gf8(i // 4, j // 4) & 3)) for j in range(32)]
            for i in range(32)
        ],
        dtype=np.int64,
    )
    assert np.array_equal(T, T.T) and np.all(T.sum(axis=1) == 8)
    gram = T @ T.T
    assert all(
        gram[i, j] == 8 * int(i == j) + 2 * int(i // 4 != j // 4)
        for i, j in product(range(32), repeat=2)
    )
    return T


@cache
def variance(s):
    q, r = divmod(s, 8)
    return 4 * s - (8 * q * q + (2 * q + 1) * r)


@cache
def edge_floor(a, b):
    err = isqrt(8 * variance(a) * variance(b))
    return max(0, 8 * (a + b - 32), (a * b - err + 3) // 4)


def levels(x, y):
    return [(k, sum(t > k for t in x), sum(t > k for t in y)) for k in range(0, 32, 2)]


def graph_bound(T):
    # One row per possible quadratic label, columns indexed by prefix length.
    @cache
    def prefixes(weight):
        labels = KERNEL[np.bitwise_count(KERNEL) == weight]
        assert len(labels) > 0
        mask = (labels[:, None] >> np.arange(32, dtype=np.int64)) & 1
        counts = np.sort(mask @ T, axis=1)
        prefix = np.zeros((len(labels), 33), dtype=np.int64)
        prefix[:, 1:] = counts.cumsum(axis=1)
        return prefix

    def refine(x, y):
        # Quadratic nearest labels apply to an odd transform, or one
        # divisible by eight. Allow every labeling consistent with weight.
        if not (all(t % 4 == 2 for t in y) or all(t % 8 == 0 for t in y)):
            return 16384
        label = [((t + 4) // 8) & 1 for t in y]
        pre = prefixes(sum(label))
        bound = np.zeros(len(pre), dtype=np.int64)
        for k, a, b in levels(x, y):
            if not a or not b:
                bound += 32 * (a + b)
                continue
            lost = sum(c and t <= k for c, t in zip(label, y))
            added = sum(not c and t > k for c, t in zip(label, y))
            floor = pre[:, a] - 8 * lost + max(0, a - 24) * added
            bound += 4 * (8 * (a + b) - np.maximum(floor, edge_floor(a, b)))
        return int(bound.max())

    best = 0
    for x, y in combinations_with_replacement(walsh_lists(), 2):
        val = sum(4 * (8 * (a + b) - edge_floor(a, b)) for k, a, b in levels(x, y))
        if val > 3560:
            val = min(val, refine(x, y), refine(y, x))
        assert val <= 3560, (x, y, val)
        best = max(best, val)
    assert best == 3560
    return best


def incidence64():
    T = graph()
    cols = [
        H[i] | ((H[j] ^ s) << 32)
        for i, j in product(range(32), repeat=2)
        if T[i, j]
        for s in (0, FULL)
    ]
    return cols, 0x566A6AA8AAA59996, graph_bound(T)


def tree(lo, hi):
    if lo + 1 == hi:
        return str(lo)
    mid = (lo + hi) // 2
    return "(" + tree(lo, mid) + "," + tree(mid, hi) + ")"


def layout(flips):
    order = [0]
    for k, row in enumerate(flips):
        assert len(row) == 1 << k and set(row) <= {"0", "1"}
        order = [2 * i + (b ^ int(row[i])) for i in order for b in (0, 1)]
    return order


def inversions(seq):
    N = len(seq)
    """Bottom-up mergesort counts crossings of the displayed layout."""
    count = 0
    step = 1
    while step < N:
        out = []
        for lo in range(0, N, 2 * step):
            left = lo
            right = mid = lo + step
            hi = mid + step
            while left < mid and right < hi:
                if seq[left] < seq[right]:
                    out.append(seq[left])
                    left += 1
                else:
                    out.append(seq[right])
                    right += 1
                    count += mid - left
            out.extend(seq[left:mid])
            out.extend(seq[right:hi])
        seq = out
        step *= 2
    assert seq == list(range(N))
    return count


def sign(h, blocks, k, u, v):
    j = h - 1 - k
    if k > j:
        u, v = v, u
    return (blocks[min(k, j)][0][v] >> u) & 1


def construct(blocks, h):
    n = 1 << h
    matching = []
    for x in range(n):
        y = 0
        for t in range(h):
            bit = sign(h, blocks, h - 1 - t, x >> (t + 1), y)
            y = (y << 1) | (bit ^ ((x >> t) & 1))
        matching.append(y)
    # Depth sums h and h-1 on the actual matching.
    for k in range(h + 1):
        cells = {(x >> (h - k), y >> k) for x, y in enumerate(matching)}
        assert len(cells) == n
        if k == h:
            continue
        t = h - 1 - k
        for x, y in enumerate(matching):
            s = sign(h, blocks, k, x >> (t + 1), y >> (k + 1))
            assert ((x >> t) ^ (y >> k)) & 1 == s
    return matching


def orders(lo, n):
    if n == 1:
        yield (lo,)
        return
    for a in orders(lo, n // 2):
        for b in orders(lo + n // 2, n // 2):
            yield a + b
            yield b + a


def brute(matching):
    # For each actual leaf order encode the order of every edge pair.
    # Test the full Cartesian product, in chunks of 64 left layouts.
    n = len(matching)
    pairs = list(combinations(range(n), 2))
    left, right = [], []
    for order in orders(0, n):
        pos = [order.index(i) for i in range(n)]
        for out, ids in ((left, range(n)), (right, matching)):
            word = sum(
                (pos[ids[i]] > pos[ids[j]]) << k for k, (i, j) in enumerate(pairs)
            )
            out.append((word & ((1 << 60) - 1), word >> 60))
    assert len(left) == len(right) == 1 << (n - 1) and len(pairs) <= 120
    a, b = np.array(left, dtype=np.int64).T.copy()
    x, y = np.array(right, dtype=np.int64).T.copy()
    best = len(pairs)
    for i in range(0, len(a), 64):
        d = np.bitwise_count(a[i : i + 64, None] ^ x).astype(np.int64)
        d += np.bitwise_count(b[i : i + 64, None] ^ y)
        best = min(best, int(d.min()))
    return best


def crosscheck(h):
    n = 1 << h
    blocks = [small(1 << k, n) for k in range((h + 1) // 2)]
    matching = construct(blocks, h)
    total = sum(blocks[min(k, h - 1 - k)][2] for k in range(h))
    minimum = brute(matching)
    assert minimum == {3: 9, 4: 48}[h]
    assert 2 * minimum + total == n * (n - 1) // 2


def witness(h, blocks, expected):
    n = 1 << h
    left, right = [None] * h, [None] * h
    maxima = [None] * h
    for k, (cols, mask, optimum) in enumerate(blocks):
        j = h - 1 - k
        r = 1 << k
        assert 0 <= mask < 1 << r and len(cols) == 1 << j and j >= k
        assert all(0 <= c < 1 << r for c in cols)
        assert score(r, cols, mask) == optimum
        rows = "".join(str(mask >> i & 1) for i in range(r))
        columns = "".join(str(int(2 * (mask ^ c).bit_count() > r)) for c in cols)
        left[k], right[j] = rows, columns
        if k != j:
            left[j], right[k] = columns, rows
        maxima[k] = maxima[j] = optimum
    assert maxima[:8] == expected
    matching = construct(blocks, h)
    value, rem = divmod(n * (n - 1) // 2 - sum(maxima), 2)
    assert rem == 0
    positions = {x: i for i, x in enumerate(layout(right))}
    assert inversions([positions[matching[x]] for x in layout(left)]) == value
    newick = tree(0, n) + ";"
    digest = sha256(pack("<%dI" % n, *matching)).hexdigest()
    return dict(
        n=n,
        minimum=value,
        layer_maxima=maxima,
        matching_sha256=digest,
        L=newick,
        R=newick,
        matching=matching,
        left_flips=left,
        right_flips=right,
    )


def example(h):
    blocks = [small(r, 1 << h) for r in (1, 2, 4, 8)]
    if h == 16:
        blocks.extend([short_code(), affine(P10, 10), incidence64()])
        expected = [32768, 16384, 12288, 8960, 6440, 4716, 3560, 2720]
    else:
        assert h == 15
        blocks.extend([affine(P16, 10), affine(P32, 9), block64()])
        expected = [16384, 8192, 6144, 4480, 3232, 2396, 1848, 1360]
    mask = sum((b == "0") << i for i, b in enumerate(LOWER_BITS))
    copies = h - 14
    blocks.append(
        ([character(128, j) for j in range(128)] * copies, mask, 1360 * copies)
    )
    return witness(h, blocks, expected)


def main():
    crosscheck(3)
    crosscheck(4)
    sylvester_check()
    records = [example(16), example(15)]
    value = records[0]["minimum"]
    assert value == 1073637604 and records[1]["minimum"] == 268383908
    for rec in records:
        print(
            json.dumps(
                {k: rec[k] for k in ("n", "minimum", "layer_maxima", "matching_sha256")}
            )
        )
    raw = json.dumps(records, separators=(",", ":")).encode("ascii")
    payload = base64.b64encode(lzma.compress(raw, preset=4)).decode("ascii")
    assert (
        json.loads(lzma.decompress(base64.b64decode(payload, validate=True))) == records
    )
    line = json.dumps(dict(json_xz_base64=payload, sha256=sha256(raw).hexdigest()))
    assert len(line) < 997000
    print(line)
    print(json.dumps(dict(interval=[str(value)] * 2)))


if __name__ == "__main__":
    main()
