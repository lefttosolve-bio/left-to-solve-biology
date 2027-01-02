"""mrcoven94-6. Exact height-16 and height-17 tanglegram witnesses.
Adapted from mrcoven94-5, mrcoven94-4, mrcoven94-3, dotneet-1 and dotneet-2 (CC BY-SA 4.0).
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
from functools import cache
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
    assert {(q & QY).bit_count() for q in yw} == {6}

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


def orbit_points(d):
    """Two fixed points and six orbits of length five, then basis reduction."""
    a, b, u, v, *seeds = {
        10: (12, 12, 768, 0, 234, 358, 214, 814, 758, 310),
        11: (15, 8, 1024, 1792, 68, 347, 1617, 546, 1806, 1112),
    }[d]

    def mul(x, y):
        # Modulo X^4 + X + 1, low bit first.
        z = 0
        for _ in range(4):
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x & 16:
                x ^= 19
        return z

    def step(x):
        return (x & ~255) | mul(x & 15, a) | (mul((x >> 4) & 15, b) << 4)

    assert step(u) == u and step(v) == v
    raw = [u, v]
    for x in seeds:
        t = x
        for _ in range(5):
            raw.append(t)
            t = step(t)
        assert t == x
    assert len(raw) == len(set(raw)) == 32
    assert all(0 <= x < 1 << d for x in raw)
    coords = {0: 0}
    extra = []
    for x in raw[1:]:
        x ^= u
        if x in coords:
            extra.append(coords[x])
        else:
            bit = len(coords)
            coords.update({z ^ x: y | bit for z, y in coords.items()})
    assert len(coords) == 1 << d
    points = [0] + [1 << i for i in range(d)] + extra
    assert sorted(points) == sorted(coords[x ^ u] for x in raw)
    return points


def affine(points, d):
    """Evaluate the score on all cosets by Fourier inversion."""
    r = len(points)
    assert list(points[: d + 1]) == [0] + [1 << i for i in range(d)]
    assert all(0 <= p < 1 << d for p in points)
    cols = [
        sum(((p & j).bit_count() % 2) << i for i, p in enumerate(points))
        for j in range(1 << d)
    ]
    assert r == 32 and d in (10, 11)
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


MON = [i for i in range(32) if i.bit_count() <= 2]
Q = [sum(1 << j for j in range(32) if j & i == i) for i in MON]
H = [character(32, j) for j in range(32)]


def span(words):
    out = [0]
    for v in words:
        out.extend([x ^ v for x in out])
    return out


KERNEL = np.array(span(Q), dtype=np.int64)


def small_spectra():
    # Normalization by linear characters fixes five sign bits. Translate
    # back in frequency, and forget the immaterial overall sign.
    free = [j for j in range(16) if j.bit_count() >= 2]
    lib = set()
    for s in range(1 << len(free)):
        v = walsh(16, sum(1 << j for i, j in enumerate(free) if (s >> i) & 1))
        lib.update(tuple(v[i ^ t] for i in range(16)) for t in range(16))
    assert len(lib) == 2261
    # A simultaneous affine permutation of frequencies preserves the
    # list of possible second spectra, so quotient only the first one.
    perms = [tuple(i ^ (1 << j) for i in range(16)) for j in range(4)]
    perms.extend(
        tuple(i ^ (((i >> k) & 1) << j) for i in range(16))
        for j, k in product(range(4), repeat=2)
        if j != k
    )
    left = set(lib)
    pairs = {}
    while left:
        x = left.pop()
        todo = [x]
        while todo:
            y = todo.pop()
            for p in perms:
                z = tuple(y[i] for i in p)
                assert z in lib
                if z in left:
                    left.remove(z)
                    todo.append(z)
        for y in lib:
            a = [u + v for u, v in zip(x, y, strict=True)]
            b = [abs(u - v) for u, v in zip(x, y, strict=True)]
            key = tuple(sorted(a + b, reverse=True))
            # Keep the difference within each natural Walsh pair.
            gaps = tuple(
                sorted(
                    (min(v, 8) - min(w, 8) for v, w in zip(a, b, strict=True)),
                    reverse=True,
                )
            )
            pairs.setdefault(key, set()).add(gaps)
    assert len(pairs) == 40
    assert all(len(x) == 32 and sum(t * t for t in x) == 1024 for x in pairs)
    return pairs


@cache
def twisted():
    # Every 4-variable quadratic plus the indicator of {0,1}.
    words = [0]
    for m in range(16):
        if m.bit_count() <= 2:
            f = sum(1 << j for j in range(16) if (j & m) == m)
            words += [x ^ f for x in words]
    assert len(words) == 2048
    return {tuple(sorted(walsh(16, x ^ 3), reverse=True)) for x in words}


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
    T = np.array(
        [
            [int((i & 3) ^ (j & 3) == (gf8(i // 4, j // 4) & 3)) for j in range(32)]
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


def labels(w):
    return KERNEL[np.bitwise_count(KERNEL) == w]


def unpack(x):
    return (x[:, None] >> np.arange(32, dtype=np.int64)) & 1


def flat_check(T, lib):
    # Types 1 and 2. A sorted assignment gives a first bound.
    assert lib[1] == (8,) * 16 + (0,) * 16
    assert lib[2] == (10,) * 4 + (6,) * 16 + (2,) * 12
    V = unpack(labels(16)) @ T - 4
    ordered = np.sort(V)
    z = np.minimum(lib[2], 8)
    base = 8 * sum(max(t, 8) + t for t in lib[2])
    assert base == 3392
    keep = base - 2 * (ordered @ z) > 3536
    assert keep.sum() == 4368
    assert np.all(ordered[keep] == [-2] * 8 + [0] * 16 + [2] * 8)

    # For a violation, the 20-set contains all negatives and no positives.
    # Its four tens include at least three of the negative positions.
    q = labels(20)
    powers = 1 << np.arange(32, dtype=np.int64)
    v = V[keep]
    neg, pos = (v < 0) @ powers, (v > 0) @ powers
    had = 1 - 2 * unpack(np.array(H, dtype=np.int64))
    assert np.array_equal(had @ had, 32 * np.eye(32, dtype=np.int64))
    selections = np.array([d for d in combinations(range(20), 4) if d[2] < 8])
    tests = 0
    for n, p in zip(neg, pos):
        for word in q[((q & n) == n) & ((q & p) == 0)]:
            # Canonical odd spectrum is 2 - 8*Q + 16*D.
            idx = np.r_[
                np.flatnonzero(unpack(np.array([n]))),
                np.flatnonzero(unpack(np.array([word ^ n]))),
            ]
            assert len(idx) == 20
            h = had[idx]
            fixed = 2 * had.sum(axis=0) - 8 * h.sum(axis=0)
            trial = fixed + 16 * h[selections].sum(axis=1)
            assert not np.any(np.all(np.abs(trial) == 32, axis=1))
            tests += 1
    assert tests == 1344


def unconstrained(T, X, y, tables=None):
    # Count incident edges once per distinct X threshold, reusing the
    # sorted degrees across all compatible opposite magnitude lists.
    if tables is None:
        tables = {}
    powers = 1 << np.arange(32, dtype=np.int64)
    neighbors = powers @ T
    total = np.zeros(len(X), dtype=np.int64)
    # Callers group rows by sorted magnitude list. Equal a therefore
    # means the threshold subsets are identical in every row.
    assert np.all(np.sort(X) == np.sort(X[0]))
    cuts = sorted(set(X[0].tolist()))
    for k in range(0, max(cuts[-1], max(y)), 2):
        b = sum(t > k for t in y)
        a = int((X[0] > k).sum())
        if a not in tables:
            masks = (X > k) @ powers
            counts = np.bitwise_count(masks[:, None] & neighbors)
            counts.sort(axis=1)
            tables[a] = counts
        common = tables[a][:, :b].sum(axis=1, dtype=np.int64)
        total += 4 * (8 * (a + b) - common)
    return total


def residue_bound(T, X, y):
    assert y.count(4) + y.count(12) == 16 and set(y) <= {0, 4, 8, 12}
    F = unpack(np.array(H[1:] + [m ^ FULL for m in H[1:]], dtype=np.int64))

    # First give each affine support F the value 4, its complement 0.
    # Then choose the most profitable upgrades on each side.
    def gain(a, b):
        return 2 * (np.maximum(X, b) - np.maximum(X, a)) @ T

    result = 16 * X.sum(axis=1)[:, None] + gain(0, 4) @ F.T
    for a, sets in [(0, 1 - F), (4, F)]:
        n = y.count(a + 8)
        if n:
            index = np.nonzero(sets)[1].reshape(62, 16)
            gains = gain(a, a + 8)[:, index]
            result += np.sort(gains, axis=2)[:, :, -n:].sum(axis=2)
    return int(result.max())


def exceptional(T, lib, pairs):
    # Translations of either frequency space preserve incidence after
    # an affine shear and translation on the other side.
    for d in range(32):
        p = [i ^ (d & 3) ^ (gf8(d >> 2, i >> 2) & 3) for i in range(32)]
        assert sorted(p) == list(range(32))
        assert all(
            p[i] ^ p[j] ^ p[0] == p[i ^ j] for i, j in product(range(32), repeat=2)
        )
        assert np.array_equal(T[np.arange(32) ^ d][:, p], T)
    assert pairs == {
        (0, 3),
        (0, 11),
        (0, 13),
        (1, 2),
        (2, 16),
        (3, 4),
        (3, 5),
        (4, 10),
        (5, 10),
    }
    flat_check(T, lib)
    assert lib[16] == (16,) + (8,) * 12 + (0,) * 19
    X = 8 * unpack(labels(12))
    X = X[X[:, 0] == 0]
    X[:, 0] = 16
    assert unconstrained(T, X, lib[2]).max() == 3520

    # Odd inputs modulo translation, modulation and overall sign.
    # The free algebraic normal form coefficients are precisely degrees 2,3.
    def monomial(i):
        return sum(1 << j for j in range(32) if j & i == i)

    free = [monomial(i) for i in range(32) if i.bit_count() in (2, 3)]
    high = span(free[16:])
    low = np.array(span(free[:16]), dtype=np.int64)
    assert len(high) * len(low) == 1 << 20
    todo = defaultdict(list)
    for i, j in pairs - {(1, 2), (2, 16)}:
        if lib[i][0] % 4 == 0:
            i, j = j, i
        assert all(t % 4 == 2 for t in lib[i])
        todo[i].append(j)
    sizes = Counter()
    for term in high:
        masks = low ^ term ^ monomial(31)
        X = np.abs(
            32
            - 2
            * np.bitwise_count(masks[:, None] ^ np.array(H, dtype=np.int64)).astype(
                np.int64
            )
        )
        sorted_x = np.sort(X)
        for i, others in todo.items():
            Z = X[np.all(sorted_x == lib[i][::-1], axis=1)]
            sizes[i] += len(Z)
            if not len(Z):
                continue
            tables = {}
            for j in others:
                y = lib[j]
                tail = Z[unconstrained(T, Z, y, tables) > 3536]
                for start in range(0, len(tail), 512):
                    assert residue_bound(T, tail[start : start + 512], y) <= 3536
    assert sizes == {3: 219604, 10: 277760, 11: 208320, 13: 13020}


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

    lib = sorted(small_spectra())
    pairs = set()
    for i, j in combinations_with_replacement(range(len(lib)), 2):
        x, y = lib[i], lib[j]
        val = sum(4 * (8 * (a + b) - edge_floor(a, b)) for k, a, b in levels(x, y))
        if val > 3536 and min(refine(x, y), refine(y, x)) > 3536:
            pairs.add((i, j))
    exceptional(T, lib, pairs)
    return 3536


def incidence64():
    T = graph()
    cols = [
        H[i] | ((H[j] ^ s) << 32)
        for i, j in product(range(32), repeat=2)
        if T[i, j]
        for s in (0, FULL)
    ]
    return cols, 0x53C2E608A885311C, graph_bound(T)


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
    assert maxima[: len(expected)] == expected
    matching = construct(blocks, h)
    value, rem = divmod(n * (n - 1) // 2 - sum(maxima), 2)
    assert rem == 0
    positions = {x: i for i, x in enumerate(layout(right))}
    assert inversions([positions[matching[x]] for x in layout(left)]) == value
    newick = tree(0, n) + ";"
    digest = sha256(pack(f"<{n}I", *matching)).hexdigest()
    return {
        "n": n,
        "minimum": value,
        "layer_maxima": maxima,
        "matching_sha256": digest,
        "L": newick,
        "R": newick,
        "matching": matching,
        "left_flips": left,
        "right_flips": right,
    }


FRONTIER = [
    (1360, -1, 80, 0, 12, -24, 18),
    (1360, -1, 72, 8, 8, -8, 18),
    (1360, -1, 72, 0, 3, 0, 26),
    (1360, -1, 64, 0, 4, 8, 18),
    (1360, -1, 72, 4, 5, 0, 22),
    (1360, -1, 72, 0, 2, 8, 22),
    (1360, 1, 72, 5, 8, 24, 18),
    (1360, 1, 72, 1, 5, 32, 22),
    (1356, -1, 80, 2, 13, -26, 18),
    (1356, -1, 72, 10, 9, -10, 18),
    (1356, -1, 72, 2, 4, -2, 26),
    (1356, -1, 64, 2, 5, 6, 18),
    (1356, -1, 72, 6, 6, -2, 22),
    (1356, -1, 72, 2, 3, 6, 22),
    (1356, 1, 80, 0, 13, 6, 18),
    (1356, 1, 72, 7, 9, 22, 18),
    (1356, 1, 72, 3, 6, 30, 22),
]


# New equality and near-equality tests for the order-128 theorem.
def character_tail(m, rank):
    # Normalize an independent subset to positive coordinate characters.
    n = 1 << rank
    h = np.array(sylvester(n), dtype=np.int64)
    basis = [1 << i for i in range(rank)]
    others = [i for i in range(1, n) if i not in basis]
    rows = []
    for c in combinations(others, m - 1 - rank):
        end = n - 1
        for i in c:
            end ^= i
        if end in others and end > c[-1]:
            rows.append(c + (end,))
    assert rows
    v = np.array(rows, dtype=np.int64)
    for mask in range(1 << (m - rank)):
        if (m - 2 * mask.bit_count()) % 4 != 2:
            continue
        t = h[basis].sum(axis=0) + sum(
            h[v[:, i]] * (-1) ** ((mask >> i) & 1) for i in range(m - rank)
        )
        high = t >= 6
        need = 8 if m == 8 else 9
        keep = high.sum(axis=1) * (64 // n) >= need
        if not keep.any():
            continue
        if m == 8:
            assert rank == 4 and np.all(high[keep].sum(axis=1) == 2)
        else:
            # The ten high points are five pairs with affinely
            # independent images modulo the common direction.
            assert rank == 5 and t.max() == 6
            assert np.all(high[keep].sum(axis=1) == 5)
            coeff = high[keep] @ h
            assert np.all((np.abs(coeff) == 5).sum(axis=1) == 2)


def odd_frontier():
    rows = []
    for e, s in product((1360, 1356), (-128, 128)):
        for d, (a, b, c), p, r2, _ in odd128_candidates(e, s):
            extra = 128 * r2 - forced128(s, p)
            if extra < 0:
                continue
            m, rem = divmod(extra, 128)
            assert rem == 0
            hist = Counter({-2: a, -1: b, 1: c})
            hist.update(d)
            zero = 128 - 2 * sum(v for z, v in hist.items() if z < 0)
            rows.append(
                (
                    e,
                    s // 128,
                    p,
                    m,
                    d.get(2, 0),
                    zero,
                    max(abs(2 + 8 * z) for z in hist),
                )
            )
            if (e, s, p, m) == (1360, -128, 80, 0):
                assert d == {2: 12} and (a, b, c) == (36, 40, 40)
            if (e, s, p, m) == (1356, -128, 72, 10):
                assert d == {0: 6, 2: 9} and (a, b, c) == (41, 28, 44)
            if (e, s, p, m) == (1356, 128, 80, 0):
                assert d == {0: 4, 2: 13}
    assert rows == FRONTIER
    for m in (8, 10):
        for rank in (4, 5, 6):
            character_tail(m, rank)

    # In the surviving rank-four equality case, each nontrivial
    # radical slice is half a 16-point Walsh transform.
    h = np.array(sylvester(16), dtype=np.int64)
    f = 1 - 2 * ((np.arange(65536, dtype=np.int64)[:, None] >> np.arange(16)) & 1)
    d = (f @ h) // 2
    plus = np.array([((i & 3) == 3) ^ ((i & 12) == 12) for i in range(16)])
    keep = np.all((np.abs(d) <= 4) & (d % 2 == 0), axis=1) & np.all(
        d[:, plus] % 4 == 0, axis=1
    )
    assert keep.sum() == 1120
    assert np.abs(d[keep][:, plus] @ h[plus]).max() == 12

    # The putative 1356 case. For either sign pattern on the four
    # pairs, bound the number of 14s in the second transform.
    for k in range(5):
        mags = [
            abs(1 + 2 * sum(signs))
            for j in (k, 4 - k)
            for signs in product((-1, 1), repeat=j)
            for _ in range(32 >> j)
        ]
        assert len(mags) == 64 and max(mags) <= 9
        if sum(mags) < 144:
            continue
        assert sum(mags) == 160 and mags.count(1) - 8 <= 24
    plain = [
        abs(1 + 2 * sum(signs))
        for signs in product((-1, 1), repeat=4)
        for _ in range(2)
    ]
    assert plain.count(3) + plain.count(5) == 16 and 16 + 24 < 41


def rectangle(h):
    assert h in (16, 17)
    a, b = 1 << 17, 1 << 19
    # The opposite vertices of the square suffice at height 16.
    masks = [0, a ^ b] if h == 16 else [0, a, b, a ^ b]
    x = sum((bit == "0") << i for i, bit in enumerate(LOWER_BITS))
    cols = [character(128, j) ^ t for t in masks for j in range(128)]
    gains = [sum(walsh(128, x ^ t)) for t in masks]
    peak, runner_up = 1360, 1352
    loss = peak - runner_up
    distances = [sum((s ^ t).bit_count() for t in masks) for s in masks]
    assert max((s ^ t).bit_count() for s in masks for t in masks) == 2
    # Either every copy misses the maximum or the nearest-neighbor
    # lemma charges at least eight for each flipped row from a peak.
    bound = max(len(masks) * runner_up, len(masks) * peak - loss * min(distances))
    assert gains == ([1360, 1344] if h == 16 else [1360, 1352, 1352, 1344])
    assert sum(gains) == bound
    return cols, x, bound


def minimum_squares(count, total):
    assert count > 0
    q, r = divmod(total, count)
    return count * q * q + (2 * q + 1) * r


def generic(x, y, d):
    # Layer cake in steps of 2. The graph is d-regular and g=32/d.
    g = 32 // d

    def variance(a):
        return g * a - minimum_squares(d, a)

    score = 0
    for k in range(0, 32, 2):
        a = sum(v > k for v in x)
        b = sum(v > k for v in y)
        err = isqrt(d * variance(a) * variance(b))
        common = max(0, d * (a + b - 32), (a * b - err + g - 1) // g)
        score += 4 * (d * (a + b) - common)
    return score


def degree16():
    lib = small_spectra()
    flat = (8,) * 16 + (0,) * 16
    best = 0
    for x, y in combinations_with_replacement(sorted(lib), 2):
        val = generic(x, y, 16)
        if val > 7008:
            assert flat in (x, y)
            z = y if x == flat else x
            base = 16 * sum(max(8, b) + b for b in z)
            gain = 0
            for gaps in lib[z]:
                partial = isqrt(16 * 8 * sum(a * a for a in gaps))
                full = max(
                    sum(a * b for a, b in zip(gaps, w, strict=True)) for w in twisted()
                )
                gain = max(gain, partial, full)
            val = base + gain
        assert val <= 7008
        best = max(best, val)
    assert best == 7008

    def edge(i, j):
        u, v = i % 16, j % 16
        return i // 16 ^ j // 16 == ((u & v).bit_count() % 2) ^ (u < 2) ^ (v < 2)

    rows = [{j for j in range(32) if edge(i, j)} for i in range(32)]
    for i, r in enumerate(rows):
        assert len(r) == 16
        for j, t in enumerate(rows):
            assert (j in r) == (i in t)
            assert len(r & t) == (16 if i == j else 0 if i % 16 == j % 16 else 8)
    cols = [
        H[i] | ((H[j] ^ b) << 32)
        for i, r in enumerate(rows)
        for j in sorted(r)
        for b in (0, FULL)
    ]
    return cols, 0x3B7F0BBF78887888, best


def meet(k, p):
    """Find a shared nonconstant word of the two binary function spaces."""
    m = 2 * k - 1
    n = 1 << m
    full = (1 << n) - 1
    basis = [a for a in range(n) if a.bit_count() < k]
    assert len(basis) == n // 2
    piv = {}
    for side, perm in enumerate((range(n), p)):
        for mask in basis:
            col = sum(1 << i for i, j in enumerate(perm) if (j & mask) == mask)
            first = col if side == 0 else 0
            while col:
                j = col.bit_length()
                if j not in piv:
                    piv[j] = col, first
                    break
                a, b = piv[j]
                col ^= a
                first ^= b
            if not col and first not in (0, full):
                return first
    assert len(piv) == n - 1
    return 0


def paired_power(k):
    """Preserve the two exceptions while increasing binary rank."""
    assert k >= 2
    n = 1 << (2 * k - 1)
    half = n // 2
    p = [i if i in (0, half) else i ^ half for i in range(n)]
    for _ in range(half):
        pattern = meet(k, p)
        if not pattern:
            break
        for i in range(1, n):
            j = i & half
            if (pattern >> i ^ pattern >> j) & 1:
                p[i], p[j] = p[j], p[i]
                break
        else:
            raise AssertionError("shared half indicator")
    else:
        raise AssertionError("rank did not increase")
    assert sorted(p) == list(range(n))
    assert sum((i ^ j) < half for i, j in enumerate(p)) == 2
    return p


def bent_twice(k):
    n = 1 << (2 * k - 1)
    z = sum(
        1 << i
        for i in range(n)
        if sum((i >> (2 * a)) & 3 == 3 for a in range(k - 1)) % 2
    )
    return z | (z << n)


def checkrank(k, p):
    # A second check, with rows indexed by the actual matched frequencies.
    n = len(p)
    a = [j for j in range(n) if j.bit_count() < k]

    def mon(x):
        return sum(1 << i for i, t in enumerate(a) if (t & x) == t)

    rows = [(mon(i) << (n // 2)) | mon(p[i]) for i in range(n)]
    r = 0
    for i in range(n):
        pick = next((j for j in range(r, n) if rows[j] >> i & 1), None)
        if pick is None:
            continue
        rows[r], rows[pick] = rows[pick], rows[r]
        for j in range(r + 1, n):
            if rows[j] >> i & 1:
                rows[j] ^= rows[r]
        r += 1
    assert r == n - 1


def square256():
    # No external bound is needed here. The binary rank excludes
    # simultaneous complementary labels in the two half transforms.
    p = paired_power(4)
    checkrank(4, p)
    return paired(128, p), bent_twice(4), 4096 - 32


def example(h):
    blocks = [small(r, 1 << h) for r in (1, 2, 4, 8)]
    c, m, b = short_code()
    copies = 1 << (h - 16)
    blocks.append((c * copies, m, b * copies))
    if h == 16:
        blocks.extend([affine(orbit_points(10), 10), incidence64(), rectangle(h)])
        expected = [32768, 16384, 12288, 8960, 6440, 4708, 3536, 2704]
    else:
        assert h == 17
        blocks.extend([affine(orbit_points(11), 11), degree16(), rectangle(h), square256()])
        expected = [65536, 32768, 24576, 17920, 12880, 9308, 7008, 5408, 4064]
    return witness(h, blocks, expected)


def main():
    crosscheck(3)
    crosscheck(4)
    sylvester_check()
    odd_frontier()
    records = [example(16), example(17)]
    value = records[0]["minimum"]
    assert value == 1073637652 and records[1]["minimum"] == 4294757092
    assert [r["matching_sha256"] for r in records] == [
        "b23793ddfbdb5fb93a9653f94d1268bfc42317690328b6ebfec9834698719671",
        "2af531805bd14b448385d8d96ba29824f4cf0e0f8729d6cb20aefec1c2b7ad64",
    ]
    for rec in records:
        print(
            json.dumps(
                {k: rec[k] for k in ("n", "minimum", "layer_maxima", "matching_sha256")}
            )
        )
    raw = json.dumps(records, separators=(",", ":")).encode("ascii")
    assert (
        sha256(raw).hexdigest()
        == "09119f2d1d498bd1de8d778c15fb2b0e047bc7f9f6b837cbce535f78ce4200a2"
    )
    payload = base64.b64encode(lzma.compress(raw, preset=4)).decode("ascii")
    assert (
        json.loads(lzma.decompress(base64.b64decode(payload, validate=True))) == records
    )
    line = json.dumps({"json_xz_base64": payload, "sha256": sha256(raw).hexdigest()})
    assert len(line) < 890000
    print(line)
    print(json.dumps({"interval": [str(value)] * 2}))


if __name__ == "__main__":
    main()
