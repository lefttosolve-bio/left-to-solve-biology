#!/usr/bin/env python3
"""Certified lower bound for Klarner's constant (fixed square-lattice animals).

Certifies lambda >= L strictly above every prior bound (roughly quadrupling the
certified gap L - C above Barequet-Rote-Shalah's C = 4.00253176 compared to PR #1318's
4.002531937922, and >11x compared to PR #1311's 4.002531820075) in pure exact integer
and rational arithmetic (zero floating-point literals, names, calls, or operations
anywhere in run.py), paired with the published upper bound U = 4.5238 (Vuong Bui,
arXiv:2511.00461, 2026).

External published inputs:
  - Width-27 twisted-cylinder lower bound limsup c_n^(1/n) >= C = 4.00253176
    (Barequet, Rote, and Shalah, ESA 2015 / CACM 2016; Mira Shalah PhD thesis,
    Sec. 3.2.4, pp. 29-30).
  - Upper endpoint U = 4.5238 (Vuong Bui, arXiv:2511.00461, 2026).

Builds directly on PR #1318 (Pirat91-1), PR #1323 (n8butcher-debug-1), PR #1311
(justinehler-1), PR #971 (mrcoven94-17), PR #503 (Nyovelt-1), PR #478 (mrcoven94-2),
and PR #400 (TheBeems-2), introducing:
  1. Multi-Point Generalized Collision-Bridge Fillings: each witness type v uses a
     finite set of strictly distinct collision points u* in D(v) U {(0,0), v}, each
     assigned strictly one deterministic mode m(v, u*) in {'v', '0', '2A', '2B'},
     yielding pairwise disjoint output animals by injectivity of f(x, y) = x + 27y.
  2. Hierarchical Observable-Class Adaptive Decoding Tree-LP: at the maximum doubled
     projection t'_max of A + tau, the decoder observes the translation-invariant
     unordered pair of occupancy bitmasks {m(c_1), m(c_2)} around the two doubled cells
     {c_1, c_2} on a nested 4-level gated stencil W4 < W8 < W10h < W12v. Whenever
     u* + d in D(v) U {(0,0), v} for every active stencil offset d, {m(c_1), m(c_2)} is
     determined solely by (F_1, G_2). Averaging exact-integer tree antichains (each with
     leaf sum <= 1) yields an explicit self-certified primal decoding certificate.
  3. Exact Meet-in-the-Middle int64 transfer DP (splitting at x = u*_x) with exact int64
     matrix contraction across D_gt partition branches, paired with the m = 0 external-
     contact corrected two-sided sparse segment bound at R = 98/25 = 3.920 and exact
     last-occurrence window pricing with ancestry-filtered offsets and joint rate tuning.
"""

from bisect import bisect_left
from collections import deque
from fractions import Fraction as F
import json
import os
import resource
import sys
import time

if not __debug__:
    raise SystemExit(1)

for _var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np

START_NS = time.monotonic_ns()


def log(*args):
    ru = resource.getrusage(0)
    print(
        (time.monotonic_ns() - START_NS) // 10**6,
        "ms",
        ru.ru_maxrss,
        "KiB",
        *args,
        file=sys.stderr,
        flush=True,
    )


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def ceilrat(r):
    return -((-r.numerator) // r.denominator)


# Published external bounds and exact certificate parameters
C = F("4.00253176")
U = F("4.5238")
R = F(98, 25)  # 3.920
A0 = F(501, 500)
G_DEN = 2000
G_NUM = 20855  # exact check: R**2000 * A0**20855 < C**2000

# Exact downward-rounded power-of-2 cell weight: 2^24 / 4191649 = 4.002533609... >= L
W_SHIFT = 24
W1 = 4191649
W2 = (W1 * W1) >> W_SHIFT
S_SCALE = 1 << 35
B_SHIFT = 40

# --- BEGIN EXPORTED CERTIFICATE CONSTANTS ---
L_TEXT = "4.002532449615"
TRIM_SHIFT = 21
# Auto-generated exact integer certificate constants for W12v_s9_s7 (KP=380)
STENCIL_OFFS = ((-1,0),(1,0),(0,-1),(0,1),(-1,-1),(-1,1),(1,-1),(1,1),(-2,0),(2,0),(0,-2),(0,2),)
LVL_BITS = (0,4,8,10,12,)
GATES = (0,0,0,9,7,)
CAND_SPECS = (
    (0,(1,0),'v',4,0),
    (1,(0,1),'v',4,0),
    (2,(0,1),'2A',4,0),
    (3,(1,1),'v',4,0),
    (4,(1,-1),'v',4,0),
    (5,(1,2),'v',4,0),
    (6,(0,0),'0',4,0),
    (7,(0,2),'2A',4,0),
    (8,(1,0),'2A',4,0),
    (9,(1,0),'2A',4,0),
    (10,(1,-1),'2A',4,0),
    (11,(2,0),'2A',4,0),
    (12,(1,1),'2A',2,0),
    (13,(1,-1),'2B',2,0),
    (14,(2,0),'2A',4,0),
    (15,(1,-1),'2A',4,0),
    (16,(1,2),'2A',4,0),
    (17,(0,-1),'2B',4,0),
    (18,(1,2),'2A',2,0),
    (18,(1,1),'2A',2,0),
    (19,(1,-1),'2B',2,0),
    (19,(1,-2),'2B',2,0),
    (20,(0,2),'2A',0,0),
    (21,(2,0),'2A',0,0),
    (22,(1,1),'2A',2,0),
    (23,(2,-1),'2B',2,0),
    (24,(1,2),'2A',0,2),
    (25,(1,-2),'2B',0,0),
    (25,(0,-2),'2B',0,1),
    (26,(1,2),'2A',0,2),
    (27,(1,-2),'2B',0,0),
    (28,(1,2),'2A',2,0),
    (28,(2,1),'2A',2,2),
    (28,(1,1),'2A',2,0),
    (29,(2,-1),'2B',2,0),
    (29,(1,-1),'2B',2,0),
    (29,(1,-2),'2B',2,0),
    (30,(2,3),'2A',2,0),
    (30,(1,1),'2A',2,0),
    (31,(1,-1),'2B',2,0),
    (31,(2,-3),'2B',2,0),
    (32,(2,1),'2A',0,0),
    (32,(2,0),'2A',1,0),
    (33,(2,0),'2A',0,0),
    (33,(2,-1),'2A',0,3),
    (34,(2,1),'2A',1,2),
    (35,(2,-1),'2B',1,0),
    (36,(3,0),'2A',2,0),
    (36,(2,0),'2A',0,0),
    (37,(2,2),'2A',1,2),
    (37,(2,1),'2A',1,0),
    (38,(2,-1),'2B',1,1),
    (38,(2,-2),'2B',0,0),
    (39,(2,3),'2A',1,0),
    (39,(2,1),'2A',0,0),
    (40,(2,-1),'2B',1,0),
    (40,(2,-3),'2B',0,0),
    (41,(2,1),'2A',0,0),
    (41,(3,0),'2A',2,0),
    (41,(2,0),'2A',0,3),
    (42,(3,0),'2B',2,0),
    (42,(3,-1),'2A',0,3),
    (42,(2,-1),'2A',0,3),
    (43,(2,2),'2A',0,0),
    (43,(2,1),'2A',0,0),
    (43,(3,0),'2A',1,0),
    (43,(2,0),'2A',0,0),
    (44,(3,0),'2A',2,0),
    (44,(3,-1),'2B',0,0),
    (44,(3,-2),'2A',0,3),
    (44,(2,-2),'2A',0,3),
    (45,(3,0),'2A',1,0),
    (45,(3,1),'2A',0,0),
    (45,(3,-1),'2A',3,0),
    (46,(2,1),'2A',0,0),
    (46,(4,0),'2A',2,0),
    (46,(3,0),'2A',0,3),
    (46,(2,0),'2A',0,3),
    (46,(3,2),'2B',0,0),
    (46,(3,-1),'2A',0,3),
    (47,(4,0),'2B',2,0),
    (47,(4,-1),'2A',0,3),
    (47,(3,-1),'2A',0,3),
    (47,(2,-1),'2A',0,3),
    (47,(3,1),'2A',0,0),
    (47,(3,-2),'2A',0,3),
    (48,(5,0),'2A',2,0),
    (48,(4,0),'2A',1,0),
    (48,(3,0),'2A',1,0),
    (48,(2,0),'2A',0,0),
    (48,(4,1),'2B',2,0),
    (48,(3,1),'2A',0,0),
    (48,(4,-1),'2A',0,0),
    (48,(3,-1),'2A',0,0),
    (49,(3,3),'2A',1,0),
    (49,(2,3),'2A',0,0),
    (49,(2,0),'2A',0,0),
    (50,(3,0),'2A',1,0),
    (50,(2,0),'2A',0,0),
    (50,(3,-3),'2A',0,0),
    (51,(3,2),'2A',1,0),
    (51,(2,2),'2A',0,0),
    (51,(3,3),'2A',2,0),
    (51,(2,1),'2A',1,0),
    (51,(4,3),'2A',2,0),
    (51,(1,3),'2A',2,0),
    (51,(4,2),'2A',3,0),
    (51,(1,2),'2A',2,0),
    (51,(4,1),'2A',3,0),
    (52,(3,-2),'2B',0,0),
    (52,(2,-2),'2B',0,0),
    (52,(3,-1),'2B',2,0),
    (52,(2,-1),'2B',0,0),
    (52,(3,-3),'2B',1,0),
    (52,(4,-1),'2B',2,0),
    (52,(1,-1),'2B',3,0),
    (52,(4,-2),'2B',3,0),
    (52,(1,-2),'2B',2,0),
    (52,(4,-3),'2B',2,0),
    (53,(4,2),'2A',2,0),
    (53,(2,2),'2A',0,0),
    (53,(2,1),'2A',0,0),
    (53,(3,0),'2A',0,3),
    (53,(2,0),'2A',0,0),
    (54,(4,0),'2B',2,0),
    (54,(2,0),'2A',0,0),
    (54,(4,-1),'2B',0,0),
    (54,(4,-2),'2A',0,3),
    (54,(3,-2),'2A',0,3),
    (55,(4,3),'2A',1,0),
    (55,(2,0),'2A',0,0),
    (56,(3,0),'2A',0,0),
    (56,(2,0),'2A',0,0),
    (56,(4,-3),'2A',0,0),
    (57,(2,1),'2A',0,0),
    (57,(5,0),'2A',3,3),
    (57,(3,0),'2A',0,3),
    (57,(2,0),'2A',0,3),
    (57,(4,2),'2B',2,0),
    (57,(3,2),'2A',0,0),
    (58,(5,0),'2B',3,0),
    (58,(3,0),'2A',0,0),
    (58,(5,-1),'2A',1,3),
    (58,(4,-1),'2A',1,3),
    (58,(2,-1),'2A',0,3),
    (58,(4,1),'2B',2,0),
    (58,(3,1),'2A',3,0),
    (59,(6,0),'2A',4,0),
    (59,(5,0),'2A',4,0),
    (59,(4,0),'2A',4,0),
    (59,(3,0),'2A',0,0),
    (59,(2,0),'2A',0,0),
    (59,(5,1),'2B',4,0),
    (59,(3,1),'2A',2,0),
    (59,(4,-1),'2A',1,0),
    (59,(3,-1),'2A',1,0),
    (59,(4,2),'2A',0,0),
    (60,(4,3),'2A',2,0),
    (60,(2,1),'2A',1,0),
    (60,(5,3),'2A',2,0),
    (60,(1,1),'2A',2,0),
    (61,(4,-1),'2B',2,0),
    (61,(2,-1),'2B',0,0),
    (61,(4,-3),'2B',3,0),
    (61,(5,-1),'2B',2,0),
    (61,(1,-1),'2B',3,0),
    (61,(5,-2),'2B',3,0),
    (61,(5,-3),'2B',2,0),
    (62,(5,2),'2A',2,0),
    (62,(2,2),'2A',0,0),
    (62,(2,1),'2A',0,0),
    (62,(2,0),'2A',0,3),
    (62,(4,3),'2B',1,0),
    (62,(1,1),'2A',2,0),
    (63,(5,0),'2B',2,0),
    (63,(2,0),'2A',0,0),
    (63,(5,-1),'2B',0,0),
    (63,(5,-2),'2A',0,3),
    (63,(3,1),'2A',0,0),
    (64,(5,2),'2A',2,0),
    (64,(5,3),'2A',1,0),
    (64,(2,0),'2A',0,0),
    (65,(2,0),'2A',0,0),
    (65,(5,-3),'2A',1,3),
    (66,(6,1),'2A',3,0),
    (66,(5,1),'2A',1,0),
    (66,(2,1),'2A',0,0),
    (66,(6,0),'2A',3,3),
    (66,(3,0),'2A',0,3),
    (66,(2,0),'2A',0,3),
    (66,(5,2),'2B',3,0),
    (67,(6,0),'2B',3,0),
    (67,(3,0),'2A',0,0),
    (67,(2,0),'2A',0,0),
    (67,(6,-1),'2A',1,3),
    (67,(5,-1),'2A',1,3),
    (67,(2,-1),'2A',0,3),
    (67,(3,1),'2A',2,0),
    (68,(7,0),'2A',4,0),
    (68,(6,0),'2A',4,0),
    (68,(5,0),'2A',4,0),
    (68,(4,0),'2A',0,0),
    (68,(3,0),'2A',0,0),
    (68,(2,0),'2A',0,0),
    (68,(6,1),'2B',4,0),
    (68,(3,1),'2A',2,0),
    (68,(6,-1),'2A',4,0),
    (68,(3,-1),'2A',1,0),
    (68,(5,2),'2B',2,0),
    (68,(4,2),'2A',3,0),
    (68,(8,0),'2A',4,0),
    (69,(5,3),'2A',2,0),
    (69,(2,1),'2A',1,0),
    (69,(6,3),'2A',2,0),
    (69,(6,2),'2A',3,0),
    (69,(1,1),'2A',2,0),
    (70,(2,-1),'2B',0,0),
    (70,(5,-3),'2B',3,0),
    (70,(1,-1),'2B',3,0),
    (70,(6,-3),'2B',3,0),
    (71,(6,2),'2A',2,0),
    (71,(2,2),'2A',0,0),
    (71,(2,0),'2A',0,3),
    (71,(5,3),'2B',1,0),
    (71,(7,1),'2A',2,0),
    (71,(1,1),'2A',2,0),
    (72,(6,0),'2B',2,0),
    (72,(2,0),'2A',0,0),
    (72,(6,-1),'2B',0,0),
    (72,(6,-2),'2A',0,3),
    (72,(3,1),'2A',0,0),
    (72,(7,-1),'2B',2,0),
    (72,(1,-1),'2B',2,0),
    (73,(7,1),'2A',3,0),
    (73,(6,1),'2A',1,0),
    (73,(2,1),'2A',0,0),
    (73,(7,0),'2A',3,3),
    (73,(3,0),'2A',0,3),
    (73,(2,0),'2A',0,3),
    (73,(6,2),'2B',3,0),
    (73,(3,2),'2A',0,0),
    (73,(5,3),'2B',1,0),
    (74,(7,0),'2B',3,0),
    (74,(3,0),'2A',0,0),
    (74,(2,0),'2A',0,0),
    (74,(7,-1),'2A',1,3),
    (74,(6,-1),'2A',1,3),
    (74,(6,1),'2B',3,0),
    (74,(3,1),'2A',2,0),
    (74,(4,2),'2A',2,0),
    (75,(6,2),'2A',2,0),
    (75,(6,3),'2A',1,0),
    (75,(2,0),'2A',0,0),
    (76,(2,0),'2A',0,0),
    (76,(6,-3),'2A',1,3),
    (76,(7,-1),'2B',2,0),
    (77,(8,0),'2A',4,0),
    (77,(7,0),'2A',4,0),
    (77,(3,0),'2A',0,0),
    (77,(2,0),'2A',0,0),
    (77,(7,1),'2B',4,0),
    (77,(3,1),'2A',2,0),
    (77,(7,-1),'2A',4,0),
    (77,(3,-1),'2A',1,0),
    (77,(6,2),'2B',4,0),
    (77,(4,2),'2A',4,0),
    (77,(9,0),'2A',4,0),
    (78,(7,2),'2A',3,0),
    (78,(6,2),'2A',1,0),
    (78,(2,2),'2A',0,0),
    (78,(2,1),'2A',0,0),
    (78,(2,0),'2A',0,3),
    (78,(6,3),'2B',2,0),
    (79,(7,0),'2B',3,0),
    (79,(2,0),'2A',0,0),
    (79,(7,-1),'2B',3,0),
    (79,(7,-2),'2A',1,3),
    (79,(3,1),'2A',2,0),
    (80,(8,1),'2A',3,0),
    (80,(7,1),'2A',1,0),
    (80,(2,1),'2A',0,0),
    (80,(3,0),'2A',0,3),
    (80,(2,0),'2A',0,3),
    (80,(7,2),'2B',3,0),
    (80,(3,2),'2A',0,0),
    (80,(6,3),'2B',2,0),
    (81,(8,0),'2B',3,0),
    (81,(3,0),'2A',0,0),
    (81,(2,0),'2A',0,0),
    (81,(8,-1),'2A',1,3),
    (81,(7,-1),'2A',1,3),
    (81,(7,1),'2B',3,0),
    (81,(3,1),'2A',0,0),
    (82,(9,0),'2A',4,0),
    (82,(8,0),'2A',4,0),
    (82,(4,0),'2A',0,0),
    (82,(3,0),'2A',3,0),
    (82,(2,0),'2A',2,0),
    (82,(8,1),'2B',4,0),
    (82,(7,1),'2B',4,0),
    (82,(4,1),'2A',3,0),
    (82,(3,1),'2A',2,0),
    (82,(8,-1),'2A',4,0),
    (82,(3,-1),'2A',4,0),
    (82,(7,2),'2B',4,0),
    (82,(4,2),'2A',4,0),
    (83,(7,2),'2A',3,0),
    (83,(2,2),'2A',0,3),
    (83,(2,1),'2A',0,0),
    (83,(6,3),'2A',2,0),
    (83,(8,2),'2A',3,0),
    (83,(1,1),'2A',2,0),
    (84,(7,-1),'2B',3,3),
    (84,(2,-1),'2B',0,0),
    (84,(7,-2),'2B',3,3),
    (84,(2,-2),'2B',0,3),
    (84,(7,0),'2B',2,0),
    (84,(3,0),'2A',2,0),
    (84,(8,-1),'2B',3,0),
    (84,(1,-1),'2B',3,0),
    (84,(8,-2),'2B',3,0),
    (85,(8,2),'2A',3,0),
    (85,(2,0),'2A',1,3),
    (86,(8,-1),'2B',3,0),
    (86,(2,0),'2A',0,0),
    (86,(8,-2),'2A',2,3),
    (87,(9,1),'2A',3,0),
    (87,(8,1),'2A',1,0),
    (87,(2,1),'2A',0,0),
    (87,(2,0),'2A',0,3),
    (87,(3,2),'2A',0,0),
    (88,(9,0),'2B',3,0),
    (88,(3,0),'2A',0,0),
    (88,(2,0),'2A',0,0),
    (88,(9,-1),'2A',1,3),
    (88,(8,1),'2B',3,0),
    (89,(7,2),'2A',0,0),
    (89,(2,2),'2A',2,0),
    (89,(9,1),'2A',4,0),
    (89,(8,1),'2A',0,0),
    (89,(2,1),'2A',4,0),
    (89,(9,0),'2A',1,3),
    (89,(8,2),'2A',4,0),
    (89,(6,3),'2B',4,0),
    (90,(9,0),'2B',4,0),
    (90,(4,0),'2A',3,0),
    (90,(9,-1),'2B',4,3),
    (90,(3,-1),'2B',4,0),
    (90,(2,-1),'2B',3,0),
    (90,(3,0),'2A',2,0),
    (90,(8,1),'2B',3,0),
    (90,(5,1),'2A',4,0),
    (91,(10,0),'2A',4,0),
    (91,(9,0),'2A',4,0),
    (91,(3,0),'2A',3,0),
    (91,(2,0),'2A',2,0),
    (91,(9,1),'2B',4,0),
    (91,(8,1),'2B',4,0),
    (91,(7,1),'2B',3,0),
    (91,(4,1),'2A',3,0),
    (91,(3,1),'2A',2,0),
    (91,(9,-1),'2A',4,0),
    (91,(3,-1),'2A',1,0),
    (92,(9,1),'2A',4,0),
    (92,(2,1),'2A',2,0),
    (92,(10,0),'2A',4,0),
    (93,(10,0),'2B',4,0),
    (93,(4,0),'2A',3,0),
    (93,(3,0),'2A',3,0),
    (93,(2,-1),'2A',0,0),
    (93,(9,1),'2B',4,0),
    (93,(5,1),'2A',4,0),
    (94,(11,0),'2A',4,0),
    (94,(10,0),'2A',4,0),
    (94,(3,0),'2A',3,0),
    (94,(2,0),'2A',0,0),
    (94,(9,1),'2B',4,0),
    (94,(5,1),'2A',3,0),
    (94,(4,1),'2A',3,0),
    (94,(7,2),'2B',4,0),
)
K_LAST = (84,81,77,80,80,76,77,69,78,74,75,71,70,71,67,68,67,68,67,68,59,64,63,64,58,58,56,57,60,60,56,57,60,60,57,57,57,53,53,49,50,53,53,49,50,49,46,46,42,46,46,42,43,42,42,39,39,38,39,35,35,36,35,35,31,32,31,31,29,28,29,28,28,25,25,24,25,22,22,22,19,19,17,19,19,17,17,15,15,13,13,12,12,12,11,)
P_WEIGHT = (
    1255555,1255555,4020829,1429910,1608535,2751085,3062038,360902,381201,272224,
    285581,939119,371626,393965,563689,617302,455777,462720,603730,618549,
    210579,1080186,462039,499290,245014,214831,518767,515713,1363256,1386467,
    1523115,1608807,541465,538541,615302,685861,2553477,755762,797618,2693514,
    2673553,1199854,1161273,904155,1079659,5419932,2383710,2316398,10260287,1269987,
    1353566,4391950,4822271,1670015,1848544,2109610,2278692,4113743,4062732,17762562,
    6995957,7751739,2891519,3104695,3526698,3955397,6380109,6568612,27812124,11549523,
    13075425,4616333,4929926,9921061,10208751,5845922,6411798,42347137,7034668,7742472,
    15114980,15357220,60806456,15764492,17518344,13368015,14733015,24405191,25460523,39152438,
    42507879,99921994,47190645,48317181,214109774,
)
INIT_X = (
    0,0,0,0,0,0,0,1019581,1575480,899110,
    908098,3661825,920060,1032542,1752627,1788007,1499793,1528324,1388843,1535101,
    94603,3345126,1225406,1447421,247383,189889,841566,850642,3532574,3936957,
    3557579,3864900,1416267,1447618,1428645,1652065,7597962,1640721,1819888,6062742,
    6348486,3036778,3059872,1920391,2526734,14097359,5460811,5512781,23665945,2715677,
    2977715,9300858,10352162,3658096,4113216,4085403,4491994,8372949,8539606,34174527,
    12665752,14277506,5415615,5923364,5808286,6445663,11251773,11581647,44055815,16632790,
    19132989,6983283,7631399,14031061,14331204,7540436,8374940,51822865,8335999,9312775,
    16265234,16700616,56376156,15210506,17692088,11941587,13509264,19422814,20527768,27226000,
    30405676,67743190,29694078,30418914,121190243,
)
# --- END EXPORTED CERTIFICATE CONSTANTS ---

L = F(L_TEXT)
POP8 = np.array([i.bit_count() for i in range(1 << 8)], dtype=np.int8)
POP10 = np.array([i.bit_count() for i in range(1 << 10)], dtype=np.int8)


# ---------------------------------------------------------------------------
# 1. Exact packed 4-bit frontier geometry and vectorized MITM int64 DP
# ---------------------------------------------------------------------------

_U = np.uint64
_LOW = _U(0x1111111111111111)
_REJECT = _U(2**64 - 1)
_END = _U(2**64 - 2)
_CHUNK = 131072
_FIRST = np.zeros(67, dtype=np.uint64)
_residues = [pow(16, row, 67) for row in range(16)]
check(len(set(_residues)) == 16 and 0 not in _residues, "ambiguous first-row lookup")
_FIRST[_residues] = np.arange(16, dtype=np.uint64)


def _same(words, label):
    difference = words ^ (_LOW * label)
    pairs = difference | (difference >> _U(1))
    return _LOW & ~(pairs | (pairs >> _U(2)))


def _forget(rest, label, continued=False):
    matches = _same(rest, label)
    first = np.maximum(_U(1), _FIRST[(matches & (_U(0) - matches)) % _U(67)])
    relabeled = rest ^ (matches * (label ^ first))
    closed = np.where((rest != 0) | continued, _REJECT, _END)
    return np.where(label == 0, rest, np.where(matches == 0, closed, relabeled))


def _cell(words, row, occupied):
    shift = _U(4 * row)
    field = _U(15) << shift
    left = (words >> shift) & _U(15)
    if not occupied:
        return _forget(words & ~field, left)
    below = (words >> _U(4 * (row - 1))) & _U(15)
    small = np.minimum(left, below)
    large = np.maximum(left, below)
    merged = words ^ (_same(words, large) * (large ^ small))
    joined = np.where(small != 0, merged, words)
    label = np.where(small != 0, small, np.where(large != 0, large, _U(row)))
    return (joined & ~field) | (label << shift)


def _update(words, width, layer, choice):
    if layer == 0:
        pair = _U((choice & 1) | ((choice & 2) << 3))
        old_pair = words & _U(255)
        removed = (old_pair != 0) & ((old_pair & pair) == 0)
        result = _forget(words & ~_U(255), removed.astype(np.uint64), pair != 0)
        return np.where(result < _END, result | pair, result)
    if layer < width - 3:
        return _cell(words, layer + 1, choice != 0)
    middle = _cell(words, width - 2, (choice & 2) != 0)
    result = _cell(middle, width - 1, (choice & 1) != 0)
    result[middle == _REJECT] = _REJECT
    result[middle == _END] = _REJECT if choice & 1 else _END
    if choice == 0:
        result[words == 0] = _REJECT
    return result


def _partitions(run_count):
    def visit(prefix, exposed):
        if len(prefix) == run_count:
            yield prefix
            return
        fresh = len(prefix)
        yield from visit(prefix + (fresh,), exposed + (fresh,))
        for i, first_run in enumerate(exposed):
            yield from visit(prefix + (first_run,), exposed[: i + 1])

    return np.array(list(visit((), ())), dtype=np.intp)


def _initial(width):
    groups = [[] for _ in range((width + 1) // 2 + 1)]
    for occupancy in range(1, 1 << width):
        starts = []
        fields = []
        while occupancy:
            row = (occupancy & -occupancy).bit_length() - 1
            tail = occupancy >> row
            length = ((tail + 1) & ~tail).bit_length() - 1
            starts.append(max(1, row))
            fields.append(((1 << (4 * length)) - 1) // 15 << (4 * row))
            occupancy ^= ((1 << length) - 1) << row
        groups[len(starts)].append((starts, fields))
    sections = [np.zeros(1, dtype=np.uint64)]
    for run_count, group in enumerate(groups[1:], 1):
        packed = np.asarray(group, dtype=np.uint64)
        starts, fields = packed[:, 0], packed[:, 1]
        blocks = _partitions(run_count)
        words = np.zeros((len(group), len(blocks)), dtype=np.uint64)
        for run in range(run_count):
            words |= starts[:, blocks[:, run]] * fields[:, run, None]
        sections.append(words.ravel())
    out = np.concatenate(sections)
    out.sort()
    return out


def _image_set(images):
    words = images.flatten()
    words.sort()
    words = words[: np.searchsorted(words, _END)]
    distinct = np.ones(len(words), dtype=np.bool_)
    distinct[1:] = words[1:] != words[:-1]
    return words[distinct]


def _indices(images, new):
    indices = np.full(len(images), -2, dtype=np.int32)
    for start in range(0, len(images), _CHUNK):
        words = images[start : start + _CHUNK]
        active = words < _END
        keys = words[active]
        targets = np.searchsorted(new, keys)
        check(
            not (np.any(targets >= len(new)) or np.any(new[targets] != keys)),
            f"unlisted frontier in source chunk starting at {start}",
        )
        chunk = indices[start : start + _CHUNK]
        chunk[active] = targets
        chunk[words == _END] = -1
    return indices


def geometry(W):
    check(4 <= W <= 16, "packed strip width must be in 4..16")
    initial_w = old = _initial(W)
    for layer in range(W - 2):
        if layer == W - 3:
            buf = np.empty(len(old), dtype=np.uint64)
            arcs = []
            for choice in range(4):
                for start in range(0, len(old), _CHUNK):
                    stop = start + _CHUNK
                    buf[start:stop] = _update(old[start:stop], W, layer, choice)
                arcs.append(_indices(buf, initial_w))
            del buf
            yield old, initial_w, arcs
            old = initial_w
            continue
        n_ch = 4 if layer == 0 else 2
        buf = np.empty(len(old), dtype=np.uint64)
        uniq_parts = []
        images = []
        for choice in range(n_ch):
            for start in range(0, len(old), _CHUNK):
                stop = start + _CHUNK
                buf[start:stop] = _update(old[start:stop], W, layer, choice)
            images.append(buf.copy())
            buf.sort()
            u_c = buf[: np.searchsorted(buf, _END)]
            if len(u_c):
                d = np.ones(len(u_c), dtype=np.bool_)
                d[1:] = u_c[1:] != u_c[:-1]
                uniq_parts.append(u_c[d].copy())
            del u_c
        new = _image_set(np.concatenate(uniq_parts))
        del uniq_parts
        check(len(new) <= np.iinfo(np.int32).max, "frontier count overflow")
        arcs = [_indices(words, new) for words in images]
        del images
        del buf
        yield old, new, arcs
        old = new


_MG_CACHE = {}


def get_mitm_geom(H):
    if H in _MG_CACHE:
        return _MG_CACHE[H]
    first = None
    fwd_layers = []
    bwd_layers = []
    for li, (old, new, arcs) in enumerate(geometry(H)):
        if first is None:
            first = old
        rows = (0, 1) if li == 0 else ((H - 2, H - 1) if li == H - 3 else (li + 1,))
        n_new = len(new)
        n_old = len(old)
        mask_l = 0
        f_opts = []
        b_opts = []
        for ch, arc in enumerate(arcs):
            bits = 0
            for r in rows:
                bit = 2 if (r == 1 or r == H - 2) else 1
                if ch & bit:
                    bits |= 1 << r
            mask_l |= bits
            valid = np.flatnonzero(arc >= 0).astype(np.int32)
            dsts = arc[valid]
            end_srcs = np.flatnonzero(arc == -1).astype(np.int32)
            order = np.argsort(dsts, kind="mergesort")
            ds, ss = dsts[order], valid[order]
            chg = np.ones(len(ds), dtype=np.bool_)
            chg[1:] = ds[1:] != ds[:-1]
            st = np.flatnonzero(chg)
            cnt = np.diff(np.append(st, len(ds)))
            slots = np.arange(len(ds)) - np.repeat(st, cnt)
            dense_g, sp_d, sp_s = [], [], []
            for k in range(int(cnt.max()) if len(cnt) else 0):
                sel = slots == k
                if k < 2:
                    arr = np.full(n_new, n_old, dtype=np.int32)
                    arr[ds[sel]] = ss[sel]
                    dense_g.append(arr)
                else:
                    sp_d.append(ds[sel].astype(np.int32))
                    sp_s.append(ss[sel].astype(np.int32))
            f_opts.append((bits, dense_g, sp_d, sp_s))
            b_arr = np.where(arc >= 0, arc, n_new).astype(np.int32)
            b_opts.append((bits, b_arr, end_srcs))
        fwd_layers.append((n_new, n_old, mask_l, f_opts))
        bwd_layers.append((n_new, n_old, mask_l, b_opts))

    all_ones = _U(((1 << (4 * H)) - 1) // 15)
    nz = first != 0
    low_nib = np.zeros(len(first), dtype=np.uint64)
    for r in range(H):
        nib = (first >> _U(4 * r)) & _U(15)
        low_nib = np.where((low_nib == 0) & (nib != 0), nib, low_nib)
    one_comp = nz & (((_same(first, low_nib) | _same(first, _U(0))) & all_ones) == all_ones)
    res = (first, one_comp, fwd_layers, bwd_layers)
    _MG_CACHE[H] = res
    return res


def _step_fwd_batch(fwd_layers, A, yes_i, free_i, pay_excl, allow_reseed):
    if allow_reseed:
        A = A.copy()
        A[0, :] = S_SCALE
    cur = A
    for n_new, _n_old, mask_l, f_opts in fwd_layers:
        check(int(cur.max()) < (1 << 39) and int(cur.min()) >= 0, "fwd MITM overflow")
        out = np.zeros((n_new + 1, cur.shape[1]), dtype=np.int64)
        for bits, dense_g, sp_d, sp_s in f_opts:
            if (bits & ~(yes_i | free_i)) or ((yes_i & mask_l) & ~bits):
                continue
            cnt = (bits & ~pay_excl).bit_count()
            if cnt == 0:
                b0 = cur
            elif cnt == 1:
                b0 = (cur * W1) >> W_SHIFT
            else:
                b0 = (cur * W2) >> W_SHIFT
            for g in dense_g:
                out[:-1] += b0[g]
            for di, si in zip(sp_d, sp_s):
                out[di] += b0[si]
        cur = out
    return cur


def _step_bwd_batch(bwd_layers, V, yes_i, free_i, pay_excl, allow_end):
    cur = V
    for _n_new, n_old, mask_l, b_opts in reversed(bwd_layers):
        check(int(cur.max()) < (1 << 39) and int(cur.min()) >= 0, "bwd MITM overflow")
        prev = np.zeros((n_old + 1, cur.shape[1]), dtype=np.int64)
        for bits, b_arr, end_srcs in b_opts:
            if (bits & ~(yes_i | free_i)) or ((yes_i & mask_l) & ~bits):
                continue
            cnt = (bits & ~pay_excl).bit_count()
            g = cur[b_arr]
            if allow_end and len(end_srcs):
                g = g.copy()
                g[end_srcs] += S_SCALE
            if cnt == 1:
                g = (g * W1) >> W_SHIFT
            elif cnt == 2:
                g = (g * W2) >> W_SHIFT
            prev[:-1] += g
        cur = prev
    return cur


def conn_dp_mitm_arr(base_req, anchor, base_free, obs_pts, P_pts, req_mode, split_x):
    """Exact int64 Meet-in-the-Middle connected-subset transfer DP splitting at split_x.
    Every cell weight rounds down via W1 / 2^24 <= 1 / L, guaranteeing an exact lower bound."""
    all_pts = base_req | base_free | set(obs_pts) | set(P_pts)
    min_x = min(q[0] for q in all_pts)
    max_x = max(q[0] for q in all_pts)
    min_y = min(q[1] for q in all_pts)
    max_y = max(q[1] for q in all_pts)
    H = max(4, max_y - min_y + 1)
    first, one_comp, fwd_layers, bwd_layers = get_mitm_geom(H)
    shift = -min_y
    req_min_x = min(q[0] for q in base_req)
    req_max_x = max(q[0] for q in base_req)
    split_x = max(req_min_x, min(req_max_x, split_x))
    ko, kp = len(obs_pts), len(P_pts)
    ktot = ko + kp

    left_bits, right_bits = {}, {}
    for i, (px, py) in enumerate(obs_pts):
        (left_bits if px <= split_x else right_bits).setdefault(px, []).append((i, py, True))
    for i, (px, py) in enumerate(P_pts):
        (left_bits if px <= split_x else right_bits).setdefault(px, []).append((ko + i, py, req_mode))

    by_col = {x: sum(1 << (py + shift) for (px, py) in base_req if px == x) for x in range(min_x, max_x + 1)}
    bf_col = {x: sum(1 << (py + shift) for (px, py) in base_free if px == x) for x in range(min_x, max_x + 1)}
    pe_col = {x: (1 << (anchor[1] + shift)) if anchor[0] == x else 0 for x in range(min_x, max_x + 1)}

    A0 = np.zeros((len(first) + 1, 1), dtype=np.int64)
    A0[0, 0] = S_SCALE
    groups_L = {req_min_x: ([0], A0)}
    for x in range(min_x, split_x + 1):
        pts_x = left_bits.get(x)
        new_groups = {}
        if not pts_x:
            for rmin, (mlist, A) in groups_L.items():
                A2 = _step_fwd_batch(fwd_layers, A, by_col[x], bf_col[x], pe_col[x], x <= rmin)
                if rmin in new_groups:
                    new_groups[rmin][0].extend(mlist)
                    new_groups[rmin][1].append(A2)
                else:
                    new_groups[rmin] = (list(mlist), [A2])
        else:
            cx = len(pts_x)
            for sub in range(1 << cx):
                add_m = 0
                yi = by_col[x]
                fi = bf_col[x]
                has_req = False
                for bi, (bidx, py, is_req) in enumerate(pts_x):
                    bit = (sub >> bi) & 1
                    if bit:
                        add_m |= 1 << bidx
                    if is_req:
                        if bit:
                            yi |= 1 << (py + shift)
                            has_req = True
                    else:
                        if not bit:
                            fi |= 1 << (py + shift)
                for rmin, (mlist, A) in groups_L.items():
                    rmin2 = min(rmin, x) if has_req else rmin
                    A2 = _step_fwd_batch(fwd_layers, A, yi, fi, pe_col[x], x <= rmin2)
                    m2 = [m | add_m for m in mlist]
                    if rmin2 in new_groups:
                        new_groups[rmin2][0].extend(m2)
                        new_groups[rmin2][1].append(A2)
                    else:
                        new_groups[rmin2] = (m2, [A2])
        groups_L = {
            k: (ml, np.concatenate(mats, axis=1) if len(mats) > 1 else mats[0])
            for k, (ml, mats) in new_groups.items()
        }
    L_masks, L_mats = [], []
    for ml, mat in groups_L.values():
        L_masks.extend(ml)
        L_mats.append(mat[:-1])
    L_mat = np.concatenate(L_mats, axis=1) if len(L_mats) > 1 else L_mats[0]

    V0 = np.zeros((len(first) + 1, 1), dtype=np.int64)
    V0[:-1, 0] = one_comp.astype(np.int64) * S_SCALE
    groups_R = {req_max_x: ([0], V0)}
    for x in range(max_x, split_x, -1):
        pts_x = right_bits.get(x)
        new_groups = {}
        if not pts_x:
            for rmax, (mlist, V) in groups_R.items():
                V2 = _step_bwd_batch(bwd_layers, V, by_col[x], bf_col[x], pe_col[x], x > rmax)
                if rmax in new_groups:
                    new_groups[rmax][0].extend(mlist)
                    new_groups[rmax][1].append(V2)
                else:
                    new_groups[rmax] = (list(mlist), [V2])
        else:
            cx = len(pts_x)
            for sub in range(1 << cx):
                add_m = 0
                yi = by_col[x]
                fi = bf_col[x]
                has_req = False
                for bi, (bidx, py, is_req) in enumerate(pts_x):
                    bit = (sub >> bi) & 1
                    if bit:
                        add_m |= 1 << bidx
                    if is_req:
                        if bit:
                            yi |= 1 << (py + shift)
                            has_req = True
                    else:
                        if not bit:
                            fi |= 1 << (py + shift)
                for rmax, (mlist, V) in groups_R.items():
                    rmax2 = max(rmax, x) if has_req else rmax
                    V2 = _step_bwd_batch(bwd_layers, V, yi, fi, pe_col[x], x > rmax2)
                    m2 = [m | add_m for m in mlist]
                    if rmax2 in new_groups:
                        new_groups[rmax2][0].extend(m2)
                        new_groups[rmax2][1].append(V2)
                    else:
                        new_groups[rmax2] = (m2, [V2])
        groups_R = {
            k: (ml, np.concatenate(mats, axis=1) if len(mats) > 1 else mats[0])
            for k, (ml, mats) in new_groups.items()
        }
    R_masks, R_mats = [], []
    for ml, mat in groups_R.values():
        R_masks.extend(ml)
        R_mats.append(mat[:-1])
    R_mat = np.concatenate(R_mats, axis=1) if len(R_mats) > 1 else R_mats[0]

    lmax = int(L_mat.max())
    rmax_v = int(R_mat.max())
    ns = len(first)
    sh_l = sh_r = 0
    while ns * (lmax >> sh_l) * (rmax_v >> sh_r) >= (1 << 62):
        if (lmax >> sh_l) >= (rmax_v >> sh_r):
            sh_l += 1
        else:
            sh_r += 1
    Lm = L_mat >> sh_l if sh_l else L_mat
    Rm = R_mat >> sh_r if sh_r else R_mat
    check(ns * int(Lm.max()) * int(Rm.max()) < (1 << 62), "MITM matmul overflow")
    prod = Lm.T @ Rm
    denom_shift = 70 - sh_l - sh_r
    lm_arr = np.asarray(L_masks, dtype=np.int32)[:, None]
    rm_arr = np.asarray(R_masks, dtype=np.int32)[None, :]
    out = np.zeros(1 << ktot, dtype=np.int64)
    out[(lm_arr | rm_arr).ravel()] = prod.ravel()
    return out, denom_shift


# ---------------------------------------------------------------------------
# 2. Exact two-sided sparse row transfer with m=0 external-contact correction
#    (adapted from PR #1311 / PR #1323, evaluated at R = 98/25 = 3.920)
# ---------------------------------------------------------------------------

def row_words(h):
    def rec(pos, names, last, key):
        if pos > h:
            if key:
                yield key
            return
        b = 16 ** (pos - 1)
        yield from rec(pos + 1, names, 0, key)
        if last:
            yield from rec(pos + 1, names, last, key + b * last)
        else:
            yield from rec(pos + 1, names + (pos,), pos, key + b * pos)
            for j, c in enumerate(names):
                yield from rec(pos + 1, names[: j + 1], c, key + b * c)

    return np.sort(np.fromiter(rec(1, (), 0, 0), dtype=np.int64))


def build_rows(h):
    base = row_words(h)
    start = base[base % 16 == 1]

    def find(keys, query, good=None):
        if good is None:
            good = np.ones(len(query), dtype=np.bool_)
        dst = np.full(len(query), -1, dtype=np.int32)
        found = np.searchsorted(keys, query[good])
        check(bool(np.all(keys[found] == query[good])), "unlisted row state")
        dst[good] = found
        return dst

    def step(x, left, down):
        absent = np.zeros_like(x)
        occupied = np.ones_like(x)
        for a in range(1, h):
            y = (x >> (4 * (a - 1))) & 15
            w = np.where(y == 0, 0, y + 1)
            absent |= w << (4 * a)
            join = (y != 0) & ((y == left) | (y == down))
            occupied |= np.where(join, 1, w) << (4 * a)
        return absent, occupied

    entry = [start]
    skip = []
    for i in range(h - 1):
        x = entry[i]
        y, _ = step(x, 0, 0)
        ok = (x >> (4 * h - 4)) != h
        yy = np.unique(y[ok])
        skip.append(find(yy, y, ok))
        entry.append(yy)
    stages = []
    x = start
    for i in range(h + 1):
        prefix = 16**i - 1
        left = (x & 15) if i else np.zeros_like(x)
        bottom = x >> (4 * (h - 1))
        can_drop = bottom != h
        can_zero = can_drop & ((x & prefix) != 0)
        a, b = step(x, left, bottom if i < h else 0)
        nx = np.union1d(np.union1d(a[can_zero], b), entry[i + 1]) if i < h - 1 else base
        stop = left != 0
        for j in range(i, h):
            stop &= ((x >> (4 * j)) & 15) != j + 1
        stages.append(
            (
                find(nx, a, can_zero),
                find(nx, b, can_drop if i == h else None),
                np.flatnonzero(stop),
                find(start, x[stop] & prefix),
                find(x, entry[i]) if i < h else None,
                np.flatnonzero(left),
            )
        )
        x = nx
    seeds = []
    for i in range(h):
        wired = (
            sum(16 ** (i + j) * (i + 1) for j in range(h - i) if code & (1 << j))
            for code in range(1, 1 << (h - i), 2)
        )
        seeds.append(find(entry[i], np.fromiter(wired, dtype=np.int64)))
    return stages, skip, seeds


def certify_seg_bound(h, W_cyl, R_val, scale=100000):
    stages, skip, seeds = build_rows(h)
    p, q = R_val.numerator, R_val.denominator
    z = F(q, p)
    op = 1 + z

    def apply(a, b, vec):
        check(int(vec.min()) >= 0 and int(vec.max()) * q + p < (1 << 62), "row transfer overflow")
        return np.concatenate([vec[a] + (q * vec[b] + p - 1) // p, [0]])

    def solve_one(early, long_pay):
        end = np.full(len(stages[-1][0]) + 1, long_pay, dtype=np.int64)
        end[-1] = 0
        last = {}
        for i in reversed(range(h)):
            a, b, _, _, ix, left = stages[i]
            end = apply(a, b, end)
            end[left] += early
            last[i] = end[ix]

        def update(front, tail):
            starts = {}
            for i in reversed(range(h + 1)):
                a, b, idle, link, ix, _ = stages[i]
                front = apply(a, b, front)
                front[idle] += tail[link]
                if i == h:
                    newfront = front
                else:
                    subtree = front[ix] + last[i]
                    starts[i] = subtree[seeds[i]]
                    if i < h - 1:
                        subtree += following[skip[i]]
                    following = np.append(subtree, np.int64(0))
            return newfront, following, starts

        f = np.zeros(len(stages[h][0]) + 1, dtype=np.int64)
        t = np.zeros(len(stages[0][0]) + 1, dtype=np.int64)
        for _ in range(70):
            f, t, _ = update(f, t)
        nf, nt, _ = update(f, t)
        gf, gt, _ = update(nf, nt)
        dx, dy = int((gf - nf).max()), int((nf - f).max())
        if 0 < dx < dy:
            k = (104 * dx) // (100 * (dy - dx)) + 2
            check(max(int(gf.max()), int(gt.max())) * (k + 1) < (1 << 61), "extrapolation overflow")
            f = gf + k * (gf - nf)
            t = gt + k * (gt - nt)
        for _ in range(100):
            nf, nt, starts = update(f, t)
            if bool((nf <= f).all()) and bool((nt <= t).all()):
                break
            f, t = nf, nt
        check(bool((nf <= f).all()) and bool((nt <= t).all()), "row supersolution failed")

        base = (
            sum(
                sum(int(w) for i, w in enumerate(starts[j]) if i.bit_count() == c) * (z ** (1 + c))
                for j in range(h)
                for c in range(h - j)
            )
            / scale
        )
        # Exact m=0 external-contact augmentation correction (PR #1323 Sec. 5)
        extra = F(0)
        for g in range(1, h):
            groups = [0] * (h + 1)
            for j in range(h - g):
                for idx in range(1 << (h - j - g - 1)):
                    bits = (idx << 1) + 1
                    padding = ((1 << (h - j)) - 1) ^ ((1 << (bits.bit_length() + g - 1)) - 1)
                    dest = (bits | padding) >> 1
                    diff = int(starts[j][dest]) - int(starts[j][idx])
                    if diff > 0:
                        groups[bits.bit_count()] += diff
            adj = sum(w * (z**c) for c, w in enumerate(groups)) * (1 - z) / (op ** (W_cyl - 1 - g)) / scale
            if adj > extra:
                extra = adj
        return base + extra

    me = solve_one(scale, 0)
    ml = solve_one(0, (scale * p + (p - q) - 1) // (p - q))
    return me, ml


# ---------------------------------------------------------------------------
# 3. Canonical H+ lens table, ancestry-filtered offsets, and last-occurrence
#    window pricing
# ---------------------------------------------------------------------------

def canon(dx, dy):
    if dx > 0 or (dx == 0 and dy > 0):
        return (dx, dy), False
    return (-dx, -dy), True


def build_lenses():
    table = (
        (1, 0, 34), (0, 1, 54), (0, 2, 29), (1, 1, 31), (1, 2, 25),
        (0, 3, 23), (2, 0, 24), (2, 1, 23), (3, 0, 22), (2, 2, 22),
        (3, 1, 21), (1, 3, 21), (2, 3, 20), (0, 4, 19), (4, 0, 19),
        (3, 2, 19), (1, 4, 17), (2, 4, 17), (3, 3, 18), (3, 4, 16),
        (4, 1, 18), (4, 2, 17), (5, 0, 17), (4, 3, 15), (4, 4, 14),
        (5, 1, 15), (5, 2, 14), (6, 0, 14), (6, 1, 13), (7, 0, 12),
        (5, 3, 13), (5, 4, 12), (6, 2, 12), (6, 3, 11), (7, 1, 11),
        (8, 0, 10), (6, 4, 10), (7, 2, 10), (7, 3, 9), (8, 1, 9),
        (9, 0, 8), (7, 4, 8), (8, 2, 8), (9, 1, 7), (8, 3, 7),
        (10, 0, 6), (9, 2, 6), (10, 1, 5), (11, 0, 4), (9, 3, 5),
        (10, 2, 4), (11, 1, 3), (11, 2, 2), (12, 0, 2), (12, 1, 1),
        (13, 0, 0),
    )
    cap = {(x, y): c for x, y, c in table}
    check(all((d, 0) in cap for d in range(1, 14)), "missing horizontal short gap")
    check(len(cap) == len(table), "duplicate pair in lens table")

    rank = {}
    types = []
    for idx, (x, y, _) in enumerate(table):
        check(0 <= x <= 13 and 0 <= y <= 4 and (x > 0 or y > 0), "invalid lens type")
        if x == 0 or y == 0:
            types.append((x, y))
            rank[(x, y)] = idx
        else:
            types.append((x, y))
            types.append((x, -y))
            rank[(x, y)] = idx
            rank[(x, -y)] = idx

    regions = {}
    for idx, (x, y, cap_v) in enumerate(table):
        min_j = -((8 - y) // 2)
        max_j = min_j + 8
        pad = min(6, (26 - x) // 2)
        interior = set()
        for i in range(-pad, x + pad + 1):
            for j in range(min_j, max_j + 1):
                if (i, j) == (0, 0) or (i, j) == (x, y):
                    continue
                u1, _ = canon(i, j)
                u2, _ = canon(x - i, y - j)
                if u1 in rank and u2 in rank and rank[u1] < idx and rank[u2] < idx:
                    if cap_v + abs(y - j) <= cap[(u1[0], abs(u1[1]))] and cap_v + abs(j) <= cap[(u2[0], abs(u2[1]))]:
                        interior.add((i, j))
        pts = interior | {(0, 0), (x, y)}
        check(len({px + 27 * py for px, py in pts}) == len(pts), f"projection collision in D({x},{y})")
        regions[(x, y)] = interior
        if x > 0 and y > 0:
            neg_int = {(i, -j) for (i, j) in interior}
            neg_pts = neg_int | {(0, 0), (x, -y)}
            check(len({px + 27 * py for px, py in neg_pts}) == len(neg_pts), f"projection collision in D({x},{-y})")
            regions[(x, -y)] = neg_int

    # Build exact ancestry-filtered per-gap offset sets (PR #1323 Sec. 2)
    arcs = {v: set() for v in types}
    for v in types:
        fv = v[0] + 27 * v[1]
        for (i, j) in regions[v]:
            fu = i + 27 * j
            u1, fl1 = canon(i, j)
            sh1 = fu if fl1 else 0
            u2, fl2 = canon(v[0] - i, v[1] - j)
            sh2 = fv if fl2 else fu
            arcs[u1].add((v, -sh1))
            arcs[u2].add((v, -sh2))

    K_BIT = 2048
    offsets_by_d = {}
    for t in types:
        ft = t[0] + 27 * t[1]
        holes_mask = sum(1 << (K_BIT + u[0] + 27 * u[1]) for u in regions[t])
        roots = {t: 1 << K_BIT}
        o_d = {}
        for v in types:
            b = roots.get(v, 0)
            if not b:
                continue
            fv = v[0] + 27 * v[1]
            sh_holes = (holes_mask >> fv) if fv >= 0 else (holes_mask << (-fv))
            b &= ~(holes_mask | sh_holes)
            if not b:
                continue
            for par, delta in arcs[v]:
                mb = (b << delta) if delta >= 0 else (b >> (-delta))
                check(mb.bit_length() < 2 * K_BIT and (delta >= 0 or (b & ((1 << (-delta)) - 1)) == 0), "offset bit underflow")
                roots[par] = roots.get(par, 0) | mb
            if v[1] == 0 and 1 <= v[0] <= 13:
                d = v[0]
                for j in range(1, d):
                    b &= ~((1 << (K_BIT - j)) | (1 << (K_BIT + ft - j)))
                if b:
                    vals = []
                    while b:
                        low = b & -b
                        vals.append(low.bit_length() - 1 - K_BIT)
                        b -= low
                    o_d[d] = vals
        check(bool(o_d), f"empty offsets for {t}")
        offsets_by_d[t] = o_d

    proj_min = min(p[0] + 27 * p[1] for v in types for p in (regions[v] | {(0, 0), v}))
    proj_max = max(p[0] + 27 * p[1] for v in types for p in (regions[v] | {(0, 0), v}))
    conflict_dist = proj_max - proj_min
    g_lo = min(min(vec) for t in types for vec in offsets_by_d[t].values())
    g_hi = max(max(vec) for t in types for vec in offsets_by_d[t].values())
    L_win = conflict_dist + (g_hi - g_lo)
    return types, regions, offsets_by_d, conflict_dist, g_lo, g_hi, L_win


def exact_filtered_tail_scaled(ml, r_plus_d, empty_list, e0, e1, term_int, E_shift):
    lo_tail = max(1, ml - 27)
    e_cnt = o_cnt = o_max = nf_mask = 0
    for j in empty_list:
        pos = j - r_plus_d
        if 0 < pos < ml:
            e_cnt += 1
            if pos >= lo_tail:
                nf_mask |= 1 << (ml - 1 - pos)
    for j in (e0, e1):
        pos = j - r_plus_d
        if 0 < pos < ml:
            o_cnt += 1
            if pos > o_max:
                o_max = pos
            if pos >= lo_tail:
                nf_mask |= 1 << (ml - 1 - pos)
    f_tot = (ml - 1) - o_cnt - e_cnt
    row = term_int[o_cnt]
    base_idx = E_shift + f_tot
    tot = 0
    f_tail = 0
    for g in range(1, 28):
        idx = base_idx - (25 if g > 26 else g - 1)
        thresh = ml - g
        if o_max >= thresh:
            tot += row[idx]
        else:
            if thresh >= 1 and not ((nf_mask >> (g - 1)) & 1):
                f_tail += 1
            if f_tail > 0:
                tot += row[idx] - row[idx - f_tail]
    return tot, row[base_idx]


def build_term_table(p_R, q_R, M_max, E_shift):
    n_p = M_max + E_shift + 5
    p_pow = [1] * n_p
    pq_pow = [1] * n_p
    for i in range(1, n_p):
        p_pow[i] = p_pow[i - 1] * p_R
        pq_pow[i] = pq_pow[i - 1] * (p_R + q_R)
    q_pow = [1, q_R, q_R * q_R, q_R**3]
    D_all = (p_R ** (M_max + 3)) * ((p_R + q_R) ** E_shift)
    term_int = []
    for o in range(4):
        qo = q_pow[o]
        row = [0] * (M_max + E_shift + 2)
        for idx in range(M_max + E_shift + 2):
            a = idx - E_shift
            ep = M_max + 3 - o - a
            if ep >= 0:
                row[idx] = qo * p_pow[ep] * pq_pow[idx]
        term_int.append(row)
    return D_all, term_int


def price_window_exact(o_by_d, holes, e0, e1, k, B_out, E_gap, z0, opz, ztail_num, D_all, term_int_z0, E_shift):
    lo = min(min(vec) for vec in o_by_d.values())
    hi = max(max(vec) for vec in o_by_d.values())
    elist = sorted(holes)
    must = {e0, e1}
    fixed = holes | must
    bot = min(fixed)
    top = max(fixed)

    def first(a):
        if a > top + 1:
            return F(1)
        start = max(a, bot)
        f_cnt = sum(1 for j in range(start, top + 1) if j not in fixed)
        m_cnt = sum(1 for j in range(start, top + 1) if j in must)
        return (opz ** (start - a + f_cnt)) * (z0 ** m_cnt)

    def last(u):
        stop = min(u, top + 1)
        f_cnt = sum(1 for j in range(stop, top + 1) if j not in fixed)
        m_cnt = sum(1 for j in range(stop, top + 1) if j in must)
        return (opz ** (u - stop - f_cnt)) * (z0 ** (-m_cnt))

    sc = 10**55
    suf = [0] * (hi - lo + 2)
    eu = [F(0)] * (hi - lo + 1)
    for e, vec in o_by_d.items():
        Ee = E_gap[e]
        for u in vec:
            suf[u - lo] += ceilrat(sc * Ee * last(u))
            eu[u - lo] += Ee
    for u in range(hi - 1, lo - 1, -1):
        suf[u - lo] += suf[u + 1 - lo]

    V = F(0)
    for d, vec in o_by_d.items():
        if d >= k:
            V += B_out[d] * E_gap[d]
        else:
            ml = k - d
            opt1 = ztail_num[ml]
            if len(vec) <= 40:
                opt2 = sum(exact_filtered_tail_scaled(ml, r + d, elist, e0, e1, term_int_z0, E_shift)[0] for r in vec)
                best_num = opt2 if opt2 < opt1 else opt1
            else:
                best_num = opt1
            V += B_out[d] * F(best_num, D_all)
    z2 = z0 * z0
    for d, vec in o_by_d.items():
        bd = B_out[d]
        for r in vec:
            if d >= k and r + d <= hi:
                V += bd * z0 * eu[r + d - lo]
            us = r + max(k, d + 1)
            if us <= hi:
                V += bd * z2 * F(suf[us - lo], sc) * first(r + d + 1)
    return V


# ---------------------------------------------------------------------------
# 4. Multi-point Collision-Bridge + Gated Observable-Class Evaluation
# ---------------------------------------------------------------------------

def dist_box(p, a, b):
    dx = 0
    if p[0] < min(a[0], b[0]):
        dx = min(a[0], b[0]) - p[0]
    elif p[0] > max(a[0], b[0]):
        dx = p[0] - max(a[0], b[0])
    dy = 0
    if p[1] < min(a[1], b[1]):
        dy = min(a[1], b[1]) - p[1]
    elif p[1] > max(a[1], b[1]):
        dy = p[1] - max(a[1], b[1])
    return dx + dy


def gated_key_scalar(max_lvl, w1, w2):
    lvl = max_lvl
    if lvl >= 3 and (w1 & 0xFF).bit_count() + (w2 & 0xFF).bit_count() > GATES[3]:
        lvl = 2
    if lvl >= 4 and (w1 & 0x3FF).bit_count() + (w2 & 0x3FF).bit_count() > GATES[4]:
        lvl = 3
    m = (1 << LVL_BITS[lvl]) - 1
    a, b = w1 & m, w2 & m
    return (lvl << 28) | (min(a, b) << 14) | max(a, b)


def eval_hcand_exact(v, D, ustar, mode, extra_k, split_pol, trim_shift=TRIM_SHIFT):
    """Certify exact downward-rounded int64 class weights B_{v,u*,c} (scaled by 2^B_SHIFT)
    for witness type v, collision point u*, and single deterministic mode in {'v','0','2A','2B'}."""
    x, y = v
    ux, uy = ustar
    fv = x + 27 * y
    fu = ux + 27 * uy
    check(mode in ("v", "0", "2A", "2B"), f"unknown mode {mode}")
    if mode == "v":
        check(ustar == v, "mode v requires u* == v")
    elif mode == "0":
        check(ustar == (0, 0), "mode 0 requires u* == (0,0)")
    else:
        check(ustar in D, f"mode {mode} requires u* in D")

    D_ext = D | {(0, 0), v}
    ML = len(LVL_BITS) - 1
    level = 0
    for l in range(1, ML + 1):
        if all((ux + STENCIL_OFFS[i][0], uy + STENCIL_OFFS[i][1]) in D_ext for i in range(LVL_BITS[l - 1], LVL_BITS[l])):
            level = l
        else:
            break
    nw = LVL_BITS[level]
    # Explicitly verify every active stencil offset lies in D(v) U {(0,0), v}
    for i in range(nw):
        check((ux + STENCIL_OFFS[i][0], uy + STENCIL_OFFS[i][1]) in D_ext, "stencil offset outside D_ext")

    D_le = {p for p in D if p[0] + 27 * p[1] <= fu}
    D_gt = D - D_le
    req1 = {(0, 0), ustar}
    req2 = {v, ustar}
    ex1 = {v} if (mode == "v" or (mode == "2B" and fv < fu)) else set()
    ex2 = {(0, 0)} if (mode == "0" or (mode == "2A" and 0 < fu)) else set()
    check(not (v in ex1 and (0, 0) in ex2), "both endpoints allowed simultaneously")
    check(all(q[0] + 27 * q[1] <= fu for q in ex1 | ex2), "extra endpoint exceeds f(u*)")
    pool1 = D | ex1
    pool2 = D | ex2
    W_pts = {(ux + STENCIL_OFFS[i][0], uy + STENCIL_OFFS[i][1]) for i in range(nw)}

    A_pin, B_pin = set(), set()
    if mode in ("2A", "2B"):
        nbs_v = [(x + dx, y + dy) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)) if (x + dx, y + dy) in (pool2 | req2)]
        nbs_0 = [(dx, dy) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)) if (dx, dy) in (pool1 | req1)]
        if len(nbs_v) == 1 and nbs_v[0] in D_gt and nbs_v[0] not in W_pts:
            B_pin.add(nbs_v[0])
        if len(nbs_0) == 1 and nbs_0[0] in D_gt and nbs_0[0] not in W_pts and nbs_0[0] not in B_pin:
            A_pin.add(nbs_0[0])

    dgt_other = sorted(
        (p for p in D_gt if p not in W_pts and p not in A_pin and p not in B_pin),
        key=lambda p: (
            dist_box(p, (0, 0), ustar) + dist_box(p, v, ustar),
            abs(p[0] - ux) + abs(p[1] - uy),
            p[0] + 27 * p[1],
        ),
    )
    ke = min(extra_k, len(dgt_other))
    P_extra = dgt_other[:ke]
    P_set = set(P_extra)
    A_rest = set(A_pin)
    B_rest = set(B_pin)
    for p in dgt_other[ke:]:
        if split_pol == 1:
            to_A = True
        elif split_pol == 2:
            to_A = False
        elif split_pol == 3:
            to_A = p[0] < ux or (p[0] == ux and abs(ux) + abs(uy) >= abs(x - ux) + abs(y - uy))
        else:
            d1b = dist_box(p, (0, 0), ustar)
            d2b = dist_box(p, v, ustar)
            to_A = d1b < d2b or (d1b == d2b and abs(ux) + abs(uy) >= abs(x - ux) + abs(y - uy))
        if to_A:
            A_rest.add(p)
        else:
            B_rest.add(p)

    W_dgt = D_gt & W_pts
    check(
        not (W_dgt & P_set)
        and not (W_dgt & A_rest)
        and not (W_dgt & B_rest)
        and not (P_set & A_rest)
        and not (P_set & B_rest)
        and not (A_rest & B_rest)
        and (W_dgt | P_set | A_rest | B_rest) == D_gt,
        f"invalid D_gt partition for {v} at {ustar}",
    )

    obs1, o1b, obs2, o2b = [], [], [], []
    fixed1 = fixed2 = dgt_wmask = 0
    for i in range(nw):
        pt = (ux + STENCIL_OFFS[i][0], uy + STENCIL_OFFS[i][1])
        if pt in D_gt:
            dgt_wmask |= 1 << i
        if pt in req1:
            fixed1 |= 1 << i
        elif pt in pool1:
            obs1.append(pt)
            o1b.append(i)
        if pt in req2:
            fixed2 |= 1 << i
        elif pt in pool2:
            obs2.append(pt)
            o2b.append(i)

    f1 = (D_le | A_rest | ex1) - req1 - set(obs1) - P_set
    f2 = (D_le | B_rest | ex2) - req2 - set(obs2) - P_set
    d1, dsh1 = conn_dp_mitm_arr(req1, (0, 0), f1, obs1, P_extra, True, ux)
    d2, dsh2 = conn_dp_mitm_arr(req2, v, f2, obs2, P_extra, False, ux)

    if level == 0:
        tot_exact = sum(int(d1[m]) * int(d2[m]) for m in range(len(d1)))
        return level, F(tot_exact, 1 << (dsh1 + dsh2)), np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.int64)

    m1_max = int(d1.max())
    m2_max = int(d2.max())
    if m1_max == 0 or m2_max == 0:
        return level, F(0), np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.int64)

    # Pre-shift before col_mat accumulation so summing <=16 collapsed masks never overflows int64
    p1 = max(0, m1_max.bit_length() - 55)
    p2 = max(0, m2_max.bit_length() - 55)
    ko1, ko2 = len(obs1), len(obs2)
    d1_2d = (d1 >> p1 if p1 else d1).reshape(1 << ke, 1 << ko1)
    d2_2d = (d2 >> p2 if p2 else d2).reshape(1 << ke, 1 << ko2)
    dsh1 -= p1
    dsh2 -= p2

    map1 = np.full(1 << ko1, fixed1, dtype=np.int32)
    for b, bp in enumerate(o1b):
        map1[((np.arange(1 << ko1) >> b) & 1) == 1] |= 1 << bp
    map2 = np.full(1 << ko2, fixed2, dtype=np.int32)
    for b, bp in enumerate(o2b):
        map2[((np.arange(1 << ko2) >> b) & 1) == 1] |= 1 << bp

    keep2 = ((1 << LVL_BITS[2]) - 1) | dgt_wmask
    keep3 = ((1 << LVL_BITS[3]) - 1) | dgt_wmask

    def col_mat(d_2d, mp_arr):
        nz = np.flatnonzero(d_2d.any(axis=0))
        wk = mp_arr[nz].copy()
        if level >= 3:
            hi3 = POP8[wk & 0xFF] >= GATES[3]
            wk[hi3] &= keep2
            if level >= 4:
                hi4 = (~hi3) & (POP10[wk & 0x3FF] >= GATES[4])
                wk[hi4] &= keep3
        u, inv = np.unique(wk, return_inverse=True)
        mat = np.zeros((1 << ke, len(u)), dtype=np.int64)
        np.add.at(mat, (slice(None), inv), d_2d[:, nz])
        return u, mat

    w1, M1 = col_mat(d1_2d, map1)
    w2, M2 = col_mat(d2_2d, map2)
    if len(w1) == 0 or len(w2) == 0:
        return level, F(0), np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.int64)

    lim_bits = max(23, (61 - ke) // 2)
    s1 = max(0, int(M1.max()).bit_length() - lim_bits)
    s2 = max(0, int(M2.max()).bit_length() - lim_bits)
    if s1:
        M1 = M1 >> s1
    if s2:
        M2 = M2 >> s2
    prod_shift = (dsh1 - s1) + (dsh2 - s2)
    check((1 << ke) * int(M1.max()) * int(M2.max()) < (1 << 62), "M1.T @ M2 overflow")
    P_mat = M1.T @ M2

    ok = ((w1[:, None] & w2[None, :] & dgt_wmask) == 0) & (P_mat > 0)
    i1, i2 = np.nonzero(ok)
    if len(i1) == 0:
        return level, F(0), np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.int64)
    a = w1[i1]
    b = w2[i2]
    vs = P_mat[i1, i2]

    lvl = np.full(len(a), level, dtype=np.int32)
    if level >= 3:
        lvl = np.where((POP8[a & 0xFF].astype(np.int32) + POP8[b & 0xFF].astype(np.int32)) > GATES[3], 2, lvl)
    if level >= 4:
        lvl = np.where(
            (lvl >= 4) & ((POP10[a & 0x3FF].astype(np.int32) + POP10[b & 0x3FF].astype(np.int32)) > GATES[4]),
            3,
            lvl,
        )
    masks = np.array([(1 << LVL_BITS[l]) - 1 for l in range(ML + 1)], dtype=np.int32)[lvl]
    am = a & masks
    bm = b & masks
    keys = (
        (lvl.astype(np.uint32) << np.uint32(28))
        | (np.minimum(am, bm).astype(np.uint32) << np.uint32(14))
        | np.maximum(am, bm).astype(np.uint32)
    )
    uk, inv = np.unique(keys, return_inverse=True)
    rshift = prod_shift - B_SHIFT
    if rshift >= 0:
        max_cnt = int(np.bincount(inv).max()) if len(inv) else 1
        pre_sh = 0
        if max_cnt * int(vs.max()) >= (1 << 62):
            pre_sh = min(rshift, (max_cnt * int(vs.max())).bit_length() - 61)
        acc = np.zeros(len(uk), dtype=np.int64)
        np.add.at(acc, inv, vs >> pre_sh if pre_sh else vs)
        check(int(acc.min()) >= 0, "acc overflow")
        rem_sh = rshift - pre_sh
        out_v = acc >> rem_sh if rem_sh else acc
    else:
        acc = np.zeros(len(uk), dtype=np.int64)
        np.add.at(acc, inv, vs)
        check(int(acc.max()) < (1 << (62 + rshift)), "left shift overflow")
        out_v = acc << (-rshift)

    tot_int = int(out_v.sum())
    thresh = (tot_int >> trim_shift) if (trim_shift > 0 and tot_int > 0) else 0
    nz = out_v > thresh
    uk = uk[nz]
    out_v = out_v[nz]
    return level, F(int(out_v.sum()), 1 << B_SHIFT), uk, out_v


# ---------------------------------------------------------------------------
# 5. Exact zero-float integer Tree-Antichain Primal Certificate
# ---------------------------------------------------------------------------

def neg_exp_int(z_sc, scale=10000):
    """Strictly decreasing positive exact integer approximation to exp(-z_sc / scale).
    Range-reduces z_sc / scale = q + r / scale with Pade [2/2] on [0, 1). Heuristic only."""
    q, r = divmod(z_sc, scale)
    s2 = scale * scale
    num = 12 * s2 - 6 * scale * r + r * r
    den = 12 * s2 + 6 * scale * r + r * r
    if q > 0:
        num *= 367879**q
        den *= 1000000**q
    return num, den


def certify_lower_bound():
    check(F(1 << W_SHIFT, W1) >= L, "W1 cell-weight cap violates 2^24/W1 >= L")
    check(F(W2, 1 << W_SHIFT) <= F(W1, 1 << W_SHIFT) ** 2, "W2 downward rounding violated")
    check(1 < R < C < L < U, "ordering 1 < R < C < L < U failed")

    # 5a. Certify m=0-corrected segment bound at R = 98/25
    Me, Ml = certify_seg_bound(14, 27, R)
    log("seg_bound", "R", str(R), "Me_ceil", ceilrat(Me), "Ml_ceil", ceilrat(Ml))

    p_R, q_R = R.numerator, R.denominator
    z0 = F(q_R, p_R)
    opz = 1 + z0
    check(z0 == 1 / R and opz == F(p_R + q_R, p_R), "R fraction identity")
    for k in range(51):
        rs = z0 + z0 * z0 * sum(opz**j for j in range(k + 1)) + z0 * z0 * (opz**k) * z0 / (1 - z0)
        check(rs == z0 * (opz**k) / (1 - z0), f"single-block identity at k={k}")
    for rg in range(26):
        fs = 1 + sum(z0 * (opz**j) for j in range(rg + 1)) + (opz**rg) * (z0 * z0) / (1 - z0)
        check(fs == (opz**rg) / (1 - z0), f"first-block identity at rg={rg}")

    F25 = opz**25
    B_out = [F(0)] + [(F25 / (1 - z0)) * (Me + (opz ** max(0, 26 - d)) * (Ml + z0)) for d in range(1, 28)]
    E_gap = [F(0)] + [opz ** (-min(25, g - 1)) for g in range(1, 28)]

    # 5b. Build 95-type lens table, ancestry-filtered offsets, and exact window costs
    types, regions, offsets_by_d, conflict_dist, g_lo, g_hi, L_win = build_lenses()
    n_types = len(types)
    check(len(K_LAST) == n_types and len(P_WEIGHT) == n_types and len(INIT_X) == n_types, "table length mismatch")

    M_max = max(K_LAST) + 5
    E_shift = 55
    D_all, term_int = build_term_table(p_R, q_R, M_max, E_shift)
    term_int_z0 = term_int[1:]
    ztail_num = [0] * (M_max + 1)
    for ml in range(1, M_max + 1):
        ztail_num[ml], _ = exact_filtered_tail_scaled(ml, 0, [], -999, -999, term_int_z0, E_shift)

    scale0 = 10**25
    powers = [scale0]
    for _ in range(120000):
        powers.append(powers[-1] * A0.numerator // A0.denominator)

    def assign_cost(need_rat):
        idx = bisect_left(powers, ceilrat(scale0 * need_rat))
        check(idx < len(powers) and F(powers[idx], scale0) >= need_rat, "power table too short")
        return idx

    P_SUM = sum(P_WEIGHT)
    check(all(pw > 0 for pw in P_WEIGHT), "nonpositive P_WEIGHT")
    h_cost = [0] * n_types
    W_vals = [F(0)] * n_types
    cost_sum_check = F(0)
    for ti, v in enumerate(types):
        holes = {u[0] + 27 * u[1] for u in regions[v]}
        fv = v[0] + 27 * v[1]
        wv = price_window_exact(
            offsets_by_d[v], holes, 0, fv, K_LAST[ti], B_out, E_gap, z0, opz, ztail_num, D_all, term_int_z0, E_shift
        )
        check(wv > 0, f"zero window weight for {v}")
        W_vals[ti] = wv
        need = wv * F(P_SUM, P_WEIGHT[ti])
        hi = assign_cost(need)
        h_cost[ti] = hi
        # Verify W_v * A0^(-h_v) <= P_WEIGHT[ti] / P_SUM via exact downward-rounded powers[hi]
        cost_sum_check += wv * F(scale0, powers[hi])
    check(cost_sum_check <= F(1), "window Kraft sum > 1")
    log("windows", "L_win", L_win, "h_min", min(h_cost), "h_max", max(h_cost))

    # 5c. Evaluate all multi-point collision-bridge candidates with strict disjointness checks
    ML = len(LVL_BITS) - 1
    seen_vu = set()
    best_flat_B = [F(0)] * n_types
    has_tree = [False] * n_types
    lvl_keys = [[] for _ in range(ML + 1)]
    lvl_tis = [[] for _ in range(ML + 1)]
    lvl_vals = [[] for _ in range(ML + 1)]

    for ci, (ti, ustar, mode, ek, pol) in enumerate(CAND_SPECS):
        check(0 <= ti < n_types, f"bad type_idx {ti}")
        check((ti, ustar) not in seen_vu, f"duplicate (v, u*) for type {ti} u*={ustar}")
        seen_vu.add((ti, ustar))
        v = types[ti]
        lvl, tot_B, uk, ov = eval_hcand_exact(v, regions[v], ustar, mode, ek, pol)
        if tot_B > best_flat_B[ti]:
            best_flat_B[ti] = tot_B
        if lvl >= 1 and len(uk) > 0:
            has_tree[ti] = True
            lvls = (uk >> np.uint32(28)).astype(np.int32)
            for l in range(1, ML + 1):
                sel = lvls == l
                if np.any(sel):
                    lvl_keys[l].append(uk[sel] & np.uint32(0x0FFFFFFF))
                    lvl_tis[l].append(np.full(int(sel.sum()), ti, dtype=np.int8))
                    lvl_vals[l].append(ov[sel])
        if (ci + 1) % 60 == 0 or ci + 1 == len(CAND_SPECS):
            log("eval_cands", ci + 1, "/", len(CAND_SPECS))

    # Build exact 4-level gated observable tree bottom-up (guaranteeing every child links to its exact prefix parent!)
    node_keys = [None] * (ML + 1)
    parent_of = [None] * (ML + 1)
    e_node = [None] * (ML + 1)
    e_ti = [None] * (ML + 1)
    e_val = [None] * (ML + 1)

    extra_parent_keys = [np.empty(0, dtype=np.uint32) for _ in range(ML + 1)]
    raw_k = [np.concatenate(lvl_keys[l]) if lvl_keys[l] else np.empty(0, dtype=np.uint32) for l in range(ML + 1)]
    raw_t = [np.concatenate(lvl_tis[l]) if lvl_tis[l] else np.empty(0, dtype=np.int8) for l in range(ML + 1)]
    raw_v = [np.concatenate(lvl_vals[l]) if lvl_vals[l] else np.empty(0, dtype=np.int64) for l in range(ML + 1)]
    del lvl_keys, lvl_tis, lvl_vals

    for l in range(ML, 0, -1):
        comb = np.concatenate([raw_k[l], extra_parent_keys[l]]) if len(extra_parent_keys[l]) else raw_k[l]
        uk_l = np.unique(comb)
        node_keys[l] = uk_l
        if l > 1 and len(uk_l) > 0:
            pm = np.uint32((1 << LVL_BITS[l - 1]) - 1)
            pa = (uk_l >> np.uint32(14)) & pm
            pb = uk_l & pm
            pkeys = (np.minimum(pa, pb) << np.uint32(14)) | np.maximum(pa, pb)
            extra_parent_keys[l - 1] = pkeys
    for l in range(1, ML + 1):
        if len(raw_k[l]) > 0:
            pos = np.searchsorted(node_keys[l], raw_k[l]).astype(np.int32)
            check(bool(np.all(node_keys[l][pos] == raw_k[l])), f"node key lookup mismatch l={l}")
            e_node[l] = pos
        else:
            e_node[l] = np.empty(0, dtype=np.int32)
        e_ti[l] = raw_t[l]
        e_val[l] = raw_v[l]
        if l > 1 and len(node_keys[l]) > 0:
            pkeys = extra_parent_keys[l - 1]
            ppos = np.searchsorted(node_keys[l - 1], pkeys).astype(np.int32)
            check(bool(np.all(node_keys[l - 1][ppos] == pkeys)), f"parent key lookup mismatch l={l}")
            parent_of[l] = ppos
        elif l > 1:
            parent_of[l] = np.empty(0, dtype=np.int32)
    del raw_k, raw_t, raw_v, extra_parent_keys

    nn = [0] + [len(node_keys[l]) for l in range(1, ML + 1)]
    tot_ent = sum(len(e_val[l]) for l in range(1, ML + 1))
    log("tree_built", "nn", nn[1:], "tot_ent", tot_ent)

    # 5d. Flat Level-0 types capacity reservation + exact-integer Tree-Antichain Primal Solver
    flat_types = [t for t in range(n_types) if not has_tree[t]]
    tree_types = [t for t in range(n_types) if has_tree[t]]
    for t in flat_types:
        check(best_flat_B[t] > 0, f"zero flat B for {types[t]}")
    T_flat = sum(F(h_cost[t], 1) / best_flat_B[t] for t in flat_types)

    # Precompute exact per-type max and total e_val for guaranteed overflow checking
    max_eval_t = [0] * n_types
    sum_eval_t = [0] * n_types
    for l in range(1, ML + 1):
        if len(e_val[l]) == 0:
            continue
        for t in tree_types:
            sel = e_ti[l] == t
            if np.any(sel):
                mx = int(e_val[l][sel].max())
                if mx > max_eval_t[t]:
                    max_eval_t[t] = mx
                sum_eval_t[t] += int(e_val[l][sel].sum())

    # Warm-start exact integer dual vector x[t] from INIT_X[t]
    X_SUM = 1 << 36
    x_int = [0] * n_types
    s_init = sum(INIT_X[t] for t in tree_types)
    check(s_init > 0, "empty INIT_X")
    for t in tree_types:
        x_int[t] = max(h_cost[t], (INIT_X[t] * X_SUM) // s_init)

    T_AVG = 600
    sum_gain = [0] * n_types
    W_tot = 0
    w_type_arr = np.zeros(n_types, dtype=np.int64)
    gain_it_arr = np.zeros(n_types, dtype=np.int64)

    for it in range(1, T_AVG + 1):
        # Exact zero-float Primal-Driven Deficit heuristic dual weights x_eff around INIT_X
        if it > 5:
            g_norm = [0] * n_types
            for t in tree_types:
                g_norm[t] = (sum_gain[t] * 10**6) // (W_tot * h_cost[t])
            g_min = min(g_norm[t] for t in tree_types)
            g_ref = g_min if g_min > 0 else max(1, sum(g_norm[t] for t in tree_types) // len(tree_types))
            x_eff = [0] * n_types
            se = 0
            for t in tree_types:
                if g_min == 0 and g_norm[t] > 0:
                    z_sc = 60000
                else:
                    rel = ((g_norm[t] - g_min) * 10000) // g_ref
                    z_sc = min(60000, 14 * rel)  # beta_def = 14.0 (clamped at 6.0)
                num, den = neg_exp_int(z_sc, 10000)
                v_e = max(1, (x_int[t] * num) // den)
                x_eff[t] = v_e
                se += v_e
            for t in tree_types:
                w_type_arr[t] = max(1, ((x_eff[t] * X_SUM) // se) // h_cost[t])
        else:
            sx = sum(x_int[t] for t in tree_types)
            for t in tree_types:
                w_type_arr[t] = max(1, ((x_int[t] * X_SUM) // sx) // h_cost[t])

        # Exact overflow guard before int64 tree best-response
        while (
            max(int(w_type_arr[t]) * max_eval_t[t] for t in tree_types) >= (1 << 58)
            or sum(int(w_type_arr[t]) * sum_eval_t[t] for t in tree_types) >= (1 << 61)
        ):
            w_type_arr = np.maximum(np.int64(1), w_type_arr >> np.int64(1))

        best_sub = [None] * (ML + 1)
        win_e = [None] * (ML + 1)
        use_here = [None] * (ML + 1)
        for l in range(ML, 0, -1):
            bsc = np.zeros(nn[l], dtype=np.int64)
            we = np.full(nn[l], -1, dtype=np.int32)
            if len(e_val[l]) > 0:
                sc = w_type_arr[e_ti[l]] * e_val[l]
                np.maximum.at(bsc, e_node[l], sc)
                hits = np.flatnonzero((sc == bsc[e_node[l]]) & (sc > 0))
                we[e_node[l][hits]] = hits
            if l < ML:
                ch_sum = np.zeros(nn[l], dtype=np.int64)
                if len(parent_of[l + 1]) > 0:
                    np.add.at(ch_sum, parent_of[l + 1], best_sub[l + 1])
                uh = (we >= 0) & (bsc >= ch_sum)
                best_sub[l] = np.where(uh, bsc, ch_sum)
            else:
                uh = we >= 0
                best_sub[l] = bsc
            win_e[l] = we
            use_here[l] = uh

        # Top-down disjoint antichain extraction (exact leaf sum <= 1)
        gain_it_arr.fill(0)
        active = np.ones(nn[1], dtype=np.bool_)
        take_all = [None] * (ML + 1)
        for l in range(1, ML + 1):
            tk = active & use_here[l]
            take_all[l] = tk
            if np.any(tk):
                chosen_e = win_e[l][tk]
                np.add.at(gain_it_arr, e_ti[l][chosen_e], e_val[l][chosen_e])
            if l < ML:
                active = (active & ~use_here[l])[parent_of[l + 1]]

        # Direct exact verification of leaf-sum <= 1 antichain invariant on it == 1 and it == T_AVG
        if it == 1 or it == T_AVG:
            cnt_anc = take_all[1].astype(np.int32)
            check(int(cnt_anc.max()) <= 1, "antichain violation at level 1")
            for l in range(2, ML + 1):
                cnt_anc = cnt_anc[parent_of[l]] + take_all[l].astype(np.int32)
                check(int(cnt_anc.max()) <= 1, f"antichain violation at level {l}")

        # Exact unbounded Python int accumulation
        W_tot += 1
        for t in tree_types:
            sum_gain[t] += int(gain_it_arr[t])
        if it % 200 == 0:
            log("tree_lp_iter", it, "/", T_AVG)

    # 5e. Exact rational assembly and final divergence inequalities!
    primal_lam = None
    worst_t = -1
    for t in tree_types:
        g_rat = F(sum_gain[t], W_tot * (1 << B_SHIFT) * h_cost[t])
        if primal_lam is None or g_rat < primal_lam:
            primal_lam = g_rat
            worst_t = t
    check(primal_lam is not None and primal_lam > 0, "zero primal_lam")

    M_tree = F(1, 1) / primal_lam
    M_tot = T_flat + M_tree
    max_h = max(h_cost)
    rate = max(ceilrat(F(h_cost[t], K_LAST[t])) for t in range(n_types))
    D_bud = L_win * rate + max_h
    check(D_bud < M_tot, "conflict budget >= M_tot")
    N = ceilrat(M_tot * M_tot / (M_tot - D_bud)) + max_h + 1
    check(F(1, N - max_h) < (M_tot - D_bud) / (M_tot * M_tot), "independent-set margin failed")

    # Exact rational low-cost tail bound and final lower-bound inequality
    check((R**G_DEN) * (A0**G_NUM) < (C**G_DEN), "low-cost tail exponential check failed")
    check((L / C) ** G_DEN < (1 + F(1, N)) ** G_NUM, "final lower-bound inequality failed")
    check(L > F("4.002531937922"), "L must strictly beat PR #1318 (4.002531937922)")

    log(
        "CERTIFIED",
        "M_ceil", ceilrat(M_tot),
        "rate", rate,
        "D_bud", D_bud,
        "N", N,
        "worst_t", types[worst_t],
        "L", L_TEXT,
    )
    return L, U


# ---------------------------------------------------------------------------
# 6. Independent exhaustive exact finite self-checks (6 checks)
# ---------------------------------------------------------------------------

def self_checks():
    w_ex = F(W1, 1 << W_SHIFT)

    def all_conn(required, free_set):
        pts = list(free_set | required)
        idx = {q: k for k, q in enumerate(pts)}
        n = len(pts)
        ridx = [idx[q] for q in required]
        adj = [[idx[(px + dx, py + dy)] for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)) if (px + dx, py + dy) in idx] for px, py in pts]
        res = []
        for mask in range(1 << n):
            if any(not ((mask >> r) & 1) for r in ridx):
                continue
            vis = 1 << ridx[0]
            q = [ridx[0]]
            while q:
                u = q.pop()
                for nb in adj[u]:
                    if ((mask >> nb) & 1) and not ((vis >> nb) & 1):
                        vis |= 1 << nb
                        q.append(nb)
            if vis == mask:
                res.append(frozenset(pts[k] for k in range(n) if (mask >> k) & 1))
        return res

    # (1) Exhaustive brute-force check of conn_dp_mitm_arr (obs_pts, P_pts, both req_modes)
    for (req, anc, fr, obs, P, rmode, sx) in (
        ({(0, 0), (2, 0)}, (0, 0), {(1, 0), (0, 1), (2, 1), (1, -1)}, [(1, 1), (3, 0)], [(2, -1)], True, 2),
        ({(0, 0), (3, 0)}, (3, 0), {(1, 0), (2, 0), (1, 1), (2, -1)}, [(0, 1), (3, 1)], [(2, 1)], False, 1),
        ({(1, 0), (3, 0)}, (1, 0), {(2, 0), (2, 1), (2, -1), (4, 0)}, [(0, 0), (3, 1)], [(1, 1)], True, 2),
    ):
        got, dsh = conn_dp_mitm_arr(req, anc, fr, obs, P, rmode, sx)
        ko, kp = len(obs), len(P)
        for m in range(1 << (ko + kp)):
            req_m = set(req)
            fr_m = set(fr)
            for i in range(ko):
                if (m >> i) & 1:
                    req_m.add(obs[i])
            for i in range(kp):
                bit = (m >> (ko + i)) & 1
                if rmode:
                    if bit:
                        req_m.add(P[i])
                else:
                    if not bit:
                        fr_m.add(P[i])
            ex = sum(w_ex ** (len(s) - 1) for s in all_conn(req_m, fr_m))
            gv = F(int(got[m]), 1 << dsh)
            check(F(0) <= gv <= ex and ex - gv < F(1, 10**6), f"MITM brute mismatch m={m}")

    # (2) Exhaustive brute-force check of eval_hcand_exact across ALL 4 modes + gated keys
    D_small = {(x, y) for x in range(0, 4) for y in (-1, 0, 1)} - {(0, 0), (3, 0)}
    for v_t, u_t, mode_t in (
        ((3, 0), (1, 0), "2A"),
        ((3, 0), (2, 0), "2B"),
        ((3, 0), (3, 0), "v"),
        ((3, 0), (0, 0), "0"),
    ):
        fu = u_t[0] + 27 * u_t[1]
        fv = v_t[0] + 27 * v_t[1]
        D_gt = {p for p in D_small if p[0] + 27 * p[1] > fu}
        ex1 = {v_t} if (mode_t == "v" or (mode_t == "2B" and fv < fu)) else set()
        ex2 = {(0, 0)} if (mode_t == "0" or (mode_t == "2A" and 0 < fu)) else set()
        f1s = all_conn({(0, 0), u_t}, (D_small | ex1) - {(0, 0), u_t})
        g2s = all_conn({v_t, u_t}, (D_small | ex2) - {v_t, u_t})
        lvl, tot_B, uk, ov = eval_hcand_exact(v_t, D_small, u_t, mode_t, 6, 0, trim_shift=0)
        nw = LVL_BITS[lvl]
        ex_by_key = {}
        ex_tot = F(0)
        for f1 in f1s:
            for g2 in g2s:
                if f1 & g2 & D_gt:
                    continue
                wt = w_ex ** ((len(f1) - 1) + (len(g2) - 1))
                ex_tot += wt
                if lvl > 0:
                    w1 = sum(1 << i for i in range(nw) if (u_t[0] + STENCIL_OFFS[i][0], u_t[1] + STENCIL_OFFS[i][1]) in f1)
                    w2 = sum(1 << i for i in range(nw) if (u_t[0] + STENCIL_OFFS[i][0], u_t[1] + STENCIL_OFFS[i][1]) in g2)
                    k = gated_key_scalar(lvl, w1, w2)
                    ex_by_key[k] = ex_by_key.get(k, F(0)) + wt
        check(F(0) < tot_B <= ex_tot and ex_tot - tot_B < F(1, 10**5), f"eval_hcand tot mismatch {mode_t}")
        if lvl > 0:
            got_map = {int(k): F(int(val), 1 << B_SHIFT) for k, val in zip(uk, ov)}
            for k, gv in got_map.items():
                check(k in ex_by_key and gv <= ex_by_key[k] and ex_by_key[k] - gv < F(1, 10**6), f"key {k} mismatch")

    # (3) Exact Tree-Antichain leaf-sum <= 1 direct check on a 4-level test tree
    par_sm = [
        None,
        None,
        np.array([0, 0, 1, 1, 2, 2], dtype=np.int32),
        np.array([0, 0, 1, 2, 3, 3, 4, 5, 5], dtype=np.int32),
        np.array([0, 1, 1, 2, 3, 4, 5, 6, 7, 8, 8], dtype=np.int32),
    ]
    nn_sm = [0, 3, 6, 9, 11]
    for mask_bits in (0b101, 0b010, 0b001, 0b111, 0b000):
        uh_sm = [None]
        for l in range(1, 5):
            uh_sm.append(np.array([bool(((mask_bits + l + i) >> 1) & 1) for i in range(nn_sm[l])], dtype=np.bool_))
        active = np.ones(nn_sm[1], dtype=np.bool_)
        tk_sm = [None] * 5
        for l in range(1, 5):
            tk_sm[l] = active & uh_sm[l]
            if l < 4:
                active = (active & ~uh_sm[l])[par_sm[l + 1]]
        cnt = tk_sm[1].astype(np.int32)
        for l in range(2, 5):
            cnt = cnt[par_sm[l]] + tk_sm[l].astype(np.int32)
            check(int(cnt.max()) <= 1, "test tree antichain violation")

    # (4) Exhaustive brute-force check of exact_filtered_tail_scaled + price_window_exact
    p_R, q_R = R.numerator, R.denominator
    z0 = F(q_R, p_R)
    opz = 1 + z0
    E_gap = [F(0)] + [opz ** (-min(25, g - 1)) for g in range(1, 28)]
    B_t = [F(0)] + [F(100 + d, 1) for d in range(1, 28)]
    D_t, term_t = build_term_table(p_R, q_R, 16, 40)
    term_tz = term_t[1:]
    zt_t = [0] * 17
    for ml in range(1, 17):
        zt_t[ml], _ = exact_filtered_tail_scaled(ml, 0, [], -999, -999, term_tz, 40)
    holes_t = {2, 4}
    o_t = {1: [-2, 1, 7], 3: [-3, 5, 8]}
    for k_t in (2, 4, 7):
        got_w = price_window_exact(o_t, holes_t, 0, 6, k_t, B_t, E_gap, z0, opz, zt_t, D_t, term_tz, 40)
        br_s = F(0)
        for d, vec in o_t.items():
            if d >= k_t:
                br_s += B_t[d] * E_gap[d]
            else:
                ml = k_t - d
                uw = F(0)
                for mask in range(1 << (ml - 1)):
                    if any(
                        all(
                            not (
                                ((r + d + pos) in holes_t and ((mask >> (pos - 1)) & 1))
                                or ((r + d + pos) in (0, 6) and not ((mask >> (pos - 1)) & 1))
                            )
                            for pos in range(1, ml)
                        )
                        for r in vec
                    ):
                        cnt = mask.bit_count()
                        lo_b = mask.bit_length()
                        for g in range(1, 28):
                            if lo_b + g >= ml:
                                uw += E_gap[g] * (z0 ** (cnt + 1))
                br_s += B_t[d] * uw
        br_l = F(0)
        for d, v1 in o_t.items():
            for r in v1:
                for e, v2 in o_t.items():
                    for u in v2:
                        if u < r + max(k_t, d):
                            continue
                        if u == r + d:
                            br_l += B_t[d] * z0 * E_gap[e]
                        else:
                            mlen = u - (r + d) - 1
                            wm = F(0)
                            for mask in range(1 << mlen):
                                if all(
                                    not (
                                        ((r + d + 1 + pos) in holes_t and ((mask >> pos) & 1))
                                        or ((r + d + 1 + pos) in (0, 6) and not ((mask >> pos) & 1))
                                    )
                                    for pos in range(mlen)
                                ):
                                    wm += z0 ** mask.bit_count()
                            br_l += B_t[d] * (z0 * z0) * E_gap[e] * wm
        check(got_w >= br_s + br_l, f"window price soundness violation k={k_t}")

    # (5) Exhaustive brute-force check of W=5 (h=3, K=2) m=0-corrected segment bound through n=8
    W_s, h_s, K_s = 5, 3, 2
    R_s = F(9, 2)
    z_s = 1 / R_s
    op_s = 1 + z_s
    Me_s, Ml_s = certify_seg_bound(h_s, W_s, R_s)
    steps = (-W_s, -1, 1, W_s)
    svecs = ((-W_s, (0, -1)), (-1, (-1, 0)), (1, (1, 0)), (W_s, (0, 1)))
    levels = {1: {frozenset([0])}}
    for n in range(2, 9):
        nxt = set()
        for s in levels[n - 1]:
            for u in s:
                for st in steps:
                    if u + st not in s:
                        s2 = s | {u + st}
                        mn = min(s2)
                        nxt.add(frozenset(x - mn for x in s2))
        levels[n] = nxt
    segs_gd = {}
    for n in range(1, 9):
        for s in levels[n]:
            coords = {0: (0, 0)}
            q = deque([0])
            while q:
                u = q.popleft()
                ux, uy = coords[u]
                for st, (dx, dy) in svecs:
                    if u + st in s and u + st not in coords:
                        coords[u + st] = (ux + dx, uy + dy)
                        q.append(u + st)
            arr = sorted(s)
            cuts = [-1] + [
                i for i in range(len(arr) - 1) if coords[arr[i]][1] != coords[arr[i + 1]][1] and arr[i + 1] - arr[i] <= K_s
            ] + [len(arr) - 1]
            for ci in range(len(cuts) - 1):
                lo, hi = cuts[ci] + 1, cuts[ci + 1]
                g = 1 if lo == 0 else min(W_s, arr[lo] - arr[lo - 1])
                d = 1 if hi == len(arr) - 1 else min(W_s, arr[hi + 1] - arr[hi])
                segs_gd.setdefault((g, d), set()).add(tuple(x - arr[lo] for x in arr[lo : hi + 1]))
    for (g, d), segs in segs_gd.items():
        emp = sum(z_s ** len(seg) for seg in segs)
        rg, rd = max(0, W_s - 1 - g), max(0, W_s - 1 - d)
        bnd = (op_s**rg / (1 - z_s)) * (Me_s + (op_s**rd) * (Ml_s + z_s))
        check(emp <= bnd, f"W=5 m=0 segment bound violation at (g={g}, d={d})")

    # (6) Explicit W=27 wrapped cylinder animal end-to-end Observable-Class Adaptive Decoding test
    W27 = 27
    svecs27 = ((-W27, (0, -1)), (-1, (-1, 0)), (1, (1, 0)), (W27, (0, 1)))

    def is_conn(cells):
        cells = set(cells)
        st = next(iter(cells))
        vis = {st}
        q = deque([st])
        while q:
            cx, cy = q.popleft()
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nb = (cx + dx, cy + dy)
                if nb in cells and nb not in vis:
                    vis.add(nb)
                    q.append(nb)
        return len(vis) == len(cells)

    def make_wrap(base, vx):
        pts = set()
        for t in range(6):
            pts.add(base - t)
        for k in range(5):
            pts.add(base - 5 - 27 * k)
        bot_l = base - 5 - 27 * 4
        rem_l = 17 - vx
        for t in range(rem_l + 1):
            pts.add(bot_l - t)
        bot_r = bot_l - rem_l
        for k in range(6):
            pts.add(bot_r + 27 * k)
        top_r = bot_r + 27 * 5
        for t in range(6):
            pts.add(top_r - t)
        return pts

    def bridge_h(a, b):
        res = {a}
        cur = a
        while cur + 27 <= b:
            cur += 27
            res.add(cur)
        while cur < b:
            cur += 1
            res.add(cur)
        return res

    s1, s2, s3 = make_wrap(200, 7), make_wrap(800, 7), make_wrap(1400, 3)
    S_all = s1 | bridge_h(212, 677) | s2 | bridge_h(812, 1273) | s3
    mn_S = min(S_all)
    coords = {mn_S: (0, 0)}
    q = deque([mn_S])
    while q:
        u = q.popleft()
        ux, uy = coords[u]
        for st, (dx, dy) in svecs27:
            if u + st in S_all and u + st not in coords:
                coords[u + st] = (ux + dx, uy + dy)
                q.append(u + st)
    check(len(coords) == len(S_all), "W=27 test lift disconnected")
    plane = set(coords.values())
    D7 = {(i, j) for i in range(0, 8) for j in (-2, -1, 0, 1, 2, 3)} - {(0, 0), (7, 0)}
    D3 = {(1, 0), (2, 0), (1, 1), (2, 1), (1, -1), (2, -1)}
    witnesses = [
        {
            "s": 200, "v": (7, 0), "u": (3, 0), "mode": "2A", "D": D7,
            "F1": {(0, 0), (1, 0), (2, 0), (3, 0), (3, -1), (3, -2)},
            "G2": {(7, 0), (6, 0), (5, 0), (4, 0), (3, 0), (3, 1), (3, 2)},
        },
        {
            "s": 800, "v": (7, 0), "u": (4, 1), "mode": "2B", "D": D7,
            "F1": {(0, 0), (1, 0), (2, 0), (3, 0), (4, 0), (4, 1), (5, 0), (6, 0), (7, 0)},
            "G2": {(7, 0), (6, 0), (5, 0), (5, 1), (4, 1), (4, 2), (4, 3), (3, 1)},
        },
        {
            "s": 1400, "v": (3, 0), "u": (3, 0), "mode": "v", "D": D3,
            "F1": {(0, 0), (1, 0), (2, 0), (3, 0), (1, 1)},
            "G2": {(3, 0), (2, 0), (2, -1)},
        },
    ]
    parts = [plane]
    for w_it in witnesses:
        sw, vw, uw, Dw = w_it["s"], w_it["v"], w_it["u"], w_it["D"]
        fv = vw[0] + W27 * vw[1]
        fu = uw[0] + W27 * uw[1]
        check(coords[sw + fv] != (coords[sw][0] + vw[0], coords[sw][1] + vw[1]), "test conflict absent")
        check(all((sw + dx + W27 * dy) not in S_all for (dx, dy) in Dw), "test D not empty")
        D_gt = {p for p in Dw if p[0] + W27 * p[1] > fu}
        check(not (w_it["F1"] & w_it["G2"] & D_gt) and is_conn(w_it["F1"]) and is_conn(w_it["G2"]), "bad test filling")
        D_ext = Dw | {(0, 0), vw}
        lvl = 0
        for l in range(1, len(LVL_BITS)):
            if all((uw[0] + STENCIL_OFFS[i][0], uw[1] + STENCIL_OFFS[i][1]) in D_ext for i in range(LVL_BITS[l - 1], LVL_BITS[l])):
                lvl = l
            else:
                break
        w_it["max_lvl"] = lvl
        if lvl > 0:
            nw = LVL_BITS[lvl]
            m1 = sum(1 << i for i in range(nw) if (uw[0] + STENCIL_OFFS[i][0], uw[1] + STENCIL_OFFS[i][1]) in w_it["F1"])
            m2 = sum(1 << i for i in range(nw) if (uw[0] + STENCIL_OFFS[i][0], uw[1] + STENCIL_OFFS[i][1]) in w_it["G2"])
            w_it["pred_key"] = gated_key_scalar(lvl, m1, m2)
        else:
            w_it["pred_key"] = None
        Ps = coords[sw]
        Psv = coords[sw + fv]
        parts.append({(Ps[0] + dx, Ps[1] + dy) for (dx, dy) in w_it["F1"] if (dx, dy) != (0, 0)})
        parts.append({(Psv[0] + dx - vw[0], Psv[1] + dy - vw[1]) for (dx, dy) in w_it["G2"] if (dx, dy) != vw})

    A_set = set()
    tot_sz = 0
    for p in parts:
        check(not (A_set & p), "W=27 filling part collision")
        A_set |= p
        tot_sz += len(p)
    check(len(A_set) == tot_sz and is_conn(A_set), "W=27 filled animal size/conn failed")

    shift_xy = (137, -42)
    A_tr = {(cx + shift_xy[0], cy + shift_xy[1]) for (cx, cy) in A_set}
    rem = set(A_tr)
    removed = []
    for w_it in sorted(witnesses, key=lambda w: -(w["s"] + w["u"][0] + W27 * w["u"][1])):
        pmap = {}
        for cx, cy in rem:
            pmap.setdefault(cx + W27 * cy, []).append((cx, cy))
        check(all(len(lst) <= 2 for lst in pmap.values()), "multiplicity > 2")
        t_max = max(t for t, lst in pmap.items() if len(lst) == 2)
        c1, c2 = pmap[t_max]
        obs_m1 = sum(1 << i for i, (dx, dy) in enumerate(STENCIL_OFFS) if (c1[0] + dx, c1[1] + dy) in rem)
        obs_m2 = sum(1 << i for i, (dx, dy) in enumerate(STENCIL_OFFS) if (c2[0] + dx, c2[1] + dy) in rem)
        if w_it["max_lvl"] > 0:
            obs_key = gated_key_scalar(w_it["max_lvl"], obs_m1, obs_m2)
            check(obs_key == w_it["pred_key"], "W=27 observable class mismatch")
            leaf_key = gated_key_scalar(len(LVL_BITS) - 1, obs_m1, obs_m2)
            obs_l = obs_key >> 28
            leaf_l = leaf_key >> 28
            check(obs_l <= leaf_l, "obs level > leaf level")
            lm = (1 << LVL_BITS[obs_l]) - 1
            la, lb = (leaf_key >> 14) & lm, leaf_key & lm
            check(((obs_l << 28) | (min(la, lb) << 14) | max(la, lb)) == obs_key, "ancestor projection mismatch")
        vw, uw, mw, Dw = w_it["v"], w_it["u"], w_it["mode"], w_it["D"]
        fu = uw[0] + W27 * uw[1]
        fv = vw[0] + W27 * vw[1]
        s_tr = t_max - fu
        excl_proj = {s_tr + dx + W27 * dy for (dx, dy) in Dw}
        to_del = set()
        if mw in ("v", "2B"):
            check(len(pmap[s_tr]) == 1, "base P_s not unique")
            bx, by = pmap[s_tr][0]
            if (bx + vw[0], by + vw[1]) in rem:
                to_del.add((bx + vw[0], by + vw[1]))
        else:
            check(len(pmap[s_tr + fv]) == 1, "base P_{s+fv} not unique")
            bx, by = pmap[s_tr + fv][0]
            if (bx - vw[0], by - vw[1]) in rem:
                to_del.add((bx - vw[0], by - vw[1]))
        for cx, cy in rem:
            if (cx + W27 * cy) in excl_proj:
                to_del.add((cx, cy))
        rem -= to_del
        removed.append((w_it, s_tr, to_del))

    pmap_fin = {}
    for cx, cy in rem:
        pmap_fin.setdefault(cx + W27 * cy, []).append((cx, cy))
    check(all(len(lst) == 1 for lst in pmap_fin.values()), "leftover doubled projection")
    min_p = min(pmap_fin)
    check({t - min_p + mn_S for t in pmap_fin} == S_all, "S_all recovery mismatch")
    rec_shift = (pmap_fin[min_p][0][0] - coords[mn_S][0], pmap_fin[min_p][0][1] - coords[mn_S][1])
    check(rec_shift == shift_xy, "translation recovery mismatch")
    for w_it, s_tr, bag in removed:
        sw = s_tr - min_p + mn_S
        check(sw == w_it["s"], "witness s recovery mismatch")
        vw = w_it["v"]
        fv = vw[0] + W27 * vw[1]
        Ps = (coords[sw][0] + rec_shift[0], coords[sw][1] + rec_shift[1])
        Psv = (coords[sw + fv][0] + rec_shift[0], coords[sw + fv][1] + rec_shift[1])
        rF1 = {(0, 0)}
        rG2 = {vw}
        for cx, cy in bag:
            d1 = (cx - Ps[0], cy - Ps[1])
            d2 = (cx - Psv[0] + vw[0], cy - Psv[1] + vw[1])
            in1 = d1 in (w_it["D"] | {vw})
            in2 = d2 in (w_it["D"] | {(0, 0)})
            check(in1 ^ in2, "ambiguous deleted filling cell")
            if in1:
                rF1.add(d1)
            else:
                rG2.add(d2)
        check(rF1 == w_it["F1"] and rG2 == w_it["G2"], "F1/G2 recovery mismatch")

    log("self_checks passed (6/6 exact checks: MITM brute, 4-mode gated brute, tree antichain, window price brute, W=5 m=0 seg brute, W=27 L4 obs decode)")


def main():
    self_checks()
    lo, hi = certify_lower_bound()
    out = {"interval": [L_TEXT, "4.5238"]}
    check(F(out["interval"][0]) == lo and F(out["interval"][1]) == hi, "output endpoint mismatch")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
