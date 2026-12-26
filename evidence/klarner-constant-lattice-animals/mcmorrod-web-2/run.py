#!/usr/bin/env python3
"""Certified lower bound for Klarner's constant (fixed square-lattice animals).

Certifies lambda >= L = 4.002532523961 strictly above PR #1331's 4.002532449615 in pure exact
integer and rational arithmetic (zero floating-point literals, names, calls, or operations
anywhere in run.py), paired with the published upper bound U = 4.5238 (Vuong Bui,
arXiv:2511.00461, 2026).

External published inputs:
  - Width-27 twisted-cylinder lower bound limsup c_n^(1/n) >= C = 4.00253176
    (Barequet, Rote, and Shalah, ESA 2015 / CACM 2016; Mira Shalah PhD thesis,
    Sec. 3.2.4, pp. 29-30).
  - Upper endpoint U = 4.5238 (Vuong Bui, arXiv:2511.00461, 2026).

Builds directly on PR #1331 (justinehler-3), PR #1323 (n8butcher-debug-1), PR #1318
(Pirat91-1), PR #1311 (justinehler-1), PR #971 (mrcoven94-17), PR #503 (Nyovelt-1),
PR #478 (mrcoven94-2), PR #400 (TheBeems-2), and PR #1334 (mcmorrod-web-1),
introducing (mcmorrod-web-2):
  1. Disjoint 3-tree observable forest: the 95 lens types are partitioned into three
     subsets, each decoded with its own nested gated stencil (3-cell, 5-cell, and a
     14-cell 5x3 stencil W4 < W8 < W10 < W12 < W14 with gates (12, 10, 8)); since the
     witness type is already encoded by the window prefix code, the per-subset antichain
     certificates add: M = M_A + M_B + M_C.
  2. Exact level-by-level D_gt-stacked contraction, lossless hierarchical parent roll-up
     (class masses below tot >> 20 move to their exact prefix-ancestor class with
     exact mass conservation), exact (node, type) -> max tree deduplication with parent-
     sorted reduceat integer antichain averaging (verified leaf-sum <= 1 every iteration).
  3. Layer-by-layer column-branching meet-in-the-middle int64 transfer DP with cell weight
     2^25 / 8383297, a finer cost base a0 = 2001/2000 (G_DEN = 4000), and a relaxed exact
     integer supersolution for the m = 0 corrected segment bound at R = 98/25.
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

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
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
A0 = F(2001, 2000)
G_DEN = 4000
G_NUM = 166725  # exact check: R**4000 * A0**166725 < C**4000
N_POWERS = 370000
SEG_RELAX = 25

# Exact downward-rounded power-of-2 cell weight: 2^25 / 8383297 = 4.0025340... >= L
W_SHIFT = 25
W1 = 8383297
S_SHIFT = 34
B_SHIFT = 40
CHECK_EVERY = 1

# --- BEGIN EXPORTED CERTIFICATE CONSTANTS ---
L_TEXT = "4.002532523961"
S_A = (0,3,4,)
STENCIL_A = ((-1,0),(0,-1),(-1,-1),)
LVL_BITS_A = (0,1,3,)
GATES_A = (0,0,0,)
S_B = (1,2,5,6,)
STENCIL_B = ((0,-1),(0,1),(-1,0),(-1,-1),(-1,1),)
LVL_BITS_B = (0,1,2,5,)
GATES_B = (0,0,0,0,)
S_C = tuple(range(7, 95))
STENCIL_C = ((-1,0),(1,0),(0,-1),(0,1),(-1,-1),(-1,1),(1,-1),(1,1),(-2,0),(2,0),(-2,-1),(-2,1),(2,-1),(2,1),)
LVL_BITS_C = (0,4,8,10,12,14,)
GATES_C = (0,0,0,12,10,8,)
ROLL_A = 0
ROLL_B = 0
ROLL_C = 20
T_AVG_A = 800
T_AVG_B = 800
T_AVG_C = 550
BETA_A = 16
BETA_B = 16
BETA_C = 14
CANDS_A = (
    (0,(1,0),'v',4,0,1),
    (3,(1,0),'2A',4,0,1),
    (3,(1,0),'2B',4,0,1),
    (3,(1,1),'v',4,0,1),
    (3,(1,1),'v',4,0,2),
    (4,(1,-1),'v',4,0,1),
    (4,(1,0),'2A',4,0,1),
    (4,(1,0),'2B',4,0,1),
    (4,(1,0),'2A',4,0,2),
    (4,(1,0),'2B',4,0,2),
)
CANDS_B = (
    (1,(0,1),'v',4,0,1),
    (2,(0,1),'2A',4,0,1),
    (2,(0,1),'2B',4,0,1),
    (2,(0,1),'2A',4,0,2),
    (2,(0,1),'2B',4,0,2),
    (2,(0,2),'v',4,0,1),
    (5,(0,1),'2A',4,0,1),
    (5,(0,1),'2B',4,0,1),
    (5,(0,1),'2A',4,0,2),
    (5,(0,1),'2B',4,0,2),
    (5,(0,2),'2A',4,0,1),
    (5,(0,2),'2B',4,0,1),
    (5,(1,1),'2A',4,0,1),
    (5,(1,1),'2B',4,0,1),
    (5,(1,1),'2A',4,0,2),
    (5,(1,1),'2B',4,0,2),
    (5,(1,1),'2A',4,0,3),
    (5,(1,1),'2B',4,0,3),
    (5,(1,2),'v',4,0,1),
    (6,(0,-1),'2A',4,0,1),
    (6,(0,-1),'2B',4,0,1),
    (6,(0,-1),'2A',4,0,2),
    (6,(0,-1),'2B',4,0,2),
    (6,(0,0),'0',4,0,1),
    (6,(1,-1),'2A',4,0,1),
    (6,(1,-1),'2B',4,0,1),
    (6,(1,-1),'2A',4,0,2),
    (6,(1,-1),'2B',4,0,2),
    (6,(1,-1),'2A',4,0,3),
    (6,(1,-1),'2B',4,0,3),
    (6,(1,0),'2A',4,0,1),
    (6,(1,0),'2B',4,0,1),
)
CANDS_C = (
    (7,(0,2),'2A',4,0,0),
    (8,(1,0),'2A',4,0,0),
    (9,(1,0),'2A',4,0,0),
    (10,(1,-1),'2A',4,0,0),
    (11,(2,0),'2A',4,0,0),
    (12,(1,1),'2A',2,0,0),
    (13,(1,-1),'2B',2,0,0),
    (14,(2,0),'2A',4,0,0),
    (15,(1,-1),'2A',4,0,0),
    (16,(1,2),'2A',4,0,0),
    (17,(0,-1),'2B',4,0,0),
    (18,(1,2),'2A',2,0,0),
    (18,(1,1),'2A',2,0,0),
    (19,(1,-1),'2B',2,0,0),
    (19,(1,-2),'2B',2,0,0),
    (20,(0,2),'2A',0,0,0),
    (21,(2,0),'2A',0,0,0),
    (22,(1,1),'2A',2,0,0),
    (23,(2,-1),'2B',2,0,0),
    (24,(1,2),'2A',0,2,0),
    (25,(1,-2),'2B',0,0,0),
    (26,(1,2),'2A',0,2,0),
    (27,(1,-2),'2B',0,0,0),
    (28,(1,2),'2A',2,0,0),
    (28,(2,1),'2A',2,2,0),
    (28,(1,1),'2A',2,0,0),
    (29,(2,-1),'2B',2,0,0),
    (29,(1,-1),'2B',2,0,0),
    (29,(1,-2),'2B',2,0,0),
    (30,(2,3),'2A',2,0,0),
    (30,(1,1),'2A',2,0,0),
    (31,(1,-1),'2B',2,0,0),
    (31,(2,-3),'2B',2,0,0),
    (32,(2,1),'2A',0,0,0),
    (32,(2,0),'2A',1,0,0),
    (33,(2,0),'2A',0,0,0),
    (33,(2,-1),'2A',0,3,0),
    (34,(2,1),'2A',1,2,0),
    (35,(2,-1),'2B',1,0,0),
    (36,(3,0),'2A',2,0,0),
    (36,(2,0),'2A',0,0,0),
    (37,(2,2),'2A',1,2,0),
    (37,(2,1),'2A',1,0,0),
    (38,(2,-1),'2B',1,1,0),
    (38,(2,-2),'2B',0,0,0),
    (39,(2,3),'2A',1,0,0),
    (39,(2,1),'2A',0,0,0),
    (40,(2,-1),'2B',1,0,0),
    (40,(2,-3),'2B',0,0,0),
    (41,(2,1),'2A',0,0,0),
    (41,(3,0),'2A',2,0,0),
    (41,(2,0),'2A',0,3,0),
    (42,(3,0),'2B',2,0,0),
    (42,(3,-1),'2A',0,3,0),
    (42,(2,-1),'2A',0,3,0),
    (43,(2,2),'2A',0,0,0),
    (43,(2,1),'2A',0,0,0),
    (43,(3,0),'2A',1,0,0),
    (43,(2,0),'2A',0,0,0),
    (44,(3,0),'2A',2,0,0),
    (44,(3,-1),'2B',0,0,0),
    (44,(3,-2),'2A',0,3,0),
    (44,(2,-2),'2A',0,3,0),
    (45,(3,0),'2A',1,0,0),
    (45,(3,1),'2A',0,0,0),
    (45,(3,-1),'2A',3,0,0),
    (46,(2,1),'2A',0,0,0),
    (46,(4,0),'2A',2,0,0),
    (46,(3,0),'2A',0,3,0),
    (46,(2,0),'2A',0,3,0),
    (46,(3,2),'2B',0,0,0),
    (46,(3,-1),'2A',0,3,0),
    (47,(4,0),'2B',2,0,0),
    (47,(4,-1),'2A',0,3,0),
    (47,(3,-1),'2A',0,3,0),
    (47,(2,-1),'2A',0,3,0),
    (47,(3,1),'2A',0,0,0),
    (47,(3,-2),'2A',0,3,0),
    (48,(5,0),'2A',2,0,0),
    (48,(4,0),'2A',1,0,0),
    (48,(3,0),'2A',1,0,0),
    (48,(2,0),'2A',0,0,0),
    (48,(4,1),'2B',2,0,0),
    (48,(3,1),'2A',0,0,0),
    (48,(4,-1),'2A',0,0,0),
    (48,(3,-1),'2A',0,0,0),
    (49,(3,3),'2A',1,0,0),
    (49,(2,3),'2A',0,0,0),
    (49,(2,0),'2A',0,0,0),
    (50,(3,0),'2A',1,0,0),
    (50,(2,0),'2A',0,0,0),
    (50,(3,-3),'2A',0,0,0),
    (51,(3,2),'2A',1,0,0),
    (51,(2,2),'2A',0,0,0),
    (51,(3,3),'2A',2,0,0),
    (51,(2,1),'2A',1,0,0),
    (51,(4,3),'2A',2,0,0),
    (51,(1,3),'2A',2,0,0),
    (51,(4,2),'2A',3,0,0),
    (51,(1,2),'2A',2,0,0),
    (51,(4,1),'2A',3,0,0),
    (52,(3,-2),'2B',0,0,0),
    (52,(2,-2),'2B',0,0,0),
    (52,(3,-1),'2B',2,0,0),
    (52,(2,-1),'2B',0,0,0),
    (52,(3,-3),'2B',1,0,0),
    (52,(1,-1),'2B',3,0,0),
    (52,(4,-2),'2B',3,0,0),
    (52,(1,-2),'2B',2,0,0),
    (52,(4,-3),'2B',2,0,0),
    (53,(4,2),'2A',2,0,0),
    (53,(2,2),'2A',0,0,0),
    (53,(2,1),'2A',0,0,0),
    (53,(3,0),'2A',0,3,0),
    (53,(2,0),'2A',0,0,0),
    (54,(4,0),'2B',2,0,0),
    (54,(2,0),'2A',0,0,0),
    (54,(4,-1),'2B',0,0,0),
    (54,(4,-2),'2A',0,3,0),
    (54,(3,-2),'2A',0,3,0),
    (55,(4,3),'2A',1,0,0),
    (55,(2,0),'2A',0,0,0),
    (56,(3,0),'2A',0,0,0),
    (56,(2,0),'2A',0,0,0),
    (56,(4,-3),'2A',0,0,0),
    (57,(2,1),'2A',0,0,0),
    (57,(5,0),'2A',3,3,0),
    (57,(3,0),'2A',0,3,0),
    (57,(2,0),'2A',0,3,0),
    (57,(4,2),'2B',2,0,0),
    (58,(5,0),'2B',3,0,0),
    (58,(3,0),'2A',0,0,0),
    (58,(5,-1),'2A',1,3,0),
    (58,(4,-1),'2A',1,3,0),
    (58,(2,-1),'2A',0,3,0),
    (58,(4,1),'2B',2,0,0),
    (58,(3,1),'2A',3,0,0),
    (59,(6,0),'2A',4,0,0),
    (59,(5,0),'2A',4,0,0),
    (59,(4,0),'2A',4,0,0),
    (59,(3,0),'2A',0,0,0),
    (59,(2,0),'2A',0,0,0),
    (59,(5,1),'2B',4,0,0),
    (59,(3,1),'2A',2,0,0),
    (59,(4,-1),'2A',1,0,0),
    (59,(3,-1),'2A',1,0,0),
    (59,(4,2),'2A',0,0,0),
    (60,(4,3),'2A',2,0,0),
    (60,(2,1),'2A',1,0,0),
    (60,(5,3),'2A',2,0,0),
    (60,(1,1),'2A',2,0,0),
    (61,(4,-1),'2B',2,0,0),
    (61,(2,-1),'2B',0,0,0),
    (61,(4,-3),'2B',3,0,0),
    (61,(5,-1),'2B',2,0,0),
    (61,(1,-1),'2B',3,0,0),
    (61,(5,-2),'2B',3,0,0),
    (61,(5,-3),'2B',2,0,0),
    (62,(5,2),'2A',2,0,0),
    (62,(2,2),'2A',0,0,0),
    (62,(2,1),'2A',0,0,0),
    (62,(2,0),'2A',0,3,0),
    (62,(4,3),'2B',1,0,0),
    (62,(1,1),'2A',2,0,0),
    (63,(5,0),'2B',2,0,0),
    (63,(2,0),'2A',0,0,0),
    (63,(5,-1),'2B',0,0,0),
    (63,(5,-2),'2A',0,3,0),
    (63,(3,1),'2A',0,0,0),
    (64,(5,2),'2A',2,0,0),
    (64,(5,3),'2A',1,0,0),
    (64,(2,0),'2A',0,0,0),
    (65,(2,0),'2A',0,0,0),
    (65,(5,-3),'2A',1,3,0),
    (66,(6,1),'2A',3,0,0),
    (66,(5,1),'2A',1,0,0),
    (66,(2,1),'2A',0,0,0),
    (66,(6,0),'2A',3,3,0),
    (66,(3,0),'2A',0,3,0),
    (66,(2,0),'2A',0,3,0),
    (66,(5,2),'2B',3,0,0),
    (67,(6,0),'2B',3,0,0),
    (67,(3,0),'2A',0,0,0),
    (67,(2,0),'2A',0,0,0),
    (67,(6,-1),'2A',1,3,0),
    (67,(5,-1),'2A',1,3,0),
    (67,(2,-1),'2A',0,3,0),
    (67,(3,1),'2A',2,0,0),
    (68,(7,0),'2A',4,0,0),
    (68,(6,0),'2A',4,0,0),
    (68,(5,0),'2A',4,0,0),
    (68,(4,0),'2A',0,0,0),
    (68,(3,0),'2A',0,0,0),
    (68,(2,0),'2A',0,0,0),
    (68,(6,1),'2B',4,0,0),
    (68,(3,1),'2A',2,0,0),
    (68,(6,-1),'2A',4,0,0),
    (68,(3,-1),'2A',1,0,0),
    (68,(5,2),'2B',2,0,0),
    (68,(4,2),'2A',3,0,0),
    (69,(5,3),'2A',2,0,0),
    (69,(2,1),'2A',1,0,0),
    (69,(6,3),'2A',2,0,0),
    (69,(6,2),'2A',3,0,0),
    (69,(1,1),'2A',2,0,0),
    (70,(2,-1),'2B',0,0,0),
    (70,(5,-3),'2B',3,0,0),
    (70,(1,-1),'2B',3,0,0),
    (70,(6,-3),'2B',3,0,0),
    (71,(6,2),'2A',2,0,0),
    (71,(2,2),'2A',0,0,0),
    (71,(2,0),'2A',0,3,0),
    (71,(5,3),'2B',1,0,0),
    (71,(7,1),'2A',2,0,0),
    (71,(1,1),'2A',2,0,0),
    (72,(6,0),'2B',2,0,0),
    (72,(2,0),'2A',0,0,0),
    (72,(6,-1),'2B',0,0,0),
    (72,(6,-2),'2A',0,3,0),
    (72,(3,1),'2A',0,0,0),
    (72,(7,-1),'2B',2,0,0),
    (72,(1,-1),'2B',2,0,0),
    (73,(7,1),'2A',3,0,0),
    (73,(6,1),'2A',1,0,0),
    (73,(2,1),'2A',0,0,0),
    (73,(7,0),'2A',3,3,0),
    (73,(3,0),'2A',0,3,0),
    (73,(2,0),'2A',0,3,0),
    (73,(6,2),'2B',3,0,0),
    (73,(3,2),'2A',0,0,0),
    (73,(5,3),'2B',1,0,0),
    (74,(7,0),'2B',3,0,0),
    (74,(3,0),'2A',0,0,0),
    (74,(2,0),'2A',0,0,0),
    (74,(7,-1),'2A',1,3,0),
    (74,(6,-1),'2A',1,3,0),
    (74,(6,1),'2B',3,0,0),
    (74,(3,1),'2A',2,0,0),
    (74,(4,2),'2A',2,0,0),
    (75,(6,2),'2A',2,0,0),
    (75,(6,3),'2A',1,0,0),
    (75,(2,0),'2A',0,0,0),
    (76,(2,0),'2A',0,0,0),
    (76,(6,-3),'2A',1,3,0),
    (76,(7,-1),'2B',2,0,0),
    (77,(8,0),'2A',4,0,0),
    (77,(7,0),'2A',4,0,0),
    (77,(3,0),'2A',0,0,0),
    (77,(2,0),'2A',0,0,0),
    (77,(7,1),'2B',4,0,0),
    (77,(3,1),'2A',2,0,0),
    (77,(7,-1),'2A',4,0,0),
    (77,(3,-1),'2A',1,0,0),
    (77,(6,2),'2B',4,0,0),
    (77,(4,2),'2A',4,0,0),
    (78,(7,2),'2A',3,0,0),
    (78,(6,2),'2A',1,0,0),
    (78,(2,2),'2A',0,0,0),
    (78,(2,1),'2A',0,0,0),
    (78,(2,0),'2A',0,3,0),
    (78,(6,3),'2B',2,0,0),
    (79,(7,0),'2B',3,0,0),
    (79,(2,0),'2A',0,0,0),
    (79,(7,-1),'2B',3,0,0),
    (79,(7,-2),'2A',1,3,0),
    (79,(3,1),'2A',2,0,0),
    (80,(8,1),'2A',3,0,0),
    (80,(7,1),'2A',1,0,0),
    (80,(2,1),'2A',0,0,0),
    (80,(3,0),'2A',0,3,0),
    (80,(2,0),'2A',0,3,0),
    (80,(7,2),'2B',3,0,0),
    (80,(3,2),'2A',0,0,0),
    (80,(6,3),'2B',2,0,0),
    (81,(8,0),'2B',3,0,0),
    (81,(3,0),'2A',0,0,0),
    (81,(2,0),'2A',0,0,0),
    (81,(8,-1),'2A',1,3,0),
    (81,(7,-1),'2A',1,3,0),
    (81,(7,1),'2B',3,0,0),
    (81,(3,1),'2A',0,0,0),
    (82,(9,0),'2A',4,0,0),
    (82,(8,0),'2A',4,0,0),
    (82,(4,0),'2A',0,0,0),
    (82,(3,0),'2A',3,0,0),
    (82,(2,0),'2A',2,0,0),
    (82,(8,1),'2B',4,0,0),
    (82,(7,1),'2B',4,0,0),
    (82,(4,1),'2A',3,0,0),
    (82,(3,1),'2A',2,0,0),
    (82,(8,-1),'2A',4,0,0),
    (82,(3,-1),'2A',4,0,0),
    (82,(7,2),'2B',4,0,0),
    (82,(4,2),'2A',4,0,0),
    (83,(7,2),'2A',3,0,0),
    (83,(2,2),'2A',0,3,0),
    (83,(2,1),'2A',0,0,0),
    (83,(6,3),'2A',2,0,0),
    (83,(8,2),'2A',3,0,0),
    (83,(1,1),'2A',2,0,0),
    (84,(7,-1),'2B',3,3,0),
    (84,(2,-1),'2B',0,0,0),
    (84,(7,-2),'2B',3,3,0),
    (84,(2,-2),'2B',0,3,0),
    (84,(7,0),'2B',2,0,0),
    (84,(3,0),'2A',2,0,0),
    (84,(8,-1),'2B',3,0,0),
    (84,(1,-1),'2B',3,0,0),
    (84,(8,-2),'2B',3,0,0),
    (85,(8,2),'2A',3,0,0),
    (85,(2,0),'2A',1,3,0),
    (86,(8,-1),'2B',3,0,0),
    (86,(2,0),'2A',0,0,0),
    (86,(8,-2),'2A',2,3,0),
    (87,(9,1),'2A',3,0,0),
    (87,(8,1),'2A',1,0,0),
    (87,(2,1),'2A',0,0,0),
    (87,(2,0),'2A',0,3,0),
    (87,(3,2),'2A',0,0,0),
    (88,(9,0),'2B',3,0,0),
    (88,(3,0),'2A',0,0,0),
    (88,(2,0),'2A',0,0,0),
    (88,(9,-1),'2A',1,3,0),
    (88,(8,1),'2B',3,0,0),
    (89,(7,2),'2A',0,0,0),
    (89,(2,2),'2A',2,0,0),
    (89,(9,1),'2A',4,0,0),
    (89,(8,1),'2A',0,0,0),
    (89,(2,1),'2A',4,0,0),
    (89,(9,0),'2A',1,3,0),
    (89,(8,2),'2A',4,0,0),
    (89,(6,3),'2B',4,0,0),
    (90,(9,0),'2B',4,0,0),
    (90,(4,0),'2A',3,0,0),
    (90,(9,-1),'2B',4,3,0),
    (90,(3,-1),'2B',4,0,0),
    (90,(2,-1),'2B',3,0,0),
    (90,(3,0),'2A',2,0,0),
    (90,(8,1),'2B',3,0,0),
    (90,(5,1),'2A',4,0,0),
    (91,(10,0),'2A',4,0,0),
    (91,(9,0),'2A',4,0,0),
    (91,(3,0),'2A',3,0,0),
    (91,(2,0),'2A',2,0,0),
    (91,(9,1),'2B',4,0,0),
    (91,(8,1),'2B',4,0,0),
    (91,(7,1),'2B',3,0,0),
    (91,(4,1),'2A',3,0,0),
    (91,(3,1),'2A',2,0,0),
    (91,(9,-1),'2A',4,0,0),
    (91,(3,-1),'2A',1,0,0),
    (92,(9,1),'2A',4,0,0),
    (92,(2,1),'2A',2,0,0),
    (92,(10,0),'2A',4,0,0),
    (93,(10,0),'2B',4,0,0),
    (93,(4,0),'2A',3,0,0),
    (93,(3,0),'2A',3,0,0),
    (93,(2,-1),'2A',0,0,0),
    (93,(9,1),'2B',4,0,0),
    (93,(5,1),'2A',4,0,0),
    (94,(11,0),'2A',4,0,0),
    (94,(10,0),'2A',4,0,0),
    (94,(3,0),'2A',3,0,0),
    (94,(2,0),'2A',0,0,0),
    (94,(9,1),'2B',4,0,0),
    (94,(5,1),'2A',3,0,0),
    (94,(4,1),'2A',3,0,0),
    (94,(7,2),'2B',4,0,0),
    (94,(9,0),'2A',2,0,0),
    (94,(4,0),'2A',2,0,0),
    (91,(8,0),'2A',2,0,0),
    (94,(6,0),'2A',2,0,0),
    (91,(4,0),'2A',2,0,0),
    (82,(7,0),'2A',2,0,0),
    (94,(8,1),'2B',2,0,0),
    (94,(7,1),'2A',2,0,0),
    (77,(6,0),'2A',2,0,0),
    (91,(5,0),'2A',2,0,0),
    (93,(2,0),'2A',2,0,0),
    (92,(8,1),'2A',2,0,0),
    (82,(5,0),'2A',2,0,0),
    (77,(4,0),'2A',2,0,0),
    (90,(5,0),'2A',2,0,0),
    (91,(5,1),'2A',2,0,0),
    (93,(5,0),'2A',2,0,0),
    (68,(5,1),'2A',2,0,0),
    (92,(10,1),'2A',2,0,0),
    (77,(5,0),'2A',2,0,0),
    (88,(4,0),'2A',2,0,0),
    (87,(7,1),'2A',2,0,0),
    (93,(6,0),'2A',2,0,0),
    (68,(4,1),'2A',2,0,0),
    (77,(6,1),'2B',2,0,0),
    (88,(5,0),'2A',2,0,0),
    (87,(6,1),'2A',2,0,0),
    (81,(4,0),'2A',2,0,0),
    (93,(8,0),'2B',2,0,0),
    (91,(7,2),'2B',2,0,0),
    (59,(4,1),'2A',2,0,0),
    (88,(6,0),'2A',2,0,0),
    (90,(4,-1),'2B',2,0,0),
    (93,(9,0),'2B',2,0,0),
    (77,(4,1),'2A',2,0,0),
    (86,(3,0),'2A',2,0,0),
    (85,(7,2),'2A',2,0,0),
    (82,(6,2),'2B',2,0,0),
    (84,(4,-1),'2B',2,0,0),
    (88,(7,0),'2B',2,0,0),
    (83,(6,2),'2A',2,0,0),
    (89,(4,2),'2A',2,0,0),
    (74,(4,0),'2A',2,0,0),
    (87,(4,1),'2A',2,0,0),
    (82,(5,2),'2A',2,0,0),
    (93,(6,1),'2A',2,0,0),
    (88,(8,0),'2B',2,0,0),
    (92,(3,1),'2A',2,0,0),
    (89,(3,1),'2A',2,0,0),
    (90,(8,-1),'2B',2,0,0),
    (68,(5,-1),'2A',2,0,0),
    (81,(6,0),'2B',2,0,0),
    (82,(6,-1),'2A',2,0,0),
    (87,(3,1),'2A',2,0,0),
    (93,(7,1),'2B',2,0,0),
    (84,(3,-1),'2B',2,0,0),
    (89,(4,1),'2A',2,0,0),
    (86,(4,0),'2A',2,0,0),
    (80,(4,1),'2A',2,0,0),
    (92,(7,2),'2B',2,0,0),
    (90,(8,0),'2B',2,0,0),
    (89,(5,1),'2A',2,0,0),
    (81,(7,0),'2B',2,0,0),
    (68,(4,-1),'2A',2,0,0),
    (90,(7,-1),'2B',2,0,0),
    (88,(4,1),'2A',2,0,0),
    (87,(7,2),'2B',2,0,0),
    (77,(5,-1),'2A',2,0,0),
    (80,(3,1),'2A',2,0,0),
    (79,(3,0),'2A',2,0,0),
    (84,(4,0),'2A',2,0,0),
    (74,(6,0),'2B',2,0,0),
    (88,(5,1),'2A',2,0,0),
    (77,(5,2),'2A',2,0,0),
    (87,(6,2),'2A',2,0,0),
    (70,(3,-1),'2B',2,0,0),
    (69,(4,3),'2A',2,0,0),
    (67,(4,0),'2A',2,0,0),
    (88,(6,1),'2A',2,0,0),
    (87,(3,0),'2A',2,0,0),
    (73,(3,1),'2A',2,0,0),
    (83,(5,3),'2A',2,0,0),
    (84,(5,-1),'2B',2,0,0),
    (27,(1,-1),'2B',2,0,0),
    (81,(4,1),'2A',2,0,0),
    (80,(6,2),'2B',2,0,0),
    (59,(5,-1),'2A',2,0,0),
    (79,(4,0),'2A',2,0,0),
    (76,(3,0),'2A',2,0,0),
    (81,(5,1),'2A',2,0,0),
    (84,(6,-1),'2B',2,0,0),
    (72,(3,0),'2A',2,0,0),
    (86,(4,-1),'2B',2,0,0),
    (67,(5,0),'2B',2,0,0),
    (80,(6,0),'2A',2,0,0),
    (85,(6,1),'2A',2,0,0),
    (83,(3,2),'2A',2,0,0),
    (70,(4,-1),'2B',2,0,0),
    (74,(4,1),'2A',2,0,0),
    (81,(6,1),'2B',2,0,0),
    (75,(5,3),'2A',2,0,0),
    (80,(5,2),'2A',2,0,0),
    (26,(1,3),'2A',2,0,0),
    (66,(3,1),'2A',2,0,0),
    (84,(5,0),'2A',2,0,0),
    (71,(5,2),'2A',2,0,0),
    (86,(7,-1),'2B',2,0,0),
    (69,(3,3),'2A',2,0,0),
    (73,(5,0),'2A',2,0,0),
    (78,(4,2),'2A',2,0,0),
    (85,(7,1),'2A',2,0,0),
    (79,(5,0),'2B',2,0,0),
    (81,(4,-1),'2A',2,0,0),
    (83,(4,3),'2A',2,0,0),
    (76,(4,-1),'2B',2,0,0),
    (80,(4,0),'2A',2,0,0),
    (86,(3,-1),'2B',2,0,0),
    (85,(4,2),'2A',2,0,0),
    (84,(6,-2),'2B',2,0,0),
    (27,(1,-3),'2B',2,0,0),
    (78,(6,1),'2A',2,0,0),
    (83,(3,1),'2A',2,0,0),
    (72,(4,0),'2A',2,0,0),
    (69,(4,2),'2A',2,0,0),
    (70,(5,-2),'2B',2,0,0),
    (86,(7,0),'2B',2,0,0),
    (75,(5,2),'2A',2,0,0),
    (79,(4,-1),'2B',2,0,0),
    (85,(3,1),'2A',2,0,0),
    (61,(3,-1),'2B',2,0,0),
    (76,(3,-1),'2B',2,0,0),
    (57,(4,1),'2A',2,0,0),
    (60,(3,3),'2A',2,0,0),
    (78,(3,1),'2A',2,0,0),
    (84,(6,0),'2B',2,0,0),
    (83,(5,1),'2A',2,0,0),
    (65,(3,0),'2A',2,0,0),
    (71,(4,2),'2A',2,0,0),
    (79,(6,-1),'2B',2,0,0),
    (69,(3,2),'2A',2,0,0),
    (70,(3,-2),'2B',2,0,0),
)
K_LAST = (84,81,79,81,80,76,77,70,79,76,76,71,71,72,67,68,68,69,68,69,60,64,64,65,60,60,56,57,61,61,57,58,60,60,58,58,57,54,55,50,51,54,54,50,51,50,47,47,43,46,47,43,44,43,43,39,40,39,39,35,36,37,35,36,32,33,31,32,29,29,29,28,28,25,25,25,25,22,22,22,19,19,16,19,20,17,17,14,15,13,13,12,12,12,11,)
P_WEIGHT = (
    892018,914755,263524,367472,1965318,5344954,1137225,29138,62804,96988,
    157238,561041,62355,91872,223217,366962,92096,67517,63561,70717,
    17592,11543967,66377,86714,12475,11037,13402593,17279881,186621,171145,
    223222,232217,4835346,9370903,48136,48944,549127,45621,47018,151199,
    151506,189887,299285,227427,128277,967308,332801,334482,4479438,252660,
    236461,304980,318751,396893,357236,555611,562043,1330660,1125047,15149471,
    826561,834767,1294928,1362048,1294560,1399215,4353888,4493456,33933107,3038695,
    2868429,3034200,3265375,9489134,11894886,2660820,3371996,58212648,6240197,6211552,
    16115920,17530708,75905917,9624709,9620968,12295164,12039967,28221007,29681027,32364979,
    30252208,116013012,47107018,58327743,245958064,
)
INIT_X = (
    1264031,1331004,3595939,1388234,1641735,2988538,3174029,776851,1007252,750423,
    699956,3531713,848131,977165,1680245,1714799,1298820,1313585,1203600,1337181,
    76353,3792870,1113488,1339175,95569,84253,991658,1009193,3143315,3479109,
    3175435,3455161,1603370,1669190,1123310,1240804,7123627,1076637,1162701,3448010,
    3686597,2742890,2909058,1805759,2129630,12742687,4717668,4778258,23169415,2446691,
    2655240,6102282,6579444,3351694,3651041,3743289,4091943,7900885,7907045,35248547,
    9791704,10782623,5244675,5715514,5435330,6001097,11318755,11667379,46981658,14536313,
    16217635,6957553,7622365,14584108,15248061,7057128,8054123,56420084,8573706,9449567,
    17169133,17795766,61270567,14629470,16722142,12300758,13631311,20908379,22119108,27239861,
    29360870,73382616,31062717,33334497,131710438,
)
# --- END EXPORTED CERTIFICATE CONSTANTS ---

TREES = (
    (S_A, STENCIL_A, LVL_BITS_A, GATES_A, ROLL_A, CANDS_A, T_AVG_A, BETA_A),
    (S_B, STENCIL_B, LVL_BITS_B, GATES_B, ROLL_B, CANDS_B, T_AVG_B, BETA_B),
    (S_C, STENCIL_C, LVL_BITS_C, GATES_C, ROLL_C, CANDS_C, T_AVG_C, BETA_C),
)
L = F(L_TEXT)


# ---------------------------------------------------------------------------
# 1. Exact packed 4-bit frontier geometry and layer-by-layer MITM int64 DP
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


def make_mitm_engine(W_SHIFT, W1, S_SHIFT):
    W2 = (W1 * W1) >> W_SHIFT
    S_SCALE = 1 << S_SHIFT
    _U = np.uint64
    _LOW = _U(0x1111111111111111)
    _REJECT = _U(2**64 - 1)
    _END = _U(2**64 - 2)
    _CHUNK = 131072
    _FIRST = np.zeros(67, dtype=np.uint64)
    _residues = [pow(16, row, 67) for row in range(16)]
    assert len(set(_residues)) == 16 and 0 not in _residues
    _FIRST[_residues] = np.arange(16, dtype=np.uint64)
    _MAX_CUR = (1 << 62) // max(W1, W2) - 1

    def _same(words, label):
        difference = words ^ (_LOW * label)
        pairs = difference | (difference >> _U(1))
        return _LOW & ~(pairs | (pairs >> _U(2)))

    _cache = {}

    def get_mitm_geom(H):
        if H in _cache:
            return _cache[H]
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
            fwd_layers.append((rows, n_new, n_old, mask_l, f_opts))
            bwd_layers.append((rows, n_new, n_old, mask_l, b_opts))

        all_ones = _U(((1 << (4 * H)) - 1) // 15)
        nz = first != 0
        low_nib = np.zeros(len(first), dtype=np.uint64)
        for r in range(H):
            nib = (first >> _U(4 * r)) & _U(15)
            low_nib = np.where((low_nib == 0) & (nib != 0), nib, low_nib)
        one_comp = nz & (((_same(first, low_nib) | _same(first, _U(0))) & all_ones) == all_ones)
        res = (first, one_comp, fwd_layers, bwd_layers)
        _cache[H] = res
        return res

    def _apply_fwd_layer(layer, cur, yes_i, free_i, pay_excl):
        _rows, n_new, _n_old, mask_l, f_opts = layer
        if cur.shape[1] == 0:
            return np.zeros((n_new + 1, 0), dtype=np.int64)
        mx = int(cur.max())
        assert mx <= _MAX_CUR and int(cur.min()) >= 0, f"fwd MITM overflow {mx} > {_MAX_CUR}"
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
        return out

    def _apply_bwd_layer(layer, cur, yes_i, free_i, pay_excl, allow_end):
        _rows, _n_new, n_old, mask_l, b_opts = layer
        if cur.shape[1] == 0:
            return np.zeros((n_old + 1, 0), dtype=np.int64)
        mx = int(cur.max())
        assert mx <= _MAX_CUR and int(cur.min()) >= 0, f"bwd MITM overflow {mx} > {_MAX_CUR}"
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
        return prev

    def _run_bwd_col_branch(bwd_layers, A_init, mlist_init, pts_branch, yes_base, free_base, pay_excl, shift, allow_end, prune_zero):
        cur = A_init
        mlist = mlist_init
        hreq = [False] * len(mlist)
        for layer in reversed(bwd_layers):
            rows = layer[0]
            l_pts = [p for p in pts_branch if (p[1] + shift) in rows] if pts_branch else ()
            if not l_pts:
                cur = _apply_bwd_layer(layer, cur, yes_base, free_base, pay_excl, allow_end)
            else:
                out_mats, out_ml, out_hr = [], [], []
                nl = len(l_pts)
                for sub in range(1 << nl):
                    add_m = 0
                    yi = yes_base
                    fi = free_base
                    sub_hr = False
                    for bi, (bidx, py, is_req) in enumerate(l_pts):
                        bit = (sub >> bi) & 1
                        if bit:
                            add_m |= 1 << bidx
                        if is_req:
                            if bit:
                                yi |= 1 << (py + shift)
                                sub_hr = True
                        else:
                            if not bit:
                                fi |= 1 << (py + shift)
                    nxt = _apply_bwd_layer(layer, cur, yi, fi, pay_excl, allow_end)
                    if prune_zero:
                        nz = np.any(nxt, axis=0)
                        if np.any(nz):
                            if not np.all(nz):
                                nxt = nxt[:, nz]
                                idx_nz = np.flatnonzero(nz)
                                out_ml.extend(mlist[j] | add_m for j in idx_nz)
                                out_hr.extend(hreq[j] or sub_hr for j in idx_nz)
                            else:
                                out_ml.extend(m | add_m for m in mlist)
                                out_hr.extend(hr or sub_hr for hr in hreq)
                            out_mats.append(nxt)
                    else:
                        out_ml.extend(m | add_m for m in mlist)
                        out_hr.extend(hr or sub_hr for hr in hreq)
                        out_mats.append(nxt)
                if not out_mats:
                    return np.zeros((layer[2] + 1, 0), dtype=np.int64), [], []
                cur = np.concatenate(out_mats, axis=1) if len(out_mats) > 1 else out_mats[0]
                mlist = out_ml
                hreq = out_hr
        return cur, mlist, hreq

    def conn_dp_mitm_arr(base_req, anchor, base_free, obs_pts, P_pts, req_mode, split_x):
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
            yb, fb, pe = by_col[x], bf_col[x], pe_col[x]
            new_groups = {}
            for rmin, (mlist, A) in groups_L.items():
                cur = A
                if x <= rmin:
                    cur = cur.copy()
                    cur[0, :] = S_SCALE
                prune_zero = x >= rmin
                ml = mlist
                hr = [False] * len(ml)
                for layer in fwd_layers:
                    rows = layer[0]
                    l_pts = [p for p in pts_x if (p[1] + shift) in rows] if pts_x else ()
                    if not l_pts:
                        cur = _apply_fwd_layer(layer, cur, yb, fb, pe)
                    else:
                        out_mats, out_ml, out_hr = [], [], []
                        nl = len(l_pts)
                        for sub in range(1 << nl):
                            add_m = 0
                            yi = yb
                            fi = fb
                            sub_hr = False
                            for bi, (bidx, py, is_req) in enumerate(l_pts):
                                bit = (sub >> bi) & 1
                                if bit:
                                    add_m |= 1 << bidx
                                if is_req:
                                    if bit:
                                        yi |= 1 << (py + shift)
                                        sub_hr = True
                                else:
                                    if not bit:
                                        fi |= 1 << (py + shift)
                            nxt = _apply_fwd_layer(layer, cur, yi, fi, pe)
                            if prune_zero:
                                nz = np.any(nxt, axis=0)
                                if np.any(nz):
                                    if not np.all(nz):
                                        nxt = nxt[:, nz]
                                        idx_nz = np.flatnonzero(nz)
                                        out_ml.extend(ml[j] | add_m for j in idx_nz)
                                        out_hr.extend(hr[j] or sub_hr for j in idx_nz)
                                    else:
                                        out_ml.extend(m | add_m for m in ml)
                                        out_hr.extend(h or sub_hr for h in hr)
                                    out_mats.append(nxt)
                            else:
                                out_ml.extend(m | add_m for m in ml)
                                out_hr.extend(h or sub_hr for h in hr)
                                out_mats.append(nxt)
                        if not out_mats:
                            cur = np.zeros((layer[1] + 1, 0), dtype=np.int64)
                            ml = []
                            hr = []
                            break
                        cur = np.concatenate(out_mats, axis=1) if len(out_mats) > 1 else out_mats[0]
                        ml = out_ml
                        hr = out_hr
                if len(ml) == 0:
                    continue
                if any(hr) and x < rmin:
                    idx_t = [j for j, h in enumerate(hr) if h]
                    idx_f = [j for j, h in enumerate(hr) if not h]
                    if idx_t:
                        k2 = x
                        ml2 = [ml[j] for j in idx_t]
                        m2 = cur[:, idx_t]
                        if k2 in new_groups:
                            new_groups[k2][0].extend(ml2)
                            new_groups[k2][1].append(m2)
                        else:
                            new_groups[k2] = (ml2, [m2])
                    if idx_f:
                        k2 = rmin
                        ml2 = [ml[j] for j in idx_f]
                        m2 = cur[:, idx_f]
                        if k2 in new_groups:
                            new_groups[k2][0].extend(ml2)
                            new_groups[k2][1].append(m2)
                        else:
                            new_groups[k2] = (ml2, [m2])
                else:
                    if rmin in new_groups:
                        new_groups[rmin][0].extend(ml)
                        new_groups[rmin][1].append(cur)
                    else:
                        new_groups[rmin] = (list(ml), [cur])
            groups_L = {
                k: (ml, np.concatenate(mats, axis=1) if len(mats) > 1 else mats[0])
                for k, (ml, mats) in new_groups.items()
            }
            if not groups_L:
                return np.zeros(1 << ktot, dtype=np.int64), 2 * S_SHIFT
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
            yb, fb, pe = by_col[x], bf_col[x], pe_col[x]
            has_req_pts = bool(pts_x) and any(is_req for _, _, is_req in pts_x)
            new_groups = {}
            for rmax, (mlist, V) in groups_R.items():
                if x <= rmax or not has_req_pts:
                    cur, ml, hr = _run_bwd_col_branch(
                        bwd_layers, V, mlist, pts_x, yb, fb, pe, shift, x > rmax, x <= rmax
                    )
                    if len(ml) == 0:
                        continue
                    if any(hr) and x > rmax:
                        # (Impossible since has_req_pts is False when x > rmax reaches here)
                        raise RuntimeError("unreachable")
                    if rmax in new_groups:
                        new_groups[rmax][0].extend(ml)
                        new_groups[rmax][1].append(cur)
                    else:
                        new_groups[rmax] = (ml, [cur])
                else:
                    # x > rmax AND has_req_pts: split into Pass A (all req=0, allow_end=True) & Pass B (any req=1, allow_end=False)
                    nonreq_pts = [p for p in pts_x if not p[2]]
                    cur_a, ml_a, _ = _run_bwd_col_branch(
                        bwd_layers, V, mlist, nonreq_pts, yb, fb, pe, shift, True, False
                    )
                    if len(ml_a):
                        if rmax in new_groups:
                            new_groups[rmax][0].extend(ml_a)
                            new_groups[rmax][1].append(cur_a)
                        else:
                            new_groups[rmax] = (ml_a, [cur_a])
                    cur_b, ml_b, hr_b = _run_bwd_col_branch(
                        bwd_layers, V, mlist, pts_x, yb, fb, pe, shift, False, True
                    )
                    if len(ml_b) and any(hr_b):
                        idx_t = [j for j, h in enumerate(hr_b) if h]
                        ml2 = [ml_b[j] for j in idx_t]
                        m2 = cur_b[:, idx_t]
                        if x in new_groups:
                            new_groups[x][0].extend(ml2)
                            new_groups[x][1].append(m2)
                        else:
                            new_groups[x] = (ml2, [m2])
            groups_R = {
                k: (ml, np.concatenate(mats, axis=1) if len(mats) > 1 else mats[0])
                for k, (ml, mats) in new_groups.items()
            }
            if not groups_R:
                return np.zeros(1 << ktot, dtype=np.int64), 2 * S_SHIFT
        R_masks, R_mats = [], []
        for ml, mat in groups_R.values():
            R_masks.extend(ml)
            R_mats.append(mat[:-1])
        R_mat = np.concatenate(R_mats, axis=1) if len(R_mats) > 1 else R_mats[0]

        lmax = int(L_mat.max())
        rmax_v = int(R_mat.max())
        if lmax == 0 or rmax_v == 0:
            return np.zeros(1 << ktot, dtype=np.int64), 2 * S_SHIFT
        ns = len(first)
        sh_l = sh_r = 0
        while ns * (lmax >> sh_l) * (rmax_v >> sh_r) >= (1 << 62):
            if (lmax >> sh_l) >= (rmax_v >> sh_r):
                sh_l += 1
            else:
                sh_r += 1
        Lm = L_mat >> sh_l if sh_l else L_mat
        Rm = R_mat >> sh_r if sh_r else R_mat
        assert ns * int(Lm.max()) * int(Rm.max()) < (1 << 62), "MITM matmul overflow"
        prod = Lm.T @ Rm
        denom_shift = 2 * S_SHIFT - sh_l - sh_r
        lm_arr = np.asarray(L_masks, dtype=np.int32)[:, None]
        rm_arr = np.asarray(R_masks, dtype=np.int32)[None, :]
        out = np.zeros(1 << ktot, dtype=np.int64)
        out[(lm_arr | rm_arr).ravel()] = prod.ravel()
        return out, denom_shift

    return conn_dp_mitm_arr, get_mitm_geom


conn_dp_mitm_arr, get_mitm_geom = make_mitm_engine(W_SHIFT, W1, S_SHIFT)


# ---------------------------------------------------------------------------
# 2. Two-sided sparse row-transfer segment bound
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


def certify_seg_bound(h, W_cyl, R_val, scale=100000, relax=0):
    """m=0-corrected two-sided sparse segment bound (PR #1323) with an exact integer
    supersolution; after convergence, `relax` further monotone sweeps (each re-verified
    elementwise non-increasing, hence each iterate remains a supersolution)."""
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
            check(int(last[i].min()) >= 0 and int(last[i].max()) < (1 << 61), "last overflow")

        def update(front, tail):
            starts = {}
            for i in reversed(range(h + 1)):
                a, b, idle, link, ix, _ = stages[i]
                front = apply(a, b, front)
                front[idle] += tail[link]
                check(int(front.min()) >= 0 and int(front.max()) < (1 << 61), "front overflow")
                if i == h:
                    newfront = front
                else:
                    subtree = front[ix] + last[i]
                    check(int(subtree.min()) >= 0 and int(subtree.max()) < (1 << 61), "subtree overflow")
                    starts[i] = subtree[seeds[i]]
                    if i < h - 1:
                        subtree = subtree + following[skip[i]]
                        check(int(subtree.min()) >= 0 and int(subtree.max()) < (1 << 61), "subtree overflow")
                    following = np.append(subtree, np.int64(0))
            return newfront, following, starts

        f = np.zeros(len(stages[h][0]) + 1, dtype=np.int64)
        t = np.zeros(len(stages[0][0]) + 1, dtype=np.int64)
        for _ in range(80):
            f, t, _ = update(f, t)
        nf, nt, _ = update(f, t)
        gf, gt, _ = update(nf, nt)
        dx, dy = int((gf - nf).max()), int((nf - f).max())
        if 0 < dx < dy:
            k = (103 * dx) // (100 * (dy - dx)) + 2
            check(max(int(gf.max()), int(gt.max())) * (k + 1) < (1 << 61), "extrapolation overflow")
            f = gf + k * (gf - nf)
            t = gt + k * (gt - nt)
        conv = False
        for _ in range(140):
            nf, nt, starts = update(f, t)
            if bool((nf <= f).all()) and bool((nt <= t).all()):
                conv = True
                for _ in range(relax):
                    f, t = nf, nt
                    nf, nt, starts = update(f, t)
                    check(bool((nf <= f).all()) and bool((nt <= t).all()), "relaxed sweep not monotone")
                break
            f, t = nf, nt
        check(conv and bool((nf <= f).all()) and bool((nt <= t).all()), "row supersolution failed")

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


# ---------------------------------------------------------------------------
# 4. Unified multi-stencil gated collision-bridge class weights
# ---------------------------------------------------------------------------

POP16 = np.array([i.bit_count() for i in range(1 << 16)], dtype=np.int8)


def gated_key_scalar(max_lvl, w1, w2, lbits, gates):
    """Scalar reference of the gated observable key: (level << 28) | (min << 14) | max."""
    lvl = max_lvl
    for l in range(3, max_lvl + 1):
        if lvl >= l and gates[l] > 0:
            pm = (1 << lbits[l - 1]) - 1
            if (w1 & pm).bit_count() + (w2 & pm).bit_count() > gates[l]:
                lvl = l - 1
    m = (1 << lbits[lvl]) - 1
    a, b = w1 & m, w2 & m
    return (lvl << 28) | (min(a, b) << 14) | max(a, b)


def roll_up_scalar(entries, lbits, roll_sh):
    """Scalar reference of the lossless hierarchical parent roll-up (moves small class
    masses to their exact prefix-ancestor class; total mass is preserved exactly)."""
    tot = sum(entries.values())
    thresh = (tot >> roll_sh) if roll_sh > 0 else 0
    if thresh <= 0:
        return dict(entries)
    ML = len(lbits) - 1
    by_l = {l: {} for l in range(1, ML + 1)}
    for k, val in entries.items():
        by_l[k >> 28][k & 0x0FFFFFFF] = val
    for l in range(ML, 1, -1):
        pm = (1 << lbits[l - 1]) - 1
        for kk, val in list(by_l[l].items()):
            if val <= thresh:
                del by_l[l][kk]
                pa, pb = (kk >> 14) & pm, kk & pm
                pk = (min(pa, pb) << 14) | max(pa, pb)
                by_l[l - 1][pk] = by_l[l - 1].get(pk, 0) + val
    out = {}
    for l in range(1, ML + 1):
        for kk, val in by_l[l].items():
            out[(l << 28) | kk] = val
    return out


def eval_hcand_exact(v, D, ustar, mode, extra_k, split_pol, soffs, lbits, gates, roll_sh, lvl_cap=0):
    """Certify exact downward-rounded int64 class weights B_{v,u*,c} (scaled by 2^B_SHIFT)
    for witness type v, collision point u*, single deterministic mode, on a nested gated
    stencil (soffs, lbits, gates), followed by a lossless parent roll-up."""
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
    ML = len(lbits) - 1
    check(lbits[0] == 0 and all(lbits[i] < lbits[i + 1] for i in range(ML)) and lbits[ML] <= 14, "bad level bits")
    check(len(soffs) >= lbits[ML] and len(set(soffs)) == len(soffs) and (0, 0) not in soffs, "bad stencil")
    check(all(soffs[i] in ((1, 0), (-1, 0), (0, 1), (0, -1)) for i in range(lbits[1])), "level-1 stencil must be 4-neighbours")

    D_ext = D | {(0, 0), v}
    # Optional stencil depth cap: a candidate may also be observed through a prefix of the
    # stencil (its classes are then exact prefix-ancestor nodes of the full-depth classes).
    max_l = ML if lvl_cap == 0 else min(ML, lvl_cap)
    level = 0
    for l in range(1, max_l + 1):
        if all((ux + soffs[i][0], uy + soffs[i][1]) in D_ext for i in range(lbits[l - 1], lbits[l])):
            level = l
        else:
            break
    check(lvl_cap == 0 or level == lvl_cap, "stencil depth cap not attained")
    nw = lbits[level]
    for i in range(nw):
        check((ux + soffs[i][0], uy + soffs[i][1]) in D_ext, "stencil offset outside D_ext")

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
    W_pts = {(ux + soffs[i][0], uy + soffs[i][1]) for i in range(nw)}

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
    ke = min(extra_k, len(dgt_other), max(0, 16 - nw))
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
        pt = (ux + soffs[i][0], uy + soffs[i][1])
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
    empty = (np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.int64))

    if level == 0:
        tot_exact = sum(int(d1[m]) * int(d2[m]) for m in range(len(d1)))
        return level, F(tot_exact, 1 << (dsh1 + dsh2)), empty[0], empty[1]

    m1_max, m2_max = int(d1.max()), int(d2.max())
    if m1_max == 0 or m2_max == 0:
        return level, F(0), empty[0], empty[1]

    # Pre-shift to <= 50 bits so col_mat + collapse_side (<= 64 original obs masks) stay < 2^56.
    p1 = max(0, m1_max.bit_length() - 50)
    p2 = max(0, m2_max.bit_length() - 50)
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

    # One-sided early collapse is exact: for modes 2A/2B both fillings contain a 4-neighbour
    # of u* (u* differs from both endpoints and each filling is connected), so pop(w1) >= g
    # forces pop(w1) + pop(w2) > g; for modes v/0 we require pop(w1) >= g + 1.
    add_g = 0 if mode in ("2A", "2B") else 1

    def col_mat(d_2d, mp_arr):
        nz = np.flatnonzero(d_2d.any(axis=0))
        wk = mp_arr[nz].copy()
        done = np.zeros(len(wk), dtype=np.bool_)
        for l in range(3, level + 1):
            if gates[l] > 0:
                pm_prev = (1 << lbits[l - 1]) - 1
                hi = (~done) & (POP16[wk & pm_prev] >= (gates[l] + add_g))
                if np.any(hi):
                    wk[hi] &= pm_prev | dgt_wmask
                    done |= hi
        ord_w = np.argsort(wk)
        ws = wk[ord_w]
        chg = np.ones(len(ws), dtype=np.bool_)
        chg[1:] = ws[1:] != ws[:-1]
        i0 = np.flatnonzero(chg)
        return ws[i0], np.add.reduceat(d_2d[:, nz[ord_w]], i0, axis=1)

    w1, M1 = col_mat(d1_2d, map1)
    w2, M2 = col_mat(d2_2d, map2)
    if not len(w1) or not len(w2):
        return level, F(0), empty[0], empty[1]
    check(
        int(M1.min()) >= 0 and int(M2.min()) >= 0 and int(M1.max()) < (1 << 56) and int(M2.max()) < (1 << 56),
        "class matrix range/overflow",
    )

    # Exact level-by-level contraction: bits >= lbits[l] outside dgt_wmask sum freely,
    # while bits >= lbits[l] inside dgt_wmask (kd bits) stack for exact disjoint pairing.
    active_lvls = [level] + [l for l in range(level - 1, 1, -1) if gates[l + 1] > 0]
    by_l_k = {l: np.empty(0, dtype=np.uint32) for l in range(1, ML + 1)}
    by_l_v = {l: np.empty(0, dtype=np.int64) for l in range(1, ML + 1)}

    for l in active_lvls:
        pm = (1 << lbits[l]) - 1
        h_dgt = dgt_wmask & ~pm
        h_bits = [b for b in range(lbits[l], nw) if (h_dgt >> b) & 1]
        kd = len(h_bits)

        def collapse_side(w_arr, M_arr, is_side2):
            low = w_arr & pm
            if kd == 0:
                ol = np.argsort(low)
                ls = low[ol]
                cg = np.ones(len(ls), dtype=np.bool_)
                cg[1:] = ls[1:] != ls[:-1]
                ix = np.flatnonzero(cg)
                return ls[ix], np.add.reduceat(M_arr[:, ol], ix, axis=1)
            st = np.zeros(len(w_arr), dtype=np.int32)
            for bi, bp in enumerate(h_bits):
                st |= ((w_arr >> bp) & 1) << bi
            ul, inv_l = np.unique(low, return_inverse=True)
            bm = np.zeros((1 << kd, 1 << ke, len(ul)), dtype=np.int64)
            for s in range(1 << kd):
                sel = st == s
                if np.any(sel):
                    np.add.at(bm[s], (slice(None), inv_l[sel]), M_arr[:, sel])
            if is_side2:
                cp = np.zeros_like(bm)
                for s in range(1 << kd):
                    for t in range(1 << kd):
                        if (s & t) == 0:
                            cp[s] += bm[t]
                bm = cp
            return ul, bm.reshape((1 << (kd + ke)), len(ul))

        w1l, N1 = collapse_side(w1, M1, False)
        w2l, N2 = collapse_side(w2, M2, True)
        if not len(w1l) or not len(w2l):
            continue
        check(
            int(N1.min()) >= 0 and int(N2.min()) >= 0 and int(N1.max()) < (1 << 56) and int(N2.max()) < (1 << 56),
            "collapsed matrix range/overflow",
        )
        n1mx, n2mx = int(N1.max()), int(N2.max())
        if n1mx == 0 or n2mx == 0:
            continue
        nrows = N1.shape[0]
        lim_b = max(22, (61 - nrows.bit_length()) // 2)
        s1_b = max(0, n1mx.bit_length() - lim_b)
        s2_b = max(0, n2mx.bit_length() - lim_b)
        if s1_b:
            N1 = N1 >> s1_b
        if s2_b:
            N2 = N2 >> s2_b
        check(nrows * int(N1.max()) * int(N2.max()) < (1 << 62), "N1.T @ N2 overflow")
        rshift = (dsh1 - s1_b) + (dsh2 - s2_b) - B_SHIFT

        dgt_l = dgt_wmask & pm
        g1 = w1l & dgt_l
        g2 = w2l & dgt_l
        p_up1 = [None] * (l + 1)
        p_up2 = [None] * (l + 1)
        for r in range(3, l + 1):
            if gates[r] > 0:
                pmr = (1 << lbits[r - 1]) - 1
                p_up1[r] = POP16[w1l & pmr].astype(np.int16)
                p_up2[r] = POP16[w2l & pmr].astype(np.int16)
        if l < level:
            pl1 = POP16[w1l].astype(np.int16)
            pl2 = POP16[w2l].astype(np.int16)
            grp1 = (g1 << 5) | pl1.astype(np.int32)
        elif l >= 3 and gates[l] > 0:
            grp1 = (g1 << 5) | p_up1[l].astype(np.int32)
        else:
            grp1 = g1

        o1 = np.argsort(grp1)
        w1s = w1l[o1]
        N1s = np.ascontiguousarray(N1[:, o1])
        gs = grp1[o1]
        p_up1s = [arr[o1] if arr is not None else None for arr in p_up1]
        c1 = np.ones(len(gs), dtype=np.bool_)
        c1[1:] = gs[1:] != gs[:-1]
        st1 = np.flatnonzero(c1)
        ug = gs[st1]
        en1 = np.append(st1[1:], len(gs))

        ak, av = [], []
        for bi in range(len(ug)):
            s1i, e1i = int(st1[bi]), int(en1[bi])
            if l < level:
                g1v = int(ug[bi]) >> 5
                p1v = int(ug[bi]) & 31
                m2 = ((g2 & g1v) == 0) & (pl2 > (gates[l + 1] - p1v))
            elif l >= 3 and gates[l] > 0:
                g1v = int(ug[bi]) >> 5
                p1v = int(ug[bi]) & 31
                m2 = ((g2 & g1v) == 0) & (p_up2[l] <= (gates[l] - p1v))
            else:
                g1v = int(ug[bi])
                m2 = (g2 & g1v) == 0
            if not np.any(m2):
                continue
            w1b = w1s[s1i:e1i]
            w2b = w2l[m2]
            Pb = N1s[:, s1i:e1i].T @ N2[:, m2]
            ok = Pb > 0
            r_end = l if l < level else l - 1
            for r in range(3, r_end + 1):
                if gates[r] > 0:
                    ok &= (p_up1s[r][s1i:e1i, None] + p_up2[r][None, m2]) <= gates[r]
            ii1, ii2 = np.nonzero(ok)
            if not len(ii1):
                continue
            a = w1b[ii1].astype(np.uint32)
            b = w2b[ii2].astype(np.uint32)
            ak.append((np.minimum(a, b) << np.uint32(14)) | np.maximum(a, b))
            av.append(Pb[ii1, ii2])
        if not ak:
            continue
        keys = np.concatenate(ak) if len(ak) > 1 else ak[0]
        vs = np.concatenate(av) if len(av) > 1 else av[0]
        ord_k = np.argsort(keys, kind="quicksort")
        ks = keys[ord_k]
        vs_s = vs[ord_k]
        chg = np.ones(len(ks), dtype=np.bool_)
        chg[1:] = ks[1:] != ks[:-1]
        ix = np.flatnonzero(chg)
        uk_l = ks[ix]
        mc = int(np.diff(np.append(ix, len(ks))).max())
        check(mc <= 2, f"unexpected unordered key multiplicity {mc} at level {l}")
        if rshift >= 0:
            psh = min(rshift, max(0, (mc * int(vs_s.max())).bit_length() - 61))
            check(mc * (int(vs_s.max()) >> psh) < (1 << 62), "class accumulation overflow")
            acc = np.add.reduceat(vs_s >> psh if psh else vs_s, ix)
            check(int(acc.min()) >= 0, "acc overflow")
            ov_l = acc >> (rshift - psh) if (rshift - psh) else acc
        else:
            acc = np.add.reduceat(vs_s, ix)
            check(int(acc.min()) >= 0 and int(acc.max()) < (1 << (62 + rshift)), "left shift overflow")
            ov_l = acc << (-rshift)
        nz0 = ov_l > 0
        by_l_k[l] = uk_l[nz0]
        by_l_v[l] = ov_l[nz0]

    tot_i = sum(int(by_l_v[l].sum()) for l in range(1, ML + 1))
    if tot_i == 0:
        return level, F(0), empty[0], empty[1]

    # Lossless hierarchical parent roll-up from level ML down to 2
    thresh = (tot_i >> roll_sh) if roll_sh > 0 else 0
    if thresh > 0:
        for l in range(ML, 1, -1):
            kl = by_l_k[l]
            vl = by_l_v[l]
            if not len(kl):
                continue
            keep = vl > thresh
            roll = ~keep
            if np.any(roll):
                rk_sub = kl[roll]
                rv_sub = vl[roll]
                by_l_k[l] = kl[keep]
                by_l_v[l] = vl[keep]
                pm = np.uint32((1 << lbits[l - 1]) - 1)
                pa = (rk_sub >> np.uint32(14)) & pm
                pb = rk_sub & pm
                pk = (np.minimum(pa, pb) << np.uint32(14)) | np.maximum(pa, pb)
                ck = np.concatenate([by_l_k[l - 1], pk]) if len(by_l_k[l - 1]) else pk
                cv = np.concatenate([by_l_v[l - 1], rv_sub]) if len(by_l_v[l - 1]) else rv_sub
                op = np.argsort(ck)
                cks = ck[op]
                cvs = cv[op]
                cp = np.ones(len(cks), dtype=np.bool_)
                cp[1:] = cks[1:] != cks[:-1]
                ip = np.flatnonzero(cp)
                acc_p = np.add.reduceat(cvs, ip)
                check(int(acc_p.min()) > 0, "roll-up overflow or nonpositive mass")
                by_l_k[l - 1] = cks[ip]
                by_l_v[l - 1] = acc_p
    fk, fv_l = [], []
    for l in range(1, ML + 1):
        if len(by_l_k[l]):
            fk.append((np.uint32(l) << np.uint32(28)) | by_l_k[l])
            fv_l.append(by_l_v[l])
    if not fk:
        return level, F(0), empty[0], empty[1]
    uk = np.concatenate(fk)
    ov = np.concatenate(fv_l)
    check(int(ov.sum()) == tot_i and int(ov.min()) > 0, "roll-up mass conservation failed")
    return level, F(tot_i, 1 << B_SHIFT), uk, ov


# ---------------------------------------------------------------------------
# 5. Disjoint 3-tree forest of exact zero-float integer Tree-Antichain certificates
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


def build_tree(n_types, subset, lbits, cands, types, regions, soffs, gates, roll_sh, name):
    ML = len(lbits) - 1
    seen = set()
    lk = [[] for _ in range(ML + 1)]
    lt = [[] for _ in range(ML + 1)]
    lv = [[] for _ in range(ML + 1)]
    sub_set = set(subset)
    raw_ent = 0

    def compact(l):
        if len(lk[l]) <= 1:
            return
        ck = np.concatenate(lk[l])
        ct = np.concatenate(lt[l])
        cv = np.concatenate(lv[l])
        nt_key = (ck.astype(np.int64) << np.int64(7)) | ct.astype(np.int64)
        oi = np.argsort(nt_key, kind="quicksort")
        nt_s = nt_key[oi]
        cv_s = cv[oi]
        chg = np.ones(len(nt_s), dtype=np.bool_)
        chg[1:] = nt_s[1:] != nt_s[:-1]
        ug = np.flatnonzero(chg)
        nt_u = nt_s[ug]
        lk[l] = [(nt_u >> np.int64(7)).astype(np.uint32)]
        lt[l] = [(nt_u & np.int64(127)).astype(np.int8)]
        lv[l] = [np.maximum.reduceat(cv_s, ug)]

    for ci, (ti, ustar, mode, ek, pol, lc) in enumerate(cands):
        check(ti in sub_set, f"tree {name}: candidate type {ti} outside its type subset")
        check((ti, ustar, mode, lc) not in seen, f"tree {name}: duplicate candidate {(ti, ustar, mode, lc)}")
        seen.add((ti, ustar, mode, lc))
        v = types[ti]
        lvl, tot_B, uk, ov = eval_hcand_exact(v, regions[v], ustar, mode, ek, pol, soffs, lbits, gates, roll_sh, lc)
        check(lvl >= 1 and len(uk) > 0, f"tree {name}: candidate {ci} carries no observable classes")
        check(F(int(ov.sum()), 1 << B_SHIFT) == tot_B, "candidate mass mismatch")
        lvls = (uk >> np.uint32(28)).astype(np.int32)
        check(int(lvls.min()) >= 1 and int(lvls.max()) <= lvl, "class level outside [1, level]")
        for l in range(1, ML + 1):
            sel = lvls == l
            if np.any(sel):
                cnt = int(sel.sum())
                raw_ent += cnt
                lk[l].append(uk[sel] & np.uint32(0x0FFFFFFF))
                lt[l].append(np.full(cnt, ti, dtype=np.int8))
                lv[l].append(ov[sel])
        if (ci + 1) % 64 == 0:
            for l in range(1, ML + 1):
                compact(l)
        if (ci + 1) % 50 == 0 or ci + 1 == len(cands):
            log("eval", name, ci + 1, "/", len(cands))

    for l in range(1, ML + 1):
        compact(l)
    rk = [lk[l][0] if lk[l] else np.empty(0, np.uint32) for l in range(ML + 1)]
    rt = [lt[l][0] if lt[l] else np.empty(0, np.int8) for l in range(ML + 1)]
    rv = [lv[l][0] if lv[l] else np.empty(0, np.int64) for l in range(ML + 1)]
    del lk, lt, lv

    nk = [None] * (ML + 1)
    epk = [np.empty(0, np.uint32) for _ in range(ML + 1)]
    for l in range(ML, 0, -1):
        comb = np.concatenate([rk[l], epk[l]]) if len(epk[l]) else rk[l]
        nk[l] = np.unique(comb)
        if l > 1 and len(nk[l]):
            pm = np.uint32((1 << lbits[l - 1]) - 1)
            pa = (nk[l] >> np.uint32(14)) & pm
            pb = nk[l] & pm
            epk[l - 1] = (np.minimum(pa, pb) << np.uint32(14)) | np.maximum(pa, pb)

    nn = [0] + [len(nk[l]) for l in range(1, ML + 1)]
    pof_f = [None] * (ML + 1)
    c_st = [None] * (ML + 1)
    c_par = [None] * (ML + 1)
    et_f = [None] * (ML + 1)
    ev_f = [None] * (ML + 1)
    sst_f = [None] * (ML + 1)
    snd_f = [None] * (ML + 1)
    loc_f = [None] * (ML + 1)
    dedup_ent = 0

    # Top-down parent-sorted node ordering so children of each parent are contiguous
    inv_perm_prev = np.arange(nn[1], dtype=np.int32)
    for l in range(1, ML + 1):
        if l == 1:
            inv_perm = inv_perm_prev
        else:
            if len(nk[l]):
                ppos = np.searchsorted(nk[l - 1], epk[l - 1])
                check(bool(np.all(nk[l - 1][ppos] == epk[l - 1])), f"parent key lookup mismatch l={l}")
                par_mapped = inv_perm_prev[ppos.astype(np.int32)]
                n_ord = np.argsort(par_mapped, kind="stable")
                pof_new = par_mapped[n_ord].astype(np.int32)
                inv_perm = np.empty(nn[l], dtype=np.int32)
                inv_perm[n_ord] = np.arange(nn[l], dtype=np.int32)
                cp = np.ones(len(pof_new), dtype=np.bool_)
                cp[1:] = pof_new[1:] != pof_new[:-1]
                c_st[l] = np.flatnonzero(cp).astype(np.int32)
                c_par[l] = pof_new[c_st[l]]
                pof_f[l] = pof_new
            else:
                inv_perm = np.empty(0, dtype=np.int32)
                pof_f[l] = np.empty(0, dtype=np.int32)
                c_st[l] = np.empty(0, dtype=np.int32)
                c_par[l] = np.empty(0, dtype=np.int32)
            epk[l - 1] = None
        if len(rk[l]):
            pos = np.searchsorted(nk[l], rk[l])
            check(bool(np.all(nk[l][pos] == rk[l])), f"node key lookup mismatch l={l}")
            new_en = inv_perm[pos.astype(np.int32)]
            eo = np.argsort((new_en.astype(np.int64) << np.int64(7)) | rt[l].astype(np.int64))
            en_u = new_en[eo].astype(np.int32)
            et_u = rt[l][eo].astype(np.int8)
            ev_u = rv[l][eo]
            chg = np.ones(len(en_u), dtype=np.bool_)
            chg[1:] = en_u[1:] != en_u[:-1]
            ss = np.flatnonzero(chg).astype(np.int32)
            cnt = np.diff(np.append(ss, len(en_u)))
            check(int(cnt.max()) <= 127, f"too many types per node at level {l}")
            loc = (np.arange(len(en_u), dtype=np.int32) - np.repeat(ss, cnt)).astype(np.int8)
            et_f[l], ev_f[l], sst_f[l], snd_f[l], loc_f[l] = et_u, ev_u, ss, en_u[ss], loc
            dedup_ent += len(ev_u)
        else:
            et_f[l] = np.empty(0, np.int8)
            ev_f[l] = np.empty(0, np.int64)
            sst_f[l] = np.empty(0, np.int32)
            snd_f[l] = np.empty(0, np.int32)
            loc_f[l] = np.empty(0, np.int8)
        rk[l] = rt[l] = rv[l] = None
        if l > 1:
            nk[l - 1] = None
        inv_perm_prev = inv_perm
    del nk, epk, rk, rt, rv

    max_eval_t = [0] * n_types
    sum_eval_t = [0] * n_types
    for l in range(1, ML + 1):
        if not len(ev_f[l]):
            continue
        check(int(ev_f[l].min()) > 0, "nonpositive tree entry")
        for t in subset:
            sel = et_f[l] == t
            if np.any(sel):
                max_eval_t[t] = max(max_eval_t[t], int(ev_f[l][sel].max()))
                sum_eval_t[t] += int(ev_f[l][sel].sum())
    for t in subset:
        check(0 < sum_eval_t[t] < (1 << 62), f"tree {name}: type {types[t]} invalid tree mass")
    log("tree_built", name, "nn", nn[1:], "raw_ent", raw_ent, "ent", dedup_ent)
    return ML, nn, pof_f, c_st, c_par, et_f, ev_f, sst_f, snd_f, loc_f, max_eval_t, sum_eval_t


def tree_lp(n_types, subset, tree, h_cost, t_avg, beta_def, name):
    """Average t_avg exact-integer best-response antichains (each with leaf sum <= 1).
    Returns the exact certified M_r = 1 / min_t (beta_t / h_t) for this type subset."""
    ML, nn, pof_f, c_st, c_par, et_f, ev_f, sst_f, snd_f, loc_f, max_eval_t, sum_eval_t = tree
    X_SUM = 1 << 36
    s_init = sum(INIT_X[t] for t in subset)
    check(all(INIT_X[t] > 0 for t in subset), "nonpositive INIT_X")
    x_int = [0] * n_types
    for t in subset:
        x_int[t] = max(h_cost[t], (INIT_X[t] * X_SUM) // s_init)
    sum_gain = [0] * n_types
    W_tot = 0
    wt_arr = np.zeros(n_types, dtype=np.int64)
    git = np.zeros(n_types, dtype=np.int64)
    sc_bufs = [None] + [np.empty(len(ev_f[l]), dtype=np.int64) for l in range(1, ML + 1)]
    bsc_bufs = [None] + [np.empty(nn[l], dtype=np.int64) for l in range(1, ML + 1)]
    we_bufs = [None] + [np.empty(nn[l], dtype=np.int32) for l in range(1, ML + 1)]
    ch_bufs = [None] + [np.empty(nn[l], dtype=np.int64) for l in range(1, ML)]
    for it in range(1, t_avg + 1):
        if it > 5:
            gn_a = [0] * n_types
            for t in subset:
                gn_a[t] = (sum_gain[t] * 10**6) // (W_tot * h_cost[t])
            gmin = min(gn_a[t] for t in subset)
            gref = gmin if gmin > 0 else max(1, sum(gn_a[t] for t in subset) // len(subset))
            xe = [0] * n_types
            se = 0
            for t in subset:
                if gmin == 0 and gn_a[t] > 0:
                    zsc = 60000
                else:
                    zsc = min(60000, beta_def * (((gn_a[t] - gmin) * 10000) // gref))
                num, den = neg_exp_int(zsc, 10000)
                xe[t] = max(1, (x_int[t] * num) // den)
                se += xe[t]
            for t in subset:
                wt_arr[t] = max(1, ((xe[t] * X_SUM) // se) // h_cost[t])
        else:
            sx = sum(x_int[t] for t in subset)
            for t in subset:
                wt_arr[t] = max(1, ((x_int[t] * X_SUM) // sx) // h_cost[t])
        # Exact overflow guard for ((wt_arr << 7) * ev + loc) < 2^62 and total sum < 2^61
        while (
            max(int(wt_arr[t]) * max_eval_t[t] for t in subset) >= (1 << 55)
            or sum(int(wt_arr[t]) * sum_eval_t[t] for t in subset) >= (1 << 61)
        ):
            wt_arr = np.maximum(np.int64(1), wt_arr >> np.int64(1))
        wt_sh = wt_arr << np.int64(7)
        bsub = [None] * (ML + 1)
        uh_l = [None] * (ML + 1)
        for l in range(ML, 0, -1):
            bsc = bsc_bufs[l]
            bsc.fill(0)
            we = we_bufs[l]
            we.fill(-1)
            if len(ev_f[l]):
                sc = sc_bufs[l]
                np.take(wt_sh, et_f[l], out=sc)
                sc *= ev_f[l]
                sc += loc_f[l]
                mx = np.maximum.reduceat(sc, sst_f[l])
                bsc[snd_f[l]] = mx >> np.int64(7)
                we[snd_f[l]] = sst_f[l] + (mx & np.int64(127)).astype(np.int32)
            if l < ML:
                ch = ch_bufs[l]
                ch.fill(0)
                if len(c_st[l + 1]):
                    ch[c_par[l + 1]] = np.add.reduceat(bsub[l + 1], c_st[l + 1])
                uh = (we >= 0) & (bsc >= ch)
                bsub[l] = np.where(uh, bsc, ch)
            else:
                uh = we >= 0
                bsub[l] = bsc
            uh_l[l] = uh
        # Top-down disjoint antichain extraction
        git.fill(0)
        act = np.ones(nn[1], dtype=np.bool_)
        take = [None] * (ML + 1)
        for l in range(1, ML + 1):
            tk = act & uh_l[l]
            take[l] = tk
            if np.any(tk):
                ce = we_bufs[l][tk]
                np.add.at(git, et_f[l][ce], ev_f[l][ce])
            if l < ML:
                act = (act & ~uh_l[l])[pof_f[l + 1]]
        # Direct exact verification of the antichain (leaf-sum <= 1) invariant
        if it == 1 or it == t_avg or it % CHECK_EVERY == 0:
            cnt = take[1].astype(np.int32)
            check(int(cnt.max()) <= 1, f"antichain violation tree {name} level 1")
            for l in range(2, ML + 1):
                cnt = cnt[pof_f[l]] + take[l].astype(np.int32)
                check(int(cnt.max()) <= 1, f"antichain violation tree {name} level {l}")
        W_tot += 1
        for t in subset:
            sum_gain[t] += int(git[t])
        if it % 100 == 0:
            log("tree_lp", name, it, "/", t_avg)
    lam = None
    worst = -1
    for t in subset:
        g = F(sum_gain[t], W_tot * (1 << B_SHIFT) * h_cost[t])
        if lam is None or g < lam:
            lam, worst = g, t
    check(lam is not None and lam > 0, f"zero primal lambda in tree {name}")
    return F(1, 1) / lam, worst


def certify_lower_bound():
    check(F(1 << W_SHIFT, W1) >= L, "W1 cell-weight cap violates 2^W_SHIFT/W1 >= L")
    check(F((W1 * W1) >> W_SHIFT, 1 << W_SHIFT) <= F(W1, 1 << W_SHIFT) ** 2, "W2 downward rounding violated")
    check(1 < R < C < L < U, "ordering 1 < R < C < L < U failed")

    # 5a. Certify m=0-corrected segment bound at R = 98/25
    Me, Ml = certify_seg_bound(14, 27, R, relax=SEG_RELAX)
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
    for tr in TREES:
        check(len(tr[0]) > 0, "empty tree")
    all_t = [t for tr in TREES for t in tr[0]]
    check(sorted(all_t) == list(range(n_types)), "trees must partition the 95 lens types")

    M_max = max(K_LAST) + 5
    E_shift = 55
    D_all, term_int = build_term_table(p_R, q_R, M_max, E_shift)
    term_int_z0 = term_int[1:]
    ztail_num = [0] * (M_max + 1)
    for ml in range(1, M_max + 1):
        ztail_num[ml], _ = exact_filtered_tail_scaled(ml, 0, [], -999, -999, term_int_z0, E_shift)

    scale0 = 10**25
    powers = [scale0]
    for _ in range(N_POWERS):
        powers.append(powers[-1] * A0.numerator // A0.denominator)

    P_SUM = sum(P_WEIGHT)
    check(all(pw > 0 for pw in P_WEIGHT), "nonpositive P_WEIGHT")
    h_cost = [0] * n_types
    cost_sum_check = F(0)
    for ti, v in enumerate(types):
        holes = {u[0] + 27 * u[1] for u in regions[v]}
        fv = v[0] + 27 * v[1]
        wv = price_window_exact(
            offsets_by_d[v], holes, 0, fv, K_LAST[ti], B_out, E_gap, z0, opz, ztail_num, D_all, term_int_z0, E_shift
        )
        check(wv > 0, f"zero window weight for {v}")
        need = wv * F(P_SUM, P_WEIGHT[ti])
        hi = bisect_left(powers, ceilrat(scale0 * need))
        check(hi < len(powers) and F(powers[hi], scale0) >= need, "power table too short")
        h_cost[ti] = hi
        cost_sum_check += wv * F(scale0, powers[hi])
    check(cost_sum_check <= F(1), "window Kraft sum > 1")
    log("windows", "L_win", L_win, "h_min", min(h_cost), "h_max", max(h_cost))

    # 5c-5d. Per-tree candidate evaluation, exact tree build, and integer antichain averaging
    M_tot = F(0)
    for name, (subset, soffs, lbits, gates, roll_sh, cands, t_avg, beta_def) in zip("ABC", TREES):
        check(len(gates) == len(lbits) and gates[0] == gates[1] == gates[2] == 0, "bad gates")
        tree = build_tree(n_types, subset, lbits, cands, types, regions, soffs, gates, roll_sh, name)
        M_r, worst = tree_lp(n_types, subset, tree, h_cost, t_avg, beta_def, name)
        del tree
        log("tree_certified", name, "M_ceil", ceilrat(M_r), "worst_t", types[worst])
        M_tot += M_r

    # 5e. Exact rational assembly and final divergence inequalities
    max_h = max(h_cost)
    rate = max(ceilrat(F(h_cost[t], K_LAST[t])) for t in range(n_types))
    D_bud = L_win * rate + max_h
    check(D_bud < M_tot, "conflict budget >= M_tot")
    N = ceilrat(M_tot * M_tot / (M_tot - D_bud)) + max_h + 1
    check(F(1, N - max_h) < (M_tot - D_bud) / (M_tot * M_tot), "independent-set margin failed")
    check((R**G_DEN) * (A0**G_NUM) < (C**G_DEN), "low-cost tail exponential check failed")
    check((L / C) ** G_DEN < (1 + F(1, N)) ** G_NUM, "final lower-bound inequality failed")
    check(L > F("4.002532449615"), "L must strictly beat PR #1331 (4.002532449615)")
    log("CERTIFIED", "M_ceil", ceilrat(M_tot), "rate", rate, "D_bud", D_bud, "N", N, "L", L_TEXT)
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

    # (2) Exhaustive brute-force check of eval_hcand_exact: all 4 modes, all 3 tree stencils,
    #     gated keys (with low test gates), and the lossless roll-up (rolled == scalar roll-up)
    D11 = {(x, y) for x in range(1, 4) for y in (-1, 0, 1)} | {(0, 1), (0, -1)}
    D_sm = {(x, y) for x in range(0, 4) for y in (-1, 0, 1)} - {(0, 0), (3, 0)}
    cases = (
        (D11, (4, 0), (2, 0), "2A", STENCIL_C, LVL_BITS_C, (0, 0, 0, 4, 4, 3)),
        (D11, (4, 0), (2, 0), "2B", STENCIL_C, LVL_BITS_C, (0, 0, 0, 5, 3, 3)),
        (D11, (4, 0), (2, 0), "2A", STENCIL_C, LVL_BITS_C, GATES_C),
        (D_sm, (3, 0), (1, 0), "2A", STENCIL_B, LVL_BITS_B, GATES_B),
        (D_sm, (3, 0), (2, 0), "2B", STENCIL_A, LVL_BITS_A, GATES_A),
        (D_sm, (3, 0), (3, 0), "v", STENCIL_A, LVL_BITS_A, GATES_A),
        (D_sm, (3, 0), (0, 0), "0", STENCIL_B, LVL_BITS_B, GATES_B),
    )
    conn_cache = {}
    for D5, v_t, u_t, mode_t, so_t, lb_t, gt_t in cases:
        fu = u_t[0] + 27 * u_t[1]
        fv = v_t[0] + 27 * v_t[1]
        D_gt = {p for p in D5 if p[0] + 27 * p[1] > fu}
        ex1 = {v_t} if (mode_t == "v" or (mode_t == "2B" and fv < fu)) else set()
        ex2 = {(0, 0)} if (mode_t == "0" or (mode_t == "2A" and 0 < fu)) else set()
        k1 = (frozenset({(0, 0), u_t}), frozenset((D5 | ex1) - {(0, 0), u_t}))
        k2 = (frozenset({v_t, u_t}), frozenset((D5 | ex2) - {v_t, u_t}))
        for kk in (k1, k2):
            if kk not in conn_cache:
                conn_cache[kk] = all_conn(set(kk[0]), set(kk[1]))
        f1s, g2s = conn_cache[k1], conn_cache[k2]
        lvl, tot_B, uk, ov = eval_hcand_exact(v_t, D5, u_t, mode_t, 6, 0, so_t, lb_t, gt_t, 0)
        nw = lb_t[lvl]
        ex_by_key = {}
        ex_tot = F(0)
        m1s = [sum(1 << i for i in range(nw) if (u_t[0] + so_t[i][0], u_t[1] + so_t[i][1]) in f1) for f1 in f1s]
        m2s = [sum(1 << i for i in range(nw) if (u_t[0] + so_t[i][0], u_t[1] + so_t[i][1]) in g2) for g2 in g2s]
        wl1 = [w_ex ** (len(f1) - 1) for f1 in f1s]
        wl2 = [w_ex ** (len(g2) - 1) for g2 in g2s]
        dg1 = [f1 & D_gt for f1 in f1s]
        dg2 = [g2 & D_gt for g2 in g2s]
        for i1 in range(len(f1s)):
            for i2 in range(len(g2s)):
                if dg1[i1] & dg2[i2]:
                    continue
                wt = wl1[i1] * wl2[i2]
                ex_tot += wt
                if lvl > 0:
                    k = gated_key_scalar(lvl, m1s[i1], m2s[i2], lb_t, gt_t)
                    ex_by_key[k] = ex_by_key.get(k, F(0)) + wt
        check(F(0) < tot_B <= ex_tot and ex_tot - tot_B < F(1, 10**5), f"eval_hcand tot mismatch {mode_t}")
        if lvl > 0:
            got_map = {int(k): int(val) for k, val in zip(uk, ov)}
            for k, gv in got_map.items():
                gq = F(gv, 1 << B_SHIFT)
                check(k in ex_by_key and gq <= ex_by_key[k] and ex_by_key[k] - gq < F(1, 10**6), f"key {k} mismatch")
            if lvl >= 2:
                lvl_r, tot_r, uk_r, ov_r = eval_hcand_exact(v_t, D5, u_t, mode_t, 6, 0, so_t, lb_t, gt_t, 3)
                rolled = {int(k): int(val) for k, val in zip(uk_r, ov_r)}
                check(lvl_r == lvl and tot_r == tot_B, "roll-up changed level or total mass")
                check(rolled == roll_up_scalar(got_map, lb_t, 3), "roll-up mismatch vs scalar reference")
                for k in rolled:
                    lk_ = k >> 28
                    check(lk_ >= 1 and any(
                        (k2 >> 28) >= lk_
                        and ((lk_ << 28) | (min((k2 >> 14) & ((1 << lb_t[lk_]) - 1), k2 & ((1 << lb_t[lk_]) - 1)) << 14)
                             | max((k2 >> 14) & ((1 << lb_t[lk_]) - 1), k2 & ((1 << lb_t[lk_]) - 1))) == k
                        for k2 in got_map
                    ), "rolled class is not an exact ancestor of an unrolled class")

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
    Me_s, Ml_s = certify_seg_bound(h_s, W_s, R_s, relax=SEG_RELAX)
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
        for l in range(1, len(LVL_BITS_C)):
            if all((uw[0] + STENCIL_C[i][0], uw[1] + STENCIL_C[i][1]) in D_ext for i in range(LVL_BITS_C[l - 1], LVL_BITS_C[l])):
                lvl = l
            else:
                break
        w_it["max_lvl"] = lvl
        if lvl > 0:
            nw = LVL_BITS_C[lvl]
            m1 = sum(1 << i for i in range(nw) if (uw[0] + STENCIL_C[i][0], uw[1] + STENCIL_C[i][1]) in w_it["F1"])
            m2 = sum(1 << i for i in range(nw) if (uw[0] + STENCIL_C[i][0], uw[1] + STENCIL_C[i][1]) in w_it["G2"])
            w_it["pred_key"] = gated_key_scalar(lvl, m1, m2, LVL_BITS_C, GATES_C)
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
        obs_m1 = sum(1 << i for i, (dx, dy) in enumerate(STENCIL_C) if (c1[0] + dx, c1[1] + dy) in rem)
        obs_m2 = sum(1 << i for i, (dx, dy) in enumerate(STENCIL_C) if (c2[0] + dx, c2[1] + dy) in rem)
        if w_it["max_lvl"] > 0:
            obs_key = gated_key_scalar(w_it["max_lvl"], obs_m1, obs_m2, LVL_BITS_C, GATES_C)
            check(obs_key == w_it["pred_key"], "W=27 observable class mismatch")
            leaf_key = gated_key_scalar(len(LVL_BITS_C) - 1, obs_m1, obs_m2, LVL_BITS_C, GATES_C)
            obs_l = obs_key >> 28
            leaf_l = leaf_key >> 28
            check(obs_l <= leaf_l, "obs level > leaf level")
            lm = (1 << LVL_BITS_C[obs_l]) - 1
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

    log("self_checks passed (6/6 exact checks: MITM brute, 3-stencil 4-mode gated + roll-up brute, tree antichain, window price brute, W=5 m=0 seg brute, W=27 W14 obs decode)")


def main():
    self_checks()
    lo, hi = certify_lower_bound()
    out = {"interval": [L_TEXT, "4.5238"]}
    check(F(out["interval"][0]) == lo and F(out["interval"][1]) == hi, "output endpoint mismatch")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
