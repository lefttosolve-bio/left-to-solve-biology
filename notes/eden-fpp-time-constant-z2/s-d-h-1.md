# A 14-row extension and a separate check of the 13-row bound

The [submitted computation](../../evidence/eden-fpp-time-constant-z2/s-d-h-1/README.md) concerns the axial time constant for independent mean-one exponential edge weights on the square lattice. Its upper endpoint is **0.434809561**. The larger calculation below gives **0.433682912** locally and exceeds the project's memory limit. Only the 13-row result is asserted in `claim.json`. Both improve the proposed upper bound in [PR 559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559) and the conditional refinement in [PR 540](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/540).

## Extra retained sites and selective internal moves

Both policies use the phases, lags, three auxiliary positions and six-unit fragmentation budget described in the accompanying proof. These tests control a row whose minimum is exactly the phase cutoff and arrivals at that lag on empty rows. Empty rows count as having infinite minimum.

* In G the larger policy requires both neighbors to have minimum at least three and one at least four.
* In O both policies keep a minimum of three when both neighbors have minimum at least two and one at least three. They also keep it if, in either orientation, the left neighbor has minimum one and the two rows on the right have minima at least three. With 14 rows, we also allow the pattern $0,1,3,h$ in either direction with $h\ge3$, retaining the site of lag three.
* In T both policies require both neighboring minima to be at least two and one at least three.
* In M the larger policy accepts one neighboring minimum at least two or both at least one.

Let $C_e$ denote the price at the destination of arrow $e$, using $V$ on advances and $W$ otherwise. An internal move can discard useful information, so we retain it only if $C_e\le W(s)$. We keep every advance. This decision uses the current state alone. With $S=10^9$, the verifier checks

$$
\sum_{e\text{ advance}} (W(s)-C_e) + \sum_{e\text{ internal}} \max\{W(s)-C_e,0\}\ \ge S.
$$

Each physical arrow is counted once. If $D$ arrows survive, the inequality says $D W(s)\ge S+\sum_{\text{retained }e}C_e$. There is at least one advance, the holding time has mean $1/D$, and the surviving arrows are equally likely. Internal moves go to an earlier batch or add a bit within the word. The finite-rank induction, telescoping and reflected restart argument in the accompanying proof apply without further changes. The smaller computation uses the signed sum over all its arrows.

## What the checker verifies

The second implementation reads the proposed occupancy masks, auxiliary labels, destination indices, frames, grouped targets and prices. It ignores the optimizer's rate and bit-transfer tables. It tests distinct targets, reconstructs the subset of physically supplied labels after each arrival and maps every label in the destination through a single frame. It counts occupied neighbors again for all eight masks and checks the price inequalities directly. There are at most 96 grouped ordinary targets plus three fills per word, at most four sources each, and prices within $2S$ in absolute value. A sum of 396 differences of magnitude at most $4S$ is within signed 64-bit range.

| Check | 13 rows | 14 rows |
|---|---:|---:|
| Ordinary words | 15,003,029 | 66,467,923 |
| Conditional states | 120,024,232 | 531,743,384 |
| Conditional starts | 37,447,768 | 177,636,176 |
| Grouped target slots | 277,126,064 | 1,316,266,583 |
| Minimum local slack | 0 | 0 |
| Maximum $W-V$ on starts | 434,809,561 | 433,682,912 |

The larger seed has $V=977603686$ and $W=1411286597$. Its difference is one less than the maximum. Rebuilding the larger graph and both price arrays from scratch gave matching hashes for all five generated files. For the smaller run the checker rejected a one-unit reduction in the claimed maximum, duplicate advances, a rotation to an unsupported leader, a missing leader and an underpriced internal word. These are author-side tests.

## Reproduction outside the project sandbox

Save the source blocks below under their indicated filenames in a fresh directory. On little-endian Linux with GCC 15.2, OpenMP, Python 3.12 and NumPy 2.2.6, run `bash replay.sh 13` or `bash replay.sh 14`. Keep assertions enabled. The larger run used six workers. Allow about 24 GiB free memory and 22 GiB free temporary space on a filesystem that allows execution. The script creates and removes its own temporary directory. The expected SHA-256 digests for 14 rows follow.

```text
e48189c03d8c3e2e5e09f858fe90d6014a671200f00b67aa33b6ef00210c19e9  graph.bin
c840addf624452b547d84f0b0e68f9081ec839a5756f4495621b1b13a96f1c07  labels.bin
fc781900bfa5ad8246595cebf669fc8f30a84db6f3a018b84beb9fdd27b6a9d0  frames.bin
226f12f4ab81f0b3458e70453761843eccf8c2eee0273243d9397e0fbe00a5a2  reject.prices
eef62a14bc54043628d5284ca5f45660b24939fb8b9858c75373459824b00540  reject.witness
```

For the abstract argument, `bash check-lean.sh /path/to/biology-checkout` uses Lean 4.33.1 and the pinned Mathlib with the cache available. The checked lemmas cover the selective-arrow identity, finite-horizon telescope, reflected walk estimate, passage to the bound under a finite-block comparison and exact comparison of the proposed endpoints. The first-step equation and the finite-block coupling are hypotheses. The probabilistic argument is in the accompanying proof, and C++ checks the large arrays. This is a certified-computation submission. The Lean file is supplementary.

These calculations build on Anton Standrik's [13-row program](https://github.com/astandrik/left-to-solve-biology/tree/c2543bc19aeba5104256a92929b5cdf5a74b3951/evidence/eden-fpp-time-constant-z2/astandrik-9) and its credited predecessors. The original comments and the development headers are retained in the tested sources for byte-for-byte reproduction. The Apache-2.0 license is included in the evidence README.

## graph.py

```python
# SPDX-License-Identifier: Apache-2.0
"""Private mathematical experiment. Modified from Anton Standrik's
Left to Solve biology PR 559 at c2543bc19aeba5104256a92929b5cdf5a74b3951.
The original program's credits follow. Changes in this version include
a two-row lookahead for retaining boundary sites in phase O.
The large calculation also uses 14 residues, different retention rules for the
other phases, 26-bit addresses, fork workers and geometric witness export.
"""
"""Selective retention and conditional recovery by @astandrik.
Relative to the 12-row program in #5462, use more residues, a coarser
last lag, a two-pass sparse index and independent lag filters in each
phase. Check all lifts before consulting auxiliary sites.
Earlier credits follow.
Short upper replay by @astandrik, three optional positions. The larger range and fragmentation
criterion follow @mrcoven94 (PR 419). I use a three-site lift, eight
prices, 2322 transition types and two packed arrays.
Code and earlier contributions from the two-site comparison follow.
Exponential first passage percolation with additional flanks in phases T and M.

Adapted by @astandrik (Codex, gpt-6) from @lucasfreund2-cmd's candidate
#4081 (PR #375 at a99dd535bfbe4c82734be6b5ae631cdb0161b88c).
Changes: infer guaranteed lag 2 next to an unbacked leader, keep and
refill the optional site next to a backed leader, and rank and pack the T
configurations by triples. Phase M also keeps the site on exposed
lag-one rows, with a special orientation only for tagged words.
The earlier G records are preserved.
Conditional costs, sparse ranks and the tagged lookup are adapted from
@aaroncaoyiran258, Left to Solve desk #4748, 2c8ad4522b14b58f39098dc1049a41a8d52e6a18.
New in this program: retain two optional sites jointly, also allowing a
fill from one into the other, compress 4-input transfer functions and
rates into 210 shapes, and use periodic extrapolation before certification.
Discard impossible pairs of ordinary rows in G, O and T. Check that the
remaining states are closed for every arrow in every condition.
This program integrates tagged M orientations and conditional sites.
It maps tags back to the original coordinates and audits the lifts in them.

Adapted from rajsqr-1 (desk #2575, #2561-63), based on green87945-1
(PR #279, Apache-2.0, d0807df4b592cf5891c055cb1d5353603750865a).
This version builds on vick33-1 #3243 (7a2bbfada31b3ea3cbcc9e49dba309c46f140aa6).
Adapted from ururk-3, PR #342 (fc125b9ae3160b3a6576169d7d7dd0aa0a3fc4ff).
Changes by matthew-walters: retain and refill lag 2 behind either backed
member of an adjacent leading pair with a trailing outside neighbor.
Revise the T codec, sweep order and edge storage accordingly.
Adapted from matthew-walters-1 (#361, 482345508af780139b2cad9d9133100ad41df7e5).
Changes by lucasfreund2-cmd: add G flank and deep leader records and clocks,
replace G indexing, add symmetry and initial-state checks.
"""
import numpy as np

import sys
assert sys.argv[1:] in (["13"],["14"])
N = int(sys.argv[1])
G, O, T, M = range(4)
# Digit -> set of lags, as a binary mask. Row zero is the anchor.
masks = ([0, 16, 8, 4, 12, 7, 15, 31], [0, 8, 4, 2, 6, 3, 7],
         [0, 8, 4, 2, 1, 5, 3, 7, 6], [0, 4, 2, 1, 3, 6])
weight = ([0, 2, 6, 9, 10, 11, 12, 12], [0, 1, 5, 6, 7, 8, 9],
          [0, 1, 3, 4, 5, 6, 7, 8, 5], [0, 3, 4, 6, 7, 5])
# G: (leader, left flank, right flank). 5 is the basic leader,
# 6 adds lag 3, 7 adds lags 3 and 4 (3 was already implied).
triples = np.array([(d, l, r)
                    for d in (5, 6, 7) for l in range(5) for r in range(5)
                    if d == 5 or (d == 6 and min(l, r) < 2 and max(l, r) >= 3)
                    or (d == 7 and min(l, r) == 0 and max(l, r) == 2)], np.int8)
codes = np.full((8, 5, 5), -1, np.int32)
assert len(triples) == 35
codes[tuple(triples.T)] = np.arange(len(triples))
# T: an adjacent leader, its flanking row and that row's other neighbor.
# The first 26 labels have a backed leader. Only these can anchor a word.
T_SIDE = np.array([(j, f, u) for j in (6,7,4,5)
                   for f in (0,1,2,3,8) for u in range(4)
                   if (j != 7 or f < 2)
                   and (f != 8 or (j == 6 and u < 2))], dtype=np.int8)
assert len(T_SIDE)==58 and (T_SIDE[:,0]>=6).sum()==26
T_CODE = np.full((9,9,9),-1,dtype=np.int32)
T_CODE[tuple(T_SIDE.T)] = np.arange(58)
T_FAR = (N-3)*4**(N-2)
T_REST = 4**(N-6)
T_SIZE = T_FAR + 2*26*58*T_REST

sizes = [len(triples)*4**(N-3), 5**(N-1)+8*5**(N-3), T_SIZE, 5**(N-1)+6**(N-3)]
powers = {b: b**np.arange(N-1, dtype=np.int32) for b in [4, 5]}
S = 10**9


def pair_words(addr):
    x = np.empty((N, len(addr)), dtype=np.int8)
    far = np.flatnonzero(addr < T_FAR)
    if len(far):
        a = addr[far]
        for j in range(1,N-1):
            x[j,far] = a % 4
            a = a // 4
        second = a+2
        x[0,far] = 6
        x[-1,far] = x[second,far]
        x[second,far] = 6
    near = np.flatnonzero(addr >= T_FAR)
    if len(near):
        a = addr[near] - T_FAR
        for j in range(4,N-2):
            x[j,near] = a % 4
            a = a // 4
        x[0,near],x[-1,near],x[-2,near] = T_SIDE[(a//58)%26].T
        x[1,near],x[2,near],x[3,near] = T_SIDE[a%58].T
        # The additional orientation is necessary for lossless round trips.
        flip = near[a>=26*58]
        x[1:,flip] = x[:0:-1,flip]
    return x


def pair_address(x):
    addr = np.empty(x.shape[1],dtype=np.int32)
    lead = (x>=4) & (x<=7)
    assert np.all((x[0]==6) | (x[0]==7))
    adj = lead[1] | lead[-1]
    far = np.flatnonzero(~adj)
    if len(far):
        k = lead[1:,far].argmax(axis=0).astype(np.int32)+1
        a = powers[4][:-1] @ x[1:-1,far]
        a += powers[4][k-1]*(x[-1,far]-x[k,far])
        addr[far] = a+(k-2)*4**(N-2)
    near = np.flatnonzero(adj)
    if len(near):
        z=x[:,near]
        flipped=lead[-1,near]
        z[1:,flipped]=z[:0:-1,flipped]
        l = T_CODE[z[0],z[-1],z[-2]]
        r = T_CODE[z[1],z[2],z[3]]
        assert np.all((l>=0)&(l<26)&(r>=0))
        key = (flipped.astype(np.int32)*26+l)*58+r
        addr[near] = T_FAR + key*T_REST + powers[4][:N-6] @ z[4:-2]
    return addr


def side_slot(x):
    # The outer neighbor of the flank must have minimum 3 or be empty.
    lead=(x>=4)&(x<=7)
    backed=(x==6)|(x==7)
    left=np.roll(backed,1,0) & np.roll(lead,2,0) & (np.roll(x,-1,0)<2)
    right=np.roll(backed,-1,0) & np.roll(lead,-2,0) & (np.roll(x,1,0)<2)
    return (x==3) & (left|right)


M_BASE = 5**(N-1)
M_HIGH = 6**np.arange(N-3,dtype=np.int32)


def marked_neighbors(x):
    a,b = np.roll(x,1,0), np.roll(x,-1,0)
    return ((a==0)&(b==4)) | ((b==0)&(a==4))


def reanchor(x):
    """For a tagged word choose any consecutive triple 4,5,0 as prefix."""
    anchor = np.zeros(x.shape[1], np.int32)
    sign = np.ones_like(anchor)
    ix = np.flatnonzero((x==5).any(0))
    if len(ix):
        z=x[:,ix]
        j=z.argmax(0)
        step=np.where(z[(j-1)%N,np.arange(len(ix))]==4,1,-1)
        x[:,ix]=z[(j+(np.arange(N)[:,None]-1)*step)%N,np.arange(len(ix))]
        assert np.all((x[0,ix]==4)&(x[1,ix]==5)&(x[2,ix]==0))
        anchor[ix] = (j-step)%N
        sign[ix] = step
    return x,anchor,sign


def mwords(addr):
    x=np.empty((N,len(addr)),np.int8)
    x[0]=4
    at=np.flatnonzero(addr<M_BASE)
    a=addr[at]
    for j in range(1,N):
        x[j,at]=a%5
        a=a//5
    at=np.flatnonzero(addr>=M_BASE)
    x[1,at]=5
    x[2,at]=0
    a=addr[at]-M_BASE
    for j in range(3,N):
        x[j,at]=a%6
        a=a//6
    return x


def m_address(x):
    assert np.all(x[0]==4)
    a=powers[5] @ x[1:]
    tagged=np.flatnonzero(x[1]==5)
    if len(tagged):
        assert np.all(x[2,tagged]==0)
        a[tagged]=M_BASE + M_HIGH @ x[3:,tagged]
    return a


def words(p, addr):
    if p == M:
        return mwords(addr)
    if p == T:
        return pair_words(addr)
    x = np.empty((N, len(addr)), np.int8)
    if p == G:
        x[0], x[1], x[-1] = triples[addr // 4**(N-3)].T
        for j in range(2, N-1):
            x[j] = addr % 4
            addr = addr // 4
        return x
    initial = addr
    x[0] = len(masks[p])-1
    b = 5
    for j in range(1,N):
        x[j] = addr % b
        addr = addr // b
    if p == O:
        x[0] = 5 + addr
        # The optional anchor occurs in just eight ordered neighbor pairs.
        ext = np.flatnonzero(addr)
        if len(ext):
            high = initial[ext] - 5**(N-1)
            for j in range(2, N-1):
                x[j,ext] = high % 5
                high = high // 5
            near, far = 3 + high//2 % 2, high % 2
            x[1,ext] = np.where(high < 4, near, far)
            x[-1,ext] = np.where(high < 4, far, near)
    return x


def address(p, x):
    if p == G:
        key = codes[x[0], x[1], x[-1]]
        assert np.all(key >= 0)
        return powers[4][:-2] @ x[2:-1] + key*4**(N-3)
    if p == O:
        a = powers[5] @ x[1:]
        ext = np.flatnonzero(x[0] == 6)
        if len(ext):
            assert np.all(optional(x)[ext])
            l,r = x[1,ext],x[-1,ext]
            pair = np.where(l >= 3, (l-3)*2+r, 4+(r-3)*2+l).astype(np.int32)
            a[ext] = 5**(N-1)+pair*5**(N-3) + powers[5][:-2] @ x[2:-1,ext]
        return a
    if p == M:
        return m_address(x)
    return pair_address(x)


def trailing_side(x):
    """Leader next to a leader on one side and lag 3 or empty on the other."""
    l, r = np.roll(x, 1, 0), np.roll(x, -1, 0)
    return ((l >= 4) & (l <= 7) & (r < 2)) | ((r >= 4) & (r <= 7) & (l < 2))


def optional(x):
    # In G one neighbor is at 2, the other empty or at 4.
    # In O one is at 1, the other empty or at 3.
    a, b = x[1], x[-1]
    return ((a >= 3) & (b < 2)) | ((b >= 3) & (a < 2))


def deep(x):
    # G: one flank starts at 3 and the other is empty.
    return ((x[1] == 2) & (x[-1] == 0)) | ((x[-1] == 2) & (x[1] == 0))


# Fragmentation budget and the larger candidate range use the idea of
# @mrcoven94 in PR 419, ac506489c3fb2b228730f4ced86f046dbccd1884.
BUDGET = 6
MODES = (8, 20, 8, 18) if N==14 else (7, 16, 8, 10)
CAP = (4,3,3,2)
MINIMA = tuple(np.array([(x&-x).bit_length()-1 if x else CAP[p]+1
                         for x in group], np.int8) for p,group in enumerate(masks))


def charge(h):
    # For threshold j count all rising crossings through j. The leading
    # row has height zero. Subtract one for each non-full threshold.
    return np.maximum(np.roll(h,-1,0)-h,0).sum(axis=0,dtype=np.int16)-h.max(axis=0)


def exposed(p,x):
    d=CAP[p]
    # A row starting exactly at lag d may be omitted.
    mode=MODES[p]
    h=MINIMA[p][x]
    a,b=np.roll(h,1,axis=0),np.roll(h,-1,axis=0)
    if p==O:
        # Ordinary rule, plus a lag-one neighbor facing two successive
        # rows at the cutoff or beyond. Also keep the row when a
        # leader backs the lag-one neighbor and the other side is deep.
        basic = (np.minimum(a,b)>=d-1)&(np.maximum(a,b)>=d)
        left, right = np.roll(h,2,axis=0), np.roll(h,-2,axis=0)
        p1 = (a==1)&(b>=d)&((right>=d)|((mode==20)&(left==0)))
        p2 = (b==1)&(a>=d)&((left>=d)|((mode==20)&(right==0)))
        return basic | p1 | p2
    if mode==7:return (a>=d)&(b>=d)
    if mode==8:return (np.minimum(a,b)>=d-1)&(np.maximum(a,b)>=d)
    if mode==10:return (a>=d)|(b>=d)
    if mode==18:return (a>=d)|(b>=d)|((a>=d-1)&(b>=d-1))
    raise ValueError(mode)

def admissible(p,x):
    valid=(x!=1)|exposed(p,x)
    low=np.minimum(MINIMA[p][x],CAP[p])
    return np.all(valid,axis=0)&possible(p,x)&(charge(low)<=BUDGET)


def restrict(p,b,targets):
    # Count the occupied components only at lags strictly below the cap.
    runs = np.zeros(b.shape[1],np.int16)
    isolated=[]
    for j in range(CAP[p]):
        inside=(b&((2<<j)-1))!=0
        pred=np.roll(inside,1,0)
        runs+=np.maximum(0,(inside&~pred).sum(axis=0,dtype=np.int16)-1)
        isolated.append(~(inside|pred|np.roll(inside,-1,0)))
    assert runs.max()<=BUDGET
    for j,mask in enumerate(isolated):
        targets[j,mask&(runs==BUDGET)] = 0


def possible(p, x):
    if p == G:
        # A leading row beside a row at lag 2, both outside rows
        # beyond lag 3, must have lag 3 on one of the two rows.
        ok = ((x[1]!=4) | (x[2]<2)) & ((x[-1]!=4) | (x[-2]<2))
        for f in (1,-1):
            ok &= ~((x[0]==5) & (x[f]==3) & (x[-f]<2) & (x[2*f]<2))
        return ok
    if p == O:
        left, right = np.roll(x, 1, 0), np.roll(x, -1, 0)
        redundant = (x == 4) & (left >= 2) & (right >= 2)
        lone = (x == 3) & (left < 3) & (right < 3)
        # Any two consecutive minima <=1, bracketed by minima >2,
        # have a representative at lag 2 on at least one of the rows.
        missing = (x==3) | (x==5)
        bad_pair = (missing & np.roll(missing,-1,0) & (left<2)
                    & (np.roll(x,-2,0)<2))
        forbidden = redundant | (lone & ((left<2) | (right<2))) | bad_pair
        return (((x[0]==5) | optional(x)) & np.any(x[1:]>=3,axis=0)
                & ~np.any(forbidden,axis=0))
    # Every run of leading rows contains a backed leader.
    if p == T:
        ok = np.all((x!=7) | trailing_side(x),axis=0)
        # A backed leader that could retain lag 2 but lacks it
        # must face a backed leader. If both outer rows are beyond
        # lag 2, the pair must have lag 2 on at least one side.
        for f in (1,-1):
            bare = (x[f]==4) | (x[f]==5)
            pair = (x[f]==6) & (x[2*f]<2)
            ok &= ~((x[0]==6) & (x[-f]<2) & (bare | pair))
        return ok
    ok = ((x==3)|(x==4)).sum(0) >= 3
    ok &= np.all((x!=5) | marked_neighbors(x),axis=0)
    pending = np.zeros_like(ok)
    backed = np.ones_like(ok)
    for d in x[1:]:
        leader = (d==3)|(d==4)
        ok &= ~(pending & ~leader)
        backed = (d==4) | ((d==3) & backed)
        pending = (d==3) & ~backed
    return ok


def variants(p, x):
    if p==M:
        marked = x[1]==5
        for sign in (1,-1):
            step = sign*np.arange(N)
            for j in range(N):
                eligible = (x[j]==4) & (~marked | (x[(j+sign)%N]==5))
                ix=np.flatnonzero(eligible)
                if len(ix):
                    y=x[((j+step)%N)[:,None],ix]
                    yield ix, m_address(y), j, sign
        return
    for j in range(N if p==T else 1):
        if j==0:
            cols=slice(None)
            y=x
        else:
            cols=np.flatnonzero((x[j]==6)|(x[j]==7))
            if not len(cols):
                continue
            y=np.roll(x[:,cols],-j,axis=0)
        yield cols,address(p,y),j,1
        yield cols,address(p,y[(-np.arange(N))%N]),j,-1


class Sparse:
    """Assign compact addresses only after the eligibility scan."""
    def __init__(self,size):
        self.mask=np.zeros((size+15)//16,np.uint16)
        self.size=size

    def mark(self,a):
        bits=(1<<(a&15)).astype(np.uint16)
        np.bitwise_or.at(self.mask,a>>4,bits)

    def finish(self):
        cnt=np.bitwise_count(self.mask)
        self.start=cnt.cumsum(dtype=np.int32)
        total=int(self.start[-1])
        self.start-=cnt
        self.ids=np.full(total,-1,np.int32)

    def ranks(self,a):
        page=a>>4
        b=self.mask[page]
        bit=1<<(a&15)
        assert np.all(b&bit)
        return self.start[page]+np.bitwise_count(b&(bit-1))

    def __getitem__(self,a):
        return self.ids[self.ranks(a)]

    def assign(self,a,val,expected):
        k=self.ranks(a)
        before=self.ids[k]
        assert np.all((before==-1)|((before&(2**26-1))==expected))
        self.ids[k]=val


import multiprocessing as mp
from time import monotonic
import struct
ctx=mp.get_context("fork")
workers=6
def scan(arg):
    p,i = arg
    a = np.arange(i, min(i+160000, sizes[p]), dtype=np.int32)
    x = words(p, a)
    rim_ok=np.all((x!=1)|exposed(p,x),axis=0)
    a=a[rim_ok]
    x=x[:,rim_ok]
    footprint=np.minimum(MINIMA[p][x],CAP[p])
    a=a[possible(p,x)&(charge(footprint)<=BUDGET)]
    marked=a
    x = words(p, a)
    assert np.array_equal(address(p, x), a)
    low = a.copy()
    if p == G:
        rev = x[(-np.arange(N)) % N]
        assert np.all(admissible(G, rev))
        assert np.array_equal(words(G, address(G, rev)), rev)
    for cols, alt, anchor, sign in variants(p, x):
        low[cols] = np.minimum(low[cols], alt)
    a = a[a == low]
    z=words(p,a)
    val=np.array(weight[p],np.int16)
    # Reward improvements to the nearest known lags. The graph
    # builder checks the resulting block order arrow by arrow.
    height=np.minimum(MINIMA[p][z],CAP[p])
    r=(val[z]+10*(CAP[p]-height)).sum(0)
    return marked,a,r

def pack(arg):
    p, a = arg
    x = words(p, a)
    base = restore(p, np.array(masks[p],np.int8)[x])
    hidden, _, _ = memory(p,x,base)
    assert np.all((hidden>=-1)&(hidden<5*N))
    return hidden.T, list(variants(p,x))

def enumerate_phase(p, start, tags):
    table = Sparse(sizes[p])
    pieces = {}
    with ctx.Pool(workers) as pool:
        for marked,a,r in pool.imap(scan,((p,i) for i in range(0,sizes[p],160000))):
            table.mark(marked)
            for level in np.unique(r):
                pieces.setdefault(int(level), []).append(a[r == level])
    table.finish()
    batches = []
    for level in sorted(pieces, reverse=True):
        group = np.concatenate(pieces.pop(level))
        for i in range(0, len(group), 24000):
            a = group[i:i+24000]
            batches.append((start,a))
            start+=len(a)
    with ctx.Pool(workers) as pool:
        for (i,a),(hidden,images) in zip(batches,pool.imap(pack,((p,a) for i,a in batches)),strict=True):
            ids=np.arange(i,i+len(a),dtype=np.int32)
            tags[i:i+len(a)]=hidden
            for cols,alt,anchor,sign in images:
                frame=2*anchor+int(sign<0)
                assert frame<2*N and ids.max()<2**26
                table.assign(alt,ids[cols]+(frame<<26),ids[cols])
    return table, batches, start


def mask_lut(p):
    # Each nonempty row keeps its frontmost site. Optional backing sites
    # depend on phase. G, O have a fixed leader at row zero.
    lut = []
    for b in range(64):
        first = b & -b
        if p == G:
            kept = first if first <= 16 else 0
        elif p == O:
            kept = (b & 6) if first == 2 else (first if first <= 8 else 0)
        elif p == T:
            kept = (3 if b & 2 else b & 5) if first == 1 else (first if first <= 8 else 0)
        else:
            kept = (b & 3) if first == 1 else (first if first <= 4 else 0)
        lut.append(masks[p].index(kept) if kept in masks[p] else -1)
    return np.array(lut,np.int8)

LAGS=[mask_lut(p) for p in (G,O,T,M)]
LABELS=[np.array(v,np.int8) for v in masks]
ROT=(np.arange(N)[:,None]+np.arange(N)[None,:])%N
def encode(p, bits):
    x = LAGS[p][bits]
    assert x.min()>=0 or p in (G,O)
    # First fix the leader so the neighbor test sees height zero.
    if p in (G,O):x[0]=5
    x[(x==1)&~exposed(p,x)]=0
    if p == G:
        x[0] = 5
        x[0, optional(x) & ((bits[0] & 8) != 0)] = 6
        x[0, deep(x) & ((bits[0] & 16) != 0)] = 7
        for f in (1, -1):
            keep = (x[f] == 3) & (x[2*f] < 2) & ((bits[f] & 8) != 0)
            x[f, keep] = 4
    if p == O:
        x[0] = 5 + (optional(x) & ((bits[0] & 4) != 0)).astype(np.int8)
        x[(x == 4) & (np.roll(x, 1, 0) >= 2) & (np.roll(x, -1, 0) >= 2)] = 3
    if p == T:
        x[(x == 6) & trailing_side(x) & ((bits & 4) != 0)] = 7
        x[side_slot(x) & ((bits & 4) != 0)] = 8
    if p==M:
        x[(x==2) & marked_neighbors(x) & ((bits&4)!=0)] = 5
    assert x.min() >= 0
    return x


def restore(p, b):
    # If both neighbors trail this row, all the sites through the
    # nearer neighbor (or cutoff) have representatives. Bit j = lag j.
    limit = 1 << (4, 3, 3, 2)[p]
    first = np.where(b == 0, limit, b & -b)
    end = np.minimum(np.roll(first, 1, 0), np.roll(first, -1, 0))
    through = np.where((b != 0) & (first < end), 2 * end - first, 0)
    b = b | through
    if p==T:
        # Without backing on the nearer leader, a flanking row which
        # satisfies the visibility test must have reached lag 2 already.
        leader = (b&1)!=0
        bare = (b&3)==1
        far = (b==0)|(b==8)
        left = np.roll(bare,1,0) & np.roll(leader,2,0) & np.roll(far,-1,0)
        right = np.roll(bare,-1,0) & np.roll(leader,-2,0) & np.roll(far,1,0)
        b[(b==2) & (left|right)] |= 4
    return b


def adjacent(a):
    """Sum over the four neighbors, dropping sites outside the recorded lags."""
    result = np.roll(a,1,axis=1)+np.roll(a,-1,axis=1)
    result[1:] += a[:-1]
    result[:-1] += a[1:]
    return result


def allowed_sites(p,x,b):
    targets = np.zeros((5,N,b.shape[1]),np.int8)
    for j in range((5, 4, 4, 3)[p]):
        bit = 1 << j
        allowed = ((b == 0) | (bit < (b & -b))) & ((b & bit) == 0)
        if p == O and j == 2:
            allowed[0] |= (x[0] == 5) & optional(x)
            allowed |= (x == 3) & ~((np.roll(x, 1, 0) >= 2) & (np.roll(x, -1, 0) >= 2))
        if p >= T and j == 1:
            allowed |= (b & 3) == 1
        if p == T and j == 2:
            allowed |= (b == 1) | ((x == 6) & trailing_side(x)) | side_slot(x)
        if p == M and j == 2:
            allowed |= (x==2) & marked_neighbors(x)
        if p == G and j == 3:
            allowed[0] |= (x[0] == 5) & optional(x)
            for f in (1, -1):
                allowed[f] |= (x[f] == 3) & (x[2*f] < 2)
        if p == G and j == 4:
            allowed[0] |= (x[0] == 5) & deep(x)
        targets[j] = allowed
    targets[CAP[p], (b==0)&~exposed(p,x)] = 0
    return targets


def memory(p,x,b):
    """Choose up to three missing sites which have exits into ordinary targets."""
    targets = allowed_sites(p,x,b)
    site = ((b[None,:,:] >> np.arange(5,dtype=np.int8)[:,None,None]) & 1)
    assert not np.any(targets & site)
    assert np.all(targets[0] == (1-site[0]))
    access = adjacent(site)
    exits = adjacent(targets)
    ok = (1-site)*(1-targets)*(exits>0)
    lag = np.arange(5,dtype=np.int8)[:,None,None]
    score = ok * ((5-lag)*12+access*3+exits*2-6*(b[None,:,:]&1))
    # Treat a candidate at the outer boundary of an empty row separately.
    score=score.astype(np.int16)+4*ok*((b==0)&(lag==CAP[p]))
    score = score.reshape(5*N,-1)
    col = np.arange(score.shape[1])
    hidden = np.empty((3,len(col)),np.int32)
    for k in range(3):
        i = score.argmax(axis=0)
        hidden[k] = np.where(score[i,col]>0,i,-1)
        score[i,col] = 0
    for j in range(3):
        for k in range(j):
            assert np.all((hidden[j]!=hidden[k]) | (hidden[j]<0))
    return hidden, targets, access


# Three positions. Each can be absent, present for free or copied
# from one of the three old bits. A bit cannot be copied twice.
# Maps are ranked in increasing base-five code, first digit fastest.
def shapes():
    code = np.full((125,64),-1,np.int32)
    rates,flags = [],[]
    for i in range(125):
        src=[i%5,(i//5)%5,i//25]
        copies=[v for v in src if v>=2]
        if len(set(copies))!=len(copies):
            continue
        moved=[]
        for m in range(8):
            active=(0,1,m&1,(m>>1)&1,(m>>2)&1)
            moved.append(sum(active[k]<<j for j,k in enumerate(src)))
        for mask in range(8):
            for r in range(5-mask.bit_count()):
                if r==mask==0:
                    continue
                code[i,8*mask+r]=len(rates)
                rates.append([r+(mask&m).bit_count() for m in range(8)])
                flags.append(moved)
    assert len(flags)==86*27
    return code,np.array(rates,np.int32).T.copy(),np.array(flags,np.uint32).T.copy()


CODE,RATES,FLAGS = shapes()
assert RATES.shape==FLAGS.shape==(8,2322)
assert int(FLAGS.max())<8 and int(RATES.max())<=4


def block(p, start, a, tables, available, tags):
    x = words(p, a)
    b = restore(p, np.array(masks[p], np.int8)[x])
    # Slot zero advances. Other slots are indexed by 1 + target lag.
    rate = np.zeros((6,N,len(a)), np.int8)
    rate[0] = b & 1
    hidden, targets, access = memory(p,x,b)
    restrict(p,b,targets)
    rate[1:] = targets*access
    count = rate.sum((0, 1), dtype=np.int32)
    assert rate.max() <= 4
    assert count.min() >= 1 and count.max() <= 96
    rec = np.zeros(len(a),np.uint32)
    extras = []
    for k in range(3):
        h = hidden[k]
        col = np.flatnonzero(h>=0)
        extra = np.zeros_like(targets)
        extra[h[col]//N,h[col]%N,col] = 1
        enter = (extra*access).sum((0,1),dtype=np.uint32)
        bonus = adjacent(extra)*targets
        leave = bonus.sum((0,1),dtype=np.uint32)
        assert enter.max()<=4 and leave.max()<=4
        rate[1:] += (8<<k)*bonus
        rec |= (enter+(leave<<3)) << (6*k)
        extras.append(extra)
    for idx,(u,v) in enumerate(((0,1),(0,2),(1,2))):
        cross = (adjacent(extras[u])*extras[v]).sum((0,1),dtype=np.uint32)
        assert cross.max()<=1
        rec |= cross<<(18+idx)
    unique = np.count_nonzero(rate, axis=(0, 1)).astype(np.int32)
    offset = unique.cumsum(dtype=np.int32) - unique
    needed = int(offset[-1]+unique[-1])
    out = np.empty(needed,np.uint32)
    extra = np.empty(needed,np.uint16)
    frame_ids = np.empty(needed,np.uint8)
    geometry = np.concatenate([b,hidden],axis=0).T.astype(np.int8).copy()
    # Slot order is retained within every source. Group the work
    # by target lag in contiguous chunks, storing at original addresses.
    cs, ss, js = np.nonzero(rate.transpose(2,0,1))
    assert len(cs)==needed and np.array_equal(cs[offset],np.arange(len(a)))
    for slot in range(6):
        dest = p
        if slot == 0:
            dest = G if p < T else O
        elif slot == 1 and p != M:
            dest = T if p < T else M
        elif slot == 2 and p == G:
            dest = O
        ids = np.flatnonzero(ss==slot)
        for k in range(0,len(ids),32000):
            pos0 = ids[k:k+32000]
            c,j = cs[pos0],js[pos0]
            tr = np.arange(len(c))
            if slot == 0:
                y = b[ROT[:,j],c] << 1
                y[0] |= 1
            else:
                y = b.take(c,axis=1,mode="clip")
                y[j,tr] |= 1 << (slot-1)
            z = encode(dest, y)
            # Verify the lift on EVERY effective transition, including
            # any forced anchor bits. No inferred bit may appear for free.
            lifted = restore(dest, LABELS[dest].take(z,mode="clip"))
            assert not np.any(lifted & ~y)
            if dest == M:
                z,anchor,sign = reanchor(z)
            addr = address(dest, z)
            assert addr.min() >= 0 and addr.max() < sizes[dest]
            assert np.array_equal(words(dest, addr), z)
            encoded = tables[dest][addr]
            assert encoded.min() >= 0
            idx = encoded & (2**26-1)
            pos = tags.take(idx,axis=0,mode="clip").T.astype(np.int32)
            frame = encoded>>26
            delta = 1-2*(frame&1)
            mapped = ((pos%N-(frame>>1))*delta)%N
            if dest==M:
                mapped = (anchor+sign*mapped)%N
            # Destination row q maps to rot + parity*q. This is in
            # the rotated Y coordinates for an advance, else the old frame.
            rot = (-(frame>>1)*delta)%N
            parity = delta
            if dest==M:
                rot=(anchor+sign*rot)%N
                parity=sign*parity
            assert np.all(mapped==(rot+parity*(pos%N))%N)
            frame_ids[pos0]=2*rot+(parity<0)
            at = np.where(pos>=0,(pos//N)*N+mapped,-1)
            h = hidden.take(c,axis=1,mode="clip")
            if slot == 0:
                h = np.where(h>=0, (1+h//N)*N+(h%N-j)%N, -1)
            want = 1 << np.maximum(0, at//N)
            assert not np.any((at>=0) & ((lifted[at%N,tr]&want)!=0))
            given = (at>=0) & ((y[at%N,tr]&want)!=0)
            origin = np.where(given,1,0)
            for old in range(3):
                origin = np.where((at>=0)&(at==h[old])&~given,old+2,origin)
            if slot:
                assert idx.max() < start,(p,slot,dest,"ordering")
            else:
                # Even G -> G uses a yet-unwritten value, or the same batch.
                assert idx.min() >= start
            assert idx.max() < 2**26
            kind = CODE[origin[0]+5*origin[1]+25*origin[2], rate[slot,j,c]]
            assert kind.min()>=0 and idx.max()<2**26
            out[pos0]=idx
            extra[pos0]=kind

    sites=(ss*N+js).astype(np.uint8)
    return start,count.astype(np.int8),unique.astype(np.int8),rec,out,extra,geometry,sites,frame_ids



def generate(args):
    p,start,a=args
    return block(p,start,a,tables,None,tags)

def graph():
    global tables,tags
    tables, groups = {}, {}
    total = 0
    tic=monotonic()
    tags = np.empty((1<<26,3),np.int8)
    for p in (M,T,O,G):
        tables[p],groups[p],total=enumerate_phase(p,total,tags)
        print("phase",p,"cumulative states",total,round(monotonic()-tic,1),flush=True)
    assert total < 2**26
    seed=int(tables[G][0])&(2**26-1)
    assert int(tables[G][0])>=0
    x=words(G,np.zeros(1,np.int32))
    assert restore(G,LABELS[G][x])[:,0].tolist()==[31]+[0]*(N-1)
    first=groups[O][0][0]
    assert first<=seed<total
    print("seed",seed,"starts",total-first,flush=True)
    count=0
    with open('graph.bin','xb') as out, open('labels.bin','xb') as labels, open('frames.bin','xb') as frames:
        out.write(struct.pack('<IIII',N,total,first,seed))
        RATES.astype('<i4').tofile(out)
        FLAGS.astype('<u4').tofile(out)
        for p in (M,T,O,G):
            with ctx.Pool(workers) as pool:
                for i,(start,d,l,rec,dest,kind,geometry,sites,frame_ids) in enumerate(pool.imap(generate,((p,t,a) for t,a in groups.pop(p)))):
                    assert dest.max()<total and kind.max()<2322 and np.all(l>0)
                    assert np.all(dest[dest>=start]>=first)
                    out.write(struct.pack('<III',start,len(d),len(dest)))
                    d.tofile(out)
                    l.tofile(out)
                    rec.tofile(out)
                    dest.tofile(out)
                    kind.tofile(out)
                    geometry.tofile(labels)
                    sites.tofile(frames)
                    frame_ids.tofile(frames)
                    count+=len(dest)
                    if i%150==0: print("batch",p,i,start,count,round(monotonic()-tic,1),flush=True)
            print("phase",p,"cumulative slots",count,round(monotonic()-tic,1),flush=True)
            if p==T: del tables[M]
    print('graph complete',total,count,round(monotonic()-tic,1),flush=True)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("assertions required")
    graph()
```

## price.cpp

```cpp
// SPDX-License-Identifier: Apache-2.0
// Integer pricing of the arrow graph. Scalar proposal follows Anton Standrik,
// left-to-solve-biology #559, c2543bc19aeba5104256a92929b5cdf5a74b3951.
// Separate read-only advance prices, optional rejection of internal arrows.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
using I = int64_t;
using U = uint32_t;
constexpr I S=1000000000;
constexpr int K=2322;
using Cost = array<I,8>;
struct Type {array<int,8> r,f;};
Type types[K];
struct Edge { U to; uint16_t key; };
struct Node {U first,rec; uint8_t len,deg;};
struct Batch {
    U first, size;
    vector<Node> nodes;
    vector<Edge> edges;
};
U width,total,start,seed;
vector<Batch> batches;
template<class T> void readv(ifstream& src, T* buf, size_t n) {
    assert(n<20000000);
    src.read((char*)buf,n*sizeof(T)); assert(src);
}
template<class T> T read1(ifstream& src) {
    T v; readv(src,&v,1); return v;
}
void load_graph() {
    static_assert(endian::native==endian::little);
    ifstream src("graph.bin",ios::binary); assert(src);
    width=read1<U>(src); total=read1<U>(src); start=read1<U>(src); seed=read1<U>(src);
    assert(total<(1u<<26) && start<=seed && seed<total && start>0);
    for(int f=0;f<2;f++) for(int m=0;m<8;m++) for(auto& t: types){
        int z=read1<int>(src);
        assert(0<=z && z<=(f?7:4)); (f?t.f:t.r)[m]=z;
    }
    uint64_t count=0;
    for(U i=0;i<total;){
        assert(read1<U>(src)==i);
        U n=read1<U>(src),d=read1<U>(src);
        assert(n && n<=24000 && n<=total-i && (i>=start || i+n<=start));
        assert(d>=n && d<=96*n);
        vector<uint8_t> deg(n),len(n);
        vector<U> rec(n),to(d);
        vector<uint16_t> k(d);
        readv(src,deg.data(),n); readv(src,len.data(),n); readv(src,rec.data(),n);
        readv(src,to.data(),d); readv(src,k.data(),d);
        auto& b=batches.emplace_back();
        b.first=i; b.size=n; b.nodes.resize(n); b.edges.resize(d);
        U j=0;
        for (U h=0; h<n; ++h) {
            assert(len[h] && len[h]<=96 && deg[h]>=1 && deg[h]<=96 && j+len[h]<=d);
            b.nodes[h]={j,rec[h],len[h],deg[h]};
            assert(to[j]>=max(i,start));
            for(U r=0;r<len[h];++r,++j) {
                assert(to[j]<total && (to[j]<i || to[j]>=start) && k[j]<K);
                b.edges[j]={to[j],k[j]};
            }
        }
        assert(j==d); i+=n; count+=d;
    }
    assert(src.peek()==EOF);
    cout<<"width "<<width<<" words "<<total<<" starts "<<(total-start)<<" seed "<<seed<<" slots "<<count<<endl;
}
I floor_div(I x,I d) { assert(d>0); return x>=0? x/d : -((-x+d-1)/d); }
I ceil_div(I x,I d) {return -floor_div(-x,d);}
int fill_rate(U rec,int m,int k){
    int a=(rec>>(6*k))&7;
    for(int j=0;j<3;j++) if(m&(1<<j)) a+=(rec>>(17+k+j))&1;
    return a;
}
void predict(vector<I>& u){
    // Separate old and new scalar arrays to allow self-batch advances.
    vector<I> v(total);
    #pragma omp parallel
    {
        for(const auto& b:batches) {
            #pragma omp for schedule(static)
            for(U h=0;h<b.size;h++){
                const auto& a=b.nodes[h];
                I num=0,den=0;
                for(U j=a.first;j<a.first+a.len;j++){
                    const Edge& e=b.edges[j]; const Type& t=types[e.key];
                    int rate=t.r[0]+t.r[7];
                    num+=rate*(e.to<b.first?v[e.to]:u[e.to]); den+=rate;
                }
                assert(den>0 && den<=216);
                v[b.first+h]=floor_div(num+den/2,den);
            }
        }
    }
    I z=v[0];
    #pragma omp parallel for
    for(U i=start;i<total;i++) {
        u[i]=v[i]-z; assert(abs(u[i])<=2*S);
    }
}
struct Offer{I price; int rate;};
template<bool reject> Cost value(const Batch& b,const Node& a, const vector<Cost>& old,const vector<Cost>& v,uint64_t& drops) {
    Cost w{},sum{}; array<int,8> deg{};
    Offer list[8][100]; int n=0;
    for(U j=a.first;j<a.first+a.len;j++) {
        const auto& e=b.edges[j];
        const auto& t=types[e.key];
        bool internal=e.to<b.first;
        const auto& dest=internal?v[e.to]:old[e.to-start];
        for(int m=0;m<8;m++) {
            I price=dest[t.f[m]]; int r=t.r[m];
            sum[m]+=r*price; deg[m]+=r;
            if constexpr(reject) if(internal) list[m][n]={price,r};
        }
        if(internal) ++n;
    }
    for(int m=7;m>=0;m--) {
        int d=deg[m], nn=n;
        I num=S+sum[m];
        assert(d>=1 && d<=108);
        for(int k=0;k<3;k++) if(!(m&(1<<k))) {
            int r=fill_rate(a.rec,m,k); I p=w[m|(1<<k)];
            assert(r>=0 && r<=4); d+=r; num+=p*r;
            if constexpr(reject) list[m][nn++]={p,r};
        }
        assert(d>=1 && d<=108);
        I u=ceil_div(num,d);
        if constexpr(reject){
            for(;;){
                int removed=0;
                for(int j=0;j<nn;j++){
                    auto &e=list[m][j];
                    if(e.rate && e.price>u){
                        num-=e.rate*e.price; removed+=e.rate; e.rate=0;
                    }
                }
                if(!removed)break;
                drops+=removed; d-=removed; assert(d>0);
                u=ceil_div(num,d);
            }
        }
        w[m]=u;
        assert(abs(u)<=2*S);
    }
    return w;
}
template<bool reject> void solve(int proposals,int ordinary,const string& name){
    vector<Cost> v(total),old(total-start);
    vector<I> u(total),copy(total-start);
    const double begin=omp_get_wtime();
    for(int it=1;it<=proposals+ordinary;it++) {
        I ub=-4*S,lb=4*S; uint64_t drops=0;
        #pragma omp parallel reduction(max:ub) reduction(min:lb) reduction(+:drops)
        {
            for(const auto& b: batches) {
                #pragma omp for schedule(static)
                for(U h=0;h<b.size;h++){
                    U i=b.first+h;
                    auto w=value<reject>(b,b.nodes[h],old,v,drops);
                    v[i]=w;
                    if(i>=start) for(int m=0;m<8;m++){
                        I diff=w[m]-old[i-start][m];
                        ub=max(ub,diff); lb=min(lb,diff);
                    }
                }
            }
        }
        I g=v[0][0];
        cout<<"sweep "<<it<<" max "<<ub<<" min "<<lb<<" dropped "<<drops<<" seed "<<old[seed-start][0]<<" "<<v[seed][0]<<" seconds "<<(omp_get_wtime()-begin)<<endl;
        if(it==proposals+ordinary) {
            ofstream target(name+".prices",ios::binary);
            target.write((const char*)old.data(),(total-start)*sizeof(Cost)); target.close(); assert(target);
            ofstream solution(name+".witness",ios::binary);
            solution.write((const char*)v.data(),total*sizeof(Cost)); solution.close(); assert(solution);
            cout<<"B "<<ub<<" S "<<S<<" reject "<<reject<<endl;
            return;
        }
        bool accel=it<=proposals;
        int scale=1;
        if(accel){
            I mx=0;
            #pragma omp parallel for reduction(max:mx)
            for(U i=start;i<total;i++){
                u[i]=v[i][0]-old[i-start][0]-g; mx=max(mx,abs(u[i]));
            }
            assert(mx<=2*S);
            if(mx<500000) { scale=1024; for(U i=start;i<total;i++)u[i]*=scale; }
            predict(u); std::copy(u.begin()+start,u.end(),copy.begin()); predict(u);
        }
        #pragma omp parallel for
        for(U i=start;i<total;i++){
            I c=accel?floor_div(14*copy[i-start]+59*u[i]+10*scale,20*scale):0;
            for(int m=0;m<8;m++){
                I z=v[i][m]-g+c; assert(abs(z)<=2*S);
                old[i-start][m]=z;
            }
        }
    }
}
int main(int argc,char** argv){
    assert(argc==5);
    int p=atoi(argv[1]),n=atoi(argv[2]); assert(p>=0&&p<=30&&n>=1&&n<=60);
    load_graph();
    if(string(argv[3])=="reject") solve<true>(p,n,argv[4]);
    else { assert(string(argv[3])=="all"); solve<false>(p,n,argv[4]); }
}
```

## audit.cpp

```cpp
// SPDX-License-Identifier: Apache-2.0
// Geometric verifier for the conditional upper certificate. Accepts arbitrary
// finite lists of row masks and intended moves. Does not need any of the
// rank, phase, exposure, symmetry selection or scalar proposal algorithms.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using I=int64_t;
using U=uint32_t;
constexpr I scale=1000000000;
using Price=array<I,8>;
template<class T> void input(ifstream &f,T *v,size_t n){
    f.read(reinterpret_cast<char*>(v),n*sizeof(T));
    assert(f);
}
U next32(ifstream& f){U n;input(f,&n,1);return n;}
template<class T> vector<T> load(string file,size_t n){
    ifstream f(file,ios::binary); assert(f);
    vector<T> v(n); input(f,v.data(),n); assert(f.peek()==EOF); return v;
}
template<int N> struct Word {
    uint8_t rows[N];
    int8_t aux[3];
    bool occupied(int cell) const {
        return cell>=0 && cell<5*N && (rows[cell%N] & (1<<(cell/N)));
    }
    int sources(int cell,int mask) const{
        auto present=[&](int pos){
            bool ok=occupied(pos);
            if(pos>=0) for(int k=0;k<3;++k) ok |= bool(mask&(1<<k)) && aux[k]==pos;
            return int(ok);
        };
        int row=cell%N,base=cell-row;
        return present(cell-N)+present(cell+N)+present(base+(row+1)%N)+present(base+(row+N-1)%N);
    }
};
template<int N> void check(ifstream& data,const string& prefix,bool censor,I B) {
    static_assert(sizeof(Word<N>)==N+3 && sizeof(Price)==64);
    U total=next32(data),start=next32(data),seed=next32(data);
    assert(0<start && start<=seed && seed<total && total<(1U<<26));
    assert(B>0 && B<scale);
    const auto words=load<Word<N>>("labels.bin",total);
    const auto V=load<Price>(prefix+".prices",total-start);
    const auto W=load<Price>(prefix+".witness",total);
    ifstream frames("frames.bin",ios::binary); assert(frames);
    // The clock types, their multiplicities and transfer tables are untrusted.
    data.seekg(2*8*2322*4,ios::cur); assert(data);
    const auto& init=words[seed];
    assert(init.rows[0]==31);
    for(int j=1;j<N;j++) assert(init.rows[j]==0);
    I minV=2*scale,maxV=-2*scale,maxDelta=-4*scale;
    for(U i=0;i<total;i++) {
        const auto& w=words[i];
        assert(w.rows[0]&1);
        for(auto b:w.rows) assert(b<32);
        for(int k=0;k<3;k++){
            int a=w.aux[k];
            if(a==-1) continue;
            assert(a>=N && a<5*N && !w.occupied(a));
            for(int j=0;j<k;j++) assert(w.aux[j]!=a);
        }
        for(int m=0;m<8;m++){
            I x=W[i][m]; assert(-2*scale<=x && x<=2*scale);
            if(i<start) continue;
            I y=V[i-start][m]; assert(-2*scale<=y && y<=2*scale);
            assert(x-y<=B);
            minV=min(minV,y); maxV=max(maxV,y); maxDelta=max(maxDelta,x-y);
        }
    }
    cout<<"N "<<N<<" words "<<total<<" states "<<8ULL*total<<" starts "<<8ULL*(total-start)
        <<" seed "<<seed<<" Vmin "<<minV<<" Vmax "<<maxV<<" maxDelta "<<maxDelta<<endl;
    assert(maxDelta==B);
    uint64_t entries=0,skipped=0;
    I least=INT64_MAX;
    for(U first=0;first<total;){
        assert(next32(data)==first);
        const U n=next32(data),count=next32(data);
        assert(n>0 && n<=24000 && n<=total-first && n<=count && count<=96*n);
        vector<uint8_t> len(n),site(count),frame(count);
        vector<U> target(count),offset(n+1,0);
        data.seekg(n,ios::cur);
        input(data,len.data(),n);
        data.seekg(4*n,ios::cur);
        input(data,target.data(),count);
        data.seekg(2*count,ios::cur); assert(data);
        input(frames,site.data(),count); input(frames,frame.data(),count);
        for(U h=0;h<n;h++){
            assert(0<len[h] && len[h]<=96);
            offset[h+1]=offset[h]+len[h];
        }
        assert(offset.back()==count);
        #pragma omp parallel for schedule(static) reduction(min:least) reduction(+:skipped)
        for(U h=0;h<n;h++) {
            const U i=first+h;
            const auto& w=words[i];
            const auto& cur=W[i];
            bool seen[6*N]={};
            Price gains{};
            int advances=0;
            for(U z=offset[h];z<offset[h+1];z++){
                int code=site[z]; assert(code<6*N && !seen[code]); seen[code]=true;
                int cell=code-N,row=code%N;
                bool east=(code<N);
                if(east) {
                    assert(w.rows[row]&1); advances++;
                } else {
                    assert(!w.occupied(cell));
                    for(int k=0;k<3;k++) assert(w.aux[k]!=cell);
                }
                U dst=target[z];
                assert(dst<total && (east ? dst>=start : dst<first));
                const auto& y=words[dst];
                assert(frame[z]<2*N);
                int sign=frame[z]%2?-1:1, zero=frame[z]/2+(east?row:0);
                auto maprow=[&](int r){return (zero+sign*r+N)%N;};
                auto supplied=[&](int r)->unsigned{
                    // Source coordinates. At an advance only the chosen leader gains lag 0.
                    if(east) return (unsigned(w.rows[r])<<1) | unsigned(r==row);
                    return w.rows[r] | (r==row ? (1u<<(cell/N)) : 0u);
                };
                for(int r=0;r<N;r++) assert((y.rows[r] & ~supplied(maprow(r)))==0);
                int ready=0,carry[3]={};
                for(int k=0;k<3;k++){
                    int a=y.aux[k]; if(a<0) continue;
                    int sourceRow=maprow(a%N),lag=a/N;
                    if(supplied(sourceRow)&(1u<<lag)) ready|=1<<k;
                    else for(int j=0;j<3;j++){
                        int src=w.aux[j];
                        if(src>=0 && src%N==sourceRow && src/N+int(east)==lag) carry[j]|=1<<k;
                    }
                }
                const auto& future=east?V[dst-start]:W[dst];
                // Count independently, using physical adjacent cells rather than stored rates.
                int base=east?1:w.sources(cell,0);
                int bonus[3];
                for(int k=0;k<3;k++) bonus[k]=east?0:w.sources(cell,1<<k)-base;
                for(int m=0;m<8;m++){
                    int r=base,mask=ready;
                    for(int k=0;k<3;k++) if(m&(1<<k)){r+=bonus[k];mask|=carry[k];}
                    assert(r>=0 && r<=4);
                    I q=cur[m]-future[mask];
                    if(censor && !east && q<0) skipped+=r;
                    else gains[m]+=r*q;
                }
            }
            assert(advances>=1);
            for(int m=0;m<8;m++){
                for(int k=0;k<3;k++) if(w.aux[k]>=0 && !(m&(1<<k))){
                    int r=w.sources(w.aux[k],m);
                    I q=cur[m]-cur[m|(1<<k)];
                    if(censor && q<0) skipped+=r;
                    else gains[m]+=r*q;
                }
                // At most 99 groups, four arrows each, price gap at most 4*10^9.
                assert(gains[m]>=scale);
                least=min(least,gains[m]-scale);
            }
        }
        entries+=count; first+=n;
    }
    // seekg past the end of a truncated final kind table is harmless, but reject it.
    auto end=data.tellg(); data.seekg(0,ios::end);
    assert(end==data.tellg() && frames.peek()==EOF);
    cout<<"PASS slots "<<entries<<" minSlack "<<least<<" skipped "<<skipped
        <<" B "<<B<<" S "<<scale<<" seedV "<<V[seed-start][0]<<" seedW "<<W[seed][0]<<endl;
}
int main(int argc,char** argv) {
    static_assert(endian::native==endian::little);
    assert(argc==3);
    string prefix=argv[1]; assert(prefix=="all" || prefix=="reject");
    ifstream data("graph.bin",ios::binary);assert(data);
    U N=next32(data); assert(N==13 || N==14);
    I B=stoll(argv[2]);
    if(N==13) check<13>(data,prefix,prefix=="reject",B);
    else check<14>(data,prefix,prefix=="reject",B);
}
```

## replay.sh

```bash
#!/usr/bin/env bash
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")" && pwd)
case "${1:-}" in
  13) mode=all; proposal=7; final=2; bound=434809561 ;;
  14) mode=reject; proposal=8; final=4; bound=433682912 ;;
  *) echo 'Usage: bash replay.sh 13|14' >&2; exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
python="${PYTHON:-python3}"
python=$(command -v "$python")
"$python" -IB -c 'import sys,numpy as np; print(sys.version, np.__version__, flush=True)'
g++ --version | head -n 1
sha256sum "$src"/{graph.py,price.cpp,audit.cpp,replay.sh}
work=$(mktemp -d "${TMPDIR:-/tmp}/eden-proof.XXXXXXXXXX")
trap 'rm -f -- "$work"/{graph.bin,frames.bin,labels.bin,all.prices,all.witness,reject.prices,reject.witness,price,audit}; rmdir -- "$work"' EXIT
cd "$work"
g++ -std=c++20 -O3 -Wall -Wextra -march=native -fopenmp "$src/price.cpp" -o price
g++ -std=c++20 -O3 -Wall -Wextra -march=native -fopenmp "$src/audit.cpp" -o audit
"$python" -IBu "$src/graph.py" "$1"
./price "$proposal" "$final" "$mode" "$mode"
./audit "$mode" "$bound"
sha256sum graph.bin labels.bin frames.bin "$mode.prices" "$mode.witness"
```

## Eden.lean

```lean
import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
# Clock certificates with selective internal arrivals

This file proves the abstract implications of a finite certificate. An element
of the outgoing finite set denotes one active source-direction pair. Distinct
arrows to the same target are distinct elements. The concrete geometric
witnesses and integer inequalities are checked separately in audit.cpp.
The first-step recursion and the reflected block estimate are inputs.
-/
set_option autoImplicit false
noncomputable section
open Finset

namespace Eden

variable {α ι : Type}

/-- Ignoring adverse internal arrows realizes exactly the positive-part term.
    The advance terms are never clipped. -/
theorem retain_favourable (arrows : Finset ι) (east : ι → Bool) (g : ι → ℝ) :
    (∑ e ∈ arrows.filter (fun e => east e = true ∨ 0 ≤ g e), g e) =
      ∑ e ∈ arrows, if east e then g e else max (g e) 0 := by
  rw [Finset.sum_filter]
  refine Finset.sum_congr rfl ?_
  intro e _
  by_cases he : east e = true
  · simp [he]
  · by_cases h : 0 ≤ g e
    · simp [he, h]
    · simp [he, h, max_eq_right (le_of_not_ge h)]

structure Plan (α ι : Type) where
  active : α → Finset ι
  east : α → ι → Bool
  dest : α → ι → α
  rank : α → ℕ
  entry : α → Prop
  live : ∀ s, (active s).Nonempty
  order : ∀ s, ∀ e ∈ active s, if east s e then entry (dest s e)
          else rank (dest s e) < rank s

def after (p : Plan α ι) (V W : α → ℝ) (s : α) (e : ι) : ℝ :=
  if p.east s e then V (p.dest s e) else W (p.dest s e)

/-- E n s is the expected *unscaled* time for n more advances, starting at s.
    Multiplying the first-step equation by the number of active clocks avoids
    division. The target of an internal arrow has a smaller rank. -/
def FirstStep (p : Plan α ι) (E : ℕ → α → ℝ) : Prop :=
  (∀ s, E 0 s = 0) ∧ ∀ (n : ℕ) (s : α),
    ((p.active s).card : ℝ) * E (n+1) s =
      1 + ∑ e ∈ p.active s, after p (E n) (E (n+1)) s e

structure Prices (p : Plan α ι) (S B low : ℝ) (V W : α → ℝ) : Prop where
  scale : 0 < S
  floor : ∀ s, p.entry s → low ≤ V s
  step : ∀ s, p.entry s → W s - V s ≤ B
  gain : ∀ s, S ≤ ∑ e ∈ p.active s, (W s - after p V W s e)

private theorem sum_step (a : Finset ι) (ha : a.Nonempty) (S y w c : ℝ)
    (z u : ι → ℝ) (hrec : (a.card : ℝ) * y = 1 + ∑ e ∈ a, z e)
    (hgain : S ≤ ∑ e ∈ a, (w - u e))
    (hnext : ∀ e ∈ a, S * z e ≤ c + u e) :
    S * y ≤ c + w := by
  have hsum := Finset.sum_le_sum hnext
  rw [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul] at hsum
  rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul] at hgain
  have hpos : (0:ℝ) < a.card := by exact_mod_cast Finset.card_pos.mpr ha
  apply le_of_mul_le_mul_left _ hpos
  calc
    (a.card:ℝ) * (S * y) = S * ((a.card:ℝ) * y) := by ring
    _ = S * (1 + ∑ e ∈ a, z e) := by rw [hrec]
    _ ≤ (a.card:ℝ) * (c + w) := by linarith

/-- Expected cost for any number of advances, with one boundary term. -/
theorem horizon {p : Plan α ι} {S B low : ℝ} {V W : α → ℝ} {E : ℕ → α → ℝ}
    (price : Prices p S B low V W) (clock : FirstStep p E)
    (n : ℕ) (s : α) (hs : p.entry s) :
    S * E n s ≤ (n:ℝ)*B + V s - low := by
  induction n generalizing s with
  | zero =>
    simp only [clock.1 s, mul_zero, Nat.cast_zero, zero_mul, zero_add]
    exact sub_nonneg.mpr (price.floor s hs)
  | succ n ih =>
    have aux : ∀ (k : ℕ) (x : α), p.rank x = k →
        S * E (n+1) x ≤ ((n:ℝ)*B - low) + W x := by
      intro k
      induction k using Nat.strong_induction_on with
      | h k smaller =>
        intro x hx
        apply sum_step (p.active x) (p.live x) S _ _ _ _ _ (clock.2 n x) (price.gain x)
        intro e he
        have h := p.order x e he
        unfold after
        split
        · rename_i ha
          rw [if_pos ha] at h
          linarith [ih _ h]
        · rename_i ha
          rw [if_neg ha] at h
          exact smaller _ (hx ▸ h) _ rfl
    rw [Nat.cast_succ]
    linarith [aux _ s rfl, price.step s hs]


/-- One block has finitely many possible vertical displacements, each
    bounded in absolute value by H. Time need not be independent of height. -/
structure Walk (H : ℝ) where
  support : Finset ℤ
  weight : ℤ → ℝ
  positive : 0 < H
  nonneg : ∀ y ∈ support, 0 ≤ weight y
  mass : ∑ y ∈ support, weight y = 1
  bound : ∀ y ∈ support, |(y:ℝ)| ≤ H

/-- Expected absolute final height after k independent fresh blocks from x.
    An independent symmetric sign reflects each displacement. -/
def height {H : ℝ} (w : Walk H) : ℕ → ℝ → ℝ
  | 0, x => |x|
  | k+1, x => ∑ y ∈ w.support, w.weight y *
      ((height w k (x+y) + height w k (x-y))/2)

theorem quadratic {H : ℝ} (w : Walk H) (a : ℝ) (k : ℕ) (x : ℝ) :
    2*a*height w k x ≤ x^2 + (k:ℝ)*H^2 + a^2 := by
  induction k generalizing x with
  | zero =>
    rw [height, Nat.cast_zero]
    nlinarith [sq_nonneg (|x| - a), sq_abs x]
  | succ k ih =>
    rw [height, Finset.mul_sum]
    calc
      _ ≤ ∑ y ∈ w.support, w.weight y * (x^2 + ((k+1:ℕ):ℝ)*H^2 + a^2) := by
        refine Finset.sum_le_sum ?_
        intro y hy
        have hb := w.bound y hy
        have hs : (y:ℝ)^2 ≤ H^2 := by
          nlinarith [sq_abs (y:ℝ), abs_nonneg (y:ℝ)]
        rw [mul_left_comm, Nat.cast_succ]
        apply mul_le_mul_of_nonneg_left _ (w.nonneg y hy)
        linarith [ih (x+y), ih (x-y)]
      _ = _ := by rw [← Finset.sum_mul, w.mass, one_mul]

theorem square_blocks {H : ℝ} (w : Walk H) (t : ℕ) (ht : 0 < t) :
    height w (t^2) 0 ≤ (t:ℝ)*H := by
  have hp := w.positive
  have h := quadratic w ((t:ℝ)*H) (t^2) 0
  rw [Nat.cast_pow] at h
  apply le_of_mul_le_mul_left _ (show 0 < 2 * ((t:ℝ)*H) by positivity)
  linarith

/-- Reflected blocks of n+4 columns are repeated t² times. The final vertical
    correction has mean at most t H(n). This is the probabilistic input. -/
def ReflectedBlocks (μ : ℝ) (E : ℕ → α → ℝ) (seed : α) (H : ℕ → ℝ) : Prop :=
  ∀ n t : ℕ, 0 < n → 0 < t →
    μ * ((t:ℝ)^2 * ((n:ℝ)+4)) ≤ (t:ℝ)^2 * (4 + E n seed) + (t:ℝ) * H n

/-- A diagonal choice of two natural numbers eliminates both error terms,
    with no numerical rounding or assumption on convergence of prices. -/
theorem axial_bound {p : Plan α ι} {S B low μ : ℝ} {V W : α → ℝ}
    {E : ℕ → α → ℝ} {seed : α} {H : ℕ → ℝ}
    (price : Prices p S B low V W) (clock : FirstStep p E)
    (hs : p.entry seed) (block : ReflectedBlocks μ E seed H) :
    μ ≤ B / S := by
  have hS := price.scale
  rw [le_div_iff₀ hS]
  by_contra! h
  have hd : 0 < μ*S - B := sub_pos.mpr h
  obtain ⟨n, hn⟩ := exists_nat_gt (max 0 ((5*S + V seed - low - 4*μ*S)/(μ*S-B)))
  have hn0 : 0 < n := by exact_mod_cast (lt_of_le_of_lt (le_max_left _ _) hn : (0:ℝ) < n)
  have hn' := (div_lt_iff₀ hd).mp (lt_of_le_of_lt (le_max_right _ _) hn)
  obtain ⟨t, ht⟩ := exists_nat_gt (max 0 (H n))
  have ht0 : (0:ℝ) < t := lt_of_le_of_lt (le_max_left _ _) ht
  have htN : 0 < t := by exact_mod_cast ht0
  have htail := mul_le_mul_of_nonneg_left
    (le_trans (le_max_right _ _) ht.le : H n ≤ (t:ℝ)) ht0.le
  have hB := block n t hn0 htN
  have hcut : μ * ((n:ℝ)+4) ≤ 5 + E n seed := by
    apply le_of_mul_le_mul_left _ (pow_pos ht0 2)
    linarith
  have he := horizon price clock n seed hs
  have hmul := mul_le_mul_of_nonneg_left hcut hS.le
  linarith


/-- The remaining input for the lattice is a finite-block comparison, with
    the exact mean return distance. No asymptotic error estimate is assumed. -/
def Coupling (μ : ℝ) (E : ℕ → α → ℝ) (seed : α) (H : ℕ → ℝ)
    (walk : ∀ n, Walk (H n)) : Prop :=
  ∀ n k : ℕ, 0 < n → 0 < k →
    μ * ((k:ℝ) * ((n:ℝ)+4)) ≤
      (k:ℝ) * (4 + E n seed) + height (walk n) k 0

theorem certificate {p : Plan α ι} {S B low μ : ℝ} {V W : α → ℝ}
    {E : ℕ → α → ℝ} {seed : α} {H : ℕ → ℝ} {walk : ∀ n, Walk (H n)}
    (price : Prices p S B low V W) (clock : FirstStep p E)
    (hs : p.entry seed) (h : Coupling μ E seed H walk) :
    μ ≤ B / S := by
  apply axial_bound price clock hs (H := H)
  intro n t hn ht
  have h' := h n (t^2) hn (pow_pos ht 2)
  rw [Nat.cast_pow] at h'
  exact le_trans h' (add_le_add_right (square_blocks (walk n) t ht) _)

/-- Exact comparison with the conditional endpoint proposed in PR 540
    and the primary endpoint of PR 559. -/
theorem strict_gain :
    (433682912:ℝ)/1000000000 < 434809561/1000000000 ∧
    (434809561:ℝ)/1000000000 < 983429442953/2261000000000 ∧
    (983429442953:ℝ)/2261000000000 < 434953314/1000000000 := by
  norm_num

end Eden

#print axioms Eden.retain_favourable
#print axioms Eden.horizon
#print axioms Eden.square_blocks
#print axioms Eden.certificate
#print axioms Eden.strict_gain
```

## check-lean.sh

```bash
#!/usr/bin/env bash
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")" && pwd)
cd "${1:?Pass the path to the pinned biology checkout containing .lake}"
test "$(cat lean-toolchain)" = leanprover/lean4:v4.33.1
test "$(git -C .lake/packages/mathlib rev-parse HEAD)" = 0df444a360eaa60ab8c11dca51a86af692955474
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-4}"
lean --version
sha256sum "$src/Eden.lean"
out=$(mktemp -d "$PWD/.lake/eden-check.XXXXXXXX")
export LEAN_PATH="$out:$(lake env printenv LEAN_PATH)"
lean -DwarningAsError=true -DautoImplicit=false -DrelaxedAutoImplicit=false \
    -R "$src" -o "$out/Eden.olean" "$src/Eden.lean" | tee "$out/axioms.log"
python3 - "$out/axioms.log" <<'PY'
import re, sys
from pathlib import Path
reports = re.findall(r"'Eden\.(\w+)' depends on axioms: \[([^\]]*)\]", Path(sys.argv[1]).read_text())
assert {n for n,_ in reports} == {"retain_favourable", "horizon", "square_blocks", "certificate", "strict_gain"}
for theorem, axioms in reports:
    assert set(axioms.split(", ")) <= {"propext","Classical.choice","Quot.sound"}, theorem
print("Axiom audit passed")
PY
leanchecker -v --fresh Eden
echo "Fresh kernel replay passed"
```
