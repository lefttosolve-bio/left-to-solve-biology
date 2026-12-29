# SPDX-License-Identifier: Apache-2.0
"""Private mathematical experiment. Modified from Anton Standrik's
Left to Solve biology PR 559 at c2543bc19aeba5104256a92929b5cdf5a74b3951.
The original program's credits follow. Changes in this version include
a two-row lookahead for retaining boundary sites in phase O.
This 13-row run preserves the other phase rules and the original packing.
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

N = 13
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
MODES = (7, 16, 8, 10)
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
        # rows at the cutoff or beyond. Both orientations are allowed.
        basic = (np.minimum(a,b)>=d-1)&(np.maximum(a,b)>=d)
        left, right = np.roll(h,2,axis=0), np.roll(h,-2,axis=0)
        p1 = (a==1)&(b>=d)&(right>=d)
        p2 = (b==1)&(a>=d)&(left>=d)
        return basic | p1 | p2
    if mode==7:return (a>=d)&(b>=d)
    if mode==8:return (np.minimum(a,b)>=d-1)&(np.maximum(a,b)>=d)
    if mode==10:return (a>=d)|(b>=d)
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
        assert np.all((before==-1)|((before&(2**25-1))==expected))
        self.ids[k]=val


def enumerate_phase(p, start, tags):
    table = Sparse(sizes[p])
    pieces = {}
    for i in range(0, sizes[p], 160000):
        a = np.arange(i, min(i+160000, sizes[p]), dtype=np.int32)
        x = words(p, a)
        rim_ok=np.all((x!=1)|exposed(p,x),axis=0)
        a=a[rim_ok]
        x=x[:,rim_ok]
        footprint=np.minimum(MINIMA[p][x],CAP[p])
        a=a[possible(p,x)&(charge(footprint)<=BUDGET)]
        table.mark(a)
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
        for level in np.unique(r):
            pieces.setdefault(int(level), []).append(a[r == level])
    table.finish()
    batches = []
    for level in sorted(pieces, reverse=True):
        group = np.concatenate(pieces.pop(level))
        for i in range(0, len(group), 24000):
            a = group[i:i+24000]
            ids = np.arange(start, start+len(a), dtype=np.int32)
            x = words(p, a)
            base = restore(p, np.array(masks[p],np.int8)[x])
            hidden, _, _ = memory(p,x,base)
            assert np.all((hidden>=-1)&(hidden<5*N))
            tags[start:start+len(a)] = hidden.T
            for cols, alt, anchor, sign in variants(p, x):
                frame=2*anchor+int(sign<0)
                assert frame<2*N and ids.max()<2**25
                table.assign(alt,ids[cols]+(frame<<25),ids[cols])
            batches.append((start, a))
            start += len(a)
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
    extra = np.empty(needed,np.uint8)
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
            idx = encoded & (2**25-1)
            pos = tags.take(idx,axis=0,mode="clip").T.astype(np.int32)
            frame = encoded>>25
            delta = 1-2*(frame&1)
            mapped = ((pos%N-(frame>>1))*delta)%N
            if dest==M:
                mapped = (anchor+sign*mapped)%N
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
            assert idx.max() < 2**25
            kind = CODE[origin[0]+5*origin[1]+25*origin[2], rate[slot,j,c]]
            assert kind.min()>=0 and idx.max()<2**24
            out[pos0]=(idx.astype(np.uint32)<<8)|(kind&255).astype(np.uint32)
            extra[pos0]=(kind>>8).astype(np.uint8)

    return start,count.astype(np.int8),unique.astype(np.int8),rec,out,extra


def graph():
    tables, groups = {}, {}
    total = 0
    tags = np.empty((min(sum(sizes),1<<24),3),np.int8)
    for p in (M, T, O, G):
        tables[p], groups[p], total = enumerate_phase(p, total, tags)
        print("phase", p, "cumulative states", total, flush=True)
    assert total < 2**24
    min_advance = groups[O][0][0]
    end_m = groups[T][0][0]
    data = []
    pool = None
    for p in (M, T, O, G):
        for start, a in groups.pop(p):
            item = block(p, start, a, tables, pool, tags)
            if p==O or p==G:
                assert int(item[-2].min())//256>=end_m
            # All gather indices are in range even with flag 7.
            assert int(item[-2].max())//256 < total
            # Extra control digits are in 0..9. Pack consecutive pairs,
            # padding only at the end of a block with odd length.
            high=item[-1]
            assert int(high.max())<=9
            half=high[::2].copy()
            half[:len(high)//2] |= high[1::2]<<4
            data.append(item[:-1]+(half,))

        print("phase", p, "cumulative targets", sum(len(a[-2]) for a in data), flush=True)
        if p == T:
            del tables[M]

    assert tables[G][0] >= 0  # initial leader with all other rows empty
    x = words(G, np.zeros(1, np.int32))
    assert restore(G, np.array(masks[G], np.int8)[x])[:, 0].tolist() == [31]+[0]*(N-1)
    assert total>0
    return data, total, min_advance, end_m


def upper_bound():
    if not __debug__:
        raise RuntimeError("Run without -O to retain certificate checks")
    data, total, min_advance, end_m = graph()
    print("states", total, "total entries", sum(len(a[-2]) for a in data),
          "max rate",max(int(a[1].max()) for a in data),flush=True)
    v = np.zeros((total,8),np.int32)
    flat = v.ravel()
    # Changes after #5393: seven proposal steps plus two ordinary steps.
    # Scratch is dead after phase T. Use its first total positions
    # for one ordinary value per word, the rest for start prices only.
    scratch=v[:end_m].reshape(-1)
    if N<12:
        scratch=np.empty(2*total-min_advance,np.int32)
    assert len(scratch)>=2*total-min_advance
    u=scratch[:total]
    backup=scratch[total:2*total-min_advance]
    qrate=(RATES[0]+RATES[7]).astype(np.int64)
    def predict():
        # Scalar policy with half weights for auxiliary sources.
        # This is used to propose V only.
        for start,d,lengths,rec,out,extra in data:
            high=np.empty(len(out),np.uint8)
            high[::2]=extra&15
            high[1::2]=extra[:len(out)//2]>>4
            key=((out&255)+(high.astype(np.uint32)<<8)).astype(np.intp)
            factors=qrate.take(key,mode="clip")
            values=u.take((out>>8).astype(np.intp),mode="clip")
            costs=values*factors
            at=lengths.cumsum(dtype=np.int32)-lengths
            num=np.add.reduceat(costs,at,dtype=np.int64)
            den=np.add.reduceat(factors,at,dtype=np.int64)
            assert den.min()>0 and den.max()<=216
            prediction=(num+den//2)//den
            assert prediction.min()>=-2*S and prediction.max()<=2*S
            u[start:start+len(d)]=prediction
        z=int(u[0])
        assert int(u.min())-z>=-2*S and int(u.max())-z<=2*S
        u[:]-=z
    schedule = [1]*7+[0]*2
    for step,relax in enumerate(schedule,1):
        upper = -100*S
        for start, d, lengths, rec, out, extra in data:
            offset = lengths.cumsum(dtype=np.int32)-lengths
            enter=[((rec>>(6*k))&7).astype(np.int32) for k in range(3)]
            leave=[((rec>>(6*k+3))&7).astype(np.int32) for k in range(3)]
            cross=[((rec>>(18+k))&1).astype(np.int32) for k in range(3)]
            target=((out>>8)<<3).astype(np.intp)
            high=np.empty(len(out),np.uint8)
            high[::2]=extra&15
            high[1::2]=extra[:len(out)//2]>>4
            key=((out&255)+(high.astype(np.uint32)<<8)).astype(np.intp)
            assert int(key.max())<2322
            def price(m):
                ix=target+FLAGS[m].take(key,mode="clip")
                z=flat.take(ix,mode="clip").astype(np.int64)
                z*=RATES[m].take(key,mode="clip")
                return S+np.add.reduceat(z,offset,dtype=np.int64)
            # Every fill adds a bit. Evaluate masks in decreasing order.
            new=np.empty((len(d),8),np.int64)
            for m in range(7,-1,-1):
                cost=price(m)
                degrees=d.astype(np.int32)
                for k in range(3):
                    if m&(1<<k):
                        degrees+=leave[k]
                    else:
                        mult=enter[k].copy()
                        for j in range(3):
                            if m&(1<<j):
                                mult+=cross[j+k-1]
                        degrees+=mult
                        cost+=mult*new[:,m|(1<<k)]
                # d>=1 counts ordinary arrows including every advance.
                new[:,m]=(cost+degrees-1)//degrees
            z0=new[:,0]
            old = v[start:start+len(d)]
            if start >= min_advance:
                upper = max(upper,int((new-old).max()))
            else:
                assert start+len(d) <= min_advance
            assert new.min()>=-2*S and new.max()<=2*S
            if start==0:
                shift = int(z0[0])
            if relax and start>=min_advance:
                residual = z0-old[:,0]-shift
                assert int(residual.min())>=-2*S and int(residual.max())<=2*S
                u[start:start+len(d)] = residual
            old[:] = new
        if relax:
            print("sweep",step,upper,"proposal",flush=True)
        else:
            print("sweep",step,upper,"range",int(v.min()),int(v.max()),
                  "advance minimum",int(v[min_advance:].min()),flush=True)
        if relax:
            size=int(np.abs(u[min_advance:]).max())
            scale=1024 if size<500000 else 1
            if scale>1:
                u[min_advance:]*=scale
            predict()
            backup[:]=u[min_advance:]
            predict()
            for start in range(min_advance,total,48000):
                i=start-min_advance
                zone=v[start:start+48000]
                corr=14*backup[i:i+len(zone)].astype(np.int64)
                corr+=59*u[start:start+len(zone)].astype(np.int64)
                proposed=zone.astype(np.int64)-shift+((corr+10*scale)//(20*scale))[:,None]
                assert int(proposed.min())>=-2*S and int(proposed.max())<=2*S
                zone[:]=proposed
            v[:min_advance]=0
        else:
            assert int(v.min())-shift >= -2*S and int(v.max())-shift <= 2*S
            v-=shift
        assert v.min()>=-2*S and v.max()<=2*S
    return upper


if __name__ == "__main__":
    bound = upper_bound()
    print('{"interval":["0.30","%d/%d"]}' % (bound,S))
