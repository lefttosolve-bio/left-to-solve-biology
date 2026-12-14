# SPDX-License-Identifier: Apache-2.0
"""13-row replay for mrcoven94-3, modified by @mrcoven94 with Codex.
Adapts @s-d-h desk #7882 (83c092b45a5357e05ff725262d91159ae5f43acb)
and @astandrik PR #559 (c2543bc19aeba5104256a92929b5cdf5a74b3951).
Use phase- and fragmentation-dependent retention, a split scan, bit-plane
transitions, canonical subset checks, local codebooks and a revised order.
Memory revision: verify lossless compressed address and control streams,
share expiring M prices with T, and use 64-address sparse rank pages.
Earlier change notices and credits follow.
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
if not __debug__:
    raise SystemExit(1)
from fractions import Fraction
import json
from time import monotonic_ns
t0=monotonic_ns()
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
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
LIMIT = (0,2,1,3)
BROAD = (1,2,2,3)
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
    h=np.minimum(MINIMA[p][x],d)
    a,b=np.roll(h,1,axis=0),np.roll(h,-1,axis=0)
    q=charge(h)
    outer=(a==d)|(b==d)
    inner=np.minimum(a,b)
    if p==M:
        return outer & ((inner>=1)|(q<=LIMIT[M]))
    budget=LIMIT[p]
    far=((a==d)&(np.roll(h,2,0)==d))|((b==d)&(np.roll(h,-2,0)==d))
    return outer & ((q<=BROAD[p])|((q<=budget+1)&far)|((q<=budget+2)&(inner>=d-1))|(inner==d))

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
        self.mask=np.zeros((size+63)//64,np.uint64)
        self.size=size

    def mark(self,a):
        bits=np.uint64(1)<<np.asarray(a&63,dtype=np.uint64)
        np.bitwise_or.at(self.mask,a>>6,bits)

    def finish(self):
        cnt=np.bitwise_count(self.mask)
        self.start=cnt.cumsum(dtype=np.int32)
        total=int(self.start[-1])
        self.start-=cnt
        self.ids=np.full(total,-1,np.int32)

    def ranks(self,a):
        page=a>>6
        b=self.mask[page]
        bit=np.uint64(1)<<np.asarray(a&63,dtype=np.uint64)
        assert np.all(b&bit)
        return self.start[page]+np.bitwise_count(b&(bit-1))

    def __getitem__(self,a):
        return self.ids[self.ranks(a)]

    def assign(self,a,val,expected):
        k=self.ranks(a)
        before=self.ids[k]
        assert np.all((before==-1)|((before&(2**25-1))==expected))
        self.ids[k]=val


# Pre-screen products of two lists of digit strings. Only the final
# closure and lift tests are needed for validity. This just saves time.
def candidates(p):
    if p == M:
        ranges = [(0,M_BASE,5**6),(M_BASE,sizes[M],6**5)]
    elif p == O:
        ranges = [(0,M_BASE,5**6),(M_BASE,sizes[O],5**5)]
    elif p == G:
        ranges = [(0,sizes[G],4**6)]
    else:
        ranges = [(i*4**(N-2),(i+1)*4**(N-2),4**6) for i in range(N-3)]
        mid=(T_SIZE+T_FAR)//2
        ranges.extend([(T_FAR,mid,4**6),(mid,T_SIZE,4**6)])

    def half(base,seq,vary):
        x=words(p,seq)
        h=MINIMA[p][x]
        a,b=np.roll(h,1,0),np.roll(h,-1,0)
        d=CAP[p]
        reject=(x==1)&(np.maximum(a,b)<d)
        if p==M:
            reject |= ((x==5)&~marked_neighbors(x))
            reject |= (x==3)&(a>0)&(b>0)
        if p==O:
            reject |= (x==4)&(a<=2)&(b<=2)
            reject |= (x==3)&(a>=2)&(b>=2)&(np.maximum(a,b)>2)
        inner=vary & np.roll(vary,1) & np.roll(vary,-1)
        keep=~reject[inner].any(0)
        flags=[h<=j for j in range(d)]+[x==1]
        if p==M: flags.extend([x==4,x==5])
        if p==O: flags.extend([x==4,(x==3)|(x==5)])
        packed=[((ROW*vary)@z).astype(np.uint16)[keep] for z in flags]
        return (seq-base)[keep],packed

    for lo,hi,radix in ranges:
        first=np.arange(lo,lo+radix,dtype=np.int32)
        last=np.arange(lo,hi,radix,dtype=np.int32)
        varying=(words(p,first)!=words(p,first[:1])).any(1)
        a,la=half(lo,first,varying)
        b,lb=half(0,last,~varying)
        assert np.all(words(p,last)[varying]==words(p,first[:1])[varying])
        chunk=max(1,500000//len(a))
        for i in range(0,len(b),chunk):
            parts=[l | r[i:i+chunk,None] for l,r in zip(la,lb)]
            d=CAP[p]
            q=sum(get(CH,z) for z in parts[:d])
            h,inner=parts[d-1],parts[d-2]
            u=parts[0]
            rim=exposure(p,u,h,inner,q)
            ok=(q<=BUDGET)&((parts[d]&~rim)==0)
            if p==M:
                back,tag=parts[-2:]
                blank=ALL^(h|parts[d])
                ok &= (np.bitwise_count(u)>=3)
                ok &= (tag&~((L(back)&R(blank))|(L(blank)&R(back))))==0
                # Remove unbacked runs of lengths one and two here.
                bare=u&~back
                start=bare&~L(u)
                ok &= (start&~R(u))==0
                ok &= (L(start)&bare&~R(u))==0
            if p==O:
                filled,missing=parts[-2:]
                front=parts[1]
                ok &= front!=1
                ok &= (filled & both(h))==0
                ok &= (missing&~u&~nbr(front)&~both(h))==0
                ok &= (missing&R(missing)&~L(h)&~R(R(h)))==0
                if lo==M_BASE:
                    ok &= ((nbr(front)&nbr(ALL^h))&1)!=0
            row,col=np.nonzero(ok)
            if len(col):
                yield b[i+row]+a[col]


def mminimum(x,a):
    # The highest positional digits decide most comparisons immediately.
    low=a.copy()
    tag=x[1]==5
    for s in (1,-1):
        for j in range(N):
            if s==1 and j==0:continue
            ok=(x[j]==4)&(~tag|(x[(j+s)%N]==5))
            hi=x[(j-s)%N]
            next_=x[(j-2*s)%N]
            ix=np.flatnonzero(ok&((hi<x[-1])|((hi==x[-1])&(next_<=x[-2]))))
            if len(ix):
                y=x[(j+s*np.arange(N))[:,None]%N,ix]
                low[ix]=np.minimum(low[ix],m_address(y))
    return low

def enumerate_phase(p, start, tags):
    table = Sparse(sizes[p])
    pieces = {}
    for a in candidates(p):
        if not len(a):continue
        x = words(p, a)
        keep=possible(p,x)
        a=a[keep]
        x=x[:,keep]
        table.mark(a)
        low = a.copy()
        if p==M:
            low=mminimum(x,a)
        else:
            for cols, alt, anchor, sign in variants(p, x):
                low[cols] = np.minimum(low[cols], alt)
        a = a[a == low]
        z=words(p,a)
        val=np.array(weight[p],np.int16)
        # Reward improvements to the nearest known lags. The graph
        # builder checks the resulting block order arrow by arrow.
        height=np.minimum(MINIMA[p][z],CAP[p])
        r=(val[z]+24*(CAP[p]-height.astype(np.int16))).sum(0)
        # A move in M cannot reduce the leader count. Finish all words
        # with four or more before those with three, to allow T to reuse
        # the prices of an initial segment of M. Verify every edge below.
        if p==M:
            r+=2000*((height==0).sum(axis=0)>=4)
        for level in np.unique(r):
            pieces.setdefault(int(level), []).append(a[r == level])
    table.finish()
    batches = []
    for level in sorted(pieces, reverse=True):
        group = np.concatenate(pieces.pop(level))
        for i in range(0, len(group), 14000):
            a = group[i:i+14000]
            ids = np.arange(start, start+len(a), dtype=np.int32)
            x = words(p, a)
            base = restore(p, np.array(masks[p],np.int8)[x])
            hidden, _, _ = memory(p,x,base)
            assert np.all((hidden>=-1)&(hidden<5*N))
            tags[start:start+len(a)] = hidden.T
            needed_rows[start:start+len(a)] = planes(base).T
            for cols, alt, anchor, sign in variants(p, x):
                frame=2*anchor+int(sign<0)
                assert frame<2*N and ids.max()<2**25
                table.assign(alt,ids[cols]+(frame<<25),ids[cols])
            batches.append((start, a))
            start += len(a)
    return table, batches, start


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


# Row sets encoded in N bits. All rotations, reflections and positional sums
# used below are tables indexed by such sets.
ALL = (1<<N)-1
A = np.arange(ALL+1,dtype=np.uint16)
def L(x):
    return ((x<<1)&ALL)|(x>>(N-1))
def R(x):
    return (x>>1)|((x&1)<<(N-1))
def nbr(x):
    return L(x)|R(x)
def both(x):
    return L(x)&R(x)
def get(t,i):
    return t.take(i,mode='clip')
def planes(b):
    return np.array([ROW @ ((b>>j)&1) for j in range(5)],np.uint16)
ROW=1<<np.arange(N,dtype=np.int32)
sel=((A[:,None]&ROW)!=0).astype(np.int32)
def positions(k,start,end):
    return sel[:,start:end] @ (k**np.arange(end-start,dtype=np.int32))
BASE5=positions(5,1,N)
BASE6=positions(6,3,N)
BASE4=positions(4,1,N-1)
G4=positions(4,2,N-1)
T4=positions(4,4,N-2)
CH=np.maximum(np.bitwise_count(A&~L(A)).astype(np.int8)-1,0)
FIRST=sel.argmax(1).astype(np.int32)
# A frame 2a+e sends row i of the canonical state to (-1)^e (i-a).
ROWMAP=np.array([((1-2*(j%2))*(np.arange(N)-j//2))%N for j in range(2*N)],np.int32)
PULL=np.array([sel[:,row]@ROW for row in ROWMAP],np.uint16)
def pull(f,y):
    return get(PULL,f*(ALL+1)+y)
def digit(x,j):
    return ((x>>j)&1).astype(np.int32)

def exposure(p,u,h,inner,q):
    empty=h^ALL
    if p==M:
        rim=nbr(empty)&(~nbr(u)|np.where(q<=LIMIT[M],ALL,0).astype(np.uint16))
    else:
        budget=LIMIT[p]
        near=nbr(empty)
        far=L(empty&L(empty))|R(empty&R(empty))
        rim=both(empty)
        rim |= (near&~nbr(inner))*(q<=budget+2)
        rim |= far*(q<=budget+1)
        rim |= near*(q<=BROAD[p])
    return rim


def destination(p,y):
    # Compute an address from the arrival planes. All necessary sites
    # are checked independently against the canonical destination below.
    u,v,w,t,r=y
    a=u|v
    b=a|w
    c=b|t
    h=(u,a,b,c)[CAP[p]-1]
    inner=(u,a,b)[CAP[p]-2]
    q=get(CH,u)+get(CH,a)
    if p!=M:q+=get(CH,b)
    if p==G:q+=get(CH,c)
    empty=h^ALL
    rim=exposure(p,u,h,inner,q)
    frame=0
    if p==M:
        e=w&~a&rim
        end=ALL^(a|e)
        back=u&v
        one=v&~u
        tag=one&w&((L(end)&R(back))|(R(end)&L(back)))
        addr=get(BASE5,u)*3+get(BASE5,back)+2*get(BASE5,one)+get(BASE5,e)
        ix=np.flatnonzero(tag)
        if len(ix):
            j=get(FIRST,tag[ix])
            step=2*digit(L(back[ix]),j)-1
            anchor=(j-step)%N
            # pull a word with initial row anchor and step into the tagged codec
            f=2*((-anchor*step)%N)+(step<0)
            frame=np.zeros(len(u),np.int32)
            frame[ix]=f
            def m6(y):
                return get(BASE6,pull(f,y[ix]))
            addr[ix]=M_BASE+3*m6(u)+m6(back)+2*m6(one)+m6(e)+3*m6(tag)
        return addr,frame
    if p==O:
        one=v&~u
        two=w&~a
        e=t&~b&rim
        back=one&w&nbr(empty)
        opt=(nbr(one)&nbr(empty)&w&1)!=0
        def o5(base):
            return get(base,e)+2*get(base,two)+3*get(base,one)+get(base,back)
        addr=o5(BASE5)
        ix=np.flatnonzero(opt)
        if len(ix):
            left=addr[ix]%5
            right=addr[ix]//5**(N-2)
            k=np.where(left>=3,2*(left-3)+right,4+2*(right-3)+left)
            addr[ix]=M_BASE+k*5**(N-3)+(addr[ix]//5)%5**(N-3)
        return addr,frame
    if p==G:
        two=w&~a
        three=t&~b
        e=r&~c&rim
        back=two&t&((L(empty)&R(u))|(R(empty)&L(u)))
        def side(j):
            return 3*digit(two,j)+digit(back,j)+2*digit(three,j)+digit(e,j)
        l,rr=side(1),side(N-1)
        lead=5+((l>=3)&(rr<2)|(rr>=3)&(l<2))*digit(t,0)
        lead+=2*(((l==2)&(rr==0))|((l==0)&(rr==2)))*digit(r,0)
        return (codes[lead,l,rr]*4**(N-3)+3*get(G4,two)+2*get(G4,three)+get(G4,e)),frame
    # Phase T has a backed anchor at zero.
    one=v&~u
    two=w&~a
    e=t&~b&rim
    k=get(FIRST,u&np.uint16(ALL-1))
    near=(k==1)|(k==N-1)
    addr=3*get(BASE4,one)+2*get(BASE4,two)+get(BASE4,e)
    last=3*digit(one,N-1)+2*digit(two,N-1)+digit(e,N-1)
    addr+=(np.maximum(0,k-2)*4**(N-2)+last*get(powers[4],k-1))
    ix=np.flatnonzero(near)
    if len(ix):
        flip=k[ix]==N-1
        def fix(z):
            return pull(flip.astype(np.int32),z[ix])
        v,w,one,two,e,empty=map(fix,(v,w,one,two,e,empty))
        def ordinary(j):
            return 3*digit(one,j)+2*digit(two,j)+digit(e,j)
        def side(j,f,g):
            back=digit(v,j)
            trailing=digit(empty,f)
            lead=4+2*back+digit(w,j)*(1-back+back*trailing)
            flank=ordinary(f)+5*digit(one&w,f)*back*digit(empty,g)
            return T_CODE[lead,flank,ordinary(g)]
        left=side(0,N-1,N-2)
        right=side(1,2,3)
        key=(26*flip.astype(np.int32)+left)*58+right
        addr[ix]=T_FAR+key*T_REST+3*get(T4,one)+2*get(T4,two)+get(T4,e)
    return addr,frame

COMPOSE=np.zeros((2*N,2*N),np.int32)
for i in range(2*N):
    for j in range(2*N):
        target=ROWMAP[i,ROWMAP[j]]
        f,=np.flatnonzero((ROWMAP==target).all(1))
        COMPOSE[i,j]=f
LOCATION=np.full((2*N,5*N+1),-1,np.int32)
for j in range(5):
    LOCATION[:,j*N:(j+1)*N]=j*N+ROWMAP

def block(p, start, a, tables, tags):
    x = words(p, a)
    b = restore(p, np.array(masks[p], np.int8)[x])
    bp=planes(b)
    assert np.array_equal(bp.T,needed_rows[start:start+len(a)])
    # Slot zero advances. Other slots are indexed by 1 + target lag.
    rate = np.zeros((6,N,len(a)), np.int8)
    assert np.all(bp[0]&1)
    rate[0] = b & 1
    hidden, targets, access = memory(p,x,b)
    assert np.array_equal(hidden.T,tags[start:start+len(a)])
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
            y = bp.take(c,axis=1,mode='clip')
            if slot == 0:
                for r in range(4,0,-1):
                    y[r]=pull((2*((-j)%N)).astype(np.int32),y[r-1])
                y[0]=1
            else:
                y[slot-1] |= ROW[j].astype(np.uint16)
            addr,pre = destination(dest,y)
            assert addr.min()>=0 and addr.max()<sizes[dest]
            encoded=tables[dest][addr]
            assert encoded.min()>=0
            idx=encoded & (2**25-1)
            assert idx.max()<total
            frame=encoded>>25
            assert frame.max()<2*N
            if dest==M:
                frame=COMPOSE[pre,frame]
            z=needed_rows.take(idx,axis=0,mode='clip').T
            for r in range(CAP[dest]+1):
                assert not np.any(z[r] & ~pull(frame,y[r]))
            pos=tags.take(idx,axis=0,mode="clip").T.astype(np.int32)
            # LOCATION includes the inert final column for position -1.
            at=LOCATION[frame,pos]
            h=hidden.take(c,axis=1,mode="clip")
            if slot==0:
                h=np.where(h>=0,(1+h//N)*N+(h%N-j)%N,-1)
            given=(at>=0)&((y[at//N,tr]>>(at%N))&1!=0)
            origin=given.astype(np.int32)
            copy=(at>=0)&~given
            for old in range(3):
                origin+=((at==h[old])&copy).astype(np.int32)*(old+2)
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

    return start,unique.astype(np.int8),rec|(count.astype(np.uint32)<<21),out,extra


import zlib

def unpack(item):
    lo, stream, book, tail = item
    n=len(lo)
    fields=np.frombuffer(zlib.decompress(stream),np.uint8)
    assert len(fields)==2*n
    page,byte=fields[:n],fields[n:]
    target=page.astype(np.intp)
    target <<= 16
    target |= lo
    key=book.take(byte,mode="clip")
    if len(tail):
        key[byte==255]=tail
    return target,key


def pack(out,high):
    # Unchanged per-batch dictionary, with flags and address high bytes
    # compressed together. Check the full inverse before discarding out.
    raw = ((out & 255) + (high.astype(np.uint32)<<8)).astype(np.intp)
    assert raw.max()<2322
    counts=np.bincount(raw,minlength=2322)
    book=np.zeros(256,np.intp)
    book[:255]=np.argsort(-counts,kind='stable')[:255]
    byte=np.full(2322,255,np.uint8)
    byte[book[:255]]=np.arange(255,dtype=np.uint8)
    code=byte.take(raw,mode='clip')
    tail=raw[code==255].astype(np.uint16)
    lo=(out>>8).astype(np.uint16)
    page=(out>>24).astype(np.uint8)
    stream=zlib.compress(page.tobytes()+code.tobytes(),1)
    item=(lo,stream,book,tail)
    target,key=unpack(item)
    assert np.array_equal(key,raw) and np.array_equal(target,out>>8)
    return item


def graph():
    global needed_rows,total
    tables, groups = {}, {}
    total = 0
    tags = np.empty((1<<24,3),np.int8)
    needed_rows=np.empty((len(tags),5),np.uint16)
    for p in (M, T, O, G):
        tables[p], groups[p], total = enumerate_phase(p, total, tags)
        print((monotonic_ns()-t0)//10**9, "phase", p, "cumulative states", total, flush=True)
    assert total < 2**24
    min_advance = groups[O][0][0]
    end_m = groups[T][0][0]
    # Reuse the beginning of M for a prefix of T. Split at a batch
    # boundary. Physical indices rotate the first end_m entries so the
    # unshared part of M is contiguous and precedes T.
    reuse=next(i for i,_ in groups[M] if i>=3300000)
    private=end_m-reuse
    assert 0 < private and end_m+reuse<=min_advance
    data = []
    for p in (M, T, O, G):
        for start, a in groups.pop(p):
            item = block(p, start, a, tables, tags)
            if p!=M:
                # Once M has been evaluated, no price from its shared
                # part is ever read again in this pass.
                assert int(item[-2].min())//256 >= reuse
            if p==O or p==G:
                assert int(item[-2].min())//256>=end_m
            # All gather indices are in range even with flag 7.
            assert int(item[-2].max())//256 < total
            if start < reuse:
                assert start+len(a) <= reuse
                mapped=start+private
            else:
                mapped=start-reuse
            out=item[-2]
            # The order and lift tests above use logical word numbers.
            # Apply the same change of storage coordinates to all prices.
            ids=(out>>8).astype(np.int32)
            phys=ids-reuse+(ids<reuse).astype(np.int32)*end_m
            assert phys.min()>=0 and phys.max()<total-reuse
            out[:] = (phys.astype(np.uint32)<<8) | (out & 255)
            packed=pack(out,item[-1])
            data.append((mapped,item[1],item[2],packed))
            del ids,phys,item,out

        print((monotonic_ns()-t0)//10**9, "phase", p, "cumulative targets", sum(len(a[-1][0]) for a in data), flush=True)
        if p == T:
            del tables[M]

    seed=int(tables[G][0])
    assert seed>=0 and min_advance <= seed%(1<<25) < total
    assert needed_rows[seed%(1<<25)].tolist()==[1]*5
    x = words(G, np.zeros(1, np.int32))
    assert restore(G, np.array(masks[G], np.int8)[x])[:, 0].tolist() == [31]+[0]*(N-1)
    assert 0 < end_m < min_advance < total
    assert total==14864117 and sum(len(a[-1][0]) for a in data)==271566677
    print("reused M rows",reuse,"compressed bytes",sum(len(a[-1][1]) for a in data),flush=True)
    del needed_rows,tables,tags,groups
    return data, total-reuse, min_advance-reuse, private


def upper_bound():
    import gc
    data, total, min_advance, private = graph()
    gc.collect()
    print("price rows", total, "total entries", sum(len(a[-1][0]) for a in data),
          "max rate",max(int(a[2].max())>>21 for a in data),flush=True)
    v = np.zeros((total,8),np.int32)
    flat = v.ravel()
    # Seven scalar-corrected proposals followed by two ordinary sweeps.
    # Only the private prefix is scratch after T. Use its first total positions
    # for one ordinary value per word, the rest for start prices only.
    scratch=v[:private].reshape(-1)
    assert len(scratch)>=2*total-min_advance
    u=scratch[:total]
    backup=scratch[total:2*total-min_advance]
    qrate=(RATES[0]+RATES[7]).astype(np.int64)
    def predict():
        # Scalar policy with half weights for auxiliary sources.
        # This is used to propose V only.
        for i,(start,lengths,rec,packed) in enumerate(data):
            target,key=unpack(packed)
            factors=qrate.take(key,mode="clip")
            values=u.take(target,mode="clip")
            costs=values*factors
            at=lengths.cumsum(dtype=np.int32)-lengths
            num=np.add.reduceat(costs,at,dtype=np.int64)
            den=np.add.reduceat(factors,at,dtype=np.int64)
            assert den.min()>0 and den.max()<=216
            prediction=(num+den//2)//den
            assert prediction.min()>=-2*S and prediction.max()<=2*S
            u[start:start+len(lengths)]=prediction
            if i==0:
                z=int(prediction[0])  # save before T reuses this row
        assert int(u.min())-z>=-2*S and int(u.max())-z<=2*S
        u[:]-=z
    schedule = [1]*7+[0]*2
    for step,relax in enumerate(schedule,1):
        upper = -100*S
        for i,(start, lengths, rec, packed) in enumerate(data):
            d=(rec>>21).astype(np.int32)
            offset = lengths.cumsum(dtype=np.int32)-lengths
            enter=[((rec>>(6*k))&7).astype(np.int32) for k in range(3)]
            leave=[((rec>>(6*k+3))&7).astype(np.int32) for k in range(3)]
            cross=[((rec>>(18+k))&1).astype(np.int32) for k in range(3)]
            target,key=unpack(packed)
            target <<= 3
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
            if i==0:
                shift = int(z0[0])
            if relax and start>=min_advance:
                residual = z0-old[:,0]-shift
                assert int(residual.min())>=-2*S and int(residual.max())<=2*S
                u[start:start+len(d)] = residual
            old[:] = new
        if relax:
            print((monotonic_ns()-t0)//10**9,"sweep",step,upper,"proposal",flush=True)
        else:
            print((monotonic_ns()-t0)//10**9,"sweep",step,upper,"range",int(v.min()),int(v.max()),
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
    import resource
    print("KiB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    value=Fraction(int(bound),S)
    assert value==Fraction(17387911,40000000) < Fraction(434809561,10**9)
    print(json.dumps({"interval":["3/10",str(value)]}))
