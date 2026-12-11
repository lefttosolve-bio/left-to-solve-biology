"""Upper bound for the axial exponential first-passage time constant on Z^2.

The program builds a slowed-down Richardson growth on a three-column window and
certifies, in integer arithmetic, a uniform drift for (horizontal progress + potential).
A bounded potential with drift at least eps implies that the window advances at speed
at least eps, hence the true time constant satisfies mu <= 1/eps.
"""
from fractions import Fraction
import json
import sys
import time

import numpy as np


def popcount(values):
    """Population count, for NumPy 1.26 and 2.x."""
    word = np.asarray(values, dtype=np.uint32)
    x = word - ((word >> np.uint32(1)) & np.uint32(0x55555555))
    x = (x & np.uint32(0x33333333)) + ((x >> np.uint32(2)) & np.uint32(0x33333333))
    x = (x + (x >> np.uint32(4))) & np.uint32(0x0F0F0F0F)
    return ((x * np.uint32(0x01010101)) >> np.uint32(24)).astype(np.uint32)



class Strip:
    def __init__(self, widths, threshold):
        assert sum(widths)<31 and all(2<=w<=16 and w%2==widths[-1]%2 for w in widths)
        assert all(a<=b for a,b in zip(widths,widths[1:]))
        assert threshold>=0 and 4*sum(widths)+widths[-1]<256
        self.threshold = threshold
        self.widths = widths
        self.depth = len(widths)
        self.canvas = max(widths)
        self.left = tuple((self.canvas-w)//2 for w in widths)
        self.shifts = tuple(sum(widths[:i]) for i in range(len(widths)))
        self.bits = sum(widths)
        self.low = tuple((1<<w)-1 for w in widths)
        self.footprint = tuple(m<<y for m,y in zip(self.low,self.left))
        self.reverse = tuple(np.array([int(format(m,f"0{w}b")[::-1],2)
                                       for m in range(1<<w)],dtype=np.int32) for w in widths)

    def canonical(self, keys):
        reflection = np.zeros_like(keys)
        for table, shift, mask in zip(self.reverse,self.shifts,self.low):
            reflection |= table[(keys>>shift)&mask]<<shift
        return np.minimum(keys,reflection)

    def transitions(self, keys, choices=False):
        """Yield source row indexes, packed destination keys, and edge rates."""
        columns = [((keys>>shift)&low)<<left for shift,low,left
                   in zip(self.shifts,self.low,self.left)]
        bases = {}
        for move in (-1,0,1):
            base = np.zeros_like(keys)
            for c in range(self.depth-1):
                shifted = (columns[c+1]>>1) if move==1 else (columns[c+1]<<1) if move==-1 else columns[c+1]
                base |= ((shifted&self.footprint[c])>>self.left[c])<<self.shifts[c]
            bases[move] = base
        front = self.depth-1
        for y in range(self.left[front],self.left[front]+self.widths[front]):
            bit = 1<<y
            rows = np.flatnonzero(columns[front]&bit).astype(np.int32)
            if rows.size:
                position = 2*(y-self.left[front])-self.widths[front]+1
                move = int(position>self.threshold)-int(position<-self.threshold)
                next_bit = 1<<(y-move-self.left[front])
                assert next_bit<=self.low[front]
                out = bases[move][rows] | (next_bit<<self.shifts[front])
                default = self.canonical(out)
                if choices:
                    alternatives = []
                    for other in (-1,0,1):
                        vertex = y-other-self.left[front]
                        if other != move and 0 <= vertex < self.widths[front]:
                            shifted = bases[other][rows] | ((1 << vertex) << self.shifts[front])
                            alternatives.append(self.canonical(shifted))
                    while len(alternatives) < 2:
                        alternatives.append(default)
                    yield rows, default, None, alternatives
                else:
                    yield rows, default, None

        for c,col in enumerate(columns):
            seen = [col<<1,col>>1]
            if c:
                seen.append(columns[c-1])
            if c<front:
                seen.append(columns[c+1])
            candidates = np.bitwise_or.reduce(seen,axis=0)&~col
            for y in range(self.left[c],self.left[c]+self.widths[c]):
                bit = 1<<y
                rows = np.flatnonzero(candidates&bit).astype(np.int32)
                if rows.size:
                    rates = sum(((neighbor[rows]&bit)!=0).astype(np.uint8) for neighbor in seen)
                    out = keys[rows] | ((bit>>self.left[c])<<self.shifts[c])
                    if choices:
                        yield rows, self.canonical(out), rates, None
                    else:
                        yield rows, self.canonical(out), rates

    def reachable(self):
        occupied = np.zeros(1<<(self.bits-5),dtype=np.uint32)
        seed = (1<<(self.widths[-1]//2))<<self.shifts[-1]
        seed = int(self.canonical(np.array([seed],dtype=np.int32))[0])
        occupied[seed>>5] |= np.uint32(1<<(seed&31))
        blocks = [np.array([seed],dtype=np.int32)]
        wave = blocks
        count = 1
        while wave:
            following = []
            for block in wave:
                for start in range(0,len(block),200_000):
                    cohort = block[start:start+200_000]
                    for _, destinations, _ in self.transitions(cohort):
                        words = destinations >> 5
                        bits = (destinations & 31).astype(np.uint32)
                        novel = np.unique(destinations[((occupied[words] >> bits)&1)==0])
                        if len(novel):
                            np.bitwise_or.at(occupied,novel>>5,
                                            np.left_shift(np.uint32(1),(novel&31).astype(np.uint32)))
                            count += len(novel)
                            following.append(novel)
            blocks.extend(following)
            wave = [np.concatenate(following)] if following else []
        keys = np.concatenate(blocks)
        keys.sort()
        if len(keys)!=count:
            raise ArithmeticError("state indexing does not cover the reachable set")
        rank = np.empty(len(occupied)+1,dtype=np.int32)
        rank[0] = 0
        np.cumsum(popcount(occupied),dtype=np.int32,out=rank[1:])
        if int(rank[-1])!=count:
            raise ArithmeticError("state bitmap count disagrees with traversal")
        return keys,occupied,rank

    def generator(self):
        start = time.monotonic()
        keys,occupied,rank = self.reachable()
        n = len(keys)
        if n >= 1<<24:
            raise ArithmeticError("advance destinations exceed 24 bits")
        counts = np.zeros(n,dtype=np.int32)
        drift = np.zeros(n,dtype=np.uint8)
        totals = np.zeros_like(drift)
        batch = 180_000
        for first in range(0,n,batch):
            for row,_,rate in self.transitions(keys[first:first+batch]):
                row += first
                if rate is None:
                    drift[row] += 1
                    totals[row] += 1
                else:
                    counts[row] += 1
                    totals[row] += rate
        offsets = prefix(counts)
        forwards = prefix(drift)
        del counts
        internal = np.empty(int(offsets[-1]),dtype=np.int32)
        advance = np.empty((3,int(forwards[-1]),3),dtype=np.uint8)
        print(f"{n} states, {len(internal)} internal jumps, {advance.shape[1]} advances",
              file=sys.stderr,flush=True)
        for first in range(0,n,batch):
            last = min(n,first+batch)
            ic = offsets[first:last].copy()
            ac = forwards[first:last].copy()
            for src,encoded,rate,extra in self.transitions(keys[first:last],True):
                delta,exists = lookup(encoded,occupied,rank)
                if not np.all(exists):
                    raise ArithmeticError("required destination outside the original reachable set")
                if rate is not None:
                    internal[ic[src]] = (delta<<3) | rate
                    ic[src] += 1
                    continue
                pos = ac[src]
                write24(advance[0],pos,delta)
                for j,other in enumerate(extra,1):
                    alt,valid = lookup(other,occupied,rank)
                    write24(advance[j],pos,np.where(valid,alt,delta))
                ac[src] += 1
            if not np.array_equal(ic,offsets[first+1:last+1]) or not np.array_equal(ac,forwards[first+1:last+1]):
                raise ArithmeticError("row event counts changed while packing")
        print(f"packed complete generator after {time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
        return offsets,internal,forwards,advance,drift,totals


def lookup(encoded, occupied, rank):
    block = encoded >> 5
    bit = np.left_shift(np.uint32(1),(encoded&31).astype(np.uint32))
    bitmap = occupied[block]
    return rank[block]+popcount(bitmap&(bit-1)).astype(np.int32),(bitmap&bit)!=0


def prefix(counts):
    result = np.empty(len(counts)+1,dtype=np.int32)
    result[0] = 0
    if np.sum(counts,dtype=np.int64) >= 1<<31:
        raise ArithmeticError("packed row offsets exceed int32")
    np.cumsum(counts,dtype=np.int32,out=result[1:])
    return result


def write24(table, rows, values):
    for i in range(3):
        table[rows,i] = (values >> (8*i)) & 255


def read24(table):
    return (table[:,0].astype(np.uint32) | (table[:,1].astype(np.uint32)<<8) |
            (table[:,2].astype(np.uint32)<<16))


def partitions(offsets, internal, forwards, advance, n):
    result = []
    for first in range(0,n,160_000):
        last = min(n,first+160_000)
        a,b = offsets[first],offsets[last]
        c,d = forwards[first],forwards[last]
        counts = offsets[first+1:last+1]-offsets[first:last]
        nonempty = None if counts.min()>0 else np.flatnonzero(counts).astype(np.int32)
        head = offsets[first:last]-a
        if nonempty is not None:
            head=head[nonempty]
        result.append((slice(first,last), internal[a:b],head,nonempty,
                       advance[:,c:d],forwards[first:last]-c))
    return result


def action(values, internal, head, nonempty, advances, advance_head):
    best = values[read24(advances[0])]
    for k in (1,2):
        np.maximum(best,values[read24(advances[k])],out=best)
    result = np.add.reduceat(best,advance_head,dtype=values.dtype)
    if len(head):
        inside=np.add.reduceat(values[internal>>3]*(internal&7).astype(values.dtype),
                               head,dtype=values.dtype)
        if nonempty is None:
            result += inside
        else:
            result[nonempty] += inside
    return result


def certifies(values, regions, totals, drift):
    scale=10**9
    if not np.all(np.isfinite(values)) or np.max(np.abs(values))>=1024:
        raise ArithmeticError("nonfinite or excessive potential")
    exact=np.rint(values.astype(np.float64)*scale).astype(np.int64)
    worst=(2*int(np.max(np.abs(exact)))+scale)*int(totals.max())
    if worst>=1<<62:
        raise ArithmeticError("exact arithmetic might overflow")
    lo=1<<62
    hi=-lo
    for rows,*segment in regions:
        gain=scale*drift[rows].astype(np.int64)+action(exact,*segment)-totals[rows]*exact[rows]
        lo,hi=min(lo,int(gain.min())),max(hi,int(gain.max()))
    return lo,hi


WIDTHS = (8, 8, 10)
THRESHOLD = 3
ITERATIONS = 360
# Published rigorous lower bound of Alm and Parviainen (2002). Not recomputed here.
LO = "0.30"
# Strictly below the open strip certificate 0.458225, with slack for rounding.
HI = "0.457"


def certify_upper():
    offsets, internal, forwards, advance, drift, totals = Strip(WIDTHS, THRESHOLD).generator()
    n = len(drift)
    regions = partitions(offsets, internal, forwards, advance, n)
    del offsets, forwards
    values = np.zeros(n, dtype=np.float32)
    scratch = np.empty_like(values)
    gain = 2.16
    damping = np.float32(0.95)
    best = None
    started = time.monotonic()
    for step in range(1, ITERATIONS + 1):
        proposed = np.float32(gain)
        for rows, *segment in regions:
            successor = action(values, *segment)
            difference = drift[rows] + successor - totals[rows] * values[rows] - proposed
            scratch[rows] = values[rows] + damping * (difference / totals[rows])
        scratch -= scratch[0]
        values, scratch = scratch, values
        if step % 20 == 0 or step == ITERATIONS:
            low, high = certifies(values, regions, totals, drift)
            if low <= 0:
                raise ArithmeticError("the potential has not produced a positive drift")
            bound = Fraction(10**9, low)
            print(
                f"iteration {step}: drift [{low},{high}]/1e9, mu <= {float(bound):.6f}, "
                f"{time.monotonic()-started:.1f}s",
                file=sys.stderr,
                flush=True,
            )
            best = (low, high, bound)
            gain = 0.5 * gain + 0.5 * (low / 1e9)
    low, high, bound = best
    # Exact comparison: the integer drift says mu <= 10**9/low.
    if Fraction(10**9, low) > Fraction(HI):
        raise ArithmeticError(f"certified {bound} does not meet the claimed upper bound {HI}")
    if high < low:
        raise ArithmeticError("drift interval is empty")
    return bound


def main():
    bound = certify_upper()
    print(f"integer certificate gives mu <= {bound} = {float(bound):.8f}", file=sys.stderr)
    print(json.dumps({"interval": [LO, HI]}))


if __name__ == "__main__":
    main()
