"""Exact switching scores on large binary tanglegrams, Python 3.12 and NumPy 2."""
import base64
import hashlib
import json
import lzma
import os
import sys
from math import comb

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")


def parity(a):
    return (np.bitwise_count(a) & 1).astype(np.int8)


def signs(bits):
    return 1 - 2*bits.astype(np.int8)


def walsh(n):
    v = np.arange(n, dtype=np.uint32)
    return signs(parity(v[:, None] & v))


# For r <= 16 use all sign columns up to negation.
def complete(r):
    a = np.arange(1 << (r-1))
    M = signs((a[None, :] >> np.arange(r)[:, None]) & 1)
    return M, np.ones(r, np.int8), int(abs(M.sum(axis=0)).sum())


# The check labels are specific to the two heights. Their initial identity
# block supplies pivots, and the last sign of each column is fixed positive.
LABELS = {
    26: [1,2,4,8,16,32,64,128,256,512,1024,1143,1514,143,1114,1785,
         223,381,850,1230,1746,692,957,1468,583,166,1970,1913,702,1494,165,1520],
    27: [1,2,4,8,16,32,64,128,256,512,582,889,417,132,915,544,
         340,696,119,830,224,758,337,90,587,879,769,175,637,486,60,195]
}


def layer32(h):
    tags = LABELS[h]
    d = 37-h
    assert len(tags) == 32 and tags[:d] == [1 << j for j in range(d)]
    assert np.bitwise_xor.reduce(tags) == 0 and 0 <= min(tags) <= max(tags) < 1 << d

    # Transform of g(z) = |32 - 2 wt(z)| by support size.
    g = [sum((-1)**a * comb(w,a)*comb(32-w,b)*abs(32-2*(a+b))
             for a in range(w+1) for b in range(33-w)) for w in range(33)]
    z = [g[sum((j & t).bit_count() % 2 for t in tags)] for j in range(1 << d)]
    s = 1
    while s < len(z):
        for i in range(0,len(z),2*s):
            for j in range(i,i+s):
                z[j],z[j+s] = z[j]+z[j+s],z[j]-z[j+s]
        s *= 2
    assert all(v % (2 << d) == 0 for v in z)
    at = z.index(max(z))
    row = signs((at >> np.arange(32)) & 1)
    n = 1 << (31-d)
    words = np.arange(n, dtype=np.uint32)
    M = np.ones((32,n), np.int8)
    for i in range(d,31):
        M[i] = signs((words >> (i-d)) & 1)
    for j in range(d):
        mask = sum(((tags[i] >> j) & 1) << (i-d) for i in range(d,31))
        M[j] = signs(parity(words & mask))
    return M,row,max(z) // (2 << d)


def all_signs(n):
    return signs((np.arange(1 << n)[:,None] >> np.arange(n)) & 1)


def right16():
    # Simultaneous reversal of these 16 signs does not change magnitudes.
    rows = np.column_stack((all_signs(15), np.ones(32768,np.int8)))
    y,ix = np.unique(abs(rows @ walsh(16)),axis=0,return_index=True)
    return y,rows[ix]


def half32(drop, right):
    # The independent copies of deleted rows will be restored at the end.
    span = {0}
    free = []
    for i in range(16):
        if i not in drop:
            t = i+16
            if t in span:
                free.append(i)
            else:
                span |= {z ^ t for z in span}
    assert len(span) == 32
    x = np.ones((1 << len(free),16), np.int8)
    x[:,free] = all_signs(len(free))
    x[:,drop] = 0
    y,rows_y = right
    seen = {}
    for i,u in enumerate(abs(x @ walsh(16))):
        v = np.sort(np.hstack((u+y,abs(u-y))),axis=1)
        for j,key in enumerate(v.view("V32").ravel().tolist()):
            seen.setdefault(key,(i,j))
    # Count each absolute column sum by convolution with the d free signs.
    d = len(drop)
    restore = np.zeros((33,17), np.int64)
    for u in range(33-d):
        if u%2 == d%2:
            for j in range(d+1):
                restore[u,abs(u+d-2*j)//2] += comb(d,j)
    p = np.frombuffer(b"".join(seen), np.uint8).reshape(-1,32)
    hist = restore[p].sum(axis=1)
    assert np.all(hist.sum(axis=1) == 32 << d)
    vectors = np.array([np.r_[x[i],rows_y[j]] for i,j in seen.values()])
    vectors[:,drop] = 1
    M = np.tile(walsh(32),1 << d)
    M[drop] = np.repeat(all_signs(d).T,32,axis=1)
    return M,vectors,hist


def pair(A,B):
    # Inner index varies through B, then A, then relative sign.
    C = np.repeat(A,B.shape[1],axis=1)
    D = np.tile(B,A.shape[1])
    return np.block([[C,C],[D,-D]])


def layer64(h):
    y = right16()
    a,x,p = half32([0,1,2],y)
    drop = [0,1,2,3,4] if h == 26 else [0,1,2,3,4,8]
    b,z,q = half32(drop,y)
    v = np.arange(0,33,2)
    scores = 2 * p @ np.maximum(v[:,None],v) @ q.T
    i,j = divmod(int(scores.argmax()),len(q))
    assert (len(p),len(q)) == (283,207 if h == 26 else 423)
    return pair(a,b), np.r_[x[i],z[j]], int(scores[i,j])


def latin():
    u,v = divmod(np.arange(36),6)
    xyz = np.stack((u,v,(u+v)%6))
    H = signs((xyz[:,:,None] == xyz[:,None,:]).sum(axis=0) == 1)
    assert np.array_equal(H @ H.T,36*np.eye(36,dtype=np.int8))
    keep = np.delete(np.arange(36),[0,3,18,21])
    B = H[np.ix_(keep,keep)]
    x = signs((1757008218 >> np.arange(32)) & 1)
    assert np.all(abs(x @ B) == 6)
    return B,x,6


def square(k):
    # Build by tensor products, preserving both the norm bound and equality.
    if k%2:
        M,x,q = latin()
        k -= 5
    else:
        M,x,q = complete(1)
    assert k >= 0 and k%2 == 0
    for _ in range(k//2):
        M = np.kron(M,walsh(4))
        x = np.kron(x,np.array([1,1,1,-1],np.int8))
        q *= 2
    return M,x,q


def layer(h,k):
    if k <= 4:
        return complete(1 << k)
    if k == 5:
        return layer32(h)
    if k == 6:
        return layer64(h)
    if k in (7,8) or (k == 9 and h == 27):
        D,x,q = square(k-3)
        A = np.kron(walsh(4),D)
        row = np.kron(np.array([1,1,1,-1,1,1,1,1],np.int8),x)
        return pair(A,A),row,5*q*A.shape[1]**2
    M,x,q = square(k)
    return M,x,q*len(x)


def pack(M):
    raw = np.packbits(M < 0,bitorder="little").tobytes()
    return base64.b64encode(lzma.compress(raw,preset=1)).decode("ascii")


def unpack(s,shape):
    a = np.frombuffer(lzma.decompress(base64.b64decode(s)),dtype=np.uint8)
    return signs(np.unpackbits(a,bitorder="little")[:int(np.prod(shape))]).reshape(shape)


def layers(h):
    matrices = []
    data = []
    score = 0
    for k in range((h+1)//2):
        t = h-1-k
        M,x,value = layer(h,k)
        r,c = M.shape
        assert r == 1 << k and c and (1 << t)%c == 0
        assert x.shape == (r,) and np.all(abs(x)==1) and np.all(abs(M)==1)
        # Exact attaining score in chunks bounded by 2**13 terms per dot.
        attained = 0
        step = (1 << 20)//r
        for start in range(0,c,step):
            block = M[:,start:start+step].astype(np.int32)
            attained += int(abs(x.astype(np.int32) @ block).sum(dtype=np.int64))
        assert attained == value
        term = value*((1 << t)//c)
        score += term*(1 if k==t else 2)
        row = dict(k=k,width=c,score=term,base=pack(M),signs=pack(x))
        A = unpack(row["base"],M.shape)
        assert np.array_equal(A,M) and np.array_equal(unpack(row["signs"],x.shape), x)
        matrices.append(A)
        data.append(row)
        print(h,k,term,len(row["base"]),file=sys.stderr,flush=True)
        del M
    return matrices,data,score


def suffixes(h,matrices):
    # F[u,z,v] = remaining 13 bits on a side whose top prefix is u,
    # optional central bit z, and opposite side's top prefix is v.
    D = 8192
    b = 1 << (h-26)
    F = np.empty((D*b,D),np.uint16)
    v = np.arange(D,dtype=np.uint32)[None,:]
    rows = np.arange(64)[:,None]
    for i in range(0,len(F),64):
        w = np.arange(i,i+64,dtype=np.uint32)[:,None]
        for k in range(12,-1,-1):
            M = matrices[k]
            bit = ((v >> (12-k)) & 1) ^ (M[v >> (13-k),w % M.shape[1]] < 0)
            w = (w << 1) | bit
        assert np.all((w >> 13) == rows+i)
        F[i:i+64] = w & (D-1)
        seen = np.zeros((64,D),bool)
        seen[rows,F[i:i+64]] = True
        assert seen.all()
    return F.reshape(D,b,D)


def edges(h,matrices):
    D = 8192
    F = suffixes(h,matrices)
    v = np.arange(D,dtype=np.uint32)[None,:]
    b = F.shape[1]
    if b == 2:
        assert matrices[13].shape == (D,D)
    for i in range(0,D,64):
        u = np.arange(i,i+64,dtype=np.uint32)[:,None]
        for z in range(b):
            a = (z ^ (matrices[13][i:i+64]<0).astype(np.uint32)) if b == 2 else 0
            x = D*(b*u+z) + F[i:i+64,z,:]
            y = D*(b*v+a) + F[v,a,u]
            yield np.stack((x,y),axis=2).astype("<u4",copy=False)


def parents(n):
    # Array index j-1 contains parent of heap node j, for j=1..2n-2.
    for i in range(0,n-1,1 << 19):
        yield np.repeat(np.arange(i,min(i+(1<<19),n-1),dtype="<u4"),2)


def digest(blocks,write=False):
    m = hashlib.sha256()
    for block in blocks:
        raw = block.tobytes()
        m.update(raw)
        if write:
            sys.stdout.buffer.write(raw)
    return m.hexdigest()


def solve(h):
    n = 1 << h
    M,data,score = layers(h)
    count = n*(n-1)//2
    assert (count-score)%2 == 0
    minimum = (count-score)//2
    p = dict(parent_start=0,distinct_parents=n-1,repeats=2,sha256=digest(parents(n)))
    rec = dict(height=h,L=p,R=p,matching=data,
               edges_sha256=digest(edges(h,M)),minimum=minimum,agreement=score)
    print(json.dumps(rec,separators=(",",":")),flush=True)
    return minimum


def expand(h):
    rec = next(r for r in map(json.loads,sys.stdin) if r.get("height")==h)
    M = [unpack(x["base"],(1 << x["k"],x["width"])) for x in rec["matching"]]
    for side in ("L","R"):
        assert digest(parents(1 << h),True) == rec[side]["sha256"]
    assert digest(edges(h,M),True) == rec["edges_sha256"]


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--expand":
        expand(int(sys.argv[2]))
    else:
        assert solve(26) == 1125899794765016
        m = solve(27)
        assert m == 4503599403352616
        print(json.dumps({"interval":[str(m),str(m)]}))
