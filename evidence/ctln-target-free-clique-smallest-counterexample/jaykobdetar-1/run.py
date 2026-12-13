from itertools import combinations, islice
from fractions import Fraction
import json

import time
import numpy as np

WITNESS = [160, 24, 290, 128, 320, 130, 10, 272, 10]

def graphs(n):
    """Enumerate all nonzero missing-edge matrices surviving two necessary conditions."""
    cap = (7 * n * (n - 1) // 2 - 1) // 9
    options = [sorted((r for r in range(1 << n) if not (r >> i & 1)),
                      key=lambda r: (r.bit_count(), r)) for i in range(n)]
    deg = [[r.bit_count() for r in choices] for choices in options]
    # compatibility under a single row dominating the other
    allowed = {}
    # Per-row bitset indexed in options[i], whose bit says r misses column j
    miss = {(i,j):sum(1<<k for k,r in enumerate(options[i]) if r>>j&1)
            for i in range(n) for j in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            outside = ~((1<<i) | (1<<j))
            by_choice = []
            for a in options[i]:
                m = 0
                for k, b in enumerate(options[j]):
                    pab = a >> j & 1
                    pba = b >> i & 1
                    if (pab and not pba and (b & outside & ~a) == 0 or
                        pba and not pab and (a & outside & ~b) == 0):
                        continue
                    m |= 1<<k
                by_choice.append(m)
            allowed[i,j] = by_choice
    prefixes = [[sum(1<<k for k,d in enumerate(deg[i]) if d <= s)
                 for s in range(n)] for i in range(n)]
    chosen = [0]*n
    swapvals = {(j,i):[r ^ (((r>>j)^(r>>i))&1)*((1<<j)|(1<<i)) for r in range(1<<n)]
                for i in range(n) for j in range(i)}
    def swaps_ok(i,d):
        # Prefix lex minimality under a swap of any two assigned vertices
        # of equal degree. A globally lex least relabeling satisfies every
        # one of these tests. The swap leaves future degrees unchanged.
        for j in range(i-1,-1,-1):
            if chosen[j].bit_count()!=d: break
            sw=swapvals[j,i]
            for k in range(i+1):
                m=sw[chosen[i if k==j else j if k==i else k]]
                if m!=chosen[k]:
                    if m<chosen[k]: return False
                    break
        return True
    def dfs(i, low, budget, prior, avail):
        if i==n:
            if any(chosen):
                yield tuple(chosen)
            return
        largest = min(n-1, budget // (n-i))
        if largest < low: return
        m = avail[0] & prefixes[i][largest]
        if low:
            m &= ~prefixes[i][low-1]
        while m:
            flag = m&-m; m ^= flag
            k = flag.bit_length()-1
            d = deg[i][k]
            a = options[i][k]
            mutual = (a & prior[i]).bit_count()
            if d + mutual > budget:
                continue
            chosen[i] = a
            if not swaps_ok(i,d): continue
            if i+1 == n:
                if any(chosen):
                    yield tuple(chosen)
            else:
                follow = [avail[j-i] & allowed[i,j][k] for j in range(i+1,n)]
                if not all(follow):
                    continue
                one = 1<<i
                for j in range(i+1,n):
                    if a>>j&1: prior[j] |= one
                yield from dfs(i+1,d,budget-d-mutual,prior,follow)
                for j in range(i+1,n):
                    if a>>j&1: prior[j] ^= one
    yield from dfs(0,0,cap,[0]*n,[(1<<len(a))-1 for a in options])

def coeffs(A):
    """Newton identities for det(sI+A); filter coefficient positivity early."""
    N,n,_=A.shape
    # For n<=7, entry sums <=42, traces <=7*42**j. Each Newton partial
    # sum is bounded by 7*2**7*42**7, using |c_j| <= binom(n,j)*42**j.
    power=A.copy()
    traces=[]
    cs=np.ones((n+1,N),dtype=np.int64)
    alive=np.arange(N)
    for k in range(1,n+1):
        traces.append(np.trace(power,axis1=1,axis2=2))
        val=traces[-1].copy() if k%2 else -traces[-1]
        for j in range(1,k):
            val += (1 if j%2 else -1)*cs[k-j,alive]*traces[j-1]
        assert not np.any(val%k)
        ok=val>0
        if not np.any(ok):
            return A[:0],cs[:,:0]
        alive=alive[ok]
        cs[k,alive]=val[ok]//k
        A=A[ok]
        if k!=n:
            traces=[x[ok] for x in traces]
            power=power[ok]@A
    return A,cs[:,alive]

def det(matrix):
    """Independent exact Gaussian elimination over the rationals."""
    A=[list(map(Fraction,row)) for row in matrix]
    out=Fraction(1)
    for k in range(len(A)):
        i=next((i for i in range(k,len(A)) if A[i][k]),None)
        if i is None:return Fraction(0)
        if i!=k:
            A[i],A[k]=A[k],A[i];out=-out
        p=A[k][k]
        out*=p
        for i in range(k+1,len(A)):
            if not A[i][k]: continue
            q=A[i][k]/p
            for j in range(k+1,len(A)): A[i][j]-=q*A[k][j]
    return out

def hurwitz(c):
    n=len(c)-1
    for h in range(1,n+1):
        M=[[c[k] if 0<=(k:=2*j+1-i)<=n else 0 for j in range(h)] for i in range(h)]
        if det(M)<=0:return False
    return True

def positive(A):
    d=det(A)
    if d<=0:return False
    n=len(A)
    x=[4*det([[1 if k==j else val for k,val in enumerate(r)] for r in A])/d
       for j in range(n)]
    if not all(t>0 for t in x): return False
    assert all(sum(a*b for a,b in zip(row,x))==4 for row in A)
    return True

def inspect(n):
    all_graphs=graphs(n)
    seen=pc=stable=0
    start=time.monotonic()
    while block:=list(islice(all_graphs,16384)):
        seen+=len(block)
        if seen//1000000 != (seen-len(block))//1000000: print(f"n={n} progress {seen} @ {time.monotonic()-start:.1f}s",flush=True)
        bits=(np.array(block,dtype=np.int64)[:,:,None]>>np.arange(n,dtype=np.int64))&1
        matrices=3*(1+bits)+np.eye(n,dtype=np.int64)
        rest,c=coeffs(matrices)
        pc+=len(rest)
        for A,coeff in zip(rest.tolist(),c.T.tolist()):
            if hurwitz(coeff):
                stable+=1
                if positive(A):
                    raise RuntimeError(f"Counterexample: {n}: {A}")
    print(f"n={n}: {seen} filtered digraphs; {pc} positive coefficient vectors, {stable} Hurwitz-stable, "
          f"none with positive fixed point; {time.monotonic()-start:.2f}s",flush=True)

def example():
    n=len(WITNESS)
    A=[[3+(i==j)+3*(WITNESS[i]>>j&1) for j in range(n)] for i in range(n)]
    # Python integers for this larger example, independent of the int64 bound.
    power=[[int(i==j) for j in range(n)] for i in range(n)]
    traces=[]
    c=[1]
    for k in range(1,n+1):
        power=[[sum(power[i][a]*A[a][j] for a in range(n))
                for j in range(n)] for i in range(n)]
        traces.append(sum(power[i][i] for i in range(n)))
        v=sum((-1)**(j-1)*c[k-j]*traces[j-1] for j in range(1,k+1))
        assert v%k==0
        c.append(v//k)
    assert hurwitz(c) and positive(A)
    assert any(WITNESS)
    assert all(not (r>>i&1) and r<1<<n for i,r in enumerate(WITNESS))
    assert Fraction(1,4) < Fraction(1,2)/(1+Fraction(1,2))
    # Strong (paper) nondegeneracy: every principal system is nonsingular
    # and every column-replacement determinant with all-ones RHS is nonzero.
    # With full support there are also no off-support inequalities to test.
    subcount = 0
    for k in range(1,n+1):
        for I in combinations(range(n),k):
            B = [[A[i][j] for j in I] for i in I]
            assert det(B)
            for j in range(k):
                assert det([[1 if h==j else x for h,x in enumerate(row)]
                            for row in B])
            subcount+=1
    assert subcount==(1<<n)-1
    print(f"n={n}: exact positive stable full-support nonclique witness verified; "
          f"global nondegeneracy on all {subcount} nonempty supports",flush=True)

if __name__=="__main__":
    example()
    for n in range(2,8): inspect(n)
    print(json.dumps({"interval":["8", str(len(WITNESS))]}))
