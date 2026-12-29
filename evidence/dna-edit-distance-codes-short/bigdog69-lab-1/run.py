"""Exhaustive proof of 30 <= E4(6,4) <= 31. See README.md.
All decisions are integer or Boolean. No external data, native extensions
beyond NumPy, precomputed verdicts or random samples are needed.
Endpoint decomposition inspired by evnsnclr in Biology PR #237.
"""

import time
import gc
import sys
import itertools
from functools import cache
import numpy as np


# Compatibility graph

@cache
def adj_bool():
    """Standard Levenshtein recursion simultaneously on all prefix pairs."""
    d = [[None]*7 for _ in range(7)]
    for i in range(7):
        d[i][0] = np.full((4**i,1), i, dtype=np.uint8)
        d[0][i] = np.full((1,4**i), i, dtype=np.uint8)
    neq = (np.arange(4)[:,None] != np.arange(4)[None,:])
    for i in range(1,7):
        for j in range(1,7):
            a = d[i-1][j-1][:,None,:,None] + neq[:,None,:]
            np.minimum(a, (d[i-1][j]+1).reshape(4**(i-1),1,-1,4), out=a)
            np.minimum(a, (d[i][j-1]+1).reshape(-1,4,4**(j-1),1), out=a)
            d[i][j] = a.reshape(4**i,4**j)
    return d[6][6] >= 4

def build():
    return [int.from_bytes(row.tobytes(), 'little') for row in
            np.packbits(adj_bool(), axis=1, bitorder='little')]


# Cases A and B: unbalanced margins, or a four-word cell

def nine2(B, adj):
    """Discharge all unequal-margin cases and any size-four endpoint cell.
    Conditional on a 32-clique, the remaining cases have eight words per
    row and column, with each endpoint group having at most three words.
    B=adj_bool() and adj=build() describe the same graph.
    """
    from itertools import permutations, product
    booladj=B
    M = (1 << 1024) - 1
    bits = [1 << i for i in range(1024)]
    # Check that inside every row the same suffix graph can be used.
    G = [v & M for v in adj[:1024]]
    for i in range(4096):
        if (adj[i] >> ((i >> 10) * 1024)) & M != G[i & 1023]:
            raise AssertionError('unequal within-row graphs')
    # Non-neighbors with self removed, for greedy coloring.
    N = [M ^ x ^ bits[i] for i, x in enumerate(G)]

    def finish(P, k, pool, r, later):
        """Seek k more words in row r, then fill both other rows."""
        if P.bit_count() < k:
            return
        # A k-clique needs a vertex outside any k-1 independent sets.
        left = P
        for _ in range(k - 1):
            q = left
            while q:
                i = q.bit_length() - 1
                left ^= bits[i]
                q &= N[i]
            if not left:
                return
        while left:
            i = left.bit_length() - 1
            left ^= bits[i]
            P ^= bits[i]
            # Retain the colored vertices among the eligible neighbors.
            if k > 1:
                finish(P & G[i], k-1, pool & adj[r+i], r, later)
            else:
                if not later:
                    raise AssertionError('found a 32-clique')
                h, s = later[0]
                tmp = pool & adj[r+i]
                finish((tmp >> s) & M, h, tmp, s, later[1:])

    def positions(mask):
        flat=mask.ravel()
        i=np.flatnonzero(flat)
        z=np.flatnonzero(np.unpackbits(flat[i],bitorder='little'))
        r,c=divmod(i[z>>3],mask.shape[1])
        return r, (c<<3)+(z&7)

    def line_sets(Q,V,m):
        """All (8-m)-cliques in the graph Q on the indexed suffixes V."""
        # For m=4 only a handful of cases, use 2+2.
        if m==4:
            j,k=np.nonzero(np.triu(Q,1))
            U=np.packbits(Q[:,j]&Q[:,k]&(np.arange(len(Q))[:,None]<j),axis=1,bitorder='little')
            a,b=positions(U[j]&U[k])
            return np.column_stack((j[a],k[a],j[b],k[b]))
        v=np.arange(len(V)); group=V%4
        i,j=np.nonzero(np.triu(Q,1))
        joint=Q[i]&Q[j]
        same=group[i]==group[j]
        res=[]
        # A five-clique either has three or four suffixes with a
        # common last digit g, or multiplicities (2,2,1). In case one,
        # start with the first three such vertices in order. Extend by
        # any compatible pair, with further g vertices ordered later.
        for g in range(1,4):
            p=np.flatnonzero(same&(group[i]==g))
            a,u=np.nonzero(joint[p]&(group==g)&(v>j[p,None]))
            t=p[a]
            meet=joint[t]&Q[u]
            meet &= ((group!=g)|(v>u[:,None]))
            x,y=np.nonzero(meet)
            if len(x):
                cnt=np.bincount(x,minlength=len(meet))
                head=np.cumsum(cnt)-cnt
                width=cnt.max()
                tmp=np.full((len(cnt),width),len(V),dtype=np.intp)
                tmp[x,np.arange(len(x))-head[x]]=y
                # Padding sentinel in the final column is always false.
                P=np.zeros((len(V),len(V)+1),dtype=bool)
                P[:,:-1]=np.triu(Q,1)
                l,r=np.nonzero(P[y[:,None],tmp[x]])
                z=tmp[x[l],r];h=x[l]
                res.append(np.column_stack((i[t[h]],j[t[h]],u[h],y[l],z)))
            # Case two: g is the singleton. Join an edge in each of
            # the other two groups, then intersect their g-neighbors.
            p,q=(np.flatnonzero(same&(group[i]==o)) for o in range(1,4) if o!=g)
            a,b=np.nonzero(joint[p][:,i[q]]&joint[p][:,j[q]])
            k,l=p[a],q[b]
            z=np.flatnonzero(group==g)
            s,y=np.nonzero(joint[p][:,z][a]&joint[q][:,z][b])
            res.append(np.column_stack((i[k[s]],j[k[s]],i[l[s]],j[l[s]],z[y])))
        return np.concatenate(res)

    def screen(cc, req):
        cnt=np.bitwise_count(cc).sum(axis=2,dtype=np.int32)
        # Scores only choose which positive-demand row to test first.
        choice=np.argmin(cnt-6*req+2000*(req==0),axis=1)
        rows=np.flatnonzero((cnt>=req).all(axis=1))
        rr=cc[rows,choice[rows]]
        n=req[rows,choice[rows]]
        # Independent-set screening before passing survivors to finish.
        keep=[]
        for k,(v,e) in enumerate(zip(rr,n.tolist())):
            P=int.from_bytes(v,'little')
            J=P
            for _ in range(e-1):
                q=J
                while q:
                    h=q.bit_length()-1;J^=bits[h];q&=N[h]
                if not J:break
            if J:keep.append(k)
        for z in rows[keep].tolist():
            r=int(choice[z])
            d=req[z].tolist()
            pool=int.from_bytes(cc[z],'little')
            later=[(v,1024*i) for i,v in enumerate(d) if v and i!=r]
            finish((pool>>(1024*r))&M,d[r],pool,r*1024,later)
    def add6(Q,V):
        v=np.arange(len(V)); group=V%4
        i,j=np.nonzero(np.triu(Q,1))
        joint=Q[i]&Q[j]
        same=group[i]==group[j]
        res=[]
        # A six-clique either has >=3 suffixes with a common last
        # digit g, or multiplicities (2,2,2). In case one, start with
        # the first three such vertices in the first large group. 
        # Remaining triple may occupy any allowed slots.  No further
        # g vertex may precede the first three, and it cannot all lie
        # in a digit below g.
        for g in range(1,4):
            p=np.flatnonzero(same&(group[i]==g))
            a,u=np.nonzero(joint[p]&(group==g)&(v>j[p,None]))
            t=p[a]
            meet=joint[t]&Q[u]
            meet &= (group!=g)|(v>u[:,None])
            x,y=np.nonzero(meet)
            if len(x):
                right=meet[x]&Q[y]&(v>y[:,None])
                b,z=np.nonzero(right)
                k,h=np.nonzero(right[b]&Q[z]&(v>z[:,None]))
                r,s=y[b[k]],z[k]
                n=x[b[k]]
                ok=(group[r]!=group[s])|(group[r]!=group[h])|(group[r]>=g)
                res.append(np.column_stack((i[t[n]],j[t[n]],u[n],r,s,h))[ok])
        p,q,r=(np.flatnonzero(same&(group[i]==o)) for o in range(1,4))
        def cross(p,q):return joint[p][:,i[q]]&joint[p][:,j[q]]
        a,b=np.nonzero(cross(p,q))
        m,c=np.nonzero(cross(p,r)[a]&cross(q,r)[b])
        x,y,z=p[a[m]],q[b[m]],r[c]
        res.append(np.column_stack((i[x],j[x],i[y],j[y],i[z],j[z])))
        return np.concatenate(res)
    def get9():
        """Enumerate 9-cliques of five-symbol suffixes up to alphabet permutations.

        Among nine suffixes some last digit occurs m>=3 times. Since two
        such words must then differ at every one of the other four positions,
        m<=4. Rename the repeated digit to 0. Permutations fixing 0 preserve
        the first block. Keep a least image of its m entries (listed in
        decreasing order); all possible other 9-m words are still considered.
        Different choices of the block may cause harmless repetitions.
        """
        raw=[]
        def groups(P, k, path):
            if k == 0:
                yield path
                return
            while P:
                i = P.bit_length() - 1
                P ^= bits[i]
                yield from groups(P & G[i], k-1, path+(i,))

        digits = (np.arange(1024)[:, None] >> np.arange(0, 10, 2)) & 3
        maps = np.array(list(permutations(range(4))))[:, digits] @ (4**np.arange(5))
        fix0 = maps[1:6].tolist()  # lex order: first six fix 0, first one identity
        c0 = M // 15
        totals = []
        for m in (3, 4):
            nbase = 0
            for seed in groups(c0, m, ()):
                if any(sorted((p[i] for i in seed), reverse=True) < list(seed) for p in fix0):
                    continue
                Q = M ^ c0
                for v in seed:
                    Q &= G[v]
                V=np.unpackbits(np.frombuffer(Q.to_bytes(128,'little'),dtype='u1'),bitorder='little').nonzero()[0]
                H=B[V[:,None],V]
                idx = add6(H,V) if m==3 else line_sets(H,V,3)
                for tail in V[idx].tolist(): raw.append(seed+tuple(tail))
                nbase += 1
            totals.append((nbase, len(raw)))
        if totals!=[(3199,137135),(291,138381)]:raise AssertionError('seed enumeration')
        print('seeds', totals, flush=True)
        return np.array(raw, dtype=np.int16), maps

    def wide(adj, raw, maps):
        '''Exclude any row with at least ten words by searching two-row starts.'''
        M=(1<<1024)-1
        G=[x&M for x in adj[:1024]]
        bits=[1<<i for i in range(1024)]
        N=[M^x^bits[i] for i,x in enumerate(G)]
        H=[((1<<4096)-1)^x^(1<<i) for i,x in enumerate(adj)]
        def cliques(p,n,A,N):
            if p.bit_count()<n:return
            left=p
            for _ in range(n-1):
                q=left
                while q:
                    i=q.bit_length()-1
                    left^=1<<i
                    q&=N[i]
                if not left:return
            while left:
                i=left.bit_length()-1
                left^=1<<i
                p^=1<<i
                if n==1:
                    yield (i,)
                else:
                    for path in cliques(p&A[i],n-1,A,N):
                        yield (i,)+path

        wide=set()
        for path in raw.tolist():
            P=M
            for i in path: P &= G[i]
            while P:
                j=P.bit_length()-1
                P^=bits[j]
                wide.add(tuple(sorted(path+[j])))
        larger=set()
        for path in wide:
            P=M
            for i in path:P &= G[i]
            while P:
                j=P.bit_length()-1
                P^=bits[j]
                if P&G[j]: raise AssertionError("12-clique")
                larger.add(tuple(sorted((*path,j))))
        for blocks,k in ((larger,7),(wide,8)):
            calls=0
            cases={tuple(sorted(p[i] for i in path)) for p in maps.tolist() for path in blocks}
            for case in sorted(cases):
                pool=(1<<4096)-1
                for i in case:pool &= adj[i]
                P=pool>>1024&M
                for path in cliques(P,k,G,N):
                    U=pool
                    for j in path:U &= adj[1024+j]
                    calls+=1
                    for t in cliques(U,14,adj,H):
                        raise AssertionError("32-clique")
            print('wide rows', k, len(blocks),len(cases),calls,flush=True)

    def bound99(raw, maps, adj):
        """No size-32 set with a row and a column of size nine, given get9 output."""
        # Expand normalized suffix lists under all symbol permutations. Repeated
        # lists are harmless. Sort each list by last digit and put its zeros first.
        # The zero group will be the shared cell after relabeling or reversal.
        maps = maps.astype(np.int32)
        z = np.vstack([pi[raw] for pi in maps]).astype(np.int16)
        z = np.take_along_axis(z, np.argsort(z % 4, axis=1), axis=1)
        mult = np.sum(z % 4 == 0, axis=1)
        assert max(mult) == 4 and min(mult) == 0
        # Common candidate masks for row 0, one per word.
        A = np.packbits(B[:, :1024], axis=1)
        def joins(R,C):
            # Boolean relation of a column completion to all single row words.
            Y = A[C[:,0]]
            for v in C.T[1:]:
                Y &= A[v]
            X = np.packbits(np.unpackbits(Y, axis=1).T, axis=1)
            # Boolean relation of row completions to column completions.
            Z = X[R[:,0]]
            for v in R.T[1:]:
                Z &= X[v]
            i,j = np.nonzero(Z)
            ii,jj = np.nonzero(np.unpackbits(Z[i,j,None], axis=1))
            return R[i[ii]].tolist(), C[8*j[ii]+jj].tolist()

        # Try n-1 independent sets. If any vertices remain uncovered, one of
        # them must occur, so branch on the first selected uncovered vertex.
        bits = [1<<i for i in range(4096)]
        nonnbr = [~(v | bits[i]) for i,v in enumerate(adj)]
        def cover(p,n):
            if p.bit_count() < n: return
            if n == 1: raise AssertionError('size 32')
            total = p
            for _ in range(n-1):
                q = p
                while q:
                    i = q.bit_length()-1
                    p ^= bits[i]
                    q &= nonnbr[i]
                if not p: return
            while p:
                i = p.bit_length()-1
                p ^= bits[i]
                total ^= bits[i]
                cover(total & adj[i],n-1)

        rev = np.array([sum(((x>>(2*j))&3)<<(2*(5-j)) for j in range(6))
                        for x in range(4096)], dtype=np.int32)
        rev4 = rev[:1024:4] // 4
        row = (1<<1024)-1
        col = ((1<<4096)-1)//15
        for m in range(5):
            # Index nine-sets by the sorted tuple of four-digit middle strings
            # in the cell with last digit zero. The dictionary entries retain
            # just the 9-m other words of the line.
            L = z[mult==m]
            mid = np.sort(L[:,:m]//4,axis=1)
            keys = mid @ (256**np.arange(m,dtype=np.int64))
            order = np.argsort(keys)
            keys = keys[order]
            mid = mid[order]
            wings = L[order,m:]
            ix = np.r_[0,1+np.flatnonzero(keys[1:] != keys[:-1]),len(keys)]
            groups = {tuple(mid[i].tolist()): wings[i:j] for i,j in zip(ix,ix[1:])}
            # Normalize the crossing to (0,b). Row suffixes are relabelled by
            # XOR b on each symbol. Column suffixes get prefix b and reversal.
            for b in (0,1):
                rename = np.arange(1024,dtype=np.int32) ^ (0x155*b)
                # The stabilizer fixes 0,b or reverses, XORs b, then fixes 0,b.
                direct = maps[:(2 if b else 6),:256]
                transforms = np.vstack((direct,direct[:,rev4 ^ (0x55*b)])).tolist()
                seen = joined = 0
                for cell,rows in groups.items():
                    seed = tuple(sorted(i ^ (0x55*b) for i in cell))
                    if any(tuple(sorted(p[i] for i in seed)) < seed for p in transforms):
                        continue
                    colkey = tuple(sorted(int(rev4[i]) for i in seed))
                    cols = groups.get(colkey)
                    if cols is None: continue
                    R,C = joins(rename[rows],rev[cols+1024*b])
                    seen += 1
                    p = ~(row | (col<<b))
                    for i in seed:
                        p &= adj[4*i+b]
                    for r,c in zip(R,C):
                        q = p
                        for v in r+c:
                            q &= adj[v]
                        cover(q,14+m)
                    joined += len(R)
                print("9x9",m,b,seen,joined,flush=True)
    def imbalance(raw, maps):
        """Exclude a nine-word column when all four rows have size eight.

        raw comes from get9. In every raw row, a group of m = 3 or 4 suffixes
        ending in 0 comes first. Reverse all suffixes to form length-5 prefixes
        with that group starting in 0. Append each possible common last symbol
        d. Rename symbols to send d to 0. Among such renamings choose one
        minimizing the sorted list of m shared length-5 suffixes, for batching.
        The other 9-m words are kept as full word indices. No symmetry is
        imposed on the desired code.
        """
        rev = np.arange(1024).reshape((4,) * 5).T.ravel()
        A=booladj.copy()
        A[:,::4]=False
        A=np.packbits(A,axis=1,bitorder='little').view('<u8').reshape(-1,4,16)
        G8=A[:1024,0]
        seen = joins = 0
        for m in (3, 4):
            R = raw[(raw[:, 3] % 4 == 0) == (m == 4)]
            prefix = rev[R]
            batch = []
            for d in range(4):
                # maps[p,x] applies a simultaneous alphabet permutation to
                # five digits of x. Its low digit gives the image of x%4.
                w = np.empty((len(R), 10), dtype=np.int16)
                for order, p in enumerate(maps[maps[:, d] % 4 == 0]):
                    s = np.sort((4 * p[prefix[:, :m]]) % 1024, axis=1)
                    key = s @ (1024 ** np.arange(m-1, -1, -1, dtype=np.int64))
                    if order == 0:
                        best = key
                        pick = np.ones(len(key), dtype=bool)
                    else:
                        pick = key < best
                        best[pick] = key[pick]
                    w[pick, :m] = s[pick]
                    w[pick, m:9] = 4 * p[prefix[pick, m:]]
                    w[pick, 9] = p[0] % 4
                if m==3:
                    # If the column also has another group of at least three words
                    # in one row, prefer a group of four. Break ties at three by
                    # the number of compatible suffixes in that group's row.
                    # All scores are invariant under global renaming. Keep ties.
                    def degree(S):
                        P=G8[S[:,0]]&G8[S[:,1]]&G8[S[:,2]]
                        return np.bitwise_count(P).sum(axis=1,dtype=np.int32)
                    good=np.ones(len(w),dtype=bool)
                    aa=w[:,3:9]
                    for x in range(4):
                        same=(aa>>10)==x
                        n=same.sum(axis=1)
                        good[n>3]=False
                        z=np.flatnonzero(n==3)
                        other=aa[z][same[z]].reshape(-1,3)&1023
                        good[z]&=degree(w[z,:3])<=degree(other)
                    w=w[good]
                batch.append(w)
            Z = np.concatenate(batch)
            Z = Z[np.lexsort(Z[:, :m].T[::-1])]
            breaks = np.flatnonzero(np.any(Z[1:, :m] != Z[:-1, :m], axis=1)) + 1
            for w in np.split(Z, breaks):
                seen += len(w)
                seed=w[0,:m].tolist()
                Q=M^(M//15)
                for i in seed:Q&=G[i]
                V=np.unpackbits(np.frombuffer(Q.to_bytes(128,'little'),dtype='u1'),bitorder='little').nonzero()[0]
                Q=booladj[V[:,None],V]
                # Each row of Z indexes the remaining (8-m) suffixes.
                Z=line_sets(Q,V,m)
                # Check which nine-word columns allow each single suffix.
                # Use intersected masks to list all compatible joins.
                full=V[:,None]+(w[:,9].astype(np.int32)<<10)
                fit=booladj[full,w[:,m]]
                for x in w[:,m+1:9].T:fit&=booladj[full,x]
                idx=np.packbits(fit,axis=1,bitorder='little')
                X=idx[Z[:,0]]
                for j in range(1,8-m):
                    X&=idx[Z[:,j]]
                i,j=positions(X)
                joins+=len(i)
                # Mark possible words in the other rows, excluding column 0.
                # The completed row is skipped by giving it demand zero.
                ZB=w[:,9].astype(np.int32)<<10
                pack=A[ZB+w[:,0]]
                for f in range(1,m):pack &= A[ZB+w[:,f]]
                for f in range(m,9):pack &= A[w[:,f]]
                need=np.zeros((len(w),4),dtype=np.int32)
                for v in range(4):need[:,v]=8-(w[:,m:9]>>10==v).sum(axis=1)
                need[np.arange(len(w)),w[:,9]]=0
                avail=V[Z]
                cc=A[avail[i,0]+ZB[j]]
                for f in range(1,8-m):cc&=A[avail[i,f]+ZB[j]]
                cc&=pack[j]
                req=need[j]
                screen(cc,req)
        print('9x8', seen, joins, flush=True)

    def cell4():
        """Rule out any cell with four words given all margins equal eight."""
        rev=np.arange(4096).reshape((4,) * 6).T.ravel()
        def fours(P):
            while P:
                a = P.bit_length() - 1
                P ^= 1 << a
                Q = P & adj[a]
                while Q:
                    b = Q.bit_length() - 1
                    Q ^= 1 << b
                    R = Q & adj[b]
                    while R:
                        c = R.bit_length() - 1
                        R ^= 1 << c
                        S = R & adj[c]
                        while S:
                            d = S.bit_length() - 1
                            S ^= 1 << d
                            yield (d,c,b,a)

        def reps(b, M):
            # Anchor at (0,b), b=0 or 1. Under reversal xor each symbol by b
            # to restore these endpoints. All maps are graph automorphisms.
            group = []
            for p in permutations(range(4)):
                if (p[0], p[b]) != (0,b): continue
                f = [b + 4*(64*p[i]+16*p[j]+4*p[k]+p[h]) for i,j,k,h in product(range(4), repeat=4)]
                g = [b + 4*(64*p[h^b]+16*p[k^b]+4*p[j^b]+p[i^b]) for i,j,k,h in product(range(4), repeat=4)]
                group += [f,g]
            for seed in fours(M):
                if all(tuple(sorted(t[i >> 2] for i in seed)) >= seed for t in group):
                    yield seed


        def wings(P):
            V=np.unpackbits(np.frombuffer(P.to_bytes(512,'little'),dtype='u1'),bitorder='little').nonzero()[0]
            Q=booladj[V[:,None],V]
            return V[line_sets(Q,V,4)]
        def packed(G):
            return np.packbits(G,axis=1,bitorder='little').view('<u8').reshape(-1,4,16)
        def neighbors(A,V,p):
            x=A[V[:,0]].copy()
            for w in V.T[1:]:x&=A[w]
            x&=p
            return x
        A=packed(booladj)
        row=M
        H=np.arange(4)
        for b in (0,1):
            col = sum(1<<i for i in range(b,4096,4))
            nseed = nrow = ncol = njoin = 0
            for seed in reps(b, row & col):
                nseed+=1
                common=adj[seed[0]]&adj[seed[1]]&adj[seed[2]]&adj[seed[3]]
                R=wings(common&row&~col)
                C=wings(common&col&~row)
                nrow+=len(R);ncol+=len(C)
                if not len(R) or not len(C):continue
                # Select all compatible combinations of R and C.
                ids,inv=np.unique(R,return_inverse=True)
                fit=booladj[ids[:,None],C[:,0]]
                for x in C.T[1:]:fit&=booladj[ids[:,None],x]
                fit=np.packbits(fit,axis=1,bitorder='little')
                ok=fit[inv[:,0]]
                for x in inv.T[1:]:ok&=fit[x]
                i,j=positions(ok)
                njoin+=len(i)
                if not len(i):continue
                need=8-((C[:,:,None]>>10)==H).sum(axis=1,dtype=np.int16)
                need[:,0]=0
                base=np.frombuffer((common&~(row|col)).to_bytes(512,'little'),dtype='<u8').reshape(4,16)
                cc=neighbors(A,R,base)[i]&neighbors(A,C,base)[j]
                req=need[j]
                need2=8-((R[:,:,None]%4)==H).sum(axis=1,dtype=np.int16)
                need2[:,b]=0
                req2=need2[i]
                c=~((M<<(1024*b)) | ((1<<4096)-1)//15)
                for f in seed:c &= adj[rev[f]]
                base2=np.frombuffer(c.to_bytes(512,'little'),dtype='<u8').reshape(4,16)
                c2=neighbors(A,rev[R],base2)[i]&neighbors(A,rev[C],base2)[j]
                s1=np.bitwise_count(cc).sum(axis=2,dtype=np.int32)
                s2=np.bitwise_count(c2).sum(axis=2,dtype=np.int32)
                x=((s2-6*req2+2000*(req2==0)).min(axis=1)<(s1-6*req+2000*(req==0)).min(axis=1))
                cc[x]=c2[x]
                req[x]=req2[x]
                screen(cc,req)
            print("cell4", b, nseed, nrow, ncol, njoin, flush=True)
            assert (nseed,nrow,ncol,njoin)==[(169,23989,22068,502315),(447,62534,55153,997071)][b]


    raw,maps=get9()
    wide(adj,raw,maps)
    bound99(raw,maps,adj)
    imbalance(raw,maps)
    cell4()


# Case C: two triples in the same line

def wing_data(adj_bool):
    """Generate 5 remaining words for 3,2,2,1 lines using the exact length-five compatibility graph."""
    # Within a shared-endpoint line the common letters cancel.
    g = adj_bool[:1024, :1024].copy()
    rev5 = np.arange(1024, dtype=np.int32).reshape((4,)*5).T.flatten()
    cells = [np.arange(b,1024,4,dtype=np.int32) for b in range(4)]
    pairs = [c[np.transpose(np.triu(g[b::4,b::4],1).nonzero())] for b,c in enumerate(cells)]
    def wings3221(T, column=False):
        a,b,c = T
        if column:
            first = a % 4
            a,b,c = rev5[a>>2],rev5[b>>2],rev5[c>>2]
        else:
            first = a >> 10
            a,b,c = a%1024,b%1024,c%1024
        v = g[a] & g[b] & g[c]
        J = [i for i in range(4) if i != a%4]
        sing = [cells[i][v[i::4]] for i in J]
        pair = []
        for i in J:
            p = pairs[i]
            pair.append(p[v[p[:,0]] & v[p[:,1]]])
        av = [g[p[:,0]] & g[p[:,1]] for p in pair]
        answer = []
        for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
            p,q,r = pair[i],pair[j],sing[k]
            x,y = np.nonzero(av[i][:,q[:,0]] & av[i][:,q[:,1]])
            l,h = np.nonzero(av[i][:,r][x] & av[j][:,r][y])
            answer.append(np.column_stack((p[x[l]],q[y[l]],r[h])))
        A = np.concatenate(answer)
        if column:
            return 4*rev5[A]+first
        return A+1024*first
    return wings3221

# Double-triple module. All auxiliary routines are local to avoid touching other branches.
def double_triple(B,adj):
    from itertools import permutations
    from time import process_time
    t0=process_time()
    def triplet(B):
        x,y=np.nonzero(np.triu(B[0:1024:4,0:1024:4],1))
        g=B[0:1024:4,0:1024:4]
        h,z=np.nonzero(g[x]&g[y]&(np.arange(256)>y[:,None]))
        return np.column_stack((x[h],y[h],z)).astype(np.int32)
    def two_triples(B,T):
        avail=B[:1024,:1024]
        a,b,c=4*T.T
        H=avail[a]&avail[b]&avail[c]
        out=[]
        fold=np.zeros((1024,1024),dtype=np.bool_)
        fold[np.ix_(np.arange(1024)%4>=2,np.arange(1024)%4>=2)]=True
        fold &= np.arange(1024)[:,None]>np.arange(1024)
        fold &= avail
        # Choose all compatible triples in cells ending 0,1. For each,
        # use a zero-padded table to enumerate a compatible residual pair
        # from the cells ending 2,3. The zero index is outside both cells.

        for lo in range(0,len(T),500):
            s=H[lo:lo+500,1::4]
            i,j,k=T.T
            l,r=np.nonzero(s[:,i]&s[:,j]&s[:,k])
            l+=lo
            for pos in range(0,len(l),1000):
                u,v=l[pos:pos+1000],r[pos:pos+1000]
                W=H[u]&avail[a[v]+1]&avail[b[v]+1]&avail[c[v]+1]
                W[:,0::4]=False;W[:,1::4]=False
                i,j=np.nonzero(W)
                if not len(i):continue
                nr=W.sum(1)
                pos=np.cumsum(nr)
                w=np.zeros((len(W),nr.max()),np.int32)
                w[i,np.arange(len(i))-(pos-nr)[i]]=j
                k,tiny=np.nonzero(fold[j[:,None],w[i]])
                z=w[i[k],tiny]
                out.append(np.column_stack((u[i[k]],v[i[k]],j[k],z)).astype(np.int32))
        return np.concatenate(out)
    def reducers(B,T,Y,first):
        # An endpoint permutation sends both heavy column labels to {0,1}.
        # First symbol 0 represents equality with one of them. Symbol 2
        # represents inequality with both. Within these normal forms we
        # keep one orientation of the two 3-word sets, retaining ties.
        def trans(pi):
            ids=np.arange(256,dtype=np.int32)
            u=sum(np.array(pi)[ids>>i&3]<<i for i in range(0,8,2))
            vals=np.sort(u[T],1)@np.array([65536,256,1])
            return vals.argsort().argsort().astype(np.int32)
        if first==0:
            v=trans([0,1,3,2])
            a,b=Y[:,:2].T
            return Y[(a<v[a])|((a==v[a])&(b<=v[b]))]
        if first==2:
            v=trans([1,0,2,3])
            a,b=Y[:,:2].T
            return Y[a<=v[b]]
    def make_C(T,Y,B):
        ii=np.arange(4096,dtype=np.int32)
        rev=np.arange(4096,dtype=np.int32).reshape((4,)*6).T.ravel()
        # lookup array transforming triples
        keys=T@np.array([65536,256,1])
        def apply_pi(pi):
            pi=np.array(pi,dtype=np.int32)
            return sum(pi[ii>>i&3]<<i for i in range(0,12,2))
        lookups={}
        for pi in permutations(range(4)):
            z=apply_pi(pi)[rev]
            inv=np.argsort(z).astype(np.int32)
            a=pi.index(0)
            im=np.sort((z[T*4+1024*a]>>2)&255,axis=1)
            e=keys.searchsorted(im@np.array([65536,256,1]))
            lookups.setdefault(a,[]).append((e,z,inv))
            # for row ending 0, second triple always mapped to 1,2 or 3
        F=wing_data(B)
        source=np.r_[0,np.cumsum(np.bincount(Y[:,0],minlength=len(T)))]
        if not np.all(Y[1:,0]>=Y[:-1,0]):raise ArithmeticError("catalogue order")
        # After reversal, normalize the fixed column to a full row, with
        # designated triple in ending 0. Another triple must be in 1,2,3.
        # Map the desired second label to 1 by a transposition q, look up
        # the transformed first triple, and map the five words back by q.
        other=[]
        for p in ([0,1,2,3],[0,2,1,3],[0,3,2,1]):
            q=apply_pi(p)
            order=keys.searchsorted(np.sort(q[T],axis=1)@np.array([65536,256,1]))
            other.append((q,order))
        def getbase(j):
            ans=[F(T[j]*4)]
            for q,order in other:
                i=order[j]
                r=Y[source[i]:source[i+1]]
                W=np.column_stack((T[r[:,1]]*4+1,r[:,2:]))
                ans.append(q[W])
            return np.vstack(ans)
        allkeys=np.stack([v[0] for v in lookups[0]])
        idx=np.unique(allkeys.min(axis=0))

        D=[getbase(j) for j in idx]
        starts=np.r_[0,np.cumsum([len(x) for x in D])]
        Z=np.concatenate(D).astype(np.uint16)
        del D
        pos=dict(zip(idx,range(len(idx))))
        # For each canonical column triple t with intersection row 0,
        # record which full list in Z maps to its transverse extensions.
        u=np.array([pos[j] for j in allkeys.min(axis=0)])
        offset=starts[u]
        size=starts[u+1]-offset
        ix=allkeys.argmin(axis=0)
        if size.max()>=65536:raise ArithmeticError("16-bit list identifier")
        invlist=np.stack([v[2] for v in lookups[0]])
        return offset,size,ix,invlist,Z
    def ranges(X,n):
        p=X.argsort(kind='stable')
        ends=np.r_[0,np.cumsum(np.bincount(X,minlength=n))]
        for k in np.flatnonzero(np.diff(ends)):
            yield k,p[ends[k]:ends[k+1]]

    def packrows(mask):
        return np.packbits(mask.T.copy(),axis=1,bitorder='little')
    def hits(P):
        # Search for set bits. The aligned prefix is scanned in 64-bit chunks.
        v=P.ravel()
        n=len(v)//8
        groups=np.flatnonzero(v[:8*n].view(np.uint64))
        if not len(groups) and not v[8*n:].any():
            return np.empty(0,np.intp),np.empty(0,np.intp)
        which=(8*groups[:,None]+np.arange(8)).ravel()
        where=np.concatenate((which[v[which]!=0],8*n+np.flatnonzero(v[8*n:])))
        i,j=divmod(where,P.shape[1])
        l,h=np.nonzero(np.unpackbits(P[i,j,None],axis=1,bitorder='little'))
        return i[l],j[l]*8+h
    def match(C,word,B):
        # bool C5 x words
        G=B[word,C[0,0]%4::4].T.copy()
        m=G[C[:,0]>>2]
        for j in range(1,5):
            m&=G[C[:,j]>>2]
        return m

    def close(stars, col0):
        first=0
        avail=((1<<4096)-1) ^ (sum(1<<(4*i) for i in range(1024))*(2+(1<<col0)))
        avail &= ~(((1<<1024)-1)<<(1024*first))
        rm=[((1<<1024)-1)<<(1024*i) for i in range(4)]
        def cover(P,mask,m,rest):
            # For the chosen row all remaining words form a clique.
            # In the other rows retain every neighbor as a candidate.
            while mask.bit_count()>=m:
                x=mask.bit_length()-1
                mask^=1<<x
                Q=P&adj[x]
                if m>1:cover(Q,mask&Q,m-1,rest)
                elif rest:
                    n,r=rest[0]
                    cover(Q,Q&rm[r],n,rest[1:])
                else:
                    raise AssertionError('unexpected 32 words')
        for v in stars.tolist():
            n=[8]*4
            P=avail
            for x in v:
                n[x>>10]-=1
                P &= adj[x]
            # With both triple-columns completed and the horizontal line
            # full, the remaining three rows each need 2 or more symbols.
            m=max(n)
            r=n.index(m)
            M=P&rm[r]
            if M.bit_count()<m:continue
            rest=sorted(((n[i],i) for i in range(4) if i!=first and i!=r),reverse=True)
            cover(P,M,m,rest)
    def prepass(T,Y,B,offset,size,ix,invlist,Z):
        # Normalize the two kinds of row intersections. Initial equals a
        # heavy column (0), or differs from both (2 mapped to initial 0).
        ids=np.arange(4096,dtype=np.int32)
        def image(pi):
            return sum(np.asarray(pi,dtype=np.int32)[ids>>s&3]<<s for s in range(0,12,2))
        W=[]
        for a in (0,2):
            R=reducers(B,T,Y,a)
            w=np.column_stack((T[R[:,0]]*4, T[R[:,1]]*4+1,R[:,2:]))+1024*a
            W.append(image([2,1,0,3])[w] if a else w)
        W=np.concatenate(W);del R,w
        N=len(T)
        masks=np.stack([image(p) for p in permutations(range(4)) if p[0]==0])
        inverse=masks.argsort(axis=1).astype(np.int32)
        keys=T@np.array([65536,256,1])
        E=keys.searchsorted(np.sort(masks[:,T],axis=-1)@np.array([65536,256,1]))
        canon=np.stack([np.where((masks[:,b]==int(b!=0))[:,None],E,2*N) for b in range(4)])
        kmap=canon.min(axis=1)+N*np.array([0,1,1,1])[:,None]
        pmap=canon.argmin(axis=1)
        # Incidence i = 2 * row index + endpoint slot. Relabel fixing
        # the initial symbol and bringing the heavy final symbol to
        # 0 (equal endpoints) or 1 (distinct). Choose a least triple.
        tr=W[:,:6].reshape(-1,3)
        t=keys.searchsorted(np.sort(tr>>2,axis=-1)@np.array([65536,256,1]))
        labels=tr[:,0]%4
        K=kmap[labels,t].astype(np.int32)
        P=pmap[labels,t].astype(np.int32)
        U=np.stack((W[:,3:8],W[:,[0,1,2,6,7]]),axis=1).reshape(-1,5)
        U=masks[P[:,None],U]
        # For each incidence i of a row with a heavy column, collect
        # the candidate 5-word column additions that fit the row.
        lengths=np.zeros(len(P),dtype=np.int32)
        starts=np.zeros(len(P),dtype=np.int64)
        out=[]; cur=0
        for k,s in ranges(K,2*N):
            c,j=divmod(k,N)
            if not size[j]:continue
            C=(invlist[ix[j],Z[offset[j]:offset[j]+size[j]]]&~3)+c
            u=U[s]
            x=np.flatnonzero(np.bincount(u.ravel(),minlength=1024))
            ind=np.empty(1024,np.int32);ind[x]=np.arange(len(x))
            h=ind[u]
            mask=packrows(match(C,x,B))
            temp=mask[h[:,0]]
            for b in range(1,5):temp &= mask[h[:,b]]
            i,l=hits(temp)
            lens=np.bincount(i,minlength=len(h))
            lengths[s]=lens
            starts[s]=cur+np.cumsum(lens)-lens
            out.append(l.astype(np.uint16))
            cur+=len(l)
        del U,canon,labels,kmap,pmap,t
        data=np.concatenate(out);del out
        if len(data)!=117606945 or len(W)!=1920528:raise ArithmeticError("row-to-column totals")
        print("double first",len(W),len(data),round(process_time()-t0,3),flush=True)
        return W,masks,inverse,K,P,lengths,starts,data
    def join(T,B,offset,size,ix,invlist,Z,W,masks,inverse,K,P,lengths,starts,data):
        N=len(T)
        def expand(s):
            num=lengths[s]
            rid=np.repeat(np.arange(len(s)),num)
            where=starts[s]+num-np.cumsum(num)
            return rid,data[where[rid]+np.arange(len(rid))]
        # Group by column with MORE options, thereby iterating fewer
        # times over options of its partner. Ties choose second.
        n0,n1=lengths[0::2],lengths[1::2]
        idx=np.flatnonzero((n0>0)&(n1>0))
        ix2=2*idx+(n0[idx]<=n1[idx])
        ix1=ix2^1
        if len(idx)!=1326852:raise ArithmeticError("active row count")
        # For every smaller-side option convert directly from the
        # normalized list Z to the alphabet of the larger side.
        zmap=np.stack([a[b[c]&~3] for a in masks for b in inverse for c in invlist])
        j1=K[ix1]%N
        offs=offset[j1]
        mp=(P[ix2]*6+P[ix1])*6+ix[j1]
        col=masks[P[ix2],W[idx,3*(ix1%2)]%4]
        num=0
        pending=[]
        for k,s in ranges(K[ix2],2*N):
            c,j=divmod(k,N)
            r,y=expand(ix2[s])
            good=np.flatnonzero(np.bincount(y,minlength=size[j]))
            C=(invlist[ix[j],Z[offset[j]+good]]&~3)+c
            lookup=np.empty(size[j],np.int32)
            lookup[good]=np.arange(len(good))
            U=np.zeros((len(s),len(good)),bool)
            U[r,lookup[y]]=True
            U=np.packbits(U,axis=1,bitorder='little')
            L,z=expand(ix1[s])
            I=s[L]
            d=zmap[mp[I,None],Z[offs[I]+z]]+col[I,None]
            # Full coverage for this orientation. H encodes candidate
            # larger-side extensions for each smaller-side extension.
            H=U[L]
            x=np.flatnonzero(np.bincount(d.ravel(),minlength=4096))
            pos=np.empty(4096,np.int32);pos[x]=np.arange(len(x))
            z=pos[d]
            # M marks compatible combinations of five-word arms and
            # individual words. Compute across x in packed bytes, then
            # transpose bits in 512-row tiles to put the bits across C.
            mask=np.empty((len(x),H.shape[1]),np.uint8)
            G=B[x,c::4].T.copy()
            G=np.packbits(G,axis=1,bitorder='little')
            m=G[C[:,0]>>2]
            for i in range(1,5):m &= G[C[:,i]>>2]
            for j in range(0,len(C),512):
                mask[:,j//8:j//8+64]=np.packbits(np.unpackbits(m[j:j+512],axis=1,count=len(x),bitorder='little').T.copy(),axis=1,bitorder='little')
            for b in range(5):H &= mask[z[:,b]]
            l,q=hits(H)
            if len(l):
                num+=len(l)
                J=I[l]
                V=inverse[P[ix2[J],None],np.column_stack((d[l],C[q]))]
                pending.append(np.column_stack((W[idx[J]],V)))
                if len(pending)>=128:
                    A=np.vstack(pending)
                    close(A[A[:,0]%4==0],0)
                    close(A[A[:,0]%4==2],2)
                    pending.clear()
        if pending:
            A=np.vstack(pending)
            close(A[A[:,0]%4==0],0)
            close(A[A[:,0]%4==2],2)
        print('double both',num,round(process_time()-t0,3),flush=True)
        if num!=561098:raise ArithmeticError("paired column total")
        return num
    T=triplet(B)
    Y=two_triples(B,T)
    if len(T)!=18976 or len(Y)!=1920528:raise ArithmeticError("double triples")
    M=make_C(T,Y,B)
    print("double base",len(T),len(Y),round(process_time()-t0,3),flush=True)
    J=prepass(T,Y,B,*M)
    return join(T,B,*M,*J)


# Case D: at most one triple per line and at least one triple

def seeds3221(B):
    """One triple per orbit. Relabel and possibly reverse to cell (0,0) or (0,1)."""
    from itertools import permutations
    cell=B[:1024:4,:1024:4]
    u,v=np.nonzero(np.triu(cell,1))
    j,w=np.nonzero(cell[u]&cell[v]&(np.arange(256)>v[:,None]))
    base=np.column_stack((u[j],v[j],w)).astype(np.int32)
    powers=np.array([1,4,16,64],np.int32)
    digits=np.arange(256)[:,None]//powers % 4
    score=np.array([65536,256,1],np.int32)
    x=base@score
    reps=[]
    for b in (0,1):
        ok=np.ones(len(x),bool)
        for pi in permutations(range(4)):
            for rev in (0,1):
                if pi[b if rev else 0]!=0 or pi[0 if rev else b]!=b:continue
                image=np.array(pi,np.int32)[digits]@(powers[::-1] if rev else powers)
                ok &= x<=np.sort(image[base],axis=1)@score
        reps.append(4*base[ok]+b)
    if tuple(map(len,reps))!=(1662,4838):raise ArithmeticError("triple orbits")
    return np.vstack(reps)

def wings3221(B):
    """Return a function mapping a full triple T into all R and C arms."""
    from itertools import permutations
    # A fixed first cancels. Normalize the common last to zero by permuting
    # all symbols, then minimize the sorted triple to share generation.
    perms=np.array(list(permutations(range(4))),np.int32)
    powers=np.array([1,4,16,64,256],np.int32)
    w=np.arange(1024,dtype=np.int32)
    rev=w.reshape((4,)*5).T.ravel()
    go=perms[:,w[:,None]//powers % 4]@powers
    back=np.argsort(go,axis=1).astype(np.int32)
    rows=[np.flatnonzero(perms[:,b]==0) for b in range(4)]
    cache={}
    g=B[:1024,:1024].copy()
    pairs=[np.transpose(np.triu(g[b::4,b::4],1).nonzero()).astype(np.int32)*4+b for b in range(1,4)]
    def generate(a,b,c):
        valid=g[a]&g[b]&g[c]
        sing=[np.flatnonzero(valid[i::4]).astype(np.int32)*4+i for i in range(1,4)]
        pair=[p[valid[p[:,0]]&valid[p[:,1]]] for p in pairs]
        adj=[g[p[:,0]]&g[p[:,1]] for p in pair]
        out=[]
        for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
            p,q,r=pair[i],pair[j],sing[k]
            x,y=np.nonzero(adj[i][:,q[:,0]]&adj[i][:,q[:,1]])
            l,h=np.nonzero(adj[i][:,r][x]&adj[j][:,r][y])
            out.append(np.column_stack((p[x[l]],q[y[l]],r[h])))
        return np.vstack(out)
    def line(t,first,column):
        ids=rows[t[0]%4]
        triples=np.sort(go[ids][:,t],axis=1)
        key=triples[:,0]*1048576+triples[:,1]*1024+triples[:,2]
        i=key.argmin()
        h=key[i]
        if h not in cache:cache[h]=generate(*triples[i])
        restore=back[ids[i]]
        if column:return (4*rev[restore]+first)[cache[h]]
        return (restore+first*1024)[cache[h]]
    return lambda T:(line(T%1024,T[0]>>10,False),line(rev[T>>2],T[0]&3,True))

def intersect3221(B,R,C):
    # The canonical seed's first symbol is zero, so every row arm
    # word is below 1024. A column arm comprises words with common last.
    # Store one bit per target arm. A source word admits that arm if
    # compatible with all five members. AND all five source rows.
    if not len(R) or not len(C):return (np.empty(0,np.int32),)*2
    swapped=len(C)>len(R)
    if swapped:R,C=C,R
    x=np.flatnonzero(np.bincount(R.ravel()))
    if swapped:
        G=B[x,:1024].T.copy()
    else:
        G=B[x,C[0,0]%4::4].T.copy()
        C=C>>2
    A=G[C[:,0]]
    for i in range(1,5):A &= G[C[:,i]]
    chunks=(len(C)+63)//64
    if len(R)*chunks*64>=2**31:raise ArithmeticError("packed index too large")
    U=np.empty((4096,chunks),dtype='<u8')
    V=np.zeros((len(x),chunks*8),np.uint8)
    V[:,:(len(C)+7)//8]=np.packbits(A.T.copy(),axis=1,bitorder='little')
    U[x]=V.view('<u8')
    P=U[R[:,0]]
    for i in range(1,5):P &= U[R[:,i]]
    loc=np.flatnonzero(P!=0).astype(np.int32)
    mask=P.ravel()[loc]
    # For each nonempty block extract its lowest set bit, then
    # continue with the remaining bits. popcount(m ^ (m-1)) is
    # one plus the index of that bit. Padding bits are zero.
    co=[]
    while len(mask):
        reduced=mask-1
        shift=np.bitwise_count(mask^reduced)
        co.append((loc<<6)+shift-1)
        mask &= reduced
        ix=np.flatnonzero(mask)
        loc,mask=loc[ix],mask[ix]
    if not co:return (np.empty(0,np.int32),)*2
    qr=divmod(np.concatenate(co),64*chunks)
    return qr[::-1] if swapped else qr


def dense3221(B):
    # W indexes words by endpoint cell, then by middle symbols.
    W=np.arange(4096,dtype=np.int32).reshape(4,256,4).transpose(0,2,1)
    ri=np.arange(1,4,dtype=np.int32)
    ci=np.array([[1,2,3],[0,2,3]],np.int32)
    order=np.array([[1,2],[0,2],[0,1]],np.int32)
    M=[]; cell=[]
    for b in (0,1):
        w=W[1:,ci[b]].ravel()
        M.append(np.packbits(B[:,w].copy(order='C'),axis=1,bitorder='little').view('<u8'))
        row=ri[order][:,None,:,None]
        col=ci[b,order][None,:,None,:]
        cell.append((4*row+col).reshape(-1,4).astype(np.uint8).view('<u4').ravel())
    # Map relative dense-cell pairs to four-by-uint64 row indices in V,U.
    idx=(3*order[:,None,:,None]+order[None,:,None,:]).reshape(3,3,4)
    gatherR=idx.transpose(1,0,2).reshape(3,12)
    gatherC=idx.reshape(3,12)
    # Heuristic only. For each of the four middle first-symbol blocks,
    # encode the population in a nibble. Collisions beyond 15 candidates
    # affect ordering alone. Same-cell pairs require distinct blocks, so
    # estimate work by the number of cross-block pairs and the number
    # of vertices outside the last nonempty block.
    combinations=np.array(np.unravel_index(np.arange(65536),(16,16,16,16)),np.int32).T
    n=combinations.sum(1)
    pairs=(n*n-(combinations**2).sum(1))//2
    steps=n-combinations[np.arange(len(n)),(combinations>0).argmax(1)]
    score=(steps*2+pairs).astype(np.uint16)
    right=np.empty((8192,16),dtype=np.uint64)
    availtmp=np.empty((18000,36),np.uint64)
    def factory(T,R,C):
        b=T[0]&3
        A=M[b]; ids=cell[b]
        valid=A[T[0]]&A[T[1]]&A[T[2]]
        h=R[:,4]&3
        h=h-(h>b)
        d=(C[:,4]>>10)-1
        def avail(Q,cellindex):
            a=np.take(A,Q[:,0],axis=0,mode="clip")
            buf=availtmp[:len(Q)] if len(Q)<=len(availtmp) else np.empty_like(a)
            for i in range(1,5):
                np.take(A,Q[:,i],axis=0,mode="clip",out=buf)
                a&=buf
            a&=valid
            v=a.reshape(-1,9,4)
            f=v.view('V32').reshape(-1).take(9*np.arange(len(Q),dtype=np.int32)[:,None]+cellindex,mode='clip')
            return v.reshape(-1,3,3,4),f.view('<u8').reshape(-1,16)
        V,X=avail(R,gatherR[h])
        U,Y=avail(C,gatherC[d])
        def dense(I,J):
            c=h.take(I);r=d.take(J)
            n=len(I)
            F=np.take(X,3*I+r,axis=0,mode='clip')
            G=right[:n] if n<=len(right) else np.empty_like(F)
            np.take(Y,3*J+c,axis=0,mode='clip',out=G)
            F &= G
            Z=ids.take(3*r+c).view(np.uint8).reshape(-1,4)
            n=np.bitwise_count(F).view('<u4')
            a=(n|(n>>4))&0x00ff00ff
            s=score.take((a|(a>>8)).astype(np.uint16),mode='clip')
            k=np.empty((len(I),2),np.int32)
            k[:,0]=s[:,0]>s[:,3]
            k[:,0]*=3
            k[:,1]=s[:,1]>s[:,2]
            k[:,1]+=1
            return F.reshape(-1,4,4),Z,k
        return V,U,h,d,dense
    return factory

def packed3221(B):
    W=np.arange(4096,dtype=np.int32).reshape(4,256,4).transpose(0,2,1)
    M=np.packbits(B[:,W.ravel()].copy(),axis=1,bitorder='little').view('<u8').reshape(4096,4,4,4)
    return M
def table(B):
 G=B[:1024:4,:1024:4]
 mat=np.packbits(np.triu(G,1),axis=1,bitorder='little').view('<u8')
 P,Q=np.nonzero(np.triu(G,1))
 K=len(P)
 key=np.full(65536,-1,np.int32)
 key[P*256+Q]=np.arange(K)
 M=packed3221(B)
 buf=np.empty((2,4,4,K,4),'<u8')
 for i in range(4):
    A=M[P*4+i,0]&M[Q*4+i,0]
    buf[0,i]=A.transpose(1,0,2)
    D=M[P*4+1024*i,:,0]&M[Q*4+1024*i,:,0]
    buf[1,i]=D.transpose(1,0,2)
 if np.any(np.all(buf==np.uint64(2**64-1),axis=-1)): raise ArithmeticError("pair pool size")
 return M,mat,key,buf[0,0,0].copy(),buf.reshape(2,-1,4),K
def sumcount(u):
    return ((np.bitwise_count(u).view('<u4')*0x01010101)>>24).ravel()

def cybits(X):
    """Enumerate the set positions in the concatenation of uint64 blocks."""
    if X.size>(1<<25):raise ArithmeticError("block index overflow")
    q=(X.ravel()!=0).nonzero()[0]
    v=X.take(q)
    q=q.astype(np.int32)<<6
    a=[]
    while True:
        rest=v&(v-1)
        # v XOR rest isolates each low bit. Its predecessor has bit
        # count equal to the offset of that bit in the block.
        a.append(q+np.bitwise_count((v^rest)-1))
        nz=(rest!=0).nonzero()[0]
        if not nz.size:break
        q=q[nz];v=rest[nz]
        if len(nz)<100:
            # For a short tail, unpack all the remaining bits at once.
            w=np.unpackbits(v.view('u1'),bitorder='little').view(bool).nonzero()[0].astype(np.int32)
            a.append(q.take(w>>6)+(w&63))
            break
    return np.concatenate(a) if len(a)>1 else a[0]

def ph(X,G):
    """Enumerate every pair in each pool, using upper triangular adjacency."""
    mat=X.copy()
    # A compatible pair differs at the first middle digit, so the
    # larger vertex lies in a strictly later block of 64.
    mat[:,3]=0
    mat[:,2]*=X[:,3]!=0
    mat[:,1]*=(X[:,2]|X[:,3])!=0
    w=cybits(mat)
    Y=X.take(w>>8,axis=0)&G.take(w&255,axis=0)
    z=cybits(Y)
    a=w.take(z>>8)
    return a>>8,a&255,z&255

def close3221(adj):
    # Recheck the original 13-word union for every survivor, forgetting
    # the two temporary pairs. Cover every remaining full row.
    mask = (1<<1024)-1
    col = ((1<<4096)-1)//15
    bit = [1<<i for i in range(1024)]
    row = [x & mask for x in adj[:1024]]
    nonedge = [x ^ mask ^ bit[i] for i,x in enumerate(row)]
    def fill(p,need,offset,full,rest):
        if p.bit_count()<need:return
        left=p
        for _ in range(need-1):
            q=left
            while q:
                x=q.bit_length()-1
                left ^= bit[x]
                q &= nonedge[x]
            if not left:return
        while left:
            x=left.bit_length()-1
            left ^= bit[x]
            p ^= bit[x]
            f=full & adj[offset+x]
            if need>1:
                fill(p & row[x],need-1,offset,f,rest)
            else:
                if not rest:raise ArithmeticError("32 words in 3221")
                _,k,i=rest[0]
                fill((f>>i)&mask,k,i,f,rest[1:])
    def verify(base,R,C):
        for v in R:base &= adj[v]
        for v in C:base &= adj[v]
        single=C[4]>>10
        lines=[]
        for r in (1,2,3):
            k=6+(r==single)
            n=((base>>(1024*r))&mask).bit_count()
            if n<k:return
            lines.append((n-5*k,k,1024*r))
        lines.sort()
        _,k,i=lines[0]
        fill((base>>i)&mask,k,i,base,lines[1:])
    return verify

def singles(B,adj):
 batch=8192
 verify=close3221(adj)
 t=time.process_time
 start=t()
 M,G,key,same,pair,K=table(B)
 Gfull=M[:1024:4,0,0].copy()
 sgraph=np.stack([M[:1024].reshape(256,4,4,4,4)[:,:,0].transpose(1,2,0,3),M[::4].reshape(4,256,4,4,4)[:,:,:,0].transpose(0,2,1,3)]).reshape(-1,4)
 gen=wings3221(B);seq=seeds3221(B)
 total=nr=nc=nj=keep=nseed=0
 prep=dense3221(B)
 ar=np.array([[1,2,0],[0,2,1],[0,1,2]],np.int32)
 sr=(ar+1)[:,2]; offs=np.arange(batch,dtype=np.int32)*4
 for nn,T in enumerate(seq):
    R,C=gen(T);II,JJ=intersect3221(B,R,C)
    if nn%500==0: print('single triples',nn,nj,keep,round(t()-start,2),flush=True)
    nseed+=1; nr+=len(R);nc+=len(C);nj+=len(II)
    if not len(II):continue
    root=~(((1<<4096)-1)//15<<int(T[0]&3))
    for word in T.tolist():root &= adj[word]
    b=int(T[0]&3); sc=(ar+(ar>=b))[:,2]
    V,U,h,d,dense=prep(T,R,C)
    V=V.reshape(-1,4);U=U.reshape(-1,4)
    for pos in range(0,len(II),batch):
        I,J=II[pos:pos+batch],JJ[pos:pos+batch]
        # Of the remaining nine cells, four meet two lines which each
        # already carry a pair. Select one cell from each diagonal of
        # this 2 by 2 square. They share a row or column and that line
        # still needs six words. At least one selection has a pair.
        F,ids,ix=dense(I,J)
        ix+=offs[:len(I),None]
        idx=ix.ravel(); ids=ids.ravel().astype(np.int32)
        F=F.reshape(-1,4)
        if not len(F):continue
        X=F.take(idx,0)
        p,x,y=ph(X,G)
        z=idx.take(p); k=key.take((x<<8)+y)
        # The local cell index is binary. XOR 1 or 2 to move to
        # the adjacent dense cell in the row or column respectively.
        # Both must have a common neighbor of this pair.
        a=ids.take(z); yc=ids.take(z^1)&3; zr=ids.take(z^2)>>2
        c=a&3;r=a>>2
        Y=F.take(z^1,0);Y &=pair[0].take((c*4+yc)*K+k,0)
        Z=F.take(z^2,0);Z &=pair[1].take((r*4+zr)*K+k,0)
        ny=sumcount(Y);nz=sumcount(Z)
        good=np.flatnonzero((ny!=0)&(nz!=0))
        Q=z.take(good); H=Q>>2; k=k.take(good)
        l=I.take(H);q=J.take(H)
        c=c.take(good);r=r.take(good)
        # In both directions the cell on the singleton line must
        # supply at least two members. The line needs four more total.
        amb=h.take(l);dmb=d.take(q)
        ra=3*(r-1)+amb; ta=3*dmb+c-(c>b)
        ac=sc.take(amb); tr=sr.take(dmb)
        A=V.take(l*9+ra,0);A &=U.take(q*9+ra,0);A &= pair[0].take((c*4+ac)*K+k,0)
        D=V.take(l*9+ta,0);D &=U.take(q*9+ta,0);D &= pair[1].take((r*4+tr)*K+k,0)
        E=F.take(Q,0);E &=same.take(k,0)
        na=sumcount(A);nt=sumcount(D);nx=sumcount(E)
        ny=ny.take(good);nz=nz.take(good)
        ok=np.flatnonzero((na>=2)&(nt>=2)&(nx+ny+na>=4)&(nx+nz+nt>=4))
        # Pick line having smaller sparse pool. Need a pair in sparse cell and ≥1 word in its adjacent dense.
        pick=((na*2+ny)>(nt*2+nz)).take(ok)
        P=np.where(pick[:,None],D.take(ok,0),A.take(ok,0))
        j,u,v=ph(P,G)
        ji=ok.take(j)
        col=pick.take(j).astype('i')
        ty=np.where(col,r.take(ji),c.take(ji))
        tsym=np.where(col,tr.take(ji),ac.take(ji))
        qq=good.take(ji)
        dn=np.where(col,zr.take(qq),yc.take(qq))
        ki=key.take((u<<8)+v)+16*K*col+tsym*(4*K)
        zp=pair.reshape(-1,4)
        W=F.take(Q.take(ji)^(1+col),0)
        W &=zp.take(ki+dn*K,0)
        W &=zp.take(16*K*col+ty*(4*K)+k.take(ji)+dn*K,0)
        ne=sumcount(W)
        # With four words fixed on this residual line, the other two
        # must include a word in the remaining dense cell. A sixth word
        # may be in any of the three cells but must be compatible.
        ee=np.flatnonzero(ne)
        e=ji.take(ee)
        Z1=P.take(j.take(ee),0)&same.take(ki.take(ee)%K,0)
        X1=E.take(e,0)&zp.take(ki.take(ee)+ty.take(ee)*K,0)
        nW=ne.take(ee)
        further=np.flatnonzero((nW+sumcount(Z1)+sumcount(X1))>=2)
        pp=ee.take(further)
        w=W.take(pp,0)
        w1=cybits(w)
        jj=w1>>8;u1=w1&255
        zz=pp.take(jj)
        ff=further.take(jj)
        o=col.take(zz);ds=dn.take(zz);ts=tsym.take(zz);ty1=ty.take(zz)
        GG=Gfull
        chk1=sumcount(w.take(jj,0)&GG.take(u1,0))
        chk2=sumcount(X1.take(ff,0)&sgraph.take(((o*4+ds)*4+ty1)*256+u1,0))
        chk3=sumcount(Z1.take(ff,0)&sgraph.take(((o*4+ds)*4+ts)*256+u1,0))
        out=np.flatnonzero((chk1+chk2+chk3)>0)

        if len(out):
            # Map the candidates back to the input cross, discarding repetitions.
            hit=np.unique(H[ji[zz[out]]])
            keep+=len(hit)
            for ri,ci in zip(R[I[hit]].tolist(), C[J[hit]].tolist()):
                verify(root,ri,ci)
 print('single triples totals',nseed,nr,nc,nj,keep,round(t()-start,3),flush=True)
 if (nseed,nr,nc,nj)!=(6500,15942759,20443551,494610815):raise ArithmeticError('single triple totals')


# Case E: exactly two in each cell

"""All endpoint cells contain two words.  Use the shared bool adjacency matrix."""

def uniform(adj):
    # Word = 1024 * first + 4 * middle + last. Cell = 4 * first + last.
    w=np.arange(4096,dtype=np.int32).reshape(4,256,4).transpose(0,2,1).reshape(16,256)
    I,J=np.nonzero(np.triu(adj[np.ix_(w[0],w[0])],1))
    K=len(I)
    pairs=w[:,np.stack([I,J],axis=1)]
    for cell in w:
        i,j=np.nonzero(np.triu(adj[np.ix_(cell,cell)],1))
        if not (np.array_equal(i,I) and np.array_equal(j,J)):
            raise ArithmeticError("in-cell graphs differ")

    # Identify orbits under all global relabellings and reversal.
    perm=np.array(list(itertools.permutations(range(4))),dtype=np.int32)
    powers=1<<np.arange(0,8,2)
    digits=np.arange(256)[:,None]//powers % 4
    maps=np.vstack([perm[:,digits]@order for order in (powers,powers[::-1])])
    mapped=np.minimum(maps[:,I],maps[:,J])*256+np.maximum(maps[:,I],maps[:,J])
    labels=I*256+J
    images=np.searchsorted(labels,mapped)
    if not np.array_equal(labels[images],mapped): raise ArithmeticError("bad pair maps")
    reverse=images[24]      # Reversal with identity alphabet map.
    index=np.empty((16,K),dtype=np.int32)
    for a,b in itertools.product(range(4),repeat=2):
        mapped_cells=np.r_[4*perm[:,a]+perm[:,b],4*perm[:,b]+perm[:,a]]
        index[4*a+b]=np.min(K*mapped_cells[:,None]+images,axis=0)
    reps,classes=np.unique(index.ravel(),return_inverse=True)

    # First symbol cancels inside a row. By reversal, same tables serve columns.
    G={}
    for i,j in itertools.permutations(range(4),2):
        p,q=pairs[j].T
        G[i,j]=(adj[w[i,:,None],p]&adj[w[i,:,None],q]).T.copy()

    GT={k:v.T.copy() for k,v in G.items()}
    # Try one representative orbit at a time, disallowing earlier orbits
    # in all other cells. This fixed ordering was tuned with sampling to
    # shorten the search. Only its being a permutation is needed or trusted.
    order=np.array([
        2504, 1587, 2181, 2188, 2161, 549, 642, 2438, 2393, 1211, 1666, 2138, 2433, 2503, 2427, 2327, 2557, 2274,
        2183, 2389, 2412, 2167, 2157, 2554, 2158, 2177, 2137, 2190, 2424, 2434, 2235, 1580, 2269, 211, 1547, 2414,
        238, 2336, 1201, 2192, 519, 2238, 2413, 2502, 1579, 2555, 1572, 545, 2333, 560, 2419, 2550, 2182, 2381,
        1647, 2492, 210, 2396, 1247, 2416, 2176, 538, 644, 2507, 509, 2162, 640, 2131, 2432, 2143, 2317, 2403,
        2187, 2219, 501, 1588, 2118, 2179, 2500, 2213, 2323, 2194, 2407, 2373, 1662, 1202, 2426, 2163, 2431, 2372,
        1571, 2415, 2448, 2482, 2335, 2483, 567, 2227, 518, 2264, 1469, 1214, 1210, 2071, 1321, 2171, 2193, 2232,
        2387, 2070, 2108, 1363, 615, 500, 2533, 418, 541, 2184, 487, 1550, 2172, 516, 2571, 521, 2418, 488,
        2422, 2420, 552, 2209, 1929, 2263, 2388, 2509, 2423, 2186, 2531, 1551, 2132, 2383, 2322, 2258, 2354, 2271,
        191, 2513, 2398, 2518, 2488, 1656, 2230, 2392, 1471, 2256, 2168, 2374, 2447, 2395, 2501, 1738, 2515, 2378,
        1664, 2119, 1673, 1548, 555, 215, 2276, 1277, 2439, 1251, 2516, 1465, 569, 2397, 617, 2124, 419, 1589,
        1248, 1979, 551, 216, 2215, 2140, 2081, 2246, 2380, 1584, 514, 1592, 380, 2486, 1272, 412, 2224, 1560,
        1605, 2540, 1563, 2512, 1328, 2147, 2570, 534, 1632, 493, 2061, 2030, 547, 2236, 190, 1501, 2116, 603,
        2508, 2064, 1223, 2326, 647, 2363, 1577, 2402, 1949, 1323, 2175, 1498, 2261, 2574, 2139, 590, 2330, 1287,
        2350, 1576, 441, 1735, 1337, 2148, 1946, 2349, 1696, 2559, 218, 1207, 448, 1720, 186, 2331, 2561, 1265,
        2049, 2178, 2207, 1464, 1667, 2134, 1298, 2200, 1288, 2430, 2272, 1597, 2036, 542, 1226, 2451, 506, 2538,
        654, 1224, 2133, 2340, 239, 2240, 610, 2255, 2206, 561, 2234, 413, 2019, 1274, 1373, 1293, 2578, 1653,
        2153, 502, 653, 2229, 593, 1213, 2425, 1256, 1607, 214, 2480, 1613, 2201, 2110, 2526, 2506, 2198, 1654,
        1729, 2328, 1950, 189, 2212, 2549, 442, 2199, 2059, 2150, 2490, 2129, 194, 2065, 648, 2319, 2117, 1294,
        2320, 2048, 1776, 1492, 2069, 2446, 1561, 1555, 1944, 2406, 2318, 1205, 437, 2063, 193, 1476, 2026, 168,
        1314, 2204, 490, 1595, 2325, 1297, 2273, 1961, 996, 2208, 1250, 2056, 1227, 429, 2086, 2189, 2530, 2450,
        2371, 1643, 2222, 1810, 2364, 2456, 1813, 650, 1955, 655, 2114, 1952, 2401, 233, 432, 1566, 2032, 2348,
        2220, 546, 605, 1470, 2511, 608, 314, 1794, 2083, 1815, 1616, 512, 2073, 1480, 2170, 2493, 1477, 1568,
        543, 2088, 529, 1659, 220, 1585, 1809, 2031, 1793, 508, 1273, 1558, 422, 1582, 504, 2499, 1077, 1596,
        443, 589, 2228, 230, 2043, 1361, 1384, 1300, 1804, 1331, 205, 1633, 1814, 1364, 2458, 584, 643, 1930,
        498, 1296, 1569, 2074, 2384, 2481, 417, 1948, 959, 88, 2514, 1822, 1624, 570, 1127, 1620, 1945, 138,
        1734, 2247, 2485, 2390, 2332, 1677, 2408, 612, 213, 2082, 2268, 315, 2165, 2529, 459, 1338, 1811, 1216,
        1389, 1385, 2057, 993, 951, 1483, 1705, 462, 1229, 450, 2245, 2543, 1485, 1353, 1796, 1482, 2359, 1671,
        564, 1564, 1699, 1322, 1326, 396, 1777, 1795, 1818, 1133, 579, 558, 1163, 1652, 1468, 954, 1329, 319,
        1539, 520, 581, 2441, 404, 1736, 1954, 1315, 309, 1371, 2130, 252, 2563, 2107, 1506, 2368, 240, 1295,
        2076, 2358, 1829, 596, 2066, 2321, 221, 1500, 1672, 2394, 2127, 2085, 575, 1221, 2239, 1107, 580, 386,
        1299, 399, 2084, 1520, 1937, 2379, 381, 1088, 2058, 2377, 2510, 2548, 311, 1488, 1110, 1737, 1627, 1820,
        2440, 550, 158, 978, 2125, 2109, 1208, 424, 1504, 1707, 244, 1830, 1774, 526, 2077, 1675, 2169, 426,
        1828, 430, 2442, 614, 2203, 341, 2075, 2524, 1610, 1668, 310, 1630, 2068, 1497, 161, 1325, 1484, 2421,
        1590, 1650, 121, 1663, 1339, 1080, 2523, 347, 1785, 1617, 2028, 2047, 1365, 1601, 1505, 234, 401, 1600,
        1312, 901, 975, 582, 1960, 1355, 574, 1215, 1283, 2197, 2334, 414, 499, 1940, 1302, 1657, 1522, 132,
        1821, 1982, 1479, 420, 2339, 2205, 423, 1340, 425, 1983, 321, 2149, 1727, 2221, 1487, 387, 934, 1279,
        2275, 2435, 2496, 1103, 192, 1124, 2180, 1803, 322, 1491, 2525, 2449, 528, 1939, 455, 1155, 2487, 247,
        451, 1397, 1493, 1759, 288, 931, 2025, 1303, 2038, 409, 130, 1936, 99, 1320, 1626, 1119, 535, 1969,
        1104, 1894, 85, 987, 1661, 2437, 1575, 1186, 1535, 170, 1472, 1593, 2284, 1368, 2445, 1825, 981, 1085,
        536, 2080, 1902, 1405, 1913, 1093, 276, 1518, 489, 1490, 444, 1984, 2404, 599, 1621, 1827, 316, 1831,
        222, 1403, 100, 2217, 1508, 1968, 2095, 2079, 243, 991, 595, 889, 1989, 1182, 922, 400, 474, 2218,
        349, 2324, 1687, 1376, 1763, 46, 1942, 1816, 1625, 1101, 1189, 1911, 479, 1723, 839, 1252, 2155, 1159,
        2214, 1281, 434, 1710, 103, 1891, 203, 1156, 607, 1145, 427, 127, 1332, 1090, 1974, 394, 1993, 1773,
        983, 28, 334, 850, 1556, 463, 1574, 1081, 1959, 175, 1377, 1370, 188, 1823, 2128, 1126, 1084, 1276,
        1509, 1956, 1362, 2034, 1745, 172, 2154, 114, 893, 348, 2120, 1764, 1639, 1511, 2055, 1174, 1636, 1280,
        1106, 1181, 383, 972, 1599, 1122, 120, 148, 2494, 530, 880, 246, 1267, 999, 1333, 914, 1685, 433,
        2343, 887, 2060, 1222, 1768, 1753, 439, 1703, 2037, 559, 1640, 2223, 1264, 962, 1762, 1291, 1951, 585,
        1603, 966, 1807, 825, 1113, 1726, 146, 1268, 1749, 91, 228, 1170, 967, 249, 1637, 2078, 2202, 317,
        831, 344, 1784, 102, 1570, 926, 2521, 1537, 2042, 166, 2233, 324, 388, 26, 1282, 2021, 1704, 957,
        125, 1552, 229, 1074, 1398, 2111, 1895, 287, 1100, 2454, 1614, 1739, 160, 1634, 25, 1261, 1160, 391,
        1135, 1379, 1082, 208, 2310, 1089, 1682, 2266, 1965, 223, 1721, 445, 943, 1975, 123, 1408, 1598, 532,
        1660, 1486, 384, 1697, 353, 1096, 1308, 2277, 604, 1978, 1194, 803, 236, 1622, 1097, 2191, 1349, 1116,
        339, 1319, 845, 947, 2355, 329, 1347, 1108, 241, 2115, 2562, 1109, 927, 885, 173, 753, 232, 2556,
        1690, 2505, 1512, 1179, 935, 345, 1914, 118, 2337, 531, 2024, 283, 1292, 1130, 1152, 77, 2278, 1719,
        859, 1751, 1797, 169, 68, 2517, 557, 2210, 1686, 1324, 1800, 382, 829, 1938, 1963, 2365, 1289, 87,
        1327, 759, 289, 2244, 2283, 997, 248, 1957, 1875, 106, 1237, 834, 586, 2484, 456, 840, 1892, 131,
        97, 988, 1681, 1188, 352, 1805, 1019, 1947, 1212, 1352, 94, 1360, 195, 1931, 486, 176, 1343, 822,
        1573, 277, 1642, 507, 1586, 62, 1962, 1225, 715, 539, 2361, 592, 505, 1162, 184, 1350, 1665, 1098,
        1203, 133, 1877, 965, 1812, 1728, 944, 826, 824, 1263, 330, 1771, 1334, 1591, 231, 335, 1553, 143,
        976, 2166, 312, 2351, 332, 1158, 1740, 990, 883, 2159, 1559, 342, 260, 2102, 1378, 1932, 1941, 435,
        1139, 397, 1581, 1367, 1713, 1594, 1789, 51, 1341, 1115, 471, 1874, 1612, 2051, 1578, 1691, 1817, 207,
        750, 523, 1922, 92, 2039, 1669, 407, 325, 1876, 1526, 1240, 1519, 812, 1698, 318, 849, 2040, 242,
        1123, 1886, 206, 1269, 1921, 438, 2386, 475, 1141, 2535, 1725, 256, 1301, 251, 2053, 897, 2033, 1769,
        1375, 1437, 1743, 1722, 1317, 201, 2452, 793, 789, 1730, 180, 1832, 2464, 792, 182, 1786, 1958, 79,
        60, 929, 116, 1981, 1901, 2338, 1220, 105, 964, 1780, 2477, 1184, 95, 2151, 911, 768, 1374, 1027,
        331, 2156, 2054, 2112, 337, 1069, 1040, 1683, 1692, 65, 1533, 1372, 656, 122, 1369, 1112, 1356, 1228,
        54, 2050, 1165, 1819, 84, 598, 1087, 998, 17, 1399, 836, 2539, 827, 1525, 136, 760, 1038, 857,
        1746, 1896, 553, 89, 906, 2558, 1002, 2528, 856, 1935, 452, 1967, 1048, 2251, 1899, 63, 1765, 323,
        2353, 795, 634, 848, 69, 1748, 1641, 1079, 556, 1770, 1219, 482, 1185, 1258, 119, 2564, 1943, 200,
        1400, 1209, 137, 1893, 1481, 128, 1839, 2270, 64, 890, 1336, 1354, 1136, 1233, 807, 61, 2122, 2020,
        1744, 1348, 2027, 1217, 1307, 101, 55, 109, 1134, 56, 1176, 1858, 177, 1787, 2468, 1920, 86, 1628,
        2367, 1761, 202, 1834, 2248, 1731, 1344, 2577, 1883, 894, 577, 583, 1611, 1903, 159, 745, 1419, 111,
        1330, 2352, 1527, 485, 676, 1918, 578, 833, 785, 179, 2304, 876, 235, 706, 1849, 1102, 108, 1412,
        1429, 755, 53, 746, 156, 985, 2465, 953, 1172, 1507, 1910, 2345, 1266, 1870, 2344, 2572, 1802, 150,
        1750, 1976, 771, 1878, 1390, 152, 2534, 14, 1447, 1953, 641, 1618, 858, 952, 354, 823, 299, 1430,
        970, 292, 1423, 791, 1380, 81, 2375, 1125, 187, 1275, 1117, 1868, 1554, 2262, 2142, 736, 313, 96,
        29, 1431, 527, 2551, 473, 748, 1884, 1346, 1149, 1565, 888, 973, 1196, 1844, 932, 1532, 1051, 2022,
        1542, 664, 393, 178, 882, 809, 1446, 2254, 2045, 770, 808, 2123, 875, 725, 2146, 835, 1001, 2253,
        1357, 477, 1494, 1760, 1342, 853, 510, 960, 1840, 115, 1290, 852, 844, 657, 1366, 961, 1873, 1154,
        1401, 199, 1864, 497, 2029, 898, 340, 1826, 732, 1852, 703, 257, 1238, 739, 35, 2489, 224, 2265,
        461, 2288, 1701, 1693, 1906, 1521, 1857, 90, 1885, 355, 2062, 117, 1014, 708, 832, 343, 1888, 1003,
        1442, 1651, 1638, 982, 16, 867, 1799, 2581, 2498, 1448, 765, 1549, 162, 950, 1138, 828, 290, 33,
        1144, 801, 667, 638, 185, 781, 1042, 1075, 2035, 1833, 1120, 1235, 855, 327, 1966, 52, 895, 410,
        1031, 278, 66, 989, 2257, 1140, 1310, 941, 2576, 1988, 2144, 1467, 761, 704, 1841, 1541, 860, 1358,
        515, 392, 1359, 395, 1851, 134, 2428, 968, 1499, 294, 258, 2545, 1012, 711, 1244, 2305, 1230, 873,
        7, 1880, 1583, 389, 1391, 866, 1053, 1854, 1444, 496, 2307, 346, 1039, 74, 2552, 1114, 1837, 209,
        1105, 2294, 1071, 2145, 1313, 196, 1017, 48, 718, 1099, 364, 1866, 616, 1855, 730, 1676, 78, 1236,
        2009, 956, 2519, 113, 2099, 1257, 1999, 1863, 2295, 149, 729, 1050, 1924, 49, 1253, 2121, 1204, 2297,
        390, 1706, 1848, 2003, 1418, 1318, 83, 1271, 1255, 1530, 1926, 11, 963, 398, 2185, 39, 1443, 1065,
        27, 699, 1137, 788, 955, 695, 13, 904, 1879, 1898, 1457, 1709, 797, 403, 415, 1180, 751, 1455,
        245, 2173, 1980, 780, 284, 979, 1842, 124, 740, 773, 1545, 98, 2113, 637, 1021, 47, 2347, 265,
        1808, 2046, 2012, 716, 672, 2313, 865, 57, 2453, 1059, 1453, 306, 1758, 1076, 1434, 1086, 735, 1000,
        820, 472, 1619, 1428, 938, 2237, 1454, 2459, 467, 796, 830, 1058, 1801, 525, 1463, 361, 153, 1925,
        371, 1091, 1845, 59, 741, 1889, 679, 2560, 107, 980, 1043, 763, 851, 881, 1440, 1414, 157, 1035,
        333, 1623, 447, 814, 764, 80, 93, 1919, 717, 2002, 110, 1183, 540, 629, 1473, 181, 1004, 351,
        503, 2243, 164, 1128, 794, 197, 1562, 2491, 3, 2520, 365, 1393, 1195, 104, 1995, 747, 843, 2017,
        297, 129, 295, 769, 1853, 492, 2362, 363, 1523, 698, 1439, 864, 1243, 1143, 15, 754, 267, 1054,
        305, 787, 1381, 884, 1386, 30, 920, 683, 811, 1198, 1865, 817, 336, 1997, 766, 135, 721, 913,
        253, 151, 775, 42, 1546, 1466, 1173, 20, 436, 891, 1005, 841, 271, 707, 1478, 946, 1083, 112,
        2016, 1756, 1836, 1531, 1515, 2471, 1461, 784, 1171, 1028, 1092, 1232, 1411, 728, 1067, 2004, 376, 786,
        1708, 863, 743, 58, 1606, 909, 262, 1679, 268, 237, 1382, 1536, 720, 872, 1199, 861, 1604, 1030,
        1915, 140, 742, 359, 1046, 2013, 668, 1502, 701, 291, 1010, 1008, 806, 869, 1036, 1916, 1514, 712,
        1064, 1788, 1702, 2000, 1417, 476, 357, 1068, 263, 837, 778, 362, 912, 838, 1900, 1041, 1191, 280,
        1062, 285, 1449, 722, 705, 877, 1700, 369, 1718, 1169, 1424, 71, 1438, 942, 1047, 804, 1406, 899,
        1187, 23, 1540, 2001, 1445, 378, 1193, 298, 1856, 1427, 139, 261, 568, 1392, 681, 21, 360, 1973,
        1078, 2290, 356, 1409, 1986, 32, 1904, 1063, 1034, 1850, 1020, 2285, 1056, 1881, 1680, 1311, 75, 1206,
        1166, 1131, 1608, 416, 1905, 1790, 1033, 2010, 1422, 1489, 2008, 1862, 1415, 702, 31, 686, 1007, 734,
        1416, 724, 783, 1528, 1474, 903, 2006, 147, 846, 1410, 902, 871, 1421, 372, 2005, 1747, 1055, 264,
        368, 2096, 1335, 974, 1049, 1061, 940, 842, 1724, 870, 1510, 2369, 1882, 1239, 733, 2279, 301, 1032,
        1711, 2301, 692, 1037, 1066, 1161, 1023, 905, 675, 1387, 1094, 977, 2547, 282, 167, 727, 818, 1781,
        677, 1190, 1927, 227, 2370, 1772, 2014, 1351, 662, 366, 1435, 40, 1259, 933, 1177, 1009, 772, 674,
        1987, 296, 1998, 1791, 38, 879, 1871, 1072, 1715, 1602, 1538, 377, 1015, 719, 1907, 908, 37, 1192,
        1516, 1304, 1869, 12, 338, 484, 1013, 1118, 72, 689, 373, 1168, 713, 994, 1996, 1345, 1909, 821,
        1045, 45, 1433, 805, 868, 1306, 774, 1254, 1645, 307, 1404, 274, 1678, 22, 777, 1024, 2566, 478,
        921, 2011, 212, 847, 2299, 82, 126, 1658, 752, 738, 1396, 815, 1567, 731, 1933, 43, 917, 219,
        2097, 1270, 2015, 949, 304, 1462, 1164, 723, 154, 671, 204, 1260, 1992, 446, 19, 1716, 1635, 225,
        67, 1838, 813, 1245, 1175, 279, 76, 1767, 1200, 73, 269, 2342, 625, 2472, 819, 165, 1073, 1111,
        163, 1985, 611, 141, 986, 2298, 1441, 1783, 1644, 691, 198, 1262, 892, 798, 408, 1742, 480, 2211,
        2160, 1970, 155, 626, 1503, 2105, 1782, 302, 1544, 320, 749, 2241, 255, 1095, 2410, 217, 1459, 1395,
        1824, 916, 2469, 2289, 2411, 4, 2044, 1402, 34, 2041, 272, 50, 928, 628, 2094, 632, 1458, 281,
        2106, 1167, 726, 2544, 375, 2461, 2475, 1835, 1890, 907, 678, 1684, 670, 2341, 2252, 1655, 2417, 2460,
        635, 566, 1460, 537, 2478, 1733, 571, 2300, 2580, 174, 2092, 2568, 1044, 2292, 697, 2302, 2, 1741,
        2546, 810, 1475, 1070, 406, 1714, 2216, 649, 923, 2101, 2104, 624, 1309, 2443, 1026, 2565, 606, 2312,
        2267, 328, 2259, 623, 2542, 2436, 405, 930, 937, 2090, 548, 2309, 2311, 620, 2356, 350, 651, 491,
        1, 2476, 886, 948, 544, 2346, 2225, 142, 2226, 924, 8, 2457, 2409, 2195, 2091, 562, 511, 2462,
        522, 513, 2291, 2152, 646, 587, 690, 411, 2164, 1543, 2466, 1413, 2087, 666, 483, 1964, 460, 591,
        1284, 2553, 622, 2308, 1778, 1615, 1908, 636, 1394, 554, 1425, 565, 2296, 1648, 2541, 694, 2136, 495,
        494, 2286, 1887, 2135, 2575, 1157, 10, 995, 918, 696, 862, 2569, 925, 597, 2455, 2479, 652, 1286,
        2391, 2360, 658, 1732, 1717, 663, 41, 2532, 2260, 2537, 645, 2052, 2366, 1022, 659, 563, 266, 639,
        1132, 421, 630, 682, 1029, 2103, 2474, 470, 1859, 2399, 619, 2567, 2329, 1285, 2280, 2314, 1146, 1249,
        2376, 2497, 2444, 1923, 700, 2463, 2385, 576, 2089, 2522, 594, 2303, 2470, 2126, 468, 2473, 2405, 2357,
        1316, 936, 293, 6, 2527, 1524, 171, 601, 5, 1912, 1513, 1934, 1752, 2100, 685, 573, 600, 2400,
        2231, 1754, 1712, 631, 854, 2306, 2293, 1775, 2018, 572, 680, 2382, 1452, 2467, 2196, 878, 602, 609,
        1649, 1670, 588, 673, 1420, 1496, 1278, 1694, 145, 2536, 915, 1057, 2067, 466, 762, 1609, 613, 2316,
        2429, 1861, 481, 2174, 2573, 2315, 684, 984, 2098, 2242, 533, 2072, 1917, 2495, 2282, 464, 1629, 453,
        1018, 1971, 2141, 1928, 2287, 1197, 402, 939, 2093, 618, 517, 254, 250, 1121, 1897, 919, 1990, 2249,
        1991, 524, 428, 1757, 1798, 1695, 465, 1151, 627, 326, 2250, 1972, 2281, 744, 2023, 1631, 1450, 385,
        1218, 969, 1860, 1242, 1779, 1688, 1129, 469, 1689, 1766, 1529, 945, 1011, 286, 896, 1674, 1517, 449,
        758, 669, 992, 1557, 1148, 259, 1147, 1178, 431, 816, 1246, 1150, 779, 1407, 1305, 958, 1977, 18,
        1451, 756, 458, 633, 1016, 9, 275, 1432, 1153, 661, 1646, 440, 687, 1843, 776, 273, 800, 44,
        737, 454, 24, 144, 1231, 358, 709, 303, 1847, 767, 693, 226, 688, 1060, 1534, 1495, 1846, 2579,
        1241, 660, 0, 621, 457, 1052, 910, 900, 1436, 2007, 1456, 665, 1792, 802, 300, 1388, 1872, 183,
        367, 1234, 1025, 1867, 1142, 308, 782, 1806, 971, 1383, 757, 370, 874, 1426, 790, 1755, 374, 714,
        1006, 799, 379, 70, 710, 1994, 36, 270,
    ])
    if not np.array_equal(np.sort(order),np.arange(len(reps))): raise ArithmeticError("seed order")
    rank=np.argsort(order)[classes].reshape(16,K).astype(np.int16)
    print('uniform orbits',len(reps),flush=True)

    # Pack the 256 word choices of a cell into four 64-bit masks.
    bitwords=np.packbits(adj[:,w.ravel()].copy(),axis=1,bitorder='little')
    bitwords=bitwords.view('<u8').reshape((4096,16,4))

    def extract(indices,data):
        # Entries are 64-bit blocks with known linear positions.
        loc=[]
        while len(indices):
            shift=np.bitwise_count((data&-data)-1)
            loc.append((indices<<6)+shift)
            data &= data-1
            z=np.flatnonzero(data!=0)
            data,indices=data[z],indices[z]
        return np.concatenate(loc) if loc else np.empty(0,dtype=np.int64)

    def wings(a,b,seed,mask,column):
        # Return all six-word extensions in one direction. Reverse the column
        # temporarily, so in either direction the seed sits in row a, column b.
        p=reverse[seed] if column else seed
        parts=[]
        for i in range(4):
            if i==b: continue
            avail=mask[4*i+a,reverse] if column else mask[4*a+i]
            x=np.flatnonzero(GT[b,i][I[p]]&GT[b,i][J[p]]&avail)
            if not len(x): return None
            parts.append((i,x))
        parts.sort(key=lambda t:len(t[1]))
        (i,x),(j,y),(k,z)=parts
        # Enumerate triangles in the three remaining pair domains.
        Z=G[i,j][y].T.copy()
        A=Z.take(I[x],0)&Z.take(J[x],0)
        tail=(-len(z))%64
        zz=np.pad(z,(0,tail)) if tail else z
        def packed(pair,X):
            A=np.packbits(G[pair,k][zz].T.copy(),axis=1,bitorder='little').view('<u8')
            return A.take(I[X],0)&A.take(J[X],0)
        B=packed(i,x)
        D=packed(j,y)
        if tail:B[:,-1]&=np.uint64((1<<(64-tail))-1)
        u,v=np.nonzero(A)
        result=B.take(u,0)&D.take(v,0)
        idx=np.flatnonzero(result!=0)
        h,offsets=divmod(extract(idx,result.ravel()[idx]),len(zz))
        sets=[]
        for (l,X),idx in zip(parts,(u[h],v[h],offsets)):
            choices=pairs[4*l+a if column else 4*a+l,reverse[X] if column else X]
            sets.append((choices,idx))
        return sets
    def size(r):
        return len(r[0][1]) if r else 0
    def roll(table,r):
        out=None
        for W,h in r:
            mask=table.take(W[:,0],0)&table.take(W[:,1],0)
            if out is None:out=mask.take(h,0)
            else: out &= mask.take(h,0)
        return out

    def join(R,S):
        # For each active word of R, list the S records compatible with it.
        if size(R)<size(S):
            j,i=join(S,R)
            return i,j
        x=np.flatnonzero(np.bincount(np.concatenate([W.ravel() for W,h in R])))
        y=np.flatnonzero(np.bincount(np.concatenate([W.ravel() for W,h in S])))
        chunks=(size(S)+63)//64
        allow=np.empty((4096,chunks),dtype='<u8')
        key=np.empty(4096,dtype=np.int32)
        key[y]=np.arange(len(y))
        present=np.zeros((len(y),chunks*64),dtype=np.uint8)
        for W,h in S: present[key[W.T][:,h],np.arange(size(S))]=1
        occurs=np.packbits(present,axis=1,bitorder='little').view('<u8')
        bad=~adj[np.ix_(x,y)]
        for h,z in enumerate(x):
            allow[z]=~np.bitwise_or.reduce(occurs[bad[h]],axis=0)
        allow[x,-1]&=np.uint64((1<<((size(S)-1)%64+1))-1)
        # Intersect six lists, extract set bits from nonempty uint64 blocks.
        batch=max(64,256*1024//(chunks*8))
        found=[]
        (A,ai),(B,bi),(C,ci)=[(allow.take(W[:,0],0)&allow.take(W[:,1],0),h) for W,h in R]
        for lo in range(0,size(R),batch):
            sl=slice(lo,lo+batch)
            U=A.take(ai[sl],0)
            U &= B.take(bi[sl],0)
            U &= C.take(ci[sl],0)
            vi=np.flatnonzero(U!=0)
            found.append((vi+(lo*chunks),U.ravel()[vi]))
        indices,data=map(np.concatenate,zip(*found))
        return divmod(extract(indices,data),chunks*64)

    # If the first middle digit has only one
    # possible value, no pair in that cell can be compatible.
    # For each cell c and first candidate x, the 256 bits of
    # g_mat[256*c+x] encode the larger admissible partners y.
    g_mat=np.tile(np.packbits(np.triu(adj[:1024:4,:1024:4],1),axis=1,bitorder="little").view("<u8"),(16,1))
    rid=rank.ravel()
    ordidx=rid.argsort(kind="stable")
    ends=np.r_[0,np.bincount(rid).cumsum()]
    def expire(old):
        c,p=divmod(ordidx[ends[old]:ends[old+1]],K)
        x=I[p]; y=J[p]
        bit=np.left_shift(np.uint64(1),(y&63).astype(np.uint64))
        np.bitwise_and.at(g_mat,(c*256+x,y>>6),~bit)
    def spread(T):
        if T.size>(1<<25):raise ArithmeticError('uniform index overflow')
        q=np.flatnonzero(T!=0)
        v=T.take(q)
        q=q.astype(np.int32)
        a=[]
        while len(v):
            a.append((q<<6)+np.bitwise_count((v&-v)-1))
            v&=v-1
            p=np.flatnonzero(v!=0)
            q=q.take(p);v=v.take(p)
        return np.concatenate(a) if a else np.empty(0,np.int32)
    def finish(M,cells,cut,compat,depth=0,used=None):
        if not len(M):return
        if depth==9:raise ArithmeticError("32 words found")
        # Four byte counts per cell. Set each high bit whose block
        # is nonempty. Multiply by 0x01010101 to sum into high byte.
        # Every pool size is below 256 by the anchor check below.
        raw=np.bitwise_count(M).view('<u4').reshape((-1,9))
        nx=(raw+0x7f7f7f7f)&0x80808080
        cnt=(raw*0x01010101)>>24
        cnt *= (nx&(nx-1))!=0
        if depth: cnt[used]=256
        choose=cnt.argmin(1)
        m=cnt[np.arange(len(M)),choose]
        rows=np.flatnonzero(m>=2)
        if not len(rows):return
        col=choose.take(rows)
        T=M.reshape(-1,4).take(rows*9+col,0)
        mat=T.copy()
        mat[:,3]=0
        mat[:,2]*=T[:,3]!=0
        mat[:,1]*=(T[:,2]|T[:,3])!=0
        a=spread(mat)
        address=(cells.take(col)<<8).take(a>>8)+(a&255)
        second=spread(T.take(a>>8,0)&g_mat.take(address,0))
        if not len(second):return
        first=a.take(second>>8)
        match=first>>8
        rr=rows[match];cc=col[match]
        c=cells[cc]
        xx=w[c,first&255];yy=w[c,second&255]
        taken=used[rr] if depth else np.zeros((len(rr),9),dtype=bool)
        taken[np.arange(len(rr)),cc]=True
        finish(M.take(rr,0)&compat.take(xx,0)&compat.take(yy,0),cells,cut,compat,depth+1,taken)

    stats=[0,0,0]
    for cut,pos in enumerate(order):
        if cut:expire(cut-1)
        root,k=divmod(reps[pos],K)
        a,b=divmod(root,4)
        mask=rank>=cut
        R=wings(a,b,k,mask,False)
        S=wings(b,a,k,mask,True)
        stats[0]+=size(R)
        stats[1]+=size(S)
        if not size(R) or not size(S):continue
        i,j=join(R,S)
        stats[2]+=len(i)
        if not len(i):continue
        cells=np.array([4*p+q for p in range(4) if p!=a for q in range(4) if q!=b])
        z=bitwords[:,cells].copy(order='C')
        first=z[pairs[root,k,0]]&z[pairs[root,k,1]]
        if np.any(np.all(first==np.uint64(2**64-1),axis=1)):
            raise ArithmeticError('count exceeds one byte')
        A=roll(z,R)
        A &= first
        B=roll(z,S)
        for lo in range(0,len(i),8192):
            finish(A.take(i[lo:lo+8192],0)&B.take(j[lo:lo+8192],0),cells,cut,z)
    print('uniform rows columns joins',*stats,flush=True)
    return tuple(stats)


def main():
    if not __debug__ or sys.byteorder != 'little' or np.dtype(np.intp).itemsize != 8:
        raise ArithmeticError("run on 64-bit little endian Python with assertions")
    start=time.monotonic()
    print('Python',sys.version.split()[0],'NumPy',np.__version__,flush=True)
    B=adj_bool()
    if not np.array_equal(B,B.T) or B.trace() or int(B.sum())!=12783648:
        raise ArithmeticError('distance graph')
    adj=build()
    # Yeung's published example as transcribed in PR #237, base four.
    w=[63,69,218,484,546,604,941,963,1201,1296,1386,1423,1686,1784,1801,
       1911,2088,2131,2457,2613,2688,2799,2846,3276,3334,3453,3659,3936,4026,4053]
    if len(set(w))!=30 or not all(B[i,j] for i,j in itertools.combinations(w,2)):
        raise ArithmeticError("lower witness")
    print('4096 vertices,', int(B.sum())//2, 'edges, lower witness 435 pairs OK',flush=True)
    def progress(title):
        gc.collect()
        print(title,'complete, cumulative wall seconds',round(time.monotonic()-start,3),flush=True)
    nine2(B,adj)
    progress("A and B")
    double_triple(B,adj)
    progress("C")
    singles(B,adj)
    progress("D")
    if uniform(B)!=(11247253,25941379,158504513):
        raise ArithmeticError("uniform search totals")
    progress("E")
    print('PASS no 32-clique')
    print('{"interval":["30","31"]}')

if __name__=='__main__':
    main()
