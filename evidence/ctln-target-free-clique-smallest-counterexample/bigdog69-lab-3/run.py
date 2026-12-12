"""Stable support counts for joined CTLNs. Use python3 -I run.py.
The interval answers existence (b). The README proves the infinite-family
results, using the finite algebra and exact enumerations checked here.
M22 is woud420's order-22 graph from woud420-30 and PR #343.
"""
from fractions import Fraction
from math import comb

ROWS = (528568,74520,593993,397616,2187904,1081670,593416,
        547872,1149956,533668,563224,3227653,41794,459812,
        921633,393798,1200672,789538,2097861,1155330,135708,544929)
C = (4,5,11,12,18,19)

def require(ok):
    if not ok:
        raise ArithmeticError('certificate failed')

def det(matrix):
    """Gaussian elimination over Q, with row swaps."""
    a = [list(map(Fraction, row)) for row in matrix]
    result = Fraction(1)
    n = len(a)
    for j in range(n):
        p = next((k for k in range(j,n) if a[k][j]), None)
        if p is None:
            return 0
        if p != j:
            a[j],a[p] = a[p],a[j]
            result *= -1
        result *= a[j][j]
        for k in range(j+1,n):
            if a[k][j]:
                scale = a[k][j]/a[j][j]
                for h in range(j,n):
                    a[k][h] -= scale*a[j][h]
    require(result.denominator == 1)
    return result.numerator

def shifted_det(a,x):
    return det([[v+(i==j)*x for j,v in enumerate(row)] for i,row in enumerate(a)])

def eval_poly(coeff,x):
    total = 0
    for v in coeff:
        total = x*total + v
    return total

def hurwitz(coeff):
    n = len(coeff)-1
    require(coeff[0]==1)
    h = [[coeff[k] if 0 <= (k:=2*j-i+1) <= n else 0
          for j in range(n)] for i in range(n)]
    minors = [det([r[:d] for r in h[:d]]) for d in range(1,n+1)]
    require(min(minors)>0)
    return minors

def decode(rows):
    n = len(rows)
    require(all(0 <= row < 2**n and not (row>>i & 1)
                for i,row in enumerate(rows)))
    return [[r>>j & 1 for j in range(n)] for r in rows]

def check22():
    N = decode(ROWS)
    require(all(sum(row)==6 for row in N))
    hits = [sum(row[j] for j in C) for row in N]
    require(all((hits[i]==0)==(i in C) for i in range(22)))
    print('Missing inputs from C:',hits)
    f = (1,-2,8,-10,14,-9,5,-1)
    # Test equality at 23 distinct points for polynomials of degree <=22.
    for z in range(23):
        require(shifted_det(N,z)==(z+6)*eval_poly(f,z)**3)
    for a,b,g in [(1,3,(1,1,57,35,689,246,1924,202)),
                  (10,33,(1,4,6852,12230,9970094,9566283,3359357305,557495773))]:
        # The factor for aI+bN is b^7 f((z+a)/b), with multiplicity 3.
        for z in range(8):
            require(eval_poly(g,z)==b**7*eval_poly(f,Fraction(z+a,b)))
        print('t =',Fraction(b,a),'positive Hurwitz minors:',hurwitz(g))
        require(a+6*b>0)


def standard_witness():
    N = decode(ROWS)
    n = len(N)
    eps,delta=Fraction(1,4),Fraction(1,2)
    require(0 < eps < delta/(1+delta))
    require(sum(map(sum,N))>0)
    A = [[(i==j)+3*v+3 for j,v in enumerate(row)] for i,row in enumerate(N)]
    # All 22 vertices are active so the outside constraints are vacuous.
    pol = char_plus(A)
    require(pol[0]==1 and pol[-1]>0)
    x = [Fraction(det([row[:j]+[4]+row[j+1:] for row in A]),pol[-1])
         for j in range(n)]
    require(x==[Fraction(4,85)]*22)
    require(all(sum(a*b for a,b in zip(row,x))==4 for row in A))
    require(len(hurwitz(pol))==n)
    print('Standard example, 22 vertices, activity',x[0],', 22 positive Hurwitz minors')
    return 1


def check(test):
    if not test:
        raise ArithmeticError('M22 certificate failed')

def positions(m):
    while m:
        i = (m & -m).bit_length() - 1
        yield i
        m &= m-1

def candidates(rows):
    """Bit s in each large integer indexes support s. The bitsets
    present[i], absent[i] partition the supports by membership of i.
    """
    n = len(rows)
    universe = (1 << (1 << n))-1
    present = []
    for i in range(n):
        width = 1<<i
        pattern = ((1 << width)-1) << width
        for j in range(i+1,n):
            pattern |= pattern << (1 << j)
        present.append(pattern)
    absent = [universe ^ m for m in present]
    ok = universe ^ 1
    for j, rj in enumerate(rows):
        for i, ri in enumerate(rows):
            if i == j:
                continue
            # If j active and i inactive, i must miss some active
            # source received by j. This also holds for i active
            # when j misses i, by the normalized equations.
            bad = present[j] if rj>>i&1 else present[j] & absent[i]
            for h in positions(ri & ~rj):
                bad &= absent[h]
            ok &= ~bad
    for q,b in enumerate(ok.to_bytes((1<<n)//8,'little')):
        if b:
            for r in positions(b):
                yield 8*q+r

def rotate(s):
    return (s & (1<<21)) | ((s & 16383)<<7) | ((s>>14)&127)

def feasible(rows,s):
    """Fraction-free elimination on [I+3N_S | 1], followed by
    back substitution for det(B_S) times the solution.
    """
    ids = list(positions(s))
    m = len(ids)
    a = [[(i==j) + 3*((rows[i]>>j)&1) for j in ids]+[1] for i in ids]
    den = 1
    for k, row in enumerate(a):
        pivot = row[k]
        check(pivot != 0) # every leading principal determinant is 1 mod 3
        for i in range(k+1,m):
            dest = a[i]
            v = dest[k]
            if v == 0 and pivot == den:
                continue
            for j in range(k+1,m+1):
                num = pivot*dest[j]-v*row[j]
                check(num % den == 0)
                dest[j] = num//den
        den = pivot
    x = [0]*len(rows)
    for i in range(m-1,-1,-1):
        row = a[i]
        u = den*row[m]
        for j in range(i+1,m):
            u -= row[j]*x[ids[j]]
        check(u % row[i] == 0)
        xi = u//row[i]
        if xi*den <= 0:
            return False
        x[ids[i]] = xi
    for i, bits in enumerate(rows):
        v = x[i]+3*sum(x[j] for j in positions(bits & s))
        if s>>i&1:
            check(v == den)
        elif (v-den)*den <= 0:
            return False
    return True

def enumerate22(rows=ROWS):
    check(len(rows)==22)
    for i,bits in enumerate(rows):
        check(0 <= bits < 1<<22 and not bits>>i&1)
        check(rows[(i+7)%21 if i<21 else 21] == rotate(bits))
    count = reps = 0
    good = []
    for s in candidates(rows):
        count += 1
        t = rotate(s)
        if s > t or s > rotate(t):
            continue
        reps += 1
        if feasible(rows,s):
            good.extend({s,t,rotate(t)})
    print('M22 retained candidates, cyclic representatives, feasible',count,reps,len(good))
    return sorted(good)

def char_plus(M):
    """Descending coefficients of det(z I + M) from Newton identities."""
    n = len(M)
    p = [1]
    t = [0]
    R = M
    mt = list(zip(*M))
    for k in range(1,n+1):
        t.append((-1)**(k-1)*sum(R[i][i] for i in range(n)))
        a = sum(p[k-j]*t[j] for j in range(1,k+1))
        check(a % k == 0)
        p.append(a//k)
        if k < n:
            R = [[sum(x*y for x,y in zip(row,col)) for col in mt] for row in R]
    return p

def hurwitz22(p):
    n = len(p)-1
    H = [[p[k] if 0 <= (k:=2*j+1-i) <= n else 0
          for j in range(n)] for i in range(n)]
    den = 1
    for k,row in enumerate(H):
        d = row[k]
        if d <= 0:
            return False
        for i in range(k+1,n):
            for j in range(k+1,n):
                value = d*H[i][j] - H[i][k]*row[j]
                check(value % den == 0)
                H[i][j] = value//den
        den = d
    return True

def bernstein22(a,depth=0):
    """Check strict positivity by exact midpoint subdivision."""
    if min(a)>0:
        return 1
    check(depth<64 and a[0]>0 and a[-1]>0)
    left,right=[],[]
    while a:
        left.append(a[0] << (len(a)-1))
        right.append(a[-1] << (len(a)-1))
        a = [x+y for x,y in zip(a,a[1:])]
    return bernstein22(left,depth+1)+bernstein22(right[::-1],depth+1)

def transfer22(B):
    n = len(B)
    p = char_plus(B)
    q = char_plus([[v+1 for v in row] for row in B])
    q = [v-u for u,v in zip(p,q)]
    check(q[0]==0)
    # Re(p(-iw) q(iw)), as a polynomial in w^2.
    a = [0]*n
    for i,u in enumerate(reversed(p)):
        for j,v in enumerate(reversed(q[1:])):
            if (i+j)%2==0:
                a[(i+j)//2] += u*v*(-1)**(abs(i-j)//2)
    # Bernstein coefficients for (1-x)^(n-1) R(x/(1-x)).
    scale = 1
    for j in range(n):
        scale *= comb(n-1,j)
    b = [c*scale//comb(n-1,j) for j,c in enumerate(a)]
    return bernstein22(b), hurwitz22(p)

def verify22all():
    good = enumerate22()
    check(len(good)==31)
    stable = []
    leaves = 0
    for s in good:
        I = list(positions(s))
        B = [[(i==j)+3*((ROWS[i]>>j)&1) for j in I] for i in I]
        pieces, passed = transfer22(B)
        leaves += pieces
        if passed:
            stable.append(s)
    clique = sum(1<<i for i in (4,5,11,12,18,19))
    check(stable == [clique,(1<<22)-1])
    print('M22 positive transfer certificates',len(good),
          'Bernstein subintervals',leaves,'stable masks',stable)
    return stable



def small_det(matrix):
    """Integer determinant by rational elimination."""
    a = [list(map(Fraction, row)) for row in matrix]
    n = len(a)
    e = Fraction(1)
    for i in range(n):
        p = next((j for j in range(i, n) if a[j][i]), None)
        if p is None:
            return 0
        if p != i:
            e = -e
            a[i], a[p] = a[p], a[i]
        e *= a[i][i]
        for j in range(i + 1, n):
            r = a[j][i] / a[i][i]
            if r:
                for k in range(i, n):
                    a[j][k] -= r * a[i][k]
    assert e.denominator == 1
    return e.numerator


def small_interp(vals):
    """Convert samples at 0,...,d of a degree <=d polynomial to ascending coefficients."""
    out = [0] * len(vals)
    basis = [Fraction(1)]
    for h in range(len(vals)):
        for i, a in enumerate(basis):
            out[i] += vals[0] * a
        vals = [v - u for u, v in zip(vals, vals[1:])]
        basis = [(x - h * y) / (h + 1) for x, y in zip([0] + basis, basis + [0])]
    assert all(a.denominator == 1 for a in out)
    return list(map(int, out))


def check9small():
    assert __debug__
    rows = (16, 40, 33, 33, 14, 65, 15, 16, 32)
    det, interp = small_det, small_interp
    clique = sum(1 << i for i in (0, 1, 7, 8))
    for i, row in enumerate(rows):
        assert row < 512 and not row >> i & 1 and bool(row & clique) != bool(clique >> i & 1)
    assert rows[2] == rows[3] and all(row < 128 for row in rows)
    assert rows[7] == rows[0] and rows[8] & rows[1] == rows[8]
    # On the third feasible support 0,1,4,5,7,8 the rows read 4,5,1,0,4,5.
    other = (0, 1, 4, 5, 7, 8)
    mask_other = sum(1 << i for i in other)
    assert [rows[i] & mask_other for i in other] == [16, 32, 2, 1, 16, 32]

    # t=(200+201u)/(100+100u). Sign tests include u=infinity via leading terms.
    seen, reject_active, reject_off = [], 0, 0
    for mask in range(1, 128):
        if bool(mask & 4) != bool(mask & 8):
            continue
        active = [i for i in range(7) if mask >> i & 1]
        off = [i for i in range(7) if not mask >> i & 1]
        k = len(active)
        mats = [[[(100 + 100*u)*(i == j) + (200 + 201*u)*(rows[i] >> j & 1)
                  for j in active] for i in active] for u in range(k + 1)]
        d = [det(a) for a in mats]
        sign = 1 if d[0] > 0 else -1
        assert min(interp([sign * x for x in d])) > 0
        nums = [[det([row[:j] + [1] + row[j+1:] for row in a]) for a in mats] for j in range(k)]
        polys = [interp([sign * x for x in seq]) for seq in nums]
        assert all(p[-1] == 0 for p in polys)
        if any(max(p[:-1]) <= 0 for p in polys):
            reject_active += 1
            continue
        margins = [[(200 + 201*u) * sum(nums[j][u] for j, v in enumerate(active) if rows[i] >> v & 1)
                    - val for u, val in enumerate(d)] for i in off]
        tests = [interp([sign * x for x in seq]) for seq in margins]
        if any(max(p) <= 0 for p in tests):
            reject_off += 1
            continue
        assert all(min(p[:-1]) > 0 for p in polys)
        assert all(min(p) > 0 for p in tests)
        seen.append(mask)
    assert (seen, reject_active, reject_off) == ([3, 51, 127], 45, 15)

    def model(a, b, c=0):
        return [[a*(i == j) + b*((row >> j) & 1) + c for j in range(9)] for i, row in enumerate(rows)]

    # P(z) = det(zI+B), Q(z) = det(zI+B+J)-P(z), B = 100I+201N.
    p = interp([det(model(100 + x, 201)) for x in range(10)])
    q = interp([det(model(100 + x, 201, 1)) for x in range(10)])
    q = [v - u for u, v in zip(p, q)]
    assert p[-1] == 1 and q[-1] == 0
    r = p[::-1]
    for k in range(1, 10):
        h = [[r[a] if 0 <= (a := 2*j + 1 - i) < 10 else 0 for j in range(k)] for i in range(k)]
        assert det(h) > 0
    # Real part of Q(iw)P(-iw) in x = w^2.
    coeff = [0] * 9
    for i, x in enumerate(p):
        for j, y in enumerate(q[:-1]):
            if (i+j) % 2 == 0:
                coeff[(i+j)//2] += x * y * (-1)**(abs(i-j)//2)

    def certify(a, b, d):
        # (1+du)^8 R((a+bu)/(1+du)) is positive for u >= 0.
        vals = [sum(c*(a+b*u)**i*(1+d*u)**(8-i) for i, c in enumerate(coeff)) for u in range(9)]
        assert min(interp(vals)) > 0

    points = (0, 32768, 65536, 73728, 77824, 81920)
    for a, b in zip(points, points[1:]):
        certify(a, b, 1)
    certify(points[-1], 1, 0)




def check_walecki(m):
    """Check the universal appendix on a finite block and all its displayed cliques."""
    from fractions import Fraction
    from itertools import product
    assert m >= 8
    y2 = Fraction(4644025, 5971968)
    assert y2 == Fraction(25,32)*Fraction(431,432)**2
    assert y2*(1+y2/6+y2**2/120)**2 > 1
    g = 2*m
    b = 8*m*m
    def vertex(u,h,sigma):
        return 4*(g*u[0]+u[1])+2*h+sigma
    site = {}
    adj = {}
    for j in range(m):
        w = [(j+(i//2 if i%2==0 else -(i+1)//2))%g for i in range(g)]
        assert len(set(w)) == g
        for i,label in enumerate(w):
            u = j,label
            site[u] = (w[0],i) if i < m else (w[-1],g-1-i)
            neighbors = (w[max(i-1,0)],w[min(i+1,g-1)])
            adj[u] = [(k,q) for k in range(m) for q in neighbors]
    assert len(site) == 2*m*m
    anchors = {u for u,(p,r) in site.items() if r==0}
    extra = {u for u,(p,r) in site.items() if p%2 and r>0 and r%2==0}
    marked = anchors | extra
    rows = [0]*b
    for u,(a,i) in site.items():
        assert len(set(adj[u])) == g
        assert sum(v in anchors for v in adj[u]) == 2
        counts = [0]*len(site)
        for v in adj[u]:
            for k,q in adj[v]:
                counts[g*k+q] += 1
        assert set(counts) == {2}
        for v in adj[u]:
            p,j = site[v]
            for h,k in product(range(2),repeat=2):
                ell = -int(u==v and h==k)
                if a==p and abs(i-j)==1:
                    ell = (j-i)*(-1)**(h*k)
                if u in extra and v in anchors and p%2==0 and k==0:
                    assert a%2==1 and ell==0
                    ell = -1
                neutral = int(u!=v and u in marked and v in marked)
                for sig in range(2):
                    tau = sig if ell==1 else 1-sig if ell==-1 else neutral
                    rows[vertex(u,h,sig)] |= 1 << vertex(v,k,tau)
    assert all(r.bit_count()==4*m and not (r>>i&1) for i,r in enumerate(rows))
    seen = set()
    for word in range(2**m):
        mask = sum(1<<vertex(u,0 if p%2==0 else word>>(p//2)&1,0)
                   for u,(p,r) in site.items() if r==0)
        mask += sum(1<<vertex(u,h,0) for u in extra for h in range(2))
        assert mask.bit_count()==2*m*((m+1)//2)
        assert all((r & mask == 0)==bool(mask>>i&1) for i,r in enumerate(rows))
        seen.add(mask)
    assert len(seen) == 2**m
    return b,len(seen),mask.bit_count()


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    import json
    yes = standard_witness()
    check22()
    verify22all()
    check9small()
    print('Nine-vertex nonuniform block tests passed')
    for m in (8,9,10,11,12):
        print('Walecki order, displayed cliques, clique size',check_walecki(m))
    print(json.dumps({'interval':[str(yes),str(yes)]}))
