"""Exact certificate for a 54-strategy symmetric quadratic game."""
from itertools import combinations, product
from functools import lru_cache
import json

# Layout credited to PR 1278, shifted-margin method from PR 1257.
# Columns list three u entries followed by three pair offsets.
offset = [40662, 5277, -29308, -21308, 5277]
mask = [7, 7, 11, 11, 13, 14, 14, 21, 21, 22, 22, 25, 26, 26, 26, 28, 28, 28]
params = [
    [0, 0, 563077, -2288635, -1674404, -1596712],
    [-2799212, -2799212, -2692935, -2288635, -2142712, -2087481],
    [-2799212, -2791704, 357173, -2251096, 2713981, 2799212],
    [-40492, -103754, 0, -2349019, -2186096, -2230327],
    [2771612, 2799212, 2779119, -2341019, -2354019, -2349019],
    [0, 0, 0, -2698865, -2752096, -2795327],
    [2799212, 2799212, 2799212, -2698865, -2752096, -2795327],
    [-7508, 1576769, 2799212, -532096, -2089173, -473865],
    [-2027558, 2799212, 779162, 2702750, -2089173, 2799212],
    [-2776365, -2776365, 0, -2698865, -2732096, -2678865],
    [-2779032, -2779032, 0, -2698865, -2745429, -2692199],
    [0, 75877, 2735950, -2012173, -2178096, -2056404],
    [0, 0, 2799212, -2752096, -2785327, -2752096],
    [0, 0, 2799212, -2752096, -2785327, -2752096],
    [0, 0, 2799212, -2752096, -2785327, -2752096],
    [-2799212, -2799212, -9423, -2795327, -2745981, -2799212],
    [-2799212, -2799212, -9423, -2795327, -2745981, -2799212],
    [-2799212, -2799212, -9423, -2795327, -2745981, -2799212],
]
extra = [0, 0, 0, 600, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
L = 10**17
T = 10**70
rows = range(5)
cols = range(18)
quota = (2,3,3,3,3)
B = [L + h for h in extra]
S = sum(B)
b = [q*L + 4*L//5 + h for q,h in zip(quota,offset)]
assert S == sum(b)
R = [tuple(i for i in rows if m>>i&1) for m in mask]
assert all(len(r)==3 for r in R)
U,P = {},{}
for k,r in enumerate(R):
    for i,u in zip(r,params[k][:3]):
        U[k,i] = u*L
    for (i,j),h in zip(combinations(r,2),params[k][3:]):
        P[k,i,j] = P[k,j,i] = L+h


def trees():
    for edges in combinations(combinations(rows,2),4):
        # Orient the tree away from root zero.
        seen = {0}
        todo = []
        for _ in range(4):
            for i,j in edges:
                if (i in seen) != (j in seen):
                    if j in seen:
                        i,j = j,i
                    todo.append((i,j))
                    seen.add(j)
                    break
        if len(seen) == 5:
            yield todo


@lru_cache(None)
def count(masks,targets):
    if not masks:
        return int(not any(targets))
    total = 0
    for i,t in enumerate(targets):
        if t and (masks[0]>>i)&1:
            total += count(masks[1:],targets[:i]+(t-1,)+targets[i+1:])
    return total


def check(edges,split,special):
    used = set(split)
    rest = [k for k in cols if k not in used and k not in special]
    q = list(quota)
    need = [b[i]-q[i]*L for i in rows]
    for k,i in special.items():
        q[i] -= 1
        need[i] -= extra[k]
    q = tuple(q)
    flows = {}
    for (i,j),k in reversed(list(zip(edges,split))):
        x = B[k]-need[j]
        assert 0 < x < B[k]
        flows[k] = (x,need[j])
        need[i] -= x
    assert need[0] == 0
    v = [0]*5
    for (i,j),k in zip(edges,split):
        x,y = flows[k]
        v[j] = v[i]+U[k,i]-U[k,j]+P[k,i,j]*(x-y)
    for (i,j),k in zip(edges,split):
        x,y = flows[k]
        h = sum(R[k])-i-j
        gap = v[h]+U[k,h]-P[k,h,i]*x-P[k,h,j]*y - (v[i]+U[k,i]-P[k,i,j]*y)
        assert gap != 0, (edges,split,special)
        if gap > 0:
            return None
    # A single uniform estimate covers every nonsplit column.
    assert max(v)-min(v)+2*max_u < min_p*min_b
    ways = count(tuple(sorted(mask[k] for k in rest)), q)
    if not ways:
        return None
    fixed = [(k,i) for k,(i,j) in zip(split,edges)] + [(k,j) for k,(i,j) in zip(split,edges)] + list(special.items())
    return ways, fixed, rest, q


def classes():
    for edges in trees():
        choices = [[k for k in cols if i in R[k] and j in R[k]] for i,j in edges]
        for split in product(*choices):
            if len(set(split))<4:
                continue
            special = [k for k in cols if extra[k] and k not in split]
            for pos in product(*(R[k] for k in special)):
                out = check(edges,split,dict(zip(special,pos)))
                if out is not None:
                    yield edges,out


cells = [(k,i) for k in cols for i in R[k]]
index = {p:i for i,p in enumerate(cells)}
max_u = max(map(abs,U.values()))
min_p = min(P.values())
min_b = min(B)


def matrix():
    """Explicit integer game in column-major order."""
    def entry(a,d):
        k,i = a
        m,j = d
        q = -P[k,i,j] if k==m and i!=j else 0
        gram = S*S*((i==j)+(k==m))-S*(b[i]+B[k]+b[j]+B[m])+sum(h*h for h in b+B)
        return S*S*q + S*(U[a]+U[d])-T*gram
    return [[entry(a,d) for d in cells] for a in cells]


def expand(fixed,rest,q):
    """Enumerate the distinct supports represented by one passing class."""
    if not rest:
        assert not any(q)
        yield sorted(index[e] for e in fixed)
        return
    k = rest[0]
    masks = tuple(sorted(mask[t] for t in rest[1:]))
    for i in R[k]:
        if q[i]:
            reduced = q[:i]+(q[i]-1,)+q[i+1:]
            if count(masks,reduced):
                yield from expand(fixed+[(k,i)],rest[1:],reduced)


def supports():
    for _,(_,fixed,rest,q) in classes():
        yield from expand(fixed,rest,q)


def direct(A,I):
    """Check one support directly using positive leading minors, scaled Cramer solution."""
    assert len(I)==len(set(I))==22
    t = I[-1]
    H = [[A[i][t]+A[t][j]-A[i][j]-A[t][t] for j in I[:-1]]+[A[i][t]-A[t][t]] for i in I[:-1]]
    d = 1
    for i in range(len(H)):
        h = H[i][i]
        assert h>0
        for j in range(i+1,len(H)):
            for k in range(i+1,len(H)+1):
                H[j][k],rem = divmod(h*H[j][k]-H[j][i]*H[i][k],d)
                assert rem==0
        d = h
    z = [0]*54
    for i in reversed(range(len(H))):
        z[I[i]],rem = divmod(H[i][-1]*d-sum(H[i][j]*z[I[j]] for j in range(i+1,len(H))),H[i][i])
        assert rem==0
    z[t] = d-sum(z)
    assert min(z[i] for i in I)>0
    pay = [sum(row[i]*z[i] for i in I) for row in A]
    for i,w in enumerate(pay):
        assert (w==pay[t] if i in I else w<pay[t])
    return z,d


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert len(cells)==54 and sum(quota)==14
    assert all(h>=0 for h in extra) and sum(extra)==600
    assert 0<min_p<=max(P.values())<2*L and max_u<L*L
    assert 23+sum(map(abs,offset))+sum(extra)<L//5
    assert all((q+1)*(min_b-1)>target+1 for q,target in zip(quota,b))
    beta = T//(22*23)-4*L
    assert beta>5*4*L*400*L**2 and T>4*L*S**2+2*L**2*S and S<19*L
    A = matrix()
    assert all(A[i][j]==A[j][i] for i in range(54) for j in range(54))
    total = 0
    checked = set()
    for edges,(ways,fixed,rest,q) in classes():
        total += ways
        key = tuple(edges)
        if key not in checked:
            direct(A,next(expand(fixed,rest,q)))
            checked.add(key)
    assert len(checked)==125
    assert total==3040458185
    assert total**24>15120**54
    assert 1498338649095**54<total*10**(12*54)<1498338649096**54
    print(json.dumps({'interval': [str(total)]*2}))


if __name__ == '__main__':
    main()
