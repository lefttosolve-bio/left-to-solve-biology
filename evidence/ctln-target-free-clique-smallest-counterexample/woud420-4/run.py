"""Exact uniform-parameter certificate for CTLN witnesses at all sizes from nine."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json

WITNESSES = {
    9: [160, 24, 290, 128, 320, 130, 10, 272, 10],
    10: [128, 24, 10, 128, 260, 130, 35, 272, 3, 160],
    11: [130, 516, 320, 128, 41, 130, 514, 260, 514, 128, 64],
    12: [130, 24, 10, 128, 260, 130, 128, 272, 10, 41, 2048, 128],
    13: [130, 24, 10, 128, 260, 130, 0, 272, 10, 4137, 4, 128, 22],
    14: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 0, 22, 260],
    15: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4],
    16: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4, 66],
    17: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66],
    18: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 10, 16384, 66, 4098],
    19: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66, 4098, 128],
    20: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 66, 4098, 128, 66],
    21: [130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130],
    22: [130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130, 128],
    23: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098],
    24: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128],
    25: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 1048704, 4, 66, 66, 4098, 128, 66, 130, 128, 4098, 128, 2],
    26: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634],
    27: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098, 128, 67108866, 20482, 128],
    28: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 2],
    29: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 268435458, 128],
    30: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2],
    31: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 1073741826, 128, 1073741826, 128],
    32: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 2],
    33: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 1081360],
    34: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601],
    35: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 524336, 1049601, 4294967313],
    36: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 524336, 1049601, 4296015888, 2],
    37: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601, 4296015888, 68719476738, 128],
    38: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21],
    39: [130, 24, 10, 128, 260, 130, 128, 272, 10, 274877911081, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 34359738385, 130],
    40: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16],
    41: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 66],
    42: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 68719476738, 80],
    43: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744],
    44: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128],
    45: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096],
    46: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 1073741840, 8388610, 128, 4096, 128],
    47: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2199023255552],
    48: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2],
    49: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096],
    50: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096, 128],
    51: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096, 128, 128],
    52: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2, 4096, 128, 128, 2],
}


def missing_rows(masks):
    n = len(masks)
    if not n or not any(masks):
        raise ValueError("the graph must be a nonclique")
    if any(not 0 <= row < 1 << n or row & (1 << i) for i,row in enumerate(masks)):
        raise ValueError("out-of-range bit or a self-nonedge")
    return [[j for j in range(n) if row & (1 << j)] for row in masks]


def determinant(matrix):
    """Bareiss fraction-free elimination with row pivoting."""
    rows = [list(row) for row in matrix]
    sign = 1
    previous_pivot = 1
    for col in range(len(rows) - 1):
        pivot_row = next(
            (row for row in range(col, len(rows)) if rows[row][col]), None
        )
        if pivot_row is None:
            return 0
        if pivot_row != col:
            rows[col], rows[pivot_row] = rows[pivot_row], rows[col]
            sign = -sign
        pivot = rows[col][col]
        for row in range(col + 1, len(rows)):
            for j in range(col + 1, len(rows)):
                value = pivot * rows[row][j] - rows[row][col] * rows[col][j]
                rows[row][j], remainder = divmod(value, previous_pivot)
                if remainder:
                    raise ArithmeticError("Bareiss division is inexact")
            rows[row][col] = 0
        previous_pivot = pivot
    return sign * rows[-1][-1]


def forward_differences(values):
    coefficients = []
    while values:
        coefficients.append(values[0])
        values = [right - left for left, right in zip(values, values[1:])]
    return coefficients


def characteristic(rows,sizes,s,t):
    n=len(rows)
    power=[[int(i==j) for j in range(n)] for i in range(n)]
    coefficients=[1]
    traces=[]
    for degree in range(1,n+1):
        scaled=[[size*x for x in row] for size,row in zip(sizes,power)]
        dense=[s*sum(col) for col in zip(*scaled)]
        result=[]
        for previous,sparse in zip(power,rows):
            dst=[a+b for a,b in zip(previous,dense)]
            for j in sparse:
                dst=[a+t*b for a,b in zip(dst,scaled[j])]
            result.append(dst)
        power=result
        traces.append(sum(power[i][i] for i in range(n)))
        total=sum((-1)**(j-1)*coefficients[degree-j]*traces[j-1] for j in range(1,degree+1))
        coefficient,rem=divmod(total,degree)
        assert rem==0
        coefficients.append(coefficient)
    return coefficients


def hurwitz(coeffs,h):
    n=len(coeffs)-1
    return determinant([[coeffs[k] if 0<=(k:=2*j+1-i)<=n else 0 for j in range(h)] for i in range(h)])


@lru_cache(None)
def basis(size):
    polys=[[F(1)]]
    for k in range(1,size):
        previous=polys[-1]
        p=[F(0)]*(k+1)
        for i,c in enumerate(previous):
            p[i]-=c*(k-1)/k
            p[i+1]+=c/k
        polys.append(p)
    return polys


def interpolate(values):
    v=[F(x) for x in values]
    coeff=[F(0)]*len(v)
    for factor,polynomial in zip(forward_differences(v),basis(len(v))):
        for i,c in enumerate(polynomial):
            coeff[i]+=factor*c
    out=[]
    for x in coeff:
        if x.denominator!=1:
            raise ArithmeticError("noninteger symbolic polynomial coefficient")
        out.append(x.numerator)
    return out


def tail_coefficients():
    rows=missing_rows([24,4,1,32,34,3,1])
    core=[1,1,1,3,4,1]
    start=42
    n=len(rows)
    assert all(n-1 not in r for r in rows)
    samples={}
    for t in range(3,3+n*(n+1)//2+1):
        for s in range(3,3+n+1):
            for k in range(start,start+n+1):
                samples[s,t,k]=characteristic(rows,[*core,k],s,t)
    bounds=[]
    for minor in range(1,n+1):
        td=minor*(minor+1)//2
        polynomial_k={}
        for u in range(td+1):
            for v in range(minor+1):
                grid=[hurwitz(samples[v+3,u+3,start+l],minor) for l in range(minor+1)]
                polynomial_k[u,v]=forward_differences(grid)
        for l in range(minor+1):
            by_s=[interpolate([polynomial_k[u,v][l] for u in range(td+1)])
                  for v in range(minor+1)]
            grid=[interpolate(column) for column in zip(*by_s)]
            if any(any(row) for row in grid):
                bounds.append((f"H{minor} difference {l}",grid))
    y_terms=[]
    matrix=[[int(i==j)+3*core[j]*(j in rows[i]) if j<n-1 else int(i==j)
             for j in range(n)] for i in range(n)]
    sign=1 if determinant(matrix)>0 else -1
    for index in range(-1,n):
        values=[]
        for u in range(n+1):
            sample=[[int(i==j)+(u+3)*core[j]*(j in rows[i]) if j<n-1 else int(i==j)
                     for j in range(n)] for i in range(n)]
            if index>=0:
                for row in sample:
                    row[index]=1
            values.append(sign*determinant(sample))
        y_terms.append((f"core determinant column {index}",[[a] for a in interpolate(values)]))
    return bounds+y_terms


def tail_positive(terms,rs,rt):
    for name,poly in terms:
        c=poly[0][0]
        radius=sum(abs(a)*rt**i*rs**j for i,row in enumerate(poly) for j,a in enumerate(row) if i+j)
        if c<=radius:
            return False,name,c,radius
    return True,"",0,F(0)


def characteristic_pencil_at(rows,t,u):
    n=len(rows)
    # det(wI + tN + uJ), before translating w=z+q.
    power=[[int(i==j) for j in range(n)] for i in range(n)]
    result=[1]
    traces=[]
    for degree in range(1,n+1):
        dense=[u*sum(col) for col in zip(*power)] if u else [0]*n
        next_power=[]
        for entries in rows:
            out=dense[:]
            for src in entries:
                out=[a+t*b for a,b in zip(out,power[src])]
            next_power.append(out)
        power=next_power
        traces.append(sum(power[i][i] for i in range(n)))
        total=sum((-1)**(j-1)*result[degree-j]*traces[j-1] for j in range(1,degree+1))
        coefficient,rem=divmod(total,degree)
        if rem:
            raise ArithmeticError("inexact Newton evaluation")
        result.append(coefficient)
    return result



def shifted_coefficients(rows,q,t):
    """Return the reduced characteristic coefficient intercept and s-slope."""
    n=len(rows)
    a=characteristic_pencil_at(rows,t,0)
    b=[right-left for left,right in zip(a,characteristic_pencil_at(rows,t,1))]
    h=max(i for i in range(n+1) if a[i] or b[i])
    def shift(poly):
        return [sum(poly[k]*comb(h-k,j-k)*q**(j-k) for k in range(j+1)) for j in range(h+1)]
    return shift(a),shift(b),n-h


def principal_hurwitz(coefficients):
    h=len(coefficients)-1
    first=[[coefficients[k] if 0<=(k:=2*j+1-i)<=h else 0 for j in range(h)] for i in range(h)]
    matrix=[row[:] for row in first]
    minors=[]
    previous=1
    for i in range(h):
        pivot=matrix[i][i]
        if not pivot:
            return [determinant([row[:k] for row in first[:k]]) for k in range(1,h+1)]
        minors.append(pivot)
        for j in range(i+1,h):
            for k in range(i+1,h):
                x,rem=divmod(pivot*matrix[j][k]-matrix[j][i]*matrix[i][k],previous)
                if rem:
                    raise ArithmeticError("inexact Hurwitz determinant division")
                matrix[j][k]=x
            matrix[j][i]=0
        previous=pivot
    return minors


def value(p,x):
    y=F(0)
    for c in reversed(p):
        y=y*x+c
    return y


def compress(p):
    p=list(p)
    while len(p)>1 and p[-1]==0:
        p.pop()
    return p


@lru_cache(maxsize=512)
def monomial_to_bernstein(d,a,b):
    den=[comb(d,j) for j in range(d+1)]
    return tuple(tuple(sum(F(comb(k,j)*comb(i,j),den[j])*a**(i-j)*(b-a)**j
                           for j in range(min(k,i)+1)) for i in range(d+1)) for k in range(d+1))


def bernstein(p,a,b):
    matrix=monomial_to_bernstein(len(p)-1,a,b)
    return [sum(coef*c for coef,c in zip(row,p)) for row in matrix]


def positive_on(p,a,b,depth=0):
    p=compress(p)
    if value(p,a)<=0 or value(p,b)<=0:
        return False
    if min(bernstein(p,a,b))>0:
        return True
    if depth==10:
        return False
    middle=(a+b)/2
    return positive_on(p,a,middle,depth+1) and positive_on(p,middle,b,depth+1)


def positive_on_box(poly, tbound, sbound, depth=0):
    ta,tb=tbound
    sa,sb=sbound
    columns=[compress(row) for row in poly]
    s_degree=max(map(len,columns))-1
    s_coefficients=[bernstein(row+[0]*(s_degree+1-len(row)),sa,sb) for row in columns]
    t_coefficients=[bernstein(compress(column),ta,tb) for column in zip(*s_coefficients)]
    if all(min(c)>0 for c in t_coefficients):
        return True
    if depth==10:
        return False
    if tb-ta>=sb-sa:
        half=(ta+tb)/2
        return positive_on_box(poly,(ta,half),sbound,depth+1) and positive_on_box(poly,(half,tb),sbound,depth+1)
    half=(sa+sb)/2
    return positive_on_box(poly,tbound,(sa,half),depth+1) and positive_on_box(poly,tbound,(half,sb),depth+1)


def stable_parameter_square(masks,q,rnum):
    r=F(rnum,q)
    t=3*q+rnum
    intercept,slope,units=shifted_coefficients(missing_rows(masks),q,t)
    h=len(slope)-1
    s0=3*q
    lower=-rnum
    upper=F(t)*(3+r)/(3-r)-s0
    matrix=[]
    for d in range(h+1):
        matrix.append(principal_hurwitz([a+(s0+d)*b for a,b in zip(intercept,slope)]))
    for i,column in enumerate(zip(*matrix),1):
        polynomial=interpolate(column[:i+1])
        for d in range(i+1,len(column)):
            if value(polynomial,d)!=column[d]:
                raise ArithmeticError("rank-one Hurwitz degree cross-check")
        if not positive_on(polynomial,F(lower),upper):
            raise ArithmeticError(f"unresolved Hurwitz determinant {i} at order {len(masks)}")
    return h,units


def exact_equilibrium_region(masks,radius):
    rows=missing_rows(masks)
    n=len(rows)
    denominator=characteristic_pencil_at(rows,1,0)
    p=[[1]*n]
    for k in range(1,n):
        last=p[-1]
        p.append([denominator[k]-sum(last[j] for j in row) for row in rows])
    if any(sum(p[-1][j] for j in row)!=denominator[n] for row in rows):
        raise ArithmeticError("invalid normalized-equilibrium polynomial identity")
    test=[denominator,*map(list,zip(*p))]
    sign=1 if value(denominator,F(3))>0 else -1
    lower,upper=3-radius,3+radius
    for polynomial in test:
        while len(polynomial)>1 and polynomial[-1]==0:
            polynomial.pop()
        if not positive_on([sign*x for x in polynomial],lower,upper):
            raise ArithmeticError(f"unresolved positive equilibrium at order {n}")




def main():
    radius=F(1,448)
    for n,masks in sorted(WITNESSES.items()):
        if n!=len(masks):
            raise ArithmeticError("wrong witness size")
        exact_equilibrium_region(masks,radius)
        reduced,unit=stable_parameter_square(masks,radius.denominator,radius.numerator)
        print(f"order {n}: {reduced} remaining eigenvalues, {unit} unit factors")
    if set(WITNESSES)!=set(range(9,53)):
        raise ArithmeticError("incomplete finite coverage")
    tail=tail_coefficients()
    tail_radius=F(1,256)
    if not tail_positive(tail,tail_radius,tail_radius)[0]:
        raise ArithmeticError("incomplete infinite family coverage")
    print("Every n >= 9: |s-3|, |t-3| <= 1/448.")
    print("Every n >= 53: |s-3|, |t-3| <= 1/256.")
    print(json.dumps({"interval":["1","1"]}))


if __name__=="__main__":
    main()
