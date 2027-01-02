"""Adjacent NK rings. Exact enclosures, pressure and finite-size bounds.
The final line addresses the Gaussian K=1 probability constant.
The preceding line preserves the original diagnostic quantities.
The stronger finite bounds are checked by assertions, see README.md.
The mathematical reductions and error budget are in README.md.
"""
import json
from fractions import Fraction as Q
from functools import lru_cache, cache
from itertools import product
from math import comb, factorial, gcd, isqrt

# The official sandbox grants one CPU even when it exposes many cores.
if __name__ == "__main__":
    import os
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

if not __debug__:
    raise SystemExit("Assertions required")

M = 20
BINS, MESH, DEG, W, E = 16, 2, 12, 15, 18
DEG_OUT = DEG + W + E + 1
PREC = 54
S = 1 << PREC
UNIT = 10**48


def pi_bounds(last):
    def arctan(b, n):
        return sum(Q((-1)**k, (2*k+1)*b**(2*k+1)) for k in range(n+1))
    assert last%2 == 0
    lo = 16*arctan(5,last+1)-4*arctan(239,last)
    hi = 16*arctan(5,last)-4*arctan(239,last+1)
    return lo,hi


def decimal_pair(a,b,n):
    D = 10**n
    def fmt(u):
        sign = '-' if u<0 else ''
        return sign + str(abs(u)//D)+'.'+str(abs(u)%D).zfill(n)
    assert a <= b
    return [fmt(int(a*D//1)),fmt(-int((-b*D)//1))]


def center(x, integrated):
    # exp(-x) or integral from 0 to 1 of exp(-x t^2).
    assert 0 <= x <= 64
    a = Q(1)
    total = Q(0)
    for k in range(331):
        total += Q(a,2*k+1 if integrated else 1)
        a = -a*x/(k+1)
    assert abs(a)<Q(1,10**80)
    return total


def gauss_poly(c, variance, initial, degree):
    # In powers of v for exp(-(c+v/2)^2/(2*variance)).
    out = [initial]
    for k in range(1, degree+1):
        prev2 = out[-2] if k>=2 else 0
        out.append(int((-c*out[-1]/MESH-Q(prev2,MESH**2))//(variance*k)))
    return out


def kernel_polynomials():
    pi0,pi1 = pi_bounds(80)
    assert 3<pi0<pi1<4 and pi1-pi0<Q(1,10**95)
    scale1 = isqrt(2*UNIT**2//pi1)
    scale2 = isqrt(UNIT**2//pi1)
    assert (scale1+2)**2*pi0>2*UNIT**2 and (scale2+2)**2*pi0>UNIT**2
    density=[]
    for i in range(BINS):
        c = Q(2*i+1,2*MESH)
        u = int(scale1 * center(c*c/2, False)//1)
        a = gauss_poly(c,1,u,W)
        # Denominator UNIT*2^W, transformed from v=t-1/2.
        density.append([sum(a[j]*comb(j,k)*(-1)**(j-k)*(1<<(W-j+k))
                            for j in range(k,W+1)) for k in range(W+1)])
    e = {}
    for i in range(2*BINS):
        c=Q(i,MESH)
        u=int(scale2*center(c*c/4,False)//1)
        co=gauss_poly(c,2,u,E-1)
        e[i]=[int(c*scale2*center(c*c/4,True)//1)]+[
            z//(MESH*(k+1)) for k,z in enumerate(co)]
        if i:
            e[-i]=[(-1)**(k+1)*z for k,z in enumerate(e[i])]
    assert Q(1,4)**16 / (2**8*factorial(8)) < Q(3,10**17)
    assert Q(1,2)**19 / (4**9*factorial(9)*19) < Q(3,10**17)
    return density,e


def matrices():
    """Exact integrals of Taylor polynomials, floor-scaled at the last step."""
    f,e=kernel_polynomials()
    d=DEG_OUT
    L=factorial(d)
    den=2*(1<<W)*UNIT**2*L
    lift=factorial(d)
    weight=[lift//comb(d,k) for k in range(d+1)]
    rows=[[comb(b,k)*weight[k] for k in range(b+1)] for b in range(d+1)]
    def bern(a):
        return [sum(x*y for x,y in zip(row,a)) for row in rows]

    maps=[[] for _ in range(4)]
    integration=[]
    for i in range(BINS):
        # Integrals against output Bernstein polynomials.
        for a in range(d+1):
            v=sum(Q(c*factorial(a+k)*factorial(d),factorial(a)*factorial(d+k+1)) for k,c in enumerate(f[i]))
            integration.append(int((v*S)//(2*(1<<W)*UNIT)))
        for a in range(DEG+1):
            pol=[0]*(W+DEG+1)
            for j,z in enumerate(f[i]):
                for h in range(DEG-a+1):
                    pol[j+a+h]+=z*comb(DEG,a)*(-1)**h*comb(DEG-a,h)
            mom=[sum(z*(L//(i+k+1)) for i,z in enumerate(pol)) for k in range(E+1)]
            free=lift*UNIT*mom[0]
            def full(idx):
                y=e[idx]
                return bern([(-1)**b*sum(y[k]*comb(k,b)*mom[k-b]
                             for k in range(b,E+1)) for b in range(E+1)])
            row=[[] for _ in maps]
            for j in range(BINS):
                summed=full(i+j+1)[::-1]
                diff=full(i-j)
                if i==j:
                    # integral on t<u of erf((u-t)/4).
                    part=[0]*(d+1)
                    for k,z in enumerate(e[0]):
                        if z:
                            for v,c in enumerate(pol):
                                part[v+k+1]+=z*c*factorial(v)*factorial(k)*(L//factorial(v+k+1))
                    right=bern(part)
                    left=[r+v for r,v in zip(right,diff)]
                elif i>j:
                    left=diff
                    right=[0]*(d+1)
                else:
                    left=[0]*(d+1)
                    right=[-v for v in diff]
                for l,r,h in zip(left,right,summed,strict=True):
                    for output,num in zip(row,(2*l,2*r,h-l-r,free-h)):
                        output.append((S*num)//(2*den*lift))
            for out,v in zip(maps,row):
                out.append(v)
    elev=[]
    for i in range(DEG+1):
        elev.append([S*comb(DEG,i)*comb(d-DEG,j-i)//comb(d,j)
                     if i<=j<=d-DEG+i else 0 for j in range(d+1)])
    return tuple(np.array(m,dtype=np.int64) for m in maps), np.array(elev,dtype=np.int64), integration


@lru_cache(None)
def log_range(x):
    # Natural logarithm, powers of two and the odd atanh series.
    assert x > 0
    k=0
    while x>=2:
        x/=2
        k+=1
    while x<1:
        x*=2
        k-=1
    def odd(v):
        t=(v-1)/(v+1)
        return 2*sum(t**j/j for j in range(1,46,2))
    c=k*odd(Q(2))+odd(x)
    e=(abs(k)+1)*Q(3,47*3**47)
    return c-e,c+e


def Z(s):
    return s[0]+s[3]


def edges(s):
    a,b,c,d=s
    x,y=a+c,b+d
    return [(a,a,d,d),(x,0,0,y),(x,a,0,d),(a,0,d,y),(x,x,0,0),(0,0,y,y)]


def key(s):
    m=gcd(*s)
    assert m>0
    return tuple(a//m for a in s)


def support(s):
    return tuple(i for i,a in enumerate(s) if a)


def span(s,t):
    assert support(s)==support(t)
    vals=[Q(a,b) for a,b in zip(s,t) if b]
    return max(vals)/min(vals)


def construct(cap):
    """Return the projective states, projection law and local reward brackets."""
    states=[(1,1,0,0),(0,0,1,1)]
    ix={s:i for i,s in enumerate(states)}
    for s in states:
        for raw in edges(s):
            v=key(raw)
            if v not in ix and max(v)<=cap:
                ix[v]=len(states)
                states.append(v)
    pools={}
    for s in states:
        pools.setdefault(support(s),[]).append(s)

    @lru_cache(None)
    def project(v):
        if v in ix:
            return [(ix[v],Q(1))],Q(0),Q(0)
        pool=pools[support(v)]
        best=Q(10**6)
        for x in pool:
            y=tuple(a-b for a,b in zip(v,x))
            if min(y)<0 or support(y)!=support(v) or key(y) not in ix:
                continue
            # v=x+y. Jensen loss via the range of the two future values.
            loss=(span(x,y)-1)**2/8
            if loss<best:
                best=loss
                choice=([(ix[x],Q(Z(x),Z(v))),(ix[key(y)],Q(Z(y),Z(v)))],
                        Q(0),loss)
        if best>Q(1,200):
            t=min(pool,key=lambda u:span(v,u))
            if span(v,t)-1<best:
                mult=[Q(a*Z(t),b*Z(v)) for a,b in zip(v,t) if b]
                choice=([(ix[t],Q(1))],log_range(min(mult))[0],log_range(max(mult))[1])
        return choice

    routes=[]
    rewards=[]
    for s in states:
        val=[]
        route=[]
        for raw in edges(s):
            children,lo,hi=project(key(raw))
            assert all(p>0 for j,p in children) and sum(p for j,p in children)==1
            a,b=log_range(Q(Z(raw),Z(s)))
            r=(int((a+lo)*S//1),int(-(-(b+hi)*S//1)))
            assert -8*S<=r[0]<=r[1]<=8*S
            route.append(children)
            val.append(r)
        routes.append(route)
        rewards.append(val)
    return states,routes,rewards


def interpolation(d, nodes):
    return np.array([[comb(d,i)*x**i*(1-x)**(d-i) for i in range(d+1)] for x in nodes])


def propose(maps, routes):
    """Floating point is used only to find trial Bernstein coefficients."""
    n=DEG+1
    pts=(1-np.cos((np.arange(n)+0.5)*np.pi/n))/2
    interp=np.linalg.solve(interpolation(DEG,pts),interpolation(DEG_OUT,pts)).T
    def compact(v):
        return (v.reshape(-1,DEG_OUT+1)@interp).reshape(-1,n*BINS)
    L,R,A,F=[compact(v.astype(float)/S) for v in maps]
    source=np.zeros((len(routes),n*BINS))
    source[0]=source[1]=F.sum(axis=0)
    dst=[]
    for c in range(4):
        terms=[(i,j,float(w)) for i,row in enumerate(routes) for j,w in row[c]]
        dst.append([np.array(v) for v in zip(*terms)])
    p=source.copy()
    for _ in range(105):
        v=source.copy()
        both=p@A
        for values,(ii,jj,weights) in zip((p@L,p@R,both,both),dst):
            np.add.at(v,jj,values[ii]*weights[:,None])
        p=v
    assert np.all(np.isfinite(p)) and np.max(np.abs(p)) < 1
    return np.rint(p*S).astype(np.int64)


def check_array(a, bound):
    assert a.dtype==np.int64 and -bound <= int(a.min()) and int(a.max()) <= bound


def dot_fixed(a,b):
    # Four exact signed products. Inner length <=208, limbs <=2^27.
    check_array(a,S)
    check_array(b,S)
    assert a.ndim==b.ndim==2 and a.shape[1]==b.shape[0]<=208
    radix=1<<(PREC//2)
    assert radix**2==S and (2*a.shape[1]+1)*S<2**63
    ah,al=divmod(a,radix)
    bh,bl=divmod(b,radix)
    # Row blocks bound the live buffers. Sum over the entire inner
    # dimension before either floor, including for negative inputs.
    def dot(x,y):
        return np.einsum("ik,kj->ij",x,y,optimize=False)
    out=np.empty((a.shape[0],b.shape[1]),dtype=np.int64)
    for start in range(0,len(a),256):
        rows=slice(start,start+256)
        high=dot(ah[rows],bh)
        mid=dot(ah[rows],bl)+dot(al[rows],bh)
        low=dot(al[rows],bl)
        out[rows]=high+(mid+low//radix)//radix
    return out


def colnorm(a):
    # Python-integer guard before taking a column sum in NumPy.
    check_array(a,32*S)
    assert sum(np.max(np.abs(a),axis=1).tolist()) < 2**63
    return int(np.max(np.sum(np.abs(a),axis=0)))


def transition_certificate(trial,maps,elev,moments,routes,rewards):
    n=len(routes)
    assert (MESH,BINS,DEG,W,E,PREC)==(2,16,12,15,18,54)
    assert n<=3000 and trial.shape==(n,208)
    assert colnorm(trial)<=2*S
    elevated=dot_fixed(trial.reshape(-1,DEG+1),elev).reshape(n,-1)
    assert colnorm(elevated)<=3*S
    forced=dot_fixed(np.full((1,trial.shape[1]),S,dtype=np.int64),maps[-1])[0]
    check_array(forced,S)
    # Route one exact image at a time. The integer rewards and masses
    # are added exactly. Round each edge separately.
    new=np.zeros_like(elevated)
    new[0]=new[1]=forced
    assert len(moments)==752 and all(0<=z<=S for z in moments)
    lower=upper=mass=0
    for kernel,cols in zip(maps,((0,),(1,),(2,3),(4,5)),strict=True):
        image=dot_fixed(trial,kernel)
        assert colnorm(image)<=3*S
        check_array(image,S)
        for i,row in enumerate(image):
            value=sum(x*y for x,y in zip(row.tolist(),moments,strict=True))
            for c in cols:
                mass+=value
                a,h=rewards[i][c]
                lower+=min(a*value,h*value)
                upper+=max(a*value,h*value)
                if c<4:
                    for j,weight in routes[i][c]:
                        assert 0<weight.numerator<=weight.denominator<=100
                        new[j]+=(row*weight.numerator)//weight.denominator
        del row,image
    # L1 defect in the stationary equation on [0,8].
    residual=Q(colnorm(new-elevated),S)
    eps=Q(1,10**15)  # both scalar Taylor approximation errors
    table=20*eps+Q(2*208+n,S)
    defect=residual+6*table+Q(9*n+416,S)
    tail=Q(2,10**15)
    assert sum(Q(32**k,factorial(k)) for k in range(85))>Q(1,8*tail)
    state_error=6*(defect+tail)

    joint_error=state_error+2*tail+6*(table+24*eps+Q(3*752,S))
    assert abs(Q(mass,S*S)-1)<=joint_error
    return (Q(lower,S**3)-8*joint_error, Q(upper,S**3)+8*joint_error), residual,joint_error


# Backward test for fractional moments. Floats choose test vectors only.
def compress_kernels(maps):
    n=DEG+1
    x=(1-np.cos((np.arange(n)+0.5)*np.pi/n))/2
    P=np.linalg.solve(interpolation(DEG,x),interpolation(DEG_OUT,x)).T
    return tuple(((b.astype(float).reshape(-1,DEG_OUT+1)/S)@P).reshape(n*BINS,n*BINS)
                 for b in (maps[1],maps[0],maps[2],maps[3]))


@cache
def scaled_exponential(r,upper):
    # Outward floor/ceil plus one unit for the tail at order 64.
    assert -8*S<=r<=8*S
    x=Q(r,S)
    a,b=x.numerator,x.denominator
    num=den=1
    for k in range(64,0,-1):
        den*=k*b
        num=den+num*a
    assert 2*8**65*S < factorial(65)
    return -((-num*S)//den)+1 if upper else (num*S)//den-1


def moment_costs(states,routes,rewards):
    # For a two-child projection log(sum w_i t_i^s) has second
    # derivative at most (log(t_1/t_2))^2 / 4.
    out=[]
    for i,s in enumerate(states):
        row=[]
        for j,t in enumerate(edges(s)):
            if len(routes[i][j])==1:
                lo,hi=rewards[i][j]
                row.append((lo,hi,0))
            else:
                (u,a),(v,b)=routes[i][j]
                x,y=states[u],states[v]
                assert a+b==1 and support(x)==support(y)==support(t)
                assert all(Q(k,Z(t))==a*Q(m,Z(x))+b*Q(n,Z(y))
                           for k,m,n in zip(t,x,y,strict=True))
                d=max(abs(l) for m,n in zip(x,y) if m
                      for l in log_range(Q(m*Z(y),n*Z(x))))
                lo,hi=log_range(Q(Z(t),Z(s)))
                row.append((int(lo*S//1), int(-(-hi*S//1)), int(-(-d*d*S/8//1))))
        out.append(row)
    return out


def moment_edges(p,upper,routes,rewards):
    # Even a dyadic float can spoil a directed rounding at scale S.
    if type(p) not in (int,Q):
        raise TypeError("Exact rational exponent required")
    p=Q(int(p.numerator),int(p.denominator))
    assert 0<=p<=Q(11,10)
    assert all(1<=len(cell)<=2 for row in routes for cell in row)
    # Group the edges by kernel. For each entry use a factor no larger
    # than the lower comparison or no smaller than the upper comparison.
    out=[]
    for k,cols in enumerate(((0,),(1,),(2,3),(4,5))):
        dest=[]
        for i,row in enumerate(routes):
            for c in cols:
                lo,hi,risk=rewards[i][c]
                penalty=p*(1-p)*risk
                val=(p*hi+max(0,penalty)) if upper else (p*lo+min(0,penalty))
                code=int(-(-val//1) if upper else val//1)
                weight=scaled_exponential(code,upper)
                s=0
                for j,prob in row[c]:
                    a,b=prob.numerator,prob.denominator
                    g=-((-weight*a)//b) if upper else weight*a//b
                    assert g>0
                    dest.append((i,j,g))
                    s+=g
                assert s<=4*S
        assert len(dest)<=2*len(routes)*len(cols)
        if k==3:
            assert all(j in (0,1) for i,j,g in dest)
        out.append(tuple(np.array(v,dtype=np.int64) for v in zip(*dest)))
    return out


def referenced_rows(indices,n):
    """Return destination rows once, with an inverse for the original edge order."""
    assert indices.ndim==1 and indices.min()>=0 and indices.max()<n
    used,lookup=np.unique(indices,return_inverse=True)
    assert np.array_equal(used[lookup],indices)
    return used,lookup


def power_trial(maps,groups,n):
    h=np.full((n,208),0.5)
    plans=[]
    for src,dst,w in groups:
        # Each group stores edges in source order. Process the first
        # edge of every source, then the second, etc. Keep addition order.
        starts=np.searchsorted(src,np.arange(n+1))
        assert starts[0]==0 and starts[-1]==len(src)==len(dst)==len(w)
        counts=np.diff(starts)
        assert np.all((1<=counts)&(counts<=4))
        entries=[]
        for k in range(int(counts.max())):
            idx=np.flatnonzero(counts>k)
            which=starts[idx]+k
            assert np.array_equal(src[which],idx)
            out=slice(None) if len(idx)==n else idx
            entries.append((out,dst[which],w[which,None].astype(float)/S))
        plans.append(entries)
    for _ in range(56):
        y=np.zeros_like(h)
        # Preserve the original BLAS product dimensions. Changing the
        # number of rows can change float rounding on another backend.
        for k,(b,entries) in enumerate(zip(maps,plans,strict=True)):
            values=(h[:2] if k==3 else h)@b
            for i,j,w in entries:
                y[i]+=values[j]*w
        rate=y.max()*2
        h=y/rate
    assert 0.001<h.min()<=h.max()<1 and 0.5<rate<2
    return h,rate


def hadamard_fixed(x,y):
    # Elementwise floor of xy/S. Either argument can broadcast.
    check_array(x,S)
    check_array(y,4*S)
    R=1<<(PREC//2)
    assert R*R==S and 16*S<2**63
    a,b=divmod(x,R)
    c,d=divmod(y,R)
    return a*c+(a*d+b*c+(b*d)//R)//R


def backward_enclosure(maps,elev,weights,n,proposal):
    h_guess,rate=proposal
    t=np.rint(h_guess*S).astype(np.int64)
    check_array(t,S)
    assert t.shape==(n,208) and int(t.min())>0
    rb=int(round(rate*S))
    assert S//2<rb<2*S
    rat=np.array(rb,dtype=np.int64)
    lift=dot_fixed(t.reshape(-1,DEG+1),elev).reshape(n,-1)
    check_array(lift,S)
    rhs=hadamard_fixed(lift,rat)
    lhs=np.zeros_like(lift)
    peak=int(t.max())
    for k,(j,(a,b,g)) in enumerate(zip((1,0,2,3),weights,strict=True)):
        # Keep all edges, including repeated targets. Also bound the
        # rows not read by this group, or check the full product.
        used,lookup=referenced_rows(b,2 if k==3 else n)
        if peak*colnorm(maps[j])<=S*S:
            dest=dot_fixed(t[used],maps[j])
        else:
            dest=dot_fixed(t[:2] if k==3 else t,maps[j])
            lookup=b
        check_array(dest,S)
        # At most two directions per rule, and six rules.
        for u in range(0,len(a),256):
            r=slice(u,u+256)
            np.add.at(lhs,a[r],hadamard_fixed(dest[lookup[r]],g[r,None]))
    size=int(np.max(np.abs(lhs-rhs)))
    eps=Q(1,10**15)
    tail=2*eps
    # Sum of all row weights <=24. Each polynomial has sup norm <=1.
    # 12 projection terms, one rate floor, 14 elevation units times two.
    radius=Q(size+12+1+28,S)+24*(12*eps+Q(209,S))+32*tail
    radius/=Q(int(t.min()),S)
    lo,hi=Q(rb,S)-radius,Q(rb,S)+radius
    assert Q(3,4)<lo<=hi<2 and 4*(1+8*tail)<8*hi
    assert hi>=1
    factor=Q(4)*(Q(int(t.max()),S)+8*tail)/Q(int(t.min()),S)/(1-Q(16,100)**3)
    trace=dict(minimum=str(int(t.min())),maximum=str(int(t.max())),
               scale=str(S),trial_rate_scaled=str(rb),defect_units=size,
               upper_multiplier=str(hi))
    return lo,hi,size,factor,trace


def pressure_at(p,routes,rewards,maps,elev,compressed,upper_only=False):
    lows=[]
    highs=[]
    bits=[]
    for upper in ((True,) if upper_only else (False,True)):
        weights=moment_edges(p,upper,routes,rewards)
        prop=power_trial(compressed,weights,len(routes))
        a,b,defect,factor,trace=backward_enclosure(maps,elev,weights,len(routes),prop)
        lows.append(log_range(a)[0])
        highs.append(log_range(b)[1])
        bits.append(defect)
    assert lows[0]<=highs[-1]
    return (None if upper_only else lows[0]),highs[-1],bits,factor,trace


# Gaussian annealed growth and change of measure. The two parity blocks use
# the scaled Hermite factorization of mrcoven94, biology PR 488.
def floor_q(x):
    return x.numerator//x.denominator


def ceil_q(x):
    return -floor_q(-x)


def gaussian_weights(t, length, D):
    # r=(sqrt(1+2 b^2)-1)/(sqrt(1+2 b^2)+1), b^2=(1-2t)/(1+2t).
    assert Q(0) <= t < Q(1,2)
    b2=(1-2*t)/(1+2*t)
    v=isqrt(floor_q((1+2*b2)*D**2))
    lo=(v-D)*D//(v+D)
    hi=1+(v+1-D)*D//(v+1+D)
    assert 0 < lo <= hi and 100*hi < 27*D
    ql,qu=lo*lo//D,1+hi*hi//D
    al=isqrt((D-qu)*D)
    au=1+isqrt((D-ql)*D)
    pi0,pi1=pi_bounds(350)
    cl=floor_q(Q(al*lo,2*D)/pi1)
    cu=ceil_q(Q(au*hi,2*D)/pi0)
    weights=[]
    for j in range(length):
        weights.append((al,au,cl,cu))
        k=2*j+1
        al=al*ql*k//((k+1)*D)
        au=1+au*qu*k//((k+1)*D)
        cl=cl*ql*(k+1)//((k+2)*D)
        cu=1+cu*qu*(k+1)//((k+2)*D)
    return weights


def seed(weights,D):
    # Newton supplies a trial. Neither its convergence nor rounding is assumed.
    v=57*D//100
    for _ in range(10):
        x,dx,y,dy=0,0,D,0
        for a,_,c,_ in weights:
            dx += a*(dy-(y*D//v))//v
            x += a*y//v
            dy -= c*(dx-(x*D//v))//v
            y -= c*x//v
        v -= D*(2*y-x)//(2*dy-dx)
    return v


def shoot(weights,D,v):
    # Range of 2y_m - x_m at v/D. Only nonnegative iterates are used.
    assert v>D//2
    xl=xu=0
    yl=yu=D
    for al,au,cl,cu in weights:
        assert 0 <= al <= au and 0 <= cl <= cu
        assert 0 <= yl <= yu
        xl+=al*yl//v
        xu+=-((-au*yu)//v)
        yl-= -((-cu*xu)//v)
        yu-= cl*xl//v
    return 2*yl-xu,2*yu-xl


def spectral_tail(t, length, allowance):
    # Rayleigh bound with the squared discarded Hilbert-Schmidt norm.
    # Avoid rounding the square root in the coefficient envelope.
    assert type(t) is Q and Q(0) <= t < Q(1, 2)
    assert type(length) is int and length > 0
    assert type(allowance) is Q and allowance > 0
    r = Q(1, 4) if t == Q(3, 100) else Q(26795, 100000)
    b2 = (1-2*t)/(1+2*t)
    assert 1 + 2*b2 < ((1+r)/(1-r))**2
    assert r < Q(27, 100) and 1-r*r > Q(96, 100)**2
    assert (Q(59, 96)*r**(2*length))**2 < (length+1)*allowance**2


def gaussian_bound(t, places, length, precision10):
    assert type(places) is type(precision10) is int and 0 < places <= precision10
    D=10**precision10
    weights=gaussian_weights(t,length,D)
    center0=seed(weights,D)
    h=10**(precision10-places)
    left,right=center0-h,center0+h
    assert left>D//2 and shoot(weights,D,left)[1]<0
    assert shoot(weights,D,right)[0]>0
    spectral_tail(t, length, Q(h,D))
    # Orthogonal compression can only lower the largest eigenvalue.
    return Q(left,D), Q(right+h,D)


def gaussian_results():
    a,b=gaussian_bound(Q(0),411,358,440)
    c,d=gaussian_bound(Q(3,100),28,23,52)
    u,v=decimal_pair(a,b,399)
    assert Q(v)-Q(u) == Q(1,10**399)
    assert Q("0.57") < a < b < Q("0.58")
    assert Q("0.566") < c < d < Q("0.567")
    # Trace tails scaled by lambda^N.
    assert Q(1,3)-a*a < (Q(16,100)*a)**2
    assert Q(1,2)-c*c < (Q(3,4)*c)**2
    assert 1+Q(3,4)**3 < 2*(1-Q(16,100)**3)

    t,s,h=Q(3,100),Q(28,1000),Q(114,1000)
    r0=s*h+log_range(1-4*s*s)[0]/2
    r1=log_range(a/d)[0]+log_range(1-4*t*t)[0]/2-t*h
    assert min(r0,r1)>Q(16,10000)
    # Remove just the leading zero of 0.xxx to fit the site parser.
    assert u.startswith("0.") and v.startswith("0.")
    return (log_range(2*a)[0],log_range(2*b)[1]), dict(
        interval=[u[1:],v[1:]],
        tilted=decimal_pair(c,d,23),
        rarity_exponent_lower=decimal_pair(r0,r0,12)[0],
        lost_mass_exponent_lower=decimal_pair(r1,r1,12)[0])


# Uniform K=2. Independent table tilt and a transfer with three marks.
@cache
def choose(n):
    return tuple(comb(n, k) for k in range(n+1))


def reflect(v):
    # Substitute 1-y for w, with w^j/(j!(n-j)!) coordinates.
    n = len(v)-1
    return [(-1)**j*sum(a*b for a, b in zip(v[j:], choose(n-j)))
            for j in range(n+1)]


def zeros(d):
    return [[0]*(d+1-i) for i in range(d+1)]


def combine(terms):
    # Each input is a polynomial on both triangles, at equal scale and degree.
    terms = [(w, g) for w, g in terms if w and g is not None]
    if not terms:
        return None
    weights, arrays = zip(*terms)
    return tuple([[sum(a*b for a, b in zip(weights, entries)) for entries in zip(*rows)]
                  for rows in zip(*sides)] for sides in zip(*arrays))


@cache
def spline(l, upper):
    # 720 F_l(1+w) = sum a[j] w^j + sum b[j] (-w)_+^j.
    # F_l(s) integrates the first l factors (1-2u) on the cut unit cube.
    a, b = [0]*7, [0]*7
    for h in range(l+1):
        k = 3+h
        scale = comb(l, h)*(-2)**h*(720//factorial(k))
        for j in range(k+1):
            a[j] += scale*comb(k, j)
        a[k] -= scale*(3-2*l+2*h)
        b[k] += scale*(3-2*l+2*h)*(-1)**k
    if upper and l % 2 == 0:
        a = [-v for v in a]
        b = [-v for v in b]
        if l == 0:
            a[0] += 720
    return a, b


def half_moments(A):
    # On x+y<=1, R=1-x-y. Store A[i][j] multiplying
    # R^i y^j/(i! j! (d-i-j)!) with a separate common scale.
    # On the other half reflect x and y. Integrate z^m/m! over z<=1-y.
    d = len(A)-1
    ans = []
    for m in range(7):
        v = [0]*(d+2+m)
        for i, row in enumerate(A):
            for j, a in enumerate(row):
                v[i+j+1+m] += comb(j+m, m)*a
        ans.append(v)
    return ans


def integrate_side(A, left, right, kernels):
    # w=z-R. Use full moments for w^j and a beta integral on [0,R]
    # for the truncated powers. Elevate directly to degree D=d+7.
    d = len(A)-1
    D = d+7
    result = [zeros(D) for _ in kernels]
    for m in range(7):
        v = reflect(left[m])
        for h in range(m+1):
            for j, val in enumerate(right[h]):
                v[j] += (-1)**h*comb(len(v)-1-j, m-h)*val
        for out, (a, _) in zip(result, kernels):
            for k in range(m, 7):
                if a[k] == 0:
                    continue
                i = k-m
                c = a[k]*(-1)**i*factorial(k)*factorial(6-k)
                for j, val in enumerate(v):
                    out[i][j] += c*comb(D-i-j, 6-k)*val
    for l in range(d+1):
        weights = [v*(-1)**(l-j) for j, v in enumerate(choose(l))]
        v = reflect([sum(b*A[l+k-j][j] for j, b in enumerate(weights))
                     for k in range(d-l+1)])
        for out, (_, b) in zip(result, kernels):
            for k in range(3, 7):
                if b[k] == 0:
                    continue
                i = l+1+k
                c = b[k]*factorial(k)*factorial(6-k)
                for j, val in enumerate(v):
                    out[i][j] += c*comb(D-i-j, 6-k)*val
    return result


def pair_of_transfers(g, l):
    a, b = g
    u, v = half_moments(a), half_moments(b)
    low = integrate_side(a, u, v, [spline(k, False) for k in (l, l+1)])
    high = integrate_side(b, v, u, [spline(k, True) for k in (l, l+1)])
    return list(zip(low, high))


def affine_x(terms):
    # Give every summand degree d+1, multiplying by b + c*(1-2*x).
    terms = [(b, c, g) for b, c, g in terms if g is not None and (b or c)]
    if not terms:
        return None
    D = len(terms[0][2][0])
    out = (zeros(D), zeros(D))
    for b, c, g in terms:
        for half, A in enumerate(g):
            B = out[half]
            s = c if half == 0 else -c
            for i, row in enumerate(A):
                for j, v in enumerate(row):
                    B[i][j] += (b-s)*(D-i-j)*v
                    B[i+1][j] += 2*s*(i+1)*v
                    B[i][j+1] += 2*s*(j+1)*v
    return out


def step(h, theta):
    # State h=sum h[4*i+2*j+k](x,y) a^i b^j c^k. One step multiplies
    # the denominator by 720*theta.denominator, and increases degree by 8.
    num, den = theta.numerator, theta.denominator
    out = [None]*8
    for i in (0, 1):
        f = h[4*i:4*i+4]
        row = [f[0], combine([(1, f[1]), (1, f[2])]), f[3]]
        terms = [pair_of_transfers(g, l) for l, g in enumerate(row) if g is not None]
        x = combine([(1, pair[0]) for pair in terms])
        y = combine([(1, pair[1]) for pair in terms])
        out[i] = affine_x([(den, 0, x), (0, num, y)])
        out[i+2] = out[i+4] = affine_x([(0, num, x), (-num, 0, y)])
        out[i+6] = affine_x([(-num, 0, x)])
    return out


def bernstein(g, D):
    # Multiplied by D! and the input scale.
    d = len(g[0])-1
    multipliers = [factorial(D-k)//factorial(d-k) for k in range(d+1)]
    for A in g:
        rows = []
        for i, row in enumerate(A):
            v = [a*multipliers[i+j] for j, a in enumerate(row)]
            rows.append([sum(x*b for x, b in zip(v, choose(J))) for J in range(D-i+1)])
        for k in range(D+1):
            for j in range(D-k+1):
                yield sum(b*r[j] for b, r in zip(choose(k), rows))


def bounds(old, new, scale):
    D = len(new[0][0])-1
    low, high = (1, 0), (0, 1)
    # An unmarked transfer is constant on the cube.
    marked=any(x is not None for x in old[1:]+new[1:])
    corners=product((-1,1),repeat=3) if marked else [(1,1,1)]
    for a,b,c in corners:
        if a > b:  # symmetry in the two marks of the oldest table
            continue
        signs = (1, c, b, b*c, a, a*c, a*b, a*b*c)
        u = combine(list(zip(signs, new)))
        v = combine(list(zip(signs, old)))
        for x, y in zip(bernstein(u, D), bernstein(v, D), strict=True):
            assert x > 0 and y > 0
            if x*low[1] < y*low[0]:
                low = (x, y)
            if x*high[1] > y*high[0]:
                high = (x, y)
    return Q(low[0], scale*low[1]), Q(high[0], scale*high[1])


def uniform_bounds(theta, steps):
    h = [([[1]], [[1]])]+[None]*7
    for j in range(1, steps+1):
        prev, h = h, step(h, theta)
        if theta == 0 and j <= 2:
            d = 8*j
            total = sum(v*comb(d+2, i+k+2) for A in h[0] for i, row in enumerate(A)
                        for k, v in enumerate(row))
            assert Q(total, factorial(d+2)*720**j) == (Q(1,2), Q(18409,60480))[j-1]
    # Integrate the degree-96 open-chain test over uniform initial
    # variables. Three independent mean-zero marks leave only prev[0].
    assert steps == 13
    d=8*(steps-1)
    total=sum(v*comb(d+2,i+k+2) for A in prev[0] for i,row in enumerate(A)
              for k,v in enumerate(row))
    scale=720*theta.denominator
    open12=Q(total,factorial(d+2)*scale**(steps-1))
    assert 0<open12<1
    return *bounds(prev,h,scale), open12


def clique_moments(order):
    # Add a triangular vertex (difference of two independent U[-1,1]).
    # Track powers of the sum and of the sum of pair products.
    @cache
    def moment(n, a, b):
        if n == 0:
            return Q(int(a == b == 0))
        return sum(Q(comb(a, j)*comb(b, k)*2**(j+k+1), (j+k+1)*(j+k+2))
                   * moment(n-1, a-j+k, b-k)
                   for j in range(a+1) for k in range(b+1) if (j+k)%2 == 0)
    return [moment(4, 0, i) for i in range(order+1)]


def uniform_cost(theta, order=20):
    assert 0 < 24*theta < 1 and order % 2 == 0
    t = clique_moments(order)
    assert t[1] == 0 and t[2] == Q(8, 3) and t[3] == Q(64, 9)
    return (sum(t[i]*theta**i/i for i in range(1, order+1))
            + t[order]*theta**order * (24*theta)/((order+1)*(1-24*theta)))


def short_tilt_bound(theta, pref, r, a, r0, r1):
    # Remove the two terminal densities. Bound m**(N-2) as a whole.
    assert theta == Q(1, 28) and r == Q(21, 50)
    assert all(type(x) is Q for x in (theta, pref, r, a, r0, r1))
    assert pref > 0 and 0 < r0 <= r*a and r1 > 0
    log_m = r*a-r0
    shorter = pref/(1+2*theta)**2
    rate = (r0+r*r1)/(1+r)
    assert rate > Q('0.0003545708929')
    # Raising the desired prefactor inequality to power 71 is exact.
    lower_exp = sum((100*log_m)**j/factorial(j) for j in range(9))
    assert shorter**21 < Q('1.32625')**71 * lower_exp
    return shorter, log_m, rate


def uniform_rare(theta, ell, u, p12, q12):
    # P_N >= p12 ell^(N-12). Q_N <= (1+2theta)^2 q12 u^(N-14).
    pref=(1+2*theta)**2*(q12/p12)*ell**12/u**14
    assert 0 < pref < 3
    # Fractional negative moment of one likelihood factor.
    moments=clique_moments(20)
    s=Q(21,50)
    a=Q("0.003505")
    coeff=total=Q(1)
    for j in range(1,21):
        coeff*=theta*(s+j-1)/j
        total+=coeff*moments[j]
    total+=coeff*moments[20]*24*theta/(1-24*theta)
    r0=s*a-log_range(total)[1]
    r1=log_range(ell/u)[0]-a
    assert min(r0,r1)>Q("0.000354")
    short_tilt_bound(theta, pref, s, a, r0, r1)
    return dict(ratio_prefactor_upper=decimal_pair(pref,pref,10)[1],
                rarity_exponent_lower=decimal_pair(r0,r0,12)[0],
                lost_mass_exponent_lower=decimal_pair(r1,r1,12)[0])


def reported_uniform_interval(lo, hi):
    # Outward rounding can add nearly two last-place units to a width.
    assert type(lo) is type(hi) is Q and 0 < lo <= hi < 1
    endpoints = decimal_pair(lo, hi, 12)
    assert Q(endpoints[1])-Q(endpoints[0]) <= Q(1, 10**6)
    return endpoints


def three_sites():
    theta=Q(1,28)
    cost=uniform_cost(theta)
    low_q,upper_q,q12=uniform_bounds(theta,13)
    orig_lo,orig_hi,p12=uniform_bounds(Q(0),13)
    bound=log_range(2*upper_q)[1]+cost
    gap=log_range(2*orig_lo)[0]-bound
    assert orig_hi-orig_lo<Q(1,10**6)
    assert bound<Q("0.217015") and gap>Q("0.002020")
    assert cost<Q("0.0018391845") and upper_q<Q("0.6200382549")
    rare=uniform_rare(theta, orig_lo, upper_q, p12, q12)
    return dict(**rare,lambda_uniform_K2=reported_uniform_interval(orig_lo,orig_hi),
                tilted=decimal_pair(low_q,upper_q,12),
                cost_upper=decimal_pair(cost,cost,12)[1],
                mu_upper=decimal_pair(bound,bound,12)[1],
                gap_lower=decimal_pair(gap,gap,12)[0])


def two_end_bound(s, alpha_lower, trace):
    # The crossing of z**s with (1+2**s)/2 lies above a.
    assert type(s) is type(alpha_lower) is Q and s == Q('0.495272')
    a = Q(291, 200)
    assert Q(99, 200) < s < Q(62, 125)
    assert Q(1409, 1000)**200 < 2**99
    assert a**62 < Q(2409, 2000)**125
    # Secant majorant of s*z**(s-1) on [a,2].
    left, right = Q(411, 1000), Q(351, 1000)
    assert s < Q(1, 2) and s*s < a*left**2 and s*s < 2*right**2
    excess = (3*left+right)*(2-a)**3/12
    scale = int(trace['scale'])
    h_min = Q(int(trace['minimum']), scale)
    h_max = Q(int(trace['maximum']), scale)
    upper = Q(trace['upper_multiplier'])
    assert 0 < h_min <= h_max <= 1 and upper >= 1
    rate = s*alpha_lower - log_range(upper)[1]
    target = Q('0.004652105773')
    assert rate > target
    # N >= 6. Outside the compact interval, h=8 and 1+2g <= 2.
    pref = (h_max*(1+2*excess)+16*Q(2,10**15))/(upper*h_min*(1-Q(4,25)**6))
    assert pref < Q('1.55')
    # N=3,4,5 use overlap <= 1 and exp(-x) >= 1-x.
    assert Q('1.55')*(1-5*target) > 1
    return excess, pref, rate


def crossover(alpha,states,routes,rewards,maps,elev):
    # Upper and lower growth of the number of peaks, at three fixed
    # rational arguments. Concavity bounds the continuum between them.
    comp=compress_kernels(maps)
    costs=moment_costs(states,routes,rewards)
    table=[]
    dual=[]
    p0=Q("0.495272")
    step=Q(1,4000)
    for p in (p0-step,p0,p0+step):
        l,u,err,b,trace=pressure_at(p,routes,costs,maps,elev,comp)
        x,y=p*alpha[0]-u,p*alpha[1]-l
        dual.append((x,y))
        table.append(dict(s=str(p),pressure=decimal_pair(l,u,14),
                          dual=decimal_pair(x,y,14),defect_units=err))
        if p==p0:
            prefactor=b
            central_upper_test=trace
    left,middle,right=dual
    assert middle[0]>max(left[1],right[1])
    lo=middle[0]
    hi=2*middle[1]-min(left[0],right[0])
    assert 0<p0-step<p0<p0+step<1
    assert Q("0.0046521057")<lo<=hi<Q("0.0046521090")
    assert 0<prefactor<7
    assert (1,1,1,1) in states
    two_end_bound(p0, alpha[0], central_upper_test)

    # Convexity bounds the mean logarithmic count in the size-biased law.
    delta=Q(11,10**6)
    slopes=[]
    for p in (1-delta,1+delta):
        _,u,err,_,_=pressure_at(p,routes,costs,maps,elev,comp,True)
        slopes.append((u-alpha[0])/(p-1))
        table.append(dict(s=str(p),pressure_upper=decimal_pair(u,u,14)[1],
                          defect_units=err))
    assert Q("0.150565")<slopes[0]<=slopes[1]<Q("0.150567")
    return dict(samples=table,central_upper_test=central_upper_test,
                overlap_rate=decimal_pair(lo,hi,12),
                slope_at_one=decimal_pair(*slopes,12),
                overlap_prefactor_upper=decimal_pair(prefactor,prefactor,9)[1])


def main():
    alpha,gauss=gaussian_results()
    primary=gauss.pop('interval')
    uniform=three_sites()
    states,routes,rewards=construct(M)
    maps,elev,mom=matrices()
    g=propose(maps,routes)
    mu,res,joint=transition_certificate(g,maps,elev,mom,routes,rewards)
    assert Q("0.1134587588")<mu[0]<=mu[1]<Q("0.1134587631")
    assert alpha[0]-mu[1]>Q("0.01890052")
    gauss.update(states=len(states),residual=decimal_pair(res,res,16),
                 joint_error=decimal_pair(joint,joint,16),mu=decimal_pair(*mu,12))
    gauss["log_mean_rate"]=decimal_pair(*alpha,15)
    gauss["gap"]=decimal_pair(alpha[0]-mu[1],alpha[1]-mu[0],12)
    gauss.update(crossover(alpha,states,routes,rewards,maps,elev))
    print(json.dumps({"Gaussian_K1":gauss,"Uniform_K2":uniform},sort_keys=True))
    print(json.dumps({"interval":primary}))


if __name__=='__main__':
    main()
