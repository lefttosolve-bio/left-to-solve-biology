"""NK adjacent K=1 Gaussian transfer. Directed integer bounds only."""
import json
from math import isqrt
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.set_int_max_str_digits(100000)

def constants(bits):
    Q = 1 << bits
    def atan(k):
        a,b = 0,1
        v = Q//k
        while v:
            a += v//b
            v //= k*k
            b += 2
            a -= v//b
            v //= k*k
            b += 2
        return a
    pi = 16*atan(5)-4*atan(239)
    r = 2*Q-isqrt(3*Q*Q)
    rho = r*r >> bits
    a = isqrt(Q*(Q-rho))//2
    b = 2*r*a//pi
    return rho,a,b


def shoot(bits,num,den,c,derivative):
    # Evaluate at reciprocal of num/den. The derivative is for search only.
    Q = 1 << bits
    rho,a,b = c
    assert den < 2*num < 2*den
    u,v = a*den//num,b*den//num
    x,y = 0,Q
    dx,dy = 0,0
    j = 0
    while u or v:
        if derivative:
            dx += u*(y+dy) >> bits
        x += u*y >> bits
        if derivative:
            dy -= v*(x+dx) >> bits
        y -= v*x >> bits
        u = ((u*rho >> bits)*(j+1))//(j+2)
        v = ((v*rho >> bits)*(j+2))//(j+3)
        j += 2
    assert j <= 2*bits
    return y-x,dy-dx


def principal(digits):
    # Untrusted Newton proposals, doubling precision.
    bits = 64
    p = 570759188475
    d = 10**12
    goal = (3322*digits)//1000+120
    while True:
        Q = 1 << bits
        c = constants(bits)
        f,df = shoot(bits,p,d,c,True)
        p,d = Q*p*(df+f)//(d*df),Q
        if bits == goal:
            break
        bits = min(goal,2*bits-24)
    dec = 10**digits
    k = p*dec//d
    for j in (0,1):
        f,_ = shoot(bits,k+j,dec,c,False)
        assert (2*j-1)*f > 10**6*bits**2
    return k



B=320
U=1<<B
W=150
R=2*U-isqrt(3*U*U)

def ratio_windows(ids):
    # First two adjacent weight ratios, then increments of two in the index.
    p = sum((1 if j%2==0 else -1)*(16*U//((2*j+1)*5**(2*j+1))
              -4*U//((2*j+1)*239**(2*j+1))) for j in range(90))
    a,b=2*R*U//p,p*R//(4*U)
    want=set()
    for n in ids:
        want.update(range(max(n-W,0),n+W))
    out={}
    for i in range(max(want)+1):
        if i in want:
            out[i]=a
        a,b=b,a+a//((i+1)*(i+3))
    return out


def weights(n, ratios):
    # Coefficients to the left are inverted before the product is formed.
    l,r=[],[U]
    x=y=U
    for j in range(W):
        if j<n:
            x=x*ratios[n-1-j]>>B
            l.append(x)
        y=y*ratios[n+j]>>B
        r.append(y)
    return l[::-1],r


def det(w,p,d,seed):
    # p/d is the proposed absolute eigenvalue divided by w_n.
    l,r=w
    assert 4*p>=3*d and 4*p<=5*d
    x,y=U,seed
    step=1 if len(l)%2 else -1
    for a in l:
        b=step*(a*p//d)
        x,y=x+(b*y>>B), b*x>>B
        step=-step
    assert step==-1
    for a in r:
        b=step*(a*d//p)
        x,y=y+(b*x>>B),x
        step=-step
    return x+y


def verify_mode(n,ratios):
    w=weights(n,ratios)
    s=10**55
    # Secant search only. Both final signs are checked at the two seeds.
    a,b=9*s//10,s
    u,v=det(w,a,s,0),det(w,b,s,0)
    for _ in range(16):
        if u==v or abs(b-a)<2:
            break
        a,b=b,b-v*(b-a)//(v-u)
        u,v=v,det(w,b,s,0)
    den=10**45
    num=b//10**10
    for seed in ((-U//2,U//2) if n>W else (0,)):
        assert det(w,num,den,seed) < -(10**25)
        assert det(w,num+1,den,seed) > 10**25
    return num


def correction():
    # Bound half the odd-index Lambert series. All fractions are exact.
    from fractions import Fraction as F
    a,b=F(R-1,U),F(R,U)
    def partial(x):
        return sum(j*x**j/(1+x**j) for j in range(1,111,2))/2
    tail=b**111*(111-110*b)/(1-b)**2
    q=10**45
    j=int(q*partial(a))
    assert q*(partial(b)+tail)<j+1
    return j


def modes():
    # n is zero-based, including n=0 for the leading eigenvalue.
    ids=list(range(1024))+[2047,4095,9999,99999,999999,1000000]
    ratios=ratio_windows(ids)
    nums=[verify_mode(n,ratios) for n in ids]
    unit=10**45
    assert min(nums)>unit
    c=correction()
    print(json.dumps({"scaled_mode_denominator":unit,"indices":ids,
          "lower_numerators":nums,"asymptotic_constant_lower_numerator":c}))
    # Independent finite test of the curvature term at the final index.
    assert abs((nums[-1]-unit)*ids[-1]**2-c)+1+ids[-1]**2 < unit//10**6


def main():
    modes()
    digits=10000
    k=principal(digits)
    print(json.dumps({"full":["."+str(k),"."+str(k+1)]}))
    a,b=divmod(k,10**(digits-399))
    assert 0 < b < 10**(digits-399)-1 and len(str(a))==399
    print(json.dumps({"interval":["."+str(a),"."+str(a+1)]}))


if __name__=="__main__":
    main()
