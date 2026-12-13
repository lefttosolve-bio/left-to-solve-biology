"""Exact fixed-point certificate of the Gaussian K=1 transfer operator."""
from fractions import Fraction as F
from math import isqrt, factorial
import json

# Integral kernel Phi((x+y)/sqrt(2)); underlying measure is standard normal.
# Integer scale for Taylor arithmetic, then for quadrature arithmetic.
D=10**100
S=10**25
E=F(1,10**24) # radius of a tabulated kernel/normal-density entry

def require(cond, label):
    if not cond:
        raise ArithmeticError(label)

def atan_interval(d):
    t=sum((F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(100)), F(0))
    return t,t+F(1,201*d**201)

def divsqrt_bounds(xlo,xhi):
    # Compute floor(D / sqrt(x)) via integer square root.
    lo=isqrt((D*D*xhi.denominator)//xhi.numerator)
    hi=isqrt((D*D*xlo.denominator)//xlo.numerator)+1
    return lo,hi

a,b=atan_interval(5); c,d=atan_interval(239)
pl,pu=16*a-4*d,16*b-4*c
rl,ru=divsqrt_bounds(pl,pu)
dl,du=divsqrt_bounds(2*pl,2*pu)
require(ru-rl<10**6 and du-dl<10**6,'normalizing constants')
K=324
# For every m<=64 and t=m^k/k!, each at-scale truncation in
# the recurrence amplifies by at most exp(m)<3^64, and K terms
# are computed/summed; bound the first omitted Taylor term exactly.
require(F(64**(K+1),factorial(K+1))*16 < F(1,10**75),'Taylor remainder')
require(F(3**64*(K+1)**2,D)<F(1,10**60),'arithmetic roundoff')

def taylor(a,b,erf=False):
    term=D
    out=D
    for k in range(1,K+1):
        term=term*a//(b*k)
        hit=term//(2*k+1) if erf else term
        out+=-hit if k%2 else hit
    return out

def kernel(n,d):
    # Positive half only, reflection is exact.
    x=taylor(n*n,4*d*d,True)
    return S//2+(S*n*x*rl)//(2*d*D*D)

def density(n,d):
    return (S*taylor(n*n,2*d*d)*dl)//(D*D)

def run(freq=99, upper=F(1,2500000)):
    n=16*freq
    require(n%6==0, "complete quadrature panels")
    mid=n//2
    step=F(1,freq)
    raw=[kernel(i,freq) for i in range(0,n+1)]
    Ktab=[S-y for y in reversed(raw[1:])]+raw
    pdf=[density(abs(i-mid),freq) for i in range(n+1)]
    require(all(0<p<S for p in Ktab),'kernel range')
    require(all(0<p<S for p in pdf),'density range')
    # Positive degree-seven closed Newton-Cotes rule, exact moments.
    pat=[41,216,27,272,27,216,41]
    for k in range(8):
        require(sum(F(w,840)*F(j-3)**k for j,w in enumerate(pat))==
            (F(0) if k%2 else F(3**k,k+1)), 'quadrature moments')
    wt=[0]*(n+1)
    for i in range(0,n,6):
        for j,w in enumerate(pat):
            wt[i+j]+=w
    # Physical quadrature weights: wt/(140*freq) times normal PDF.
    factor=140*freq
    q=[(w*p)//factor for w,p in zip(wt,pdf)]
    def mat(v):
        return [sum(vj*kj for vj,kj in zip(v,Ktab[i:i+n+1]))//S
                for i in range(n+1)]
    v=[S]*(n+1)
    for _ in range(12):
        coeff=[a*b//S for a,b in zip(v,q)]
        v=mat(coeff)
        mx=max(v)
        v=[x*S//mx for x in v]
    coeff=[a*b//S for a,b in zip(v,q)]
    total=sum(coeff)
    coeff=[a*S//total for a in coeff]
    require(sum(coeff)<=S and min(coeff)>=0,'positive test function weights')
    h=mat(coeff) # evaluates the exact positive test h to within 11/S+E
    th=mat([a*b//S for a,b in zip(h,q)])
    mu=F(th[mid],h[mid])
    pred=[abs(F(t,S)-mu*F(w,S)) for t,w in zip(th,h)]
    err=max(pred)
    # h and K have derivative of order j bounded by j! from the
    # Gaussian Fourier integral; same bound for normal density.
    # Hence K*h*pdf has derivative of order 8 bounded by 45*8!.
    # Positive exact quadrature applied to centered Taylor polynomial
    # gives <= 2*16*45*(3/freq)^8 error on all [-8,8].
    quad=2*16*45*(3*step)**8
    # Safe absolute allowance for all table/quantization/arithmetic errors.
    # Transformed full sum weights are at most 16 (all exact density < 1).
    roundoff=F(1,10**20)
    # Four-node cubic interpolation: Lebesgue <=5 and |prod|<=1.5*step^4.
    # Derivative of residual order 4 <= 24*(1+mu).
    dom=5*(err+quad+roundoff)+F(3,2)*(1+mu)*step**4
    require(F(h[mid],S)-roundoff>F(2,5),'lower norm test')
    # Positive increasing h on [0,8]. Gaussian mass of [0,8] > 0.49,
    # implies norm > 0.4*0.7 = 0.28.
    residual=dom*F(25,7)
    # Mills: tails <=2*phi(8)/8 and HS perturbation <= sqrt(2*tail).
    require(F(2,1)*(F(pdf[0],S)+E)/4 < F(6,10**8)**2,'tail operator bound')
    require(residual+F(6,10**8)<upper,'required spectral enclosure radius')
    # Full symmetric kernel has Hilbert-Schmidt norm squared <= 1/2.
    # So at most one eigenvalue (counting multiplicity) can exceed 1/2.
    # Same bound for restriction. This locates the positive top eigenvalue.
    require(mu-upper>F(1,2),'top eigenvalue separation')
    dn=10**8
    li=(mu-upper)*dn; ui=(mu+upper)*dn
    lo=F(li.numerator//li.denominator,dn)
    hi=F(-(-ui.numerator//ui.denominator),dn)
    require(hi-lo<=F(1,10**6),'claim width')
    print(json.dumps({'interval':[str(lo),str(hi)]}))

if __name__=='__main__':
    run()
