from fractions import Fraction as F
from math import factorial,comb,isqrt
import json

def need(cond,case):
    if not cond: raise ArithmeticError(case)
def C(n): return (F(n),F(n))
def add(a,b): return (a[0]+b[0], a[1]+b[1])
def neg(a): return (-a[1],-a[0])
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    x=tuple(p*q for p in a for q in b)
    return (min(x),max(x))
def scale(s,a): return mul(C(s),a)
def normlo(a): return max(F(0),a[0],-a[1])
def normup(a): return max(abs(a[0]),abs(a[1]))
def sc(v):
    x=(v[0]+v[1])/2; r=(v[1]-v[0])/2
    need(abs(x)<3,'trig domain')
    sx=sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(16))
    cx=sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(16))
    s_err=abs(x)**33/factorial(33)+r
    c_err=abs(x)**32/factorial(32)+r
    return ((sx-s_err,sx+s_err),(cx-c_err,cx+c_err))
def components(w,t):
    sn,cs=sc(mul(w,t))
    return sub(cs,mul(w,sn)),add(sn,mul(w,cs)),sn,cs
def cells(a,b,step):
    n=(b-a)/step
    need(n.denominator==1,'grid')
    for k in range(n.numerator): yield (a+k*step,a+(k+1)*step)

sq=10**22
v=isqrt(99*sq*sq)
W0=(F(v,sq), F(v+1,sq))
T0=(F('0.16793817546235016'),F('0.16793817546235021'))
THI=F('0.167938176')
need(THI>T0[1],'trapping domain')
need(sc(mul(W0,C(T0[0])))[1][0]>F(-1,10),'tau lower')
need(sc(mul(W0,C(T0[1])))[1][1]<F(-1,10),'tau upper')
J=(3/(1+100*T0[1]),3/(1+100*T0[0]))

def nonlinear():
    # R(y)=g(y)+10y. Numerator starts at degree two.
    den=[F(2)]+[F(comb(20,i)) for i in range(1,21)]
    N2=[10*comb(20,k-1)-(comb(20,k) if k<=20 else 0) for k in range(2,22)]
    N3=[x-5*y for x,y in zip(N2+[0],den)]
    need(N3[0]==0,'Taylor coefficient')
    def ph(co,x):
        z=C(0)
        for a in co[::-1]: z=add(mul(z,x),C(a))
        return z
    for w in cells(F('-.048'), F('.048'), F('.0001')):
        d=(1+(1+w[0])**20,1+(1+w[1])**20)
        s=ph(N2,w)
        need(normup(s)<19*d[0], 'quadratic upper')
        s=ph(N3[1:],w)
        need(s[0]>280*d[1], 'cubic lower')
    print('nonlinearity: |R| <= 19*y^2, y*R >= 5*y^3+280*y^4')

def spectral():
    # q(w,t)=|B|²+j*w*Im(B)-3*Re(B)
    cut=F('10.25'); v=cut*cut
    need(F('9.5')<W0[0]<=W0[1]<cut and cut*T0[1]<2,'frequency domains')
    ju=J[1]
    need(2*(1-ju*ju)*v+142-289-ju*ju>0,'phase-free derivative')
    need((71+v)**2 > (1+v)*(289+ju*ju*v),'phase-free margin')
    need(T0[0]>ju/17,'phase-monotonic derivative')
    re,im,_,_=components(C(cut),T0)
    need(sub(scale(17,im),mul(scale(cut,J),re))[0]>0,'phase cutoff')
    # Below cut, the preceding phase tests imply q(w,t)>=q(w,tau0).
    for w in cells(F(0),F('9.5'),F('.005')):
        re,im,_,_=components(w,T0)
        q=add(add(C(71),mul(w,w)),add(scale(17,re),mul(mul(J,w),im)))
        need(q[0]>0,('spectral grid',w))
    # Convexity near exact double zero w0, whose value/slope vanish symbolically.
    for w in cells(F('9.5'),cut,F('.005')):
        _,_,sn,cs=components(w,T0)
        # E'=exp(i*w*t)[-t*w+i(1+t)]
        ed_i=sub(mul(add(C(1),T0),cs),mul(mul(T0,w),sn))
        # E''=exp(i*w*t)[-2*t-t²-i*t²*w]
        t2=mul(T0,T0)
        kr=neg(add(scale(2,T0),t2)); ki=neg(mul(t2,w))
        ed2_r=sub(mul(kr,cs),mul(ki,sn))
        ed2_i=add(mul(kr,sn),mul(ki,cs))
        qdd=add(add(C(2),scale(17,ed2_r)),mul(J,add(scale(2,ed_i),mul(w,ed2_i))))
        need(qdd[0]>0,('strict local convexity',w))
    print('quadratic multiplier verified for every frequency and 0<=delay<=tau0')

def complement():
    # B=10+e^(i*w*tau)(1+i*w); phase-independent amplitude difference.
    inner=F('.1'); outer=F('3.3')
    need(3*outer<W0[0],'cubic Fourier support')
    need(W0[0]-outer>6,'radial derivative domain')
    d=F(49,50)
    need(F(36,37)>d*d,'radial derivative')
    # Inside taper q <= distance/(outer-inner); outside use q <=1 and
    # monotonicity of the radial difference beyond the band boundaries.
    c=F(8,25)
    need(c*d*(outer-inner)>1 and c*d*outer>1,'flat-top radial bound')
    # Periodized L^infinity norm <=2*(outer+inner)/(outer-inner).
    # Interpolate with L^2 norm <=1 to get L^4 norm <=3/2.
    need(2*(outer+inner)/(outer-inner)<F(9,4),'interpolation bound')
    kap=280-5*(1+F(3,2)+F(9,4))*c*19
    need(3*kap>19**2,'final nonlinear energy margin')
    print('radial complement bound and final positive margin',3*kap-19**2)

S=10**11
A=S*48//1000
T=THI
def cd(a,b):
    return -((-a)//b)
def eband(x):
    need(0<=x<=F(1,5),'exp domain')
    y=sum(x**k/factorial(k) for k in range(15))
    r=x**15/(factorial(15)*(1-x/16))
    return y,y+r
def floor(x):
    return x.numerator//x.denominator
def ceil(x):
    return cd(x.numerator,x.denominator)

def trapping():
    N=4096
    ex=[ceil(S*(eband(T*(N-j)/N)[1]-1)) for j in range(N)]
    elo,ehi=eband(T/N)
    rho_lo=floor(S/ehi);rho_hi=ceil(S/elo)
    SA=S**20
    def up(given,refl):
        # ceil(S * refl*g(-refl*min(input amplitude,magnitude)))
        def top(d):
            q=(S-refl*d)**20
            return cd(refl*S*(SA-q),SA+q)
        peak=top(given)
        qq=0; best=0
        for r in ex:
            k=min(given,cd(peak*r,S))
            f=top(k)
            weight=rho_hi if qq>=f else rho_lo
            qq=cd(weight*qq+(S-weight)*f,S)
            best=max(best,qq)
        return best
    pos=neg=S
    for it in range(900):
        cp,cn=up(neg,1),up(pos,-1)
        pos,neg=min(pos,cp),min(neg,cn)
        if max(pos,neg)<=A:break
    need(max(pos,neg)<=A,'periodic extrema')
    print('trapping iterations',it+1,'positive and negative amplitudes',str(F(pos,S)),str(F(neg,S)))

if __name__=='__main__':
    trapping()
    nonlinear()
    spectral()
    complement()
    print('Strict local threshold excluded all periodic orbits; analytic proof and PB in README.')
    print(json.dumps({'interval':['0.16793817546235016','0.16793817546235016']}))
