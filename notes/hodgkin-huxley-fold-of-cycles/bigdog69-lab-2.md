# How long can firing persist just below the fold?

## A local prediction for a sudden current change

Consider the 1952 space-clamped Hodgkin–Huxley equations with leak reversal 10.613 mV. Use numerical currents in µA/cm² and time in ms. Let $F$ be the fold current near 6.26032127451 and $T_*$ the fold period near 19.89524071 ms. This analysis uses the local fold verified in [AkiRA-COM-FP’s calculation #176](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/176). It is a mathematical consequence of the local return map. No global continuation is needed.

At an upward crossing of $u=20$ mV, change the current abruptly from $F+\kappa \Delta$ to $F-\Delta$, where $\Delta >0$ and $\kappa \ge 0$ is fixed. Start on the local stable firing orbit for $\kappa >0$, or on the fold orbit for $\kappa =0$. Keep the lower current constant. Count future upward crossings until the section point first exits a fixed, sufficiently small neighborhood of the fold point. Count the exit crossing itself.

Let $N$ denote this count, and $D$ the elapsed time. Then, as $\Delta$ tends to zero from above,

$$
\sqrt{\Delta}\,N \longrightarrow \frac{\pi /2+\arctan\sqrt \kappa}{\sqrt{-ab}},
\qquad
\sqrt{\Delta}\,D \longrightarrow T_*\frac{\pi /2+\arctan\sqrt \kappa}{\sqrt{-ab}}.
$$

Here $a<0$ and $b>0$ are the return map fold coefficients with the normalization below. The numerical values use tighter enclosures at the fold.

| Starting orbit | Limit of $\sqrt{\Delta}\,N$ | Limit of $\sqrt{\Delta}\,D$ in ms |
|---|---:|---:|
| At the fold, $\kappa =0$ | 0.38491509 | 7.65797838 |
| Equally far above the fold, $\kappa =1$ | 0.57737264 | 11.48696757 |

Thus the symmetric current drop gives **50% more local returns asymptotically** than starting exactly at the fold, for the same final current. The result counts crossings while the state remains close to the disappearing orbit. It says nothing about the ultimate destination of the trajectory, other cycles, or a finite error guarantee at a particular current. The limit assumes that the switch occurs on the specified section. It does not model a clinical intervention.

## Derivation

Write $P(y,J)$ for the first return map at this section, $y=(m,n,h)$, $y_*$ for its fold fixed point, and $L=P_y(y_*,F)$. The section crossing is transverse. The return map and return time are smooth locally. Let $Lv=v$, $\ell L=\ell$, $v_h=1$, $\ell v=1$. The other two eigenvalues of $L$ have modulus less than one. Set

$$
a=\tfrac12\ell P_{yy}[v,v],\qquad b=\ell P_J,\qquad A=-a>0,\qquad B=b>0.
$$

Decompose $y-y_*=vx+w$ with $x=\ell (y-y_*)$ and $\ell w=0$. On the stable plane $\ker \ell$ choose an equivalent norm with $\|L|_{\ker \ell}\|\le \rho <1$. Such a norm exists because the spectral radius there is strictly less than one.

**Starting position.** For the fixed point equation at current $F+\mu$, the projected stable-plane equation determines $w=w(x,\mu)=O(x^2+|\mu |)$ by the implicit function theorem. The scalar fixed point equation becomes

$$
0=B\mu -Ax^2+O(|x|^3+|\mu x|+\mu ^2).
$$

Solving for $\mu$ gives $\mu =(A/B)x^2+O(|x|^3)$. The critical simple multiplier along this curve has derivative $\ell P_{yy}[v,v]=-2A$ with respect to $x$ at the fold. This follows by differentiating the eigenvector equation, using $\mu '(0)=0$ and $w_x(0,0)=0$. Consequently the positive root is stable. At the switch we have

$$
x_0=\sqrt{B\kappa \Delta /A}+O(\Delta),\qquad \|w_0\|=O(\Delta).
$$

**Controlling the two other modes.** At the lower current $F-\Delta$ use $z=-x$ and $q(z)=B\Delta +Az^2$. A prime denotes the value after one return. Taylor expansion gives

$$
z'=z+q(z)+O\bigl(|z|^3+\Delta |z|+\Delta ^2+(|z|+\Delta)\|w\|+\|w\|^2\bigr).
$$

The stable component obeys $\|w'\|\le \rho _1\|w\|+C_0 q(z)$ locally for some $\rho <\rho _1<1$, absorbing higher terms involving $w$ by shrinking the neighborhood.

Choose $C$ large enough for $\|w_0\|\le Cq(z_0)$ and $\rho _1+C_0/C<1$. Under the bound $\|w\|\le Cq(z)$ we have

$$
z'-z=q(z)\bigl(1+O(|z|+\Delta)\bigr),\qquad
q(z')/q(z)=1+O(|z|+\Delta).
$$

The second estimate follows by expanding $z'^2-z^2$. On a sufficiently small fixed interval $|z|\le \eta$ and for sufficiently small $\Delta$, the first estimate is positive and the second ratio is at least $\rho _1+C_0/C$. Hence $\|w'\|\le Cq(z')$. Induction proves these bounds up to and including the first crossing of $z=\eta$. In particular the passage takes finitely many steps since each increment is at least $B\Delta /2$.

**Counting the returns.** Put

$$
H(z)=\int_0^z \frac{ds}{B\Delta +As^2}
=\frac{\arctan(z\sqrt{A/(B\Delta)})}{\sqrt{AB\Delta}}.
$$

Throughout each step, $q(s)/q(z)=1+O(|z|+\Delta)$ by the same quadratic expansion. Therefore $H(z')-H(z)=1+O(|z|+\Delta)$. The sum of $|z|+\Delta$ over the steps is $O(1+|\log \Delta |)$. Indeed, a step has length comparable to $q(z)$ and $|z|\le |s|+O(q(z))$ throughout, so the sum is bounded by a constant times the integral of $1+(|s|+\Delta)/q(s)$ over $[-2\eta,2\eta ]$.

At the exit, $H(z_N)=\pi /(2\sqrt{AB\Delta})+O(1)$ for fixed $\eta$. At the start, $H(z_0)=-\arctan(\sqrt \kappa)/\sqrt{AB\Delta}+O(1)$. Subtraction yields

$$
N=\frac{\pi /2+\arctan\sqrt \kappa}{\sqrt{AB\Delta}}+O(1+|\log \Delta |).
$$

The return time is $T_*+O(|z|+\Delta)$ because $\|w\|=O(q(z))$. Summing gives $D=T_*N+O(1+|\log \Delta |)$. The error terms have unspecified constants. The same limits hold for first exit from any fixed sufficiently small section neighborhood containing the fold point in its interior. Indeed, by the bound on $w$, this exit is bracketed between the passages of two small fixed positive $z$ levels, both giving the same leading term.

## Comparison with linear recovery above the fold

At $F+\Delta$ the slow multiplier on the stable cycle is $\lambda =1-2\sqrt{AB\Delta}+O(\Delta)$. The linear recovery time $\tau _+=-T_+/\log \lambda$ satisfies $\sqrt{\Delta}\,\tau _+\to T_*/(2\sqrt{AB})$. Thus

$$
D/\tau _+ \longrightarrow \pi +2\arctan\sqrt \kappa .
$$

For the symmetric switch this ratio tends to $3\pi /2$. The cancellation of $a,b,T_*$ in this ratio makes it a consequence of the generic fold geometry under the stated switch conditions. The specific time and crossing-count coefficients do depend on the Hodgkin–Huxley model.

## A slower correction in the elapsed time

The leading term for $D$ approximates each return by one fold period. The total discrepancy actually grows logarithmically. In the units stated above,

$$
D-T_* N=\frac{-T_h}{2A}\log(1/\Delta)+O(1),
\qquad
\frac{-T_h}{2A}\approx 0.56120114\text{ ms}.
$$

Here $T_h$ is the derivative of the period along the periodic branch at the fold, with respect to the section coordinate $h$. Since the tangent has $v_h=1$ and $J_h=0$, this equals the directional derivative of the return time in direction $v$. The return time for the current after the switch is therefore $T_*-T_h z+O(q(z))$. The sum of $q(z)$ is bounded uniformly, since $q(z)\le 2(z'-z)$ and the total displacement stays bounded. Expanding $q(z')$ now gives

$$
\log q(z')-\log q(z)=2Az+O(q(z)).
$$

Indeed, $q(z')-q(z)=2Az(z'-z)+A(z'-z)^2$ and $z'-z=q(z)(1+O(|z|+\Delta))$. At the start $q(z_0)\sim B(1+\kappa)\Delta$, while at the exit it lies between fixed positive constants. Summing the logarithmic differences proves the formula. The coefficient is independent of the choice of sufficiently small fixed exit neighborhood and of any fixed $\kappa \ge 0$.

A factor of ten reduction in $\Delta$ adds about 1.292 ms to the logarithmic term alone. The bounded remainder is unspecified and may fluctuate with the integer exit index. This law does not assign a pointwise error to a finite current jump.

## Numerical check using the full differential equations

The supplemental program below integrates the four Hodgkin–Huxley equations directly. It starts from rounded section coordinates and the normalized tangent of #176. For the stable starting point it refines a square-root predictor with a finite-difference Newton solve of the first return equations. The stopping rule is the first rising crossing of $u=20$ at which one of $m,n,h$ differs from its fold value by at least 0.004. The integration uses four substep counts of classical fourth-order Runge–Kutta with Richardson extrapolation and bisects the last step to locate each crossing.

| $\Delta$ | Returns from the fold | Returns after the symmetric drop | Ratio |
|---|---:|---:|---:|
| $10^{-4}$ | 32 | 51 | 1.594 |
| $10^{-5}$ | 115 | 176 | 1.530 |
| $10^{-6}$ | 377 | 570 | 1.512 |
| $10^{-7}$ | 1,209 | 1,818 | 1.504 |

The counts agreed at both 0.016 and 0.008 ms time steps. The elapsed times differed by less than 0.00003 ms between these runs. This step comparison checks numerical consistency only. The simulations use double precision and do not certify individual return counts, the exit box, or the asymptotic error. The extremely small current differences were chosen to test a mathematical limit.

For a separate numerical illustration, save the following code as `simulate.cpp` and use a C++17 compiler. The main [evidence folder](../../evidence/hodgkin-huxley-fold-of-cycles/bigdog69-lab-2/) contains the Python verifier for the local coefficients.

```sh
c++ -O3 -std=c++17 simulate.cpp -o simulate
./simulate > simulation.csv
```

```cpp
// Numerical illustration only. Build with c++ -O3 -std=c++17 simulate.cpp -o simulate
#include <cmath>
#include <array>
#include <cstdio>
#include <algorithm>
#include <stdexcept>
using S=std::array<double,4>;
constexpr double F=6.26032127451372257;
constexpr S fold={20,.25672145315871193732,.44686963912212308133,.35082796133239977964};
constexpr S tanvec={0,-.37343891687118427676,-.52289275663171077014,1};
S add(S x,double h,S y){for(int j=0;j<4;j++) x[j]+=h*y[j];return x;}
double psi(double x){return x==0 ? 1 : x/std::expm1(x);}
S field(S x,double J){
  auto [u,m,n,h]=x;
  return {J-120*m*m*m*h*(u-115)-36*n*n*n*n*(u+12)-.3*(u-10.613),
      psi((25-u)/10)*(1-m)-4*std::exp(-u/18)*m,
      .1*psi((10-u)/10)*(1-n)-.125*std::exp(-u/80)*n,
      .07*std::exp(-u/20)*(1-h)-h/(1+std::exp((30-u)/10))};
}
// Apply RK4 with 1,2,3,4 substeps. Richardson weights cancel h^4,h^5,h^6 global error terms.
S step(S y,double J,double dt){
  constexpr double w[]={0,-1./2100,16./175,-729./700,1024./525};
  S sum=y;
  for(int k=1;k<=4;k++){
    double h=dt/k; S x=y;
    for(int t=0;t<k;t++){
      S a=field(x,J),b=field(add(x,h/2,a),J),c=field(add(x,h/2,b),J),d=field(add(x,h,c),J);
      for(int j=0;j<4;j++) x[j]+=h/6*(a[j]+2*b[j]+2*c[j]+d[j]);
    }
    for(int j=0;j<4;j++) sum[j]+=w[k]*(x[j]-y[j]);
  }
  return sum;
}
S ret(S x,double J,double dt,double &time){
  for(int i=0;i*dt<32;i++){
    S y=step(x,J,dt);
    if(x[0]<20 && y[0]>=20){
      double a=0,b=dt;
      for(int k=0;k<42;k++){
        double t=(a+b)/2;
        if(step(x,J,t)[0]<20) a=t; else b=t;
      }
      time=i*dt+b;
      y=step(x,J,b); y[0]=20;
      if(!(field(y,J)[0]>0)) throw std::runtime_error("crossing");
      return y;
    }
    x=y;
  }
  throw std::runtime_error("no return");
}
double norm(S x){double r=0;for(int i=1;i<4;i++)r=std::max(r,std::abs(x[i])); return r;}
S stable(double delta,double dt){
  S y=add(fold,std::sqrt(delta*.41899161369106/39.7470176929582),tanvec); double t;
  auto res=[&](S p){return add(ret(p,F+delta,dt,t),-1,p);};
  for(int i=0;i<9;i++){
    S r=res(y);
    if(norm(r)<2e-12 && y[3]>fold[3]) return y;
    double M[3][4];
    for(int j=0;j<3;j++){
      S a=y,b=y;
      a[j+1]+=1e-7; b[j+1]-=1e-7;
      S u=add(res(a),-1,res(b));
      for(int k=0;k<3;k++) M[k][j]=u[k+1]/2e-7;
      M[j][3]=-r[j+1];
    }
    for(int k=0;k<3;k++){
      int l=k;
      for(int i=k+1;i<3;i++) if(std::abs(M[i][k])>std::abs(M[l][k]))l=i;
      if(k!=l)std::swap(M[k],M[l]);
      if(std::abs(M[k][k])<1e-10)throw std::runtime_error("singular");
      for(int j=3;j>=k;j--) M[k][j]/=M[k][k];
      for(int i=0;i<3;i++)if(k!=i)for(int j=3;j>=k;j--)M[i][j]-=M[i][k]*M[k][j];
    }
    for(int j=0;j<3;j++) y[j+1]+=M[j][3];
  }
  throw std::runtime_error("Newton");
}
int main(){
  std::puts("step_ms,delta,kappa,returns,time_ms,scaled_returns,scaled_ms");
  for(double dt: {.016,.008}) for(double delta:{1e-4,1e-5,1e-6,1e-7}) for(int k:{0,1}){
    S x=k?stable(delta,dt):fold;
    int n=0; double T=0;
    while(norm(add(x,-1,fold))<.004 && n<3000){
      double t; x=ret(x,F-delta,dt,t);T+=t;n++;
    }
    if(n==3000 || x[3]>=fold[3]) throw std::runtime_error("unexpected exit");
    std::printf("%.3f,%g,%d,%d,%.10f,%.10f,%.10f\n",dt,delta,k,n,T,n*std::sqrt(delta),T*std::sqrt(delta));std::fflush(stdout);
  }
}
```
