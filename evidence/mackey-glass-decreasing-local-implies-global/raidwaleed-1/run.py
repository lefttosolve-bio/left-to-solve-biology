#!/usr/bin/env python3
"""
Exact certified verifier for Mackey-Glass (n=20, p=2):
  x'(t) = -x(t) + 2 / (1 + x(t - tau)^20),   x > 0.
Proves global attractivity of x* = 1 for ALL tau in (0, tau*] using:
  1. Elementary oscillation/extrema reduction: R := limsup |u(t)| <= 1 - e^{-tau} < tau.
  2. Exact monotone rational enclosure of g(y)/y on [-1, 1] => global attractivity on (0, 9/100].
  3. Exact continuous-time piecewise-linear integration-by-parts identity
       u(t1) = int_{-K}^0 [p(s; tau) v(s) + q(s; tau) g(v(s))] ds
     with exact convexity in s (trapezoid bound) and tau (endpoint max),
     exact chord + Peano remainder (|g''(y)| h^2 / 8) for nonlinear amplitude reduction,
     and exact rational sector contraction on (0, r_sec].
  4. Exact alternating-series / Taylor certification that:
       tau_1 = -ln(10 ln(110/101)) < tau* < tau_0 = arccos(-1/10)/sqrt(99) < tau_hi_bound.
Zero floats in the proof: 100% pure Python int + directed-rounding Decimal (prec=40).
"""
import base64, json, math, time, zlib
from fractions import Fraction
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING

PREC = 40
CTX_LO = Context(prec=PREC, rounding=ROUND_FLOOR)
CTX_HI = Context(prec=PREC, rounding=ROUND_CEILING)
D0 = Decimal(0)
D1 = Decimal(1)

class IV:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        if isinstance(lo, Fraction):
            a = CTX_LO.divide(Decimal(lo.numerator), Decimal(lo.denominator))
            b = CTX_HI.divide(Decimal(lo.numerator), Decimal(lo.denominator))
            self.lo, self.hi = a, b
        elif hi is None:
            v = Decimal(lo) if not isinstance(lo, Decimal) else lo
            self.lo, self.hi = v, v
        else:
            self.lo = lo if isinstance(lo, Decimal) else Decimal(lo)
            self.hi = hi if isinstance(hi, Decimal) else Decimal(hi)
        assert self.lo <= self.hi, f"Bad IV: [{self.lo}, {self.hi}]"

    def __neg__(self):
        return IV(self.hi.copy_negate(), self.lo.copy_negate())

    def __add__(self, o):
        if not isinstance(o, IV): o = IV(o)
        return IV(CTX_LO.add(self.lo, o.lo), CTX_HI.add(self.hi, o.hi))

    def __sub__(self, o):
        if not isinstance(o, IV): o = IV(o)
        return IV(CTX_LO.subtract(self.lo, o.hi), CTX_HI.subtract(self.hi, o.lo))

    def __mul__(self, o):
        if not isinstance(o, IV): o = IV(o)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        lo = min(CTX_LO.multiply(a, c), CTX_LO.multiply(a, d),
                 CTX_LO.multiply(b, c), CTX_LO.multiply(b, d))
        hi = max(CTX_HI.multiply(a, c), CTX_HI.multiply(a, d),
                 CTX_HI.multiply(b, c), CTX_HI.multiply(b, d))
        return IV(lo, hi)

    def __truediv__(self, o):
        if not isinstance(o, IV): o = IV(o)
        assert o.lo > D0 or o.hi < D0, f"Div by 0: [{o.lo}, {o.hi}]"
        inv_lo = CTX_LO.divide(D1, o.hi)
        inv_hi = CTX_HI.divide(D1, o.lo)
        return self * IV(inv_lo, inv_hi)

    def pow_int(self, n):
        assert n >= 0
        if n == 0: return IV(D1)
        if n == 1: return self
        if self.lo >= D0:
            lo = D1; hi = D1
            for _ in range(n):
                lo = CTX_LO.multiply(lo, self.lo)
                hi = CTX_HI.multiply(hi, self.hi)
            return IV(lo, hi)
        # general nonnegative integer power
        res = IV(D1)
        base = self
        k = n
        while k > 0:
            if k & 1: res = res * base
            k >>= 1
            if k > 0: base = base * base
        return res

    def sqrt(self):
        assert self.lo >= D0
        lo = CTX_LO.sqrt(self.lo)
        while CTX_HI.multiply(lo, lo) > self.lo:
            lo = CTX_LO.next_minus(lo)
        hi = CTX_HI.sqrt(self.hi)
        while CTX_LO.multiply(hi, hi) < self.hi:
            hi = CTX_HI.next_plus(hi)
        return IV(lo, hi)

    def abs_hi(self):
        a = self.lo.copy_abs()
        b = self.hi.copy_abs()
        return a if a >= b else b

def d_pow_lo(x_lo, n):
    assert x_lo >= D0
    r = D1
    for _ in range(n): r = CTX_LO.multiply(r, x_lo)
    return r

def d_pow_hi(x_hi, n):
    assert x_hi >= D0
    r = D1
    for _ in range(n): r = CTX_HI.multiply(r, x_hi)
    return r

def iv_g_over_y_monotone(y_lo_f, y_hi_f, n_sub=64):
    """
    Rigorous enclosure of g(y)/y = (sum_{k=0}^{19} (1+y)^k) / (1 + (1+y)^20)
    on [y_lo_f, y_hi_f] subseteq [-1, 1], exploiting strict monotonicity of both
    numerator N(x) = sum_{k=0}^{19} x^k and denominator D(x) = 1 + x^20 for x = 1+y >= 0!
    """
    a_min = None
    a_max = None
    step = (y_hi_f - y_lo_f) / n_sub
    for i in range(n_sub):
        xa = Fraction(1) + y_lo_f + i * step
        xb = Fraction(1) + y_lo_f + (i + 1) * step
        assert xa >= 0 and xb >= xa
        xa_lo = IV(xa).lo
        xb_hi = IV(xb).hi
        # N(xa_lo) <= N(x) <= N(xb_hi)
        N_lo = D0; p_lo = D1
        N_hi = D0; p_hi = D1
        for _ in range(20):
            N_lo = CTX_LO.add(N_lo, p_lo)
            p_lo = CTX_LO.multiply(p_lo, xa_lo)
            N_hi = CTX_HI.add(N_hi, p_hi)
            p_hi = CTX_HI.multiply(p_hi, xb_hi)
        # p_lo == xa_lo^20 (rounded down), p_hi == xb_hi^20 (rounded up)
        D_lo = CTX_LO.add(D1, p_lo)
        D_hi = CTX_HI.add(D1, p_hi)
        sub_lo = CTX_LO.divide(N_lo, D_hi)
        sub_hi = CTX_HI.divide(N_hi, D_lo)
        if a_min is None or sub_lo < a_min: a_min = sub_lo
        if a_max is None or sub_hi > a_max: a_max = sub_hi
    return IV(a_min, a_max)

def iv_g_at_point(y_f):
    """Rigorous IV enclosure of g(y) = (x^20 - 1) / (x^20 + 1) at rational y_f > -1."""
    x = IV(Fraction(1) + y_f)
    assert x.lo > D0
    x20 = x.pow_int(20)
    # g(x) = 1 - 2 / (1 + x^20) is strictly increasing in x^20!
    lo = CTX_LO.subtract(D1, CTX_HI.divide(Decimal(2), CTX_LO.add(D1, x20.lo)))
    hi = CTX_HI.subtract(D1, CTX_LO.divide(Decimal(2), CTX_HI.add(D1, x20.hi)))
    return IV(lo, hi)

def d_g2_abs_hi(y_lo_f, y_hi_f):
    """
    Rigorous upper bound on |g''(y)| = 40 x^18 |19 - 21 x^20| / (1 + x^20)^3
    for y in [y_lo_f, y_hi_f], x = 1 + y > 0.
    """
    xa_iv = IV(Fraction(1) + y_lo_f)
    xb_iv = IV(Fraction(1) + y_hi_f)
    assert xa_iv.lo > D0
    xa20_lo = d_pow_lo(xa_iv.lo, 20)
    xb20_hi = d_pow_hi(xb_iv.hi, 20)
    xb18_hi = d_pow_hi(xb_iv.hi, 18)
    # 19 - 21 x^20 in [19 - 21 xb20_hi, 19 - 21 xa20_lo]
    t1 = CTX_LO.subtract(Decimal(19), CTX_HI.multiply(Decimal(21), xb20_hi)).copy_abs()
    t2 = CTX_HI.subtract(Decimal(19), CTX_LO.multiply(Decimal(21), xa20_lo)).copy_abs()
    num_abs = t1 if t1 >= t2 else t2
    num = CTX_HI.multiply(Decimal(40), CTX_HI.multiply(xb18_hi, num_abs))
    den1 = CTX_LO.add(D1, xa20_lo)
    den = CTX_LO.multiply(den1, CTX_LO.multiply(den1, den1))
    return CTX_HI.divide(num, den)

def cert_sector_rho(psi_int, SCALE, K, N, t_lo_f, t_hi_f, r_sec_f):
    """
    Exact integer-scaled certification of sector contraction factor rho < 1
    for ALL tau in [t_lo_f, t_hi_f] and ALL amplitudes R in (0, r_sec_f].
    """
    sec = iv_g_over_y_monotone(-r_sec_f, r_sec_f, n_sub=64)
    # Convert sec = [a_lo, a_hi] to conservative integer bounds scaled by S_a = 10^12
    S_a = 10**12
    a_lo_int = int(CTX_LO.multiply(sec.lo, Decimal(S_a)).to_integral_value(rounding=ROUND_FLOOR))
    a_hi_int = int(CTX_HI.multiply(sec.hi, Decimal(S_a)).to_integral_value(rounding=ROUND_CEILING))
    # Sanity: a_lo_int / S_a <= sec.lo <= sec.hi <= a_hi_int / S_a

    T_den = math.lcm(t_lo_f.denominator, t_hi_f.denominator)
    t_nums = (t_lo_f.numerator * (T_den // t_lo_f.denominator),
              t_hi_f.numerator * (T_den // t_hi_f.denominator))
    NT = N * T_den
    M = (K - 1) * N
    # Exact scaling of p and q: D_pq = SCALE * T_den
    # Exact integral sum scaled by 2 * N * D_pq * S_a = 2 * N * SCALE * T_den * S_a
    total_int = 0
    for j in range(K * N):
        has_p = (j >= N)
        has_q = (j < M)
        if has_p:
            m = j - N
            dp_term = NT * (psi_int[m + 1] - psi_int[m])
        for e in (0, 1):
            best = 0
            for tn in t_nums:
                p_int = (dp_term - tn * psi_int[m + e]) if has_p else 0
                q_int = (-tn * psi_int[j + e]) if has_q else 0
                v1 = abs(p_int * S_a + q_int * a_lo_int)
                v2 = abs(p_int * S_a + q_int * a_hi_int)
                v = v1 if v1 >= v2 else v2
                if v > best: best = v
            total_int += best
    denom_int = 2 * N * SCALE * T_den * S_a
    return Fraction(total_int, denom_int), sec

def cert_nl_step(psi_int, SCALE, K, N, t_lo_f, t_hi_f, r_f, M_y=32):
    """
    Exact integer-scaled certification of nonlinear contraction bound:
      R_new <= int_{-K}^0 Phi_{r_f}(p(s;tau), q(s;tau)) ds
    using M_y uniform subintervals on [-r_f, r_f] with exact chord + |q| M_{2,i} h^2 / 8 remainder!
    """
    S_y = 10**12
    h_f = (2 * r_f) / M_y
    h2_over_8_hi = CTX_HI.divide(CTX_HI.multiply(IV(h_f).hi, IV(h_f).hi), Decimal(8))

    # Precompute integer brackets for y_i, g(y_i) (M_y+1 nodes) and remainder e_i (M_y subintervals)
    y_lo_i = []; y_hi_i = []
    g_lo_i = []; g_hi_i = []
    for i in range(M_y + 1):
        yi = -r_f + i * h_f
        y_iv = IV(yi)
        g_iv = iv_g_at_point(yi)
        y_lo_i.append(int(CTX_LO.multiply(y_iv.lo, Decimal(S_y)).to_integral_value(rounding=ROUND_FLOOR)))
        y_hi_i.append(int(CTX_HI.multiply(y_iv.hi, Decimal(S_y)).to_integral_value(rounding=ROUND_CEILING)))
        g_lo_i.append(int(CTX_LO.multiply(g_iv.lo, Decimal(S_y)).to_integral_value(rounding=ROUND_FLOOR)))
        g_hi_i.append(int(CTX_HI.multiply(g_iv.hi, Decimal(S_y)).to_integral_value(rounding=ROUND_CEILING)))

    # Note: on subinterval [y_i, y_{i+1}], max_{y in [y_i,y_{i+1}]} |p y + q g(y)|
    #       <= max(|p y_i + q g(y_i)|, |p y_{i+1} + q g(y_{i+1})|) + |q| * rem_i!
    # So we can bound rem_i and check every subinterval i = 0..M_y-1!
    rem_i = []
    for i in range(M_y):
        ya = -r_f + i * h_f
        yb = -r_f + (i + 1) * h_f
        m2_hi = d_g2_abs_hi(ya, yb)
        err_hi = CTX_HI.multiply(m2_hi, h2_over_8_hi)
        rem_i.append(int(CTX_HI.multiply(err_hi, Decimal(S_y)).to_integral_value(rounding=ROUND_CEILING)))
    # Node conservative max |p y + q g(y)|:
    # Since y_lo <= y_i <= y_hi and g_lo <= g(y_i) <= g_hi:
    #   p*y + q*g in [min(p*y_lo, p*y_hi) + min(q*g_lo, q*g_hi), max(p*y_lo, p*y_hi) + max(q*g_lo, q*g_hi)]
    # Even simpler: |p y_i + q g(y_i)| <= max(|p*y_lo + q*g_lo|, |p*y_hi + q*g_hi|) + |p|*(y_hi-y_lo) + |q|*(g_hi-g_lo)!
    # Notice y_hi - y_lo <= 1 and g_hi - g_lo <= 1 (at most 1 ULP of 10^-12)!
    # Let's check exact 4-corner interval max with ZERO slack!
    T_den = math.lcm(t_lo_f.denominator, t_hi_f.denominator)
    t_nums = (t_lo_f.numerator * (T_den // t_lo_f.denominator),
              t_hi_f.numerator * (T_den // t_hi_f.denominator))
    NT = N * T_den
    M = (K - 1) * N

    # Max remainder over all subintervals is slightly looser; keep exact per-subinterval max!
    # Wait: max_i ( max(v_i, v_{i+1}) + |q| * rem_i )
    # Let node_rem[i] = max(rem_i[i-1], rem_i[i]) (with endpoints rem_i[0], rem_i[-1])!
    # CHECK THAT IDENTITY:
    #   max_{0<=i<M_y} ( max(v_i, v_{i+1}) + |q| * rem_i )
    #   <= max_{0<=i<=M_y} ( v_i + |q| * node_rem[i] ) !!
    # Proof: for any i, v_i + |q|*rem_i <= v_i + |q|*node_rem[i] AND v_{i+1} + |q|*rem_i <= v_{i+1} + |q|*node_rem[i+1]!
    # That cuts the inner loop in HALF AND is 100% EXACT!!
    node_rem = [rem_i[0]] + [max(rem_i[i - 1], rem_i[i]) for i in range(1, M_y)] + [rem_i[-1]]
    nodes = list(zip(y_lo_i, y_hi_i, g_lo_i, g_hi_i, node_rem))

    total_int = 0
    for j in range(K * N):
        has_p = (j >= N)
        has_q = (j < M)
        if has_p:
            m = j - N
            dp_term = NT * (psi_int[m + 1] - psi_int[m])
        for e in (0, 1):
            best = 0
            for tn in t_nums:
                p_int = (dp_term - tn * psi_int[m + e]) if has_p else 0
                q_int = (-tn * psi_int[j + e]) if has_q else 0
                aq = abs(q_int)
                if p_int >= 0:
                    if q_int >= 0:
                        for yl, yh, gl, gh, nr in nodes:
                            v1 = abs(p_int * yl + q_int * gl)
                            v2 = abs(p_int * yh + q_int * gh)
                            v = (v1 if v1 >= v2 else v2) + aq * nr
                            if v > best: best = v
                    else:
                        for yl, yh, gl, gh, nr in nodes:
                            v1 = abs(p_int * yl + q_int * gh)
                            v2 = abs(p_int * yh + q_int * gl)
                            v = (v1 if v1 >= v2 else v2) + aq * nr
                            if v > best: best = v
                else:
                    if q_int >= 0:
                        for yl, yh, gl, gh, nr in nodes:
                            v1 = abs(p_int * yh + q_int * gl)
                            v2 = abs(p_int * yl + q_int * gh)
                            v = (v1 if v1 >= v2 else v2) + aq * nr
                            if v > best: best = v
                    else:
                        for yl, yh, gl, gh, nr in nodes:
                            v1 = abs(p_int * yh + q_int * gh)
                            v2 = abs(p_int * yl + q_int * gl)
                            v = (v1 if v1 >= v2 else v2) + aq * nr
                            if v > best: best = v
            total_int += best
    denom_int = 2 * N * SCALE * T_den * S_y
    return Fraction(total_int, denom_int)

def verify_bounds_tau0_and_tau1(tau_star_f, tau_hi_f):
    """
    1. Certify tau_1 = -ln(10 ln(110/101)) < tau_star_f:
       Equiv: e^{-tau_star_f} < 10 ln(110/101).
       - Upper bound on e^{-x} for x > 0: alternating Taylor sum up to even degree 2m.
       - Lower bound on ln(1 + t) for t = 9/101 in (0, 1): alternating sum up to even degree 2m.
    2. Certify tau_star_f < tau_0 = arccos(-1/10)/sqrt(99) < tau_hi_f:
       Equiv: cos(sqrt(99) * tau_star_f) > -1/10 > cos(sqrt(99) * tau_hi_f),
       since sqrt(99) * tau in (0, pi) where cos is strictly decreasing!
       - Alternating cos Taylor series for |x| < 2 gives exact IV enclosure!
    """
    # 1. e^{-tau_star} upper bound (even truncation 2m = 20)
    x = IV(tau_star_f)
    exp_neg_hi = D0
    term = IV(D1)
    for k in range(21): # k=0..20 (ends at positive term k=20 => upper bound!)
        if k > 0: term = term * x / IV(Decimal(k))
        if k % 2 == 0: exp_neg_hi = CTX_HI.add(exp_neg_hi, term.hi)
        else:          exp_neg_hi = CTX_HI.subtract(exp_neg_hi, term.lo)
    # ln(1 + 9/101) lower bound (even truncation k=1..20 => ends at negative term => lower bound!)
    t = IV(Fraction(9, 101))
    ln_lo = D0
    tp = IV(D1)
    for k in range(1, 21):
        tp = tp * t
        tk = tp / IV(Decimal(k))
        if k % 2 == 1: ln_lo = CTX_LO.add(ln_lo, tk.lo)
        else:          ln_lo = CTX_LO.subtract(ln_lo, tk.hi)
    rhs_lo = CTX_LO.multiply(Decimal(10), ln_lo)
    assert exp_neg_hi < rhs_lo, f"Failed tau* > tau_1: e^-tau* <= {exp_neg_hi}, 10 ln(110/101) >= {rhs_lo}"

    # 2. cos(sqrt(99) * tau) enclosure via alternating series (k=0..16, |x| < 2)
    def cos_iv(angle_iv):
        assert angle_iv.lo > D0 and angle_iv.hi < Decimal(2)
        a2 = angle_iv * angle_iv
        # k=0..16 (ends at positive k=16 => upper bound; k=0..15 => lower bound)
        lo = D0; hi = D0
        term = IV(D1)
        for k in range(17):
            if k > 0:
                term = term * a2 / IV(Decimal((2*k - 1) * (2*k)))
            if k % 2 == 0:
                hi = CTX_HI.add(hi, term.hi)
                if k < 16: lo = CTX_LO.add(lo, term.lo)
            else:
                lo = CTX_LO.subtract(lo, term.hi)
                hi = CTX_HI.subtract(hi, term.lo)
        return IV(lo, hi)

    s99 = IV(Decimal(99)).sqrt()
    c_star = cos_iv(s99 * IV(tau_star_f))
    c_hi   = cos_iv(s99 * IV(tau_hi_f))
    neg_tenth = Decimal("-0.1")
    assert c_star.lo > neg_tenth, f"Failed tau* < tau_0: cos(sqrt(99)*tau*) in [{c_star.lo}, {c_star.hi}]"
    assert c_hi.hi < neg_tenth, f"Failed tau_0 < tau_hi: cos(sqrt(99)*tau_hi) in [{c_hi.lo}, {c_hi.hi}]"
    print(f"Verified tau_1 < {tau_star_f} < tau_0 < {tau_hi_f} (e^-tau* <= {float(exp_neg_hi):.8f} < {float(rhs_lo):.8f}, cos_star >= {float(c_star.lo):.8f} > -0.1 > {float(c_hi.hi):.8f} >= cos_hi)")

CERT_B64 = """
eNrdvdmObFt2XPkv+exR3Ktfm78goH5AIARBIFACiJIgCvUi6N9rjmF+bt6kklB1KjEzbyL8hIc3u1lrtmY2/8sf/vHf/dt/+Ps/
/G17+N/nD//+f//Pf/+f/o9/+w//+Ie//df/5Q//+d/8w3/4w9/+4f2b+vMfPvXr//bv69f2N7d++Vd/+Nv5+cP/Wm/tnz/8p3/z
j3//7+pPz//y9FV//I//4T/8Q33Cv/5Zq39+WnvW5+ddt36Mz/NP/vvZ7Z5PO6d/3nvWp93W56fv1Z/PWM/enznOHp/Vd1uf3Xbv
n/Oces99Wmuf+549P++zzv68bbz1797rve94Vv173Hd93nlm/XvtOsd3z13PnDFOfWFv9a63PfPv/u7zh3/8z3//Hznz5785yOfv
/uvnt+uRC/C9Gv39m+7VqQuyc0H2n16Q312P1tb+9FGXbMx9P3P39Vlj1Y9dR7NmHfA8b/uMPd5Pe+vI/3gIbdwx6uepz2+DM2lj
3vG5vT6p33r/T+c6/dx5W130yfM/dWydh7Xv+/kZrdUd+Bm7vuXzMxvv/5m7zboN6xn8tupZHs77dO4Nl/injq4O8mev2+p9+/Rb
n7lvm5uHcQ5PvpuXbK53vbI+ux76eeoNq658fcqqg6i/rfbwylm/1ZPjXXVCP6O7VPqadcN/2u2slva8nb/N/X5m47zrD1yYfcan
Tna+tULOqj/O55m1Qsbdn/28z/ns+sr3c+rY6gqdUWvmXr723jrqWjPr1Ep4xqhFV8uz1c/L+qlld2vNzDqxd/ZZz6+nLket3Tq6
d+9da+bMt957B2vsrRv6d58/s2B+Zn1BrfxaynU2tax/+q0lWKdbB/ezRt2+n/PUgv65tw9Ota5fPfTzHm7efXhyn5v385L+rJdb
2UetkJ8+Hy7098b201a+43AV39pT9V3P4ctG27tzhcf14c565XB31G91Jbz6++GVd7E8njv4hnfy7f3UhauH/TR+qxPgi1rO7x6P
cy2WVett1N/OO1lqo97cas9+9qir1njNp7FYPmzPzv2rzVB3oC7FuLfeOSfLhHVYP3cd2Wf3OszPvnXzP2ey/+9Td+p/+B39nS1o
H/57Pv8dm/CbGfiahdH+aBauZqE+/Pdmof3eLnzXzGF31RL34tcJ/syH9bNaZ0v1zjZ7ud1nun7m8k2DjTpnZ11dbuPL3uutTvB3
C/LdQ7OwWYytLrUPmJx6GNOHXhamDLXGoaxr2dm6HXWHX1ZJLcpT1+I97fn0yff1ut5lrOrN5zO8nbPMc9m1NUb9u5Z9/6xaU3U7
Z132zzq8txZSGYXd2RtlWMrS1UYe97PrDtb23XUP698vr6zPqX/PUculPrfzXsxL3bv6/FVbv4xmr4dP3cBaInU96urMWr5lGOoN
9bNOraxjnXrZ3dow5V4WRqKcwOSQ2SydzXV7LsvApPVnbJd811r252KFzn65LrU7LpenPzMbGct2Zscw+m1l/J6mYVzljOr+HHfF
9CWnVhxP3sndqM3e6qbeZzWO4blPfivnVn+rZc8r2Tj1voMdP5Mryz1n+5V50B7X0WJl79e2LBZQeTysxWxZEmVkMRP3Yoh7r9vP
tn3Z7m/9kZOdGNlaDrV76kWtjqV9et2+2qRlbOoOv5zIrCOuuzpZq7U9a4uVGauLVlaizu/up1bprV3V3aT17zqP+nnLn9cmddu+
b9m499nlNsph1z14y7TVIutnZqu+tVWxZ7WO2Z5rlSmp5Vur4y17U/8+h+fv4pm3r+fPmuBykLX1x2C91HvKeJR1rSfrsDBB9YML
PDBys7NS8ZSrbkKtu3ru1F8wN/ujhX5XLdeyK7UG2nNr8bfG9mv9qTtYG7RufKvFwM/JK0c50NoyXJraZfy1PFtjEzWeL4PHT2zi
PIPXrMZfK/rhvbxr9LJ09cm14MttH76xzHR9u7asgoVPLY1RdrH+VBentkI5iFrUnB775uLAdSBdH1Fhz8RB460vl7qcznUd9LqI
LIemFThY3p9W1jJWRF8wlk5nLZ3OqXWPjYpHaW3oQ46/TX3bWPuwaeqb3TsvQUWZ+aMP5BjLuA3Cgdqu3YX6ELzUw8mTLNT5TPZH
vYEIZcRV1prjb7Vw9DNzxa15duOZOLLyomy9uqtYyO7dLsP6Pq76zt9aNkb5TfcFgec8LJXLDWZ7tflya2uP1AWddSFqwVTkUSvq
YFku4cusUKr2hP9e3vLahQebVZ7LIIQbxM27Tx2o+6P/T9kf5T+81ez18oxEiwvfXfeei1lGnJuG5RjLi517+2BuuqakHa7b+yde
Bb+Cy/0pP4spMbx8G7fpkFCUGXIBTpZyuek6hbrGbJZbMW49VV9QF7rXgbbz1Ee3FzNfBqrWWR1gXbJ6S31vf0+Z3dHe2lt1aPzb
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
P+S/5/+L//7uv/7df/0/AUHZIyM=
"""

def main():
    t0 = time.time()
    data = json.loads(zlib.decompress(base64.b64decode(CERT_B64)))
    SCALE = data["scale"]
    intervals = data["intervals"]

    # Step 1: Verify global bound g(y)/y on [-1, 1] => 0.09 * max(g(y)/y) < 1 => global attractivity for tau in (0, 9/100]
    g_global = iv_g_over_y_monotone(Fraction(-1), Fraction(1), n_sub=400)
    assert g_global.lo > D0, f"Global sector lower bound failed: [{g_global.lo}, {g_global.hi}]"
    prod_small = CTX_HI.multiply(Decimal("0.09"), g_global.hi)
    assert prod_small < D1, f"Small-tau contraction failed: {prod_small}"
    print(f"[Small tau in (0, 9/100]]: g(y)/y in [{float(g_global.lo):.6f}, {float(g_global.hi):.6f}], 0.09 * max = {float(prod_small):.6f} < 1 OK!")

    # Step 2: Verify contiguous coverage starting from 9/100
    cur_t = Fraction(9, 100)
    total_steps = 0
    for idx, blk in enumerate(intervals):
        t_lo = Fraction(blk["t_lo"])
        t_hi = Fraction(blk["t_hi"])
        assert t_lo == cur_t and t_hi > t_lo, f"Gap at block {idx}: expected {cur_t}, got [{t_lo}, {t_hi}]"
        K, N = blk["K"], blk["N"]
        r_sec = Fraction(blk["r_sec"])
        pool = [[0] + p + [SCALE] for p in blk["pool"]]
        for p in pool:
            assert len(p) == (K - 1) * N + 1 and p[0] == 0 and p[-1] == SCALE

        # 2a. Verify sector contraction on (0, r_sec]
        rho_sec, sec_iv = cert_sector_rho(pool[0], SCALE, K, N, t_lo, t_hi, r_sec)
        assert rho_sec < 1, f"Sector contraction failed on [{t_lo}, {t_hi}]: {float(rho_sec)}"

        # 2b. Verify nonlinear shrinking chain from r = t_hi down to <= r_sec
        #     Note: for any oscillatory solution, R <= 1 - e^{-tau} < tau <= t_hi!
        r_cur = t_hi
        n_st = 0
        for psi_id in blk["steps"]:
            r_new = cert_nl_step(pool[psi_id], SCALE, K, N, t_lo, t_hi, r_cur, M_y=32)
            assert r_new < r_cur, f"Step {n_st} failed to shrink on [{t_lo}, {t_hi}]: {float(r_cur)} -> {float(r_new)}"
            # Round r_new UP to 6 decimal places (strictly >= r_new, keeps Fraction denominators tiny!)
            r_ceil = Fraction((r_new.numerator * 10**6 + r_new.denominator - 1) // r_new.denominator, 10**6)
            assert r_ceil >= r_new and r_ceil < r_cur, f"Rounding broke shrink: {float(r_new)} -> {float(r_ceil)} vs {float(r_cur)}"
            r_cur = r_ceil
            n_st += 1
            if r_cur <= r_sec:
                break
        assert r_cur <= r_sec, f"Did not reach r_sec={float(r_sec)} on [{t_lo}, {t_hi}]: ended at {float(r_cur)}"
        total_steps += n_st
        cur_t = t_hi
        print(f"  Block {idx} [{t_lo}, {t_hi}] (K={K}, N={N}): {n_st:3d} nl steps -> {float(r_cur):.6f} <= r_sec={float(r_sec):.4f}, rho_sec={float(rho_sec):.6f} < 1 OK! (t={time.time()-t0:.1f}s)")

    tau_star = cur_t
    tau_hi_bound = Fraction(167939, 1000000)
    verify_bounds_tau0_and_tau1(tau_star, tau_hi_bound)
    print(f"ALL VERIFIED in {time.time()-t0:.2f}s! Total nonlinear steps = {total_steps}, certified tau* = {tau_star} = {float(tau_star):.6f}")
    print(json.dumps({"interval": [str(tau_star), str(tau_hi_bound)]}))

if __name__ == "__main__":
    main()
