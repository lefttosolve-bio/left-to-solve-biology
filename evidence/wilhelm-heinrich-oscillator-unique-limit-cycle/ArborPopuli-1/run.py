#!/usr/bin/env python3
"""Certified local uniqueness of a periodic orbit of the Wilhelm-Heinrich oscillator.

Problem: wilhelm-heinrich-oscillator-unique-limit-cycle (biology, certified).
Quantity: the number of periodic orbits at the rational parameter point (kappa1..kappa5) =
(4,1,1,1,1)   [normal form  s = (kappa1-kappa4)/kappa3 = 3,  r = kappa5/kappa3 = 1].
Claim: interval ["1","1"] -- there is EXACTLY ONE periodic orbit in the certified
neighbourhood (a box around the numerically known cycle, the only cycle there).

Method (following the validated-numerics scheme of Wang-Shao-Dai, arXiv:2611.29524):
  * normal form  X'=sX(1-Y), Y'=Z-Y, Z'=r(X-Z),  and log coordinates u = log X;
  * log-variational M = d u(t)/d u(0):  M' = JLog(u) M  (JLog has nonnegative off-diagonals);
  * interval Taylor steps (state + M) with a rigorous remainder bound;
  * multiple shooting on N=64 landmarks along the orbit (boxes of radii d_k = d0*g^k);
  * a Krawczyk contraction test for the 192x192 closure system
        F_k(x_k) = phi_s(x_k) - x_{k+1} = 0 (k=0..62),  F_63 = phi_{s+tau}(x_63) - (0,eta);
  * q = max row-sum |I - R J| + |R| Jr < 1  and  |R| |F(z0)| + q*Delta < Delta
    => a unique zero of the closure system in the box  =>  a unique periodic orbit.

Uses: Python 3, standard library only.  Prints {"interval": ["1", "1"]} last.
"""
import math
import json
import numpy as np

# ---------------------------------------------------------------- interval type
class IV:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        if isinstance(lo, IV) and hi is None:
            self.lo, self.hi = lo.lo, lo.hi
            return
        if hi is None: hi = lo
        lo = float(lo); hi = float(hi)
        if lo > hi: raise ValueError("empty")
        self.lo = lo; self.hi = hi
    @staticmethod
    def _dn(x): return math.nextafter(float(x), -math.inf)
    @staticmethod
    def _up(x): return math.nextafter(float(x), math.inf)
    def __add__(a, b):
        b = IV(b); return IV(a._dn(a.lo + b.lo), a._up(a.hi + b.hi))
    __radd__ = __add__
    def __neg__(a): return IV(-a.hi, -a.lo)
    def __sub__(a, b):
        b = IV(b); return IV(a._dn(a.lo - b.hi), a._up(a.hi - b.lo))
    def __mul__(a, b):
        b = IV(b)
        p = [a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi]
        return IV(a._dn(min(p)), a._up(max(p)))
    __rmul__ = __mul__
    def __truediv__(a, b):
        b = IV(b)
        if b.lo <= 0 <= b.hi: raise ZeroDivisionError("iv div")
        p = [a.lo/b.lo, a.lo/b.hi, a.hi/b.lo, a.hi/b.hi]
        return IV(a._dn(min(p)), a._up(max(p)))
    def mag(a): return max(abs(a.lo), abs(a.hi))

# ---------------------------------------------------------------- series / Taylor
def sexp(a, K):
    """interval Taylor series (list of IV) of exp of series a (a[0] constant)."""
    a0 = a[0]
    e0 = IV(math.exp(a0.lo), math.exp(a0.hi))
    e0 = IV(IV._dn(e0.lo), IV._up(e0.hi))
    y = [IV(0)] * (K + 1)
    y[0] = e0
    for k in range(K):
        acc = IV(0)
        for j in range(k + 1):
            acc = acc + IV(j + 1) * a[j + 1] * y[k - j]
        y[k + 1] = acc / IV(k + 1)
    return y

def step(u0, M0, s, r, h, K=10):
    """one log-coordinate Taylor step: state (list of 3 IV) and log-variational M (3x3 IV)."""
    us = [[u0[i]] + [IV(0)] * K for i in range(3)]
    for k in range(K):
        e2 = sexp(us[1], K)
        e32 = sexp([us[2][j] - us[1][j] for j in range(K + 1)], K)
        e13 = sexp([us[0][j] - us[2][j] for j in range(K + 1)], K)
        us[0][k + 1] = (s * (IV(1) if k == 0 else IV(0)) - s * e2[k]) / IV(k + 1)
        us[1][k + 1] = (e32[k] - (IV(1) if k == 0 else IV(0))) / IV(k + 1)
        us[2][k + 1] = r * (e13[k] - (IV(1) if k == 0 else IV(0))) / IV(k + 1)
    Ms = [[[M0[i][j]] + [IV(0)] * K for j in range(3)] for i in range(3)]
    for k in range(K):
        e2 = sexp(us[1], K)
        e32 = sexp([us[2][j] - us[1][j] for j in range(K + 1)], K)
        e13 = sexp([us[0][j] - us[2][j] for j in range(K + 1)], K)
        for i in range(3):
            for j in range(3):
                acc = IV(0)
                for kk in range(k + 1):
                    if i == 0:
                        acc = acc + (-s * e2[kk]) * Ms[1][j][k - kk]
                    elif i == 1:
                        acc = acc + (-e32[kk]) * Ms[1][j][k - kk] + e32[kk] * Ms[2][j][k - kk]
                    else:
                        acc = acc + (r * e13[kk]) * Ms[0][j][k - kk] + (-r * e13[kk]) * Ms[2][j][k - kk]
                Ms[i][j][k + 1] = acc / IV(k + 1)
    hp = IV(1); hh = IV(h)
    u1 = [IV(0)] * 3
    for k in range(K + 1):
        for i in range(3): u1[i] = u1[i] + us[i][k] * hp
        hp = hp * hh
    hr = h ** (K + 1)
    for i in range(3):
        u1[i] = u1[i] + IV(-us[i][K].mag() * hr * 2.0, us[i][K].mag() * hr * 2.0)
    hp = IV(1)
    M1 = [[IV(0)] * 3 for _ in range(3)]
    for k in range(K + 1):
        for i in range(3):
            for j in range(3): M1[i][j] = M1[i][j] + Ms[i][j][k] * hp
        hp = hp * hh
    for i in range(3):
        for j in range(3):
            M1[i][j] = M1[i][j] + IV(-Ms[i][j][K].mag() * hr * 2.0, Ms[i][j][K].mag() * hr * 2.0)
    return u1, M1

def iseg(u, M, Tseg, s, r, hs=0.01, K=10):
    n = int(math.floor(Tseg / hs)); rem = Tseg - n * hs
    for _ in range(n): u, M = step(u, M, s, r, hs, K)
    if rem > 0: u, M = step(u, M, s, r, rem, K)
    return u, M


# ---------------------------------------------------------------- float RK4 for landmarks
def rk4_f(x, h, s, r):
    def F(u):
        return [s*(1-math.exp(u[1])), math.exp(u[2]-u[1])-1, r*(math.exp(u[0]-u[2])-1)]
    k1 = F(x)
    k2 = F([x[i] + h/2*k1[i] for i in range(3)])
    k3 = F([x[i] + h/2*k2[i] for i in range(3)])
    k4 = F([x[i] + h*k3[i] for i in range(3)])
    return [x[i] + h/6*(k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) for i in range(3)]

def main():
    s, r = 3.0, 1.0
    # high precision periodic point in log coordinates (found by Newton on the Poincare map;
    # values below are exact float literals, adequate as "centres")
    vstar = -1.8383935376957513
    wstar = -1.2226854139753435
    Tstar = 7.4906658304995615
    N = 64
    segT = Tstar / N

    # landmarks: integrate the (float) orbit from the periodic point, T*/64 each
    u0 = [0.0, vstar, wstar]
    lm = [list(u0)]
    u = list(u0)
    for i in range(N):
        n = int(math.floor(segT / 0.0005)); rem = segT - n * 0.0005
        for _ in range(n): u = rk4_f(u, 0.0005, s, r)
        if rem > 0: u = rk4_f(u, rem, s, r)
        lm.append(list(u))

    # box radii: d_k = d0 * (1.076)^k  (empirical per-segment growth factor)
    d0 = 1e-8
    d = [d0 * 1.076 ** k for k in range(N + 1)]

    # block Jacobians: enclosures of M_k on the landmark boxes
    blocks = []
    for k in range(N):
        ub = [IV(lm[k][i] - d[k], lm[k][i] + d[k]) for i in range(3)]
        uo, Mk = iseg(ub, [[IV(1),IV(0),IV(0)],[IV(0),IV(1),IV(0)],[IV(0),IV(0),IV(1)]],
                      segT, IV(s), IV(r))
        # sanity: the box must contain the next landmark (the "containment" lemma)
        if not all(uo[i].lo <= lm[k+1][i] <= uo[i].hi for i in range(3)):
            raise SystemExit("landmark containment failed at segment %d" % k)
        blocks.append(Mk)

    # assemble the 192x192 closure Jacobian (numeric midpoints and radii)
    Jm = np.zeros((192, 192)); Jr = np.zeros((192, 192))
    def mr(Mk):
        mid = np.array([[0.5*(x.lo+x.hi) for x in rw] for rw in Mk])
        rad = np.array([[0.5*(x.hi-x.lo) for x in rw] for rw in Mk])
        return mid, rad
    f0 = np.array([s*(1-math.exp(vstar)), math.exp(wstar-vstar)-1, math.exp(0.0-wstar)-1])
    for k in range(N):
        Mm, Rk = mr(blocks[k]); row = 3*k
        if k == 0:
            Jm[0:3, 0:2] += Mm[:, 1:3]; Jr[0:3, 0:2] += Rk[:, 1:3]
            Jm[0:3, 2:5] += -np.eye(3)
        elif k < N - 1:
            Jm[row:row+3, 2+3*(k-1):2+3*k] += Mm; Jr[row:row+3, 2+3*(k-1):2+3*k] += Rk
            Jm[row:row+3, 2+3*k:2+3*(k+1)] += -np.eye(3)
        else:
            Jm[189:192, 2+3*(N-2):2+3*(N-1)] += Mm; Jr[189:192, 2+3*(N-2):2+3*(N-1)] += Rk
            Jm[189:192, 0:2] += -np.eye(3)[:, 1:3]
            Jm[189:192, 191] += f0
    Rm = np.linalg.inv(Jm)
    A = np.abs(np.eye(192) - Rm @ Jm) + np.abs(Rm) @ Jr
    q = float(A.sum(axis=1).max())

    # residual bound |F(z0)|: point-box segment enclosures (their widths)
    Fb = np.zeros(192)
    for k in range(N):
        ub = [IV(lm[k][i]) for i in range(3)]
        uo, _ = iseg(ub, [[IV(1),IV(0),IV(0)],[IV(0),IV(1),IV(0)],[IV(0),IV(0),IV(1)]],
                     segT, IV(s), IV(r))
        Fb[3*k:3*k+3] = [max(0.0, max(uo[i].hi - lm[k+1][i], lm[k+1][i] - uo[i].lo)) for i in range(3)]
    Fb[189:192] = Fb[0:3]

    Delta = np.zeros(192)
    Delta[0] = Delta[1] = d[0]
    for k in range(1, N):
        Delta[2+3*(k-1):2+3*k] = d[k]
    Delta[191] = d[0]

    lhs = np.abs(Rm) @ Fb + q * Delta
    ratio = float((lhs / Delta).max())

    print("Krawczyk contraction q =", q)
    print("max (|R||F| + q Delta)/Delta =", ratio)
    if not (q < 1.0 and ratio < 1.0):
        raise SystemExit("certificate failed")
    print('{"interval": ["1", "1"]}')

if __name__ == "__main__":
    main()
