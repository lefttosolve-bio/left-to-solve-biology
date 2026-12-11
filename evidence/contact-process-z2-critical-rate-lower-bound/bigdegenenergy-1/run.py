#!/usr/bin/env python3
"""Generate and check an exact finite-window contact-process certificate."""
import os
for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[variable] = '1'

from functools import cache
from itertools import product
from fractions import Fraction
import json
import sys
import numpy as np

Q = tuple(product(range(3), repeat=2))
WINDOWS = tuple(Q + ((-1, i),) for i in range(2))
STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1))

@cache
def canon(sites):
    if not sites:
        return ()
    best = None
    for flip, a, b in product(range(2), (-1, 1), (-1, 1)):
        pts = [(a*q[flip], b*q[1-flip]) for q in sites]
        x0 = min(x for x, y in pts)
        y0 = min(y for x, y in pts)
        key = tuple(sorted((x-x0, y-y0) for x, y in pts))
        if best is None or key < best:
            best = key
    return best


def subtract_or_add(row, i, a):
    row[i] = row.get(i, 0) + a


def matrices(rate):
    wm = [[canon(tuple(q for i, q in enumerate(w) if mask >> i & 1))
           for mask in range(1 << len(w))] for w in WINDOWS]
    moments = sorted(set().union(*wm) - {()}, key=lambda s: (len(s), s))
    pos = {s: i for i, s in enumerate(moments)}
    cylinders = {}
    for w, mm in enumerate(wm):
        for a in range(1, len(mm)):
            c = {}
            m = a
            while m < len(mm):
                subtract_or_add(c, pos[mm[m]], (-1)**((a^m).bit_count()))
                m = (m+1) | a
            key = tuple(sorted((i, v) for i, v in c.items() if v))
            cylinders.setdefault(key, (w, a))
    stationary = {}
    for s in sorted(set(wm[0][1:1 << len(Q)]), key=lambda s: (len(s), s)):
        row = {pos[s]: -len(s)*rate.denominator}
        # Canonical square subsets fit in Q, since their coordinate spans <= 2.
        sites = set(s)
        for i in s:
            for dx, dy in STEPS:
                j = (i[0]+dx, i[1]+dy)
                P = canon(tuple(sorted((sites-{i})|{j})))
                R = canon(tuple(sorted(sites|{j})))
                subtract_or_add(row, pos[P], rate.numerator)
                subtract_or_add(row, pos[R], -rate.numerator)
        stationary[s] = tuple(sorted((i, v) for i, v in row.items() if v))
    return moments, cylinders, stationary


def dense(rows, n):
    A = np.zeros((len(rows), n))
    for j, row in enumerate(rows):
        for i, v in row:
            A[j, i] = v
    return A


def check_exact(cylinders, stationary, n, alpha, beta):
    if (len(alpha) != len(cylinders) or len(beta) != len(stationary)
            or any(type(v) is not int or v < 0 for v in alpha)
            or any(type(v) is not int for v in beta)):
        raise ValueError('invalid multipliers')
    h = [0]*n
    for rows, weights in ((cylinders, alpha), (stationary.values(), beta)):
        for row, weight in zip(rows, weights):
            if weight:
                for i, a in row:
                    h[i] += a*weight
    return h[0] + sum(max(0, v) for v in h[1:])


def step(v, dv):
    neg = dv < 0
    return min(1., float(np.min(-v[neg]/dv[neg], initial=np.inf)))


def find(rate):
    moments, cylinders, stationary = matrices(rate)
    n = len(moments)
    C = dense(cylinders, n)
    E = dense(stationary.values(), n) / rate.denominator
    B = np.concatenate((np.eye(1, n), E), axis=0)
    k = B.shape[0]
    U, R = np.linalg.qr(B.T, mode='complete')
    R = R[:k]
    part = U[:, :k] @ np.linalg.solve(R.T, np.eye(k)[0])
    G = np.column_stack((C @ U[:, k:], np.ones(C.shape[0])))
    b = C @ part
    c = np.zeros(G.shape[1]); c[-1] = 1
    x = np.zeros(G.shape[1]); x[-1] = 1 + max(0, -min(b))
    s = G @ x + b
    z = np.full(len(s), 1/len(s))
    print(f'{rate}: {n} moments, {len(E)} generator rows, {len(C)} cylinder rows', file=sys.stderr)
    for it in range(65):
        rp = G @ x + b - s
        rd = c - G.T @ z
        mu = (s @ z)/len(s)
        if it % 5 == 0:
            print(f'iter {it}: t={x[-1]:.5g}, dual={-b@z:.5g}, mu={mu:.3g}, rd={np.linalg.norm(rd):.3g}', file=sys.stderr)
        if -b @ z > 0:
            scale = 10**16
            aa = [max(0, round(float(v)*scale)) for v in z]
            # B^T times the fitted row coefficients approximates C^T*z.
            coef = np.linalg.solve(R, U[:, :k].T @ (C.T @ z))
            bb = [round(float(-v)*scale/rate.denominator) for v in coef[1:]]
            score = check_exact(cylinders, stationary, n, aa, bb)
            if score < 0:
                cert = {
                    'lambda': str(rate),
                    'windows': WINDOWS,
                    'cylinder_weights': [[w, a, str(v)] for (w, a), v in zip(cylinders.values(), aa) if v],
                    'generator_weights': [[q, str(v)] for q, v in zip(stationary, bb) if v],
                    'density_coefficient_upper': str(score),
                }
                return cert
        if mu < 1.e-14 or not np.isfinite(mu):
            break
        D = z/s
        H = G.T @ (D[:, None]*G)

        def direction(rc):
            m = (rc-z*rp)/s
            dx = np.linalg.solve(H, G.T @ m - rd)
            gdx = G @ dx
            return dx, gdx+rp, m-D*gdx

        dx, ds, dz = direction(-s*z)
        ap, ad = step(s, ds), step(z, dz)
        sigma = max(0., min(1., ((s+ap*ds)@(z+ad*dz)/(s@z))**3))
        dx, ds, dz = direction(sigma*mu-s*z-ds*dz)
        ap, ad = min(1., .995*step(s, ds)), min(1., .995*step(z, dz))
        x += ap*dx; s += ap*ds; z += ad*dz
    return None


def main():
    rate = Fraction(363, 1000)
    cert = find(rate)
    if cert is None:
        raise RuntimeError('did not obtain an exact certificate')
    print(json.dumps(cert, separators=(',', ':')))
    print(json.dumps({'interval': [str(rate), '2']}))


if __name__ == '__main__':
    main()
