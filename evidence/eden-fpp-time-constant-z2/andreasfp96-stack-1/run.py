"""Certified two-sided enclosure for eden-fpp-time-constant-z2
(https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2).

Certifies for i.i.d. Exp(1) first-passage percolation on Z^2 that the axial time constant satisfies:
    173283/500000 <= mu(e_1) <= 44711/100000   (i.e. 0.346566 <= mu(e_1) <= 0.44711),
strictly improving the Alm & Parviainen (2002) baseline [0.30, 0.503] on both endpoints.

All acceptance checks are performed in exact rational (fractions.Fraction) or overflow-guarded
64-bit integer arithmetic (floating-point relative value iteration only proposes the integer
potential vector h_int; every drift inequality is verified exactly in int64).
"""
import json
from fractions import Fraction
import numpy as np


def certify_lower_bound() -> Fraction:
    """Exact Fraction verification of an exponential-moment lower bound via a 2-row
    shadow-height comparison process on Z/(2N+1)Z dominating [-N, n] x [-N, N].
    """
    R = Fraction(9, 4)
    L = 16
    DEN = 1000000
    gamma = Fraction(23399, 10000)

    g_int = [
        1000000, 964411, 1088681, 1176661, 1223226, 1245458, 1255723, 1260398,
        1262514, 1263467, 1263896, 1264088, 1264174, 1264214, 1264231, 1264238,
        1264244,
    ]
    u_int = [
        0, 356832, 285131, 198986, 151426, 127141, 115643, 110342, 107926,
        106832, 106339, 106120, 106023, 105992, 105967, 105959, 105936,
    ]

    g_fr = [Fraction(x, DEN) for x in g_int]
    u_fr = [Fraction(x, DEN) for x in u_int]
    assert len(g_fr) == L + 1 and len(u_fr) == L + 1
    assert u_fr[0] == 0
    assert all(x > 0 for x in g_fr)

    Rp = {k: R ** k for k in range(-L, 2 * L + 3)}

    def f_fr(x: int, y: int) -> Fraction:
        return Rp[max(x, y)] * g_fr[min(abs(x - y), L)]

    def u_fn(x: int, y: int) -> Fraction:
        if x == y:
            return Fraction(0)
        val = Rp[max(x, y)] * u_fr[min(abs(x - y), L)]
        return val if x > y else -val

    # Exact asymptotic tail coefficient C_exp <= 0 (covers Case 4 d2 >= 2L+1 and Case 5 m >= L)
    C_exp = (
        sum(g_fr[r] - g_fr[L] for r in range(L))
        + g_fr[L] * R / (R - 1)
        + u_fr[L]
        - (gamma / 2) * g_fr[L]
    )
    assert C_exp <= 0

    # Exhaustive exact check on all finite pairs covering Cases 1..5 in Z^2 (d1 <= d2)
    for d1 in range(-L, 2 * L + 2):
        for d2 in range(d1, 2 * L + 2):
            base = f_fr(d1, 0) + f_fr(0, d2)
            val = f_fr(d1, 1) + f_fr(1, d2) - base
            for a in range(1, max(0, d1) + 1):
                val += f_fr(d1, a) + f_fr(a, d2) - base
            for a in range(1, max(0, d2) + 1):
                val += f_fr(d1, a) + f_fr(a, d2) - base
            val += u_fn(d1, 0) - u_fn(0, d2) - (gamma / 2) * base
            assert val <= 0, f"Generator check failed at (d1={d1}, d2={d2})"

    # Strict rational lower bound on ln(9/4) = 2*ln(3/2) = 4*artanh(1/5)
    theta_lo = sum(Fraction(4, (2 * k + 1) * (5 ** (2 * k + 1))) for k in range(13))
    mu_lo_exact = theta_lo / gamma
    assert mu_lo_exact >= Fraction(173283, 500000)
    return mu_lo_exact


def certify_upper_bound():
    """Exact int64 drift verification of a slower 9-row cyclic multi-vertex front
    comparison process for Exp(1) FPP on Z^2.
    """
    W = 9
    L_up = 3
    MASK = (1 << (L_up + 1)) - 1  # 15
    ALLOWED = [0, 1, 2, 3, 4, 8]  # subsets of lags {0, 1, 2, 3}

    def score_mask(a: int) -> int:
        return sum(1 << (10 - d) for d in range(L_up + 1) if (a >> d) & 1)

    proj = [0] * (MASK + 1)
    for m in range(MASK + 1):
        best = 0
        best_sc = -1
        for a in ALLOWED:
            if (a & m) == a:
                sc = score_mask(a)
                if sc > best_sc:
                    best_sc = sc
                    best = a
        proj[m] = best
        assert (best & m) == best and best in ALLOWED

    a_list = sorted(ALLOWED)
    B = len(a_list)
    m2d = {m: i for i, m in enumerate(a_list)}
    d2m = a_list

    # Every non-trivial internal move strictly increases row score -> <= 9*5 = 45 internal steps per advance
    for d in range(B):
        for lag in range(L_up + 1):
            nm = proj[d2m[d] | (1 << lag)]
            if nm != d2m[d]:
                assert score_mask(nm) > score_mask(d2m[d])

    adv_d = [m2d[proj[(d2m[d] << 1) & MASK]] for d in range(B)]
    adv_lead = [m2d[proj[((d2m[d] << 1) & MASK) | 1]] for d in range(B)]
    addbit_d = [[m2d[proj[d2m[d] | (1 << lag)]] for lag in range(L_up + 1)] for d in range(B)]
    active_lags = [[lag for lag in range(L_up + 1) if (d2m[d] >> lag) & 1] for d in range(B)]

    SH_TOP = 3 * (W - 1)

    def canon(x: int) -> int:
        best = x
        r = x
        for _ in range(W - 1):
            r = (r >> 3) | ((r & 7) << SH_TOP)
            if r < best:
                best = r
        rev = 0
        tmp = x
        for _ in range(W):
            rev = (rev << 3) | (tmp & 7)
            tmp >>= 3
        if rev < best:
            best = rev
        r = rev
        for _ in range(W - 1):
            r = (r >> 3) | ((r & 7) << SH_TOP)
            if r < best:
                best = r
        return best

    start = canon(m2d[1])
    states = [start]
    idx = {start: 0}
    edges_u = []
    edges_v = []
    dx_list = []

    q = 0
    while q < len(states):
        code = states[q]
        ds = [(code >> (3 * k)) & 7 for k in range(W)]
        assert any((d2m[ds[k]] & 1) for k in range(W))
        deg = 0
        dxs = 0
        adv_base = 0
        for k in range(W):
            adv_base |= adv_d[ds[k]] << (3 * k)
        for i in range(W):
            di = ds[i]
            if not di:
                continue
            sh_i = 3 * i
            for lag in active_lags[di]:
                if lag == 0:
                    nc = (adv_base & ~(7 << sh_i)) | (adv_lead[di] << sh_i)
                    cs = canon(nc)
                    v = idx.get(cs)
                    if v is None:
                        v = len(states)
                        idx[cs] = v
                        states.append(cs)
                    edges_v.append(v)
                    deg += 1
                    dxs += 1
                else:
                    nd = addbit_d[di][lag - 1]
                    if nd != di:
                        cs = canon((code & ~(7 << sh_i)) | (nd << sh_i))
                        v = idx.get(cs)
                        if v is None:
                            v = len(states)
                            idx[cs] = v
                            states.append(cs)
                        edges_v.append(v)
                        deg += 1
                if lag < L_up:
                    nd = addbit_d[di][lag + 1]
                    if nd != di:
                        cs = canon((code & ~(7 << sh_i)) | (nd << sh_i))
                        v = idx.get(cs)
                        if v is None:
                            v = len(states)
                            idx[cs] = v
                            states.append(cs)
                        edges_v.append(v)
                        deg += 1
                for j in ((i - 1) % W, (i + 1) % W):
                    dj = ds[j]
                    nd = addbit_d[dj][lag]
                    if nd != dj:
                        sh_j = 3 * j
                        cs = canon((code & ~(7 << sh_j)) | (nd << sh_j))
                        v = idx.get(cs)
                        if v is None:
                            v = len(states)
                            idx[cs] = v
                            states.append(cs)
                        edges_v.append(v)
                        deg += 1
        edges_u.append(deg)
        dx_list.append(dxs)
        q += 1

    n = len(states)
    assert n == 214962
    deg = np.array(edges_u, dtype=np.int32)
    assert np.all(deg >= 1)
    Rmax = int(deg.max())
    off = np.zeros(n + 1, dtype=np.int64)
    off[1:] = np.cumsum(deg, dtype=np.int64)
    assert np.all(np.diff(off) >= 1)
    src = np.repeat(np.arange(n, dtype=np.int32), deg)
    dst = np.array(edges_v, dtype=np.int32)
    dx_int = np.array(dx_list, dtype=np.int64)
    dx_f = dx_int.astype(np.float64)

    # Untrusted floating-point relative value iteration purely to propose potential h
    h = np.zeros(n, dtype=np.float64)
    for it in range(800):
        acc = np.bincount(src, weights=h[dst], minlength=n) + dx_f
        nh = (acc + (Rmax - deg) * h) / Rmax
        nh -= nh[0]
        if it % 50 == 49:
            dr = np.bincount(src, weights=h[dst], minlength=n) + dx_f - deg * h
            if dr.max() - dr.min() < 1e-6:
                break
        h = nh

    # Exact 64-bit integer certification (zero floating point)
    SCALE = 10**9
    h_int = np.rint(h * SCALE).astype(np.int64)
    max_abs = int(np.max(np.abs(h_int)))
    assert max_abs * (Rmax + 2) + Rmax * SCALE < (1 << 60)
    sum_h = np.add.reduceat(h_int[dst], off[:-1])
    drift_int = dx_int * SCALE + sum_h - deg.astype(np.int64) * h_int
    min_drift = int(drift_int.min())
    assert min_drift > 0
    mu_hi_exact = Fraction(SCALE, min_drift)
    assert mu_hi_exact <= Fraction(44711, 100000)
    return mu_hi_exact, n, min_drift


def main():
    mu_lo_exact = certify_lower_bound()
    mu_hi_exact, n_states, min_drift = certify_upper_bound()

    claim_lo = Fraction(173283, 500000)
    claim_hi = Fraction(44711, 100000)
    assert mu_lo_exact >= claim_lo and mu_hi_exact <= claim_hi

    print(
        f"Certified Eden/Exp(1) FPP axis time constant: "
        f"mu_lo >= {float(mu_lo_exact):.9f} >= {claim_lo}, "
        f"mu_hi <= {float(mu_hi_exact):.9f} <= {claim_hi} "
        f"(states={n_states}, min_drift={min_drift})"
    )
    print(json.dumps({"interval": [str(claim_lo), str(claim_hi)]}))


if __name__ == "__main__":
    main()

