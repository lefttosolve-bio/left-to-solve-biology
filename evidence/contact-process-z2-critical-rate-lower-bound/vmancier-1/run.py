"""Certified lower bound lambda_c(Z^2) >= 3621/10000 = 0.3621 for the contact process.

Strictly beats Cho (2025, arXiv:2505.13609) lower bound lambda_c(Z^2) >= 0.362.

Method (100% exact integer LP dual certificate, zero floats):
- Finite window: 13-site L1 diamond W = {(x,y) in Z^2 : |x|+|y| <= 2}.
- Interior (all 4 nearest neighbors in W): 5-site cross I = {|x|+|y| <= 1}.
- Symmetry: D_4 orbits of {0,1}^W (1,236 orbits covering all 8,192 configs).
- Constraints (all with RHS = 0):
  1. Stationarity E_mu[L 1_tau] = 0 for all tau on I (except the last redundant one).
  2. Translation + D_4 invariance of all 1-, 2-, and 3-site subset marginals in W.
- The upper invariant measure mu_bar of the contact process on Z^2 is
  translation- and D_4-invariant, so it satisfies every constraint row with RHS = 0.
- The embedded integer dual vector Y_INT (scaled by D_SCALE = 10000) satisfies:
      LAM_DEN * (A0^T * Y_INT)[oid] + LAM_NUM * (A1^T * Y_INT)[oid]
        >= LAM_DEN * D_SCALE * c[oid]
  for EVERY orbit oid in 0..1235, where c[oid] = sum_{s in orb oid} s_{(0,0)}.
- By weak LP duality, rho = E_{mu_bar}[sigma_0] <= 0, hence rho = 0 and
  lambda_c(Z^2) >= 3621/10000 = 0.3621.

Dependencies: Python 3.12 standard library only (no floats, no network).
Prints {"interval": ["3621/10000", "1"]} on the last line.
"""
import json

LAM_NUM = 3621
LAM_DEN = 10000
D_SCALE = 10000

WIN13 = [(x, y) for x in range(-2, 3) for y in range(-2, 3) if abs(x) + abs(y) <= 2]
INT5 = [(x, y) for x in range(-1, 2) for y in range(-1, 2) if abs(x) + abs(y) <= 1]

Y_INT = [10000000, -10000000, -273147, -10000000, 10000000, -1512228, 10000000, -10000000, 10000000, -10000000, -10000000, -10000000, 10000000, 7585527, -70988, -10000000, 10000000, 5097585, -2287814, -10000000, 10000000, 10000000, 10000000, -1018074, 10000000, -10000000, 4241385, -8761063, 10000000, 10000000, 10000000, -8075643, -10000000, 10000000, -10000000, 4169122, -10000000, 10000000, -7055931, 10000000, -10000000, -10000000, 3587202, -10000000, 10000000, -3585568, 10000000, 10000000, -10000000, -10000000, -10000000, -10000000, -9136526, -10000000, -10000000, 8703974, 10000000, -9569081, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, -10000000, -10000000, -9790227, -10000000, -10000000, 9790227, -10000000, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, -10000000, 9999455, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -9561518, 9809707, 9752355, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, 9998366, 10000000, -10000000, -10000000, -10000000, -9999455, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, -10000000, -10000000, 9999455, 10000000, 10000000, 10000000, -10000000, -10000000, -10000000, -10000000, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, -10000000, 8868688, -10000000, 10000000, -10000000, 10000000, 10000000, 2093763, 10000000, 10000000, -10000000, -10000000, -10000000, -9999455, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, -10000000, 10000000, 3205582, 10000000, -10000000, -10000000, -10000000, -9999455, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, 10000000, 10000000, -10000000, 10000000, -10000000, -10000000, 9999455, 10000000, -10000000, -10000000, -10000000, -9562063, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, -10000000, 9789138, -9788593, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, 10000000, -10000000, -10000000, 9791316, 10000000, -10000000, -9999455, -3206127, 10000000, 10000000, 10000000]


def build_lp(window, interior):
    n = len(window)
    idx_of = {p: i for i, p in enumerate(window)}
    n_states = 1 << n

    nbrs = {
        idx_of[p]: [idx_of[(p[0] + dx, p[1] + dy)] for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))]
        for p in interior
    }
    int_idx = [idx_of[p] for p in interior]

    cx = sum(x for x, y in window) / n
    cy = sum(y for x, y in window) / n
    w_shifted = [(int(round(2 * (x - cx))), int(round(2 * (y - cy)))) for x, y in window]
    ws_idx = {p: i for i, p in enumerate(w_shifted)}
    perms = []
    for sx in (1, -1):
        for sy in (1, -1):
            for sw in (False, True):
                pm = []
                for (x, y) in w_shifted:
                    tx, ty = sx * x, sy * y
                    if sw:
                        tx, ty = ty, tx
                    pm.append(ws_idx[(tx, ty)])
                perms.append(pm)

    orb_id = [-1] * n_states
    orb_reps = []
    for s in range(n_states):
        if orb_id[s] != -1:
            continue
        oid = len(orb_reps)
        orb_reps.append(s)
        for pm in perms:
            ns = 0
            for i in range(n):
                if (s >> i) & 1:
                    ns |= 1 << pm[i]
            if orb_id[ns] == -1:
                orb_id[ns] = oid

    n_orb = len(orb_reps)
    orbits = [[] for _ in range(n_orb)]
    for s, oid in enumerate(orb_id):
        orbits[oid].append(s)

    A0_rows = []
    A1_rows = []

    m_int = len(int_idx)
    n_tau = 1 << m_int

    def get_tau(s):
        t = 0
        for k, wi in enumerate(int_idx):
            if (s >> wi) & 1:
                t |= 1 << k
        return t

    stat0 = [{} for _ in range(n_tau - 1)]
    stat1 = [{} for _ in range(n_tau - 1)]
    for oid in range(n_orb):
        for s in orbits[oid]:
            t_cur = get_tau(s)
            for k, wi in enumerate(int_idx):
                si = (s >> wi) & 1
                t_new = t_cur ^ (1 << k)
                if si == 1:
                    if t_cur < n_tau - 1:
                        stat0[t_cur][oid] = stat0[t_cur].get(oid, 0) - 1
                    if t_new < n_tau - 1:
                        stat0[t_new][oid] = stat0[t_new].get(oid, 0) + 1
                else:
                    cnt = sum((s >> ni) & 1 for ni in nbrs[wi])
                    if cnt:
                        if t_cur < n_tau - 1:
                            stat1[t_cur][oid] = stat1[t_cur].get(oid, 0) - cnt
                        if t_new < n_tau - 1:
                            stat1[t_new][oid] = stat1[t_new].get(oid, 0) + cnt
    for d0, d1 in zip(stat0, stat1):
        d0 = {k: v for k, v in d0.items() if v != 0}
        d1 = {k: v for k, v in d1.items() if v != 0}
        if d0 or d1:
            A0_rows.append(d0)
            A1_rows.append(d1)

    def canon_shape(pts):
        best = None
        for sx in (1, -1):
            for sy in (1, -1):
                for sw in (False, True):
                    tr = []
                    for x, y in pts:
                        tx, ty = sx * x, sy * y
                        if sw:
                            tx, ty = ty, tx
                        tr.append((tx, ty))
                    mx = min(p[0] for p in tr)
                    my = min(p[1] for p in tr)
                    c = tuple(sorted((x - mx, y - my) for x, y in tr))
                    if best is None or c < best:
                        best = c
        return best

    by_shape = {}
    for i in range(n):
        p1 = window[i]
        by_shape.setdefault(canon_shape([p1]), []).append((i,))
        for j in range(i + 1, n):
            p2 = window[j]
            by_shape.setdefault(canon_shape([p1, p2]), []).append((i, j))
            for k in range(j + 1, n):
                p3 = window[k]
                by_shape.setdefault(canon_shape([p1, p2, p3]), []).append((i, j, k))

    for sh, grp in by_shape.items():
        if len(grp) < 2:
            continue
        t0_mask = 0
        for wi in grp[0]:
            t0_mask |= 1 << wi
        for g in grp[1:]:
            tm = 0
            for wi in g:
                tm |= 1 << wi
            d = {}
            for oid in range(n_orb):
                diff = 0
                for s in orbits[oid]:
                    diff += (1 if (s & tm) == tm else 0) - (1 if (s & t0_mask) == t0_mask else 0)
                if diff != 0:
                    d[oid] = diff
            if d:
                A0_rows.append(d)
                A1_rows.append({})

    ref = int_idx[0]
    c = [sum((s >> ref) & 1 for s in orbits[oid]) for oid in range(n_orb)]
    return n_orb, A0_rows, A1_rows, c


def main():
    n_orb, A0, A1, c = build_lp(WIN13, INT5)
    assert len(A0) == len(Y_INT), f"Expected {len(A0)} dual entries, got {len(Y_INT)}"

    lhs = [0] * n_orb
    for r, yi in enumerate(Y_INT):
        if yi == 0:
            continue
        for oid, v in A0[r].items():
            lhs[oid] += LAM_DEN * yi * v
        for oid, v in A1[r].items():
            lhs[oid] += LAM_NUM * yi * v

    rhs_scale = LAM_DEN * D_SCALE
    for oid in range(n_orb):
        assert lhs[oid] >= rhs_scale * c[oid], f"Dual feasibility violated at orbit {oid}"

    print(json.dumps({"interval": [f"{LAM_NUM}/{LAM_DEN}", "1"]}))


if __name__ == "__main__":
    main()
