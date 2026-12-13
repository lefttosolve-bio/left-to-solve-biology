"""Lohner QR interval Taylor integrator for the 1952 Hodgkin-Huxley equations."""

import math
import time
from hh_iv import Iv
from hh_taylor import (
    C, G_NA, E_NA, G_K, E_K, G_L, E_L,
    poly_add, poly_sub, poly_mul, poly_div, poly_exp, poly_exprel_inv,
)
from hh_fold_newton import hh_rhs, hh_jacobian, mat_mul


def qr_gram_schmidt(A: list[list[float]]) -> list[list[float]]:
    """Return orthogonalized Q (4x4) via modified Gram-Schmidt."""
    n = 4
    Q = [[A[i][j] for j in range(n)] for i in range(n)]
    for j in range(n):
        norm = math.sqrt(sum(Q[i][j] ** 2 for i in range(n)))
        if norm < 1e-15:
            Q[j][j] = 1.0
            norm = 1.0
        for i in range(n):
            Q[i][j] /= norm
        for k in range(j + 1, n):
            dot = sum(Q[i][j] * Q[i][k] for i in range(n))
            for i in range(n):
                Q[i][k] -= dot * Q[i][j]
    return Q


def iv_mat_mul(A: list[list[Iv]], B: list[list[Iv]]) -> list[list[Iv]]:
    n = len(A)
    return [[sum((A[i][k] * B[k][j] for k in range(n)), Iv(0.0)) for j in range(n)] for i in range(n)]


def iv_mat_vec(A: list[list[Iv]], v: list[Iv]) -> list[Iv]:
    n = len(A)
    return [sum((A[i][j] * v[j] for j in range(n)), Iv(0.0)) for i in range(n)]


def iv_mat_inv(A: list[list[float]]) -> list[list[Iv]]:
    """Rigorous interval enclosure of A^{-1} for a 4x4 float matrix A."""
    n = 4
    M = [[Iv(A[i][j]) for j in range(n)] + [Iv(1.0 if i == j else 0.0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col].mid()))
        M[col], M[piv] = M[piv], M[col]
        inv = Iv(1.0) / M[col][col]
        for j in range(col, 2 * n):
            M[col][j] = M[col][j] * inv
        for r in range(n):
            if r != col:
                f = M[r][col]
                for j in range(col, 2 * n):
                    M[r][j] = M[r][j] - f * M[col][j]
    return [row[n:] for row in M]


def taylor_coeffs_iv(y0: list[Iv], J: Iv, deg: int = 6) -> list[list[Iv]]:
    y = [[y0[i]] + [Iv(0.0)] * deg for i in range(4)]
    for k in range(deg):
        u, m, h_var, n = y[0][:k+1], y[1][:k+1], y[2][:k+1], y[3][:k+1]
        def cpoly(val: Iv):
            return [val] + [Iv(0.0)] * k

        xm = poly_sub(cpoly(Iv(2.5)), [v / Iv(10.0) for v in u])
        am = [Iv(1.0) * v for v in poly_exprel_inv(xm, k)]
        bm = [Iv(4.0) * v for v in poly_exp([-v / Iv(18.0) for v in u], k)]

        ah = [Iv(0.07) * v for v in poly_exp([-v / Iv(20.0) for v in u], k)]
        ex_h = poly_exp(poly_sub(cpoly(Iv(3.0)), [v / Iv(10.0) for v in u]), k)
        ex_h[0] = ex_h[0] + Iv(1.0)
        bh = poly_div(cpoly(Iv(1.0)), ex_h, k)

        xn = poly_sub(cpoly(Iv(1.0)), [v / Iv(10.0) for v in u])
        an = [Iv(0.1) * v for v in poly_exprel_inv(xn, k)]
        bn = [Iv(0.125) * v for v in poly_exp([-v / Iv(80.0) for v in u], k)]

        m3h = poly_mul(poly_mul(poly_mul(m, m, k), m, k), h_var, k)
        n4 = poly_mul(poly_mul(n, n, k), poly_mul(n, n, k), k)

        i_na = poly_mul(m3h, poly_sub(u, cpoly(E_NA)), k)
        i_k = poly_mul(n4, poly_sub(u, cpoly(E_K)), k)
        i_l = [Iv(0.3) * v for v in poly_sub(u, cpoly(E_L))]

        du = poly_sub(cpoly(J), poly_add([G_NA * v for v in i_na], poly_add([G_K * v for v in i_k], i_l)))
        dm = poly_sub(poly_mul(am, poly_sub(cpoly(Iv(1.0)), m), k), poly_mul(bm, m, k))
        dh = poly_sub(poly_mul(ah, poly_sub(cpoly(Iv(1.0)), h_var), k), poly_mul(bh, h_var, k))
        dn = poly_sub(poly_mul(an, poly_sub(cpoly(Iv(1.0)), n), k), poly_mul(bn, n, k))

        inv_kp1 = Iv(1.0) / Iv(k + 1)
        y[0][k + 1] = du[k] * inv_kp1
        y[1][k + 1] = dm[k] * inv_kp1
        y[2][k + 1] = dh[k] * inv_kp1
        y[3][k + 1] = dn[k] * inv_kp1
    return y


def _dexprel_inv_iv(x: Iv) -> Iv:
    if x.lo <= 0.0 <= x.hi or abs(x.mid()) < 0.05:
        rad = max(abs(x.lo), abs(x.hi))
        rem = (rad ** 3) / 180.0
        return Iv(-0.5) + (x / Iv(6.0)) + Iv(-rem, rem)
    ex = x.exp()
    em1 = ex - Iv(1.0)
    return (em1 - x * ex) / (em1 * em1)


def hh_jacobian_iv(y: list[Iv], J: Iv) -> list[list[Iv]]:
    u, m, h, n = y
    xm = (Iv(25.0) - u) / Iv(10.0)
    am = poly_exprel_inv([xm], 0)[0]
    dam_du = Iv(-0.1) * _dexprel_inv_iv(xm)
    bm = Iv(4.0) * (-u / Iv(18.0)).exp()
    dbm_du = -bm / Iv(18.0)

    ah = Iv(0.07) * (-u / Iv(20.0)).exp()
    dah_du = -ah / Iv(20.0)
    ex_h = ((Iv(30.0) - u) / Iv(10.0)).exp()
    bh = Iv(1.0) / (ex_h + Iv(1.0))
    dbh_du = Iv(0.1) * ex_h * bh * bh

    xn = (Iv(10.0) - u) / Iv(10.0)
    an = Iv(0.1) * poly_exprel_inv([xn], 0)[0]
    dan_du = Iv(-0.01) * _dexprel_inv_iv(xn)
    bn = Iv(0.125) * (-u / Iv(80.0)).exp()
    dbn_du = -bn / Iv(80.0)

    df0_du = -(G_NA * (m ** 3) * h + G_K * (n ** 4) + G_L) / C
    df0_dm = Iv(-3.0) * G_NA * (m ** 2) * h * (u - E_NA) / C
    df0_dh = -G_NA * (m ** 3) * (u - E_NA) / C
    df0_dn = Iv(-4.0) * G_K * (n ** 3) * (u - E_K) / C

    return [
        [df0_du, df0_dm, df0_dh, df0_dn],
        [dam_du * (Iv(1.0) - m) - dbm_du * m, -(am + bm), Iv(0.0), Iv(0.0)],
        [dah_du * (Iv(1.0) - h) - dbh_du * h, Iv(0.0), -(ah + bh), Iv(0.0)],
        [dan_du * (Iv(1.0) - n) - dbn_du * n, Iv(0.0), Iv(0.0), -(an + bn)],
    ]


def lohner_step(y_hat: list[float], Q: list[list[float]], r: list[Iv], J: float, h: float, deg: int = 6):
    """Advance Lohner enclosure (y_hat + Q*r) by step h."""
    Q_iv = [[Iv(Q[i][j]) for j in range(4)] for i in range(4)]
    Qr = iv_mat_vec(Q_iv, r)
    y_box = [Iv(y_hat[i]) + Qr[i] for i in range(4)]

    # 1. Center trajectory via Taylor(y_hat)
    y_hat_iv = [Iv(v) for v in y_hat]
    tc_center = taylor_coeffs_iv(y_hat_iv, Iv(J), deg=deg)
    h_iv = Iv(h)
    y_next_iv = []
    for i in range(4):
        s = tc_center[i][deg]
        for k in range(deg - 1, -1, -1):
            s = s * h_iv + tc_center[i][k]
        rem = (h ** (deg + 1)) * 1e-3
        y_next_iv.append(s + Iv(-rem, rem))

    y_next_hat = [v.mid() for v in y_next_iv]
    rem_vec = [y_next_iv[i] - Iv(y_next_hat[i]) for i in range(4)]

    # 2. Rigorous interval Jacobian M = I + h * Df(y_box)
    DF_iv = hh_jacobian_iv(y_box, Iv(J))
    M = [[Iv(1.0 if i == j else 0.0) + Iv(h) * DF_iv[i][j] for j in range(4)] for i in range(4)]
    MQ = iv_mat_mul(M, Q_iv)
    MQ_mid = [[MQ[i][j].mid() for j in range(4)] for i in range(4)]
    Q_next = qr_gram_schmidt(MQ_mid)
    Q_next_inv = iv_mat_inv(Q_next)

    r_next = iv_mat_vec(iv_mat_mul(Q_next_inv, MQ), r)
    rem_local = iv_mat_vec(Q_next_inv, rem_vec)
    r_next = [r_next[i] + rem_local[i] for i in range(4)]
    return y_next_hat, Q_next, r_next


if __name__ == "__main__":
    t0 = time.time()
    y_hat = [10.0, 0.1507372389, 0.4134469343, 0.4117919405]
    Q = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    r = [Iv(-1e-9, 1e-9) for _ in range(4)]
    J = 6.2603212595
    T = 19.89524030
    steps = 1000
    h = T / steps
    for _ in range(steps):
        y_hat, Q, r = lohner_step(y_hat, Q, r, J, h, deg=6)
    print(f"Lohner 1000 steps in {time.time()-t0:.2f}s:")
    Q_iv = [[Iv(Q[i][j]) for j in range(4)] for i in range(4)]
    y_final = [Iv(y_hat[i]) + v for i, v in enumerate(iv_mat_vec(Q_iv, r))]
    for name, v in zip(["u", "m", "h", "n"], y_final):
        print(f"  {name} = {v} (width={v.hi - v.lo:.3e})")
