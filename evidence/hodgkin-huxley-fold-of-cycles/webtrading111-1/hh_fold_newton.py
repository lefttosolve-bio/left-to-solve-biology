"""Pinpoint the Hodgkin-Huxley (1952) fold of cycles using variational equations."""

import math
from hh_fold_locate import C, G_NA, E_NA, G_K, E_K, G_L, E_L, _exprel_inv, hh_rhs


def _dexprel_inv(x: float) -> float:
    """Derivative of x / (exp(x) - 1) with respect to x."""
    if abs(x) < 1e-6:
        return -0.5 + x / 6.0 - (x ** 3) / 180.0
    ex = math.exp(x)
    em1 = math.expm1(x)
    return (em1 - x * ex) / (em1 * em1)


def hh_jacobian(state: list[float], J: float) -> list[list[float]]:
    u, m, h, n = state
    xm = (25.0 - u) / 10.0
    am = _exprel_inv(xm)
    dam_du = -0.1 * _dexprel_inv(xm)
    bm = 4.0 * math.exp(-u / 18.0)
    dbm_du = -bm / 18.0

    ah = 0.07 * math.exp(-u / 20.0)
    dah_du = -ah / 20.0
    ex_h = math.exp((30.0 - u) / 10.0)
    bh = 1.0 / (ex_h + 1.0)
    dbh_du = 0.1 * ex_h * bh * bh

    xn = (10.0 - u) / 10.0
    an = 0.1 * _exprel_inv(xn)
    dan_du = -0.01 * _dexprel_inv(xn)
    bn = 0.125 * math.exp(-u / 80.0)
    dbn_du = -bn / 80.0

    df0_du = -(G_NA * (m ** 3) * h + G_K * (n ** 4) + G_L) / C
    df0_dm = -3.0 * G_NA * (m ** 2) * h * (u - E_NA) / C
    df0_dh = -G_NA * (m ** 3) * (u - E_NA) / C
    df0_dn = -4.0 * G_K * (n ** 3) * (u - E_K) / C

    return [
        [df0_du, df0_dm, df0_dh, df0_dn],
        [dam_du * (1.0 - m) - dbm_du * m, -(am + bm), 0.0, 0.0],
        [dah_du * (1.0 - h) - dbh_du * h, 0.0, -(ah + bh), 0.0],
        [dan_du * (1.0 - n) - dbn_du * n, 0.0, 0.0, -(an + bn)],
    ]


def mat_mul(A: list[list[float]], B: list[list[float]]) -> list[list[float]]:
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def rk4_var_step(state: list[float], Phi: list[list[float]], J: float, dt: float):
    def rhs(s, P):
        fs = hh_rhs(s, J)
        DF = hh_jacobian(s, J)
        dP = mat_mul(DF, P)
        return fs, dP

    k1s, k1P = rhs(state, Phi)
    s2 = [state[i] + 0.5 * dt * k1s[i] for i in range(4)]
    P2 = [[Phi[i][j] + 0.5 * dt * k1P[i][j] for j in range(4)] for i in range(4)]
    k2s, k2P = rhs(s2, P2)

    s3 = [state[i] + 0.5 * dt * k2s[i] for i in range(4)]
    P3 = [[Phi[i][j] + 0.5 * dt * k2P[i][j] for j in range(4)] for i in range(4)]
    k3s, k3P = rhs(s3, P3)

    s4 = [state[i] + dt * k3s[i] for i in range(4)]
    P4 = [[Phi[i][j] + dt * k3P[i][j] for j in range(4)] for i in range(4)]
    k4s, k4P = rhs(s4, P4)

    s_next = [state[i] + (dt / 6.0) * (k1s[i] + 2 * k2s[i] + 2 * k3s[i] + k4s[i]) for i in range(4)]
    P_next = [
        [Phi[i][j] + (dt / 6.0) * (k1P[i][j] + 2 * k2P[i][j] + 2 * k3P[i][j] + k4P[i][j]) for j in range(4)]
        for i in range(4)
    ]
    return s_next, P_next


def det3(M: list[list[float]]) -> float:
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def poincare_map_and_dp(mhn: list[float], J: float, u_sec: float = 10.0, dt: float = 0.01):
    s = [u_sec] + mhn
    Phi = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    t = 0.0
    for _ in range(int(50.0 / dt)):
        s_next, P_next = rk4_var_step(s, Phi, J, dt)
        t_next = t + dt
        if s[0] < u_sec <= s_next[0] and t > 1.0:
            frac = (u_sec - s[0]) / (s_next[0] - s[0])
            s_cross = [s[i] + frac * (s_next[i] - s[i]) for i in range(4)]
            P_cross = [[Phi[i][j] + frac * (P_next[i][j] - Phi[i][j]) for j in range(4)] for i in range(4)]
            f_cross = hh_rhs(s_cross, J)
            # Project onto u = u_sec: DP_{ij} = P_{i+1, j+1} - (f_{i+1}/f_0) * P_{0, j+1}
            DP = [
                [P_cross[i + 1][j + 1] - (f_cross[i + 1] / f_cross[0]) * P_cross[0][j + 1] for j in range(3)]
                for i in range(3)
            ]
            return s_cross[1:], DP, t + frac * dt
        s, Phi, t = s_next, P_next, t_next
    return None, None, None


if __name__ == "__main__":
    mhn = [0.148801, 0.421542, 0.407779]
    for J in [6.30, 6.28, 6.27, 6.265, 6.261, 6.2605]:
        # Settle 5 iterates
        for _ in range(5):
            mhn_next, DP, T = poincare_map_and_dp(mhn, J)
            if mhn_next is None:
                break
            mhn = mhn_next
        if mhn_next is None:
            print(f"J={J}: lost orbit")
            break
        D_minus_I = [[DP[i][j] - (1.0 if i == j else 0.0) for j in range(3)] for i in range(3)]
        d = det3(D_minus_I)
        tr = DP[0][0] + DP[1][1] + DP[2][2]
        print(f"J={J:.4f}: T={T:.5f} ms, det(DP - I)={d:.6f}, tr(DP)={tr:.6f}")
