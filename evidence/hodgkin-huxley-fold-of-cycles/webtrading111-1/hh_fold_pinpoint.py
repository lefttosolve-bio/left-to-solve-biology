"""Pinpoint the Hodgkin-Huxley (1952) fold of cycles to high precision."""

from hh_fold_newton import poincare_map_and_dp, det3


def fold_residual(x: list[float], dt: float = 0.005) -> tuple[list[float], float]:
    """x = [m, h, n, J]. Returns (4-vector residual, T)."""
    mhn, J = x[:3], x[3]
    p_mhn, DP, T = poincare_map_and_dp(mhn, J, dt=dt)
    if p_mhn is None:
        raise RuntimeError(f"Lost orbit at J={J}")
    D_minus_I = [[DP[i][j] - (1.0 if i == j else 0.0) for j in range(3)] for i in range(3)]
    res = [p_mhn[0] - mhn[0], p_mhn[1] - mhn[1], p_mhn[2] - mhn[2], det3(D_minus_I)]
    return res, T


def solve_4x4(A: list[list[float]], b: list[float]) -> list[float]:
    M = [A[i][:] + [b[i]] for i in range(4)]
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        inv = 1.0 / M[col][col]
        for j in range(col, 5):
            M[col][j] *= inv
        for r in range(4):
            if r != col and M[r][col] != 0.0:
                f = M[r][col]
                for j in range(col, 5):
                    M[r][j] -= f * M[col][j]
    return [M[i][4] for i in range(4)]


if __name__ == "__main__":
    # Initial guess from J=6.2605
    x = [0.1488, 0.4215, 0.4078, 6.2604]
    eps = 1e-6
    for it in range(12):
        r, T = fold_residual(x, dt=0.0025)
        norm = max(abs(v) for v in r)
        print(f"iter {it}: J={x[3]:.9f}, T={T:.7f}, |res|={norm:.3e}")
        if norm < 1e-11:
            break
        # Finite-difference Jacobian of fold_residual
        Jac = [[0.0] * 4 for _ in range(4)]
        for j in range(4):
            xp = x[:]
            xp[j] += eps
            rp, _ = fold_residual(xp, dt=0.0025)
            for i in range(4):
                Jac[i][j] = (rp[i] - r[i]) / eps
        dx = solve_4x4(Jac, [-v for v in r])
        # Damped step
        alpha = 1.0
        while alpha > 0.05:
            try:
                x_new = [x[i] + alpha * dx[i] for i in range(4)]
                r_new, _ = fold_residual(x_new, dt=0.0025)
                if max(abs(v) for v in r_new) < norm or norm > 1e-3:
                    x = x_new
                    break
            except RuntimeError:
                pass
            alpha *= 0.5
        else:
            x = [x[i] + 0.1 * dx[i] for i in range(4)]
    print(f"Final: m={x[0]:.10f}, h={x[1]:.10f}, n={x[2]:.10f}, J_LPC={x[3]:.10f}, T={T:.8f}")
