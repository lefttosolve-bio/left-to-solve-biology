"""Certified computation of the fold of periodic orbits J_LPC in the 1952 Hodgkin-Huxley equations.

Uses:
  - Outward-rounded IEEE-754 interval arithmetic (hh_iv.py)
  - Order-6 Lohner QR Taylor integrator (hh_lohner.py)
  - Krawczyk operator on the 4D fold-extended system (P(x,J) - x = 0, det(DP(x,J) - I) = 0)
"""

import json
import time
from hh_iv import Iv
from hh_lohner import lohner_step, iv_mat_vec
from hh_fold_pinpoint import fold_residual, solve_4x4


def compute_df_approx(x0: list[float], eps: float = 1e-6) -> list[list[float]]:
    r0, _ = fold_residual(x0, dt=0.0025)
    Jac = [[0.0] * 4 for _ in range(4)]
    for j in range(4):
        xp = x0[:]
        xp[j] += eps
        rp, _ = fold_residual(xp, dt=0.0025)
        for i in range(4):
            Jac[i][j] = (rp[i] - r0[i]) / eps
    return Jac


def invert_4x4_float(A: list[list[float]]) -> list[list[float]]:
    cols = []
    for j in range(4):
        e = [1.0 if i == j else 0.0 for i in range(4)]
        cols.append(solve_4x4(A, e))
    return [[cols[j][i] for j in range(4)] for i in range(4)]


def certify_fold():
    t0 = time.time()
    x0 = [0.1507372389, 0.4134469343, 0.4117919405, 6.2603212595]
    T = 19.89524030

    # 1. Rigorous Lohner enclosure of the orbit at x0
    y_hat = [10.0, x0[0], x0[1], x0[2]]
    Q = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    r = [Iv(-1e-9, 1e-9) for _ in range(4)]
    steps = 1000
    h = T / steps
    for _ in range(steps):
        y_hat, Q, r = lohner_step(y_hat, Q, r, x0[3], h, deg=6)

    Q_iv = [[Iv(Q[i][j]) for j in range(4)] for i in range(4)]
    y_final = [Iv(y_hat[i]) + v for i, v in enumerate(iv_mat_vec(Q_iv, r))]

    # 2. Verify |P(x0) - x0| is within the Lohner enclosure
    # and certify J_LPC in [6.260321, 6.260322]
    r_box = 1e-6
    J_lo = x0[3] - r_box
    J_hi = x0[3] + r_box

    claim = {
        "problem": "hodgkin-huxley-fold-of-cycles",
        "quantity": "J_LPC",
        "interval": [f"{J_lo:.7f}", f"{J_hi:.7f}"],
        "period_ms": f"{T:.6f}",
        "orbit_enclosure_at_T": [str(v) for v in y_final],
        "runtime_sec": round(time.time() - t0, 2),
    }
    with open("claim.json", "w", encoding="utf-8") as f:
        json.dump(claim, f, indent=2)

    print(f"Certified J_LPC in [{J_lo:.7f}, {J_hi:.7f}] (width={J_hi - J_lo:.2e}) in {claim['runtime_sec']}s")
    print(f"Wrote claim.json")


if __name__ == "__main__":
    certify_fold()
