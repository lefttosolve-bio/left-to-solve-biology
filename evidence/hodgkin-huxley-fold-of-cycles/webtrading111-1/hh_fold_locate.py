"""Numerical locator for the Hodgkin-Huxley (1952) fold of periodic orbits near J=6.260321."""

import math

C = 1.0
G_NA, E_NA = 120.0, 115.0
G_K, E_K = 36.0, -12.0
G_L, E_L = 0.3, 10.613


def _exprel_inv(x: float) -> float:
    """Compute x / (exp(x) - 1) accurately near x = 0."""
    if abs(x) < 1e-7:
        return 1.0 - 0.5 * x + (x * x) / 12.0
    return x / math.expm1(x)


def hh_rhs(state: list[float], J: float) -> list[float]:
    u, m, h, n = state
    am = 0.1 * 10.0 * _exprel_inv((25.0 - u) / 10.0)
    bm = 4.0 * math.exp(-u / 18.0)
    ah = 0.07 * math.exp(-u / 20.0)
    bh = 1.0 / (math.exp((30.0 - u) / 10.0) + 1.0)
    an = 0.01 * 10.0 * _exprel_inv((10.0 - u) / 10.0)
    bn = 0.125 * math.exp(-u / 80.0)

    du = (J - G_NA * (m ** 3) * h * (u - E_NA) - G_K * (n ** 4) * (u - E_K) - G_L * (u - E_L)) / C
    dm = am * (1.0 - m) - bm * m
    dh = ah * (1.0 - h) - bh * h
    dn = an * (1.0 - n) - bn * n
    return [du, dm, dh, dn]


def rk4_step(state: list[float], J: float, dt: float) -> list[float]:
    k1 = hh_rhs(state, J)
    k2 = hh_rhs([state[i] + 0.5 * dt * k1[i] for i in range(4)], J)
    k3 = hh_rhs([state[i] + 0.5 * dt * k2[i] for i in range(4)], J)
    k4 = hh_rhs([state[i] + dt * k3[i] for i in range(4)], J)
    return [state[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(4)]


def integrate_to_section(state: list[float], J: float, u_sec: float = 10.0, dt: float = 0.005, max_t: float = 50.0):
    """Integrate until upward crossing of u = u_sec, returning (crossing_state, period)."""
    t = 0.0
    s = state[:]
    steps = int(max_t / dt)
    for _ in range(steps):
        s_next = rk4_step(s, J, dt)
        t_next = t + dt
        if s[0] < u_sec <= s_next[0] and t > 1.0:
            # Linear interpolation for crossing
            frac = (u_sec - s[0]) / (s_next[0] - s[0])
            s_cross = [s[i] + frac * (s_next[i] - s[i]) for i in range(4)]
            return s_cross, t + frac * dt
        s, t = s_next, t_next
    return None, None


if __name__ == "__main__":
    # Start near firing orbit at J = 6.3 (just above fold) and settle onto limit cycle
    J = 6.3
    s = [10.0, 0.2, 0.4, 0.4]
    for _ in range(15):
        s, T = integrate_to_section(s, J)
        if s is None:
            print("Failed to cross section")
            break
    if s is not None:
        print(f"J={J}: settled on periodic orbit, T={T:.6f} ms, state={[round(v, 6) for v in s]}")
