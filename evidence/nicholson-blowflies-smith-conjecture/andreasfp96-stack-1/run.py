"""Certified global-attractivity region inside the Smith gap for Nicholson's blowflies equation
(https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture).

Certifies global attractivity of the positive equilibrium x* = ln(q) = c + 1 for
    x'(t) = -x(t) + q * x(t - tau) * exp(-x(t - tau)),    q = exp(c + 1),  c > 1,  tau > 0,
across an explicit pairwise-interior-disjoint union S of 45 rational boxes [c0, c1] x [tau0, tau1]
lying strictly inside the open Smith gap:
    exp(-tau) < c * ln((c^2 + c)/(c^2 + 1))   AND   tau < tau_c(c) = arccos(-1/c)/sqrt(c^2 - 1),
with exact certified 2D area 108467427/100000000 = 1.08467427.

All checks use exact rational Fraction arithmetic and outward-rounded mpmath.iv intervals
(dps = 30, no floats in certification):
  1. Box disjointness and strict containment inside the open gap between LTT (2003) and tau_c(c).
  2. Uniform globally attracting positively invariant interval [m_box, M_box] for each box
     (So & Yu 1994; Rost & Wu 2007, Prop. 3.4), guaranteeing 0 < w_c(y)/y on [m_box - x*, M_box - x*].
  3. Uniform upper sector bound g_c(y) = w_c(y)/y < k_2 verified across all c in [c0, c1]
     via centered-form subdivision and exact power series with explicit remainder around y = 0.
  4. Uniform Popov-Halanay frequency positivity M_{tau,q,k2}(omega) >= eps > 0 for all
     tau in [tau0, tau1], omega >= 0 (exact Fraction tail bound for omega >= Omega and
     adaptive centered-form 2D mpmath.iv branch-and-bound on [tau0, tau1] x [0, Omega])
     (Popov & Halanay 1962; Halanay 1966, Ch. 4; Desoer & Vidyasagar 1975, Ch. V).
"""
import json
from fractions import Fraction
import mpmath as mp

mp.iv.dps = 30

FACT = [1]
for _k in range(1, 28):
    FACT.append(FACT[-1] * _k)

# Each entry: (c0, c1, tau0, tau1, m_box, M_box, k2, q_popov, Omega) as (numerator, denominator)
RAW_BOXES = [
    ((20001, 20000), (10001, 10000), (105969, 10000), (2147703, 10000), (13233, 10000), (6799, 2500), (1000103, 1000000), (880317809, 10000000000), (1, 50)),
    ((10001, 10000), (20003, 20000), (49519, 5000), (886183, 5000), (13233, 10000), (27197, 10000), (1000153, 1000000), (159846101, 2500000000), (3, 125)),
    ((20003, 20000), (5001, 5000), (94983, 10000), (307487, 2000), (827, 625), (27199, 10000), (1000203, 1000000), (643200869, 10000000000), (13, 500)),
    ((5001, 5000), (10003, 10000), (46053, 5000), (628349, 5000), (13231, 10000), (27201, 10000), (1000303, 1000000), (644278763, 10000000000), (31, 1000)),
    ((10003, 10000), (2001, 2000), (22013, 2500), (976801, 10000), (13227, 10000), (27207, 10000), (1000503, 1000000), (474187101, 10000000000), (39, 1000)),
    ((2001, 2000), (1251, 1250), (5184, 625), (385507, 5000), (13223, 10000), (5443, 2000), (1000803, 1000000), (24146743, 500000000), (47, 1000)),
    ((1251, 1250), (2503, 2500), (15649, 2000), (314041, 5000), (6609, 5000), (13613, 5000), (1001203, 1000000), (61516429, 1250000000), (57, 1000)),
    ((2503, 2500), (10017, 10000), (74191, 10000), (526113, 10000), (3303, 2500), (681, 250), (125213, 125000), (502023641, 10000000000), (33, 500)),
    ((10017, 10000), (10023, 10000), (70709, 10000), (451021, 10000), (2641, 2000), (3407, 1250), (15661, 15625), (256292303, 5000000000), (19, 250)),
    ((10023, 10000), (10031, 10000), (8461, 1250), (193513, 5000), (6597, 5000), (13639, 5000), (501553, 500000), (523987423, 10000000000), (11, 125)),
    ((10031, 10000), (10041, 10000), (12941, 2000), (20946, 625), (6591, 5000), (5461, 2000), (1004109, 1000000), (134246569, 2500000000), (1, 10)),
    ((10041, 10000), (5027, 5000), (7739, 1250), (145323, 5000), (2633, 2000), (27341, 10000), (1005413, 1000000), (551352777, 10000000000), (57, 500)),
    ((5027, 5000), (1007, 1000), (59161, 10000), (50783, 2000), (13147, 10000), (3423, 1250), (1007021, 1000000), (56729463, 1000000000), (129, 1000)),
    ((1007, 1000), (1009, 1000), (5657, 1000), (222599, 10000), (6561, 5000), (27439, 10000), (1009033, 1000000), (584405021, 10000000000), (73, 500)),
    ((1009, 1000), (2023, 2000), (27031, 5000), (195597, 10000), (1309, 1000), (6877, 2500), (31611, 31250), (60331059, 1000000000), (41, 250)),
    ((2023, 2000), (2029, 2000), (51617, 10000), (172903, 10000), (2611, 2000), (2759, 1000), (507291, 500000), (155848257, 2500000000), (23, 125)),
    ((2029, 2000), (509, 500), (49307, 10000), (3849, 250), (13013, 10000), (27687, 10000), (1629, 1600), (322185707, 5000000000), (41, 200)),
    ((509, 500), (409, 400), (47153, 10000), (5457, 400), (2591, 2000), (6953, 2500), (1022693, 1000000), (667475377, 10000000000), (229, 1000)),
    ((409, 400), (257, 250), (22467, 5000), (7563, 625), (6443, 5000), (5593, 2000), (1028299, 1000000), (360723829, 5000000000), (51, 200)),
    ((257, 250), (2069, 2000), (42761, 10000), (53881, 5000), (6403, 5000), (28147, 10000), (1034953, 1000000), (198414781, 2500000000), (71, 250)),
    ((2069, 2000), (417, 400), (4069, 1000), (95817, 10000), (12703, 10000), (28373, 10000), (1043187, 1000000), (217836287, 2500000000), (79, 250)),
    ((417, 400), (263, 250), (19313, 5000), (17073, 2000), (12581, 10000), (7161, 2500), (105303, 100000), (237901109, 2500000000), (7, 20)),
    ((263, 250), (2127, 2000), (18317, 5000), (3799, 500), (1243, 1000), (1159, 400), (1065039, 1000000), (1035697033, 10000000000), (389, 1000)),
    ((2127, 2000), (431, 400), (34667, 10000), (67487, 10000), (153, 125), (3673, 1250), (1079799, 1000000), (1123518583, 10000000000), (54, 125)),
    ((431, 400), (219, 200), (32713, 10000), (59617, 10000), (11993, 10000), (14951, 5000), (1098469, 1000000), (608216069, 5000000000), (483, 1000)),
    ((219, 200), (111, 100), (15363, 5000), (5441, 1000), (5921, 5000), (15177, 5000), (278667, 250000), (642244583, 5000000000), (523, 1000)),
    ((111, 100), (113, 100), (29303, 10000), (9783, 2000), (5767, 5000), (30967, 10000), (142069, 125000), (1362412299, 10000000000), (287, 500)),
    ((113, 100), (23, 20), (2769, 1000), (44547, 10000), (11277, 10000), (3949, 1250), (1158767, 1000000), (5713699, 40000000), (623, 1000)),
    ((23, 20), (117, 100), (26317, 10000), (5121, 1250), (2753, 2500), (3223, 1000), (590659, 500000), (1484875667, 10000000000), (67, 100)),
    ((117, 100), (119, 100), (201, 80), (18983, 5000), (5369, 5000), (32881, 10000), (120421, 100000), (766703061, 5000000000), (143, 200)),
    ((119, 100), (121, 100), (24073, 10000), (177, 50), (5229, 5000), (6709, 2000), (153431, 125000), (315042151, 2000000000), (19, 25)),
    ((121, 100), (123, 100), (23133, 10000), (4147, 1250), (10171, 10000), (34223, 10000), (1251039, 1000000), (1611373957, 10000000000), (201, 250)),
    ((123, 100), (5, 4), (4457, 2000), (31223, 10000), (9879, 10000), (17457, 5000), (637493, 500000), (1642557473, 10000000000), (847, 1000)),
    ((5, 4), (32, 25), (21513, 10000), (3587, 1250), (4669, 5000), (35977, 10000), (1311589, 1000000), (420362471, 2500000000), (91, 100)),
    ((32, 25), (131, 100), (10237, 5000), (1659, 625), (4443, 5000), (2317, 625), (1349027, 1000000), (428038947, 2500000000), (973, 1000)),
    ((131, 100), (67, 50), (19551, 10000), (12343, 5000), (2107, 2500), (38201, 10000), (1387319, 1000000), (1736160829, 10000000000), (259, 250)),
    ((67, 50), (137, 100), (4681, 2500), (1153, 500), (3983, 5000), (9841, 2500), (713243, 500000), (877176531, 5000000000), (549, 500)),
    ((137, 100), (7, 5), (719, 400), (10811, 5000), (3751, 5000), (20281, 5000), (366637, 250000), (441885709, 2500000000), (1161, 1000)),
    ((7, 5), (36, 25), (17293, 10000), (2493, 1250), (3409, 5000), (42217, 10000), (95087, 62500), (889362851, 5000000000), (311, 250)),
    ((36, 25), (37, 25), (16471, 10000), (4621, 2500), (777, 1250), (2197, 500), (1577917, 1000000), (222938239, 1250000000), (166, 125)),
    ((37, 25), (38, 25), (3933, 2500), (17201, 10000), (5627, 10000), (45733, 10000), (818087, 500000), (445756523, 2500000000), (707, 500)),
    ((38, 25), (39, 25), (1883, 1250), (16061, 10000), (5057, 10000), (47599, 10000), (84811, 50000), (88894353, 500000000), (3, 2)),
    ((39, 25), (8, 5), (2891, 2000), (7521, 5000), (451, 1000), (49541, 10000), (1758111, 1000000), (1768992159, 10000000000), (397, 250)),
    ((8, 5), (41, 25), (13897, 10000), (3531, 2500), (3991, 10000), (25781, 5000), (364381, 200000), (1756783311, 10000000000), (1677, 1000)),
    ((41, 25), (167, 100), (1673, 1250), (13493, 10000), (3657, 10000), (13283, 2500), (467759, 250000), (872889621, 5000000000), (873, 500)),
]


def iv_frac(fr: Fraction):
    return mp.iv.mpf(fr.numerator) / mp.iv.mpf(fr.denominator)


def g_and_dg_series_iv(c1_iv, y_iv, N=18):
    R = max(abs(y_iv.a), abs(y_iv.b))
    assert R <= 1.2 and c1_iv.b < 3
    s = mp.iv.mpf(0)
    ds = mp.iv.mpf(0)
    p = mp.iv.mpf(1)
    p_prev = mp.iv.mpf(1)
    for n in range(N):
        coef = (c1_iv - n) / FACT[n + 1]
        s += coef * p
        if n >= 1:
            ds += (-n) * coef * p_prev
        p_prev = p
        p *= (-y_iv)
    rem_g = (R**N / FACT[N]) / (1 - R / (N + 1))
    rem_dg = (R**(N - 1) / FACT[N - 1]) / (1 - R / N)
    return s + mp.iv.mpf([-rem_g, rem_g]), ds + mp.iv.mpf([-rem_dg, rem_dg])


def g_and_dg_iv(c1_iv, y_iv):
    if max(abs(y_iv.a), abs(y_iv.b)) <= 1:
        return g_and_dg_series_iv(c1_iv, y_iv, N=18)
    ey = mp.iv.exp(-y_iv)
    phi = (1 - ey) / y_iv
    g = (c1_iv + 1) * phi - ey
    dg = (ey * (y_iv * y_iv + (c1_iv + 1) * y_iv + (c1_iv + 1)) - (c1_iv + 1)) / (y_iv * y_iv)
    return g, dg


def cert_g_upper(c1_fr: Fraction, k2_fr: Fraction, y_lo_fr: Fraction, y_hi_fr: Fraction) -> int:
    c1_iv = iv_frac(c1_fr)
    k2_iv = iv_frac(k2_fr)
    pts = [y_lo_fr]
    if y_lo_fr < -1 < y_hi_fr:
        pts.append(Fraction(-1))
    if y_lo_fr < 1 < y_hi_fr:
        pts.append(Fraction(1))
    pts.append(y_hi_fr)
    stack = [(pts[j], pts[j + 1]) for j in range(len(pts) - 1)]
    nbox = 0
    covered = Fraction(0)
    while stack:
        a, b = stack.pop()
        mid_fr = (a + b) / 2
        r_iv = iv_frac((b - a) / 2)
        g_c, _ = g_and_dg_iv(c1_iv, iv_frac(mid_fr))
        _, dg_box = g_and_dg_iv(c1_iv, mp.iv.mpf([iv_frac(a).a, iv_frac(b).b]))
        ub = g_c.b + max(abs(dg_box.a), abs(dg_box.b)) * r_iv.b
        if ub < k2_iv.a:
            nbox += 1
            covered += (b - a)
            continue
        assert mid_fr != a and mid_fr != b
        stack.append((a, mid_fr))
        stack.append((mid_fr, b))
    assert covered == y_hi_fr - y_lo_fr
    return nbox


def cert_popov_2d(tau0_fr: Fraction, tau1_fr: Fraction, k2_fr: Fraction, q_fr: Fraction, om_fr: Fraction):
    inv_k2 = iv_frac(Fraction(1) / k2_fr)
    q_iv = iv_frac(q_fr)
    omq = iv_frac(1 - q_fr)
    stack = [(tau0_fr, tau1_fr, Fraction(0), om_fr)]
    nbox = 0
    covered = Fraction(0)
    min_lb = None
    while stack:
        t0, t1, w0, w1 = stack.pop()
        tc = (t0 + t1) / 2
        wc = (w0 + w1) / 2
        rt = iv_frac((t1 - t0) / 2)
        rw = iv_frac((w1 - w0) / 2)
        T = mp.iv.mpf([iv_frac(t0).a, iv_frac(t1).b])
        W = mp.iv.mpf([iv_frac(w0).a, iv_frac(w1).b])
        Th = W * T
        C = mp.iv.cos(Th)
        S = mp.iv.sin(Th)
        W2 = W * W
        dNt = -W * (1 + q_iv * W2) * S - omq * W2 * C
        wc_iv = iv_frac(wc)
        wc2 = wc_iv * wc_iv
        if dNt.b <= 0:
            t1_iv = iv_frac(t1)
            th1 = wc_iv * t1_iv
            N1 = (1 + wc2) * inv_k2 + (1 + q_iv * wc2) * mp.iv.cos(th1) - omq * wc_iv * mp.iv.sin(th1)
            Th1 = W * t1_iv
            C1 = mp.iv.cos(Th1)
            S1 = mp.iv.sin(Th1)
            dNw1 = 2 * W * inv_k2 + 2 * q_iv * W * C1 - t1_iv * (1 + q_iv * W2) * S1 - omq * S1 - omq * Th1 * C1
            err_w = max(abs(dNw1.a), abs(dNw1.b)) * rw.b
            lb = N1.a - err_w
            err_t = mp.mpf(0)
        else:
            tc_iv = iv_frac(tc)
            thc = wc_iv * tc_iv
            Nc = (1 + wc2) * inv_k2 + (1 + q_iv * wc2) * mp.iv.cos(thc) - omq * wc_iv * mp.iv.sin(thc)
            dNw = 2 * W * inv_k2 + 2 * q_iv * W * C - T * (1 + q_iv * W2) * S - omq * S - omq * Th * C
            err_t = max(abs(dNt.a), abs(dNt.b)) * rt.b
            err_w = max(abs(dNw.a), abs(dNw.b)) * rw.b
            lb = Nc.a - err_t - err_w
        if lb > 0:
            nbox += 1
            covered += (t1 - t0) * (w1 - w0)
            if min_lb is None or lb < min_lb:
                min_lb = lb
            continue
        if err_t > err_w:
            stack.append((t0, tc, w0, w1))
            stack.append((tc, t1, w0, w1))
        else:
            stack.append((t0, t1, w0, wc))
            stack.append((t0, t1, wc, w1))
    assert covered == (tau1_fr - tau0_fr) * om_fr
    assert min_lb is not None and min_lb > 0
    return nbox, min_lb


def verify_all():
    prev_c1 = Fraction(1)
    total_area = Fraction(0)
    tot_g_boxes = 0
    tot_pop_boxes = 0

    for idx, raw in enumerate(RAW_BOXES, 1):
        c0, c1, t0, t1, m_box, M_box, k2, q_fr, om_fr = [Fraction(n, d) for (n, d) in raw]
        assert prev_c1 <= c0 < c1 < Fraction(12, 5)
        assert 0 < t0 < t1
        assert 0 < m_box < c0 + 1 < c1 + 1 < M_box
        prev_c1 = c1

        c0_iv = iv_frac(c0)
        c1_iv = iv_frac(c1)
        m_iv = iv_frac(m_box)
        M_iv = iv_frac(M_box)

        # 1. Strict containment inside the open LTT - tau_c(c) gap
        assert mp.iv.exp(-iv_frac(t0)).b < (c0_iv * mp.iv.log(1 + (c0_iv - 1) / (c0_iv * c0_iv + 1))).a
        ang = iv_frac(t1) * mp.iv.sqrt(c1_iv * c1_iv - 1)
        assert ang.b < mp.iv.pi.a and mp.iv.cos(ang).a > (-1 / c1_iv).b

        # 2. Globally attracting positively invariant box [m_box, M_box]
        assert mp.iv.exp(c1_iv).b < M_iv.a
        assert m_iv.b < (mp.iv.exp(c0_iv + 1) * M_iv * mp.iv.exp(-M_iv)).a
        if m_box < 1:
            assert (mp.iv.exp(c0_iv + 1) * m_iv * mp.iv.exp(-m_iv)).a > (c1_iv + 1).b

        # 3. Uniform upper sector bound 0 < w_c(y)/y < k2 over c in [c0, c1]
        ng = cert_g_upper(c1, k2, m_box - (c1 + 1), M_box - (c0 + 1))

        # 4. Exact rational high-frequency tail bound for omega >= Omega
        assert 0 < q_fr < Fraction(1) / k2 < 1
        assert k2 * k2 * (1 + q_fr * q_fr * om_fr * om_fr) < 1 + om_fr * om_fr

        # 5. Adaptive 2D interval verification of Popov-Halanay numerator N(tau, omega) > 0
        npb, _min_lb = cert_popov_2d(t0, t1, k2, q_fr, om_fr)

        area_i = (c1 - c0) * (t1 - t0)
        total_area += area_i
        tot_g_boxes += ng
        tot_pop_boxes += npb

    print(
        f"Certified {len(RAW_BOXES)} pairwise-disjoint boxes in the Nicholson gap "
        f"(c in [1.00005, 1.67]): exact area = {total_area} (~ {float(total_area):.8f}), "
        f"sector_subintervals={tot_g_boxes}, popov_subboxes={tot_pop_boxes}"
    )
    print(json.dumps({"interval": [str(total_area), str(total_area)]}))


if __name__ == "__main__":
    verify_all()
