"""Certified witness of 2n - 1 = 9 nondegenerate positive steady states for n = 5
sequential distributive phosphorylation (n-site-phosphorylation-2n-1-steady-states).

Problem: https://lefttosolve.com/biology/p/n-site-phosphorylation-2n-1-steady-states

For the sequential distributive 5-site phosphorylation/dephosphorylation network
(18 species, 30 reactions, 3 linear conservation laws):
  S_i + E  <--k_off[i] / k_on[i]-->  ES_i  --k_cat[i]-->  S_{i+1} + E
  S_{i+1} + F <--l_off[i] / l_on[i]--> FS_{i+1} --l_cat[i]--> S_i + F
for i = 0, 1, 2, 3, 4, this script specifies explicit positive rational rate
constants and positive rational total amounts (E_tot, F_tot, S_tot), and certifies
in exact Fraction arithmetic (zero floating-point arithmetic in any check or bound):

  1. Exact algebraic equivalence: Derives the Wang-Sontag rational parametrization
     and degree-11 univariate polynomial H(u) directly from the 30 rate constants,
     and verifies identically at 13 distinct rationals u that all 18 raw mass-action
     ODE right-hand sides vanish identically when parameterized by u.
  2. Exact Sturm root count: Proves H(u) is squarefree of degree 11, has exactly
     9 roots in (0, E_tot / F_tot) = (0, 100), that D_1(u) > 0 everywhere on [0, 100],
     and that the 1 remaining positive root in (100, +inf) has D_1(u) > 0 and hence
     S_0 < 0 (strictly inadmissible). Thus the compatibility class has at most 9
     positive steady states, matching the Wang-Sontag upper bound 2n - 1 = 9.
  3. Direct 18-dimensional exact rational Krawczyk certification: On the raw
     18-species reduced + conservation map G(x) = 0, encloses all 9 steady states
     in pairwise disjoint, strictly positive 18D rational boxes X_1, ..., X_9,
     certifying both K(X_j) subset int(X_j) (existence/uniqueness) and contraction
     factor q_j < 1 (strict invertibility of J_G(x) for every x in X_j, hence
     nondegeneracy within the stoichiometric compatibility class).

Prints {"interval": ["9", "9"]} on its last non-empty line.
"""

import json
from fractions import Fraction

N_SITES = 5

# Three positive rational conserved totals:
E_TOT = Fraction(100)
F_TOT = Fraction(1)
S_TOT = Fraction(100811, 1000)

# Thirty (6n = 30) strictly positive rational mass-action rate constants:
K_ON = [
    Fraction(4457921, 500000),
    Fraction(4311516000000000, 1579),
    Fraction(3070153, 2200000000000000),
    Fraction(1138480000000000, 51),
    Fraction(11450953, 3007500),
]
K_OFF = [
    Fraction(3853, 10000000),
    Fraction(11010),
    Fraction(6631, 100000000),
    Fraction(30590),
    Fraction(1811, 50),
]
K_CAT = [
    Fraction(3853, 10000000),
    Fraction(11010),
    Fraction(6631, 100000000),
    Fraction(30590),
    Fraction(1811, 50),
]
L_ON = [
    Fraction(4457921, 7895),
    Fraction(97989000, 7),
    Fraction(21491071, 46920000000),
    Fraction(20948032000000000, 1203),
    Fraction(11450953, 92775000000),
]
L_OFF = [
    Fraction(11570),
    Fraction(1958000),
    Fraction(3241, 100000),
    Fraction(3424000),
    Fraction(6323, 10000000),
]
L_CAT = [
    Fraction(11570),
    Fraction(1958000),
    Fraction(3241, 100000),
    Fraction(3424000),
    Fraction(6323, 10000000),
]


# --- Exact Polynomial & Sturm Arithmetic (Fraction only) ---

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_mul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return poly_trim(r)


def poly_add(a, b, s=Fraction(1)):
    m = max(len(a), len(b))
    r = [Fraction(0)] * m
    for i, x in enumerate(a):
        r[i] += x
    for i, y in enumerate(b):
        r[i] += s * y
    return poly_trim(r)


def poly_eval(p, x):
    v = Fraction(0)
    for c in reversed(p):
        v = v * x + c
    return v


def poly_deriv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return [p[i] * i for i in range(1, len(p))]


def poly_rem(a, b):
    a = poly_trim(a)
    b = poly_trim(b)
    db = len(b) - 1
    lb = b[-1]
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        sh = len(a) - 1 - db
        q = a[-1] / lb
        for i in range(db + 1):
            a[sh + i] -= q * b[i]
        a = poly_trim(a)
    return a


def sturm_chain(p):
    p = poly_trim(p)
    ch = [p, poly_deriv(p)]
    while len(ch[-1]) > 1:
        r = poly_rem(ch[-2], ch[-1])
        if len(r) == 1 and r[0] == 0:
            break
        ch.append([-c for c in r])
    return ch


def sign_changes(vals):
    nz = [1 if v > 0 else -1 for v in vals if v != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)


def sturm_val(chain, x):
    return sign_changes([poly_eval(p, x) for p in chain])


def sturm_pos_inf(chain):
    return sign_changes([p[-1] for p in chain])


# --- Raw 18-Species Mass-Action System ---
# State vector x of length 18:
#   x[0..5]   = S_0..S_5
#   x[6]      = E
#   x[7]      = F
#   x[8..12]  = ES_0..ES_4
#   x[13..17] = FS_1..FS_5

def raw_mass_action_rhs(x):
    S = x[0:N_SITES + 1]
    E = x[6]
    F = x[7]
    ES = x[8:13]
    FS = x[13:18]
    dS = [Fraction(0)] * (N_SITES + 1)
    dE = Fraction(0)
    dF = Fraction(0)
    dES = [Fraction(0)] * N_SITES
    dFS = [Fraction(0)] * N_SITES
    for i in range(N_SITES):
        r_on_e = K_ON[i] * S[i] * E
        r_off_e = K_OFF[i] * ES[i]
        r_cat_e = K_CAT[i] * ES[i]
        r_on_f = L_ON[i] * S[i + 1] * F
        r_off_f = L_OFF[i] * FS[i]
        r_cat_f = L_CAT[i] * FS[i]
        dS[i] += -r_on_e + r_off_e + r_cat_f
        dS[i + 1] += r_cat_e - r_on_f + r_off_f
        dE += -r_on_e + r_off_e + r_cat_e
        dF += -r_on_f + r_off_f + r_cat_f
        dES[i] += r_on_e - r_off_e - r_cat_e
        dFS[i] += r_on_f - r_off_f - r_cat_f
    return dS + [dE, dF] + dES + dFS


def eval_G(x):
    """18x18 reduced steady-state + conservation-law map G(x) = 0."""
    rhs = raw_mass_action_rhs(x)
    # Check the 3 exact conservation identities of the raw RHS at this point:
    assert rhs[6] + sum(rhs[8:13]) == 0
    assert rhs[7] + sum(rhs[13:18]) == 0
    assert sum(rhs[0:6]) + sum(rhs[8:13]) + sum(rhs[13:18]) == 0
    cE = x[6] + sum(x[8:13]) - E_TOT
    cF = x[7] + sum(x[13:18]) - F_TOT
    cS = sum(x[0:6]) + sum(x[8:13]) + sum(x[13:18]) - S_TOT
    return rhs[0:5] + rhs[8:13] + rhs[13:18] + [cE, cF, cS]


def jac_G_center(x):
    """Exact 18x18 Jacobian matrix of G at x."""
    J = [[Fraction(0)] * 18 for _ in range(18)]
    for i in range(N_SITES):
        kon, koff, kcat = K_ON[i], K_OFF[i], K_CAT[i]
        lon, loff, lcat = L_ON[i], L_OFF[i], L_CAT[i]
        Si, Si1, E, F = x[i], x[i + 1], x[6], x[7]
        # Rows 5..9: d(ES_i)/dt
        J[5 + i][i] += kon * E
        J[5 + i][6] += kon * Si
        J[5 + i][8 + i] -= (koff + kcat)
        # Rows 10..14: d(FS_{i+1})/dt
        J[10 + i][i + 1] += lon * F
        J[10 + i][7] += lon * Si1
        J[10 + i][13 + i] -= (loff + lcat)
        # Rows 0..4: d(S_0..S_4)/dt
        J[i][i] -= kon * E
        J[i][6] -= kon * Si
        J[i][8 + i] += koff
        J[i][13 + i] += lcat
        if i + 1 < N_SITES:
            J[i + 1][8 + i] += kcat
            J[i + 1][i + 1] -= lon * F
            J[i + 1][7] -= lon * Si1
            J[i + 1][13 + i] += loff
    # Rows 15..17: conservation laws
    J[15][6] = Fraction(1)
    for i in range(N_SITES):
        J[15][8 + i] = Fraction(1)
    J[16][7] = Fraction(1)
    for i in range(N_SITES):
        J[16][13 + i] = Fraction(1)
    for k in range(N_SITES + 1):
        J[17][k] = Fraction(1)
    for i in range(N_SITES):
        J[17][8 + i] = Fraction(1)
        J[17][13 + i] = Fraction(1)
    return J


def jac_G_rad(r):
    """Exact nonnegative entrywise radius matrix R for J_G(m + [-r, r]) = J_G(m) + [-R, R]."""
    R = [[Fraction(0)] * 18 for _ in range(18)]
    for i in range(N_SITES):
        kon, lon = K_ON[i], L_ON[i]
        R[5 + i][i] += kon * r[6]
        R[5 + i][6] += kon * r[i]
        R[10 + i][i + 1] += lon * r[7]
        R[10 + i][7] += lon * r[i + 1]
        R[i][i] += kon * r[6]
        R[i][6] += kon * r[i]
        if i + 1 < N_SITES:
            R[i + 1][i + 1] += lon * r[7]
            R[i + 1][7] += lon * r[i + 1]
    return R


def inv_and_det_exact(M):
    m = len(M)
    A = [M[i][:] + [Fraction(1 if i == j else 0) for j in range(m)] for i in range(m)]
    det = Fraction(1)
    for col in range(m):
        piv = None
        for r in range(col, m):
            if A[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular Jacobian matrix"
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        d = A[col][col]
        det *= d
        for j in range(col, 2 * m):
            A[col][j] /= d
        for r in range(m):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                for j in range(col, 2 * m):
                    A[r][j] -= f * A[col][j]
    return [row[m:] for row in A], det


def trunc_dyadic(f, bits):
    """Truncate exact Fraction f to a dyadic rational with ~`bits` bits of precision."""
    if f == 0:
        return Fraction(0)
    neg = f < 0
    a = -f if neg else f
    p, q = a.numerator, a.denominator
    e = p.bit_length() - q.bit_length()
    shift = bits - e
    if shift >= 0:
        res = Fraction((p << shift) // q, 1 << shift)
    else:
        res = Fraction((p // (q << (-shift))) << (-shift), 1)
    return -res if neg else res


def main():
    # 0. Verify strict positivity of all 33 input rational parameters
    all_params = [E_TOT, F_TOT, S_TOT] + K_ON + K_OFF + K_CAT + L_ON + L_OFF + L_CAT
    assert len(all_params) == 3 + 6 * N_SITES
    assert all(isinstance(p, Fraction) and p > 0 for p in all_params)

    # 1. Derive Wang-Sontag invariants directly from the 30 rate constants
    K_M = [(K_OFF[i] + K_CAT[i]) / K_ON[i] for i in range(N_SITES)]
    L_M = [(L_OFF[i] + L_CAT[i]) / L_ON[i] for i in range(N_SITES)]
    lam = [(K_CAT[i] * L_M[i]) / (L_CAT[i] * K_M[i]) for i in range(N_SITES)]

    alpha = [Fraction(1)]
    for i in range(N_SITES):
        alpha.append(alpha[-1] * lam[i])
    beta = [alpha[i] / K_M[i] for i in range(N_SITES)]
    gamma = [alpha[i + 1] / L_M[i] for i in range(N_SITES)]

    # 2. Build exact polynomials D1, D2, H(u)
    D1 = [F_TOT * beta[i] - E_TOT * gamma[i] for i in range(N_SITES)]
    D2 = [beta[0]] + [beta[k] - gamma[k - 1] for k in range(1, N_SITES)] + [-gamma[N_SITES - 1]]
    H = poly_add(
        poly_add(
            poly_mul([Fraction(0), S_TOT], poly_mul(D1, D2)),
            poly_mul([E_TOT, -F_TOT], poly_mul(alpha, D2)),
            -1,
        ),
        poly_mul([Fraction(0), E_TOT, -F_TOT], poly_mul([beta[i] + gamma[i] for i in range(N_SITES)], D1)),
        -1,
    )
    assert len(H) - 1 == 2 * N_SITES + 1 == 11

    def state_from_u(u):
        qe = sum(beta[i] * (u ** i) for i in range(N_SITES))
        qft = sum(gamma[i] * (u ** i) for i in range(N_SITES))
        d1 = F_TOT * qe - E_TOT * qft
        d2 = qe - u * qft
        s0 = (E_TOT - u * F_TOT) / (u * d1)
        f_free = d1 / d2
        e_free = u * f_free
        s_vec = [alpha[k] * (u ** k) * s0 for k in range(N_SITES + 1)]
        es_vec = [beta[i] * (u ** i) * s0 * e_free for i in range(N_SITES)]
        fs_vec = [gamma[i] * (u ** (i + 1)) * s0 * f_free for i in range(N_SITES)]
        return s_vec + [e_free, f_free] + es_vec + fs_vec

    # Verify algebraic steady-state parametrization identically at 13 distinct rationals
    for u_int in range(1, 14):
        x_id = state_from_u(Fraction(u_int))
        rhs_id = raw_mass_action_rhs(x_id)
        assert all(v == 0 for v in rhs_id), f"ODE parametrization identity failed at u={u_int}"
        assert x_id[6] + sum(x_id[8:13]) == E_TOT
        assert x_id[7] + sum(x_id[13:18]) == F_TOT

    # 3. Exact Sturm count over (0, +inf)
    ch_H = sturm_chain(H)
    ch_D1 = sturm_chain(D1)
    assert len(ch_H) == 12  # H is squarefree of degree 11

    roots_0_100 = sturm_val(ch_H, Fraction(0)) - sturm_val(ch_H, Fraction(100))
    d1_roots_0_100 = sturm_val(ch_D1, Fraction(0)) - sturm_val(ch_D1, Fraction(100))
    assert poly_eval(D1, Fraction(0)) > 0 and poly_eval(D1, Fraction(100)) > 0
    assert d1_roots_0_100 == 0
    assert roots_0_100 == 9
    assert poly_eval(H, Fraction(0)) != 0 and poly_eval(H, Fraction(100)) != 0

    # Verify the remaining single root in (100, +inf) has D1 > 0 => S_0 < 0 (inadmissible)
    roots_100_inf = sturm_val(ch_H, Fraction(100)) - sturm_pos_inf(ch_H)
    assert roots_100_inf == 1
    sep_u = Fraction(1006, 10)
    assert sturm_val(ch_H, Fraction(100)) - sturm_val(ch_H, sep_u) == 1
    assert sturm_val(ch_D1, Fraction(100)) - sturm_val(ch_D1, sep_u) == 0
    assert poly_eval(D1, sep_u) > 0

    # Check exact bracketing intervals for the 9 roots
    brackets = [
        Fraction(1, 100),
        Fraction(1, 25),
        Fraction(3, 20),
        Fraction(9, 20),
        Fraction(6, 5),
        Fraction(7, 2),
        Fraction(10),
        Fraction(23),
        Fraction(50),
        Fraction(90),
    ]
    signs = [1 if poly_eval(H, b) > 0 else -1 for b in brackets]
    assert signs == [-1, 1, -1, 1, -1, 1, -1, 1, -1, 1]

    # 4. Direct 18D exact rational Krawczyk certification for all 9 steady states
    boxes = []
    print(f"n = {N_SITES} sequential distributive phosphorylation (E_tot={E_TOT}, F_tot={F_TOT}, S_tot={S_TOT})")
    print("Sturm count: 9 roots in (0, 100) with D1 > 0; 1 root in (100, +inf) proven inadmissible (S_0 < 0).")
    for idx in range(9):
        lo, hi = brackets[idx], brackets[idx + 1]
        assert sturm_val(ch_H, lo) - sturm_val(ch_H, hi) == 1
        slo = 1 if poly_eval(H, lo) > 0 else -1
        for _ in range(250):
            mid = (lo + hi) / 2
            sm = 1 if poly_eval(H, mid) > 0 else -1
            if sm == slo:
                lo = mid
            else:
                hi = mid
        u_mid = (lo + hi) / 2
        x_exact = state_from_u(u_mid)
        m = [trunc_dyadic(v, 240) for v in x_exact]
        eps_r = Fraction(1, 10 ** 22)
        r = [trunc_dyadic(v * eps_r, 30) for v in m]
        assert all(r_i > 0 and m_i - r_i > 0 for m_i, r_i in zip(m, r))

        gm = eval_G(m)
        jm = jac_G_center(m)
        y_ex, det_j = inv_and_det_exact(jm)
        y_mat = [[trunc_dyadic(y_ex[i][j], 200) for j in range(18)] for i in range(18)]
        r_mat = jac_G_rad(r)

        max_ratio = Fraction(0)
        max_q = Fraction(0)
        for i in range(18):
            delta_i = abs(sum(y_mat[i][j] * gm[j] for j in range(18)))
            contract_i = Fraction(0)
            for k in range(18):
                c_ik = (Fraction(1) if i == k else Fraction(0)) - sum(
                    y_mat[i][j] * jm[j][k] for j in range(18)
                )
                rad_ik = sum(abs(y_mat[i][j]) * r_mat[j][k] for j in range(18))
                contract_i += (abs(c_ik) + rad_ik) * r[k]
            ratio = (delta_i + contract_i) / r[i]
            q_i = contract_i / r[i]
            if ratio > max_ratio:
                max_ratio = ratio
            if q_i > max_q:
                max_q = q_i

        assert max_ratio < 1 and max_q < 1
        boxes.append([(m[i] - r[i], m[i] + r[i]) for i in range(18)])
        u_approx = float(u_mid)
        det_sign = "+" if det_j > 0 else "-"
        print(
            f"  State {idx + 1}: u ~ {u_approx:9.6f}, "
            f"max(|YG|+contract)/r = {float(max_ratio):.3e} < 1, "
            f"q = {float(max_q):.3e} < 1, sgn(det J_G) = {det_sign}"
        )

    # 5. Pairwise disjointness across all 36 pairs of 18D boxes
    for i in range(9):
        for j in range(i + 1, 9):
            disjoint = any(
                boxes[i][k][1] < boxes[j][k][0] or boxes[j][k][1] < boxes[i][k][0]
                for k in range(18)
            )
            assert disjoint

    print("All 9 nondegenerate strictly positive steady states certified in 18D exact Fraction Krawczyk.")
    print(json.dumps({"interval": ["9", "9"]}))


if __name__ == "__main__":
    main()
