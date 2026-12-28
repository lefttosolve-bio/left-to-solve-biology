# Certified Bounds for Quaternary Edit-Metric Codes: `120 <= E_4(6, 3) <= A_4(6, 3) <= 170`

## Result Summary

For the quaternary fixed-length edit-metric code problem (`dna-edit-distance-codes-short`), where `E_4(n, d)` denotes the maximum size of a subset `C` of `{0, 1, 2, 3}^n` with minimum unit-cost Levenshtein edit distance `d_L(x, y) >= d` (insertions, deletions, and substitutions each cost `1`), this submission certifies a new upper bound for the cell **`(n, d) = (6, 3)`**:

$$120 \le E_4(6, 3) \le A_4(6, 3) \le 170.$$

### Comparison Against Prior Bounds

| Source | Cell | Certified / Reported Bounds | Improvement |
|---|---|---|---|
| `problems/dna-edit-distance-codes-short.json` & live `abrahamyeung.com/edit-codes` | `E_4(6, 3)` | `[120, 176]` | Upper bound `-6` |
| Litjens–Polak–Schrijver (2017), *Des. Codes Cryptogr.* 84:87–100 | `A_4(6, 3)` | `<= 176` | Upper bound `-6` |
| Open PR #459 | `E_4(6, 3)` | `<= 172` | Upper bound `-2` |
| Open PR #470 | `E_4(6, 3)` | `[120, 171]` | Upper bound `-1` (strict) |
| **This submission (`marko-vasic-1`)** | **`E_4(6, 3)`** | **`[120, 170]`** | **New record for both `E_4(6, 3)` and `A_4(6, 3)`** |

Because substitutions alone are valid unit-cost edits, `d_L(x, y) <= d_H(x, y)` for all equal-length words `x, y`, so every `E_4(6, 3)` code is also an `A_4(6, 3)` Hamming code. Our upper bound proves `A_4(6, 3) <= 170` directly, implying `E_4(6, 3) <= 170`.

---

## Proof Overview (Non-Circular 19-Certificate Exact-Integer DAG)

### 1. Lower Bound (`E_4(6, 3) >= 120`)
`run.py` embeds the 120-word `V_4`-invariant quaternary code from `abrahamyeung.com/edit-codes` and independently checks all `C(120, 2) = 7,140` unordered pairs with an exact unit-cost Levenshtein dynamic program (`min d_L = 3`, distance histogram `{3: 1884, 4: 2574, 5: 2140, 6: 542}`).

### 2. Upper Bound (`A_4(6, 3) <= 170`)
Assume for contradiction that a quaternary code `C` of length `6`, minimum Hamming distance `d_H >= 3`, and size `M = 171` exists. Identify `{0, 1, 2, 3}` with the Klein four-group `Z_2^2` (bitwise XOR) with real characters `chi_u(x) = (-1)^<u, x>`. Shifting `C` by `c = XOR_{x in C} x` (which preserves Hamming distance) ensures `XOR_{x in C} x = 000000`, so every Walsh–Hadamard coefficient satisfies `hat{1}_C(u) = 171 - 2 * sum_{x in C} <u, x> == 171 == -1 (mod 4)`. Let `B_k = sum_{|u|=k} hat{1}_C(u)^2` and `E = sum_{|S|=3} E_S`, where each 3-coordinate projection satisfies `V_S = 64 * sum_z m_{S,z}^2 - M^2 = v_3 + 128 * E_S` (`v_3 = 43 * 21 = 903`, `E_S >= 0` integer).

1. **Certificate 1 (`LPS171_maxB6`) & 2-Adic Mixed-Difference Theorem => `Q_C(u) = -1` identically (`B_6 = 729`)**:
   - Reconstructing the exact integer `S_4 wr S_6` 4-point SDP blocks (Litjens–Polak–Schrijver 2017; 1,125 orbits, 189 blocks) together with exact integer constant-`M` degree-consistency equalities and exact integer degree-4 Walsh–Hadamard and fiber-moment cuts, Certificate 1 proves **`B_6(C) <= 1351.8714 < 1377`**.
   - **2-Adic Mixed-Difference Theorem**: For `u in {1, 2, 3}^6`, write `Q_C(u) = hat{1}_C(u)` and `R(u) = Q_C(u) + 1 == 0 (mod 4)`. For every subset `S subset {0..5}` of size `s` and choices `a_i != b_i in {1, 2, 3}`, the mixed difference `Delta_S R` satisfies `2^s | Delta_S R` because `chi_{a_i}(x_i) - chi_{b_i}(x_i) in {0, +2, -2}`. If `R` is not identically zero, let `r >= 2` be the largest integer with `2^r | R` everywhere (`r <= 7` since `|R(u)| <= 172 < 256`). Then `f(u) = (R(u) / 2^r) mod 2` is a nonzero function `{1, 2, 3}^6 -> F_2` satisfying `Delta_S f = 0` for all `|S| = r + 1`. By induction on `(n, r)`, any such nonzero function on `{1, 2, 3}^n` has `|supp(f)| >= 3^{max(0, n - r)}` (if `f` is independent of coord `i`, `|supp(f)| = 3 |supp(f_1)| >= 3 * 3^{(n-1)-r}`; otherwise `f_1 != f_2` gives `g = f_1 XOR f_2` nonzero with `Delta_{S'} g = 0` for `|S'| = r`, so `|supp(f)| >= |supp(f_1 XOR f_2)| >= 3^{(n-1)-(r-1)} = 3^{n-r}`). On `supp(f)`, `|R(u)| >= 2^r` implies `Q_C(u)^2 - 1 >= 2^r(2^r - 2)`, whence `B_6(C) >= 729 + 3^{max(0, 6-r)} * 2^r(2^r - 2) >= 729 + 81 * 8 = 1,377` for all `r in {2..7}` — contradicting Certificate 1. Therefore **`Q_C(u) = -1` for all 729 weight-6 characters (`B_6 = 729`)**.
   - **Elementary `B_1 >= 258`**: Combining the exact Krawtchouk identity `6 B_1 + 3 B_2 + B_3 + B_6 = 171(1792 - 1710) = 14,022`, `10 B_1 + 4 B_2 + B_3 = 20 * 903 + 128 E = 18,060 + 128 E`, and odd-`M` parity `B_3 >= C(6, 3) * 3^3 = 540` gives `6 B_1 = 3(18,060 + 128 E) - 4(14,022 - 729) + B_3 = 1,008 + 384 E + B_3 >= 1,548`, so **`B_1 >= 258`**.

2. **Certificate 2 (`LPS171_max128E`) => `E(C) <= 8` and `32 <= m_{i, a} <= 48`**:
   - Certificate 2 proves **`128 * E(C) <= 1104.3384 < 1152 = 128 * 9`**, hence integer **`E(C) <= 8`**.
   - Since every 3-coordinate fiber has `m_{S,z} <= A_4(3, 3) = 4` and `2 E_S = sum_z (m_{S,z} - 2)(m_{S,z} - 3)`, any 1-coordinate slice `m_{i,a} >= 49` (exceeding `3 * 16`) or `m_{i,a} <= 31` (below `2 * 16`) forces `E_S >= 1` on all `C(5, 2) = 10` triples `S` containing `i`, yielding `E >= 10 > 8`. Thus **`32 <= m_{i, a} <= 48`** for all `i, a`, and total codeword weight satisfies `sum_{w=1}^6 w N_w = 6 * 171 - sum_{i=0}^5 m_{i,0} in [738, 834]`.

3. **Certificate 3 (`LPS170_maxB6`) => `000000 not in C`**:
   - Certificate 3 proves **`B_6(C') <= 2833.7119 < 2916`** for every 170-word `d_H >= 3` code `C'`. If `000000 in C`, then `C' = C \ {000000}` would have `|C'| = 170` and `Q_{C'}(u) = -2` identically, forcing `B_6(C') = 729 * 4 = 2916`, contradiction. Hence **`000000 not in C`**.

4. **Exact Integer Elementary Profile Filter (`109 -> 18` Survivors)**:
   - Because `Q_C(u) = -1` identically, at every coordinate `i in {0..5}` the four length-5 slice transforms satisfy `S_{i,1}(v) = S_{i,2}(v) = S_{i,3}(v) = S_{i,0}(v) + 1` for all `v in {1, 2, 3}^5`. In particular, `m_{i,0}` has opposite parity to `m_{i,1}, m_{i,2}, m_{i,3}` (`109` unordered profiles in `[32, 48]`), and `R_same - R_0 = 243 + 2 * sum_v S_{i,0}(v)`. Combining the exact `n = 5` identity `3 U_a + W_a + R_a = 6 m_a(64 - m_a)`, the exact Johnson bounds `n_1 <= 1, n_2 <= 7, n_3 <= 30`, and `10 e_i + 40 sum_a w_a + 128 sum_a E_{i,a} <= 10,054` eliminates `91` of the `109` profiles in exact integer arithmetic, leaving **`18` profiles**.

5. **Certificates 4–19 (`{id} x (S_3 wr S_5)` 4-Slice Exact-Integer Terwilliger SDP, Rounds 1–3)**:
   - Applying the exact diagonal congruence `d(i) = sqrt(C(5 - a' - 2k', i - a' - k') * 3^{i - a'})` and clearing denominators by `lcm(osize) = 116,640` converts all `12` Gijswijt–Schrijver–Tanaka 4-slice PSD blocks (830 orbit variables), all `Q_C(u) = -1` kernel equations, and all linear cuts (slice row sums, `u_0` mod-4 character cuts, per-slice projection/parity cuts, and `10 e_0 + 4 sum_a (4 U_a + W_a)` bounds) into **100% exact integers with zero square roots**.
   - **Round 1 (Certs 4–14)**: Eliminates `11` profiles under `B_1 >= 258, sum w N_w in [738, 834]`, leaving `7` profiles and dynamically deriving **`B_1 <= 450`** and **`sum w N_w in [756, 792]`**.
   - **Round 2 (Certs 15–18)**: Eliminates `4` more profiles, leaving only `{(39, 44, 44, 44), (42, 43, 43, 43), (45, 42, 42, 42)}`, which satisfy `e_i + 8 m_{i,0} <= 387` and `e_i + 24 m_{i,0} >= 1011` (`8 sum w N_w - B_1 >= 5886` and `B_1 - 24 sum w N_w >= -18558`).
   - **Round 3 (Cert 19)**: Eliminates `(39, 44, 44, 44)` directly.
   - **Final Contradiction**: Every coordinate `i in {0..5}` must belong to `{(42, 43, 43, 43), (45, 42, 42, 42)}`, forcing `e_i in {3, 27}` and hence **`B_1 = sum_{i=0}^5 e_i <= 6 * 27 = 162 < 258`** — contradiction. Therefore `A_4(6, 3) <= 170` and `E_4(6, 3) <= 170`.

---

## Exact-Integer Verification & Zero-Float Error Analysis

`run.py` uses **only the Python standard library** (zero `numpy`, zero `mpmath`, zero `pickle`, zero floating-point arithmetic in any verification step):

- **Algebraic PSD certification**: Each dual PSD block is unpacked from deterministic `struct` + `zlib` + `base64` binary records as an exact integer matrix `L_k` and integer row bit-shifts `rs`, forming `P_k[r, c] = L_k[r, c] << rs[r]` and exact integer Gram matrix `G_k = P_k P_k^T`. Because `v^T (P_k P_k^T) v = ||P_k^T v||_2^2 >= 0` identically, PSD-ness holds algebraically with zero eigenvalue error.
- **Exact dyadic multipliers**: Every dual inequality multiplier `lam_i = m_i * 2^{e_i}` is strictly checked `m_i >= 0`, and all blocks, cuts, and equalities are shifted to a single common integer power-of-two scale `D_scale = 2^{-E_base}`.
- **Rigorous residual absorption**: Any positive residual coefficient on primal variables is absorbed in exact integers using `sum_{|o|=s} z_o = C(M, s)` (LPS4) or `0 <= y_{vi} <= U_raw[vi]` (`m_a` on diagonal, `m_a * m_b` off-diagonal for 4-slice).
- **Exact final assertions**: Every certificate ends with an exact Python arbitrary-precision integer comparison (`rhs_int < D_scale * target_int` for Certs 1–3; `strict_int < 0` for Certs 4–19). Floating-point division is used exclusively for formatting human-readable diagnostic margins to `stderr`.

### Certificate Summary (All 19 Strictly Certified in Exact Integer Arithmetic)

| # | Tag | Certified Exact Bound | Residual Penalty |
|---:|---|---:|---:|
| 1 | `LPS171_maxB6` | `B_6 <= 1351.8714 < 1377` | `1.74e+00` |
| 2 | `LPS171_max128E` | `128*E <= 1104.3384 < 1152` (`E <= 8`) | `2.22e+01` |
| 3 | `LPS170_maxB6` | `B_6(170) <= 2833.7119 < 2916` | `7.79e+00` |
| 4 | `R1_(48, 39, 41, 43)` | `-1.4209e-01 < 0` | `1.1e-05` |
| 5 | `R1_(48, 41, 41, 41)` | `-1.3069e-02 < 0` | `2.0e-05` |
| 6 | `R1_(38, 43, 45, 45)` | `-2.7737e-02 < 0` | `4.0e-05` |
| 7 | `R1_(39, 42, 44, 46)` | `-1.4662e-01 < 0` | `3.5e-05` |
| 8 | `R1_(47, 40, 42, 42)` | `-6.5302e-03 < 0` | `3.0e-05` |
| 9 | `R1_(46, 39, 43, 43)` | `-1.4338e-03 < 0` | `2.9e-05` |
| 10 | `R1_(40, 41, 45, 45)` | `-4.7702e-03 < 0` | `3.3e-05` |
| 11 | `R1_(46, 41, 41, 43)` | `-1.4144e-03 < 0` | `4.9e-05` |
| 12 | `R1_(45, 40, 42, 44)` | `-7.1817e-02 < 0` | `7.4e-06` |
| 13 | `R1_(40, 43, 43, 45)` | `-1.5752e-03 < 0` | `1.1e-05` |
| 14 | `R1_(42, 41, 43, 45)` | `-7.5198e-02 < 0` | `4.3e-05` |
| 15 | `R2_(43, 40, 44, 44)` | `-1.1313e-01 < 0` | `4.8e-05` |
| 16 | `R2_(41, 42, 44, 44)` | `-3.6470e-05 < 0` | `2.9e-05` |
| 17 | `R2_(44, 41, 43, 43)` | `-2.0887e-02 < 0` | `7.2e-05` |
| 18 | `R2_(43, 42, 42, 44)` | `-1.0757e-01 < 0` | `1.4e-05` |
| 19 | `R3_(39, 44, 44, 44)` | `-3.0244e-04 < 0` | `3.3e-05` |

## Reproduction & Sandbox Verification

Verified inside the exact CI Docker sandbox (`BIOLOGY_SANDBOX=docker bash tools/biology_run.sh`, `python:3.12-slim`, 1 CPU, 2 GB RAM, `--network none`, `--read-only`, 600 s timeout):
- Static check (`tools/biology_evidence_check.py`): `OK: ready for its check` (exit `0`).
- Docker sandbox (`tools/biology_run.sh`): `run: exit 0 after 34 s (docker sandbox)`, `certified: the run's interval [120, 170] lies inside the claimed [120, 170] (exact rational comparison)` (wall-clock `33.80 s`, exit `3` / `needs_review` as expected for a problem without a machine-readable `"target"` field).
- File sizes: `run.py` = `325,639 B` (`318.0 KB <= 500 KB`), `claim.json` = `29 B`, `README.md` = `~11 KB`; total `~337 KB <= 1,000 KB`.
