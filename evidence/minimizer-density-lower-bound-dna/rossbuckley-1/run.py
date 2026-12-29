"""Certified exact optimal-density forward sampling schemes via the
Alphabet-Independent Anti-Lexicographic 2-Mer Independent-Set Reduction.

Problem: minimizer-density-lower-bound-dna
Primary claimed target (claim.json): (w, k) = (6, 7), sigma = 4 -> 1935833/8388608
Additional spec cases verified in the same run: (3,4), (4,5), (3,7), (5,6), (4,9), (3,10).

For every window u in {0..sigma-1}^L (L = w + k - 1, w | L):
  1. m = min(u); I(u) = {i in 0..L-2 : u[i] == m}.
  2. If I(u) is empty, output (L - 1) % w = w - 1.
  3. M = max(u[i + 1] for i in I(u)). If M == m, output min(I(u)) % w.
  4. Otherwise T(u) = {i in 0..L-2 : u[i] == m and u[i + 1] == M} is a
     non-empty independent set of {0..L-2} (at most F_{L+1} - 1 <= 232 states,
     independent of sigma). Output g(T(u)) from the compact diff table below
     (defaulting to min(T(u)) % w = pure antilex2).

This program does not trust the search that produced the diff tables.
For all seven (w, k) pairs it performs TWO independent exact checks:
  A. Universal 5-axiom check over all F_{L+1}-1 independent sets and all cyclic
     independent sets of length C = w + k (plus period-divisor compatibility),
     certifying exact Kille et al. optimality g_sigma(w, k) for EVERY sigma >= 1.
  B. Direct exhaustive enumeration over ALL 4^(w+k) DNA contexts (207,048,704
     contexts in total, including all 4^13 = 67,108,864 contexts for (6,7),
     (4,9), and (3,10)), checking f(u) <= f(v) + 1 everywhere and exact integer
     equality #charged == sum_{p | w+k} M_4(p) * ceil(p / w).
"""
from fractions import Fraction
import json
import sys
import numpy as np

# Compact diff tables relative to pure antilex2 (first_true_bit(mask) % w).
# Bit i (1 << i) corresponds to window position i in 0..L-2.
UNIVERSAL_DIFFS = {
    (3, 4): {},
    (4, 5): {5: 2, 9: 3, 10: 3, 33: 1, 37: 2, 66: 2, 69: 2, 74: 3, 85: 2},
    (3, 7): {5: 2, 17: 1, 33: 2, 34: 2, 37: 2, 68: 1, 81: 1, 129: 1, 136: 2, 137: 2, 145: 1, 162: 2},
    (5, 6): {5: 2, 10: 3, 17: 4, 20: 4, 21: 4, 37: 2, 40: 1, 69: 2, 74: 3, 80: 2, 81: 2, 85: 2, 133: 2, 138: 3, 145: 4, 148: 4, 160: 3, 162: 3, 165: 2, 170: 3, 261: 2, 265: 3, 266: 3, 273: 4, 276: 4, 293: 2, 296: 1, 320: 4, 321: 4, 324: 4, 325: 2, 329: 3, 330: 3, 337: 4, 340: 4, 341: 4},
    (6, 7): {5: 2, 9: 3, 10: 3, 18: 4, 20: 4, 21: 4, 33: 5, 36: 5, 37: 5, 40: 5, 42: 5, 129: 1, 133: 2, 137: 3, 145: 4, 149: 2, 165: 2, 258: 2, 261: 2, 265: 3, 266: 3, 273: 4, 274: 4, 277: 2, 290: 5, 298: 3, 325: 2, 329: 3, 330: 3, 341: 2, 516: 3, 517: 3, 521: 3, 522: 3, 529: 4, 530: 4, 532: 4, 533: 4, 546: 5, 548: 5, 549: 5, 554: 3, 596: 4, 641: 1, 645: 2, 649: 3, 650: 3, 657: 4, 658: 4, 660: 4, 661: 4, 673: 5, 677: 2, 682: 3, 1025: 4, 1029: 2, 1032: 4, 1033: 4, 1034: 4, 1041: 4, 1042: 4, 1044: 4, 1045: 4, 1057: 5, 1058: 5, 1060: 5, 1064: 5, 1066: 5, 1105: 4, 1108: 4, 1109: 4, 1153: 1, 1157: 2, 1161: 3, 1169: 4, 1173: 2, 1189: 2, 1192: 5, 1282: 2, 1285: 2, 1289: 3, 1290: 3, 1297: 4, 1298: 4, 1300: 4, 1301: 4, 1314: 5, 1316: 5, 1317: 5, 1320: 5, 1321: 5, 1322: 5, 1349: 2, 1353: 3, 1354: 3, 1364: 4, 1365: 4},
    (4, 9): {9: 3, 33: 1, 37: 2, 65: 2, 66: 2, 69: 2, 73: 3, 74: 3, 129: 3, 130: 3, 132: 3, 137: 3, 138: 3, 148: 0, 161: 1, 165: 2, 169: 3, 258: 0, 264: 1, 274: 0, 276: 0, 289: 1, 293: 2, 296: 1, 297: 1, 322: 2, 325: 2, 330: 3, 513: 1, 516: 1, 517: 1, 528: 2, 533: 2, 545: 1, 548: 1, 549: 1, 552: 1, 553: 1, 577: 2, 578: 2, 581: 2, 585: 3, 586: 3, 592: 2, 593: 2, 594: 2, 597: 2, 641: 3, 644: 3, 649: 3, 650: 3, 660: 0, 673: 1, 677: 2, 1025: 2, 1026: 2, 1032: 2, 1033: 2, 1034: 2, 1056: 3, 1057: 1, 1061: 2, 1066: 3, 1089: 2, 1090: 2, 1093: 2, 1096: 2, 1098: 2, 1104: 2, 1105: 2, 1106: 2, 1109: 2, 1153: 3, 1154: 3, 1156: 3, 1157: 3, 1161: 3, 1162: 3, 1172: 0, 1184: 3, 1185: 1, 1186: 3, 1188: 3, 1189: 3, 1194: 3, 1282: 0, 1288: 1, 1298: 0, 1300: 0, 1313: 1, 1317: 2, 1320: 1, 1321: 1, 1346: 2, 1349: 2, 1354: 3},
    (3, 10): {5: 2, 17: 1, 21: 2, 33: 2, 34: 2, 68: 0, 81: 1, 129: 1, 133: 2, 136: 1, 137: 1, 145: 1, 149: 2, 161: 2, 162: 2, 165: 2, 257: 2, 258: 2, 261: 2, 266: 0, 272: 2, 273: 1, 274: 2, 289: 2, 290: 2, 293: 2, 298: 0, 322: 0, 324: 0, 337: 1, 514: 0, 522: 0, 529: 1, 532: 1, 544: 0, 546: 2, 548: 0, 580: 0, 586: 0, 593: 1, 596: 1, 597: 1, 641: 1, 644: 1, 645: 1, 648: 1, 649: 1, 657: 1, 661: 2, 673: 2, 674: 2, 677: 2, 1025: 1, 1028: 1, 1041: 1, 1044: 1, 1045: 1, 1058: 2, 1061: 2, 1064: 2, 1088: 1, 1089: 1, 1092: 0, 1096: 1, 1105: 1, 1153: 1, 1157: 2, 1160: 1, 1161: 1, 1169: 1, 1172: 1, 1173: 1, 1185: 2, 1186: 2, 1189: 2, 1192: 2, 1194: 2, 1281: 2, 1282: 2, 1285: 2, 1288: 2, 1290: 2, 1296: 2, 1297: 1, 1298: 2, 1301: 2, 1313: 2, 1314: 2, 1317: 2, 1322: 0, 1346: 0, 1348: 0, 1361: 1, 1365: 2},
}


def mobius(n: int) -> int:
    m = 1
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            x //= d
            m = -m
            if x % d == 0:
                return 0
        d += 1
    if x > 1:
        m = -m
    return m


def necklace_count(sigma: int, p: int) -> int:
    total = 0
    for d in range(1, p + 1):
        if p % d == 0:
            total += mobius(d) * (sigma ** (p // d))
    assert total % p == 0
    return total // p


def kille_bound_target(sigma: int, w: int, k: int) -> int:
    c = w + k
    target = 0
    for p in range(1, c + 1):
        if c % p == 0:
            target += necklace_count(sigma, p) * ((p + w - 1) // w)
    return target


def first_true_bit(mask: int) -> int:
    return (mask & -mask).bit_length() - 1


def gen_ind_masks(n: int) -> list[int]:
    out = []
    def dfs(pos: int, mask: int, prev: bool) -> None:
        if pos == n:
            if mask:
                out.append(mask)
            return
        dfs(pos + 1, mask, False)
        if not prev:
            dfs(pos + 1, mask | (1 << pos), True)
    dfs(0, 0, False)
    return out


def gen_cyc_ind_masks(c: int) -> list[int]:
    out = []
    for m in gen_ind_masks(c):
        if (m & 1) and (m & (1 << (c - 1))):
            continue
        if m.bit_count() >= 2:
            out.append(m)
    return out


def build_table(w: int, L: int, diffs: dict[int, int]) -> dict[int, int]:
    ind = gen_ind_masks(L - 1)
    tbl = {m: first_true_bit(m) % w for m in ind}
    for m, v in diffs.items():
        assert m in tbl, f"Diff key {m} is not an independent set of length {L - 1}"
        tbl[m] = v
    return tbl


def verify_universal_axioms(w: int, k: int, tbl: dict[int, int]) -> tuple[int, int]:
    L = w + k - 1
    c = w + k
    n = L - 1
    last_bit = 1 << (n - 1)
    ceil_cw = (c + w - 1) // w

    # Period-divisor compatibility for all divisors d | c with 3 <= d < c
    for d in range(3, c):
        if c % d == 0:
            assert (c // d) * ((d + w - 1) // w) == ceil_cw

    # Singleton boundary axiom
    for p in range(n):
        assert tbl[1 << p] == p % w

    # Range, forwardness, and unique-anchor exactness
    full_mask = (1 << n) - 1
    for m, v in tbl.items():
        assert 0 <= v < w
        base = m >> 1
        if base:
            assert v <= tbl[base] + 1
            if (m & last_bit) == 0:
                assert v <= tbl[base | last_bit] + 1
        if (m & last_bit) == 0:
            shifted = (m << 1) & full_mask
            assert (v == w - 1) or (tbl[shifted] == v + 1)

    # Cyclic multi-anchor exactness over all cyclic independent sets |P| >= 2
    cyc = gen_cyc_ind_masks(c)
    per2_even = sum(1 << i for i in range(0, c, 2)) if c % 2 == 0 else -1
    per2_odd = sum(1 << i for i in range(1, c, 2)) if c % 2 == 0 else -1
    for P in cyc:
        vals = []
        for r in range(c):
            wm = 0
            for i in range(n):
                if (P >> ((r + i) % c)) & 1:
                    wm |= 1 << i
            vals.append(tbl[wm])
        charged = sum(1 for r in range(c) if vals[r] != vals[(r + 1) % c] + 1)
        expected = (c // 2) if (P == per2_even or P == per2_odd) else ceil_cw
        assert charged == expected
    return len(tbl), len(cyc)


def verify_dna_exhaustive(w: int, k: int, tbl: dict[int, int]) -> Fraction:
    L = w + k - 1
    c = w + k
    n = L - 1
    lut = np.zeros(1 << n, dtype=np.uint8)
    for m, v in tbl.items():
        lut[m] = v

    total_windows = 1 << (2 * L)
    f = np.empty(total_windows, dtype=np.uint8)
    chunk = 1 << 19  # 524,288 windows per batch (< 16 MB temporary RAM)

    for start in range(0, total_windows, chunk):
        end = min(start + chunk, total_windows)
        u = np.arange(start, end, dtype=np.uint32)
        digits = [((u >> (2 * (L - 1 - i))) & 3).astype(np.uint8) for i in range(L)]

        m_arr = digits[0].copy()
        for i in range(1, L):
            np.minimum(m_arr, digits[i], out=m_arr)

        has_inb = np.zeros(end - start, dtype=bool)
        first_inb = np.full(end - start, n, dtype=np.uint8)
        M_arr = np.zeros(end - start, dtype=np.uint8)
        for i in range(n):
            eq = digits[i] == m_arr
            first_inb = np.where((~has_inb) & eq, i, first_inb)
            has_inb |= eq
            np.maximum(M_arr, np.where(eq, digits[i + 1], 0), out=M_arr)

        mask = np.zeros(end - start, dtype=np.uint16)
        for i in range(n):
            hit = (digits[i] == m_arr) & (digits[i + 1] == M_arr)
            mask |= hit.astype(np.uint16) << i

        res = lut[mask]
        res = np.where(M_arr == m_arr, first_inb % w, res)
        res = np.where(~has_inb, (L - 1) % w, res)
        f[start:end] = res

    # Exhaustively verify ALL 4^(L+1) contexts S = (a, d_1..d_{L-1}, b)
    stride = 1 << (2 * (L - 1))
    charged = 0
    for a in range(4):
        fu = f[a * stride : (a + 1) * stride]
        for b in range(4):
            fv = f[b::4]
            assert not np.any(fu > fv + 1), f"Forward violation at ({w},{k}), a={a}, b={b}"
            charged += int(np.count_nonzero(fu != fv + 1))

    target = kille_bound_target(4, w, k)
    assert charged == target, f"({w},{k}): charged {charged} != target {target}"
    return Fraction(charged, 4 ** c)


def main() -> None:
    results = {}
    for (w, k), diffs in UNIVERSAL_DIFFS.items():
        L = w + k - 1
        tbl = build_table(w, L, diffs)
        n_ind, n_cyc = verify_universal_axioms(w, k, tbl)
        dens = verify_dna_exhaustive(w, k, tbl)
        results[(w, k)] = dens
        print(
            f"CERTIFIED ({w},{k}) [table={n_ind}, diffs={len(diffs)}, cyc={n_cyc}]: "
            f"4^{w+k}={4**(w+k):,} DNA contexts, 0 violations, exact density={dens.numerator}/{dens.denominator}",
            file=sys.stderr,
        )

    primary = results[(6, 7)]
    assert primary == Fraction(1935833, 8388608)
    s = f"{primary.numerator}/{primary.denominator}"
    print(json.dumps({"interval": [s, s]}))


if __name__ == "__main__":
    main()
