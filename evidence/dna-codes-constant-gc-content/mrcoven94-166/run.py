"""Exact pure-integer certificate for 318,865,408 <= A_4^GC(18, 3, 9) <= 573,243,013."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N = 18
D = 3
W = 9
ALL_MASK = (1 << N) - 1
LETTERS = "ATCG"  # bit 1 = GC (0: AT, 1: GC), bit 0 = within-class (0: A/C, 1: T/G)

# Lower-bound witness: 5-bit binary Hamming parity check B on within-class bits t,
# paired with linear GC syndrome A and 4-color mod-5 nonlinear offset H_OFF on weight-9 GC masks
# with multiplicity (8, 4, 2, 2, 2), keeping residues 0, 1, 2, 3 (dropping residue 4 -> 38,924 of 48,620 masks = 80.05759%).
A = (20, 25, 11, 6, 22, 13, 4, 5, 11, 25, 23, 7, 16, 11, 16, 11, 25, 11)
B = (1, 5, 7, 8, 12, 19, 20, 24, 4, 6, 13, 23, 9, 17, 10, 18, 3, 27)
W_MOD = (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4)
H_OFF = (0, 8, 16, 24)
DROPPED_RES = 4
M_LOWER = 318865408

# Exact pure-integer unnormalized PSD + occupancy dual certificate excluding m = 573,243,014,
# proving A_4^GC(18, 3, 9) <= 573,243,013 (301,844 sharper than raw Delsarte LP 573,544,857).
M_EXCL = 573243014
M_UPPER = 573243013

C_PSD = {
    (0, 1): [14485008384000, 2907975168000, 349780032000, 34634304000, 3304800000, 342377280, 43439760, 7876440, 2625480],
    (0, 2): [42813075916800, 8861094144000, 1111523212800, 116910604800, 12214540800, 1459575936, 235577160, 68787576],
    (0, 3): [109462590259200, 23715456307200, 3161821132800, 362800944000, 43382476800, 6545751264, 1724415264],
    (0, 4): [268631064576000, 61436919398400, 8806683916800, 1125958579200, 162798854400, 37932935040],
    (0, 5): [698440767897600, 172185050419200, 27282842496000, 4070773324800, 820409990400],
    (0, 6): [1898885837721600, 506854585036800, 87305095987200, 13338278553600],
    (0, 7): [5733034636492800, 1628886744576000, 195628085452800],
    (0, 8): [16005934264320000],
    (1, 0): [29408956416000, 5291661312000, 557057088000, 46884096000, 3672000000, 300222720, 28959840, 3924960, 1021020],
    (1, 1): [64283524300800, 12443100768000, 1435860691200, 136026792000, 12458214720, 1258806276, 162218420, 32329869, 12240085],
    (1, 2): [126908832153600, 25897540838400, 3190586112000, 328771296000, 33718164480, 4005145872, 662710048, 203863660],
    (1, 3): [249916907520000, 53791788960000, 7087826592000, 798957432000, 93406622400, 13799085300, 3588885300],
    (1, 4): [502439583744000, 114354751795200, 16167610368000, 2008119859200, 275234319360, 58663725120],
    (1, 5): [1099397505024000, 269544379104000, 41898650976000, 5943561624000, 1047566520000],
    (1, 6): [2531847783628800, 665903452032000, 109246852915200, 13100095008000],
    (1, 7): [6509079934156800, 1785662041363200, 158392057824000],
    (1, 8): [17072996548608000, 1067062284288000],
    (2, 0): [83527471641600, 15699650688000, 1738430553600, 155299161600, 13077093600, 1174878432, 131035320, 24679512],
    (2, 1): [151643894169600, 30332406182400, 3637395072000, 361244016000, 35232986880, 3916595592, 598726128, 171166710],
    (2, 2): [256699679040000, 53565520320000, 6762832560000, 716784681600, 76261840200, 9613632600, 1786420350, 633397050],
    (2, 3): [448573458816000, 98158905216000, 13139047584000, 1502148810240, 177960285360, 26813152080, 7189876980],
    (2, 4): [802317664512000, 184104538675200, 26057898547200, 3189895188480, 416663676000, 79110963360],
    (2, 5): [1547240312217600, 377350788672000, 57194296473600, 7483878230400, 981089366400],
    (2, 6): [3154502877926400, 810912894105600, 122532201792000, 7429058208000],
    (2, 7): [7269361811712000, 1928606194944000, 111265742016000],
    (2, 8): [16005934264320000],
    (2, 9): [25609494822912000],
    (3, 0): [197544340684800, 39666906316800, 4766526259200, 472982976000, 45979315200, 5148614016, 890562816],
    (3, 1): [310915584000000, 65259885600000, 8295708960000, 887173560000, 95901624000, 12635122500, 2833330500],
    (3, 2): [482307799680000, 105013324800000, 13951323360000, 1576433664000, 183284758800, 26814902400, 6924703500],
    (3, 3): [764930065536000, 173048537376000, 24050970178560, 2870993885760, 358946874000, 58990597380, 17790252480],
    (3, 4): [1240781607936000, 291099474432000, 41992893296640, 5175766252800, 655949923200, 109261975680],
    (3, 5): [2189655360921600, 542956405305600, 83073127737600, 10661549184000, 1173904617600],
    (3, 6): [4042315031040000, 1048007600640000, 157201140096000, 7485768576000],
    (3, 7): [8501111004672000, 2315144063232000, 189866312064000],
    (3, 8): [19893089728512000, 3887155464192000],
    (3, 9): [43216022513664000],
    (4, 0): [427692939264000, 91682448998400, 11913248793600, 1299870374400, 142081430400, 18567394560],
    (4, 1): [625423970304000, 139730645376000, 19191017664000, 2271342528000, 285526200960, 51618687120],
    (4, 2): [873500060160000, 199126485043200, 27877785811200, 3345351609600, 419464188000, 72463248000],
    (4, 3): [1275041544192000, 299116831104000, 43144239790080, 5316386961600, 673383110400, 111981972960],
    (4, 4): [1891857876480000, 454045890355200, 66215025676800, 7882741152000, 788274115200],
    (4, 5): [3032416797696000, 758104199424000, 113715629913600, 12635069990400],
    (4, 6): [5126390425728000, 1329064184448000, 189866312064000],
    (4, 7): [10196977849344000, 2922716261836800, 373471799500800],
    (4, 8): [21874776827904000, 5868842563584000],
    (4, 9): [86432045027328000],
    (5, 0): [998412123340800, 235798378905600, 34692997248000, 4465340006400, 608691283200],
    (5, 1): [1291253148057600, 310485484108800, 46597362739200, 6133961433600, 867458592000],
    (5, 2): [1677389575680000, 408520869120000, 61751289600000, 8027667648000, 1025512488000],
    (5, 3): [2245004680089600, 556056500313600, 84881558361600, 10826954424000, 1155001161600],
    (5, 4): [3048749383680000, 762187345920000, 114328101888000, 12703122432000],
    (5, 5): [4573124075520000, 1200445069824000, 190546836480000, 22230464256000],
    (5, 6): [7179804798566400, 1989308972851200, 329010870988800, 31122649958400],
    (5, 7): [13551691010457600, 4468323315456000, 1080400562841600],
    (5, 8): [32011868528640000, 16005934264320000],
    (5, 9): [121645100408832000],
    (6, 0): [2349962166988800, 601704565862400, 93671092569600, 8521677964800],
    (6, 1): [2868134079283200, 750446581248000, 121526537932800, 13585283712000],
    (6, 2): [3313450697356800, 848409789427200, 126744521904000, 6682371696000],
    (6, 3): [4111501680000000, 1065146734080000, 159412844448000, 7334540928000],
    (6, 4): [5144764584960000, 1333827855360000, 190546836480000],
    (6, 5): [7134073557811200, 1966443352473600, 320118685286400, 26676557107200],
    (6, 6): [10563916614451200, 3201186852864000, 640237370572800, 133382785536000],
    (6, 7): [19527239802470400, 7682848446873600, 2801038496256000],
    (6, 8): [42415725800448000, 26409791536128000],
    (6, 9): [182467650613248000],
    (7, 0): [6538181632819200, 1853885988864000, 219340580659200],
    (7, 1): [6860815279718400, 1858466811801600, 143262991872000],
    (7, 2): [7445970499968000, 1968278247936000, 106785622944000],
    (7, 3): [8570297653632000, 2331684587232000, 189110173824000],
    (7, 4): [9984654231552000, 2789605686067200, 293442128179200],
    (7, 5): [13551691010457600, 4468323315456000, 1080400562841600],
    (7, 6): [19207121117184000, 7469435990016000, 2667655710720000],
    (7, 7): [33612461955072000, 17206379334144000, 8803263845376000],
    (7, 8): [72026704189440000, 56020769925120000],
    (7, 9): [235287233685504000],
    (8, 0): [16005934264320000],
    (8, 1): [17072996548608000, 1067062284288000],
    (8, 2): [16005934264320000],
    (8, 3): [18749808709632000, 2743874445312000],
    (8, 4): [21874776827904000, 5868842563584000],
    (8, 5): [30091156416921600, 14085222152601600],
    (8, 6): [42415725800448000, 26409791536128000],
    (8, 7): [70426110763008000, 54420176498688000],
    (8, 8): [121645100408832000, 105639166144512000],
    (8, 9): [313716311580672000],
    (9, 2): [14405340837888000],
    (9, 3): [43216022513664000],
    (9, 4): [70426110763008000],
    (9, 5): [121645100408832000],
    (9, 6): [168062309775360000],
    (9, 7): [235287233685504000],
    (9, 8): [307313937874944000],
    (9, 9): [384142422343680000],
}

C_CELL = {
    (4, 7, 0, 1): 58535988166656000,
    (7, 3, 2, 6): 123575975018496000,
}


def xor_sums(labels):
    """Return bytearray of length 2^len(labels) where out[m] = XOR_{i: (m>>i)&1} labels[i]."""
    out = bytearray([0])
    for c in labels:
        out.extend(out.translate(bytes(i ^ c for i in range(256))))
    return out


def decode_word(g, t):
    """Decode (g, t) bit-planes into an 18-letter DNA string over {A, C, G, T}."""
    return "".join(LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)] for i in range(N))


def hamming_str(x, y):
    return sum(1 for a, b in zip(x, y, strict=True) if a != b)


def verify_lower_bound():
    assert N == 18 and D == 3 and W == 9
    assert len(A) == len(B) == len(W_MOD) == N
    assert len(H_OFF) == 4 and DROPPED_RES == 4
    assert len(LETTERS) == 4 and set(LETTERS) == {"A", "C", "G", "T"}

    # 1. Verify bit-plane alphabet encoding and single-coordinate Hamming distances.
    for g1 in (0, 1):
        for t1 in (0, 1):
            c1 = LETTERS[(g1 << 1) | t1]
            assert (c1 in "GC") == bool(g1)
            for g2 in (0, 1):
                for t2 in (0, 1):
                    c2 = LETTERS[(g2 << 1) | t2]
                    assert (c1 != c2) == (g1 != g2 or t1 != t2)

    # 2. Verify parameter bounds and distinct nonzero parity-check columns B.
    assert all(0 <= a < 32 for a in A)
    assert all(1 <= b < 32 for b in B)
    assert len(set(B)) == N
    assert all(0 <= w < 5 for w in W_MOD)
    assert all(0 <= h < 32 for h in H_OFF) and len(set(H_OFF)) == 4

    # 3. Verify algebraic cross-mask separation for all ordered (i, j) and kept residues r1, r2.
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            for r1 in range(4):
                r2 = (r1 + W_MOD[j] - W_MOD[i]) % 5
                if r2 < 4:
                    off_diff = H_OFF[r1] ^ H_OFF[r2]
                    for delta in (0, B[i], B[j], B[i] ^ B[j]):
                        assert (A[i] ^ A[j] ^ off_diff ^ delta) != 0

    # 4. Verify all 262,144 within-class vectors t: min distance >= 3 in every coset,
    #    and exact uniform coset size 8,192 across all 32 cosets.
    checks = xor_sums(B)
    high = xor_sums(A)
    assert len(checks) == len(high) == (1 << N)

    for i in range(N):
        assert checks[1 << i] != 0
        for j in range(i):
            assert checks[(1 << i) | (1 << j)] != 0

    coset_sizes = [0] * 32
    first_in_coset = [-1] * 32
    for t, syn in enumerate(checks):
        coset_sizes[syn] += 1
        if first_in_coset[syn] == -1:
            first_in_coset[syn] = t
    assert sum(coset_sizes) == (1 << N)
    assert all(sz == 8192 for sz in coset_sizes)
    assert all(0 <= t0 < (1 << N) and checks[t0] == s for s, t0 in enumerate(first_in_coset))

    # Find an explicit weight-3 codeword in coset 0 to confirm d_min = 3 is attained.
    wt3_witness = None
    for i in range(N):
        for j in range(i + 1, N):
            for k in range(j + 1, N):
                if (B[i] ^ B[j] ^ B[k]) == 0:
                    wt3_witness = (i, j, k)
                    break
            if wt3_witness is not None:
                break
        if wt3_witness is not None:
            break
    assert wt3_witness is not None

    # 5. Enumerate all 48,620 weight-9 GC masks, assign exact syndromes, and directly verify
    #    every single d_H(g, g') = 2 neighbor pair across all 38,924 kept GC masks!
    syn_table = bytearray([255]) * (1 << N)
    res_counts = [0] * 5
    kept_masks = []
    g = (1 << W) - 1
    limit = 1 << N
    while g < limit:
        r = 0
        x = g
        while x:
            lsb = x & -x
            r += W_MOD[lsb.bit_length() - 1]
            x ^= lsb
        r %= 5
        res_counts[r] += 1
        if r != DROPPED_RES:
            s = high[g] ^ H_OFF[r]
            assert 0 <= s < 32
            syn_table[g] = s
            kept_masks.append(g)
        c = g & -g
        rb = g + c
        g = (((rb ^ g) >> 2) // c) | rb

    assert sum(res_counts) == comb(N, W) == 48620
    assert res_counts == [9726, 9776, 9726, 9696, 9696]
    assert len(kept_masks) == 38924

    forb_mask = [[0] * N for _ in range(N)]
    for i in range(N):
        bi = B[i]
        for j in range(N):
            if i != j:
                bj = B[j]
                forb_mask[i][j] = (1 << 0) | (1 << bi) | (1 << bj) | (1 << (bi ^ bj))

    neighbor_pairs_checked = 0
    for g in kept_masks:
        sg = syn_table[g]
        ones = []
        zeros = []
        for idx in range(N):
            if (g >> idx) & 1:
                ones.append(idx)
            else:
                zeros.append(idx)
        for i in ones:
            gi = g ^ (1 << i)
            fi = forb_mask[i]
            for j in zeros:
                g2 = gi ^ (1 << j)
                if g2 > g:
                    sg2 = syn_table[g2]
                    if sg2 != 255:
                        assert ((fi[j] >> (sg ^ sg2)) & 1) == 0
                        neighbor_pairs_checked += 1

    assert neighbor_pairs_checked > 1200000

    # 6. Decode concrete sample DNA codewords (including an explicit distance-3 pair) and verify constraints.
    g0 = kept_masks[0]
    s0 = syn_table[g0]
    t0 = first_in_coset[s0]
    i3, j3, k3 = wt3_witness
    t1 = t0 ^ (1 << i3) ^ (1 << j3) ^ (1 << k3)
    assert checks[t1] == s0
    w0 = decode_word(g0, t0)
    w1 = decode_word(g0, t1)
    assert len(w0) == len(w1) == N
    assert sum(1 for ch in w0 if ch in "GC") == W
    assert sum(1 for ch in w1 if ch in "GC") == W
    assert hamming_str(w0, w1) == 3

    total_words = len(kept_masks) * 8192
    assert total_words == M_LOWER
    return total_words, res_counts, neighbor_pairs_checked, wt3_witness, [w0, w1]


@cache
def kraw(n, a, j):
    return sum(((-1) ** i) * comb(j, i) * comb(n - j, a - i) for i in range(a + 1))


@cache
def contrast(a, b, ell, r):
    return sum(
        ((-1) ** i) * comb(ell, i) * perm(W - r - a, ell - i)
        * perm(N - W - r - b, ell - i) * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel(a, b, ell, r, j, t):
    u = W - r
    v = N - W - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_kernel(a, b, c, d, r, j, t):
    u = W - r
    v = N - W - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def collisions(a, b, c, d, m):
    cells = (
        comb(N, a) * comb(N - a, b) * comb(N - a - b, c)
        * comb(N - a - b - c, d) * (1 << (a + b))
    )
    hits = m * comb(W, a) * comb(N - W, b) * comb(W - a, c) * comb(N - W - b, d)
    q, e = divmod(hits, cells)
    assert q * cells + e == hits and 0 <= e < cells and q >= 1
    return (cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound():
    psd_terms = []
    for (a, b), row in C_PSD.items():
        assert 0 <= a <= W and 0 <= b <= N - W
        max_ell = min(W - a, N - W - b)
        assert len(row) <= max_ell + 1
        for ell, coeff in enumerate(row):
            assert coeff >= 0
            if coeff > 0:
                assert (a, b, ell) != (0, 0, 0)
                assert psd_kernel(a, b, ell, 0, 0, 0) > 0
                psd_terms.append((a, b, ell, coeff))
    assert len(psd_terms) == 361

    cell_terms = []
    for (a, b, c, d), coeff in C_CELL.items():
        assert 0 <= a <= W and 0 <= b <= N - W
        assert 0 <= c <= W - a and 0 <= d <= N - W - b
        assert coeff > 0 and cell_kernel(a, b, c, d, 0, 0, 0) > 0
        cell_terms.append((a, b, c, d, coeff))
    assert len(cell_terms) == 2

    def score(r, j, t):
        total = 0
        for a, b, ell, coeff in psd_terms:
            total += coeff * psd_kernel(a, b, ell, r, j, t)
        for a, b, c, d, coeff in cell_terms:
            total += coeff * cell_kernel(a, b, c, d, r, j, t)
        return total

    active_values = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(N - W - r + 1):
                if 2 * r + j + t >= D:
                    active_values.append(score(r, j, t))
    assert len(active_values) == 378
    max_active = max(active_values)
    zero_count = sum(1 for val in active_values if val == 0)
    neg_count = sum(1 for val in active_values if val < 0)
    assert max_active == 0 and zero_count == 375 and neg_count == 3

    s0 = score(0, 0, 0)
    assert s0 == 22657642011643871232000
    cap = M_EXCL * s0 + M_EXCL * (M_EXCL - 1) * max_active
    floor_val = sum(coeff * collisions(a, b, c, d, M_EXCL) for a, b, c, d, coeff in cell_terms)
    margin = floor_val - cap
    assert margin == 4562997349567168512000 and margin > 0

    upper = M_EXCL - 1
    assert upper == M_UPPER
    return upper, s0, max_active, floor_val, cap, margin


if __name__ == "__main__":
    lb, res_counts, nb_checked, wt3_wit, sample_words = verify_lower_bound()
    ub, s0, max_act, flr, cap, margin = verify_upper_bound()
    record = json.dumps(
        {
            "table": "GC",
            "n": N,
            "d": D,
            "w": W,
            "size": lb,
            "upper_bound": ub,
            "witness": {
                "A": list(A),
                "B": list(B),
                "W_MOD": list(W_MOD),
                "H_OFF": list(H_OFF),
                "dropped_residue": DROPPED_RES,
                "residue_mask_counts": res_counts,
                "kept_gc_masks": 38924,
                "coset_size": 8192,
                "d2_neighbor_pairs_checked": nb_checked,
                "wt3_indices": list(wt3_wit),
                "sample_d3_pair": sample_words,
            },
            "upper_bound_proof": {
                "excluded_size": M_EXCL,
                "psd_kernels": 361,
                "occupancy_cells": [[4, 7, 0, 1], [7, 3, 2, 6]],
                "active_relations": 378,
                "max_active_score": max_act,
                "score_diag": str(s0),
                "floor": str(flr),
                "cap": str(cap),
                "margin": str(margin),
            },
        },
        separators=(",", ":"),
    )
    claim = json.dumps({"interval": [str(lb), str(ub)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
