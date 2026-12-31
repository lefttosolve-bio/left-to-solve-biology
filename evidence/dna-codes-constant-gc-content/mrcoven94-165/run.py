"""Exact pure-integer certificate for 1,210,826,752 <= A_4^GC(19, 3, 9) <= 2,083,609,474."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N = 19
D = 3
W = 9
ALL_MASK = (1 << N) - 1
LETTERS = "ATCG"  # bit 1 = GC (0: AT, 1: GC), bit 0 = within-class (0: A/C, 1: T/G)

# Lower-bound witness: 5-bit binary Hamming parity check B on within-class bits t,
# paired with linear GC syndrome A and 4-color mod-5 nonlinear offset H_OFF on weight-9 GC masks
# keeping residues 0, 1, 2, 3 (dropping residue 4 -> 73,903 of 92,378 GC masks = 80.00065%).
A = (29, 9, 23, 2, 6, 0, 7, 9, 0, 2, 0, 19, 9, 28, 0, 2, 2, 19, 0)
B = (3, 7, 8, 13, 21, 22, 27, 26, 29, 30, 2, 15, 20, 1, 9, 17, 11, 14, 28)
W_MOD = (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4)
H_OFF = (0, 8, 16, 24)
DROPPED_RES = 4
M_LOWER = 1210826752

# Exact pure-integer unnormalized PSD + occupancy dual certificate excluding m = 2,083,609,475,
# proving A_4^GC(19, 3, 9) <= 2,083,609,474 (445,664 sharper than raw Delsarte LP 2,084,055,138).
M_EXCL = 2083609475
M_UPPER = 2083609474

C_PSD = {
    (0, 1): [2446978802688000, 411997694976000, 39918931920000, 3018538224000, 204625872000, 13613132160, 956317320, 75979800, 7349355, 1008865],
    (0, 2): [4627960178688000, 810276493824000, 82049327136000, 6518916288000, 466490880000, 32768487360, 2385845280, 175323720, 2698410],
    (0, 3): [9050558328000000, 1669009924800000, 179668756800000, 15355422720000, 1199518470000, 93479022000, 7554222000, 459459000],
    (0, 4): [17864194222080000, 3476258311680000, 397781591040000, 36337928400000, 3014051040000, 229662669600, 1890345600],
    (0, 5): [37809651018240000, 7896942802944000, 981631750176000, 98188846704000, 8585868564000, 221905569600],
    (0, 6): [83947207680000000, 18888121728000000, 2526189120000000, 252618912000000],
    (0, 7): [205858140913152000, 50522435099136000, 6975313398144000, 62986315392000],
    (0, 8): [545656849920000000, 136414212480000000],
    (0, 9): [1500556337280000000],
    (0, 10): [272100882493440000],
    (1, 0): [47405481984000, 10073664921600, 1269789696000, 129918297600, 12563527680, 1284906240, 155457792, 25777440, 7733232],
    (1, 1): [4388299130880000, 772046069760000, 78732894240000, 6324065280000, 460836000000, 33476889600, 2623093200, 239740800, 28807350],
    (1, 2): [7917651895910400, 1446651347904000, 154052168025600, 13002911856000, 1002462168960, 77462782488, 6434096760, 595502622, 56229030],
    (1, 3): [14413549009305600, 2753088650726400, 308596407552000, 27631168416000, 2276113582080, 187890900912, 15935613408, 904477860],
    (1, 4): [27046914674688000, 5448006952128000, 649673394163200, 62453066083200, 5543367822720, 474316591320, 21536812440],
    (1, 5): [52697881829376000, 11270596645324800, 1437370676352000, 147466662220800, 13079427229440, 232291968480],
    (1, 6): [111071483228160000, 25676186215680000, 3566257269120000, 384401777760000, 13232419200000],
    (1, 7): [246336178610995200, 60957953941248000, 8439954543820800, 43137686592000],
    (1, 8): [627005798247628800, 165121219354291200, 8369769792384000],
    (1, 9): [1512027256836096000, 11470919556096000],
    (1, 10): [1722238526840832000],
    (2, 0): [118019897856000, 26975976652800, 3715441228800, 424621854720, 47390832000, 5897525760, 958347936, 273813696],
    (2, 1): [8308534968115200, 1542940793856000, 167854440499200, 14589978163200, 1174076467200, 97155362304, 9162447840, 1164312864],
    (2, 2): [13920063794380800, 2661919318195200, 298913607936000, 26844537888000, 2223687997440, 185841308016, 16364091744, 1238788980],
    (2, 3): [24114534966144000, 4818607792128000, 570107875392000, 54532896088320, 4882191284880, 450353835360, 45573081840, 5170882860],
    (2, 4): [41636882262528000, 8678196465408000, 1075249199232000, 107678759685120, 9903457586880, 835081172640, 5875824240],
    (2, 5): [76869913970304000, 17026766256614400, 2267006240678400, 246098296604160, 23976277182000, 1201928991120],
    (2, 6): [146934476546457600, 34612832846592000, 4888161511833600, 527338369958400, 11670993734400],
    (2, 7): [308901193022822400, 78794927821209600, 11641353115392000, 523209855168000],
    (2, 8): [697325202782208000, 184106353406976000, 9775052711424000],
    (2, 9): [1676421540009216000, 175865202729216000],
    (2, 10): [1991138222481408000],
    (3, 0): [401747351040000, 100436837760000, 15474712780800, 2045935584000, 278991216000, 47015186400, 13432910400],
    (3, 1): [16327651944038400, 3217437374054400, 375621558681600, 35544313728000, 3169364889600, 295411753728, 30228726528],
    (3, 2): [25990055497728000, 5266430664768000, 634126028659200, 62025160579200, 5709374536320, 541187566920, 51441029640],
    (3, 3): [41472718834176000, 8691096289536000, 1086715004544000, 110709361751040, 10584234048960, 1011744470880, 77834980080],
    (3, 4): [67715396416512000, 14791046954112000, 1939007082654720, 207948790969920, 20774373048000, 1921725336960, 34687841760],
    (3, 5): [113489200880640000, 25942484355840000, 3567641689497600, 396547248240000, 37224055440000, 30560587200],
    (3, 6): [204693033620275200, 49964238727603200, 7396075457971200, 864606270528000, 48113076211200],
    (3, 7): [381893969673216000, 98275589508096000, 14411057242982400, 450325690214400],
    (3, 8): [824191286510592000, 230685527584512000, 24637705956864000],
    (3, 9): [1699830218870784000, 199273881590784000],
    (3, 10): [3441275866828800000],
    (4, 0): [831477104640000, 232813589299200, 41573855232000, 6736504320000, 1251065088000, 375319526400],
    (4, 1): [34578254592000000, 7348563855360000, 941232156480000, 99964912320000, 10268490960000, 1065944880000],
    (4, 2): [50455380971520000, 10882511813376000, 1408891760640000, 149181492096000, 14520374668800, 971480109600],
    (4, 3): [76346487584640000, 17046456096384000, 2302430629824000, 257608736985600, 27345030570000, 2606550289200],
    (4, 4): [112905187200000000, 25835525164800000, 3559898833920000, 397492421040000, 37917182160000, 417451320000],
    (4, 5): [178308739065600000, 42794097375744000, 6240805867296000, 742953079440000, 74295307944000],
    (4, 6): [285820254720000000, 71455063680000000, 10718259552000000, 1190917728000000],
    (4, 7): [501757457160960000, 134116390856448000, 21103062140160000, 1511671569408000],
    (4, 8): [935203873443840000, 261011056610304000, 27210088249344000],
    (4, 9): [1908707661020160000, 408151323740160000],
    (4, 10): [3537311472414720000],
    (5, 0): [2686310645760000, 873050959872000, 191523999744000, 42439977216000, 14146659072000],
    (5, 1): [77209045143552000, 17814219300864000, 2507663733120000, 290247100416000, 24127111008000],
    (5, 2): [106576887545856000, 24937023279168000, 3550450542912000, 410491697616000, 30544834320000],
    (5, 3): [146236035778560000, 34856769916800000, 5046466613760000, 586101653280000, 38846602080000],
    (5, 4): [203362472282112000, 49711968326592000, 7381837374912000, 871071252480000, 53440070112000],
    (5, 5): [285293982504960000, 71323495626240000, 10698524343936000, 1188724927104000],
    (5, 6): [428730382080000000, 112541725296000000, 17863765920000000, 2084106024000000],
    (5, 7): [647097056686080000, 173492894615040000, 25787338536960000, 389033124480000],
    (5, 8): [1146024893325312000, 341126474008320000, 54620250676992000],
    (5, 9): [1911108551159808000, 410552213879808000],
    (5, 10): [4641720936652800000],
    (6, 0): [5070411343872000, 2028164537548800, 610327291392000, 244130916556800],
    (6, 1): [191780194185216000, 49084865077248000, 7633133044992000, 689144391936000],
    (6, 2): [237120640701235200, 59804327576448000, 8768118539980800, 403721109792000],
    (6, 3): [308654434869580800, 80169314931763200, 12470496502464000, 1001902071456000],
    (6, 4): [378341632221696000, 97354613131776000, 14272910786534400, 443747287526400],
    (6, 5): [498754302913152000, 132899114149401600, 20717658479232000, 1347166133913600],
    (6, 6): [643438557425664000, 171663644984832000, 25075963680768000, 33345696384000],
    (6, 7): [907456443115622400, 254049745517568000, 39294568618905600, 989255659392000],
    (6, 8): [1323370644973977600, 382061650889318400, 51218989645824000],
    (6, 9): [2147596229915136000, 647039892635136000],
    (6, 10): [4219164272074752000],
    (7, 0): [20225680570368000, 11124124313702400, 6067704171110400],
    (7, 1): [505903929547161600, 135818705498112000, 9342723111321600],
    (7, 2): [590227718182502400, 156521364256857600, 8964434711232000],
    (7, 3): [677984698879488000, 178975199310336000, 9479024590464000],
    (7, 4): [780844603309056000, 207702403324416000, 12491252497152000],
    (7, 5): [878290255484928000, 227415471660748800, 7842907789516800],
    (7, 6): [1065354984633139200, 290707781075712000, 24369034917427200],
    (7, 7): [1212289461179596800, 308007528359731200, 4935163064832000],
    (7, 8): [1695028438591488000, 520993160303616000, 97236050655744000],
    (7, 9): [2013546530451456000, 512990193171456000],
    (7, 10): [4632117376094208000],
    (8, 1): [1463902747814707200, 156751449561907200],
    (8, 2): [1408877902688256000, 5024084921856000],
    (8, 3): [1607696059761792000, 148583659416192000],
    (8, 4): [1504982468081664000, 18240776446464000],
    (8, 5): [1657852750794240000, 160059342643200000],
    (8, 6): [1586508204279398400, 85951866999398400],
    (8, 7): [1747447873307136000, 246891536027136000],
    (8, 8): [1834280066691072000, 333723729411072000],
    (8, 9): [2143994894705664000, 643438557425664000],
    (8, 10): [3345240261242880000],
    (9, 1): [272100882493440000],
    (9, 4): [272100882493440000],
    (9, 6): [816302647480320000],
    (9, 7): [272100882493440000],
    (9, 8): [1632605294960640000],
    (9, 9): [816302647480320000],
    (9, 10): [2721008824934400000],
}

C_CELL = {
    (8, 0, 0, 0): 295021380359946240000,
    (8, 5, 0, 0): 22633915424440320000,
}


def xor_sums(labels):
    """Return bytearray of length 2^len(labels) where out[m] = XOR_{i: (m>>i)&1} labels[i]."""
    out = bytearray([0])
    for c in labels:
        out.extend(out.translate(bytes(i ^ c for i in range(256))))
    return out


def decode_word(g, t):
    """Decode (g, t) bit-planes into a 19-letter DNA string over {A, C, G, T}."""
    return "".join(LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)] for i in range(N))


def hamming_str(x, y):
    return sum(1 for a, b in zip(x, y, strict=True) if a != b)


def verify_lower_bound():
    assert N == 19 and D == 3 and W == 9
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

    # 4. Verify all 524,288 within-class vectors t: min distance >= 3 in every coset,
    #    and exact uniform coset size 16,384 across all 32 cosets.
    checks = xor_sums(B)
    high = xor_sums(A)
    assert len(checks) == len(high) == (1 << N)

    # Exclude all class-preserving differences of Hamming weight 1 and 2.
    for i in range(N):
        assert checks[1 << i] != 0
        for j in range(i):
            assert checks[(1 << i) | (1 << j)] != 0

    # Partition all 2^19 vectors t by syndrome checks[t] and verify exact coset sizes.
    coset_sizes = [0] * 32
    first_in_coset = [-1] * 32
    for t, syn in enumerate(checks):
        coset_sizes[syn] += 1
        if first_in_coset[syn] == -1:
            first_in_coset[syn] = t
    assert sum(coset_sizes) == (1 << N)
    assert all(sz == 16384 for sz in coset_sizes)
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

    # 5. Enumerate all 92,378 weight-9 GC masks, assign exact syndromes, and directly verify
    #    every single d_H(g, g') = 2 neighbor pair across all 73,903 kept GC masks!
    #    Store syndrome[g] in bytearray (0..31 for kept masks, 255 for dropped/other masks).
    syn_table = bytearray([255]) * (1 << N)
    res_counts = [0] * 5
    kept_masks = []
    # Compute weight-9 masks and mod-5 residues directly via exact enumeration.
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

    assert sum(res_counts) == comb(N, W) == 92378
    assert res_counts == [18478, 18475, 18475, 18475, 18475]
    assert len(kept_masks) == 73903

    # Direct exhaustive check on EVERY actual d_H(g, g') = 2 neighbor pair (g < g') among kept masks!
    # Precompute 32-bit forbidden-XOR mask for each pair (i, j).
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
        # Extract set bits (9) and clear bits (10).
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

    assert neighbor_pairs_checked > 2500000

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

    total_words = len(kept_masks) * 16384
    assert total_words == M_LOWER
    return total_words, res_counts, neighbor_pairs_checked, [w0, w1]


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
    # Validate all PSD and occupancy kernel indices and strictly positive integer weights.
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
    assert len(psd_terms) == 417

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

    # Evaluate score(r, j, t) across all 433 active relations (2*r + j + t >= D = 3).
    active_values = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(N - W - r + 1):
                if 2 * r + j + t >= D:
                    active_values.append(score(r, j, t))
    assert len(active_values) == 433
    max_active = max(active_values)
    zero_count = sum(1 for val in active_values if val == 0)
    neg_count = sum(1 for val in active_values if val < 0)
    assert max_active == 0 and zero_count == 428 and neg_count == 5

    s0 = score(0, 0, 0)
    assert s0 == 3422143115684581736448000
    cap = M_EXCL * s0 + M_EXCL * (M_EXCL - 1) * max_active
    floor_val = sum(coeff * collisions(a, b, c, d, M_EXCL) for a, b, c, d, coeff in cell_terms)
    margin = floor_val - cap
    assert margin == 2522858944071393607680000 and margin > 0

    # Hereditary exclusion: any code of size >= M_EXCL contains a subcode of size M_EXCL
    # with minimum distance >= D, which is impossible since floor_val > cap.
    upper = M_EXCL - 1
    assert upper == M_UPPER
    return upper, s0, max_active, floor_val, cap, margin


if __name__ == "__main__":
    lb, res_counts, nb_checked, sample_words = verify_lower_bound()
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
                "kept_gc_masks": 73903,
                "coset_size": 16384,
                "d2_neighbor_pairs_checked": nb_checked,
                "sample_d3_pair": sample_words,
            },
            "upper_bound_proof": {
                "excluded_size": M_EXCL,
                "psd_kernels": 417,
                "occupancy_cells": [[8, 5, 0, 0], [8, 0, 0, 0]],
                "active_relations": 433,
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
