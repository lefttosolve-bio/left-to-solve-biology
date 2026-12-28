import json
from itertools import combinations
import numpy as np

# 15-site window W subset Z^2: {|x|+|y|<=2} union {(2,1), (1,2)}
W = [
    (-2, 0), (-1, -1), (-1, 0), (-1, 1),
    (0, -2), (0, -1), (0, 0), (0, 1), (0, 2),
    (1, -1), (1, 0), (1, 1), (2, 0),
    (2, 1), (1, 2),
]
LAM_NUM = 369
LAM_DEN = 1000
D = 1000000
# Exact dual weights (row_index, w_int) with w_row = w_int / D
DUAL_WEIGHTS = [[0, -9411707], [4, 115368938], [7, 159044977], [9, -1211384531], [10, 168466684], [12, 787317346], [14, -14774098], [15, 577522506], [19, -20000], [21, 63760211], [26, -20000], [27, -313209310], [28, -313229310], [29, -10000], [31, -210311489], [36, 748011], [42, -177120380], [43, 1333086182], [44, -168466684], [46, -787317346], [47, -20000], [49, -5853396], [51, 22082420], [53, -17154536], [54, 925513], [57, -50426487], [61, -290451828], [64, 13874084], [65, 626213654], [66, -7337717], [68, 48883108], [69, -63853920], [71, -57167698], [73, -20000], [79, 631118233], [81, 84818769], [83, -419977675], [84, -298054365], [87, -20000], [90, -16380165], [91, -8340943], [92, 20145667], [95, 1914722], [96, 2916570], [98, 20000], [100, 219723196], [102, 11651985], [105, 200326237], [109, 20000], [110, -29866139], [111, -467166896], [112, 17327393], [113, -329319870], [115, -37806263], [116, -529209785], [119, 317811522], [122, 20000], [123, 313229310], [124, 313209310], [126, 20000], [127, 10000], [134, 35458529], [140, -123756039], [142, 76913722], [144, 2953028], [146, 8430760], [151, 17374447], [153, -18303855], [155, 1854920], [156, -925513], [161, -35333396], [163, 48959139], [166, 219713196], [167, 211033989], [172, 40285061], [177, -13874084], [179, -810714558], [181, 279038305], [182, 7337717], [183, 39277087], [185, 14031997], [187, -61646596], [189, 8495933], [190, 48519778], [192, 3930919], [196, 20000], [197, 925513], [200, 15258912], [201, -5736887], [202, -51506378], [205, 23148667], [208, 4985350], [209, 2515648], [210, 6381744], [211, 4802809], [213, 1481264], [217, 2719000], [219, 466459], [221, -2845803], [223, 6462746], [225, 874432], [228, -6216504], [229, -3545600], [230, 1975665], [231, -1206376], [237, -104041], [241, 2674127], [244, -900692], [245, -1354005], [246, 5710601], [247, 534851], [248, -8313507], [249, 1343500], [253, -497129], [255, 206251], [259, 3295781], [264, -2144299], [265, -228027], [266, 5164478], [267, 2199431], [268, 1715717], [269, -8286203], [271, -1625821], [275, -398427], [276, 766977], [277, -572378], [280, -30000], [284, -5770642], [286, -7882401], [292, 3425653], [294, -6287772], [295, -1315979], [296, 1315979], [297, 4326917], [298, -5613853], [299, 18188363], [300, -2859200], [302, 3398448], [304, -925513], [309, -524386710], [311, -84818769], [313, 313246152], [314, 298054365], [319, -1295979], [321, 1420020], [322, -4615441], [327, 14779965], [328, 1551704], [329, 1895542], [330, 7568669], [331, -5167187], [332, -11604979], [338, -1368191], [339, 1111210], [340, -5667360], [341, -2425752], [342, -490818], [344, -2643875], [346, -680615], [349, -6544260], [351, 5671266], [352, 1456292], [354, -1798912], [357, 2711705], [359, -2503341], [360, -1304005], [362, -6039778], [364, -2516613], [366, 1710629], [367, -1315979], [368, 9378882], [369, 2071710], [372, -601226], [376, -5667987], [378, 9099183], [379, -1241622], [380, -1300047], [381, -3450051], [383, -370873], [385, -389649], [386, 1666156], [390, 6244225], [392, 43613157], [393, 3912191], [399, 40609792], [402, 1331129], [404, 34811190], [405, -253409303], [406, 55443013], [409, 23765734], [411, 18072222], [412, -8383006], [414, 29119534], [416, -1587072], [417, 1645821], [418, -925513], [420, 1838433], [423, 15502704], [425, -2268535], [427, -8363006], [428, -8575316], [431, 647406], [435, -2031278], [436, 1114021], [437, -5867915], [439, -2146150], [440, -956860], [442, -819627], [444, 2442263], [446, 1380811], [448, -1145852], [451, 2685900], [452, -3923159], [455, -568188], [460, 7278643], [461, -3611271], [462, 555668], [463, -415637], [464, 1442516], [466, 632413], [468, 1973178], [470, -3830803], [472, 1368941], [474, 25533082], [475, 297714358], [478, 70152886], [479, -10826836], [488, -456495079], [489, 272498821], [490, 23451752], [491, -36479818], [492, 48634934], [493, -183219730], [494, -140488788], [495, 36329597], [496, 111681252], [498, -91975769], [499, 7924821], [500, -110921770], [502, 51693422], [503, -8475094], [504, -1066798572], [506, 289345164], [507, -48776888], [508, 79350645], [510, -283157947], [511, 31243955], [520, 848805718], [521, -153038858], [522, -99843], [523, 25169735], [524, -228137739], [525, 74992144], [526, 61832709], [527, -20267453], [528, -29293863], [530, 30839523], [531, -5075975], [532, 39195915], [534, -22073468], [535, 3399295]]


def canon_shape(pts):
    best = None
    for sx in (1, -1):
        for sy in (1, -1):
            for swap in (False, True):
                t = []
                for x, y in pts:
                    nx, ny = sx * x, sy * y
                    if swap:
                        nx, ny = ny, nx
                    t.append((nx, ny))
                mx = min(p[0] for p in t)
                my = min(p[1] for p in t)
                t = tuple(sorted((p[0] - mx, p[1] - my) for p in t))
                if best is None or t < best:
                    best = t
    return best


def main():
    nW = len(W)
    pos_to_idx = {p: i for i, p in enumerate(W)}
    core_idx = [
        i for i, (x, y) in enumerate(W)
        if all((x + dx, y + dy) in pos_to_idx for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)))
    ]
    assert len(core_idx) == 6

    # Reflection symmetry x <-> y reduces 2^15 = 32768 states to 16640 orbits (counts in {1, 2})
    perm_swap = [pos_to_idx[(y, x)] for x, y in W]
    N = 1 << nW
    sts = np.arange(N, dtype=np.int32)
    mapped = np.zeros(N, dtype=np.int32)
    for i, p in enumerate(perm_swap):
        mapped |= ((sts >> i) & 1) << p
    min_st = np.minimum(sts, mapped)
    reps, inv_idx, counts = np.unique(min_st, return_inverse=True, return_counts=True)
    n_orb = len(reps)

    # Exact orbit density sum: 6 * dens[o] = sum_{i in core} bit_i(rep[o])
    dens_num = np.zeros(n_orb, dtype=np.int64)
    for idx in core_idx:
        dens_num += (reps >> idx) & 1

    # Build the exact list of translation-invariance rows (sizes 1, 2, 3)
    trans_pairs = []
    for sz in (1, 2, 3):
        groups = {}
        for comb in combinations(range(nW), sz):
            sh = canon_shape([W[i] for i in comb])
            groups.setdefault(sh, []).append(comb)
        for sh, clist in groups.items():
            if len(clist) <= 1:
                continue
            m0 = sum(1 << i for i in clist[0])
            s0 = np.bincount(inv_idx, weights=((sts & m0) == m0).astype(np.int64), minlength=n_orb)
            for c1 in clist[1:]:
                m1 = sum(1 << i for i in c1)
                s1 = np.bincount(inv_idx, weights=((sts & m1) == m1).astype(np.int64), minlength=n_orb)
                # Row entry is (s1 - s0) / counts; nonzero iff s1 != s0
                if not np.array_equal(s1, s0):
                    # Store 2 * row = (s1 - s0) * (2 // counts) as exact integer vector
                    trans_pairs.append((s1 - s0) * (2 // counts))

    n_trans = len(trans_pairs)

    # Build stationarity rows for all 2^6 - 1 = 63 non-empty subsets S of core_idx
    nbr_indices = {
        i: [pos_to_idx[(W[i][0] + dx, W[i][1] + dy)] for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))]
        for i in core_idx
    }
    stat_rows = []
    for S_bits in range(1, 1 << len(core_idx)):
        S_sites = [core_idx[k] for k in range(len(core_idx)) if (S_bits >> k) & 1]
        S_mask = sum(1 << i for i in S_sites)
        vc = np.zeros(N, dtype=np.int64)
        vl = np.zeros(N, dtype=np.int64)
        for i in S_sites:
            other_mask = S_mask ^ (1 << i)
            vc -= ((sts & S_mask) == S_mask)
            has_other_not_i = ((sts & S_mask) == other_mask)
            nbr_sum = np.zeros(N, dtype=np.int64)
            for j in nbr_indices[i]:
                nbr_sum += (sts >> j) & 1
            vl += has_other_not_i * nbr_sum
        sc = np.bincount(inv_idx, weights=vc, minlength=n_orb)
        sl = np.bincount(inv_idx, weights=vl, minlength=n_orb)
        # 2 * LAM_DEN * row = (LAM_DEN * sc + LAM_NUM * sl) * (2 // counts)
        stat_rows.append((LAM_DEN * sc + LAM_NUM * sl) * (2 // counts))

    # Accumulate exact integer sum S = 6 * 2 * LAM_DEN * D * (A^T w - dens)
    # Using Python big-int object array to prevent any 64-bit overflow.
    total_scaled = np.zeros(n_orb, dtype=object)
    for row_idx, w_int in DUAL_WEIGHTS:
        if row_idx < n_trans:
            # 6 * LAM_DEN * (2 * row) * w_int
            total_scaled += (6 * LAM_DEN * w_int) * trans_pairs[row_idx].astype(object)
        else:
            # 6 * (2 * LAM_DEN * row) * w_int
            total_scaled += (6 * w_int) * stat_rows[row_idx - n_trans].astype(object)

    # Subtract 6 * 2 * LAM_DEN * D * dens = 2 * LAM_DEN * D * dens_num
    total_scaled -= (2 * LAM_DEN * D) * dens_num.astype(object)

    # At all-zeros orbit (index 0, reps[0] == 0), total_scaled[0] == 0;
    # for all j >= 1, total_scaled[j] >= 0 proves A^T w >= dens everywhere,
    # hence every translation-invariant stationary measure has rho <= 0, so rho = 0.
    assert reps[0] == 0
    assert total_scaled[0] == 0
    min_slack = min(total_scaled[1:])
    assert min_slack >= 0, f"Dual certificate failed: min_slack={min_slack}"

    print(json.dumps({"interval": [f"{LAM_NUM}/{LAM_DEN}", "2"]}))


if __name__ == "__main__":
    main()
