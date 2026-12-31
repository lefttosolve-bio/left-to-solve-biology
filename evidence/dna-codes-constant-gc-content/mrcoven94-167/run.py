"""Exact integer certificate for ordinary constant-GC DNA code A_4^{GC}(20, 3, 10)."""
if not __debug__:
    raise SystemExit(1)

from functools import cache
import json
from math import comb, perm

N, D, W = 20, 3, 10
ALL = (1 << N) - 1
MOD = 5
LETTERS = "ATCG"

# Lower bound parameters: 5-bit binary Hamming parity-check B (coset size 2^15 = 32,768),
# linear GC-mask syndrome map A, mod-5 residue weights WT, 4-color subgroup offsets H_OFF,
# and exact 6-bit conflict-block MIS drop table DROP6 on S6 = (1, 4, 10, 2, 3, 12).
A = (4, 29, 29, 6, 1, 24, 29, 4, 17, 24, 1, 18, 30, 17, 18, 18, 24, 15, 4, 24)
B = (31, 4, 27, 9, 19, 3, 6, 11, 7, 14, 26, 15, 12, 21, 29, 22, 5, 20, 28, 23)
WT = (2, 1, 3, 4, 4, 1, 4, 1, 4, 3, 3, 2, 1, 3, 3, 0, 0, 0, 4, 2)
H_OFF = (0, 8, 16, 24)
S6 = (1, 4, 10, 2, 3, 12)
DROP6 = {
    (1, 2): (1, 32),
    (1, 4): (2, 16),
    (2, 0): (18,),
    (2, 1): (6, 9, 24, 36),
    (2, 3): (3, 17, 34, 48),
    (2, 4): (12,),
    (3, 0): (14, 28, 37, 41),
    (3, 2): (22, 26, 35, 49),
    (3, 3): (13, 44),
    (3, 4): (19, 50),
    (4, 1): (23, 27, 54, 58),
    (4, 2): (45,),
    (4, 3): (51,),
    (4, 4): (29, 39, 46, 57),
    (5, 0): (55, 59),
    (5, 3): (31, 62),
}

KEPT_MASKS_TARGET = 124354
COSET_SIZE = 32768
M_LOWER = KEPT_MASKS_TARGET * COSET_SIZE

# Upper bound parameters: exact pure-integer symmetrized association-scheme + occupancy-cell dual
# excluding any ordinary constant-GC code of size M_EXCL = 8,066,766,156.
M_EXCL = 8066766156
M_UPPER = 8066766155
UB_LCM = 13168189440000

DUAL_PSD = {
    (1, 0): [269377289839518, 4147595596006181, 29726218117924466, 131520798380423525, 401629363682281949, 896180194957203478, 1506272576503509600, 1925639749109217483, 1827836007761258826, 1115247850331348505],
    (1, 1): [4209355412195068, 60742450296564634, 406014104985061358, 1665877100367171883, 4686493192235063343, 9556224054823518164, 14516041021307024514, 16443658938571065777, 13111904737836722012, 4998159867717745837],
    (2, 0): [3420646301973837, 48714062732848542, 320233384755867712, 1286448360535158694, 3523683565318348958, 6950395086381471658, 10147497061529842647, 11007365145600747396, 8434468424530430008],
    (2, 1): [81057405071484754, 1081469634007154353, 6629547343594261755, 24704832116593552054, 62390492123713482391, 112608147617906384703, 148678010972594052326, 141909376698063551381, 86009252052218424708],
    (2, 2): [345223927965825044, 4244600084049030117, 23764423647747312537, 79999097976210412713, 180065987162271222855, 284826190282696102842, 321922503521819274254, 250115926504927665153, 93087676588079576135],
    (3, 0): [21115407293554672, 276541985251682466, 1654470027700313931, 5969373737626435552, 14439606393225641113, 24620347358731207460, 30245317825291339823, 26596488426743676287],
    (3, 1): [431049419376345014, 5277492965102559199, 29381911383085873348, 98166623458810373577, 218730475541060547674, 341399737200280699216, 379583312661737228079, 289925033431457465237],
    (3, 2): [3345894570027254142, 37571159656880254755, 189874139420437234005, 568424418481954239714, 1116320279436530197334, 1503160010922583198907, 1395260536151817344757, 807213940356914337438],
    (3, 3): [7495043977373403786, 76429309110035582190, 346049497703746754206, 911808825648731214008, 1539378573830783489183, 1725816807500643756730, 1263679030392633082073, 442547203645126176319],
    (4, 0): [81707994638673835, 968765285515760195, 5158521199585563554, 16173710818061743023, 32830758145162211144, 44575568440351682706, 40305611786361082618],
    (4, 1): [1487052820045315890, 16447953442412379511, 81385321345413914706, 236367394531427769758, 444094570291052526293, 560725308836971002218, 476990131867713844281],
    (4, 2): [10584280048525397383, 106660188338080817539, 474699588516212765651, 1218994029438968669796, 1978126737827278473201, 2087614948067851959361, 1407034997627366293678],
    (4, 3): [43894347439693608902, 398628403937888157070, 1572094930195733081080, 3493458592565124062385, 4739260864400691745868, 3970445454662944582299, 1920978026955118451238],
    (4, 4): [59369214550894999198, 474866841495997978994, 1602186918673706847018, 2906050891103184449959, 2961945109207598865428, 1595150050869583664966, 352566541036565382274],
    (5, 0): [228299852799478250, 2417403336018586030, 11201451513863728855, 29283299273500271908, 45763588587310437584, 39852274123852410523],
    (5, 1): [3723258095271576123, 36670988914526840577, 157645843771871222243, 382955678512943234489, 565084992791432041280, 500855614265844218674],
    (5, 2): [24290075554005937568, 216271599255828679023, 826761837087960223992, 1743126189974561855268, 2147418599521864319491, 1484387497171371943131],
    (5, 3): [93355775205026764674, 743570037684153440392, 2491120454931176553209, 4459767246584187774084, 4422076463546787458839, 2225751174490261716372],
    (5, 4): [233855061558350606586, 1623878534044888465156, 4572246056258485884171, 6427910569875891505532, 4281825243274205253055, 852640701080340839927],
    (5, 5): [214780425918231190599, 1288682555509387143593, 3006925962855236668383, 3221706388773467858982, 1288682555509387143593],
    (6, 0): [466969341720068873, 4262685399278141214, 16069562838535007761, 29855163963110079209, 19040400040939735858],
    (6, 1): [6829357461107762503, 57846742292189761641, 202852762560970678743, 359862273301865511239, 278184154293857390327],
    (6, 2): [40628505719814016375, 307704027600582112146, 941053491013608272434, 1384456144743336142454, 732123924145949404623],
    (6, 3): [144319605830680275294, 969694237499414766609, 2562048090090828222295, 3090607479575354651435, 1084647563307622079685],
    (6, 4): [333660949728939401033, 1930466923431720820263, 4170761871611742512914, 3574938747095779296784],
    (6, 5): [572747802448616508263, 2863739012243082541317, 5154730222037548574371, 3436486814691699049581],
    (6, 6): [357967376530385317665, 1503462981427618334192, 2147804259182311905988, 1002308654285078889461],
    (7, 0): [730259622423786242, 5457211847448398785, 14407839241175744523, 6434242112117949002],
    (7, 1): [9552027281718585736, 66182017216590976481, 165796927271982430230, 109852300503690871920],
    (7, 2): [51696924119702573750, 316204469174693231297, 668546485088253195374, 266012808564305445011],
    (7, 3): [170712785923088627745, 926003583169816337041, 1702067076342232782434, 595229141472020827620],
    (7, 4): [367841284948187337110, 1716495849928880208856, 2574308115661347173824, 489099662320333348940],
    (7, 5): [601085214736762020694, 2489353095811484620066, 3430487258005992789925, 1366195346516690856313],
    (7, 6): [719625838346832716887, 2599511622735146776534, 3201788107472259937263, 1483544700126410412472],
    (7, 7): [351430822487007818718, 1143495752668664263308, 1321902323083945877616, 529837392902289433026],
    (8, 0): [804953095372559577, 4024765476862797884],
    (8, 1): [9426811028005013854, 44392585155005270647, 15775484231861666433],
    (8, 2): [46235967810212712830, 188132583573157100052, 22320986326143741124],
    (8, 3): [143922445343468600278, 539344637795570730750, 213696474560583778668],
    (8, 4): [293540481302341811414, 981354741346044114893, 503666487195093403249],
    (8, 5): [469391242055456716138, 1527664896823353153238, 1416747166738845451566],
    (8, 6): [547623115731366168828, 1664213449065674891147, 1706901652808827660471],
    (8, 7): [518183933002481389578, 1459077372243550728030, 1363602945479657287326],
    (8, 8): [178308583828465166909, 419864809029200220048, 241556225200735053139],
    (9, 0): [568202184968865584],
    (9, 1): [6068138723723020741, 3475051866309284143],
    (9, 2): [27518542754225385084, 15595555445011470574],
    (9, 3): [86884012137008989185, 130898249585215834075],
    (9, 4): [179518628161723395290, 361177015909569736411],
    (9, 5): [298514979414415468889, 776640144011306709116],
    (9, 6): [346243962951800177911, 907686016433353621424],
    (9, 7): [308516298018399737815, 720996107466407603352],
    (9, 8): [185860752127323376563, 320583307607448850602],
    (9, 9): [38378508474179502786, 35537497549335174868],
    (10, 1): [414235509621236949],
    (10, 2): [3357776581300622688],
    (10, 3): [24973463323423381244],
    (10, 4): [71053391756695069994],
    (10, 5): [142106783513390139988],
    (10, 6): [166151303131876492345],
    (10, 7): [133060126878599185355],
    (10, 8): [64492148179631537057],
    (10, 9): [18428679435483870968],
    (10, 10): [1132117992561683599],
}

DUAL_CELLS = {
    (8, 3, 0, 7): 686595814410787021864,
    (8, 4, 1, 0): 1939463458027061192003,
    (9, 4, 0, 6): 7373940727562151786132,
}


def xor_sums(labels):
    """Return 2^len(labels) bytearray of subset XOR sums over GF(2)^5."""
    out = bytearray([0])
    for c in labels:
        out.extend(out.translate(bytes(i ^ c for i in range(256))))
    return out


def decode_word(g_mask, t_mask):
    """Map two 20-bit masks (g_mask, t_mask) to a length-20 DNA word in {A,C,G,T}."""
    return "".join(
        LETTERS[((g_mask >> i) & 1) << 1 | ((t_mask >> i) & 1)]
        for i in range(N)
    )


def hamming_dna(w1, w2):
    """Exact Hamming distance between two DNA strings."""
    assert len(w1) == len(w2) == N
    return sum(1 for c1, c2 in zip(w1, w2) if c1 != c2)


def verify_lower_bound():
    """Certify every constraint of the 4,074,831,872-word GC(20, 3, 10) code."""
    assert N == 20 and D == 3 and W == 10
    assert len(A) == len(B) == len(WT) == N
    assert len(H_OFF) == 4 and len(S6) == 6
    assert len(LETTERS) == 4 and set(LETTERS) == set("ACGT")
    assert all(0 <= a < 32 for a in A)
    assert all(0 < b < 32 for b in B) and len(set(B)) == N
    assert all(0 <= w < MOD for w in WT)
    assert all(0 <= h < 32 for h in H_OFF) and len(set(H_OFF)) == 4
    assert len(set(S6)) == 6 and all(0 <= i < N for i in S6)

    # 1. Certify bit-plane encoding: bit g_i determines GC membership, (g_i, t_i) gives bijection to ACGT.
    for g1 in range(2):
        for t1 in range(2):
            c1 = LETTERS[(g1 << 1) | t1]
            assert (c1 in "CG") == bool(g1)
            for g2 in range(2):
                for t2 in range(2):
                    c2 = LETTERS[(g2 << 1) | t2]
                    assert (c1 != c2) == ((g1 != g2) or (t1 != t2))

    # 2. Certify B generates a [20, 15, 3]_2 code and partitions 2^20 into 32 exact cosets of size 32,768.
    checks = xor_sums(B)
    assert len(checks) == 1 << N
    for i in range(N):
        assert checks[1 << i] == B[i] != 0
        for j in range(i):
            assert checks[(1 << i) | (1 << j)] == (B[i] ^ B[j]) != 0
    coset_counts = [0] * 32
    coset_sample_t = [-1] * 32
    for t, syn in enumerate(checks):
        coset_counts[syn] += 1
        if coset_sample_t[syn] == -1:
            coset_sample_t[syn] = t
    assert all(cnt == COSET_SIZE for cnt in coset_counts)
    assert sum(coset_counts) == 1 << N

    # Exhibit an explicit weight-3 triple in ker(B), proving minimum within-fiber distance equals 3.
    wt3_triple = None
    for i in range(N):
        for j in range(i + 1, N):
            for k in range(j + 1, N):
                if (B[i] ^ B[j] ^ B[k]) == 0:
                    wt3_triple = (i, j, k)
                    break
            if wt3_triple is not None:
                break
        if wt3_triple is not None:
            break
    assert wt3_triple is not None
    t_wt3 = (1 << wt3_triple[0]) | (1 << wt3_triple[1]) | (1 << wt3_triple[2])
    assert t_wt3.bit_count() == 3 and checks[t_wt3] == 0

    # 3. Exhaustively audit all 1,520 ordered (i, j, r1) GC-mask transitions (r1, r2 in 0..3).
    # For any two masks g, g' differing at positions i (1->0) and j (0->1), d_DNA >= 3 holds iff
    # A(g) ^ H[r1] ^ A(g') ^ H[r2] not in {0, B[i], B[j], B[i] ^ B[j]}.
    bad_transitions = []
    s6_set = set(S6)
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            for r1 in range(4):
                r2 = (r1 - WT[i] + WT[j]) % MOD
                if r2 == 4:
                    continue
                diff_syn = A[i] ^ A[j] ^ H_OFF[r1] ^ H_OFF[r2]
                if diff_syn in (0, B[i], B[j], B[i] ^ B[j]):
                    bad_transitions.append((i, j, r1, r2))
                    assert i in s6_set and j in s6_set
                    assert (r1 == 0 and r2 == 3) or (r1 == 3 and r2 == 0)
    assert len(bad_transitions) == 8

    # Certify that on the 6-bit conflict block S6, DROP6 eliminates EVERY bad transition.
    w6 = tuple(WT[i] for i in S6)
    bad_local = tuple((S6.index(i), S6.index(j), r1, r2) for (i, j, r1, r2) in bad_transitions)
    for (k6, r_rest), dropped in DROP6.items():
        assert 0 <= k6 <= 6 and 0 <= r_rest < MOD
        assert len(dropped) == len(set(dropped))
        for m in dropped:
            assert 0 <= m < 64 and m.bit_count() == k6
            r = (r_rest + sum(w6[t] for t in range(6) if (m >> t) & 1)) % MOD
            assert r in (0, 3)

    for k6 in range(7):
        for r_rest in range(MOD):
            dropped = set(DROP6.get((k6, r_rest), ()))
            kept_r = {}
            for m in range(64):
                if m.bit_count() != k6:
                    continue
                r = (r_rest + sum(w6[t] for t in range(6) if (m >> t) & 1)) % MOD
                if r < 4 and m not in dropped:
                    kept_r[m] = r
            for m, r1 in kept_r.items():
                for a_loc, b_loc, br1, br2 in bad_local:
                    if r1 == br1 and ((m >> a_loc) & 1) and not ((m >> b_loc) & 1):
                        m2 = m ^ (1 << a_loc) ^ (1 << b_loc)
                        assert m2 not in kept_r

    # 4. Exhaustively enumerate all C(20, 10) = 184,756 GC masks via Gosper's hack,
    # apply the exact syndrome + DROP6 rule, and verify zero bad-transition edges directly.
    high = xor_sums(A)
    assert len(high) == 1 << N
    s6_pos = S6
    rest_pos = tuple(i for i in range(N) if i not in s6_set)
    # Precompute bit-position weights for fast exact mask evaluation.
    kept_res = bytearray(1 << N)
    kept_masks = []
    res_counts = [0] * MOD
    g = (1 << W) - 1
    limit = 1 << N
    total_gc_masks = 0
    while g < limit:
        total_gc_masks += 1
        r_rest = 0
        for i in rest_pos:
            if (g >> i) & 1:
                r_rest += WT[i]
        r_rest %= MOD
        m6 = 0
        k6 = 0
        r6 = 0
        for t, pos in enumerate(s6_pos):
            if (g >> pos) & 1:
                m6 |= 1 << t
                k6 += 1
                r6 += WT[pos]
        r = (r_rest + r6) % MOD
        if r < 4 and m6 not in DROP6.get((k6, r_rest), ()):
            kept_res[g] = r + 1
            kept_masks.append(g)
            res_counts[r] += 1
        c = g & -g
        x = g + c
        g = (((x ^ g) >> 2) // c) | x

    assert total_gc_masks == comb(N, W) == 184756
    assert len(kept_masks) == KEPT_MASKS_TARGET == 124354
    assert sum(res_counts) == KEPT_MASKS_TARGET and res_counts[4] == 0

    # Direct check on every kept mask against all 8 bad (i, j, r1 -> r2) transitions.
    bad_flip = tuple(((1 << i) | (1 << j), 1 << i, 1 << j, br1 + 1) for (i, j, br1, _) in bad_transitions)
    for g in kept_masks:
        r1_tag = kept_res[g]
        for flip_ij, bit_i, bit_j, br1_tag in bad_flip:
            if r1_tag == br1_tag and (g & bit_i) and not (g & bit_j):
                assert not kept_res[g ^ flip_ij]

    # 5. Concrete decoded DNA codewords and explicit minimum-distance witness pair.
    g0 = kept_masks[0]
    r0 = sum(WT[i] for i in range(N) if (g0 >> i) & 1) % MOD
    s0 = high[g0] ^ H_OFF[r0]
    t0 = coset_sample_t[s0]
    t1 = t0 ^ t_wt3
    assert checks[t0] == s0 and checks[t1] == s0
    w0 = decode_word(g0, t0)
    w1 = decode_word(g0, t1)
    assert len(w0) == len(w1) == N
    assert sum(1 for ch in w0 if ch in "CG") == W
    assert sum(1 for ch in w1 if ch in "CG") == W
    assert hamming_dna(w0, w1) == D

    # Also spot-check a kept pair of masks at GC Hamming distance 2.
    g_nb = None
    for i in range(N):
        if not ((g0 >> i) & 1):
            continue
        for j in range(N):
            if (g0 >> j) & 1:
                continue
            cand = g0 ^ (1 << i) ^ (1 << j)
            if kept_res[cand]:
                g_nb = cand
                break
        if g_nb is not None:
            break
    assert g_nb is not None
    r_nb = sum(WT[i] for i in range(N) if (g_nb >> i) & 1) % MOD
    s_nb = high[g_nb] ^ H_OFF[r_nb]
    t_nb = coset_sample_t[s_nb]
    w_nb = decode_word(g_nb, t_nb)
    assert sum(1 for ch in w_nb if ch in "CG") == W
    assert hamming_dna(w0, w_nb) >= D

    total_words = len(kept_masks) * COSET_SIZE
    assert total_words == M_LOWER == 4074831872
    return {
        "kept_gc_masks": len(kept_masks),
        "total_gc_masks": total_gc_masks,
        "coset_size": COSET_SIZE,
        "residue_counts": res_counts[:4],
        "bad_transitions_audited": len(bad_transitions),
        "wt3_kernel_triple": list(wt3_triple),
        "sample_d3_pair": [w0, w1],
        "sample_cross_mask_word": w_nb,
        "sample_cross_mask_distance": hamming_dna(w0, w_nb),
    }


@cache
def kraw(n, a, j):
    """Exact integer binary Krawtchouk polynomial K_a(j; n)."""
    return sum(((-1) ** i) * comb(j, i) * comb(n - j, a - i) for i in range(a + 1))


@cache
def contrast(a, b, ell, r):
    """Exact integer Eberlein/Johnson contrast factor on S(20, 10)."""
    return sum(
        ((-1) ** i)
        * comb(ell, i)
        * perm(W - r - a, ell - i)
        * perm(N - W - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def kernel(idx, r, j, t):
    """Exact integer PSD or occupancy-cell kernel at distance type (r, j, t)."""
    a, b, *tail = idx
    u, v = W - r, N - W - r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)
    (ell,) = tail
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def collisions(idx, m):
    """Exact Jensen/convexity lower bound on squared occupancy counts over cells."""
    a, b, c, d = idx
    num_cells = (
        comb(N, a)
        * comb(N - a, b)
        * comb(N - a - b, c)
        * comb(N - a - b - c, d)
        * (1 << (a + b))
    )
    hits = m * comb(W, a) * comb(N - W, b) * comb(W - a, c) * comb(N - W - b, d)
    q, rem = divmod(hits, num_cells)
    return (num_cells - rem) * q * q + rem * (q + 1) * (q + 1)


def verify_upper_bound():
    """Certify A_4^{GC}(20, 3, 10) <= 8,066,766,155 via exact pure-integer dual."""
    raw = {
        (a, b, ell): val
        for (a, b), row in DUAL_PSD.items()
        for ell, val in enumerate(row)
        if val
    }
    raw.update(DUAL_CELLS)

    coeff = {}
    for idx, val in raw.items():
        a, b, *tail = idx
        assert 0 <= a <= W and 0 <= b <= N - W and val > 0
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W - a, N - W - b)
        else:
            c, d = tail
            assert 0 <= c <= W - a and 0 <= d <= N - W - b
        diag = kernel(idx, 0, 0, 0)
        assert diag > 0
        scaled, rem = divmod(val * UB_LCM, diag)
        assert rem == 0 and scaled > 0
        coeff[idx] = scaled

    def score(r, j, t):
        return sum(
            c * (kernel(idx, r, j, t) + kernel(idx, r, t, j))
            for idx, c in coeff.items()
        )

    active_values = [
        score(r, j, t)
        for r in range(W + 1)
        for j in range(W - r + 1)
        for t in range(N - W - r + 1)
        if 2 * r + j + t >= D
    ]
    assert len(active_values) == 499

    s0 = score(0, 0, 0)
    mx = max(active_values)
    cap = M_EXCL * s0 + M_EXCL * (M_EXCL - 1) * mx
    floor_val = 2 * sum(coeff[idx] * collisions(idx, M_EXCL) for idx in DUAL_CELLS)
    margin = floor_val - cap

    assert s0 == 5240296986267596797602924150620160000
    assert mx == 237027409920000
    assert margin == 30783060979307405591811519283200000
    assert floor_val > cap
    assert M_UPPER == M_EXCL - 1 == 8066766155

    return {
        "excluded_size": M_EXCL,
        "upper_bound": M_UPPER,
        "active_triples_checked": len(active_values),
        "psd_terms": len(raw) - len(DUAL_CELLS),
        "occupancy_cells": [list(k) for k in sorted(DUAL_CELLS)],
        "score_diag": str(s0),
        "score_max_active": str(mx),
        "margin": str(margin),
    }


if __name__ == "__main__":
    lb_info = verify_lower_bound()
    ub_info = verify_upper_bound()
    summary = json.dumps(
        {
            "problem": "dna-codes-constant-gc-content",
            "table": "GC",
            "n": N,
            "d": D,
            "w": W,
            "lower_bound": M_LOWER,
            "upper_bound": M_UPPER,
            "lb_certificate": lb_info,
            "ub_certificate": ub_info,
        },
        separators=(",", ":"),
    )
    claim = json.dumps({"interval": [str(M_LOWER), str(M_UPPER)]})
    assert len(summary) + len(claim) + 2 < 950000
    print(summary)
    print(claim)
