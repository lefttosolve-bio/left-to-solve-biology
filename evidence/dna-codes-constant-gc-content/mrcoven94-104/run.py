"""One ordinary constant-GC entry, with an explicit dictionary and integer dual."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M, UPPER = 14, 3, 7, 1788928, 3095640
B = (1, 3, 6, 4, 11, 13, 15, 9, 10, 5, 7, 8, 12, 2)
# Five hex digits per group: four for GC mask, one for low row.
GROUPS = (
    "007f900dfb00fb100fe3013fa017bd017ef019f801b7401bd101cfe01dbf01ded01e7201ed7"
    "01f5001fa7025fd02771027d402af902bb802bea02d7302dd602ebe02eec02f3902f6b02f9c"
    "02fce031fe03372033d7034f8035b9035eb03674036d1037350376703790037c203970039d5"
    "03abd03aef03b5903bae03c7603cd303ce403d3703d6503d9203dc003e5f03ea803f1e03f4c"
    "043f5046f3047b2047e0049f704b7b04bde04cf104db004de204e7d04ed804f5f04fa8052f0"
    "053b1053e30557a055df056b7056e505753057a4058f2059b3059e105a7e05adb05b3f05b6d"
    "05b9a05bc805cb505ce705d5105da605e3905e6b05e9c05ece05f2a05f8f061f10637d063d8"
    "064f7065b6065e40667b066de0673a067680679f067cd0697f069da06abb06ae006b5606c79"
    "06cdc06d3806d6a06d9d06dcf06e5006ea706f1106f43070f4071b5071e707278072dd07339"
    "0736b0739c073ce074b3074e107557075a00763f0766d0769a076c80772c077890787a078df"
    "0793b079690799e079cc07a5307a9007aa407b1207b4007c3d07c6f07c9807cca07d2e07d8b"
    "07e4607f07085ff086f008773087d608afb08bba08be808d7108dd408ebc08eee08f3b08f69"
    "08f9e08fcc091fc092f309370093d5095bb095e9096b4096e6097370976509792097c009972"
    "099d709abf09aed09b5b09bac09c7409cd109d3509d6709d9009dc209e5d09eaa09f1c09f4e"
    "0a2fd0a3bc0a3ee0a5770a5b00a5d20a6ba0a6e80a75e0a7a90a8ff0a9be0a9ec0aa730aad6"
    "0ab320ab600ab970abc50acb80acea0ad5c0adab0ae340ae660ae910aec30af270af820b174"
    "0b1d10b2b90b2eb0b35d0b3660b3aa0b4720b4d70b5330b5610b5960b5c40b65b0b6ac0b71a"
    "0b7480b8bb0b8e90b95f0b9a80ba370ba650ba920bac00bb240bb810bc590bcae0bd180bd4a"
    "0be220be870c1f30c37f0c3da0c4f50c5b40c5e60c6790c6dc0c7380c76a0c79d0c7cf0c97d"
    "0c9d80cab00cae20cb540cba30cc7b0ccde0cd3a0cd680cd9f0cdcd0ce520cea50cf130cf41"
    "0d0f60d1b70d1e50d27a0d2df0d33b0d3690d39e0d3cc0d4b10d4e30d5550d5a20d63d0d66f"
    "0d6980d6ca0d72e0d78b0d8780d8dd0d9390d96b0d99c0d9ce0da510daa60db100db420dc3f"
    "0dc6d0dc9a0dcc80dd2c0dd890de160de440df050e17b0e1de0e2b60e2e40e3520e3a50e47d"
    "0e4d80e53c0e56e0e5990e5cb0e6540e6a30e7150e7470e8b40e8e60e9500e9a70ea380ea6a"
    "0ea9d0eacf0eb2b0eb8e0ec560eca10ed170ed450ee2d0ee880f07e0f0db0f13f0f16d0f19a"
    "0f1c80f2570f2a00f3160f3440f4390f46b0f49c0f4ce0f52a0f58f0f6100f6420f8550f8a2"
    "0f9140f9460fa2e0fa8b0fb0c0fc120fc400fe0a103fb106fd107bc107ee109f910b7510bd0"
    "10cff10dbe10dec10e7310ed610f3210f6010f9710fc5112fe11379113dc11577115b2115d5"
    "115e01167f116da1175d117aa118fc1197b119de11ab611ae411b3111b6311b9411bc611c7d"
    "11cd811d5f11da811e3711e6511e9211ec011f2411f8e121ff123b5123e7124f91257e125db"
    "126b3126e1127341276612791127c3129b7129e512a7a12adf12b5812baf12cb112ce312d36"
    "12d6412d9312dc112e5e12ea912ec412f1f12f4d130fa131bb131e913276132d31333713365"
    "13392133c0134bd134ef13559135ae136311366313694136c61372213874138d11393513967"
    "13990139c213a5d13a6213aaa13b1c13b4e13c3313c6113c9613d2013d8513e1a13e4813e81"
    "13f09142f114376143d314578145bd145ef14670146d514752147a5148f314974149d114ab9"
    "14aeb14b3e14b6c14b9b14ba114bc914c7214cd714d5014da714e3814e6a14e9d14ecf14f2b"
    "152b5152e715351153a61547e154db1553f1556d1559a155c815657156a01571615744158b7"
    "158e515953159a415a3b15a5415a6915a9e15acc15b2815b8d15c5515ca215d1415d4615e2e"
    "15e8b160f5161b4161e616279162dc163381636a1639d163cf164b2164e016556165a11663e"
    "1666c1669b166c91672d167881687b168de1693a169681699f169cd16a5216aa516b1316b41"
    "16c3c16c6e16c9916ccb16d2f16d8a16e1516f0617077170d217155171a21723d1726f17298"
    "172ca1731f1734d17453174a41752317586176191764b1783f1786d1789a178c81791d1794f"
    "17a2717a8217b0517c1b17c4917e03181fd18372183b7183e5184fb1857c185d9186b1186e3"
    "187361876418793187c1189b5189e718a7818add18b5a18bad18cb318ce118d3418d6618d91"
    "18dc318e5c18eab18f1d18f4f190f8191b9191eb19274192d1193351936719390193c2194bf"
    "194ed1955b195ac196331966119696196c4197201978519876198d3199371996519992199c0"
    "19a5f19aa819b1e19b4c19c3119c6319c9419cc619d2219d8719e1819e4a19f0b1a1d01a2b8"
    "1a2ea1a35c1a3ab1a4731a4d61a5321a5601a5971a5c51a65a1a6ad1a71b1a7491a8ba1a8e8"
    "1a95e1a9a91aa361aa641aa931aac11ab251ab801ac581acaf1ad191ad4b1ae231ae861b0b6"
    "1b0e41b1311b1631b1941b1c61b2591b2ae1b3291b38c1b4301b4651b4921b4c01b5151b547"
    "1b62f1b68a1b70d1b85b1b8ac1b92b1b98e1ba111ba431bc2d1bc881bd0f1c0f71c1b61c1e4"
    "1c27b1c2de1c33a1c3681c39f1c3cd1c4b01c4e21c5541c5a31c63c1c66e1c6991c6cb1c72f"
    "1c78a1c8791c8dc1c9381c96a1c99d1c9cf1ca501caa71cb111cb431cb881cc3e1cc6c1cc9b"
    "1ccc91cd2d1ce171ce451ce8e1cf041d0751d0d01d1571d1a01d23f1d26d1d29a1d2a21d2c8"
    "1d31d1d34f1d4511d4a61d5211d5841d61b1d6491d83d1d86f1d8981d8ca1d91f1d94d1da25"
    "1da801db071dc191dc4b1de011e0b91e0eb1e13e1e16c1e19b1e1c91e2561e2a11e3261e383"
    "1e4381e46a1e49d1e4cf1e51a1e5481e6201e6851e7021e8541e8951e8a31e9241e9811ea1e"
    "1ea4c1ec221ec871ed001f03b1f0691f09e1f0cc1f1281f18d1f2121f2401f3011f42e1f48b"
    "1f6071f8101f8421f9031fc05203f1206f720770207d5209f320bb920beb20cf520d7220dd7"
    "20ebf20eed20f3820f6a20f9d20fcf211ff21373213d6214f9215b8215ea21675216d021734"
    "2176621791217c321971219d421abc21aee21b5821baf21c7721cd221d3621d6421d9321dc1"
    "21e5e21e6821ea921f1f21f4d222fe223bf223ed22574225d1226b9226eb2275d227aa228fc"
    "229bd229ef22a7022ad522b3122b6322b9422bc622cbb22ce922d5f22da822e3722e6522e92"
    "22ec022f2422f81230f023177231d2232ba232e82333d2336f23398233ca23471234d423553"
    "235a42363b236692369e236cc237192374b238b8238ea2393f2396d2399a239c823a5723aa0"
    "23b2723b8223c3923c6b23c9c23cce23d1b23d4923e2123e8423f03241f02437c243d9244f6"
    "245b7245e52467a246df2473b247692479e247cc2497e249db24ab324ae124b5724ba024c78"
    "24cdd24d3924d6b24d9c24dce24e5124ea624f1024f42251b4251e625279252dc2535b253ac"
    "254b2254e0255352556725590255c22565d256aa2572d257882587b258de25959259ae25a31"
    "25a6325a9425ac625b1325b4125c5f25ca825d2f25d8a25e1525e47260ff26178261dd262b5"
    "262e7263322636026397263c52647e264db2655c265ab266342666626691266c32671626744"
    "268b7268d9268e5269302696226995269c726a5826aaf26b2826b8d26c3626c6426c9326cc1"
    "26d1426d4626e2e26e8b26f0c2707d270d82713c2716e27199271cb27254272a32731527347"
    "2743a274682749f274cd275292758c276132764127856278a1279172794527a2d27a8827b0f"
    "27c1127c4327e09282fc283bd283ef28576285d3286bb286e92875f287a8288fe289bf289ed"
    "28a7228ad728b3328b6128b9628bc428cb928ceb28d5d28daa28e3528e6728e9028ec228f26"
    "28f83290f229175291d0292b8292ea2933f2936d2939a293c829473294d629551295a629639"
    "2966b2969c296ce2971b29749298ba298e82993d2996f29998299ca29a5529aa229b2529b80"
    "29c3b29c6929c9e29ccc29d1929d4b29e2329e8629f012a1b92a1eb2a2742a2d12a3562a3a1"
    "2a4bf2a4ed2a5382a56a2a59d2a5cf2a6502a6a72a7202a7852a8762a8d32a9542a9a32aa3c"
    "2aa6e2aa992aaa42aacb2ab1e2ab4c2ac522aca52ad222ad872ae182ae4a2b0bc2b0ee2b158"
    "2b1af2b2302b2622b2952b2c72b3232b3862b45e2b4a92b51f2b54d2b6252b6802b7072b832"
    "2b8602b8972b8c52b9212b9842ba1b2ba492bc272bc822bd052c0fd2c17a2c1df2c2b72c2e5"
    "2c3302c3622c3952c3c72c47c2c4d92c55e2c5a92c6362c6642c6932c6c12c7142c7462c8b5"
    "2c8e72c9322c9602c9972c9c52ca5a2caad2cb2a2cb8f2cc342cc662cc912ccc32cd162cd44"
    "2ce2c2ce892cf0e2d07f2d0da2d13e2d16c2d19b2d1c92d2562d2a12d3172d3452d4382d46a"
    "2d49d2d4cf2d52b2d58e2d6112d6432d8542d8a32d9152d9472da2f2da8a2db0d2dc132dc41"
    "2de0b2e0b32e0e12e1572e1a02e23f2e26d2e29a2e2c82e32c2e3892e4512e4a62e5102e542"
    "2e62a2e68f2e7082e83d2e86f2e8982e8ca2e92e2e98b2ea142ea462ec282ec8d2ed0a2f031"
    "2f0632f0942f0c62f1222f1872f2182f24a2f30b2f4242f4812f60d2f81a2f8482f9092fc0f"
    "302f5303b4303e6305da306b2306e0307353076730790307c2308f7309b6309e430a7b30ade"
    "30b5930bae30cb030ce230d3730d6530d9230dc030e5f30ea830f1e30f4c310fb3117c311d9"
    "312b1312e3313363136431393313c13147a314df31558315af316303166231695316c731723"
    "31786318b3318e1319343196631991319c331a5c31aab31b1d31b4f31c3231c6031c9731cc5"
    "31d2131d8431e1b31e4932175321b0321e23227d322d83235f323a8324b6324e43253132563"
    "32594325c632659326ae327183274a3287f328da3295d329aa32a3532a6732a9032ac232b26"
    "32b8332c5b32cac32d1a32d4832e2032e8532f02330b5330e7331323316033197331c53325a"
    "332ad3332a3338f334343346633491334c333516335443362c336893370e33858338af33928"
    "3398d33a1233c2e33c8b33d0c340f434173341d6342be342ec343393436b3439c343ce34475"
    "344d034557345a03463f3466d3469a346c83472c34789348bc348ee3493b349693499e349cc"
    "34a5334aa434b1234b4034c3d34c6f34c9834cca34d2e34d8b34e1434e4635076350d335154"
    "351a33523c3526e35299352cb3531e3534c35452354a5355223554035587356183564a3583e"
    "3586c3589b358c93591c3594e35a2635a8335b0435c1a35c4835e02360ba360e83613d3616f"
    "36198361ca36255362a236325363803643b364693649e364cc365193654b366103664236857"
    "368a0369273698636a1d36a4f36c2136c8436d0336e0a370383706a3709d370cf3712b3718e"
    "37211372433742d374883750f37606378133784137a0b38177381b2381e03827f382da3835d"
    "383aa384b4384e6385333856138596385c43865b386ac3871a387483887d388d83895f389a8"
    "38a3738a6538a9238ac038b2438b8138c5938cae38d1838d4a38e2238e8738f00390b7390e5"
    "391303916239195391c73925839260392af393283938d394363946439493394c13951439546"
    "3962e3968b3970c3985a398ad3992a3998f39a1039a4239c2c39c8939d0e3a07b3a0de3a159"
    "3a1ae3a2313a2633a2943a2c63a3133a3413a45f3a4a83a52f3a58a3a6153a6473a8333a861"
    "3a8963a8c43a9113a9433aa2b3aa8e3ab093ac173ac453ae0f3b05c3b0ab3b11d3b14f3b227"
    "3b2823b3053b41b3b4493b6033b8253b8803b9073bc013c0b83c0ea3c13f3c16d3c19a3c1c8"
    "3c2573c3273c3823c4393c46b3c49c3c4ce3c51b3c5493c6213c6843c7033c8553c8a23c925"
    "3c9803ca1f3ca4d3cc233cc863cd013d03a3d0683d09f3d0cd3d1293d18c3d2133d2413d42f"
    "3d48a3d50d3d8113d8433da093e0533e0a43e1123e1403e2283e28d3e30a3e4143e4463e82a"
    "3e88f3e9083ec0e3f0263f0833f20f3f80d"
)


def dictionary():
    assert len(B) == len(set(B)) == N and all(0 < b < 16 for b in B)
    syndromes = [0]
    for b in B:
        syndromes += [s ^ b for s in syndromes]
    rows = [[] for _ in range(16)]
    for t, s in enumerate(syndromes):
        rows[s].append(t)
    return dict(groups=GROUPS, rows=["".join(f"{t:04x}" for t in row) for row in rows])


def decode(data):
    raw = data["groups"]
    assert len(raw) % 5 == 0
    groups = [(int(raw[i:i+4], 16), int(raw[i+4], 16)) for i in range(0, len(raw), 5)]
    assert len(groups) == len({g for g, _ in groups})
    assert all(0 <= g < 1 << N and g.bit_count() == W and 0 <= s < 16 for g, s in groups)
    rows = []
    for s, row in enumerate(data["rows"]):
        assert len(row) == 4096
        masks = [int(row[i:i+4], 16) for i in range(0, len(row), 4)]
        for t in masks:
            z = 0
            for i, b in enumerate(B):
                if t >> i & 1:
                    z ^= b
            assert z == s
        rows.append(masks)
    assert len(rows) == 16
    assert sorted(t for row in rows for t in row) == list(range(1 << N))
    return groups, rows


def check_strings(groups, rows):
    # Both halves decode bijectively. Distinct groups have distinct GC
    # masks and each low mask occurs only once in its row.
    halves = [["".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                       for i in range(7)) for t in range(128)] for g in range(128)]
    assert len({w for row in halves for w in row}) == 4**7
    count = 0
    for g, s in groups:
        a, b = halves[g & 127], halves[g >> 7]
        for t in rows[s]:
            word = a[t & 127] + b[t >> 7]
            assert len(word) == N and not word.strip("ACGT")
            assert word.count("C") + word.count("G") == W
            count += 1
    assert count == M
    return count


def pairs(groups, rows):
    # One within-group difference has 512 unordered realizations.
    hist = [0]*(N+1)
    for v in rows[0]:
        if v:
            hist[v.bit_count()] += 512*len(groups)
    # Between groups, each low difference occurs 1024 times. Aggregate
    # group pairs with equal GC difference and low checksum difference.
    freq = Counter((g ^ h, s ^ t) for (g, s), (h, t) in combinations(groups, 2))
    assert sum(freq.values()) == comb(len(groups), 2)
    for (u, z), k in freq.items():
        assert u != 0
        weight = 1024*k
        for v in rows[z]:
            hist[(u | v).bit_count()] += weight
    assert sum(hist) == comb(M, 2) and not any(hist[:D]) and hist[D] > 0
    return hist, len(freq)


def exchanges(groups):
    # Each reachability is a bijection onto a whole selected row via
    # a fixed XOR displacement. A single displacement per row suffices.
    selected = dict(groups)
    assert {0, *B, *(x ^ y for x, y in combinations(B, 2))} == set(range(16))
    limit = 5
    freq = Counter()
    covered = 0
    for g in range(1 << N):
        if g.bit_count() != W:
            continue
        hits = [[g] if g in selected else [] for _ in range(16)]
        for i, x in enumerate(B):
            if g >> i & 1:
                for j, y in enumerate(B):
                    if not (g >> j & 1):
                        h = g ^ (1 << i) ^ (1 << j)
                        if h in selected:
                            for v in (0, x, y, x ^ y):
                                hits[selected[h] ^ v].append(h)
        for z, row in enumerate(hits):
            assert row
            covered += 1024
            if z != selected.get(g) and len(row) <= limit:
                t = frozenset(row)
                assert len(t) == len(row)
                freq[t] += 1
    assert covered == comb(N, W)*(1 << N)

    # Test Hall's inequality on every connected union of at most
    # five selected groups. Repeated neighborhoods count separately.
    index = {}
    unions = [set() for _ in range(limit+1)]
    for t in freq:
        unions[len(t)].add(t)
        for h in t:
            index.setdefault(h, []).append(t)
    maxima = []
    for k in range(1, limit+1):
        best = 0
        for s in unions[k]:
            count = sum(freq[frozenset(q)] for j in range(1, k+1)
                        for q in combinations(s, j))
            assert count <= k
            best = max(best, count)
            if k < limit:
                for h in s:
                    for t in index[h]:
                        u = s | t
                        if k < len(u) <= limit:
                            unions[len(u)].add(u)
        maxima.append(best)
    totals = [len(row) for row in unions[1:]]
    assert totals == [20, 150, 795, 3377, 11109]
    return dict(covered=covered, connected_unions=totals, maxima=maxima)


COEFF = {
    (1, 0, 0): 874540800,
    (1, 0, 1): 193708800,
    (1, 0, 2): 26395200,
    (1, 0, 3): 3100032,
    (1, 0, 4): 382668,
    (1, 0, 5): 61204,
    (1, 0, 6): 17589,
    (1, 1, 0): 1159142400,
    (1, 1, 1): 264950400,
    (1, 1, 2): 37425024,
    (1, 1, 3): 4588584,
    (1, 1, 4): 600600,
    (1, 1, 5): 106392,
    (1, 1, 6): 34892,
    (2, 0, 0): 2091398400,
    (2, 0, 1): 469497600,
    (2, 0, 2): 64022400,
    (2, 0, 3): 7303296,
    (2, 0, 4): 815100,
    (2, 0, 5): 97812,
    (2, 1, 0): 4461350400,
    (2, 1, 1): 1061548800,
    (2, 1, 2): 156938496,
    (2, 1, 3): 20283120,
    (2, 1, 4): 2854280,
    (2, 1, 5): 609752,
    (2, 2, 0): 3541824000,
    (2, 2, 1): 850037760,
    (2, 2, 2): 123963840,
    (2, 2, 3): 14757600,
    (2, 2, 4): 1475760,
    (3, 0, 0): 5038225920,
    (3, 0, 1): 1243382400,
    (3, 0, 2): 192741120,
    (3, 0, 3): 26563680,
    (3, 0, 4): 4169880,
    (3, 1, 0): 8302694400,
    (3, 1, 1): 2094206400,
    (3, 1, 2): 331531200,
    (3, 1, 3): 46332000,
    (3, 1, 4): 7207200,
    (3, 2, 0): 12108096000,
    (3, 2, 1): 3093742080,
    (3, 2, 2): 487412640,
    (3, 2, 3): 63423360,
    (3, 2, 4): 6486480,
    (3, 3, 0): 8895744000,
    (3, 3, 1): 2335132800,
    (3, 3, 2): 370656000,
    (3, 3, 3): 43243200,
    (4, 0, 0): 10585935360,
    (4, 0, 1): 2683549440,
    (4, 0, 2): 389188800,
    (4, 0, 3): 12355200,
    (4, 1, 0): 15715814400,
    (4, 1, 1): 4184294400,
    (4, 1, 2): 677064960,
    (4, 1, 3): 67541760,
    (4, 2, 0): 19793030400,
    (4, 2, 1): 5131526400,
    (4, 2, 2): 733075200,
    (4, 3, 0): 26687232000,
    (4, 3, 1): 7116595200,
    (4, 3, 2): 1037836800,
    (4, 4, 0): 18681062400,
    (4, 4, 1): 5189184000,
    (4, 4, 2): 778377600,
    (5, 0, 0): 26637811200,
    (5, 0, 1): 7067174400,
    (5, 0, 2): 407721600,
    (5, 1, 0): 31579891200,
    (5, 1, 1): 8331523200,
    (5, 1, 2): 436550400,
    (5, 2, 0): 35385292800,
    (5, 2, 1): 8846323200,
    (5, 3, 0): 41513472000,
    (5, 3, 1): 10378368000,
    (5, 4, 0): 50438868480,
    (5, 4, 1): 12869176320,
    (5, 4, 2): 259459200,
    (5, 5, 0): 31135104000,
    (5, 5, 1): 7783776000,
    (6, 0, 0): 62270208000,
    (6, 1, 0): 65828505600,
    (6, 1, 1): 3558297600,
    (6, 2, 0): 68497228800,
    (6, 2, 1): 6227020800,
    (6, 3, 0): 69742632960,
    (6, 3, 1): 7472424960,
    (6, 4, 0): 99632332800,
    (6, 4, 1): 37362124800,
    (6, 5, 0): 93405312000,
    (6, 5, 1): 31135104000,
    (6, 6, 0): 99632332800,
    (6, 6, 1): 68497228800,
    (7, 3, 0): 37362124800,
    (7, 4, 0): 93405312000,
    (7, 5, 0): 124540416000,
    (7, 6, 0): 193037644800,
    (7, 7, 0): 87178291200,
    (5, 2, 1, 0): 44281036800,
}


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u-j, a)*comb(v-t, b)*comb(u-a, c)*comb(v-b, d)
    ell, = tail
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (comb(N, a)*comb(N-a, b)*comb(N-a-b, c)
             * comb(N-a-b-c, d)*2**(a+b))
    hits = m*comb(W, a)*comb(N-W, b)*comb(W-a, c)*comb(N-W-b, d)
    q, e = divmod(hits, cells)
    return (cells-e)*q*q + e*(q+1)**2


def score(r, j, t):
    return sum(w*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
               for idx, w in COEFF.items())


def upper_bound():
    m = UPPER + 1
    assert m % 2 == 1
    occupancy = 0
    for idx, w in COEFF.items():
        assert type(w) is int and w > 0 and all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        assert b <= a <= W
        if len(tail) == 1:
            assert tail[0] <= W-a
        else:
            c, d = tail
            assert a+c <= W and b+d <= W
            occupancy += 2*w*collisions(idx, m)
    # Fix a k-set of sign coordinates. In at least one class assignment
    # the signed sum is odd. Its square is at least one.
    parity = 0
    for k in range(1, N+1):
        costs = []
        for a in range(max(0, k-W), min(W, k)+1):
            b = k-a
            costs.append(COEFF.get((a, b, 0), 0) + COEFF.get((b, a, 0), 0))
        parity += comb(N, k)*min(costs)
    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(W-r+1) if 2*r+j+t >= D]
    off = max(values)
    ceiling = m*diag + m*(m-1)*off
    gap = occupancy + parity - ceiling
    assert len(values) == 197 and off == 0 and gap > 0
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                occupancy=occupancy, parity=parity, ceiling=ceiling, gap=gap)


def main():
    assert (N, D, W) == (14, 3, 7) and M > 2*868064
    data = dictionary()
    groups, rows = decode(data)
    size = check_strings(groups, rows)
    hist, classes = pairs(groups, rows)
    result = dict(problem="dna-codes-constant-gc-content", table="GC", variant="ordinary-gc",
                  n=N, d=D, w=W, size=size, words=data, unordered_distances=hist,
                  difference_classes=classes, exchanges=exchanges(groups), dual=upper_bound())
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(size), str(result["dual"]["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
