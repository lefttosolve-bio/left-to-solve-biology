"""Exact certificate for ordinary GC(17,5,8)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W = 17, 5, 8
M = 1574400
TARGET = 1536
A = (3072, 2560, 3127, 2584, 2829, 3751, 2051, 3808, 2073, 3201, 3086, 2158, 2050, 3007, 2331, 2132, 2048)
B = (76, 312, 256, 453, 70, 489, 148, 170, 102, 64, 112, 470, 223, 295, 251, 444, 202)
LETTERS = b"ATCG"


def syndromes(labels):
    out = [0]
    for x in labels:
        out += [y ^ x for y in out]
    assert len(out) == 1 << N
    return out


def walsh(values):
    h = 1
    while h < len(values):
        for start in range(0, len(values), 2*h):
            for i in range(start, start+h):
                x, y = values[i], values[i+h]
                values[i], values[i+h] = x+y, x-y
        h *= 2


def distances(masks, high, blocks):
    # XOR autocorrelation counts ordered GC mask pairs by difference.
    counts = [0] * (1 << N)
    for g in masks:
        counts[g] = 1
    walsh(counts)
    counts = [v*v for v in counts]
    walsh(counts)
    assert counts[0] == len(masks) << N
    assert sum(counts) == len(masks)**2 << N

    bins = [0] * (N+1)
    # For each ordered mask pair and each first low mask, every
    # v with low syndrome high[u] gives one and only one partner.
    for u, scaled in enumerate(counts):
        count, rem = divmod(scaled, 1 << N)
        assert rem == 0 and 0 <= count <= len(masks)
        if not count:
            continue
        assert len(blocks[high[u]]) == 256
        for v in blocks[high[u]]:
            d = (u | v).bit_count()
            assert u == v == 0 or D <= d <= N
            bins[d] += 256*count
    assert bins[0] == M and sum(bins) == M*M
    assert all(x % 2 == 0 for x in bins[1:])
    pairs = [0] + [x//2 for x in bins[1:]]
    assert sum(pairs) == comb(M, 2) and pairs[D] > 0
    return pairs


def lower_bound():
    assert (N, D, W) == (17, 5, 8)
    assert len(A) == len(B) == N
    assert all(2048 <= a < 4096 for a in A) and all(0 < b < 512 for b in B)
    assert len(LETTERS) == 4 and set(LETTERS) == set(b"ACGT")
    for x, c in enumerate(LETTERS):
        assert (c in b"CG") == bool(x >> 1)
        for y, b in enumerate(LETTERS):
            assert (b != c) == bool((x ^ y) & 3)

    # Distinct syndromes of all errors through weight two.
    changes = [(a, b, a ^ b) for a, b in zip(A, B, strict=True)]
    errors = {0}
    for row in changes:
        errors.update(row)
    for row, other in combinations(changes, 2):
        errors.update(x ^ y for x in row for y in other)
    assert len(errors) == 1 + 3*N + 9*comb(N, 2) == 1276
    high, low = syndromes(A), syndromes(B)
    blocks = {s: [] for s in range(512)}
    for t, s in enumerate(low):
        blocks[s].append(t)
    assert all(len(row) == 256 for row in blocks.values())
    assert sum(s < 512 for s in high)*256 == 1 << 22
    counts = [0]*4
    masks = []
    for g, s in enumerate(high):
        if g.bit_count() == W:
            counts[s >> 9] += 1
            if s ^ TARGET in blocks:
                masks.append(g)
    assert sum(counts) == comb(17, 8)
    assert len(masks) == max(counts) and len(masks)*256 == M
    assert M > max(1555840, 2*97520, 2*638112)
    selected = {g: high[g] ^ TARGET for g in masks}

    # Form literal letters, compress by column and read back the payload.
    columns, packed = [], []
    for i in range(N):
        at = {s: bytes(LETTERS[(t >> i) & 1] for t in row) for s, row in blocks.items()}
        gc = {s: row.translate(bytes.maketrans(b"AT", b"CG")) for s, row in at.items()}
        column = b"".join((gc if (g >> i) & 1 else at)[selected[g]] for g in masks)
        encoded = base64.b64encode(zlib.compress(column, 6)).decode("ascii")
        decoded = zlib.decompress(base64.b64decode(encoded, validate=True))
        assert column == decoded and len(decoded) == M
        columns.append(decoded)
        packed.append(encoded)

    # Invert the letter encoding independently in short chunks.
    chunks = {}
    for k in (5, 6):
        for part in product(b"ACGT", repeat=k):
            g = sum((x in b"CG") << i for i, x in enumerate(part))
            t = sum((x in b"TG") << i for i, x in enumerate(part))
            chunks[bytes(part)] = (g << N) | t
    rows = zip(*columns, strict=True)
    previous = -1
    for g in masks:
        for t in blocks[selected[g]]:
            word = bytes(next(rows))
            assert len(word) == 17 and not word.strip(b"ACGT")
            assert word.count(b"C") + word.count(b"G") == 8
            key = chunks[word[:6]] | (chunks[word[6:12]] << 6) | (chunks[word[12:]] << 12)
            assert previous < key == ((g << N) | t)
            assert high[g] ^ low[t] == TARGET
            previous = key
    assert next(rows, None) is None
    return packed, distances(masks, high, blocks), counts


DUAL = {
    (0, 0): [0, 0, 551595512475961027200, 74344427358866496000, 6775789790136782880, 540005953081114224, 41871753417450216, 3105986023572775],
    (0, 1): [35527510540079334604800, 13267746415990358208000, 1938876026561458185600, 197610893086874457600, 17606439215061306624, 1594900437957333216, 170928189859441216, 26906291558018492, 8393627864496493],
    (0, 2): [118658719560439192780800, 26608444927503552288000, 3249458642223925632000, 305544980257324416000, 26209779449510490624, 2322173871773744640, 242036612122920736, 38082678430175664],
    (0, 3): [237542419714141217894400, 47535372157964413363200, 5589399413530276392960, 537214978168074293760, 50391731856210075648, 5445014526688460544, 908746669533320064],
    (0, 4): [346264217099861598720000, 64473333322433305374720, 7102718934794917632000, 626526582303159797760, 47220641550998443008],
    (0, 5): [449138465191207985356800, 78466973707055864448000, 7920429229076337561600, 580223428585606310400],
    (0, 6): [473358469603809281587200, 62521765064403368371200, 2481594888214266163200],
    (0, 7): [333211141964644731648000, 16833309108396710025600, 55833479781856410009600],
    (0, 8): [0, 676206959873934130790400],
    (0, 9): [55658113532640529144012800],
    (1, 0): [71943984003142260172800, 22256129463212942438400, 3073443690422930025600, 306854222594785724160, 27479778663816823680, 2591595713873190912, 309592390869467136, 65621125185043512],
    (1, 1): [189221652099317285683200, 40249265158021826995200, 4724746604516388787200, 431153598906034790400, 36391550228173725696, 3263135601206702976, 367194510699450880, 71671727767011664],
    (1, 2): [340499327281932727641600, 64687997745593361100800, 7152454245201403392000, 639488231552712204288, 55111872155599825920, 5358532984018339840, 730473707570432000, 196822081140982656],
    (1, 3): [511234647858297712742400, 90734982581755238400000, 9433467667723083816960, 788766331966589878272, 61656839641329186816, 4840773085360159488, 274053538556046240],
    (1, 4): [709777607718517115904000, 119666983877139066716160, 11643727386166795468800, 877623931209134260224, 54434179659453318144],
    (1, 5): [912760235790747221606400, 140278659360481885593600, 11180043834266459750400, 483963106178796871680, 928387155511807200],
    (1, 6): [1086315510079039203532800, 124251984099147388723200, 887565189259069056000],
    (1, 7): [1072645737913939140403200, 0, 26492352362835757977600],
    (1, 8): [1662957676875950132428800, 1194703129768052407910400],
    (1, 9): [5193021862446798389990400],
    (2, 0): [198642775449060840038400, 47531420181929656627200, 5958290954264081126400, 568545705162060526080, 49805203063227363840, 4647097175133974016, 562086236866494528],
    (2, 1): [365474523828205932134400, 73136828546785543680000, 8357131990156106096640, 763638238595781273600, 67043337204110585856, 6737775320113171200, 1054146166644992896],
    (2, 2): [520249074233974957670400, 93581495492792614502400, 9701713410162894766080, 793227209859940220928, 58799309998282936320, 4013842707242229248],
    (2, 3): [702189947468311463116800, 117896108293192841625600, 11325982560356171317248, 842295968997945311232, 55095257173495867392, 3207171545811294720],
    (2, 4): [867249546942399646924800, 132142597172553699164160, 10609809078999098327040, 516900309208985346048, 3696726661399401216],
    (2, 5): [1021247637328264554086400, 132499390887436131532800, 6642285229437699686400, 0, 246967958041134950400],
    (2, 6): [1175978589333973401600000, 107464463777442897100800, 0, 5799955981582689361920],
    (2, 7): [1196679962324292345446400, 0, 64424128531404448235520],
    (2, 8): [1101532518451798659072000],
    (2, 9): [12316981974302494605312000],
    (3, 0): [442521342008474027443200, 98822374475386342072320, 12262733726304051002880, 1208860538297080504320, 115953672280997882880, 13534056501549520896],
    (3, 1): [595707958031867993088000, 115011563867291007221760, 12601596351833988341760, 1070520241332112404480, 77714695174174470144, 1824732208034676288],
    (3, 2): [735783518330675452108800, 127913637622777832079360, 12535565864012864962560, 923110783551371132928, 53543742876288949248],
    (3, 3): [858511162799683902259200, 133202683236555416862720, 10849256744570566410240, 534298938018731126784, 3842319246764359104],
    (3, 4): [949875130402659267379200, 126111018706394964295680, 6935404920468051787776, 0, 44073327183018061824, 83744273775379783680],
    (3, 5): [1015544539147548524544000, 101554453914751667404800, 0, 0, 1057858894945282498560],
    (3, 6): [1166948221032482837299200, 81057963334435793141760, 0, 12150737528411858042880],
    (3, 7): [1339613346710103323443200, 0, 45925865503138851471360],
    (3, 8): [3259796350425069721190400, 731065157410481154293760],
    (4, 0): [834647266879890685562880, 174213527981941846056960, 19816508923669499166720, 1563902958641012213760],
    (4, 1): [943039859846308008099840, 173885738798802571591680, 17465257096845935984640, 1177407007438483537920, 4030165405020294144],
    (4, 2): [970501184534627588505600, 153277027764467834880000, 11930831044072551383040, 409910435155534602240],
    (4, 3): [997921722550223571517440, 132285688280891844526080, 6702718942408633122816, 0, 266419726106250977280],
    (4, 4): [996857327428182044835840, 100386503182293031452672, 0, 0, 1057858894945327104000],
    (4, 5): [1086565925011477773680640, 89482350285555560939520, 0, 3950266706078636113920, 4549488371976936407040],
    (4, 6): [1386907245604082456985600, 98524408410674155192320, 0, 13894099164111970713600],
    (4, 7): [2289322765144632242995200, 191501489105900663316480],
    (4, 8): [5409128978935053802536960],
    (4, 9): [10807477724856589897236480],
    (5, 0): [1682490501469756971417600, 320308555710406949683200, 29523755577999920025600, 562279160153871216000],
    (5, 1): [1514362048070823692697600, 242293099933838680473600, 15587785705898364825600],
    (5, 2): [1270074184564712531558400, 148127058235280351232000],
    (5, 3): [1190417929493637139660800, 111534789958387273728000, 0, 6059430267900857303040],
    (5, 4): [1164599012164642401484800, 82690432879228853944320, 0, 11969352023438535229440],
    (5, 5): [1362475995366018347827200, 93434564611110094848000, 0, 14487914274060751257600],
    (5, 6): [2212117246645869123993600, 237695475578842054656000, 0, 2023832400997454208000],
    (5, 7): [4520881738814366564352000, 749391232522859561779200],
    (5, 8): [9776091606438201104793600, 692644138363468324454400],
    (5, 9): [39410180179105763568844800],
    (6, 0): [2817089723914876550246400, 323443228798465580851200],
    (6, 1): [2022214553719072892928000, 124724436249438926208000],
    (6, 2): [1418235602299658027827200, 0, 26270301605383366041600],
    (6, 3): [1301164138852489285632000, 0, 55538167467105514782720],
    (6, 4): [1448395870055318470656000, 0, 18730234666495604736000],
    (6, 5): [2437616342443476595507200, 228574883430584535859200],
    (6, 6): [4838966045399431043481600, 828912309169630976409600],
    (6, 7): [9217512106585024138444800, 1923548824464481880064000],
    (6, 8): [28632959303338606067712000, 14421994234766445035520000],
    (6, 9): [79950804979869983106662400],
    (7, 0): [3893068978168969105920000, 1501408438224206503219200],
    (7, 1): [1157400646815539105280000],
    (7, 2): [945374490779492906496000, 379171770983656790630400],
    (7, 3): [1285364462101077805977600],
    (7, 4): [2914507251803523782246400],
    (7, 5): [5587090629545061723340800],
    (7, 6): [10327034305995783376896000, 890460170027561045606400],
    (7, 7): [27743837732945964099993600, 13681258583804969549414400],
    (7, 8): [52078533717430391360716800, 31946130345140114890752000],
    (7, 9): [193989960667481289795993600],
    (8, 0): [16613114727425480441856000],
    (8, 1): [6948917984035562250240000],
    (8, 5): [7877408571596394012672000],
    (8, 6): [51608296497764963096985600],
    (8, 7): [84434429618914782648729600],
    (8, 8): [225690060116299310648524800],
    (8, 9): [296591740622214138165657600],
}
CELLS = {
    (0, 8, 0, 0): 502881957631271319581491200,
    (1, 3, 0, 6): 5498521664662706370969600,
    (2, 7, 0, 0): 35297450122892171319705600,
    (5, 4, 0, 0): 5381916975166361960448000,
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


def upper_bound():
    m = 6533403
    coeff = {(a, b, ell): v for (a, b), row in DUAL.items()
             for ell, v in enumerate(row) if v}
    coeff.update(CELLS)
    assert len(coeff) == 277 and len(CELLS) == 4
    for idx, v in coeff.items():
        a, b, *tail = idx
        assert 0 <= a <= W and 0 <= b <= N-W and type(v) is int and v > 0
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W-a, N-W-b)
        else:
            c, d = tail
            assert 0 <= c <= W-a and 0 <= d <= N-W-b
        assert kernel(idx, 0, 0, 0) > 0

    def score(r, j, t):
        return sum(v*kernel(idx, r, j, t) for idx, v in coeff.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(values) == 308
    cap = m*diag + m*(m-1)*max(values)
    floor = sum(coeff[i]*collisions(i, m) for i in CELLS)
    assert diag == 1463132160000000627500805120000
    assert max(values) == 43142901874132890009600
    assert floor > cap
    return m-1, dict(excluded=m, pair_types=len(values), diagonal=diag,
                     maximum=max(values), floor=floor, cap=cap, gap=floor-cap)


def projection_search():
    # Every binary linear combination of the twelve check bits gives
    # two masks of coefficients, acting on class and low bit respectively.
    def coefficients(labels, s):
        return sum(((x & s).bit_count() & 1) << i for i, x in enumerate(labels))
    dual = [(coefficients(A, s), coefficients(B, s)) for s in range(4096)]
    assert len(set(dual)) == 4096
    K = [kraw(N, W, j) for j in range(N+1)]
    # Without a parity check, binary sphere packing bounds dim U by four.
    assert (1 << 10)*sum(comb(N, i) for i in range(3)) > 1 << N
    assert 32*(K[0] + 15*max(map(abs, K[1:N]))) < M

    ranks = [0]*5
    best = 0
    for a, b in dual:
        if a | b != (1 << N)-1:
            continue
        # At every position each of (x,y)'s local forms must be
        # zero or equal to the corresponding nonzero form of (a,b).
        checks = [0]
        for x, y in dual[1:]:
            if (x & b) ^ (y & a):
                continue
            mask = x | y
            if mask not in checks:
                checks += [mask ^ old for old in checks]
        assert (1 << N)-1 in checks and len(checks) <= 16
        ranks[len(checks).bit_length()-1] += 1
        scores = [K[z.bit_count()] for z in checks]
        walsh(scores)
        best = max(best, 32*max(scores))
    assert best == M
    return dict(by_dimension=ranks, maximum=best)


def main():
    words, histogram, counts = lower_bound()
    upper, proof = upper_bound()
    assert M <= upper == 6533402
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=M, slice_counts=counts,
                             projection_search=projection_search(),
                             encoding="17 ASCII columns, zlib, base64", words=words,
                             unordered_distances=histogram, upper_certificate=proof),
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
