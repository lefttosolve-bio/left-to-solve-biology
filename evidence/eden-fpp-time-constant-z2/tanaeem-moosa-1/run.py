"""Two axial Eden bounds from signed corrections on cuts.

The upper endpoint builds on s-d-h-3, PR 1184 and Standrik v6.
The lower computation follows the sources below.

Adapted from mellon6767-2 (PR 1252, 20c70d6), mellon6767-1 (PR 1248)
and Anton Standrik with Codex (PR 1220, 6cac3d5). Includes the short
source of cornels-lab (6d62267) and Tysxnj's rounding improvement
(desk 17461). Lift and free-input treatment after mellon6767 (desk 18074).
See README.md for the full derivation and credits.

The changed current, skew, numerical budgets and partitions are proposals.
This program constructs the finite inequalities from the tables, checks
them and computes the readout. No search software is needed.
"""

import os

for _var in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_var] = "1"
import base64
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
import lzma
from math import factorial, gcd, isqrt
import sys
import numpy as np

if not __debug__:
    raise SystemExit("Assertions must be enabled")

D = 10**26
DEN = 2 * D**2
FACE = 2 * D**4
K = 2**60
A = 2 * K
V0 = 249075553320840493662526434
U = range(3)
S = range(4)
CASES = [
    (d, m, n)
    for d, m, n in product(range(17), U, U)
    if (d or m <= n) and (d != 16 or m == 0)
]
RECTS = [
    (d, m, n, f) for d, m, n in CASES for f in range(2 if d == 0 and m and n else 1)
]
assert len(CASES) == 144 and len(RECTS) == 147


def unpack(data):
    return lzma.decompress(base64.b64decode(data, validate=True))


def profile(m, x, s):
    """List of integer mass, output height and output mark for a leader at zero."""
    if x < -11:
        return rows[m]
    if x > 12:
        return [(w, y + x, t) for w, y, t in rows[291 + s]]
    return rows[3 + 96 * m + 4 * (x + 11) + s]


def check_rows():
    for m, x, s in product(U, range(-12, 14), S):
        p = profile(m, x, s)
        assert all(
            type(w) == type(y) == type(t) == int and w > 0 and t in S for w, y, t in p
        )
        assert len({(y, t) for w, y, t in p}) == len(p)
        assert sum(w for w, y, t in p) == DEN
        assert all(-2 <= y <= max(4, x + 9) for w, y, t in p)
        assert sum(w * y for w, y, t in p) >= DEN * x
        assert sum(w * abs(y - max(x, 0)) for w, y, t in p) <= DEN
        if x == -12:
            assert max(y for w, y, t in p) <= 4
        if x == 13:
            assert all(-9 <= y - x <= 9 for w, y, t in p)
            assert sum(w * (y - x) for w, y, t in p) == 0


def height_cost(x, s, y, t):
    d = y - x
    return D * max(x, y) + (B[8 + d][4 * s + t] if -8 <= d <= 8 else 0)


MARK = [
    [
        0,
        0,
        2366768065401994,
        20091310489722524,
        0,
        0,
        -2366768065401994,
        -20091310489722524,
        -2366768065401994,
        2366768065401994,
        0,
        -15725109084136674,
        -20091310489722524,
        20091310489722524,
        15725109084136674,
        0,
    ],
    [
        1859744822853228,
        -1859744822853228,
        606206788107351,
        5317246326025259,
        -1859744822853228,
        1859744822853228,
        -606206788107351,
        -5317246326025259,
        -2176427090233038,
        2176427090233038,
        1581571490534033,
        -8640441110386811,
        3566142928340394,
        -3566142928340394,
        16601735767539754,
        -230588148108304,
    ],
    [
        12074872537022922,
        -12074872537022922,
        2840773867995788,
        18772519943284284,
        -12074872537022922,
        12074872537022922,
        -2840773867995788,
        -18772519943284284,
        -13627436282588736,
        13627436282588736,
        -3137509758697788,
        -5498772349570167,
        -2705247020842670,
        2705247020842670,
        -6046416952047450,
        -33619014439789,
    ],
    [
        -2456062756765828,
        2456062756765828,
        -1491763473006642,
        1480252715952975,
        2456062756765828,
        -2456062756765828,
        1491763473006642,
        -1480252715952975,
        -409911559325476,
        409911559325476,
        28674753454031428,
        -2741199660669835,
        -856862159170062,
        856862159170062,
        2503618646457878,
        -148152328796195,
    ],
    [
        -13321103036571060,
        13321103036571060,
        2355786687611976,
        393596210239069,
        13321103036571060,
        -13321103036571060,
        -2355786687611976,
        -393596210239069,
        17716680259866422,
        -17716680259866422,
        -16009153674981322,
        -200695262935465,
        -289494065028590,
        289494065028590,
        1015474739397823,
        -202199046968168,
    ],
    [
        -12958245934567224,
        12958245934567224,
        4787012263724469,
        115162819366719,
        12958245934567224,
        -12958245934567224,
        -4787012263724469,
        -115162819366719,
        14179973812296146,
        -14179973812296146,
        -12241510117798338,
        -989976862693536,
        158890456172665,
        -158890456172665,
        -473101855730006,
        -13313259921990,
    ],
    [
        -46932846620238368,
        46932846620238368,
        7888242648165786,
        3879199694956882,
        46932846620238368,
        -46932846620238368,
        -7888242648165786,
        -3879199694956882,
        86887108621429520,
        -86887108621429520,
        -22928686262114276,
        -1163870629801956,
        836441993255862,
        -836441993255862,
        -237049343953330,
        -50705807604868,
    ],
]


def validate_mark_current():
    assert 1 <= len(MARK) <= 27 and all(
        len(row) == 16 and all(type(q) == int for q in row) for row in MARK
    )
    assert all(MARK[0][4 * s + t] == -MARK[0][4 * t + s] for s, t in product(S, S))
    for row in MARK:
        assert all(
            row[4 * s] + row[4 * s + 1] == 0 and row[s] + row[4 + s] == 0 for s in S
        )
    for s in S:
        p = {(z, t): w for w, z, t in rows[291 + s]}
        assert all(t < 2 and p.get((z, 0)) == p.get((z, 1)) for z, t in p)


# Changes to the current and local skews in units of 1/SCALE.
SCALE = 100000000000000000000
SHIFT = (
    10265563936278664,
    19723295880269480,
    -7086142272787457,
    -18650115807937108,
    -29220050997231992,
    21945142518669836,
    27175351513028200,
    46478263201499296,
    -18675403337983400,
    -28136428267344356,
    -27855460840291624,
    2212701380470299,
    15984733592227942,
    -10231452588503344,
    4966647522574820,
    -1564973508845760,
    -24523911173632,
    191196164118374,
)
BINS = (-12, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13)
UPPER = [
    [
        7610971871562296,
        9688693443000732,
        -3098440774979396,
        -5831412153615694,
        -7589384205897082,
        -11803507681937632,
        -15182578049143814,
        -11240115081754468,
        4515450801832216,
        10907088137574902,
        3659002610918030,
        230402921277391,
        -1670543910494520,
        -5711885950867432,
        -4042692701388648,
        1309285409782964,
        3426101397219705,
        -3037798583399801,
        -8585001165771736,
        -15999572163132108,
        4419891259773266,
        -692877000625146,
        -711266415383453,
        -12666604362284886,
        41021739841740144,
        6998208918200126,
        -59948993212551432,
        -50927236776483776,
        -22130431037879260,
        -7574687386034461,
        -3327501447094262,
        -450210018113058,
        1524664630980934,
        1571535561300122,
        -1839561749134240,
        -2008790710229396,
        2434327294089104,
        -13619413453462556,
        -21506892042305436,
        -22141703950970488,
        31851072761910376,
        -22334176987597716,
        -56720396881071792,
        -36885846363264392,
        -11263639249106266,
        -1798896959147265,
        143133479070949,
        1677615173916208,
        1603572362490458,
        6340656655913887,
        -2637750053547326,
        -20413089953178084,
        -12907084682305804,
        -6415786735797592,
        -24201521225228804,
        -19543462919710540,
        -22406240402742724,
        -17805639219189640,
        -8376068444554311,
        -2955318109408145,
        645927329732541,
        1215455185996295,
        907679306694229,
        13631340117120212,
        13438666979715894,
        -16947225801995176,
        59652111721894048,
        8375551040749026,
        -57497165192636024,
        -23432126282679348,
        -6483168702567792,
        1402498618584661,
        -7913996543731,
        2407742033406099,
        145076441458676,
        4797056864010233,
        -3431916491211322,
        -11644673664335514,
        -24222261512929684,
        17232989921990918,
        20330715746000684,
        16932350176030380,
        5311654954495353,
        690163261903527,
        -33866318789141,
        -874310682268109,
        113146919388545,
        6078021411684879,
        -14681568820083482,
        11627018712305552,
        12133728364757004,
        -12412528720149542,
        -431658195012884,
        2352708383924854,
        -2194722805977211,
        -823254112294411,
        -696185149842918,
        129475643208179,
        -9209429976024338,
        -3748713423535686,
        10692042347792978,
        -642568845890915,
        -3470017176126876,
        -2021371792587511,
        618093732077344,
        -180379847433970,
        674243188368693,
        -293517650118290,
        -8754526842041031,
        1770373784966391,
        -654985883523367,
        -2512471735890876,
        2020992640515736,
        -216577807353167,
        421874381682802,
        -646383923308854,
        253099492893137,
        -5014635137832212,
        1316554930542308,
        2520521835783080,
        -1260115516716367,
        -85047962598830,
        -53105816423961,
        240194214740039,
        -89412354192339,
        4745322578744,
        -839729545649959,
        364471688381325,
        -19352483215711,
        58007315550459,
        -54908231792883,
        15102956224016,
        142675203893070,
        -92180788914457,
        59674673639604,
        -58704914832632,
        26028519625873,
        -4524981473227,
        -3656748037526,
        487697212627,
        12114959094816,
        -8508875453520,
        1930028281608,
        -11628926114012,
        4806928655358,
        -164574472002,
        -198178104917,
        -2225035024479,
        623555599639,
        -36220733329,
        -107396909686,
        8797961600,
        -611006382,
    ],
    [
        1668220719175,
        3368155893564,
        -199426399215981,
        -711173035232129,
        -10334111353246766,
        -8994968691669368,
        -6213445381937268,
        -3648715532212884,
        -1514685854237,
        2293898867647766,
        1883644640468072,
        366246617992736,
        -675821570709565,
        -7668007182548212,
        -3651862664252926,
        1478162822768888,
        2996072268390131,
        -115191245073684,
        826395849295454,
        -2988104688224988,
        4185820606108322,
        6081364563625908,
        -9135174980166640,
        -3764060132173961,
        20214975142779356,
        29565874450658988,
        1265197921130124,
        -375565414962517,
        -1382252511462912,
        -1863835666524887,
        -1597472792787397,
        -226798798123131,
        1473071064723431,
        2167589777155547,
        -541655283836807,
        -1100945812227160,
        3559616688051742,
        -16379546280704624,
        -8985032601731390,
        22344673113664216,
        35003507230015980,
        -17282770423927506,
        -16727181951453222,
        -9461352455883842,
        -4969068381130378,
        -2190773400973068,
        -501828380772049,
        1717317905882162,
        2948850218273803,
        161055935919580,
        1619259267976921,
        -5745135462641161,
        4211257791456950,
        -3433601393452992,
        10086452120529526,
        -34854928185367460,
        -43899763601533488,
        -25020739119896152,
        -12087820520219096,
        -2670650022813155,
        -334769346970824,
        1365852019549671,
        1801547932754924,
        1315534967710408,
        1222124006296580,
        -17058319721287688,
        22953911673241816,
        11788330195566048,
        -55487281435410248,
        -31693051945201096,
        -17488412143474028,
        163964997307959,
        -1379847387079552,
        1670291503001975,
        1176593061996596,
        552823517853031,
        -4128062709692732,
        1985110088839948,
        -4317236640412454,
        625558738928776,
        -3526327187589596,
        1851465749863485,
        36967571489012,
        232179786613634,
        705513999702297,
        -1504805095351927,
        -2388686551879,
        -7671836141897651,
        -16262790724433706,
        1258424452381192,
        2645223192526372,
        3776617764909864,
        7228228574593916,
        -641988080251237,
        -480444708084771,
        -245054487344099,
        -393209429781022,
        -7582997094800,
        -2498997126226116,
        -3794072073068160,
        -2891119781988532,
        241140396036994,
        842734797078708,
        559620927119740,
        -195635114617367,
        -620626793546160,
        169332151543579,
        62941052931560,
        -2681517223024574,
        -2519332610211844,
        -744362324551972,
        217512367264461,
        -300758640981977,
        -192219738293002,
        436977465105318,
        -55250060383967,
        -69210670573582,
        -482300469511368,
        -359953284783,
        -85952125576133,
        233428257592068,
        26393197869892,
        -107136954516932,
        10940012538816,
        23370672056302,
        29186269050163,
        -166778828777292,
        -40029916161744,
        31803896570610,
        8376453389416,
        3252803196024,
        -5932183198068,
        42906208963701,
        -26834426904800,
        -10862631793668,
        10575054544676,
        -3828172362846,
        1652510868460,
        4650301731613,
        3983887607899,
        -7105584290497,
        3026608821159,
        -557518786133,
        -641282004822,
        943394902007,
        -883079664411,
        237360513437,
        282133014246,
        -51691307317,
        -22399766410,
        30164144213,
        -2747664248,
        146634913,
    ],
    [
        5404320717927,
        9240506849923,
        -17264509761123,
        13741298490862,
        -1159021211999666,
        -1779345566745160,
        -2387231751932490,
        -2015122804275588,
        -662371641449070,
        -75469316723686,
        715357355580295,
        468395430425707,
        -195704378182217,
        -6248426201762196,
        -3558668866661823,
        1276022502013300,
        3002944354985455,
        -12867536958850,
        -334654744607943,
        -500627244361497,
        -2835455293347268,
        582797559188102,
        -12875944825435570,
        -15902809769038228,
        1935849660466422,
        3717732311559266,
        -18110431160288032,
        -17850654265934552,
        -13987801782217962,
        -7375404005568794,
        -3150511479006240,
        695801091142332,
        1456119749113326,
        -376463983656888,
        764758876664031,
        1961666048367175,
        4608057276423999,
        -15895248026046932,
        -24322093997089092,
        9885850356998798,
        32442217134160484,
        -12723654637939102,
        -27001186832344184,
        -26288134853904456,
        -11958275777782804,
        -2055208394111874,
        -135535870994633,
        1541818682747767,
        2425981543489295,
        -3255180009771412,
        7893777055120393,
        -6353747108854407,
        -7548399853963106,
        3014827294498109,
        4091290726122994,
        -33518357175389728,
        -49070798082341552,
        -50306928258594384,
        -11446957785587838,
        -2611979924740230,
        4391518945357644,
        -1719980642788593,
        5522587220392988,
        -5143779808064565,
        -8134698296181588,
        6475499188411737,
        32964679337759208,
        -11354946118898306,
        -65110270002005704,
        -16744699346858594,
        36324594640357456,
        10465299729606398,
        3650533214776644,
        730042683640064,
        2062396148208024,
        2509680218612352,
        -1060665320585612,
        13154086906943960,
        -30602213831710560,
        -41222159296064976,
        23109748668903616,
        17145442608558836,
        7327971901852116,
        -235152168250080,
        945723532774105,
        -2325450454038176,
        188273400268719,
        -9947404347640176,
        -9098146847722020,
        -2706537065565481,
        -9800634269585232,
        -5180995379441043,
        14652234023793134,
        4348377550956939,
        -4187296472807424,
        -1274675474202100,
        -186118912316447,
        222158694998032,
        -31144800615938244,
        18839728055726988,
        9249491791560362,
        -3301793637428360,
        -1226514353535502,
        2221203759832776,
        240528000047409,
        -790680606044978,
        685429466349928,
        -372312277141821,
        -1440986323745418,
        753047050274926,
        1306434962160067,
        -1920843054999220,
        -745449804009402,
        321743319119106,
        739222001388305,
        -543170298426383,
        158792454744057,
        2661267788882877,
        -1332868704395714,
        1288652710830990,
        -401163350906990,
        -41426740941154,
        -208457465177356,
        231404191333971,
        -63748473846424,
        724171350637562,
        -569152022260686,
        336306848356402,
        -97370391289135,
        53228573624013,
        -55957343352730,
        21901712061456,
        101436393002749,
        -80610303432054,
        27124609095486,
        -8221538832965,
        8699866070192,
        -4491034452670,
        -7165426250384,
        9611071288609,
        -3837575620012,
        -535739716357,
        605263856875,
        -3581457223345,
        1188363659071,
        -199230579626,
        4957409397,
        211965747880,
        -108082750773,
        4036817239,
        60636184111,
        -12451800715,
        2396572139,
    ],
]
assert (
    D % SCALE == 0
    and len(SHIFT) == 18
    and BINS[0] == -12
    and list(BINS) == sorted(set(BINS))
)
assert all(type(x) == int for x in SHIFT + BINS)
assert len(UPPER) == 3 and all(
    len(row) == len(BINS) * (len(BINS) - 1) // 2 and all(type(x) == int for x in row)
    for row in UPPER
)
V = V0 + (D // SCALE) * sum(k * q for k, q in enumerate(SHIFT, 1))


def amend_current():
    # I is in units 1/D. J stores the current in units 1/D**2.
    validate_mark_current()
    for d, entry in enumerate(J):
        for s, t in product(S, S):
            correction = sum(
                q * (height_cost(0, s, d + k, t) - height_cost(0, s, d - k, t) - k * D)
                for k, q in enumerate(SHIFT, 1)
            )
            entry[4 * s + t] += (D // SCALE) * correction
            if d < len(MARK):
                entry[4 * s + t] += MARK[d][4 * s + t] * (D**2 // SCALE)


LOCAL_SKEW = (
    b"/Td6WFoAAATm1rRGAgAhARgAAABHWDpD489fJK9dAABv/f//o7f/Rz5IFXI5YVG4kijmo4YH+e7kHoLTL8U6PAFLsX7JiopNL6MN"
    b"2X+m44wiP3vmsn2kxdR+8lww/sIXtCBgvGesX2fjhvvjk7V4xp5xhqjjxdytpWkKPK23qNBw/rgVVmzXkzdQ4bFM0/2ZFOGJGMkd"
    b"A/gwNoZo2bLzSclpxdOQJKMTFDtJM3IY0zh/elNi+3oPcDUmua/ij1SaiScFPK92WVk/Zf4285rP2qPK03DG5Q+apaOzUGEMeCXX"
    b"StJzulnqSEOVpCM6mk/RwKfl10Y404OJe6bdiuHOjL9neSdqh6wg9U3yyhVaCiHQarVaZsUQGrR27pgz8jClA6YvblFU9gG9aP+W"
    b"SiSKlsVzsm3j99N0+Uq5QgbXuBkaInbCa63MkIwnXfS08vmnkHi4HQZs2hG3jWpoox/WV/8LOcoG+bBRiboPGqEAkDBPhJC6IDmN"
    b"rP1XtVMEj/dR9pqPB1jYLmcnl62A6umKq9YM9XC+TkRDhBbaZBGVBJiiQb2QiXgMTZmwLuQj1L02S3leVX6vLf3M8VK6FCQrdFAw"
    b"7p8w9c7LvdtkcgMgoHDf7V+EtONB9uJTbC3Jo1eZHDFeh81Alhm9LgH2KfWyHEocWe/cSzVxmqzPQU1b1J8Nd8QXnUsRQef3kxKB"
    b"6hjowyE9bkqYgjP5CpiM/DoWXhFCMsSN5h5VGuyqLjx7dh3KgACyb/JPig9spCUvCv/0oxWZin779WvVqrjT7eifLqTLJHyPTKss"
    b"nxmW/79//xrIrxP/c5MBaitmEPptYQabF5EkES/9mOJod2CUXj9Ai6lQx7aUxvgT16YEIgsipGjeTEI4WRMQYNlhCYUTEu24Vo24"
    b"kWUlnGQahglwqT4sehsjqKIX5N/hg8QLYPPcZOlpjNhI7hzv+xKBTyvulBB8UiFRz3s7o4G6MtJ/pmJBJABapdXoORLsKTlqLj7S"
    b"1eemQVdMaJy+oJWcf0fUBdZQci5jd1NEnxJACKV+Y0vtSmY/wOIe5ovpUdLU+VONFB4IG6oJ/NiSxWK+qx+rt5RJRJaIuOGYgBSR"
    b"1XXSPLUVupE7YvCbR6RSEdiZE12K3L4++NLImnpimzZseXLIwmV5v8C0cwVANVxsDPHZkZHSKSf+2NCh8HWU80cxqWEiKAyAmwEC"
    b"Ii3tx5oNGb4HZ5kOwOtXxHI2NCpRLvvcYQyPEQUcy5KmVk1lU52hIL3gN0Jo+tMisQhcpGQjGFVbUUK0N6J+Ll3vEpf4ImdiNEdb"
    b"p4VlGCosfWeDVLPYH7AgEFaO6cpmEauTy40vLCU4OUFYQcgyxtwOVV2xp2GY9pAm6anb1BCwBd6m9ypI1j56EsHx0GGhj0DeamNo"
    b"dVsh0tcQ6RQbS+sraTg00N07cRnAJWot+SzRexIVjj6NjlAFPqSPISYdO8zErHtYTQ870Z/KIg0XVcnHo7ff55ewtaDKC6aPP9XS"
    b"yzV8e0/IcfoEA7V8c8kd5m0hTHwqLxYPnIy/UptJ+PL1R4awLKvkKBiLesIxB23QTqLvbbER+OXzrwPU1x5b1/pB2FPbJj8zLVNx"
    b"7BEk745PvowKmocwRGiRNiVev8gj2S6zGwJeFzE4Mc0ykOU9bQqyCjDElxshYYcEc7gI9/CqA1pb/EKb5LdHSxw+576A5wfV2TpV"
    b"+o4RPvUiXhL+LqWHEWke3wF7H6JRlvJaKzRlcJTxv+1mlE2bSHKLvqmO0CVE/ZmeHv6yzNgUgtslEpXPCjND/G7iu+82vfaA/NdV"
    b"R4zZzLu/IexcAdQ/bwLShCIVxmc7M4cxYhl+3UV8dMDCWyePtZNfMjQW+/GWllOKCL6UC29bdqe7LogVjupy4d0Hf38lnAHp+Pfo"
    b"P3kg2VHEUtqyfCbPSPxrtFxakUgeQA6jzphwKbSBXFd9GeIcf+0EawAw/uVX8HA/czYP8ilbKVE+wn971NlzZ5tj4vEv59SaSCNU"
    b"IWqRYTiTwFeu+6x1s4qiWgbiETOBminL42ukQwlXE2h9RqIU9bmSd9jK/GW1fyNT+SZtvEH6yBJvpZFIVWZxvAMsYGniCroMDCAB"
    b"79ghs3j+GNp93KrY67D/qSN7Mj7Tt7p/1eOb3mEEym89FTrNNAYROKZQDsEynDGkJL+oBr4TXR0m3SiDLofSb/thqEzMqLku4FUx"
    b"gCxJumVlq4rFGc6MNERm5R/5d5StmMqzTfg8UfveMrk3DzxWlnMOOMfrpcnZOakrQjU28VH3P/Y9ZC9ri1iNHQ8nJUOzTvQNDTcn"
    b"VXYPhW2EE+VwR07GCUoe5uxUCqNisA0+KTOJy4rbP5ukO+H6gSHXg4H6OKu6FQ+KlJPj0Qvg99cqFCnB7oXHrgPv2OmX96hGpNss"
    b"DxRH0leXX1OeNr6x3Kn/B292o9r1awFNWkbIwgoa//f9E4Q/g2K9BgZrJ54V8lTxYzxGtoFhPpxb+BORlW/Fm2/IFGaXxfjebpjF"
    b"qDg5Z0g/aYezahAkq7VB9jiJXdh1zrOMr+nsbmEOvnYZz+8pVnTLh1qHAJ8mArEJ9dmBvSRsdASxK9wQMlGAS+PyDsZVGuBzKit8"
    b"q1VH95GDArg5OQiFmV6gCaEf1d6HTku6m5Z0rFiJYIqr4aA79CpnzZW/HWI7Nbu3DchaKkQ9PWHNrntuTyPcZFLRvFbL7ijPriDh"
    b"pIQqvphE5NnXRrrmi5Gzc3WRbK9OvfI/8AI53pmFvxYZTZR/DyzWkLy9ZgLIjIPcftEENcKnA5zbd+vReq5sZsp9GzhhwEp3WHL+"
    b"z54MoFnHcdbmMka+QQAOl5/I48vfURSXHgVbUT7hrnttzA6ernvUO7LnJuhAKA7ky2jX/WJgZ4T+Bvrxl0zwmYixOj9jNXlKTsy+"
    b"hoTru2VSgsfl0Sn+Hx4SsFRvlTjN1lz+L7mIrZy8m8z5bcpqwj42r83QRGsztz6UknYAw/kMu4DD10fWVM/hJiJpz6R/IsUmZrRh"
    b"7UE7NdH4PxmbwmVRDVhRZ64NRQGFbaiScPNgswel3bzwYVt9SSoRbWvBy97EftaEYUVgBP9zSYRP1yD8xGoYQIeHB3Og2JrWKM+q"
    b"mwfvxftf9LKFiLQ53p+PZFollB93jOVwM6oUkxg/4LmW7grSdhZpOIzC8pIT16DGQ+8CCpWsXkg1Zuv04rHyAfkeDCt4GaQB2xEL"
    b"bZ35/9mzJkw9kRCpfPNvJTWTQmK4DgVRqzPFgALlNMKqDM+LLiMRlbb29X8Nmr99cW9zIBdZdlhLBy6HDuy3DCiBOGPpcbTcUMWD"
    b"/zfJG51YXrCAfs0UXuTpIA9ULfwYsTHfw3ja0dSWFObU6dGjVgTaUZDvJAKoC1ycaNnsI3GQ0ySwRrojcgP+iCAaDk3oau0FKwTE"
    b"3X/RFR5lfO2wy2X3oW06sjclbXoES3P4VJ3zGux4hX5RAWCBXjdOq7Ab4pL/Z04gEsqlF4jQCUNaHBre4G55WHclg2bFRFR8Hz9v"
    b"eaJAr4p4mBrXAGlrsZ4yivJfdFBZWekuSny8NU6MmDLThLHv7rROZCq9IkqlkfBZ8MntYBGPcr3AtE+9ggBR+IFSaooTmUMQ5jsc"
    b"EeR0M1yk3+VLmkofnEIv27w6TFhsITShuDLrsiafI5psSaHv4FBpCr6kQfbwcgKxhk3CWY29Ayq4OoBj0g5g/M6Qug4/ZvANxqpB"
    b"uI7z1HaVHADw/BfW57njtYXfn8x463yfAki3D7UQGKy3RzGwGDXqt3uoHfEeQzSrd4Voc+QhMEpnq0GA+lSDIwoCqByy71+q+2mb"
    b"n/+16hsQuiEfZXfMZu5mShW5rfDInjebT0yoH7xLcEFB2KEYNA2PIswumCppCUXzyo+wpVl4GtpqggktuvzPGJsUxv1e8YKwmx3L"
    b"EtGuIESZMPlfVv78Y6FS0Vp2q04UkNC09LaA67TmWc9y3rhWuvk/xFy31RKtDsWg1wJc8jljnrgmTQgsjXnYhzMtCZAgEqYQf+fU"
    b"pRAY3ndO4NYjGmGArMSYWx1UG4ceOopGGz2N7p+K2XdFCdVVGlnkLcyaoKaNo8jlnYHKIknV5+jTwlsiDsmOuN8XqqWRvZ5tkL/C"
    b"9yGGTUgbrEHKTmem6cRkyTH81bKlNxlZ48S+gSs/QDSGfR4mgLSgq1pRD+UarPcXiW/5qE9UMiNbGa36MSD9QqA0NDDGKuA7/M5z"
    b"nYEdDnsZplm3J08hYBqe5lt4QR/dnm58zXnxr8G6/JMw37rTsWXPaVe0zZ/M3npJg74Uz5lGlVO2rXuWbciUjSAT8iKLXFfGKmZd"
    b"x4EQJegMpPXruigSJOAhWfFoQuLerZO553hyHzmFPJR1g3py+y+euBnV/S8uJYJP+ihuwRU04mEEWyCQ5h54TkKk3RAGb69tHD8O"
    b"PFFi81yq/X+NjSWVxbkBghfYggYI9d19Yw8lDTYJT89RROOZUTpJIN4dxmx2ccbsytULmcrLViQi/HSCMvYmU02qbu8fMpgjnzEx"
    b"BzKdAKs6GN9dQUg120uxZJ0U2G5PfJMZhCMRHaJQE98GDgj5yT/qnel7ToHapm24haDhEBIaitChxSm8hUQllndBh3WDmKXjj601"
    b"GYwoUGpklsogOhl8lBTbvRxFISt9Azf05ylzwuSaPp38NwuFcRz39/gcz7cmAj32r7vY63jlZ7aOgTttOpqIhQOSwmy4Mz/tvjMZ"
    b"ketPxm9LyiVXlfaqeUfiIc1t6j5poM1DDHEwV1amdcWUzydaadcPW0a/v6h9BOIPEkvz3WXUwTVGFWJqrkPOnI875+wUH+6GraJ2"
    b"1hevr4s8AEi24DHDhyDBSbD/C7nfklDtZM6+5GLdPPvg68g1du9zW9wOii1G9jc/efM21Xac+mZbcYFlzsTRtVcgALUOaGJ117Ax"
    b"izXBUHnHLSQQs3kEngc1v4OK/MIsSgoYfqxyX5RHczh4DBg8I9ATo/F/xgr1GIZEWcxX5PewO6Gl3zcLOlMbC+dnnrVbdyLiFdFf"
    b"NasnIK7J/+mF5SO8yrde+zzJ1Jdirhm2GIcYMKBtIgiucAvbFwuWn3u2PRyVAn8UTZvUv2HkcGD3jIpISBlQtZDa7Jy80GWI4a8W"
    b"2HpM7X4hdRk94oa5w3dIVxVH8RPpYWeIPEG8g+yopGVq944fJBDdhqB+Oq5n7ASpcNKlcY5rBFQ4/OZSvEeWAogyumKnsPe8+Vkl"
    b"zEOA09pNp/sO0dcc6yvZ4S5JCgVqYOF1/urYcR3bfnhZ6y+VltUeyNT1ly9RpGUzUyVPWpPIGLmaeamgw8fJ1aaWgXS5qXGwZBxt"
    b"WrfXbqnjLiCT/EF1Z8cvEkDmuM69blZXVk8iHfVN7CxtZbE+7ADrj5nZHCieZuE8Ht0HbAm941V7/XWuqALryQJnE1t2D1JsOy1w"
    b"TcXZpjyGwt6gDYF7iqtxOpQKUcUfvk6DUAb5Kf9k2s9k9KNDmQ5lTV5KEVdZ0K7/VahaQVNdqRZzU6ypQN+xUU8j12c1JgUBOhpu"
    b"gr3TdjINawR5mv7sfIw1Dg9rh+ukspGbYCWBwW3Y8VTHT+3EKPOuBdeDhdhxGFDQqzIZtIuQBl7sedcG/kCWUKlmkCFhe6tgtNtj"
    b"XAqL2hnQP3avmUVmGkj+B+NqT+8FHAgsNJj3BOadNgl3Ersud/iP6inhQESP79AeOJ5Tpe+PO1oznC2J9GeXnQH3rdfzgmvSxK7c"
    b"JLGFylUjGZLwWl46118tvkeQuk9oIoS7yl++Pj4PY5d7nz0la1+HnMlblxAp7paecq1DONIg86IV8ZGW1bPfRBKWtz970m1tGS9g"
    b"U3iltrVoSpACesPgho75ZxsnECJ/QD6mPeU1uMPtzGth0bbcpMU7QfdOi2Ow08CJjH9Nh06S9RJ6E1fPpil/4lwgk7v+lTClpxWa"
    b"dpov+dw6m8ZulDdPkm5OayrDn6DJBS7yJWYfTU8FL5f4OA7+LMQk5ZBBAXqnqZXRxQtzDvWryjGBQ4ExN8RVAoUkt1jKbi68nNQb"
    b"6x1xQ51JbJQJilozwph6Rsh9yPBrbwDaR1igs1ayxkZi212s1d6Kn7tOxukf1b2WJRG8nQ2TzUM52mm3YCIdebvKEP8c0JdYublB"
    b"iB2PsSTYfRmgRjgir0EFM7uIJwGie4WBIGaoZk9CrrOmWjnPd+6juv14uRgk/flfyYqkHX4F7kLVB0TuVttXMIzv+Q/D3K9gp79Y"
    b"1qUKLMTAlsmeNGjfL/swDZrG+eVk2Ic8osEoEH3bra8kRh+V+9qlaoEMVUwm7ZAU5JbIB5LdyTOxKENSwvkunxYaFrPIHYzs3BJ+"
    b"H/lMF7t8yNRjEgv4cQTFiZoaVw8zg+2Ie9R5fCPbiOdj/SluMSdqjjJYtbK2bc74qmgNuJo1ph5VGBFfyYUVt0cDGn32DnVbR526"
    b"FijnhrBW1CkYbf6FEygbUEpLZ/jU1rekqIpGZ7AJLkPGn8SWpzRi5i13na8ohDmlayRNTTI0MuPvm8B4JtQN3FZ0/uA0bdxn2zE5"
    b"kdps3rsM91hiAlTFyD8Rk0AqUU/15M0X9AlVTgfNwN8O5w4w3ffHS6db/A3a+jHVNyLcVr7fMmkzsyTY3wzseo01NCdmfio+rOXF"
    b"2C2qy3sQs9kA15QBOuc6V+G5pB5VtfO/SlfIh9P2TLnAkAzEBWLJNcwMOjXk3IBJzoCTTFaePg9mecld4+jYv6CPp8KZspukgcmz"
    b"+b4Ek9C50t/t2tcFwEubZWxCkrqrhSfhEd07EueKGmRFGHYjaY5swuvkRIrHxVFLd9qAPfUa2hJujxSG4vf+W/+w11sd/tXfY8PA"
    b"XCpSYUzHqXOBQd41/cPKuOqOyeKpQb/E8OO6269IyuAu1f5n/hq8EiRyFImiy3rv6HbjVRoSX7qRakYTma/99efagFedIhmzbOR1"
    b"en5qL22GDkxCiqxzT350pfAQG9qhXiKvYkC30b/eQAEuxGL+1DPyB/fVYskAmDs2Vubkkqwb3UnZJxvDoEbDF0S2M4eHzLWFL77g"
    b"OiMNV94IXMKx6pZZfkR65QR25HT1U+RgR5TvfeC5mDtQq8GHPp/dyXPRRVDaw6rxgZiH4Sp2Libf9kunDgkP2zYMFnjvxvxpRqi/"
    b"mh3fBDyqD7WCNPtbS/pxhA5A3CSJ0c69izf5N4Y+7R32qUvE+/amSrLSa2Aj+H29kEpNJDGMvGep0mKg5Q6k1qLXOLHhtctS/IW2"
    b"g67wXOs6gmJfC4mE6fsgCV5+R/Sm5QaXTZ1RKeUznPMlh1IW30Lae5bjQ5H1cJPnWHK3WorjXOFqTWhKNe4bbNMlOF/ejhz/rJQF"
    b"TDuXaiH/qaaaOWf0Junl5tRW6RHLAOX4F3qCLmJgJdI8oFZCQLnhbMoo5w1bsJAS+5BsBNq+YPnslfNrgcU55NEX5QyDWEcQc0dT"
    b"NgVDR2gNVxowmYCZ41LPcJxiZhTsZeFJZ9ZUkt2JOTW2W0JBwZC4yynMgPHqi0OC1YBbSFTpBFEVqdXwlSXicYsxLyQQbyacSP1l"
    b"kfYEvm7OdWvQMPVRA4P/DwMCWwSnqqW8xmcdyCmGSnw2L64N058WuOfR1wfYXMFrqiFBpG9B++ojkdU+xjgvyMUCf3MO51sJa81K"
    b"04adXz72J6nHj6xPRX1fWyxuCw27AvmKyD28RNs51NDKM+6BFfsX2BKx0KhO8YNlVu0bWGt5Ne4oRFjM1KudFM8/O53g3n57WNQ8"
    b"QqjDH49KEHvY56IUbzSROGvxS3hCanfVeKYGXvm9w8OYacBQttvMzdNYhQjO0mLQf0yC7G4eJGPyanCDuUWWBDzAgA50XViL8PiP"
    b"Fugi76RByn8JtGqqa1f+1sKdOZ6Emnb7f3ohV+nozJUXELkW0IUAm/VTi3ExtVfrTobqbgJquIR/19hgE0Ff3Nrh69sqs6qhAb2M"
    b"Ntdaf3PluIoyBMSyFe4NLC7kqSISFkT2aOFkd8DgA5zF2fkaLm56pOrSUeMZWnMAkrcbBdGz3bR2ou6gNTKF4oukVX6sN3NCu7F6"
    b"ErcBHT6X9L3DodzmmxJgufXNJSvg6uRpgqaGPOI0BoSfF7E2YEgrBhJZ0zUecKq04+s8rv4YOYGl2npkR/LmejRJbB0cici1Z83q"
    b"GYVJiLT036ZT557LdfRVAAhZVIuOoI8TjtRYPhM0ijYi7O0RKkPjroJIF1cu6flYHW0ekt2IrGQi6mErWyoI/xAphV6S6ZmHl1CP"
    b"TBFv9CCG8Qkk5QW37sfYc1gVpB7bjgQOdggOgFRHaN05JRXVT6Y/0nab2aV1WfdHW5+wdhMDU/qL+z9FfYFPtr2cp0VUEM9KCwRW"
    b"485wF3xZ3oAOfBpcTBkoj5RNF0Yk8Vy4cBYzRP+zftGNPqT21te2z2iROQI8YQ1Pt6pT4OjZn6GjcMi+oWzmmmEuQAeQYz1D34z/"
    b"8eouu8XtJgkwShPWSQnXyqLzAcOjJoLo/wbaMen3B3fanPrfIr9FPwb2+LzPHM3sAcqXl+fx7snQhA+65ZYnqTG712oL6X7L/xW6"
    b"PzZuSCNSsfaP/XU1He9toqjzeRkrlQutvQb5oJvk+tIRpS8RUmazZDOHPXip3IzTu410VWJZnruK5W4tjUd92QWgJA6QQuaOBEDS"
    b"p2FU9UdMsj1pczo7YRgI8JGl75Clt5o7OjhjomtBCqjiJ9+/pnYQLFd28k0TULRWlVDMc45hDJZGzr7/Fnvk7wo+Hu2//GjMQf8j"
    b"O3pmCoPjz75mLtsZ2O25KFd8J/lH4/Ji4GNem+SxwCSqWP4nMAw7W3hi6+/l0oUMboTNrppGUcHpF2j6nLeEo+tPozFNlowje5CY"
    b"j/ok3S6+nrEFT2tEQ9fKNgXRCbvsn/a0C4SVeEmXX7MtclqnbA0nXlpyLko5KqmovTvMsftnLSmxHrq9GRedg2vIBGE0kZx+C923"
    b"3j05LA6vcS8lKuN1WQophaJNgCXukYXMmCzGenQCirlXngDXCzJicpnxHaSTJn7IZlbNFvhHymjecDgMpHlFH2vgRjpMMI9ZC984"
    b"A4WIm0m6F583zYLmhG43IZeH+O+mIXvkQWofR5+ST4OmF/4Yl0ZISf2GxQeHtzp4xr/hm89ZIZxSByaw5Wx6uePwm4GUlbE7znfG"
    b"m6w/l85ibU1CI+5mFbCyGLcDi3MevxzhJz86SVl8z8w0Cq4L6GtrPGn59H8+ZjTBBumsKW+19ok9vQHHTTaC4s6/M0SERLT0Rc3f"
    b"xjrVtFuXfut8DS/yNNMr3nJSeYlEaEsgoc+4+4ANlKeUciDloeoRItRUTnXm1Gc5kqIIbN0p2kx9grPxVg6DeqpdOi8I6jWn/6op"
    b"HkrHkTbCAV0WaBCnIcdzh+/ORRQf8+uRjagWuZbDjpgljSdlYJmPRbSvQ9lsVTONPPfhb2XDRzqkQdbPJFB/+0mMQ/erHyVvYgAP"
    b"9TUArheI5bPJo7ItVBY3p3r66FBjdyIJUyFr79P9sJDCMahJj6wfrHFblHIPnt3NMIoBf3LO/GGmGVeKu+vnwSBIbbo/8UWK71Kd"
    b"kyDKm2g+q8Hci+hTSSqQTf1EeqmFJxnesASvw2RSI+Svko5E4Sj+M9Y+H+NI06iEOk/sLln0MMHQJEnwliLJEV4qoW1LLj4z6OyA"
    b"FSup1RMe+KMs5CbzLHQUGfyeoSbs7rsOMONRmkcqqF+QsBVQMqH77GtcjHRwsI6DXQFqV+YBpe4sua6hvH3VFFPSJ6cU/hlap1qf"
    b"vHL3J3djo60pKZtArKXsewwgVrkWRPMXWFtJQAuEyhwM/6/FC2YTm5+gvMwlUFPE7k1EnlgM3IBsGRHTonxub0iWIsz6BOd35kzD"
    b"NBR2UfOAA5JPN4vjmVOQlV1yC07mbw+oG6I22w8fUQb71K0zQ1pIFHvgloeBtqY5emjvAJUpmV5sTw182SHG2ju1qCJekNIgXr39"
    b"y0UxfWt5GtlT1Lunwm0zKTDCabjHKfi4gMORq3yzkbckGf21YDXDThN4JZrTVFgeaeQcgzYgI7o84sDx6lz9wdh09QUzjcTb1EVj"
    b"Yn+HYPY3P4curB14xGRfb2yDmEMA9iZh35Uo0oGF6TuhFjPIVFoq7DHuit1Wdoj4HsoK1v/wdvcAHXdOpze55sxrpIGrUc4e/vNa"
    b"VdHnTnxMYkgF8X6KkuzI3EbnUkIM0oai9fO4sDz9azD3dCu0Q9ui4mdpsRjyu4LNaqyxTtTmzuKXaACfCp1m5U+W+fv/SxfLns1W"
    b"YIdUdsWWox/RRpq7em2feNNWfkx57Efd+EJ7AY3oCLTST33LBtgeOjMAE4CSocKuE+viRrGmRYZusVJJjAqSVVTz2GVAJOsBH2+U"
    b"ZbmHY6d0mtvnPYlocse43+4ypSpIDJgU5tX/DvplGFskf8p0NUxQLLoocDaUw7M7M3UNYacIwneb6VkGbQwYWR9r0/Dy1m4CrDHi"
    b"+Dgf3N9W5LYU8TnC7+peFLaHerDNzQQnueNbIXe7AVpsrAqjLS3EGfiMmPhdxJ1uZPYOt7TNtAip5SA+4eCV6hoMdnisGBi+PQi0"
    b"lkyjBI8xlrilPJY74/zzWL0c9+nMBNv+Tv7ugWAJd9TmEiatg6OxMuNxoR3gGVqKZziKnR/FfK+M6GOIDA7ky/vcwKl79hLLEKZp"
    b"TTnmAHXzt9Vq5XbCEgfTJ3wYO2jh3ttFauNj1PhwILkN0GloY2rD9R5u03c58Bj1zoitwDpA1hf0o8XEuifjfHaKkWzefrgS6FZJ"
    b"3+fGUlD5TkMyRMr0Ls/wwiQsM0Fr4q37fApD+DqvyVe+xPHg8rGe5Yja0WYBs2Xy5+0C59aAi5ek1xQGs8TQedhGXYg7Xa+X3rD4"
    b"C/I+ndGPuqwaOpt8HHn1Mb6QggZNoROS2AXugjOzIHoXfthLLyCjrTJvNMfW1nm5cF9xhwwEM1S0pws/cNwIkeAJ6oxI4UYtCAIJ"
    b"l+Vn7wUu9Obdh9PHsMxIrLQhpsF1yuj0KkooC1zW5vvdJteS1DFS+rZVuQ77D5ltUyjEzXHljoP0gEe14Eo0vkRB/T6QUxGRAEMu"
    b"k9rvQOJ/Kx4VsHHXg73zTpY0245Vc+Rhjp0qlRjv2/7C5suWgWsNykkMpxH9FLlX2tvwAdkzyRego4YSJPxJxepIbkM8S4ZNbeJ2"
    b"r8dogwpb4PKNleLEB5NupjdP529lQZ/h8H/bj305oEdezopLN9Gi21fHTEk8AvgI1ApNw1RXn+lPO+1sbgJ0XZjoz/X5cwU/yB3c"
    b"eXqDjJjKHEAGFhrp+HsLt+ju/bo+Q3BZQTNbYAFlE258nXGdg/d43CdGVFXcZmq4ouUVzpFQQyJgWdMElQVlFCxmzDWUYwRyVYvz"
    b"UOCvNnGhiRsS6nqWNqiqrzfsRzHOwgPHspsmJ4VKGpdXVuoP7uML7eVPf9pFn0j3hFmQA8bgfa1D54axlaZlYGDxVkMrT/iB5+B/"
    b"mbvrCSgfbX8ZVwTozC4utF6/wbUPsrTQ+leAATLtHqbBraQzyqG70nIjqoFBrhCcKVnkOeA2OAtMPeoIrAYKGkybycZhdjKgZ4TS"
    b"zRO9++I4S3ulChrSJOqmpz2qnjzbOGiyPUqGd9VUCSGHJr9/GCTrGe9nEFS0s0mPY2hgrEqklnIUzG+KwcbgkZ0I4MvYWg4qAyHP"
    b"9Xj4ASUjGIrpsRLXhE2RZQYygzTfhDgMa9XJKVeyjCPCvCXig2mfc6WzJK0z4zjalO+N9M4LiPCVWNqYacXgo7cwjj7LVa+Myip/"
    b"lqAlAkVqgFT2RCAjjTynMey6qWYMN/IRSzZZpOq6QzcwXNKae/nSgVU09LwWoJ+1pRz/49XKMSVFefe7mKGxPH/PDso9wrCI4F7A"
    b"yoBx8YAjJDQgnjD9Z6/voaZMajJLeMi8AGnp+eLHtBYYYsJCH1cbYXupzh+IE+D/BLDeUjOhfDuqBNJ0deHTU+tHRBgzO8gNdy0K"
    b"2zqiLpeJSXgvdq0dKRf88nOIOKMdSrRMZvL3dhsERuTUNOA8/MaA1LQ7gu5U/rMlYep8eqsE8wQ5DsqR5SDQ1EQVD4hqZE5aV9fZ"
    b"Uf8PA9F/RRLyibZxXBN7NUfh4vniO/xB2SrTvn563P7nAC5MByYGZs1M2ruemA01UdXsWyLB2gZFp8QnD+2TnY95OxwJi+rECsO/"
    b"SadT3gQWxpAYliFR/vpyZZ5tLc6ZPa2Kca6zKh7/Nz8nzBBZ7iI/UR5uugSBT48MdFXPgfW74UXUZMlLAy+g/w6vvTTfvKl0tGWt"
    b"Id5f5rgnV0n6hSPDHP+cOpzsD3QneisNzMPmTXEt4CPX27Quj/YW2NGTWXNIBJmMi0RWEgKmIvWOi/C6ojfQdiWSLh/YzptSqyPq"
    b"9aOm4ybRVoiZeKwCGMqjhD9u5FuOE1qu7blv0umkfp7Nv58IHeWJvkjcjhKhtOjo4QUIy7J+HzjwubDT4eRGe48xgHwyR4BQVPrF"
    b"nNSDMUJ5a718WhIJQBao3DUkTvohxrFJd1KFV+Ffn35BeIgbZF/vfjV9YuRITAD8/W6R5p4k+9wh1mbtsM6K2Vc42dwrC2fwFgUS"
    b"CRoteK7jCjWKEYF9RQ4xJBHJkQvGAL3jm3zVGLbnjwgoNAenPZLQuIQcqxkiNw8AABN+HI6/0pXWAAHLSeCeDwCfyPNLscRn+wIA"
    b"AAAABFla"
)


LOCAL_SKEW = (
    np.frombuffer(unpack(LOCAL_SKEW), "<i8").reshape(3, 102, 102).astype(object)
)
for _local in LOCAL_SKEW:
    assert not _local[0].any() and not _local[101].any()
    assert np.array_equal(_local, -_local.T)


def amend_skew(skew, m):
    # Slot 0 covers the whole lower tail. Slot 101 remains zero.
    delta = np.zeros((len(BINS), len(BINS)), dtype=object)
    ii, jj = np.triu_indices(len(BINS), 1)
    delta[ii, jj] = UPPER[m]
    delta[jj, ii] = -delta[ii, jj]
    idx = np.searchsorted(BINS, np.arange(-12, 14), side="right") - 1
    slots = np.repeat(idx, 4)[3:]
    assert len(slots) == 101
    skew[:101, :101] += delta[np.ix_(slots, slots)] * (D**3 // SCALE)
    skew += LOCAL_SKEW[m] * (D**3 // SCALE)
    assert np.array_equal(skew, -skew.T) and not skew[101].any()


def flux(x, s, y, t):
    d = y - x
    if d >= 27:
        return V * D
    if d <= -27:
        return -V * D
    return J[d][4 * s + t] if d >= 0 else -J[-d][4 * t + s]


# These formulas specify compact skew and price tables. The coefficients
# are just data. All inequalities involving the resulting tables are checked.
def atom(x, s, k):
    v, i = divmod(k, 3)
    if not i:
        return int(x is None or v >= x)
    return (2 * (s % 2) - 1) if v == x and i == s // 2 + 1 else 0


@lru_cache(None)
def smooth(x, s, k):
    v, i = divmod(k, 3)
    return sum(
        a * atom(x, s, 3 * (v + j) + l)
        for j, M in enumerate(T["P"], -9)
        for l, a in enumerate(M[i])
        if a
    )


def make_skew():
    args = [(None, 0)] + list(product(range(-11, 14), S))
    arrays = []
    for m in U:

        def basis(x, s):
            return [
                (w * smooth(x, s, i), w * smooth(x, s, j)) for i, j, w in T["Y"][m]
            ] + [
                (D**2 * w * atom(x, s, i), D**2 * w * atom(x, s, j))
                for i, j, w in T["Z"][m]
            ]

        def vector(x, s):
            return [(smooth(x, s, j), -smooth(x, s, i)) for i, j, w in T["Y"][m]] + [
                (atom(x, s, j), -atom(x, s, i)) for i, j, w in T["Z"][m]
            ]

        y = [vector(x, s) for x, s in args]
        skew = np.zeros((102, 102), dtype=object)
        for i, (x, s) in enumerate(args):
            u = basis(x, s)
            for j in range(i + 1, 101):
                a = 4 * sum(v * b + w * c for (v, w), (b, c) in zip(u, y[j]))
                skew[i, j] = a
                skew[j, i] = -a
        amend_skew(skew, m)
        arrays.append(skew)
    return arrays


def slot(x, s):
    return 0 if x < -11 else 101 if x > 13 else 1 + 4 * (x + 11) + s


def check_flat():
    # Equality of the averaged tails above 9, including the translated free case.
    p = [M[0][0] for M in T["P"]]
    assert len(p) == 19 and p == p[::-1] and sum(p) == D and min(p) >= 0
    assert 49 * sum(j * j * w for j, w in enumerate(p, -9)) <= 86 * D
    for x, s in product(range(-12, 23), S):
        diff = defaultdict(int)
        for w, y, t in profile(0, x, s):
            for wt, z, r in profile(0, y, t):
                diff[z] += w * wt
            for j, q in enumerate(p, -9):
                diff[y + j] -= w * (DEN // D) * q
        assert all(c == 0 for z, c in diff.items() if z > 9 or x == 22)


def convolve(p, q):
    ans = defaultdict(int)
    for j, w in p.items():
        for k, v in q.items():
            ans[j + k] += w * v
    return ans


# Geometric price with a signed, conditional correction.
E = 4
ETA = Q(0)  # No separate end charge.
LAM = Q("365.324") / 10**6
LENGTH = 10**23
assert 0 < E <= 1024 and ETA >= 0 and 0 < 128 * LAM <= Q(1, 12) and (1 << 20) ** 3 == K
# Conditional Jensen estimate, with lag-dependent prices (Tysxnj, #17991).
LAGS = (259, 1600, 500, 200, 60) + (12,) * 86
DEPTH = len(LAGS) - 1
RATES = tuple(Q(t, 10**9) for t in LAGS)
DEDUCTION = sum(RATES)
BETA = Q(14, 10**37)
LIFT = Q(5, 10**12)
EXTRA = Q(804, 10**12)
XI = Q(186, 10**8)
RHO = Q(47, 50)
MASS = Q(1, 4)
UNIT = 10**20
ADJ = [0] * 312
ADJ[72:76] = [-1000000000000, -1000000000000, -1000000000000, -1000000000000]
ADJ[80:84] = [37203576357, 39283697232, 40456371281, 36030902308]
ADJ[84:88] = [4577580145, 4577580145, 4577580145, 4577580145]
ADJ[88:92] = [249693500, 249693500, 249693500, 249693500]
ADJ[92:96] = [6316332, 6316332, 6316332, 6316332]
ADJ[96:100] = [1400053013, 1400053013, 1400053013, 1400053013]
ADJ[176:180] = [-1000000000000, -1000000000000, -1000000000000, -1000000000000]
ADJ[200:204] = [1400000000, 1400000000, 1400000000, 1400000000]
ADJ[280:284] = [-1000000000000, -1000000000000, -1000000000000, -1000000000000]
ADJ[304:308] = [1400000000, 1400000000, 1400000000, 1400000000]
CUTS = (-200, -4, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 12)
assert len(ADJ) == 312
for idx, a in enumerate(ADJ):
    y = (idx // 4) % 26 - 12
    if a < 0:
        assert y == 6 and -a * 10**8 <= UNIT
    if a > 0:
        assert 8 <= y <= 12 and a * 10**10 <= 5 * UNIT


LIFTED = [
    a + (int(LIFT * UNIT) if 6 <= (i // 4) % 26 - 12 <= 12 else 0)
    for i, a in enumerate(ADJ)
]
assert int(LIFT * UNIT) == LIFT * UNIT and LIFT > 0
for i, a in enumerate(LIFTED):
    relative = (i // 4) % 26 - 12
    if a < 0:
        assert relative == 6 and -a * 10**8 <= UNIT
    if a > 0:
        assert 7 <= relative <= 12 and a * 10**10 <= 5 * UNIT


def advance(current, hi, scale, cuts, low):
    # Evaluate all anchors of the same profile at once. Every arithmetic
    # array has dtype object and contains arbitrary-precision Python ints.
    dense = np.zeros((hi + 43, 4), dtype=object)
    for (z, t), value in current.items():
        assert type(value) is int and 6 <= z <= hi
        dense[z + 18, t] = value
    out = np.full((hi + 15, 4), -scale, dtype=object)
    cut = np.array([cuts[k] for k in range(-16, hi + 3)], dtype=object)
    count = 0
    for idx, (m, d, t) in enumerate(TYPES):
        # Leaders j in [lo,end) correspond to anchors j+max(0,d) from
        # -3 through hi+14, subject to j <= hi+2.
        lo = -3 - max(d, 0)
        end = min(hi + 3, hi + 15 - max(d, 0))
        num = np.zeros(end - lo, dtype=object)
        for w, v, s in profile(m, d, t):
            assert 0 <= lo + v + 18 < end + v + 18 <= len(dense)
            num += dense[lo + v + 18 : end + v + 18, s] * w
        residual = -((-num) // DEN) - (cut[lo + 16 : end + 16] * low[idx]) // K
        start = 6 - (lo + d)
        assert np.all(residual[:start] <= 0)
        if d == -12:
            assert np.all(residual <= 0)
            # At the bottom slot a candidate at z applies to every
            # input height from 6 to z. Take suffix maxima.
            residual = np.maximum.accumulate(residual[::-1])[::-1]
        old = out[6 : end + d, t]
        assert old.shape == residual[start:].shape
        out[6 : end + d, t] = np.maximum(old, residual[start:])
        count += end - lo
    assert np.min(out[6:]) > -scale
    return {(z, t): out[z, t] for z in range(6, hi + 15) for t in S}, count


def check_prices():
    # e[y,s,x] = min over first marks of the corrected increment,
    # in units rho^|x|/K. We clamp x only AFTER removing the exponential.
    nu = [
        {k: smooth(0, s, 3 * k) - smooth(0, s, 3 * k - 3) for k in range(-9, 10)}
        for s in S
    ]
    walk = {k: w[0][0] for k, w in enumerate(T["P"], -9)}
    assert all(sum(r.values()) == D and min(r.values()) >= 0 for r in nu)
    assert sum(walk.values()) == D and min(walk.values()) >= 0
    assert all(sum(abs(k) * w for k, w in r.items()) <= D for r in nu + [walk])
    assert SHARE * RHO**4 / 8 >= Q(3, 50)
    P = 50**100
    odd = {
        k: (1 if k >= 0 else -1) * (P - 47 ** abs(k) * 50 ** (100 - abs(k)))
        for k in range(-100, 101)
    }
    den = 8 * P * DEN * D**3
    # Subtract Q before applying the odd price. Signed coefficients sum to zero.
    grid = []
    count = 0
    for index, (m, y, t) in enumerate(TYPES):
        signed = defaultdict(int)
        for w, z, r in profile(m, y, t):
            for i, v in nu[r].items():
                signed[z + i] += w * v
        for i, v in convolve(nu[t], walk).items():
            signed[y + i] -= v * (DEN // D)
        assert sum(signed.values()) == 0
        g = convolve(signed, walk)
        best = [2 * K] * 101
        for s in S:
            law = convolve({-k: w for k, w in nu[s].items()}, g)
            assert sum(law.values()) == 0
            terms = [(j, v) for j, v in law.items() if v]
            assert all(-49 <= j <= 49 for j, v in terms)
            if y == 13:
                assert not terms
            for p, x in enumerate(range(-50, 51)):
                mag = abs(x)
                v = sum(w * odd[j - x] for j, w in terms) * 50**mag
                dom = den * 47**mag
                nom = UNIT * v + ADJ[index] * dom
                assert nom >= 0, (m, y, t, s, x)
                best[p] = min(best[p], (K * nom) // (UNIT * dom))
                count += 1
        grid.append(best)
    assert count == 126048
    low = [min(r) for r in grid]
    for i, (m, y, t) in enumerate(TYPES):
        if y == -12:
            assert 10000 * low[i] >= 638 * K
        if y < 0:
            assert 1000 * low[i] >= 7 * K
        if y >= 13:
            assert not low[i]
    # Iterated upper envelopes.  The distance penalty applies to
    # the opposite input travelling through t intervening rows.
    # The old grid underestimates both the old and lifted increments.
    assert E == 4 and Q(3, 4) <= SHARE <= 1
    assert (
        min(low[i] for i, (_, delta, _) in enumerate(TYPES) if delta <= 5) * 10**9
        >= 219 * K
    )
    assert (
        min(low[i] for i, (_, delta, _) in enumerate(TYPES) if delta <= 0) * 1000
        >= 2 * K
    )
    e0 = Q(E, A)
    assert e0 <= SHARE * EXTRA * Q(1, 1000) * RHO**70
    assert e0 <= SHARE * EXTRA * Q(219, 10**9) * RHO**70
    assert e0 <= SHARE * LAM * LIFT * RHO**70
    scale = 10**66
    current = {
        (y, t): max(LIFTED[key(m, y, t)] for m in U) * (scale // UNIT)
        for y in range(6, 13)
        for t in S
    }
    limits = [12]
    tests = 0
    for step in range(1, DEPTH + 1):
        hi = limits[-1]
        # Conditional mean displacement from the successive maxima is
        # at most one per step. Apply Jensen before charging the suffix.
        upper = limits[-3] + 2 if step > 2 else 0
        cuts = {
            j: int(scale * RATES[step] * RHO ** (step + max(abs(j), abs(upper - j))))
            for j in range(-16, hi + 3)
        }
        nxt, visits = advance(current, hi, scale, cuts, low)
        tests += visits
        assert all((z, t) in nxt for z in range(6, hi + 15) for t in S)
        peak = max(nxt.values())
        top = max([6] + [z for (z, t), v in nxt.items() if v > 0])
        assert top >= limits[-1]
        limits.append(top)
        current = {(z, t): v for (z, t), v in nxt.items() if z <= top}
        print(
            "propagation",
            step,
            "top",
            top,
            "upper numerator",
            peak,
            file=sys.stderr,
            flush=True,
        )
    assert DEDUCTION < 1 and Q(peak, scale) <= BETA
    assert all(Q(a, UNIT) <= Q(410, 10**12) for a in LIFTED)
    assert Q(410, 10**12) <= RATES[0] * Q(7, 1000) * RHO**24
    assert Q(3, 400) * RHO**48 >= Q(1, 10**8)
    assert Q(3, 400) * RHO**161 >= 12 * Q(1, 10**8)

    # Lower envelopes for charging the change at a long downward step.
    # A shift of the leader is used only for the lowest slot.
    def below(y):
        return Q(
            min(
                low[i] for i, (_, delta, _) in enumerate(TYPES) if delta <= max(-12, y)
            ),
            K,
        )

    for dz in range(-8, 10):
        assert RHO ** (18 + dz) * below(-10 + dz) >= Q(180 - 25 * abs(dz), 10000)
    for dz in range(-14, 10):
        assert below(-4 + dz) >= Q(25 - 7 * abs(dz), 1000)
    chord = RHO ** (-12) * (1 + (RHO ** (-14) - 1) / 14)
    neg, pos = Q(1, 10**8), Q(410, 10**12)
    first = chord * (neg / Q(155, 10000) + pos * RHO ** (-16) / Q(18, 1000))
    second = max(neg * RHO ** (-6), pos * RHO ** (-30)) / Q(638, 10000)
    assert first + second <= XI == Q(186, 10**8)
    print("price and propagation tests", count, tests, file=sys.stderr, flush=True)
    return grid


def gain_table(grid):
    # Disjoint intervals in the frame of the higher leader.
    assert CUTS[0] == -200 and list(CUTS) == sorted(set(CUTS))
    assert -130 < CUTS[1] and CUTS[-1] < 130
    edges = (-130,) + CUTS[1:] + (131,)
    out = np.zeros((121, 312, len(CUTS)), np.int64)
    for h in range(-67, 54):
        for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
            best = [K] * 312
            for x in range(lo, hi):
                j = max(-50, min(50, x - h)) + 50
                f = RHO ** (abs(x - h) - abs(x))
                num, den = f.numerator, f.denominator
                best = [
                    min(q, row[j] * num // den)
                    for q, row in zip(best, grid, strict=True)
                ]
            out[h + 67, :, k] = best
    assert out.min() >= 0 and out.max() <= K
    return out


# Exact unscaled table lookups. The matrices have one row per atom,
# with the four marks contiguous within a height.
BASE, STOP = -46, 66


def span(a, b):
    assert BASE <= a < b <= STOP
    return slice(4 * (a - BASE), 4 * (b - BASE))


def make_forms():
    # X_m(x,t) = DEN*D I(x,G_m t), Y_m(x,t) = DEN*D^2 j(x,G_m t).
    a = list(product(range(BASE, STOP), S))
    slots = [slot(x, s) for x, s in a]
    skew = [row[np.ix_(slots, slots)] for row in make_skew()]
    q = list(product(range(-2, STOP + 9), S))
    cost = np.array(
        [[height_cost(x, s, y, t) for y, t in q] for x, s in a], dtype=object
    )
    current = np.array([[flux(x, s, y, t) for y, t in q] for x, s in a], dtype=object)

    def average(M):
        out = []
        for m in U:
            X = np.empty((len(a), len(a)), dtype=object)
            for j, (y, t) in enumerate(a):
                if y < -11 and j > 0:
                    X[:, j] = X[:, 0]
                elif y >= 13 and m:
                    X[:, j] = out[0][:, j]
                else:
                    p = profile(m, y, t)
                    idx = [4 * (z + 2) + r for w, z, r in p]
                    assert all(0 <= k < len(q) for k in idx)
                    X[:, j] = M[:, idx] @ np.array([w for w, z, r in p], dtype=object)
            out.append(X)
        return out

    X = average(cost)
    Y = average(current)
    # Slice [-12,39] suffices. Also check all the extra rows and columns.
    for m in U:
        assert np.array_equal(X[m], X[m].T)
    return X, Y, skew


def owns(h, m, x):
    return x == h or x < h - m


BCUT = (-12, -1, 0, 1, 3, 7)
WIDTH = 2
SAT = True
NM = 1
BCOEF = [
    -3333617362235900,
    1883201746707350,
    -13088441964963034,
    2368093791996878,
    -2075613380525495,
    1870668245766853,
    7841663351798763,
    2161207943649778,
    -1304270964992326,
    11133722656560464,
    -9127496623740448,
    571485308023575,
    6295365088589584,
    740740133593497,
    4068610738646,
    -5299648476112144,
    3200369281065308,
    9750156172712358,
    -9626567331977116,
    869043976566188,
    86934348545323,
    -3338785014712081,
    -1670514211767886,
    688625512028490,
    6429286977645837,
    -2699415509841460,
    1111643738235189,
    -553582569035057,
    3494831865380594,
    -2106551463139452,
    -2755033894515260,
    2528019432622274,
    -3227566360430396,
    3033897701179024,
    -8428416708697047,
    -2709015859012304,
    11877804441360042,
    839164157049590,
    286845179549734,
    1388142120093954,
    536518853136310,
    -186185182561058,
    1688344556555230,
    -19198360823669,
    -1725320910549,
    1870628132177746,
    2168118597842300,
    -2367708059992559,
    223163565000918,
    -4758587050594,
    100572307,
    14617527287577088,
    -23097580188511908,
    -5265482370387021,
    -8830443328920308,
    97694488397159,
    26932717753800,
    0,
    -502557733015743,
    5542628762536917,
    1707155972093675,
    2710955615457708,
    -24812789597934,
    0,
    19286666101193900,
    5725910856188865,
    4405587502782189,
    -572498862170499,
    194710528326494,
    3968208470434159,
    -4423048964666324,
    2816054084652639,
    481369925379178,
    121172274198658,
    23991169907438,
    -5723639979913951,
    -2455997133635298,
    1573009334208685,
    1190324620749949,
    -10338074599364,
    -737824079627,
    964473419081039,
    208233735241434,
    238334258676202,
    -39014043596819,
    283474444769,
    -21603276216,
]

# The entries are oriented by the sign of the difference of the leaders.
# The other order is defined by reflection, with both inputs also exchanged.
NBIN = len(BCUT)
assert all(type(x) == int for x in BCUT)
assert BCUT[0] >= -12 and list(BCUT) == sorted(set(BCUT)) and BCUT[-1] <= 12
assert 1 <= NBIN <= 8 and 0 <= WIDTH <= 5 and NM in (1, 3)
assert type(SAT) is bool and (SAT == (BCUT[0] == -12))
BOND_OFFSET = 96 + 6 * len(CUTS)
TCUT = (-12, -1, 0, 1, 2, 3, 5, 7)
TSPAN = 1
TSIDE = 2
TMID = 2
TCOEF = np.frombuffer(
    unpack(
        b"/Td6WFoAAATm1rRGAgAhARYAAAB0L+Wj4EZ/DmtdAABuiRgR71hkIMFGmZ56UvHoqf4+en9qtAXLsmM5vIpSILlElcpL6UdKhRXCUWQmB+U/D5Fa3AcyCBKmpVUkSlGUxIlixUubaC6yR8AJ2ypYBhRQ2T8rHkHmkwLLe3k0B+V2Do/fUx8f0gyB+hkXWalQ0LO6f2RrkuhumYA3n/r3JMnljVLH5RB4wlMgWp7xwa7b9QrHresuIAhSupoLOIvnCXTV3p4d21D6Q2IgC/I3bZ7W+pJcOzSDiP6fG+1SBEqWWrmeBcYGk+oG2ICK6LkdiK1Ab/JQqqkHvtjpFlYrx4v+wTMa5tJ0OxHvd6wk0FoH0NBa9rgGXkyIpRMZnkO5sPb6XwlM53qHrwoWVPoxr6UmoaCDp+u6OA4PddGM2hLTpd219mAjq90TzvtGQBEc5B0SXxXLhaIOHoXdPWxaWZv8b9d0lTHFMONGxqv3qI2T8sqsic2z7rYyMBa0LxUIKunkA71mJYyQEEJOf+l6l78y0NkKmEv665KgssJ8MAbF8XwW7WaKFtbGgA/p0avK7GB4BfPapSkIqUxm5M2BGMrfV/YUkC/VyeuL2CZR/keKKATjANsdR2QCmvwQLiLh5ADOHGztXAzXvJYCisnbQ1rjeQ+492esU731mGgvAnCkPtDZ/HANiaLvKEEkgSJMq++9tMZlmIgs58NEYslT7i073SLypd8YI2trtgkydX6b0W7BEGJ+DuGSZqRQCm7kw/q3ANyAmmY+wvCJORTwOZmN7pvO05O0YTobIUtE3TqHtk1wyyXhb6HnOmQqo4S7ykDyGkAWpig7k8Qa6UGXGjGFVPo3hPqvR4iA3KSJKxHBIwvuTSNbZSS1wD9fUI9Bscmd1y6CtK7kJa1jg/QTlrkGAnqlz6Gt1bMkRMyiCqMEkWEjMtRIiLMrdEOAVYd8Jyd2IwYlWOpgspCqcwD64SjYS1DicA337vXTwHXbICYfUtx9+wb6CiAbSjEq7L4SGoPBd5I2uoZwUodvnCYXz8re+Kd7e6X+p2gHthJTByfv9V6pV8uKIsKtVUNeBzDACFQxeyBDWY4KKx3lcJbOTChHSRmb94RqFQwGZhFnzuenqauS095NELn1Az3c4VUAjNvdcm4nmSp/AJZ1cqpNArCv5asE4Ei1Z6LC4w/TKTPMYjtANhPG4GCkKpEJFEDc1jyFdadUWNwfFnm/vmjGuWaleXbw5Ky/kE/bZiSxA65ooV08iP07aXoz87FAEcBy/GSqqXCU1ZTfjb53BgjaaM7G63AJ2nO1/wUu4rau5dAb5SwNwfaUqaz9vEv0SehUfPA6zOXxwPNvzo3Q/zTMqhe5sM2xUh0riK9QgHoKfUwxO97lZhIhM9WjCyS2z8c4yyoFQ0W6PkII+ZV9V9Ip9bkps7xrz8a54z9E2SeE7SkcSJUvzhvi9v5ZJYGdWzVSKmaPY7pjLFm71KGpuG99GrOI4/PHnsPFLwTN5CVhSZLbW2nzyg0cJkJZtuve7iTZ3sHDf8lvYX55HSt05asQnyFULSQniCtPJ//kyMcYO75vvt7YIz+U6m0MPQeYNxLpCw1+QoRKRpwE6mM9MPEFthqfk90n5FpZ0QK13pDW0Vzw5kd1t3C3HYB7LNJfuAlzdaYgmLQUbwNmlYrF4TOMHandxp+bBUJpJd4HHn9PDu9jxeQhlo0fpzMrXI3bI0AQeV/ufNhBrTAOP47SolSBl5y5fBUQEv4xbN95xdtDzRYNqEnKvQsXo1+tcKRN++Td4yRPhRXb+9CLNtmrQDMDiV8SOUdjgMlavXqrylJaVi9G9OcBxkflMePsxuA7nBhsmmbl6YKq/3HSQx1lHXDjW4uogZ8eeb8cB+a9J8MGQonX1Oj5+6GpeuESAfpjWIVK0aIJBWLHWTLx+NroPayILp9QmC4/oXlOio3Bz+goU9BzU2Hy2Y85qDsVGgGmRy2I+kq6hiikQpNARMpph4oWt78nxQivBfRuJTEEEtQVjM62GpbvOVuPtjtMEMAEo/i52Lv7jftW5Rj40s6LW6HyrsAUzYfNXEGwiJRx5cEP1Os4cGGMkxybIeA2aQ4u3wDJQL7vwGd6Q7VOhYAO3rQmXqgMd+pFbx61rxafrrOGHSeN5QN5fwO6R0/JePPi18Ngjlu/zmNb44pDwbZW9AwwIFIR0bkACI6pMNDSFbd6yjW3zYrQgbnbEP4vm6eUCvuyEXYNAYnPCcklmtPz0MswCJ+E4utdFNHyvkRVTXlWemQ+fOKFmm9IYeWpGNgyVXKoCvULn7s6AoTF+HS6pFYRaWIkch1wR63s0m2Cv/IXwjKrCdQWJcHqnzw0kHliXRsU/mL3yayOu77rLonCMpPIYydFuyA1L+YG6YlKZ99qPAIULjuVhOt47/4h8t/0yVMj1j9fki1gpZpIWb7488yjpJOOL8XU1wHRENAtbFzRZpTVxIohL/uTrcg+CI1nTlV5FI6ZgxtQQD1JJNp4H7bqqEq9omUibEXNPyyUghcUARsZAr3BjtptcsQEM2MaFDLZJQ7jwd6t6cdf6aiL0tTD7//9ijENF7Ra3D12774pIA2acBzCztbS1Gbnizh5WlWPNAeqeNEqwuefBv0TkaRInlyCuJof3zNdGLBPtnGUb48qjpp6mGmWyivMBxt9TBTIaA62gp5VVxsozgl45O2vL5+FXWIdTzIMsEol3WxDxgNdur1ja/jLgW6mhLG58ZrVv8DuT78XqfYeq9OUioGilY5FkC7kbC7pGOkvNCltZ27ZF414OcJOadLFEhEv8QQouGv9Ohbiwl3Zk8YgJclj/Nwsw2cjF2Tbjg2ge+AVP+nOCfcN3Ae43LvA4UdwXC9CdYrUzOgvW2+YNOdCyEmTEmUtnoyM+fjSL8q/GD2JzimFp3aeyO08bMPiqDQbrmfC4A46Ubq0t942PL0F12taJ4UX/C3IDn7mzEEAR9kjx35fzGEUoPT5s6w+yjNyuH0Y3MY/Io28NNSpc/ie7vaTNKUxHvktaR/3lS6rQrT377h1dEjmNAIqN+fvgDA68ZrD9YJbbE6ezwSbG2vCcf5nkzSGWZnkMQhXQB1hc+ROkATTR1j//4n5JxLJMRlwZze0GuN0oRvfqxBqQ4BtHZE1CI4kNGF2ihd80gVfs8S3b2LLdWW2YITs0efbTZvKCoXftdolh14hmflpMTZuoeXezkRI5t+ByX0Dj8ok4L2+i06i15bZ2aAqnL0OL+DssVRpJMSxJPTy9BmmXFvSdw1PIQLn+F0Ggs+CFrJSbf4zWw3J37nZzSWUgTTFh2SkDtCpEf+fWLqrNXqRO88sVTkC27K1Cuk/AFnsVFQfasLnbP+JaUwB2g1ohhnjal8LHHR6GHFY+BlJ0+83xz4RchoRwXEgwCVn8hjp0XUrPIF65/CJMVDT0jZ9Z08I5AgZAY9GVFVxt2p5FyF3OFZ4seqLQgukeMTratd+IFeZQ9py88EXtscNuK7tTo6BS0w2jnZ1jN/cTDdjL7bOzCL6gnTdQiOaQw0aPHtzOOC+1jOBJtBa4fRyouhx58/4y4YRpfthwJG6tgpBKLnt/Neq8AnqmgRH2o/OxSSXno3HHHn8hR7cuyEFjes0hwZ4rlavU6paY7XgedN1QCXprZDi9X4m5U2u0uS+6xqXRe6f3cLLU7x5/ZkGicWIRZwdAlMnaPH2cfI2W+v8Xz7hWo/Ns1d70mW6Go4bDQD1EzfRb730KB52f9p9zAXuQqwFac6PMMJhSkLy/uVhhLw47yPhOgBWfuoeb2IcakZKMTm3br8P4Iey8ZtZvUo8/5a3EywtTgr/hiCT62AXM389ziSQTXM0++rS6RsUgSqfUFjJbSEzgsLKxS66TndN1nbzukbyc6XLuj/QtlmcIPmAXq4dKJwyitli35Kx4tcULHQJHjd5pepNmdv4CDJtH4/K7Dg+Qh8cglBjtwnX6K2SqDIvNnllk9e29P0wQggPavP25ZCVchhCV8XiYlSMDWBzJM+WjtJ95kJdxSywdFfF9JgDp/HkRiD9tQOQz/D4Xan36jQds9J17cMzoBuoiFRcHL/Vo3GLG6PdoSeSPgdu8ceJB6oUeXJEP42P7iOmg+LDVBmZjksqAUd54/+Y3UUB2V2NoN9P90V7xdO4crncR80Y8csLUueu7bzcD7EFtRNxpJR3iQQT7sywGmwQRMewujpi+UqYdvhPeRP9ak1t1g8wQ//6wm5MiTel/p7wqTHJJxKtIOb2C54av4mpI7rPx5aWPHki2pYOKUuAUXLt/Kn7qB9OwTIV/pm42oiS8Q7KVCxdl4AzK7fiCyIU/srUshSG8WQwnx9yfA9yDduCZggf8eEovMMMy+I0/mjjccHDIkOh4wyRci7+E41S7z3GgNA2g9QFDfPg0swIdu8Oz6XlD1CSsj9i7k19xhYuJX4a6TCH9dUPLLZUR65qPtfHHBK7f9FLGEWm6ffzJI1ohGJ9YTvd8KiRvQDf0HAtTYaCO9i+2H7qDPgsesa1hIWQFyrv0WaALerAkhuIheljoqO7Ejk9rhqj5KTBPWW3MMx3wQMWXjuloc8X9staLGYnNuyPYM1G6afBBKlDBYC/JY6GXtnYmtb9puVmYldgzPdP9WOp37xAx+q6gJyE/JTHiAtg6bCRzNaMFgpL/mwPZ3ZdiiP3TAC/Zd4pHxXS4SriOu5TElfYQIQqnWeEEjA6ZU5P0Aj+6hLTH2huQuuNvlLjczJggK7LwC0TdbfPUiNasrHfgbCLlXIVlGpWeBdW6Molh+ocPYaqTEAdzTOZeYkCot0IG77MfU2rW/qOoO9q4Cz2f7/wf3Dv8Gf6my7XZJjgwruTkR7Xd7QQoMt4vnLj1R40XzbAfZr7KZ5R99k9FGiqBtSuQqYZ1MULxaBN2OCXN1LKa5teR3aMwVML8Ev3C1sJlpG2z5m8Qh3ddgAAAD8XxUlF9I2ZAAGHHYCNAQAnrD9FscRn+wIAAAAABFla"
    ),
    dtype="<i8",
).tolist()
# Signed function of three rows and two external inputs.
NTBIN = len(TCUT)
assert TCUT[0] == -12 and TCUT[-1] <= 12 and tuple(sorted(set(TCUT))) == TCUT
assert TSPAN in range(6) and TSIDE in (1, 2, 3) and TMID in (1, 2, 3)
assert 1 <= NTBIN <= 14
TCOUNT = (2 * TSPAN + 1) * TSIDE * NTBIN
assert len(TCOEF) == TMID * TCOUNT * (TCOUNT - 1) // 2
assert all(type(x) == int and abs(x) * 512 <= SCALE for x in TCOEF)


def triple_table():
    out = np.zeros((TMID, TCOUNT, TCOUNT), np.int64)
    r, s = np.triu_indices(TCOUNT, 1)
    out[:, r, s] = np.array(TCOEF, np.int64).reshape(TMID, -1)
    out -= out.transpose(0, 2, 1).copy()
    assert np.array_equal(out, -out.transpose(0, 2, 1))
    return out


HT = triple_table()


def triple_rounded():
    scale = [-((-16 * A * int(v)) // SCALE) for v in HT.flat]
    assert max(map(abs, scale)) <= K // 16
    return np.array(scale, np.int64).reshape(HT.shape)


THI = triple_rounded()


def triple_coefficients(h, m, j, n):
    # The message to this exterior is in a known bin. The opposite
    # exterior has yet to emit its message to the row at (j,n).
    anchors = np.arange(-54, 54)[:, None]
    u, d, _ = coeff.T
    gap = anchors - np.maximum(0, d) - h
    ok = (abs(gap) <= TSPAN) & (d < 13)
    bins = np.searchsorted(TCUT, d, side="right") - 1
    assert min(bins) >= 0
    left = (
        (np.clip(gap, -TSPAN, TSPAN) + TSPAN) * TSIDE + np.minimum(u, TSIDE - 1)
    ) * NTBIN + bins
    right = ((j - h + TSPAN) * TSIDE + min(n, TSIDE - 1)) * NTBIN + np.arange(NTBIN)
    a = THI[min(m, TMID - 1), left[:, :, None], right]
    a[~ok] = 0
    return np.maximum(a, 0), np.maximum(-a, 0)


@lru_cache(1)
def triple_prefix():
    sums = np.zeros((312, 25), object)
    for k, (m, d, s) in enumerate(TYPES):
        for weight, y, t in profile(m, d, s):
            pos = y - max(0, d) + 14
            assert 0 <= pos < 24 and weight >= 0
            sums[k, pos + 1] += int(weight)
    sums = np.cumsum(sums, axis=1)
    assert (sums[:, -1] == DEN).all()
    return sums


@lru_cache(4)
def triple_probs(h):
    # Exterior output heights are anchor-14 through anchor+9.
    anchors = np.arange(-54, 54)
    stop = np.clip(
        h + np.array(TCUT[1:] + (13,))[None, :] - anchors[:, None] + 14, 0, 24
    )
    prefix = triple_prefix()[:, stop].transpose(1, 0, 2)
    raw = np.diff(prefix, axis=2, prepend=0)
    assert raw.min() >= 0 and raw.sum(axis=2).max() <= DEN
    denominator = 16 * DEN
    upper = np.asarray(-((-raw * K) // denominator), np.int64)
    lower = np.asarray((raw * K) // denominator, np.int64)
    assert 0 <= lower.min() and upper.max() <= K // 16 and (lower <= upper).all()
    return upper, lower


def full_bond(h, m, j, n):
    original = bond_coordinates(h, m, j)
    if abs(h - j) > TSPAN:
        more = (np.zeros((108, 312, NTBIN), np.int64),) * 4
    else:
        more = triple_coefficients(h, m, j, n) + triple_probs(h)
    return tuple(
        np.concatenate([x, y], axis=-1) for x, y in zip(original, more, strict=True)
    )


NFEATURE = BOND_OFFSET + 4 * (NBIN + NTBIN)


def bond_table():
    size = NBIN * NM
    assert len(BCOEF) == WIDTH * size**2 + size * (size - 1) // 2
    assert all(type(a) == int and abs(a) * 512 <= SCALE for a in BCOEF)
    res = np.zeros((2 * WIDTH + 1, size, size), np.int64)
    it = iter(BCOEF)
    for d, i, j in product(range(WIDTH + 1), range(size), range(size)):
        if d or i < j:
            val = next(it)
            res[WIDTH + d, i, j] = val
            res[WIDTH - d, j, i] = -val
    assert np.array_equal(res, -res[::-1].transpose(0, 2, 1))
    return res


BT = bond_table()


@lru_cache(None)
def bond_slot(x):
    # The blank convention is the slot of -12.
    if x >= 13:
        return -1
    return sum(int(u <= max(-12, x)) for u in BCUT) - 1


def end_bond(m, h, k, d):
    if abs(h) > WIDTH or bond_slot(d) < 0 or not SAT:
        return 0
    return int(BT[WIDTH + h, NBIN * (k % NM) + bond_slot(d), NBIN * (m % NM)])


@lru_cache(40)
def coefficients(h, m):
    # Positive entries are rounded up and negative magnitudes down.
    # Both arrays are nonnegative in units of 1/(16 A).
    z = np.arange(-54, 54)[:, None]
    u, d, _ = coeff.T
    gap = z - np.maximum(0, d) - h
    slot = np.array([bond_slot(int(x)) for x in d])
    ok = (abs(gap) <= WIDTH) & (slot >= 0)
    ind = (u % NM) * NBIN + np.maximum(0, slot)
    band = slice((m % NM) * NBIN, (m % NM + 1) * NBIN)
    # The number of distinct coefficients is small enough to scale them
    # directly as Python integers before selection.
    rounded = np.array(
        [-((-16 * A * int(v)) // SCALE) for v in BT.flat], dtype=np.int64
    ).reshape(BT.shape)
    a = np.where(
        ok[:, :, None], rounded[np.clip(gap, -WIDTH, WIDTH) + WIDTH, ind, band], 0
    )
    assert a.min() >= -K // 16 and a.max() <= K // 16
    return np.maximum(a, 0), np.maximum(-a, 0)


@lru_cache(40)
def bond_probability(h, m, j):
    # Bin the message after inserting the exterior and then (h,m),
    # measured relative to the opposite central leader j.
    low = []
    high = []
    for x, s in product(range(-68, 63), S):
        row = [0] * NBIN
        for w, y, t in profile(m, x - h, s):
            k = bond_slot(h + y - j)
            if k >= 0:
                row[k] += w
        assert sum(row) <= DEN
        low.append([K * w // DEN for w in row])
        high.append([-((-K * w) // DEN) for w in row])

    def integrate_binned(data, sign):
        # The 108 overlapping windows are the same as in integrate().
        w = np.lib.stride_tricks.sliding_window_view(
            np.array(data, np.int64), 96, axis=0
        )[::4]
        assert w.shape == (108, NBIN, 96)
        z = project(unique, sign * w.reshape(108 * NBIN, 96).T, unique_tail)
        return sign * z.reshape(len(unique), 108, NBIN)[same].transpose(1, 0, 2)

    lo = integrate_binned(low, -1)
    hi = integrate_binned(high, 1)
    assert lo.min() >= 0 and hi.max() <= K + 100 and (lo <= hi).all()
    return (hi + 15) // 16, lo // 16


def bond_coordinates(h, m, j):
    a, b = coefficients(h, m)
    u, v = bond_probability(h, m, j)
    return a, b, u, v


def end_check(X, Y, skew):
    # The blank input can be represented by -12 in an insertion,
    # and by -29 on the exterior coordinate of the whole end expression.
    count = 0
    # The boundary terms have weight SHARE left over from L_0 and R_N.
    # Their second argument is blank. Section 4 gives a payment of
    # at least (3/50)*rho**max(0,b) at input height b.
    assert ETA == 0
    cap = [int(FACE * DEN * LAM * Q(3, 50) * RHO**b) for b in range(45)]
    for m in U:

        def end(x, s):
            u = 4 * (min(40, max(x, -29)) - BASE) + s
            t = 4 * (-12 - BASE)
            hor = X[0][u - 4, t - 4] + D * DEN - X[m][u, t]
            return 2 * D * (hor + skew[m][u, t]) - Y[m][u, t] - DEN * V * D

        assert end(-29, 0) <= 0
        for z, k, d, s in product(range(-37, 45), U, range(-12, 14), S):
            h = z - max(d, 0)
            price = sum(w * end(h + y, t) for w, y, t in profile(k, d, s))
            price += end_bond(m, h, k, d) * (FACE * DEN // SCALE)
            assert price <= cap[max(0, h + d)]
            count += 1
    assert count == 76752


def face(X, Y, skew, h, m, j, n):
    # Rows indexed by the outer atom of i. Columns by the output of
    # the neighboring row j. Omit the term canceled in the other direction.
    def view(table, x):
        return table[span(h - 29 - x, 40 - x), span(j - 2 - x, 49 - x)]

    def change(k, u):
        return view(X[u], k) - base + (k - h) * D * DEN

    base = view(X[m], h)
    result = change(h + 1, 0) + view(skew[m], h)
    for x in range(h + 1, j + 1):
        if owns(j, n, x):
            result += 2 * change(x, min(x - h - 1, 2))
    if m and j <= h - 2:
        if m == 2 and j < h - 2:
            result += 4 * (change(h, 0) + change(h, 1))
        else:
            result += 6 * change(h, 0)
    return (2 * D) * result - view(Y[m], h)


@lru_cache(None)
def input_law(h, m):
    # Weight matrix of the neighbor, input as a row.
    out = np.zeros((4 * (69 - h), 4 * (51 - h)), dtype=object)
    for i, (x, s) in enumerate(product(range(h - 29, 40), S)):
        for w, z, t in profile(m, x - h, s):
            out[i, 4 * (z + 2) + t] = w
    return out


def check_edges(X, Y, skew):
    # Above relative height 4 each central output agrees with
    # the translated free law including its mark, not just marginally.
    for m, x, s in product(U, range(-11, 13), S):
        a = {(z, t): w for w, z, t in profile(m, x, s) if z >= 5}
        b = {(x + z, t): w for w, z, t in rows[291 + s] if x + z >= 5}
        assert a == b

    # Both free terms of the current must cancel. Larger gaps saturate.
    for d, s, t in product(range(36), S, S):
        lhs = sum(w * flux(0, s, d + z, r) for w, z, r in rows[291 + t])
        rhs = sum(w * flux(d, t, z, r) for w, z, r in rows[291 + s])
        assert lhs + rhs == 0

    # One sign for each of the 97 representative first inputs and
    # each mark at relative height 12 of the second input.
    diff = X[2][span(-12, 13), span(12, 13)] - X[1][span(-12, 13), span(12, 13)]
    assert diff.shape == (100, 4) and np.all(diff < 0)
    assert all(np.array_equal(diff[0], r) for r in diff[1:4])

    # Independent boundary check before replacing larger gaps by 16.
    # On two blank inputs moving the first dense leader from -16 to
    # -17 changes the destination mark of the jump into -14.
    def first(d):
        f = face(X, Y, skew, -d, 0, 0, 0)[0]
        g = face(X, Y, skew, 0, 0, -d, 0)[0]
        return int(f @ input_law(0, 0)[0] + g @ input_law(-d, 0)[0])

    c16, c17 = first(16), first(17)
    assert (
        c17 - c16 == 4 * D * sum(w * diff[0, t] for w, y, t in rows[0] if y == -2) < 0
    )


# Use sparse exact Python integer products to sum both orientations.
def push(F, W):
    """Integer contraction. Share the columns for marks 0 and 1."""
    assert F.shape[1] == W.shape[1] and len(W) % 4 == 0
    # w0 f0 + w1 f1 = w0 (f0+f1) + (w1-w0) f1.
    wt = W.copy()
    wt[:, 1::4] -= wt[:, ::4]
    basis = F.T.copy()
    basis[::4] += basis[1::4]
    C = np.empty((len(wt), len(F)), dtype=object)
    for j, w in enumerate(wt):
        if j and np.array_equal(w, wt[j - 1]):
            C[j] = C[j - 1]
        elif j % 4 == 3 and np.array_equal(w, wt[j - 3] + wt[j - 2] - wt[j - 1]):
            # Only use a linear relation when checked for this exact input.
            C[j] = C[j - 3] + C[j - 2] - C[j - 1]
        else:
            ix = np.flatnonzero(w)
            values = w[ix]
            scale = gcd(*values)
            if scale > 1:
                C[j] = ((values // scale) @ basis[ix]) * scale
            else:
                C[j] = values @ basis[ix]
    return C.T


def raw(forms, d, m, n):
    """Matrix of the two directed contributions. Units before rounding are 1/(4 D^6)."""
    f = face(*forms, -d, m, 0, n)
    g = face(*forms, 0, n, -d, m)
    c = push(f, input_law(0, n)) + push(g, input_law(-d, m)).T
    assert (
        c.dtype == object and c.shape == (4 * (69 + d), 276) and abs(c).max() < 2**580
    )
    test_free(c, d, m, n)
    q = 2**661 // (4 * D**6)
    # Round the reciprocal in the direction that gives an upper bound.
    z = np.asarray(-((-c * (q + (c > 0).astype(object))) // (1 << 600)), dtype=np.int64)
    assert -A <= z.min() and z.max() <= A
    return z


# Exact ceiling of a matrix product divided by K. Evaluate the
# quadratic digit polynomials at 0, 1, -1, 2 and infinity. Every step
# is exact. Small integer dot products use the binary64 integer range.
RADIX = 1 << 20


def split(x):
    return x & (RADIX - 1), (x >> 20) & (RADIX - 1), x >> 40


assert (3 * NFEATURE + 12) * RADIX * (11 * RADIX + 4) < 2**53 and 96 * 2**46 < 2**53


def exactdot(x, y):
    # The absolute sum of products is < 2**53, even if all signs
    # are removed. Hence these binary64 dot products are exact integers,
    # including every partial sum, independently of summation order.
    return (x.astype(np.float64) @ y.T.astype(np.float64)).astype(np.int64)


def project(x, y, tail):
    assert x.shape[1] == y.shape[0] <= NFEATURE
    assert x.dtype == y.dtype == np.int64 and x.min() >= 0 and x.max() <= K
    assert (x >> 40).sum(axis=1).max() <= 3 * RADIX and x.sum(axis=1).max() <= 3 * K
    assert y.min() >= -A - 1024 and y.max() <= A
    assert tail.shape == (len(x), 96) and tail.dtype == np.int64
    # A missing fractional mass is at most tail/2**16. Round positive
    # multipliers up in units of 2**31, and keep the extra 2**15 factor.
    use_t = tail.any(axis=0)
    hi = (np.maximum(0, y[:96][use_t]) + (1 << 31) - 1) >> 31
    extra = exactdot(tail[:, use_t], hi.T)
    assert extra.min() >= 0 and extra.max() <= 96 * (1 << 46)
    use = x.any(axis=0)
    a, c, e = split(np.ascontiguousarray(x[:, use]))
    p, q, r = split(np.ascontiguousarray(y[use].T))
    v0 = exactdot(a, p)
    v4 = exactdot(e, r)
    plus = exactdot(a + c + e, p + q + r)
    minus = exactdot(a - c + e, p - q + r)
    twice = exactdot(a + 2 * c + 4 * e, p + 2 * q + 4 * r)
    odd = (plus - minus) >> 1
    v2 = ((plus + minus) >> 1) - v0 - v4
    v3 = (twice - v0 - 4 * v2 - 16 * v4 - 2 * odd) // 6
    v1 = odd - v3
    # Apply ceil(z/K) as 1 + floor((z-1)/K), propagating signed carries.
    carry = ((v0 - 1 + ((extra & 31) << 15)) >> 20) + (extra >> 5)
    carry = (carry + v1) >> 20
    carry = (carry + v2) >> 20
    return carry + v3 + (v4 << 20) + 1


# Nonnegative lower estimates to the two exterior credits.
def key(u, d, t):
    return 104 * u + 4 * (min(13, max(-12, d)) + 12) + t


TYPES = list(product(U, range(-12, 14), S))


def setup_profiles():
    P = np.zeros((312, 96), np.int64)
    for k, (u, d, s) in enumerate(TYPES):
        assert key(u, d, s) == k
        for w, y, t in profile(u, d, s):
            j = y - max(0, d) + 14
            assert 0 <= j < 24
            P[k, 4 * j + t] = w * K // DEN
        assert 0 <= K - int(P[k].sum()) <= 29
    return P


def floor_matrix(values):
    # Rows are in increasing order of the displacement of the window.
    # All entries are nonnegative. Negate the ceiling with zero tail to
    # compute the exact floor against the deliberately shortened masses.
    assert values.ndim == 2 and values.shape[1] == 96
    assert values.dtype == np.int64 and 0 <= values.min() and values.max() <= 2 * K
    return -project(unique, -values.T, np.zeros_like(unique)).T


def integrate(vals):
    grid = np.lib.stride_tricks.sliding_window_view(np.array(vals, np.int64), 96)[::4]
    assert grid.shape == (108, 96)
    return floor_matrix(grid)[:, same]


@lru_cache(None)
def inner_credit(j, v, k, big=False):
    # After the first row the new height is max(x,h) plus a displacement
    # -14,...,9. The base max(x,h) lies in [-16,62].
    ptr = np.arange(96)
    a = np.arange(-16, 63)[:, None] + ptr // 4 - 14
    if j is None:
        # Height function, independent of the output mark.
        htvals = np.array([ht(x, k) for x in range(-30, 72)], np.int64)
        values = htvals[a + 30]
    else:
        cols = 104 * v + 4 * (np.clip(a - j, -12, 13) + 12) + ptr % 4
        weight = 3 if big else WEIGHT[2, cols]
        values = (GA[j + 67, cols, k] * weight) // 8
    return floor_matrix(values)


@lru_cache(None)
def ht(x, k):
    if x < CUTS[k] or (k + 1 < len(CUTS) and x >= CUTS[k + 1]):
        return 0
    return K * 47 ** abs(x) // 50 ** abs(x)


def gain(h, u, x, t, k):
    return int(GA[h + 67, key(u, x - h, t), k])


def initialize(grid):
    global R, points, GA, coeff, unique, same, Hfirst, local, Hnext, Tail
    R = setup_profiles()
    Tail = discarded()
    unique, same = np.unique(R, axis=0, return_inverse=True, return_index=False)
    same = same.reshape(-1)
    assert np.array_equal(unique[same], R)
    global unique_tail
    unique_tail = Tail[np.unique(R, axis=0, return_index=True)[1]]
    assert np.array_equal(unique_tail[same], Tail)
    points = [
        [(i // 4 - 14, i % 4, int(w)) for i, w in enumerate(row) if w] for row in R
    ]
    coeff = np.array(TYPES, dtype=np.int64)
    GA = gain_table(grid)
    local = []
    Hfirst = []
    Hnext = {}
    for k in range(len(CUTS)):
        local.append(
            np.array(
                [
                    [gain(z - max(0, d), u, z + min(0, d), s, k) for u, d, s in TYPES]
                    for z in range(-54, 54)
                ],
                dtype=np.int64,
            )
        )
        height = np.array(
            [[ht(z + min(0, d), k) for u, d, s in TYPES] for z in range(-54, 54)],
            dtype=np.int64,
        )
        Hfirst.append(
            (height, integrate([ht(x, k) for x in range(-68, 63) for s in S]))
        )


def discarded():
    tail = np.zeros((312, 96), dtype=np.int64)
    for a, (u, d, s) in enumerate(TYPES):
        for w, y, t in profile(u, d, s):
            tail[a, 4 * (y - max(0, d) + 14) + t] = (
                ((w * K) % DEN) * 65536 + DEN - 1
            ) // DEN
    assert tail.min() >= 0 and tail.max() <= 65536
    return tail


SHARE = Q(3, 4)
WEIGHT = np.array(
    [
        [int(t) for t in s]
        for s in (
            "666633333333333633363333333333633666633363336363663663663363333663666666666666666666666633663366336644446666666633663336336333333333333336366333663333363363363666666636666666666666336633663336336633663366444466666666666666663366333633333363336363333333363333633333333333336336333636363336336633663366336633664444",
            "333366666666666366636636666366336333363633333333333333333336336333333333333333333333333366336633663344443333333333333333333366333333363633633333333366636633633333333363333333333333333333333363333333333333444433333333333333333333663366336633663636663666633333333333333333333363336333633363333333336633663366334444",
            "333333333333333333333363333633363333336336663636336336336633663336333333333333333333333333333333333344443333333366336663663633666666636363333666336633333336336333333333333333333333663366336633663366336633444433333333333333336633336333663336333333336333336666366666666666663633663363336633663366333333333333334444",
        )
    ],
    dtype=np.int64,
)
assert WEIGHT.shape == (3, 312)
assert 3 <= WEIGHT.min() and WEIGHT.max() <= 6
assert (WEIGHT.sum(axis=0) == 12).all()
assert all(
    tuple(WEIGHT[:, k]) == (6, 3, 3) for k, (_, y, _) in enumerate(TYPES) if y == -12
)

assert Q(3, 4) <= SHARE <= 1 and SHARE.denominator <= 8


def credits(h, u, j, v):
    # Allocate by the actual second input in each of the three positions.
    p, q = SHARE.as_integer_ratio()
    assert 0 < p <= q <= 8 and p <= 3 * q - 2 * p <= 20
    active = (np.arange(-54, 54)[:, None] > h - 38) & ((h, j) != (0, -16))
    first_weight = np.where(active, WEIGHT[0], 3)
    big = abs(h - j) == 16
    low = np.arange(-54, 54)[:, None] <= h - 38
    half1 = 1 if big else np.where(low, 2, 1)
    half0 = 1 if big else np.where(low | (coeff[:, 1] == -12), 2, 1)
    # At each height band the first gain is paired with an opposite
    # height after two insertions, the second after one, the third before.
    num, den = (128 * LAM).as_integer_ratio()
    assert 0 < 12 * num <= den <= 10**9
    assert -16 <= h <= 0 and -16 <= j <= 0
    x = np.arange(-68, 63)[:, None]
    index = 104 * u + 4 * (np.clip(x - h, -12, 13) + 12) + np.arange(4)
    law = same[index]
    level = np.maximum(x, h) + 16
    out = []
    for k in range(len(CUTS)):
        key = (h, u, k, big)
        if key not in Hnext:
            vals = inner_credit(None, None, k)[level, law]
            Hnext[key] = (
                integrate(vals.reshape(-1)),
                integrate(
                    (
                        (GA[h + 67, index, k] * (3 if big else WEIGHT[1, index])) // 8
                    ).reshape(-1)
                ),
            )
        ht2, g1 = Hnext[key]
        vals = inner_credit(j, v, k, big)[level, law]
        g2 = integrate(vals.reshape(-1))
        ht0, ht1 = Hfirst[k]
        g0 = local[k] * first_weight // 8
        for s, b in ((g0, ht2), (g1, ht1 // half1), (g2, ht0 // half0)):
            assert 0 <= b.min() <= b.max() <= K and 0 <= s.min() <= s.max() <= K
            whole, part = np.divmod(s, den)
            gain0 = whole * num + (part * num) // den
            assert 0 <= gain0.min() <= gain0.max() <= K // 12
            out.append((2 * gain0, b // 64))
    assert 96 + 2 * len(out) == BOND_OFFSET
    return out


def valid(h, m, j, n, rhs, flag):
    # If a marked central leader has no inner support, force an outer donor.
    need = m and (not owns(j, n, h) or (h == j and n and flag == rhs))
    u, d, mark = coeff.T
    z = np.arange(-54, 54)[:, None]
    l = z - np.maximum(d, 0)
    strong = (u == 0) | (d > -2) | ((d == -2) & (mark < 2))
    ok = (z >= h - 38) & (strong | (l == h) | (l < h - m))
    if need:
        ok &= strong & ((l == h) | (h < l - u))
    ok &= (d != 13) | (u == 0)
    assert ok.shape == (108, 312)
    return ok


def windows(grid, lo):
    # One 24-height window for each possible anchor. Low entries
    # preserve their mark. Above the top the contact contributes zero.
    assert grid.ndim == 2 and grid.shape[0] == 4 * (40 - lo)
    idx = np.maximum(np.arange(-68, 63) - lo, 0)
    pad = grid.reshape(-1, 4, grid.shape[1])[np.minimum(idx, 39 - lo)]
    pad[idx >= 40 - lo] = 0
    return np.lib.stride_tricks.sliding_window_view(pad.reshape(524, -1), 96, axis=0)[
        ::4
    ].transpose(0, 2, 1)


def left_sign(x, y, tail):
    """Cover easy columns first. Use the exact digit product on every survivor."""
    assert x.shape[1] == y.shape[0] == NFEATURE
    assert x.dtype == y.dtype == np.int64 and x.min() >= 0 and x.max() <= K
    assert y.min() >= -A - 1024 and y.max() <= A
    assert tail.min() >= 0 and tail.max() <= 65536
    active = x.any(axis=0)
    active[:96] |= tail.any(axis=0)
    relevant = y[active]
    need = (relevant > 0).any(axis=0)
    if not need.any():
        return True
    # In units of 2**36, each exact nonnegative first factor lies between
    # floor(x/2**36) and that integer plus one (including its discarded part).
    # In each column round y upwards to at most 21 magnitude bits.
    z = relevant[:, need]
    mag = np.abs(z).max(axis=0)
    shifts = np.fromiter(
        (max(0, int(m).bit_length() - 21) for m in mag), dtype=np.int64, count=len(mag)
    )
    upper = -((-z) >> shifts)
    assert np.abs(upper).max() <= 1 << 21 and NFEATURE * (1 << 45) < 2**53
    screen = exactdot((x[:, active] >> 36), upper.T)
    screen += np.maximum(upper, 0).sum(axis=0)
    remaining = screen.max(axis=0) > 0
    if not remaining.any():
        return True
    # A row entirely certified in the first test also drops out.
    rows = screen.max(axis=1) > 0
    return (
        project(x[rows], y[:, np.flatnonzero(need)[remaining]], tail[rows]).max() <= 0
    )


def verify_rect(Z, left, right, key0, lab):
    d, m, n, g = key0
    okL = valid(-d, m, 0, n, False, g)
    okR = valid(0, n, -d, m, True, g)
    assert not lab[~okR].any()
    count = int(lab.max())
    assert count >= 1
    assigned = lab[okR]
    order = assigned.argsort()
    groups, offsets = np.unique(assigned[order], return_index=True)
    assert np.array_equal(groups, np.arange(count + 1))
    w = windows(Z.T, -29)
    # Compute all allowed right projections. For each class, use
    # the coordinatewise maximum and the smallest credits.
    rows = np.empty((len(assigned), len(Z)), np.int64)
    pos = 0
    for k, ok in enumerate(okR):
        nrow = int(ok.sum())
        if nrow:
            # Coalesce identical rounded rows only for the contact projection.
            if w[k].max() <= E and not lab[k, ok].any():
                # A probability average cannot exceed its largest entry.
                rows[pos : pos + nrow] = E
                pos += nrow
                continue
            ids, rev = np.unique(same[ok], return_inverse=True)
            rows[pos : pos + nrow] = project(unique[ids], w[k], unique_tail[ids])[
                rev.reshape(-1)
            ]
            pos += nrow
    assert pos == len(rows) and rows.min() >= -A and rows.max() <= A
    top = np.maximum.reduceat(rows[order], offsets, axis=0)
    assert top[0].max() <= E
    h = top[1:] - E
    assert h.min() >= -A - 1024 and h.max() <= A
    del rows
    work = windows(h.T, -29 - d)
    lhs = np.empty((312, NFEATURE), dtype=np.int64)
    rhs = np.empty((NFEATURE, count), dtype=np.int64)
    for t, (gain0, ht0) in enumerate(right):
        u = np.minimum.reduceat(gain0[okR][order], offsets)[1:]
        v = np.minimum.reduceat(ht0[okR][order], offsets)[1:]
        assert 0 <= u.min() <= u.max() <= K // 4 and 0 <= v.min() <= v.max() <= K
        rhs[96 + 2 * t] = -u
        rhs[97 + 2 * t] = -v
    a, b, u, v = full_bond(0, n, -d, m)
    rhs_bond = np.concatenate([u, -v, a, -b], axis=-1)
    top_bond = np.maximum.reduceat(rhs_bond[okR][order], offsets, axis=0)
    lhs_bond = np.concatenate(full_bond(-d, m, 0, n), axis=-1)
    assert (top_bond[0, lhs_bond[okL].any(axis=0)] <= 0).all()
    rhs[BOND_OFFSET:] = top_bond[1:].T
    del rhs_bond
    for k, ok in enumerate(okL):
        tall = int(ok.sum())
        if tall:
            lhs[:tall, :96] = R[ok]
            for t, (gain0, ht0) in enumerate(left):
                lhs[:tall, 96 + 2 * t] = ht0[k, ok]
                lhs[:tall, 97 + 2 * t] = gain0[k, ok]
            lhs[:tall, BOND_OFFSET:] = lhs_bond[k, ok]
            rhs[:96] = work[k]
            assert left_sign(lhs[:tall], rhs, Tail[ok]), (key0, k)
    return (
        count,
        int(okL.sum()) * count,
        len(assigned) * len(Z),
        (NFEATURE - 96) * len(assigned),
    )


# Direct estimates on exterior inputs for which both steps are free.
FINE = 10**38
SMALL = Q(1, 10**35)
FLOOR = -3
FINISH = 49


def init_free(grid):
    global REWEIGHT, FLAW
    # Conditional on the increment of a free step, marks 0 and 1
    # have equal mass. FLAW stores either mass in units 1/(2D).
    FLAW = np.zeros((4, 19), object)
    for t in S:
        law = {(y, s): w for w, y, s in rows[291 + t]}
        assert len(law) == 38
        for y in range(-9, 10):
            w = law[y, 0]
            assert w == law[y, 1] and w % D == 0
            FLAW[t, y + 9] = w // D
        assert FLAW[t].sum() == D
    # Table of the W increment in units 1/FINE. Input heights of the
    # first argument, relative to the leader, range from -12 through 64.
    table = []
    for i, (_, delta, _) in enumerate(TYPES):
        add = LIFT if 6 <= delta <= 12 else 0
        row = []
        for j in range(-12, 65):
            val = Q(grid[i][min(50, j) + 50], K) + add
            row.append(int(FINE * RHO ** abs(j) * val))
        table.append(row)
    REWEIGHT = np.array(table, object)
    assert REWEIGHT.min() >= 0


def free_step(x):
    # Input heights -12,...,39. Omit higher terms by zero extension.
    assert x.dtype == object and x.shape[0] == 52
    a = np.zeros((70, x.shape[1]), object)
    a[:52] = x
    win = np.lib.stride_tricks.sliding_window_view(a, 19, axis=0)
    return (win @ FLAW.T).transpose(0, 2, 1).reshape(208, -1)


@lru_cache(None)
def direct_middle(h, m, big):
    table = np.zeros((52, 52), object)
    for y in range(-12, 40):
        for t in (0, 1):
            # Two possible marks on the opposite output.
            k = key(m, y - h, t)
            mult = 3 if big else int(WEIGHT[1, k])
            table[y + 12] += (2 * mult) * REWEIGHT[k, -h : 52 - h]
    return table


def direct_inner(h, m, j, n):
    # At height y of the exterior output, take a lower bound for
    # W_j(b,V) averaged over V, then sum over the two marks at y.
    values = np.zeros((52, 52), object)
    for y in range(-12, 40):
        for t in (0, 1):
            for w, x, s in profile(m, y - h, t):
                k = key(n, h + x - j, s)
                if TYPES[k][1] < 13:
                    mult = 3 if abs(h - j) == 16 else int(WEIGHT[2, k])
                    values[y + 12] += (w * mult) * REWEIGHT[k, 9 - j : 61 - j]
    return free_step(values // DEN)


def test_free(contact, d, m, n):
    # Unrounded raw contact in units 1/(4 D^6).
    block = contact[-208:, -208:]
    s = block[::4, ::4] + block[1::4, ::4] + block[::4, 1::4] + block[1::4, 1::4]
    raw_hi = -((-s * FINE) // (4 * D**6))
    mid = direct_middle(-d, m, d == 16) + direct_middle(0, n, d == 16).T
    p, q = ((LAM + EXTRA) / 4).as_integer_ratio()
    expr = free_step(free_step(raw_hi * q - mid * p).T).T
    inner_left = direct_inner(-d, m, 0, n)
    inner_right = direct_inner(0, n, -d, m)
    expr -= (2 * D * p) * (
        inner_left.repeat(4, axis=1) + inner_right.repeat(4, axis=1).T
    )
    den = FINE * (2 * D) ** 2 * q
    code = (54 + np.arange(FLOOR, FINISH).repeat(4)) * 312 + 100 + np.arange(208) % 4
    assert np.array_equal(coeff[code % 312, 1], np.full(208, 13))
    tested = 0
    for g in range(2 if d == 0 and m and n else 1):
        left = valid(-d, m, 0, n, False, g).ravel()[code]
        right = valid(0, n, -d, m, True, g).ravel()[code]
        sel = expr[np.ix_(left, right)]
        if sel.size:
            assert sel.max() <= int(den * SMALL), (d, m, n, g, float(Q(sel.max(), den)))
        tested += sel.size
    return tested


def extra_cost(N):
    return 3 * (LAM + EXTRA) * (1 + XI) * (MASS + 2 * (N + 1) * BETA) / (1 - DEDUCTION)


def ceil_sqrt(y):
    """Least integer with square at least the positive rational y."""
    assert y > 0
    z = isqrt(y.numerator // y.denominator)
    out = z + (z * z < y)
    assert (out - 1) ** 2 < y <= out**2
    return out


def price():
    # The single length parameter is a proposal. Everything below is rational.
    R = LENGTH
    N = 10 * R
    assert R > 100 and N > 12
    speed = Q(V, D) + (2 * ETA + N * SMALL + extra_cost(N)) / 4
    assert 0 < speed < 3

    def atan_trunc(z, count):
        return sum(Q((-1) ** i, (2 * i + 1) * z ** (2 * i + 1)) for i in range(count))

    pi0 = Q(31415926, 10**7)
    assert 16 * atan_trunc(5, 8) - 4 * atan_trunc(239, 3) > pi0
    var = Q(sum(k * k * mat[0][0] for k, mat in enumerate(T["P"], -9)), D)
    assert 0 < var < 2

    def initial(half):
        return 11 + ceil_sqrt((4 * half + 1) * var / pi0)

    c = Q(1609438, 10**6)
    b0 = 16
    inv_s = ceil_sqrt(2 * R / (speed * c))
    s = Q(1, inv_s)
    gap = 41 * inv_s
    X, Y = 4 * R - gap, 4 * R
    assert 0 < gap < R < R + gap < X < Y <= 5 * R
    bx, by = initial(R), initial(R + gap)
    assert bx < X and by < Y

    def exp_floor(z):
        assert z > 0
        return sum(Q(z) ** i / factorial(i) for i in range(51))

    assert exp_floor(c) > 5 + 2 / exp_floor(b0) + 13 / exp_floor(40)
    w = s / (2 + s)
    q = 2 * (w + w**3 / 3 + w**5 / 5)
    lower = (q * (X - bx) / speed - c) / (s * X)
    assert q * (Y - by) / speed >= lower * s * X + c + b0
    result = Q((lower * 10**14) // 1, 10**14)
    theta = s * result
    assert theta * (X - 2 * R) >= 40
    assert q * (X - bx) / speed >= theta * X + c
    assert q * (Y - by) / speed >= theta * X + c + b0
    print("R, offset, Bx, By, inv_s", R, gap, bx, by, inv_s, file=sys.stderr)
    print("drift bound", speed, file=sys.stderr)
    return result


def solve():
    check_rows()
    for m, x, s in TYPES:
        law = profile(m, x, s)
        assert all(y >= -2 and (y != -2 or t < 2) for w, y, t in law)
    check_flat()
    grid = check_prices()
    forms = make_forms()
    check_edges(*forms)
    end_check(*forms)
    initialize(grid)
    init_free(grid)
    totals = [0] * 4
    row = 0
    for d, m, n in CASES:
        Z = raw(forms, d, m, n)
        left = credits(-d, m, 0, n)
        right = credits(0, n, -d, m)
        for g in range(2 if d == 0 and m and n else 1):
            assert RECTS[row] == (d, m, n, g)
            counted = verify_rect(Z, left, right, RECTS[row], labels[row])
            row += 1
            totals = [x + y for x, y in zip(totals, counted, strict=True)]
        if row % 10 == 0 or row == 147:
            print("rectangles", row, "groups", totals[0], file=sys.stderr, flush=True)
    assert row == 147 and totals == [66547, 1632278036, 685949928, 313651800]
    assert sum(totals[1:]) == 2631879764
    print(
        "active comparisons",
        totals[1:],
        "total",
        sum(totals[1:]),
        file=sys.stderr,
        flush=True,
    )
    return price()


# Data only. The first LZMA stream expands to JSON with row weights
# and coefficients. The second expands to one uint16 per potential right
# input, in RECTS order. No matrix of contacts or signs is supplied.
# fmt: off
TABLES = (
    b"/Td6WFoAAATm1rRGAgAhARgAAABHWDpD5g4L7/5dAD2IhOIh36rmesq4aZvT+RHMbsvhgcZEAa3TdYiqkC+i5wwJ+ZL9XOqA"
    b"JO78UUYBw1TaNWuZDzA8wo74k6/d3e+9faE82lxINNp5fIX4s6N+8osHECTXCRsnXQKX79642c1F0lEKgAyUUfPNwblwhH5a"
    b"HDfKeC7JguEcBh46VRN2IAXmcbBjfkOYkzPrOs0w53vZfQ5UAaNvVw51vKAGXeg3HF5qgEg1LdX988blPB1viUBp22utrYLw"
    b"UttWxvoQPSVXgLXQZH+fHsGZt8a8xW226rTqNEiFVwcc0ju+Y3mpV6qPGP40puZLGzQluqG1uILE2vZOFTjV5Y5egDWx82U5"
    b"YjF1oZZYpuIsqsgfU3LsTXtw0IPaxYPPLZhrwNTJquupMQnOpCnWQmkZM2U8j1tIqbjRNiSXJbqFpMZiO3pvpX9oFHhK1/K4"
    b"P2UyVDipWlMIMP7E/gm1iCiXSw+Mzp+np57qNWD6nMemn3Su6YBVgclZXfN8Zct3ck4Mc74VzkyP0TPdX2LKL0Qa8yNHr675"
    b"Ct8Tc9ACZdCr31BWRqCCjEBi+ZyQwTgHWng4KspE3K9rSAK7/JkN7fmUKmAmQHu4nhEZgXzuxBtg98gdt2KmVTGhO/+hmSNu"
    b"0xevyCLOt3472sHutuMJdl8Gcw0XZzfixlIwk8lau0Ir9r78+cEQFEVicf5LtolAyUGAmAzxa28uFEb3QGj6UbEMVX1N0muH"
    b"RsckePWB2O+vIsOHxd9RydwOP7zXSFuAJafB7w+9sMQEbige+kiYydvn9QUX0XzHjQ7skE2XVVEBrvXnod7mWFcAOHyTo+/3"
    b"j8K2y1n/Q5Id0q4Pa+FWNYsz5G/TqYLi3JTA1tu0xyZ1Z7LlVyI4ukFl9o4x3hXJ/nFl98a0W2TmqroNgl19mLKO0B/QqibQ"
    b"aNyUirErzI5HsgmMpfrqqBPrbGRKJtuHW5BspWtSvvhYRg5aLCSACqHjENdzJbbaLENapKB1Lka/qnsRDYSuuwnx/JY28pu5"
    b"TmMDU0E3nmX94Eh3LzYgMU+bNEpgvFMn84XWCzR4O8JS+/gy4YgNKSqhDWLYhuHrRV2we/xrs7LDmO/8IIR3kVFaJrnRwprr"
    b"vf0tIY8p2AXUp+MbTZOO6XFCaNF78L0bOLXx7Zj69qKJHv/FVGXXgTcWAKRM1VaO36vTA6aPDLTgg7EIAJaD8IdTSWB9iGYd"
    b"jzFlR0aIwWyC62ink3ZncztnucX8u106LDvGgV586qsA5uR1DCAdE5gxZ4o/a4ahPxxg1j7CwARG01bm/EtyvcvmaXKq5orI"
    b"ArU74MYbz8snCAgb55KmahPHQyA4W3zwGD7f27dee8IXlfN2ndNeT5MpYKVnQtdpmNXIGyN4zS55Tk+QOcw9KS04zvq86NEg"
    b"mQWKrqlwgFS7J6WksBQIOKp+0At7sD6NVr1yXMO+dAaBAYWDQ4dz4b0wPHCs+TgisDE/hLWsUv5xBoBTFy6PQdOy4GFjqb1g"
    b"Cy29x/lNzDW54NkpvxXTjSv+ScQ3q6UuUU6ti+yMUOgK23ewryU2KaqOycRWU3JZ40jkD22tH23AFyvDJrz9u1NdD3KVHuAI"
    b"1IXB63pVfiUf8WO1HeS1xdGxsh1iEdpi9BWAcF9tvSLFNrMtBr5/Mgp+21TZ9QaEDPqvNwulUlptyolTiefyEQecM67m4W4k"
    b"6jSMit6+5z241Uw7PkFfduba0Vd/8FCxTfggnIGnH83Zk82m7074LcL3x/unIR2HtKsKDzNmCsRXvlimd3XQThFNAZWCKJGG"
    b"r1HZV/I7zfa0eavHhwEOi8fT59+RqoKwcPRoIZQptMF8PvmXMD6TmYBrqLHfdx5YHdioTYuSc2kw9naoLfvXPdNES7IHZqPB"
    b"rOId0qPCgDfmtVfqtPJcJUPQv7UTnRDXWcZPlTibmbUBnepI+u/1+t48nIHG65S3XGVxzqffsHsnZu6g5lSz0H2N03wwyyo+"
    b"nUu+FEkxrn54iUbsmoF2XHFxMrs6yYW8W1pnEEuSYzRo5zb0QtJ5uhWAY58P5pX/IQZd0J/UzMQLwPGbyBUYqtp1g5m4vrbs"
    b"QTjaD6h/f2r67H5cX2UaVl+6hyojvVPimuLpFSVdxsTFytOCeWpVlYSTp7EQF4Yjbn1PV7tVtZaxxpJ3umtjMbgx/oS+dFA5"
    b"DVg7VUxBcT5zZBbGQPctBP99PureRfagtpRtSpjjPiHNcJ51nItmxyHxY6ipoUCQauJmwDlUrJJMaInM9RaTVDIAgfA8S9Qb"
    b"yGnY1tDJ2x/p/AoXxM4Ist1+c9inxqDNAlKbuOYhgkS9RSZ/RUgTTGrj3llmLVUuCh4E33L9n3Wrf9AXEfObJdrHz+NG9fpo"
    b"wOK9EgfggKhGrQ+PNW2LEZIqdxwoIVaBQrEpjh9Mt9fTTRr5gzslaljIkjgYai0zaaxRKDc+01kWCUgWArJaj9r1R6PbOUDo"
    b"sBBxIoPLZN2wk5/4mzV94omla/jPYgGv+dohqMZOxhMOhoHTEtUNneBsYiTaZ06xr1ojgiZEXrMp0he4vHLED2usxXTfSmkv"
    b"lyWx0wjVDN74vG9r4JWa4cKmNXnCetjW9evIkuaAKLmmH+VSGiXRAZxgjsdZaKzvenG2g+D6iX6niGtxyMKAXV4/cYf294EG"
    b"28DfSfi02V8+/W4WdJSLODWhXGnPsvqQLFt6OoqbK6eraucEkAybDMVYFjnNlbvJzFqNbvWJ5SwhGlCOFQYRrTqRsDQNBblN"
    b"+czMHYFyV8+MKO/eiM8YuT1ULjLUIgXvfTuWN/2pOecTWCLRXUYrxeDydfE3yiMQbC8AWOONAd8TJofWvVYl9u0OPirEBTc5"
    b"YrgrZ3s/qy5b1/iAIfNg87ZOeZR4psPc6TckRbqYXajE2rzCOhcGn/PvHd8pcYijByNCSFwLWdz38FbXI7ZdK88EWOtYz3ow"
    b"1qzoM7aMWD6e2oV5XDUD2If4clCughlaTSuD8eL6UQ4Yy3El2SoB26whmWLAijm7ICU5uCCvRJ9ESYTcIu0Xrfk1014tf2xJ"
    b"A7sbY/6bFeJZXz/XYUu1Jnko65CrNhFsZp7EmVqqcesfomRhXeB+MYMfXHz4sH4+89zSCloAPKnNIsYR+/USqjTC2JzvJySe"
    b"qr4Ub8ygbXPOWQKR3N0tfPzJcAYrz6I1HXu2cAgFHwK0/srqMjleDUzLUNtcCBzDdjErduPpCPMPxxbvubeqgI1tXdO+UGuu"
    b"NHNsg3u32pRwrZ5091qn7nFp/g+vQ8rlz17MNirxSy3Y6v4yiyxwj3E953FpH7Ve6HhprEFPrzlN0xdnNRjNo21E0tyvfjsq"
    b"CrmenkMVb9NWlFdl7DVq3+a3qhpEHEju2kDut4NJCgz/QUWPGABCvE/nYdAXVp7CkGykrqUwXOmSW5/SL7Vjw0C06q5BgS+h"
    b"bfFVvlyArQuht2Yx3Lv6yoHrtfyiwtoPRd7+dEnQDGHzQQlHf9N6K09QUls6TKy0J5JU94VJwyhMINbbSFsyJmqhk3dcsWX/"
    b"0MpDuVpzLAhsU0c73ZcHKEynueLfrtLXbuFgZj77e5AJ5T4Kwhlbe16Vg1gkQ4FAGM5gZ/jYAr2VRrmf/etbWOO20rLJZIy8"
    b"SeOeOC2/eFihZ2yjgMi1JKGSBCcT+NWUi6fa+xHJTDHVJZ4W7p5h/ijFhnE0R1XQ0RnzLE8gUyLvseWprkB0V9WlzUa37UTh"
    b"crPD/x6fvvNe4CHrWD0f06krNgvfd5nSCnSrEXZZBicv7MzgziQ9Zwqt+YFTen05HWuRkVX3IbApoEOVqmqUd9Ka5z3fYO5a"
    b"LiiVDFR4ZI/vy+jujWKAvbXZJIU1N1ccqWEP7qzOEb728xa0/qxjb9Arwljl45p1SHE15YxhO9V8q/ln9HSCE+sKMMkjtv7Z"
    b"LHMfkutPtKIXaxQUgPxlZ9pNAO1osFkU0Jfr7q3YEU2vTEvuMaV6O0TLVUUSU3nnpdB6DVUmixvreFLKpFDQoyCgJujwEp8y"
    b"YXNNY8Og8pBcU9Y8AVlFddwaHdEq0EItQMoigfQEFPtmkm8YCLZI1pbAa9qvwdWfuPrdfbXS3sYsHQVaKWY2w5FUK0nldSk9"
    b"Ph/5TYkGQDam0U/q8+OYaBGsXwonVRTTIQ9bBS7qCSER64zhgRcJyYTXUx7sjjdBk5qhFp/miRP+KijSHHllffQcS0f57uW4"
    b"2AKcF3QsxmsKbWwXXsJb29/Zc6DwtI550M6bikBO6rORpCi0iyhXINDxLHp6WIg2fZtYKudshWKuv5VLd6omUp18GsYaUcoR"
    b"Vc4eDfKiNOpW0njDDjSnztZe43bRxAXsZwn5kkyqkzpTcrq5eFHqWi7prQlvGCx+u84sXDe8ykyiu5kcyxeuksk95BvW5LCq"
    b"VLeg5iDGnshI51BOG/Soj/6CdgdrqX3N/8oeoi+6TBfA/SfcS28GjJm4Eca5vAuPDzVmnbJz8hQtG/DSvTiKb8nM6uWCT6Ee"
    b"ckXt/RQdcm6CGFdUDOOQSJJZqKyLxa+JzejnStjpNn0m4fajS3GW/CAp6ZilWMq1FgWBKWX0//VzeDtw1o7iUG+p72gTDjVj"
    b"H0XjzVZ6nDzJKfhEFd2e2uSixhZ7UtPV+JEQfEtBbwnA4pWCWETS2CkmJFX7v8GQYBeYPJoLPYMbL7ZKwyghLPMtAxY+OI46"
    b"PbPiu9pGfmWYSABQdtm1/Qx6js/RUJZZBAY0cZq7hUdGneyDssor364HzBSdXXjodAQNcEnNtEVpnoWveJ9IrCD9eeAewRFg"
    b"VfAIeq6nM9BsK9gePwb4o2oI3tYD+Z8USlY6Hvn1VQr9AE9ZtfUY82KpZj98reXr8QlrYO0KdbN8ntNQV1iQJ4IFTPc4bBZ6"
    b"T844LJ2m3yX4uPHM6cxZPChTymxRC38D2sCyrVlGymvWn/oOmBIqEzkC+srxMQ1ISdviNZwhkfLXt36k5iISkdLnXVDbasoX"
    b"zDz4UpdlAmJ0zlU4o3LY1/5NlkaLArmWvcEtlUpU180UtLQoFy9CHYInPxDMpriaBIlHv7WFm3r9E1a5u5qZmDuoTRX64WRH"
    b"n/v9so0r9NkG7yvUa03HiZGs7V61eDUII3vg2KIk3EZ3m7hbpLojcjvpytoP+IXla/zMMtDPRzJhpdVuSAawy1QVJHCc3lEh"
    b"rZ5EQny9Px7UGkUr8u6a6hIArwsfTJiVjbMMB8yIGZNgvmPgx8aMlzgjb1lGegLw0sS8xo8D3K2jt6b84EnuTq3qmrCrFYb4"
    b"Js9i/FOKAXLO0Mize1M3p4ow4CrzJJNowF/DqQfc16s1RkDKdKS5gk2xZwTfHebRfbyUo+FpDNnAVrJqhqx4ZmgRnruoLIWs"
    b"NOqT98K3VEtfux6qKyqKEO6RfOk3Dn+JZvwZnhX0liNWljvMmoVLMenYmFRfQ4VUC3DFEJpTV5UcrQzO4imtVZs+1hCZTXIn"
    b"86hm7t3lo7l8MfpBtraaJj0RYpGQACo56acmB+ASQbfjpx0y0cmhQJuG9yVduHhnZFkdPzsu+FDgYLkEhW2rVCQ4K8UY585Z"
    b"e9ddmaZahLhpBd7a4oxlb7tsYIcIj3UZcTu4p7DwRKGecATfBN/1RuC8W6CbzXMUf8EKp+hIFfKDDg2b8lFe/ENvBR2MGz/+"
    b"Cve23BH9dnl6m1sC3R7+5ZxWfwt7wpw7xMtL2FX/lw8RgNAKyUvBoCAXzwhIg6Hpz2VgU7Das9dAmxw3KdSxyx8Bt64F5883"
    b"FSH4iY+WuSyjFQSu9THtQWTYxZQFWTqu1UoRgDhtZC9LvsgCpfOxEaNbDuoZEmBTbgegurxx3+iavQjs0HDrS/zO87nS/B8I"
    b"etTC5HmRs5uwsQZumJijspNey+XDBfCKgcFnEvuw9uVFP+7IuJWsHwlGfv5vu+VFlYNRhM+HZs9HmolcU4fVdQDHXxrvy1sp"
    b"z1BIRgZwFz9tR1DMAnsnIQn4OAhoFkXNSE3RbBcpEzMvxJgNNoD+3RP887jDmkeCNBM8yyMsK0qnvzhakK1Zxyp5f+3oytNH"
    b"PsrnlJzhPaaMuvpxccMnAr5JGgtQciLZ+IT6B+fHfrOLlD5IrKL9tVdVbkZgQpQwAP/3L/XjeCIEk4NnE2xyEuoAOWS7njwn"
    b"7I++u3gUJ2mAefYZT0E0aLcyDOkVCBNJGWGEc6fXtDItnARAVMSxV4ci4GS8JGH5QjBtjLT6t7SUsrd+I282EnqzH/Lbgind"
    b"6PJJ3ZUjmWhPQ8HjIeAUlTIlSWPDZDV+DDjI7V1IE9kugL9ub5nUWQ/SukKNRr+eMJg+Jtkyv89GHMgf9eE7TLuxzBa8piqj"
    b"5tmYgKqo/FT9HvgjldhYk5r8REFTR90QJJg3XLigg44KGkW0QsKQAga/OgZ9BF71O3+sHf4qmu2tpZgPYlOFSR1V/DesogzB"
    b"EmrM+xce5CXub1T+LV8Uqe6SsJjqJd88GflK5BQY2r9ltJ9fjRbzWzniQUVbHIkczY2CnubqPClYLCdRaOkWqTToZh+e3hJ/"
    b"Ji4zLArQos+aplx6VsJSkAwXx8ha+W0bUOpgLPIFai8vnVc7TUTO89W+lJwcsPmdKDEPAVlS0m902xjym22m7H2PGOX28WPq"
    b"XAB7JtvXAg7BPkYd6zV/5VDngIlmUXNY76Cy6aMvSx1aBPxJaQwrDVwRQT/baIH+K0fTx0xL2pmFiMNou0MF6uwYm5YgerXY"
    b"lGB+9wDhXxpn4lwRziUpyt6lR7LrPjbmlL9VnTqpQiJNpii5VuMAh7+5hQARdWBHkKEE85GLZKoJ2i9QaW9Xgsusjyk2BWpv"
    b"V6nkkvUSuisNPPNxkb6nGkBgwzqQqNgcbt3vighddvbAfbbd2trry9Utpn60V3twPet7UOeCSCjM6rrI+0ZRnHEKEJuGOxwo"
    b"B/CpTfjpP3gLDje5PJrgw9J+XNq5iW01Dzk0/2MR5zHZ6biC33FKsp4rBB1kIwRI2qZqYYmSAS5iUIObzNZHCZyzVirbCg/9"
    b"C8fvA7J1Epk01pCZT4K/j+F9AJVOSa50kXLbyAJs0td27X5dzi5o1lfN2N4yXzCF+qEMAom/XPdaEgc0itROECUVuh9JPy6y"
    b"IyfJ7jO/Vt5xtzdcAlUQd75Mz+IaAxpVBcrFMhL7YMzksv5kPrGhkgkcCsKHJbMZwICXXNZB5OPEX9e/itctMyC9Tx21KD+/"
    b"ZXCpgO3JMQCsKZDuZUdoG18vFBFQVRdVRIuQYcGR9vi/E+2++J94coI4Mg3Kbd5bu5pYKQ1AGXAG1C9o5B05SGP5Tk6dODR3"
    b"JvtGKQMTixFos0DG0+K8rdXKK6+sR5LEk8qsJrbE4TsinMsgtX3DEEgT9QeItrewG2ZYKw5fuzOID5BD94RMkSQ/yBUaeCjP"
    b"aXczM5qdH974ScTHx4i1HRbYYBwl/KDJLFlDy7n/JykKQjqgyTlRphGH+avkqxEKLv2N7+N1eWUxB3h2HLWuf2SWyVaIXUIw"
    b"5rDupB9f495yp1VW5jBe8SQMrSlcAt99fhByak9M7FRwUQA/Zr0Mf/+vdn6thvrnrtz2iO/Qy7sNdpT3v9e/L6yttdtuLrtv"
    b"vxFf45UeA4gYEHYAiuczmABSnStZYfoentpbeAY1PE4E3V4jwN7H4PX5SrEk3wEZBRrp7t66cxT/jNusbWAKlf7mnBvjklLX"
    b"7YBMtjc1N7FoH/JEIZ3oQojXcb9UKpPH1uWqKV4u7TKdCmKx+EshK0FKjd7kk7jz1AA3KCOpjMHZ6SpMEAaNTE/x2mVioqMJ"
    b"LkUlWiW+U550qDTHdm5z1LJFDzxXb2OvMJk/acZvMnfX57Gf0D4H4xJYcuSDL352//pqN4zRr0Vo0jCFDUWFAdxpAMmt7br6"
    b"cxh2x7GDeaFRgbLdanx/7iDDSR5jtmw/YsLW/9lzKHcDxIpgs2KRhDfD4nuiQjTzJSU0OneIjVEiVh5pYyrV5zaBxL7LLoTg"
    b"ZBNgKc1iib838OQDeibS/aznHW04TAaYGxEMq/OY6qXoQJrx+pjL68BnX6p1mKDierW5W8ECN43pLxpToqk9ur++1szaL0/I"
    b"GZOcrDvYsBKGav5zQW/u1O6R7fmjleSddq9QHLd3pYjwsIbRk5LteeMSm3JnHyBmqsrbHfp4bAyQf7vv/oHBGKM8EfttYbbe"
    b"p74bz4V2U1EzmDC3+oqUFBm98cly7ftaEbNrBhCj8gBVqle2+Flbl9zW+eWp4f6YJlIapNasaKGUyZA2+UiXJJZd8dLJuj8t"
    b"ox1EeAZBvOryycLRCUY4WYSizXWs6PpDTDAKqv0lKhH+vbtWOfFw3EpNS9CydQJ8yTMR8NG+5KrKmOF875PU1kGNklPYNXQd"
    b"rOeeCjK7wnMFYoOqLjM4qu2a2iCud9rAP56pfONgbglEvcGqEwD66og0RjRfP24ZB1f3yqSMoqz+p5PBfAHVcT8m47S1hojn"
    b"BPzOfWFTFxsCM46IPs5N/Xsgz9DIA9dmqbAHXDnoS0w7XIQREkKTV8CEUFK1WYKSCvlRzU79E0fFyykVVrKhJVjVZKlr8qGj"
    b"4yRJRnU7+Wff6v+cS+ONTkunUQQNyPdXJoAYlqq+ZfB73vyXBmpgSfjGotRxlQiKc7MLOtYqxh0WswK26C2V+xKIy91Vzklg"
    b"biZHpdb/4bS7+fxr63iFngt5rAZ8NQgplDM0DqHsJzlv3UPQ4SOA8t/s90DYloSsncxXmE1awm15M1sQmrkep7uCQYa6Vr7H"
    b"CWLnSWMrJeGnh1XEhw6XSQODzFoaVR5UBpxNQ3k4ekx8bBsK8AHCi89O5Mtc5nUT2vuMIamC3MHItQ6WCo+c2+2P12zSdWyX"
    b"mBmQx3HiMjoAJFYZDxneK8D2/sml+rECH47VjE+MYW2gKtMScJwFmcgHfIf6cx9Js5uBkfYRux+ROb5ofwmK6+FWD6UrF1d1"
    b"BL0sEckL6C4BWOBhfEhIYKhDmBczrI6EdBgUIfL+ozxNDIYZn54/pmjsIAOVvTc60Fhv6ND+Uq147Av4AUbCidgbNcDaovBX"
    b"SFS+WWy66S/Zh6l2P5c0G8eZQSZwBMpDNWQp+tPFPNzYTmq9RDtrOs7FOMPBhwUZipVfg9FnXpQhuaCOahcAguvkHEYECKeh"
    b"BJUvjBRIfjPuq8abzC73v5nhNlTX2jMcq+PmX/85PVz7jOzZFdLZbmunwFL5CTFnmEo6eGAlmUaoesJtQm5EY7HVWlLcKN4u"
    b"7iHpPkB0VEuzlCXMlCp2uiO1F2TQTDtZySAOcYg0PR8ugkclJI3k9M3LQHlVArc2sWjSgMeVseXyAYwkAecR7oa0/64dXzJv"
    b"EI6Lfwc7TY+AOXbvM+5XL3Uwq8CHo+Ydu6SgiN5lN+J01ORC4PE9XpqCrSmmsvJHdkyMa4KvRP/9jv0crcfHvy4WfIFC9ha2"
    b"7lNgYWkavJnbGCtjaBkixj4DHZ2suk3Ybi5/FR3VjgzZITWV3Yf8mFX1lEor4dTy+pZLh6SNc/0IDNInyw+bNTBCfXQIctab"
    b"IZvhPpGX+kqbaOw9mjDRBRAHc+gs+9ITSLF8vdnLFh6989BgP0KfXu0+mpdug+snyAzUNULTbhkdlH8xkybURaZ1ARlJ1CMB"
    b"3e7tJdFCf80Uu3WKIw4YBvULXE+f1XYrCFFMzlY3iXO9gtVnX3C7Ca1AW7mX541dHeHIR5lVk4Uj1CzXN7S29zZN4uUE7lBQ"
    b"k9uPRAFOn5SjFkiTtVUericDQUjc1yGujuBpcpw1KSA1PGCjr2k3m9Tq6v3WwcmpfXSRHrdO/bJYa65Y/C0wRVcp5bazXrq7"
    b"EwteEAqNeEAlR4kujr9O7dNzGvbOfQ3KstcBXvWNUwpxH2dYOn4zRSYXTR4xUNf2tYb/pQNgzNz++jLOJ+mMdAa2LR1wGswg"
    b"oACnsA6NmVkGl32qlSgxcveoMM63bf7lt+P3G+3BVx8TB9tOspF89GHkL3aq/sLzB1JGGXWNNsKWfM5oK8eq+TbEdfSfrKPq"
    b"aiby4LNMehoLaXbk297s4Hi/UWacuE80Z0wdmFxauOZr+ohiqbuGt8wwQJUBFMbr/fILNarHZ9nPSS/YLcjaFhNE4yN+vVRu"
    b"FZQ5s+MBP1XwLMn9723hsicCA+TxikNBsDU6GgslYpq6LCkL3LMDrLtfkuDlrdFXhhGiFtJkOZxKk9qh1va9Xg6nCfhpbdTc"
    b"anzCX30FgHiukJa6ZyWx3ZQxRjMVsQ8nITJHWHyIvEi0HVViLbhOoCH+0xNfDAwVeT8nxl4xXTLDUOBh+bVccpHNg+hMhU1w"
    b"WZFfbalgq7iRDqMw8Y5JLnKy5XIgJeCdAZBf3ekbzqApSkuzk4CxTvIoG9YGW8fgBpJCrMAvZkyD57drkKs9/d4riUDwK04b"
    b"tPclZujvVzwtC2sq2MtCe72B8pt0o98PxIDxg7/mcCii9wr0EQ8dScu8KG7n1TEFfA2sfePzSy4rSOSokm1mItKEfgWOAfYe"
    b"l8NP+jFR1L5RMuxba65RW4xF5tMjFTkwxp7BEzW1qSTNcZACo4dUoEqetM7K/Z6uuRb3jVFaDjik+J8Ytl1Pr70H783bZ8WP"
    b"I0upwBMdHPDgvHIl9PMuMZIgttC0poHQtdYDD6mvPc0RJGui0HAHfWf0zm5PV0eCyyJlDBds2ZnWPme9MFdkhvXPOqms9fzK"
    b"yyVM3H9GmjyvhLFFIrqwP/k9cQj85ch1M3QD3ar9qC4vXk3h+h3lUPu5qgvghR26EWFOzsnSOIJ0mHt+QLQcrs/A6z0Ze8Or"
    b"WX6cefxuBWKkfNqp/O3J2l47Mm17RVAC6tywKP5WPtTNMHR3Z8vIuT489rpZfWvtAyCBQ0G7jyhYkwQX48gAMSN2mAOA0sj2"
    b"4XZe5mR2aEz6zKkXyrdIXeW0Dzl+aKEElqOrPqPc07R0+g3uoi7URYcsCAtUaqCAReTYL4aVz+EVw6R8Sbofi4mwH/l8b8T1"
    b"jZFMQCHr6aF8PiVPT5BTVO1ItIOqIBWb+2mx5qeqYo4t1dm9SBX+ZjvgYZ/LeEaCbcLjj9hMc+oAR55NJyAhLNUJZLpgFuNn"
    b"Eyox4v+XHsAoJEtxu1udqKiiDMJvuco5zrDnz56sFSSQklhem+5X+gm7655Ytz3YR4qQ1UwJv2DsREMT120jhTg1KqnBRP5k"
    b"AFF0TpsfTIS5gOITjHbh/pVEgpuGdOC2kdgOH0zauSh5553IjBnJd/+C350NhIiCFpGDG1xtRomveMLsmKKXgy3O6NQvsQzX"
    b"RngHBrL9lMhqv4eo5jtfIk2b/HlYMjz9Ktgu9+T+UsmyHu8xQW9B9Tb49WBUiJx9AOHk3hXwHPqygzmy+CPDGRUBmkbl9Rnn"
    b"FSRhHJhKDLcB7/WYuuJMd3jBwscJA1fF6GAgBldN/TESbHs2JT+63UEKWij7DB8Nqv6+1iuB15Yw+KgPL4rXlfh5AMayoE2P"
    b"eFHpKx52eAIyc2ZCbnEkqS5bShv1R9n5/5WiiIdYD3eV/YlbaeBndyrbaqmykKaVSn18giSkvciFlZIcadDycY7mS3pi2pU5"
    b"CBgy7ACEaUUk/IoMMwkZ/IIvS+u++/uPAT/nwiWWCGxXv9agZXKuzuEU6yMqcHsL25ibywLvv1j2xJ/c2g537layscELz+Y5"
    b"GshFZ4/sM9p+h6sLFC/Z8hLTDmL5fk3sAEHaTRlIHhgnx3DDSshW+6MC7XYIwjexHvhJ+ZOerikNmY5vfghnCpKg17ugnF26"
    b"4egwOwpxvISPLqtSzXMmxUpf5SecK5cVmiBkaWWHMFbUhN0xQKzN0FtbNWpqm0JeK+/PguDPCy4CdGBl+/XU0fOUAdObE/kn"
    b"FT4kG+F3nuvmzAtSuVtUoR8ya92gKp2YebNgcPvD+1r6RdM01KHCicGRi/a06M7TY447f/IL6B2D1C+DPr7wO2faY1/J7Beg"
    b"tXr+TLQgqpZef71k6ZGIiqhkVBtydVPiyRQ2ht8YVJ79ha8jy4ud2FYYwj9IWFobFCOzqLlkGPM3YrRV++gjtMFDMfR447lq"
    b"cl+h0AnNv7f0mTIsNFfrtnyyfoAHz5XkdMg3VygMV6mnKNUjsNk22iYuPykgrLPIaIZHlWpLvBoCOo/BwwSOXkDoHXjo8lLg"
    b"2u+swRSzinjUyYVjxjH7jiCcS+HSdde8IDLgSfPmu1Bzz+PE/90G6HHoWXNhoR71oDF5jjxL+uikp77xq3vxH9kHQKKzf/3j"
    b"0TGWRk47HuvW8EruMJm6v5Y2Xi8eSL9SwD6g9wAPiqn3Q2lOrMVbOcZ4SImEW+ts3knTAhkABSeYAYwdy2NcmlD9OZyRiJIm"
    b"Pxl0FwRNm/FIDrSOPDQE94TKmuDFCQkF1ANq0UI+Ylht7w7JZpKHHCEUWr0WP6/9FbDt7xvw+Mur4q9pvAjt2XGXB8i89aXV"
    b"1ELeV+h/0TtL+1bTjr/eDvbzwTISjZ/rwGfDRfYpP+t5kM39wkQDpQWSMuuQvkzdnsN2fPZhhkSTnrjIwJaUxp3gCzfxdoMI"
    b"rfJXOKCb1JjnDOvbzdfU7dUw2JCLaEM1IfAU2YetrxNL+jTbEIeo8LQFldrigXno6G3Gc4tVk/dtohua6PKn+u39B8ozzZBl"
    b"nF5gsJjk7hT7ouQpw/LAiHpE6PAffuCqSuzjhp9VhEm+pPkjbIyZNlV1KK6Hkl54cLB6ACoiP1IgdjI1/z+5fMKKnjmfwW3l"
    b"AIz8KK7TbQhKWs23/0aSfnvlu3o1rqBS4hG6xDKqSHHlgE73HJYhZUdQlt3BYmmqsT1UN7lHIgRklIYOQJUVx4fTbM1s7DiX"
    b"dX9JzNyDjAnvXC2OgHs1dqjRmqf3Lu6jrwmqfM18l+1nuaBsB5sMEow+b/n2k5svvWi3+7F+79IRW+YMjeGPvrdkT5oJ7Cyu"
    b"dqX/rfPNtWqRtWUFfQWY1EaTFZ1K3NA4oBFoJEvKthWu6wtELwbYGW8rXdy1OmgeEXdTrjPs4fMltp3g1kbQ0Y+kH7S7feY4"
    b"LZBzMLJOtsM+MbyTxR+ZxYrQlLC26PkTB6O6sXdXEvb6y/JJwYzKze48dqKG2fn9PCiMHVY4uHIGMRoIDXNYjfMeukH0XP2x"
    b"/u7fDQhA8J5OF+TgY1o+XQuY4PjxZ7lZD8+lXXFpuozzpfbVzBv/yW158qHUagfMPZBZDGYXCbe0oG+8ISNx09Ag+HSF+wy0"
    b"VH6UzbzFNvSXL7e5hGQIpUoGLNxpvP7J1EIVbPWWPIKyqwnLhWH50IYerUZitg44wgALVxnQUEJ/MfVUE92owviyCeiYOHlZ"
    b"3ErYIOSdNlu/O5wKFyI78xMDy+DWiwjVxhL2btz2Pe9yzqZlXHy79fIbTnVSsOH/B6x+tT4kXCa4OJZrX6Su2dJJkBEKhSSJ"
    b"lqwNH68tHNmnl9SgJIwpvc3RAoqF0Fx9P/DVTpGIexa2Wtg3jW1msgfbeNrZCJSZD8Dl1zd7UYJhzyN8Tqqae6QjwvceYsHK"
    b"6icTHYDifYZ/SwGr4WuWi3RmxuVmVoYcHcQWhJg1xypVYeFpdtB2a4oYPoiDJJEyRd9uJBCniV6bLtlBFhGoDg/h2dgjNl6h"
    b"hmMjfsdv9GkJqZcYX2PHOgjr6gMimuDLikHURJ0V9/UTXMEWUgjDYaMHeIsi6sr7Zksg56egmp5XWnkl0byUpc7XesIn260X"
    b"OVespi7bwyabrFW2oDPDIBFCl2KFMR4z2wJkOynx+pTkT+0o9TTlaxpv5BW45RIbeIZ+gEfhPD4BAXIc3qAVhoyknO+gfctP"
    b"SgTXBXO69RLUr6/wCAE9npCvHikR/TL/cN9A0JOV1GM3fgaLVky7aEFDW6rKsrnKhSuVa7VASnAvH3A8fGIZqNQaqXClsLDL"
    b"aC+LLrtaB73Yw0Hs9didON0dIRuW7FduGeqUcgKLypZ3A9UzL/SIUMEHejZWfYUOSJQHwcJKnxPbHVmo+wzEA3cTXdPvcC8s"
    b"izR/mc0gIe7rwq55Y0fb2hMaAr9mH7HWvhZTILb0ulJPGHm9HFtx/pExxDC2BxYfop6jGX4FJdYvc6jH5XLcq440meXYKAl7"
    b"okl6okBIGd75YYOKLLf4mO43QGPyhDxkv6xQ0U1gigi7PKubUSSgxXHhBEc7AjSXm25WAHDgLdoQZ2HmfpiqHgLlf6zQ3DkE"
    b"gtugDmkhcdlgFs5fGJ/dR5wPNVKZTCYyuUCCr1P35sgh1/5XdTb13HmlPMVvRq6s/psbBuAFG6f0+At7l2QT6DD2fhpOit6n"
    b"UQVIrJ9UR3E4SIqjEKD7/1LMdhAClY1x7T5Nl76jWEbNC9x8Y/3DIQXiRKEB7lmFESWzR49oHULiskbyKKMkqrQawDtsCjOU"
    b"EKbqW0QL4szP2KjCy6pMdET4gwNESJqEJwghrVPeDPNsOxgVCgktyPKf0SW311OPHG4+ztgFhcPf2stIWYJFuv+0QcJF9u1E"
    b"cohg4ZimqPzsi4XEJYd1ykoz+ZLs9SXNIZrRYm/jgY9PIhatwAqqpMIo0wd7lYZY4DqrlKoI2cT5Z4/b3sLdoQN9kedzCtcE"
    b"laONnW8vgNo/9XZ1HsMQkfFrz7b02m9sRORvImly5U1IuKCCTeaj7ehLzbP0aaoUq+yoeLY96fFhVwReonEqHj/w20vbXq6h"
    b"TUftjn5cv0Of2t9lcB8xL7lt5KGEL97lY1bquaBglCwLybzJ6e5R4oeiCN4/0NTjDsnUjpQIxruc9eXEk7T6yHm+gmcOwJ18"
    b"eKXRU6B+ujVI2JGuRJTR6qiR3LLx3xHzjX2DQBdNlxtmJKSho5xTIJZrD2NVFc+7VGhLxzYodj4XnWJRVr456MknUx5yX/QG"
    b"2ek7HvvXNp+wrBo9DxUbtVtGja05x/IpHABMqdtPXgY0PVmUJsf0ix+w0bDkxXF2RtUAVnkLwQpsQ+rkfVDfKUUMvLsia3h7"
    b"3kYSkyt5KqZlYRiLpix7r07o8t+4oQ6Pl1K8ojrbR+PXry3HdN41Uv+lc5B/wO7xkfwxHSLh+VImqhjpU/6Zhc03+V/0fDac"
    b"e3ErvljOHz/hqK7D1yI3jKtvyUteS/ytYuVUWxyWS3tJhn4D6EA27IZOLrEVDc2qNPxUWFG+bvIEGMinlVa/3AKDzJ+oPnen"
    b"mmsA4ybdDjn9s/m8TlmFNJFO7O4m7LyNI2xdZU+i384NGIawiJ9ajrHT6bk8HTuY7T1AcP2LQZKixa/K70CqDKRhTbcD7joh"
    b"JLevjKOC161td0rT2DBXVHJ6QnvwBe9Kio/M1U8TWNjQWm61cqB8hk9D282qccNFrzU44o9m2pFTfqGS7tdzgKJrOj+WLqOJ"
    b"qnoPL2FE94slQ0jdaKj2TS3QamPawN/rhz2FOUNs94vnVrFnxLE9jQEh1aCmFcuXeidKQdmyP8KAs+q+hlCXod9JFmWGegZ3"
    b"xVyhCcPxoBU2Ey7rJDsnb61WBBo5b34PiQxsvKBBvUGGNeCAmzXDHU+7w4neC76r1zHWV9/uL7tk/rMMvc2tLpQuyPckSb1K"
    b"ATprXh2OA5SUsej3Xv22nOCFNiReC95rU6iJV/uQmJPTcUCuDcgHRwU2s/6XIAme6hNRFmW+D/P/MKWclCiBKBHWBPmayHkL"
    b"zwCGDP+P6xYdsPXnfXNgsHuRu0TqqrBJbfI0ZxThzS/UMbFQIgXQxWn8YaWpyW4GvpN/HzLHnQjSvJZEMKardCQpVHMfS4p8"
    b"jUfKsB6YpYf8jTvE8C8+iYcoB3e8M7Pad/ntlKKVAxcS4hYyXVCnSk4QL6byjxsl/aXdQZcOqnwEZ+TFTPTiD022GED3a7Bl"
    b"x9p+ROgxgGMA6koForRRQniqiI9rKAHny4sNJTl5TreFDbKcYEMBagqL9gF+SsDmvDvMu54rzcBHClKoNVxE76j0PGSpZcao"
    b"BmgHAx3RYYoDdNlc0o4nCi1DjMsC8NyktESVK0NeLmn2eMJ+advKvCAJ9Hrv3tt2UAtn1j71qA9d4tX7zg/cUyKEkydAjtnd"
    b"QPkfgvPEA4Uql6dvZ+tflLOrnVNSj0JG9+slLR/A1ECZ9wz+uBi2O6+XMbq4aU+NUL3z4JMB2DklMYj1VknvcNLbgd4r9zVn"
    b"LfCAIk+at0BWLbfD6dP/6cpveOALcd+eO5CubWT+NR+mwSOZT2BAMBr/qiMs8yIBFMmW1gWHaS3yMNIH0EwOGzeQlTcck05m"
    b"nhLxrltXycvz9V4KTDwz6VUqvIjvOq+qtOmlNmpQlUXDmC/TuLzbeqHO8aeBf4scmWDpCzGhlFgLqQ+2r9JPonC4xN32/GvF"
    b"b8OshLVq84nhz10GQndn52pHI1RTsxVrp5SM6HAGSEEzVh4y6Ne5uKeUUFfmpuUmzjtygF6MVlT+FNscdM6blzaJO2WQTamX"
    b"9BIYt+aDu1Yn/rOBIN1BWMwdPRiKbKltd2iBnBYjrtN/owQpB2e7I5N2XDR6kGWVgJKH4oFAuqshf3lxZf8WIFy278X4Ktrv"
    b"UXeHsWtVOWYWQE7Q2/0pFJ8o42YS+Aw4Kxt/Nt7uCD8IkIBdu1VSvkM/ECWLi+EQh4mnriawRwvNEbru6OOAGM4xEjLMt0lI"
    b"dq1coAcuYhKMT+zOJn7uG6Qw/s02d9SUdH5v27QIHYCO1CZVjEmfEBDlLC/V1cdJPxe6PuD2EfBINWBUqb9CZ7Bpd4sBob1L"
    b"Lm0m6aPkQLFgI5+zGglR+IMqXP+Z6KTuQeGuC2qy0toS4jUnEKd38dTPbtpwGEc5aavZ79kKoLeLgN0xpOZtLZBqCvB1HWVU"
    b"xfjRKJIrdBOT3IBMto6LifcMqLBFIk1UFBRAjn2DKyY9V8C0DoPiIdVDsNP8yayF4ba6HiL/63wqoFZARr1d4mvs0R0qqqS9"
    b"hQ40n8CIKLzDqqLuKQDUNHYJmLwtLCnWOS/b7Znvd8PBcr92tdjp1rNL3iD43HyrSMjrxDeaYUF64ivwS+Bm6YJcftHy8ZAS"
    b"BnAGeLvinHupfV0SM95lq8gvY0LejZknhsXWrsYx4ueGVIVRgzCcZpOESh2feCFkNk2m1gimKXbtreXFO5uKuJY2RWKGzUXw"
    b"p49sIQGrXi2NPwpqMGzo5YSiH8hzCUmw+jpnckEMCr8Mhf0WRj7VrdYTmHDRfkCOL/EpsC2AV0pxEpJseO3Qvj0iirGwdsyg"
    b"ZBNPPUNjNWHwMaiBObRdRmZkho8m/b5FcN4m+W9kbzjt5Hn2dl2marhddt13Ji5kasYK/BdwykTe7eTHYAgHU7E2Z0Zgwrff"
    b"7pDoHqPKQhNWmrgj6EtNdjm7gmOnhj/Tqeh1e5CUhawt6naRmFkk9Hft2DniwZNh3AI8oovkDAitXgHPxBJ3glev7pRTvU/I"
    b"nwW+Dbb2re44v/9DPMjO+9494/fzhBV0zLFcaqxT+O4ro0ptWJ0dPWjor61SBkKXB/hNYoHjcDY9UqyG9qP0pOzp6MQyd7Qo"
    b"fSnzcl2JP78xnJ6sI2N0xWckj104uIQ5s6RoGz56XelUrVQLsp83gK/PFWDFDWZaiEMBHxnF663We14Nr6VPQ+L6e2eaz9Yg"
    b"e1GPFIwWXMpsVsvRcMwUtNqbwDNZsEHvfM8ht3aZKjt0y/Pd0qXEwOAkvXh3iQdnpNkkiJavvnSita5b3qjoQY4Hd5eIQovr"
    b"PhJO6x0ZkkbUzYZhrjmIKb4A8IL5OTWtuUQ6Y4X9Ta9idP9FV7wHzYtMZlBeOs4MqVMYOVPGdbAfvXIk34+n63STo1f90EEJ"
    b"jAl7uuxzZ6VnHvDr5+XrLmNNz0TgV9KEnLljlroQgCHGVUXqVvOyeJHERCtM7fwrj2i/HIdKmZmzSiOmZKjWfZFefq8mRHQF"
    b"ay5UsTjn4aRSeYXkRS0ao2J+Ruzudoemd2m0+3+qJiO7Wam6gDX/rXuDy8M5Hcd0XseMZZ0/qTn00z5eOFQqZjezdlCjeZKj"
    b"9GWkNYf/YmLK0dN8f2lf+uLb63R6GXk1csgO3X+r/bygwU7FT8fo2ES3Rlg7r5hsgq44keQcBYmbqoeZhN6n2sMC8qWR2sEf"
    b"vi0RkkJvBr8oeY0Re41uY9rXom2c/aaMDxis1aU5rQ6dyvv5vImAGc1NnwofAhX/nBJR8Ml8NzrIKx/6SwNBN1+Dlxri88XI"
    b"srJhZZ0TOVaaEGhFY9fqQmO1a7FtTi6rRnN9aPhL2G52FdTmgJfxbzyHHIpcvv8oa6opzgiLUzrGtTJ4emwpK7gF3gsYcPji"
    b"mexzFJwxBvyXmOHsUWyMzixx0t6BXRtu5nkO9w/Mpgc2SGXw66xhZQTmWUFtUrr639c+pWMxp/IRySmzE/AhlLslRlI4Tig1"
    b"iW5HVXpRtDBwUwiP+7DM6rrL8r6bg73yXrY9A7Gdv6qg+YQQ7/VPadNl4cEdnCflUfwcgf1Tlr+LNezAFNm6hQKndmcHT7Qw"
    b"r0huNdkhoy6QgwbX+ytbBaWttdHShDYLkn+eIJpFoVQ8ja5bK3wJUgLxB6YSmEGCh1SqjcPs85hGQL6/fkCeOop6OJ4Jp6fr"
    b"8WwPV61D95ljwSOB9HTwTcw66XfGMZDEdl3c3AoH83vW5A7m885NZ2FDZykCacGb33JrZ6XFYc6AJeZzViyIxtKPBeUb81lo"
    b"1UKklX41wSwnOZpCo/J9X2A0qR64WVJDxht4fQ87wglWw9RVveMG1/WoGtXqEAUdRwAGVcfSLmC5GfjeGwEk0Wo2hD098Ac0"
    b"D3joAHeGFRazekXixxyLM2+wd4mI9fSA60c1aMRjJW+1apg0cC3DfCTIoHdaO0iTaFt/j4lLDajdIKpNjn1qNYYGrrEZ9syT"
    b"9Cq42+X2fqiN9zKYJ86XfTmTt11Qo6S7H2/btS8jhtQkA27snMNTrEhCmLdd2qrjjU0c98zH9TWPzZ9SP3+c//UqUljXxM2J"
    b"7lv6klLYibGi/8mAle2O4aUz9a33KC9XEsEZjYdmwtFE1jWk8kge1oZQlYvqF9+/iYJUuZA5Ir88OOKuwW5EBhPhGPfCiQN4"
    b"aVPbP/1ONlXLLv/o6pWqVFMms0f5GQAO6O2VsyNgOSEp+ARjoT31DfY7YkxjE9Hkvg1F1jnn9j1ir2p6b1jSCKk4MXsq8Vrn"
    b"t+WvUQWfyO/fRwaAibQiO9OhLFQaCrZxRA6ODw/YScbVh8cJkyStlbdQUmmPU7gnsB1UxZf74YMPuz9znuZs20CcO20hWXsg"
    b"LCcVzA7UQJZcBJSL9qwkaOjs41ivOsKMSCoSjbqwi7+3a0XrFPlHD0xi6Lrsx59qnu2mc15gzj2I/7w4K6wzZ1sL7WFwJJqq"
    b"7TwQdhCnHMYEDnnzIvzWeGaPyQZ/p5SIQwNSN/t21X0uK5JF65iVv0Cr48VbmDfsBGx6XDL1VMn3b1FxwcwzaCp6BAXt2Rgc"
    b"uu0bpU92rxIkJkRKtlxlPQHiE6kcIYleffy3co9ddJPjW9Fl4259yfbTA/a6oIHILd7L/CsYJs5dRxXvQn0WZxhBraDYZFPZ"
    b"LbF6x8FVbr88P9b9KqUDZ91YCEjA/o/xzuXC81YZKPsbc++Yp0m/w4wagAxph8VEbdIdszku5hsXAP/S7IxNDFgHGzH5h8D7"
    b"P9+9emx0Xuh3wYz6iwaEXJTE0sS8y0vSNGk0sYtzsIEbjfeIRpShvo89eoUJwcQT7CNYPes2bCkqr7Di7wM41MGAR+p8aBLz"
    b"NyAMV0dSEbEh6ev+OQUUVVNCF2e/pUo1mJeNnRhy80eUKK9S8p9Ee859lhA/kmcxmkjQBsg03Dx175qOAn7eO5Yxy6A76rdd"
    b"6PU7H8ojG2TdEaESYdPJQymHoDMJ3sGo5V3xmWC4UyE42n8R9TxNEyGiMk+WIsBYSgjAnjiBHIOUfktFt5ALud+9pPAt+jqg"
    b"UCDMV5M6ZslEvrF1RZ13kAXwhQcdtr/ZzGz1RF+HeUO5P3hTaS+eAYUOsrul2MkDIxa/XNZ9YfMOHhhWlW1DAQ0vP1GJTR/v"
    b"KCjyl/T1vHwFI9l7ghII023v88zjVlOqTTTLsRsfoZLRWBNFIKq4YQE29JCabgH1JDX2LcP0xF0/x51EKs4miw2UlgiY3Nev"
    b"MSdjN+UdAuNnnfzGfMdBcu4G6rnut0MsD/5Bi01o1hHV8O07tOErh+ZU53soilFjqzRoWmlPkf8/mWWT2JW3oYB+lBSgYNv1"
    b"v92MXbeOjJ3t1oIxc8O2DM5r91IQJGryq8/68AO/RiGsqNx7DMJq2KTa2cpCv1rCgQoqPJ23yTTcShedHqvvHYfdgSiwuNVB"
    b"T2Px8IfUGbE0izww1zQ7cSGPOIQWymrnYm84A4FTJFB0B8n5NXBy+LXXwjR5jJpVtWOi1sDxgxxqbUv/yHeM55VhOzl2/RFo"
    b"1fa/ZLT8OYpI0VCbddFeSQQCJrBR7EeR1faNujRFMpqkS3HVuBjRoJahXuBmutVaQ1hsDblSI+rLsJb8u7ebCt5K5Abs3Oc3"
    b"Cma3upVH3tk0U71ekE3n/PhuKoiFUvhmLeSQ6279Za/GWcUk0sTjmFh2UikJz1Npg4+LxMHw0eArmpQYQgixTlS2hibezIR9"
    b"XtjR4Nmx5Ntay3ro0XGz4O0rmnj3e//hJMbNlxguM7V/wWQXFtRKP3MbJypKPzZK0EtKBR/pK0veCFriVDSx9pneyO5dGanY"
    b"9bt1IYChuGyoE+JUxc3Zyb+KByOXeArDDrF+TPJtagsizo5W18H8OxUhs9OrURL/g8YQrn++1Rb+eV3pJovtU16YqaW/RYbJ"
    b"B0a3Q3ed61Tn5Y3S+VweUMEw/XjGKVd9w/hZLWOAuyWizOPi3hPVhkt8AsvhbZzkm4o4Mf8/AdmxC/VMPHmaC/E+8GIWXy+p"
    b"1MnImZHZUGUQQvyJcpomXCIr5LuyLpP2y90trAqGpQt2ZH+9a/kMm+ATaaxYPW5XYSRpd+NYQlSVBsy0mvkBFvFnkjKv61wT"
    b"Oz6zV0gXSM9NSGj49AhISJzdWsRjP16JAliO0FtWb8wmxVIW4q+xpAauVynGNMHbUe6TiRHk4646hLHnlRjm3v+l8SO/G36a"
    b"Q7sQ0qng8KEI2878q1sPYu47Q7YH5GYLUP225LpY/TC4Ey8VRofAc4OgQpkrVjGoC4RxVQEhQGi5Mbam5btkqK4fW8hMVe+x"
    b"Vaoy5JfN02TjBR4rXTanTXh/rZL6jwFyk0V4psQFEIRdAob/y2eO4Vi3IxN8tHyv9vuZAMAECDLdTzh8mUbaclN1C2lfzO/2"
    b"HVU0RW9Yft91hWDJVjzEU1VnfiDNSWfAtV0sW1V656pez89DNQ1BJxpwpLkg/l88PvFqQhEMbnu0MbuabSxcs5T4aGI3of5k"
    b"Iz+RjHi3DeePwL+63Dy8sEQlsTHCnAvMmd8KtlsrXYsuwKVcpKY7g1ad3EKq3DFPl5ttyoOecaTaGRRvauqAkGFgvrptIfuW"
    b"vZ9DHcri6ofoC/0YP1L2zqdvs1+K+BXZe03JjTQ8VWtypeDA7GdUU6g4dabEORecNyj4+JNle40pZJbjU2GplRN4CSwZqlo1"
    b"SZi6R+m1Jop/9aUWt/EAA7Doo9jGHme1Jm5R7lSnzIVqi1KyCsquNTbJFg2qDmfRxoen5o2Lq4igPVx5rpDfUOROUuCToWQ2"
    b"rldueHIjQH22VqHR0lIFMruzWmEMSCTdevisqqTwqCiwDCHHLV+Rz+Lbll2ddcVD2bbSCPPYDednB84/2XGNfXJDYkG6Y0Ng"
    b"ddTNhOrP9BKqAUkVo+OQBwaKUaHXYHVgBzZOWSbX8HW60UkCmp97UYHn1ftKC3o2zI3SyCYP4GRLJhwLJ47s22Em4aBfpszH"
    b"KfodUhMJXWBY9OsXnTuqR6KkFpcwqMAeWt+CjTnPt8QOhBdIZ+6+SlMNzyJThRN0eCfSq045aYm5ZQwCTY4tpA1J0IOfC3cz"
    b"78JLaplqDUI+t/rBLMqQ8o+S4yLcLf+N4t1oLuBUw2x5r3Y0JkVm1Gjxgf3uxT4sn0G08HIKwVBcCwdMlynt5uLt7ZPxWAQo"
    b"gs8Ep6WNZNZJvPh07zkjploGqolW+w1FY8qZ/Nxjvx+KAIL4STn6gfPuEIeu1RZDtf4sVVDO8vZJnn0YB+GydjwGF2OlafCm"
    b"9bSPwzH7vI5SIPfJCUofWyDieqSqb4Acs2MdMcTQapK4uBlWbd9MzSu2F+tjDWFHEuh3Jb/vdJeKDbcAkk3o0WFDasDH2MV3"
    b"p08tQnsUQgZw4KDkAwK8ueU9o+J5AW6bL5zIaEyOPIsip1t4gVbPnruzak4aMpHxiETtcqZOibvhoN+fiI5PyV4Uhd3FPBJz"
    b"mqd2wiROKf0HKGA5LFA80CNutfqIxRhFkUyvrItFD3R6o+IdfnyMu5Thk00mKhT3PCyjhQaVRH0bJh58XfdgwlAe3bLQEwVQ"
    b"c7hp1yahZ/MBTfhdNrF1HBP+tPv4xvFfEJPl1xOGVU5wkRmvEsN150TVBTGkQ82+26HcsDHKxhEYXJfQ4ka6gw4XNwudyy1F"
    b"YbV8QQoGr2FgwZ+2zjdJtFjZ+X7Wq3HhWiHgs9ISmPMUUh24a687HjX3BjRMxSAKGGu8AZTqmGaeIJYhAvEiUiBcx6zu8Fk9"
    b"jl2ovrQxSwzXfO/WreGyn+8IuiUK3hcu1UH9Gjj/OMIGKQ2DtHGIS/bzduzdeODr3XsTLyQ4Nl6FjJEaOLrINeLJk/k6wYen"
    b"Cd7s33TRE2XMR0PuOD4H+QIuseGvTaBOmrCfDWvryoFExEwk1HwCbbaS/erBN1cW8MYPoAH9WAcJpY/OjBauPlQGLQa257zo"
    b"pCdpbKmQQ9yM0ZJTVHRGc6XT1Cz0l75rWzhoiH/nEKFNwFqACJAxYh0cAphNLqbJVErtjse3phz1+kx9+rMjBcMSQw+iHzj6"
    b"TmqwYpgFT/KN/r0thp1HcYMy5K/YN7uw2JimDOOSES/CtgSBjWLjvqMtytkZ9O74mnHU3/c1pbQ2hhnftDeIHywo0l9ViNZd"
    b"KZctgmn4w5pcWnmMPYRPxsUaNouGw3cWFrXWsmJugSjzjxt+mSR7FwpzPFeDk0pwMy4MwXlCh+yrbY2kCKYBjWtQphaOBN0r"
    b"Dl/+crP4IYC5QF1ynwJfKkFFUeyU+3p7HpoivFe2/JPqDJwN2Wv/y18UTWpCp4B/CNBooVKPppVArt8XimyD1fL8YXdfQbKQ"
    b"3Gx/zbQTc4n+6wxF/h8ixpTiWbej0LyU2pzn/AgPodmHHIfwoMfsbS1hU+qBGEIiAj7Pwrqyc//VHZ/u7IJiYIX5b+DOwtRK"
    b"kqOwsnC6bw2+JvaryaZCZ4imPwFR4dxMkoJQ5RnkuTe3b2M1X0ipHfaUTpS3F0KLkPA5Wc3E57tkiYX2jeALHydYjCVHJ2y5"
    b"tkbGypNuv99JH90HL/J+oHZX38S9GyZSlo3zVKHhvOgvSTN3ThMk+jdR6EISJ1Xllc1di3QUawD0Hp4NgPETBNALgOdirBv4"
    b"Hc3geo4EvAisRbnC2g59FmxgBdaIVfsEB64/Z0YHqW0ya6zkkuNG5y/FhkZajNNsxfNvLtAT6ws7lLv4fbKh42Lx8a+CLG69"
    b"/NaDluIyTlPX3rzVvcTAqftx2v9SvfBewWv8HBcoh2tV1TXi1nT1zry6Rbn5T3vDPTiCexgvQEKNQX2s2b+rMeUpaKeGzsAu"
    b"C43/6GNtudlZlejCHWzhsRT1qCm4BZJ1YKMQmMX6SRH+r5nU3IR8KrxPWHDUqY6/x/elaD0zi6TBPcJ3A3Ga+J5aCiLcWniY"
    b"1z4uG0t3HOn3Sl+vNlkMpD4w1pgpyyQGK1mK7bkqz36gPte8PL7tqeLUF8flcs7T5apR0GORJFND7ttsF7IZ8yGGhKH2BzeD"
    b"xWJiZKUrKgxNzRw9PloHygL8t7gpaER3TNcNsDPhA9oKq6CqbDmaSiqvQwV5DLCVSjIBQjEwRFKjYXRssncA0NLWL2LualRz"
    b"KE3bt+Xk3lKasblZ+3+7MYFfpPpJwmYCIl6B/hgGcErwmOD6ezt9ffa8AXLbFx+CZBzCtVsFg0dQfWh/CSx/6MJj24VDDyon"
    b"GzqhHwh6Z+cHEzVlFbXhc+q6isXotWfNQDCXiGTs8bjKHMdoGrftpLODD7z5kvuBh/+LXRZuQoFQ5wbdbHHSa7eH53kC11tQ"
    b"9KF+0kqLFkWS9rY1vfo17ODcrBWkUczaeqPYfSVH4jMfuCv2WsM1WTU6RdRDfmqZeE9KmtdEZDfenUqM81K8GySy9bvX5aQ7"
    b"nQZtfgTv2/F7lWUpEfZelVqFcaLZgfZODFH1zWo6vr+Fc5tvx/T3rSr5lYAGM3v8rxdkTVOmHhl78OlGm0iL+OHsySLUGMHl"
    b"644xbSQR0OqX+9JMQKaMRX7O7EvIfuASAnRFk5UN1Sg0800sNE1iHzzj++DGjFgvra6zuZUP/bkmG3O9IvbjHxw9NtmFu08m"
    b"5aLqBJ4ieBh1HJpjxsdjLWEZgt4rIWvcpQS6RrotSEUrndsExC26j6ORZwUiQSE2/8X70C/sPPNAYN3gJOFedEVic4C/iCyR"
    b"9Vb49mXY1SqDDtMMdHAkIbgcuIWSK42EnqxE0uH/QAUEUjJevw8zqC9g0eFloe6VsztwoxCtsOBgth+sPJI0IB4r85BS1B+C"
    b"+qbjJQX2xEkcBqUeywVNa6znxq0JFUbdk9/kWQm/J24wm+sS93ttDENppYomgX9bfRfjDxFqHxQ52r3Dpt8E2CPT/EyjOe4R"
    b"A9VqNnWk6CSvWwsL1Nxc2KJobnPVeIQRP8N/qJfjZV2H+ncmLVcqFJ/HAFNhXu8Oe7QbRCkD9rBHkHWF/ubpgsV7TMDPmCmG"
    b"90CfoKeivyGW6x3rP1KfPjNMuPnqgEB9sCwAoNuBKes8TZRkFizZItZimdX7yYZDHZrVVSxvB92B8akiTtnyueLr/liG7dNb"
    b"I+9vWn6NfZ7fc2AgaU9EQjN6SlL8ghmgPKbzvFUesPp44EfgmcVKygFt2e6UjJztPG/RoXsISspYJoEqaVh1GRYR/ZlLApOk"
    b"q9tIu557bzEeRX+AH9JnAhRehGzXz/R1P9KPfQ+QZ/ADkETI7d11GV771ee/COK5Q1dV+DAIroMrTz2ASdGyb0NiiWp0pUXp"
    b"HXqdkDLA96UBMMFKmCJa3KLwwaalwPNAhlCvJeBmTRJxgeFwgy7APBchz+Xm7HaBmQDKR8VaTvPRKea4dv1GyjUloL27Gs0K"
    b"oU0ECqc7E9mlPJwtqm8G+wJIZ0c1SRzzbV1hwfmIdbSlk4/LvTFTRwXfN0EGs7rzzCaSAQuKtr0bwgBTKkDFfcrmd03minep"
    b"spcrdEp6tXH6dgUTyDt5YasFgfIlJtcN7AuZve7YqkzW8XvJYNCCzAHq+c8cJ3r90EVuUa53O6Q+hTM6ZewkmnSFWmAQUd9E"
    b"uzp+buW3jclssGQSnDcm6gwvrElSb1yTg/Gl2tJJifldXC+Pty+MWjngWaaPxV8+neur3I1+JHRe5wsQXV+kah4cIKWaZlAf"
    b"4mMdqURHpts1Zr0agfJJglhDPF168NZUbd/bsMYiQk5IE+mQpylZhYfD6T6FkhppNFbtgalPryiMSmQNcNqXcYxU1KcI7wDn"
    b"HoOlm6KdBJjwq8CRvdF6BpPcHDGyncA7o/vW7onI3RJbuv4EZ/gstIb/viGdcc/GCLH97kwkmVfRAESGIqwvM3MqnQGvjm5b"
    b"g4COdbnXgO6g2OaJQqGgCMx3bvf76dP4iM8usXU60IquKVymdqyWkor8Ix7T91UPDAUPmEtCeAWWVAL/+AhLCFt1y1ABcU/g"
    b"PJVRHqdPqkPV34CXOnxWfGEGGqMvPzpPmj8pY33Vrc1ZdWJUEzTkPWabGC5/yr5zKA6w8S8yCBeTH/5rp/WM8EGMoeT5l40P"
    b"yJUqQdoTOr54QUfYup8/Lj59mgJR37Mqt1ogzH7l3wr5eHKMmm8f/BQKv0PHdTTWShcMxQz4mFpevqMPLUC0SLVQgjA/w3pH"
    b"ecoMA0oTJXyxAUwukFP/MwObSKlM+AZvP8yEPQcX/DNbSRSdn5xWFEEuAnCTR5jMUinlIzceDpp14Fy9NQtBPRt04AQYPfsj"
    b"3Tbj4WPgL3Be2HyOyRLPlEoJxAYquwwBDzwZnxYiS/Wde28VNcXtcAIi37RZNR+KeI65+10Bl0z6bGmqyPw6eewiPQhFgLIJ"
    b"BePHNx1oCT0kQR8GBCZWV1SsXyXmIL7EXdBFWu5QT43vVPiawVEbWh9/TktC8X6k2KQT62WJglKi4AFx6slsnz5nUw9M2rhV"
    b"/TWf9dgTChHGQAK56glLvgOj2jCGlpug1T8INvGs+/XT7vpWU2nh1nberjn8ZdH/If5VM5nRRPhn/p2wwFHtJMXCq7W1kpWr"
    b"fO5hRu8Xz9RGu9z2LQbnA2dVzESu6khemgS2jd6Bppf58N18OMarCPuqJ+lLxKbrIjjnNhXtp65PuTfTOLeAzuE/Wov5y+zA"
    b"G7OZ4zzJPfM8KNOQ0/udgveGpX2T9k3dytvDqAvzZjuF0J9CQ7oUs1wa1aDo9JkLGM3ql2n/Z7H6W64u4Gs/Z7BHBSwtnzXY"
    b"BIdL6YBjD4TeepeiMWVegZpce9WYasKJgWXjsKU5Xz8WI03liCogcy1YFp7uAYzCCaJXWqLxuA75bpQp5dUp8SBO62fKbOCi"
    b"jfzOJY7AaR1IhfKPvUkgAhrKO+tPGMId7fdsDsC1k6SDA1ETLQeo+zyp9E2y29GtA6shX70sdDmiZ8Xxu8NGXhXOzg2mU5Yq"
    b"QRuiNiJlgtLdy7eeKI+dE/6Cp8ec83QcPuuQL96QwoDhdfftI7z35fN8hmn+7G/MgEJbo3OmUPoafwut0mUla3AVfYkVeHMb"
    b"VztUqqIhLxN4Wmc5get8qZaxOkDu/SEbo8fglOmnBJRqDnddNPyl0X0sssy7VfsPXNf4m6ZzxVyJ4o3QraJGGh0A3DicrR7r"
    b"/hgCBBoR7RUvZtf19tvWkq6aums312E4GQ5nA5QkFJw0gCPL9hpWi7TH+AK5pHRWPugWfglhiWVQwBZimc4jANI9KVZ3XHPo"
    b"0jVdvYi3qPrYiWlRI4XErALtOnPa9/XFBlClFACvwXw4jwobUjzkwljaPY3eyxCgU8rb6/ppdVpTnzKNTM4IsQMEHhNpuDPD"
    b"Xz4VWgZOwMBaHIEq1GGaR9XXAcpUfQRwr1Ilm2rDN4lOgyr856QP+EgPRPr67OPn1MZXFXLRbBruNqE4tUttua3fhvLfKSYy"
    b"4LW/zNWpeBHUY5nyEYSaaXZcExy4ai58QpSi4eHhO5il6Fy+EF/XqmTnDFPR7oCTBZw5HPyPpddrDYi0WOf8Ys7RPT4rGxa0"
    b"tDCeJ4TlypxSuWK5TRaR91OV/YwUM3uw/7Gxg5dxVeGedKjZ+aNd2w1eOZHkgVyerojm/4XhKCn55hp+oa7dvBXmWIh/HFYr"
    b"Npk6V+ayYTN/bCbEEw2pvy0fR+I6bQW5F1C2qsY9VNgjAMm6w+tRA4ccbhOS6mnuC3kcguvvdMya8KsMufDkY/kgVEui95f6"
    b"pXuuvxeeABtSgG+A7dUxcWJk/ndoNjB05OmevCFvgTBfetzwOSTYVGX2zfJvZsAfGWMoGEW0jwYsWYgnt1CBfhhHRsaoKKfs"
    b"hXwc2DdZrsV7brAJJa4n+ny4wQbOPnO19i+HeIMiMHHV19amMNbKnTZRfAL1Yco5XugDk9fy1qYg235oO2RSrLDWGDGC087w"
    b"35Eoc2yB1PDhAombzetXqh/s01e3jww/qoPZ8swIsekcwahrr9+yszjgw+yV5kh23ti56L0pPAPYVFoj/gXs0P+eyia0vv4F"
    b"ZlhtRVBQCoNgXiCFpjAWDAQdD3/pIa4Hr3JiXRN9d44wDzkzGvMPPI/DEn2lSORnRHnw8aZzw3SIAFNooLrUcTho0ukEI5j9"
    b"DwjFDYyOW2CehTzJXH68cB5XULkgpWwa9gG0IkV0AffnWAg73sbvnnnN0Y6Br2FgnIeKK01SAWLWNwcgFDseRVQVqxfTpvBK"
    b"y3LtKSOaQRyPzFNZtLBh4BFG5wFYh5/EA0CUpqwhBDMpvHqj4sWJeRp+Qwrl58MQMHP+X+Q4M323U9476zPt8exRjW7vLxIU"
    b"W6+7R8ebqywqcr63Rbh5hJ+cv5Dhzc0rs211t+nZhZaZR9RNy5PZ9NiC+R/oPN9SxRsxcJVcgVDuG1HJips1zz4EkvHz6JtS"
    b"HlDX0G3Oxj+PjXP2l1g5hFZrjQODWf986JJTdvR69J1yBb3zZllGc0KbswHKqgP/xLaTW/PAuTSxnJyHUQnv5MlQxzVohmBF"
    b"M3PZTF82U5ENimBvSmqEYffvTQ1oSro2MDt/1POfsChJtbjY2/dXNYcAz4F9I0zQ/9Zqt/LunhRqXJjElpClHfpgFKiTt+45"
    b"Yxp+4jWrA59d0D+U5rYt5P23/aqB9OvgKYdN/Na4LjVasOr3wUqQzSdymrrxuO9ZzQRShTNlxc4kO17BvBWwyisJf8/Me67w"
    b"yqkdA4YiGlsYad8pSXsUfzkogsZ0MOpd/EgVdh/P7iUYYgoPRYCxZ6EgOLod5yVBerciEirar0dAT2mTgDdSPDEc0hffQKMg"
    b"vBD95PYfuwPwL4tSqkb61qqdOTHWNAngfeYT2dikQpdpzFW12rY9iuVpQBcW/1kFJRIoc6WXMzNQTXrxCNHy5WVzSk+KnG/S"
    b"puEr2mJGzwRG7iVPb57Mb3SlWE6LidvhnenEZCjRrR6HJy68R6C90Z2qAJCcWmAdaSf87L1Cc2Ps4f5euAHVASRO0VPa1jYV"
    b"0YmhdV1X4giFHQ39dkIbeivEaAtisZVmsF4LqFvecpkZsN4f/G5hoHH557+t9i5tF8wjWxqMNlqmL69BusR7xNLN2hun+Oml"
    b"kV6jQjFmi7tF7vWjW5qOKXcXJndeiS0HV/obLQDFGEkI3fsoA3wCGj931Q0GHOPuSHGyDjtddSz8u1UU4YqF9nOqZw2+qVNo"
    b"ted1DvXOnjP1SLDwMVu1w6PDCmjJI1Zhno7ZpWxHIB35cslKwd6VWmqiAV7joHoQMlSBMwl4sMTFnfWmUK7a2n8x/3CZxz53"
    b"8V5yMRk8JMkeYmzOnWKpaFvnXKPXFYb4SjX3uykdFAFGUUseO5I9o91Xlum+Nl9DTic46AIZy/eDSXyY8HbdqJyV9rRP7Eqe"
    b"a5sEjJ8S0zI5ViPOz+i0msMxEI0ozRbRXHUueV0WnHaVmsfKSjbMPtUcxR+6JbFkKHZv61PkS+xnGjoR9jxnuTBuyIcN/UD6"
    b"nMJfsTi7GoRu6DD1CMS1Fk7fM3Axi7kGOSLuNzH2UMXl3FiKdOrQQkaSb3zfDKcJ8TYdsYUkaSzIonSvZZ+RbFNqQ0JCroI0"
    b"B8DlwmmG2a/jBUN3QdIW2PsLg+ur49w2lRYonqzfhEmpzX6sJjdq1sNnTWw95QaOnS4/ojFhRCN0Np3gXerxQZi6Edrvm98j"
    b"2E+Ov+/DagOqDKq8+HoTahh7iijRZsOrkkQZCMOf9YDLm5O549AAoDPAVKj0+HQiEDGg2k6rWvDwP6UMeOn88rHISsCt5qMJ"
    b"XN7WIMELX7TVa+jU3Puav/Vm4a20zxYYEpbaS638szGHDTi9yHghB6zpRW+J+ABWniWj+HpvsVbsGTBOVQjBXk2MvHHey5b5"
    b"6Ot7+favPuUUDr1FIJwdx/abkdXubVJOf6IqO+nzSczkg4aCSUdzJHLiug6GFs16y1UUeolCrC+PiLaXATmLfAYbMWskCYZe"
    b"Tp6bC8Muh3HoyQ2mtVsIrak4uqGMNxX7fpLleLPwsgOgz8CVNfPxK2EweYHo/Gx11gzHSwta2NGeM59Coj/l23ry1vZIj8Gh"
    b"LgqinTTosqSsnivmhlI8HBuJvohUnNM0As0BIE5kxM3cE8wCliRdTUQpQ3jQoFzeVoiHgHCC84BAdKaBePtmtWZtfhu+Am1s"
    b"08MEMDjqBQjH0ItMNOyDNmY/i4VuvGqQ7zofqwJtuzncTpeqYRqmnsPZI5s6Ey7jGdVJwAHlaXGB4PXRCE85aSkTSSKtlhBK"
    b"z7YI5yupXHlAUWnxyBkc3NzrHBMZnxhk1F8ff3hIbf42HwOzegWNjqIk8ED18dwnPvkqBg+HCKzWPdjjzFoAfAPlaN5+7uY6"
    b"pr3YEH8GqbMHZ9leRgPTX/ppCg87O6nyLyqXfLoCG3DvXbRIwTi3Pq+0cg4migULq1HPFwKoY4BBvNVdf+P4yfl8F9XG21mU"
    b"iVpQkQH1xCfgi0wFJ2xaF1A/9Q2uMJnr0pC4RQj5AiqFkF4ia6Z49IBkrhPWMDq0MtqyvLH5pqfzcvkocD745PnB/DdWB/m1"
    b"ntWtMYt8GRVNcugJa+g2tIJHPCW0KLaxpPRoXKgraBQLf73DIcaooDCjoMGOtc1ootz7i3BcaJ6VEJX7/MWxAIRBpCqDwQrr"
    b"FnDSfGQ/7zwAgEY0RKJlsI2PGAiI/x99shDKK0QIUTZIllT8zyG69h3PnIbNBMuMA2vHotOnrrWspy8/vxQN000DAmLGUaNK"
    b"ry7a9ZCG1aZi4WcJ7URvA2kFJX55+u8ayn194YS85tClbebPiNZg1JnH5k0R83vUv8tnM6koEM/Sh4wIZPWbhWSOZS/wr+cm"
    b"tv5SK3nu/cJBt3nHgpEdlI6RmOwxHCAdaAo+RX7caLqeFeh0be0qpG6Ze6Em3L7xO0vHnZw9giG/XnpDJvfh/q8PxLp0F0zV"
    b"TXw9a5X0A3dzojYj2rU1oZNrwzB02tsUDj9jeGdO4Q7MYmMSmkNLFfwjIQA94xQ02glSwyJF5uf+AoQEMrw93U828GXhlYlu"
    b"YHtw9x+LcOj7udIVL71aEzUdDKj1tFfMUN0oAi4rvFMmqsWU0X0sX+Ii2W1Hac9WSxBXz4n0MPAQLAzksODoymBEATPnm/0y"
    b"mjYXY04K87qghFcYd2zaWJudr8dqmWO6iVO9g+MIwQJTkZyCkOG41WXNe1vmdDSLyn7MHvLcppo/RIs5AAzj2ETVUjlg/eaB"
    b"6cgYM0gZcd5cNhnC8xMGECJSZgnYdF+VzYVbdHniq3tqHoAL7z5+hyrvWqIzUprQITQP8PQLjHz1r51EFsdrPCruKReHFDY1"
    b"Ei0kr4So0VkZcve/POpvq5HxgpHvZYs/xH2X1m/X+qSGeaqcshpi7evXDroa1Dp47W3xbzW4KZUq/f8/BxHQgHBDE7+eg/p3"
    b"iGUETL3BYxbo461r+drp2YNUmZNgCR38HdUHXQVBtDqZW6xQlCpneyEDUwdJYo+zVGMeyu18UZjKlsMGH8rKtQqq37RjZcDm"
    b"yAVFwdtpFjeicjU/XPaAcyobn9+fFhlwBkBlZ//me+xdODrJ+W1D+sAA6NA42Xf8gMdEEr2J1M8uFi0/QJ6DLJt0nvEWiBvb"
    b"yIRnknNx4M7R2Gf0x2k2BV0MdmiHCn3Rp7ix37Pka/opvGfQHJExPlkdqPsFw8GfAV2xPbXVpSiqYajbzGL5elMMbVnU9Hz8"
    b"aKOg9T6FO+EkFPQJPOEN9YNZN23k6xzYzUR3deLKKUfrzLHet5yxLYOr8UBtqWGIsrD3w7dl3bv9g+aQn/ZPhnPy9CVw+gcN"
    b"7JNgNu6PGIjLFVlvg/PDOM50NnW29bJRKuYP6oWQNdUhgk1oVFmy9U4Sz8lJSmNQRdy/NwXCQfDkYMDanoq08umaxnGEHGff"
    b"NfkLYE++yGEeOo4dzDk3G9cYgg29I3RdyTbp5bNKlvoOfqKOQQ2zx6WTDj6SYkzy2uhXDJvijfbJ5YAHZsmUEJ7D3t5G9LZ6"
    b"DT2J2y845rvK9w8Kyy1ygU8xAyYCOQy9LlQ+EuQYDYolK3O5B1aUvg7MeEABB23Ri3grmlHEBKirJtQpFpPU+RewYCSJpMfR"
    b"6P8P22FFnaNXJoYHcOme43H07R+pgRYdP00BWnVro6vlfqP07M3IHCwvyKvXAsAkjb+NMPcTQDYnBCPuL2woNji8ts3psqPX"
    b"eeuAFXnjdBIVMaBXdEnJvBDCZqLAtf4BgDhNyl2gM74Gdl9JJhPif8bB7bzYtDQRy21Aku7og5dbvGaCOPO4BzVTHORQIylR"
    b"Mlyrvyf1aY6As0zb7GKn9XIWL/TrRs9JgC9h0VsmRxueuuDTGlsAqguiFRAtrJhYa3Gy9j7aUoxbVQuAA4pELMY0jCCdA5fe"
    b"fqKtjSDt6gM41nff8ZOvecwO9XZXE42kja+KQqshYm5wGAm36i8SZeDL8kblWOMORTqfdTbuey9vVwsLIlvn6WPCJ0ss7fpT"
    b"CTf40k3u2UV92lBv+09Mj6QAPaMXArVuyvKWXAnWIfXzRl0/yRDfgxWVkHJd7wCd9ceQQpp3HzJlQj3z8+9ro2fidtI4cokE"
    b"xHHDK6rHCFKPr2uKN5/TzgTgfGrDvWCbkaHeTaF053r6Cv+BBhG9uaRog8bZ25JSrikr8iSsciyIi+6LBxGIEh3iFkg6F/j1"
    b"utdKAasoIpcZv9yeQK+gH8zHMmFHys+0ebOHGLO2dRF245DZdHhKxf31JG98EY2gDGGverZzx52DFjMZVfA0ErIHSCpfPAkX"
    b"bjhdABbOOcfsBPvN0MZUIdhkLyy4+ktM6jUDYYBLxsPvQOYCd2gaensbnY/mWdSvDDbL6YT/Npl+GCWTiU7bG1Mp4/p0oN+o"
    b"1BH2mBZupRNkuQSsHjUr0JIN9J9pdt46Y9IGNQeieSEvmlGJukN7IcIZzbOnIAGqtd0qmriBfkYxisGIofGbEN+qRL72hMdC"
    b"QFe7UU+6/ndhpnVQ5IoZMiRLen0MdtqaJcGoFF3U37idXdee5jydK1Tej6hzCiJIk7TN+fimA4ykI4eIxq1HUchhk3BTqJMp"
    b"gy+1aefi0CmLR9xcO66nhnbe1SG8HIEmGKj2b+1Zv4L9XWkaerF8cCq7J32CPciN2vZyRs4WWCnqSuON2AucBQFHMf3+9GRa"
    b"hwbAh5s9HlnPrbp87lFFPUkMkrYtK35b9SGMox2wqu9aDcuf0sZrzct6uLtXHJA0AWdaFtfrmf2t0ULBl/RbH7W9HMx/hOSP"
    b"y1KDMzP7YAOLBlGn5jVWzguCBgBJ4+Tv2PSAUn5BxDwxc6Ux8wCHW+F6QkHORBuIENw/WVNYVvJyc/YxMafMQyTMv0wWykdy"
    b"ztjEsYgBJlKWl5v3IrNb4nUxDcEiTPtWaJdi70ZdUxDQccDR/xv2qEVwd4G0ImVHP0MecYmYoIOUVngEUEtv7KfDVXMNc0Wl"
    b"ALJwc6//EgFR8jIqakulnRUHRWMAGRHiRAUDe2x4QgSz8nc7YoI1B8uoa8kq0Kpi4s3hUIq8n10tiTib4o0es1zVhZL9gm3N"
    b"TeBAzJ2ygBChIVNf0A7nt+ZGRaHPW5AwYLunXQJZ++QeQqnz3tx1Ri6eDJmW0XPlWfgdfF142KnzHuDcdmaNPhRwVZSU0UK5"
    b"KYRg9t9jGiJA8VcMF5G0iWq/CniDfkIXGSiLlwVRXZ8eZEp4EYrr9GoGik/AGLY41pvwCLpPB/pGrZGoR3qU4CP8nDx4Iw2T"
    b"FQ0r2L148MYxCFLz4OI2FyKy+dWApDldZpoQlzVgew6XGwB0QsfFkbZAhuDPyIUm3SVUtSsOmBpe0H2S/dlpZM8oe/JVQ6dT"
    b"wWHgtmdnN+Y6ES1LF2cEXCM5TgU9H17rtteoU6yHjZfceg0EoCdhUMs7sEtJegza4YMF9Jl97uYA3lNTI/aRv87wueEWvlRj"
    b"ymf4PXX1D8gVJqAA6ASFXoyxiIdgIweGsacAZbFIjg564s44wgQ8nBijJ8vk1SMCP4DOtBh8TrEdOUkUYptZJaBbGBrsYplL"
    b"r9UBV7hmcvl01+BstuHZOLfCYIug5Ws7YPs/G2lPbBWy0bUbZlply5NtiZ/WJH8nOC4gER7kXEupo93/bCbJOXlOD3MViBRL"
    b"u5o8DpcXoezNXhwvihw2eABFWqqc05fnItW3P2G/Oshrvy8AMcS48r6Yg6UmaC4121bhdZ5fHpxiZm5mGRqmrXjCJlvWwcJK"
    b"d78+npMI4gOi0mX/eQTIrjB8r0V0ZUQoZ/juJMXLt2K1p84oNYug+fbFWJgmD7UHeJkiyOcheH2kUJb7a/ITZXJrWPPWRCEK"
    b"xMqPZoZLjxwaCNxyzRt26Nh2Mxkxp8YAKbb9l5biqi+/36cAcT2HSm9QxZofiF4W/KrUO8L0lsHFGWTpchXIibNMcRK3oV2x"
    b"wrhjkzAdfLcPnXDHmvTO4BIs+glDvV++XJUSXbYfKxRogmVst6UsOv8BId3NJYF2fbluYPiS66XzCGSK9rIYHnoqf+nwcOwS"
    b"1r/zVI7cWxQpyMFmtCeqWS29t9TXVorELXmlV1kKnHU0/X9aboO6+zmzIpSzerPefgBWiwEHNidiP6mqxmzwAlIZyT6Kanhi"
    b"Uw8OvqyYujyMJyIMOTkB37zZ6IATqjMzUHUc0Xw+WFHiWHMA96GNusGTLmsqynYYzr3IRFSvIyZYJC8WQxJ1+Sz+0WiSyLzB"
    b"RZN4I3U+OVO0O/x7XUsVhEt2osXa/k5N3qE5WpKzLfeV/lGdNSnJeoRaBw+uRpPW+En29vSmu1pkJmMQYysPztOZMdZMiT3O"
    b"D2rBjk0TwCdjjLMyfuh2FkOZkKYEKoAgjS3rCHQdjoD7XLREXLoyKzi3IX7bS5vCAVdOSbMCclXmzq5Vh5lLxSvCNt3eVzwT"
    b"aHvFSUn0uYoB6d/C8gKEfHlmQJxq9cedHQLpPlDaeE8rZMg+FXlyM1RAkLrDsqmCU3M6zEhIuLiw5nBzDlvWFIxjX8ThAYed"
    b"JxlMPdREyqyPchruma6RFj/idca5LC1F4IBdFBtJbTSlcQw+4wH5BpypNbBTOKlLzYbB6hTqC6hZSbjc09sCR+is1jONq7zd"
    b"gznoiPE5wGbIVcSUnzUmgFKvy7n/ODHFMYD2YLHJ81w1nlu/dKQY/vecoetqN8vpGIKCQ2HbRauBQpImQ18gXD5DrIFspQ61"
    b"vu8fcnDTHnN6niCwIyDnblSOEZ7TD8D2OUCBZX7RsKLkJ23dY6zyfUgj183jUW6kH39b4HhfV9MsAgUkRnJfGyVI1daPM9rA"
    b"/Tkz6yAMnYSw0c5wjH/Y5dvWzZFRd/xAdB00pfgy8Zgh89NL5oDaOkx96yORkYWX51pvyYEw8CF/9QAAAXAaHV6zwM32Mv7/"
    b"S1gFnCiehmr3VYP7cvU0ut85uSrMvkVvuFWNBVU3Zyzx43izTREhrModPoY2vXvc8sqiqrvhtIhKaOv4c8NcmYDiI20CgnIM"
    b"mKFQFB1MGviU8o9Lqq8YcYsK5gYs0RTTWsua7uCR3Qx4vSSqoZoOPbDM4/jkoy7CRRL/Fxia01pW5mMx845YNASeBo1wf5aD"
    b"ImJLhcfjCLVyvl+VcbJzcdyVj9Y1EVZ0Tg0WWaUfC7sPzjrWmSdWBRWhHh8QY+I3E4sMwQqTthD1Mw0x9/6I55xtBgYgAsfc"
    b"InNXqC3z5fFLRlY6XYj3TxuBXQAMtwTL8RanRYmM9M0L62yPYyJ80F9ZNeX5Fr0akyDzVeWwi8IknqbVFhQytdHrvG0/tjVd"
    b"NwcqZmv7lHrrKtT70MefcqdgIAbc0CFweYFA6oKfDUlP2iR9od/8g3mvxpFO/+gGtrVbNJI3vo9Begx7PmrhTv9IoJdjBGF5"
    b"uDZqes60c5taNsd6WRW7zoi6108+CMsL+Xu6YiMB4UE3kbeW6J/dc7vdtVMg2jL8gVrYxCw5j6OgqwAGTC3JDDqeh72LlFTl"
    b"e7S2cAZw9vSd6zRXX5Sw8yZer+3D0Voz8tiR/zOva+NxZlz/vzNHVqNMkdJw46ySRT7sFGMEmBEjAyTpzsm4jl24l+k7d37u"
    b"qdiqOwGpsbsJMXk035yFHLowRsJVm8PfCUXrccLrlCg+SBt/MMCzKVBdoaRO9uTMet6+PRJ+nP9aha1Bd2R7lyMgls0EvjkR"
    b"zQ/A+d1sPqWkohHMEjE/werMSJO8F6RbWQqo3NGvlf3eMmbbBz7uk4J82pP8VAGEO76HdEIFPM0yZRQ4Dv/l4K5Jm4F/4dgz"
    b"Q/igIaMPKcjTxgUhFaJ21mwrLSCEtQmYSKg0+NERQ5T7DyAp/CUClPsylBmieJwwVKPP02tEvMaefvedyiNDJ4hlzxhVvBDk"
    b"6fQoqjUB9dDW2IjYZHJe6qkQpdBEEdxFZ+zhjvV0s40eR2lzeipCy1RbWH5mpNF8/6cdqbaf5tNOPQ9cpNL7Mt+S5D84quUd"
    b"ssJ5F28TkcLHMgk33hsTTMrdl21zAuQlldAH/IYXsIQBiXFkbn2yhQ9aXC+6FIei2C06+QsLvJfJLtfpw/hdF3Qymwm67ZlQ"
    b"5uFqP17ZJ4kPoZv8V6T8g9sTLFUdghiyXkw6yCxGBpizvBgeEv+bWytSeCVEC6L8a6AIJStHq/dfWGKgbVp4UhJY1az8GoaB"
    b"9IJwS2H5FLz7xZniNJiV294aqf09LA6/g+Ph9jiCPJjzWqI8fAhhbY13+LRk8d/IyoxGKWh6MyUDICOhLOfTuRTI7/BDEzRX"
    b"p3Nx+LEKHijbI5pflP5ZgnIS6DnOTq8ABlNgrovyMNU23HoV26SqsUMCc2EUujjvA0BfTPNRs5aFjUa6Pd5CIqbQ66X3R1KC"
    b"/oFScAemahNRvUdb+nzudFXvfWyubdAmlyJQLAftboxqBvTEt8daoGdum0sOLGN9dioUO6LupO+5vhKTQvRvH1e38kCX4I+D"
    b"otsoXLBFHCShdUIfXgvfBVx4yNLffvVogIDQ3CDe1Wz7qQBlQIaB5SSvDwMU2vaAby0eh9jNCylotXUY+g+/yeKcMtCRpTYT"
    b"mJ4hTHAInvnnvLX6wCA9aEbTeFAJGGo6fcTNqLWWfz9rPLKjXiGWfkCOOvh+X9PnP7ihjZxeM4RYXk7VLQzQzItm/ICUpS+Q"
    b"s5IZB/XnXr4Qfv5GEBbuSaX2kH0qQtsMohPxsvxKuoaTL3uthgKiGycWoLWuhI7AMz3qbuki5jcQe1/qP49hGoAVkie5R+PL"
    b"xl2xLj/MigVSfeRh/wto4KlJMCY+uGRxyITCEG1B6CQMcgvaYoo1k6M6MFEizfaxJKp4Z3xoUQaucRal2leOhvGiI3E5vlFD"
    b"aJJs7gCQqz77tPCLIlv8nXNeXFEjGgQrM13e06q0d54CsenXl4e6WyU1dTDBq5xwBJfiYf2WzFVtGtKj77t1J1LZFM+IrIlU"
    b"r2IaKP1iUQYtR2DxqU00f0Ajreum5uCxDZhD4u75aF963c9T+DGmDuMZYAUKaqi4tpkkIP1xlP13r40jSxNAi8IknyfOdt/9"
    b"5uma9fOegirwe0CnpsRB5Mj91kRJbX7WcD6xfaCqIrl8OyAgtbvW7YpHsNaxY4iunNXUBsJluNlmUTHlkv6dPvrki7IEIK75"
    b"Z8jjjHblvemDrjGQpFiv/bjpQtnxfRmcMc67J0vQ/5lT3WFKd74jCu8ATnBmcY6F6N/0b095y21T87U9qQxwcFmVZb5n9m5O"
    b"cn3jvMPlIwigknStyFGtL8zkbTbzvjxpr5MPvecdS7gijsMlEwfR8aaDd7WwVUIVMajYiZD8MY7veMkx+dM1Q7i77XYLVpZ5"
    b"M6rhnozZ32MH8dm7m9+toqdPBQaD253hPqt6PX5DLGv88WYUHWfdkCJd5yJ7FbCX1MLdPctwiZD+TCbO/jHdbCRWP0+n1o8H"
    b"OAzyuxnbd8GwoPxrOQD7wDCmgulvrq/VYShxU+Ya6qM1LhoM596CLJyQqu24nFm6oklS5fOFn8V2cps1NMB5Fktq4wOFJnzQ"
    b"V1DoW9Ad/tt/aPfO9Sa9LhbhSktrBpZlBVm5zz9WZ8nIgaWChF/ztyK7NmSO6N5I7+fyFVMJJLaDlRnGDnP+cKHMSiAc4tku"
    b"uNJ75pcwZlHt6BQAcGrvMjeuAReBPPY0e/IVyICKJCW1tbADgsM1s8otInY5dPSjP0iBhC/vnCUkQiSC6buHDqHtH5bTZrRO"
    b"WcuF0PZMM3ozhR1tXuyNRuwu4sZXeayetMrbByNHZSphuyaA5MlVYhDHIf8Z+0IWPRybhNT2JCzU2Bt3FwlVcHfi76tTQeA+"
    b"LNFIJdvnrAZFWOjmwckCWblT18rvn/lmNSb7HDccTTPqRkV/zh0D0MwLRoj5XYWKd5QhLQqr5kunG3RGAJuWhp02Yd0xsJHF"
    b"8dmxdBHWXGfxut0R8Uyp+n0SS9EeRGlp6eW7K/9QrhvluADCopVWmfQWTK4i9qWco3XK+7ARZs8OeamrCf5aQbZuYLEJq6Qk"
    b"D3ZiVurqqh65E3RdaJhfoUG8thxJE6chbWl7vKxHkvX2QDGxbBN0d2qP/goksc7MYJLt/zIjzcfFxG4+aIB3biDa7NhcURy2"
    b"p060TxW4XqH4YLJ63BrVUHyLbjK4McuhB1/LEUrep0JmC6T08Xzt+iTvg6u8v9lV97I1gLawjkJgyqs+x9LP58L9WYNT3rcD"
    b"wcxxFZlJYSbVFF9gFCoDcxZlhqsYNdEG1ke6JJA2/8Y8UBHJANRJRl9ap4nzdmfTtLS1vorquZbXmG3C6NzxBHnMrcFFFHi3"
    b"5rJDIoEFZiQGjLya7UodLzq06mH+ZaTEWNU+rreIOyds3mXx6Ld+abgxdPou1v+9dW66UEqpXfwySiBgSPbfRLoGIpQDAa11"
    b"EOUkEyAWsbqh60LwGFUSOQsFqsZzWAfhI5d4al/86yPjuyCrW/QDll6+lx0fDwevb2Pq4Slm2lPHqYG18zJzhv6TeBZIr9Nq"
    b"PHwvFdh/LTrx/F6nLHMa+3Hj5xx39lmkCuhZo0wXD8mgEvME4TSxO6zi9yIrI8HaOsl+V3zSLpSnKd7CdTFISoKxiTp8nKW4"
    b"ZEi4RBGN4cJHvNXh4VMyZnPQwHUvR7eoA18C/nMM7jBTrGV0z60840VDDVAD1pIKpBE2UtZgg5UFlmcJk5KOxqynX9rneVr8"
    b"/ElhVEHE58Rj54D+TvUE9jzUDiUCaBEAOx6OH8TYxpQFVBFzCYD+3GDiest5bhZ2yjAENil6OR7yEalit1ab5Jwb+9OjgMjl"
    b"iaE9aid7oJXoTqCMD3i5KzZ/5Rdq2tLv7E2hwU2C1ReDrltZcTT5JdWrH4X7Q5TAnbnGCvdrr0Avwp8CoKAvFRtLzyW/nbx0"
    b"o5yMPpEq6ocUKqvJyn6I2Ec0p0uueZu7jJb7DTYfXnoj3aRhoMR/l3fHYkcJSvHOl9VCrXFkSNA+0xf1J3DYEX7XvJW8FSNS"
    b"UM3RLdLt0y3FBL7QdHmyyJW56VliXgUA/yQl4su16nXsWIMdlPAj/r/EM6hBeuGYmlYaNheclf0JyLCGN9EkVETAtc9kXOZb"
    b"4mL61Sz4NuET6A/9Z8G6ZXRSdBjx5cqg6reP24wK8dzXf2X6jJYhSsCPhec3jicI0bLia5qe0Lxnef0E7/Cfez/oH7qYoTml"
    b"LdsEb2e3b2PdJnm4G4mZwtWrj2A5Gyq413SmgjypwtRAiZANUeYiPMrxZ0rZpXxifelFUrlX7yQqV2J9RPMtYV9e6hfT7qo0"
    b"tjJjVTR/8XEpufdRWBRlyK81lSfB3qTdEQKntgsRyDxhgadlpti7lJpFmlwWZlzMbW5BgkIKRsAd2UQQgnG9wpHqj7CA4BHG"
    b"CJu5eE07kAgmrdrAk6+cWzQWgtEcdIqqCjFdaOw2/GFLnyOgv1iwHpuNoLxOmSVUji13Bo0WlxWK7+rqJD+gFGI5TrU9WfDP"
    b"hC7kAP6h6IaB2NEnoCLuUpNe3cB/tcTTz3GWjglvwqNhiwXyiY4t5jkrx9pRldWLuDfdIZjnNQcQyByExtVfJJ9LJenHmJ8U"
    b"3y+BvEZK6Az3JhRkpPi8BAa5WQck69kfqQEAr7r8yXYPARP7hAvT1A/UIaze9IVtVW7lwlk8IHHaluXa90BLsKUTrMf1qkU2"
    b"qpIv0pL8ynBHrI6sIfgeZZ+UDBOlBUAxJljYFlU2+qY9AJ62utCjkbPB1gmU9j5As1S6n/lYlUyO0iXtyFpESWvG2a3upmjI"
    b"SyctlI6JNLxZoXLGoUwiFtPJXagqhFUHw6vvPIE3YuGOCm1DsRAaxGBhFi5Kucm92MyKbmpoD3tAcqpqHICPcyLGOYOqsEXA"
    b"e9/E0/fpIiylza7Oqhr7LDYDCKUz10rifpCg8BFeUV0fz8lhFpRgk0VZJCwFJImh/2J7rk3JvgkEb149ZBP9V3iD8UiI20YQ"
    b"LQQNPE8OIODADb8Lvj9mrPW69lWfqWQIzxkPQwnu6uuRbGMQ9jVlC82bJ10D8KSFu3W1OOh+YbPdghANITQpp6/bgIPkM8zg"
    b"7pzTWdbE1++tll2+UJpFzVKCZoVs3yeTlg4qEGomRAui9iYeRd4Q/44w9DFfRIVSllpKGnqOMo/W32Lt8CaWN6aUel1N4x5O"
    b"6DB4hAMRsa0nDK7L+zeomo0wT6euHIZHZ336sTWhizkgtsNjbclWFD0GgfzG8mgEe/xoX/orWOjDPtm9UE4RPzrOhJT/yCTx"
    b"bcsUpf0K/2Ct5B7mpPgRBcii5f3Hb4Ikcomh19FTBg18HVLBRCNHFjI3fq3FO44wgYvV2w3+at5RumH0XIhkOpKp7NeZxr/L"
    b"H59n6BwVXsU0LzejJZjtFe26JDPPtoVKIxh3mkvE9ZA5TgmAQU/+g+hN5rRHpNy+U3IBgun93SUqV/uT50evMk9/tX9dVOxS"
    b"1cyvuXIONpIqhSbSWP1QmP9KTFdckpHuOm4qfCxdYZxwwTIx24idvGAWg0wzdaiDuzP751ZgVY84kJEhtIeFUYuPQbzJnD7R"
    b"heX+stIS7lnxs1yHSmTUatlyvS23C8NdfZoFx5bg+KTk2Z16HoJ5XH0XWHNBR8yvvaqvMK+oRf96aZ3t3GBH/jqVVMcGFAOI"
    b"AgC/2+yp0pln93/Mx19mzEoc6boZyCY0Jq2+mCuu2dCQeopfvorjBbIDqpIW69ZFDk8eK2G5aOnCgwwYabwzO7e1ytxYtzci"
    b"yRnqkwJqG4aZWA7ZbqbY9tDdm4EPUhwn2B69c4qjUneRwcV7HbakjqNI4xniWtiXTRwtAlLsGEOxz8RciMpoIyBKJXrhQ55L"
    b"5DeQirTABciUnU3qRgOqB5LzcZgIDQfm6+EK7nbNiKjZvIalKGURaQ+xJ5/TF4zqdT297THqq6YGWmrEMFBW/MDxaQMzD1sW"
    b"7HMd/B5K6fNesDxj6xet/PrLRjUjl6GAoJ7X1KfyMRq0xxnsMetga9K6S4VPKCULZzNFa+mP2TUYbK0TBRf+i7scZz1vzCEO"
    b"U6wBft4n7yD2LdAJmDqvEQne1fWHMaDxobHS1pvSD7Q0VSUjOyaBKsPKCYiwlrST0PShVsHmhfVgdTvqgLrmVZaGgpGvMnNo"
    b"US9bfvoKHMpgWkj0lVMimTt9fiZACAzeWxhW/QziCNqKzXqLb6YxstOZpLySMreMEWw62z6kBVtGPa0TKoTQ8LlxJp76pX0Y"
    b"HiMpHtD4EfjCfYQ9rgqOCmr04320HX4k87cIHzm7mIQAiZQsk1uxCObA28gwvlAVGx1JdRudVuflWruyQEdr1utft6TmHb84"
    b"cAGe7o63WHyq4flqHTVtktOcgd4fltjowN7Ke89V2tT/HA8H0izPHS7RTtj2lVdKsisG5b0Cuup9eiZFoaOHffC2HL35J0PI"
    b"Oh+QSQdQ5kjgVJOOcOhmjXn9fORjNPKVp3bXiXBhK5IM1yagclR3t5TYwtu/5feDtWxq5ZKKPtLYFG45zYvyZAHD5nhdZo3R"
    b"qkuBCyAv+X0W6v10EjBJbDRLIXLoKUxaFRj0fhANZVQb5mWRfsKT1QJK1KdFgd4ddahpWDZJJ2uA3czOJujWPNCFQsCdNZwB"
    b"JOwrF9vVnIvy052F2Tr+rtlmiHvtLQeAg+wtZkwvAFC5GSVIQKE4k59rrm/p6SbpCFumGwiuzuBS5lFSmyuxD7Dzsex4Ek0s"
    b"xkxxoT9zLyr1+eJTH3aYSMG91dYKPLJWIBTDELBVQF+Z58glRwyQI3qOlBSWcv9jeLDA0b90YAzb8pBxDmjNOX1L0wP0g5Sh"
    b"KxXZBmSETJTiC6S6bRnrBnnNhvHGrydz64vhtaoY4QnEUdvXYxJqnlL7QLCcM0JV85yCJC0OscAORkWmo4U4FQebonjYoVKJ"
    b"IC2+sF35637fbE3HfybpFVxeGfHZq1ykMZQbyXZcdmpLxuYLCE8aigpSPvSFmGJrGyFns1Eq8YYIjrey0gW7CPY5pFersr8w"
    b"6n6/g0bUleuW3EomQ0ghCezmBslGkWCK3k3SLg68eRDloDM81bxpgPUaAVcBGbftJgVo6nxA3fN7OPgQ+sejC19PVpDjk8s/"
    b"zbfrYgFh3ZyaJteLbDBKAkQ9eB0c3E2c1bUJyicRV4131rdEG+DH5xkdttChjJ3H9M/vh0SHkky1nEkQ9+3nUxFIhP9P7zF1"
    b"pQ/3BeqmbLplj3t8qFd9x4JaeL/IxiNfJtgBSPbtg2TJbDLCiBQcp0zYqWddHSf2U/EHFGvrMOEzDYu3YexUW6zda5WwLY4E"
    b"G1SjnbXyp1YQnSrRk02eiumU1fdDNEjzLHVrckTsYk9sqDVWkSQrWirUwrrrRM+GnSKSE8Y/owZ4pBYW5t9kyTmZ05R5zuAh"
    b"x9XaYM1kdvcY/NClQebdLvtRg94w2RUCIBiElxnCxJyz4kMOKxYFWF7DpvVx2EI9CxtRsw5ay4J82iVAcRZgiaMmRnOJ6pUQ"
    b"pu6MXoZhmwOm+MkLjY7B+e/oj5rklRP//7K6zFL3gGUtwRigyIyRpwsSXkGJw2SFwhhhXIsIqqOwFyrLYv1SA5hbKsxWvkX6"
    b"EvoTowj99QAciiA9fGDu4y9ukOl8mm5n/GuL6W9zbEijSKjKngVivK8df39nTlUoaIDCxCuCtZsefRf8nGLOhdWW27Msq+8T"
    b"pRnvF2Q90q8jY9eWWeqydl4GVkhD8tmNnviSfFKYAq0t6EafdmcDaxYgc6Sj3OVBYPgwOMcYDczvRNU3ljrZdW6a0AkX3tAm"
    b"Mv1rGh5qYT3cSOL7jctacueZE2vjwNNGz9St2+Ni7OJ8myN/1m75qi2hTe0Gia9kpKyvyUJ5OQMj4Pfin7Hn2gyZ7SDLcwdb"
    b"FMEWcXadxw2+3hxX82hCon4MFQDJkudg6ytHSN0RdibU0ybMQ5G5LyMpPiq+0WHAhj9GfWEMlCPpxribWEtRg63rN+qNfcRG"
    b"JvrtuF/ouvw/PR57aiQMoeiAxgfDU/zLSBPfnao3E9ystWmVAVBrUx6w0CcuHMwEKDE7gdeeDu7lRUmS5HHWHEpoOHdWSLiS"
    b"OG01SooY7z/9wcyIMVpDelw8sRTkcIuB5vll+TLxetnbTETY8VOwMs45Kx6/ky353fuEyuqOwWUcZ+mJFRSfyvRYZqvCcNWE"
    b"kkJ42Xt3loOd51qRN46VYESjtTK/+0FhmQzdyDZSE/T1iMsYGTtFtpI19xMRhD37KfXd3LqP24eeMm66iAA8CBiqWHXHHYy/"
    b"lfQopp38WrGvkPqZgijJ7/VF8A1UMBsSvk+pGl0HNxTI57WUaUqByPMm+BTQ9UiU7lVz0Sbww4vkasZng9SAHSIVPF3YtWhq"
    b"25hq9gb/AJinVf6Z11FL1vkf4OIj63jq5BTIfvb1F2c900gIPQGb0eajFrbw2UBC5do/rF8mCz6/YiqnDs0UinCfk617TqGr"
    b"tbdHUNmUGXbofFG+GR8kN7bp5MgG62hguFDWOPFJU+n/v1jZXOIfcVPIASf48HDqxh3FFqbWb9hqphNakxQ+kwKN1m4u+RcP"
    b"YMf2Qm23FURSXPKAXer5hjjjsJNc88xJ2RAsTX4YJy0HeGJOuCg0xyRSZkLVhNvB3OVqIk7DLkaKF/5YkmUpYuvyxPlt/dn+"
    b"DGqtabKtgv0yUeMiMCCXLSDvrj9ABi60oObLy7gGv5n6TPhnE2LCIoRbJWwobOMi95972IN9NwjLnhoRUFNrKbTYg7e5b8kn"
    b"eYgDqbZ59hiNCUU60Yz/BE8Y7813j+LaBEVrgp2PneL+m4Ftgc8EmfGKmipXuiL8EQvh7nBc/uiSS+fg9eV4grHzPgwiGi0I"
    b"hXH+HmeI9+ClcWIyy9a7s4AW/NHlpDn3B5i53S13SRLB2Ksrl6r5X4i9Z2ToYy3BI66lOhdScpChRd1YVvl7e76W0GiPuBCk"
    b"4FJS+jpIlm5POmonhrP/eS4b9dDd7+s5VwVX8vqVrsDkZlH1OqvqXnWWsw6r3OiS1iwQwUjAKBZKkpMm+2WXlWKtVwnMI3nN"
    b"ELvZRVomr+73DYcGNwEgUGbsVqZvKsZxpxOmtwxqRwZgnkPJF39q/otIxwlXcMkGhqOx62mha/UMBZEoxGhG2HI6csNogq31"
    b"PDcPMKU16MwDNR+69zYsw3ieU5giNkXQ0trJy+IW5tvcEQQssBCzj9C41GoWs2sOplUinljBNPKVOkGrfHXCu+7UWL9/GhZQ"
    b"FEVeh2NCEOG9/urWDsvj3Kng3OpZoboGTtMLehApGHSH8mnBBfWoUlS8uqJu4vGIJ+bTCch7Bxn0Ln/WLfX56eiKzoxKriEH"
    b"x2GBDn9N36OVnVodrw3NH8tSt3KnnljOOHjAkCPhr62amSJrmCUg2uEBAj9n/1mjgXGf7b7cC6xB4OqHPkeKFIAErt2U79Ca"
    b"vXDIeFHzpsJbXBwPocyeJxOp+xb4RBr9+YlSqmbu0CzGufjq0wB4JsN8FZioz6u4JYDLf0+qDFs2A5zriNaU+ELZIMGF7QeF"
    b"s2lnkAbxQm8d4n9x/B+4uzWwwlb/3Q6typIqj0wwbk96JlNncquciKYsj4yOnt80u7m4nUXuKyk9Szixr6DrwREtPFRQAylQ"
    b"oFQCnS5ZyI8tp5jzmQLTiSi0S325bJt0e+aQW05dQt4kfOQuvfLks9xGPUyIkV8rOe9iQzFDi4dPl7SMuFW0TsutcGErG3hL"
    b"+fAtgTd76iuT8rOQNy5CKXLTKgb4W4iqrbuFd9yVdgFn0XbRy4z2jzzGecEmmcyKXojIKkyaivLq0OR2GYNgTFwY739HYa5/"
    b"5J3ATZYh6D4HVyfi76bbEF+avMbGAHNVzAwE330ZlDXnRw2I+R29UnasZrmOBWWYlpXnb7Jy1xBasK3cujH4RsCQ1jUBjC6A"
    b"evobfwmRR4ZUHrAqFLwchYbTZI5yJWX4I3cx0Z3gbsPcnjXrB56Mg/IMyT59+LneODQ5h+tV7K8htF5uxYwQ+ntykWunXZ66"
    b"6DPJuevp6gsETNWo1ZjoD/2it+6Yi4HkJaCqN2Iheu+ZFtBblUeZT0gCQutSHDMLIiNVUaYzMGGAZFiulrAhCjNV9GzlYekH"
    b"ebrsEzt6r1u6w4IZCHoI7FFQpxhNPIloBuzpUtIpPplj60LvEqsu2H4qvGqW23p6L3q9C87lLF871fofZwZaHu2A4byVvXvK"
    b"BL/EOAtgyM/xkKkSX2ZNZWv9MCs3BWXBa7D8xFRIWSB6PVfJPziQnTugUFYiJ82nFOuVoeXmUjIDCSBgBuvHXaCYVxeVNscP"
    b"vE85chRWR/o7+BsAwEgpxFvjB+4b/eG5SgW7nRtknyJJ7q9jraVawdu94dffdjAALpzPRqJa4ZS5k9RGX4jiLsVSGE7fb4Uj"
    b"mhiSD/6rHscYWoMBmgqOGXpCED7+P93dbPhulOQRzVUSBGJa5V/jSdrpdGkrZCcyXb6zO6tvKtfeq42WG9rrBycyfX/G1c2b"
    b"mEs7OUMY077GbvOzVUjaSPqeWqwzvDRQQWb8qG5/VXbyYxuI6zuPoEnSW2tc1pDPtQ4hm7dgqTW4hRSHyRgT1uBeA2jXRwqw"
    b"pBbrLAuTV4KkFLZogdPrnW3jmW6gncKIMIY4ja6p2+ACBbm/PKWdyJ9FQEj2XIqrVqHL5XR2zXKMGoJy7I6QB9iL+0nss1ic"
    b"QcfUaeMBTaHlqCA6fnd12lxOQPYgOi6hxN9Q1BFFFbU/PqpqaMHeefaAOZ7KMTVrp+bRq6hjwLVwrIgPHcCrb/E4HQBebFI7"
    b"LhyitgfswlLBf84h+rm6KpTaQdzppGBkoLZW4t4ZG66rIaQnPXsB5iYtZdSzD71NijxJmoFL5wgXZ7ysDDbGr9TUTOxxfSIU"
    b"XZxhXdYz5VoqGKsmBkVySPoczZ13i2C73eTRhTEbOCwrGbhaV48j1z5L+Y2a6TgnwwYBj1B7oy7y8DwVtPXd2F57MGIyUzPC"
    b"ru9/pphMGqYXwK6R4fnoF4eQfkYWz8muhw8mtSpvBeV8kPs+W+Kna6ecsrojQwYB6OsA3ynHB/ku8m7Amne67Sksj8oL+aab"
    b"99etjcCJ5T2bsFJr83o4xeWqWJMV63VhTesICaas+eLlknJNeoI7bRxarKOg551cLwUVXJuuQTfQcSbRWT+7WJCcwmp8Yv+t"
    b"wGACVL6DepOX2bd+E5ghGmhTluEOpBz1JH7FYwJfNDujiuepJlC1s1qjd7PnaTWfx97SQdIwOvibRwjn+YmX8cgMnVBTJZ7S"
    b"PSNZOkbERePAJZll9aHRZr61E2TLnN79AquhodUInsM3RD7+bO03D6+YE28vTDuCdh4eMdQo29RhmnqHc15B0Pqj4hHasHp7"
    b"JydgFRHH5bNqA0DqPMOYMPv9ykfqjPxNUlESJ39YqHge2oa4+La+YSMOQkTrWZ2gfktk9Xqg/scgBZg/0EfRKqmL7X55bmIP"
    b"EOnL2405qH0CYtRF7p/3TOWSt6WkMJlvy/NqyIY7Itb/YB9rzmzA0mv4biPeYV00Gz6IMN52Zh1A5UNfXo0ODQOFTTjbzHIG"
    b"ezGZclmr2CGBVjOkypTNLUeRDJiii44b61yDQW/udAZngYDlQuwTXfr2oSbOeoEZ0xYuviok5ePJf9IenrJZvO7r3AKQUX/k"
    b"+kzFpUa9lJr3QFIS5XjUcZIZL//PddrW8Hfm0bmXTxBwN3n/j9z26hgwXjzjO6nF4OP+LIfRx8uyk7Xt7Sxlx+Ma6znNCk9r"
    b"1k7iHCtxj/ybG70umAPkxua3nLHuRepOgO4JKXBMfamcQwKdWAlRTOkXnP1NmycivMr15RB5Po//t4Bk2QM7VKDNQW0V49ac"
    b"5y01SRvIIXRJWevQdZ00eWZkQWE2sXt1wJ0g8HeHT5VVm3Oqx6Rc13bDagkoAYn9S1krew1ErW50n8QTWmiA7BCjy4tF3/Ip"
    b"ujeNu0q+5wUnE4wHUjL/fHcvnuDBSZc11UNRlBg3svYLD9E0op8xGMlBFrQ1W1fGYgA4QgDbiALFqJu7kQiaGWyim3/PA5HE"
    b"pbVL1OnGZEH3BTb6RoDZeSVcNB2tTnq9jRGMleMuauQowOSaMfUOnXF/Sb+tqEvYXlFLmPQoYDaOs0P3XzgOWIauUDVHbJ24"
    b"IxfJPCl83SVm5FaBpv9my0wGXVqZ930AOWGFnCXa453lCO7L4qrwH8sWy5Wo8sUqcEbdLUY13nMPmACePTZprW1ltQXdyiDL"
    b"G4ZCg/IdAnfQMVwvScDeWenMjbMxEUEAOeBd8HyaydaaHvnjqf9a4e7V3LCsC1w/4uFE6uHUZ67Bd7lxj49YMrOgeK1VgCGb"
    b"/Ho2G6l3rKa/DkEmxCPqCWehY4G/+Q9rcOXVS+kYCM3wCkMvQDuGgudVvTdCJ1K/SODHQNv223HD74lyWw1kAkmMKbZfHEYh"
    b"RGUyJp7k3L67v7wtetw0HEBFrhHXJa6JZIPpdLL+43IAqEpuQVvAdJALw6tz14/CrbU4faUmNzQnwsfDp6BqtoIijCOXwmLV"
    b"hnXk8gt2ZD6QLucL2SY9X8Tjk93r4Vdu9lV/EoKal47Yw/ckMrL9j1SqOWEbB+y96diQ4+/aXc3ig9XXBLj/FNeUd0oqbgBg"
    b"nF6tk2snGYjh9MJcKCU4Q6zRWhq0wK7ZMgjzn8AGDS04im5QAL/dYrijaIazP8yqXHgjCu/qmNX9wo7pQI8wBcOc8Walokxf"
    b"6XkhZsZhDIl2Otn6sxu/s9wGda62XpwiJzbIKoyX14LIGy3C6vQP7QoVuWuVLtdn4hHMEl/zaJBwTmMSQG7FIeBUk67mHFH4"
    b"WkmJ9gj2IAJPonVtQGjqzZZXE80R2/bfOnzzyRMHSDiSG5+XjUvoKIN2Ax73IE/mT1ZIoqW+odES7Cb1OhukFhr4Xjoqp7Lj"
    b"+18XWUFDV/Sc5XgqiWrEIYPRC/x0hkcKTsIXOsZsiPORyQzhgXHXTNXdQC3VJwFZNe4+iFgANrcBSq5FIB/KyHwiHEJdh4kk"
    b"cyBEsIDUK6kTjVFVXl8pZBRQUZ9qaWcyBVK0I58ei7D8USRY8e/iPlPGKYixoNoTD05bV1lpnVTl/HRfNwgygRCEGcns2qSC"
    b"PVK5ZdEpLI1bgBa1t09kS2RBaG4Hc13gSFjZFSal0nukb1qV9bLr7VTJthTLcsG3oalgyNveG6A03G85U2bQ9yjoRvNR0HKb"
    b"zDjKkLCObxANPz8g8FvbMMtisGXrW7PSAzLn0NHGcDyBbK5vEOY3ami3nZFkESru4sodEyw5/tks4VDGSO5X10aiJDCBhFGV"
    b"PsPIVQXe8uPgsd07ONwFziBac9oOUUo0cwC2CZ95fnIm6MwpMBz851hZh8R6JOTKCtrhzM24iKhlKEx7RtwB6A/n00aYehyV"
    b"0H+qyOgh+XIqdCqN3FoKgYQNn60/KBpzt+etiD1vzVyQ114ajSejI143mMZsIEHOTwgEWGkFyUT8WS6br6f28ll6IAW/gt/m"
    b"1WAS9IQxcCxE1ilVksFtt5AocyqSOjVBrc4JEMAnw/ASyuXqfMcUPHORR7R6g4qzZNAWZaxX+JdAflAfiGTDlFoIuCrVRQqT"
    b"70x5LukAW85nWy3ZXfj271Y9NHoEQy9hZF7kQWRGH99sqLXJmJ5gTH2TGvjgYFqXesMN/aT3MjLy3/9h5whO+x2nAXys4Sw6"
    b"7x8CtK7oouoe9ni97Gy2J0jstDfNEckpCkthTDENpAgiWEIvwET6EBAwg3pAJV+5cPqNx3kG0fh7T17ttmjo29mCDGtlO/2m"
    b"eUZb95l+VsXhpNSO05ag6v5wrT0+dhAUMFlTc+ejf49Dy6JEgy46M1MCRcfLiStKLO9QhAvesronCBihSfpuRnCVe9nKGLyV"
    b"nAv7VLgVVYFES5jIAkOBCbNmKXYJHlO929+2iW12wIKuOh6rp9+VXkQeRiSqYVgHYSxAexgYuUC89a9/c0GffgeWScw3K+gB"
    b"jBPF0lj2O2JfJvLkVpX+zirYhsal2HCg9CXhV0IJ2rt1WDUS48Yhhbp8Fcm4kwoyX1UgIEQR3VHlfqZy6c/b9Yh5XWgC0s1i"
    b"x2HEA6/p1I3S+gNjgoBQuKvzxtECEdA7iqX7FnogVdMuFCeKiytH3aBrBs6+JIigpeWwsq6WhUaRpmemRvj9cDdOhSk6h0Rc"
    b"Hg//d2CEghXEFy1EStS2stMzbuFVDCpSpbsuij47ZKN7Rd8Nkvkd3wOyGZMt5o6iYCr8nQwRGFFE3KwH5j9AyQZHcJVeNRB0"
    b"4w6i4ziYniiM2ACygfh/RoPXFE0IKx4idCKL9zpJ2hGwc//deEa5QCVEusY0HyLXiZSdetUXgcDxHsNkdQxxdWTUjnJevSh6"
    b"aaKT7+WE5C/7vlPtUPOEWTlFW2yTz8QmtybMe2+IPtvnV2t1BHWkWxmAPPqWHkhas1k9GZ1NN5A7O4CldaUUxSwo2tb0AZdI"
    b"seZWtfs1bKV5WQqh0Nt85aAWW8eVuIn52Upo2/RzWIz1fFXdn45VA839iPA+Xi4KPu7acmKJIkoyntWVE4Co75R0/ELBfbj1"
    b"J4IMPph58CDQor7OgAWuPiy5JGn5byZAAK5J4Qb+xOxp3XOBzQmXeZbJdbVu6iAgeKNpXGNs1DzH8CfOn7ZqqJmcnTHt/fgK"
    b"D1snOiwhkal85I4ZkLQNEoSu9eHl71iJW8qTPLFKq2aZZZ+ZDCHWg6XYdFrhHUrJkYkzCqVMisqPbxbjXhMy/+II6Sw8aTuj"
    b"1gwn5T5qxE5uZInRBIk0kvr+jU+WWvXtS/X0mG0sT5hQLARYamHGvPazmkXAIzE1n3YXQYgjylZFnDvdOWm8GxglF1Fnaasf"
    b"ULL/kgFTPw4vRPSy0L2F0K6oWiQfkDayx4wVy6EfA5hRCmG/zl+yNVq7Fld41vEorhBzfGMBgO9EDwHj9jteQDsbSQXT/Ta5"
    b"Sgtd9EGaJ9rX/Tgp7lgeA1XIMl2VXPAsVd4ng3yN82pHyEcfpEqexP3gYhVU7uYuYSwN//YkqezvFwWAAy8RjW3XN54DFs+s"
    b"LRJDg9VGn23t/B4WbM9OOLV2LiqIjrhhHQkAGNVszYV3IcGea0WngqLBTHNO1AeJX9hl+ojC1pP/HoNGDft5acPCsAAgvvBT"
    b"qBNtB9d3cPVbdTxB9HcN6AYRILkrmbaAPU5pgqxWCb5fouZXekuWz0uv4n2jJmAW3/8Rz2DfHZTaZ7LrnqezFdl2Njoc70NY"
    b"/YWKAAD/iHEvD88cv/zB97vB82Sr6s7qBe5pJAb28Ux/X3wmNRvRcDLE0XzkBcdV3tvKggtL8lfKgkGdvwlktb4+VTeUA59M"
    b"dWMROj6xgLqlq07CU+6fOMkI2Gxtk4ipjCkaHgC6ybbMBo2qdLdA31vPkgezxfG2rQ7IvETxUX9YYxnCr1tnv6kSlvzxnDvT"
    b"0n/EDHRc0TQGwhJe2memaB4cz/UsOqU5x6pqpV5TUh8TOidiwRrKxLVDYbsW+QIpGcXqLj1VQ+zaRERwy3NQYPgcEYImyrxi"
    b"OrKt+s+GLcvPasWUQhm7UGj1G/awlItiHLUY2E2eGNv/RYXnekdbY/lEGc0D1UckhWDyvq/VYuIWS8L6p8CQyK42Ko9Pgr03"
    b"dgCjH652vVBGuzs+3S4IYFfjaBPdJBAY1Z98rOa4LYqHkzexxv4cGja4MGUDdfDmyvc4mUFiUDHkmxvL7lhNKP3LPO+ONiKD"
    b"GH3UM0GqCw5pVxSsa+FrMG5twQ0rQKjxv7x4H4eSeR1EDAjVeZk4X7DPanrkAbZftxMxh40MqSTZCcQRnbpgb0v05PHXECM4"
    b"Wap6m+zDZHxZWdEsURtnROnRfxPDkf/rqSMJen3OTs5LYTGnp48pgcPAWViJDnfdWsJc2bEM0rVfj0lgc5FzcqdReBRLM6V0"
    b"fgTTPdV07uGjAWiyuuN+A6Z6xpxv87E3ff4YgmiBezg13IroFP0MoPNvmqLs2Axc+N67jMvp9P9RFYjGbZB0LZxWjB85p7Id"
    b"cmllUug5DWnuMHnVj/fdFAYoTwWfjXDeeogWJUhQ0CN7Xr3O37SauqOrVm59feNlEp8C4+u+qNeK4ihpHMeZXowq8G5BnBF3"
    b"Rv0n/XTP5IRsxEoxv+ad3VRL2L8PTgOEWyALvCF4rioL8eMrsDaDCmnBSuPZULmIdXVdR751/VuTvBeFIqYzYFLw1Nbqo81n"
    b"06FS6BIFmpuuZUZITL57XXg+HGBDWMwWhzz8ab0pWEr3cqDoofsCCD5zAFDysC/CWDs7O9roLSeTlsqqv5Q7NiZTTeilsbI1"
    b"5rAh7EHoWsWvRR097ZK3O3j1zqz8kc0afHIIrhw8QgE8kMaAot5mmyMxSY9r9V5QI1KC5HkeGEDHOsoqMdfpGlMYpRA2dfpF"
    b"bcihfjVRafh6WCsgEG09Za97lV6LMgx0SX3e6YSQKOLb4IKV+AkILBC4e9VbgMv202L1nURoudbud3DBTgyjSiaySLn/uC4d"
    b"qtM6cHLh+abWsrTSNyEX/xUmVtoTMfYaHCrgnyMWfwoQPDgb5CNrP+JSt1RnQd3pzwViHia3whpf+DHsKhhXtj0QGiof6Z2W"
    b"nCYeKDjcf+6esiB/wf3134axzkDMxkRkBI6yd6H3yuetTq/Mr3OBDPZTWxebnCYTsUsUW4bIOmMqrQ6CQNR1a9+M7cq7ll2r"
    b"Z+S6bJ91urExVx9us7GMNsezE4cE/WqqPnlDBDCgvtDa4cJRxf0rfTukZkhvXhQWT3h9FQ8afPHSI55jEIvVfomQKntw0IKz"
    b"hoiRREdOzhGsZEQ6ztkYkBXovYFqQ8AAsxbP30EwDKsMHljB0up29uvg/+KbZjvK4yOYgQFN/f/LS9HwKNmawzTBaoOI6JvV"
    b"/16FHwg/T8ck2D7jVfG8hjSDIlnFw+p/z4AgWVzEJXGwEZnCwI2giOTgPkZrO0Fp/4R0DN0MNlO1E9t7Gj1HE0WCDRRkTuEg"
    b"hwewW3bpPBFqlk6/1nTJ0C71P3chjEN4G8uGokh2q2ZHjsmPTgqs9ZkUCvnjzXxCBohUEIRdW/4PsLW5uXcEDP4JmR9NkHG9"
    b"sPrz/PTaoa6SmHGf+pvpPA7l1yXbj7lVDmMKc/dCAg9zsbHM1qE7X9W7lXqVhRY8D4an5orvemqYII+R7ilxRy8eZRjJQdwJ"
    b"6X41k/mIvXcipoPIRdP3Hnsd4ovlWIQwv7wdZCVOLmrNEE0jFNBFzP4fGiVnmfMbkqSGlGFY7rIiOeF23gaH2TKA/pWiPgf7"
    b"KjuigJquNqZRFU3ejRCuviOiEvoY0uLLIYyIfEVTan02FWJEgfbqRG0TAeBOmcJBjvYXWfMdiNx8ctrkqQJ+DTbrR4lJkUd0"
    b"OVJMLqt/T3ccnsyCReXeKKf+EKcJDzyhE/es5dwNAnHfWZEUUcfr77xDySUA0txcUCwvnNMWvXQoXDOhL6amvjFnMba+jeIW"
    b"P41x7N/FzeGQMYKXHOJnGsF4rX6ls6EFFJKin7s8VeT9wGOB7O4rjwuaWiB1AqIaJ3c9lN2N+sUrLWcHON1sp6vQLd0ZuFWP"
    b"xzsKoKJrM1IfSyeiVUz6UdOlaXK0mKxjUPLHNBwbBBPixLtLv2C2AqAKg53/myacwPgu/KlU8shc2Bw33Zod3eRQMRY2lRM8"
    b"lhKabsISSWslGNgagG3IhLbjHrR5irYg6cMqXqnKdHLzEuQlxKCwwzYTuNhkubt4+88JMLaGcjqVg/1dyJ1QLb3F51ZLwGyr"
    b"X/nBzmJrUa8s/z7s5L/cfYkcdTDA84jF25EkXmF6BujKWnVEiYQAVP+7bM6MjT2A8FMXgKHWmMeRGt1EDnXUWo4DR/nNSAJA"
    b"hzsgQUl6vC1MEtoGLX3OPQv4rpgXwUnIebEUxr1EB9aqiTXTHbVL26IEqs+SpZT0kXblg13LyJ2mU6U78MKkdA54IXtMtfxt"
    b"AInpGreaMe4KgHLpXS8lw5/U46jxjYSJSkAHQjeQbO+Ct5kDqad+A16e1t4VTxXvA1nBpw5h7P+5obpE4UCMzLS8+XRMegTP"
    b"h7WiUAsFo9oQQGVeWd1XhYfNjAO32s5La3xOMLVbFovcpoZ385FwhmXr63+6k00H3vZb0gXatCSTIHR6m09zJbhNqTeyy9ws"
    b"xu6Go9btpuqE7n9V5HYwhZCDEsGbvUSZAB7RcmQdNLQETSHhEhAie+kPUGnLSL5PvwJwkUwyZBzdM5F30dkltm2hUclvow1i"
    b"5tKfFgWXZ8YbNZj3eS55AOi1UQLfQq8Ncf7gWw3KcgXBvu/kaILUUVFdIU0T7yUYpQCi9X98WML1hycxdj8ZDSUckkEMkgAt"
    b"S81FdXGhEPpTt1S2E+6zTCHmZVB+bqSOCwf/9+PKVtHt6S6g62QhFQoyfPxmmw4yJMeRPZf1ChJHC+BfgxIWW5/sU8xgb49y"
    b"KGYl3efVus+Q0IYLRb82dIzUCqDjAp837fZM1zoJeA+LsXrEPsaRkn62p9kaGtY0r/eY361t3h2RJwkfH2zRlJNCsupd5Kpu"
    b"Oja5TdgKS2QWoePoiNRAbOD35oCRtzJNHqVIvwSJs5aMIPgGdoxoZxb43mH5NTpffrz64O3wwpYpCXz7do0AVVeoGSe6xsyn"
    b"s3OvVIICyp6JuZEUMprhAMekgUO+OAD5GSs+GIUetI5B06pKgjBwbr8Ov3fK7sEuv2tJw+GTo9ey9NmpJ9pbOifYjVkI1P06"
    b"9xitJEbuOaGf9HnwErtPvMIK3qo0Uf71/1ylZgx5iOcjNJD7DcgmsLw6A+UNmSxxP6ErbXbmz80OAy/CZycIIBn5DKRrgKGu"
    b"HTfL4KTpCw+rPHnIOp+o5zrRAVScALfY8tODmOSAABchY8T0QMSeWdiBrVf4yQHE9vuCnxSUIDHq4qPMfcPZtwbefsuM29jU"
    b"ZcdusmMUZuLQv2p4ZUIhJ9dHKJbdZRgSXOK24/+GYjC5DluCb2ruwF2CIur0emnSeD3MO6utIysqdzjDBCEfbu9p/82zkchz"
    b"YpeRYroCXibpyAG0TYLdDlOVG0InQ4jEaOl5+AnrrTz3UIy2N29sUf4M9QamuEZQAofOv3/kV4bzHj1U8MAC0kAx0nYbxYY3"
    b"UmBe3cf0D9HmHq1yfOT7lgkNYl6cj8FSBHjK6MPLRW1co6+XNf9yIgvByOuT27Cr+W6/0vACq3o+OP+EiXhdLTkW3Vi836BP"
    b"GddNv8pn7DkERLvedmTg0OM3M3aWh9IK8gVvAgcaXKUUMNAaQjZRtIc7mzEMtXwj58Qx2uGRMl0mPWg9LuKT1pfm9PRmNC1a"
    b"eyrYDFWzQGI7yphpC/QwFg3jP4ld9X9YGeeiDvxycX82Cm01smxXBd97aJJlOj4oUU6AGf39BE20cuLfVdvl2z9GyD4D7Rlv"
    b"UvJKUS2mIqHELsSBB0GTBbKEiQlw001BWy0s1kiYwNczmVgpme/3Y1DXfR+hz712hSYv03W+cY9M2HXjnA1tEUPg6cfN9kP4"
    b"vFMIf6RVY9Iez5oXY/5ByuXeCIybjJGYKkAnIuROwHQVISpYZSRG4IkB+J+VEUSQIUVsbCspyxTFRH9xV2jhlFogikqCufAE"
    b"kwOvpnLXJ7ewCFH5/VVqNZ309eL7Te00KzkRt4zG0ScotcclIlSjqxnd4/tlWBh8M0HD1y9UgNt4FWp8u/hsdocCgXuD+CWD"
    b"CwZFqfexQS6My2ibxE8JxcfOsWtCPeQnOgsSZXH6IqvaI0aghoxFM6fxDnsjWyFUS5YH+trY8guui+wslustiUzHRtL+x0FR"
    b"sZW8hrC2XHUrQ4wRFsiiANwDO3Dt3R3SanYB0XpRgBnxDfdQPiF6js4uDbLJeYBqpjmicwid+Q0UHkRRHwBrVUaFi5IG5fRi"
    b"agLIeUb/uTNIFOTJkF+zzP9bqbuvFkdkantfSe9Da2m/Pbiw0TBcVa6KoOijbOLeaXgjilrtRwCtqp4K3XrzbwC0M7k1Cdq+"
    b"h41oHbVhGsLPHS+XkR/B6Tmbl9auIM66bDgwskXEw+pAPlcBA8Cqlf38ddwDVKcx16JvL4Nsu+zehBgRYbcETDy/Goe8vdd3"
    b"XlUttt7p+k2xIkYVZ8e/WdTdw6Ai7Nm0wwDM4t+sfxacUmGb5pf5jAjJgm5jMEyC27YEDQSX60BDkydSlSY7/6f/vlwXB+xN"
    b"l2SSWFBLO65NkR+HtK11vSxXoERcA+PV8+1a433+lmbqkFxpk8BWIU5nSrVUTB55DUyfPakqWrAH0/ygDqTPEpM/U6EYWi42"
    b"SvKZdXOZeI/ieQDkorkT1JBCMUXVYR15cZfXMSQO40SgSp+jLebhqb66MKUnEkWpR7V9ERNQSB/1nD1su4BuVjLZG5Ox6hTf"
    b"cZrwsHtOcXTUMvsqDN5zR8Wy7RLnCs4uGBlOLRulqOifwhhwg9eere/6cmuZogwxYcCEvU333koR5y8if2loGZH3oKE6OwAj"
    b"kb0Vu0sMAMqNyryxSvq6DlcrGE2olte+iC56ZKID7dotTiZQ80EscCUsB9uwAdmle8zofs4Ze9pIaqFiI6jxq+CUxzdLBzGy"
    b"RtS+5IjWqnkWBr6JlanzfohegE/5RpdTZBx7N/bqBHsAiJ7m4oDBmdkwXKmd0VY4xRTDrQ5MefMVDLCjSlbkULOTmMv7UpyI"
    b"m9ilbOGVqsYm+wI2tVoLZ5tfVaP+6MMPHL6NqmPMIWDpENonZAfkpF2klaFcbvJ1RMjxguLFiE6pby3vJPVv5B1MqVgt5YJo"
    b"zXpoJREZDl57BmF1FixZwlZ3UKWa04z9FmSerj9K6YESbqBPOBuOKzGLErJfuu1/xm90ste9FsBejnFxmoY4HtoZeKNfI8YF"
    b"GRKaDNLTBB0UqCk/yMersIWhihEfGhEJSMbW7EMWBol2rCSbobogSQOm36rU8PZtdiOy88rCipOw04oTJBsndHgo5e+C0bt1"
    b"LPA9gO8h9v4xkBh9VK9c+ueo9u2KYjBewYNQ3tLNYgMqZmWXcVeYXfnjH+d+LSeXWgUS0dYH81rxfqX4IeGilBbOHIWOy7Gq"
    b"IkwKqgHPhJGXi++Im7g+bQ3gRcrSYsXGRo+eCvjkXANT2CJ6qLHzt4ZjaEEQTb186YUYGN07f23+EUALtjgmc2ewLv/CUZ7O"
    b"5ZOsSv7Rkicazh4/xAMwJd7S3PqoZ8m7W1g49qWYrx3DxmwtLvozfjqoPXIYw4nw2QU0sACLr+5ixc294Gyjyw+xwDUTb0JI"
    b"TS3N8Ip8+A9U6xhOkIrKKVULg+0tgnwgqX3sxLPddU09beIumu7Cn5HZS6CfVFozoULLo2FNDDCQrjU+NJ3g0Fozwo1kSYgz"
    b"fQbUTkvTOHOZqB3FwZJBBHsGGIxRkJ9gOW1nPqQs1PUHoVz+JPNx/DU13kiRtgmKe+D9Fbl9xPbpDI/BVx3PQDDmOJbZf2Iv"
    b"yfDtAMPiUg3hQjYR3T6oC1tLmA92C3uHc27WNK142i0Jqi1oOOVCWxlHL0oxx3nw3KahDoOnMGVQl840+1L8bywtALcvZuWR"
    b"4/ECHsS8HwDsk+mUOExWhWTJ7BJTsbD8rgW98uyynUuNK88vCAXrxBxlr1yxvaFXzH1VRwb8BPId6zv32VuTbewAqzHM8UFE"
    b"/hegAwW+yYLzGok7rE+3ZEl31gYJTplyG4u/y3rI1mu0vqVAIryERb400xPerpZwhpAXnyOxApEfnL46LLlXVvZ3188Jl5oT"
    b"POQHs21QGAqJn9GHoUBxb1aLW8aFv/rrNhcINoYDklPaSrtGgdWtHOd4LjSzJ9AlRxPGbOUCtzZpmX5jvXf/9RwsaMLMD56G"
    b"Qg6L46diH8xulL5u/OS40jDti4VsZBWIXnXq79mYCTr/OyBQLWfKY0jHteE9PzLKTQmlHlq5VlUt18ZbYlbN1qO9IGuuOYOO"
    b"94s6eJoUHRx3Of3i2JWamWX9AhcioNv2BZzMGjXYMIGKpVv0O0umN/5zl21bNG1Xou3R4KPkQqs4rOyga0V6fE/CvBIVo6L8"
    b"Es1ECAjAtmscL2k0rDOMKO1PgedARMoC89D9zqRJWqoEUN96TguNgLhlK59zbCI62kIYNo8+DyFk10VyndzMNIj8LQ2kPq/d"
    b"LoCA8ktkTaJvm6YzPAnDeJRtaIZJ2rJ1E+Ky8EBHxytYufcln2OBQLrEYcxY2sckQbN3y8PACpB9zmZmy/pr4bpei5kyLO59"
    b"OPU97Tl8Q5HnuSyt1RzJRXVRlopF7VsMvJu0aqSGDdOIGDruqhtcc9rILaX+RTUKUkYVfjBeLj91h8v66LsFJDpSW0Mg4eHf"
    b"CaHzUN87nZagL0h6GICdqhzk+MCUuyD/eucXCX1Zy0/CDG0I/dK+MaC4bsk9gRo59YF6l/QSvkfaaFtc+x29h5KakHoNshT8"
    b"9LnOnmdQFY795gl9o3lYU9psDLrl6KQf0KAXaUelfB43ho9Gx8hTZSTz5TyJ/UShAA6s+k6bg/HTKwSEF2t7R1MnQp8T72Gq"
    b"k0e6NJF1RRXBfP7LH5tovWvwEl09dTiwK3atkySyPhP0+29Fn1wleyvTlz7bqs0HGbsOPkBfonX9ZCOgHRM1DCa24yn85mYp"
    b"ygMNGQVEY88d7dfpLGHXgbIZHueC3ng2lKQTRodM1nDd8XDytzN8vY01YstHB+iMx850JVwGMQWJnrkorsTFTJnDuS6XEPWI"
    b"vY5o6Hco1RJocPzeqOwhU79VXwkRWl9v0eTR26M13CvXAP31laxoL7EIgx+8FclTtAkI323WFk1rq4viAY4BP7puP8Tlyd9k"
    b"XX4sBZK7gA9Mlu3GNzHjWkHAemkp7AA+i321WtL6Oxgy8EW/LPIQCRbZFLSL+Ewz+XUu6u1eVSRg4KLcmrT0I0hIMNBE65CJ"
    b"P17g8AWfLdEhPYhJNaZlstsRn9+lTc1xzWK9TjzIssF51QAReh1pdZCPkQfjG53T1pVzrkfiGGnctje5fTzAc2hOraa/5O57"
    b"W/mi7/elPUUp/8RfX+om+mdM8tvVz0Se3XYDcKjATz1a3txIQbCcCXhg+gNaucf/aWouxSouDwScRrPINS5DySUgWmx6S+3G"
    b"lUVPiq3b2t7S/fzb+4b+rso1Ilx/sAbVplAXRJeLYpBec9lFwBJoxjitZpMWdFTa+QKbs1LHPh/y99SsvOet+c1hE0Db+MlR"
    b"dLn+PE38YtBb+4ZS8L4JvYFOKfAB0O7VmGGTz4gjW0pvw/3GYRVDhcg4dRB8i38I50Z4hNqsm00X/P6m6W7Zo8xQ9k0BNHbB"
    b"xeT4VD16qYOcA9RQT4cKNkz/WD01+ySWqePYIL7JGOk+rv9uw5Bky31UpikPAg24FPY0FQswIPQ9Ugq4+1pkymz7ZExEdwLS"
    b"2MvBYsklvxozjGtX0L7Q9K4+0tU/Gd9Bq0j16C2xjzjWFy3PxCu9tl9/BDw2wEZCnx3+zMBBtRNPMGCzVwsJP/dC1SG7jEZe"
    b"VxBzfyitWsjNfc49RvZ2Yin3e7bwVxs73FDcRshsrqTCY12pXdMsyhwTXkuj/mFq6GFXuVInlcHQkkPmLA6cb7aVy7+LDtod"
    b"L4tWYqXk1XFQLZQp1+P3ApW3MyVNPj/UHf/RaXuAwFd8Tlj3PMxopA83db5f5ZQIDaE9uOGR5KuhcNtJUxQykb9G9jWclyjE"
    b"t5wGLp/5Iwvc/V4jQtwl6mEkTE3ti7xbuBQHWZSrgfocGVvKy1n/jiWjC7zUYA0k2o4crQGPFFspyhVEBlvAA2aQDjFdbwDI"
    b"9MDzr//yAmgIhs3qkIxy10D/REaU6HW8IW1jpRCvszKPkb+VKhtDdjUatNoepM06xxt9HSHr3n39sH0d7T8U39oL3oLFMaif"
    b"MKxsGvyY9TfK5VvrBdQW/BMbKfvVBmGbCCqnZWQ87a9WJKoXjsoZQXzexDxniwL8mIwHXKppmb0wQsHE79GhuN2+PbfnBXlm"
    b"PJILibhYROGfEHYjn7nT7CLvLbcb+wp+s4rGAym66hsMo5x7+3gL+tpjIq5sKPeFEPJi7s7Gh+4dNPlu6xasxb4v6QXg0w9O"
    b"W9AW+vbXGPbP4udYlrQxctd+JxXmkHP/4buVIy1hIJLzb5Tu3g0K+ofDNDWP9u88KZ50CbOiTdFTzvI969/BMSQqMb8IyZpi"
    b"LwJzfsCrpPjur3AdCnWSWlgQPU9Jb8EkapNgXtpqviJF8xM02YPpdoFRbpDwFoJXAtXElOMWZI+kH89psIYmsNZFGPVgvLfS"
    b"OAoNTaZ77O4c4t6NjmQM30Q0S2XNHe3Go9z0V6P59fY8tYsHKGBp5B5nA0yXK3ipuxYuBbh2BTtiGGPsO7ZrN1+wlK3+ACnK"
    b"EPG9Gx2orFMACWYn2qOmqPPvME37DoMM4BtsGOAMAYE81zfnJ5oPow+0eBvp7d050FNTL0Z4gfIPkglB3eFaFnfWZJINyPtM"
    b"EN/g4f4ii1gB9219BHL8lcz4tH0mn6qq8McJ6jLWaBNOut87Ifr7VNA9APSuXIbDYg4er0kxGMOtRJADHHbTiFKBcjg2/ekH"
    b"rr3dm2+CZjvSkMFk7TmxThsVy76M1z1+yrj/2GjXFobi1jdRO35rpDpXJK86MUruRsxb8h5tilPHdi6GrjiNbx79tGJEnxq6"
    b"aIqFq3n57hYF0tbq17KFvWGu2qrtOYJsQH8/r212qpro2cRZNVQ4woDV4Ox85zwHvjSrd2b4nbHmwzcDv58ikfiyl6n6Qo+G"
    b"bsdJzkWoqZWL+wgMRDynlkRrLFBkax4OvcX92SykTwepqtDi3+tAS+vaokzCSoGE26k1PYDAAw9caF+FF7scBzQBRTAXeO3i"
    b"na/2htHrZyxKSbElM/a9Q6GqKah+26HBheDZ3IrvxOYg4Va5nSpLioBI4pY4mKYN6Zi3TWIDrR1OHz6GeZvGQXLKVIdG6Jwx"
    b"uK4JtwtP7nsw+MrQms1aTNq9QQ1hbfNsTvPE3+Hx0BlfHLH2TyKLm/512liMO35hBzUajalpkrcBCn+eX6WlDvvkBOOEmCvJ"
    b"wr+a35jJCLzRgFYR83py1I9oZZFNf57J0BUL088MGHzV7CiwZ7hJ8ujecEJYL3+v5Tg0wRQ9c8xyYlqve/UtuwyxwQRxVzrz"
    b"ULE+mhgSOvBbFkaumGIvcPASXyvUjnB/qXqhVY9lgDQDCgYdjpbZ3NRnKgLOQ9y/x+i0IB3Mvd/btgz7fs3R1oNN5wyobQYZ"
    b"vbp1mFpK4rdZPfnrDmjqvnHNf33u72Ke69E3142HwaQ6mAZORR/fUzw2Qo2CPlfG64wlvSe88Mc3M2AT8IRTPN58eQhKZ9r0"
    b"043BVn/pSXRtYks4+bPFvIvVoAdSBbFRIE4ksVW+OhgNDOB6TRGSWz4LxAiiZTVPQ/dhK+zEugM6cljomajFVyRDrL02PkxF"
    b"/mJb++EzNTlTrB6PADRDII7IuTawwB2C4/23no81aRLUqw0VSYjZM8ZThb7dMxqQkQ7QUIZk7B4F8hcdPT6tVTBvEBIktgo+"
    b"w2yWFzz7NchGWgJJ6og7E41v/sTUusQhT2GMRSoi502MI4AuF/XalGzWpUlylBu2ezenL+gl+ItOxiIIyF00eXK6g+F8cn0P"
    b"iQieG9ClUNp/x1MYOuWVhyeCdtntso/fGSSoWr34wJjKJfcgXdfigTqP/kzdCKKrFnwsWoplvAezebkbT2TKnb5cyuMvNz8b"
    b"NFtW104zqU4ZmZg4mzeW+hQOZgRisftR+eSb+OwBG/UReJo5yY1OGi9ge3XvaQlEkauJyM/Oe2C7E5fJg1eDtEyUqoTt3ZQa"
    b"ZGB5RTQMJQ//otzb8PpOotwVQe5ZuZgTTvl48uy2JdwptqVjGpIJe4Ywvzc9/vbc711bKuSz5JZuK2KGB/SxwCWwVVVrCCq8"
    b"qbUgG5M6NP6PJwVM/KbgQDyhyMOGlMElmjRNyYDM5+EkeqtDzDR6Bg21Qg2fQQKlbo3zbtKOkfduaHw67o9TccH2FCgrs/wr"
    b"gGkNrdF1v/v3RWJ+rYzJV5C9OofmN166vYyzGPkEMqzBmIflwUD0ul31UKKsw+guDrs5bW0+JWdQKeU+FGMlNa6/oN3VXCxJ"
    b"is4mnWFt5gMet7HOF5/z9hGWWG+YiXTHlbfYWT0isdff97zVRtxH0RptG4D6i81wooPl2PEHUlSNH7MfgP9tTu/7WYJ3jL0d"
    b"awXcohtb4U7aJ0JMTntLfQ6TYy/hTixW9ABUDwkf/jBStCel9hY1sfKQw/SIRtu2LQjE6Wc5AQ8nB2Cvx9BMHCZjD1hDLnhB"
    b"yKY7sg/5dvFo61Fg1PsI6dD6Ea+34ca9ETNcVyYKT6/AxB4STFlcW5AXLrpN39CNfAHoD/T/aHuTbgPC33fyiQd64+32P37L"
    b"Uo6stUDXXDW7rmA61OszeM7b3/pod305X05c8Ibi0HSDaoVnNwk9cuuum5Oebew5f950Mru1ZpqvICUGLOYXYt9P4sSM6tAr"
    b"HJKbf8oTwq40B2pvbbniguZyEe/Jr4sVyjgD/soYtltJuiarzvB01lOpjpcSOZcYUmGytaea0F8J/yNQZVc30pMKEg6nvzao"
    b"kAh9dX9wkwppLHYO/Jnwf0bUsJIaXAN9crRYUxZsPimgndRVU717LfLFl2FDnfSTJs883XKuvtFflv54f3ySxTdAJZrcO8s+"
    b"/+prelKgmMn6ivqlqs3jc4WXjZknQ3dwDFslGThvyaTNfoXb43+PiBqctamo76PRSMqQIjO3nJYBFN7wyMjFhcxSDwgvoGU4"
    b"SQfmClHSxjv1iOkNOrHCIOyW4I7sJQg1ruv70dbFTHBb0ugY4joTGFuhORRvyg0a4J7Asjwv+1g5Po08wKWcOZgqN/DmQ0dc"
    b"AMuAcyDLnXtLjKn4o/FEQt85MUfFCTfIsBDTUYh03iykW8Q5W3ElgkXIYPVdtP8BFxLadXaki8CQScaQj9pzPa0IbcQyMmtv"
    b"g2wgKcHc4WpT45wF/ijEpFwQzKrGQQaDEGEiNDEtROnFAsEFTBdBtIsIllVZwI62kgWM5/qxQcLbCjMCjXRWrAbBCfx5EOOi"
    b"XesxXN23rBCHjLHa24iovT0lWFIy30zEog3QwtaT/uYMNKlqC6yQGfbmMOmRyNSbWKrANkQx8YntByagHYv1cCHapGvwpb20"
    b"PxgjW8Ii2zLqo5i7jTH6f/iPrfGd4+jId488u3OcYf8bi5lW+rv3XpYQ33JiomNEOmjhPIkZ3S2/Jcuvd3QCT5eAyArWtyUW"
    b"QVMNeldBSgG3OTqKuX9XOd6hmL9KiqvFsxNTdvs3Q56CCcnB09jYd6Jrr/GieFxAq1APj24fPjOByLXcwUBuXDto55r1YegM"
    b"6orCpgXsD6jkVeAfFNu8dx8GMjoVMbRcHJ0w+5oJmPcm5ttjBE23JVUGer9aR5LdMHK1fhpkXmJsF8x1QUeQDm1G6uS1KUUP"
    b"in5WfaAZpNxfE5WGLxa2DBkAa/a9fp4+ST9q9cO4olt2LwrYywAQbw+EMGoch+HkAxaTp3wI11KYkj8VJEyoEgIUunw/8SQu"
    b"17pxzkiY0JJim9MvPvfKausf8vp3xel9ddCoeVThkCLO67QQuVRpg9VEgdl4jLkxeXTsxI5gM1xFlSEm+vPA8EZIPtQaEW1T"
    b"mH/cI22xxCuxQJlUgeOHV4Jhej7EuaLW7Jwi9qJTwBTWrNhlh8/r7BPAsa2s0GAalzbXZGjUv4oz/VzB+oPZEPno/hrHPjzY"
    b"ClVhFDvVGWNRmqbjPhMLW64we0yJCtKGkRTCvOf2tAF058nimYbpL1vPQaB1uKcCzwXSYoZ6kKwR7aXGJOxMQYJVJhFQVXNJ"
    b"O8dQiqlUckKS3X17WLfjJWPZujUpTlofCzYuDXSaA48WkBHvmw0wbsmgUx+t7/+tHVZbXEGYDAuDnrChfz1ggSTIB7pYEn/d"
    b"v6yPnmDtVjTFC8jI1AhJVAphgs0Q22Xkq13dhtXiRfKofu2thEFoPCkjxGXH8RTb+0L10BPMrBXTORdSEMblGfJxioljas/y"
    b"AvcaTIs3IPt4Dv88n+A+Sh50KVJyCuL542Lo+Xv3qgdWk8VJVdaf8PnAfqKcxXlBxuG+kwh3s2pyIKsgw+0SvPw7fmgIh+Pd"
    b"2d2v1q8YfIt/fmKcKmK8OAzr+At4CM3g69fgNIakzLJh/Xqh1Vyf/O75HAt51qeWeid/torZRZJI4oha1fE/+dFSGlBWER3g"
    b"YpY8FLbIF9+YPzSYjgogMY5QPGo3YRjX1NtDytrwb8Ex9ldU8BBGemY1EoQf7/bqkpgC/JxlYV7dWVF9QARzM7jUY+GcT8ss"
    b"LSHRJYc4nDSz6tS5wO7idxE4obZ28Yc5Sy5uko0P0pNN790rf9oFHSjWpmYWNCKodT+eiVKbT+vL18A+gloJLJ5uzzyYB1aE"
    b"dToi+yaNtWynin6/mCoeyTgn2DO39KH7/eedCiuuBzmC5Y0Q4+EfHyp4rslSCf/mvJeCueGWO4f8zSeWrIUTeKjJZk4wlIVZ"
    b"dZRX43LOjZGjDgjFDDZUdi5/ogea/lrgof0aetobA9wgMK6HXNC0vb208oeNcAsA4DbCxZBN0u7ciKuhcwV5DQu4+vegzsTu"
    b"2MeAteINmRlNqhiPdvTloD9MkgfzfnXm7C0iNO5eSEsFLdgoIhc7O7pCbYHSPWq42bWJA56YBuTRXTrujMkc30WivbEyBvjR"
    b"0UYI1+B2Pkm65rrAruQ8xrA0x7FsyuWUD9zH6kLmDtba32ES0WqFTiB17MrGrJtCeemia3Tq6tfZtvCrUl4+r/dxBWF2e8d3"
    b"72XawtpbvQyU3Ll5vP6JucyJCwO5Jihz5hMf9SJ3YaGKj7YbP4YWWE6TOmedV4DT0otA9F+XQ+ehqzJEhObi1zGNMa0uE5pp"
    b"/pC2k/XCdiyc8FDn/R2lUuzoGvlqNQIsBdYVtbNY62fnZZuLOO4CYuIYPo1Gg6268jhcD9CoSOw9mmVUgzqsLgaMzjEGdjx0"
    b"GrZV1M4+LkPabgNd5QFLeFoOI7uOB5tUV9PijnuDqJLHJ0FmXUcreaEiVQF8d/9Zx1gbuGg0zeHUneTzeVhXqwb8KyFiCESF"
    b"Jhj9or31U8OMQZbFzwp7UdyawMp8QGRQVHwCMIepqEgtj7FGCq8dLOW1LrM9/Ccxvakype56LEKxKUKKshA2Ii9fvgLkPyBD"
    b"zmqFALj5FX/pWR/HD5R6OVxqQx6vKPqkCxeQnPLMom+jly7vKuFFJKRK1fErA0955fyBWK0oANILsZRMsy7dO5unRwWSQJwG"
    b"/bpZSvK/TRpX8SyTA18oeh5lWe0ypLMxA2k7JpWaz8Gv1jUoZ7iy3F5l/VTrTMLOf6kGIlsH9GXTRTcjBa/5u8yNS9Q60kxF"
    b"0QTNf8BExoFvXNK7aLg+W2r5luiWCvNyvYGdyIpPIB9kJH8XF+xXv6/8Ar9ayDcRi7hiSFDxuaLsqU7y/AndwEx9+w8W+sGT"
    b"VszOeD+OOQQ68vxhgRY1v8Zy/j55hpE96C5DCLVZp+IU3qu1+iBJqjKGAKGp78Yfl8go8RSk5r/j9SIslelm5gX1YhtHdadF"
    b"q4n5cBA5u/40txsuSS3AYrcd5yRD1kmVDVuq39hwFf/aWbdlfhJYBslk6JlStwKWCjUz8a2bUxQV/Cqw+fr+PbnCIZtq5enj"
    b"joOkDCYW5aFkqbkUoIq22EpWwXCzOcRCTNpk+owmCtPxqQONRuKko6Kku9xO4Ivq0PtUe6u4lrxwSTkm9KQ74zlLdr/VyCqG"
    b"DZqQedFyJMBZNm5byO7R/0ME/1dY8UapsMMN2vWk34mWueON1TkgBYtlTk7VQfNTLWzIBilnEpmM9fxT/C+F7eEEfyu+7x+c"
    b"RTZ+YIaazB0tMruAvXr7+JCCjHAQNveurCS+CWCnZc8KzeCKAc42EVAxjXt7paGQ6zY8+8vdzaP13XuLRAK3SzIeVAT+nWPj"
    b"6qfyDOoCBVZlISiczfD0KPCqEuR6HuS6dj6/DKJVhdmnPbVLNVFKCL2dlney0Nz/eHd6+NUvbOFZ/75IidZiLyAphNH6v1Oh"
    b"pCietFBUbIU8uwYdnWKdQkVxaOICpxQHuuRz9Ij3IhzYDuiADcoTvZbNTHBtzmqEp7MI6CEavfYYo8VyS8beQlhdU3JyTe2e"
    b"l5298sfNVR1MVXzFfZV74O8Qfi/D3Nscv5XohdiqnQQTl+Oi6u6h16oV0t2p29BiBF4+qhmlayZH3LNg/lNvK1Euef+EB/7q"
    b"PBrl0RnwYUnyKhy01plJJ9UryFtt72LvaEk6whqy1zWTVG97FSj9+lUFfx3vsoBfW7Hxr5C3EHsxfL4Psyd6AP2oIh5wF0Lo"
    b"9StK5BF8tm36Ygw2BeCsShdbbwj4In0WWX2URtH/uAsUb/f5f6rRXQczGQZOszNpWEZ1j01pSiL1vfqzO7+UoB3huOhdnG/4"
    b"57XDG2PwLXJZQRLmGGBuaS8eqNKbavQtZ2Jxg70axUdCRZ7GLjDfpF+AG7cAy0XVGQOXQWJde0Ucy/6uSRjsc+Aq9A5Z7e+N"
    b"DUR6oqELs58CYt8F4aW3m1g0+LBTDjuNImZw09pcBC0QxP2vCfq53yMbOgsqwbiF6GCapnNxYsIA8m8Ecbv55aTLjIctKlJ9"
    b"C8wxmTxD1RjOpJXlVo/SIKflLe6adtLUf6xN/omQ7ZjcmC38Qt9KEYlnDPluhbbHMfJn+9o3ra6L0M9FRFFAhUFUKzbniPUT"
    b"SIX6Cm7WYaKJLXmIaaEQg0kViy1WQOiWNieZLW4tJtWEcyNl/JmmL8ANBlAJ0oi5JiBNZMh5SOY+AKQXVTHn0fUHFV/x6Fo5"
    b"nyjEvF52WRE7irqDQrb2fOiiGGksEzUdc9yC7qCLv/XAw5sYOvIUeFXFgtcoyvXoKQzJ2w+0loX5OKVx2AUWK4f+hHhP0X8N"
    b"wcPKgJOKYZ+9sYhYDd0zPUnTZbGntB2AQ9X7/JrovT6qFwpVTYge4PbgmmtL0gOzAN8VB4FgwUq85u3NAdhm3b+noa4kBwff"
    b"fr72Hkf/iBD3XSytO77cmAVfNkewqqUWw0C7ciMph8JuuDaoRmaUySLvNOjazyKxiLkTRy+MGPZZ6kWOxKXm0dtY5C8I2hQj"
    b"jm2h83KAxiZpnF+Zl9pkWL/QSv+a7gjjpHMVSDUxu5Ul5dFnAgCB2mTal11ou3kX9vPafaJT5WH8hCL3mQphtGz69TlNHeUU"
    b"tazBWxy0ucrLZAFj1bcRWPF0QqOHzP5jHfqJJbft4AGcLq5SbR3Xu4sgQPtCj0T5zRwMVZGrBkFlTjxao4HSIx6DZAw6g7L4"
    b"WbsLE1vYrzyYODJRhmCQnfGjHuYwF0Ay73mFstF7to5xL18oydxquPloo95tNc72/vDXOrWUIowpg0NXskv2yWybbOpO8t+v"
    b"FcKCCLOuEGVJofHUEHX1ubj4MUOG2cIyazNap1EryZTVW0TlM/iGAhNzIje3SWYECbBG/8Ftu+nE9THjN70cLI5Jt4p/5jVi"
    b"eo9MkDpPKq30T4RlqYPuEfuUZZw4gKZyiI8nwqSvymydIjE8sXG+Z9YPRgyQJIeiYNzMDyLcnMHQyqXmd3tP8p1b3oGJsSYV"
    b"Ag5xuZEhJU4aWDG0BhtLkWsbLjvWhHzXApGelmrq+GEE4bktc6j+W/aR8gSWC1vpjKXW7OSJV9+bBYfxPUNvqbe/14y259Yz"
    b"emC3NUoX69TtH4elvQgRoN7/WXElbJP+W+eKpQ53M7izs+FJ4e6enwBTC0b1aXNMPSOGRKOSqoWhV4zQTw25z/xb4oDqdT0/"
    b"dCdVonCyq0QM/T4XJF/X4wR7Az0uojRkkR+zG8do3RObSIJd3tJgTwNptuTZF3YE6wBxZ7okzMiSRravC0SkXjH2ZK8NsO1Q"
    b"gp/zIhRpfT6rIK4iMoz0KvbIzHJZf9W3BTjTDKjdAEeY1wKBrT/ySNBr87fxMEgr+AxyB0q0kKbSwvfd7OSI82ePcVrAhQff"
    b"Ldfhm2IQU2f0QErRkFjnKew/DON9tT/uFU06wZEQtRVYUWtLcApepGzGk/R8i7qvlpt9TnEFFX6Zg+sSzQ6SpCESlJSS9xL0"
    b"4i8KqY0fw8+B1t2F2AQbfTIieJSMjmfFie+h1nUSVkCfctsPRbX+j1iZ5ZIniJJp4tuS+nC4qmk058UEZ71TWzfLvej/os7T"
    b"iCnI334/r7NV/wWY/uXeNzfULpqkddjSnCdSiSjOcwJxgwzw27q3wHIU8wlju/Ivru00j9EDAZtQMPvFLQ55SWw5+K0Vh0yu"
    b"oEeptszqtrdqoPKX3fR72SYekIaG3nbIYbrWJ3nMBQZ7XyPqvW2f4C+KwIceVdLHDA1BytzQUiot4YmzCwAudKlnLHKtNO1h"
    b"hq4MC3XlfULDjeVXaIvtocluv0RY4CWFkNGRdZrEmt5B7MS62uefEhUsZbvPJHyDw2fZhg1/AAwFXy5Yk9AufHgpdXe9pPKg"
    b"VlyI3hF7EzcL5wwMl2DXIj41Z/W6DhNaHC4mc49Cr3oxufhRnZHmVG2FWvzcmtfSYsS6G0Qf/gNK+wR2gg2uKgZhrN54HDHN"
    b"9HtahAbl/YXoe+qFf8Mz4AJrF9rFWhFwT216oB9GbYY8+CbzjDVg4PXCWeiO1W4c8Ws/ejnD7jrJCHLMYMnbQx4W1JsVTiyq"
    b"sK0JuijhK5l/og2JUL0UEjcJCCOWXgsom+PW8aHQu+lwKGX/X9s1L++RNkPB9b8gUpDuoDiNEEKkn9Fu2yfswJGmFI2+EeyU"
    b"1BpcfJ87ze3tsLLWbrDuG8cwQqs4WOpsMT+krzh7A6p8MOcJT8aPy7pt3al1pz36b50hV1QkaaN/CaYN/pGQoMXQsNEevemk"
    b"hHGnBmLaRX7+nol+p0u0pbLJUDAHaAvONruOaCawSLX4omRITVjYoEj3+ykJseegCShEuXGTbc8aAEbaixYMj66++WKDSHpX"
    b"CaWJJYSYpASb3naWD3AROu76KZ8Qb2q/b0YWm5opIlOQ8abx2JJuBrQHDl6yaDeLP8s/VWc9eI+2MBnZ11/HHFRQPYY88WCz"
    b"05gYH4JlNVlTeX2zZokayAV+o8yZPTi6/c96LAhfmTwjsupbXFKk0cYyWYw7wHiCh/ZsFHEPAhR4w3I96/UwuKf0hVI7NOBF"
    b"iEwLnoWqdk38hDSZ2k/SIYGhirb/DYIWUU379k8ioXv9DPHnuwHHnEdjJgFDhKJ9xvBj2qOytnd/ARbZRbCwPG8gfHIGOl8A"
    b"v/HbsZu2eMnqV0ijSMLGKnGi37GCw6YHwqNL1Aw0n8XtGrJniDEzFIoQz4/iuVU1vkUCXjXovb48aALxWYO4BL8E3Wjuj7KU"
    b"MP4uacim8l6Tvlgbw3dMgME2GfGHdkAL3IDiG36wyA9mEiU5NeaU4O1fo32ta9iDHkFBC7+wHn/HtZLJQ8YZfJGTrY29g7mx"
    b"eoeAps5GNU9/B61eemCpl4vxE4j7jiKiJjTr1YN9y4UVDWnEiIdn7Z1IKxeKJfp/j8ct3AdXdnph+cgr8050xt0UgnEMeOBU"
    b"KCtJy6i15Dnri2zrHwfQ/DhlHAUdi67OG3N5xbA6nlyhf71IeHOEGhadWYHdi2rxi0cM/dDQLdUHlDLi/nbTDzSkx591ncnn"
    b"FR6GrjGNO2I0YhlT7d6QJsaLn/Hiq3p1FVdaxdJIcuW9TMkLv2tZWMcjtnqm83Q+pOxHkconceFrqtTFDABV8ip80fgmL3kh"
    b"dJEqE/ETSvYmtesQYqQPNfYA/jhgpeTWDQJ+G9AdT9vrnVZZqfBtQh4EP0sdj2eJtFMAYfpBPbLf79E5UawYSeiKqBpjqqZv"
    b"hJ5wB/VSx7n+mImMgkdr6F/TsY5Fh3OZxyhQ5/CsoyzXiI+jWS2OXAJo/1EhcomM8pOIxoe+IZ4l3k7xfS+D/CfBpgsJkI59"
    b"TmWJTnNeRTdIkFoTqF5ZxDpaOlbWZpj8zDMcxSidcQ8vwdT7NAOsXzBV70WZAX2xed24kJFqSztSb0GGQBxf6txWInc++dy4"
    b"iUMuILAKy3a0BkCWAyI9e/GXGTXoR73KrgjfA9AIID5gs9X9JjIngN3h2DvFZVOhl1yHncA6miTxYEQ52CSPEmRz5IgyGFcb"
    b"kq+GVqtszaMKVVnuAwl3WeHtESaYw+cGdQsuFakkNAU9zMGbr0OceDryDtbo8DQ/eyeNttqskOPWHTWrMKXj+U7YAXP+2BWv"
    b"LMcO0jjVtxBykIbP/1M8UZQbX/U+X/9omoMRtYS2bL0Kq/FkMj+Z2mC2RZNSYhgqQfDylIPShJDxEW74dPmcm0BwGOC7tgCf"
    b"3K2MVL6Zcm6P/Svo0R1GwTFahlBwy5GcZ1lWPoZTAhK3bAxw8NF+257oBYoKzsK7EQ6+YncqMhzYGyw8zywbqvq0VwAjB5JW"
    b"hd08mZmB1PUleOsMArzXzWjnu51xeJiybSoWiJKkCXTCmuFWwgS9SX0MHkR4H0DKN3m8ftjJfoPWLs3QVH3bFWNacHxWB+HV"
    b"wJ2fvO2jJDNNel8pEozGrVXqrRNVE27GceytgMK1RnZz9HbonZAh1lnAu3EpKeFYhhv768WRbIZaRgW6nj84qwQUm9LUHzIB"
    b"5VngAedXUspp/yvvNuyT8AOzUPUEYcuP/WML8GKyseUd/ck+6m3SBAB1DB057e1IYVgtRUb/za2A2yMzlZ0lVUJgBPV17QYb"
    b"qd0eBfrPzRWemP2WjXpv7vA0/bR4ekNvySGgGLHlHt4lILOuZZhw0pvabX2MIrUennEg68uJs92zcxgh1z8y7GrewiQdqC0m"
    b"oxRNmjDkfMk3vUtS+m4djlw6kDKELuE+uMug5VQKXkQ7MHeBxlvjKs2QLMDS0AwsKIb9J7H5o/eXk26qejLQdm6MqpeHJ80S"
    b"XYlabpGKzjgm0hUBX+pUtphiONCiPpsTy3mzsGShP9Xoai4HCPA05Ch273R07SkD/pAFNhdjFybIXnrFk4wq207xPLROT2fF"
    b"M7HPFrxO2pdCnCjo0oTScFTyTWyia+vsGqLGVk2cPiyukaO4VyqKlWyWnFCliVIyLXH1llNQMFYIFShVwwguKS1II0CNZW++"
    b"DMyk5Eigl/UNfL+9hUjyq+uccgBRtbRZbj7rL7nBqVSrukrZdZeOduIERAZZmbdGFNCckxUyhmuBc4xSogV3sFERZgKTpYqj"
    b"J4vSRduWDzLw48L69nKbtt4BzTspaXvLN68eSDqX+ODHa/iJjds9ilMO6IdHDjze1h1NOgNj/DL6NZpkhEr8QMol4PFpKcgR"
    b"khVLEZZFBt1RVK3L6kfWL//IdmAI4NbUsn9Io1GW59LOhAQAWoiBI3+PUCVLdxLTLrH5bG9aWFtvGcwUjlJIQrjFiQS19k0A"
    b"k08iSZG8ilpaN9J+icx+7Nr1u4gQAj1E7Mi9TzLJ9F8Du9YiIdL42QyegJ8wPuJ/YmcMzVXz9Pa5DEHfLOIaBUrwubt5iRtZ"
    b"FOwJk8QW9dV5aeEu8XmDtnyFoyIrZgdovBGdHnXKo2pnnB17+a20VDDV0JvFuu1iUu3UH7SBtNIQBEYACFmQmBXhXO6llrps"
    b"ut7MPBQbwDxGpNaFYFwOwuy5ILw9yxO2lOnxzzo8c//sikLf+wSsdEPEKhvq34NlteCgxCwIsFOR4LXYJB3MU7qXc9lUBEY6"
    b"xY2/plUH267XjxjmoXpqR6kRQ4Co5sU4B1ZKP1jeSHpqLZuzhB+sFu/reqE+ZpWjdgt1ZYJJpnxWLB9aIzXPUBEUtmW0+XDw"
    b"+KAOVGgHRPe30Pr2vMWSKEP/lmZCDS81aK53Han6Ay/fQV4r6i81hwUvakWMwD9aFghTBCtoIjjV8yBRifGH46TN7cHPMFc4"
    b"yWSi3P14Dgif/jG4P9uJUgUWUOeYP+aPtFHbDPpE/OO7iXyRK5V4spPVtMayJskVc623qMgMEs6HxGELiVmJjeFldCjKOKl1"
    b"YE45RKv4GWFJT5hD6cVQiQVFPKeKTnfZEqdrYDHk52VXXgngS8RujivK2vdZXjS0DP4SdqoYbj//6NY5swZYe2r2F8SX8UKF"
    b"66EoCZ6zcbsBx84/u6jYijJ7mcrkZny7RWokaHNeSnjHVuPpmJULJDUkBBcNWb5aZkTXFODf6xmcxKd1Ieojy4ic6HKqtr2W"
    b"/GbqWvfg0cqm9qjnpHirfjNgZp2KJq1TY2eet/NV5Fdam+Cjo4NWXj22dJWP+0hW6HFMAHA4sP7IWJiXwO2K5PMPl16E5BPB"
    b"uDGLeC5JaO9W5UuHAglfxbwdGISCOAxfshUNML1unpF9EsYcvc9wRf3dyvh9FIrZpOuGP3kd0d6J29cwbwCUEyB/l2Sh3Kqw"
    b"wLTjJjqRTJjpSRceBSP4VBFavAY99Dlp3/M4caRR5ot3FAf7SQxmr0c+dKCrMETLEc/9iylTmT9D9rgiI+0+1cesrWXxBCq8"
    b"haPzCqPE7IX5ccsPjR16uKwGj2oAyZoJfEtv2VCU/zcRQt6lutzqJ695yhkq4b+yxYfpaHo7hpmAOC5H4Nw5mlSjcq1afIVo"
    b"mUE+JqOh2kje2p4/oXTAFJACkhLTIkfLkNjGIAbbuhqVcBS2FJBB03VJDS+jVFaL7+Thj8XzEUtL4Fnw16gDTYZn5pFXpKIy"
    b"VG6EaoSicOC+jCVo2Yam5yp4TThqKsgO80BJFI/5o0fgsPXplxPa1lc6W7v4wV18kFssvZtFWrCGe0Vt9qgVf+kGZ25om2Qr"
    b"45F+1oSgN/OFQRc5MbXCudsaj9UlHUgtb7nHdpsCwgTCGJVRq70hM3vsVPRx0wyaCCxqSs0gGOY+7N7U7fiS1jmDisVMRe0P"
    b"ZawxrAznVSiOME+5+tTkQhldZQYfDr77bMBPzQVBvBq/OnUsYwuBavD9NCK88dcof0JdBusA94rSFLfhHkoYwtO8ZURDLK58"
    b"7N9d0VzX7rhkXPpppqLeVVg++TwnpUCYWhZMMfW2XM7lm4yq5/t3dLx6MoPXtfzuOUV+DR7XiFRKMkf1FlHbzR3Mff0JbkKn"
    b"0SK1NJxxCFKO4dcIe8C7rsTmbhi0NzmLkF2Gdn/IDxn3KK9XqdPBT5NUF4Y+iQywlZsWbV6Z0EevuIFfZOSd2S/7zXtmr7kt"
    b"d089hg84ysXr0Gwr8DX5eJo2yWv70rr2DuhjseoWfuY31JwKlPJsB9vHIkEcyXX+qfVWr4gBGOrKY0rvqDOUWL/C9AaToTR2"
    b"kgujH+UCa2+UaHKPmB7Vk4HJ3xZTw5BwV3plAI7LKjonje7WYpsFJaeseV5qwryYWAz1RswUfkVdYZNfMJhLd+ixZXSnCdql"
    b"VoXVCa129H1G/ce2diVXBDJsgJsioKNbz0XICL9T+J6mT9nQ+moEECrgr8qxv8yX8awS47QMqB+qxGv24lnEYv2o3jE8F8fL"
    b"IfD2HGD87+hWh3GFSvZHMFpFUtZT0IBZ0rK8IV8XrQIcTaTmrQEUP62UrrXqUic1sWsX5z0sJhc/Y7ONGnqOn9vH26CjRIfW"
    b"ckmpt6M/rZEgdLaDA4oX+jcA3yB7ls/LjYvMSrPZ6sFOkfo481aQy0wJxyOGklNOLcCKO9iXz7uqN78Irfc/qelvMSWwFhCD"
    b"miLvR4W7e9Ua6LA5iyTBEAQscKEeFH2SmE+cLKZBLfsuX5pbZ2uPLbJzfYVr0DzxZz1Th2cwtqITzc5yBdPT2fxgRmjb9g9I"
    b"yXXpLamIVYwLOWQt0V9f4KatNjC8DA9d+JQ/d8LAoCmVwexWPet7g/b2cQCCPZAnsxOvehL+u6cscfVJKwMxE9HWLKLTxiSi"
    b"Gg2uDGfxF/4zSKa61gx7j4QfgvpgdibblrAbjb8VrFN/fr3VzgEswQ71eyvjVIrnK6KaQOqjGSUKyL2QbAeM2ZpGRDNU5BRB"
    b"0ahRgf6ydmJeQLF23dplmsShxSpS5ThufiXj7jO6avLdlo87AQVbz0QhrpZHdwKBuaYfZveV2pe4ywHBGpVgxQ0hJVRNpyfh"
    b"rlOVoyaoIPS6n5pD91I6v151NJG0nK3JBN8BQDkNP/+UTBKKYKkc6WEYDWQZ8xueMAFwrQhuSTM/oq0wBrzi4m4dhlNelv+U"
    b"O1kCeZbIf83YyXvp6HBh0Wuw1fFB16k/YWB3vgEtS5GBfTkyzQS0njei9Q3GCEkB17c+5e8XTnmOJdUuP8U9GhEuGeXDGFJp"
    b"t5ZhF3rSLS2P54h5KFkqo/d4dbLbSuplQtoLjrwl3hzdXKz4BqGhPqZ9JKNyC7fbCXZCnAUD9Ow1WCB0Xskk7Iz/LrZtw0Xy"
    b"YokPrpzAD7lQfU7TXZ5rcSPmVA0IUoCVPHYqUTecjapFtCs2M2irdgtjMQyzl1oH7Q4p6gduDsD8rlIx6vbPBbUSGGAi5edR"
    b"pUsizMli43R0f7j266SkPtWpLvefbNke3p4V8lXIqKp456QUj5vRPojC3zBPyaidBNO/Sp/Q86k//JOsbf03xndZUqNrQSfX"
    b"TEMVPsbdYJMlUfp12m2AAvT8FtPmX/xvbC8RaY6ZptYJwnWAASJdOfgtv068GqgHovAD72zJhJS/ilpf8VSrlaMi8BPX1S+J"
    b"bFcuZn5kMQOF25G1nL/3Jf2HyjzXbVILdhSzyp++072VG4JPhh/lLzRon3GAORi20xRdczaPkHV0k0J5OJCJxwKCpo2IMaB1"
    b"p6le3YXzpaoSGNvkkf3o+XOXK9UjqDZxPrVaYVNf9Sp5Nm72NpMdNr3O1G4MvsdUhARJHGuG9MBzbjxHyr8LkQ50UgZ4GHnF"
    b"YPf7Hy8Lcw2+gysBM0Z8sBMSp11DmhaQugoo8L1BvuCKjFRSTLa+pdIwJKPQsLCANjuEmIh8wxvxm+M3VapMzBU5Iwu7TW0C"
    b"qBUpnoUtkNwlu83DqcRqLIAzs8vcGWW58AG/oglxr+10lL8yCXkEUnDgRCNIu68KSibgz5sTg8ro8GpbpQkyNM+E8F2dTfMC"
    b"YbbtDyFQdxOQ/UovjKtvSOxTxpjBa/KFGc8OR3A9uGmGpTG0KHImyamC0If5aL1m6pzGzOVU3j3nE4VTMt2k1BkXr1w1fQD8"
    b"e+Bet5xbBGtqtsohsc8HhxQw9HRnZ77UzE97W911MxuofT+e4IKgFYs1+KreAgk/9nLlUrYz5tLvkqIIp+4eEcgK8U6rhdim"
    b"ryXCJMl2D3pNr0BOaBjuKbkaW/5ChSphyYLZ45kk4dt+sDPi4xC4UQZ60fsiW58mC8RT+faUzEXNp7j1YPGJI2twbdYRl5sN"
    b"gwTVSRF1Kz/RXILh768WAtGtATKV0z+ufNl45eDvN81sgbserkoWJraNClBrAqigE1QqzbhJV9hugOkGxjkJdxj9OP6aOxTo"
    b"RZCLE+RafofYO/P5RC/3x5aQt2yybS+T3UKqdzO8tHFH6TqueFSAWird20hBhRELYKpOZITvUDbOrAqWAe5wZdoOu4nnJa60"
    b"R8/d6Wtq+euBoob6Y+Eb3SmoWJ4iROxXwdt+euuDGjwUue7TjCZ53m1bzRYc/u/vCVZRux/m1CuKSxKOpEdXus9KqwdDVdkG"
    b"qWG5bVopPlOJgeTdoeNNBmS4Ep1xilh2tgxGibynY5QR2/fG1hPyQCBuAdLHmMJKw9wfippJ6LMbxEmn1ebts4PXjg2eUD2M"
    b"b3KGdXK154hkPRi9tMbnEqDtxDopXuSjLLm/bkX79q9hILMKfk5ynJK2uICU1mYqg/V1XMDvxDxHdhCJHJ1MVD/Wj6vmnEXP"
    b"XJTFuXrSjvs8EFyPmKCi0zt6oqHHANBXofiUPQW/LsKiUBzeqC7wkRorem/l7ALgej/5tKxjtWWAY77TuLfw+M50/J97cDX+"
    b"xHQj07I81yb4DTacNxDJ8ytAM4CRh6GvnjOmk8sXNlNSe50kRkSvzOAcWycinmgXK4iwK1+51hXT5bC62ADaEpRBanz5csXP"
    b"3dA0GmTBeHdM+Z0aI8RygO/39s012UwjmgOOPpbxM8NQSYTwSx3Gn4GsMifV6IlsXVlfJYy9VIwpPNAlKghFd12ZXi6LB9y+"
    b"KxBP1r+LHz6+ICWbO4zuxuoJVaBlOESuoPOf7J6QY+f9tPInVO/omoUNgzHdIMKWwOCyraS1Q8dKUrRx8WZurfkf/RBDa/Sa"
    b"KMU1W3BW2TTFmx8b9M09qT2L7kRT8X+BkN4l01+iVB3/UCfxIbwF2bo0Aw8swrnSY+up9KlASX0IXtFGYBA7yVQcOuq5LKqr"
    b"GoSPVrhPdfH+WtBjL11eoz4+FeWs9INLNzaxipwo7x4wH3KRG/X114fRFiJgU5IKuGSo2uK6Nm7u/072IrNLo8uH0rMwSCJP"
    b"+nvXio1Qif9b/XeM/P4BOhA0XELtwgEy8CHUEA/x3PrbxBcW0VfwWLM4buU8NQavLuEytEcE7fWgBH5xgE5Sn1LekOf2Yd1j"
    b"3Ao7R+Z9Qk787pVS+wkXy672eymEZc4YePoN+uyEcpGoefr42RPafpBPYQk5fY4YzDTci45HrrFh542ymtIspGtcSjCmnjbm"
    b"eY+fCe7IKn25kkf4uz8v3twaiAhBlMh4zKSlsW0HF9wygK+AiMLz6fPfDodJ5rUNu1kFCldu/WHEhRiAYzr0E6/Rfn18i5T8"
    b"bPi5tKW2oLNR/Fzjvwn4QkpUwdiIA6ysTIqPtSdx6aSyV7wLLvU4qwNcfnjHIXTA/5jNIPyJ4b3BOkjesa0rWs+vmZul1JKh"
    b"yRtBPBGL/rEovwK9nR1+6AMyDId2ICuVOCflj9iBfQU5oTppRlBbW7RY+N3tn3B1FrM9Aa8s31dZkT5TwLkgJ9KZ3FBSK/fQ"
    b"zjQk2zdbOwpqaDbQjGY3wQoweYh7xU96QHFFqR/aodCl9/hVR0vb8ZNovcmSMZIc8lYcjgAsht1AYPEDDDDqV4lrCFXbmZxG"
    b"+QgFckhbVA/T6oUxE7HmOZnCud+7xcmDOaZaXfwSgnbWCV8eoDfaqtqcZd2nsS1oZYXDERrMPG727rMepQ5oLDyOhsmQsqA4"
    b"RbjZQcR85LLjBYy3jUA4ystqhkuCMpHgKT9z4ilAF9tmgsBRFC30NrMvW35OtTpiRXwwKDsNl9fkFKesyv7cb/MzLIbzaI7e"
    b"a5jtMX+quq96Ta287BTGaR6/8rvL+iDObAlob9j+AkQ5Tmx1RBBCWlDHOMot9KZ1NfFYAqGVeCKHsDze7Qxthw0z9WouQsMr"
    b"fax96VQx8+NsfBR94KTZUHYowOUD7i1XBAx9fMuEaPvLrpcHqhhdisjaZNnf7g/8h4pC+tEMTW5UoxZv7iduOL8v5Q4857Y4"
    b"otFrT438O12i9qkKJo9//Iag39HZQ0NFrRXW1+RnEoDVRKeUX6lzKXv5mrTPVvC1ExJFbia42F5aJPia2N72tXGjLNuPU0mP"
    b"nfNxDCdAX5k4S5cMoAaRzb7YHhvEnSo8fHo0oggXlZM2pwPll52EmwG3v1yJVVq25M/sjrvlcO8lfBZysP6RUvg6c671kE7l"
    b"iA8oQI9mMlFW7OEBgk8PSCeewlILZcQN0VPOwq1EoLcR6a6lrTJTlIP5N16H3OlVuGs4Fq49WzgiXLR5ZbBJmVyjiNfStOUM"
    b"NTWXmJQjmEn0ibfG7a+9n3q1Z4coXULLgw3181+5KSVt8VzQlNw94p8fg00kfYZhf8v2Xdg45wW9kRWe6PAf+TR9eidqlOJY"
    b"tqnpvtuKTfntE60Z3/r2nzGfQ48Ww0AoDDJD6XjlMe8Vt9/M1Y8DmW13catwchJFVG1/3IKWPMyzwQf0eV4amuhqSDOyY4nN"
    b"zSHb930ild7kpmwZub5xRBncXo3nbFsIKT1jJOxxEzQ+CoNdEE0TYiRkN7cIHeY1OV+MS/EVXOF4HLkMiSf6vHCMlcp5dcrN"
    b"NKDcxV3CXNYEb+3oEUiIK6il9fFAehCKQ3AHA0ygbqZfG+lrkgnexU59vicvye25Yn1H9H00KcjdMhVi9gKixVu994JSdiAl"
    b"Rfs8CtIYZyJCdTgtPiI+DgFTlO+CKR1bxJGoBlcIho/DTHmYuZqJ2lP46/R5Qp6ikUeBHcpf0+kwlhVxSH+pxzP6F8y6E2Qx"
    b"rJYzp5I6fJnL0MLhrJlxw3liPSY7VB6qGVT3a9tZqEu8pbW/C1kQ/suhDvZXOMVKlXXCL53L1s8z/lTJ9o/RMs++xzQTcmaP"
    b"vCIj0PariuBDWQ92CyrdiIILwvvdgXY/PAQrGcUxoN7eYO8YzAXnVVyBNuAc2a7V4TUwalnMEV2ajhoVuGivL6b92qV8nXNR"
    b"ARzodARGrZaGIyTbp3+NgO+bbJ7z6MSzlnql2Pg4ckNPwY31ApEA1I2yUo99GdsdcOy2SNfXGn05uOoOo/ElxlDK8J2QZhCU"
    b"Ahryxpx8w1OigzUXpQld88iDREShuf3RBomEGi9CuFw+FRT5CKb4nmURSnU6pIjYrqqaDGNnoVSvpd33FVnXwnPjNGik3fzV"
    b"JQn/1NMShaUrgJ+i4ko/o1ZDX8rIuV2zR1MSal1YXkIA6OxqXD3cbGOuPuYCP7SJ29BJLxCcyoIGckct0Q5BStAX79APoSgB"
    b"WYknOAfQJ8y2DUz+30RSRQBRNkgKc2WtxxwNY+9RbWNu8YGk3dpw3cdBcn3g3wp3K/quHfIqEYJqjLkouk2a6TiNxlM6g0ge"
    b"KvpedJAWdpkMRzOeqC7jFeiDeHpjaTYJA84VNXyrCMC2FWyM4CDbox9/FMr9NJFuRiYda1wa5Iu9eWVM4C0FYh7uekCOMRB/"
    b"kNaTTYDboyyL3x2pavx1B1se4cFzB/mqoiGeRw/dXDnCdbhEQXkYz1euFosW2k6xAmaCLwLAtLNDJlQGis7oAljz02ujVltH"
    b"ONQLqALp/t82Nk60kl57H6/r5tVZ5RZIgnPjdDhn4KG8PKJOLHroW68T2IlOgfu46Mxv6XpxzKqYoetw8G4XJo4bLsFY+8Ak"
    b"F3xc0tj3CtvbYon77ohB6FAOkR3jPWJF2wvGf8rSlXobFcldlHPGO6eiephnZ3inULmgR7h4DLWrujFtW/hurKv9Xeyz6eF4"
    b"crZpXjag+Tv7ZNyHGJ+Kt4Kyp+/xskg0T+fqcbZ7xkbLGqdLgMHPKRuLatIHUyVGKmQ23jSc5+wweUBD3KxUCWnWrzrsen8A"
    b"+6QrX2StmmrpIXTmNTn+qt7/OYsoOTgRkeJb7Ir1XB+hl7Z+AH0ur+7TAtfSCbjQUAuFx1cQzzPIF4ULndaCLgkwv+lBfAUZ"
    b"Cf4VFn2CGx/u+9fmGtQKs11GmGAnU0rwIcGZyZRDTr0rlG8xhj4CEXUysUa/JyA8oCBKMJ/VRN6Nq2U0YgPjLZ3pbrUT+m5o"
    b"3THnBsw4xWq6G42JzR3U73YGuiS5qqGitjR2taJxy+KlREdg07z9DVPf767pXWH6vU5XnzF9gfQNK13bia8eYtLR5OAST4m3"
    b"lSlSH6P7EIhj1MA1k1IF4IG+BVQ5Pg9t2NhCPp9EC3J8jrX57ReRvcQrEwqxoTKevK77u3kNwlG+jEYEx43zB4+5Hmu/jSW1"
    b"Dv2nISsluUfBl8ZqvFHkEUILJS6qj1Cseow8+wo/Yd3kfjRlc6pMaEKXG5/MaGJXFvxqB2gXnJqtQI1YStCcqWRzk2lUS7Ux"
    b"InXBkmVGjAfGzQ19BVA0hJi0Q08WmxtXA3HB+nu84PFZ/4vuHVQDGJd3WrHKOJJ1+m8CJI1Eh34Jv/UBidBkQnRp++qzetpl"
    b"17xUI8TpRmQZHdeTeqPI8psM4rpPlVS9s/rVQdMKqwYvfYpO2dBlNIwNp0euJpTSNh2w9ieoiutWxqy14rFrbotaJuUTzegZ"
    b"B0egnKNY8YZ/YzoapLO8RMxeMNAkMQ3mbBOXBqLirL47Jhk7N4IPEi8mYw/T9KJeaAs+UQJYZMev8mzyy2euu1aZGwlKQj6x"
    b"KM9w1VLqeectXUzEQ1526+gayBcbaZhJeZQunPc8js8k4sJTwvM/p9WS3QF6XNdPCOpOOkM/X3PdSSrp/vynu8yJNl6c15Yz"
    b"MgFkswCAiL/0RAJPhiSJQ/5iTj42lnaYLqri4aM8LNJN/j0QLGipCkFRP5IF1Df0Hhgw0XI+u/nOPdPMUCOeaISJp3Rk6mCB"
    b"6Dy3ZV9F1PDpavUYP/qM718jHB7/A3KolFhLLnfmiha+HHvUwIjcGarZs7PmnWpCHfbrG2Bld9PblKFu2rB7QMnqoJJkfa41"
    b"qVh6PzxoSQqsAdjfRiiSklJ3GbgE5Qy6qqWKscWbC5WiKpM+8b81tT5RJ2Y6bUtYfGcGwZ06/304fIqglwVH+lTE25mNz5ng"
    b"PH4YA4lcNIsmJydFhZA+r9HudisenOC8Zin49JafjLntSh3yV9U/FniS7Yst1G1BvQxyKMo1NK2dldGMazgHajsTmEt0T/0P"
    b"NSlLyeDUicwfJSlJbVWJdw2yP3drsABquRzEIuOO0fLVmsyF9sjpM/HkjWUUiFnVQLUNviflnK0OR9KlMOf3tcCoS6LMYcVY"
    b"35E3dj65a8iyEqSh4r9htyLcNkE7SkMf11rAi0GYbWJxxhjsiIXZ3en96gWdebjCM5L3ML/A7fU5GwPTumC1ZC282q4/LjUL"
    b"QD1wIU2mgfcwTQ/jRXSWhAB6gOHS+jWn20Vou2P7Jj9ozxUFOVZxpvTQ1Pq7zOqAyusA56K7s5eacT9+8GC+9qyGfhl97YLc"
    b"KAvjWhkghJ4Thso6x9wb/4b0M7ZUgRkS2YoTylyCowptEiaFsSSvdZ0Nod/tTxtFFlHc6/1Xe36vV6/IbstnhzyN+I+ghhfE"
    b"7G3L6rkg9ibl0JTmMxmeRCXQNgZ6woodDUWiPIxJESGdcUayWKr6KH0V9m43vRGr8MaugnOHa9bkl5cZ9TS6sERKl0+c99Dm"
    b"PjjPeSkcxdOKEp3ERzDMqYysMlH64shXcrSBiyNxMhBiiCq/LsD2OH4fVZi8FV84DDV+P18E7WUGk+HZbf0NH7aFAMMcHqqh"
    b"R0UYGVu8ICY5b1V69ry3BOJN7XjxzQ3sd5RzTiMr7GG8Zx0pVWCLh+sFdFO/M1w+Ch7qqRmZj01mFwe3Wg1l5ISbb8q4A8JW"
    b"ZU00zI8yU1ojARfLduLCO0x+azzDPWDXGux1L1ZIoDO+atqDsNhwzOVO/8E8diwbDevMaCWPvmRjbvLnYXyp+3ZZIj0oFVAm"
    b"RbzCihtIxLLy+FkMtA+3znOLvjTLqGSXOMcsyOk+D311G7SCzt4prHrhFPvYmaCcFzPse3ZFo6XkRSnMFKF23T9DfsqRswiE"
    b"y2rzrcKfKTKkWs2uyKcwp5xd73kkFO87E9HTqq7/gO0x4y5tT7InDHkZj0HulRMFtv+MjHAIgVQXVR6jb9XywoO40M8UkD5Y"
    b"UR5r0zplF3s1hVBBJXtCUGxawWeMtLa8h3Ph42ocS4MKsfHnk3wmceukl8o8XtT6MkTRnW/IVBj9+9lQnp6XilqiZdG39pu4"
    b"pD/yopXOJMqLiCbQW7EEuOXEZfW3fzX/lPvsfMO3AyyfaftKJQNBhHZDiPl/C/oKMOwHydYCpqE+0hFqlFBs3y7ETuD6+Icj"
    b"IQyOV00GlWK/6HgPQj5DvjWoL1d7EILEhzj5Ftp5SVsypbSynfxKKmYsX+V8Qchz5fX+fxFtpVSqsSgUycpDOgKvbKEGdvJE"
    b"6Fvg8tuALvswKa1IniyyACbc12DYsPi8o2BPmyv2iB9T61VIHqAadeDL2oLS981h8Y7J+7LE71+xt04iXt5XdynsRd/L3RQP"
    b"RQpDMjG9oR/bIh8yIYHn6YqQrqiG0/i68VSa88zw6ou5/QySb82zIjj3XLM4lXVhL8JF4y7ohIp8A2ozqqpWYGbq+pcBoTtG"
    b"Y4njU0z3WZFxAsYr89TfzZj8VMhc5qjDl7A1y1eGQChhfyvMLURwuKEppqpAlK8uoUK4DchyrwMv9UW0yvJ1h/odaZV40GeS"
    b"sq35O+tKcJlkQmvVNeIo76Khaq4fay2J87EbRdH4oYhD1WjqoiCwoaLGfX30xspXa5/LqZR5P4EPDsAC+6DWDnrRcXwoNd2I"
    b"eKLGAbDvazZDi3dygRNfdqPpgwEGnOxQJIIG1VMNqUB0CuImAlnNaliLug1Madcv3ai3x9hBewzyj0r7JB3YXDLrEKvLwp3J"
    b"+GMqQCEfbZA40riXPy+voHCnh6Ut48xnU6VHbC19pB4bifIAcIuimdGCY1GDEDS2Wx8m6qJYtAgV2k8AwKriOtPeJVaLllNh"
    b"9oRcnMXVgHqlMwUwuy79I5JerFWxrjsBWR0SW9D8Lt69DoK3TnTUR4Pr0d8SBrbVc7NrShvk/Ym3sfu+BKSdbfZe1aTSxE6T"
    b"G8fxn/QGjD/5Vht2re2bTZxzb2ohQMSq/aWJc9oNSiCKdu4B8xInzjzDcaJL4FRCMb1eCtfZk0eaiZ9wky9xyAuHWtJFLCni"
    b"Od/2WumB1INoyv6qqAItkSG1ZVcmZ1icA86NRmRg4WVrGfQ6NX0J1jp7I6aZuSoaC5SE5wstGQYTzCQ50FkNbkIHUvjNMvFT"
    b"Pb+kUb0Li++6hFr6DA+w1NMLhs3ergPPDTR133KIMtL4loI1vyr3Btg9tIxCbdIRvSmKVnYI28FVH3vDV8pYB8ubsDXdtgI6"
    b"LP3JenBMhJpEiuteSWZHIXXzjbwetL+bF00Xjx+ExFlifphi0EM56Bubf6Y12Fivs44Qtaw+DT5QQn5W1jz90kqQx6ntTt34"
    b"tjdrHHyoI6Ht3Lw7DqmMLzHKunOMhF/LQePmA77jlbR2eA1ab2BgkX126/d3c20rn6nc8vMAnNWyvU1oiz0cUnECsRNsUC74"
    b"ec4Ug7e4jnaOG8B7HzQdrhtEpMIii4DL8ss/AAJpWYI7WjGsLv9Uh/kOWmkjhhPvPi9aXFf8QGB6XZQ/Z/45Msdg9JedJRoN"
    b"deA1wDYoWC/qTak2u2Z+HPIEcmiPPZApD/s+KNNiAXh1Y8DuDSV3LQlt3FOO7rVJphW0Tff9sp+Q9OX/pWsqw2fEK0pLj762"
    b"6kSJEJ3yzpYCiIvjT22J95he9Bql7rcmG1ZjBzvDhaL8dviSlnhoSqrWWyV6lTA6s2hw1C+AXZmB1AEeBV1FZKcrLPZ97cBB"
    b"1nJSc7ldCV3eLjJf8nlwnzcAL2bCUs/JSpGp81nQQXzrVtX2txjDcTHw02RdBJkV0vDwh3ASDP47qFlikwllDRJkDkJd8Ftb"
    b"83vr2q/o6b8F0HIoozch0+snRjODsK+SGW4bGW9YBUDTeRkwGCmIp3WYCAZbEw2sAhUADvw9eIIpw+OIuZ0foxfY4xhHqw3V"
    b"loHb2fqmH3FtCnF2jgA8MghOp4p08dr1yfPUJ5301URJGVrp1wACkAf/lIUb22rFe1gmJgCCUoJq5wAonFoiksAG36YKSB5F"
    b"WyWe5eTsmqjBMFaCz3i1e/RqsMzXTJWUKg4XljVnqYjm7XiqVzOIFOw+tGTeGh9YsXZSQJdmFiVFNMC/75si1DtMGkqk9JuE"
    b"QHTLnWxeb+sAZf26U+d4XI+H3u54M3hfURNLOzdEhRUQw+CfpGUA0H4mrbemZes+WGJgQKoI1B5A7kvfiQVeCFdvGx/3ovHf"
    b"qzGdI8y3o+DhYw80e1X+CzCd/IUPo0+ZEguUsq2tFNeL7Z9qkdDhiCsIYOkeb743yq2YQjSh5o7sZYah8TY2FpL+AswrUgb4"
    b"Kn34++Eo9zoG9VtC3rvLY6g/8pEuoDxqbYY/csUOKsQ8b3GUO8h2DgAwc6cEbhPc0nr+MJOUvJD22d442vVk0JkXWZCyETVA"
    b"eKSmyB5IqGWXn6NGWpepLwPBN+7Lknxx73wouS2Tmr0uB0k7f4criRQRwoja/4cjlxNUdHBOzwR58oygK0kfJDnt6e7dH08E"
    b"CncJBGRMT8iviQWX4Vb7YFD5mZC+9TB10Px3sreT69IwvM3GpWWHQ0UyhUIRn8Hpg49f9+ErlhpxW8HK7amKICls31kGBy1+"
    b"wHCjPFG2iZHQANbnf8XrFHD2n3iWbugx9V+8Y1epc69aQhCyfQZPVYFNWsDSxmD8r9H/blzyFS8bRO8ftvuZ7xW1ZMupBESc"
    b"4SRROCGOWBghDKWuZqLAFhPOwEMuoJv3RdfaQu/LV/8zO3u6yX+U678JFPVS9vASjCYdsP7agO9d5q7RXxz3YQm+dNKDj3rc"
    b"5jwBwP0hxHDicFrDXIQr3yCstxksIdW/p342+q8FlsLM3wKFZShJc+bH7EgLNkQlZYcK9KlBXhISgSCFfzeNuTyqVA6tvnCg"
    b"Jh4zHOUysY0Ojk50jLeas46Ibq0lhQ4cQBxx4nfUuRYF0U1rSw//S4anGIS3jaQg7hzdZtSgjWSNYGuBGXd6DAK1fSDFz2/T"
    b"Vdh9T1S+Iq7x2ubsOlkaKyOqjRFQ4wj9sr8LqvO2WbG6hYoIRKuWgGmKRmAIneJYtMpTk1UvfrUo08BCuUl/en0PqSZc6IyI"
    b"yh6FTd7HeoQ8QDzc+FLdcuozFac3l35y8YppVzUQCkKSkDJTu2lvBj9MaNaHRixqkQKyFRmONDKCBDsF6h+wvxU/FPr6rY08"
    b"2rpWDT6gFoi1mbzz/o3jttV3tBtPyJS9mZ/QWsvDdx1IXgsTLYOsjb0Kp2jdW7N8nJe/dAkHIumxea9YUCLyvtLF6cfD5ZtS"
    b"E1+P1tSnI3rZE8apo2h9WcH1ikM1A3zvEVUTSBsdbwjBdcjrJGOVkpDXgVOPhNi830uBALdByOQHu6JEsyJZeRmTBo9yR8l1"
    b"uz5FqUsUMwAxQKQFOPpN0kw/1Nc0X88TG03dqU/XQE3HXadCoJaVjJLQru+MO8vW/GTx/PZt2L8F2h/Xabmmb+eXcMn8TwU0"
    b"QuGQZdzSLSUgdNwjPG+jIQLPlnHJqnWzaDAxE1Ss2xVy/ta9A4V1W4GCJl0K9zPx9BI5Pjrc0kUCg9wCikfWuZnhEKpQTolH"
    b"HHygGy8+NQrXrq3V+hBgsLT76UgcPMZf9ismnFIDsfRQpYsxVCDl6Otbj62r2UJ8827rKJJK117f+L17eYLTfznpNkiayJKj"
    b"sOx+H8Qb8xAEVAaJ/YKiozBNXpny3JeTy9ZgepXOayxo6TPy+FUntBxs0tuJgdx+nxxZ5d71c2JNj+zB8UxKlL9hWz5WLKyB"
    b"0fzApwoT6t1JUPC4uFIrpX/k4puR9tv72G9VjS0XcDCgxCYlOwicynHlng6M0H+A0zPTGdNQzNQvObehsprObfsif4srZlCO"
    b"GoSfEdmLPHSMCRUMTtZivU9RQJ41gvJ1WI4wN7u2gpCvhUJH6N4IVgSXpyVKJUCv4C3eibWfYtXhF97wLJpzufj9+sXDlVc5"
    b"vKMOvO6SNCHEyQMcPtp9KAlJOu2cz4GBQr5S/DI6psER+6VpFz7FGzZ1m98wdcXO7wScPdxmSc3wKDWY9T4Jy8UMyus4kRDa"
    b"fHVxsGawWqeXXAMuf26DRofrj7UhaHsXKN2m+ufHq/yqC3qh6BJ/YZDu6l261C1B8xRIP8jh6xZJCwJMLjbZyccYHTjbA+mc"
    b"3RmVs/aUavtAS78RiRTsWrXXjT3lg3w2ehPMYsPrNjJPirpcO7HYgT6vXrSRv16BkOIFZPH5Fw82uw5uBtYdxrVrUcnY7IK4"
    b"s4ZzJbWmlrW2RJ/AQGl/hlyCoRFqlLIJA4QA3SGS3cTLAl0ZXj2d3j2khptJBfvwB5XVY26XLiDkxwAElCXCt10mmh8vzCdN"
    b"eQuk0M8ECZeH4mfyzXaPNwNlNDc0ZS/ZpT8AnfhYw2CoKrqjHVkOsvZ63PVMAYfcm7R2t+2qXvMNSXYpMq9OcbvfTtbOBjZN"
    b"nKZsUXddZVgbvr+KfAaukamcU83kgN4NktXqjJddFGN+Pw1hPvgzGV/iBEzWvgwf47FwKriYOQvsI4ZDwBEd0puqUokYmzXb"
    b"ql5jiI9ts9B1+6rDrVb6SfVHkdyD06EmnLxPno7yLwdVBPO+bM0Ujv3nxz7N7Dl82vfDiRTNt8kBeIo350ztFiDEfYIxLcgA"
    b"r7BVjYAjz5W8m9w8inm7t8plg2BWCVS9Fct4Zr8axRUZEAiovTTs+Frp7IvovumzIrlCZnwJeyQ7hS1raPqJV4ctstzb31tV"
    b"UCkAIEJTSI+Flg+9rXETfG2p9drBUd0tONeVKr/ro7rkIggTMvqR156nv1zQcrVafZAJbBIPCtFQHHnMbuh5qb3XYlkTUc+2"
    b"TVAfAkXqvIARpbFmBGTzsEvqW7hB33cS4tjtwz7UZWskuxwg6zRDCxI2vapi68LpIvDdXZbd0+1NxS7QRCmveqhMfyKPkkBT"
    b"G0diZ0beu+g8x768nTjH9ORcKVwzdLf4uVdD/3jWwH7OfR96AFBB5pyrqzDGM67UEWKlkNF9+vXjwwMLvGbiFD+JUWN84L/b"
    b"rQZj7Tvgzg4xaTVQfduOen6uGQbCwPV7bKCqRXPTB5x8NjzXzrBt/N7PREF9Zb7o5Z+JdA8RtqRx+s1Meku4KxKn9zAzgo6c"
    b"kfNfgfvdugvVX683LuqgwIDOJJoc6GSjmHusoDEvm4K1D7wj/AcJTtGW5+rB2NngzwiNe70ABSyhiFvQDCTBX8+9psJIuJKA"
    b"A/3J6nnrGES+jdGyofRYA78gYEL81QzyEmLORTj4iUbh3dZx/L7ifsjApyhAPgA84mJulxY9y9AIeC3ltf1qNVoFbT5MNpLX"
    b"cPZxj3ny+CRkI5eFQaMrcnNWyjhsfJhuyTLqlBd5yS58mAw3UYMGMCEyCbRXtttBf0Q8HkCS9CYD6RqYp9sSZpmK096VHpI3"
    b"7h1o2OHTje2cQtV4tsU7f5/eugwUr9TeP/9Ax7CLB0uxy/a7+xOTrnX5QZjNDGDeEwu0CTV8cMmaMyRtTyVHUF1UDYy8bAJz"
    b"OTuFSaoVudt1WIqy89GKZssIhrg7yxj0waN9fU9Y/Y9Wwm0BHd6T1YNycmfNpis9BHvZTfRZNSrs8PeBB9sG0AM9VKj2R5P1"
    b"cxS3kpBZY0q3bNghoOq2ORCOdgEfamyLWMMO++xDExc3m8alZOdqXmHwIjCzU1He2D/Cl0nDn5yfvTH3uiNwQwWaWWkYFItJ"
    b"c5TKPHMCN+W2NFLOGjUzELYxOmoIykVym7XYpnDR3J+1MHmxzffksEcWr2a6crPrKhEGEhkLvvZyJUxriCWI1RtxRsDWD1co"
    b"L3HrB1q68qfIk4CXgDkQrzpml4zuKqc2DiV4s6ZWCPlIxJXQQWd8XwE//kzqC8/g6bBSD40kEBnQCOASaEySJMtYP4w/4by7"
    b"5Pb6r6r9RrX2Fzp8aZFV0320hCfwEE5UJZ3G0TYpODC4xb3cUtoKs3IX5F8fPxAXTCbvAcXBP6xlYKhaN+9V91urmJ47FF6A"
    b"fXp47Bgvd0UVfx6aOgcZ4VvP3xHwV3qFcck93JH8cICleMe3j71xrj/QgjqFj2HIxavZcbOziVAt5TbpA106+5VE+eGA4Qvh"
    b"QNDe9nNY3DMwDBpJxvyh312Q/fE6YGFhm2IhfnqyEPSHAgH9fqRrmBBUqoKESkdI1qrzpbpWRlRzuLyewKoliI4rBe2YaYNy"
    b"iju4SByHFIQ2ymtTXSMnWF8GtdKgKXnvlfY7bjDH072NULMcQxcLvQaI0Z9/EtVxvGWYM3Q7xOWGu3yVZ0cYYaxJnXaaggny"
    b"voYvz8Gd+zXiIqhjWFa/y2YAWy/APvDOxs4DJKdOtsA1Sav9NC2PZh/5VndKekxmRHkVwMPr3Quo6jXRhGp0GLujToKm+Nhz"
    b"gLeSDj6U0bePhbrvVh7SsFhwF1TXJEM7TojgAw/zI8Pnx7kOLYBESMOmRAhy/yUxiZucYwQfqTipXXr9vmWvXdDciWhxLALv"
    b"IokCNgTMndeCyOqO8GCxmHosPvO32FTcPob60qiN+14Ta79XX/YaDRrHuYVZYiHXDIyF06l/Z4unC4J+jR9exDP71GiVmx60"
    b"DOlhEvGBRuKOVAyr39evkSPQTM5zxdbyujr3lQnF0MpwHJp3CfPYydmm2nxsytjVEZ7MW8Z8pjYbECQWEC3OyOOT4NTNkOOI"
    b"66DbMthNIodxTf3S/t/HdYwk2juPtHF4tTHJ+MYjJ8AHpK2MRf5CqJmVhxmyHkuUwFsYGnzHMg8u+RqcMKlTiQl8lA2rtKzy"
    b"/ZRwBfmsZA2aSYBZSNB0Rp1TmfQhD1+gL71Fkguh26t1Ahg9bCUZhfP5i4tmO0P1GjVtwiG+p+1Fn53QVASHF9KMSaEbkPXB"
    b"yz0uI6UBZpSHJTZiGvAHQcJFUoIufzA51deC0+hPrvekeNiyOzO0D8/FK0JBNaJRSG7vdcQMEQ0KyzbajnKvg5+AIh1acp1O"
    b"qqljiHWv0e5t0RS4t4wTgoMD/heyDPxQIAGgcik1nROlcp5X2h193o/Eo2CAeXShCqgtwY4tC8ZvNC+UNg4tBWRYIqEGeR7U"
    b"EDIo9M2gPsU0Y0+7fnZNjDknkQGGRb11S/71mjzINh+yusrrFId8DaBEIASkjucEuQck29Mg9LcmuYnRUB11le48YVSPtYKL"
    b"mTg1OCQAWmZ01VkOoUHJuBF2zJtAaIKbjaFcm9zHN2DQlC0hCezAeKD0sg3vOHTA+sxQWgRbHQa4/tj/vseK7Y02kRkq+xLB"
    b"x1Kr53FmEC8ZQHls8/dCFjH4u36HrG+M99MZvOZmbnlHBUesIpZ6K7ipgn+yJR0mS7JC+Ek5IIAkRvPCkaRk/W+ghBefLgs9"
    b"1foeX4wHpGN4wPv/b0wMUpwEDVZ4Gx8RZePW0IIqlDximgGKsNz/JyDWLO1y9HuWsd4BW6IcPh9EW1Rq0Wfiomti0aTP6pxa"
    b"2X0nyQCTi9FJAaowKLLaK4KOC0mD0+r6yZ8He8VEbtRkRS0WtHLquhE/MEIsC5K4t8xtcaxr1t/mfWlXaEhABJDxDiupW1XS"
    b"angjx/lllH5SxnhBHy70y0F12xOPHKFMw7gr2jVTa3xYZhqw0jv2Hlc63O1PosrHYKjssFKmEDExLKtsg6e0PU7yIBsRm+Z8"
    b"3YaKyHVfRTF7vt493y9hw+RMqS9nkHDneQAsH2bL0AP1HeYV06iJjU/3FcFb+PRRqJQF8Q7V0ptxD45RxF0/vbceR/fHTp4e"
    b"mgC0cTmyx6oc2cqbu4RbfSLdXn0YaDaNbP14Nk56PcPsQN419VVB9V4afgArOsMsvC+cpdNywPiGWDl3/Jxyj+fVdqTXfj39"
    b"FWys1YM1IztuYGOSItvrcSSzrM64fLHxN/rJSNnx9y/VNe69wBMEZI5j/DuaZJ6nyT6chuybOuGJ75oKOJyAxh8fRHADnrqY"
    b"JbXMROxGAoFUGe63fBxC71k2izL4lCYQu7uquwg0YrdfFB0kRbGproe45QVCwaVTde3y0jl2mFGY5FUPdbp4Kyjws/CetCKW"
    b"vjH1W5EK13qkqdc57M5dz+JzIlkB5MBi3SqC1BWDIX8PczMpM6nsrRlGIxFzlkGYSr/E8kfCIq8q7BOZ//qaoBdndB/OX+V3"
    b"S+FkL0xTBI3speA9C1zQnL4OFzZZ0Oz6SjwVoh7gx+N0QIXd2NeX0m1u6gmpkZ55AEj3RDXtbTledLh5qpxVNqCzL5vV4Lfe"
    b"o/vp2I293DkGUba4qPO+sXpM6ZLDDb0wi4phJhBvwqGb8Wb6fp9z7VwbHTmZzpwDOtVPv1+Q/juZXGnGZH+bB1RAyEnNVzoK"
    b"KJbyWr0S42XEWhhVq4lq5uctOfCbntu8yaeNBCwULKPb9Kfo88sY/j0cput/boUj4d7ZrbV6F+sVOhiK2zIyWokk+TeEYjus"
    b"HHyua8VH09opivYFtGAmXcAyNgiztgb7NX53zApk3P9rLIotbbQWGX0ualRWcl7wKA+ntiLUUCVgQW7/DfbQipeuh/Q+DJLe"
    b"jYnpVNwQiEddx2dRp6CCjMV2dJMnrwufHHKIwfWc4RwNRDY/W2lBg4seT0RClLwaG4n2QXYbZib8xol4Ub5pi5bPMu7anOXD"
    b"dTqldivmS7ii6mj8DcfV/C8SwLYayUmjTKmx27Z2MF4CIJnG7SAhJgWsJ+Ud/8VPc/CplQ4SxRjHR2GJKI64kPEM3o7wOqy9"
    b"i4KPVap1BkErYgtS2ITcGA5vXVUBlvlVp8FF8TG+NRhUAazntoZ9tlLtU0B/b1XjtNU5tzEeA9tYsG8m4SYAGVk1GHZ06gai"
    b"8/KvfxFe9sf4ett7fmkHmwtB+auNEts9chBCUnVDeF51TuzjetaBZWEVdH/n7re/cEQOh7lT1WtqE/f/LsayGSBGkscYF8+d"
    b"xeV3FPxsEpcfbNpvg/INqUu+uSu4N/alOMHu2UJleSz5DvvC3RwxVDqbDvOQ4aXcCidLGhV6CA6xRJDFjjfeEawIJi+lilni"
    b"cCC4bbWlddbKx9VTEbWntQ6+PQGU1BX35kiHUic6ADQhO05BF/NlGcovq/5UTprbbIoV5jk3u+g1O9wcWwtiwD7ApMll1Lmf"
    b"sKZg0/GhOujTrMQXeUdtFfR9JpDeMbu32O1mwZl/KyyVDEiAunh4bV+QWSGrcAZzHee//YAHAq47jwKGHvqmWYaGrlMf3t7d"
    b"E5J3TYOYI7Ep8RR15/j/SYZdwdsjF3CiJxco9jCqMieGd/7bXqvQSnEMQjlTEXL3bZ3zXDZNt+ca0Yh1jmWy4HcYwI/xKbXa"
    b"cLd9yhHswdi9QSiA8udRNttZRjW16epYyzmUbElA9GeuxEnqlrAaHUXKmB+tOxYuYVzCOxbIsJaimJTeeyenjQ3JfWhO4UnT"
    b"DEuQgzY0sDJNev7xg5oOcIwwQ3EBQ3Ki2hLK3MPvOYXSprYqGhhNV00u4rK7K3ldklJEMSdmHcO3SSGvxFYehX4VuRIguO3W"
    b"gfRc8B0IKf/jwRtrHykj3UydT1vTXPFHDoMYWNt0FqL1iCOb3L9eR+mqf7v+6t1PIe1Lr31isn7pkqZR8JM/ot2s8dgWguTV"
    b"RQGyHTyEvXtwK+aE7yXFBfsHQeLKcQAVyQ7H46Zb3EPwvEO9K2yGJCVKokpPThv2ZMN5FUX871wZ5yC34IbXRmjs388qLY5T"
    b"vwdkBvwMKKfg847PlMZldlXGVrSMnTMzeK6oTH4Gr3mRT5BvfOySeGMh8Ojh+BZC9t9GmRHQiXd87wpPg+vqA7r9kYo8A+2G"
    b"T7G7fKb8XosgHj/hLUFjaqPUU1gZJ15BcYZxe+Gfemj3u0MGuv0QWugq0l4m4ICR7OSKLdQqcblhnm9md/05iW612kNh3vnb"
    b"GZ8S/umz7cXMVDnrcQqHWiw6i0lwuyXTRSWninhVxqlmG1T/ntv2inpqfAtrnmtsUkFZEsnimdTk5JjBcANiJKD5UDVSNSkG"
    b"VYR02o4Ws/pjRjpVy4s7sM+MKG+j15diL3uGIayrco0sRGwF+J8LWTZRKvU6CllIwUd3fyu8jHnEge7R9eTh3GT6Qvl/q6ue"
    b"R4k/hvLzmuddaPVlkc2ss9WKb25WqA9C/RucSayRxTIbw4A/b/hdPvMxPOjbyYf8CXj7lPSZhY9mKvpw9VuwOb089BqC261U"
    b"c+70QSsvmNqeyoohbCtgJe0X5x8Qa7xSzI1TfJ2MGRU6c8rDR5u++RvcnvrQaMzKF8+SAlglzRC38K23Y0EmY3dVUDp9qo2I"
    b"I+cbGmKnyO+VFMn7mOejP4qDLt50n16XlIloX1Cpfu1T4OXua+WvIt4lsiUj7g9msgFEb1mtqdU7IWsXtVZEkmrlEz92hdJc"
    b"Ahp2m0tDj0+IHvEvGzGSL3y5f/iGtEwU53P9vyhGpIl6foF5k8O8TdxAokRnm9B0099zYWD77lB5aba6SlUm951xwPPXe1t2"
    b"M0qTgWmkxEnQ9+1nwrmAL3vGusa+3/UdwOUp9Nub8J1wK4pEEoSh+hE+v9+1HQLEpGksvQmVkqvibAvMExm84YtCt50zgMA1"
    b"RNE5oXOZCuj5pC08yOwLEy/OfhWDbA6ht/yNeqXEBgC3zaZdFWhPc19tF/Ubf0uZ+g3MHpgv4NSAEPyoqpx7MAKYaD3pu/8y"
    b"seMs0wI93UevcFArIkDjXgyptFJOwVHDwb40sFsfjtI1HoqyOYIiP6tbNX3sUpiGvyXtUtPgJamEl9rfKJkdTG9sEkjcYfnh"
    b"rlIsIZSnE7xvF+xhpKlSe+oHzXsLSR7Q7CeXpEv9uGh6NCHhQ4IdFSdVdw0LAdPvEYGSaJX2D9glK1Ey1mXvi5V7GLj/UmcK"
    b"0j2R932qR6fBKrTUelpf7Rvng+8Z0PgS2EiWvyTE9X65+qw3RGgLNQcnW5WuqH79iL5wrSyBudFT1r9NIwV9y97pn6iD+poO"
    b"e1NzC/DM/ydBbD8wRgD0toTVo2jPI52wCeWoOroR+cFjkMVKw8wj3HVpbQMtsz0LpR+UFq0uDVNBj1atgshfazgI61zKb/T1"
    b"FuC2dUzQgfN03bYcA2NbFZ120GbMkbQWqKRFLzm0GBd+DlZ6I5x3GUjm9ZaeKsSMsc1Iv+b9jnEd0A76t9+I2qAQUdtCZLcq"
    b"Z67GeTTjrBOyYMQBmMXj0E7Hvbzc3sTycGRIax9I9JfkLOxBCrn+38FqbQTyieJDVKbsizMMV7GYMI/ihzsG+U8CK3poF9l7"
    b"gk1dQnwh/czqD0QcnATUPEfrs7Nosg2Pfuo+mF+dJr76fBDxCXhAbREHqPZBaBjmosp4Hnf66L9za6cpdFog2FMT5LVwcFdC"
    b"tpFqMUhl44KqSonYwCx//F/e15lwzpFCv/bxrcHumrX/U+XycFPGr0HbTa/pyWWKheO9c2fLDEihwXy/RFCh0pSo5oVYJb5S"
    b"M9Ozh3HAokWavNt3uz/86ir52WzYlv3/j+pBVYrQmOEnKudkA6pDm0mobfAiEbSk0Wyj0EJ03r51P8rtekOg2G8o7hFGWLII"
    b"28HFmE7Upp+MdXo9kPM6Sncbtx1eJFWy70JJAZDcKzSrmXigEDxaJnmRXE89ih7NIbjcqI3GuCZiD2KC+TWrlMlPef/MWqjB"
    b"fqVBty02idcaUt/HHI7ayGukw4rQXSmpdjLtysa2UcKi5SblaHoKBvG2FGP7t9c5NwamHQFaTUt/f/ue8OK8sq6xRR3LTHBS"
    b"AeK+HFChJAPp/titRvubbD+7vB/7VSmRdBI861ri++GUj0PwVSKWMl/ltqanng/qV/ySw82HKccJdT4c7404R4gBkTG1JmQr"
    b"6vV4W4Bn6BvAJk8SsXkiGfAiYVOFxFdT0p2I1MEU87SILhmc/wlxdXostJCvtrWPy8y71WYIKTht6VshLj6jP5yzANavPpNl"
    b"0fUOLKHh3Y+KORMXpVojXtJqNGM2l6HNNfj+jPV13rW+jJXoS3IKGUitYos4v9EuNOc2qnjD/7ywmT094NDKSegJXya9E5Ym"
    b"P/UMx9tkObSpY99RTvde+2dhoAt7TWxVIoHN6Aw3oYW+Zd+YTnMU84rxtpDJKfAUau87kpVq2eRqkzHQZM1a0B9ABuku1xnY"
    b"g3/Lryu9N+lOwOeh3GroAwfYchJw2srY59C9bEYZ4zrAlIW7tiqLoCz6DvUNCrnNP/e2A4j5EswDG4qvSaLfsfV/gKBAWq84"
    b"e/BUik8fAOoy2PdWaKDue9op9jpHq9vI/oUu9Reu9Fd9KXgc8tWpXrPlmf1pLSMOUk4NBtxFQnxWohaMVFUGYzfhvRo39WAk"
    b"w0yvUbpUipJP02WDRKUTmzKh7lY/6O2zvr81AquHWVecW8f/m/JJzswdGfin7GQnRUupV+Xb5z5OEqOXEAYVl22mMY1O9cyf"
    b"Zr9z02K2NVPj2vdAPIDPRaAiOLb5GSClj5cwbhy0kSEBn1A7otYNXW3b1EY7PysHwqLpeStwJKxM1W1w1p2vfJ3I7JDnazbR"
    b"ujMgNRot2lSZEs+sscJv1LcBWzQe2dpnG9Akt4l5wMFFCF7K1pJk8M4leazQpjksgli++MP2oKruQQUf7ebiVMlqCOEm+Cjt"
    b"SBZdIX1R2khrjJ+vjpp2hzYaW+Cu4PCPMzZEFHWmueH2kv6LsAM35g4Bh8MmzQeH3XjXy3HaNBLEEBlewd34p/61Ae187EPO"
    b"zltkDEcXCHKjmr6yMJaQwT5fWXacZgQZGwaZCiNCJ3wsF2tC+ndBxwCYhd4/3GWHdeBiGq9W9yCo5cl2BcCNIRBCuMVysl5l"
    b"NlfPscF+VM9A3p7VfVu1KNaKgxEYEgplwO+CwAhV/wB4UPbY2QTttosREEg6JhKtd1UpQh+eiKXcVEps//f2lOy9PSlLaBSy"
    b"/z8pC5vqiHOOO3H1eruq7k/JLoVt3MNpoFuvMTw9gSOy151v4Wret+mM8QkMn1AaXnXJzz0zkNC3e1RFqzXFwX7mVMzDU2e8"
    b"4pbLNFk9qzqeuDF9Wy3KX8BksLZxtxVmZ2kw7Pwd2ZrwoU3tZXFQOKWkxFbdj5pJSlVBR5NhcqQmbJd4XP7OTODAMExCsK0a"
    b"0XHJYEyMfCUnp3oo9gyskw/HH+EOSdwErRqXhA46DNNuOrWTgn/tQNENx4FLYOiNlCK5G6ilr78ZUw0Hfg9SZ13shN/YyVl+"
    b"cV/MrwwQ2avDk+bGVfEFYPZkeRPdtdrAwIdlDHUv/cSPq/qA6j+sMEbPVWCTxKAxWbtcS2HjEeAtmZlyDi40tfjkfu8vUb0z"
    b"vqD9ryQHNVX9lNG8aCk0UkaP/BPN07WyMoNE4zpMHMOFVYWW6XS8wbyd98lcV4QX1mb24170Avxw4Y+yYbKZvG203B1128Fr"
    b"x/OTMi9uuB7IsWbau99PDspDzcyyBYWv+MF9rBvn6nrfpGt6cYoF6vjWX0jK3tpYWMKo2epb2b5qvH1WQ/kr2D/gV4fmnv8L"
    b"UGIf6H0DJeYLgv2EvOtnCSQoFn14f8vms3Q68xKqNSPEe3mOVUbkElQHUtPH9YUmY8ERrB5fACYSRW3DtbWrOJ4fetVomuI/"
    b"Oe0g7k+qldBnsc7ZSZ1T6VdkK/bSgm0IBFK1hcpDl0zFn/FIMn7vRIe9kafAkOzmp5DQ6z7Huj0CksVSCogamK0TAwz+94KM"
    b"vxt89wdsIvoJT16/qXhRb1vfdfOrhKHEBuO3gqsc073/6LZLPpTtuaCQy459QBNxlBtRzEJL7ctdKdsEJS8K//2wpHkNIMvl"
    b"K9E0s4N5E0Edhqf3djKXeOWZxTHOuFsBFxcvv2yOrV+pq0HvqGG6k3bgGWdHlrd8SQEF+KQgQ6qH8cYik3GkKzZqK0TnsLO5"
    b"z7c7NkczJzJbZRhhJG5NSfzjx1CyfyhsbZLe3z6oB7KgCWoBEW5ON40RCbjVrPAj/Mv8HFPWHvM8TxSeA3+WD2H+edf46CJs"
    b"vo2beG/9HVMH7si6+bTm1mvGmhYFRYsb1YcR/GZULiOnzH4OZN6SdLvFc+52NJjjFsgIlJ+B6/Eh0CmdFw51+a1PY14nPiom"
    b"dRnrusRBl9TvXQp5A4pPFC9mpM3tyJ0lRb/3JY32biI0Ubfy1aCIwFmKM2c5eswKd2MpXDY2xfEUWiGiDxVqAG/kdZ3F73ye"
    b"NGoM59vLaJyc3ggL18J3v0mEGCbtGT0zwXBVzDRbdGUYyIRJDxCbHk+gLH0cthO/4RzeN3KqTl7ZPbrqszHhO1ohHyAlq1PR"
    b"sHjgiqwmi9ottomvuYj2g64ev+dr1QdlQYPAbwofoqyx3jOUv4c/UTyWaj5p4cM9LvYhOJqlcsamPAIteKW64gX2lO+Ndlw/"
    b"FU3hwrx4AS7OAcFrwfuPDzZNkRBJymSB+DwZuU3UpjTzmZ3svtMbQrjo1vULjZtlVfNSCeIm1u8xXwUrD25z5Hywd0uFZXr6"
    b"iGazrsppTjs9tfccCxpjnrLEpS+hla9HCffYRO6R5EiurXGf9lIdPfUV2QBDfmQn31l7j/sXTPvprjlPbIssf/9X+N1QlBPy"
    b"KNKBF5Msgd/yNjtWvoHMWMKCzFLs1//4ehV8QuxrqYGoEoejZ6PO95eONmaZEjYT4B7HUz0MKLaga1FWt++DN66+vd1HdC0G"
    b"H88tiu6ic9hPTiwGG0lxcTTnwvNz2mx/Ubkg049g5JL7GW55LFED5A3xxDksdSBV+GeNk01bTqvs4MFkvtyNp+DVMHfMOxpS"
    b"7Ur8Zun5bI2/0ccPCT+3rY3bHQgagLC4MtThvvpk3y+lrk8qvZCO4X196MMZiqjJjwd68iqQjY2YPbuCpT6kLiIpPAyMjfqC"
    b"WF6qHK21Gw26rsrKINQbkoHWCGCK5LBuR1vLB0qhGchVe1+eBXWRlaEvpnj2K++nq1XGiEawMA4HXYw37BZpw3VAJ1Ii/ggR"
    b"xPIuLdvOBgDYpTMyhQm4VexcmyA+dcLQTppdME512bc2uV3u0wLR4KmF6bEzl3mhzzPL3Gj7hJURluhU0H3xQ3RsaqdtwRBG"
    b"FEj8MVROZ3PUjFW4kFAuo3cOh2SqZkky4HLpetYzDQKUF9SilBVGS6X5f/WdsYf2oud/bFqF4w70V+rOwo60vgugLAON9+nl"
    b"SPhFWOk8k3GRenSa1Az5608Oy0snYMojs0JeITmY1HMHXQvRs377z+pKEdFSrWRyGGuWz2Q/oFy2YoDSN6ZH+VmZoUUIaEVr"
    b"xf8YWkfVg3+yHjwKfPRrWzFJA5WsvE9QRQqhvxATtdh17OG34Z2TZ8nIeByLbB6K8684iln0GhYcTzIair5T2BRZHvYiesGh"
    b"RAldOpLy0xR1ez60n62owCS4B/0ZuXD5wk9lbNJ7RYs9wRfJLtYQhS9EwDqEpYpuNejI3kqBBpWZFtfE8DMKi5TZ7mRYtgiM"
    b"w8LlPnUa/ARVJ7Ksvlst3Z0Q2tuu6hi9+Y8KckbEZkeuzj/2ww8i1XNFbSTpMOsItlkOSY3ubHKTHGRJfJGgCCW7HNWaD+H6"
    b"VhmLOlBDJxbM+C+jNCosQvvXyY6ZyeBTPj8laY/r6xE96lKyl+Ph35KvV9fzTcxQztUze6ncZfpUNea8LmPz5B4xJ+Mo7nTs"
    b"zZkgvhdI6M+cConGaRPqURHOOhq5k7dZMcwJBBQXU4IUIfeCZZRZ2Ex2H8s1N17EJRUyBAN1H2Y383Zl/YEJZfeezOjuUFWo"
    b"984IFMRkQwdGNu5vjn7s/9ZcNbgyQCO0YAR3kGQUR6MWHxj+KkmtylQkRtLTabXL+BiNwsCspKUCwYp5P8OyIV1r1H+sdPDD"
    b"rbFbSGRwBd1AA28mCG1zFw4Wk7pxEKwK05a9WuViEGqIGBf8U7wIofBdA1oayIkKzcd19zwblL3nJ2lcEBJABwLmzAhB6JI9"
    b"C1cKVnwDez7lefrzWWNiji2K/OoPySCoF6ZyjHDkq0Y5WeFv7ylmPaLebqcroVpQv/w3tMQ7FXyGEqFdUs8QM2OEhQTkHEJV"
    b"lIBOK7+VgAyKx25ENAU5ueLiE0oCloZglDfKoNuMbs/OebfgC6UsjbKG6JKF1iYzxy1IexJPN27bbfCaUHOQm14LTeTq7bVA"
    b"saDjw2YviWmSw6UD/AFkxo40/W6vsRbxP6Urat5ET6u/Ah48PA9GuhLgcmj3SqxvX+YjTEI+bJEGnBTkDSnlBV5IcZsD1Qtd"
    b"4l1rmRooUZy+2Bk/crI86i8spcKwus8AJ1NJ9C7TihWzzbDgZ4kxJ5Eo9+bbGE39vnAGVnR5UPeQ8JPRgQXNd3QLot+ZsNoz"
    b"JgF9+qJxINJCY2q2V5zCefiAHI+D31wZzM7Uz4BhVwsqb9shHVw2WShoRnTwrh3TXMiM+5+MKO3R3cY2dDeJTIZTKPabZGbt"
    b"kTc+EjB5Jj3pCGsnivDfbmJzXiiAeWjwPV3SUOscDxYHxfVkDSMeT2bk2UbZKKJ+hkhcaNwX5JE6qgNjTpC72mUTtoVCEt+h"
    b"9ty+QEQ3s07u5Wdu+QdMOqUHXpZWpB8Iwcc/nBMLlmixNp93S2vy/T6XAfckknh8DVbRHbHfqUGJ1alTF60CkHEO7WmAXbbR"
    b"jqCw6BsnsaPNYzF4WWs0PUBl2wVz1v1jXfsmDcyrD/08D78vr4r0PT/pwI5sWqN4tFjyouruHG9k0SR+7hOgWS/tN5Mf9gGJ"
    b"/5tYG0kvKd3S5D+ECYNwBwJqbeXLwUA8JNpxa4a3Cf8af2yBgoTtiOcSRrBcNVOseOLteHkGi24vCo0KdvuNnfYMDcCObpKm"
    b"jf9bnZfYJlpXAVO7oW1oGtnYNnQDCSy8OOcffq9b0IYqPjccvse67FofRvIVdN1PEoryhV7IhQpStTAj66zl0guJ9n02zBpn"
    b"zUvW+5SH8Z9iy2/iNFi2V73dzSUbCpmclisUMGdMzljLwHvV7p+ZcsH/5xUVehRdYEEco06QRgtf2TMA9WE8O2/RyFVD/PjG"
    b"yv5+ghcmx59W0BIbEMaMkBdpZmyqNCxEzpsth9q8wJgtJDEa/7Azz/bCSpQi3Sg+S+TeOFOL+Flf7x/kxmZ2hA/CJJQ86Ng2"
    b"A+Iwy7Yl59eUyDNqiqyjWAfASGFG+JaJhkJ9cNomXfg2YnywVeZs56XjHkX1urswpzToUHvMh1538pvKKVlixDgGh0co6WQI"
    b"UIqpqQVK2Bl2eMYAWp6LB0WAM6ZGPfPmiSloP+0jZm1DHoU4mannbAuW24BlCbpBaJpjGKaIcZ+BKjUHMCXYC7A88IEsSfxv"
    b"qc2q2HvbyjunUxhxcO2ETZskun/Veq9kn5IUkijLtYrI8kTnBTS5mDjD8uNMe4UP/g9GFjyYsGRJKXoMwmmqoyZgsjsfOi9R"
    b"KboKGjt2GQVy61osDKTe5XTmw4Q3UelQmme87+HN6XIEMHMFADMWK+TssE4W1WdEKMtNuQWChd6UaZ9OQR5BdShUVEG0t5U/"
    b"15NlBNiXdtC/xna0uX+brjxL0Uf80WOd+CkaaoAbokze+2BtPYGXO5eETeCeFH+xTBBOtMOxmDjNfcpUaWngtyI/GbhiLXKn"
    b"a0PyqD5OTckc5PqqD18bAwkXzHBK1oEbky/6G+8jXuNnIEskvXttZWa4sbj0Iq7x6+VKuHD2GfhCIPQO/NfROeMlnK1adnRN"
    b"1DrwNmWNbi0jEaLSqMpa6hX8LxlpMQn8amae59g4SS0bsWpJWy4b2LhNcyjdpLMWvALImbtP6oG/+6z3RhZxgTPFtGx2lRFC"
    b"OwORXpNkXK3EPIO8aKoQiEj+VFXZeNrDNTqMrbVNRkfm1nH4yA3NLb+fKjjna/xwPs+B+MhZbqAy2MhQNpy4f73fA9UQzAdU"
    b"SGzoTD6MzIHKX/8LxRwv8c6LlNiTxvJLIeiXZilaBlsxgp3l6C6FGBSsOyo8lXDW2LVApOpJ8+kMuxrvqN0B3lf/sGZZkFlI"
    b"NATqcGs3KEgvwlFEm+NRGEjgULfmOSHAr4IUEcJnXJL2u4G6buFuUgqEtrifmbRF6oJ2fUB13UrbM9ehHxZbAVigGEbga1eg"
    b"B9CSPbXLdIiOFdbuh3cMrh+m6Lhlqz6PI65a9BvD/Dae2NjpetMrEsQ5yB3U2SEacZfpZ6ynjWtOGSEfIIB8ElP8Dge/YC0B"
    b"8MIIwVaGB2QB4I58haZlUkvSosf/uLMdr7n1HEhB/ugJ29ERHpQAJYp7HDAAD097kxM5z7NfyG6YstZDqktRc7YyYLSsOeN+"
    b"VjjD/gJnFMHmBixCcrzboifRJxsZi9wD/bGaencCbvFPtEnmgNiWVPgcCiYThOAFF0JZaUDdROuwRUwUqb7Wpx7itbDlIcr4"
    b"3EfaAVNy03aR1mYw65VOEZG7S8Tz1dKzWZFe63rr3K3+IBgImJVJiAyPEpF7noPMNbv/oJkxcyFl6oXTiZwriTuchzjbFeF7"
    b"qBgvRbykiGSoGJeu0QgO98/3pkYWOd77zcqtkbGztXVfs4jVxYX8dN8RD5d7jWHs12TqI1s4XCy/u8GnlZzTaqfxeXpEWpQt"
    b"d1YScl5h89dJxoDZas8nPIkmCArNDfbvbu2tMK/ZObpeyTES+D7/DqwrYmtfxNRs1gN3B4sRJ7D9PRZzD9LPi2bbOPQ1EmKp"
    b"uFJHHpgBvZUZHLbHNFy3xPUeQp8UrVmiInBsE/nAoHdvh9ATnoDzAwRprUnaHp3UNFVSKfc6IeM8cN2c3RaXvVCQzBbm8eY+"
    b"kzlwiHGLCnUMuymGwL4PLwjfdsbQGR18ApXEYh2YIGqVkn7Z/h/nCVCFwCe0/cAD7GkXY0dk64UeQzFT1qGDP+Sc530Kela1"
    b"AXNQJ6kwf28/PCUGYL7yEh87zl6BlJmYa8bn2uO/Vy5Dl9bq9kM1DcuFyrndjvWhO/Upre0rlMrlW4Wu0bKjb74e8CV9UZvi"
    b"uqsPTQ5hBzrLUP4DNSRiXDHSRlYmp0hgio9Ce7MJvJ9EVOKVG0Rq44eNj197lFuWJ++1SmiYEtMktDFtvw28s3fT4sQFg/YM"
    b"WQREgb+1fuF9Yn3CfqHhvJaAwM5vgL01l8tSStghRg6jb6RHUSluLE5+pyfHyPAk7W2qsWcHhMrXkbYzXa01EGJM5enc3QL5"
    b"oKKchdhb02D4ETKahZ6S6EcYqp5cmsIRzh1maBcuBzBOrp8Dp0cuevobZErwtVg2DAtFC+yAZgApXxPlECjYy2m2tVLwsP5L"
    b"95ghLbMMJm5Yuq0sc8TOP11u7970IBKVTDLKAIPPrG3M4oGChiHuwJPys09mZqr5PKCgj2lSN105ZD3jWvLE7XaspC/kH0L4"
    b"x4MPTySL6UIpTJRxrPO672pYybFfwxmwauBPB5gM4HMymLbwEWEFrO9laOSG+zUnfWDsWgmJGwiWn3Iq+1TaJEOCbY+WKYR2"
    b"jKRmVT5peMQSOzjeidbEEV6P/vRVZMgtStMQ85lFN2AVVfZqQm+U5Y7ZTc2gbovW5dZEs1SGyp8kdgYTUk3SwW+WjRiFiVaI"
    b"PLk3ILeoZfKF5lYcdzwnL47Ys1o77TEY+wDIIHeAf0xAy1I1k3zGaE35eapDGAY3YQTEot+7jD9hAb3DhUvTek0+2up8m7pb"
    b"yf0VYUVTM1aeujdXahYLZLjFQIuPWWtA4kfSWbrcvWGOySB0fcTFyAFt9I3JX3xMteW1RClplZLaCBloxeH0IbIqXP539Zym"
    b"TnzkAypPr2MWU8YLM0gImOduuMMncvAh2vI5kCiSG3KMpBvxzbv7fyguzrHd6jUZVl9vJO4U49HNaaEOsuRBFsea9HtLKqZr"
    b"B/4KQVr7q+iXZtvOLpka4dk+wySMI/v3b6t97dm0E0PY4dpSJ/ULmz95ljfrun8gTQPRkw0GmYWh4kcGbkaXBcyhhsXOnS45"
    b"kQzsiEZtv3WjT3O9tOR0oE0qk+i6E7JQGYu2OeF3mwlEUMzuSmXdwMf1BdFP75xdu8wMHUcYV0T1B5VJBAH1CxOALWyjv0Nj"
    b"wiu5VX2pLP2jyt1zFXlHpGh2bOWrHbnbp9ocurbFNR5vjhtVOwzs9LW4E5DUSi6hCpavOmRy3JsIvuNnjvgoH9V/GoUknmGL"
    b"89L4MpaYOBcyzWlMmm02nBhuZDJJofkb38hNt5mkNmDROC7adoMpCDHR9PwdGk45hVSJurqqUgJDB4oySy8+6jms4w6OaYNW"
    b"B+jubSzThTjL1UK2iKgGWbfmlq+7eur5x5OHR4kdAphRYYejWB1Z9eD2ZxibaC9irO/LHYF7hPxNHfwryJPS8mxcigO4LayU"
    b"MJNhgzCCJmqUGOY1ZWu5RZI2FtHP1n2peRQ3BFA7mMMcrUvUEj7l7XIY1BAI65vebp9twBaDX9iuNxXbKT2eTf+u9ssKbLJ2"
    b"DsDT8V+7vLONnL3gYDph8ZPRb9V6qfkyB9QiVto7+rwoGGB9djhoxWT/aWrS57iT/nY/R2zO5la5RPNq2pPpGXzP7Eu2yCw1"
    b"4jTlthr6HoGJGCkscz/tMYbiqDioGwauNlK9bGuGRO7gLtnkVIiGsfGFnUrezgq7J3McnPSAsz3iqs41X3vE5xSJNhXrNJYM"
    b"x2of0Kdo15rpJ0hPfwJ+ksjpwSEOlUyP2Gv7+sNEzMQn6ruQ94vWJCky+POSkNruzM/qymwL8ApIZcuwx+L7J/knVwZx+fsa"
    b"hAu33JJTc4zpGLRDbfBHm2PDyirAIMVzWq2oyi9XlEG6/9vBbg/gbPftv0SPZC9ycLNUrbtW/CLqz5fmgX/R9wQ5aEfCYYxg"
    b"ByD4ouhQIfd55cxgv0ulUTUFMUD96/bW2MfAI4vjQi+GWg4Oy8JF59yNEbZh5+8OuUaZXBBYru/y6sQ1/2kCtXmGYZujFz66"
    b"LcSB0Gn3t1z2XP4Fxy4myQ5sPpahcpi+VFuC7JY5ocOpb6XDxM5iGYpR2TMpZetXTl/yvI2PElBCFfyioyybiZyf1nKjyp/C"
    b"a9zabie46Yn8Ssmm4Hp6SSJu0nTCnBsXWfJhP8yrDsgR4sBg79o7zTkw93mth1rrmdlRP2qRHNdt/eQbmWoxN5TL8M+9JgLq"
    b"C5yK51ACUQAGQUR1evZBnpaV0PYfKXO6+s5SPx4cWQPKdC8qa3g2Eaf7UthtDNf7BA8MhmIAvCKgX5zcv+LkilF9c2j71r+A"
    b"FvXo36XxuViefaNkLX6bIqiEyxiWBArkCPcE+7N0I/tN1bi6sE+c7d15fWUcsDSdBgsLWbWPjokCpcCOm7uiL2RujfSmbJMt"
    b"KMl+NNzmaGs8p/KmzNevi3bliM9J6SH3edep81TcKdQ1WhzAKtq/Vx7Dx4qeV4k4MH3ZtovsHEebvGB8b5+DdsttxBGQh1lm"
    b"TnZ/F3BTUYYY6umg53jj5kfhmugGtL77V1Tjv2VPumwBeZOTBmAG9OlcEwnpjLifsQ9celV08QCEKrNrAxb3131QEwFya2n7"
    b"wAGPloS+BwtKVIfScK9U5RxW10c5zkvApbfCQQTHPJKZgIKiCHsHN0p8N2tLPhFuStyBGXi8O0HzI6dH0X1LkHDJ4vzgKuZ0"
    b"cOdtSuUlaPEqDEBmrlEgcOEs4D2q1t1mSS2twFGIRmKDKJ0SspNWzZd+iW++FqrDWNg2pnfbblq9rFbon66n0INS9GS5KAjt"
    b"ycaOoEVolOeSE5C2R8iiEjPn535u+DZ4G5B6Ib0PELlU2T85I+567ZrVnAW873Wv8rLVq2qOutVOetUJQuDT3mSpM8XGzTPt"
    b"uZEk3yQeeB+tgKqkkiW1dWlaXsunhJ6NNSEGmJmSXozPSif7O4a4M0av2mbkV9TlbCc0eS5kWG0mYr2lCFUO2Wf2xctt01j/"
    b"+QORpbFUrBtTVFgaYydIzyZ9Sm/mefkWpraFasqdNtoaHbgsv116vIdKfe9o5W+LH4uofxx/Pe+IWmHJunDRq/c8coWo/nL7"
    b"sxOlgSGO8z8/u6fWhU+CcQrVWZbvw83YofXPnVf0kCQNMgWiILZVuX9KJxbN2NroBo8ja8ayB22T66xHbfDpZV5L+x1HKORU"
    b"cfx29ncTUy63+Bu/w8qj3OTHdAjhEJvkDc/9M9ulSEPREkQh/rgbgGU9BGBNCP6KG9W+gOq7h2jlXCAqs/6A5K/b9nUQrogl"
    b"t1DG76meLAsH8yDQ1GZKAPZAxbphib+p5v/jWa16T0w7QQitOpLOHmC4Zt1CQUyl2YgMUDoeroXMVbnK7oz6TM7h2IDUqt/c"
    b"999oYwZtr0CDFZYn5Vpf6NpIWOpv08Yn9xQgQH0LiR4CwuKRB+F/egBaNAVFQuAQy+U2eGOFo47Ba8baxNnEUUpDITPnTbob"
    b"IYwLeUWuXPJqBPuFP10D9+evTDXYvBUuJQ+zBSJGzqGI87XX0JsjwIDLVKyn8GNe2u8MG/P8JYd2dvRnnG6OAnlQDmpjeEkZ"
    b"WuJxNJNe2TmHDkm/zXrVXL56wNDyvDCCvMeRG/8foV9fNHSX3bdUIcOuAeRGhGPZPZ0PM5L0BDZtHiZ3/skEx3QsiCj84DuX"
    b"+H0FjChHTSFyrdaUnHxWr6Z1t+bG7t01/f9A4sw4/crR2gRYBpi5CHNVZC7e/d9pSIRJok2Y8hQeprkCCVI8h+IubdlC3HG7"
    b"uOOZot1rHI9By5dGsq3KYha2qm243c117LroAXR258sDI28Q225fTbdMh3uDI8zXOpQW3qQb3k4cgdbX/Aps+5Mo8zDuTnAm"
    b"KuWCVkSZMO8cl9iExRMHCxJ4y9s+Jlli0SwIJ7KXlb1wCfRn2IgkLDW+wl2HAMbeFf1MXMeiTSLL05hfBsf4MCjFfvyM0Qsi"
    b"fhnnOt2RwVX2rZJpY2/cO6g1Cc2w2+SB0B1LdDnuRzgU5II/FRuSpG7M3TrXxht0aethCUM9ZZpfo3Ssw9NWZm/GXq0yPLOn"
    b"/Jj4BfqPsage3yOJInlPI0PczH92ySkdZRptbJOjAOJYlZEDykKBKryYF1YoSC/D6wby7//6I/mTMDYToWF5xpLkBdovz7hF"
    b"rbwH3ISUqtPch7k+ZT+vM2Jf2Y7z/bqBEZGS1j4F++6eowU5v9f6McaaI7JT0fX+3ot8yNcdBvtM1Hl+3E6cVGiGXu773tAz"
    b"+TCO2Nv0GRm6wXPc6IYoRP1ji8plkExfCq9c2uwxnf5R5L4M5GSSdYx/3xDRXhTkFhT+gX4o/VciC6eg1y8q91l/jXGyOlha"
    b"1vxDHFb8zk6pIzsYdVzmngP6ZlyueYhc6xhGiAhRnayHlvCEW5+P4b53n8XTBPkWMA6UIu38DtMYFx7u9q7/43FhV2orT8C9"
    b"nypxR1RVmee4Lpd9bTdrN5uJeUaxwQmDHniWScWU9V7eZJq51PX1jDECnO6XqxEeUfiqdUKWiU6HvBfKKHWMDkd19DUwv2O8"
    b"zX6RSYCY/4w3rdFbP+exy3x3acKZOH4jhfnePb+UPaVN/TxYB1jyJW6l4XDi+27O2ylBWADW/rMuBMhioGFFT6pMb//EPbl+"
    b"f23RCQlSOFEyaO7s4cBkTfUe81KcgEw21lzGOhBluwTFTf/EQRjewVzwC2aIMy53ejkFVROAoc5DW2JbI+vOzdqTxwe/04N5"
    b"LiWgCAiCW/iRRi49BrKmsTWqJIlu1dCwst40xR+IzNkQ9Nr2CopVBH8Iw3HftBHzSk7IZx1bbfGNWVsx4CzrFjdpFSqXFlER"
    b"T85zxzWxs8BZf1lkCqBBRdo28EUpwWnueDUSgonXEZ1lnI1kk+OPV9JRHpDO9NFZDXjPKYsG86RdFJC96II8O3mZeSFXdI/X"
    b"xkpmLvYLw7gYQU67NROwepwc+DoB2OHkg1L1lb1EyR2CUzeqfNnl493akzFHOPe1gL1Ka0a5fXVSd6vmCA0ht7wDr2gaZC/2"
    b"Oj9+HLRULsL3i8hhrd6JCxktg0vUlGEc53jrQhknbdh52r5aZZtUA6gVs5HOi4UMFBYBoRE79au4D18oVuXmhOhatoSCsshj"
    b"YQmPHVfrKUXDpnqLU8BlkfsHdYn/mw3kfrdSgJK6OrZd5/2Bt6Kuxcr3b2kKksvMURa+UzG3QuLRnSVlEoPh/iiIzLw13wgJ"
    b"bGht6fMkg/1y8RtIFY2J0InxFKDdmNR7uOfAu0aAX59h1wOTfG8c9V8gC7QVsUjjlcGYoYxTET3GBZnmS8+TlnrFC3NALukd"
    b"F62ULoQCow0VChxmu5SYk0a6CpMko0mSGaXXhEmCt748V5d1BLyclqyKLdMhWQcEt/nbDoSpvnRa0HlPjFP9g+uYpdG3pQMr"
    b"RlQPzzmFYA6fwu9cLXAmTexMfAHUt02gHmgD0UXWcNiDBqr33Z+dzB043wTaMz3J1vg6jPMHG5qBOWhf9HjYZHNHvRdXbnF1"
    b"zkjP5XUC3zv6+2vgUv8YcVCtfUj5xbQVLAy1rPRNrHgObJtk08QFAxz78o6H4bZBfng/8Cvr6h/Tj901gkQhKjDHsSYfHmwE"
    b"4xna8cgG27VlZzgL8wMX3Zaw0TN9xd/y2PHmn1Ldbwxhtgncfv6HFzCooMgc8GOiAgYownpPcP8r+2Gysgf8QDEZOiF48ARc"
    b"NioGJL/osrJaQjyaSIU1Eb1Ketqd55iq3m0pNqWbhS6zQoihs1Ky96+UxkiD9NNbJRmlSmX+BCkRAvSNYs65WxDm0Cf/+ZlV"
    b"S//8jOMv3yRp9qbfAU+/UA07Pr1kEgSWph5zJ/rgs2XTlt3uS5SQh0DN93YnRDn0YsT093AmIlkE+qo9MtNlUfkRX0Hau8N6"
    b"i3o7nNhRJVT7mFgH/2vJLpjPixOBFw1HGcGNc3QHVL/8wRDjLXbPHkIjB5ogfaLdWi1NNgXRWze9H6uKa0QFJpN52BsiHeQB"
    b"6YuPdoOsVxmEc6kZ1/qckxK/qxnjfikJpWOjDqxC38PJQWEPe1qkrGy686SCYpfDAW12EWMmz0tyF2Qc8e0xkvzwCkqE0xne"
    b"x8ki1dMusSdWzEKsEHNIyhEy3oQWKo+784HFwl8mP494XBsl7f2atfd8RSZI3HoyUTmdrFH+H0ue9i/d430iXAkh/UVSXVKA"
    b"gv47TOc1mi+LkE+6ZG2WC/2QZRHgWt+XSg1/p9pcJT+u3rvAESistI0LAe3oU/ddKWW1C/bDfqc7eDx8x+GeQKSyOewheFKf"
    b"rsbaFGVdpCDuey55AxuDa3+pvJ1yu267rD2wbKsXyLtkCOWXVelcrhoYU/qxNL5OkO0jkBFkz6kbDbUK9FbWaD008Fj3pMb0"
    b"E7i66fLUSE9hkjPanwp63gc0Zj0MluX8jkk68rRE9Lmi2yJ8Y/MMNL+gtR/xUML+RbsRHdt8OavlWmnfTBCZma8PI/0nKf9e"
    b"+P6BhYy1PwOK60KxrdE8RDksOc+gNmIznvufglw8YC4RlYYWYZdefbWVd9+63cQbUl4jJljxawQ14uadaVy/MZN/kUDqQpVM"
    b"loULujpc7THRXxAF4EJnWdXxOWyDamQTBLoG/FWy7hk2mGu7KFr41aZVHgkT8cmvOSQvkyv0PhmLqH+KKzBR4pd8ZqesFNWJ"
    b"9DQDFxUw9TjGkRoAnd8Bncq8EE+1/Nx3w8Cc/WrakhckJxF5ga/FRBMF7Ns3RChd2y2YaKmVA14/1Vl//aNIszf5TXJ0JTuZ"
    b"FZI5vdWOXpVRkU7F93jwKBWkJe4wjwHpmU6rFhDTFchtjqydTZhY5c5oZyUZyyQNrhr7MsKlB1Pl6je7NRUvjtkHoYOoNJyF"
    b"2KNCClXzKHMRCi/OZM7dwV18AMW7C6ATJTMtARYWgbNIpXuCCj9W1rIZBAe7DQJJF8v03NyJ0UM/7bAbSl8lpdL5buwR22KY"
    b"pVCpul3J9ASqTuIXV0In2BVtPYvsgZJ+tbsd5A8RU75wdqM9/ps/aWGtBeYaPyEnXAAgEctAu+TFyB2DQRRTtyf1IOOosrCy"
    b"rf3rDLWtWIIasaKYB9YECEUW2auLqa+QiKQllPA5HO6tWWIQpll8I36S8MZrIgt0JjS9uLtkzT1luiBpS8PW84pXxGSu6N0x"
    b"E6k8+njGJn/NFjGQxRG763nZoNLGA+IYUYXd8E2a3PELfZDjdDVd161MV+8MHrL3qsFAwYnvlhf3sWsN4juON57AbWrO3wpN"
    b"M5SzLQgtXnrG3gDMqCfFdPLXQ8WHjUswOU/NZBvHlf5DnvH0IOc078Q0i4eAe9B70UuIZYiX9wilVPzh+t5WJTf1KrcEWRUP"
    b"nTHtWzsIgZ7Jk3ZTHTbIMO1J8VZzP5bcqPbi8Im5yY4PUrIJE/WakdAxtJE8Y3SOYpZN+5OeW9ArOyiWkOUx3ECkNmDpyhQ8"
    b"JvzBvuOGkdqFefGr1xhZx7YCingx3fhxBuA502frQyRYn48Rj2ISOWkd71gsiHkfX0ki7Y93aChzVCDysMMW2BDL/50z8UFv"
    b"xOQ987o3bi5MeO9BaQROpgtJH2Du963hkBzH1Jc7OqaGcpl56wM8IeIrs7JhYyqFMJxnHKSriCA94pBBcqRiyK77IQ+h6HpV"
    b"PFUlCjSYRMoNOvwjxOCsqDWYodM0S4R8yKm73y07/48Ds6YLmPTWOZaelJMO1XQrEk2JhFm9ZzWO5xJLnRDxo6BLMJhPExT1"
    b"xUVz7/N+dzn0VhAuWDW/YErqbwkrlU8+OcMnZfVl5NC33e2bN3qAZXlrd4VbRV78qqsDOvv44IlubkkoDHWx8VxbR5hXuQiy"
    b"Xehtk2FYH3oDZFYDkOgcTsa0NuX76V8EhFD60vOaLX9vKFUOdjMMHJk63sYJXoulXlRtupWZzZii8HFb+8g1Y7XLYJwGQAlb"
    b"kGTBd4xhnYcAEXfh6Q5W5UGx0k9nqy+cfNejmCuwkz1kzgnlMiY3laNA3X9KaXxj/OMkfWlGPtZ7l2uieGE0QDLzJ34jUQul"
    b"jv5Ar1USx0QJ4DC0ieypp6cLPC/9WAxv/WpruOMtLfxOazg5Zo1lnd832uMh/jscGlujN7i5XurmUlzl/auzp7ZpQYs/hhub"
    b"GncI28EupUE5As4EIMgd+vvclm2Rv7/CwGunY2E2uZ4nBdwmz0pQ/K9Oyv0jDouNu8pA3MN2hM9JpZza8df+DFnZkksCR7Ez"
    b"W8HE/j8bhLeMw2iTDjAeG7uQwTvUwzpD7g0dHseJH4SkkD5kn2scggV1TtI1U+URfVxGw7yDRCKX8vrTjmPg46BCURwZXQyR"
    b"5lFQlfbJdqmc2mE4G3VxcFBcAe9o1UC/3Aw9TFgp6761x9z8dXWIrQA/gPwFXHM+hU783QGosUwTkwb6Fn5LeUVdHsbpV/AW"
    b"2jv36CLdrU05FuaYK4T/xaDYTHCHBXfKV7kmHC6eyyPDsWLXUc6ZNjZDZrFVPGfw1RwkCA+P7+wieQt2QKsBS9MFwo8nD13a"
    b"9dLMPHPnKDE23Ql0XZq7Ha6+yoPPQ16bisF72MTBBWm8RMmDc0qf3vBVBHBiqtBiOA7z44pYPvejaU0gbzB7pGvs/uPkNG49"
    b"om5O8xTsGvY0OkHg/lFRobYlqd+L28BUQCBKgQz/aIN3Net2oCsMSBqIfsxeeWVEYjOfIEtpxo3V6IooqBVB7ixYUDVhSg7R"
    b"9v2eGpZJUrY04Z9E5OAC2RH5j1CXuSzpLEC//txhk7XFXyA2lm31nDkzuEhC+LNvNthTHDgEkNQMRHG5J78huLeUJqDbtkve"
    b"u0gv4VxJAReLVnOb4cNzTYdcInOXPdnuBls5b3vgMnTYLEfX+Qfqon4naYhRt34HrjCwe2+K38YSni8UhlSDK+Pvw4rgdYx2"
    b"72v8WtuYD0vzFEBdmboui4cP8v1adumWRfYdDBkTt93nDrZ70N3xuH+iXnDKFoPJ26VCxHl8xdMEJzoNU78RZCgXeWT7lO1N"
    b"pkVEiRZvzhK+ZlakK5/LLz3FNsDBq2OvtZsI6ccz2krB9pvnrIpexk1/UQBWrt7K1O494cZy4jFJtQVQlvAVm1FVeHdHh1Gt"
    b"Oxo5yz5LzqScsPZqE8YHFBlT/YX9jmC3FcOgnwtGWsndGzzPOKMZEPXq72pTTcuYLdUAZpF5Y8Btt0Kzh5oZkv0JfSJSNZu8"
    b"n8/Yg4ajm4aDuqvnigOu8gkLxS9rv4YWMouMrbr+a6HTMb6YsyQQ2cWo+3ARpOizrgmKnfaCqO3phoLslgpRhwToDuyJkTUG"
    b"Nb11O20qaYJYRWvlATuWD6YP43I4LiNiED8kkcT65HnSxESOcmCOG1k6T/AC2UIhEvOP2o/oBH6gg/AKhK+tBVcn7gl6xSGj"
    b"iBZPxn/aNqN1PJdf+Jb+vs3JLETNxkMh01GoPoLyivEry+8wuC1nEAsiLbFS5gQTOzusEc2F5jIAcOUfTfoc8YBJ8D9sq6yG"
    b"MH7TzxycEPt6rbWvTUMegHZfcIF2HlRaoyGxvKWHIcXSnTS6Eqy4rNhadui0zHuHlXdKTqZSoxZar7SlIFjjgQsPwAY6Cuzj"
    b"5wAE7HwnVy4YxnzI1Ivxhr6ve15Pkg7DTQUyhpIhQn1EopWgpudlYrhnc6+hvg+MsvCgNy+06TGrT8tAffQXBBkc0m8Ik63p"
    b"iPjHxk2GiIPkIujsSpBypxlppXZytW0uK98WaV80RPQBrRsJA13zYqyZ3cgmN8Kw6rHpJnGO95IPQ2n/6/JOCTt/QdugYfpD"
    b"CG4w7tCPJZQq7zmMcck6TPu//tJNk0YLyiRatD9eq5VHC+f2WPL3ah4QvjNW9AYMv8lTaV0c0SphNU3tbWnWS5jkyCgugGir"
    b"GYIy5I7niDzxQAbhHArGDfg2RdgnNQRLkCo14rWfF0ejXusyANnjju9/FbjA/KjlRMGjN/3N54TpLvCxaLEI+HJv0ih4L25D"
    b"LGJ2JR5LJfWDPiXx5E2X9IQ0GU+UFhzkzFMqTQzMgVMu4OGcSPHVfKc5ucCurJTxDkJYgmOmSqziCTt8z9aGBFKURnPH5StR"
    b"/uxwCFc9Ef4K37wrNAE8wHgsTzhIvJWAl/BVDZjB7O0vImrp44UpIH2OqEyQbpgoMLmaXVQpwNsZBRXjDFBq7rfLIXcVB7MA"
    b"Z/z3oaGwuKvc0bOXmdxAxuOHlP5XXB0EKFF1Yhp9N9N3SnGHDz3gE0dDUnyy56ZLE057lRyKZ9oHs8QNQwn2yCFUUF2jC9+I"
    b"6s2CmBNTRO9oFrCL5+ThYX74M3nYJdTi29UrZGukiKUpe/b0W5APjypEnjYYbUH4FqEqOOGWL0S3FQpeESFpVCEVQOZjqV9m"
    b"5DYfzFd7x0P8stPFonxY4MrDWOOejqLTd5x5Sk3ylWrFCgbEZGjU59Gn+u5n+odQh9I2kO1G1bXN7dFuiFTTEFGTrEDiYbUb"
    b"9rePlaaNMjt2LioADOCH4J3TsZt3bxPpxfKYzcnh+TVIgEBWjNq5ySB1i8DycRqcPytCqCT2/vTK44taGkPs4wy76dset2oS"
    b"Tjo4PFvFZ25IrWAsw/zl/Jd53ZFtIDYEV4nfOssLofivmvxOuAry+REWau5qBe3MzTSZ/wsi/Rq03xl9CxvmtnGvLnsLQmSp"
    b"wxTaAvvNw/bFwBkKr9oDd9JfBbz5ev8Fli3vlillxZJIXM87ujNebi20hjg70aMATC8REt0tn+ujcQ/oCTWSnqZtOkigkTSJ"
    b"Ydqv/5dHDS8Bd6j0+b3HRas4ZsJaz/IX99R9sNHIIiuR9CnVQs7JYoyO4Aag5DWLm3bla1sC/R2m8nV8GFHI8PuA2bn3njrC"
    b"3j5hFp7D2X/3SdOLhXO0cWE2BHTiPW7lt9poG6EWmqnYOLZ/wagFlSPP33TE8r5NLZ62mV/KQBRE6ujGfypi/fCDld1KATpQ"
    b"FmR35fmbqHDxnlwIyN7PKkkNLya5fkRg1DRIECvlzYzFChdOkuEh+QVnumkoP1ga3qVcQZLZvyw2uie0pn8hjO/clB60Pk1A"
    b"eImnYRS76DT0HEQBHUUWIU/GNARFQ5zEg3eiQu6B9C1khmGC62t2E2b/OBQuIJThj1CWrOormjOTfK0NzzR930JusDfquOa5"
    b"4nAkFlrO16bHw3h43DoSOlzkAXC6ACt8XohPgIZqar0FXtR7dSdaMbIWKm7c86Wb7bfF5rQ4rgyUXgV6iNwes9GtH0pgv+6T"
    b"j4IgebHHdHZCYq3Ccm9p9kffmYAmgU2qfoTT4ovTw/xonfaX/Mg+Tb56MaqttATw9ntn+rL2DB4J0WsjdJBob521hEc82rSr"
    b"rrDfWipiWnWfxbdc8bOCgC5K30+4xK0dX5wI6SZHLy5jP9X2JRoHmTv0JB1b1ENorjy2I5IMTZ9Hm4ExTluRnRC6xPSiI7pQ"
    b"+bXZAK+pwiebHpiUCJ3giIdp1Wm1XTbFXlBd5l5zS/ULJ2ygX1MEefvP5ttbcEquG2ji8dQTI4R6+wkuPD3o2u25MEkC+t4a"
    b"iJNcoOShYR5PDdWCPWQCsKKVYLPUQY3jMlN1sRVEopXgXKslxIxWAaZsZguagPfWAnrIyIO0EjG6ES+m6G4jYpw99tzxuF1m"
    b"2HVPM3K6LDTw4J4MhHTaX6xBYjjD2Mune+H6l2cUoGHbCPi60DtP2sF8FhKxRrqZptICMswIbrA2y5mH1TuJAbaWDiZFJJax"
    b"+vV4vMCsyr0IdMZzAT1l7LRBG9hfBA3YT8xD5B7ktqPPmjgaLoDORghyzKQXY1EC+GXxY/T+7OsT2zKWGEhD1jzi/1HIsTMC"
    b"8w3V51CwxkTdEUn9w32umIvgWZuRwq5AubxJ/ZtQO2b4uuOys2jlwVhIqS2cEPmaecP7W1F2mD3HcDHFWMQ6IhI6Sw+A+5Ex"
    b"Wn2cbZGdD7BSQ9Tfofl7fnB4K13KquSn2dQ4YW2USS6x+qT6XFF0wygbeD3mw0uGVzrwAiHU8YTYlFV6Wfwy6CY5uxoIaC9o"
    b"ASzIvizTTDPKJ4FHMAkiviDoqI3nSZO2wjdKvlhF5OZUUxiTKmhN47inMiTk6aXjGptLPeDsutDkv7I8q1sRIFw9VtEu13QH"
    b"hLkdhQO/84SBJfQb4Hu33Va4nMzmsyKPyYbcr3T8BQskanoFphjjo7KPhSBFkEn7m9qt4SuZ1UYUf8GJKpvv9L4I5Z3gGVD4"
    b"PPKuPFziZmvl+wFDnWpIYx7VGhm/3BactyuTW8FfwYYHV//07cJnwxzevXp1zVwkSWZSFnwJK48NVbm6WeW2Rsc9d5hFFRqo"
    b"8mMs4TuvPDf+h+1rsy2LK0cRurZdmZZA4fsF2lTl6Foy1EO+wzQ2JM63dSgvTYP9/HK/rfds4wHwIsVZW7EQjh6nPODvinPV"
    b"A7XeN5CxSBiFFzNs8QxKVUo4swbK2e+upAG395ISKgz602ipP/Ts8M+Dddr/YCpQDOvgoGnJCySfz3VRTZ+rP68MU3buRHzO"
    b"kjgaGVoXF8GRznhOFvx515QIRkVdpytw+X/9aSoadmHwiYyGzppkp9p+jY+hdryLoSaZa+FlPHco83EzXULonTBQtLCY7cDa"
    b"cDVKCfNRP45+LqXQEWrEw9V19tzSj4zEhUognmaK02wfL7ON4rgkOVS1aTRYM8go79pnHWQtdrDLak1k3VGTDJdLOSuSm5Zq"
    b"m4nII/jDDxpaDjaTyNG8ePTGDX2liA5Mq3Jkc55i4bMFeltTCqlTxuuWkcpTnJUwEuQS7WWp9i2DrfHyC0LRxJDpnSThKKVy"
    b"LWTxh45rsPHtswm0Mc5k4/z39/UUqg+nKZ4iHBPzc/R7XyshUlQRCJ/o+Rin53hRen3jdcQOUIVuN6TmRCjjGj/79L8060YP"
    b"RX5FIUNSprUpnCzHidGpycXSC5uAPvucy9PNaQo58aEE2FRnaEZ3n0fDwsBaTDp8ejE15tD0smmKD5uNftvYeejYGvs7cQgA"
    b"4Rx3B955uPLsTRPlvK5n2ZFMNY3GVhObp4Ze6nYEbWfLfulGnm93elMXZaSwdU0hYRSIG0tdcHFpoq4LOkvclCHwkTPEpbnc"
    b"JMXRdxsyLoqto0z9Gkif2d9k3TssNX4FVLwB9giCPe5PG0LUjmAniKej8wArWwIEsUdxNixp/czRXnW4/u4l0S5BXln6o7l8"
    b"CyAf1q+wUusVsNsPh/OW+TGspOtuKHWaqjJTFhwD/LmcXY+cXt2Tp1v/tR9XbCvAgmtaS1x0cQ0JCQNtdjldnUUZJMqn6clI"
    b"c6oR6VKR729rH8z1QlVOyHE+f9DsvAxJ47DrySkDxEmz0O6n99RosC79GBULbDoKwIsep7CCEjQPoSFdsbwzXME+48MDkupD"
    b"ZbnZsYR3qx4VnUuP+en8ySdkTRtbNw3P1IzPEQBXGWsTEqtaK0mXvyGN+EUofpH6YIJLugoQCcu9XQgE8hblazfzuwPi7Uoy"
    b"y/ayxCVI8Is7ALFRJoCNVFARz5kdqEm47MsZnp/NYp1ux6zN7qKUG5PXx0L+fB8N3Yyf+wCEh8yZAKf5kE8baxYszQsOAuKy"
    b"1S9/W8K3WkVSEMl6FTzNF4eZC2lfHdNPRCOsAaNArah803rNpfar3AU4jR9JqU82X8hA+RWj4GXzfocVofSUkLSeJme2WFit"
    b"3LviUZb0FrPytd0+SiNoLwQr/Xp0etGQolVoe9tEfKTJ+X72mkGkYJA805Bolkb9KOVPqmLfH1Z/h78q/Fc5nA1/u1l/KV4p"
    b"/mRFec5vadYlqhA2SnwdQHoGadLz+jZkcqqWo+hIyDDPQFnW0ZTjknu5Rdc8gaIVeUfxyi5fojTo9stO1EsKetSUyMQlEamw"
    b"pG/6QiGnbVvNF2PT116Tcavl0qapO+3g9G7OJqDgooF0uTJIbl+vdr4e6WZpUascTVVEhABdAGO4KC51gb1DmfYEmiT+tsYP"
    b"Cnd73HJYsWXnXtvVRP16g6ynakQ56Tvi5sJ4iIc4zprLiPAOCgHTwciYjBnspcI5YGhp8yvgtMe6htthgviJygzf9ahA6o9e"
    b"GwVyBsAFVsy9JZ0IiE+Uub0nNQLIhaI5KZX/dlccznJgIl5KmmtB1DDBoCric5CwYJwmyvMQ5eLPNV43XqYeg/dUSaC+Q0k5"
    b"0qjjgcTM6vdcH4WDEyiXAL7AVsU3ZMenXqHgr4vIlGZDohushMXSI2hmasCVEzNDqjXY2SNMkbOoXdcjzyUA7KaMQTgHxq/o"
    b"D9kSYNjNVSFK13kbi/8/w/zuse5LKdz1HAbkHNeJ4BbY2odT/prdSlYsszWEVUeedh7pTe/HGNBVUakiVS/AQ7o2Y2gB0AA1"
    b"8GimIAJ90KcPhHlczJn1thM/utvG6/NUlFKQp25MAknu1xDxsZbLH4+tgnCD/a2nHlDJzgYv3379cXq6weBEInoDGDvLQYgv"
    b"c1l9345ed99iqCNUpjR0btao3FBAeeXI0YNfn5ebIFySPvG5pJSRTZWqmReq/A2msw0+PdVLnzGVrxn3VzL9UgdnKvbWUIWk"
    b"1syBSWmAkdy2bF8FjkA5EONxiek0Gh/SPuSHlS7+ZRB8dURol3A5wpyh3rvOktlSXMdioPGxpzSh3XwxtHVmzKexjXpZ7u3B"
    b"gNrnANCnUkuOi4Hko0wk8EPW2G0tRbL0yTK9frxYArVweGBmGvq1HtP4FqopP5p6NspeSIwwO3z3R8S11u8fLAxRbTi5ea3L"
    b"ASpXDa8FNK5jKbkY3vt/q2K+vzb6lNiMglK2Hzuf1L5aLLOnaRUIvLxDeVJWg2bqHUckLvs+br7HeBCYeMCMSYVljm0P1ibY"
    b"tkdZuGCJ7l7yILhCXZLs1+26pjlFYzv4mtGqUa2urCLB+IGpaF3mjJdN9sG+Mj3QvEeBby79HBkXL/gWktnskfpXup5wV4VC"
    b"qw5mHJzzX7ZW/iE2iX5JfdkN71RUQGn7r2tsowLZIQEwWi9C2p34BQwcUm7qMUplpQNd5p+QVjRnEdPalxrk+CDGZeByFhml"
    b"W0xuUOxPo/Gukzr8XmK3zlQkFwEM36yeuAA/1qsmwhHtxrx4/sESzFPzODX+vn08pgjc3+B/cBgQMnf61X8PT6BASYZ1SbjW"
    b"uUGXppuKMd+35iutVmwX6IIq4TwHZxzVU4GIzrqq/rpHokkB6QPgw7KnTRoQAayLFZ1hkzdKLyj1aIZ0+ksT70oGsQ3qGHVa"
    b"HXucvsLuccdkO9nzBupG37Q+42AgDeSN7ixz3SrZo25n0dsqarM26GM0q4hp50i2ImovVWk8GdVtsabWUIljGkVVCJNl3NVV"
    b"+FsMzVR1xY/VBnTLUCSjPM76uoOOf+rHTOxRRiBFSaYN7Pz4uK0EOvmWIM2fqqIUX4L3j864QVhA1ig63Y4beFdFNjN7Ma4o"
    b"5N+PrPh7cRsm9TN7OXbIXDhMmxPLKFCyGWmDfOmWIR0Kd2wYNtbxEU3/c8fwfLP8XF9ZypXWbngVTUXgB32/PQSxl9ZkIMq9"
    b"qemztwHxSxuCDZOZ21hRV6Z3GjO02AqPgbF0zhFyL7bLJS1Myv8EAxtjBfo1DafVZNU3uJyZ6nw4xkm8TFOdbk8h3u/OobaN"
    b"CsYx14so+Z+BWi7LOGAYPDTdXdqswpGVchk/AxNoMvvXF0Y+QGLcEEMf7UvqOejTaXm+2hJgw6agNf3F3kT64ghal/33Kk8d"
    b"GSbIz3QaRx+5mC7nlu/xrQaerk66Ssw9pnRhN63xfJPh8W5fo8WElPFrxu/Tx2t65P5OtFfyVxLh40CfBFI6mDpUwAoUtMJV"
    b"DrNoMoa24Seo4DdK0bu0EfQtWilXh8xxsRp8EBfKwFJoG3k0cGZqGT4+qNkXrfXvAXH2OMvMW53d8fOIpajeyp46WSGMePQt"
    b"nai9Vg6EIh9u/EtClj0dczClcI+LHav5SqU4aBhxTyB7knLQNc3cTzouFH+2XB7dghheEQ78rZY6RShZfNT0aZERGfF9Nnaj"
    b"TxYxKkzeBHaELzUR+tFCtHNfoYz6iwub9dRaqpyQD0lbjzxoq3Qu3MWRjwjvQyqe39w41ckqgElusV8TjeAoRDB9SWmBZK7a"
    b"JiblrPj1cizQezo6Z58a/vx6QfT6Dl0vEI99uyjZX1yh/dQr51aVD9khUc4b1aNxRy9BZRVH+R3ViO0Hmn+PFhYjKls2d/JA"
    b"Xm55YjOLYNuwrXlgDF2lH+lgVFlj6X1FiYBwQdtESpILoadKriLzW/IhQaT/GpzCOeNIxDQgT2lwevBA1QyFZohRHAZq2UI3"
    b"/j+6e2zdIGIrwGYnddQ+qE+dgmp2emVgNpLXKefp6v6CNSunwvsVwqTkC5w/MvMalFB9OwiSYRtwrPFo0jHwAkdOEdNMnPyv"
    b"pSVa7Qav96FrHPjQi7kktT2dyCd1yeZZ0RynuoUcTKOkANFwn3WeUQ2yEViNxqsUU29c7nxNgLJUP1VooXsasWAlNJPPtmFs"
    b"IijigfRgef0DHymKHectVomA5okHS/A37q9wDRrqFj7FYU6SUmIB8shkmutkAyhf68MsE78Z3Id52pgxbkhlY8I3abTGyfJr"
    b"dc56T35boiHWEsHiEF8iFaw9hAWnOnip2SmEA9UB7skyvI95xbo5TwzdqgnOtPmFqul+5PBzmnrnjYvitzji6W5XIXdpjKiz"
    b"4BpRsg3bKBbB9/SEbedKvqPo8MVFHIR8TmOSyTfESBXRGrrT3PYGPLfXpPv8UdgBFaUNiKVj1Ilyp7kVGEbLGYRFjAI0/7V5"
    b"bQ/GbC3rcH9e0mUMNXJrUJI0jwFgO5FJsfwNzyDAePNmkcUAFZ6ahY/c6hGWmiO49SflGjKduwoVLVT1qs9dmDmM2u8fg0gN"
    b"1QrHlJ+uHhwAz9Ag6NdlLOR6ezKgPtiZNUEAiX6wHDKjUG+XbszF7wFIPBNHSmeCmatfzdPjL1Ao51bm967XyW+czUHI3V1O"
    b"O2aLTVHH+IwlyavWcVQGU39SG2oWiP3auUtgwFHiIujPCmWN4X1jXNdm0iBxChItoIUsmIbOwDPvE8DDqbn8Y5QlIVESA+B/"
    b"+eGx4WNqvDx+pJOS2R/Z3XMR5hDp2f8QznhQaGMTs+gMyBsWvn6e2zBuR0Zv5zjGt/vSiIyq6zllmKN2e8jdkYZLCk83XKo9"
    b"iL2rzBu7MRRv9hA8D5hmM5H5AxSnQz9Jw+F6vGnXMjoA4QAOouuIM+GyFYAfHC8+gHmeKKhh2XwHJ8r9elobkfW/446O7d9U"
    b"T67Zr+Qmt9ei/VhjZnYDYucEzck570jyHY9N+dmq8DNX3Gsc8aFA4JN7rJGty17i1535VJcb1jvQ7FYudk4GDiyKwZ5SPJas"
    b"XwMTiZcePlxvVnpOxXxi5TNPNsFdspBF4b5EDR9qpUncfX0ycEDqBAHOe7a4nxLdx7whfj9wuDW+jHW0uRNFU4DFY209s1/2"
    b"Ipoan4rs/AB7Nf+7JyaND4CvejCcw5EEFCsVwPGgUBDQkhVJvAXICkdbvm7ZK0cQEf5mg0pXvVhLpvimYaNqF13Di5Zm+OOn"
    b"J9MtdX3oc9DvFNE9ctxCESMCsSmsaQNfdU8M2WiqWX0ah0WWZJhnaEV0Hon+2xVCx5axiQuU8qxfvjnbblEYzjuowjUBIBO2"
    b"SKgoVDloiH6jo8ZZU8xwfzp1iCTG8AjoQGQeSoFmRfR5tv0z8Tle+CzWMKsWgX8dpbG9ynPR6GvSA8Utu03x0bK2iUtNI+uE"
    b"B8dp+AIH99k6XAIV/5WzbvPSg33S1uio233Q5E/4jFvVMQtaao4eteHBx0/jAXBb27OK4CcXNIZYAECM6SabqTSNUHSaA2Ve"
    b"WP/fnUiZuTTC5WVbsJ1XbRANx4pRPgg3VmU5J2fQkeDD06eHmwPVCM3jFRNxnixtK4AnBGBCiHEfyiznAbBCaYbLJc74KX4N"
    b"VYXvrQGhBdsBFKp91GmRSLlb1avwZCC6Dmu166AduEN52TjX0oxWAITBk/4S5y3DPFdv1d2WC2f7R5JpHUVUG3OjH8MLre8S"
    b"iSADXxs4SGCMnJU232JSEURcjjPrcRVVoUvtnu82+2NxXxXx84G1f7QIfvFwxfzQKtvX2HCBM0iv9TBNtwNJvlrvXqiAFbWd"
    b"o74i6d5jZa7ZiWoYbMldNX99dAvnU8JRfir88r68JK+7yRjx9IvSx4ETp/bC1p2ZldCBF0nLajrxflDC3aDJWovX5TqQgE1y"
    b"lKfZESB/jvk8koLT3+Fed2ab82kZykv9Xukslb+5bNNp6cynWH3Ui8XWtd6iWZmIbIHUPHzSLpUIXLXI53E/L3bHzHBaS3Nn"
    b"O1Gse/Kft8GyURhuyb03M5GQ4Fei0eBLSTWRXxWYSM6p/gTwt4vAKLQHkE1peecfbNClP0D8ROnrWO2XChRE3J/7LxiUzxnF"
    b"VgYtTQavclGSBSiMWoibmQdB8HJPtdYNasOVpjY1oM9yb1yGsi3xtwucFs/oeMvBTx9URJ3Tke+7hfmI1auR7XYmI7339L6V"
    b"2TZGMsxRh44ai2nRVISOZ0yO9mxB5Hg2NIKNKUXSoN5MorO5Kn4ydCGCh2DYgglstlS3d97LP6Vxmes8fYo6RW1DtuNdSBaa"
    b"qrfFb28vNxFFz7IhTQYcx3u5c3TiNonePUb+Nxq5uSvJtkX3UQj07wdaa1E2BkUn0gODOHtwjGiO53tZYeyvMGSfL1+dsg53"
    b"hr99y4idY59hPtSC+kYXZwTie09qcMcwoRLx9+BT21b8vvCdFAe9aykVpl05PmyCEZjvlg43A8SPbMmMpFRy9GE0jILZqReh"
    b"ga5GVZWhBCYCEifMtVFZaQamePBw/AybtuJ1lrYzOnhzG4JlkjhAQQuaVSst17rGVFmM8BtcGOB+OKmOGhgswN3Q7BMvlAqb"
    b"Vr1ABWyugjwrBdQ+ZynToTQ4u7Vsou6hpFXQqH5MqH4+64nQfjZTsm9vKgABx9+y5sanUA6ApKUXQoKuc1xKf3EOtC2JTCbH"
    b"X5hF+PfaAP4UPv6gqKO7tlsUAdo+lrLRaD1rICWIQhSt17BPvNfllxL0MljOLEmLAHkEU6ufa1/3pwyUlDh9OaRexSAWng2s"
    b"kWvPIDOXz3ResUN1QIMAm+pG+bZHRpHl5QcHi1X2ihnty13KDP62oMHMhOT13kf68cguZYl/qsjA48FSs8rjXPjkSWLz2ebu"
    b"CazsNqw+hsC53J212ln+5a8zomm/ndEsrphNEoBbvH6tdi/UtP/0eJQdXftmqVDinrGjqXK1aUPQUhgUJYapt5TdP1NSjbTX"
    b"nAWXfXMaIYlvmutfBfOWCOJzo8eu3WaYob0AK/V49oBVsLpFgiVp/C+RVZ86C/81p+86gGB85FsxOM5r2hHWGSRj/FwYjQNb"
    b"pGXkzPhLmY8AQYbg3tJP1U9Dwvn2xHWmCFjhQkQi8GAUoIrtJ/m7Fh1ehdFXp7IB3caLL0z2Qs5gAGd7lxMOl3AyRgvcmPud"
    b"xmHQPTPLcvDLwxTk0kqDM7ea2u1aA0cwW7SxJ8tGXKZVUNhozZDabhoUAzgCulkpRPQLQYA4gaPib4J/nR9SHVVMoUnq13Ei"
    b"F3zPMx1TAHC9vo+TE1IvE3lk/QR1ZNnc7s6974/TOtcHJirgL1XsdoaTKFh1cPPryIMUHUZD9zI6p/NKnogWHoAXUwgRRGx5"
    b"rYYk8XOfPsuzTqJ1I++9/sWTjHGj/OczwuHhQiqhHCyID/DepXlQ9nXnzz75mq4dKdKhGsL094uBHArrfiWvobcbr1Z5S0DR"
    b"YHO87azP2P1X5fUg4v6MPPMRk0gprI+TLfaPQyHm1Wf7dk1fKlzEuU1H3K6+SzbSxzZKBdGdh3dPlJI/j1cPjdSUN1ywLpXg"
    b"qkFyLTjKlecXXnkx2j8AXXxD5HA6QB41EGd1oVd0wU+dHxPVveVyVm0NOFkA21i4036iYSlppINUSSVswE6JR2Hnj/FO7Sdb"
    b"026oLIzUTPrQTuueSUzMyul0YijGHSthk3L4hy3geQavBn4zrRRM+bviWWuBZ5u8fz1eLCI1TjCw8qlzxpjTj+kAAAAnaJuC"
    b"ehXm6QABh7YFj8Eh11dYHLHEZ/sCAAAAAARZWg=="
)

LABELS = (
    b'/Td6WFoAAATm1rRGAgAhARgAAABHWDpD//+vyzNdAABv/f//o7f/Rz5IFXI5YVG4kijmo4YH+e7kHoLTL8U6PAFLsX7JhpIOoTdu'
    b'+H+O2s5sTdZ5snXihwTNC0+MqfGYIkGX/mgvySIcG5nkzxjc3TtobWMleP18N0pfiXdpzk31HOGDJ/sKMxb2b79df9GgsrMV3+RI'
    b'7SGwW72Rax6tsrHVaWQEYH1Jb1aJvoM3jd0VTG6tXMoYyhYBCSVP6xCpz/BGy+ok55c6HYvX+OMCrJ9zIFu2xv5uEuu6kpEnKGSC'
    b'SCJptO09iXn40ydOlCSIXYqzkBDdj3pimp6Re/l4VAAnLAS1SVaLXQDg3X+KNFuiUghk+79ywKdFiFjpmVsa85oNKdIRJSABQNXs'
    b'EnaDA7KtCL7sW9mN8WMw3/AquPbqW9iKX10tctfZF66WoXbbQs8ec/jN53jLVBNBtNOEQnHNw3BXAJENh+eBSUcxicyvux5mT5Fv'
    b'uDbFVWFBa8elxJZWh4TxrCO+W+hZPnqK2hfsIf6s7IrvTPWQcRlBHHEqluRFlypv9r1q8vqZadtzPyC13G7SDg+UVgLlVnyYyUHr'
    b'IzXzv32/wjuScsw04UoZ/E3BTB+pIEbXP1T29iiNjTLSwgEvbGsDutQpA8psZ3atDg3WIYR2GIcHv1NhmtB+4zyLGGpfxdpCHEBC'
    b'e2QwR+P1x5mIEjFo5zedYak3MZ/NsVNnHREwwsvciJe8os5FUmEW0YE18ErMnflA9gVb2k7vA3OpSiuS0Uafkx7AOlW0mB1ac1h/'
    b'o9N/TzuegAdrSMp+yOtIikkf6G2cYOFb0O3lz1NHC2toNtp3FkhhAX5E64zQZJNb0jln1oi74oUUPqx/c1089JghrwpST+cKLV5f'
    b'Fn0DmD4SHPP2JScbB6eAoHGRNufwcVGEu3vvEeVQHge6usIUWcCLrPr3b6ujrPV7ncTVaEuhnqzWFAk6aNSIshM9sJm2IC7+ZHDR'
    b'dj7tRWEqo6Jujr0gbtfKcKGUlSbXKyuvVaGIXruiI6lcX+bX3CFS/2HIKK9O6NhtoqpOFMX1c9ARb6A75I/prFnV0SZf2sC/MDVS'
    b'XjdgOYi88PQN//wsPeFDWJpGQXofkydMb7wdkK8D1rGT38/WKrg5kWtaC3aUv7GVU3ybvi/CfxtmVyHjstZSHmKIeJZq2NIhR69/'
    b'2JCRzRCW+5cEQSToGpsP+TlwHHHDtDha0lIlOnB/5VyohJwlo7HLFHBaPPZYleRkxf+TwGDivyKGvRIlErwzCQHWABtF2Yjb7Faw'
    b'uaNV77Lh2fDtdiGf26stvSsufJXcR8++VzpHkLlf3eBbhcxF2s7fMZCdJkMFM6yCpKdM6VLNagawsYRC5XHzZz+aQ09PW3jLNEOx'
    b'9xy52+a50LDPvEwCqdQDxP0fhWVNSbsrb+x/WPD9MEwSBFRgql1WlQ0GPUfNnXKwbsRpEVVds4VZh0sm1Yw3LT/wf8rVIg1FDX4x'
    b'P+u9R5ZRgHmDyDeAHuVccB2fRKyOnYyOD8+rVyvXJbOuK7Lupw2hk2fjGiiO1JRMhE9vjpOy3vatakktKe0wAQqCbI1e81LCS9s1'
    b'wlfDrsG6a6vluuzqbfpdlgpEF97k9P6ASl4d+DDsyC1o8FutJQKy5YVChCbdPNC8c+UcQSvM71KzL0q9uYPS49oC0fSVHMqMGTLF'
    b'9KO4+ftKuxKEfD48AIJ8cqICKjJh7r0VXfggEOGvp6hp/PA+kZ7lVoU6Z9BAA7/zFIVTCovQJ+Ji5nf/llHuQKna08ewmPG7tsSj'
    b'U7zDPklL1GoHlu7ktpDd/Ub5vmnGN88vzfHQ/awhqeQ5LvKj5y7mvw0ObsA7+izrKR1TZmRKtJf7QLTa5xv8USK61Z4gAzxiYswQ'
    b'NDHTNun6EtgGviFxSCxhddQD4xDet+wNTa5WSmB28LuxbmSpXA+h9tjXSktYi7C+Ez2IGBui56vjIB1V0U+BYispXjhURzgGzcVq'
    b'XRmG7v8YX11pag9tEkLC9tv9xdI9o7o0fqNQWQFwByEt8fV+OD+UP+hBh/epcxNYDXTQEaFzaZgySUx48CWfPDhe+9iQFwTWXceG'
    b'W811iyfBHAHle+NQOPlaBymoKdv5NOI4josJdnj8neYLfNlwIaDads+9yuFBQ3bSvuLY4wjhYH3SGJKJQ7ArSLX+ile7gwuZ9EKL'
    b'u6HUDxv7W6LZcJCrtoIqilCf4Er3mb1IqpiUciduPmrYkg2OhbZJ+bAlqbxxWFt0OObtyd4qNna1Q2FI2HfoGs0Yu1L8UQmeI37/'
    b'XrMlzGv5LtGccbvl+RcOELfvNa4OHpFkozleFrDi5Q0M2QgmRJ2MC05ubNCm/0awgiXTQH3i3HC8oBGERpVDoLuSbmSDv5ViwHOu'
    b'Drf9+o6Q/K0SiaPzFM3tb0+VBcAO6q7fDWc46SXHt7dfWhotcR2diLIyfstXvl6LTW5Rz+dxDklClZaAHL3ODCxIpMeC+FD7vNiG'
    b'vNC8u4NmPI4YsQw/PpoA/aK4w1Z8HD+qwusYPRWeKzkJp6ziS05tHp3wG+m2wd4HnnJW0jpclpRdipKft1sgkTtNotoqHAfm7SHz'
    b'Y6EvJqDASr54WkJa4vwf2qTTeF6YuBd8S+Z1mUcAMnLuvy8ZsUUHeue/PPu2hgUB2GeShOYwbcXnpwTMMy+M+XvsCGIbKuXWfggp'
    b'AV1eo8fWNtFqKVkK7bzsfyY4ZWPlRJXDQtWl1UGpWtjlFbs4h2EJFAYOCwL1GnQdscn1qx6H/vp9c2cht9X7Mw/NxqxvWd5O4liL'
    b'HGaMuAihMpULxwn/X1YdOMquhJwdU/smqHkl1JIpz2xdQ57m3qSBezOXBjZ+K7b81I+q+5Ma15QUF54ffv+j38LzGRbPEkUu2opX'
    b'NZgr/B0YkJV2LTYMGhxUFcTYWLYAp2OSJyqLdVmNGDXn3kVnmEV+s+wFkGUvc7Suw1U9Qdx9dAZnGfL5Pd/yrsji8NKzapdS2uiY'
    b'HItcDTyF1QW73hz/ZtoRl8489u8SRBS12HLU8parFpFtRElHOk9SbjGsTpcOxzu12kdRWAGHRx+iH7VD0clduxj31ZLDUNBQBbhn'
    b'SSwTFYOWOzaMeIt+8N4FPeGtq3Ikj0WWs+ruv+MVkVWCd+lrEohnBAD8jCADMxtaNHtqSj8U8M6988LWOV21Mgwc8btQZvuru2Fi'
    b'fNDncOO2xesSXv5tBviCrd5jLtlPGlj3xfTdJlH1+FYJpTHRvFY4MuVxNfA49fMYAC28B3SOS4XflpiLZ81H303HYeNWfMrKmspD'
    b'elQyj+8m8vuWZwD87i65uJoJC8VQENv4wVReaohmaMQt6Hlqx1SalIBPL/zEyejpjwnkEll7IEPRmxBWXr6Sw9hoCIGuf6ymWKz4'
    b'Amrw5X6Ga/rKyPM08nzL1twqHOWiRBsKtB/kZKX9sZbOrUZ6ediycen6fusE/n2DnvD8nF3P9ptTj07I2KYbfE2bbdbZ5ic66qoy'
    b'm5PDkoXj1onwR1vhAueKqpQqZZL8ay3yZFiou9eeoL8RhrTaDDmb4cJT5+3kp1PqZOUH3J2ottd0r6wUjqkG5vgUU/3P8SpG4V1V'
    b'biBgo4YgOUltaUWyFVZIk0Dlu4ifi7OpmvSOPUxQg/RzDVpN6U4coKAvLzEyixLF3HPILEP6CPoFeHJrcL2Mks8kRpQAOF/XJEfB'
    b'sdXNjENvZomwqxAO/TzkiEiG33EX2FMM9VZ4civfF8wcRfPHwADXbbjnZkfboHoCILtpO+AHCevV1jvneQ48qtb4tzYmF/IYT6Xt'
    b'3I2ATRAYuO5SxPKHtXlQNJVx0qbHmqjrTAxoMxYyCfciBkfGOW2AT9lBVrdyCjIQH8jAuqJixIaIBA7ZF+8n+Jv6rht9o+qWGwaX'
    b'UivmBt/FbSZ1PSs2vVSASXHNge7ygqHhoBNONGd9pD4fWcqhkA195lWxzrp2YNNCB2Qbefe+cpySr8pmnADTW/OFm8KA+Lq2TO5+'
    b'qqCEVyyY7fVB5uY38YQTO8R60BdpsGUnhkBjFrl3CLaKp6I6BMNcvr2yAcRrLqjEbxvDk0Eb9/J+cwez4vWumO2LT1lHxTgvKLtW'
    b'4n0E+gQvMfmDK9tqz3sgWamYVj/0DPxuqwORHjlgwDwRuRousQ7O0PsPjMKruNlWuVR1O4ss4j7SzRKnA6e4lv4g3LYzwAXZX6/4'
    b'jvJhjUXVINolXtw1kIwMe6wAPze0nvbZR1KG8/AwtDIEUrCm2NJGIBBQDSPkYJDS4bZm5i6LpyDVjWknmnIsgocsl35qt23ADEUO'
    b'Ei3Pnzy7mopQo4GoKkV2iQJYXlUfCk6kmktUVLxYShF3BHFSGYVeswNDahSrjJAjJprSo7KpxFoHw+n6VjnSf2M1d5svzrfkmQWs'
    b'HacHUAUyWh8vLncvPS7DyFhT5UzhXteVW/GhlOuRPPcflTMmJT1NDnbwnXNRVYxqvgb5+6bwSask8zat/iC9aCULk7xzWBg3WHzn'
    b'44Ru3mYIWDC+qnLccDpqdAkqE63Cj101Ye96cdZTF7EldA2CPcrsr3j40q8j4EpVMJKQQY2Ap3jOHPRgIgtn+y0WhtX643H/NRH6'
    b'L0RWpCgo2yq6I0DOPdd8SqmtM/iFvn+KPPc7rtm4a4/Pcm+3bsHU8pRCM1geLTT/4thhptkok9rvKDxw9uGDIcc1oDhaNAmlwZTR'
    b'ctXor647ashuJAitVkKQEsniObg1PobDpbsLPaFgsvgShxHWrTg8aCIrxnFzfj3LmHMGuMe/ojybn85AHOVoHPg9fOAb6AmpI9sd'
    b'pAhfkbyjYXmMA5l5fdYSLM6fGK4aHHoLowj/hlmngpkgbB5rFkck5XrLjdUZMUfSkUOqiPC6W47JesEuI1Q6oRVvqEhW53Qwy6a5'
    b'nfzWucn/PLvpdoy4PJU95Dq7Ybny9rdBUU3EA6af30lepk9EgFuOCc3naB47OR+mGAEOEJDUWUJbZfPg3Yny4kzjjeNqqdGY/JQv'
    b'y3EkdG5OxNyDZwdpTX0zfbbBpFm8dCL/4hDTGl8rEnGM8IqWG0erKbWLSnojSlrSU+uA3YglT1jBKqrcZQD0rhO4psaPDwcqgmj2'
    b'uFe9vUdnN4RzFfV7P8kLQI5cWr8CIKlIGi53WRX68xB4e6fyrcgdeDmwXGDuyoFt1TNRDhuG60nNzTNQ4Injy5eXBsoVIlZqTMGk'
    b'SRk4d6WOQbU4/SMjmO3Kw88CsTmajngTo81ARZk2EQ7p1KYmRM4c1HPXY2HZfWeNGcpTM+P+qNa/meSNtEauYEiJImhd5NipVBPM'
    b'zLnWNSQPVMwLohGQLJyCHRCPvBImnPm1ICZW7oPE0RmQHS5pinpz0mpEITiEdctKveg5ril95f4uy0KZ122QJMK560q1NGx4aIkg'
    b'oiGK8chxREcho+K8CnhncvQl6G4S3ifU8JKg1WJZ6t80reH4v67PttHJx2exk2daUwBPlfubZVzgRWgEzA5NGuaU6KRBQkIRa5PV'
    b'IaFdNNnN9luAaP7SV0xGlQgnWSH8rodSy5ThwyIKnSorO1gmdnB9rWmd1mEVk89LhqGuasBIpPEu6RqpLAIftRiYMbAWXmy0M1p5'
    b'NdlWjbw1UN2/5F8+6jtQI868LZaW8m45Suo38q2nbWiw5IKT5qp3IlSzRfdWhsFdnzPQDGuqC7EqBN3CbBaj0n8z6U5SayS3UUE4'
    b'SrL6hLJ7g8ZBd3qoIIYVABO3beBrwSW/tv0uxldLXbFXO2M9zg4Nrbd3NXLCbdWOgTVVaJRjbNGnQEeTV39eZUXwkpp2zR7RwaKZ'
    b'iFPtnvr1L1Z998j2vkmQQ0N+y3oFzjnRxiZKQ+P3prUd1lchgdMBXQQQebkS2yfsKfgmxeXrdNVriAHOt9vZF6hIWog/UIrnkdGv'
    b'peY4becUMo3oTL4VsP15l2RJuO5VouFtka0cek/KWKgI0pzM6UQUkX589GgfZ8Xk5r6gwUC/CodjSwU6up2Bbd07oQeNbF3mWmZD'
    b'SofhPNc7/9FoZ34KOU5hpewu1e2Rus4WtLDDDA20we8neBmu5R4S0MBVJJM/+qmY0qjz3K3HoOfRcTnYUNq+fEVR7AZ9toiE2CPY'
    b'akWn8rEgxL9V37yvCQj8qD0R02Xd/ANRkz/maTMSgufHwjTbYEhHHgjmB7iTQAiK4YC3SKdGHv+w5VmA+jp8uRGOP8SlkRPuv6XQ'
    b'ff6dPba8B+mv+0GD2NN9gbXfVVB8lcsnH4Tu675+FYnPEs4u0mZJBA5LL2Yqbopc+BC20zhKPqilS0/OlKDGJCoCupYMvv216Upq'
    b'5+0F7Iyqo4I4je9KBuThtydSuKz74HGWKo1oOrwi0tnDIvWsMnH3pje/xHETJMR8tp1JMHyxMDQvC8ZRansYP6ZPyOuiAJzRCmwY'
    b'j3hsr6k7swPM5guwhiQ2QQgs7ysHbZ/MkQ4vuAAJIrjlTdLs2ikzegRn/kMBtB8XvjwQ0y9QPzLokQp48Cbf7fKUHxK2eUX5F21S'
    b'g3BAXxlj06abfAc/jyp9+f3pE81TXJFi8zqvV/XP1SEZdvH9c7+HUwpRZ2qSDjg/nmXMhN2qGKuAMAteetJhUztrbRhuk6J91NQG'
    b'I5NzM0z4JYMCHM1ALjvZCIWTGDU+SO63emQBEcvHbO3QMfAgjJll8Kw71zE6npOm6l2rFw1GjOcd5qIPNAVepCDQZZc1invumMHZ'
    b's18fEfztIby/lo1WR1k46AQIhrV99/ciSwlxZWD6bBIyv06ZiPEOsjq5V2ZTGlaPD7rJmJaSCPBbC5yh28aN2axUAOQULQbLDHyj'
    b'gLuaRoq1hFr5rzdpQzk5jUG23DGyyEQQEybGUgomRg4DQDYwN/4FcswglMbtPAqBVu0w7jz7ipgK5FUyUyGpcRZ9DQpYjSMt3nNB'
    b'smozTm3pH0pIa9dlHpS+tjkU39Dh4oO/UFg8qWAUidIlQ9IPnUaRgcPjlXnpH5uwbsBZ3ER67mNt3X8p81njaF9YYrsU3eClhR8b'
    b'9y+ZhtUkOeLijrM/riUUPxMs7EXojfdozufoxyH8kiGo8QX7C6ipqYtAzXuTKpl5jqB0j5AtwYU5hB0s0MmNJwgTNeaILO2hJk8u'
    b'1sQkWLEbBqzOsD7w4uX1KYuzj0Eq1YgR0yoKk4HywWF0XmFjyqiqoeKTB2qoGMLhMjVYSvL8xHrsEWwgew2JFe9Gx0AM0hOzbWEM'
    b'I0FWZWTFW3bu6nPYCBJZTIR/WZ5qPDP13s5Z3NbKnsPW2D8deECO1SkHYiFOIcm1ZPmmfa1FgKLu3+Hh+yxsS6VQc7cauwDHPauj'
    b'O/TyEqpGYJx+18Lqx+SZo8Zby/zMkK4AgrYLSX1fPGNtPVg/BBb01CPLNK40WSz+LjBqDCLwah3MzVVGtzkBL/DxhH0cFeh3ZGPJ'
    b'4etG10OvQoSit9i18gkj47IZ0U495lkk/hdGk78cQPUAiFgsxijbm1YwqWhT2UMyWLJIEL/z4VV0ySXsqcKvlmt0PTmUi4XBvA7T'
    b'siUs/D9yLwhb2naEA6us5RMasYLeviB7SJ4Q1S6oywuAzG+j2bIP9V7lYtIKTaQ4+lYfBrFEjB+FnD71HO+cSAtDviHMqy27nqe0'
    b'ekLUbpBQ+C19sa1w420V9d+VbhDHR9tw3lxYlpPL0xmkMyaeIOeScvMBfdOeyrbxRQqeG16OXVG5xnQGFdp/emE2+SG/1UevLwKR'
    b'ZsXK/LLJePddLriGAQfGtVvm5b84q3zOLwoN9H4+VDsTCx2eyUMEPLwTRgTPccMfBboR5X3OsMErOjSCY/5dgmgw1J7B+Sh1Emlx'
    b'47gIr6h2bLlWVgu1oyyE6n2fU3J0bxPf+iOGYI4xm/zPMj8tA1qGEx3YZB2Y8OLrqMA6mdzP4H7apQQEXrLDykh9EWzbPPso4kw4'
    b'L/9L1gOGdMU0N2obgSeML9s+Fn15x1oEmN5mAsJ2BXBmzn0A2qqhJPxS9p0/D/qi0L8fBU1jZEpYA6IFuwblQ+fZg4HGnyt/nRBa'
    b'WZgKzw0iA+nVvV0ijOAMNtV/IIwiFqZSaW6+211RSvx+DGoUD2hRIVjWRO2360HIaGCNqWkDSe2lIkuf25QIN5ffqt/9tFjXFrxP'
    b'vQ7tahyPApLwmDhwyZ4aSV1qhghKMACmHXj4qk9/RvJ4L0BuQg+0uzfkaBh3fniQStfQpyi12fFSLG/rL2PlFx0jf89NeO5xRRCo'
    b'X4aLcFtuZbTy9uV+qM9zFNovk87XS82FCTAjYaYiiYwOguGQfNr/XozHilvN3a8VMwl0UxTbPCqyAARiipeniPCYTSaMXH1xihBe'
    b'osplaLLpxgfL0zpCasE9MiWF2M+YBp2ZxfB7CxK7DNbSpo1bfsUa1sK+JxEMlMTFvIQ89urEZKztC6VlNFv8xsIt2h2CkOxhPXzo'
    b'k41wMRR5SAe4hucTDAT9UsD5bhGTZHfp2iztzq1NfJtT+m7KjGpeWsIjcVicPRQ5aDxgaD8cjyWKLa2eVgXp0YwfEVfPqJFi8SO9'
    b'u8AxhqKmuBK9FTNVxfG6MOjxat3SX2ZYqPGb++9pMrTN2mYZXq+vtrQWYKu39piA9RjfVODt91kbuGeJqYiBD/i7RSaaWJb5ePOQ'
    b'3eWZu2nSn6QxdF3EjCFKTWGLob6WfecpZVOYidFSjCN6EdKq64VnecMfwR39GmtE195/mKCK1ucJWZ27L5llwcQ4I5BQ9zTDeOn3'
    b'nPGfaIwv9H/+tuPWh5TAldoNwoz9U3EzPrPsgcGUd9xLay4FwvoUhxeli+oQX70rMAetOiz0i2plmh4cUKOIuVxI0/JZGyBFgMOp'
    b'yn1k1UacPDc2AiI3oe2RL/wm2cDV54smZvYS5xbnQjRwK9IVewglLxvk3bX4/dNuA04JuczuQ+IzpcyCXpWVxzmgtxZXTEZxXSVR'
    b'1t9E+UtilGeafTaXwHbJ1dgSZ7kfON2FlFeRqT7gecSFg+cHawOu+9WuRhmxaepAVl90TB4xEm7jEo0sBe1tRM060hB2NzI+OBnk'
    b'LeJilXygfjelHdiOKLvjSCFctY1JJ6i/teUMA5RLI0X4f5vunkIUSrITojzD5+ZXbiZlDt+6r6V4qt9hHH3t2PEfxcvrd+/4Rexm'
    b'TK73vtx/3sDiWlrzcFKJ20MKa+P2uNOkLM555Ju7+VwRM3FHTIEfU3VPDKRM7sLm0G2ykr86TvYqrmbmbItbekg78eUbGJtNGUxD'
    b'S1RkZooJ6gUPOR68trSMd4twMAdSzHhO/2t3pKAtxMk1EoQvmKG/saQymTEPNy8aTimumvW5+gyne23cUIObRvQB682c6VpV2SLh'
    b'UUqWR1NrN8OxYjO0lK4JNn5HYS6JIFMjELDjN9/PFkPcr1aqulzbeQACu6UfxGWK7Y46KG1QLg/k0KbxxFA64pDPo8X1DIqjjH9u'
    b'7kHTaqhhq7R3XEPNTSq2LR2dQSvVZz5kbpbz2p7DhKz9PcflnCclVm0WKtdvHV+dqJN6pPlRnafBLfZ1OH8bh4SCNMZX6zyrEWc/'
    b'9Sq0GjOiUjsJukWl+jWCdC8LEu0AZP1hmOdNkMKtXbrFPbW8OqZSwnUOVf+Y1UZ/qM4Y+yo2fYwa32iipi+rng4/0ZpeTvZluTO5'
    b'QQi9PNjRXCqe1zzjqUkRGKgGDr0G8J9jh23p3py6DPK2S9ECcWTKV2rkfuSQJRMj4+J4PhhOhxAa0ll/YR4tR+OzOZUpHP7hMMO2'
    b'uyQx+wXIP4GcIcvLb1VpgxMzMYkGjrEvUJq8I61naSx0bN984qMM/bNtP9TLFANyFiAe+aOfhQevmW6YmxTzmewwrgPvJ5FH+btx'
    b'xorD5Fce3v7Q+xiNDVy1G6mXtm9hrZJfP5YGHr6I8YzQGQArX9jFi8sgUP3hj4aZIZOPP1rsL2Jlaxrfko2UFj8KL4j7R/QaM+Zh'
    b'8Pm8gcJiEXxad5swMMFxK3JyPmbvBfBs/P7/uCJSMZnSMV1aNWgWuVutBu6QfslwpznNwYwtZkX5MHoxVS247lz/ruzJxxV/yhRR'
    b'FlAdmkujEPAimmVyTbFhsIM+DGeU+EiYueRFAVTco5LRPggNwXxl8pFPIj+/oIED70Y4HgDhG0ZwnB4MBNRElkxyXEp8lCVULSqp'
    b'nKD2YQ3CNL/yoiwAQM8i1NEsHqF1Jgfi+T5Kkmm17o7JEKRoorB4gbKFzrB0j0c8T2zSvUvbCNGFxwmcxXoa/loJ+kTwqgnSLyJU'
    b'zmdCcs8fdndhL+7UWTO6mC9C0NkdqLGuDNc18ARsjySuD1YppZ7PwKhAnlhH9h1D/HG9aoX+PWC/dk+qEQpGoWbiBhxIOY9STuTk'
    b'h4OR6S6MAPgCIQMjLlnYGv3Jmmj5EzYksgFkG5hqrfQv0ggfGGvCYBQFd4Ro51/IhZLj7n+BvhCDcp7y3+ZEhs9jPyS06DfhBnP9'
    b'TJ/o9NaWD+S1uy6MoBCrirxFDeMNFliPNWRmj4qGJV9uREOG5bYe33mel+3F2iVrjMi+TT6T01yZcLOObxb3lB/WjKJKV29UDao9'
    b'CKr2FHRsjhxCh8qeZ+t4fslqNHgud8y7tvbELKgcR3aI1uBjo5pzAmqEA8j4sQTqJY4v0fxsrhwZfZtvYGJMcHUgonaMeHOr5+58'
    b'tPW/6tHzSSgMnNz8sqnBpgBgtoEku8Jw6xSVFqi80gX2+mwd3Wyqgaz4I4iHWegRYqzLWpp9ea79onh8a50YenQK/XjfHAiDX6/F'
    b'+nb7VXo2P9E/5LOrLFOH30W1hTq7qY4jhdn1ka7Y4FDBEsRMLSQ9hC2XDp5b5dIKaQzFhzb+ODEe082+AKNywX6IRp+trvP1wAlD'
    b'5qcb4/2kBnXgb0bembF5pwmS6ebOgriRzEJYDDojJq7gY60TPlHvguI4dn2iuw/OfAaDDjuAfXJkOeU8/bZnIsgmotL7suwJj3b+'
    b'10RUACt4s7a3nZrjJu1no1o0mRtqrmRyXj56b9eNF/ilxPUpKAo0NNE8GuCIt4B4r8DKdq6IMeJ619OyH9CfLvPWChwBC63lU3cO'
    b'zG0AOy6HpT2xcUMeK0xHDLGfXQnUs+ukY/ePa4iD3fP91oVKkbLsuc4tuhK9ZJ/F2ZPcMd7pKGTNWDAURF11jm9u5bDeSPbr8dSD'
    b'XXnKMKy32BhZgL8HUqkJxXPuB7EF6foL9WDGexxilM9QIRdNURLIZKdwvi0qje4kHlIIbtSWJeNrcUBYQX8zPoJQsZusAQ4TDFaw'
    b'a31xG9JE9j3VNQQTkH02LNpDRafufCPblkuXQ03DOn76m99QBgCnPwLsG2zclXJht8YdolLbFzSm672Dz1Dei6+cPiAuT5rZuClb'
    b'POIHg5cnVux3YDaNLOSyjIk+xvtfIlfANprdRlbSzjiv0bWIbTFbw2uxzjrvofEeWS+wnK4M3mGCtaYaHeu+st5Sg9Fh4jTVL0JD'
    b'PBW/Ptf5RtYAAhkcEkIWVGz0I2toVh7LhPvH4tAj3Y9MSVJE/v1Df+OBDPoXkwdC9KQ00fYAqtwjmPb5CBnfzYYR6Vy09CqOIMBK'
    b'dTs2TYqMKCbXGE/E/DuWJ87UTpjJs4z7YcFQhViHZjXtMoYOQlEL99XC+41/vNtfJwPs4ciI+0hNFTzYa79xvomoXoShb1YYLUWh'
    b'0OsysemYu+N3XrR1s+0JsSbkL508mP2Rq1mzcjzxQ/YwBmGaeZp/ZZAUuaqcgVXsUt+yLpualAXSjhX64t11eAvPr3N2wlN/9yqI'
    b'dOxoTanX1ODso6H389RDQ4wruX02PaLQKVUcQChat3f0ds/XnJW+tG6NFISsgFy+5dn9Qz339NA9fnsdvqADBeghIrqJrsCgrRQO'
    b'PRqjYKhkvJSSYuq2Rhl683UKgNI4oZmmwafXo3tXWHZ+b+uXULa5lJ9GlsGCJgs3U80BD7ZPA2twpDSfkHh4pSWZr7XpYoBkTRxU'
    b'+jhoJD2OobkMhsmZnjuaxoPrUdqS4aD5sVMj6D4HcWWxHHCWwuWXkkY8IW4UQxx99Jz/1zOVKMA9yRtZt0CduS5vTxclQdX+pDHz'
    b'dzImzv30yleZHvIwf0zJDn6bVK8cOGmqyq3vHd7BvnvGBmFTXXfeQWUlNt5LJQH6lSVgvATbgZOoZ3TgMIH6sg9gVdv/F7mhVSrz'
    b'Vw+qrF7S2mtUSJHF7/A/Qw2eGXsHLW9FiQaJKgxpU8GhP8RjKIYxyh3O3LvrUIkTYUB1pYpnz09rlgHnwWJ9TFzJ/p8lYeBDQZ+1'
    b'XkJivfZzx+KwVOZttdcQTuiMg3N77WzHak8tN6idhQ7TI3DbyMhUv2w0VfaGtKzdvMfHhGTmJm3gnSW4av3lgNBnBF/sENe7GXOk'
    b'hstg7CJO4UPq6d/8NB2G5foRsXJ4uvbNgsrXDXqA25wD92oTPutqM2iiSsQ8G+m3d0aySYp92pWnmQSOm6cwn7z6wE1pNUUfw3JC'
    b'zhb06untalqBLWmcvwo078SAZ0JMHK5isG0NRCTkLmIxc/BzNtQ6tRTi1TFJXDezKPdaR6Dt3ScVv3tkYYlZ4Vg0BprZ25H5nK9p'
    b'uqTyEDG/zN45Z8Mmz6mw6oHcAtz89O8G2JW06Ijd1mvA0fbt1oYVW8tVXEf1L/PIGkD+v0CD7zPYAxcUZcQ6eQMOeI7oeUAti3uZ'
    b'5gweYGmZiwfuLkoNEuAfe5FZEuaMtqISxue24SLUM2IPfVxz29UxpOOZQ+LTXrDWs+QVTN5RxjkUzFTn1WO4bJTX6pr41eZSmW4Q'
    b'b1IhQiKbQaCaa2GLnMKUQeu8HSztyuIBumwPLrqjc/VJ4mXNxi9cDSyrkvumhBK/d+OHuEgWbJmWLWa3VdR8otMVqwgIJjMNzLSY'
    b'P3TLN/6Dm2cdWJd6N95eoD6DViDlYTeRCSZIiy8aEZt3oOcVermguNvOteXUc9NE/25y79v9tEYw+V+Mn7BGWVYmBXeRAAwOJ1n2'
    b'POqwUz9OB6MNqA9O5PPSm9rtgHT3YYxR5G1BIBpYbuQPiciunHFl8sjWawc2wiBNMSR1+GgHIndk77TBVtJmj8F5EFM3+xYiCxgy'
    b'qTulrS0JGw4XyE9/iG3/r8Deb/4cvolprqpVNtn1d/4IKMYLdSBPnZQUDH/oZ9SFmremnMgraAooLHAfCTIEnsyAlJVK3be1ZOPe'
    b'KDXkGDZZKfRAoRfYS015Ptp9PFgaGbY7QI9H3OzOLKd3cO7Y+fGjRtAHgM3+NgtF3vZSp8Un6h3tRRit6YG3dJx1FnILz5DHYgON'
    b'mwIP3k2jfnVKHQzo5ujw2NI4wohNb49ho+aJDe8SP+olFFYBeiVgQszF8qa1mgj0jtflJCEJwPFr0NdbX7I3nKjCRqAG4IhwY5+f'
    b'b0RK/8lnVkWRPi+B6EEZuZLPPTUp2ZaE9q8SQlHK3W4cZr50BCCHx6IURIdOV4VOvNMoMBONjXBwtJQQLylWQlhNMC5BuY/Zg8Xi'
    b'jA87/tRj3vsYd7Vj807GHyHS23dzfam8O/a/fV63tzzxEGl3ElD2RMDrQ/qBv+YHSxzu8mS5Vm1H2510WFA9gj/Xu9sqNt7+Txo6'
    b'QO5ddxnMamqj7PoIiC6QJ+NA2BbiHiHf0Ufph3erVnZcE/6Eno67sqZejGHesDnmXMjVyofwEMxCy9aaX2aSGlxrxh39LJ/POJ9L'
    b'zpfkYhwUroKwwe/tcXQoNMdUxwvhaNzpkjlBeNNLcXZoIgn1K9+x2UWSCEbyU1hefi2Ke4vX3sIGUMzfVxKylf2PNA+fTY/cwiyt'
    b'MWUi8VwfymNJRaq5epJ1xmGR5EYYCnrCaoW4nlnhTfnY3g39g9/NZYi1IEZ23+Lu/8SUl+cZmxMWnXWMQZTqL/Ggg6zdAazHunjJ'
    b'P9o7sCdSIwaPNq9J4ayp/saphNIOdAHiZEsp1hWg5MCmC9nRIgvvGNJoF//syJLrqRqNhudtNUTelCQiAHtjKOBL+n0HQU+2ngMl'
    b'7vteWa48cpjyoTGLbamuvU/+G751+JHwcF56r7fAgaFdrWEP1brcb309n1m75/PDB+Vv4lp/C6dQg3XX4HM8g3PxAwnhL1g/2clI'
    b'7h4qWSuHh85W22NgEkADk2ZwV+Ldq54WmYXY79FImcKcIa43grWjBWdEX34Z9G88AvDtI/P6YlBi6zecwd85stFFA9IfVkEvAvCi'
    b'0hkSKAp4THh5e3qDo8D18uq3IEHlUCsHybjeqjashyQSFgxmy085Tu5tJCgXRY+Eo8YZIJ1yEnjxv+fZvez25kTiddj4LRQWtgxm'
    b'oqxkUiWhrlNZ6EvmXQGMcNrDPDH+qusDeL9ArEciJl+xUD0v/EK9HNwZSuW7hoMa5XTp11EyRRC3mwNVcmMea6XY1dr0Y7gMATAJ'
    b'pqfBwAmLIV6OdSu/mu9IqbWNmvZD/zOf3nt71s8NAZWz3yP5KCxqz54X0n9mXx4TMWCR62m43P5z0BZ80IQoyl/uZrTHswKpaVew'
    b'jaqGnE7pryCieosp1rwuOAHDTtFlW99U6hpyrywUZy1LeU6qJrJpzokQqHWnQZOuH7ZvhlBf/kSEF3rkI+sxK2kFFp7GitMJuOBL'
    b'z9QqFnqCzPuVLhJtf+KMWR94pk4013bELTjNCz75lbiof6/W/fQ8D8eEPd/BRwLgrGFPNPgzr4dTMgQ6BHGQptqgwDiSsOxpDyDr'
    b'VEiHqfeoESfyAJc+ILPFcb4bV8KJrgP3g1fNoV9UqQZmvbjMxtNvk2UWKpRL/qyaQZRxaPt9m4hpWSMFRQpuKUsGh2vpj7i1UD/S'
    b'baU5528e8Ozzj2H8TB4jf6UUKW76eZOCKOquWImrhFCca6TGaXtoQtikz/gTnULFGi+/bX0EkkklHWl98FAaFt6HU8GFlUkvMaNJ'
    b'RHzjzcREuNLFpibRzLaxKTVB4mbAE5edZQWsIJZGqqT/c3ocBRNuKgZn3OsFcqgHo67mrfYCuvu7r/vXhGlhsmyOFVvRJdReCUOU'
    b'1MHNoSqMxiEq6TN0j6w4nI02qAmzsUa2zQyJ7s5GsN41R5Z5UH0SFAi07N372L92WJsaqX7C+o5ZVjwOWMhhIjsEXiMY1kAVIDAW'
    b'kBHU3LIklGMu3kvTj/F6YWLvdAq2L0rKxffipMzPtFxONLHPXca0hFVjOauclFr6xmifGIhjMJJdyH7USkCRgVa7u6C4fqJ2fGNo'
    b'PNt+QKmPTdj5ZMrvkCwUodbQzwYcERRSaLJpgXuNYDmPxI7J5e9orbpvABI+pfsAsjFI0NGmTbHp1HA8HY1sMuReF1c/bHKZxP8r'
    b'CYYG1yb7oUk/K/3xnVGujRxGrHNwrVdzx2K8RUmQr6pE4ni5phmaNppoyqyf7P5wT7AJXWSIE19nqm2im/yKYESbXp7uwcsfGAww'
    b'00MYEYiPKkjMTlqrQ6tCUVGO7rl5V0SGxq9RNMQn5B4aEwMOwr2DN2C1whdvOZfYqWJVA1G87V55ODCiwYK+oHfxQBlBJGAuLX+T'
    b'+rPKgvwp00ejvN+x3vTIy5nkD+YXiM9+t7PMZCTlZfKZupksb4IUfD2Zx3GRBjSTUf2CyC2+ls6XMkUzBYgUiR19BeirFqtMhNNz'
    b'K9DsVSIoWXIy0j+VDMRqTkmweNbQVBs8bpga/5JgcznbMZ6e95YLJEhKdb7BEqebmZaj38QtRy829oCLdFk1qxQnu5Uk+8Bgzmrq'
    b'qq8mVA4wn4DsBKCveTD0PM7RRYfEiGyBn81pT2XRusWWHPn3H7PkaVOqcv+aRckJ2Iyr/vmD119nZMlxVuN/H+KZa4HORmVnpqoK'
    b'BCkYSceBXyAc3eyHJBSLb2JmdvBS0U/ydO9EleglllrQDhgDjgM+nKmH6ATKGOpW56UcSvTosbuvbMmUun8EJU8uhiEnvKDGwiSJ'
    b'5BZoTlqrKBTDyS5XnDAoBEebkvKk9lqREnxGKLbCZeD5il1tY/D18Z4GhgpkHtOESF396VeaSaQXagjwRkc3mdWOcy55NezmYXzG'
    b'pmXqZ7u0XNq7I9sutPDQXnPROKtnIA69tXyYLKlVqgjsV8LvIl8+Mp9Ixu05gvfki9dA+bt7YO4JNTjbq4ky4dj5q2V9cPrpOobI'
    b'CxL5Jg3cLwssjyi0QzJ6ANgGJUOXFab3eT7Uv640smlPhFAayTiVGemP6oXAoCkZhuklUk9QPDcVrJco4mEBHPlJfWYW3P+IuHBY'
    b'T54PY124pABE1LcsdFm9dGnr3PikEsC5kdlA4hwjRIuQZRXqIpLPotW79CGPqMhn/kQ1yI03GV8eWNkcVqFK+cqBPYNQwlR6+LND'
    b'vHIo/JZScfW8tclFXsfUYqsXwgi/I/uWb+BFZK0s2RxZIE8ryLrDcpY7D8IEKgvbhG9VyIrUgby4tstsec4GrP/BtijnCkE9nC5I'
    b'kmVAAvsDgR5oJgIuHbhCzLEoBxQIJF8i2zdO7rJw9T+Fz9QZE5dYtOrwSdJAC5OyqIUPD25gunwruiHTkZ4X40xh74xiif4qd/mN'
    b'z1CmZF7+/lTAkDUWUx7F+BX1WlwyciJcxpFzWFvPRyq44fkzsnXgsZwLZMdg7utKXq1Pb7J222ob1Gbjw8r8ydidWgCzn8z5EIjz'
    b'Mm7vYGNZ/PGWjRtFOUr9PCdbJ0guUc0rhBC9m7ZwObprII3H0VdPwyVU3+kGNtxdrtcd+WrxLXYDxB6ELTcZnFbd/mgamp4Z2Wke'
    b'z38u24ZG2Ty9TFgJnCXKX+izVa56HSvE9aYPVfBwAMjs69mkYf2rMHIGT7iC/NfJuCOLa9i7rlMy1+SOrxTgXIUn4OJ/DJExBgsY'
    b'0XixIGVybbOQNXYWdjB/GVHzAM+5WiBBoJ71rIr8V/b/UDrfh07CkLisUjBh03bw+ilwazAo2JEMCdPm3DOfW+K1Xeud2UA7Vfls'
    b'+ZIwtAkqMPelKE6z9wZ/Obz5QZ6hmL4rLtWXnMczdOyvBeB+yh2n0ghAMGoO9HslLm6XRBb4MXBvF4DFv186/eitE1vOFFK5h8q6'
    b'kKKWYFyxZtGp4vMVFPdmdoeqoqXk7UT6ONsoHCQRsGeB7pTWUY1vhwyQqRGjI3tRl89+ROD/95CaG+W93uOMRKnzkCZ6xqE7NN/z'
    b'5x44c603JjW6j5Xfre0MLXlfgqTnQ7C21FSW+oRM0Q5hdBCHi04dHphaAQkvWhY48QQ7yNCDuYG1GpB4a53nx5uJIWkAQvucxpFU'
    b'PiJRJJ0MziFzXADfOskEiYPntSAHcMhJH6yNdXzzKE+c0ETlStWKT41BY90iTHfnm2F/oo7dcuzlcwbuHbNP5lCDxPIqJqvyde04'
    b'MqGBMxIOUZGuEUHaYJE/VurEPyU1mgsaZQXToNkKwE9gKSia0wf0tUiD5eLm8pw3G8LeIp+YqZeYqseG9+sUH/FAjV/miZXHs3qf'
    b'CLAUV7AI4vGZHqPJdLuwKgapUFv647tRQqijITKa841nzrDCssOHxGbOVsJYfihU9Qn0WAlpBWKv2sq8bikVvn/VRazJAFS+hOSX'
    b'Xh4TLZxYvddcejDZSoCb8YEsjdV4qefUvgE2hPODTQ/zfFcPknOpwufQzjujMKAUlTW7EkJGA9GgPz9pmN8q7k7T2IO4vygMvFsn'
    b'rXcujKX0N8zEweVWuFXAOzJAk7S/Zx5rrncv57hPWe9JxHJSmCl+oINgDyTM6n56SdsJRE/U0UsS+Ty9ww303pPBfoa2OG8wPS+j'
    b'OhMjnmAu5WwN+va+lNp4pMcwNmgkqEjwatI36OsM8rkhV9zjf8ESRrsOC6ZUSFWtiO4ubzZ36LIsaAzBm8taAU4z0YaiS+DsK/Ih'
    b'z5AEj1yXZQRp9E65Nufz7elK3tVgqQKcGdXhx4zJeHd2TvacZoXiUt0ZJ4YR+kR/XY70WOgOwa14HgMIgFoy6L/D0F49ms+c0GRp'
    b'6Q860S2tp+OFInj5G57MlyiW4CUS5mDaSJybGK39h1VIJQh47dxWperw1G/2U0yl7nBSu9XnqMElSS69V5vBcnBze3o/kIeEIMHR'
    b'MQq7Rx7CPcn3T1Kye0JtHZf1VAZgR3uaE2dp1q5C4IpD9F7gR6NL+XswiO+woaOdjV2ThE0UZcLmn8pvtidRjpkgTTKrhneY8drm'
    b'EsV2UWXGbeYhBVwecmcLllzc+6/f1lEcPAri/iw4e6Q+E8BUeGeU9FU7tBicjsL53YJ0aC5E9n23dY2jPg5klc4Fr5kQF4VgFQhh'
    b'JkaV1BCbR+bAtXxW9ldsGTlvWJTyTNtaZ8QAKtTjgyXvBf3riQspEO0G/+qa3nUFpXKx38FYaY+gE0V9fN5GKD+AcSgDYakRxCbe'
    b'Lx+BrnOyTF2/aZimGHR8uf8PPXAHmzIQiTJSZ+Anb3vCZOH60Ew3DALoFOlnEL48AvBifO/q2Ay4KIx0DhPYholSpfheL4z2rQYB'
    b'o0uDsjTuLUB/zQ7msaL1t3uOoPnKfcxa6i33qHL2FBp5kTexnDnQtJC6PFJUQVM/FWRbjIlIVUIiQh6gf84L5/ukqzDZ8ceGKH0W'
    b'pnkYw4tOTIqtmqR5F9WEaHmR3XLR1SZoUddtmOjUZnipRtWf3BlsIfMABUkEoHliPBNSITReUIalpHzLsmgsr0IDEOtq29sMDKZk'
    b'yFtpDllFdcVoisY+dAUieIpT6Yr3hCeu4ZQiWzVJFB4DJEkJROfLz6V2CppDWLUtj/jH4MY144MAxNDBv+7tteY68/uDwf3zZUAv'
    b'+M/vI+cwizNz0wPZpBOU8sRIKBRiCB3l3jUNX+VyJBHBhrvKkezAwwNhjKf9EymNETUMok6Uf1MKTuvfs32Y2Ju7f9ALOkeQowS/'
    b'jKzaQ7HGNZxYx6A5O9HYq+GJRkXwAxza+OX/Gr9fWTDN7Yxj70v5aQNdwO2W+zenWEMfxLwudkvlff0MINiIUgQelqTq+2Lha+Xg'
    b'1qmFjVRLqAtek1bOWInQzsNYdftu5l5nmPQapocEpLPp4IoXFOg4ob1wDMXRNr4VihjDmUPQzDNte1qxg6HTnwmlI5X2m7vjPom/'
    b'FA9ApDeH2N+ELrBrl10eUSeQY0oNjpHhVoJlYGBHDdxdohzWlgkkaU+PI9++VyK6Y70tGoNISg61JKMwJxC8bjssfIXGL2rfXmq/'
    b'tr5JuJSIG01AJ/RWvx2NnmsY/Qoss6tOPnMknNE5hMTgPSMwr4pQYdBqcotCJi51Tqw55bz9DNEOzkot9S9h8rIr0Q5OiktBlr78'
    b'3TJr8EZ5ZjSzAkMl0tKUA1SXnkuVO4DSZ9LWj0JUSBtQLhWzmxfsJlZCD2a5vfwA6JPq44XR6PoOBtUq2fxdv4etJonixg9oP7m7'
    b's3J5wks+M6yqBa0kaB0FhRU0VxIZA5T+UL73JXTg9hZlpa9dJpIk11c+CS36g07f/FuBoim2js/4+enm8qE/fE8Nxni58lacQ9LM'
    b'MfAfkoM7kQetfLe7XeApAMdZ0PyidUYbH48w35tfrg3oOzjzH+hili1NS1/UsDbZZEwvwCuyWBBt21N8/mCdSjfq4giu4BLNcLlt'
    b'6d52OoFPXy0qUjYolYcNfx9yjwduBn92IcBEQvvQaKaz6IgYSuiG00DPKDVlsit9bt27rpny84DKpPxrpIH1P+uf5rOPZK5/KRg0'
    b'O0pryufVUyaHXUYCgxM+ijn7nRPxdtFvXEmSmd4qvJ14/Tem0EgUkd13Z+nRxm2zaRDqVlkkBSqAYEClZ6BlS8om4+lwk2lVGSpB'
    b'R35j4CJobIT9XUFqeljZIelw+vPpHHkrpaw4AGv2vRWICa56kJnBsH7hunheKrU1R1V4QFQWjdhQDMy8JgOAWnwQZ5pExpE9CxBT'
    b'yLTSppXepQF7snYqq36+zVDOyKiOLTFT8SpHTtzyvp0RHSNoXv28cLxdFDGRVxmLTIATsuEfoDHESzGkfeQGpJYcsFwd4uky3iAX'
    b'FyEjkBFqw4uKeIUynMFFLHHPNHcodet0MNlWxp4QGneMVWswT8EpSZTPNAKjMjpZVgO7r5B2eMQgWpNV0hvQ731u/eWWp7pugHwi'
    b'GmazDwHygfa2TEpCmwpRBD1EvplzTKwJHUYmaMd8/kXMQUMZgUMb/rX4pcGsibnataeJbbEgGUd78NsSKVcf/xiDNLuMM6jOx5I+'
    b'cjA1SmLXKJwkqwkhetMFtoGbwBW4XEAkpvbYKVYbMd655RsnQqUP9Qz6WqMwf41nvKHAsMe6uO1UOPg3W0fU0KXZg3R/fpNSTUWw'
    b'n77KX5NzTRf1sany9e+fFyN8YcSVGn3jHr+kMr62RFg5Z3xloqaYjZx71SnOU40R90XBwwB9NjBpcUAF0YHaTFswVd3YojUGYQGs'
    b'bzOvqiZseIVyS75TgUqLFh8oclz9Sht6FudoiSPrcftjSRE1IOwcbZMOeSdSH6UJwe87nVvlVdDFskcvxBuHKbsQT/TDiWKodbuG'
    b'qEASVq/nl3u+kEfeJBX0x+Yl9qnm+tY74cOUclEbDclkibbG8fo661F0S/Phhrx+DrktRKFsOwkS8u6F6tPTuwCpzcc4dhriYt0A'
    b'iCuhM8OLRVJcKeBgDgvDDrYJQbbX3EoiW52QcwdM4O6EjOHH8DZrtwUkgflt1Zu0SnwUO5saQyt2FhkuF8NB2WkYGsjvsYBxofPr'
    b'CmlF3ShWmf1SfknH2ULGdwyTvOK/WJvd3ds4d6hnXlD9VfDkRkUpfTLnwn427XtkLI6a7FSIVfpVRUJ/zzS03vQJHSxAy6YC3q4Q'
    b'gaskbhIAR99xvIm1w55H7rI6SMTpeUgPj5G/kLlO4qDScbZFZpBCPIQBFWUZCbjzl5msxQLk3z9msKrOZT1e8ZodA8ngX9XO0sdz'
    b'GlGGkyxqlegjaICnEBC03fU8plyVyXniw6cYgsumAoFC+lIpqpsYZnGRrCGHoy9IXIRTZvpo0/ke09ZuDDEN/NEO0NOPiGMROgVb'
    b'FicvCqWMSUgAQjlbftdoumT8v1oCXxSR/DDaralgYWqV/8TUWJSFARFMKLSCHmMN97kQviYUGRxii7Kz7SMe009W07A6LdI1O28I'
    b'WDLgkH8dp/k4MCNmTBNUtkFY2MxrewVm9j8F1yhICmEvWOKIIYcMMz5OmuEU2CnGJKNTtU2YWXc1iNkubV5gPupEf8Rnavb29Wlr'
    b'a6yPmcR4KvVibmH+0QEus0tA8pUeUHbtyzPTsA4odpyVR9trZ5iIOYgfIw93svy3Bz8C9KRg1gAxLIFuWh1vbvpmJLOgJzVJgSLS'
    b'Ep0CSqxHdrUmver3XyT7JmfQ7u7AgH4KFoOMq/A3mlADeKJtZgVYOgGoH3fxNnW+r+hcZl/mWmHEWEPekg47Z+F04aP2g0DUc4eN'
    b'J+kONYLHw/bhk89alvXpHIVgQS1UnUIMZCHMb1Et3G9hR02a/iqZpAODdNJGlJ7UVOW8NnW+LsVPOnJNpBN/ieRraUAOJqMEwDu+'
    b'3N7dkqTO24Lg5+301ItUCe9ZD2pdXfMST8Ce3sApvC6KHx4BNnDCP1Y2GKbtZCqX6ZvP7WLPZDzQQIAUuR7QbtltLMlz2FKXx3ZM'
    b'LGenLIR7ny+qNtPpKJQUgfIuc1TfAkvM4vvlz71BcH9ZZM2eUoTQCKeEEHW+zqJSUm+scL2Haedd4EcGd51d6UbdUL8S2ATH4ih3'
    b'dkIqcUttfOA2fKtOEmvTsBtoPu1eevFQ8tSHwJxAAccZPHiL/1qXzvbFzqUpiR2rFQgwZq2jTd3XnqrVYS0XV8nWiZCdlMd2d4wr'
    b'di01plkN0qKtCQ35djNRfi8YcEXGtCwEWRkoTZcMhl6lMmWE5ji2Kkg6nyWpWQMKBYZDZfUIdxjLMkBVuzRK7T688kXm/nthHmC3'
    b'29mnLPKHHV5Hh/IJyTAZZt1p9nri3BJ/kzkIE+iFM4DJirhbmy0dTJLkh2bdwBI3SkFlhoLwVmz7sosxFUYk1/qPus/rdo5harjz'
    b'm9NO1lRmAkA2pbINxqhdD93ye2XgrkmU4ZSov2N5p5LC83jLNYNeGDviX+nne/ZJbUtR6KlHoZMpjTsEsGBrxOB03jv6M3q2pYUN'
    b'qKS/HwRJ/H0gyu4mzOXfE0BkTXwhSDCm7EQdClKlO7L5aD7UYI20Y3tjGceE8Cv5jNZe0O3oekIoQlY3IiZdMZjT2XcoU5Wjl6C5'
    b'tokmIhWk5fyG7M7ngobrFCowZw8HOKeASOtrZdPr4R48gNkGloDdeOOHNtbUN1GCCTQzHl8q4JaHnzJpWGe+CRCjF/vrzJEs6FRS'
    b'KvQiJX/C0MN4Vtf4Z7HWrWij9Tv/jwYSy+EkfOm0wxvHWtA0hk9lSvfpkMpjvr8EhwjDXVGW7gqXfHEmuWyW8BJFR6xzHxYrK+Uv'
    b'torUzOeu+BeqXx7MMRkph+tnja55Z0GAcaZhat9pHetcgddVKsAwyr5TDkUG228gTlS2JC27JQ9PbdfvvxB7mAKUtiyRiFn6W+el'
    b'PtUqSBMbBZ5XnehYrnIFgtb7GJx9MadnS7O4qyZxoTs2lgn9MSpWbriT8CFgPl32ANp8/TyukSfl7Aaa9UHNABI1EEWHVX/7V8qP'
    b'KucSktV2x0ncHjElXoNJlFhCMJl8BdGTdm1SADj0evs7URT5bH8NV4OezbLLJXplXdd4Yhr0IlZaOxMc9i/vMbKc2QEklFdH7sJI'
    b'qttNiiWxKLvawfihK+ukHUMANUZUv8gOGCOApi+JAEb3Djo+a3kct3yOuGB60SmnaXcA9ERl31sm6oDlPzbU1IWQJ5EcmZHoZn51'
    b'9rgu+IKouUNokP3kCGcdSAcsy1qKOUDJzXVF8fBCFsY7TXEqDijMYwD1+TNV/6BCHh074g8XEP8m8G4U4PNXDjLxFYAKzODi5sYo'
    b'uOzhT3yIgkeKogSV8Iv8/QZArsTxRkEX0nBYZEwxzxwOPpe43TfMVWajgMV1u0ECHhAQWYHIn/UPe0iY3Yer/vKefFw2eYa4tUZt'
    b'zm5U3X7NgpDEOzpMo4uoqT8a61J38wDOfwpiX4GySqg6rS1B+mc4pn/mnFprnoun6WYHT+3UVi3N+Ir+1A28FteQV+NAd1orPcrT'
    b'894WmO3s9FvGqPjD0PAjPDT9jbZ1QUi3PWb0cyB+Aj+d9bqotvEPxt5nKoPK3sQWwe/Wc8kVYCUp4H7nE2R6TIUsaz6/Umr9CGq5'
    b'TVt/wlJYF9lX3zbmSMCh1w3/vMmoBmuo17uPIScmzcSolGUNGJVyEuiBZnfw98sAKAOn/uB9DsbnYZ5HPyDmEzIrPvwdSItuEwM0'
    b'xG7dtTTI2L4M+9l5MsdqBvw2TV3lUysLOOf0mKMUl6hCk2Jx//rm98m4WJFBrcJWzIQupLAQLsBlZJBmB4tHgAn4eLNQZWZsaw0U'
    b'iZ0S3V6baaejAmAocM7FHAv6KGl53c7PVU6kDHCEwhuncCf5zeanEDq0ITpK3CF/kIQEf1MM+5zu1iGw3YAw/gZXqkJo7ivQudlv'
    b'dBoJJ1T70zyvv30PzGkEftKlB+dCyg0paE2H/Nid7t6FIdOZdhfXUmneOGcl4JsBS/46Iv9E0qz34Ah99iveV3nclDJpZtv1RGCe'
    b'MlaEKRBFaOX2pZI/UbrNxGizAumBe19enCBHJTNykIc/86Ui8ZWpqU6GGM3zcYAK2h8t4izFt1ivuA64WvYsfEZdkyMm5DFDoQ3e'
    b'9Wet6uIk/3VDdRHIWqcQ63emIv8oCUNI5HQjaay262Oh8YhMId/xi0/ZqJZNwWAqJkXoKKedQi9SAD9Mc+N26WBzXQO5eQe++WFq'
    b'sK+dSXawtikCH/nA/w6HCdJEP3W4dG2mM8WyVkC+0gY1tSxoYJ/BmF5D8HK8WPExyUxjpHjPedgp40Mn7npXxi6WnggS6C+831iW'
    b'dBYUP6+WWm2WyZS1DSP0fDxf1yaJdkoNNV1oTk0NENh1nLzxEBIU3DVtYQXqxWMrP5Mu5cBQWCIM2LOJiES4vOcEE/9bH5SOVMBG'
    b'2CUcxLDtnl+n7TFeockEDXtwpyd5v8a8zdyil3ZBNuCgVxahfC/Iiijj9MMobYkRMXrM2ojTqOa3nf+mFluc2kFigjHrxgxxyX+j'
    b'eC+1KK8CfKdSrSti8sMDK155WT2m+8zP3Bg8UVsVwii5+LGmr1JlJ8l/SUtJZ2EqjxUHr9UNQWsirXMsyL9DHsfC3nD9AOOpN8eP'
    b'w/F9fzG2WIJtI6aLXRGWhz4Jw2gp8t7+PsqIc1/L5ODjCRtoKkZm1CeQTeMz0hylY6PVRxLu//12bNIQYEN23KroidKxq7o4IsdZ'
    b'VCku1f4pDzAfpX0pxaN4ZERdont8q4zs+yW9j7tgAJp7xnUmbEREAkJOMsPhmyG0hM/g+HX2yWyELe94N4yo2h9GLXQoGh9x6Es7'
    b'rVrZ49yxfz8uBkb0PZVNNf/LLdfy3dxKPOKU99Ygm5engBW700olIQZ65PV8LsElw9Cxvo0AxVuTaHmu+BiSvqPNRR6HFIGJJ29P'
    b'vKD0akvy2lB+yW4l+0+kWorAPuzdc/mZLF1E38chzdP+mySEf9PBxnpbCM4gEJvSfuFqqmODyeHERb10dOsICh1ZQORTkVMakhlD'
    b'gxrH9gQmlTEXJsb3ritHrPGaCAXkDayDoL3YHsejtfA9mmmFLxS8tHJt7DjhyyOSeGw935FTquQo8d1jQTJuCWkDFEbLkcgsDzGD'
    b'e+vR/w1sFXTPNYTdBUbufLqTgmctPjvYd1QVKqzQmIfpmK8jhkIQv5QiZQPBPk5SqJoupZb8ZTyQg4O0jeAFxY49itAcuJqG8tnE'
    b'fREbo5jOi5djb5MmZYmKHkjCuef33aSS3+mxU+/NmpArW8c2FRbsDfYQu5fcBUi+WCju5m/+valC/EEK9wvIRPSl1ufEycEiTujv'
    b'amedM7L8pHhwXKu9/miWlxSp9H3ImEyFoDVIaWA3umBnfywL/n96jE+Ctd7Ce72Kv0VFT7Cw1I/ERtT6D7FTHNrpDUlABzfuPrni'
    b'6BxrRYYBbBaYBmaqrcvDH/TFV3eyQ9bFGUJ5xOrWUl9p+XQFHudqkZjSRtNHvfp+pQfONAe8IpmtyWPygu1BN/6TCcszI04fbk9m'
    b'ucboC3Tvb4/Zh5GR7rB6MOsk7QJBo+JYx3oUSGF1spy+laKnIo7ZeoRG8WeqYBnoIJQYe9UtsqDl+Sm/By9CYqLUlfc+yaJrXM4j'
    b'ZUk7Gn7w2v3ADbw/znJKqL3YYMPjq4JV8U8S4fW8AYLUUVeFB9ZSWR/wI+7y9wvC09Io3Cqb7hwIxZYPsKFLEjmSV4D2v8n3Lk/U'
    b'AHUlEik0TNWhto9JDqHRroSdxaC30XkpNG4qvRKszgCzgewEOeeIKXzcdkzfiyp48TUmxFW1zxGfVKOaA5cEoG6Y6EsAWO4SOUr6'
    b'SdJMTDPy0cXDHOalVx/+MbG2oC5wd095eOr0q0N7YIVi7LMNczdZ3FtBmRWZLgmLRjHk7J7QT+OJSFBUyxekfvFni3LRSdoEGn7t'
    b'8tSFFL6wbtVdLALyqt39IjOvpIy5BmIIgfsE5UR7aUzCC4NmqHjtuvmYc9C+J4iCr28GARgDsxn1+5GExoUC8oLhMysQYk/EdIf2'
    b'WlFFT7qgbwfBqV/7OA8R0NvO+eiLCvHuBtDNz77ONDPE8OV+2yjPMzTNQdi7zULgxHNyvW1IPiSrNmzT1nwHd6db6pNIOg8YFgNM'
    b'ouODoqzblX8qNP/uLmuDgNx8oMuBFcugJxr55aAYGBXY1KbN4bmo3z/3XEz1ImgU/N09Adz+pAeE3b/C+uBZ20ZwOnTkICzaI4xB'
    b'xSGBkDeoGvMYKVqQiGvrxqo6YZklHCxpQP6YuKKx7GWZw+QVR/f8um0FwJXTd/a55GeKlIkx/vf81xTGnCFS92LBaZWoEE6ywjQ+'
    b'RkN38fGB2uAlZ141w/61UeaFq3eSnSvqKK8AOWLpR3UnRwnv2y5Ka3CB9tUWtqOXTdlKn8BtkG0N9fQeaCo+sv338RyBkho73SGa'
    b'0yKt8nmtCVKhx+iW/CdZuX6W20MDxQ8p7SwKaAcDREEzvW9HlkJgAQzqAmZGEEKyuuPCSgFYeHMWXCsKwWeYstE24f8yJ2ILxK2s'
    b'0yss4vXVytWoRgAafftiYho2VeV+EC3pgUD3ClVQSXqK7fwMdUQqUaLO8uLxOpElTdUv8Hp1brRtQCV6luzD67+siifAQK+6NHn9'
    b'gdhe+5aQWgm98lKDnR5jWBAvdRgSDi+esIKCOExwUKRumGRCP/sEJ6DJN8yPChBiVbTXJtcPOIRTp0B8ZKOvXmcfEfcvccYepp1B'
    b'9SogWdzGM2Z9Ah+zykP4LzcKKcH0nvKuOETuEtQRiOqN9TUzpZs4dPdxZ+S27YLSWS7PLJTM7Z3VYCmYxWuWkaPl4AlbH++4nGo3'
    b'X8zjjesWPYNPZMOTzZwaoI7RR3ZCt0boIOSm8Ze8zNvz/aQD/dnCPx5Kp5Hx/0OOONBaZXp6Kltpfpn481ngI5krQFU/NkjfQfOk'
    b'a+DqeXbVTZnc7RcoQn5Tf0IZyk/JPW0DYz44IY3CAjbSC6pVwaX+RfptXg2u9GNb3fuX2imALMoFDQXzlO0k2EScyLJRB6UkV84N'
    b'E8sXasNB4bu+44pjOv4EQf1tL//xeUXcXOFzU2ItPqiEJduiWpvRVDGhquwtbfkC2dYDDeB8PTXAsL/i6jPse7EGtOSc31mXVvl2'
    b'qpxnuof/aZ670BtqutAnXZ5C4UsXjvpYJvP1J5ONmncLQeX7xUx12x9762o03rF/zFruRBaAidaW8Hkf1sCTGI1HmAGq96YAG7GR'
    b'c2U/GEqwsOtpA/ndKmQXCVeJNsFhz7TdBHir/3tbFJXOf4CZfQXp6jOMiiqGZVRiiZBdcZCs3TICpb5H8hBsy1UAjsVUH3k+4H5O'
    b'h8/F7OwZHE7t8YyLlankk1KHzrbmKXM69ioHNu5/NmWD4cASkv/aHyieZvcAQsk2mHbmJ3zMc6Ak/5UcP1sJa01hQGF1Y2mLfMJY'
    b'qKHvJYZdm5uxJ1bvfaJsNPXPkbJC9/Uycbc6o1TgsWxn+ZRTIDBXKSySlfG2bLjKowR2EDmiB+Z1UjV4rxwKtxeKm4W4UYqOo5F5'
    b'dGab1zwlMIIfv8hCIOadIgsVcX4Fk3nv4T8vAh5UAKlO2fm9VdCbFB5Wb5URWKhqgQ2H2oN6cdcXDzvSEzuc6P+VLYVkUewMLd68'
    b'uFzfw1b6pDIn5w069ooXNrHWcL6FffUZE5Q3zPdw1Y6GJXTGK4ZQIUiQER/pLxas5RwAFRbNns0Wpf2HNPHKh9nGCIeOCxlDpoxY'
    b'z5tmdzGTECHAfEaLeJh5BeflsSRKckYjevvgaFx9+OI6sCbAnJVIpzIV0/mv45TRq66NOoanJm+aVgfLrbemJ3Wxp6lT+XX4/PEj'
    b'zNlYV8uPTCu4mav65xq5auJ6rbwZsA2SsUiVY/t3puWjss9ywlaTBlDjzUPeWnVvD9GFHUNpDrWQiYFdLAdRC2s0STT0PZl3u+pi'
    b'Bta0HWvjTajWOQzztBgzWoyZ6SygTayWEibW0XIl674HE9nKElamlv8aDmw++Q9co5TiyZwWrS7AMem8MGFh8kAo49SM4JhEEAsh'
    b'5cJ3nZfcoy7Au3g3UDMwIeu/+rL7zbNkzoXvbj1CiApQD2+pPjtBZIasrDIuZMKQHLDwd22szSNDUOqIyPzf8Y2B4pwKhOnNq2fj'
    b'AfccDZXJMyN43KfxfhUfriwD1sP3qM1PjD6qmyOyZGGooPdz+KnbyXK1Obmm0i746AUhrPGVqTcIdreT4E9x/gojNPb9ULg4XkYT'
    b'kx4Uh9zMl1TwNqJWZet6DZz7eHxh6S9Eqh3axRjN+z+/Qg8UyY4NsoAz5Tag1O15lvOm7UbfbydmCy+NasR0BJ9l9W8IICOe6Ctc'
    b'+ChiwpOpGh+ekNXLbG9BZ3Neo4nbjvlHoB1Xfm5+qyp8I73PFUzolC7jTr0hLw90pK8dMVH9BDLbNT4Rv2TFncw01/brGqdzHtPD'
    b'0myF/ZgKdtWn7SDQs4Y9B11qFHks4Gs3zWFKPKssZRfNdkHyLW0BHISS04G+EFjbApzrD/FXo0PiYCjyDGKB+gP5Zo4qnqi0kNNV'
    b'8/QLYX2qvACM0Ytx92VNOuY6pisBm93Vx5xWps8Bp6vqBJx5EWl/wYgxWsKWwb9Mbne+rLKy1mzg8gkrpSCb3988ZboQT4a8sCLn'
    b'jmppQvLTVwO7KKNbFc4I5aa8Wymbz6BlUo3HsPngdVrZB/vyIfH/+3UBCqtqpO8WPZNW6XmoES3xCl89QvOsnuzQRnMxL/aPUxqj'
    b'uFRbjkoEkuEt1Cs7dcvaBbFuNTeuwtgN5MiVyMx5Dv6Voz3ogjf1JHYLw0jOcV7YQTzeoUlFdHMdRhQZ5E3xaIOF9XRvUShPhLhl'
    b'jjYwZjLF21QdPvNs6cE9e/rHXnJGPAaoj6YS0bE+gu7WoG+sAN1IMNKMq/OBKFFuXqrsN44pCOtE1uEXraFznoR707dK01akWeY4'
    b'yttA0t8+XsmlnbTXX3WVH06/SzEkHA0x/TUl6vj9kycDQMEG80GC3yVLiWT1NejjiHxQLf221S4ZVjYW8K0AR/qi+Ayca83TTfjE'
    b'0K+3EZAqADbdygpmU4dAm3JxgR4e13LQg5wE/c/oW05n1K4XkMtpUxvK/7cC10cxQNRCTXDXl1mg1ttC3AVjGruiPZX2csOW+RTU'
    b'OHjf9eQp1mnzckOoHsgWpey56z+liMzCQx2FusBQwPEDNr2v1uR7SL/v28g0HUaoDGZ9e/+Mh4O4lxVAZHcvNbhZdwtYVdJmKBcg'
    b'qQ2nkVy9llx2MBlTWY3+uZ7X9JET4f6eNBjOp543WyH3mHD21s3QKq4vFnMVPx7OrYDU7JmWk064td5V96eJpznl5UptEI8dOAbW'
    b'Vsn65RYzvKL9HE8fWokx5yXi97Aa4qhfN0ogPrmwzu1Q5VRsZ6c6FUwZDzQJkUDXY52OTLtin81TxU0mjvlQAtoXT1humxoEdHj4'
    b'ji4uPL5aTrjkMLH8xFVIdh8bXMykRmf0Gf/cadw9pFFYLaKJh1NTcGOc7+qEUNaDJYCl3W0HkUNBPWsgGKRcSbqoP4J+kJoZGl4q'
    b'5QY55BGgFiJFtQyz0SubfVImPy/+Zgxjvca9Oc8YS9Ur0MbWQWLRzHojZIMg6FHTcgYSizrWDneJzd4mOkolN+T7CfNpG3pD20MK'
    b'5zfuBG7463jVylnCWdS40K7qBd38ummyUFfwq1/X/o0g92/Jk0zTWP3ORRX2VUg7g8RQ9bRSSFj5RPfuu0veomQ58l2uBcDOzTMi'
    b'D2E6rhkP7RYY9BCQzqXOFvbm4vA1w5xVvrKfggSBnvnedpX9ZLIE9wMxopA211kb/cP33Ihv5J5lz4lnK/MuaxGBk0x2uFlDCDkW'
    b'is4QK/mErfWQ/GPvmORaRC/JZCz9EUkgbQXPGLAH6QJtcLXBo+L3/23Sly2junVa5AVsTT/I2OcHuvSWgXKQuzFJLGeOIpt2xexf'
    b'ZyC8QenEGRvMG6U6Ks97n1ILI0I/xI0F0Rh4Q/NlBonpLzjSZmkWLNXLsbB98PKHEqHZH3iXqTYV1PVhXvr0wmpp4v6fjdShxx39'
    b'amLcNkECoO4mwzq1zcLAFoGNZd46T5XoEwjK/9zpgbBfUPGnA0jthFjUZWxtiewnkBUbYIE6PNkMfoiEdAeVef0N6ugO2Uo/QPZu'
    b'x5tJ5woxU2iUENgwu20+sSdkrjGwpge72nlXjP8gDyOObYXZMUUF6wgONjmQ4obeykQKHmXNTW04vSBVCJCKTKnceqIFcmTqJlLP'
    b'Z5XKXKzN33IyRIM2JRihNRa3UZ65fSRIRS6QiH+DFTHMFJz9uHhKPPi2zltBeMDVSo4RSHoC9z+/XuJOoNgg1opXuCKybEyph4zD'
    b'VM93wEkTlxCRw3ETvhk81S7jnzLZ4rwghFdvmZwTehCIZj9TtxR2bZ2YcBY4auu+z/b4xs4mP15l3HPq/J65sLhn+rfHTO9V5qxa'
    b'QsDBujiEgpq+2dUmgbCxo+juzEOD16Jd1moBhOUR9Y6d6IsONmVbGobGG9eTh9WJav5s6Pb0aVhW31Mblz84MiSQNGaqWC/VNht1'
    b'RUVS2wJez+B6s0DwrLH3bxFuAwvT87VCbceJXfYdikBNQIr43saWkATmzBkYESQgWREqFtdFGDpgSskyWZEF05tn9f2fIvUaZCck'
    b'tw+PAsvhWeQF6wF/WADVILYh1m5JhmAO/Yzj9qTd1ORbP8Jms+Hpfs/wefhN3VlIxYe03tBRCio1PFMti+U84Ld1GkdrWDVxdU8d'
    b'wzyZwMNQ9a4hkayIAGTqxBuQ5haVaHemVV/uz/sOGsYn8D7NpJYieTkdaxKigK94WX8pDv0eecQZoLiv1lO4CqKkGXsqvxqZMIO/'
    b'vcUH2kO42BdgVtr04KRCtueV7JKaNJ288iyumjy1xruYVLkC8q8c627q4ex9qvxB5ExyJBVcJfah6Yp7l/pjcRSb0ol1T8kPQmSr'
    b'aASGmJYmVNUjD64z0xnP1BhSURir/uawmciJT1izLsWz11OclhiIozrhZLcZDLmAWOOowkbEoc73hz8V3tmW+GTaFs06z+Wanhjk'
    b'+LXNNLhldZwyzdjG4J7P3gScZze7rnB2mq+9M8S2uHSoAENbQVHFb1gG3krUq/8WfdnqpFL9cbtCGIREpkB5CZzM78EIUR2VSRhO'
    b'JxsOquW+AqnoOUdXKA81iX9VV6sy0Qj67+CUf2f88dSJMtnspKN/kWwojybKm6H3hJZ9ZPWRMThsqgH/IlsNltLCHhGqYNtSx52l'
    b'bNnhVcl21iggJSQ0xt8o4hXX0MLBaFc1QmxIdvJ1kFqtsMXWmLiPE6dZ7z6lRcRoYDXyR7xxCIMXja59dxshqge1yoe287CGgr9h'
    b'ZAnGCO9DLUoZPNiq8y8IwqYH6K0w+WoN8+lAfBoW4RnvUQ8YRZMaE9T5BVXTh1dolQZlSbSnqK4NQPpOJd1gEFhn54wyORtVNqjZ'
    b'L9W9Th/QeJnNjqrNy5nkFodLJCiiQLm5NA+0xkZFksz2zsJLeT999eAZjJpUU/ahDq2CD/1TVfcBbHJMPs6U1gc2OWGfd78+vBkY'
    b'EsZjGEdKSDgOeA3ZBA/hxJHdeSNKh5OLZu0EHjOfYVHJNtFQAJULPnVjk5OCzGRXtEQXfJtMgjUO3PKUZ9duinSStQ9nT/QvIuFt'
    b'eHo9VTqatiBWA6M235EjIbiYjPM16aNRmqQE9gbf5NtR0BL48c0lwxL8zhk2bFijlxLC7h8ViRO9OOAOjUQijtLDTzK5efZ7Cof3'
    b'lCn2IjcVUSRqYGEQrKgoPFoGpPIbn8d3tUHqlWVocJehzwe/z5xIO7W2yWLytDAYsSI8cklrmqEv8u1wR+IlqdLU4+UY+pG36fXD'
    b'j/xTlw/OWwLitpfiiyo5xMKGX7aFQdUQRjTLhKh3r2/OmNfKTdlDjIaz2D1MVc07blP0+Aub6y14Q4TtpG5suUPwKd1r542WmvPb'
    b'PYUfM4592ZlE9wFF7vxD16pUhg5iqe799/HQulM7lIfXUjM9xsFD8SEs7we8TaqJc8OgNISDztOKjfSibqKfP8Zvv5jOtR/s0FcR'
    b'eevZfpEmq+6utk82tOW10PgynX7XfqkhLeQXaHNYw0tpAjUOEDBleMupj9fcOMl59GtQ/O2VtdaaErOpfbXqS5UM/aFuIPzbB91d'
    b'XcsrCeNeP72Cn5UCSvaatzt5bIP6xYCCOgs+ekLc6wZ/Bc0SLizhAty4rgwI0aJs+x2ghbuF5S659v9FYQ+nJSDzKIiAWCHpKpzv'
    b'Sm4q1h5XACCFhE0LTHLXdJS9H5a+C4Zz78VV5KzXAyhmqzechYjrGa249/3AKRFWRKLZpacL2+QBmFxlDDPwhJMP4k5eZASjWQio'
    b'tqykmQimNfh24lU3KyC6WuKd5PyZMEvHvMEKSR3//1N9aVn8Ef7nnS2LcKKC+Wez6rNqQImO/dNG4az01wCyuthXLLSWcB+2OjYP'
    b'lFhEV5/ZpmCZFVMKWnWLmt9RYRPzL0U8pi58Yd0RzXBl3G3/7OsM2uXB1jKCXnvIATwxB/PmOV+hGV2ILpyqlbHMa/QUZrOgRNAb'
    b'Lc8FvwXz87l5E2R1ehXtiJRLVdjiV4hl5R90hwO/GPlVDNKlqNEpYL2mn6nZwoWAgjGLBKe2cR2FbbQ5CB73PlipdkUMZqA0toJk'
    b'AIOoBwBeFLrT+OBbzB2EsA9Kc28g/E3L9uN5z4ONcUCbKuP87qN9RoLGf8FJaw4GPj+URkXYqB4odrXLIiFYqh2Q0OdkdR7MUqTo'
    b'yWa+1MefmX15F9Hf69yxqON7Q2fszDy7VDf8bTrLXaOX8HteVpX9wopM7qy+NZSd8GbF7CZVPEuwEuYh2Am3rloAqmPzFHZUbUYx'
    b'3AX3GeV92QkrAx4/7f6oAcuB8sM3pcCZJpshh3rhZ8U4QPeRbZMDIP1hNksg5655+R8DfUS6tw58X7le1mOGrXUtWnh/gXsrHDS3'
    b'nLEK+mr9SUV8gnKnPL+OyH3bD3yhZunleQIcDdgd9sq5LSlgZzFQWsaXp5PTlAJ6FywlgHu/2ugW704mXtjipSKkeL7a8Z3j3kqO'
    b'hMEK4YPW/YFBZg4G7kygEo7VtIgVNpZBTUwb1XHQRBY6M1cpt5Krx0jXYArjPX6kFKbPRBPONDw2+zNisQss/dRbRHD7awUGRIfv'
    b'ga4HI+xy/BF4HsfRTbB6tUjc+KQTxplb1GgeqwNH8odmXsOIODpymVFwDHHiexKCNVY2/nd9vXWv1gs/wQYdc2uFfo3zyYUJdqm1'
    b'ISkCZcs1CvS6MordEniUWg8/qBbjHYH8kMKco5eRYkA401M8e0p/7b+SK6gs4FTwFhRu5yQd0AlJZe1IuD1NBgi2rznna6KQ0p9H'
    b'iJuCFDsn1vrIEW397oxpOCy57Xykccgkb/Jh4igOj4ku4JWlADJICjoqSpSe2MGCGBU9CMghq2kmgY09jFzvvKzId/OM9MFGTSDX'
    b'M7hT8Lpv15AF0mN6/uqpsMCesHxIn92eLe3GUGVLCnJCecekAxuub/5ZesUzkop5VK3h5JbJdFq+WZMf3AlNk1YDoPt1A7R2BL9G'
    b'pBiPZdLd4C/6C0mOC9PK7KUsNXNqQrXyzslSgoeQq2YVIId4zXnlISwAl7YJiKI4nkJdk+pPplC8x2gMv2fHe1v6MtLWHD2kV1cO'
    b'+C/5pDs+VVPaWsfomC0/J+0GZtVQhCNfFR86mOUK0TbNdCBAPwxXrUkO6ccO+NpdbuiFlv2I5Rtj97bdtGOvr9lSzkSQIw6LOFoq'
    b'WUUc1tULo7hqkZjcjd0kRgv9lFkuPOQwkeqrIcHPMsco8VfUn+SESobQntQgFsJqp2jbiFU2roR8oeHv5puCx7u2IwHsblWlTYL9'
    b'3qutH/e6E1qzKxBRAHdO/Zd7SxM14ve+RzpcKc3cAcC46DaJUBsqYX5V/h5HDQ+61mqd11YxWPEJj2ppG5AgxI6CaLKhq3lswvsj'
    b'gLQXLyHJCwQwDtbuQRhVLBRVfcf2NeRVA9z3FDP9enIrRhf84ngSPoipQKJLzfiwpRcwOtNsusY8dkdBZSpHfBuHBFxffghh6D5X'
    b'gn6O/DTlwInEeYVFhyHpz3Bc8ZgJK3SgCAGOW9yRx+XMG2cE+UbSRjKEziu+ont8uHwg3LJJ0IJBEb9HfI45RsJyV/J3TdGA/z+Y'
    b'9PjVldinbDxIgNrAAMHnLBZzzYjxCNuahSHEqPF9v0OP6ufWywEakXnA0v2U2o48AkF7RmnbG5ChzW370UYoG8fvPv8uiL7T4qMn'
    b'L2h0broqgX0OSa4ZHdYMAByGCYbcY04LQBspLFD6hXn6GY1r3yucVCt/ojiWmr7AmLfGzb82Pnh+MAlkpJ0tl1oZ266ZJ69v21z0'
    b'nhGWeT/YL2gwLv3ULm0R/5/vBI7iLJi6oQHB24rBWhibY0jkor20X0xdw2M34vG1sa+5L3QlBlMZYyol4yWxAmUcdCXm2pjNHnxr'
    b'iVJnU0aAxe6I5FKGpyH3yds1GaquaPjXkImkDHPmFB3R38m5K0cQ11Ua8mJmE4DJtGmBmktfjC7kZmyXvqfGafoNkFx9tnt9n/QK'
    b'2HdyU1QdTM9VBpEccDgPglZrR3CVu3Tm5gfwc3hKHc5zOtnhxQzRqadRNTvrDYNoKpucZ8KefUW9Ui4Pgh62v18GjfhLC38OBggc'
    b'gweO+GNX1yRl7HWdDePSKBazexBWOTRTyUEoZ1ghd+MP/2IVUtwoMe7co5A4e/MJInOLTxq4nuty60IOAe2lHdwmCpqA1zmY78Ca'
    b'2lyXlpvqTJh3Nhv0kLOrcGIYBhaTOhYoVhVC2RAsqtP7UQ+G24VH6d5mhEMgig8iX68l20xh36bJE3//pmzRTX/Fk9XzE0UwzVhO'
    b'0STgZsu0JZuXhHYpAAsaPJn3RkI0gRUv8M9fiejbbHDSMoQtpYIj4m6u7LrasmWsQEa/J/QZ324Dr6Qku0YFCHWfF9zOZnv0S1Nx'
    b'vjzQzOYNnbe95R46Ja3cAdT3azExODBqHzFrX+hrcXWDAQC366b8XwpJ6riLcC3iU1/c6lx2s73/oNg+Az7+SdD+m41m3mKwdkSl'
    b'PhJwVdEk93ELSsiU6qbuvjvMlNOWGmrB4mCUaMlruL57ETxNWXPDCWSlV4K6f5vekF7Nte/0NCLaSYU5szwtlpwYnKdhX1KRLVR8'
    b'LEfkFUoJfpE6jFX4jRTsv5H5LP1SGGkmVp9/3bfiJxh1/XhSMoVWlgtec9zzA7MTBa75lbpWvIvg04IBWhPllbz1FFiNxJK/dl5Z'
    b'CFjEkn4p9FpxxX3f4bYg8hm9xS4LEzLcPCXV+7zx1P1Rw8bIL5LYmakNcD5Wok7V6yrtU9jc9xyFRAk+B58onvhTDGqV7gVFUWCp'
    b'uNFInlzxvTp+QCYnmoe1SvBzoXcgy2fEIyPEKfe/qSy4b220P9Ps4Ume7fuoxjUiFpx7L0nR80KYbyS6FSkRS0wVJxrEIpMg9h0Q'
    b's/8oxVZNPE80WbrcstaCNJIl63Wk1rhSG3Q+D2wJzOU4GFZCGBHatGcpru/cALMJjRZ80ICvcSiDOR8nnvrWP9FHd2uO6+pDgFso'
    b'tIC3CpYvCfiTDgmSvpe4sg7hOh5ENGCdanFHBa2WiG1KZkTtHvFa4a29hbxR34Px0wvYFiAKW0vY+jVj8pN3pOVejcsCfqxsiEgK'
    b'zxNDdcLuUGOWmQGAzMQM8Ty56ymb5xNcB3mlPvmzll7OqbIjFCQJUSUPjnUiFhNIjEvTKuQYEPfBpOV8/5naFSdMg4A5730LnME5'
    b'zuKebWLAg1UucArrzkW2d5VgRqx4w+6CRYYatGmah2h8lnnsshSd+pJr2md5f350bLpxjPpgyb1qjCW8URgnFBktFW84kbSborB4'
    b'75XvmNYO/FAjxnfN0iU3xEXrhKr2R3bGWjH4MH+2w2qRKann3paasoOyimyg5g8twpPmisrqzwvXSFvKvv/oUA17otRu+CC8fWZi'
    b'mm3AxKb/nQgeo0XaZVndW2i6JjA91cXSJsIDAJ9oRTpBkl+14xMFTTido6dnNaEExheSEojrEM/0SW5/7Wgl2sO5JF2RHspPKkPt'
    b'H99hCakGK6nezhaWuzlECzw3bWaqvEVpvzQAFxi5FcGGHmqxIOvxOlMH9DcPfZ7co18L2O2zaZPwfCU7dB1qZ2KEen68093YB8Wq'
    b'2tHcIbve7aIWxwmOFQ3aXKgJdIM6TykWqC1xrDXJOpfMdLUddq3gYbCJNcooQ9uU9iyb2YnuDCiTIH/qaSa0G9a+6el78kkYGApp'
    b'lgBzIVKz6jCzwCEXv5js82qFyF+LBbiNrVh01jr1SW07VISEgL6V9PTBW5ZmD3qXPZXaTWU+lDxkEdw7pvC2Z/pkf9mzEnZ90RHE'
    b'KP2c1tJOwjPgpuHPh0/CDbeTMCWkLeUtw1KoiGbroynGOb/nD9of4lqGDYKPFtt7Uttuo/ZN23/Z0ybLgAzDEik3OXqxTx0Isu9S'
    b'rD/KVLtI8z8Jbev/g2xVgO5QENYq2ghQLBAqvsof3h54VbPMv7dBxxItKU1EtAxfv1AUFh+JFtuGp5xf5RelUzhoa3IeNYYXaiP6'
    b'Zfvjo4qU2Kf3+aHJKtRD3TFIRxHKQ4cUNPgmBS6sWzHPgQn7ayRGfS7jI5xy+EPk4wUgINdcezGSHXy2UkNTN2K1daJaUI4m3rtN'
    b'kGk9xkvZm6hKJZUIOrwuKiNThmkA7maYs6VD4tl/Kua+9o4G7qyu8fPTxOilNQe3EKebXoDKBzuBxL5bvbSZwg7GK1YwqZUwmU5w'
    b'MMsYXiQRQDBmhBuR6zWKWWj363Pw+EF88oYt+1c72cL9jJYX9Pr4NF/rzHsBuc6Yihpi6mXFz3nNfAgiuVG4asqL5wz0uGQvOUL2'
    b'/y+OV0EcOQiPpRukb7i4BRCQHWCaz582uC4VuFyg1KGYecMu7brGgeIwomRKbxeE3+uI/93UBYdelV74WXZ3YPz6lM8SPrrpfplp'
    b'fh9E64Yc2xy2JHUS6oTzK/W/kYzZ+ppAmtWZ9uw89ljp0xr9IeCuRWILE69k8R63pEfyuo6N59B1VTAz7rR7Se+OxWRq8aqsvrkT'
    b'YTKzlyW0OChcPUMmAAuO/V3UEhi0hSsUQctdIu95BKzImWbaZguvEKGQO0Xb8UtG0AERCaHWR9vD0GU8X62Htxoet4E5AUsH0EZH'
    b'XSygDMtgjlJSxZqj4h1Hygq3oKxP3Lp0iyqfjWgrsLkGM7OI5Al3KemG3nAnQWHm9ShxKOZGYyb4LjSHqfuSqYo3db15ZOxdnfIc'
    b'bihvzqfVs9WgT+gm8dYrP3AAZgRImxoGG6XRW/LdRA7Owjfjpyp6ebxJAdm6Egck9iKpSnJmVHx5+U/57MiHUs58DVzTQN0rWUFT'
    b'tBbZ0HVDb84p1pekF9HKkVMIyt70loaxbhEVTPvDw+Qdui2iCvIR09xxC5Uw9CKg+pfeOD2HCVwCyEZQHIpcfGRRNqDUBpXhKdAb'
    b'Y0fyWVKfuUScefTe4qLQY/ft3QofrVWcMB31SIjSchLMMNCP4Ydi6RadMFDPkTJ+9CFPKTS7gm7qTeEQ9t22OgnyxE5Owxh4aq8X'
    b'ByfSuiI0vo2WuvvpB4rTCjTdB8WjPV1PUwAX123Bp8yVT1Bn1s6emQc4b+iQk+Eo4bxt9YI16w+HKALxb6E4drpANvjYR0uZ2r2K'
    b'2XAlNyqcH8YyEqhA2kTgzaDK758nukSoR/zAofBS4uePFYK20vrthwTC5p+W8LhtPlAvOJvcMEDmw7IuZrofE+/VlD5OrHMt1GRp'
    b'zH2PZvu3VGjhQJDU3UYIHHzaAw7E6Ro9rhfQuPqgREIDKNkj/jkS2ymGDK1WQlz1r2huMdBqfPHgErutia26CJGBZyvmGvMHKUU3'
    b'cqO++WwcvikaXoNpOhjSeRG5Y9XF4/zm18LmA4vce8CZw7WRbgcey++f+YkRk5o+1ftQwqRBZXwCAxrZnvwI+dYNgqGdJfm/l/IM'
    b'Q/PfjfbQeLz2Oe8GTuqhJzjoVlC39HyyBAWScoMB0V2tCDFgpAEKs0Z2M7yWAoQYpexCVUlaKsVDo/Z9PbddRNqdcfEHecFRjbx8'
    b'UunAEupEOLaRhUYv1WCyi816b4zdFu2ahM08YyjaO+sSPaxUd9BYJApGUZnaP5GYTkIyKuryS3qtLLCELEtbWicpP4Ms7zrll/QZ'
    b'S2MGHtEYq4jyZf8IuKyq6ceg7p5O8qbuXm5NHUGwL1qoRJ0AH3FyzpiTUOJYRjsRQSbchzj+AKW+x+yshbt5+dA8ADVN4ha8KA/V'
    b'FKeLriG3STzmNkxUyE5YPPkEA+L4RtdQnjkzzIGUx0YW3FKnw0bgFHNX0yMkN31bpqe3O9NhOE7e1K5sIL5bs3mOnkVvJGNnRBaS'
    b'ZqT95z84tuS1moEh51W5ZZZ8A5n0BxzYBHTanxNGjmQ8ztEcIsfZ+NGDut9Gmd4zQi9lxfR9nddcabcSkhtq8y2tGETBk8FKy2RW'
    b'm4jepw0P3hvxkB45A2d/UP/RC+RVGMlAOIHhLn9zmvD0vm6HsgwYJ9/h/o1AOPpc124J1/RZIf31mIYWxbNS6NTZpf/gvsGVGvbr'
    b'semLR4S5McfRjxYU3xwXogcB8VxrXG/V0rL52ba3tphU1Xu9ZJC0VWKgE5xwFfjo+IlnwFeMZgTKxc8H54QCmZ9CXLlBU0hCBH5c'
    b'NSvS1Hlfyx7XKAUsJK7/e0ABnfBjRv361RUBu4LIeKhUy0sJhNMOlfgEp7PWfeq/17d695CtJ/iaZ0gmqxsHSKrxQEQ9rsEWSxX7'
    b'bxiIpiHSsUFs93qaRosoVR9ln1/hdEDzUPXha2lXmz5kIsKn+S0guOgiqTuU+wS8s7O3TX+CmB+oBd0qYMM3kMpE7Ns8SdMvpFmk'
    b'u0+Gp40tN1DZiVzToMUxlLkaFWZbjXgORKO2kELVDIlRVq5GoHMe0oDajdwfHFP6SODG/BXkYDZ5WTM4rL5VtCaWTuhHtH8ZwYiB'
    b'bP8qCJsxTTJdpt+cZ6LCl7e7qJZx3TQeDi7WyO3sFg14Q3JXQaVuj9M4kOh3lF3z/UV+p027jlZnoS8KLKdOKzuxDMpEmAMx83Ge'
    b'wdWGEuvI3O27hnH9hIkAw4OioJsrK6sCKbduNwL1WKROyNB8Z7XdYfIqClyIGF9qmuFYEanBncQFiKLS8JryGfGTN6StXPvb4nY1'
    b'3PlcTCyugMya6Wa1GuxJDa+3g3vl3DOiy01s9ftlkedF+x4QVarVT+sRkUZ5SLFWOTHgZEDerk0hNYMPEBV0eS/smuI+r3uRMbH+'
    b's+jLztVQ2zCmvaPy5IDbc3BHYpmThLYx3XCJ8yIy0/+b5jrFBXiBoUVplfw4AmvGHjTVHruwEMNwdwc591hq3oQX1hgFCsIM78IV'
    b'Qs2mLloq7DaGYRnNhV+2HFhRX+AC/4rcroRm3qkxvYXYTjJJ1JVe2pV+kZfMTvAn/u7rj6AYo0qYjxPCI+whS33941Vh2bRVAMMq'
    b'0txt3fA0JNmyYQS3vmLDa7YF4bce7/xCuJ5ljcMDTBI+NL+BY5aO//3r9nM31VqRnMzNK+kKg3xoiRTlwMY6X8o+a1gpPz1BNRvX'
    b'24M8p/+WxfYKtzNkjkjcbNYQIpf5V0loCq9JuPciO+nirKM+MlpVQj8nBJhfir+p2x2vUMUpcG0A8RNCND3yOBC2fFUR5UZPOLJ7'
    b'RtKPEhkK2jj7Q94MPhIxbbx7gueR2HWithp9755u9+PJlI4TqEGwk3k/Uj5h18yfXOjvQoDlAPghnrrGmiPij3AA+nS9Hz9IUvsj'
    b'MIFp1iIWEAmvbUDDn5ZMafO0iEe2pGlKXZMBXhbentDE6U4QZuPgiFWC9esvLdfwp9k6cg9fZVM7fptWYZwydujvIOsP6bSOHPU9'
    b'GXPBREk9kUExyUCZW5nklbGVi0w0f2sAW8MhIsjtuqkQOBo87Sg64O7A4UYBh3g/jMBkY2Zf0H4HDriQBLT9NAZ1Tmt7Te2p3Z9a'
    b'Co77ox71UvdNopzsIjQgf+7hH/lkV8cXn2vSQjOpEsvNp32wcJtEngoFBVqiS44/9k1Q6wsCM8cnHqt7siwZF+Y4umQAW5aX/uim'
    b'b8Q/A9vFk4Q+X5pNpfurOmm4DxeqhlZVNouE/oCC+F8O0DOPSKaLpUZCexqVujYOVexJLjKmVpBG+Fi+plpmvrm6BcFvWTJyvTL6'
    b'Dbh6xW4yoJPMvw+/16lxfo1TPqeZgP5bj9gIby+D+vBhjvkcNgnfA8kTtFiMWpDxFrpRXL8KxNqc1bIY7/GElnilJZfl/7QNQOMc'
    b'/waHz86iu/kOYEQRgvgb3wvE7GLTL11uA0cOapRr0MP/4iYqyzsEadeDfRv3P/Y+FMtgkXirrNODBi+8uSmDYACSP+fDX30UbOPV'
    b'KnU4RoXFH0m683IPrC1VDzzBstt7sizhdocNd4V2w5n2T2nMYt2jqRiwhfTERwZfGvBWpHh5zlLR0Llycre5mn0KDwvh5lC454v8'
    b'O46zst8Wv9dkgkxiO8V4r73Hie+RQnDtSuSrdHIglmwaX/7l9+pxJI81RASR+kc2QDHy+1KKG7M30943rxqaPIzwFxB8Rc21HKhP'
    b'kRkgCVCC4MbsrfTB1PmdJabTNHyo7vH4z7fKjc32HNzYsPXkmdHGIz67sJWeytryIUCaiZSHL8Jm1yh8utJ/ticQhPcuuOALUQiQ'
    b'BFP0XqHhEP5qqpDpCEP3vYADiMCXgWvF5jZsAoP71IWh37+PGKfvB20iJpgmQG4Fc/+prryLVzL5xAIt/1UksDOrAkyI6ok49wYr'
    b'szBKWirkMfmmorhmKhOYiMbNOm7XD8tgTA1XRozWW9lC3RZBaHV7F5eRt4pULNU7rVGvLM5gVsrOYQM+lIv8RaaAjJKmCBqI1yBT'
    b'+/yneLPXYaGZH3CVewwFNXcirU7VpgJB/McLcSgA+WcUT4v46byICgL+6ZwwJ8vXyURp35HVVlJZ3okORQ9u7sI7WrUIJkm1HOAt'
    b'qn1zwq37ln37xwK9mnH5WarUkeKcX6GpvGRJA7p2eegffAKtlVhKSmSIw0HmJzukDoXTu7RzazDuJ2hKin4N2mMcvOzCHNUF3xvE'
    b'FncQ38b0OTHajEqtU5JMRTKlHieBuiq/Fd383ZnaZ+dPdFt+9GxkolHGBamw04RewqN9M0C9v1Cpm8rZOAvvSSUQjfb8T1m/z7gk'
    b'9Kug44gYdaeX36/HNA8XJ2fxt+Lw5QPoR/mhsxv+9PlZe1Ypbg3Z1KzJ+hL6a0CEFR/A+o/bTHmejYiNaXF45DwJSvsF2FtMoX+0'
    b'HztvJeMlt/g8czg4pMSDhb2u+Wmof+/ajJXf/uZE5QTT2Do/fCVFKF98Fd6NlxCT44EWsGMxo4rudxwjWeZgAD6bX3sgL7vcm3rC'
    b'zWuRF+S2WcDRNhepkOip351yRGuoR2gpdjWLn9GR9EVac/ouaFE94aHnoQcc0+JkFfrZ6tyRtEqxar7dzfNGPMw3p2VlcC18ZHPZ'
    b'+LaPS5RoRbwps8j/8geBxbAjRvHlB05OiH16s/X4NG3D0226BUojlkt3EmeH+m+1HXIu7IM8N26karhq50yLircmiyg1SH9lqCMi'
    b'73IPsPKXUrIItcjFcZNv/A0pxjexYxNpqORPupwioEcWzH/gkUrMIkDSMY1mBNY8W582pDem/r9+M00sHeTqQ9+tEsBVmjYSilp5'
    b'8aJ8sUpRRToQ+WpTloZG7P8S01JF9wHRpoUPas1Sv+4Ae8LgkiqagtEiq/xMAu+oGxgvh1AKvSKkMHXktrvQuObCx/WcQgZBOoTR'
    b'6EmeUYpMsp3w8rZxr8vP+CcX5+qZ2Z4Wf30SFSOcLj4F4nMBBmbGk2VHSOBufCgTh/CG+kbQgt559pKoe9vrci+zI0arbGF6+kC0'
    b'sbIXmAsD6fxkDUS3qvtv2ybr57o1JR/4Fdrjno0uwc1ZUH5Z7YYGD108GieUb1ctN6/czn2cCjDk4S9mox8N/09+0u5gfiKTlwvB'
    b'iVfNoSmdNBnWobZ1e2XSQym399nlknuRRHU5qZetwiB2mfA8c3QZMCvR1rKB488glmBAiNhfZ2ZmcMmCaQKYuB5LtLGN1soq/etn'
    b'4FWxPyl70/2il8SQPkSwPaZt1VSyhvbJXi/DnXvsVApckAxpnW0wrxhpMMZfErApRQMjT2HKj3cB9pgOHaY8RA25lWohFAzaFzQE'
    b'cMwDeuSMMVhfmWWIIMyiYwhbY527lgu2zgySSvSGouC6ZGLHMmxFruP7HWN0cxyW0CdBWXtsiR/IkYkj3ZV8poEvllsLSVwR8lTv'
    b'OAFMAX9EXUwnnq9Ys9Y981ZWeHXlNLYY2x++XzWH8sPh26QxaQZ2UtllMm2nyv2lhu5J5z+XqaYP7KELnDB3LmbaNpvYXE7G3lLw'
    b'P/OYkBntXD2QMAuKr83x5hHLq8CiHoC1kHlJaNwy/y5PAg2LpBYXwqoiov4qNtFjE1f3KH96wnsr3Q2MACDNGW9tWidBMJttCLfr'
    b'QnFBa8BnpIvMFK76lBMuwT1eRenFCKNg5rHhOWmokxIR74w1A26PJlZyczq5674bo1NmxKzEv5g7ZUYJHRGF1vJ6blrxFUb3YSpE'
    b'5Z9a1MM0mXwujlpL3mN0z5e4t3D0X0luRFrtU0dmiwpVvbml1gsYO31GjRQ4T0CPy2ti1Y3kkClehZg7LOZBWfBSAgtDBLP6RzDo'
    b'hvPzNCVc77BWdE0tPM54AsezizWqo4Ke+Sa7YaEEay2KwTS8BjVWvhatyfMRr1rOTukacypQezwEzfPbQgvhfcV0V/qaFH9g1rC+'
    b'6leQKG02mz6++SkYzKag/UOemySYHyu6BjQ7Iph7JeidajGLJ36qEdst0bTYl4zuMmnUQryicul3m1iKVMx2sicOkbvyBz2Ax2KA'
    b'VL9+bDYHYOgO1N/GDHq8ikHB/qo8IvuUUSUh9zBEmApmKm97uAarsGWJlTadakMdk12wLHlGlaJh+AHi8+Si0tQAzShOMCEBcwuS'
    b'VARikO3hR+x1bZlb7T8bTYGgGMNWf9hOSWnng1HDRCdeXFj3zVsn9jcliWzkGeJCsmzNbHVtps7UKEgKeBY/Vr4bFM73xps5m3sv'
    b'wGm6MM7ZojRGcV6++lMDMj2AF4eTVypTiQlTcp1KjWGwjNxd2FFWmIGLP2p6kb4UP9Kkfcj4R06CVit/8sSqwPjy5uRXITKhWmJE'
    b'+q0QVWgkJJQZay+cHfW6SUObJthSR/tqpGl2PdVXMXSeAJol2QjHSpOadK8uIZTVmAVMQ7ds95CEMaJ6kRfw7A2yMFsK5O3DxfWW'
    b'Xn6REtna6mTMltZ8MwDrH4zAIh+QOdoFmpzavfhSFQ1jlAKiU0ElV7gg2XmJ9a9PVadnbsSaS0/wrxF/6X/mOZuxSXy9JubwJlCd'
    b'ida0KdwrG+NcBoNhHoAMULGuaGyKMoDxQm+EHL8XcpjF3KCEvXHpY2mros8wIA9YGNC0uO+abYIErKAkxJx9859g5ePcKsuXRTZH'
    b'LXJdncVVv22GP2YGZgkcuv4xV1Mqna+Uo5dPqHPHzQ0+DVV1UwX3QGm02hJZ5foOMfMcKk8+VGBKvpSg9udiifu4avKmOFSQg5mm'
    b'Q8Cko6qbOGZ40hgMcbiTCqlp+Zu6KUf4iusiTMygjZAgVyepNZAHIEa4ggK/5Lv13CeBOPEpwv+FxjVXU1Zl4QwtmCWGYZPhq/0B'
    b'VqxsjbJO+lS5pYF7ooHT20bbDE4BfbBkTOxUMDYgol+dwmydFmuEiwEgaCgSbsfF8O/hWLGmnolGwE05XYV8zoflZq5+QUpnziiC'
    b'rW8+XaLWgTMj1K+aDIq1IlzG0B1x8Xt6z7wgGggFpbarDPEfUPVkM4zGi9EZJuFAvJX3tqNh2Aq/is9xqL+qIjcR95QswsS2824x'
    b'rTgptHOFxopi3En2F0N73NKt3NpwZoz3AXhlBF5IfQys/1+ntNmjqUOGXi/G1oHLoDEY4imUeoPqqQ94J+5wySQkJLz8Lm9Qp3H/'
    b'Cx2MnfrQuBLJMRcs64VTOlqLmw7y85vv3P6VKYLUKDFyOs7fWzKGclL+GOKzT4qOc27a/XtbLVmooV1bAPxC9cj1+7t4qMqCJGmn'
    b'M7kDK6vAV5yKSpnVrhfYpx3BShulEjIaUjGu1cgh90tQHTXeFrGc7CWLVKv2aKGQe4aDD2MqcLMQXj6GfP7Rt0F9W7Zj6Ka4yiQI'
    b'Cza3GnJQqIR6KqFrXjIA+s6RB0AVVMs5sdFRp6i3yIwBf0VrZpBk6AZxSzzTRNh8RN4toCl2p5RQ/Ods9FEEenhz6HmkdPIEDCCI'
    b'6f2q2yEo1dcImZn7S/e11JDvlL+prrKSDNpqNDw+oJTfkC10vjg1KcsLGY1QFYZWQtxx/SU1Hd7RalTYNXNkiikL6kiSk7hnLUYs'
    b'Kqo17KAEdslKaqDU5QK/v2NJVa+8qB6fHq30VDcf4W6CiMitrD1AzwjwsYUcnOH0V7X+b1mnK9yB6I2Rv3Omk4wZHgxeXlX1QDM0'
    b'4hfAwooz40K4lg5nNI0tCH358x95+IPsPSCwP30gE3tUG1DmhkUIl4D6o5UdC9pvnpS/lhcTNm/egpm9VlsJJjDhupq9rzAsK0o3'
    b'B+a7cvtYlnHD53FDnrpNS0Ij4rmNpEeFDUYIyTOTa1m6WQCtIjvd/ZXc6wAqYdQq9CQIsAXdVrdZ5L2A67WK9Ez1X7Eh5bqiI6FP'
    b'aYpSlkL1fYOKeggOYv3gQLIX+jqbDVgJdxzRnABLfFM4yVmHoxdBrl5SEubhMVyu9J1kqPMmdz12eHfaILadHuAFfXtaWUCmv5tR'
    b'ZNO7cDsgkiTYX5WjXQtGFN+LFuUQB2BWJ72LwkVwA+FqKyIKr9wqVRV9BKelSm0skhCr+pCaiMZwJ0YQ3a9QWfqLwopyJwa69UQy'
    b'NnfNvO1RQWvP5vW3/b+7v69bv61zN18bqMeB0yyiaMZcaL4YJcTBFSewLq9Q9D5lmpnOhZAbBJT0QZ5cLFNesgQBo4ZSQfeKVTLa'
    b'QnjMJTBntbl+CgDmFgYTsliT2ZOgMQAiqyr8Mb12oz4Jh3rvNu2sxd6v9V0XTMkfKd9rbikooG1ETcDx7U7bvhBc+uUhV+ELtij1'
    b'el/RkS8lPfmpMYgmiri//Jjhnkmq+YtqZnQpXEzs/RIDpg+s1QqjB3DAmPTGwUycOoH4uSpeWwrdadx9oEN0oEqJd+ud2RCXnA3w'
    b'e87gJbjKN0gMoKYsHo/frYR0gGnY1fNOR+xHceHfgYMhSzvt+U4CvZeEuKXZDvssXMLqGFVuWIVZs2tWcKiq7G3mkvUIIZaZP1Ra'
    b'nk2ThWOIWjUPawDEqCcitxzvOFoo1gE9/PwelACiSnYaXd6tEnf7tJd5FpnKEUd6qwKthQQAPGAvJcjHHXOJaF2VJmGJIQTZyR9c'
    b'eMryKdw+NfIgAuotD5S7bF29wwS8CT8Qe/ZCr7Cf6KhwtBEIvqgxaNqFjX2t6TfSEy23NEsRpHKP9GV+RAi/NsEtPWlHhZsm5suU'
    b'F6+wer7ceGSX+tVsqPc9FywalP4maJdu9bmGGMbVIGz1qoUJd5uHJy8UnpgbA9SI/j6Gi2wDdMWxWEoT+nqtOBNFS+qg3IiNW+C/'
    b'Hw2GpM23+GaZzaQWjHiev9Vv+9OtII+16lI0RpFgvV84E57PsitAJ1f/hpSJcfcwtBpHYQiSOrh5J675bHqjdEt6kEaDoh8OMsxm'
    b'+QyLVBXZ8f/VgRem+iK4aOsa0zUox5/waCDuhrnAPHOKZJpUjQqtW+wsiiulgeHBGssoHRrf+v7xXxI8Rl43YzT7MMkhuUgYfwce'
    b'5WPb12BbUYL8kjQOx4ZgrmohkCS8PLon3luuL4wxFWkvRRZXkjrXZVSLGB8ONxTrGnZPvOSZ1mKEEugvVC53XYYG+3viYVImjQhv'
    b'uPmMC3l1GtS726FQ1mVbBHqGDNwEmBECDdkYUZqZMCH2mLvGmRzmZqeDggGaqgPMpox8BpQI8uvL7Ba5hT2okQExFurgMToYSOi+'
    b'BCQotad6BiS6eDUoAT0A5QJcFfrEceMzzMvntaubur0y5ZPWX5YCjJKlVW3LoCrdR2r7vQhs/OnVt1fuoIEAJpvts4j9mufB8r/8'
    b'd7Su1Am3JXh9SS47jkavI5tPVk2NO7PLi5zNC4EpSJc1Yq5RqYOF2bruzHMx/eYi52JAQ0YHdTqfHY9ZHo8rUnhaGARfc9cnzfsG'
    b'nC9KHNR+AOEJebmw+PABQRDKU5N/swY7FmaqXGnuNnqE3LVuOruVdBXSBsd2dulL1m+qBGYN670cTF7laKge7WZsa7YhgloE68EN'
    b'84iukVK39u7r6OgOiWIELtcLWIJCI9NQmEvR7wTuay65M0Bo2LETlXsBm1tgTzUA0B98NSBzmyCRhIE5Z8f+ASyKXkWH31dAIxWy'
    b'Wu9ktszYNfogMtKBkYZhNQOniWPWc7STcv02B4wCrSoTLjmld5tkJLk3rMV49O9f+8U0RhTc2p9apqmyMHMN+zKewzSJRa+eSbZ6'
    b'NZy5p+etQbVt+zNvP+2l/c9tnaotMUHSXw8REPmp4wmv2A2yOU81tBRucFWjPAVb7G2MpM3DohwSBbv5FIe980hdzEZFqqHQZz1M'
    b'gBCX7luJUnXvAcuJ1GG6/TAh5akc9ShQSJAlL8iuzPnOLwEOx8ZmO6lM1OnYo/4OkwmMi1d8mJjAIrtWsVxLUqi0ZVACIhRI9QvB'
    b'BBht89c0YrT2k92Z+0zhoVptFsw8mxv28iLy42tGRztmIbmIMl5XYzHuoLPzrpK21Q4ro/NHB5ToGCLsyP0kaVf3EJG5D4ZsO/fq'
    b'vNALTvixFEG+ZnEP1RgZGzseAA3wJ806G4RvXgUIqTU2zgGvo/I+YhPzM6G5wV+KsPn/k6qZnm3m1fcnJSDvv9REorNd43EuoeIP'
    b'0SmRSyc2nzP47jFQvZ3RdPa3HX9bFTdinfBVhDmoumXTdBB+bJpCdMDy8QIv/P2EqH8UnU+xYOBruANqrvdQedWuzHhU+eFJVufm'
    b'vHt+1qgkYMvXXyy9Xw8ZEuC9PNGpNbBrEbTuWFICLC96yeFMrh3fuNMimwwmmP8Ed8fERfUqRHZwgV5JsosQluWpa6L8JQneNVwc'
    b'AvoQfkJvNxZAwGkALSXgu/2AG884YQBhQmu3ZSOazk2kRhEtIEkEXFunZh0LB6GCD1/yNNZKpH9mLxeG3OZbK7lQqNA/GNQwRlGW'
    b'T2kbTTSj4EshyyiSMrcjzrGOoHuH+P5mQyiZnybWSKWTWq1G9ozC222+ykpLGKsdCmwGFasHO9JBQx/B5r7oCI3adS3ll1cEwF2U'
    b'rmAHnTrlEsci774A6y+WmFFgEGLotLew5JMx8v7wWVZQyY2zXlAtbSDbJ6G4X81vmC+lnJLoXjGiTbixJLFhx3Udt9s3Xtn9Uehk'
    b'aoG2NVS2v3Bftxv7gkSCXGGiA8D42h5Stt3MT5O+m97lsV6E8DSc4SafbcVL9YDo/n4RqhwRo/qj+ykKKMVo2URcgqGDv0TNyvuG'
    b'IKnglU8PbrQ4OXdXWKvW4RvQVuAlQP1cB9Ls8ThsloBqvPGHVBS3XRqIgMjrO9CzXQeJ4mzkgdo+ZMKbiqlkmF6z2qxZOGjp0CBR'
    b'AUxQFtY3m4trmWvtXJgklc4D7xGa8FQ1X8BJ1l4ewobWCetTV+QZnLqxHrwhQUQawQswmJQmuHEOfqsVeY+tabA0f66nrpqj3XdM'
    b'DgzC4WOyFkh+cAi2XjCMhRyqQqD6+SjVY5zpiFAEG7GaE9GHLIll1NJrSXn7zlLLNyJt+RGtqsVQLXmOqwOs0BSGvDYsvR8t7INw'
    b'9ZUj3jnTJhDd87wUjP3tYX3TXCz0knqUy3+pp/UiUIqAOP8SOHAWpuCj4Whp2lTnioId2SNU9k+t2ZxBduXexyiWAd9+MKXBfiFH'
    b'tgXn6V/NoXulBFylEOcRL/fL8QEX6IQrMhZD+SY6NFKUSPSRvRPiAbKY7sskVMn4FXbhAks6NBS4OPK0idrq7e3oHOGTF15Tjjks'
    b'PqghBp+L/ja0OQSMEMp7QNwNLdaUKFwnwdjAzZWOwLYHRO3LI5SWfSzcmKISGRMIm45jsbKIX1pW+8+sIirSO38Jvi2SJZkCU1RV'
    b'Z+CHmoQqC5nDVAeb8tITv5MtcuAJIHrJl8NfzaMf4CwBZmIlqTeKWia94PhnxkofjuqlQ8BE5i4QzHEJEilcQLhH0t/h+gNAoXLm'
    b'yIpo7+ZqHCz7rJqhE4gV/OIVNlVXUDSSaYG4NkOVnsLFsEOwB2OFvAetQyOc2alAhNBZy54LP1IQpznJYYZSaIkgHHeQc+/kwPZ6'
    b'8pAg1Lj9SKO3pjPYVGE0OdPzXZaj6t6P3MwDSSoZykWkx4a4GDd6zGqxz/yxAtBHddOWZhDwh/wsYOv1cp7vJJQR5zT0PMrEQYvS'
    b'nWq26CULP104ZFdSjlCkqYoCwYFWXyIxWd2sUUHhd3hyepU699klOqO7p+77+8gnCP1yExSAKDFPsAbTiB26FBT8DgSumIh4OFzj'
    b'M8LCRYP0Akk64kK8/lEFyo3UkXE5eDeM7beQi0btt1Uyvppd/bnFrdiOzZX5c7v2nfJMldzPP8Oa1bJQ1EzcwSAPbo8s4m1UFUT7'
    b'SaEFjs70Kkm8uPD4OV96j6QQZEvWF1JSjWJ4QzhqrVAMdCmNdURFiB2R6wGS3BQ4hoh3BjcIzRAz8VjCGVaBi2uvIKHTW+2ZL+NM'
    b'QfuKhUCt4YI9lzT1ErB8kbu7D/uA1Cq5AwLR1TRuaDmY7oPxWeJDGRgxga+PDQ7T186WNro8tmdeHmKSoOA9Dekazusf/IwAAn4B'
    b'2IEr46Hb45h0UevY0v8E1rSe0IAW56/L0BqSkpqE4tIiCmOedUC3zi6ukaHJmF9Cn1fzRc+cDKJY66rFyx55Nc83M17nRzEnTUEC'
    b'ZXVGmCf1IEU5ep+2ufJoG5Ig1/lCxxbvqcUEUtXyQkE4BSiU71qNERHYrZ7pEuOBHHZrY/+l1op4S7ulGD1g33rG/+xlMOBtrx78'
    b'50Ujra8eGNUYOum5+ZUPJiQB1sTLS61M3ZWdhtYgyQDou8eWl7/Husqyt5D/YxCFKLPfunj58pFM5KIWfP1vKmc4AxH/G0dNgWkG'
    b'd50UipQQk1/UyJXb9McWgllHjcrw7KkoG+k/Ts/R7tRYKlRzKk2OeqNsVaGjGd8YM1FDqv08I+OCYROP0ksvyAXlKR1BFUd0Hc1m'
    b'jbxv/RduoIPDYnIA6JfnUwoKzOKT8dQXy2QsS1VacN2AAkQPiDdM5EgITaR3qSI4t5FRVXJBcfe1P0Uq8YkLKcXZeR8uHzxh+hRp'
    b'4coBKO8HQFB1AeAJWbm89Ad5+xos036KOhZ7/JP1y5lGlt6Dqx+9V+kLdVsMlKBqxvFZqetvcO3kOzkjcC1oUY8AmCSeEWzeCKro'
    b'RC7+bzPxugj3eTDJXSWcJhUuO4fyu7EoGs8aNagqgQmy8DpYDo2We5b6aHI5ZxrAnU2RTHSD4LeqtubsB+OLul9Rr9a/9TqOxEkO'
    b'3bxuXola8xxd3BiiPXtyZVsbz+v4A3YsZ4hW4gU89ghGs+kazeuo3OYB4OoMtJpoMvMqqg7lIoLszg5WhMyNS9/GkKs5F+kCF2Yq'
    b'+LB3qE3RXR8vmkd5Y2jnT/WOqFIz3YCXNIJCzmpd2roOIGT7IgIPyAFpnmDDhQnld2PJ597vpmNlQZw+WtHPQqEQql4KGV0m3jFy'
    b'r5gt4ryOeAvEiFBP3n7NlXeIfyeS+1NvPaaztYWNqWE9ltAiT3EjRURbtNfrBqhQtlABVMnf590dBy7HmLxBL0x0rgl4OZngL3xM'
    b'JqBARg+WlCNEKlnWIECk99pFBVweTJ0tUV7gY2JnDvcmnCrERcMou0rR/p06lbtFpFVX8YhEJI4onc6giphjFx6jECJHDvkhE/up'
    b'eF+AFUgxaJQrEuk9mS1SFhM6p3zpwPk2Jup9hvws+62kcpqcrPoku2A5hIyzQi5DlYsmTfpiokiQwD7dDoYRDIdcXJgBRIDVAz/W'
    b'YqDMeACoVrRnaC7BbVT6Lr7D5GvQNIfWOwyiv7D6OcPlxeWiGVhHXzVKiR0avLbFZVVyA+LwXFd5ejT1KehapTUfJ+rUyeb0ka+b'
    b'Td0R3o+Dn6L2imOx7kbqbJ7yvE+cXWgESMwAemftI+0sISJGdx8lwBuKFz5xmKm7I3oUmmV1s23eOsoQXFTuwFc9/HlSAAP0XkuV'
    b'IVytq0h6eJMCw9WDjhBv+mbh/R8Vuqw8DYt8S3QWbUE2jT0XYzT5d50y1q+j4tTD6IiUF7U9dKzakT5NsTfCMgkhUBgaaZ87gkfd'
    b'FLJeyru9i94NgEybR5eZPMh0SzFc7yCPWQOY6/2UZ1WCKC3eQXPa/R/C0L/9mfqDAh0HO+pbyMnPnscHRGu1cUjJvDUqvyylGt3K'
    b'd93N2rc9q3lsMCz9QPAbaaeHapEKFClGqdPaEQFMeJkFqj7WX/iwdlJ5du1QPzidijrKcwPGtRwMgBjfAbcNHumE3CYkJ4ZTQsHY'
    b'nuFSV1xDkC3U11DtoQBS/gPZ6QIQBka7J6cEzy0Z7ZbGUnosy9TeOzr24iKnqYGluILLTdQOb72/MD4b3HHjpfhIJsHeQbI1OeBl'
    b'vv/0PwtmyvAHCDlHS/cqLPikFnFC2pfBJIaUpe+oRoysa2DwdhQKIkHiV8U52iG06q5yriLSX6YvXcS8A8PpSPfOb+8dI6vR5cxf'
    b'9r4LjoV56heczZZ65jWEqiJIlzR1BmuVhIaG4IsbZOEpQj5xAW46tCkxm87eEOCZHwu9PmZebWvmtvMpSaHwIjtg8ZZhxb5jsjBV'
    b'kViz58OxKrsP4F/xSBTs24/vn3AoYNqr1tF04mZ2LLhVoRGUN51Ow36fnlvIRd+22Hw1a/CBkJ8yZo4NWgCTZraySLI5x4fsUxHD'
    b'qEfHljGnNtcH0IC95IZWezz/cDqw45YMuAb4oMhPl2WPyIn69AZRctOLhqZ67SluERr2PyBWYfYYFdC8QqFaQWzL7afdupaxx+wY'
    b'WHeuK0Ap0kqMEBkZ6x69meHCPDeYi0o8y+/InYuKaDRgBrCIal8Vql/li5wTnSqB2DyO3CJnFWvCHDIulRw2X7kmamPcy07ZOCeM'
    b'gNGL5NL/kOggfECg2mHD3T7iKEG6UI3T0yWExKhibxbAdyhwxwKba4NCYNdFzfHWf0TamUClRw5RBU7gfP+5gfffKTaDdkTG2y/1'
    b'N6jtTss8FFk7LE3JKDBTSjg8TV5CD/YTc27fZtnMAyTioVaaKifJuLDk63fbJAuLKGHNzgxrMmN12gQJoGIrMwEga26yt/AQhWwh'
    b'KjJ+ySbGIeNf55KITj8+D3lFrT236xcybdTCydojusIVhc19EJJ8luSJuW9CplEPQlyU2tE2CBPuij77E+VdzLiNZ6+lmTkG4jaF'
    b'9I93W1mmJU+aTakQguqvhPLdt10/oA4udEJy4bxJfC2oUopgYP+fxX/G9rLt0RTadtwfNXJrBvyoWeoqntmp2xxKEvn12Sk5/NoD'
    b'xtlTcCp9Od7UkMYyXIlo7knLR6vfd685a7Yh2+4w+vgS/Gl+Bj1JLt1SiG6igQsjKyKXsrzTu514nbptXj3PBq8Pt+ikHfKl3IxB'
    b'I9OtmExx7pRI/hwRSdXBLAp21jrUs1lbHHcQN0rF4YlQXhX2+j0t4GXhHwollXU1Bs4oxc9T7zkMRi0+ngWc94SKulE9g/B0dDu8'
    b'H65ywBc+4nLxnc6CO3y8nWDHbBbZgyCOHKbaz36zc318Qbe1DSzrtKdfbgowlGaaVC1yOQmx3NhzVc2vyjsmKzoAoC9EbsWAypjb'
    b'X12ZxplzJk//8Lp2vS5OE36GAvgpqVHYt55ql7RX2pNKqwRJgLbDp5pljFfB9qM9IaAB1nqtrW34AFjWtZ2FEwzl+mkCubvPb+aO'
    b'JgQ4ASEsA334oSrjby4qz5AdbqXiqf+y1iZ1PF4AOhORhnOZNM37sUKAUub/W86pHUHnao7/LOfK+/ytvDktaz2B/DOBnryf6K9F'
    b'Q80zGisjuDEGTZ1EI3dQd9wyJgiLPkYW5RWwSRz23uztuG7Gh3QTsUEahi+WYTrk/2pHQd5LpmlaL2ascszZIb9qtvjxDuremShF'
    b'UlL/0AIuzwwUWCYs8uRUbFjJQ1jIpv9EGtIQc0UjHH3Kt+tU9xngQGNXJ5CylCuUHRvNifQOmDWYPIB+4+HLfZKZRsTX43yRaO6n'
    b'hlvYkbCw2viCl/U7YBu9yOYJdDxjRFHrl9q0rhCWAy/HAFuxEANmC+fLT+QYcNNCntu1wVHYvQG5QBj8a1Sbgtd9iXA/BdVR+pju'
    b'07oJuq0vnBd+vXeXFAePdmL/D6yjtL62Iy+LcCCBInlg5jUXdH99R8oxait3WxxLFYTR/tIY+ZLpY1HSje8dXeXsutsOHrhG/v2f'
    b'7imIg1mjCtwkbetftF+A0AMJy/9/iZ8ZPsaE2GhbV3aVi7Mfzx9qtNKx1oZyC9GUw90jd2d34/xYz27d2PvF4o8D880TLrJ4/3g7'
    b'IuXAiIl7xNShwu6TFMBnv82Zxn/mxt2zXeRSNQJYG9XLccYNcO3yzZ+V8g6S1e/xMKDgSVOODDqAjYTIvYOcBo0RKfNHovqOunDj'
    b'w6LMT5cM4qBre2PSQJsjgboxVnQh+PDWcQ9IgHY/2z2+fZHavgQsYmFQDUXFfnEgpBybWklCwYrFyP+dCXfp1UBAwjZW+La0ZtAv'
    b'Y49cU9kLsQp5UAxgFapA2QmQ9mMkZciq3VTuyB2xlC02OctyeIjhaj+8GU8ASwt9tGyaEa0sWrZlt0uJmjiiIuEQdHROdJNn0coV'
    b's2pQyxYegWPWi60ExULtDnCInGCyQHG6aGVulLFFGDJAf89VZ48iu6XHlyqASa0RjkQZlDifCfpvB6uc5+499p5TY0Dz5yDgUTKL'
    b'G2WPgWmg7jq+WciDuzCc2dSwuh+IJgoa4uAVbR/o8fPjz4hC02xGhl7fgZCWkQ5Jh74QTscOvTSnOFzTS0lSTKO0GZvKnb2zmgDZ'
    b'UgFLLRVBaxKmrZHP7j6YlLDDfzK00SsvQT3XFEoQJaN3v1V1rAMjixPfZTJiMRswlg7Cr/1gawy/l5HAFhtvFz0ySoD+ngLCtRKj'
    b'onoOd1ijP6iVueBXAGIi6+cl0AVs0etl4JQaedLIbt6Z+G7dQ/TbmnXzmIidYfRQIueM6knu/h1ZFl4iCyswkkICBOWsJEHrYx4q'
    b'adA8gU9PMtPl3LkZrJztfOPRjXNQffG+vekg2Kc3qMuRGDsIAGz2Xf6yHDnd4+6JQ0+jk2j8uW4B4XglU9z08YRSa/CNDj3H4c29'
    b'CWwn+mB5eF/YYFyMaNUElk6kZMBCcsjkw0bUm8Q7si+dTqvjOjnJXzsqYGGf+jj0/sq+LXibCKOR5RNQC1/K1LzN/wa2lWLSbc1W'
    b'ld0XsLy776JD9ygZ6f/FlmRz6AU5rN4D+8M+cXopGqs1fHIqLgvI+eLNGO+7+PmagCAaCdIAtjDp6K6Ju6JkK6pR/uHAIfPyquAe'
    b'p280fJ4HfxlkZy7ogL4/IWMipn0LmilErZVljqYAHKjEny/2mihW7MyP+XQaklKtg/XgilEn9vdwTdwYYjOMHUD0No0YU7umgHw8'
    b'BRP6tDA8hd5STrg//CL5Nd3mq42vsJrToHUdv68HrK0m0yLQFNaDhjvN36IN0ludiGThtSpB39CGSanf6zcNTTstN6fYeMYl8nsH'
    b'5aCqiXaSMvbJenmv4C34GR9lll1H3yW3BgEGhnLvw8SHqoK+/TJE0yntbf24rTQS3VsBwatiMujCNHvzDO1aC39F6WqpSqGBVuvS'
    b'REAsjUGXAkdd4NBtOpxdCAlZqhH6Yrv5qTy3+//cceqh0pZUdVKwii6dqRINy1oc3rvJfa3KdsOtHiqJtd4354bjB8B15tlvTOLV'
    b'sR8rPnjWncsR16xdOXM/hIEkQpdX7J9KHt9SRhxRfW0867HeXOUhWJbfH86r/oq4M3kcr10IEoUfxUJBf6a67hYqKVgFptD/JTBd'
    b'/bYosSSPGWfy0ZzUPV9Zk1Bl3JKHA0KSoG8MK0mYXviOSo4IN1HO+1UauIEuq9BQXhnGnsOvA00ww5EAvjsah6W3faYP4kBVneBI'
    b'w+aNFS2VvY2787g56kkjj6l4PJkbc4vfJl+NQ40U9tn+8GybPkZfeEw0dcLmxr7DgcEfBbqNn98c7DTTraXJKlvoC1MG9+Hl/IJY'
    b'L2AOSvbiAAuUeFyJVtGzyv0m5RMDkpXvq14yVHeNJqIZzQBlKiMkiu1nOyNdo7gIYdy2Ef8jU0FsSfp4fl0La/oKPL1a5Ne5s+fd'
    b'xbf8o51ncuydphR3PSwtY6IDKyBmFlmys3fRLwf9gJtzobX5YYoWYnNLcAsvvnaXD0SlB0/AQ89qFbs3qOBQJbGG5tUkcMoAdbiH'
    b'jX8so0/rzixDAWLdHAHW7AuE24nvQuCDS9z4N6M+ZzjAXfX0XQ5QQtWfFUpWnKNK9HPQVS6JUdAugDcyRAFJMUaX2zVnwxpSsl/T'
    b'dU68CaWM6RvqTiC4cioIGyE9IgWRbbd/M8GAUpuFSHJX/8FJ/rE2K/rRZLZu+yJfs6zX1PDG+w953E0e78wCs57OHdwi3aO3iSiX'
    b'0BWbXJESd325ig8/QVEoXCPoEZ/hmbR0xCY0vgJWzuEJkmT2KSnGFDNhZ2FrcNRaSjNP4bf9+KGgL5VjgCMeW7FmOG/9XHIZ1jLo'
    b'TQxXQ/BCNWs14Q78LU+sipHaG6RjFZVlRb9urzOqQK0sInQYFEouPI7m4DhhJOABbh0CdRF9M4S4qnOtLK9D+wwatTscQjMRzYdv'
    b'Q7jexMuzlbD4JV73Qw0qH9fOzt33uBwwf1H7Lvndk8En/2qr3j7XoJZE4bY6rcH6FdBfESrdgcGy+HDpHm+SMFHHg7mWi7YHnzo9'
    b'72Fm63DHawqmJWt4M86LAGYXty7wzVClOXK5ILgNZlccdm2f6ccE5RdkfJuFM7ENKbkYGqI5prEogT/mcHJegtkuQiH1KUgvjgRk'
    b'Zt9V2qMdjepLQ/F0ToyuIff22ZbPSVT4LbsVtwm3XB8rgAd+df1b847GsrR+8tHHik3AdjEk0akg8x/FF18/ivKQtI3ZdQZIxfFB'
    b'1y7MLWyXf0M74FP8BdcCUdvHpXaXO115WtTL59l1ONlCPfghL/Xeri7mMGow/TDjlWfie5iSAwq5Xohqmb0TRmur+25BdsS8L/ZB'
    b'acIYFcx1alYkBoSdr/NYxVbBWKUZh54wIZKcX+JmvVlp/YzWKNQWzcpN8OyLzSDdXfPYhiNcL/z55kWOBuEbt4QOrSZwvp9b8xnd'
    b'AC9nprb7eI3PS/u1cRAz/3NtlDq0GELd4FMX0vF/MOpk0ng43LXsF6/2TeRPC2lRJOqYTsWoYg4Nd4zFN+HbfViRnJ/03OjmvQgW'
    b'VJ/TCzNKwu8Ib/RxkeseMbkZjx9JMlIGD7sEJ06Pbf61uOBEMvHOMwbCGRlD9Va8xZjD8FkSukbsKTT1koTUoTJh8fqIJZOPuech'
    b'vyPkDK8F5THHY7tSNe4sz9L1oXJa/OL/LYT+trziV0Gi9crhYrj5Gen0KGOkGRoLWX4VI14V8eg3vMB6aWu5rGiMUEFiAdKI1/HQ'
    b'K1ceTRCKBm04oNdcpli2lr5MqdgBdc6AHSljPmIw5SiIjEwEMP96M8wXvDZ9jrOOdEq0mTLjSj+gqWwbNhrYzW+BwS0r/h3AHWEA'
    b'CYbPx/8Vb6pawufnt1BACwN3SRrxIZ3vERFq/69X14RY2t+n9nIa3IBDu3M/kbdxpvuHFx+d2HHjULpGOrrzTYDJOnpSVg5yfeU9'
    b'XI8G/aekf6fj2XmmMS3Ic3tP7tClezYVnKzL5uyUAj3MWGugAB4jW6bGQPE9wcBE+dO38Fl+FpVHOaY+Q7W2ob8rsgoXd7E4m97i'
    b'qKxrrro2iD615aVI6HZq0LKu81b6LFp64qZK7d4wO4L9PijXV01ahg0zPhou4+/SA/M9994ZyD0JBWB8xKMOy5Ddx2LbmvN91iWV'
    b'k3HML+ZaNFrG+JUPiHv6FcB7lgeEID/UALK63jkkNTebIJMhAEJh4jZ4NO09+HRcU5I7f8hL6i+Cj56msrh5JaarQia8G0Qg+RQ5'
    b'VWT4Vw7cnzCeFCgzPvdwAa0w10QQ0yMNd2UAoZ8XOxgmHwH58O6LadxRr5+1m/TlEcX24cKNUC96HFyIjY3ma869IWn+gFiE1qjl'
    b'9Brx0GyhwEdMKHUSGckhHyoMSiYGXfIB4VnYzEFzyfLRBrRSfVoJqBCLv4G6ccFG8YfbE5u98p/Czjv3C6YaWpm6jfyFjBTp27Zx'
    b'uyKcDHzyf/4Njm7ZEG3dDejDaQ5/vRVtNAyZCVTtv73Py5Jp7dfBpBbvy1mIyAfojJZpSccBA7ENsyob+REcUbQtPRL0SEY9imNb'
    b't0JsZIhHSCiyZ2sPZl2XvOog7Q0PM8oehEOsaWCKsr54g/M7ejbIdLdaCb8nrwMfwXApt17YChCAGaXtbHJruzb3qgvKWn/QabHz'
    b'JIfuu8yIKzvwIiRqSwmLCPRbW0AURsC4tuTtILWrDb9R2UMF3iz/m81fsC/T7Ymd7XI5ZIyP4YLa8/msd8mTNltp1tcxXONs5muY'
    b'rxMadZLy8m1XugE36qMS29Euo3rfDXtknn45/ze7Fv5djwGG5wfRSNp3TOuonwvNovhRqqFLU6TulsDEWXkJHg90bQnrwwmz1kxp'
    b'ooC1h57ZD74C7gf5oghfuEKqvzRsqSyLp6LpzyClDkH1VifRBPMjOO8a0WqW+8aNxCR3QAChiBZfZxC9/GSgh1P7tFpUBVsCYZnR'
    b'qsdP8lTWETu0BgCCZBHd5xUS0CF7cGes6EKZJrWgB4VAdDnecw93nf9oJh0u6DO7C4/dCXwT02rdwc7I1aGy+s1/DQqJGQBTmn6S'
    b'yzO+xLFRLq0jE2dvcVZYahdC89uyReGhNKqJP3vXgGdUgBDDJ0B/OaWlkKUvKX7T+aGTqaXnvD5sODi5gQgC7n61QKd5Ao0ZPq15'
    b'vOaesHICGqmy33WEF5T0fnwMy3VvysagYRAZ1ebtgOzeBrASJw8owjKNsOhX2mVuWGTzQ3xR/N3sHnZi8dqNHsta2Y+J4ofnUV/e'
    b's4yxTjScxEiVyQDiGxVJdlUiIanlKnFCwitTtz5pFSjVxocawbQxhk/evYxAV6cuFuuYpbnzAfAB5u2+GEs6eCAo2cJlPYUbpvTE'
    b'BQVsexmiX+lcCt5cO7Of0nFCG6eBEkawD7IayX9OgiU1Aiyri0qPt5iymTWcFMhdPW8y9tEebuLXts9j/hwsQbxgWlvXgj8szJ3V'
    b'rEWs7Cq78g3/b8zIWgK5p4DPVc9jBQt6/XRwGZ4lOGmirMwaJ7ZZH5zgd5zOJvGVcY7WX8mkqE0CBkB+y8RbjRiygrcI0c0YWm5M'
    b'qQkDq1puaRwgBiyI6qxbUZoFiGK0LppoV+SVlDYuDa0YU76nnEMtfZ94XV8zquWrkE7QtbRTzHEX0wkJS2U98HJ0P8l07nl3vhQ9'
    b'6ZR3Z8AxJpi9lv/8KeGRqvsYYyVC6pcUPHZZN2+yt+0wXqHhFWiT3/XMjwvb+TtNO9oUtaEAivDdUekXtiN5iNhPmFcw32Kf+mjz'
    b'ogU03BGm13P12lH5M9E8iwLXYA5FYVsLRl7wGGF2EFrAhcu3Te5poiVgOclCFr66j6Tz+4zVG8aoC6OvE8llWvMEk/+e2v4PYHFc'
    b'5++ykMCSidMWmBMRNt2svw4C3xLtJzPNneN4f5Qg5/i7a1DVG/05ZYR/YvENtNbnvDhjfwbIGO+HnYilmnLdEwEjNG4YAY51Rb+8'
    b'9JrefggqTWB4UWpjv6qyONiw2qfd3R/ABS/Qa8gWe8H9x73DGDaOb5OfLTyNPGXHCHiysMGAlVyE42XFNGyYUdZz2VuQmz4tAY+V'
    b'zUGhWltw+ekKPY8HgPck/JbT165HUoBnn9oiWs4253JwQzAEXgN1063Sg1ccr5qvejyXFUOuPnP5gzhiNXFzja2yK/IVUEjRZCpO'
    b'WiUOupTI8fu/OCeF4mEdWxLoKc0yMmKBis/msnwKhxAwey+2xOR4TnEZXCqgTF21JgC620SFRuk/1a3teQf0OedJioUfnA9JKQ4r'
    b'oa/OmbnVwthjhyU43xoSELTGn0pShEdR1kP0Z/q8HT7EFhICebnt2RDQu5CG9+QlMyNYrJgL2iZh6v7yjL4dAUNLFgYtsVTp/WwZ'
    b'02MIvcM+uXj0sIKSZUF4hltMpy9WHFAAo0qWc7UjjJwP7rlgb/MteLPDd6FDesjpf9DqFDncfcXFUu98NYX+r5IHu9iNfLibumtV'
    b'Agn/D0xOMzMtZEmJhVMmlcmI/JFcDHJuzfiCJVpSuoid7v2+SpKAJUDHhlNGqCgQMtjKuIDEjYbqsQbvpbyu+nKE2U4gS3dWFRDP'
    b'6U8nEq6GJEK3HfZs3ytYztRA2paEvHVuXOlnjBZ/wTMQbm1cw8TpblEG3SVh9YDt3HXuodwZMbkbJ1LdtO8oF0tQEqEn9ronb08E'
    b'GQ72JeCESFxJclUVDx3mFvR8L3V2Kc92OMF3k6hUQb98a629/8XQ+wjwLGiycevfe+tkA7ucxSn38FVTVWvKpFzTtJ21VDE+qqiP'
    b'c6YG7qAgmUQEvQEFygXfNNfb4AUsrmrD91+9F13otgENffOny1YibvuedLwMOrNw+ly4JY7tAeY6cOgM1DCoIIecQAdEc2/X7DPT'
    b'ucu5kmVeqbAPDI5+K2raLdz8NE4ViKwAPs1nPYXb0FmKvvrf2kDGxbpXEy/66xncV0rkwetkR08+iGlLDskbQf4yvqeYc5nxhZmI'
    b'jsbMEgubh1tGY/rhXuBwAHBb7YToDjEiRXECzgI4OP2VFxclIUz8MywjbqC0WtYXXxsWURtN2QU19CW+SJg3t/tKYz0jUfqG5kPm'
    b'4P+7ZsCc2HM5GxpTwRQ2ddDrVWlopbf8YebP2vz6xvyqd8yj+D8+UTUODtTxvO5OfAF9Gts1c6vZpMALTFpPTK48O5mSMr5RkO/Z'
    b'DvB4ntbL3aL3dfj7m6KCsI+vGYWJkU2Am5MftEu8CIft6ZuYPzi3lYwngw/qLC8hGGSIC6WYh+d/U1TDXRzYy5xBOhXSh+7LHVrk'
    b'tmOnfD7cniIiaz0f+B11z4Y/5A0FMWrHenN6W1VRnspH5Tn8qjrd+Zuu7WqVCUPfXcGCf3pHT2LE+WKR7n5i6l0LvBWYdaZAHLQf'
    b'eYR7HoJAHsEyRlrzIvAcYpOJppkMtH6RBdWB2lZExvwxivRx/CKo86MVNpj3rO0QO2A4NKV4/+8GpNoDOVMPL+siq43I3w6mM2Vt'
    b'J51c0KS/MhIXRyVuZyyCHalutJE+3uIixKnblIbBit07QIMZR7duQCfkAPMNsNJ5cQVedXVK7dbEg+qc2z6iMwzxGD30CISifH+u'
    b'IO466evvukI8g+w+A+ntkF42dnN8K/+wMi1llwSNmzKET3yxTdU/2j08mGleiVLQAYJytm59T2vE+lEuGwF4C3ALrPRdZ5+JAz8C'
    b'KNhy9IpCcp5uUOv8txxKjrPqYfRByDWY7uXxfEq8tgiPSu/lqqkBvXlS3SZ6VzuLkvd0/7v7r66A1IQ+gjWQM+jk6vDXYtNlHdTS'
    b'RlE4ya6igInr/GTOJB2HuzTCOXMqyZ/3d8t3Ko7vFPbu71HS+lTv5Q8mY00u3D/sL4LEHQs7WIQgJVAuxM747JomLQ9KSUAn7M9g'
    b'H+tttA0KOHu4rceVR4h5IMcmkbw7/x7SDdRtXFpkCF4qi/n3mpbETE3f3yuy7qcFvlwOzT9K0KL9TrbPheErVcQrarvmQwR9/2Lp'
    b'GJsr4J8hPi80u6yai+oFgJS0cLd4yzc5zkbyN/VZeTKl0YSTKYBGXeuy4UwmUKwH+UlsN6wQuXdk7rz4E+qF7alKHWutw66sr/bh'
    b'G3b66+RyX2fIR5B7wvcPTQ7np+3uKShK/NWAVOjGMhlkhgvufE5f9QMZa8vg8mxKgl6GhrtICdsfj+JOdpAxs/a2n2rmG8wmCtHk'
    b'jhS5GyoP9c2vUOrCo+NrKMow9FbaVvCJWk/S3rZg4omedhGNn3zp1sXbGlzun65WwHi/VT8bdoYVQeZorDXBWDk6CGBIioL5rfsz'
    b'8d/IHvWBxFV6suhNPv32Tewc4Hc19zYiViKLJDQ61wOqRXkmTTPQ6iOpKe5MkHpLXNv7hGkpoOOzLwSXYLStT99MwpJkKPMqA5uL'
    b'CMUZKhe69kYkdr9SUOur+JvGZadrI/ZrWmcizEvTPGOj1hpEjHdG+Bw7qlmZ/UUU7Oe1v3XsWTs7AsEBNQ6D7OW7QwcMJzB29BXH'
    b'ahMnh44xXU8ka4USWtWRNBk6COtQ2c9agDxIR1xQKFG4qYXeazT8bk5DAfCgDisFNjoFW7/2mS4KYRtRgR6o80RPqV+kgrrJF8pG'
    b'la883ljiUoIwylxIQYHTl9w4HbsBnOG2oBCRa11apRmY6nJR77N2CWLSZnOBtGcXBHVnIBlxdcOjtQqCaKXNvbNStjzwM6S5HeVz'
    b'cyWMm0BnocNHVb5r8WhSQXvPvG0ixu86mPh6SiZXWMYDKCtE6gD6ySBZVlJ4Xz5RNI4R1UbPdCxUA2aqMmIGDa2gxlhLhXRHcUwg'
    b'C1746zjvcTpUjGNnQWViIaC6UKJ0Aq3qeLYztMLVPytksAVTLqRhfSqZXb+P0Z8wD2hyVuBf5QXeXOv8pqQmKm7+/+RQTIGAswkA'
    b'uRNWCcxAldnIT/z6oOLXbv9rpEo6ghAHLMU/kxTKOVhQ4YHYZyzCggRt7xpOPbCiSY/nd1TZYYYv0IfvSpgDhlS/DDai0CFE4ejT'
    b'sxH6AqtyEgZmvZztgFI1zhZwdmZ1NQaR7qnHf0i50ZAXM9tnCpuyOdYqNQY5uc9wuzbw8snzAxxrCMl6jA9ExI5ib5ckOnPq6HIx'
    b'R0MooPnA367Iy92IDpumqFLEh1kOb4Qn7l9xFb1fCLlR+gTyplGQJt/dKhMbDdWFWHSzARM5a521Lcf3sQm5L9GRym+6TeqWqAxS'
    b'HQvddaPAxtdX9Ma++s6n6Ws6B0Ws2HwERgAQJR5jrM0POnQOWfcdEHcMw6UXx/jgN2OEdTcHgq7K3pWaTWhG2/him2MdDE9TAmf5'
    b'alxSO752jRd5Up+f9ZP7SyzHVGmmw6fV57tVPiluwlSTFXQJZaxHaFwqyWYdElHj07eeExUImI8bmuvosPGdWoUruMk6Dtau4qDz'
    b'lSwgooJb/GoZq0aHiCeT4LfWjiRZgsjKK/Z3jPvZL+vLvnBLSQcS6y8g91bPANchKuA1WKIzvFIJlQ/MuvB6GxSAbcU/XWNcH1PN'
    b'MVuHHfY7/N1fv+MMdriDujVcmu56PMRHwgXoIDAfsbfoShvrbTiAxeNqfjBvqFogQEZg71hyFDVOLNQKgLTHDkpSNVu/LEXLuHQb'
    b'uQqA2XtfxH9/A56dXM1S941YjkFv8ICtMfB9UdctSwZ+zloHWwCfwniN+q72+VOyzbnigXOPNSqu15EKl1NyLqrwL5YYYjKvEbbO'
    b'TucBMMR25N3DngBurBSwKLXWHiX7ikys8cWASsdVNIEKxtYZvGxgbQ6twhwgbjqPz5mMtu4f5WipqsBtvrtMGy+prTvrs3DPXVVh'
    b'0uUEi/DgPSUNAh9/+BU4JUEtg18soZ5oHWYoGIPesTKe0mlu9D0IkyvHiQEaufng4t+hl2J/RxXdZNxkrIJUjVosjOFQJTN7whT4'
    b'4LEhO6HmI5+gMEnrGfU/SBVQUUm2CquMd4LsIBHc1tmb6e8QcW9MToOSQ8LawUxjOM/81+9HlgxyEh2qSpt0RqJcKJ1thLC8fwYy'
    b'rtSXfr7sshwXVErpbNCLdViTq15R3HRHzjyUAMZn0RsJiKbPeRwkGvPB2ajAc27iS9+szdTFQeys2/Ac9WyeBaStbKNZS7SZWClK'
    b'5RZmaqBuGOARfE+/SIP5V2EiW5+Hrox2UDRd0tHen4PpWOrLyElQ7S4bLd7TJeRGM198c14CrenPglKr3C4rJOmvHcV67lYXkcZ4'
    b'cnlu/kDV2NnHX298vNKv2nh1LbLIJhxeRYw9AVeJPY+0whnY46X93ZhBOwMDQQbdsl7IxlGoMsJiL98So+u2jVbKS4JsSHFWSABY'
    b'wS8wL/beEcCnhw/S3t5ReCkJtw+k5xVFqyaM0hyg9u230Ijx93elZjYvI6sNMxr265dSWjlFp25LfUTxsu40C1Ntql+Y6k1TXLUW'
    b'w1HT+SgOyLo2gTvDgvMjuwrxIyx3sE2vGbjsoRPTdquzEJSvWHMWC4/SZamhLV1I+bciBS7BTxOFlj1q2FC1NE/Z6y0Nx0CqvBMC'
    b'fUOydyVZlDTMWg1T9Tp/q24KKX+cujXKWJxuxQ1IMYN7B0s2AQwCGatMHtjKhna95X2E2FTkKUUEzVGL1/1nzcCSik3NbtXHeXb6'
    b'OrNSskB6B/mMR9pxQhwBohsjuEiFM4BAjtQCxcqqMVP5AST2nri8jNYiC+s/r6OC71+TXNPrRoxOBT7VvHx27LYQp7nZW7zLVffR'
    b'ye+llr9frwIkNDno0SEpxwPXS8oELT1ezAfimflYjPpyKURThRad0k+kjJrVkyOj0X+NMvO8yHgac3WVeH0xm514/OIN0qBvvyBs'
    b'NtsqJObPsvM7vjvmbdKIV44UD8VkZvvbDEskqQ3IUOVCSVH8yHwNAtFjffeluARMSHOJVN0CrXBOd0mG28y7n/pTuSISgpO9hz8R'
    b'kWC37bM+pXrL6gViVfKRI+w+Fv/MhZ7k/aK527CUjfC8ETKDj20/50D0ouSx9BM92Y4iK3h85KgRiKtQptBIF+4I0G1RL7G7hFdJ'
    b'Dy2mmPLvgNs4rRPxcPjhzmb6roKdecJ/E1KVQiLRhwEfyZ2n4rny2bpCEDIge0kOBdDoiQEyTW/KfAEMW+0BPh1eSqajujhqiIF8'
    b'lIF40UvASWnHo7Vctn1r3HER2+MSWtFjLBVNvY7Bulh7ox5/KF/SjF3mF9jXCCrC6vfdm2/GucmD6OtAfWfJ1TXspcuhO0K+BSQR'
    b'OLn6AkPQl2hUXMNtRz7Y5uq7Aq7PhvDDITQLF8hKaDGorG6Y+PiYyST9vPdPOuLnA4AI/ZDqCU2JeSiVnnmVqXiYJMMk4lTh1Djg'
    b'patwGX9alo+gyFG9u+J+zGBrphNjNXxO3GfaonuYoJTwrvbRQ3f4uVdb8W+Yshs3YlaN8dMW4DTFrl/4mTEdppAafZGhAJ9tAi3y'
    b'jaQ8YG/27Gw+SgP9OeCYnsCmuErPIb51+OJwZ4iwmvcB7aJmDfQnLNTig7xHzQxwxVlkrhdcMrm+9TSZh9ZXMZ1ug9GsGMKK8n3b'
    b'Cr2fXS92e9woaTWnlXFdkIvXULqarCPlilRkNCUytiZcFN/cjgKnVemibEpoLrvHNThzoP0R5fJg1k9Sz5l9ANb02CTwQcl+jewP'
    b'Z7ZcFLgwFe1qh849UsJmYvoqgj0usbMskzpqj6AO6hEm8HGgtc5EUQwZE6Fz+XJu3EBGHofhXSR0eUbFZ4wfT0upHIHBsxYu/Z1C'
    b'AFJI7f5iz7s4xhkQP6mgdBU8I1w5KgxUCQLiqa82FIsaf6eAHr0CqrtFH2XZ07Oav1sM8K1VMJKX1E6QMkQkECXAjJ8Fx3Ya5t58'
    b'g/xPkC1G1BsmLHYRFyWvDwrWKIwVuK3ILW4NY0GnPycNkK1A6VEjhWfwAiKgGKCiroFOScWAOGP/CM51tGvg5G3kw1C2amddqJ0t'
    b'rdwumVc2Qj38dPpLrBi3F28Zgv5dDknQwGEWjGNKO61zQEK7k/2E7QQd6rwKmOZ5ljw/x6hz5u+UbL6jinpGkRXGucPYFC49UPLP'
    b'WtAgLsdz/yuzmQsWPv/00hDF1tcc2dtoe85jsjY/XVLJcHXnPk/rgyJy7sKWbDoudYumIZJVb5kpg02expM5oPqobBXhNJMAom+f'
    b'Jpzx5oygVZlp1PdyjrZQqzElya9w3yOWdlkDZHnGfkir1WevG+V4u4FXlC6AqsHqpJOQJ2fT/asVG1n87RwYoLY4jyqq3fdWVeeN'
    b'dVxqVjzyyINBd1H2eA6hPGgoPkHGlt/mcC7t3v+mJXnmcpJJYSHbJxW+VZIvo7buWBfRqGz9eJJRd3MdDp6hyHV4+cW4meVgYJZG'
    b'ESbUXQiLG5ruc36zn39tDMbzXdQ+GaFr7FGnL4y8AQY7Sst4Av3zvVqlkgUy6DxLAyWxW3T4h3KSFUNuK0Af56rsNhOjsMGvW1Zj'
    b'YvC2OPZynAVc0BtR9c+F2flirv52oyYWSv2iGucuLE0s6qYt++dPq0GEtYzUSvLVVjCs91h+VjlqgrbzPoXdxjrAJfuJJvi0atsa'
    b'nZLeu0GGfP6zjNJpYv151q4eu5Bs7Ng7Vy41oEmKZLmJMBigAF1GJb7Qq7TIPxyRWJypapEluBgdb1AAgh2p1yQbYn0UgbJmJV6/'
    b'DVmDUYHX7tsjBRPhkOsvmWuw/HmFVHgrlm2+rA6DJ2oYoDXO77sDhxVrL5rbDLtw78En/z0gru4YgVC2asUeyRxxcrS2YKUVAJYm'
    b'8G3bu3Lrgx21b/V5//Pyp8Gzh6clRpyDh82p8KAihWlxGY2MdKun++X1Gk9+A8Fe/rENG87WHN88gyL5LVerVoEC67ARjPPdkCo2'
    b'B1oQvaCqTksz4u2HlpVXLWMMVG5vZnaxgRuuGBYdgbjHvp4Z9pltOt7He8WkBR94o9enaf+qH4VPofdZq5TiVRJgWKZHa4yYn9s0'
    b'9IBcA52O0/fcJLvs70Qr133nN9787vAL6kkdpBKjxl5v7tbRUMl+jgqEUxDtyjboS9hg7mM4tVSRq+O9XpxcukOJJ6+2YcTQ1ixu'
    b'FtjnJR/R9m7+61uhhWab4A8THDNxDWFyoy8eabZ9HwAMKof0C1K2uqTzIeQGQt/EzWYm5mnzyMmi2dA80xgZTkfdqPWrKy37v+/x'
    b'KZ1c52kQO1xLk2mCPZEn8lCfmCbqOAPa31Ug9Nd2kNOdqE54GoyXU4g9uRZdk1ELtEOHSO6Go33BU0aO9WTJIuOw2+MrtsgUaMjT'
    b'H0O9tmiyXJIy3L3japJdHtvNXw7fVaJPPc7L8VNDtPJc8Q9soJ9G4kbti6mrQ/sf6x3s/vm8PtKSutOtby64X5L2RYj1N4wvCVHY'
    b'rDMwD0cqMMOCXrZ97cIBL8TovJEDfxVeR0qV//pON6LFR5H01t/tIpRojCqhP98dhscb6zrxjDe/SMCudcMt05sCotGCpSARxL2I'
    b'dKzmIoaZEWBax3nMr9e5YK5HejN12VbOdOMw4onRUGWtJ1fG1+NpPSo+1duOnx4WfvvMM8TVy9T3F8Rs73FjNRA4iEnHGNhKpTw3'
    b'zQSqLWmz0btqt+NRGLiwFoLoF9yPVMWDldfOSg87Zr+2LheE0jkTcSG//JSJtCcXyt1bcTH2JbUV+cL6a7R6DJI4jJnUYQz4hvOD'
    b'+EE7FxBcCtZQmblO+akv+/cRuaCW2GFKr6K8XYIEgziLYayXXco8R55ofIm1wAYYlaLsRVM870edDIPNpG60ml1YSNY2LpB4RTtp'
    b'4zL95tq6vD8zp8/3tYorXAplOb2kpLhsjEgMHvYziEyKE4DR5QSNm3dtD6VWfpc/W6h5VLu2rAxOhRJdIK0EfXuag6qr72WJWSBX'
    b'J8IUooHMVSnqYCJLjCqakXOQGlHbFTP4CBNPQWkiPIHJDRXmyj9VW/6FeJJA92ZNAs9clKzbr2X3J1VqUnNR65EWXdOEGvjEFzpJ'
    b'R9TQYM7dVM/My+tJZj4ZCF7CPTuBaxoyjEk69qbWrccN0o5/RAQN4jbjvhLSlxW5ZluacuBujH+bvP8WHSCoQrgWhURDc25posOX'
    b'ZPG0nyujSWxx+Ko7WV0WZZbj7CZ2HqQigeRMaJddoa7BgDcODX8YccHhDnsj2cuiJtu/QdfTfpQ1mPk/K+fNCurJdM4KvujCbRfJ'
    b'BrVOWKrypMktZztPXHHdNypas9Ke1YvvXuyS0EH3FMQWKscE5hrGih3LctUg3FBdMB2Y7kfBD+a2snev9UnA827YPumCNupSwUk4'
    b'Fy+MA7wkLq6VQUcAfsIBC95Fm/sYeCNBtGRQBt7sTzMV/jmljIjhWGNYxhLg81V+yY7ELZe04ZX4b/6aGY8Y78wMg70Hs3j9tmQJ'
    b'5KMjonM4kk84YpZWj0dkrjDNC8Q9ImT35uVzWESgkBSz1pOCdHgEifUywzLmCNiAOUVh+8XobTYh7xChuvL1Y2LMD2OSCIDt5EJW'
    b'35BZ/mzdI/LvTwJYHECj+pkGFVB+m13kxVvj1Dy19ZTmYuFKGZT5Z57iVI1SC9//szOyD+9XlIiO3HIJinWS7BGf02eWyNccwmvt'
    b'uM63R4NLXJ+aMd0jElLPWYREZFU0mppI8DfVchNGJQ5nJ/9VHBlnAZ0fKDyWl6ckThFizaCwpubK9g5nUagL5yzkjbrfJTnYA8t8'
    b'vISyzcX9EG4cmH4CNqDj1rgqoR/ZGQpEV9eQnALFOR4vArA+e0WK53wtKQH7HCXHbc8VGwfgN7eNFUSKlKU5TYeVrxLqTh833mjG'
    b'2JAazG2UnHXNnPBNUYHknaI8NQHDkzry8yf/atsvpxNLtDrrAC7jiRBQmuNbkTbdLXK97iqg3y48o/Bg95nXpMWVXANsh95vIZ0g'
    b'KVj7Rys+rqXRl7t3wzGJ3a5Jh9Pv98qPsBfoc15yOXiYWMb6RHCZq487cf32GlKrRu0lByW9yvPfsArNdlR+VN0KKHBlfFD9VnjA'
    b'Bx8/r17Q1NN0+XkqYTZzOzWc30glUuNZB07AWtk39+2eB5cwfvKN+DPsjU0ET/XpBQALZqQ/BRABceHX0tIS1DgXdMJWVSD1HDBe'
    b'RBl0/1Fj+mra7ZMIMl+I+JM1tsmY6371FXj+p2C51xr/YAyYGkcYFYp02z7MjtfoIgYnWLVGOZqT40cGcKF15xD+tfGpi/QHkVG4'
    b'YLd51NMWSLh5ym+NOKRd1XO//Q6bsF6hC9d4wshmkuk5IV/nDXFmuVrNA3hefOvrMoWMjvC6IPZbuljIcpRtAKYtGd/iZ+1MqhKN'
    b'kAYdGz6z0z6gzvP1aGeTwJqYWBHqMQJuk6SQfPwA0nL/8Cmn5dAOSo6mPy7dtKw9E8LxRZ+jwGyH9yKeu9N+Ob/kajEKCuCD0DMI'
    b'uRta7QczUYFpa6Azo1lzQ5ETdWo4TXi849Oa5qXePy854sskVqVqcnLLSg9zH2rSX/0+FPShR8+2cz4zY4lfzpWWHWrpYrPZQKto'
    b'zG+iOQbyc1hD+7dvCqXKq4S9+wQCyG9kx//h5IgxtntRSf3Pmq6D3eR2Wgn6pADIaGYUy4KgdDiX1vRwxB5Pfg1DlQqGuy96LfbF'
    b'E1jufj/DlIUgYuKSqcZvHHeAY7kMqkiPFko+OBJJdPcTMLNaVhmOVvkBFhRphipMSg+Kc72/BQTLvxbZTwp6oKSa7fVc4bEKJ0J7'
    b'//78vzKdDvSqN1A1oFILR5WsrBxNHmVXO90lMFFSzbR9NDaoue8q0XpD/SCtpX3iD0YnH3vzyZg0GdiaBdQVRQg69xCHTemLaHVY'
    b'ZD+gEws8qOF2Xkv4JhW0kXmrXUj6JuvK05l63vEJq2ylcSl7PgSiHALFCC9j58T2gQxmxH9/U29voVcJEHbNBB+9PRDVB+Fqdo+e'
    b'BWLcMtKY64HebHGU+TVcaJeYWtBwslXORV+7g3XA5W23QjDCZx28cKsqe/VW1H52g7PQz72rgay004z7ZwReWcjMdPAvELFJhQe2'
    b'SGsTutW76xuFIejWTldNOfI+OmGzXLJXCmB03kro1qPTVL+kXmJy/ulmLIUy8GucQsCXz3NOpWna5t9/oiZiZU4p937q0UhSukH4'
    b'szsH+6U5mCtFlNsyfn9Llbvcccey13YwDMYe0UkV1S0LAQrZ5D0fhR+xB/a3ts4Epj9xIoDhITiiA6jqrBeC9xaiDRQ1tFnCC79e'
    b'fNgJBypcF7mbhxyLhrSRR0PJw+7P+5R114n7ggFz75w404Uj9f4bRi2xlzOgsjFQAHKaj1TFIorOThcTrot10sQ7EKDUCVnYZ/Te'
    b'sFLJE9dcZduP89W2q8TLp0dQDSx3RNHuYHlMYxAUvfTghYoqNoA/0S8JEp9YQEGlxpu0ZuGb6Sw/6oflCSVqyZ89/fSLDXK3NOjY'
    b'GR2tUsbXRGHFbB9A8kz9s+r0YCK6m3DLhwSXHxwE21GeXpmIXs2+9t509Hw6vThZGYMb9vsAcnjxfjMTMv/gyGBpAgN3K/RFP8WJ'
    b'HebxV1lFPQfv7Cgllx3027oIKQePXZyHPIjagMampURxRx2FriijIF0NXKfxZZVsxOoqolzBIo/xMH4dzwZ2e9ab5Hg/yWVf6NX1'
    b'4+zG43xuXvJxVwVRZBoQSIyiLY4vamwn1cZPHKijn+8lHDl+Y85O7Yqb0V44XoyfyFt5Pg78u6BddjCxUsRKexXG8FzKJr1IPd/1'
    b'JnhbKKnzFMR/aegpnu6eYJejLrNKFV4x6H6FKQcw8GvVBWCkweXal5OVUjEsqowFUTj01afEo7fBhn84zmjrD0ncfocWPXwF/LfX'
    b'Vcv1FQ+W1akrMl2QnhN9i0peyfPCgQ7v/UvLPddk2/c4+hTmdBBusX0uYBshvQXlmHF60g6gtdyDy34/w/OSmVmOtlqFCkTIdcVs'
    b'uDWcMBExCBdRqgKH0ZlgM6FDYjs0U7ovJ0Tg3GxhZu4YUnJBiqJsW+bEWH1l6aKk92qbBLIe9CZ8Fr0H0T4YY9dkS25d+DQ+c1AY'
    b'SOJiWhDC/QBfXcR9Tmk0VH9UelLpzhFEg/gek8n6xe4G8EFXNeKtACDYUjDFve/dQs9epGGIs+oJZ0017gOayEJQbQXSZMXZJSkA'
    b'oHQGxLdepylV32/kzAAyd0WEH5GixCSiVebhKtnLTo24+srDl8z5rrwWVsaeGo+nOGrL2R6SP0GZk5I/6a7a0hy54zMN3k/3ZvKk'
    b'KaVQiaY+bmPfaCbK9wdFS7BjsO91kManDJ2jRuAhCVBSZQGFGtzRbEDCA9kGri1QRI6PUn442+P+ur5dOPppR8YnZPFNPo1n4IZv'
    b'Wgl/QvkSioAg3rVRY6Bh5PyhDM2wj2XlTKrjCcwdBYKz3763qYfz7ZqKOlMAYSZWskzkiC4w81LFHcd7XCQUgX7+fg5nHEaI5gfa'
    b'Mh5Ewq7z8kLn5f72OZELnnE3z3NHuD/clrUwlB94VxXK11ps5llaNjyqLsB4p10IkXy/iEJHNanXkj/UHxcWkdUNNKyiJtuU8Isu'
    b'h/TWOVgAUdU9oUs0JD6x4fNlKtZS5Qy8lAGGQxYFyeEgBKayhrNdamR2ULv/py+o3an+uvDLbnJf9ofbGAibVz7HtXYCgStKh/x7'
    b'fLyuyy1WoSxK4UJMYCF8a7IbGBIue+XA1w570Xrnc055r0l6041Q/gwscGRPPchdKkCf9rPjxcNqhJ7h4nvcgCOmXICWGOVVfta9'
    b'6lVgHfiPquorebE9NmjlZ749MXTsACvujDjur0adwEEzHfLUBOjWJBOWA7ys3v/BMV0I4mEB0wy7l5ShL3XChNsePEgW1rnhvskz'
    b'ucRTDboJPYoXAlptdT8NJDdLwGdc9fSdhdw5QpvBTlS9ajzlM9Tlp6DOo4FfpyF/6oPPSs/b05ifHXAG3XnF5UfXYKengBXNDUmn'
    b'eqhJ73kEP4DDiZ9wsQqBhIvc0Z1xIN5W3EuSjbljQWlu82aJVRPmUlp/onNgZz6PrWOw7tX1cDfCPFmrk1IO5DGaabOsI0zpZWV+'
    b'Vk7LM/zdQbjkfB2/1LswQWX9rbyiMoS980bLn5UtRxRth3u164pA7FZMolxezYzFfN/gRP8nmbiSA/qlpEES/3aYeWxWkLYM+J38'
    b'bB7l4sDF2z4vQClL43WFxNLkMdLnErvxWZ1+XHIHXtdJf4TgDIL4LlKTVn4JOEiHtQpssemnGXxxIdsWLqhc7F33am96mFZ51+I/'
    b'lYxsmcMamXFaViZQHK7V/Je71Wa3WpYDFTtrYs60RweUiD4GyWLKCRBLf9eTFNW+G2JC8HoyXP6Z5TTw9HWL5udwxErAtmRKeMc8'
    b'rnbqfuKPaCI9cokONu5MCvzIhBb26g1CLVfzYwRYqnSt9q0W+xqwehkLQ4IxO8HOsx8PZ2d4ak68Jpw9TOGNMQFi3GHIuI0Uv7l0'
    b'n/+0qgoAyniCgZpZM8bap0qyBXm8BdRyH58cqmqupKKihs7KpTZWueoZnFUS1iP88UNNHAgAQofTDWuyPWHNUPPbDcek35PHcGpf'
    b'Mi+14kPmaF5DJ2yDix3yOuOrQeZN+GxAx2O1SFvPmYLcbAFeq7B4oiGDtM+q6eXhHSOe4NRe2nPOoZzSH5fnXFNGWk6ZMNoaEoi4'
    b'Ye1kUhnn9RQDNz49kU/H3856nc/Rt2AjvutuwYaqRdVLqFNWyJ+Zz9M+p6WW+e0mr5sbiGkakdB2QUR67v0m6yBXttv8VUV58N5j'
    b'j/4CJSEW2U4pP8VK1lP8u1k4q0BI+l9uU6LAr3c9+72rywyO7z8EWXj4m1L4iflAAalvPlA8CUwgozEszsEyUciEd3KtU7O+P8Rk'
    b'OEZXcMnuSXirAwfvCUBHQOCBrrzuqI41qB7ULZUmeLPicjtusWUt1NzzDP1+vrjm+/z/ha+n8Cy1NAS6pshI1sutqMaox5Qyg0BO'
    b'0bKt9U0BblryzxVrEvxt4yLCFhvImAUGvHPKGIiTHLTzJY+QysaLfPyKmml7GVUkzN2eudaYzpGymd2Cl5EHa+itDa6xX8xtvviY'
    b'sxRNNxAtsW/c2vgEIPrVl1KgzgYR+kDkxM/wstPizEIdrX59sfuy57r+5gpcGRaw5nWU1Zgyr+PYep8JDFWuCjXT8Zy/QYJ1pG+w'
    b'07D9afuxwxKLCeQxqtSRfuZhf7d8aDJGf1E0cwrmF8ATjrfbNtvX0JNfRKYsr9rklNtE502KBiM+xRUSIXahX58vOG0PmK2Bt4Sf'
    b'8PXSdWQ9ufJaapl3x5G45cvj/tkDc0ZUN9wH94+ygvVJZfErIn65i56yraMg5QYCqFr64VmvI0eN6AUbDdyaCwVWPFQx3SJTSpmS'
    b'Gi3qNv6ohpKRHiDNA3SZgOHPuw5x2iKY5B8fWlieJC43v4+KEk3OvOirKEnWDB6rUUIHe0DympGAVD/mvpL64aOHbp82e5sZ9nj6'
    b'FcFLajIdk0s1EnOVdZ3hrtMX+0El9nAMwLNDmlbxxrfWZTuEaAiQ3fvCly+y00GFcXCBjHGEDy0RRxO12hCVWIxdJQf4rXU+c424'
    b'dWNGsACmcZfo7ENbSMokrJvbFU8RJTxXinpFr5xE7Zs6t5l7tEZbCx1ZT1zp5RTEH1MZiyb36GevrHQdo97dtowJTB76jt3CWpbB'
    b'Ug5Kt5K8eZGn45XU/genBLwajwApaOC/Fl8PfzDYBBXh8vLtYgH2NX5DKwu0Rg6w01j5B0Erhs5SLpg35Atbu75P4AtjNUtd8l0X'
    b'EwTb/yjYPsj3vLQLo/3OTDVgZgfkCKeKLThmS0Vw3VRA/GLM3JQixFnhP/uGOFs16NR82nFEc1sHCCxXP9w53mmr9aleswE7VsyK'
    b'XxedMWeF+2DITXauunRBl+a6KTaGLz9/ZbsFKAJgo4gYFmn3vf//3+uZsMJHGzCOyj2BYQaStArjb3vfEOy51KEI/MV1qVnO3Cvt'
    b'TnS6AeC6ZiNPZsub9j4YvSrO7m+qRl8cuRitg7KgihVb2KDMPPV52oXgXOvAWlSFTzf1AsQGMm2662rsCVifK4wOT0IWmxx0BDuJ'
    b'J5l/2t47mgsvSRUuyGcIQ22aOujdbLBl1H+VKp2bkYvSgTsXta1DfbOry0aScgkJ0LdrFlE/Nn7LL5RygoDoqPNUjqm7285C/9Qp'
    b'Q6HauTspzGlMQk4bkTDm/2OmNYqT/3aBzBko+Hc+ByBSXrC7uzcfC5GOKCZ19u/riRFQx6Hv3Fc3Zyhle5rYy4M9dVnuguVnwHGs'
    b'oE9dqctn8X8kYYQgCdyTQzxOR/R3GZp46MbI+BePSQL7vrwikJotx73MKDA7QuKxcaRdFLxnIdMHhMxrKRhkIs7mCYe2QLLSJOot'
    b'Y4in4AcX0OOYaS7NB72luvF68u/p05vuwWkLkuuv3+d++D6havMWeX7E5nWrxzCSAHRafjOeyIe13WaKXFH6kOI8tQ8x8SNB/Kys'
    b'HUXy6ysXIEw7teo7TGU2TEleAaWfLWz/E25rs3/EEXwIgcxUDjpWPOEcfEqlJNcWP+/cHFmh19j1GXJsZCAguj1Moa2Z1ZtuA62y'
    b'4AQz0+OOALaVHIbhpN5x6/uFknZ6kOzHQclGEuP9wMHszwY3EcYrGl3Gvg5M04zcgc0Vl9HSzCMbUd2oMfBRyGFBa/8u07pp9kNC'
    b'jDtdSFxjdZhY6FIvH3VHl+Br1UuD2m6YDSdhBpZnHvpztH5HCvdEPMYdg52yVdlpEJ9bsZ2Z8fOdSrMYXKw6fdO97jigLf+EfP9k'
    b'96DXGq4esHtzzUUsLdfSG4m1CPHTk+5uJ9QwygVqsVBCmpUdT32xYlnqNBa9O/UJ8mseRd2A3CZ8p7A9TX3vYARDjUxbNMkPevxP'
    b'w26wxP7WUPB2gVRM9qOEaun+u31bHvkiiTICOlN6Ywe/2DCaBoiR9rjQF90y/8Fg/aMLd3JhSNOiLP6Y+5/dOwQqQNaJbA7rzzAz'
    b'+dxbZvUHCeiQfBnT7+2o9PMVoMA/udrGAXgRLtrpMWJorg2IlsC42Oks9/B0t4M57EVwbGy/TU5vJBR4jPbOppUV9ts4y2XmJfzy'
    b'Qb7XjxlyZyZLfXr/Vvfh6IsDoMrNXxUPaWlEeG+4fusePUqipNcuXLkIDqxNdlvWKRTCwfYP64B/Xix8wzCLDzS7sD+z7mq071Mq'
    b'wXxVO7irzvysCPPNcMOkVAnXxFA0wrAbULp5+673tfuEGZef/I3UMIKdhFBi2OWHn4dgOU9viT0q7ZqIMAnmWQvxRKXZ+16suwZV'
    b'xQrR+bINmrySLdD2+ebqG5G/l89MjkZo8HiOYwYNdQoxm9OQw7cZIJ2OJxLNSaCkQCMBvvQIU5TrDr+/CPcROKBHrO4en+5AGqKV'
    b'HtSrFsx7pdgKQXUeXxaUYKIBIZFnWYOSldf7oq/drbYAvUcc7sLaHHDL8ujF0ZmnPJ+r8GiyUdif/9nXPwKt/AL1HwdCRZUWBXYl'
    b'oPIqUrrBQTH6dRLcwmw+WaNeWm9JJ1B0IiSAYmz080tmj+urSl0RV63az/unt4gXyTm86VBc3eoalU4wYGBqsvy/ZvMhpPfVaVez'
    b'RRHHvjgoRCUDv/xinKa8C9rhG7KpE/sMSM+B/CSF6XEI6eZBlMydhpN+CulCwauENpIr36Jy0c+mcfhQmn7impTjrGQezcBVKxiy'
    b'Q5xxxMt0WTf2YB2iI9/Rc35EuMOEoFVpnT/44S/aiqw3GUP/I+E9VlV+T/B8Jcls412faYIGYAnYDJoyRDlkdUDsYqeWLz8L4zdm'
    b'ZGFWvE2PWmx6Z7QAk+cc1vx2V/VKV4mEVMRdGp9aEhdmCeFonaEDfaPy5yENcBHUAfu91k5p5ExJgjJPgS2iRkDPDfrsiuFw+2N+'
    b'2l4nmm2P8b2nmnOHI7Xdw2SjJkp5bMnnOiIO0IyDvmrAd73vN4YiWQh36yy+tj/TVSJN4Soimy/QkE8Krgs/oo4V+jDakpr32Ln4'
    b'sLTg9j7VDsk3J3tFFTYmFWSF++PIkqdXjNHMt66vSBLDPksXC6GReHpyhfwnPkw8IX/Jtp7T8l/WocIu6XLzU1ZSCxENQqmz7R2b'
    b'9MFvyJ+XUO+cCq7k/i1HuLuiOELyens6VoksyS+8wDH7QlD8ail72HlLeyvEoCo2WWRp5ZnjlL2z5DYdP8q6290NZ8DL4wi//Xu4'
    b'9fLgbrgkuHZWvzCp7173d43ndaEM3sQwPn0I2AKokFJ709TG/aloLoGNmGpwBIXrlPWsqTDu1PNDAAwUXa4VUBLk+fdo7evgtQMq'
    b'BkVfvxsHxqrnf52POAUKDO9xLcNcKcTntR/CZQR4gVDQLCo0inAtmH20Q95zpUS9id3YrNffmR4vKKiqLn3mTpof2ibK9vZpDhin'
    b'lqfo8v21X3NCZaChNONWePQylMjqi7i/QotkMC5qWHir4feyWZ0vHIM93xq0a0n/WfdF/lVvUURqksgoWXVO9DnCoHSbPg/QINhb'
    b'o9R1w2CawIsy36u+Bz9hqJ4MbGA73XcDJ1UvUrAC0C3dNWcIyhyjxnYExh/53GJsc4IAQfOjmPaiCb6xY5XhR/325Edwz7vOUy/0'
    b'LQckIfQ6UxgK96h2o0KGiLD+PHZSdnHpn6azzAeFkHJxl+yx/7iWiu8L4r7eteTA3H2pyo+Qw5lDOKOJSQTrD6NBcWFK17hxI9n3'
    b'OMuqQ3vo4OcYdWo191COgJSjghZ97uB1HQSqMJWZPgCMHcbCuTkpOFyU7h1e+NBlXrJzss5XSUH+GefvdXo+8gZD2VBX5lzwaivR'
    b'snDEhwWIlDK6BZqGYDI+GtYeBxeGSi5QS/GrDriIB7GCufH1TG2L98KUA++7jSjqOsl+rN+Ws/rgThOzmmdAp3xSdO3vPKIG3Z5J'
    b'3mMuEonYWoZFNc/CqBMpzNJyipBYEuWWjaPWkMWv0fGft5yEvsHt370r/RZPnsT23XIKNrGAwun1JBpbwQLxBkKzaeKDuWXqQrv4'
    b'69jAcReWpl6pGMw3LmNSlaOmXya1pI/cE7UMvP2A7Pv8YyF5inQZO5YAE5RzuOwij0mYCZD2opuvsuVsFO4TNHGHj+v/soy0x1jc'
    b'kyBXRJ6RMyuyi8BNgQ4GGtvQlVY79Dn5dgEMxfD8+Je9brYXXJh4hCErrayuozLfdhuUWM2VylNKjdr1/PT2fm2bksSL7LsCPx3L'
    b'frVCxQFwjWD4fsPu9LlWQETtHSNhhhWlTFlvitLeykEqcg0inPMtGu9e0euOZVD8fNc9lL8Rjh5+fV/wlUbdcEIr351SxmJ26cfA'
    b'+/id7zBk+cfTN0q2QH9aXXNAcbNNm7bmKZp+DYgAaz3e3M8KU1aZqatY52jituT1VYkNOkP3EX4WeKCkIc/WVvMGWQaIyLOQ5xoN'
    b'UPiK9yn37Tk9zhePTyTYzwdAtXR566oRasNuZY3uEj9ieXvPyDCDBMoW0ycEul1IKxK8FDJ1hzWE0DoCxSya6YDdFnTlKeOBzFct'
    b'grO+MXK5/sBM719fDIZIBtIXIYMTRrBcz0Ks7q3zZWGkZzt/y+jh4MIM1XS2zUGz9+cK1I9W7492Bp3QrVqzcW9gWPUwOJ9qEjjM'
    b'BzzAOY7jfVSShSvNcXVO2bEJCqLC/XgRkTGOnYrCh7aqkrP11lAlRcAkfVagBidvXlcyoCKouI0RmBNsGczLG5QVb0szHieup5dP'
    b'/sOZ9B5PddntqIY4ccMPX4Uh61UbSBh3stu2gutU+daxwKX71CrtOZxCzokNa+/lalkdvLAymxFlJkUTxSOGLODq1+6qyX7Lm1uV'
    b'vwh7XnavZIlEBs7uxDhz3ofgqj+5ZUTeq3TBtWFf+DUvnTj0q0+WCekcxWiq1O9V8lHqdfHv7p9xEYEUOY4cIl19VOWOOsngFFP0'
    b'IJYZc2h7Iuw/zsM8zy1mDjEzalLwbdAtkfl8IwzuQC8n+tqcjh3rwZRzpG4VPJMa6GqahzkRyf1Fk4dvHxdZZaWfjo09gv7sraeL'
    b'wVcXwUIxL7Tv1sQLvmKd+lBWmE1xjFOPzbOxd17fpAq3ChetDhhkBs8zyPWykHl2Af6Isheli0xS+beCu2fQHsyjxU3OJfgLGW0R'
    b'5tLe4ZuvgCaKoKxuS76YjUVJMEdPvUVhh08o7zVaDQ5zI5MErnsJ9iQlaZLcC1s0M5uCuT3QjvWKdb9UgJjotd/1iiCdf4ggnV3n'
    b'pAHyl32bu0BM66eRFNMLFVCDTbvJpsr7U51IPwiSXUXcGfIdz1mEXUJSp8Zw1v895C3Q7+OF8b1EiBEMr7koUQHG57RM3sF4Ntad'
    b'jzJ1lxlDzHXzVpNeiR+TPvPFk4AQW7TPTtWkeKs8zoDfv7zthoJnJWb+Am97xwZbqESIptUO0ffOgvY2UsRDbpMb1GzIlOc3Qpur'
    b'Qzb5nJ/eEI4GIu/j2UJrIQ81RL57JBsl/AWo4tVGwGU+FNu//LVg9JD2cq4VFzp7wIqvBJ6/KJgedBJdhoyYV3SGUXvpIUMqQ5Gu'
    b'bbgVgLlYaLiZLUSs8E2jB/Kq6mXJjc4oZAdnhO6OyGmysUI0kvpwFXoqqRDeHVS0HYf3PpjZjD/6J43hZPGCJ4k5HVofSS1g9QT4'
    b'BtigWq9eTlREZn49z23E/FDJJcEn5X3DJq3BZ7ZpYGhGjzSNwKNet2QDMii7CxMFLABk0Bqcg+95iQ67K/TsAXrGC85RZfn5HZ3D'
    b'3f0yGY7u53ouqDXUsuQSkSpxdWbOcZolCREnzqI48ay5XGIcoyGN5/snoT5RlMQc1lDGv/nPbvE5GWNc3S0NAkwEGP+nby4GcNtW'
    b'H6JcYoK/JyYYiw6Ol0nkZlPJ1lEUWOqZ37YDNmgmbeqpcil2UV8ymKttiYrkS11L/IJPlEwcHGwWsopoP+8zLmkZcvzU86gLmoau'
    b'F7k55Bf+2AHcK/ObeMH6X0C2W4QNotpGY6WoF9el9Ow/GkyBpvabLDGLNBv+WJ2gt03V46Qvkyn2aCdQ2aG7LvQkKrwyk0YfPCYN'
    b'llQg1PPQthN1ECJoXDxB7LHDFWipevZBqU8onw1Va2wPRwoe4ZYajhVmNWhJYMBXnWmAE43+s/mFjpnJAiC1IfD5nOwhCK7S/Q3u'
    b'4kROsIrSXev5MyDvKR1mOu01xT2DYtMoHhrHyx0LXNDsi7Qhaon3ZpCefBW07QHaDs9jG2cGFBignS2MiTculF/Wh7WNa4mm3llN'
    b'rgzEX65BtghKJKpAwT8l9NIpKGJvgh0AE1BPWXMXrPGYtPkesb5LwiZl7H7xdz8tuWELAAMDuy0gJvlix1xuIecfztRkumL6Vyn9'
    b'4osCOxOH9YEkQtNHmW4fCEQpLBQ13TT+IBs2yaBcVomjKh5ZEwVYwEEAol62mV2AMdpGoRCZ7OVnFGdZAWfKUx7qB5H5PAlzXQCI'
    b'fI8n81hDRoDM3m3ontZTSAyEjY9Hzmnyo5rjdOF5U3Yp8ZefnkQVMVGatQPbTPZWsorkRPlAjJ1m1srZlGNkj+ZpqAE7BLHloSKE'
    b'gtutc+aoF4EHHdmpKX8Ir4R1+apjrEYwebdtU2kdVlNVbQ0/7TWsRXxBgye2QfEPoduPl2SM+2KfL5BpVA30zfixWVwGYsNngJLO'
    b'NsnUeU8VKgtYO3w9NeaIfNGJikbCdlvBekCsqCgVNgaxw3RrNxB1OkxzALpxVFY6Un9jpd+AnRxkYMUXsIWIc9gFj5fWLtLqv75J'
    b'as4damH259zoPMaOW7Nf5QQemGsxfr5l7c5k+9todufvJuDEqq4qJv1bqIOpP+QZDs1RQ1GeKY7Y/f7iQp4kSjTlWwFWMJThOxpB'
    b'e02u55EATqMsY9cTrTRPunM2oqqfWnhQqcHl7v1pwG7W1/YU/3e+XY4gpN71vGtqVBrPtiBPpv+XBTN/M17Rf03i2K2ozxwU4Kdh'
    b'dGKafpWf/EHc+22//LXtv1tmaCe4y+pVCs8kudlSua5cgQQzolrBTlVHWyxXpl0BYipBdXm6nf2b+xgZfARpDwb2pZTu5NXHHyQF'
    b'2geFChrgVEFYajgt4azIHb6zFU/UartqHxok0zxUnbjzihXwus/Q7mtvIT9SOaR4UtJy30rPQdI447TOwqPjwhJKsspZrStQ8xWU'
    b'BtEiP+9WM/qoz5kYFt+vVDgyVCdmuLhPoTkBYbP8VJdS+RmSaQFk9M3KeTOYJ3u2rE69pmjNjrDiIhG6BALroHq99vKwHkD1fy1U'
    b'Wy4Jh+tveoLi9j73+YLL3Ke9wxeAP4U6g2DebcvmcaF4e/1P8atJtuO+83/U2tDBmHyj2GfQq58F22RHJqp17QchBieARco9oM/J'
    b'/vc2ApA3av2STLZimWhRHtBUa1CjbXE8GPoT5E068hH3FbpYXAJJpu7LjmnuJdxCmlqrjyKMQ/RRvCjKJs7Yqbm4bnMUzFoskDNC'
    b'CDT/BMdCpZfuitaTzg1N/HZwDwFg7NiODUSzGJlQs6NT0OuVxjBdndL/KlZKHAd8OiMIwrYeD7+MOdmr9EkpJF6LWFdDXWFfbpuJ'
    b'wnVycPHWkPcSVW9fCX6S29Dt0R8W58E3k0Qo8sg7pHulFpRr+spH0LqUkUr0phG6ubjJLYxLPWIHPHCFLa6nUT4FUrduBYd7PAYR'
    b'Oxc8VtLz3CwCmDIuLs1nvBdQVUkJXx2G+mgdjmOw7ZO87PoE7ievDNbX0Os36fDYs+Q9Kd+XIEiLSOi3eB+T0omiAisaolj+wYbm'
    b'wvG/lvoMnsl69QGQaW+dr+b0rEQ4Fg0X8N1wVBhJaI9YSkDaiwgQCw1hFx1B4UPqeBWrhssjSB20uI6SoU4tnCBi0U7GiER9Vrk2'
    b'TnREBnSwsMsp9kSwfaiCCcA4HjWfEd5KzJuoZXra+7kUruDz3nk1Q8Q/OSzPhElxMHhYFwFGHutPWqzuo5Cyrtlq1yrUL8eGt9nU'
    b'AVr/4WRXbdQ2AssaGMt6MQ6rr72wIKtDRRgItM1iPrc8yVdL4kUCGhueSCrCtlG6stMZVDYW9XackOVNkQUDiuRhS3U8qYYiUZnD'
    b'WqRFshSfysAKHRRbz3BsH8CjJ935lEehZEs9+ViSnMjT5NWFbRqZEHP9Z+UgNh3OEfHy2MTjWtdwFwi9iyHGmt/Asc437jO54y/D'
    b'x627EE1QzUXL2ECVm5gmlC3CMwvh8W0u90zREH1k9CQjYyLZLq/pFcXKGMns/baYUERRQlz6cs706LsfWOVFvR5gcEZzYj0a4o+O'
    b'J4hf6b9Qmg5NdnfqfxAPTrepZWukUtocR1oqde360Un/htv7i75Ge8O7lFo1RgEFz9ELc95IbQiIbpPkxXZf2ggzp32PqbMshiDQ'
    b'rzyBKET04I3l6VZTLNnJiu4Tx1It5EyXjbFNjKpq5hh1F87sjeTbg/TnnsxXkaEbQZlsp/k0hZiJfDY7sM/feIRC8J30Qibyom52'
    b'TMAvL4mP7hD9UEI1tOe6w4Tcm+1sqI+dfYOaqYFtTu/PFREnHNiHxU0juolYzRma9ufS1AfSsRhhR2rri9Nk+/ql0RoR6thC1/Vs'
    b'3dObhhq+Km/KHTQmbYE67F+DetDAWv05vtHMLd4RRkZkB4FH+MeC8B478aX0Mwp3+56+r+cEdXTUHv/e8sjjyG5MF6g4YAIzYiSt'
    b'zTrFSKIoXubK/baUTtZCALoFBmmFw3+gSLIigLWiO897rZzhYbm7d++c4zalwi/JIGcabsvo6XY2Ed/d2NWyAQePyxVP1HJOrH2V'
    b'xT9EFjHZnG4Bf8LpJtCXQXj0Jyd3onYvZIUup3fbFgUNbdF7V7mz7xpHhkIlearUGmbVyds//gpFcMp5hnZkzitv4Xi6qc857WlK'
    b'Dmz4YEIHSlexUuZfFCQv/F7PFB2dgC/JfpjJ6pi5mM8Yx18PnaRfK86Yem5hiW3JdXFz7l+ILVyVwi6SGPMjEeddLeyW26SunOUz'
    b'MwfscOX/Und+A1E5zkj7uByMzhh2t4O6qVmmOscAay+B7qYOsDA2bDpQDV0aA/4h0YftNRShxw10YEO/9f3s+nhbt5TigDPWU+1k'
    b'3erPpmwYLS3UrcB3Sst3Y7GrOKIJ1XuSsQPHpKw9hVpxsiQG5WdHlGPBjQm6feaw3u9IdZQp1Wiogr+RbBV/IAKVH4XbPcrASe/7'
    b'z+yVgI6JnM9GUedXh8qXcjn+DmuhPDfQ7b/0RTDvLQ7JAJvc3GA9ATIpQlaSHxLYgD5yL4wDt87BnsYauZlVJfwIlS7jodAFLKEp'
    b'zumYASc6+RT+diLaC5UY9zrBFC2T56y04V66YRn51eH3YvqhiA71JiTmMtT8nlXzMySI3+Xl/SI0aqla0HqbPgxBeaVvh9Lk4/7G'
    b'venBUH3ae/5bReFE6bKoH5Rh2d4Z9IpTTQKTiQFrsMeKBsXSvPVHSbNPnpI4HGUG8ygYzcyu909CaAV5X3wLKZ8PFU1bUiMvpUpD'
    b'8tQG8/rOMaalP59Zj+rhyAbPoxCyrldzW07WBLw9tolk6wI6WS9FdSc5zY8Z7gWvtizHWyeiBJz58cvSp9a/Z0s/ywqUNF///Yvg'
    b'Vk2IniGZ4tkcRbkITdJkULoCZ0vDdHJF0ALB9N7PR3qcL4vYpPuJ/YbHY2r1bJIocL+pynazCei+mFTqbxYI+Q3FZqj4q6SJ7aDp'
    b'Uflk3lYlcg+cGPJ6NjSD+twhhmoeNTGWAn9arYu47MN3kmSaLuYbo5LDy3Auv5vMSJmtDZTpIYaVqOGb0UdaH4c/FGQQTZ7667pB'
    b'iI6g/mWKNrfkDnEWs4s+vpOFdBjdf29ATx46dkbd0ypCTd0ArbMP/lio3H7x+WLggoVd3ukdlBdzY0D1T74MAdLQIgkoEeK0IGra'
    b'WvxIwUr9qNPCg7Qx/4CZBCZSPDIVi9DmxCewDDJnGPELgndj+jY1gngzMoYGHGqTgMd0mchoJ/bcQubD/3ESA3QM858+SG1U/uLd'
    b'UvafwcoMtXlGgiX0VejLt1WcIcquSGSCzLOD+T5GohnMqa+RIHppGoeUbFCr2tK6m3wShbBf6IBmlDECY11wrigNNeyre3lU1KP0'
    b'N3Zw6lViwBbqJiDIPsI7f6Mbc6OVkl9LSzQ5K61Cv8nyOW1rW2aqTZC8ziSxJwD4e533DUrl9zgdL8beITtyjdW4nNCOzbgH4K/B'
    b'+NWRhjp9b3Mm/pwV9CyRS1BrDxbRpIOCZlslKv2dpweW7lUEj9hjYcNfTVjy0IsroFTUZi/IzkrlPZMOe2MQbNPg19JlPuvSZ6aA'
    b'UoQq0YQzzadg7VJ0xIm9mOJSo13DiqtsUGqzcsX7OyvpH7ZEjpytUkkFrq9fl/1Q3iO/nuzIyFc2YIKtRkW221Dl49i7AiLELAwB'
    b'Zss2Mvi6ol/yHEr3pw+dVEH1H+PWRIupASMHg5kX3onCoXYOyaZ6579jRsJcYwDSjMNX3hTY2AElCOpnNQhTSSM6MiK6chxlikIY'
    b'Te5nEr9Y7mOlz3uBaFqZZTUW0D9Y9tg5ea97AuSPaPOn0f8H8vuVspZntE8BJaQom610tKIqj9GAVirTAazdmFw1quamSBqxcnpQ'
    b'2biQOFNN4t+0BauzsXdJxrTLDsE3nIcn9ZmRiQkAxqdSGpLAGIYkGuU5jc6UCx1orSPsbOhTR37AkLFSNk+DSJo5/gxVLc1Whzg0'
    b'6Pc8Qfr0aaM2yg3KOhbxuYdKjyw5tzLb7L9oDspM4Qmhth+tSJVTha7JOcwh/EGHc8J1HBlkYNhhX5d83zYPl5VRTl+iDUrnL7a1'
    b'drh9hO9Oer58Zd6Poy4x2AmTz41qkrSY7R4rkENE01HvFSGoFdBJ+nh4rTZVWI85Ed6pyxFtS10L1d2g6G5YqGXjd5AR7bj2f3Yu'
    b'4AQl7KHh16071P64dhgtayW9fBMgu0m3c989aZMW7PWrJmbEAjBDHMKW7scKp86Vtd1ntcz2rVoboXJNKM0rKK+sxCXqM9Rt4mQE'
    b'NACeeskauOSHCR800c6JvfzmAK3lsvAdaDpTbJwdRguGp5qOFFpxJ/ismR1ooUNibsPigtnU48wv9auPUBwUaM+GKVoNR5o0mOHy'
    b'R10GG8Ex6Pp6feUKUARoKYSIw6kas2tYxGkET9m8XSL8icMZeeR8Zn2ZWy8C0wH/y+7cjl3iFEGtorQU5w1KwSXgDlL9SDbK7/Z0'
    b'ffhMwD2j/Tc9ZeByKHgvwqupa9Fxmyfu3W9UNKYXWgWO0EBhAV7lpUMbSFOJ916/q3QlAQlUz25wQu2bK30XNMRB0IRQx7YahL5d'
    b'/FuNd/Q1vf9CASj8XMOM7VzDz+/8i3Io4WyTlf+W2Hhe/XSGLPHo9xdUH9YH3R5k14h5PEqQPmxk0mldtjPXQKrvBMa4jveobG9w'
    b'VKIarr3I/x1cWuqpcxeeBqyHPsfk9/0M3Pp8n+9D1bOYXAUEGulWXDfZcFcPp42lnzSwlE6GUAjYbLYmp0hqknihrTXF2SvV7PyJ'
    b'cDzr6uALXvPGmcwMzvqos/a6jzq55zobI/yLGQeFSyWLDKrxTtEt19J56tde6rPeSkZswhxl5p286ulXYxNAMZtozUL4uB5TZmxe'
    b'giunjOsM2g9K2spys0AGBqnWYImEjEWAC9fXXcoC86so9jsDjm0uYQTg1dhOy+PSdmErn7ESv0CxsUfYmTB7GXZPZtVCqu0pcrRV'
    b'4FYqJd2tMANqLTAYk/X3xtMZplCYnHvseMMSf8SFwJNOUWVvsvvvtvqEVbe8toODS+Nylk3aAL7le1KiN6N+viDkna2poPX7BAH2'
    b'n/kWV/2JOShZtPRVFM/VF/r6AmkpGap9L57ru6XcRoL2obvODXpxg5l2QqzrVpIsHwtdM5n8ig0VgMXju4I/crVNNnjMFQUR0vjr'
    b'CVXf2/qdw9MqMOAX7T/mG5VH0tZw+ymXlLgI9qu0w+EgUwhOCigViHvXSPhyq/QUM1YEK+/ktPxrolosCStsI2xggTmAUGmLn/x3'
    b'Jstw4wwZVaOpUNhblsNqMoL2zyj0ZMxrkDcUS8CQ0mFxzDeXR1auHDGMbtcahRWu37HGsjqGtXMviUhGgkM0Fj4RLDVm6OU8tfJU'
    b'dW3QSKja+bEafl8EfIp/qZM+jIisAT7JmNUe+f6y/I1X6wSqb30Hj7FbY4F80c5vSh5LJRdm3o+zvEU5/DMubiOjqB5ojdpbJzDc'
    b'c9zkAdk1vdy2+//bz387WVs8knRk93gxGIl7wQJXL4081Mh+inJhATILvZNC82oe5W+uJ6oQe+0uZ9bEOr3FL83ah2mSnaSX8g8i'
    b'ut4NC5p3pkBAHGKVQl3zgFf7YWjew3wgML6vophsVKYybpmN03n1J1hhzotm5bc7UvWPrQ8h5U4+JdEg8jZSvydK2JLHlGwkYkb6'
    b'RSHQa5Q9fDinb6iLKb4L0bYH0V9jPd5TQB9BJuJxhztbCpsk0fC4m7ivQCIu3r1lhVUeMLl+p0onEtEm2WvnLvH+JxudE/numgiz'
    b'9uI4IcSpja5zZbcKfBqsU73MK/zAS7q+JwL/m7O2VFRDI18T9Vb2WWistRQCqpCxgd6fGnfWU476i8qu+4+6n+FBf4hPn4Qfuc8a'
    b'hlFczj6ZUmExBpRAkVMJRT2AU3joSU3+Sxhb//1BVPmr2pxoYdOsldeb0o9ciDsyLGxRgce5NwjeHjmt/KABJEXQT7LZMysmJhPE'
    b'goBq37QTo010hcWWPdBkZfDvKrDc059hefZmTtqEy33V4ApNvc2A1LAQcPYnD/J5OIA+m1DYFePXWSg0cNvODHyCzgSB2ppf4eiN'
    b'aIXbyxLfuw0+NM1h68qay5NuheD4BLvGvj5lQmltAKy/SXCyDn4jmfynn7Zd9/GwYb31EXuH86TROfSELwy7/jLwyjyUXSaRd59p'
    b'8pZlWBzYuGHN80EH7GCWCjYCZh2fdovjJJBA+Ed6rgqhGaBcJvt9R7IXCPeQCC1eQLD0Admj7fLT990yPggXSShOz0Lmlb2uqPyS'
    b'phkgSQIeOSA+xZqUyAzHwau2zE+X+MDT7evXo3vnsZ/btykDqnoeJRy9qJTMEHvv2A0dX4KyHyxfe7mokSXf9l7Dm9q7qdovwIFe'
    b'vay94fOEqhPIT1tmpzFESARJNREWz+CXTNAC0PmdE3d7BSc8CVpLGiW/Gy1Bn5vtl/faw1rl92yBd1j7qGz9zs6fenvDtj/1t0nk'
    b'1BjFJHK8/XYO65vgtLZk35kXiaGW8vCw5p8c1/y5L5+/3aWAdtPd07UY4QKgzUdbsXqQtF4d6e2k+WkmKFhElBtr7i9uZV8T4kza'
    b'NMX+p23vxf4/whN7ayDQpA12KX7AGXAcziHnW52LCV5Lw8PcQhfvxN2SHiF7OHVuYfBlfHQq04OB5wohj7ND5d2IM0tZg0NTCiXt'
    b'X71R+GTnqJRWPwGdNQJeCT1KJ+bi0Dy0ejXpi45jO0O7PudUmRuLMeYqt27FqfFAh1Kb58/0OsMAdYZhJt5VEY0/xMeRhiArWXLV'
    b'pLSGQStMt4lACZW6J/NDdMUT20qVGg8vd1E2+SUFb45irO4xN9IvXdPSwaR1HeFC93v3hbZrIg+487vFmO06Q1jZGQTjQoYPGB45'
    b'BC6c1zskqkOS8NUV9e/Ob0UZKjATGDwsu3T9BqFy0g5z39JOU1do9+N0pcTrS/dyMDOozBevYXW/Iv7M9EV5sRdaKqWVaNYnBhH5'
    b'pYS/itUomi1+zCiXx3elqUGXJP0AAFoCC3mpwoZZ29Fz5wGQeyqSdxMQZkOIJSRbHA7vrbOwh5OXSxE39Sd+C92yUlr79wbDA/P3'
    b'tnvCGXzqaeWlWbUH5htQ37+MJ9Jmb/J7OchqYrc/hRIXyFDdeI5gU2B/HZ7EUYXwyNiEhp5eIBty1K7tEyYQgtRQfX8aTlUjQsg+'
    b'4iMoXkMNtTeYYA0HSUYfjvxWWZspCMA706HDdn9Ko0S9asnK1hOvhgK7zp17LzdD/AlyzlL8Bg7I5PhkZopu/63I5Xeqdyctwx6L'
    b'qdCechJfDVNt6tTURC8d1IX6TFp0DOQUeCHJzFZn5HRRgMXbxa2UiyO0zi8MG3Vj0OXKcVH+NFL48+z6ajtp1CC0tkA3YDnAZA+Z'
    b'Yb8ho5vGShINN124mrLtxotfwUz4jfZiHT0BVuvYMF03KaBV/fCbfFoLL8sdNfTqzf/pdpD43Ic1zv0hNDJZMV4vLZEkAREpU7MH'
    b'YKmQrdU4Fzw2rSFdCZ+NYH3IqKe7PrF8NvTGfGVZfROf22n66PsuU9z78gTwRRxQPElWmtUNv46+bsYGKVgia5VDVQBtkWpoRcNb'
    b'gSUl808J1MEKiV2XEOnQyVEQEFX621YOdGTBeYchzsbXNcHawVrmV/jeBgNTA1rwUVa3G+FQrgehMx1GbNeGCkrnSsu62fK7sKyu'
    b'ph/G9sbE4mI7rUSwUVJQKT5pR/iVv0eU/I1DtVXF6571YN21/Fa1OGafMZf0LMO/yWlWcYSk1jfCb4xBrPq7b3sYnEY4XPpULP6g'
    b'Y9HBSZEX4H30DrZYjoPPk3zKMkEK+cYVqoy1cwB/0/7OEcqcqw+mPGh1dRvelw5/1/TgR6IP0AQbKeeYVGYJ2aNjj7JNQpIx6a/W'
    b'6/kZq9kPmT0GiaHMX//lKT5cbhZ/WnE3hMIWPjOJQpWvKlA9btaadUMrB8fXWnC40FEa6KwwzYCdHeDEaRHQ+5N+e0xz5arvnK4k'
    b'oe7Bz2iug4zEoB/5aT3NdDH0vrWlc/Fegrz6eTbi77ZNcTrL/L5eUQ/pgeSAczIYHF7zf7T5cj1DyTQvBKK4yBFqzQJDiPklT2tI'
    b'2xb/cJB3R0syOPSZW6N5tAexXYigaclb4hPk7lC0LzuBGOH3834FSvh+oyB1ygauqVymNy0Rpa6A+fOnOgLPhZg3tmw3iFg0COvr'
    b'Y2oC2EwhOJ6aq25Y5E3iosxf+KsABPgT56zpYrTwTzM8jNSl5zmkrVkR6pghlnuC0KqzPJWNluMpoWGV1PXKn3rSliKto6Iits+A'
    b'Wq6muIVcah8IVOayCsfNUWzfR+c6yF9+W3x7UkSgGbCshlJCkw+xN7ZHzIM5nd3/0rz/IxJDZA126aYjSnfQQZarO64Mw6l1/4zT'
    b'/RCMcQBe/05RM6sOjwzxsQf/dJXisWrp+PzNrQ0cUT3bCKISTVgaBPiDzQNrPAyRmlcPSEl9O3P0xjwCUQQUAn3NdJ0ZxB+6/QZq'
    b'dpFO8hOSnfZQ7c/L9TH2fF0EUdtLgg91OV8UODEyqjovePsyW5NjJnx6WqeHxomaoFYRL5aQN05E3MQP+YleIJyeTrPdrw+gJUp3'
    b'Dc9w7KVhavGB7EYJnxFDAXhCQgYhFXnB/foT5+C6A28C+7gwTbDRZX/hAjwZ1knwiR9h4vgZ+TbWzcNClYS5uw89cHsmt29XYGK8'
    b'39UgSWirKWdOJLj8EKZgvnghVIpW7jkU5hl3DixMtJKjy/oA4C3r5CoNdsIcIkKiJj/zxWHl0haMZ28W+j7p332FXUSSi4jrmws5'
    b'uxBMmA8SIliFX5pmgq8DLycbo56S6FRVhwtbTlzGF6E8ZtArJLWfpZuBbTfNhfTWEU61ZmZJJTpy+1pSrMPkuyzERS9Zn1EUtEyo'
    b't2QEhsuraQytaLh7/0379bR1y6szzzDLQohjhcgbiF/LTkxM7+AEHxO2uQfPpe+iaZWjUJcP0gCMQZMowd2MSDe4KdigLXNRiAhT'
    b'FcTiF2u1+JdcngT1aWLMyQh+dANdjY8B1tvt8KQmQ6758nFYyAmn4dB3PBfZGlnV9XvGOqwIDZHDEdWca7od49MtHJVtNe4k8NXh'
    b'nAJO+Y5JwLgxjr5LmMfZbsxmR36lslwOvvZmgHD3C1ZyBvoeYks2Jtc8HfVUDhFXbMRl4cGHS19xOETKOWqHbo1jK02uFlTrSYn0'
    b'KMDNLsINl8stnMUqaCcj2BFmvHyNkua8lOZH+UeEbG+Pcgqo0nifzy1VpkG7s/0iu7+KVQX3+uQ9KgFj/vCzw2fHBOcr7uUeuhrr'
    b'xLh+oJgMNryQYSnHz2aSrn81NtpDHuv+QhhSZzIajMqGCkvjUU+xUGh7+rVo2JzA3hhKnoRyi4YyaKdpMyyKUxI0pV52wYsm4noz'
    b'YKuM7Ng28/9Rhr1i8FtdY/S1DjF7fNqRTsl56Np5dijPja877/Z8dYW4sE1G8aKRdiSybUTQkE8jlS+PwvTodUvixLAlFZvgJHR6'
    b'xeEnoxSYZx/J8On1muciKs03HnaEK+wm4NMk0qgQ7eEWhucA8QI0nZ9rQ6L7OqvESNVXl81CoDZJJSvY7RX2MOVdiHp4UP+Shbwq'
    b'7V+DXxL1ewuYwfBDI8f/vfjDuCp58+owyvS38gXY58uNcs/CLyHdLe2Dp4dnKT6dxh598TdOYD2NKy+Y9HvRkkKuP8bBzne1xB2c'
    b'SowHoZk/2saITq4X1z8gzMlAaAiQW45AirkrnEm6RKUPvs0znOfkg44l4Y+kc15yFVBZyzKbhtaGx2mNCX77bNiRTcPvvGGh9JNi'
    b'oduJkg9vwuCkqj5vKyuuBv1Zs/mnfkJULaQpEt7Z4iZvI57dBfkwgEzeBfrHKLnvHKuN0nXAJg6UKcqWt3+6kkVZQNL8nIhzJOIG'
    b'nUKMyB8uz5+IzqnoV8eVh6iRwR3HvY6QWFTI3Fs9nwpfrzDODEnmfBXUnlCekMQWOEBkIunSaLivEB31GAUoxHhG20IEw75Q5s6Q'
    b'lLefkvsTYqSiDtevbIZGpg4bsH6KRTu2iBb7Ob352IeRg7FAnyldi2Kg2CRtitVT7oYrD7zGRZzudo4uZuDdDKsFch5U/zZjDoLP'
    b'3n/jR7dN8UEMlKZ+t0xs+plecT76ONB+DQhXQedVTdRcv2g4H5x0puM/U2RlRWOCso0Hz+0anTOk8sWqnDsAdc4FXWb5PcYNvyQi'
    b'RNLLuxRpb6CD35ZzuJG7+uy3z5aNSAkOYPXtbFxbELergYcaMWpSZ/rDIBv0Avghp1PTYxOY6ZOyt8MRNywaXmrV0ieOTaBisVqb'
    b'Z+LwZd1h1XgEPTQZK7SKlHHwtZUzOqRfVJgsodLdCR3CmDV97PpHVHaTBWM4aWUWta+qtdM6g2pFLJYgJ5tKqDmMVli9HDJCCfDe'
    b'S3dUtGEm9Z5yK0f1e+oddfct2Ygw4m+NYzBzGN98BNSkxn8IIpnSwaBLawVxIlIcwdyss37nvhXA74wwbHZ53OjAKsWs+qRn2vRV'
    b'6wLo8FNHnNxGyMzhBbmPcSlXGqCuOf386zdfAe1CH2w+W/30r1WE8QHPSpAc76jBVDKopfLEnV9ekmBDe+12pAHORUoz41XDva9p'
    b'xxQBXDF/BEt9efTo7SxzAZ1Zd8vfvBk1U8ncEQn7Qhf079EvEpVQR2V2RKXSU+sOdjX3mjjm+qM+MDyidgQ/gtxuW8kwe/Ew3D9q'
    b'9wCbj5wIwQk6iE/Ck5f9JB0nsV5vmCEWilJZePstl9pJy/4h9nImijyUVKe4IbW4rKeH4R0ef0GiFoiL3RnMCsNaZuola/tRjbt7'
    b'lBDhM5M8VsDAz72ZoEhzFqVW+nvMxE4aT5o6nlE+g9OUX9l0AIBg9TI+CFLXPGx8ggiiC5GgXdxowe0BUIfV8p8++rcOG6izeeEi'
    b'8tlNWsUayuI0E+mnpo7jTSr8dbShzoOFZ39NfVzBxwHhEzgO6E0VdolwpVr0sC2E3jPdmpNC8TtN+jNrLEn9TkUhpszFmQMnosJY'
    b'Enz2MzPLWDn4tGzH2le+zB19BtHPbqv0hAbpLF+vDLTTEfMByGaUG05Skf4V+940ZoW5Fe99RY8LVig0b480G88B2V9OUDYrwmXv'
    b'20bAIEL1WJd9z0ndW2gtvCt88zUFj1iRrJnjCwqQkEpUZMy3yc9ke/hR6DHVGR5QSsB90KSAOqpTuaoS719o8w4dakTdNOI0sp4t'
    b'57njIJ27RtPT9ECKTatfASVE/So08ArxyLhOHZmuOUJoUVtyqhbrbUdUnVs8bBOfcseQsvX0AO9VhEQvigbjc9A9kc77UIfJQtu0'
    b'5qLRU7Zh7Id9djvlD2KJBbn3zM4VuYJFkPspPhnj4K1AVPcw1eWvlXJYzbUgEV9qnowB8vIC8g7ezu6qEnzUKKAz6BVnpkbEu6nn'
    b'pSPzETXCTFEEtVIigAAAinFNrW1shPzy3RlgQ+uzNjJl4/Cd7rhPHdq+zz4YXp2L29uF8hyOUXE0GuEw+SCebgavJTQyI5B2aYb0'
    b'D4Z2cnRRD0ThTM8SZj3fN8pw8k/Ad/WbQ0nmiN027QfiOy5rgEyEEpS3B88eo9grjyvfZM9GusohohSFUM1J5u/bxNZtInCfI2qr'
    b'PoEo+7BTdajuWVseDfXaTSu3eX8+nFiVs79SbRf+6joMy/Iri3K6KU+c8Pi8kBcgp7u1BxyTAFairH5xy1veA18uRFHkBYZKmPq7'
    b'wCjVaxGXclQVw81aX7RcCkDeSsVfldP1HCaVmSfIQ92/068/BKUVbYY4efiQSMRwzaNC1QjR4cTLzR0LhtmnyG2pZORhTThqotnV'
    b'MD9XrQJ+VS4GYFcbOJ3HrjjpgGvGu9t9v8FmiB/8jkOYzuf+UXtcd9N8kyJjxiEEk3rkEamlhiU4eqQ9tRMkJ/J7UUaEDvL6pMMi'
    b'Hdx9h+LNdOXeVoNDRhlskpeHSPq6xqY8ZonuotO4xFJvvTNZ2S8fVrGSE6i+QxlnUdTjEWqmlKNkn9Xwmos5UbbpdffdPMHLJ4lF'
    b'qk1TqHebjjfuJs/T7qtyde1xXFQnQeBnpGBFgmSnoZwchA8mAbt09GTYEDJ7laJUbPzL47GVeui421UvErZiyYh3mTD8y0NYB3J0'
    b'UzTWBoP494bCISb0HSobMorObb8255+1e3gRrkS2Qgm9tcmTChDkd16TveXWrWcsSHp5h0jzhRKyV+ibngSl2QGo5bSTqoDGeDa2'
    b'hNjvULW4o00SOFV2eh8LHGWA/XgYIdDVMK8lI1sUKQqIjuTalHz9Jz7PUiJICY2m4I1XSlDuGKjI3Z5ZGyEGvcapesRwTJxP1RrD'
    b'/zZGhKTQ5+Pynn2P2u/z/zGbyOh0n2hckoOYEkT2Y03x0w5vbyHhXTkSCiGMkkc1jSluIhImYzsWI8ooUu+hqMWo9jCdOC1jkCGk'
    b'NCR3AS9XJGh1IGsyPWr5oTNGfnsWu4UZrb4g7QYYatrP1EUEJ0ZWSJeAaBozOsYQKwJFYo6s/pUI7BPkqmDxP4hOcdPWpJYJY7jI'
    b'NE+HBC/10P7hVUub4RiyzIdmZQuxJlpLPdXc05Dz73eFtJRM8UtbhhxlqSFYwXF0wllZWD5ZsK7fUMf1iZzggsLSCxKXSd8wYC6w'
    b'JRmruW3t8nI69tPpVPKV2aXeNkYDc47GIN0hYxTNfvwYmtU5EE7aQ2sF/VPAeesBe5BKFb7PmS0yBrxPCqKcJkxSiPYOLa09SJk/'
    b'4KXe6Awv7E7aMtcyB3rdGfXxW4VzmoaXB1GgtdKIyBvweaTNvg/u58E+kugDXUgzxt32xjlFeLgIKbzYBwrhVxyW2KdXGvCOLH8o'
    b'vj267jVJ2T93r3NEeEkG8C/2ZekhAG69BdgdJUugIoWBU42C76rOEsfzBSB/33O6rm4Ia8ERC3avJkIMw87NBrw66Yr/EvYwAfb9'
    b'zjmOi9FlstJNOxsA3ORTxTqCg97ovGhTfGLT1k5pRz7uggCP6hqd8algLe6MCPagWJ8XFqudvq4SGYz6MLnLuSeVlL5gXG9RCnjo'
    b'GgHSr2u52hfjQAtU1N3gVLtLFDD2f7n+WsUzQrVcr4lgAU8Oq2SY2eTddHtzfzxkcIwagRrW1n4rUgAuGMpUsBuoDWCEotbATTmb'
    b'P9cFShD2NkHT7c6Xcc39cLre+jGQaYOGPGVzaK1cQ6obgckBtuoaibkdYXjTPQfs7yGqw8SQ82eBuj/4Sck+S0mwmmOuqEO6L4y8'
    b'td8qWymEbQHzXw3c0QCqGCaMQa529bDZFRM6r51uPjhvxfMJx21WQh2mCnUioITwZvIXGHFE7593cbLoMjJNlFAxqbFPvJyzf/Ba'
    b'ObrISJ9tQW4iL80Hc9MyzBOXlNOD7YUlN95wfPKYIUTC2leHYK3mBdkMXih7z3BuWxSlxx7jJPNrOzQimlnoIuYA4z7UWEAVXZC6'
    b'zGPapZsJxIQziW7BtLf+9eGjsyUzQcm+wImwdwXWOZhqcOTgkCbns2zaKdpS7Z49wlM1XvvYIH0FgN1/XAd197qeZsX7pbZlsC4k'
    b'4fTeFm+iUBpBRqPwPoLwL3nZHRiVIB5HEqwk/o74bZnPIR+pFQ1/nYp9+LZg9G01gifPcVkU1gkgf6Fi9+Iu79kCdbiNl2Yzn2pV'
    b'rdea/bawPlVEmPo91QPHVhG7SHaa5GF0kAfHg/I2FX3MPGcclIvXqOKe1md+PbT7ddPbVoyGNdCQRasFmeLSOlUdYcWIhkqTlDp8'
    b'Yb/GS99q9F/JbizqYzuIpmlr2QavghRv1d/6jLbLbM9GqXGf8dd7mmVCp+rDz+bLcJ+IystnXxbr6K9HnnF0Y/UgGZZDAPju2VTv'
    b'E8jpcj5462zlZFTnWey1/qU6m4AwTMYHBNjWh51g5QUj6i6XPobOusvsJzoiqsWAnz1V5OJaGjKOlbiffjG8O1PiISd7vhVkgdgP'
    b'CuraTnW+C7Euyaz4tDhDs0RBRxnLcfu+HtKMkE85+lqGf7pHSyUWzIKmtKoRRiqUTWIcODXwUOVYX+T3LTQElixPbxV8KCbZk5hW'
    b'Ia7Uluvy7W4rhpMkYXsAmedpXEpTqrpKnBMRN5zK6bXaqpt1lgG2yJW1Tv2QiQAILT5nUNDYedDLdsVyye3346Uf8q9QmgUva/aP'
    b'MX0Ek9gZCq7uLGdsn4pmo0T0wI2Y8/6767cyo2MfZ6jQlImqmVXxlaSKWpth/ySnar0BE5LPwfGIBiLliPIu3bB/wzXxyss9Edyu'
    b'n4idXCsOorSP9zQ8+EEqvFzDwbH24gZF3x/r9JXR+G4WpV9aTNq9hvWpOX1CL1N8wGk/Dg2+DDjJ7Ycb77PZi3Nx9NH2ZvisHamK'
    b'MeVmWu6DW8v5yk0HuiAmlct4zuJtzVAX4kOHzGi3SOllJxvIUeVGf2XnSahgHPjnCJpc+H07BcuKrgaYt8FzPeP7BSkgwMe11LL5'
    b'+i6+PhsyNammEfb/0ybDFpjYQ4Cm7zmQqv8GGSSkt8FqZN9LPVwS/e+WDet84dtMQXUIEASro9rY3rhMGLXv275vZLsyRcWfgqlt'
    b'Zj+qKWlOWh0N8K7QfiTUgJ8qNfHhCz0fAIPeCSNXeQskQyDx5+R4ZYugA3FhJMhMkOA7hJ+mDvSbhuIWkJ59BQP0VPiNWKcTir7g'
    b'b9cuWf95XvhDuBh5X8OvYdfX0iFBYYot9pW7oW4S7HcUI24G5tISOIH0mxP74Qa8wk/df+dJ8xN1ZDRqHzu+TcLrZDRQFBVbiCW/'
    b'XsUzldMmMJR37noMOR1wehAqVJGTuI0kZVMeAe4HIdKGA6IEZlCCV/8Jlp7pZideSuKeIPDCXhHoo//lZb+2FvJEDcbfCJi2Xqy/'
    b'LPbviP98EM1Z9GmmA0S1Kpaoiz4IkPw0IXnkLQ2HXtUtnphOZDJaPy9I1xu1ia7gGWP38uLlMUduBucLdY48XCdX+QUkP3YNaNeS'
    b'aJ3DnZOAKiaJnvqWAlfVQG6tey3MNRANPTIqrsjt8+KLVCFaMXpiNX5lss9QHW18iofQJRNIIZH9jiq6pU35KxTNQLL9qxrs53GX'
    b'Kb9He/WkLJhAbLJpl/HNzAyd+esehJVXyu8IiupefriRAShXIzNsdW1bl2BMntF4yMEicYSRhetwa+rycrboaAk44+aCOWciIkuF'
    b'eVaCJ/tr4DF0iA4Ym6oICD/WaqkBoU4/OjJ2c6+1jjOBkF3HBpz81Y2h6cJFsqtrfJNjelsVgPOVAUHrVlUvwY1AtKSWynIT8bJ/'
    b'xy/+o4JqvqTkBuarqsfL68fS0L2rD2RY5yKFwG/x0qqcholF10F9LJbYMaj7kYh+iZY3FI6erg/VT0eYhXkm/pH9WEcbhO8x+lK4'
    b'/YGAGbNed2vfCnDazjsXvH8S8MoBYNa+IuOMG3d07CR5wcUDev3ehZenUlT40ZFGXQpTMTUwHEX4CFAi8ZIdfBkUbOILs2tWqgdU'
    b'wRLJEYZrf1bk+BMHBu4IM5a+ZkgBXZjHsh2ObVAQIHPWegnX4F4l7Q/Fk9+Q41q215wjIfXddECXc47wlRBhwdzgs1LlpLvUOi9h'
    b'c6QBIevTlOxYSgHYNwv0j2/xZeorMcgX7vFcXtABIpN/FdNA53Znopg37uVPFdcFZeJ5RvBJ+Cn/ll7R9XW1Gtfv4IxKoTzRUNLp'
    b'FxXYxI2b0I/plOdYX3YvVaQLZmAIhw1e2SDMoQbS6x2Pl5fPngiEeiyIipnMf8Ma+mC+G8GEWexCc9ZzNCP+VKuXjtvczWKreG8G'
    b'tJ/ziXB3CUUfzXoDREOrGFaBlr2YKNPzAZYgV5sKnyyt7EM12XjcZ5rgAgyK6xDHSGAQjLtYinKOfBKhpqLPGdQyqKhGqJp9A3ut'
    b'yy9kjE7LVGvjAjVOQSnvz0FfkuQFSvelBm73QCJFoDkkENSpXxBU9jX9ZsCB04/AyZNTCVyoQwTk98XsGbay+/I5HDtPUqFfrPRV'
    b'BXaWC7QvfuGF5+2Eilp1fZp8AUAg7oZgRmwXRbtMVAlfijYQPcZTzUvkfRo1fki+epY8mKfYSfaEBKpgu/7ktG7ZMGuq/z6k8HQF'
    b'AzqJqBY15dVgzToJHcWINu8UmY5aowoimmJ+/ocmVbp3b3C/rohKD542PjSQa6FEpxdoKBGzC/FSJ7ixBsTbU9sua3lKXVxvEwPd'
    b'Y8WuW5gyBt/V5yLvGoEj8C38uTiub6mUBdb2qwHwb9wKDdrTomXqq1opi1frE7OCu1WDxhEH7mf7dgTrOFcNBo/oNtNo1sY9Twcc'
    b'OunXX+XHoQvXoeDPSnuOOIMi7c4NcHWXVNoKIiueP78xGwpFwSDI5bpEDr0Vj4dQcjIY0IAE00D9u1jWhQlziEjDYQNZ2oy8Dlub'
    b'CAoL/C9NNUlMdg57SBKRqSaIz7YpI4SaW21Rd5a4v65/5bVhaF3GByxixgh8i3bkU9fe0VjoQrd9S34U0Un73O0ZIHDq5Eb+NtjF'
    b'XEnQOYL0BW+o5U+0qu4j1zTJXRYCmQuSNEWAwmf4LLktn0Td0Ebr4WYbuF6I4lX7Fw4AElgHnPkJPTAij1uTB0C9zYesiDlKMfmt'
    b'Udwaehsc7x22XN+ZFr+TRV3laP0cdPFka+rN7IWUrgY/RkvqklYouDsiN5HDP9oPejO7Rts3Wg95wn+mXkLS6CFAMyda+yLxarST'
    b'PIHGDkeWlibpmlvwt+Cx+kOokWtNmXIkDN3+9sFRffj2+A93HVeTZbmcpxulHF3yj5ixqzqokb//tvP4XxAUAcdRL6FTLlucTGaG'
    b'Aiv+o4DPJ5VDdGz2KwQqU+ZK4unmDzXC+zNMHalwwCco5W6AeNZA9sy2ST1sGcFhoMsjsQJ1rEJ1q0fDh8onPQFzhMawC3IqavwH'
    b'8iWjU1pO1K4JnDgNMMtq7RPyIPJc9tsd/Couf5+98JMrjP59n1XMdyDKkz/F6rFu1yR04tSiUe/L3SZAl047nPiFBvD9sa2Ibcf1'
    b'f1yxz1nQmy1l8Dvk8o30OusXL3ly3p9dFhCYIAytTNhsapWGT4s3me6mRzgLhBG1gRvKmgI+QsnlzKnIOP/DVXwaC84jTiBbsM3t'
    b'2ERwJYNBZC3v0HpVEiS1+SFC+nSLERMgfNRw4emnJGCGPxUiflmsM3yNp46HI3/hotZGBpwKXRHnxVElynflIugpbo8SlWDAihob'
    b'TQ7SAwpgMAJY+47WId6mG7JdFhJfIkXHhtQnxfA1Pkik5WHd0INIhYTiNIGTMq4QREnSVxMnJy4lBrnPlwfxhHJmmDFzJv6p6WBZ'
    b'j6gcW9yy9jg1h/VAWa65MXOzXgszXWOXrRRSHIhQNQY/Y1DViyNCq0A3Ta12pW469ZM1I3gyHpezI+iz8Y7c5WAnwRbHtVyNmpKn'
    b'h6T/KpRPQ9iCJ4bwg406Cqh36JdQXWxw6EIWynGIPeoTeXLsr8p0M/9+tEKLrltFf00PCceFWiS5RQdOueo85SGCtGgev6i+9fQs'
    b'z3u3Qg+nHVj6zdt1uF0eWJp0QdqPBFIo/+vr2Twg2vtF+egVdo7xotrRkDS+mi/v4xjcFZs7vmXytNIhHHRM5tD5wPljI+KbYyee'
    b'knmTotqc/1oCuZf2NyBXD6jcNe4oDguZrAsU5jTUxSvkZxWWbOKWnW9AUejd1yE7J0v4hHKqdhMLcZFd58g907T5l5UGk7JxP/fI'
    b'cnInkaneoXYalgEAP5SBPmFCleGATFUJuzUyxO7RQuWLdGCPqsrNdvCaiMYpUmOW2Vnxqs+yMLNeYJQwYU4/nASCf2N70hfoE6SU'
    b'ulSlVisy/IqeEyzQU6YSEVLixdLiiwm0FopjIuiPuM+FsSJqWmLUSdmNT9eV/nq/7JSlvUZ0Lsf+0vxMfCF8KQHNOPKhhnhKCCu+'
    b'1rZojPmUamjlSJRQ/Kzb7spE79cV3a/5KowBXVEVXyzqcKdSaQUQi/kSoIMQlYwemfme4nU8OKIQnmnWtvN4NlnZLP/7o/nmyXcC'
    b's9/OsAe6rNE2qzfvDi2QCSAsRGp6EEJJh4Gb8/apbvYbGkzfVDf01sjN/iDJSLSafmPjBc+RuWVPt0HNTEaCBlR6MqZhSOywrqd8'
    b'LnTDSNVD4XK4pWpuv71QbcCBFoZBQv71XWdS/eQWgndQ0+B5ZDsebzNNueg+c/v3Avjb8p/OBDLcm601Gs57PHSOiuJNFLhPAfBF'
    b'pkj29TtdLrOjhB8abCRX6tA3WNvW3CeprEX93aEBwUQB9F/Nf59oqxGhDtOFfCh7BVEdJ/A4UqXHADeQnEtygUibnIsqyD3eeCJR'
    b'MPnT0ALkrsm944xNPqQThJirpIsADVs8+Tdbd2FjfSHYM0wUnS9E66bqkfqZXAEKq+ETof4si+euRWP9xSX7ypZ+r2lSX+sbkJpq'
    b'LF5YtY8NLkhU6S1rUNLWIKqfcyLOAx6YdMLl4MTW1jZZmyBIcS1RrzuBzVpLl/tS4wkYA4ibaarEyVThbhENYdcJw6l+2iRSD0om'
    b'gLkOwqybosfXKhNTn2ryHcZpkaqzf2Gkmory4kiBttc8qLSn/JS/XAvXIx/fpzH2/39lX7JXHOF4QD5vVssv0kP1WCKYSGu93ETT'
    b'wl0MtNUpe1Z4ZTIvGEnn4aad/omqFbpRj7OTr5JpD9CD8EdmjgO+NdH6QoSc5CuT1v3j0LY6qYya2bg232JQwC93VwUuqVBLNx7+'
    b'cwk5a5nVsPDdeeqMKjpiPZhpw4z3BDIGyPD+ntxSMn35ziV3pDL3fr0eUP7PfCwTF5zVYqS6uA2tCYJUn9/U4KVU7VNxj8g3JYwj'
    b'7hgN/6INz2QIKKSoWr9pNROMRTyEvSrO1DHS1yjBSKI3kJY6rM1uwABEq2uLuspRalmT1PUFGj3MZ1+oxr8r0ntuZ9KGzHVucSg/'
    b'uMlvnJlBCnGATm3iTxbEpPVQ5oPH6Chm5xeEW4t+t5zpoyqi/SlJQnKGfihpBmFQkgwqeefFuSmBphA1+tYB485gTnhCp5c3xXZ8'
    b'Z5N3Oq/b+rtx122QKfXXsQrU6sc4JTHj5rnFVpnpuGKbKWlOieyEyVcrTK2DyIp/NWoaExp/JecxqwjMxcA855fNQmwsI41U46Kl'
    b'lIZTf0PB20Skg5PPfDzMzCLLwJvKGxJMkwndQP3qJy+KCDnomHGILCvixH5oTTFF1GPgk9SgQ1dhDrQb/R1FkK/j+BQe5jPbQ4jh'
    b'Z+Sowp25TA7HEiU69veN9N4cTmTQN/aUgQTKMXUawHoXrbIQRRzPxARpwGYLE5vzq2aRzVwvqxfPjYwsIeKaZmxx35/IXCARGO8m'
    b'yt7kQwInw0MNEOZnQa78bJapuyE+HGtiRXVidw+U5aJzfBaCeI0SRdgUbFJnjXSqgRxg8Xk50NG1Pmhmih2Q5E2vywCqF9sEHoP1'
    b'II+TT9D7wxMDtppPsRc5LvYKeyu7EKPs329NvGNOW/yd5xnjMkaDvJ2Suj+GdpsDmc0PUH35U7fmIOxT8YfGYznRgDu/0HBoo0pI'
    b'Iujt27zYOPJkRTvfv08oYoufix4n6mI01yDWqKjG08XZdnjRrn8TEZypubD5YWYN/rsEZYoSvHPioAP0g8Zoe4RrTVXbOomNJbN9'
    b'2k0nxtrfOa5bSrvn4r+WCEBdl0W33ss6V61YFGBbTkJ63kJrWolN7i8gPdUuaAOOa9/1hAihR3MCyuyXjSgRQSZHeWwZk/yR7wFu'
    b'kclp6P9ZgfzJiYl8MStuVMyZkzq1rR+xhuYuSfOmmqXHnvlMhRgMOX0owz0zx5d2GeHOfjFOWcv6CE+Sxro1Pbnq3S8S6uVwKFe2'
    b'JaAiNjsPjB/pya+AAs4Nn/n/Nye572TAzsUK3zFln4QMC2R09bpL1ooHT6Ephg7CfLvYZx8LUADwJ9gQjeB+OaSjgoXUG9kzKrS1'
    b'Fah3iuBM7B6AxAdPCE/szKP2nd+BtghQ3LXfhc+O4XD9AsHyASB1Pdg9AQctDm1nsUySWvzrG2Gpel33l22Hp8aqP0srxXKxwhiD'
    b'KEymHdpogzBR991iVODB3KgPCabFm6I1Jc5pMxScTyxxSTooN6UmZSBSc94s+JVajKrefSq3rrSfd4cJAnIJpLSnZ4mTCIiO0ITL'
    b'Yp4XVKeSOvK+oVLZy6rcmm1oW8B4JYyHQfQg7Cl5O8TYLatGw1xugePuhRYjqwY7+Mq0LZ6klJc6pIaO/71zr4WN34QQazoE+kF2'
    b'Ed+ZB7nRulZdnNrSE7fHU/TESqWWVar9hnTez6xz/suVjzrs96hbcnVdBtgfQhZlNxoD5VT6zJBOW7UQA5a18bDp/DBBL6ZpJWHA'
    b'gmV5rlSJpk9ZY3fwespubP2mfiHqpNyVlb0rEObqOjZrVl8hEnGVUu/g++tJzBguYwvrcnOg3uWUEk8Mh7vnWJuKyWYq+Haiesze'
    b'wG7te4hGqFIMttTOXlo2gogNY2tYKptzbFGczj1G4PmaD6cSbXsZZ2VBSbC4HQIxP9uPb9Ad7L8eYJgTyvBfyqi4ETZD1Y6/7t8W'
    b'UeISb37xuch1UjTSgG4XjTxVUeaczifaRLwgGmazPSJ9j2u0HF5Rc1T9NfbiOTCwn7T/xeW9TlaASgiVYUjrS9sKYUXAem2+VS6r'
    b'A2mgIiHVLdWpG0R00QO4dw4StmYkgbBscjUEamfIdRH5bcUVq7eHq4q7i7NitqELjU8vbKxmRCcdyV9yJZW5T+FPT3RGw2b1gxL4'
    b'UDEXLsxOsNEOZhd9+Bd8ejoWD6s8foxkek3bRrU/1njBt5AwPTn6COMlH7j7Hm9Ed5206/nkJtF15VhBNV1JbVMjfXqMXTTGhl96'
    b'YCdrLKjqGgw6DORBBDwqjj3mYmQH0jaKHTWxvFECHGA5Bounj7FZUK2I2rqbZ8kXUGwkItxvwS1VGeeLXcslgL+bs0zWcQpyr6jo'
    b'4d/dqOYXJBDoSF2zzg0XOv/FzlSOxzub79dYGc8jX2R9aAzUD03Pu0NbtNHZ3povYhtfzQ/WRhv/t5KY87T/UnEOWJyzWnrS9G3D'
    b'FE0DyVq6r74lVDseebpNQXciX/Yw7ZlpqpQpVYtVUwQHwz6ta3cV2s/tX1/tnypqHt/DDxi+P8W60L+cB36agJqDa58aBJc5EaW6'
    b'U3eLy78BXMgPThqrhws8Qvw0iSq0JtYPkt4C5M2lseDWx03hNIIem9Sb8ZHRAv8a4rLFkg9rX5jSuy51ygOA0tRcPxgjV+0l6BHZ'
    b'oynb0kWRH+/xbaN/W76vJjJDFqVKbmBMHrbKtF39y9m3DsMx0fB2FeOBhfxlcwftSWb4Wxwjkuo7+O3LnP8icwj6k+3xjWOkfSs1'
    b'UaKJv7XLqH3e1fWFAPXgls0jOKevW4+H4Y+glDLvXQ3pM1QPlsOoi/w22S+iH9qEWL1C3ISGCtzsKpeNQBAy68avdW4suyFsz1D2'
    b'2iaRB9GY+YyRw9kNenPs7Bj2FB/9CYZcgwjpKtIm/AfOE2Otz9ofpdwzrtY0g5BAvhXEPYdplnJVQcSj4IKNPib/5+jWiXJ9lh3M'
    b'e9lfFhNk2/XaSM8nGDaCPBrmsu3Q6sIVoHe4RuAd1/rfLGd4gc6cZU6vuZ+nRyyf4AFc0ykMHJDy7RqX2VvMDVPYxrK/y52BCDSd'
    b'PkRgBVqaL5F+MvRwTGZ0CsBenyzJpZ4FjTXohQ0LUJ6WqMDFOlzdOXVydrzP5c8Y/8gGMKpdHvxG9pDc+VCZffUkXNVreZQ+1wnu'
    b'TfDFaU2z4QhszaS1aqA8UsjUEs54JCvcSHdy6DdJwczaxamIuQ+PpFo3Ra+u/RZ/PtW+YvAdlgfn9SrQErrr0BEey+cwS2iremth'
    b'jEbzcoVhxukQIf+Jlu92XC8IDlEv0y6CFqunAuFgy3hKxuL5yYdwQfcktkmsn+XssX25wmAcYyzRpTXj9EO18qWlPpiRqA4EYP6q'
    b'4tMe7fnwvpp3d/gQjZNrhB9TsovFAWfb5tbAtE5YZSSRc4m41F3DC1HoIg9MMVXsGSFesqSHE6Xhyw0Yc3wyxvQKeqmIelvoSjGw'
    b'lcL2b66rOJ1wcDEFV0joPqOsAf0tm0mIgjMwsJiwFKbXqRuTXgEsXh2PQ6x1sJUXmVtXFhFlJEEaOaaQfJcuNd5JPq++hiBJozhB'
    b'SeeQENh9SZ96KEErnSRyx/KFQ3kJtqOqIZVcajsMXncH+AxhnPPN419lejwzqLQCj5cvp9lMG2UeiGJzezUquQhVJWP+bFaln1rc'
    b'2VAgG0SjEo7ngZUuKBoIpXUUBMq809ndIB2LH07FRbeMOSKb6A6EgkI0a4st5kxMmPG1RSDew/pY3zC+auEggj5Cpmq6RlQRjB/C'
    b'EkCA90ge/oIlPanEP4XE94cBO0hWxJ3ryV8WYiLSUf7i+hTx0UyODHkHeZPsWO5E0E2o+NPTwm+CtPgEg3taxFEbnC5Kn3lAMTJS'
    b'l5jgok9mKCtUoeBCboAoR161wsUAUkLn3hZrRUxfGmZ2HPJ3RUnCPhsFST1wv5fk/j/o/OSfoakGYUL4lXw66umys56HWxXJSl62'
    b'xJz65mWjh6I27Q3i+NG62oXxNk4TdC3CfywNsm5T4X8lVxIjNrFpx7lU/+gUGrSqqcnk8wdBP1Z3GoKoTuGu60teuNZ1OHrdS/wQ'
    b'jOVuauGdrRhxxu6xZT9ddN7J6RoLX8FLJKLhPkRWGgolt7bjAgkSggvHGhpTHBcWxdPYa5Q0uqV+AblYlGeJVK/MtfyDcZAgsXd7'
    b'DFGKwtt5iSjgSHGa73ABoxafp5EhuTuFavGZ5a73DltJhyvfyuTn5Efqsmun8an1VZB48EX1fgOX/Khu7HimnAyr4XSAxVHz/oVf'
    b'g1LOGS8GiCu90Qeu7tfheSNRsPQYyp5M/VMERCbhRfSj6ytDSoFQI5mz7vJf1T1yA9LX/CXRxKIFXDeEiXmY8BrnYsNkUCaOf24b'
    b'bgmBLPggOkinZi4x55F84V4IOVv0+K8ZC04P1YfNcpEkcCcalt0acIUwzseYLlcXmrGDqV7T4fVaTKE+3zgFDxKprUJjZ0QSHlrP'
    b'BnaVsBRVUQ5qVfe+Pc0yBmy8Qtx8eWwB5j1Puxqib+9pD1gAw4/KliUNWbkV3Vtjo4uxuS0Y27ZyEi9ilhH9NdFEBU/WQBGm5Mj7'
    b'JaMWIxxaGt3X7htyufRkX9YFjEl42ER3fU4SIjkSDejQkbr57sTFCks9vrXfyp24RtQ3iaSqN4YbXTaZh3zv5FcYYkqsfHnlJNa7'
    b'hT7MlJims7yyDRMXGqCJFsqiPVTtKbSY9aq23outsnx891Eb+burCYVCNUBkirdUDQmn1qNGB+BUl77w4PeXhmoQ0kkA/7srno/d'
    b'sYtxUdNbxpf43s9a5LrQl7/bJMuPUlsunyPoLuJtHyl800KFx7XwE+b1CT/egW/opCk4BYJSBiCf8CupXmEQ8mhfHyoYmQPQWseO'
    b'O1Q72tD2yAmBWRPO6jnnz/VdX2UaDC2Eyp78wQKr79NFVjYBO3hJ61gqb+nY4GoPYxB6FCITQP+nzR0HEtZxd1bwlVCwHoPoI5ye'
    b'5X/3o3bcBqxVMfoBHMWbR/ZBrIwFQKI2iPZc+e3p1YuMFlW2VX+i57f4AyR7ffT6DHniYEdLbN57Yiu5MP/g258xUPkVSETBmztE'
    b'm0VFrWQ23CdvlNLjUsrViVutCrEwpFjb72f2R4lhpV4h+I67ARutY41zNpt9+S2K1txjfDH7NJD213gS+4gOr47JM1xOJbOUafGs'
    b'VnnuGm14bxA0aFRVOC8bxeBmkt2uSIZ26X4MmmZ0JHz3JO2PugeknT6j282Nishxl94htUl9DcMqju+SoYWCnyK7Eji2+2ANRb1n'
    b'pE3WhI4gSvEHwTYp8KxXPbTwe/RaoOtdPDhwvGTM31NGh2lN/xijYV5RO2k4LoBH0E2p+NYVY7uOx6/mXdRKtgaPX1bXlSvH5JCW'
    b'sDqPl4/EGNbfNuawqSevjzNx2bsuUtuypFZOC7EYiaCK7e7spV/Y1D84UsF5o9kqUYMAorlYlKxvmNZVSvg0fXyPl2w6TNwxMfdm'
    b'9FqkDnsntrjKnUO7P5sEoDOUmxWhsjyD0AMHKG8AyWRSshqkO9cG6pSSz9yk0wmx6YOQ0dtWMh/ColVHqZ1lAM8e3MsXYDhfLbgI'
    b'8DxI5HxEqmVxpRiDjuxZ1GVQOdyYeKun32mJaw1A7qLscU3g2vtawjNUO+MbmhWNNtBXKppMXX2DeI2O7D9EQEysHZPntLYbXl8+'
    b'mtXAwuHcX0xRrxAkdZ8el53C2QL++/brq2QABlU8QYUQnd0kaGXnHfVPuY5x51is0VFAaLl2x9uHro/sLt4uSDGXRw7DcnfjzqMx'
    b'Rep9V+LXBARF14g6hHZ7ICGlempUOwBZQjXvG28RqUdLkFlhSpTovaS9beBNF1aoRGlWAcOILesMeOebg2w8l/NOHeF0YaJDXMER'
    b'NgYr66NFJBXu/JhqSrtDcJyw6Q9DmpkJoUHRn1fdNmdfNw6VhRNxK3/o18pBIL8WqbVAbxF+qWg4/Psivw579UOv4azQUXbyspDz'
    b'406RE5fLgMe65wIH1hClP1EGUEl6O0EqbTgVlyzGuSbUMIeD3QVT4Eo1nKYoNkwQYWlefgS6iaBmc0fvEeJ3XSlANSjnIZYro3xK'
    b'pr6On4eCD/LDJpD1SOFsNNeh4h5q9b+Otx36COHn8TBHj5EzUvgPOzhlqdHx3L8R7S074FPIY4XM9rOAUmtsafR8aVabBw/CduA6'
    b'Ytkst0iSPcRxAFInJDS8c2FjC49D5fXqLfAGnQUUN6xEzk896cVulyC7lT2m+rsXVVw9wAUXcizCoayGUQaLaFUvDakGHa27v9Km'
    b'k961fyDhUZ09+OsfRso8rq3ZZG405Tr/E6Q/cnT/dzZV7xt1RcrHE96wP/M5chAulMMMn04EthZa4O5QNX1SJqgGAWuhWn2lz/Mi'
    b'MTEuLLb8oDjqi8IAnTDqn/gxNcQ8Acx3YGylbM7yKFF0UjBq+9zyKdj8hnT8oJmCh+Xqw8LW+Hgtn6zlQvtGd0zHcVXresgzMUh0'
    b'99obG7d/sy1eyf09t7SQbHUAmIAO4gEd6kutvVFSOScozlVrAnkEjMatDmS7SuYK9KfE82WyrBI/iqSGkAy+9jyq1rEdvWJkP7S3'
    b'iUFGi6ugyAsfSey/bsP4qlD5Um4FbCYf/OVBJZLE8fi8TYg/5MU0PQqO3LM/1QRj7v8qQo5fq2TAwAsxyQ+E6gFhJI9gJFc88A30'
    b'La9Ynzt9+3SaQ5r/cWRAPraiJqqsrK9l3zmJfsX3ykojZC4yXoUTsSSKO5nfZCCE59hoVVOMyHYEipOKMC/6+v/RqkgR4pNXCIN8'
    b'gyGxpQXAfc+8mj7R2dyA2lVqc31Sd41dR/y/FrOeIpyWfTsVLYPYDwXBf7CZT7UpFt8XF649J306UpqzRXEzdStEkCScNHCm1yS+'
    b'6LPZXQ/z8ZfYiUgibm/zVgRT7EGkgMQFmwBp1wCvD3sPV5oauzQCmgf6SrRIBjx8qyIG1ovD0sFrQccnha7R7NYL8UAGVszaa21K'
    b'b4mYrfZSoZOif+fXR71xHAoa/fsRGVis5bgjo1lbMagy7zOvHmVbkIDGRhfCZQRZYjZ8fI8MoEhnFA3Rm1ezZqPDUf50pRdppKtE'
    b'R71w16QMNXcrdYaKDTzWrbawP2kxsdNxUsbPKlC+qxYZPHEmqJpKwKT+eC0kA/6oTKzCCoTvcrOXfCx0gbIiJrWiChlSLdTWglKX'
    b'aopf4PpInO1S4aBtfn5kNy8lP6jUS/wERBsbk32aFrtY/QApsu5VTrKdRMPU/t52XQjxtF5NccGZxERkz5vTZN7V1eU89AEAZ6U4'
    b'SHZzkmjvuERGEsD8OToy/PKNahVhNwwlRbPx3IWVeRvXfjLDSXTxvRUQy9VH86Z7auV1UUOCiaFZTDYIT4DnNaC7pilbW3q7BeA7'
    b'yGxX3OxF01mx9qAohAPb5/zDgqNaJDd6eUAiw3CEsJdzIoAu3jL9Xb1yt6z0sIOyhC+N7aEs56vJqGRCQ99pFQ2Jxj4ZNNZ7lz5a'
    b'ohXt90wjhc0ZuT/Z2uh7b1WUiUA3Sqrp2KlBiP+qURPU5Ok5lN8GFPQs7vWgIDgJrhCeop9Z8H5tjE5gKguFGhHcV1NoETAv+5Qh'
    b'yXDnalwo4dvFttqUkwPpvGnJiWhwk1f9N8yoA2gxa0D4BHpsj6u3BkG8Vv5O3YDKwGpt33NoY44ddmV5/lP89a1K1HkPEnM20jyg'
    b'a4A4f1m53WrI2hv4crneyZowv3omN8nXAyaZJO5bC0Xt5vR4D7mJDne/KDTgI4Wuuk65lj/SR6Umptaf9qoXOSM/wV5xb+l/+ty1'
    b'kWwEn+bMuo5+f2WMpUcDdeW9IiKeFzWRTHTtcjzkCSyczM04A1+e9A6tHx90+eBrLr9DEE1KInRkE9ZRRyEBWkJAjfcAKht3mbYr'
    b'M7QQutZn5JDWuV0hEDwioBdQboXV0aAe8EODqGyxUNyv5rkpOIRtvtLglNv3Qv7UaXOMLGv2RpVwLneTNQ5NyAenrwANq8Sb9kPW'
    b'x2MCBnmby6wO8K45aeCZvfrADlo8AXNWPCpAbsBtQzEMEE5xFM/YbK+zMplO5WWtg7mLXp7mr6/+N+VzjKev9M2QDCCRZqBloxxs'
    b'pWr5AiQwyolSpnrGIPAhYk6wD+pKmKB3B/60HINtpEyOGVkMgHwJpqlmGL2YmQN0z9N7yZQbfpKV4aHm54JrX6j9PjsYaLvL+jpN'
    b'0HvwjNre725BCP/9lqC5N79sEMRGwDDrLBlL1p95Cn7kYbPAj66kHIOqHeSjZ7So0vZ/o1hE/L72BUq/8xrjeItFcBEx+3GzUqmF'
    b'dKxfKs7ovtDlLeLiiLdzMdTC4z01gYDICCrBwwR552J4csGoKGNwgizIms1MP80Ar9sw3BwkwUuvCoUzcT0/E4lCR5Fq3xPRcpu5'
    b'YS74y0MCaTm7oNAIssNTTAu1TTrSosMZfBB9dCo89e4GVN3pQN6dtLHgV3P6hdLBq0e4GwtgQVfW4baxM9zCc2TT3ybps6+UkqXA'
    b'sYm9h0SVSMcyvPx6xf7165Tvrg316l8fKKQhnWwHvaAehDqXHOOlQBHxAul1xtvRtmTqUxXnEo62T7Yx40gkIG0rRYn0Hf4tpD8g'
    b'/o0Vt9Roflq+04aJ+gRdomMcF6i3DxXfKf3f1f1OMbmmDMbShMLoaNBdKrQ+wURIWuoHQar7M59RrczCkgQzxIs4ce5KW8dIT8nW'
    b'icVwNdZeUyion6wPoTHYpd6JKs11gqXTiOwhXoVc9cs8vgJAENcyM91zZe1k7WJl0W+hnhJVyZuXs0UgtS8iTYF6aDW7rFG6/1mG'
    b'iO10hr1ODaknuXkdO/CyNk0o2Q6Xm4M2B2ObrmA+A0idV2vZrl8PLDFvmsufQiRvYB5Dg8YLJRjCWUk9kshgRAucnFqphyOkgV4F'
    b'ULgS9g45g9t++X7XKlsYSiCijPud8Oshu3rMJdWM3KGFw0hzzXU3tf/A7JADPU/+cDraznaffDHQbf6CaHtZIfMsRf8pZ0tfFmCP'
    b'TW8npUEyu/wsG1lZLVCx2krO5HgU5c+9P816qEGwI3gJREj/qcj6Fdv9ZLmSl0msBDcpJi0rrJb5K+lTwmlX9SlgPW0tTIEuoZQD'
    b'h4EXs5wuSMsB4mJbQjlJPPZ9Mqj6s4FNCg7xuipW8lVsYywcfHimWKUIGjO7ey2WOSUCpKZar9fJ+BaxBZA1rTuCzVaDZWBy09Pc'
    b'KBqPiyy4l6/qnMQUVEvAElrBSKbZimf2+OpvHOqLm5HmfQK/SpPhoWOE67DpDcRV1L69b0+X7t3O9e74JQkG1kPIxX1IHYYKzUr3'
    b'EDQkluPnsEvwd9gf6NJRcCzdV0SeDueTgoYNJr7TGetni9SjKPwcjTsYdKd0G+YB9y+2y/3qXOIGmlrI5HQqnFEWrkrA3ZGPoubN'
    b'0a8xTFYHtYEdTgNiDvxia3gZDLg4gXEQTPgP2/zWQCX7lfXKc6Bx3gtJTr4osJwwhLJaMc1wtiIBf6ZarIxI1JUWk8X6klUz+tLb'
    b'g3RfireKCLSAvRH9Q4ELrGDlzhRmOr92NniZg2ghCtG3lNZjSSD4kHfhsU0qHK8AHZq6XjeFaINhOn6PVirAtt7oL9X25JHKcSL/'
    b'BNEERs4n6xwwBu4DOzYqHeWRO7Si6T7Plro9nvfbPL96bG8uNue8qSxD/l88/1F1NJo7E9QIof5gdXVWsKa6RoONjCB18lHJL+ji'
    b'5U//CsYALl+5sYk4HKEcP+WPSBwkUn3j2Mjsiai3l7ezLZFlajMmg2tZnesKM7UW5hu9v+rwJCw1NoeLxIK4VnU/d6G84Ie+Qonn'
    b'9OaKylGeBN2kezIeHoYWlY6di01hCFbDKzH3wGkdWBBLjbg0PtdJwb+ur8xex9OWJQ0v/GrHov3laKznnI3tLB2cB+VpxdBOjp7T'
    b'78LJZ9JiIeiBkmFqJ1qLYTJ7pU29uuamVT+65Ixt8UsYAXdIYhI9InzAYzS/wS87ALC7VOs+ee5y1NCE1CcD9FauZio6sJjWCpTb'
    b'UIJooTAUarWaKgya3PS/AfSZeHstQVJLOROL8U7+3lf/wymc4iO+7fdWHZ8QenBVnvxmwScI2d7sJqGMzGv1kQ2PrjnsGcmoULtn'
    b'ww/UFKKjFwCa2EDCgrAcayXjAX25fgc7qMuQA6pQ4gTQg1iTh/Nsj3ZULhiNA82aBVANUWBug6X4Yv9QjuAolCOard1g529ebWgK'
    b'tX2YdriVSDVOUNtU22vEyff0kcVd4pmgiAMu4JgDQxbnDE3Kqz7RnXj+KNcA/+pBFnGVwqrc9MYdtN8P4HPXzW9OXhULNoP9PFjx'
    b'/3IlgeXFzbZbalrv+jgZaw/gx9H7ZjkKiJgOlPo1A6fc/KtbShfCLDGYTf4x6FHsDWaozX5lSUtutRFoRfmfygcoieMvJL2mPZgz'
    b'4DDRWTF5Od3ZQLMcSF7YnWkDNoDMbuANjzPeM2tGOKi2oVsfWyOxqt2w3hMA6tDAmSxhCzpSQuUMi0JO9JdteUiIgBX06DG7b8WK'
    b'epqgLCg+NuBgi6B3igoIwfeyjEUdz+pbuYWLBsc76Jq/3+/0am+vSd7tBsidjmXi7C9QPL1CK4hmqVxOskh5aX9Ttt2As1wunrDV'
    b'5QvAQUxutNrbYvxf8HfeKkqoRP4JsjFuj7KXO0KAJyMI2ykAxo5fwroSlJCP2GhDlVtS4HE0+7203VKbayCLrFhWjGNSQd+m1cWR'
    b'Lh/ZLbhMNvmLQ6KaNnCeLv5e0m4c5KN9DszNuS5zdubkn3K35Hy4C5HBlMGegEFghE3Yhy+mzuSTFpTlyj0008xnR4w+GlmI3mB5'
    b'vXlZWm2k/iv99lhPGX5IepZxBStFDb8dUP1oBbZzr9iupqBvmESjSnGk0y9H3deHk/NrFWmy8dyvECfI8lbwdC+e2xp1Aa/natZn'
    b'pd/huKXYxSpf1x6JuYUfQxOaPriGJyRzlxb/Ld2OA6kRw1RqoriuqfB8n4q7SC69bpN8giYmaIUGOr6YWeTS2tm6c6+7Igd9pNhp'
    b'fnuaAi5AWG9VHJO64ekaTQ+FT9Ys+t6ElevMg5B1fTlGKeXMDkUaT+gvWQPkTiEisUusgVkCAlmr7PMNrt1ns7dlwFn4QSwIMSIe'
    b'IJKYibfm13wudmUdaCSv1n9VwA2kPkiNu1CRsAJOPhVJRcyoXCz2eFByUpuwoBfozDK5iFRyA6o6J7qhpPH/z24bpd2m99Tw+mqT'
    b'NgtCBj09L66FV9vZtHZXC8HRrH1hcPPU8bbj+foumG6R0XtnUN5wc+6OGe/r0h8IvLb1WrhXo3yCQcY6YJDKNr1v+A+VMYZGxaVC'
    b'wvWl1bUTrXtr+CjIMLftCQTCE6KE8+OQMbGN3ZSak3awWyb/OOr1c3pVhzK4m2yOC3LWuX0+uhNJD6hFpNZq1fLiz8r+Ae0jXPK0'
    b'FOMrB+GMJx8TrfwlbRl8yByaalHLUjpi7iA8JgL8Zoss+oqk59qRI9DyhvoYuIEM6kJSVprmfhfKob73gTa7YKBC3cB1lIw+PKUl'
    b'h1MBh10Yq1X+d8LqUGUxo7rMwnzk28tpGnUjT6r6vPjKoGSSo1ir5j8LH9wr90l+PFkJ99mp07jaVMBIub+E+G4Xx8kEgQYuSlr2'
    b'hqgc7xcZFSl7+MUMqR1s1/91iy1xT+8rfmfPXM1ZpIUsuK9PEuUhPAuiir388BF1oI85GUuU0ywNnJhykdFHOa9KzjaX+bm0hIwy'
    b'ZN3yu684QIfynJeuo7lkWQgTYlZMCS7Z5ls5tP27jsxrYeFI3Qvl8x2WK9HUj8uZigFKjqd5FsDCiWCd9V2U3S6cU4e9l7ZZ8tyt'
    b'xk5fH0UQ+9iHNuBlMlX2W3GdaU+cTIw4BDueacPFacatV6yjphS6OrwUqhoREBBXMHr61RkjyLmc00tuVo9mB+glGuIVE4d8n8ld'
    b'HIlkpGPPriaW7WNqTQPF+ezmBODIQhIeDGWn6VvvuVViNG9hQOlYmpc1wgTEcppjjaRoqGsVu5oVL4mXGkQIJXUWb0Q0cBglu2Jw'
    b'jxWar9ku6cXMBefPOTzmb9PZfFC6ksg45Iqv6in+su2H86lC614FkLk9YZTKdGjWlX88vvZLZmzubtFsRLRbzn51d9OzV/E3J22x'
    b'NWhH9wdCTTPNFe33tdu3f2D1cXYU4lly/V5g+Xzq22yg7pnWlBv9DLcfXhUwaW5giAN6nKeHb3ki8fFxG2Nbol7W+NpXWljgKIUh'
    b'UDeTmWDv3cNix8kD1ziQW2ksvHySxV8j0Mtb52ejusgFFwzhfdCHglXwOw7FMh0w5m/e+yFbh4h1XNWDgG95/dq/6saPMEc9xSAq'
    b'bRz/XFCNZNV0txvpdjHx6g14qLQJyumAteQZwZlFRc+WpvmV+9nGTlkqZNcbcrYsULcTw859gHULMZBp19RZLB7/EzKpcCFZomMD'
    b'oafJKNSqhj6g0SY23nAwRn9ocImgknQGID6vEeYeoiF10R3jn9l3I4BgXw4H/nmvmz6hMP1HS13pbKfraAL7MfqKXU5UoKrozZkc'
    b'yCIUDHzEkxVI8cqCryZZgv6LcCHmPGoOAXeLod+z3i7Y2GHWxGGVxjEWqTKj3I7lY97qGkNmsqzUT0wl1KET0tPgLMn+IlAtXKNh'
    b'ImV+D59yyMLmLIviSWuWxRUB/i6LFnYEk6ZlOPzfDkHi/SYG6aAFfQ/821qVOVE+krK/6DPsRhg0Fvara5LhZu/TXHjazdxespVW'
    b'L/S220mAo7c35M/KLmZoN+pyLacMCy70gXuoYt+uQUVaBqWd9+uMnzp/D6wS/ZUjwFRmHm0zdXfThDF0xeRSK10RLIBGWvRQDTns'
    b'lGnNmk5vA9iX8VDlKqMP2073uZMIzOE0Ag5IZnRj1Bammr7fS98i7ZvZjosKs3awQ67rCjhi3j/fpkePHyf6G2yXhOWdt2SdGUCl'
    b'uJMeuxLkkx8zbJjQ+7FILHWu9mt40pcklutnuGgcHPFMRa+EPifsKqntm3sZI7jabzZTg+oS4GLufcyrCLxpU1LQXWsa5Z96bW7A'
    b'cEpaT4n9N48AVsxr8ClpzG+XCt1qLcbrohHjdqk6K1r1L+5E/F8coc2OHE45+b/5xU1SvEti73VtMQ4qLqJNdDYzNv4pAq9rE6dN'
    b'VDm3G3AvNH5kclmLh01jiBlysKnxOpoB1qMk73rA9GxgYUvfK38sOmne5lo7w8aqOXq0ZSMQsB30FrUVDMA6VSmzxF21ZgPs/fT1'
    b'H4kvUKpk8jDQwwlDkoEHdi+DYyPKTRMJ2JYpaY/7NmzSwcbxcWHO8XAk9s+RHRkXszMlCmYci2X9TqPZm9g+1CQDzqZGAIlDAsH9'
    b'7oA255x8PBha+Al5WECOZVHT3WHHMhsjByfLYH+wtOeavLV77XsCDwStc4nRZ1wijntLtlQTdG6UU6xhNEnTChKbiIzFE0X+pbT3'
    b'5nQuOH9FBiLzm4klgeSaYHDcfT2AEFEMI18j/QE9qgI7GPPZdiEXBlb5G+bWGe7fPonnwUq4cWmcD4ZvzgB2Ovh5QF2CRM6p2ML/'
    b'MxF9+xuwGcyLemveBdBbx5lIl6hXTzpvt7dzUt3U7PPa+kZHU1wrQqtM2PkoC0vzwIDuKSm0cYz/ulkPPAkrXjhPlN5TVqGI4CTR'
    b'2OtkwVuTDR9SiOMqKrj6q4iowXGk50QpMHrqo7Ap/teHeH6vlEeoFpFkKhD8UP+tOVrq8CXdvITQZLftBRg1yjMAZa1xAHn00W4X'
    b'oV5GapU1+6/PFGljD1YNvJ8gLQ5vic1848n70Aoa3r5ntYm91YgNQ8fqqOJb/yMCBtvRTvVCiV+BkormcsBLnOLIQWgixjUnra3p'
    b'0GWrHzJADXfsoNYJ9EI3pDRUHjKmymBDZV/TeiF5ml9o99UMxBdVgOONM+LNVXmo0NjT3wjxLK3ubefrzcNdHKSseAkalHqkVmRi'
    b'gA1diCHAMiZIVtQZF9yhjJJNgAI2RMWf/zz1Ic++stnw36wYJyQuJTOeP8b/n1yrOIIy88uS5TO1cWFzDBrf6w1B2lNmgkN+e1Q+'
    b'CsC+wuIeLNWEB8tCHBr5IFQTXGoK1P8U2d7stPLThQxMiptc6StqBkPg4E/6ME2t2JUuHHfrQlQWm6PPxjsQ4SSBlLHtlxwI76Ai'
    b'fucfmEFbjh622wEJo3WnPAftn4Oxicf3sE6lWW7U36Pr/jipxJTGNoNv2Z3tx2pVTqzQY/qCjv8r0sIq3ZZJPQr1YHRYgaYINw3p'
    b'Oi4qCwzuXWZ/JkmxhV7sUp/bieHgNenej2Z9GwhYr5xyO1gpL5sLfM+Pf0UbDMD3LVxZfuAzlyIkkUEXI7i3R+hkXvt+ETEeZxMx'
    b'MxNIRvF0HDFYFtVREKGQ0VcEx2tnHdbOmUveYIkDRSc9YgJ9hZ/fhXyZ+72/XgsrpiKEiKRg8vgVtoHmvTxRzcgAwb7Y20YhaoQh'
    b'yII9Cxim5il5q7GQsI2/0mPdHzW28iWvZLnWVRevk+46ZJf4DTaCLVw9wAtV7fXBBbW3W0/IK2H2k/0VOdXOz6IcXJXAD5lb1oFi'
    b'24C+k3iRLuV1U/TNbL6LrY5jacWAjT6N4wg2BTwzV+pDxKYuSlVLnFN8D8u/4WYkW4OgqKMWvNZYTu16VvrpUjtnBo+3xLH8m7kt'
    b'Mk/A26oQvfR/HeD6nuo6MdVfZWNiA6kEVlfXgM9Sld0ZWICq+w6kQphsviDcfEVKkIovp7575ornbfvhrcP0ub50yzQLJ7lXfRU+'
    b'QQ5k50ckufobpCTzQPRKQzlukl9PQy58ViNebmL2dNsY/EGb8cvV1p81DFQ9fEEoO2LcMb8WF2Uhx3R6ML+1x21xsNACB7nBFkGC'
    b'aUBiD8gt5ACjBNG1R8BB1S7GpBpkllBlWGJ9OsXFg/5rmbx4WUqzQnfZnmBowBwYwTqBwX4CRTU2CnGhJCxpqiYowqPCRxcqjyPe'
    b'/wLvz4K33dlGBUWikRb0ck81FH5wsUUuYtL5aXKaVPNh3UDY+qLVOQZcyeQKEoNzyxvBE8WmbdkcdssZquXhyHCpjWxSr+h3QSAN'
    b'GKntZSp6GutaOPrIYaNbHZ8NAawleftgZQJPV31X0JssWEFZiOMrcg5famcP6YnfzlRl1SYFxqBet9iaYvT5dQ/gES4HyAdTzvKm'
    b'55BpjZ9AnypeExHOo7WQKJlreLqCKXYsuqlM9qqhdhYsYWwtJMgxKpCGpnRQ/Q2Lwm5uCg/4xKri5Zn2+9pg86lFd7oSGRgGSctT'
    b'/hX3eDGuf8hsJg2+Utw5U8lPKodZhd4MYu0PtkjjG879GS896q6uMCXH7Sg6I7NRjOs45W7S2tScWlmXYYrB6/9/mDSj7aiPk6TZ'
    b'QspJuz7MAvq5hTQOfkmql7wjf8Uls5FwD3Qht54aTX4U8YioauByUmJxnHI4V1UMUG5HJXjk1ylleSuvQtn/83/w1OzgNBMWFB/1'
    b'zsFO4F7wg3HG4+WZw58X74l7bsFj0u6s9xrqAuPT2weyzBAQyp9l2lKgWtIbWXZfNUQwzjLrqVsOpmjWS8y0EzOusljlWUU8MDwK'
    b'1EvbUjLAv16/IhKyGxibsjSYU+Tqjt+7e7pzzQujMhrb8Mx/q2F92TogGrAcfQcQAg7jSZmBeb/iKdGSZZ+ctpTR1s1wy4IRZCgL'
    b'NCdqNtXGKoHFSDNJ5Sqwm1t2bJsALcMFS+zmh+YY0eFEUMo0HeRQbXEMzGVmDtHUrStF+ZtI0I2UxK1Rau0nNhrbDgSW3A6Sp7WH'
    b'W01sJZL7T8moAid/2C4BNtq72HSpgaZwK5CzaGGZGqPQgKBD2ab5glhtPOzKOxbGXc6rhbjJsCH5R6SDpaDbbedbcJ7Yh5QSJ20x'
    b'ncpgpX6IC6BHIvFYHqpiaxrd6Xcj+NCH2or0uyGvFPydT54nD7m146oHcxAKtSl9Jm7IKJq1S8AhMJQxffxD9DErUS0r0avSppVr'
    b'RS335kk8j9iAVTnUmhCANETfi5W/sJojMsJEVOnnbSGL5BQjZytVpq9Hz0ih0mYgSSwYxcLAn4+4fo90hX3B/B45IvZl1hOf10Ut'
    b'sUCdRIBSP44K/cBI8rMKqOw+QBR+MAhRA0G01fhNACZ/D7e6xjn7iAPHXSgRNnj5mK2HdBD7kJfRMKdEezRdVg5KsdGy6j6evNaa'
    b'IIk8KPc+c9lneBl6wpor7d3+f0phuRdkw6yFkvj0Z3FQRTJPjyx92enLikNQtnTkP6lJZihZsTlohXOo8K/I297P2SeWUUp7VLEg'
    b'D5ITWEH6zJecAnzO0aI+8WPtYveRtl46vYMEVD1sCeiYHozzT0+feolK5qM1VwmXIq7eS2ivCJEvfm8cO6amo7m5/hPmmYRfvyJr'
    b'bCnoOZiQUQ9LSRi2nfLJreoCGv/HOxpAaxrM6Zfu1wVYDXHE2RLXzGX1cn21LvEdZB3p2Cx8UFtNeT3Jq/Y05kvScWpJJfL9Ev6D'
    b'p0YNT4GG4WWqOrBmBqv4i4rcsa/kExhENSYM3UBIz+AR40rjKJwocTEVe+cHPEthd+xX6tQOAPvalQajxLxFQ0hGAFzAcxFGmkZ7'
    b'zdQdGd/2xVVOR9k0IaUAMe/JRo5ukNzEwX7Vsxcvjb/9fyI026bCCJpmasz3ak1b3eC6QygaUFVHe7SJVNDKs84/vcjFcU9VOVDp'
    b'jg8zY8ohd2kM01OQUFQyc9LM0hgRdZsAZ6O2G39H5aTX7uvBQH6Ks24WvLEWKh8jHRmSTSugAv1BgIC78xTUiEorazP0ydkq4dAT'
    b'kOjcxrB0lNgHxs41dfLI6FjVhMm80A3oWujuFQbgQTPrwIpArB8VUE1EhoNwl1ulDKKLl2DjN4ioqF6osg4wsvPe3VhGsyO33ZkZ'
    b'DkIZ1mnStH0vIL8C0ehK2ZLbwkFB0bxsXHH4mqwdKwELJ34KUjNtUOPdvIa8PmS8bYQiYWj7ZalncNQy1yu+7WvFalLacoRiJYnE'
    b'CRxS6gRr5dMFz8LERwQv4o2Mg3qZIIObhFDy0KOVWn8MCTgnOdw//kvCyXf0WDfTdqpy81RXYS6HcB1FvqC6hBZpGrJZws3i0bmB'
    b'GYM/biaVb0Uv0bnOdn/ePeHwum22PZO+4EyQjz77oHWsNUxcqIzFar10iQPzdcQJRP3o6DcyWK1d00+Yi5l0nIN8HoyDrNvTGwaf'
    b'dHPoDF7NcSfq4YmLhIRGUIebsOo8kUDKRJXbr/HLcbQgWqEsHD4HmFcvE5W4iSCL8bhkwFJitpj8HOSva2XrfnAomNl9LYW6AKHm'
    b'Mhas02WM7uXB75sJMDqUP5PpkuOgJqVRP/RH3tcYwpKQEBqel6x/iCcSB0J7QrNBXmGC53x3L2m7whtJap5w4f9rAmGjDDp/ixxg'
    b'DtzrlfDzwn3CRClVMADo8brLkZLgBqkdGg9/YbSDqq9WiLCk5uY8MCqB+Iemb8jDrYfSTY8MddKEUh/ERfeRRzn3oLZQu4vOr23X'
    b'IeqG42cy0hWBNnkeU6d5kGL3G1cOypJ2ZTouhQrKBifw/NRF/CgmE4qHEXbOLrFOv5B/jsXnwhH4HOOhYAqWuNlDW6Srz1MM6N+3'
    b'rh6E/y9ryLyUnYD/4VgTx1fiUPba+yYC5XTbpc7xeKYzyWjwGjOq8XMy6/YI4q2sNr75bYBe3R9atcARO78q2dXBQ1WTZnv8dlpj'
    b'm920xvtwSVpi2p/7jfUVxzQxO/+5suMqkG7j2Rt/G/Dpii6rT7nlNCgDLglvCUaXQmzKae/47hK+Uhdg7reIIGmq58l+mohPpcH3'
    b'0eljLP0Dhz4xpjUbxV6Bp04rBfI1g2deoyW/VR8pZWH+wR+MKW1yJnItunjUOgk6aUDPDJkz9sQ34zgm4ew2dzRKtWLpC87v+I5G'
    b'RmmVqIuAQpimK4Q1SkSu2I+othyUKWgWtTsgEeuWKSXpDUv+/hkrIc0ZOiL5uj11Npc/6et4zE57sV4nK3Xlx+hX3hHTLkXCDWi9'
    b'XkLfhUrP5xLrCtg6FepJ3D4Mk6r1nZnJduXyBsm1HK5I4FFQ1+kdJeYbsJrkQF6FEkLEsSqadthq8QvSMSTaQVjFn4isJmjD/nqI'
    b'VOvKW0H1IE+4N9p1nwFFTPGhG78hBfbsGQ6w52pCoWM4AM4YwaDWKTMbbGwKSIlVe31TWml3pHm8zpov5e4uM0y5KBn+vKqRuYzz'
    b'EIvXm0+1gsehGjqihO/JAVxlSQ8JZF3XzUwlU67kjKqKkHmbUfy4HgWDPN5xw+PVIKbDdx5UiaF8/3N0EIqEm1lJqAQgwbABKL+1'
    b'DmUribkjFjZESuOkClRf+Jy2QWUmMMvlCRpuTrdq8k5BxybsNkN5lXXqf3htKm9NUhgTji6O9JeC53EeLo9XOWy8vsSaRxm6QoJQ'
    b'bOa+hOlD0bMVfHIo9/IH1S7tVzKqTDagtBWlEFvYOp3D0r40p01frVyPtjc4Q8Q81MJUJsqSzC2PAn3UvnHU4TzSb+DteTBBnqkZ'
    b'2p0rKSEU/6lGtL2CqWYF/H93yITlvnWah7xHpuyP7d0G5UNcoJryW6NYMq4vD93RkqQqT/QpLd4Vd5u9XAuY4Uy6ck+drMVUZ/RS'
    b'2vdzytw0oN7zZqZhfLxp4lU1mtgOS21GYsmSt4XNsXhMsXqLqfEWdqkPDRcMHwFHZvgHHl+pGDljxkBGkpmbk3RLr3k7Ky5tPkBz'
    b'UDLjhWMnbou91N+tzVHtRXpdpJf/YNI9eUOm7dh+Dpicx3zubs+nYMM+ejMTXNw88ONznzfVZP163FUawvhWE2jHNiAU8rap7dEc'
    b'ar4orZJJDkXHKEXmENRJn3qv4UPg8K0Usz3HZt8+9O620faS+1idz+75Qp8jnhzov3SYFeE2Jtnqb27Yl4e4v6HbpK+ZeQitEf9O'
    b'dtJ0zI4PX6IRym5YP3YM39kZDs9aeys9zJB/DoiXWAnouG2+xnwNYLewLOwX4tIUvo/UvLw5n02A3AgzyMJDY+ROgoJYrcgfJRTU'
    b'cDcBZhGHen2wrgVALPKHdYa6YeOH/RvzEAUHyMbZ93VGFUraZPplHyoyeEe3iuF4iN3RPjFFxcDyDuiViI+kIGwqsNKKeikwDymb'
    b'GDsfmY6EMuN03fElXyrpDSeBa461Yg03YGwL2k82expbxx/MiaNmWWzhO3NQEt7KYT6LoG6KaTebYobaOfA+/lilq7zXiT25YXak'
    b'm+Gl1bA7NTtDmG2vZ6f0O8gYoPB/sGaETTCFrqbfeXhHF2tfF9gTEKq9DdWUhVlJ7Mz7Mijy61CmfPD7YCKgxgXFb+gWaiPDW/tO'
    b'CwjvFJoonYg0Ax8FD1Hut/JirjGbaAYqWVT2PacpTogNtwa8mydU5tw1L1AGxXfcW0dDmEY+/a4hAai4mRRgDIyUUoB05Ch4fFvI'
    b'SxRm22WzT3wD5gzEMzq4qOixgZ0Jx2RCPLnBo85+UDmgExtZaEpKg9h2ZQu4bTbLOTri/0rx+r4ifnp42LgeSJb2BnbTfVAifNl8'
    b'p4ZX2ngj0p+/i7uxn1ku27fXZB6aFFqLCxyi8oGRL26GO+P4Ew4+FgRVdb8Joz2FlSlvxuAydj01mTvTXcIdsEDWZJsm6TaYU3Cc'
    b'tqTde81WFZ9n7b1ysQTCrksC7VcBzJ2lBRIlJUH8ycWgETIcDcQ/dM31DWfQHLYTLmjQTa4tTgldirVblEr6Sgx1zl3pqOsiI4ap'
    b'CExRmjXqRuZKTfyxX19R/EpST2gtQBavMJ7hlmR48pXVXuL5GRzjQhrNou+DS8x3p6Bkq2MRi/VCfQa2IM4aW6TQ9XwemGQgn7SY'
    b'pUO/6KbA9yO8Uc7P/mcp9ciGSqtfBX46Ymh+xNrBh0UxkuK8BEl/0AObncn1T6np5f/YQzZFCp1lI+iSGOsw/H16uSpVyQp9pkEz'
    b'i9vri5UtP9WhbSxvqI4NTxqntMbsyjYVOKP58/W4U4upIFWkeZBS326H2uaknXqnppjtW6Ekzli07PTqNwCouGNb/sS/2Z59pXP1'
    b'OXf9xi8Q7F4t02fXs1OvFkz/bPwso18HWvgFpkZxPVpSn1ByUZwiEELVCT7uaKS0c+92dDvedqqS6BFsyyPs3hHqACmOjWsDhyQX'
    b'qcoEyBGSbo7XXFxnXRIK6gVyG42MIYbQOKMS0mlYHsXXKAsrEoajB8SCRtxItDMFpYNKLS5goeZD7VmaKD8GBE9gM/Qkj0iuYgMm'
    b'nd6odhlPC97T5MU9GNj92DRSr5JAy+C2OfuW5dhqvQ77pR3XuklRho4pgBbX/CmkfzqJKQJwxb5s6I8eA2KZxhYDlTJDbRB4qGuX'
    b'CQv54WzVly6XQIPxOvdREeDDB6deSD1LaAICkh4FPs1iMUYYF2tv6xJIU07xChDawHh43rCCPifMTya1yxlGyOZlJnNgrEW1ArUt'
    b'P8jpRRsD0qO21wxEZQQrXwp9zd/aC7TwjWGW0PqcmLMoogrAz13lDJxRp5q65vF3Am0okqxGb6Odi86O2MkVqGXZEirFgiJxkpCd'
    b'LaNMgTqvxPQ0smJwHdBBZjjG30PKxB+CO37Xih90sJM2qaZaOnlqK0KVsb48hqwJ1h1NwsPZBziWjN04uFPgGJDXtxUCI7m+HLQM'
    b'e8qm08jN0bNgQoPt1gHkntCnigp1KQoZRiwhvo933eaKjrfh7aAc04YJS4836HHmxCAJReeTNBWze7G2wG24R/Ewz0d5VU55iHBR'
    b'S9V3YXaFGcfu8QeifkBUKwpbjmkuE9e/+I1tyP4WkHpTj4meqtTTZmsYAtA0+yXzJY2tYGbJ0ff7DSI47eWamEbPO3qSNbOHoxTL'
    b'DaMBn/T0aZO7TPQQ9kUKyVzA23DxtMqAKggAxGs6x3S3OkI+jiDXXKKLhNZg6na9aGk0g2GlAkH9M9o2nATcY8PaaRDrXsp007ps'
    b'ERYLRDv+Ratbxk0rrIdJH5oFXr5sVCqF97qMb5biB1t/OHUYwWd9f15WP77kth/WWsuT5gKCO37RQmjuZyLoIXGfnynthrYFtTOp'
    b'PBeKeTXgeiSSv5grkHAJlUd1N56lzX+6YYRqRZ2sdtc6hdDUdVOF+WBriQTNv3c+fFjM9IBJB35ARPJv58dF6ATSGotYYEjXAlOK'
    b'ANQzVam5lGoYZr3EfU3GrTMrmLa58xFJbQyPWOD6qxXGeSwrR27ncGpgBIiJaWDYnmxAETgCxJJJZh/n0+oJ+cC6tKNbtOGNY56m'
    b'qBP8TnTm5OOO/jAIYJzzHgJs8TKA8hLT2HUxrXjpVuNNecb+JxgpSpw96Qg0SqzZRO9tZeuzYcQ0WA/LLefLi4KMIBDWEQFY1HAt'
    b'LaRkiOSIACXnaFcSrTfGPyDTss7w0Vf7byAjF8iKaue6E8J4XKr/6Rb9fOEg46mKmafuTOGgHH2KJ8gi4XXzoOurpmfa5HkDS3Pn'
    b'm28PeY9gHrFvmDi8yJagwpFTaBm/x0k59i1iOHN/H9DGWYixip5T5mHb73YyHvnGIl7WZfZTpKsjmxGgz0qgifazEY/UnWPaRAMt'
    b'tF47eBG9V58CEiooKGAtyzxBQiAOV94m7KU7iEpNay/XyIIi84ZelbXzHohAwqG2jMaKSdXZbRGJIDI4oWmCjIBAmlLx9xIQ5QGj'
    b'qR0dxKJB/KPH0fuj9S2FugZMnFDpK1EkV8hj3QpYfnQSa/hzPyGoPHxYo55QxGaLmQiM3r5ZhSNuSOgGDZt2va5Hm+jXKxBtbhgR'
    b'rgRSdfHJ80SJgeYiEGdo5vo8fQkqT6THCCelOqL0MqhBzVJ7bGgpPonbp3FX04HNDjofZ1SzZdXDmvaT5oHfOg/N+cfv2Ghu1uOz'
    b'YNrUpWMLZvCVIFMjyocVFwph6kFTzBxLKjsX8N1pbwXXc8MdXV2OI+StfRaMOMl1GjrPyD8R9iaPmESlWFxaExZ6I9+XzD+QSOFe'
    b'3YcbgGVapPEZhdFULOX8Gd+2KN/2g5K5c4JgkYs7m8mvyBWV9isH7duEYdvW04pXM9dzsUACJGnacGp+nZV8mzNbUaQY8Ksx3Z7X'
    b'BpeDow0x2T4pZZeKnwOINSrzCAOJjVLmvN9cOAA+n0Xjdsg5B2Zjs841HWRfEvIQIYXNhLLHKN8mYF/v7WkuIWhph8N8Bq8fTQq4'
    b'zYFzsHRAxM8nNnC4wvAxc5JJ45u6CMJASUaMrIu9hkxPwGsrMzvJtZqAONLHthBUVuFhLGu2u8397tBrA4zAcd4sTfWjUoU5UOHL'
    b'ZMiVQxNxUg4qTjUgDtgwxRqsm07uFLgxWMWhr5VUwK+x7338owBkKtEIz1yilLvdWrNoTqZWXsFKtb0ig3HtAzsjzFrGQOXimnNx'
    b'6EivDtxRnc8DKR87x8mRigLdg4wzTT/89grT8woit7+/73yl6Uu6RIeKDnRvuL3EfZlKPQ1YlwOLu9asW3be9g/OEoGeaHnXqmGg'
    b'gHGMkVCnWlAyvdAiIdLx905cZVf3mIYv9aje+9sXBXrRxwKXdcTS6/ASPY04L4WCPRjDQ6r+umyt5vqj3wfCs95SFFotkqxdmfAZ'
    b'Bh3+uL/Bp1TUl1fr2yFkzMZrBXTpOPUsPnD8uCfjcDP1Y2kpYzITzmftgEr5KssXHQCbOKaMtqeenWnzvGmMX0PpeWi+7alnuz7M'
    b'x1Cj9Xa7WwRgvDjYdrlYByQXdZdI704DzQswOQMoXZBVoFucs/RwI0KgmMLEhwunuMFFXWaCzyOwfIi4VsDYXJQeIzgH0CP9vmZN'
    b'crdICoLI2ZkIQet/GH4BHs69XsUlZDTNgUVGBKblwYuWJ8NGN8oyYdx1vJQVol9X5Od5CoYBppxay5rDMQA3DJyH7/HAIXt00PU2'
    b'jaKzoIbqnY1ThWYm42V9Wmtc2B79OzTSy2S3kMfbhnhyk5QoOd+9p+LI77HyXFQc2gisMuU6RAgMT52EY6vbvfwABMdUcDB/xNXq'
    b'YqI0Mr4poEhLHgDJ0hwTbbsGIgHGRWhPysRmNkPj5JABvUD5AUdiLl6Gd9+QW1EFgPC9RbDNMjQDXtDr2+PHe/IzZNlWoZ5el+h5'
    b'ik51DJkckX3lgiqVus2y+yN4KwzbqpB2ShBgzIgX4Jwkn7IHPZ9pDi/HQwTPHKY8CdJxnJNO4daKGq575u9Bw+cmP3ysHRweGfyT'
    b'Ff9bEkPGIlmxYK2BHjA9QbkGrVm+IST0oQytKvX4JSzA9MIcwTQNagbXqKxhKbNyzRujeRkDv0CjlLXzNRn/q+HWVWpadydEjgfr'
    b'o6Y9vU2DEOwJuxmAA4DfMwYOcYtnTJRStlwJjWoUzpoQzX0Pb6bEUKvcMwIOUn+Kw/mhH1r1rwSyzCXYjT5bKcB16UxywSvLvhs8'
    b'sQVZRiQNbUOCF1LwcSsKPulnhk7JfLPgYhMGByw8c/IGtnU94/HrFSbS4NLxt5X+uWG19QgXhG9h6j83JB4IxCbYPE9z5nXjQYIa'
    b'63rPL0aEf325HkL40WTf9nMqsxUtjnsGe+oa1Xvc5ZeVIcGDfqfn/r1agnOL2dCmGYjEMW7dT07/ZKuG/CUh7m6mLb0/AfiYn0sc'
    b'PhlLSM7Lp+17uTyJU5EcdTtLy8rp3a0hOD/f5iUL532prZ2IhnoBirGmlDCUcLZeTR/lGhawLCnHw64l0tKiCAYQf+XLpTsIF+1d'
    b'P4xrj5AmBjZdKzu+JshgiZ3Edubv4rxaz7/cj07LDN4Hi526Xx744ihugMeBWc3VKJvA1gVSGnVf/khQboabHBbtqahfn8p/WTx4'
    b'Hfts2Ke4KUONEVWpM4DDnByIwhjvlYanfZqBdgmhwOjy65XDq8LqSRDvGY/8/gbcIg55/DtDrSjs60k9/08d/QNLMkK3misEVMw5'
    b'JBSv9vVNSLzfrdgUOlUseqdUcbjG1QvPEGaIsbbT4YQkklEcIvKyXvL5ADgx1k8v5zIb9gqIw/JMIxHhSmV1kI3iRQViSpHCJhX8'
    b'Il7/mqLmtGmxsAbUqbuODfS/x1MGQuXKD9tdT+emHsiXZyS9OFvnC8ngOcv38ooLB8dB4Ll2899H7HR7Mn4gzS+8csUm3BYRQLcN'
    b'hikWc5hz5Y/Y69l9E2ED9OU8EDe/pJaDToRFjq++XpKVIFWchBT3ZkwJfsxtEGeDrY4I35jP1aOcHAQTCuAelFdq0Z9Ew1vufBEz'
    b'RkCERPEpdGpehL9QYazXVTlqctJQJFXf+GuZ+QcHa4F+rXfsT5gpi5Wj1o5kA+VzI/+BzIhRhF5HFa1ccExnYSAp9BlGhohBrrZa'
    b'poRpsH6RUL7HzXzhwByt66cTOwwGyukJkc/CYYkhYsH4BdwxIPWZw/lhbG4AwP78WSQ1+K/VlghqurVEtEko4ylLL7uNwSaluyAQ'
    b'AUa36qh+PsLs1QMoA5KDl0pIr9VUsh8urgdXepKwGuSWqjwmrfaHJiPPqtFQ8nZO90ZgRAahOKjDZ8TycOSc7lT2jZMd+IHpmeZo'
    b'2SRwX1KTlg5X3huEb9SqornKhisVzMlVbs7YgQ9RwSMdjSCs1YHPBR1eYAYztELbfrQordOxqhigPa9mzUq9oMO9CNBaXirHWbur'
    b'2m9xTitsulWgDmuk2JBfTBQxNBFBxNxLMm7AoXGblpZ5ISs2W5cQYxR+W7tGJUJraACcm6KKXiv4m/rr0g56Lbw0JOPnjn+RaZla'
    b'K8P0nSnlQCxctpTgONL/l69xj2pjd0Nrm2NYeg4Gx1MPefbHmjgGiE5gTOKbquqirl2X3LIaiHmQ1ocV1F44N97ydcfppIzl8rQB'
    b'8JjUO5i2/6gzR1cdqHUWuctVFhT2wTZo5ccLSObhWvQEQqoy83/guCkDxwnPZGhclQtAzkH4Qk3IMaesLdjrdbzjQi0PIoOQSQda'
    b'lC4GT4pZsogN20TiKvr2ilguo9WrfWuNxSENegaIRCj6hgYD01A40mszh2C//eUdL4weITpaEmpNIwdr/KAJPqUy8R4GX33B95a7'
    b'B2DokGikaITZTRYUH43OaS1U+uWh6nEA3aOvGaMKh1CTwqR3JOq6dUac9d+gtZig9ldZmrrr33GUp8lsuwpmYTE14WuIT5IVbZ8x'
    b'cPf2YDpQXFPL4BU86Lmg93ruYLdqPg6utJ2gJpVxmncTYCjojJYorZnimNgGucuSpZMAyhtCBHK9QMW5/kUe6cTmp2+4yycz8ilg'
    b'GA5R6gnIwizWY77XAjR3/8VQWj9Dt4OAd8c10EnblR2EHSawPrA5uG1umm1xzF7sA93pqXwwyM83fh2Ux3CmfawyyCUvh/66mPdP'
    b'8g++hLG0Ih1JAVgGE7ZYSWyyypcUqfjhjQpWzh1aInhPowqNivV+a6gRois5n4FfP0bugHj1evIa9THfd0xDTClv+LsHw+0jhag2'
    b'LeqRWq5EyGKxAo6nwkQsOyBITWyIvJjfnivKTuxO68AA+Bkx5vBt8IXQiULETp3eMNYmfC8LMrboppuKBXq80sdLwG2smz3+A+HO'
    b'QatQXl6LEH8uZBUNFKz20OauLq2nbBXWHPBWg3blqZDZP8mB1dcCgdRMTPQs7YxIettjpvWqkLkuxtISJzLZUr7zqxnqYW03SLlB'
    b'W2DGGuIMF5eoPGwSkG3aOKfRoUZtOluZGrzL3I7XuL22Bn3DCVA0hJLJxsuRJhBIWC/79vLgYiVj4xdm59hw7qB07Pa7NbDYaneK'
    b'MFOwaUfkfPwbYpuaoU+ev/YZIJ89BF4HXRab1DC6mloXaeeMDk7E6isQXGTrkVapiMtLzn6mo2r1iyUMZo+FJM0usdpQkiDLQXrL'
    b'O6yRmuDB3KXJ02ryHMjjXHbYd3xtEhwpF3P77mFRC5OsP8GJDTPPSt2T43Chy6tbccvHVWIYqndch6k2jqmGDn1dBnkuXzX64Vai'
    b'o/tXFFYOcqbJsEr0a7gx5igv42eZERt5qN8Io2pucjGhkfmOU53fR8TzNnMsv9xXVnXdJY29Iwnj+mNPW2drGhVMlFXpl+hKm82M'
    b'Y0c3QeOWtlA8cyODnc8FllXZE4obxC5DPNb+ErieiC4fL82CGIQzAAhA4BAGyNJCuOpE/S0PGuKqLEhZERTDlix73qzI5C1jZR2p'
    b'Th6ywWp/umvmWtIxFqnfBFq7ph1BbYapm1OirnH8HrPR+eDdBni5yD+Q67Ai9w1aXEELBN1jLw1wZ0cU8jw//WTBDh9Ggj/a+IGz'
    b'uYJHB2gHwNjy7qVIQlR0JnBza6/UtQehdoVXQQj7IBC3DfWsjeLVpM/EteMfWShmWxFZZ38xvAvv45JGht0TflK7MkqULuWBVHak'
    b'BmQwNfMhld0spnTSee5hTUex7R+9xH758QWaDlW8qf0WihwLU7+V7ZQTZFdpUzzzvyNQh/C3/NNMLVCH3CspKt/RmlXn9tfRvwQ2'
    b'fFFNqjgKR8qwZ6I+xkD6sc1iDAd29dXZXBajmwUhiaJZnWpdADPVgXZMmFbbFenYW/YRxctlrvqueehA75ZWMV0zm4dGfEh0BDt7'
    b'WzcK9kUJopZnXLgxqNS400EtbiWP7E4NXqvEa574QDGud7oN6IWrwC2OmXzTq33cR1R1ennUFlbpdVsZPM3bzH66MV+p7BegCtKh'
    b'+JDmMaUng3P1U5ipeX4BC+nG0EvwlVbPYNX1bgfTDTAUQKLgrcErwBi8V4q91bBLGp8ZDU7RkESS8R/Pvi2Oe8fo4WbgfkhWARA0'
    b'edQ8lZzBUrENNzDNvinW0e4cTLjElpPgJeDpM+y4taDIq/ckAYSI8W5Nz5V8BMJFkXhe8AUu0FgXDc5/b4dpjQpUO6YJzSPqAH3L'
    b'lzyBUixh/I136iYC5LBcmrkuoLqjlk0YScHN60h/niQfa6y2QoEAvt8OI4YpABS7fqG1/rpgbSVESh8mg6DF/sj2kSNscCRP9Bu4'
    b'tTSwjYFgqczc4uMCW94HnzPosHFvRw3wGna/19ydwh9e5v815aeHKGIJpMa5nbrsA0bMmlpvZLWBs1ER0AIpL4koNpGDB0ghsxcY'
    b'9V16YKXQbZiW0XjFPqpGUdVri59O/Jg3dbBMw993U849c+IpPjVD7sfWrpNAC99VMogvLLThFl20WeToGXZhfEs3MONNQukWpSO1'
    b'Limmb53g8lFSNw/MHdl+/B7KQ76qmywd+GG/bpqyPYgyklH0VJW5E8+GzD3DRwL7ldFwx5hgjU40rTTdXLsUuFIL0JxfJ86jWS2N'
    b'E/h30juOYSzBp1C3PCEYzKMaVmGpLg7HH4IBdzWo+bow4ewPLRFxtuYps78a5kaSWnxIGyevqf7BssfQrSQS8ciTvlFZXWKEd/l9'
    b'PL5nFgHoTcwcAQtWPMNx3HD8JggIBsnFzDL9ZH8rXA2RSQcmQ1Gkx1hhuhVwvLumHROjay3Q/JQl2s9MEqA+5GcynZ4DVWbMZXoK'
    b'FgZSDMeudcZvoThN9P0rYHlRL3jIHi8K7QLe4XRvIH3PAWzAlw/TsHcqwTsOVeCmYExvY91CkB8uzItLeskAjFJQ6RkKxXS3bPyQ'
    b'aZ/PCGYt31H5SKhp/a+qq+KtnLkY45Mnnk8DAMSUjWyQ1P6+WpHoMABGUlw1u6C1gR88vc+gezzCxJ/SgAzN7E5ES2xGVUDN7TNa'
    b'Kh+xHjlUenqi42EYfRTNoHFoFhPPvgaK27YS9PsyP+AjOZsuFtr95ymRkFj+5p38hqGYqkygfUS6VYle6rq5UJxNZJlhpKk9mm8Y'
    b'zebk4s0XGTST1tS6tJsgBeLgST+pBF9F66Wii7FE5Mxk/7arzK2bowEEF0dm+RIabAkT8MZCk4NL7clcoARB/EjkgJZ5iV9JmfHO'
    b'yanOCUXZ/7JVXR6y4cWEHcsE+fziGsYf5JwkBMmZlt+OKXB1yMdguzkOGj8nezdA8qAj1O7BvOsAs1WsDbtWbkA2YQaJcCDoKBh/'
    b'SQn8vPWxdH/IENICMDH6gow/hk2liAjWKIJULMWoS0F0BZVIHUcu4j07wRQa/JQ9FTwwQqmwILzurNjjMoGRvqTcu05B7/joaEVO'
    b'YPvSOWhZ7940mPtc6IepYYGCprdJ8QbPVCfKPdbRyjnWCiAwgVAiwARU09zDic4gQ2ISkIpY4cH65w5d2vVWEvDgsFQFTxQPNMxB'
    b'/thfi3gekT9BSout7AuY9pdbJKQY8cxiE5QVrrjzlOFwJK4+7iTscQlpkFLd1DTFvhxL4M1nz/oNpOJ4f5diVmoCTiDGwgN0JkbJ'
    b'NzBkE3ccM/W6doWG4ukw0s4/X0TZqgvOWyJIyt/49ICI0DVFGxEdI03jGhEFXkV/CV05vmlVOmL8YlYX7aWT/QwLyqV6L8fB1XsA'
    b'N54gYKMkrNbzp+sm6epDblIs9natY1L/GEK9bbyWFhOzt4TR0cI/Vxl6hORTMzAF1CRsmHLKvV07dFhRiWNCgB8D/ZHR7zNjvMim'
    b'QuXIDyKLC647mllAw3Y5KVyoUMX66bIhk3zoqVzkUsBLiIh+c0WyG+9r2vLL0eJiqAov8wxgKeSPrSgKkozjaR3FRRBM6HXlRKca'
    b'Ivzsn65tOaQmvllNFA/FO+Vj86x2cCVFsvozu8WmSOri+s4cIUm8ay0fCGu6iqIpZvQwGBrpra/RJSyiBFB9qQqwWCIFaE8SfG8e'
    b'6wVTJEntsFRR3DjigW4QX0gBiCrvzjQ3jzj/SvR8VNsEcVSBoOQ/fOIlmKwANC6u69yLIKajwqvJrSXuhMLsZCKd+4YfyijtLGcN'
    b'4x0YL9t73U5eW+9bLFhPU8Kqw6kQag2r9ILiUgTgY0j+t41TousHb6oh5im0cr8KeYRSck0Er6S3ZCcE3grxQyAYjKAxp1U73zGQ'
    b'NbwWSIp7DxehCC+Igcr9g7EjFF3xrK/T/WfC0r8vHLlVFNxnhjfr05v8lQ7Ia1mUxbjpD4HeL7G7laEfVxoY4Bes6jWAmOSGa8C1'
    b'UboLikKbZ/awi3eABHG9HhJXsCKASSXJOfvY8EGwif92vA1TYnW6mB3NbXZHFcZhUFaiZwdodf2gZY+MBC7UW1F67AEUhqVCvXhQ'
    b'4Hg6D5E7mz2vSjrU4HwNHwWTQ78a7KU2CYRlfGwFmjvZB3KsXQxILBB7TmtcKam41gm57P9Yl2eZxNjC9OStt930wtffmBYRf8eR'
    b'SWWpalJzil7HsDEjpQ0M2JnffMsjh2i7mhiPjbO8V6DxbC9Q/ozsmH2MI1QyzuxXpYChGzY5tWO15ID6Pqrtwj5uz7pt6W8pEPwy'
    b'x+YuF0e0OdsDLYy4Y+uzd4ZBN5uxwxwnx+71V0lf+1a0tJwjtp+X+ra9PL/oEIxvovySvIz5fInzkk7d5h/kaLJOHJfZ5yslJaxY'
    b'/GXwA1g+2kT2YBMsOer5W4IH5JsOhJBunrisjnaa2wc4bzlNDHpfICAjbuyK6yxxrosiKgKLJAkEEqMuHUWD5TAXQ3ypu2FNU7PD'
    b'CAPxNpuO9kV1+nx3x4mbbcInlqtbcI3uKCfPbqQzd9zpsdXvMn0lvuTRvvx8hekyVGm/ViDl+VJeDeGz+JTv25f6cvYBGIweHtY4'
    b'nu1WJfKx+q2UiK/7dSi1KXqMRBuAFuS7X4w2oxeElQgeZerHlmP+yH3FVREN/7iXyl8K0hUtRHU4dO5bIwM+EuLhA/LWR/O7Odz4'
    b'PCGjHBhp54pBJfIxE7gssahDBxnkVOZOzuo+gEczV3Fba0+SczwzgkOZ6uI5TzIFHb0B5HD3BRfpPM2LdExp3CfXs6Hw0EPRImla'
    b'h+7PVMLISw2dQHYaXBCYDxbtszVFk0LcU3r4GL854RiDiFO14aylI7sJnPUcqw6EOuAMgXPwPB9iYy7U6eUXM+CqVb7zm8XnWPs4'
    b'Mf9UZs/zbP+36CrZESEZvgVMaYw6q9vnv4CJpeXmlQ3YsyTYf1FSUD1+p3mPR9M47bm1LWKITqp1bqGK97aTqgUYVv607EIff/nD'
    b'isUXbcKCpNTpFAPtKGaG55FdeiRYNBx1K9riBxM7XS1r3NxfhLdK4Ct7KXuTUCk2chXry3Pxw5hSC75qBxvBESoIl1660SQKvPkg'
    b'/Ubj7xk6WJO3JsfO8Q9+65dFKunm2nZVE0VIYA9Js/8cYC49aYuAgppyh2bmzWqvtiCC5Hk0DpxxHGzBKzljV1FL2ZkrT8ig2vO7'
    b'VGldQMvbO9KAxoqx28MSIba1HUV/pDAwV2WWEFXbXgxPfJQSBF8lDpryONZU2YHs9m/w4vi8HBn6NeeP0hwf3BMMFwixVamkn+ci'
    b'UeLdjlvXesZPVuAOhQedtXDg2k0c2jMGlDNu3nZW5QjCO/XSjQawkp7naIXY5vz/boNWEVhnmkNRqTf+h0SjKiPfEv8hkq0xCk4e'
    b'xA4GgGmkjmrGBxZtJHk3r4Dqo5b2tktFL2n+ORqahKr0SVEiHRGas7USqEUqoOQUw04eCJSc6k4erReF6VK5SST5PZALihPSIoxe'
    b'IFB64tpaRZGWG+RknqHC9dy1eQvYMPJjkzJGQvkW51Ce/eyP+9lgfvXqY+K9FVwW9TrCNJ5Qn97I86EFx4LwYmZDxKXYjV5fajLF'
    b'EX5/Mzmz/rceGj5oOVRMewAdlZj7o2Yv4GPjQlHG0nPLBOvoz411QumOlHnhEb2BZPDDhI+Fsa+O3uy7GYjbFBsduM1VUstnPNQs'
    b'ArhwOjpyYbPlKYy+H7rnPkK05TUM5zl52I1dfjDC0OnjDt7J6bTXcFQRuo3bP3pmJ2dZBdCrk50xxgQ2Oqp32m7FwLZdnMK0ifE9'
    b'v+Wi2pCTFBWJeQ4+IIKKh1smeIaZww9QvuIsZABecqrxzaJdgZxHYuNEDQ1FPdX4Q8MKlMA05FWAd9Pt1P2IlqvbEsmK3gB7H+k5'
    b'aIoNJDEIGsVR0pBi7JFu0PYIwIfHLyS+0o20wPvNrQHJhQ7jyvNNqggWhRsDcig+ubnziQOGg0PB/RUh4QJ59mvZ0AbDUjyH4nQH'
    b'1dRXZr+pEaTZpsCKDwGNrlkh9LhJa3nU2Xtozg0W9jwfvmtP5N3JphPX0BlLAGNT9hJKxDDULpI8TFhgE3joORsh6IHmGS2OjLU9'
    b'X8WcWw/8SUG7rpdsXTPJL0zVzOGhV7QX5Ih8nlYm0TNI0IymNGzSXttr4gJRXp1+ntNNhGEteu+v8ZheWifj13xwuOQpgS/ADhhm'
    b'MAbAfkBAkrXaX8DMSvmsYlarsI0WVtyB8fRNfZh1EuPnI8dVWkDJwx8p9r+p2pP8dWPb3KaU+QGoHds0RRwfS9NBmyCzntwonxqO'
    b'X2Q+4TIQdd6L3E5892mk6fwsqxBSZ/9W99oouyAMMWxln1bQdmPpiZWrMKb6vWlFxS53BDXLZPKhgQWA6cO9U6LGlkNS5dld4UtI'
    b'W/ooEftLoWLU2N36NnKINv08+Zz+fCnb2c3+SyCutoGOx9X5vAPcAqymjuE5des87ORjwbTOfwYIPOKO9lLCNhcT8FMjgZ9s0S5o'
    b'mv77Hxm4/ujE9BuFzpoMk5BGMBpH+Y9zm7AC3eZYTmfSSNtn4UE13wbDNBDzioKaorSAO7Zhxt5MgO4JgeaLgOytDASIKJvWByrg'
    b'Am+inWtXfuKBS8l0wPXFfnrqFpQVfvuQgo8FOjaRnxd6I048r6pmpGk5+ELJXL22gvaBP+3LWbuNmKV3kYmwMCKxj0Z6K2yYJCZ6'
    b'H9/O93h62o8Lc3Ip4xMVtZTKYDq3MuTPxRnaj6oJcmg1jEg+To0YV4vy+9kzNkn8nr0Nz99eyZimY0xhNA10sSqaJ7q9zojju/ji'
    b'you03JmxBiRjQ+hxIZu+QliMIvtfeL6OIcV+F26wJ17ofTENlCLP11GkhK6R+20sZigugxCRPXnkLFL+Ch6ULo/aR9KaImVDtwc/'
    b'FH/GetaFEun2px8txq37bXe0RZ3wGC5t1i9unyRXqa+hFhoRZ9Dwb1a0SOdPk8nvcxXI+Sr3TcdoSATLMzfQr17I4umdapxahQw+'
    b'h3GbhI4cS3U1j85QjoaSdFV5nR50C2vtOR2yBLcsWdeAle5ERribVu6p+TwNoGqf9VqHNgZH1l1+D77ew6anueyrx2bad+QxJs4i'
    b'zze+3K1Q5Vf8Qcim6acB7fo50bQaMff/D43xKBFy7eXKObqrT+d6GN3y5Zu1DmcnPihq5Gb40nLQPTafpeHZhxLJhOP+QcBsAynh'
    b'UagXFPqg/ClX4718UPbdJO1xx7UEKdkzSODkDjhd6oveEW+ml9+VDjrF8m5H6l0DLlNW/0g29qKlYHUJnhjZfkwQ8xOUO3jIbeKV'
    b'FPYSjrkLHip+MWAHppdXkR0+TvvHlZUIvM6EYBoOz8+ucP/P5mSvEuHsAbfEUNi9g7raJgUQ1R/ZMBDgbHZFA3oJSnz6WBXZwSss'
    b'pp/opt+xNwTrKbFYJ3BYjEGwd+1+I0uPLUzcSbw62oCResX0jK+p2CHX5Y933YykZ4pOsNRym0s5K5ZCbTRdfV+tCM08a1o/0mZ5'
    b'70i/BIomlrMNWpXn9I4i4Ys1mSujLGQqHiHmiGTEt6NPwdj2nad0vHTV1FNeu567EVzWhe/DkTfjW/rEqEgbq/ElS+kcdF6lnNQx'
    b'gAjmnCHt6654EnU4RvvTsccSaZKPExOoWdk/6d6oZmbQ+rubUbsOINW+77eCj1RKmVGSZ1tI3Tc61rsMr5jzvcl0EcZ5ONqDy0fS'
    b'WiUzNGQZQ6PogAWYx40q+sQnV1wLHyuLrfqfond7QoymsKssLaWU6BhMySs4bts05/qEshYk5mxLbRP+wAjmsSiM6JEBprbBijfq'
    b'3e6cEvwgnzTRLGl95xVSejPrYASeF1kMmTqoWIgZh2gp6fSun/9bKboA3ZgMMRfKSzfLSRBmx+chtD+0LMwNFTXl9ixalmF4aWpF'
    b'i0kndc7FmfOuMzcfsiTjexN5W69j8QAD5W9rLlqFfpc1MeZQDi2g+abOfi1nv0dovapeg3Kx+Ng94WHCYXA+FAztdmgxRa1jnLWm'
    b'ksi9nmXP36XK70Xa00NcT7eFLdRHluI5WhEXW1wuNcuaD+AFlJafKr3SU5EF7stkakFg86jz9hJiElP6d712iS207jUEEdEl3dQ3'
    b'3nm8QUhdCCjXNnsvygc/OYaNw685IqeX/feJ/GFjAnd+4QLXpnWlBLkyZ+28KzFW1hgoCpOn1SiyuqMYVUPXYsiymsWWOymcwYSq'
    b'1CMiyRPXjpPjisCtUIpk1OMaRXi8ClagYKOOCc3e5ZRnASTfQzelhOTieSJgBpgYtnKbDuvo9X3XE1KPtWVaiLBzTDdbwRP6bq1Y'
    b'AKtkF8ZXRaveUZicwDtNdqninalitpnpBALf81MiBgIq+durlExZygOp8mEL/uJChdnBx6VRrlWh0kTD6smJ7QtQ/kLpPzieYo7E'
    b'zsDi0WfEOeYQsdqUGijHkaWD6Dwy/OYtiKHLl5CF5Ob2ADSKVIrVXAnhXVdutXRutuUARzBfOXi76ehyst3wFKaIejZZaSbCXaeh'
    b'dcINlu5F8E4RxTCu1jF6TiJt5nNh2rZKCZ5TOCcqLwW8cifWdrqkS6BHwhKOqlLEg8bbHnruwQ3FqcSG8Oju2ATsE4YrU4S3h9+z'
    b'aYZrd8PEStszy8MFH7SdNEFAHhi988S2zcjd73UJjtMkK76oGUrKppImqGZ34j7LTnge8wwnJEqiv9zyZ7oUvDDImQT8MBCcbGx/'
    b'q6MTlzoQomaCLhp7y2sdEtE4v3wMmEEtPCGwaJTzMDed4lHaRuRZHP3p/CGxtpwIKNqCGaTr6gLg4/SUgJj4BkSPmEi62R3XURfq'
    b'3t789foUQjRlQVrPPcKnN87sb5g2B9gDRueqzx8RfQa2WM6pdFrmp1gRx91xvtB/9U0Tt/zcFwdWtPWqoB+/sNTrSkJX1uWS6L5m'
    b'UvIpXeKOBXh3ebgAslQ3ZJO8BY2LuQqwkgevE8kwQG10JST+Pk0xEJIsixOMzp0H6eRuG7GSNX0bSPsHSGWiRHzueIHOfg/dADCy'
    b'QdxbEG8LnM5VBpmBNzQ4QIfSCH+gTkFLBGVkMMpj4fHaG57g3QxCA0dwQUtASbU/USjYhVR8YdBqj/iArc6onkxQefNrK+SDifhM'
    b'MoE46SjFlKTOz0fVn0uJq0Q8gNLiQ/A0SJLw8p69dPM7d9qtR7MHZPk/ZiekJuhPNQUlCk4PbwbL9tvCE+MH4d+HEjasX3X3WKcg'
    b'Ss89RVJ01VqVZQCjIavjPvsjIn8Fq368yFIl0pC/0h70gk0p3piPZGlJN7XqADiuYsNDt1H0xZ7PLZud8skm4s9pDDvPIyzupGur'
    b'hNy76Kz7g12e8l8oVTy9cr8i8HTK1mG8uhAn+pX16/ey87XM4zhzluM0prP3g/cHJNpMXPeQ6eqgqwSSCSdWjMHt2ztoRTkuQVMG'
    b'4zVvutt7umTz6hGo8IMzWQSs9+ds9ZDRnOPKtwLPgel3kkyiR9lZE/A8kj3NuWXmZwP09ZZsSun6X6gKP4JbFVuhGNU8G20Sdwxd'
    b'uEJK7p66sJjfq9Te1uoaas1EDR+0bjUGfdDo1xM08srkngYUh1bVTofGgF3siF9b7XCQmNc7VRgfKMqcLEfaO2PvdpvofX8e5sI9'
    b'3mt3bhYu9DGFvmhD2p54lfcQQWVCLh5RGgFJx2PAfUy9ZEWZdrZkaCIQ4ZBHC5ZxXi3FlysP2vq7VTkKo51fKIrvjK0VAySKPJHb'
    b'8vhCHcfxc8LoK7l2aGCGSLmKHFo1+cQUw5v3l2z757iNxs92IxPxGnVyayTjqTKbYSx/0K+/OqDljVuclc7zWh7HE8IOXZ0ABBLd'
    b'TcTmL7FGAhcR+XF4+wBchOmGTXIq1B3D0ptd+ZtPpLTHz6FJB0FJwueM593QDcYwDG95jwHdeiNHyuP+p9u3WVRCo3IwuvZsM6V+'
    b'JlCqVZG1KB6eCw949V8SOCHlvkAECs/5cSHMqdmUJvct9NLNrzyQogEjv1gAP8JWc6YvoJ8RqhpMjzS6lLuHXSZHUitxPw53aG5E'
    b'qvLJoAxuQorjJQ4VULd3iFzZlZEDVpziU1Af6Vsjz0ffMx+awI96JbQQreWuarW6Y0vW3Tn/atNSib1jrk7jHynNXP9vhoaJg8pA'
    b'wnntx27bL/M0h/+ZKWviaMfw812BvDZGOdD9nu5FJaC1JCnhc4kdMu6AV10pamg1zUtahsfiVvoo72tKIlGF9NLtbi/IibE98rxH'
    b'xZS9ECTa3etTSiDGdhXKhscWGDwNt1ZSH/WJ/SFC2cR6YtiQKeJIfbtms90GK6iZiTV+dacGz1x9gB3vBTzay6eHHCqJUbHBKEpU'
    b'q/WYLr7Ph2OIDzPDH519PaIUj6Gekp8dl1jmcunbFNdKed2hjmoPQejErnq3Tr0WVSly/ApU6xoUUpaXWKhp9hoyiM2e7K2vF7Hp'
    b'bVekfNWvgpCAS/uhL11zGiKSeMFuQbT02CIYV5kF5G02y5EazZ7J9DWpM4zh208LKPj4m1jmmZZiztL4YBeNXW2AFVOYblEvVXxG'
    b'JZW6bOrvA0QvSHkYFTiU0WC5oIy1dQVxKqI0DRyVgQNrlUVFAlSIWip/Vho+fagfqyUbOvag09o478INn+lnLr6e8X+m5x9jGC/T'
    b'bRPq3NClS/mIOOnYD7YoYZiI87dX8wtTCjrJt87PRzYmmOhWDvHM9SXMN3DDotbCizyQoV5CtnaCR3mv4FKyCKjI/WR/sNt0Oxmt'
    b'0dregfj46+2OKQItf/FTrxc9xp53YBEOhq473nP5oeIaWDbd3+Pwdy7e3msXyDhGbE2sTvu3+NGiRMiio+yed8hG3vOYJ+Mwdmwi'
    b'7a8Oj046Aig/Cm7QJ+QotAmPioT5uH5OU4aiqWbtJ0lFNnwqDwOckP3DJF1nxGiqEurHrfttqAeWT99i1jxOuQi9vzS/+ana8qf9'
    b'5FPzEAJRSjOqxjR3r4XiDdNPxKOozvharQsoARcsliQbcE44WsFWs7a08TQaDFeaMjvhyayeS69UCMwf8EuCH2En+QDPYFVlUnRj'
    b'kTPPSwSeUnVVKk431jZEZibYQnwkxigDDQa+1EyAbtBS8c1KoOQHlJ5Arz9SWUZKccbuTZgMjXppAwGmbZMlsfqRfJJwA53MEitd'
    b'I7WDwrzwGNvd0SAqadxJ3UOda1FGPQwK8FfONgRNbTUFXo2iwlub4snK015xYkARXaZGOVMj38KlbXZRqsvqChtbxROwSDqmeEkx'
    b'TPXyI+j20egeO3lpJqfRobEv/AmG3OgSrCG3tuRzHRJ8igMS6nXtLYKFdxLUch4oprsj0ObHfPtPimuGWdN0BR/cRlFSuKKsP3Mn'
    b'NUmfIcu16ghX47iXT01wZhBqjFuRT6GeDJZ9AFilTtdglwOJVTHLf87T/i6CQQHVfo2SsPs9pI35JLo/I/kfJ1i40t1KbOIZAWdr'
    b'KhOKT65El0zwTz5STD0nAI/oxVqi772uunqMt4K4QZg9TC0tgx3BjrJAJlUjsXvhX3KSeIXB4x8RrO3eoJT93dJ1WTLWMW5QUqfT'
    b'jj9rNpnmAQPFEEgSIqIduskz0LMxoZpvuM24gjwcnuDpc4Z3Ee4NetQQUPA3kCuESfK1g/UOQRAqWPLUzeNB89FaGR4rp+7qtGZY'
    b'lp6paxJW1ERrG5SY++y+HNqKNvV+KogfXHGlp/0nN8T+O+7Cv+LHE3jL/34mkzhBbsTqjfRqPrwxbCu9fioG7svMYnE1t0PjO7Fc'
    b'FVBV49G13J2AuvWLvyNw2YlLNq0Mrt2f8H38A6cxcM6xhAXTWe37kLzQN7iOStuscG/3r/zDPrtReUYyznuvyiCLZWRmaHrlSxpZ'
    b'pN4yb+nIiMJumoKqN9btkRLCHw1jPBquoBW095qP3xfZWssh+L+DCWOtEA5fhCvSnbCvrsMR1ne2dWOrwbb5nP/tZ4d1icnBdYik'
    b'pmRVpKzBiWZNE1iEPWmBhPvMqTtTHrA7/2K6Srucm/6R7EZV20Bs2PQ0Z22Kz8XoVpUdf7CwtBCO+DWIhwh2coTnrxR4wVBUVevt'
    b'4/hgFQCvc1FPHh+IywT5H1JR7LkBiXg0TTMLwKKP696ZDhA2uchxX5OgyeXWMXCsAMggj4HtwDN00wOMcS4g1VAjSqzFPb4QWu1c'
    b'zxMwTiWF8+tzz73VZOPLFtuXAusIPBlygIMsVZKjOTxx9KOmsrsZ0OIPcwwvafwpgyKC1fMj9PAlA7hzrlSCXMZJpw9zgJwT9iZl'
    b'qxxDO1pP008h6XdPZiS4PMHry/m4E86kRoX9Qtj5dYhl7axngHHRhfs6MA6Z78M3pk7/vkQG98/zId9rwznint8b0dvrI8360cE1'
    b'qnOU/jnQ9CG0JaRVA9jwzeGuuWkCoVg+kngjs9+OqCbqniJ9yASTJgMa4BIHcX1BZZ2Bd+EW55VFj4K9qwVPCdfB1JilAqX5dckK'
    b'86DwEf5FnI/bGawDx8VkNA5BcWPLBhbgUHqU87ueYUANFDPuy4IY+rIXMuZMFQddeixM/EeCdKegZRE9qhVJs+XEiBYS1TchzDfo'
    b'6i4oX03J1HIVRnBFBKVA+nCDlU09LuBLs9s79CeNKChGNayYTtC+woD3C56D7f+vinUZ+i3Pab8qxlAc4QSBdBceHqnpUNzTHUmq'
    b'8aMtCZyYUKQED4x6tLFKbkTw5Zl5R8Btnxp794+29US6cAOUJ+PMJBDLas+bTzLcHNkfhKQAbX2mEeeGqKYyUfiUThcMy1sWe589'
    b'tr4GQ0x4fSM5vG3XeyyNS2TbkgQx/eJtonWu+XNlVIWr3nDeIJgDYhj5HDiuzsVrj0dB4ufSnonPXOJDEJ6OHtj8n1BYOGEZmxFv'
    b'Wxq2WzoMt9tZdHhkuk1yl7Ue/5c75/sFD9NXky8zI5ztk/xP0LhUj3JoOk0l53nX59eDsKaEiYDVfw3+xyrebijFOykV9ISKZh44'
    b'MEZtY3fTJkCtGONG1C8/gJejG4EpU2TC3m6YcunGGqsaXnO6XLgLXquuZ81EXuXzjmcf/MYxut2hKOLdhqRcNMv8HRiHTHHV1yNt'
    b'EuFOiVFokuV1CoGJr1DtlE07L3+Coga5LS3OGYeLtjsXnKRCeYyZaGwxpZw+o7+0X3dJbjurAlcgJ4BugpBFWE8O7ePS4k2IDedt'
    b'BGgXY4lTmy+Y6BiNnTxpceG1e6r6Y58kyG0n5MpDukhOVTjxKK+R+jOdYu3TJ4DnHTipKA0Uw71h4IZjVvSTa9i6wxJrs+K68w5k'
    b'it2QFW6xK3U6s4SV0Qn7LzuHwa+kVmqhh3hgajLlsGcwaS4VtRsrmnh9nSnOAjbuai8qdF9KGZSbfjdw00YW+5ZVcOKNcxxANBaQ'
    b'JvH4JCE8vl4g6hnou9lT/n0UXin3qHjTvtYzCimL9+esrt4XnXjgJcTjRqFQQOmqs6Mv06LrwTsBusMWqYvGZdLWy0JzNCleW9S8'
    b'3MKiqGxi96frcJYVZXf0MH79gislTu5VbcSbjEdo+wVEKJFBzdB/q4KrMD2+gsAdbX/HpgPULgqJEN7FzNZbyLw+hpIpj1kypASc'
    b'5tkO9ysaVPT7aayYOAX6jzlP6KoKFwNlJ028VRnZiUSlkqa0aIM4sGlwUYOAD6n8SEMcJe3cQD8YmjvsMmRk7XzQkjlMJM2EpbNL'
    b'N0oYYXk0VT6kD4DPel5JeGmBF8HiXdBwNA8Dn3hCaQ8xdC1FXYs+zVTTXt1PXIQsk9oAr9I/LjF8EnpjQyJlxb+BwoyKGaQqGCl+'
    b'7V5CbLbp5XkeQUkUbRYYvowflv5HyNnUQun8t2rFP0triQzetDdVJoNXY11C5iYwj5KF6m+iEjDG2kwVu9jeSWJHaHjzk93iqUfl'
    b'11l38TrYOJ0KHCpimgXSMza1TQTblJ0rFejy8V0pq5YjkYhbMe1lbWqpNHwAI2U7spaVwRFewTRPMgeliVXmDdlq00m5eHhRro0C'
    b'AQHQt8W0+i7kkDf/uDlxq8D1aifkWUELMbOf6WrblKqFxjPpdfHx3kCedQqpRZLnRMBiZPaPmfucSUGUrNFk7kAf/H2HyIQ4gPwo'
    b'ISC/3yWVuhOPw/PKXp+sfr9Tyltf4Fu0bVhgJinlRXCfZE0Vc1kwB/fwuxwlXdIuONFLF+Mfsh/QIzWMJ8ZIrMdxp2hoktZ8HnpT'
    b'FGq4yLnnolL5ghpIWYIpuzQF6I5r+P7cGk3CjC/+CJjzYEVgvwiJLg0ZDGHg7CJUIqwPaCtKJYf7fhQEvd9X0o1D16YV9U+YkCym'
    b'xIG1XsQbhiKndNOCDJrXmiHWZ3u/UOjxdUGrNHjWxpm4JxXmIWgBejriq3Y0bx7gasxG8SgIXCGL7CS02SLEpX7Q1IZgJqp5Ifzl'
    b'kicjZ7664vk96kztHwBgeyJf7JRKERvtmDwf1ZY/MhnvSrajAN71iw0mzwStUXefYWK+xxLVhLAOaMzOnPm0i6SfB6qKk9NtVQeZ'
    b'zzDSx8hp2jZ7/1IksBzhr4bTkSWhGIms6eTXfKLCHAVVcwuCymJA0I+6xKg+lcKURTwjkg1KM02igJ4oKf7W+zgu1Pvq0SwR0WGN'
    b'aAukpKi6GdLtBvnKqOblXi2764mb3WChwrsZWx0NSNJriMcHHnkdf4EOFnfsDqEd9+yUUX2ksdKVVaLekX0IjWjRvrr2A2GYiQfc'
    b'XZLLscHYVbW/bS9U73ZOuFeMS528w6ZtEilo7iDT5EcTVEVPsAVAJ+cu92a1MaoyCXvzg6C8ks0dPbjlL9gDiHbCGDpKYAGLwMUE'
    b'YwJfHSY7VM35DR4LFS3QABaU5mtJlG/q4TK+ujhORKswGSt/0XjoaolRXs5ChzgBrGzVXny1Wnqp7hdKPNLBvRQFmk3qINdtHo7B'
    b'1P1ACVuoP3p0Xvloamrdlacs+e27avnUV8guKUZ8IEa8imp4mjJ9YaEGqhAvJSYI0x1J8SQFaY6/FNQ4f2zObQynOk6oy2GqQpUH'
    b'SYG36whEOfEyso+NWMkLwMx0Iy+4vPhF9k8kvkBP5LqK2Yjnicmea8Z/4/iM25Shp4bQwGybFUfPOrtp6yAo7C1QgrcX0b0CweNO'
    b'hUfqkyodxfyRJH+rWqcXhyhptFHTpiZDlP2Re7zr0gNSB8qCM+ad6+bmjUManYGzW5CiJQH5blDu1TVdqzY5CkyqO5H3LhIpVgt9'
    b'k+3eaAU31GxylT5nIUxDmQf9BisQxckbeP5DWSAtb9t1xCnjdkifwFxlupCIF7b4Zs44mgImKh/VCh5FTvDuF3bUJA6Ks84KdR5D'
    b'fkKE4uV1wwuyTGfvDYHrqCjPhDox5FQ10/eGrTpwr4QLoKsd0QEcVHCkSVq+mIIaL8mjO1/sBCsQ5qBYvRULEUD4uoIo4JugwmhH'
    b'T4IABZ59TCDv7z/56qi+WPcZ6poNm3ZRPvOELnfGxFK24a4IXRuXi6lskEj8F+gSn6ISUMD7zgOW/75zWdy16L30u2/Ld/S1Ah4i'
    b'yvVfDWlPeyXxRTiev+l9HSdYd+eQym02b2Dt56tK/3vGf1WWZZi5iV1iSxcndJec4OlIeW+FWatyt0mkxqzHI/trWi/yzce23hLp'
    b'97ddtMSO1jl3Od5cpekeCvWU11go/Su3oCx2Dv10zaFz1TjwFyYtunhFJaZLC7Ytm/e14cgeHTAD5tuWSPqbSoIT3yvpt9p1vI5i'
    b'RmOkxrpVsmu4Ni7i9v9MDcpoAbSF3wNgzAfmAa2yhCgWv2Ydu1BVTpkfsSwo07Gda9sTJA7eOTWU9je47grFFzp1fJe15EJqIhCu'
    b'dqvzSBpyCTGYluyfwjAITUWCcCiJm4GUhfg3K6oRpg/Amks0NkpuaBpVbds73IZdJIGj/Gpho+R9feeD7stw9kTfTYp/yskmSDFc'
    b't7xlr0YI1gOVhtKZAbFXvQ+gwMBdhHPFz+SgLey6muOnCEHsggWMogwvDhzLnAbb5ehvuU5RenRvKZpNFoBXjpDGvEXFIe0Tuw3y'
    b'xgH2LbgKucD5K0USETZzztMxGXH5aYutNUcoOnWhk3HrkxCCY+ZtEtXcesYf8zhSnXuQcHZXbw4rJToxjNuwuVMmT219+KXrgpTt'
    b'tpJctyRXZ3iZOhgkT8olLgwo3z9o30jpTl62rfuTm5x48zeza4G2oNvUbPo9bumoPKq2NGsT1dxab9s6vt4BoVecfKbwvy5e62ml'
    b'GJJxojL7Kddl9m3+qLZqTHn9G3poyWXXtPhKixSU1loVqf//IucPXe/x4OPIreUh8xHenc32t9wEUinj9bPTrk1S/2iK391MpcXk'
    b'lc20v/zMdvXuZJZkro4G8UoxEEPCpWsztSIw0C9wqVPi8XUvqA6zsHNklJslYWfwsIi2n3mZcFFR/G3Vfipvo7NPPj0CciPwDTlz'
    b'KdtrruYN/XLTtSu0ZCLdhHEEbcZG0Lz0MmGhSvv5Zt+Iveighk3AWYe8sVWm8iKbohLcWJWlAhMD3pkbLtryA3k4g401vV2cTMY6'
    b'WwhXYI2VsYnxPoY4/+4xgTyAI+hb4uaAvW5nsY7uYxa/N9y+kGykygpIsmRjwuZgImC+7ymxfQ9OEu/Z0MwQlRjoKzt0nuW01CPT'
    b'dXcVCVoKo0A4NB8eUvC7xJiOd1mxftwSWvspuKcCTbi+lRsUHUld6jvBTh/6j9mIVtJFpDafV1MsUixSrWfPC1P7ruqnAN+pPcVG'
    b'kwEM07SX+PLObRgAFc9AeMCqsS79VvM5SWLW6+ZKf8O468Mu/uzXkSxu4MvqaMeVJQI4yTidv2SKIrpzcZjB5qw+KGRtUCfPS6Tt'
    b'cuQaxQUFYBarYU4GM3p6LHxogmbbM1KXugO3FRWEM+Sg7rWIH33bKctw+VLkCaGIj6iKGvVpOKH1nOL3rdYR+Lm6yGdxswbdaXMg'
    b'IVbjfIMuVgggyU5r1yxbSA1mdKXxm2DUDytOx+wGV95hiHNeB50dg0j7eWZuQMec9VKzTNIUm1lNMdaA3kkVj0kZY2Jt8D7Y3yOj'
    b'2lfuwzsPnMuT6lpxFNKQlaE+c7YQzJqqudNDyf40Kai2nrz/POsxP+2Kl9BBraCS93jAz3n7Wbqj0bMRRHG+ip9ht2N9oye+BrrJ'
    b'eeA5X+c/S0Kq228VxiYhOhQ/fz/JfZdqGUyQb7/HvZLOYpkDxEl0lxDwvHrgG8xD4W0QifOT5fcW8T227n1qfX25Bv578cXWzEvL'
    b'+5I54LQIrYeKdVKWiWuh9GcaNY0T5Z7FY1HnstYzBE6p+MTwsoRCbT41Hg6ueHMZJyIiXP9y+cgJeqkxLvGiYfwtEF35hH6l+9r2'
    b'LftB2ktrUd1ktiPXSagT/hmOq3ux84zj2YWAnwisULAWosRynpjHzUge8yDiVByYnlvnKJI/hhFBiz/3uAvQEI1u76axnJZRTGFI'
    b'0p7D+tdMJ5J5kSEUXym5RBpufXz1OfpcqZW2c0SX7quL3Y8Il6NfDMyVBMTrV11QbZk7+ClksJE9+BAeTpNcT1KdVAHz0QPuA6QM'
    b'QfjBAyR9kBvrBvK8Hym1neCjofmdIxBKU3PlXLeKqFJn1wr8KNjBbTrTWkKu+wuklVMGn/0jQuWtX/z/XSs3Nn6mRTxxYUCcx/Jr'
    b'Rpd/mZ6EA56aj5jWv5zDkPmnBIT1uITA0aHRduW6rb4UpvPaYMQ3+tDBMy6McW2fsEVbl3Id1wpa0SQmlM59rwjrjS8rhqReB4HB'
    b'LeQJb3+00HYFtUhohq+XRbI2BK4w91wx4KtWTMP9t7hQJSRd/dvA+VvswK/srr1dQQuhGOgiEksydEFc05PVfOrWViscf/0nMxL1'
    b'lDh9iat95L3HYkioDs5KqBhSZBs3YbwDceCB90WBRGsCxL6QrUGtj5Qn2QKlNY42qNMKKXmd1yBeyRN1gjBglubSB/YC1hzIHz0f'
    b'KK3JxUh25SxG241yNRFGhJelnAWtIupoSkOXRMM1LX2Bqqk3WwE0IxEtw9EWsotW4z5NwVgW3q0lH+GGfCwOUuWCG3hDjtOV38qT'
    b'/aym/4O9PcQ0ntRQTxOGc/a/UwfJ6/MUooZZ0BPCDh5/e6UgBPI3T87nbaO3moCK509G0QycqE/r1xu+o2s5JPwKRZS4DeOPbjO6'
    b'mVExCDFvRC1Kato9xreAybRkR9kwT2Ld+lQVHY0u7uFUtRQKLpFidDDVQZ4CgVf3LyaNFIpnyfB3GIOJTmACdyNrU3IzCXm4v6/q'
    b'KRve7+PkP19M7pDF2Zbr7Qa7PgitrLTK2QMxvCGKHPVSYdQFKqUQla1bnp1xK/+8r1WMvc5QMDY5kfHWL/zT7x8lRnurOGR/ChdB'
    b't3FgnJvLD1QWQp6kx5JpZ9F7F292X/6VJFEy/1fM/yfkG5cphaEwHWnpZFK2FspvPqNPYns0FhhD4H0MkGrlwLgPVWbEV1BJSc2a'
    b'3FqjHF9aAlP8zqH30n+IUUkHk0j0PtaZle1n4d5TW8vh12rCKCd1IQaVahUtzUPsWAv19VgDc+RPFMErwQONKUJFLVDy4fGhao1S'
    b'iFu3Kv21nxKgwOw7WQkbH+ESgvRq7pz9Enrb7meENjjCEStmz3ptS394DViXcm48NhUsXXz/MP9pc2+45pCk//NZ8TS1D1jRaQxe'
    b'y657xF4UgTvZWricEJTtNfU/wemoZict/8bUKwt8cuh3vPBt8Qzb1Tb5zJ9AvH1w3tsFjcMTNbyShE/+iHybLbokJFnhqbgSpUt4'
    b'0/gqSNWvjFT25sj3uhSqQpgyKySZckuzGdHIG68h8BGfXUIkeEc79rZ8papx+WvryOEVdvBRyvQVQsph8caWZeT/G4INIVGQh1pS'
    b'V5EM3L30nhdgMjKjfRFOSKZcFJc/nVtQCsoq8g3zdMRp9SLWaCH2G6htGW9F5m1JUXenPzqTA3MNcu1AzXQPzxX4w2BB5EBS9LYa'
    b'eFxM/Ky8KMkJCnHHQpJGtBnQgGpiJaUqdkJLUySOpGdriX9aQrbdksyiW7rxVB3X3gER+OjeqGX9FLu+KJUMisoCIpKywdtsJyDv'
    b'sXLW3vskAGjt1Z3Dek+BhMExNAiCwO1eyOGXUvavwdEmnjuQJzWEkvgUR/a7MvgsF1K1dwx2wufOyyysGIMysYg83qDJbuKjyeqp'
    b'r1Q4cck9mJYyl0YmOY/+rrM4GgPLkseBcwcC9dPMP2c9Z4TgDnJShkVTdaamKARRSBMjOYZWSgMykxtQ7m6Gicb9Hi4RCRWuMmlF'
    b'8LiG3Zt9kuC5yPbp3K66+mvvk+LVCnFg8U+cbe9Ix6YxVBxvhbdQ9i5cZZHuvsDm0MIs/RBBfzPoVRjit9b7Ed/2KMoKO0pa2QKK'
    b'FL7c4DkC9GMiavNCrzrMWd48V7nYmXd9JdgU4q8kGNB/hLOTaAdFqyPty0WxoyK4qGGi8NjCFMFUx44g//AhmnNLHhvGKzoWdVR6'
    b'jJ8jr+TkI6pjXgYxad3S54tuTkLC1Up+8Q9giI5J3jq54XmlyDFgMW0gBolJT2vqUN5NCm05TL8P0pUrl3tHmNsruUHHblev7sFz'
    b'DTDvV33m2+kCNw64JkuZmGrKHTDpq9AHdt9XNt2BGzXByWHwMsPOBiXmfSEhVGyryonzog7FEfTHjxUYxZfXP6RUAnvMre77qPhG'
    b'81O+1byhPGKk9/Vh2Wh2eCti8PONxAveYh43+j7K7wck2Tr8nUV81V3rhkITPWegRPg3N9DbeDrRwnJd11TkPPXjVyjE4Scd5Yxs'
    b'U4khhF6y2Uvo1+unqsOrVMIvkISRWIz//VsXsv5ciB/5R/pO51LikgZWGZ5Cim4F/SJtDlXgMOh17qiPhoTRfhTbbtrv0l+6MP/T'
    b'B5f7jcRiQO7+wGL0g7FeVbemJgRrG85/ratIU72KV9k6dUQ/OpQheW0KkEMgch10BsQsl0JGPthHEJ5GThDyPD0Mz6j2r18jsNub'
    b'mvmWuBVlvL6COcM5E2HtAd5plGdcnhDtY5Z5F9Sh4P4FFWq5HJzseXLsoOTPZcHd6DQTVNtXebIa2RsUqwt5jrQUp8CWjLZ+z3Im'
    b'4OBtQMqeqSr5FpyfuqhaQsNRC0Zan5jrRrJuPcfLxBjwoc+/CDz8WjGbSTrdZWzOVtpmfAkOmZJqTRvlEb7i5OxSFI4o5p8JI/Cx'
    b'VGZ2R78Do3RZaR/CU9iFe1y6/sF0fFeXOyuXqiDTqZqfVv+3dSkYsgOgti5vwk/IMp98KCWIdtT4SxdelQFFX8S4cTKeQOJwTUHb'
    b'ktuQ2WJu5bJbnB5gY40IEZieJqkZ2O3QLgXQ0CII7EhT4MAL4DG1fTVCG0XASG7WZDqxivNC0UVU9gMw6u4e/jwJzvU02pFeToCG'
    b'epCT7HkYED6j86l7jvzYgdciFhQhMlHCeJnOGsOygBgYBvPVJSGI2xt0ehNquVUKXwXd/n3Q0MGFJQ4PXzlW62/8dKb+C6AL4agh'
    b'CaSydUTJY1Kg8yqpGIn2ezP3IrC91rUE7Nvk0+pS0x6Rgs6iv0hNhte71j9njTTeA8qZAM+SRQ+/IvJFFBKYsIQ31pxQwsMWVXR8'
    b'aEgJ3fi/jxeK2u9N8/fFmpICANHzczSrReoZaLTF87VH5f55g/jXSJYZ50Wc+nMQvzLBaUM/aCZgpVYK6PpAp7JQMe9gQudURBGk'
    b'gftI2EcTxbtZssF384qhGORuCuWvyyV3FDVYxpWhqI0lFC1EK25YcB8U83uieie4CoNisoSaM9Ru1PxswSZ9tnze/3B8i4tmG74p'
    b'90XeLhQYwXvRd4f5FtMEJ0BQcVFKm2CheEDGwrvdMwaEETbtrbDre16fHrBE06SNqp/juToJZcYRpdrXH2knYhuLD6aqQuuTHYht'
    b'PqKTHEixQs93/VaoSp6JqyGagGl7FFoK5BlnC82fiWbXjqGigm9fAtQOv/oDjvVQJ7RHUuZ8nEebAKCWkZlkHrA+Fu6QOZdBwjAh'
    b'xEwMdIZEO9lx/TDQtEo0YgiD990em84XDT6EwpdN9fklJaM5m116Bh3jhxqWs2HwJLT8OkyHsCKjFMyhGRLAtNXDoQnuYd2z8VzW'
    b'b0E+2rkHkEocKvAi7Nfhwl8rV0sCd/bxz9aidyyMpFvyNcKqBQoj3ldjomC3t0rJwK9XHspI9+qQ/g0RMNrMLB7f6s6xMCNl5k+J'
    b'kxHAMPn6gGcreZDzhmgjDCQbVZ8PD6W7KFsb1SxLzcM+9BI0luYox5SgFkCPbmh6IGg5c7L99wqBFTae+tTaCXMJsYD1qjDoMmxB'
    b'wwQVkWU0YdyFY//jErNDKhcr9uQke1R0Q/i5oByTKpM3hNDC1ssZtLx6JyHwAjhpDX7WkoLvLJdWVKYmfQ04+mu6hJrnYY05jyTh'
    b'cJ6nI1/sKMuF0ZWYin4qkfIndfcZwAaYTZj92K/VkA/EJVP4Yyg8T1WCm7CKxRZqMetNWZ333fWxeODLrn6ABbAsRdIT5gTwXVGX'
    b'o3Ol417gpEnecMEMdyFtaPlOG6LjCrKSu4omBy3q9877dTey2at63SuQRdj0xq7T5EkgYpSc7Cht7YjvEaxL0Z7CDCeBlqmYLDej'
    b'2+7lUIF7Ryq1JKYQOvTy/ErwsFmekhZcG2D22bcRp73Om57Wq/G8FMbraZ47NttI21XlsI1kqGTCPeaP9DXe+/WdXkf9oHihfX3V'
    b'oYV3D9DwcbEEQf6Cevajsc/Bbbxerjcu+QBk4tnmdy2eYkf++Rab2zIzyI3AflrSmNjruXwhJ21bFzG37afFa2UODw7tnIYKLZAc'
    b'DdJ+IMN01px1o/hZdFYCSIsQpJD23wjFmacbIVO8vvt055sLb8k8EWY4WJicMn0XEBb5vvH7HU/+VzSDrhZNqDMOkke15KOOLbts'
    b'mgBkM4I7pZPqDBB01IMlsXBLg2amvsKb+5/iMEG534l4FJ+8mJpHIvN/HqI5AR6YXcR7uijznV1kPWVFVb8PjayyH2yjJTRpXdyS'
    b'1bCK5JeZZf1DOjyde1hTbVYllH7z3ZzVMGomNcQSwZ7v9QXwCexc5RVOmqHF4Vv+RR7DsIa4Qnk5SDpXmfruv4dxhFfeMyjwoTM0'
    b'5EAPZJze6ehVn/fu59JAtGsrWq9TZsQxDjQr5oDwgp+EV13bpF8mI4zXCw75DCq66bi9O/u+1c34evrpera+41vyNAY5s8r3MvOb'
    b'itqaMw4QDyB56+8b0mqUGxrvO3DhnL69/iUltIIM54a7hdhxvinc8ab8jangFk2EUtH8rvL4l1kXCIUt9okTm47L5dynNm+Xliaf'
    b'/w8JhADsRMWA1uEkXvw9/S1tnar/Wiath03OpBnJ3A2PYNKDaVmkTB9IALNOoeeWVQvm3+HI/nkhtagzj2KEfVpRYpJ0SVzEet3L'
    b'YR4QIWq7CjeUyvlhQPF7QX71EvEmkbEy94mlGTwX7jwkWzUQMrLKlseAI37NH85V5Sw8RBFsyA6DpisS4SEKXrln9FEcFJqKOEYX'
    b'a8zS+gkioxSaqyWD9h26oMTtlOygIhhy64w86STH4M/Ql/8HWZbt3O50cVDnPM7Env/k11Xmj4JtrDfQJfyhl3x8BaeOHOt/3LGu'
    b'ZssQkJJCGROXn4rrf/wIXhabAqS4vp9UbW5HBrPXxvzINYIvuxH8TcLBM843c8sWibzKe+wrlUcibJfk06IofeV+u3FuOZFKzj5R'
    b'0TjH8WuF4iYsf9uYEyANkJ6lFcHYz7Pj5RUzMRDfI7JO6Dj0sHZORHDeb92E0vdgfeg8OmdQvlsy8O0ys2FgqGED/ehWUSmGAiUR'
    b'tzTkDgl8cnGQymx6+VoEaICHQEkZCDtM8RtE5/gjJLwNvhmOg/gpbaSofIABAdxJ7c9EJb62j30DcJOXqKIR3dDhY1qMinOTfbSF'
    b'3wfMZxWHfALGl5+QlMw68+paazvn/KCvAKGbPGsZLlQgmbENkS/q82edZ98EIuwfGzEzKg4AXG/1W5/PROfmhGV7yFCY5dVxBEeC'
    b'tw2qhe7hFAbYIrxcFnaEzNWIIfgTamXAR//a96vjVZ0fA8MafnRWw9STIFL//968SH6ToR7q71WE2XX/ljEVsS+bNlOx7QrcrUkt'
    b'+Eu7mimVbF9aCMoBZr+LSPZ73clOvz/jHNdDHGY9fP01x/BCIotCPGkCXcG9SbRRgnSy+QRoi35k6r/9AdlnwVDcPHCDAuzBFaMc'
    b'EH2N1+2AHPayPK5jdqrwY3fTcMYz7rnwV38Z0qdMBRmA6rOlUOmnCIH1nBsbRfCjhypdKRi7yQNrtMEF6XkJedKRdEk4g8MiZ2kz'
    b'SMyFg90MePj4jECZZ6pKyt7DEwq20iaBWQ+8UOqEU/hQT2bTOZyXQywBuVszAfLILK2w9GBIynrr//UpYMxHwNlzkCYdNV2LybE8'
    b'i7OMTe4EDKaFUP+OB5AOMQFm8m9DiSDRj/NI6DJS9cIapzzMzs9wEPzYUxzEfkN1D8Rz3X90dYa/nB4rVc0gxXYkLMDKJ7i+q0vJ'
    b'ORP3NBKPpyNvtlMAMkATZQ75zEUXfKG7/4m3hcO/IFV1p2gkZm0y9wArWvDm3vSyCKSDIJYYSVPMCM2J5ftM6XKWmiBuOHaTgtpm'
    b'TcwoquKsZuv0iWvF8GvXM5Jd9zayeorDToCXAGJpzERxXv9QC8AjA9LzoGriQMu0e0wVnVAe0sV3F78mZxsSms7N06aIKDPV16Nc'
    b'oJVLcJONKqHIw7iuBRZBghueoVrmpVONf/fI2jWscooPF4bXxMxIuPxWGf3chvT0joN0KMNdak4L51KAOVAdvDSGufRVzuQXUWvB'
    b'YBoSKh4Lb2kVFShMaSraWmcNx9pBltOcvr30CaG+cdtC61TinTiLRykJdwQsT1VUmyE2pqGqran0arbSaRW/YvF9bvZx8Jzo1Qss'
    b'oDsFqY390Xh50uqYUEbZDFnZSBK2vVJrvuNT8HfV3gZTRwJd0gGDvaafMZRdZTihkwcyda+RyRKjHcQDFrZFVvzcPljJsjb6YhrN'
    b'CidCO5HK2xS0b9TqmJERCfTkOq6d7Wv4/lQgqOAvSthw/iwA/rWrr5bqtiAnFRDMbSKNE8karietVjstTVJTR7/c3icYW4wBTj2B'
    b'frXnzgnNr6wmkGdyCtCxiwV9Wn5KSDBA7qMs9VlX9snxxEg4GLmgHpMtPGhNILRFBoP8t2bCeNMXdY4RBUjcDo22Z/FDBB4SRl8c'
    b'y/j+ZRlCQn8j2U0b74ZDYrzOKGKK+8/4uA28cf3bgZi61vKfxoz2ike40X2HcVksunpBssFVk0AAPss34NxqHeVuHwa2eLBQzPji'
    b'NnAiKhXg2Ad0FzZ6BJKCR1QHxdnPiTYIVq/wqJwsdIqVFe1UZDOe1CJQ9xW8v+jobUelM/2P1cRqbj+M/trdF7bgfZIVKMnJNv+V'
    b'SCHf/VJHUCBC+d1TPfgpY+ycKp+DOLfm4Hsb4XCeqxFbgwTmxiHeNmAxbnCepyNf7CjLjQMQLMCerG7Mvdd7FX987Tmc1FkuWTci'
    b'hGmvP/xpBcvrIpjaALml7AqK6InRzJmcDXlUDA407b+T3HDb89t9hBsua+9+1QflcTUrx8pd+tOq87yPcjxGkMTxghg8eLvuqX0k'
    b'K5OhQhIj0g5J2UZDWLRDYA92OxuBCbGQ2FDBGyDPdHe5f1MZWEffdiq+gaEDnQ5etQBDzj91jTGWiQaE5QzkMIpUh+QRfiF2Lvbh'
    b'YxCnHtV8YoiE3CiIc5G/hzefdWWjtKDPqB2SUWFJyg8iXGn5OgDRjH+6fmUa9Gmmz1P/cUHIjkIoF0sKvlvatVQir7YRA49r/yYv'
    b'CV4MJAX/0uolVoQuL6GkQfQ7vwN+88lO9/ZahTgoF2nQ3a2TaKeP/ewm7MudhkuSeHljqYpaBgUr9/Ctw680Qrm8B/rRpCk5qdFP'
    b'IoDRiUhox/zFgaUgkMyBa9bA9/PISAsJRiyju2UXvVUfhlcOxBH6Q4RsRe0Juflk9vD9oRLOGRL1n+hqQFpQOtBrnD9iBSSOt0eU'
    b'eFSrEFcI8waImRjOzjjcwB63POVdq7b/l1ZahFRup1HUS0c02S9UWeTAY1ehSuqyVcEWk19KGCw1N4pYwMb9GZ5sTvmneQXMpSUe'
    b'UO4GsiJxBqV6Er4HXvhcUlmuI+M3cEIEG56s0xmw2gYG0RErQCyVOhU/gp9+j9wFJVda/jLBBAnsrkAFr0fwTFkiul4d9kgIpM05'
    b'JJhPy3GqT7Ao1xwJyKGrLMGxSebdXGHV0gbnTbVoYQ/+uGzbUsK795HsnIsZezV9BvpLhRzhs/kFJxt+sF4MZb+PR0A6z3F+GDMS'
    b'6zwg/AkzXTA9MCJBAFKKWYQMLPf9Yji1LvDnn6pm/0QSmA1BSPKFgJb+AviqDsfCvNEaSEL/WiascgwWkqe+OY8k4XCepyNf7CjL'
    b'hdGVmIp+KpHyJ3X3GcAGmE2Y/divnxj2RBoghV4qCZ8bJzJx/AjDKX+A2m/qXNxQnMEquYdGOpX0jZT77sHVtH24TAng4FwIIwFt'
    b'E1c0Tx6fvq58MRqft40xbnCepyNf7CjLhdGVmIp+KpHyJ3X3GbbBaP6XK+4YqQDsc1On/b6ufDEan7eNMW5wnqcjX+woy4XRlZiK'
    b'fie7SSjgODmXhDym3l2FFYT3q6ZpiVjTZj0aQRtkBK7Hsr7FQIB92v5wqhRvvHkhtagzj2KEfVpRYpJ0SVzEbbKS56DIzgcE7p/e'
    b'pULLiD9cAI/QTq8W3xBOSSuNj6ai9PP4zbFV0Ry6NLjplqbVZQcuCxfSimYT6kSA4SXCY7bMizoKcWqIIfjlHOS4JIIZnkULSbZR'
    b'EqxpWxCjzgYtnyFvyfSolk+7ytNQcxetbslj5yK3dwaLfQA1i1JQ7WM+EWFJx3VVaJmU2xrL5YUUQ1dCt9ynu2fE5+RjkJzzMyMr'
    b'zdjazoYFnm1BfG1z2H41MVHiKrL0Evu5dQPvJu1RKvk6L9UHUkexoAaDjKj/9rmGJ22y+S5qX/HD7zKIAQMti2fXG0Wva+ucu030'
    b'RVGJSEyNYvNg/V4YhF98t3mFtZXMhpUA8xoIcwLTHyrcS5Qu+TXL0DOsZM6+QnEvCOBx9D1QavJZ15CzyFM7Kn8zecy0jM8iV8XB'
    b'eBxiiTO7tGcaLlrSrUoEEj7NExLk9Csl7WeuiRvvHejDrkY4q7jC4+s2D7zz61ghvW5TKUF8Qv3DuFVRyTP2u1IBHFt7bx1wwNqh'
    b'A4VqNdjIegN2PvXfYAn4b1a4sMOA6peRmcSZu7SXSaZkUwAjHf44eDgIxm5YXTRcFF7z+Lp5YXFEPpvltQQzcfBYUH0IU+FZDgCO'
    b'wtn0R9UGE320XAFsMEysH0oeDv2+0yduu3FcRYj5goNJRWMqIHpcgc6eEWQNw8OHn29QFt3GuCpeW9VNf42Xss6+wa522rWNvZh9'
    b'mYSDVL98iw7RAn8y0vmHScO8/xq/Y4hsMhTbFxNG1DoWkzwJBJMB1oMapqpK4VJ7xFN1ilY63yConLbgHpyOCoDRHDWd4I+WrDmN'
    b'uIVHo9oUxxlnEbIb4ut6fcdEp4ZcCIKZzsrXnsllNn0LfEqmkwsSF94bwWNNKtrQofoXXHJORBiyZnBhsO9qC3Y0ykh12MKpZVSZ'
    b'/Ov5tCaZKkw5a+vIZD8e/mMhwbmUgeKxkyZYAksVKi0ta/qDa2IzCmrTJIBOs8Bbuh5tAvAU9gyYsyRO93KERQI6EWvTrkW4KtGj'
    b'HwK0v+m2dXOHzWactQKhXgdw5cKYz5ohKCOSdjxCOwfIfEDn9h1hD66Dtj1Qn0GSMzjnEpwr1FMVs/pakaSKdRvZrPR/vXDsIloW'
    b'C+NYxflRPCnxI1N9c3ujP9yOZ2AsAwR1oL0p6QbtrDNqzO7frgxbQ071D5su3N39gOsirEM82AdqbCN77DgDvKBG95KzD3UkTZjN'
    b'TS8f3DYyaU+tC4hN9FRugIAt2nFZLRlrpHsvd8uF3ljWuxpgGXyxy6b/7yreui1G6xHXUJSr5yO86EVg3VC4c4+7f8maKhwfjzir'
    b'iSReevIJmf9bUyEKEGeJHSFF5It0EAcQIEpdn5iHKaPkCSEt4dDYrptaAPIpdRA+Z6XtJDYeqUg0nXLOc2hNEpHEXTu4uI1VVXLY'
    b'OHutp82AaZ/420kbs/YqpKwOqltE4J3t4mzaE4zn60l80UPPm8Mr/bGMKsQH//D12dh6fIFrmoHbacLAwRLlJOm5NkUhY+SpuTI5'
    b'T/tLSiSHB3T4US9VixKAG4K9gqQLSQ46e+nmU+sJlUH4/uQLZ3wkm49sSKjETBnm9ElUMbQT5tAqn1+3kh355+N9V2T5bsq+NcjV'
    b'7W58GFItF2/jBRyd2aoUQPHo+MrPBioJByu5vXNUyxsSr7v+ejUOOXcjFvhrSazVB9MEZ30OL9vq/biI5Hrap5Tdd4IHN1KI7z6y'
    b'/w3BD5O/+4Qxve23AzFs1FYn6jwIx3v6vVWzUWXhV4FnMu+Bq1EJah2bTLcqe0gM5QDsPaUjZwAJlYTt658/8y4fmdHgDXZiEMFe'
    b'VYq3Rxey/jj1WZ3pmRovMNB30YHcQNJahLVK5q8f3elKchwiHVvlEgWPyrRS6XbkX32xqGbscdGT48PR40+ffjBWN7tKQCIZTQU7'
    b'b1fmuDxwtkTFouaP35fD60oR0WjGJDmh4FWgXn5UJYIIsVrYtyhzhSXmydX6+bQuFN380QmwX2yDAonreA7/EZqk3FZNmUOdI1ZQ'
    b'NK6g+1z5T61Kdp47AyzqmPTRls3hl0Ml71tMN8N9tNRVJkWxKVskXLtqCPyLQOvJlYicQXrOUhvH8qpo4UC/WKaiuiSZUTgf95J7'
    b'VptkSgEAEtu2kwqn7WJSCkdZkZ1J1oaLQgPOS411kuEU+WsALWmqwfMXNzKRea7zGzS+J8upXlCQIfZEO6qx9EKsf/4QRwRImE1v'
    b'r8Rtd1RpRbsTMnKXOjvMCDPZIiDCPTYxKG7/ODwjCMbXp8d3B6iv4fDADPjx1si4JhpZ01VWYeSFkmlHChwqUfN4eHnnPKs458/o'
    b'tjiVNAPq6sYg1gGW67LB9JcFQr9eds3ELNKwY7voEdnq1Ajz3N7d25l5sA07Hg+1ZdlOSoMWw2Sv1ZAPxCVT+PWRNjEFpbFU2Rlc'
    b'ZvdrrVu2XJJ26qeGFJ8cEFo7Dc6xJlZ8Y/Jah3RA+Ad2yWn5M1qcnV2C/bPQBFEfsxv6FfEU9TS4EzPuz7/1w7xy5sqZRguTZKXJ'
    b'ql8/j6GK9zP650KoCkvObYT3XX3nBkcsolnlE5wQn8vzOF+5YXW36peepg+iQYedIvFbASVrqc9HJeL0j5FRZumtfeCoP0NvwX7r'
    b'/hEiwtvmGh8qdObUeeSE1oOkz2vPbFl43ze3jV47L6/F4OYzqw9Um2z7jxGKQCWauyxOOAptYvCMSvDxCiJrv+E5kjUR84ELL5+X'
    b'9axke4BFmLuXBuPYu/MvNjmZQ80TRQjXTQZz+vs7iaBDTMgO6toAPAnjpzr/UDREWAojIHmrRLWs5jPQT0hz2bGyYzIlNdptySo7'
    b'K1tyKpbwS8KvMbidSbErpUaMEYieaFMOz5f2PMuvX2lzueUrAYKgqZuYsK/smICwLBDyxIcoW3rjU2z6M08RHcDicZSXpYCBzX/A'
    b'Pxno41VBS5knlPLvUfgnvdhJb4A1VksWU/ORlQt5q3i2wLdotiAGlopUj3HXTex223808D5dCVebovebC0TXk91DfrfAUKj7Uw4k'
    b'pH9gAAgSszH8keRPNu/Hc2J18EvGS7UIgGvQjWDPf9aiYbafEiLiJjM4xDLFP0WVeul1ai8Ytn37BPCL9GqzJqCvHFNnXdAqaqCS'
    b'mySWX4l6LDYIaD6M/L67tROc029DB/MIb5ASkaHLx/m75Aj6yj9a2NrTinqPDB7a9aksIRYZ241JmbzPwB6PmcPV0W9IMV7OWjhw'
    b'7BXp+TQLqMYsO/qWjC89iiSqefw0ncASW1IC1q5Lp6r65O1dIyunYU8faan/ixgU/3dSf2+jZCgO942ybkHLGH+plzvkyIP5brHz'
    b'nHg0ZijCi6EIzjhDbFWYCHn/kWUzCftsJErrESULyyLFiA/2tLbrgLkhddJ+rJsMe/njn/0TMLVHyyFHKTyXRm367rrOuCEImfp1'
    b'7HTkmdMQLxrpgM9VQ7fNPg3PTi6mS4CZEBmILDcoyTIKWFeFPyYu1/dnDsIazl8/bpwzbZASHXdwHL1l8R5hhlsnLK1hkTa7Qu0C'
    b'PVF+WfPQDNj4DyR/OCEtYbHuoz++0hO5vhdLpG9ruupIxR0q6h6r/aqVuRr6Qi8QGd0uHVcowJzt4PC10MXOh2ql0o8/C0RM9nP5'
    b'IAffKQKK0r92Ffx8pRv1y5i3WF4B8zFzdCRodtRjT8B+NLDugO5NuL0dIXHdv4cQuc7G7/A8xLhZwLIzcDCFN9emnCHqzEUwID4U'
    b'tQRgOajHnidEHMaW16sXv3ewT30XMbIvzEgSzYK94mg686KR6NcH2vsAU+dQJ/ok/Hyew+CkTm1saY4He6xmOH+UxSvUhRq4GNk0'
    b'L6ARhlQgRFA+Kk4NCtGSCTyslYqWiex9AkeRileEAJhY68t6/rj6ltBatvm27ySz7VqTh9AoGZ14N3kJnAlwzC+z3w+cLRosW9ky'
    b'ZilxJqsJ3J6tJmWB9rwEbXKkuEUuH46Q8cEAs3bl3jxDgG1N44HlTrAxjJgavkFUvOg1dMsUpwhbQp0jZ+a2lnUKawVvW3IZ49bM'
    b'cO6y8LngRM3/X0IXlIDSI8XQLkxuLX5ZCjiPFJW/KA2rrANykTYcv8TL6P+CeHIqh6v5ghL1t/qTZA+MBxeTG94k/6DwsGsK9Ts2'
    b'5OM1v3u9Olvc+F9LIA6L6DJranTmJw/0JgvtlM1n89hJxpHJtFBOFVizE7UoDqYhgD08rRPVY3JkIE1b0uHeGohw1cJeYLi3D+zC'
    b'DXDJ7gTQQWiuTa9V++07NUpiMpcCAjLwEO6gXu+Nikv0cWgl69PlPbFzE30G2wapz28Kdpa2S7tJCrW6HQojr8I0FXwfm7QxYoM5'
    b'1GI/Bdcnfqs3udLF2LoHRO7QgCLczLQhiYM9lTT6nl/rP7TJv+y1XrJH+x6CM2MijelZi2arUVp0qTyCTtdrcIU0TDSv3++O68qN'
    b'uMPk7itNUfo/LCGBHq5GnF59ccZG9xww4NW2R9AAaitIxMXvSHiBrcDl7AWDd907w7UQz9q/dAdYH974G/pFkMtoWcjRiITjC05z'
    b'ljH3PgH4eqZ5FUX/2mhG5V6XviO6Pn7et5IfSEoTZEepBHu52+qMxcsHzB3n1vVyWkKIa9TTlVyxqD6Wd1g63bIguLJqM1o1tTvH'
    b'2NyvMSzAD5S9Ds/GkaPGobhIBXT00X1kUkob3UEhbnMA/8AlMu49L6jJyPTJ4xZypl0FMYp8DVL7MZPb425cDHW/Jb0YRBSLV9Zm'
    b'sYR0sIg3up+HNdym16Dk1oc6FQ5bujgFtl6FSaKh80pkQcolXphWVVF1nX5wO3b980Lfn3oa/mOHKwuUBPWGAvk1IlRXF+hYr7o8'
    b'l9NHaSs3z4BxGdjlnvo8W8oBtoFL91GcJiZ+/rRH0/jSNXs/QKRob9dYsI+NHls6QOQdFn/78pQaV+ausT+Cvt8bNMN/yS3GrdHY'
    b'bKjPh01PS3pd+4jVyobEiDO+p72NttlI4TKT6r7V0vu26lqwQadDxrvcWDGdD4jn+uz1Bt/WSxV1H8+TZPVIHhNgw9e5Jd8A4grQ'
    b'u1EAJS/uTlRKxAm1aA1iHfFw28DgekujxXtrHOnXJWZSU5uFZ8SZLufnJtsr5N/KS0ICDhA4eFPz51iDEVyvbu/37uvcj64mumHi'
    b'pkT/8tbd/0jG4RHo8iHkmT8Km+DIEbYFi5AIuSTkO/Bf2FprTQP4NbPTj+ed8OcpdTdQWSJbEjgOhxf++J1NEiaSlirx1muicjV4'
    b'xgi9vyGNcqumqoPjXOkxfXwaU0uUBKr7u3TZbSmEt488PoeUvwmusmWLrcbjYCFp80xXLWQEj6kkw+o3UoaxH/XqhXo1BokM+7Pk'
    b'RVTr44wE+Q+wO8KvfEICxx9LpKQygABo/u1dZJGB0/bs0o0wy5jGJbUimJR7Pk//qLFxC8QGlGQ+pjIWCA1cDM/880w9NCPan0yq'
    b'HTMu8IUtVQrdXV9/DaTBAe0V7pkEeGMgu5qB0RlTgHG2MJ1zlLXLEmATHKi5qoon6GpR0a1O1A4txh0FLePANszO4UH8tje0TRjb'
    b'ShiUg5WekXm+49RsOk2NV3mJA4puKPwHEv8S5VnVURsnHCqNN5lDtnH4fRqMQoZ5lIPiRlzbrQG8KrD2/Erhb0j9uqsjjU8Ym8WT'
    b'84XJMVcwvgNPT9o1KarMBIQLqwa0mSccZoPCc/m5ZVDNXeqiZdTfep82Ke79minMp5F6CsvExhujQjdsfP8DFEIMDmCiz3/8APE2'
    b'pzFM9P7+Du9JdAFE4CLnZityCcoGuT/KvH+6S4A0QE/dE9kUS8JnlRLTba+AhO3CLUdZk5tIroaKHC/qQZutMZko4NdlNPhzEBZ8'
    b'KIZGD3g6DduLZOZb4gIDrm032kohYelHrK6YbC4PS+9sW/pBrgSoN7uGvo97ksffu6Ql4Uf8SJI/tDWe84xnz3G3dXP7PWuPvSyb'
    b'+Gz3GniUhFWS/NhAatqZh/VR3yd9mWwkeu0A+/c45EbIO55Xj4PAbP8TyUYrDwWZBmYmSaXa72KUeJWtfL3XKbUCpyRmtAzSE6fn'
    b'VARqoDxTsNdNYRWhjWDpPXIzr2Uvt/2rrXbJ8HxKpjqF5icQnUfrz63CgmssnnerQ47KJhOsuIaM9hJdXDviEVRNkFLvWAThOhyD'
    b'TzbkXeDMjmFS/ui9+tQ+dsuftT2aU/yzVX/3FxkjKTDRZadNHGRfpBByGH2ZD1V1032pIWDxCI8fjq7BWh2/U193elV9RtC9ItXa'
    b'qtrtauuIvPeg0Sp0dTmemyDyU+1onFK7tiFYjjiDiAqLkXiZIKaZ0Sea43l3P8r7kkjAwP69j798iPaQc3P184HJfR5nxv9Jqqhr'
    b'9Rf5jE/IP+Lad4WqdmkeM6QmscDSHhM3OCMAvT35OApKuzHLkRFsTD0551+VhhffbK6eesa2tKD2f008bcigaRXJi8lXGAq7NdnP'
    b'+zyPIoGd7yyEoqAhL6sIxFF+zOmi5SK52XZmUfD75lBpj6gIecOMd5kTlVbCilpjY6IMHgQpk61lumB8h3C8IMlhn57+RyiirOxK'
    b'o4lZfHcoYkUi++rNyWwbq/buD54lnAjX8fFd6No9h0WrrDTOh+PZWV7NEz+l1sSajfbNTODK0IsgEGc7rY8qxBtQ+sHAIcdxrIyO'
    b'EJehSPpvM7W0mLW6Ail6LJIrW3+QdTcw70pqIYa0PgIC3WzjvEzG2vjzeDv899exudWdajQ+rXge/cSMTFjEBG+NvlvWNyO+eb7H'
    b'xiETO+iavLvS77nijss0/cKvy3Wp0I3etxwnc+jN5xY03tfUs5e56ebTDhcxWWdxz1wh3yOUco5xzv0t/EjjWnpN2z7ANn+r6N79'
    b'hejN+URnM0J+axWENeIswbYsF/3/iaVr6oEEHa4Tq6XItALDU8V3vGwxrWxYAz/nAmyEDSfm1/qK7tBxMC+RDfu9CztL+pUVBjWh'
    b'dEf5zsV9RsT4jv4Bhtu3ggUy9OX5Gq+8YXb4HKEOzUWKdP1lNifRc15Ms845bv0kyp/hwicGK4Lkfubz+c3TA83fhEpoH7NTQthu'
    b'nRnbfbcVUNjK0vu/pk6EtqMrw7hy7wRKvy7rSGa2kdOYF8KsHrmVFODx83sRkN+84r6zZs9T0bQthYe6A0myvkJYncDTycp3I1e5'
    b'+n+ARa/xfPtBXNmY4IBUR6ttIDTnsgGLzJyAzbhFN5720lEORXkIJIHG6K1q3vD6XMLvyyJX5W68yxrZYqz8g968J3og32N9L5DZ'
    b'OYs+rQN2z0dfsZGpmV3J5JDcNZa4x8j+bf4eZZjsWAi2ei3nlX7s5W3YqHozpyHahd+8iGjXrpZ0VmB9iBngzZRFPmh7TKACJlz9'
    b'VNSXV64MLZ82UMf7TaTV3l/ZvivZo1d+EtFUdD8xRB7vuqw8QUTsPduq3Rh90ryVPFXBqpME5Pvml3lXzhD8XwaWmUY5WBhBgLg3'
    b'8kE+1IZ9NT+yo8Ka6i9tSehkHlFsOgHzHNMyHTUdkEE1AerC0xujSiVm/M59AyGrKifGVlGmMecn7XyLFVQEb1X/HsHa8dA4fG1D'
    b'nOxHJL8wM+HWDkSFFJQZ/q+naj/ALcC+eKzHIkHxcEJBUpEFN0usYIIA048XZakW4XnruxIMBhpTalqbAiawRxkvkIebLL/hucAy'
    b'fR7rEr1at0DMX645MB/WB5p1MWIS72rXGUcEGAuvCVtl8WL+gw1lQWvMfN2eOmLzjttBw3KPFenulFcnBx7JzgkFvP8cTAFBBqVO'
    b'YvBxoSWw5S6wDiJyu/YQIyYwnmYHDW0o7XjvQeVbrvtg8/wyWcHOeFOd+hcNKht4s4M+ljV/4UGDnAceCE30Wv/Mhfz8orkSYMzF'
    b'Mx6ox3SrtzrD+OyoGPcpVF8lBFV9KuS7DetHXuocjdZA3oupa9kPKiHQURCV8tRftSHg8chj1Xd/3C+ogJWh7kU2NSLlGnyYyy34'
    b'54nlnuSYbN0u48u/z141RxberWnzDFolWDlYHaR1dAFSJiVJJWBraYnhC7i+1H6ikRtJJGasxJQtsbhFPbJqw/C2eAsvNJKNeAPM'
    b'W1gGBJJpYgNbfEq06DOE5DVq8PhUwphvK6OSxunucDbpGt1Vly193edX8ePk/3MrA/vnenpyfX4Qf3E/eusjQmfpvQSad3Dldrdj'
    b'HgZblV5/jCQePF8hkz6DIg6gVcYRSC4qctMgD0fG3yFLR9coARN5gmn6DF0S8YN21gBdDpjwy03TdLAcmx5NAHpfuKFLTAQw5jmd'
    b'rPtkUA8apIHc0z5BTfk8pqFal3W9se9SVvrNXO3kW1gJDLVqkBcCqnFrwq02L2aL+bnSTwF+MCVNqWgAAJoT2Sgticc5AAHYggfA'
    b'09wEAAAAxwMrLxQXOzADAAAAAARZWg=='
)

# fmt: on


def reject_real(literal):
    raise ValueError("All numerical table entries must be integers")


T = json.loads(unpack(TABLES), parse_float=reject_real, parse_constant=reject_real)
assert set(T) == {"P", "Y", "Z", "G", "I", "J", "alpha"}
assert len(T["P"]) == 19 and all(
    len(r) == 3 and all(len(t) == 3 and all(type(q) == int for q in t) for t in r)
    for r in T["P"]
)
for field in ["Y", "Z"]:
    assert (
        len(T[field]) == 3
        and all(len(block) == (91 if field == "Y" else 120) for block in T[field])
        and all(
            len(r) == 3 and all(type(q) == int for q in r)
            for block in T[field]
            for r in block
        )
    )
labels = np.frombuffer(unpack(LABELS), "<u2").reshape(147, 108, 312)
rows = T["G"]
B, J = T["I"], T["J"]
alpha = T["alpha"]
assert len(rows) == 295 and len(B) == 17 and len(J) == 27
assert all(len(row) == 16 for row in B + J)
assert len(alpha) == 3 and all(len(m) == 26 and m[-1] == [0] * 4 for m in alpha)
assert all(
    len(row) == 4 and all(type(x) == int and 0 <= x <= K for x in row)
    for m in alpha
    for row in m
)
assert all(type(x) == int for row in B + J for x in row)
assert all(
    B[k][4 * s + t] == B[16 - k][4 * t + s] for k, s, t in product(range(17), S, S)
)
amend_current()
assert all(J[0][4 * s + t] == -J[0][4 * t + s] for s, t in product(S, S))

# Integer kernel, skew and current data for the retained-site method.
# fmt: off
UPPER_TABLES=(
    b"/Td6WFoAAATm1rRGAgAhARwAAAAQz1jM4ZZPmj1dAD2IiEbTpiYD9cQYeiolY8Y1YXYWVQHV9DLdPGRsZuYbRULGT6wsBxodUJXw"
    b"kK5GZngRu1F6tKFGRbuEolAycFDhjTz30bfsgnA5Kums+YXI/XiBYLvqms+kyQj1I2AV7fpeICOHgffv1mCX8ZzcdJwUHzl8jCfA"
    b"OS/ROjLWSHavgWxN+YVruk6RaB1KSTRuB4spALYacqWkt5rjuF/RikoHkPEMmhgYRWQfAJGdnI/Fm+y6j5bxghlGZ3qO16VfJfDr"
    b"JZ3mWRygV3M9KTcAyNdk/4yrmMMwwOqGn3mQeFS036lR9QAU8phTOeKvt+W+gUgJbORhZjibWg3uivpcPm1NTDMgRQweY9j1tnnv"
    b"e7vJFSOOPmETmwmODedtj5I24titUAvxuVUd1LR5oDpQ5TvSeXZaoTtsNFyDgvwFvm9M/naOgTx+qqtiGHqpxd8xnVNqbFXCkWYD"
    b"shzRjjWpI0uH8E4CfLuxc++olB36sjWly/js71+8Th2RHKcQvjb7b/8CeXUgQJKp+d31SqZCuXivf0XcQoo2cLY4y/ChC12wrHZb"
    b"sfCrPpsIEcDNPFgPJzbLcPUX4+KTNqaEwYWc8htskA5XcSAtp/WhGO4Zpdx/LL3TYkkeuLnu95/7xEFwOkD7ukidDhIH3uTVM6Qp"
    b"npoRmrJr7y6BQmhKYPuBuFUK2YRuPYGSTonNX59MGM0wbh18PynD29POqJv8pAsVTvBTd28WWTwvkKZ33FGj016597ZIKnjFA6Am"
    b"TMCKCPQZLTgoUMuHYlh2WAmWzlAYYK3uqifJYilc9YWscu7kVgpUVS7NVEnIGkCrvHLRZi91Ur5COKcSTr2aW93oKT4uVIuHhNxS"
    b"LmPCaBP+GHoH1dx8KJen9svh1CqjvwxVr6Al/Nu5+NKPocempwxWh3e8IwqRgUpXKtaF6D7opNJkBdBGBsXBHF95pXLi3h3mHi2i"
    b"jRTjPW0ZZ2B8Z1xDybpqKfsQdWbLPCbinTIN6J1262iZ2YMAT1cyjUTvWiTZA9fad94UflPrMq9JacR1r9eYQtRQaNFBCpjYDq5l"
    b"QcEDl2IBP+WwoQPbJDNsaXxVdXrZ+9Za1+Z+MSwFAWB/+34WyBHrsSnW/G67GSF6RWCKa70XGsI3ApXCFUGlxJSkg4Sbp3eMplbU"
    b"7/g1eY3xMT84bJAARvO+Oy/fZZLTxf87us5GriX9u9ufhqD7/eJ0YkWXT+It7hNm77q8q46xrGD1oPpB0sl4J8pcrPsxqFEfSNcK"
    b"BYa4QZ3WDD6R/neVTxWRwg2KzHjf7vtumsewH1DZusEa+DwiTJ0GqZ8Jyo+Sg311/YyYMc++opptPO54LTYkBcB+jEHGWeJB9n2G"
    b"QhtfZKc+m2Uh3cmBtHqrBHeFDOJ7FDV+QPb2Z82YtKsT2oRlqU4lc6E7pkAjIalug2OsvuBJX6GGGANLPMnaoo9H5x8XeHdcwOfB"
    b"OQJqYEgqz9Cux5QXBLRSTXVpRuvZjY49m+JN6FXJSpsH1CxsyU3+w7bm08OYR241hOvdK+2Wfj1LC+EYH/f4gbKMRNR9jBSueBnW"
    b"zxF5DZPsfsFjJLD2XqK/+MtpJbNoFcQpswPn1ghi4XJjJbsHx9XxNCpiFyVGziUOFsdiobfxPCI2/dmTdN7av4D+po8IjvYHRCdx"
    b"DG/5ucqC6b+6jCRFIEhN4DYynoO4VdYI6wNpgVEq2S80vTIkKeVz4UXk0j9TPJirwSPoBDNJzrgACGuFJGGVvUUyAD6jDKUwcuDh"
    b"4KGsB+kIKgXDFP8mQKGAMEb9bdtQQgJebV2Htnf32MFXdS8b7AZ1WUFcLGd3aP9GS02ZOHDldgpR8TDMvAcI7EDxA+KE+RYo3DTG"
    b"Arb4N3/T24HhVlj4V9gRSKLCRfvgisPblj/+r5Qmzg9wfJWnWPpTZuncOtAQXDIjMZJUiWNenYVWCLVu00ZWpAdvWvDgjz6X+xl+"
    b"5wsKhH+R/W0n2suoeTXyEmF5ob2VDBQRLqEZrJMq6wlk2Lr0m27vcfGY1p2jZthi+nzznvUToxAFC8NAfv4SDJvPS0EIU2h2wDCf"
    b"KooikccnHyB61W+LecNjRtXN64Ny6hCeYqxgXWZ4REmmGmmhrwzRH4VhFUjbl/OSCSpy1AABhDsS9pLqy8VHp5+qgDwn/1T4t5ys"
    b"DygcmYnVfrinoO+MNVFI2AXlGwZXUprfF0Vg0wPguRt0vunw7wqPDHLru87tghZdyayq62A5b1PAGW0/3DmMwf8EaJwbtdwOESma"
    b"6kKQf1T+EMAaGAPm9EcYvH2CMhDZtUOabOzQjgMwZddRZDeI0eJIjiGXdVXePcDqEAcqSdCS1PjDYSx79ZoLq7jfdpfGrceMXaLg"
    b"a4fFmIkKXeaNeNit+qrEIqHvj0A+6tyiWXtLHoTJhqB7BIdgZrddCJ45LLt+CBu6zNQrE/amjjVZV4XnauU0FXvs7WYZElUSGvIU"
    b"gdZw5Ku1Qh7aSeHdhTZr7b3MFTRFeGJhYYYiq78LxrqL+2rijdiYevpN3JL41y25GOvOy+uwhETVECgv7P65+yzIvPE3uxgml00v"
    b"q5CnYK+3rJQ//NZB6F/W+u1KbtJ5LvfHTUCSU8yX+oA2bw9SZ2G3SxvNN78Op92HWhSwz3UYyaWQCIA21xm+jd+jsGIMtdMA60+U"
    b"Nwryw4F4z/VOPWGS4Bc2eo9SzN1+4ssbeW9ilD9L++QIdCYh6gIWTwrVvuq3sy9QOq7Zk5QWTTm5HwF8bUNngEMmJ7AhkWRJW7V6"
    b"SbNveeY9OngBplKIqANo2HPPZWyvZH0r8C4dKgoSh5XL3XZPd0SMDs7fg7Wk6RKqf6+FS6TUNHd92ZiCO6HiTqxGCGexSs3hVmZD"
    b"vAWIsSETnT0VnDGIC8/pzXYvNyfINHAdiJtni2hofFoLuaJr2napqgOZGIjnYdHKrUzUgTZMzOAK1uDOPbT//qUyJbhvtPKoIc6t"
    b"MeMgiIQ0LjX4LCUInVo6l7YFBZGQXD+WA01dXbSPGxd6EaOhJPSEeBi1PRkAYKb8522r1bhOmQuRw4nNwzHQCvW9Zs8JWN1r4CAv"
    b"cY09LiNDfQiOHZV2pS3UeI8aCtXUIxnsLTdrQJqtd7td5SptJ65VpscpSZN629QZlIzB69HCIHniMdYuL6JwyglrmJvfgZio6klX"
    b"py6AE4BCJ2qV2WTqFdp79YZwrk88uTWKpSrY+07j+ZFDmLLK/nqnj2mZMQmcapilA2XCEn+NC+2rd1RghloCt3urBTnLw47y6GBr"
    b"66KiNDxmUzCy6u+doEh4DQMTZZ23MSX3/qaGbhz/QQEYvfVyynFdWNgIpu0Im8sn6iUnjF8AsCcGmPcztAVWhe12DAWHk2s/OE3t"
    b"r6AZAmdeuq53l7svhMQyrqUOdzVqd++QFIv6QUuDycw9Afoj0kq9NoaL8942ZJfWIJ8O/cWg/4WPFeuZCMxJJkxYBBGnFm/OPswq"
    b"GKy4k6Sqhk1aWQ0pWf9bty6PR7e3sWLUWPTpLYZSia3ydPXxxuJciJnSXQdBIahDhOpB8jQS+wZ0LdiQuDG/NnglNvMuzsD4jJ6R"
    b"xPny3Wq8KCJ4zsbOuONBZC83xD+UOm1mCUut/ue409Fryd+y15ItNCJcfnoDwDEKmbQ44F/N9cGjmvPKJg0bUju7PidyZ1ODi2X1"
    b"TqTsohWTeUrlPVfp233GvAtjMnB0FMi2S4I3ezaEQ5sKzXM+jnA49A4s9ep8EcL8APBEYIq3HMYYH7PcjaR9RMAo/g4rSCn+uw9M"
    b"0jzwu36JrafE04sJBIcv99g3yeUsjg3WBP5rmdw5DFFCPaoKQwWYGMbRRo/T4W7nS0MwW21H7bssO4P0Zm9BGbuwhGKkvskkM6hN"
    b"COfmuhki6GRfliHwQf7G+ql0ZH5OMRRGz3TJ73YbQMiCbod1xLq0cXMe6VYUsF+fWNUm+l+lEo1wpJHDkcQe7MRsbS1afPTPisRc"
    b"86wnPzaB2nfd7HFDBhKInrgwZMUQrKL6qp+l/29uEmuKxfbQX9l2WklYELDSJtfn5/bTy6HSm17TRhCIgC4TisyK1rU1TnR+FLYz"
    b"SaxBtTYDmOopquWhaTJa78KEiFvxfZdcTgcUVPTuamDlh9UKSUyklvXaU1reyPSEP9J46NhCCRHDSmilFntuUQzMhtwFrpFNA8rr"
    b"60jItcjmnPbqiGwAlGnN3tFTxNOODsDiFVjPixtKpa/VNfAbFq+MWdzunaVbzmtrgt0o0MOolyeWlTkzbKgQ09CeJlgrv+44EaSj"
    b"ECvqk4QyEOnDESAsjexYmmiBznQZxkL6EoAK5QvLW87GLoAjSgmGSYiO+3f1xEPpiDxA20xWA4DSb8A27zyHKtg4xUDEfxCnmDWK"
    b"qM5UBlYIf2J/HI//3nrxS8LOAtpiBOuaclfeTQt+ehkJ1OCpmvXL2NxMX40MJtTVXsHVwKeKn9BMuZRzAcqIh6bnnozoJSOixOmE"
    b"80y3bDiJ2KfUQDkV4r9NRWAk3xbND8CBlyAKfOw/jKTNhgkWBfZ/Arqnot2uK3es98c24P45k+x7n+tN9HN4cUNLxnUlrSHVDYx0"
    b"kLDGJC/pXWWiF0HuDl44k5eXUsbt5akG2liBxGfZANtSOAyxrIO1wGW93EoYWRySvs4vqozyvEyhhZS1rjCyRO9CFbhtBUVAmwu0"
    b"QlGBRcBqaEIDaks2cyiW1k2uDOv9Iu/6huMYG98sDvIkQSMTffpBX58Hy1AgkuB4YwdyaABGFMQzZHeLDW+0uXPGL9Bn6xz1uZLV"
    b"omXF+qCM9WUXKVjjBQxi2+2OEm2pH2YIpY6lWRwwniVKYZYWzEDeqgNVHyTEhmqiP8VMAkNPzijNYIerdQV2m82EKAdkdUSOYV7x"
    b"IurV8MQM3wBj5vbMJZs++9S2UYspRzXUStJAmJ9bbNvUxWpusGDl1HxQ0H0drl9rc1+MwoaMtT+fpqcy3Jgi9+0f4E/+cTFkx2ti"
    b"w9qNhTsXGMahyJoIlk+BrdZGNhUqGi8V721RFOVMPSikHFvi3w1HoMti8qgCLmJClNWWEBhNey9O9qjJV00QTNeasfnuSIimfoka"
    b"MqISg3tJFIMLH7j2OJC4ND4uwbpgoXAczQf25B+wwocmtDPA7i8MsBdGmsA2J/HH3koqClwHEheoOqLolUF5SAGtgGrvaXrErEPL"
    b"rXv3M358Yiokgh2H3k3PfWbtIFQrg3N76pg9lgqeEzmWGc5qD215IvPtXq0oYfhJEnnIOVdE9RWht7f5XB05n4j1bb30YUrO+Cxr"
    b"hVc0odQsGDE6CFnjfn+UHl4Eee0WCQUdqizyiwh2l9Bh1rzrbbWsMiHnHlvANxxhQYeC32dpUSna6kj0wiYF6Uleu78yJN14n2M3"
    b"b3re8RUmpN3s5+45wh64Yzla0zsVMMTlAsV4Cv647BpA8XsiEoHsyMXaeG4+YzOl4Hrr2DEj6STPYgnNc9hSjdQQFSmkqP0WdZBN"
    b"7bbk/IpIAtXKf61KHyJK8tMbPOXMeY/wyL0uUH3/G5jFrSuINUa9Wr5/wG1VYFbhv8NDRsjxtxn5uYKgFyUuXcr2PRLBIe6kPF9l"
    b"IuGu+u7YfqqsES0ZsHFmqUERzyFwzSUpbuedZIBsE6Epmcln/hl7YV/2JSj5qJVLsHFsuX51F1OIKueI9wauWdrX7aHml41g4uei"
    b"RUrhoWBtQZ+D/ZBczROK+7RiHd2y9GSsn/Iv5ircHgRgZyC7KJ5rfpaS8WkdvrX67mMt3DTtxYOJuJZbO6ORtmNz7Yo+Pob+Jmy3"
    b"+xmWTaFW6Ajd42RmOUDiBjqBPjmgV8aFmzUXKZev1Ft79lGMDIDIuttpHAdcd/7SSwePevNK9UR05Vh59DEv22ZoPoVePBf3Kssf"
    b"kOaHBm5cOs1MtPAJrwuP3PIb71wFYECYuqDT9dfAVsprq/etxE4h9fKp8JY4+J7Nvl9hcZB4FQ6tGlDIjvrbcGkIAr7or4MaR/Ju"
    b"O8GthDFB70dj0ccjtMwphHOCdqgolgagIuY3gz+xTfPbr9+N9KUyRJBkjVC+KR7nww+NryJhJSjtlWp9bEpBqujmuaDPl/qnvWBV"
    b"GTunOLTCrMpOpxo3jniJpcr4dF9pv5tDFUIdhuJPCuRCB18V4OYA0fADdQPaLPQvj2a7OXN870cDASsuo6lwY8wl9n9QHA2EY80z"
    b"NY/dANnhcIGu0BF34caVJKYrAYwKVAeglLXXHQi5QyWmrRm6hAiRmM27qAq77Us3xxVwuDwF9uMn8VDJTteV6mL+G0CBaIxk6WL1"
    b"Nbp1pgHywwTNrh7VCSSgaiZFCknla3x3edH+umMO0o2i5oIG8IT6D811brVDvAbuYCPTcfrhXODmZK5t/CPrIs1P6AvLcgZAIGKs"
    b"mLrMBWwpid48xevXUJfp61iBj0m+gy80GVmGhous+skwVSxU1uj3KytoOS0jfdIYHJQ4y0cxXcRLGRomMnz0LptqlTssBJz7ioR/"
    b"PzRcPPvUntIMXekdrj8Dw/BU64TVD8VhZ8rCqu3epL1dhSIv3GgrVRM8pzAUUJdYejUBjy6ANPi2Ee8IvkuatC5ltrgbXHWVn31l"
    b"gpp9K5qr4rslicpJ4meQ5umVlb16qBCXazEFGShaoxdHeCnIrdTsgi8kinb46927MThsmI7uJIgUYQ1N40dpISdWPjLWhqm72BoI"
    b"tFHshjI+Rv+SWOie9uGphFgKhL9VV++ZtFffkoG+sZ8WDel+zLavgDjbi7WKbkTPZYsmSe+h5NZ7WoybZf8RVf8dDm1k8Cbn8Dvv"
    b"u4t/YpG0gdljexm3TjNQCGKjDoSPts3GSx1oo46qxbbiq79kknqJ21/IADbZes2/h2OLjjbyKU6nqP7hGA8mGT98AKAv5/QxbF6Y"
    b"VqIyRIjQ5NuC/GKUG4SmVOJosRyND3vbf6ohLdNx+L+PHm2ipa0tJrWyuSTgu5vywqzoSbe5M9soIsY4LOdrYxgL4qudFGe4+l1b"
    b"eppQHBrwSPD5t7JOBCuj5A3/rfoetakncr+jVIJsHb9XbTsM3Uyski0sdb4JZGSBgqUwo2b7tO4VhWTDyXl/0O9LqekrMjQNNNUw"
    b"LPnuD/2G+HGR0YF0M4a/z+arf7zWS1qqeEupxd0Yx9LplXXzd0u+2k44LZuW4BiGMn6R3jQu9BzWif6vZ0P16tuWaGAtX43fOLbF"
    b"KPUEq5VWlxxE/aSRgXqp+92U8PSSoc8IKWw8txqdp7FEAIAPRyCbE4bvUOJBtc1FykVSMCXrk1TAWyRajtnDSPQZ6pQD6wasyBGe"
    b"3/Mh8Kq1W5hLKRxKh/VMklxDQvc5q4vqHU2TqkyJVpDJG4OQ0rcxTSxI6zhvxz457uYRH4KSa4QjoRf41h3S1bEW6SNS8+L6m8aQ"
    b"k/zyxjKbfGsvN6I2fC+7lOJ60IAerHGbL5QAh5T0WhPs5j9Mkpr7ECTTfEIcZSpQgMcarGKdQ0kletdb0Rxm2X8P9t35Jz/tM5MN"
    b"ZGXu/vdtrPi6DZkmBcAdhZNNeR43y1TqnlD0YP0Fbx5jJpQJTci95BAa046ELGabjR33J8AZBfRVmfxoIwxLWCySuWPhRmOi3a78"
    b"mRs67LDAohReHu4Iu5VhIq35K0c0wFSDpL1fvjjPlWsSZXQxXi2XiUVrNDF2NYu1ZrTpvTwQ+vsIK2WdzXcj0yM/lW2R8NO8XKw5"
    b"JZ0L9fcQDxSRjZpJ+giFWHOT+fjzhhYE5YEYLffamHyQarkoLHlBfwHUH8d46SPLPBWbGYO24XCoTZ5N0VbEnHj5dPgrDl7qaBLS"
    b"f41s/BCBYjNUZMXZ1bjKRjLZkKywMSXzW0H0I4K9zh59hWI6C6ygOuWM/sIcDIV9GMHLgDHmcqjlPmLoUxuwMKSZnxTpfbndLs+n"
    b"Vgsd33FzdD3/Jm1dHkbPhtzUUNRt1Ebu9FSMX91m6bCpocOPnxGJOFPdpQbbeHJDJ2KMsizhwC+t/YkPmuvFHoVtE6Xuoz2YQCdA"
    b"7g7HvwEjhv403qnL3ecdbYENU72tBT9Z5JiufhO6cbA9RfqCZWqwNwM1GsVpCBfZHDe1VM4XuvkM3g7j61Y+lYJ+Hpxry8Jx304/"
    b"9xa29FqUFwYiHhx7ReyTtmRasdq4cwSNybqVgjTstNQpXTuXM62n8MHtGoWPCFFfXrbGCADSL/6KdzCP2Z8lNBB2A+9vjEFomffZ"
    b"txrsWotEC4v2JlKGCi/nhV6mH5WXWwkG5B7l9Qk4wOwFku7bvF54Wig1HDQeMETOdaW8b57wmxYT6nO6l1EToonNNTT3ihYJuUIo"
    b"Uacl3wVn7uMm+7CJmSLf4wbIikTBtGSK9ynQu4uERmALez4q0hnTdPySCxd5efTsB4Nh/Y9j1Htf1CBhwNMCqgSfBv0kHcSjlZ7U"
    b"zlsoLi7OMn9V65k6h/QwiNOCGAhyx27hmbJSEjoOTwWv+IzHFqYUot9dQO4MqsRF2R/3J3pir1qQi7ATWb9kWqWLRPRLlcNmnMY5"
    b"D/4cB0Dk8nxRylO9DaV0k0C4cKaQWCyJbCpMllSBGYJjdTaAq+EMrOIbfm4lVEqJQrQIHstC8M3FIBk2x4F3iSEntuiZx54eyIG/"
    b"T3W25C8wjYSpRGTMcY/FYVVj3brlTU5kQ01pD49yd0Zny+DrWf8g9UoeqQ/mqBzPSr43lQrKS5/boMyK32gl3JIpSjBfXvAW2gXE"
    b"BLWDhJxN5XfuBSKnjTpoEZgxJpzBtb4hHU9hRCWwTHZeeYHFa56WxoGNHKODGJAW7I1n9vjK/kgBMdVCgGcz72bdeiiAsSxgnYUS"
    b"xU1ZY9NHntC56NTVQjD2dgMXjXIc0mbJ9imIUxEBTx+GDS/bz42ZV/RI28yptJtiBlwI4xx0oeNNe1eciQVdZDpRKGi1ccX+O54U"
    b"g/mchP5pejh+sisgh+Uvs9KzEWuvJ83kIYGKDhBVViWTndCPhJcqfM9a/lo2l2bXfZl2f3OuktCBMp88cmicpiVodUb390GeeTyV"
    b"JhkZBsuZ4A7qMGug22ZfySWYLyZhba6L6wj4KGLpvIFV5J2XhRjEv87fTU4PtCaaseO3I3x4NMOwqHg/7BH+FatHRV+47cbrK2cj"
    b"FnlSlZvMsaFAle6GL5AdKids3WCCCjkPDLN2J33LuvLHpC8wx2hQR6Pnan1d5Irq5vLfVY0OJTwbq/ouVGwpXm2uOtAd9SlRfW1R"
    b"atWxT8QoW8MEV1eULagUdQ0eQ2XWtK00+oS8mEAcmPJZkIfstTbkvub5XGvg2KFFuzwbG5A69Y+RSsx0lqIRNihj/wQZtWiK3LLv"
    b"zJ06jMTGvlaCC2WDjdvYo2uEYaWVw2NfXeqV+l3kKjChi0xnRyYgE6ZTC+ntrEMuTUhwFYJ12g5RoXajun6sDNY0Uyj9/ydhMv+u"
    b"L133ToIMY0LI7mMCU8W6Io17N/6YnRdHCWfxVoTJrmHcR0OtTMzjZ4jxu8wYjw57ORPnULK9ArsaCtrOAU8Pliib3yyzERpr7xjX"
    b"6vCCxzBfv8QTew5B7EmHjbmHvhUei2SQFWFO2PiSZh3dSmpSqCZjkrDhoQ8OtbbFkPvQhbnJMj88rTiWQvXgJ95uM4otnaM7woU7"
    b"MoJk9isvlMguWppeTbItNTCqFACGECimvPVecZhbn8pQZPQHbi+D6bOnXOKmOLFyMaSMaO1X4VY1x8YhFnCrcrE24m6ZWajDmWvs"
    b"p0+u5zNPI8YHh1i8OSMNXtUOAWVpuApc+XG9O/i4JR/y1hDGnJwug3rttaKRMhR13t1O7dEurBSdPNfck2C1iHuUlGlA0WuTWfTt"
    b"I9QEJHfPGYfD0q4cdcCIgNMfHXVw8YO/CCTn0IYAfIicJUVblqgDOHQ79ZMA75yB1Ss9UPn+diwvA9mTB1OZB4xRANhKBNmEoYgh"
    b"6maGNCwCJUUzWAtlRrfImg+xQCtRFTDlH99nfMUne8clyPY2RK1aEJTAkqm+pUX3aQq1Nrst1N5o0rtgVaW6NvxNS8DGchgY2bgf"
    b"uRHvXaNMlHgn7FnnLfZDIKG5izxEinhqBPO0sceQf0o0R7/lOAjxTy9m2d1b19noI0KzsODOBf4vPH0b16NMU/9XDCVFCTARClzg"
    b"xo2Stot/7tfZ+5W4aPSWCeAgR8ZDzAs6/izlRdEvCY9dbuP2vOHMUoS046vYoHmXENp+oUmnvH07uF+dIDjqRXieeQ8xFKlcJi4W"
    b"VQFokIDmlBAYFAAD1hGBj2W75lXgWiOisN1UAujBCqXzZjy/0ii5UeXeDtiPOeRUHvPKvxDfYzJI8/ucPlKS/psAvbeTeX+GPKiT"
    b"LygF/XGPKPtvpK4p2feGGkClq/Vl70haEoiS+2wYIJiZ/twnDXPWJuhTyw9BUH9vD+Q0B5e6JKrAr+mp4k83AGaHzXPln6CXlUd+"
    b"hYktYwQdJDaUpGOAAYD4lFnAaQ77cnGAv0iP3GvvLdTv3O04BrYyQu+GSJ5dkJAAp2RoUmhKcE1LFffIBsMVm3r4HLRiJ/VPeQOR"
    b"Pwe0MpIk3W6Iel0keaZIEnRw+K7bVrktSCDug7NCCvACtAFgJ25KmL/SYP6Kn7xT3jxkWGawciDAIX8NRrdT+mZBsfgxhNDqRib6"
    b"Szph307fu55o4Doi5APLiz8ytnZ8IUvyKItJWdutWnJZNL0/ZfBna+t8eO1rCSLXkOPgDrYf6fm4+3iFzVykKTKUQRaby300bNYX"
    b"vItAzha9OEIZJEh+/2qXlad4PsPh+rUWBkxdZGbDUTfiRstH1mCme9GkDF2ng7W01Yxu5rwLYzN7dBVvoa9LUshPGx57qEqVBEK+"
    b"amM1cjjEvEnUp1xKmWa9pMtIwYsUitIk9I8qJdCwP1sbD+F0eUTIfviQwCMmZNp8URqJeFVRiw33jUQW4RuAXDMkZdbqtwSd6nx7"
    b"PiJ9Bk0bLRx+R89PHj2d5JgqpDk3p8DsQRVF0tOUEjbdAlolRLFNQ89ntd8Aio30QnPDHUz7CcsogmS8P+LwJEz8KOaKShpBrPsF"
    b"gU5b28hdsnfg5IfnAhgLljHcM8u79bsaCdHRoHptuBchqTpNKG4XyGuMtvtd2Q7LyEJIU01azNNDZ4QgdHLqgGm+rHcdrPP2Ined"
    b"NEZPvQ+iomZ5AUcjNB20b4vEPFKEIxxAiCCbQEQdTbBgg5zfyvMQPBHCKimiiqOLz2Kv/cc3Lg55ICHbjRra+mRN6PCoqRt6ATN0"
    b"uo6fyZY+tS3M/jWgsd+KflD445rivuKjq+Ry6h2wwvAtNzkvHXpwLAUZ+akxsZC5RDqOu+fLprF9yFvvRraOR9Y7B+21C8HN/OEB"
    b"lkOsc/5YXspeu3iEbR2j9mFW+A6Hoq0XthOdavChX9Qlsmk9/fijVGt96insSG5Nt8v4EPzG+CjPtjPVychCE2u5nROIrXCO4XGk"
    b"UngSMeEg6sYcYZbzF976gqeQO6tzadDEOyiLODre0mNsB4D2acS4v0/y6/f0AGQDttFOoE7nh8bTyeFqxcktkDBURYA3YSdNBwyo"
    b"XV1nodtjIDPoLLt2s712mH0smmCk0/GnzZvY3fVBeg33zkuV5kAB15nD+EQtQ6LST91YNmAxJQRJJ9Esnh9TcQ9YGf8DQts3NdAR"
    b"DqRQdWQ202xR3XrXF/Zt+mbQAG8WbCxHBuzaWqDP8KqS+1XH+5kOLVWSpEJ8GdiGG0pymdyK7nHcCvvd9ryvu5hKTAGTW+26EvDl"
    b"RZIW/O9Y2FlacOgHczHXo5myAAROtCp7qSI5BtBuK2kn7vxGnQrDX2ACe/OTJ2ZC+DmmZGusYWZU7tH6JWZHosWRq2kdimdBTadJ"
    b"9aTmY9vca8ZmYlPQeY2hB88hU9Lz4/DZ3r+FENLVQzLbcDsh8V3s6Zibb3Fxp4WEx5ZWq6qQnOKDkovBcT+UQ6VC8iwzGv9ALvjl"
    b"9v/ZSikcT55Cbbo/bKa3EKJ3tpb4vXthv+Ec1GyU8XjTUHW88dXQBaAEdLT5kMX0DENNrLc3V4ChOsp49bDy97xjdY353IKSAebm"
    b"Vznms1GMwsU2CjZo9jY5vzfVh5ZvRsU9yh8kPgEiKX396Mmp0mBeJeJq4OYCN8HSH9FpIdgOFpankmiWEdCHxrGf4Dg2OkADEEJK"
    b"MOWFTcm82MyYL0cvEKwBRQVPE6Dh/wd3Ywm2MKEInrnDSkUU4N8WDE2f4MTa1z2noYN9mCq6tCz1E0jqZMVmZjqtVrN36/CiYX2D"
    b"t2bKE0Ljd0eqEhNKYgDVKvRUIjpwOW7jRUPeG8j0XKR54DGBg03G6W/MaohDtvHcoSemZaZKYQX3Gq2Wl2vPkA8ZKZFnNKohiCek"
    b"S8S6XNkxv9vTeg2mCoT5nZCKvtbNsYx4s26KfMOpGMrLMIB9qfBZqEO6idXPrQhrwFQXdkHujaudksrcfUJB2KQ9cvx2kfde0fD5"
    b"Cnv5D+LrsJxwcmMTSOoRiqEuA2yMJT8ZeEQovGxj2WLh7g8KO4fTSMc9BqOCcqPSj271oVKuKKUx7n1vHxnWSZabw04v+B4HAgbN"
    b"ap53oHOmJXwX9rk5sVsmD0VdH8AvXW9WkjbdLuY1PIQ/sZee90HVjCmQFxWAtVzl7YZ3GL0VzMuyLhmDin7+janI27yzTiF2yp03"
    b"4A580QG5dojjr6tSPUaucWfNOTCL6hlolMtIuyYemmg7wCqkHLHoLaOSteGLmUG+75xoyBSCipu8hTvqI2KzvLAuC5j2IV5zjDe2"
    b"HrOTr1Cc+jruF092/KiDMQyHp+gb0Lei006+cSubR1V011Jg8Tq+r5JxwuCBf/LhT4sr2ARwtIImGWKcfogggD8hIiED36OGKB8V"
    b"HzN77ZJOdLEc1jTkaXyjhY3IVGy0tqHZwatTVBCtvVwGvIJgxe3er4MeHhP9KvgtUziFwuiM9kRP/DLUTD4tZpiJoy+cARswx7kM"
    b"M1KHU3744OyfN96HgXEmF/XuS6JkadxyLpAJkFGIjbtm6V4GnPwjVoc68ukt+QNxxPdEN5SEwGHY/mtGhLZziAJXNi6Dj+/YItCJ"
    b"+VXhdcV7yIXYPMP0RVUCFEyTLn1XDVk0FeOb/7sFTCZ5M4XV0QgvB/mRmt0kWcnA9b16LcJhojO02Pd4JDQ20cL04Dxig6/mBGxf"
    b"PRk9gDe1IVAMVYmrtdWbPDVBtkoELwe7ahn27CKzvPCM77zkjzj76kNFqlpxQS5Ym1ZTBlKVkE7FlpyIe4G8jZztHoqRl1OjRclD"
    b"80Sh4kXgZiZPL/tmnkuTuH+M85fG9gr5Vp7PY2DlUVVqaNEpXjJKAHxFw/Mr6x17zJsWLrEG4TKf/aTSbEAxOVWCF90P2hvnoPUT"
    b"1F7pZUPntjMBRO41zE5VYrmbrrp7yD0vyb24jky2tGF3IOQGin5cm31xcOiZ/diGVbUfLMjL2aAh75IyeRSXfSX/WkoZCMGZvjdx"
    b"JGjMDwfQDwFPjLlYTpUIY4O7afByWtgGBvSOiGzS29/eoot/bwOWX50eQlu5Eg44RbWjepb5xSOUq3InwK7ddShD46+Xwd48FUVw"
    b"G0AykYWi/0MegMuy7W+5PY4xvPruYs751qHI15v5kfSjthKBELv8QB8tPWj9+wcwi2xHWoI0r5WAQx67yIn0DhWC/hNQghoRo7Fo"
    b"9paDcTygBiBM73gK6cPoEyDpzVJoweEbnz6DLf+hsDtxGtlysmkdYo6KnjZWv4vcddlYVtxKqR8sbPYHltqQzyBRgKK1TAJBPYF6"
    b"wDN1wwuMsdQsF9eG2vEc95wHLw85VJY7bWXuBztMndtpYkniz5ujOEM625ba2QOB+5JPVvEQZWzkI5M80PjBlW1GhWyRXs3wqJJU"
    b"8LlWmoxQgOoBx8FDpSzzZ8I8JuyY/FD1TwWxqXH8jzVTwWRDQfQaqDN+oz65QvLG6iVsMJeb7qY9Y5mVneTMSZIy5KSwZbiL/piF"
    b"GV6ccQTP9QUV0zpz9IbFxRyz/QPri/K5hRnNHD6JrvGqXhEyWr5hYmE5MND21AH+f/1TFn2kdXjlCAKRUghYKRrbuqN4IwR4paEr"
    b"lPpEhBAHezMUx8wWdPmeNshT1j8YS5gw0zWzwctrEOKewYzjPINYaBmiRdj5syNx/FHGb1rkLVvtIMiguz4bB/cYL4T0NbnS/HHP"
    b"RKZgBBM4ueqqaGNFffI/3QMtF6qmWImfhw3/GXoSWM/0xwNANZx300rLT+67gJJtiS7x0X5+9nFIjfaeF5jCXm3xRXX2jVVRBvWe"
    b"DusLsxpTIs+OwFW2hJqzlgzo1D8sW2W5zZBGni5XUu7auTEOYJXC0kbb9kqHfZnWnKvDNMFoNmH1S1d0z5TsIKuEWao3mgd2tZ6E"
    b"3b0oYs0Z4Y40d8GmL2xFIbzVEGqE9963ATf+agCv+almA7dFhQYbhK9lOYelEwc2S4FrV+Jo1dPiFCkpWhglbAO4kasKLkZZ1ITa"
    b"bq+FVuDBoRTu4kOT+U8XuLL5RCYVc4OofFdlJUuF4PhvM4znO0X4DI5hlu0VVwZz06QXgA3M3MYGJuU2FQj3DQcOAwSctwoizCrB"
    b"ZLz6XeoYk9PN7AGjuTYeUgyqRDfEMKkI1QKQD/wlpkYyvahzvwQs+XVHPwxckyrRcod8rkRJjLEY2E8wNClmccOV6ZA4IWsJDgfd"
    b"5olB50WnlJ9kAGqvjCzSMnlRUgTRF6J4GQP1LIdzT5Q0Iej45wUX9/8umqPITGXq5wDoLdPJ0UkNTO8wtEL9OlIk03QOsPEsaJ3t"
    b"JWQiUtXCCy/xHRfzMmwMtla1Lc1yoXvs2F/I8dGXAsig/hRU5hFfCyMKWvvQXr7SBycq1cdXggCA0eZnJVoFEQQx+xr6X7vKfmsh"
    b"8QUok4GCE8BK46Zrx53uugL0vj1BjWd0RRlrkZ55QyWYONbgwuPj8nLUxBxmgMUfeM2ZRfAoG990mRkaKgtd1b9FAcduu40wPJfw"
    b"xooN88xkkl3epCkSGjvy3P6W7/2Dk8RYtaHuO6ySKivlmqdIosMXCCXNfta5R94WEKX9eALyrFf5+2j1nl+45uKL3+c2IhV/oW8f"
    b"yBr3PkMS9ddLxlChMJuiIrXbLWtDRzwwnvsgi+ThrYklpot9RIAWE+N2eDJBw+W+DkBXb6oUjwhYqayAL81rDNwJLi1wUbpj3ulA"
    b"YE7TgHYg0W482o4NWQUvO2frZBCnI5JvxxHbzILTi7/F/UKPyxebhld65KPH+Nz6HGDyrKAY4pviCemCINtpr6i209tEBQuXsH0+"
    b"ldLhG33XoeZVo/U6RY1PK99zFwsd/YxNO5MDbNfESZte5ex92P1PqDk6GQAQuB8/OAEqc5KgficpCARWxtoH4A9Y0U+pC3xABCP2"
    b"IHpY/GHj2zX/hMzJ9wowi6wP8AGXa5LLR0SCEnIvRtn/UBJtZso8iwQLlbt+s16A+A9110tU6cU/HbC3ut8rIAtwulposVu9j0CF"
    b"GtkQ/0cFVz2dUu9P4+mXQVGvOcGnv8Ajgp7p5Hg60/kvUU2MFKxgJO3ymuWWr85HzXrwU3UYDv1e+R+gFjUI32YuI/cMBhcONLiK"
    b"fV0N4Cy0/n3/HkR+zLdJbNeHxmCgSo+4FIH+bVFEUAxANq69ZqqjHpwHY2JrnPjBSCvNIZDtJyd5G8Ys3kNcmrUUE2Jdz7qFGy0j"
    b"pFj+hLM3grFh+dCX4PNf+jLsoAZaDrEsZGvhInOjsgJkYCZw7+grlXRuS705NZ/bISCMR40TqOfsl4X+6v3DrAIvdgWsj0S5Lxe1"
    b"9jg1Mf8vR6uvTi1kzL2pj6D3/VQ5ONqG3kyy9REhhFzdhYWnvE7URM+b+JFgzn5N4YA5kXIe0loheuG4s5Vf9zyrZ0O16lTEQMJw"
    b"4JmmFGS7WJ1S/aVtbj5Q1HvWSwyXahH5idmGCL+wKWBvaeSbf/1hX/WSYQfmBeCKid9nwd2C8NTHzviio1jANjKkUO6veRd8Bzfl"
    b"47yyv+G+shCBhBhX58e2xKUlyS2T46fq5Le98oVnCvFg7Bng9/efK4obRmAVUs6RwU16R2RwN+YKYvR8n4X9sruACKvCxAVWFwZ1"
    b"01AaRYE0PspmslLTvsz//a4ubSngxa8hPwwfoRjSIBR03cSVRfQqbU0X9Dt1wMeUvnTqJpZEgEdDR8KewZOeO+M19jB+S654qAKK"
    b"ApzQHqt2jKvloSq4/ym5uilkx3U+SUQVmOkyh8Pal36AdT3Ssv4qhZwqOfpzUt/lGREbeHqzlT5iyg39+Ss3enPxIj6T7XvqLMT/"
    b"3SvcWtB7Hm+JgXpEPBv6v9rPdZfFWKtowjWIz/mjvmMbeWTE3ae5T5Xy0VuXBP8ttOo6gAe7P/6Mny+hexPEGoEdh6TJNUdkZyfg"
    b"AGUWp3NbZ9qEQcxYGjBiCBXrVypx6vh9Uo2ZQjExfHyYwW5tgmglGOV1YEsakZOBtiF0ZbHv+D1m11mwq2S7T8TEZiJRq+WTyuM2"
    b"jwssV5xl6ivoDSz1PSbxKeAnT3ofhcqz1LBJAxjF/CMXfiQl+sg7HrXOp7FMvabsC+mqvxHvsN2QYDoat7BYRub/WBS3+HqaFcBP"
    b"XcjIj62h7d+S71tk2JuBiPDcJrWfT9VljsPv4DPpXAz2tXovYKbZQSKWVxbhvwude4gCEye9CQF50A5QcShX4lFmfPTth26g39sS"
    b"+LMPOcjevI5Zcr14r19B9PvRKijqeDeZCojlPy12jiQd51LAwnmAf4P+KVzvsyKs5uR6gioapZWnMNxmXK+ygsKyWgbKfddL7tbo"
    b"YQo7iDvDj5MkzvZHVDjqSm8GsO9tc3OemuxEAOTfY/Pj4BDihnIfL9R9h2SR2Arbbe3hM8BkQRlCmflTRHnPiR+EPpF3v7dlsEre"
    b"XDDzLTwCw7CgAq1X70pOrJHmjIDtyAde2UyH4v43DrM2APJMVEUVezL5emQtXdCEfZFAxioGTH0oHHdyzi8Y7IctXbK58vZwWU6e"
    b"hjOQcn6ZLXvL0o2YkHC3MlzALW9KyBIUb4sM41hRanUlJO3CShTSTV6wMuHZSeKcRqDA3/6FABN+A7yqaAbs6gbig8J/jV3VCYGW"
    b"KhOq7kBz5DyUOIvnZNYYGqcoMDPmgGh9fXxV11z0lbs6mjID8MO4KjGsq/KLvlasZqAReQKwKJ/z6Uw9KSC+pT5x7pgpKfYSoBjv"
    b"k6Z6UijDqS0X7ZlMzSqiGdhGOgy6MiMIQWFEVfk8tx+CabIWhzIer0NP3WcbjeZmf5XMasRZkvYo1QudY2cI16nTz8YVwIlZ/sWj"
    b"Lk7oUy8rjrJWxI+rfCFvxAfq+tU7DUallTsLZJekShrmqv033c4m0MtuB+qJLpY7ySHUKtsGaPwRm4TX6LHBOlW7vhVj8956zqY8"
    b"a25Ky9VTu4aIVW4SHoHuzfT6dFcjl/L60Huw6tQ0fWDfOPDFkyqaJPpsvJVQgcbTdPldwetx5u0WIQWFGYxwihbuFwDjC5WXhbMv"
    b"FksIjvzb9NqRvSyOrjDPjK+Jg1omSkVLCJ4EUy+BPo+PTHmXaSBsVfpKTPOlanzCDNhGmbb0q/Wi8Pnj6zIVo8ARx/kAAglCfIxj"
    b"LwilbmLdq7xChCFfHwkIBzkRb19c0PoRGpMLVHJ7Azs8G5//wzlm9HcX35xxcF20a10eq3nQccxwuzwCqylXm1dN/1EE+8GlzdSB"
    b"R/huYK70zuODrflhy0+mpadIP3oBK7dCyiCZK8LPavigIvHrCa2HiQlfic30hArdNFRtwtpaWWL0wsd5z39HfCCv8h9YmeJ6KLja"
    b"ndpU3vXd+bgX2Udo18U8Oa8pFB2Nii0xI23fKmI39sCOdkQsg1yXw/L1oiApBou53X9lfwV4FXUMjxWnelPviMz7zkj4/wVeKqYU"
    b"fZ8ZSal3AMRpwGtvRP7MtS8zGdQg6pE2RwPF4g/fxqDEp6S7wl0/aorBDb+jAni5VUo3h9kcG1nx6Cmfn4/S4pL8DCF7foTTEP0m"
    b"7+81LSkhSvW9FZrteMSgPM78CsETXYPG/8qslbgtfEwgznV65VLZSL//zrlQ7r+s0UvBzPdTd62u5yAXRudAHfnsr5ASoXjdZSTQ"
    b"YjWmTVXKIMfq6QaQsE0tj/amLBQCe8KuzZr5EHUH7wMo9M7iHg3aeATF8Sp2AjX8VbkKx8756d7rMITD9rZXrY6gaDyL4WiFzrof"
    b"0tjFfvmG8iPFFfa7czOEc6L0ro9/rwuZJ4tUI2QAETHsn0De/dCqCFSrqeJZbpTTyM62kdyqu8kwU11VgPLkSIIX4FuWsSQITUQb"
    b"DiTKVmM+FCd5nA5478/F9uIms7ge0EgB3DPBQm2QX79rDXqKTO+mcudjxb8GzFwF8DIlCBL25cx1RoqrROzPyHAoommjgASKxup+"
    b"q97ocoICRHwVsDnB2TvcO1v7000slQx4FflQUNBK6jiK7QVZDc1jJtyhY9txXHPwo57/DCeKwKyituBtofpiPstaBzEF7HcS5zjM"
    b"SULigXRLmCPZnZWabCMwUjrsO17MvGVSZ2IocmcRnc42xDEr0Yhk46he4Y4B0V6G6cSGt0F9s1GvJIQknjdczFToljRQMyN2sq7e"
    b"Ab2azzCd9OlMADjRY9PyGq/fwPLPDKGGAbHWlA5EfNeEL1nc4OzeU6khNVIsfDX8fWya+kKusMpcogJpRG0D4aW0Uia8YK1o0TIb"
    b"b0tZC2ElL7SYnFH6ej1dvKWGzmUlCVDF1G6QHCUvxOeyUJ7+Nf/9H7aeXF+0crf7x3QE8/3w0tb9Z1oPXkFcgOJKBvpK+sXLHIEy"
    b"6ybBmevXHs4Qr553w73+fwIJ0NGOAUCO3GM0y2Hqc1v6rNIaW1Mml0O6TPtw49twFnEWbwC/ntdpGvl4JIXSFYQJKm3U1eIbq/p/"
    b"OVU/0Sv1RYCJ36SafsvRTzTVpMyEJWvD58z5STTT6JDOdNFsTRkSjCcS+w5K01dHLP8dWPL4g10uykM/qb8l8KNwIZ70cpPEgxo+"
    b"MibJNVSilWnEHR2xXgeaVruNuc5maqXVUBsJx1aXXrS/Uvsn1NI9zJdxLx2ZguoHab8KqxjmqlXna5RhmnCB+6ZHzcnwoG7biqo1"
    b"G5REBhgvvtJgnx/AEqsk52lmCCpqIwhPu9OkdwG2uR1iHrBVz+CX7kYSCzSyVELeDzK8lUX9frH5dc/vdo8ZdrracCwoZtHuJffz"
    b"xFi69mBm5zbB7FiV+bZw9yzZTQXrXB2c1E+b//0i1rJNrdSyFtYOcujP5+eyTJWaaKCu1B4+4y69wYvqqM6coXYIcLl8/9oFIBaI"
    b"83W4/XwdRwPjl/xFtGGkQ8OIzXSvtNI8ASNyaklfFHQLPv72A/pPPT27jXBhVg9Jl2MIG4yh1LzmEccnDd7fqmS0YwtdNRBA6Tgj"
    b"uWBbpZd/Lkb5+VHRLIDnyOvCWC8NQ9ugHYKNoOKmkloVBp4e2C3WiMNyXtox1eSUrtWFWGDEpZLhECsvANi/w6JMPZWt1QJkyoQu"
    b"/Cbl1bJ36QNGyq0kPiQQGttyyyX95e12p03iMv06qHBZZVO34PlNo5gxlJexhbtW2Iki/U7e1jmAGJTdUf2rIyXG89eDF0VXTdpO"
    b"JrS3EGvSe2xMf/74cby68J89RPxryY448aaISgIqThcOf/H24urVqMDYoLugQ8Zb/QeBS8ee6ToKVArSzPoFjPCLYxy372L6sHmh"
    b"yO4n3QVivmwXN2euPSZM1nEeoxApyGtWR+tm6VJbd5DjLg0EA+rpvg3VWmqgS34C+YDBhXplDesBUZpAoEoVgebbkdxWJEWGf/Yu"
    b"LQ9JrhYikCwx+n8DCSSKUGzJMBkKOkP37BBrFr19QNoBmnPhVIhuFGUya1UFeZgAi+z9km34GHLG85VSK2GddiQzs6nkX+4GhWip"
    b"wR7apsX4XQ8uT+BpemlBsNzR6QGjLNcNP7ySbjFRdvW/W6nBBStKwLNfWYsKWUnxBaqNw3xlFwlbs1kHKb/63vS+093a7R1ctX1U"
    b"KtuHFyoJHzi4dzFN8WU3AeL5h0eKizmFWxaK0TiGgr+oT8cPSsBCqgLCUPjPO/iWVqN2ZKmwU9BXcedgEzCziVXoQ7afVKCNo/jt"
    b"+cubt8W+Pl6XQGHGZM6x8G2+WXsvkBe6GkW+2n+v9LlwFffbPcjYfUG+35piA6ji7RS4vWE5zhrT4j0zbuGPeVUQgNnnZ5iFZOQ7"
    b"4AXtKB5BrOtanXI2vvLTTo+52HT760H2s9l6JPRg8T9D0FQLXPtHRXgcdW8ZwRDCUPUtkordJto2VXJdRki2Uc9jS1ldq639HXC7"
    b"JQvJ+1oUpYRtVFOrSm4JWYZCNGTBO6xDf/HIHJztvYL/cY2hE6tglplMA3f79vz5e7CwCyu/lU1tXSM//JyZBwLHIJ3y1pHzuzu8"
    b"B2Xe8mh09GAUGHwNFIm9Q8zMO14N2JZiBdCtOWrRLk6/DMAWAzFEMbulrzE+wmqAawx9hfiMnWk1Rj50jTIWdvxaxz3dSPH3UhN9"
    b"Ud2gICQ/ucs2LnM9GP+kmCpCWTddlmSW8sDqWrkI/2UAsKaLw+6HtCaqZNiIefW6pFRwtE5/WvLrnw+cFcJWNawby9OokRpkSEky"
    b"ptGKY/3ljs/WdAYDEwMgjds6ljAUyeLd/4NTPpCtwu8O7JiCrcA6GWytDn1v77nZrzYLUDJ0XXWySndNvKi/dVPQaGj4hioBqg0I"
    b"MXwT3+Ktf5QhJdnnIx9lggeVttYOrpCiTdz4ea6tGGUhwtYhSH+XiaSmAQoT1JW+8v/kNZldx19SIzHj/3Ueld/HkfpIWlblo4NH"
    b"/fvRs7T9VmXvzSxwg0Ok4BJp1qxC1wNamJYul+z/JJynmtM73P/NZvhy3byvNAmlpDy1dSkrtxm5u8mK2I2FBwVuqRBjfH9VEryI"
    b"wCaSpZurYexvf4B24yJ4HYCmDFo1kCSDGtRUQg4rbuIyozqvP5LiOnPyt71VMJ8C8cc0aQxZy6kCWt5Cu7/q2CgYYmWKyzckKjeM"
    b"9I/sY7AJ70FKZUxTKKQ/c3ZaF1rYt6fDZYh/j+/nkDkEX1+6ow4PpblwykeXaz+DLY/qkAq8owqUbAoRzgJpufuJqx1pw6ty8OFV"
    b"zsAczSM2jjzkLOkUy8Y5JC73rR+yb23MHgo0/m/Lt/K3OugVBSC9cicvogfqggpH+JIKFwrkUdGB8EvwIciIYaPspWbf9dY1/YIg"
    b"JTW+qaeDw5lnrSeYwJfT4B950PNkM4nUimX+P/bXsyaJTEbrv+TRy1rD6vdVj1kG05ul/R0GZXXhGbiL8WwHUC8NOB11P72Lp+qn"
    b"X0s/J949drH35LZDfs29kG4iyBlRWK0vWfYgFlLVTLQKVSBWJO9+cN5oodtgvV/4cf/Jj/Cvl2KiCutmg6GFLj8nrWP38/G6WH9T"
    b"JC/wOYVkAKaEV3FXRUoKp0+RH2L/wg/EebqORgD0JQFY5sVJvXQPdCdaPI1K9hQUJtKtJSH4krzXK1SJAGTdUYOC57j9CIDAEFzv"
    b"+jv3qYMaLfLm8mSwCvi4gQJRHyFB9Hiz2Cc5b9hg3+VYx90DFQYNsOWOmCIru+4nQHCpy5Emkk4/08MDhu8u6k4hMD1VP72+dpdg"
    b"Rq5XL+lOtrd7fYHb8APj4d3XU3UzHVEVRaHEQHaa0uhjDIq1/+dawJ/SyrttAvEFlvp9VzRCEfK7kQ0m7285+iIo+h/x8TWXPDVX"
    b"WaZXSIRmMKqjuVC6vy5pQblECa6I+l10XXl6xunZWXMvAVz+YiPbsB8wV7WjDBoVRZ3qrGd8/Bk/sJY7O1pbkxQooPlo/bLKhVH4"
    b"nUuNcnf3GQ6mB1vsk4pQFxJj7lkcqV8ZiS4nkcj8c36a6ICgOwAG2V5D/wbpf6LIBeO+kDhLId9KbOuLpEoAC6Thx7DhX7YWIdN0"
    b"Efsu//qns6WUAow7Xoack2aQXwGuWnx/dYtV95GaZxp6uRQVgYvJO7SmRp7i6vZVbAoC5U59TGvwpD83bwu9aKyGns0TjQV1LjRz"
    b"ZRx0W6D30HDMbFwsfoXT1QNCrS4NPCCaumaXDYHxFKIGNNmerTaGlB0hC0H+pj4CjcUOvwu2QWS6/0zQaT5Nks/cDhVwz6CBMQJh"
    b"tg4BhFCrH6s+VLgWaqdKkO+42YXqcimQIsGHVrmj3hOPNN/5VfdGPG0M+IolG9NbVXcEWGmz2C7NXFOjv6U1QmiNUTLSx+2+Yqde"
    b"VocCPYVbgfqvmrzdgpQSiqQIEBqbn+1ZC5PZfzUoduIu/s3utV4n8yfVH2+YXX8NoZgZMZukG5l/kBizuxDpZQ98/AF9QU598tWj"
    b"OIk7Oxk+s+rygAVV9f3Uh7LJH9HSIFlIfVbLqE+gK/QkGgOm6d9MMtBJwBuBu7QxJZeZkqluO1Yv1G09ZSfvgJba1pBYc55gR91b"
    b"Y8zH/N5PnGca2GI7MRHztr9Dasdgxgue9zNLwO742I9V6/kqs4OwHd1VNnFmTA09TAe0t+ducB7By6wI28+bN/dVnmZzhdEHNGo+"
    b"9/bRuCA6CKGc2AYBza04XIVhK9zOwmpmwc9+8mqUR2waOaPc8aY1AydQQQHv1dd7IzavGMGLqBjxe0Vytf21/033ovh7ggv3dnvO"
    b"/cYLumxhqCYV+evrpjGkK0rUnUuV0V8udA4UAgL+iht/otty/dWPck85JIxfjeGrNZe+OVtsh4mzxT2tGvIJghVmVqB1Yndxlv8+"
    b"zddqmWuTjm+MrCIbZqMtdpkb1+XK827XYHPJzvUctRbaSPvlpfw1auQlgdP7bUUGC8SmlDcJGq2g4H68K0aP15ZDQUEovtNJmRGI"
    b"JYutXX4PFbUbmie/Ulu5P5bT0jgzgG6xEZxURUfGw9fpRQ0zypG0evrHaKnjHj8k7U9+4993FaIDc+1d+uOPUp1NE/tjqMe3s0U4"
    b"cQKH35pJI87tnzz2S1TXYyHsLeGwv4MuCvy2j93XK4mIcdm3r3gt2dAqs6jEXkawq4kpSeEZ0xIFlt0vtp5nD0exdK4YVC8oaBGU"
    b"A9Fr4f683tTWhO0R2AksIMhB9zO9KPW+yiO0H9Cag8tMyGH4GVrOudB5T3YuQAR0E68M8I26zTpb2nmE0XB+D2Ar3D5LsiHyQDOW"
    b"J9Q7j0Ro6Mlgxs4OoPuk+5tulheSA+w6V49Jb89mIh1jtrkRFde6llvAVVEbnhm+wDpmpsdtADYGHwRaoGfDLSJ91LGIw/+OUtVQ"
    b"Zp5LsNaOTHJTcNVBSSuohmjXaMhnDFc1GTXwxg14Iqmfj3twe3HhM9g/hJ6kKPHAH56vL9gqFCyi5YMoKr7z/q3U+e+2jwOzErV7"
    b"7Qrs4BOIItp/3Ai5eVPYKiMYNCkbERNo5pJeAFtXc4BGnDn5HNwkBazWALoLVK132OY6JVHOTBwuZi9qdR5lcClM2iIvgtoSxSip"
    b"eoHVB0lrx3UWwT9b4vq+zSLtSXCn2zuQmHd+vQZVG3w01He86XHK317qkCwed4YddZvOsGeQvw5dL2DHCnPVwhkyMLpSothitXQT"
    b"hlmRMmvNnb9DvDo4oYRt+Z6TayjKI9S5sCAmIHFz9VG/Fu9z70l7HbgqIBZBL/0PHNgdO7vzV2LHYCWI5bQnVlPnrGq7pJZX/Ev3"
    b"6yWRTqRoMCr94MfeJsLvB5ocF6sxQ22eAxlA/u4RIiG24j53GQAvX2+LWm/LIoTxlECakDW693N/5hW6xuZyIp7z3lRUNE2dkBBd"
    b"hYRnZxAIcjOP3/Umi7PK6hYgULNuMvMcSRKoEPEPo05zYxcPUtyaUG6FciklHKRJgxc+K6j4Vo3Plc3KVpd6KeEQfkh5jLIlnNbB"
    b"cJ5EXjaojKPW9zjFKIKRoZdQVrGbjlZqYleKa/IH3Agnsdy2sgy7ZKr3tuV67ov/hnl3pGTnBmlipozYTqVqRYxHCXELio08Esw2"
    b"CsQFv0EarEURbDAWWtAygijVHLXlvoHqH1pUNWkX94tw71RmbtWB8b0xkrmFpli0PQlX2F4Ec5XlMlol+hwi7ft7WJWL6VMJMqPm"
    b"IdN7dp5zPYuZavONCISVfVJD8p8BySMdx1u37PKt74PsAWOzlWEGgcZuGfOZ1vpSkInpHhV/6n0VwmHQnDY8c8kuhtOlCHbI0t5j"
    b"cZS1Nb30rYHPH1goCVjEWXHY+WzXKk6bIX+is3m7aXGG891RcY0xzLP04MdjGlAYRG/eTDk2UcspD86RVnyEo4w1VfBD6+9YHe2P"
    b"0tVQ+6SLmQQB0utQX2iuGxnxBxmIUtIRPiqlT80butgiTMwdqxX++zBMQpUgFCL76Qr+OCfYvcTO9C65Y6z2LHBIXJZvYokIvm7R"
    b"VEic2bvwMD6/rtoa09wis4Ts/pZEooXICivXTam5Tfc3EzOj3aA2ORzUbXcrTN861eHPwgQsvAOIJFAZVOsIXEw6APG6HNe3r67D"
    b"lFk+j2lfYooeXOUoijtcnJCOgSPZxRKzB3dIHpWy9/8Qg/4yf/K7GbYDeO6nviXrbln/5KNPURm+0KHh0s32gIOHPfQe+7B/LwDi"
    b"nD0rvXCJ2ZM/6Y4T4KAvaaVdbODMVe/E7sWcaP0ugHthAF1z7K/MXB8xiSMmRB5fHMXRBw90sYBPHK0BtWTSHdwwZ19nbcSJ58uH"
    b"M8LlhVnBTlV7UE3CVila9Rwb7VBLqYINICROxAMbbQiyrYEvqzvvyt7BZH0um3aU+6EvbcsLhrUqr90k3i7cKE4WEwg2Pybxk/ey"
    b"J4M1cZjJeeE8ErJWz3LN6BCNzmLHg5s/EhSkqWcxAwlQIV2YzBYJtwdMxckmNk+6k2P3LCq6XQEYEDtvl0gmX8w8IJnmVt9cVZA4"
    b"CqkfCaddE6H9f/05vtRFz9PWNbWVwUkOq9Jrh1hhd4DndSCm4Vs65/RnKNODqVkcGHEcHNSiKCIrex3shN2rNB5hcS8WIu2qCqD2"
    b"CgKWdcvhAp0LIsJaMQTjP+rzCiY+PyIvwDn6OCsIkAggszGXkxz9RxoCji+D1GuKvNt+KHc4Uwj6/hIjESyp8EA2cE/7Um6qPWsc"
    b"5md3bsgV2M0/IvzWkJN4tnzUcMuPZHz/ashZGbcBUVwpdCVo5+6fWHQhTxLryM7VqFKampFrr7UYt3+TtbucQilW48teE0LYZj94"
    b"gY4G83rqoiY7t1qS5B5GkiGSP1tSdng7ItvwoC2XZFYnUZqRHE907cGD6R2Oo8iLY16lAITgdGayl9SJy4KNDTmYW1bCwzI0NOea"
    b"NXOjWi2acrciT526OkQl8LohOhq1Pki4x3WqSKH5eoWXcqgztDx8ET+3xNnjfc7jBtJm+VtDpg8kBBQcd9JqMcKfyPcUadgbjRWW"
    b"qKPe0DGxzMv+9HC1YX+WGbLAqfBVLIjuNmMM+WbBdlqpohdD+mkOHGaU5jotijkkHLm5Et3xs3wv7vmEfHkhJ353lZX1u103SMv/"
    b"q9oR0NgPzdpeGeftqFqFYZeddVkAydBtpYAka0aUM17fagkFOvqiGdrJOrFwgGh/XFHr37+LOtA8CjpRzy1dua6Pso37cTYsIeAZ"
    b"f9cgq/GBxAEwdwEWYJZ6SK6Olr1tzqnByf5535AxMAo4lIsAZBdsf+eRFpfwIMCo6yltrh6xG0DlOqtlSBmcW1TN80P9HPJYym4F"
    b"2NZ7EAKcoMih4nSqc/rA7TKZkwUH9hUw3a9oBIOFELXWESqldEWwgw4jSNJxYBeQXHcE6f+I3hDX7//GqtEb3UJF9GQnDOb0jhrq"
    b"VpqKOYE5FFp6RA0wmzhzt/jfisKuynzebb4+AYOFkuqSPIFQlPm0QyskVECzrcaHtmE1rK1W4yZxJ6qQVmhxoplrV5WIk+QZ0O1E"
    b"jNEp3wS9+mVBIyVkkkEPQCwQ1SVdx6HeCkmdE0D/GY7zgdSA/U31cb0QGLnW+rl4u43JZrysbe8TQ78FU/gowH12oVA5svaV+Mtm"
    b"gdPmqf+aRKl8OnNlgB09IGHU7Z9cv5zdm7qlsIg64m9j4t652f/XGuiyuEx1Vg7/8GvHTwcYDskatjxhOjPlHHY4Nh/Ww45Nbb9+"
    b"Cwhap0wpkSWASzKNCt5Oefpfbv16YcH8p73MW7E0JOsTkYCQwZE+OwCPAIz3pYUAv19NrD5tFx+zQ+69m4qttUfVibFxFn5C/fGg"
    b"J/0gwkCsfgHESYCh/3lgGeM5UIOQU3iNLs/TgfMj7+y5BRgDnoIumnwj9z6j+fAeZRjt7nxuR+EmUAQXb4HkTyXH4H1eYgsVxQgt"
    b"Dkt0mDCzJfLRy6MmBmeghLFHE4i4Rsp+vec467Vy7kS9M3BXG9eRgEWJTn6ym7aBw+QD5xDgD8YJ0eW8ahwFf4Te9PYRugXe18Bv"
    b"AOnszpyujHiswqlYHC8tWSDlE/nDdHXcO4XpWdEVm07Cn6uE54o51MNx2OL0qMV3k0emtmJUkwdNtsDHDUOIatYjiCf4hIHWydwk"
    b"k9lIP3JCveNRcoMxhD2oznmq2mDhZ9c6R3IVzp7BlHxIKSLecXUmIdyhtiyD1+TpSFJssgjSk/sT9zBhmELTFasRtf9teSBqgS2d"
    b"qYSgaqRJM7lispIDhYyVGsOFGSq54mr2W2ChEieCXyoGL5m8BW8qKyIDSZjeBS47D9Mj+W7NcVyNs85UholooTZX0S/cZZ3UbOl1"
    b"CRGzXGYrcJa9aClsgqaS/6wT2HC0Y9rxzSDX077v9D3ylLxibx8roqzICiIOGjVIb3rtpFNJh33jiloYkPMqMbNmHI1hZPp4whV1"
    b"CPAijSjEz74B6ywmeKpehJasipBrVDS9nq3dGoXOmUWtVn5x9yv9vtnO1WlNQPSgR+0F3+E1UQ1ZBW8Awh7grwZdG0QizUeB3e27"
    b"J3FSKEL95nBWjtdmbg/5VJzjrw3+5BmKTshbQn+crHNwGJTojfIGWrScLF7TtfVFpU9QpGFU/tZNe2hb7bugeejFgCxjsmrcRLp9"
    b"jF+sONrSCUQW0U1P59TD0MIHhADoRuJjTyQfL8+aTCqTjOkFvAKxX/KZmvkRnvQ9tmJr1ITUNW450sEE4R+p4Y4xdkeuOCq369kd"
    b"b5VZYtsRyBvzjbFWGbMCTuXVdsdpWD+iGD5TxmFII0RnURftA/Ztz/kqxn0vEoo6ESJoUjb4OQzqSg9002KHfOGfGVAMM+cOtDtX"
    b"p2zDIE8L/C2L4XwR2Zi4bmPMG7vlqI19kAoWxoW7jhw3SwnCAVtBS+80bDt+/s6sfHIYarNT+2wG4FbBy5nZsSfYZG2kgtubnLl3"
    b"JNyqrB3p4C/ZoXwaB22Syo373QjtrPyu8IY5S9EZ49yvmgf2XMqjw6aDwWAyszsMYGxvWHgj36i1ymnB/vEEHsoGTF7CuEo5zHwO"
    b"iOhwXPoyuqML/jGQ7DZhTQ9Ip/aCvT7iI3ZxTA7IJag9q4ms/fLLK7BZbfj9P9601EbPh+QeSgDgMFwp9x+kH2j1jQeHHwYUjk9V"
    b"ytDMP57S84HPpSW37Sj4GW/m6MtU1YT2LVy2mMs6iVqgky7cyxuo5MvAAfOgGNczFkZnXHPLh49HDgA4wQQ45GZZ+uwAE2UJY3kH"
    b"63WWqLWA8pMQ2ovkqGVIdGgRYf1I+fsN8UQuQ9E/RZ7y6DH1R7BqcE4JQa7bCrFlYkO/s/v/T1DiiSJNvOa/ko/8nF7KUcGqwULz"
    b"hG5Tk7P+ZazjkTQnRoXX9ryem2XmiaJF6F4+pdjNajBorEywa4Un712UTJJzqmrOzAa5Xi+3snekdyn99fy3Q3IFtob62rDdOYUK"
    b"4lXAzRvHKm4b9MMm78c07JrpEXI0bBa+PxJW7VWY9mK618FByXyZUWAoXFjeQCZmdQDxSN3bZ40lYBNLq+jvalaTug5cdj4w6f8o"
    b"DZaHA7u0KGyJFuJ9gWQc9i84nFLJXAhGSVqecoVQ+ExFLGTkaDA3cAhz2vbrPzALONMFCTs1yrH4kcQqbO71BC5R76D65u8dt3XV"
    b"mEup0DHpERwBNUfEneYF/lxCV+7CbaEpOGYcfk/rDxl0Z17AF5zO3OyQNA/YASWWCr3TRfG32oLTElr/lFtmxOlcvlZMb7ojQ4Yz"
    b"q+9OixoHGWJC2HktVhM1z/RNUFMfavBFlSH5kq57BQ/S8GiwFJJf6d4qqSGUgW4N89sGJxrdVG4+3mexo41FfnR9qxrKWVIwkO/C"
    b"6MpZ8KqRBMv2KUDk9NdIQfFkE4TVzk3cTkG6yXJh7eEAPdffLWagKpRtDBmLYm8RFNFYDuXK9mpblKuV4kswZ8W6qJG+a/jQZMKC"
    b"ZMaNovbWN/N8/DSTt5uAu5XQcqL1NsE8o6N8QoLV4WpFukHoV/Lq5ZjrMC5G5iKp9TZiNABStTwkbMEKapEUc8mXBUMPnzE9wd7x"
    b"a7vYF4WD6jTHIlgNZCukY/xqBrqN2oL9p7qakMJMzaaXTogbNzIJDlRv2JQSi3HxiyCmsEA0poL0/Y4DvW2G4+vm70xwrwPoeisS"
    b"1u5VeGPwXEyfbCxoVOK/2mUcBDLgqNtSRvf3iaX/AIO4cE7sNosonLuEj05lSShrlPKa5D5LS8jOyL7DIprr4G7IvK77BD9QWmzJ"
    b"Kxqam6cvBROhW1gHp8OtMEXOzJBB6smleyzqASveAj3F6E0A1VjpaeYnBhgDAYx4UxVrV8UMCkmPCvA8ziFp1VOYXcr/BfFiAvP1"
    b"WICOODM/Nbdx2FNuY52orVsGl/vAjX74gA7O3a+46m/g1VV0seLtO4vDwaAdPMpYXwxc/rNZ12RFSb13pwHE3fgXidtWGGDdqRHQ"
    b"6lG923k0CFx0aGvCVp6Tggt1EI8st6g+4hkV8WBYO9/Sag2Q6Mm5hUgEQxxe1U6uowxU0FV4wdZA4790EvgWZv/ZjrjqbjCkusyC"
    b"VZ7bQhJQSipPGoj6YMiXV31++ypn3oSS+nQe8pfu/Z7USCrOzJk9d51m2a8XhueNk0XmaRluW9pgYOxznMtlL2U0DffaB+T6el6X"
    b"4GbIv3vmq3pBieKW/gbKYX6h+BsDtaJDSGocBAwrtGS4A83QJquoR1QZR7tGwIsgegseecqjurd/L2L+p3b317TZ7nfXBUnsnkok"
    b"nvO19Ih9Q24vXbBnbjfDGCA8V7zWgJKj174MlePP1LsTzbGuaSmSkrR9hZMIOKpHr0aD197ect1UClrfgm17putjbN++kFiztNSO"
    b"m1burSmW4DZPkL1FN7Ps7k+A+NQIEEbLT4LmI5xqB7KI23Jkf9ZvllHhv7yYdoW6t8ypO73XiSicHrU6+EALab/GbWIf/YJQzEsG"
    b"TSiG8Aw3WAIXv+Cr/aRtEutqG2fJLt7luz7d1k0aH/8dxEM3z61PnEDwLr88yuV9E7XRLISbYmdu80l3xkhNsXSMA6w7emuJ08XA"
    b"jBKJwcAo6/rAmByKLC4JHB/fRvVCHO3t3eFo79yWtBYIR/T5/QHLsPCPGDMzhkC3mG2IXztrERhbMHw4GM7TzTdu7KbHanN93B3r"
    b"OoduXiI3APAEkNsVMHMINqIHb6TcdNruZEGb9RNBwzLRhn1WdyeNkTrb1GztDYRuhmWTvlfQMus6rox3AltOHXlx26IlhVV4XVpD"
    b"SRiBEa0RZIrlOyesZr4lcTQA0DNtFj8z4N3yVg56fhEoZXMHWACbVoaPdBjWJnbK1a2M54osjVOhEfD/NTYL3MJDcUcBaW+SlF+G"
    b"NAsA2Kl5NpETz1zybaux0JSbxZKtYb5ST24SuyhnmkGYzCgGcrxIiLb1XUwGXruVoXOOVguuRlwFWyoFb5kDFBUA4NSFcGkhU4/Y"
    b"9UGhNmiXKvOYZGHIRUu+uvITMosBS/ruhl9T97Y6dvRiTNNbhs5l++j8Me+SwuyH3yEAyZn0PhQAz5GJntWT7Xq1PIFSNpfX8A86"
    b"WhyBVR7duYd1iGVMfZ5wG7NhlYuOAL3bqLui1dgcqhl3/t93cjPo+Nfuqt6xHkOZ9PzsXkkgkkYbZV6HbLgz+GfhuHmnPJ9v/uY3"
    b"Sclky8vU4r+rvdz7br/O4dZ8jaqPuKYbBFNv9UqmUgjmnh6DEROQRLuUPL7kgElwSUbVpux0fibBm9lSIx6xBGIkp8TZzedDHQAg"
    b"xWvZCL5kpOO/vzkWJ9n4TaMsK77Q+02qq8Rss8Hz+Zslh996OtEg3kqmshWEO9T5TWvGMRYF2sNv+hXTj+MH51bGUht3ikzJgs00"
    b"F27g/Ze06g72H6yEVTTT9jpxbyqdhuXQPByZrDLBukwUJl2oZI5H0JyhlwQakJArlVTLekSPY5i2/fA6ZE35SEjuezkas0L5HYFy"
    b"USI/BC39A4QAnAzhhEs0Pv84ZptYiZYrJpIJAk926UF6nB0ant6YLv/3xf26wivIFkgSxtSo50kx0R/WXan28CL829AfdEUDX5iR"
    b"A2kI04s/9jiNEBmEmDRl7B4z3cUfcTCVzS2JKOtLqrTZezzF2tZzvvu35Zpxpi10gBNTrPC53NJk7cIOE6GrWwIX/rtBIojjXMZc"
    b"wfovkUi8xQDrwyzavlac85t5KGl9d0RPxMg7I9PAitynq1xQ1KFZUSdM4FA8awZCZaCiy3wzansJaJNpcE5G5/gNzjt4xuoAeCjP"
    b"jPPsu2m06MSVra2DYWSwanFTarZQUI6JoIEMpA/urusqSXvs2dj6E7uOiexAdc0lcINvqoPiKtf5epQ/Rbd8iPxhycjNHsEim1A5"
    b"KlePBVmjuvqtn8BZwReQ3ZZ2wbwN9pcN7B+UkKRw2SFGjAnHyiB9mgKy57UKX1QibA9joeBVAYvOrhTCo0LbzCmz4KfbQEY1hYyS"
    b"VRl9PTUkZ/eKT6VEUKR323uYEu892hhcD/ZzCtJH0oMC2ruFxD1vwIoJtkXxDzA5vQcF6RKjgJkBkDZ35B+F8vOxCs55dFVy56aL"
    b"zW1dGdbSkwxxgKDnKXWnyy5JdqDjEUoH9dygTz5p+ingp3tc4BDdkPgFWXlRkHYvRzhIzmcgJfQv5xp0JzWdrwVq9bZTesq2zlTa"
    b"rXh2e1reycyyMnCDipkmOW6hRX7UIc25a+PcW2e7GsAjySajgo+LdmilknWJ1cj0bkkIgG4GJo4xl8Fcj7Y5Ho3IOAZDieb67ha2"
    b"FXLPeYpWO6iHT2cd5k/2Mhbby1rbKoNaIO4nNzXIufKm6++DpVAy1+aBB9cmBqGSjM/PzzSBxv5ch6RMNo6T6B1lCzg5hirJ8F2t"
    b"hb7qYHuzPTR5G2lcN0t19qb0kWhFlDrWZU9d6Rzun+bo6FxTAIR482Msu8NgngSMC6BkpV+bbj4bMCPz+NUCW6/80QR44rIm7hBs"
    b"XwwzjO53+eciagKxFvYGp2sJwvzNGodpzyyw1SDO2kQUmTHPoze9TXmncaXgrSDB/AoxCtbV59P8rbUtTBbuN3Xs/+f+Ws52Qndm"
    b"vOmEgt/4vMgi/VvdSGDXlYVXiybRdmTymxgSvWsOtvBbLCzh6caa7VL4BLE9DwPiUPlCzSEe69RAjlIxMFQ2aDHzqdXRHgqnY8u1"
    b"roctYtq7WO9ZRxVLCIVlxJ1jlKR20B3yUX8OnpLEiTuT56t6Z4iOwkrd8f1dpmLSBdqBOmmBAjhdBZ98bLDQ3uyzRuVvaInXkhS+"
    b"rPugvOMfBkeFf2teP/XyQEhvo0yDw4laKMUZabMFlYgchlCuLi+A6xui96oO+LQUzRpMlO64raZD221JL5HXJN5aQY3XsyQgRDFJ"
    b"4hVlNeoRlAOqRhGGl5D43qfLVOsjKfqUJBsOEQJZhJxiUmOS6Ujrh3kZ4PWdZeI1+yQ8oNyJUiaL4Zz08iQwrhl+Noim8Omjqgua"
    b"QbeODH6VjbZegOSuHpyW+xDD5UEfUZg2POTLamaE12tjVWlISRf/ksaiQuYfgwkSqfGyXxLE+kTvTzf4lF7kNHSHE9L9Y5iJsjQl"
    b"YGaBuQghzoa2jFpfgcDNBPmgBMClEupuTWNZHnffLAglDSDufKmDzwceod3uRvLSalRbzPYghMHw0Faa2LjT4InfRP33gvu9vPAK"
    b"0EcR9Ddgc1m/1Y6+AYZuypRPvXvJREliSjWKvzUQeWuHfDxZtOKcydAPiE71mEQ7U3gKfmB1eTdmO9LoxMqvgXEwjb8NYDKhma9G"
    b"5KWIb6z+EvqCbOjN8qFQFitQ6Aq22Dz18y9sGqg8nakd2jqLweyYxZ4gXP+wpa4L24cF/4bM0RKdSUw5z33f19LZu+q19CAiw0kN"
    b"W57Z2Y0/83iPM0FqdfO7LH78LdCnNkqyuufoTqCNLOXjP4NvdjP9AsmiCqc3dqs1JxJqPgFiqbZ9FWGpKTQj4iy0EQYXQQHnusen"
    b"4ouXO+E+9BXKHIHboG6Yx7Skv7p4pYjl+VzWdsTs4oVx+hzUBmxTIRNvttDPh1Eg7RFArepLwY/+0ApMbsjGWZsz6Y4E6SySuYES"
    b"E+l8uY6IO6gqLk8rRGUJZEZ5ohEiTN1GF6DIxsdCa1aC41tz8B2gLgJjrqCzegwf0Q+HjMlY/R1zTg2SUIfCkpKfLLtRI7EYUE9Z"
    b"TKPGXdHPCSKwlQRqUf/PokBdK1IVLePNyHlvOms6o4ZvZLDf7zmHiflrVXK2jWAX6N0KGqH60LOf6hpJP7f4LnL94OWIl8L+zCfk"
    b"TkDebf4lU7FwAA3Q38A+mmx50Md3lMC0jFYCiW3eeXdvlF29d76KnDmtgQuVwWDjCP4PxnAwaAhiu0oh9NRBASXUouDKfM7m+S1K"
    b"+x6P6sOMWB56nCRfOxhnYBaEGj5pDwppaF7CgIsBsu1YWSM5AfidxPd3Sw8J1I7BAHegptn87kkPN7wQjc/ZqOtXP9CmNDNngGFu"
    b"YSu4zuVcXmj1Ur6FsQGxgx/JGJ+1ViXMsgmRYZQ7JDpnULQzot/wEMlseIvrcuwm+/5W0ca3hQpp+6aOYRzgb7pj6eCCj0o5q8qJ"
    b"nN7C2jZsrcJIO23XTjUSR4PHDE4rKvWpq1+2bYIR+Y3V1FugVMQeYRtvWao/Ip10eNIYN51ZNXiUnTdyHNhEMR3lu6362UkCbBCP"
    b"lZ7vLa8T0B1fUl70fWvKr7xtxpZhP/j4Jvy6eOfgx9LyfJAYYgceJm0k5yiio1IqlKtZsQUwXncxWXBPvKtPjBqb+auE5v4osLVV"
    b"GTQ/nlqNPdVSJ8aoblN7x0lvm95OQ5yfXjywgonKi7ZETrtqhY3YSa7bzqEhUfvSmaoM6a2++ALjQo6FC8s5++iUtN1ZjVLLpc6m"
    b"eszQsg5gK3d21QOe0OIRVKGjlohqbgNvQJGBLSWsOZ/3Twxdb+4DeUmEY0MeiBK+9WaZyO1hfex4PW1XWMk+V96/UGjxP31T4XiH"
    b"Z9KfcKpVOmVtf9Kgv8fDmoXrSnCXNHMBfvd+gHny6wk7bSWdq6tVH+d4YMnKiMBNz607YuuP6Q4kH9IViNkjv4GsNaF/2v6Nmj43"
    b"k0CfAIoyuJSSoVTDAgWyL2e0Xc5epCualqrD3bRPk4HsakG7+VO5RJLHPotIqV51Xa0EWxoubuwjEHOBofypRKqcmLGuGmzNkRV0"
    b"5z+0Bhjj6uoKlSvB0Lwi+86TfAWyfaZdnIlzpAGQe3GROMjXHOPHICZL7K0x9yjl5hZ4ugtACtlwCwcVONrOdsB27XWMA2dAmuEl"
    b"4PnWtJ4cQm/L3+TH+wvGgIUCJLzX+u27M+qxH1sSnzsl2N28B2CbbCRz/RsJDpegFAlwIY5Hb5/gN/XIOmc3XTXrallHqarO/0uo"
    b"AnaNvAKZb7JpuOCQIItJ1oJKqU5K8uGkMyRwBt4oEag2SyHlKdo1zLLZPhj56UNEwMDxQbHHDuodjAtCtqsK9Ue2E1etUd+KMoCc"
    b"3FdeZIfkhpTUPOpMN73WXLxFFrqwbuIcSJV9nuLHS2AzrKparAgERE96lc4Vh8NX/bfrGxcjQvIRtafWROQs0YZFXto7eBqv5Iia"
    b"7l8tAWr8pu+lpgUZBot36B/9NovGwILYSv9FC2lwhsEce6Ue8Be47hb1PythDh5HxXwDVL80axF1CsdOwPfd7/57iRMikDI6If4a"
    b"I/gr675uwpjhY6lyacB1Hd7F6k+toK+BuNFv+1NWKcgYZwfY02ywO4kS/b+gOdKUR3DtzvOQwrJpJEA9B/JNRdQcz+mM9A669dkw"
    b"uQab4YJUmJjSFJ3NOXEe35FtXCRtvR6ctsMv7SYiRxwTh7KzRzzQEeAbj7kFb3uhLN0s1C4L5OZTFkcAuC/lmXTPWlT2deBGdCjo"
    b"EfWPZtRhMmDEvHAVN6VohhMwzXOPbZHvnarpNQQ/vYqKj+XZT2aSQY1Y2jYNy99CoXjNHXIJlNXbBKYdMYPcA8FgUQZySkrqyjqF"
    b"nYnNBCjQ3SiQhwtWamDG0h+Wt4PuLro731L1Eo3kL9XRFiCkApzbEOoPbi+mwYED65wnJ3gmy+UdVYIKcbT4kdchM6EUwaBHPEOO"
    b"OTc+5SI1JH82WMMSbwr7ez44QM4ckb0LPrqxxmIOqb8ddIQrQxZbyV/vF+8ikBZ4aZ1oPF+dlcsjaMwpMRsbFcl6io+1Ex3ZVHmZ"
    b"OVqFUFZAm7A+3ZycHmW9LIaXfWCSOO5RB8x4C1kiWdSTpZ+b6Ak8Iw1vnQL6vus41EAm3G4Ng4/Fq3mP9oagchV0uya9zj3kOAxx"
    b"jhXhEZ/vq0K6zWRL6GK7NrCOvJDFyXbrujyiQ0YuobHQNhJ7xMnjThxmfy+SmQuG29v+R8SdGEKSR9YvOLY2GeT+5n61UgOSD0sl"
    b"uPO1v/2N1CwpYpDvt9i3PcPSHA9dPxIOmjXK5s68sCHk6ql8EA4VCDLrG3qZb6Gv/wRJ3sXYbJlzvbBMUjb/Fm7bo+Cdx4k4rNjU"
    b"gapY5AsvTo/a8L3IL3Zqv9gsnP9hm0EN4wqmbiOh0Ar1WmmVr9bDvsdmNn/oyYVsfRH6dL9YuX9ac15+Bwz3//IFOpRiZNhci3gk"
    b"u2B5XJHuA03n+8z4gkNTSZox4XTbBjQXc2fhtJwmvrTiQKr7QN6ccQ7pxZPsuT9c3ewOl01A7FLbWJYAdzi0vR0Ej132ZGaeSGLK"
    b"WH4EDDTt0TAcanqn038OALBShbG8oRdLquH0QBTjMKoao6SUNpxuRp3TCdHfimchjkxgbmpvvKmRsdr+9Lmnhyl+vO3ju3jnOeek"
    b"TppfNqVsSV2a64CC4yDK7+GkxA8e9QL0tBBGUIwmMQN/aYxbkkMElwcGP2GdDRfHDMv12UHMx4kWC72vGjyUkM7zL66QKsKCliui"
    b"MWjHfwnPPn8NsAWJPnGSFD5PXJTMlhLycgggQa/zKH8TH9op9nHNF1o5Htmgv7PYoNdLLXAflNIHmfW4A+nf9FNLFLXRcA8EZD6f"
    b"oIEf3gWABHlIe2nwo43V7n7CcUbEEubqu1eunRMQ6DhoIj3KOsKvbck0q5zrXgDukXnO1QR5Y1tZ96J95rIOAvNzKeOQM+vx5vt/"
    b"hYAK3AnM+6XZfYC8H10jclr37Cw+RO4ZpNT02AC1jE9qcejpv9p0XHoCYWhOi9VqdfjHZNhk7qoK6PB7h6Bz3xwu8hS2wD/fIUJQ"
    b"YKPXycdrQtujjQRvbq/0JzQv5WVETQMOdZhr3cpfOInkMcSUjEZEQ2JcVPRXAp5k0JJmwSbFtrOp0yHiWDMDY+w5aPAc8P4cISIE"
    b"W6ODwjacLWmhresODCnBwgZKxu66AK0o64UbuZ+eB6d5ZlTeWxSbgwQisZixwsANtnnTNMWtFrDdVJ1l1tlCYCqXjwDWz0Knu6Z6"
    b"RugOYyKNKWf7kF8kM1z6YiHeQcPfUvilFOOIdCpGs4KFO2MoJnPk0Jnz4G1BUG5rsYKOxwtxHSEe1XQCPHsISVArVZZZMAHwz5SH"
    b"ZtZcw0fZs1ENigHXCOb9TRrGnEuS1qZCY0pQ1z2vjit7tiAK5IO64HI4HHf4z8bviFa/0SLP+UOibJMGVzGypmrlPwuWBF/+V8DI"
    b"2Vnas21HWtl0Bhg5ZbBDT9L3MKIKWvYVn3xkSeU352VCEROg/fh+yqezgvVjRcQdQDcYbfaKfGMmp2THnbtfJP45awVn9IDi0DFn"
    b"NjhFQogGrDAlSDAmb1+P1+0ZFU8eiG9KBLh//LQ+dZYWkJ9EztMN46GLYAGMkZzKUq9UvsHQPn0jOaD3m7qxl6B678A4ekHGW3c7"
    b"iZq1dEVX7xBpvF7yP1VWkMeo6ziEGFl9Hgs2SX9vtFDO6WGV9EvUFI/w2K7JCMVQuO/liiPzjcmOZRbWW1Cd1sMg1JHxY69nFL/M"
    b"x0Xd/i2PBPzzQ4CnSsPHk8Fn6fB2wD78fvA+ThsROjoJIXHEOxArvNULercWpC7wIihr8sjufgZnsWi4wu+rwv432z6BWclG4Tg0"
    b"Y2l0bUhi6w8akpmP1+THb9Prj9FYc5SJuwqd61FluLcTDCOemK4MhiVwz7yI7JhFNwPbZsw9ZRxQCZhGO2nwikqlaiEileIUPduQ"
    b"uRQDhrPm7+276IdD3o19oBNRj8nMv7rDz3Y3vryFzIOTqzMxenMesX+Rt2tFKIPBepaI4iExKa58CBTjMXnMd2pbu+a77UZxbnN5"
    b"byOyHk4RiRz1wFQiWa1q1v1pTpidCyD0MIW85isxXbf+RGTrbJS42c6FHKDADlbIz/D7TLZ9rq956h+LQzoUznzi0iFM9ryhC0QT"
    b"AsQbdJWINaDypr2TAYrPa0X9W4i/qkw/UZlpewdD2E7tQfYbpBPydBTu76Qz7i4Hgdc5xKKs8yfuSbTpP1XkL3WErhlCGSRISaJE"
    b"bTlclVokTuSEhojG/XP770EKtHjs+bFTV46qtm+I7KxZqPTN+S/PUtksYcYxqpyF+UhHfSN6rGgs+tbbOtTyfwJsNrwRjraTp4zz"
    b"odV2xU73fTYLX4pLGqzZ+J4m6TQIYKllu0Xdccq8dODg/SfWYD84JytQ0mCW8KSxzlWnJns/qaPwanTqlTen9M+k5G002lG3dDKf"
    b"i2gnr770r6Zp+rzzmJaheKLcOysrlGzMi/0uevbtRdY8IKFO8/afWMWObB8aNA7bKLO26VPLk6XqLDXQMVqrGsCbqVWbGkGLrIBu"
    b"Xig5OuWdU722Vv0hLkrResCA7KvpqH4z0BkrNBDP/GO8CwfA89feZo1RZvAF+cALDKfJj76tSnrSR4trjB4hHEA9s8stXNBp84sx"
    b"GIjnJkoUwi/W6T/junGV4cciewAmLtnvTaMmrS3j+CSD67T4MrQvUgburtKItDNQG8+UDZuNd25FucEuizH1xk0ieDMKKP83qCsn"
    b"G/NjC8tAdBmJIrXuJgGAVc3rzt8rTd1kaH+PCzoa9e/BYHr/m15yRUoOmxPJ2TYQY1RCTekj8rShc3wTyZL1jYgI6g46kPTZif8L"
    b"kaFLn93OddDaB5srhm2VO/sn04UOW8E2FVUfZ1a9LDoevVQfeZKlNxI4dgyA72cJw1pd7uyWSyfTNxOk/73lu5pbRFuYkHyFU8IN"
    b"ybXoNBBVxEbgDDCqcwe3kIZg/1D2w+I7V0a2dqUeQS+ifBL7ljHTLhr3n76w1MErnTtIQvfUAPUUQYjxhymakD44bfBUBO1uHVvY"
    b"93NJ7eGAJ/qcII/1GZB5UckFAqfipMK89LoCVj3QhCAiIMiM61eaZeRDQ+1cL03zsCFT1CgR6pZXrofIKpcJQLpH+olFUypT2ag6"
    b"P0kGGeSbDIspJ7hFyFLUN6PrAc5rUdsnF7D61gDxKYxGkyX4Lr2hhVBbBV0qnjXo+R46+cCPDMJCUs2Z8DB48hdauewFPir3jK/2"
    b"vgVdRH2xYOeWxDYliJYkdZCH6Qzehd1xzu+gljmriABkMU+oKSFxuPAaJ52pdUxp0gLp79fGSx2j+5NCxYsaviPTMMC0y0lkWnYy"
    b"dB0+ZvpN5bLj+XpQdllIpHLyO+O9VRIQqcEJC3VcyUrApuXAzBAD5P4ZY947JD/BwDsFTPhEoI/uzB8Bhjp1FovixkPO1ESOiyEn"
    b"OPDK9nPE5Hyb5igxCoFkyNLhP/jB+jWF4V0WvDaJuotd93zfHHP41LggzpVUdtV4/EGtfFUbGZg3ER+IfxsqeA/go2wlEH9slm8l"
    b"LGDgjaYsOpFbuMPeche7llSEox+ks9V25gk7hXvpyNR/FzWPksOJibmA4LcCrbFKqLcahjJ8uYc/Z5+12A8QsfAtcMF17wMzET8i"
    b"25vvlZ0IozcZ3VPKrbWP6sPv/i5dsgvLxUed6HXlBCaIUfVNBuoHxDBn6ZLm3u8QvwDcLvtaYL9pVA9O03fdt7rLFtaywh99qfsW"
    b"X1Dj0Sl5aIcGUK/ymet01Ut81AVpujhPt/Re59c4F/ki12YtB85jT+35nQYUuU0j5kS/WmbUGo7kAskxjPEYVOZ7XGQs8AcmxiHc"
    b"cF7yiWpbS5rUA337ZJZ1xgGipeczVCEa1Y1E0sTwCp14lCINbhVmgxt29Kqi73Rhq82LC90RyqnJxnD1CYzlM4RoizA58DPWFx4h"
    b"bLgsMQROTl2hdPeSpUee/ahv/hFZzzEPlERLuG5T0t7XSARLkirruWQMdhApFfmCQgd8woMtz0qWh6mKA9qdIDQQACkRJXsxPIBd"
    b"s1W3EeEjks/OOUTCaG3FwZhorwavQYY3z9iRGO60IJ+3DtJLTuMJVhmbwa8ky6OxZcEnIiDoW9FebipkqyCmph8MbpeNKMnZK6vj"
    b"cZc7IVJ2Q74CuICzVhctltG62aH5nvnCM9uhqonLox8x6LEqhqAa00iVQKbIDtgnh4ewUDeU++2KpUM+ciWmuOT/dNdWmswmL5UR"
    b"leFHBCqVmrLTu+IEiPPizG04hyeFjwPvnLfqWO43AyHzTkJZKlYLk3f1hElp0+odVq9rFGGvP6ghUIYm56KEK2dwEP+yxYULeKqD"
    b"BYAi0SSSH/eWCGLy3H91ykoxZ6W/jIa5gAHlneSxYrOHvEZOUw3vJk3C9BmyWrKi85Kxgh7VWF4jPL2AUdO4ywL8NiW01anMSuez"
    b"Ud4akm4Dvgw/qQKxEw/wFJAXRuC3DS8+b/c7flHgADu+3B9Jl9Xmd8/qub7/Ji0bgPb7Ftn+0QwFl4VmFW9d4sH5BlWPXIAC9DnW"
    b"XjtZTD+nPHCkYvtKN4i0mYfPp/sQTt1UNeCvobBHyNeWqpZYHKan5gtELtrx7D5VBc8ZHmFoLDjxwtDDjxIws8S++TWqHQhWz1hT"
    b"aS/eLza9yT+mb/QJ/m71GgivzcYYDSxCIpxy2mlFxhy7nQ4f/uw4LE/69sKbDtzsNSyXELUhgMEcSd0FBA/Glw4e9Xj7Mr04lgD7"
    b"roNPpCx3iFL/eHI+HvYoWjlef+MuXwRx5YRL9VT7bmo3gPwYK5BJHMikR8FzM16hFWQj1AZaNOOiaEPD/keutzIPmhs5EsG01uIH"
    b"eANGS7eHz5QWBrIAaYZ+Vd/tRb1FPcGiGyE6lZnjJao14lSnCxUx4ZaERARgK2OjjcEJgeRR9Dx+Vs6f5nVDSADpgOv/uGX3/4Cv"
    b"A8GzEzKZk4TRCdTUGvv8D9/X3v4iM915U430boQtFzHq225OXO8feslAE8bA8qbLRqkd3QWHbVMR/4j6XIrjktx7Uhn6toQfG7s8"
    b"xYD4GDfg9Ub61GIoTn6XWotn4u4umCtk0yjrtHxOjr9Wo0+yWOC4Ty+E0MyQPJ/Nn8A6nklwB5xSewZaCQ58dFdRyg1qlhkmXQDF"
    b"S9jy1qvue/MMzGd0IxGyBgxo5xXX2OkxwjG2K3ylR6GE6C02mmEOM4kv+RV/06LPIQOxhbM/jjZslTD2FbDaMJoOlh8h/jaYAnmG"
    b"dBKNHZneoX98XTSZF7KaLAMgzbzLUZMkT1ZEDQe2H1L6c+RH39xyGRDp3BaBHnbdMyGzOllzB22637pTb6mLMI68rHoPbRwPcJQp"
    b"4mVzshMqD+qPFcpl3DtK6w1BGmqUs3615hwrluu67pFiJDq+psHnpn63401fWlhZcn0ZsyWqSitTuqH6oe07KBHy3Gs7NwZpy8l3"
    b"jne9JcYJQnCtgahbiWyOg3YqOJApPpUBeB2GRTUtQWRwBzingTugsDUH0smacnih2DuyItpyMg/Ash/hUdFkpvOVrn9sXJTkEeOt"
    b"dmrBD2dF378f80rKAHRmyI921lKTwHeWhQzbaYqyz+MYljFFMeZflrXUVDxP9MyNUYEd8lWj2zaDIBhMCBUfTXO/YRDcnqLcOVWz"
    b"dfSRVajWbtn/0FbFfWsuK3+dxAcP/r1tkyyweeS3jStE/dik5YQAjOFI6ok//LnR+LfOqpa97vxg6jG4qpmXfX9D9SA0LNTJNlcG"
    b"IKStclcCaJN517toAqvIObk9lY8vreFuHiTXtwCobj8pOqtlErvCM7W/aa7GD7WSZWjYw1SpQIC14oy6VaCMtoiEdspiJO6IuWl6"
    b"axxq6Thk1nc1b6XjpPnIxzjl2iEr0EvxiHJ2v+rCD9QAx8TFQ8EYTYYJt3TLhr5+Z+E5dCWwb1pJ6lDj4p3Wo8mfCzNLdPx4tZhE"
    b"yO8tt0cwj+bytHRWTXekknvycz1NzX2XZJWjyfOwAfkgOfEnojry+1z4KnMWtDH3VSCg1JiRO5zet/DuneN/ze1GT8cU0HdWLut5"
    b"cEg6jDvCTiwNkM4V2OlWd+y4l0yqXJTvIcoAwULxULwjKJpnpkO2Mx82kgkH0ox/VzIxX8r82SfwPdAH0rb9AKS13tBmFwpAglY5"
    b"3OohvITjB/wv4oZQBbopW/zUNZJvJKhDTWNz+7tXlA7dsWCjo9dENhd1fOEYKeYg3CqOBUeb8AjQoHZv8oHx+VEnoTHMrOhgF9N3"
    b"qTcfQDG0PnuLikAv3Elk+qcbcQ90Xb0LP6erjPwmQ7X/kpZjZymfLCG3bdcXJsNIZiiHyTJSVCuWl1dprQhV0Jmrva2drL+iD4yJ"
    b"Q9Rfq25FOu1kkFyejCJG+OxIrRZGkG1F+/TSSfis9UxhxuO0usa4r20PAiv1FbpB1JZa3lCXo2h45iteuNZ5s4p6DPQ+3DwXJFqa"
    b"EXka+sB5twIeXtkqsWtCF7c8pjWz5BIVjtONF8yn7K+PwAFPgsVCTNhporn/2wlp+YYE2bnI1y/cjZDOCqAp+JeavutFq0cz8TO+"
    b"npiZrwgqY6OmjvGkeRugoRDL9Wavcclb5fJQiZECDZUVHyNojAVANjysfthSb6JNk0WMIy3AcfXysOgnlnO8n8roOzjMSuPLYbwC"
    b"muaHNTCXubZzVwxSHEXqls2eJWXutM+oWuKXNTLQYalQjvg0Ho5bJ2yH66TalBtyguw/WPDa6Q8Jrfe1DkuIrDm5DxdR62iF3pVW"
    b"tRT4vECBm0thT+a79Zhuo84uRYzDHYCXFmmZWS5mBkcCv8x0jXfsjcJoC/SQu1O5sto1YaaV0zQ+mZR240AN9DcKZWhryUIqxLtD"
    b"LufffGsVkLqzDqohELrpAKBVFD7rYyhENkiui7xfXQuIE9SPnCRle6Gdzj1isggqGpazdGZlbzHC8PjMLeoEHSuiHZkBZ8n7xXu1"
    b"+1usr/tMnoEwIifTc/L+bCALXzE+BKtQg+ZsCURTiYybGA+nKEtlEEBQpjWqOgdqTXzi0LgrzNtPFznfZVW9uNnbNWLOE0L4XVJl"
    b"9i9+B4/Xx/ZZvVVQiTWthQEIryRF/d0HCzS+qUnlRNMZcH+nkt0UKCFlPcex34Jy/Lv5buxBq2SXWIizkxy3YiZMMksD689Yctrs"
    b"JYxnvqc09HdT1+BlwhsUmt6H9t6jbSDjkVVnKbWRZLs39EpxC4zIeQ0yUc0ULvBcZ9rADjRc+KxZmvNkoOSjy0Z7t0Vnxvq+CRJn"
    b"GUwaRCWyAZtCOJQPk26QUgQtEkDH6Gko9qIHhWqm/yllQcBubak86KDJUriN2MT6cjopS8BNIm60af1eJSAQMuwz6pjUtMdtt6UT"
    b"nK6QQifX8HRPqudFLXkC2iENAKDDAP2d4oyUV0gitumpCV7TFwrkLfYzJPgJ2kjvEg3XR/8W6//e07T/OmBY868w6IZ6DIxxXaJ2"
    b"u7VVKQq813zNDvuXEKXgvabMkSOmzroCMSfNL0NrZQS4huEVXTRSLQnPo4yJOM1L2K+7qrO0X9iYwSBTLLABgGMiikSzr30CrOY4"
    b"zXLvSQ8zFQxz7v+dUZldJ0BaNiKwI2vspE6d4fQz4wqVNvxFOxx0HftVRsdVGv9MPfXZFJQ5aTSkfmcxX36nxLZSyuUDAq5nLe+p"
    b"OlDeqtdMn8S7xLb3UOGYN+YSg4Ki4CY0lgvmS8Azf0dfXy68/pFY1bho1s7xF3OamtS2WgfEZa7zbe0aDH/K4Jroz3NuTDKrNB5o"
    b"ALv57Oi7kGnNh8gXoHpZB7yBjmfZwaOJaSTtEWQ3olRoE9elX7gS1WO60vpAjPpmSErdXLYvEB/wNvB3NgCfPdE3OGWwLPZwM4ac"
    b"PTu8Ex+prfxYZ/eBRp2jGSSxf6Pf1/ey5+RD/vxmYCIsQ769yLvVQld6VpXV6PTRI0JG7+CbhV81MxR4/hvTNXE8Zra4ypw5puWT"
    b"BoXMKEmu+BDzpqWhCMW8LWzEKNi7bqLvze1mToj73b+mHXtdf7n25ErxACHFfygY++fq32NJ8of06Bse3BIe5ZDYS3yEk0xYqMw6"
    b"HmiZYrD9hR7qmm1/Uirb6ra1CpbU89/ONLyljx2Ghe+/CxqTBnftiylX8B2Zj5xxVLdU8MtAOUy9EG1dH1slxbsxCDTUOx47ls/R"
    b"sckVb3beigMYD2MhZ/8QBXxoX7iG+O0C12lH4KAaPUm53dj4bwPDq4MRxkkw235jI6s13xfesvqwVhReuBxFpLEbJ9WQBcRJ6HmO"
    b"Ls2Jrz89irmsienveM09M+8jtQ2CfnT++AQ9snfptgErJhwRo3YshyQd4MwHH2rNcoLmKLnVmbP3SLcIm1Rfri691gZ8lP8mGCFB"
    b"bst5A14+g+HCqaeExtlr58WGcT2D+taUC8O2JRBI2Z7U9uDolwXOG1+zsseLqeyZJJFtNP0zQRdVofpZ7YWfZN/0wG9w0aWptw8U"
    b"03tM1t+5Tkalm2hH9ZiyHPSy5pUAmTmg4Y9N12oQ+cm0yioVsKhcJYxAjA2jnin8mu02f5LCiwkt6dxRinA/dmHSW3o+vGhuaOOM"
    b"yKOsYmupcN2w/yb7BcO1CRErYz1axl8LlQ3UQUVt+4vjuZMC0UM/2sHAaM8IdlrWSVUKd19IT1SQs5YUVc5mEIO9KX+w1d83e7SF"
    b"V4ZyqeiwWGuSdnaAcXmn9iGN/zJ1sNX7iO21KNcgNh//wd06LmKFmaVe4KEJImbFrocuvNLO8CXPkWPmPEtjJnI55Hv83hvwB0ER"
    b"YtT8tWZdanX4+IsuJmuWlxQkdWdPhBZJ7KfM+hM8fa5YXtpSSMpG/5Fw7QrNY5o13V/9CItwwv6KvSBxM4kEn3YUjI3PuQiDPbz0"
    b"1Xc9TS6PzEQmo4pCmXDAawr9Bfjw/jy6knk0tIQhPY4OS3zzb4XSzfAAu7LIeTAbFhxvSXoG5RMgVZM9jPOolxtxIgNFMKXDm8ww"
    b"t9bvcr8/dEcmE1kyHDDJFrzC6c7fBYQzV8bJW2MgjBsI8I2yQ4/omsGC8IJg0N4uA1gY86OtQJIkzW1i0sx4uusCG+5NzG5OX1Qc"
    b"hsvVnjav9QgWAjvPPNIuNarGaYEYFu9KfLJVgMnyfiWaAYl1Njv5b4NhS+KvYMZ0o/iXEB6Sq9y9hZiZeKe1q50xsUjlzhIZKT9e"
    b"e2msnXNVTuLIvfiTCVFu/1Qe209ydj1v/c9gGsdlf8VKubMfqJH5P0ieJ5BOPeOLKOl71v+hr/Aiixkv8FqhZJ/dbFRi19Rmw/WD"
    b"bbQ0jc57H7vGKEGO2vSrWP3rNQQS/iZxA3RmrvUZXMF40DrK4pOytN86QYQtbwJU8YAZGJATEdZNJbcX5oGbvKgVwSg986DW7uH/"
    b"kiVQvtrhLaHq9hHjL6DFnSun8wVo6VxMaSftLSUyYC4wb176rskCnlSTh8380dUqoFvzdi0/tJyBk9Yyxf/LALyrlgOF0vq58LUJ"
    b"5CoxQXJJzItGe/Wb+tWhsKcpKpNIaRigPDgxxE2iLp/D51wo9Q29hzZjobRLpiITNRLmSCRa4g1Tlb4K4rY/EZEgvg02IwtDvorg"
    b"vSMliR8p8nm45GwUSWouVmm/ClQ0utctRxA6PeVP5VLWl+4y44O2mEfRTJGsx/LLtubMEB1nJtc//6mNDE8hzDckycFHFwhzmlyu"
    b"sIik6BWZwn7Hx9hC5JL9rlTZ7N6eVJNmusgXURqcEHX1xm1cGsYYr70qCRmjOLSJNQudyYzqilCnRdYp5i8N17auI6MHRUrvhYvZ"
    b"rxqZwSLtLCSpMVY9XkppJm5vqfvIXIAXnEhaLIymTqtOGeqYGGV9ldtNg3UsOFaiy8eqlFAQdt29C4kZyn74wnNyqRa5LV2l2oI1"
    b"nlVCKZjKrW4tuoAEkzSQ274G3fQFNfUHgfnspjJnacmlkE4CbKxNMAy+5qVFu/Ev0Vqwx7AQdCeQk4eT7C0fj07b/1AKfWdWKvQr"
    b"vxnxD2MqfyP5VCbLd7DN+XM6x5bq0wvf2EMmYjKaUfFkkt6vfX0I/hvOWh1m6Nnuk7ody55w51k+C/T+Ixq98yKUzkmdPBH8WzyN"
    b"+g3xCmYXK/07+Gt0KDEUfUOkU+KWzNf9TIBXmaf6q0JjKbyRrLuRyVMaRXkQej//C1OmFKum3fOs786pio2vJGwPX9NoHR+JN6Ih"
    b"tagD9umaYuR46GteaoW6VHhchIqUn/CEpG+NM750eXIyw5IM60Sj39IKCAMxJVt4U1TxolTer+NFetGKuPFIUtEGkM+D6AHgzXCS"
    b"nzoNS/vb20Ad+NKoF5BS8Hs47tW/FCue6EhlB4VVx6j2bmPBIkcLYguZO47b7OWkqI0+1luZSE8arrhQXdNRtcbL4Q1Ius9CfXk3"
    b"yx6AZM2K2WFiUgwYa2RMJZ/rldqyZ4yDzDRAPMQmiuD3b97oR4z8PyuqVfwrfoTkAZ1v/BdPtaouptuq8m15gtdxpvR9h8366XCd"
    b"LPBCz2YTX41EyiURaKrrY8mwJYK0GrLi3sGvAb5qRw8l+WwEt+Gfv4oRDR6b8AL4o+9Y1AE92UnuPt4HGAOwSwL/LR3HdBs9PcXE"
    b"28N3pI3cAcBrsuIuHyJASyhgieKbASwqv9wmoOYmDvUPkgmoysSNLf/VFnA2gT6xJYeWgAN+ep+K0aiDvWEeUOczNg6z7Yo4tBiF"
    b"iBhMDcrGGPNqOMBbGV0uPJKIBOLpMwCjX9GXg5tQ20dBAfJIIYoVwSSFEb3Xagtc2TIS/9ZZ7zfv+g1Q978S1a5RJLvBMOtyJmOT"
    b"Q8MvzmsIYgYghvNqNZfiC/h8g1CGJzllhIxdA04RyJoqqc/1YrqPkmZpPjYxijaT/Lsuv4c8RMgYSlPqEki42t7Vn0dz7FZewNSl"
    b"zVP1L5zf6kuZrC0G8yT1/yeG+Ev1JzODpDG0fVOEzM29zL66dqXtN/VGdw+mDs8beEtHdmhgWhDXoGWfk/9NNY7E2PEV8PwNNvZd"
    b"jYv38oInwTJUP2dtXsa36SdD5cF2l5475/ZoUH3qj+Co84FNC51tKj21gvg8u9wpXmZNQZv0cIe28q5fnnDgbAvHrZZad/clD4D2"
    b"VH2vaed6JaqOEMIeroPici/KPGHCj2wilp9oxMe5zHiZfb9LTvK6enTEwR+1CQ1cymgNcMp+P85XKB1iZCd1WkNke7/Bp/qPsP1N"
    b"BYJPQN7Uxbh8V3wDHZZT/tQBJFkOYJmq0GkksOrArfHN1t6YCmkNEox6DiuHqajM9EDbfHAxlCYUIoLDW8GGAMSf6XCNvuob+Uxq"
    b"lfZS35cjkEeABluEo4f23RJPqE1umFE8Yu4yRYVyM2naPvGCIVTFBPe+zxSrIucLueIGP9UQYpXP41vi9K2Siic/Wx7DbCG36AxC"
    b"OIQHzD9VWA64chdDTdQxGk5I8Yh7zHxC3IY/6HbupRm5mQBH89UKPnoHlnN8Bnj1pFm+pjIbXZdcwNE+ryIypeJFhLPDP1PMl1/Z"
    b"e+WdgHddTcjACkXOLYbjqynm0BrNqM8i79NepRGZcckdGuIe9hYJ5DOStkeYHN8gW61gp8KFH11KZaMHCwTqS1N9EnawVxW5rLaU"
    b"SUMz72HBJhoKw5r4LdVyYPxMa1IiJ/2kGr7q47YVtsaFMcsKR9+0ww2R8A3P0CaHI5J7I+0kK2jBwQh5brFf/yfU1Ssyn9t/svS2"
    b"btXENJhGT06D0C6R+IPXxel61H+gTTeYIf/oRLUYzZfM09mCod7ySoaHglDJe4z/iEtOU5WonfdlK5bMWRmwF/ofu+DAtxJ6DvWb"
    b"JBELsNRLCmflIyXFMalQpnCPM0tBuGau/FsiwNUkK+wary3UlXglVZiIdaEdfc45i6dIc3McYkbmEK3JzoB1HfLDU43rZ5gydcgq"
    b"XfamAdqfQjAAPgZqWztdvfxYmZK/dlVqpk5T4lijVyVCkNJRU/6gptBBzJg2pkha1+3MIjlNgnSZJz8444MfqHsIje4TpQC90W9f"
    b"8c9bEZDlnFry6xAclv7dBZcok9LWgO7qZi4OvPgnDfVBj6MZ3GJ5iMxeQksRt1Xcw5hD5Huwx0mmTUkrWqWUFyqgyKSD6aIYVQem"
    b"efbPVBB9AULVDTWMyLPzEjHUvG7pRmlur2ZtMHPo2g8l60GSuf58O1k6mrTpKfcbuLzNOClO8PhL5jL0d5DBsAgZTbgEn3OjngaK"
    b"wPMTHjJz+XdOCxOS9pG4BEVgO4au6f1O0kDnAlvB6zfK9wF0KVLctX5AHBP3FXK8vC6l9QXhkBscDYZWRC/QXKfVlmFCERseNqT7"
    b"Mxp2kV8MgAg9//3Yyzl3EIzGuljP9xqPeAY+cNXXEnrM+nWAccrvPCAk3nY9JEFIjy2s6elSSqxbnMYZV1ysB5dQ0gknGhM0/fdp"
    b"m6t+ds0B4OsE4/5CrP5gKWM5jcge1fj0IFv5rGTMVYuGytwQh9/uQstCzpZyPP72+nlL2NN9maWg5uf4hl2peiDjvlHJ4PKi+0pP"
    b"S1M6hB6ML1wWleBdiHjipBpBU5/qjMOH+aswjF1cYNStpohyE/YaJqCMJJfOpN+1ur15gG77X/8YKLMtdItlJ1VUxRZTSd5RgbQ9"
    b"EkzNjyDi/gcsxg7bZ71xWK9ZvFD7rr/lqRk/hCSN86gAaiIqQ58waGwsGcD8Yzh1b+UAdjdCCa9mcfppfC29qW0HG2nf8dH8ozs7"
    b"FMI6098tvYusPqP40FSXr+O7DUtBNy6l0JzXF3+DnP4lmYTvoGummFOwJvHHCLxucBFhq7c0Mo2Xg+pzI/NDtRJkTIoFuteWDt5C"
    b"cFvhjtQjVdJodmrCH2AajQ0gbR+GBdgp/45Def9crb+7P5wxBsv/UyaWPybqD0UnTroGPSITvuLYbaFxRfv/uRvgtlVl+v90+9BJ"
    b"CpPCHVY+RcLYeWY5Kqhc2NvCosip6R3i/i9FuCONueBVMDvs0eb2AlYL+qh0WxGtR+tKzk1o3Aud3MuCf8EPEhKPkOJHk0s9Cd1a"
    b"jX5zjR015v9zvKtOlDA4ET6jwqB0FQ9xySHrLHmlHj5ZcLH3HM6iMQ5Tsq/QjnUed1uNrJGajDdENHAf9jFHoPIpJB0cjEftuqNL"
    b"tPetuyq8oz0Oq1NpQoYMk8T6NvRRaIc3kQotyZdAMA6wRuaOXzfH44uvSwjPURPQi7KeeBGgcYWAv2VbWploMdGX7TpIfXUslUDk"
    b"kjOLcHSW4mPSo8wl2hiicpJrcpZcg+ygw8fBky5vc30UJu9kYws916pKYT5ZSuYqHxs/B5yWtR1vQ6nzqYSJJ25I/sYI6xMTeula"
    b"Bd5FE0Ay377grLkIgVSupfPO4jUhXS+/6W2fSTKQXJ3Fow8Dubjew53YmLMpNCC+jdn5XhQqXgcnyEDf8T/A/nfFVZGC8dlZar+Y"
    b"laZCvf7T+XHNNR5sDAIWFpPesFjdhkxVTiLdgaZqKonSEjzpTrf5yytj/I//EAbkdoET9sZqHSHKqPCKCyCLlH2fl1Zd6uNUPTfP"
    b"LO5p92++X0hmZNkfS4FNtY13jclIt8kG/zEf2ZyEVdZ042cOlayqBns/CIywF/K2PtVyE9sy6zx0Sll2RRcSL5ry6q0+I54aB22P"
    b"MhJJwZ3p1+3aw09Y/hiDCZ5cemfcl499OgFFWKGRGGcqVkSSSy/zcL24DzfMUXK1EZPhss+KRhDRpAUqqZhXtySxBBciBRLnPPgb"
    b"6pzop833dWna36COpQ3/y1mrDBasH7YvkbAUwh7e5PWsqiuDlIsYNajy7IG5beydwKaJCynfxrh5Oru9k/i2FmboY5B1s1aoLof8"
    b"s8AfKoNEV+xOg/R0ngxmzCmLwqvPfhVkCCNFpjg1vPDFMLzOh8Rq8qXi/f9VpdpuWT1RX3Nf9uLhiMu1JAazuxD+ViS9bEl0AL+C"
    b"HJh2a/FKO9HrY6fT0ETeJ2qYHo3iiBw8GEx0Y/wKTaq6NCcIR1Zs6D/xC6swiUmoZZTiIk5xFhKGoPsCnBEYRG9FA0buw4D3p2ti"
    b"zRBXP3xyl60evK/uFORkJbVdmTndbwpMwLgVXc0Mk4n6jPqXIAKzBWu/Ec5ixl9jXGzLPIQFoGP2+1NLLLpiXbFfdtnvKF211gzf"
    b"u5UsV7Qtm6OWk6w5c2ADhPQrpd+VusSt2Tlkq42PtKg4eJpjrllZ3lWCiw+m5geJol/QDYG8R2+puJmar5/d96fUG/Afvo18AOvf"
    b"q1KDvWMtp9fwdPth+Zzgl7pv70EoUqq59AWJgwZ2hNmeoWEAzoGqPab1XRqvPNDHJ+JAFX0U/OGhXTHZbT+EaO/RyJcf2b9HPuC+"
    b"EFuzQpx0FoAY9gBNC0vPSXahbzkwMo/0vDWuIFT9JfUGapO9o7qb32WGmNn6ivDIj/3TvlEoHrMAHzGNvMq6wcc5StjhNT11cfFs"
    b"NLThgfISsTumBciLnUpk+QiYD1iPnf8T6c/cYkiEX4xg4idhRyayDF5uK0iubB24jsu7BT32KDBoeCIUHX5bJhw7qj4h/iYMaDND"
    b"jqFxHJfj/bnjHLmC5HRmCG8xKXpJFJPWeO5niO7VlNOJFlxC/TSZ3F1PZeIW4TkiMUs+4+52Y/lBnL1JedPcO4gO/TsJ9bJdBTNT"
    b"xo/7prcA72D6xUOiTMuQ3R+EizYhQIatZs/0C/ML7QKEF0o25TpbbKlxYaFSMd82yHt1zgLl+T6mX/cDzTRT4u4GkNdFvhloo1Kr"
    b"GsGbDQeWhF5BRSFYrLbWY9HNm8GP0Vs4+4dq/PQy5cM6ZfGevc3ZF9xRIZFqIl7AsbS51ZKK92phR91wi2G1iou0iw9aqmkH2Fk1"
    b"F7XBcPMnKYyQtFUSZi1kuLo5PW1exCJHIThMgBFTxdcj49m6uU1HbBOcYVMK8qLDtFM/V8N6nerMOQcp9QP10b7N7NVttM8Y6CjZ"
    b"C9S8GleQEftIpn44oVDfpYP4kIiadJDwEduF39Cc6QaLKvidrtQ53g9wRJjnuHxkUTBgKyFbGs5Z2OIF3yM/o/uIZgDjSRDatqvv"
    b"lk4O24VsVEgxoRY0Y9WtklsyscJzBu1T5nfbXy1cTe6EtGfxls3p5Dp1iU6G+CfWsySP2c8TJTgPS+7PutOyJ9m0px72luIboNwz"
    b"KF0P6rqIg0nK5+JbQyyg18oUAzTex4XlOvkXFHVhDrkkRuloCTCAfeP9+q0p0lRXzVcxik/pfx0MEp4XbhhvCeN4gbHYpZ4kNv+z"
    b"vfpy6KdfAoWsjx/+uJqLy0XUwnyMCLBPZrcRl+1Z8/7ebCLpvzA4SndM5uLkQGNtr0NCNF+V9YwbSyhEASW8f3d/WFSopVqxE8Fn"
    b"SO6Ov3M7l+cDpKiwNuDn1AbhLUhM3ofhXsfaMw8QELKKuJkrsUtzGRdo4nT8F4e0oE2zSBex3XfPpfFKI9sueCOdNl1OGuGs+Uo8"
    b"LWhv5srBD4X1wJrHu2GIYQzTJ934Sf50oJSe9LAexpdKy2Gx/HhRPo/zL3xKlKYa4eIQOiLa6rVLQXBTd50UJ9wEcn3MpJRTlXeD"
    b"AAxWC2zQnao7H30Tc4T4pmOWkwmOPHkdYtWr97Wog8akJf5jVN47IZWGjgyawPOKazw6s61fziiW43ztB/IDqgMhW5LiRMJXPxcE"
    b"CyaPFBuQ8mlwrzEpx64HcMB08CDc9mqvfHS4dLd4lruHf/Kam2gPBA8Sh5Fj72/GEI0G48fO0DZ/SfGYBHS2sL+fxLbcqAcs8gsE"
    b"r9X+Y7ibdQ2hz1+GkG8l5rfp9TfcjxueLkhz1O40NXwlscLFtM0C2iPPqvt5n4PMjjl8MJEDfbiiI3+OKDBmCTCmflKBiNyaONYm"
    b"A/zFMQ8p/7/58K/OR2fJYJ/mtASd/xuey00Uo2etRtSackzUS/SlIncdonEe69PTjc8g2aYswm1zXDcz148gvkLi9SUYkw2ETPip"
    b"0ACMalrdlmTK0971/dhhusKKwCv+QGojjYHkdTwDlHOsTrdL34BxxFkRZsZVtau1yUT5fqpNoBji/o1oGmxLcy3pIY/LPJWHAlxX"
    b"fHOxIg8sz4/HbvAHqyLZzzUCiFuDoHMVclVn5vn2zsbYikB90AUzCf85+qM18BVyj5WEGeGUlOR7TvezVmkJ7hGYDLLn3xuTN4Uv"
    b"i+Nsp22VEbysHYWuRK3TXQW8F2C3gNciw2i2QV0LOJukzTekbbAJQMI/IE2sb0o69Zbi0aKoZJwFUtD1XZb702fKxgSnyc9ECRjY"
    b"0n4+Cq9ZoJPk8SkdSLFtUppFMbP+CRYuW1qrFIVPw2LQP3t6Xlqgzfg4Ia1WHoWyPnZ2Zj8S8syDdAMnfos1lOfvhLKHc7tSwj8V"
    b"XuEzSxYU3sgTpPh+h56DrTufoxuZtA7bi/OUibS/0gQItPs4idYWk/NDmMaKae/V7MvRSvvuszxcPCbgZ0weMrrKCBbUldeb2Mzo"
    b"2kIozb+/Z+wh39rd6DEssSlShaS4ly7eSK8tgeV6HYpvZfeMyWr5mhz25zSYA6rFeyc/qPKEb6R+B0If3SYy3eeaZ19RBk/15P+0"
    b"JhoNS5jv5qb0AAIp8RKzGX/flkGMRHCJ7/IAtA7gqHddQctQSjsmZfA0JkDJVgOEU5NPxDMHKCir4fJCAu46tmLBe5F9N5Xw0iq2"
    b"WgvYEqESh1E2O6tM5kgMmG1J8fNxZ4nVVATHaonsHDwXsDsOYeAJFBOydVBeqBI7p/zKIWXax6Kwq+KurEY3ZI/h6BxON4EwxpU1"
    b"U3lpQCD7hAnhd9Pq1/8HdELkZ5esCkAZwMrbvqYuNDo/yFvppi0SapqGvPKATfUoSR1jIUBC5V40/K1YADkBcnkm2z/uu3bOl3rb"
    b"amslqKYYkon7nodcknlT7jfZFrovt4NJVK5lJY1avHToLvMC0GEiJbl6v355FlCXH1U5qrtvsVLXM+G7Z7ICD7kvCrPndt218vyu"
    b"XFtd/6sqn9U7BGBjiooyJBD5OrhXBlhXKKqThaGy5xIF3n7QKxTgeqdM51X2PnYD+oKNfz0bbzBW07AvcUuov903Oxat+zX6fjX2"
    b"lquPpm+oTIVfh+hUwAao7akyk/Mym0NhDpdQ31hcmN1KICnBtBJb71Y1M4avDsO85ze3aKXEraD9WBVHfRl5LRK6xYwqR4KefGcw"
    b"dHAisdwY0vexoOq/N4aARF3u7gL6D+U8nYDsAW3KlIlLikTbqba1WqikzMY04N27FyVJ70qDbg7RfISo8J5RH3vARKuu+utG4i/V"
    b"JttmsdEm4PIyyoQppHyUGkNH5ylrWV6kvcc9IZM+hY/fqW/IKRSX57+5gyerSdP/F/NGh5sbrRsvTemRsUQUsO9f/8OUDKEe7x/b"
    b"8GpGWQGYyssyruyvB63krC4l8AL+U9tmdCqgeU2FP86/pPzg8k3B8PdKuKanxV59COH39wljUe4goKq4DtPaArBKxvi2Wv80LRKa"
    b"4QU10SuBvnxRnWJNQPKsEdnD9Y3Dvib0T9yz+pbeLYuHsoeyeBckgJXAl3e5UJoQ3bBQcTXHjSP5v16LJiKn6yi81Xhjlphnl4ZQ"
    b"NpRbfWYZLW2V8hVLf5TunESk5uKNR0Q+wE7o23JEBk9BcSklm/3Dz0TXRbvvd/N4nYFg36wvukS/qarVPDL9RA8bnyMvTa0W3AF7"
    b"KKBQiqnakP8vl5WqU+mdUJtAQvxYsBd1QWaP5RZHpiPNt0P1VYBIYGOm7Bk+Ve1Q5oiCRCF7c7uP6FP8/IOBhDfMe5FzZQIH2xa2"
    b"X5+GGlYrK6s/9ulGqmhDCqySlzYAJIqdWNDJqFhMFbrXdWhdTDvgeH8um4Q7GCxAoZ6GHYMLDLB0JcE2tlCiMU3UhWx5wXta9Nj5"
    b"owdHt2upq3YnD2eHHOTPJ5XEpjWb8Ar629a2v/w8he469u47NTY8mte274Tn07sB1RCIagOczKbdVH29MuXR9v1I6PGxCeeg3Rdz"
    b"OKeqwr+1B7F5y7umzmssF9lq2rHlDn+v4FlYUSyS7DSOeBs+9KuVHk/ogbx9XptUhRBIFxpjvMd3ur4Vsh3OKV/UYEhM/MZShySI"
    b"Gs3Lqdlz2yRKllRNOhcri76XYr7Cmsd6wIZIPN764wZTiJpGSpbufxSzBgAssgIvp2u/3coisPeIfY3kFZl7GoLCKhVK2ZAcb0wY"
    b"qqGbnY8SuThlw9Wgy9YguJBQ/5Ws5FN+FT7S3RvRZtMBz+r/YIJheKWlGugPUQJ/+310mQeWjYTk5xg5O+5y0qyKofIYEyOIHx+4"
    b"rlvRbIw5QmL0CYZ8SlmHpiSar4f7kPGWE0P4w8Lo8iTlaf0lFnoRactL1uBb3BFmPtiIjKSXjMi4JzcjCF3Zuqu+I8uur2bhtMgT"
    b"lXGIQp3ggtMidGypPfOUIsSbKjUnM/6ydvb5ZZWoq8/2IaRsPZan/2NNSm5Dv9TV3j77JR2qXR1uMvp/vKgHxtmr6/xZErtPcBGl"
    b"Y4nbGkLzJ46I6No1TSZgOalwnrLZwlgumlZyeZ306R5qZfBGv1Dfvys7B8JLLmu0JQGGysoEhFIMiBh1OW2B35PAAAAAABgeQTKX"
    b"noR0AAHZtALQrAaFnHLfscRn+wIAAAAABFla"
)
# fmt: on


def upper_verified(payload=UPPER_TABLES):
    """Prove the reciprocal-speed bound in a separate namespace."""
    from itertools import combinations

    C = json.loads(
        lzma.decompress(base64.b64decode(payload)),
        parse_float=reject_real,
        parse_constant=reject_real,
    )

    def integers(data):
        if type(data) is dict:
            return all(integers(x) for x in data.values())
        if type(data) is list:
            return all(integers(x) for x in data)
        return type(data) is int

    assert integers(C)
    CUTS = C["start"]
    HIGH = C["top"]
    SKEW = np.array(C["skew"], object)

    D = 10**16
    B = 10**17
    A = 10**12
    T = C["steps"]
    MASK = C["masks"]
    BIAS = C["bias"]
    G = C["gauge"]
    U = range(11)
    S = range(3)
    SCALE = B**3 * A**2 * D**4
    assert SCALE == 10**139
    KEYS = [(d, u, v) for d, u, v in product(range(21), U, U) if d or u <= v]

    def support(lo, hi, aux):
        return [3 * x + l for x in range(lo, hi + 1) for l in S if not l or x in aux]

    SITE = support(-3, 6, [2, 3])
    Y = support(-4, 8, [2, 3, 4])
    Z = C["rawSupport"]
    FY = [(i, j) for i, j in combinations(Y, 2) if i // 3 <= 4 or i % 3 or j % 3]
    FZ = list(combinations(Z, 2))
    assert len(SITE) == 14 and len(FY) == 165 and len(FZ) == 66
    assert len(KEYS) == 2486

    def lives(u, r):
        return r == 0 or (0 < r <= 4 and not (MASK[u] >> (r - 1)) & 1)

    def transform(u, x):
        if x < -4 or lives(u, -x):
            return (0, u)
        h = max(x, 0)
        missing = sum(
            1 << (j - 1) for j in range(1, 5) if h - j != x and not lives(u, j - h)
        )
        if missing not in MASK:
            missing |= 8
        return (h, MASK.index(missing))

    @lru_cache(None)
    def jumps(u, v, d):
        arr = []
        for j in range(5):
            if lives(u, j):
                arr.extend([(-j - 1, 2), (-j + 1, 2)])
            if lives(v, j):
                arr.append((d - j, 4))
        return [
            (rate, h, t)
            for x, rate in arr
            for h, t in (transform(u, x),)
            if (h, t) != (0, u)
        ]

    @lru_cache(None)
    def mark(c, r):
        return A * ((1, -1, 0) if r == 1 else (1, 1, -2))[c] - BIAS[r]

    @lru_cache(None)
    def atom(j, c):
        x, r = divmod(j, 3)
        if not r:
            return A * int(x >= 0)
        return mark(c, r) if x == 0 else 0

    @lru_cache(None)
    def P(j, c):
        x, r = divmod(j, 3)
        return sum(
            T[lag + 7][r][s] * atom(3 * (x - lag) + s, c)
            for lag in range(-7, 8)
            for s in S
        )

    @lru_cache(None)
    def site(u, x, c, j):
        if j in SITE:
            return sum(
                a * P(k - 3 * x, c)
                for k, a in zip(SITE, C["sites"][u][SITE.index(j)], strict=True)
            )
        return B * P(j - 3 * x, c) if j >= 21 and not j % 3 else 0

    @lru_cache(None)
    def pg(u, x, c, j):
        if j < -30:
            return 0
        t, l = divmod(j, 3)
        return sum(
            T[lag + 7][l][r] * site(u, x, c, 3 * (t - lag) + r)
            for lag in range(-7, 8)
            for r in S
        )

    def laws():
        out = []
        meta = []
        for x in range(-10, 16):
            for u, c in product([0] if x == 15 else U, S):
                v = []
                meta.append((x, u, c))
                prev = 0
                for y in range(-3, 23):
                    scalar, f, g = [site(u, x, c, 3 * y + k) for k in S]
                    d = scalar - prev
                    p = f * A + d * BIAS[1]
                    q = g * A + d * BIAS[2]
                    base = 2 * A * d
                    v.extend([base + 3 * p + q, base - 3 * p + q, base - 2 * q])
                    prev = scalar
                assert min(v) >= 0 and sum(v) == 6 * B * A**2 * D
                out.append(v)
        return np.array(out, object), np.array(meta)

    LAWS, META = laws()
    M = 6 * B * A**2 * D

    # Temporarily use larger windows for commutators, then restrict to the active part.
    II = np.arange(-35 * 3, 40 * 3)
    XX, CC = np.divmod(II, 3)
    DIF = XX[None, :] - XX[:, None]
    JJ = np.arange(-14 * 3, 27 * 3)
    idx = JJ - II[0]
    crop = np.ix_(idx, idx)

    def stencil():
        op = np.zeros(DIF.shape, object)
        m = np.abs(DIF) <= 7
        g, r = np.nonzero(m)
        op[g, r] = np.array(T, object)[7 - DIF[m], CC[g], CC[r]]
        assert np.array_equal(op, op.T)
        return op

    def siteop(h, u):
        pos = 3 * h + np.array(SITE) - II[0]
        op = np.diag(((XX > h + 6) & (CC == 0)).astype(object) * B)
        op[np.ix_(pos, pos)] = C["sites"][u]
        assert np.array_equal(op, op.T)
        return op

    def shift(k, pflag=False):
        v = np.where(abs(DIF) == k, np.sign(DIF), 0)
        return (
            v * ((CC[:, None] == CC[None, :]) & (CC[:, None] == 0 if pflag else True))
        ).astype(object)

    def skew(ks, vals):
        op = np.zeros(DIF.shape, object)
        for (i, j), v in zip(ks, vals, strict=True):
            op[i - II[0], j - II[0]] = v
        return (op - op.T)[crop]

    def vertical():
        op = np.zeros(DIF.shape, object)
        for (d, i, j), c in zip(G["RAW_SPECS"], G["rim_raw"], strict=True):
            m = (DIF == d) & (CC[:, None] == i) & (CC[None, :] == j)
            op[m] += c
        return op - op.T

    def sprod(M, N):
        # Sparse product of integer maps, with no numerical approximation.
        result = np.zeros((len(M), N.shape[1]), object)
        for i, j in zip(*M.nonzero()):
            c = int(M[i, j])
            k = N[j].nonzero()[0]
            if len(k):
                result[i, k] += c * N[j, k]
        return result

    def core():
        p = stencil()
        U1 = sum(x * shift(k) for k, x in enumerate(C["shifts"], 1))
        U2 = sum(x * shift(k, True) for k, x in enumerate(G["rim_pp"], 1))
        slope = D * U1 + sprod(U2, p)
        V = vertical()
        result = []
        for u in U:
            K0 = siteop(0, u)
            w = sprod(slope, K0)
            g = (w + w.T)[crop]
            assert not g[JJ >= 18 * 3].any()
            E = 4 * B * D * skew(FY, C["flux"][u]) - g
            F = 4 * skew(FZ, C["rawFlux"][u])
            R = -sprod(V, K0)[crop]
            result.append((E, F, R))
        return result

    @lru_cache(None)
    def onrow(h, u):
        return siteop(h, u)[crop]

    np.seterr(all="raise")
    assert __debug__

    def validate():
        assert np.dtype(float).itemsize == 8 and np.finfo(float).nmant == 52
        assert MASK == [8, 9, 10, 11, 12, 13, 14, 15, 0, 4, 6]
        assert len(T) == 15 and np.array(T, dtype=object).shape == (15, 3, 3)
        assert all(not T[k][i][j] for k in (0, -1) for i in S for j in S if i or j)
        scalar = [t[0][0] for t in T]
        assert min(scalar) >= 0 and sum(scalar) == D
        assert sum((k - 7) * v for k, v in enumerate(scalar)) == 0
        assert all(P(3 * x, c) >= P(3 * x - 3, c) for x in range(-7, 8) for c in S)
        assert all(
            2 * A + 3 * l * BIAS[1] + m * BIAS[2] >= 0
            for l, m in zip((1, -1, 0), (1, 1, -2))
        )
        assert LAWS.shape == (828, 78) and not LAWS[0, 76:].any()
        assert len(C["shifts"]) == 8 and len(G["rim_pp"]) == 4
        assert all(
            abs(d) <= 8 and i in (1, 2) and j in (1, 2) for d, i, j in G["RAW_SPECS"]
        )
        assert Z == support(1, 6, (2, 3, 4))
        assert len(C["sites"]) == len(C["flux"]) == len(C["rawFlux"]) == 11
        assert all(np.array(mt, object).shape == (14, 14) for mt in C["sites"])
        assert CUTS[0] == -11 and CUTS == sorted(set(CUTS)) and 2 <= len(CUTS) <= 27
        assert CUTS[-1] <= HIGH <= 15
        assert SKEW.shape == (11, len(CUTS), len(CUTS))
        assert np.array_equal(SKEW, -SKEW.transpose(0, 2, 1))
        for u, x in product(U, range(-10, 22)):
            h, w = transform(u, x)
            assert h == max(0, x)
            for j in range(5):
                if lives(w, j):
                    assert h - j == x or lives(u, j - h)
        return sum(
            k * v for seq in (C["shifts"], G["rim_pp"]) for k, v in enumerate(seq, 1)
        )

    def nearest(x):
        a = np.asarray(x, object)
        assert all(type(v) is int for v in a.flat)
        f = a.astype(np.float64)
        assert np.max(abs(f)) <= 1.0e95
        return f

    def tables():
        # The scale factors equalize all three contributions at SCALE.
        blocks = core()
        e, f, r = (np.array(q, object) for q in zip(*blocks))
        e = nearest(e)
        f = nearest(f * (B * D**3))
        r = nearest(r * D**2)
        atlas = list(product(range(-21, 52), S))
        pa = nearest([[P(int(j) - 3 * x, c) for j in JJ] for x, c in atlas])
        raw = nearest([[atom(int(j) - 3 * x, c) for j in JJ] for x, c in atlas])
        gs = []
        gps = []
        pd = []
        for u in U:
            t = np.array(
                [[site(u, x, c, j) for j in range(-102, 141)] for x, c in atlas], object
            )
            gs.append(nearest(t))
            gps.append(
                nearest([[pg(u, x, c, j) for j in range(-102, 141)] for x, c in atlas])
            )
            bins = []
            for d in range(-20, 21):
                level = [v - 1 - d for v in CUTS[1:]] + [HIGH - d]
                assert min(level) >= -34 and max(level) <= 46
                endpoints = t[:, 3 * np.array(level) + 102]
                jump = np.diff(endpoints, axis=1, prepend=0)
                assert jump.min() >= 0
                bins.append(nearest(jump))
            pd.append(bins)
            site.cache_clear()
            pg.cache_clear()
        charge = nearest(SKEW * (A * B * D**3))
        ext = np.searchsorted(CUTS[1:], np.repeat(np.arange(-21, 52), 3), side="right")
        charges = charge[:, ext]
        charges[:, np.repeat(np.arange(-21, 52), 3) > HIGH] = 0.0
        return e, f, r, pa, raw, gs, gps, pd, charges

    @lru_cache(400)
    def sale(u, h, w):
        return nearest((onrow(0, u) - onrow(h, w)) * (B * D))

    def forward(u, v, d, n, m):
        sl = slice(60 - 3 * d, 183 - 3 * d)
        op = E[u].copy()
        total = abs(op)
        events = jumps(u, v, d)
        assert len(events) <= 15
        for rate, h, w in events:
            a = rate * sale(u, h, w)
            op += a
            total += abs(a)

        def contract(p, t, s, f, r, c, g, q):
            return (p @ s + t @ r) @ q.T + (t @ f) @ g.T + c @ PD[v][20 + d][:m].T

        values = (
            PA[:n],
            AT[:n],
            op,
            F[u],
            R[u],
            COST[u, :n],
            G0[v][:m, sl],
            GP[v][:m, sl],
        )
        raw = contract(*values)
        a = [abs(t) for t in values]
        a[2] = total
        return raw, contract(*a)

    def sheet(d, u, v):
        n = 159 + 3 * d
        a, b = forward(u, v, d, n, 159)
        c, e = forward(v, u, -d, 159, n)
        z = (a + c.T) - 2.0**-42 * (b + e.T)
        assert np.isfinite(z).all() and abs(z).max() <= 1.0e149
        return z

    """Shorter one-sided exterior dot products with exact integer factorization."""

    def compress_weights():
        # Factor the common three-label proportions at ordinary scalar levels.
        part = np.array(
            [
                2 * A + 3 * l * BIAS[1] + m * BIAS[2]
                for l, m in zip((1, -1, 0), (1, 1, -2))
            ],
            object,
        )
        assert min(part) >= 0 and sum(part) == 6 * A
        w = LAWS.reshape(828, 26, 3)
        simple = w.sum(axis=2) // (6 * A)
        for k in range(26):
            if k not in (5, 6):
                assert np.array_equal(simple[:, k, None] * part, w[:, k, :])
        small = np.hstack([simple[:, :5], LAWS[:, 15:21], simple[:, 7:]])
        assert small.shape == (828, 30) and small.min() >= 0
        return nearest(part), nearest(small)

    def short_windows(z, anchors):
        n, m = z.shape
        assert n % 3 == 0 and 159 <= n <= 219
        assert anchors.min() >= 0 and anchors.max() < n // 3 + 25
        f = np.empty((n // 3 + 50, 3, m))
        f[:25] = z[0]
        f[25:-25] = z.reshape(n // 3, 3, m)
        f[-25:] = 0.0
        h = f[:, 0] * PARTS[0] + f[:, 1] * PARTS[1] + f[:, 2] * PARTS[2]
        base = np.lib.stride_tricks.sliding_window_view(h, 26, axis=0).transpose(
            0, 2, 1
        )
        w = np.empty((len(anchors), 30, m))
        w[:, :5] = base[anchors, :5]
        w[:, 5:8] = f[anchors + 5]
        w[:, 8:11] = f[anchors + 6]
        w[:, 11:] = base[anchors, 7:]
        return w

    def project(z, active):
        # The index list is sorted with no repetitions.
        assert len(active) > 0 and (np.diff(active) > 0).all()
        nums = active // 828
        step = np.r_[0, np.flatnonzero(nums[1:] != nums[:-1]) + 1, len(active)]
        anchors = nums[step[:-1]]
        out = np.empty((len(active), z.shape[1]))
        win = short_windows(z, anchors)
        for k, (i, j) in enumerate(zip(step[:-1], step[1:])):
            if active[j - 1] - active[i] == j - i - 1:
                beg = active[i] % 828
                mat = W30[beg : beg + j - i]
            else:
                mat = W30[active[i:j] % 828]
            np.matmul(mat, win[k], out=out[i:j])
        return out

    def focus(address, length):
        m = np.zeros(length + 78)
        idx = 3 * (address // 828) + np.arange(78) - 75
        np.add.at(m, np.maximum(0, idx), W[address % 828])
        return m[:length]

    def lower(z):
        return z - 2.0**-44 * abs(z)

    # Connectivity of a four-row window. Row 0 is the inner row of each
    # half. Expose the components that cannot yet reach the exterior.
    def components(nodes, edges):
        seen = set()
        for x in nodes:
            if x in seen:
                continue
            queue = [x]
            part = set()
            while queue:
                t = queue.pop()
                if t not in seen:
                    seen.add(t)
                    part.add(t)
                    queue.extend(edges[t])
            yield part

    def side_signature(u, h, v, x):
        # Row 0 has leader 0. Row 1 has leader h. A possible row beyond
        # row 1 can reach no farther than h+x+3. Keep every possible link.
        sites = {
            (i, b - k)
            for i, (b, w) in enumerate(((0, u), (h, v)))
            for k in range(4)
            if lives(w, k)
        }
        reach = set()
        adj = {}
        for i, t in sites:
            if (
                (h if i else 0) - t == 3
                or (0 if i else h) - t >= 4
                or (i and t <= h + x + 3)
            ):
                reach.add((i, t))
            adj[i, t] = {(i, t - 1), (i, t + 1), (1 - i, t)} & sites
        parts = []
        for group in components(sites, adj):
            if group & reach:
                continue
            expose = tuple(sorted(-t for i, t in group if i == 0))
            if not expose:
                return None
            parts.append(expose)
        return tuple(sorted(parts))

    @lru_cache(None)
    def signatures(u):
        # x<-6 gives no additional possible support, and at x>=-3 even
        # lag zero could meet the farther neighbour.
        tags = [None]
        table = np.zeros((98, 11, 4), np.uint8)
        for k, h in enumerate(range(-43, 55)):
            for w in U:
                for i, x in enumerate(range(-6, -2)):
                    s = side_signature(u, h, w, x)
                    if s not in tags:
                        tags.append(s)
                    assert len(tags) < 256
                    table[k, w, i] = tags.index(s)
        return tags, table[
            :, META[:, 1], np.clip(META[:, 0] - 5 * (META[:, 2] != 3), -6, -3) + 6
        ]

    @lru_cache(None)
    def linked(d, u, v, left, right):
        # Nodes are unrooted components, represented by the lags they
        # expose. A connection to a rooted component or to the unknown
        # tail of the other half suffices.
        nodes = [
            (i, k) for i, parts in enumerate((left, right)) for k in range(len(parts))
        ]
        edges = {p: set() for p in nodes}
        roots = set()
        parts = left, right
        for i, k in nodes:
            for lag in parts[i][k]:
                b = lag + (-d if i else d)
                if b < 4 and not lives(u if i else v, b):
                    continue
                for j, run in enumerate(parts[1 - i]):
                    if b in run:
                        edges[i, k].add((1 - i, j))
                        edges[1 - i, j].add((i, k))
                        break
                else:
                    roots.add((i, k))
        return all(block & roots for block in components(nodes, edges))

    @lru_cache(None)
    def classes(u, keys):
        return np.isin(signatures(u)[1], keys)

    @lru_cache(None)
    def windows_allowed(d, u, v):
        # Partition the left side by its list of compatible right signatures.
        L = signatures(u)[0]
        R = signatures(v)[0]
        bins = {}
        for k in range(1, len(L)):
            poss = tuple(j for j in range(1, len(R)) if linked(d, u, v, L[k], R[j]))
            if poss:
                bins.setdefault(poss, []).append(k)
        return tuple(
            (classes(u, tuple(ll))[: 78 + d], classes(v, rr)[:78])
            for rr, ll in bins.items()
        )

    def needed(z, allowed):
        bad = z.min(axis=0) < 0
        if not bad.any():
            return np.empty(0, dtype=int)
        beta = z[:, bad].min(axis=1, keepdims=True)
        # Test all 828 laws at every slide. Flatten in slide-major order.
        anchors = np.arange(len(z) // 3 + 25)
        vals = short_windows(beta, anchors)[:, :, 0] @ W30.T
        assert vals.shape == allowed.shape
        return np.flatnonzero((vals < 0) & allowed)

    def minimum(z, allowed):
        # Test all opposite inputs with a potentially negative entry.
        n, m = z.shape
        assert 0 < m <= 32 and n % 3 == 0
        values = z.min(axis=1).reshape(-1, 3).min(axis=1)
        q = np.pad(values, (25, 25))
        q[:25] = z[0].min()
        sel = np.flatnonzero(
            np.lib.stride_tricks.sliding_window_view(q, 26).min(axis=1) < 0
        )
        if not len(sel):
            return np.zeros(m), np.zeros(m, dtype=int)
        rows = short_windows(z, sel).transpose(0, 2, 1).reshape(-1, 30)
        dots = (rows @ W30.T).reshape(len(sel), m, 828)
        np.copyto(dots, 0.0, where=~allowed[sel, None, :])
        t = dots.argmin(axis=2)
        a = np.take_along_axis(dots, t[:, :, None], axis=-1)[:, :, 0]
        j = np.arange(m)
        i = a.argmin(axis=0)
        return a[i, j], sel[i] * 828 + t[i, j]

    def validate_sheet(z, L, R):
        if z.min() >= 0:
            return (1, 0, 0)
        z = lower(z)
        left, right = needed(z, L), needed(z.T, R)
        if len(left) < len(right):
            z = z.T
            right = left
            L = R
        if not len(right):
            return (0, 0, 0)
        pr = project(z.T, right)
        keep = pr.min(axis=1) < 0
        if not keep.any():
            return (0, len(right), 0)
        act = right[keep]
        pr = lower(pr[keep])
        todo = [np.arange(len(act))]
        certified = 0
        chunks = 0
        while todo:
            groups = todo[-32:]
            del todo[-32:]
            env = np.array([pr[g].min(axis=0) for g in groups])
            least, witness = minimum(env.T, L)
            for t, g in enumerate(groups):
                if least[t] >= 0:
                    certified += len(g)
                    chunks += 1
                    continue
                pos = witness[t]
                if len(g) == 1:
                    raise ArithmeticError((int(pos), int(act[g[0]]), float(least[t])))
                sub = pr[g]
                j = np.argmax(np.ptp(sub, axis=0) * focus(pos, pr.shape[1]))
                high = sub[:, j] > (sub[:, j].max() + sub[:, j].min()) * 0.5
                if high.all() or not high.any():
                    high = np.arange(len(g)) < len(g) // 2
                assert high.any() and not high.all()
                todo.extend((g[high], g[~high]))
        assert certified == len(act)
        return 0, len(right), chunks

    def distinguish(w, meta):
        # Reuse slots with a duplicate law. At -10 only the blank matters.
        # At 14 the dense mask dominates and the projected law is identical.
        spare = []
        assert w.shape == (828, 78)
        for i, (x, u, c) in enumerate(meta.tolist()):
            if x == -10 and c:
                assert np.array_equal(w[i], w[i - c])
                spare.append(i)
            if x == 14 and u:
                assert np.array_equal(w[i], w[i - 3 * u])
                spare.append(i)
        assert len(spare) == 52
        extra = []
        for u in U:
            for x in range(-5, 2):
                # A horizontal run ends at k. Replacing x+3 by x-2 in
                # the reach test can affect the run only at these levels.
                if any(
                    lives(u, k) and not lives(u, k + 1) and x - 2 < -k <= x + 3
                    for k in range(3)
                ):
                    extra.append((x, u, 3))
        assert len(extra) == 47
        part = np.array(
            [
                2 * A + 3 * l * BIAS[1] + m * BIAS[2]
                for l, m in zip((1, -1, 0), (1, 1, -2))
            ],
            object,
        )
        assert min(part) >= 0 and sum(part) == 6 * A
        out = w.copy()
        result = meta.copy()
        for pos, (x, u, c) in zip(spare, extra):
            i = 3 * ((x + 10) * 11 + u)
            assert meta[i : i + 3].tolist() == [[x, u, t] for t in range(3)]
            v = part @ w[i : i + 3]
            assert not (v % (6 * A)).any()
            out[pos] = v // (6 * A)
            result[pos] = x, u, c
        assert (out >= 0).all() and (out.sum(axis=1) == M).all()
        return out, result

    speed = validate()
    assert speed == 244708886786418781
    LAWS, META = distinguish(LAWS, META)
    W = nearest(LAWS)
    PARTS, W30 = compress_weights()
    E, F, R, PA, AT, G0, GP, PD, COST = tables()
    stats = np.zeros(3, np.int64)
    covered = 0
    possible = rectangles = 0
    for i, (d, u, v) in enumerate(KEYS, 1):
        matrix = sheet(d, u, v)
        for Lgate, Rgate in windows_allowed(d, u, v):
            assert Lgate.shape == (78 + d, 828) and Rgate.shape == (78, 828)
            assert Lgate.any() and Rgate.any()
            stats += validate_sheet(matrix, Lgate, Rgate)
            possible += int(Lgate.sum()) * int(Rgate.sum())
            rectangles += 1
        covered += 828**2 * (78 + d) * 78
        if i % 500 == 0 or i == len(KEYS):
            print(
                "upper sheets",
                i,
                "screens",
                stats.tolist(),
                file=sys.stderr,
                flush=True,
            )
    assert covered == 11728151113536
    assert possible == 3900739005715 and rectangles == 2601
    print("upper eligible pairs", possible, file=sys.stderr, flush=True)
    return Q(B, speed)


if __name__ == "__main__":
    high = upper_verified()
    # Discard references held by local upper-operator caches.
    import gc

    gc.collect()
    low = solve()
    print(json.dumps({"interval": [str(low), str(high)]}))
