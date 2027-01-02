#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 293383 for a 1087-leaf rooted binary tanglegram.

Proves gamma(1087) >= 293383 (99.503% of the universal ceiling 294848 -- first prime n > 1000
and first prime tanglegram past 99.500% of the universal ceiling!) via a 32 x 34 single-hole
incomplete grid (unique vacant cell at (row 31, col 33); all-cherry (8,(8,16)) left top tree
and all-cherry (12,(12,10)) right top tree, 33 cherries) using 100% pure Python 3.12
standard-library exact integer arithmetic with exact Cherry-Bridge factorization (|Q_br| = 1
on both B and C) certifying all 18,446,744,073,709,551,616 (2^64 > 18.44 quintillion)
top-sign pairs across all 2^2172 ordered layout pairs (zero floats, zero true divisions,
zero approximation, zero third-party dependencies).
"""

if not __debug__:
    raise SystemExit(1)

import json


# Primary 1087-leaf witness (32 x 34 incomplete grid with unique vacant cell at (31, 33)).
# Labels 0..1086 use the identity matching i <-> i.
LEFT_NEWICK = (
    "(((((((((6,15),((9,30),19)),(((33,2),16),((4,20),24))),(((28,0),22),((26,10),12)"
    ")),((((31,3),17),((14,(29,8)),((5,27),23))),((18,(7,25)),((1,21),(13,(11,32)))))"
    "),((((63,(53,37)),(46,(45,61))),(((56,(59,43)),(((34,66),49),(54,41))),(50,(64,3"
    "8)))),(((55,(60,44)),((48,(39,62)),(51,(58,35)))),(((42,65),57),((47,(40,67)),(3"
    "6,52)))))),(((((88,(74,92)),((83,(99,76)),((71,94),85))),(((96,73),87),((81,(68,"
    "100)),(78,90)))),((((72,97),84),((91,(70,98)),(82,(93,77)))),((86,(95,75)),(((10"
    "1,79),80),(69,89))))),(((((122,104),((135,112),115)),(126,(107,119))),(((132,108"
    "),120),((125,(131,103)),(116,(129,111))))),((((128,105),117),((109,130),123)),(("
    "(113,133),118),((121,(127,106)),((110,114),(124,(102,134))))))))),((((((159,(142"
    ",162)),((146,167),151)),((((165,140),149),(154,(139,160))),((144,156),((168,136)"
    ",153)))),((((143,163),157),((148,145),(152,(169,138)))),((((147,161),150),(158,("
    "137,164))),((166,141),155)))),((((191,(198,178)),((((202,177),183),(170,186)),(1"
    "89,(181,196)))),((184,(175,195)),(192,(172,200)))),(((187,(199,174)),((190,(194,"
    "171)),(185,(179,201)))),(((197,180),182),((176,193),((203,173),188)))))),(((((23"
    "4,(213,227)),((216,(211,233)),((206,229),220))),(((219,215),((205,237),223)),((2"
    "30,209),224))),(((225,(212,228)),(((236,204),222),(218,210))),(((226,(207,231)),"
    "((235,214),217)),(221,(232,208))))),((((((271,242),251),((262,238),261)),((257,2"
    "47),(253,(268,245)))),(((266,248),254),((241,264),259))),((((267,244),252),((265"
    ",240),256)),((260,(249,269)),((258,(243,263)),(((270,239),255),(250,246)))))))))"
    ",(((((((((294,283),(((305,274),291),((299,276),286))),(292,(278,302))),(((300,27"
    "2),289),(284,(296,280)))),(((293,(277,297)),(((282,298),287),((275,303),288))),("
    "(((304,279),285),(273,295)),(290,(301,281))))),((((((311,330),319),((335,307),32"
    "6)),((315,333),323)),(((325,312),(328,(308,338))),((336,317),320))),(((322,(334,"
    "306)),((318,(337,316)),(329,313))),(((332,310),327),((321,(309,339)),(324,(331,3"
    "14))))))),(((((((364,342),355),(370,(351,360))),(356,(345,369))),(((366,341),362"
    "),((358,347),((349,372),353)))),((((368,350),357),(((373,340),354),(344,361))),("
    "((352,(367,348)),(363,(371,343))),(359,(365,346))))),((((396,(400,385)),((393,37"
    "6),(388,(407,378)))),(((390,(381,399)),(387,(405,375))),(394,(402,383)))),((((38"
    "2,398),389),((395,(384,406)),((386,(379,403)),(392,374)))),(((404,380),397),(391"
    ",(401,377))))))),(((((((411,423),(425,(440,417))),((429,(436,418)),(420,(414,434"
    ")))),((430,(412,438)),(426,(432,409)))),(((422,(408,435)),(427,(437,419))),((428"
    ",(413,439)),(((433,416),431),((424,410),((415,441),421)))))),(((((472,452),461),"
    "(((465,444),468),(454,(470,446)))),(((466,451),459),((443,457),(462,(449,474))))"
    "),((((453,473),463),(((442,469),458),(456,(448,471)))),((((475,445),464),(450,45"
    "5)),((447,467),460))))),((((((480,492),506),((499,(487,508)),(491,478))),((496,("
    "484,501)),((494,(476,504)),((482,503),489)))),(((((483,509),488),((502,477),497)"
    "),((500,486),493)),(((507,485),495),(((479,505),490),(481,498))))),((((((518,543"
    "),523),((511,534),530)),((514,537),528)),(((512,525),((527,521),538)),(532,(517,"
    "541)))),(((531,(539,515)),(((516,522),536),(533,(540,510)))),((((519,542),524),("
    "526,513)),((520,535),529))))))),(((((((((574,548),565),((552,563),(558,(546,573)"
    "))),((561,(551,570)),((557,(576,554)),((569,545),566)))),(((564,(553,572)),(((57"
    "1,549),556),((547,575),560))),(((562,544),((555,559),577)),(567,(568,550))))),(("
    "(((601,(602,586)),((610,579),592)),((597,584),((589,606),599))),((591,(609,582))"
    ",((581,604),594))),((((593,(585,603)),((607,578),600)),((608,588),595)),(((598,5"
    "83),(590,(580,611))),(596,(605,587)))))),(((((634,(639,617)),((625,(645,612)),(6"
    "20,628))),((632,(640,619)),(((636,622),626),((615,642),630)))),((((633,(637,614)"
    "),(627,(643,618))),(631,(641,623))),(((638,616),635),((621,629),((644,613),624))"
    "))),(((((649,660),(669,(678,650))),((655,673),663)),((667,(675,653)),((665,(646,"
    "676)),((657,670),659)))),(((((658,654),(666,(679,647))),(661,(651,677))),(662,(6"
    "72,652))),((664,(671,648)),((656,674),668)))))),((((((701,(711,681)),((690,704),"
    "692)),(((687,696),708),(((685,707),699),((695,(712,688)),(682,702))))),((((700,("
    "705,683)),((689,709),693)),(697,(686,710))),(((680,694),(703,(713,684))),(698,(6"
    "91,706))))),(((((719,735),(730,(747,722))),((732,(716,740)),((724,743),728))),(("
    "(720,738),726),((744,714),736))),(((733,(739,715)),((727,(746,721)),(737,723))),"
    "((((729,718),741),(731,(742,717))),(734,(725,745)))))),((((((779,757),760),((755"
    ",769),(765,(776,748)))),(((759,774),770),((762,(780,750)),(766,(752,772))))),((("
    "((781,758),761),(751,764)),((775,753),768)),((777,(754,771)),(((773,749),767),(7"
    "63,(778,756)))))),((((803,(806,792)),((799,(815,786)),(783,795))),(((789,812),80"
    "5),(((810,784),800),(808,(791,796))))),(((((788,813),797),(798,(809,782))),(802,"
    "(811,790))),(((787,804),(794,(814,785))),(801,(807,793)))))))),(((((((((833,(849"
    ",823)),(830,819)),((844,821),829)),((838,826),841)),(((846,825),836),((842,816),"
    "835))),((((831,822),(834,(848,827))),((817,847),837)),(((820,840),832),(((824,84"
    "3),828),(839,(845,818)))))),(((((867,852),((882,856),865)),(872,(861,874))),(((("
    "879,850),871),((855,863),876)),(869,(858,881)))),(((870,(878,859)),((866,851),(8"
    "64,(854,880)))),((((883,853),868),((857,877),862)),((860,875),873))))),((((((912"
    ",890),897),((909,885),906)),(((910,(893,902)),((917,889),899)),((895,901),(905,("
    "914,887))))),((((908,886),898),(904,(894,913))),(((916,(896,888)),((911,884),903"
    ")),(((915,891),900),(892,907))))),((((933,(942,927)),((918,948),935)),(((939,(94"
    "7,920)),(937,(945,925))),((941,923),(930,(950,929))))),(((((943,928),931),((946,"
    "924),936)),((926,938),(934,(951,921)))),((932,(949,919)),((922,944),940)))))),(("
    "(((((973,(985,954)),(971,958)),(967,(979,960))),(((962,969),982),(((957,977),965"
    "),(975,(952,980))))),((((966,(961,983)),(968,(953,978))),(974,(981,959))),(((964"
    ",963),((984,955),972)),((976,956),970)))),((((1002,(997,1014)),((1000,(1016,987)"
    "),(992,1006))),((1009,(1012,991)),(((1019,994),998),((1005,989),1010)))),((((101"
    "1,995),1004),(((1018,988),1001),(993,1007))),(((1003,990),1017),(((996,1015),999"
    "),(1008,(1013,986))))))),((((((1020,1051),1043),((1044,1025),1038)),(((1033,(102"
    "7,1047)),((1041,1031),((1053,1023),1034))),((1029,1048),1036))),((((1037,(1021,1"
    "049)),((1045,1026),1035)),((1028,1046),1042)),((1040,(1050,1030)),(((1052,1022),"
    "1032),(1039,1024))))),(((((1080,1058),1069),((1071,(1065,1086)),(1077,1054))),(("
    "1083,(1063,1073)),((1066,(1085,1060)),(1075,(1056,1079))))),(((1072,(1064,1081))"
    ",((1068,1061),(1074,(1084,1055)))),((((1057,1082),1070),(1076,1059)),(1078,(1062"
    ",1067)))))))))));"
)

RIGHT_NEWICK = (
    "((((((((782,(272,(816,136))),(578,(408,(1054,34)))),((714,(340,(986,204))),(((10"
    "2,884),476),612))),((((374,(850,68)),646),((442,(952,170)),680)),((544,(306,(238"
    ",1020))),((510,(0,918)),748)))),(((((885,(1,409)),613),(681,(273,(1021,137)))),("
    "(579,((987,103),375)),(783,(477,(239,817))))),(((715,(341,(69,851))),(((953,171)"
    ",443),545)),((((205,1055),511),749),(647,(307,(35,919))))))),(((((580,(478,(920,"
    "138))),(750,((2,1056),376))),((648,(274,(206,818))),(((104,988),444),716))),(((5"
    "46,(410,(36,886))),(((240,954),342),682)),(((308,(172,1022)),614),(784,((852,70)"
    ",512))))),((((751,(411,(241,955))),((343,(819,71)),547)),(((309,(921,173)),717),"
    "(615,(479,(1023,37))))),(((649,((207,989),513)),(683,((853,3),377))),((581,((887"
    ",105),275)),(785,(445,(1057,139)))))))),(((((((684,(276,(38,820))),(650,(446,(20"
    "8,1024)))),((548,(344,(888,174))),(((72,956),480),786))),(((752,(514,(4,990))),("
    "582,(310,(922,140)))),((718,(412,(854,242))),(1058,(378,(106,616)))))),(((((311,"
    "(991,5)),549),(685,((243,515),821))),((787,(413,(923,73))),(((1025,141),379),651"
    "))),(((753,((957,39),447)),((345,(855,175)),583)),((((209,889),277),719),(617,(("
    "107,1059),481)))))),(((((1060,(380,(618,142))),(686,(482,(6,822)))),((788,((958,"
    "210),312)),(584,((74,924),448)))),(((((1026,108),346),550),(720,(516,(244,856)))"
    "),((((992,40),278),754),(((176,890),414),652)))),((((653,((177,891),313)),(687,("
    "(993,41),483))),((585,((1027,245),449)),(755,(347,(75,823))))),(((((1061,7),415)"
    ",619),(789,(279,(925,211)))),((((109,551),381),857),(721,(517,(959,143)))))))),("
    "(((((586,((1062,76),348)),(((858,178),450),790)),((654,(280,(8,892))),(688,((246"
    ",960),484)))),(((756,(518,(212,824))),((314,(110,994)),552)),((722,(382,(42,1028"
    "))),(620,((926,144),416))))),(((((485,(1063,213)),689),(621,(383,(9,859)))),((58"
    "7,(281,(77,995))),(((145,893),417),791))),(((655,(315,(43,825))),((451,(179,961)"
    "),723)),((((927,247),519),757),(553,((1029,111),349)))))),(((((((44,894),452),72"
    "4),(((146,1064),282),554)),(((520,(826,248)),656),(996,(350,(78,792))))),(((588,"
    "(418,(928,180))),(((962,112),384),690)),((((860,214),486),758),(622,(316,(1030,1"
    "0)))))),((((((997,11),283),691),((453,(861,249)),589)),((759,((79,1031),385)),(6"
    "57,((147,895),487)))),((((419,(45,827)),793),((317,(963,215)),555)),(((521,(113,"
    "1065)),623),(725,((181,929),351))))))))),((((((((624,(454,(1032,250))),(((930,46"
    "),386),794)),((828,((80,590),522)),(692,((182,998),284)))),(((((896,12),488),726"
    "),(556,((148,964),352))),((658,(420,(216,862))),((318,(1066,114)),760)))),(((((2"
    "85,(251,931)),591),(795,(523,(965,81)))),((727,(353,(13,829))),(((183,1067),421)"
    ",659))),(((761,((999,217),455)),((387,(115,897)),557)),((((47,863),489),625),((3"
    "19,(1033,149)),693))))),(((((796,((966,218),388)),(660,((932,116),456))),(((320,"
    "(184,864)),558),(728,(490,(1034,14))))),((((422,(48,1068)),592),(((898,252),286)"
    ",762)),(((354,(1000,150)),694),(626,(524,(82,830)))))),((((661,((967,151),525)),"
    "((389,(899,117)),797)),((559,(321,(1035,253))),(695,(423,(49,865))))),(((763,((1"
    "001,185),355)),(((831,15),457),627)),((729,(287,(933,219))),(593,(491,(83,1069))"
    ")))))),(((((((662,((1036,118),356)),(696,((832,152),424))),((560,(492,(220,1002)"
    ")),(((900,16),322),798))),((((390,(1070,254)),730),(((934,84),458),594)),((764,("
    "526,(50,968))),((288,(186,866)),628)))),((((799,((1071,119),391)),((459,(867,255"
    ")),629)),((595,((187,901),289)),(((17,1003),493),731))),((((527,(935,221)),697),"
    "(561,(323,(1037,51)))),((765,((85,833),357)),(663,(425,(153,969))))))),((((((528"
    ",(86,1004)),698),(834,((596,256),290))),((664,(426,(902,188))),(766,(392,(52,103"
    "8))))),(((630,((120,936),460)),(732,(324,(222,1072)))),((562,((868,18),358)),((("
    "154,970),494),800)))),((((597,((971,189),325)),(767,(461,(835,19)))),(((529,(903"
    ",87)),631),(((257,1039),393),733))),(((((1073,223),495),563),(699,((53,869),291)"
    ")),(((359,(155,1005)),665),((427,(937,121)),801)))))),((((((632,((972,88),428)),"
    "(((224,904),326),700)),((598,(360,(870,54))),(802,((1040,190),530)))),(((666,(39"
    "4,(938,122))),(734,(496,(1006,258)))),((768,((1074,156),292)),(564,(462,(20,836)"
    "))))),((((((157,837),429),599),(735,(327,(89,973)))),((667,((55,1041),497)),(((2"
    "25,905),395),803))),(((((871,191),293),769),(633,(463,(1075,123)))),((701,(531,("
    "1007,21))),(565,((259,939),361)))))),(((((736,(362,(940,22))),(634,((226,1042),4"
    "98))),(((430,(1008,158)),566),(770,((90,872),328)))),(((600,((260,1076),294)),(("
    "532,(124,838)),702)),((((192,906),396),804),(668,(464,(974,56)))))),((((805,(465"
    ",(23,839))),(635,((227,1009),329))),((703,(533,(1043,193))),(601,(363,(907,125))"
    "))),(((737,((1077,261),397)),(((431,57),941),567)),((((975,159),499),669),(771,("
    "295,(873,91)))))))))),(((((((806,(296,(228,942))),(((976,92),466),670)),((704,(3"
    "98,(160,874))),(568,(500,(58,1078))))),(((602,(364,(840,262))),(738,((1044,24),4"
    "32))),((636,((1010,194),534)),(772,((908,126),330))))),(((((365,(875,263)),807),"
    "(((25,1011),467),569)),(((331,(1045,93)),705),(((161,943),501),671))),(((637,((5"
    "9,297),977)),(773,(535,(841,229)))),((((195,1079),433),739),(((909,127),399),603"
    "))))),(((((((910,60),434),570),(808,(400,(978,230)))),(((536,(196,1080)),672),(7"
    "40,((842,94),298)))),(((706,(332,(162,1046))),(((128,944),468),638)),((774,((26,"
    "1012),502)),(604,(366,(264,876)))))),((((809,((129,945),299)),(605,((1047,163),4"
    "69))),((707,(537,(877,61))),((367,(231,979)),673))),(((((1013,95),503),775),(571"
    ",(333,(911,197)))),((639,(435,(27,1081))),(741,((265,843),401))))))),((((((((402"
    ",(1014,198)),674),(708,(504,(844,96)))),((((232,1082),334),606),(776,((946,62),4"
    "36)))),(((810,(538,(1048,130))),(640,(300,(164,878)))),((((980,28),368),572),(74"
    "2,((912,266),470))))),((((811,(403,(267,1083))),((471,(131,913)),675)),((607,(33"
    "5,(165,879))),(743,((1015,63),539)))),((((505,(1049,233)),777),(573,((97,845),36"
    "9))),((641,((29,981),301)),(709,(437,(947,199))))))),(((((710,(472,(914,166))),("
    "574,(336,(1084,98)))),((642,((1016,64),370)),(778,((268,880),506)))),(((((948,13"
    "2),438),744),(676,(302,(234,982)))),((846,((608,200),404)),(812,(540,(1050,30)))"
    "))),((((677,(439,(881,269))),(779,(371,(31,1085)))),((711,(303,(983,99))),(575,("
    "(167,949),541)))),(((((235,1051),507),643),(((133,847),337),813)),((((1017,65),4"
    "05),745),(609,(473,(915,201)))))))),(((((644,(440,(100,984))),((304,(882,236)),7"
    "12)),((576,(542,(916,202))),((406,(1086,32)),814))),(((610,(508,(950,270))),((33"
    "8,(1052,134)),780)),((746,(474,(1018,168))),(678,((848,66),372))))),((((679,(543"
    ",(1019,33))),(781,(373,(271,917)))),((747,((169,1053),441)),((339,(883,101)),577"
    "))),((((509,(951,203)),815),(645,((67,849),407))),(((135,713),475),(611,(305,(23"
    "7,985)))))))))));"
)

EXPECTED_N = 1087
EXPECTED_R = 32
EXPECTED_C = 34
EXPECTED_CRT = 293383
EXPECTED_MAX_G = 3475
EXPECTED_TOP_TIES = 3427200
EXPECTED_TOTAL_MIN_LAYOUT_PAIRS = 32866446621140962175224660218560678896433941437281015419271575514915958955809446159363103983950415026467386233741693933136775798923721866866906568418163400547355449811274957033483192635474928367808861219848192


def parse_newick(text: str):
    """Parse a strictly binary rooted tree Newick string with integer leaf labels."""
    s = text.strip()
    assert s.endswith(";"), "Newick string must end with ';'"
    s = s[:-1]
    pos = [0]
    n_chars = len(s)

    def parse_node():
        assert pos[0] < n_chars, "Unexpected end of Newick string"
        if s[pos[0]] == "(":
            pos[0] += 1
            left = parse_node()
            assert pos[0] < n_chars and s[pos[0]] == ",", "Expected ',' in binary node"
            pos[0] += 1
            right = parse_node()
            assert pos[0] < n_chars and s[pos[0]] == ")", "Expected ')' in binary node"
            pos[0] += 1
            return (left, right)
        start = pos[0]
        while pos[0] < n_chars and s[pos[0]].isdigit():
            pos[0] += 1
        assert pos[0] > start, "Expected non-negative integer leaf label"
        return int(s[start:pos[0]])

    tree = parse_node()
    assert pos[0] == n_chars, "Trailing characters in Newick string"
    return tree


def verify_tree_and_collect_splits(tree, expected_n: int):
    """Verify full rooted binary tree axioms on leaves 0..expected_n-1 and collect splits."""
    splits = []
    clades = []
    seen_leaves = []

    def dfs(node):
        if isinstance(node, int):
            assert 0 <= node < expected_n, "Leaf label out of range"
            seen_leaves.append(node)
            mask = 1 << node
            clades.append(mask)
            return mask
        assert isinstance(node, tuple) and len(node) == 2, "Non-binary internal node"
        ml = dfs(node[0])
        mr = dfs(node[1])
        assert ml > 0 and mr > 0 and (ml & mr) == 0, "Overlapping or empty child clades"
        splits.append((ml, mr))
        union = ml | mr
        clades.append(union)
        return union

    root_mask = dfs(tree)
    assert len(seen_leaves) == expected_n, "Incorrect leaf count"
    assert len(set(seen_leaves)) == expected_n, "Duplicate leaf labels"
    assert root_mask == (1 << expected_n) - 1, "Leaf set is not {0..n-1}"
    assert len(splits) == expected_n - 1, "Binary tree must have n-1 internal nodes"
    return splits, clades


def build_and_verify_H(splits_L, splits_R, n: int):
    """Build the (n-1) x (n-1) signed-agreement matrix H via two independent methods.

    Method 1: Enumerate all C(n, 2) unordered leaf pairs {a, b}, find their unique LCAs
    in L and R (explicitly asserting every unordered pair appears exactly once in L and
    exactly once in R), and accumulate +1 for reference agreement and -1 for disagreement.
    Method 2: H[i][j] = |A_i & C_j|*|B_i & D_j| - |A_i & D_j|*|B_i & C_j|.
    Asserts both methods agree on every single entry.
    """
    m = n - 1
    assert len(splits_L) == m and len(splits_R) == m

    lca_L = [[0] * n for _ in range(n)]
    pairs_L = 0
    for idx, (a_mask, b_mask) in enumerate(splits_L):
        la = [x for x in range(n) if (a_mask >> x) & 1]
        lb = [x for x in range(n) if (b_mask >> x) & 1]
        code = idx + 1
        for a in la:
            row_a = lca_L[a]
            for b in lb:
                if a < b:
                    assert row_a[b] == 0, "Pair separated by multiple splits in L"
                    row_a[b] = code
                else:
                    assert lca_L[b][a] == 0, "Pair separated by multiple splits in L"
                    lca_L[b][a] = -code
                pairs_L += 1

    expected_pairs = n * (n - 1) // 2
    assert pairs_L == expected_pairs

    H_pair = [[0] * m for _ in range(m)]
    pairs_R = 0
    for idx, (c_mask, d_mask) in enumerate(splits_R):
        lc = [x for x in range(n) if (c_mask >> x) & 1]
        ld = [x for x in range(n) if (d_mask >> x) & 1]
        for c in lc:
            row_c = lca_L[c]
            for d in ld:
                if c < d:
                    v = row_c[d]
                    assert v != 0, "Pair missing or duplicated in R"
                    row_c[d] = 0
                    if v > 0:
                        H_pair[v - 1][idx] += 1
                    else:
                        H_pair[-v - 1][idx] -= 1
                else:
                    v = lca_L[d][c]
                    assert v != 0, "Pair missing or duplicated in R"
                    lca_L[d][c] = 0
                    if v > 0:
                        H_pair[v - 1][idx] -= 1
                    else:
                        H_pair[-v - 1][idx] += 1
                pairs_R += 1

    assert pairs_R == expected_pairs
    del lca_L

    H_det = [[0] * m for _ in range(m)]
    for i, (a_mask, b_mask) in enumerate(splits_L):
        row_p = H_pair[i]
        row_d = H_det[i]
        for j, (c_mask, d_mask) in enumerate(splits_R):
            val = (
                (a_mask & c_mask).bit_count() * (b_mask & d_mask).bit_count()
                - (a_mask & d_mask).bit_count() * (b_mask & c_mask).bit_count()
            )
            assert val == row_p[j], "H-matrix cross-check mismatch"
            row_d[j] = val

    return H_det


def layout_from_signs(tree, split_signs):
    """Materialize the leaf ordering induced by post-order internal flip signs (+1/-1)."""
    idx = [0]

    def dfs(node):
        if isinstance(node, int):
            return [node]
        left_ord = dfs(node[0])
        right_ord = dfs(node[1])
        s = split_signs[idx[0]]
        idx[0] += 1
        assert s in (1, -1)
        if s == 1:
            return left_ord + right_ord
        return right_ord + left_ord

    order = dfs(tree)
    assert idx[0] == len(split_signs)
    return order


def verify_valid_layout(order, clade_masks, n: int):
    """Verify `order` is a permutation of 0..n-1 in which every tree clade is contiguous."""
    assert len(order) == n and len(set(order)) == n
    pos = [0] * n
    for p, leaf in enumerate(order):
        assert 0 <= leaf < n
        pos[leaf] = p
    for mask in clade_masks:
        size = mask.bit_count()
        lo = n
        hi = -1
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            leaf = lsb.bit_length() - 1
            p = pos[leaf]
            if p < lo:
                lo = p
            if p > hi:
                hi = p
            tmp ^= lsb
        assert hi - lo + 1 == size, "Clade is not contiguous in materialized layout"


def count_inversions_direct(pi_L, pi_R):
    """Count crossing pairs directly from two linear leaf orders on 0..n-1."""
    n = len(pi_L)
    assert len(pi_R) == n
    pos_R = [0] * n
    for idx, leaf in enumerate(pi_R):
        pos_R[leaf] = idx
    inv = 0
    for i in range(n):
        pr_i = pos_R[pi_L[i]]
        for j in range(i + 1, n):
            if pr_i > pos_R[pi_L[j]]:
                inv += 1
    return inv


def enumerate_all_layouts_bruteforce(tree):
    """Enumerate all 2^(n-1) leaf orderings of a small rooted binary tree directly."""
    if isinstance(tree, int):
        return [[tree]]
    left_orders = enumerate_all_layouts_bruteforce(tree[0])
    right_orders = enumerate_all_layouts_bruteforce(tree[1])
    out = []
    for a in left_orders:
        for b in right_orders:
            out.append(a + b)
            out.append(b + a)
    return out


def exact_crt_full_sign_enum(H, n: int):
    """Exact crt(T) for small n by enumerating ALL 2^(n-1) left sign vectors."""
    m = n - 1
    max_g = -1
    for mask in range(1 << m):
        x = [1 if ((mask >> b) & 1) == 0 else -1 for b in range(m)]
        val = 0
        for j in range(m):
            col_dot = 0
            for i in range(m):
                col_dot += x[i] * H[i][j]
            val += col_dot if col_dot >= 0 else -col_dot
        if val > max_g:
            max_g = val
    pairs = n * (n - 1) // 2
    assert (pairs - max_g) % 2 == 0
    return (pairs - max_g) // 2, max_g


def find_grid_frontiers(tree_L, tree_R, target_R: int, target_C: int):
    """Contract tree_L into target_R row clades and tree_R into target_C column clades
    by top-down largest-clade splitting, then verify every row/column pair shares at most
    one leaf (validity is independently re-verified by the block-zero assertion on H)."""
    def clade_mask(node):
        if isinstance(node, int):
            return 1 << node
        return clade_mask(node[0]) | clade_mask(node[1])

    def split_top_k(root, k: int):
        front = [(root, clade_mask(root))]
        while len(front) < k:
            best_idx = 0
            best_sz = -1
            for idx, (node, mask) in enumerate(front):
                if isinstance(node, tuple):
                    sz = mask.bit_count()
                    if sz > best_sz:
                        best_sz = sz
                        best_idx = idx
            assert best_sz >= 2, "Cannot split tree into requested frontier size"
            node, _ = front[best_idx]
            front[best_idx : best_idx + 1] = [
                (node[0], clade_mask(node[0])),
                (node[1], clade_mask(node[1])),
            ]
        return [m for _, m in front]

    row_masks = split_top_k(tree_L, target_R)
    col_masks = split_top_k(tree_R, target_C)
    for rm in row_masks:
        for cm in col_masks:
            assert (rm & cm).bit_count() <= 1, "Row/column frontier pair shares >1 leaf"
    return row_masks, col_masks


def _direct_bucket_l1(mat_full, k: int, n_out: int, active_indices):
    """Direct exhaustive enumeration over ALL 2^k sign vectors (used for small self-tests)."""
    n_act = 1 << len(active_indices)
    max_v = [-1] * n_act
    cnt_v = [0] * n_act
    mult_v = [0] * n_act
    rep_m = [0] * n_act
    for m in range(1 << k):
        sgn = [-1 if ((m >> u) & 1) else 1 for u in range(k)]
        l1 = 0
        zc = 0
        for q in range(n_out):
            s = 0
            for u in range(k):
                s += sgn[u] * mat_full[u][q]
            if s == 0:
                zc += 1
            elif s > 0:
                l1 += s
            else:
                l1 -= s
        p = 0
        for bi, u in enumerate(active_indices):
            if (m >> u) & 1:
                p |= 1 << bi
        if l1 > max_v[p]:
            max_v[p] = l1
            cnt_v[p] = 1
            mult_v[p] = 1 << zc
            rep_m[p] = m
        elif l1 == max_v[p]:
            cnt_v[p] += 1
            mult_v[p] += 1 << zc
    return max_v, cnt_v, mult_v, rep_m


def _bridge_bucket_l1(mat_full, k: int, n_out: int, active_indices, K1, K2):
    """Exact Cherry-Bridge factorization over ALL 2^k sign vectors v in {+1, -1}^k.

    Partitions coordinate indices 0..k-1 into disjoint subsets (K1, K2) and partitions
    output rows 0..n_out-1 into (Q1, Q2, Q_br, Q_empty), explicitly asserting that EVERY
    cross-block entry mat_full[u][q] equals 0 for all (u in K2, q in Q1) and all
    (u in K1, q in Q2). Then for every v = (v1, v2):

        ||M^T v||_1 = ||M_{Q1,K1}^T v1||_1 + ||M_{Q2,K2}^T v2||_1
                      + sum_{q in Q_br} |b1(v1)_q + b2(v2)_q|.

    Exhaustively enumerates ALL 2^|K1| vectors v1 and ALL 2^|K2| vectors v2 via exact
    reflected Gray code (with end-state bijection and from-scratch recomputation checks),
    buckets by (active_proj, bridge_vector), and combines all bucket pairs with zero
    approximation and zero symmetry shortcuts.
    """
    assert sorted(K1 + K2) == list(range(k)) and len(set(K1) & set(K2)) == 0
    if not K1 or not K2:
        max_v, cnt_v, mult_v, rep_m = _direct_bucket_l1(mat_full, k, n_out, active_indices)
        return max_v, cnt_v, mult_v, rep_m, {
            "k1": len(K1), "k2": len(K2), "q1": n_out, "q2": 0, "q_br": 0,
            "cross_zeros_verified": 0, "keys_1": 0, "keys_2": 0,
        }

    act_pos = {u: idx for idx, u in enumerate(active_indices)}
    n_act = 1 << len(active_indices)

    Q1, Q2, Qbr = [], [], []
    z_empty = 0
    for q in range(n_out):
        has1 = any(mat_full[u][q] != 0 for u in K1)
        has2 = any(mat_full[u][q] != 0 for u in K2)
        if has1 and not has2:
            Q1.append(q)
        elif has2 and not has1:
            Q2.append(q)
        elif has1 and has2:
            Qbr.append(q)
        else:
            z_empty += 1

    # Explicitly assert EVERY cross-block zero entry on (K2 x Q1) and (K1 x Q2).
    cross_zeros = 0
    for u in K2:
        row_u = mat_full[u]
        for q in Q1:
            assert row_u[q] == 0, "Non-zero entry violates Cherry-Bridge decomposition (K2 x Q1)"
            cross_zeros += 1
    for u in K1:
        row_u = mat_full[u]
        for q in Q2:
            assert row_u[q] == 0, "Non-zero entry violates Cherry-Bridge decomposition (K1 x Q2)"
            cross_zeros += 1
    assert cross_zeros == len(K2) * len(Q1) + len(K1) * len(Q2)

    n_br = len(Qbr)

    def _enum_half(Ks, Q_only):
        m = len(Ks)
        n_states = 1 << m
        cols_only = [[(i, mat_full[u][q]) for i, q in enumerate(Q_only) if mat_full[u][q] != 0] for u in Ks]
        cols_br = [[(i, mat_full[u][q]) for i, q in enumerate(Qbr) if mat_full[u][q] != 0] for u in Ks]
        # Order local Gray bits by ascending nonzero count on Q_only.
        order = sorted(range(m), key=lambda bi: (len(cols_only[bi]), bi))
        co = [cols_only[bi] for bi in order]
        cb = [cols_br[bi] for bi in order]
        orig_bit = [1 << Ks[bi] for bi in order]
        act_bit = [(1 << act_pos[Ks[bi]]) if Ks[bi] in act_pos else 0 for bi in order]

        d_neg = [[(i, -2 * v) for i, v in c] for c in co]
        d_pos = [[(i, 2 * v) for i, v in c] for c in co]
        b_neg = [[(i, -2 * v) for i, v in c] for c in cb]
        b_pos = [[(i, 2 * v) for i, v in c] for c in cb]

        s = [0] * len(Q_only)
        sb = [0] * n_br
        for bi in range(m):
            for i, v in co[bi]:
                s[i] += v
            for i, v in cb[bi]:
                sb[i] += v
        l1 = 0
        zc = 0
        for v in s:
            if v == 0:
                zc += 1
            elif v > 0:
                l1 += v
            else:
                l1 -= v

        buckets = {(0, tuple(sb)): [l1, 1, 1 << zc, 0]}
        gm = 0
        om = 0
        proj = 0
        seen = 1
        for t in range(1, n_states):
            lsb = t & -t
            b = lsb.bit_length() - 1
            gm ^= lsb
            om ^= orig_bit[b]
            proj ^= act_bit[b]
            neg = bool(gm & lsb)
            for i, d in (d_neg[b] if neg else d_pos[b]):
                old = s[i]
                new = old + d
                s[i] = new
                if old == 0:
                    zc -= 1
                    l1 += new if new > 0 else -new
                elif new == 0:
                    zc += 1
                    l1 -= old if old > 0 else -old
                else:
                    l1 += (new if new > 0 else -new) - (old if old > 0 else -old)
            for i, d in (b_neg[b] if neg else b_pos[b]):
                sb[i] += d
            seen += 1
            key = (proj, tuple(sb))
            ent = buckets.get(key)
            if ent is None:
                buckets[key] = [l1, 1, 1 << zc, om]
            elif l1 > ent[0]:
                ent[0] = l1
                ent[1] = 1
                ent[2] = 1 << zc
                ent[3] = om
            elif l1 == ent[0]:
                ent[1] += 1
                ent[2] += 1 << zc

        # Exact bijection & from-scratch end-state verification.
        assert seen == n_states
        assert gm == ((n_states - 1) ^ ((n_states - 1) >> 1))
        s_chk = [0] * len(Q_only)
        sb_chk = [0] * n_br
        for u in Ks:
            sgn = -1 if ((om >> u) & 1) else 1
            row_u = mat_full[u]
            for i, q in enumerate(Q_only):
                s_chk[i] += sgn * row_u[q]
            for i, q in enumerate(Qbr):
                sb_chk[i] += sgn * row_u[q]
        assert s == s_chk and sb == sb_chk, "Cherry-Bridge Gray-code end-state mismatch"
        assert l1 == sum(v if v >= 0 else -v for v in s_chk)
        assert zc == sum(1 for v in s_chk if v == 0)
        p_chk = 0
        for u in Ks:
            if u in act_pos and ((om >> u) & 1):
                p_chk |= 1 << act_pos[u]
        assert proj == p_chk
        return buckets

    b1 = _enum_half(K1, Q1)
    b2 = _enum_half(K2, Q2)

    max_v = [-1] * n_act
    cnt_v = [0] * n_act
    mult_v = [0] * n_act
    rep_m = [0] * n_act
    z_shift = 1 << z_empty
    b2_items = list(b2.items())

    for (p1, br1), (m1, c1, mu1, rm1) in b1.items():
        for (p2, br2), (m2, c2, mu2, rm2) in b2_items:
            p = p1 | p2
            br_l1 = 0
            br_z = 0
            for i in range(n_br):
                sv = br1[i] + br2[i]
                if sv == 0:
                    br_z += 1
                elif sv > 0:
                    br_l1 += sv
                else:
                    br_l1 -= sv
            tot = m1 + m2 + br_l1
            mv = max_v[p]
            if tot >= mv:
                cmult = mu1 * mu2 * (z_shift << br_z)
                if tot > mv:
                    max_v[p] = tot
                    cnt_v[p] = c1 * c2
                    mult_v[p] = cmult
                    rep_m[p] = rm1 | rm2
                else:
                    cnt_v[p] += c1 * c2
                    mult_v[p] += cmult

    assert all(v >= 0 for v in max_v)
    info = {
        "k1": len(K1), "k2": len(K2), "q1": len(Q1), "q2": len(Q2), "q_br": n_br,
        "cross_zeros_verified": cross_zeros, "keys_1": len(b1), "keys_2": len(b2),
    }
    return max_v, cnt_v, mult_v, rep_m, info


def exact_crt_block_zero(splits_L, splits_R, H, row_masks, col_masks, n: int):
    """Exact crossing number over ALL 2^(2n-2) layout pairs via verified block-zero,
    exact active-projection, and exact Cherry-Bridge decomposition.

    1. Partitions splits into (topL, graftL) and (topR, graftR) and explicitly asserts
       H[i][j] == 0 for ALL (i, j) in graftL x graftR.
    2. Explicitly identifies active rows/columns of top-top block A = H[topL, topR] and
       asserts every entry outside activeL x activeR equals 0.
    3. Identifies cherry vs non-cherry splits of topL (on B) and topR (on C) purely from
       their grid clade sizes (cherry = union of exactly 2 row/col clades), explicitly
       asserts all cross-block zeros (K2 x Q1 and K1 x Q2), and runs exact Cherry-Bridge
       factorization over ALL 2^|topL| x 2^|topR| top-sign pairs with zero approximation
       and zero symmetry shortcuts.
    """
    m = n - 1
    topL, graftL = [], []
    for i, (a_m, b_m) in enumerate(splits_L):
        u = a_m | b_m
        if any((u & rm) == u for rm in row_masks):
            graftL.append(i)
        else:
            topL.append(i)

    topR, graftR = [], []
    for j, (c_m, d_m) in enumerate(splits_R):
        v = c_m | d_m
        if any((v & cm) == v for cm in col_masks):
            graftR.append(j)
        else:
            topR.append(j)

    kL = len(topL)
    kR = len(topR)
    assert kL == len(row_masks) - 1 and kR == len(col_masks) - 1
    assert kL + len(graftL) == m and kR + len(graftR) == m

    for i in graftL:
        row_i = H[i]
        for j in graftR:
            assert row_i[j] == 0, "Non-zero graft-graft entry violates block-zero theorem"

    A = [[H[i][j] for j in topR] for i in topL]
    B = [[H[i][j] for j in graftR] for i in topL]
    C = [[H[i][j] for j in topR] for i in graftL]
    C_T = [[C[p][v] for p in range(len(graftL))] for v in range(kR)]

    # Identify exact support of A and assert all entries outside activeL x activeR are 0.
    activeL = [u for u in range(kL) if any(A[u][v] != 0 for v in range(kR))]
    activeR = [v for v in range(kR) if any(A[u][v] != 0 for u in range(kL))]
    actL_set = set(activeL)
    actR_set = set(activeR)
    a_zeros = 0
    for u in range(kL):
        for v in range(kR):
            if u not in actL_set or v not in actR_set:
                assert A[u][v] == 0, "Unexpected non-zero entry outside active support of A"
                a_zeros += 1

    # Identify top-tree cherries structurally: splits whose clade equals the union of 2 frontier clades.
    row_set = set(row_masks)
    col_set = set(col_masks)
    K1_L = [u for u, i in enumerate(topL) if splits_L[i][0] in row_set and splits_L[i][1] in row_set]
    K2_L = [u for u in range(kL) if u not in set(K1_L)]
    K1_R = [v for v, j in enumerate(topR) if splits_R[j][0] in col_set and splits_R[j][1] in col_set]
    K2_R = [v for v in range(kR) if v not in set(K1_R)]

    maxB, cntB, multB, repX, infoB = _bridge_bucket_l1(B, kL, len(graftR), activeL, K1_L, K2_L)
    maxC, cntC, multC, repY, infoC = _bridge_bucket_l1(C_T, kR, len(graftL), activeR, K1_R, K2_R)

    A_act = [[A[u][v] for v in activeR] for u in activeL]
    kAL = len(activeL)
    kAR = len(activeR)
    nAL = 1 << kAL
    nAR = 1 << kAR
    y_act_vecs = [
        [1 if ((pR >> b) & 1) == 0 else -1 for b in range(kAR)]
        for pR in range(nAR)
    ]

    max_g = -1
    top_ties = 0
    total_mult = 0
    best_pL = 0
    best_pR = 0

    for pL in range(nAL):
        x_act = [1 if ((pL >> b) & 1) == 0 else -1 for b in range(kAL)]
        xA = [0] * kAR
        for u in range(kAL):
            xu = x_act[u]
            au = A_act[u]
            for v in range(kAR):
                xA[v] += xu * au[v]
        mb = maxB[pL]
        cb = cntB[pL]
        mub = multB[pL]
        for pR in range(nAR):
            ya = y_act_vecs[pR]
            dot_a = 0
            for v in range(kAR):
                dot_a += xA[v] * ya[v]
            g_val = dot_a + mb + maxC[pR]
            if g_val > max_g:
                max_g = g_val
                top_ties = cb * cntC[pR]
                total_mult = mub * multC[pR]
                best_pL = pL
                best_pR = pR
            elif g_val == max_g:
                top_ties += cb * cntC[pR]
                total_mult += mub * multC[pR]

    pairs = n * (n - 1) // 2
    assert (pairs - max_g) % 2 == 0
    crt = (pairs - max_g) // 2

    best_mx = repX[best_pL]
    best_my = repY[best_pR]
    x_best = [1 if ((best_mx >> b) & 1) == 0 else -1 for b in range(kL)]
    y_best = [1 if ((best_my >> b) & 1) == 0 else -1 for b in range(kR)]
    sL = [0] * m
    sR = [0] * m
    for u, i in enumerate(topL):
        sL[i] = x_best[u]
    for v, j in enumerate(topR):
        sR[j] = y_best[v]
    for p, i in enumerate(graftL):
        cp = C[p]
        val = 0
        for v in range(kR):
            val += cp[v] * y_best[v]
        sL[i] = 1 if val >= 0 else -1
    for q, j in enumerate(graftR):
        val = 0
        for u in range(kL):
            val += x_best[u] * B[u][q]
        sR[j] = 1 if val >= 0 else -1

    quad = 0
    for i in range(m):
        si = sL[i]
        hi = H[i]
        for j in range(m):
            quad += si * hi[j] * sR[j]
    assert quad == max_g, "Reconstructed sign vector does not attain max_g"

    return {
        "crt": crt,
        "max_g": max_g,
        "top_pairs_checked": (1 << kL) * (1 << kR),
        "active_topL": kAL,
        "active_topR": kAR,
        "a_zeros_verified": a_zeros,
        "top_ties": top_ties,
        "total_min_layout_pairs": total_mult,
        "sL": sL,
        "sR": sR,
        "topL_size": kL,
        "topR_size": kR,
        "graft_zero_entries": len(graftL) * len(graftR),
        "bridge_B": infoB,
        "bridge_C": infoC,
    }


def run_self_tests():
    """Verify exactness on three independent small controls before running the n=1087 proof."""
    # Self-test 1: 6-leaf 2x3 grid tanglegram (gamma(6) = 3).
    t6L = parse_newick("(((0,1),2),((3,4),5));")
    t6R = parse_newick("((0,3),((1,4),(2,5)));")
    sp6L, cl6L = verify_tree_and_collect_splits(t6L, 6)
    sp6R, cl6R = verify_tree_and_collect_splits(t6R, 6)
    H6 = build_and_verify_H(sp6L, sp6R, 6)

    bf_min = 1000
    orders_6L = enumerate_all_layouts_bruteforce(t6L)
    orders_6R = enumerate_all_layouts_bruteforce(t6R)
    assert len(orders_6L) == 32 and len(orders_6R) == 32
    for oL in orders_6L:
        for oR in orders_6R:
            c = count_inversions_direct(oL, oR)
            if c < bf_min:
                bf_min = c
    assert bf_min == 3

    crt6_full, g6_full = exact_crt_full_sign_enum(H6, 6)
    assert crt6_full == bf_min == 3

    rm6, cm6 = find_grid_frontiers(t6L, t6R, 2, 3)
    res6_bz = exact_crt_block_zero(sp6L, sp6R, H6, rm6, cm6, 6)
    assert res6_bz["crt"] == bf_min == 3 and res6_bz["max_g"] == g6_full
    pi6L = layout_from_signs(t6L, res6_bz["sL"])
    pi6R = layout_from_signs(t6R, res6_bz["sR"])
    verify_valid_layout(pi6L, cl6L, 6)
    verify_valid_layout(pi6R, cl6R, 6)
    assert count_inversions_direct(pi6L, pi6R) == 3

    # Self-test 2: 8-leaf published optimum (gamma(8) = 9, Billey-Konvalinka-Matsen 2017).
    t8L = parse_newick("(((0,1),(2,3)),((4,5),(6,7)));")
    t8R = parse_newick("(((3,7),(4,1)),((2,5),(0,6)));")
    sp8L, _ = verify_tree_and_collect_splits(t8L, 8)
    sp8R, _ = verify_tree_and_collect_splits(t8R, 8)
    H8 = build_and_verify_H(sp8L, sp8R, 8)
    crt8, g8 = exact_crt_full_sign_enum(H8, 8)
    assert crt8 == 9 and g8 == 10

    orders_8L = enumerate_all_layouts_bruteforce(t8L)
    assert len(orders_8L) == 128
    min_direct_8 = 1000
    for oL in orders_8L:
        posL = [0] * 8
        for p, leaf in enumerate(oL):
            posL[leaf] = p
        cost = 0
        for c_m, d_m in sp8R:
            lc = [x for x in range(8) if (c_m >> x) & 1]
            ld = [x for x in range(8) if (d_m >> x) & 1]
            ab = len(lc) * len(ld)
            xv = 0
            for a in lc:
                pa = posL[a]
                for b in ld:
                    if pa > posL[b]:
                        xv += 1
            cost += xv if xv <= ab - xv else ab - xv
        if cost < min_direct_8:
            min_direct_8 = cost
    assert min_direct_8 == 9

    # Self-test 3: 15-leaf 4x4 single-hole Cherry-Bridge control (|Q_br| == 1 on BOTH B and C),
    # cross-checking _bridge_bucket_l1 bit-for-bit against direct non-bridge 2^k enumeration!
    t15L = parse_newick("((((0,2),(1,3)),((4,7),(5,6))),(((8,10),(9,11)),((12,14),13)));")
    t15R = parse_newick("((((0,8),(4,12)),((1,13),(5,9))),(((2,10),(6,14)),((3,11),7)));")
    sp15L, cl15L = verify_tree_and_collect_splits(t15L, 15)
    sp15R, cl15R = verify_tree_and_collect_splits(t15R, 15)
    H15 = build_and_verify_H(sp15L, sp15R, 15)
    rm15, cm15 = find_grid_frontiers(t15L, t15R, 4, 4)
    res15 = exact_crt_block_zero(sp15L, sp15R, H15, rm15, cm15, 15)
    assert res15["bridge_B"]["q_br"] == 1 and res15["bridge_C"]["q_br"] == 1
    # Direct non-bridge enumeration over all 2^3 x 2^3 = 64 top-sign pairs on B and C:
    top15L = [i for i, (a, b) in enumerate(sp15L) if not any(((a | b) & r) == (a | b) for r in rm15)]
    gr15L = [i for i, (a, b) in enumerate(sp15L) if any(((a | b) & r) == (a | b) for r in rm15)]
    top15R = [j for j, (c, d) in enumerate(sp15R) if not any(((c | d) & col) == (c | d) for col in cm15)]
    gr15R = [j for j, (c, d) in enumerate(sp15R) if any(((c | d) & col) == (c | d) for col in cm15)]
    A15 = [[H15[i][j] for j in top15R] for i in top15L]
    B15 = [[H15[i][j] for j in gr15R] for i in top15L]
    C15T = [[H15[i][j] for i in gr15L] for j in top15R]
    act15L = [u for u in range(3) if any(A15[u][v] != 0 for v in range(3))]
    act15R = [v for v in range(3) if any(A15[u][v] != 0 for u in range(3))]
    dB = _direct_bucket_l1(B15, 3, len(gr15R), act15L)
    dC = _direct_bucket_l1(C15T, 3, len(gr15L), act15R)
    bB = _bridge_bucket_l1(B15, 3, len(gr15R), act15L, [0, 1], [2])
    bC = _bridge_bucket_l1(C15T, 3, len(gr15L), act15R, [0, 1], [2])
    assert bB[:3] == dB[:3] and bC[:3] == dC[:3], "Cherry-Bridge vs direct mismatch on n=15 control"
    pi15L = layout_from_signs(t15L, res15["sL"])
    pi15R = layout_from_signs(t15R, res15["sR"])
    verify_valid_layout(pi15L, cl15L, 15)
    verify_valid_layout(pi15R, cl15R, 15)
    assert count_inversions_direct(pi15L, pi15R) == res15["crt"]


def main():
    run_self_tests()

    tree_L = parse_newick(LEFT_NEWICK)
    tree_R = parse_newick(RIGHT_NEWICK)
    splits_L, clades_L = verify_tree_and_collect_splits(tree_L, EXPECTED_N)
    splits_R, clades_R = verify_tree_and_collect_splits(tree_R, EXPECTED_N)

    H = build_and_verify_H(splits_L, splits_R, EXPECTED_N)
    row_masks, col_masks = find_grid_frontiers(tree_L, tree_R, EXPECTED_R, EXPECTED_C)

    grid_rows = []
    occ_total = 0
    for rm in row_masks:
        bits = []
        for cm in col_masks:
            cnt = (rm & cm).bit_count()
            assert cnt in (0, 1)
            occ_total += cnt
            bits.append("1" if cnt == 1 else "0")
        grid_rows.append("".join(bits))
    assert occ_total == EXPECTED_N

    res = exact_crt_block_zero(splits_L, splits_R, H, row_masks, col_masks, EXPECTED_N)
    assert res["crt"] == EXPECTED_CRT
    assert res["max_g"] == EXPECTED_MAX_G
    assert res["top_ties"] == EXPECTED_TOP_TIES
    assert res["total_min_layout_pairs"] == EXPECTED_TOTAL_MIN_LAYOUT_PAIRS

    pi_L = layout_from_signs(tree_L, res["sL"])
    pi_R = layout_from_signs(tree_R, res["sR"])
    verify_valid_layout(pi_L, clades_L, EXPECTED_N)
    verify_valid_layout(pi_R, clades_R, EXPECTED_N)
    direct_crossings = count_inversions_direct(pi_L, pi_R)
    assert direct_crossings == EXPECTED_CRT

    summary = {
        "n": EXPECTED_N,
        "grid": f"{EXPECTED_R}x{EXPECTED_C}",
        "vacant_cells": EXPECTED_R * EXPECTED_C - EXPECTED_N,
        "occupancy": grid_rows,
        "left_newick": LEFT_NEWICK,
        "right_newick": RIGHT_NEWICK,
        "matching": "identity (0..1086)",
        "pairs": EXPECTED_N * (EXPECTED_N - 1) // 2,
        "max_signed_agreement": res["max_g"],
        "exact_crt": res["crt"],
        "graft_zero_entries_verified": res["graft_zero_entries"],
        "active_top_block_dims": [res["active_topL"], res["active_topR"]],
        "a_outside_zeros_verified": res["a_zeros_verified"],
        "bridge_B": res["bridge_B"],
        "bridge_C": res["bridge_C"],
        "top_sign_pairs_certified": res["top_pairs_checked"],
        "minimizing_top_sign_pairs": res["top_ties"],
        "minimizing_complete_layout_pairs": res["total_min_layout_pairs"],
        "attaining_pi_L": pi_L,
        "attaining_pi_R": pi_R,
        "direct_recount_crossings": direct_crossings,
        "self_tests": {
            "n6_grid_bruteforce_crt": 3,
            "n8_published_control_crt": 9,
            "n15_cherry_bridge_vs_direct_exact": True,
        },
    }
    print(json.dumps(summary, separators=(",", ":")))
    print(json.dumps({"interval": [str(EXPECTED_CRT), str(EXPECTED_CRT)]}))


if __name__ == "__main__":
    main()
