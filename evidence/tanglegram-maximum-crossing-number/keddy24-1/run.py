"""Exact minimum crossing computation for a one-leaf-deleted digital prefix tanglegram."""
import json
from itertools import combinations
from math import comb

# Mathematical matching data of the 1024-leaf construction in
# PengbiaoXuEPFL's PR #1215, independently generated from the
# specified prefix sign boards. A mapping is a mathematical object;
# the certification of its one-leaf-deleted witness below is new.
MATCHING = (
    0,512,256,768,128,896,384,640,64,576,448,832,192,960,320,704,
    32,736,288,800,224,992,480,544,96,672,416,864,160,928,352,608,
    16,528,336,1008,144,848,464,688,112,624,400,944,208,816,272,752,
    48,720,368,912,240,880,432,560,80,656,496,976,176,784,304,592,
    8,584,264,888,184,968,440,712,72,568,456,776,200,952,328,696,
    56,648,312,840,248,904,504,632,120,760,392,824,136,1016,376,520,
    24,616,344,920,168,808,472,744,104,552,424,1000,216,872,280,664,
    40,680,360,984,232,792,408,600,88,728,488,936,152,856,296,536,
    4,548,260,772,244,940,428,684,92,604,500,860,140,1012,348,756,
    36,724,292,804,172,980,468,516,124,652,396,892,212,908,380,636,
    28,572,324,972,236,836,492,660,100,612,436,916,148,828,284,716,
    60,748,356,948,180,868,404,540,68,692,460,1004,204,796,316,580,
    12,588,268,876,252,1020,412,764,76,524,508,780,188,924,332,668,
    44,700,300,844,156,956,476,620,108,732,444,812,220,988,364,556,
    20,628,340,932,228,820,484,708,116,532,388,964,164,884,276,676,
    52,644,372,996,132,788,420,596,84,740,452,900,196,852,308,564,
    2,558,350,818,130,946,414,686,66,622,498,882,194,990,306,750,
    46,706,370,798,238,1010,478,514,110,642,434,862,174,926,286,578,
    18,574,290,994,146,866,482,658,126,594,398,910,210,782,334,722,
    62,766,270,930,254,846,418,530,82,702,462,974,190,802,354,638,
    14,626,322,850,162,978,430,754,78,542,494,830,206,914,302,670,
    34,690,366,894,226,958,450,606,98,734,386,786,142,1022,258,562,
    30,590,318,942,178,770,510,718,114,526,446,1006,222,834,338,674,
    50,654,274,962,242,814,402,610,94,738,466,898,158,878,382,546,
    6,522,346,806,234,918,438,662,90,634,454,890,154,998,298,714,
    42,742,374,778,182,970,490,550,118,698,410,854,198,954,262,598,
    26,534,310,982,246,870,474,678,106,586,426,934,134,790,326,762,
    54,726,282,906,170,842,390,570,70,650,502,1018,218,826,362,614,
    10,618,342,858,250,1002,394,730,74,554,458,822,186,938,314,694,
    38,666,378,886,150,902,486,582,102,758,422,794,214,966,278,518,
    22,602,294,922,230,774,470,746,122,566,406,986,166,838,330,646,
    58,682,266,1014,138,810,442,630,86,710,506,950,202,874,358,538,
    1,567,279,769,151,951,479,641,95,617,385,895,201,969,361,735,
    33,767,311,801,233,1001,417,535,127,673,511,863,183,919,329,585,
    23,545,383,1023,129,873,407,695,105,607,457,897,223,823,257,745,
    55,713,351,929,255,841,489,513,73,663,439,991,161,791,289,639,
    9,609,287,833,191,961,471,727,65,543,425,777,193,905,353,681,
    63,671,297,887,247,959,415,599,119,737,481,831,137,1015,343,553,
    31,577,375,937,169,809,447,759,97,521,449,993,215,855,265,649,
    41,703,321,983,225,799,503,631,87,705,393,927,159,865,319,575,
    7,519,281,793,241,903,495,679,81,623,441,881,153,1007,369,753,
    57,719,295,807,167,977,391,569,111,665,465,847,207,953,335,593,
    25,537,367,975,239,879,423,647,113,591,497,935,135,825,263,721,
    39,751,337,921,185,849,463,551,79,697,409,1009,209,775,313,625,
    15,633,273,857,231,1017,505,743,71,561,399,785,175,945,359,657,
    49,687,303,871,145,911,433,583,121,729,455,815,217,967,345,527,
    17,601,377,913,249,817,401,711,103,559,487,985,177,839,271,689,
    47,655,327,999,143,783,473,615,89,761,431,943,199,889,305,529,
    3,515,357,813,131,915,485,701,75,587,403,859,203,987,301,757,
    61,715,347,787,245,997,429,573,117,643,475,869,189,941,275,629,
    19,531,317,1013,147,843,387,659,101,613,501,957,219,771,373,731,
    45,741,259,899,229,885,459,557,91,685,445,971,173,829,331,603,
    11,579,365,893,165,979,493,749,83,565,437,805,211,933,309,667,
    37,693,323,851,253,907,411,621,125,707,451,779,139,1021,283,539,
    27,637,293,923,181,795,421,723,109,549,509,1005,195,877,381,677,
    53,651,267,963,237,821,467,595,67,765,395,949,155,835,339,523,
    5,555,379,819,251,939,469,645,85,589,435,853,157,1019,299,725,
    51,739,333,773,171,973,389,541,99,691,483,867,205,925,285,635,
    29,563,307,981,227,845,427,683,123,611,461,901,133,797,355,763,
    43,717,261,947,179,891,507,517,77,669,413,995,213,811,341,597,
    13,581,371,883,235,1003,477,733,69,525,405,827,163,917,315,675,
    59,661,325,837,149,931,419,627,115,747,491,781,221,989,269,571,
    21,619,291,955,243,789,397,755,107,533,453,965,187,875,363,653,
    35,699,277,1011,141,803,499,605,93,709,443,909,197,861,349,547,
)

def signed_graph(m,delete=True):
    n=len(m)
    a=[[0]*n for _ in range(n)]
    begin=1 if delete else 0
    for x in range(begin,n):
        for y in range(x+1,n):
            i,j=m[x],m[y]
            u=(n+x)>>(x^y).bit_length()
            v=(n+i)>>(i^j).bit_length()
            a[u][v] += 1 if i<j else -1
    return a

def sign(x): return 1 if x>=0 else -1

def conditioned(a,s):
    """Maximize x^T A y, fixing x[0]=1 and y[0]=s.
    A is a rectangular sign matrix except for its top left zero."""
    r,c=len(a),len(a[0])
    if r>c:
        q,y,x=conditioned(list(zip(*a)),s)
        return q,[s*v for v in x],[s*v for v in y]
    assert r<=16
    assert a[0][0]==0
    assert all(abs(a[i][j])==1 for i in range(r) for j in range(c) if (i,j)!=(0,0))
    masks=[sum((v<0)<<i for i,v in enumerate(col)) for col in zip(*a)]
    # Bit 0 of every chosen mask is zero (x[0]=+1). Restore a[0][0]
    # to +1 for the Hamming dot-product, then subtract exactly 1.
    dot=[r-2*t.bit_count() for t in range(1<<r)]
    best,chosen=max(
        (s*(dot[masks[0]^b]-1)+sum(abs(dot[k^b]) for k in masks[1:]),b)
        for b in range(0,1<<r,2))
    x=[1-2*((chosen>>i)&1) for i in range(r)]
    fields=[sum(i*j for i,j in zip(x,col)) for col in zip(*a)]
    y=[s]+[sign(t) for t in fields[1:]]
    assert x[0]==1 and y[0]==s
    assert best==sum(i*j for i,j in zip(fields,y))
    return best,x,y

def render(n,signs=None,v=1):
    if v>=n:
        if v==n: return None
        return str(v-n) if signs is None else [v-n]
    first=2*v
    if signs is not None and signs[v]==-1: first^=1
    a,b=render(n,signs,first),render(n,signs,first^1)
    # Suppress the resulting unary parent after removal of leaf zero.
    if a is None: return b
    if b is None: return a
    return '('+a+','+b+')' if signs is None else a+b

def certify(h):
    n=1<<h
    m=MATCHING
    assert len(m)==n and sorted(m)==list(range(n)) and m[0]==0
    a=signed_graph(m)
    path=[1<<i for i in range(h)]
    pathset=set(path)
    for u in range(1,n):
        for v in range(1,n):
            if u.bit_length()+v.bit_length()==h+1:
                assert (a[u][v]==0 if u in pathset and v in pathset else abs(a[u][v])==1)
            elif u not in pathset or v not in pathset:
                assert a[u][v]==0
    # Special ancestor signs form a reduced h-by-h instance. Every other
    # vertex occurs in only one complementary-depth block.
    reduced=[[a[u][v] for v in path] for u in path]
    constant=0; configs=[]
    for i in range(h):
        j=h-1-i; r,c=path[i],path[j]
        block=[row[c:2*c] for row in a[r:2*r]]
        plus=conditioned(block,1)
        minus=conditioned(block,-1)
        p,q=plus[0],minus[0]
        assert (p-q)%2==0
        constant+=(p+q)//2
        reduced[i][j]=(p-q)//2
        configs.append((plus,minus))
    # Simultaneous reversal of all signs permits fixing the first sign +1.
    best=-1
    for mask in range(0,1<<h,2):
        ls=[1-2*((mask>>i)&1) for i in range(h)]
        fields=[sum(ls[i]*reduced[i][j] for i in range(h)) for j in range(h)]
        val=sum(map(abs,fields))
        if val>best:
            best=val; best_ls=ls; best_rs=[sign(f) for f in fields]
    agreement=constant+best
    left=[0]*n; right=[0]*n
    for i in range(h):
        j=h-1-i; r,c=path[i],path[j]
        x0,y0=best_ls[i],best_rs[j]
        _,x,y=configs[i][int(x0!=y0)]
        left[r:2*r]=[x0*t for t in x]
        right[c:2*c]=[x0*t for t in y]
    assert all(abs(v)==1 for v in left[1:]+right[1:])
    assert sum(left[u]*a[u][v]*right[v] for u in range(1,n) for v in range(1,n))==agreement
    pairs=comb(n-1,2)
    assert (pairs-agreement)%2==0
    crt=(pairs-agreement)//2
    L=render(n,left);R=render(n,right)
    assert sorted(L)==sorted(R)==list(range(1,n))
    rank={x:i for i,x in enumerate(R)}
    visits=[rank[m[x]] for x in L]
    assert sum(x>y for x,y in combinations(visits,2))==crt
    # Labels are shifted down by one in both trees to obtain 0..n-2.
    def normalized(newick):
        import re
        return re.sub(r'\d+',lambda match:str(int(match.group())-1),newick)+';'
    print(json.dumps(dict(n=n-1, left=normalized(render(n)),right=normalized(render(n)),
                          matching=[v-1 for v in m[1:]],left_order=[v-1 for v in L],
                          right_order=[v-1 for v in R],block_constants=constant,
                          reduced_score=best,minimum=crt),separators=(',',':')))
    return crt

if __name__=='__main__':
    v=certify(10)
    print(json.dumps({'interval':[str(v),str(v)]}))
