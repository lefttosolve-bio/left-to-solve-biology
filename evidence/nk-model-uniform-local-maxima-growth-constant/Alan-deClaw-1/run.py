"""Certified enclosure for nk-model-uniform-local-maxima-growth-constant (uniform K=1 warm-up constant lambda_1).
https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant
Prints ONE JSON line last: {"interval": ["lo", "hi"]} with exact rational endpoints.
Python 3 standard library only (fractions, math, json). No floats in the proof chain; floats only appear in progress messages."""
import json, sys, time
# Tiny exact multivariate polynomial toolkit (dict: exponent tuple -> Fraction). Standard library only.
from fractions import Fraction as F
from math import comb
def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s*v
        if r[k] == 0: del r[k]
    return r
def pmul(a, b):
    r = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x+y for x, y in zip(ka, kb)); r[k] = r.get(k, 0) + va*vb
    return {k: v for k, v in r.items() if v != 0}
def pscale(a, s): return {k: s*v for k, v in a.items() if s*v != 0}
def ppow(a, n, nv):
    r = {(0,)*nv: F(1)}
    for _ in range(n): r = pmul(r, a)
    return r
def const(c, nv): return {(0,)*nv: F(c)} if c else {}
def var(i, nv): return {tuple(1 if j == i else 0 for j in range(nv)): F(1)}
def subst(p, i, q, nv):
    """substitute variable i of p by polynomial q (same variable set); result has variable i eliminated (exponent 0)."""
    maxd = max((k[i] for k in p), default=0)
    pw = [const(1, nv)]
    for _ in range(maxd): pw.append(pmul(pw[-1], q))
    r = {}
    for k, v in p.items():
        base = {tuple(0 if j == i else e for j, e in enumerate(k)): v}
        r = padd(r, pmul(base, pw[k[i]]))
    return r
def integrate(p, i, lo, hi, nv):
    """int_{lo}^{hi} p d(var i), lo/hi polynomials not involving var i."""
    anti = {}
    for k, v in p.items():
        k2 = list(k); k2[i] += 1; anti[tuple(k2)] = v / k2[i]
    return padd(subst(anti, i, hi, nv), subst(anti, i, lo, nv), -1)
# --- Bernstein positivity ---
def bern1(coeffs):  # ascending monomial coeffs on [0,1] -> Bernstein coeffs
    n = len(coeffs) - 1
    return [sum(F(comb(k, j), comb(n, j)) * coeffs[j] for j in range(k+1)) for k in range(n+1)]
def casteljau(b):  # split Bernstein coeffs at 1/2
    L, R = [], []; cur = list(b)
    while cur:
        L.append(cur[0]); R.append(cur[-1])
        cur = [(u+v)/2 for u, v in zip(cur, cur[1:])]
    return L, R[::-1]
def pos1(b, depth=0, maxdepth=16):
    if min(b) > 0: return True
    if b[0] <= 0 or b[-1] <= 0 or depth >= maxdepth: return False
    L, R = casteljau(b)
    return pos1(L, depth+1, maxdepth) and pos1(R, depth+1, maxdepth)
def bern2(p, n, m):  # p dict over (S,T), degrees n in S, m in T -> Bernstein grid
    q = [[p.get((i, j), F(0)) for j in range(m+1)] for i in range(n+1)]
    a = [[sum(F(comb(k, i), comb(n, i)) * q[i][j] for i in range(k+1)) for j in range(m+1)] for k in range(n+1)]
    return [[sum(F(comb(l, j), comb(m, j)) * a[k][j] for j in range(l+1)) for l in range(m+1)] for k in range(n+1)]
def _split_rows(b):
    cols = list(zip(*b)); Ls, Rs = [], []
    for col in cols:
        L, R = casteljau(list(col)); Ls.append(L); Rs.append(R)
    return [list(r) for r in zip(*Ls)], [list(r) for r in zip(*Rs)]
def _tr(b): return [list(r) for r in zip(*b)]
def pos2(b, depth=0, maxdepth=12):
    if min(min(r) for r in b) > 0: return True
    if b[0][0] <= 0 or b[0][-1] <= 0 or b[-1][0] <= 0 or b[-1][-1] <= 0 or depth >= maxdepth: return False
    for half in _split_rows(b):
        for q in _split_rows(_tr(half)):
            if not pos2(q, depth+1, maxdepth): return False
    return True

CERT = """h(y) coefficients (rational, ascending powers):
15802478652457793022928275153469072715616343/31250000000000000000000000000000000000000000
140244139946255306505713542711603711327048739/100000000000000000000000000000000000000000000
14553412100063883973148931382512504766124239/12500000000000000000000000000000000000000000
-1877761602014866515518973596964054094458671/1562500000000000000000000000000000000000000
67500202393317002973912650011837392497010433/500000000000000000000000000000000000000000000
3224575176158527203118345635352688559273989/47498800427864877143352286071287381074242639
-4349859374644951373794571021372720281049684/506010957232462116611502406646730516441100529
-1499934409094407699128972620036732763874703/440398143496827051568552141179877579070715009
-439822726650880332208488749805985031222219/622215432685186254719106889004157122350716974
239818739837262892903124183082990161491435/986056657185960503727456910364438254334353434
-1747608597842832101153805774185232007627/159914664612796545414668865697503234841741753
-1699443551234330040580725448005552593443/680328632923447505924054364610478060450364900
99566555317973060946418250747924001432/629549745182930174562598619010889038609770917
31547796559244750570711091793889102287/935016815379481237462670502810399984352466261
3258809121578701933950771396401927475/814399057390317060819052007852368926057861628
-677090958371381774072928448152004681/819652454997244212183940261907166512650159294
13556126541490797929000876066586979/584337411490902647990960930734463162548372859
3309481491770428834568677882236662/964522044426142535476212862189443389707736713
-45128764859997597200505481520689/311602886637467194182735034848483994521224523
-17894616018837313499016991294441/846475664053130017954467591556007940240649379
-1642569808888375444074066825769/935935323264023236685961714890930462249203302
114528727837579298673553278707/442556644078406108112833465176131621587770696
-336335294343992669218091615/63631904078880097255733801643135558923151107
-364886726561251041165090901/631485784420688688920242060647145245979019499
5089777682195599159676542/278252379082944995724761937006414286204154293
878118252299811307644425/432736525157125403121478435598368916496658946
109270564880751202617037/843231843738439538891125053835295629871996459
-13737647184426950751291/924342804268901692351891581676453972492582145
53543573868207324956/224497474223473146728627231857072001516773111
20595531979341506617/995979311739980130816277263777764133721235802
-378025024369825121/721842463369102782931568790602909646675977739
-11719292921771701/250135565878524586022036194299745805337167238
-1019261760344924/419285323140788587468464299079662822022678517
8477233558189/37162519434477888136879664434389544473098141
-1448235417094/480390541353312823477457161506855740031411973
-83301425839/384636916966337875306192517613773448028312881
958060498/209612550820689793204228302698397744617213847
121214008/353809387614494501392930080618239360657620963
9555363/638332917473251353753797967572066921244875822
-637487/536351033449277264028747476622549812285630035
4432/331942528623470694397461071498272350020138957
l = 1143335505809978707150848927493084709953/2000000000000000000000000000000000000000
u = 1143335505809978707150848927497084709953/2000000000000000000000000000000000000000
"""
"""Independent exact re-check of the uniform K=1 Collatz-Wielandt certificate (k1_certificate.txt).
T g(x) = int_0^1 F2(x+y) g(y) dy, F2(s)=s^2/2 (s<=1), 1-(2-s)^2/2 (1<=s<=2). Positive operator: if h>0 and l h <= Th <= u h on [0,1]
then the spectral radius lambda_1 lies in [l,u]. All arithmetic is exact (fractions)."""
lines = [s.strip() for s in CERT.splitlines() if s.strip()]
coef = [F(s) for s in lines[1:] if not s.startswith(('l =', 'u ='))]
l = F([s for s in lines if s.startswith('l =')][0][3:].strip()); u = F([s for s in lines if s.startswith('u =')][0][3:].strip())
NV = 2; X, Y = var(0, NV), var(1, NV)
h_y = {(0, k): c for k, c in enumerate(coef) if c}
s = padd(X, Y)
k1 = pscale(pmul(s, s), F(1, 2))                       # s^2/2
t = padd(const(2, NV), s, -1); k2 = padd(const(1, NV), pscale(pmul(t, t), F(1, 2)), -1)  # 1-(2-s)^2/2
one_minus_x = padd(const(1, NV), X, -1)
t0 = time.time()
Th = padd(integrate(pmul(k1, h_y), 1, const(0, NV), one_minus_x, NV), integrate(pmul(k2, h_y), 1, one_minus_x, const(1, NV), NV))
deg = len(coef) - 1 + 3
def mono(p): return [p.get((k, 0), F(0)) for k in range(deg+1)]
h = [coef[k] if k < len(coef) else F(0) for k in range(deg+1)]
Thc = mono(Th)
res = {}
res['h>0'] = pos1(bern1(h))
res['u*h-Th>0'] = pos1(bern1([u*a - b for a, b in zip(h, Thc)]))
res['Th-l*h>0'] = pos1(bern1([b - l*a for a, b in zip(h, Thc)]))
print(res, '%.1fs' % (time.time() - t0))
assert all(res.values())
print('CERTIFIED uniform K=1: lambda_1 in [l,u], width %.3e' % float(u - l))

print(json.dumps({"interval": [str(l), str(u)]}))
