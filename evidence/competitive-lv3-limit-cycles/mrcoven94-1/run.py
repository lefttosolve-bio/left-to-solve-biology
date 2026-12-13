"""Class 26: a full-rank order-eight focus and a single explicit eight-cycle system."""

import json
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O. Assertions are part of the certificate.")

# Input decimals denote rationals. Order throughout is b,d,e,f,g,h,i.
CRITICAL = """
0.21455945098339302035799859121480638274154647437805306158287028273343989171493260089989397558900897558546292090758722785
0.241259255977084925291699286438553728140443177309576288158216701231105438033600922060551560236469442931193519621375501241
0.120958817982160858812139050947347273714406914542832633560655265677515823831610729915552366676181686862666011449094612249
0.207088845158986756347438487506453384338555536510941281418131017406688543276793699530204392432907243010338892713475037918
0.526743547700537725111248082051851171830307890383940011239202766747157865397080445371811477553362260019031280286900790132
0.0509621583444697156119858472778691139952903655890498469202257358627601599362219203899733790167089762596519033824765664099
0.0146021528444375932455711599301313805214058307566237924813118488648886363278729167714927207583119770197726175103365572048
""".split()

WITNESS = """
0.21455945098339302035799859121480638274154647437805306158287028273343989171493260677988348936330059921060623281228682732366201991187898900942690085081724389250121530472506034928216888036337982147910610816067162342564254295345786510377996832535204025131478490102087635670884016525356210561172167640245451733583744512632546967400391115214566616867826206814325524483456065300500859816144942618323284658163980812162984532716757490001508368297235576325132947248918555208182392146363864423234823820744077776201078560208919431505784738088533194527908196394319527637144926550373729971570994883327869608377034638352028214097560045072173229376115534552332354887274486677456322726149835219099791745660129467182063579787648
0.24125925597708492529169928643855372814044317730957628815821670123110543803360091520636587946809284004746584876806413884821951055317493349966690320428620615991695035204763966733433532693117960390745007409591411267727202541241285077821026640495286699612425829080723896592106077282729474417029733903046101794585424636423317481157022339398960018435698849013699110580087745889365806673003450786215456850440337469077014932404473619355350952952176714904752350484676716288199992245912175911126600712684659100315157251872618673335564719311744669585429203460825768343037864017879031608670787286765855710823782409362442156005245727618780777171087532760951520352392178884750212952636965172749999015094870076326127013702418
0.12095881798216085881213905094734727371440691454283263356065526567751582383161073296010534377140772779824016168838644116521140343090983852759265035694486233808787189163118709069807076717164075561998239607086537043605833635125793963019804349841690447343679970033229607551415483424545104419215094994365916842792112768854750160870162279754541336441365909022364280704033501353958006937923936052780107250322805491359486448793854498958131445789141586854014496363811041346265323913594815361682264627623560145163487998966147452499010760608365716280738528769988071046261928194896113926567587485409157426094160883708745927825367182535173533950392909183874966454432242361887382910117692826419477391526428061129259592050265
0.20708884515898675634743848750645338433855553651094128141813101740668854327679370795616366446732520324112609867613926232410890590969228974242384107817328610706858214597979165197023594537351156691857475691807504567735323476124052646723743382304894568231823357749098203862726953760628652306767493161447703209202340805599592452984415680605173541686858235947865513547403131751359826961548674300415630729491168642682200648055379203658730711466684046976739024048417163735671810530826188896512252314519308609883483070345101685854751291856322965048444052599349436543932269848384628958215958011416309371623876659295530011763227616775677870057909495270239620087732881736870633726266375634890572720983308899547399751211299
0.52674354770053772511124808205185117183030789038394001123920276674715786539708044750920835753634190100125196846484603444899027027880798286380673420710274663017186542563843376146369559699355236038015943099883411646980863297541899968016812742658980438030322350799731041415326321016113368556158946624249971509686434380485540947009218430477957448576815820967438562971583646625087044909442564017029206173934550437092539840357554766858524494765516747790033448984098427106191598410097631692662623051389378713881873250783889025496159245700461546003321165964788190159624324264256520602536252043193400452308068938274793413469771357348948395433261597738206556570439530046556361525954687827224639628545598145266361874721335
0.050962158344469715611985847277869113995290365589049846920225735862760159936221922062222571122736113267327787636457277030823208817557129209226902472848286641791389223702507074025135906519179385602391257033889925792351352650362744454268019768165335397908793188271587737167124050972965543219380559313491703420192906958615520513131450499000330816500531930537977959967680324942572504837264254184657257365755753844894032519984377959204707137747439986649369115826114487341597580467806305802449664350890517781813459925465275546494566304591171339591253796465439221365756711094276367927844044273629362302755865022520599877067215382226391239002653398359848112409993473867609284386733386144687510583820705945843431956099752
0.0146021528444375932455711599301313805214058307566237924813118488648886363278729180842888367252246674350786662350459924388867108346919270614651076932677377032586504461427745034108409775381998598260815735479712770595752184018553750313802346084074804312170273513586651543157581230652014155121019618433585887695171170260620962356669381691178121575496162387749930242587240407281515481013399381026786495548151929483706905051011595722907028447854567873216982680056229506849335047558041362363091620596638835806549273812738632068839389751490735742531201345658954768869776319313282276337034931609500658637521956841143277298061393482413001204595849158286775606123534788354524885686334563874434570854480948391899464701152
""".split()
EPS = Q(1, 10**40)
ALPHA = Q("-1.052878373193471318566306333222067162732637370936572551727294921875e-645")


class I:
    """Closed interval [lo,hi]/S. No promotion from binary floating point."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert type(lo) is type(hi) is int and lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def hull(a, b=None):
        if b is None:
            b = a
        assert a <= b
        return I(a * S // 1, -((-b * S) // 1))

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        if type(b) is int:
            return I(self.lo + b * S, self.hi + b * S)
        if type(b) is not I:
            return NotImplemented
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if type(b) is int:
            return I(self.lo * b, self.hi * b) if b >= 0 else (-self) * (-b)
        if type(b) is not I:
            return NotImplemented
        a, c = self.lo, self.hi
        d, e = b.lo, b.hi
        terms = a * d, a * e, c * d, c * e
        return I(min(terms) >> BITS, -((-max(terms)) >> BITS))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo * self.hi > 0
        return I(S * S // self.hi, -((-S * S) // self.lo))

    def __truediv__(self, b):
        if type(b) is not I:
            return NotImplemented
        return self * b.inv()

    def sqrt(self):
        assert self.lo > 0
        return I(isqrt(self.lo * S), isqrt(self.hi * S) + 1)

    def mag(self):
        return Q(max(-self.lo, self.hi), S)

    def mid(self):
        return Q(self.lo + self.hi, 2 * S)

    def inside(self, a, b):
        return a * S < self.lo and self.hi < b * S


class Jet:
    """Value and seven partial derivatives, all enclosed on the same box."""

    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v, self.g = v, g

    def __neg__(self):
        return Jet(-self.v, [-t for t in self.g])

    def __add__(self, b):
        if type(b) is C:
            return NotImplemented
        if type(b) is not Jet:
            return Jet(self.v + b, self.g)
        return Jet(self.v + b.v, [x + y for x, y in zip(self.g, b.g)])

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if type(b) is C:
            return NotImplemented
        if type(b) is not Jet:
            return Jet(self.v * b, [x * b for x in self.g])
        return Jet(self.v * b.v, [x * b.v + y * self.v for x, y in zip(self.g, b.g)])

    __rmul__ = __mul__

    def inv(self):
        u = self.v.inv()
        return Jet(u, [(-u * u) * x for x in self.g])

    def __truediv__(self, b):
        if type(b) is C:
            return NotImplemented
        return self * b.inv()

    def __rtruediv__(self, b):
        return self.inv() * b

    def sqrt(self):
        u = self.v.sqrt()
        return Jet(u, [t / (u * 2) for t in self.g])


class C:
    __slots__ = ("re", "im")

    def __init__(self, re, im):
        self.re, self.im = re, im

    def __neg__(self):
        return C(-self.re, -self.im)

    def __add__(self, b):
        if type(b) is not C:
            return C(self.re + b, self.im)
        return C(self.re + b.re, self.im + b.im)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if type(b) is not C:
            return C(self.re * b, self.im * b)
        return C(self.re * b.re - self.im * b.im, self.re * b.im + self.im * b.re)

    __rmul__ = __mul__

    def inv(self):
        r = (self.re * self.re + self.im * self.im).inv()
        return C(self.re * r, -self.im * r)

    def __truediv__(self, b):
        return self * b.inv()

    def __rtruediv__(self, b):
        return self.inv() * b

    def mag(self):
        return self.re.mag() + self.im.mag()


def precision(bits):
    global S, BITS, one, zero, J
    BITS = bits
    S = 1 << bits
    one, zero = I(S, S), I(0, 0)
    J = C(zero, one)


def bar(z):
    return C(z.re, -z.im) if type(z) is C else z


def chart(v, alpha, unit):
    b, d, e, f, g, h, i = v
    rho = 1 + e + i + 2 * alpha
    s0 = e + i + e * i - b * d - f * h
    d0 = e * i - f * h - b * (d * i - f * g)
    c = (rho * (s0 + 2 * alpha * rho) - d0) / (d * h + (1 + i + 2 * alpha) * g)
    return (
        [[unit, b, c], [d, e, f], [g, h, i]],
        rho,
        s0 - c * g + 2 * alpha * rho - alpha * alpha,
    )


def parameters(v, alpha):
    A, rho, w2 = chart(v, alpha, one)
    return A, rho, w2.sqrt()


def rational_matrix():
    return chart(list(map(Q, WITNESS)), ALPHA, Q(1))[0]


def class26(A, reference=False):
    # Same strict tests on exact rationals and on the entire critical box.
    def positive(x):
        return x.lo > 0 if type(x) is I else x > 0

    assert all(positive(x) for row in A for x in row)
    (a, b, c), (d, e, f), (g, h, i) = A
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    assert positive(det) and positive(d * h + (a + i) * g)
    R = list(map(sum, A))
    if not reference:
        assert positive(R[0] - R[2]) and positive(R[2] - R[1])
    for j, k, s, t in [(0, 1, 1, 1), (0, 2, -1, -1), (1, 2, 1, -1)]:
        # x_j = u / minor and x_k = v / minor on face jk.
        u = A[k][k] * R[j] - A[j][k] * R[k]
        v = A[j][j] * R[k] - A[k][j] * R[j]
        assert positive(v * s) and positive(u * t)
        minor = A[j][j] * A[k][k] - A[j][k] * A[k][j]
        if s == t:
            assert positive(minor * s)
            l = 3 - j - k
            inv = R[l] - A[l][j] * (u / minor) - A[l][k] * (v / minor)
            assert positive(inv * s)
        elif not reference:
            assert positive(-minor)
    # In particular both invasion rates on face 12 have positive sum.


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def focus(v, alpha, N=17):
    A, rho, w = parameters(v, alpha)
    (_, b, c), (d, e, f), (g, h, i) = A
    lam = alpha + J * w
    eig = [lam, bar(lam), -rho]

    def column(l):
        den = (e + l) * (i + l) - f * h
        return [one, (f * g - d * (i + l)) / den, (d * h - g * (e + l)) / den]

    cols = [column(l) for l in eig]
    T = list(zip(*cols))
    U = []
    for l in range(3):
        x, y = cols[(l + 1) % 3], cols[(l + 2) % 3]
        u = [x[j - 2] * y[j - 1] - x[j - 1] * y[j - 2] for j in range(3)]
        inv = one / dot(u, cols[l])
        U.append([a * inv for a in u])
    # Y is in eigenvector coordinates, X = T Y, H = -A X.
    # Dictionaries are ordinary monomial coefficients in z and its conjugate.
    Y, X, H = {}, {}, {}
    L = [lam]
    for n in range(1, N + 1):
        for k in range(n // 2 + 1):
            j = n - k
            if n == 1:
                y = [one, zero, zero]
            else:
                F = [zero] * 3
                for p in range(j + 1):
                    for q in range(k + 1):
                        if 0 < p + q < n:
                            a, r = X[p, q], H[j - p, k - q]
                            for l in range(3):
                                F[l] += a[l] * r[l]
                # F is the coefficient of the componentwise product X * H.
                y = [dot(u, F) for u in U]
                # Subtract the known nonlinear terms of DY times the reduced field.
                for m in range(1, min(k, (n - 2) // 2) + 1):
                    z = L[m] * (j - m) + bar(L[m]) * (k - m)
                    for l in range(3):
                        y[l] -= z * Y[j - m, k - m][l]
                for l in range(3):
                    if l == 0 and j == k + 1:
                        # Keep the Hopf resonances even at nonzero alpha.
                        L.append(y[0])
                        y[0] = zero
                    else:
                        y[l] /= lam * j + bar(lam) * k - eig[l]
            Y[j, k] = y
            X[j, k] = [dot(t, y) for t in T]
            H[j, k] = [-dot(a, X[j, k]) for a in A]
            if j != k:
                Y[k, j] = [bar(y[1]), bar(y[0]), bar(y[2])]
                X[k, j] = [bar(z) for z in X[j, k]]
                H[k, j] = [bar(z) for z in H[j, k]]
    return L, X, H, T, U


def benchmark():
    # Wang, Shao & Dai, arXiv:2611.29524v2, anc/data/classes/class_26_order_5.json.
    # Truncated parameters in their original gauge. Test the class after relabelling.
    precision(600)
    v = [
        I.hull(Q(a))
        for a in (
            "2.66295231437151205893679425305414566494974",
            "0.83178906927135216213518719017829033503076",
            "2.24954127811",
            "1.34022183227",
            "0.40518416255879556974075538266527259084248",
            "0.911023729635",
            "0.4073080941799431649412994623010467241879",
        )
    ]
    A, _, _ = parameters(v, zero)
    p = (2, 0, 1)
    class26([[A[j][k] for k in p] for j in p], reference=True)
    L = focus(v, zero, 11)[0]
    assert all(z.re.mag() < Q(1, 10**20) for z in L[1:5])
    assert (L[5].re * 2).inside(Q("-2.60389e-7"), Q("-2.60388e-7"))


def inverse(a):
    n = len(a)
    b = [row + [Q(int(j == k)) for k in range(n)] for j, row in enumerate(a)]
    for j in range(n):
        p = max(range(j, n), key=lambda k: abs(b[k][j]))
        b[j], b[p] = b[p], b[j]
        t = b[j][j]
        assert t
        b[j] = [u / t for u in b[j]]
        for k in range(n):
            if j != k:
                b[k] = [u - b[k][j] * v for u, v in zip(b[k], b[j])]
    return [r[n:] for r in b]


def weak_focus():
    precision(600)
    x = list(map(Q, CRITICAL))
    r = Q(1, 10**65)
    box = [I.hull(u - r, u + r) for u in x]
    A, rho, w = parameters(box, zero)
    class26(A)
    assert w.lo > 0 and rho.lo > 0
    base = focus([I.hull(u) for u in x], zero, 15)[0]
    jets = [
        Jet(u, [one if j == k else zero for k in range(7)]) for j, u in enumerate(box)
    ]
    L = focus(jets, zero)[0]
    assert L[8].re.v.inside(Q(-1823, 1000), Q(-1822, 1000))
    F = [u.re for u in base[1:8]]
    DF = [u.re.g for u in L[1:8]]
    M = inverse([[v.mid() for v in row] for row in DF])
    for i, row in enumerate(M):
        b = list(map(I.hull, row))
        q = sum((int(i == j) - dot(b, col)).mag() for j, col in enumerate(zip(*DF)))
        assert q < Q(1, 10**6) and dot(b, F).mag() < r / 10
    print("Class 26. Rank 7 on Hopf. -1.823 < Re L8 < -1.822.")


def low_defect(A, L, X):
    """Recompute f(X) - DX G directly in physical coordinates, through degree 19."""
    h = {jk: [-dot(row, a) for row in A] for jk, a in X.items()}
    total = Q(0)
    for (j, k), u in X.items():
        if j < k:
            continue  # The opposite coefficient is conjugate.
        v = h[j, k].copy()
        for (p, q), a in X.items():
            if p <= j and q <= k and (p, q) != (j, k):
                for idx in range(3):
                    v[idx] += a[idx] * h[j - p, k - q][idx]
        for m, c in enumerate(L):
            if (j - m, k - m) in X:
                factor = (j - m) * c + (k - m) * bar(c)
                for idx in range(3):
                    v[idx] -= factor * X[j - m, k - m][idx]
        n = j + k
        total += (
            (1 if j == k else 2) * (n + 1) * (2 * EPS) ** n * max(z.mag() for z in v)
        )
    return total


def bounds(A, L, X, H, T, U, rho):
    # C^1 norm in the TWO real variables r,s at each fixed theta.
    # Per degree, sum over monomials, max over physical components.
    def majorant(poly):
        b = [Q(0)] * 20
        for (j, k), a in poly.items():
            b[j + k] += max(z.mag() for z in a)
        return b

    x, h = majorant(X), majorant(H)
    e = EPS
    d = e**18
    v = max(row[2].mag() for row in T)
    inv = max(sum(z.mag() for z in row) for row in U)
    assert inv < 30 and v <= 2
    # z = e*r*exp(i theta), stable coordinate = d*s. Jacobian before scaling.
    change = sum(2 * n * n * x[n] * (2 * e) ** (n - 1) for n in range(2, 20))
    assert inv * change < Q(1, 2)

    def size(b):
        return sum((1 + n) * b[n] * (2 * e) ** n for n in range(1, 20))

    assert size(x) + 2 * d * v < Q(1, 2)

    # Defect of X at s=0. All degrees below 20 cancel by construction.
    tail = low_defect(A, L, X)
    assert tail < d * Q(1, 10**60)
    for n in range(1, 20):
        for m in range(1, 20):
            k = n + m
            if k >= 20:
                tail += (k + 1) * (2 * e) ** k * x[n] * h[m]
        for m in range(1, 10):
            k = n + 2 * m
            if k >= 20:
                tail += (k + 1) * (2 * e) ** k * x[n] * n * L[m].mag()
    # Mixed terms and the pure stable quadratic after subtracting -rho*d*s*v.
    mix = 2 * d * v * (size(h) + rho.mag() * size(x) + 2 * d * v * rho.mag())
    assert 2 * inv * (tail + mix) < d * Q(1, 10**22)
    angular = sum(
        (2 * m + 1) * (2 * e) ** (2 * m) * L[m].im.mag() for m in range(1, 10)
    )
    assert angular < Q(1, 10**40)


def witness():
    class26(rational_matrix())
    precision(2800)
    data = [I.hull(Q(t)) for t in WITNESS]
    alpha = I.hull(ALPHA)
    A, rho, w = parameters(data, alpha)
    assert rho.inside(1, 2) and w.inside(Q(7, 100), Q(9, 100))
    L, X, H, T, U = focus(data, alpha, 19)
    bounds(A, L, X, H, T, U, rho)
    coeff = [z.re * I.hull(EPS ** (2 * k - 16)) for k, z in enumerate(L)]

    def radial(r, derivative=False):
        t = zero
        for k in reversed(range(10)):
            t = t * r * r + coeff[k] * (2 * k + 1 if derivative else 1)
        return t if derivative else t * r

    width = Q(1, 10**8)
    # C^1 errors in (r_dot / e^16, s_dot, theta_dot) about (P, -rho*s, omega).
    er = EPS * Q(1, 10**22)
    es = Q(1, 10**22)
    et = Q(1, 10**40) + 110 * EPS**17 * es
    speed = Q(7, 100) - et
    assert speed > Q(6, 100)
    assert es < 1 and speed * (1 - 2 * es) > (2 + es) * 2 * et
    count = 0
    previous = Q(1, 10)
    for j in range(1, 9):
        a, b = Q(j, 8) - width, Q(j, 8) + width
        assert previous < a < b < 2
        previous = b
        sign = (-1) ** (j + 1)
        left = radial(I.hull(a)) * sign
        right = radial(I.hull(b)) * sign
        band = I.hull(a, b)
        slope = radial(band, True) * sign
        assert -left.hi * 10**17 > S and right.lo * 10**17 > S
        assert slope.lo * 10**9 > S and radial(band).mag() < 1
        assert er < Q(1, 10**17)
        assert speed * (Q(1, 10**9) - 2 * er) > (1 + er) * 2 * et
        count += 1
        print("Band", j, "outward" if sign == 1 else "inward")
    return count


if __name__ == "__main__":
    benchmark()
    weak_focus()
    count = witness()
    print(json.dumps({"interval": [str(count), str(count)]}))
