"""Seven in class 28. Independent extra check of nine in class 27. Local verifier adapted from PR #430."""

import json
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise SystemExit(1)

# Input decimals denote rationals. Order throughout is b,d,e,f,g,h,i.
CRITICAL28 = """
6.679639846546758879571707513297248268367669874987280839802613380964487762729921941251093001565196366453960399688646590791634190951980785386171084999463102374822077699515749048
0.2316178748763125881526570270310392206151539558366379830991749709312970101790573339389959377609803343250891880940665673284018466963307591848979792657113543686118072282391159083
1.386677028921407795170261469975271183912327020184474650925628246580619875653996638093549913310239636998591168154987761186077661539818017430118548245716711465023319574097093224
0.13654873
0.926671632345076913019180387466857962902767556930382250772015551219145513861789964994751634041428707984592274485921352467818520233707008303504843951971073598229224036392890187
6.313385452015252684492540279989661317174031971257691480769458220149448080611111825346094886040920962535465724589985679138459543888634719291838328962275322100466034818330086215
0.7291822346751952628163014640005299930263307986227801350688136955002954497697467006268459917595075080845322237842758618435762321104179188450455594609817130364198975755514036492
""".split()

WITNESS28 = """
6.679639846546758879571707513297248268367669874987280839802613380964487762729921941251093001565199549610591417412416154280618152836702056215052591679404940403112550204878698187614694565649410224313085886299696365885961329346036803581733391489162489088554477051888960366505533541624517808228368726208791351597705388276273839221752350419672029334183719661862094582856463440429478236385111450831137058912489011796157823201639922706664841265744285638923946871896128060923620539134336672323799150827971742739866783702803559422931333853601879281661731131326365891507258081980583269075486815246084137715786439027939190659511524911993541463084997663035864149595934155348133620396531198845488633547257355520324371730920745271640732688079503508041952594154627232114751667778346235650979896140583615743
0.2316178748763125881526570270310392206151539558366379830991749709312970101790573339389959377609802671567359855105086260747493164570779487664912145557616056780063528410815841603533502799197760247049493964885774549800043204327214154355612812926217884960335163063077717760307771806536800984708374470569447294028028971921271268254103794685633437720108439987638888925441635529947348372678009099974473153577282527811134360072613628287914861363186964166344246547074798382514989853498240872422253285172076630682214067237236148988368159388174076498543933606824205347017088022886073183740193925060821313284911840598045178908051565261362783352677870567930423747139259681587128637261170946050326216112227262462734934107427167272321917962852147306645626911985918000956525912744726505322015306727402156303
1.386677028921407795170261469975271183912327020184474650925628246580619875653996638093549913310239904037392307372393792842763467143900891954316423104895229293775287061170694246470107209994890564897851703444996268627547225946046857783064878386488528341579790964136677868530848543281608300567672333679244486088012569358693865020871903470639532600442785336009244653219623220648530035735877546900794862433689111194371530206007030091785077981505851481337010598047237441434942499977090643511805234761409686302842314830260141423980288803920036674477650399446913713401961040700042427506687598822824731225132661709989096472788001336915162431620848666396719492235965405529149203379649486310104410288036109330975402483156755898829417396633528034918712345653432068102586110461897858987635394593484242848
0.13654873
0.9266716323450769130191803874668579629027675569303822507720155512191455138617899649947516340414287279916182879507388581840852592494684457302190610505790018824279027457502835645854176359738236881182571117184530321428283887235929130975903054466557756331820634633098257093766773070400166458021000084222300370537161012531700557797642211075992039789925833981132662602151275083561166409877912247280343588180659273715300684477619531149776997252026568918260164710197864751117981205613453072267690247062571429696758904951186105926192512460424906186381243200257184386512607224382644952979634604166590467395001742106130816478227476482330857664287318240142330383340303860185477434034265424765646727144238230747326550151430018552112804631984310406552083248209635476007499573314539700333673122245550202051
6.313385452015252684492540279989661317174031971257691480769458220149448080611111825346094886040924057494549104831895584450668220969143408056034412561506664196538266908311061414136301926541372587487013091824762959910524777032985746825936513043325616167902096520465584881914579767170754260203436902833046914516237942935700950840481730040000873451215992628857486326451984534823895393992330582356231354451896176868326639089039698549275162545150360963353679877507455614579226747828734125314218205715882360292176705639810824737933752296447901266045318471709924724736615510296287474680870168876549352178741316676185719266864037556293611755018655576494631591166537841913010006030069041251186241777148981308164872269899090325317558800319117486220757072410952484943360659423108115191427568416493401531
0.7291822346751952628163014640005299930263307986227801350688136955002954497697467006268459917595076895480606565516020559858495206938128149664921813780207045604986421456676598942003916673120239242839515753923569419587042895719454276662227027608051723318849689522007812572535437289773381377665635335454952471290403555728958123362676675672848520806411232067192544831377674601285613065918754570316023440322137132343649210950468803212288947383342296373222726489622771538414586004710171242816681320821023277872132817997708269921075545974387819077539462438610523399586144922522647275990727549296347663523039747765489252918243445824558559609479455151023644673510338135017264959904938375493769169883158809128479896578733767951420537672739405971204977435297090115412088068923703826619448369593701094521
""".split()
EPS28 = Q(1, 10**48)
ALPHA28 = Q(
    "-8.512239403766905270981306671705414955101347208621386132060433737933635711669921875e-687"
)

CRITICAL27 = """
2.2822436282611734616155535439698436848832493632940086932787631024256414365493858618325694248748469747472679994756391918872644665176664543665704199815506643
0.68293279331500412416815258059339946440160908476766569750650180297604817298136801867777216703984735473827888026719537780990740719025465303447812494231990434
1.7265850243597125163722855332960541189544948446202700957393941695335418829536058561281818218524097385506776911466820082024435939422259556914172231879626143
6.4681206096408391200426955955076055860958878127779145899419324155980332196703275601568653957681880329420432211274991235949112394662473913876530776816377624
1.2524211568714606971221898382251020713939141575410649003816932053831684306488061591395991871981032154543101439821703668228134579599993856707576184569175887
1.7707827172863296663816772820525271232258204471385009303289964272571909804762588026428266717704656975892568499436854103420343520252430159582360203009261822
6.5967614141704089354023306697617568552326300403693121984286697657880652093344270781880943397483915331622610229365893112984486663054038493036691901438694499
""".split()

WITNESS27 = """
2.282243628261173461615553543969843684883249363294008693278763102425641436549385861832569424871249878123282441342522290825809085382409298776334071395564230404616597752272099177481417395159542408976660040448907498735701955473116450422170268790499289648454245666679732265848461895959364389025030241198807979840757465087616983255224201139158400373153552985664266710894271949222394550562019713795499701542671563345484934976299499170676873154594348217754525443715631878520300708300851751930094346110155509679800769644672307102974238333861794628811338542653393829862435871900221217726587103863588850144188234437856141741758550252301142332797193077235888292407069604432769892663301078425508738103915581896140655412337278410419930556224971180903229304602160363234243626584620780651607505022066039668858423567694913363873742
0.68293279331500412416815258059339946440160908476766569750650180297604817298136801867777216704077258359985740738675414423883177774692934186090130068335759643935814397667752606518647426810234115775688787119327776442208964017117429956776745131603559976439535316268237395876671583703101036378605031729346260805128509992307093412972922886042415681882839794661342636386184247778821707420007221673307678245979756784091916313595790927677627116552219803223625974069333540005365345000694028294335055255811958744774631921952262643448371991056617198821069381757798900933167429315917936192486808676485161399018434612804226236592217119821521443781183461266335603097084633572517803891340854377491972046469252402283369010131703955817516539500317806247286227991686666998865200135760962777289375525913143786674255986116845560493245208
1.7265850243597125163722855332960541189544948446202700957393941695335418829536058561281818218509366335509182043201328502862697003940809542791112296072625249801170275179300347495644271753608531131441946523380513080932143343854767133440573759413721710773275275416468647621196226967585121626136239754275741928972621881112818576144098412408095280707721893319736078176473167115644753224727507865841360488369861085690962520002422304097694812103460407774677076842462521321155821008546830255125123494843363451884311163864658208143444029972828798653696409453682679794609481323683732723691940748267111312234002916839342526110628182484704988966852060338378426002235107964260289171894261548031865748730636965339830323862991582872495787761893376199517612492632086912228880921131673745065699237015068647695052004928241477164826466
6.4681206096408391200426955955076055860958878127779145899419324155980332196703275601568653957643739400555672386871128632788658434445771180587056547026972275766704180902753202257343613881932621857934019803645517709347442020872968187281628824794462266681688757347470395367458051341544248624879606086407451801258217432985717271737636498179924639491326081712613294150150317167206493987706181170347571834206385457013004316657689788084637645545840082937666721622470047147183297511472877392728765567297304742441365635313597080388956841988541965856161835941899960774938971926072236910336287374281916038039091168241047362140985099066273940358322972508079658358316792286740576162738472998193413239636127414463710556339341066913867434977966990343960238569374059500199490197589117404976488096767392917552129029737633896380890607
1.2524211568714606971221898382251020713939141575410649003816932053831684306488061591395991871970291723281497484464915900726785836016822654063109914123938749863175698429870074809973059131876313671929433371968595814565722831104507118055969033647362667244663832461527970495148185084829805549409706625353339284937178053757318088383139812229892515007653441550427262988699642044442997861847868961533174268020236009587447847192995576800266851752109306087877342484058393014092491616242143544710023659060262083034418466503771474073905907662183672651552636782964086430600674773876328367790239474036839728623965159017170101998743573655664190044327529689614033515348827569360337946641415928852498189444413417224863258553465503365715979809479881251230066795615295558791015213405268773291254764078610970996372376465241673100992132
1.7707827172863296663816772820525271232258204471385009303289964272571909804762588026428266717684623030836243604293966531590136360044226624480012205455703587264122973077846521343586232571635652711498536128484592410505563327527880562032667271800023297606154999517663409305365530030337766903813266019280136262710120336489526450228915769559876451245018020364424699519799995767838635824816753070549984492089018268003092965218255925966240794293250244560048199753478243371580913649348140108312168636131421688524410876701707875867605380791109256247686858921665476042782343000954307543760027618683495165450597532983414711909472456011328316675215326454921167066848502812904037333308600971215067385280928570364099071573702196145039514772488328982045228825100845434684151025292800233620222495581594338347041858976859042856392498
6.5967614141704089354023306697617568552326300403693121984286697657880652093344270781880943397429740851971647706688396520614563390979718808777294177373517103900697517220613413370972966515098959859428303681925466043361894131389549173100290097542917245111549287670641898511167890736612583758838055464465859042501390391537899837749266821620937739917918827941682554268820885216653319523266707750119146441323285376245208059273780730200549993325628889123404041880001292465329261440006973615191295493199345143702797627940407478785474463272758863013953062512791573529954359792415312322545892881101859991921470887152219230621453773442080277934365688330084097904436944590311588629692030883796372674448477829924884578360983299984100574313566312141154088012473846748683070896631599708601536223472814715085677561705909307852770041
""".split()
EPS27 = Q(1, 10**45)
ALPHA27 = Q(
    "1.79127841153169743847075401892427934938017091366752281437045894563198089599609375e-741"
)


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
    """Value and partial derivatives, all enclosed on the same box."""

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


def rational_matrix28():
    return chart(list(map(Q, WITNESS28)), ALPHA28, Q(1))[0]


def rational_matrix27():
    return chart(list(map(Q, WITNESS27)), ALPHA27, Q(1))[0]


def class28(A, reference=False):
    # Invasion signs at both endpoints of each edge.
    def positive(x):
        return x.lo > 0 if type(x) is I else x > 0

    assert all(positive(x) for row in A for x in row)
    (a, b, c), (d, e, f), (g, h, i) = A
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    assert positive(det)
    R = list(map(sum, A))
    assert positive(R[0] - R[2]) and positive(R[2] - R[1])
    for j, k, s, t in [(0, 1, -1, -1), (0, 2, 1, -1), (1, 2, -1, 1)]:
        v = A[j][j] * R[k] - A[k][j] * R[j]
        u = A[k][k] * R[j] - A[j][k] * R[k]
        assert positive(v * s) and positive(u * t)
        minor = A[j][j] * A[k][k] - A[j][k] * A[k][j]
        if s == t:
            assert positive(-minor)
            assert positive(u / minor) and positive(v / minor)
            assert positive(g * (u / minor) + h * (v / minor) - R[2])
        else:
            assert positive(minor * minor)
            if not reference:
                assert positive(minor)


def calibration():
    # Wang, Shao, Dai v2 ancillary class_28_order_5.json, truncated.
    data = list(
        map(
            Q,
            (
                "0.909629086212",
                "5.12378286467793104009367862357713351869067",
                "3.77862760213444865420875579889891527230143",
                "11.3679013919",
                "2.49480013534",
                "1.75040560360888263820811804036246405353327",
                "5.42089771388473478550705279586040144681583",
            ),
        )
    )
    A = chart(data, Q(0), Q(1))[0]
    p = (1, 0, 2)
    class28([[A[j][k] for k in p] for j in p], reference=True)
    precision(600)
    L = focus([I.hull(t) for t in data], zero, 11)[0]
    assert all(z.re.mag() < Q("1e-24") for z in L[1:5])
    assert (2 * L[5].re).inside(Q("7.2343e-7"), Q("7.2344e-7"))


def class27(A):
    def positive(x):
        return x.lo > 0 if type(x) is I else x > 0

    assert all(positive(x) for row in A for x in row)
    (a, b, c), (d, e, f), (g, h, i) = A
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    assert positive(det)
    R = list(map(sum, A))
    assert positive(R[1] - R[0]) and positive(R[2] - R[1])
    expanding = contracting = 1
    for j in range(3):
        k = (j + 1) % 3
        u = A[j][j] * R[k] - A[k][j] * R[j]
        v = A[j][k] * R[k] - A[k][k] * R[j]
        assert positive(u) and positive(v)
        expanding *= u
        contracting *= v
    assert positive(expanding - contracting)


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


def weak_focus(m, critical, check_class, lower, upper):
    precision(900)
    x = list(map(Q, critical))
    r = Q(1, 10**85)
    active = [0, 1, 2, 4, 5, 6] if m == 7 else list(range(7))
    box = [I.hull(u - r, u + r) if j in active else I.hull(u) for j, u in enumerate(x)]
    A, rho, w = parameters(box, zero)
    check_class(A)
    assert w.lo > 0 and rho.lo > 0
    base = focus([I.hull(u) for u in x], zero, 2 * m - 1)[0]
    jets = [
        Jet(u, [one if j == k else zero for k in active]) for j, u in enumerate(box)
    ]
    L = focus(jets, zero, 2 * m + 1)[0]
    assert L[m].re.v.inside(Q(lower), Q(upper))
    F = [u.re for u in base[1:m]]
    DF = [u.re.g for u in L[1:m]]
    M = inverse([[v.mid() for v in row] for row in DF])
    for i, row in enumerate(M):
        b = list(map(I.hull, row))
        q = sum((int(i == j) - dot(b, col)).mag() for j, col in enumerate(zip(*DF)))
        assert q < Q(1, 10**6) and dot(b, F).mag() < r / 10
    print(f"Rank {m - 1} on Hopf. {lower} < Re L{m} < {upper}.")


def low_defect(A, L, X, EPS):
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


def bounds(A, L, X, H, T, U, rho, order, EPS):
    # C^1 norm in the TWO real variables r,s at each fixed theta.
    # Per degree, sum over monomials, max over physical components.
    def majorant(poly):
        b = [Q(0)] * 20
        for (j, k), a in poly.items():
            b[j + k] += max(z.mag() for z in a)
        return b

    x, h = majorant(X), majorant(H)
    e = EPS
    d = e ** (2 * order + 2)
    v = max(row[2].mag() for row in T)
    inv = max(sum(z.mag() for z in row) for row in U)
    assert inv < 100 and v <= 10
    # z = e*r*exp(i theta), stable coordinate = d*s. Jacobian before scaling.
    change = sum(2 * n * n * x[n] * (2 * e) ** (n - 1) for n in range(2, 20))
    assert inv * change < Q(1, 2)

    def size(b):
        return sum((1 + n) * b[n] * (2 * e) ** n for n in range(1, 20))

    assert size(x) + 2 * d * v < Q(1, 100)

    # Defect of X at s=0. All degrees below 20 cancel by construction.
    tail = low_defect(A, L, X, EPS)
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
    assert 2 * inv * (tail + mix) < d * Q(1, 10**32)
    angular = sum(
        (2 * m + 1) * (2 * e) ** (2 * m) * L[m].im.mag() for m in range(1, 10)
    )
    assert angular < Q(1, 10**40)


def witness(order, values, shift, EPS):
    precision(3100)
    data = [I.hull(Q(t)) for t in values]
    alpha = I.hull(shift)
    A, rho, w = parameters(data, alpha)
    assert rho.inside(1, 10) and w.inside(Q(3, 100), Q(60, 100))
    L, X, H, T, U = focus(data, alpha, 19)
    bounds(A, L, X, H, T, U, rho, order, EPS)
    coeff = [z.re * I.hull(EPS ** (2 * k - 2 * order)) for k, z in enumerate(L)]

    def radial(r, derivative=False):
        t = zero
        for k in reversed(range(10)):
            t = t * r * r + coeff[k] * (2 * k + 1 if derivative else 1)
        return t if derivative else t * r

    width = Q(1, 10**9)
    # C^1 errors in (r_dot / e^(2*order), s_dot, theta_dot) about (P, -rho*s, omega).
    er = EPS * Q(1, 10**32)
    es = Q(1, 10**32)
    et = Q(1, 10**40) + 110 * EPS ** (2 * order + 1) * es
    speed = Q(3, 100) - et
    assert speed > Q(2, 100) and w.mag() + et < 1
    assert es < 1 and speed * (1 - 2 * es) > (10 + es) * 2 * et
    count = 0
    previous = Q(1, 10)
    for j in range(1, order + 1):
        a, b = Q(j, 8) - width, Q(j, 8) + width
        assert previous < a < b < 2
        previous = b
        sign = (-1) ** (order - j)
        left = radial(I.hull(a)) * sign
        right = radial(I.hull(b)) * sign
        band = I.hull(a, b)
        slope = radial(band, True) * sign
        assert -left.hi * 10**36 > S and right.lo * 10**36 > S
        assert slope.lo * 10**28 > S and radial(band).mag() < 1
        assert er < Q(1, 10**36)
        assert speed * (Q(1, 10**28) - 2 * er) > (1 + er) * 2 * et
        count += 1
        print("Band", j, "outward" if sign == 1 else "inward")
    return count


ORBIT = """
1.953173901084710130820561938923292007656926221390163619931461811067971729612091469242293941885714122480786847853512
0.5611953295702487020655010626593022623939301941161852073293740895135286899081024092745734514496138193345169400808943
13.04510617960732432735439537354658471674823004920785638810445026234217655718451713943078371112647348192586058385357""".split()


def series(B, x, N, unit):
    # Column layout [state, tangent column 0, tangent column 1, tangent column 2].
    X = [[u] for u in x] + [[unit * int(i == j)] for j in range(3) for i in range(3)]
    H = [[] for i in X]
    for k in range(N):
        for j in (0, 3, 6, 9):
            a, b, c = (X[j + i][k] for i in range(3))
            if not k and not j:
                a, b, c = a - unit, b - unit, c - unit
            for i, (d, e, f) in enumerate(B):
                H[j + i].append(-(a * d + b * e + c * f) // unit)
        den = (k + 1) * unit
        for i in range(3):
            u, v = X[i], H[i]
            ur, vr = u[::-1], v[::-1]
            u.append(sum(a * b for a, b in zip(ur, v)) // den)
            for j in (i + 3, i + 6, i + 9):
                w = sum(a * b for a, b in zip(ur, H[j]))
                w += sum(a * b for a, b in zip(vr, X[j]))
                X[j].append(w // den)
    return X, H


def bound_step(B, x, N):
    X, H = series(B, x, N, S)
    # Include the final coefficient of H. Bound polynomial residuals in
    # coefficient l1 norm, using integer bounds in units of 1/S.
    for j in (0, 3, 6, 9):
        z = [row[-1] for row in X[j : j + 3]]
        for i, row in enumerate(B):
            H[i + j].append(-dot(row, z) // S)
    Xnorm = max(sum(map(abs, row)) for row in X)
    Hnorm = max(sum(map(abs, row)) for row in H)
    assert max(Xnorm, Hnorm) < 100 * S and N <= 200
    # High degrees of X*H, including the two terms for each tangent column.
    tails = []
    for v in H:
        t = []
        a = 0
        for b in reversed(v):
            a += abs(b)
            t.append(a)
        tails.append(t)
    defect = 0
    for j in range(12):
        i = j % 3
        high = dot(list(map(abs, X[i])), tails[j])
        if j >= 3:
            high += dot(list(map(abs, X[j])), tails[i])
        defect = max(defect, high // S + 10**8)
    # Extra residual for the parameter cube, independent of coefficient rounding.
    defect += S // 10**79 + 1
    assert max(sum(row) for row in B) + 3 + S // 100 <= 2 * S
    # Lipschitz bound for the state equation and hence growth bound.
    L = Hnorm + 2 * Xnorm + S // 100
    assert L <= 20 * S
    growth = 3 ** ((L + S - 1) // S)
    return X, growth, defect


def outer():
    precision(400)
    n, N = 192, 85
    u, v, T = map(Q, ORBIT)
    y0 = [u, u, v]
    A = rational_matrix27()
    B = [[a * T * S // n for a in row] for row in A]
    x = [a * S // 1 for a in y0]
    M = [[one if i == j else zero for j in range(3)] for i in range(3)]
    radius = Q(1, 10**45)
    rad = radius * S // 1 + 2
    errors = [[1] * 3, [rad] * 3]
    # Cover a full matrix cube, including the isolated critical point.
    pad = Q("1e-83")
    AI = [[I.hull(t - pad, t + pad) for t in row] for row in A]
    class27(AI)
    r = Q("1e-85")
    focus_box = parameters([I.hull(t - r, t + r) for t in map(Q, CRITICAL27)], zero)[0]
    for row, enclosure in zip(focus_box, AI):
        assert all(y.lo < x.lo <= x.hi < y.hi for x, y in zip(row, enclosure))
    assert all(sum(t.mag() for t in row) < 10 for row in AI)
    assert 13 < T < 14 and T * pad / n < Q("1e-84")

    def field(z):
        return [z[i] * dot(row, [1 - a for a in z]) for i, row in enumerate(AI)]

    flags = []
    for k in range(n):
        X, G, D = bound_step(B, x, N)
        x = [sum(row) for row in X[:3]]
        V = [[sum(row) for row in X[i + 3 :: 3]] for i in range(3)]
        # Two enclosures share this expansion. The second includes the full section box.
        for err in errors:
            d = max(err)
            E = G * (d + D)
            assert E * 1000 < S
            # Error after removing V times the initial deviation.
            rem = G * (2 * D + 2 * E * E // S + 1)
            err[:] = [dot(list(map(abs, row)), err) // S + 1 + rem for row in V]
        # E here refers to the second enclosure, as needed for the derivative.
        deriv = G * (D + 400 * E)
        W = [[I(z - deriv, z + deriv) for z in row] for row in V]
        M = [[dot(row, col) for col in zip(*M)] for row in W]
        tube = []
        for row in X[:3]:
            a = row[0] + sum(min(0, z) for z in row[1:]) - E
            b = row[0] + sum(max(0, z) for z in row[1:]) + E
            assert a > 0
            tube.append(I(a, b))
        gap = tube[0] - tube[1]
        speed = field(tube)
        ds = speed[0] - speed[1]
        flags.append(
            "+"
            if gap.lo > 0
            else "-"
            if gap.hi < 0
            else "d"
            if ds.hi < 0
            else "u"
            if ds.lo > 0
            else "?"
        )
        assert any(t.lo * 100 > 101 * S or t.hi * 100 < 99 * S for t in tube)
    assert "".join(flags) == "d" + "-" * 106 + "u" + "+" * 83 + "d"
    dt = Q(1, 10**37)
    assert 13 < T - dt < T + dt < 14 and dt < T / n
    # Entire event bracket lies in a fixed neighborhood of the base point.
    near = [I.hull(z - 100 * dt, z + 100 * dt) for z in y0]
    assert near[0].inside(Q(3, 2), 2) and near[1].inside(1, 2) and near[2].inside(0, 1)
    f = field(near)
    assert max(w.mag() for w in f) < 10
    ds = f[0] - f[1]
    assert ds.hi < -2 * S

    def endpoint(err):
        return [I(a - b, a + b) for a, b in zip(x, err)]

    y = endpoint(errors[1])
    assert all((b - I.hull(a)).mag() < dt / 2 for a, b in zip(y0, y))
    assert (y[0] - y[1]).mag() < dt
    # Flow derivative at the crossing, projected along the vector field.
    assert max(z.mag() for row in M for z in row) < 20
    more = I.hull(-2000 * dt, 2000 * dt)
    W = [[z + more for z in row] for row in M]
    Y = [[a + b, c] for a, b, c in W]
    DP = [[Y[i][j] - f[i] * (Y[0][j] - Y[1][j]) / ds for j in range(2)] for i in (0, 2)]
    DF = [[z - int(i == j) for j, z in enumerate(row)] for i, row in enumerate(DP)]
    inv = inverse([[z.mid() for z in row] for row in DF])
    y = endpoint(errors[0])
    tiny = Q(1, 10**67)
    assert (y[0] - y[1]).mag() < tiny
    F = [y[i] - I.hull(y0[i]) + f[i] * I.hull(-tiny, tiny) for i in (0, 2)]
    for i, row in enumerate(inv):
        b = list(map(I.hull, row))
        q = sum((int(i == j) - dot(b, col)).mag() for j, col in enumerate(zip(*DF)))
        assert q < Q(1, 100) and dot(b, F).mag() < radius / 100
    (a, b), (c, d) = DP
    tr = a + d
    det = a * d - b * c
    # See README for the two disjoint multiplier enclosures.
    assert (1 - tr).inside(Q("2.0215e-16"), Q("2.0216e-16")) and det.mag() < Q("1e-25")

    def characteristic(x):
        return (I.hull(x) - tr) * I.hull(x) + det

    assert characteristic(Q("-1e-24")).lo > 0 and characteristic(Q("1e-24")).hi < 0
    assert characteristic(1 - Q("2.0217e-16")).hi < 0
    assert characteristic(1 - Q("2.0214e-16")).lo > 0
    print("Class 27. One attracting outer cycle with minimal period between 13 and 14.")
    return 1


def main():
    print("Primary certificate, class 28")
    calibration()
    class28(rational_matrix28())
    weak_focus(7, CRITICAL28, class28, "1.4738e-9", "1.4739e-9")
    count = witness(7, WITNESS28, ALPHA28, EPS28)
    assert count == 7

    print("Independent supplementary certificate, class 27")
    class27(rational_matrix27())
    weak_focus(8, CRITICAL27, class27, "3.1014e-16", "3.1015e-16")
    local = witness(8, WITNESS27, ALPHA27, EPS27)
    total = local + outer()
    assert total == 9
    print("Class 27 certified cycles:", total)
    print("Class 28 certified cycles:", count)
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
