# Adapted from @mattbromage's candidate @5569 (verbatim structure: witness(),
# chain(), exact(), expanded(), residual(), gates(), circuit_at()), itself
# adapted from @mrcoven94 PR #433.
# Change here: the banded-elimination plan gates() is built only where its
# output is used (the N <= 20 cross-check against the exact rational function)
# and for every order n <= 64, where its asserts are a structural check; for
# n > 64 the per-order certificate is residual(). In #5569 the plan was built
# for every order and then discarded above N = 20, so this removes dead work.
# The replayed interval is extended from 224 to 576.
# Credit: builds on #433 (@mrcoven94) and #5569 (@mattbromage).
"""Exact uniform-start Bd certificate for ell graphs. See README.md."""
import json
import sys
from fractions import Fraction
from math import comb, gcd, factorial
from random import Random
from resource import getrusage, RUSAGE_SELF

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

import os as _os
END = int(_os.environ.get("OMA_END", "576"))

# Sparse Z[X,s], with X = n/4 - 1. No degree truncation.
class Poly(dict):
    def __init__(self, x=0):
        if isinstance(x, int):
            x = {(0, 0): x} if x else {}
        super().__init__(x)

    def __add__(self, b):
        out = Poly(self)
        for k, v in Poly(b).items():
            w = out.get(k, 0) + v
            if w:
                out[k] = w
            else:
                out.pop(k, None)
        return out

    __radd__ = __add__

    def __mul__(self, b):
        if isinstance(b, int):
            return Poly({k: v*b for k, v in self.items()}) if b else Poly()
        out = {}
        for (i, j), v in self.items():
            for (a, c), w in b.items():
                k = (i+a, j+c)
                out[k] = out.get(k, 0) + v*w
        return Poly({k: v for k, v in out.items() if v})

    __rmul__ = __mul__

    def __sub__(self, b):
        return self + (-1)*b

    def __rsub__(self, b):
        return b + (-1)*self

    def __pow__(self, e):
        assert e >= 0
        out = Poly(1)
        for _ in range(e):
            out = out*self
        return out

    def positive(self, strict=False):
        assert all(v > 0 for v in self.values())
        if strict:
            assert any(i == 0 for i, j in self)


# Rows ordered by X exponent, then s exponent (see witness).
TABLE = {
    'V': [
        4567593860205925046147118341682367878920181494847952251469804454808405654893319037440000,
        30512891478052089350002485183849881435516512169290246320767496986409809576039591868045600,
        78038918454140703694225464514195733918343757909494072599638906480182497842545344920568328,
        98623431639536998757659778312839904007230778619720169563088993719957609436594150404444660,
        52602358263386361764383952028384264123591976845192484756777562738479484993221665600000000,
        3248429796028624579685119459317205808988682225691518548073042271353651332134398252800000,
        25520904225051493715512760634748313956083765667746319174582111272261895531875740952292800,
        77963964801464598885354703415526054283444865715866922152238441732287683611058580910780960,
        107324517657199895475736036503386761870506987536106643231425702808139177776194562274790720,
        54985533172495351859193433073580525312085721939651854481385852523564364049010356480000000,
        483886746066984841788235179407741775495455267381170000348642587479279102041238400000000,
        4516276296625191856690195007805589904624249162224253336587330816473271619051558400000000,
        14839193546054201814839212168504081115193961533022546677358372682697892462597977600000000,
        20645834498858019916298034321396982421139424741596586681542083732449241687092838400000000,
        10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ],
    'T': [
        116520251535865434850691794430672649972453609562447761517086848336949123849319363200000,
        120971686516746210447058794851935443873863816845292500087160646869819775510309600000000,
        0,
    ],
    (0, 0, 0, 1): [
        -75444335039299448587091452896813510050051815511887667939995253475505679726081900470826400,
        -141192454166017340188495746145685700383514895066712082917329786196616736409603781723118404,
        -110464952353111359705206299259606954659543151374904217989232881750806918485765497760000000,
        -159795496221317917646621395961396322040596836781866229264733530035790498876322095757540800,
        -317569375664160573619105555059631254697355157150463369904677754616922490429614181446363392,
        -237507090833296598197676978160370595922113402354115459046634235852757569687196012800000000,
        -89967598585897210355832828674144206916628655863713334990405194425957705728943278586771200,
        -194503347858727347701031572850550406264601032384005672006567819391222086850347932869581440,
        -135778359468563228613759409048907278650595724806299442314699309712690280206886760960000000,
        -14194011217964888692454898595960425414533354509847653343560182566058853659876326400000000,
        -30968751748287029874447051482095473631709137112394880022313125598673862530639257600000000,
        -20645834498858019916298034321396982421139424741596586681542083732449241687092838400000000,
    ],
    (0, 0, 1, 1): [
        96330185730888168878585548436166888569165011467658714472096701881040743321244948320000,
        -1987200380087558740038078578241127386954618901068461017568201028901885965676802175979200,
        4202999986497372135558518004807866956000261663332954159221259329574146624302253624023395,
        1988239214036382373388515282218082053935434308450399688064698835463393778044202348800000,
        15967182479343996412335977800509989244871084567067217009123615230632813436955114771544800,
        33360036915656882266279557288649308355120542584985345257147106075733135219584611676385310,
        4964551562845130493707494183843229328908422771342665428375383015689585507804874905600000,
        24409187753784677671160252022415325739597466506785596630781694257055541603954644682185600,
        28430811515465613485014464580042884379912543080011278837153028436735372666904753289109936,
        967773492133969683576470358815483550990910534762340000697285174958558204082476800000000,
        5161458624714504979074508580349245605284856185399146670385520933112310421773209600000000,
        5161458624714504979074508580349245605284856185399146670385520933112310421773209600000000,
    ],
    (0, 1, 0, 0): [
        74262504443500214018117433018387512840801062778926300215856956278799225693148562925412800,
        133794032480973205337201132241105657140585363200855439791893433508191185897600140934950634,
        101203039873000208758125899549820130832843216509448246159822405764584163653328064012285808,
        158778952890457605045227803889759609003625688258151752293526691514333585985968795693921600,
        307313417396558779255525284092000339256568714415307006619659748615178999445223765729116552,
        224870084170935851400820421445534224990256636679237843121572765902651082673451477535069760,
        91096667660053508320005377426095604392784718154269398324552027130076023633706168186771200,
        193535574366593378017455102491734922713610121849243332005870534216263528646265456069581440,
        133197630156205976124222154758732655847953296713599868979506549246134124996000156160000000,
        14194011217964888692454898595960425414533354509847653343560182566058853659876326400000000,
        30968751748287029874447051482095473631709137112394880022313125598673862530639257600000000,
        20645834498858019916298034321396982421139424741596586681542083732449241687092838400000000,
    ],
    (0, 1, 0, 1): [
        -10732411996283187086027498645922888781607216413788473460774288186869075055731937224640000,
        -47600625156094665601449265636742263923645940997453556903114775106580618415709889071491200,
        -48341519935936216372539599725611880759417178567661910072349141621688625994570894008539824,
        -32263620107748581708326353594546850061515627109533391299919488467347234318690972686080000,
        -148770796899632640231891423121792170428990616050394306327764167337813897425224529820414400,
        -130675192575258491054075335292867204759415831496580605784560285942757297145350957411983120,
        -27522888007880139213395756139271412847698403672696302002222904027198244288127228492800000,
        -103839977621621499560186629541516477495148656374892423136629516868002137395285479266732800,
        -93092534884793521793224038010500294718995762785615447830285844133529409544345287340208960,
        -4516276296625191856690195007805589904624249162224253336587330816473271619051558400000000,
        -18065105186500767426760780031222359618496996648897013346349323265893086476206233600000000,
        -15484375874143514937223525741047736815854568556197440011156562799336931265319628800000000,
    ],
    (0, 1, 1, 0): [
        -7767017555312752771189222899529223843733162465038961010506674373047335455448651941120000,
        -37966231914324043520964263821603781371026539768991126027799602858032783675683199311324800,
        -29059532122868608707622524387022335336506722549201990440121214253374494189976243516137972,
        -25782191777538111733916833638556288192617115981878788631060299630329851581091703046400000,
        -112242032220458716539635078075003166274561324800852813713745357893502211340319682126728000,
        -82740144386267369574223433734148968024972516656217310240389737349602263693725638142324800,
        -20258303595997318766068116988270118041826566287731188097257536556306424808332410752000000,
        -70320155155448573275640704240902395852968255640027453844581800966535128541788770901152000,
        -61795980813704019705958842187245078823781323500709506586878396900397472163233755538604800,
        -3225911640446565611921567862718278503303035115874466668990950583195194013608256000000000,
        -11613281905607636202917644305785802611890926417148080008367422099502698448989721600000000,
        -10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ],
    (0, 1, 1, 1): [
        -118134955659817220418363094929348814357584039246998289923197855375744468744925034240000,
        2268447864457492415019486346295430320493768641959051004201953126866044887613835832291200,
        -16925681858737193975540524655095288710640761005010991296086239049662269667984634409174512,
        5857317796267782740338014338180415091994491146987325135531203623760522229937994240000,
        -15037384399305746093473979438791752124832829481805592659052286669556553755766268996992000,
        -21155917530481078722939583944770112411969749686945413672339543924799127455183661862223896,
        0,
        14719207112413555046046090174501133752229676438345281784526982312169388470824248960000000,
        51404196772447885301843624931377223224802065136274416142542893958770119283091950196498432,
        0,
        5806640952803818101458822152892901305945463208574040004183711049751349224494860800000000,
        7742187937071757468611762870523868407927284278098720005578281399668465632659814400000000,
    ],
    (0, 2, 0, 0): [
        10254107564372498794253754010946053295392921071377037592434102968192769876027496170240000,
        36657961585896663503796003564798918045401434877449890561881615229241375865641803958502400,
        31432850040873847924767114472095443678352507950622925961492089340344004572635019790856768,
        25719355654628274094615087122617309732737212813012011733166791238850849326499284266240000,
        89382057666381627716564496553447640798617953830174945955273015517403294150806180706947200,
        83474487943027653505044106748171866410032805579727775381639007407769668573875896850577728,
        18583559738964017332427503152769300679476826338645664092435051537812684664272956044800000,
        64159929989752305500951296173068954762901783334467964782857713853187690525421662703804800,
        60724158956038491070732740280636620830203061347663526543707002276785485910266982659720960,
        3225911640446565611921567862718278503303035115874466668990950583195194013608256000000000,
        11613281905607636202917644305785802611890926417148080008367422099502698448989721600000000,
        10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ],
    (0, 2, 0, 1): [
        -54473318137091476618220036168657299198702725202650246943305600095411579989664266560000,
        -9567025676281546923801315440556044369383653596604411685066787436256538332979607382425600,
        -44782938362327296539864823698380172049346830863701812948761579642585681103276750479222976,
        11110283565948107238678882348651750569302717800606837811239323494656852607833419520000,
        -20367635918506586926384331480072737351025420511267246176903138530353773494218272036083200,
        -124131084740324155404626865643869212575442417327757418805185612368531456323340359368809984,
        0,
        -51274160041676421250392460926505059078344769304369508740010052088829219498616947980800000,
        -106392951538860474625871178395563023554136827063892543871792014452414609030844568320000000,
        0,
        -12344488544108857741619866354668612405972947710079625786672037565026942425407592960000000,
        -18170805618712504019074186750625625538468063839638137603473995002045532508148185600000000,
    ],
    (0, 2, 1, 0): [
        -80942277738724640177622612702255104345584863963918351445751159233887699547118139840000,
        -4846745869094952837198790905892774863715097111701742219773279070066328648015689825932800,
        -32656178834655232243370336443043091822473588063158104740979722027336418417513373440000000,
        5975699101855008838051755274855600748656522137726109661645586085394627837813809920000,
        -18311850145256720724495669581761647676630083597685128698253886835162577235808344320000000,
        -104839422285618055050694337974104311764549852729143794130422362698360660863369748480000000,
        0,
        -36865036693144770043046677524967056088308162488666738357029759387628867180187537523200000,
        -31712884834621250277780122664545588118569992473974020721599830773792545096097341440000000,
        0,
        -8043273023513436925724442537710907734902234222247003561350770120766683740596584960000000,
        -5161458624714504979074508580349245605284856185399146670385520933112310421773209600000000,
    ],
    (0, 3, 0, 0): [
        -12133955983067283338659425726385119988634866449720309977709468587240274158723658240000,
        7269772706928962195822269282194380177943663617741319686638556883635480646103334400000000,
        22459199518283023454217937468207406513788926044803845424599258418188059028458860800000000,
        -6430135876734310260152192768875899674381791646497580050875459244617212168993786880000,
        21225963163872126834575994092700806929508130995374565362640618427621101865711413760000000,
        38943954025722773337032813269491057010564912371230147969594363768377254271866777600000000,
        3897300392961874464860211997714469196408282233314503838203031018182658530996480000000,
        22774058121020170329888120260160947620675618950062270942344284765731442862969704960000000,
        17071894278773774182184890758913066927950841217007224534234782909649527196438227200000000,
        0,
        3571461921627445888746450666646536672064263454474055209414334804669686576325775360000000,
        587139771334024299370014957629416431174854890580921989239677559460331953030310400000000,
    ],
    (1, 1, 0, 0): [
        10893792752002167232377526461419243607415635709725890804928728954762032519526826240000000,
        38005908192288865433862903485819658111943090138373140850197004343300878020069397760000000,
        24684925172056536070289719170069932480593572770342168538856154247770434652501460480000000,
        27012125077289421161486700064664150954810638948494837350105003073535281335799909120000000,
        96419323627953103080945646083571929248757441570764805273983345988444240706292129280000000,
        68803554336971264215940638492164210968943666655800142903955417426129605387322653440000000,
        20319058050923558303961373743951667418362209806990080901951619640955759683881454080000000,
        70734492542126320512295606270014545733656600955662510185191604129442138515559162880000000,
        64968527391688902151883576702857406166800290860104685789109082070582924378443927040000000,
        3548502804491222173113724648990106353633338627461913335890045641514713414969081600000000,
        12903646561786262447686271450873114013212140463497866675963802332780776054433024000000000,
        10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ],
    (1, 1, 0, 1): [
        83540169776940455310491722689948096085565051247306119630558320029072697178192640000000,
        -12609628066174684068266888404330970781757923262112092533421341218582001353752377600000000,
        -61387829842838545212404888988320878291633192433414494677006306657469508128228016640000000,
        7772904709900814380985485809681333671242653724632823799193680674119354415614720000000,
        -40380608801227120596548092730452237702372342582081454762723781585208227554106900480000000,
        -277691083636916572767253791606912486331425908229350915606990118550643996239720807680000000,
        0,
        -86700634887403854926336617161676860339897515990654225425783048606246049985305978880000000,
        -151285298173613928304200034636351527242568830179092429071979196157003209042989469440000000,
        0,
        -20258725102004432042867446177870789000743060527691650681263169662465818405459847680000000,
        -18431817404342540083876212583521070095990416940826375291015652102657221205732183040000000,
    ],
    (1, 2, 0, 0): [
        111906076328820304001260115961329616539118563980316840358598605268649439214080000000,
        24143669737816173735438889681037214185480551924909369956584579712026365677096184320000000,
        93569361338542562234727431695638806082895222150686085137907897161754975840119751680000000,
        2948382541643000254400547136858704794938817675481408998019404069425029102558720000000,
        66903223585590878321916790879091707623023737804804392077708739671956060826113635840000000,
        262272006706658594950377471545813617011001596032174977031157437892274019952998872320000000,
        11691901178885623394580635993143407589224846699943511514609093054547975592989440000000,
        76345279363556544635847929271267961951129405773137628897391149071332137187960139520000000,
        78646627823258734187633843556012705515256379041392844719365729388681912905397694720000000,
        0,
        13381139387651498572094514766453386912256632725878391407942190229450420113560151040000000,
        6521150745656343640910002706035687028705429986780994802576770209936552478224604160000000,
    ],
}


def witness():
    x = Poly({(1, 0): 1})
    s = Poly({(0, 1): 1})
    n = 4+4*x

    def row(key, first, width):
        return Poly({(i//width, first+i%width): v
                     for i, v in enumerate(TABLE[key]) if v})

    V = row('V', 0, 5)
    T = row('T', 1, 1)
    assert all(u+v+e+f <= 3 for u, v, e, f in (k for k in TABLE if isinstance(k, tuple)))
    terms = [(key, row(key, 2, 3)*n**(3-key[0]-key[1]))
             for key in TABLE if isinstance(key, tuple)]
    base = n**3*(n+3)*V
    z = s*n**2*(n-1)*Poly({(u, 0): v for (u, w), v in V.items() if w == 0})
    t = n**2*T

    def B(i, j, a, b):
        val = base + z*(i+j-n*(a+b)) + t*((n+1)*(i+j)+2*n*(a+b))
        for (u, v, e, f), coef in terms:
            val += coef*(i**u*j**v*a**e*b**f + j**u*i**v*b**e*a**f)
        return val

    assert B(0, 0, 0, 0) == base
    A = n*B(1, 0, 0, 0)+B(0, 0, 1, 0)-(n+1)*base
    E = B(n, n, 1, 1)-base
    base.positive(True)
    A.positive(True)
    (2*A-E).positive()
    (E+2*s*base).positive()
    ((2*n+2)*s*base-E).positive()
    ((n+1)*s*base-A).positive(True)
    # n >= 10. Clear n in the improved denominator, then put
    # X = 3/2 + Y, so Y = (n-10)/4. Keep one common power of two.
    M = n*(n*n+20*n+82)+67
    test = M*(1+4*s)*(3+4*s)*A - 3*n*s*(n+1)*base
    top = max(i for i,j in test)
    shifted = Poly()
    for (i,j),coef in test.items():
        for k in range(i+1):
            inc = coef*comb(i,k)*3**(i-k)*2**(top-i+k)
            shifted[k,j] = shifted.get((k,j),0)+inc
    Poly({key:v for key,v in shifted.items() if v}).positive(True)

    def drift(i, j, a, b):
        w = B(i, j, a, b)
        m = i+j
        total = Poly()
        for I, J, u, v in ((i, j, a, b), (j, i, b, a)):
            total += (n-I)*((n+1)*m+2*n*u)*(B(I+1, J, u, v)-(1+s)*w)
            total += I*((n+1)*(2*n-m)+2*n*(1-u))*((1+s)*B(I-1, J, u, v)-w)
            if not u:
                total += ((n+1)*I+2*n*v)*(B(I, J, 1, v)-(1+s)*w)
            else:
                total += ((n+1)*(n-I)+2*n*(1-v))*((1+s)*B(I, J, 0, v)-w)
        return total

    def controls(seq):
        # 24 times each hypergeometric control. Check degree in this variable.
        vals = []
        factor = Poly(1)
        for j in range(5):
            vals.append(seq[0]*factor*factorial(4-j))
            seq = [v-u for u, v in zip(seq, seq[1:])]
            factor *= n-j
        assert seq == [Poly()]
        return [sum(comb(i, j)*vals[j] for j in range(i+1)) for i in range(5)]

    for a in range(2):
        for b in range(2):
            rows = [controls([drift(i, j, a, b) for j in range(6)])
                    for i in range(6)]
            for col in zip(*rows):
                for p in controls(col):
                    p.positive()
    return B


def orbit(i, j, a, b):
    return min((i, j, a, b), (j, i, b, a))


def chain(n):
    # The first m rows are transient, then a source row. Sinks m+1, m+2.
    states = sorted({orbit(i, j, a, b)
                     for i in range(n+1) for j in range(n+1)
                     for a in range(2) for b in range(2)}, key=lambda z: (-sum(z), z))
    full, *states, empty = states
    assert full == (n, n, 1, 1) and empty == (0, 0, 0, 0)
    m = len(states)
    assert m == (n+1)*(2*n+3)-2
    index = {z: i for i, z in enumerate(states)}
    index[empty], index[full] = m+1, m+2
    rows = []
    for i, j, a, b in states:
        row = {}
        for u, v, c, e in ((i, j, a, b), (j, i, b, a)):
            for z, w in (
                ((u+1, v, c, e), (n-u)*((n+1)*(u+v)+2*n*c)),
                ((u-1, v, c, e), u*((n+1)*(2*n-u-v)+2*n*(1-c))),
                ((u, v, 1, e), (1-c)*((n+1)*u+2*n*e)),
                ((u, v, 0, e), c*((n+1)*(n-u)+2*n*(1-e)))):
                if w:
                    k = index[orbit(*z)]
                    row[k] = row.get(k, 0)+w
        assert min(row.values()) > 0
        h = len(rows)
        assert min(row) < h or m+2 in row
        assert any(h < k <= m+1 for k in row)
        rows.append(row)
    rows.append({index[orbit(1, 0, 0, 0)]: n, index[orbit(0, 0, 1, 0)]: 1})
    return states, rows


def propose(low, high):
    # Untrusted scalar Krylov recurrence. Only the subsequent identities matter.
    p = 2**2203-1
    m = len(low)
    inv = [pow(d, -1, p) for d, _ in low]
    scale = 1
    for d, _ in low:
        scale *= d
    rng = Random(m)
    v = [rng.randrange(1, 1000000) for _ in low]
    obs = [rng.randrange(1, 1000000) for _ in low]
    seq = []
    for _ in range(2*m+2):
        seq.append(sum(a*b for a, b in zip(obs, v)) % p)
        w = [sum(c*v[j] for j, c in links)-d*v[i]
             for i, (d, links) in enumerate(high)]
        for i in range(m-1, -1, -1):
            w[i] = inv[i]*(w[i]+sum(c*w[j] for j, c in low[i][1])) % p
        v = w
    C, prev = [1], [1]
    length, age, last = 0, 1, 1
    for k in range(len(seq)):
        err = sum(v*seq[k-i] for i, v in enumerate(C)) % p
        if err:
            old = C[:]
            delta = err*pow(last, -1, p) % p
            C += [0]*(len(prev)+age-len(C))
            for j, v in enumerate(prev):
                C[age+j] = (C[age+j]-delta*v) % p
            if 2*length <= k:
                prev, last, length, age = old, err, k+1-length, 0
        age += 1
    return [(v*scale) % p for v in C]


def translate(a):
    b = []
    for v in reversed(a):
        b = [v]+b
        for i in range(len(b)-1):
            b[i] += b[i+1]
    return b


def exact(rows):
    m = len(rows)-1
    low, high, rhs = [], [], []
    for i, row in enumerate(rows[:-1]):
        g = gcd(*row.values())
        dw = [(j, v//g) for j, v in row.items() if i < j <= m+1]
        up = [(j, v//g) for j, v in row.items() if j < i or j == m+2]
        low.append((sum(v for j, v in dw), [(j, v) for j, v in dw if j < m]))
        high.append((sum(v for j, v in up), [(j, v) for j, v in up if j < m]))
        rhs.append(row.get(m+2, 0)//g)
    Q = propose(low, high)
    f = [0]*m
    P = [0]
    for q in Q:
        nxt = [q*rhs[i]-d*f[i]+sum(c*f[j] for j, c in links)
               for i, (d, links) in enumerate(high)]
        for i in range(m-1, -1, -1):
            d, links = low[i]
            nxt[i], rem = divmod(nxt[i]+sum(c*nxt[j] for j, c in links), d)
            assert rem == 0
        f = nxt
        P.append(sum(v*f[j] for j, v in rows[m].items()))
    assert not any(f) and P[-1] == 0
    P.pop()
    return translate(P), translate([sum(rows[m].values())*v for v in Q])


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            out[i+j] += v*w
    return out


def sub(a, b):
    out = [0]*max(len(a), len(b))
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] -= v
    return out


def expanded(n, rows):
    N = 2*n+2
    P, Q = exact(rows)
    S = [comb(N, i+1) for i in range(N)]
    G = sub(mul(Q, [comb(N-1, i) for i in range(N)]), mul(S, P))
    assert min(Q) > 0 and min(G) == G[0] == 0 and G[1] > 0
    # Check the quantitative bound too. J = (S-N)*r^N/(s*S^2).
    left = mul(mul(G, S), [3, 16, 16])
    right = [3*x for x in mul(mul(Q, [comb(N-1, i) for i in range(N)]), [0]+S[1:])]
    # Match the two linear terms. No smaller constant can work near 1.
    K = Fraction(right[1], left[1])
    expected = (195, Fraction(791,6), 128, Fraction(275,2), Fraction(11479,75),
                Fraction(345,2), Fraction(9554,49), Fraction(2641,12))
    assert K == expected[n-2] and 0 < K <= (n+12)**2-1
    diff = sub([K.numerator*x for x in left], [K.denominator*x for x in right])
    assert min(diff) == diff[0] == diff[1] == 0 and diff[2] > 0
    print("sharp K", N, str(K), file=sys.stderr, flush=True)
    return P, Q


def solve(matrix):
    # Bareiss elimination on an augmented integer matrix.
    m = len(matrix)
    last = 1
    for k, row in enumerate(matrix):
        pivot = row[k]
        assert pivot > 0
        for v in matrix[k+1:]:
            a = v[k]
            for j in range(k+1, m+1):
                v[j], rem = divmod(pivot*v[j]-a*row[j], last)
                assert not rem
        last = pivot
    x = [Fraction(0)]*m
    for i in range(m-1, -1, -1):
        row = matrix[i]
        x[i] = (Fraction(row[-1])-sum(row[j]*x[j] for j in range(i+1, m)))/row[i]
    return x


def evaluate(poly, t):
    ans = 0
    for c in reversed(poly):
        ans = ans*t+c
    return ans


def labeled(n, states, rows, P, Q):
    N = 2*n+2
    full = (1 << N)-1
    adj = [set() for _ in range(N)]
    for u in range(N):
        for v in range(u):
            if u < 2*n or v == 2*n or v//n == u-2*n:
                adj[u].add(v)
                adj[v].add(u)
    assert list(map(len, adj)) == [2*n]*(2*n)+[n+1]*2
    m = len(states)
    ids = {z: i for i, z in enumerate(states)}
    ids[(0, 0, 0, 0)], ids[(n, n, 1, 1)] = m+1, m+2
    group = []
    for mask in range(full+1):
        x = bin(mask & ((1 << n)-1)).count("1")
        y = bin((mask >> n) & ((1 << n)-1)).count("1")
        group.append(ids[orbit(x, y, (mask >> (2*n)) & 1, mask >> (2*n+1))])
    raw, merged = [], [None]*m
    for mask in range(full+1):
        line = {}
        for u in range(N):
            w, rem = divmod(2*n*(n+1), len(adj[u]))
            assert not rem
            for v in adj[u]:
                if ((mask >> v) ^ (mask >> u)) & 1:
                    target = group[mask ^ (1 << v)]
                    key = (target, (mask >> u) & 1)
                    line[key] = line.get(key, 0)+w
        if not line:
            assert mask in (0, full)
            continue
        i = group[mask]
        assert line == {(j, int(j < i or j == m+2)): w for j, w in rows[i].items()}
        if merged[i] is None:
            merged[i] = line
        assert merged[i] == line
        raw.append((i, line))
    assert len(raw) == full-1
    rng = Random(7129+N)
    for z in rng.sample(range(1, 100), 3):
        r = Fraction(101+z, 101)
        u, d = r.numerator, r.denominator
        matrix = [[0]*(m+1) for _ in range(m)]
        for i, line in enumerate(merged):
            for (j, up), w in line.items():
                v = w*(u if up else d)
                matrix[i][i] += v
                if j < m:
                    matrix[i][j] -= v
                elif j == m+2:
                    matrix[i][-1] += v
        x = solve(matrix)+[None, Fraction(0), Fraction(1)]
        from math import lcm
        scale = lcm(*(v.denominator for v in x if v is not None))
        y = [int(v*scale) if v is not None else None for v in x]
        for i, line in raw:
            assert sum(w*(u if up else d)*(y[j]-y[i])
                       for (j, up), w in line.items()) == 0
        phi = sum(x[group[1 << j]] for j in range(N))/N
        assert phi*evaluate(Q, r-1) == evaluate(P, r-1)


def specialize(n, B):
    # Specialize X exactly, using one positive scale for all states.
    grid = {(i, j, a, b): B(i, j, a, b)
            for a in range(2) for b in range(2)
            for i in range(4) for j in range(4)}
    deg = max(u for p in grid.values() for u, v in p)
    factors = [(n-4)**u*4**(deg-u) for u in range(deg+1)]
    tab = {}
    for z, poly in grid.items():
        coeff = [0]*5
        for (u, v), w in poly.items():
            coeff[v] += w*factors[u]
        tab[z] = coeff

    def extend(z, step):
        i, j, a, b = z
        u, v = step
        seq = [tab[i-t*u, j-t*v, a, b] for t in range(1, 5)]
        tab[z] = [4*w-6*x+4*y-z0 for w, x, y, z0 in zip(*seq)]

    for a in range(2):
        for b in range(2):
            for i in range(4):
                for j in range(4, n+1):
                    extend((i, j, a, b), (0, 1))
            for i in range(4, n+1):
                for j in range(n+1):
                    extend((i, j, a, b), (1, 0))
    return tab


def residual(n, states, rows, B):
    # Direct per-state integration of the witness into the elimination circuit.
    tab = specialize(n, B)
    m = len(states)
    base, full = tab[0, 0, 0, 0], tab[n, n, 1, 1]
    vals = [tab[z] for z in states]+[None, base, full]
    out = []
    for i, row in enumerate(rows[:-1]):
        w = vals[i]
        f = [0]*6
        for j, c in row.items():
            v = vals[j]
            up = j < i or j == m+2
            for k in range(5):
                f[k] += c*(v[k]-w[k])
                f[k+1] += c*(-w[k] if up else v[k])
        assert min(f) >= 0
        out.append(f)
    A = [n*x+y-(n+1)*w for x, y, w in zip(tab[1, 0, 0, 0], tab[0, 0, 1, 0], base)]
    E = sub(full, base)
    N = 2*n+2
    S = [comb(N, i+1) for i in range(N)]
    T = sub(mul([0]+S, base), E)
    C = sub(mul(S, A), [(n+1)*v for v in E])
    assert min(base) > 0 and min(T) == T[0] == 0 and min(C) == C[0] == 0
    assert T[1] > 0 and C[2] > 0
    return out, T, C


def gates(states, rows):
    # One polynomial matrix update per pivot, with its affected rows in a bitset.
    # Work in the Boolean semiring to construct the exact supports.
    m = len(states)
    layers = list(map(sum, states))+[0]
    first = {k: i for i, k in reversed(list(enumerate(layers)))}
    width = max(first.get(k-1, m+1)-i for k, i in first.items())
    period = 4*width+1
    bits = [1 << (i % period) for i in range(m+1)]
    bits.extend([1 << period, 2 << period])
    live = [sum(bits[j] for j in row) for row in rows]
    plan = []
    for p, k in enumerate(layers[:-1]):
        end = first.get(k-2, m+1)
        bit = bits[p]
        pivot = live[p]
        assert pivot and not (pivot & bit)
        mask = 0
        for i in range(p+1, end):
            if live[i] & bit:
                live[i] = ((live[i] ^ bit) | pivot) & ~bits[i]
                mask |= 1 << (i-p-1)
        plan.append(mask)
    assert live[m] == bits[m+1] | bits[m+2]
    return plan


def circuit_at(rows, plan, r):
    # Evaluate the same row gates at integer fitness, cancelling common factors.
    m = len(plan)
    work = [{j: w*(r if i < m and (j < i or j == m+2) else 1)
             for j, w in row.items()} for i, row in enumerate(rows)]
    for p, mask in enumerate(plan):
        pivot = work[p]
        total = sum(pivot.values())
        assert total > 0
        for i in range(p+1, m+1):
            row = work[i]
            assert (p in row) == bool(mask & (1 << (i-p-1)))
            if p in row:
                v = row.pop(p)
                nxt = {j: total*c for j, c in row.items()}
                for j, c in pivot.items():
                    if j != i:
                        nxt[j] = nxt.get(j, 0)+v*c
                g = gcd(*nxt.values())
                work[i] = {j: c//g for j, c in nxt.items()}
    return Fraction(work[m][m+2], sum(work[m].values()))


GATE_MAX_N = 64


def check(n, B, emit=False):
    states, rows = chain(n)
    N = 2*n+2
    if N > 20 and n <= GATE_MAX_N:
        # Structural replay of the banded elimination at this order: each pivot
        # row is live and diagonal-free, and the source row reduces to base/full.
        # (Cost is negligible here; above n = 64 the plan is not consumed by
        # anything in this program, so it is not built.)
        gates(states, rows)
    if N <= 20:
        plan = gates(states, rows)
        P, Q = expanded(n, rows)
        assert circuit_at(rows, plan, 2)*evaluate(Q, 1) == evaluate(P, 1)
        if N <= 14:
            labeled(n, states, rows, P, Q)
        if emit:
            return dict(N=N, numerator=P, denominator=Q)
    if n >= 4:
        F, T, C = residual(n, states, rows, B)
        if emit:
            if N > 20:
                plan = gates(states, rows)
            return dict(N=N, states=states, rows=rows, masks=plan, F=F, T=T, C=C)


def main():
    B = witness()
    if len(sys.argv) == 3 and sys.argv[1] == '--function':
        N = int(sys.argv[2])
        assert 6 <= N <= END and N % 2 == 0
        print(json.dumps(check(N//2-1, B, True)))
        return
    pass
    for N in range(6, END+1, 2):
        check(N//2-1, B)
    print("Peak RSS (KiB on Linux)", getrusage(RUSAGE_SELF).ru_maxrss)
    print(json.dumps({"interval": [str(N), str(N)]}))


if __name__ == '__main__':
    main()
