"""Independent certified computation for planar-mass-action-hilbert-number.

Builds on PR #109 (sobrien032-1, sha 19595f3e1e8cef6c4ce7eae31d108a99a6f7bca3):
the same explicit 30-rate weakly reversible trimolecular two-species network is
re-certified here with an independent program.  The witness is a mass-action ODE
on R^2_{>0} with a focus at (1,1); after the shift u=x-1, v=y-1 and the complex
coordinate z=u+i v, the field is V = V_1+V_2+V_3 with V_1 the linearisation
(t, t+i).  A Poincare-Lyapunov energy H = sum_{d=2}^{22} H_d is built degree by
degree from the homological equation and rounded to a fixed rational grid, so
that the full Lie derivative D_V H equals the factored radial target
P(s) = C s^2 prod_{j=1}^{9}(s^2-j^2), s=r/eps, eps=10^-8, up to an exact,
bounded coefficient error.  Nine disjoint radial bands s in [j-1/1000, j+1/1000]
each carry one simple zero of the one-turn displacement, hence nine distinct
hyperbolic limit cycles.  Every quantity is an exact Fraction; the program is
pure Python standard library and prints {"interval": ["9","9"]} last.
"""
import json
from fractions import Fraction as Q
from math import lcm

# --------------------------------------------------------------------------
# The witness: 15 reversible pairs over 10 complexes, each rate an exact
# decimal string.  Copied verbatim from PR #109 (the witness is cited, not
# re-derived); every rate is positive and the network is strongly connected.
# --------------------------------------------------------------------------
PAIRS = (
    ((0, 0), (1, 0),
     "0.043826334996231021045230948178992329298441526019475112258638269774078227704329123287286935623759568114118042241994969250459962030807055321386005862811479254185463913188",
     "2.42583685514931897524709041484804136135311508474852376755103239700872585522703449647263870049884071982940292155009741056660095504360625451672028556014736621031874997837586932211875366080512"),
    ((1, 0), (2, 0),
     "1.57416314485068102475290958515195863864688491525147623244896760299127414477296550352736129950115928017059707844990258943339904495639374548327971443985263378968125002162413067788124633919488",
     "0.54026989473978063235423797408454610652490732769832309149672086452586208105860782781007381366612479074382351799376793523743739276750318561204795070193708659121694966097838067788124633919488"),
    ((2, 0), (3, 0),
     "3.45973010526021936764576202591545389347509267230167690850327913547413791894139217218992618633387520925617648200623206476256260723249681438795204929806291340878305033902161932211875366080512",
     "0.37"),
    ((0, 1), (1, 1),
     "0.04",
     "2.255696350520462674118890153668578240955000654882162176418992309612057433576048218067181230804400458567950774563029804216888799771379059199739449925872919211906267829564"),
    ((1, 1), (2, 1),
     "1.744303649479537325881109846331421759044999345117837823581007690387942566423951781932818769195599541432049225436970195783111200228620940800260550074127080788093732170436",
     "0.210930841903055479988234001166867223501860484662170838301883181254480816047344937219376323616328535138305507115868299378617808562411496462913322081540735564475254673325"),
    ((0, 2), (1, 2),
     "0.083800906129069450798925070361437152476951726096640269259641126988507767064462707783204084065134673598806144588000213423676319159768341691388746031910870582733641757637",
     "0.1093668087853833785573283035012021543810928913003537967671000913894408284606822609288593422542835983605411073451893571462792580846683403747932931847053654914012301875695"),
    ((0, 0), (0, 1),
     "0.153863205388580951264418290380302447768270636110010459834789329790377355882725432867673127484196808209819169083615201645109088404165743570828752983276344577867977070013",
     "2.50315143422660782078333890296024490868513317590137950562855162842556197756845132973848977070590427406007437384342114152277434903516293576045473037607607468090098106058425"),
    ((0, 1), (0, 2),
     "1.49684856577339217921666109703975509131486682409862049437144837157443802243154867026151022929409572593992562615657885847722565096483706423954526962392392531909901893941575",
     "1.06279342737049303793820245217061227102488385801428427882941362740535199016285599535210969793691809271673285961616956058399435009540576209396383289837574678112636084666075"),
    ((0, 2), (0, 3),
     "2.93720657262950696206179754782938772897511614198571572117058637259464800983714400464789030206308190728326714038383043941600564990459423790603616710162425321887363915333925",
     "0.352002196605351930350435549161844230177165445115786132034346306451821209400808143815865484452352968133386939213701449337818373993433109059598103771914863904348208992342"),
    ((1, 0), (1, 1),
     "0.06",
     "2.76169851225916274739174717747935158325725574434797239966566711042909008852432949447242045187756857147784714632241095883812058444051698174136983582438662072387364263719025"),
    ((1, 1), (1, 2),
     "1.23830148774083725260825282252064841674274425565202760033433288957090991147567050552757954812243142852215285367758904116187941555948301825863016417561337927612635736280975",
     "0.1093668087853833785573283035012021543810928913003537967671000913894408284606822609288593422542835983605411073451893571462792580846683403747932931847053654914012301875695"),
    ((2, 0), (2, 1),
     "0.08",
     "0.210930841903055479988234001166867223501860484662170838301883181254480816047344937219376323616328535138305507115868299378617808562411496462913322081540735564475254673325"),
    ((3, 0), (2, 1),
     "0.2282085057032732777724302202645465892997751164402134242340668915855275458680103747708176310806926038642821380739159578599186813635084322611198696655200260226996749362",
     "1.36"),
    ((2, 1), (1, 2),
     "2.64",
     "2.205"),
    ((1, 2), (0, 3),
     "1.795",
     "0.064485116085536227914273591594517903073381374944640748718261909760153935330626826548349767201142433932558993918768731752533761984989870743067105412958521268540989064106"),
)

ENERGY_DEGREE = 22
EPSILON = Q(1, 10**8)
C = Q("-0.0001325511758276472976615659980867773673380473")
HALF_WIDTH = Q(1, 1000)
COLLAR = Q(1, 10000)
GRID = 10**240  # my rounding grid for the energy coefficients (finer than #109's 10^224)


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


# Complex helpers over exact Fractions: a complex number is a (re, im) pair.
def cadd(z, w):
    return z[0] + w[0], z[1] + w[1]


def csub(z, w):
    return z[0] - w[0], z[1] - w[1]


def cmul(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def cscale(z, s):
    return z[0] * s, z[1] * s


ZERO = (Q(0), Q(0))


# --------------------------------------------------------------------------
# Step 1.  Build the vector field in the shifted complex coordinate.
# --------------------------------------------------------------------------
def build_field():
    """Return (t, den, field) with field[d][k] the (re,im) coefficient of
    z^k zbar^(d-k) in V = dz/dt at z=(x-1)+i(y-1), and den the common
    denominator of every entry."""
    edges = {}
    for source, target, fwd, rev in PAIRS:
        for node in (source, target):
            require(len(node) == 2 and all(type(i) is int and i >= 0 for i in node)
                    and sum(node) <= 3, "Complex outside the trimolecular simplex")
        require(source != target and (source, target) not in edges
                and (target, source) not in edges, "Duplicate edge or self-loop")
        edges[source, target] = Q(fwd)
        edges[target, source] = Q(rev)

    nodes = {source for source, _ in edges}
    require(len(nodes) == 10 and len(edges) == 30 and min(edges.values()) > 0,
            "Network size or positive rate check failed")
    # Strong connectivity by BFS from each node.
    for start in nodes:
        reached = {start}
        for _ in range(len(nodes) - 1):
            reached |= {b for a, b in edges if a in reached}
        require(reached == nodes, "Graph is not strongly connected")

    # Raw (x,y) coefficients: monomial x^a y^b carries the net displacement.
    raw = {node: ZERO for node in nodes}
    for ((a, b), (p, q)), rate in edges.items():
        raw[a, b] = cadd(raw[a, b], cscale(((p - a), (q - b)), rate))

    # Substitute x = 1 + (z+zbar)/2 and y = 1 - i(z-zbar)/2 by expanding each
    # monomial x^a y^b as a polynomial in z, zbar and collecting.
    # x and y as polynomials in (z,zbar): coeff dict keyed by (k,l).
    xpoly = {(0, 0): (Q(1), Q(0)), (1, 0): (Q(1) / 2, Q(0)), (0, 1): (Q(1) / 2, Q(0))}
    ypoly = {(0, 0): (Q(1), Q(0)),
             (1, 0): (Q(0), -Q(1) / 2),
             (0, 1): (Q(0), Q(1) / 2)}

    def pmul(p, q):
        out = {}
        for (k1, l1), c1 in p.items():
            for (k2, l2), c2 in q.items():
                key = (k1 + k2, l1 + l2)
                out[key] = cadd(out.get(key, ZERO), cmul(c1, c2))
        return out

    def ppow(p, n):
        out = {(0, 0): (Q(1), Q(0))}
        for _ in range(n):
            out = pmul(out, p)
        return out

    field = [[ZERO] * (d + 1) for d in range(4)]
    for (a, b), coeff in raw.items():
        if coeff == ZERO:
            continue
        mono = pmul(ppow(xpoly, a), ppow(ypoly, b))
        for (k, l), coeff_z in mono.items():
            d = k + l
            field[d][k] = cadd(field[d][k], cmul(coeff_z, coeff))

    require(field[0] == [ZERO], "The proposed equilibrium has a nonzero field")
    t = field[1][0][0]
    require(field[1] == [(t, Q(0)), (t, Q(1))], "Unexpected linearisation")
    # Common denominator: lcm of every entry's denominator (a valid, small one).
    den = 1
    for row in field:
        for re, im in row:
            den = lcm(den, re.denominator, im.denominator)
    numerators = [[(re * den, im * den) for re, im in row] for row in field]
    return t, den, numerators


# --------------------------------------------------------------------------
# Step 2.  Poincare-Lyapunov energy built from the homological equation.
# --------------------------------------------------------------------------
def lie_row(h, v):
    """Differentiate a homogeneous energy row along v (both z and zbar)."""
    n, m = len(h) - 1, len(v) - 1
    real = [Q(0)] * (n + m)
    imag = [Q(0)] * (n + m)
    for k, (a, b) in enumerate(h):
        for j, (c, d) in enumerate(v):
            if k:
                idx = k - 1 + j
                real[idx] += k * (a * c - b * d)
                imag[idx] += k * (a * d + b * c)
            if n - k:
                idx = k + m - j
                real[idx] += (n - k) * (a * c + b * d)
                imag[idx] += (n - k) * (b * c - a * d)
    return list(zip(real, imag))


def add_row(dest, terms):
    require(len(dest) == len(terms), "Inconsistent homogeneous degrees")
    for j, (x, y) in enumerate(terms):
        a, b = dest[j]
        dest[j] = a + x, b + y


def build_energy(t, field_den, field):
    side = round(t * GRID / 4)
    energy = {2: [(Q(0), -side), (GRID // 2, Q(0)), (Q(0), side)]}
    for degree in range(3, ENERGY_DEGREE + 1):
        row = lie_row(energy[degree - 1], field[2])
        if degree >= 4:
            add_row(row, lie_row(energy[degree - 2], field[3]))
        terms = []
        for k, (re, im) in enumerate(row):
            frequency = 2 * k - degree
            if frequency:
                den = field_den * frequency
                terms.append((round(Q(-im, den)), round(Q(re, den))))
            else:
                terms.append((Q(0), Q(0)))
        energy[degree] = terms
    for row in energy.values():
        require(row == [(a, -b) for a, b in reversed(row)],
                "Energy polynomial is not real")
    return energy


# --------------------------------------------------------------------------
# Step 3.  Target and coefficient errors.
# --------------------------------------------------------------------------
def target_coefficients():
    coefficients = [Q(0), C]
    for j in range(1, 10):
        out = [Q(0)] * (len(coefficients) + 1)
        for i, a in enumerate(coefficients):
            out[i] -= j * j * a
            out[i + 1] += a
        coefficients = out
    return coefficients


def coefficient_errors(energy, field_den, field):
    derivative = {d: [ZERO] * (d + 1) for d in range(2, ENERGY_DEGREE + 3)}
    for n, row in energy.items():
        for m in (1, 2, 3):
            add_row(derivative[n + m - 1], lie_row(row, field[m]))
    target = target_coefficients()
    errors = {}
    for degree, row in derivative.items():
        factor = EPSILON ** (degree - 20) / (GRID * field_den)
        radial = target[degree // 2] if degree % 2 == 0 and degree <= 20 else Q(0)
        error = Q(0)
        for k, (a, b) in enumerate(row):
            real = a * factor
            if 2 * k == degree:
                real -= radial
            error += abs(real) + abs(b) * factor
        errors[degree] = error
    return errors


# --------------------------------------------------------------------------
# Step 4.  Geometric bounds and the per-band sign argument.
# --------------------------------------------------------------------------
def norm(row):
    return sum(abs(a) + abs(b) for a, b in row)


def geometric_bounds(energy, field_den, field):
    rmax = 10 * EPSILON
    require(0 < rmax < 1, "The disk must lie inside the positive quadrant")
    quad = energy[2].copy()
    a, b = quad[1]
    quad[1] = a - GRID // 2, b
    slope_error = Q(2 * norm(quad), GRID)
    for d in range(3, ENERGY_DEGREE + 1):
        slope_error += Q(d * norm(energy[d]), GRID) * rmax ** (d - 2)
    require(slope_error < 1, "Radial monotonicity of H is inconclusive")

    lin = field[1].copy()
    a, b = lin[1]
    lin[1] = a, b - field_den
    speed_error = Q(norm(lin), field_den)
    speed_derivative = Q(0)
    for d in (2, 3):
        size = Q(norm(field[d]), field_den)
        speed_error += size * rmax ** (d - 1)
        speed_derivative += (d - 1) * size * EPSILON * rmax ** (d - 2)
    require(speed_error < 1, "Strictly positive angular speed needed")
    travel = 70 * speed_error / (1 - speed_error)
    require(travel < COLLAR, "Travel in one turn exceeds a sign collar")
    return slope_error, speed_error, speed_derivative, travel


def check_bands(errors, speed_error, speed_derivative):
    margins = []
    for j in range(1, 10):
        inner, outer = j - HALF_WIDTH, j + HALF_WIDTH
        lo, hi = inner - COLLAR, outer + COLLAR
        require(0 < lo < hi < 10 and 2 * (HALF_WIDTH + COLLAR) < 1, "Invalid radial band")

        lower = abs(C) * lo ** 2
        upper = abs(C) * hi ** 2
        log_slope = 2 / lo
        bsign = 1 if C > 0 else -1
        for k in range(1, 10):
            if k == j:
                continue
            a, b = lo ** 2 - k * k, hi ** 2 - k * k
            require(a * b > 0, "Overlap with another target zero")
            small = min(abs(a), abs(b))
            lower *= small
            upper *= max(abs(a), abs(b))
            log_slope += 2 * hi / small
            if b < 0:
                bsign = -bsign

        drift_error = sum(e * hi ** d for d, e in errors.items())
        slope_error = sum(d * e * hi ** (d - 1) for d, e in errors.items())
        gap = min(j * j - (inner + COLLAR) ** 2, (outer - COLLAR) ** 2 - j * j)
        require(gap > 0 and lower * gap > drift_error,
                "Endpoint displacement sign inconclusive")

        far = max(j * j - lo ** 2, hi ** 2 - j * j)
        derivative_min = lower * (2 * lo - far * log_slope)
        require(derivative_min > slope_error, "Radial drift derivative sign inconclusive")
        angular = (far * upper + drift_error) * speed_derivative / (1 - speed_error)
        require(derivative_min > slope_error + angular, "Hyperbolicity inconclusive")
        margins.append((bsign, drift_error / (lower * gap),
                        (slope_error + angular) / derivative_min))
    return margins


def certify():
    t, field_den, field = build_field()
    energy = build_energy(t, field_den, field)
    errors = coefficient_errors(energy, field_den, field)
    _, speed_error, speed_derivative, _ = geometric_bounds(energy, field_den, field)
    return check_bands(errors, speed_error, speed_derivative)


if __name__ == "__main__":
    margins = certify()
    count = str(len(margins))
    print(json.dumps({"interval": [count, count]}))
