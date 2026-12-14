"""An exact Poincare-map certificate for the 30 rational rates in PAIRS."""
from fractions import Fraction as Q
from math import lcm
import json


# Each row gives two complexes and their forward and reverse rate constants.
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


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c - b*d, a*d + b*c


def translated_vector():
    """Build dz/dt at z=(x-1)+i(y-1), indexing each degree by the power of z."""
    edges = {}
    for source, target, forward, reverse in PAIRS:
        for node in (source, target):
            require(len(node) == 2 and all(type(i) is int and i >= 0 for i in node)
                    and sum(node) <= 3, "Complex outside the trimolecular simplex")
        require(source != target and (source, target) not in edges and (target, source) not in edges,
                "Duplicate edge or self-loop")
        edges[source, target] = Q(forward)
        edges[target, source] = Q(reverse)
    nodes = {source for source, target in edges}
    require(len(nodes) == 10 and len(edges) == 30 and min(edges.values()) > 0,
            "Network size or positive rate check failed")
    for start in nodes:
        reached = {start}
        for _ in range(len(nodes) - 1):
            reached |= {b for a, b in edges if a in reached}
        require(reached == nodes, "Graph is not strongly connected")

    # The raw coefficient of x^a y^b is the net vector from its source complex.
    raw = {node: (Q(0), Q(0)) for node in nodes}
    for ((a, b), (p, q)), rate in edges.items():
        real, imag = raw[a, b]
        raw[a, b] = real + (p-a)*rate, imag + (q-b)*rate

    # Substitute x=1+(z+bar z)/2 and y=1+(-iz+i bar z)/2 one factor at a time.
    field = [[(Q(0), Q(0)) for _ in range(d+1)] for d in range(4)]
    for (a, b), raw_coefficient in raw.items():
        expansion = {(0, 0): raw_coefficient}
        for phase in [(1, 0)]*a + [(0, -1)]*b:
            extended = expansion.copy()
            conjugate = phase[0], -phase[1]
            for (k, ell), coefficient in expansion.items():
                for index, unit in (((k+1, ell), phase), ((k, ell+1), conjugate)):
                    x, y = multiply(coefficient, unit)
                    real, imag = extended.get(index, (Q(0), Q(0)))
                    extended[index] = real + x/2, imag + y/2
            expansion = extended
        for (k, ell), (x, y) in expansion.items():
            real, imag = field[k+ell][k]
            field[k+ell][k] = real+x, imag+y

    require(field[0] == [(0, 0)], "The proposed equilibrium has a nonzero field")
    t = field[1][0][0]
    require(field[1] == [(t, 0), (t, 1)], "Unexpected linearization")
    den = lcm(*(q.denominator for row in field for pair in row for q in pair))
    numerators = [[(int(x*den), int(y*den)) for x, y in row] for row in field]
    return t, den, numerators


def lie_row(h, v):
    """Differentiate a homogeneous energy row along v, using both z and bar z."""
    n, m = len(h) - 1, len(v) - 1
    real, imag = [0]*(n+m), [0]*(n+m)
    for k, (a, b) in enumerate(h):
        for j, (c, d) in enumerate(v):
            if k:
                index = k - 1 + j
                real[index] += k*(a*c - b*d)
                imag[index] += k*(a*d + b*c)
            if n-k:
                index = k + m - j
                real[index] += (n-k)*(a*c + b*d)
                imag[index] += (n-k)*(b*c - a*d)
    return list(zip(real, imag))


def add_row(dest, terms):
    require(len(dest) == len(terms), "Inconsistent homogeneous degrees")
    for j, (x, y) in enumerate(terms):
        a, b = dest[j]
        dest[j] = a+x, b+y


def energy_polynomial(t, field_den, field):
    """Choose a rational test polynomial. Its full derivative is checked separately."""
    scale = 10**80 * EPSILON.denominator**18
    side = round(t*scale / 4)
    energy = {2: [(0, -side), (scale//2, 0), (0, side)]}
    for degree in range(3, ENERGY_DEGREE + 1):
        row = lie_row(energy[degree-1], field[2])
        if degree >= 4:
            add_row(row, lie_row(energy[degree-2], field[3]))
        terms = []
        for k, (real, imag) in enumerate(row):
            frequency = 2*k - degree
            if frequency:
                den = field_den * frequency
                terms.append((round(Q(-imag, den)), round(Q(real, den))))
            else:
                terms.append((0, 0))
        energy[degree] = terms
    for row in energy.values():
        require(row == [(a, -b) for a, b in reversed(row)], "Energy polynomial is not real")
    return scale, energy


def target_coefficients():
    """Coefficients of C*s^2*product(s^2-j^2), indexed by the power of s^2."""
    coefficients = [Q(0), C]
    for j in range(1, 10):
        out = [Q(0)] * (len(coefficients) + 1)
        for i, a in enumerate(coefficients):
            out[i] -= j*j*a
            out[i+1] += a
        coefficients = out
    return coefficients


def coefficient_errors(energy, scale, field, field_den):
    # Use the full perturbed vector field, through the highest degree in DH[V].
    derivative = {d: [(0, 0)]*(d+1) for d in range(2, ENERGY_DEGREE + 3)}
    for n, row in energy.items():
        for m in (1, 2, 3):
            add_row(derivative[n+m-1], lie_row(row, field[m]))
    target = target_coefficients()
    errors = {}
    for degree, row in derivative.items():
        factor = EPSILON**(degree-20) / (scale*field_den)
        radial = target[degree//2] if degree % 2 == 0 and degree <= 20 else Q(0)
        error = Q(0)
        for k, (a, b) in enumerate(row):
            real = a*factor
            if 2*k == degree:
                real -= radial
            error += abs(real) + abs(b)*factor
        errors[degree] = error
    return errors


def norm(row):
    return sum(abs(a) + abs(b) for a, b in row)


def geometric_bounds(energy, scale, field, field_den):
    """Bound the radial energy slope, angular speed and one-turn radial travel."""
    rmax = 10*EPSILON
    require(0 < rmax < 1, "The disk must lie inside the positive quadrant")
    quadratic_remainder = energy[2].copy()
    a, b = quadratic_remainder[1]
    quadratic_remainder[1] = a - scale//2, b
    slope_error = Q(2*norm(quadratic_remainder), scale)
    for d in range(3, ENERGY_DEGREE + 1):
        slope_error += Q(d*norm(energy[d]), scale) * rmax**(d-2)
    require(slope_error < 1, "Radial monotonicity of H is inconclusive")

    linear_remainder = field[1].copy()
    a, b = linear_remainder[1]
    linear_remainder[1] = a, b - field_den
    speed_error = Q(norm(linear_remainder), field_den)
    speed_derivative = Q(0)
    for d in (2, 3):
        size = Q(norm(field[d]), field_den)
        speed_error += size * rmax**(d-1)
        speed_derivative += (d-1) * size * EPSILON * rmax**(d-2)
    require(speed_error < 1, "Strictly positive angular speed needed")
    travel = 70 * speed_error / (1 - speed_error)
    require(travel < COLLAR, "Travel in one turn exceeds a sign collar")
    return slope_error, speed_error, speed_derivative, travel


def check_radii(errors, speed_error, speed_derivative):
    """Certify opposite endpoint displacements and a strict derivative sign on each band."""
    margins = []
    for j in range(1, 10):
        inner, outer = j - HALF_WIDTH, j + HALF_WIDTH
        lo, hi = inner - COLLAR, outer + COLLAR
        require(0 < lo < hi < 10 and 2*(HALF_WIDTH + COLLAR) < 1, "Invalid radial band")

        # Factor P(s)=(s^2-j^2)B(s). Bound |B| from above and below and bound |B'/B|.
        lower = abs(C) * lo**2
        upper = abs(C) * hi**2
        log_slope = 2/lo
        bsign = 1 if C > 0 else -1
        for k in range(1, 10):
            if k == j:
                continue
            a, b = lo**2 - k*k, hi**2 - k*k
            require(a*b > 0, "Overlap with another target zero")
            small = min(abs(a), abs(b))
            lower *= small
            upper *= max(abs(a), abs(b))
            log_slope += 2*hi / small
            if b < 0:
                bsign = -bsign

        drift_error = sum(e * hi**d for d, e in errors.items())
        slope_error = sum(d*e * hi**(d-1) for d, e in errors.items())
        gap = min(j*j - (inner+COLLAR)**2, (outer-COLLAR)**2 - j*j)
        require(gap > 0 and lower*gap > drift_error, "Endpoint displacement sign inconclusive")

        far = max(j*j - lo**2, hi**2 - j*j)
        derivative_min = lower * (2*lo - far*log_slope)
        require(derivative_min > slope_error, "Radial drift derivative sign inconclusive")
        angular_correction = (far*upper + drift_error) * speed_derivative / (1-speed_error)
        require(derivative_min > slope_error + angular_correction, "Hyperbolicity inconclusive")
        margins.append((bsign, drift_error / (lower*gap),
                        (slope_error + angular_correction) / derivative_min))
    return margins


def certify():
    t, field_den, field = translated_vector()
    scale, energy = energy_polynomial(t, field_den, field)
    errors = coefficient_errors(energy, scale, field, field_den)
    geometry = geometric_bounds(energy, scale, field, field_den)
    _, speed_error, speed_derivative, _ = geometry
    return geometry, check_radii(errors, speed_error, speed_derivative)


if __name__ == "__main__":
    _, margins = certify()
    count = str(len(margins))
    print(json.dumps({"interval": [count, count]}))
