"""Exact algebra and finite permutation checks for planar Minkowski triangles."""

import argparse
import os
import sys
from collections import Counter, deque
from importlib.util import find_spec
from itertools import permutations, product
from pathlib import Path

for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[variable] = '1'

if not __debug__:
    raise SystemExit('Assertions are required. Run without -O or PYTHONOPTIMIZE.')

if __name__ == '__main__' and any(find_spec(name) is None for name in ('flint', 'sympy')):
    if os.name == 'posix' and sys.prefix == sys.base_prefix and not sys.flags.isolated:
        system_apps = Path(Path(sys.executable).anchor, 'opt')
        for name in ('miniforge3', 'miniconda3', 'anaconda3'):
            candidate = system_apps / name / 'bin' / 'python3'
            if candidate.is_file() and not candidate.samefile(sys.executable):
                os.execv(candidate, [str(candidate), '-IBu', *sys.argv])
    raise SystemExit('Install sympy and python-flint in the active Python environment.')

import sympy as sp
from flint import ctx, fmpz_mpoly_ctx

ctx.threads = 1
ring = fmpz_mpoly_ctx.get(('m', 'n', 'z', 'F', 'x', 'y', 'psi', 'X', 'M'))
unit = ring.constant(1)


class Fraction:
    """A reduced fraction in the nine moving-frame variables."""

    __slots__ = ('top', 'bottom')

    def __init__(self, top, bottom=unit):
        if not bottom:
            raise ZeroDivisionError
        if isinstance(top, int):
            top = ring.constant(top)
        if not bottom.is_one():
            shared = top.gcd(bottom)
            if not shared.is_one():
                top, bottom = top/shared, bottom/shared
        self.top, self.bottom = top, bottom

    def __bool__(self):
        return bool(self.top)

    def __neg__(self):
        return Fraction(-self.top, self.bottom)

    def __add__(self, other):
        if not isinstance(other, Fraction):
            other = Fraction(other)
        shared = self.bottom.gcd(other.bottom)
        left, right = self.bottom/shared, other.bottom/shared
        return Fraction(self.top*right+other.top*left, self.bottom*right)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        if not isinstance(other, Fraction):
            other = Fraction(other)
        return Fraction(self.top*other.top, self.bottom*other.bottom)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Fraction):
            other = Fraction(other)
        return Fraction(self.top*other.bottom, self.bottom*other.top)

    def __rtruediv__(self, other):
        return Fraction(self.bottom, self.top)*other

    def diff(self, index):
        return Fraction(self.top.derivative(index)*self.bottom-self.bottom.derivative(index)*self.top,
                        self.bottom**2)


def deriv(field, expr):
    return sum((speed*expr.diff(index) for index, speed in enumerate(field) if speed), Fraction(0))


def horizontal():
    frame()
    left, right, frac, scale, width, height, psi, cubic, quartic = map(Fraction, ring.gens())
    comp, pp, qq = 1-frac, 1+left, 1+right
    dist = width+height-1
    low, high = frac/left, comp/right
    center, theta = low+high, (height-frac)/dist
    gapx, gapy = scale/low, scale/high
    amp, beta = scale*pp/width, scale*qq/height
    total = amp+beta
    shapes = (dist/width, frac*width/(comp*height), height/dist)
    interactions = (Fraction(1), 1/(right*shapes[0]), shapes[2]/left)
    gaps = (1/pp, right/qq, high/center)
    expected = (1/dist, (height-frac)/(frac*width), (width-comp)/(comp*height))
    for index, shape in enumerate(shapes):
        assert not 1/shape+shapes[index-1]-1-expected[index]
        assert not gaps[index]-interactions[index-1]/(interactions[index-1]+shapes[index-1]*interactions[index])
    assert not shapes[0]*shapes[1]*shapes[2]-frac/comp
    rate_t = center*theta-low-amp*comp+beta*frac
    rate_s = (1-width)*center*theta-frac*low-amp*comp+frac*comp+scale
    offset_x, offset_y = width*(psi-2+gapx), height*(psi-1-gapy)
    fixed_s = (pp*(gapx-gapx/width), -qq*(1+gapy), rate_s, scale*(psi-1+2*amp), offset_x, offset_y)
    fixed_t = (-pp*(1+gapx/width), -qq*(1+gapy/height), rate_t, scale*(1+2*total), 0, 0)
    torsion = deriv(fixed_s, rate_t)-deriv(fixed_t, rate_s)-amp*rate_t+total*rate_s
    pivot_x = rate_t.diff(4)-rate_s.diff(4)
    pivot_y = -rate_s.diff(5)
    assert not pivot_x-center*theta*(height-1)/dist
    assert not pivot_y-center*(1-theta)*(width-1)/dist
    solved = -(torsion+pivot_x*cubic)/pivot_y
    assert not solved.diff(7)+theta*(height-1)/((1-theta)*(width-1))
    assert not solved.diff(6)-(theta-frac)/((1-theta)*(width-1))
    psi_t = total*psi-3*beta
    across = fixed_s[:4]+(cubic+offset_x, offset_y, quartic)
    along = fixed_t[:4]+(cubic, solved, psi_t)
    for field in (across, along):
        dleft, dright, dfrac, dscale, dwidth, dheight = field[:6]
        ddist = dwidth+dheight
        logs = (ddist/dist-dwidth/width, dfrac/(frac*comp)+dwidth/width-dheight/height,
                dheight/height-ddist/dist)
        for shape, logarithm in zip(shapes, logs):
            assert not deriv(field, shape)/shape-logarithm
        for ratio, change in zip(interactions, (0, -dright/right-logs[0], logs[2]-dleft/left)):
            squared = dist*ratio*ratio/scale
            assert not deriv(field, squared)/squared-ddist/dist+dscale/scale-2*change
    print('PASS shapes, squared interactions, pushforward and pivots', flush=True)
    cubic_s = (deriv(along, offset_y)+amp*solved-total*offset_y-deriv(across, solved))/solved.diff(7)
    cubic_t = cubic_s-deriv(along, offset_x)-amp*cubic+total*(cubic+offset_x)
    quartic_t = deriv(across, psi_t)-amp*psi_t+total*quartic
    pivot = cubic_t.diff(8)
    assert not pivot-(theta-frac)/(theta*(height-1))
    across += (cubic_s,)
    along += (cubic_t, quartic_t)
    quartic_s = (amp*cubic_t-total*cubic_s+deriv(along, cubic_s)-deriv(across, cubic_t))/pivot
    across += (quartic_s,)
    for index in range(8):
        assert not deriv(across, along[index])-deriv(along, across[index])-amp*along[index]+total*across[index]
    print('PASS first eight symbolic brackets and final pivot', flush=True)
    defect = deriv(across, quartic_t)-deriv(along, quartic_s)-amp*quartic_t+total*quartic_s
    assert len(defect.top) == 314100
    assert defect.top.degrees() == (7, 8, 15, 4, 13, 12, 4, 3, 2)
    print('PASS ninth component: reduced numerator terms', len(defect.top),
          'degrees', defect.top.degrees(), flush=True)


def check_zero(expr):
    assert sp.cancel(expr) == 0, expr


def frame():
    left, right, frac, scale, width, height, psi = sp.symbols('m n z F x y psi')
    length, speed, offset = sp.symbols('ell h rt')
    pp, qq, comp = 1+left, 1+right, 1-frac
    low, high = frac/left, comp/right
    center, dist = low+high, width+height-1
    theta, first = (height-frac)/dist, scale*speed**2/length
    gapx, gapy = scale/low, scale/high
    amp, beta = scale*pp/width, scale*qq/height
    pi_left, pi_right = pp*length, qq*length
    left_t, right_t = speed+offset, offset
    left_tt, right_tt = -first*pp/width, first*qq/height
    low_star, high_star = speed*low/length, -speed*high/length
    pi_left_t, pi_right_t = left_tt/low_star, right_tt/high_star
    pi_left_s = (length*pi_left_t+left_t*pi_left+first*pi_left/low_star)/speed
    pi_right_s = (right_t*pi_right+first*pi_right/high_star)/speed
    log_length_s, log_first_s = left_t/speed, psi+3*right_t/speed
    log_speed_s = (length*left_tt+left_t**2-right_t**2)/speed**2
    log_speed_t = length*(left_tt-right_tt)/speed**2
    check_zero(log_speed_t+amp+beta)
    check_zero((left_t+right_t)/speed-log_speed_s-amp)
    check_zero(-3*length*right_tt/speed**2-psi*log_speed_t-(amp+beta)*psi+3*beta)
    check_zero(pi_left_s/length-pp*log_length_s-pp*(gapx-gapx/width))
    check_zero(pi_right_s/length-qq*log_length_s+qq*(1+gapy))
    check_zero(pi_left_t/speed-pp+pp*(1+gapx/width))
    check_zero(pi_right_t/speed-qq+qq*(1+gapy/height))
    check_zero(log_first_s+log_length_s-2*log_speed_s-psi+1-2*amp)
    check_zero(log_first_s+pi_left_s/pi_left-log_length_s-length*pi_left_t/(speed*pi_left)
               +1-3*left_t/speed-psi+2-gapx)
    check_zero(log_first_s+pi_right_s/pi_right-log_length_s-3*right_t/speed-psi+1+gapy)
    total = speed*(low_star-high_star)
    weighted_left, weighted_right = total*theta, total*(theta-1)
    check_zero((1-width)*weighted_left-height*weighted_right-frac*total)
    low_t = weighted_left/(pi_left-length)
    low_s = ((length+first*pi_left/left_tt)*low_t+left_t*low_star-pi_left*low_star**2-first)/speed
    raw_t = length*((pi_left_t-speed)*low_star+weighted_left)/speed**2-frac*log_speed_t
    raw_s = ((pi_left_s-length*log_length_s)*low_star+(pi_left-length)*low_s)/speed-frac*log_speed_s
    check_zero(raw_t-center*theta+low+amp*comp-beta*frac)
    check_zero(raw_s-(1-width)*center*theta+frac*low+amp*comp-frac*comp-scale)
    ratio_first, ratio_last = pp*width*low/(center*dist), qq*height*high/(center*dist)
    kernel = (sp.Matrix([1, 0])+ratio_first*center/(pp*width*low)*sp.Matrix([1-width, 1])
              +ratio_last*center/(qq*height*high)*sp.Matrix([-height, -1]))
    for entry in kernel:
        check_zero(entry)
    curvature = -left_tt/pi_left**3
    zeta_squared = low/(pp*center*curvature*ratio_first)
    check_zero(zeta_squared-dist*length**3/first)
    check_zero(speed**2*zeta_squared/length**4-dist/scale)
    print('PASS moving-frame gap, curvature, logarithmic, bracket and slope rows', flush=True)


def det(left, right):
    return left[0]*right[1]-left[1]*right[0]


def vector(angle):
    return sp.Matrix((1, angle))


def folds():
    slope, mid, third, fourth, last = sp.symbols('s t r k v')
    length, link, back, step, reach = sp.symbols('a b c d eta')
    first, second, after, next_radius, end = sp.symbols('f g h i h5')
    gap, offset = third-mid, mid-slope
    chords = (-back*vector(slope), length*vector(mid), link*vector(third), step*vector(fourth))
    chords += (-chords[0]-chords[2], -chords[1]-chords[3])
    area = sum(det(chords[index], chords[index+1]) for index in (0, 3))
    denom = step*(slope-fourth)-length*offset
    check_zero(area-link*step*(fourth-third)-back*denom)
    for index in range(1, 3):
        check_zero(area-det(chords[index], chords[index+1])-det(chords[index+3], chords[(index+4)%6]))
    phi = slope-fourth-length*link*offset*(fourth-third)
    check_zero(denom*(back*(slope-fourth)+link*(fourth-third))-phi-(slope-fourth)*(area-1))
    jac = length*link-second*after*gap**2
    rate_r = length/(after*gap)
    rate_k = jac/(after*gap*next_radius*(fourth-third))
    check_zero(rate_k-(link*rate_r-second*gap)/(next_radius*(fourth-third)))
    root = (fourth-third)*after*rate_r/rate_k
    check_zero((third-fourth)*after*rate_r+root*rate_k)
    complement = 1-length*link*gap
    rate_rs = -first*offset/(after*gap)
    rate_ks = link*rate_rs/(next_radius*(fourth-third))
    row_s = (third-fourth)*after*rate_rs+step*rate_ks
    row_t = (third-fourth)*after*rate_r+step*rate_k
    residual = complement*(second*offset*row_s-back*row_t)-first*second*offset*phi
    quadratic = (complement*(1-link*step*(fourth-third))*row_t
                 - second*offset*(complement*row_s-first*phi)*denom)
    check_zero(quadratic+denom*residual-complement*(1-area)*row_t)
    folded = quadratic.subs(slope, mid)
    assert sp.degree(folded, step) == 2 and folded.subs(step, 0) != 0
    check_zero(folded.subs(step, root))
    check_zero(folded.subs(step, 1/(link*(fourth-third))))
    response = next_radius*(length*link*after*(fourth-third)**3/jac
                            -length*(fourth-third)*(fourth-mid)**2/(gap*complement))
    check_zero(area.subs({slope:mid, step:root, back:-next_radius*rate_k*(mid-fourth)/complement})-response)
    branch = second*after*gap**2/length
    opposite = first*end*(mid-last)**2/back
    check_zero(det(chords[1], chords[2])+det(reach*vector(last), back*vector(mid)-chords[2])
               -length*link*gap-reach*back*(mid-last)+reach*link*(third-last))
    check_zero((length*link*gap+reach*back*(mid-last)-reach*link*(third-last)).subs({link:branch,reach:opposite})
               -second*after*gap**3-first*end*(mid-last)**3
               +first*second*after*end*gap**2*(mid-last)**2*(third-last)/(length*back))
    prime_g, prime_h = sp.symbols('gp hp')
    parallel = {third:rate_r, mid:1, length:length/gap-first, second:prime_g, after:prime_h*rate_r}
    change = sum(speed*branch.diff(var) for var, speed in parallel.items())
    check_zero((second+change)/second-(3+prime_h*gap/after-3*after*gap/length
                                       +after*gap**2*prime_g/(length*second)+first*after*gap**2/length**2))
    limit_derivative = back*(-length*vector(mid)-root*vector(fourth))/(root*(mid-fourth))
    direction = back*vector(mid)-link*vector(third)
    cross = det(direction, limit_derivative-next_radius*rate_k*vector(fourth))
    area_fold = area.subs({slope:mid, step:root})
    check_zero(cross*root-back*(area_fold-length*link*gap)/(mid-fourth)-next_radius*rate_k*area_fold)
    transverse, tangent = sp.symbols('c_epsilon c_parallel')
    velocity_s = (tangent-transverse)*vector(slope)+sp.Matrix([0, back])
    velocity_t = second*vector(mid)+transverse*vector(slope)
    rank_one = -det(velocity_s, velocity_t)
    check_zero(rank_one-back*transverse-second*back+second*offset*(tangent-transverse))
    order, perturbation, delta = sp.symbols('mu perturbation epsilon')
    leading = rank_one.subs({slope:mid-delta, back:-2*second*delta+perturbation,
                             transverse:-2*second+order*perturbation/delta, tangent:0})
    check_zero(leading.subs(perturbation, 0))
    check_zero(leading.diff(perturbation).subs(perturbation, 0)+(order+1)*second)
    print('PASS action, denominators, folded response, separation and indicial coefficients')


def algebraic():
    slope, param, tangent, other = sp.symbols('s u r v')
    length, back, radius, span = sp.symbols('a c h j')
    chord = vector(slope)
    outside = vector(other)
    difference = -param*outside-length*chord
    horizontal_chord = sp.Matrix([span, 0])
    change = back*outside/(other-slope)
    check_zero(det(difference, change)+length*back)
    check_zero(det(difference, horizontal_chord)-span*(param*other+length*slope))
    check_zero(det(horizontal_chord, change)/span**2-change[1]/span)
    axis, shear, tilt = sp.symbols('axis shear tilt')
    transform = sp.Matrix([[axis, shear], [tilt, (1+shear*tilt)/axis]])
    check_zero(transform.det()-1)
    check_zero(det(transform*difference, transform*change)+length*back)
    direction = transform.inv()*horizontal_chord
    shifted = transform*(direction+param*change)
    slope_derivative = (shifted[1]/shifted[0]).diff(param).subs(param, 0)
    check_zero(slope_derivative-(transform*change)[1]/span)
    radius_cusp, scale, step = sp.symbols('A lambda epsilon')
    cusp = sp.Matrix([radius_cusp*param**2, 2*radius_cusp*param**3/3])
    check_zero(det(vector(param), cusp.diff(param)))
    projection = det(outside, cusp.subs(param, scale*step))
    check_zero(projection.expand().coeff(step, 2)+other*radius_cusp*scale**2)
    inverse = 1/(tangent-slope)
    check_zero(inverse.diff(tangent)/(radius*(tangent-slope))+1/(radius*(tangent-slope)**3))
    curve = sp.Matrix([param**2, 2*param**3/3])
    position = curve.subs(param, slope)
    check_zero(det(chord, curve-position)-(param-slope)**2*(2*param+slope)/3)
    residual_point = curve.subs(param, -slope/2)
    displacement = residual_point-position
    expected = -3*slope**2*chord/4
    assert displacement == expected, f'Wrong residual displacement: {displacement} != {expected}'
    check_zero(det(chord, displacement))
    shift = displacement[0]
    check_zero(-2*slope*3/shift-8/slope)
    first, second, third, fourth, fifth, sixth = sp.symbols('A B C D E G')
    restriction = ((first*position[0]+second*position[1]+third)**2
                   -(fourth*position[0]+fifth*position[1]+sixth)**3).expand()
    check_zero(restriction.coeff(slope, 9)+8*fifth**3/27)
    assert sp.degree(restriction.subs(fifth, 0), slope) == 6
    abscissa, ordinate, homogenizer = sp.symbols('x y w')
    example = sp.Poly((abscissa+1)*ordinate**2-4*abscissa**3/9, abscissa, ordinate)
    check_zero(example(*position)-4*slope**8/9)
    print('PASS stationary sign, cusp jet, inverse trace, residual displacement and degrees 8 vs 9 or <=6')
    infinity = 9*example.homogenize(homogenizer).eval(homogenizer, 0)
    check_zero(infinity.as_expr()-abscissa*(3*ordinate-2*abscissa)*(3*ordinate+2*abscissa))
    _, factors = infinity.factor_list()
    assert len(factors) == 3 and all(factor.total_degree() == power == 1 for factor, power in factors)
    for point in ((0, 1), (3, 2), (3, -2)):
        check_zero(infinity(*point))
    print('PASS homogenized cubic: three simple points at infinity [0:1:0], [3:2:0], [3:-2:0]')


def stabilizers():
    group = list(permutations(range(3)))
    off_graph = {(perm[0], perm[1]) for perm in group}
    assert off_graph == {(left, right) for left, right in product(range(3), repeat=2) if left != right}
    assert len([perm for perm in group if perm[0] == 0 and perm[1] == 1]) == 1
    inertia = (1, 0, 2)
    allowed = [label for mark, label in off_graph if mark == 0]
    assert len(allowed) == 2 and sum(inertia[label] != label for label in allowed) == 1
    marked = [(left, right) for left, right in product(group, repeat=2) if left[0] == right[0] == 0]
    assert len(marked) == 4
    assert len({(left[1], right[1]) for left, right in marked}) == 4
    assert len(allowed) % len(marked) != 0
    print('PASS S3 off-graph orbit, transposition count and independent residual degrees 4 vs 2')


def words():
    def canonical(word):
        return min(order[index:]+order[:index] for order in (word, word[::-1]) for index in range(6))
    survivors = set()
    for symbols in product('AN', repeat=6):
        word = ''.join(symbols)
        if 'N' in word and 'AAA' in word*2:
            continue
        if any('N'+middle+'NA' in order*2 for middle in 'AN' for order in (word, word[::-1])):
            continue
        survivors.add(canonical(word))
    assert survivors == {canonical(word) for word in ('AAAAAA', 'NAANAA', 'NNANNA', 'NNNNNN')}
    print('PASS four cyclic patterns under the stated exclusions')


def compose(first, second):
    return tuple(tuple(action[index] for index in perm) for action, perm in zip(first, second))


def subgroups():
    """Adjoin one generator at a time, closing each resulting subset under products."""
    identity = tuple(range(3))
    symmetric = list(permutations(identity))
    full = set(product(symmetric, repeat=2))
    unit = (identity, identity)
    table = {(first, second): compose(first, second) for first in full for second in full}
    seen = {frozenset([unit])}
    pending = deque(seen)
    onto = Counter()
    subdirect = set()
    while pending:
        group = pending.popleft()
        for extra in full - group:
            generators = group | {extra}
            closed = {unit}
            frontier = [unit]
            while frontier:
                element = frontier.pop()
                for generator in generators:
                    added = table[element, generator]
                    if added not in closed:
                        frontier.append(added)
                        closed.add(added)
            larger = frozenset(closed)
            if larger not in seen:
                seen.add(larger)
                pending.append(larger)
        if any(len({element[index] for element in group}) != 6 for index in (0, 1)):
            continue
        onto[len(group)] += 1
        stabilizers = Counter(sum(first[row] == row and second[col] == col for first, second in group)
                              for row, col in product(identity, repeat=2))
        assert stabilizers == {6: {1: 6, 2: 3}, 18: {2: 9}, 36: {4: 9}}[len(group)]
        subdirect.add(group)
        for side in (0, 1):
            solo_swap = any(element[side] != identity and element[1-side] == identity
                            and table[element, element] == unit for element in group)
            assert solo_swap == (group == full)
    assert len(seen) == 60 and onto == {6: 6, 18: 1, 36: 1}

    def parity(perm):
        return sum(perm[left] > perm[right] for left in identity for right in range(left+1, 3)) % 2

    expected = {frozenset(full), frozenset((left, right) for left, right in full
                                         if parity(left) == parity(right))}
    for matching in symmetric:
        expected.add(frozenset((left, right) for left, right in full
                               if all(matching[left[mark]] == right[matching[mark]] for mark in identity)))
    assert subdirect == expected
    print('PASS 60 subgroups of S3 x S3; 6 graphs, 1 equal-sign group, 1 product with full projections')
    print('PASS all nine mark pairs per subdirect group; only the product allows a one-sided swap')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, choices=(1,), default=1)
    parser.add_argument('--only', choices=('horizontal', 'folds', 'groups'),
                        help='folds: manuscript checks including groups; groups: permutations only; '
                             'horizontal: separate moving-frame calculation (default: run all)')
    args = parser.parse_args()
    if args.only in (None, 'folds'):
        words()
        folds()
        algebraic()
    if args.only in (None, 'folds', 'groups'):
        stabilizers()
        subgroups()
    if args.only in (None, 'horizontal'):
        horizontal()
    print('Exact identities and finite enumerations only; the geometric proof is not checked.')


if __name__ == '__main__':
    main()
