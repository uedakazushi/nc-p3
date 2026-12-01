"""Enumerate the four fixed-base fibres and exclude both degree-eight orbits."""
from itertools import combinations, combinations_with_replacement, product

from math import comb

import numpy as np

import sympy as sp


x, y, z, u = sp.symbols("x y z u")
coords = (x, y, z)
base = (57, 53, 53)
k = -3
c1 = k*x*y-k*y*z+x*z
c2 = k*y*z+x*y-x*z
c3 = x*y-x*z-y*z
psi = (x*c2*c3, y*c1*c3, z*c1*c2)
line = y-z
line0 = -53*x+y+56*z
opposite0 = 5*psi[0]-5*psi[1]+8*psi[2]
opposite1 = -5*psi[0]-19*psi[1]
product0 = line0*opposite0
products = [product0, line*opposite0, line0*opposite1]


def value(form, point):
    return form.subs(dict(zip(coords, point)))


def primitive(form):
    return sp.Poly(form, *coords).clear_denoms(convert=True)[1].primitive()[1].as_expr()


def coefficient(form, chart, order):
    return sp.Poly(form.subs(chart, simultaneous=True), u).nth(order)


def polar(form):
    return sum(v*form.diff(var) for v, var in zip(base, coords))


def wronskian(a, b):
    return sp.expand(a*polar(b)-b*polar(a))


# Quartic flags (1,1), (2,1), (2,1) in the first plane.
exponents = [(i, j, 4-i-j) for i in range(5) for j in range(5-i)]
mons = [x**i*y**j*z**l for i, j, l in exponents]
flag = []
for i, j, slope, mult, near in [(1, 2, 1, 1, 1), (2, 0, 1, 2, 1), (0, 1, k, 2, 1)]:
    for d in range(mult):
        for r in range(d+1):
            flag.append([int(e[i] == r and e[j] == d-r) for e in exponents])
    for d in range(near):
        for r in range(near-d):
            flag.append([comb(e[i], r)*slope**(e[i]-r)
                         if e[i]+e[j] == mult+d and e[i] >= r else 0 for e in exponents])
quartics = [primitive(sum(c*m for c, m in zip(vec, mons))) for vec in sp.Matrix(flag).nullspace()]
assert len(quartics) == 5
forms = products + [x*line*g for g in quartics]
jets = []
for direction in (0, 2, 3):
    chart = {x: 1, y: direction*u, z: u}
    a = [coefficient(f, chart, 2) for f in forms]
    b = [coefficient(f, chart, 3) for f in forms]
    jets.append([(w*a[0]-v*b[0])/a[0]**2 for v, w in zip(a, b)])
jet_matrix = sp.Matrix(jets)
assert jet_matrix[:, 1:3].rank() == 2
first_row = list((jet_matrix[:, 1].cross(jet_matrix[:, 2]).T*jet_matrix)[:, 3:])

# X_i are ordinary plane points, Y_i use the second infinitesimal chart.
points = [(sp.Rational(57, 53), -sp.Rational(57, 102), 1),
          (sp.Rational(110, 53), sp.Rational(110, 57), 1)]
charts = [{x: u, y: 1, z: u*(1-sp.Rational(2, 21)*u)},
          {x: u*(k-sp.Rational(108, 17)*u), y: u, z: 1}]
rows = {}
for i in range(2):
    rows[i, "X"] = [value(f, points[i]) for f in forms[3:]]
    rows[i, "Y"] = [coefficient(f, charts[i], 4) for f in forms[3:]]
    assert value(product0, points[i]) and coefficient(product0, charts[i], 4)

contact = primitive(sp.cancel(wronskian(opposite0, opposite1)/(line*c1)))
assert sp.Poly(contact, *coords).total_degree() == 6
t, v = sp.symbols("t v")
b0 = sp.Rational(57,53)
plane = {x:b0+t*v, y:1+v, z:1}
def base_poly(f):
    f = sp.Poly(f.subs(plane), v)
    return sp.cancel(f.as_expr()/v**min(e[0] for e in f.monoms()))


def common_radial_value(modulus, equations):
    """Take the gcd in (Q[t]/modulus)[v] and return its unique root."""
    def reduce_scalar(a):
        return sp.Poly(a, t, domain=sp.QQ).rem(modulus)

    def trim(poly):
        while poly and not poly[-1]:
            poly.pop()
        return poly

    def coefficients(form):
        p = sp.Poly(form, v)
        return trim([reduce_scalar(p.nth(j)) for j in range(p.degree()+1)])

    def remainder(a, b):
        a = a[:]
        inverse = b[-1].invert(modulus)
        while len(a) >= len(b):
            c = (a[-1]*inverse).rem(modulus)
            offset = len(a)-len(b)
            for j, coefficient in enumerate(b):
                a[offset+j] = (a[offset+j]-c*coefficient).rem(modulus)
            trim(a)
        return a

    divisor = coefficients(equations[0])
    for equation in equations[1:]:
        other = coefficients(equation)
        while other:
            divisor, other = other, remainder(divisor, other)
    assert len(divisor) == 2
    return (-divisor[0]*divisor[1].invert(modulus)).rem(modulus)


def value_in_field(form, radial, modulus):
    result = sp.Poly(0, t, domain=sp.QQ)
    polynomial = sp.Poly(form.subs(plane), v)
    for coefficient in polynomial.all_coeffs():
        result = (result*radial+sp.Poly(coefficient, t, domain=sp.QQ)).rem(modulus)
    return result



def rref(matrix, prime):
    """Reduced row echelon form over F_p. Entries stay within int64."""
    matrix = np.asarray(matrix, dtype=np.int64) % prime
    pivots = []
    for column in range(matrix.shape[1]):
        row = len(pivots)
        possible = np.flatnonzero(matrix[row:, column])
        if not len(possible):
            continue
        pivot = row+possible[0]
        matrix[[row, pivot]] = matrix[[pivot, row]]
        unit = (matrix[row]*pow(int(matrix[row, column]), -1, prime)) % prime
        matrix = (matrix-matrix[:, column, None]*unit) % prime
        matrix[row] = unit
        pivots.append(column)
        if len(pivots) == matrix.shape[0]:
            break
    return matrix, pivots


def modular_quadrics(prime, centre, pencil):
    """Construct independent input and core bases, then the unique graph matrix."""
    def polynomial(f):
        return sp.Poly(f, *coords, modulus=prime)

    def at(f):
        return int(polynomial(f).eval(dict(zip(coords, centre)))) % prime

    def coefficient_rank(forms, degree):
        exps = [(i, j, degree-i-j) for i in range(degree+1) for j in range(degree-i+1)]
        rows = [[int(f.coeff_monomial(e)) for e in exps] for f in forms]
        return len(rref(rows, prime)[1])

    opposite = (opposite0, opposite1)
    pivot = next(i for i in range(2) if at(opposite[i]))
    denominator = opposite[pivot]
    second_axis = at(denominator)*opposite[1-pivot]-at(opposite[1-pivot])*denominator
    first_axis = sum(int(c)*var for c, var in
                     zip(sp.Matrix(centre).cross(sp.Matrix(base)), coords))
    assert not at(polar(second_axis))
    products = [first_axis*second_axis, first_axis*denominator, line*second_axis]
    for quartic in pencil:
        numerator = x*line*quartic
        ratio = at(numerator)*pow(at(line*denominator), -1, prime) % prime
        fourth = numerator-ratio*line*denominator
        assert not at(fourth) and not at(polar(fourth))
        inputs = [polynomial(f) for f in products+[fourth]]
        if coefficient_rank(inputs, 6) == 4:
            break
    else:
        raise AssertionError("An independent fourth section is required")
    index = next(i for i, old in enumerate(quartics) if at(old))
    fixed = quartics[index]
    cores = [polynomial(at(fixed)*old-at(old)*fixed) for i, old in enumerate(quartics) if i != index]
    assert coefficient_rank(cores, 4) == 4

    grid = [(a, b) for a in range(2, 19) for b in range(10, 27)]
    values = []
    for form in inputs+cores:
        terms = [(int(c), i, j) for (i, j, _), c in form.terms()]
        values.append([sum(c*pow(a, i, prime)*pow(b, j, prime) for c, i, j in terms) % prime
                       for a, b in grid])
    values = np.array(values, dtype=np.int64)
    monomials = np.array([values[a]*values[b] % prime for a, b in pairs]).T
    graph = np.zeros((len(grid), 4, 100), dtype=np.int64)
    for pos, (a, b) in enumerate(pairs):
        graph[:, a, 10*pos:10*(pos+1)] = values[4+b, :, None]*monomials % prime
        graph[:, b, 10*pos:10*(pos+1)] = values[4+a, :, None]*monomials % prime
    reduced, pivots = rref(graph.reshape(-1, 100), prime)
    assert len(pivots) == 99
    free = next(i for i in range(100) if i not in pivots)
    matrix = np.zeros(100, dtype=np.int64)
    matrix[free] = 1
    matrix[pivots] = -reduced[:99, free] % prime
    matrix = matrix.reshape(10, 10)
    assert len(rref(matrix, prime)[1]) == 10
    return matrix


def minor_rank(matrix, prime):
    square = np.zeros((4, 4, 10), dtype=np.int64)
    for i, (a, b) in enumerate(pairs):
        square[a, b] = square[b, a] = matrix[i]
    quartic_index = {e:i for i, e in enumerate(combinations_with_replacement(range(4), 4))}
    rows = []
    for a, b in combinations(range(4), 2):
        for c, d in combinations(range(4), 2):
            row = [0]*35
            for i, e in enumerate(pairs):
                for j, f in enumerate(pairs):
                    pos = quartic_index[tuple(sorted(e+f))]
                    row[pos] += int(square[a, c, i])*int(square[b, d, j])
                    row[pos] -= int(square[a, d, i])*int(square[b, c, j])
            rows.append(row)
    return len(rref(rows, prime)[1])


pairs = list(combinations_with_replacement(range(4), 2))
target_base = [value(g, base) for g in psi]
forbidden = [x, line, c1, c2, c3]
for i in range(3):
    a, b = [j for j in range(3) if j != i]
    forbidden.append(psi[a]*target_base[b]-psi[b]*target_base[a])
radial_contact = base_poly(contact)
modular_points = {"XY":(71, 20), "YX":(1009, 806)}
for left, right in product("XY", repeat=2):
    choice = left+right
    tests = sp.Matrix([first_row, rows[0, left], rows[1, right]])
    assert tests.rank() == 3
    pencil = [primitive(sum(c*g for c, g in zip(col, quartics))) for col in tests.nullspace()]
    jac = primitive(wronskian(*pencil))
    assert sp.Poly(jac, *coords).total_degree() == 7 and sp.gcd(contact, jac) == 1
    equations = [jac]+[wronskian(q, x*quartic) for q in (opposite0, opposite1) for quartic in pencil]

    # Independently check the line at infinity, including vertical components.
    infinity = sp.Poly(contact.subs({x:t, y:1, z:0}), t)
    for form in equations:
        infinity = sp.gcd(infinity, sp.Poly(form.subs({x:t, y:1, z:0}), t))
    assert infinity.monic().as_expr() == t**3

    radial = [base_poly(f) for f in equations]
    resultants = [sp.Poly(sp.resultant(radial_contact, f, v), t) for f in radial]
    directions = resultants[0]
    for other in resultants[1:]:
        directions = sp.gcd(directions, other)
    factors = [factor for factor, _ in directions.factor_list()[1] if factor.eval(0) and factor.eval(b0)]
    degrees = []
    for factor in factors:
        modulus = sp.Poly(factor, t, domain=sp.QQ)
        radial_value = common_radial_value(modulus, [radial_contact]+radial)
        if any(not value_in_field(f, radial_value, modulus) for f in forbidden):
            continue
        degrees.append(modulus.degree())
        assert choice in modular_points and modulus.is_irreducible and modulus.degree() == 8
        prime, direction = modular_points[choice]
        assert int(factor.eval(direction)) % prime == 0
        assert int(factor.diff().eval(direction)) % prime and int(factor.LC()) % prime
        residue = sum(int(c.p)*pow(int(c.q), -1, prime)*pow(direction, e[0], prime)
                      for e, c in radial_value.terms()) % prime
        centre = ((57*pow(53, -1, prime)+direction*residue) % prime, (1+residue) % prime, 1)
        matrix = modular_quadrics(prime, centre, pencil)
        assert minor_rank(matrix, prime) == 18
        print(choice, "degree-eight orbit, prime", prime, "A", centre, "graph rank 99, minor rank 18")
    assert degrees == ([8] if left != right else [])
    if not degrees:
        print(choice, "no admissible centre")
