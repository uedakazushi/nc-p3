"""Two transverse marked triples for the complete quartic system through eight points."""

from itertools import product

import sympy as sp


def monomials(point, derivative=None):
    x, y = point
    values = []
    for degree in range(5):
        for i in range(degree+1):
            j = degree-i
            if derivative == 0:
                values.append(i*x**(i-1)*y**j if i else 0)
            elif derivative == 1:
                values.append(j*x**i*y**(j-1) if j else 0)
            else:
                values.append(x**i*y**j)
    return values



first_lines = [(1, 2, 3), (2, 5, -1), (3, -2, 4), (4, 1, 9)]
second_lines = [(1, -1, 2), (3, 4, -5), (1, 6, 2), (7, -2, -3)]
points = []
for first, second in product(first_lines, second_lines):
    coords = sp.Matrix(first).cross(sp.Matrix(second))
    points.append((coords[0]/coords[2], coords[1]/coords[2]))
assert len(set(points)) == 16
order = [1, 13, 11, 2, 6, 7, 5, 9, 10, 15, 12, 8, 14, 4, 0, 3]
centres, f1, f2 = [[points[i] for i in subset] for subset in (order[:8], order[8:11], order[11:14])]


def evaluate(pts):
    return sp.Matrix([monomials(point) for point in pts])


def quartic(lines):
    x, y = sp.symbols("x y")
    polynomial = sp.Poly(sp.prod(a*x+b*y+c for a, b, c in lines), x, y)
    return sp.Matrix([polynomial.coeff_monomial(x**i*y**(degree-i))
                      for degree in range(5) for i in range(degree+1)])


def vanishing_section(pts):
    matrix = evaluate(pts)
    assert matrix.rank() == 11
    return sum((i*column for i, column in enumerate(matrix.nullspace(), 1)), sp.zeros(15, 1))


def transverse_residue(triple, sections):
    normals = []
    for point in triple:
        jets = sp.Matrix([monomials(point, direction) for direction in range(2)])
        jacobian = jets*sp.Matrix.hstack(*sections)
        normals.append(jacobian.row(0).cross(jacobian.row(1)))
    determinant = sp.Matrix.vstack(*normals).det()
    numerator, denominator = determinant.as_numer_denom()
    return int(numerator)*pow(int(denominator), -1, 101) % 101


c, d = quartic(first_lines), quartic(second_lines)
assert evaluate(centres+f1+f2).rank() == 13
g, h = vanishing_section(centres+f2), vanishing_section(centres+f1)
assert 0 not in evaluate(f1)*g and 0 not in evaluate(f2)*h
assert transverse_residue(f1, (c, d, h)) == 39
assert transverse_residue(f2, (c, d, g)) == 100
assert 6+2+11 < 20 and 6+2+12 == 20
print("PASS: two transverse quartic triple fibres, exact ranks and mod-101 residues 39 and 100")
