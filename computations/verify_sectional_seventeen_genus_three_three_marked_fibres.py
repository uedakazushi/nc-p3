"""Rational witness for simultaneous transverse deformation of three triple fibres."""

import sympy as sp

coordinates = sp.symbols("x y z")


def monomials(degree):
    x, y, z = coordinates
    return [x**a * y**b * z**(degree-a-b)
            for a in range(degree+1) for b in range(degree-a+1)]


def value(form, point):
    return form.subs(dict(zip(coordinates, point)))


def combine(coefficients, basis):
    return sum(a*b for a, b in zip(coefficients, basis))


def coefficient_matrix(forms, degree):
    basis = [sp.Poly(m, *coordinates).monoms()[0] for m in monomials(degree)]
    polynomials = [sp.Poly(f, *coordinates) for f in forms]
    return sp.Matrix([[f.coeff_monomial(key) for f in polynomials] for key in basis])


def chosen_vector(basis):
    return sum(((i*i + 3*i + 1)*v for i, v in enumerate(basis)), sp.zeros(basis[0].rows, 1))


def mod101(number):
    num, den = sp.fraction(sp.cancel(number))
    return int(num)*pow(int(den), -1, 101) % 101


def build_quartic():
    p = (1, 1, 1)
    quartic = -sum(t**4 for t in coordinates)
    groups = []
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        roots = (i+1, i+2, i+3, sp.Rational(1, (i+1)*(i+2)*(i+3)))
        quartic += sp.prod(coordinates[j]-r*coordinates[k] for r in roots)
        group = []
        for r in roots:
            point = [0, 0, 0]
            point[j], point[k] = r, 1
            group.append(tuple(point))
        groups.append(group)
    x, y, z = coordinates
    quartic += x*y*z*(3*x+5*y-(8+value(quartic, p))*z)
    return sp.expand(quartic), groups


def lift_sections(quartic, groups):
    p = (1, 1, 1)
    anchors = [group[0] for group in groups]
    normals = [sp.Matrix(p).cross(sp.Matrix(pt)) for pt in anchors]
    assert all(normals[i].cross(normals[j]) != sp.zeros(3, 1)
               for i in range(3) for j in range(i))
    cubics = [sp.expand(combine(normals[i], coordinates)
                        * coordinates[(i+1) % 3] * coordinates[(i+2) % 3])
              for i in range(3)]
    for i, group in enumerate(groups):
        for point in group[1:]:
            assert value(cubics[i], point) != 0
    assert all(value(quartic, pt) == 0 for pt in [p]+anchors)
    quadrics = monomials(2)
    evaluations = sp.Matrix([[value(f, pt) for f in quadrics] for pt in [p]+anchors])
    conic = combine(chosen_vector(evaluations.nullspace()), quadrics)
    # Solve D*G_i + C*K_i = E*P_i, with D the conic and C the quartic.
    lift = coefficient_matrix([conic*f for f in monomials(4)]
                              + [quartic*f for f in quadrics], 6)
    products = coefficient_matrix([cubics[0]*f for f in monomials(3)], 6)
    solutions = products.row_join(-lift).nullspace()
    choices = sp.Matrix.hstack(*[v[:10, 0] for v in solutions]).columnspace()
    assert len(choices) == 6
    numerator = combine(chosen_vector(choices), monomials(3))
    sections = []
    for cubic in cubics:
        target = coefficient_matrix([cubic*numerator], 6)
        solution, parameters = lift.gauss_jordan_solve(target)
        solution = solution.xreplace({param: 0 for param in parameters})
        assert lift*solution == target
        sections.append(combine(solution[:15, 0], monomials(4)))
    return sections


def verify():
    quartic, groups = build_quartic()
    sections = lift_sections(quartic, groups)
    # A smooth reduction proves smoothness of the projective rational quartic.
    reduction = sp.Poly.from_dict(
        {key: mod101(coeff) for key, coeff in sp.Poly(quartic, *coordinates).terms()},
        coordinates, modulus=101).as_expr()
    for coord in coordinates:
        others = [v for v in coordinates if v != coord]
        jacobian = [sp.diff(reduction, v).subs(coord, 1) for v in coordinates]
        assert list(sp.groebner(jacobian, *others, modulus=101)) == [1]

    determinants = []
    for i, group in enumerate(groups):
        equations = (quartic, sections[(i+1) % 3], sections[(i+2) % 3])
        rows = []
        for point in group[1:]:
            assert all(value(f, point) == 0 for f in equations)
            assert mod101(value(sections[i], point)) != 0
            gradients = [sp.Matrix([value(sp.diff(f, coord), point) for f in equations])
                         for j, coord in enumerate(coordinates) if j != (i+2) % 3]
            rows.append(gradients[0].cross(gradients[1]).T)
        determinants.append(mod101(sp.Matrix.vstack(*rows).det()))
    assert determinants == [97, 78, 99]
    print('PASS: smooth plane quartic, three transverse triple fibres mod 101', determinants)


if __name__ == "__main__":
    verify()
