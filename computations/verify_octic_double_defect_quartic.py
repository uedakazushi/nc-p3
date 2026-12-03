"""A rational integral octic, its linking Gram matrix, and its four exception values."""

from itertools import combinations, combinations_with_replacement

import sympy as sp


u, v, m, t = sp.symbols("u v m t")
pairs = list(combinations_with_replacement(range(4), 2))
first_pair = v*(v-1)
second_pair = (v-2)*(v-3)


def section(value, derivative, first_value, second_value):
    correction = first_value*first_pair-value-derivative-second_value*second_pair
    return sp.expand(value+u*derivative+u**2*correction+u**3*second_value*second_pair)


inputs = [section(1, 2+v, 1, 2), section(v**2, 1+2*v+3*v**2, -1, 3),
          u**2*first_pair, u**2*(u-1)*second_pair]
old = [u**2, u**2*v, u*(v+1), v-1+u*m]


def coefficients(polynomials, u_degree, v_degree):
    monomials = [u**i*v**j for i in range(u_degree+1) for j in range(v_degree+1)]
    rows = []
    for expression in polynomials:
        poly = sp.Poly(expression, u, v)
        rows.append([poly.coeff_monomial(term) for term in monomials])
    return sp.Matrix(rows).T


def check_input():
    # If the surface had degree at most four, these 35 quartics would be dependent.
    quartics = [sp.prod(terms) for terms in combinations_with_replacement(inputs, 4)]
    assert coefficients(quartics, 12, 8).rank() == 35
    evaluation = sp.Matrix([[sp.Poly(s, v).coeff_monomial(v**j) for j in range(3)]
                            for s in inputs])
    minors = [evaluation[list(rows), :].det() for rows in combinations(range(4), 3)]
    gcd = sp.Poly(sp.gcd_list(minors), u).monic().as_expr()
    assert sp.expand(gcd-u**2*(u-1)**2) == 0
    assert max(sp.degree(sp.cancel(f/gcd), u) for f in minors) == 3


def symmetric_relations(scalar, products):
    columns = []
    for i, j in pairs:
        for a in range(10):
            column = sp.zeros(216, 1)
            column[54*i:54*i+54, :] = products[:, 10*j+a]
            if j != i:
                column[54*j:54*j+54, :] = products[:, 10*i+a]
            columns.append(column)
    return sp.Matrix.hstack(*columns).subs(m, scalar)


def recover_parameter():
    linear = coefficients([s*y for s in inputs for y in old], 5, 3)
    rows = list(linear.subs(m, 2).T.rref()[1])
    det = sp.Poly(linear[rows, :].det(method="domain-ge"), m).monic()
    assert det == sp.Poly(m**2+9*m+sp.Rational(74, 3), m)
    assert det.discriminant() < 0

    quadratic_inputs = [inputs[i]*inputs[j] for i, j in pairs]
    products = coefficients([q*y for y in old for q in quadratic_inputs], 8, 5)
    constant = symmetric_relations(0, products)
    slope = symmetric_relations(1, products)-constant
    varying = [j for j in range(100) if any(slope[:, j])]
    polynomials = []
    for indices in (list(range(216)), list(reversed(range(216)))):
        pivots = constant[indices, :].T.to_DM().rref()[1]
        selected = [indices[i] for i in pivots]
        assert len(selected) == 100
        a = constant[selected, :].to_DM().to_field()
        b = slope[selected, :].to_DM().to_field()
        reduced = (a.inv()*b).extract(varying, varying)
        eigen = sp.Poly.from_list([sp.Rational(c.numerator, c.denominator)
                                  for c in reduced.charpoly()], gens=m)
        # The minor is det(a) times det(I+m a^{-1}b).
        polynomials.append(sp.Poly(sp.cancel((-m)**len(varying)*eigen.as_expr().subs(m, -1/m)), m))
    gcd = polynomials[0].gcd(polynomials[1]).monic()
    expected = (m+sp.Rational(9, 2))*det.as_expr()
    assert gcd == sp.Poly(expected, m)
    parameter = -sp.Rational(9, 2)
    kernel = (constant+parameter*slope).nullspace()
    assert len(kernel) == 1
    entries = kernel[0].reshape(10, 10)
    assert entries.rank() == 10
    point = [2, 3, 5, 7]
    values = entries*sp.Matrix([point[i]*point[j] for i,j in pairs])
    numeric = sp.zeros(4)
    for (i,j), value in zip(pairs, values):
        numeric[i,j] = numeric[j,i] = value
    assert numeric.det() != 0
    # All two-by-two minors would have to vanish on the twenty marks.
    coordinates = sp.symbols("X:4")
    quadrics = sp.Matrix([coordinates[i]*coordinates[j] for i,j in pairs])
    old_matrix = sp.zeros(4)
    for (i,j), polynomial in zip(pairs, entries*quadrics):
        old_matrix[i,j] = old_matrix[j,i] = polynomial
    degree_four = [sp.prod(word) for word in combinations_with_replacement(coordinates, 4)]
    quartics = []
    indices = list(combinations(range(4), 2))
    for i, rows in enumerate(indices):
        for cols in indices[i:]:
            minor = sp.Poly(old_matrix.extract(rows, cols).det(), *coordinates)
            quartics.append([minor.coeff_monomial(term) for term in degree_four])
    assert sp.Matrix(quartics).to_DM().rank() == 20
    return parameter


def quartic(parameter):
    # Normalize the pairing between value and first normal derivative.
    cross = sp.Matrix([[0,1],[1,0]])
    diagonal = sp.Matrix([[-1, parameter-sp.Rational(3,2)],
                          [parameter-sp.Rational(3,2), -2]])
    gram = diagonal.row_join(cross).col_join(cross.row_join(sp.zeros(2)))
    moving = sp.Matrix([[0,0,t,1], [-t,1,1-6*t,-t/2]])
    assert (moving*gram*moving.T).applyfunc(sp.expand) == sp.zeros(2)
    plane_sections = [1,v,u,u*v,u**2,u**2*v]
    first = [first_pair*p for p in plane_sections]
    second = [(u-1)*second_pair*p for p in plane_sections]
    residual = coefficients(first+second, 3, 3)
    products = coefficients([a*b for a in inputs[:2] for b in (1,v)], 3, 3)
    rows = list(residual.T.rref()[1])
    lifts = residual[rows,:].inv()*products[rows,:]
    assert residual*lifts == products
    quotient = moving*gram
    pencil = (quotient*lifts[:4,:]).col_join(quotient*lifts[6:10,:])
    delta = sp.Poly(pencil.det(method="domain-ge"), t).monic()
    expected = sp.Poly(3*t**4+20*t**3-32*t**2-108*t+64, t, domain=sp.QQ).monic()
    assert delta == expected and delta.discriminant() != 0 and delta.is_irreducible


if __name__ == "__main__":
    check_input()
    quartic(recover_parameter())
    print("PASS: birational octic, degree-three planes, rational linking form, ten independent"
          " quadratic entries, and four distinct geometric exception values.")
