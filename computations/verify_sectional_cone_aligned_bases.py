"""Test the local complete intersections and residual lengths in the aligned cone."""
from sympy import Matrix, QQ, groebner, symbols

s, t, a = symbols("s t a")
field = QQ.frac_field(a)


def quotient_basis(generators):
    basis = groebner(generators, t, s, domain=field)
    powers = [p.LM(order=basis.order).exponents for p in basis.polys]
    t_bound = min(i for i, j in powers if j == 0)
    s_bound = min(j for i, j in powers if i == 0)
    monomials = [t**i*s**j for i in range(t_bound) for j in range(s_bound)
                 if not any(i >= u and j >= v for u, v in powers)]
    return basis, monomials


def check_model(generators, m, length, ruling_length):
    basis, monomials = quotient_basis(generators)
    assert len(monomials) == length
    assert len(quotient_basis([*generators, s])[1]) == ruling_length
    # The residual is the quotient by the annihilator of (t,s^m).
    columns = []
    for term in monomials:
        coefficients = []
        for multiplier in (t, s**m):
            reduced = basis.reduce(term*multiplier)[1]
            polynomial = reduced.as_poly(t, s)
            coefficients.extend(polynomial.coeff_monomial(b) for b in monomials)
        columns.append(Matrix(coefficients))
    assert Matrix.hstack(*columns).rank() == length-m
    assert all(basis.reduce(s*g)[1] == 0 for g in (t, s**m))


for m in (1, 2):
    check_model([t-a*s**m, s**(m+1)], m, m+1, 1)
check_model([s-a*t**2, t**3], 1, 3, 2)
check_model([s*t, t**2-a*s**2], 2, 4, 2)

# In the last model a pure t*s^2 term cannot occur in the cubic part
# of (t,s^2)I_Z. Coordinates use t^3, t^2*s, t*s^2.
allowed = Matrix([[0, 1], [1, 0], [0, -a]])
assert allowed.rank() == 2
assert allowed.row_join(Matrix([0, 0, 1])).rank() == 3
print("PASS: all aligned base models, ruling intersections, residuals and cubic jets")
