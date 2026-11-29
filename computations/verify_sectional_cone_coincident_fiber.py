"""Check two-branch fiber lengths by exact linear algebra in truncated local rings."""
from sympy import Matrix, expand, factor, symbols

r, z, a, c, d = symbols("r z a c d")
jets = Matrix([[a*c/h**2, 1/h**3+d*c/h**2] for h in (r, z)])
assert factor(jets.det() - a*c*(r-z)/(r**3*z**3)) == 0


def fiber_length(contact, generators):
    # Basis consists of diagonal t^i up to the contact order, followed by
    # independent coefficients on the two branches, modulo t^5.
    bound = 5
    basis = [(i, (1, 1)) for i in range(contact)]
    basis.extend((i, pair) for i in range(contact, bound) for pair in ((1, 0), (0, 1)))
    columns = []
    for exponent, pair in basis:
        for terms in generators:
            column = [0]*(2*bound)
            for degree, v in terms:
                if exponent + degree < bound:
                    for j in range(2):
                        column[2*(exponent+degree)+j] += pair[j]*v[j]
            columns.append(column)
    return len(basis) - Matrix(columns).rank()


assert fiber_length(1, [[(1, (1, 1))], [(1, (0, 1))]]) == 1
assert fiber_length(1, [[(1, (1, 1))], [(2, (2, 3))]]) == 2
assert fiber_length(2, [[(2, (1, 2))], [(2, (2, 3))]]) == 2
assert fiber_length(2, [[(2, (1, 2))], [(3, (2, 3))]]) == 3
assert fiber_length(2, [[(2, (1, 2))], [(4, (2, 3))]]) == 4
print("PASS: transverse and tangent branch quotients and symbolic second-jet determinant")

# At a separated cusp, before dividing out the order-three input base.
s, alpha, beta, gamma, b, e, f, h, j = symbols("s alpha beta gamma b e f h j")
T0 = alpha*s**2 + beta*s**3 + gamma*s**4
U, V = s**2, c*s**3 + h*s**4
members = [V*(a*T0+b*U+j*V), U*(T0-alpha*U)+V*(d*T0+e*U+f*V)]
coefficients = Matrix([[expand(q).coeff(s, i) for i in (5, 6)] for q in members])
delta, base = a*alpha+b, d*alpha+e
expected = Matrix([[c*delta, c*a*beta+c**2*j+h*delta],
                   [beta+c*base, gamma+c*d*beta+h*base+f*c**2]])
assert (coefficients-expected).applyfunc(expand) == Matrix.zeros(2)
print("PASS: separated cusp fiber matrix from fifth and sixth coefficients")

F0, F3, F11, F4, A3, A11, A4 = symbols("F0 F3 F11 F4 A3 A11 A4")
plane = (F0*beta+F3)/A3
fourth = ((plane*A11-F11)*beta+plane*A4-F4)/F0
assert factor(expand(fourth).coeff(beta, 2)-A11/A3) == 0
quadratic = expand(expected.det().subs(gamma, fourth)).coeff(beta, 2)
assert factor(quadratic-c*(delta*A11/A3-a)) == 0
print("PASS: fourth branch coefficient and the quadratic rank obstruction")
