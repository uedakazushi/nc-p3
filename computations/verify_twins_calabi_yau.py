"""Chern and intersection arithmetic for the elliptic quintic pencil."""
from sympy import Matrix, expand, prod, symbols


def blowup_coefficients():
    """Universal total Chern ratio, reduced by products on the curve."""
    exceptional, t = symbols("F t")
    roots = symbols("a b c")
    f = exceptional*t
    # 1 - f/(1+t*root), modulo terms with two classes from the curve.
    ratio = (1+f)*prod(1-f+t*f*r for r in roots)
    coefficients = []
    for k in range(1, 4):
        term = expand(ratio).coeff(t, k)
        constant = term.subs(dict.fromkeys(roots, 0))
        linear = [term.coeff(r).subs(dict.fromkeys(roots, 0)) for r in roots]
        assert linear[0] == linear[1] == linear[2]
        coefficients.append(expand(constant+symbols("n")*linear[0]))
    return tuple(coefficients)


def euler_terms():
    """Change of the two Chern integrals per unit of anticanonical degree."""
    f, h, n, c2, c3 = symbols("F h n c2 c3")
    r1, r2, r3 = blowup_coefficients()
    first = h+r1
    second = c2+h*r1+r2
    third = c3+c2*r1+h*r2+r3

    def change(term):
        # Only F^4, h F^3, n F^3 survive; each contributes one unit.
        term = expand(term)
        return term.coeff(f, 4)+term.coeff(f, 3).subs({h: 1, n: 1})

    return change(first*third), change(first**2*second)


def intersection():
    """Gram matrix with a hyperplane in the basis H, F, G, scroll."""
    return Matrix([[5, 0, 0, 5], [0, -10, 0, 5],
                   [0, 0, -10, 5], [5, 5, 5, -5]])


if __name__ == "__main__":
    print("Chern ratio:", blowup_coefficients())
    x, y = euler_terms()
    print("Euler change per unit:", x-y)
    print("Euler number:", -200+2*25*(x-y))
    print("Intersection determinant:", intersection().det())
