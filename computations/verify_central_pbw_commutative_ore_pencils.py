"""Verify the commutator ranks and discriminants of the four Ore pencils."""

from sympy import Matrix, Poly, diff, expand, hessian, symbols


def check():
    x, y, z, a, b = symbols("x y z a b")
    variables = (x, y, z)
    pencils = (
        (x*x+y*y+z*z, y*y+2*z*z, a*(a+b)*(a+2*b)),
        (2*x*y+z*z, y*y+z*z, -a*a*(a+b)),
        (2*x*z+y*y, 2*y*z, -a**3),
        (x*y, x*z, 0),
    )
    for first, second, discriminant in pencils:
        grad_first = Matrix([diff(first, v) for v in variables])
        grad_second = Matrix([diff(second, v) for v in variables])
        derivation = grad_first.cross(grad_second)
        monomials = (x*x, x*y, x*z, y*y, y*z, z*z)
        coefficients = Matrix([
            [Poly(component, *variables).coeff_monomial(m) for m in monomials]
            for component in derivation
        ])
        assert coefficients.rank() == 3
        assert sum(diff(component, v) for component, v in zip(derivation, variables)) == 0
        assert grad_first.dot(derivation).expand() == grad_second.dot(derivation).expand() == 0
        gram = hessian(a*first+b*second, variables) / 2
        assert expand(gram.det() - discriminant) == 0


if __name__ == "__main__":
    check()
    print("Four Ore pencil ranks and discriminants verified.")
