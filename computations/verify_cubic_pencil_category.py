"""Exact checks for the inverse of the central pencil construction."""
import sympy as sp

from cubic_pencil_category import (x, y, z, t, variables, relations, pencil,
                                   smooth, _derivatives)


def check_changes():
    # Arbitrary cubic and shear, with both volume and constant changes.
    from cubic_pencil_category import monomials
    values = sp.symbols('c:19')
    g = sum(a*m for a, m in zip(values, monomials))
    a, b, c, h, omega = sp.symbols('a b c h omega')
    for M in (sp.Matrix([[1, 0, 0, a], [0, 1, 0, b], [0, 0, 1, c], [0, 0, 0, h]]),
              sp.Matrix([[2, -1, 0, 1], [0, 1, 2, 3], [1, 2, -1, 1], [0, 0, 0, 3]])):
        A = M[:3, :3]
        assert A.det() != 0
        w = dict(zip(variables, M*sp.Matrix(variables)))
        transformed = g.xreplace(w)+17*t**3
        diff = (_derivatives(transformed, A.det()*omega)
                -sp.kronecker_product(M.T, M.T)*_derivatives(g, omega)*A)
        for col in diff.T.tolist():
            mat = sp.Matrix(4, 4, col).applyfunc(sp.expand)
            assert mat[:3, :3].is_zero_matrix and (mat+mat.T).is_zero_matrix
    print('All nineteen coefficients, volume, shear, two frames and pencil change verified')


def verify():
    check_changes()
    f = x**3+y**3+z**3
    for form, value in ((f, 1), (f-6*x*y*z, 0), (6*x*y*z, 0), (x**3, 3)):
        g = form+t*(x*y+y*z-z**2)+t**2*(x+3*y)+5*t**3
        r = relations(g, value)
        h, omega = pencil(r*(sp.eye(6)+sp.ones(6)))
        assert sp.expand(omega*(g-5*t**3)-value*h) == 0
        assert h == pencil(relations(g+17*t**3, value))[0]
        assert r.row_join(relations(h, omega)).rank() == 6
        print('Plane', form, 'smooth', smooth(g), 'residue numerator', omega)
    for g, value in ((f, 0), (x**3, 0), (6*x*y*z, 1), (6*x*y*z, -1)):
        try:
            relations(g, value)
        except ValueError as exc:
            assert 'polar' in str(exc)
        else:
            raise AssertionError('Rank-one polar was accepted')
    print('Four singular polar tests rejected')


if __name__ == '__main__':
    verify()
