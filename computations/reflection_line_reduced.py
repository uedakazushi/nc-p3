"""Normal forms for dual contacts and recovery of the complete-intersection model."""

import sympy as sp

a, b, t, n = sp.symbols("a b t n")


def cusp():
    return sp.discriminant(t**3+a*t+b, t)


def hilbert(d, m):
    """Number of degree m forms modulo a regular sequence of degrees 2, d."""
    def forms(l):
        return sp.binomial(l+5, 5) if l >= 0 else 0
    return forms(m)-forms(m-2)-forms(m-d)+forms(m-2-d)


def polynomial(d):
    def forms(k):
        return sp.prod(k+i for i in range(1, 6))/120
    return sp.expand(forms(n)-forms(n-2)-forms(n-d)+forms(n-2-d))


def cone_incidence():
    """Cone x*z=y^2 with vertex e_4 cut by w=0 and y=0."""
    x, y, z, w = sp.symbols("x y z w")
    quadric = x*z - y**2
    # A hyperplane A*x + B*y + C*z + D*w is tangent along [1:u:u^2:w].
    tangent = sp.Matrix([quadric.diff(v) for v in [x, y, z, w]]).subs(
        {x: 1, y: t, z: t*t})
    # Each generator cut by y=0 is spanned by the vertex and e_1 or e_3.
    dual_lines = []
    for i in [0, 2]:
        pair = sp.eye(4)[:, [3, i]]
        dual_lines.append(sp.Matrix.hstack(*pair.T.nullspace()))
    return tangent, dual_lines


if __name__ == '__main__':
    print('Dual cusp:', cusp())
    print('Dimensions:', [(d, hilbert(d, 1), hilbert(d, 2)) for d in range(6, 13)])
    direction, lines = cone_incidence()
    print('Dual span:', sp.Matrix.hstack(*lines).rank(), list(direction))
