"""Numerical checks on the low-period K3 lattice arguments.

Coordinates are taken in U^3.  The two E8 summands vanish in these examples.
Quantities called rank in formulas involving r are divided by four.
"""

from fractions import Fraction as F
from itertools import product

from sympy import Matrix, diag, eye

from walsh_lattice import bound, obstructions


HYP = Matrix([[0, 1], [1, 0]])
GRAM = diag(HYP, HYP, HYP)
E, F1, U, V, W, Z = eye(6).columnspace()
H = E + 2*F1
D = W - Z


def pairing(x, y):
    return int(x.dot(GRAM*y))


def euler(a, b):
    r, c, n = a
    t, x, m = b
    return r*m + t*n - pairing(c, x)


def vertex(b, i):
    x = i*H-b
    n, rem = divmod(pairing(x, x)+2, 8)
    assert rem == 0
    return 4, x, n


def smaller_roots():
    """Possible (ordinary rank, positive Euler number, perpendicular norm)."""
    for t in range(1, 4):
        r = F(t, 4)
        for n in range(1, int(r+1/r)+1):
            yield t, n, 2-2*r*(n-r)


def one_node_obstruction():
    """Check the two lifts using the actual rank-two roots on the resolution."""
    z = U-V
    b = z + 2*F1 + 2*W
    root = (2, -z-F1-W, 0)
    def reflect(x):
        return x + pairing(x, z)*z
    result = []
    for lift, w in [(b, root), (reflect(b), (2, reflect(root[1]), 0))]:
        p = vertex(lift, 0)
        two_c = 2*w[1] - p[1]
        assert pairing(H, two_c) == 0
        assert pairing(two_c, two_c) == -2
        assert euler(w, w) == 2
        assert euler(p, w) == 2
        result.append((pairing(lift, z), tuple(two_c)))
    return result


def example(period, singular, n):
    """Return the computed Picard lattice, order and minimum norm."""
    assert period in (1, 2) and singular in (0, 1)
    z = U-n*V
    g = z if period == 2 else E+z
    b = z+2*F1+2*W if period == 2 else g+singular*D
    basis = Matrix.hstack(H, g, *([D]*singular))
    gram = basis.T*GRAM*basis
    h, _, *chain = eye(basis.cols).columnspace()
    assert not obstructions(gram, h, [chain] if chain else [],
                            basis.T*GRAM*b, pairing(b, b))
    # The e-coordinates identify the primitive sublattice with a coordinate
    # lattice. Reduction modulo four suffices to find all possible residues.
    possible = []
    for t in range(1, 5):
        for coefs in product(range(-1, 3), repeat=basis.cols):
            a = basis*Matrix(coefs)
            if all(x % 4 == 0 for x in (a-t*b)):
                # The perpendicular projections of g,D are orthogonal.
                # Coefficients of smallest absolute value minimize the norm.
                norm = F(pairing(H, a)**2, 64)-F(pairing(a, a), 16)
                possible.append((t, norm))
    actual = min(possible)[0]
    assert actual == period
    width = min(value for t, value in possible if t < 4)
    assert all(vertex(b, i)[0] == 4 for i in range(4))
    return tuple(gram), actual, width


def factors():
    """Universal extension and stable factor bounds in the two cases."""
    for n, target, deg in ((4, 1, 4), (6, 3, 8)):
        mu, nu = F(deg, target), F(deg, n-target)
        assert mu*nu/8 < 1
        # Above these ranks the integral upper bounds only decrease.
        for r in range(1, 10):
            for d in range(1, deg):
                if d <= nu*r:
                    assert bound(r, d) <= nu*d/8
        if n == 6:
            for r, d in product(range(1, 5), range(9)):
                if d <= mu*r:
                    assert bound(r, d) <= r
                    if bound(r, d) == r:
                        assert (r, d) in {(1, 0), (3, 8)}
        yield n, mu, nu, mu*nu/8


if __name__ == "__main__":
    for row in smaller_roots():
        print("root", *row)
    for row in factors():
        print("evaluation", *row)
    for p, s in product((2, 1), range(2)):
        n0 = 5 if p == 2 else 17 + 3*s
        for n in (n0, n0+4):
            _, actual, width = example(p, s, n)
            print("period", actual, "nodes", s, "N", n, "minimum", width)
    print("excluded", one_node_obstruction())
