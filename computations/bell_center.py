"""The two alternating cross relations and the four endpoint quadrics."""
from sympy import Matrix, diag, eye, factor, kronecker_product, symbols, zeros


U, A, B = symbols("u a b")


def arms(u=U, double=False):
    """Four pure tensors in the order of the four connecting lines."""
    def points(t):
        return [Matrix(v) for v in ((0, 1), (1, 0), (1, 1), (1, t))]
    left = points(2 if double else u)
    right = left[:2]*2 if double else points(2-u)
    return Matrix.hstack(*(kronecker_product(x, y) for x, y in zip(left, right)))


def crossings(u=U, double=False, opposite=False):
    e = arms(u, double).as_mutable()
    if opposite:
        e.row_swap(1, 2)
    signs = ((1, 1, -1, -1), (-1, 1, 1, -1))
    return [(e*diag(*s)*e.inv()).applyfunc(factor) for s in signs]


def blocks(t):
    v = kronecker_product(Matrix([A, B]), eye(2))
    return [(t[i:i+2, :]*v).applyfunc(factor) for i in (0, 2)]


def clean(m):
    return m.applyfunc(factor)


def verify(double=False, opposite=False):
    """Return the obstruction to repeating a partition, then check alternation."""
    ts = crossings(double=double, opposite=opposite)
    if double and opposite:
        s, r = 0, 0
    else:
        s, r = 1, (2 if double else 2-U if opposite else U)
    result = []
    for i in (0, 1):
        x, y = blocks(ts[i])
        z, w = blocks(ts[1-i])
        result.append(clean(x*y-y*x))
        assert clean(w*x-z*y) == zeros(2)
        assert clean(z*(x-s*y)-A*(A-s*B)*eye(2)) == zeros(2)
        assert clean(w*(y-r*x)+B*(B-r*A)*eye(2)) == zeros(2)
    return result


if __name__ == "__main__":
    for special in (False, True):
        for reverse in (False, True):
            obstructions = verify(special, reverse)
            print("two triple points", special, "opposite", reverse,
                  "repetition obstruction", [m != zeros(2) for m in obstructions])
    print("arms determinant", arms().det(), arms(double=True).det())
