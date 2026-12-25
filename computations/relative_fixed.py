"""A rank two Schur obstruction which first appears at order three."""
from sympy import Matrix, cancel, eye, symbols, zeros


T = symbols("t")
SKEW = Matrix([[0, 1], [-1, 0]])


def block(t, b):
    """Solve for the three symmetric coefficients in a transverse web."""
    a = eye(2) + t*SKEW
    cross = -t**2*b.T*a.inv()*b
    symmetric = ((cross + cross.T)/2).applyfunc(cancel)
    return a.row_join(t*b).col_join((-t*b.T).row_join(symmetric))


def schur(m):
    return (m[2:, 2:] - m[2:, :2]*m[:2, :2].inv()*m[:2, 2:]).applyfunc(cancel)


def obstruction(b):
    return schur(block(T, b))[0, 1]


if __name__ == "__main__":
    for change in (eye(2), Matrix([[1, 3], [2, 5]]), Matrix([[1, 2], [2, 4]])):
        print("determinant, obstruction", change.det(), obstruction(change))
    assert schur(block(0, eye(2))) == zeros(2)
