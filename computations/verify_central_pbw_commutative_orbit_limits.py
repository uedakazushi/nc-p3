"""Check explicit orbit limits among the known commutative attraction graphs."""

from sympy import Matrix, Poly, diag, symbols, sympify

from verify_central_pbw_commutative_jacobian_limits import PAIRS, SYMMETRIC_PAIRS, VARIABLES, brackets
from verify_central_pbw_commutative_rank_six_limit import transform


def check():
    x, y, z, w = VARIABLES
    t = symbols("t", nonzero=True)
    quadruple = [0, x*y, x*z, -y*y, -y*z, -y*w+x*x]
    singular = [0, x*y, x*z, -y*y, -y*z, -y*w]
    fourth = brackets(x*z, x*w-y*z)
    third = brackets(x*z, x*w)
    alternate_quadruple = [x*x, 0, x*z+x*y, x*z, x*w+y*z, -z*z-y*z]

    limits = [
        (quadruple, diag(t, 1, 1, 1), singular),
        (alternate_quadruple, diag(1, 1, 1/t, 1/t), fourth),
        (fourth, diag(1, 1, 1, 1/t), third),
    ]
    for graph, basis, expected in limits:
        image = transform(graph, basis)
        assert all(v.is_polynomial(t) for v in image)
        assert [v.subs(t, 0) for v in image] == expected


def orbit_dimension(graph):
    """Rank of the differential of simultaneous linear basis change."""
    monomials = [VARIABLES[i]*VARIABLES[j] for i, j in SYMMETRIC_PAIRS]
    columns = []
    for i in range(4):
        for j in range(4):
            image = []
            for (k, l), polynomial in zip(PAIRS, graph):
                value = sympify(polynomial).diff(VARIABLES[i])*VARIABLES[j]
                if i == k and j != l:
                    value -= graph[PAIRS.index(tuple(sorted((j, l))))]*(1 if j < l else -1)
                if i == l and j != k:
                    value -= graph[PAIRS.index(tuple(sorted((k, j))))]*(1 if k < j else -1)
                image.append(Poly(value, *VARIABLES))
            columns.append(Matrix([value.coeff_monomial(m) for value in image for m in monomials]))
    return Matrix.hstack(*columns).rank()


def check_rank_six():
    x, y, z, w = VARIABLES
    t = symbols("t", nonzero=True)
    quadruple = [
        -4*x*x, 4*x*y, 4*x*z-4*y*y, -4*x*z,
        -4*x*w+4*y*z, 4*y*w-4*z*z-64*x*x,
    ]
    triple = [x*x, x*y, y*z, x*z, x*w+z*z, y*w-x*y/16]
    assert orbit_dimension(quadruple) == 14
    assert orbit_dimension(triple) == 15
    r = 1/t
    basis = Matrix([
        [1, 0, 0, 0],
        [r, 1, 0, 0],
        [r**2/2, r, 1, 0],
        [r**4/8, r**3/2, 3*r**2/2, r],
    ])
    image = transform(triple, basis)
    assert image == [
        x*x, x*y, x*z+y*y+t*y*z, x*z,
        x*w+y*z+t*z*z, y*w-z*z-x*x/16-t*x*y/16,
    ]
    assert [value.subs(t, 0) for value in image] == transform(quadruple, diag(-1,4,16,64))

    limits = [
        (quadruple, diag(t,t,t,1), [-4*x*x,4*x*y,0,-4*x*z,-4*x*w,4*y*w]),
        (triple, diag(t,t,t,1), [x*x,x*y,0,x*z,x*w,y*w]),
        (quadruple, diag(t,t,1,1), [-4*x*x,0,4*x*z,-4*x*z,-4*x*w+4*y*z,-4*z*z]),
    ]
    for graph, basis, expected in limits:
        image = transform(graph, basis)
        assert all(value.is_polynomial(t) for value in image)
        assert [value.subs(t, 0) for value in image] == expected


if __name__ == "__main__":
    check()
    check_rank_six()
    print("The orbit dimensions and explicit limits are verified.")
