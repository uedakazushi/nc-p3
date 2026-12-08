"""Check explicit orbit limits among the known commutative attraction graphs."""

from sympy import diag, symbols

from verify_central_pbw_commutative_jacobian_limits import VARIABLES, brackets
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


if __name__ == "__main__":
    check()
    print("The rank-five and rank-four orbit limits are verified.")
