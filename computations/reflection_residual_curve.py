"""The degree-four difference map on the curve of residual pairs."""
from sympy import Poly, QQ, cancel, factor, fraction, prod

from reflection_residual import J, R, d, fixed, p, value

double = (p**2-d**2)**2/(4*p*(p-1)*(p-d**2))
branch = (d/(2-d), d*(d+1)/2)


def checks():
    field = QQ.frac_field(d)
    for matrix, function, image in [(J, double, branch[0]),
                                     (R*J, value(R, double), branch[1])]:
        num, den = fraction(cancel(function-image))
        eq = Poly(fixed(matrix), p, domain=field)
        yield (Poly(num, p, domain=field).rem(eq).is_zero,
               Poly(den, p, domain=field).gcd(eq).degree() == 0)


def branch_locus():
    # Homogeneous determinants of every cross pair of branch points.
    B = [(1, 0), (0, 1), (1, 1), (d*d, 1)]
    return factor(prod(x*(J[1, 0]*w+J[1, 1]*z)-y*(J[0, 0]*w+J[0, 1]*z)
                       for x, y in B for w, z in B))


if __name__ == "__main__":
    print("resultant", branch_locus())
    print("images", branch, list(checks()))
