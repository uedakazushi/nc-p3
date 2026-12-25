"""Avoiding the exceptional values of the elliptic difference map."""
from sympy import factor, prod

from reflection_residual import J, R, T, d, value
from reflection_residual_curve import branch


def bad(z):
    return [z, z**2/(2-z), z/(2-z), z*(z+1)/2]


def cross():
    return factor(prod(v-w for v in bad(d) for w in bad(-d)))


def predicted():
    a = d**2
    return d**18*(a-9)**2*(a*a-a+16)*(a*a+3*a+4)**2/(a-4)**8


def fixed_differences():
    j_inf = J[0, 0]/J[1, 0]
    return [value(T, value(J, 0)), value(T*R, value(J, d*d)),
            factor(j_inf), value(R, value(J, 1))]


if __name__ == "__main__":
    print("two-torsion", fixed_differences())
    print("ramification", branch)
    print("cross product", cross())
