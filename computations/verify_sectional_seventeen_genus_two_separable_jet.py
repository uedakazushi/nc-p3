"""Exact gcd checks for the separable jet and both degree-two base profiles."""
import sympy as sp

s, t, u, v = sp.symbols("s t u v")


def check(forms, expected):
    matrix = sp.Matrix(forms).jacobian((s, t))
    minors = list(matrix[:, 0].cross(matrix[:, 1]))
    assert sp.Poly(sp.gcd_list(minors), u, v).monic() == sp.Poly(expected, u, v).monic()


def verify():
    # q row su, isotropic direction u=0, remaining rows determine the S=0 slice.
    check((s*u, s*v + t*u, t*v), 1)
    check((s*u, s*v, t*v), v)
    # Fixed image plane with two independent rows, still of degree two.
    check((0, s*u + t*v, s*v + t*u), u*u-v*v)
    # With q row su and nonisotropic u=0, the base divisor can split,
    # be a double point, or come from a whole ruling on the exceptional.
    check((s*u, s*u+t*v, 0), u*v)
    check((s*u, s*v+t*u, 0), u*u)
    check((s*u, t*u, 0), u*u)
    assert sp.groebner((s*u, s+u), s, u).reduce(u*u)[1] == 0
    assert sp.groebner((s*u, s+u), s, u).reduce(u)[1] != 0


if __name__ == "__main__":
    verify()
    print("Separable-jet ranks, binary gcds and double-point local algebra verified")
