"""Planar spectral ratios and explicit fivefold limits, over Q."""
from sympy import Matrix, Symbol, diag, expand, eye, simplify, symbols, zeros

from verify_pullback_intersections import exceptional, logarithmic, rational, t, x, y

a, b, s, r = symbols("a b s r")


def check_zero(m):
    assert all(simplify(u) == 0 for u in m), m


def spectra():
    alpha = exceptional([t, x, y, a*t+b*x]) / 4
    for chart, point, rule, ratio in (
        (t, (r, r**2/2), {a: r**3/6-b*r}, (25, 6)),
        (t, (-3*a/(2*b), b), {}, (0, 1)),
        (x, (0, r), {b: r**2/2}, (-1, 2)),
        (y, (0, 0), {}, (9, 2)),
    ):
        coords = [v for v in (t, x, y) if v != chart]
        f = Matrix([u for u, v in zip(alpha, (t, x, y)) if v != chart]).subs(chart, 1)
        variables = dict(zip(coords, point))
        check_zero(f.subs(variables).subs(rule))
        j = f.jacobian(coords).subs(variables).subs(rule)
        assert simplify(j.det()) != 0
        p, q = ratio
        assert simplify(q*(j[1, 0]-j[0, 1])**2-p*j.det()) == 0


def first(m, n):
    return m.applyfunc(lambda u: expand(u).coeff(s, n))


def central_plane():
    form = rational(t, x**3+t*x*y, 3)
    four = [t+s*i*x-s**2*i**2*y/3 for i in range(4)]
    three = [t, t+s*x, t**2+3*s*t*x+3*s**2*x**2-s**3*x*y]
    for value, multiplier in ((logarithmic(four, [-1, 3, -3, 1]), -2),
                              (logarithmic(three, [1, -3, 1]), 1)):
        for n in range(3):
            check_zero(first(value, n))
        check_zero(first(value, 3)-multiplier*form)
    plane = exceptional([t, x, s*t-y/3, s*x])
    check_zero(first(plane, 1)-8*form/3)
    assert all(expand(u).as_poly(s).degree() <= 1 for u in plane)


def translations():
    # Matrices on the column (t,x,y,z). N^2 here is a linear operator.
    d = diag(-5, -1, 3, 7)
    n = zeros(4)
    for j in range(3):
        n[j+1, j] = 1
    shear = eye(4)+n*n
    scale = diag(1, s, s, s**2)
    new_d = s*scale.inv()*shear.inv()*d*shear*scale/8
    new_n = s*scale.inv()*n*scale
    z = Symbol("z")
    v = Matrix([t, x, y, z])
    check_zero((new_d*v).applyfunc(lambda u: u.limit(s, 0))-Matrix([0, 0, t, x]))
    check_zero((new_n*v).applyfunc(lambda u: u.limit(s, 0))-Matrix([0, t, 0, y]))


if __name__ == "__main__":
    spectra()
    central_plane()
    translations()
    print("PASS: four singularity types and three planar and one spatial limits")
