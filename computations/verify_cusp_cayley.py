"""Exact equations for the cusp Pryms and the two presentations of the Cayley surface."""
from itertools import combinations
from sympy import cancel, expand, prod, symbols


def fricke():
    c, t, y = symbols("c t y")
    u = 2 - y - t**2
    target = u*(u**2 - 4*u + 2-c)
    source = y**2 - t**4 + 4*t**2 - 2-c
    R = 16/(2-c) - 2
    return (expand(-2*t**2*u**2 - target + u*source),
            cancel(2*(R+6)/(R-2) - R.subs(c, -c)))


def hadamard():
    w, R, S, T = symbols("w R S T")
    x = (2*w+R+S+T, 2*w+R-S-T, 2*w-R+S-T, 2*w-R-S+T)
    e3 = sum(prod(c) for c in combinations(x, 3))
    rhs = 8*(4*w**3 - w*(R**2+S**2+T**2) + R*S*T)
    sums = tuple(expand(-(x[0]+v)*(4*w-2*d) - 4*(d**2-4*w**2))
                 for v, d in zip(x[1:], (R, S, T)))
    return (expand(e3-rhs), *sums)


def branch_evaluations():
    r, s = symbols("r s")
    # The ordered triple after squaring is (1,r^2,s^2).
    b = (1-s**2)/(r**2-s**2)
    a = b*r**2
    R, S, T = (x+1/x for x in (r, s, s/r))
    return (cancel(R**2 + S**2 + T**2 - R*S*T - 4),
            cancel((R**2 - 4) - (1-a)*(1-b)*(T**2-4)),
            cancel((S**2 - 4) - a*b*(T**2-4)))
