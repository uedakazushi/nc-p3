"""Degree-two elliptic directions and the Fricke involution."""
from itertools import product

import sympy as sp


def isogeny():
    x, a, b, z = sp.symbols("x a b z")
    f = x**3+a*x*x+b*x
    u = x+a+b/x
    # Quotient by (0,0), via u and y*du/dx.
    assert sp.cancel(f*u.diff(x)**2-u*(u*u-2*a*u+a*a-4*b)) == 0
    assert sp.cancel(u.subs(x, b/x)-u) == 0
    w = 4*z/(z-4)
    assert sp.cancel(w.subs(z, a**2/b)-4*a**2/(a**2-4*b)) == 0
    assert sp.cancel(w.subs(z, w)-z) == 0
    return w, sp.factor(sp.together(w-z).as_numer_denom()[0])


def directions():
    return [(a, b, d) for a, b, d in product(range(3), range(3), (1, 2))
            if a+b == d and (a*b or d == 1)]


def graphs(unit):
    # Orbits on E[2] under origin-preserving units modulo sign.
    pts = {(0, 1), (1, 0), (1, 1)}

    def act(x):
        a, b = x
        if unit == 2:
            return b, a
        if unit == 3:
            return b, a ^ b
        return a, b

    result = {}
    for p in pts:
        keys = {p}
        for x in pts:
            v = x
            for _ in range(unit):
                if v == p:
                    keys.add(x)
                v = act(v)
        v = p
        fixes = 0
        for _ in range(unit):
            fixes += int(v == p)
            v = act(v)
        assert len(keys)*fixes == unit
        result[p] = 1+fixes
    return result


if __name__ == "__main__":
    print(isogeny(), directions())
    for order in (1, 2, 3):
        print(order, graphs(order))
