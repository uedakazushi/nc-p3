"""Count bitangent pairs of the Fermat plane quartic exactly."""
from itertools import product
import sympy as sp


def lines():
    # In each chart the third coordinate is eliminated.  Exponents are
    # of i for ordinary tangencies and of exp(pi*i/4) for fourfold ones.
    x, y = sp.symbols("x y")
    ordinary = {}
    for a, b in product(range(4), repeat=2):
        v = sp.I**a*y
        w = -(x+v)/sp.I**b
        q = x**2+x*v+v**2
        assert sp.expand(x**4+y**4+w**4 - 2*q**2) == 0
        assert sp.discriminant(q.subs(y, 1), x) != 0
        ordinary[a, b] = a, (b+2) % 4

    contact = {}
    for chart, i in product(range(3), (1, 3, 5, 7)):
        # The chart omits respectively z,x,y.  The other two coordinates
        # have ratio exp(pi*i/4), so the residual polynomial is t^4.
        a = ((1+sp.I)/sp.sqrt(2))**i
        assert sp.expand(x**4+(a*x)**4+y**4) == y**4
        contact[chart, i] = chart, i if chart == 0 else (i+4) % 8
    return ordinary, contact


def involution_counts(mapping):
    assert all(mapping[v] == u for u, v in mapping.items())
    fixed = sum(u == v for u, v in mapping.items())
    return fixed, (len(mapping)-fixed)//2


def genus_defect(multiplier, genus):
    return 1+2*multiplier**2-genus


if __name__ == "__main__":
    print("fixed and paired", [involution_counts(m) for m in lines()])
    print("defects", genus_defect(4, 3), genus_defect(2, 2))
