"""The diagonal infinitesimal symmetries of the four elliptic parameters."""
from functools import lru_cache
from itertools import permutations
import sympy as sp

from ore_iterates import d, u, pair

p = sp.Symbol("p")
PT = {d: 1, u: 0}


@lru_cache(None)
def jets():
    r = sp.Matrix([sp.cancel(a/b) for a, b in map(pair, range(1, 5))])
    h = r.row_join(r.diff(d)).row_join(r.diff(u))
    normal = [(-1)**i*sp.factor(h.extract([j for j in range(4) if i != j], range(3)).det())
              for i in range(4)]

    def column(n, y):
        a, b = n.subs(PT), y.subs(PT)

        def derivatives(z):
            f = n.diff(z).subs(PT)
            g = y.diff(z).subs(PT)/b
            second = n.diff(z, 2).subs(PT)+2*p*f*g
            second += p*a*y.diff(z, 2).subs(PT)/b+p*(p-1)*a*g*g
            return f+p*a*g, second

        nd, ndd = derivatives(d)
        nu, nuu = derivatives(u)
        return a, nd, nu, ndd, nuu

    return sp.Matrix([column(n, y) for n, y in zip(normal, r)]).T.expand()


def minors():
    m = jets()
    return [sp.factor(m.extract(s, range(4)).det(method="domain-ge"))
            for s in [(0, 1, 2, 3), (0, 2, 3, 4)]]


def eliminant(x, y, z, w):
    m = y-x
    f = x*(z-x)*(1-u)**2-m*(y+2*u*x)
    g = x**2*(w-y)*(1-2*u)**2-y*m*(m+4*u*x)
    return sp.resultant(f, g, u)


def survivors():
    return [q for q in permutations(range(1, 5)) if eliminant(*q) == 0]


if __name__ == "__main__":
    print("minors", minors())
    print("leading minor for exponent one", jets().subs(p, 1)[:3, :3].det())
    print("permutations with zero resultant", survivors())
