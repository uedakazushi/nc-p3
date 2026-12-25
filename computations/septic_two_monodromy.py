"""Square classes and distinguishing divisors for the nine marked covers."""
import sympy as sp

a, s, t = sp.symbols("a s t")


def polynomials(x, y, z):
    d = y*z-x*(y+z-1)
    g = -x*(y*y+y*z+z*z-y-z)+y*z*(y+z-1)
    h = -x*(y*y+y*z+z*z-2*y-2*z+1)+y*z*(y+z-2)
    return d, g, h


def formula():
    c = s*t/(s+t-1)
    e, f = -1/c, 1/(1-c)
    x, v, w = (1/(z-c) for z in (a, s, t))
    assert sp.cancel(v*w-e*f) == 0
    chi = sp.factor(-(x-v)*(x-w)/(v+w-e-f))
    d, g, h = polynomials(a, s, t)
    assert sp.cancel(chi+(s-a)*(t-a)*(s+t-1)/d**2) == 0
    value = sp.factor(chi*(chi-e)*(chi-f)/(x*(x-e)*(x-f)))
    model = (s-a)*(t-a)*g*h/((s+t-1)**2*d**3)
    return sp.cancel(value-model)


def normalize(f):
    return sp.Poly(f, a, s, t).monic().as_expr()


def divisors():
    special, supports = [], []
    for x, y, z in ((a, s, t), (s, t, a), (t, a, s)):
        for move in (lambda u: u, lambda u: 1/u, lambda u: u/(u-1)):
            r, v, w = map(move, (x, y, z))
            d, g, h = polynomials(r, v, w)
            key = normalize(sp.cancel(d).as_numer_denom()[0])
            special.append(key)
            odd = set()
            for f in (v-r, w-r, d, g, h):
                for term in sp.cancel(f).as_numer_denom():
                    for p, power in sp.factor_list(term)[1]:
                        if power % 2:
                            odd.symmetric_difference_update({normalize(p)})
            supports.append(odd)
    return sp.Matrix([[int(p in roots) for p in special] for roots in supports])


if __name__ == "__main__":
    print("square class discrepancy", formula())
    parity = divisors()
    print("distinguished divisors", parity.tolist())
    print("order of the permutation group", 2**parity.rank()*36)
