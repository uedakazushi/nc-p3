"""Square-residue and addition identities for dual (1,2) polarizations."""
import sympy as sp


def cross_ratio(values):
    a, b, c, d = values
    return (a-c)*(b-d)/((a-d)*(b-c))


def addition():
    """Parameterize z0*z1*z2*z3=e^2 before taking the residual root."""
    a, b, c, e, x = sp.symbols("a b c e x")
    d = e**2/(a*b*c)
    roots = a, b, c, d
    f = (x-a)*(x-e/a)
    residual = sp.Poly(sp.cancel((f*f-sp.prod(x-t for t in roots))/(x*(x-a))), x)
    assert residual.degree() == 1
    extra = -residual.nth(0)/residual.nth(1)
    left = cross_ratio((extra, b, c, d))
    right = cross_ratio(tuple(t+e/t for t in roots))
    return sp.factor(left-right)


def residues():
    """Quadratic differential, using x=z^(1/2) or z^(-1/2)."""
    x, z, e = sp.symbols("x z e")
    roots = sp.symbols("a:4", nonzero=True)
    y2 = z*sp.prod(z-r for r in roots)
    coeff = (z*z+e)**2/(z*y2)
    return tuple(sp.cancel(x*x*coeff.subs(z, w)*sp.diff(w, x)**2).subs(x, 0)
                 for w in (x**2, x**-2))


def multiplicities(roots):
    d = sp.sqrt(sp.prod(roots))
    return [len(set(sp.cancel(z+e/z) for z in roots)) for e in (d, -d)]


if __name__ == "__main__":
    print("residues", residues())
    print("addition discrepancy", addition())
    print("distinct images", [multiplicities(t) for t in
                              [(1, 2, 3, 5), (1, 2, 3, 6), (1, -1, 2, -2)]])
