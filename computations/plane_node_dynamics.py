"""Recover the return map by splitting a binary quintic into its two parities."""
import sympy as sp

a, b, x, y = sp.symbols("a b x y")


def return_map(quintic):
    n, d = sp.S.Zero, sp.S.Zero
    for (i, j), c in sp.Poly(quintic, a, b).terms():
        assert i+j == 5
        term = c*x**(i//2)*y**(j//2)
        if i % 2:
            d += term
        else:
            n -= term
    return n, d


def fixed(quintic):
    n, d = return_map(quintic)
    return sp.factor(y*n*n-x*d*d)


def discrepancy(quintic):
    return sp.expand(fixed(quintic).subs({x: a*a, y: b*b})-
                     quintic*quintic.subs(a, -a))


def multipliers(roots):
    n, d = return_map(sp.prod(a-r*b for r in roots))
    r = (n/d).subs(y, 1)
    f = sp.diff(r*r, x)
    g = sp.diff(r.subs(x, x*x), x)
    return [(sp.cancel(f.subs(x, v*v)), sp.cancel(g.subs(x, v))) for v in roots]


if __name__ == "__main__":
    for q in (sp.prod(a-i*b for i in range(1, 6)), a*b*(a-b)*(a-2*b)*(a-4*b)):
        print("return map", return_map(q))
        print("fixed", fixed(q), "norm discrepancy", discrepancy(q))
    print("paired multipliers", multipliers(range(1, 6)))
