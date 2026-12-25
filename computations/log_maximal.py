"""The two local length-four limits and the exchange of the two parameter curves."""
from sympy import cancel, expand, prod, symbols

x, y, h, t, a, c, v = symbols("x y h t a c eta")


def local_algebras(i):
    if i not in (-1, 1):
        raise ValueError("choose a sign")
    curvilinear = (x-i*h)*(x+i*h)**2/(4*h**2)
    planar = (1+i*x/h)*y/2
    return expand(curvilinear), expand(planar)


def socles(i):
    f, g = local_algebras(i)
    return f.coeff(x, 3), g.coeff(x).coeff(y)


def pair(A=a, C=c, triple=v):
    u = (A, C, -A-C)
    r4 = triple*t**3*prod(u)
    first = [t*p-r4/3 for p in u]
    ratio = cancel(r4/prod(p+r4/3 for p in first))
    return tuple(cancel(q/t).subs(t, 0) for q in [*first, r4]), ratio


if __name__ == "__main__":
    print("Values on socles", [socles(i) for i in (1, -1)])
    print("Two simultaneous limits", pair())
