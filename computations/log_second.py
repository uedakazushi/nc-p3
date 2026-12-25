"""The ideal at six concurrent lines and the second geometric quotient."""
from sympy import cancel, factor, prod, symbols

x, y, z, h = symbols("x y z h")
r = (x, y, z, -x-y-z)
P = prod(r)
M = tuple(cancel(P/v) for v in r)


def coords(i, j, k):
    return M[i]**4, P*M[i]**2, P**2*r[j]*r[k]


def anchor(i):
    a, b, _ = coords(i, i, i)
    return cancel(b/a)


def center(a, b):
    c = -a-b
    v = h*a*b*c
    return (a-v/3, b-v/3, c-v/3, v)


def forward():
    s = center(x, y)
    return factor(s[3]/prod(s[:3]))


def inverse():
    p = center(x, y)
    v = forward()
    return cancel(v/prod(1+v*p[i]*p[(i+1) % 3]/3 for i in range(3)))


def orders(weights):
    """Valuations of the three groups on a monomial arc."""
    d = sum(weights)
    return ([4*(d-t) for t in weights], [d+2*(d-t) for t in weights],
            [2*d+2*t for t in weights])


if __name__ == "__main__":
    print("Triple chart", forward(), inverse())
    for v in [(1, 1, 1, k) for k in range(1, 5)]:
        print(v, orders(v))
