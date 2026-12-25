"""The marked elliptic curves of the first six cone iterates."""
import sympy as sp

u, v, d, l, k = sp.symbols("u v d L K")
TOTAL = (3*d+7)/(d+2)
PRODUCT = (-d*d-2*d+1)/(2*(d+2))
Q = 3*d**4+23*d**3+68*d**2+89*d+43


def trace(n, x):
    a, b = sp.Integer(2), x
    for _ in range(n):
        a, b = b, sp.expand(x*b-a)
    return a


def pair(n):
    f = sp.cancel((trace(n, l)-trace(n, k))/(l-k))
    g = f.subs(k, 2)
    args = {l: 1/u-2, k: 2+d/u}
    a, b = [sp.cancel(u**(n-1)*h.subs(args)) for h in (f, g)]
    assert a.is_polynomial(u, d) and b.is_polynomial(u, d)
    assert sp.gcd(a, b) == 1 and b.subs(u, 0) == 1
    return a, b


def difference(n):
    a, b = pair(n)
    h = sp.cancel((a*b.subs(u, v)-b*a.subs(u, v))/(u-v))
    p, remainder, sub = sp.symmetrize(h, u, v, formal=True)
    assert remainder == 0
    return sp.factor(p.subs({sub[0][0]: TOTAL, sub[1][0]: PRODUCT}))


def verify():
    h = 2*(d+2)*u**2-2*(3*d+7)*u-d*d-2*d+1
    for n in range(1, 7):
        for p in pair(n):
            assert sp.gcd(sp.resultant(h, p, u), Q) == 1
    disc = sp.factor(TOTAL**2-4*PRODUCT)
    assert sp.gcd(Q, d*(d+1)*(d+2)*(d+3)*(2*d+5)*(2*d+3)) == 1
    assert sp.gcd(Q, d**2+2*d-1) == 1
    return disc, difference(5), difference(6)


if __name__ == "__main__":
    print("discriminant, fifth and sixth differences", verify())
