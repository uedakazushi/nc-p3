"""Periods on the two reflection curves with primitive complement U + <4>.

Reduce positive binary lattices directly, without the gluing argument giving
the multiplicity formula. All norms use the integral form, not its half.
"""

from itertools import permutations, product
from math import gcd, isqrt


def region(n):
    """Primitive dual normals with 8ab-c^2=n in the chosen closed region.

    On vertical edges identify translates. On the circle identify the two
    signs under the Fricke involution. No other identifications are needed
    for the rectangular periods being counted.
    """
    for b in range(1, isqrt(n)//2 + 1):
        for c in range(-2*b+1, 2*b+1):
            a, remainder = divmod(n+c*c, 8*b)
            if remainder or gcd(a, b, c) != 1 or a < b or (a == b and c < 0):
                continue
            yield a, c, b


def bezout(x, y):
    """Return g, s, t with sx+ty = g >= 0."""
    if y == 0:
        return abs(x), 1 if x >= 0 else -1, 0
    g, s, t = bezout(y, x % y)
    return g, t, s-(x//y)*t


def gram(a, c, b):
    """Compute the full lattice perpendicular to (a,c/4,b)."""
    if gcd(a, b, c) != 1 or 8*a*b <= c*c or b <= 0:
        raise ValueError("a primitive negative normal with b positive is required")
    g, s, t = bezout(b, -c)
    x = (c//g, b//g, 0)
    y = (-a*s, -a*t, g)
    # Their cross product is the primitive defining integral functional.
    assert tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)) == (b, -c, a)

    def pair(v, w):
        return 4*v[1]*w[1]-v[0]*w[2]-v[2]*w[0]

    return pair(x, x), pair(x, y), pair(y, y)


def reduce_gram(r, s, t):
    """Gauss reduction up to signs for an unoriented lattice."""
    if r <= 0 or r*t-s*s <= 0:
        raise ValueError("a positive definite Gram matrix is required")
    while True:
        if r > t:
            r, t = t, r
        if 2*abs(s) <= r:
            return r, abs(s), t
        k = (2*s+r)//(2*r)
        r, s, t = r, s-k*r, t-2*k*s+k*k*r


def rectangular(m):
    return [v for v in region(8*m) if reduce_gram(*gram(*v)) == (4, 0, 2*m)]


def diagram_actions(mod, generator, p):
    """Actions on the torsion by diagrams preserving the chosen subgroup."""
    mult = {tuple(k*x % n for x, n in zip(generator, mod, strict=True)): k
            for k in range(1, p)}
    for perm in permutations(range(len(mod))):
        if tuple(mod[i] for i in perm) != mod:
            continue
        for sign in product(*[(1, -1) if n > 2 else (1,) for n in mod]):
            image = tuple(s*generator[j] % n for j, s, n in zip(perm, sign, mod, strict=True))
            if image in mult:
                yield mult[image]


def isogeny_identities():
    from sympy import cancel, symbols

    x, a, b, z = symbols("x A B z")
    xx = x+a+b/x
    yy2 = x*(x*x+a*x+b)*(1-b/x**2)**2

    def j(t):
        return 64*(4*t+1)**3/t

    return (cancel(yy2-xx*((xx-a)**2-4*b)),
            cancel(j(z)-j(1/z)-64*(z-1/z)*(64*(z+1/z)+47)))


if __name__ == "__main__":
    print("Isogeny identities", isogeny_identities())
    for n in [4, 7, 8]:
        print("Norm times -4", n, list(region(n)))
    for data in [((18, 2), (6, 0), 3), ((10, 10), (2, 4), 5)]:
        print("Torsion multipliers", sorted(diagram_actions(*data)))
    for m in [3, 9, 15, 45, 105, 1155, 15015]:
        data = rectangular(m)
        print(m, "periods per type", len(data), data)
