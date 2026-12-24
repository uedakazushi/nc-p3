"""Boundary of the two quartic families: cubic pairs and K3 gluing data."""

from fractions import Fraction as F
from itertools import product

from sympy import I, Matrix, cancel, factor, symbols

from reflection_chains import add, extension, scale


def cubic(b):
    """The homogeneous degree ten equation of the fixed scheme of g f."""
    x, z = symbols("X Z")
    u, v = x*(z*z+x*x), z*(z*z+b*x*x)
    return factor(z*u*(v*v-u*u)-x*v*(v*v-b*u*u))


def fourth_order(b):
    x = symbols("x")
    f = x*(1+x*x)/(1+b*x*x)
    g = x*(1-x*x)/(1-b*x*x)
    return cancel(I*f.subs(x, x/I)-g), cancel(I*g.subs(x, x/I)-f)


def boundary_maps():
    d, z, w = symbols("delta z w")

    def c(u):
        return (u+1)**3/(d**3*u**4)

    return tuple(cancel(c(u)).subs(d, 0) for u in (-1+d*z, 1/(d**3*w)))


def monodromy():
    q = Matrix([[0, 0, -1], [0, 4, 0], [-1, 0, 0]])
    m = Matrix([[1, 4, 2], [0, 1, 1], [0, 0, 1]])**4
    assert m.T*q*m == q
    n = m-Matrix.eye(3)
    assert n**3 == Matrix.zeros(3)
    return n**2


def gluing(parts, order):
    """Exhaust the discriminant group and the diagram action on its classes."""
    if parts not in ((9, 1), (5, 5)) or order not in (1, 3 if parts[0] == 9 else 5):
        raise ValueError("unknown case")
    n, m = parts
    mod = (2, 2, 2*n, 2*m)
    zero = (0, 0, 0, 0)
    group = frozenset((zero, (1, 1, n, m)))
    if order != 1:
        group = extension(group, (0, 0, 6, 0) if n == 9 else (0, 0, 2, 4), mod)

    def q(g):
        a, b, i, j = g
        return (a*b-F(i*(2*n-i), 2*n)-F(j*(2*m-j), 2*m)) % 2

    def reduce(g):
        return min(add(g, h, mod) for h in group)

    assert all(q(g) == 0 for g in group)
    gens = [(1, 0, n, 0), (1, 0, 0, m)]
    orders = [2, 2]
    target = [(F(1, 2), 0), (0, F(1, 2))]
    gram = (2, 0, 2)
    if order == 1 and n == 9:
        gram = (4, 2, 10)
        gens += [(0, 0, 2, 0)]
        orders += [9]
        target = [(0, F(1, 2)), (F(1, 2), F(1, 2)), (F(2, 9), F(-4, 9))]
    elif order == 1:
        gram = (10, 0, 10)
        gens += [(0, 0, 2, 0), (0, 0, 0, 2)]
        orders += [5, 5]
        target += [(F(2, 5), 0), (0, F(2, 5))]

    a, b, d = gram
    images = {}
    for coeff in product(*(range(k) for k in orders)):
        g, u, v = zero, F(0), F(0)
        for k, h, (r, s) in zip(coeff, gens, target, strict=True):
            g = add(g, scale(h, k, mod), mod)
            u, v = (u+k*r) % 1, (v+k*s) % 1
        assert all(q(add(g, h, mod)) == q(g) for h in group)
        assert (a*u+b*v) % 1 == (b*u+d*v) % 1 == 0
        assert (q(g)+a*u*u+2*b*u*v+d*v*v) % 2 == 0
        assert reduce(g) not in images
        images[reduce(g)] = (u, v)
    assert len(images) == len(set(images.values())) == a*d-b*b == 4*n*m//order**2

    actions = set()
    size = 0
    for switch, perm, s, t in product((False, True), (False, True), (1, -1), (1, -1)):
        if n != m and (perm or t == -1):
            continue

        def change(g):
            i, j, r, l = g
            if switch:
                i, j = j, i
            if perm:
                r, l = l, r
            return i, j, (s*r) % (2*n), (t*l) % (2*m)

        if {change(h) for h in group} == group:
            size += 1
            actions.add(tuple(reduce(change(g)) for g in gens))
    # Enumerate the orientation-preserving isometries of T by their columns.
    vectors = list(product(range(-4, 5), repeat=2))
    assert min(a-abs(b), d-abs(b))*25 > max(a, d)

    def pair(x, y):
        u, v = x
        w, z = y
        return a*u*w+b*(u*z+v*w)+d*v*z

    rotations = sum(x[0]*y[1]-x[1]*y[0] == 1
                    for x, y in product(vectors, repeat=2)
                    if pair(x, x) == a and pair(y, y) == d and pair(x, y) == b)
    return gram, len(images), size, len(actions), rotations, size*rotations//(2*len(actions))


if __name__ == "__main__":
    for record in [((9, 1), 1), ((9, 1), 3), ((5, 5), 1), ((5, 5), 5)]:
        print(*record, gluing(*record))
    for b in (3, -1):
        print("Cubic pair", b, cubic(b), fourth_order(b))
    print("Components", boundary_maps())
    print("Square of logarithm", monodromy())
