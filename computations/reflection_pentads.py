"""Hessian gluing and the five lines over the field with four elements.

The six finite labels are computed both with integral alternating forms
and as differences of odd classes in a sum of two hyperbolic planes.
These lattice tests do not assert the existence of a common period.
"""

from itertools import combinations, product

import sympy as sp


def glue():
    """Two independent bases of the Hessian lattice including T."""
    u = sp.Matrix([[0, 1], [1, 0]])
    t = sp.diag(2*u, 2*u, -4)
    gram = sp.diag(t, -12)
    e, f, a, b, g, v = sp.eye(6).columnspace()
    h = g/4 + (e+f)/2
    n = h+v/4
    columns = sp.Matrix.hstack(e, n, a, b, g+e, f-e-2*n)
    assert columns.T*gram*columns == sp.diag(
        u, 2*u, sp.Matrix([[-4, 2], [2, -4]]))
    inverse = columns.inv()
    assert all(x.is_integer for x in inverse)
    div = sp.gcd_list(list(v.T*gram*columns))
    return (abs(t.det()), abs(inverse.det()), div, (h.T*gram*h)[0])


def wall_data():
    """The two wall restrictions and possible products of two normals."""
    first = [(s, -2+sp.Rational(3*s*s, 4)) for s in range(2)]
    second = [(b, sp.Rational(b*b-4, 3)) for b in range(3)]
    assert first[0][1] % 4 != 0
    assert not second[0][1].is_integer
    assert (second[-1][1], -second[-1][0]//2) == (0, -1)
    products = []
    for t in range(-11, 12):
        w2 = sp.Rational(-24-2*t, 9)
        if w2 % 2 == 0:
            products.append((t, w2, sp.Rational(-60+4*t, 9)))
    return (8*first[1][1], 2*second[1][1], products)


def odd_classes():
    return {w for w in product(range(2), repeat=4)
            if (w[0]*w[1]+w[2]*w[3]) % 2}


def form(w):
    """D = e1 wedge f1 plus a cross term of Pfaffian minus one."""
    a, b, c, d = w
    a, c = -a, -c
    return sp.Matrix([[0, 1, a, c], [-1, 0, d, -b],
                      [-a, -d, 0, 0], [-c, b, 0, 0]])


def lines(w):
    """Read a pentad from the five F4 lines as binary cross terms."""
    j = sp.Matrix([[0, 1], [-1, 0]])
    e = sp.diag(j, j)
    f = e.inv()*form(w)
    assert f*f == f+sp.eye(4) and f.T*e == e*f
    planes = {}
    for y in product(range(2), repeat=4):
        if not any(y):
            continue
        x = sp.Matrix(y)
        a, b = e*x, e*f*x
        assert (x.T*b)[0] == 0
        p = (a*b.T-b*a.T) % 2
        label = tuple(p[i, k] for i, k in ((0, 2), (1, 3), (0, 3), (1, 2)))
        planes.setdefault(label, set()).add(y)
    assert len(planes) == 5 and all(len(v) == 3 for v in planes.values())
    return planes


def pentads():
    """Check the five differences, incidences and independent quadruples."""
    odd = odd_classes()
    blocks = []
    for w in sorted(odd):
        labels = set(lines(w))
        expected = {tuple(a ^ b for a, b in zip(w, u)) for u in odd-{w}}
        assert labels == expected
        for four in combinations(labels, 4):
            assert sp.Matrix(four).det() % 2 == 1
        blocks.append(labels)
    assert all(len(p & q) == 1 for p, q in combinations(blocks, 2))
    return blocks


def splits():
    """Possible absolute products and squares in the positive trace form."""
    return [(10-4*a, a, 5-a) for a in (1, 2)]


if __name__ == '__main__':
    print('Determinant, glue index, divisibility, square', glue())
    print('Pulled back walls and pairs of normals', wall_data())
    blocks = pentads()
    print('Pentads, lines, independent quadruples', len(blocks),
          len(set.union(*blocks)), sum(len(list(combinations(p, 4))) for p in blocks))
    print('Two multiplications', splits())
