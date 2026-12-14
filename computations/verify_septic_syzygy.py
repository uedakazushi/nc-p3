"""Bidegrees, linear syzygies and the septic eight-parameter test over ZZ."""
from itertools import combinations, product

from sympy import Matrix, binomial, expand, eye, symbols
from verify_septic_bielliptic_forms import intersections, flatten_ranks, mixed_row


def intersection_numbers():
    x, y = symbols('x y')
    h = x+y
    top = sum(binomial(6, j)*h**j*(-2*x-y)**(5-j) for j in range(6))
    for poly, degree in [(top, (7, 6)), ((x*x+x*y+y*y)*h**3, (7, 7))]:
        assert tuple(expand(poly).coeff(x, j).coeff(y, 5-j) for j in (2, 3)) == degree


def syzygies(relations):
    # Multiply by each of the four letters in the first slot.
    rows = []
    for i in range(4):
        for rel in relations:
            rows.append([sum(rel[4*u+k] for u in range(4) if sorted([i, u]) == [a, b])
                         for a, b, k in product(range(4), repeat=3) if a <= b])
    return Matrix(rows).T.nullspace()


def test():
    r, s, h, x, y = coords = symbols('r s h x y')
    f, p, g, q, d, e, t, lam = symbols('f p g q d e t lam')
    a, b = symbols('a b')
    H = h*h + lam*r*s
    F, G, D = f*s*s+p*H, g*r*r+q*H, d*r*r+e*s*s+t*H
    equations = [x*y-D, r*(x-y)-F, s*(x+y)-G]
    assert expand((x+a*r+b*s)*(y-a*r+b*s) - equations[0]+a*equations[1]-b*equations[2]
                  - (d+b*g-a*a)*r*r-(e-a*f+b*b)*s*s-(t-a*p+b*q)*H) == 0

    # Matrices in column convention on 1,a,b,ab.
    A = Matrix([[0, d, 0, -g*e], [1, 0, 0, g*f], [0, g, 0, d], [0, 0, 1, 0]])
    B = Matrix([[0, 0, -e, f*d], [0, 0, f, -e], [1, 0, 0, f*g], [0, 1, 0, 0]])
    assert A*B == B*A
    assert A*A == d*eye(4)+g*B and B*B == f*A-e*eye(4)
    L = t*eye(4)-p*A+q*B
    assert L.subs({f: 0, g: 0, d: 0, e: 0}).det() == t**4

    comm = []
    for i, j in combinations(range(3), 2):
        row = [0]*16
        row[4*i+j], row[4*j+i] = 1, -1
        comm.append(row)
    for values in [(0, 0, 0, 0, 0, 0, 1, 0), (0, 1, 0, 1, 0, 0, 1, 0),
                   (1, 2, 3, 2, 4, 5, 6, 7), (0, 1, 0, 1, 0, 0, 0, 2)]:
        point = dict(zip((f, p, g, q, d, e, t, lam), values))
        rel = comm+[mixed_row(eq.subs(point), coords) for eq in equations]
        rev = [[v[4*j+i] for i, j in product(range(4), repeat=2)] for v in rel]
        for left in (rel, rev):
            u, = syzygies(left)
            assert u.reshape(4, 6).rank() == 3
        if L.subs(point).det() == 0:
            assert values[-1] == 2
            assert Matrix(rel + [[0]*15+[1]]).rank() == 6
            continue
        u, v = intersections(rel, rev, 2), intersections(rev, rel, 2)
        assert len(u) == len(v) == 4
        for first, second in [(u, v), (v, u)]:
            w, = intersections(first, second, 3)
            flatten_ranks(w)
    # The two orientations of a nontrivial coincident-center example.
    ore = comm[:]
    for j in range(3):
        row = [0]*16
        row[12+j], row[4*j+3], row[5*j] = 1, -1, -1
        ore.append(row)
    for R in (ore, [list(Matrix(4, 4, v).T) for v in ore]):
        u, = syzygies(R)
        assert u.reshape(4, 6).rank() == 3


if __name__ == '__main__':
    assert __debug__
    intersection_numbers()
    test()
    print('PASS: two Chern classes, product obstruction, commuting matrices, both syzygies, top lines')
