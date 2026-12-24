"""Walsh frame indices. Exact group identities and a rational nonsplit edge."""
from __future__ import annotations

import argparse
from itertools import combinations, product

from flint import fmpq_poly
from sympy import I, Matrix, diag, eye, kronecker_product as tensor, zeros

from edge_field import Linear, ONE, edges_of
from edge_sites import section, support
from finite_completion import _center_certificate, complete, np
from verify_finite_completion import columns, compare_outer, unpack

V = tuple(range(4))
H = tuple(product(V, repeat=2))


def dot(x, y):
    return (x & y).bit_count() % 2


def dual(x):
    return (x & 1)*2+(x >> 1)


def character(z):
    return diag(*[(-1)**dot(z, i) for i in V])


def action(x, z, s):
    a = zeros(4)
    for i in V:
        a[i ^ x, i] = (-1)**(dot(z, i)+(s+1)*(x >> 1)*(i & 1))
    return a


def proportional(a, b):
    return a == b or a == -b


def signs():
    """The four-position operations, including the semilinear sign changes."""
    q = diag(1, 1, 1, -1)
    for x, z in H:
        for s in V:
            g = action(x, z, s)
            assert proportional(q*g*q, action(x, z ^ dual(x), s))
            assert g == action(x, z, (s+2) % 4)

    def value(i, b, e):
        return (-1)**((i >> 1)*((b ^ e) & 1))

    for i, b, e in product(V, range(3), range(3)):
        w = [i, i ^ b, i ^ b ^ e, i ^ e]
        a = value(i, b, e)
        # Q changes the sign by a function of b,e. It cancels a two-shift.
        assert a*(-1)**w.count(3) == value(w[2], b, e)
        for x, z in H:
            sign = a
            for s, j in enumerate(w):
                sign *= action(x, z, s)[j ^ x, j]
            assert sign == value(i ^ x, b, e)
        for j, k in combinations(V, 2):
            assert w[j] ^ w[k] == (0, b, b ^ e, e)[j ^ k]
    for j, k in combinations(V, 2):
        for y in V:
            v = [y if i in (j, k) else 0 for i in V]
            a = y if (k-j) % 2 else 0
            assert all(v[i] ^ v[(i+2) % 4] == a for i in V)
            assert [x for x in V if dual(x) == a] == [dual(a)]
    print('Walsh signs, two-shift and shear on all 16 elements', flush=True)


def subset_sizes(groups, coordinates):
    """Only the linear translations move the four coordinate cycles.

    The sign changes with coefficient conjugation also translate the free 16.
    """
    labels = set(H)
    projected = set(V)
    sizes = []
    while labels:
        a, b = next(iter(labels))
        orbit = {(a ^ x, b ^ z) for x, z in groups}
        labels -= orbit
        sizes.append(len(orbit))
    while projected:
        a = next(iter(projected))
        orbit = {a ^ x for x in coordinates}
        projected -= orbit
        sizes.append(len(orbit))
    total = {0}
    for size in sizes:
        total |= {a+size for a in total}
    return total


def marked():
    for j, k in combinations(V, 2):
        # The coefficient change uses the character of the low bit at j,k.
        x = dual(1) if (j-k) % 2 else 0
        for z in V:
            group = {(0, 0), (1, 0), (x, z), (1 ^ x, z)}
            # On the sets of 4 and 16, nonidentity translations swap 2 and 8 pairs.
            for c in (0, 1):
                for a, b in group:
                    fixed = sum((u ^ a, v ^ b) == (u, v) for u, v in H)
                    fixed += sum(k ^ c == k for k in V)
                    assert (20-fixed) % 4 == 0
            assert subset_sizes(group, (0, 1)) == set(range(0, 21, 2))
        for s in V:
            u = action(1, 0, s)
            v = character(int(s in (j, k)))
            assert u*v == (-1)**int(s in (j, k))*v*u
    for i in V:
        h = {(a, ((i+1) % 2)*(a >> 1)) for a in V}
        assert subset_sizes(h, V) == set(range(0, 21, 4))
        for x, z in h:
            p = action(x, z, i)
            assert p == action(x, z, (i+2) % 4)
            assert p == action(x, 0, 1)
            for y in V:
                assert p*character(y) == (-1)**dot(x, y)*character(y)*p
        for n in (1, 2, 3):
            for subset in combinations(V, n):
                assert any({x ^ j for j in subset} != set(subset) for x in V)
    print('Two frames, all six pairs and 11 even sizes. One frame, all four slots and six sizes',
          flush=True)


def example():
    m = Matrix([[260, 273*I, 377], [64, 252*I, 260], [252, 105*I, 273]])
    return walsh_model(m, I)


def walsh_model(m, s):
    """Twist slots 1 and 2 using the involution s -> -s of a quadratic field."""
    w = zeros(16)
    for i, b, e in product(V, range(3), range(3)):
        j, k, l = i ^ b, i ^ b ^ e, i ^ e
        w[4*i+j, 4*k+l] = (-1)**((i >> 1)*((b ^ e) & 1))*m[b, e]
    p, d = action(1, 0, 1), character(1)
    u = diag(*[Matrix([[1, 1], [s, -s]])]*2)
    assert u.subs(s, -s) == u*p and u.det()
    assert tensor(p, p)*w*tensor(p, p) == w
    assert tensor(d, eye(4))*w*tensor(eye(4), d) == w.subs(s, -s)
    top = tensor(eye(4), u)*w*tensor(u.T, eye(4))
    j = p*d
    assert tensor(j, eye(4))*top.subs(s, -s)*tensor(eye(4), j.T) == top
    assert j*j.subs(s, -s) == -eye(4)
    edge = Matrix(16, 16, lambda a, b: top[4*(b % 4)+a//4, 4*(a % 4)+b//4])
    opposite = Matrix(16, 16, lambda a, b: top[4*(a//4)+b//4, 4*(a % 4)+b % 4])
    assert top.rank() == edge.rank() == 6 and opposite.rank() == 16
    r = columns(edge.columnspace()).T.rref()[0]
    assert all(a.is_Rational for a in r)
    return r, top


def arithmetic(*, exact=False):
    r, top = example()
    factors = support(section(r)).factors()
    assert sorted(f.degree() for f, e in factors if e == 1) == [2, 2, 8, 8]
    if np is not None:
        t = fmpq_poly([0, 1])
        k = Linear(t*t+1)
        direct = [int(a)*ONE+int(b)*t for a, b in (x.as_real_imag() for x in top)]
        cert = _center_certificate(direct, k, edges_of(direct, k))
        assert cert == (65521, 24297, (0, 0, 0, 0))
        print('Direct four-center certificate', cert, flush=True)
    data = complete(r, window=True, use_places=not exact)
    assert data['geometric_as'] and data['memberships'] == ['W']
    assert data['alternation_rank'] == 21
    field, output = unpack(data)
    assert field.q.degree() == 2 and field.q[1]**2-4*field.q[0] == -1
    i = 2*fmpq_poly([0, 1])+field.q[1]
    assert field.times(i, i) == -1
    original = [int(a)*ONE+int(b)*i for a, b in (x.as_real_imag() for x in top)]
    compare_outer(field, original, output)
    print('Nonsplit example, ranks 6 6 16, degrees 2 2 8 8, AS by', data['test'],
          'same outer frames projectively over QQ(i)', flush=True)


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exact', action='store_true', help='compute the center in characteristic zero')
    args = parser.parse_args()
    signs()
    marked()
    arithmetic(exact=args.exact)
