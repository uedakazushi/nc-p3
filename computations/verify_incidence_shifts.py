"""Least shifts of examples and degree bounds for simultaneous incidence witnesses."""
from collections import Counter
from contextlib import redirect_stdout
from itertools import combinations, product

import sympy as sp

from finite_rank_recognition import recognize
from incidence_charts import polynomial, remaining, window
from incidence_lifts import lift_data, plane
from incidence_shifts import extra_matrix, is_shift, mixed, mixed_relations, negative_maps
from negative_descent import _gram
from septic_rational import Septic
from split_graded import G_ISO, jordan
from split_representatives import T, _swap_basis, extra_data, representative
from verify_higher_incidence import components, incidence
from verify_incidence_fields import finite, negative

I = sp.eye(4)
kron = sp.kronecker_product


def bell():
    """Substitute the same four letters in six ordinary relations."""
    from component_charts import word
    v = sp.Symbol('v')
    q = v*v
    old = sp.Matrix.hstack(
        word(0, 1)-word(1, 0), word(0, 2)+word(2, 0),
        word(0, 3)-word(3, 0)/v, word(1, 1)+word(2, 2),
        word(1, 3)-word(3, 1), word(2, 3)-word(3, 2))
    g = sp.diag(1/v, 1, 1, 1)
    framed = kron(I, g)*old
    middle = sp.Matrix([[1, 1/v], [1, -1/v]])
    c = sp.diag(1, middle, 1)
    r = mixed_relations(q)
    change = sp.diag(sp.Matrix([[1, v], [1, -v]]), q, 2, middle)
    assert (kron(c, c)*r-framed*change).applyfunc(sp.cancel) == sp.zeros(16, 6)
    assert sp.factor(change.det()) == 8*v*v

    f, a, d = extra_data(T)[0]
    h = _swap_basis(T)
    assert (kron(a.T, sp.eye(2))*f-f.T*kron(sp.eye(2), d.T)).applyfunc(sp.cancel) == sp.zeros(4)
    assert (h.inv()*sp.diag(a.T, d.T)*h).applyfunc(sp.cancel) == extra_matrix(-T*T)
    assert sp.factor(extra_matrix(-T*T).det()) == -T*T


def negative_two():
    w = _gram(sp.symbols('a b c d z'))
    j = sp.diag(1, 1, -1, -1)
    i, m = negative_maps()
    test = kron(i, m)*w*kron(j, j*m).T
    assert (test+w.T).applyfunc(sp.cancel) == sp.zeros(16)


def models():
    """Give (support, least period, window, first and second matrices) over Q."""
    for key, p, w in finite():
        g = {('W', 2): sp.diag(1, -1, -1, 1), ('BW', 1): sp.diag(1, 1, -1, -1)}.get((key, p), I)
        yield key, p, w, g, g
    for key, p, w in negative():
        if p == 2:
            yield key, p, w, *negative_maps()
    for key, coords in [('C', (2, 1, 1, 3)), ('CW', (26, sp.Rational(9, 5), 1, 7))]:
        values = plane(*coords)
        yield key, 1, _gram(values), *lift_data(values)[1][:2]

    for p, params in [(1, (0, 1, -1, 0)), (2, (1, 1, 2, 1, 1))]:
        point = Septic.chart(params)
        pair = [u.inv().T for u in point.exchange()] if p == 1 else [I, I]
        yield 'D', p, point.window(), *pair
    for key, q in [('DM', 1), ('MT', -1), ('M', 2)]:
        yield key, 1, window(mixed(q)), I, I
    yield 'T', 1, representative('jordan', window=True), jordan(1, 1), jordan(1, 2)
    yield 'T', 2, representative('extra', 2, window=True), I, extra_matrix(2)
    second = sp.Matrix([[0, -2, 0, 0], [-1, -3, 3, 3], [0, 0, 0, -2], [-1, -1, -1, -3]])
    yield 'isolated', 1, representative('isolated', window=True), G_ISO, second


def check_models():
    seen = set()
    for key, p, w, left, right in models():
        assert is_shift(w, p, left, right), (key, p)
        assert recognize(w, as_only=True) is True
        assert (key, p) not in seen
        seen.add((key, p))
        print(key, p, 'shift verified', flush=True)
    return seen



def coverage(examples):
    with redirect_stdout(None):
        _, tags, _, _, _ = incidence()
    names = {'D': 'h', 'DM': 'Mh', 'MT': 'Mt', 'T': 't', 'isolated': 'a'}
    special = {(names.get(key, key), p) for key, p in examples}
    families = {(x.name, 1) for x in (*polynomial(), *remaining())}
    standard = {(k, 1) for k in 'LQNPSEbcde'} | {('W', 4)}
    assert len(special) == 18 and len(families) == 43 and len(standard) == 11
    pairs = standard | special | families
    expected = set()
    for k in tags:
        period = components[k][2] if k in components else 2 if k in ('BW', 'CW') else 1
        expected.update((k, p) for p in (1, 2, 4) if period % p == 0)
    assert pairs == expected and Counter(p for _, p in pairs) == {1: 64, 2: 7, 4: 1}
    print('72 pairs covered by 18 examples, 43 families and 11 standard cases')
    return tags


def witnesses(tags):
    # The first two connected groups have fixed labels over any field.
    supports = set(tags.values())
    for group, choices in [('LQNPSEBCW', [('LQNPSE', 'BCW')]),
                           ('Mht', [('Mh', 'Mt'), ('h', 'Mt'), ('Mh', 't')])]:
        faces = [k for k in supports if set(k) <= set(group)]
        assert group not in faces
        covers = {frozenset((a, b)) for a, b in combinations(faces, 2)
                  if set(a+b) == set(group)}
        assert covers == set(map(frozenset, choices))
    assert {k for k in supports if set(k).intersection('abcde')} == set('abcde')
    for i, j in product((0, 1), repeat=2):
        degrees = [1]*5+([1, 1] if i else [2])+([1, 1] if j else [2])
        assert (len(degrees), sum(degrees), degrees.count(1)) == (7+i+j, 9, 5+2*(i+j))
        print('Roots', i, j, 'closed', len(degrees), 'total degree', sum(degrees))


if __name__ == '__main__':
    bell()
    negative_two()
    print('Symbolic identities verified')
    witnesses(coverage(check_models()))
