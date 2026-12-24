"""E7 characters and the thirty-one quotients of a Jacobian Kummer surface.

Use binary root coordinates for the dual characters and a second model,
the fifteen synthemes of six letters, for the pentads.  No sampled periods
enter the classification.
"""

from collections import Counter
from itertools import combinations, product

import sympy as sp


def e7():
    """Simple basis of adjacent differences and minus lambda_4."""
    differences = sp.eye(8)[:6, :]-sp.eye(8)[1:7, :]
    basis = differences.col_join(sp.Matrix([[-1]*4+[1]*4])/2)
    gram = basis*basis.T
    assert gram.det() == 2
    a = sp.eye(8)
    vectors = [a[i, :]-a[j, :] for i, j in combinations(range(8), 2)]
    vectors += [sp.Matrix([[1 if i in t else -1 for i in range(8)]])/2
                for t in combinations(range(8), 4) if 0 in t]
    assert len(vectors) == 63
    roots = sp.Matrix.vstack(*vectors)*basis.T*gram.inv()
    assert all(c.is_integer for c in roots)
    assert all((roots[i, :]*gram*roots[i, :].T)[0] == 2 for i in range(63))
    return gram, roots


def character_orbits():
    g, roots = e7()
    dual = g.inv()
    seen = set()
    classes = {}
    for b in product(range(2), repeat=7):
        if b in seen or not any(b):
            continue
        orbit = [b]
        seen.add(b)
        for c in orbit:
            for i, y in enumerate(c):
                if not y:
                    continue
                d = tuple(x ^ (int(g[j, i]) & 1) for j, x in enumerate(c))
                if d not in seen:
                    seen.add(d)
                    orbit.append(d)
        vector = sp.Matrix(b)
        integer = all(t.is_integer for t in dual*vector)
        norm = (vector.T*dual*vector)[0]
        parity = 'integral' if integer else str(norm % 4)
        good = [i for i, x in enumerate(roots*vector) if not x % 2]
        assert parity not in classes
        classes[parity] = (len(orbit), 2*len(good), roots[good, :].rank())
    assert len(seen) == 127
    return classes


def q(x):
    return (x & (x >> 1) & 5).bit_count() % 2


def pair(x, y):
    return q(x) ^ q(y) ^ q(x ^ y)


def labels():
    even = {v for v in range(16) if not q(v)}
    odd = set(range(16))-even
    differences = Counter(a ^ b for a, b in combinations(odd, 2))
    assert differences == {a: 1 for a in range(1, 16)}
    five = {frozenset(a ^ b for b in odd-{a}) for a in odd}
    assert all(pair(x, y) for star in five for x, y in combinations(star, 2))
    assert all(len(a & b) == 1 for a, b in combinations(five, 2))
    return len(differences), len(five), len(even)


def pentads():
    """Enumerate the six one-factorizations of K6 without fixing one matching."""
    pairs = list(combinations(range(6), 2))
    all_matchings = [frozenset(m) for m in combinations(pairs, 3)
                     if len({i for p in m for i in p}) == 6]
    sets = [frozenset(s) for s in combinations(all_matchings, 5)
            if len(frozenset.union(*s)) == 15]
    assert len(all_matchings) == 15
    assert all(len(s & t) == 1 for s, t in combinations(sets, 2))

    def swap(i):
        return i ^ 1 if i < 2 else i

    def move(s):
        return frozenset(frozenset(tuple(sorted(map(swap, p))) for p in m) for m in s)

    action = [sets.index(move(s)) for s in sets]
    assert all(i != j and action[j] == i for i, j in enumerate(action))
    return sets, action


def obstruction():
    """Direct check on D6 and its two anisotropic radical vectors."""
    from reflection_reye_frames import U, pair, q, reflect
    from reflection_reye_roots import models, orbits, root_system, span

    s = root_system('D6', dict(models())['D6'])
    nonzero = [v for v in span(s) if q(v)]
    radical = [v for v in nonzero if not any(pair(v, b) for b in s)]
    assert set(nonzero) == s | set(radical)
    for u in radical:
        w = next(i for i in range(1024) if q(i) and pair(i, u) and pair(i, U))
        delta = {reflect(U ^ w, reflect(u ^ w, a)) for a in s | {u}}
        assert not list(orbits(delta))
    return len(s), len(nonzero), len(radical)


def hessian():
    """Discriminant and minimum nontrivial weights for the rank-six period."""
    u = sp.Matrix([[0, 1], [1, 0]])
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    e6 = sp.eye(6)*2
    for i, j in [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]:
        e6[i, j] = e6[j, i] = -1
    k = sp.diag(u, 2*u, -2*a2)
    assert e6.det() == 3 and a2.det() == 3
    w, v = e6.inv()[:, 0], a2.inv()[:, 0]
    assert all(x.is_integer for x in 3*w)
    assert all(x.is_integer for x in 3*v)
    assert -2*((w.T*e6*w)[0]+(v.T*a2*v)[0]) == -4
    assert k.det()*(-2*e6).det() == 9*2**10
    return k.det(), -2*w[0], -2*v[0]


if __name__ == '__main__':
    print('E7 character orbits', sorted(character_orbits().items()))
    print('Quotients', labels())
    print('Transposition on the pentads', pentads()[1])
    print('D6, anisotropic, radical', obstruction())
    print('Hessian period', hessian())
