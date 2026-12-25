"""Boundary, units, and contraction of the two marked line bundles."""
from itertools import combinations

import sympy as sp
from negative_segre_toric import character, group
from negative_split_pair import LABELS, distribution


MARKED = tuple(w for w in group() if character(w) == 1)


def changed(t, w):
    return frozenset(w[i] for i in t)


def orbit_set(objects, partitions=False):
    def canonical(t):
        return LABELS-t if partitions and 0 not in t else t

    result = set()
    for t in objects:
        result.add(frozenset(canonical(changed(t, w)) for w in MARKED))
    return sorted(result, key=lambda o: min(sorted(t) for t in o))


def collisions():
    return orbit_set([(0, 1)]+list(combinations(range(2, 6), 2)))


def splittings():
    return orbit_set(combinations(sorted(LABELS), 3), partitions=True)


def unit_order(subset):
    # Orders at a collision of the indicated labels in a generic family.
    def bracket(i, j):
        return int(i in subset and j in subset)

    return (2*(bracket(2, 3)+bracket(4, 5))
            - bracket(2, 4)-bracket(3, 5)-bracket(2, 5)-bracket(3, 4))


def ranks():
    positions = orbit_set([(i,) for i in LABELS])
    exceptional = splittings()
    small = [o for o in exceptional if distribution(next(iter(o))) != (2, 1, 0)]
    return tuple(len(positions)+len(o)+1 for o in (exceptional, small))


def bundle_identities():
    X, Y, t, a, b, j, alpha, beta, l, m = sp.symbols('X Y t a b j alpha beta l m')
    X1 = l*(X-t*beta)/(1-alpha*X)
    Y1 = m*(Y-t*alpha)/(1-beta*Y)
    yield sp.cancel((X1*Y1).subs(Y, t/X)-l*m*t)
    yield X**2-(j+t*a)*X+t*a*j-(X-j)*(X-t*a)
    yield X**2-t*(a+b)*X+t**2*a*b-(X-t*a)*(X-t*b)
    yield t-t*(a+b)*Y+t*a*b*Y**2-t*(1-a*Y)*(1-b*Y)


def summary():
    output = []
    for orbit in collisions()+splittings():
        values = {unit_order(t) for t in orbit}
        assert len(values) == 1
        output.append((tuple(min(sorted(t) for t in orbit)), len(orbit), values.pop()))
    return output


if __name__ == '__main__':
    assert all(sp.expand(eq) == 0 for eq in bundle_identities())
    print('Picard ranks:', ranks())
    for rep, length, val in summary():
        print(rep, length, val)
