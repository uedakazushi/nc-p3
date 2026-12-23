"""Rational AS families between prescribed indexed classes.

Input: already verified exact component supports, optionally with periods.
The graph is on components. Every joint can be chosen at a period-one
point, and all other unmarked fibres may have the generic support and period.
"""
from __future__ import annotations

import argparse
from collections import Counter, deque
from itertools import combinations, product
import json

from verify_higher_incidence import alphabet, components, expand, facets, ordered


FACES = frozenset(ordered(q) for face in facets for i in range(1, len(face)+1)
                  for q in combinations(face, i))
SUPPORTS = tuple(sorted({expand(w) for w in FACES}-{'LQE', 'LQNP'},
                       key=lambda w: (len(w), w)))
TWO = ('B', 'C', 'W', 'h', 't', 'BW', 'CW')
TYPES = tuple((w, 1) for w in SUPPORTS)+tuple((w, 2) for w in TWO)+(('W', 4),)
ADJ = {a: tuple(b for b in alphabet if b != a and ordered(a+b) in FACES)
       for a in alphabet}


def parse(text):
    w, _, p = text.partition(':')
    key = ordered(w)
    if len(key) != len(w) or key not in SUPPORTS:
        raise ValueError(f'Invalid exact support {text}')
    if ':' in text and (p not in ('1', '2', '4') or (key, int(p)) not in TYPES):
        raise ValueError(f'Invalid minimal period at {text}')
    return key


def _joint(a, b):
    return next(s for s in SUPPORTS if a in s and b in s)


def _tree(word):
    """Spanning tree or None, without using any outside vertex."""
    q, seen, edges = deque(word[:1]), set(word[:1]), []
    while q:
        a = q.popleft()
        for b in ADJ[a]:
            if b in word and b not in seen:
                q.append(b)
                seen.add(b)
                edges.append((a, b))
    if len(seen) == len(word):
        return edges
    return None


def groups():
    left = set(alphabet)
    result = []
    while left:
        a = min(left)
        q = deque(a)
        left.remove(a)
        word = a
        while q:
            for b in ADJ[q.popleft()]:
                if b in left:
                    q.append(b)
                    word += b
                    left.remove(b)
        result.append(ordered(word))
    return tuple(result)


def _describe(vertices, edges, supports):
    return dict(length=len(vertices),
                components=vertices,
                generic_periods=[components[a][2] for a in vertices],
                point_on=[next(a for a in vertices if a in w) for w in supports],
                period_one_joints=[(a, b, _joint(a, b)) for a, b in edges])


def shortest(source, target):
    """Positive length for a connected pair, including two points of one type."""
    a, b = parse(source), parse(target)
    todo = deque(a)
    seen = set(a)
    while todo:
        path = todo.popleft()
        i = path[-1]
        if i in b:
            return _describe(path, zip(path, path[1:]), [a, b])
        for j in ADJ[i]:
            if j not in seen:
                todo.append(path+j)
                seen.add(j)
    return None


def network(inputs):
    """Fewest rational families in a connected arrangement covering all inputs."""
    labels = [parse(w) for w in inputs]
    if not labels:
        raise ValueError('Supply one or more points')
    group = next(w for w in groups() if labels[0][0] in w)
    if any(s[0] not in group for s in labels):
        return None
    for size in range(1, len(group)+1):
        for vertices in combinations(group, size):
            if not all(set(w).intersection(vertices) for w in labels):
                continue
            word = ''.join(vertices)
            edges = _tree(word)
            if edges is not None:
                return _describe(word, edges, labels)
    raise AssertionError('The full connected component should work')


def census():
    stats = Counter()
    for (x, i), (y, j) in combinations(TYPES, 2):
        choice = shortest(x, y)
        stats[i, j, choice['length'] if choice else None] += 1
    return {f'{i},{j}': [stats[i, j, d] for d in (1, 2, 3, None)]
            for i, j in product((1, 2, 4), repeat=2) if i <= j and i != 4}


def interpolate(t, variables, forms, nodes):
    """Polynomial CRT for a rational chart over QQ, including its base points.

    Each record (c, q, n) gives parameter polynomials q in the local variable
    t and a jet order n for the projective value at c. Use one additional
    record (at a point in the desired open set) to enforce genericity.
    Returns global parameters in t, primitive coordinates, and orders before
    cancelling the common factor. Computing local lifts is a separate step.
    """
    import sympy as sp

    variables, forms, nodes = tuple(variables), tuple(forms), tuple(nodes)
    if not variables or not forms or not nodes:
        raise ValueError('Supply variables, coordinates and nodes')
    if t in variables or len(set(variables)) != len(variables):
        raise ValueError('Use distinct parameter symbols and an external variable')
    forms = tuple(sp.Poly(f, *variables, domain='QQ').as_expr() for f in forms)

    def poly(x):
        return sp.Poly(x, t, domain='QQ')

    def evaluate(params):
        env = {v: x.as_expr() for v, x in zip(variables, params)}
        cache = {f: poly(f.xreplace(env)) for f in set(forms)}
        return [cache[f] for f in forms]

    params = [poly(0) for _ in variables]
    modulus = poly(1)
    orders = []
    for c, q, n in nodes:
        c = sp.Rational(c)
        if not isinstance(n, int) or n < 0 or len(q) != len(variables):
            raise ValueError('Invalid jet order or parameter count')
        if not modulus.eval(c):
            raise ValueError('The nodes must be distinct')
        local = [poly(value) for value in q]
        values = evaluate(local)
        if not any(values):
            raise ValueError('The local lift remains in the base locus')
        order = min(value.terms()[-1][0][0] for value in values if value)
        orders.append(order)
        power = poly(t-c)**(order+n+1)
        inv = modulus.invert(power)
        for i, value in enumerate(local):
            diff = value.shift(-c)-params[i]
            params[i] += modulus*((diff*inv) % power)
        modulus *= power
    values = evaluate(params)
    common = poly(0)
    for value in values:
        common = common.gcd(value)
    return (tuple(x.as_expr() for x in params),
            tuple(x.exquo(common).as_expr() for x in values), tuple(orders))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('points', nargs='*', help='Exact support or support:period')
    p.add_argument('--network', action='store_true')
    args = p.parse_args()
    try:
        if not args.points:
            result = dict(groups=groups(), columns=[1, 2, 3, 'disconnected'], counts=census())
        elif args.network:
            result = network(args.points)
        elif len(args.points) == 2:
            result = shortest(*args.points)
        else:
            p.error('Supply two points or use --network')
    except ValueError as exc:
        p.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
