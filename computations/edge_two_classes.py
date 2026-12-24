"""Two-periodic structures, rotation and the map from ordinary presentations."""
from __future__ import annotations

from math import comb

from flint import fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx, fmpz_poly

from edge_classes import (_check_image, _families, _hensel, _matrices, _mod, _orbits,
                          _poly, _record, _recover, _roots)
from edge_corner import dense, reverse
from edge_opposite import two_relations


def _key(plane):
    rows = [x.entries() for x in plane]
    a, r = fmpz_mod_mat(rows, fmpz_mod_ctx(plane[0].modulus())).rref()
    return tuple(map(int, a.entries())) if r == 6 else None


def _move(plane, g, h):
    ht = h.transpose()
    return [g*x*ht for x in plane]


def _planes(rows, roots, p):
    if any(not x.denom() % p for row in rows for x in row):
        return None
    mods = [[_mod(x.numer(), p)*pow(int(x.denom()), -1, p) for x in row] for row in rows]
    ctx = fmpz_mod_ctx(p)
    return [[fmpz_mod_mat(4, 4, [x(t) for x in row], ctx) for row in mods] for t in roots]


def _split(edge, group, one, two, q, f, t):
    """Split all marked roots at a common good prime, including the second planes."""
    g, h = ([_poly(row) for row in group[k]] for k in ('left', 'right'))
    source = list(map(dense, edge.inner))
    if two.matrix is None:
        rows = two_relations(edge, two)
    else:
        edge2 = reverse(edge.inner) if two.model == 'alternating' else edge.edges[2]
        rows = list(map(dense, edge2))
    p = max(comb(t.degree(), 2), 2)
    while True:
        p += 1
        if not fmpz(p).is_prime():
            continue
        y = _roots(t, p)
        if not y:
            continue
        m = y if q == t else _roots(q, p)
        if not m:
            continue
        x = _roots(f, p) if one.count else []
        if one.count and not x:
            continue
        a, b = _matrices(g, m, p), _matrices(h, m, p)
        if a is None or b is None:
            continue
        v = _matrices(one.matrix, x, p, backwards=one.shift == 3) if one.count else []
        if v is None:
            continue
        r = _planes(source, [0], p)
        if not r or _key(r[0]) is None:
            continue
        if two.matrix is None:
            planes = _planes(rows, y, p)
        else:
            u = _matrices(two.matrix, y, p, backwards=True)
            row = _planes(rows, [0], p)
            if not row or u is None:
                continue
            planes = [[z*k.transpose() for z in row[0]] for k in u]
        if not planes:
            continue
        index = {_key(s): i for i, s in enumerate(planes)}
        if len(index) == len(planes) and None not in index:
            return p, r[0], list(zip(a, b)), x, v, y, planes, index


def _two_orbits(group, planes, index):
    blocks, used = [], set()
    for i, s in enumerate(planes):
        if i in used:
            continue
        block = {index[_key(_move(s, h, g))] for g, h in group}
        if i not in block or block & used or len(group) % len(block):
            raise ArithmeticError('Inconsistent two-periodic orbit')
        blocks.append(sorted(block))
        used.update(block)
    return blocks


def _operations(r, group, v, index, one, two):
    """Return the two class maps at the split prime, in block numbering."""
    labels = {i: j for j, b in enumerate(two) for i in b}
    order = len(group)
    u = v[0]
    w = u.inv()
    # S_a = (u tensor a_1^{-1} u^{-1}) R. Rotation takes it to
    # (u a_1 tensor u^{-1}) R. Both lists must run through every marked plane.
    rotate = {index[_key(_move(r, u, g.inv()*w))]: index[_key(_move(r, u*g, w))]
              for g, _ in group}
    if set(rotate) != set(range(order)) or set(rotate.values()) != set(rotate):
        raise ArithmeticError('The marked rotation is not bijective')

    def image(block, mapping):
        values = {labels[mapping[i]] for i in block}
        if len(values) != 1:
            raise ArithmeticError('A structure map did not respect isomorphisms')
        return values.pop()

    rotation = [image(block, rotate) for block in two]
    if any(rotation[rotation[i]] != i for i in range(len(two))):
        raise ArithmeticError('Rotation on classes must be an involution')
    squared = [index[_key(_move(r, a, a.inv()))] for a in v]
    square = [image(block, squared) for block in one]
    for i, k in enumerate(square):
        if rotation[k] != k or len(one[i]) % len(two[k]):
            raise ArithmeticError('Invalid square of a one-shift')
    return rotation, square, squared


def _quotient(f, p, roots, blocks):
    families = _families(f, blocks, roots, p)
    data = _recover(f, p, roots, blocks, families)
    coords = [sum(sum(c*pow(int(f[f.degree()]*roots[k] % p), i, p)
                      for i, c in enumerate(data['weights'])) for k in block) % p for block in blocks]
    factors = [_poly(row['polynomial']).numer() for row in data['families']]
    poly = fmpz_poly([1])
    for field in factors:
        poly *= field
    if sorted(coords) != _roots(poly, p):
        raise ArithmeticError('Wrong reduction of class coordinates')
    return data, (poly, coords, [a for a, _ in families], factors)


def _map(source, target, action, p):
    """Exact Galois-equivariant map between two monic separable class polynomials."""
    f, x, first, src = source
    g, y, second, dst = target
    target_of = {i: j for j, b in enumerate(second) for i in b}
    bound = f.degree()*sum(map(abs, f))*sum(map(abs, g))
    modulus, a = _hensel(f, x, p, bound)
    _, b = _hensel(g, y, p, bound)
    ring = fmpz_mod_poly_ctx(modulus)
    z = ring([0, 1])
    poly = ring(f.coeffs())
    u = ring([])
    for t, k in zip(a, action, strict=True):
        div, rem = divmod(poly, z-t)
        if rem:
            raise ArithmeticError('Incorrect lifted class root')
        u += div*b[k]
    num = fmpz_poly([int(x) if 2*int(x) <= modulus else int(x)-modulus for x in u.coeffs()])
    den = f.derivative()
    targets = []
    for i, row in enumerate(first):
        image = {action[k] for k in row}
        j = target_of[next(iter(image))]
        if image != set(second[j]):
            raise ArithmeticError('The image must be a single Galois orbit')
        _check_image(dst[j], [src[i]], num, den)
        targets.append(j)
    return dict(numerator=_record(num), denominator=_record(den), target_families=targets)


def _fibers(f, x, t, y, marked, p):
    """Degree over a chosen marked two-periodic point, before taking either quotient."""
    def factors(poly, roots):
        for a, e in poly.factor()[1]:
            b = _mod(a, p)
            block = {i for i, z in enumerate(roots) if not b(z)}
            if e != 1 or len(block) != a.degree():
                raise ArithmeticError('Inconsistent reduction of a marked factor')
            yield a, block

    dest = list(factors(t, y))
    incoming = [[] for _ in dest]
    labels = {k: j for j, (_, row) in enumerate(dest) for k in row}
    for a, row in factors(f, x):
        image = {marked[i] for i in row}
        j = labels[next(iter(image))]
        if image != dest[j][1] or len(row) % len(image):
            raise ArithmeticError('The square must respect Galois orbits')
        incoming[j].append(a)
    result = []
    for (a, row), values in zip(dest, incoming, strict=True):
        n = sum(b.degree() for b in values)//a.degree()
        if any(marked.count(k) != n for k in row):
            raise ArithmeticError('Inconsistent marked fiber sizes')
        result.append(dict(factor=_record(a), count=n,
                           minimum_degree=min((b.degree()//a.degree() for b in values), default=None),
                           source_factors=[_record(b) for b in values]))
    return result


def two_classes(edge, group, one, two):
    """The structural quotients and their maps, with zero-based family indices."""
    if two is None:
        return None
    empty = dict(count=0, families=[])
    if not two.count:
        return dict(graded=empty, periodic=empty, square=None, rotation=None)
    if not group or one is None or two.count != group['count'] or one.count not in (0, two.count):
        raise ArithmeticError('Inconsistent two-shift data')
    q = _poly(group['polynomial']).numer()
    f, t = one.polynomial.numer(), two.polynomial.numer()
    if any(a.degree() and a.gcd(a.derivative()).degree() for a in (q, f, t)):
        raise ArithmeticError('A nonempty torsor must be separable')
    p, r, pairs, x, v, y, planes, index = _split(edge, group, one, two, q, f, t)
    blocks = _two_orbits(pairs, planes, index)
    data, target = _quotient(t, p, y, blocks)
    if not one.count:
        return dict(graded=empty, periodic=data, square=None, rotation=None)
    odd = _orbits(v, [(g.inv(), h) for g, h in pairs])
    rotation, square, marked = _operations(r, pairs, v, index, odd, blocks)
    first, source = _quotient(f, p, x, odd)
    result = _map(source, target, square, p)
    result['marked_fibers'] = _fibers(f, x, t, y, marked, p)
    result['fiber_sizes'] = [square.count(row[0]) for row in target[2]]
    perm = _map(target, target, rotation, p)
    perm['fixed'] = [rotation[row[0]] == row[0] for row in target[2]]
    return dict(graded=first, periodic=data, square=result, rotation=perm)
