"""Exact graded quotient via a split reduction and bounded integral interpolation."""
from __future__ import annotations

from math import comb

from flint import (fmpq, fmpq_poly, fmpz, fmpz_poly, fmpz_mod_ctx, fmpz_mod_mat,
                   fmpz_mod_poly_ctx)


def _poly(data):
    return fmpq_poly([fmpq(x) for x in data])


def _record(f):
    return list(map(str, f.coeffs())) or ['0']


def _mod(f, p):
    return fmpz_mod_poly_ctx(p)(f.coeffs())


def _roots(f, p):
    if not f[f.degree()] % p:
        return None
    v = _mod(f, p).roots()
    if len(v) == f.degree():
        return sorted(int(x) for x, _ in v)


def _projective(m):
    data = list(map(int, m.entries()))
    p = int(m.modulus())
    s = pow(next(x for x in data if x), -1, p)
    return tuple(x*s % p for x in data)


def _matrices(m, roots, p, *, backwards=False):
    if any(not x.denom() % p for x in m):
        return None
    polys = [_mod(x.numer(), p)*pow(int(x.denom()), -1, p) for x in m]
    base = fmpz_mod_ctx(p)
    out = [fmpz_mod_mat(4, 4, [x(t) for x in polys], base) for t in roots]
    if not all(g.det() for g in out) or len({_projective(g) for g in out}) != len(out):
        return None
    return [x.inv() for x in out] if backwards else out


def _split(g, h, q, u, f, backwards):
    """A good prime with split simple roots and injective projective reductions."""
    p = max(comb(f.degree(), 2), 2)
    while True:
        p += 1
        if not fmpz(p).is_prime():
            continue
        roots = _roots(f, p)
        if not roots:
            continue
        group = roots if q == f else _roots(q, p)
        if not group:
            continue
        v = _matrices(u, roots, p, backwards=backwards)
        if v is None:
            continue
        a, b = _matrices(g, group, p, backwards=True), _matrices(h, group, p)
        if a is not None and b is not None:
            return p, roots, v, list(zip(a, b))


def _orbits(v, group):
    index = {_projective(m): i for i, m in enumerate(v)}
    used, blocks = set(), []
    for i, m in enumerate(v):
        if i in used:
            continue
        block = {index[_projective(h*m*a)] for a, h in group}
        if i not in block or used & block or len(v) % len(block):
            raise ArithmeticError('Inconsistent action at a split prime')
        used.update(block)
        blocks.append(sorted(block))
    return blocks


def _families(poly, blocks, roots, p):
    """Group irreducible factors upstairs by the Galois orbit of their image."""
    labels = {}
    factors = []
    for f, e in poly.factor()[1]:
        if e != 1:
            raise ArithmeticError('Expected a separable polynomial')
        v = _mod(f, p)
        indices = [i for i, t in enumerate(roots) if not v(t)]
        if len(indices) != f.degree():
            raise ArithmeticError('Invalid factor reduction')
        for i in indices:
            labels[i] = len(factors)
        factors.append(f)
    families = {}
    for k, block in enumerate(blocks):
        ids = tuple(sorted({labels[i] for i in block}))
        families.setdefault(ids, []).append(k)
    if sum(map(len, families)) != len(factors):
        raise ArithmeticError('Inconsistent orbits on irreducible factors')
    return [(members, [factors[i] for i in keys]) for keys, members in families.items()]


def _weights(blocks, roots, p, leading):
    """Use the shortest prefix of power sums that separates the orbits mod p."""
    sums = [0]*len(blocks)
    weights = []
    v = [int(leading*t % p) for t in roots]
    for i in range(len(roots)):
        moment = [sum(pow(v[k], i, p) for k in row) % p for row in blocks]
        size = len(set(zip(sums, moment)))
        for t in range(1+comb(len(blocks), 2)):
            new = [(x+t*y) % p for x, y in zip(sums, moment)]
            if len(set(new)) == size:
                weights.append(t)
                sums = new
                break
        else:
            raise ArithmeticError('No separating coefficient')
        if size == len(blocks):
            return weights
    raise ArithmeticError('Power sums did not separate the orbits')


def _hensel(f, roots, p, bound):
    mod = p
    roots = list(roots)
    while mod <= 2*bound:
        mod *= mod
        ring = fmpz_mod_poly_ctx(mod)
        a = ring(f.coeffs())
        b = a.derivative()
        roots = [int(x-a(x)/b(x)) for x in roots]
    return mod, roots


def _check_image(field, factors, numerator, denominator):
    """Check the map to this residue field in characteristic zero."""
    a = field.factor()[1]
    if field[field.degree()] != 1 or len(a) != 1 or a[0][1] != 1:
        raise ArithmeticError('Reducible class polynomial')
    for t in factors:
        if t.degree() % field.degree() or t.gcd(denominator).degree() > 0:
            raise ArithmeticError('Invalid residue field extension')
        # Evaluate the homogenized class polynomial at (N,F') mod t.
        modulus = fmpq_poly(t)
        x, y = (fmpq_poly(v) % modulus for v in (numerator, denominator))
        value, power = fmpq_poly([1]), fmpq_poly([1])
        for i in reversed(range(field.degree())):
            power = power*y % modulus
            value = (value*x+power*field[i]) % modulus
        if value:
            raise ArithmeticError('The class map failed in characteristic zero')


def _recover(f, p, roots, blocks, families):
    """Use integral height bounds, then check every irreducible lift factor."""
    d = f[f.degree()]
    weights = _weights(blocks, roots, p, d)
    height = sum(map(abs, f))
    b = f.degree()*sum(c*height**i for i, c in enumerate(weights))
    bound = max(f.degree()*height*b, (b+1)**max(len(a) for a, _ in families))
    mod, lifts = _hensel(f, roots, p, bound)
    ring = fmpz_mod_poly_ctx(mod)
    values = [ring(weights)(int(d*x % mod)) for x in lifts]
    coords = [sum(values[i] for i in block) for block in blocks]

    def centered(g):
        return fmpz_poly([int(x) if 2*int(x) <= mod else int(x)-mod for x in g.coeffs()])

    z = ring([0, 1])
    poly = ring(f.coeffs())
    numerator = ring([])
    for i, block in enumerate(blocks):
        for k in block:
            div, residue = divmod(poly, z-lifts[k])
            if residue:
                raise ArithmeticError('Root lifting failed')
            numerator += div*coords[i]
    numerator, denominator = centered(numerator), f.derivative()
    seen = fmpz_poly([1])
    result = []
    for members, factors in families:
        field = ring([1])
        e = len(blocks[members[0]])
        for i in members:
            field *= z-coords[i]
            if len(blocks[i]) != e:
                raise ArithmeticError('Unequal conjugate orbit sizes')
        field = centered(field)
        if sum(t.degree() for t in factors) != e*len(members):
            raise ArithmeticError('Wrong degree for the preimage')
        if seen.gcd(field).degree() > 0:
            raise ArithmeticError('Repeated class field factor')
        seen *= field
        _check_image(field, factors, numerator, denominator)
        result.append(dict(minimum_lift_degree=min(t.degree()//len(members) for t in factors),
                           polynomial=_record(field), degree=len(members), orbit_size=e,
                           stabilizer=f.degree()//e, lift_factors=[_record(t) for t in factors]))
    return dict(count=len(blocks), split_prime=p, weights=weights, lifting_bits=mod.bit_length(),
                numerator=_record(numerator), denominator=_record(denominator),
                families=result)


def classify(group, shifts):
    """Graded quotient of the one-shift torsor by the unshifted map record.

    Both arguments are computed from one input edge in the same two frames.
    Use the inverse of a three-shift for the forward action.
    """
    if shifts is None:
        return None
    if not shifts.count:
        return dict(count=0, families=[])
    if group is None:
        raise ArithmeticError('Nonempty finite torsor without a finite group')
    if shifts.count != group['count']:
        raise ArithmeticError('Wrong size for the one-shift torsor')
    q = _poly(group['polynomial']).numer()
    g, h = ([_poly(row) for row in group[k]] for k in ('left', 'right'))
    f = shifts.polynomial.numer()
    if q.degree() != f.degree() or any(t.gcd(t.derivative()).degree() for t in (q, f)):
        raise ArithmeticError('Nonseparable or inconsistent finite map data')
    p, roots, v, action = _split(g, h, q, shifts.matrix, f, shifts.shift == 3)
    orbits = _orbits(v, action)
    families = _families(f, orbits, roots, p)
    return _recover(f, p, roots, orbits, families)
