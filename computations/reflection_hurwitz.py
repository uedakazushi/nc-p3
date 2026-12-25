"""Hurwitz action on the forty trigonal and 120 tetragonal pencils.

Masks represent binary vectors by images of coordinates in increasing
index order. Signs are read in the target block. The orientation test
uses one independent codeword per braid generator.
"""

from collections import Counter
from functools import cache
from itertools import combinations

from reflection_pencil_groups import conjugate, cycle_type, multiply
from reflection_resolvent import branch_orbits, canonical, resolvent


def move(seq, i):
    a, b = seq[i:i+2]
    return canonical(seq[:i]+(conjugate(a, b), a)+seq[i+2:])


@cache
def actions():
    threes = branch_orbits(3, 0)
    fours = sorted(branch_orbits(4, 0), key=resolvent)
    assert tuple(map(resolvent, fours)) == tuple(g for g in threes for _ in range(3))

    def perms(labels):
        indices = {g: j for j, g in enumerate(labels)}
        return tuple(bytes(indices[move(t, i)] for t in labels) for i in range(5))
    return perms(threes), perms(fours)


def mask(indices):
    return sum(1 << i for i in indices)


def signs(p):
    bits = 0
    for i in range(0, 120, 3):
        assert max(p[i:i+3])//3 == min(p[i:i+3])//3
        if sum(a > b for a, b in combinations(p[i:i+3], 2)) % 2:
            bits |= 1 << (p[i]//3)
    return bits


def transfer(p, v):
    w = 0
    while v:
        bit = v & -v
        w |= 1 << p[bit.bit_length()-1]
        v ^= bit
    return w


def basis(rows):
    pivots = {}
    for v in rows:
        while v:
            j = v.bit_length()
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return tuple(pivots.values())


def walk(small, big):
    # One lift per base permutation, plus all loop signs in the kernel.
    one = bytes(range(40))
    table = {one: 0}
    queue = [one]
    loops = set()
    steps = [(p, signs(g)) for p, g in zip(small, big)]
    for h in queue:
        for p, v in steps:
            k, x = multiply(p, h), v ^ transfer(p, table[h])
            if k not in table:
                table[k] = x
                queue.append(k)
            else:
                loops.add(x ^ table[k])
    return table, loops


def orientation(small, big, code):
    # Vector w changes a generator sign by w + g*w.
    columns = [sum(((1 << i) ^ (1 << p[i])) << (40*k)
                   for k, p in enumerate(small)) for i in range(40)]
    columns.extend(v << (40*k) for v in basis(code) for k in range(5))
    rhs = sum(signs(p) << (40*k) for k, p in enumerate(big))
    return len(basis(columns)), len(basis(columns+[rhs]))


def orbit_size(gs, start):
    seen, todo = {start}, [start]
    for x in todo:
        for g in gs:
            if g[x] not in seen:
                seen.add(g[x])
                todo.append(g[x])
    return len(seen)


def binary_test():
    small, big = actions()
    assert all(p[i//3] == g[i]//3 for p, g in zip(small, big) for i in range(120))
    table, loops = walk(small, big)
    s = signs(multiply(big[0], multiply(big[0], big[0])))
    code = {transfer(h, s) for h in table}
    triples = branch_orbits(3, 0)
    for i, (p, g) in enumerate(zip(small, big)):
        fixed = {j for j, x in enumerate(p) if x == j}
        point = [j for j, seq in enumerate(triples) if seq[i] == seq[i+1]
                 and len(set(seq[:i]+seq[i+2:])) == 1]
        assert len(point) == 1 and point[0] in fixed
        v = signs(multiply(g, multiply(g, g)))
        assert v == mask(fixed-set(point)) and v in code
    return (len(table), orbit_size(big, 0), len(code), s.bit_count(),
            len(basis(code)), len(basis(loops)), len(basis(code | loops)),
            orientation(small, big, code))


def critical_values():
    """Reduce two characteristic-zero presentations at omega=3 mod 13."""
    import sympy as sp
    t, j = sp.symbols('t j')
    norm = lambda g: sp.Poly(g, t, modulus=13)
    a, c = 3*t**2+t+1, 2*t**2+2*t+1
    p, q = t*(a-3*c), (t-1)*(a-9*c)
    b, d = 7*(q-p), 7*(q+p)
    f = norm(a**3+b**2)
    assert f == norm(c**3+d**2) and f.degree() == 6 and f.is_sqf
    values = []
    for u, v in [(a, b), (c, d)]:
        assert norm(u).is_sqf and norm(v).is_sqf
        w = norm(3*sp.diff(u, t)*v-2*sp.diff(v, t)*u)
        r = sp.Poly(sp.resultant(w.as_expr(), j*f.as_expr()-norm(u**3).as_expr(), t),
                    j, modulus=13).monic()
        assert w.degree() == r.degree() == 3 and r.is_sqf and r(0) and r(1)
        values.append(r)
    assert sp.gcd(*values).degree() == 0
    return tuple(v.as_expr() for v in values)


if __name__ == '__main__':
    a, b = actions()
    print('Generator cycles:', sorted(Counter(cycle_type(a[0])).items()),
          sorted(Counter(cycle_type(b[0])).items()))
    print('Action and binary ranks:', binary_test())
    print('Critical values mod 13:', critical_values())
