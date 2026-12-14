"""Septic coefficient torus: integer tests for all supports, over algebraically closed k of char. 0."""
from collections import Counter
from itertools import product
from math import prod

import sympy as s
from sympy.matrices.normalforms import smith_normal_decomp

NAMES = "fpgqdetl"
WEIGHTS = s.Matrix([[1,-2,0], [1,0,-2], [-2,1,0], [0,1,-2],
                    [-2,0,0], [0,-2,0], [0,0,-2], [-1,-1,2]])
SWAP = [2, 3, 0, 1, 5, 4, 6, 7]
V = s.symbols(' '.join(NAMES))
f, p, g, q, d, e, t, lam = V
A = s.Matrix([[0, d, 0, -g*e], [1, 0, 0, g*f], [0, g, 0, d], [0, 0, 1, 0]])
B = s.Matrix([[0, 0, -e, f*d], [0, 0, f, -e], [1, 0, 0, f*g], [0, 1, 0, 0]])
DELTA = s.Poly((t*s.eye(4) - p*A + q*B).det(), *V)


def smith(M):
    diag, left, right = smith_normal_decomp(M, domain=s.ZZ)
    assert left*M*right == diag and abs(left.det()) == abs(right.det()) == 1
    indexes = [abs(x) for x in diag.diagonal() if x]
    assert len(indexes) == M.rank()
    return (prod(indexes) if len(indexes) == 3 else 0), left[len(indexes):, :]


def support_data(mask):
    active = [i for i in range(8) if mask >> i & 1]
    if not any(all(not power or i in active for i, power in enumerate(exp))
               for exp in DELTA.monoms()):
        return None
    W = WEIGHTS[active, :]
    size, ker = smith(W)
    fixed, _ = smith(W.col_join(s.Matrix([[1,-1,0]])))
    has_x = all(not (k % 2) for k in ker*s.Matrix([int(i == 7) for i in active]))
    paired = all(SWAP[j] in active for j in active)
    return active, size, fixed, has_x, paired, ker


def y_equations(data, coefficients):
    """Empty tuple for no further constraints. Test each returned monomial for equality to one."""
    active, _, _, _, paired, ker = data
    if not paired:
        return (s.S.Zero,)
    # After applying JS the last four entries acquire a minus sign.
    rhs = [(1 if i < 4 else -1)*coefficients[i]/coefficients[SWAP[i]] for i in active]
    return tuple(s.cancel(prod(x**int(a) for x, a in zip(rhs, row))) for row in ker.tolist())


def clique_sizes(data, has_y):
    active, size, fixed, has_x, paired, _ = data
    assert not has_y or paired
    if not has_y:
        return (size or 'inf',) if has_x else ()
    if not has_x:
        assert fixed == 2 and size in (2, 6)
        return (2,)
    if not size:
        return ('inf', 'inf' if not fixed else 1)
    if size == 8:
        assert active == [4, 5, 6]
        return (4, 1, 1)
    assert size//fixed in (1, 3)
    return (size//2, fixed//2)


def main():
    counts = Counter()
    examples = {}
    for m in range(256):
        data = support_data(m)
        if data is None:
            continue
        I, size, fixed, x, paired, ker = data
        key = ''.join(NAMES[i] for i in I)
        assert size in (0, 2, 4, 6, 8)
        if not size:
            assert x
            if paired:
                assert (key, fixed) in [('t', 0), ('tl', 4)]
        if paired:
            if x:
                assert (size, fixed) in [(0,0), (0,4), (2,2), (4,4), (6,2), (8,4)]
            else:
                assert (size, fixed) in [(2,2), (6,2)]
            clique_sizes(data, True)
            # These are symbolic conditions, not assumptions about the actual point.
            equations = y_equations(data, V)
            print(key, 'X', x, 'A', size, 'fixed', fixed, 'Y tests', equations)
        counts[(x, paired, size, fixed if paired else None)] += 1
        v = tuple(s.Integer(int(i in I)) for i in range(8))
        if DELTA(*v):
            y = all(eq == 1 for eq in y_equations(data, v))
            examples[key] = clique_sizes(data, y)
    for x, paired in product((False, True), repeat=2):
        print(x, paired, {n: sum(k for (a,b,c,j), k in counts.items()
                                if (x,paired,n) == (a,b,c)) for n in (0,2,4,6,8)})
    cases = {'pgtl': (), 'pgt': (2,), 'fpt': (4,), 'ftl': (6,), 'fdt': (8,),
             'ft': ('inf',), 'pqt': (1,1), 'detl': (2,2), 'fgt': (3,1),
             'det': (4,1,1), 't': ('inf','inf'), 'tl': ('inf',1), 'pqtl': (2,)}
    for name, sizes in cases.items():
        assert examples[name] == sizes, (name, examples.get(name))
    print('PASS:', sum(counts.values()), 'admissible supports;', len(cases), 'exact witnesses.')


if __name__ == '__main__':
    main()
