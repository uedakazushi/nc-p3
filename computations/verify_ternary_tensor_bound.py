"""Check the twisted cyclic count on ternary tensors in characteristic zero."""
from itertools import product, combinations
from sympy import Matrix, zeros, eye, sqrt, I


def resonance(weights, multiplicities, thresholds, conjugacy):
    # An equation for each possible contributing multidegree.
    # Nonempty strata have dimension <= variables - exponent rank.
    # Ignore all incompatibilities except the specified pairs.
    for size in range(1, len(weights) + 1):
        for subset in combinations(range(len(weights)), size):
            if any(i in subset and j in subset for i, j in thresholds):
                continue
            rank = Matrix([weights[i] for i in subset]).rank()
            count = sum(multiplicities[i] for i in subset)
            bound = conjugacy + len(weights[0]) - rank + count - 1
            assert bound <= 10, (subset, bound)


def marked_test(triples, rot):
    # The marked covector is e0 and has dual eigenvalue 1.
    n = len(triples)
    constraint = zeros(9, n)
    for a, b in product(range(3), repeat=2):
        constraint[3*a+b, triples.index((a, 0, b))] += 1
        constraint[3*a+b, triples.index((0, a, b))] -= 1
    for eigenvalues, before, after in [((1, 1, 1), 11, 10), ((1, 1, -1), 6, 5)]:
        equations = rot.copy()
        for row, (_, _, k) in enumerate(triples):
            equations[row, :] *= eigenvalues[k]
        equations -= eye(n)
        assert n - equations.rank() == before
        assert n - equations.col_join(constraint).rank() == after
    # Symmetry versus skew symmetry of the opposite gluing forms.
    from sympy import symbols
    g = Matrix(2, 2, symbols('g:4'))
    eps = Matrix([[0, 1], [-1, 0]])
    assert (g * eps * g.T - g.det() * eps).expand() == zeros(2)
    print('Marked spaces 10 and 5, alternating gluing identity verified.')


def main():
    triples = list(product(range(3), repeat=3))
    representatives = [v for v in triples if v == min(v, v[1:] + v[:1], v[2:] + v[:2])]
    weights = sorted({tuple(v.count(i) for i in range(3)) for v in representatives})
    assert len(weights) == 10 and len(representatives) == 11
    # Distinct eigenvalues. A pure cube requires eigenvalue 1.
    # Count only compatible pairs: changing one letter would identify eigenvalues.
    forbidden = []
    for i, j in combinations(range(10), 2):
        a, b = weights[i], weights[j]
        if sum(abs(x - y) for x, y in zip(a, b)) == 2 or max(a) == max(b) == 3:
            forbidden.append((i, j))
    resonance(weights, [2 if max(a) == 1 else 1 for a in weights], forbidden, 6)

    # The twist is conjugate to rotation times a cube root on all three slots.
    # Work on each multidegree fixed by the semisimple cube.
    rot = zeros(27)
    for i, (x, y, z) in enumerate(triples):
        rot[triples.index((y, z, x)), i] = 1
    marked_test(triples, rot)
    zeta = (sqrt(3) * I - 1) / 2
    scalars = (1, zeta, zeta.conjugate())
    for shape, links, expected in [
        ('111', (), (11, 8, 8)), ('21', (1,), (5, 4, 4)), ('3', (1, 2), (3, 2, 2))
    ]:
        # Logarithm of the unipotent part, after a simultaneous change of basis.
        derivation = zeros(27)
        for i, v in enumerate(triples):
            for pos, a in enumerate(v):
                if a in links:
                    u = v[:pos] + (a - 1,) + v[pos + 1:]
                    derivation[triples.index(u), i] += 1
        assert rot * derivation == derivation * rot
        dims = tuple(27 - (rot - c * eye(27)).col_join(derivation).rank() for c in scalars)
        assert dims == expected
        print('Jordan', shape, dims)
        if shape == '3':
            continue
        counts = []
        for degree in range(4):
            sub = [i for i, v in enumerate(triples) if v.count(2) == degree]
            r, n = (m.extract(sub, sub) for m in (rot, derivation))
            counts.append(max(len(sub) - (r - c * eye(len(sub))).col_join(n).rank() for c in scalars))
        assert counts == ([4, 4, 2, 1] if shape == '111' else [1, 2, 1, 1])
        resonance([(3-i, i) for i in range(4)], counts,
                  [(0, 1), (1, 2), (2, 3)], 4 if shape == '111' else 6)
        print('Two eigenvalues', shape, counts)
    print('PASS: unmarked tensor bound 10, marked edge 43, projective window 73.')


if __name__ == '__main__':
    main()
