"""Four-position torus tangent, the adjoint cone and its quotient."""
from itertools import combinations, permutations

from sympy import Matrix, eye, kronecker_product, symbols


def ranks():
    edges = list(combinations(range(4), 2))
    face = Matrix.zeros(4, 6)
    edge = Matrix.zeros(6, 4)
    for i, (a, b) in enumerate(edges):
        edge[i, a] = 1
        edge[i, b] = -1
    for i, (a, b, c) in enumerate(combinations(range(4), 3)):
        for e, sign in [((a, b), 1), ((b, c), 1), ((a, c), -1)]:
            face[i, edges.index(e)] = sign
    cycle = eye(4)-eye(4)[[1, 2, 3, 0], :]
    overlap = kronecker_product(cycle, face)
    # A direct swap through the cyclic seam must give the same coefficient
    # as five swaps along the linear order. Only imposing the braid leaves
    # three extra common row sums.
    seam = Matrix.zeros(24, 24)
    for row, (i, k, l, j) in enumerate(permutations(range(4))):
        def put(slot, a, b, sign):
            col = 6*slot + edges.index(tuple(sorted((a, b))))
            seam[row, col] += sign if a < b else -sign
        put(3, j, i, -1)
        for step in [(0, i, k), (1, i, l), (2, i, j), (1, l, j), (0, k, j)]:
            put(*step, 1)
    overlap = Matrix.vstack(overlap, seam)
    gauge = kronecker_product(cycle, edge)
    change = Matrix.hstack(face, face, face, face)
    assert (overlap*gauge).is_zero_matrix and (change*gauge).is_zero_matrix
    return (24-overlap.rank(), gauge.rank(), change.rank(),
            24-Matrix.vstack(overlap, change).rank())


def tensor_rank():
    """Independently impose every adjacent swap on 24 log coefficients."""
    words = list(permutations(range(4)))
    edges = list(combinations(range(4), 2))
    equations = Matrix.zeros(96, 48)
    for k, word in enumerate(words):
        for pos in range(4):
            row = 4*k+pos
            other = (pos+1) % 4
            a, b = word[pos], word[other]
            changed = list(word)
            changed[pos], changed[other] = b, a
            equations[row, words.index(tuple(changed))] = 1
            equations[row, k] = -1
            col = 24+6*pos+edges.index(tuple(sorted((a, b))))
            equations[row, col] = -1 if a < b else 1
    return 48-equations.to_DM().rank()-1


def brackets():
    a, b, c, d, e, f = symbols("a b c d e f")
    p = Matrix([[a, b], [c, -a]])
    q = Matrix([[d, e], [f, -d]])
    w = Matrix([[a, b, c], [d, e, f]])
    u, v, z = [w[:, [i, j]].det() for i, j in combinations(range(3), 2)]
    return (p*q-q*p)-Matrix([[z, 2*u], [-2*v, -z]])


def charts():
    z, t = symbols("z t")
    p = Matrix([[0, 1], [z, 0]])
    q = t*p
    return tuple((u*v).trace()/2 for u, v in [(p, p), (p, q), (q, q)])


if __name__ == "__main__":
    print("Overlap kernel, gauges, face variations, common kernel", ranks())
    print("Bracket minus minors", brackets().expand())
    print("Invariants on the first chart", charts())
