"""Incidence cocycle and connected covers of the nine-component union containing Q_30."""

from itertools import combinations, permutations
from math import gcd

from sympy import Matrix

from verify_higher_incidence import facets


def transport(source, target):
    """Exponent of the transition from one component's chart to the other."""
    return int(source == "B" and target in ("C", "W")) - int(
        target == "B" and source in ("C", "W")
    )


def nerve():
    return {
        face
        for facet in facets
        for size in range(1, len(facet) + 1)
        for face in combinations(sorted(facet), size)
    }


def cocycle():
    faces = nerve()
    vertices, edges, triangles = [
        sorted(face for face in faces if len(face) == size)
        for size in (1, 2, 3)
    ]
    boundary = Matrix([
        [int(u == j) - int(u == i) for i, j in edges] for (u,) in vertices
    ])
    relations = Matrix([
        [int(edge in ((i, j), (j, k))) - int(edge == (i, k))
         for i, j, k in triangles]
        for edge in edges
    ])
    w = Matrix([[transport(i, j) for i, j in edges]])
    path = (("Q", "B"), ("B", "C"), ("C", "Q"))
    cycle = Matrix([
        int((i, j) in path) - int((j, i) in path) for i, j in edges
    ])
    assert (boundary * relations).is_zero_matrix
    assert (w * relations).is_zero_matrix
    assert (boundary * cycle).is_zero_matrix
    assert (w * cycle)[0] == 1
    assert len(edges) - boundary.rank() - relations.rank() == 1
    return len(vertices), len(edges), len(triangles), boundary.rank(), relations.rank()


def compose(a, b):
    return tuple(a[i] for i in b)


def transitive(a, b):
    orbit = {0}
    while True:
        new = orbit | {a[i] for i in orbit} | {b[i] for i in orbit}
        if new == orbit:
            return len(orbit) == len(a)
        orbit = new


def enumerate_covers(d):
    """Count all labeled commuting pairs, then divide by the orbit size.

    For a transitive abelian action the image is simply transitive, and its
    centralizer in S_d is its regular right action of order d.
    """
    group = list(permutations(range(d)))
    identity = tuple(range(d))
    counts = [0, 0, 0]
    for a in group:
        for b in group:
            if compose(a, b) != compose(b, a) or not transitive(a, b):
                continue
            square = compose(b, b)
            counts[0] += b == identity
            counts[1] += compose(square, square) == identity
            counts[2] += 1
    orbit_size = len(group) // d
    assert all(n % orbit_size == 0 for n in counts)
    return tuple(n // orbit_size for n in counts)


def cover_counts(d):
    if d < 1:
        raise ValueError("degree must be positive")

    def sigma(n):
        return sum(b for b in range(1, n + 1) if n % b == 0)

    return 1, sigma(gcd(4, d)), sigma(d)


if __name__ == "__main__":
    print("vertices, edges, triangles, boundary ranks:", cocycle())
    for d in range(1, 6):
        result = enumerate_covers(d)
        assert result == cover_counts(d)
        print("degree", d, "connected covers:", result)
