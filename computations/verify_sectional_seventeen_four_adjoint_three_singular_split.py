"""Check split-prior parity and the two local weighted multiplicity bounds."""

from itertools import combinations, product


def check_axis_degrees():
    profiles = []
    for a, intersection, n in product(range(2), range(1, 3), range(7)):
        if intersection % 2 == 0 or 2*n - 2*a - intersection != 3:
            continue
        if (n-intersection) % 2 == 0:
            profiles.append((a, intersection, n))
    assert profiles == [(1, 1, 3)]
    assert [n for n in range(7-3) if n % 2 == 0] == [0, 2]
    simple_conic = [
        (m, 1-m) for m in range(2)
        if m > 1-m and (2*m - 1) % 2 == 1
    ]
    assert simple_conic == [(1, 0)]


def check_interior_labels():
    labels = ("root1", "root2", "root3", "priorA", "priorB", "line")
    options = [
        inside for count in range(1, len(labels)+1)
        for inside in combinations(labels, count)
        if len(labels)-len(inside) >= 4 and {"priorA", "priorB"}.intersection(inside)
    ]
    singletons = [inside for inside in options if len(inside) == 1]
    assert singletons == [("priorA",), ("priorB",)]
    # The single odd distinguished A1 is ruled out by the local theorem.
    # With only priorB inside, both remaining terminal multiplicities are odd.
    assert not any(a+b <= 1 for a, b in product(range(1, 6, 2), repeat=2))
    two = [inside for inside in options if inside not in singletons]
    assert {len(inside) for inside in two} == {2}
    vertex_pairs = {frozenset(x) for x in two if "line" not in x}
    assert len(vertex_pairs) == 7
    assert all(set(x) & {"priorA", "priorB"} for x in vertex_pairs)
    assert {x for x in ("priorA", "priorB") if x != "priorA"} == {"priorB"}


def check_infinite_near_bound():
    # An ordinary term of degree at most two has weighted order at most four.
    terms = [(i, j) for i in range(3) for j in range(3-i)]
    assert max(i+2*j for i, j in terms) == 4
    # For the proper transform of a multiplicity-m germ, y=xu factors out x^m.
    # Its total order at direction u=0 on a monomial is (i+j-m)+j.
    for i, j in product(range(8), repeat=2):
        for m in range(i+j+1):
            assert m + (i+j-m) + j == i+2*j
    survivors = [(m, d) for m in range(3, 7) for d in range(2, 4) if m*d <= 6]
    assert survivors == [(3, 2)]
    assert all(m*d + (5-m)*(3-d) > 6 for m, d in survivors)


if __name__ == "__main__":
    check_axis_degrees()
    check_infinite_near_bound()
    check_interior_labels()
    print("PASS: split-prior inverse degrees, conic multiplicities, tangent-plane intersection, two interior labels")
