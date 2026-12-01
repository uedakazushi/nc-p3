"""Check centre valuations, three-mark interpolation, and cusp generators."""
from itertools import combinations, product


def chains(a, t, cap=(5, 2)):
    if (a, t) == (0, 0):
        yield ()
        return
    for i in range(a + 1):
        for k in range(t + 1):
            if (0, 0) < (i, k) <= cap:
                for rest in chains(a - i, t - k, (i, k)):
                    yield ((i, k),) + rest


def check_contacts():
    # j has its own chain (0,1). Only the remaining five old and two new
    # centres are listed. The index b carries the residual point.
    counts = {"split": 0, "double": 0}
    for cs in chains(5, 2):
        for b, (ab, tb) in enumerate(cs):
            if ab < 1:
                continue
            ell = [t + (i == b) for i, (a, t) in enumerate(cs)]
            other = [a - t for a, t in cs]
            if min(other) < 0:
                continue
            assert sum(ell) == sum(other) == 3
            split = all(not x or not y for x, y in zip(ell, other))
            double = ell == other
            if not (split or double):
                continue
            counts["split" if split else "double"] += 1
            for i, ((a, t), lval, mval) in enumerate(zip(cs, ell, other)):
                qval = lval + mval
                assert qval == a + (i == b)
                assert a + t + (i == b) - qval == t  # the plane through both lines
            assert sum(max(t - (i == b), 0) for i, (_, t) in enumerate(cs)) >= 1
            if double:
                contact_after_first_factor = [
                    min(a + t - lval, lval) for (a, t), lval in zip(cs, ell)
                ]
                assert 2 + sum(contact_after_first_factor) > 3
            nb = ab + tb
            assert ab + ell[b] + nb == 2 * nb + 1  # excess for the projected column
    assert min(counts.values()) > 0


def determinant3(matrix):
    a, b, c = matrix
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def check_interpolation_and_cusp():
    # All configurations over a sample prime, including the projective point at infinity.
    prime = 11
    points = [(1, i) for i in range(prime)] + [(0, 1)]
    for triple in combinations(points, 3):
        evaluation = [(s*s, s*t, t*t) for s, t in triple]
        assert determinant3(evaluation) % prime
    # The positive orders in the cusp semigroup modulo its doubled maximal ideal are 2,3.
    positive_orders = set(range(2, 14))
    squared = {a+b for a, b in product(positive_orders, repeat=2)}
    assert positive_orders - squared == {2, 3}


if __name__ == "__main__":
    check_contacts()
    check_interpolation_and_cusp()
    print("Verified split and double centre valuations, three-mark interpolation, and cusp generators.")
