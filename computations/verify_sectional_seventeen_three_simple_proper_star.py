"""Verify all possible root graphs of the two three-centre lines in the star."""
from itertools import combinations

centre = 0
left = (1, 2)
right = (3, 4)
old_only = 5


def line(points):
    return (1, *(int(i in points) for i in range(6)))


def prior(i):
    return (0, *(-1 if j == i else 1 if j == old_only else 0 for j in range(6)))


def product(a, b):
    return a[0]*b[0]-sum(c*d for c, d in zip(a[1:], b[1:]))


base_lines = [line((centre, *left)), line((centre, *right))]
links = [(i, j) for i in left for j in right]
for prox in (None, 0, 1, 2, 3, 4):
    for size in range(3):
        for chosen in combinations(links, size):
            if len(set(i for i, _ in chosen)) != size or len(set(j for _, j in chosen)) != size:
                continue
            if prox is not None and any(prox not in pair for pair in chosen):
                continue
            roots = base_lines+[line((*pair, old_only)) for pair in chosen]
            if prox is not None:
                roots.append(prior(prox))
            assert all(product(root, root) == -2 for root in roots)
            reached = {0}
            while True:
                more = {j for i in reached for j, row in enumerate(roots)
                        if j != i and product(roots[i], row) == 1}
                if more <= reached:
                    break
                reached |= more
            assert (1 in reached) == (prox == centre)
            if prox == centre:
                assert len(roots) == 3
                # The remaining three input-only centres miss these curves.
                H_old = (4,1,1,1,1,1,0)
                assert [product(H_old, root) for root in roots] == [1, 1, 1]
print("The two lines have equal old image only in the A3 star; each of its three curves has input degree one.")
