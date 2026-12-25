"""Two six-section embeddings on the same collection of unordered pairs."""
from itertools import combinations, combinations_with_replacement

from flint import nmod_mat

if __package__:
    from .relative_limit import P, lines
else:
    from relative_limit import P, lines


def dimensions(blocks):
    pairs = list(combinations(range(4), 2))
    wedge, secant = [], []
    for a, b in lines(blocks):
        # The pencil uses the first two squares. On this affine chart both
        # agree on the two points, so the intersection is the difference.
        assert all(a[i]**2 % P == b[i]**2 % P for i in range(4))
        wedge.append([(a[i]*b[j] - a[j]*b[i]) % P for i, j in pairs])
        secant.append([(a[i]*a[j] - b[i]*b[j]) % P for i, j in pairs])

    def restrict(m):
        q = [[x*y for x, y in combinations_with_replacement(row, 2)] for row in m]
        return nmod_mat(m, P).rank(), nmod_mat(q, P).rank()

    return restrict(wedge), restrict(secant)


def hurwitz():
    pairs = list(combinations(range(8), 2))
    tau = [1, 0] + list(range(2, 8))
    fixed = [p for p in pairs if tuple(sorted(tau[i] for i in p)) == p]
    branch = (len(pairs) - len(fixed))//2
    return len(pairs), branch, 1 - len(pairs) + 16 * branch // 2


if __name__ == "__main__":
    print("degree, ramification at one value, genus", hurwitz())
    print("ranks on pairs", dimensions(6))
