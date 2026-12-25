"""Test the ten line obstructions on webs of differences of five squares.

These special webs are used only for interpolation of the linear forms.
The general K3 surfaces, not their special models here, enter the period proof.
"""

from itertools import combinations, count

from flint import nmod_mat

if __package__:
    from .relative_periods import PAIRS, SYM, P, delta
else:
    from relative_periods import PAIRS, SYM, P, delta


def row(a, b):
    q = [a[i] * a[j] - b[i] * b[j] for i, j in SYM]
    # Generator of the exterior square of the common kernel of a and b.
    w = []
    for i, j in PAIRS:
        k, l = sorted(set(range(4)) - {i, j})
        w.append((-1)**(i + j - 1) * (a[k] * b[l] - a[l] * b[k]))
    assert all(sum(x * y for x, y in zip(w, col)) == 0
               for col in zip(*delta(q)))
    return [v * z for v in w for z in q]


def webs():
    n = count(1)
    result = []
    for _ in range(5):
        basis = [[pow(next(n), 37, P) for _ in range(4)] for _ in range(4)]
        assert nmod_mat(basis, P).det() != 0
        forms = basis + [[-sum(c) for c in zip(*basis)]]
        block = [row(a, b) for a, b in combinations(forms, 2)]
        assert all(sum(c) == 0 for c in zip(*block))
        result.append(block)
    return result


def gram():
    return [[2 * int(i != j) for j in range(10)] for i in range(10)]


if __name__ == "__main__":
    blocks = webs()
    print("ranks", [nmod_mat(b, P).rank() for b in blocks])
    print("together", nmod_mat(sum(blocks, []), P).rank())
    print("Gram determinant", nmod_mat(gram(), P).det())
