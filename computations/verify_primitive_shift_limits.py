"""Primitive shifts on the Walsh slice and the diagonal square curve."""
from collections import Counter
from itertools import permutations, product
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form


def walsh():
    weights = sorted(set(permutations((2, 0, -1, -1))) |
                     set(permutations((1, 1, -1, -1))))
    rotation = [3, 2, 1, 1, 3, 2, 2, 3, 1] + [0]*9
    for sign in (1, -1):
        counts = Counter()
        for n in product(range(4), repeat=3):
            if sum(n) % 2 == 0:
                continue
            support = [w for w, b in zip(weights, rotation)
                       if (sum(x*y for x, y in zip(w[1:], n))+sign*b) % 4 == 0]
            counts[len(support)] += 1
            assert Matrix(support).rank() == min(len(support), 3)
            assert any(max(column) <= 0 for column in zip(*support))
        assert counts == {2: 24, 6: 8}
    for k, expected in [(2, [3, 7, 10, 16]), (3, [4, 8, 9, 15])]:
        support = [j for j, w in enumerate(weights) if (w[k]+rotation[j]) % 2 == 0]
        assert support == expected
        matrix = Matrix([weights[j][1:] for j in support])
        smith = smith_normal_form(matrix, domain=ZZ)
        assert [abs(smith[j, j]) for j in range(3)] == [1, 1, 4]
    print("Walsh: both orientations, 32 diagonal cases and two squares")


def square():
    # z is a primitive sixteenth root. Coefficients are in Q[z]/(z^8+1).
    # Pure terms divided by 8 and mixed terms divided by 24.
    power = (-1, 3, 1, -3)
    perm = (2, 3, 1, 0)
    assert sum(power) == 0 and len({0, perm[0], perm[perm[0]], perm[perm[perm[0]]]}) == 4
    def reduced(*exponents):
        return tuple(sum((-1)**((n % 16)//8) for n in exponents if n % 8 == j)
                     for j in range(8))
    terms = {(j,)*4: (2+8*(j % 2),) for j in range(4)}
    for x, y in product(range(2), range(2, 4)):
        terms[x, x, y, y] = (4, 8*((x+y) % 2))
    for mon, coeff in terms.items():
        target = tuple(sorted(perm[j] for j in mon))
        shift = sum(power[j] for j in mon)
        assert reduced(*(n+shift for n in coeff)) == reduced(*(n-4 for n in terms[target]))
    print("Square: h=z^2, multiplier -i, all 8 terms")


if __name__ == "__main__":
    walsh()
    square()
