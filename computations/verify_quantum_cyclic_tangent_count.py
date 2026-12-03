"""Compare cyclic PBW traces with both flattening differentials at quantum windows."""
from collections import Counter
from itertools import combinations, permutations, product

from flint import nmod_mat

PRIME = 97
INDICES = range(4)
PAIRS = list(product(INDICES, repeat=2))
WORDS = list(product(INDICES, repeat=4))
DEGREES = sorted({tuple(word.count(i) for i in INDICES) for word in WORDS})


def parameters(x, y, z):
    weights = [[0] * 4 for _ in INDICES]
    for (i, j), weight in zip(combinations(INDICES, 2),
                               (x, y, -x - y, z, x - z, y + z), strict=True):
        weights[i][j], weights[j][i] = weight, -weight
    assert all(sum(row) == 0 for row in weights)
    return weights


def face_type(weights):
    faces = []
    for omitted in INDICES:
        i, j, k = (s for s in INDICES if s != omitted)
        face = weights[i][j] + weights[j][k] + weights[k][i]
        faces.append((-1) ** omitted * face % 96)
    return sum(n * (n - 1) // 2 for n in Counter(faces).values()), faces.count(0)


def trace_count(weights):
    count = 0
    for degree in DEGREES:
        values = {sum(u * a for u, a in zip(weights[i], degree, strict=True)) % 96
                  for i in INDICES if degree[i]}
        count += len(values) == 1
    return count


def tensor_tangent(weights):
    volume = {}
    for word in permutations(INDICES):
        inversions = [(i, j) for i, j in combinations(INDICES, 2) if word[i] > word[j]]
        exponent = sum(weights[word[i]][word[j]] for i, j in inversions)
        volume[word] = (-1) ** len(inversions) * pow(5, exponent % 96, PRIME)
    equations = []
    for slots in ((0, 1, 2, 3), (1, 2, 3, 0)):
        order = [tuple(word[i] for i in slots) for word in WORDS]
        coefficients = dict(zip(order, [volume.get(w, 0) for w in WORDS], strict=True))
        matrix = nmod_mat([[coefficients[left + right] for right in PAIRS]
                           for left in PAIRS], PRIME)
        left, a = matrix.transpose().nullspace()
        right, b = matrix.nullspace()
        assert a == b == 10
        for u, v in product(range(a), range(b)):
            equations.append([left[4 * i + j, u] * right[4 * k + l, v] for i, j, k, l in order])
    return 256 - nmod_mat(equations, PRIME).rank()


def main():
    assert pow(5, 48, PRIME) != 1 and pow(5, 32, PRIME) != 1
    representatives = {}
    for xyz in product(range(0, 96, 6), repeat=3):
        matrix = parameters(*xyz)
        m, n = face_type(matrix)
        expected = 5 + 3 * m + n * (n - 1)
        assert trace_count(matrix) == expected
        representatives.setdefault((m, n), matrix)
    for (m, n), matrix in sorted(representatives.items()):
        tangent = tensor_tangent(matrix)
        assert tangent == 61 + 3 * m + n * (n - 1)
        print(f'{m} equal pairs, {n} unit faces: affine tangent {tangent}')
    print('PASS 4096 row-normalized backgrounds and explicit differential for each observed type')


if __name__ == '__main__':
    main()
