"""Check the four rotation modes of the two-flattening tangent at commutative volume."""
from itertools import combinations, permutations, product
from flint import nmod_mat

P = 97
WORDS = list(product(range(4), repeat=4))
INDEX = {word: i for i, word in enumerate(WORDS)}


def rotate(word):
    return word[1:] + word[:1]


def volume(word):
    if len(set(word)) != 4:
        return 0
    return (-1) ** sum(word[i] > word[j] for i, j in combinations(range(4), 2))


def normal_rows():
    rows = []
    symmetric_pairs = [tuple(set(permutations(pair)))
                       for pair in product(range(4), repeat=2) if pair[0] <= pair[1]]
    for shift in (False, True):
        for left, right in product(symmetric_pairs, repeat=2):
            row = [0] * 256
            for a, b in product(left, right):
                word = a + b
                row[INDEX[rotate(word) if shift else word]] = 1
            rows.append(row)
    return rows


def orbit_rows():
    # GL at all four slots includes the radial direction.
    rows = []
    for slot, target, source in product(range(4), repeat=3):
        rows.append([volume(w[:slot] + (source,) + w[slot + 1:]) if w[slot] == target else 0
                     for w in WORDS])
    return nmod_mat(rows, P)


def main():
    normal = normal_rows()
    orbit = orbit_rows()
    assert nmod_mat(normal, P).rank() == 165 and orbit.rank() == 46
    assert (nmod_mat(normal, P) * orbit.transpose()).rank() == 0
    assert pow(22, 2, P) == P - 1
    for root, expected in ((1, 45), (22, 0), (-1, 0), (-22, 0)):
        shift = []
        for j, word in enumerate(WORDS):
            row = [0] * 256
            row[INDEX[rotate(word)]] -= 1
            row[j] -= root
            shift.append(row)
        tangent_mode = 256 - nmod_mat(normal + shift, P).rank()
        orbit_mode = orbit.rank() - (nmod_mat(shift, P) * orbit.transpose()).rank()
        assert tangent_mode - orbit_mode == expected
        print(f'Signed rotation mode {root}: tangent {tangent_mode}, orbit {orbit_mode}, slice {expected}')
    print('PASS commutative-volume signed rotation fixes the full transverse tangent.')


if __name__ == '__main__':
    main()
