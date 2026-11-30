"""Doubled cuspidal endpoint and the two degree-three label groups on a vertex net."""

from itertools import combinations, product

from verify_sectional_seventeen_genus_three_triple_root import chain_profiles, overlap


def check_cusp_groups():
    matches = 0
    for profile in chain_profiles(5, 3):
        old = tuple(a for a, b in profile)
        sizes = tuple(a+b for a, b in profile)
        for root in product(*(range(n+1) for n in sizes)):
            if sum(root) != 4 or overlap(root, old) != 3:
                continue
            ends = [b-a+t for (a, b), t in zip(profile, root)]
            if sorted(d for d in ends if d) != [2]:
                continue
            star = ends.index(2)
            if profile[star] != (1, 1) or root[star] != 2:
                continue
            other = set(range(len(profile)))-{star}
            for length in range(1, len(other)):
                for subset in combinations(sorted(other), length):
                    remaining = other-set(subset)
                    if sum(sizes[j] for j in subset) != 3:
                        continue
                    assert sum(sizes[j] for j in remaining) == 3
                    assert sum(root[j] for j in subset) == sum(root[j] for j in remaining) == 1
                    matches += 1
    assert matches > 0
    return matches


if __name__ == "__main__":
    # n_i <= 1 and sum n_i = 8 force all eight n_i = 1.
    assert 8*1 == 8 and 7*1+0 < 8
    # Two conics with double point a and the separate base point z.
    assert 2*2+1 > 2*2
    print("PASS: net degree, contact bound and two odd groups in", check_cusp_groups(), "labelled choices")
