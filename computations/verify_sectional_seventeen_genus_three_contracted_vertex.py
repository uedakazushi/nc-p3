"""Endpoint, fixed-divisor and exceptional-value tests for the finite nodal vertex."""

from itertools import combinations, product

from verify_sectional_seventeen_genus_three_triple_root import chain_profiles, overlap


def check_profiles():
    count = 0
    for profile in chain_profiles(5, 3):
        sizes = tuple(a+b for a, b in profile)
        old = tuple(a for a, b in profile)
        prefixes = list(product(*(range(n+1) for n in sizes)))
        for root in prefixes:
            if sum(root) != 3 or overlap(root, old) != 3:
                continue
            ends = [b-a+t for (a, b), t in zip(profile, root)]
            if sorted(d for d in ends if d) != [1] or any(d and not b for d, (a, b) in zip(ends, profile)):
                continue
            star = ends.index(1)
            for z, ((a, b), length, end) in enumerate(zip(profile, root, ends)):
                if not b or end != 0 or length >= sizes[z]:
                    continue
                assert a-length == b >= 1
                off = [j for j, ((ao, bn), passed, dj) in enumerate(zip(profile, root, ends))
                       if j != z and ao and bn and passed == 0 and dj == 0]
                if not off:
                    continue
                assert len(off) == 1 and profile[off[0]] == (1, 1)
                assert a-length == 1
                assert profile[star][0] == root[star] and profile[star][1] == 1
                # A positive number of old ancestors on the root was excluded geometrically.
                if profile[star][0]:
                    continue
                assert profile[star] == (0, 1)
                count += 1
                # Every contracted plane line must pass the zero endpoint of
                # the seven-simple cubic pencil, hence its complete prefix.
                lines = [line for line in prefixes if sum(line) == 4 and line[z] == sizes[z]]
                assert sizes[z] >= 2
                assert all(overlap(left, right) >= 2 for left, right in combinations(lines, 2))
    assert count > 0
    return count


if __name__ == "__main__":
    assert [(s, t) for s, t in product(range(3), range(2)) if 6+s+t+11 >= 20] == [(2, 1)]
    print("PASS: endpoint weights, disjoint off-line exception and four-centre line obstruction;",
          check_profiles(), "labelled cluster choices")
