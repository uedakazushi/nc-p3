"""Necessary lattice profiles for a finite unramified noncoplanar vertex."""
from sectional_matched_vertex_profiles import (
    tails, profiles, labels, geometrical_degrees, census,
)


if __name__ == "__main__":
    counts, survivors, by_type = census()
    expected = {
        (2, ()): 8, (2, ((2, 2), (2, 3))): 10, (2, ((2, 3),)): 4,
        (3, ()): 8, (3, ((2, 2),)): 3, (3, ((2, 2), (3, 2))): 3,
        (3, ((3, 2),)): 5,
    }
    assert dict(counts) == expected
    assert len(survivors) == 25
    print("profile histogram:", sorted(counts.items()))
    print("number of profiles supporting each pair of degrees:", sorted(by_type.items()))
    print("surviving profiles:", len(survivors))
    for profile in survivors:
        print(profile)
