"""Check cusp flag exhaustion and the parity obstruction for a fourth-centre line."""
from itertools import product

from verify_sectional_seventeen_matched_finite_vertex_profiles import profiles

cases = []
for x, profile in profiles():
    if x != 4 or sum(t > 0 and v == 0 for t, v in profile[1:]) < 2:
        continue
    cases.append(profile)
    assert profile[0][0] == 1 and profile.count((1, 0)) == 2
    clusters = []
    on_line = set()
    offset = 0
    for b, (t, v) in enumerate(profile):
        eps = v - int(b == 0)
        n = 2*t+eps
        cluster = tuple(range(offset, offset+n))
        clusters.append(cluster)
        if b == 0 or t == 0:
            on_line.update(cluster)
        else:
            assert n == 2 and (t, v) == (1, 0)
        offset += n
    assert offset == 8 and len(on_line) == 4
    for flags in product((False, True), repeat=len(clusters)):
        used = {i for flag, cluster in zip(flags, clusters) if flag for i in cluster}
        assert len(used-on_line) % 2 == 0
        assert len(used) != 4 or len(used & on_line) != 1
assert len(cases) == 4
assert 20 == 3+3+2+12 and 12+2 > 13
print("Verified all four single-axis cusp profiles and every complete-cluster line.")
