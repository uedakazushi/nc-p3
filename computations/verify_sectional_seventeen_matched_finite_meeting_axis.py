"""A finite axis meeting the conductor: pencil rows, matched flags and Euler numbers."""
from itertools import combinations_with_replacement, permutations


def profiles(t_left, eps_left, first=(0, 0)):
    if not (t_left or eps_left):
        yield ()
    for t in range(t_left+1):
        for eps in range(eps_left+1):
            p = t, eps
            if p == (0, 0) or p < first:
                continue
            for tail in profiles(t_left-t, eps_left-eps, p):
                yield (p,) + tail


rows = []
for b in (0, 1):
    for degree in range(5):
        for m in combinations_with_replacement(range(5), 8):
            if sum(m) == 4*degree-5 and sum(e*e for e in m) == degree**2-b:
                rows.append((b, degree, m))
assert rows == [(0, 3, (0,0,1,1,1,1,1,2)), (1, 2, (0,0,0,0,0,1,1,1))]
supported = set()
for b, degree, m_unordered in rows:
    assignments = set(permutations(m_unordered))
    a = 4 - degree
    self_g, k_g = b-2, a-3
    p_g = 5-b + (self_g+k_g)//2
    assert p_g == 3
    for profile in profiles(3, 2):
        centres = [(site, i, 'old' if i<t else 'flag' if i<t+eps else 'new')
                   for site, (t, eps) in enumerate(profile) for i in range(2*t+eps)]
        for m in assignments:
            if any(centres[i][0] == centres[i-1][0] and m[i] > m[i-1]
                   for i in range(1, 8)):
                continue
            pg = 3*a-sum(1-mi for mi, (_, _, label) in zip(m, centres) if label != 'new')
            if pg != p_g:
                continue
            zg = a-sum(1-mi for mi, (_, _, label) in zip(m, centres) if label == 'flag')
            zeros = [(site,i,label) for mi, (site,i,label) in zip(m, centres) if mi == 0]
            if b == 0:
                if zg != 2:
                    continue
                site, i, label = centres[m.index(2)]
                assert i == 0 and label == 'flag' and profile[site][0] == 0
                assert [label for _,_,label in zeros] == ['old','new']
                assert zeros[0][0] == zeros[1][0] and profile[zeros[0][0]] == (1,0)
            else:
                labels = [label for _,_,label in zeros]
                assert len(zeros) == 5 and labels.count('new') == 2
                assert labels.count('flag') == 2-zg and 1 <= 2-zg <= 2
            supported.add(b)
assert supported == {0, 1}
print("Finite meeting-axis pencils, incidence multiplicities and Euler numbers verified.")
