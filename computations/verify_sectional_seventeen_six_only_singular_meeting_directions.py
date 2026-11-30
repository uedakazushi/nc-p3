"""Check all smooth-direction center profiles and the inverse conic basis."""
from itertools import combinations

H = (0,2,2,2,1,1,1,1,1)
for u,v in combinations(range(4,9),2):
    base={3,u,v}
    for n in range(6):
        for extra in combinations(sorted(set(range(1,9))-base),n):
            all_centers=base.union(extra)
            degree=6-sum(H[i] for i in extra)
            s=len(all_centers & {1,2})
            b=len(all_centers & {7,8})
            if b > 2-s or degree+b+2*s < 7:
                continue
            assert not (0 <= degree <= 3)
    # Inverse base divisors are the three joins of the original base centers.
    inverse=[]
    for i,j in combinations(sorted(base),2):
        inverse.append((1,*(int(k==i or k==j) for k in range(1,9))))
    D=(2,*(int(k in base) for k in range(1,9)))
    assert tuple(2*a-sum(row[k] for row in inverse) for k,a in enumerate(D)) == (1,0,0,0,0,0,0,0,0)
print("PASS: no smooth meeting-direction profile and the three inverse conic centers")
