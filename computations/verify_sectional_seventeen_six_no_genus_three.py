"""Audit the remaining split and integral nodal sheets for a plane conic pencil."""
from collections import Counter
from itertools import combinations, product

from verify_sectional_seventeen_six_no_moving_genus_three_cusp import chain_profiles


def audit(split):
    counts = Counter()
    for profile in chain_profiles(5,3):
        old,extra = zip(*profile)
        for i in range(len(profile)):
            if not old[i]:
                continue
            for h in (range(len(profile)) if split else (None,)):
                if h is not None and (not old[h] or extra[h]):
                    continue
                first = tuple((g==h)+(g==i) for g in range(len(profile)))
                if any(n>a for n,a in zip(first,old)):
                    continue
                for t in range(len(profile)):
                    if not extra[t] or old[t]!=first[t]:
                        continue
                    sheet = tuple(v+(g==t) for g,v in enumerate(first))
                    target = tuple(a-b-(g==i)-(g==t) for g,(a,b) in enumerate(profile))
                    assert target[t] == -extra[t]-1
                    counts["cases"] += 1
                    lines = []
                    for r in product(*(range(min(4,a+b)+1) for a,b in profile)):
                        if sum(r)!=4 or sum(min(u,v) for u,v in zip(r,sheet))>1:
                            continue
                        hits = sum(min(u,v) for u,v in zip(r,old))
                        if hits<=3:
                            lines.append((r,hits))
                    for (r,nr),(s,ns) in combinations(lines,2):
                        if min(nr,ns)==3 or sum(min(u,v) for u,v in zip(r,s))>1:
                            continue
                        counts["pairs"] += 1
                        k,rem = divmod(target[t],r[t]-s[t]) if r[t]!=s[t] else (0,1)
                        if rem or not k:
                            continue
                        counts["at_t"] += 1
                        if all(k*(u-v)==n for u,v,n in zip(r,s,target)):
                            counts["solutions"] += 1
    return counts


if __name__=="__main__":
    for split in (False,True):
        counts=audit(split)
        print("split" if split else "integral",dict(counts))
        assert counts["solutions"]==0 and counts["at_t"]>0
    print("PASS: positive nodal sheets in both conic-pencil profiles cannot give the vertical class")
