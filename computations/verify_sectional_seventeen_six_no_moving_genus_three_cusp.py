"""Enumerate the vertical line pairs in the five-original, three-additional center model."""
from collections import Counter
from itertools import combinations, product


def chain_profiles(old, new, prefix=()):
    if old == new == 0:
        yield prefix
        return
    for a in range(old+1):
        for b in range(new+1):
            pair = (a,b)
            if pair == (0,0) or (prefix and pair < prefix[-1]):
                continue
            yield from chain_profiles(old-a,new-b,prefix+(pair,))


def center_lines(profile, root):
    sizes = [sum(pair) for pair in profile]
    for line in product(*(range(min(size,4)+1) for size in sizes)):
        if sum(line) != 4:
            continue
        original = tuple(min(count,pair[0]) for count,pair in zip(line,profile))
        if sum(original) >= 3 and original != root:
            continue
        yield line


def audit(split):
    counts = Counter()
    for profile in chain_profiles(5,3):
        counts["profiles"] += 1
        for h,(old,new) in enumerate(profile):
            if new or old < (1 if split else 2):
                continue
            choices = range(h+1,len(profile)) if split else (h,)
            for other in choices:
                if profile[other][1] or not profile[other][0]:
                    continue
                weights = tuple((g==h)+(g==other) for g in range(len(profile)))
                for i,(at_i,_) in enumerate(profile):
                    if not at_i:
                        continue
                    root = tuple(weights[g]+(g==i) for g in range(len(profile)))
                    if any(t>a for t,(a,b) in zip(root,profile)):
                        continue
                    counts["distinguished"] += 1
                    target = tuple(a-b-(g==i)+root[g] for g,(a,b) in enumerate(profile))
                    assert target[h] == old+weights[h]
                    for first, second in combinations(center_lines(profile,root),2):
                        if sum(min(a,b) for a,b in zip(first,second))>1:
                            continue
                        counts["pairs"] += 1
                        if first[h] < second[h]:
                            first,second = second,first
                        diff = first[h]-second[h]
                        if not diff:
                            continue
                        k,rem = divmod(target[h]-second[h],diff)
                        if rem or k<2:
                            continue
                        counts["at_h"] += 1
                        if all(k*a+(1-k)*b==v for a,b,v in zip(first,second,target)):
                            counts["solutions"] += 1
    return counts


if __name__ == "__main__":
    for split in (False,True):
        counts = audit(split)
        print("split" if split else "double", dict(counts))
        assert counts["solutions"] == 0 and counts["at_h"] > 0
    print("PASS: both exceptional-sheet cycles have empty vertical lattice for the conic pencil")
