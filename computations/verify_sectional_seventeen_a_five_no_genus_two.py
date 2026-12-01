"""Enumerate all unoriented A5 paths, including ends contracted to the quintic model."""
from pathlib import Path
from runpy import run_path

data = run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_two_split_centre.py")))
roots = data["roots"]
gram = [[data["pairing"](a,b) for b in roots] for a in roots]
tags = [data["tag"][r] for r in roots]
ids = range(len(roots))
neighbours = [[j for j in ids if gram[i][j]==1] for i in ids]

def chains(path):
    if len(path)==5:
        if path[0]<path[-1]:
            yield path
        return
    for j in neighbours[path[-1]]:
        if all(gram[i][j]==0 for i in path[:-1]):
            yield from chains(path+(j,))

def correction(contact):
    values = list(contact)
    result = 0
    while max(values)>0:
        i = next(i for i,m in enumerate(values) if m>0)
        result += values[i]-1
        values[i] -= 2
        for j in (i-1,i+1):
            if 0<=j<len(values):
                values[j] += 1
    return result

z,v,h,w,t,r = (0,0),(1,0),(1,1),(2,0),(2,1),(3,1)
count=0
concentrated, distributed, exceptional = set(),set(),set()
for start in ids:
    for path in chains((start,)):
        count += 1
        orth = [i for i in ids if all(gram[i][j]==0 for j in path)]
        assert len(orth)==2 and gram[orth[0]][orth[1]]==2
        row = tuple(tags[i] for i in path)
        if any(min(pair)<0 for pair in row):
            continue
        canon = min(row,row[::-1])
        contacts = [j for j,m in row]
        delta = correction(contacts)
        if 2<=delta<=3:
            concentrated.add(canon)
            for i in (1,2,3):
                if row[i]==t:
                    for j in (i-1,i+1):
                        # A zero class pushed to a point belongs to the span of the last two total exceptionals.
                        if not any(roots[path[j]][:5]):
                            exceptional.add((canon,j if row==canon else 4-j))
        for i in orth:
            if sum(contacts)>=2 and tags[i][0]>=2 and tags[i][1]>=0 and delta+correction([tags[i][0]])<=3:
                distributed.add((canon,tags[i]))
assert count==25920
assert concentrated=={(z,z,z,h,w),(z,z,z,t,z),(z,z,v,z,t),(z,v,z,h,v),(z,h,v,z,v),(v,z,z,v,h)}
assert distributed=={((z,z,z,t,z),w),((z,v,z,z,h),r),((v,z,z,v,h),t)}
assert exceptional=={((z,z,z,t,z),4)}
print("Verified 25920 A5 chains, six concentrated rows, three distributed rows and the unique inverse-end position.")
