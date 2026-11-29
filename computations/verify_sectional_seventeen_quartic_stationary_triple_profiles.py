"""Enumerate all simultaneous kernel and input multiplicities on the plane model."""
from collections import Counter
from itertools import combinations_with_replacement, product

def square_partitions(left, lower=1):
    if left==0:
        yield ()
    for n in range(lower,4):
        if n*n<=left:
            for rest in square_partitions(left-n*n,n):
                yield (n,)+rest

profiles=set()
for ns in square_partitions(12):
    groups=Counter(ns)
    options=[combinations_with_replacement(range(6),count) for count in groups.values()]
    for entries in product(*options):
        ms=sum(entries,())
        if sum(m*m for m in ms)!=28 or sum(n*m for n,m in zip(ns,ms))!=17:
            continue
        if sum(ms) not in range(8,17,2):
            continue
        profiles.add((tuple(groups),entries,(sum(ms)-8)//2))
assert profiles=={
    ((1,2),((0,1,1,1),(3,4)),1),
    ((1,2),((1,1,2,3),(2,3)),2),
    ((1,2),((0,1,1,1,2,2,2,2),(3,)),3),
    ((1,2),((1,1,1,1,1,1,2,3),(3,)),3),
}
print("PASS: all five square partitions of 12 give exactly four simultaneous plane profiles")
assert all(1 not in ms[1] for ns,ms,g in profiles)
