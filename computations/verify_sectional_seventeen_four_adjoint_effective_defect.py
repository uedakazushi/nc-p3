"""Defect sign bounds and centre-chain balances in the genus-four window."""
from itertools import product

# x=-T^2 and d=K_S T=P0 T, with 2d^2 <= 3x <= 3d.
assert [(d,x) for d in range(1,3) for x in range(1,d+1) if 2*d*d<=3*x]==[(1,1)]
partitions=[(4,), (3,1), (2,2), (2,1,1), (1,1,1,1)]
for lengths in partitions:
    for o,size in enumerate(lengths):
        hits=[m-2*int(i==o) for i,m in enumerate(lengths)]
        assert sum(hits)==2
        if size==1:
            assert hits[o]<0
            continue
        assert all(0<=h<=m for h,m in zip(hits,lengths))
        for i,(m,k) in enumerate(zip(lengths,hits)):
            coef=0
            for h in range(1,m+1):
                coef+=2*int(i==o and h==1)-1+int(h<=k)
                assert coef>=0
            assert coef==0
assert 3-2*1==1 and 8-2*3==2
print("Negative-part inequality, all marked centre partitions and the positive residual input degree verified.")
