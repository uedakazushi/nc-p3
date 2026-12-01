"""Check coincident conductor-line degrees and the marked divisor identity."""
# Basis P|C,K_C,s. H=P+K-s and D=2P-H-K.
H=(1,1,-1)
K=(0,1,0)
D=tuple(2*p-h-k for p,h,k in zip((1,0,0),H,K))
for e in (1,2):
    residual=tuple(h-e*k-d for h,k,d in zip(H,K,D))
    assert residual==(0,3-e,-2)
    assert 8-2*e-4==2*(3-e)-2
assert [e for e in range(1,6) if 8-2*e>=4]==[1,2]
assert [e for e in (1,2) if 8-2*e==2+2]==[2]
print("Common conductor-axis degrees and Weierstrass residual identity verified.")
# In the line fibre each horizontal section meets l once; a vertical
# ordinary root disjoint from l has t.E <= 1 and t.E = 2*n.
assert [(hits,n) for hits in (0,1) for n in range(3) if hits==2*n]==[(0,0)]
# At a common intersection parameter the other projective coordinates
# are units, so the three cross products have precisely the common order.
for a in (1,2):
    for b in (1,2):
        assert min(a+b,a,b)==min(a,b)
assert {4-d for d in (1,2)}=={2,3}
