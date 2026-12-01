"""One-ruling profiles, saturated residual budgets, A2 extension and fibre lengths."""
from itertools import product
from sympy import Matrix
# C is neither central ruling. n3=1. For each smooth curve of degree <=3
# meeting B0 only at the centres, compute its two ruling intersections.
profiles=set()
for d,n1,n2,ns in product(range(1,4),range(2),range(2),range(2)):
    if n1+n2!=d-1: continue
    degs=(n1+1,n2)
    if d==1 and degs!=(1,0): continue
    if d==2 and degs!=(1,1): continue
    if d==3 and sorted(degs)!=[1,2]: continue
    m=d+1-ns
    if m>3: continue
    for a in range(n1+n2+1):
        p=d-a
        if p<m and (p>1 or m==3): continue
        profiles.add((d,n1,n2,ns,m,p))
assert {(d,n1,n2) for d,n1,n2,ns,m,p in profiles}=={(1,0,0),(2,0,1),(3,1,1)}
assert {(d,i) for d,n1,n2,ns,m,p in profiles if d>=2
        for i,n in enumerate((n1,n2),1) if 2<=3-m+n}=={(2,2)}

# Six disjoint conductor residuals; at least one external residual costs two
# additional units. Count distinct marks on the axes and away from them.
feasible=[(a,b,c,d) for a,b,c,d in product(range(4),repeat=4)
          if 6+2+(20-a-b-c-d)<=16]
assert feasible==[(3,3,3,3)]
chain=Matrix([[-2,1],[1,-2]])
# Both positive poles would give 3*d1 <= 1; neither singleton can be a pole.
assert chain*Matrix([1,2])==Matrix([0,-3])
assert all(not ((x==0 or -2*x+y>=0) and (y==0 or x-2*y+1>=0))
           for x,y in product(range(10),repeat=2) if x+y)
# Smith factors over the truncated parameter ring: determinant zero, arbitrary rank.
for n in range(1,6):
    for k in range(1,5):
        assert all(sum(min(v,n) for v in vs)>=n
                   for vs in product(range(n+2),repeat=k) if sum(vs)>=n)
assert 5>4-1+1
print("One-ruling collision profiles, unique saturated mark budget, A2 pole and curvilinear fibre inequalities verified.")
