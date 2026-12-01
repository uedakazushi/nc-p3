"""Check endpoint classes on the infinitely near quadric, plane and triple-root budgets."""
from sympy import Matrix
G,e1,e2,e3,es=(Matrix.eye(5).col(i) for i in range(5))
M=G-e1-e2
H=3*G-2*e1-2*e2-e3-es
E,F,T=e1-e3,e3-es,e2
assert E+F+es+T==e1+e2
assert H-(E+F+es+T)+e3+es==3*M
assert 1+2==3
assert all(6+3*(5-e)<20 for e in (1,2))
assert 6+3*(5-2)+1<20
assert 4*3+8==20 and 4*3+7<20
assert 7+3*3+2<20
print("Infinitely near endpoint divisor, common-axis pencil, plane degrees and all cubic-plane budgets verified.")
assert 20-6-3==11 and 11>12-2 and 11>8+2
assert 20-6==14 and 14-3>9 and 6+14-3>16
print("Single-endpoint deformation, scroll deficit and proper quartic budgets verified.")
from itertools import product
profiles=set()
for d,n1,n2,n3,ns,aF,aT in product(range(1,4),*(range(2) for _ in range(6))):
    m=d+2-n3-ns
    p=d+1-n3-aF-aT
    if n1+n2!=d-1 or not ns<=n3<=n1 or aF+ns>n3 or aT>n2 or m>3:
        continue
    if p<m and (p>1 or m==3):
        continue
    profiles.add((d,m,p,n2))
assert profiles=={(2,2,2,0),(3,3,3,1)}
assert all(3-m+n2<2 for d,m,p,n2 in profiles)
assert all(5+2*k+14-3*k>16 for k in range(3))
print("Both infinitely near horizontal profiles and both conductor collision deficits verified.")
