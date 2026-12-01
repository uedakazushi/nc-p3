"""Check the two special fibres, horizontal triple-cover profiles and mark deficits."""
from itertools import product
from sympy import Matrix, eye

# F1 and total exceptional classes over alpha (e1,e2), beta (e3), and s.
G=Matrix.diag(-1,0,-1,-1,-1,-1)
G[0,1]=G[1,0]=1
T,f,e1,e2,e3,es=(eye(6).col(i) for i in range(6))
H=2*T+4*f-e1-e2-e3-es
P5=2*T+3*f-e1-e2-e3
def dot(a,b):
    return (a.T*G*b)[0]
assert dot(H,H)==8 and dot(H,P5-es)==6 and dot(H,T)==2
assert H-2*T==4*f-e1-e2-e3-es
E0=f-e1-e2
assert E0+e1+e2==f
assert [dot(H,z) for z in (E0,e1,e2)]==[0,1,1]
for left,right,middle in ((E0,e1-e2,e2),(f-e3-es,e3-es,es)):
    assert left+right+2*middle==f
    assert [dot(H,z) for z in (left,right,middle)]==[0,0,1]
    assert dot(left,right)==0 and dot(left,middle)==dot(right,middle)==1
    assert dot(H-middle,middle)==2

profiles=set()
# m>=2d for every d; this bounds d by one when m<=3.
for d,na,nb in product(range(1,3),range(2),range(2)):
    C=T+d*f-na*e1-nb*e3
    m=dot(H,C)
    assert m==2*d+2-na-nb and m>=2*d
    if m<=3:
        assert d==1 and dot(C,T)==0 and dot(P5,C)==m-1
        profiles.add((m,na,nb))
assert profiles=={(3,1,0),(3,0,1),(2,1,1)}
C=T+f-e1-e3
assert [dot(C,z) for z in (E0,e1,e2)]==[0,1,0]
assert [3+12+2,3+9+3+2,3+6+2+8]==[17,17,19]
assert 20-3-3-2>12-2 and 20-3-2+3>16
print("Both special-fibre geometries, all horizontal profiles and the five plane-degree exclusions verified.")
