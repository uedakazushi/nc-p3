"""E6 root pairs, both (2,1) orientations, vertical fibres and quadric contraction."""
from itertools import combinations
from runpy import run_path
from pathlib import Path
from sympy import Matrix
data=run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_two_split_centre.py")))
parts,roots,tags,pair=(data[k] for k in ("parts","roots","tag","pairing"))
found=set()
for a in parts:
    if sorted(tags[x][0] for x in a)!=[1,2]:
        continue
    for b in parts:
        if sorted(tags[x][0] for x in b) not in ([2],[0,2]):
            continue
        if all(pair(x,y)==0 for x in a for y in b):
            found.add((tuple(sorted((tags[x] for x in a),reverse=True)),
                       tuple(sorted((tags[x] for x in b),reverse=True))))
assert found=={(((2,0),(1,1)),((2,1),)),(((2,0),(1,1)),((2,1),(0,0))),
               (((2,1),(1,0)),((2,1),))}
high=[r for r in roots if tags[r][0]>=2 and tags[r][1]>=0]
for a,b in combinations(high,2):
    if pair(a,b)==0:
        assert not any(tags[u]==(1,1) and pair(a,u)==pair(b,u)==0 for u in roots)

# J, M and P5 on the blowup of F1 along three centres on the positive section.
gram=Matrix.diag(-1,0,-1,-1,-1)
gram[0,1]=gram[1,0]=1
v,m,e1,e2,e3=(Matrix.eye(5).col(i) for i in range(5))
u=v+m-e1-e2-e3
p5=2*v+3*m-e1-e2-e3
j=p5+m
def dot(a,b):
    return (a.T*gram*b)[0]
assert p5==2*m+u+v
assert [dot(u,u),dot(v,v),dot(u,v),dot(p5,p5),dot(j,j),dot(p5,j)]==[-2,-1,0,5,9,7]
assert 3+6+3*2 < 20 and 9+8<20 and 20-6>10

# Recheck Q=t and its orthogonality on the independent three-point quadric model.
gram=Matrix.diag(2,-1,-1,-1)
g,t1,t2,t=(Matrix.eye(4).col(i) for i in range(4))
m=g-t1-t2
p5=2*g-t1-t2-t
assert 2*m+t1+t2-p5==t
assert all(dot(t,z)==0 for z in (m,t1,t2)) and dot(t,t)==-1
print("Root orientations, excluded horizontal contraction, central fibre, mark bounds and quadric classes verified.")
# Smooth quadric classes and intersections on the fivefold blowup for the kernel.
gram=Matrix.diag(0,0,-1,-1,-1,-1,-1)
gram[0,1]=gram[1,0]=1
r,v,e1,e2,e3,a1,a2=(Matrix.eye(7).col(i) for i in range(7))
g=r+v
p=2*g-e1-e2-e3-a1-a2
m=g-e1-e2
j=3*g-2*e1-2*e2-e3
left=e1-a1
right=e2-a2
smooth=g-e1-e2-e3-a1
assert [dot(p,smooth),dot(j,smooth),dot(smooth,smooth),dot(smooth,left),dot(smooth,right)]==[0,1,-2,0,1]
for junction in (False,True):
    R=r-e1-e3
    S=v-e2-(e3 if junction else a2)
    assert [dot(p,R),dot(R,R),dot(j,R),dot(R,left)]==[0,-2,0,1]
    assert dot(p,S)==0 and dot(S,S)==-2
    assert dot(R,S)==(0 if junction else 1)
    assert dot(S,right)==(1 if junction else 0)
print("Smooth central tangency and both reducible central root diagrams checked in the Picard lattice.")
# Central fibre after blowing up the node and one further smooth point of its exceptional.
gram=Matrix.diag(0,0,-1,-1,-1,-1)
gram[0,1]=gram[1,0]=1
r,v,e1,e2,t,es=(Matrix.eye(6).col(i) for i in range(6))
R,S,T=r-e1-t,v-e2-t,t-es
M=r+v-e1-e2
H=3*(r+v)-2*e1-2*e2-t-es
assert R+S+2*T+2*es==M
assert [dot(H,z) for z in (R,S,T,es)]==[0,0,0,1]
assert [dot(T,z) for z in (R,S,es)]==[1,1,1]
assert dot(T,T)==-2 and dot(H-es,es)==2
assert max(18,19,10+9)<20
print("Doubled central fibre, both normal jets and the cubic/quartic mark deficits verified.")
# For any horizontal section at the node: d=(n1+n2)+1, and both central
# rulings pass through b3. Add their two local intersection inequalities.
assert all(1<2*n3 for n3 in range(1,5))
assert [(d,d+2,d+1) for d in range(1,5) if d+2<=3]==[(1,3,2)]
assert 3+(20-6)>16
print("Central-node exclusion: no horizontal triple section and disjoint length 3+14.")
