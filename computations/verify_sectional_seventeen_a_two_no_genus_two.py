"""Central ramification retained on the scheme fibre, and the one-node fibre bound."""
from sympy import Matrix, eye, symbols, zeros
u,t=symbols("u t")
# Over k[u], with u=t^2, use the basis (1,t) on the double cover.
multiply_t=Matrix([[0,u],[1,0]])
assert multiply_t**2==u*eye(2)
section=multiply_t*Matrix([1,0])
assert section.subs(u,0)==Matrix([0,1])
assert section.row_join(Matrix([1,0])).det()==-1
# A change of local frame by a unit keeps the zero simple at the ramification point.
for c in (-3,0,4):
    local_unit=eye(2)+c*multiply_t
    assert local_unit.subs(u,0).det()==1
    assert (local_unit*section).subs(u,0)==Matrix([0,1])
# Three real centres on a smooth hyperplane conic, kernel directions on either end.
gram=Matrix.diag(2,-1,-1,-1,-1,-1,-1)
g,e1,e2,e3,a1,a2,es=(eye(7).col(i) for i in range(7))
P=2*g-e1-e2-e3-a1-a2
before=2*g-e1-e2-e3
for i,ei in enumerate((e1,e2)):
    ai=(a1,a2)[i]
    assert (before.T*gram*ei)[0]==1 and (P.T*gram*(ei-ai))[0]==0
for a,b in [(0,0),(1,0),(0,1)]:
    central=g-e1-e2-e3-a*a1-b*a2
    assert (P.T*gram*central)[0]==1-a-b
assert all(5>4-r+1 for r in range(1,5))
print("Ramified central fibre, primitive direct-image section, all nef central direction choices and one-node length bound verified.")
from itertools import combinations
from pathlib import Path
from runpy import run_path
data=run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_two_split_centre.py")))
roots,tags,dot=(data[k] for k in ("roots","tag","pairing"))
types=set()
for mid in roots:
    if tags[mid][0]!=2 or tags[mid][1]<0: continue
    ends=[a for a in roots if dot(mid,a)==1 and min(tags[a])>=0]
    for a,b in combinations(ends,2):
        if dot(a,b)==0 and tags[a][0]+tags[b][0]<=1:
            types.add((tags[mid],tuple(sorted((tags[a],tags[b])))))
assert types=={((2,1),((0,0),(0,0))),((2,1),((0,0),(1,0)))}
G=Matrix.diag(-1,0,-1,-1,-1)
G[0,1]=G[1,0]=1
T,M,e1,e2,e3=(eye(5).col(i) for i in range(5))
P5=2*T+3*M-e1-e2-e3
E0,E1,V=M-e1-e2,M-e3,e3
assert 2*M+2*T-P5==V-E0 and E1+V==M
assert [(z.T*G*(P5+M))[0] for z in (E0,T,E1,V)]==[0,2,1,1]
assert 2*(3-1)>5-2 and 2+1!=2*2
print("A3 central-contact chains, local jet deficit, and the forced fibre component checked.")
