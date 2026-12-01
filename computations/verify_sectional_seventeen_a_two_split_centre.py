"""Enumerate both conductor root blocks and check the infinitely near quartic model."""
from itertools import combinations
from sympy import Matrix, diag

def pairing(r,s):
    return r[0]*s[0]-sum(a*b for a,b in zip(r[1:],s[1:]))
roots=[]
for i,j in combinations(range(6),2):
    a=[0]*7
    a[i+1],a[j+1]=1,-1
    roots.append(tuple(a))
for sub in combinations(range(6),3):
    roots.append((1,)+tuple(-int(i in sub) for i in range(6)))
roots.append((2,)+(-1,)*6)
roots += [tuple(-v for v in a) for a in roots]
J=(4,-2,-1,-1,-1,0,0)
M=(1,-1,0,0,0,0,0)
tag={a:(pairing(J,a),pairing(M,a)) for a in roots}
parts=[(a,) for a in roots if tag[a][0] in (2,3) and tag[a][1]>=0]
for a,b in combinations(roots,2):
    if pairing(a,b)==1 and min(tag[a][1],tag[b][1])>=0 and sorted([tag[a][0],tag[b][0]]) in ([0,2],[1,1],[1,2]):
        parts.append((a,b))
found={0:set(),1:set()}
for pair in parts:
    if [tag[a][0] for a in pair]!=[1,1]:
        continue
    degree=sum(tag[a][1] for a in pair)
    for other in parts:
        if not all(pairing(a,b)==0 for a in pair for b in other):
            continue
        found[degree].add(tuple(sorted(tag[b] for b in other)))
        if degree==0:
            assert not any(tag[a] in ((0,1),(1,1)) and all(pairing(a,b)==0 for b in pair+other) for a in roots)
assert found=={0:{((2,1),),((0,0),(2,1))},1:{((2,1),),((3,1),),((1,0),(2,1))}}
# Gram matrix for M,E,F,T after excluding a common reverse centre.
gram=Matrix([[0,1,0,1],[1,-2,1,0],[0,1,-1,0],[1,0,0,-1]])
m,e,f,t=(Matrix.eye(4).col(i) for i in range(4))
G=m+e+f+t
P=2*m+e+t
assert (G.T*gram*G)[0]==2 and list(G.T*gram)[1:]==[0,0,0]
assert 2*G-P==e+2*f+t and 2*m+e+f+t-P==f
print("All split A2 conductor pairs, possible extra roots, and the infinitely near quadric classes verified.")
