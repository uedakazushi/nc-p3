"""Check the plane basis changes and the selection forced by the contracted line."""
from itertools import combinations

def cls(m=0, **entries):
    return (m,*(entries.get(f"e{i}",0) for i in range(1,9)))
def linear(*terms):
    return tuple(sum(k*c[i] for k,c in terms) for i in range(9))
M=cls(1)
J=cls(2,e1=-1,e2=-1,e3=-1)
A=cls(1,e1=-1,e2=-1)
V1=cls(1,e1=-1,e3=-1)
V2=cls(1,e2=-1,e3=-1)
exceptional={i:cls(**{f"e{i}":1}) for i in range(3,9)}
assert linear((2,J),(-1,A),(-1,V1),(-1,V2))==M
for u,v in combinations(range(4,9),2):
    assert linear((2,M),(-1,exceptional[3]),(-1,exceptional[u]),(-1,exceptional[v])) == linear(
        (3,J),(-2,A),(-1,V1),(-1,V2),(-1,exceptional[u]),(-1,exceptional[v]))
    if any(len(set(triple) & {1,2,u,v})<=1 for triple in combinations((1,2,4,5,6),3)):
        assert {u,v} & {7,8}
print("PASS: adjoint cubic and quadratic transformations and the late-center necessity")
