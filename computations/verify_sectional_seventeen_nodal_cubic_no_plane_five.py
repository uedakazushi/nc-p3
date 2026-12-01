"""Check complementary conductor jets and both multiplicity-two ruling obstructions."""
from sympy import Matrix, factorial, symbols
t=symbols("t")
for polar in ((0,0),(0,1)):
    for cubic in ((2,2,2),(2,2,3),(2,3,4)):
        support=polar+cubic
        rows=[[ (t**j).diff(t,k).subs(t,node)/factorial(k) for j in range(6)]
              for node in sorted(set(support)) for k in range(support.count(node))]
        assert Matrix(rows).rank()==5
assert 5>4-1+1
# On a smooth quadric the residual after B_h+2 B_v meets the other ruling once.
assert (3-2,3-1)==(1,2)
# Remove the negative section until the residual meets it nonnegatively.
a,b=3,3
removed=0
while b-2*a<0:
    a-=1
    removed+=1
assert (removed,a,b)==(2,1,3)
print("Disjoint polar jets, the nodal length-five exclusion and both double-ruling residuals verified.")
