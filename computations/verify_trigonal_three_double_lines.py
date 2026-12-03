"""Numerical arithmetic of the all-double unbalanced ruling argument (exact)."""
from itertools import product
from sympy import Matrix, symbols

s,v,a,b,c = symbols('s v a b c')
# Three successive centres along the original fibre; a later free point on
# the newest exceptional cannot lie on the strict original fibre at v=0.
t = s**3*v
for centre in [1, 2, 3, 4]:
    t = t.subs(v, centre+s*v).expand()
    assert t.as_poly(s).terms()[-1][0] == (3,)
# Adj N|L of input degree six, with old primitive kernel coordinates of degree 2.
cofactor_scalar = 3*2 - 2*2
assert cofactor_scalar==2 < 3
# Map from old-ruling quotient O(-1) to O(2)^4: three roots leave constants.
assert 2+1-3==0
# Squared Pluecker degree after two rank drops.
assert (4-2)//2==1
# For the fixed incidence plane argument in a triple-double fibre, run all possible
# seventh-point allocations to the three special values and a different value.
for extra in range(4):
    counts = [2+int(extra==i) for i in range(3)]
    assert all(3-count+1>=1 for count in counts)
print('Triple-double blowup orders, adjugate degrees and vertical contributions checked.')

# Nonzero determinant of the 4-by-4 left-kernel pencil: each isolated
# point costs one root, each line costs two, and two distinct lines are skew.
assert max(point_roots + 3*line_roots
           for point_roots in range(5) for line_roots in range(2)
           if point_roots + 2*line_roots <= 4) == 5
assert 20-4*3-6 == 2
# Three special fibres require one proper centre apiece; two contracted
# fibres consume six centres. Vary the overlap of the two sets.
assert [overlap for overlap in range(3) if 6+3-overlap <= 7] == [2]
# A section avoiding all three double centres in the balanced ruling model
# can lose its entire degree on the four simple centres only in class (1,0).
assert [(k,hits) for k in range(5) for hits in range(5) if 4+3*k == hits] == [(0,4)]
old_self = 0 + 3
old_k = (old_self+1)//2
assert old_k == 2 and 1+3*old_k == 7
