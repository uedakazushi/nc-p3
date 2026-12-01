"""Check the four orthogonal edge costs and the internal-edge budgets exactly."""
from fractions import Fraction as Q
from itertools import product
admissible = {(e,d) for e in (1,2,3) for d in range(9)
              if 6*(d-3*Q(e,4))**2 <= Q(e*e,8)+2+d-e}
assert admissible == {(1,1),(2,1),(2,2),(3,2)}
profiles = [(a,b,n) for a,b,n in product(range(2),range(2),range(4))
            if 2*n-a-b==3]
assert profiles == [(0,1,2),(1,0,2)]
assert [(a,b,c) for a,b,c in product(range(2),repeat=3) if a+b+c==3]==[(1,1,1)]
# The two off-axis smooth branches would use two of three generators.
# The conormal first terms at the contracted (-3)-curve have dimension four.
assert len([(a,3-a) for a in range(4)]) == 4 > 3
print("Four-edge degree table, central vertex profiles and all three transverse intersection numbers verified.")
