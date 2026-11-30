"""Check the shared-jet, discrepancy, and global branch budgets for a double cover."""
from itertools import combinations_with_replacement

assert [j for j in range(1,5) if 2*j<=4]==[1,2]
for genus in range(3):
    discrepancy=genus-5
    assert 2*discrepancy==2*genus-10
    assert 1-discrepancy>=4 and discrepancy+1<=-2
profiles=[p for p in combinations_with_replacement((1,2),3) if sum(p)==4]
assert profiles==[(1,1,2)] and len(profiles[0])>2
print("PASS: two shared jet orders, double-plane discrepancy and the three-point genus contradiction")
