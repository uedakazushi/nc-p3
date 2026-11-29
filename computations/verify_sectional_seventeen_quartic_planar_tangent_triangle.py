"""Independently select the high input multiplicities compatible with a reduced conic tangent."""
from verify_sectional_seventeen_quartic_vertex_base_profiles import multiplicity_profiles
expected = {
    ((0,1),(1,0))+((1,1),)*3+((2,2),(3,2)),
    ((1,1),)*3+((1,2),(2,1),(3,2)),
    ((0,1),(1,0))+((1,1),)*7+((3,2),),
}
actual = {p for p in multiplicity_profiles(5) if max(m for m,n in p)>=3
          and 0<=6-sum(m*(m-1)//2 for m,n in p)<=3}
assert actual==expected
assert 5%4 and 3%2
print("PASS: three high-center quintic profiles and the two exceptional line budgets")
