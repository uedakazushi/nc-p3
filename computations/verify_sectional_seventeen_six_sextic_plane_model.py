"""Check all sextic multiplicity vectors, weighted conics and contracted lines."""
from itertools import combinations, combinations_with_replacement

vectors=[v for v in combinations_with_replacement(range(6),8)
         if sum(v)==14 and sum(m*m for m in v)==28 and any(m%2 for m in v)]
assert vectors == [(1,1,1,2,2,2,2,3)]
weights=vectors[0]
conics={v for v in combinations(weights,5) if sum(v)==11}
assert conics == {(2,2,2,2,3)}
lines={v for k in range(1,9) for v in combinations(weights,k)
       if sum(v)==6 and sum(m>=2 for m in v)<=2}
assert lines == {(1,2,3),(1,1,1,3),(1,1,2,2)}
for on_conic in (0,1):
    assert 2*(2-on_conic)+(1+2*on_conic)+1==6
print("PASS: eight-center sextic plane model, conic and line profiles and fixed contacts")
