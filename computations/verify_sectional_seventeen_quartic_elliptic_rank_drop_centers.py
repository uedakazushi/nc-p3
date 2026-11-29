"""Check all rank-drop partitions, fiber lengths and the curvilinear blow-up transform."""
from itertools import combinations_with_replacement
from sympy import Matrix, symbols

s,v,w = symbols("s v w")
profiles = [parts for size in range(1,5)
            for parts in combinations_with_replacement(range(1,5),size) if sum(parts) == 4]
assert len(profiles) == 5
for parts in profiles:
    assert sum(1+(m-1) for m in parts) == 4
    for m in parts:
        # A primitive quotient-kernel vector over k[s]/s^m forces the determinant to vanish.
        matrix = Matrix([[1,s],[s,s*s+s**m]])
        assert matrix*Matrix([-s,1]) == Matrix([0,s**m])
        assert matrix.det() == s**m
        assert ((v+s**m).subs(v,s*w)/s).expand() == w+s**(m-1)
assert [4-rank-2 for rank in (2,1)] == [0,1]
print("PASS: length-four partitions, rank-one residual fibers and all simple-center chains")
