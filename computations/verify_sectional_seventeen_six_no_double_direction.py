"""Check the adjugate residue, dual isotropy and the transverse order identity."""
from sympy import Matrix, symbols, zeros, simplify

# Multiplication by epsilon on k[epsilon]/epsilon^2 + k, in a changed basis.
nil = Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]])
residue = Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
change = Matrix([[1, 2, 1], [0, 1, 3], [2, 0, 1]])
U = change.inv()*nil*change
B = (change.T*residue*change).inv()
assert U.T*B.inv() == B.inv()*U
assert U*B == B*U.T and U*U == zeros(3)
assert U*B*U.T == zeros(3)
r, e = symbols("r e")
C = r*B
assert C.adjugate()*U == U.T*C.adjugate()
# A moving kernel and a symmetric matrix vanishing at least to first order.
d = Matrix([0, 0, 1])
u = Matrix([e, 2*e, 1])
projection = Matrix([[1, 0, -e], [0, 1, -2*e]])
moving = e * projection.T * Matrix([[3, 1], [1, 2]]) * projection
assert moving*u == zeros(3, 1)
polar = (d.T*moving*d)[0]
assert simplify(polar-((d-u).T*moving*(d-u))[0]) == 0
assert polar.expand() == 15*e**3
print("PASS: self-adjoint residue, square-zero dual isotropy and third-order polar")

from itertools import combinations

def distinct_chord_pairs(points):
    pairs = set()
    for indices in combinations(range(4), 2):
        first = "".join(points[i] for i in indices)
        second = "".join(points[i] for i in range(4) if i not in indices)
        if first != second:
            pairs.add(tuple(sorted((first, second))))
    return pairs

assert distinct_chord_pairs("abcd") == {("ab", "cd"), ("ac", "bd"), ("ad", "bc")}
assert distinct_chord_pairs("aabc") == {("aa", "bc"), ("ab", "ac")}
assert distinct_chord_pairs("aabb") == {("aa", "bb")}
assert distinct_chord_pairs("aaab") == {("aa", "ab")}
assert not distinct_chord_pairs("aaaa")
print("PASS: all degree-four base partitions and their distinct chord pairs")
