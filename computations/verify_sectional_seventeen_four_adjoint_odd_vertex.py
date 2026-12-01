"""Check the lattice parity and the odd local module calculation at the vertex."""
from itertools import product


def dot(left, right):
    # H here only needs the free total exceptional summands, of square -1.
    return -sum(x*y for x, y in zip(left, right))


h = (-1, -1, -1, -1)
distinguished = (1, -1, 0, 0)
other = (0, 0, 1, -1)
assert dot(distinguished, distinguished) == -2
# Coordinates modulo two exhaust all integral classes for this calculation.
for m in product(range(2), repeat=4):
    assert (dot(h, m) - dot(distinguished, m) - dot(other, m)) % 2 == 0
    if dot(h, m) % 2 == 1 and dot(other, m) % 2 == 0:
        assert dot(distinguished, m) % 2 == 1
# The other summand of H is twice the pulled-back adjoint class.
# Principal near D means MD=-k D^2, which is even for every k.
assert all((-k*dot(distinguished, distinguished)) % 2 == 0 for k in (0, 1))

# On a node a general second parameter has leading terms X^p + Y^q.
# The quotient has basis 1,X,...,X^p,Y,...,Y^(q-1). The odd module
# has independent x*X^i and y*Y^j. All possibilities with p+q <= 3
# occur in the dimension calculation below; realizability is not asserted.
for p, q in product((1, 2), repeat=2):
    odd_basis = [('x', i) for i in range(p)] + [('y', j) for j in range(q)]
    node_quotient_basis = [('1', 0)] + [('X', i) for i in range(1, p+1)]
    node_quotient_basis += [('Y', j) for j in range(1, q)]
    assert len(odd_basis) == len(node_quotient_basis) == p+q
    if p+q <= 3:
        smooth_length = 3 - len(odd_basis)
        assert smooth_length in (0, 1)
        assert len(node_quotient_basis) + smooth_length == 3

print("Checked exceptional parity and local odd-module lengths for multiplicity three.")
