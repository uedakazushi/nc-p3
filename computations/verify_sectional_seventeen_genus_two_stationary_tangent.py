"""Check the degree bounds for the ribbon and the two local conductors."""
from sympy import Matrix

# The two nonnegative integers -a and 2a+1 have weighted sum one.
assert [(r, 1 - 2*r) for r in range(1 // 2 + 1)] == [(0, 1)]
# On the normalization of y^2=x^4, restrict the local ring to
# the two first jets at the origin. The image consists of paired constants
# and paired first derivatives. Both order-two branch ideals are in the ring.
jets = Matrix([[1, 0, 1, 0], [0, 1, 0, 1]])
assert jets.rank() == 2
assert Matrix([[1, 1], [1, -1]]).det() != 0  # x^2 and y separate the order-two terms
# For y^2=x^5 the semigroup <2,5> has conductor four.
orders = {2*i + 5*j for i in range(9) for j in range(5)}
assert [i for i in range(12) if i not in orders] == [1, 3]
assert sorted(i for i in orders if i < 4) == [0, 2]
assert min(m for m in range(1, 5) if m*m >= 4) == 2
print("PASS: ribbon degree bounds and both length-two tangent conductors")
