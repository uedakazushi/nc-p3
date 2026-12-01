"""The moving conics have intersection zero with the tangent in the last concurrency case."""

moving = (2, (0,1,0,0,0,0,1,1))
tangent = (1, (0,0,0,0,0,0,1,1))
assert moving[0]*tangent[0] - sum(a*b for a,b in zip(moving[1],tangent[1])) == 0

# A binary conic already vanishing to order two at the prescribed tangent pair
# cannot also pass a distinct point of the tangent line without containing it.
from sympy import Matrix, symbols
a,b = symbols("a b")
conditions = Matrix([[1,a,a*a],[0,1,2*a],[1,b,b*b]])
assert (conditions.det()-(a-b)**2).expand() == 0
print('Zero intersection and independence of the third restriction on the tangent verified.')
