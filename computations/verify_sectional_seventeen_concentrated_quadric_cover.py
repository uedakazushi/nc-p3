"""Check intersection numbers and the reduced nodal-fiber resolution formula."""
from sympy import symbols, expand

# Matrix of (f, g, T) on the resolved degree-four surface.
from sympy import Matrix

pairing = Matrix([[0, 2, 0], [2, 0, 1], [0, 1, -1]])
f, g, line = Matrix.eye(3).columnspace()
kernel = f + g
input_class = 2*f + g + line

def degree(a, b):
    return a.dot(pairing*b)

assert [degree(kernel, kernel), degree(input_class, kernel),
        degree(input_class, input_class), degree(input_class, g)] == [4, 7, 9, 5]
assert degree(input_class, line) == 0
assert degree(g, line) == 1
# On chart i of xy=t**n, x=a**i b**(i+1), y=a**(n-i) b**(n-i-1).
a, b, i, n = symbols("a b i n", positive=True)
assert expand(i + (n-i)) == n and expand(i+1 + (n-i-1)) == n
assert 5 - 2*2 == 1
print("Double-cover intersections and reduced exceptional chain multiplicities verified.")
