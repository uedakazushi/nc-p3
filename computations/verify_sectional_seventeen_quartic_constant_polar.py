"""Check unordered fiber coordinates, linear-pencil minors and the symmetric divided difference."""
from sympy import Matrix, eye, factor, symbols

a, b, c, d, e, f, s, t, u, v, h, j, k = symbols("a b c d e f s t u v h j k")
first = Matrix([[a, b], [b, c]])
second = Matrix([[d, e], [e, f]])
y = Matrix([s, t])
z = Matrix([u, v])
rows = Matrix([[a, b, c], [d, e, f]])
pair = Matrix([s*u, s*v+t*u, t*v])
evaluations = Matrix([(y.T*first*z)[0], (y.T*second*z)[0]])
assert (rows*pair-evaluations).applyfunc(factor).is_zero_matrix
point = rows.row(0).cross(rows.row(1)).T
assert (rows*point).applyfunc(factor).is_zero_matrix
net = Matrix([[s,t,0], [0,s,t]])
assert net.row(0).cross(net.row(1)) == Matrix([[t*t,-s*t,s*s]])
def pencil(w):
    return w*first+k*second+w*w*second+w*k*eye(2)
difference = ((pencil(h)-pencil(j))/(h-j)).applyfunc(factor)
assert difference.subs({h:0,j:0,k:0}) == first
print("PASS: unordered eigenpair, cofactor coordinates, primitive conic and divided-difference specialization")
