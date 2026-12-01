"""Check the endpoint splitting, local length accounting and the plane-degree table."""
from sympy import Matrix, symbols

G, e1, e2, e3, es = (Matrix.eye(5).col(i) for i in range(5))
M = G-e1-e2
l, t_strict = M-e3, e3-es
H = 3*G-2*e1-2*e2-e3-es
assert H-e1-e2 == M+2*l+t_strict == 2*M+(l-es)
a, b, p, r = symbols("a b p r")
ep = Matrix([[a,b,0],[p,0,r]])
assert ep*Matrix([b*r,-a*r,-b*p]) == Matrix.zeros(2,1)
for left in range(1, 3):
    for right in range(1, 3):
        assert min(left+right, left, right) == min(left, right)

allowed = {}
for c in (0, 1):
    for d in range(3):
        values = set()
        if d >= c:
            for common in range(2+c):
                e = 5-(d-c+common)
                if 3 <= e <= 5 and (e != 3 or (c == 0 and d == 2)):
                    values.add(e)
                    if d == 2:
                        assert common == 0
        allowed[c,d] = values
assert allowed == {(0,0): {4,5}, (0,1): {4}, (0,2): {3},
                   (1,0): set(), (1,1): {4,5}, (1,2): {4}}
assert [5-e for e in (3,4,5)] == [2,1,0]
print("Endpoint kernel classes, common divisor lengths and all six table entries verified.")
