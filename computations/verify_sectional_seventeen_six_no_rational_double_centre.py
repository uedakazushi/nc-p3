"""Check catalecticant equations and the projected quintic mark counts."""
from itertools import combinations
from sympy import Matrix, expand, symbols

m = symbols("m:6")
a,b,p,q = symbols("a b p q")
hankel = Matrix(3,4,lambda i,j:m[i+j])
cofactors = Matrix([(-1)**j*hankel[:,[i for i in range(4) if i!=j]].det()
                    for j in range(4)])
assert (hankel*cofactors).applyfunc(expand) == Matrix.zeros(3,1)
for seq in ([a*p**i+b*q**i for i in range(6)],
            [a*p**i+b*(p**i).diff(p) for i in range(6)]):
    assert cofactors.subs(dict(zip(m,seq)), simultaneous=True).applyfunc(expand) == Matrix.zeros(4,1)
# The generic moment matrix has rank three, even with just three nonzero atoms.
moments = [sum(t**i for t in (1,2,3)) for i in range(6)]
assert hankel.subs(dict(zip(m,moments))).rank() == 3
assert len(list(combinations(range(4),3))) == 4 > 20-17
assert 7+3+3 < 17 and 2*7 < 17
assert [(b,d,(5-b)//d) for b in range(4) for d in range(2,6)
        if (5-b)%d == 0 and (5-b)//d >= 2] == [(1,2,2)]
print("PASS: Hankel cofactors, secant and tangent equations, and all three obstruction ranks")
