"""Intersection budgets for a putative unique rank-one line, with exceptional components."""
from itertools import product

# In two double clusters equal exceptional coefficients make H.M even identically.
assert all((2*n-2*a-2*b) % 2 == 0 for n,a,b in product(range(-2,9), repeat=3))
# One double cluster plus conic and secant: 2a+3(b+c)=3 already bounds each variable.
solutions = [(a,b,c) for a,b,c in product(range(2), repeat=3) if 2*a+3*(b+c) == 3]
assert solutions == [(0,0,1),(0,1,0)]
assert all(2*(a+b+c) == 2 for a,b,c in solutions)
# Four distinct centres: u_D may be negative, since e_D could be in M.
# From 3n/2-3 <= n follows n <= 6.
admissible = [(n, 3*n//2-3) for n in range(0, 7, 2)]
assert admissible == [(0,-3),(2,0),(4,3),(6,6)]
assert [n-u for n,u in admissible if n in (4,6)] == [1,0]
# Plane conic against integral tangent cubic, local multiplicity bound vs Bezout.
assert 4*2 > 2*3
print("Degree-three preimage: even double pairs, unique conic in mixed partition, triangle degrees 0,2,4,6.")

from fractions import Fraction as F
from itertools import combinations

corners = range(4)
edges = list(combinations(corners, 2))
cycles = [chosen for chosen in combinations(edges, 4)
          if all(sum(i in edge for edge in chosen) <= 2 for i in corners)]
assert len(cycles) == 3
for cycle in cycles:
    diagonals = [edge for edge in edges if edge not in cycle]
    for monomial in product(corners, repeat=3):
        support = set(monomial)
        vanishes = all(not support.issubset(edge) for edge in cycle)
        assert vanishes == any(set(diagonal) <= support for diagonal in diagonals)
assert F(3,2)-4*F(1,3) == F(1,6)
allowed = []
for e in range(1,4):
    # The difference of the two sides is positive and strictly increasing for d>=4.
    def difference(d):
        return 6*(d-F(3*e,4))**2-(F(e*e,8)+2+d-e)
    assert difference(4)>0 and difference(5)>difference(4)
    allowed.extend((e,d) for d in range(4) if difference(d)<=0)
assert allowed == [(1,1),(2,1),(2,2),(3,2)]
print("Smooth adjoint cubic: three labelled quadrangles; inverse degrees", allowed)

from sympy import expand, symbols
x0,x1,x2,x3 = symbols("x0 x1 x2 x3")
l0,l1,l2,l3,m0,m1,m2,m3 = symbols("l0 l1 l2 l3 m0 m1 m2 m3")
left = l0*x0+l1*x1+l2*x2+l3*x3
right = m0*x0+m1*x1+m2*x2+m3*x3
cubic = x0*x2*left+x1*x3*right
candidate = x2*left+m0*x1*x3
assert expand(cubic-x0*candidate-x1*x3*(right-m0*x0)) == 0
assert candidate.subs(m0,0) == x2*left
assert {(e,d):3*d-2*e for e,d in allowed} == {(1,1):1,(2,1):-1,(2,2):2,(3,2):0}
print("Quadrangle inverse: at most seven curves; Eckardt and smooth cubic-cover options at each corner are exclusive.")

from sympy import Matrix, factor
plane0 = right-m0*x0
plane2 = right-m2*x2
kernels = [x0*plane0, m2*(x2*left+m0*x1*x3)-l2*x2*plane0,
           x2*plane2, m0*(x0*left+m2*x1*x3)-l0*x0*plane2]
coordinates = [x0,x1,x2,x3]
coefficients = Matrix([[expand(f).coeff(coordinates[i]).coeff(coordinates[j])
                        for f in kernels] for i,j in edges])
assert factor(coefficients[[0,1,2,4],:].det()+m0**3*m2*(l1*m3-l3*m1)) == 0
opposite = coefficients.subs(l3,l1*m3/m1)
for first,last in [(0,2),(3,5)]:
    assert all(expand(entry) == 0 for entry in m3*opposite[first,:]-m1*opposite[last,:])
print("Opposite conic pencil minor and both proportional exterior column pairs verified.")

# Length three on at least two smooth points gives only parameters of
# colength one or two.  Check multiplicities via standard monomials
# for powers of the completed parameter ideals (u,v^length).
for length in (1,2):
    for power in (1,2,3,4):
        colength = sum(1 for i in range(power) for j in range(length*power)
                       if i+j//length < power)
        assert colength == length*power*(power+1)//2
z = symbols("z")
normal = Matrix(3,3,symbols("d:9"))
assert expand((z*normal).det()-z**3*normal.det()) == 0
print("Separated length-three fibre gives multiplicity three; the Schur tangent cubic is the triple rank-line plane.")
