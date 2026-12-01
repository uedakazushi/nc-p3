"""Check the three root tests on the explicit irreducible centre chart."""
from itertools import product
from math import comb
import sympy as S

x, y, z, u, v = S.symbols("x y z u v")
coords = (x, y, z)
k = -3
A, B = (1, -3, 1), (57, 53, 53)
C = (k*x*y-k*y*z+x*z, k*y*z+x*y-x*z, x*y-x*z-y*z)
psi = S.Matrix([x*C[1]*C[2], y*C[0]*C[2], z*C[0]*C[1]])
m = -53*x+y+56*z
other = 5*psi[0]-5*psi[1]+8*psi[2]
Z = m*other
fixed = [Z, m*(-5*psi[0]-19*psi[1]), (y-z)*other]
powers = [(i,j,6-i-j) for i in range(7) for j in range(7-i)]
monomials = [x**i*y**j*z**l for i,j,l in powers]

def at(form, pt):
    return form.subs(dict(zip(coords, pt)))

def leading(forms, chart, degree):
    return [S.Poly(q.subs(chart, simultaneous=True), u).nth(degree) for q in forms]

def ratios(values):
    assert values[0] != 0
    return S.Matrix([S.cancel(a/values[0]) for a in values[1:]]).T

def primitive(row):
    row *= S.ilcm(*[v.q for v in row])
    return row / S.igcd(*[abs(v) for v in row])

# Value/directional derivative rows for the three double pairs and A,A',B,B'.
conditions = []
for a, b, d in ((1,2,1),(2,0,1),(0,1,k)):
    for degree in range(2):
        for i in range(degree+1):
            conditions.append([int(e[a]==i and e[b]==degree-i) for e in powers])
    for i, j in ((0,0),(0,1),(1,0)):
        conditions.append([comb(e[a],j)*d**(e[a]-j) if e[a]+e[b]==2+i and e[a]>=j
                           else 0 for e in powers])
for p, diff in ((A,lambda q:q.diff(x)+53*q.diff(y)), (B,lambda q:q.diff(x))):
    conditions.extend([[at(q,p) for q in monomials], [at(diff(q),p) for q in monomials]])
basis = []
for column in S.Matrix(conditions).nullspace():
    basis.append(S.expand(sum(q*c for q,c in zip(monomials, primitive(column)))))
assert len(basis) == 6
F = [Z]+basis
coefficients = lambda q:S.Matrix([S.Poly(q,*coords).coeff_monomial(e) for e in powers])
basis_matrix = S.Matrix.hstack(*[coefficients(q) for q in basis])
known = basis_matrix.gauss_jordan_solve(S.Matrix.hstack(*[coefficients(q) for q in fixed]))[0]
assert known.rank() == 3

# R_2 and R_3: first coordinates of the odd branch and its two simple residual points.
b = S.Rational(57,53)
ordinary = {1:(b,b/(b+k),1), 2:(b*(b+1)/b,(b+1)/b,1)}
root_charts = {1:{x:u,y:1,z:0}, 2:{x:u,y:0,z:1}}
terminal_charts = {1:{x:u,y:1,z:u*(1+v*u)}, 2:{x:u*(k+v*u),y:u,z:1}}
image_B = psi.applyfunc(lambda p:at(p,B))
rows = {}
for i in (1,2):
    rx = ratios(leading(F,root_charts[i],2))
    X = ordinary[i]
    # The transverse intersection on the contracted conic C_i.
    assert at(C[i],X)==0 and sum(at(q,X)!=0 for q in psi)==1
    other_indices = [j for j in range(3) if j!=i]
    a,bj = other_indices
    line = psi[a]*image_B[bj]-psi[bj]*image_B[a]
    equation = S.Poly(leading([line],terminal_charts[i],4)[0],v)
    assert equation.degree()==1
    direction = -equation.nth(0)/equation.nth(1)
    assert direction == {1:S.Rational(-2,21),2:S.Rational(-108,17)}[i]
    ry = ratios([entry.subs(v,direction) for entry in leading(F,terminal_charts[i],4)])
    rows[i,"X"] = primitive(ratios([at(q,X) for q in F])-rx)
    rows[i,"Y"] = primitive(ry-rx)

# R_1: normal coefficients of Q/Z modulo the two fixed pencil parameters.
# The three chosen directions on R_1 avoid its infinitely-near centre.
normal = []
for direction in (0,2,3):
    chart = {x:1, y:u*direction, z:u}
    h2, h3 = leading(F, chart, 2), leading(F, chart, 3)
    assert h2[0] != 0
    normal.append([(a3*h2[0]-a2*h3[0])/h2[0]**2 for a2,a3 in zip(h2[1:],h3[1:])])
jets = S.Matrix(normal)
axis_jets = jets*known
assert axis_jets.rank()==2 and axis_jets[:,0].is_zero_matrix
pivot = primitive(axis_jets[:,1].cross(axis_jets[:,2]).T*jets)
assert list(pivot) == [0,0,-795,-42400,-305280,-181888]
assert (S.Matrix.vstack(pivot,*rows.values())*known).is_zero_matrix

modular_minors = []
for choices in product(("X","Y"),repeat=2):
    three = S.Matrix.vstack(pivot,rows[1,choices[0]],rows[2,choices[1]])
    modular_minors.append(int(three[:,:3].det() % 1009))
assert modular_minors == [45,532,746,170]
print("All four triple tests have nonzero minors modulo 1009:", modular_minors)
