"""Check the diagonal centre equations and independence of the two fourth-cut tests."""
from math import comb

import sympy as sp

x, y, z, k, b, u, d = sp.symbols("x y z k b u d")
coordinates = (x, y, z)
conics = [k*x*y - k*y*z + x*z, k*y*z + x*y - x*z, x*y - x*z - y*z]
psi = sp.Matrix([x*conics[1]*conics[2], y*conics[0]*conics[2], z*conics[0]*conics[1]])
direction = b*psi.diff(x) + psi.diff(y) + psi.diff(z)
det = sp.Matrix.hstack(psi, direction, psi.subs({x:b, y:1, z:1})).det()
equation = sp.cancel(det / ((y-z)*(1+k)*conics[0]))
first = x**2*(y-z) - k*y**2*(x-z)
second = x**2*(y-z) + z**2*(x-k*y)
assert sp.expand(equation.subs(b,1) - 2*(x-z)*conics[1]*first) == 0
assert sp.expand(equation.subs(b,k) - 2*k**2*(x-k*y)*conics[2]*second) == 0
assert sp.expand(first.subs(k,1) - (x-y)*conics[2]) == 0
for expr in (first, second):
    assert sp.gcd(*sp.Poly(expr,k).all_coeffs()) == 1

# The remaining nonpivot node is good on the whole nonconcurrent diagonal.
universal_chart = {x:u*(k+d*u), y:u, z:1}
opposite_line = psi[0] - k*psi[1]
terminal = sp.Poly(opposite_line.subs(universal_chart,simultaneous=True),u)
assert all(terminal.nth(n)==0 for n in range(4))
assert sp.expand(terminal.nth(4)-k*(k+1)*(2*d+k**2-k))==0
assert all(sp.expand(q.subs({x:2,y:2,z:1})-v)==0
           for q,v in zip(conics,[2*(k+1),2*(k+1),0]))

slope = sp.Rational(8,9)
centre_a = (2,3,1)
centre_b = (1,1,1)
def at(poly, point):
    return poly.subs(dict(zip(coordinates,point)))

assert at(first.subs(k,slope), centre_a) == 0
psi = psi.subs(k,slope)
opposite_a, opposite_b = [at(psi,point) for point in (centre_a,centre_b)]
assert all(all(at(poly.subs(k,slope),point) for poly in conics)
           for point in (centre_a,centre_b))
axis_a = sp.Matrix(centre_a).cross(sp.Matrix(centre_b))
axis_b = opposite_a.cross(opposite_b)
assert all(axis_a) and all(axis_b)
axis_line = axis_a.dot(sp.Matrix(coordinates))
opposite_axis = axis_b.dot(psi)
denominator = axis_line*opposite_axis
fixed = [denominator,
         axis_line*(psi[1]*opposite_b[2] - psi[2]*opposite_b[1]),
         (y-z)*opposite_axis]

powers = [(i,j,6-i-j) for i in range(7) for j in range(7-i)]
monomials = [x**i*y**j*z**h for i,j,h in powers]
rows = []
for a,c,tangent in [(1,2,1),(2,0,1),(0,1,slope)]:
    for n in range(2):
        for j in range(n+1):
            rows.append([int(e[a]==j and e[c]==n-j) for e in powers])
    for i in range(2):
        for j in range(2-i):
            rows.append([comb(e[a],j)*tangent**(e[a]-j)
                         if e[a]+e[c]==2+i and e[a]>=j else 0 for e in powers])
rows.append([at(q,centre_a) for q in monomials])
rows.append([at(sum(centre_b[i]*q.diff(s) for i,s in enumerate(coordinates)),centre_a)
             for q in monomials])
rows.append([at(q,centre_b) for q in monomials])
rows.append([at(q.diff(x),centre_b) for q in monomials])
basis_matrix = sp.Matrix.hstack(*sp.Matrix(rows).nullspace())
assert basis_matrix.cols == 6
basis = list(sp.Matrix([monomials])*basis_matrix)
forms = [denominator]+basis
fixed_matrix = sp.Matrix([[sp.Poly(q,*coordinates).coeff_monomial(e) for q in fixed]
                           for e in powers])
fixed_columns = basis_matrix.gauss_jordan_solve(fixed_matrix)[0]
assert fixed_columns.rank() == 3

def coefficient(forms, substitution, degree):
    return [sp.Poly(q.subs(substitution,simultaneous=True),u).nth(degree) for q in forms]

def ratios(values):
    assert values[0] != 0
    return sp.Matrix([[q/values[0] for q in values[1:]]])

jets = []
for t in (0,2,3):
    chart = {x:1,y:u*t,z:u}
    a,c = [coefficient(forms,chart,n) for n in (2,3)]
    assert a[0] != 0
    jets.append([(v*a[0]-w*c[0])/a[0]**2 for w,v in zip(a[1:],c[1:])])
jets = sp.Matrix(jets)
known = jets*fixed_columns
pivot_test = known[:,1].cross(known[:,2]).T*jets

root_values = ratios(coefficient(forms,{x:u,y:0,z:1},2))
x_point = (2,2,1)
assert sp.factor(conics[2].subs({x:y,z:1})) == y*(y-2)
x_test = ratios([at(q,x_point) for q in forms]) - root_values
line = psi[0]*opposite_b[1] - psi[1]*opposite_b[0]
chart = {x:u*(slope+d*u),y:u,z:1}
terminal_linear = coefficient([line],chart,4)[0]
assert sp.degree(terminal_linear,d)==1
y_coord = sp.solve(terminal_linear,d)[0]
assert y_coord == sp.Rational(4,81)
y_test = ratios([q.subs(d,y_coord) for q in coefficient(forms,chart,4)]) - root_values
for test in (x_test,y_test):
    joint = sp.Matrix.vstack(pivot_test,test)
    assert joint.rank() == 2 and (joint*fixed_columns).is_zero_matrix
print("Verified both diagonal factorizations, concurrence exclusion, and both exact ranks.")

# The old kernel sections are quartics of multiplicities (1,1), (2,1),
# (2,1) at the three pairs, with simple vanishing at A.
from itertools import combinations, combinations_with_replacement
import numpy as np

quartic_exponents = [(i,j,4-i-j) for i in range(5) for j in range(5-i)]
quartic_monomials = [x**i*y**j*z**h for i,j,h in quartic_exponents]
old_flags = []
for a,c,tangent,mult in [(1,2,1,1),(2,0,1,2),(0,1,slope,2)]:
    for n in range(mult):
        for j in range(n+1):
            old_flags.append([int(e[a]==j and e[c]==n-j) for e in quartic_exponents])
    old_flags.append([tangent**e[a] if e[a]+e[c]==mult else 0 for e in quartic_exponents])
old_flags.append([at(q,centre_a) for q in quartic_monomials])
old_sections = [sum(w*m for w,m in zip(col,quartic_monomials))
                for col in sp.Matrix(old_flags).nullspace()]
assert len(old_sections) == 4

prime = 1009
pairs = list(combinations_with_replacement(range(4),2))
def reduce_coeff(q):
    v = sp.Rational(q)
    return int(v.p)*pow(int(v.q),-1,prime) % prime

def evaluate(sections, inputs):
    coeffs = [[(ex,reduce_coeff(c)) for ex,c in sp.Poly(q,*coordinates).terms()]
              for q in sections]
    return [[sum(c*pow(s,i,prime)*pow(t,j,prime) for (i,j,_),c in row)%prime
             for row in coeffs] for s,t in inputs]

def row_reduce(matrix):
    result = np.array(matrix,dtype=np.int64)%prime
    pivots = []
    for j in range(result.shape[1]):
        r = len(pivots)
        nonzero = np.flatnonzero(result[r:,j])
        if not len(nonzero):
            continue
        pivot = r+nonzero[0]
        result[[r,pivot]] = result[[pivot,r]]
        result[r] = result[r]*pow(int(result[r,j]),-1,prime)%prime
        rest = np.arange(result.shape[0]) != r
        result[rest] = (result[rest]-result[rest,j,None]*result[r])%prime
        pivots.append(j)
        if len(pivots)==len(result):
            break
    return result,pivots

def monomials_four(degree):
    return [(i,j,k,degree-i-j-k) for i in range(degree+1)
            for j in range(degree-i+1) for k in range(degree-i-j+1)]

unit = np.eye(4,dtype=np.int64)
quad_mons = [unit[i]+unit[j] for i,j in pairs]
quartic_mons = monomials_four(4)
def quartic_minors(candidate):
    indices = {m:i for i,m in enumerate(quartic_mons)}
    products = np.array([[indices[tuple(a+b)] for b in quad_mons] for a in quad_mons])
    coeffs = {p:row for p,row in zip(pairs,candidate)}
    def block(a,b):
        return coeffs[tuple(sorted((a,b)))]
    minors = []
    for a,b in combinations(range(4),2):
        for c,d in combinations(range(4),2):
            factors = np.outer(block(a,c),block(b,d)) - np.outer(block(a,d),block(b,c))
            row = np.zeros(len(indices),dtype=np.int64)
            np.add.at(row,products,factors)
            minors.append(row%prime)
    reduced,pivots = row_reduce(minors)
    return reduced[:len(pivots)]

points = [(xx,yy) for xx in range(2,12) for yy in range(10,19)]
old_values = evaluate(old_sections,points)
for name,test in [('X',x_test),('Y',y_test)]:
    joint = sp.Matrix.vstack(pivot_test,test)
    coord = next(col for col in joint.nullspace() if fixed_columns.row_join(col).rank()==4)
    fourth = sum(w*q for w,q in zip(coord,basis))
    new_values = evaluate(fixed+[fourth],points)
    linear = []
    for old,new in zip(old_values,new_values):
        quadratics = [new[i]*new[j]%prime for i,j in pairs]
        for row in range(4):
            linear.append([(old[j] if row==i else old[i] if row==j else 0)*v%prime
                           for i,j in pairs for v in quadratics])
    reduced,pivots = row_reduce(linear)
    assert len(pivots)==99
    free = next(i for i in range(100) if i not in pivots)
    candidate = np.zeros(100,dtype=np.int64)
    candidate[free] = 1
    candidate[pivots] = -reduced[:99,free]%prime
    rank = len(quartic_minors(candidate.reshape(10,10)))
    assert rank==18
    print(name, "graph rank 99, quartic minor rank 18, Hilbert value 17")
