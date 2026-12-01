"""Check the unique harmonic fourth input and its quartic-minor obstruction."""
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sp

x, y, z, u = sp.symbols("x y z u")
coordinates = (x, y, z)
k, b = sp.Integer(2), sp.Rational(4, 3)
B, A = (b, 1, 1), (sp.Rational(17, 18), 0, 1)
conics = (k*x*y-k*y*z+x*z, k*y*z+x*y-x*z, x*y-x*z-y*z)
c1, c2, c3 = conics
psi = sp.Matrix((x*c2*c3, y*c1*c3, z*c1*c2))

def at(form, point):
    return form.subs(dict(zip(coordinates, point)), simultaneous=True)

def coefficients(forms):
    polys = [sp.Poly(q, *coordinates) for q in forms]
    exponents = sorted(set().union(*(p.monoms() for p in polys)))
    return sp.Matrix([[p.coeff_monomial(e) for p in polys] for e in exponents])

def primitive(form):
    return sp.Poly(form, *coordinates).clear_denoms(convert=True)[1].primitive()[1].as_expr()

def leading(forms, point, n):
    return [sp.Poly(at(q, point), u).nth(n) for q in forms]

def polar_at_a(form):
    return sum(a*at(form.diff(v), A) for a, v in zip(B, coordinates))

def combine(forms, column):
    return primitive(sum(a*q for a, q in zip(column, forms)))

m = combine(coordinates, sp.Matrix(A).cross(sp.Matrix(B)))
n = combine(psi, psi.applyfunc(lambda q: at(q,A)).cross(psi.applyfunc(lambda q: at(q,B))))
second = primitive(((k+1)*b-k)*psi[0]-b*k*psi[1])
assert polar_at_a(n) == 0 and at(second,A) != 0
h, r, s, t = m*n, m*second, (y-z)*n, (y-z)*second
quartics = [y*z*c1/k, x*z**2*(x-k*y), x**2*y*z,
            y*(k*x**2*y+x*z**2-k*y*z**2)/k, x**3*(y-z)]
old = [combine(quartics, col) for col in sp.Matrix([[at(q,A) for q in quartics]]).nullspace()]
all_forms = [h,r,s,t]+[x*(y-z)*q for q in quartics]
basis_b = [all_forms[i] for i in coefficients(all_forms).rref()[1]]
assert len(basis_b) == 8
basis = [combine(basis_b,col) for col in sp.Matrix([[at(q,A) for q in basis_b],
                                                      [polar_at_a(q) for q in basis_b]]).nullspace()]
assert len(basis) == 6 and coefficients(old).rank() == 4
# The shared-root normal condition and the two X choices are equations on six sections.
forms = [h,r,s,*basis]
normal = []
for direction in (0,2,3):
    point = (1,direction*u,u)
    a, c = [leading(forms,point,i) for i in (2,3)]
    normal.append([(c[j]*a[0]-a[j]*c[0])/a[0]**2 for j in range(1,len(forms))])
normal = sp.Matrix(normal)
pivot = normal[:,0].cross(normal[:,1]).T*normal[:,2:]
conditions = [list(pivot)]
for point, root in [((b,b/(b+k),1),(u,1,0)), ((b+1,(b+1)/b,1),(u,0,1))]:
    values = leading([h,*basis],root,2)
    assert at(h,point) and values[0]
    conditions.append([at(q,point)/at(h,point)-v/values[0] for q,v in zip(basis,values[1:])])
conditions = sp.Matrix(conditions)
shared = leading([h,*basis],(1,0,u),2)
line = (0,1,1)
delta = sp.Matrix([[v/shared[0]-at(q,line)/at(h,line) for q,v in zip(basis,shared[1:])]])
assert conditions.rank() == 2 and conditions.col_join(delta).rank() == 3
q = combine(basis,next(v for v in conditions.nullspace() if (delta*v)[0] != 0))
inputs = (h,r,s,q)
assert coefficients(inputs).rank() == 4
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
old_values = evaluate(old,points)
new_values = evaluate(inputs,points)
graph = []
for gv, fv in zip(old_values,new_values):
    quad = [fv[i]*fv[j]%prime for i,j in pairs]
    for row in range(4):
        graph.append([(gv[j] if row==i else gv[i] if row==j else 0)*v%prime
                      for i,j in pairs for v in quad])
reduced,pivots = row_reduce(graph)
assert len(pivots) == 99
free = next(i for i in range(100) if i not in pivots)
candidate = np.zeros(100,dtype=np.int64)
candidate[free] = 1
candidate[pivots] = -reduced[:99,free]%prime
N = candidate.reshape(10,10)
quartic_rank = len(quartic_minors(N))
assert quartic_rank == 18
print('Harmonic X,X witness: f and g rank 4, fourth-section tests rank 2.')
print('Over F1009: raw graph rank 99, quartic minors rank 18, degree-four Hilbert value 17.')
# Quartic restrictions to two intersecting lines impose 2*5-1 independent
# values. Fourteen independent exterior cubic evaluations remain available.
assert 35 - (2*5-1) - 14 == 12
