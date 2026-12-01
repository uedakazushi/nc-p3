"""One exact modular obstruction for the proper coplanar conic/tangent incidence."""
from itertools import combinations, combinations_with_replacement
from math import gcd, lcm
from sympy import Matrix, Poly, diff, expand, symbols

p = 1009
X,Y,Z = coordinates = symbols("X Y Z")
s,t = symbols("s t")
B = Y*Z - X**2
L = Y - 5*X
m = X - 3*Z
c,d,e = (0,0),(4,20),(3,15)
b1,b2,b3 = (1,1),(2,4),(3,1)
old = [c,d,e,b1,b2,b3]
jets = [(b1,(1,2)),(b2,(1,4)),(b3,(0,1))]

def value(form, point):
    return form.subs({X:point[0],Y:point[1],Z:1})

def directional(form, direction):
    return diff(form,X)*direction[0] + diff(form,Y)*direction[1]

def flag_basis(degree, points, tangencies):
    forms = [X**i * Y**j * Z**(degree-i-j)
             for i in range(degree+1) for j in range(degree-i+1)]
    matrix = [[value(form,b) for form in forms] for b in points]
    matrix += [[value(directional(form,v),b) for form in forms] for b,v in tangencies]
    basis = []
    for vector in Matrix(matrix).nullspace():
        denominator = lcm(*(v.q for v in vector))
        row = [int(v*denominator) for v in vector]
        divisor = gcd(*row)
        basis.append(sum(form*(v//divisor) for form,v in zip(forms,row)))
    return basis

def chosen(basis):
    return sum((i*i+3*i+1)*form for i,form in enumerate(basis))

Q = chosen(flag_basis(2,[b3,d],[jets[2]]))
K = chosen(flag_basis(3,[c,d,b1,b2],[(c,(1,0)),(c,(0,1)),*jets[:2]]))
C = chosen(flag_basis(3,[b1,b2,b3],jets))
W = flag_basis(3,old,[])
F = [L*B*m,B*Q,m*K,L*C]

def eliminate(matrix):
    """Return pivot columns and signed product of pivots over F_p."""
    a = [[int(x)%p for x in row] for row in matrix]
    pivot_columns = []
    determinant = 1
    n = 0
    for j in range(len(a[0])):
        i = next((k for k in range(n,len(a)) if a[k][j]),None)
        if i is None:
            continue
        if i != n:
            a[n],a[i] = a[i],a[n]
            determinant = -determinant
        lead = a[n][j]
        determinant = determinant*lead % p
        inverse = pow(lead,-1,p)
        a[n] = [x*inverse%p for x in a[n]]
        for k in range(n+1,len(a)):
            factor = a[k][j]
            if factor:
                a[k] = [(x-factor*y)%p for x,y in zip(a[k],a[n])]
        pivot_columns.append(j)
        n += 1
        if n == len(a):
            break
    return pivot_columns,determinant

def rank(matrix):
    return len(eliminate(matrix)[0])

def binary_common(forms,param):
    substitutions = dict(zip(coordinates,param))
    restricted = [Poly(f.subs(substitutions,simultaneous=True),s,t,modulus=p) for f in forms]
    nonzero = [f for f in restricted if f]
    common = nonzero[0]
    for f in nonzero[1:]:
        common = common.gcd(f)
    return common.monic(), nonzero

assert len(W) == 4
assert all(len(basis)==dim for basis,dim in [
    (flag_basis(2,[b3,d],[jets[2]]),3),
    (flag_basis(3,[c,d,b1,b2],[(c,(1,0)),(c,(0,1)),*jets[:2]]),2),
    (flag_basis(3,[b1,b2,b3],jets),4)])
assert not flag_basis(2,[b1,b2,b3,c,d],jets)
# Every line with four flags would contain at least two of these five proper points
# or be one of the three assigned tangent lines there.
proper=[b1,b2,b3,c,d]
for i,j in combinations(range(5),2):
    plane_line = Matrix([[X,Y,Z],[*proper[i],1],[*proper[j],1]]).det()
    n=sum(int(value(plane_line,b))%p==0 for b in proper)
    n+=sum(int(value(plane_line,b))%p==0 and int(value(directional(plane_line,v),b))%p==0
           for b,v in jets)
    assert n<=3
collinear = [ids for ids in combinations(range(6),3)
             if int(Matrix([[*old[j],1] for j in ids]).det())%p == 0]
assert collinear == [(0,1,2)]
restrictions = [
    ((s*t,s*s,t*t),s*(s-t)**2*(s-2*t)**2,3),
    ((s,5*s,t),s*(s-4*t),2),
    ((3*t,s,t),(s-t)**2,2)
]
for param,expected,degree in restrictions:
    common, nonzero = binary_common(F,param)
    assert common == Poly(expected,s,t,modulus=p).monic()
    assert len(nonzero)==2
    assert all(f.total_degree()-common.total_degree()==degree for f in nonzero)
    assert nonzero[0].monic()!=nonzero[1].monic()

exterior = []
for b,v in jets:
    n=(0,1) if v[0] else (1,0)
    assert all(value(f,b)==0 and value(directional(f,v),b)==0 for f in F)
    line=[int(value(directional(f,n),b))%p for f in F]
    orders=[int(value(directional(directional(f,v),v),b))%p for f in F]
    assert rank([line,orders])==2
    exterior.append(tuple(x*pow(line[0],-1,p)%p for x in line))
assert exterior==[(1,28,241,906),(1,878,341,851),(1,738,409,778)]
for b in (c,d):
    assert rank([[value(diff(f,u),b) for f in F] for u in (X,Y)])==2
assert value(m,e)==value(L,e)==0 and value(B,e)!=0
assert rank([[int(value(diff(f,u),c))%p for f in F] for u in (X,Y)])==2

# The old cubic net is free after blowing up six points (degree-three weak
# del Pezzo); on B it spans the full twisted cubic linear series.
g, projected = binary_common(W,restrictions[0][0])
assert g == Poly(s*(s-t)*(s-2*t),s,t,modulus=p).monic()
assert rank([[f.exquo(g).nth(i,3-i) for i in range(4)] for f in projected])==4

monomials = [(i,j,11-i-j) for i in range(12) for j in range(12-i)]
pairs = list(combinations_with_replacement(range(4),2))
fp = [Poly(f,*coordinates,modulus=p) for f in F]
wp = [Poly(w,*coordinates,modulus=p) for w in W]
products=[]
for a,b in pairs:
    factor = fp[a]*fp[b]
    for w in wp:
        coefficients=(factor*w).as_dict()
        products.append([coefficients.get(x,0) for x in monomials])
assert rank(products)==36

# Domain basis indexed by (input quadratic, upper-triangular matrix unit).
# Codomain indexed by (output coordinate, degree-eleven plane monomial).
symmetric=[]
for k in range(10):
    for i,j in pairs:
        row=[0]*(4*78)
        row[78*i:78*(i+1)]=products[4*k+j]
        if i!=j:
            row[78*j:78*(j+1)]=products[4*k+i]
        symmetric.append(row)
pivots,minor=eliminate(symmetric)
assert len(pivots)==100 and minor==683
assert eliminate([[v[i] for i in pivots] for v in symmetric])[1]==minor
print("Product rank",rank(products),"symmetric rank",len(pivots),"minor mod",p,minor)
print("Pivot columns (zero based)",','.join(map(str,pivots)))
