"""Exclude a projective pencil of four-input spaces by exact binary polynomial certificates."""

from functools import reduce
from itertools import combinations, combinations_with_replacement
from random import Random
from sympy import Poly, symbols
from verify_sectional_seventeen_five_centre_quadric_chart import (
    PRIME, PAIRS, KNOTS, row_basis, interpolation, evaluate,
)
from verify_sectional_seventeen_triple_cluster_rank import powers, jets, curve_jets, basis, evaluation

T = symbols('t')
FIVE = list(combinations_with_replacement(range(5), 2))
TWO = list(combinations(range(4), 2))


def null_basis(rows, size):
    pivots = row_basis(rows)
    out = []
    for free in sorted(set(range(size))-pivots.keys()):
        v = [0]*size
        v[free] = 1
        for i in sorted(pivots, reverse=True):
            v[i] = -sum(a*b for a, b in zip(pivots[i][i+1:], v[i+1:])) % PRIME
        out.append(v)
    return out


def determinant(matrix):
    a = [list(r) for r in matrix]
    value = 1
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i] % PRIME), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            value = -value
        c = a[i][i] % PRIME
        value = value*c % PRIME
        inverse = pow(c, -1, PRIME)
        for j in range(i+1, len(a)):
            mult = a[j][i]*inverse % PRIME
            if mult:
                a[j][i+1:] = [(x-mult*y) % PRIME for x, y in zip(a[j][i+1:], a[i][i+1:])]
    return value


def independent_indices(rows, count):
    pivots, indices = {}, []
    for i, values in enumerate(rows):
        row = list(values)
        for j in sorted(pivots):
            if row[j]:
                a = row[j]
                row = [(x-a*y) % PRIME for x, y in zip(row, pivots[j])]
        if any(row):
            j = next(j for j, val in enumerate(row) if val)
            inverse = pow(row[j], -1, PRIME)
            pivots[j] = [v*inverse % PRIME for v in row]
            indices.append(i)
            if len(indices) == count:
                break
    return indices


def interpolate(values):
    # Forward differences in the binomial basis at 0,...,degree.
    current = list(values)
    assert len(current) < PRIME
    basis, coefficients = [1], [0]*len(current)
    for k in range(len(values)):
        for i, v in enumerate(basis):
            coefficients[i] = (coefficients[i]+current[0]*v) % PRIME
        current = [(y-x) % PRIME for x, y in zip(current, current[1:])]
        inverse = pow(k+1, -1, PRIME)
        basis = [(v-k*w)*inverse % PRIME for v, w in zip([0]+basis, basis+[0])]
    return Poly.from_list(coefficients[::-1], gens=T, modulus=PRIME)


def pencil(A, B, t):
    return [[(x+t*y) % PRIME for x, y in zip(a, b)] for a, b in zip(A, B)]


def evaluation_basis(samples):
    graph, linear = [], []
    for x, y in samples:
        mon = [x[i]*x[j] % PRIME for i, j in FIVE]
        linear.append([a*b % PRIME for a in y for b in x])
        for r in range(4):
            factors = [(y[j] if i==r else 0)+(y[i] if j==r and i!=j else 0) for i,j in PAIRS]
            graph.append([a*b % PRIME for a in factors for b in mon])
    quadratics, linears = null_basis(graph, 150), null_basis(linear, 20)
    assert len(linears) == 4 and len(quadratics) >= 16
    return quadratics, linears


def polar_matrix(basis, variable):
    rows = []
    for k in range(10):
        for i in range(5):
            j = FIVE.index(tuple(sorted((variable, i))))
            rows.append([(1+int(i==variable))*v[15*k+j] % PRIME for v in basis])
    return rows


def primitive_generator(A, B, rng):
    size = len(A[0])
    primitive, common = None, None
    for _ in range(8):
        order = list(range(50))
        rng.shuffle(order)
        generic = pencil(A, B, rng.randrange(PRIME))
        selected = [order[i] for i in independent_indices([generic[j] for j in order], size-1)]
        assert len(selected) == size-1
        values = []
        for t in range(size):
            polar = pencil(A, B, t)
            minor_rows = [polar[i] for i in selected]
            values.append([(-1)**i*determinant([r[:i]+r[i+1:] for r in minor_rows])
                           for i in range(size)])
        coords = [interpolate(seq) for seq in zip(*values)]
        content = reduce(lambda a, b: a.gcd(b), coords)
        if primitive is None:
            primitive = [q.exquo(content) for q in coords]
        common = content if common is None else common.gcd(content)
        if common.degree() == 0:
            break
    assert common.degree() == 0 and len(row_basis(B)) == size-1
    # Check the polar equations as degree-bounded polynomial identities.
    degree = max(q.degree() for q in primitive)
    for t in range(degree+2):
        v = [int(q.eval(t)) % PRIME for q in primitive]
        assert all(sum(a*b for a,b in zip(row,v)) % PRIME == 0 for row in pencil(A,B,t))
    return primitive, degree


def values_in_basis(basis, point):
    mon = [point[i]*point[j] % PRIME for i,j in FIVE]
    return [[sum(a*b for a,b in zip(v[15*k:15*(k+1)],mon)) % PRIME for v in basis]
            for k in range(10)]


def minor_row(values, v):
    n = [[0]*4 for _ in range(4)]
    for (i,j), row in zip(PAIRS, values):
        n[i][j] = n[j][i] = sum(a*b for a,b in zip(row,v)) % PRIME
    return [(n[i][j]*n[k][l]-n[i][l]*n[k][j]) % PRIME for i,k in TWO for j,l in TWO]


def flag_certificate(samples, expected_dimension):
    rng = Random(308)
    quadratics, linears = evaluation_basis(samples)
    assert len(quadratics) == expected_dimension
    C, D = [[[v[5*i+j] for v in linears] for i in range(4)] for j in (3,4)]
    f = interpolate([determinant(pencil(C,D,t)) for t in range(5)]).monic()
    assert f.degree() == 4 and f.gcd(f.diff()).degree() == 0
    primitive, degree = primitive_generator(polar_matrix(quadratics,3), polar_matrix(quadratics,4), rng)
    assert degree == 5
    # A 16-minor has degree at most 32*degree. Compute its exact polynomial by interpolation.
    max_degree = 32*degree
    param = [[int(q.eval(t)) % PRIME for q in primitive] for t in range(max_degree+1)]
    infinity = [int(q.nth(degree)) % PRIME for q in primitive]
    common = None
    for _ in range(6):
        probes = [values_in_basis(quadratics,[rng.randrange(PRIME) for _ in range(5)]) for _ in range(16)]
        top = [minor_row(matrix,infinity) for matrix in probes]
        columns = independent_indices(zip(*top),16)
        if len(columns) != 16:
            continue
        values = []
        for v in param:
            rows = [minor_row(matrix,v) for matrix in probes]
            values.append(determinant([[row[i] for i in columns] for row in rows]))
        minor = interpolate(values)
        assert minor.degree() == max_degree
        common = minor if common is None else common.gcd(minor)
        if common.monic() == f**16:
            return degree
    raise AssertionError(("gcd of quartic minors", None if common is None else common.degree()))


def sample_flag():
    rng = Random(1145)
    projection = [[rng.randrange(-9,10) for _ in range(6)] for _ in range(5)]
    assert len(row_basis(projection)) == 5
    source = [(rng.randrange(PRIME),rng.randrange(PRIME)) for _ in range(65)]
    return projection, source


def five_profiles(check=flag_certificate):
    z, w = symbols("z w")
    A, *V = interpolation(1,2)
    B, *U = interpolation(2,1)
    projection, source = sample_flag()
    evaluations = []
    for x,y in source:
        a,b,*uv = [evaluate(f,x,y) for f in [A,B,*U,*V]]
        evaluations.append((a,b,uv,[a,a*x,b,b*y]))
    mons = [(i,j) for i in range(6) for j in range(6)]
    for left,right in combinations_with_replacement(range(5),2):
        if left+right > 5:
            continue
        lam = [0 if i<left else i+1 for i in range(5)]
        mu = [0 if left<=i<left+right else 2*i+3 for i in range(5)]
        conditions = []
        for k,point in enumerate(KNOTS):
            x,y = point
            a,b,c,d = [evaluate(f,x,y) for f in [A.diff(z),A.diff(w),B.diff(z),B.diff(w)]]
            dz, dw = d*lam[k]-b*mu[k], a*mu[k]-c*lam[k]
            conditions.extend(jets(mons,point,r,s) for r,s in ((0,0),(1,0),(0,1)))
            second = [jets(mons,point,r,s) for r,s in ((2,0),(1,1),(0,2))]
            conditions.append([dz*dz*u+dz*dw*v+dw*dw*t for u,v,t in zip(*second)])
        assert len(row_basis(conditions)) == 20
        samples = []
        for a,b,uv,y in evaluations:
            full = [a*b]+[mu[i]*a*uv[i]-lam[i]*b*uv[5+i] for i in range(5)]
            x = [sum(c*t for c,t in zip(row,full)) % PRIME for row in projection]
            samples.append((x,y))
        check(samples,19 if right==4 else 16)


def triple_profile(k, above_p, other, check=flag_certificate):
    sites = [(0,0),(2,0),(1,1),(3,9),(4,16)]
    o = (5,7 if k==0 else 25)
    cubics = powers(3)
    kernel = basis([jets(cubics,p,0,0) for p in sites+[o]])
    for degree in (6,9):
        mons = powers(degree)
        mult = degree//3
        rows = [jets(mons,p,a,b) for p in sites for a in range(mult) for b in range(mult-a)]
        rows += [jets(mons,sites[0],a,b) for a,b in ((mult,0),(mult+1,0),(mult-1,1))]
        rows += curve_jets(mons,o,[10 if k==2 else 2,3,4],k+mult)
        if degree==9:
            rows.append(jets(mons,o,0,1))
        if above_p:
            rows += curve_jets(mons,sites[0],[0,1],mult+2+above_p)[mult+2:]
        for t,n in enumerate(other,6):
            rows += curve_jets(mons,(t,t*t),[2*t,1],n)
        if degree==6:
            sextics, full = mons, basis(rows)
            assert len(full)==6
        else:
            assert len(row_basis([[int(v) for v in r] for r in rows]))==39
    projection, source = sample_flag()
    samples = []
    for x,y in source:
        h = evaluation(full,sextics,x,y)
        image = [sum(c*t for c,t in zip(row,h))%PRIME for row in projection]
        samples.append((image,evaluation(kernel,cubics,x,y)))
    check(samples,17)


if __name__ == "__main__":
    five_profiles()
    for cluster in [(0,0,(1,1)),(0,0,(2,)),(0,1,(1,)),(0,2,()),
                    (1,0,(1,)),(1,1,()),(2,0,())]:
        triple_profile(*cluster)
    print("Verified all 18 projective pencils, including infinity and the four square-only parameters")
