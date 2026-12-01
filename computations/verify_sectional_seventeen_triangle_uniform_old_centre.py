"""Exclude the entire old-centre pencil for each residual cut of the near core flag."""
from itertools import combinations, permutations
from math import prod

import sympy as sp
from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

import verify_sectional_seventeen_triangle_general_near_exclusion as near

flags = near.flags
p, x, y, line = near.p, near.x, near.y, near.line
pairs = flags.pairs


def echelon(rows, columns, reduced=False):
    work = [row.copy() for row in rows]
    pivots = []
    for column in range(columns):
        rank = len(pivots)
        choice = next((i for i in range(rank,len(work)) if work[i][column] != 0),None)
        if choice is None:
            continue
        work[rank], work[choice] = work[choice], work[rank]
        pivots.append(column)
        inverse = 1/work[rank][column]
        work[rank][column:] = [v*inverse for v in work[rank][column:]]
        for i in range(0 if reduced else rank+1,len(work)):
            if i != rank and work[i][column] != 0:
                coeff = work[i][column]
                work[i][column:] = [a-coeff*b for a,b in zip(work[i][column:],work[rank][column:])]
    return work[:len(pivots)], pivots


def null_basis(rows, field):
    reduced, pivots = echelon(rows,len(rows[0]),True)
    free = [j for j in range(len(rows[0])) if j not in pivots]
    vectors = [[field(j == k) for k in free] for j in range(len(rows[0]))]
    for i,j in enumerate(pivots):
        vectors[j] = [-reduced[i][k] for k in free]
    return vectors


def old_data():
    q0,q1,k,cubics = near.input_forms()
    forms = [line*near.carrier*near.tangent,near.carrier*q0,near.carrier*q1,
             near.tangent*k,*[line*c for c in cubics]]
    old = [line*g for g in flags.linear_system(2,flags.values(near.points))]
    for layout in ('after-d','separate'):
        _,space = flags.data(True,False,layout)
        old.append(next(z for z in space if sp.expand(z.subs(y,5*x)) != 0))
    restrict = [sp.Poly(w.subs(y,5*x),x,modulus=p) for w in old[-2:]]
    assert all(g.monic().degree() <= 3 and g.nth(0) == g.nth(1) == 0 for g in restrict)
    assert (restrict[0].nth(2)*restrict[1].nth(3)-restrict[1].nth(2)*restrict[0].nth(3)) % p
    value = sp.lambdify((x,y),forms+old,'math')
    return [value(*point) for point in flags.test_points]


def operators(values, field, rho, cut):
    symmetric, ordinary = [], []
    for f0,f1,dq,f2,c0,c1,c2,*w in values:
        f = [field(f0),field(f1)+rho*dq,field(f2),
             sum((a*b for a,b in zip(cut,(c0,c1,c2))),field(0))]
        quad = [f[i]*f[j] for i,j in pairs]
        block = [[field(0)]*140 for _ in range(4)]
        for k,(i,j) in enumerate(pairs):
            block[i][10*k:10*k+10] = [m*w[j] for m in quad]
            if i != j:
                block[j][10*k:10*k+10] = [m*w[i] for m in quad]
            if j == 3:
                block[i][100+10*i:110+10*i] = [m*w[4] for m in quad]
        symmetric.extend(block)
        ordinary.append([f[i]*w[j] for j in range(3) for i in range(4)] +
                        [f[i]*w[j] for j in (3,4) for i in (0,3)])
    return symmetric,ordinary


def determinant(matrix, indices):
    n = len(indices)
    return sum(((-1)**sum(perm[i] > perm[j] for i,j in combinations(range(n),2)) *
                prod(matrix[i][indices[j]] for i,j in enumerate(perm))
                for perm in permutations(range(n))),0)


def old_operator(basis, y_rows, z_rows):
    y = [basis[i] for i in y_rows]
    z = [basis[i] for i in z_rows]
    size = len(basis[0])
    active, pivots = echelon([a+b for a,b in zip(y,z)],size,True)
    assert len(pivots) == size
    v = [row[size:] for row in active]
    assert all([sum(a[j]*v[j][k] for j in range(size)) for k in range(size)] == b
               for a,b in zip(y,z))
    return v


def characteristic(v, ring):
    t = ring.gen()
    rows = [[ring([a])-int(i == j)*t for j,a in enumerate(row)] for i,row in enumerate(v)]
    return determinant(rows,range(len(v))).monic()


def quartic_span(N, field):
    # Coefficient of X_i X_j X_k X_l is indexed by the sorted multiset.
    from itertools import combinations_with_replacement
    monomials = list(combinations_with_replacement(range(4),4))
    slot = {(i,j):monomials.index(tuple(sorted(a+b)))
            for i,a in enumerate(pairs) for j,b in enumerate(pairs)}
    symmetric = {(i,j):N[10*k:10*k+10] for k,(i,j) in enumerate(pairs)}
    def entry(i,j):
        return symmetric[tuple(sorted((i,j)))]
    rows = []
    for a,b in combinations(range(4),2):
        for c,d in combinations(range(4),2):
            form = [field(0)]*35
            u,v,w,t = entry(a,c),entry(b,d),entry(a,d),entry(b,c)
            for i in range(10):
                for j in range(10):
                    form[slot[i,j]] += u[i]*v[j]-w[i]*t[j]
            rows.append(form)
    return len(echelon(rows,35)[1])


def inspect(values, field, parameter, cut):
    sym,ord_matrix = operators(values,field,parameter,cut)
    sk,ok = null_basis(sym,field),null_basis(ord_matrix,field)
    assert len(sk[0]) == 4 and len(ok[0]) == 2
    why = [10*k+h for k,(i,j) in enumerate(pairs) if j == 3 for h in range(10)]
    sv = old_operator(sk,why,range(100,140))
    ov = old_operator(ok,[12,13],[14,15])
    ring = fq_default_poly_ctx(field)
    h,b = characteristic(sv,ring),characteristic(ov,ring)
    assert h.gcd(h.derivative()).degree() == 0 and h % b == ring.zero()
    residual = h//b
    roots = residual.roots()
    assert len(roots) == 2
    for root,multiplicity in roots:
        ev = [[a-int(i==j)*root for j,a in enumerate(row)] for i,row in enumerate(sv)]
        vector = null_basis(ev,field)
        assert len(vector[0]) == multiplicity == 1
        coefficients = [sum(a*b[0] for a,b in zip(row,vector)) for row in sk[:100]]
        rank = quartic_span(coefficients,field)
        assert rank > 15, rank
        print('    quartic rank',rank,flush=True)


def main():
    table = old_data()
    curves = near.horizontal_curves(near.input_forms())
    quadratic = fq_default_ctx(p,2)
    extension = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)(near.septic))
    parameters = [(quadratic,quadratic(-a),n) for a,n in [(431,1),(81,2),(120,2)]]
    parameters.append((extension,extension.gen(),1))
    for field,rho,count in parameters:
        cuts = near.residual_cuts(curves,field,rho)
        assert len(cuts) == count
        for i,cut in enumerate(cuts):
            print('Conic',rho,'cubic',i+1,flush=True)
            inspect(table,field,rho,cut)
    print('Checked four distinct old-centre roots, two squares, and two quartic obstructions per residual cut.')

if __name__ == '__main__':
    main()
