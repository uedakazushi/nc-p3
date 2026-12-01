"""Exclude all residual cuts on both infinitely near triangle charts at a test flag.

The norm and extension-field ranks use python-flint (requirements-symbolic.txt).
All computations are over F_1009 and its indicated finite extensions.
"""
from functools import reduce
from itertools import product

import sympy as sp
from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_mat, nmod_poly

import verify_sectional_seventeen_matched_five_symmetric_flag_obstructions as flags

p = flags.prime
x, y = flags.x, flags.y
u = sp.Symbol("u")
line, carrier, tangent = y-5*x, y-x*x, x-3
points = [flags.b1, flags.b2, flags.b3]
directions = [(1, 2), (1, 4), (0, 1)]
jets = [(point, direction, 1) for point, direction in zip(points, directions)]
septic = [796, 330, 727, 125, 1008, 830, 350, 1]


def univariate(form):
    coefficients = {
        key: int(c.p)*pow(int(c.q), -1, p) % p
        for key, c in sp.Poly(form, u, domain=sp.QQ).terms()
    }
    return sp.Poly.from_dict(coefficients, (u,), modulus=p)


def primitive(forms):
    divisor = reduce(sp.gcd, forms)
    return [f.exquo(divisor) for f in forms]


def restrict(form, coords, degree):
    a, b, z = coords
    return univariate(sum(c*a**i*b**j*z**(degree-i-j)
                          for (i,j), c in sp.Poly(form,x,y).terms()))


def input_forms():
    f, _ = flags.data(True, False, 'after-d')
    qspace = flags.linear_system(2, flags.values([flags.b3,flags.c])+jets[2:])
    cspace = flags.linear_system(3, flags.values(points)+jets)
    candidates = [carrier*tangent, *cspace]
    mono = [(i,j) for i in range(4) for j in range(4-i)]
    rows = [[sp.Poly(g,x,y).coeff_monomial(m) for m in mono] for g in candidates]
    pivots = sp.Matrix(rows).T.rref()[1]
    assert len(pivots) == 4 and pivots[0] == 0
    return (sp.cancel(f[1]/carrier), qspace[0]+2*qspace[1],
            sp.cancel(f[2]/tangent), [candidates[i] for i in pivots[1:]])


def horizontal_curves(inputs):
    q0, q1, k, cubics = inputs
    data = []
    for i, point in enumerate(points):
        normal = y if i < 2 else x
        def prior(form):
            diff = lambda z: z.diff(normal).subs(dict(zip((x,y),point)))
            return diff(form)/diff(line*carrier*tangent)
        fixed = k-prior(tangent*k)*line*carrier
        degree = 2 if i < 2 else 3
        curve, = [g for g,e in sp.factor_list(fixed)[1]
                  if sp.Poly(g,x,y).total_degree() == degree and e == 1]
        # Lines y=ux through c parametrize the conic or the nodal cubic.
        binary = sp.Poly(curve.subs(y,u*x),x)
        assert all(binary.nth(h) == 0 for h in range(degree-1))
        X, Z = -binary.nth(degree-1), binary.nth(degree)
        coords = [f.as_expr() for f in primitive(list(map(univariate,(X,u*X,Z))))]
        a, b = primitive([restrict(q-prior(carrier*q)*line*tangent,coords,2)
                          for q in (q0,q1)])
        row = primitive([restrict(g-prior(line*g)*carrier*tangent,coords,3) for g in cubics])
        assert max(a.degree(),b.degree()) == 2 and max(f.degree() for f in row) == degree
        data.append((a,b,row))
    return data


def norm_at(curves, parameter):
    """Norm of the determinant in the tensor product of three binary root algebras."""
    multiplication = []
    leading = 1
    identity = nmod_mat([[1,0],[0,1]],p)
    for a,b,row in curves:
        q = b if parameter is None else a+parameter*b
        top, middle, constant = (int(q.nth(j)) % p for j in (2,1,0))
        if not top:
            return None
        inverse = pow(top,-1,p)
        companion = nmod_mat([[0,-constant*inverse],[1,-middle*inverse]],p)
        leading = leading*pow(top,4*max(f.degree() for f in row),p) % p
        multiplication.append([sum((companion**j*int(f.nth(j)) for j in range(f.degree()+1)),
                                   identity*0) for f in row])
    basis = list(product(range(2),repeat=3))
    def entry(a,b):
        matrix = [[operator[a[i],b[i]] for operator in row]
                  for i,row in enumerate(multiplication)]
        return int(nmod_mat(matrix,p).det())
    norm_matrix = nmod_mat([[entry(a,b) for b in basis] for a in basis],p)
    return int(norm_matrix.det())*leading % p


def check_norm(curves):
    # The homogeneous degree is 4(2+2+3). Include independent affine and infinity checks.
    poly, basis = nmod_poly([],p), nmod_poly([1],p)
    samples = [(t,norm_at(curves,t)) for t in range(40)]
    samples = [(t,v) for t,v in samples if v is not None]
    assert len(samples) > 29
    for t,v in samples[:29]:
        poly += basis*((v-int(poly(t)))*pow(int(basis(t)),-1,p) % p)
        basis *= nmod_poly([-t,1],p)
    assert all(int(poly(t)) == v for t,v in samples)
    assert poly.degree() == 28 and int(poly[28]) == norm_at(curves,None) == 654
    expected = nmod_poly(septic,p)
    for shift, power in [(34,8),(600,8),(81,2),(120,2),(431,1)]:
        expected *= nmod_poly([shift,1],p)**power
    assert poly == expected*654
    print("Binary norm of degree 28 and both boundary multiplicities verified.")


def cross(a,b):
    return [a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3)]


def residual_cuts(curves, field, parameter):
    ring = fq_default_poly_ctx(field)
    rows = []
    for a,b,forms in curves:
        q = ring([field(int(a.nth(j)))+parameter*int(b.nth(j)) for j in range(3)])
        roots = q.roots()
        assert q.degree() == 2 and len(roots) == 2
        polys = [ring([int(f.nth(j)) for j in range(f.degree()+1)]) for f in forms]
        rows.append([[g(root) for g in polys] for root,m in roots])
    cuts = []
    for triple in product(*rows):
        first, second, third = triple
        cut = cross(first,second)
        if all(v == 0 for v in cut):
            cut = cross(first,third)
        if all(v == 0 for v in cut):
            cut = cross(second,third)
        assert any(v != 0 for v in cut)
        if all(sum((v*w for v,w in zip(cut,row)),field(0)) == 0 for row in triple):
            scale = next(v for v in cut if v != 0)
            cut = [v/scale for v in cut]
            if cut not in cuts:
                cuts.append(cut)
    return cuts


def symmetric_rank(evaluations, field, parameter, cut):
    rows = []
    for f0,f1,dq,f2,c0,c1,c2,*old in evaluations:
        vals = [field(f0),field(f1)+parameter*dq,field(f2),
                sum((c*n for c,n in zip(cut,(c0,c1,c2))),field(0))]
        quadrics = [vals[a]*vals[b] for a,b in flags.pairs]
        block = [[field(0)]*100 for _ in range(4)]
        for slot,(i,j) in enumerate(flags.pairs):
            block[i][slot*10:slot*10+10] = [q*old[j] for q in quadrics]
            if i != j:
                block[j][slot*10:slot*10+10] = [q*old[i] for q in quadrics]
        rows.extend(block)
    rank = 0
    for j in range(100):
        pos = next((i for i in range(rank,len(rows)) if rows[i][j] != 0),None)
        if pos is None:
            continue
        rows[rank],rows[pos] = rows[pos],rows[rank]
        pivot = rows[rank][j:]
        inv = 1/pivot[0]
        for row in rows[rank+1:]:
            if row[j] != 0:
                factor = row[j]*inv
                row[j:] = [a-factor*b for a,b in zip(row[j:],pivot)]
        rank += 1
    return rank


def main():
    inputs = input_forms()
    curves = horizontal_curves(inputs)
    check_norm(curves)
    q0,q1,k,cubics = inputs
    # Both boundary directions are distinct and simple linear conditions on the conic pencil.
    for test, pol in [(lambda q:q.subs(x,3),y),
                      (lambda q:sp.diff(q.subs(y,5*x),x).subs(x,0),x)]:
        pair = [sp.Poly(test(q),pol,modulus=p) for q in (q0,q1)]
        shift = 34 if pol == y else 600
        assert not pair[1].is_zero and (pair[0]-shift*pair[1]).is_zero

    fixed = [line*carrier*tangent,carrier*q0,carrier*q1,tangent*k,*[line*g for g in cubics]]
    tables = []
    for unused in ['separate','after-d']:
        _, old = flags.data(True,False,unused)
        evaluate = sp.lambdify((x,y),fixed+old,'math')
        tables.append([evaluate(a,b) for a,b in flags.test_points])
    mod = fmpz_mod_poly_ctx(p)(septic)
    assert mod.is_irreducible()
    extension = fq_default_ctx(modulus=mod)
    quadratic = fq_default_ctx(p,2)
    cases = [(quadratic,quadratic(-j),count) for j,count in [(81,2),(120,2),(431,1)]]
    cases.append((extension,extension.gen(),1))
    for field,parameter,count in cases:
        cuts = residual_cuts(curves,field,parameter)
        assert len(cuts) == count
        for table in tables:
            assert all(symmetric_rank(table,field,parameter,cut) == 100 for cut in cuts)
    print("Full symmetric rank at all residual cuts, on both old-centre layouts.")


if __name__ == "__main__":
    main()
