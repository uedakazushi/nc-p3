"""Check both proper disjoint-tangent flags over the entire conic-cut pencil.

Run alongside verify_sectional_seventeen_matched_five_symmetric_flag_obstructions.py.
The norms and removed boundary multiplicities are over Q. All graph checks
are over finite extensions of F_1009, including roots at infinity on each curve.
"""
from functools import reduce
from itertools import combinations, product

import sympy as sp
from flint import fmpq, fmpq_mat, fmpq_poly, fq_default_ctx, fq_default_poly_ctx, nmod_poly

import verify_sectional_seventeen_matched_five_symmetric_flag_obstructions as flags


p = flags.prime
x, y = flags.x, flags.y
u = sp.Symbol("u")
L, B, m = y-5*x, y-x*x, x-3
original, _ = flags.data(False, False, "after-c")
q0 = sp.cancel(original[1]/B)
K = sp.cancel(original[2]/m)
qspace = flags.linear_system(2, flags.values([flags.b3, flags.d])+[(flags.b3,(0,1),1)])
q1 = qspace[0]+2*qspace[1]
centres = [flags.b1, flags.b2, flags.b3]
jets = [(b,d,1) for b,d in zip(centres,[(1,2),(1,4),(0,1)])]
all_cubics = flags.linear_system(3, flags.values(centres)+jets)
cols = sp.Matrix([[sp.Poly(f,x,y).coeff_monomial((i,j)) for i in range(4)
                   for j in range(4-i)] for f in [B*m]+all_cubics])
cubics = [all_cubics[j-1] for j in cols.T.rref()[1] if j]
assert len(cubics) == 3
layouts = ["intersection", "after-c"]


def poly(f):
    return sp.Poly(f,u,domain=sp.QQ)


def remove_common_factor(polys):
    factor = reduce(sp.gcd,polys)
    return [f.exquo(factor) for f in polys]


def evaluate_on_curve(form, where, degree):
    a,b,c = where
    return poly(sum(v*a**i*b**j*c**(degree-i-j) for (i,j),v in sp.Poly(form,x,y).terms()))


def curve_rows():
    components = []
    for i,b in enumerate(centres):
        transverse = y if i<2 else x
        derivative = lambda f: f.diff(transverse).subs({x:b[0],y:b[1]})
        value = lambda f: derivative(f)/derivative(L*B*m)
        fixed = sp.factor(K-value(m*K)*L*B)
        conic_rows = [q-value(B*q)*L*m for q in (q0,q1)]
        cubic_rows = [c-value(L*c)*B*m for c in cubics]
        degree = 2 if i<2 else 3
        curve = next(f for f,_ in sp.factor_list(fixed)[1] if sp.Poly(f,x,y).total_degree()==degree)
        # Projection from c=[0:0:1] parametrizes this conic or double-point cubic.
        coefficients = sp.Poly(curve.subs(y,u*x),x)
        a,c = -coefficients.nth(degree-1),coefficients.nth(degree)
        parameter = [f.as_expr() for f in remove_common_factor(list(map(poly,(a,u*a,c))))]
        def restriction(param):
            cut = remove_common_factor([evaluate_on_curve(q,param,2) for q in conic_rows])
            row = remove_common_factor([evaluate_on_curve(f,param,3) for f in cubic_rows])
            return (*cut,row)
        moving = restriction(parameter)
        if i<2:
            other = restriction((u*b[0],u*b[1],1))
        else:
            # A_3 is a product of b3*d with a freely varying line through b3.
            secant = 19*x-y-56
            assert all(sp.rem(q,secant,x)==0 for q in conic_rows)
            fixed_point = evaluate_on_curve(secant,parameter,1)
            for known in (sp.Rational(1,3),sp.Rational(5)):
                fixed_point=fixed_point.exquo(poly(u-known))
            assert fixed_point.degree()==1
            t0 = -fixed_point.nth(0)/fixed_point.nth(1)
            assert evaluate_on_curve(L*B*m,parameter,4).eval(t0)
            other = (poly(1),poly(0),[poly(z.eval(t0)) for z in moving[2]])
        for a,b,_ in (other,moving):
            degree=max(a.degree(),b.degree())
            if degree:
                for boundary in (sp.Rational(-9250,281),sp.Rational(-178,41)):
                    f=a+boundary*b
                    assert f.degree()==degree and sp.gcd(f,f.diff()).degree()==0
        components.append((other,moving))
    return components


def rational(f,j):
    a = f.nth(j)
    return fmpq(int(a.p),int(a.q))


def norm_value(rows,t):
    matrices, dimensions = [],[]
    factor = fmpq(1)
    for a,b,row in rows:
        degree = max(a.degree(),b.degree())
        dimensions.append(max(degree,1))
        if degree==0:
            matrices.append([fmpq_mat([[rational(z,0)]]) for z in row])
            continue
        q=a+t*b
        leading=rational(q,degree)
        if not leading:
            return None
        mat=[[fmpq(int(i==j+1)) for j in range(degree)] for i in range(degree)]
        for i in range(degree):
            mat[i][-1]=-rational(q,i)/leading
        companion=fmpq_mat(mat)
        zero=(companion**0)*0
        matrices.append([sum((companion**j*rational(f,j) for j in range(f.degree()+1)),zero)
                         for f in row])
    axes=list(product(*[range(n) for n in dimensions]))
    for n,(a,b,row) in zip(dimensions,rows):
        if max(a.degree(),b.degree())>0:
            factor*=rational(a+t*b,n)**((len(axes)//n)*max(z.degree() for z in row))
    def entry(k,l):
        return fmpq_mat([[mat[j][k[i],l[i]] for j in range(3)]
                         for i,mat in enumerate(matrices)]).det()
    return factor*fmpq_mat([[entry(k,l) for l in axes] for k in axes]).det()


def interpolate(xs, ys):
    basis,result = fmpq_poly([1]),fmpq_poly([])
    for t,v in zip(xs,ys):
        result+=basis*((v-result(t))/basis(t))
        basis*=fmpq_poly([-t,1])
    return result


def residue(r):
    return int(r.p)*pow(int(r.q)%p,-1,p)%p


def good_model(pair):
    # Normalize the rows over the local ring at p before taking residues.
    den=sp.ilcm(*[int(v.q) for f in pair for v in f.all_coeffs()])
    scaled=[f*den for f in pair]
    content=reduce(sp.igcd,[int(v) for f in scaled for v in f.all_coeffs()])
    return [sp.Poly(f.as_expr()/content,u,modulus=p) for f in scaled]


def residual_factors(components):
    boundary=[fmpq_poly([9250,281]),fmpq_poly([178,41])]
    groups={}
    census=[]
    for selection in product((0,1),repeat=3):
        rows=[components[i][j] for i,j in enumerate(selection)]
        n=sp.prod(max(1,a.degree(),b.degree()) for a,b,_ in rows)
        bound=int(sum(n//max(a.degree(),b.degree())*max(z.degree() for z in row)
                      for a,b,row in rows if max(a.degree(),b.degree())>0))
        values=[]
        for t in range(bound+5):
            value=norm_value(rows,t)
            if value is not None:
                values.append((t,value))
        assert len(values)>=bound+2
        xs,ys=zip(*values)
        norm=interpolate(xs[:bound+1],ys[:bound+1])
        assert all(norm(t)==v for t,v in values) and norm.degree()==bound
        orders=[]
        for factor in boundary:
            order=0
            while norm%factor==0:
                order+=1
                norm//=factor
            orders.append(order)
        primitive=[int(a) for a in norm.numer().coeffs()]
        content=reduce(sp.igcd,map(abs,primitive))
        reduced=nmod_poly([v//content for v in primitive],p)
        assert reduced.degree()==norm.degree() and all(reduced(-z) for z in (234,152))
        for factor,_ in reduced.factor()[1]:
            groups.setdefault(tuple(map(int,factor.coeffs())),[]).append(selection)
        census.append((bound,*orders,norm.degree()))
    assert census==[(2,1,0,1),(7,4,2,1),(4,1,0,3),(14,6,4,4),
                    (4,1,0,3),(14,6,4,4),(8,1,0,7),(28,8,8,12)]
    return groups


def field_rank(matrix):
    r=0
    for j in range(len(matrix[0])):
        index=next((i for i in range(r,len(matrix)) if matrix[i][j]!=0),None)
        if index is None:
            continue
        matrix[r],matrix[index]=matrix[index],matrix[r]
        pivot=matrix[r]
        inverse=1/pivot[j]
        for row in matrix[r+1:]:
            if row[j]!=0:
                scale=row[j]*inverse
                row[j:]=[w-scale*v for w,v in zip(row[j:],pivot[j:])]
        r+=1
    return r


def field_cubics(rows,choice,ring,ctx,rho):
    all_rows=[]
    for i,k in enumerate(choice):
        a,b,forms=rows[i][k]
        degree=max(a.degree(),b.degree())
        height=max(z.degree() for z in forms)
        if degree==0:
            roots=[None]
        else:
            f=ring([ctx(int(a.nth(j)))+rho*int(b.nth(j)) for j in range(degree+1)])
            assert f!=0
            finite=f.roots()
            assert sum(e for _,e in finite)==f.degree()
            roots=[z for z,_ in finite]
            if f.degree()<degree:
                roots.append(None)
        evaluations=[]
        for point in roots:
            if point is None:
                evaluations.append([ctx(int(z.nth(height))) for z in forms])
            else:
                evaluations.append([ring([ctx(int(z.nth(j))) for j in range(z.degree()+1)])(point)
                                    for z in forms])
        all_rows.append(evaluations)
    def cross(a,b):
        return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
    for matrix in product(*all_rows):
        C=next((cross(a,b) for a,b in combinations(matrix,2) if any(cross(a,b))),None)
        assert C is not None
        if all(sum((v*w for v,w in zip(C,row)),ctx(0))==0 for row in matrix):
            scale=next(v for v in C if v)
            yield [v/scale for v in C]


def graph_ranks(ctx,rho,C):
    results=[]
    for layout in layouts:
        old=flags.data(False,False,layout)[1]
        evaluate=sp.lambdify((x,y),[L*B*m,B*q0,B*q1,m*K,*[L*g for g in cubics],*old],"math")
        matrix=[]
        for xx,yy in flags.test_points:
            h=evaluate(xx,yy)
            f=[ctx(h[0]),ctx(h[1])+rho*h[2],ctx(h[3]),sum((v*w for v,w in zip(C,h[4:7])),ctx(0))]
            quadrics=[f[a]*f[b] for a,b in flags.pairs]
            block=[[ctx(0)]*100 for _ in range(4)]
            for j,(a,b) in enumerate(flags.pairs):
                block[a][10*j:10*j+10]=[z*h[7+b] for z in quadrics]
                if a!=b:
                    block[b][10*j:10*j+10]=[z*h[7+a] for z in quadrics]
            matrix+=block
        results.append(field_rank(matrix))
    return results


def main():
    rows=curve_rows()
    groups=residual_factors(rows)
    reductions=[]
    for pair in rows:
        red=[]
        for a,b,forms in pair:
            aa,bb=good_model([a,b]); cc=good_model(forms)
            assert max(aa.degree(),bb.degree())==max(a.degree(),b.degree())
            assert max(f.degree() for f in cc)==max(f.degree() for f in forms)
            assert sp.gcd(aa,bb).degree()==reduce(sp.gcd,cc).degree()==0
            red.append((aa,bb,cc))
        reductions.append(red)
    number,geometric,parameters=0,0,0
    for factor,choices in groups.items():
        degree=len(factor)-1
        ctx=fq_default_ctx(p,2*degree)
        ring=fq_default_poly_ctx(ctx)
        rho=ring(list(factor)).roots()[0][0]
        distinct={}
        for choice in choices:
            for C in field_cubics(reductions,choice,ring,ctx,rho):
                distinct[tuple(map(str,C))]=C
        assert distinct
        for C in distinct.values():
            assert graph_ranks(ctx,rho,C)==[100,100]
        number+=len(distinct)
        geometric+=degree*len(distinct)
        parameters+=degree
    assert (len(groups),number,parameters,geometric)==(15,19,31,35)
    print("Eight exact norms, both boundary multiplicities, and 19 residue-field candidates checked.")
    print("Both old flag layouts have graph rank 100 for every candidate.")


if __name__=="__main__":
    main()
