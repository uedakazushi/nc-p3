#!/usr/bin/env python3
"""Uniform exclusion of the moving-jet Jordan families, 2026-12-03 / v1.

The base polar and e1-duality certificates are canonical generated data;
--regenerate-base reconstructs them from the original coefficient maps.
This driver always reconstructs the e2-duality certificates, checks the
finite residual exactly, and constructs extra QQ(a) certificates on the
three remaining cusp lines.  No scratch cache, floating-point root or
parameter sampling is used for an upper bound or for the final covering.
Requires SymPy, python-flint and the adjacent shared coefficient modules.
"""
from __future__ import annotations
import argparse,json,time
from pathlib import Path
import sympy as s
import verify_cubic_cone_genus_two_moving_jet_duality as duality
import verify_cubic_cone_genus_two_moving_jet_jordan as polar
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from cubic_cone_genus_two_moving_jet import input_chart,LAM as l,JET as a
HERE=Path(__file__).resolve().parent

def parse(value):
    if isinstance(value,str):
        return s.sympify(value.replace('lambda','lam'),locals={'lam':l,'a':a})
    return s.sympify(value)

def monic(value):
    return s.Poly(value,l,a).monic().as_expr()

def strip_excluded(poly,excluded):
    """Remove only factors vanishing on already excluded loci."""
    for h in excluded:
        assert h!=0
        while poly.degree()>0:
            g=poly.gcd(s.Poly(h,poly.gens[0],domain=poly.domain))
            if g.degree()==0:break
            poly=poly.exquo(g)
    return poly.monic()

def verified_gcd(f,g):
    # Exact Euclidean gcd, with divisibility checked in the same field.
    h=f.gcd(g)
    assert f.rem(h).is_zero and g.rem(h).is_zero
    return h

def algebraic_curve_gcd(f,basevar,var,df,ef,kind):
    """Intersect two opens on an irreducible vertical/horizontal curve."""
    p=s.Poly(f,basevar)
    assert p.is_irreducible
    if p.degree()==1:
        point=-p.nth(0)/p.nth(1)
        ds=s.Poly(s.prod(df).subs(basevar,point),var,domain=s.QQ)
        es=s.Poly(s.prod(ef).subs(basevar,point),var,domain=s.QQ)
    else:
        K=s.QQ.alg_field_from_poly(p,alias='theta')
        def cv(expr):
            pp=s.Poly(expr,var)
            coeff={key:K([s.QQ.convert(v) for v in s.Poly(value,basevar).all_coeffs()])
                   for key,value in pp.terms()}
            return s.Poly.from_dict(coeff,var,domain=K)
        ds=s.Poly(1,var,domain=K);es=s.Poly(1,var,domain=K)
        for q in df:ds*=cv(q)
        for q in ef:es*=cv(q)
    g=verified_gcd(ds,es)
    # a=1 is covered by the fixed-jet Jordan theorem.  The other
    # removed lines are outside the domain or matched-root exclusions.
    excluded=[var,var-1] if var==a or kind=='node' else [var]
    return strip_excluded(g,excluded)

def finite_residual(comparison,e2,kind):
    r=next(r for r in comparison['results'] if r['kind']==kind)
    pf=[parse(f) for f in r['remaining_polar_factors']]
    df=[parse(f) for f in r['remaining_duality_factors']]
    known=[a,l,l-1] if kind=='node' else [a,l]
    ef=[monic(f) for f,_ in s.factor_list(
        parse(e2['centre_determinant'])*parse(e2['symmetrizer_certificate']['determinant']),l,a)[1]]
    ef=[f for f in ef if f not in known]
    reports=[]
    for i,f in enumerate(pf):
        pl=s.Poly(f,l,a)
        if pl.degree(a)==0:
            g=algebraic_curve_gcd(f,l,a,df,ef,kind)
            out={'polar':str(f),'type':'vertical','residual_degree':g.degree(),
                 'residual':str(s.factor(g.as_expr()))}
        elif pl.degree(l)==0:
            g=algebraic_curve_gcd(f,a,l,df,ef,kind)
            out={'polar':str(f),'type':'horizontal','residual_degree':g.degree(),
                 'residual':str(s.factor(g.as_expr()))}
        elif pl.degree(a)==1:
            pp=s.Poly(f,a);q=pp.nth(1);r0=pp.nth(0)
            # At q=0, primitivity makes r0 nonzero, so the affine
            # curve has no point.  Its other excluded loci are exact.
            assert s.Poly(s.gcd(q,r0),l).degree()==0
            ds=s.Poly(s.prod(s.resultant(f,h,a) for h in df),l)
            es=s.Poly(s.prod(s.resultant(f,h,a) for h in ef),l)
            g=verified_gcd(ds,es)
            excluded=[q,r0,q+r0,l]+([l-1] if kind=='node' else [])
            g=strip_excluded(g,excluded)
            out={'polar':str(f),'type':'rational_graph','residual_degree':g.degree(),
                 'residual':str(s.factor(g.as_expr()))}
        else:
            # The single remaining node curve is quadratic in a.
            # A common zero projects to a common resultant zero.
            dr=[s.Poly(s.resultant(f,h,a),l) for h in df]
            er=[s.Poly(s.resultant(f,h,a),l) for h in ef]
            assert all(not h.is_zero for h in dr+er)
            survivors=[];filtered=0;groebner_checks=0
            for j,d0 in enumerate(df):
                for k,e0 in enumerate(ef):
                    g=strip_excluded(verified_gcd(dr[j],er[k]),[l,l-1] if kind=='node' else [l])
                    if g.degree()==0:filtered+=1;continue
                    gb=s.groebner([f,d0,e0],a,l)
                    groebner_checks+=1
                    if len(gb.polys)==1 and gb.polys[0].is_one:continue
                    z=s.Symbol('z')
                    excluded=a*(a-1)*l*(l-1) if kind=='node' else a*(a-1)*l
                    gb2=s.groebner(list(gb)+[1-z*excluded],z,a,l)
                    if len(gb2.polys)==1 and gb2.polys[0].is_one:continue
                    survivors.append({'duality_e1_factor':j,'duality_e2_factor':k,
                                      'groebner_basis':[str(v) for v in gb2]})
            out={'polar':str(f),'type':'quadratic_curve','residual_pairs':survivors,
                 'resultant_filtered_pairs':filtered,'groebner_checks':groebner_checks,
                 'total_factor_pairs':len(df)*len(ef)}
        reports.append(out)
        print('RESIDUAL',kind,i,out.get('residual_degree',len(out.get('residual_pairs',[]))),flush=True)
    return {'kind':kind,'e2_exception_factors':[str(f) for f in ef],'polar_curve_reports':reports}

def projected_inputs(sections,centre,substitutions):
    pivot=next(i for i,q in enumerate(centre) if q)
    inputs=[]
    for j in range(5):
        if j==pivot:continue
        keys=sections[j].keys()|sections[pivot].keys()
        row={key:s.expand((sections[j].get(key,s.Integer(0))-
              s.Rational(centre[j],centre[pivot])*sections[pivot].get(key,s.Integer(0))).subs(substitutions))
             for key in keys}
        inputs.append({key:value for key,value in row.items() if value})
    return inputs

def cusp_line_cover(residual):
    reports=residual['polar_curve_reports']
    values=[s.Rational(-1,2),s.Rational(-3,2),s.Rational(-5,2)]
    # Every nonempty candidate is on these lines.  The sole horizontal
    # candidate is lambda=-5/2 and is already included in its vertical gcd.
    for r in reports:
        if r['residual_degree']==0:continue
        f=parse(r['polar'])
        if r['type']=='vertical':
            assert any(s.expand(f-(l-v))==0 for v in values)
        else:
            assert r['type']=='horizontal' and f==a+s.Rational(1,8)
            assert parse(r['residual'])==l+s.Rational(5,2)
    _,_,sections,kappa,_=input_chart('cusp',1)
    frame=polynomial_kernel(duality.linear_operator(sections,kappa),(l,a))
    assert frame.shape==(4,20)
    centres=[[0,1,1,0,0],[1,1,0,0,0]]
    output=[]
    for value in values:
        info=next(r for r in reports if parse(r['polar'])==l-value)
        remaining=s.Poly(parse(info['residual']),a,domain=s.QQ)
        if value==-s.Rational(5,2):assert remaining.eval(-s.Rational(1,8))==0
        report={'lambda':str(value),'initial_residual':str(s.factor(remaining.as_expr())),
                'certificates':[]}
        for centre in centres:
            L=s.Matrix(4,4,lambda u,v:sum(centre[k]*frame[v,5*u+k] for k in range(5))).subs(l,value)
            det=s.factor(L.det(method='domain-ge'));assert det!=0
            inputs=projected_inputs(sections,centre,{l:value})
            O=duality.ordinary_operator(inputs,kappa)
            relations=polynomial_kernel(O,(a,))
            assert relations.shape==(4,40)
            Sigma=duality.symmetrizer(relations)
            sc={};dual=polynomial_kernel(Sigma,(a,),certificate=sc)
            assert dual.shape==(0,16)
            sc['determinant']=s.factor(sc['determinant'])
            remaining=verified_gcd(remaining,s.Poly(det*sc['determinant'],a,domain=s.QQ)).monic()
            report['certificates'].append({'centre':centre,'centre_determinant':str(det),
                'symmetrizer_determinant':str(sc['determinant']),
                'rows':sc['rows'],'columns':sc['columns'],
                'remaining':str(s.factor(remaining.as_expr()))})
            if remaining.degree()==0:break
        assert remaining.degree()==0
        report['residual_degree']=0;output.append(report)
        print('PASS cusp line',value,'centres',len(report['certificates']),flush=True)
    return output

def without_timing(value):
    if isinstance(value,dict):return {k:without_timing(v) for k,v in value.items() if k!='seconds'}
    if isinstance(value,list):return [without_timing(v) for v in value]
    return value

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--regenerate-base',action='store_true',help='Reconstruct both original generic opens as well.')
    ap.add_argument('--json',type=Path)
    args=ap.parse_args();started=time.monotonic()
    if args.regenerate_base:
        pb={'results':[polar.verify(k) for k in ('node','cusp')]}
        db={'results':[duality.analyze(k,1) for k in ('node','cusp')]}
    else:
        pb=json.loads((HERE/'cubic_cone_genus_two_moving_jet_jordan_certificate.json').read_text())
        db=json.loads((HERE/'cubic_cone_genus_two_moving_jet_duality_certificate.json').read_text())
    comparison=polar.compare_opens(pb,db)
    e2=[duality.analyze(k,1,centre=[0,0,1,0,0]) for k in ('node','cusp')]
    results=[finite_residual(comparison,r,r['kind']) for r in e2]
    node=next(r for r in results if r['kind']=='node')
    for r in node['polar_curve_reports']:
        assert (r['residual_degree']==0 if 'residual_degree' in r else not r['residual_pairs'])
    cusp=next(r for r in results if r['kind']=='cusp')
    lines=cusp_line_cover(cusp)
    report={'version':1,'date':'2026-12-03',
            'scope':'Uniform exclusion for r=1,tau=2,roots0/1,Lambda=<u^2+a,u>,a!=0, Jordan gluing; node also lambda!=0.',
            'dependencies':['fixed-a=1 uniform Jordan exclusion','matched-root exclusion','hypothetical-window arbitrary-relations symmetrizer theorem'],
            'e2_duality_certificates':without_timing(e2),'finite_residual_checks':results,
            'cusp_line_certificates':lines,'conclusion':'PASS: no unresolved admissible parameter point in either Jordan family.'}
    if args.json:args.json.write_text(json.dumps(report,ensure_ascii=False,indent=2,
        default=lambda x:int(x) if isinstance(x,s.Integer) else str(x))+'\n')
    print('PASS uniform Jordan node and cusp; seconds',round(time.monotonic()-started,3),flush=True)
if __name__=='__main__':main()
