#!/usr/bin/env python3
"""Two-variable Jordan gluing and moving double-centre jet plane.

2026-12-03 / v1.  The geometric data are r=1, tau=2, residual roots0/1,
Lambda=<u^2+a,u>, a!=0, G/A=[[lambda,1],[0,lambda]]. Node also requires
lambda!=0. Exact QQ(lambda,a) kernels and original polynomial maximal
minors prove exclusion on a specified nonempty open. No whole-plane or
exceptional-curve exclusion is inferred. All matrices are regenerated;
no scratch cache is read. Requires SymPy and python-flint.
"""
from __future__ import annotations
import argparse,json,time
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import flint
import sympy as s
import cubic_cone_genus_two_coefficients as c
import verify_cubic_cone_genus_two_joint_polar_special as p
import verify_cubic_cone_genus_two_joint_jordan as jo
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from cubic_cone_genus_two_moving_jet import input_chart
l,a=s.symbols('lambda a')
ctx=flint.fmpq_mpoly_ctx.get(['lambda','a']);zero=ctx.constant(0)

def cv(z):
    return ctx.from_dict({m:flint.fmpq(str(v)) for m,v in s.Poly(z,l,a).terms()})
def uncv(q):
    return s.Add(*(s.Rational(str(v))*l**m[0]*a**m[1] for m,v in q.terms()))
def dm(M):
    return M.to_DM().convert_to(s.QQ.poly_ring(l,a))
def zero_product(A,B):
    assert dm(A).matmul(dm(B)).is_zero_matrix

def datum(kind):
    return input_chart(kind,1)[:4]

def normalized_minors(frame):
 h=frame.rows;m=frame.cols//5
 ff=[[[cv(frame[v,5*i+j]) for j in range(5)] for i in range(m)] for v in range(h)]
 pairs=list(combinations_with_replacement(range(h),2));rows=[];contents=[];labels=[]
 for i,j in combinations(range(m),2):
  for u,v in combinations(range(5),2):
   row=[]
   for b,c in pairs:
    q=ff[b][i][u]*ff[c][j][v]-ff[b][i][v]*ff[c][j][u]
    if b!=c:q+=ff[c][i][u]*ff[b][j][v]-ff[c][i][v]*ff[b][j][u]
    row.append(q)
   nz=[q for q in row if q]
   if not nz:continue
   nz.sort(key=len);g=nz[0]
   for q in nz[1:]:
    if g.is_constant():break
    g=g.gcd(q)
   scaled=[q/g for q in row]
   lc=next(q for q in scaled if q).leading_coefficient();scaled=[q/lc for q in scaled];g*=lc
   assert all(x==y*g for x,y in zip(row,scaled))
   rows.append([uncv(q) for q in scaled]);contents.append(uncv(g));labels.append((i,j,u,v))
 return s.Matrix(rows),contents,labels

def verify(kind):
    start=time.monotonic();certificates={}
    def kernel(M,name):
        cert={};F=polynomial_kernel(M,(l,a),verbose=True,name=kind+':'+name,certificate=cert)
        certificates[name]=cert
        return F
    g,W,sections,kappa=datum(kind)
    # The five raw coefficients used as parameters give a diagonal
    # identity block after d0,d2/d3 have been multiplied by a.
    free_keys=([(1,0),(1,1),(1,2),(2,1),(2,3)] if kind=='node'
               else [(1,0),(1,2),(1,3),(2,2),(2,5)])
    assert W[:,[c.INPUT_KEYS.index(k) for k in free_keys]].det()==a*a
    B,A=p.operators(sections,kappa)
    V=kernel(B,'linear');K=kernel(A,'quadratic')
    assert V.shape==(4,20) and K.shape==(16,150)
    S=s.Matrix([jo.symmetric_product(list(V.row(i)),list(V.row(j)),i==j)
                for i,j in combinations_with_replacement(range(4),2)])
    zero_product(A,S.T)
    all_columns=S.col_join(K).T
    _,selected=c.modular_pivots(all_columns.subs({l:2,a:2}))
    assert selected[:10]==list(range(10)) and len(selected)==16
    residual=s.Matrix.hstack(*[all_columns.col(i) for i in selected[10:]]).T
    Q=S.col_join(residual).T
    assert kernel(Q,'quadratic_frame').rows==0
    zero_product(A,Q)
    D=s.zeros(50,16)
    for n,(i,j) in enumerate(c.PAIRS):
        for k in range(5):
            for u in range(4):
                for v in range(4):
                    D[5*n+k,4*u+v]=(V[v,5*j+k] if i==u else 0)+(V[v,5*i+k] if j==u else 0)
    T=kernel(D.T,'polar_annihilator');assert T.rows==34
    zero_product(T,D)
    for row in S.tolist():zero_product(T,p.hessian(row))
    R=s.Matrix.hstack(*[p.hessian(list(residual.row(i))) for i in range(6)])
    Z=dm(T).matmul(dm(R)).to_Matrix()
    F=kernel(Z,'polar_tensor')
    expected=2 if kind=='node' else 3
    assert F.shape==(expected,30)
    M,contents,labels=normalized_minors(F)
    assert kernel(M,'minor_span').rows==0
    cert=certificates['minor_span']
    restoring=s.prod(contents[i] for i in cert['rows'])
    assert restoring!=0
    # Multiplying the chosen normalized rows by their recorded contents
    # restores an original maximal minor of the complete minor matrix.
    cert['original_determinant']=s.Mul(cert['determinant'],restoring,evaluate=False)
    cert['selected_minor_labels']=[labels[i] for i in cert['rows']]
    cert['row_contents']=[contents[i] for i in cert['rows']]
    reports={}; factors={}
    for name,cert in certificates.items():
        operands=([cert['determinant']]+cert.get('row_contents',[]))
        local=[]
        for polynomial in operands:
            unit,pairs=s.factor_list(polynomial,l,a)
            assert unit!=0
            for factor,multiplicity in pairs:
                key=str(s.Poly(factor,l,a).monic().as_expr())
                factors[key]=s.Poly(factor,l,a).monic().as_expr()
                local.append({'factor':str(factor),'multiplicity':int(multiplicity)})
        reports[name]={key:cert[key] for key in ('rank','rows','columns','free_columns')}
        reports[name]['determinant_factors']=local
        reports[name]['frame_independent_on_nonzero_minor']=cert['frame_independent_on_nonzero_minor']
        if 'selected_minor_labels' in cert:reports[name]['selected_minor_labels']=cert['selected_minor_labels']
    good={l:s.Integer(2),a:s.Integer(2)}
    report={'kind':kind,'parameters':['lambda','a'],'input_conditions_verified':True,
            'linear_dimension':4,'quadratic_dimension':16,'symmetric_product_dimension':10,
            'residual_dimension':6,'polar_annihilator_rank':34,
            'polar_tensor_dimension':expected,'minor_span_rank':expected*(expected+1)//2,
            'open_exception_factors':sorted(factors),
            'minor_certificates':reports,
            'sample_2_2_in_recorded_open':all(f.subs(good)!=0 for f in factors.values()),
            'scope':'All centres excluded on the specified nonempty open; exceptional curves remain unresolved.'}
    print('PASS',kind,'polar',34,30,'kernel',expected,'minor rank',report['minor_span_rank'],'seconds',round(time.monotonic()-start,3),flush=True)
    print('EXCEPTION FACTORS',kind,report['open_exception_factors'],flush=True)
    return report

def compare_opens(polar,duality):
    """Exact common-component check; isolated intersections are retained."""
    def parse(value):
        if not isinstance(value,str):return s.sympify(value)
        return s.sympify(value.replace('lambda','lam'),locals={'lam':l,'a':a})
    def monic(value):
        return s.Poly(value,l,a).monic().as_expr()
    reports=[]
    for kind in ('node','cusp'):
        pr=next(r for r in polar['results'] if r['kind']==kind)
        dr=next(r for r in duality['results'] if r['kind']==kind and r['off_diagonal']==1)
        pf=[monic(parse(f)) for f in pr['open_exception_factors']]
        raw=parse(dr['centre_determinant'])*parse(dr['symmetrizer_certificate']['determinant'])
        df=[monic(f) for f,_ in s.factor_list(raw,l,a)[1]]
        known=[a,l,l-1] if kind=='node' else [a,l]
        common=[]
        for f in pf:
            for g in df:
                h=monic(s.gcd(f,g))
                if s.Poly(h,l,a).total_degree()>0:common.append(h)
        assert set(common)==set(known)
        remaining_p=[f for f in pf if f not in known]
        remaining_d=[f for f in df if f not in known]
        for f in remaining_p:
            for g in remaining_d:assert s.Poly(s.gcd(f,g),l,a).total_degree()==0
        report={'kind':kind,'off_diagonal':1,
                'common_curve_factors':[str(f) for f in known],
                'remaining_polar_factors':[str(f) for f in remaining_p],
                'remaining_duality_factors':[str(f) for f in remaining_d],
                'coprime_pairs_verified':len(remaining_p)*len(remaining_d),
                'residual_scheme':'V(product(remaining_polar_factors), product(remaining_duality_factors)); intersect with the admissible parameter domain',
                'conclusion':'The unresolved admissible parameter set is finite; isolated intersections are not excluded.'}
        reports.append(report)
        print('PASS',kind,'common curves',[str(f) for f in known],
              'remaining factor counts',len(remaining_p),len(remaining_d),
              'coprime pairs',report['coprime_pairs_verified'],flush=True)
    return {'version':1,'date':'2026-12-03','results':reports}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--kind',choices=('node','cusp','all'),default='all')
    parser.add_argument('--json',type=Path)
    parser.add_argument('--compare-duality',type=Path,help='Compare the stored polar certificate with an ordinary-duality certificate; do not recompute the polar operators.')
    parser.add_argument('--polar-certificate',type=Path,default=Path(__file__).with_name('cubic_cone_genus_two_moving_jet_jordan_certificate.json'))
    args=parser.parse_args()
    if args.compare_duality:
        report=compare_opens(json.loads(args.polar_certificate.read_text()),json.loads(args.compare_duality.read_text()))
        if args.json:args.json.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
        return
    results=[]
    for kind in (('node','cusp') if args.kind=='all' else (args.kind,)):
        results.append(verify(kind))
        if args.json:args.json.write_text(json.dumps({'version':1,'date':'2026-12-03','results':results},ensure_ascii=False,indent=2,default=lambda x:int(x) if isinstance(x,s.Integer) else str(x))+'\n')
if __name__=='__main__':main()
