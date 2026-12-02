#!/usr/bin/env python3
"""Exact uniform certificates for two fixed-data Jordan gluing families.

2026-12-02 / v1. Requires Python 3, SymPy and python-flint. The compact JSON
contains polynomial syzygies, six residual quadratic relations, a polar
annihilator and two alternative tensor frames. Every identity and rank
certificate is regenerated; matrices from scratch caches are never read.
Univariate minor interpolation is exact: a proved determinant degree bound
is used, and all values are rational. No parameter sampling is used as an
upper bound. See the corresponding Jordan-family section for scope.
"""
from __future__ import annotations
import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import random
import flint
import sympy as s
import cubic_cone_genus_two_coefficients as c
import verify_cubic_cone_genus_two_joint_polar_special as p

l=s.symbols('lambda')
POLY=s.QQ.poly_ring(l)

def log(*args):
    print(*args,flush=True)

def load_matrix(data):
    M=s.zeros(*data['shape'])
    for i,j,coeff in data['entries']:
        M[i,j]=sum(s.Rational(x)*l**n for n,x in enumerate(coeff))
    return M

def dm(M):
    return M.to_DM().convert_to(POLY).to_dense()

def zero_product(A,B):
    assert dm(A).matmul(dm(B)).is_zero_matrix

def primitive(v):
    v=[s.cancel(x) for x in v]
    den=s.lcm([s.denom(x) for x in v]);v=[s.expand(x*den) for x in v]
    g=s.gcd(v)
    return [s.cancel(x/g) for x in v] if g else v

def symmetric_product(v,w,same):
    out=[]
    for i,j in c.PAIRS:
        for a,b in p.YP:
            q=v[5*i+a]*w[5*j+b]
            if a!=b:q+=v[5*i+b]*w[5*j+a]
            if not same:
                q+=w[5*i+a]*v[5*j+b]
                if a!=b:q+=w[5*i+b]*v[5*j+a]
            out.append(q)
    return primitive(out)

def datum(kind):
    t,U,V=c.t,c.U,c.V
    z=s.symbols('b0 b1 b2 d0 d2') if kind=='node' else s.symbols('b0 b2 b3 d0 d3')
    if kind=='node':
        b0,b1,b2,d0,d2=z
        DD=(s.Rational(1,2)-3*l)*d0-d2
        BB=(1+8*l)*b0+2*b1+4*b2+8*d0
        bb=b0+b1*t+b2*t**2+(l*b0+d0)*t**3
        dd=d0-((s.Rational(1,2)+4*l)*d0+2*d2)*t+d2*t**2+l*d0*t**3
    else:
        b0,b2,b3,d0,d3=z
        DD=(3+2*l)*d0/4-d3
        BB=(1+2*l)*b0+4*b2+8*b3+2*d0
        bb=b0+(l*b0+d0)*t+b2*t**2+b3*t**3
        dd=d0+l*d0*t-((1+2*l)*d0/4+2*d3)*t**2+d3*t**3
    f=((2*DD+BB)+(-DD-BB)*t)*U**2+bb*U*V+t**(1 if kind=='node' else 2)*dd*V**2
    g=[s.expand(s.diff(f,q)) for q in z]
    W=s.Matrix([[s.Poly(q,t,U,V).coeff_monomial(t**kk*U**(2-j)*V**j)
                 for j,kk in c.INPUT_KEYS] for q in g])
    sections=[{key:q for key,q in zip(c.INPUT_KEYS,W.row(i)) if q} for i in range(5)]
    kappa=[{(0,0):-1,(0,1):1},({(1,0):1,(1,3):1} if kind=='node' else {(1,0):1}),
           {(1,1 if kind=='node' else 2):1},{(1,2 if kind=='node' else 3):1}]
    # The five free coefficients occur with coefficient one in the section.
    assert len(W)==60
    return g,W,sections,kappa

def reduce_units(M,verbose=False):
 domain=s.QQ.poly_ring(l)
 rows={i:{j:domain.from_sympy(z) for j,z in enumerate(row) if z} for i,row in enumerate(M.tolist())}
 rows={i:r for i,r in rows.items() if r}
 cols={j:set(i for i,r in rows.items() if j in r) for j in range(M.cols)}
 cols={j:v for j,v in cols.items() if v}
 piv=[];start=0
 while True:
  candidates=[]
  for i,r in rows.items():
   for j,v in r.items():
    if domain.is_unit(v):candidates.append(((len(r)-1)*(len(cols[j])-1),len(r)+len(cols[j]),i,j))
  if not candidates:break
  _,_,i,j=min(candidates); p=rows[i][j];invers=domain.quo(domain.one,p)
  pivot={h:v*invers for h,v in rows[i].items() if h!=j}
  for h in list(cols[j]):
   if h==i:continue
   scale=rows[h].pop(j)
   for k,v in pivot.items():
    new=rows[h].get(k,domain.zero)-scale*v
    if new:
     rows[h][k]=new;cols.setdefault(k,set()).add(h)
    else:
     rows[h].pop(k,None);cols[k].discard(h)
   if not rows[h]:rows.pop(h)
  for k in rows[i]:cols[k].discard(i)
  rows.pop(i);cols.pop(j)
  cols={k:v for k,v in cols.items() if v}
  piv.append((i,j))
  if verbose and len(piv)%20==0:print('unitpiv',len(piv),'remain',len(rows),len(cols),'entries',sum(map(len,rows.values())),'time',0,flush=True)
 rr=sorted(rows);cc=sorted(cols)
 out=s.Matrix([[domain.to_sympy(rows[i].get(j,domain.zero)) for j in cc] for i in rr])
 if not rr:out=s.zeros(0,len(cc))
 return len(piv),out,piv,rr,cc

def interpolated_det(M,verbose=False):
 if M.rows==0:return s.Integer(1)
 pp=[[s.Poly(z,l) for z in row] for row in M.tolist()]
 rd=[max((p.degree() if not p.is_zero else -1 for p in row),default=0) for row in pp]
 cd=[max((pp[i][j].degree() if not pp[i][j].is_zero else -1 for i in range(M.rows)),default=0) for j in range(M.cols)]
 bound=min(sum(rd),sum(cd));assert bound>=0
 pol=[[flint.fmpq_poly([flint.fmpq(str(p.nth(i))) for i in range(max(0,p.degree())+1)]) if not p.is_zero else flint.fmpq_poly([0]) for p in row] for row in pp]
 if verbose:log('detinterpolation',M.shape,'degreebound',bound)
 vals=[flint.fmpq_mat([[p(x) for p in row] for row in pol]).det() for x in range(bound+1)]
 out=flint.fmpq_poly([0]);fall=flint.fmpq_poly([1]);factorial=1
 for n in range(bound+1):
  if n:fall*=flint.fmpq_poly([-(n-1),1]);factorial*=n
  out+=fall*(vals[0]/factorial)
  vals=[vals[i+1]-vals[i] for i in range(len(vals)-1)]
 for x in [bound+1,bound+3]:assert out(x)==flint.fmpq_mat([[p(x) for p in row] for row in pol]).det()
 ans=sum(s.Rational(str(v))*l**i for i,v in enumerate(out.coeffs()))
 return ans


def rank_gcd(M,expected,trials=5):
    """Exact selected maximal-minor gcd after globally invertible unit pivots."""
    units,R,_,_,_=reduce_units(M)
    if not R.rows or not R.cols:
        assert units==expected
        return s.Integer(1),{'rank':expected,'unit_pivots':units,'minors':[]}
    gcd=s.Integer(0);cert=[]
    for seed in range(trials):
        rng=random.Random(seed);rr=list(range(R.rows));cc=list(range(R.cols))
        rng.shuffle(rr);rng.shuffle(cc)
        ri,ci=c.modular_pivots(R.extract(rr,cc).subs(l,3))
        ri=[rr[i] for i in ri];ci=[cc[j] for j in ci]
        assert units+len(ri)==expected
        determinant=interpolated_det(R.extract(ri,ci))
        assert determinant!=0
        gcd=s.Poly(s.gcd(gcd,determinant),l).monic().as_expr()
        cert.append({'rows':ri,'columns':ci,'determinant_coefficients':
                     [str(x) for x in s.Poly(determinant,l).all_coeffs()]})
        if gcd==1:break
    return gcd,{'rank':expected,'unit_pivots':units,'minors':cert}

def minor_coefficients(frame):
    h=frame.rows; m=frame.cols//5
    tensors=[s.Matrix(m,5,list(frame.row(i))) for i in range(h)]
    pairs=list(combinations_with_replacement(range(h),2));rows=[]
    for i,j in combinations(range(m),2):
        for a,b in combinations(range(5),2):
            row=[]
            for v,w in pairs:
                q=tensors[v][i,a]*tensors[w][j,b]-tensors[v][i,b]*tensors[w][j,a]
                if v!=w:q+=tensors[w][i,a]*tensors[v][j,b]-tensors[w][i,b]*tensors[v][j,a]
                row.append(s.expand(q))
            if any(row):rows.append(row)
    return s.Matrix(rows)

def check_family(kind,data):
    g,W,sections,kappa=datum(kind)
    B,A=p.operators(sections,kappa)
    V=load_matrix(data['linear_basis'])
    residual=load_matrix(data['residual_quadratic_basis'])
    T=load_matrix(data['polar_annihilator'])
    assert V.shape==(4,20) and residual.shape==(6,150)
    zero_product(B,V.T)
    for name,M,rank in [('input',W,5),('linear',B,16),('linear_frame',V.T,4)]:
        gg,_=rank_gcd(M,rank);assert gg==1
    sb=[symmetric_product(list(V.row(i)),list(V.row(j)),i==j)
        for i,j in combinations_with_replacement(range(4),2)]
    decomposition=s.Matrix(sb).col_join(residual).T
    zero_product(A,decomposition)
    bg,bcert=rank_gcd(decomposition,16,trials=100);assert bg==1
    ag,acert=rank_gcd(A,134)
    # D(C)=C L^t+L C^t contains every polar derivative of a symmetric product.
    D=s.zeros(50,16)
    for i,(a,b) in enumerate(c.PAIRS):
        for j in range(5):
            for u in range(4):
                for w in range(4):
                    D[5*i+j,4*u+w]=(V[w,5*b+j] if a==u else 0)+(V[w,5*a+j] if b==u else 0)
    zero_product(T,D)
    R=s.Matrix.hstack(*[p.hessian(list(residual.row(i))) for i in range(6)])
    Z=dm(T).matmul(dm(R)).to_Matrix()
    zg,zcert=rank_gcd(Z,data['residual_polar_rank'])
    combined=s.Integer(0);frames=[]
    for encoded in data['polar_tensor_frames']:
        frame=load_matrix(encoded)
        assert frame.cols==30 and frame.rows==30-data['residual_polar_rank']
        zero_product(Z,frame.T)
        M=minor_coefficients(frame)
        mg,mcert=rank_gcd(M,frame.rows*(frame.rows+1)//2)
        combined=s.gcd(combined,mg);frames.append(mcert)
    total=s.Poly(ag*zg*combined,l).sqf_part().monic().as_expr()
    expected=(l*(l*l-1)*(4*l*l-1)*(4*l+1)*(2*l*l-1)*(63*l-524)
              if kind=='node' else l*(l+2)*(2*l+5)*(4*l-1)*(4*l+9)*(2*l-1)*(2*l+1))
    assert s.rem(expected,total,l)==0
    log(kind,'quadratic minor gcd:',s.factor(ag))
    log(kind,'polar minor gcd:',s.factor(zg))
    log(kind,'two-minor coefficient gcd:',s.factor(combined))
    log(kind,'exception support:',s.factor(total))
    report={'kind':kind,'quadratic_rank':134,'polar_rank':data['residual_polar_rank'],
            'exception_polynomial':str(s.factor(total)),
            'quadratic_frame_rank':bcert,'quadratic_rank_certificate':acert,
            'polar_rank_certificate':zcert,'minor_span_certificates':frames}
    return V,Z,report

def check_rational_fibres(kind):
    values=([1,-1,s.Rational(-1,2),s.Rational(1,2),s.Rational(-1,4),s.Rational(524,63)]
            if kind=='node' else [0,-2,s.Rational(-5,2),s.Rational(1,4),s.Rational(-9,4),
                                  s.Rational(-1,2),s.Rational(1,2)])
    result=[]
    for value in values:
        if kind=='cusp' and value==s.Rational(1,4):
            from verify_cubic_cone_genus_two_joint_projection_duality import analyze
            answer=analyze('cusp',[value,1,0,value],name='jordan_quarter')
            result.append({'parameter':str(value),'criterion':'intrinsic module duality',
                           'symmetrizer_dimension':answer['constant_symmetrizer_dimension']})
            log(kind,value,'PASS intrinsic module duality')
        else:
            answer=p.analyze(kind,[value,1,0,value],'jordan_'+str(value))
            result.append({'parameter':str(value),'quadratic_dimension':answer['quadratic_dimension'],
                           'polar_rank':answer['residual_rank'],'criterion':answer['support_criterion']})
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind',choices=('node','cusp','all'),default='all')
    parser.add_argument('--opens-only',action='store_true',
                        help='Check only polynomial open certificates; do not claim full-family exclusion.')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    source=Path(__file__).with_name('cubic_cone_genus_two_joint_jordan_certificate.json')
    data=json.loads(source.read_text());assert data['schema_version']==1
    results=[]
    for kind in (('node','cusp') if args.kind=='all' else (args.kind,)):
        _,_,report=check_family(kind,data['families'][kind])
        if not args.opens_only:
            report['rational_fibres']=check_rational_fibres(kind)
            if kind=='node':
                from verify_cubic_cone_genus_two_joint_projection_duality import analyze_quadratic_jordan_node
                report['quadratic_fibres']=analyze_quadratic_jordan_node()
                log('node: PASS both roots of 2*lambda^2-1 by intrinsic duality and conjugation')
            report['conclusion']='Every admissible parameter of this fixed-data Jordan line is excluded from the stated actual-window branch.'
        else:
            report['conclusion']='Polynomial open certificate only; the listed special fibres were not run in this command.'
        results.append(report)
    if args.json:
        args.json.write_text(json.dumps({'date':'2026-12-02','version':1,
            'scope':'Two fixed-data Jordan gluing lines; no general Jordan-chart or AS-classification claim.',
            'opens_only':args.opens_only,'results':results},indent=2,default=str)+'\n')
    log('PASS: '+('polynomial open certificates; special fibres not run.' if args.opens_only
                 else 'all parameter values of the requested fixed-data Jordan families, including exceptional fibres.'))

if __name__=='__main__':
    main()
