#!/usr/bin/env python3
"""All nonzero normal jets at an attached cusp: original support identities.

2026-12-03 / v1.  Uses the complete, everywhere polynomial original R1/R2
frames.  All projective charts are covered; no generic denominator in
u,v,g12,j is inverted.  The only reductions are s!=0 -> s=1 and the
explicit k!=0 chart in one projective boundary.  The line-stratum quartic
bound is reconstructed from the original 97x70 operator over QQ(k,u,zeta).
"""
from __future__ import annotations

import sympy as sp
import cubic_cone_genus_two_attached_general as src
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
from verify_cubic_cone_genus_two_attached_cusp_relations import relations


def schur(matrix,rows,columns):
    rest=[i for i in range(4) if i not in rows]
    pivot=matrix.extract(rows,columns)
    return (matrix.extract(rest,range(matrix.cols))-
        matrix.extract(rest,columns)*pivot.inv()*matrix.extract(rows,range(matrix.cols))).applyfunc(sp.expand)


def verify_support():
    data,_,_,L,_=relations(1)
    _,_,_,N,_=relations(2)
    a,b,c,d,e=data['variables']
    u,k,v,j,jet=src.u,src.g12,src.v,src.j,src.jet
    M=L.row_join(N).subs(jet,1)
    z,x,h=sp.symbols('z x h')
    # Nonzero normal jets are normalized without restricting the joint.
    new_parameters={jet:1,j:j/jet**2,k:jet*k,v:v/jet}
    weights=[jet**2,jet,jet**2,1,1]
    for f,weight in zip(data['inputs'],weights):
        target=f.subs(new_parameters,simultaneous=True)
        assert sp.cancel(f.subs(src.U,jet*src.U)-weight*target)==0

    affine=M.subs(d,1)
    assert affine.extract([0,1],[2,3]).det()==1
    R=schur(affine,[0,1],[2,3])
    Z=a+c+j
    assert sp.expand(R[0,4+23]-(k*Z**2-2*u*Z-a-j-v))==0
    assert sp.expand(R[1,4+23]-(-b+Z*(e-k*c+u-2)+(u+2)*c+v))==0
    A=k*z*z-2*u*z-j-v
    C=z-A-j
    P=A-z*z
    F=((k+2)*z-u+3)*P+2*z*(z*z+j)
    G=x*P-(z*z-C*C)
    coordinates={a:A,c:C,b:z*(x+1)+(u+2)*C+v,e:x+k*C-u+3}
    assert sp.expand(R[0,4+20].subs(coordinates,simultaneous=True)+F)==0
    assert sp.expand(R[1,4+20].subs(coordinates,simultaneous=True)+G)==0
    # P=0: F=2zq and z^2-C^2=q(2z-q), q=z^2+j.
    q=z*z+j
    assert sp.expand((z*z-(z-z*z-j)**2)-q*(2*z-q))==0
    zeta=sp.symbols('zeta')
    line={z:zeta,j:-zeta*zeta,v:k*zeta*zeta-2*u*zeta}
    assert sp.expand(P.subs(line,simultaneous=True))==0
    assert sp.expand(F.subs(line,simultaneous=True))==0
    assert sp.expand(G.subs(line,simultaneous=True))==0
    assert sp.expand((coordinates[b]-z*coordinates[e]).subs(line,simultaneous=True))==0

    # d=0,e=1.  Its pivots are units on the entire parameter space.
    boundary=M.subs({d:0,e:1},simultaneous=True)
    assert boundary.extract([0,2],[1,2]).det()==1
    B=schur(boundary,[0,2],[1,2])
    assert sp.expand(B[0,0]-((u-k*b)*(a+c)-a))==0
    forced={a:(u-k*b)*h,c:(1-u+k*b)*h}
    assert sp.expand(B[0,4+11].subs(forced,simultaneous=True)-h)==0
    B0=B.subs({a:0,c:0},simultaneous=True)
    assert sp.expand(B0[1,4+11]-P.subs(z,b))==0
    assert sp.expand(B0[1,0]+F.subs(z,b)-3*P.subs(z,b))==0

    # d=e=0,b=1.  k!=0 leaves only k=-1, a=c=0.
    boundary=M.subs({d:0,e:0,b:1},simultaneous=True)
    B=schur(boundary,[0,3],[0,2])
    assert sp.expand(B[1,3]+a+c)==0
    assert sp.expand(B[1,1].subs(c,-a)-(k*(3*a+1)+1))==0
    forced={a:-(k+1)/(3*k),c:(k+1)/(3*k)}
    assert sp.cancel(B[1,4+11].subs(forced,simultaneous=True)+(k+1)/3)==0
    B=schur(boundary.subs(k,0),[0,2],[0,1])
    assert B[1,4+11]==-1

    # d=e=b=0, including c=0.  These homogeneous identities require no
    # further chart divisions and retain u=-2,-3.
    boundary=M.subs({d:0,e:0,b:0},simultaneous=True)
    assert sp.expand(boundary.extract([1,2,3],[0,1,3]).det()-3*k*a**3)==0
    tri=boundary.subs(k,0)
    assert sp.expand(tri.extract([1,2,3],[0,3,4+9]).det()+
                     a**3*((u+2)*a+(u+3)*c))==0

    # All parameters where the base cubic vanishes identically.
    coeff=sp.Poly(F,z)
    assert sp.factor(coeff.nth(3))==k*(k+1)
    assert sp.expand(coeff.nth(2).subs(k,-1))==-6
    assert sp.expand(coeff.nth(2).subs(k,0)+3*(u+1))==0
    assert sp.expand(coeff.nth(1).subs({k:0,u:-1})-(8-2*v))==0
    assert sp.expand(coeff.nth(0).subs({k:0,u:-1})+4*(j+v))==0
    exceptional={k:0,u:-1,v:4,j:-4}
    assert sp.expand(F.subs(exceptional))==0
    assert sp.expand(G.subs(exceptional)-(2-z)*(x*z+8))==0
    conic_coordinates={a:2*z,b:0,c:4-z,d:1,e:4-8/z}
    assert sp.cancel((a+2*c-8*d).subs(conic_coordinates,simultaneous=True))==0
    assert sp.cancel((a*e-4*a*d+16*d*d).subs(conic_coordinates,simultaneous=True))==0
    assert sp.hessian(a*e-4*a*d+16*d*d,(a,d,e)).det()==-32
    return True


def restricted_operator(substitution,degree):
    data=src.model('cusp','general')
    data['inputs']=[sp.expand(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))-
        set(data['source_variables']),key=sp.default_sort_key))
    operator,powers,denominator,monomials=src.relation_operator(data,degree,with_kernel=False)
    assert denominator==1
    return data,operator,powers,monomials


def verify_quartic_bounds():
    zeta=sp.symbols('zeta')
    data,operator,_,_=restricted_operator({src.jet:1,src.j:-zeta*zeta,
        src.v:src.g12*zeta*zeta-2*src.u*zeta},4)
    cert={}
    rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=cert,native=True)
    assert operator.shape==(97,70) and cert['rank']==63 and len(rows)==7
    assert cert['original_operator_kernel_verified']
    print('Line incidence: original I4 rank 63, kernel 7; every original row PASS',flush=True)
    exceptional={src.jet:1,src.g12:0,src.u:-1,src.v:4,src.j:-4}
    for degree,expected_rank,expected_dimension in ((2,15,0),(3,33,2),(4,59,11)):
        data,operator,_,_=restricted_operator(exceptional,degree)
        assert not data['parameters']
        matrix=operator.to_DM()
        kernel=matrix.nullspace()
        assert kernel.shape[0]==expected_dimension
        assert operator.cols-expected_dimension==expected_rank
        assert (matrix*kernel.transpose()).is_zero_matrix
        print('Exceptional I'+str(degree),'rank',expected_rank,'kernel',expected_dimension,'PASS',flush=True)
    return True


if __name__=='__main__':
    verify_support()
    print('Affine Schur equations, every projective boundary and F=0 components PASS',flush=True)
    verify_quartic_bounds()
    print('Attached cusp, every nonzero normal jet: exact support/quartic certificate PASS',flush=True)
