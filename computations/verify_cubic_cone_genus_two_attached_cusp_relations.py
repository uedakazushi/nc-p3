#!/usr/bin/env python3
"""Uniform original R1/R2 and the three-generator bound at an attached cusp.

2026-12-03 / v1.  All five parameters u,v,g12,j,s are retained.  The
constructor imposes the genuine (2,3)-jet directly; this script never
specializes a distinct-mother operator or reads a cached relation frame.

R1 has an original constant maximal minor.  R2 has two original maximal
minors generating the unit ideal, witnessed by 1=(1+g12*s)-s*g12.
A unimodular coefficient-column change produces a polynomial frame on
the entire parameter space, including g12=s=j=0.  Every frame vector is
checked against every coefficient of the ORIGINAL operator.

The final locus is the rank <= 1 locus of the complete degree <= 2
relations.  The full source's three-generator locus is contained in it;
equality with the full source is not asserted without an actual-window
low-degree presentation hypothesis.
"""
from __future__ import annotations

from functools import lru_cache
import sympy as sp
import cubic_cone_genus_two_attached_general as src

R1_PAIRS=[(21,0),(6,5),(18,18),(0,9),(1,6),(4,8),(13,2),(20,15),
          (12,10),(9,7),(10,13),(16,12),(5,11),(8,16),(11,3),(7,19)]
R2_PAIRS=[(47,0),(41,2),(46,45),(29,9),(18,15),(0,29),(1,23),(2,20),
          (40,30),(42,57),(6,28),(9,16),(14,27),(7,22),(23,17),(36,42),
          (45,3),(8,19),(34,32),(28,39),(44,48),(10,59),(43,12),(19,58),
          (16,18),(11,53),(12,50),(15,37),(38,33),(39,46),(21,49),(26,40),
          (17,31),(22,10),(20,52),(13,21)]


@lru_cache(None)
def relations(degree):
    """Return (data, original operator, polynomial frame, evaluation, cert)."""
    if degree not in (1,2):raise ValueError(degree)
    data=src.model('cusp','general')
    original,powers,denominator,monomials=src.relation_operator(data,degree)
    assert denominator==1
    change=sp.eye(original.cols)
    if degree==2:change[35,21]=src.jet
    transformed=original*change
    work=transformed.copy()
    pairs=R1_PAIRS if degree==1 else R2_PAIRS
    remaining_rows=list(range(work.rows));remaining_columns=list(range(work.cols))
    pivots=[]
    for row,column in pairs:
        pivot=sp.expand(work[row,column])
        assert pivot in (sp.Integer(-1),sp.Integer(1)),(degree,row,column,pivot)
        pivots.append(pivot)
        remaining_rows.remove(row);remaining_columns.remove(column)
        for i in remaining_rows:
            scale=work[i,column]/pivot
            if not scale:continue
            for q in remaining_columns:
                work[i,q]=sp.expand(work[i,q]-scale*work[row,q])
            work[i,column]=0
    assert all(work[i,q]==0 for i in remaining_rows for q in remaining_columns)
    frame=sp.zeros(len(remaining_columns),original.cols)
    for q,column in enumerate(remaining_columns):
        frame[q,column]=1
        for (row,pivot_column),pivot in zip(pairs[::-1],pivots[::-1]):
            frame[q,pivot_column]=sp.expand(-sum(work[row,z]*frame[q,z]
                for z in range(original.cols) if z!=pivot_column)/pivot)
    # Return to the original coefficient coordinates before checking.
    frame=frame*change.T
    assert (original*frame.T).applyfunc(sp.expand).is_zero_matrix
    assert frame.rows==(4 if degree==1 else 24)
    # The inverse change is also polynomial, so the identity free block
    # certifies independence on every geometric fibre, not just generically.
    inverse=sp.eye(original.cols)
    if degree==2:inverse[35,21]=-src.jet
    assert frame*inverse.T[:,remaining_columns]==sp.eye(frame.rows)
    count=len(powers)
    matrix=sp.Matrix(4,frame.rows,lambda i,q:sp.expand(sum(
        frame[q,count*i+z]*sp.prod(data['variables'][x] for x in indices)
        for z,indices in enumerate(powers))))
    certificate=dict(rank=len(pairs),pivots=pairs,pivot_values=pivots,
        transformed_maximal_minor=sp.prod(pivots),free_columns=remaining_columns,
        original_operator_kernel_verified=True,complete_on_entire_parameter_space=True,
        original_monomials=monomials,input_powers=powers)
    return data,original,frame,matrix,certificate


def verify_rank_one_locus():
    data,_,_,L,_=relations(1)
    _,_,_,N,_=relations(2)
    a,b,c,d,e=data['variables']
    h,k,l,j,eta=src.u,src.g12,src.v,src.j,src.jet
    Q=a+c+j*d
    T=h*h-3*h+k*l+3
    assert (L[:,2]-sp.Matrix([3*k*d,d,-T*d+e,-k*b+(T-1)*d+(h-1)*e])).applyfunc(sp.expand).is_zero_matrix
    assert (L[:,3]-sp.Matrix([-eta*d,0,-Q,c])).applyfunc(sp.expand).is_zero_matrix
    assert L[0,:].subs(d,0)==sp.Matrix([[b,e,0,0]])
    assert (L[1,:].subs(d,0)-sp.Matrix([[h*(a+c)-a,k*(a+c),0,0]])).applyfunc(sp.expand).is_zero_matrix
    # d=0: the two last columns force either an impossible rank-two point
    # Pb, or b=e=k=0, a+c=1, (a,c)=(h,1-h).
    Pb=L.subs({a:0,b:1,c:0,d:0,e:0,k:0},simultaneous=True)
    assert sp.expand(Pb.extract([0,2],[0,1]).det())==1
    candidate=L.subs({a:h,b:0,c:1-h,d:0,e:0,k:0},simultaneous=True)
    assert sp.expand(candidate.extract([2,3],[0,3]).det())==-3*h**3
    # Hence h=0 and the only remaining point is Pc.  An original quadratic
    # relation gives an additional independent relation there.
    Pc={a:0,b:0,c:1,d:0,e:0,h:0,k:0}
    combined=L.row_join(N).subs(Pc,simultaneous=True)
    assert sp.expand(combined.extract([1,2],[3,4+9]).det())==1
    # d=1: column 2 has second coordinate one; column 3 then forces
    # eta=c=0 and a=-j.  The first and third rows of column 1 determine e,b.
    point={eta:0,a:-j,b:(3-h)*j*k+(h+3)*l,c:0,d:1,
           e:-2*h*h-6*h-j*k*k-k*l}
    M=L.subs(point,simultaneous=True).applyfunc(sp.expand)
    P=sp.expand((l+j*k)**2+4*j*h*h)
    assert (M[:,0]-j*M[:,2]).applyfunc(sp.expand)==sp.Matrix([0,0,P,(h+2)*P]).applyfunc(sp.expand)
    assert M[:,1]==sp.Matrix([0,0,0,k*P]).applyfunc(sp.expand)
    assert M[:,3]==sp.zeros(4,1)
    MN=N.subs(point,simultaneous=True)
    remainders=(MN-M[:,2]*MN[1,:]).applyfunc(sp.expand)
    # P is monic in l.  Polynomial division introduces no parameter divisor.
    for value in remainders:
        assert sp.rem(value,P,l)==0
    # The linear determinant is not the zero polynomial at any parameter.
    assert sp.expand(L.subs({c:0,d:0,e:0}).det()+k*k*a*a*b*b)==0
    tri=L.subs(k,0)
    assert sp.expand(tri.subs({b:0,c:0,d:0}).det()+(h-1)**2*a*a*e*e)==0
    assert sp.expand(tri.subs({a:0,b:0,d:0}).det()+h*h*c*c*e*e)==0
    return True


def verify_normal_jet_change():
    """Actual coefficient/jet transformation, including a noncentered q."""
    alpha,beta,m,n,A0,A1,Bprime,eta=sp.symbols('alpha beta m n A0 A1 Bprime eta')
    A=A0+A1
    # q=U^2-mUV+nV^2 and the normal remainder eta*U modulo constants.
    old_Bprime=eta*A-m*(2*A+A1)
    new_A=alpha**2*A
    new_A1=alpha**2*A1
    new_m=(m-2*beta)/alpha
    new_Bprime=alpha*old_Bprime+2*alpha*beta*(2*A+A1)
    assert sp.cancel(new_Bprime+new_m*(2*new_A+new_A1)-(eta/alpha)*new_A)==0
    assert sp.cancel(new_m.subs(beta,m/2))==0
    # The added t^2 A terms have no coefficients of t^0 or t^1; the
    # general cusp joint therefore changes by the same triangular matrix.
    T=sp.Matrix([[alpha,0],[beta,1]])
    G=sp.Matrix([[src.u,src.g12],[src.v,-src.u]])
    Gnew=(T*G*T.inv()).applyfunc(sp.cancel)
    assert sp.trace(Gnew)==0
    assert sp.cancel(Gnew[0,1]-alpha*src.g12)==0
    return True


if __name__=='__main__':
    for degree in (1,2):
        _,operator,frame,_,cert=relations(degree)
        print('R'+str(degree),'original',operator.shape,'rank',cert['rank'],
              'kernel',frame.rows,'unit minor after unimodular change',
              cert['transformed_maximal_minor'],'PASS',flush=True)
    verify_rank_one_locus()
    print('Complete low-degree rank-one locus and source D3 bound PASS',flush=True)
    verify_normal_jet_change()
    print('General joint conjugation and true normal-jet centering PASS',flush=True)
