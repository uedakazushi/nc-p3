"""Degree five interpolation and transverse ranks of the four sextic loci."""
import numpy as np
import sympy as s

import verify_double_site_singular_section as polar
from verify_double_site_sextics import evaluation
from verify_double_site_singular_section import fm
from verify_double_site_invertible import blocks


def quartics(inputs,E):
    from itertools import combinations_with_replacement as comb
    from verify_double_site_invertible import bracket
    F,eq,(A,B,C,D,P,R)=inputs
    M=P*R-bracket(A,C)
    forms=[M.det()-P.det()*R.det(),*(R*M.adjugate()*P.T-P.det()*R.det()*s.eye(2))]
    forms.extend((V*M*U-P*V.T*R*U).trace() for U in [A,C] for V in [B,D])
    # Raw degree-four monomials before reducing by the three equations.
    ts=[list(comb(range(8),j)) for j in range(5)]
    index={t:i for i,t in enumerate(ts[4])}
    mat=np.zeros((3*len(ts[2])+9,len(index)),dtype=np.int64)
    for j,t in enumerate(ts[2]):
        for i in range(8):
            for k in range(8):
                mat[3*j:3*j+3,index[tuple(sorted(t+(i,k)))]]+=E[:,i,k]
    xs=s.symbols('x:8')
    sub=dict(zip([*A[:3],*B[:3],*C[:3],*D[:3],*P,*R],s.Matrix(polar.W)*s.Matrix(xs)))
    for j,g in enumerate(forms):
        f=s.Poly(g.xreplace(sub),*xs,domain=s.ZZ)
        for exponents,coef in f.terms():
            t=tuple(i for i,a in enumerate(exponents) for _ in range(a))
            mat[-9+j,index[t]]=int(coef)%101
    # Verify nine independent classes and all 72 products modulo the equations.
    assert fm(mat[:-9]).rank()==105 and fm(mat).rank()==114
    cols={t:i for i,t in enumerate(comb(range(8),5))}
    Y=np.zeros((8*len(mat),len(cols)),dtype=np.int32)
    for j in range(8):
        I=[cols[tuple(sorted(t+(j,)))] for t in ts[4]]
        Y[j::8,I]=mat
    assert fm(Y[:-72]).rank()==336 and fm(Y).rank()==408
    print('PASS mod 101: nine quartics and 72 independent linear multiples.')


def interpolation(inputs):
    _,_,H,E=polar.gradient(*inputs,extended=True)
    quartics(inputs,E)
    tests=[]
    for i in (0,1):
        ev=[evaluation(polar.W,E,i,t,degree=5) for t in range(-1,22)]
        assert fm(ev[0]).rank()==5
        assert fm(np.hstack(ev[1:])).rank()==176
        tests.extend(ev)
    Z=np.hstack(tests)
    assert Z.shape==(456,368) and fm(Z).rank()==362
    for d,k in [(3,96),(4,216)]:
        Y=np.hstack([evaluation(polar.W,E,i,t,degree=d)
                     for i in (0,1) for t in range(-1,22)])
        assert fm(Y).rank()==k
    Q,k=fm(Z.T).nullspace()
    assert k==94
    G=polar.ar(Q)[:,:k].T
    assert fm(np.vstack([polar.mul(G,5,i) for i in range(8)])).rank()==375
    assert fm(H).rank()==242
    print('PASS mod 101: 176+176+5+5 independent conditions in degree five.')


def transverse(inputs):
    F,E,(A,B,C,D,P,R)=inputs
    variables=[*A[:3],*B[:3],*C[:3],*D[:3],*P,*R]
    dE=s.Matrix(E[:3]).jacobian(variables)
    J=s.Matrix([[0,1],[-1,0]])
    L=s.diag(1,-1)
    Z=s.Matrix([[2,3],[1,-2]])
    M=L*J

    def point(sub,codim):
        assert E.subs(sub).expand()==s.zeros(2)
        H=F.subs(sub)
        T=s.Matrix.hstack(*dE.subs(sub).nullspace())
        assert T.cols==17 and H.rank()==8
        left=s.Matrix.hstack(*H.T.nullspace()).T
        right=s.Matrix.hstack(*H.nullspace())
        U=s.Matrix.hstack(*[(left*F.diff(t).subs(sub)*right).reshape(64,1)
                            for t in variables])*T
        columns=U.rref()[1]
        assert len(columns)==codim
        g=s.symbols('g:'+str(codim))
        K=(U[:,list(columns)]*s.Matrix(g)).reshape(8,8)
        det=K.det(method='domain-ge')
        coef,factors=s.factor_list(det,*g)
        assert coef and len(factors)==1
        q,m=factors[0]
        assert m==4 and s.Poly(q,*g).total_degree()==2
        assert s.hessian(q,g).rank()==codim
        print('PASS over Q: tangent rank and Hessian rank',codim)

    for h,Y,V,U,K in [(0,B,D,P,R),(1,A,C,R,P)]:
        fix=dict(zip(U,[0,1,0,0]))
        fix[Y[h,1-h]]=fix[V[h,1-h]]=0
        unknown=[K[0,0],K[1,0],K[1,1]]
        sol,=s.solve(list(E.subs(fix)),unknown,dict=True)
        w={x:s.Integer(j+1) for j,x in enumerate(variables)}
        w.update(fix)
        w.update({x:v.subs(w) for x,v in sol.items()})
        point(w,3)
        matrices=[Z,L,Z,M,s.eye(2),J] if h==0 else [L,Z,M,Z,J,s.eye(2)]
        point(dict(zip(variables,[entry for j,H in enumerate(matrices)
                                  for entry in H[:3 if j<4 else 4]])),4)


if __name__=='__main__':
    inputs=blocks()
    interpolation(inputs)
    transverse(inputs)
