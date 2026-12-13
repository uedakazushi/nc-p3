"""Independent scales in the Schur equations. Exact identities and a rank over F_1009."""
from itertools import combinations_with_replacement
import sympy as s
from verify_double_site_projection import blocks, minor_rank, residual


def scaling(inputs):
    F,_,(A,B,C,D,P,R)=inputs
    a,c,p,r,b,d=s.symbols('a c p r b d')
    sub={}
    for X,t in [(A,a),(B,b),(C,c),(D,d),(P,p),(R,r)]:
        sub.update({x:t*x for x in list(X)[:4 if X in (P,R) else 3]})
    H=F.xreplace(sub).expand()
    U,V,W,Z=H[:8,:8],H[:8,8:],H[8:,:8],H[8:,8:]
    def coeff(M,t):
        return M.applyfunc(lambda f:f.coeff(t))
    UA,UC=coeff(U,a),coeff(U,c)
    VD,WB=coeff(V,d),coeff(W,b)
    assert (U-a*UA-c*UC).expand().is_zero_matrix
    assert not (UA.free_symbols|UC.free_symbols)&{a,c,r,b,d}
    assert UA.subs(p,0).is_zero_matrix and UC.subs(p,0).is_zero_matrix
    # Scalar degrees of all four blocks.
    for M,weights in [(U,(a*p,c*p)),(V,(a*d,p*r,a*c)),
                      (W,(c*b,p*r,a*c)),(Z,(r*b,r*d))]:
        for f in M:
            assert not f or all(
                a**i*c**j*p**k*r**l*b**m*d**n in weights
                for i,j,k,l,m,n in s.Poly(f,a,c,p,r,b,d).monoms())
    # Rank upper bounds by exact polynomial row reduction over the fraction field.
    assert UA.row_join(VD).to_DM().rank()==4
    assert UC.col_join(WB).to_DM().rank()==4
    print('PASS over Q: four block weights and two rank-four identities.')


def plane(inputs):
    row=[0,2,1,0,1,3,1,3,2,1]
    _,L,Q,w,_,B,D=residual(inputs,row)
    _,L2,Q2,w2,*_=residual(inputs,[0,4,2]+row[3:])
    assert w==w2
    # (a,c,p)=(2,1,1); divide the new residual evaluated at 2R by 2.
    sub={r:2*r for r in w[:4]}
    assert (L2.xreplace(sub)-2*L).expand().is_zero_matrix
    Qc=(Q2.xreplace(sub)/2-Q).expand()
    Qa=Q-Qc
    x=s.Matrix(s.symbols('x:3'))
    phi=dict(zip(w,s.Matrix([[1,2,4],[-1,2,1],[5,4,2],[3,-4,7],[2,1,0]])*x))
    M=L.subs(phi)
    columns=[M.diff(t) for t in x]
    terms=[(i,j+3) for i in range(3) for j in range(6)]
    for h,Qpart in enumerate([Qa,Qc]):
        K=Qpart.subs(phi).expand().reshape(64,1)
        for i,j in combinations_with_replacement(range(3),2):
            columns.append(K.diff(x[i]).diff(x[j])/(1+(i==j)))
            terms.append((i,j,9+h))
    minor_rank(s.Matrix.hstack(*columns),terms,(291,291))


if __name__=='__main__':
    inputs=blocks()
    scaling(inputs)
    plane(inputs)
