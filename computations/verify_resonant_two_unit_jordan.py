"""Exact resonant Jordan certificate over Q[a]/(a^4+1), with p arbitrary.

Build the two-cut differential before any elimination, reduce its entries in
K[p], and only then eliminate nonzero K-pivots.  No denominator a^8-1 is
specialized.  The nonzero root coefficient q is normalized to 1.
"""
from itertools import product
import sympy as sp
from verify_ore_two_unit_face_tangent import a,p,tangent_blocks

RANKS={(0,0):16,(0,1):24,(0,2):20,(0,3):8,(0,4):1,
       (1,0):24,(1,1):27,(1,2):16,(1,3):3,(2,0):20,
       (2,1):16,(2,2):5,(3,0):8,(3,1):3,(4,0):1}


def reduce_k(z):
    """Reduce an element of K[p]; division is allowed only by nonzero K."""
    num,den=sp.fraction(sp.cancel(z))
    assert not den.has(p)
    num=sp.rem(num,a**4+1,a)
    den=sp.rem(den,a**4+1,a)
    assert den!=0
    if den==1:return sp.expand(num)
    inverse=sp.invert(den,a**4+1,a)
    return sp.expand(sp.rem(num*inverse,a**4+1,a))


def eliminate_k_units(M):
    matrix=[[reduce_k(z) for z in row] for row in M.tolist()]
    rank=0
    while matrix and matrix[0]:
        choices=[(sp.count_ops(z),i,j,z) for i,row in enumerate(matrix)
                 for j,z in enumerate(row) if z and not z.has(p)]
        if not choices:break
        _,i,j,pivot=min(choices,key=lambda z:z[:3])
        inverse=reduce_k(1/pivot)
        assert reduce_k(pivot*inverse)==1
        rank+=1
        matrix[0],matrix[i]=matrix[i],matrix[0]
        for row in matrix:row[0],row[j]=row[j],row[0]
        matrix=[[reduce_k(matrix[i][j]-matrix[i][0]*matrix[0][j]*inverse)
                 for j in range(1,len(matrix[0]))] for i in range(1,len(matrix))]
    return rank,matrix


def verify_tangent():
    blocks,rows=tangent_blocks();total=0;unit_count=0
    for wt,indices in sorted(blocks.items()):
        rank,remainder=eliminate_k_units(sp.Matrix(rows[wt]))
        unit_count+=rank
        entries=[z for row in remainder for z in row if z]
        if entries:
            def contains(z):return any(reduce_k(e-z)==0 for e in entries)
            if wt==(0,1):
                assert rank==23
                assert contains(p) and contains(-a*(p-2*a))
                assert reduce_k(a*p-a*(p-2*a))==2*a**2
            elif wt==(1,1):
                assert rank==26
                assert contains(2*a-p) and contains(-2*a-p)
                assert reduce_k((2*a-p)-(-2*a-p))==4*a
            else:raise AssertionError(wt)
            for i,j in product(range(len(remainder)),repeat=2):
                for u,v in product(range(len(remainder[0])),repeat=2):
                    assert reduce_k(remainder[i][u]*remainder[j][v]-
                                    remainder[i][v]*remainder[j][u])==0
            rank+=1
        assert rank==RANKS[wt]
        total+=rank
        print(wt,'variables',len(indices),'rank',rank)
    assert unit_count==190 and total==192
    print('PASS: exact K[p] rank 192 for every p; affine tangent 64, projective tangent 63, with no parameter jump.')


def verify_q_membership_curve():
    D,r,b,c,A=sp.symbols('D r b c A',nonzero=True)
    d=D+(r-1)*b/c
    e=-c*(r+1)/(r*d)-b*r/(D*d)
    sigma=sp.Matrix([[d,0],[b,D]])
    tau=sp.Matrix([[1/(r*d),0],[e,r/D]])
    assert all(sp.cancel(v)==0 for v in sigma*tau-tau*sigma)
    assert sp.cancel(b-c*(d-D)/(r-1))==0
    assert sp.cancel(e-c*(1/(r*d)-r/D)/(r-1))==0
    assert sp.cancel(e.subs({r:1,D:a})+2*c/a+b/a**2)==0
    equations=sp.Matrix([A-D-(b/c)*(r-1),A*D-a**2])
    assert equations.subs({r:1,A:a,D:a})==sp.zeros(2,1)
    assert equations.jacobian([A,D]).det().subs({A:a,D:a})==2*a
    faces=[A*D**3/r,A*r**3/D,A/(D*r),1/(r*A**3*D)]
    # Generic diagonalization is quantum; AD=a^2 makes exactly the outer
    # pair coincide on an open neighborhood of the point (-1,1,1,-1).
    outer=sp.cancel((faces[0]-faces[3]).subs(A,a**2/D))
    num,_=sp.fraction(outer)
    assert sp.rem(num,a**4+1,a)==0
    assert sp.cancel(faces[1]/faces[2]-r**4)==0
    for face,target in zip(faces,[-1,1,1,-1]):
        num,_=sp.fraction(sp.cancel(face.subs({r:1,A:a,D:a})-target))
        assert sp.rem(num,a**4+1,a)==0
    print('PASS: smooth etale AD=a^2 curve, commuting Ore automorphisms, Jordan specialization and generic single nonunit repeated-face Q membership.')


if __name__=='__main__':
    verify_q_membership_curve()
    verify_tangent()
