"""Symbolic checks on the resonant data, Kummer surface and section group."""
from itertools import product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from negative_kummer import (fiber_profile, marking, pencil_point, resonant,
                             slice_point)


def verify_forms():
    c,A,B,C,X,Y,Z,r,s,t,v,a,b = sp.symbols("c A B C X Y Z r s t v a b")
    def field(M,z):
        return M[1,0]+(M[1,1]-M[0,0])*z-M[0,1]*z*z
    M = sp.Matrix([[Y/2,-X],[Z,-Y/2]])
    f = sp.Matrix([[B/2,-A],[C,-B/2]])
    e = sp.diag(sp.S.Half,-sp.S.Half)
    J = sp.Matrix([[0,0],[1,0]])
    assert sp.expand(field(M,r)-(X*r**2-Y*r+Z))==0
    assert sp.expand(field(f,s)-(A*s**2-B*s+C))==0
    assert field(e,r)==-r and field(J,s)==1
    exchange = sp.Matrix([[0,sp.I],[1,0]])
    shift = sp.diag(-sp.I,1)
    assert exchange*e*exchange.inv()==-e
    assert exchange*M*exchange.inv()==M.xreplace({X:-sp.I*Z,Y:-Y,Z:sp.I*X})
    assert -shift*M*shift.inv()==M.xreplace({X:sp.I*X,Y:-Y,Z:-sp.I*Z})
    ratio = -C*field(M,r)/(r*c)
    assert sp.expand(sp.discriminant(sp.cancel((ratio-t)*r),r)
                     -((Y*C/c-t)**2-4*X*Z*(C/c)**2))==0
    for p0,F,G,expected in [
        (0,(0,0,0),(0,0,0),(True,True,1)),
        (2,(0,0,0),(1,1,0),(True,False,1)),
        (1,(1,2,0),(1,0,0),(False,False,1)),
        (2,(0,0,1),(1,1,2),(False,False,2))]:
        assert resonant(p0,F,G)==expected
    print("Field signs, outer exchange, one shift, midpoint and period checked.")
    p = sp.diag(v,-v)
    chi,zeta,E = p.det(),f.det(),X*Z
    eta = sp.expand(((p+f).det()-chi-zeta)/2)
    assert sp.expand((p-a*f).det()-chi+2*eta*a-zeta*a*a)==0
    assert sp.expand((M-b*e).det()-E+(Y-b)**2/4)==0
    # The reduced branch locus in the base of the pencil.
    u1,u2,d1,d2 = sp.symbols("u1 u2 d1 d2")
    assert sp.factor((u1+u2)**2*d1*d2-(d1+d2)**2*u1*u2
                     -(u1*d1-u2*d2)*(u1*d2-u2*d1))==0
    w,z = B**2/(A*C),Y**2/E
    assert sp.cancel(4*eta**2/(chi*zeta)-4*w/(w-4))==0
    assert sp.cancel(4*Y**2/(Y**2-4*E)-4*z/(z-4))==0
    L0,Linf = 1/(4*v**2),1/(16*zeta*M.det())
    K = sp.Matrix([eta**2,zeta])*sp.Matrix([[Y**2,E]])
    recovered = sp.Matrix([chi*w/(w-4),1])*sp.Matrix([[z,1]])/(4*Linf*(4-z))
    assert (-1/(4*L0)-chi)==0
    assert (K-recovered).applyfunc(sp.cancel)==sp.zeros(2)
    for values in [(1,2,3,6),(1,-1,-1,1),(1,2,2,4)]:
        coord = pencil_point(3,values)
        assert slice_point(*marking(*coord))==coord
    print("Two discriminants, residues, collision condition and the inverse on the marked slice checked.")


def section_group(*extra):
    # Columns L,N,A00,A01,A10,A11,B00,B01,B10,B11.
    H = sp.eye(10)
    L,N = H.row(0),H.row(1)
    A,B = [[H.row(i+j) for j in range(4)] for i in (2,6)]
    rows = [A[0]]
    for S in (A,B):
        for i in range(2):
            rows.extend((L-S[2*i]-S[2*i+1],N-S[i]-S[i+2]))
    for i in extra:
        rows.append(L+N-A[0]-A[3]-B[i]-B[3-i])
    mat = sp.Matrix.vstack(*rows)
    D = smith_normal_form(mat,domain=sp.ZZ)
    torsion = tuple(abs(x) for x in D.diagonal() if abs(x)>1)
    return 10-mat.rank(),torsion


def verify_sections():
    for diag in ((),(0,),(1,),(0,1)):
        s = len(diag)
        target = ((2,(2,)),(1,(4,)),(0,(2,4)))[s]
        assert section_group(*diag)==target
        data = fiber_profile(*[(1,2),(1,1),(0,0)][s])
        assert (data.free_rank,data.torsion)==target
        assert 2*4+2*data.pairs+data.nodal==12
        assert 2*8+4*data.pairs+2*data.nodal==24
    # Complementary pairs over the bases arise from two bijections.
    for i,j in product(range(2),repeat=2):
        first = {i,3-i,4+j,7-j}
        second = {1-i,2+i,5-j,6+j}
        assert first.isdisjoint(second) and len(first|second)==8
    print("Integral section groups from Smith forms and Euler numbers 12 and 24 checked.")


if __name__=="__main__":
    verify_forms()
    verify_sections()
