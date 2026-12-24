"""Exact checks for the stable polygon systems and two elliptic fibrations."""
from fractions import Fraction as F
from itertools import product

import sympy as sp

from negative_polygons import polygon, ratio_chart, square_at_point


def verify_sections():
    # Eight forms on the pure curve restricted to the two skew lines.
    # Each row is in xX,xY,yX,yY. Work modulo both equations of the cluster.
    d,b,c,e,mu,tau = sp.symbols("d b c e mu tau",nonzero=True)
    ranks = []
    for sign in [-1,1]:
        e = sign
        K = sp.Matrix([
            [-e/d,0,0,-tau*(1-1/d)],
            [e,0,0,-tau*(1-d)],
            [0,0,0,-e/d],
            [0,0,0,e],
            [0,1,-1,0],
            [0,-1/d,1/d,0],
            [0,-e/d,-e/d**2,0],
            [0,-e,-e/d,0]])
        even = sp.Matrix([[1,0,0,mu+tau*e*(d-1)]])
        odd = sp.Matrix([[0,d*b-e*c,-d*b-e*c/d,0]])
        P,Q = K[4,:]+d*K[5,:],K[6,:]-K[7,:]/d
        assert P==Q==sp.zeros(1,4)
        assert (K[2,:]+K[3,:]/d)==P
        # Two even and one odd relations after the thick ones.
        even1 = K[0,:]+K[1,:]/d
        even2 = K[0,:]-K[1,:]/d+mu*(K[2,:]-K[3,:]/d)
        odd1 = b*(K[4,:]-d*K[5,:])+c*(K[6,:]+K[7,:]/d)
        assert all(sp.cancel(z)==0 for mat in [
            even1,even2+2*e*even/d,odd1-2*odd/d] for z in mat)
        assert sp.cancel(K.extract([4,6],[1,2]).det()+e*(1+d)/d**2)==0
        ranks.append(K.col_join(even).col_join(odd))
    # In particular two simultaneous collisions at d=1 cause no rank drop.
    for params in [(1,1,1,3,1),(1,1,3,0,1),(-4,1,-4,-5,1),
                   (2,1,0,2,1),(2,1,2,1,0),(1,1,1,1,0)]:
        d0,b0,c0,mu0,tau0 = params
        assert tau0*(d0**3*b0**2-c0**2)+d0*mu0*b0*c0
        mats=[mat.subs(dict(zip([d,b,c,mu,tau],params))) for mat in ranks]
        both = mats[0][:8,:].row_join(mats[1][:8,:])
        equations = sp.diag(*(mat[8:,:] for mat in mats))
        assert both.col_join(equations).rank()-equations.rank()==2
    print("The restrictions give the six relations, including the double clusters.")


def verify_harmonic():
    d,n = sp.symbols("d n",nonzero=True)
    alpha = -(d-1)**2/(4*d)
    assert sp.cancel(alpha/(alpha-1)-(d-1)**2/(d+1)**2)==0
    vals = [F(k) for k in range(-5,6)]+[None]
    count = 0
    inv = lambda x: None if x==0 else (F(0) if x is None else 1/x)
    scale = lambda x,c: None if x is None else c*x
    for d,m,n in product(map(F,[-4,-2,1,2,3]),vals,vals):
        if m is None and not n:
            continue
        if m is not None and n and d**3+d*m*n-n*n==0:
            continue
        row = polygon(d,m,n)
        assert row==polygon(1/d,scale(m,-1/d),inv(n))
        assert row==polygon(d,scale(m,-1),scale(n,-1))
        assert row==polygon(d,m,scale(inv(n),-d**3))
        assert (row.period==1)==(d==1 or m is None or (n is not None and n*n==-d**3))
        assert row.collisions==sum(
            m==-e*(d-1) or n in [e*d,-e*d**2] for e in [-1,1])
        if row.ratio not in (None,0,1,-1) and d!=1:
            assert row==ratio_chart(row.alpha2,row.ratio,row.product)
            assert square_at_point(row.ratio,row.product)==row.product*(row.a2-1)*(row.b2-1)
        count+=1
    print(count,"polygons checked against all parameter changes and both clusters.")


def verify_lattices():
    # Nodes are the component multiplicities. Remove one end met by the section.
    def configuration(weights, edges, determinant):
        matrix = -2*sp.eye(len(weights))
        for i,j in edges:
            matrix[i,j]=matrix[j,i]=matrix[i,j]+1
        assert matrix*sp.Matrix(weights)==sp.zeros(len(weights),1)
        assert weights[-1]==1
        assert abs(matrix[:-1,:-1].det())==determinant

    configuration([4,2,3,2,1,3,2,1],
                  [(0,1),(0,2),(2,3),(3,4),(0,5),(5,6),(6,7)],2)
    configuration([2,1,1,1,1],[(0,i) for i in range(1,5)],4)
    configuration([2]*5+[1]*4,
                  [(0,1),(1,2),(2,3),(3,4),(0,5),(0,6),(4,7),(4,8)],4)
    configuration([1,1],[(0,1),(0,1)],2)
    assert 2**2*4//2**2==4**2*2**2//4**2==4
    a,b,h,x = sp.symbols("a b h x")
    assert sp.cancel(a*b*(a*a-1)*(b*b-1)-a*b*(a*b-a/b)*(a*b-b/a))==0
    assert sp.cancel(sp.discriminant(x*(x-h)*(x-1/h),x)-(h-1/h)**2)==0
    print("Both fiber configurations and the discriminant four calculation agree.")


if __name__=="__main__":
    verify_sections()
    verify_harmonic()
    verify_lattices()
