"""Projective tests for the length-two marked contraction."""
from itertools import combinations
from random import Random
from functools import lru_cache
import sympy as sp
from flint import nmod_mat
from verify_double_site_odd_matrix import system,constant_matrix


def divisor_test():
    t = sp.Symbol('t')
    a = sp.Matrix([2,-3,-3,2,-1,-2,-2,-2,2,-3,2,2,1,-3])
    b = sp.Matrix([1,0,-3,-3,-3,-2,-2,1,1,-3,1,-2,2,2])
    c = sp.Matrix([-682,270,4,1203,134,1,989,-1260,754,738,82,82,246,246])
    d = sp.Matrix([-41419525262,16505581788,16179569124,24920718897,9513314070,
                   1745206806,100881133896,-18932144082,59525261268,35083011570,
                   -100276500684,45249606606,-72733719894,34912484184])
    vectors = (a+24540798*t*b,c+t*d)
    T = [sp.Matrix([[x,y],[z,-x]]) for v in vectors for x,y,z in (v[:3],v[3:6])]
    L = [sp.Matrix(2,2,l) for v in vectors for l in (v[6:10],v[10:14])]
    H = system(L,T)[0]  # Checks both matrix equations identically.
    det = sp.Poly(H.to_DM().det().as_expr(),t,domain=sp.QQ)
    assert det.degree()==32 and sp.gcd_list([det.as_expr()]+
           [det.diff((t,i)).as_expr() for i in range(1,5)]).is_number
    print("PASS: degree 32, no roots of multiplicity >= 5 over Qbar.")


def residues(rows):
    return nmod_mat(len(rows),len(rows[0]),[int(x) for row in rows for x in row],101)


def constant_tests():
    M = [(9,0,9,0),(-9,-3,3,0),(0,9,9,-3),(-7,-3,3,-6)]
    N = [(12,-24,-12,-24),(36,-36,12,36),(-12,12,24,36),(-19,-15,-12,-36)]
    P = [(-384,-384,-384,576),(192,192,384,576),(576,-576,192,384),(187,-927,466,192)]
    def data(i,j,k):
        return [i*sp.Matrix(2,2,m)+j*sp.Matrix(2,2,n)+k*sp.Matrix(2,2,p)
                for m,n,p in zip(M,N,P)]
    L = data(*sp.symbols('s t u'))
    assert sp.trace(L[0].T*L[2]-L[1]*L[3].T).expand()==0
    @lru_cache(None)
    def point(j,k):
        return constant_matrix(data(1,j,k))
    assert point(0,0).rank()==9
    pairs = list(combinations(range(16),2))
    rows = []
    for j in range(7):
        for k in range(7-j):
            B = point(j,k)
            rows.append([B[i,0]*B[n,d]-B[n,0]*B[i,d] for d in range(1,13)
                         for i,n in pairs])
    assert residues(rows).rank()==28
    rng = Random(123)
    minors = [(rng.sample(range(16),5),[0]+rng.sample(range(1,13),4)) for _ in range(40)]
    rows = []
    for j in range(19):
        B = point(j,0)
        rows.append([int(residues(B.extract(I,J).tolist()).det()) for I,J in minors])
    assert residues(rows).rank()==19
    U = sp.Matrix([[1,2],[3,4]])
    B = constant_matrix([sp.eye(2),sp.eye(2),U,U.T])
    assert B.rank()==3 and B[:,0].rank()==1
    print("PASS: ranks 9 and 3 over Q. Full spans 28 and 19 modulo 101.")


if __name__=="__main__":
    divisor_test()
    constant_tests()
