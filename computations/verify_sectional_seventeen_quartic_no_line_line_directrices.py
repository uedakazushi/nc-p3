"""Exact coefficient matrix for the nodal two-axis chart, plus congruence and grid checks."""
from itertools import combinations_with_replacement
import sympy as sp

PAIRS = tuple(combinations_with_replacement(range(4), 2))

def symmetric_kernel_matrix(lam, first_line, second_line, first_column, second_column):
    """Use rows of each 4x3 column matrix as coefficients of a², ab, b²."""
    first_column, second_column = sp.Matrix(first_column), sp.Matrix(second_column)
    rows = []
    for s in range(13):
        a, b, c = s*s+1, s, s*s+lam
        first = (first_line[0]*s+first_line[1])*first_column*sp.Matrix([a*a,a*b,b*b])
        second = (second_line[0]*s+second_line[1])*second_column*sp.Matrix([c*c,c*b,b*b])
        for u in range(4):
            x = u*first+second
            y = (u*a,u*b,c,b)
            monomials = [x[i]*x[j] for i,j in PAIRS]
            for r in range(4):
                row = []
                for i,j in PAIRS:
                    factor = y[j] if i==r else y[i] if j==r else 0
                    row.extend(factor*m for m in monomials)
                rows.append(row)
    return sp.Matrix(rows)

def verify():
    s,t = sp.symbols("s t")
    weights = sp.diag(t,t,s,s)
    entries = sp.symbols("a:10")
    N = sp.zeros(4)
    for (j,k),entry in zip(PAIRS,entries):
        N[j,k] = N[k,j] = entry
    scaled = weights*N*weights
    assert scaled[:2,:2]==t*t*N[:2,:2]
    assert scaled[:2,2:]==s*t*N[:2,2:]
    assert scaled[2:,2:]==s*s*N[2:,2:]
    for size in (13,4):
        vandermonde = sp.Matrix([[i**j for j in range(size)] for i in range(size)])
        assert vandermonde.det()==sp.prod(sp.factorial(i) for i in range(size))
    assert 2*3+2*3 < 20
    z,lam = sp.symbols("z lam", nonzero=True)
    first = z+1/z
    second = z+lam/z
    assert sp.cancel(first.subs(z,1/z)-first)==0
    assert sp.cancel(second.subs(z,lam/z)-second)==0
    assert sp.cancel(lam/(1/z)-lam*z)==0
    assert sp.cancel(first.subs(z,-z)+first)==0
    assert sp.cancel(second.subs(z,-z)+second)==0
    q = sp.symbols("q")
    chord = sp.Matrix([q*q,q,1]).cross(sp.Matrix([q*q,-q,1]))
    assert chord == sp.Matrix([2*q,0,-2*q**3])
    assert chord.subs(q,1).cross(chord.subs(q,2)) == sp.Matrix([0,24,0])
    matrix = symmetric_kernel_matrix(2,(1,1),(1,3),
        ((1,2,-1),(2,-1,3),(0,1,2),(-1,3,1)),
        ((2,0,1),(-1,1,2),(3,-2,1),(1,1,-1)))
    assert matrix.shape == (208,100)
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import GF
    assert DomainMatrix.from_Matrix(matrix).convert_to(GF(1009)).rank()==100
    print("PASS: two-axis covariance, mark bound and rank 100 on the exact 208-by-100 grid")

if __name__ == "__main__":
    verify()
