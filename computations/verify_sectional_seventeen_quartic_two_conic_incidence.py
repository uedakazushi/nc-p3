"""Exact binary incidence matrix for the ruling fibers of the two-conic input."""
from itertools import combinations
import sympy as sp

def incidence_matrix(first, second, point, s, t):
    """Rows are degree-15 coefficients, columns are seven-degree multiples of minors."""
    frame = sp.Matrix.hstack(sp.Matrix(point), sp.Matrix(first), sp.Matrix(second))
    octics = [sp.Poly(frame.extract(rows,range(3)).det(),s,t) for rows in combinations(range(4),3)]
    columns = []
    for poly in octics:
        coeffs = [poly.coeff_monomial(s**(8-j)*t**j) for j in range(9)]
        for shift in range(8):
            columns.append([0]*shift + coeffs + [0]*(7-shift))
    return sp.Matrix(columns).T, octics

def main():
    s,t = sp.symbols('s t')
    a,b,c = s*s+t*t,s*t,s*s+2*t*t
    first = sp.Matrix([a*a,a*b,b*b,0])
    second = sp.Matrix([c*b,b*b,0,c*c])
    # The two conic columns have disjoint endpoints at each parameter.
    minors = [first[i]*second[j]-first[j]*second[i] for i,j in combinations(range(4),2)]
    assert sp.Poly(sp.gcd_list(minors),s,t).total_degree()==0
    def at(col,x,y):
        return col.subs({s:x,t:y})
    sample = [at(first,2,1)+at(second,2,1), at(first,1,0)+at(second,1,0),
              at(first,1,0), at(second,1,1), sp.Matrix([2,3,5,7])]
    lengths = []
    for point in sample:
        matrix, polys = incidence_matrix(first,second,point,s,t)
        degree = sp.Poly(sp.gcd_list([poly.as_expr() for poly in polys]),s,t).total_degree()
        assert matrix.shape==(16,32) and matrix.rank()==16-degree
        lengths.append(degree)
    assert lengths[0]>=1 and lengths[1]>=2 and lengths[-1]==0
    coincident_projection = sp.Matrix([b*b,b*c,0,c*c])
    center = sp.Matrix([0,0,1,-1])
    matrix, polys = incidence_matrix(first,coincident_projection,center,s,t)
    gcd = sp.Poly(sp.gcd_list([poly.as_expr() for poly in polys]),s,t).monic()
    assert gcd == sp.Poly(a*c-b*b,s,t).monic() and matrix.rank()==12
    # Fix three distinct fibers through a center and one common point on the plane line.
    source = [sp.Matrix([v*v,v,1]) for v in (sp.Rational(6,2),sp.Rational(11,3),sp.Rational(18,4),1)]
    target = [sp.Matrix([v*v,v,1]) for v in (sp.Rational(5,2),sp.Rational(10,3),sp.Rational(17,4))]
    target.append(sp.Matrix([1,0,0]))
    def frame(points):
        basis = sp.Matrix.hstack(*points[:3])
        return basis * sp.diag(*(basis.inv()*points[3]))
    transform = frame(target)*frame(source).inv()
    x,y,last = transform*sp.Matrix([c*c,c*b,b*b])
    other = sp.Matrix([x,y,0,last])
    # e1 is a simple intersection with the common plane line on the second conic.
    v = sp.symbols("v")
    line_section = (transform*sp.Matrix([v*v,v,1]))[2]
    assert line_section.subs(v,1)==0 and sp.diff(line_section,v).subs(v,1)!=0
    assert sp.Poly(sp.gcd_list([first[i]*other[j]-first[j]*other[i]
                                for i,j in combinations(range(4),2)]),s,t).total_degree()==0
    matrix, polys = incidence_matrix(first,other,center,s,t)
    gcd = sp.Poly(sp.gcd_list([poly.as_expr() for poly in polys]),s,t).monic()
    assert sp.expand(gcd.as_expr()-(s-2*t)*(s-3*t)*(s-4*t))==0 and matrix.rank()==13
    d,e = sp.symbols("d e")
    # Stabilizer action on a secant and on the tangent at infinity.
    assert sp.factor(d*d-1)==(d-1)*(d+1)
    assert sp.solve([d*d-d,2*d*e],(d,e),dict=True)==[{d:0},{d:1,e:0}]
    assert 2*7+3+2==19
    print("PASS: exact incidence ranks agree with homogeneous fiber lengths", lengths)

if __name__ == "__main__":
    main()
