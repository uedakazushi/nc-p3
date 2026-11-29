"""Compute linear self-adjoint lifts on a plane and the collapsed kernel span."""
from sympy import Matrix, Poly, eye, symbols, zeros


def linear_lifts(matrix, coordinates):
    """Return a basis of D with D*N symmetric over the coefficient field."""
    basis = []
    for row in range(4):
        for col in range(4):
            for coord in coordinates:
                element = zeros(4)
                element[row, col] = coord
                basis.append(element)
    cubics = [(i,j,3-i-j) for i in range(4) for j in range(4-i)]
    columns = []
    for element in basis:
        product = element*matrix
        coefficients = []
        for row in range(4):
            for col in range(row):
                polynomial = Poly(product[row,col]-product[col,row], *coordinates)
                coefficients.extend(polynomial.coeff_monomial(m) for m in cubics)
        columns.append(Matrix(coefficients))
    equations = Matrix.hstack(*columns)
    return [sum((c*element for c,element in zip(vector,basis)), zeros(4))
            for vector in equations.nullspace()]


def collapsed_plane(first, second):
    """Test a length-three fiber over an algebraically closed field of char. zero."""
    identity = eye(3)
    def span(*matrices):
        return Matrix.hstack(*(m.reshape(9,1) for m in matrices)).rank()
    if span(identity,first,second) != 2:
        return None
    operator = first if span(identity,first)==2 else second
    if span(identity,operator,operator**2) != 2:
        return None
    return next(Matrix.hstack(*vectors) for _,_,vectors in operator.eigenvects()
                if len(vectors)==2)


if __name__ == "__main__":
    x,y,z = symbols("x y z")
    diagonal = Matrix.diag(x*x,y*y,z*z,(x+y+z)**2)
    change = eye(4)
    change[0,1] = 1
    net = change*diagonal*change.T
    lifts = linear_lifts(net,(x,y,z))
    assert len(lifts) == 12
    assert all((op*net-net*op.T).applyfunc(lambda p:p.expand()) == zeros(4)
               for op in lifts)
    for op in [Matrix.diag(3,3,7), Matrix([[2,1,0],[0,2,0],[0,0,2]])]:
        eigenspace = collapsed_plane(op,5*op+eye(3))
        assert eigenspace.rank()==2 and (op*eigenspace).rank()==2
    assert collapsed_plane(Matrix.diag(1,2,3),eye(3)) is None
    assert collapsed_plane(eye(3),2*eye(3)) is None
    print("PASS: cubic coefficient system and split/nonreduced length-three fiber operators")
