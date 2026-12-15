"""Branch-preserving nodal quartics, exact over QQ[D, 1/D, b, c]."""
from itertools import product
from sympy import Matrix, Poly, cancel, eye, expand, kronecker_product, prod, symbols

D, b, c, h = symbols("D b c h")
t = symbols("t:4")
pivots = (1, 2, 3, 5, 6, 11)
assert __debug__


def polynomial(a, b, c, d, D):
    # Leading monomials of the four orbits in the nodal normal form.
    coeffs = {"0000": a, "2101": -D*a, "1210": D*a, "0121": D**2*a,
              "1012": -D**2*a, "2222": -D**3*a, "0011": b, "2112": -D*b,
              "1221": D*b, "1100": b/D, "0110": c, "2211": -D*c,
              "1122": -D**2*c, "1001": -c, "1111": d}
    return sum(v*prod(x**int(i) for x, i in zip(t, key)) for key, v in coeffs.items())


def cut(a, b, c, d, D):
    delta = (t[0]+D*t[3])*prod(t[i]-t[i+1] for i in range(3))
    terms = Poly(delta*polynomial(a, b, c, d, D), *t).as_dict()
    def value(w):
        return terms.get(w, 0)
    for w in product(range(5), repeat=4):
        assert cancel(value(w)-value(tuple(i % 4 for i in w)) *
                      prod(D**j for j in range(4) if w[j] == 4)) == 0
    return Matrix(16, 16, lambda i, j: value((i//4, i%4, j//4, j%4)))


def frame(D, b, c):
    R = Matrix.zeros(6, 16)
    for i, j in enumerate(pivots):
        R[i, j] = 1
    for i, row in enumerate((
        {4:-1, 14:D-1},
        {7:b/D-c, 8:-1, 10:c-c/D, 13:(c-b)/D, 15:D-1},
        {9:(1-D)/D, 12:-1/D},
        {7:-c, 8:-1, 10:c+b/D, 13:-b/D, 15:D},
        {9:-1}, {14:-1})):
        for j, v in row.items():
            R[i, j] = v
    return R


def Q(D, b, c):
    return polynomial(1, b, c, b**2/D-c**2, D)


def check():
    X = cut(1, b, c, b**2/D-c**2, D)
    Y = Matrix(16, 16, lambda i, j: X[4*(j % 4)+i//4, 4*(i % 4)+j//4])
    R = frame(D, b, c)
    U = R.subs({D:h**4, b:h**2*c, c:b/h**2}, simultaneous=True)
    S = U.copy()
    def weight(k):
        return k//4+k%4
    for i, j in product(range(6), range(16)):
        S[i, j] = cancel(S[i, j]*h**(weight(j)-weight(pivots[i]))).subs(h**4, D)
    for M, A, unit in ((X, R, -D**3), (Y, S, -1/D)):
        assert (M-A.T*M[pivots, :]).applyfunc(cancel).is_zero_matrix
        assert cancel(M.extract(pivots, pivots).det(method="domain-ge")
                      - unit*(D**2-b*c)**2) == 0
    d = symbols("d")
    M = cut(0, b, 1, d, b**2)
    assert Matrix(M[[2,8], :]).rank() == 1
    u = Q(h**4, b, c)
    shifted = [-h**3*t[3], t[0]/h, t[1]/h, t[2]/h]
    assert cancel(u.subs(dict(zip(t, shifted)), simultaneous=True)
                  - Q(h**4, h**2*c, b/h**2)) == 0
    inv = Q(D,b,c).subs({x:1/x for x in t}, simultaneous=True)
    assert cancel(prod(t)**2*inv + D**3*Q(1/D, c/D**2, b/D**2)) == 0
    triple = kronecker_product(R,eye(4)).col_join(kronecker_product(eye(4),S))
    for parity in (0, 1):
        cols = [j for j in range(64) if (j%4+(j//4)%4+j//16)%2 == parity]
        A = triple[:, cols]
        A = A[[j for j in range(48) if not A[j,:].is_zero_matrix], :]
        assert A.shape == (24,32)
        # Pivot locations only. Every determinant is checked symbolically.
        tests = [((0,0,2), D**2)] if parity == 0 else [
            ((0,0,2), (c*c-D)/D), ((2,1,3), (D*c-b)/D)]
        for v, expected in tests:
            B = A.subs(dict(zip((b,c,D),v)))
            J, I = B.rref()[1], B.T.rref()[1]
            assert len(J) == len(I) == 22
            assert cancel(A.extract(I,J).det(method="domain-ge")-expected) == 0
    print("PASS tensor, shifts and triple ranks")


def verify_graph():
    R = frame(D, b, c)
    u,x,y,z,v,p,q,r = symbols("u x y z v p q r")
    M = R*kronecker_product(Matrix([u,x,y,z]), Matrix([v,p,q,r]))
    assert M.subs({u:(b+c)/D, v:c+b/D, x:0, y:1, z:0,
                   p:0, q:1, r:0}).applyfunc(cancel).is_zero_matrix
    off = M.subs({u:x/z+z/x, v:x/z+D*z/x, y:1, q:1, p:x, r:z})
    assert cancel(off[1] - (1-D)*(1-x*z)*(z/x-c/D)) == 0
    assert cancel(off[3] - (x*z-1)*(x/z+D*z/x-c-b/D)) == 0
    edge = M.subs({u:0, v:0, y:0, q:0})[[1,3], :]
    left = edge.jacobian([p,r]).det()
    right = edge.jacobian([x,z]).det()
    discriminant = ((b+D)**2-D*(c+D)**2)*((b-D)**2-D*(c-D)**2)
    assert cancel(Poly(left.subs(z,1), x).discriminant()*D**4-discriminant) == 0
    assert cancel(left.subs(b,D*c)-(D-1)*(c*c-D)*x*z/D) == 0
    assert cancel(right.subs(b,c)-(D-1)*(c*c-D**2)*p*r/D**2) == 0
    assert cancel(expand(left).coeff(x,2)-(c-b/D)) == 0
    assert cancel(expand(right).coeff(p,2)-(b-c)/D) == 0
    # Two-jet after the four independent linear equations at the node.
    jet = {u:1,v:1,p:x,r:z/D,y:x**2-(b+c)*x*z/D+z**2,
           q:x**2-(b+D*c)*x*z/D**2+z**2/D}
    vals = M.subs(jet)
    for equation in vals[:4,:]:
        assert all(sum(mon) >= 3 for mon, val in Poly(equation,x,z).terms() if val)
    assert (vals[4:,:]-(D-1)*x*z/D**2*Matrix([[b,-D],[-D,c]])*
            Matrix([x,z])).applyfunc(cancel).is_zero_matrix
    print("PASS graph equations and embedded node jet")


if __name__ == "__main__":
    check()
    verify_graph()
