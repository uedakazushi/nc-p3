"""Symbolic pivots of the four odd equations for both overlap charts."""

from itertools import product
from sympy import Matrix, eye, symbols


def verify():
    # Divide the four commutators by their eigenvalue differences.
    # All off-diagonal block multipliers can be taken independently nonzero.
    s, t, a, b, c, d, e, f, g, h = symbols("s t a b c d e f g h", nonzero=True)
    u, v = eye(2).columnspace()
    A, B, C, D = u*(u.T+s*v.T), v*v.T, u*u.T, v*(v.T+t*u.T)
    j, l = a*u*(v.T+t*u.T), b*(u+s*v)*u.T
    G, F = c*u*v.T, d*A
    m, k = e*u*v.T, f*v*v.T
    i, H = g*u*(v.T+t*u.T), h*v*v.T
    blocks = {name: [Matrix(2, 2, lambda r, q: symbols(f"{name}{idx}{r+1}{q+1}"))
                     for idx in (1, 2)] for name in "XYZT"}
    X, Y, Z, T = blocks.values()
    equations = {}
    for x, y, z in product(range(2), repeat=3):
        triple = f"{x+1}{y+1}{z+1}"
        equations[1, triple] = ((A*Z[y]-Z[y]*A)[x,z] + (j*T[z])[x,y] - (l*Y[x])[z,y])
        equations[2, triple] = ((C*T[z]-T[z]*C)[x,y] + (G*Z[y])[x,z] - (F*X[x])[y,z])
        equations[3, triple] = ((X[x]*B-B*X[x])[y,z] + (Y[y]*m)[x,z] - (T[z]*k)[x,y])
        equations[4, triple] = ((Y[y]*D-D*Y[y])[x,z] + (X[x]*i)[y,z] - (Z[z]*H)[y,x])
    # Independent projection check. Set each selected row to zero by solving
    # for its indicated coordinate, allowing only Laurent monomial pivots.
    from sympy import cancel
    reduced = {}
    for num, component, var in [
        (3, '112', 'Y111'), (3, '212', 'Y121'),
        (4, '112', 'Y112'), (4, '122', 'Y212'),
        (1, '211', 'Z121'), (1, '221', 'Z221'),
        (3, '121', 'T112'), (3, '221', 'T122'), (2, '112', 'Z122'),
        (2, '111', 'Y211'), (1, '121', 'X221'), (4, '221', 'Y221'),
        (3, '122', 'T212'), (2, '122', 'Z222'),
    ]:
        key = symbols(var)
        row = equations[num, component].xreplace(reduced).expand()
        pivot = row.coeff(key)
        assert key not in reduced and pivot.is_nonzero and not pivot.has(s, t)
        value = cancel(-row.subs(key, 0)/pivot)
        reduced = {k: x.subs(key, value) for k, x in reduced.items()}
        reduced[key] = value
    X111, X112, X121, X122, X212, Y222 = symbols("X111 X112 X121 X122 X212 Y222")
    Y111, Y121, Y112, Y212, Y211, X221, Y221 = symbols("Y111 Y121 Y112 Y212 Y211 X221 Y221")
    expected = [e*Y111+X112, e*Y121+X212, Y112+g*X111, Y212+g*X121,
                b*c*Y211+d*(X111+s*X121),
                a*(X221+t*X121)+f*b*(Y112+s*Y212),
                c*(Y221-t*(g*X221-Y211+Y222))+h*d*(X112+s*X122)]
    assert all(cancel(eq.xreplace(reduced)) == 0 for eq in expected)
    P, Q = a*d*e*h, b*c*f*g
    assert cancel(f*equations[2, '121'].xreplace(reduced)-(Q-1)*X121) == 0
    last = equations[4, '222'].xreplace(reduced).subs({s: 0, t: 0})
    assert cancel(a*b*c**2*f*last-(Q**2-P)*X111) == 0
    kernel = {v: 0 for pair in (X, Y) for mat in pair for v in mat}
    kernel.update({v: 0 for pair in (Z, T) for mat in pair for v in list(mat)[1:]})
    assert [r.xreplace(kernel).expand() for r in equations.values() if r.xreplace(kernel).expand()] == [
        a*t*T[0][0, 0], a*t*T[1][0, 0]-s*Z[0][0, 0], -s*Z[1][0, 0]]
    print("PASS: seven projection equations, two exceptional factors, adjacent kernel")

    rows = [
        (2, "121 122", "Z221 Z222"),
        (3, "121 122 222", "X121 Y211 Y221"),
        (1, "211 111", "Z121 Y111"),
        (2, "111", "X111"),
        (4, "112", "Y112"),
        (1, "121", "T122"),
        (3, "221", "X221"),
        (2, "211 212", "X211 X212"),
        (3, "112 212", "X112 Y121"),
        (4, "122 212", "Y212 Z212"),
        (2, "112", "Z122"),
        (4, "211 221", "Y122 Y222"),
        (1, "112 122", "Z111 Z211"),
    ]
    zero = {var: 0 for matrix in T for var in matrix if var != T[0][1,1]}
    zero.update({X[0][1,1]: 0, X[1][1,1]: 0, Z[0][0,1]: 0})
    assert len(zero) == 10
    for number, indices, names in rows:
        for triple, name in zip(indices.split(), names.split(), strict=True):
            var = symbols(name)
            value = equations[number, triple].xreplace(zero).expand()
            pivot = value.coeff(var)
            assert var not in zero and value == pivot*var and pivot.is_nonzero
            zero[var] = 0
    assert set(zero) == {var for pair in blocks.values() for matrix in pair for var in matrix}
    print("PASS: 22 symbolic nonzero pivots after fixing ten coordinates")

    # Diagonal case: impose the two zero cross columns of Z.
    # The original equations are polynomial; no division by s or t here.
    zero = {s: 0, t: 0}
    zero.update({z: 0 for matrix in Z for z in (matrix[0, 1], matrix[1, 0])})
    unknown = {x for pair in blocks.values() for matrix in pair for x in matrix}
    while True:
        previous = len(zero)
        for row in equations.values():
            value = row.xreplace(zero).expand()
            remaining = value.free_symbols & unknown
            if len(remaining) == 1:
                var, = remaining
                pivot = value.coeff(var)
                if pivot.is_nonzero and value == pivot*var:
                    zero[var] = 0
        if previous == len(zero):
            break
    projected = {var for pair in (X, Y) for matrix in pair for var in matrix}
    assert projected - zero.keys() == {matrix[1, 1] for matrix in X + Y}
    print("PASS: diagonal projection rank at most 4 + 4 = 8")



    # The extra relations in the geometric families, in the order
    # j,l,g,f,m,k,i,h of the off-diagonal coefficients.
    from sympy import cancel, factor
    # Recover the eight multipliers directly from the input of (3),(4).
    aa, cc, dd, bb, nn, uu, oo, vv = symbols("aa cc dd bb nn uu oo vv", nonzero=True)
    G0, H0, I0, F0, sigma, eta = symbols("G0 H0 I0 F0 sigma eta")
    da, db, dc, dd0 = aa-cc, dd-bb, nn-uu, oo-vv
    psi, theta, chi, omega = (Matrix([da,sigma]), Matrix([0,db]),
                               Matrix([dc,0]), Matrix([eta,dd0]))
    g0, h0, i0, f0 = G0*u*theta.T, H0*v*v.T, I0*u*omega.T, F0*chi*psi.T
    j0, m0 = -aa*i0/oo, -dd*g0/nn
    k0, l0 = -dd*h0.T/oo, -aa*f0.T/nn
    factors = [-aa*I0*dd0/(oo*da), -aa*F0*dc/nn, G0*db/dc, F0*da,
               -dd*G0/nn, -dd*H0/(oo*db), I0, H0/dd0]
    replace = {s:sigma/da, t:eta/dd0, **dict(zip((a,b,c,d,e,f,g,h),factors))}
    for scaled, raw in zip((j,l,G,F,m,k,i,H),
                           (j0/da,l0/da,g0/dc,f0/dc,m0/db,k0/db,i0/dd0,h0/dd0),
                           strict=True):
        assert (scaled.xreplace(replace)-raw).applyfunc(cancel).is_zero_matrix
    ratio = aa*dd/(nn*oo)
    for product0 in (a*d*e*h, b*c*f*g):
        assert cancel(product0.xreplace(replace)-ratio*G0*H0*I0*F0) == 0
    assert cancel((t+s*d*h).xreplace(replace).subs(eta,-H0*F0*sigma)) == 0
    for x0,y0,z0,t0 in product(range(2), repeat=4):
        first = h0[y0,x0]*f0[z0,t0]-i0[y0,z0]*g0[x0,t0]
        second = k0[x0,y0]*l0[t0,z0]-j0[y0,z0]*m0[x0,t0]
        assert cancel(second-ratio*first) == 0
    print("PASS: raw coefficients, products and proportional constant terms")

    variables = [v for pair in blocks.values() for mat in pair for v in mat]
    linear = Matrix(list(equations.values())).jacobian(variables)
    geometric = {a: 1/(d*e*h), b: 1/(c*f*g), t: -s*d*h}
    # Solve the previous 22 equations with arbitrary free coordinates.
    solution = {}
    for number, indices, names in rows:
        for triple, name in zip(indices.split(), names.split(), strict=True):
            var = symbols(name)
            value = equations[number, triple].xreplace(geometric).xreplace(solution).expand()
            pivot = value.coeff(var)
            assert pivot.is_nonzero
            solution[var] = cancel(var-value/pivot)
    assert len(solution) == 22
    assert all(cancel(p.xreplace(geometric).xreplace(solution)) == 0
               for p in equations.values())
    print("PASS: 10 free coordinates in the non-diagonal family")

    # Four parameters in ker M. Add two vectors with T111 and T121
    # prescribed, and eliminate in the order z, q, p, v.
    v, p, q, z = symbols("v p q z")
    u, w = -v/(d*s), v
    sub = dict.fromkeys(variables, 0)
    sub.update({
        X[0][1,1]: c*w/(d*s),
        Y[0][1,1]: u,
        Y[1][1,0]: f*z/e,
        Y[1][1,1]: -w/(d*s)-f*z/(d*e*h*s),
        Z[0][0,0]: v/s+w,
        Z[0][0,1]: v,
        Z[0][1,1]: w,
        Z[1][0,0]: z/(d*e*h*s),
        T[1][1,1]: z,
    })
    for name, value in {
        "X112": c*f*g*s, "X122": -c*f*g, "X212": c*d*f*g*h*s**2,
        "X222": -c*d*f*g*h*s, "Y111": -c*f*g*s/e, "Y121": -c*d*f*g*h*s**2/e,
        "Z111": s/e, "T111": 1,
    }.items():
        sub[symbols(name)] += p*value
    for name, value in {
        "X112": -c*f*g/(d*h), "X122": c*f*g/(d*h*s), "X211": -1/d,
        "X212": -g*s*(c*f+e*h), "X222": g*(c*f+e*h), "Y111": c*f*g/(d*e*h),
        "Y121": g*s*(c*f+e*h)/e, "Z111": -1/(d*e*h),
        "Z211": -g/(d*h*s), "Z212": -g/(d*h), "T121": 1,
    }.items():
        sub[symbols(name)] += q*value
    assert all(cancel(row.xreplace(geometric).xreplace(sub)) == 0 for row in equations.values())
    def bracket(P, Q):
        return P*Q-Q*P
    target = [((2,2,1,2), z, -f/e), ((2,1,2,2), q, g/(d**2*h)),
              ((2,1,1,1), p, -h*c*d*f*g*s**2/e), ((1,1,1,2), v, -c/(d*s))]
    vanishing = {}
    for (i,j,k,l), var, coef in target:
        residual = (bracket(X[i-1],Z[k-1])[j-1,l-1] + bracket(Y[j-1],T[l-1])[i-1,k-1])
        assert cancel(residual.xreplace(sub).xreplace(vanishing)-coef*var**2) == 0
        vanishing[var] = 0
    print("PASS: parameter-free exclusion on a four-space by four quadrics")

    # Diagonal case: the four independent square blocks, then projection
    # to all off-diagonal entries of X or of Z.
    diagonal = linear.xreplace({s: 0, t: 0})
    unused = set(range(32))
    dets = []
    for ix in ("X111", "X112", "X121", "X212"):
        cols = {variables.index(symbols(ix))}
        while True:
            rr = {i for i in range(32) for j in cols if diagonal[i,j]}
            cc = {j for j in range(32) for i in rr if diagonal[i,j]}
            if cols == cc:
                break
            cols = cc
        assert cols <= unused and len(cols) == len(rr)
        unused -= cols
        block = diagonal.extract(sorted(rr),sorted(cols))
        dets.append(factor(block.det()))
        for pair in (X,Z):
            removed, = [i for i in cols if variables[i] in
                        [mat[j,1-j] for mat in pair for j in range(2)]]
            rest = diagonal.extract(sorted(rr),sorted(cols-{removed}))
            assert any(factor(rest.extract([r for r in range(rest.rows) if i != r],
                                           list(range(rest.cols))).det()).is_nonzero
                       for i in range(rest.rows))
    assert unused == {variables.index(mat[i,i]) for pair,i in ((X,1),(Y,1),(Z,0),(T,0))
                      for mat in pair}
    assert diagonal[:, sorted(unused)].is_zero_matrix
    A0, B0 = a*d*e*h, b*c*f*g
    assert all((p-q).expand() == 0 for p,q in zip(
        dets,[B0**2-A0,A0**2-B0,B0-1,1-A0],strict=True))
    print("PASS: diagonal block determinants and two coordinate projections")


if __name__ == "__main__":
    verify()
