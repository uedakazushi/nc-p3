"""Small minors in all nonzero long-site ratios. Characteristic zero."""
from itertools import product

from verify_long_site_square import (
    a, t, s, chart, keep, pairs, middle, blocks, pencil, sing, matrix, run,
)
import verify_long_site_minus as minus
import verify_long_site_polar as polar


def ring(variables):
    return f"ring rr=0,({sing(variables)},t,g),dp;option(redSB);ideal J=t*g-1;"


def finite_coordinates(src, ideal, variables, patches):
    """If a coordinate varied freely at one t, all its elimination polynomials
    would vanish there at each of 0,...,16. Test inconsistency over QQ."""
    checks = []
    for ones in patches:
        src.append(f"ideal L=std({ideal}+ideal({sing([b-1 for b in ones])}));")
        for z in variables:
            if z in ones:
                continue
            other = s.prod(b for b in variables if b != z)
            src.extend([
                f"ideal E=eliminate(L,{other});ideal U;int m;",
                "for(m=0;m<=16;m++){U=U+subst(E," + str(z) + ",m);}",
                "reduce(1,std(U+J));kill U,m,E;",
            ])
            checks.append(0)
        src.append("kill L;")
    return checks


def corner(M, F, G, i, near):
    Z, H, variables = chart(M, F, G, i)
    Z = Z.applyfunc(lambda b: s.cancel(b/t**4))
    for b in Z:
        s.Poly(b, t, *a, domain=s.QQ)
    origin = {a[j]: 0 for j in near}
    v = [b for b in variables if b not in origin]
    wt = [1 if l in near else 2 if l in (0, 3, 5, 8, *middle) else 3 for l in range(15)]

    def weights(b):
        return {sum(w*n for w, n in zip(wt, m)) for m in s.Poly(b, *a).monoms()}

    u, w = s.symbols('u:10'), s.symbols('w:10')
    eqs = [u[r]-w[c]-m for r, c in product(range(10), repeat=2)
           if Z[r,c] != 0 for m in weights(Z[r,c])]
    assert s.linsolve(eqs, u+w) != s.EmptySet
    assert weights(H) == {4} and H.xreplace(origin) == 0

    N = Z.xreplace(origin)
    if i in (5, 8):
        N[:, 6] -= N[:, 2]
    center = [a[k] for k in middle]
    side = [b for b in v if b not in center]
    rows = [r for r in range(10) if not N[r, :].has(*center)]
    cols = [j for j in range(10) if not any(N[rows, j])]
    assert len(rows) == len(cols) == 5
    A = N[rows, [j for j in range(10) if j not in cols]]
    B = N[[r for r in range(10) if r not in rows], cols]
    assert not B.has(*center)

    src = [ring(side), f"ideal O={sing(side)};"]
    for name, block in zip("AB", [A, B]):
        src.append(matrix(name, block))
        for j in range(3):
            src.append(f"ideal {name}{j}=std(minor({name},{j+1})+J);")
    src.append("size(reduce(O^4,A0));size(reduce(O^4,B0));")
    tests = [0, 0]
    for p, q in [(1, 2), (2, 1)]:
        tests += finite_coordinates(src, f"A{p}+B{q}", side, [[z] for z in side])
    run(src, tests)

    C = N.xreplace(dict.fromkeys(side, 0))
    terms = [(r, j, s.cancel(C[r, j]/t**4)) for r, j in product(range(10), repeat=2)
             if C[r, j] != 0]
    assert len({r for r, _, _ in terms}) == len({j for _, j, _ in terms}) == len(terms) == 4
    x, y, z = a[1], 2*a[9]/t, 2*a[12]
    expected = [y*z, y*z, x-z, x-y] if i in (0, 5) else [y*z, y*z, x, x-y-z]
    assert sorted((s.expand(b**2) for _, _, b in terms), key=str) == sorted(
        (s.expand(b**2) for b in expected), key=str)

    point = {a[k]: k+13 for k in near}
    src = [ring(v), matrix("N", Z.xreplace(point)),
           f"ideal G=std(J+ideal({sing([H.xreplace(point)])}));",
           "N=reduce(N,G);dim(std(G+minor(N,2)));dim(std(G+minor(N,3)));"]
    run(src, [-1, 2])
    print("PASS: weighted corner", i, flush=True)


def adjacent(M, p, q):
    v = [a[k] for k in p+q]
    parts = list(blocks(keep(M, p+q)))
    assert sorted(B.shape for B in parts) == [(1, 4), (4, 1), (4, 6), (6, 4)]
    src = [ring(v)]
    for B in parts:
        if min(B.shape) == 1:
            src.append(matrix("L", (B*t**2).expand()))
            src.append(f"size(reduce(ideal({sing(v)}),std(J+ideal(L))));kill L;")
    for name, B in zip("AB", [B for B in parts if min(B.shape) == 4]):
        src.append(matrix(name, (B*t**2).expand()))
        for i in range(1, 4):
            src.append(f"ideal {name}{i}=std(minor({name},{i+1})+J);")
        src.append(f"ideal {name}4=J;")
    checks = [0, 0]
    for i in range(2, 5):
        checks += finite_coordinates(src, f"A{i}+B{6-i}", v, product(v[:2], v[2:]))
    src.append(f"ideal V=ideal({sing(v[:2])})*ideal({sing(v[2:])});")
    # Saturate by t^2-1 using one extra variable in a separate ring.
    src.append(f"ring rr2=0,({sing(v)},t,g,l),dp;option(redSB);ideal U=l*(t^2-1)-1;")
    src.append("ideal D=imap(rr,V);")
    for i in range(1, 5):
        src.append(f"size(reduce(D^4,std(U+imap(rr,A{i})+imap(rr,B{5-i}))));")
    run(src, checks+[0]*4)
    g = 0
    for n in [1, 2, 3]:
        values = dict(zip(v, [i**n+n-1 for i in [3, 7, 11, 13]]))
        H = keep(M, p+q).xreplace(values)
        N = H.subs(t, 17)
        W = H.extract(N.T.rref()[1], N.rref()[1])
        assert W.shape == (10, 10)
        g = s.gcd(g, (W*t**2).applyfunc(s.cancel).det(method="domain-ge"))
    assert s.Poly(g, t).length() == 1
    print("PASS: adjacent", p, q, flush=True)


def exceptions():
    data = polar.setup(s.S.One)
    variables, forms, Y, D, R, _ = data
    polar.charts(*data[:-1])
    vals = list(forms) + [(x*y-u*v).expand() for i, (x, v) in enumerate(zip(R, D))
                          for y, u in zip(D[:i], R[:i])]
    Z = Y.xreplace(dict.fromkeys([variables[i] for i in [0, 3, 5, 8]], 0))
    H = Z.xreplace(dict.fromkeys([variables[i] for i in [10, 11, 13, 14]], 0))
    H = H.subs(dict(zip(variables, range(1, 16))))
    N = Z.extract(H.T.rref()[1][:9], H.rref()[1][:9])
    assert N.shape == (9, 9)
    run([f"ring rr=0,({sing(variables)}),dp;ideal G={sing(vals)};",
         "ideal J=std(G+ideal(a0,a3,a5,a8));", matrix("M", N),
         "dim(std(J+ideal(det(M))));"], [6])
    polar.components(*data)
    minus.witnesses(*minus.inputs())
    print("PASS: proportionality at one and ten exact obstruction witnesses")


if __name__ == "__main__":
    assert __debug__
    M, F, G = pencil()
    for p, q in product(pairs[:2], pairs[2:]):
        adjacent(M, p, q)
    for i, near in [(0, [2, 10, 6, 14]), (3, [2, 10, 4, 13]),
                    (5, [7, 11, 4, 13]), (8, [7, 11, 6, 14])]:
        corner(M, F, G, i, near)
    exceptions()
