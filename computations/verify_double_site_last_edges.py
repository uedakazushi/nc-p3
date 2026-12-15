"""Two remaining rank-one neighbours, all parameters over Q. Singular 4.4.1."""
import subprocess
import sympy as s
from verify_double_site_invertible import blocks, bracket


def entries(values):
    return ",".join(str(z).replace("**", "^") for z in values)


def matrix(name, X):
    return f"matrix {name}[{X.rows}][{X.cols}]=" + entries(X) + ";"


def test(inputs, symmetric):
    F, E, (A, B, C, D, P, R) = inputs
    N = s.Matrix([[int(symmetric), int(not symmetric)], [0, 0]])
    sub = dict(zip(P, N))
    M = N * R - bracket(A, C)
    G = F.subs(sub)
    U, V, W = G[:8, :8], G[:8, 8:], G[8:, :8]
    x, y, z = A[:3]
    u, v, w = C[:3]
    e = [s.eye(8).row(i) for i in range(8)]
    if symmetric:
        L = [e[0] + e[3] + e[5], e[6], e[7]]
        K = [e[5], e[4] + e[6], e[7] - e[3]]
    else:
        L = [e[4], e[5], z*(e[0]+e[3])+y*e[6]-2*x*e[7],
             2*u*e[0]+w*e[1]+v*(e[2]+e[7])]
        K = [e[2], e[6]-e[0], 2*x*e[0]+z*e[1]+y*e[7],
             w*(e[0]+e[4])+u*(e[3]-e[7])+v*e[5]]
    L, K = s.Matrix.vstack(*L), s.Matrix.vstack(*K)
    assert (L*U).expand().is_zero_matrix and (U*K.T).expand().is_zero_matrix
    var = [*A[:3], *C[:3], *B[:3], *D[:3], *R]
    code = [
        f"ring RR=0,({entries(var)}),wp(1,1,1,1,1,1,1,1,1,1,1,1,2,2,2,2);",
        "option(redSB);",
        "ideal I=" + entries([*E.subs(sub)[:3], R.det()]) + ";",
        "ideal T=" + entries(M[int(symmetric), :]) + ";",
        "ideal X=" + entries(bracket(A, C)[:3]) + ";",
        matrix("NR", M.col_join(R)), "ideal Y=minor(NR,2);",
        matrix("U", U), matrix("L", (L*V).expand()), matrix("K", (K*W.T).expand()),
        "ideal J; int i;",
    ]

    def restrict(name):
        return f"for(i=1;i<=4;i++){{J=quotient(J,{name});}}"

    code.extend(["J=I+minor(U,4);", restrict("T"), restrict("X"), "dim(std(J));"])
    expected = ["-1"]
    for name, coeff in [("L", z), ("K", w)]:
        code.extend([f"J=I+minor({name},2);", restrict("T")])
        if symmetric:
            code.extend(["dim(std(J));", f"reduce({coeff},std(J));",
                         f"J=I+minor({name},1);", restrict("T"), "dim(std(J));"])
            expected.extend(["8", "0", "-1"])
        else:
            code.extend([restrict("Y"), "dim(std(J));"])
            expected.append("-1")
    if symmetric:
        # On the open set T,Y nonzero, ranks (1,2) and (2,1) cannot occur.
        for one, two in [("L", "K"), ("K", "L")]:
            code.extend([f"J=I+minor({one},2);", restrict("T"),
                         f"J=J+minor({two},3);", restrict("Y"), restrict("T"),
                         "dim(std(J));"])
            expected.append("-1")
    proc = subprocess.run(["Singular", "-q"], input="\n".join(code+["quit;"]),
                          capture_output=True, text=True, check=True)
    out = [t.strip() for t in proc.stdout.splitlines() if t.strip() and not t.startswith("//")]
    assert out == expected, proc
    print("PASS over Q:", "E11" if symmetric else "E12", out)


if __name__ == "__main__":
    inputs = blocks()
    for symmetric in (False, True):
        test(inputs, symmetric)
