"""Low odd ranks on four invertible edges. Ideal equalities over Q."""

import subprocess
from verify_double_site_symmetric import inputs, split, code, b, c, r, t, u, v


def verify():
    P, Q = split(inputs())
    assert P.shape == (4, 12) and Q.shape == (12, 4)
    src = [
        "ring R=0,(x,y,z,r,t,u,v,a,c,d,h),dp;",
        "option(redSB);",
        "ideal I=z*a-2*x*c-y*d,h*(a*d-c^2)-1;",
        "ideal E=(r-u)^2,(t-v)^2;",
    ]
    for name, block in [("P", P), ("Q", Q)]:
        src.extend(
            [
                code(name, block.subs(b, c)),
                f"size(reduce(E,std(I+ideal(r*v-t*u)+minor({name},4))));",
            ]
        )
    src.extend(
        [
            "ring R0=0,(x,y,z,u,v,a,c,d,h),dp;",
            "ideal I=z*a-2*x*c-y*d,h*(a*d-c^2)-1;",
            "matrix N[2][2]=a+(z-y)*v,c+2*x*v-2*u*z,c+2*y*u-2*x*v,d-(z-y)*v;",
            "ideal K=std(I+minor(N,1));",
            "ideal Z=std(I+ideal(x,y+z,a+d,2*z*v-d,2*z*u-c));",
            "ideal D=I+ideal(det(N));",
            "ideal S=std(D+minor(jacob(D),3));",
            "ideal G=std(D);",
        ]
    )
    expected = ["0", "0"]

    def equal(A, B):
        src.extend([f"size(reduce({A},{B}));", f"size(reduce({B},{A}));"])
        expected.extend(["0", "0"])

    equal("K", "Z")
    equal("K", "S")
    for name, block in [("P", P), ("Q", Q)]:
        src.append(code(name, block.subs({b: c, r: u, t: v})))
        for i, target in [(2, None), (3, "K"), (4, "G")]:
            key = f"{name}{i}"
            src.append(f"ideal {key}=std(I+minor({name},{i}));")
            if target:
                equal(key, target)
            else:
                src.append(f"dim({key});")
                expected.append("-1")
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(src + ["quit;"]),
        capture_output=True,
        text=True,
        check=True,
    )
    out = [
        line.strip()
        for line in proc.stdout.splitlines()
        if line.strip() and not line.startswith("//")
    ]
    assert out == expected, proc
    print(
        "PASS over Q: both directions, both blocks, determinant and singular ideals",
        out,
    )


if __name__ == "__main__":
    verify()
