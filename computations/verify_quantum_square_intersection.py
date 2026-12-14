"""Closed-orbit supports and two global equations for the intersection of GIT images."""
from itertools import combinations, permutations
from sympy import Matrix, ZZ, symbols, cancel
from sympy.polys.rings import ring
from verify_pure_square_compact import classes, adj, triple, U, V, W

CYCLES = [(0,1,2,3), (0,1,3,2), (0,2,1,3)]
CYCLES += [(0,k,j,i) for _,i,j,k in CYCLES]


def support(indices):
    return {tuple(w[j:]+w[:j]):i for i in indices for w in [CYCLES[i]] for j in range(4)}


def orbit_checks():
    full = support(range(6))
    x,y,z = symbols('x y z')
    v = (x,y,z,1/x,1/y,1/z)
    q = {}
    for w,i in full.items():
        for j in range(3):
            a,b = w[j:j+2]
            p = w[:j]+(b,a)+w[j+2:]
            val = cancel(-v[i]/v[full[p]])
            assert q.setdefault((a,b),val)==val
    faces = [cancel(q[i,j]*q[j,k]*q[k,i]) for i,j,k in [(1,2,3),(0,3,2),(0,1,3),(0,2,1)]]
    assert faces == [-x**2/y**2/z**2,-y**2/x**2/z**2,-x**2*y**2*z**2,-z**2/x**2/y**2]
    action = {tuple(full[tuple(p[c] for c in w)] for w in CYCLES)
              for p in permutations(range(4))}
    assert len(action)==24
    for n in (1,2,3):
        indices = list(range(n))
        proj = {tuple(p[:n]) for p in action if set(p[:n])==set(indices)}
        assert len({frozenset(p[:n]) for p in action})==[6,12,8][n-1]
        assert len(proj)==n
        words = support(indices)
        assert len([w for w in combinations(words,4)
                    if all(len(set(col))==4 for col in zip(*w))])==n
        inc = Matrix([[int(w[j]==a) for j in range(4) for a in range(4)] for w in words])
        assert inc.rank()==1+3*n
        # A singleton flattening row certifies a pure-tensor relation.
        rows = [sum(w[:2]==t for w in words) for t in permutations(range(4),2)]
        assert 1 in rows


def matrix(T,i):
    j,k = [v for v in [1,2,3] if v!=i]
    return {(4*w[0]+w[i],4*w[j]+w[k]):x for w,x in T.items() if x}


def mul(A,B,transposed=False):
    out = {}
    for (i,j),x in A.items():
        for uv,y in B.items():
            k,l = reversed(uv) if transposed else uv
            if j==k:
                out[i,l] = out.get((i,l),0)+x*y
    return out


def trace(M):
    return sum(x for (i,j),x in M.items() if i==j)


def equations(T):
    H = adj(T)
    R = adj(H)
    P = mul(matrix(T,1),matrix(H,1),True)
    O = mul(matrix(T,2),matrix(H,2),True)
    S = mul(matrix(R,2),matrix(H,2),True)
    P2,O2 = mul(P,P),mul(O,O)
    a,b,c = trace(P),trace(P2),trace(mul(P,P2))
    d,e,g = trace(O2),trace(mul(O,O2)),trace(mul(O2,O2))
    f = sum(x*H.get(w,0) for w,x in R.items())
    l = trace(mul(O,S))
    return (9*a**3-72*a*b-18*a*d+144*c+8*e+64*f,
            15*a**4-120*a**2*b+320*a*c-80*a*e-120*b**2-60*d**2-48*g+768*l)


def compare():
    _,x,y,z = ring("x,y,z",ZZ)
    v = (x*x*y*z,x*y*y*z,x*y*z*z,y*z,x*z,x*y)
    assert equations({w:v[i] for w,i in support(range(6)).items()})==(0,0)
    # The two forms restrict to multiples of the discriminant, with
    # residual weights zero and two. Evaluate away from the discriminant.
    rows = []
    for v in ([2,2,1,2,7,1],[4,4,1,4,31,1]):
        t = triple(v)
        a = 2*t[U]**2-5*t[V]
        assert t[W]==0
        disc = t[V]**2*(t[U]**2-4*t[V])
        assert disc!=0
        rows.append([a,t[V]])
        assert equations({w:v[i] for w,i in classes.items()})==(
            786432*disc,18874368*(a+2*t[V])*disc)
    assert Matrix(rows).det()!=0


if __name__=='__main__':
    orbit_checks()
    compare()
    print("PASS: six cyclic supports and three strata at infinity")
    print("PASS: degrees 12 and 16 over ZZ[x,y,z]; full discriminant multiples")
