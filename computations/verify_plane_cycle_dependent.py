"""Dimensions at infinity of the dependent planar completion strata over Q."""
from itertools import product
import os
import subprocess
import sympy as sp
from verify_plane_cycle_filtration import blocks

t,u = sp.symbols("t u")


def kernel(A):
    return sp.Matrix.hstack(*A.nullspace())


def matrix(name,A):
    # Work with the nonzero rows and columns for determinantal ideals.
    A = A.extract([i for i in range(A.rows) if any(A.row(i))],
                  [j for j in range(A.cols) if any(A.col(j))])
    if not A.rows:
        return f"matrix {name}[1][1]=0;",0
    return (f"matrix {name}[{A.rows}][{A.cols}]="+
            ",".join(str(x).replace("**","^") for x in A)+";",min(A.shape))


def charts(v,double,active):
    if not active:
        return [(0,0)]
    return [(v,1),(1,0)] if double else [(1,v),(1,0),(0,1)]


def verify(double):
    params,ell,diag,B = blocks(double)
    K,J = kernel(diag[0]), kernel(diag[1])
    L,R = kernel(diag[1].T).T, kernel(diag[2].T).T
    D0,D1 = L*B(1,0)*K, R*B(2,1)*J
    X,Y = R*B(2,0)*K, B(3,1)*J
    # A whole opposite pair can be missing. Use cyclic permutations of the mask.
    count = 0
    for mask in [0,1,5,3,7,15]:

        limit = 17+int(double)-mask.bit_count()
        for p,q in product(charts(t,double,mask&5),charts(u,double,mask&10)):
            count += 1
            m = []
            for i in range(4):
                a,b = (p,q)[i%2] if mask&(1<<i) else (0,0)
                if i>=2:
                    a,b = (-a,b) if double else (b,a)
                m.extend([a,b])
            repl = dict(zip(params,m))
            D,W = D0.subs(repl),D1.subs(repl)
            free = int(t in m or -t in m)+int(u in m or -u in m)
            # Certify constant rank by an invertible pivot minor on this chart.
            cols = D.rref()[1]
            rows = D[:,cols].T.rref()[1]
            r = len(cols)
            det = sp.factor(D.extract(rows,cols).det())
            den = 1 if double else t*u
            assert sp.cancel(den**8/det).is_polynomial(t,u)
            N = kernel(D)
            assert N.cols==18-r and (D*N).applyfunc(sp.cancel)==sp.zeros(8,N.cols)
            assert all(sp.cancel(den**4*x).is_polynomial(t,u) for x in N)
            # Nullspace from rref has an identity submatrix in the free columns.
            assert N[[i for i in range(18) if i not in cols],:]==sp.eye(18-r)
            A = (X*N).applyfunc(lambda x:sp.cancel(den**2*x))
            assert all(x.is_polynomial() for x in A)
            sc = ['ring r=0,(l0,l1,l2,l3,l4,l5,l6,l7,t,u,z),dp;',
                  f'ideal base=z*({den})-1;']
            maxima = []
            for name,H in [('X',A),('Y',Y),('W',W)]:
                code,bound = matrix(name,H)
                maxima.append(bound)
                sc.append(code)
                for k in range(bound+1):
                    eq = f'std(minor({name},{k+1}))' if k<bound else '0'
                    sc.append(f'ideal {name}{k}={eq};')
            # One more minor witnessing the rank of the full block, if needed.
            extra = 0
            if not double and mask==15 and free==2:
                C = A.row_join(W).col_join(sp.zeros(8,A.cols).row_join(Y))
                test = C.subs(dict(zip((*ell,t,u),[1,3,3,1,3,2,1,6,3,5])))
                cc = test.rref()[1][:9]
                rr = test[:,cc].T.rref()[1]
                assert len(rr)==9
                code,size = matrix("F",C.extract(rr,cc))
                assert size==9
                sc.extend([code,'ideal extra=det(F);'])
                extra = 9
            # For rank <= j of the full block, ranks of X and Y add to
            # at most j. The rank of W is also at most j.
            labels = []
            for j in range(19-r):
                for i in range(min(maxima[0],j)+1):
                    y,w = min(maxima[1],j-i),min(maxima[2],j)
                    if 8+free+18-r-j<=limit:
                        continue
                    labels.append((j,i,y,w))
                    add = '+extra' if j<extra else ''
                    sc.append(f'print(dim(std(base+X{i}+Y{y}+W{w}{add})));')
            proc = subprocess.run([os.environ.get("SINGULAR_BIN","Singular"),"-q"],
                                  input="\n".join(sc)+"\nquit;\n",
                                  text=True,capture_output=True,check=True)
            lines = [v for v in proc.stdout.splitlines() if v.strip() and not v.startswith("//")]
            if len(lines)!=len(labels):
                raise RuntimeError((proc.stdout,proc.stderr))
            bad = []
            for (j,i,y,w),line in zip(labels,lines):
                dim = int(line) - (2-free)
                if dim<0 or (mask==0 and dim==0):
                    continue
                if dim+18-r-j>limit:
                    bad.append((j,i,y,w,dim,dim+18-r-j-limit))
            if bad:
                raise AssertionError((double,mask,p,q,r,bad))
    print("double" if double else "simple",count,"charts PASS",flush=True)


if __name__=="__main__":
    verify(False)
    verify(True)
