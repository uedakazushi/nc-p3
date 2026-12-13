"""Opposite-independent planar marks. Exact arithmetic over Q throughout."""
from itertools import product
import os
import subprocess
import sympy as sp


def blocks(double):
    a,b,c,d,e,f,g,h = params = sp.symbols("a b c d e f g h")
    matrices = [sp.Matrix([[0,u],[-u,v]] if double else [[0,u],[v,0]])
                for u,v in zip(params[::2], params[1::2])]
    ell = sp.symbols("l:8")
    # Rows are target words, columns are one relation times the remaining letters.
    words = list(product(range(3), repeat=4))
    source = list(product(range(4), range(2), range(3), range(3)))
    mat = sp.zeros(len(words), len(source))
    for j,(i,t,x,y) in enumerate(source):
        for u,v in product(range(3), repeat=2):
            if u==v==2:
                coeff = ell[2*i+t]
            elif u==2:
                coeff = -matrices[i][t,v]
            elif v==2:
                coeff = -matrices[(i+1)%4][u,t]
            else:
                coeff = int(t+u+v==1 if double else t==u==v)
            word = (u,v,x,y)
            mat[words.index(word[-i:] + word[:-i]), j] = coeff
    def block(r,s):
        return mat.extract([i for i,w in enumerate(words) if w.count(2)==r],
                           [j for j,z in enumerate(source) if z[2:].count(2)==s])
    diagonal = [block(i,i) for i in range(3)]
    assert [len(m.nullspace()) for m in diagonal] == [18,8,0]
    return params,ell,diagonal,block


def certify(double):
    params,_,diagonal,block = blocks(double)
    a,b,c,d,e,f,g,h = params
    pq = (a*f+b*e)*(c*h+d*g) if double else (a*e-b*f)*(c*g-d*h)
    singular = ["ring R=0,(a,b,c,d,e,f,g,h),dp;"]
    for j in range(2):
        left = sp.Matrix.hstack(*diagonal[j+1].T.nullspace()).T
        right = sp.Matrix.hstack(*diagonal[j].nullspace())
        B = left*block(j+1,j)*right
        bound = 7 if j or double else 8
        if j==1:
            sample = B.subs(dict(zip(params,range(1,9))))
            assert sample.rank()==8
        # Removing zero rows and columns does not change any nonzero minors.
        B = B.extract([r for r in range(B.rows) if any(B.row(r))],
                      [s for s in range(B.cols) if any(B.col(s))])
        data = ",".join(str(v) for v in B)
        singular.extend([f"matrix B{j}[{B.rows}][{B.cols}]={data};",
                         f"ideal J{j}=std(minor(B{j},{bound}));",
                         f'print("residue="+string(reduce(({pq})^4,J{j})));'])
    result = subprocess.run([os.environ.get("SINGULAR_BIN","Singular"),"-q"],
                            input="\n".join(singular)+"\nquit;\n",
                            text=True,capture_output=True,check=True)
    lines = [s for s in result.stdout.splitlines() if not s.startswith("//") and s.strip()]
    if lines != ["residue=0","residue=0"]:
        raise RuntimeError((result.stdout,result.stderr))
    print("double" if double else "simple", "PASS: diagonal nullities 18,8,0;",
          "minor bounds",7 if double else 8,7,"and rank 8 at the sample.")


if __name__=="__main__":
    certify(False)
    certify(True)
