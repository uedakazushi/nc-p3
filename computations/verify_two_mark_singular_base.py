"""Diagonal mixed block of the odd equations. Run with Python 3 and SymPy."""

import sympy as s

a,b,c,d,e,A,B,C,D,E = s.symbols("a b c d e A B C D E")
X,Y,Z,T = [s.MutableDenseNDimArray.zeros(2,2,2) for _ in range(4)]
bits = [(0,0,1),(0,1,0),(1,0,0)]
for name, mat in zip("XYZT",(X,Y,Z,T)):
    for idx in bits:
        mat[idx] = s.Symbol(name + "".join(map(str,idx)))

def diagonal(a,b,c,d,e):
    return (a,b,c,d,a,1/b,e*c,-1/d,-b*e*d*c,-e*c*d/a,a*b*e*d,-a*b/c)

aa,bb,cc,dd,g,h,j,k,f,i,l,m = zip(diagonal(a,b,c,d,e),diagonal(A,B,C,D,E))
rows = [[],[],[],[]]
for r,u,v in bits:
    # q in slots 0,1,2,3. Other slots are read in increasing order.
    rows[0].append((aa[r]-aa[v])*Z[u,r,v]+j[r]*T[v,r,u]-l[v]*Y[r,v,u])
    rows[1].append((cc[r]-cc[u])*T[v,r,u]+g[r]*Z[u,r,v]-f[u]*X[r,u,v])
    rows[2].append((bb[v]-bb[u])*X[r,u,v]+m[v]*Y[u,r,v]-k[u]*T[v,r,u])
    rows[3].append((dd[v]-dd[r])*Y[u,r,v]+i[v]*X[r,u,v]-h[r]*Z[v,u,r])

left = [X[bits[0]], X[bits[1]], Y[bits[0]], Y[bits[1]]]
right = [T[bits[0]], Z[bits[0]], T[bits[1]], Z[bits[1]],
         T[bits[2]], Y[bits[2]], Z[bits[2]], X[bits[2]]]
pivots = [rows[0][1], rows[1][0], rows[2][2], rows[3][1],
          rows[0][0], rows[0][2], rows[1][1], rows[1][2]]
rest = [rows[2][0], rows[2][1], rows[3][0], rows[3][2]]
M = s.Matrix(pivots+rest).jacobian(right+left)
assert M[:8,:8].is_lower
assert list(M.diagonal())[:8] == [j[0],g[0],-k[0],-h[0],j[0],-l[0],g[0],-f[0]]
R = M[8:,8:] - M[8:,:8]*M[:8,:8].inv()*M[:8,8:]
p,q = B-A*b/a,D-C*d/c
expected = s.Matrix([
    [p,0,-A*B/C,A*B*D*E/(c*d*e)],
    [0,-p,a*b*d/(D*c),-C*E*a*b/(c**2*e)],
    [-C*D*E/A,B*C*D*E/(a*b),q,0],
    [b*c*d*e/(B*a),-A*c*d*e/a**2,0,-q]])
assert all(s.cancel(x)==0 for x in R-expected)
assert s.cancel(expected.det(method="domain-ge")-(1-E)*p**2*q**2)==0
print("PASS: 8 unit pivots, mixed matrix and determinant over Q(a,b,c,d,e,A,B,C,D,E).")
