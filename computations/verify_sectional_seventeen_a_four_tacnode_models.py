"""Check the conductor classes and leading divisors for the two-root A4 tacnode."""
from sympy import Matrix, diag, diff, simplify, symbols

T, M, ec, ek, ej, A, B, es = Matrix.eye(8).columnspace()
gram = diag(-2,0,-1,-1,-1,-1,-1,-1)
gram[0,1] = gram[1,0] = 1
def pair(x,y):
    return (x.T*gram*y)[0]
P5 = 2*T + 4*M-ec-ek-ej
F, G, D = M-ec, M-ej, ec-ek
H, P, K = P5+M-es, P5-A-B, -P5+A+B+es
strict_F = F-A
strict_G = G-B-es
residue_divisor = ej-es+A+3*B-D
assert K+2*T+2*strict_F-2*P+2*H == residue_divisor
assert [pair(H,x) for x in (T,strict_F,strict_G,D,ej-es,A,B)] == [1,1,0,0,0,0,0]
assert [pair(T,x) for x in (ej-es,A,B,D)] == [0,0,0,0]
assert [pair(strict_F,x) for x in (ej-es,A,B,D)] == [0,1,0,1]
assert [pair(x,H) for x in (es,ek)] == [1,1]
u,v,w,a,b,c,d=symbols("u v w a b c d")
ratio=(a*u+b*v)/(c*u+d*v)
assert simplify(ratio.subs(u,v*w).cancel().subs(w,0) - b/d) == 0
assert diff(a+b*v,v) == b
print("Verified the tacnode conductor classes, two cross-branch residue divisors and local normal ratio.")
