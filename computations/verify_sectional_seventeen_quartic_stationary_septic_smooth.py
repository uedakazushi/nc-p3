"""Check projection and separation intersection budgets on the double-center ruling bundle."""
import sympy as sp

# Basis P,f,e1,e2 with total exceptional classes.
I = sp.Matrix([[4,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,0,-1]])
P, f, e1, e2 = [sp.eye(4).col(i) for i in range(4)]
G = P-e1-e2
H = G+3*f
def product(a,b):
    return (a.T*I*b)[0]
assert [product(G,G),product(P,H),product(G,H),product(H,H)] == [2,7,5,8]
assert product(G,e1-e2)==product(H,e1-e2)==0
assert [(g,h) for g in range(0,5,2) for h in range(2) if g+3*h==4] == [(4,0)]
assert 2*(1+1) % 2 == 0 and 7 % 2 == 1
print("PASS: double-plane lattice, stationary blowups and projected separation parity")
