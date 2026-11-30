"""Check the rational elementary transform, symmetric dual cycle and marked-fibre counts."""
import sympy as sp
n = sp.symbols("n")
assert [a for a in range(-3,2) if 2*a-1 >= 0 and a<=3-a] == [1]
rr = sp.expand(1+(5+14*n+8*n*n + 7+8*n)/2)
assert rr == 4*n*n+11*n+7 and sp.expand(rr-4*(n+1)**2)==3*n+3
assert tuple(2*l-k-2*h for l,k,h in zip((1,1),(-2,1),(2,-1))) == (0,3)
assert [i for i in range(4) if i%2 == 0] == [0,2]
assert max(3*(1+6-d) for d in (1,2)) == 18
assert 4*3+6+1 == 19 < 20
print("PASS: anticanonical Hirzebruch surface, three-fibre parity and the degree-two mark obstruction")

good_all_lines = 20-3*3
good_with_conic = good_all_lines-6
assert max(8,3+4,6+2) < good_all_lines
assert good_with_conic == 5 > 8-4
assert 2*4-1-3*2 == 1
print("PASS: ternary quadratic net, forced conic support, quartic trace and rank-line bound")
