"""Verify length, secant-degree and local singular-jet computations."""
from sympy import Matrix, expand, symbols

n = symbols("n")
assert expand((3*n+3)-(2*n+2)) == n+1
assert 5-(-2) == 7
p, q, a, b, t, m = symbols("p q a b t m")
moments = [a*p**i + b*q**i for i in range(8)]
def minors(values):
    return Matrix([[values[0],values[1]],[values[1],values[2]]]).det()
assert expand(minors(moments)-a*b*(p-q)**2) == 0
for i in range(6):
    assert expand(moments[i+2]-(p+q)*moments[i+1]+p*q*moments[i]) == 0
jet = [a*p**i + b*(p**i).diff(p) for i in range(8)]
assert expand(minors(jet)+b**2) == 0
assert expand(t**2-(-t+m*t**2)**2).coeff(t,3) == 2*m
assert expand(t**3-(-t+m*t**2)**3).coeff(t,3) == 2
ordered_degree = 7**2 - 3*7 + 2
assert ordered_degree//2-1 == 14 < 20-3
print("PASS: pinched defect, rational secant recurrence, cusp limits and projected degree")
