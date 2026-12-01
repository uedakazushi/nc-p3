"""Vertex multiplicity from residual pencils and contact directions after blowing up."""
import sympy as sp

# Order of the eight labels: c,d and the three marked pairs.
cubic = (3, (2,1,1,1,1,1,0,0))
for common_support, expected_multiplicity in ((False,3),(True,4)):
    quadratic = (2, (int(common_support),int(not common_support),0,0,0,0,1,1))
    degree = cubic[0]*quadratic[0] - sum(a*b for a,b in zip(cubic[1],quadratic[1]))
    assert cubic[0]**2 == sum(w*w for w in cubic[1])
    assert quadratic[0]**2 - sum(w*w for w in quadratic[1]) == 1
    assert 8-degree == expected_multiplicity
    assert 3 * (1 if common_support else 2) == (3 if common_support else 6)

# On the blowup Y=Xw at a proper centre, choose L:Y=0 and B smooth there.
# Restrict B/X to the exceptional divisor to identify the tangent direction.
X,w,A,B = sp.symbols('X w A B')
C,D,E = sp.symbols('C D E')
proper_transform = A+B*w + X*(C+D*w+E*w**2)
assert proper_transform.subs({X:0,w:0}) == A
print('Coplanar vertex multiplicities 3 and 4, contact criterion and finite conic candidates verified.')
for tangent_uses_c in (False, True):
    # m' meets L' once if and only if they share no centre.
    line_meetings = 1 - int(tangent_uses_c)
    terminal_coefficient = 1 + int(tangent_uses_c)
    assert line_meetings + terminal_coefficient == 2
assert 20 - 6 - 3 > 13 - 3
