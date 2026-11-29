"""Check the local second-order direction and the horizontal input-degree bounds."""
from sympy import Matrix, diff, symbols

t, tau, d = symbols("t tau d")
# The double residual base (s,t^2) on s=0 has generic chart s=tau*t^2.
# Use local kernel coordinates (1,d+t,s,s^2); its first derivative is
# longitudinal even if the tangent vector also has an exceptional component.
point = Matrix([1, d+t, tau*t**2, tau**2*t**4])
direction = point.diff(t).subs(t, 0)
assert direction == Matrix([0, 1, 0, 0])
assert point.diff(tau).subs(t, 0) == Matrix.zeros(4, 1)
assert Matrix.hstack(point.subs(t, 0), direction).rank() == 2

degrees = [6-p-r for p in range(3) for r in range(2)]
assert min(degrees) == 3
# Two horizontal sections of total input degree eight, each losing at most
# three degrees. Any section covering a conic has even input degree.
pairs = {(i, j) for i in degrees for j in degrees if i+j == 8}
assert pairs == {(3, 5), (4, 4), (5, 3)}
assert {i//2 for i,j in pairs if i % 2 == 0} == {2}
print("PASS: double-base tangent, horizontal degree loss and even conic covers")
