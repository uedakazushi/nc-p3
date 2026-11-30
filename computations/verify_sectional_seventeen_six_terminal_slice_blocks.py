"""Verify the transverse kernel jet and the constant congruence over Q."""
from sympy import Matrix, eye, symbols, simplify

a, alpha, beta, s, t = symbols("a alpha beta s t")
b = alpha * t + beta * s
block = Matrix([[a, b, s], [b, t, 0], [s, 0, 0]])
upper_det = a*t-b*b
kernel = Matrix([-s*t, s*b, upper_det])
assert (block * kernel).applyfunc(simplify) == Matrix([0, 0, -s*s*t])
assert block.det().expand() == -s*s*t

first = eye(3)
first[1, 0] = -alpha
second = eye(3)
second[2, 1] = -beta
basis = first * second
split = (basis.T * block * basis).applyfunc(simplify)
assert split[0, 1] == split[1, 0] == 0
assert split[0, 2] == s and split[1, 1] == t
assert split[1, 2] == split[2, 2] == 0 and basis.det() == 1
print("PASS: first-order kernel on the double slice and constant block splitting")
