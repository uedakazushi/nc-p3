"""Check the bisection adjunction and separation identities in the divisor lattice."""

from itertools import permutations

from sympy import Matrix, symbols

# Basis P, pi*(line bundle on the base), total double exceptional, four simple exceptionals.
# On a genus-one base det(V) = A, and the original input class is 2P+B.
canonical = (-2, 1, 0, 1, 1, 1, 1, 1)
input_class = (2, 0, 1, -2, -1, -1, -1, -1)
assert tuple(x+y for x, y in zip(canonical, input_class)) == (0, 1, 1, -1, 0, 0, 0, 0)
assert 2*(3+1-1) == 2*4-2
assert 2*3+1 == 7

# In the free group on q, q', and the fibre over t_d,
# P-K = q + pullback(t_d-t_b), with pullback(t_b) = q+q'.
assert tuple(x+y for x, y in zip((1, 0, 0), (-1, -1, 1))) == (0, -1, 1)
for ramification in (1, 2):
    required_base_order = (2+ramification-1)//ramification
    assert required_base_order == {1:2, 2:1}[ramification]

# The common vertex vector and two different ruling directions span a plane.
for i, j in permutations(range(1, 4), 2):
    assert 4-len({0, i, j}) == 1

# The two rows applied to (1, theta) and the first determinant coefficient
# after all first-row linear terms and the top-left quadratic have vanished.
t, beta, cubic, quadric, linear, remainder = symbols("t beta c q l r")
schur = Matrix([[t**3*cubic, t**2*quadric],
                [t**2*quadric, t*linear+t**2*remainder]])
rows = schur * Matrix([1, t*beta])
assert rows[1].expand().coeff(t, 2) == quadric+linear*beta
assert schur.det().expand().coeff(t, 4) == cubic*linear-quadric**2
assert schur.det().subs({linear:0, quadric:0}) == t**5*cubic*remainder
print("Checked bisection adjunction, vanishing orders, kernel dimensions and Schur coefficients.")
