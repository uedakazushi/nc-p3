"""Verify quadratic base change, the ramified second jet and the mark bound."""
import sympy as sp

t, v, beta, gamma, alpha, delta = sp.symbols("t v beta gamma alpha delta")
local = beta*v**2 + gamma*v**3 + alpha*v**4
norm = sp.expand(local * local.subs(v,-v))
assert norm.coeff(v,4) == beta**2
assert norm.subs(beta,0).expand().coeff(v,6) == -gamma**2

# Taylor at v=t for fixed fiber coordinates w(t). The constant and linear
# coefficients vanish on the singular section. The quadratic coefficient
# at t=0 is zero exactly when the indicated normal second jet vanishes.
jet = (beta+delta*t)*(v-t)**2 + gamma*(v-t)**3
contact = sp.expand(jet.subs(v,-t))
assert contact.coeff(t,2) == 4*beta
assert sp.rem(contact.subs(beta,0),t**3,t) == 0
for degree in range(1,6):
    assert 3 + 2 + (3*degree - 2) <= 18 < 20
print("PASS: norm multiplicity, third-order ramified contact and eighteen-mark obstruction")
