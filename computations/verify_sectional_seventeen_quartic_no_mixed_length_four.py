"""Verify the mixed genus-two and plane-pencil budgets and the shared-ramification obstruction."""
import sympy as sp

assert 1+(9-7)//2==2
assert (7-2-1)//2==2
for degree in (1,2):
    assert 20-3-3*(5-degree)-3>=2
    assert degree<3
# In an affine coordinate with the common fixed point at infinity each
# nontrivial involution is z -> -z+c. Distinct such involutions give a
# nonzero translation of infinite order in characteristic zero.
z,c,d,n = sp.symbols("z c d n")
assert sp.expand(-(-z+d)+c-z)==c-d
assert sp.expand((z+n*(c-d))+(c-d)-(z+(n+1)*(c-d)))==0
print("PASS: shared branch involutions, mixed genus and pencil mark counts")
