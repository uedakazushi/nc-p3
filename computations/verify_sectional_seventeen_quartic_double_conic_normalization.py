"""Check the finite quadratic lift and the degree and canonical-divisor bookkeeping."""
import sympy as sp

u, r, b, z, a, c = sp.symbols("u r b z a c")
quartic = (r*b)**2 + u*r*b*a + u**2*c
assert sp.expand(quartic - u**2*(z**2+a*z+c)
                 - (r*b-u*z)*(r*b+u*z+u*a)) == 0
assert 1 + (9-7)//2 == 2
# In the free group on (canonical class, fixed point q) before quotienting by equivalence.
canonical = (1,0)
q = (0,1)
conjugate = (1,-1)
def add(left,right):
    return tuple(a+b for a,b in zip(left,right))
assert add(q,conjugate) == canonical
assert add(canonical,conjugate) == (2,-1)
assert add((0,2),canonical) == (1,2)  # D_Gamma+q in the two-moving-point case
print("PASS: finite conic normalization equation, genus and the pointed canonical relations")
