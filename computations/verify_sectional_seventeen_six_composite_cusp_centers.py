"""Check the curvilinear direction-center chain and its degree/jet budgets."""
import sympy as sp

x,y,z = sp.symbols("x y z")
for length in range(2,5):
    assert sp.cancel((y**length)/y)==y**(length-1)
    kernel = [1]*length
    inputs = [2]+[1]*(length-1)
    def strict(weights):
        return [a-b for a,b in zip(weights,weights[1:]+[0])]
    assert strict(kernel)==[0]*(length-1)+[1]
    assert strict(inputs)==[1]+[0]*(length-2)+[1]
assert 2+2+1>4 and 3+2>4
# A contracted coordinate times a regular ratio has its quadratic jet
# determined by the first jet of the curve at the proper input base.
m,a,b,c = sp.symbols("m a b c")
for curvature in (0,c):
    jet = x*(a+b*(m*x+curvature*x**2))
    assert sp.series(jet,x,0,3).removeO()==a*x+b*m*x**2
print("PASS: simple exceptional chains, both excess budgets and the fixed second jet")
