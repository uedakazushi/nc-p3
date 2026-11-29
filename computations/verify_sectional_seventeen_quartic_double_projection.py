"""Check the intersection bounds on the minimal resolutions of the quartic models."""
from sympy import Matrix, Rational, floor, simplify, symbols

smooth = Matrix([[4,7],[7,12]])
isotropic = Matrix([[2,-3],[-1,2]])
assert isotropic.T*smooth*isotropic == Matrix([[0,1],[1,0]])
d,e,k = symbols("d e k")
v = Matrix([d,2])
assert simplify((v.T*smooth.inv()*v)[0] - 2*(2*d-2)*(4-3*d)) == 0
assert 7-4*2 < 0

kernel_direction = Matrix([[4,4],[4,2]])
hyperplane = Matrix([7,5])
assert kernel_direction.inv()*hyperplane == Matrix([Rational(3,4),1])
assert (hyperplane.T*kernel_direction.inv()*hyperplane)[0] == Rational(41,4)
gram = Matrix([[8+k,7,5],[7,4,4],[5,4,2]])
vertical = Matrix([0,d,e])
square = (vertical.T*gram.inv()*vertical)[0]
assert simplify(square.subs(k,0)+(9*d**2-6*d*e+17*e**2)/18) == 0
assert square.subs({k:0,d:2,e:1}) == -Rational(41,18)
x,y = symbols("x y", nonnegative=True)
increment = (9*d**2-6*d*e+17*e**2-41).subs({d:x+y+2,e:y+1}).as_poly(x,y)
assert all(coeff >= 0 for coeff in increment.coeffs())

kernel = Matrix([7,4])
residual = simplify((kernel.T*Matrix([[8+k,5],[5,2]]).inv()*kernel)[0]-4)
assert simplify(residual-(18-8*k)/(9-2*k)) == 0
assert [floor(2*residual.subs(k,i)) for i in range(3)] == [4,2,0]
assert 2*6-7 > 2
print("PASS: isotropic basis, double-cover base budget and three marked-curve capacities")

# At the crossing of the tangent lines, translate the binary quadratic to its critical point.
a,b,t,A,B,c = symbols("a b t A B c")
jet = a*b+t*(A*a+B*b)+c*t*t
assert simplify(jet.subs({a:-B*t,b:-A*t})-(c-A*B)*t*t)==0
assert 2*(-2)+4 == 0  # genus-one double cover with four simple branch points
print("PASS: crossing obstruction and exceptional-cover genus")
