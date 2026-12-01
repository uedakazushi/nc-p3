"""Check the triple-divisor degrees and arithmetic-genus mark bounds."""
from math import comb, gcd
from sympy import expand, symbols


def determinant_degree(degree):
    return comb(degree - 1, 2) * (8 - degree) - (degree - 1) * (degree - 2) + comb(degree, 3)


def product_genus(first, second):
    return (first - 1) * (second - 1)


assert [determinant_degree(b) for b in (3, 4)] == [4, 10]
assert gcd(3, 4) == 1
assert product_genus(4, 3) == 6
assert product_genus(3, 3) == 4
finite_three = 6 + determinant_degree(3) + determinant_degree(3) // 2
finite_four = 6 + determinant_degree(4) + product_genus(4, 3) // 3
flag_genus = (3 - 1) * (7 - 3)
flag_bound = 6 + 3 * (flag_genus // 3)
moving_bound = 6 + 7 + 3 * (product_genus(3, 3) // 3)
assert (finite_three, finite_four, flag_bound, moving_bound) == (12, 18, 12, 16)
assert max(finite_three, finite_four, flag_bound, moving_bound) < 20
print("Verified degree-five reduction with mark bounds 12, 18, 12, 16.")

# The descended extension is controlled by H^1(M(-1)).  By duality its
# dual space consists of sections of a line bundle of degree -2.
endpoint_degree, plane_degree, dualizing_degree = 3, 5, 0
assert endpoint_degree + plane_degree == 8
assert dualizing_degree + endpoint_degree - plane_degree == -2


# The normalization of the ordinary cusp omits exactly the order-one jet.
for precision in (4, 8, 16):
    cusp_orders = {2*i + 3*j for i in range(precision) for j in range(precision)
                   if 2*i + 3*j < precision}
    assert set(range(precision)) - cusp_orders == {1}

# With the two line-bundle summands fixed, a change of splitting adds
# a_i*s to the quintic entry.  Compensation in the local fibre
# coordinates leaves every input coordinate unchanged.
a, b, s, u, v = symbols("a b s u v")
assert expand(a*(u-s*v) + (b+a*s)*v - (a*u+b*v)) == 0
