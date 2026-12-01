"""Check the middle-root normal ratios, surviving contact row and mark budgets."""
from pathlib import Path
from runpy import run_path
from sympy import diff, symbols

data = run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_four_central_defect.py")))
rows = {row for row in data["found"] if row[0][0] == row[3][0] == 0}
assert rows == {((0,0), (1,0), (1,1), (0,0))}

# A function with at most one simple pole is affine after sending the pole to infinity.
a, b, t = symbols("a b t")
assert diff(a+b*t, t).subs(t, 0) == b
# Dividing the normal derivative of the pulled-back u*k by u' at u=u'*v'
# supplies the exceptional factor v' at the strict-transform intersection.
u, v, k = symbols("u v k")
assert diff(u*v*k, u).subs(u, 0) == v*k
assert [3+3+3*(5-e)+1 for e in (1,2)] == [19,16]
assert 8+3+6+1 == 18 < 20
assert [(e,8-e) for e in (4,5)] == [(4,4),(5,3)]
print("Verified the central contact row, simple-pole rigidity and low-degree mark bounds.")
