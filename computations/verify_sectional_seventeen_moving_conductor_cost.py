"""Check the local length squeeze and filter the five projected quintic profiles."""
from itertools import product

admissible = [(w, length, contact) for w, length, contact in
              product(range(1, 4), range(1, 4), range(5))
              if w <= length and (contact == 0 or contact >= 2)]
assert [(l, i) for w, l, i in admissible if w == 1 and w+2*l+i <= 4] == [(1, 0)]
assert all(w+2*l+i >= 3*w for w, l, i in admissible)
double_rows = [(2,), (2, 2), (1, 3), (), ()]
assert [i for i, row in enumerate(double_rows, 1) if 2 in row] == [1, 2]
print("Moving-conductor lengths and mixed triple-center profiles verified.")
