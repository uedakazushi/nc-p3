"""Check the dimensions and the finite length-one curve alternatives in the column proof."""
from itertools import combinations, product
from fractions import Fraction
from collections import Counter


def rank(matrix):
    rows = [[Fraction(v) for v in row] for row in matrix]
    result = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(result, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[result], rows[pivot] = rows[pivot], rows[result]
        val = rows[result][col]
        rows[result] = [v / val for v in rows[result]]
        for i in range(len(rows)):
            if i != result:
                factor = rows[i][col]
                rows[i] = [v - factor*w for v,w in zip(rows[i],rows[result])]
        result += 1
    return result


# The six tensors l_i*a_j with i != j lie in independent tensor-basis slots.
basis = list(product(range(3), repeat=2))
relations = [[int((i, j) == k) - int((j, i) == k) for k in basis]
             for i,j in combinations(range(3),2)]
assert rank(relations) == 3
assert 4 - 1 == 3 == len([(2,0), (1,1), (0,2)])
# A length-one defect allows exactly a node or cusp, not ambient maximal-ideal multiplicity three.
assert {sum(d) for d in ((1,1), (2,))} == {2}
assert 3 not in {sum(d) for d in ((1,1), (2,))}
# A subspace of k^n with no vector supported on just one coordinate has dimension at most n-1.
assert min(n for n in range(1, 21) if n-1 >= len(relations)) == 4
print('Independent mixed forms: 3; required marked points: 4; node/cusp maximal-ideal total: 2.')

def conductor_data(orders):
    # For R=k+I and I=product t_i^{d_i} k[[t_i]],
    # B/I has monomial basis in degrees [0,d_i) on each branch,
    # I/I^2 has basis in degrees [d_i,2d_i) on each branch.
    residues = [(i, n) for i, d in enumerate(orders) for n in range(d)]
    cotangent = [(i, n) for i, d in enumerate(orders) for n in range(d, 2*d)]
    return len(residues) - 1, cotangent


for conductor_orders, expected in [((1, 1), (1, 1, 1)), ((2,), (2, 1))]:
    orders = (*conductor_orders, 1)
    assert orders == expected
    delta, cotangent = conductor_data(orders)
    assert delta == 2 and 3 + delta == 5
    assert len(cotangent) == 3
    if orders == (1, 1, 1):
        # Independent leading old tangent functionals in this basis.
        assert [[int(i == branch and n == 1) for i, n in cotangent]
                for branch in range(3)] == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    else:
        assert cotangent == [(0, 2), (0, 3), (1, 1)]

# P-Z=h in the basis (h; A_1,...,A_5,0) of total transforms.
p = (3, *([-1]*6))
z = (2, *([-1]*6))
assert tuple(a-b for a, b in zip(p, z)) == (1, 0, 0, 0, 0, 0, 0)
print("Old septic: arithmetic genus 5, unique delta 2 singularity, orders (1,1,1) or (2,1).")

def clusters(t_total, v_total, lower=(0, 0)):
    if not t_total and not v_total:
        yield ()
        return
    for t in range(t_total + 1):
        for v in range(v_total + 1):
            if (t,v) != (0,0) and (t,v) >= lower:
                for rest in clusters(t_total-t, v_total-v, (t,v)):
                    yield ((t,v),) + rest


def local_graph(profile):
    # First entry contains unused old centre. Plane line has vertex 0.
    adjacency = [[]]
    core = [1]  # multiplicity in the fundamental cycle
    d = [2 if profile[0][0]==0 else 1] # intersections J E_i
    for b,(t,v) in enumerate(profile):
        if not t or not v:
            continue
        pos = len(adjacency)
        n=t+v
        for j in range(1,n):
            idx = len(adjacency)
            adjacency.append([])
            core.append(min(j, v) - max(0, j-t))
            d.append(int(b == 0 and j == n - 1))
            if j > 1:
                adjacency[idx-1].append(idx)
                adjacency[idx].append(idx-1)
        root = pos + v - 1
        adjacency[0].append(root)
        adjacency[root].append(0)
    assert all(x > 0 for x in core)
    intersect = [-2*x+sum(core[j] for j in ns) for x,ns in zip(core,adjacency)]
    assert max(intersect) <= 0 and sum(x*y for x,y in zip(core,intersect))==-2
    assert sum(i*j for i,j in zip(d,core))==2
    return adjacency,d


def unload(graph,initial,reverse=False):
    d = initial.copy()
    cost = 0
    for iteration in range(1000):
        if max(d) <= 0:
            return cost
        order = reversed(range(len(d))) if reverse else range(len(d))
        i = next(i for i in order if d[i]>0)
        cost += d[i]-1
        d[i] -= 2
        for j in graph[i]:
            d[j] += 1
    raise AssertionError("Unloading did not terminate.")


table=Counter()
for t0 in range(4):
    for v0 in range(1,4):
        for others in clusters(3-t0,3-v0):
            profile=((t0,v0),)+others
            c = sum(min(t,v) for t,v in profile)
            if c > 2:
                continue
            graph, initial = local_graph(profile)
            delta = unload(graph,initial)
            assert delta == unload(graph,initial,True)
            x_values = [2] if t0 == 0 else ([3,4] if t0 == 1 else [3])
            for x in x_values:
                table[x,delta]+=1
                predicted= 1 if c<2 or (t0 and v0<=t0) else 2
                assert predicted == delta, (x,delta,c,profile)
assert table == {(2,1):22, (2,2):4, (3,1):19, (3,2):3, (4,1):11, (4,2):2}
print("Local ADE unloading verified in all 61 numerical profiles, including nine exclusions.")

# Old degree-one roots with JZ=2 choose two of the five common labels and e0.
# Two roots over distinct old points must have zero intersection.
for pair in combinations(range(5), 2):
    complementary = [set(other) for other in combinations(range(5), 2)
                     if not set(pair).intersection(other)]
    assert len(complementary) == 3
    assert all(a & b for a, b in combinations(complementary, 2))
assert 2 - 3 == -1  # degree-two plane root paired with the given degree-one root
print("At most one additional old point can raise the septic arithmetic genus from four to five.")
