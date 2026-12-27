"""Cross ratios and the ordered pair of even theta characteristics."""
from itertools import combinations, permutations

from sympy import cancel, symbols

INDEX = tuple(range(6))  # o,i,q,f,r,e
G = (1, 0, 2, 3, 4, 5)
H = (4, 3, 5, 1, 0, 2)


def cross_ratios():
    f, r, e = symbols("f r e")
    pts = ((0, 1), (1, 0), (1, 1), (f, 1), (r, 1), (e, 1))
    def transformed(sigma):
        def det(a, b):
            x, y = pts[sigma[a]]
            u, v = pts[sigma[b]]
            return x*v - u*y

        def cr(a, b, c, d):
            return cancel(det(c, a)*det(d, b)/(det(c, b)*det(d, a)))

        return cr(0, 1, 3, 4), cr(0, 1, 4, 5), cr(0, 2, 4, 3)

    x, y, z = transformed(INDEX)
    F = cancel((1-x*z)/(1-z))
    residues = [F-f, F/x-r, F/(x*y)-e]
    for sigma, expected in [(G, (1/x, 1/y, x*z)), (H, (x, z, y))]:
        residues.extend(a-b for a, b in zip(transformed(sigma), expected))
    return tuple(map(cancel, residues))


def factors():
    a, b, t, v = symbols("a b t v")
    R = (t-a*b)/(t+a*b)
    F = (a-b)/(a+b)
    k = a*(t-b*b)/(b*(t-a*a))
    L = cancel(-(F+R)/(F-R)*(v-R)/(v+R)/k)
    W = 4*(t-a*b)**2/((t-a*a)*(t-b*b))
    return (cancel(((k-1)/(k+1))**2-F**2/R**2),
            cancel(((L-1)/(L+1))**2-R**2/v**2),
            cancel(W/(W-4)-R**2*(1-F**2)/(F**2*(1-R**2))))


def partition(triple):
    return frozenset((frozenset(triple), frozenset(INDEX)-frozenset(triple)))


def permute(sigma, theta):
    return frozenset(frozenset(sigma[i] for i in part) for part in theta)


def theta_group():
    even = {partition(triple) for triple in combinations(INDEX, 3)}
    pair = partition((0, 1, 2)), partition((0, 1, 5))
    orbit, stabilizer, kernel = set(), set(), set()
    for sigma in permutations(INDEX):
        image = tuple(permute(sigma, theta) for theta in pair)
        orbit.add(image)
        if image == pair:
            stabilizer.add(sigma)
        if all(permute(sigma, theta) == theta for theta in even):
            kernel.add(sigma)
    generated = {INDEX}
    for _ in range(4):
        generated |= {tuple(g[s[i]] for i in INDEX) for g in (G, H) for s in generated}
    assert generated == stabilizer
    return len(even), len(orbit), len(stabilizer), len(kernel)


if __name__ == "__main__":
    assert cross_ratios() == (0,)*9
    assert factors() == (0,)*3
    assert theta_group() == (10, 90, 8, 1)
    print("Twelve rational identities, ten partitions and ninety ordered pairs verified.")
