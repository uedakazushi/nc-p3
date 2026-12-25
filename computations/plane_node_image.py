"""The cross-ratio pencil and the two local branches of its incidence image."""
from plane_node_affine import cases, dot, line, orbit, permute


def incidence(a, b, c):
    domains = [orbit(v) for v in (a, b, c)]
    rows = sorted((s, t) for s in domains[1] for t in domains[2]
                  if dot(line(a, s), t) == 0)
    return len(set.union(*domains)), rows


def covectors():
    a, b, c = cases()[1]
    alt = permute(a, (1, 2, 0, 3))
    l = line(a, alt)
    return l, (l[2], l[0], l[1], l[3])


def pencil(x, y, z):
    return y*(z-x), z*(y-x)


if __name__ == "__main__":
    for triple in cases():
        print("union and collinear pairs", incidence(*triple))
    print("normals", covectors())
