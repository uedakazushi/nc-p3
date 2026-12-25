"""Signs and central extensions attached to the common branch labels."""
from itertools import product


def signs(r):
    result = []
    for epsilon, a, b in product((1, -1), repeat=3):
        row = (epsilon*a, epsilon*b, epsilon*a*b)
        if all(value == 1 for value in row[r:]):
            result.append(row)
    return result


def multiply(left, right):
    bit, u = left
    other, v = right
    inversions = sum(x*sum(v[:i]) for i, x in enumerate(u))
    return (bit+other+inversions) % 2, tuple(x ^ y for x, y in zip(u, v))


def kernel(r):
    return list(product(range(2), product(range(2), repeat=r)))


def center(r):
    group = kernel(r)
    return [x for x in group if all(multiply(x, y) == multiply(y, x) for y in group)]


if __name__ == "__main__":
    for r in range(4):
        print("overlap, signs, kernel, center", r, len(signs(r)), len(kernel(r)), len(center(r)))
