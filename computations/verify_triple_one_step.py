"""One-step isomorphism on the negative/reflection closed representatives."""
from sympy import I, cancel
from verify_negative_reflection_incidence import WORDS, blocks, q, twist


def verify():
    a, b, delta, matrices = blocks()

    def aligned(x, y, z, u):
        word = (x, y, z ^ 1, u ^ 1)
        return twist(word) * q[z ^ 1] * q[u] * matrices[x ^ y][x, z ^ 1]

    for x, y, z, u in WORDS:
        coeff = aligned(x, y, z, u)
        assert coeff == aligned(z, y, x, u) == aligned(x, u, z, y)
        high = sum(j >> 1 for j in (x, y, z, u))
        assert high % 2 == 0
        factor = I**((x & 1)+(z & 1)+2-(y & 1)-(u & 1)) * (delta/2)**(high//2-1)
        assert cancel(aligned(y ^ 2, x ^ 2, u ^ 2, z ^ 2) - factor*coeff) == 0
    print("PASS: both axes and one-step isomorphism on 64 words over Q(i)(a,b)")


if __name__ == "__main__":
    verify()
