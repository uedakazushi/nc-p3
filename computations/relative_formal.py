"""Formal edge normalization with fixed first frame over Q[t]/(t^m)."""
from itertools import combinations, combinations_with_replacement

from sympy import Matrix, eye, zeros


SYM = list(combinations_with_replacement(range(4), 2))
ALT = list(combinations(range(4), 2))


def contraction(theta):
    """Trace the alternating and symmetric slots, splitting off-diagonal terms."""
    k = zeros(4)
    for r, (i, j) in enumerate(ALT):
        for c, (a, b) in enumerate(SYM):
            for p, q in ((a, b), (b, a)):
                if j == q:
                    k[i, p] += theta[r, c]/2
                if i == q:
                    k[j, p] -= theta[r, c]/2
    return k


def blocks(right):
    """Four blocks of the action q -> q right^t on bilinear forms."""
    columns = []
    for pairs in (SYM, ALT):
        for i, j in pairs:
            form = zeros(4)
            form[j, i] = 1 if pairs is SYM else -1
            form[i, j] = 1
            z = form * right.T
            columns.append(Matrix([(z[a, b]+z[b, a])/2 for a, b in SYM]
                                  + [(z[a, b]-z[b, a])/2 for a, b in ALT]))
    m = Matrix.hstack(*columns)
    return m[:10, :10], m[:10, 10:], m[10:, :10], m[10:, 10:]


def transform(theta, frame):
    """Coefficients start at zero; the constant frame coefficient is identity."""
    assert theta[0] == zeros(6, 10) and frame[0] == eye(4)
    matrices = [blocks(g) for g in frame]
    base = []
    graph = []
    for k in range(len(theta)):
        a, _, c, _ = matrices[k]
        for j in range(k+1):
            a = a + matrices[k-j][1]*theta[j]
            c = c + matrices[k-j][3]*theta[j]
        base.append(a)
        for j in range(k):
            c = c - graph[j]*base[k-j]
        graph.append(c)
    return graph


def normalize(theta):
    """The frame is chosen projectively by requiring constant trace four."""
    frame = [eye(4)]
    for k in range(1, len(theta)):
        trial = transform(theta[:k+1], frame+[zeros(4)])
        frame.append(contraction(trial[k]))
    return frame, transform(theta, frame)


def sample(order):
    return [zeros(6, 10)] + [
        Matrix(6, 10, lambda i, j: pow(11*i+j+k, 5, 19)-9)
        for k in range(1, order+1)]


if __name__ == "__main__":
    change, normalized = normalize(sample(5))
    print("frame ranks", [x.rank() for x in change])
    print("contraction ranks", [contraction(x).rank() for x in normalized])
