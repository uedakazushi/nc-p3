"""Verify middle pairings on a quartic cut using only degrees 0 to 6 over QQ.

Preconditions: standard Frobenius window and four successively normal
vertex-diagonal quartics.  Normality is a separate hypothesis.
The compressed solve uses the domain implication for the finite Walsh test.  A bad cut
or a bad certificate does not rule out a different certificate.
"""

from random import Random

from finite_rank_recognition import I, Paths, fmpq_mat, nmod_mat

HALF = (1, 4, 10, 20, 31, 40, 44)
RANKS = (136, 129, 104, 70, 36, 15, 4)


def small_cut(edges, quartics):
    cut = Paths(edges, quartics)
    if not all(cut.check(n, HALF[n]) for n in range(1, 7)):
        return None
    return cut if cut.top_socle(6) else None


def right(cut, start, n):
    """Four matrices on columns, n-1 to n, in the chosen path bases."""
    arrows = [fmpq_mat(HALF[n], HALF[n-1]) for _ in I]
    for a, row in cut.steps[start][n].items():
        for b, value in row.items():
            arrows[a % 4][b, a//4] = value
    return arrows


def dual_left(cut, end, n):
    """Dual of prepending a letter to paths of length n-1 ending at end."""
    start = (end-n) % 4
    result = [fmpq_mat(HALF[n-1], HALF[n]) for _ in I]
    for i, word in enumerate(cut.bases[(start+1) % 4][n-1]):
        for a in I:
            for j, c in cut.image(start, (a,)+word).items():
                result[a][i, j] = c
    return result


def span(arrows):
    return fmpq_mat([sum((m.tolist()[i] for m in arrows), [])
                     for i in range(arrows[0].nrows())]).rank()


def insertion(relations, arrows):
    """Insert R after one known multiplication. The last arrow is formal."""
    a, b = arrows[0].ncols(), arrows[0].nrows()
    cols = fmpq_mat(4*b, a*len(relations))
    for t, rel in enumerate(relations):
        for k, c in rel.items():
            i, j = divmod(k, 4)
            for row, values in enumerate(arrows[i].tolist()):
                for col, value in enumerate(values):
                    if value:
                        cols[4*row+j, a*t+col] += c*value
    return cols


def middle_data(cut, start):
    """Return (right arrows, dual arrows, first insertion) or None."""
    down = [dual_left(cut, start, n) for n in range(6, 0, -1)]
    if any(span(v) != HALF[5-i] for i, v in enumerate(down)):
        return None
    up = right(cut, start, 6)
    first = None
    for i, arrows in enumerate([up]+down):
        block = insertion(cut.edges[(start+5+i) % 4], arrows)
        if block.rank() != RANKS[i]:
            return None
        if i == 0:
            first = block
    return up, down[0], first


def fits(data, pairing):
    """A column x goes to the functional with column pairing*x."""
    if data is None or pairing.nrows() != 44 or pairing.ncols() != 44:
        return False
    if not pairing.det():
        return False
    _, down, first = data
    factors = [v*pairing for v in down]
    combined = fmpq_mat([[factors[i][r, j] for j in range(44) for i in I]
                         for r in range(40)])
    return not (combined*first)


def pivots(rows):
    rr, rank = rows.rref()
    return [next(j for j in range(rr.ncols()) if rr[i, j]) for i in range(rank)]


def kernels(rows, matrix):
    if isinstance(rows, nmod_mat):
        n, count = rows.nullspace()
        return matrix([r[:count] for r in n.tolist()])
    rr, rank = rows.rref()
    idx = [next(j for j in range(rr.ncols()) if rr[i, j]) for i in range(rank)]
    other = sorted(set(range(rr.ncols()))-set(idx))
    out = fmpq_mat(rr.ncols(), len(other))
    for k, j in enumerate(other):
        out[j, k] = 1
        for i in range(rank):
            out[idx[i], k] = -rr[i, j]
    return out


def stack(blocks, matrix):
    return matrix([row for a in blocks for row in a.tolist()])


def combine(coeff, blocks):
    return sum((a*b for a, b in zip(coeff[1:], blocks[1:])), coeff[0]*blocks[0])


def maps(data):
    """Four source maps from the cokernel presentation, four target maps."""
    _, target, first = data
    q = kernels(first.transpose(), fmpq_mat).transpose()
    return [fmpq_mat([row[i::4] for row in q.tolist()]) for i in I], target


def samples(source, matrix):
    """Try pencils first. Standard columns below ensure termination."""
    rng = Random(1301)
    for _ in range(12):
        a = [rng.randrange(1, 31) for i in I]
        n = kernels(combine(a, source), matrix)
        for _ in range(2):
            yield n*matrix([[rng.randrange(1, 31)] for _ in range(n.ncols())])
    for j in range(44):
        yield matrix([[int(i == j)] for i in range(44)])


def compress(source, target, prime=None, seeds=None):
    """Produce a homogeneous system for intertwiners and its reconstruction map.

    If prime is supplied, source and target must already be over that field.
    None means a failed precondition. Over a finite field this is inconclusive.
    """
    matrix = fmpq_mat if prime is None else lambda rows: nmod_mat(rows, prime)
    u = stack(target, matrix)
    if u.rank() != 44:
        return None
    # Each image of a chosen basis vector of the 40-space is a matrix
    # with a column per scalar parameter. Pad at the end only.
    basis = []
    images = []
    leftover = []
    size = 0

    def pad(m):
        return matrix([r+[0]*(size-len(r)) for r in m.tolist()])

    for x in (samples(source, matrix) if seeds is None else seeds):
        add = [(a*x).transpose().tolist()[0] for a in source]
        old = len(basis)
        block = matrix(basis+add).transpose()
        new = [j-old for j in pivots(block) if j >= old]
        if not new:
            continue
        if len(new) == 4:
            y = matrix([[0]*size+[int(i == j) for i in range(44)] for j in range(44)])
            size += 44
        else:
            # Solve one relation B(a)y = -Psi(h) on independent rows.
            dep = kernels(block, matrix).transpose().tolist()[0]
            a = combine(dep[old:], target)
            cols = pivots(a)
            if len(cols) < 34:
                return None
            rows = pivots(a.transpose())
            free = sorted(set(range(44))-set(cols))
            b = matrix([[a[i, j] for j in cols] for i in rows])
            c = matrix([[a[i, j] for j in free] for i in rows])
            rhs = -combine(dep[:old], [pad(m) for m in images]) if old else None
            r0 = rhs.tolist() if old else [[] for _ in range(40)]
            val = b.inv()*matrix([r0[i]+r for i, r in zip(rows, (-c).tolist())])
            vectors = dict(zip(cols, val.tolist()))
            for i, j in enumerate(free):
                vectors[j] = [0]*size+[int(i == k) for k in range(len(free))]
            y = matrix([vectors[j] for j in range(44)])
            size += len(free)
        for j in new:
            basis.append(add[j])
            images.append(target[j]*y)
        for j in set(I)-set(new):
            leftover.append((add[j], target[j]*y))
        if len(basis) == 40:
            break
    if len(basis) != 40 or not size:
        return None
    assert size <= 440
    # The image of any vector under Psi, in the chosen 40-vector basis.
    flat = matrix([[c for r in pad(m).tolist() for c in r] for m in images])
    psi = matrix(basis).inv()*flat
    checks = []
    if leftover:
        actual = matrix([v for v, m in leftover])*psi
        checks.append(stack([pad(m) for v, m in leftover], matrix) -
                      matrix([row[j:j+size] for row in actual.tolist()
                              for j in range(0, 40*size, size)]))
    # B Phi = diag(Psi) A, with B a split injection.
    select = pivots(u.transpose())
    rows = u.tolist()
    ub = matrix([rows[j] for j in select])
    ua = ub.inv()
    prod = [(a.transpose()*psi).tolist() for a in source]
    out = []
    for j in range(44):
        values = [row[j][k:k+size] for row in prod for k in range(0, 40*size, size)]
        col = ua*matrix([values[t] for t in select])
        out.append(col)
        checks.append(matrix(values)-u*col)
    return stack(checks, matrix), stack(out, matrix)


def recover(data, *, seeds=None):
    """Characteristic-zero solve for one start under the Walsh hypotheses."""
    if data is None:
        return None
    result = compress(*maps(data), seeds=seeds)
    if result is None:
        return None
    system, lift = result
    if system.rank() != system.ncols()-1:
        return None
    vector = lift*kernels(system, fmpq_mat)
    pairing = fmpq_mat(44, 44, [r[0] for r in vector.tolist()]).transpose()
    return pairing if fits(data, pairing) else None


def accepts(edges, quartics, witnesses=None):
    """With witnesses, check a normal cut. Without them assume the finite Walsh test."""
    cut = small_cut(edges, quartics)
    if cut is None:
        return False
    for p in I:
        data = middle_data(cut, p)
        if data is None:
            return False
        if witnesses is None:
            if recover(data) is None:
                return False
        elif not fits(data, witnesses[p]):
            return False
    return True


def lift_pairing(data, trials=24):
    """Seek a rational witness using prime fields. None is inconclusive."""
    if data is None:
        return None
    from flint import nmod
    from sympy import prevprime
    from verify_middle_cut import rational_lift

    source, target = maps(data)
    modulus, values, pivot = 1, [0]*1936, None
    prime = 1 << 30
    for _ in range(trials):
        prime = int(prevprime(prime))

        def mod(rows):
            return nmod_mat(rows, prime)

        def reduce_matrix(m):
            return mod([[nmod(c, prime) for c in row] for row in m.tolist()])

        try:
            result = compress([reduce_matrix(v) for v in source],
                              [reduce_matrix(v) for v in target], prime)
        except ZeroDivisionError:
            continue
        if result is None:
            continue
        constraints, reconstruction = result
        kernel = kernels(constraints, mod)
        if kernel.ncols() != 1:
            continue
        vector = [int(x[0]) for x in (reconstruction*kernel).tolist()]
        if not any(vector):
            continue
        if pivot is None:
            pivot = next(i for i, c in enumerate(vector) if c)
        if not vector[pivot]:
            continue
        scale = pow(vector[pivot], -1, prime)
        inv = pow(modulus, -1, prime)
        for i, c in enumerate(vector):
            values[i] += modulus*((c*scale-values[i])*inv % prime)
        modulus *= prime
        entries = [rational_lift(c, modulus) for c in values]
        if None not in entries and entries[pivot] == 1:
            candidate = fmpq_mat(44, 44, entries).transpose()
            if fits(data, candidate):
                return candidate, constraints.ncols(), modulus.bit_length()
    return None
