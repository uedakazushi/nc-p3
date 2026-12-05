"""Compute quartic-center lifting over the equal-characteristic truncated ring."""

import numpy as np
from itertools import product
from functools import cache
from flint import nmod_mat
from verify_binary_component_crossing import PRIME, mod_kernel, reduced, sample, tangent_data
from verify_double_binary_transversal import OCTAVIC, marked_directions
from verify_rank_fifteen_opposite_kernels import CharacterSystem, PLUS, FIRST, SECOND, BOTH, scaled_cut, schur_source

P=PRIME

def mul(a,b,op):
    return np.array([sum(op(a[i],b[j-i]) for i in range(j+1))%P for j in range(len(a))])

def reduce_units(a):
    a=a.copy()%P
    piv=[]
    for j in range(a.shape[2]):
        r=len(piv)
        nonzero=np.flatnonzero(a[0,r:,j])
        if not len(nonzero): continue
        k=r+nonzero[0]
        a[:,[r,k]]=a[:,[k,r]]
        entry=a[:,r,j].copy()
        inv=[pow(int(entry[0]),-1,P)]
        for d in range(1, len(a)):
            inv.append(-sum(entry[i]*inv[d-i] for i in range(1,d+1))*inv[0]%P)
        a[:,r]=mul(inv,a[:,r],np.multiply)
        factors=a[:,:,j].copy()
        factors[:,r]=0
        a=(a-mul(factors,a[:,r],np.outer))%P
        piv.append(j)
    return a,piv

def quotient(rows, width, precision):
    a=np.stack(rows,axis=1) if rows else np.zeros((precision,0,width),dtype=np.int64)
    r,piv=reduce_units(a)
    free=[i for i in range(width) if i not in piv]
    proj=np.zeros((precision,len(free),width),dtype=np.int64)
    proj[0,:,free]=np.eye(len(free),dtype=np.int64)
    proj[:,:,piv]=-r[:,:len(piv),free].transpose(0,2,1)%P
    return proj,free,r[:,len(piv):]

def center(tensors, *, with_words=False):
    precision = len(tensors)
    rules=[]
    for p in range(4):
        cut=tensors.reshape((precision,)+(4,)*4).transpose((0,)+tuple(1+(p+j)%4 for j in range(4))).reshape(precision,16,16)
        rows,piv=reduce_units(cut.transpose(0,2,1))
        assert len(piv)==6 and not rows[:,6:].any()
        rules.append(rows[:,:6].reshape(precision,6,4,4))
    words={(p,0):[()] for p in range(4)}
    prefix={}
    @cache
    def image(p,w):
        if not w:
            result = np.zeros((precision, 1), dtype=np.int64)
            result[0, 0] = 1
            return result
        return mul(prefix[p,len(w),w[0]],image((p+1)%4,w[1:]),np.matmul)
    for n,p in product(range(1,6),range(4)):
        next_p=(p+1)%4
        tails=words[next_p,n-1]
        cols=[(i,)+w for i in range(4) for w in tails]
        width=len(tails)
        rows=[]
        if n>=2:
            for r in range(6):
                for w in words[(p+2)%4,n-2]:
                    pieces=[sum(mul(rules[p][:,r,i,j],image(next_p,(j,)+w),np.multiply) for j in range(4)) for i in range(4)]
                    rows.append(np.concatenate(pieces,axis=1)%P)
        proj,free,residual=quotient(rows, len(cols), precision)
        assert not residual.any()
        assert len(free)==(n+1)*(n+2)*(n+3)//6
        words[p,n]=[cols[i] for i in free]
        for i in range(4):
            prefix[p,n,i]=proj[:,:,i*width:(i+1)*width]
    equations=[]
    for p,i in product(range(4),repeat=2):
        next_p=(p+1)%4
        block=np.zeros((precision,56,140),dtype=np.int64)
        block[:,:,35*p:35*(p+1)]=np.stack([image(p,w+(i,)) for w in words[p,4]],axis=2)
        block[:,:,35*next_p:35*(next_p+1)]=-np.stack([image(p,(i,)+w) for w in words[next_p,4]],axis=2)
        equations.append(block)
    reduced_rows, pivots = reduce_units(np.concatenate(equations, axis=1))
    if with_words:
        return reduced_rows, pivots, words
    return reduced_rows, pivots

def residual_coefficients(tensor, layers):
    """Schur determinant after scaling out the twelve row and column factors."""
    zero = np.zeros((16, 16), dtype=np.int64)
    layers = [{PLUS: tensor}, *layers]
    cuts = np.array([
        scaled_cut(layers[d].get(PLUS, zero), layers[d + 1].get(FIRST, zero),
                   layers[d + 1].get(SECOND, zero), layers[d + 2].get(BOTH, zero))
        for d in range(len(layers) - 2)
    ])
    rows, pivots = reduce_units(cuts)
    assert len(pivots) == 14
    free = [j for j in range(16) if j not in pivots]
    schur = rows[:, 14:, free]
    assert not schur[:2].any()
    return [
        sum(int(schur[i, 0, 0]) * int(schur[d - i, 1, 1])
            - int(schur[i, 0, 1]) * int(schur[d - i, 1, 0])
            for i in range(2, d - 1)) % P
        for d in range(4, len(layers))
    ]


def main(on_compatible_jet=None):
    w, integral, kernel, inverse = sample(OCTAVIC, 1)
    _, mixed, _ = tangent_data(integral, kernel, inverse)
    systems = {tag: CharacterSystem(kernel, tag) for tag in (PLUS, FIRST, SECOND, BOTH)}
    u, v = map(reduced, marked_directions())
    samples = []
    for axis, roots in ((u, [356, 653]), (v, [135, 874])):
        for root in roots:
            first = {PLUS: root * axis % P, FIRST: mixed[FIRST], SECOND: mixed[SECOND]}
            source = schur_source(2, [first], inverse)
            second = {tag: systems[tag].solve(mat) for tag, mat in source.items()}
            layers = [reduced(w), sum(first.values()) % P, sum(second.values()) % P]
            rows, pivots = center(np.array(layers))
            assert len(pivots) == 135
            assert [nmod_mat(a.tolist(), P).rank() for a in rows[:, 135:]] == [0, 0, 2]

            samples.append((axis, root, first, second, rows[2, 135:].flatten().tolist()))

    linear = []
    tangent_directions = []
    for tag, system in systems.items():
        frame = mod_kernel(system.jacobian).T
        for vector in frame:
            direction = (vector @ system.basis.reshape(-1, 256)).reshape(16, 16) % P
            rows, pivots = center(np.array([reduced(w), direction]))
            assert len(pivots) == 135 and not rows[0, 135:].any()
            linear.append(rows[1, 135:].flatten().tolist())
            tangent_directions.append((tag, direction))
    assert nmod_mat(linear, P).rank() == 1
    center_column = next(j for row in linear for j, value in enumerate(row) if value)
    for axis, root, first, second, obstruction in samples:
        assert nmod_mat(linear + [obstruction], P).rank() == 1

        def cubic_conditions(second_layer):
            source = schur_source(3, [first, second_layer], inverse)
            return [
                int(value)
                for tag in systems
                for value in systems[tag].obstruction(source.get(tag, np.zeros((16, 16), dtype=np.int64)))
            ]

        original = np.array(cubic_conditions(second), dtype=np.int64)
        conditions = []
        for (tag, direction), row in zip(tangent_directions, linear):
            adjusted = dict(second)
            adjusted[tag] = (adjusted.get(tag, 0) + direction) % P
            difference = (np.array(cubic_conditions(adjusted)) - original) % P
            conditions.append([row[center_column], *difference.tolist()])
        target = [obstruction[center_column], *original.tolist()]
        rank = nmod_mat(conditions, P).rank()
        augmented_rank = nmod_mat(conditions + [target], P).rank()
        assert rank == augmented_rank == 1
        index = next(i for i, row in enumerate(conditions) if row[0])
        scale = -target[0] * pow(conditions[index][0], -1, P) % P
        tag, tangent = tangent_directions[index]
        adjusted = dict(second)
        adjusted[tag] = (adjusted.get(tag, 0) + scale * tangent) % P
        assert not any(cubic_conditions(adjusted))
        layers = [reduced(w), sum(first.values()) % P, sum(adjusted.values()) % P]
        rows, pivots = center(np.array(layers))
        assert len(pivots) == 135 and not rows[:, 135:].any()
        print("Five center classes lift after tangent adjustment; cubic adjacent conditions vanish.")
        # Adding the marked direction to the second coefficient preserves both
        # linear conditions. Its derivative on the initial residual equation
        # is nonzero, so it can prescribe the next coefficient of that equation
        # whenever this jet is lifted in the smooth four-coordinate chart.
        shifted = dict(adjusted)
        shifted[PLUS] = (shifted.get(PLUS, 0) + axis) % P
        assert not any(cubic_conditions(shifted))
        layers[2] = sum(shifted.values()) % P
        rows, pivots = center(np.array(layers))
        assert len(pivots) == 135 and not rows[:, 135:].any()
        derivative = 2 * root * (691 * 546 if axis is u else 664 * 570)
        assert derivative % P
        print("Marked second-order shift preserves both lifting conditions and is transverse to the residual tangent cone.")
        residual_values = []
        for trial_number in range(3):
            shift = trial_number
            if trial_number == 2:
                constant, shifted_value = residual_values
                shift = -constant * pow((shifted_value - constant) % P, -1, P) % P
            second_layer = dict(adjusted)
            second_layer[PLUS] = (second_layer[PLUS] + shift * axis) % P
            assert not any(cubic_conditions(second_layer))
            source = schur_source(3, [first, second_layer], inverse)
            third = {tag: systems[tag].solve(mat) for tag, mat in source.items()}
            cubic_layers = [
                reduced(w), sum(first.values()) % P,
                sum(second_layer.values()) % P, sum(third.values()) % P,
            ]
            rows, pivots = center(np.array(cubic_layers))
            assert len(pivots) == 135 and not rows[:3, 135:].any()
            obstruction = rows[3, 135:]
            assert nmod_mat(obstruction.tolist(), P).rank() == 2
            assert nmod_mat(linear + [obstruction.flatten().tolist()], P).rank() == 1
            def quartic_conditions(third_layer):
                source = schur_source(4, [first, second_layer, third_layer], inverse)
                zero = np.zeros((16, 16), dtype=np.int64)
                return np.array([
                    int(value)
                    for tag in systems
                    for value in systems[tag].obstruction(source.get(tag, zero))
                ])

            original = quartic_conditions(third)
            conditions = []
            for (tag, tangent), row in zip(tangent_directions, linear):
                trial = dict(third)
                trial[tag] = (trial.get(tag, 0) + tangent) % P
                change = (quartic_conditions(trial) - original) % P
                conditions.append([row[center_column], *change.tolist()])
            target = [int(obstruction.flatten()[center_column]), *original.tolist()]
            rank = nmod_mat(conditions, P).rank()
            augmented = nmod_mat(conditions + [target], P).rank()
            assert rank == augmented == 1
            index = next(i for i, row in enumerate(conditions) if row[0])
            scale = -target[0] * pow(conditions[index][0], -1, P) % P
            tag, tangent = tangent_directions[index]
            third[tag] = (third.get(tag, 0) + scale * tangent) % P
            assert not quartic_conditions(third).any()
            def lift_to_five(third):
                source = schur_source(4, [first, second_layer, third], inverse)
                fourth = {tag: systems[tag].solve(mat) for tag, mat in source.items()}
                cubic_layers[3] = sum(third.values()) % P
                layers = [*cubic_layers, sum(fourth.values()) % P]
                rows, pivots = center(np.array(layers))
                assert len(pivots) == 135 and not rows[:4, 135:].any()
                obstruction = rows[4, 135:].flatten().tolist()
                assert nmod_mat(rows[4, 135:].tolist(), P).rank() == 2
                assert nmod_mat(linear + [obstruction], P).rank() == 1
                def quintic_conditions(fourth_layer):
                    source = schur_source(5, [first, second_layer, third, fourth_layer], inverse)
                    zero = np.zeros((16, 16), dtype=np.int64)
                    return np.array([
                        int(value)
                        for tag in systems
                        for value in systems[tag].obstruction(source.get(tag, zero))
                    ])

                original = quintic_conditions(fourth)
                conditions = []
                for (tag, tangent), row in zip(tangent_directions, linear):
                    trial = dict(fourth)
                    trial[tag] = (trial.get(tag, 0) + tangent) % P
                    change = (quintic_conditions(trial) - original) % P
                    conditions.append([row[center_column], *change.tolist()])
                target = [int(obstruction[center_column]), *original.tolist()]
                rank = nmod_mat(conditions, P).rank()
                augmented = nmod_mat(conditions + [target], P).rank()
                assert rank == augmented == 1
                index = next(i for i, row in enumerate(conditions) if row[0])
                scale = -target[0] * pow(conditions[index][0], -1, P) % P
                tag, tangent = tangent_directions[index]
                fourth[tag] = (fourth.get(tag, 0) + scale * tangent) % P
                assert not quintic_conditions(fourth).any()
                source = schur_source(5, [first, second_layer, third, fourth], inverse)
                fifth = {tag: systems[tag].solve(mat) for tag, mat in source.items()}
                return fourth, fifth

            fourth, fifth = lift_to_five(third)
            coeffs = residual_coefficients(reduced(w), [first, second_layer, third, fourth, fifth])
            assert coeffs[0] == 0
            residual_values.append(coeffs[1])
            if trial_number != 2:
                continue
            assert coeffs[1] == 0

            def lift_to_six(third, fourth, fifth):
                prior = [first, second_layer, third, fourth]
                fifth_tensors = [reduced(w), *(sum(layer.values()) % P for layer in [*prior, fifth])]
                rows, pivots = center(np.array(fifth_tensors))
                assert len(pivots) == 135 and not rows[:5, 135:].any()
                obstruction = rows[5, 135:].flatten().tolist()
                assert nmod_mat(rows[5, 135:].tolist(), P).rank() == 2
                assert nmod_mat(linear + [obstruction], P).rank() == 1

                def sixth_conditions(fifth_layer):
                    source = schur_source(6, [*prior, fifth_layer], inverse)
                    zero = np.zeros((16, 16), dtype=np.int64)
                    return np.array([
                        int(value)
                        for tag in systems
                        for value in systems[tag].obstruction(source.get(tag, zero))
                    ])

                original = sixth_conditions(fifth)
                conditions = []
                for (tag, tangent), row in zip(tangent_directions, linear):
                    candidate = dict(fifth)
                    candidate[tag] = (candidate.get(tag, 0) + tangent) % P
                    change = (sixth_conditions(candidate) - original) % P
                    conditions.append([row[center_column], *change.tolist()])
                target = [obstruction[center_column], *original.tolist()]
                rank = nmod_mat(conditions, P).rank()
                augmented = nmod_mat(conditions + [target], P).rank()
                assert rank == augmented == 1
                index = next(i for i, row in enumerate(conditions) if row[0])
                scale = -target[0] * pow(conditions[index][0], -1, P) % P
                tag, tangent = tangent_directions[index]
                fifth[tag] = (fifth.get(tag, 0) + scale * tangent) % P
                assert not sixth_conditions(fifth).any()
                source = schur_source(6, [*prior, fifth], inverse)
                sixth = {tag: systems[tag].solve(mat) for tag, mat in source.items()}
                values = residual_coefficients(reduced(w), [*prior, fifth, sixth])
                fifth_tensors[-1] = sum(fifth.values()) % P
                return values, np.array(fifth_tensors)

            sixth_values = []
            for choice in range(3):
                cubic_shift = choice
                if choice == 2:
                    constant, displaced = sixth_values
                    cubic_shift = -constant * pow((displaced - constant) % P, -1, P) % P
                changed = dict(third)
                changed[PLUS] = (changed.get(PLUS, 0) + cubic_shift * axis) % P
                assert not quartic_conditions(changed).any()
                fourth, fifth = lift_to_five(changed)
                values, lifted = lift_to_six(changed, fourth, fifth)
                assert values[:2] == [0, 0]
                sixth_values.append(values[2])
            assert sixth_values[-1] == 0
            if on_compatible_jet is not None:
                on_compatible_jet(lifted)
            print("Joint lift with the residual coefficient zero through degree six; cubic shift =",
                  cubic_shift, flush=True)

    print("Rank-two second-order obstruction on chosen corrections; it lies in the first-order span.")


if __name__ == "__main__":
    main()
