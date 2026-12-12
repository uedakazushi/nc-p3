"""The fixed-mark map at a hyperplane containing the radical, over F_53."""
import numpy as np
from verify_simple_radical_companion import P, SAMPLES, check, rank
from verify_simple_radical_lines import kernel


def completion(relations):
    # The last coordinate in each factor is the marked one.
    r = relations % P
    assert rank(r.reshape(6, 16)) == 6
    d1 = kernel(r[:, 3, :].T)
    d2 = kernel(r[:, :, 3].T)
    assert d1.shape == d2.shape == (3, 6)
    assert rank(np.vstack([d1, d2])) == 5
    u = (d1 @ r.reshape(6, 16)).reshape(3, 4, 4).transpose(1, 2, 0)
    v = (d2 @ r.reshape(6, 16)).reshape(3, 4, 4)
    right = kernel(u.reshape(4, 12))
    left = kernel(v.reshape(12, 4).T)
    assert right.shape == left.shape == (9, 12)
    phi = np.einsum('iab,kbc,jcd->ijakd', left.reshape(9, 3, 4), r,
                    right.reshape(9, 4, 3)).reshape(81, 54)
    assert rank(phi) == 48


def test(j):
    rows, f, q = SAMPLES[j-1]
    f, q = np.array(f), np.array(q)
    check(j, rows, f, q)
    graph = np.zeros((6, 4, 4), dtype=np.int64)
    graph[:3, :3, 3] = graph[3:, 3, :3] = np.eye(3, dtype=np.int64)
    graph[:, :3, :3] = -np.vstack([f, q]).reshape(6, 3, 3)
    h = np.zeros((4, 4), dtype=np.int64)
    h[:j, :j] = np.eye(j, dtype=np.int64)
    coeff = np.array([2, 3, 4, 5, 1], dtype=np.int64)
    completion(np.concatenate([graph[1:]-coeff[:, None, None]*graph[0], h[None]]))
    print(f"PASS F_53, j={j}, intersection dimension 1, both slice ranks 3, completion rank 48")


if __name__ == "__main__":
    for j in (2, 3):
        test(j)
