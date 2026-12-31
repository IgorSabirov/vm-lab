"""Площадь интерфейса по скрытой поверхности равных шаров. Только измерение."""
from functools import lru_cache
import numpy as np
from scipy.spatial import cKDTree

R = 0.675
D = 2.0 * R


@lru_cache(maxsize=8)
def _grid(n):
    """Равные веса на сфере, азимут меняется на золотой угол."""
    if not isinstance(n, (int, np.integer)) or n <= 0:
        raise ValueError("positive integer point count required")
    i = np.arange(n, dtype=float)
    z = 1.0 - 2.0 * (i + 0.5) / n
    phi = (np.pi * (3.0 - np.sqrt(5.0))) * i
    h = np.sqrt(1.0 - z * z)
    return np.column_stack((h * np.cos(phi), h * np.sin(phi), z))


def _cover(count, src, vec, dirs):
    """Объединение сферических шапок по каждому атому, без двойного счёта."""
    hit = np.zeros((count, len(dirs)), dtype=bool)
    if len(src):
        order = np.argsort(src, kind="stable")
        src, vec = src[order], vec[order]
        start = np.r_[0, 1 + np.flatnonzero(src[1:] != src[:-1])]
        # |R*u - v| < R  <=>  u.v > (v.v)/(2R)
        inside = (vec @ dirs.T) > (np.einsum("ij,ij->i", vec, vec) / D)[:, None]
        hit[src[start]] = np.logical_or.reduceat(inside, start, axis=0)
    return hit


def _side(tree, other, i, j, dirs):
    # На неприкоснувшихся атомах потеря поверхности равна нулю.
    idx, local = np.unique(i, return_inverse=True)
    pos = tree.data[idx]
    remote = _cover(len(pos), local, other.data[j] - tree.data[i], dirs)
    near = cKDTree(pos).sparse_distance_matrix(tree, D, output_type="coo_matrix")
    keep = (near.data < D) & (near.col != idx[near.row])
    row, col = near.row[keep], near.col[keep]
    own = _cover(len(pos), row, tree.data[col] - pos[row], dirs)
    loss = np.count_nonzero(remote & ~own)
    return float(loss * (4 * np.pi * R**2 / len(dirs))), len(idx)


def area(x, m, points=256):
    """Первые m атомов считаются донором. Координаты в σ, свободные границы."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or not 0 <= m <= len(x):
        raise ValueError("expected coordinates (N,3) and 0 <= m <= N")
    dirs = _grid(points)
    d, g = cKDTree(x[:m]), cKDTree(x[m:])
    cross = d.sparse_distance_matrix(g, D, output_type="coo_matrix")
    keep = cross.data < D
    i, j = cross.row[keep], cross.col[keep]
    if len(i):
        ad, nd = _side(d, g, i, j, dirs)
        ag, ng = _side(g, d, j, i, dirs)
    else:
        ad = ag = 0.0
        nd = ng = 0
    return dict(area=(ad + ag) / 2, area_d=ad, area_g=ag,
                pairs=len(i), touched=nd, touched_g=ng)


def _selftest():
    from scipy.spatial.distance import cdist
    for gap in (D, D + 0.1):
        assert not any(area([[0., 0., 0.], [gap, 0., 0.]], 1).values())
    d = 1.1
    ref = 2 * np.pi * R * (R - d / 2)
    axes = np.array([[0, 0, 1], [1, 0, 0], [1, 2, 3], [2, -3, 5]], dtype=float)
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    for n in (256, 1024, 4096):
        est = [area([np.zeros(3), d * u], 1, n)["area"] for u in axes]
        err = np.max(np.abs(np.array(est) - ref))
        print(f"n={n}   exact={ref:.8f}   max_abs_err={err:.8f}")
        assert err < (0.06 if n == 256 else 0.02 if n == 1024 else 0.01)
    # Контроль независимым прямым расчётом расстояний от точек поверхности.
    x = np.array([[0., 0., 0.], [1., 0., 0.], [0.5, 0.95, 0.],
                  [0.38, 0.28, 0.86], [1.52, 0.92, 0.], [4., 1., 2.]])
    z = area(x, 3)
    assert (z["pairs"], z["touched"], z["touched_g"]) == (5, 3, 2)
    for group, field in ((slice(0, 3), "area_d"), (slice(3, None), "area_g")):
        same = np.zeros(len(x), bool)
        same[group] = True
        hits = 0
        for atom in np.flatnonzero(same):
            b = cdist(x[atom] + R * _grid(256), x) < R
            b[:, atom] = False
            hits += np.count_nonzero(b[:, ~same].any(axis=1) & ~b[:, same].any(axis=1))
        assert np.isclose(hits * 4 * np.pi * R**2 / 256, z[field], rtol=0, atol=1e-13)
    swap = area(x[::-1], 3)
    assert swap["area_d"] == z["area_g"] and swap["area_g"] == z["area_d"]
    print("ok")


if __name__ == "__main__":
    _selftest()
