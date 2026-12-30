"""ECG-gated FDK back-projection of the pre-filtered CAVAREV projections."""
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.ndimage import map_coordinates

from .io import Volume


def gating_weights(phases, ref, width, alpha=2.0):
    """cos^alpha gating window (dissertation eq. 3.3); the original demo uses alpha=2.

    `width=None` disables gating: every projection gets weight 1.
    """
    phases = np.asarray(phases, float)
    if width is None:
        return np.ones(len(phases))
    if not 0 < width <= 1:
        raise ValueError("gating width must lie in (0, 1]")
    d = np.abs(phases[:, None] - ref + np.array([-1, 0, 1])).min(1)
    inside = d < width / 2
    out = np.zeros(len(phases))
    out[inside] = np.cos(np.pi * d[inside] / width) ** alpha
    return out


def gated_fdk(filtered, matrices, weights, size=(256, 256, 256), voxel=0.43,
              origin=None, workers=4):
    """Weighted back-projection. `size` and `origin` are (x, y, z); returns a float32 Volume.

    `filtered` must already be cosine/redundancy weighted and ramp filtered, as in
    the `*.filtered.hq.bin` files.
    """
    if not len(filtered) == len(matrices) == len(weights):
        raise ValueError("projections, matrices and weights differ in length")
    nx, ny, nz = size
    if origin is None:
        origin = tuple(-0.5 * voxel * (n - 1) for n in size)
    x, y, z = (origin[k] + voxel * np.arange(size[k]) for k in range(3))
    used = [i for i in range(len(weights)) if weights[i] != 0]
    out = np.zeros((nz, ny, nx), "f4")

    def slab(img, a, k0, k1):
        # homogeneous detector coordinates by broadcasting
        u, v, w = (a[r, 0] * x + a[r, 1] * y[:, None]
                   + (a[r, 2] * z[k0:k1] + a[r, 3])[:, None, None] for r in range(3))
        out[k0:k1] += map_coordinates(img, [v / w, u / w], order=1, output="f4") / w ** 2

    edges = np.linspace(0, nz, min(nz, 4 * workers) + 1).astype(int)
    with ThreadPoolExecutor(workers) as pool:
        for i in used:
            img = np.asarray(filtered[i], "f4") * np.float32(weights[i])
            a = np.asarray(matrices[i], float)
            list(pool.map(lambda e: slab(img, a, *e), zip(edges[:-1], edges[1:])))
    return Volume(out, origin, voxel)


def to_uint8(vol):
    """Min/max scale to 8 bit, as the original example code does."""
    d = vol.data
    lo, hi = float(d.min()), float(d.max())
    scale = 255.0 / (hi - lo) if hi > lo else 0.0
    return Volume(np.floor((d - lo) * scale + 0.5).astype("u1"), vol.origin, vol.voxel)
