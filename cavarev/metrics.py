"""CAVAREV quality measures Q_i, Q3D and Q4D (dissertation eqs. 7.2-7.5).

The published description does not say how a reconstruction is brought onto the
ground-truth grid. Here:

* the ground-truth mask is sampled (nearest neighbour) at the reconstruction's voxel
  centres, so a reconstruction is never interpolated;
* ground-truth volume outside the reconstructed field of view counts as missed, so
  cropping cannot raise a score. `count_outside=False` turns that off.
"""
import numpy as np


def _sample_truth(truth, recon):
    """Ground truth on the reconstruction grid, and its volume outside that grid (in recon voxels)."""
    idx, inside, cover = [], [], []
    for axis in range(3):                       # x, y, z
        n_r, n_t = recon.data.shape[2 - axis], truth.data.shape[2 - axis]
        pos = recon.origin[axis] + recon.voxel * np.arange(n_r)
        k = np.floor((pos - truth.origin[axis]) / truth.voxel + 0.5).astype(int)
        ok = (k >= 0) & (k < n_t)
        idx.append(np.where(ok, k, 0))
        inside.append(ok)
        t = truth.origin[axis] + truth.voxel * np.arange(n_t)
        lo = recon.origin[axis] - recon.voxel / 2
        cover.append((t >= lo) & (t < lo + n_r * recon.voxel))
    mask = np.asarray(truth.data) != 0
    on_grid = mask[np.ix_(idx[2], idx[1], idx[0])] & (
        inside[2][:, None, None] & inside[1][:, None] & inside[0])
    covered = np.count_nonzero(mask[np.ix_(cover[2], cover[1], cover[0])])
    missed = (np.count_nonzero(mask) - covered) * (truth.voxel / recon.voxel) ** 3
    return on_grid, missed


def dice_curve(recon, truth, count_outside=True):
    """Dice coefficient of {recon >= a} against the truth, for a = 0..255."""
    f = np.asarray(recon.data)
    if f.dtype != np.uint8:
        raise ValueError("reconstruction must be uint8; see to_uint8()")
    on_grid, missed = _sample_truth(truth, recon)
    above = np.bincount(f.ravel(), minlength=256)[::-1].cumsum()[::-1]
    hits = np.bincount(f[on_grid], minlength=256)[::-1].cumsum()[::-1]
    size = np.count_nonzero(on_grid) + (missed if count_outside else 0)
    total = above + size
    return np.divide(2.0 * hits, total, out=np.zeros(256), where=total > 0)


def q_phase(recon, truth, **kw):
    """Q_i(f): best Dice over all thresholds for one motion phase."""
    return float(dice_curve(recon, truth, **kw).max())


def q_matrix(recons, truths, **kw):
    """Q_i(f_m) as an array [phase, reconstruction]. `truths` may be a generator."""
    recons = list(recons)
    return np.array([[q_phase(f, t, **kw) for f in recons] for t in truths])


def q3d(q):
    """Q3D of one reconstruction from its N per-phase values."""
    q = np.asarray(q, float)
    if q.ndim == 2 and q.shape[1] != 1:
        raise ValueError("Q3D scores a single reconstruction; use q4d for a series")
    return float(q.max())


def q4d(q):
    """Q4D of a series from its [phase, reconstruction] matrix."""
    q = np.asarray(q, float)
    return float((q if q.ndim == 2 else q[:, None]).max(1).mean())
