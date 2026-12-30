"""CAVAREV 1.0 file formats. All binary data is little-endian."""
from dataclasses import dataclass
import gzip
import os

import numpy as np

N_PROJ, N_ROWS, N_COLS = 133, 960, 960
_HEADER = np.dtype([("origin", "<f4", 3), ("size", "<u4", 3), ("voxel", "<f4")])


@dataclass
class Volume:
    """Voxel data indexed [z, y, x] with its placement in world coordinates (mm)."""
    data: np.ndarray
    origin: tuple   # centre of the first voxel, (x, y, z)
    voxel: float

    @classmethod
    def centred(cls, data, voxel):
        """Place the volume so that the iso-centre is its middle."""
        size = np.array(data.shape[::-1])
        return cls(data, tuple(-0.5 * voxel * (size - 1)), voxel)


def read_matrices(path):
    """Projection matrices, shape (N, 3, 4)."""
    a = np.fromfile(path, "<f4")
    if a.size == 0 or a.size % 12:
        raise ValueError(f"{path}: not a sequence of 3x4 float32 matrices")
    return a.reshape(-1, 3, 4)


def read_phases(path):
    """Relative motion phases in [0, 1), one per projection."""
    h = np.loadtxt(path, ndmin=1)
    if h.min() < 0 or h.max() > 1:
        raise ValueError(f"{path}: phases must lie in [0, 1]")
    return h


def open_projections(path, shape=(N_PROJ, N_ROWS, N_COLS)):
    """Memory-map a projection stack, indexed [projection, row, column]."""
    expected = 4 * int(np.prod(shape))
    if os.path.getsize(path) != expected:
        raise ValueError(f"{path}: expected {expected} bytes for shape {shape}")
    return np.memmap(path, "<f4", "r", shape=tuple(shape))


def read_volume(path):
    """Read an 8-bit volume in the CAVAREV 1.0 format; `*.gz` files are decompressed."""
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rb") as f:
        raw = f.read(_HEADER.itemsize)
        if len(raw) != _HEADER.itemsize:
            raise ValueError(f"{path}: truncated header")
        h = np.frombuffer(raw, _HEADER)[0]
        nx, ny, nz = (int(s) for s in h["size"])
        data = np.frombuffer(f.read(), "u1")
    if data.size != nx * ny * nz:
        raise ValueError(f"{path}: file size does not match header {nx}x{ny}x{nz}")
    return Volume(data.reshape(nz, ny, nx), tuple(float(o) for o in h["origin"]), float(h["voxel"]))


def write_volume(path, vol):
    """Write an 8-bit volume in the CAVAREV 1.0 format."""
    data = np.asarray(vol.data)
    if data.dtype not in (np.uint8, np.bool_) or data.ndim != 3:
        raise ValueError("volume must be 3-D uint8 or bool; see to_uint8()")
    h = np.zeros(1, _HEADER)
    h["origin"], h["size"], h["voxel"] = vol.origin, data.shape[::-1], vol.voxel
    with open(path, "wb") as f:
        h.tofile(f)
        np.ascontiguousarray(data, "u1").tofile(f)
