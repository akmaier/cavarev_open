"""Turn raw projections into the filtered input of the FDK back-projection.

The original filter is not documented. Its parts were identified from the pairs of raw and
filtered projections in the original data: cosine weighting, Parker short-scan weights, a ramp
filter along the detector rows and Gaussian smoothing.
"""
from concurrent.futures import ThreadPoolExecutor

import numpy as np

SMOOTHING = 2.1   # Gaussian sigma along the rows, in pixels
SCALE = 1180.0    # brings the result to the scale of the original files


def scan_geometry(matrices):
    """Per projection: principal point (u, v), focal length in pixels, source angle in rad."""
    out = []
    for p in np.asarray(matrices, float):
        m, n = p[:, :3], np.linalg.norm(p[2, :3])
        axis = m[2] / n
        source = -np.linalg.solve(m, p[:, 3])
        out.append((m[0] @ axis / n, m[1] @ axis / n,
                    np.linalg.norm(np.cross(m[0] / n, axis)), np.arctan2(source[1], source[0])))
    out = np.array(out)
    out[:, 3] = np.unwrap(out[:, 3])
    return out


def parker_weights(beta, gamma, delta):
    """Short-scan redundancy weights for source angle beta in [0, pi + 2 delta] and fan angle gamma."""
    w = np.ones(np.broadcast(beta, gamma).shape)
    beta, gamma = np.broadcast_arrays(beta, gamma)
    first = beta < 2 * (delta - gamma)
    last = beta > np.pi - 2 * gamma
    w[first] = np.sin(np.pi / 4 * beta[first] / (delta - gamma[first])) ** 2
    w[last] = np.sin(np.pi / 4 * (np.pi + 2 * delta - beta[last]) / (delta + gamma[last])) ** 2
    return w


def filter_projections(images, matrices, out, smoothing=SMOOTHING, workers=4):
    """Filter `images` [projection, row, column] into the array `out` (may be a memmap)."""
    n, rows, cols = images.shape
    geo = scan_geometry(matrices)
    step = (geo[-1, 3] - geo[0, 3]) / (n - 1)
    beta = np.abs(geo[:, 3] - geo[0, 3]) + abs(step) / 2
    delta = (abs(step) * n - np.pi) / 2
    size = 4 * int(2 ** np.ceil(np.log2(cols)))
    pad = (size - cols) // 2
    k = np.fft.fftfreq(size, 1 / size)
    ramp = np.zeros(size)
    ramp[0] = 0.25
    odd = k % 2 == 1
    ramp[odd] = -1 / (np.pi * k[odd]) ** 2
    response = np.fft.rfft(ramp).real * np.exp(-2 * (np.pi * smoothing * np.fft.rfftfreq(size)) ** 2)
    # fade truncated rows out smoothly
    fade = np.cos(np.pi / 2 * np.minimum(np.arange(1, pad + 1) / (0.6 * cols), 1)) ** 2
    u, v = np.arange(cols), np.arange(rows)[:, None]

    def one(i):
        pu, pv, f, _ = geo[i]
        gamma = -np.arctan((u - pu) / f) * np.sign(step)
        x = images[i] * (f / np.sqrt((u - pu) ** 2 + (v - pv) ** 2 + f ** 2))
        x = x * parker_weights(beta[i], gamma, delta)
        row = np.zeros((rows, size))
        row[:, pad:pad + cols] = x
        row[:, :pad] = x[:, :1] * fade[::-1]
        row[:, pad + cols:] = x[:, -1:] * fade[:size - pad - cols]
        out[i] = SCALE * np.fft.irfft(np.fft.rfft(row) * response, size)[:, pad:pad + cols]

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(one, range(n)))
    return out
