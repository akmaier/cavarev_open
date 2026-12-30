import gzip
import os
import tempfile
import unittest

import numpy as np

import cavarev as c
from cavarev.filtering import filter_projections, parker_weights


def ball(n=40, voxel=1.0, r=8.0, centre=(0, 0, 0)):
    v = c.Volume.centred(np.zeros((n, n, n), "u1"), voxel)
    g = [v.origin[k] + voxel * np.arange(n) - centre[k] for k in range(3)]
    v.data = (g[0] ** 2 + g[1][:, None] ** 2 + g[2][:, None, None] ** 2 <= r * r).astype("u1")
    return v


def brute(f, m):
    return np.array([2.0 * ((f >= a) & m).sum() / ((f >= a).sum() + m.sum()) for a in range(256)])


class Metrics(unittest.TestCase):
    def test_matches_definition(self):
        rng = np.random.default_rng(0)
        f = c.Volume.centred(rng.integers(0, 256, (12, 13, 14), "u1"), 0.5)
        t = c.Volume.centred((rng.random((12, 13, 14)) < 0.1).astype("u1"), 0.5)
        np.testing.assert_allclose(c.dice_curve(f, t), brute(f.data, t.data != 0))

    def test_perfect_and_disjoint(self):
        t = ball()
        self.assertEqual(c.q_phase(c.Volume(t.data * 255, t.origin, 1.0), t), 1.0)
        far = ball(r=4, centre=(-14, 0, 0))
        curve = c.dice_curve(c.Volume(far.data * 255, far.origin, 1.0), ball(r=4, centre=(14, 0, 0)))
        self.assertEqual(curve[1:].max(), 0.0)

    def test_different_grids_agree(self):
        q = c.q_phase(ball(80, 0.5), ball(40, 1.0))
        self.assertGreater(q, 0.95)

    def test_axis_order_and_shift(self):
        t = ball(r=5, centre=(8, 0, -4))
        self.assertEqual(c.q_phase(ball(r=5, centre=(8, 0, -4)), t), 1.0)
        self.assertLess(c.dice_curve(ball(r=5, centre=(-4, 0, 8)), t)[1], 0.1)

    def test_cropping_does_not_help(self):
        t = ball()
        crop = c.Volume(t.data[15:25, 15:25, 15:25] * 255, tuple(o + 15 for o in t.origin), 1.0)
        n, k = np.count_nonzero(t.data), np.count_nonzero(crop.data)
        self.assertAlmostEqual(c.q_phase(crop, t), 2 * k / (k + n))
        self.assertEqual(c.q_phase(crop, t, count_outside=False), 1.0)

    def test_q3d_q4d(self):
        q = np.array([[.2, .8], [.6, .4], [.1, .3]])
        self.assertAlmostEqual(c.q4d(q), (.8 + .6 + .3) / 3)
        self.assertAlmostEqual(c.q3d(q[:, 0]), .6)
        with self.assertRaises(ValueError):
            c.q3d(q)


class Formats(unittest.TestCase):
    def test_volume_round_trip_and_layout(self):
        d = np.arange(24, dtype="u1").reshape(2, 3, 4)
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "v")
            c.write_volume(p, c.Volume(d, (1, 2, 3), 0.5))
            with open(p, "rb") as f:
                raw = f.read()
            v = c.read_volume(p)
            self.assertEqual(np.frombuffer(raw[12:24], "<u4").tolist(), [4, 3, 2])
            self.assertEqual(raw[28:], bytes(range(24)))
            np.testing.assert_array_equal(v.data, d)
            self.assertEqual((v.origin, v.voxel), ((1, 2, 3), 0.5))
            with gzip.open(p + ".gz", "wb") as f:
                f.write(raw)
            np.testing.assert_array_equal(c.read_volume(p + ".gz").data, d)
            with open(p, "ab") as f:
                f.write(b"x")
            with self.assertRaises(ValueError):
                c.read_volume(p)


class Gating(unittest.TestCase):
    def test_window_wraps(self):
        w = c.gating_weights([.95, .05, 0, .5], 0.0, 0.2)
        np.testing.assert_allclose(w, [.5, .5, 1, 0])
        np.testing.assert_array_equal(c.gating_weights([.1, .2], 0, None), [1, 1])


class Backprojection(unittest.TestCase):
    def test_point_lands_where_the_matrices_say(self):
        # ideal circular scan; a blob at a known world point must reconstruct there
        pt, n = np.array([6.0, -4.0, 3.0, 1.0]), 60
        P, img = [], []
        yy, xx = np.mgrid[:128, :128]
        for th in np.linspace(0, 2 * np.pi, n, endpoint=False):
            s, k = np.sin(th), np.cos(th)
            R = np.array([[-s, k, 0, 0], [0, 0, -1, 0], [-k / 800, -s / 800, 0, 1.0]])
            K = np.array([[1200 / 800, 0, 63.5], [0, 1200 / 800, 63.5], [0, 0, 1]])
            a = K @ R
            u, v, w = a @ pt
            P.append(a)
            img.append(np.exp(-((xx - u / w) ** 2 + (yy - v / w) ** 2) / 4))
        r = c.gated_fdk(np.array(img, "f4"), np.array(P), np.ones(n), (30, 32, 34), 1.0)
        z, y, x = np.unravel_index(r.data.argmax(), r.data.shape)
        got = np.array(r.origin) + [x, y, z]
        self.assertLessEqual(np.abs(got - pt[:3]).max(), 0.5)


class Filtering(unittest.TestCase):
    def test_opposite_rays_share_unit_weight(self):
        delta = np.radians(10)
        gamma = np.linspace(-0.95, 0.95, 21) * delta
        # rays that are measured twice within the short scan
        beta = np.linspace(0.05, 0.95, 21)[:, None] * 2 * (delta - gamma)
        a = parker_weights(beta, gamma, delta)
        b = parker_weights(beta + np.pi + 2 * gamma, -gamma, delta)
        np.testing.assert_allclose(a + b, 1, atol=1e-9)

    def test_filter_removes_constant_and_keeps_edges(self):
        th = np.radians(np.linspace(0, 198, 12))
        P = []
        for t in th:
            R = np.array([[-np.sin(t), np.cos(t), 0, 0], [0, 0, -1, 0],
                          [-np.cos(t) / 800, -np.sin(t) / 800, 0, 1.0]])
            P.append(np.array([[1.5, 0, 63.5], [0, 1.5, 63.5], [0, 0, 1]]) @ R)
        img = np.zeros((12, 128, 128), "f4")
        img[:, :, 60:68] = 1
        out = filter_projections(img, np.array(P), np.zeros_like(img))
        self.assertEqual(int(out[6, 64].argmax()) in range(60, 68), True)
        self.assertLess(out[6, 64, 55], 0)


if __name__ == "__main__":
    unittest.main()
