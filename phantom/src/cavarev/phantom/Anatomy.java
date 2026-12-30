package cavarev.phantom;

import java.util.ArrayList;

import edu.stanford.rsl.conrad.geometry.shapes.simple.PointND;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceBSpline;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceUniformCubicBSpline;
import edu.stanford.rsl.conrad.geometry.splines.TimeVariantSurfaceBSpline;

/**
 * Adjustments the XCAT program makes to its surfaces and CONRAD does not. World coordinates, mm.
 * The values were fitted to end-diastolic views of the original CARD data.
 */
final class Anatomy {
	/** Tissue around heart, liver and left diaphragm (XCAT parameter "intv", default 10 mm). */
	static final double LAYER = 10;
	/** Height of the diaphragm at full exhale above the position in the XCAT files. */
	static final double LIFT = 8;
	/** Size of the body outline relative to the rib cage. */
	static final double SKIN = 1.0256;

	/** XCAT default for the wall of the large intestine around its gas. */
	static final double BOWEL_WALL = 6;

	/** Pose of the raised right arm: rotation vector (rad) about the shoulder and shift (mm), XCAT axes. */
	private static final double[] ARM_ROTATION = {2.11, 1.73, -1.00}, ARM_SHIFT = {6.5, -7.5, -28.7};
	private static final double[] RIGHT_SHOULDER = {-46, 259, 405}, LEFT_SHOULDER = {329, 259, 405};

	/** Raise an arm surface of the XCAT torso, which has lowered arms. The left arm mirrors the right one. */
	static SurfaceBSpline raiseArm(SurfaceBSpline s, boolean left) {
		double m = left ? -1 : 1;
		double[] c = left ? LEFT_SHOULDER : RIGHT_SHOULDER;
		double angle = Math.sqrt(ARM_ROTATION[0] * ARM_ROTATION[0] + ARM_ROTATION[1] * ARM_ROTATION[1] + ARM_ROTATION[2] * ARM_ROTATION[2]);
		double[] a = {ARM_ROTATION[0] / angle, m * ARM_ROTATION[1] / angle, m * ARM_ROTATION[2] / angle};
		double[] shift = {m * ARM_SHIFT[0], ARM_SHIFT[1], ARM_SHIFT[2]};
		double sin = Math.sin(angle), cos = Math.cos(angle);
		ArrayList<PointND> pts = new ArrayList<>();
		for (PointND q : s.getControlPoints()) {
			double x = q.get(0) - c[0], y = q.get(1) - c[1], z = q.get(2) - c[2], dot = (a[0] * x + a[1] * y + a[2] * z) * (1 - cos);
			pts.add(new PointND(c[0] + shift[0] + x * cos + (a[1] * z - a[2] * y) * sin + a[0] * dot,
					c[1] + shift[1] + y * cos + (a[2] * x - a[0] * z) * sin + a[1] * dot,
					c[2] + shift[2] + z * cos + (a[0] * y - a[1] * x) * sin + a[2] * dot));
		}
		return new SurfaceUniformCubicBSpline(s.getTitle(), pts, s.getUKnots(), s.getVKnots());
	}

	/** Rebuild every state of a surface from new control points. */
	private interface Edit {
		ArrayList<PointND> apply(SurfaceBSpline state);
	}

	private static TimeVariantSurfaceBSpline edit(TimeVariantSurfaceBSpline v, Edit e) {
		ArrayList<SurfaceBSpline> out = new ArrayList<>();
		for (SurfaceBSpline s : v.getSplines()) {
			SurfaceBSpline n = new SurfaceUniformCubicBSpline(v.getTitle(), e.apply(s), s.getUKnots(), s.getVKnots());
			n.setClockwise(s.isClockwise());
			out.add(n);
		}
		return new TimeVariantSurfaceBSpline(out);
	}

	/** Raise a surface in proportion to how far each point moves down while inhaling. */
	static TimeVariantSurfaceBSpline lift(TimeVariantSurfaceBSpline v) {
		ArrayList<PointND> exhale = v.getSplines().get(0).getControlPoints();
		double[] amount = new double[exhale.size()];
		for (SurfaceBSpline s : v.getSplines())
			for (int i = 0; i < amount.length; i++)
				amount[i] = Math.max(amount[i], exhale.get(i).get(2) - s.getControlPoints().get(i).get(2));
		return edit(v, s -> {
			ArrayList<PointND> pts = new ArrayList<>();
			for (int i = 0; i < amount.length; i++) {
				PointND p = s.getControlPoints().get(i).clone();
				p.set(2, p.get(2) + LIFT * amount[i] / Breathing.DIAPHRAGM);
				pts.add(p);
			}
			return pts;
		});
	}

	/** Move a whole organ with the breathing cycle, starting from its shape at full exhale. */
	static TimeVariantSurfaceBSpline breathe(TimeVariantSurfaceBSpline v, double forward, double down) {
		ArrayList<SurfaceBSpline> in = v.getSplines(), out = new ArrayList<>();
		SurfaceBSpline exhale = in.get(0);
		for (int t = 0; t < in.size(); t++) {
			double w = Breathing.inhaled(t / (in.size() - 1.0));
			ArrayList<PointND> pts = new ArrayList<>();
			for (PointND p : exhale.getControlPoints()) pts.add(new PointND(p.get(0), p.get(1) - forward * w, p.get(2) - down * w));
			SurfaceBSpline n = new SurfaceUniformCubicBSpline(v.getTitle(), pts, exhale.getUKnots(), exhale.getVKnots());
			n.setClockwise(exhale.isClockwise());
			out.add(n);
		}
		return new TimeVariantSurfaceBSpline(out);
	}

	/** Scale a surface about its centre in the axial plane. */
	static TimeVariantSurfaceBSpline scaleAxial(TimeVariantSurfaceBSpline v, double factor) {
		double cx = (v.getMin().get(0) + v.getMax().get(0)) / 2, cy = (v.getMin().get(1) + v.getMax().get(1)) / 2;
		return edit(v, s -> {
			ArrayList<PointND> pts = new ArrayList<>();
			for (PointND p : s.getControlPoints())
				pts.add(new PointND(cx + factor * (p.get(0) - cx), cy + factor * (p.get(1) - cy), p.get(2)));
			return pts;
		});
	}

	/** Copy of a surface, moved outwards by the given distance. */
	static TimeVariantSurfaceBSpline grow(TimeVariantSurfaceBSpline v, double distance) {
		return edit(v, s -> {
			ArrayList<PointND> p = s.getControlPoints();
			int around = s.getVKnots().getLen() - 4, along = p.size() / around;
			double sign = signedVolume(s) > 0 ? 1 : -1;
			double[][] c = new double[along][3]; // ring centres
			for (int i = 0; i < p.size(); i++) for (int d = 0; d < 3; d++) c[i / around][d] += p.get(i).get(d) / around;
			double[] first = unit(minus(c[0], c[1])), last = unit(minus(c[along - 1], c[along - 2]));
			ArrayList<PointND> out = new ArrayList<>();
			for (int u = 0; u < along; u++)
				for (int k = 0; k < around; k++) {
					// the first and last point of a ring coincide
					int before = k == 0 ? around - 2 : k - 1, after = k == around - 1 ? 1 : k + 1;
					double[] du = minus(xyz(p, Math.min(u + 1, along - 1) * around + k), xyz(p, Math.max(u - 1, 0) * around + k));
					double[] dv = minus(xyz(p, u * around + after), xyz(p, u * around + before));
					double[] n = unit(new double[] {du[1] * dv[2] - du[2] * dv[1], du[2] * dv[0] - du[0] * dv[2], du[0] * dv[1] - du[1] * dv[0]});
					double[] end = u == 0 ? first : u == along - 1 ? last : new double[3];
					double[] q = xyz(p, u * around + k);
					for (int d = 0; d < 3; d++) q[d] += distance * (sign * n[d] + end[d]);
					out.add(new PointND(q));
				}
			return out;
		});
	}

	/** Positive if (along, around) order gives outward normals; ends are closed with caps. */
	static double signedVolume(SurfaceBSpline s) {
		ArrayList<PointND> p = s.getControlPoints();
		int around = s.getVKnots().getLen() - 4, along = p.size() / around;
		double[] o = new double[3], a = new double[3], b = new double[3];
		for (int i = 0; i < p.size(); i++)
			for (int d = 0; d < 3; d++) {
				double x = p.get(i).get(d);
				o[d] += x / p.size();
				if (i < around) a[d] += x / around;
				if (i >= p.size() - around) b[d] += x / around;
			}
		double sum = 0;
		int e = (along - 1) * around;
		for (int k = 0; k < around; k++) {
			int n = (k + 1) % around;
			for (int u = 0; u < e; u += around)
				sum += det(xyz(p, u + k), xyz(p, u + around + k), xyz(p, u + n), o)
						+ det(xyz(p, u + around + k), xyz(p, u + around + n), xyz(p, u + n), o);
			sum += det(a, xyz(p, k), xyz(p, n), o) + det(b, xyz(p, e + n), xyz(p, e + k), o);
		}
		return sum / 6;
	}

	private static double[] xyz(ArrayList<PointND> p, int i) {
		return new double[] {p.get(i).get(0), p.get(i).get(1), p.get(i).get(2)};
	}

	private static double[] minus(double[] a, double[] b) {
		return new double[] {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
	}

	private static double[] unit(double[] a) {
		double n = Math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
		return n < 1e-6 ? new double[3] : new double[] {a[0] / n, a[1] / n, a[2] / n};
	}

	private static double det(double[] a, double[] b, double[] c, double[] o) {
		double[] x = minus(a, o), y = minus(b, o), z = minus(c, o);
		return x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
	}

	private Anatomy() {
	}
}
