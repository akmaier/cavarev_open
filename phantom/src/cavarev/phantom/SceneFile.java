package cavarev.phantom;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.IOException;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;

import edu.stanford.rsl.conrad.geometry.motion.timewarp.TimeWarper;
import edu.stanford.rsl.conrad.geometry.shapes.simple.PointND;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceBSpline;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceUniformCubicBSpline;
import edu.stanford.rsl.conrad.geometry.splines.TimeVariantSurfaceBSpline;
import edu.stanford.rsl.conrad.phantom.xcat.WholeBodyScene;

/**
 * Reads and writes CONRAD 4-D spline scenes (.4dsp, as referenced by RegKeys.SPLINE_4D_LOCATION).
 * A file holds one cardiac cycle in CAVAREV world coordinates; the phases are chosen when rendering.
 */
final class SceneFile {
	/** XCAT stores 27 heart states; the last one repeats the first. */
	static final int STATES = 26;
	private static final int PAD = 2;

	/**
	 * Move a surface to world coordinates. CONRAD derives the orientation flag from the assumption that the
	 * rings are stacked upwards; where that fails its renderer drops the surface, so it is set here from
	 * the signed volume.
	 */
	static SurfaceBSpline place(SurfaceBSpline s, Pose pose) {
		ArrayList<PointND> pts = new ArrayList<>();
		for (PointND p : s.getControlPoints()) pts.add(pose.apply(p));
		SurfaceBSpline n = new SurfaceUniformCubicBSpline(s.getTitle(), pts, s.getUKnots(), s.getVKnots());
		n.setClockwise(Anatomy.signedVolume(n) < 0);
		return n;
	}

	static TimeVariantSurfaceBSpline place(TimeVariantSurfaceBSpline v, Pose pose) {
		ArrayList<SurfaceBSpline> out = new ArrayList<>();
		for (SurfaceBSpline s : v.getSplines()) {
			SurfaceBSpline p = place(s, pose);
			p.setTitle(v.getTitle());
			out.add(p);
		}
		return new TimeVariantSurfaceBSpline(out);
	}

	static void write(WholeBodyScene scene, Path file) throws IOException {
		scene.prepareForSerialization();
		Files.createDirectories(file.toAbsolutePath().getParent());
		try (ObjectOutputStream o = new ObjectOutputStream(new BufferedOutputStream(Files.newOutputStream(file)))) {
			o.writeObject(scene);
		}
	}

	static WholeBodyScene readRaw(Path file) throws IOException, ClassNotFoundException {
		try (ObjectInputStream i = new ObjectInputStream(new BufferedInputStream(Files.newInputStream(file)))) {
			return (WholeBodyScene) i.readObject();
		}
	}

	/** Load a scene and drive it with one heart phase per projection. */
	static WholeBodyScene read(Path file, double[] phases) throws IOException, ClassNotFoundException {
		WholeBodyScene scene = readRaw(file);
		ArrayList<TimeVariantSurfaceBSpline> v = scene.getVariants();
		for (int k = 0; k < v.size(); k++) v.set(k, periodic(v.get(k)));
		scene.createPhysicalObjects();
		scene.setTimeWarper(new PhaseWarper(phases));
		return scene;
	}

	/**
	 * Pad the time axis so that the cardiac cycle closes, and prefilter it so that the cubic B-spline
	 * evaluated on the GPU passes through the stored states instead of smoothing them.
	 */
	static TimeVariantSurfaceBSpline periodic(TimeVariantSurfaceBSpline v) {
		ArrayList<SurfaceBSpline> in = v.getSplines(), out = new ArrayList<>();
		int states = in.size() - 1; // the last state repeats the first
		int n = in.get(0).getControlPoints().size();
		double[][][] c = new double[states][n][3];
		for (int t = 0; t < states; t++)
			for (int i = 0; i < n; i++)
				for (int d = 0; d < 3; d++) c[t][i][d] = in.get(t).getControlPoints().get(i).get(d);
		c = interpolating(c);
		for (int t = -PAD; t <= states + PAD; t++) {
			SurfaceBSpline s = in.get(0);
			ArrayList<PointND> pts = new ArrayList<>();
			for (double[] p : c[Math.floorMod(t, states)]) pts.add(new PointND(p.clone()));
			SurfaceBSpline o = new SurfaceUniformCubicBSpline(v.getTitle(), pts, s.getUKnots(), s.getVKnots());
			o.setClockwise(s.isClockwise());
			out.add(o);
		}
		return new TimeVariantSurfaceBSpline(out);
	}

	/** Periodic cubic B-spline coefficients c with (c[t-1] + 4 c[t] + c[t+1]) / 6 = x[t]. */
	private static double[][][] interpolating(double[][][] x) {
		int n = x.length;
		double z = Math.sqrt(3) - 2, sum = 0;
		double[] w = new double[n]; // impulse response of the inverse filter, wrapped onto the cycle
		for (int k = 0; k < n; k++) {
			w[k] = Math.pow(z, k) + Math.pow(z, n - k);
			sum += w[k];
		}
		double[][][] c = new double[n][x[0].length][3];
		for (int t = 0; t < n; t++)
			for (int k = 0; k < n; k++)
				for (int i = 0; i < c[t].length; i++)
					for (int d = 0; d < 3; d++) c[t][i][d] += w[k] / sum * x[(t + k) % n][i][d];
		return c;
	}

	/** Scene time at which a spline made by periodic() is at the given phase; state PAD is phase 0. */
	static double parameter(double phase) {
		return parameter(phase, STATES + 2 * PAD + 1);
	}

	/** The same for a padded spline with the given number of states, i.e. for any cycle length. */
	static double parameter(double phase, int padded) {
		int states = padded - 2 * PAD - 1;
		return (phase * states + PAD) / (states + 2 * PAD);
	}

	/** Selects the heart phase of each projection. */
	private static final class PhaseWarper extends TimeWarper {
		private static final long serialVersionUID = 1L;
		private final double[] phases;

		PhaseWarper(double[] phases) {
			this.phases = phases;
		}

		@Override
		public double warpTime(double time) {
			return parameter(phases[(int) Math.round(time * (phases.length - 1))]);
		}
	}

	private SceneFile() {
	}
}
