package cavarev.phantom;

import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;

import edu.stanford.rsl.conrad.geometry.motion.TimeVariantSurfaceBSplineListMotionField;
import edu.stanford.rsl.conrad.geometry.motion.timewarp.HarmonicTimeWarper;
import edu.stanford.rsl.conrad.geometry.motion.timewarp.TimeWarper;
import edu.stanford.rsl.conrad.geometry.shapes.simple.PointND;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceBSpline;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceUniformCubicBSpline;
import edu.stanford.rsl.conrad.geometry.splines.TimeVariantSurfaceBSpline;
import edu.stanford.rsl.conrad.phantom.xcat.HeartScene;
import edu.stanford.rsl.conrad.phantom.xcat.WholeBodyScene;
import edu.stanford.rsl.conrad.physics.materials.database.MaterialsDB;
import edu.stanford.rsl.conrad.utils.Configuration;
import edu.stanford.rsl.conrad.utils.RegKeys;

/** Move the XCAT coronaries with CONRAD's heart motion field, place them and save the 4-D scene. */
public final class BuildCardScene {
	public static void main(String[] args) throws Exception {
		if (args.length < 4) {
			System.err.println("usage: BuildCardScene <xcat dir> <matrices.bin> <pose> <output.4dsp> [sigma mm] [driving surface]");
			System.exit(2);
		}
		new CavarevGeometry(Paths.get(args[1])).configure(args[0]);
		Pose pose = new Pose(Paths.get(args[2]));
		Path out = Paths.get(args[3]);
		long t0 = System.nanoTime();

		Configuration c = Configuration.getGlobalConfiguration();
		c.getRegistry().put(RegKeys.XCAT_HEART_ROTATION, "0, 0, 0, 1"); // keep native heart coordinates
		HeartScene heart = new HeartScene();
		heart.heartCycles = 1; // avoids the GUI query
		heart.configure();

		// CONRAD's own artery motion samples the heart states with a compressed, non-periodic time axis
		// (see SceneFile.parameter), so the motion field is set up here with corrected timing.
		// Driving surface and smoothing width were chosen by comparison with the original CARD images.
		double sigma = args.length > 4 ? Double.parseDouble(args[4]) : 8;
		String driver = args.length > 5 ? args[5] : "Left-ventricle-myo";
		ArrayList<TimeVariantSurfaceBSpline> surfaces = new ArrayList<>();
		for (TimeVariantSurfaceBSpline v : heart.getVariants())
			if (v.getTitle().contains(driver)) surfaces.add(SceneFile.periodic(v));
		TimeVariantSurfaceBSplineListMotionField motion = new TimeVariantSurfaceBSplineListMotionField(surfaces, sigma);
		motion.setTimeWarper(new TimeWarper() {
			private static final long serialVersionUID = 1L;

			@Override
			public double warpTime(double time) {
				return SceneFile.parameter(time);
			}
		});

		ArrayList<SurfaceBSpline> arteries = SurfaceBSpline.readSplinesFromFile(args[0] + "/artery_tree.nrb");
		c.getRegistry().remove(RegKeys.XCAT_PATH); // scenes store this path; keep it out of the file
		WholeBodyScene scene = new WholeBodyScene();
		for (SurfaceBSpline a : arteries)
			scene.getVariants().add(place(new TimeVariantSurfaceBSpline(a, motion, SceneFile.STATES + 1, true), pose));
		if (scene.getVariants().size() != 12)
			throw new IllegalStateException("expected 12 arteries, found " + scene.getVariants().size());
		scene.setName("CAVAREV CARD coronary arteries");
		scene.setBackground(MaterialsDB.getMaterialWithName("vacuum"));
		scene.setTimeWarper(new HarmonicTimeWarper(1));
		scene.createPhysicalObjects();
		SceneFile.write(scene, out);
		System.out.printf("%s: %d arteries, %.1f s%n", out, scene.getVariants().size(), (System.nanoTime() - t0) / 1e9);
		System.exit(0); // CONRAD and JOCL leave worker threads running
	}

	private static TimeVariantSurfaceBSpline place(TimeVariantSurfaceBSpline v, Pose pose) {
		ArrayList<SurfaceBSpline> out = new ArrayList<>();
		for (SurfaceBSpline s : v.getSplines()) {
			ArrayList<PointND> pts = new ArrayList<>();
			for (PointND p : s.getControlPoints()) pts.add(pose.apply(p));
			SurfaceBSpline n = new SurfaceUniformCubicBSpline(v.getTitle(), pts, s.getUKnots(), s.getVKnots());
			n.setClockwise(s.isClockwise());
			out.add(n);
		}
		return new TimeVariantSurfaceBSpline(out);
	}
}
