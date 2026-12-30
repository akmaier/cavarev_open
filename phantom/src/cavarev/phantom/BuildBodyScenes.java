package cavarev.phantom;

import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;

import edu.stanford.rsl.conrad.geometry.motion.timewarp.HarmonicTimeWarper;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceBSpline;
import edu.stanford.rsl.conrad.geometry.splines.TimeVariantSurfaceBSpline;
import edu.stanford.rsl.conrad.phantom.xcat.BreathingScene;
import edu.stanford.rsl.conrad.phantom.xcat.HeartScene;
import edu.stanford.rsl.conrad.phantom.xcat.WholeBodyScene;
import edu.stanford.rsl.conrad.physics.materials.database.MaterialsDB;
import edu.stanford.rsl.conrad.utils.Configuration;
import edu.stanford.rsl.conrad.utils.RegKeys;

/**
 * Save the rest of the anatomy as CONRAD 4-D scenes in CAVAREV world coordinates: heart.4dsp (muscle and
 * chambers, one cardiac cycle) and torso.4dsp (one breathing cycle, starting at full exhale).
 */
public final class BuildBodyScenes {
	/** Torso surfaces outside this range (world z, mm) cannot reach the detector. */
	private static final double REACH = 190;

	public static void main(String[] args) throws Exception {
		if (args.length != 5) {
			System.err.println("usage: BuildBodyScenes <xcat dir> <matrices.bin> <heart pose> <torso pose> <output dir/>");
			System.exit(2);
		}
		new CavarevGeometry(Paths.get(args[1])).configure(args[0]);
		Pose heartPose = new Pose(Paths.get(args[2])), torsoPose = new Pose(Paths.get(args[3]));
		Path out = Paths.get(args[4]);
		long t0 = System.nanoTime();

		Configuration.getGlobalConfiguration().getRegistry().put(RegKeys.XCAT_HEART_ROTATION, "0, 0, 0, 1");
		HeartScene heart = new HeartScene();
		heart.heartCycles = 1; // avoids the GUI query
		heart.configure();
		BreathingScene breathing = new BreathingScene(false);
		breathing.setDiaphragmMovement(Breathing.DIAPHRAGM);
		breathing.configure();
		Configuration.getGlobalConfiguration().getRegistry().remove(RegKeys.XCAT_PATH); // keep local paths out of the files

		WholeBodyScene h = new WholeBodyScene();
		for (TimeVariantSurfaceBSpline v : heart.getVariants()) h.getVariants().add(SceneFile.place(v, heartPose));
		save(h, "CAVAREV heart", out.resolve("heart.4dsp"));

		WholeBodyScene t = new WholeBodyScene();
		for (TimeVariantSurfaceBSpline v : breathing.getVariants()) {
			if (v.getTitle().contains("MARROW")) continue; // the original was generated with solid bones
			TimeVariantSurfaceBSpline p = SceneFile.place(v, torsoPose);
			if (reachable(p.getMin().get(2), p.getMax().get(2))) t.getVariants().add(p);
		}
		ArrayList<SurfaceBSpline> fixed = t.getSplines();
		for (SurfaceBSpline s : breathing.getSplines()) {
			if (s.getTitle().contains("MARROW")) continue;
			SurfaceBSpline p = SceneFile.place(s, torsoPose);
			if (reachable(p.getMin().get(2), p.getMax().get(2))) fixed.add(p);
		}
		// CONRAD's breathing scene leaves out arms and collarbones
		for (SurfaceBSpline s : SurfaceBSpline.readSplinesFromFile(args[0] + "/mtorso.nrb")) {
			String name = s.getTitle();
			if (name.matches("\\W*(Right|Left)(Arm|Humerus|Radius|Ulna)\\W*"))
				s = Anatomy.raiseArm(s, name.contains("Left"));
			else if (!name.contains("COLLARBONE")) continue;
			fixed.add(SceneFile.place(s, torsoPose));
		}
		save(t, "CAVAREV torso", out.resolve("torso.4dsp"));
		System.out.printf("heart: %d surfaces, torso: %d breathing + %d fixed surfaces, %.1f s%n", h.getVariants().size(),
				t.getVariants().size(), fixed.size(), (System.nanoTime() - t0) / 1e9);
		System.exit(0); // CONRAD and JOCL leave worker threads running
	}

	private static boolean reachable(double min, double max) {
		return max > -REACH && min < REACH;
	}

	private static void save(WholeBodyScene s, String name, Path file) throws Exception {
		s.setName(name);
		s.setBackground(MaterialsDB.getMaterialWithName("vacuum"));
		s.setTimeWarper(new HarmonicTimeWarper(1));
		s.createPhysicalObjects();
		SceneFile.write(s, file);
	}
}
