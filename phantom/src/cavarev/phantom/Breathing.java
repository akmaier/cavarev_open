package cavarev.phantom;

import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import edu.stanford.rsl.conrad.geometry.motion.timewarp.DualPhasePeriodicTimeWarper;
import edu.stanford.rsl.conrad.numerics.SimpleVector;

/**
 * Respiratory motion of the original CARDBREATH data, recovered from its projections. The heart moves by
 * XCAT's default amounts (20 mm diaphragm motion, 12 mm chest expansion) with full inhale at 0.4 of a cycle.
 */
final class Breathing {
	static final double DIAPHRAGM = 20, CHEST = 12;
	/** Value in phasedata_breath.txt at full exhale; the dissertation states 0, the images show 0.3. */
	private static final double FULL_EXHALE = 0.3;
	private static final DualPhasePeriodicTimeWarper PROFILE = new DualPhasePeriodicTimeWarper(2, 3);

	/** Breathing phase since full exhale per projection; "none" means breath hold at full exhale. */
	static double[] phases(String arg) throws Exception {
		if (arg.equals("none")) return new double[CavarevGeometry.N];
		Path file = Paths.get(arg);
		if (!Files.exists(file)) throw new java.io.FileNotFoundException(arg);
		double[] h = CavarevGeometry.readPhases(file);
		for (int i = 0; i < h.length; i++) {
			h[i] = (h[i] - FULL_EXHALE) % 1;
			if (h[i] < 0) h[i] += 1;
		}
		return h;
	}

	/** 0 at full exhale, 1 at full inhale. */
	static double inhaled(double phase) {
		return PROFILE.warpTime(phase);
	}

	/** Displacement of the heart from its position at full exhale, in world coordinates (y back, z up; mm). */
	static SimpleVector heartShift(double phase) {
		double w = inhaled(phase);
		return new SimpleVector(0, -CHEST * w, -DIAPHRAGM * w);
	}

	private Breathing() {
	}
}
