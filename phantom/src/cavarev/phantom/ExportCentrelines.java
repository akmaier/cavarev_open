package cavarev.phantom;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Locale;

import edu.stanford.rsl.conrad.geometry.shapes.simple.PointND;
import edu.stanford.rsl.conrad.geometry.splines.SurfaceBSpline;
import edu.stanford.rsl.conrad.geometry.splines.TimeVariantSurfaceBSpline;
import edu.stanford.rsl.conrad.phantom.xcat.WholeBodyScene;

/** Write centre and mean radius (mm) of every control ring for each stored heart state as CSV. */
public final class ExportCentrelines {
	/** Control points around the vessel; the file format stores them ring by ring. */
	private static final int AROUND = 15;

	public static void main(String[] args) throws Exception {
		if (args.length != 3) {
			System.err.println("usage: ExportCentrelines <scene.4dsp> <matrices.bin> <output.csv>");
			System.exit(2);
		}
		new CavarevGeometry(Paths.get(args[1])).configure(null);
		WholeBodyScene scene = SceneFile.readRaw(Paths.get(args[0]));
		Path out = Paths.get(args[2]);
		Files.createDirectories(out.toAbsolutePath().getParent());
		try (PrintWriter w = new PrintWriter(Files.newBufferedWriter(out))) {
			w.println("vessel,state,ring,x,y,z,radius");
			for (TimeVariantSurfaceBSpline v : scene.getVariants()) {
				ArrayList<SurfaceBSpline> states = v.getSplines();
				for (int s = 0; s < SceneFile.STATES; s++) {
					ArrayList<PointND> p = states.get(s).getControlPoints();
					if (p.size() % AROUND != 0) throw new IllegalStateException(v.getTitle() + ": unexpected ring size");
					for (int r = 0; r < p.size() / AROUND; r++) {
						double[] c = new double[3];
						for (int k = 0; k < AROUND; k++)
							for (int d = 0; d < 3; d++) c[d] += p.get(r * AROUND + k).get(d) / AROUND;
						double radius = 0;
						for (int k = 0; k < AROUND; k++) radius += p.get(r * AROUND + k).euclideanDistance(new PointND(c)) / AROUND;
						w.printf(Locale.ROOT, "%s,%d,%d,%.4f,%.4f,%.4f,%.4f%n", v.getTitle().replaceAll("[^A-Z0-9]", ""), s, r, c[0], c[1], c[2], radius);
					}
				}
			}
		}
		System.out.println("wrote " + out);
		System.exit(0);
	}
}
